/*
 * In-process reading of tabix-indexed text tables with htslib, for
 * read_tabix_data() (R/tabix.R). It replaces running `tabix file region |
 * cut -f...` (or `gunzip -c file | grep -v '^#' | cut -f...`) through
 * system(): no subprocess, and no character vector with one string per line.
 *
 * The lines come back in chunks of at most `per_chunk` lines. Each chunk is
 * one string holding exactly the bytes that data.table::fread(text=c(header,
 * lines)) writes to its temporary file: the header, then every line, each
 * followed by "\n". Given as a single string, fread() parses it in memory,
 * so the table is the same and no temporary file is written.
 */
#include <R.h>
#include <Rinternals.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/hts.h>
#include <htslib/tbx.h>
#include <htslib/kstring.h>

typedef struct {
    const int *cols; int ncols;   /* 1-based fields to keep, ascending; 0 = all */
    const char *header; size_t hlen;
    long per_chunk;
    kstring_t *chunks; long nchunks, cap;
    long in_chunk, total;
} reader;

static void free_chunks(reader *r)
{
    for (long i = 0; i < r->nchunks; i++) free(r->chunks[i].s);
    free(r->chunks);
}

static int new_chunk(reader *r)
{
    if (r->nchunks == r->cap) {
        long cap = r->cap ? 2 * r->cap : 8;
        kstring_t *c = realloc(r->chunks, cap * sizeof(kstring_t));
        if (c == NULL) return -1;
        r->chunks = c; r->cap = cap;
    }
    kstring_t *k = &r->chunks[r->nchunks++];
    k->l = k->m = 0; k->s = NULL;
    if (kputsn(r->header, r->hlen, k) < 0 || kputc('\n', k) < 0) return -1;
    r->in_chunk = 0;
    return 0;
}

/* Append one line, cut to the requested fields as `cut -f` does: a line
 * without a tab is kept whole; otherwise the requested fields that exist,
 * in file order, joined by tabs. */
static int add_line(reader *r, const char *s, size_t len)
{
    if (r->nchunks == 0 || r->in_chunk == r->per_chunk)
        if (new_chunk(r) < 0) return -1;
    kstring_t *k = &r->chunks[r->nchunks - 1];
    if (r->ncols == 0 || memchr(s, '\t', len) == NULL) {
        if (kputsn(s, len, k) < 0) return -1;
    } else {
        int field = 1, ci = 0, first = 1;
        size_t start = 0;
        for (size_t i = 0; i <= len && ci < r->ncols; i++) {
            if (i == len || s[i] == '\t') {
                if (field == r->cols[ci]) {
                    if (!first && kputc('\t', k) < 0) return -1;
                    if (kputsn(s + start, i - start, k) < 0) return -1;
                    first = 0;
                    ci++;
                }
                field++;
                start = i + 1;
            }
        }
    }
    if (kputc('\n', k) < 0) return -1;
    r->in_chunk++;
    r->total++;
    return 0;
}

/* The value of 1-based field `col` of a line, as a number; NAN if the line
 * has fewer fields. */
static double field_value(const char *s, size_t len, int col)
{
    size_t i = 0;
    for (int f = 1; f < col; f++) {
        const char *t = memchr(s + i, '\t', len - i);
        if (t == NULL) return NAN;
        i = (size_t) (t - s) + 1;
    }
    char buf[32];
    size_t n = 0;
    while (i + n < len && s[i + n] != '\t' && n < sizeof(buf) - 1) { buf[n] = s[i + n]; n++; }
    buf[n] = '\0';
    char *end;
    double v = strtod(buf, &end);
    return end == buf ? NAN : v;
}

/* .Call entry: path; regions (strings "chr:start-end", read in this order,
 * or NULL for the whole file without its '#' lines); cols (integer, 1-based,
 * ascending, or NULL); header (string); per_chunk (lines); start_col
 * (integer: the 1-based field holding each record's start, or 0); starts,
 * ends (each region's bounds).
 *
 * Tabix returns every record that overlaps a region, so an indel that
 * starts before the region but reaches into it is returned for two regions.
 * With start_col > 0, a region read keeps only records whose start lies in
 * [start, end], so each record belongs to exactly one region.
 * Returns list(nlines, chunks). */
SEXP tabix_read_chunks(SEXP _path, SEXP _region, SEXP _cols, SEXP _header, SEXP _per_chunk,
    SEXP _start_col, SEXP _start, SEXP _end)
{
    reader r;
    memset(&r, 0, sizeof(r));
    const char *path = translateChar(STRING_ELT(_path, 0));
    r.header = CHAR(STRING_ELT(_header, 0));
    r.hlen = strlen(r.header);
    r.per_chunk = (long) asReal(_per_chunk);
    if (r.per_chunk < 1) Rf_error("tabix_read_chunks: per_chunk must be positive");
    if (!isNull(_cols)) { r.cols = INTEGER(_cols); r.ncols = LENGTH(_cols); }

    htsFile *fp = hts_open(path, "r");
    if (fp == NULL) Rf_error("tabix_read_chunks: could not open %s", path);
    kstring_t line = {0, 0, NULL};
    int failed = 0;
    const char *why = NULL;

    if (isNull(_region)) {
        int ret;
        while ((ret = hts_getline(fp, '\n', &line)) >= 0) {
            if (line.l > 0 && line.s[0] == '#') continue;   /* grep -v '^#' */
            if (add_line(&r, line.s, line.l) < 0) { failed = 1; why = "out of memory"; break; }
        }
        if (!failed && ret < -1) { failed = 1; why = "read error"; }
    } else {
        tbx_t *tbx = tbx_index_load(path);
        if (tbx == NULL) {
            failed = 1; why = "could not load the tabix index";
        } else {
            int start_col = asInteger(_start_col);
            for (R_xlen_t g = 0; g < XLENGTH(_region) && !failed; g++) {
                hts_itr_t *itr = tbx_itr_querys(tbx, CHAR(STRING_ELT(_region, g)));
                if (itr == NULL) continue;   /* sequence not in the index: no lines */
                int ret;
                double rstart = REAL(_start)[g], rend = REAL(_end)[g];
                while ((ret = tbx_itr_next(fp, tbx, itr, &line)) >= 0) {
                    if (start_col > 0) {
                        double p = field_value(line.s, line.l, start_col);
                        if (!(p >= rstart && p <= rend)) continue;
                    }
                    if (add_line(&r, line.s, line.l) < 0) { failed = 1; why = "out of memory"; break; }
                }
                if (!failed && ret < -1) { failed = 1; why = "read error"; }
                tbx_itr_destroy(itr);
            }
            tbx_destroy(tbx);
        }
    }
    free(line.s);
    hts_close(fp);
    if (failed) { free_chunks(&r); Rf_error("tabix_read_chunks: %s: %s", why, path); }

    /* no lines: one chunk of the header and an empty line, as fread() gets
     * from text=c(header, '') */
    if (r.nchunks == 0) {
        if (new_chunk(&r) < 0 || kputc('\n', &r.chunks[0]) < 0) {
            free_chunks(&r); Rf_error("tabix_read_chunks: out of memory");
        }
    }

    SEXP chunks = PROTECT(allocVector(STRSXP, r.nchunks));
    for (long i = 0; i < r.nchunks; i++) {
        if (r.chunks[i].l > INT_MAX) {
            free_chunks(&r);
            Rf_error("tabix_read_chunks: a chunk exceeds 2^31-1 bytes; use fewer lines per chunk");
        }
        SET_STRING_ELT(chunks, i, mkCharLenCE(r.chunks[i].s, (int) r.chunks[i].l, CE_NATIVE));
        free(r.chunks[i].s);
        r.chunks[i].s = NULL;
    }
    free(r.chunks);
    SEXP ret = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(ret, 0, ScalarReal((double) r.total));
    SET_VECTOR_ELT(ret, 1, chunks);
    UNPROTECT(2);
    return ret;
}
