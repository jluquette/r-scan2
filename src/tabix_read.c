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

/* .Call entry: path; region (string "chr:start-end", or NULL for the whole
 * file without its '#' lines); cols (integer, 1-based, ascending, or NULL);
 * header (string); per_chunk (lines). Returns list(nlines, chunks). */
SEXP tabix_read_chunks(SEXP _path, SEXP _region, SEXP _cols, SEXP _header, SEXP _per_chunk)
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
            hts_itr_t *itr = tbx_itr_querys(tbx, CHAR(STRING_ELT(_region, 0)));
            if (itr != NULL) {   /* NULL: sequence not in the index, no lines */
                int ret;
                while ((ret = tbx_itr_next(fp, tbx, itr, &line)) >= 0)
                    if (add_line(&r, line.s, line.l) < 0) { failed = 1; why = "out of memory"; break; }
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
