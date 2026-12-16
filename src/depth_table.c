/*
 * Joint depth table of a single cell and its bulk, counted while streaming
 * the depth matrix: the work of digest_depth_2sample() (R/depth.R) over many
 * regions at once, without holding any of the matrix in memory.
 *
 * digest_depth_2sample() reads the two samples' depth columns, clamps each
 * value at clamp.dp (pmin) and tabulates the pairs into a
 * (clamp.dp + 1) x (clamp.dp + 1) table; digest_depth_profile() adds the
 * tables of its tiles. Every entry is a count of positions, so counting all
 * positions of all regions directly gives the same numbers. A value that is
 * not an integer (fread would give NA) is not counted, as table() drops NA.
 *
 * Records are those tabix returns for each region, in the order given, as
 * read_tabix_data() reads them for a table whose read columns do not include
 * `pos`: every record that overlaps the region. Decompression can use extra
 * threads (htslib's BGZF threads); counting does not depend on them.
 */
#include <R.h>
#include <Rinternals.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

/* Parse 1-based field `col` of a line as a non-negative decimal integer, as
 * fread reads an integer column. Returns 0 on success. */
static int field_int(const char *s, size_t len, int col, long *out)
{
    size_t i = 0;
    for (int f = 1; f < col; f++) {
        const char *t = memchr(s + i, '\t', len - i);
        if (t == NULL) return -1;
        i = (size_t) (t - s) + 1;
    }
    size_t j = i;
    int neg = 0;
    if (j < len && (s[j] == '-' || s[j] == '+')) { neg = s[j] == '-'; j++; }
    size_t start = j;
    long v = 0;
    while (j < len && s[j] >= '0' && s[j] <= '9') {
        if (v > (LONG_MAX - 9) / 10) return -1;
        v = v * 10 + (s[j] - '0');
        j++;
    }
    if (j == start) return -1;
    if (j < len && s[j] != '\t' && s[j] != '\r') return -1;
    if (v > INT_MAX) return -1;   /* fread would not read it as integer */
    *out = neg ? -v : v;
    return 0;
}

/* .Call entry: path; regions (strings "chr:start-end"); sc_col, bulk_col
 * (1-based fields); clamp (clamp.dp); threads (BGZF decompression threads).
 * Returns the (clamp + 1) x (clamp + 1) matrix of counts (double), rows the
 * single cell's clamped depth, columns the bulk's. */
SEXP depth_table_regions(SEXP _path, SEXP _regions, SEXP _sc_col, SEXP _bulk_col,
    SEXP _clamp, SEXP _threads)
{
    const char *path = translateChar(STRING_ELT(_path, 0));
    int sc_col = asInteger(_sc_col), bulk_col = asInteger(_bulk_col);
    int clamp = asInteger(_clamp), nthreads = asInteger(_threads);
    if (clamp < 0) Rf_error("depth_table_regions: clamp must be >= 0");
    long n = (long) clamp + 1;

    SEXP ret = PROTECT(allocMatrix(REALSXP, (int) n, (int) n));
    double *tab = REAL(ret);
    memset(tab, 0, n * n * sizeof(double));

    htsFile *fp = hts_open(path, "r");
    if (fp == NULL) { UNPROTECT(1); Rf_error("depth_table_regions: could not open %s", path); }
    if (nthreads > 1) hts_set_threads(fp, nthreads);
    tbx_t *tbx = tbx_index_load(path);
    if (tbx == NULL) { hts_close(fp); UNPROTECT(1); Rf_error("depth_table_regions: could not load the tabix index of %s", path); }

    kstring_t line = {0, 0, NULL};
    int failed = 0;
    for (R_xlen_t g = 0; g < XLENGTH(_regions) && !failed; g++) {
        hts_itr_t *itr = tbx_itr_querys(tbx, CHAR(STRING_ELT(_regions, g)));
        if (itr == NULL) continue;   /* sequence not in the index: no lines */
        int r;
        while ((r = tbx_itr_next(fp, tbx, itr, &line)) >= 0) {
            long sc, bulk;
            if (field_int(line.s, line.l, sc_col, &sc) != 0 ||
                field_int(line.s, line.l, bulk_col, &bulk) != 0)
                continue;
            if (sc < 0 || bulk < 0) continue;   /* no such level in the table */
            if (sc > clamp) sc = clamp;
            if (bulk > clamp) bulk = clamp;
            tab[sc + bulk * n] += 1;
        }
        if (r < -1) failed = 1;
        tbx_itr_destroy(itr);
    }
    free(line.s);
    tbx_destroy(tbx);
    hts_close(fp);
    if (failed) { UNPROTECT(1); Rf_error("depth_table_regions: read error in %s", path); }
    UNPROTECT(1);
    return ret;
}
