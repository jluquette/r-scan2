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
#include <pthread.h>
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

/*
 * Callable runs: the work of compute_callable_region() (R/depth.R) over many
 * regions at once, while streaming the depth matrix.
 *
 * compute_callable_region() reads chr, pos and the two samples' depths of a
 * region (read_tabix_data() keeps the records whose pos lies in the region),
 * keeps positions with sc >= min.sc.dp and bulk >= min.bulk.dp, and reduces
 * them to ranges: runs of consecutive positions. make_callable_regions()
 * concatenates the regions' ranges, so a run never crosses a region
 * boundary. Here each region's runs are found in the same way, in order.
 * A depth that is not an integer (NA after fread) does not pass.
 */
/* One region's runs, found by one thread. */
typedef struct { int *st, *en; R_xlen_t n, cap; } runs_t;

typedef struct {
    const char *path;
    const char **regions;
    const double *starts, *ends;
    int nregions, pos_col, sc_col, bulk_col;
    double min_sc, min_bulk;
    runs_t *out;           /* one per region */
    int next;              /* next region to take */
    int failed;            /* 1 open/index error, 2 read error, 3 out of memory */
    pthread_mutex_t lock;
} callable_job;

static int runs_push(runs_t *r, int pos)
{
    if (r->n == r->cap) {
        R_xlen_t nc = r->cap ? 2 * r->cap : 256;
        int *a = realloc(r->st, nc * sizeof(int));
        if (a == NULL) return -1;
        r->st = a;
        int *b = realloc(r->en, nc * sizeof(int));
        if (b == NULL) return -1;
        r->en = b;
        r->cap = nc;
    }
    r->st[r->n] = pos; r->en[r->n] = pos; r->n++;
    return 0;
}

static void *callable_worker(void *arg)
{
    callable_job *j = arg;
    htsFile *fp = hts_open(j->path, "r");
    tbx_t *tbx = fp ? tbx_index_load(j->path) : NULL;
    if (fp == NULL || tbx == NULL) {
        pthread_mutex_lock(&j->lock); j->failed = 1; pthread_mutex_unlock(&j->lock);
        if (fp) hts_close(fp);
        return NULL;
    }
    kstring_t line = {0, 0, NULL};
    for (;;) {
        pthread_mutex_lock(&j->lock);
        int g = j->failed ? j->nregions : j->next++;
        pthread_mutex_unlock(&j->lock);
        if (g >= j->nregions) break;
        hts_itr_t *itr = tbx_itr_querys(tbx, j->regions[g]);
        if (itr == NULL) continue;   /* sequence not in the index: no lines */
        runs_t *out = &j->out[g];
        double rstart = j->starts[g], rend = j->ends[g];
        int err = 0, r;
        while ((r = tbx_itr_next(fp, tbx, itr, &line)) >= 0) {
            long pos, sc, bulk;
            if (field_int(line.s, line.l, j->pos_col, &pos) != 0) continue;
            if (!(pos >= rstart && pos <= rend)) continue;
            if (field_int(line.s, line.l, j->sc_col, &sc) != 0 ||
                field_int(line.s, line.l, j->bulk_col, &bulk) != 0)
                continue;
            if (!(sc >= j->min_sc && bulk >= j->min_bulk)) continue;
            /* reduce() merges overlapping and adjacent ranges; positions
             * come in order, so the last run grows while pos <= end + 1 */
            if (out->n > 0 && pos <= (long) out->en[out->n - 1] + 1) {
                if (pos > out->en[out->n - 1]) out->en[out->n - 1] = (int) pos;
                continue;
            }
            if (runs_push(out, (int) pos) < 0) { err = 3; break; }
        }
        if (!err && r < -1) err = 2;
        tbx_itr_destroy(itr);
        if (err) {
            pthread_mutex_lock(&j->lock); j->failed = err; pthread_mutex_unlock(&j->lock);
            break;
        }
    }
    free(line.s);
    tbx_destroy(tbx);
    hts_close(fp);
    return NULL;
}

/* .Call entry: path; regions (strings "chr:start-end"); starts, ends (each
 * region's bounds); pos_col, sc_col, bulk_col (1-based fields); min_sc,
 * min_bulk; threads (regions are shared among this many threads, each with
 * its own file handle; the result does not depend on it). Returns
 * list(region, start, end): for each run, the 1-based index of its region
 * and its bounds, in region order and then position order. */
SEXP callable_runs_regions(SEXP _path, SEXP _regions, SEXP _starts, SEXP _ends,
    SEXP _pos_col, SEXP _sc_col, SEXP _bulk_col, SEXP _min_sc, SEXP _min_bulk,
    SEXP _threads)
{
    callable_job j;
    j.path = translateChar(STRING_ELT(_path, 0));
    j.nregions = (int) XLENGTH(_regions);
    j.regions = (const char **) R_alloc(j.nregions > 0 ? j.nregions : 1, sizeof(char *));
    for (int g = 0; g < j.nregions; g++) j.regions[g] = CHAR(STRING_ELT(_regions, g));
    j.starts = REAL(_starts); j.ends = REAL(_ends);
    j.pos_col = asInteger(_pos_col); j.sc_col = asInteger(_sc_col); j.bulk_col = asInteger(_bulk_col);
    j.min_sc = asReal(_min_sc); j.min_bulk = asReal(_min_bulk);
    j.out = (runs_t *) R_alloc(j.nregions > 0 ? j.nregions : 1, sizeof(runs_t));
    memset(j.out, 0, (j.nregions > 0 ? j.nregions : 1) * sizeof(runs_t));
    j.next = 0; j.failed = 0;
    pthread_mutex_init(&j.lock, NULL);

    int nthreads = asInteger(_threads);
    if (nthreads < 1) nthreads = 1;
    if (nthreads > j.nregions) nthreads = j.nregions > 0 ? j.nregions : 1;
    if (nthreads == 1) {
        callable_worker(&j);
    } else {
        pthread_t *t = (pthread_t *) R_alloc(nthreads, sizeof(pthread_t));
        int started = 0;
        for (; started < nthreads; started++)
            if (pthread_create(&t[started], NULL, callable_worker, &j) != 0) break;
        if (started == 0) callable_worker(&j);
        for (int i = 0; i < started; i++) pthread_join(t[i], NULL);
    }
    pthread_mutex_destroy(&j.lock);

    R_xlen_t n = 0;
    for (int g = 0; g < j.nregions; g++) n += j.out[g].n;
    SEXP ret = PROTECT(allocVector(VECSXP, 3));
    SEXP rr = allocVector(INTSXP, j.failed ? 0 : n); SET_VECTOR_ELT(ret, 0, rr);
    SEXP ss = allocVector(INTSXP, j.failed ? 0 : n); SET_VECTOR_ELT(ret, 1, ss);
    SEXP ee = allocVector(INTSXP, j.failed ? 0 : n); SET_VECTOR_ELT(ret, 2, ee);
    R_xlen_t k = 0;
    for (int g = 0; g < j.nregions; g++) {
        runs_t *o = &j.out[g];
        if (!j.failed && o->n > 0) {
            for (R_xlen_t i = 0; i < o->n; i++) INTEGER(rr)[k + i] = g + 1;
            memcpy(INTEGER(ss) + k, o->st, o->n * sizeof(int));
            memcpy(INTEGER(ee) + k, o->en, o->n * sizeof(int));
            k += o->n;
        }
        free(o->st); free(o->en);
    }
    if (j.failed) {
        UNPROTECT(1);
        Rf_error("callable_runs_regions: %s: %s", j.failed == 1 ? "could not open the file or its index" :
            j.failed == 2 ? "read error" : "out of memory", j.path);
    }
    SEXP nm = PROTECT(allocVector(STRSXP, 3));
    SET_STRING_ELT(nm, 0, mkChar("region"));
    SET_STRING_ELT(nm, 1, mkChar("start"));
    SET_STRING_ELT(nm, 2, mkChar("end"));
    setAttrib(ret, R_NamesSymbol, nm);
    UNPROTECT(2);
    return ret;
}
