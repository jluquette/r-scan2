/*
 * Excess CIGAR scores: cigar_emp_score() (R/cigar.R) for all sites at once.
 *
 * For a site with scores (x, y) and null sites (xt[k], yt[k]), R computes
 *     mean(xt >= x & yt >= y, na.rm=TRUE)
 * with R's three-valued logic (a comparison with NA or NaN is NA; FALSE & NA
 * is FALSE; TRUE & NA is NA). That is a count of TRUE values divided by a
 * count of non-NA values, and both counts are integers, so any way of
 * counting gives the same result. R's mean() of a logical vector divides in
 * long double and rounds to double; so does this code. An empty mean (no
 * non-NA values) is 0/0 = NaN, as in R.
 *
 * Null sites fall into four groups by which of xt, yt is NaN (NA counts as
 * NaN). For a site with x and y both numbers:
 *   both numbers:  TRUE iff xt >= x and yt >= y, never NA
 *   xt NaN only:   FALSE iff yt < y, otherwise NA
 *   yt NaN only:   FALSE iff xt < x, otherwise NA
 *   both NaN:      always NA
 * For a site with x NaN, every value is FALSE (yt a number and yt < y) or NA,
 * and likewise for y NaN. The 2-d count (xt >= x and yt >= y) is done for all
 * sites in one sweep over the null sorted by xt, with a Fenwick tree over the
 * ranks of yt; the 1-d counts by binary search in sorted arrays. Time is
 * O((n + m) log m) for n sites and m null sites, instead of O(n m).
 */
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *) a, y = *(const double *) b;
    return (x > y) - (x < y);
}

/* number of v[0..n) (sorted ascending) that are < t */
static long count_less(const double *v, long n, double t)
{
    long lo = 0, hi = n;
    while (lo < hi) {
        long mid = lo + (hi - lo) / 2;
        if (v[mid] < t) lo = mid + 1; else hi = mid;
    }
    return lo;
}

typedef struct { double key; long idx; } keyed;

static int cmp_keyed_desc(const void *a, const void *b)
{
    double x = ((const keyed *) a)->key, y = ((const keyed *) b)->key;
    return (x < y) - (x > y);
}

/* .Call entry: xt, yt (null scores); x, y (site scores); dp, bulkdp (site
 * depths, used unless legacy); legacy (logical). All numeric vectors are
 * double. Returns the scores, double, one per site. */
SEXP cigar_emp_scores(SEXP _xt, SEXP _yt, SEXP _x, SEXP _y, SEXP _dp, SEXP _bulkdp, SEXP _legacy)
{
    long m = XLENGTH(_xt), n = XLENGTH(_x);
    const double *xt = REAL(_xt), *yt = REAL(_yt), *x = REAL(_x), *y = REAL(_y);
    const double *dp = REAL(_dp), *bulkdp = REAL(_bulkdp);
    int legacy = asLogical(_legacy);
    long sz_m = m > 0 ? m : 1, sz_n = n > 0 ? n : 1;

    /* null groups */
    double *c_x = (double *) R_alloc(sz_m, sizeof(double));   /* both numbers: xt */
    double *c_y = (double *) R_alloc(sz_m, sizeof(double));   /* both numbers: yt */
    double *xn_y = (double *) R_alloc(sz_m, sizeof(double));  /* xt NaN: yt */
    double *yn_x = (double *) R_alloc(sz_m, sizeof(double));  /* yt NaN: xt */
    long nc = 0, nxn = 0, nyn = 0;
    for (long k = 0; k < m; k++) {
        int xna = ISNAN(xt[k]), yna = ISNAN(yt[k]);
        if (!xna && !yna) { c_x[nc] = xt[k]; c_y[nc] = yt[k]; nc++; }
        else if (xna && !yna) xn_y[nxn++] = yt[k];
        else if (!xna && yna) yn_x[nyn++] = xt[k];
    }

    /* sorted copies for the 1-d counts */
    double *s_cx = (double *) R_alloc(sz_m, sizeof(double));
    double *s_cy = (double *) R_alloc(sz_m, sizeof(double));
    memcpy(s_cx, c_x, nc * sizeof(double));
    memcpy(s_cy, c_y, nc * sizeof(double));
    qsort(s_cx, nc, sizeof(double), cmp_double);
    qsort(s_cy, nc, sizeof(double), cmp_double);
    qsort(xn_y, nxn, sizeof(double), cmp_double);
    qsort(yn_x, nyn, sizeof(double), cmp_double);

    /* 2-d counts for sites with both scores numbers: sweep x downward */
    long *both = (long *) R_alloc(sz_n, sizeof(long));
    keyed *null_by_x = (keyed *) R_alloc(sz_m, sizeof(keyed));
    for (long k = 0; k < nc; k++) { null_by_x[k].key = c_x[k]; null_by_x[k].idx = k; }
    qsort(null_by_x, nc, sizeof(keyed), cmp_keyed_desc);
    keyed *sites_by_x = (keyed *) R_alloc(sz_n, sizeof(keyed));
    long nq = 0;
    for (long i = 0; i < n; i++)
        if (!ISNAN(x[i]) && !ISNAN(y[i])) { sites_by_x[nq].key = x[i]; sites_by_x[nq].idx = i; nq++; }
    qsort(sites_by_x, nq, sizeof(keyed), cmp_keyed_desc);
    long *tree = (long *) R_alloc(nc + 1, sizeof(long));   /* Fenwick tree over ranks of yt */
    memset(tree, 0, (nc + 1) * sizeof(long));
    long added = 0, p = 0;
    for (long q = 0; q < nq; q++) {
        double xq = sites_by_x[q].key;
        for (; p < nc && null_by_x[p].key >= xq; p++) {
            /* 1-based rank of this yt among the sorted yt values (first of ties) */
            long r = count_less(s_cy, nc, c_y[null_by_x[p].idx]) + 1;
            for (; r <= nc; r += r & -r) tree[r]++;
            added++;
        }
        long i = sites_by_x[q].idx;
        long below = 0;   /* added with yt < y */
        for (long r = count_less(s_cy, nc, y[i]); r > 0; r -= r & -r) below += tree[r];
        both[i] = added - below;
    }

    SEXP ret = PROTECT(allocVector(REALSXP, n));
    double *out = REAL(ret);
    for (long i = 0; i < n; i++) {
        if (!legacy) {
            /* ifelse(dp == 0 | bulkdp == 0, 0, mean(...)) */
            int d0 = !ISNAN(dp[i]) && dp[i] == 0, b0 = !ISNAN(bulkdp[i]) && bulkdp[i] == 0;
            if (d0 || b0) { out[i] = 0; continue; }
            if (ISNAN(dp[i]) || ISNAN(bulkdp[i])) { out[i] = NA_REAL; continue; }
        }
        int xna = ISNAN(x[i]), yna = ISNAN(y[i]);
        long num = 0, den = 0;
        if (!xna && !yna) {
            num = both[i];
            den = nc + count_less(xn_y, nxn, y[i]) + count_less(yn_x, nyn, x[i]);
        } else if (xna && !yna) {
            den = count_less(s_cy, nc, y[i]) + count_less(xn_y, nxn, y[i]);
        } else if (!xna && yna) {
            den = count_less(s_cx, nc, x[i]) + count_less(yn_x, nyn, x[i]);
        }
        out[i] = (double) ((long double) num / (long double) den);
    }
    UNPROTECT(1);
    return ret;
}
