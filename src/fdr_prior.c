/*
 * FDR prior: the simulations of estimate_somatic_burden() (R/compute.R) in
 * C, on R's own thread.
 *
 * For each number of mutations n in `sizes`, R drew n.samples multinomial
 * samples, rmultinom(n.samples, n, prob=g), and returned the fraction in
 * which every bin k held at most s[k] mutations. This draws the same
 * samples in the same order with R's own multinomial sampler (Rmath's
 * rmultinom(), the function stats::rmultinom() calls, using R's random
 * number generator and its current state), so the random numbers and the
 * fractions are the same; only R's per-sample allocation is skipped.
 */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

/* .Call entry: g (bin weights, double), s (bin limits, double), sizes
 * (integer), n_samples (integer). Returns one fraction per size. */
SEXP fdr_prior_fraction_embedded(SEXP _g, SEXP _s, SEXP _sizes, SEXP _nsamples)
{
    int K = LENGTH(_g), nsizes = LENGTH(_sizes), nsamples = asInteger(_nsamples);
    const double *g = REAL(_g), *s = REAL(_s);
    const int *sizes = INTEGER(_sizes);
    if (LENGTH(_s) != K) Rf_error("fdr_prior_fraction_embedded: g and s differ in length");

    /* rmultinom() wants probabilities that sum to 1, as stats::rmultinom()
     * makes them: each weight divided by the sum */
    double *p = (double *) R_alloc(K > 0 ? K : 1, sizeof(double));
    double sum = 0;
    for (int k = 0; k < K; k++) {
        if (!R_FINITE(g[k]) || g[k] < 0) Rf_error("fdr_prior_fraction_embedded: bad weight");
        sum += g[k];
    }
    if (!(sum > 0)) Rf_error("fdr_prior_fraction_embedded: no positive weight");
    for (int k = 0; k < K; k++) p[k] = g[k] / sum;

    int *draw = (int *) R_alloc(K > 0 ? K : 1, sizeof(int));
    SEXP ret = PROTECT(allocVector(REALSXP, nsizes));
    GetRNGstate();
    for (int i = 0; i < nsizes; i++) {
        if (sizes[i] == NA_INTEGER || sizes[i] < 0) {
            PutRNGstate();
            Rf_error("fdr_prior_fraction_embedded: invalid size");
        }
        int fits = 0;
        for (int j = 0; j < nsamples; j++) {
            rmultinom(sizes[i], p, K, draw);
            int ok = 1;
            for (int k = 0; k < K; k++)
                if (!((double) draw[k] <= s[k])) { ok = 0; break; }
            fits += ok;
        }
        REAL(ret)[i] = (double) fits / (double) nsamples;
    }
    PutRNGstate();
    UNPROTECT(1);
    return ret;
}
