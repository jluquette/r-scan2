/*
 * R entry points for the numerical code in libscantk (src/libscantk, a git
 * submodule shared with scantk). Each converts R's vectors, checks what only
 * R knows (lengths), calls the library and raises the library's error as an
 * R error. The .Call names and arguments are those the C code always had.
 */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <string.h>
#include "scantk/scantk.h"

static void r_print(const char *msg)
{
    Rprintf("%s", msg);
}

/* Registered once at load (R_init_scan2): verbose library output goes to R's console. */
void scantk_r_init(void)
{
    sk_set_print(r_print);
}

#define CHECK(call) do { sk_err e_; memset(&e_, 0, sizeof e_); \
    if ((call) != 0) Rf_error("%s", e_.msg); } while (0)
#define ERR (&e_)

static void ab_lengths(SEXP _x, SEXP _y, SEXP _d, SEXP _seg)
{
    const R_xlen_t n = LENGTH(_x);
    if (LENGTH(_y) != n || LENGTH(_d) != n || LENGTH(_seg) != n) Rf_error("x, y, d and seg must have the same length");
}

/* ab_logq(x, y, d, seg, likelihood, kernel, params, nthreads): log q (Newton from f = 0) at each row of params
 * (n x 4: a, b, c, d with b, d in bp). */
SEXP ab_logq(SEXP _x, SEXP _y, SEXP _d, SEXP _seg, SEXP _likelihood, SEXP _kernel, SEXP _params, SEXP _nthreads)
{
    ab_lengths(_x, _y, _d, _seg);
    const int np = nrows(_params);
    SEXP ret = PROTECT(allocVector(REALSXP, np));
    CHECK(sk_ab_logq(REAL(_x), REAL(_y), REAL(_d), INTEGER(_seg), LENGTH(_x), asInteger(_likelihood),
        asInteger(_kernel), REAL(_params), np, asInteger(_nthreads), REAL(ret), ERR));
    UNPROTECT(1);
    return ret;
}

/* ab_fit_gradient(x, y, d, seg, likelihood, kernel, screen, nbest, nthreads, maxit): returns
 * list(screen.logq, starts = nbest x 6 matrix (start row, a, b, c, d, logq; b, d in bp), evaluations). */
SEXP ab_fit_gradient(SEXP _x, SEXP _y, SEXP _d, SEXP _seg, SEXP _likelihood, SEXP _kernel, SEXP _screen,
    SEXP _nbest, SEXP _nthreads, SEXP _maxit)
{
    ab_lengths(_x, _y, _d, _seg);
    const int ns = nrows(_screen);
    int nbest = asInteger(_nbest);
    if (nbest > ns) nbest = ns;
    SEXP sl = PROTECT(allocVector(REALSXP, ns));
    SEXP st = PROTECT(allocMatrix(REALSXP, nbest > 0 ? nbest : 0, 6));
    double nev = 0;
    CHECK(sk_ab_fit_gradient(REAL(_x), REAL(_y), REAL(_d), INTEGER(_seg), LENGTH(_x), asInteger(_likelihood),
        asInteger(_kernel), REAL(_screen), ns, nbest, asInteger(_nthreads), asInteger(_maxit),
        REAL(sl), REAL(st), &nev, ERR));
    SEXP ret = PROTECT(allocVector(VECSXP, 3));
    SET_VECTOR_ELT(ret, 0, sl);
    SET_VECTOR_ELT(ret, 1, st);
    SET_VECTOR_ELT(ret, 2, ScalarReal(nev));
    UNPROTECT(3);
    return ret;
}

/* ab_kalman_predict(x, y, d, seg, kernel, params, loo): n x 2 matrix of the posterior mean and sd. */
SEXP ab_kalman_predict(SEXP _x, SEXP _y, SEXP _d, SEXP _seg, SEXP _kernel, SEXP _params, SEXP _loo)
{
    ab_lengths(_x, _y, _d, _seg);
    const int n = LENGTH(_x);
    if (LENGTH(_loo) != n) Rf_error("loo must have one value per row");
    SEXP ret = PROTECT(allocMatrix(REALSXP, n, 2));
    CHECK(sk_ab_kalman_predict(REAL(_x), REAL(_y), REAL(_d), INTEGER(_seg), n, asInteger(_kernel),
        REAL(_params), INTEGER(_loo), REAL(ret), ERR));
    UNPROTECT(1);
    return ret;
}

/* abmodel_logp_many(chunk, params (n x 4), x, y, d (int), maxit, nthreads, kernel): the n logps. */
SEXP abmodel_logp_many(SEXP _chunk, SEXP _params, SEXP _x, SEXP _y, SEXP _d,
    SEXP _maxit, SEXP _nthreads, SEXP _kernel)
{
    const int np = nrows(_params);
    SEXP ret = PROTECT(allocVector(REALSXP, np));
    CHECK(sk_abmodel_logp_many(asInteger(_chunk), REAL(_params), np, INTEGER(_x), INTEGER(_y), INTEGER(_d),
        LENGTH(_x), asInteger(_maxit), asInteger(_nthreads), asInteger(_kernel), REAL(ret), ERR));
    UNPROTECT(1);
    return ret;
}

/* laplace_approx_chunk_cpu(chunk, params, x, y, d, len, U, V, B, sqrtW, K, A, maxit, verbose, kernel):
 * the approximate logp, summed over blocks of `chunk` SNPs; the buffers keep the last block's state. */
SEXP laplace_approx_chunk_cpu(SEXP _chunk, SEXP _params, SEXP _x, SEXP _y, SEXP _d, SEXP _len,
    SEXP _U, SEXP _V, SEXP _B, SEXP _sqrtW, SEXP _K, SEXP _A, SEXP _maxit, SEXP _verbose, SEXP _kernel)
{
    double logp = 0;
    CHECK(sk_laplace_approx_chunks(INTEGER(_chunk)[0], REAL(_params), INTEGER(_x), INTEGER(_y), INTEGER(_d),
        INTEGER(_len)[0], REAL(_U), REAL(_V), REAL(_B), REAL(_sqrtW), REAL(_K), REAL(_A),
        INTEGER(_maxit)[0], (char) LOGICAL(_verbose)[0], asInteger(_kernel), &logp, ERR));
    SEXP result = PROTECT(allocVector(REALSXP, 1));
    REAL(result)[0] = logp;
    UNPROTECT(1);
    return result;
}

/* infer_gp_sites(spos, hpos, hap1, hap2, params, flank, maxh, maxit, nthreads, kernel): nsites x 2 matrix
 * (gp.mu, gp.sd). */
SEXP infer_gp_sites(SEXP _spos, SEXP _hpos, SEXP _hap1, SEXP _hap2,
    SEXP _params, SEXP _flank, SEXP _maxh, SEXP _maxit, SEXP _nthreads, SEXP _kernel)
{
    const int nsites = LENGTH(_spos);
    SEXP ret = PROTECT(allocMatrix(REALSXP, nsites, 2));
    CHECK(sk_infer_gp_sites(REAL(_spos), nsites, INTEGER(_hpos), INTEGER(_hap1), INTEGER(_hap2),
        LENGTH(_hpos), REAL(_params), asReal(_flank), asInteger(_maxh), asInteger(_maxit),
        asInteger(_nthreads), asInteger(_kernel), REAL(ret), ERR));
    UNPROTECT(1);
    return ret;
}

/* R's dbinom(), as the library calls it */
static double r_dbinom(double x, double n, double p, int give_log)
{
    return dbinom(x, n, p, give_log);
}

/* mut_model_pvs(alt, dp, mu, sd, todo, ghx, ghw, nthreads): list(values = n x 5 matrix, NA where todo is
 * FALSE; redo = logical: sites the caller must redo). */
SEXP mut_model_pvs(SEXP _alt, SEXP _dp, SEXP _mu, SEXP _sd, SEXP _todo,
    SEXP _ghx, SEXP _ghw, SEXP _nthreads)
{
    const int n = LENGTH(_dp);
    SEXP vals = PROTECT(allocMatrix(REALSXP, n, 5));
    SEXP redo = PROTECT(allocVector(LGLSXP, n));
    for (R_xlen_t k = 0; k < (R_xlen_t) n * 5; k++) REAL(vals)[k] = NA_REAL;
    CHECK(sk_mut_model_pvs(REAL(_alt), REAL(_dp), REAL(_mu), REAL(_sd), LOGICAL(_todo), n,
        REAL(_ghx), REAL(_ghw), LENGTH(_ghx), asInteger(_nthreads), r_dbinom,
        REAL(vals), LOGICAL(redo), ERR));
    SEXP ret = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(ret, 0, vals);
    SET_VECTOR_ELT(ret, 1, redo);
    UNPROTECT(3);
    return ret;
}

/* cigar_emp_scores(xt, yt, x, y, dp, bulkdp, legacy): the scores, one per site. */
SEXP cigar_emp_scores(SEXP _xt, SEXP _yt, SEXP _x, SEXP _y, SEXP _dp, SEXP _bulkdp, SEXP _legacy)
{
    const R_xlen_t n = XLENGTH(_x);
    SEXP ret = PROTECT(allocVector(REALSXP, n));
    CHECK(sk_cigar_emp_scores(REAL(_xt), REAL(_yt), XLENGTH(_xt), REAL(_x), REAL(_y), REAL(_dp),
        REAL(_bulkdp), n, asLogical(_legacy), REAL(ret), ERR));
    UNPROTECT(1);
    return ret;
}
