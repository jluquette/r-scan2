/*
 * kalman.c: SCAN2's allele balance (AB) model with a Matern kernel, by Kalman filtering (O(n) per pass).
 *
 * Model: at hSNP i (position x_i), hap1 count y_i ~ Binomial(n_i, logistic(f_i)), f ~ GP(0, K) with
 *   K(r) = M_nu(r; s1 = exp(a), l1 = b) + M_nu(r; s2 = exp(c), l2 = d),   M_nu a Matern kernel of variance s, length l,
 * nu = 1/2, 3/2 or 5/2 (default 5/2, the smoothest: closest to SCAN2's Gaussian kernel exp(-r^2/l^2)).
 * Parameters are (a, log10 b, c, log10 d), as in SCAN2.
 *
 * A Matern GP with nu = p - 1/2 is a linear SDE with a p-dimensional state (f and its derivatives), so each
 * component is a small state vector; the two components are stacked (state dimension m = 2p).
 * States are scaled by the component's lambda = sqrt(2 nu) / l (z_k = f^(k) / lambda^k), which makes the
 * stationary covariance and the transition matrices dimensionless:
 *   transition over a gap D: A = exp(-t) (I + N t + N^2 t^2 / 2), t = lambda D, N nilpotent (below);
 *   process noise Q = Pinf - A Pinf A'.
 *
 * Laplace approximation (Rasmussen & Williams, Algorithm 3.1), as SCAN2 computes it, but each Newton step is a
 * Kalman filter + Rauch-Tung-Striebel smoother on pseudo-observations
 *   ytilde_i = f_i + g_i / W_i, noise variance 1 / W_i   (g = dlogp/df, W = -d2logp/df2 at the current f):
 * the smoother mean is the next Newton iterate. At the mode,
 *   log q = log p(y | f) + L + sum g_i^2 / (2 W_i) + (n / 2) log 2 pi - (1/2) sum log W_i,
 * L = the Kalman log-likelihood of the pseudo-observations. (log p omits the binomial coefficients, as SCAN2 does.)
 * Gradient (R&W eqs. 5.22-5.23): the explicit part is dL/dtheta with the pseudo-observations held fixed; the
 * implicit part is sum_i c_i df_i/dtheta, c_i = +1/2 var_i d3logp_i (sign checked against finite differences), df/dtheta = the derivative of the smoother mean
 * with the pseudo-observations held fixed. Both are derivatives of deterministic fixed-data passes, taken here by
 * central differences (8 passes); no Newton loop inside them, so no convergence noise.
 *
 * Input: TSV with a header: pos, hap1, hap2 [, tile]. With a tile column and mode names ending in "-tiles", the
 * filter restarts at each tile (independent tiles, as SCAN2 fits); otherwise the whole file is one chromosome.
 * Rows with hap1 + hap2 = 0 are prediction-only positions (no observation).
 *
 * Usage:
 *   kalman eval FILE a b c d             log q (whole sequence; or per tile with eval-tiles)
 *   kalman dense FILE a b c d            the same by dense O(n^3) Laplace (check; n up to a few thousand)
 *   kalman grad FILE a b c d             gradient, checked against central differences of log q
 *   kalman fit FILE a b c d              BFGS from (a, b, c, d); prints the optimum
 *   kalman predict FILE a b c d          posterior mean and sd of f at every row, and leave-one-out mean and sd
 *                                        (the row's own observation removed; equal to mean, sd at rows with no reads)
 * KALMAN_NU=1|3|5 picks nu = 1/2, 3/2, 5/2 (default 5).
 */
#define ACCELERATE_NEW_LAPACK 1
#include <Accelerate/Accelerate.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXM 6
static int nu = 5, P = 3, M = 6;     /* Matern order code (1, 3, 5), state size per component, total */
static int n;                        /* rows */
static double *X, *Y, *D;            /* position, hap1, depth */
static int *seg;                     /* 1 where a new independent sequence starts */
static long n_pass;

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

static void load(const char *path, int by_tile) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror(path); exit(1); }
    char line[1024];
    if (!fgets(line, sizeof line, fp)) exit(1);
    int cap = 1 << 16; n = 0;
    X = malloc(cap * sizeof(double)); Y = malloc(cap * sizeof(double)); D = malloc(cap * sizeof(double));
    seg = malloc(cap * sizeof(int));
    long lasttile = -1;
    while (fgets(line, sizeof line, fp)) {
        double pos, h1, h2; long tile = 0;
        int k = sscanf(line, "%lf\t%lf\t%lf\t%ld", &pos, &h1, &h2, &tile);
        if (k < 3) continue;
        if (n == cap) {
            cap *= 2; X = realloc(X, cap * sizeof(double)); Y = realloc(Y, cap * sizeof(double));
            D = realloc(D, cap * sizeof(double)); seg = realloc(seg, cap * sizeof(int));
        }
        X[n] = pos; Y[n] = h1; D[n] = h1 + h2;
        seg[n] = (n == 0) || (by_tile && k == 4 && tile != lasttile);
        if (n > 0 && !seg[n] && pos < X[n - 1]) { fprintf(stderr, "rows must be sorted by position within a sequence\n"); exit(1); }
        lasttile = tile; n++;
    }
    fclose(fp);
}

/* ---- the state-space model ---------------------------------------------------------------------------- */

typedef struct { double s[2], lam[2]; } Kern;    /* per component: variance s, lambda */

static Kern kern_of(const double *th) {
    Kern k;
    const double c = sqrt((double) nu);           /* sqrt(2 nu) with nu = code / 2 */
    k.s[0] = exp(th[0]); k.lam[0] = c / pow(10, th[1]);
    k.s[1] = exp(th[2]); k.lam[1] = c / pow(10, th[3]);
    return k;
}

/* normalized stationary covariance and nilpotent N of one component (P x P, row-major) */
static void comp_mats(double *Pn, double *N) {
    memset(Pn, 0, sizeof(double) * P * P); memset(N, 0, sizeof(double) * P * P);
    if (P == 1) { Pn[0] = 1; N[0] = 0; }
    if (P == 2) { Pn[0] = 1; Pn[3] = 1; double n2[4] = {1, 1, -1, -1}; memcpy(N, n2, sizeof n2); }
    if (P == 3) {
        double p3[9] = {1, 0, -1.0 / 3, 0, 1.0 / 3, 0, -1.0 / 3, 0, 1};
        double n3[9] = {1, 1, 0, 0, 1, 1, -1, -3, -2};
        memcpy(Pn, p3, sizeof p3); memcpy(N, n3, sizeof n3);
    }
}

/* stationary covariance Pinf (M x M, block diagonal) */
static void pinf(const Kern *k, double *Pi) {
    double Pn[9], N[9]; comp_mats(Pn, N);
    memset(Pi, 0, sizeof(double) * M * M);
    for (int c = 0; c < 2; c++)
        for (int i = 0; i < P; i++)
            for (int j = 0; j < P; j++) Pi[(c * P + i) * M + c * P + j] = k->s[c] * Pn[i * P + j];
}

/* transition A and process noise Q over a gap dx (M x M, block diagonal) */
static void trans(const Kern *k, double dx, double *A, double *Q) {
    double Pn[9], N[9], N2[9]; comp_mats(Pn, N);
    for (int i = 0; i < P; i++)
        for (int j = 0; j < P; j++) { double s = 0; for (int l = 0; l < P; l++) s += N[i * P + l] * N[l * P + j]; N2[i * P + j] = s; }
    memset(A, 0, sizeof(double) * M * M); memset(Q, 0, sizeof(double) * M * M);
    for (int c = 0; c < 2; c++) {
        const double t = k->lam[c] * dx, e = exp(-t);
        double Ac[9], tmp[9];
        for (int i = 0; i < P; i++)
            for (int j = 0; j < P; j++)
                Ac[i * P + j] = e * ((i == j) + N[i * P + j] * t + N2[i * P + j] * t * t / 2);
        /* Qc = s (Pn - Ac Pn Ac') */
        for (int i = 0; i < P; i++)
            for (int j = 0; j < P; j++) { double s = 0; for (int l = 0; l < P; l++) s += Ac[i * P + l] * Pn[l * P + j]; tmp[i * P + j] = s; }
        for (int i = 0; i < P; i++)
            for (int j = 0; j < P; j++) {
                double s = 0; for (int l = 0; l < P; l++) s += tmp[i * P + l] * Ac[j * P + l];
                A[(c * P + i) * M + c * P + j] = Ac[i * P + j];
                Q[(c * P + i) * M + c * P + j] = k->s[c] * (Pn[i * P + j] - s);
            }
    }
}

/* f = H z: the first state of each component */
static inline double Hz(const double *z) { return z[0] + z[P]; }

/* ---- Kalman filter + RTS smoother on pseudo-observations ------------------------------------------------ */

typedef struct { double *xp, *Pp, *xf, *Pf; } Work;
static Work wk;

static void work_alloc(void) {
    wk.xp = malloc(sizeof(double) * n * M); wk.xf = malloc(sizeof(double) * n * M);
    wk.Pp = malloc(sizeof(double) * n * M * M); wk.Pf = malloc(sizeof(double) * n * M * M);
}

/* Small dense helpers (row-major M x M). */
static void mm(const double *a, const double *b, double *c) {        /* c = a b */
    for (int i = 0; i < M; i++) for (int j = 0; j < M; j++) { double s = 0; for (int l = 0; l < M; l++) s += a[i * M + l] * b[l * M + j]; c[i * M + j] = s; }
}
static void mmt(const double *a, const double *b, double *c) {       /* c = a b' */
    for (int i = 0; i < M; i++) for (int j = 0; j < M; j++) { double s = 0; for (int l = 0; l < M; l++) s += a[i * M + l] * b[j * M + l]; c[i * M + j] = s; }
}
/* solve S X = B for X (S symmetric positive definite, M x M; B M x M), Cholesky with a little jitter if needed */
static void spd_solve(const double *S, const double *B, double *Xo) {
    double L[MAXM * MAXM];
    double jit = 0;
    for (int attempt = 0; attempt < 6; attempt++) {
        int ok = 1;
        for (int j = 0; j < M && ok; j++) {
            for (int i = j; i < M; i++) {
                double s = S[i * M + j] + (i == j ? jit : 0);
                for (int l = 0; l < j; l++) s -= L[i * M + l] * L[j * M + l];
                if (i == j) { if (s <= 0) { ok = 0; break; } L[j * M + j] = sqrt(s); }
                else L[i * M + j] = s / L[j * M + j];
            }
        }
        if (ok) break;
        double tr = 0; for (int i = 0; i < M; i++) tr += S[i * M + i];
        jit = jit == 0 ? 1e-14 * tr : jit * 100;
    }
    for (int c = 0; c < M; c++) {
        double z[MAXM];
        for (int i = 0; i < M; i++) { double s = B[i * M + c]; for (int l = 0; l < i; l++) s -= L[i * M + l] * z[l]; z[i] = s / L[i * M + i]; }
        for (int i = M - 1; i >= 0; i--) { double s = z[i]; for (int l = i + 1; l < M; l++) s -= L[l * M + i] * Xo[l * M + c]; Xo[i * M + c] = s / L[i * M + i]; }
    }
}

/*
 * One pass: pseudo-observations yt (noise variance 1 / w; w = 0 means no observation). Returns the Kalman
 * log-likelihood; fills mean[] (and var[] if not NULL) with the smoother's posterior mean and variance of f.
 */
/* the reference implementation (RTS smoother, transitions recomputed every pass); kept for the check-pass mode */
static double pass_rts(const Kern *k, const double *yt, const double *w, double *mean, double *var) {
    double A[MAXM * MAXM], Q[MAXM * MAXM], Pi[MAXM * MAXM], T1[MAXM * MAXM];
    pinf(k, Pi);
    double ll = 0;
    n_pass++;
    for (int i = 0; i < n; i++) {
        double *xp = wk.xp + i * M, *Pp = wk.Pp + i * M * M, *xf = wk.xf + i * M, *Pf = wk.Pf + i * M * M;
        if (seg[i]) { memset(xp, 0, sizeof(double) * M); memcpy(Pp, Pi, sizeof(double) * M * M); }
        else {
            trans(k, X[i] - X[i - 1], A, Q);
            const double *xq = wk.xf + (i - 1) * M, *Pq = wk.Pf + (i - 1) * M * M;
            for (int r = 0; r < M; r++) { double s = 0; for (int l = 0; l < M; l++) s += A[r * M + l] * xq[l]; xp[r] = s; }
            mm(A, Pq, T1); mmt(T1, A, Pp);
            for (int r = 0; r < M * M; r++) Pp[r] += Q[r];
        }
        memcpy(xf, xp, sizeof(double) * M); memcpy(Pf, Pp, sizeof(double) * M * M);
        if (w[i] > 0) {
            double PH[MAXM];
            for (int r = 0; r < M; r++) PH[r] = Pp[r * M + 0] + Pp[r * M + P];
            const double S = PH[0] + PH[P] + 1.0 / w[i], v = yt[i] - Hz(xp);
            for (int r = 0; r < M; r++) xf[r] += PH[r] * v / S;
            for (int r = 0; r < M; r++) for (int c = 0; c < M; c++) Pf[r * M + c] -= PH[r] * PH[c] / S;
            ll += -0.5 * (log(2 * M_PI * S) + v * v / S);
        }
    }
    if (!mean) return ll;
    /* RTS smoother, backwards; xs, Ps reuse the filtered arrays */
    for (int i = n - 1; i >= 0; i--) {
        double *xf = wk.xf + i * M, *Pf = wk.Pf + i * M * M;
        if (i < n - 1 && !seg[i + 1]) {
            trans(k, X[i + 1] - X[i], A, Q);
            const double *xn = wk.xf + (i + 1) * M, *Pn = wk.Pf + (i + 1) * M * M;   /* smoothed i+1 */
            const double *xpn = wk.xp + (i + 1) * M, *Ppn = wk.Pp + (i + 1) * M * M;
            double AP[MAXM * MAXM], Xs[MAXM * MAXM], G[MAXM * MAXM], dP[MAXM * MAXM], T2[MAXM * MAXM];
            mm(A, Pf, AP);                 /* A Pf */
            spd_solve(Ppn, AP, Xs);        /* Pp^-1 A Pf */
            for (int r = 0; r < M; r++) for (int c = 0; c < M; c++) G[r * M + c] = Xs[c * M + r];   /* G = Pf A' Pp^-1 */
            double dx[MAXM];
            for (int r = 0; r < M; r++) dx[r] = xn[r] - xpn[r];
            for (int r = 0; r < M; r++) { double s = 0; for (int l = 0; l < M; l++) s += G[r * M + l] * dx[l]; xf[r] += s; }
            if (var) {
                for (int r = 0; r < M * M; r++) dP[r] = Pn[r] - Ppn[r];
                mm(G, dP, T2); mmt(T2, G, T1);
                for (int r = 0; r < M * M; r++) Pf[r] += T1[r];
            }
        }
        mean[i] = Hz(xf);
        if (var) var[i] = Pf[0] + Pf[P] + Pf[P * M] + Pf[P * M + P];
    }
    return ll;
}

/* the fast pass (kpass.h), one copy per state size */
static double *cache_A[2], *cache_Q[2], cache_lam[2] = {NAN, NAN};
static double *st_PH, *st_HX, *st_HPH, *st_SI, *st_E;
static void fast_alloc(void) {
    for (int c = 0; c < 2; c++) {
        cache_A[c] = calloc((size_t) n * P * P, sizeof(double)); cache_Q[c] = calloc((size_t) n * P * P, sizeof(double));
    }
    st_PH = malloc((size_t) n * M * sizeof(double)); st_HX = malloc(n * sizeof(double)); st_HPH = malloc(n * sizeof(double));
    st_SI = malloc(n * sizeof(double)); st_E = malloc(n * sizeof(double));
}
#define PN 1
#include "kpass.h"
#undef PN
#define PN 2
#include "kpass.h"
#undef PN
#define PN 3
#include "kpass.h"
#undef PN
static double pass(const Kern *k, const double *yt, const double *w, double *mean, double *var) {
    if (getenv("KALMAN_RTS")) return pass_rts(k, yt, w, mean, var);
    return P == 1 ? pass_1(k, yt, w, mean, var) : P == 2 ? pass_2(k, yt, w, mean, var) : pass_3(k, yt, w, mean, var);
}

/* ---- Laplace approximation ------------------------------------------------------------------------------ */

static double *F, *G1, *W, *YT, *MEAN, *VAR;   /* mode (warm start), dlogp, W, pseudo-obs, scratch */
static int have_f = 0;

static void lap_alloc(void) {
    F = calloc(n, sizeof(double)); G1 = malloc(n * sizeof(double)); W = malloc(n * sizeof(double));
    YT = malloc(n * sizeof(double)); MEAN = malloc(n * sizeof(double)); VAR = malloc(n * sizeof(double));
}

static void pseudo(const double *f) {
    for (int i = 0; i < n; i++) {
        if (D[i] <= 0) { W[i] = 0; G1[i] = 0; YT[i] = 0; continue; }
        const double s = 1 / (1 + exp(-f[i]));
        G1[i] = Y[i] - D[i] * s; W[i] = D[i] * s * (1 - s);
        YT[i] = f[i] + G1[i] / W[i];
    }
}

static double logp_y(const double *f) {
    double s = 0;
    for (int i = 0; i < n; i++) if (D[i] > 0) s += f[i] * Y[i] - D[i] * log1p(exp(f[i]));
    return s;
}

/* Newton to the mode; returns log q. Leaves pseudo-observations at the mode in YT, W (for the gradient). */
static int last_newton;
static double laplace(const double *th, int warm) {
    Kern k = kern_of(th);
    if (!warm || !have_f) memset(F, 0, n * sizeof(double));
    double ll = 0;
    int it;
    for (it = 0; it < 200; it++) {
        pseudo(F);
        ll = pass(&k, YT, W, MEAN, NULL);
        double dmax = 0;
        for (int i = 0; i < n; i++) dmax = fmax(dmax, fabs(MEAN[i] - F[i]));
        if (dmax < 1e-10) break;     /* converged: keep F, whose pseudo-observations and ll are current */
        const double step = it < 30 ? 1.0 : 0.5;       /* damp if slow */
        for (int i = 0; i < n; i++) F[i] += step * (MEAN[i] - F[i]);
    }
    last_newton = it + 1;
    have_f = 1;
    double s = 0, nobs = 0;
    for (int i = 0; i < n; i++) if (W[i] > 0) { s += G1[i] * G1[i] / (2 * W[i]) - 0.5 * log(W[i]); nobs++; }
    return logp_y(F) + ll + s + 0.5 * nobs * log(2 * M_PI);
}

/* gradient at the mode (call laplace() first, same theta) */
static void gradient(const double *th, double *g) {
    const double h = 1e-5;
    Kern k0 = kern_of(th);
    pass(&k0, YT, W, MEAN, VAR);          /* posterior variances at the mode */
    double *c = malloc(n * sizeof(double)), *mp = malloc(n * sizeof(double)), *mn = malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        if (D[i] <= 0) { c[i] = 0; continue; }
        const double s = 1 / (1 + exp(-F[i]));
        const double d3 = -D[i] * s * (1 - s) * (1 - 2 * s);
        c[i] = 0.5 * VAR[i] * d3;   /* d(-1/2 log|B|)/df_i = -1/2 var_i dW_i/df_i, dW/df = -d3 */
    }
    for (int p = 0; p < 4; p++) {
        double tp[4], tn[4]; memcpy(tp, th, sizeof tp); memcpy(tn, th, sizeof tn); tp[p] += h; tn[p] -= h;
        Kern kp = kern_of(tp), kn = kern_of(tn);
        const double lp = pass(&kp, YT, W, mp, NULL), ln = pass(&kn, YT, W, mn, NULL);
        double imp = 0;
        for (int i = 0; i < n; i++) imp += c[i] * (mp[i] - mn[i]) / (2 * h);
        g[p] = (lp - ln) / (2 * h) + imp;
    }
    free(c); free(mp); free(mn);
}

/* ---- dense check ---------------------------------------------------------------------------------------- */

static double matern(double r, double s, double l) {
    const double ar = fabs(r);
    if (nu == 1) return s * exp(-ar / l);
    if (nu == 3) { const double t = sqrt(3.0) * ar / l; return s * (1 + t) * exp(-t); }
    const double t = sqrt(5.0) * ar / l; return s * (1 + t + t * t / 3) * exp(-t);
}

/* dense Laplace (R&W Algorithm 3.1) on rows [lo, hi) */
static double dense_block(const double *th, int lo, int hi) {
    const int m = hi - lo;
    const double s1 = exp(th[0]), l1 = pow(10, th[1]), s2 = exp(th[2]), l2 = pow(10, th[3]);
    double *K = malloc(sizeof(double) * m * m), *B = malloc(sizeof(double) * m * m);
    double *f = calloc(m, sizeof(double)), *sw = malloc(m * sizeof(double)), *g = malloc(m * sizeof(double));
    double *b = malloc(m * sizeof(double)), *a = malloc(m * sizeof(double)), *t = malloc(m * sizeof(double));
    for (int j = 0; j < m; j++) for (int i = 0; i < m; i++) {
        const double r = X[lo + i] - X[lo + j];
        K[i + j * m] = matern(r, s1, l1) + matern(r, s2, l2);
    }
    double logq = 0, last = -INFINITY;
    for (int it = 0; it < 200; it++) {
        for (int i = 0; i < m; i++) {
            const double s = 1 / (1 + exp(-f[i])), w = D[lo + i] * s * (1 - s);
            sw[i] = sqrt(w); g[i] = Y[lo + i] - D[lo + i] * s; b[i] = w * f[i] + g[i];
        }
        for (int j = 0; j < m; j++) for (int i = 0; i < m; i++) B[i + j * m] = (i == j) + sw[i] * K[i + j * m] * sw[j];
        int info = 0;
        dpotrf_("L", (int[]){m}, B, (int[]){m}, &info);
        if (info) { fprintf(stderr, "dense: Cholesky failed\n"); exit(1); }
        /* a = b - sW L'\(L\(sW K b)) */
        cblas_dsymv(CblasColMajor, CblasLower, m, 1.0, K, m, b, 1, 0.0, t, 1);
        for (int i = 0; i < m; i++) t[i] *= sw[i];
        cblas_dtrsv(CblasColMajor, CblasLower, CblasNoTrans, CblasNonUnit, m, B, m, t, 1);
        cblas_dtrsv(CblasColMajor, CblasLower, CblasTrans, CblasNonUnit, m, B, m, t, 1);
        for (int i = 0; i < m; i++) a[i] = b[i] - sw[i] * t[i];
        cblas_dsymv(CblasColMajor, CblasLower, m, 1.0, K, m, a, 1, 0.0, f, 1);
        double lp = 0, ld = 0;
        for (int i = 0; i < m; i++) {
            lp += -0.5 * a[i] * f[i] + f[i] * Y[lo + i] - D[lo + i] * log1p(exp(f[i]));
            ld += log(B[i + i * m]);
        }
        logq = lp - ld;
        if (fabs(logq - last) < 1e-12 * fabs(logq)) break;
        last = logq;
    }
    free(K); free(B); free(f); free(sw); free(g); free(b); free(a); free(t);
    return logq;
}

/* ---- BFGS (as in abgp.c) -------------------------------------------------------------------------------- */

static const double LO[4] = {-8, 1, -8, 1}, HI[4] = {3, 5, 3, 7};

static double value_grad(const double *th, double *g) {
    const double v = laplace(th, 1);
    if (g) gradient(th, g);
    return v;
}

/*
 * Projected BFGS (maximizing) in the box [LO, HI]: a coordinate at a bound whose gradient points out of the box is
 * held fixed (its direction and gradient are zeroed, and the inverse Hessian is reset when that set changes);
 * trial points are clipped into the box; convergence is judged on the projected gradient.
 */
static double bfgs(double *th, int maxit) {
    double H[16], g[4], gp[4], gn[4], thn[4], s[4], yv[4], dir[4];
    int fixed[4] = {0}, fixed_prev[4] = {0};
    for (int i = 0; i < 4; i++) th[i] = fmin(HI[i], fmax(LO[i], th[i]));
    for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? 1e-6 : 0;
    double v = value_grad(th, g);
    for (int it = 0; it < maxit; it++) {
        int changed = 0;
        for (int i = 0; i < 4; i++) {
            fixed[i] = (th[i] <= LO[i] && g[i] < 0) || (th[i] >= HI[i] && g[i] > 0);
            changed |= fixed[i] != fixed_prev[i]; fixed_prev[i] = fixed[i];
            gp[i] = fixed[i] ? 0 : g[i];
        }
        if (changed) for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? 1e-6 : 0;
        for (int i = 0; i < 4; i++) { dir[i] = 0; if (!fixed[i]) for (int j = 0; j < 4; j++) dir[i] += H[i * 4 + j] * gp[j]; }
        double slope = 0; for (int i = 0; i < 4; i++) slope += dir[i] * gp[i];
        if (slope <= 0) {
            for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? 1e-6 : 0;
            for (int i = 0; i < 4; i++) dir[i] = 1e-6 * gp[i];
        }
        double step = 1, vn = NAN;
        for (int ls = 0; ls < 30; ls++) {
            double gain = 0;
            for (int i = 0; i < 4; i++) { thn[i] = fmin(HI[i], fmax(LO[i], th[i] + step * dir[i])); gain += g[i] * (thn[i] - th[i]); }
            vn = value_grad(thn, NULL);                /* gradient only once the step is accepted */
            if (!isnan(vn) && gain > 0 && vn >= v + 1e-4 * gain) { gradient(thn, gn); break; }
            step *= 0.5; vn = NAN;
        }
        if (isnan(vn)) { laplace(th, 1); break; }
        for (int i = 0; i < 4; i++) { s[i] = thn[i] - th[i]; yv[i] = -(gn[i] - g[i]); }
        double sy = 0; for (int i = 0; i < 4; i++) sy += s[i] * yv[i];
        if (sy > 1e-12) {
            if (H[0] == 1e-6) { double yy = 0; for (int i = 0; i < 4; i++) yy += yv[i] * yv[i]; for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? sy / yy : 0; }
            double Hy[4], yHy = 0;
            for (int i = 0; i < 4; i++) { Hy[i] = 0; for (int j = 0; j < 4; j++) Hy[i] += H[i * 4 + j] * yv[j]; yHy += yv[i] * Hy[i]; }
            for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++)
                H[i * 4 + j] += (sy + yHy) * s[i] * s[j] / (sy * sy) - (Hy[i] * s[j] + s[i] * Hy[j]) / sy;
        }
        const double dv = vn - v;
        memcpy(th, thn, sizeof thn); memcpy(g, gn, sizeof gn); v = vn;
        double gmax = 0;
        for (int i = 0; i < 4; i++) {
            const int out = (th[i] <= LO[i] && g[i] < 0) || (th[i] >= HI[i] && g[i] > 0);
            if (!out) gmax = fmax(gmax, fabs(g[i]));
        }
        if (getenv("KALMAN_VERBOSE"))
            fprintf(stderr, "  it %2d logp %.4f a %.4f b %.1f c %.4f d %.1f |projected g| %.3g\n", it, v, th[0], pow(10, th[1]), th[2], pow(10, th[3]), gmax);
        if (gmax < 1e-3 || (dv < 1e-8 && it > 3)) break;
    }
    return v;
}

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: kalman eval|eval-tiles|dense|dense-tiles|grad|fit|predict FILE a b c d\n"); return 1; }
    if (getenv("KALMAN_NU")) nu = atoi(getenv("KALMAN_NU"));
    if (nu != 1 && nu != 3 && nu != 5) { fprintf(stderr, "KALMAN_NU must be 1, 3 or 5\n"); return 1; }
    P = (nu + 1) / 2; M = 2 * P;
    const char *mode = argv[1];
    const int tiles = strstr(mode, "-tiles") != NULL;
    load(argv[2], tiles);
    work_alloc(); lap_alloc(); fast_alloc();
    double th[4] = {atof(argv[3]), log10(atof(argv[4])), atof(argv[5]), log10(atof(argv[6]))};
    int nseg = 0; for (int i = 0; i < n; i++) nseg += seg[i];
    fprintf(stderr, "rows %d, sequences %d, nu %d/2\n", n, nseg, nu);
    const double t0 = now();
    if (!strncmp(mode, "eval", 4)) {
        const double v = laplace(th, 0);
        printf("logq %.6f newton %d time %.3f s\n", v, last_newton, now() - t0);
    } else if (!strncmp(mode, "dense", 5)) {
        double s = 0;
        for (int i = 0; i < n; ) { int j = i + 1; while (j < n && !seg[j]) j++; s += dense_block(th, i, j); i = j; }
        printf("dense logq %.6f time %.3f s\n", s, now() - t0);
    } else if (!strcmp(mode, "grad") || !strcmp(mode, "grad-tiles")) {
        const double v = laplace(th, 0);
        double g[4]; gradient(th, g);
        printf("logq %.6f\n", v);
        for (int p = 0; p < 4; p++) {
            const double h = 1e-4;
            double tp[4], tn[4]; memcpy(tp, th, sizeof tp); memcpy(tn, th, sizeof tn); tp[p] += h; tn[p] -= h;
            const double fd = (laplace(tp, 0) - laplace(tn, 0)) / (2 * h);
            printf("param %d: gradient %.6f  finite difference of log q %.6f\n", p, g[p], fd);
        }
    } else if (!strcmp(mode, "fit") || !strcmp(mode, "fit-tiles")) {
        const double v = bfgs(th, 200);
        if (th[1] > th[3]) { double t = th[0]; th[0] = th[2]; th[2] = t; t = th[1]; th[1] = th[3]; th[3] = t; }
        printf("fit logq %.6f a %.6f b %.3f c %.6f d %.3f time %.2f s passes %ld\n", v, th[0], pow(10, th[1]), th[2], pow(10, th[3]), now() - t0, n_pass);
        printf("params\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n", th[0], pow(10, th[1]), th[2], pow(10, th[3]), v);
    } else if (!strcmp(mode, "check-pass")) {
        laplace(th, 0);
        Kern k = kern_of(th);
        double *m2 = malloc(n * sizeof(double)), *v2 = malloc(n * sizeof(double));
        const double l1 = pass(&k, YT, W, MEAN, VAR), l2 = pass_rts(&k, YT, W, m2, v2);
        double dm = 0, dv = 0;
        for (int i = 0; i < n; i++) { dm = fmax(dm, fabs(MEAN[i] - m2[i])); dv = fmax(dv, fabs(VAR[i] - v2[i]) / v2[i]); }
        printf("loglik fast %.10f rts %.10f; max |mean diff| %.3g, max relative var diff %.3g\n", l1, l2, dm, dv);
        int reps = 20; double t1 = now(); for (int r = 0; r < reps; r++) pass(&k, YT, W, MEAN, NULL);
        double t2 = now(); for (int r = 0; r < reps; r++) pass_rts(&k, YT, W, m2, NULL);
        double t3 = now(); for (int r = 0; r < reps; r++) pass(&k, YT, W, MEAN, VAR);
        double t4 = now(); for (int r = 0; r < reps; r++) pass_rts(&k, YT, W, m2, v2);
        double t5 = now();
        printf("ms per pass: mean only fast %.2f rts %.2f; with variance fast %.2f rts %.2f\n",
               1e3 * (t2 - t1) / reps, 1e3 * (t3 - t2) / reps, 1e3 * (t4 - t3) / reps, 1e3 * (t5 - t4) / reps);
    } else if (!strcmp(mode, "predict")) {
        laplace(th, 0);
        Kern k = kern_of(th);
        pass(&k, YT, W, MEAN, VAR);
        /* leave-one-out at observed rows: remove the row's own pseudo-observation from its posterior (cavity) */
        printf("pos\tmean\tsd\tloo.mean\tloo.sd\n");
        for (int i = 0; i < n; i++) {
            double lm = MEAN[i], lv = VAR[i];
            if (W[i] > 0) { lv = 1 / (1 / VAR[i] - W[i]); lm = lv * (MEAN[i] / VAR[i] - W[i] * YT[i]); }
            printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n", X[i], MEAN[i], sqrt(VAR[i]), lm, sqrt(lv));
        }
        fprintf(stderr, "time %.3f s\n", now() - t0);
    } else { fprintf(stderr, "unknown mode %s\n", mode); return 1; }
    return 0;
}
