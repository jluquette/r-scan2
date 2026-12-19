/*
 * abgp.c: prototype of a gradient-based fit of SCAN2's allele balance (AB) model.
 *
 * The model (r-scan2 R/fitting.R, src/laplace.c): along a chromosome, hap1 read counts y at het SNPs are
 * Binomial(d, logistic(f)), f ~ GP(0, K), K(r) = exp(a - r^2/b^2) + exp(c - r^2/d^2). The log marginal
 * likelihood is approximated by the Laplace method (Rasmussen & Williams, Algorithm 3.1) independently in
 * tiles of 100 consecutive SNPs, and summed. SCAN2 fits (a, log10 b, c, log10 d) by refined random search
 * (4 x 20,000 evaluations). Here: the same objective, its analytic gradient (R&W Algorithm 5.1), and BFGS
 * from several starts, with each tile's Newton iterations warm-started from its last mode.
 *
 * Usage:
 *   abgp eval TILES.tsv a b c d          objective as r-scan2 computes it (Newton from f = 0)
 *   abgp grad TILES.tsv a b c d          objective and gradient; checks the gradient by finite differences
 *   abgp random TILES.tsv N SEED         N random evaluations in SCAN2's initial box (timing)
 *   abgp fit TILES.tsv NSTARTS SEED      BFGS from NSTARTS random starts in the initial box
 * TILES.tsv: pos, hap1, hap2, tile (header line), tiles of consecutive rows.
 */
#define ACCELERATE_NEW_LAPACK 1
#include <Accelerate/Accelerate.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    int n;
    double *x, *y, *d;
    double *f;          /* warm-start mode */
    int have_f;
} Tile;

/* kernel shape of both components (ABGP_KERNEL): 0 SCAN2's Gaussian exp(-r^2/l^2); 1, 3, 5: Matern nu = 1/2,
 * 3/2, 5/2 with s = sqrt(2 nu) r / l. kern() returns k/amplitude and, in *dl, d(k/amplitude)/d log10(l). */
static int kernel = 0;
static inline double kern(double r, double l, double *dl) {
    const double ar = fabs(r);
    switch (kernel) {
    case 1: { const double s = ar / l, e = exp(-s); *dl = e * s * M_LN10; return e; }
    case 3: { const double s = sqrt(3.0) * ar / l, e = exp(-s); *dl = e * s * s * M_LN10; return (1 + s) * e; }
    case 5: { const double s = sqrt(5.0) * ar / l, e = exp(-s); *dl = e * s * s * (1 + s) / 3 * M_LN10; return (1 + s + s * s / 3) * e; }
    default: { const double q = r * r / (l * l), e = exp(-q); *dl = e * 2 * q * M_LN10; return e; }
    }
}

static Tile *tiles;
static int ntiles;
static long n_evals, n_newton;
static int warm = 1;
static double dbg_s1[4], dbg_s23[4];

/* initial search box of r-scan2: a, log10 b, c, log10 d */
static const double LO[4] = {-7, 2, -7, 2}, HI[4] = {2, 4, 2, 6};

static void load(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror(path); exit(1); }
    char line[512];
    fgets(line, sizeof line, fp);
    int cap = 64, cur = -1, last = -999;
    tiles = calloc(cap, sizeof(Tile));
    double pos, h1, h2; int t;
    while (fscanf(fp, "%lf\t%lf\t%lf\t%d", &pos, &h1, &h2, &t) == 4) {
        if (t != last) {
            if (++cur == cap) { cap *= 2; tiles = realloc(tiles, cap * sizeof(Tile)); }
            memset(&tiles[cur], 0, sizeof(Tile));
            tiles[cur].x = malloc(128 * sizeof(double));
            tiles[cur].y = malloc(128 * sizeof(double));
            tiles[cur].d = malloc(128 * sizeof(double));
            tiles[cur].f = calloc(128, sizeof(double));
            last = t;
        }
        Tile *T = &tiles[cur];
        if (T->n == 128) { fprintf(stderr, "tile too long\n"); exit(1); }
        T->x[T->n] = pos; T->y[T->n] = h1; T->d[T->n] = h1 + h2; T->n++;
    }
    ntiles = cur + 1;
    fclose(fp);
}

static double now(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/*
 * One tile: Laplace approximation of log p(y | theta) (without the binomial coefficients, as r-scan2) and,
 * if grad, its gradient with respect to (a, log10 b, c, log10 d). Matrices are column-major n x n.
 * exact_scan2: Newton from f = 0 with r-scan2's stopping rule (relative change of logp < sqrt(eps)).
 */
static double tile_logp(Tile *T, const double *th, double *grad, int exact_scan2) {
    const int n = T->n;
    const double a = th[0], b = pow(10, th[1]), c = th[2], dd = pow(10, th[3]);
    static double K[128 * 128], K1[128 * 128], K2[128 * 128], L[128 * 128], M[128 * 128], D1[128 * 128], D2[128 * 128];
    double f[128], sw[128], g[128], bvec[128], u[128], av[128];
    const double ea = exp(a), ec = exp(c);
    for (int j = 0; j < n; j++) {
        for (int i = j; i < n; i++) {
            const double r = T->x[i] - T->x[j], r2 = r * r;
            double d1, d2;
            const double k1 = ea * kern(r, b, &d1), k2 = ec * kern(r, dd, &d2);
            (void) r2;
            D1[i + j * n] = D1[j + i * n] = ea * d1;
            D2[i + j * n] = D2[j + i * n] = ec * d2;
            K1[i + j * n] = K1[j + i * n] = k1;
            K2[i + j * n] = K2[j + i * n] = k2;
            K[i + j * n] = K[j + i * n] = k1 + k2;
        }
    }
    for (int i = 0; i < n; i++) f[i] = (warm && !exact_scan2 && T->have_f) ? T->f[i] : 0.0;

    double logp = -1, last = -INFINITY;
    int it = 0;
    const double tol = sqrt(2.2e-16);
    for (;;) {
        it++;
        /* W, gradient of log lik, A = I + sqrtW K sqrtW, b = W f + g */
        for (int i = 0; i < n; i++) {
            const double s = 1.0 / (1.0 + exp(-f[i]));
            const double w = T->d[i] * s * (1 - s);
            sw[i] = sqrt(w);
            g[i] = T->y[i] - T->d[i] * s;
            bvec[i] = w * f[i] + g[i];
        }
        for (int j = 0; j < n; j++)
            for (int i = j; i < n; i++)
                L[i + j * n] = sw[i] * sw[j] * K[i + j * n] + (i == j);
        __LAPACK_int nn = n, info, one = 1;
        dpotrf_("L", &nn, L, &nn, &info);
        if (info) return NAN;
        /* av = b - sqrtW L' \ (L \ (sqrtW K b)) */
        cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, K, n, bvec, 1, 0.0, u, 1);
        for (int i = 0; i < n; i++) u[i] *= sw[i];
        dpotrs_("L", &nn, &one, L, &nn, u, &nn, &info);
        for (int i = 0; i < n; i++) av[i] = bvec[i] - sw[i] * u[i];
        double fold[128];
        memcpy(fold, f, n * sizeof(double));
        cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, K, n, av, 1, 0.0, f, 1);
        double df = 0;
        for (int i = 0; i < n; i++) df = fmax(df, fabs(f[i] - fold[i]));
        last = logp;
        logp = 0;
        for (int i = 0; i < n; i++)
            logp += -av[i] * f[i] / 2.0 + (f[i] * T->y[i] - T->d[i] * log1p(exp(f[i]))) - log(L[i + i * n]);
        n_newton++;
        if (exact_scan2 ? !(fabs((logp - last) / logp) > tol && it < 50) : (df < 1e-9 || it >= 100)) break;
    }
    if (!exact_scan2) { memcpy(T->f, f, n * sizeof(double)); T->have_f = 1; }
    if (!grad) return logp;

    /* R&W Algorithm 5.1 at the mode f (recompute W, L, a there). */
    double d3[128], s2[128];
    for (int i = 0; i < n; i++) {
        const double s = 1.0 / (1.0 + exp(-f[i]));
        const double w = T->d[i] * s * (1 - s);
        sw[i] = sqrt(w);
        g[i] = T->y[i] - T->d[i] * s;
        bvec[i] = w * f[i] + g[i];
        d3[i] = -T->d[i] * s * (1 - s) * (1 - 2 * s);
    }
    for (int j = 0; j < n; j++)
        for (int i = j; i < n; i++)
            L[i + j * n] = sw[i] * sw[j] * K[i + j * n] + (i == j);
    __LAPACK_int nn = n, info, one = 1;
    dpotrf_("L", &nn, L, &nn, &info);
    if (info) return NAN;
    cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, K, n, bvec, 1, 0.0, u, 1);
    for (int i = 0; i < n; i++) u[i] *= sw[i];
    dpotrs_("L", &nn, &one, L, &nn, u, &nn, &info);
    for (int i = 0; i < n; i++) av[i] = bvec[i] - sw[i] * u[i];
    /* R = sqrtW (L L')^{-1} sqrtW: invert from the factor, scale */
    double R[128 * 128];
    memcpy(R, L, sizeof(double) * n * n);
    dpotri_("L", &nn, R, &nn, &info);
    for (int j = 0; j < n; j++)
        for (int i = j; i < n; i++) {
            const double v = sw[i] * sw[j] * R[i + j * n];
            R[i + j * n] = R[j + i * n] = v;
        }
    /* C = L \ (sqrtW K); diag(C'C) */
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) M[i + j * n] = sw[i] * K[i + j * n];
    cblas_dtrsm(CblasColMajor, CblasLeft, CblasLower, CblasNoTrans, CblasNonUnit, n, n, 1.0, L, n, M, n);
    for (int j = 0; j < n; j++) {
        double cc = 0;
        for (int i = 0; i < n; i++) cc += M[i + j * n] * M[i + j * n];
        s2[j] = -0.5 * (K[j + j * n] - cc) * d3[j];
    }
    /* derivatives of K: dK/da = K1, dK/dlog10b = K1 * 2 r^2/b^2 ln10, same for c, d */
    for (int p = 0; p < 4; p++) {
        const double *Kp = p < 2 ? K1 : K2;
        const double len2 = p < 2 ? b * b : dd * dd;
        double C[128 * 128];
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) {
                (void) len2;
                C[i + j * n] = (p % 2 == 0) ? Kp[i + j * n] : (p < 2 ? D1 : D2)[i + j * n];
            }
        double Ca[128], tr = 0, aCa = 0, bj[128], Rb[128], KRb[128];
        cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, C, n, av, 1, 0.0, Ca, 1);
        for (int i = 0; i < n; i++) aCa += av[i] * Ca[i];
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) tr += R[i + j * n] * C[j + i * n];
        const double s1 = 0.5 * aCa - 0.5 * tr;
        cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, C, n, g, 1, 0.0, bj, 1);
        cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, R, n, bj, 1, 0.0, Rb, 1);
        cblas_dsymv(CblasColMajor, CblasLower, n, 1.0, K, n, Rb, 1, 0.0, KRb, 1);
        double s23 = 0;
        for (int i = 0; i < n; i++) s23 += s2[i] * (bj[i] - KRb[i]);
        grad[p] = s1 - s23;   /* sign checked against finite differences (see dev notes) */
        if (getenv("ABGP_PARTS")) { dbg_s1[p] += s1; dbg_s23[p] += s23; }
    }
    return logp;
}

/* Sum over tiles; the gradient is that of R&W's log q at each tile's mode. */
static double total(const double *th, double *grad, int exact_scan2) {
    double s = 0, gt[4] = {0, 0, 0, 0}, gi[4];
    n_evals++;
    for (int t = 0; t < ntiles; t++) {
        const double v = tile_logp(&tiles[t], th, grad ? gi : NULL, exact_scan2);
        if (isnan(v)) return NAN;
        s += v;
        if (grad) for (int p = 0; p < 4; p++) gt[p] += gi[p];
    }
    if (grad) memcpy(grad, gt, sizeof gt);
    return s;
}

static double urand(void) { return (double) random() / 2147483648.0; }

/* fit3: keep parameters inside the grid search's starting box [LO, HI] (projected BFGS) */
static int hard = 0;
static void clamp(double *th) { if (hard) for (int p = 0; p < 4; p++) th[p] = fmin(HI[p], fmax(LO[p], th[p])); }
/* zero the components of v that would push th out of the box (v is an ascent direction or the gradient) */
static void project(const double *th, double *v) {
    if (hard) for (int p = 0; p < 4; p++)
        if ((th[p] <= LO[p] + 1e-12 && v[p] < 0) || (th[p] >= HI[p] - 1e-12 && v[p] > 0)) v[p] = 0;
}

static int inbox(const double *th) {
    for (int p = 0; p < 4; p++) if (th[p] < LO[p] - 1 || th[p] > HI[p] + 1) return 0;
    return 1;
}

/* BFGS on -logp with backtracking (Armijo) line search; returns logp at the end. */
static double bfgs(double *th, int maxit, int verbose) {
    double H[16], g[4], gn[4], thn[4], s[4], yv[4], dir[4];
    for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? 1e-6 : 0;
    double v = total(th, g, 0);
    if (isnan(v)) return NAN;
    for (int it = 0; it < maxit; it++) {
        /* minimise -v: gradient of -v is -g; direction = H g */
        for (int i = 0; i < 4; i++) { dir[i] = 0; for (int j = 0; j < 4; j++) dir[i] += H[i * 4 + j] * g[j]; }
        project(th, dir);
        double slope = 0; for (int i = 0; i < 4; i++) slope += dir[i] * g[i];
        if (slope <= 0) { for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? 1e-6 : 0; continue; }
        double step = 1, vn = NAN;
        for (int ls = 0; ls < 30; ls++) {
            for (int i = 0; i < 4; i++) thn[i] = th[i] + step * dir[i];
            clamp(thn);
            double sl = slope;   /* with clipping, use the actual step for the Armijo test */
            if (hard) { sl = 0; for (int i = 0; i < 4; i++) sl += (thn[i] - th[i]) * g[i]; sl /= step; }
            if (inbox(thn)) {
                vn = total(thn, gn, 0);
                if (!isnan(vn) && vn >= v + 1e-4 * step * sl) break;
            }
            step *= 0.5; vn = NAN;
        }
        if (isnan(vn)) break;
        for (int i = 0; i < 4; i++) { s[i] = thn[i] - th[i]; yv[i] = -(gn[i] - g[i]); }
        double sy = 0; for (int i = 0; i < 4; i++) sy += s[i] * yv[i];
        if (sy > 1e-12) {
            if (it == 0) {   /* scale the first H */
                double yy = 0; for (int i = 0; i < 4; i++) yy += yv[i] * yv[i];
                for (int i = 0; i < 16; i++) H[i] = (i % 5 == 0) ? sy / yy : 0;
            }
            double Hy[4], yHy = 0;
            for (int i = 0; i < 4; i++) { Hy[i] = 0; for (int j = 0; j < 4; j++) Hy[i] += H[i * 4 + j] * yv[j]; yHy += yv[i] * Hy[i]; }
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++)
                    H[i * 4 + j] += (sy + yHy) * s[i] * s[j] / (sy * sy) - (Hy[i] * s[j] + s[i] * Hy[j]) / sy;
        }
        const double dv = vn - v;
        memcpy(th, thn, sizeof thn); memcpy(g, gn, sizeof gn); v = vn;
        double pg[4]; memcpy(pg, g, sizeof pg); project(th, pg);
        double gmax = 0; for (int i = 0; i < 4; i++) gmax = fmax(gmax, fabs(pg[i]));
        if (verbose)
            fprintf(stderr, "  it %2d logp %.4f a %.4f lb %.4f c %.4f ld %.4f |g| %.3g\n", it, v, th[0], th[1], th[2], th[3], gmax);
        if (dv < 1e-6 * fabs(v) * 1e-3 && gmax < 1e-2) break;
        if (dv < 1e-9 && it > 3) break;
    }
    return v;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: see source\n"); return 1; }
    if (getenv("ABGP_KERNEL")) kernel = atoi(getenv("ABGP_KERNEL"));
    load(argv[2]);
    if (!strcmp(argv[1], "eval") || !strcmp(argv[1], "grad")) {
        double th[4] = {atof(argv[3]), log10(atof(argv[4])), atof(argv[5]), log10(atof(argv[6]))};
        printf("tiles %d\n", ntiles);
        printf("scan2 objective (Newton from 0): %.6f\n", total(th, NULL, 1));
        if (!strcmp(argv[1], "grad")) {
            double g[4];
            const double v = total(th, g, 0);
            printf("parts s1: %.4f %.4f %.4f %.4f  s2.s3: %.4f %.4f %.4f %.4f\n", dbg_s1[0], dbg_s1[1], dbg_s1[2], dbg_s1[3], dbg_s23[0], dbg_s23[1], dbg_s23[2], dbg_s23[3]);
            printf("objective at mode: %.6f\ngradient: %.6f %.6f %.6f %.6f\n", v, g[0], g[1], g[2], g[3]);
            for (int p = 0; p < 4; p++) {
                double tp[4], tm[4]; memcpy(tp, th, sizeof tp); memcpy(tm, th, sizeof tm);
                const double h = 1e-4; tp[p] += h; tm[p] -= h;
                warm = 0;
                const double fd = (total(tp, NULL, 0) - total(tm, NULL, 0)) / (2 * h);
                warm = 1;
                printf("  param %d: analytic %.6f finite difference %.6f\n", p, g[p], fd);
            }
        }
        return 0;
    }
    if (!strcmp(argv[1], "random")) {
        const int N = atoi(argv[3]); srandom(atoi(argv[4]));
        const double t0 = now(); double best = -INFINITY;
        for (int k = 0; k < N; k++) {
            double th[4]; for (int p = 0; p < 4; p++) th[p] = LO[p] + (HI[p] - LO[p]) * urand();
            const double v = total(th, NULL, 1);
            if (v > best) best = v;
        }
        const double dt = now() - t0;
        printf("random: %d evaluations in %.2f s (%.2f ms each, %.1f Newton steps per tile), best %.4f\n",
               N, dt, 1e3 * dt / N, (double) n_newton / N / ntiles, best);
        return 0;
    }
    if (!strcmp(argv[1], "fit")) {
        const int S = atoi(argv[3]); srandom(atoi(argv[4]));
        const double t0 = now(); double best = -INFINITY, bth[4];
        for (int k = 0; k < S; k++) {
            double th[4]; for (int p = 0; p < 4; p++) th[p] = LO[p] + (HI[p] - LO[p]) * urand();
            for (int t = 0; t < ntiles; t++) tiles[t].have_f = 0;
            const long e0 = n_evals;
            const double v = bfgs(th, 200, getenv("ABGP_VERBOSE") != NULL);
            printf("start %d: logp %.4f a %.4f b %.1f c %.4f d %.1f evals %ld\n", k, v, th[0], pow(10, th[1]), th[2], pow(10, th[3]), n_evals - e0);
            if (v > best) { best = v; memcpy(bth, th, sizeof th); }
        }
        const double dt = now() - t0;
        printf("best: logp %.4f a %.4f b %.1f c %.4f d %.1f; scan2 objective there %.4f\n", best, bth[0], pow(10, bth[1]), bth[2], pow(10, bth[3]), total(bth, NULL, 1));
        printf("time %.2f s, evaluations %ld, Newton steps per tile per evaluation %.1f\n", dt, n_evals - 1, (double) n_newton / n_evals / ntiles);
        return 0;
    }
    if (!strcmp(argv[1], "cmp")) {
        /* posterior mode of the allele balance logistic(f) at every training SNP under two parameter sets */
        double t1[4] = {atof(argv[3]), log10(atof(argv[4])), atof(argv[5]), log10(atof(argv[6]))};
        double t2[4] = {atof(argv[7]), log10(atof(argv[8])), atof(argv[9]), log10(atof(argv[10]))};
        double mx = 0, sum = 0; long n = 0;
        for (int t = 0; t < ntiles; t++) {
            Tile *T = &tiles[t]; double f1[128];
            T->have_f = 0; tile_logp(T, t1, NULL, 0); memcpy(f1, T->f, T->n * sizeof(double));
            T->have_f = 0; tile_logp(T, t2, NULL, 0);
            for (int i = 0; i < T->n; i++) {
                const double d = fabs(1 / (1 + exp(-f1[i])) - 1 / (1 + exp(-T->f[i])));
                mx = fmax(mx, d); sum += d; n++;
            }
        }
        printf("allele balance at %ld training SNPs: mean |difference| %.2e, max %.2e\n", n, sum / n, mx);
        return 0;
    }
    if (!strcmp(argv[1], "fit3")) { hard = 1; argv[1] = "fit2"; }
    if (!strcmp(argv[1], "fit2")) {
        /* NR random points (SCAN2's objective, cheap Newton from 0), then BFGS from the best NT of them */
        const int NR = atoi(argv[3]), NT = atoi(argv[4]); srandom(atoi(argv[5]));
        const double t0 = now();
        double (*pts)[5] = malloc(sizeof(double[5]) * NR);
        for (int k = 0; k < NR; k++) {
            for (int p = 0; p < 4; p++) pts[k][p] = LO[p] + (HI[p] - LO[p]) * urand();
            if (pts[k][1] > pts[k][3]) {   /* the model is symmetric in (a, b) <-> (c, d): keep b <= d */
                double t = pts[k][0]; pts[k][0] = pts[k][2]; pts[k][2] = t;
                t = pts[k][1]; pts[k][1] = pts[k][3]; pts[k][3] = t;
            }
            pts[k][4] = total(pts[k], NULL, 1);
            if (isnan(pts[k][4])) pts[k][4] = -INFINITY;
        }
        const long e_rand = n_evals;
        double best = -INFINITY, bth[4];
        for (int k = 0; k < NT; k++) {
            int bi = 0;
            for (int i = 1; i < NR; i++) if (pts[i][4] > pts[bi][4]) bi = i;
            double th[4]; memcpy(th, pts[bi], sizeof th); pts[bi][4] = -INFINITY;
            for (int t = 0; t < ntiles; t++) tiles[t].have_f = 0;
            const double v = bfgs(th, 200, 0);
            if (v > best) { best = v; memcpy(bth, th, sizeof th); }
        }
        if (bth[1] > bth[3]) { double t = bth[0]; bth[0] = bth[2]; bth[2] = t; t = bth[1]; bth[1] = bth[3]; bth[3] = t; }
        const double dt = now() - t0;
        printf("fit2 %d random + BFGS from best %d: logp %.4f a %.4f b %.1f c %.4f d %.1f; time %.2f s; evaluations %ld random + %ld BFGS\n",
               NR, NT, best, bth[0], pow(10, bth[1]), bth[2], pow(10, bth[3]), dt, e_rand, n_evals - e_rand);
        printf("params\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n", bth[0], pow(10, bth[1]), bth[2], pow(10, bth[3]), best);
        return 0;
    }
    return 1;
}
