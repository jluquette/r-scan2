/*
 * kpass.h: the Kalman pass of kalman.c for a fixed state size PN per Matern component (PN = nu + 1/2), so that the
 * small matrix loops have constant bounds; kalman.c includes this file once for each of PN = 1, 2, 3.
 *
 * Forward: Kalman filter on the pseudo-observations, with the block-diagonal transition applied block by block.
 * Backward: the modified Bryson-Frazier smoother. It needs no matrix inverse, and for the posterior mean of
 * f = H z only O(state) work per row:
 *   lambda^_k = H' e_k + (I - K_k H)' lambda~_k,  lambda~_{k-1} = A_k' lambda^_k,   H z_k|n = H zp_k + (Pp_k H')' lambda^_k
 *   Lambda^_k = H' H / S_k + (I - K_k H)' Lambda~_k (I - K_k H),  Lambda~_{k-1} = A_k' Lambda^_k A_k,
 *   var(f_k | all) = H Pp_k H' - (Pp_k H')' Lambda^_k (Pp_k H')
 * (e_k = innovation / S_k, K_k = Pp_k H' / S_k). Only H zp, Pp H' (and S, e) are stored per row.
 *
 * Transition matrices depend only on each component's lambda and the gaps, so they are cached per component
 * (normalized to unit variance; Q is scaled by the component's variance when used): Newton steps and the finite
 * differences in the amplitudes reuse them.
 */
#define MN (2 * PN)
#define CAT2(a, b) a##b
#define CAT(a, b) CAT2(a, b)
#define FN(name) CAT(name, PN)

static void FN(trans_cache_)(const Kern *k) {
    double Pn[PN * PN], N[PN * PN], N2[PN * PN];
    comp_mats(Pn, N);
    for (int i = 0; i < PN; i++)
        for (int j = 0; j < PN; j++) { double s = 0; for (int l = 0; l < PN; l++) s += N[i * PN + l] * N[l * PN + j]; N2[i * PN + j] = s; }
    for (int c = 0; c < 2; c++) {
        if (cache_lam[c] == k->lam[c]) continue;
        double *A = cache_A[c], *Q = cache_Q[c];
        for (int i = 1; i < n; i++) {
            if (seg[i]) continue;
            const double t = k->lam[c] * (X[i] - X[i - 1]), e = exp(-t);
            double *Ac = A + (size_t) i * PN * PN, *Qc = Q + (size_t) i * PN * PN, tmp[PN * PN];
            for (int r = 0; r < PN; r++)
                for (int j = 0; j < PN; j++)
                    Ac[r * PN + j] = e * ((r == j) + N[r * PN + j] * t + N2[r * PN + j] * t * t / 2);
            for (int r = 0; r < PN; r++)
                for (int j = 0; j < PN; j++) { double s = 0; for (int l = 0; l < PN; l++) s += Ac[r * PN + l] * Pn[l * PN + j]; tmp[r * PN + j] = s; }
            for (int r = 0; r < PN; r++)
                for (int j = 0; j < PN; j++) { double s = 0; for (int l = 0; l < PN; l++) s += tmp[r * PN + l] * Ac[j * PN + l]; Qc[r * PN + j] = Pn[r * PN + j] - s; }
        }
        cache_lam[c] = k->lam[c];
    }
}

static double FN(pass_)(const Kern *k, const double *yt, const double *w, double *mean, double *var) {
    FN(trans_cache_)(k);
    double Pn[PN * PN], N[PN * PN];
    comp_mats(Pn, N);
    const double s[2] = {k->s[0], k->s[1]};
    double xq[MN], Pq[MN * MN];
    double ll = 0;
    n_pass++;
    for (int i = 0; i < n; i++) {
        double xp[MN], Pp[MN * MN];
        if (seg[i]) {
            memset(xp, 0, sizeof xp); memset(Pp, 0, sizeof Pp);
            for (int c = 0; c < 2; c++)
                for (int r = 0; r < PN; r++)
                    for (int j = 0; j < PN; j++) Pp[(c * PN + r) * MN + c * PN + j] = s[c] * Pn[r * PN + j];
        } else {
            const double *A[2] = {cache_A[0] + (size_t) i * PN * PN, cache_A[1] + (size_t) i * PN * PN};
            const double *Q[2] = {cache_Q[0] + (size_t) i * PN * PN, cache_Q[1] + (size_t) i * PN * PN};
            double T[MN * MN];
            for (int c = 0; c < 2; c++)
                for (int r = 0; r < PN; r++) {
                    double sx = 0;
                    for (int l = 0; l < PN; l++) sx += A[c][r * PN + l] * xq[c * PN + l];
                    xp[c * PN + r] = sx;
                    for (int j = 0; j < MN; j++) {
                        double st = 0;
                        for (int l = 0; l < PN; l++) st += A[c][r * PN + l] * Pq[(c * PN + l) * MN + j];
                        T[(c * PN + r) * MN + j] = st;
                    }
                }
            for (int r = 0; r < MN; r++)
                for (int d = 0; d < 2; d++)
                    for (int j = 0; j < PN; j++) {
                        double sp = 0;
                        for (int l = 0; l < PN; l++) sp += T[r * MN + d * PN + l] * A[d][j * PN + l];
                        Pp[r * MN + d * PN + j] = sp;
                    }
            for (int d = 0; d < 2; d++)
                for (int r = 0; r < PN; r++)
                    for (int j = 0; j < PN; j++) Pp[(d * PN + r) * MN + d * PN + j] += s[d] * Q[d][r * PN + j];
        }
        double *PH = st_PH + (size_t) i * MN;
        for (int r = 0; r < MN; r++) PH[r] = Pp[r * MN] + Pp[r * MN + PN];
        const double hx = xp[0] + xp[PN], hph = PH[0] + PH[PN];
        st_HX[i] = hx; st_HPH[i] = hph;
        if (w[i] > 0) {
            const double S = hph + 1.0 / w[i], v = yt[i] - hx, e = v / S;
            for (int r = 0; r < MN; r++) xq[r] = xp[r] + PH[r] * e;
            for (int r = 0; r < MN; r++)
                for (int c = 0; c < MN; c++) Pq[r * MN + c] = Pp[r * MN + c] - PH[r] * PH[c] / S;
            ll += -0.5 * (log(2 * M_PI * S) + v * e);
            st_SI[i] = 1 / S; st_E[i] = e;
        } else {
            memcpy(xq, xp, sizeof xq); memcpy(Pq, Pp, sizeof Pq);
            st_SI[i] = 0; st_E[i] = 0;
        }
    }
    if (!mean) return ll;

    double lh[MN] = {0}, Lh[MN * MN] = {0};      /* lambda^, Lambda^ of row i + 1 */
    for (int i = n - 1; i >= 0; i--) {
        double lt[MN], Lt[MN * MN];
        if (i == n - 1 || seg[i + 1]) {
            memset(lt, 0, sizeof lt);
            if (var) memset(Lt, 0, sizeof Lt);
        } else {
            const double *A[2] = {cache_A[0] + (size_t) (i + 1) * PN * PN, cache_A[1] + (size_t) (i + 1) * PN * PN};
            for (int c = 0; c < 2; c++)
                for (int r = 0; r < PN; r++) {
                    double sl = 0;
                    for (int l = 0; l < PN; l++) sl += A[c][l * PN + r] * lh[c * PN + l];
                    lt[c * PN + r] = sl;
                }
            if (var) {
                double U[MN * MN];                   /* A' Lambda^ */
                for (int c = 0; c < 2; c++)
                    for (int r = 0; r < PN; r++)
                        for (int j = 0; j < MN; j++) {
                            double su = 0;
                            for (int l = 0; l < PN; l++) su += A[c][l * PN + r] * Lh[(c * PN + l) * MN + j];
                            U[(c * PN + r) * MN + j] = su;
                        }
                for (int r = 0; r < MN; r++)
                    for (int d = 0; d < 2; d++)
                        for (int j = 0; j < PN; j++) {
                            double sv = 0;
                            for (int l = 0; l < PN; l++) sv += U[r * MN + d * PN + l] * A[d][l * PN + j];
                            Lt[r * MN + d * PN + j] = sv;
                        }
            }
        }
        const double *PH = st_PH + (size_t) i * MN;
        memcpy(lh, lt, sizeof lh);
        if (var) memcpy(Lh, Lt, sizeof Lh);
        if (st_SI[i] > 0) {
            const double si = st_SI[i];
            double kl = 0;
            for (int r = 0; r < MN; r++) kl += PH[r] * si * lt[r];
            lh[0] += st_E[i] - kl; lh[PN] += st_E[i] - kl;
            if (var) {
                double u[MN], kap = 0;               /* u = Lambda~ K, kap = K' Lambda~ K */
                for (int r = 0; r < MN; r++) { double su = 0; for (int l = 0; l < MN; l++) su += Lt[r * MN + l] * PH[l] * si; u[r] = su; }
                for (int r = 0; r < MN; r++) kap += PH[r] * si * u[r];
                for (int j = 0; j < MN; j++) {
                    Lh[0 * MN + j] -= u[j]; Lh[PN * MN + j] -= u[j];
                    Lh[j * MN + 0] -= u[j]; Lh[j * MN + PN] -= u[j];
                }
                const double add = kap + si;
                Lh[0] += add; Lh[PN] += add; Lh[PN * MN] += add; Lh[PN * MN + PN] += add;
            }
        }
        double m = st_HX[i];
        for (int r = 0; r < MN; r++) m += PH[r] * lh[r];
        mean[i] = m;
        if (var) {
            double q = 0;
            for (int r = 0; r < MN; r++) { double sq = 0; for (int l = 0; l < MN; l++) sq += Lh[r * MN + l] * PH[l]; q += PH[r] * sq; }
            var[i] = st_HPH[i] - q;
        }
    }
    return ll;
}

#undef MN
#undef FN
