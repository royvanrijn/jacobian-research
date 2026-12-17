// Search support for the Gram price certificates (floating point, no proof).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#ifndef NODES
#define NODES 172
#define WIDTHS 256
#endif
constexpr int L = NODES, M = 145, K = WIDTHS;
static inline int pairindex(int i, int j) { return i * L - i * (i + 1) / 2 + j; }

extern "C" {
// base[n][a][b] = 2 sum_m ker[n][m] F[m][a] F[m][b]   (real units)
void build_base(const double *F, const double *ker, float *base) {
    #pragma omp parallel
    {
    std::vector<double> buf(K * K);
    #pragma omp for schedule(dynamic, 8)
    for (int n = 0; n < L * (L + 1) / 2; ++n) {
        double *E = buf.data();
        std::fill(E, E + K * K, 0.0);
        for (int m = 0; m < M; ++m) {
            const double *f = F + m * K;
            const double c = 2 * ker[n * M + m];
            for (int a = 0; a < K; ++a) {
                const double ca = c * f[a];
                double *row = E + a * K;
                #pragma omp simd
                for (int b = 0; b < K; ++b) row[b] += ca * f[b];
            }
        }
        float *o = base + size_t(n) * K * K;
        for (int k = 0; k < K * K; ++k) o[k] = float(E[k]);
    }
    }
}
// Pair constraint: x_a / r + y_b r >= E_ab,  r = w_j[b] / w_i[a],  E_ab = sign_ab cross_ab,
// cross = base - p_i0[a] S_j - p_j0[b] S_i + 2 sum_t p_it[a] p_jt[b].
// Repair: x2_a = max(x_a, max_{b: r <= 1} (E r - y_b r^2)),  y2_b = max(y_b, max_{a: r > 1} (E / r - x2_a / r^2)).
// ax[a], ay[b] hold the maximising partner or -1.
void repair(const float *base, const double *P, const double *S, const double *au, const double *sg,
            const double *x, const double *y, double *x2, double *y2, int *ax, int *ay) {
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < L; ++i)
        for (int j = i; j < L; ++j) {
            const size_t n = pairindex(i, j);
            const float *E = base + n * K * K; const double *p = P + 4 * i * K, *q = P + 4 * j * K;
            const double *wj = au + j * K, *yn = y + n * K, *xn = x + n * K;
            double *xo = x2 + n * K, *yo = y2 + n * K; int *axo = ax + n * K, *ayo = ay + n * K;
            for (int b = 0; b < K; ++b) { yo[b] = yn[b]; ayo[b] = -1; }
            for (int a = 0; a < K; ++a) {
                const double ia = 1 / au[i * K + a], sa = sg[i * K + a], c0 = p[a] * S[j];
                const double g1 = 2 * p[K + a], g2 = 2 * p[2 * K + a], g3 = 2 * p[3 * K + a];
                const float *row = E + a * K;
                double e[K];
                double best = xn[a]; int ba = -1;
                for (int b = 0; b < K; ++b) {
                    e[b] = sa * sg[j * K + b] * (row[b] - c0 - q[b] * S[i] + g1 * q[K + b] + g2 * q[2 * K + b] + g3 * q[3 * K + b]);
                    const double r = wj[b] * ia;
                    if (r <= 1) { const double v = (e[b] - yn[b] * r) * r; if (v > best) { best = v; ba = b; } }
                }
                xo[a] = best; axo[a] = ba;
                for (int b = 0; b < K; ++b) {
                    const double r = wj[b] * ia;
                    if (r > 1) { const double v = (e[b] - best / r) / r; if (v > yo[b]) { yo[b] = v; ayo[b] = a; } }
                }
            }
        }
}
// tot[i][a] += m q_j x_n[a],  tot[j][b] += m q_i y_n[b],  m = 1/2 on the diagonal
void totals(const double *x, const double *y, const double *q, double *tot) {
    std::fill(tot, tot + L * K, 0.0);
    for (int i = 0; i < L; ++i)
        for (int j = i; j < L; ++j) {
            const size_t n = pairindex(i, j);
            const double m = i == j ? .5 : 1.;
            for (int a = 0; a < K; ++a) {
                tot[i * K + a] += m * q[j] * x[n * K + a];
                tot[j * K + a] += m * q[i] * y[n * K + a];
            }
        }
}
// gradient in (x, y) and in the Gram parameters P of an objective with d/d tot = -mu, through the repair
void grad(const double *mu, const double *q, const double *au, const int *ax, const int *ay, double *gx, double *gy,
          const double *P, const double *S, const double *sg, double *gP) {
    std::fill(gP, gP + 4 * L * K, 0.0);
    #pragma omp parallel
    {
    std::vector<double> loc(4 * L * K, 0.0);
    #pragma omp for schedule(dynamic, 1)
    for (int i = 0; i < L; ++i)
        for (int j = i; j < L; ++j) {
            const size_t n = pairindex(i, j);
            const double m = i == j ? .5 : 1.;
            double *hx = gx + n * K, *hy = gy + n * K;
            const double *p = P + 4 * i * K, *pq = P + 4 * j * K;
            double *lp = loc.data() + 4 * i * K, *lq = loc.data() + 4 * j * K;
            double dx[K];
            auto push = [&](int a, int b, double dE) {          // dE = d objective / d E_ab
                const double dc = dE * sg[i * K + a] * sg[j * K + b];
                lp[a] -= dc * S[j]; lq[b] -= dc * S[i];
                for (int t = 1; t <= 3; ++t) { lp[t * K + a] += 2 * dc * pq[t * K + b]; lq[t * K + b] += 2 * dc * p[t * K + a]; }
            };
            for (int a = 0; a < K; ++a) { dx[a] = -m * q[j] * mu[i * K + a]; hx[a] = 0; }
            for (int b = 0; b < K; ++b) {
                const double d = -m * q[i] * mu[j * K + b];
                const int a = ay[n * K + b];
                if (a < 0) hy[b] = d;
                else { hy[b] = 0; const double r = au[j * K + b] / au[i * K + a]; dx[a] -= d / (r * r); push(a, b, d / r); }
            }
            for (int a = 0; a < K; ++a) {
                const int b = ax[n * K + a];
                if (b < 0) hx[a] = dx[a];
                else { const double r = au[j * K + b] / au[i * K + a]; hy[b] -= dx[a] * r * r; push(a, b, dx[a] * r); }
            }
        }
    #pragma omp critical
    for (int k = 0; k < 4 * L * K; ++k) gP[k] += loc[k];
    }
}
}
