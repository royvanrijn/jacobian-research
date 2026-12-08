"""Exploratory designs for the random tripod rounding (TR1-TR4 of THREE_CELL_LEVEL_SET_CHAIN.md).

Not a proof and not a bound.  Grid quadrature on the planar explorer's truncated box,
P1 densities on a triangular lattice of the score simplex, and HiGHS linear programs.
No error enclosure.

A design psi is a density on the simplex of tripod centres q (w.r.t. dq1 dq2).  For a
score vector p and a pair (a,b) with third label k,
    psit_ab(p) = 1/2 int_{s >= p_k} psi(q_a - q_b = p_a - p_b, q_k = s) ds,
    Psi(p)     = sum_ab (I(p_a) + I(p_b)) psit_ab(p),
    D(p)       = Psi(p) - sqrt(pi/2) (1 - max p).
TR1: int Per(A^q) psi dq <= (1 - S_rho(A)) / (tan(theta) sqrt(2/pi)) + (rho/sigma) E D(F).

Modes
  norm rho            coarea normalisation on the simplex with the uniform design psi = 2
  uniform n m         smallest lam with D <= (lam - 1) sqrt(pi/2) n on all sample points
  junction n rho d..  pairwise marginals <= w (edges exact), D <= 0 on near-edge guards,
                      mass 1 - d; minimise the simplex junction cost
                      K_plus = (rho/sigma) E D_+(F_T) / theta  (also reports the signed K)
"""
import sys
from math import acos, pi, sqrt

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from scipy.special import ndtri
from scipy.stats import norm

from explore_three_cell_threshold_dynamics import Grid, one_hot, simplex_labels

SQ = sqrt(pi / 2)
PAIRS = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]


def I(p):
    p = np.clip(np.asarray(p, float), 0.0, 1.0)
    out = np.zeros_like(p)
    m = (p > 0) & (p < 1)
    out[m] = norm.pdf(ndtri(p[m]))
    return out


def wmarg(v):
    v = np.abs(v)
    return SQ * (1 - v) / (4 * I((1 + v) / 2))


def simplex_scores(rho, per_sigma=12, box=6.0):
    g = Grid(rho, per_sigma=per_sigma, box=box, max_h=.02)
    F = one_hot(simplex_labels(g, 0.0))
    f = np.stack([g.smooth(F[i])[0] for i in range(3)])
    f = np.clip(f, 0, None)
    f /= f.sum(0)
    return g, f, g.mass / g.mass.sum()


class Lat:
    """P1 elements on the lattice (i, j, n-i-j)/n, with S3 orbits of nodes."""

    def __init__(self, n):
        self.n = n
        ii, jj = zip(*[(i, j) for i in range(n + 1) for j in range(n + 1 - i)])
        self.i, self.j = np.array(ii), np.array(jj)
        self.N = len(ii)
        key = np.sort(np.stack([self.i, self.j, n - self.i - self.j], 1), 1)
        _, self.orb = np.unique(key @ np.array([(n + 1) ** 2, n + 1, 1]), return_inverse=True)
        self.nO = self.orb.max() + 1
        cnt = np.zeros(self.N)
        for i in range(n):
            for j in range(n - i):
                for a, b in [(i, j), (i + 1, j), (i, j + 1)]:
                    cnt[self.idx(a, b)] += 1
                if i + j + 2 <= n:
                    for a, b in [(i + 1, j + 1), (i + 1, j), (i, j + 1)]:
                        cnt[self.idx(a, b)] += 1
        self.mass = cnt / (2 * n * n) / 3
        self.P = sp.csr_matrix((np.ones(self.N), (np.arange(self.N), self.orb)), shape=(self.N, self.nO))

    def idx(self, i, j):
        return i * (self.n + 1) - i * (i - 1) // 2 + j

    def interp(self, q1, q2):
        n = self.n
        a, b = np.clip(q1 * n, 0, n), np.clip(q2 * n, 0, n)
        i0 = np.minimum(np.floor(a).astype(int), n - 1)
        j0 = np.maximum(np.minimum(np.minimum(np.floor(b).astype(int), n - 1), n - 1 - i0), 0)
        al, be = a - i0, b - j0
        low = (al + be <= 1) | (i0 + j0 + 2 > n)
        idx = np.where(low[:, None],
                       np.stack([self.idx(i0, j0), self.idx(i0 + 1, j0), self.idx(i0, j0 + 1)], 1),
                       np.stack([self.idx(i0 + 1, j0 + 1), self.idx(i0 + 1, j0), self.idx(i0, j0 + 1)], 1))
        wt = np.where(low[:, None], np.stack([1 - al - be, al, be], 1),
                      np.stack([al + be - 1, 1 - be, 1 - al], 1))
        return idx, wt


def line_matrix(lat, P, pair, full=False, M=96):
    """Rows: 1/2 int psi over the (a,b) line through p, from s = p_k (or 0 if full) to 1-|v|."""
    a, b, k = pair
    v = P[:, a] - P[:, b]
    s0 = np.zeros(len(P)) if full else P[:, k]
    L = np.maximum(1 - np.abs(v) - s0, 0)
    x, wq = np.polynomial.legendre.leggauss(M)
    s = s0[:, None] + L[:, None] * (x[None] + 1) / 2
    w = 0.25 * wq[None] * L[:, None]
    q = np.zeros(s.shape + (3,))
    q[..., k], q[..., a], q[..., b] = s, (1 - s + v[:, None]) / 2, (1 - s - v[:, None]) / 2
    idx, wt = lat.interp(q[..., 0].ravel(), q[..., 1].ravel())
    rows = np.repeat(np.arange(len(P)), M * 3)
    return sp.csr_matrix(((wt * w.ravel()[:, None]).ravel(), (rows, idx.ravel())), shape=(len(P), lat.N))


def psi_matrix(lat, P, M=96):
    out = sum(sp.diags(I(P[:, a]) + I(P[:, b])) @ line_matrix(lat, P, (a, b, k), M=M) for a, b, k in PAIRS)
    return (out @ lat.P).tocsr()


def guards(eps_list=(1e-4, 1e-3, 1e-2, 3e-2), m=200):
    G = [[(1 - e + u) / 2, (1 - e - u) / 2, e] for e in eps_list for u in np.linspace(0, 1 - e, m, endpoint=False)]
    return np.array(G)


def marginal_rows(lat, n, M=96):
    V = np.linspace(-0.98, 0.98, 2 * n + 1)
    Pv = np.zeros((len(V), 3))
    Pv[:, 0], Pv[:, 1] = (1 + V) / 2, (1 - V) / 2
    return (line_matrix(lat, Pv, (0, 1, 2), full=True, M=M) @ lat.P).tocsr(), V


def mode_norm(rho):
    g, f, w = simplex_scores(rho)
    sig = sqrt(1 - rho * rho)
    grads = [np.gradient(f[i], g.h) for i in range(3)]
    tot = bound = 0.0
    for a, b, k in PAIRS:
        gn = np.hypot(grads[a][0] - grads[b][0], grads[a][1] - grads[b][1])
        psit = np.clip(1 - np.abs(f[a] - f[b]) - f[k], 0, None)     # uniform psi = 2
        tot += float((w * gn * psit).sum())
        bound += float((w * (rho / sig) * (I(f[a]) + I(f[b])) * psit).sum())
    print(f"rho={rho}: coarea side {tot:.5f}  Per(T)={3 / (2 * sqrt(2 * pi)):.5f}  "
          f"LS2 side {bound:.5f}  (rho/sigma)sqrt(pi/2)E n = {(rho / sig) * SQ * float((w * (1 - f.max(0))).sum()):.5f}")


def mode_uniform(n, m):
    lat = Lat(n)
    pts = [np.array([i, j, m - i - j], float) / m for i in range(m + 1) for j in range(m + 1 - i)]
    pts = np.array([p for p in pts if p[0] >= p[1] >= p[2]] + list(guards(m=4 * m)))
    A = psi_matrix(lat, pts)
    rhs = SQ * (1 - pts.max(1))
    c = np.zeros(lat.nO + 1)
    c[-1] = 1
    res = linprog(c, A_ub=sp.hstack([A, -sp.csr_matrix(rhs[:, None])]), b_ub=np.zeros(len(pts)),
                  A_eq=sp.csr_matrix(np.append(lat.P.T @ lat.mass, 0)[None]), b_eq=[1.0],
                  bounds=(0, None), method="highs")
    print(f"uniform design n={n} m={m}: status {res.status}, lam* = {res.x[-1]:.4f}")


def mode_junction(n, rho, deficits):
    lat = Lat(n)
    g, f, w = simplex_scores(rho)
    th, sig = acos(rho), sqrt(1 - rho * rho)
    F = f.reshape(3, -1).T
    wx = w.ravel()
    keep = np.sort(F, 1)[:, 0] > 1e-7
    F, wx = F[keep], wx[keep] * (rho / sig) / th
    A = psi_matrix(lat, F)
    rhs = SQ * (1 - F.max(1))
    Gp = guards()
    AG = psi_matrix(lat, Gp)
    rG = SQ * (1 - Gp.max(1))
    Mg, V = marginal_rows(lat, n)
    nP = A.shape[0]
    for d in deficits:
        c = np.concatenate([np.zeros(lat.nO), wx])
        A_ub = sp.vstack([sp.hstack([A, -sp.eye(nP)]), sp.hstack([AG, sp.csr_matrix((AG.shape[0], nP))]),
                          sp.hstack([Mg, sp.csr_matrix((Mg.shape[0], nP))])]).tocsr()
        b_ub = np.concatenate([rhs, rG, wmarg(V)])
        A_eq = sp.hstack([sp.csr_matrix((lat.P.T @ lat.mass)[None]), sp.csr_matrix((1, nP))])
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1 - d], bounds=(0, None), method="highs")
        if res.status != 0:
            print(f"junction n={n} rho={rho} mass={1 - d}: status {res.status} ({res.message})")
            continue
        x = res.x[:lat.nO]
        D = A @ x - rhs
        print(f"junction n={n} rho={rho} mass={1 - d}: K_plus={res.fun:.4f}  signed K={float(wx @ D):.4f}  "
              f"(lower bound sqrt(pi/2) beta_3 = {SQ * (3 / (4 * pi ** 2) - 1 / (4 * pi * sqrt(3))):.4f})")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "norm":
        for r in sys.argv[2:] or [".995"]:
            mode_norm(float(r))
    elif mode == "uniform":
        mode_uniform(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == "junction":
        mode_junction(int(sys.argv[2]), float(sys.argv[3]), [float(x) for x in sys.argv[4:]] or [.05])
    else:
        raise SystemExit(__doc__)
