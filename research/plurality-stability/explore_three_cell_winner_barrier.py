"""Exploratory floating-point scan of the barrier inequality (WB) for nearby
balanced score winners.  Exploratory only: sampled points, scipy floating point,
no error enclosure and no bound.  See THREE_CELL_WINNER_BARRIER.md.

Reference simplex labels: a = angles [0,120), b = [-120,0), c = [120,240).
By the dihedral symmetry it suffices to take x in T_a at angle theta in
[0,60] degrees from the ab ray and the two ordered types a->b and a->c.

For a barrier Lambda(r) = c (r - z1)(1 + r/k) on r_B <= r <= R' (k = inf is
linear, k = z1 is proportional to r^2 - z1^2), normalized by
Lambda(Rc) = (1 - 10^-4)(2 Phi(.9 h/sqrt(.19)) - 1), the
inner bound G0(r) = D0 (P + exp(r^2/2)/(1-rho^2)) on |y| < r_B (BW1-BW2) and
no restriction beyond R', the scan evaluates, for each sampled x with
U(x) >= Lambda(|x|) and mu = U(x)/Lambda(|x|),

    margin = U(x) - P D0 - E w_mu(rho x + sigma Z),

w_mu(y) = 2*1{y in T_a, U_ab'(y) <= lam(y)}
        + 1{y in T_a, U_ac'(y) <= lam(y) < U_ab'(y)}
        + 1{y in T_c', U_c'b'(y) <= lam(y)},

with lam = G0 inside r_B, mu*Lambda on the annulus and +inf outside R',
b' the target label and c' the third label.  Exact simplex scores use
Owen's T.  The window integral uses Gaussian cells in the tangential
coordinate and, in the normal coordinate, a fixed grid with the arm lines
inserted and bisection at every change of weight; a cell containing a
change is charged the larger weight.

Usage:
  .venv/bin/python research/plurality-stability/explore_three_cell_winner_barrier.py PRESET [rho ...]
Presets: band1, band2 (stated parameters), linear-band2, steep-band2 and
flat (rejected variants).
"""
import sys

import numpy as np
from scipy.special import ndtr, owens_t, erfinv

ANG = np.deg2rad(np.array([0.0, -120.0, 120.0]))  # start angles of a, b, c

PRESETS = {
    # name: (rB, z1, h, Rc, R', D0, P, k, rhos)
    "band1": (3.0, 2.0, 0.005, 19.0, 25.0, 8e-7, 16.0, np.inf, [0.90, 0.905, 0.91]),
    "band2": (3.0, 2.0, 0.0021, 31.0, 40.0, 3e-8, 26.0, 6.0, [0.90, 0.925, 0.95]),
    "linear-band2": (3.0, 2.0, 0.0021, 31.0, 40.0, 1e-7, 26.0, np.inf, [0.925, 0.95]),
    "steep-band2": (3.0, 2.0, 0.0021, 31.0, 40.0, 1e-7, 26.0, 2.0, [0.95]),
    "flat": (3.0, 0.0, 0.005, 19.0, 25.0, 8e-7, 16.0, np.inf, [0.90]),
}


def phi2(h, k, r):
    """P(W1<h, W2<k), standard bivariate normal with correlation r (Owen)."""
    h = np.asarray(h, float)
    k = np.asarray(k, float)
    h = np.where(h == 0, 1e-15, h)
    k = np.where(k == 0, 1e-15, k)
    sq = np.sqrt(1 - r * r)
    t1 = owens_t(h, (k - r * h) / (h * sq))
    t2 = owens_t(k, (h - r * k) / (k * sq))
    beta = np.where(h * k > 0, 0.0, 0.5)
    return 0.5 * (ndtr(h) + ndtr(k)) - t1 - t2 - beta


def scores(y1, y2, rho):
    s = np.sqrt(1 - rho * rho)
    out = []
    for st in ANG:
        e = st + 2 * np.pi / 3
        h1 = (-np.sin(st) * rho * y1 + np.cos(st) * rho * y2) / s
        h2 = (np.sin(e) * rho * y1 - np.cos(e) * rho * y2) / s
        out.append(phi2(h1, h2, 0.5))
    return out


def label(y1, y2):
    ang = np.mod(np.arctan2(y2, y1), 2 * np.pi)
    return np.where(ang < 2 * np.pi / 3, 0, np.where(ang < 4 * np.pi / 3, 2, 1))


def scan(rho, rB, z1, h, Rc, Rp, D0, P, k, nr=40, nt=36, radii=None, verbose=False):
    s = np.sqrt(1 - rho * rho)
    s0 = np.sqrt(1 - 0.81)
    shape = lambda r: (r - z1) * (1 + r / k)
    c = (1 - 1e-4) * (2 * ndtr(0.9 * h / s0) - 1) / shape(Rc)
    p = P * D0
    lam_ann = lambda r: c * shape(r)
    G0 = lambda r: D0 * np.exp(np.minimum(r * r / 2, 700)) / (1 - rho * rho) + p
    uu = np.linspace(-7.5, 7.5, 101)
    du = uu[1] - uu[0]
    wu = ndtr(uu + du / 2) - ndtr(uu - du / 2)
    vv = np.linspace(-7.5, 7.5, 241)
    tail = 1 - (ndtr(7.5) - ndtr(-7.5))

    def weight(y1, y2, mu, bp):
        Y = np.hypot(y1, y2)
        lam = np.where(Y > Rp, np.inf, np.where(Y < rB, G0(Y), mu * lam_ann(np.maximum(Y, rB))))
        S = scores(y1, y2, rho)
        lab = label(y1, y2)
        cc = 3 - bp
        gab, gac, gcb = S[0] - S[bp], S[0] - S[cc], S[cc] - S[bp]
        return (2.0 * ((lab == 0) & (gab <= lam)) + 1.0 * ((lab == 0) & (gac <= lam) & (gab > lam))
                + 1.0 * ((lab == cc) & (gcb <= lam)))

    def window(c1, c2, mu, bp):
        y1 = c1 + s * uu
        cols = [np.broadcast_to(vv, (len(uu), len(vv)))]
        for st in (2 * np.pi / 3, -2 * np.pi / 3, 0.0):
            v0 = -(-np.sin(st) * y1 + np.cos(st) * c2) / (np.cos(st) * s)
            for off in (-1e-11, 0.0, 1e-11):
                cols.append(np.clip(v0 + off, -7.5, 7.5)[:, None])
        G = np.sort(np.concatenate(cols, axis=1), axis=1)
        Y1 = np.broadcast_to(y1[:, None], G.shape)
        w = weight(Y1.ravel(), (c2 + s * G).ravel(), mu, bp).reshape(G.shape)
        lo, hi, wl, wh = G[:, :-1], G[:, 1:], w[:, :-1], w[:, 1:]
        tot = np.where(wl == wh, wl * (ndtr(hi) - ndtr(lo)), 0.0)
        idx = np.nonzero(wl != wh)
        if len(idx[0]):
            L, H, WL, WH = lo[idx].copy(), hi[idx].copy(), wl[idx], wh[idx]
            yy1 = Y1[:, :-1][idx]
            for _ in range(45):
                M = 0.5 * (L + H)
                left = weight(yy1, c2 + s * M, mu, bp) == WL
                L = np.where(left, M, L)
                H = np.where(left, H, M)
            add = (WL * (ndtr(L) - ndtr(lo[idx])) + np.maximum(WL, WH) * (ndtr(H) - ndtr(L))
                   + WH * (ndtr(hi[idx]) - ndtr(H)))
            np.add.at(tot, idx, add)
        return float(np.sum(wu * tot.sum(axis=1))) + 2 * tail

    worst = (np.inf, None)
    for r in (np.geomspace(rB, Rp, nr) if radii is None else radii):
        tmin = s / rho * np.sqrt(2) * erfinv(min(lam_ann(r), 0.999))
        tmax = r * np.sin(np.pi / 3)
        ts = np.unique(np.concatenate([tmin * np.array([1.0001, 1.01, 1.05, 1.2, 1.5, 2.0]),
                                       np.geomspace(2 * tmin, tmax, nt)]))
        for t in ts[(ts > 0) & (ts <= tmax + 1e-12)]:
            th = np.arcsin(min(t / r, 1.0))
            x1, x2 = r * np.cos(th), r * np.sin(th)
            S = scores(np.array([x1]), np.array([x2]), rho)
            for bp in (1, 2):
                g = float((S[0] - S[bp])[0])
                if g < lam_ann(r):
                    continue
                mu = g / lam_ann(r)
                m = g - p - window(rho * x1, rho * x2, mu, bp)
                if verbose:
                    print(f"  r={r:.3f} t={t:.4g} {'a->b' if bp == 1 else 'a->c'} U={g:.4g} mu={mu:.4g} margin={m:.3e}")
                if m < worst[0]:
                    worst = (m, dict(r=r, t=t, type="a->b" if bp == 1 else "a->c", U=g, mu=mu))
    return c, worst


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else "band1"
    rB, z1, h, Rc, Rp, D0, P, k, rhos = PRESETS[name]
    if len(sys.argv) > 2:
        rhos = [float(v) for v in sys.argv[2:]]
    print(f"preset {name}: rB={rB} z1={z1} h={h} Rc={Rc} R'={Rp} D0={D0} P={P} k={k}")
    for rho in rhos:
        c, (m, at) = scan(rho, rB, z1, h, Rc, Rp, D0, P, k)
        print(f"rho={rho}: c={c:.4e} least sampled margin {m:.3e} at {at}", flush=True)


if __name__ == "__main__":
    main()
