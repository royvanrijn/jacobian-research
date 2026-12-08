"""Exploratory values for the excess-crossing identity (EC1-EC5 of THREE_CELL_LEVEL_SET_CHAIN.md).

Not a proof and not a bound.  Monte Carlo values carry standard errors only; quadrature
values carry no error enclosure.

Flat noise-scale model.  Rescale a neighbourhood of a point by theta.  The Gaussian density
becomes constant and the rotation arc becomes the segment [y, y + V], V standard Gaussian in
the plane.  For a configuration, Exc_F = int E[K - 1{label(y) != label(y + V)}] dy, where K
is the number of interface crossings of the segment.  For a local feature that changes the
interface length by dP_F and the flat excess by dExc_F, the ratio
    lambda_F = dExc_F / (sqrt(2/pi) dP_F)
compares the two terms of EC2: the feature changes N by about
theta^2 phi_2(p) sqrt(2/pi) dP_F (1 - lambda_F).  Winner margins use the flat scores
f_i(y) = P(y + Z in A_i), Z standard Gaussian.

Modes
  tripod [seed]           flat excess of the tripod; compare 2 pi beta_3
  island seed r..         disk of a third label of radius r centred on a straight interface
  center seed r..         tripod junction replaced by a disk of radius r of one of its labels
  margin [seed]           least winner margin of the disk label on the disk boundary
  strip                   exact lambda_F = sqrt(2 pi) psi(w) of a strip of a third label
  disk                    excess of the centred unit circle in R^2 by quadrature, against
                          the formal EC5 coefficient 2 e^{-1/2} / (12 sqrt(2 pi))
"""
import sys
from math import pi, sqrt

import numpy as np

SQ = sqrt(2 / pi)
BETA3 = 3 / (4 * pi ** 2) - 1 / (4 * pi * sqrt(3))
ARMS = [pi / 2, pi / 2 + 2 * pi / 3, pi / 2 + 4 * pi / 3]


def seg_ray_hits(p, v, d, lo):
    """Crossings of the segments p + u v (0<u<1) with the ray s d, s > lo (d unit)."""
    det = -v[:, 0] * d[1] + v[:, 1] * d[0]
    rx, ry = -p[:, 0], -p[:, 1]
    with np.errstate(divide="ignore", invalid="ignore"):
        u = (-rx * d[1] + ry * d[0]) / det
        s = (v[:, 0] * ry - v[:, 1] * rx) / det
    return ((np.abs(det) > 1e-15) & (u > 0) & (u < 1) & (s > lo)).astype(int)


def seg_circle_hits(p, v, r, keep):
    """Crossings of the segments with the circle |q| = r at points where keep(q) holds."""
    A = (v * v).sum(1)
    B = 2 * (p * v).sum(1)
    C = (p * p).sum(1) - r * r
    disc = B * B - 4 * A * C
    ok = disc > 0
    sq = np.sqrt(np.where(ok, disc, 0))
    cnt = np.zeros(len(p), int)
    for sgn in (-1, 1):
        u = (-B + sgn * sq) / (2 * A)
        hit = ok & (u > 0) & (u < 1)
        cnt += hit & keep(p + u[:, None] * v)
    return cnt


def sector(q):
    a = np.mod(np.arctan2(q[:, 1], q[:, 0]) - pi / 2, 2 * pi)
    return (a // (2 * pi / 3)).astype(int)


def flat_excess(rng, label, prims, L, n=4_000_000, chunks=10):
    tot = tot2 = 0.0
    for _ in range(chunks):
        p = rng.uniform(-L, L, (n, 2))
        v = rng.standard_normal((n, 2))
        K = sum(pr(p, v) for pr in prims)
        val = (K - (label(p) != label(p + v))).astype(float)
        tot += val.sum()
        tot2 += (val ** 2).sum()
    N = n * chunks
    mean = tot / N
    area = (2 * L) ** 2
    return area * mean, area * sqrt((tot2 / N - mean ** 2) / N)


def ray(ang, lo=0.0):
    d = np.array([np.cos(ang), np.sin(ang)])
    return lambda p, v: seg_ray_hits(p, v, d, lo)


def every(q):
    return np.ones(len(q), bool)


def island_label(r):
    return lambda q: np.where((q * q).sum(1) < r * r, 2, np.where(q[:, 1] > 0, 0, 1))


def center_label(r):
    return lambda q: np.where((q * q).sum(1) < r * r, 0, sector(q))


def main():
    mode = sys.argv[1]
    if mode == "tripod":
        rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
        e, s = flat_excess(rng, sector, [ray(t) for t in ARMS], 8.0)
        print(f"flat tripod Exc_F {e:.4f} +- {s:.4f};  2 pi beta_3 = {2 * pi * BETA3:.4f}")
    elif mode == "island":
        rng = np.random.default_rng(int(sys.argv[2]))
        for r in map(float, sys.argv[3:]):
            prims = [ray(0.0, r), ray(pi, r), lambda p, v, r=r: seg_circle_hits(p, v, r, every)]
            e, s = flat_excess(rng, island_label(r), prims, r + 7.0)
            dP = 2 * pi * r - 2 * r
            print(f"island r={r}: dExc_F {e:.4f} +- {s:.4f}, dP_F {dP:.4f}, "
                  f"lambda_F {e / (SQ * dP):.4f} +- {s / (SQ * dP):.4f}")
    elif mode == "center":
        rng = np.random.default_rng(int(sys.argv[2]))
        base = 2 * pi * BETA3                       # exact flat tripod excess, from (D4)
        for r in map(float, sys.argv[3:]):
            def arc(q):                              # circle part bordering labels 1 and 2
                return np.mod(np.arctan2(q[:, 1], q[:, 0]) - pi / 2, 2 * pi) > 2 * pi / 3
            prims = [ray(t, r) for t in ARMS] + [lambda p, v, r=r: seg_circle_hits(p, v, r, arc)]
            e, s = flat_excess(rng, center_label(r), prims, r + 8.0)
            dP = 4 * pi / 3 * r - 3 * r
            print(f"center disk r={r}: Exc_F {e:.4f} +- {s:.4f}, dExc_F {e - base:.4f}, dP_F {dP:.4f}, "
                  f"lambda_F {(e - base) / (SQ * dP):.4f} +- {s / (SQ * dP):.4f}")
    elif mode == "margin":
        rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
        Z = rng.standard_normal((1_000_000, 2))

        def least_margin(lab, r, own):
            worst = 1.0
            for ang in np.linspace(0, 2 * pi, 37):
                y = 0.999 * r * np.array([np.cos(ang), np.sin(ang)])
                l = lab(y[None, :] + Z)
                f = np.array([np.mean(l == i) for i in range(3)])
                worst = min(worst, f[own] - max(f[i] for i in range(3) if i != own))
            return worst
        for r in [0.1, 0.3, 0.6, 1.0, 2.0]:
            print(f"center disk r={r}: least winner margin of the disk label {least_margin(center_label(r), r, 0):.4f}")
        for r in [0.9, 1.5, 2.5]:
            print(f"island r={r}: least winner margin of the island label {least_margin(island_label(r), r, 2):.4f}")
    elif mode == "strip":
        from scipy.stats import norm
        psi = lambda a: norm.pdf(a) - a * norm.sf(a)
        w0 = 2 * norm.ppf(2 / 3)
        for w in [0.0, 0.25, 0.5, w0, 1.5, 2.5]:
            print(f"strip w={w:.4f}: lambda_F = sqrt(2 pi) psi(w) = {sqrt(2 * pi) * psi(w):.4f}")
        print(f"winner width 2 Phi^-1(2/3) = {w0:.4f}")
    elif mode == "disk":
        import mpmath as mp
        mp.mp.dps = 20

        def marcum(lam, x):                          # P(noncentral chi^2_2(lam) > x)
            a, b = mp.sqrt(lam), mp.sqrt(x)
            return mp.quad(lambda t: t * mp.e ** (-(t * t + a * a) / 2) * mp.besseli(0, a * t), [b, b + a + 40])
        r = mp.mpf(1)
        pred = 2 * mp.e ** (-r * r / 2) / (12 * mp.sqrt(2 * mp.pi)) * r
        for th in [mp.mpf("0.4"), mp.mpf("0.2"), mp.mpf("0.1")]:
            rho, sig = mp.cos(th), mp.sin(th)
            N = 2 * mp.quad(lambda s: marcum(rho ** 2 * s * s / sig ** 2, r * r / sig ** 2) * s * mp.e ** (-s * s / 2),
                            [0, r * mp.mpf("0.9"), r])
            EJ = th * mp.sqrt(2 / mp.pi) * r * mp.e ** (-r * r / 2)
            print(f"unit circle theta={mp.nstr(th, 3)}: Exc/theta^3 {mp.nstr((EJ - N) / th ** 3, 6)}; "
                  f"formal EC5 coefficient {mp.nstr(pred, 6)}")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
