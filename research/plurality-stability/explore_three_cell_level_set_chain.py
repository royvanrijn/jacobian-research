"""Exploratory grid test of the level-set chain (LS3) for planar three-cell partitions.

Not a proof and not a bound: grid quadrature on the explorer's truncated box, no error
enclosure.  For each partition A with scores f_i = T_rho 1_{A_i} it prints

  N      = 1 - S_rho(A)                                  (grid)
  chain  = 1/2 E f_rem + sigma/(4 rho) E[(1-G)|grad G| / I((1+G)/2)]   (LS3 by coarea)
  sharp  = 1/2 E f_rem + 1/2 E[(1-G)|grad G| sigma / (rho (I(f_top)+I(f_sec)))]
  BL     = max |grad G| / ((2 rho/sigma) I((1+G)/2)) on .02<G<.98  (grid check of LS2)
  Phat   = chain / (tan(theta) sqrt(2/pi))                (normalized level-set perimeter)

Usage: explore_three_cell_level_set_chain.py table [rho ...]
       explore_three_cell_level_set_chain.py lens rho R lam [lam ...]
"""
import sys
from math import acos, cos, sin, pi, sqrt, tan
import numpy as np
from scipy.special import ndtri
from scipy.stats import norm
from explore_three_cell_threshold_dynamics import Grid, one_hot, simplex_exact

I = lambda p: norm.pdf(ndtri(np.clip(p, 1e-300, 1 - 1e-16)))


def chain(grid, labels):
    rho = grid.rho; sigma = sqrt(1 - rho * rho)
    F = one_hot(labels)
    f = np.stack([grid.smooth(F[i])[0] for i in range(3)])
    w = grid.mass / grid.mass.sum()
    own = (F * f).sum(0)
    best_other = np.where(F.astype(bool), -np.inf, f).max(0)
    rem = 1 - own - best_other
    order = np.argsort(f, axis=0)
    top, sec = order[2], order[1]
    srt = np.sort(f, axis=0)
    G = srt[2] - srt[1]
    grads = [np.gradient(f[i], grid.h) for i in range(3)]
    gx = np.stack([g[0] for g in grads]); gy = np.stack([g[1] for g in grads])
    take = lambda a, k: np.take_along_axis(a, k[None], 0)[0]
    gradG = np.hypot(take(gx, top) - take(gx, sec), take(gy, top) - take(gy, sec))
    L = (2 * rho / sigma) * I((1 + G) / 2)
    band = (G > .02) & (G < .98)
    inside = (G > 0) & (G < 1)
    N = 1 - float((w * own).sum())
    Erem = float((w * rem).sum())
    ch = .5 * Erem + .5 * float((w * np.where(inside, (1 - G) * gradG / L, 0.0)).sum())
    Lp = (rho / sigma) * (I(srt[2]) + I(srt[1]))
    sh = .5 * Erem + .5 * float((w * np.where(inside, (1 - G) * gradG / Lp, 0.0)).sum())
    return dict(N=N, chain=ch, sharp=sh, Erem=Erem, BL=float(np.max(gradG[band] / L[band])))


def simplex(grid):
    angs = [pi / 2 + 2 * pi * k / 3 for k in range(3)]
    return np.argmax(np.stack([grid.X * cos(a) + grid.Y * sin(a) for a in angs]), 0)


def strips(grid):
    a = float(ndtri(2 / 3))
    return np.where(grid.X > a, 0, np.where(grid.X < -a, 2, 1))


def lens(grid, base, R, ell):
    """Plateau lens of label index 2 (the third label; 120-degree tips) on the 0|1 arm at radius R."""
    phi = pi / 2 + pi / 3
    t = np.array([cos(phi), sin(phi)]); n = np.array([-t[1], t[0]])
    dx, dy = grid.X - R * t[0], grid.Y - R * t[1]
    s = dx * t[0] + dy * t[1]; q = dx * n[0] + dy * n[1]
    ra, off = ell / sqrt(3), ell / (2 * sqrt(3))
    inside = (s ** 2 + (q - off) ** 2 < ra ** 2) & (s ** 2 + (q + off) ** 2 < ra ** 2)
    out = base.copy(); out[inside] = 2
    return out


def grid_for(rho):
    return Grid(rho, per_sigma=16, box=5.5, max_h=.02)


def table(rhos):
    PerT = 3 / (2 * sqrt(2 * pi))
    print("rho    th     | simplex: N        chain    sharp    Erem/th^2 (N-chain)/th^2 (N-sharp)/th^2 Phat-Per(T)/th"
          " BL     | strips: N        chain    chain-N(T)")
    for rho in rhos:
        grid = grid_for(rho); th = acos(rho); k = tan(th) * sqrt(2 / pi)
        T = chain(grid, simplex(grid)); S = chain(grid, strips(grid))
        print(f"{rho:.3f} {th:.4f} | {T['N']:.6f} {T['chain']:.6f} {T['sharp']:.6f} {T['Erem']/th**2:.4f}"
              f"    {(T['N']-T['chain'])/th**2:.4f}        {(T['N']-T['sharp'])/th**2:.4f}"
              f"        {(T['chain']/k-PerT)/th:+.4f}      {T['BL']:.4f} | {S['N']:.6f} {S['chain']:.6f}"
              f" {S['chain']-(1-simplex_exact(rho)):+.6f}", flush=True)


def lenses(rho, R, lams):
    grid = grid_for(rho); th = acos(rho); sigma = sqrt(1 - rho * rho)
    base = simplex(grid); NT = chain(grid, base)["N"]
    print(f"rho={rho} R={R}: lens length lam*sigma; differences in units of theta^2")
    for lam in lams:
        r = chain(grid, lens(grid, base, R, lam * sigma))
        print(f"  lam={lam:5.2f}  N-N(T)={(r['N']-NT)/th**2:+.4f}  chain-N(T)={(r['chain']-NT)/th**2:+.4f}"
              f"  sharp-N(T)={(r['sharp']-NT)/th**2:+.4f}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table([float(x) for x in sys.argv[2:]] or [.9, .95, .98, .99, .995])
    else:
        lenses(float(sys.argv[2]), float(sys.argv[3]), [float(x) for x in sys.argv[4:]])
