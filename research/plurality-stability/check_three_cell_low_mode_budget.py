"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (low angular modes).  Optimistic by construction.
Requires NumPy and SciPy; run from this directory.  Several minutes.
Split k_a = h + g, g = sum_{m<=M} mu_m cos(m theta), h even and decreasing on [0,pi] (LP per a).
Riesz on h, exact on g.  Evaluated at the canonical tiling of the Wu-Peng profile:
  bound_M = centred - sum_{m<=M} (loss of mode m, with kernel weight mu_m(a) in place of kappa_m(a))."""
import sys, numpy as np
from scipy.special import ive
from scipy.optimize import linprog
import check_three_cell_centred_arc_ceiling as arcs3
TH = np.linspace(0, np.pi, 3001); CT = np.cos(TH)
def cheb_u(M):
    U = np.zeros((M, len(TH))); U[0] = 1
    if M > 1: U[1] = 2 * CT
    for m in range(2, M): U[m] = 2 * CT * U[m - 1] - U[m - 2]
    return U                                           # U[m-1] = sin(m th)/sin(th)
def mu_of_a(a, M, U):
    A = (np.arange(1, M + 1)[:, None] * U).T           # sum m mu_m U_{m-1} <= a exp(a(cos-1))
    b = a * np.exp(a * (CT - 1))
    kap = 2 * ive(np.arange(1, M + 1), a)
    c = -np.array([1. if m % 3 else 1e-3 for m in range(1, M + 1)])
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(-2 * k, 2 * k) for k in kap], method='highs')
    return res.x if res.status == 0 else np.zeros(M)
def run(rho, R, Ms):
    d = 1 - rho ** 2; s = np.sqrt(d); step = min(.25, s / 1.5); n = 8; Rmax = 7.
    edges = np.unique(np.r_[0, R * np.array([.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16]), np.arange(step, Rmax + step, step)]); edges = edges[edges <= Rmax + 1e-9]
    r, dr = arcs3.rule(edges, n); xy = r[:, None] * r; a = rho * xy / d
    W = np.outer(dr, dr) * xy / d * np.exp(-(r[:, None] ** 2 + r * r) / (2 * (1 + rho)) - rho * (r[:, None] - r) ** 2 / (2 * d))
    p = arcs3.prof(r, R); centers = np.column_stack([np.zeros(len(r)), (1 + p[:, 0]) / 4, -(1 + p[:, 0]) / 4])
    cen, til, err = arcs3.evaluate(rho, R)
    ag = np.geomspace(1e-4, a.max() * 1.001, 90); la = np.log(np.maximum(a, 1e-4))
    out = []
    for M in Ms:
        U = cheb_u(M); mus = np.array([mu_of_a(x, M, U) for x in ag])          # (len ag, M)
        keep = 0.; frac = []
        for m in range(1, M + 1):
            mu = np.interp(la, np.log(ag), mus[:, m - 1]); v = np.sin(np.pi * m * p) / (np.pi * m)
            for i in (1, 2):
                u = v[:, i] * np.exp(2j * np.pi * m * centers[:, i]); H = W * mu
                keep += u.real @ (H @ u.real) + u.imag @ (H @ u.imag) - v[:, i] @ (H @ v[:, i])
        out.append((M, cen + keep, keep / (til - cen)))
    return cen, til, out
if __name__ == '__main__':
    want = {.98: (-1, -1, -1), .99: (1, -1, -1)}
    for rho in (.98, .99):
        cen, til, out = run(rho, .02, [1, 2, 4])
        print(f"r={rho} R=.02: centred {cen:+.3e} tiled {til:+.3e}", flush=True)
        for (M, b, f), sign in zip(out, want[rho]):
            print(f"   {M} exact modes: value {b:+.3e}, fraction of the loss retained {f:.3f}", flush=True)
            assert (b > 0) == (sign > 0)
    print("Signs as recorded. Floating point only; evaluated at the canonical tiling, not maximized.")
