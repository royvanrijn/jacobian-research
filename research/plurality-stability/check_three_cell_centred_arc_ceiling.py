"""Floating-point diagnostic: centred-arc excess and canonical joint-tiling excess over the tripod for
p1(r)=C(1-R/r)_+, p2=p3=(1-p1)/2.  Tiling: colour 1 centred at angle 0, colours 2,3 adjacent on either side."""
import sys, numpy as np
from scipy.special import roots_legendre, erfc, ive
def prof(r, R):
    c = 1 / (3 * (np.exp(-R * R / 2) - R * np.sqrt(np.pi / 2) * erfc(R / np.sqrt(2))))
    p = c * np.maximum(1 - R / r, 0)
    return np.column_stack([p, (1 - p) / 2, (1 - p) / 2])
def rule(edges, n):
    t, w = roots_legendre(n)
    z = (edges[:-1] + edges[1:])[:, None] / 2 + np.diff(edges)[:, None] * t / 2
    return z.ravel(), (np.diff(edges)[:, None] * w / 2).ravel()
def evaluate(rho, R, n=8, Rmax=7.0):
    d = 1 - rho ** 2; s = np.sqrt(d)
    step = min(.25, s / 1.5)
    edges = np.unique(np.r_[0, R * np.array([.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16]), np.arange(step, Rmax + step, step)])
    edges = edges[edges <= Rmax + 1e-9]
    r, dr = rule(edges, n)
    xy = r[:, None] * r; a = rho * xy / d
    W = np.outer(dr, dr) * xy / d * np.exp(-(r[:, None] ** 2 + r * r) / (2 * (1 + rho)) - rho * (r[:, None] - r) ** 2 / (2 * d))
    M = int(60 + 8 * np.sqrt(a.max()))
    p = prof(r, R); cen = 0.; til = 0.; ref = 0.
    centers = np.column_stack([np.zeros(len(r)), (1 + p[:, 0]) / 4, -(1 + p[:, 0]) / 4])
    for m in range(M + 1):
        H = W * ive(m, a) * (1 if m == 0 else 2)
        v = p if m == 0 else np.sin(np.pi * m * p) / (np.pi * m)
        b = 1 / 3 if m == 0 else np.sin(np.pi * m / 3) / (np.pi * m)
        hs = H.sum()
        dl = sum(v[:, i] @ (H @ v[:, i]) for i in range(3)) - 3 * b * b * hs
        cen += dl
        if m:
            for i in (1, 2):
                u = v[:, i] * np.exp(2j * np.pi * m * centers[:, i])
                dl += u.real @ (H @ u.real) + u.imag @ (H @ u.imag) - v[:, i] @ (H @ v[:, i])
        til += dl; ref += 3 * b * b * hs
    exact = 1 / 3 + 3 / (4 * np.pi ** 2) * (np.arccos(-rho) ** 2 - np.arccos(rho / 2) ** 2)
    return cen, til, ref - exact
if __name__ == '__main__':
    want = {.95: (-1, -1), .96: (-1, -1), .9625: (1, -1), .98: (1, -1)}
    for rho in (.7, .85, .95, .96, .9625, .98):
        c, t, e = evaluate(rho, .02)
        print(f"r={rho} R=.02: centred {c:+.4e}  tiled {t:+.4e}  (tripod quadrature error {e:+.0e})", flush=True)
        assert abs(e) < 1e-9
        if rho in want:
            assert (c > 0) == (want[rho][0] > 0) and (t > 0) == (want[rho][1] > 0)
    print("Signs as recorded. Floating point only.")
