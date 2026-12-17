"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (one exact mode).  Local ascent only.
Usage, from this directory: python check_three_cell_one_mode_ascent.py RHO R [STEPS [fix]]
STEPS > 0 also moves the profile uphill; "fix" holds its weighted distance from 1/3 fixed.  Requires NumPy and SciPy.
B(p,c) = centred(p) - sum_i s_i' G s_i + sum_i Re c_i' G conj(c_i),  G = W * a e^{-2a},  s_i = sin(pi p_i)/pi,
constraints per radius: sum_i c_i = 0, |c_i| <= s_i.  Reported: B - tripod (same quadrature)."""
import sys, time, numpy as np
from scipy.special import ive
import check_three_cell_centred_arc_ceiling as arcs3
class Model:
    def __init__(self, rho, R, n=6, Rmax=5.5):
        d = 1 - rho ** 2; s = np.sqrt(d); step = min(.25, s / 1.5)
        edges = np.unique(np.r_[0, R * np.array([.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16]), np.arange(step, Rmax + step, step)]); edges = edges[edges <= Rmax + 1e-9]
        self.r, dr = arcs3.rule(edges, n); r = self.r; xy = r[:, None] * r; self.a = rho * xy / d
        self.W = np.outer(dr, dr) * xy / d * np.exp(-(r[:, None] ** 2 + r * r) / (2 * (1 + rho)) - rho * (r[:, None] - r) ** 2 / (2 * d))
        self.M = int(40 + 7 * np.sqrt(self.a.max()))
        self.H = [self.W * ive(m, self.a) * (1 if m == 0 else 2) for m in range(self.M + 1)]
        self.G = self.W * self.a * np.exp(-2 * self.a)
        self.w = self.H[0].sum(1); self.w /= self.w.sum()                     # radial Gaussian weights (row sums of mode 0)
        self.hs = [h.sum() for h in self.H]
    def centred(self, p, grad=False):
        val = 0.; g = np.zeros_like(p)
        for m, H in enumerate(self.H):
            v = p if m == 0 else np.sin(np.pi * m * p) / (np.pi * m)
            b = 1 / 3 if m == 0 else np.sin(np.pi * m / 3) / (np.pi * m)
            Hv = H @ v; val += (v * Hv).sum() - 3 * b * b * self.hs[m]
            if grad: g += 2 * Hv * (1 if m == 0 else np.cos(np.pi * m * p))
        return (val, g) if grad else val
    def lmo(self, g, s, iters=60):
        """argmax Re sum_i conj(g_i) c_i over sum c=0, |c_i|<=s_i (per row): weighted Fermat point, smoothed Weiszfeld."""
        lam = (g * s).sum(1) / np.maximum(s.sum(1), 1e-300); eps = 1e-12 + 1e-9 * np.abs(g).max()
        for _ in range(iters):
            wgt = s / np.sqrt(np.abs(g - lam[:, None]) ** 2 + eps ** 2)
            lam = (wgt * g).sum(1) / np.maximum(wgt.sum(1), 1e-300)
        dist = np.sqrt(np.abs(g - lam[:, None]) ** 2 + eps ** 2)
        c = s * (g - lam[:, None]) / dist
        c -= s * (c.sum(1) / np.maximum(s.sum(1), 1e-300))[:, None] * 0      # (residual left in; reported)
        return c, np.abs(g - lam[:, None])
    def maxQ(self, s, c0, iters=40):
        c = c0; q = -1
        for _ in range(iters):
            g = 2 * (self.G @ c); c2, dist = self.lmo(g, s)
            q2 = np.real(np.conj(c2) * (self.G @ c2)).sum()
            if q2 <= q * (1 + 1e-10) and q > 0: break
            c, q = c2, q2
        g = 2 * (self.G @ c); _, dist = self.lmo(g, s)
        return q, c, dist, np.abs(c.sum(1)).max()
    def bound(self, p, c0, grad=False):
        s = np.sin(np.pi * p) / np.pi
        q, c, dist, res = self.maxQ(s, c0)
        Gs = self.G @ s; ded = (s * Gs).sum()
        if not grad: return self.centred(p) - ded + q, c, q, ded, res
        F, gF = self.centred(p, True)
        g = gF - 2 * Gs * np.cos(np.pi * p) + dist * np.cos(np.pi * p)
        return F - ded + q, c, q, ded, res, g
    def project(self, p):
        for _ in range(30):
            p = np.clip(p, 0, 1); p /= p.sum(1, keepdims=True)
            p += (1 / 3 - self.w @ p)[None, :]
        p = np.clip(p, 0, 1); return p / p.sum(1, keepdims=True)
def canonical(p):
    s = np.sin(np.pi * p) / np.pi; cen = np.column_stack([np.zeros(len(p)), (1 + p[:, 0]) / 4, -(1 + p[:, 0]) / 4])
    return s * np.exp(2j * np.pi * cen)
if __name__ == '__main__':
    rho = float(sys.argv[1]); R = float(sys.argv[2]); steps = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    t0 = time.time(); mdl = Model(rho, R); p = arcs3.prof(mdl.r, R); rng = np.random.default_rng(0)
    print(f"rho={rho} R={R}: nodes {len(mdl.r)}, modes {mdl.M}, setup {time.time() - t0:.0f}s; mass error {np.abs(mdl.w @ p - 1 / 3).max():.1e}", flush=True)
    p = mdl.project(p); cc = canonical(p); s = np.sin(np.pi * p) / np.pi
    F = mdl.centred(p); qc = np.real(np.conj(cc) * (mdl.G @ cc)).sum(); ded = (s * (mdl.G @ s)).sum()
    print(f"centred {F:+.4e}; one-mode bound at canonical tiling {F - ded + qc:+.4e}", flush=True)
    best = -9
    for k in range(6):
        c0 = cc if k == 0 else s * np.exp(2j * np.pi * rng.random(s.shape)) if k < 4 else s * np.exp(2j * np.pi * (rng.random(3)[None, :] + .05 * rng.standard_normal(s.shape)))
        B, c, q, ded, res = mdl.bound(p, c0); best = max(best, B)
        print(f"  start {k}: maximised one-mode bound {B:+.4e}  (Q {q:.4e} of cap {ded:.4e}; tiling residual {res:.1e})", flush=True)
    print(f"one-mode bound maximised over first-mode vectors: {best:+.4e}", flush=True)
    c = cc; eta = .02; NORM0 = np.sqrt((mdl.w[:, None] * (p - 1 / 3) ** 2).sum())
    for it in range(steps):
        B, c, q, ded, res, g = mdl.bound(p, c, True)
        d = g / mdl.w[:, None]; d -= d.mean(1, keepdims=True); d -= (mdl.w @ d)[None, :]
        d /= np.abs(d).max() + 1e-300
        while eta > 1e-7:
            p2 = mdl.project(p + eta * d)
            if len(sys.argv) > 4:                       # keep the weighted distance from 1/3 fixed
                for _ in range(3):
                    z = p2 - 1 / 3; p2 = mdl.project(1 / 3 + z * NORM0 / np.sqrt((mdl.w[:, None] * z * z).sum()))
            B2 = mdl.bound(p2, c)[0]
            if B2 > B: p = p2; eta *= 1.5; break
            eta /= 2
        if it % 5 == 0 or eta <= 1e-7:
            print(f"  ascent {it}: bound {B:+.4e} centred {mdl.centred(p):+.4e} step {eta:.1e}  min p {p.min():.3f}  max|p-1/3| weighted {np.sqrt((mdl.w[:, None] * (p - 1 / 3) ** 2).sum()):.3e}", flush=True)
        if eta <= 1e-7: break
    if steps:
        B = mdl.bound(p, c)[0]; print(f"after profile ascent: one-mode bound {B:+.4e}, centred {mdl.centred(p):+.4e}", flush=True)
