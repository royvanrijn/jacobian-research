"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (one exact mode, wider search).
Usage, from this directory: python check_three_cell_one_mode_search.py RHO KIND NORM [STEPS]
KIND is wpR, jumpR, ring, asym, asym2, core2 or rand; NORM 0 keeps the natural distance from 1/3.
Floating point, fixed-norm projected ascent from one starting profile; prints one summary line."""
import sys, time, numpy as np
import check_three_cell_centred_arc_ceiling as arcs3
import check_three_cell_one_mode_ascent as onemode
rho = float(sys.argv[1]); kind = sys.argv[2]; norm = float(sys.argv[3]); steps = int(sys.argv[4]) if len(sys.argv) > 4 else 100
t0 = time.time(); mdl = onemode.Model(rho, .02); r = mdl.r; w = mdl.w; rng = np.random.default_rng(sum(map(ord, kind)))
bal = lambda f: f - w @ f
def shape():
    if kind.startswith('wp'): return arcs3.prof(r, float(kind[2:])) - 1 / 3
    if kind.startswith('jump'):
        R0 = float(kind[4:]); ins = r < R0; m = w[ins].sum(); out1 = (1 / 3) / (1 - m)
        p1 = np.where(ins, 0, out1); return np.column_stack([p1, (1 - p1) / 2, (1 - p1) / 2]) - 1 / 3
    if kind == 'ring': f = bal(np.exp(-(r - 1.5) ** 2 / .1)); return np.outer(f, [1, -.5, -.5])
    if kind == 'asym': f = bal((r < 1).astype(float)); return np.outer(f, [0, 1, -1])
    if kind == 'asym2': f = bal(r * r); return np.outer(f, [1, 0, -1]) * .1
    if kind == 'core2': f = bal(np.exp(-r * r / .02)); g = bal(np.exp(-(r - .6) ** 2 / .05)); return np.outer(f, [-1, .5, .5]) + np.outer(g, [0, 1, -1])
    z = np.zeros((len(r), 3))
    for _ in range(6):
        f = bal(np.exp(-(r - rng.uniform(0, 3)) ** 2 / rng.uniform(.01, .5))); v = rng.standard_normal(3); z += np.outer(f, v - v.mean())
    return z
nrm = lambda p: np.sqrt((w[:, None] * (p - 1 / 3) ** 2).sum())
def renorm(p, n0):
    for _ in range(4): p = mdl.project(1 / 3 + (p - 1 / 3) * n0 / nrm(p))
    return p
z = shape(); p = mdl.project(1 / 3 + z)
if norm > 0: p = renorm(mdl.project(1 / 3 + z * norm / nrm(1 / 3 + z)), norm)
n0 = nrm(p)
s = np.sin(np.pi * p) / np.pi
cen = np.column_stack([np.zeros(len(r)), (p[:, 0] + p[:, 1]) / 2, -(p[:, 0] + p[:, 2]) / 2]); c = s * np.exp(2j * np.pi * cen)
B0 = max(mdl.bound(p, c)[0], mdl.bound(p, s * np.exp(2j * np.pi * rng.random(s.shape)))[0]); X0 = mdl.centred(p)
eta = .02; B = B0; it = 0
for it in range(steps):
    B, c, q, ded, res, g = mdl.bound(p, c, True)
    d = g / w[:, None]; d -= d.mean(1, keepdims=True); d -= (w @ d)[None, :]; d /= np.abs(d).max() + 1e-300
    ok = False
    while eta > 1e-7:
        p2 = renorm(mdl.project(p + eta * d), n0); B2 = mdl.bound(p2, c)[0]
        if B2 > B: p = p2; B = B2; eta *= 1.5; ok = True; break
        eta /= 2
    if not ok or time.time() - t0 > 1500: break
Br = mdl.bound(p, s * 0 + (np.sin(np.pi * p) / np.pi) * np.exp(2j * np.pi * rng.random(s.shape)))[0]
B = max(B, Br)
print(f"rho={rho} {kind:7s} norm {n0:.4f}: start centred {X0:+.3e} one-mode {B0:+.3e} -> after {it + 1} steps one-mode {B:+.3e} "
      f"(centred {mdl.centred(p):+.3e}, B/norm^2 {B / n0 ** 2:+.4f}, min p {p.min():.3f}) {'POSITIVE' if B > 0 else ''} [{time.time() - t0:.0f}s]", flush=True)
