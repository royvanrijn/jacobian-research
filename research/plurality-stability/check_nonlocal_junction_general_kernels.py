#!/usr/bin/env python3
"""Checks for NONLOCAL_JUNCTION_GENERAL_KERNELS.md.

Exact rational or integer arithmetic:
1. The fibre-pair inequality (GK3)-(GK5) for the kernels 1_{|h|<=c}, on random pairs of
   three-label rows, with equal middle labels and with different middle labels (the
   tetrahedral case of (GK9)).  Every even kernel that is nonincreasing in |h| is a
   nonnegative mixture of these indicators.
2. The centring step (GK4) alone.
3. The identity (GK13)-(GK15) of the retreating sector on a finite point set, for six
   cones and two integer kernels, including a repeated label on the retreating sector
   (the extra term stated after Corollary 6) and on a neighbour.
4. The pointwise label identity of the tetrahedral remark, all 64 cases.
Floating point, illustrations only:
5. The tetrahedral coordinates of (GK9), and the reflection exchanging two cells.
6. The slack identity (GK7) on a grid, for two radially truncated radial kernels and
   reflection-symmetric separated competitors; only the half x>0 of a disc is summed.
7. The containment of the reflected wedge in Step B of Theorem 5, and its failure when
   the neighbouring sector is narrower.
8. The relative cut (GK13) of the tapered retreat of Step D on a grid, for a tent kernel
   of range 3: negative for five cones covered by Theorem 5, positive for the tripod.
9. The Gaussian fibre obstruction (GK11) at one correlation.
The proofs in the note do not depend on any of these runs.
"""
import random
from fractions import Fraction as Fr

def exact(v):                      # guard: the rational tests must not fall back to floats
    assert isinstance(v, Fr), type(v)
    return v

def check(name, cond, detail=""):
    print(("ok   " if cond else "FAIL ") + name + (" : " + detail if detail else ""))
    if not cond:
        raise SystemExit(1)

def H(t, c):                       # H'' = 1_{|h|<=c}, H even, H(0)=H'(0)=0
    t = abs(t)
    return t * t / 2 if t <= c else c * t - c * c / 2

def pair(i1, i2, c):               # int int 1_{|x-y|<=c} over [a,b] x [a',b']
    (a, b), (a2, b2) = i1, i2
    return H(b - a2, c) + H(a - b2, c) - H(a - a2, c) - H(b - b2, c)

def cost(r1, r2, c):               # mass of pairs with different labels
    return sum(pair(i1, i2, c) for (l1, *i1) in r1 for (l2, *i2) in r2 if l1 != l2)

def random_row(R, rng):            # labels on [-R,R]; A on the far left, B on the far right
    cuts = sorted({Fr(rng.randint(-8 * R + 1, 8 * R - 1), 8) for _ in range(rng.randint(1, 7))})
    pts = [Fr(-R)] + cuts + [Fr(R)]
    labs = ["A"] + [rng.choice("AMB") for _ in range(len(pts) - 3)] + ["B"] if len(pts) > 2 else ["A"]
    return [(l, pts[i], pts[i + 1]) for i, l in enumerate(labs)]

def pad(row, R, W):                # extend by A on [-W,-R] and B on [R,W]
    return [("A", Fr(-W), Fr(-R))] + row + [("B", Fr(R), Fr(W))]

def star(row, R, W):               # centred rearrangement with the same M length
    m = sum((b - a for (l, a, b) in row if l == "M"), Fr(0))
    out = [("A", Fr(-W), -m / 2)]
    if m > 0:
        out.append(("M", -m / 2, m / 2))
    return out + [("B", m / 2, Fr(W))]

rng = random.Random(20261211)
R, worst, n = 4, None, 0
for _ in range(4000):
    c = Fr(rng.randint(1, 40), 8)
    W = R + int(c) + 2
    r1, r2 = random_row(R, rng), random_row(R, rng)
    d = exact(cost(pad(r1, R, W), pad(r2, R, W), c) - cost(star(r1, R, W), star(r2, R, W), c))
    worst = d if worst is None else min(worst, d)
    n += 1
check("fibre-pair inequality, indicator kernels, exact", worst >= 0, f"{n} pairs, least slack {worst}")

def relabel(row, new):             # rename the middle label
    return [(new if l == "M" else l, a, b) for (l, a, b) in row]
worst, n = None, 0
for _ in range(2000):
    c = Fr(rng.randint(1, 40), 8)
    W = R + int(c) + 2
    r1, r2 = random_row(R, rng), relabel(random_row(R, rng), "D")
    d = exact(cost(pad(r1, R, W), pad(r2, R, W), c) - cost(star(r1, R, W), relabel(star(relabel(r2, "M"), R, W), "D"), c))
    worst = d if worst is None else min(worst, d)
    n += 1
check("fibre-pair inequality, different middle labels, exact", worst >= 0, f"{n} pairs, least slack {worst}")

def F(u, c):                       # int 1_{|h|<=c} |u+h| dh
    u = abs(u)
    return c * c + u * u if u <= c else 2 * c * u
worst = min(exact(F(dc - d, c) + F(dc + d, c) - 2 * F(d, c))
            for dc, d, c in ((Fr(rng.randint(-40, 40), 8), Fr(rng.randint(-40, 40), 8), Fr(rng.randint(1, 40), 8))
                             for _ in range(20000)))
check("centring step F(dc-d)+F(dc+d) >= 2F(d), exact", worst >= 0, f"least slack {worst}")

import numpy as np
v = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)   # A,B,C,D
ex, ey, ew = (v[1] - v[0]), (v[2] - v[3]), (v[0] + v[1])
ex, ey, ew = ex / np.linalg.norm(ex), ey / np.linalg.norm(ey), ew / np.linalg.norm(ew)
check("tetrahedral frame is orthonormal", abs(ex @ ey) + abs(ex @ ew) + abs(ey @ ew) < 1e-12)
P = np.random.default_rng(3).standard_normal((200000, 3))
x, y, w = P @ ex, P @ ey, P @ ew
lab = np.argmax(P @ v.T, axis=1)
rule = np.where(np.abs(x) - np.abs(y) + np.sqrt(2) * w > 0, np.where(x < 0, 0, 1), np.where(y > 0, 2, 3))
check("tetrahedral cone = sign rule for |x|-|y|+sqrt(2)w (GK9)", bool((lab == rule).all()), "200000 points")

from scipy.signal import fftconvolve
h = 0.1; L = 9.0; N = int(round(2 * L / h)); xs = (np.arange(N) + 0.5) * h - L
S, X = np.meshgrid(xs, xs, indexing="ij")
m = int(round(6 / h)); zs = np.arange(-m, m + 1) * h; ZS, ZX = np.meshgrid(zs, zs, indexing="ij"); RR = np.hypot(ZS, ZX)
cut = 6.0 + 1e-9                                   # radial truncation: the kernels stay radial and nonincreasing
kern = {"exp(-|z|)": np.exp(-RR) * (RR <= cut), "(1+|z|^2)^(-5/2)": (1 + RR ** 2) ** -2.5 * (RR <= cut)}
g = -S - np.abs(X) / np.sqrt(3)
tests = {"bump": (g > 0) | ((S + 1) ** 2 + (np.abs(X) - 2.0) ** 2 < 0.64),
         "bite": (g > 0) & ~((S + 3) ** 2 + (np.abs(X) - 1.5) ** 2 < 1.0),
         "blunt": (g > 0) & (S < -0.8),
         "tongue": (g > 0) | ((np.abs(X) < 0.4) & (S < 1.5) & (S > -1))}
D = (X > 0) & (np.hypot(S, X) < 7.5); Pts = np.c_[S[D], X[D]]; gD = g[D]
for kn, kv in kern.items():
    G = kv * h * h
    def J(M):
        u = [M.astype(float), ((~M) & (X < 0)).astype(float), ((~M) & (X > 0)).astype(float)]
        return -sum((a * fftconvolve(a, G, mode="same")).sum() for a in u) * h * h
    kr = (lambda r: np.exp(-r)) if kn.startswith("exp") else (lambda r: (1 + r * r) ** -2.5)
    JY = J(g > 0); worst = 0.0; least = np.inf
    for tn, M in tests.items():
        mm = M[D]; p, q, gp, gq = Pts[mm], Pts[~mm], gD[mm], gD[~mm]; tot = 0.0
        for i in range(0, len(p), 400):
            a = p[i:i + 400]; ds = a[:, None, 0] - q[None, :, 0]
            rm = np.hypot(ds, a[:, None, 1] - q[None, :, 1]); rp = np.hypot(ds, a[:, None, 1] + q[None, :, 1])
            km = np.where(rm <= cut, kr(rm), 0); kp = np.where(rp <= cut, kr(rp), 0)   # same truncation as the convolution
            tot += ((2 * km + kp) * (gp[i:i + 400, None] < gq[None, :])).sum()
        inv4 = 4 * tot * h ** 4; dJ = J(M) - JY
        worst = max(worst, abs(dJ - inv4) / inv4); least = min(least, dJ)
    check(f"grid sanity {kn}: J(U*) = 4 Inv > 0", worst < 0.02 and least > 0, f"rel. mismatch {worst:.1e}, least J {least:.4f}")

# ---- The retreating sector: identity (GK13)-(GK15), exact integers on a finite point set ----
def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]

def in_sector(q, r0, r1):          # open sector counterclockwise from the ray r0 to the ray r1
    c = cross(r0, r1)
    if c > 0:
        return cross(r0, q) > 0 and cross(q, r1) > 0
    if c == 0:                     # opposite rays: a half-plane
        return cross(r0, q) > 0
    return not (cross(r1, q) >= 0 and cross(q, r0) >= 0)

pts = [(2 * i + 1, 2 * j + 1) for i in range(-7, 7) for j in range(-7, 7)]   # odd coordinates
UP, LOW = (2, 1), (2, -1)          # S_1 = {|y| < x/2}; g is proportional to x - 2|y|
cones = {"four sectors a,b,c,d": ([UP, (-1, 2), (-2, -3), LOW], "abcd"),
         "four sectors a,b,c,b": ([UP, (-1, 2), (-2, -3), LOW], "abcb"),
         "three sectors a,b,c": ([UP, (-1, 0), LOW], "abc"),
         "two sectors a,b": ([UP, LOW], "ab"),
         "five sectors a,b,a,c,d": ([UP, (-1, 2), (-2, 1), (-2, -3), LOW], "abacd"),
         "five sectors a,b,c,b,d": ([UP, (-1, 2), (-2, 1), (-2, -3), LOW], "abcbd")}
P_ = np.array(pts, dtype=np.int64)
d2 = ((P_[:, None, :] - P_[None, :, :]) ** 2).sum(axis=2)
int_kernels = {"1_{|z|<=6}": (d2 <= 36).astype(np.int64) * (d2 > 0), "max(0,200-|z|^2)": np.maximum(0, 200 - d2) * (d2 > 0)}
rs = np.random.default_rng(20261212)
for cname, (rays, labs) in cones.items():
    hh = len(rays)                 # sector 0 lies between rays[-1] and rays[0], sector j between rays[j-1] and rays[j]
    for r in rays:
        assert all(cross(r, q) != 0 for q in pts), "a sample point lies on a ray"
    sec = np.array([[j for j in range(hh) if in_sector(q, rays[j - 1], rays[j])] for q in pts])
    assert sec.shape == (len(pts), 1)
    sec = sec[:, 0]
    labC = np.array([ord(labs[j]) for j in sec])
    S1 = sec == 0
    up = P_[:, 1] > 0
    a, bp, bm = ord(labs[0]), ord(labs[1]), ord(labs[-1])
    key = (P_[:, 0] - 2 * np.abs(P_[:, 1])) * 1000 + np.arange(len(pts))   # level of g, ties broken by index
    chi = (bp != bm) * (up[:, None] != up[None, :])
    Ea_other = (labC == a) & ~S1
    idx1 = np.flatnonzero(S1)
    for kname, Km in int_kernels.items():
        cutC = int((Km * (labC[:, None] != labC[None, :])).sum())
        worst = 0
        for trial in range(150):
            D = np.zeros(len(pts), bool)
            if trial % 2:
                D[idx1] = rs.random(len(idx1)) < 0.5
            else:                  # a retreat-like set with noise
                D[idx1] = key[idx1] // 1000 + rs.integers(-4, 5, len(idx1)) < rs.integers(2, 12)
            labU = np.where(D, np.where(up, bp, bm), labC)
            J = int((Km * (labU[:, None] != labU[None, :])).sum()) - cutC
            tot = 0
            for i in np.flatnonzero(D):
                E = labC == (bp if up[i] else bm)
                low = S1 & (key < key[i]) & ~chi[i]
                high = S1 & (key > key[i])
                tot -= 2 * int(Km[i, E].sum() + Km[i, low].sum() - Km[i, high].sum() - Km[i, Ea_other].sum())
            inv = (S1 & ~D)[:, None] & D[None, :] & (key[:, None] < key[None, :])
            tot += int(((4 * Km - 2 * Km * chi) * inv).sum())
            worst = max(worst, abs(J - tot))
        check(f"identity (GK15), exact, {cname}, kernel {kname}", worst == 0, "150 sets D")

# ---- The label identity of the tetrahedral remark, all cases ----
ok = True
for mp in (0, 1):
    for mq in (0, 1):
        for sxp in (1, -1):
            for sxq in (1, -1):
                for syp in (1, -1):
                    for syq in (1, -1):
                        lp = ("A" if sxp < 0 else "B") if mp else ("C" if syp > 0 else "D")
                        lq = ("A" if sxq < 0 else "B") if mq else ("C" if syq > 0 else "D")
                        cx, cy = Fr(int(sxp * sxq < 0)), Fr(int(syp * syq < 0))
                        rhs = (1 - (cx + cy) / 2) * abs(mp - mq) + Fr(mp + mq, 2) * (cx - cy) + cy
                        ok &= exact(rhs) == int(lp != lq)
check("tetrahedral label identity, exact, 64 cases", ok)

# ---- The reflection exchanging two cells of the translated tetrahedral cone (floating point) ----
rs = np.random.default_rng(7)
nu = np.array([1.0, -1.0, np.sqrt(2)]) / 2            # unit normal of the face {x - y + sqrt(2) w = c}, x,y > 0
hfun = lambda q: np.abs(q[:, 0]) - np.abs(q[:, 1]) + np.sqrt(2) * q[:, 2]
q = rs.standard_normal((200000, 3)) * 3; cc = 0.37
cellB = (hfun(q) > cc) & (q[:, 0] > 0)
qr = q - 2 * ((q @ nu) - cc / 2)[:, None] * nu[None, :]
inC = (hfun(qr) < cc) & (qr[:, 1] > 0)
check("reflection across a face exchanges the two adjacent cells of the translated cone", bool((cellB == inC).all()), "200000 points")

# ---- Step B of Theorem 5: the reflected wedge (floating point) ----
rs = np.random.default_rng(5); bad = 0; ctrl = 0; ntr = 400
for _ in range(ntr):
    al = rs.uniform(0.05, 2 * np.pi / 3 - 0.01); t = rs.uniform(0.1, 3.0)
    rr_ = np.exp(rs.uniform(-7, 7, 600)); ph = rs.uniform(al / 2, 3 * al / 2, 600)
    qx, qy = t + rr_ * np.cos(ph), rr_ * np.sin(ph); th = np.arctan2(qy, qx)
    bad += int(((qy <= 0) | (th <= 0) | (th >= ph)).sum())             # needs 0 < theta < phi <= alpha/2 + alpha_2
    ctrl += int((th > al / 2 + 0.9 * al).any())                         # a neighbour of angle 0.9 alpha is left
check("reflected wedge has 0 < polar angle < 3 alpha/2 (Step B)", bad == 0, f"{ntr} wedges, 600 points each")
check("the containment fails for a narrower neighbour", ctrl == ntr)

# ---- Step D of Theorem 5: the tapered retreat on a grid, tent kernel of range 3 (floating point) ----
def retreat_J(angles_deg, labels, R, hg=0.1, rho=3.0):
    al = np.radians(np.array(angles_deg, float)); nh = len(al)
    edges = np.concatenate([[0.0], np.cumsum(al)])
    lab = np.array([ord(c) for c in labels]); a, bp, bm = lab[0], lab[1], lab[nh - 1]
    cot = 1 / np.tan(al[0] / 2)
    def labC(x, y):                # sector 0 is centred on the positive x-axis
        th = (np.arctan2(y, x) + al[0] / 2) % (2 * np.pi)
        return lab[np.minimum(np.searchsorted(edges, th, side="right") - 1, nh - 1)]
    def inD(x, y):
        gg = x - np.abs(y) * cot
        return (gg > 0) & (gg < np.clip(2 - np.hypot(x, y) / R, 0, 1))
    def labU(x, y):
        return np.where(inD(x, y), np.where(y > 0, bp, bm), labC(x, y))
    n = int(np.ceil(2 * R / hg)) + 2
    xs = (np.arange(-n, n) + 0.5) * hg                 # generic offsets: no grid point on a ray
    X, Y = np.meshgrid(xs + 0.3137 * hg, xs + 0.1711 * hg, indexing="ij")
    Dm = inD(X, Y); Pd = np.c_[X[Dm], Y[Dm]]
    mo = int(np.floor(rho / hg)); o = np.arange(-mo, mo + 1) * hg
    OX, OY = np.meshgrid(o, o, indexing="ij"); ro = np.hypot(OX, OY); keep = (ro <= rho) & (ro > 0)
    off = np.c_[OX[keep], OY[keep]]; kv = 1 - ro[keep] / rho
    tot = 0.0
    for i in range(0, len(Pd), 500):
        pp = Pd[i:i + 500]; qx = pp[:, None, 0] + off[None, :, 0]; qy = pp[:, None, 1] + off[None, :, 1]
        dU = labU(qx, qy) != labU(pp[:, 0], pp[:, 1])[:, None]
        dC = labC(qx, qy) != a
        wgt = np.where(inD(qx, qy), 1.0, 2.0)          # ordered pairs: both orders when q is outside D
        tot += ((dU.astype(float) - dC) * wgt * kv[None, :]).sum()
    return tot * hg ** 4

vals = {name: retreat_J(ang, labs, 12.0) for name, ang, labs in
        [("tripod", [120, 120, 120], "abc"), ("four sectors of 90", [90] * 4, "abcd"),
         ("sectors 90,135,135", [90, 135, 135], "abc"), ("sectors 90,270", [90, 270], "ab"),
         ("five sectors of 72", [72] * 5, "abcde"), ("sectors 60,120,60,120 labelled a,b,c,b", [60, 120, 60, 120], "abcb")]}
check("tapered retreat on a grid: cut decreases for the cones of Theorem 5",
      all(v < -1.0 for k, v in vals.items() if k != "tripod") and vals["tripod"] > 0,
      ", ".join(f"{k}: {v:+.3f}" for k, v in vals.items()))

from scipy.stats import norm
gl, gw = np.polynomial.legendre.leggauss(96)
def Phi2(a, b, rho):               # P(X<a, X'<b), correlation rho
    a, b = max(min(a, 40.0), -40.0), max(min(b, 40.0), -40.0)
    ang = (gl + 1) / 2 * np.arcsin(rho); wt = gw / 2 * np.arcsin(rho)
    return norm.cdf(a) * norm.cdf(b) + (wt * np.exp(-(a * a - 2 * a * b * np.sin(ang) + b * b) / (2 * np.cos(ang) ** 2))).sum() / (2 * np.pi)
def agree(cuts, rho):              # sum over the intervals between consecutive cuts of P(both inside)
    pts = [-np.inf] + list(cuts) + [np.inf]
    return sum(Phi2(v, v, rho) - 2 * Phi2(u, v, rho) + Phi2(u, u, rho) for u, v in zip(pts, pts[1:]))
mM, rho = 0.2, 0.999
delta, tau = norm.ppf((1 + mM) / 2), norm.ppf(mM)
dis_sorted, dis_tail = 1 - agree([-delta, delta], rho), 1 - agree([tau, delta], rho)
lim = (np.exp(-delta ** 2 / 2) - np.exp(-tau ** 2 / 2)) * np.arccos(rho) / np.pi
check("Gaussian fibres: A|M|B loses to M|A|B at m=0.2, rho=0.999", dis_tail < dis_sorted,
      f"{dis_sorted:.6f} against {dis_tail:.6f}; first-order prediction of the gap {lim:.6f}")
print("all checks passed")
