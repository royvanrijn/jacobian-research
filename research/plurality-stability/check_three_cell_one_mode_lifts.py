"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (lifts of the one-mode bound).
Usage, from this directory: python check_three_cell_one_mode_lifts.py RHO LIFT KIND NORM [Y0 [STEPS]]
LIFT  pair     centred(p) + iint G (|a a' + b conj(b')| - s.s')           explicit, both triangles full
      feature  centred(p) - iint Gc (|tau-tau'|^2/(6 s0^2) - |s-s'|^2/2)  label-separable features,
               Gc = G restricted to radii >= Y0
      schur    centred(p) - <s,Gs> + int (eta_a a^2 + eta_b beta^2), eta = (G theta)/theta, with the fixed
               weights theta_a = a, theta_b = beta + floor of the Wu-Peng profile of core radius Y0
               (the two-channel bound CH1 for full triangles, made unary by a Schur test)
      paira    the pair lift plus D_G(a) = sum g a^2 - <a,Ga>: the channel a made unary, valid where pair is
      chmod    centred(p) - <s,Gs> + <a,Ga> + <|b|,G|b|>: CH1 at full triangles, modulus of the second channel
KIND  wpR (Wu-Peng profile of core radius R), eig, eigp, asym, ring, core2 or rand;  NORM 0 keeps the natural size.
Fixed-norm projected ascent from one start; prints one line.  Nothing here is a proof."""
import sys, time, numpy as np
import check_three_cell_centred_arc_ceiling as arcs3
import check_three_cell_one_mode_ascent as onemode

rho, lift, kind, norm = float(sys.argv[1]), sys.argv[2], sys.argv[3], float(sys.argv[4])
y0 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.
steps = int(sys.argv[6]) if len(sys.argv) > 6 else 400
t0 = time.time()
mdl = onemode.Model(rho, .02)
r, w, G = mdl.r, mdl.w, mdl.G
rng = np.random.default_rng(sum(map(ord, kind)))
om = np.exp(2j * np.pi * np.arange(3) / 3)
nb = 1 / np.sqrt(3 * (np.sin(np.pi / 3) / np.pi) ** 2)
Gc = G * np.outer(r >= y0, r >= y0)
gG = Gc.sum(1)


def channels(p):
    s = np.sin(np.pi * p) / np.pi
    S, tau = (s * s).sum(1), (s * s) @ om
    D = np.sqrt(np.maximum(S * S - 4 * np.abs(tau) ** 2, 1e-30))
    a = np.sqrt((S + D) / 2)
    return s, S, tau, D, a


if lift == 'schur':
    ref = mdl.project(arcs3.prof(r, y0))
    _, Sr, _, _, ar = channels(ref)
    br = np.sqrt(np.maximum(Sr - ar * ar, 0))
    thb = br + 1e-3 * br.max()
    etaa, etab = (G @ ar) / ar, (G @ thb) / thb


def lifted(p, grad=False):
    s, cs = np.sin(np.pi * p) / np.pi, np.cos(np.pi * p)
    dS = 2 * s * cs
    if lift == 'schur':
        s, S, tau, D, a = channels(p)
        Gs = G @ s
        val = (etab * (S - a * a)).sum() + (etaa * a * a).sum() - (s * Gs).sum()
        if not grad:
            return mdl.centred(p) + val
        dD = (S[:, None] * dS - 4 * np.real(np.conj(tau)[:, None] * dS * om[None, :])) / D[:, None]
        da = (dS + dD) / (4 * a[:, None])
        g = etab[:, None] * dS + (2 * (etaa - etab) * a)[:, None] * da - 2 * Gs * cs
    elif lift == 'chmod':
        s, S, tau, D, a = channels(p)
        be = np.sqrt(np.maximum(S - a * a, 1e-30))
        Gs, Ga, Gb = G @ s, G @ a, G @ be
        val = (a * Ga).sum() + (be * Gb).sum() - (s * Gs).sum()
        if not grad:
            return mdl.centred(p) + val
        dD = (S[:, None] * dS - 4 * np.real(np.conj(tau)[:, None] * dS * om[None, :])) / D[:, None]
        da = (dS + dD) / (4 * a[:, None])
        db = (dS - 2 * a[:, None] * da) / (2 * be[:, None])
        g = 2 * Ga[:, None] * da + 2 * Gb[:, None] * db - 2 * Gs * cs
    elif lift in ('pair', 'paira'):
        S, tau = (s * s).sum(1), (s * s) @ om
        D = np.sqrt(np.maximum(S * S - 4 * np.abs(tau) ** 2, 1e-30))
        a = np.sqrt((S + D) / 2)
        b = tau / a
        m = np.outer(a, a) + np.outer(b, np.conj(b))
        am = np.maximum(np.abs(m), 1e-300)
        Gs = G @ s
        val = (G * am).sum() - (s * Gs).sum()
        gfull = G.sum(1)
        if lift == 'paira':
            val += (gfull * a * a).sum() - (a * (G @ a)).sum()
        if not grad:
            return mdl.centred(p) + val
        U = G * np.conj(m) / am
        ga, gb = 2 * np.real(U @ a), np.conj(2 * (U @ np.conj(b)))
        if lift == 'paira':
            ga = ga + 2 * gfull * a - 2 * (G @ a)
        dtau = dS * om[None, :]
        dD = (S[:, None] * dS - 4 * np.real(np.conj(tau)[:, None] * dtau)) / D[:, None]
        da = (dS + dD) / (4 * a[:, None])
        db = dtau / a[:, None] - (tau / a ** 2)[:, None] * da
        g = ga[:, None] * da + np.real(np.conj(gb)[:, None] * db) - 2 * Gs * cs
    else:
        b = (s * s) @ om * nb
        Gb, Gs = Gc @ b, Gc @ s
        val = -((gG * np.abs(b) ** 2).sum() - np.real(np.conj(b) * Gb).sum()) + (gG[:, None] * s * s).sum() - (s * Gs).sum()
        if not grad:
            return mdl.centred(p) + val
        g = -2 * np.real((gG * np.conj(b) - np.conj(Gb))[:, None] * om[None, :]) * dS * nb + (2 * gG[:, None] * s - 2 * Gs) * cs
    F, gF = mdl.centred(p, True)
    return F + val, gF + g, F


bal = lambda f: f - w @ f


def shape():
    if kind.startswith('wp'):
        return arcs3.prof(r, float(kind[2:])) - 1 / 3
    if kind == 'ring':
        return np.outer(bal(np.exp(-(r - 1.5) ** 2 / .1)), [1, -.5, -.5])
    if kind == 'core2':
        return np.outer(bal(np.exp(-r * r / .02)), [-1, .5, .5]) + np.outer(bal(np.exp(-(r - .6) ** 2 / .05)), [0, 1, -1])
    if kind == 'asym':
        return np.outer(bal(1 / np.maximum(r, .05)), [0, 1, -1])
    if kind in ('eig', 'eigp'):
        return np.outer(bal(1 / np.maximum(r, .02)), [-1, .5, .5]) * (1 if kind == 'eig' else -1)
    z = np.zeros((len(r), 3))
    for _ in range(6):
        v = rng.standard_normal(3)
        z += np.outer(bal(np.exp(-(r - rng.uniform(0, 3)) ** 2 / rng.uniform(.01, .5))), v - v.mean())
    return z


nrm = lambda p: np.sqrt((w[:, None] * (p - 1 / 3) ** 2).sum())


def renorm(p, n0):
    for _ in range(4):
        p = mdl.project(1 / 3 + (p - 1 / 3) * n0 / nrm(p))
    return p


z = shape()
p = mdl.project(1 / 3 + z)
if norm > 0:
    p = renorm(mdl.project(1 / 3 + z * norm / nrm(1 / 3 + z)), norm)
n0, eta = nrm(p), .02
for it in range(steps):
    L, g, F = lifted(p, True)
    d = g / w[:, None]
    d -= d.mean(1, keepdims=True)
    d -= (w @ d)[None, :]
    d /= np.abs(d).max() + 1e-300
    ok = False
    while eta > 1e-7:
        p2 = renorm(mdl.project(p + eta * d), n0)
        if lifted(p2) > L:
            p, eta, ok = p2, eta * 1.5, True
            break
        eta /= 2
    if not ok or time.time() - t0 > 520:
        break
L, g, F = lifted(p, True)
s = np.sin(np.pi * p) / np.pi
B = max(mdl.bound(p, s * np.exp(2j * np.pi * rng.random(s.shape)))[0] for _ in range(2))
if lift in ('pair', 'paira', 'chmod'):
    s, S, tau, D, a = channels(p)
    b = tau / a
    m = np.outer(a, a) + np.outer(b, np.conj(b))
    print(f"  pieces: D_G(a) {(G.sum(1) * a * a).sum() - a @ G @ a:.3e}, sum G(|m|-Re m) {(G * (np.abs(m) - m.real)).sum():.3e}, "
          f"sum G(|b||b'|-Re b conj b') {(G * (np.abs(np.outer(b, np.conj(b))) - np.outer(b, np.conj(b)).real)).sum():.3e}, max|b|/a {np.abs(b / a).max():.3f}")
print(f"rho={rho} lift={lift} y0={y0} {kind} norm {n0:.4f}: {it + 1} steps, lifted {L:+.3e}, centred {F:+.3e}, "
      f"one-mode by ascent over mode vectors {B:+.3e}, lifted/norm^2 {L / n0 ** 2:+.4f}, min p {p.min():.3f}", flush=True)
