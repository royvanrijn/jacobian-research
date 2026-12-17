"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (CH3-CH5, mirror-reduced channel states).
Usage, from this directory: python check_three_cell_channel_states.py [SAMPLES]
Random simplex triples P and random admissible mode vectors c (sum zero, |c_l| <= s_l = sin(pi p_l)/pi).
Checks, and prints the worst slack of each:
  CH3  Re sum c_l conj(c'_l) <= U U' + Re(B conj B') + kappa kappa'/2  for the reduced states (U, B), kappa = |B|^2/U
  CH4  the reduced state obeys |B| <= U <= min_l f_l(B), f_l(B) = -Re(B w^l) + sqrt(3 s_l^2 - Im(B w^l)^2)
  CH5  at the full triangle (a, conj(tau)/a) all three f_l equal a, and U <= a + min_l grad f_l . (B - B*)
Nothing here is a proof."""
import sys, numpy as np

n = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
rng = np.random.default_rng(5)
om = np.exp(2j * np.pi * np.arange(3) / 3)


def triples(k):
    p = rng.dirichlet(rng.choice([.3, 1., 8.], 1) * np.ones(3), k)
    near = rng.random(k) < .4
    z = rng.standard_normal((k, 3)) * rng.choice([1e-3, 1e-2, .05], (k, 1))
    p[near] = np.clip(1 / 3 + z[near] - z[near].mean(1, keepdims=True), 1e-9, 1)
    return p / p.sum(1, keepdims=True)


def admissible(s):
    """random points of K(P): full triangles of either orientation, or rejection samples"""
    k = len(s)
    S, tau = (s * s).sum(1), (s * s) @ om
    a = np.sqrt((S + np.sqrt(np.maximum(S * S - 4 * abs(tau) ** 2, 0))) / 2)
    full = (a[:, None] * om[None, :] + (np.conj(tau) / a)[:, None] * np.conj(om)[None, :]) / np.sqrt(3)
    full = np.where(rng.random((k, 1)) < .5, full, np.conj(full)) * np.exp(2j * np.pi * rng.random((k, 1)))
    c = full.copy()
    part = rng.random(k) < .5
    for _ in range(60):
        c0 = s[:, 0] * np.sqrt(rng.random(k)) * np.exp(2j * np.pi * rng.random(k))
        c1 = s[:, 1] * np.sqrt(rng.random(k)) * np.exp(2j * np.pi * rng.random(k))
        ok = part & (abs(c0 + c1) <= s[:, 2])
        c[ok] = np.stack([c0, c1, -c0 - c1], 1)[ok]
        part &= ~ok
    return c, a, tau


def reduced(c):
    al, be = (c @ np.conj(om)) / np.sqrt(3), (c @ om) / np.sqrt(3)
    u, v = abs(al), abs(be)
    ph = be * np.conj(al)
    ph = np.where(abs(ph) > 0, ph / np.maximum(abs(ph), 1e-300), 1)
    return np.maximum(u, v), np.minimum(u, v) * ph


def f(s, B):
    z = B[:, None] * om[None, :]
    return -z.real + np.sqrt(np.maximum(3 * s * s - z.imag ** 2, 0)), 3 * s * s - z.imag ** 2


p, q = triples(n), triples(n)
s, t = np.sin(np.pi * p) / np.pi, np.sin(np.pi * q) / np.pi
c, a, tau = admissible(s)
d, _, _ = admissible(t)
(U, B), (V, D) = reduced(c), reduced(d)
lhs = (c * np.conj(d)).sum(1).real
m = U * V + B * np.conj(D)
k1, k2 = abs(B) ** 2 / np.maximum(U, 1e-300), abs(D) ** 2 / np.maximum(V, 1e-300)
print(f"CH3 pair <= |UU'+B conj B'|: worst excess {np.max(lhs - abs(m)):+.2e}")
print(f"CH3 |m| <= UU' + Re B conj B' + kk'/2: worst excess {np.max(abs(m) - U * V - (B * np.conj(D)).real - k1 * k2 / 2):+.2e}, "
      f"largest (|m|-Re m)/(kk'/2) {np.max((abs(m) - m.real) / np.maximum(k1 * k2 / 2, 1e-300)):.6f}")
fl, rad = f(s, B)
print(f"CH4 |B| <= U: worst {np.max(abs(B) - U):+.2e};  U <= min_l f_l(B): worst {np.max(U - fl.min(1)):+.2e};  "
      f"radicand below zero at {np.sum(rad.min(1) < -1e-12)} states")
Bs = np.conj(tau) / a
fs, _ = f(s, Bs)
z = Bs[:, None] * om[None, :]
root = np.sqrt(np.maximum(3 * s * s - z.imag ** 2, 1e-300))
# gradient of f_l in B as a complex number g: d f = Re(conj(g) dB)
g = -np.conj(om)[None, :] - (z.imag / root) * (1j * np.conj(om))[None, :]
cone = a[:, None] + (np.conj(g) * (B - Bs)[:, None]).real
okc = (abs(Bs) < .9 * a) & (root.min(1) > 1e-6)
print(f"CH5 full triangle: max |f_l(B*) - a| {np.max(abs(fs - a[:, None])[okc]):.2e};  "
      f"U <= a + min_l grad f_l.(B-B*): worst {np.max((U - cone.min(1))[okc]):+.2e}")
# cone constant kappa(P) = min over unit e of max_l (-grad f_l . e), by sampling directions
e = np.exp(2j * np.pi * np.arange(720) / 720)
drop = np.max(-(np.conj(g)[:, :, None] * e[None, None, :]).real, axis=1).min(1)
dev = np.abs(p - 1 / 3).max(1)
for lo, hi in ((0, .01), (.01, .05), (.05, .1), (.1, .2), (.2, 1)):
    sel = okc & (dev >= lo) & (dev < hi)
    if sel.any():
        print(f"  cone constant for max deviation in [{lo},{hi}): min {drop[sel].min():.4f}, median {np.median(drop[sel]):.4f}  ({sel.sum()} triples)")
