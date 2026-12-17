"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (pairwise misalignment and its lifts).
Usage, from this directory: python check_three_cell_pairwise_misalignment.py        (NumPy; about a minute)

For simplex triples p, p' put s_l = sin(pi p_l)/pi, K(p) = {c in C^3: sum c = 0, |c_l| <= s_l} and
    Delta(p,p') = sum_l s_l s'_l - max over c in K(p), c' in K(p') of Re sum_l c_l conj(c'_l).
The maximum is computed by alternating exact linear maximizations from several starts, so the printed
Delta can be too large where the alternation stalls.  Nothing here is a proof."""
import numpy as np

rng = np.random.default_rng(1)
s_ = lambda p: np.sin(np.pi * p) / np.pi
OM = np.exp(2j * np.pi * np.arange(3) / 3)


def full(s):
    """A closed triangle with side lengths s (they always satisfy the triangle inequality)."""
    c = (s[..., 2] ** 2 - s[..., 0] ** 2 - s[..., 1] ** 2) / np.maximum(2 * s[..., 0] * s[..., 1], 1e-300)
    t1 = s[..., 0] + 0j
    t2 = s[..., 1] * np.exp(1j * np.arccos(np.clip(c, -1, 1)))
    return np.stack([t1, t2, -t1 - t2], -1)


def lmo(g, s, t):
    """argmax of Re sum c_l conj(g_l) over K: a rotated full triangle of either orientation, or two full
    sides pointing away from one g_k with the third side closing the triangle."""
    cands, vals = [], []
    for tt in (t, np.conj(t)):
        z = (tt * np.conj(g)).sum(-1)
        c = tt * np.where(np.abs(z) > 1e-300, np.conj(z) / np.maximum(np.abs(z), 1e-300), 1)[..., None]
        cands.append(c)
        vals.append((c * np.conj(g)).sum(-1).real)
    for k in range(3):
        dif = g - g[..., k:k + 1]
        c = s * dif / np.maximum(np.abs(dif), 1e-300)
        c[..., k] = 0
        ck = -c.sum(-1)
        ok = np.abs(ck) <= s[..., k] * (1 + 1e-12)
        c[..., k] = ck
        cands.append(c)
        vals.append(np.where(ok, (c * np.conj(g)).sum(-1).real, -np.inf))
    i = np.stack(vals).argmax(0)
    return np.take_along_axis(np.stack(cands), i[None, ..., None], 0)[0]


def misalignment(p, q, starts=5, iters=30):
    """Delta(p,q) and its value when both triangles are full: s.s' - |a a' + b conj(b')|."""
    s, sp = s_(p), s_(q)
    t, tp = full(s), full(sp)
    best = np.full(len(p), -np.inf)
    for st in range(starts):
        cp = tp if st == 0 else np.conj(tp) if st == 1 else rng.normal(size=tp.shape) + 1j * rng.normal(size=tp.shape)
        for _ in range(iters):
            c = lmo(cp, s, t)
            cp = lmo(c, sp, tp)
        best = np.maximum(best, (c * np.conj(cp)).sum(-1).real)
    (a, b), (ap, bp) = ab(p), ab(q)
    return (s * sp).sum(-1) - best, (s * sp).sum(-1) - np.abs(a * ap + b * np.conj(bp))


def ab(p):
    """c = alpha e_+ + beta e_- for a full triangle: a = |alpha| >= |beta|, b = alpha conj(beta)/a = tau/a."""
    s2 = s_(p) ** 2
    S, tau = s2.sum(-1), s2 @ OM
    a = np.sqrt((S + np.sqrt(np.maximum(S * S - 4 * np.abs(tau) ** 2, 0))) / 2)
    return a, tau / np.maximum(a, 1e-300)


if __name__ == "__main__":
    m = 12
    N = 3 * m
    T = np.array([(i, j, N - i - j) for i in range(N + 1) for j in range(N + 1 - i)])
    I, J = np.triu_indices(len(T), 1)
    P = T / N
    D, Dfull = misalignment(P[I], P[J])
    e = ((P[I] - P[J]) ** 2).sum(1)
    dev = np.maximum(np.abs(P[I] - 1 / 3).max(1), np.abs(P[J] - 1 / 3).max(1))
    print(f"lattice of step 1/{N}: {len(T)} triples, {len(I)} pairs")
    for rho in (.06, .12, .2, 1):
        k = dev <= rho + 1e-12
        print(f"  deviations <= {rho}: Delta/|p-p'|^2 in [{(D[k] / e[k]).min():.4f}, {(D[k] / e[k]).max():.4f}], "
              f"largest (full - Delta)/|p-p'|^2 = {((Dfull[k] - D[k]) / e[k]).max():.1e}")
    near = dev <= .06 + 1e-12
    assert .09 < (D[near] / e[near]).min() and (D[near] / e[near]).max() < .15 and np.all(D > -1e-12)
    assert np.abs(Dfull[dev <= .12 + 1e-12] - D[dev <= .12 + 1e-12]).max() < 1e-9 and (Dfull - D).max() > 1e-3
    # two-label pairs have no misalignment, so no nonnegative label-separable minorant exists
    two = (T[I][:, 2] == 0) & (T[J][:, 2] == 0)
    print(f"  pairs with the third label absent in both: largest Delta = {D[two].max():.1e}")
    assert D[two].max() < 1e-12
    # the feature bound  Delta >= |tau - tau'|^2 / (6 s0^2) - |s - s'|^2 / 2
    s = s_(P)
    tau = (s * s) @ OM
    Dt = np.abs(tau[I] - tau[J]) ** 2 / (6 * s_(1 / 3) ** 2) - ((s[I] - s[J]) ** 2).sum(1) / 2
    print(f"  feature bound: largest (bound - Delta) = {(Dt - D).max():.1e}; bound/|p-p'|^2 in "
          f"[{(Dt[near] / e[near]).min():.4f}, {(Dt[near] / e[near]).max():.4f}] for deviations <= .06, "
          f"least value {Dt.min():.4f}")
    assert (Dt - D).max() < 1e-9 and Dt.min() < -.01
    print("All stated signs hold on this lattice.")
