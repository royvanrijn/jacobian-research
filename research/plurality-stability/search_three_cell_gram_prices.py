"""Search for GPW1 pair prices with AR1 rounding multipliers.  Floating point, no proof.

The output is a candidate for check_three_cell_refined_widths.py; only that directed replay enters a proof.
Requires python-flint (tables only), NumPy and g++ with OpenMP.  Memory: about 4 K^2 PAIRS bytes plus 8 GB.

    tables N COUNT RATIO OUT.npz
        Integer tables of check_knot at the rate N/10000 on the width grid mesh_width(COUNT, RATIO).
    refine START.xz OUT.xz
        Carry a price file from 128 to 255 knots per sign.  The finer grid contains the coarser one.
    search TABLE.npz START.xz OUT.xz ITERS LR EPS0 EPS1 FEE ULR PLR
        Adam ascent on a soft minimum of the triple tests over the pair charges, the multipliers (step
        ULR * LR, 0 keeps them) and the Gram parameters (step PLR * LR, 0 keeps them).  After every step
        the pair charges are repaired so that every pair inequality holds in floating point.
        Multipliers are read from START with the suffix _fees.xz, or set to one.  Writes OUT and its _fees.xz.

A stop file named STOP next to OUT ends the search after the current step.
"""

import ctypes as ct
import lzma
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def tables(n, count, ratio, out):
    from flint import arb as R
    from flint import ctx

    from check_three_cell_bernstein_width_prices import mesh
    from check_three_cell_gram_prices import DEN, fixed, mesh_width, radial, trig, triples
    from check_three_cell_reciprocal_widths import compact

    ctx.prec = 384
    grid = mesh_width(count, ratio)
    z = [R(t) / DEN for t in grid]
    tr = triples(grid)
    F, D = trig(z)
    panels = compact(False)[1]
    edges, y, tags, m, inv = mesh(panels, L=9 * (len(panels) - 1) + 1)
    L = len(y)
    h = [v.min(1) for v in tags]
    s = [(2 * v * (-v * v).exp() / h[i]).sqrt() for i, v in enumerate(tags)]
    q = np.array([fixed(m[i] / (h[i] * s[i] * s[i]), 1 << 36) + 1 for i in range(L)], dtype=np.int64)
    ctx.prec = 112
    U, ker = radial(R(n) / 10000, edges, y, tags, m, inv, s, h, D, 14)
    S = np.array([fixed(a) for a in s], dtype=np.int32)
    X = np.array([[fixed(s[i] * h[i] * x, 1 << 62) for x in z] for i in range(L)], dtype=np.int64)
    np.savez(out, rate=n, U=U, ker=ker, S=S, X=X, F=F, q=q, idx=tr[0], weight=tr[1],
             grid=np.array(grid, dtype=np.int64), tags=np.array([float(v) for v in tags]),
             h=np.array([float(v) for v in h]), s=np.array([float(v) for v in s]))


def refine(start, out):
    with lzma.open(start, "rb") as f:
        old = np.frombuffer(f.read(), dtype="<i4").reshape(-1, 256).astype(np.float64)
    new = np.empty((old.shape[0], 510))
    for side in range(2):
        o, v = old[:, 128 * side:128 * side + 128], new[:, 255 * side:255 * side + 255]
        v[:, ::2] = o
        v[:, 1::2] = (o[:, :-1] + o[:, 1:]) / 2
    L = 172
    new = np.rint(new)
    new[4 * L:] = np.maximum(new[4 * L:], 0)
    with lzma.open(out, "wb", preset=1) as f:
        f.write(new.astype("<i4").tobytes())


def search(table, start, out, iters, lr0, eps0, eps1, fee, ulr, plr):
    T = np.load(table)
    n = int(T["rate"])
    L, K = T["U"].shape
    PAIRS = L * (L + 1) // 2
    half = K // 2
    so = Path(out).with_suffix(f".{L}.{K}.so")
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fopenmp", "-fPIC", "-shared", f"-DNODES={L}",
                    f"-DWIDTHS={K}", str(HERE / "search_three_cell_gram_prices.cpp"), "-o", str(so)], check=True)
    lib = ct.CDLL(str(so))
    ptr = lambda a: a.ctypes.data_as(ct.c_void_p)
    for f in (lib.build_base, lib.repair, lib.totals, lib.grad):
        f.restype = None
    U = T["U"] / 2.0 ** 24
    q = T["q"] / 2.0 ** 36
    s, tg, grid = T["s"], (T["tags"] / T["h"])[:, None], T["grid"]
    u = T["X"] / 2.0 ** 62
    au, sg = np.ascontiguousarray(np.abs(u)), np.ascontiguousarray(np.sign(u))
    F, ker = np.ascontiguousarray(T["F"] / 2.0 ** 24), np.ascontiguousarray(T["ker"] / 2.0 ** 24)
    S = np.ascontiguousarray(T["S"] / 2.0 ** 24)
    idx, wt = T["idx"], T["weight"] / 2.0 ** 28
    # Signwise caps as in the checker and AR1 (4) for the multipliers.
    r = n / 1e4
    scale = np.sqrt(np.pi) * r / np.sqrt(1 - r * r)
    ag, side = np.abs(grid).astype(float), np.sign(grid)
    cap = np.empty(K)
    for sd in range(2):
        js = range(half * sd, half * sd + half - 1)
        worst = max(scale * (ag[j] - ag[j + 1]) ** 2 / (ag[j] + ag[j + 1]) ** 2 for j in js)
        cap[half * sd:half * sd + half] = (round(worst * 10 ** 6) + 2) / 10 ** 6

    def project(w):
        w = np.maximum(w, 0)
        for k in range(K - 1):
            if side[k] == side[k + 1]:
                gap = np.maximum(0, ag[k] + ag[k + 1] - ag[k] * w[:, k] - ag[k + 1] * w[:, k + 1]) / (ag[k] + ag[k + 1])
                w[:, k] += gap
                w[:, k + 1] += gap
        return w

    fees = Path(str(start)[:-3] + "_fees.xz")
    if fees.exists():
        with lzma.open(fees, "rb") as f:
            mult = np.frombuffer(f.read(), dtype="<i4").reshape(L, K) / 2.0 ** 18
    else:
        mult = np.ones((L, K))
    mult = project(mult)
    debit = lambda w: (fee + cap[None, :] * w ** 2) * tg + 2.0 ** -23
    with lzma.open(start, "rb") as f:
        pr = np.frombuffer(f.read(), dtype="<i4").reshape((4 * L + 2 * PAIRS, K))
    scaled = lambda par: np.ascontiguousarray(np.rint(s[:, None, None] * par / 2.0 ** 20 * 2 ** 24) / 2 ** 24)
    P = scaled(pr[:4 * L].reshape(L, 4, K))
    bound = np.array([3, 2, 2, 2])[None, :, None] * s[:, None, None] * (1 - 1e-5)
    H = pr[4 * L:].reshape(PAIRS, 2, K) / 2.0 ** 14
    x, y = np.ascontiguousarray(H[:, 0]), np.ascontiguousarray(H[:, 1])
    t0 = time.time()
    base = np.empty((PAIRS, K, K), dtype=np.float32)
    lib.build_base(ptr(F), ptr(ker), ptr(base))
    x2, y2 = np.empty((PAIRS, K)), np.empty((PAIRS, K))
    ax, ay = np.empty((PAIRS, K), dtype=np.int32), np.empty((PAIRS, K), dtype=np.int32)
    tot, gx, gy, gP = np.empty((L, K)), np.empty((PAIRS, K)), np.empty((PAIRS, K)), np.empty((L, 4, K))
    units = 3 / 2.0 ** 14 * q.sum()            # two error units of the checker and one for rounding up
    ntri = idx.shape[1]
    flat = (np.arange(L)[:, None] * (K + 1) + idx[None, :, :].reshape(1, -1)).reshape(L, 4, ntri)
    state = {}

    def evaluate(x, y, eps=None):
        lib.repair(ptr(base), ptr(P), ptr(S), ptr(au), ptr(sg), ptr(x), ptr(y), ptr(x2), ptr(y2), ptr(ax), ptr(ay))
        lib.totals(ptr(x2), ptr(y2), ptr(q), ptr(tot))
        V = np.c_[U - tot - units - debit(mult), np.zeros(L)]
        vals = (V[:, idx] * wt[None]).sum(1)
        rows = vals.min(1)
        res = rows.min()
        if eps is not None:
            Wt = np.exp(-(vals - res) / eps)
            Wt /= Wt.sum()
            mu = np.bincount(flat.ravel(), weights=(Wt[:, None, :] * wt[None]).ravel(), minlength=L * (K + 1))
            state["mu"] = np.ascontiguousarray(mu.reshape(L, K + 1)[:, :K])
            lib.grad(ptr(state["mu"]), ptr(q), ptr(au), ptr(ax), ptr(ay), ptr(gx), ptr(gy), ptr(P), ptr(S), ptr(sg), ptr(gP))
        return res, rows

    res, rows = evaluate(x, y)
    print(f"start: reserve {res:+.6f} at row {rows.argmin()}, largest repair {max(np.max(x2 - x), np.max(y2 - y)):.5f}", flush=True)
    z = np.stack([x, y])
    best, zbest, Pbest, mbest = res, np.stack([x2, y2]), P.copy(), mult.copy()
    mom = {k: [0.0, 0.0] for k in "zmP"}

    def adam(key, g, it, step):
        m1, m2 = mom[key]
        m1, m2 = .9 * m1 + .1 * g, .999 * m2 + .001 * g * g
        mom[key] = [m1, m2]
        return step * (m1 / (1 - .9 ** it)) / (np.sqrt(m2 / (1 - .999 ** it)) + 1e-12)

    for it in range(1, iters + 1):
        fr = (it - 1) / max(iters - 1, 1)
        eps, lr = eps0 * (eps1 / eps0) ** fr, lr0 * .03 ** fr
        res, rows = evaluate(z[0], z[1], eps)
        if res > best:
            best = res
            zbest[0], zbest[1], Pbest[:], mbest[:] = x2, y2, P, mult
        z[0], z[1] = x2, y2
        z = np.maximum(0, z + adam("z", np.stack([gx, gy]), it, lr))
        if ulr > 0:
            mult = project(mult + adam("m", -state["mu"] * 2 * cap[None, :] * mult * tg, it, ulr * lr))
        if plr > 0:
            P[:] = np.clip(P + adam("P", gP, it, plr * lr), -bound, bound)
        if it % 10 == 0 or it == 1:
            print(f"step {it:5d} reserve {res:+.6f} best {best:+.6f} worst row {rows.argmin()} rows below zero {(rows < 0).sum()} [{time.time() - t0:.0f}s]", flush=True)
        if (Path(out).parent / "STOP").exists():
            break
    mi = np.ceil(project(mbest) * 2 ** 18 - 1e-9)
    mult = mi / 2 ** 18
    par = np.rint(Pbest / s[:, None, None] * 2.0 ** 20)
    P[:] = scaled(par)
    res, rows = evaluate(zbest[0], zbest[1])
    print(f"final reserve in the floating model {res:+.6f}, median over rows {np.median(rows):+.6f}", flush=True)
    Hi = np.minimum(np.ceil(np.stack([x2, y2], axis=1) * 2 ** 14 - 1e-9), 47 << 14).reshape(2 * PAIRS, K)
    with lzma.open(out, "wb", preset=6) as f:
        f.write(np.concatenate([par.reshape(4 * L, K), Hi]).astype("<i4").tobytes())
    with lzma.open(str(out)[:-3] + "_fees.xz", "wb") as f:
        f.write(mi.astype("<i4").tobytes())
    so.unlink()


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "tables":
        tables(int(a[1]), int(a[2]), int(a[3]), a[4])
    elif a[0] == "refine":
        refine(a[1], a[2])
    else:
        assert a[0] == "search"
        search(a[1], a[2], a[3], int(a[4]), *map(float, a[5:11]))
