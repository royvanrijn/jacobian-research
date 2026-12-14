"""Numerical row 16 with a shared width measure. No directed optimization claim."""

import argparse
import time
from math import pi

import clarabel as cl
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse as sp
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln

from check_three_cell_disk_row import run as baseline


def grid(L):
    ys = []
    ws = []
    for a, b, n in [(0, 1, L // 4), (1, 6.6, L - L // 4)]:
        x, w = leggauss(n)
        y = (x + 1) * (b - a) / 2 + a
        ys.extend(y)
        ws.extend(w * y * (b - a) * np.exp(-y * y))
    return np.array(ys), np.array(ws)


def profiles(k):
    return (
        np.array(
            [
                [i, j, k - i - j]
                for i in range(k // 3 + 1)
                for j in range(i, (k - i) // 2 + 1)
                if i * 3 != k
            ],
            float,
        )
        / k
    )


def setup(L, N, M, mode, k):
    y, w = grid(L)
    t = y * y
    ms = [m for m in range(1, M + 1) if mode > 0 or m % 3]
    H = len(ms)
    ns = []
    tests = []
    ref = []
    for m in ms:
        j = np.arange((N - m) // 2 + 1)
        ns.extend(m + 2 * j)
        norm = np.exp((gammaln(j + 1) - gammaln(m + j + 1)) / 2)
        q = (norm[:, None] * eval_genlaguerre(j[:, None], m, t)) * (y**m)
        tests.append(q)
        mean = norm * np.exp(
            gammaln(1 + m / 2) + gammaln(m / 2 + j) - gammaln(m / 2) - gammaln(j + 1)
        )
        ref.extend(mean * np.sqrt(6) * np.sin(pi * m / 3) / (pi * m))
    # Variables are quadrature masses of B and label means of sine shifts.
    R = L * (H + 1)
    charge = sp.eye(R, format="csr")[:L]
    mat = sp.block_diag([q * np.sqrt(w) for q in tests], format="csr")
    mat = sp.hstack([sp.csr_matrix((len(ns), L)), mat])
    # B integrated variable = sqrt(w)*B, variations sqrt(w)*f.
    if mode <= 0:
        box = sp.eye(R, format="csr")[L:]
        price = sp.vstack([m * pi / np.sqrt(6) * charge for m in ms])
        local = sp.vstack([box - price, -box - price, charge])
        cap = np.r_[np.zeros(2 * L * H), np.sqrt(w) * 2 / 3]
        eq = None
    else:
        p = profiles(k)
        B = np.sum((p - 1 / 3) ** 2, axis=1)
        X = np.array(
            [
                np.sqrt(2 / 3)
                / (pi * m)
                * (np.sin(pi * m * p).sum(1) - 3 * np.sin(pi * m / 3))
                for m in ms
            ]
        )
        count = len(B)
        feat = sp.kron(np.vstack([B, X]), sp.eye(L))
        eq = sp.hstack([sp.eye(R), -feat])
        local = sp.vstack([sp.kron(np.ones((1, count)), sp.eye(L)), -sp.eye(count * L)])
        local = sp.hstack([sp.csr_matrix((local.shape[0], R)), local])
        cap = np.r_[np.sqrt(w), np.zeros(count * L)]
        mat = sp.hstack([mat, sp.csr_matrix((len(ns), count * L))])
    return np.array(ns), np.array(ref), mat.tocsr(), local, cap, eq, y, w


def run(base, L, N, M, mode, k):
    vs, A0, rhs, W, prices, w, T, obj = base
    ns, ref, mat, local, cap, eq, y, wt = setup(L, N, M, mode, k)
    # For the inner comparison set every unpriced scalar error to zero.
    reserve = np.zeros(N + 1)
    if mode < 0:
        ref2 = np.bincount(ns, weights=ref**2, minlength=N + 1)
        reserve[M + 1 :] = np.maximum(T[M:N] - ref2[M + 1 :], 0)
    if mode == 2:
        # Exact local CR2 integrand, with the same width atoms.
        p = profiles(k)
        cash = np.zeros((1, mat.shape[1]))
        cash[0, -L * len(p) :] = (
            np.sqrt(wt)
            * y
            * (np.sqrt(pi) / pi**2)
            * (2.25 - (np.sin(pi * p) ** 2).sum(1))[:, None]
        ).ravel()
    st = time.time()
    R = mat.shape[1]
    vs = list(vs)
    assert N == 320 and 2 <= M <= N and mode in (-1, 0, 1, 2)
    # active inequalities
    orig = A0[:, :320]
    B = A0[:, 480]
    cost = A0[:, 320:480]
    for it in range(40):
        v = np.array(vs)
        cols = cost @ (v * v).T + np.outer(B, (v @ w) ** 2)
        for index, h in prices.items():
            cols[index] += np.sum((v @ h) * v, axis=1)
        cols[-1, :] = 1
        master = np.c_[orig, A0[:, -1], cols]
        base_size = master.shape[1]
        mb = len(master)
        # omit nonbinding pair tests dynamically
        take = np.ones(mb, bool)
        drop = (cost.max(1) > 0) & (cost.min(1) < -15)
        if it == 0:
            active = np.zeros(mb, bool)
        take[drop & ~active] = False
        # constraints
        blocks = []
        bb = []
        cones = []

        def block(c, b, cone=cl.NonnegativeConeT, blocks=blocks, bb=bb, cones=cones):
            blocks.append(c)
            bb.extend(b)
            cones.append(cone(len(b)))

        def blank(h, n):
            return sp.csr_matrix((h, n))

        def ext(c):
            return sp.hstack([c, blank(c.shape[0], R)])

        def loc(c, base_size=base_size):
            return sp.hstack([blank(c.shape[0], base_size), c])

        e = np.zeros((2, base_size))
        e[0, 320] = 1
        e[1, 0] = 1
        # E exact and D >= .269 sqrt(t) B
        link = sp.hstack(
            [e, np.array([-np.minimum(y, 1), 0.269 * y]) * np.sqrt(wt), blank(2, R - L)]
        ).tocsr()
        block(link[:1], [0.0], cl.ZeroConeT)
        if eq is not None:
            block(loc(eq), np.zeros(eq.shape[0]), cl.ZeroConeT)
        block(ext(master[take]), np.r_[rhs, 0][take])
        block(ext(-sp.eye(base_size)), np.zeros(base_size))
        block(link[1:], [T[0]])
        block(loc(local), cap)
        if mode == 2:
            block(np.hstack([e[1:], cash]), [T[0]])
        ids = np.nonzero(np.bincount(ns))[0]
        # Cauchy epigraph for the entire signed coefficient array at each degree.
        # The SOC slack is (Y-reserve+s, 2 sqrt(s)*a, Y-reserve-s).
        for n in ids:
            use = np.flatnonzero(ns == n)
            z = np.zeros(base_size)
            z[n - 1] = 1
            if n % 2 == 0:
                z[321:] = -(v[:, n // 2 - 1] ** 2)
            s = max(0.0001, T[n - 1])
            block(
                sp.vstack(
                    [
                        ext(-z[None, :]),
                        loc(-2 * np.sqrt(s) * mat[use]),
                        ext(-z[None, :]),
                    ]
                ),
                np.r_[s - reserve[n], 2 * np.sqrt(s) * ref[use], -s - reserve[n]],
                cl.SecondOrderConeT,
            )
        q = np.r_[-obj, np.zeros(base_size + R - 320)]
        a = sp.vstack(blocks, format="csc")
        opts = cl.DefaultSettings()
        opts.verbose = False
        opts.max_threads = 1
        opts.tol_gap_abs = opts.tol_gap_rel = opts.tol_feas = 1.0e-9
        solver = cl.DefaultSolver(
            sp.csc_matrix((len(q), len(q))), q, a, np.array(bb), cones, opts
        )
        sol = solver.solve()
        assert "Solved" in str(sol.status), (sol.status, sol.r_prim, sol.r_dual)
        x = np.array(sol.x)
        dual = np.zeros(mb)
        offset = 1 + (0 if eq is None else eq.shape[0])
        dual[take] = sol.z[offset : offset + sum(take)]
        priced = np.diag(cost.T @ dual) + (dual @ B) * np.outer(w, w)
        for index, h in prices.items():
            priced += dual[index] * h
        # Even-degree cones also charge the corresponding radial squares.
        offset = len(bb) - sum(2 + np.sum(ns == n) for n in ids)
        for n in ids:
            end = offset + 1 + np.sum(ns == n)
            if n % 2 == 0:
                priced[n // 2 - 1, n // 2 - 1] += sol.z[offset] + sol.z[end]
            offset = end + 1
        lam, V = eigh(priced, W, subset_by_index=[0, 3])
        violation = -lam - dual[-1]
        bad = ~take & (master @ x[:base_size] - np.r_[rhs, 0] > 1.0e-8)
        gain = -sol.obj_val - obj @ T
        print(
            L,
            N,
            M,
            mode,
            k,
            it,
            round(gain, 10),
            f"E {x[320]:.6g} D {T[0] - x[0]:.6g}",
            "viol",
            violation.round(7),
            sum(bad),
            "time %.2f" % (time.time() - st),
            flush=True,
        )
        if not any(bad) and violation[0] < 2.0e-6:
            print("U", x[:16].round(6), flush=True)
            return
        active |= bad
        vs.extend(V.T[violation > 2.0e-6])
    raise RuntimeError("Pricing failed to converge")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--modes",
        type=int,
        nargs="+",
        default=[0, -1, 1, 2],
        choices=[-1, 0, 1, 2],
        help="0 drops higher harmonics, -1 extends them by tripod means, 1 uses width triples, 2 also charges the exact CR2 integrand",
    )
    parser.add_argument("--nodes", type=int, default=120)
    parser.add_argument("--harmonics", type=int, default=16)
    parser.add_argument("--denominator", type=int, default=21)
    args = parser.parse_args()
    base = baseline(final_only=True)
    for mode in args.modes:
        run(base, args.nodes, 320, args.harmonics, mode, args.denominator)
