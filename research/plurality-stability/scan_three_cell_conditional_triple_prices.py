"""Numerical comparison of scalar and full triple balance prices at .92."""

from itertools import permutations
from math import pi

import clarabel as cl
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse as sp
from scipy.special import ive


def angular(r, k, L):
    x, w = leggauss(L)
    y = (x + 1) * 1.5
    w = w * 3 * y * np.exp(-y * y)
    g = 1 - r * r
    a = 2 * r * np.outer(y, y) / g
    base = np.exp(a - r * r * np.add.outer(y * y, y * y) / g) * np.outer(w, w) / g
    K = ive(np.arange(81)[:, None, None], a) * base
    K[0] *= 1.006
    K[1:] *= 2
    z = np.arange(k + 1) / k - 1 / 3
    m = pi * np.arange(1, 81)
    F = (np.sin(m[:, None] * (z + 1 / 3)) - np.sin(m[:, None] / 3)) / m[:, None]
    V = np.vstack([z, F])
    D = (
        2
        * K[1:].sum(2).T
        @ ((np.sin(m / 3) / m)[:, None] * (np.cos(m / 3)[:, None] * z - F))
    )
    i, j = np.triu_indices(L)
    Q = (K[:, i, j].T @ (V[:, :, None] * V[:, None, :]).reshape(len(V), -1)).reshape(
        len(i), k + 1, k + 1
    )
    return y, w, z, D, Q


def compare(L, k, full):
    y, w, z, D, Q = angular(0.92, k, L)
    b = k // 3
    triples = np.array(
        [(i, j, k - i - j) for i in range(b) for j in range(i, (k - i) // 2 + 1)]
    )
    if full:
        states = triples
        incidence = sp.eye(len(triples))
    else:
        states = np.delete(np.arange(k + 1), b)[:, None]
        incidence = sp.csr_matrix(np.delete(np.eye(k + 1)[triples].sum(1), b, axis=1))
    count, labels = states.shape
    # Match the second triple to the first in every possible order.
    rotations = np.array(list(permutations(range(labels))))
    s, t, p = np.indices((count, count, len(rotations))).reshape(3, -1)
    left = states[s]
    right = np.take_along_axis(states[t], rotations[p], axis=1)
    back = np.take_along_axis(left, np.argsort(rotations[p], axis=1), axis=1)
    cross = Q[:, left, right].sum(2)
    n = (z[states] ** 2).sum(1)
    nodes = sp.eye(L, format="csr")
    basis = sp.eye(count, format="csr")
    i, j = np.triu_indices(L)
    scale = (w[i] * w[j]) ** 0.6
    pairs = len(i)

    def lift(X, c):
        return sp.hstack([sp.diags(c[:, u]) @ X for u in range(labels)])

    # Nonnegative endpoint charges and unrestricted conditional balance prices.
    upper = sp.hstack(
        [
            sp.kron(sp.diags(scale), basis[s]),
            sp.kron(sp.diags(scale), basis[t]),
            sp.kron(sp.diags(w[i] * w[j]) @ nodes[i], lift(basis[s], z[right]))
            + sp.kron(sp.diags(w[i] * w[j]) @ nodes[j], lift(basis[t], z[back])),
            sp.csr_matrix((pairs * len(s), 1)),
        ]
    )

    def totals(a):
        return sp.kron(
            sp.diags(1 / w) @ nodes[a].T @ sp.diags(scale * (1 + (i != j)) / 2), basis
        )

    # The self pair is also priced as a pair, with half weight.
    lower = sp.hstack(
        [
            totals(i),
            totals(j),
            sp.csr_matrix((L * count, L * count * labels)),
            np.outer(np.minimum(y, 1), n).ravel()[:, None],
        ]
    )
    lower = sp.kron(nodes, incidence) @ lower
    norm = sp.diags(1 / np.outer(scale, n[s] + n[t]).ravel())
    cols = upper.shape[1]
    A = sp.vstack(
        [lower, -norm @ upper, -sp.eye(2 * pairs * count, cols)], format="csc"
    )
    rhs = np.r_[
        (D[:, triples].sum(2) / w[:, None]).ravel(),
        -norm @ (2 * cross).ravel(),
        np.zeros(2 * pairs * count),
    ]
    opts = cl.DefaultSettings()
    opts.max_threads = 1
    opts.tol_gap_abs = 1e-7
    opts.tol_gap_rel = 1e-7
    opts.tol_feas = 1e-7
    opts.verbose = False
    sol = cl.DefaultSolver(
        sp.csc_matrix((cols, cols)),
        np.r_[np.zeros(cols - 1), -1.0],
        A,
        rhs,
        [cl.NonnegativeConeT(len(rhs))],
        opts,
    ).solve()
    if sol.status != cl.SolverStatus.Solved:
        raise RuntimeError(sol.status)
    print(
        L,
        k,
        "triple" if full else "scalar",
        "margin",
        -sol.obj_val,
        "residuals",
        sol.r_prim,
        sol.r_dual,
        flush=True,
    )


if __name__ == "__main__":
    for den in [9, 12]:
        for use_triple in [False, True]:
            compare(12, den, use_triple)
    for den in [12, 18]:
        compare(20, den, False)
