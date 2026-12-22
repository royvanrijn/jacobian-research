"""Local rank for the 431 system with 41 and 61 flags.

Run sage -python check_integral_jl.py with GCC and Sage's M4RI.
This computes at definite discriminant 431. The change to discriminant
41*61 on the indefinite side is proved in HECKE_INTEGRAL_JL.md.
"""

import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from functools import lru_cache, reduce
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from check_raised_brandt import hom, ideals
from sage.all import GF, QQ, identity_matrix, matrix, pari
from sage.env import SAGE_LOCAL


def shells(ells):
    reps = []
    for R in ideals():
        if R[0] not in (41, 61) and all(
            not pari(hom(R, J)[0]).qfminim(2, 1)[0] for J in reps
        ):
            reps.append(R)
            if len(reps) == 37:
                break
    assert len(reps) == 37
    shell = {e: [[] for i in reps] for e in ells}
    for i, I in enumerate(reps):
        for j in range(i, len(reps)):
            H, B = hom(reps[j], I)
            R = pari(H).qfminim(2 * max(ells))
            assert R[0] == 2 * R[2].ncols()
            for v in R[2]:
                x = np.array(list(map(int, v)), dtype=np.int64)
                e = int(x @ np.array(H, dtype=np.int64) @ x) // 2
                if e in shell:
                    l = tuple(map(int, x @ np.array(B, dtype=np.int64)))
                    s, u, w, t = l
                    assert (
                        s * s + u * u + 431 * (w * w + t * t)
                        == 4 * e * I[0] * reps[j][0]
                    )
                    shell[e][i].append((j, l))
                    if i != j:
                        shell[e][j].append((i, (s, -u, -w, -t)))
    assert sum(QQ(1) / len(z) for z in shell[1]) == QQ(430) / 12
    return shell


@lru_cache(None)
def lines(q, l):
    # Split the quaternion algebra at q. The missing image denotes a kernel.
    s, u, w, t = l
    S, T = next(
        (x, y) for x in range(q) for y in range(q) if (x * x + y * y + 431) % q == 0
    )
    a, b, c, d = (
        s + w * S - t * T,
        -u + w * T + t * S,
        u + w * T + t * S,
        s - w * S + t * T,
    )

    def val(x, y):
        m, n = (a * x + b * y) % q, (c * x + d * y) % q
        if n:
            return (m * pow(n, -1, q)) % q
        return q if m else -1

    return np.array([val(i, 1) for i in range(q)] + [val(1, 0)])


def classes(shell):
    width = 42 * 62
    count = width * 37
    pair = np.arange(count).reshape(37, 42, 62)
    rep = pair.copy()
    for i, aut in enumerate(shell[1]):
        for j, l in aut:
            assert i == j
            rep[i] = np.minimum(rep[i], pair[j][np.ix_(lines(41, l), lines(61, l))])
    piv, orbit = np.unique(rep, return_inverse=True)
    orbit = orbit.reshape(pair.shape)
    m = len(piv)
    assert m == 93312
    print("Brandt set", m, flush=True)

    def good(e):
        X = np.empty((m, e + 1), dtype=np.int32)
        for i, images in enumerate(shell[e]):
            cols = defaultdict(list)
            for j, l in images:
                cols[j].append(orbit[j][np.ix_(lines(41, l), lines(61, l))])
            matrix = []
            for j, cs in cols.items():
                tmp = np.sort(cs, axis=0)
                k = len(shell[1][j])
                assert len(cs) % k == 0 and (tmp[::k] == tmp[k - 1 :: k]).all()
                matrix.extend(tmp[::k])
            assert len(matrix) == e + 1
            X[orbit[i].ravel()] = np.sort(
                np.stack(matrix, axis=2).reshape(width, e + 1), axis=1
            )
            assert (X[orbit[i]] == np.sort(np.stack(matrix, axis=2), axis=2)).all()
        return X

    def bad(e):
        # Walk through the e-isogeny then take all lines but its reverse.
        b = 61 if e == 41 else 41
        col = orbit if e == 41 else orbit.transpose(0, 2, 1)
        X = np.full((m, e), -1, dtype=np.int32)
        for i, images in enumerate(shell[e]):
            for j, l in images:
                ls = lines(e, l)
                (x,) = np.nonzero(ls < 0)[0]
                (z,) = set(ls) - {-1}
                M = np.sort(np.delete(col[j], z, axis=0)[:, lines(b, l)].T, axis=1)
                ids = col[i, x]
                X[ids] = M
        assert np.min(X) >= 0
        for i, images in enumerate(shell[e]):
            for j, l in images:
                ls = lines(e, l)
                (x,) = np.nonzero(ls < 0)[0]
                (z,) = set(ls) - {-1}
                assert (
                    X[col[i, x]]
                    == np.sort(np.delete(col[j], z, axis=0)[:, lines(b, l)].T, axis=1)
                ).all()
        return X

    return {e: bad(e) if e in (41, 61) else good(e) for e in shell if e > 1}


F = GF(2)


def restrict(file, flags):
    m = 93312
    with open(file, "rb") as f:
        d = int.from_bytes(f.read(4), "little")
        assert d == 552
        raw = np.fromfile(f, dtype=np.uint8).reshape((m, 8 * ((d + 63) // 64)))
    piv = {}
    for i, r in enumerate(raw):
        a = int.from_bytes(r, "little")
        while a:
            j = a.bit_length() - 1
            if j in piv:
                a ^= piv[j][0]
            else:
                piv[j] = a, i
                break
        if len(piv) == d:
            break
    idx = [piv[j][1] for j in range(d)]

    def mat(arr):
        return matrix(
            F, np.unpackbits(arr, axis=1, bitorder="little")[:, :d].astype(np.int32)
        )

    P = mat(raw[idx]).inverse()

    def csr(flag):
        return sp.csr_matrix(
            (
                np.ones(flag.size, dtype=np.int32),
                flag.ravel(),
                np.arange(0, flag.size + 1, flag.shape[1]),
            ),
            shape=(m, m),
        )

    T = csr(flags[3])
    out = {}
    for k in flags:
        arr = flags[k]
        B = csr(arr)
        assert not (T @ B != B @ T).nnz
        out[int(k)] = P * mat(np.bitwise_xor.reduce(raw[arr[idx]], axis=1))
    return out


def bit(q):
    return int(q in (2, 41, 61) or all((x**3 - x - 8) % q for x in range(q)))


def isolate(ops):
    for q in list(ops):
        N = ops[q] + bit(q) * identity_matrix(F, ops[q].nrows())
        k = (
            (N ** (1 << (N.nrows() - 1).bit_length()))
            .right_kernel()
            .basis_matrix()
            .transpose()
        )
        assert k.ncols() == (552 if q == 3 else 488)
        if k.ncols() != k.nrows():
            rows = list(k.pivot_rows())
            W = k[rows].inverse()
            smaller = {j: W * A[rows] * k for j, A in ops.items()}
            assert all(ops[j] * k == k * B for j, B in smaller.items())
            ops = smaller
    assert all(X * Y == Y * X for X in ops.values() for Y in ops.values())
    return {i: X + bit(i) * identity_matrix(F, 488) for i, X in ops.items()}


def span(ops):
    # Evaluate monomials on lifts of a basis of the top. A lower bound
    # already suffices since the characteristic-zero dimension is an upper bound.
    n = ops[3].ncols()
    piv = reduce(lambda A, B: A.augment(B), ops.values()).transpose().pivots()
    ids = [i for i in range(n) if i not in piv]
    socle = n - reduce(lambda A, B: A.stack(B), ops.values()).rank()
    print("dimension, top, socle", n, len(ids), socle, flush=True)
    V = identity_matrix(F, n).matrix_from_columns(ids)
    base = {}

    def add(X):
        y = sum(int(X[i, j]) << (i + n * j) for j in range(len(ids)) for i in range(n))
        while y:
            l = y.bit_length()
            if l in base:
                y ^= base[l]
            else:
                base[l] = y
                return True
        return False

    assert add(V)
    todo = [V]
    for S in ops.values():
        for X in todo:
            Y = S * X
            if add(Y):
                todo.append(Y)
        if len(todo) == n:
            break
    print("independent Hecke operators", len(todo), flush=True)
    assert len(todo) == n
    # Each column of each evaluation matrix represents one basis monomial.
    # Solve for multiplication on the regular module, then check every column.
    ev = [matrix(F, [X.column(j) for X in todo]).transpose() for j in range(len(ids))]
    W = reduce(lambda A, B: A.stack(B), ev)
    rows = list(W.pivot_rows())
    inverse = W[rows].inverse()
    regular = {}
    for q, S in ops.items():
        Y = reduce(lambda A, B: A.stack(B), [S * B for B in ev])
        regular[q] = inverse * Y[rows]
        assert W * regular[q] == Y
    t = n - reduce(lambda A, B: A.stack(B), regular.values()).rank()
    print("order type", t, flush=True)
    # Dimension of each radical layer, including the unit layer.
    V = identity_matrix(F, n)
    hilbert = []
    while V.ncols():
        U = reduce(lambda A, B: A.augment(B), [S * V for S in regular.values()])
        B = U.matrix_from_columns(U.pivots())
        assert B.ncols() < V.ncols()
        hilbert.append(V.ncols() - B.ncols())
        V = B
    print("Hilbert function", hilbert, flush=True)
    if n == 288:
        assert hilbert == [1, 11, 46, 90, 81, 28, 16, 15]
        assert (regular[41] * regular[61]).rank() == 72
    else:
        assert hilbert == [1, 11, 48, 106, 126, 82, 45, 38, 22, 7, 2]
    return len(ids), socle, t


def main():
    if not __debug__ or sys.byteorder != "little":
        raise RuntimeError("Enable assertions on a little-endian host")
    for q in [41, 61]:
        assert sum((x**3 - x - 8) % q == 0 for x in range(q)) == 3
    flags = classes(shells([1, 3, 5, 7, 2, 41, 61, 13, 17, 23, 11, 19, 29, 31, 37, 43]))
    prefix = Path(SAGE_LOCAL)
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "kernel"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-O3",
                "-std=c++17",
                "-I" + str(prefix / "include"),
                "-L" + str(prefix / "lib"),
                "-Wl,-rpath," + str(prefix / "lib"),
                Path(__file__).with_name("integral_jl.cpp"),
                "-lm4ri",
                "-o",
                exe,
            ],
            check=True,
        )
        output = Path(d) / "primary"
        with output.open("wb") as f:
            log = subprocess.run(
                [exe],
                input=flags[3].tobytes(),
                stdout=f,
                stderr=subprocess.PIPE,
                check=True,
            ).stderr.decode()
        print(log.strip())
        assert list(map(int, log.splitlines()[1].split())) == [
            192,
            340,
            420,
            480,
            512,
            536,
            552,
            552,
        ]
        ops = isolate(restrict(output, flags))
    assert span(ops) == (2, 2, 3)
    a, b = ops[41] ** 2, ops[61] ** 2
    assert (a.rank(), b.rank(), a.augment(b).rank(), a.stack(b).rank()) == (
        112,
        104,
        200,
        200,
    )
    print("old ranks", a.rank(), b.rank(), a.augment(b).rank())
    # Quotient by both delta images, using the dual of the quotient.
    dual = {q: X.transpose() for q, X in ops.items()}
    w = a.augment(b).transpose().right_kernel().basis_matrix().transpose()
    rows = list(w.pivot_rows())
    red = {j: w[rows].inverse() * X[rows] * w for j, X in dual.items()}
    assert w.ncols() == 288 and all(dual[j] * w == w * Y for j, Y in red.items())
    assert span(red) == (18, 2, 27)


if __name__ == "__main__":
    main()
