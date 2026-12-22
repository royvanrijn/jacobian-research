#!/usr/bin/env python3
"""Polarisation at 431 times 41, 61, or both. Python 3.12 and NumPy.

Lift the selected relative symbols on the two lower levels only. All arrays
represent residue classes modulo 2^BITS. Matrix products in signed int64
can wrap modulo 2^64, which leaves all the required bits unchanged.
"""
from collections import Counter

import numpy as np

from check_59471_symbols import Manin, apply, divide, echelon, primary, rank, restrict
from check_squarefree_431 import profile
from check_7223_symbols import Composite


BITS = 32
MOD = 1 << BITS
I64 = np.int64


def eye(n):
    return np.eye(n, dtype=I64)


def bits(array):
    """Integer masks for the columns, least significant bit at the top."""
    packed = np.packbits((array.T & 1).astype(np.uint8), axis=1, bitorder="little")
    return [int.from_bytes(row.tobytes(), "little") for row in packed]


def unpack(columns, n):
    packed = b"".join(int(x).to_bytes((n + 7) // 8, "little") for x in columns)
    rows = np.frombuffer(packed, dtype=np.uint8).reshape(len(columns), -1)
    return np.unpackbits(rows, axis=1, bitorder="little")[:, :n].T.astype(I64)


def pivot_rows(A):
    return np.array([v[1].bit_length() - 1 for v in echelon(bits(A.T))[0].values()])


def inverse(A):
    n = len(A)
    pivots = echelon(bits(A))[0]
    assert len(pivots) == n
    ans = unpack([divide(pivots, 1 << j)[1] for j in range(n)], n)
    prec = 1
    while prec < BITS:
        ans = (ans @ (2 * eye(n) - A @ ans)) % MOD
        prec *= 2
    assert np.array_equal(A @ ans % MOD, eye(n))
    return ans


def restriction(B, image):
    """A map in integral basis B. Verify containment on every row."""
    pivot = pivot_rows(B)
    result = inverse(B[pivot]) @ image[pivot] % MOD
    assert np.array_equal(B @ result % MOD, image % MOD)
    return result


def lift(T, act, size):
    """Lift the nilpotent primary subspace of T using an invariant graph."""
    n = len(T)
    basis = primary(T)
    assert len(basis) == size
    # Process each nilpotent string from its bottom. In this basis H is
    # strictly upper triangular, including when a string meets earlier ones.
    W = []
    pivots = {}
    for y in basis:
        chain = []
        while y:
            chain.append(y)
            assert len(chain) <= size
            y = apply(T, y)
        for x in reversed(chain):
            rem, _ = divide(pivots, x)
            if rem:
                W.append(x)
                pivots[rem.bit_length()] = rem, 0
    assert len(W) == size
    B = unpack(W, n)
    basis_pivots = echelon(W)[0]
    H = [divide(basis_pivots, apply(T, x))[1] for x in W]
    assert all(v < 1 << j for j, v in enumerate(H))
    solver = echelon(W + T)[0]
    assert len(solver) == n
    rows = pivot_rows(B)
    for i in range(1, BITS):
        Y = act(B)
        D = inverse(B[rows]) @ Y[rows] % MOD
        error = (Y - B @ D) % MOD
        assert bits(D) == H and not np.any(error % (1 << i))
        if not np.any(error):
            break
        # T X - X H = error / 2^i modulo the primary space, over F_2.
        X = []
        for h, rhs in zip(H, bits(error >> i), strict=True):
            X.append(divide(solver, rhs ^ apply(X, h))[1] >> size)
        B += (1 << i) * unpack(X, n)
    restriction(B, act(B))
    return B


class Signed:
    """Integral relative symbols, dual to the oriented edge basis."""

    def __init__(self, q):
        self.space = M = Composite(431, q) if q else Manin(431)
        self.paths = M.paths if q else [(1, s, 0, 1) for s in M.free]
        S = [M.idx(d, -c) for a, c, b, d in self.paths]
        # Find all remaining edge pairs and the triangle to which each belongs.
        if q:
            charts = [None] * len(M.sym)
            def crt(values):
                return sum(x * (M.N // p) * pow(M.N // p, -1, p)
                           for x, p in zip(values, M.ps, strict=True)) % M.N

            for key, i in M.base.items():
                c = crt([1 if x == p else x for x, p in zip(key, M.ps, strict=True)])
                d = crt([int(x != p) for x, p in zip(key, M.ps, strict=True)])
                charts[i] = c, d
        else:
            charts = [(s, 1) for s in range(M.N)] + [(1, 0)]
        assert all(M.idx(c, d) == i for i, (c, d) in enumerate(charts))
        self.S = [M.idx(d, -c) for c, d in charts]
        R = self.R = [M.idx(d, -c-d) for c, d in charts]
        assert [self.S[i] for i in M.free] == S
        assert all(self.S[self.S[i]] == R[R[R[i]]] == i for i in range(len(charts)))
        self.free = np.array(M.free)
        self.rev = np.array(S)
        known = set(M.free + S)
        self.recipes = []
        # The edges outside the basis form a tree. Peel it from the leaves.
        todo = {min(i, R[i], R[R[i]]) for i in range(len(charts))}
        while len(known) < len(charts):
            before = len(known)
            for i in list(todo):
                face = (i, R[i], R[R[i]])
                missing = [v for v in face if v not in known]
                if len(missing) == 1:
                    v = missing[0]
                    self.recipes.append((v, self.S[v], R[v], R[R[v]]))
                    known.update((v, self.S[v]))
                if len(missing) <= 1:
                    todo.remove(i)
            assert len(known) > before

    def values(self, B):
        A = np.empty((len(self.S), B.shape[1]), dtype=I64)
        A[self.free], A[self.rev] = B, -B
        for v, w, x, y in self.recipes:
            A[w] = A[x] + A[y]
            A[v] = -A[w]
        assert not np.any((A + A[self.S]) % MOD)
        assert not np.any((A + A[self.R] + A[self.R][self.R]) % MOD)
        return A % MOD

    def path(self, a, b):
        c, d, sign = 0, 1, -1
        while b:
            u, r = divmod(a, b)
            a, b = b, r
            d, c = c, d+u*c
            yield self.space.idx(sign*c, d)
            sign = -sign

    def hecke(self, p):
        def images(a, c):
            if self.space.N % p:
                yield from self.path(p*a, c)
            for j in range(p):
                yield from self.path(a+j*c, p*c)
        # Reverse a path by applying S to each edge.
        for a, c, b, d in self.paths:
            yield list(images(a, c)) + [self.S[x] for x in images(b, d)]

    def evaluate(self, paths, B):
        A = self.values(B)
        result, idx, stops = [], [], []
        for path in paths:
            if len(idx) > 40000:
                result.append(np.add.reduceat(A[idx], stops) % MOD)
                idx, stops = [], []
            stops.append(len(idx))
            idx.extend(path if path else (0, self.S[0]))
        result.append(np.add.reduceat(A[idx], stops) % MOD)
        return np.vstack(result)

    def cut(self, size, secondary):
        M = self.space
        three = list(self.hecke(3))
        T = bits(unpack(M.hecke(3), len(M.free)).T ^ eye(len(M.free)))
        B = lift(T, lambda b: self.evaluate(three, b) - b, size)
        if secondary != size:
            D = restriction(B, self.evaluate(self.hecke(5), B)) - eye(size)
            B = B @ lift(bits(D), lambda b: D @ b, secondary) % MOD
        assert len(pivot_rows(B)) == secondary
        def edges():
            for a, c, b, d in self.paths:
                yield list(self.path(a, c)) + [self.S[x] for x in self.path(b, d)]
        assert np.array_equal(self.evaluate(edges(), B), B)
        self.B = B
        print("lifted", M.N, B.shape, flush=True)

    def operator(self, q):
        return restriction(self.B, self.evaluate(self.hecke(q), self.B)).T

    def push(self, base, q):
        def paths(i):
            for a, c, b, d in self.paths:
                yield list(base.path(i*a, c)) + [base.S[x] for x in base.path(i*b, d)]
        return np.vstack([restriction(self.B, base.evaluate(paths(i), base.B)).T
                          for i in (1, q)])


def delta(U):
    return (U @ U - eye(len(U))) % MOD


def old_action(q, T):
    """U_q on the pair of degeneracy pushforwards, in that order."""
    I = eye(len(T))
    return np.block([[T, -I], [q*I, 0*I]])


def section(P):
    idx = pivot_rows(P.T)
    J = np.zeros_like(P.T)
    J[idx] = inverse(P[:, idx])
    assert np.array_equal(P @ J % MOD, eye(len(P)))
    return J


def smith(A, free, expected):
    """Smith exponents below BITS. The free rank is supplied by the proof."""
    A = A.copy() % MOD
    exps = Counter()
    for i in range(len(A)):
        a = A[i:, i:]
        if not np.any(a):
            break
        low = a & -a
        low[low == 0] = MOD
        r, c = divmod(int(low.argmin()), len(a))
        s = int(low[r, c])
        a[[0, r]] = a[[r, 0]]
        a[:, [0, c]] = a[:, [c, 0]]
        a[0] = (pow(int(a[0, 0]) // s, -1, MOD) * a[0]) % MOD
        a[1:] = (a[1:] - np.outer(a[1:, 0] // s, a[0])) % MOD
        assert a[0, 0] == s and not np.any(a[1:, 0]) and not np.any(a[0] % s)
        # Column clearing would now change only the pivot row.
        exps[s.bit_length()-1] += 1
    assert len(A) - sum(exps.values()) == free
    assert exps == expected, exps
    print("Smith", len(A), sorted(exps.items()), "free", free,
          "length", sum(i*n for i, n in exps.items()))


def module_check(space, q, U):
    """On homology compute the joint kernels and tops for both lattices."""
    ops = [bits(space.operator(p) - int(p in (2, 3, 5, 23))*eye(len(U)))
           for p in (2, 3, 5, 7, 13, 17, 23)]
    ops.append(bits(U - eye(len(U))))
    profile(ops, len(U), expected_type=3)
    pivots, dual = echelon(bits(delta(U)))
    assert len(pivots) == 16
    Q = [1 << i for i in range(len(U)) if i+1 not in pivots]

    def project(x):
        return divide(pivots, x)[0]

    def check(label, matrices, expected):
        n = len(matrices[0])
        stacked = [sum(A[j] << (n*i) for i, A in enumerate(matrices)) for j in range(n)]
        socle = echelon(stacked)[1]
        top = n - rank([x for A in matrices for x in A])
        assert (len(socle), top) == expected
        print(q, label, n, "socle", len(socle), "top", top)
        return socle

    full = check("full", ops, (4, 4))
    check("dual", [restrict(A, dual) for A in ops], (4, 12))
    check("optimal", [restrict([project(x) for x in A], Q) for A in ops], (12, 4))
    assert not any(project(x) for x in full)
    assert rank([project(x) for x in dual]) == len(U) - 32


def single(base, q, other, dims, exps):
    space = Signed(q)
    space.cut(*dims)
    U = space.operator(q)
    P = space.push(base, q)
    T = base.operator(q)
    R = old_action(q, T)
    assert not np.any(T % 2) and not np.any((P @ U - R @ P) % MOD)
    j = delta(U) @ section(P) % MOD
    assert np.array_equal(j @ P % MOD, delta(U))
    assert rank(bits(j)) == 16
    assert np.array_equal(P @ j % MOD, delta(R))
    smith(P @ j, 0, exps)
    module_check(space, q, U)
    return P, j, space.operator(other)


def joint(maps):
    """Factor through the two old spaces, with common base V_431^4."""
    swap = np.arange(32).reshape(2, 2, 8).transpose(1, 0, 2).flatten()

    def column(q, r):
        # Column on the two copies of level 431*q (old at r).
        Pq, _, Tr = maps[q]
        _, jr, _ = maps[r]
        join = np.kron(eye(2), jr) @ np.kron(eye(2), Pq)[swap]
        return delta(old_action(r, Tr)), join

    D, B = column(41, 61)
    E, C = column(61, 41)
    matrix = np.block([[D, C], [B, E]])
    assert matrix.shape == (432, 432)
    smith(matrix, 32, {0: 208, 1: 60, 2: 32, 3: 56, 4: 2, 5: 4, 6: 18,
                       7: 4, 8: 4, 9: 4, 10: 4, 13: 2, 16: 2})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    base = Signed(0)
    base.cut(8, 8)
    maps = {
        41: single(base, 41, 61, (136, 104), {1: 8, 2: 4, 5: 2, 8: 2}),
        61: single(base, 61, 41, (144, 112), {1: 8, 2: 2, 4: 2, 7: 2, 10: 2}),
    }
    joint(maps)
