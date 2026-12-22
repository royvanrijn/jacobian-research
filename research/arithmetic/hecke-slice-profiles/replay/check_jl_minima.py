"""Minimal directed JL maps at two on the 431 packet, from two Brandt sets.

Run with Python 3 and NumPy, Sage on PATH. Optional argument: an empty
directory in which to retain the finite matrices. The files named by
a directed pair give the map, target operators and Smith exponents.
"""

import subprocess as sp
from pathlib import Path
import tempfile
import os, sys, ctypes
import numpy as np
from collections import Counter

u = np.uint32


def mul(a, b):
    a = np.ascontiguousarray(a, dtype=u)
    b = np.ascontiguousarray(b, dtype=u)
    assert a.shape[1] == b.shape[0]
    c = np.zeros((len(a), b.shape[1]), dtype=u)
    lib.mul(
        len(a),
        len(b),
        len(c[0]),
        ctypes.c_void_p(a.ctypes.data),
        ctypes.c_void_p(b.ctypes.data),
        ctypes.c_void_p(c.ctypes.data),
    )
    return c


def bits(X):
    return [
        int.from_bytes(b, "little")
        for b in np.packbits((X & 1).astype(np.uint8), axis=1, bitorder="little")
    ]


def piv(X):
    rows = {}
    ids = []
    for i, b in enumerate(bits(X)):
        while b:
            j = b.bit_length() - 1
            if j not in rows:
                ids.append(i)
                rows[j] = b
                break
            b ^= rows[j]
        if len(rows) == X.shape[1]:
            break
    return ids


def eye(n):
    return np.eye(n, dtype=u)


def inv(A):
    n = len(A)
    rows = {}
    for i, b in enumerate(bits(A)):
        r = 1 << i
        while b:
            j = b.bit_length() - 1
            if j not in rows:
                rows[j] = b, r
                break
            v, w = rows[j]
            b ^= v
            r ^= w
    assert len(rows) == n
    out = []
    for i in range(n):
        b, w = rows[i]
        b ^= 1 << i
        while b:
            v, y = rows[b.bit_length() - 1]
            b ^= v
            w ^= y
        out.append(w)
    M = 2 * eye(n)
    B = np.array([[(b >> j) & 1 for j in range(n)] for b in out], dtype=u)
    for _ in range(5):
        B = mul(B, M - mul(A, B))
    assert (mul(A, B) == eye(n)).all()
    return B


def zero(A):
    return not np.any(A & ((1 << 30) - 1))


def sub(A):
    ids = piv(A.T)
    return A[:, ids]


def restrict(B, fs):
    J = piv(B)
    I = inv(B[J])
    out = {}
    for l, T in fs.items():
        R = mul(mul(I, T[J]), B)
        assert zero(mul(T, B) - mul(B, R))
        out[l] = R
    return out


ps = [3, 5, 2, 7, 41, 61, 13, 17, 23, 11, 19, 29, 31, 37, 43]


def load(k):
    return {int(l): x for l, x in np.load(k + ".npz").items()}


def save(k, X):
    np.savez(k + ".npz", **{str(l): x for l, x in X.items()})


def prime(l):
    return l in (2, 41, 61) or all((x**3 - x - 8) % l for x in range(l))


def primary():
    old = np.load("flags.npz")
    for b, n in [("m", 93312), ("h", 86000)]:
        L = np.fromfile(b + "lift30", u).reshape(n, -1)
        J = piv(L)
        assert len(J) == L.shape[1]
        I = inv(L[J])
        out = {}
        for l in ps:
            flags = (
                old[str(l)]
                if b == "m"
                else np.fromfile("h" + str(l), np.int32).reshape(n, -1)
            )
            assert flags.shape == (
                n,
                (1 if b == "h" else l) if l in (41, 61) else l + 1,
            )
            R = mul(I, L[flags[J]].sum(axis=1, dtype=u))
            assert all(zero(mul(H, R) - mul(R, H)) for H in list(out.values())[:3]), l
            # Test the restriction on every row.
            for i in range(0, n, 768):
                X = L[flags[i : i + 768]].sum(axis=1, dtype=u)
                assert zero(X - mul(L[i : i + 768], R))
            out[l] = R
        if b == "m":
            N = out[5] - eye(552)
            for _ in range(15):
                N = mul(N, N)
            B = sub(N)
            assert B.shape[1] == 64
            cols = piv(B)
            E = eye(552)
            X = sub(E - mul(B, mul(inv(mul(N[cols], B)), N[cols])))
            out = restrict(X, out)
            save("full", out)
            U = sub(np.hstack([mul(out[i], out[i]) - eye(488) for i in (41, 61)]))
            assert U.shape[1] == 200
            restrict(U, out)
            rows = piv(U)
            alt = sorted(set(range(488)) - set(rows))
            R = eye(488)[alt]
            R[:, rows] -= mul(U[alt], inv(U[rows]))
            O = {l: mul(R, T[:, alt]) for l, T in out.items()}
            assert all(zero(mul(T, R) - mul(R, out[l])) for l, T in O.items())
            save("O", O)
            save("D", {l: x.T for l, x in O.items()})
        else:
            save("H", out)
    for name in ("O", "H", "D"):
        ops = load(name)
        S = [T - prime(l) * eye(288) for l, T in ops.items()]
        if name == "O":
            traces = [int(T.trace()) % (2**30) for T in ops.values()]
        assert traces == [int(T.trace()) % (2**30) for T in ops.values()]


n = 288
I = eye(n)


def top(fs):
    return sorted(set(range(n)) - set(piv(np.hstack(fs))))


def smith(A, inverse=False, limit=30):
    # recursively invert in unit blocks
    k = len(A)
    if not k:
        return ([], A)
    a = piv(A.T)
    if not a:
        if not limit:
            return [32] * k, None
        s, X = smith(A >> 1, inverse, limit - 1)
        return [min(y + 1, 32) for y in s], X
    b = piv(A[:, a])
    r = len(a)
    A1 = inv(A[b][:, a])
    if k == r:
        return [0] * k, A1 if inverse else None
    c = sorted(set(range(k)) - set(a))
    d = sorted(set(range(k)) - set(b))
    U = mul(A[d][:, a], A1)
    V = A[b][:, c]
    s, Y = smith((A[d][:, c] - mul(U, V)) >> 1, inverse, limit - 1)
    s = [0] * r + [min(x + 1, 32) for x in s]
    if not inverse or Y is None:
        return s, None
    X = np.empty_like(A)
    X[c] = mul(Y, I[d, :k] - mul(U, I[b, :k]))
    X[a] = mul(A1, (I[b, :k] << s[-1]) - mul(V, X[c]))
    return s, X


class Act:
    def __init__(self, l):
        self.name = l
        self.S = {q: T - prime(q) * I for q, T in load(l).items()}
        self.ids = top(list(self.S.values()))
        self.V = I[:, self.ids]

    def monoms(self):
        # m_j = S_q m_parent
        B = self.V.copy()
        seq = []
        for q, A in self.S.items():
            start = 0
            while start < B.shape[1]:
                end = B.shape[1]
                sub = mul(A, B[:, start:])
                col = np.hstack((B, sub))
                W = (
                    col.reshape(n, -1, len(self.ids))
                    .transpose(1, 2, 0)
                    .reshape(-1, n * len(self.ids))
                )
                z = piv(W)[end // len(self.ids) :]
                if z:
                    sel = [i + (start - end) // len(self.ids) for i in z]
                    seq.append((q, sel))
                    B = (
                        W[piv(W)]
                        .reshape(-1, len(self.ids), n)
                        .transpose(2, 0, 1)
                        .reshape(n, -1)
                    )
                start = end

            if B.shape[1] == 2 * n:
                break
        assert B.shape[1] == 2 * n
        return seq

    def ev(self, V):
        # all monomials, in columns
        cols = V.shape[1]
        B = np.empty((n, n, cols), dtype=u)
        B[:, 0, :] = V
        d = 1
        for q, sel in seq:
            B[:, d : d + len(sel), :] = mul(
                self.S[q], B[:, sel, :].reshape(n, -1)
            ).reshape(n, -1, cols)
            d += len(sel)
        return B.transpose(2, 0, 1)

    def init(self):
        self.ev0 = self.ev(self.V)
        self.cols = np.array(piv(np.hstack(self.ev0).T))
        self.tr = inv(np.hstack(self.ev0)[:, self.cols])

    def from_gen(self, V):
        return mul(np.hstack(self.ev(V))[:, self.cols], self.tr)

    def op(self, v):
        return self.from_gen(
            np.column_stack([mul(E, v[:, None])[:, 0] for E in self.ev0])
        )


def gen(k, t):
    rng = np.random.default_rng(42)
    if not t:
        return k.V[:, :1]
    for _ in range(t):
        v = rng.integers(0, 65536, size=(n, 1), dtype=u)
    return v


def kernel(A):
    # A basis of the inverse image of zero modulo two.
    a = piv(A.T)
    c = sorted(set(range(n)) - set(a))
    J = I.copy()
    if not a:
        return J, 0
    if len(a) == n:
        return 2 * I, n
    t = A[:, a]
    b = piv(t)
    J[:, a] *= 2
    J[np.ix_(a, c)] = (-mul(inv(t[b]), A[b][:, c])) & 1
    return J, len(a)


def colon(M, N):
    # Fix v, then solve for all possible images w of v. Evaluate on
    # generators of M after clearing the inverse of B_M by 2^k.
    v = gen(M, seeds[M.name])
    B = M.ev(v)[0]
    s, P = smith(B, True)
    k = s[-1]
    assert k <= 13
    assert zero(mul(P, B) - (I << k))
    Z = np.vstack([N.op(x) for x in mul(P, M.V).T])
    K = I.copy()
    for t in range(k):
        q, r = kernel(Z)
        if r:
            K = mul(K, q)
            Z = mul(Z, q)
        assert not np.any(Z & 1)
        Z >>= 1
    A = np.array_split(Z, len(M.ids))

    return v, K, A


seeds = dict(O=4, H=1, D=2)


def reg(M):
    B = np.vstack(M.ev0)
    p = piv(B)
    U = inv(B[p])
    W = Act.__new__(Act)
    W.S = {q: mul(U, np.vstack([mul(x, y) for y in M.ev0])[p]) for q, x in M.S.items()}
    return W.ev(I).copy()


def null(T):
    a = piv(T.T)
    c = sorted(set(range(n)) - set(a))
    J = I.copy()
    if a and c:
        b = piv(T[:, a])
        J[np.ix_(a, c)] = mul(inv(T[np.ix_(b, a)]), T[:, c][b]) & 1
    return J, c, a


def change(A, T, x, y, F, G):
    # T[y,x] rectangle of +/- 1
    h = T[np.ix_(y, x)]
    if x and y:
        G[y] -= mul(h, G[x])
        F[:, x] += mul(F[:, y], h)
        A[x] += mul(h.T, A[y].reshape(len(y), -1)).reshape(len(x), n, n)
        A[:, :, x] += mul(A[:, :, y].reshape(-1, len(y)), h).reshape(n, n, len(x))
        A[:, y, :] -= (
            mul(h, A[:, x, :].transpose(1, 0, 2).reshape(len(x), -1))
            .reshape(len(y), n, n)
            .transpose(1, 0, 2)
        )


def frob(A):
    Q = A[np.arange(n), :, np.arange(n)].T & 1
    for _ in range(4):
        Q = mul(Q, Q) & 1
    return Q


def norm(O):
    # End(rad B) is obtained by adjoining halves of radical vectors.
    # G expresses the original basis in the current one. F is the
    # reverse transition cleared of denominators, for a consistency check.
    A = reg(O)
    assert zero(A - A.transpose(2, 1, 0))
    assert zero(A[0] - I)
    F = I.copy()
    G = I.copy()
    dep = 0
    for j in range(12):
        Q = frob(A)
        T, x, y = null(Q)
        print("round", j, "res", len(y), end=" ")
        change(A, T, x, y, F, G)
        C = A[x][:, :, x]
        assert not np.any(C[:, y] & 1)
        C[:, y] >>= 1
        V = I.copy()
        V[:, x] = 0
        # kernel on radical
        Z = np.zeros((n, n, len(x)), np.uint8)
        Z[x] = C & 1
        U, b, c = null(np.hstack((V, Z.reshape(n, -1))).T)
        assert set(b) <= set(x)
        print("extend", len(b), flush=True)
        if not b:
            assert j == 11
            return A, G
        change(A, U, b, c, F, G)
        G[b] *= 2
        if np.any(F[:, b] & 1):
            F[:, c] *= 2
            dep += 1
        else:
            F[:, b] >>= 1
        A[:, b, :] *= 2
        assert not np.any(A[b] & 1)
        A[b] >>= 1
        assert not np.any(A[:, :, b] & 1)
        A[:, :, b] >>= 1
        assert zero((mul(G, F) - (I << dep)) << (j + 1))


def times(a):
    return mul(a.reshape(1, -1), A.reshape(n, -1)).reshape(n, n)


def project():
    # Primitive idempotents of the normalization and radical powers.
    # Only the projectors need more than one bit of precision.
    T, x, y = null((A[np.arange(n), :, np.arange(n)].T - I) & 1)
    parts = [G[:, 0] & 1]
    for b in T[:, x].T:
        k = times(b)
        new = []
        for t in parts:
            v = mul(k, t[:, None]).ravel() & 1
            if np.any(v):
                new.append(v)
            if np.any(v ^ t):
                new.append(v ^ t)
        parts = new
    assert len(parts) == len(x)
    Q = frob(A)
    flags = []
    for e in parts:
        B = times(e)
        for _ in range(3):
            a = mul(B, e[:, None])
            e = (3 * a - 2 * mul(B, a)).ravel()
            B = times(e)
        assert not np.any((mul(B, B) - B) & 255)
        J = piv(B)
        W = B[J]
        r = piv(W.T)
        f = len(piv(mul(Q, B[:, r])))
        l = len(J)
        assert l % f == 0
        z = l // f
        # projected uniformizer

        powers = [eye(l)]
        if z > 1:
            D = mul(B[:, r], inv(B[np.ix_(J, r)]))
            C = mul(Q, D)
            p = piv(C.T)
            q = piv(C[:, p])
            L = eye(l)
            L[p] -= mul(inv(C[np.ix_(q, p)]), C[q]) & 1
            for v in mul(D, L).T:
                Pi = mul(times(v)[J], D) & 1
                if len(piv(Pi)) == l - f:
                    break
            for a in range(1, z):
                powers.append(mul(Pi, powers[-1]) & 1)
                assert len(piv(powers[-1])) == l - a * f
        # The first f rows in this coordinate system see reduction at
        # the prime. The next f rows measure the next uniformizer digit.
        P = sub(np.hstack(powers[::-1]))[:, ::-1]
        assert P.shape == (l, l)
        flags.append((mul(inv(P) & 1, W), f, z))
    assert len(flags) == 60 and sum(len(W) for W, f, z in flags) == n
    return flags


def digit(R, r, f, z, Y):
    # Prior digits vanish on all columns of Y. Each z steps costs one bit.
    c, a = divmod(r, z)
    assert c < 8
    T = mul(R[a * f : (a + 1) * f], Y)
    assert not np.any(T & ((1 << c) - 1))
    return (T >> c) & 1


def lower(M, N, v, K, flags, target):
    c = sum(smith(M.ev(v)[0])[0])
    B = N.ev(gen(N, seeds[N.name]))[0]
    h, P = smith(B, True)
    k = h[-1]
    assert zero(mul(P, B) - (I << k))
    C = mul(G, mul(P, K))
    v0 = min((int(x) & -int(x)).bit_length() - 1 for x in C.ravel() if x)
    assert 30 - k - v0 >= 8
    C >>= v0
    base = sum(h) - c - (k - v0) * n
    tests = []
    for W, f, z in flags:
        R = mul(W, C)
        r = 0
        while True:
            Q = digit(R, r, f, z, I)
            if np.any(Q):
                break
            r += 1
        base += r * f
        tests.append((r, f, z, R, Q[piv(Q)]))
    # Every possible simultaneous leading profile, with residue
    # degree weight for each vanishing block of f coordinates.
    L = np.vstack([b[-1] for b in tests])
    ids = piv(L.T)
    dim = len(ids)
    assert dim <= 16
    vals = (np.arange(1 << dim, dtype=u)[:, None] >> np.arange(dim, dtype=u)) & 1
    bits = mul(vals, L[:, ids].T) & 1
    penalties = np.zeros(len(vals), int)
    i = 0
    for r, f, z, R, F in tests:
        penalties += f * (bits[:, i : i + len(F)].sum(axis=1) == 0)
        i += len(F)
    # Fix a first profile, then enumerate the affine space of next
    # digits on precisely those branches whose first digit vanished.
    C = L[piv(L)]
    U = inv(C[:, ids])
    J = I.copy()
    J[ids] -= mul(U, C) & 1
    J[ids, ids] = 2
    assert not np.any(mul(C, J) & 1)
    out = []
    for p in np.where(base + penalties < target)[0]:
        v = mul(I[:, ids], vals[p][:, None])
        Ys = np.hstack([v, J])
        terms = []
        for r, f, z, R, F in tests:
            if not np.any(mul(F, v) & 1):
                Q = digit(R, r + 1, f, z, Ys)
                terms.append((f, Q[piv(Q)]))
        V = np.vstack([q for f, q in terms])
        d = piv(V[:, 1:].T)
        t = len(d)
        assert t <= 11
        W = np.zeros((len(V), 1 << t), dtype=u)
        if t:
            W = mul(
                V[:, [j + 1 for j in d]],
                (np.arange(1 << t, dtype=u) >> np.arange(t, dtype=u)[:, None]) & 1,
            )
        W = (W + V[:, :1]) & 1
        z = np.zeros(1 << t, int)
        i = 0
        for f, q in terms:
            z += f * (W[i : i + len(q)].sum(axis=0) == 0)
            i += len(q)
        assert base + penalties[p] + min(z) >= target
        out.append((int(penalties[p]), t, int(min(z))))
    print("lower bound", base, dim, min(penalties), Counter(out), flush=True)


# Zero-based support in the basis returned by colon, and multiplicities
# of 2,4,8,... on one coefficient copy. The last row is a second minimum.
witnesses = [
    ("OH", [16, 17, 283, 285, 286], [10, 12, 8, 8, 5, 1, 3, 0, 1]),
    ("OD", [24, 30, 35], [30, 4, 42, 2, 10, 6, 2]),
    (
        "HO",
        [181, 184, 224, 226, 227, 229, 252, 255, 284],
        [14, 38, 24, 27, 12, 2, 3, 2, 1, 0, 1],
    ),
    (
        "DO",
        [63, 122, 123, 124, 125, 127, 180],
        [22, 20, 28, 1, 2, 13, 1, 4, 0, 0, 0, 1],
    ),
    ("OH2", [16, 17, 244, 283, 285, 286], [10, 12, 8, 9, 3, 2, 3, 0, 1]),
]


def export(pair, M, N, F, s):
    t = n - len(piv(np.hstack([F, *N.S.values()])))
    a = n - len(piv(np.vstack([F, *M.S.values()]).T))
    assert (t, a) == dict(
        OH=(6, 10), HD=(10, 6), OD=(16, 16), HO=(2, 8), DH=(8, 2), DO=(2, 2)
    )[pair[:2]]
    for l in ps:
        assert not np.any((mul(F, M.S[l]) - mul(N.S[l], F)) & ((1 << 17) - 1))
    assert smith(F)[0] == s
    print(pair, "coefficient top and socle", t, a)
    np.savez(
        pair,
        map=F % 2**17,
        primes=ps,
        target=np.array([N.S[q] + prime(q) * I for q in ps]) % 2**17,
        smith=s,
    )


def check():
    global seq, A, G
    O, H, D = [Act(i) for i in "OHD"]
    seq = O.monoms()
    for R, t in [(O, 2), (H, 8), (D, 18)]:
        R.init()
        assert len(R.ids) == t
    A, G = norm(O)
    flags = project()
    L = np.fromfile("hlift30", u).reshape(86000, n)
    Gram = mul(L.T, L)
    dual = inv(Gram)
    assert all(zero(mul(Gram, X) - mul(X.T, Gram)) for X in H.S.values())
    for pair, ids, mults in witnesses:
        M, N = [{"O": O, "D": D, "H": H}[x] for x in pair[:2]]
        v, K, S = colon(M, N)
        y = I[:, ids].sum(axis=1, dtype=u)[:, None]
        F = mul(np.hstack(N.ev(np.hstack([mul(Si, y) for Si in S])))[:, M.cols], M.tr)
        # This equation loses only the largest Smith exponent of B_M.
        B = M.ev(v)[0]
        W = N.ev(mul(K, y))[0]
        h, P = smith(B, True)
        k = h[-1]
        err = W - mul(F, B)
        assert not np.any(err & ((1 << k) - 1))
        F += mul(err >> k, P)
        assert zero(mul(F, B) - W)
        s = smith(F)[0]
        assert s[-1] < 17 and [s.count(i) for i in range(1, s[-1] + 1)] == mults
        print(
            pair,
            "length",
            sum(s),
            "degree valuation",
            2 * sum(s),
            "Smith multiplicities",
            mults,
            flush=True,
        )
        if pair != "OH2":
            lower(M, N, v, K, flags, sum(s))
        export(pair, M, N, F, s)
        if pair == "OH":
            export("HD", H, D, mul(F.T, Gram), s)
        if pair == "HO":
            export("DH", D, H, mul(dual, F.T), s)


def main():
    global lib
    if not __debug__ or sys.byteorder != "little":
        raise RuntimeError("Assertions and little endian required")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tmp)
        path.mkdir(exist_ok=True)
        assert not any(path.iterdir())
        helper = Path(__file__).resolve().with_name("jl_prepare.py")
        sp.run(
            ["sage", "-python", helper],
            cwd=path,
            env=dict(os.environ, OPENBLAS_NUM_THREADS="3", OMP_NUM_THREADS="7"),
            check=True,
        )
        os.chdir(path)
        lib = ctypes.CDLL("./fast.so")
        lib.mul.restype = None
        primary()
        check()


if __name__ == "__main__":
    main()
