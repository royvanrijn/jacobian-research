"""Integral split marks and the special fibre at -31. Sage 10.9.

Run sage -python check_bianchi_marks.py [--export DIRECTORY] in the replay
directory. Rebuilds the symbols at both levels, with the same prerequisites
as check_bianchi_31.py --both. The optional JSON is a presentation of the
selected finite images, not of an unproved full Hecke image.
"""

import argparse
import json
from itertools import combinations
from pathlib import Path

import check_bianchi_31 as bianchi
import numpy as np
from check_bianchi_31 import gf, smith
from sage.all import GF, PolynomialRing, matrix


class Ring:
    def __init__(self, A, m, n, idx):
        self.m = m
        self.n = n
        self.mod = 1 << n
        r = self.r = len(m)
        self.I = I = np.eye(r, dtype=np.int64)
        self.A = A % m
        self.el = (
            self.A
            - np.array([int(gf(B).is_invertible()) for B in self.A])[:, None, None] * I
        )
        self.idx = idx
        self.al = self.el[idx]
        self.odd = self.el[[0] + list(range(3, len(A)))]
        self.dy = self.A[1:3]

    def span(self, H):
        s, p, a = smith(H.reshape(-1, self.r**2), self.n)
        return s.reshape(-1, self.r, self.r), p, a

    def close(self, x):
        Q = (self.I * (self.mod // self.m))[None]
        z = 0
        while True:
            G, p, a = self.span(
                np.vstack([Q, (x[:, None] @ Q).reshape(-1, self.r, self.r)])
            )

            Q = G
            if sum(self.n - a) == z:
                break
            z = sum(self.n - a)
        return G, p, a

    def size(self, H):
        return sum(self.n - self.span(H)[2])

    def emb(self, H):
        return (H * (self.mod // self.m)) % self.mod

    def root(self):
        I = self.I

        def inv(X):
            Y = I.copy()
            for _ in range(10):
                Y = (2 * I - Y @ X) @ Y % self.m
            assert not ((X @ Y - I) % self.m).any()
            return Y

        Y = self.dy
        for i in range(self.n):
            Y = (self.dy - 2 * inv(Y)) % self.m
        assert not ((Y + 2 * inv(Y) - self.dy) % self.m).any()
        return Y, inv(Y)


def ext(U, B, lst):
    Q, p, s = U.span(B)
    n = len(Q)

    def coord(V):
        t = V.reshape(-1, U.r * U.r) % U.mod
        z = []
        for h, y, a in zip(Q, p, s):
            assert not (t[:, y] % (1 << a)).any()
            x = t[:, y, None] >> a
            t = (t - x * h.ravel()) % U.mod
            z.append(x)
        assert not t.any()
        return np.hstack(z)

    M = coord(lst[:, None] @ Q).reshape(len(lst), n, n).transpose(0, 2, 1)
    return coord, M, U.n - s, Q


def tens(U, x, y):
    C = U.close(U.al)[0]

    def side(x):
        return ext(U, np.vstack([C, x @ C]), U.al)

    _, A, s, _Q = side(x)
    _, B, t, _R = side(y)
    m, n = len(s), len(t)
    H = (
        A[:, :, None, :, None] * np.eye(n, dtype=np.int64)[None, :, None, :]
        - B[:, None, :, None, :] * np.eye(m, dtype=np.int64)[:, None, :, None]
    ).reshape(-1, n * m, m * n)
    D = np.minimum(s[:, None], t).ravel()
    Z = np.vstack([np.diag(1 << D), H.transpose(0, 2, 1).reshape(-1, m * n)])
    _, _, a = smith(Z, U.n)
    length = m * n * U.n - sum(U.n - a)
    assert length == U.size(np.vstack([C, x @ C, y @ C, x @ y @ C]))
    print("balanced tensor length", length)


def annih(V, n):
    # all vectors c with c@V=0 mod 2^n
    V = V.reshape(len(V), -1) % (1 << n)
    W = np.eye(len(V), dtype=np.int64)
    for s in range(n):
        while (V >> s & 1).any():
            i, k = divmod((V >> s & 1).argmax(), V.shape[1])
            b = (V[:, k, None] >> s) * pow(int(V[i, k]) >> s, -1, 1 << n) % (1 << n)
            b[i] = 1 - (1 << (n - s))
            W = (W - b * W[i]) % (1 << n)
            V = (V - b * V[i]) % (1 << n)
        assert not (V % (1 << (s + 1))).any()
    assert not V.any()
    return W


def colon(U, C, w, index):
    # (C:w)/2C inside C/2C from the multiplication C -> (C+Cw)/C.
    V = np.vstack([C, w @ C])
    c, M, _t, _Q = ext(U, C, U.al)
    cq, _, _, V = ext(U, V, U.al)
    assert U.size(np.vstack([C, 2 * w @ C])) == U.size(C)
    # Compute the quotient by C, which contains 2(C+Cw).
    T = gf(cq(w @ C)) * gf(cq(C)).right_kernel().basis_matrix().T
    K = T.left_kernel().basis_matrix()
    Z = matrix(GF(2), [v for a in M for v in K * gf(a).T]).row_space()
    P = matrix(GF(2), [v for a in M for b in M for v in gf(b).T * gf(a).T]).row_space()
    assert Z == K.row_space().intersection(P)
    # Cotangent image of the inertia ideal in the unmarked coordinates.
    if U.n == 7:
        b, d, x, y = U.al
        a = d + x + y
        predicted = [a + (1 - index) * b, x, y]
    else:
        b, d, l, x, r = U.al
        a, y = d + x, r + x
        predicted = [a + l + (1 - index) * (b + y), x + l + (1 - index) * y]
    assert K.row_space() + P == gf(c(U.emb(np.array(predicted)))).row_space() + P
    return T.rank(), K.nrows() - Z.dimension()


def ideals(U, C, B):
    def torsion(Q):
        W = annih(Q[:, -4:, -4:], U.n)
        Z = (W @ Q.reshape(len(Q), -1)).reshape(-1, U.r, U.r)
        assert not (Z[:, -4:, -4:] % U.mod).any()
        return U.span(Z)[0]

    def prod(H, M):
        return U.span(((H // (U.mod // U.m))[:, None] @ M).reshape(-1, U.r, U.r))[0]

    def radical(Q):
        return U.span(np.vstack([2 * Q, (U.el[:, None] @ Q).reshape(-1, U.r, U.r)]))[0]

    H = prod(B, torsion(C))
    Q = H
    sizes = []
    while len(Q):
        sizes.append(U.size(Q))
        Q = prod(H, Q)
    W = annih((B // (U.mod // U.m))[:, None] @ H, U.n)
    X = (W @ B.reshape(len(B), -1)).reshape(-1, U.r, U.r) % U.mod
    assert not ((X // (U.mod // U.m))[:, None] @ H % U.mod).any()
    assert not (H[:, -4:, -4:] % U.mod).any()
    index = U.size(B) - U.size(X)
    tangent = np.vstack([2 * B, radical(radical(B))])
    dim = U.size(np.vstack([tangent, H])) - U.size(tangent)
    orders = np.bincount(U.n - U.span(H)[2])[1:].tolist()
    result = (sizes, orders, index, dim, U.size(H) - U.size(radical(H)))
    print(
        "trace kernel powers, cyclic counts, annihilator colength, tangent, generators",
        result,
    )
    assert result == (
        ([28, 15, 6, 2], [6, 2, 1, 1, 1, 1], 27, 2, 2)
        if U.n == 7
        else ([52, 37, 18, 9, 5, 3, 1], [17, 7, 0, 2, 0, 1, 1], 50, 3, 3)
    )
    return H, X


def special31(U, W):
    P = PolynomialRing(GF(2), names="a,b,x,y,z,h")
    a, b, x, y, z, h = P.gens()

    def minors(g, q, x, y):
        return [
            i * l + j * k
            for (i, j), (k, l) in combinations([(g, y), (x, g), (q, x), (y, q)], 2)
        ]

    L = minors(a + b, z, x, y) + minors(a, h, x, y) + [a * a]
    V = matrix(
        GF(2),
        [[q.monomial_coefficient(w) for w in P.monomials_of_degree(2)] for q in L],
    )
    J = P.ideal(L)
    assert V.rank() == 12 and len(J.normal_basis()) == 18
    assert all(J.reduce(q * q) == 0 for q in (a, b))
    assert all(J.reduce(q * t) == 0 for q in (x * x, x * y, y * y) for t in P.gens())
    assert all(J.reduce(q) == 0 for q in P.monomials_of_degree(4))
    b, u, v, _, _, _, _, _, f, X, Y, _, _ = map(gf, W)
    I = matrix.identity(GF(2), 18)
    a = (I + f) * (I + Y) * (I + (I + f) * X) ** (-1) + I
    x = (I + a) * X
    y = Y
    z = (I + b) * (I + u) + I + x + y
    h = (I + b) * (I + v) + I + x + y
    assert (I + a) * (I + x + y) == I + f
    assert (I + a) * x == X
    assert all(
        not q
        for q in [a * a, b * b] + minors(a + b + a * b, z, x, y) + minors(a, h, x, y)
    )
    # The new six coordinates generate as an algebra.
    basis = [I]
    for _ in range(3):
        basis += [r * q for r in list(basis) for q in [a, b, x, y, z, h]]
    assert matrix(GF(2), [r.list() for r in basis]).rank() == 18
    for p, o, expected in [(19, 14, (-1, 1)), (31, 16, (-1, 1)), (101, 38, (1, 1))]:
        assert all(
            pow(r, (p - 1) // 2, p) == sign % p
            for r, sign in zip([-1, 19 + 2 * o], expected)
        )
        assert len([r for r in range(p) if (r**3 - r - 8) % p == 0]) == (
            0 if p == 19 else 1
        )
    print("Normalised marked presentation at -31, dimension 18")


def torsion7(U, B, t):
    # U[2] in the last 28 Smith coordinates. Use the embedded matrices.
    assert t.tolist() == [8] * 4 + [7, 6, 4, 4, 3, 3] + [2] * 5 + [1] * 17
    assert (B[4:, -4:, -4:] == 0).all()
    top = B[4:] * (1 << (t[4:] - 1))[:, None, None] % U.mod
    assert U.size(top) == 28
    rad = []
    S = top
    for target in [26, 19, 4, 0]:
        S = U.span((U.el[:, None] @ S).reshape(-1, U.r, U.r))[0]
        assert U.size(S) == target
        rad.append(S)
    seed, line, high = top[15 - 4], top[27 - 4], top[6 - 4]
    assert U.size((B // (U.mod // U.m)) @ seed) == 27
    assert U.size(U.el @ line) == 0
    assert U.size(np.vstack([rad[0], seed[None], line[None]])) == 28
    assert U.size(np.vstack([rad[0], (high + line)[None]])) == 26
    print(
        "Torsion at -7: cyclic length 27 plus a simple factor detected by an order-16 generator"
    )


def top31(U, B, c, t):
    # Trace basis on the free quotient and a dependency modulo 128.
    identity = c(U.emb(U.I)[None])[0]
    ops = c(U.emb(U.A))
    assert t.tolist() == [7] * 4 + [6, 5, 4, 3, 2, 2] + [1] * 8
    assert (B[4:, -4:, -4:] == 0).all()
    base = np.vstack([identity, ops[[0, 8, 9]]])
    assert int(matrix(base[:, :4].tolist()).det()) % 4 == 2
    word = np.array([14, -10, -4, -36]) @ base - 5 * ops[10]
    word %= 1 << t
    assert word[:6].tolist() == [0, 0, 0, 0, 35, 2]
    Y = (word @ B.reshape(len(B), -1)).reshape(U.r, U.r) % U.mod
    Q = (Y // (U.mod // U.m)) @ Y % U.mod
    assert c(Q[None])[0, :6].tolist() == [0, 0, 0, 0, 56, 3]
    assert (64 * Y % U.mod == 0).all() and (32 * Y % U.mod).any()
    assert (32 * Q % U.mod == 0).all() and (16 * Q % U.mod).any()
    assert (U.el @ (16 * Q) % U.mod == 0).all()
    print("Trace torsion at -31: orders 64 and 32, square top in the socle")


def compare_lists(U, M):
    from sage.all import vector

    V = list(map(gf, M))
    I = matrix.identity(GF(2), len(V[0].rows()))
    b, u, v = V[:3]
    if U.n == 7:
        _, _, _, _, _, _, _, _, f, X, Y, sign, other = V
        a = (I + f) * (I + Y) * (I + (I + f) * X) ** (-1) + I
        x, y = (I + a) * X, Y
        ns = [x, y]
        cases = [
            (3, None),
            (5, 2),
            (5, 4),
            (7, 3),
            (7, 5),
            (19, 6),
            (19, 14),
            (31, 16),
            (101, 38),
        ]
        lin = [0 * x, 0 * x, 0 * x, 0 * x, 0 * x, x + y, x + y, x, y]
        local = [
            (a + b + a * b, x, y, (I + b) * (I + op) + I + x + y, x, y) for op in [u, v]
        ]
        local[1] = (a, *local[1][1:])
    else:
        f, X, Y = V[4], V[11], V[12]
        x = (I + b) * X
        a = (I + f) * (I + x) + I
        y, c = x + Y, (I + a) * V[6]
        ns = [x, y, c]
        cases = [
            (p, None if not s else -r * pow(s, -1, p) % p)
            for p, r, s in [
                (3, 3, 0),
                (11, 1, 2),
                (11, 3, -2),
                (5, 5, 0),
                (7, -1, 2),
                (23, -5, 2),
                (23, 3, 2),
                (29, -3, 4),
                (29, -1, 4),
                (37, -5, 4),
                (37, 1, 4),
            ]
        ]
        lin = [0 * x, x, x, 0 * x, c, x, x, 0 * x, 0 * x, x, x + y]
        local = [
            (a + b + a * b + y + c, x + y + c, 0 * x, u + x + c, x + y, y + c),
            (a + c, x + c, 0 * x, v + x + y + c, x, y + c),
        ]
    gens = [s * t for s in ns for t in ns]
    # The radical fourth power is zero, so these rows span the ideal.
    L = matrix(
        GF(2), [w.list() for g in gens for w in [g] + [h * g for h in V]]
    ).row_space()
    assert L.dimension() == (1 if U.n == 7 else 8)

    def zero(h):
        assert vector(GF(2), h.list()) in L

    zero(a * a)
    zero(b * b)
    for (p, o), w, i in zip(
        cases, lin, [0] + list(range(3, 3 + len(cases) - 1)), strict=True
    ):
        if o is None:
            signs = [1, 431]
        else:
            assert (o * o - o + (8 if U.n == 7 else 2)) % p == 0
            signs = [-1, 19 + 2 * o if U.n == 7 else 11 + 10 * o]
        g = I
        for bit, val in zip([a, b], signs):
            assert val % p
            if pow(val, (p - 1) // 2, p) != 1:
                g = g * (I + bit)
        roots = sum((r**3 - r - 8) % p == 0 for r in range(p))
        assert roots in [0, 1]
        r = int(not roots) * I
        assert gf(U.A[i]).is_invertible() == (not roots)
        zero(r + V[i] + g * (r + w))
    for d, e, f, z, g, h in local:
        for (i, j), (s, t) in combinations([(d, f), (e, d), (z, g), (h, z)], 2):
            zero(i * t + j * s)
    if U.n == 7:
        from ast import literal_eval
        from subprocess import run

        gp = r"""
f=x^3-x-8; g=x^2-x+8; P=polcompositum(f,g)[1]; B=bnfinit(P,1);
w=nfisincl(g,P)[1]; U=concat([-1,19+2*w],lift(B.fu));
bit(b,T)={my(m=idealval(B,b,T));if(nfmodpr(B,b/(-431)^(m/T.e),T)^215==1,0,1)};
for(i=1,4,T=idealprimedec(B,431)[i]; print([nfmodpr(B,w,T),T.e,apply(z->bit(z,T),U)]))
"""
        rows = run(
            ["gp", "-fqs", "512M"], input=gp, text=True, capture_output=True, check=True
        )
        assert not rows.stderr
        assert sorted(map(literal_eval, rows.stdout.splitlines())) == [
            [o, e, [1, int(o == 206), e - 1, e - 1]] for o in [206, 226] for e in [1, 2]
        ]
        zero(sign + I + (I + a) * (I + b) * (I + b * (x + y)))
        zero(other + a)
        assert not (x * x).is_zero()
    else:
        P = PolynomialRing(GF(2), names="a,b,x,y,c,z,h")
        a, b, x, y, c, z, h = P.gens()
        rows = [
            [(a + c, 0), (x + c, a + c), (z, x), (y + c, z)],
            [(a + b + y + c, 0), (x + y + c, a + b + y + c), (h, x + y), (y + c, h)],
        ]
        J = P.ideal(
            [a * a]
            + [i * t + j * s for row in rows for (i, j), (s, t) in combinations(row, 2)]
            + [i * j for i in [x, y, c] for j in [x, y, c]]
        )
        assert len(J.normal_basis()) == 24
    print("All selected readings on the quotient of length", I.nrows() - L.dimension())


def verify(A, m, n, out=None):
    U = Ring(
        np.asarray(A, dtype=np.int64),
        np.array(m, dtype=np.int64),
        n,
        [0, 8, 9, 10] if n == 7 else [0, 4, 6, 11, 12],
    )
    roots, inverses = U.root()
    x, y = roots - U.I
    C = U.close(U.al)[0]
    B = U.close(U.el)[0]
    assert U.size(C) == (53 if n == 7 else 71)
    assert U.size(B) == (58 if n == 7 else 86)
    assert U.size(np.vstack([C, U.emb(U.odd)])) == U.size(C)
    assert U.size(np.vstack([C, 4 * B])) == U.size(C)
    assert U.size(np.vstack([C, U.emb(roots + inverses)])) == U.size(C)
    assert len(C) == (14 if n == 7 else 25)
    assert U.size(np.vstack([C, x @ C, y @ C, x @ y @ C])) == U.size(B)
    for index, w in enumerate([x, y]):
        assert colon(U, C, w, index) == ((2, 3) if n == 7 else (7, 2))
    tens(U, x, y)
    H, X = ideals(U, C, B)
    c, W, t, B = ext(U, B, U.el)
    if n == 7:
        special31(U, W)
        top31(U, B, c, t)
    else:
        torsion7(U, B, t)
    compare_lists(U, W)
    if out:
        # Conventions: additive Smith coordinates, indexed from zero.
        # Each slice [i][j] contains the coordinates of the product e_i e_j.
        out.mkdir(exist_ok=True, parents=True)

        def products():
            for q in B:
                yield c((q // (U.mod // U.m)) @ B).tolist()

        table = {
            "modulus": U.mod,
            "exponents": t.tolist(),
            "unit": c(U.emb(U.I))[0].tolist(),
            "operators": c(U.emb(U.A)).tolist(),
            "products": list(products()),
            "free_action": (B[:, -4:, -4:] % U.mod).tolist(),
            "trace_kernel": c(H).tolist(),
            "annihilator": c(X).tolist(),
        }
        (out / ("minus31.json" if n == 7 else "minus7.json")).write_text(
            json.dumps(table) + "\n"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path)
    opts = parser.parse_args()
    bianchi.field()
    A, m = bianchi.run31()
    bianchi.verify(A, m, 7)
    verify(A, m, 7, opts.export)
    A, m, _ = bianchi.seven.operators()
    bianchi.verify(A, m, 8)
    verify(A, m, 8, opts.export)
