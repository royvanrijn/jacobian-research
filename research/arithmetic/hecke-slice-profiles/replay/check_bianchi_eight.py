"""Small mod-eight quotients at level 431, discriminant -31.

OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_eight.py
Sage 10.9 and GP 2.15.4. See HECKE_BIANCHI_EIGHT.md for the group laws,
choice of frames and remaining scalar tests on the dual numbers.
"""

import json
from itertools import product
from math import prod


import numpy as np
from sage.all import GF, ZZ, EllipticCurve, PolynomialRing, Qp, matrix, vector
from check_bianchi_reciprocity import DATA, Ns, I, C, base, layers, gp

CERT = json.loads((DATA / "eight.json").read_text())
COLS = np.array(
    [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 1, 1, 0],
        [0, 2, 0, 1],
        [4, 2, 1, 1],
        [4, 7, 1, 0],
        [4, 7, 1, 0],
    ]
    + [[0] * 4] * 11
)
ORD = np.array([8, 8, 2, 2])


def values(r, o):
    return [
        sum(r ** (i % 3) * o ** (i // 3) * v for i, v in enumerate(row[1:])) / row[0]
        for row in CERT
    ]


def finite(p, l):
    q = p if l is not None else p * p
    rot = p in (3, 5, 19)
    k = GF(p ** (24 if rot else 8), "z")
    x = PolynomialRing(k, "x").gen()
    o = k(l) if l is not None else (x * x - x + 8).roots(multiplicities=False)[0]
    pi = 19 + 2 * o
    r = (x**3 - x - 8).roots(multiplicities=False)
    if rot:
        r = [r[0] ** (q**i) for i in range(3)]
    else:
        r.sort(key=lambda t: int(t**q != t))
    sig = [r.index(t**q) for t in r]
    assert sig == ([1, 2, 0] if rot else [0, 2, 1])
    aa = [(t * t - 1) / 4 for t in r]
    E = EllipticCurve(k, [0, 1 / k(4), 0, 0, -1])

    def half(i):
        s = aa[i]
        u = (s - aa[(i + 1) % 3]).sqrt()
        v = (s - aa[(i + 2) % 3]).sqrt()
        return E(s + u * v, u * v * (u + v))

    P, Q = half(0), half(1)
    co = {i * P + j * Q: [i, j] for i, j in product(range(4), repeat=2)}
    M = np.array([co[E(t[0] ** q, t[1] ** q)] for t in (P, Q)]).T
    j = P.weil_pairing(Q, 4)
    D = [t[0] - s for t, s in zip([P, Q, P + Q], aa)]
    vals = [values(t, o) for t in r]
    W = [v[6].sqrt().sqrt() for v in vals]
    K = np.zeros_like(M)
    for i, dest in enumerate(sig):
        m = [j**n for n in range(4)].index(W[i] ** q / W[dest])
        K += m * Ns[dest]
    B = pi.sqrt().sqrt()
    n = [j**i for i in range(4)].index(B**q / B)
    b = n % 2

    def bit(v):
        assert v
        return int(v ** ((q ** (3 if rot else 2) - 1) // 2) != 1)

    h = bit(vals[0 if rot else 1][7])
    t = 2 * np.trace(K @ M) % 8
    if not rot:
        a = bit(13 - 6 * r[1])
        d = bit(69 * r[1] ** 2 + 149 * r[1] + 255) if p != 31 else 0
        return b, h, int(t), a ^ d
    u0 = (13 - 6 * r[0]).sqrt()
    v0 = (69 * r[0] ** 2 + 149 * r[0] + 255).sqrt()
    if u0 ** (1 + q + q * q) != 1:
        u0 = -u0
    if v0 ** (1 + q + q * q) != 31:
        v0 = -v0
    U, V = [[root ** (q**i) for i in range(3)] for root in (u0, v0)]
    gamma = 1 + sum(
        (453 * y * y + 619 * y + 838) / 31 * u * v for y, u, v in zip(r, U, V)
    )
    spin = bit((1 - 2 * o) * gamma)
    f = n // 2
    roots = []
    for i, (a1, b1, a2, b2, a3, b3, g, _) in enumerate(vals):
        y = [
            (a1 + b1 * U[i]).sqrt(),
            (a2 + b2 * D[i]).sqrt(),
            (a3 + b3 * D[i] * U[i]).sqrt(),
        ]
        roots.append(y)
    for i, dest in enumerate(sig):
        d = int(D[i] ** q != D[dest])
        tgt = prod(roots[dest])
        if d:
            tgt *= W[dest] ** 2 * B**2 / (roots[dest][1] * roots[dest][2]) ** 2
        y = prod(roots[i]) ** q
        assert y in (tgt, -tgt)
        f += int(y != tgt) + d * int((W[i] ** 2) ** q != W[dest] ** 2 * (-1) ** b)
    assert np.array_equal(M % 2, C)
    return b, h, int((t + 4 * (f + spin + b * np.trace(C @ M))) % 8), 0


def trace_rows(T, a):
    delta = []
    for (p, l), row, ap in zip(base.LIST, T @ COLS % ORD, a):
        b, h, k, w = finite(p, l)
        c = int(l is not None and p % 4 == 3)
        A, t, u, v = row
        x = (-1) ** c * (t + (b ^ c) * (A - 2 * t + 4 * v))
        assert ((-1) ** c * A - ap - 4 * h) % 8 == 0
        assert v == w and u == (v ^ (b * (ap % 2)))
        assert (x - k) % 4 == 0
        delta.append(int((x - k) % 8 // 4))
    return delta


def corrections():
    L = [[p, -1 if l is None else l] for p, l in base.LIST]
    rows = gp(layers.GP + "localrows(%s)\n" % L)
    M = matrix(GF(2), rows)
    return M[:14, :15].solve_left(M[14:, :15])


def level(signs, local):
    p = 431
    k = Qp(p, prec=80)
    x = PolynomialRing(k, "x").gen()
    r = (x**3 - x - 8).roots(multiplicities=False)[0]
    D = (3 * ((r * r - 1) / 4) ** 2 + (r * r - 1) / 8).sqrt()
    U = (13 - 6 * r).sqrt()
    if int(U.residue()) != pow(85, -1, p):
        U = -U
    if int(D.residue()) != 108:
        D = -D
    F = GF(p**4, "s")
    j = F(-1).sqrt()
    for o in (x * x - x + 8).roots(multiplicities=False):
        e = int(o.residue() == 206)
        a1, b1, a2, b2, a3, b3, g, h = values(r, o)
        y = (a1 + b1 * U) * (a2 + b2 * D) * (a3 + b3 * D * U)

        def leading(h):
            return F((h / (-p) ** h.valuation()).residue())

        def bit(h):
            return int(h**215 != 1)

        f = bit(leading(y))
        pi = 19 + 2 * o
        B = (leading(pi) * 9**e).sqrt().sqrt()
        n = [j**i for i in range(4)].index(B**p / B)
        assert n % 2 == e
        f += n // 2
        L = k.extension((x - 12) ** 2 + r * (x - 12) + r * r - 1, names="w")
        w = L.gen()
        a1, b1, a2, b2, a3, b3, g2, h2 = values(w - 12, L(o))

        def res(x):
            return F(x.residue())

        assert res(-p / w**2) == 9
        gbar = res(g2 / w**e)
        u = F(85).sqrt()
        v = 150 / u
        for i in (0, 1):
            d = -36 * j**i
            X = res(a1) + res(b1) * u
            Y = res(a2) if not e else res(b2 / w) * (-1) ** i * d
            Z = res(a3)
            assert X and Y and Z
            W = ((-1) ** (e * i) * gbar).sqrt().sqrt()
            m = [j**l for l in range(4)].index(W**p / W)
            assert m % 2 == bit(gbar) ^ (e * i)
            if not i:
                tgt = v / (X * Z)
            else:
                tgt = v * W**2 * B**2 / (X * Y * Z**2)
            ratio = (X * Y * Z) ** 215 / tgt
            assert ratio in (1, -1), (ratio, e, i)
            f += int(ratio != 1) + i * ((m + e) % 2)
        assert (bit(res(h2)), bit(leading(h)), bit(leading(g))) == (e, 1 - e, 1)
        assert (m + 2 * f) % 4 == (3 if e else 2)
        # Spin and b*C cancel on the bottom right. The coinvariant row
        # adds 4t*e times (h1+h3+k1+k3).
        tr = mul([1, e, e, 0], [2, -2 * e, 0, 0])
        assert (tr - [2, 4 * local[3 + 2 * (1 - e)], 0, 0]).tolist() == [0] * 4
        bottom = [
            1 + 4 * e,
            2 * m + 4 * (f + e * (1 + 1 + m) + local[4 + 2 * (1 - e)]),
            e,
            0,
        ]
        sign = mul([1, 1 - e, 0, 0], bottom)
        assert np.array_equal(sign, signs[1 - e])


def dyadic_radicals(local, projective):
    k = Qp(2, prec=180)
    X = PolynomialRing(k, "X").gen()
    r = sorted(
        (X**3 - X - 8).roots(multiplicities=False),
        key=lambda t: [0, 5, 3].index(t.lift() % 8),
    )
    aa = [(t * t - 1) / 4 for t in r]
    R = k.extension(X**2 + 2 * X + 2, names="j")
    i0 = R.gen() + 1
    E = EllipticCurve(R, [0, k(1) / 4, 0, 0, -1])

    def half(i):
        s = aa[i]

        def rt(n):
            return i0 * (-n).sqrt() if i == 0 else R(n.sqrt())

        u = rt(s - aa[(i + 1) % 3])
        v = rt(s - aa[(i + 2) % 3])
        return E(s + u * v, u * v * (u + v))

    p1, p2 = half(0), half(1)
    assert (p1.weil_pairing(p2, ZZ(4)) - i0).valuation() > 40
    Ds = [(P0[0] - s) for P0, s in zip([p1, p2, p1 + p2], aa)]
    K = k.extension(X**2 - X - 1, names="o")
    o = K.gen()
    g = 2 * o - 1
    T = PolynomialRing(K, "T").gen()
    L = K.extension(T**2 + 2 * T + 2, names="z")
    z = L.gen() + 1

    ds = []
    for y in Ds:
        v = y.polynomial().list()
        ds.append(L(v[0]) + (z - 1) * v[1] if len(v) > 1 else L(v[0]))

    def decomp(x):
        l = x.polynomial().list()
        return (l[0] - l[1], l[1]) if len(l) > 1 else (l[0], K.zero())

    def rt(y):
        a, b = decomp(y)
        n = a * a + b * b
        if not n.is_square():
            return
        for t in [n.sqrt(), -n.sqrt()]:
            q = (a + t) / 2
            if not q:
                continue
            if q.is_square():
                u = q.sqrt()
                return u + z * b / (2 * u)
        if not b and (-a).is_square():
            return z * (-a).sqrt()

    eta = 1 + 4 * o

    def cert(y):
        for l, m, n in product(range(2), repeat=3):
            root = rt(y / (z**l * g**m * eta**n))
            if root is not None:
                assert ((z**l * g**m * eta**n * root**2) / y - 1).valuation() > 40
                return root, l, m, n
        raise ValueError

    for l in (X * X - X + 8).roots(multiplicities=False):
        y = L.one()
        exps = []
        H, G = [], []
        for t, D in zip(r, ds):
            a1, b1, a2, b2, a3, b3, h0, h = values(t, l)
            u = 13 - 6 * t
            unit = next(j for j in [1, -1, 5, -5] if (u / j).is_square())
            U = (
                (u / unit).sqrt()
                * (z if unit < 0 else 1)
                * (g if abs(unit) == 5 else 1)
            )
            y *= (a1 + b1 * U) * (a2 + b2 * D) * (a3 + b3 * D * U)
            n = h0.valuation()
            G.append(int((h0 / 2**n).lift() % 8))
            H.append(int((h / 2 ** h.valuation()).lift() % 8))
            exps.append(int(n + 2 * (G[-1] % 4 == 3)) % 4)
        odd = int(l.lift() % 2)
        e = 1 - odd
        assert H == ([5, 7, 1] if odd else [3, 1, 7])
        assert G == ([1, 3, 7] if odd else [1, 3, 1])
        assert exps == ([1, 3, 3] if odd else [2, 0, 2])
        check_minors(e, H, G)
        _, bit, bit5, unram = cert(y / (1 + z) ** odd)
        assert (bit, bit5, unram) == (e, 1, 0)
        f = bit + odd + e

        def combine(a):
            return sum(int(i) * m for i, m in zip(a, Ns))

        start = 7 + 3 * odd
        sigma = combine(exps) + 2 * (f * I + combine(local[start : start + 3]))
        tau = odd * np.diag([-1, 1]) + 2 * combine([b % 4 == 3 for b in G])
        assert not ((sigma - tau) % 4).any()
        # Dual numbers. Normalize eighth roots to the mod-four frame.
        kk = []
        for t in r:
            w = (
                -182144295
                + 97425486 * t
                - 6122862 * t * t
                + l * (-42619712 - 24236305 * t + 20282807 * t * t)
            )
            b = -69 * t * t - 149 * t - 255
            i = len(kk)
            sign, power = [(0, 2), (1, 3), (0, 3)][i]
            assert int(b.lift() % 16) == (-1) ** sign * 5**power % 16
            n = next(
                n
                for n in range(8)
                if int((b * w * w).lift() % 32) == (-1) ** sign * 5**n % 32
            )
            assert not (power - n) % 2
            kk.append(2 * sign + 4 * int(w.lift() % 4 == 3))
        assert kk == [0, 2 + 4 * odd, 0]
        X = combine(kk) + 4 * (Ns[0] + Ns[1] + combine(projective[start : start + 3]))
        assert not ((X - (6 + 4 * odd) * Ns[1] - 4 * I) % 8).any()
        # Minors in the dual numbers. The constant Frobenius is 5I.
        Y = 2 * Ns[0] + 3 * Ns[1] + 3 * Ns[2] + 2 * Ns[1 + e]
        assert not ((5 * Y - (5 - 2 * odd) * I)[1] % 4).any()
    print(
        "Both sets of minors, both third matrices in length eight and both projective readings in length six passed."
    )


def mul(x, y):
    a, b, c, d = x
    A, B, D, H = y
    return (
        np.array(
            [
                a * A,
                b * A + a * B - 2 * b * B + 4 * (b * H + d * B + c * D + c * H + d * D),
                a * D + c * A,
                a * H + d * A,
            ]
        )
        % ORD
    )


def check_minors(e, H, G):
    columns = []
    for i, (S, b, baseM) in enumerate([(1 - e, e, np.diag([-1, 1])), (1, 1, 5 * I)]):

        def theta(bits):
            return sum(
                int(z in ([3, 7] if not i else [3, 5])) * m for z, m in zip(bits, Ns)
            )

        W = Ns[0] + Ns[1]
        A = np.stack([I + 4 * theta(H), 2 * theta(G), b * I + W, W], axis=2)
        A = np.einsum("ijk,jl->ilk", A, baseM)
        for m in range(2):
            for n in range(2):
                v = mul(A[m, n], np.array([1, S, 0, 0])) * (1 if i else -1)
                if m == n:
                    v -= np.array([1, i * (5 - 4 * e), 0, 0])
                A[m, n] = v % ORD
        columns.extend([A[:, 0], A[:, 1]])
    for i, (x, y) in enumerate(columns):
        for X, Y in columns[:i]:
            assert not ((mul(x, Y) - mul(y, X)) % ORD).any(), (i, columns)


def swap8(p, l):
    k = GF(p**16, "z")
    x = PolynomialRing(k, "x").gen()
    r = (x**3 - x - 8).roots(multiplicities=False)
    r.sort(key=lambda t: int(t**p != t))
    aa = [(t * t - 1) / 4 for t in r]
    E = EllipticCurve(k, [0, 1 / k(4), 0, 0, -1])
    P, Q = [E(a, 0).division_points(4)[0] for a in aa[:2]]
    co = {i * P + j * Q: [i, j] for i, j in product(range(8), repeat=2)}
    M = np.array([co[E(t[0] ** p, t[1] ** p)] for t in (P, Q)]).T
    j = P.weil_pairing(Q, 8)
    D = [(2 * t)[0] - s for t, s in zip([P, Q, P + Q], aa)]
    A = [9 * t * t + 4 * t - 19 for t in r]
    C0 = [2 * t * t + 11 * t - 8 for t in r]
    o = k(l)
    w = [
        -182144295
        + 97425486 * t
        - 6122862 * t * t
        + o * (-42619712 - 24236305 * t + 20282807 * t * t)
        for t in r
    ]
    B = [-69 * t * t - 149 * t - 255 for t in r]
    if p == 31:
        for i in [1, 2]:
            t = r[i]
            w[i] = (-42619712 - 24236305 * t + 20282807 * t * t) / 2
            B[i] = -220 * t - 1305
    W = [(b * y * y).sqrt().sqrt().sqrt() for b, y in zip(B, w)]
    H = [
        (a + z**4 / y).sqrt() if p != 31 or not i else None
        for i, (a, z, y) in enumerate(zip(A, W, w))
    ]
    X = 0 * I
    for i, dest in enumerate([0, 2, 1]):
        m = [j**n for n in range(8)].index(W[i] ** p / W[dest])
        if p == 31 and i:
            f = int(i == 1)
        else:
            target = H[dest] if m % 2 == 0 else C0[dest] * D[dest] / H[dest]
            assert H[i] ** p in [target, -target]
            f = int(H[i] ** p != target)
        X += m * Ns[dest] + f * (2 * Ns.sum(0) + 4 * Ns[dest])
    return int(np.trace(X @ M) % 8)


def proj(T, change):
    out = []
    for (p, l), row in zip(base.LIST, T):
        if p in (3, 5, 19):
            out.append(0)
            continue
        a = swap8(p, l)
        b = int((row[1] + row[3] + 5 * row[4]) % 8)
        assert not (a - b) % 4, (p, l, a, b)
        out.append((a - b) % 8 // 4)
    assert out == list(map(int, "000000011111101"))
    local = change * vector(GF(2), out[:14])
    assert local == layers.binary("0110001011011")
    return list(map(int, local))


def norms():
    code = r"""
test(L)={
  my(P=polcompositum(x^3-x-8,x^2-x+8)[1],M=nfinit(P));
  my(r=Mod(nfisincl(x^3-x-8,P)[1],P),o=Mod(nfisincl(x^2-x+8,P)[1],P));
  my(u=13-6*r,v=69*r^2+149*r+255,d=3*((r^2-1)/4)^2+(r^2-1)/8);
  my(W=[1,r,r^2,o,o*r,o*r^2],A=apply(h->W*h[2..7]~/h[1],L));
  my(N=vector(3,i,A[2*i-1]^2-[u,d,u*d][i]*A[2*i]^2));
  if(N[1]*N[3]!=v||N[2]*N[3]!=(19+2*o)*A[7],error("norms"));
  my(smooth=b->#setminus(Set(factor(b)[,1]),[2,31,431])==0);
  for(i=1,8,if(!smooth(L[i][1]),error("denominators")));
  for(i=1,3,if(!smooth(norm(N[i])),error("norm support")));
  if(norm(A[7])!=40992251392||norm(A[8])!=27584,error("support"));
  for(i=1,3,my(p=[2,31,431][i],S=idealprimedec(M,p));
    for(k=1,#S,my(t=S[k]);print([p,lift(nfmodpr(M,o,t)),t.e,t.f,apply(b->idealval(M,b,t),A)])));
};
"""
    rows = gp(code + "test(%s)\n" % CERT)
    assert len(rows) == 12
    for p, o, e, f, a in rows:
        if p == 2:
            assert a[-2:] == [2 - o, 1]
        elif p == 31:
            assert a == (
                [0, 0, 0, 0, 0, 1, 0, 0] if f == 1 else [1, 1, 0, 0, 0, 0, 0, 0]
            )
        else:
            assert p == 431
            assert (
                a
                == {
                    (206, 1): [-3, -3, -2, -2, 0, 0, 1, 1],
                    (226, 1): [0] * 6 + [1, 0],
                    (206, 2): [0, 0, 2, 1, 0, 0, 1, 0],
                    (226, 2): [0] * 8,
                }[o, e]
            )


DUAL = np.array([[1, 0], [4, 1], [2, 0], [6, 1], [0, 5]] + [[0, 0]] * 13)


def compare(T, V, S, a):
    table = json.loads((DATA / "minus31.json").read_text())
    P = np.array(table["products"])
    for i, cols in [(0, DUAL), (2, COLS)]:
        orders = ORD[: cols.shape[1]]
        assert not ((2 ** np.array(table["exponents"])[:, None] * cols) % orders).any()
        assert matrix(GF(2), cols.tolist()).rank() == len(orders)

        def pair(x, y):
            if i:
                return mul(x, y)
            return [x[0] * y[0] % 8, (x[1] * y[0] + x[0] * y[1]) % 8]

        assert np.array_equal(
            P @ cols % orders, [[pair(x, y) for y in cols] for x in cols]
        )
        v = layers.CHARACTERS[i]
        lam = np.array(v + [0] * (18 - len(v))) % 8
        assert np.array_equal(lam, cols @ ([0, 5] if not i else [5, 7, 4, 0]) % 8)
        J = 4 * cols[[4, 6]] % orders
        assert J.tolist() == (
            [[0, 4], [0, 0]] if not i else [[0, 0, 0, 0], [0, 4, 0, 0]]
        )
    assert (V @ DUAL % 8).tolist() == [[5, 5], [5, 3]]
    assert (S @ DUAL % 8).tolist() == [[7, 4], [7, 0]]
    assert (V @ COLS % ORD).tolist() == [[1, 1, 0, 0], [1, 5, 0, 0]]
    assert (S @ COLS % ORD).tolist() == [[5, 2, 1, 0], [1, 5, 0, 0]]
    assert (T @ DUAL % 8)[:, 0].tolist() == [int(x % 8) for x in a]
    assert (T @ DUAL % 8)[:, 1].tolist() == [
        4,
        4,
        4,
        0,
        0,
        7,
        5,
        0,
        0,
        0,
        0,
        4,
        1,
        7,
        0,
    ]
    change = corrections()
    assert change * layers.binary("00000110000000") == layers.binary("0000101000000")
    delta = trace_rows(T, a)
    assert delta == list(map(int, "011101101110010"))
    local = change * vector(GF(2), delta[:14])
    assert local == layers.binary("0001000111001")
    print("Length eight: detector differences", delta[:14], "local correction", local)
    local = list(map(int, local))
    level(S @ COLS % ORD, local)
    dyadic_radicals(local, proj(T, change))
    print("Length eight passes. Length six still needs absolute scalar readings.")


def symbols():
    b = base.b
    orig = b.ops[:]
    try:
        extra = base.LIST + [(71, 45)]
        b.ops.extend(q for q in extra if q not in orig)
        A, m = b.run31()
        ops = np.vstack([A[: len(orig)], A[-2:]])
        D = A[[b.ops.index(q) for q in extra]]
    finally:
        b.ops[:] = orig
    U = base.Ring(ops, m, 7, [0, 8, 9, 10])
    coord, _, ex, basis = base.ext(U, U.close(U.el)[0], U.el)
    data = json.loads((DATA / "minus31.json").read_text())
    assert ex.tolist() == data["exponents"]
    assert coord(U.emb(ops)).tolist() == data["operators"]
    assert [coord((q // (U.mod // U.m)) @ basis).tolist() for q in basis] == data[
        "products"
    ]
    T = coord(U.emb(D))
    print("Conjugate at 71", T[-1] @ DUAL % 8, flush=True)
    assert (T[-1] @ DUAL % 8).tolist() == [6, 4]
    V = coord(U.emb(U.root()[0]))
    S = -coord(U.emb(ops[-2:]))
    E = EllipticCurve([1, 0, 0, 0, -1])
    a = [int(E.ap(p) if j is not None else E.ap(p) ** 2 - 2 * p) for p, j in base.LIST]
    return T[:-1], V, S, a


if __name__ == "__main__":
    norms()
    compare(*symbols())
