"""Cubic corrections for two mod-four quotients and minors on the last one.

From the replay directory run OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_cubic.py.
Sage 10.9, PARI/GP 2.15.4. Rebuilds the detector operators.
The mathematical implications, including the universal value over 5, are in the note.
"""

import json
from ast import literal_eval
from itertools import product
from pathlib import Path
from subprocess import run

import numpy as np
from sage.all import (
    GF,
    QQ,
    ZZ,
    EllipticCurve,
    Integers,
    PolynomialRing,
    Qp,
    diagonal_matrix,
    identity_matrix,
    kronecker,
    matrix,
    vector,
)

import check_bianchi_four as base

GP = r"""
test(Z)={
  my(f=x^3-x-8,g=x^2-x+8,P=polcompositum(f,g)[1],M=nfinit(P));
  my(r=Mod(nfisincl(f,P)[1],P),o=Mod(nfisincl(g,P)[1],P),pi=19+2*o);
  my(u=13-6*r,v=69*r^2+149*r+255,w=-182144295+97425486*r-6122862*r^2+o*(-42619712-24236305*r+20282807*r^2));
  my(d=3*((r^2-1)/4)^2+(r^2-1)/8);
  if((r^2-16*r+30)^2+u!=d*(-5*r^2+9*r+4)^2 || norm(r-1)!=64,error("norm"));
  my(h=pi*u*(r-1),U=[2*pi*u,-w,pi*(2*o-1),h*w,h,2*u],T,p,j,e);
  for(i=1,#Z,
    p=Z[i][1];j=Z[i][2];
    my(V=select(t->j<0||idealval(M,o-j,t)>0,idealprimedec(M,p)));
    T=V[1];if(#V==2&&V[2].f>T.f,T=V[2]);
    if(T.f!=if(j<0,2,1)*if(#V==1,3,2),error("orbit"));
    print(apply(b->my(b0=b/(2*o-1)^idealval(M,b,T));
      if(nfmodpr(M,b0,T)^((p^T.f-1)/2)==1,0,1),U)));
  for(i=1,2,T=idealprimedec(M,31)[i];print([T.f,apply(b->idealval(M,b,T)%2,U)]));
  for(i=1,4,T=idealprimedec(M,431)[i];if(T.e==2,
    e=lift(nfmodpr(M,o,T))==206;
    print([e,apply(b->idealval(M,b,T)%2,U),
      apply(b->if(nfmodpr(M,b/(r+12)^idealval(M,b,T),T)^215==1,0,1),U)])));
  for(i=1,6,T=idealprimedec(M,2)[i];
    print([1-lift(nfmodpr(M,o,T)),if(idealval(M,r,T),0,odd(M,T,r)),
        apply(b->idealval(M,b,T)%2,U),apply(b->odd(M,T,b),U)]));
};
odd(M,T,b)={
  my(q=b/2^idealval(M,b,T));
  forstep(i=1,7,2,if(idealval(M,q-i,T)>=3,return(i)));
  error("dyadic residue");
};
"""


def field():
    primes = [[p, -1 if j is None else j] for p, j in base.LIST]
    proc = run(
        ["gp", "-fqs", "256M"],
        input=GP + f"test({primes})\n",
        capture_output=True,
        text=True,
        check=True,
    )
    assert not proc.stderr, proc.stderr
    rows = list(map(literal_eval, proc.stdout.splitlines()))
    assert len(rows) == 25
    assert sorted(rows[15:17]) == [[1, [0, 0, 1, 0, 0, 0]], [2, [0, 1, 1, 1, 0, 0]]]
    for e, par, bits in rows[17:19]:
        assert par == [0] * 6 and bits[:5] == [1 - e, 0, 0, e, 1 - e]
    for e, r, par, bits in rows[19:]:
        assert par == [1, 0, 0, int(r == 3), int(r == 3), 1]
        l = [0, 5, 3].index(r)
        assert [bits[i] for i in [0, 1, 2, 5]] == [
            ([7, 5, 1] if e else [1, 3, 7])[l],
            ([7, 7, 3] if e else [7, 5, 7])[l],
            5,
            [5, 7, 3][l],
        ]
    return rows[:15]


P = matrix(QQ, [[14, -357, -173], [20, 191, 113], [16, -29, -3]]) / 2
Q = matrix(QQ, [[-3955, 25041, -6686], [3420, -22168, 6067], [-1116, 7409, -2077]]) / 31
N = np.array([[[0, 1], [0, 0]], [[0, 0], [1, 0]], [[1, 1], [1, 1]]])
I = np.eye(2, dtype=int)
m = N + I
C = m[0] @ m[1] % 2


def qmul(a, b):
    return vector(
        a.base_ring(),
        [a[0] * b[0] - a[1:] * b[1:]]
        + list(a[0] * b[1:] + b[0] * a[1:] + a[1:].cross_product(b[1:])),
    )


def spin(k, r, W, j, ix):
    D = matrix(k, [[1, t, (t + t * t) / 2] for t in r])
    w = vector(k, [t * t - 1 for t in r])
    A = (
        diagonal_matrix([u * u for u in W])
        * D
        * matrix(k, P if ix else Q * P)
        * D.inverse()
    )
    L = w.column() * w.row()
    O = -A * (L - j * (identity_matrix(k, 3) - L))

    assert O * O.T == identity_matrix(k, 3) and O.det() == 1
    # lift quaternion
    a = [1 + O.trace()] + [1 + 2 * O[i, i] - O.trace() for i in range(3)]
    l = next(i for i, t in enumerate(a) if t)
    q = vector(k, [0] * 4)
    q[l] = a[l].sqrt() / 2
    for i in range(3):
        u, v = (i + 1) % 3, (i + 2) % 3
        if not l:
            q[i + 1] = (O[v, u] - O[u, v]) / (4 * q[0])
        elif i + 1 == l:
            q[0] = (O[v, u] - O[u, v]) / (4 * q[l])
        else:
            q[i + 1] = (O[i, l - 1] + O[l - 1, i]) / (4 * q[l])
    assert q * q == 1
    return q


def tr(p, ix):
    q = p * p if p == 3 else p
    rot = p in (3, 5, 19)
    k = GF(p ** (24 if rot else 8), "z")
    X = PolynomialRing(k, "X").gen()
    r = (X**3 - X - 8).roots(multiplicities=False)
    sig = [r.index(t**q) for t in r]
    M = next(
        e
        for e in [C, C @ C % 2, *m]
        if all(np.array_equal(e @ m[i] % 2, m[sig[i]] @ e % 2) for i in range(3))
    )
    B = [13 - 6 * t if ix else 69 * t * t + 149 * t + 255 for t in r]
    if not ix and p == 31:
        B = [220 * t + 1305 if not u else u for u, t in zip(B, r)]
    j = k(-1).sqrt()
    W = [u.sqrt().sqrt() for u in B]
    target = 1 if ix else (-1 if p == 31 else 31)
    if W[0] ** 2 * W[1] ** 2 * W[2] ** 2 != target:
        W[0] *= j
    assert W[0] ** 2 * W[1] ** 2 * W[2] ** 2 == target
    bits = [0] * 3
    for i, l in enumerate(sig):
        bits[l] = [j**t for t in range(4)].index(W[i] ** q / W[l])
    e = np.array(bits) % 2
    c = int(q % 4 == 3)
    assert sum(e) % 2 == 0
    v = np.einsum("i,ijk->jk", e, N) % 2
    high = np.einsum("i,ijk->jk", np.array(bits) // 2, m) % 2
    b = int(e.any())
    axis = list(e).index(0) if b else -1
    eps = 0
    if ix or p != 31:
        quat = spin(k, r, W, j, ix)
        # use same quaternion square-root choice for both sides
        lhs = vector(
            k,
            [quat[0] ** q]
            + [(-1) ** int(not rot) * quat[sig.index(i) + 1] ** q for i in range(3)],
        )
        rhs = quat
        if c:
            rhs = qmul(rhs, vector(k, [0] + [t * t - 1 for t in r]))
        if b:
            vv = vector(k, [0] * 4)
            vv[axis + 1] = -1
            rhs = qmul(vv, rhs)
        assert lhs in (rhs, -rhs)
        eps = int(lhs != rhs)
    else:
        assert not np.trace(v @ M) % 2
    L = ((b + c) * C + eps * I) % 2
    K = (v + c * I) % 2
    Z2 = (L + c * v + ix * K) % 2
    Z3 = (c * L + high + c * v + L @ v) % 2

    return np.array([np.trace(T @ M) % 2 for T in (K, Z2, Z3)])


def dyadic_radicals():
    k = Qp(2, prec=85)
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

    def decomp(x):
        l = x.polynomial().list()
        return (l[0] - l[1], l[1]) if len(l) > 1 else (l[0], K.zero())

    def f0(x):
        l = x.polynomial().list()
        return l[0] + l[1] * (1 - o) if len(l) > 1 else x

    def aut(x, h):
        a, b = decomp(x)
        if h == 0:
            return a - z * b
        return f0(a) + z * f0(b)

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

    def transfer(x):
        y = x.polynomial().list()
        return L(y[0]) + (z - 1) * y[1] if len(y) > 1 else L(y[0])

    def sign(x):
        assert x.precision_absolute() > 30
        if (x - 1).valuation() > 12:
            return 0
        if (x + 1).valuation() > 12:
            return 1
        raise ValueError([x, (x**2 - 1).valuation()])

    def bitnorm(y, h):
        R0, l, m, n = cert(y)
        b = (k(-11) / 5).sqrt()
        if ((b * g - 1) / 2 - o).valuation() < 1:
            b = -b
        assert ((b * g - 1) / 2 - o).valuation() >= 1
        return (
            aut(R0, h)
            / R0
            * ([1 / z, 1, -1][h]) ** l
            * ([1, z, 1][h]) ** m
            * ([1, b * g / eta, 1][h]) ** n
            if h != 2
            else L((-1) ** l)
        )

    def evalpad(ix):
        B = [6 * t - 13 if ix else -69 * t * t - 149 * t - 255 for t in r]
        A = [t * t - 16 * t + 30 if ix else 9 * t * t + 4 * t - 19 for t in r]
        C0 = [-5 * t * t + 9 * t + 4 if ix else 2 * t * t + 11 * t - 8 for t in r]
        b = [(1, 3), (0, 0), (0, 1)] if ix else [(0, 2), (1, 3), (0, 3)]
        W = [z**s * g**l * (n / ((-1) ** s * 5**l)).sqrt() for (s, l), n in zip(b, B)]
        # choose sign of rational square factor to be square
        for n, ((s, l), v) in enumerate(zip(b, B)):
            factor = v / ((-1) ** s * 5**l)
            assert factor.lift() % 16 == 1
            if ((W[n] / (z**s * g**l)) - 1).valuation() < 4:
                W[n] = -W[n]
        if ix:
            W[2] = -W[2]
        U = [t / z for t in W]
        assert sign(U[0] * U[1] * U[2] / (1 if ix else 31)) == 0
        D = matrix(L, [[1, t, (t + t * t) / 2] for t in r])
        w = vector(L, [t * t - 1 for t in r])
        A0 = diagonal_matrix(U) * D * matrix(L, P if ix else Q * P) * D.inverse()
        X0 = w.column() * w.row()
        O = -A0 * (X0 - z * (identity_matrix(L, 3) - X0))
        gamma = 1 + O.trace()
        pure = vector(
            L,
            [
                (O[(l + 2) % 3, (l + 1) % 3] - O[(l + 1) % 3, (l + 2) % 3]) / gamma
                for l in range(3)
            ],
        )
        for h in range(3):
            ks = [
                [(-s + 2 * int(ix and i == 2)) % 4 for i, (s, l) in enumerate(b)],
                [l for s, l in b],
                [2 * s for s, l in b],
            ][h]
            f = 0
            for i in range(3):
                q = A[i] + W[i]
                ratio = bitnorm(q, h)
                if ks[i] % 2:
                    ratio *= q / (C0[i] * transfer(Ds[i]))
                f ^= sign(ratio)
            ref = [(w + pure.cross_product(w))[1 - ix], pure[ix], 1][h]
            eps = sign(bitnorm(gamma, h) / ref)
            assert (ks, f, eps) == EXPECTED[ix][h]

    EXPECTED = [
        [([0, 3, 0], 0, 0), ([2, 3, 3], 0, 1), ([0, 2, 0], 0, 0)],
        [([3, 0, 2], 0, 1), ([3, 0, 1], 1, 0), ([2, 0, 0], 1, 0)],
    ]
    evalpad(0)
    evalpad(1)


Z = Integers(4)


def derivative_x(p):
    """Trace of the fourth-root cocycle times arithmetic Frobenius, before w."""
    q = p * p if p == 3 else p
    rotation = p in (3, 5, 19)
    k = GF(p ** (24 if rotation else 8), "z")
    X = PolynomialRing(k, "X").gen()
    r = (X**3 - X - 8).roots(multiplicities=False)
    assert len(r) == 3
    a = [(t * t - 1) / 4 for t in r]
    E = EllipticCurve(k, [0, 1 / k(4), 0, 0, -1])

    def half(i):
        s = a[i]
        u = (s - a[(i + 1) % 3]).sqrt()
        v = (s - a[(i + 2) % 3]).sqrt()
        return E(s + u * v, u * v * (u + v))

    P, Q = half(0), half(1)
    co = {i * P + j * Q: vector(Z, [i, j]) for i, j in product(range(4), repeat=2)}
    assert len(co) == 16
    M = matrix(Z, [co[E(T[0] ** q, T[1] ** q)] for T in (P, Q)]).transpose()
    assert M.det() == Z(q) and int(M.trace()) % 2 == int(rotation)
    J = matrix(Z, [[0, 1], [-1, 0]])
    U = [P, Q, P + Q]
    assert all(2 * T == E(s, 0) for T, s in zip(U, a))
    N = [co[T].column() * co[T].row() * J for T in U]
    D = [T[0] - s for T, s in zip(U, a)]
    assert all(d * d == 3 * s * s + s / 2 for d, s in zip(D, a))
    A = [t * t - 16 * t + 30 for t in r]
    C = [-5 * t * t + 9 * t + 4 for t in r]
    B = [-13 + 6 * t for t in r]
    W = [v.sqrt().sqrt() for v in B]
    j = P.weil_pairing(Q, 4)
    assert j * j == -1
    R = matrix(Z, 2, 2)
    # Store one choice per index. Two calls to sqrt can give opposite roots.
    H = [(A[i] + W[i] ** 2).sqrt() for i in range(3)] if rotation else []
    for i in range(3):
        l = r.index(r[i] ** q)
        m = [j**n for n in range(4)].index(W[i] ** q / W[l])
        R += m * N[l]
        if rotation:
            dst = H[l] if m % 2 == 0 else C[l] * D[l] / H[l]
            assert H[i] ** q in (dst, -dst)
            if H[i] ** q != dst:
                R += 2 * matrix.identity(Z, 2)
    return int((R * M).trace())


def isometry():
    A = matrix(QQ, [[3, 0, 1], [0, 2, 13], [1, 13, 13]])
    U = matrix(QQ, [[39, -12, -65], [-12, -118, 91], [-65, 91, 67]])
    d = vector(QQ, [-1, -1, 2])
    assert (
        d * A * d == 1
        and P.det() == 1
        and P.T * U * P == 2 * A * d.column() * d.row() * A - A
    )
    # Compute the two twisted trace forms directly.
    X = PolynomialRing(QQ, "x").gen()
    K = X.parent().quotient(X**3 - X - 8)
    r = K.gen()
    D = [K.one(), r, (r + r * r) / 2]

    def form(b):
        return matrix(QQ, [[(b * s * t).matrix().trace() for s in D] for t in D])

    assert form(1) == A and form(13 - 6 * r) == U and Q.det() == 1 / QQ(31)
    assert Q.T * form(69 * r * r + 149 * r + 255) * Q == U
    # Local calculation of the quaternion sign at 431.
    k = GF(431**2, "j")
    z = k(-1).sqrt()
    t = next(a for a in range(24, 431**2, 431) if (a**3 - a - 8) % (431**2) == 0)
    d1 = vector(QQ, [1, t, (t + t * t) / 2])
    d2 = vector(QQ, [3, 0, 1]) - d1
    for ix in [0, 1]:
        R = P if ix else Q * P

        def coeff(t, R=R):
            l = vector(K, D)
            f = (l * R * d) * (l * d)
            g = l * R * A.inverse() * l - f
            return -k(f.lift()(t)) + z * k(g.lift()(t))

        def off(x, y, R=R):
            return z * k(x * R * A.inverse() * y) - (1 + z) * k((x * R * d) * (y * d))

        b, n = (85, 1) if ix else (214, 31)
        root = k(n) / b
        h = k(b).sqrt()
        if h**215 != z * root**215:
            h = -h
        assert h**215 == z * root**215
        gamma = 1 + root * coeff(24) + 2 * h * coeff(-12)
        diff = root * off(d1, d2) - h * off(d2, d1)
        assert gamma and gamma**215 == 144 + 143 * diff / gamma
        assert k(-b) == k(366 if ix else 367) ** 2
        assert pow(366 if ix else 367, 215, 431) == (1 if ix else 430)
        assert pow(2 * ((222 + 357 * 108) if ix else (89 + 115 * 108)), 215, 431) == (
            430 if ix else 1
        )


# Indices are bit masks in the order ab, ax, ay, a(beta_1-1).
COLS = {
    10: "100000 200030 031311 232302 000100 020220 022000 000000 000000 002003 000200",
    12: "100000 200030 013311 212303 000100 002000 002000 000000 000001 000001 000020",
    8: "100000 000030 211312 210302 000100 002221",
}


def compare(ops, orders, traces):
    U = base.Ring(ops, orders, 7, [0, 8, 9, 10])
    coord, _, ex, basis = base.ext(U, U.close(U.el)[0], U.el)
    data = json.loads(
        (Path(__file__).parent.parent / "data/bianchi-marks/minus31.json").read_text()
    )
    assert ex.tolist() == data["exponents"]
    prods = np.array([coord((q // (U.mod // U.m)) @ basis) for q in basis])
    assert prods.tolist() == data["products"]
    op = coord(U.emb(U.A))
    assert op.tolist() == data["operators"]
    D = coord(U.emb(traces))
    beta = coord(U.emb(U.root()[0]))
    unit = coord(U.emb(U.I))[0]
    assert unit.tolist() == data["unit"]
    mod = 1 << np.minimum(2, ex)

    def mul(v, w):
        return np.einsum("i,j,ijk->k", v % mod, w % mod, prods) % mod

    b = op[0] - unit
    f, X, y = op[8:11]
    den = unit + mul(f, X)
    inv = unit
    for _ in range(31):
        inv = mul(inv, den)
    assert np.array_equal(mul(inv, den), unit)
    a = mul(mul(f, unit + y), inv) - unit
    x = mul(unit + a, X)
    bits = field()
    E = EllipticCurve([1, 0, 0, 0, -1])
    # Last quotient: match modulo 2x^2 only.
    for mask, columns in COLS.items():
        J = np.array(
            [list(map(int, t)) for t in columns.split()]
            + [[0] * 6] * (18 - len(columns.split()))
        )
        assert not (J * (1 << ex[:, None]) % 4).any()
        ix = int(mask == 12)
        last = mask == 8
        t = x if ix else y
        s = mul(t, t)
        lastcol = mul(x, x) if last else mul(a, y if ix else x)
        basis = np.array([unit, a, x, y, op[1] - unit * (3 if last else 1), lastcol])
        assert np.array_equal(basis @ J % 4, np.eye(6))
        tab = np.einsum("ai,bj,ijk->abk", basis, basis, prods) @ J % 4
        assert np.array_equal(prods @ J % 4, np.einsum("ia,jb,abk->ijk", J, J, tab) % 4)
        for k, z in enumerate([b, x, y, beta[0] - unit]):
            assert np.array_equal(
                2 * mul(a, z) @ J % 4, [0] * 5 + [2 * (mask >> k & 1)]
            )
        assert not (mul(x, y) @ J % 4).any()
        if not last:
            assert (
                not (2 * s @ J % 4).any()
                and not (mul(y if ix else x, y if ix else x) @ J % 4).any()
            )
            assert np.array_equal(mul(s, t) @ J % 4, [0] * 5 + [2])
        cut = np.array([4] * 5 + [2 if last else 4])
        for (p, l), row, (dx, dy, r, c0, c1, dx0) in zip(base.LIST, D, bits):
            ap = int(E.ap(p))
            if l is None:
                ap = ap * ap - 2 * p
            lam = int(p % 4 == 3 and l is not None)
            twist = int(
                kronecker(
                    -2 if ix or last else (-2 * (19 + 2 * l) if l is not None else 431),
                    p,
                )
                == -1
            )
            if l is None:
                twist = int(not (ix or last))
            S = mul(unit + lam * a, unit + 2 * twist * a)
            v = (
                ap * unit
                + (derivative_x(p) + 2 * (dx0 if last else dx)) * x
                + (base.derivative(p) + 2 * dy) * y
            )
            for mode in [0, 1] if last else [ix]:
                first, second, third = tr(p, mode)
                if not mode:
                    # The scalar twist acts on all Frobenii, including transpositions.
                    hbit = (
                        int(kronecker((19 + 2 * l) * (2 * l - 1), p) == -1)
                        if l is not None and p != 31
                        else r
                    )
                    second += hbit * (ap % 2)
                    third += hbit * first
                q = x if mode else y
                v = v + second * mul(q, q)
                if not last:
                    v = v + (third + (c1 if mode else c0)) * mul(s, t)
            assert not ((mul(S, v) - row) @ J % cut).any(), (mask, p, l)
        for e in [0, 1]:
            if not last:
                xbit = e
                ybit = 1
                abit = 1 if ix else 1 - e
                mbit = 1 - e if ix else e
                V = unit + 2 * x * xbit + 2 * y * ybit + s + mul(s, t) * (1 + mbit)
                sign = -mul(mul(unit + a, unit + 2 * a * abit), V)
                assert not ((sign + op[12 - e]) @ J % 4).any()

            def mat(v, B=I):
                return B[:, :, None] * v

            def prod(V, W):
                return np.einsum("abi,bcj,ijk->ack", V % mod, W % mod, prods) % mod

            def adj(A):
                return (
                    A[::-1, ::-1].transpose(1, 0, 2)
                    * np.array([[1, -1], [-1, 1]])[:, :, None]
                )

            N3 = np.array([[-1, 1], [-1, 1]])
            Hx = 3 * N[0] + 2 * N3
            Hy = -3 * N[1]
            Gx = 3 * N[0] + N3 + 2 * I
            Gy = 2 * N[0] - 3 * N[1] + 3 * N3
            Xbits = [5, 7, 3] if last else ([7, 5, 1] if e else [1, 3, 7])
            Ybits = [7, 7, 3] if e else [7, 5, 7]
            for R, odd in [(Hx, Xbits), (Hy, Ybits), (Gx, Xbits), (Gy, Ybits)]:
                for i, n in enumerate(odd):
                    if n in ((3, 7) if R is Hx or R is Hy else (3, 5)):
                        R += 2 * N[i]
            H0 = mat(unit) + mat(x, Hx) + mat(y, Hy)
            G0 = mat(unit) + mat(x, Gx) + mat(y, Gy)
            for mode in [0, 1] if last else [ix]:
                q = x if mode else y
                H0 += mat(mul(q, q), mode * I + m[1 - mode] + mode * N[0])
                G0 += mat(mul(q, q), C + mode * m[1])
            H = prod(
                prod(
                    mat(mul(unit + a, unit + 2 * a * (1 if ix or last else 1 - e))), H0
                ),
                mat(unit, np.diag([-1, 1])),
            ) - mat(unit)
            G = prod(mat(unit + 2 * a * int(not (ix or last))), G0)
            B = G - mat(beta[1 - e])
            assert not (
                np.vstack([prod(adj(H), H), prod(adj(B), B), prod(adj(H), B)]) @ J % 4
            ).any()
            assert not (
                mul(beta[1 - e], beta[1 - e]) @ J % 2 - np.array([1, 0, 0, 0, 0, 0])
            ).any()
            if not last:
                over5 = (
                    mat(unit + 2 * a)
                    + mat(2 * x, N[0])
                    + mat(2 * y, N[1])
                    + mat(mul(s, t), m[1 - ix] + N[2])
                )
                assert not ((over5 - mat(unit) - 2 * H) @ J % 4).any()
        print(
            "Functional",
            mask,
            "minors at both places and",
            "lower traces" if last else "all absolute tests",
            "passed",
        )


if __name__ == "__main__":
    isometry()
    dyadic_radicals()
    compare(*base.symbols())
