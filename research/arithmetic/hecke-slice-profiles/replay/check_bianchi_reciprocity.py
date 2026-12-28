"""Last line of the level-431 Bianchi comparison at discriminant -31.

Use OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_reciprocity.py.
Requires Sage 10.9, GP 2.15.4, and the check_bianchi_31 build dependencies.
See HECKE_BIANCHI_RECIPROCITY.md for group laws, frames and local arguments.
"""

import json
from ast import literal_eval
from itertools import product
from math import prod
from pathlib import Path
from subprocess import run

import check_bianchi_cubic as cub
import check_bianchi_layers as layers
import numpy as np
from check_bianchi_cubic import C, I, N, base, qmul
from sage.all import (
    GF,
    ZZ,
    EllipticCurve,
    PolynomialRing,
    Qp,
    kronecker,
    matrix,
    vector,
)

DATA = Path(__file__).resolve().parent.parent / "data/bianchi-marks"
HH, JJ = json.loads((DATA / "reciprocity.json").read_text())
ROTATIONS = [
    (5, 2),
    (5, 4),
    (19, 14),
    (19, 6),
    (59, 49),
    (59, 11),
    (97, 78),
    (97, 20),
    (149, 39),
    (149, 111),
    (163, 68),
    (163, 96),
    (173, 42),
    (283, 48),
]
SWAPS = [q for q in base.LIST if q[0] not in (3, 5, 19)]
Ns = np.array([[[0, 1], [0, 0]], [[0, 0], [-1, 0]], [[-1, 1], [-1, 1]]])


def symbols():
    b = base.b
    orig = b.ops[:]
    try:
        b.ops.extend(q for q in SWAPS + ROTATIONS if q not in b.ops)
        ops, orders = b.run31()
        A = np.vstack([ops[: len(orig)], ops[-2:]])
        D = ops[[b.ops.index(q) for q in SWAPS + ROTATIONS]]
    finally:
        b.ops[:] = orig
    U = base.Ring(A, orders, 7, [0, 8, 9, 10])
    coord, _, ex, basis = base.ext(U, U.close(U.el)[0], U.el)
    J = np.array([list(map(int, t)) for t in cub.COLS[8].split()] + [[0] * 6] * 12)
    table = json.loads((DATA / "minus31.json").read_text())
    assert ex.tolist() == table["exponents"]
    assert [coord((q // (U.mod // U.m)) @ basis).tolist() for q in basis] == table[
        "products"
    ]
    assert coord(U.emb(A)).tolist() == table["operators"]
    assert (coord(U.emb(A)) @ J % 4)[-2:].tolist() == [[1, 3, 2, 0, 2, 0]] * 2
    return coord(U.emb(D)) @ J % 4


GP = r"""
test(P,Q)={
  my(G=x^4-30*x^2-248*x-1883,H=polredabs(polcompositum(G,x^2+31)[1]),B=bnfinit(H,1));
  my(J=polredbest(polcompositum(H,x^3-x-8)[1]),A=nfinit(J));
  my(a=Mod(nfisincl(G,H)[1],H),o0=Mod(nfisincl(x^2-x+8,H)[1],H));
  my(r=Mod(nfisincl(x^3-x-8,J)[1],J),e=Mod(nfisincl(H,J)[1],J),t=subst(lift(a),x,e),o=subst(lift(o0),x,e));
  my(u=13-6*r,v=69*r^2+149*r+255,d=u*v,z=(t^2+2*d-15)/(2*t+62/d));
  my(w=-182144295+97425486*r-6122862*r^2+o*(-42619712-24236305*r+20282807*r^2));
  my(T=concat(apply(p->idealprimedec(B,p),[2,431,31])),S=idealprimedec(A,31));
  if(poldegree(H)!=8||poldegree(J)!=24||#T!=11||!bnfcertify(B)||bnfsunit(B,T)[5][1]!=1,error("field"));
  my(R=vector(8,i,a^((i-1)%4)*o0^((i-1)\4)),L=vector(24,i,subst(lift(R[1+(i-1)%8]),x,e)*r^((i-1)\8)));
  my(M=matrix(24,24,i,j,polcoef(lift(L[j]),i-1)));
  my(Y=M^-1*Colrev(lift(z*(453*r^2+619*r+838)/31),24),ga=1+R*(3*Y[1..8]+2*Y[17..24]));
  my(rho=ga*(19+2*o0)*(2*o0-1),ell=-2*z*w);
  my(U=apply(b->R*(b[2..9]~/b[1]),P),V=apply(b->L*(b[2..25]~/b[1]),Q));
  if(z^2!=d||U[1]^2-431*U[2]^2!=rho||V[1]^2-u*V[2]^2!=ell,error("norm"));
  my(smooth=b->#setminus(Set(factor(b)[,1]),[2,31,431])==0);
  for(i=1,#U,if(!smooth(denominator(nfalgtobasis(B,U[i])))||(i>2&&!smooth(norm(U[i]))),error("H support")));
  for(i=1,2,if(!smooth(denominator(nfalgtobasis(A,V[i]))),error("J support")));
  if(!smooth(norm(ell))||!smooth(norm(rho)/26959^4),error("support"));
  print(apply(h->[h.f,idealval(B,rho,h),idealval(B,U[1],h),idealval(B,U[2],h)],idealprimedec(B,26959)));
  my(h=idealprimedec(B,31)[1]);
  print([h.f,idealval(B,rho,h),apply(b->idealval(B,b,h),U)]);
  print(apply(h->[h.f,idealval(A,ell,h),idealval(A,V[1],h),idealval(A,V[2],h)],S))
};
"""


def gp(code):
    p = run(
        ["gp", "-fqs", "1024M"], input=code, capture_output=True, check=True, text=True
    )
    assert not p.stderr, p.stderr
    return list(map(literal_eval, p.stdout.splitlines()))


def certificates():
    other, h, j = gp(GP + f"test({HH},{JJ})\n")
    assert sorted(other) == [[1, 0, 0, 0]] * 2 + [[1, 2, 1, 1]] * 2 + [[2, 0, 0, 0]] * 2
    assert h == [4, 0, [-1, -1] + [0] * 14 + [1]]
    assert sorted(j) == [[4, 0, 0, 0], [4, 2, 1, 1], [4, 2, 1, 1]]
    print("Both norms, support and octic S-class group verified.")


def setup(p, rotation=False):
    k = GF(p ** (24 if rotation else 8), "z")
    T = PolynomialRing(k, "T").gen()
    r = (T**3 - T - 8).roots(multiplicities=False)
    r.sort(key=lambda t: int(t**p != t))
    assert [r.index(t**p) for t in r] in (
        [[1, 2, 0], [2, 0, 1]] if rotation else [[0, 2, 1]]
    )
    a = [(t * t - 1) / 4 for t in r]
    E = EllipticCurve(k, [0, 1 / k(4), 0, 0, -1])

    def half(i):
        s = a[i]
        u = (s - a[(i + 1) % 3]).sqrt()
        v = (s - a[(i + 2) % 3]).sqrt()
        return E(s + u * v, u * v * (u + v))

    P, Q = half(0), half(1)
    co = {i * P + j * Q: [i, j] for i, j in product(range(4), repeat=2)}
    M = np.array([co[E(t[0] ** p, t[1] ** p)] for t in (P, Q)]).T
    j = P.weil_pairing(Q, 4)
    D = [T[0] - s for T, s in zip([P, Q, P + Q], a)]
    assert (
        len(co) == 16
        and j * j == -1
        and all(D[i] ** 2 == 3 * s * s + s / 2 for i, s in enumerate(a))
    )
    return k, r, M, j, D


def trans(p, l):
    k, r, M, j, D = setup(p)
    c = int(p % 4 == 3)
    sig = [0, 2, 1]
    result = 0
    for ix in [0, 1]:
        B = [13 - 6 * t if ix else 69 * t * t + 149 * t + 255 for t in r]
        if not ix and p == 31:
            B = [t0 if t0 else 220 * t + 1305 for t0, t in zip(B, r)]
        W = [(-b).sqrt().sqrt() for b in B]
        n = 1 if ix else (-1 if p == 31 else 31)
        if W[0] ** 2 * W[1] ** 2 * W[2] ** 2 != -j * n:
            W[0] *= j
        U = [w**2 / j for w in W]
        assert U[0] * U[1] * U[2] == n
        kk = np.array(
            [
                [j**t for t in range(4)].index(W[i] ** p / W[v])
                for v, i in enumerate(sig)
            ]
        )
        A = [t * t - 16 * t + 30 if ix else 9 * t * t + 4 * t - 19 for t in r]
        C0 = [-5 * t * t + 9 * t + 4 if ix else 2 * t * t + 11 * t - 8 for t in r]
        H = [(a + w**2).sqrt() for a, w in zip(A, W)]
        ff = []
        for v, i in enumerate(sig):
            if p == 31 and not ix and v:
                # A is a nonsquare on the degree-two residue field.
                assert kk[v] % 2 == 0 and A[v] ** 480 == -1
                ff.append(int(v == 1))
                continue
            dst = H[v] if kk[v] % 2 == 0 else C0[v] * D[v] / H[v]
            assert H[i] ** p in (dst, -dst)
            ff.append(int(H[i] ** p != dst))
        h = [
            2 * b
            if ix
            else 182144295
            - 97425486 * t
            + 6122862 * t * t
            - l * (-42619712 - 24236305 * t + 20282807 * t * t)
            for b, t in zip(B, r)
        ]
        if p == 31 and not ix:
            # The bit of -w/delta on this orbit is zero (checked below).
            h[1:] = [k(1), k(1)]
        L = [b.sqrt() for b in h]
        theta = np.array([int(L[i] ** p != L[v]) for v, i in enumerate(sig)])
        X = np.einsum("i,ijk->jk", kk, Ns)
        first = X + 2 * (sum(ff) * I + np.einsum("i,ijk->jk", theta, Ns))
        cross = sum(
            kk[i] * kk[t] * (Ns[i] @ Ns[t]) for i in range(3) for t in range(i + 1, 3)
        )
        second = cross + (first - X) @ X
        qbit = (kk[0] // 2 + ff[1] + ff[2]) % 2
        if p != 31:
            quat = cub.spin(k, r, [u.sqrt() for u in U], j, ix)
            lhs = vector(k, [quat[0] ** p] + [-(quat[i + 1] ** p) for i in sig])
            rhs = quat
            if c:
                rhs = qmul(rhs, vector(k, [0] + [t * t - 1 for t in r]))
            e = (kk + c) % 2
            V = np.einsum("i,ijk->jk", e, N) % 2
            if e.any():
                vv = vector(k, [0] * 4)
                vv[list(e).index(0) + 1] = -1
                rhs = qmul(vv, rhs)
            assert lhs in (rhs, -rhs)
            eps = int(lhs != rhs)
            twist = 0 if ix else int(kronecker((19 + 2 * l) * (2 * l - 1), p) == -1)
            B2 = ((int(e.any()) + c) * C + (eps + twist) * I + c * V + X) % 2
            parity = (B2 - cross) % 2
            assert np.array_equal(parity, parity[0, 0] * I)
            second += parity[0, 0] * Ns.sum(0)
        else:
            assert np.trace(Ns.sum(0) @ M) % 4 == 0
        second += 2 * qbit * Ns[1]
        if not ix:
            second -= first
        result += (1 if ix else -1) * np.trace(second @ M)

    return int(result % 4)


def projective(data):
    # -w/delta on the exchanged orbit at 31.
    assert cub.field()[-1][1] == 0
    diff = []
    for (p, l), row in zip(SWAPS, data):
        n = (row - trans(p, l)) % 4
        assert n in (0, 2)
        diff.append(int(n // 2))
    print("Fixed-index readings including 31", diff)
    assert diff == [0, 1, 0, 1, 1, 0, 0, 1, 0, 0]
    # Remove chi_{-1} and read on the exchanged orbit. The norm is trivial.
    bits = [
        (diff[SWAPS.index(q)] ^ int(q[0] % 4 == 3)) if q in SWAPS else 0
        for q in base.LIST[:-1]
    ]
    primes = [[p, -1 if j is None else j] for p, j in base.LIST]
    rows = matrix(GF(2), gp(layers.GP + f"localrows({primes})\n"))[:, :15]
    A, L = rows[:14], rows[14:]
    assert A.rank() == 14
    change = A.solve_left(L)
    assert change * A == L and change.rank() == 13
    local = list(change * vector(GF(2), bits))
    assert local == [0, 1, 1, 1, 0, 0, 1] + [0] * 6
    assert int(local[2]) ^ 1 == diff[-1]
    # Inertia at 31, then tame traces, quotient row on Frobenius, and both dyadic triples.
    assert local[:2] == [0, 1]
    for e, i in [(1, 3), (0, 5)]:
        assert local[i] == e and local[i + 1] == 1 - e
    print("Projective local readings", local)


def val(h, t, o, r=None):
    R = t.parent()
    return (
        sum(
            R(a)
            * t ** (i % 4)
            * o ** (i // 4 % 2)
            * (r ** (i // 8) if r is not None else 1)
            for i, a in enumerate(h[1:])
        )
        / h[0]
    )


def fr(p, l):
    k, r, M, j, D = setup(p, True)
    sig = [r.index(t**p) for t in r]

    def cyc(b, n):
        U = [b[0].sqrt(), 0, 0]
        U[sig[0]] = U[0] ** p
        U[sig[sig[0]]] = U[0] ** (p * p)
        if U[0] * U[1] * U[2] != n:
            U = [-x for x in U]
        assert U[0] * U[1] * U[2] == n
        assert all(U[i] ** 2 == b[i] and U[i] ** p == U[sig[i]] for i in range(3))
        return U

    u = [13 - 6 * t for t in r]
    v = [69 * t * t + 149 * t + 255 for t in r]
    U, V = cyc(u, 1), cyc(v, 31)
    z = [a * b for a, b in zip(U, V)]
    t = sum(z)
    o = k(l)
    w = [
        -182144295
        + 97425486 * b
        - 6122862 * b * b
        + o * (-42619712 - 24236305 * b + 20282807 * b * b)
        for b in r
    ]
    g = 1 + sum((453 * b * b + 619 * b + 838) * d / 31 for b, d in zip(r, z))
    R = g * (19 + 2 * o) * (2 * o - 1)
    H = [val(h, t, o) for h in HH]
    assert H[0] ** 2 - 431 * H[1] ** 2 == R
    assert all(a and a**p == a for a in H[2:])
    A, B = [val(h, t, o, r[0]) for h in JJ]
    assert A * A - u[0] * B * B == -2 * z[0] * w[0]
    F = int((A + B * U[0]) ** ((p**3 - 1) // 2) != 1)
    assert R and A + B * U[0] and (4 * D[0] * D[1] * D[2]) ** 2 == 431
    q = R.sqrt().sqrt()
    k0 = [j**i for i in range(4)].index(q**p / q)
    s = 4 * D[0] * D[1] * D[2]
    root = (H[0] + s * H[1]).sqrt()
    b = int(s**p != s)
    target = q * q / root if b else root
    assert root**p in (target, -target)
    f = int(root**p != target)
    Z = (k0 + 2 * (F + f + b * (k0 % 2))) % 4

    def deriv(ix):
        a = [t * t - 16 * t + 30 if ix else 9 * t * t + 4 * t - 19 for t in r]
        c = [-5 * t * t + 9 * t + 4 if ix else 2 * t * t + 11 * t - 8 for t in r]
        W = [(j * h).sqrt() for h in (U if ix else V)]
        H = [(b + y * y).sqrt() for b, y in zip(a, W)]
        R = 0 * I
        for i, k1 in enumerate(sig):
            k0 = [j**i for i in range(4)].index(W[i] ** p / W[k1])
            dst = c[k1] * D[k1] / H[k1] if k0 % 2 else H[k1]
            assert H[i] ** p in [dst, -dst]
            R = R + k0 * Ns[k1] + 2 * int(H[i] ** p != dst) * I
        bit = int((2 * u[0] if ix else -w[0]) ** ((p**3 - 1) // 2) != 1)
        return (np.trace(R @ M) + 2 * bit) % 4

    X, Y = deriv(1), deriv(0)
    c = int(p % 4 == 3)
    ans = (Y - c * (Y - X) + Z * np.trace(Ns.sum(0) @ M)) % 4
    return [int(h ** ((p - 1) // 2) != 1) for h in H[2:]], int(ans), int(X), int(Y), Z


def scalar(data):
    values = [fr(*q) for q in ROTATIONS]
    L = matrix(GF(2), [q[0] for q in values])
    assert L.rank() == 14
    bits = []
    for (p, l), q, T in zip(ROTATIONS, values, data):
        # T is already untwisted.
        h = int(T[4] // 2)
        assert (
            T[4] == 2 * h
            and (T[2] - 2 * h - q[2]) % 4 == 0
            and (T[3] - 2 * h - q[3]) % 4 == 0
        )
        assert (T[5] - q[1]) % 2 == 0
        bits.append(int((T[5] - q[1]) % 4 // 2))
    assert bits == [0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 0]
    sol = vector(GF(2), [int(i) for i in "000101111110011"])
    assert L * sol == vector(GF(2), bits)
    assert sol[-1] == 1  # cancels the 431-norm contribution on 31 inertia
    print("Rotation rank", L.rank(), "scalar correction", sol)
    return list(map(int, sol)), L


def dy(sol):
    k = Qp(2, prec=180)
    X = PolynomialRing(k, "X").gen()
    r = sorted(
        (X**3 - X - 8).roots(multiplicities=False),
        key=lambda t: [0, 5, 3].index(t.lift() % 8),
    )
    assert len(r) == 3 and len((X * X - X + 8).roots()) == 2
    K = k.extension(X**2 - X - 1, names="o")
    o = K.gen()
    g = 2 * o - 1
    T = PolynomialRing(K, "T").gen()
    L = K.extension(T**2 + 2 * T + 2, names="z")
    z = L.gen() + 1

    def rt(y):
        l = y.polynomial().list()
        a, b = (l[0] - l[1], l[1]) if len(l) > 1 else (l[0], K.zero())
        n = a * a + b * b
        if not n.is_square():
            return
        for t in [n.sqrt(), -n.sqrt()]:
            q = (a + t) / 2
            if q and q.is_square():
                u = q.sqrt()
                return u + z * b / (2 * u)
        if not b and (-a).is_square():
            return z * (-a).sqrt()

    eta = 1 + 4 * o

    def bit(y):
        for l, m, n in product(range(2), repeat=3):
            y1 = y / (z**l * g**m * eta**n)
            b = rt(y1)
            if b is not None:
                assert (
                    b * b / y1 - 1
                ).valuation() > 50 and y1.precision_relative() > 60
                return l
        raise ValueError("unrecognised squareclass")

    def sq(ix):
        B = [6 * t - 13 if ix else -69 * t * t - 149 * t - 255 for t in r]
        b = [(1, 3), (0, 0), (0, 1)] if ix else [(0, 2), (1, 3), (0, 3)]
        W = [z**s * g**l * (n / ((-1) ** s * 5**l)).sqrt() for (s, l), n in zip(b, B)]
        for n, ((s, l), v) in enumerate(zip(b, B)):
            if (W[n] / (z**s * g**l) - 1).valuation() < 4:
                W[n] = -W[n]
        if ix:
            W[2] = -W[2]
        A = [t * t - 16 * t + 30 if ix else 9 * t * t + 4 * t - 19 for t in r]
        ff = [bit(a + b) for a, b in zip(A, W)]
        assert ff == [1, 1, ix]
        return [v / z for v in W]

    U, V = sq(1), sq(0)
    zz = [a * b for a, b in zip(U, V)]
    t = sum(zz)
    ga = 1 + sum((453 * b * b + 619 * b + 838) * d / 31 for b, d in zip(r, zz))
    dy_rows = {}
    for l in (X * X - X + 8).roots(multiplicities=False):
        R = ga * (19 + 2 * l) * (2 * l - 1)
        H = [val(h, t, l) for h in HH]
        F = L.one()
        for b, ui in zip(r, U):
            A, B = [val(h, t, l, b) for h in JJ]
            w = (
                -182144295
                + 97425486 * b
                - 6122862 * b * b
                + l * (-42619712 - 24236305 * b + 20282807 * b * b)
            )
            assert (A * A - B * B * ui * ui + 2 * w * zz[r.index(b)]).valuation() > 100
            F *= A + B * ui
        root = rt(R)
        assert (H[0] ** 2 - 431 * H[1] ** 2 - R).valuation() > 100
        assert root is not None
        assert (root**2 / R - 1).valuation() > 100

        h0 = H[0] + H[1] * z * k(-431).sqrt()
        h1 = prod(a ** int(b) for a, b in zip(H[2:], sol))
        assert bit(root * h0 * F * h1) == 1
        # For the dual rows extend the three known bits by assigning
        # zero to the first S-unit of odd valuation. In the actual
        # product this extra bit cancels (direct check immediately above).
        unit = next(h for h in H[2:] if h.valuation() % 2)

        def extension(h, unit=unit):
            return bit(h / unit ** int(h.valuation() % 2))

        dy_rows[int(l.lift() % 2)] = [extension(h) for h in H[2:]]
        assert extension(root * h0 * F) == l.lift() % 2
        print("Dyadic scalar over 5, o mod 2 =", l.lift() % 2, "passed")

    return [dy_rows[0], dy_rows[1]]


def level(sol):
    p = 431
    k = Qp(p, prec=70)
    X = PolynomialRing(k, "X").gen()
    r = (X**3 - X - 8).roots(multiplicities=False)[0]
    u = 13 - 6 * r
    v = 69 * r * r + 149 * r + 255
    a = u.sqrt()
    if int(a.residue()) != pow(85, -1, p):
        a = -a
    z = (u * v).sqrt()
    if int(z.residue()) != 31 * pow(85 * 214, -1, p) % p:
        z = -z
    b = (15 - z * z + 62 / z).sqrt()
    if int(b.residue()) != (-2 * 366 * 367) % p:
        b = -b
    t = z + b

    def bit(h):
        n = h.valuation()
        assert h.precision_relative() > 10
        return int(kronecker(ZZ((h / (-431) ** n).residue()), 431) == -1)

    assert len((X * X - X + 8).roots()) == 2
    assert [pow(x, 215, 431) for x in (366, 367, 85, 214)] == [1, 430, 430, 430]
    level_rows = {}
    for o in (X * X - X + 8).roots(multiplicities=False):
        assert (val(HH[0], t, o) ** 2 - 431 * val(HH[1], t, o) ** 2).valuation() == int(
            o.residue() == 206
        )
        A, B = [val(h, t, o, r) for h in JJ]
        eta = A + B * a
        units = [val(h, t, o) for h in HH[2:]]
        c = sum(bit(q) * int(i) for q, i in zip(units, sol)) % 2
        assert t.residue() == 413 and eta.valuation() == 0 and bit(eta) == 0
        level_rows[int(o.residue())] = [bit(q) for q in units]
        assert c == int(o.residue() == 226)
        print("Level scalar at", o.residue(), "passed")

    return [level_rows[206], level_rows[226]]


def check(T):
    assert T.shape == (len(SWAPS) + len(ROTATIONS), 6)
    T = T.copy()
    for (p, _), v in zip(SWAPS + ROTATIONS, T):
        # Remove (1+a)^c(1+2a chi_{-2}) in the six-dimensional basis.
        if p % 4 == 3:
            v[:] = (
                v
                + np.array(
                    [
                        0,
                        v[0] + 2 * v[1],
                        2 * v[2] + 2 * v[4],
                        0,
                        0,
                        2 * v[3] + 3 * v[4] + 2 * v[5],
                    ]
                )
            ) % 4
        if kronecker(-2, p) == -1:
            v[1] = (v[1] + 2 * v[0]) % 4
            v[5] = (v[5] + 2 * v[4]) % 4
        assert v[1] == 0
    projective(T[: len(SWAPS), 5])
    sol, L = scalar(T[len(SWAPS) :])
    local = matrix(GF(2), [[0] * 14 + [1]] + level(sol) + dy(sol))
    dual = L.solve_left(local)
    assert dual * L == local
    assert ["".join(map(str, row)) for row in dual] == [
        "10010101110111",
        "10001011011011",
        "10111000101011",
        "11001111010000",
        "11001111100000",
    ]
    assert list(local * vector(GF(2), sol)) == [1, 0, 1, 1, 0]
    print("Five dual relations and scalar evaluations passed.")


if __name__ == "__main__":
    certificates()
    cub.isometry()
    cub.dyadic_radicals()
    check(symbols())
