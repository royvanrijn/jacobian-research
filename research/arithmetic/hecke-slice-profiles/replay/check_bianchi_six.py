"""Scalar reciprocity for the length-six quotient at discriminant -31.

Use OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_six.py
with Sage 10.9, PARI/GP 2.15.4 and the symbol build of check_bianchi_31.
See HECKE_BIANCHI_SIX.md for the signed cocycles and local normalisations.
"""

import json
from itertools import product
from math import prod

import numpy as np
from check_bianchi_eight import DUAL
from check_bianchi_reciprocity import DATA, I, Ns, base, gp, val
from sage.all import GF, ZZ, EllipticCurve, PolynomialRing, Qp, matrix, vector

BE, UN, CN, BB = json.loads((DATA / "six.json").read_text())
XI = [0] * 5 + [1] + [0] * 6 + [1]
ROWS = [
    (3, None),
    (5, 2),
    (5, 4),
    (11, None),
    (19, 14),
    (19, 6),
    (59, 49),
    (59, 11),
    (97, 78),
    (97, 20),
    (149, 111),
    (157, 140),
]


def symbols():
    b = base.b
    orig = b.ops[:]
    try:
        extra = ROWS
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
    return T @ DUAL % 8


def certificates():
    code = r"""
pairprod(a,b)=[a[1]*b[1]-a[2]*b[2],a[1]*b[2]+a[2]*b[1]];
test(be,units,cn,bb)={
  my(f=x^3-x-8,g=x^2-x+8,G=x^4-1806*x^2-248*x+810325);
  my(Q=polredabs(polcompositum(G,g)[1]),B=bnfinit(Q,1),R=Mod(nfisincl(G,Q)[1],Q),o0=Mod(nfisincl(g,Q)[1],Q));
  my(T=concat(apply(p->idealprimedec(B,p),[2,431,31])),W=vector(8,i,R^((i-1)%4)*o0^((i-1)\4)));
  if(poldegree(Q)!=8||!bnfcertify(B)||#T!=9||!vecsum(apply(t->(t.p==431 && t.e==1),T))||bnfsunit(B,T)[5][1]!=1,error("octic"));
  my(ev=h->W*(h[2..9]~/h[1]),a=apply(ev,be),b=apply(ev,bb),U=apply(ev,units));
  if(a[1]^2-431*a[2]^2!=-1,error("first norm"));
  my(smooth=t->t!=0 && #setminus(Set(factor(t)[,1]),[2,31,431])==0);
  for(i=1,#U,if(!smooth(norm(U[i]))||!smooth(denominator(nfalgtobasis(B,U[i]))),error("unit")));
  for(i=1,2,if(!smooth(denominator(nfalgtobasis(B,a[i]))),error("first support")));
  my(z0=varhigher("z0"),r0=Mod(z0,z0^3-z0-8),v=69*r0^2+149*r0+255,A=9*r0^2+4*r0-19);
  my(z=(R^2+2*v-903)/(2*R+62/v),c=norm(A+z),d=norm(A-z));
  if(z^2!=v||norm(z)!=31||trace(z)!=R,error("orientation"));
  my(D=[2*norm(A)-(c+d)/2,(c-d)/2-62],Y=b[1..2],Z=b[3..4]);
  if(pairprod(D,pairprod(Y,Y)+431*pairprod(Z,Z))!=[a[1],0]||pairprod(D,2*pairprod(Y,Z))!=[a[2],0],error("phase"));
  my(h=x^6-903*x^4+1271*x^2-961,P=polredabs(polcompositum(h,g)[1]),M=nfinit(P));
  my(V=Mod(nfisincl(h,P)[1],P),o=Mod(nfisincl(g,P)[1],P),r=Mod(nfisincl(f,P)[1],P));
  my(w=-182144295+97425486*r-6122862*r^2+o*(-42619712-24236305*r+20282807*r^2));
  my(d0=3*((r^2-1)/4)^2+(r^2-1)/8,W0=vector(12,i,r^((i-1)%3)*o^((i-1)\3%2)*V^((i-1)\6)));
  my(C=apply(t->W0*(t[2..13]~/t[1]),cn));
  if(poldegree(P)!=12||V^2!=69*r^2+149*r+255||C[1]^2-d0*C[2]^2!=V*w,error("second norm"));
  for(i=1,2,if(!smooth(denominator(nfalgtobasis(M,C[i]))),error("second support")));
  if(!smooth(norm(V*w)),error("second norm support"));
  print(apply(p->apply(t->idealval(B,t,p),concat(a,[U[6]*U[13]])),idealprimedec(B,31)));
  print(apply(p->apply(t->idealval(M,t,p),concat(C,[V*w])),idealprimedec(M,31)));
  my(p=83921,E=ellinit([1,0,0,0,-1]),roots=polrootsmod(f,p));
  print([isprime(p),p%16,#polrootsmod(g,p),ellgroup(E,p),#roots,vecsum(apply(t->1-issquare(69*t^2+149*t+255),roots))])
};
"""
    a, b, c = gp(code + f"test({BE},{UN},{CN},{BB})\n")
    assert a == [[0, 0, 0]] * 3
    assert sorted(b) == [[0, 0, 0]] * 2 + [[1, 1, 2]] * 2
    assert c == [1, 1, 2, [10504, 8], 3, 2]
    print("Norms, phase, support, class group and sign changes checked.")


def adjoint():
    S = Ns.sum(0)
    for a, b, c, d in product(range(8), repeat=4):
        q = a * d - b * c
        if not q % 2:
            continue
        M = np.array([[a, b], [c, d]])
        D = q * np.array([[d, -b], [-c, a]])
        p = int((a + d) % 2 == 0 and (b % 2 or c % 2 or a % 2 == 0))
        X = (M @ S @ D - (-1) ** p * S) % 8
        assert not (X % 4).any() and not proj(X)


def j0val(h, r, o, v):
    return (
        sum(
            r ** (i % 3) * o ** (i // 3 % 2) * v ** (i // 6) * a
            for i, a in enumerate(h[1:])
        )
        / h[0]
    )


def w0(t, o):
    return (
        -182144295
        + 97425486 * t
        - 6122862 * t * t
        + o * (-42619712 - 24236305 * t + 20282807 * t * t)
    )


def frob(p, l):
    q = p if l is not None else p * p
    k = GF(q**24, "z")
    T = PolynomialRing(k, "T").gen()
    o = k(l) if l is not None else (T * T - T + 8).roots(multiplicities=False)[0]
    x = (T**3 - T - 8).roots(multiplicities=False)[0]
    r = [x, x**q, x ** (q * q)]
    assert len(set(r)) == 3
    aa = [(t * t - 1) / 4 for t in r]
    E = EllipticCurve(k, [0, 1 / k(4), 0, 0, -1])

    def half(i):
        s = aa[i]
        u = (s - aa[(i + 1) % 3]).sqrt()
        v = (s - aa[(i + 2) % 3]).sqrt()
        return E(s + u * v, u * v * (u + v))

    P, Q = half(0), half(1)
    co = {a * P + b * Q: [a, b] for a, b in product(range(4), repeat=2)}
    M = np.array([co[E(t[0] ** q, t[1] ** q)] for t in (P, Q)]).T
    j = P.weil_pairing(Q, 4)
    z = j.sqrt()
    D = [t[0] - s for t, s in zip([P, Q, P + Q], aa)]
    a = int(EllipticCurve([1, 0, 0, 0, -1]).ap(p))
    if l is None:
        a = a * a - 2 * p
    assert (np.trace(M) - a) % 4 == 0
    # The coefficient of M is scalar modulo two. Only its trace needs a lift.
    M[0, 0] += a - np.trace(M)
    vi = (69 * x * x + 149 * x + 255).sqrt()
    if vi ** (1 + q + q * q) != 31:
        vi = -vi
    V = [vi, vi**q, vi ** (q * q)]
    assert prod(V) == 31
    t = sum(V)
    assert t**4 - 1806 * t**2 - 248 * t + 810325 == 0
    s = 4 * prod(D)
    assert s * s == 431
    c = int(q % 4 == 3)
    eps = (-1) ** c
    A = [v * w0(y, o) for v, y in zip(V, r)]
    L = [y.sqrt().sqrt() for y in A]
    Y = []
    for y, v, d, a0 in zip(r, V, D, A):
        u, h = [j0val(f, y, o, v) for f in CN]
        assert (u + h * d) * (u - h * d) == a0
        Y.append((u + h * d).sqrt())
    b = (1 + j).sqrt()

    def bit(y):
        assert y in (1, -1)
        return int(y != 1)

    F = bit(b**q / (b if c == 0 else (z + 1 / z) / b))
    K = 0 * I
    for i, di in enumerate(D):
        h = (i + 1) % 3
        d = bit(di**q / D[h])
        m = [j**l0 for l0 in range(4)].index(L[i] ** q / L[h])
        F += bit(Y[i] ** q / (Y[h] if not d else L[h] ** 2 / Y[h])) + d * m
        K += 2 * m * Ns[h]

    def beta(pair):
        u, v = [val(h, t, o) for h in pair]
        assert u * u - 431 * v * v == -1
        Z = (j * (u + s * v)).sqrt().sqrt()
        return eps * [z**i for i in range(8)].index(Z ** (q - eps))

    n = beta(BE) + 4 * F
    y = int(np.trace((K + n * Ns.sum(0)) @ M) % 8)
    U = [bit(val(h, t, o) ** ((q - 1) // 2)) for h in UN]
    return a % 8, y, U


def rotations(T):
    A = []
    bits = []
    for (p, l), (a, b) in zip(ROWS, T):
        t, y, units = frob(p, l)
        assert t == a and (b - y) % 4 == 0
        A.append(units)
        bits.append(int((b - y) % 8 // 4))
    A = matrix(GF(2), A)
    assert A.rank() == 12
    assert bits == list(map(int, "110001100101"))
    assert A * vector(GF(2), XI) == vector(GF(2), bits)
    print("Rotation corrections", bits)


def dy():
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
    # Match the order and square root signs of the linear frame.
    V = []
    for t, (m, n) in zip(r, [(0, 2), (1, 3), (0, 3)]):
        a = -69 * t * t - 149 * t - 255
        c = (a / ((-1) ** m * 5**n)).sqrt()
        if (c - 1).valuation() < 2:
            c = -c
        assert (c - 1).valuation() >= 2
        V.append(z**m * g**n * c / z)
    assert (prod(V) - 31).valuation() > 100
    places = (X * X - X + 8).roots(multiplicities=False)
    assert sorted(int(l.lift() % 2) for l in places) == [0, 1]
    for l in places:
        S = 4 * prod(ds)
        t = sum(V)
        a, b = [val(h, t, l) for h in BE]
        assert (a * a - 431 * b * b + 1).valuation() > 100
        root = rt((a + b * S) / (g * eta))
        assert (
            root is not None and (root**2 * g * eta / (a + b * S) - 1).valuation() > 100
        )
        prod0 = root
        for y, d, v in zip(r, ds, V):
            u, h = [j0val(f, y, l, v) for f in CN]
            assert ((u + h * d) * (u - h * d) - v * w0(y, l)).valuation() > 100
            prod0 *= u + h * d
        U = [val(h, t, l) for h in UN]
        y0 = z * (1 + z) * prod0 * U[5] * U[12] / (1 + z) ** 4
        a, b, c, d = [[7, 3, 6, 4], [5, 6, 0, 6]][int(l.lift() % 2)]
        model = a + b * o + (z - 1) * (c + d * o)
        assert y0.precision_absolute() > 50 and (y0 - model).valuation() >= 6
    code = r"""
f=(x^2-x)^2-(x^2-x)-1;
P=polredabs(polcompositum(f,x^2+1)[1]);M=nfinit(P);
v=Mod(nfisincl(f,P)[1],P);j=Mod(nfisincl(x^2+1,P)[1],P);
o=v^2-v;e=2*v-1;g=2*o-1;z=1+j;
c=1/z;b=o*v;a=-c-b;
u=(a*a+g*c*c)^2-g*(2*a*c-b*b)^2;
print([poldegree(P),norm(u),#idealprimedec(M,2),idealprimedec(M,2)[1].f])
print(apply(y->nfhilbert(M,u,y,idealprimedec(M,2)[1]),[j,e*(5+6*o+(j-1)*6*o),e*(7+3*o+(j-1)*(6+4*o))]))
"""
    assert gp(code) == [[8, 553901, 1, 4], [-1, 1, 1]]
    print("Both dyadic scalar tests passed.")


def proj(A):
    return int(3 * (A[0, 1] - A[1, 0] - A[1, 1]) % 8)


def level(flip):
    p = 431
    k = Qp(p, prec=85)
    x = PolynomialRing(k, "x").gen()
    r = (x**3 - x - 8).roots(multiplicities=False)[0]
    o = next(
        v for v in (x**2 - x + 8).roots(multiplicities=False) if v.residue() == 226
    )
    K = k.extension(x**2 + 1, names="j")
    j = K.gen()
    x = PolynomialRing(K, "x").gen()
    L = K.extension((x - 12) ** 2 + r * (x - 12) + r * r - 1, names="w")
    u = L.gen()
    j = L(j)
    F = GF(431**8, "z")
    J = (-1) ** flip * F(-1).sqrt()
    z = (-1) ** flip * J.sqrt()

    def res(a):
        t = L(a).polynomial()[0].polynomial()
        return F(t[0].residue()) + F(t[1].residue()) * J

    def lead(a):
        n = a.valuation()
        assert a.precision_relative() > 12
        return n, res(a / u**n)

    def lift0(a, b):
        # Newton from a root modulo u
        t = b
        for _ in range(9):
            t = (t + a / t) / 2
        assert (t * t - a).valuation() > 70
        return t

    r = [L(r), u - 12, 12 - u - r]
    o = L(o)
    V = [
        lift0(69 * t * t + 149 * t + 255, b)
        for t, b in zip(r, [L(123), -367 * j, -367 * j])
    ]
    assert (prod(V) - 31).valuation() > 60
    s = lift0(431 / u**2, 3 * j) * u
    w = [w0(y, o) for y in r]
    assert all(a.valuation() == 0 for a in w)
    W = [res(v * a).sqrt().sqrt() for v, a in zip(V, w)]
    W[2] = W[1]
    A = [9 * y * y + 4 * y - 19 for y in r]
    C0 = [2 * y * y + 11 * y - 8 for y in r]
    H = [res(y + j * v).sqrt() for y, v in zip(A, V)]
    H[2] = H[1]
    D = [F(108), F(-36), -36 * J]

    def bit(y):
        assert y in (1, -1)
        return int(y != 1)

    def log(y):
        return [z**i for i in range(8)].index(y)

    def nval(b):
        # b = 0 for tame inertia, b = 1 for inertia times Frobenius.
        # Use leading coefficients in h with h^4 = u.
        h = [1, 0, 1] if b else [0] * 3
        v = [c * (-1) ** t for c, t in zip(V, h)]
        t = sum(v)
        q = 431 if b else 1
        l = [z**t * c for t, c in zip(h, W)]
        H0 = prod(res(cc) * dd / yy if f else yy for cc, dd, yy, f in zip(C0, D, H, h))
        beta = val(BE[0], t, o) + s * val(BE[1], t, o)
        a0, a1, a2, a3 = [val(row, t, o) for row in BB]
        B = a0 + j * a1 + s * (a2 + j * a3)
        assert (
            B**2 * prod(a + j * c for a, c in zip(A, v)) / beta - 1
        ).valuation() > 50
        m, bb = lead(B)
        # Leading residue of the square of the selected fourth root.
        Z = z * H0 * bb
        m = 2 * m + b
        assert beta.valuation() == m and Z**2 == J * lead(beta)[1]
        assert m == (-3 if b else 0)
        n = log(z**m * Z**215) if b else -log(Z)
        f0 = (1 + J).sqrt()
        f = bit(f0**q / (f0 if not b else (z + 1 / z) / f0))
        xi = val(UN[5], t, o) * val(UN[12], t, o)
        ix, a = lead(xi)
        assert ix == 0
        psi = bit(z ** (2 * ix) * a ** ((q - 1) // 2))
        Y = []
        for y, c, d in zip(r, v, D):
            U, E = [j0val(hh, y, o, c) for hh in CN]
            assert (
                U**2
                - E**2 * (3 * ((y * y - 1) / 4) ** 2 + (y * y - 1) / 8)
                - c * w0(y, o)
            ).valuation() > 50
            if y == r[0]:
                d1 = lift0(3 * ((y * y - 1) / 4) ** 2 + (y * y - 1) / 8, L(108))
                y0 = lead(U + E * d1)
            else:
                assert U.valuation() == E.valuation() == 0
                y0 = lead(U)
            Y.append((y0[0] * 2, y0[1].sqrt()))
        assert [a for a, _ in Y] == [4 * b, 0, 0]
        K = 0 * I
        for i, dest in enumerate([0, 2, 1]):
            d = bit(D[i] ** q * z ** (2 * int(i != 0)) / D[dest])
            m = [J**a for a in range(4)].index(l[i] ** q / l[dest])
            Y0 = Y[dest][1] if not d else l[dest] ** 2 / Y[dest][1]
            f1 = bit(z ** Y[i][0] * Y[i][1] ** q / Y0)
            f += f1 + d * m
            K += 2 * m * Ns[dest]
        return (n + 4 * (f + psi)) % 8, K

    u0, k0 = nval(0)
    u1, k1 = nval(1)
    k = [((p - 1) // 2 + log(y ** (p - 1))) % 8 for y in W]
    f = [
        bit(y**p / (res(cc) * d / y if m % 2 else y))
        for cc, d, y, m in zip(C0, D, H, k)
    ]
    X = sum(m * N + ff * (2 * Ns.sum(0) + 4 * N) for m, ff, N in zip(k, f, Ns))
    # The projective correction (6) at 226.
    X += 4 * (Ns[1] + Ns[2])
    assert k[0] % 2 and k[1] % 4 == 0 and k[1] == k[2] and f == [0, 1, 1]
    M = I + Ns[0]
    G = M @ np.diag([-431, -1])
    A = Ns[0] + Ns[2]
    # Change the triple by (1,0,1), then take the difference on the two swaps.
    Y = M @ X @ (I - Ns[0]) + G @ A @ G - A

    discrepancy = (u1 - u0 - proj(Y - k1 + k0)) % 8
    assert discrepancy in (0, 4)
    assert (X[1, 1] + discrepancy) % 8 == 0
    print("Level at 226", u0, u1, k, f, discrepancy)


def check(T):
    assert T.shape == (12, 2)
    adjoint()
    certificates()
    rotations(T)
    dy()
    for i in [0, 1]:
        level(i)


if __name__ == "__main__":
    check(symbols())
