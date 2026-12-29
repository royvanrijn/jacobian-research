"""Ordered traces at Bianchi level 431 and discriminant -31.

Run OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_ordered.py here.
Sage 10.9, PARI/GP 2.15.4 and the symbol build of check_bianchi_31.py.
See HECKE_BIANCHI_ORDERED.md for the transfer, signs and proof limits.
"""

import json
from itertools import product, combinations_with_replacement
from math import prod

import numpy as np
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
from check_bianchi_reciprocity import DATA, I, Ns, base, layers, gp, val
from check_bianchi_six import BE, UN, CN, BB, j0val, w0, proj

# Basis 1,t,l with t^2=t*l=2*l=0 and l^2=8*t.
COLS = np.array(
    [[1, 0, 0], [4, 1, 1], [10, 8, 0], [6, 9, 1], [0, 5, 0], [0, 8, 1], [0, 0, 1]]
    + [[0, 0, 0]] * 11
)
MOD = np.array([16, 16, 2])


def mul(v, w):
    a, b, c = v
    d, h, f = w
    return np.array([a * d, a * h + b * d + 8 * c * f, a * f + c * d]) % MOD


def symbols():
    ops, m, traces = base.symbols()
    U = base.Ring(ops, m, 7, [0, 8, 9, 10])
    coord, _, ex, basis = base.ext(U, U.close(U.el)[0], U.el)
    data = json.loads((DATA / "minus31.json").read_text())
    assert ex.tolist() == data["exponents"]
    P = np.array([coord((q // (U.mod // U.m)) @ basis) for q in basis])
    A = coord(U.emb(ops))
    assert P.tolist() == data["products"] and A.tolist() == data["operators"]
    T = coord(U.emb(traces))
    V = coord(U.emb(U.root()[0]))
    return P, A, T, V, 1 << ex


def coefficients(P, A, T, V, orders):
    assert not (COLS * orders[:, None] % MOD).any()
    assert matrix(GF(2), COLS.tolist()).rank() == 3
    assert np.array_equal(P @ COLS % MOD, [[mul(v, w) for w in COLS] for v in COLS])
    assert (COLS @ [0, 5, 0] % 16).tolist() == [
        v % 16 for v in layers.CHARACTERS[0]
    ] + [0] * 9
    assert (V @ COLS % MOD).tolist() == [[13, 13, 1], [13, 11, 1]]
    assert (-A[-2:] @ COLS % MOD).tolist() == [[15, 4, 1], [15, 0, 0]]
    E = EllipticCurve([1, 0, 0, 0, -1])
    traces = T @ COLS % MOD
    assert traces[:, 0].tolist() == [
        int(E.ap(p) if j is not None else E.ap(p) ** 2 - 2 * p) % 16
        for p, j in base.LIST
    ]
    assert traces[:, 2].tolist() == [
        int(kronecker(431 if j is None else 19 + 2 * j, p) == -1) * int(x % 2)
        for (p, j), x in zip(base.LIST, traces[:, 0])
    ]
    assert (traces[:, 1] % 8).tolist() == [4, 4, 4, 0, 0, 7, 5, 0, 0, 0, 0, 4, 1, 7, 0]
    print("Length nine, constant and tangent projections verified.")


def conjugation(P, A, T, V, orders):
    # Transport monomials in paired operators. The Smith exponents can
    # differ, so use the inverse on the left before reducing the columns.
    e = np.eye(18, dtype=np.int64)
    G = np.vstack([T[[0, 5, 6, 12, 13]], V, A[9]])
    G = G - (G[:, 0, None] % 2) * e[0]
    pair = [0, 2, 1, 4, 3, 6, 5, 7]

    def row(J):
        v = e[0]
        for j in J:
            v = np.einsum("i,j,ijk->k", v, G[j], P) % orders
        return v

    words = [
        t for k in range(4) for t in combinations_with_replacement(range(len(G)), k)
    ]
    R = np.array([row(t) for t in words])
    piv = list(matrix(GF(2), R.T.tolist()).pivots())
    assert len(piv) == 18
    D = np.array([row([pair[j] for j in words[i]]) for i in piv])
    Y = base.b.inverse(R[piv]) @ D % orders
    assert not (Y * orders[:, None] % orders).any()
    assert np.array_equal(Y @ Y % orders, e)
    assert np.array_equal(G @ Y % orders, G[pair] % orders)
    assert np.array_equal(A[-2:] @ Y % orders, A[-2:][::-1])
    assert np.array_equal(P @ Y % orders, np.einsum("ia,jb,abk->ijk", Y, Y, P) % orders)
    J = np.array([8 * e[4], 4 * (e[5] + e[6]), 8 * e[6], 4 * e[7]])
    chars = np.array([r + [0] * (18 - len(r)) for r in layers.CHARACTERS[:4]])

    def readings(M):
        return M @ chars.T % [64, 32, 16, 8] // [8, 4, 8, 4]

    assert readings(J).tolist() == [
        [1, 2, 0, 0],
        [4, 3, 1, 1],
        [0, 0, 1, 0],
        [0, 4, 0, 1],
    ]
    assert readings(J @ Y).tolist() == [
        [7, 2, 0, 0],
        [0, 3, 0, 1],
        [0, 0, 1, 0],
        [4, 4, 1, 1],
    ]
    W = np.array(
        [z @ J % orders for z in product(range(8), range(8), range(2), range(2))]
    )
    assert len(set(map(tuple, W))) == 256 and set(map(tuple, W @ Y % orders)) == set(
        map(tuple, W)
    )
    assert len(set(map(tuple, readings(W)))) == 256
    assert (
        len(set(map(tuple, np.hstack([readings(W)[:, :3], readings(W @ Y)[:, :3]]))))
        == 256
    )
    soc = W[~(2 * W % orders).any(axis=1)]
    assert len(soc) == 16 and not (np.einsum("ij,kjl->ikl", soc, P[1:]) % orders).any()
    assert sum(np.all(soc @ Y % orders == soc, axis=1)) == 8
    print("Characters separate all 256 elements. Fixed socle dimension three.")


def tangent(P, A, T, V, orders):
    """Test existence of a dual-number functional by character duality."""
    unit = np.eye(18, dtype=np.int64)
    # a=f+x+y, b=T3-1, x=T31, y=T101 on relative cotangents.
    probes = np.vstack(
        [A[8] + A[9] + A[10] - unit[0], A[0] - unit[0], A[9], A[10], V - unit[0]]
    )
    # x=0, y=1, a=b=0. The marked variables are free to adjust.
    targets = [
        [0, 0, 0, 1, 1, 1],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0, 0],
    ]
    rad_products = P[1:, 1:].reshape(-1, 18)
    B = np.vstack([unit[0], 2 * unit, rad_products, probes])
    out = []
    for r, n, t in zip(layers.CHARACTERS, [16, 8, 16, 8], targets):
        v = np.array(r + [0] * (18 - len(r)))
        assert not (v * orders % n).any()
        M = P @ v % n
        # Find h such that lambda(h * -) equals the desired functional
        # scaled by n/2. Use binary coordinates and an integer row lattice.
        L = matrix(ZZ, M.tolist()).stack(n * matrix.identity(ZZ, 18)).row_module(ZZ)
        assert abs(L.basis_matrix().det()) == n**18 // (1 << [9, 18, 16, 18][len(out)])
        digits = matrix(GF(2), B.tolist()).solve_right(
            vector(GF(2), [0] * (len(B) - 6) + t)
        )
        assert vector(ZZ, [int(j) * (n // 2) for j in digits]) in L
        out.append(t)
    print("The same nonscalar direction survives on all four rings.")


def calibrations(P, A, T, V, orders):
    """Sufficient unramified degrees for the finite Kummer test."""
    basis = np.eye(18, dtype=np.int64)
    one = basis[0]
    radical = np.vstack([2 * one, basis[1:]])

    def times(v, w):
        return np.einsum("i,j,ijk->k", v, w, P) % orders

    for i, n, degree in [
        (1, 4, 2),
        (2, 3, 2),
        (3, 4, 1),
        (4, 3, 1),
        (1, 6, 8),
        (2, 5, 8),
    ]:
        r = layers.CHARACTERS[i - 1]
        M = P @ (r + [0] * (18 - len(r))) % (1 << n)
        for beta in V:
            square = times(beta, beta)
            mults = np.vstack([2 * radical, [times(v, square - one) for v in radical]])
            power = one
            for _ in range(degree):
                power = times(power, square)
            for w in mults:
                assert not (times(power - one, w) @ M % (1 << n)).any()
                assert not (w @ M % 2).any()
    print("Kummer calibration bounds on all six quotients verified.")


def projective():
    # Keep unit bits as well as local valuations at 2.
    extra = """print(apply(u->my(h=u/2^idealval(M,u,V[1]));
      select(a->idealval(M,h-a,V[1])>=3,[1,3,5,7])[1],U))"""
    primes = [[p, -1 if j is None else j] for p, j in base.LIST]
    code = layers.GP.replace("print(ord(V[1]))", extra)
    rows = gp(code + f"localrows({primes})\n")
    A = matrix(GF(2), rows[:14])[:, :15]
    assert A.rank() == 14
    y = A.solve_right(layers.binary("00000001111110"))
    bits = matrix(
        GF(2),
        [
            [int(v in seg) for v in r[:15]]
            for seg in [[3, 7], [3, 5]]
            for r in rows[-6:]
        ],
    )
    assert not bits * A.right_kernel().basis_matrix().T
    out = np.array(list(bits * y), dtype=int).reshape(2, 2, 3)
    assert out.tolist() == [[[0, 1, 1], [1, 1, 0]], [[0, 1, 1], [0, 0, 0]]]
    return out


# Find and verify the orientation factor by successive quadratic norms.
TOWER = r"""
f=x^3-x-8;p=polredabs(polcompositum(f,x^2-x+8)[1]);bf=nfinit(p);
r=Mod(nfisincl(f,p)[1],p);o=Mod(nfisincl(x^2-x+8,p)[1],p);
vv(t)=69*t^2+149*t+255;
aa(t)=(t^2-1)/4;
dd(t)=3*aa(t)^2+aa(t)/2;
cc(t)=2*t^2+11*t-8;
ax(t)=9*t^2+4*t-19;
bn(t,v,d)=sum(k=1,2,d^(k-1)*sum(i=0,11,t^(i%3)*o^(i\3%2)*v^(i\6)*inputs[3][k][i+2])/inputs[3][k][1]);
ev(t,row)=sum(i=0,7,t^(i%4)*o^(i\4)*row[i+2])/row[1];
ba(t)=sum(i=0,3,j^(i%2)*s^(i\2)*ev(t,inputs[4][1+i]))*ev(t,inputs[2][6])*ev(t,inputs[2][13]);
u=vector(8,i,varhigher(Str("z",i)));
base=vector(8);w=vector(8);
ext(i,z)={base[i]=z;w[i]=Mod(u[i],u[i]^2-z)};
j=ext(1,-1);s=ext(2,431);
r2=(-r-2*j*s/(3*r^2-1))/2;r3=-r-r2;
if(r2^3-r2-8,error("rotation"))
v1=ext(3,vv(r));v2=ext(4,vv(r2));v3=31/v1/v2;
d2=ext(5,dd(r2));d3=ext(6,dd(r3));
if(v3^2!=vv(r3),error("product"))
val1(t,v,d)=cc(t)*bn(t,-v,d)/((ax(t)+j*v)*bn(t,v,d)*(2*d+3*aa(t)+1/4));
t=v1+v2+v3;
num=ba(2*v1-t)/ba(t)*val1(r2,v2,d2)*val1(r3,v3,d3);
getrt(y,n)={
 if(y==0,return(0));
 if(n==0,my(v=nfroots(bf,u[8]^2-y));return(if(#v,v[1],0)));
 my(a=polcoef(lift(y,u[n]),0,u[n]),b=polcoef(lift(y,u[n]),1,u[n]),c=base[n],h,g);
 if(!b,h=getrt(a,n-1);if(h,return(h),return(w[n]*getrt(a/c,n-1))));
 h=getrt(a^2-c*b^2,n-1);if(!h,return(0));
 g=getrt((a+h)/2,n-1);if(!g,g=getrt((a-h)/2,n-1));if(!g,return(0));
 return(g+w[n]*b/(2*g))
};
z=getrt(num,6);if(!z||z^2!=num,error("orientation"));
flatten(a,n)=if(n,concat([flatten(polcoef(lift(a,u[n]),i,u[n]),n-1)|i<-[0,1]]),Vec((ma*Colrev(lift(a),6))));
ma=matrix(6,6,i,k,polcoef(lift(r^((k-1)%3)*o^((k-1)\3)),i-1))^-1;
q=flatten(z,6);print(concat([denominator(q)],q*denominator(q)));
"""


def orientation():
    (row,) = gp(f"inputs={[BE, UN, CN, BB]};" + chr(10) + TOWER)
    assert len(row) == 385
    return row


def dy(row, project):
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
    s = 4 * prod(ds)
    # Working with Qq degree 2 followed by z8-1
    Z = K.extension((T + 1) ** 4 + 1, names="b")
    zz = Z.gen() + 1

    def tr(a):
        if not a:
            return Z.zero()
        u, v = decomp(a)
        return u + v * zz**2

    def point(p):
        return [v.polynomial()[0] + (zz**2 - 1) * v.polynomial()[1] for v in p[:2]]

    C = EllipticCurve(Z, [0, k(1) / 4, 0, 0, -1])

    def half2(p):
        x, y = point(p)
        w = []
        for a in aa:
            v = p[0].polynomial()[0] - a
            if p is p2:
                assert K(v).is_square()
            t = rt(L(v))
            w.append(tr(t) if t else zz * tr(rt(v / z)))
        if (prod(w) + y).valuation() < 30:
            w[0] = -w[0]
        u = w[0] * w[1] + w[1] * w[2] + w[2] * w[0]
        return C(x + u, -y - sum(w) * u)

    P, Q = half2(p1), half2(p2)
    if P[0].valuation() >= 0:
        P += 4 * Q
    assert P[0].valuation() == -2 and Q[0].valuation() == 0
    assert (P.weil_pairing(Q, ZZ(8)) - zz).valuation() > 100
    for p, q in [(P, p1), (Q, p2)]:
        assert all(
            ((2 * p)[i] - coord).valuation() > 100 for i, coord in enumerate(point(q))
        )
    assert ((r[0] - r[1]) * (r[1] - r[2]) * (r[2] - r[0]) - 2 * z * s).valuation() > 100
    Rs = []
    for i, Y in enumerate([P, Q, P + Q]):
        a = (Y[0] + (3 * Y)[0]) / 2 - aa[i] - tr(ds[i])
        Rs.append(a)
        assert (
            a * a - tr(ds[i] * (2 * ds[i] + 3 * aa[i] + k(1) / 4))
        ).valuation() > 100
    assert (Q[0] - Q[0].polynomial()[0]).valuation() > 100
    y = Q[0].polynomial()[0] - aa[1]
    d = (-y).sqrt()

    def f0(x):
        return x.polynomial()[0] + (1 - o) * x.polynomial()[1]

    b = (k(-11) / 5).sqrt()
    if ((b * g - 1) / 2 - o).valuation() < 1:
        b = -b
    b0 = b
    assert ((b0 * g - 1) / 2 - o).valuation() >= 1
    assert (d * d + y).valuation() > 100 and (-f0(d) * d - ds[1]).valuation() > 100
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

        def extroot(a, b):
            y = rt(a * a - eta * b * b)
            if y is None:
                return
            for sign in [1, -1]:
                v = rt((a + sign * y) / 2)
                if v:
                    return (v, b / (2 * v))

        even = 1 - int(l.lift() % 2)

        def orient(i, V):
            args = [z, s, V[i], V[(i + 1) % 3], ds[(i + 1) % 3], ds[(i + 2) % 3]]
            t = r[i]
            w = [
                L(
                    sum(
                        t ** (b % 3) * l ** (b // 3) * v
                        for b, v in enumerate(row[q : q + 6])
                    )
                    / row[0]
                )
                for q in range(1, len(row), 6)
            ]
            for f in args:
                w = [x + f * y for x, y in zip(w[::2], w[1::2])]
            return tr(w[0]) * Rs[(i + 1) % 3] * Rs[(i + 2) % 3]

        def flip(i):
            return [x if h == i else -x for h, x in enumerate(V)]

        D = [orient(i, V) for i in range(3)]
        sign = D[0] * orient(1, flip(0)) / D[2]
        assert (sign**2 - 1).valuation() > 100
        D = [q * sign for q in D]

        def agg(V):
            t = sum(V)
            xi = val(UN[5], t, l) * val(UN[12], t, l)
            B = sum(
                val(h, t, l) * z ** (i % 2) * s ** (i // 2) for i, h in enumerate(BB)
            )
            ys = prod(
                j0val(CN[0], x, l, v) + d * j0val(CN[1], x, l, v)
                for x, d, v in zip(r, ds, V)
            )
            return xi * B * ys

        for i in range(3):
            sq = agg(flip(i)) / agg(V)
            for m in range(3):
                if m != i:
                    sq *= (
                        (2 * r[m] ** 2 + 11 * r[m] - 8)
                        * ds[m]
                        / (9 * r[m] ** 2 + 4 * r[m] - 19 + z * V[m])
                    )
            assert (D[i] ** 2 / tr(sq) - 1).valuation() > 100

        # ratio on e8
        def pk(x, y):
            return matrix(K, [[x, eta * y], [y, x]])

        def u8(x):
            return tr(L(x[0, 0])), tr(L(x[1, 0]))

        i2 = pk(1, 0)
        e = pk(0, 1)
        n = (e + i2) / 2
        eF = e * (b0 * g / eta)
        nf = (eF + i2) / 2
        eta8 = i2 + 4 * o * n
        target = (i2 + 4 * (1 - o) * nf) * eta8.inverse()
        x = n * o
        for _ in range(7):
            x -= (x * x + x - (target - i2) / 4) * (i2 + 2 * x).inverse()
        ee = i2 + 2 * x
        assert min(t.valuation() for t in (ee**2 - target).list()) > 60
        # Square root used to evaluate the product of radicals.
        a1, a2 = extroot(2 * o * y0 * g**even * eta, (1 + 2 * o) * y0 * g**even)
        assert (a1 * a1 + eta * a2 * a2 - 2 * o * y0 * g**even * eta).valuation() > 80
        assert (2 * a1 * a2 - (1 + 2 * o) * y0 * g**even).valuation() > 80

        def act(x, tau):
            a, c = decomp(x)
            return a - z * c if tau else f0(a) + z * f0(c)

        def pair(a, b):
            return matrix(Z, [[a, b * eta], [b, a]])

        def evpair(a, b):
            return pair(tr(a), tr(b))

        A0 = evpair(a1, a2)
        E0 = pair(0, 1)
        EF = pair(*u8(eF))
        EE = pair(*u8(ee))

        def exp(u):
            return min((-(u - zz**i).valuation(), i) for i in range(8))

        for tau in [1, 0]:
            j0 = tau
            act0 = lambda x: act(x, tau)
            rat = (
                pair(tr(act0(a1)), 0) + tr(act0(a2)) * (E0 if tau else EF)
            ) * A0.inverse()
            # CalR = zeta16 R5 * (1+j)^2/(z8 * sqrt(g)^even *e8) * (a1+e*a2)
            rat *= (
                zz ** (1 - 2 * tau)
                * (-1 if tau else 1)
                * (zz**2 if tau else zz ** (-2 * even))
            )
            if not tau:
                rat *= EE.inverse()
            # divide by gZ^2 when tau [sqrt(g) suppressed]
            if tau:
                rat *= (E0 * (tr(act0(root)) / zz)).inverse()
            rat *= D[j0] ** (-1)
            klist = []
            for i, y in enumerate(r):
                rad = -(69 * y * y + 149 * y + 255) * w0(y, l) ** 2
                si = int(i == 1)
                m = next(
                    i for i in range(8) if (rad - (-1) ** si * 5**i).valuation() >= 5
                )
                c2 = next(
                    t
                    for b1 in [
                        (rad / ((-1) ** si * 5**m)).sqrt(),
                        -(rad / ((-1) ** si * 5**m)).sqrt(),
                    ]
                    if b1.is_square()
                    for t in [b1.sqrt(), -b1.sqrt()]
                    if (t - 1).valuation() >= 3
                )
                f = int(w0(y, l).lift() % 4 == 3)
                assert (c2**4 * 5**m * (-1) ** si / rad - 1).valuation() > 80
                assert (
                    (z**si * g**m * c2**2 * (-1) ** f) / (z * V[i] * w0(y, l)) - 1
                ).valuation() > 80
                klist.append(((-si - 2 * f) if tau else m) % 8)
                if i == 2 and tau:
                    vv = -V[2]
                    y3 = j0val(CN[0], y, l, vv) + ds[2] * j0val(CN[1], y, l, vv)
                    # ratio correction Q3^2 = z8^-1 j^f m0^m c2, m0^2=g
                    assert m % 2
                    rat *= tr(y3) * zz ** (1 - 2 * f) / c2 / g ** ((m + 1) // 2)
                    rat *= (-1) ** (klist[2] // 2) * zz ** (-2)
            if tau:
                rat *= zz
            assert (
                min(
                    x.valuation()
                    for x in (rat - zz ** (7 * tau) * matrix.identity(Z, 2)).list()
                )
                > 80
            )
            P0 = (exp(rat[0, 0])[1] + 3 * (sum(klist) + 3 * tau)) % 8
            F = []
            for i, y in enumerate(r):
                rad = 9 * y * y + 4 * y - 19 + z * V[i]
                a, m, n = next(
                    (a, m, n)
                    for a, m, n in product([0, 1], repeat=3)
                    if rt(rad / z**a / g**m / eta**n)
                )
                B0 = rt(rad / z**a / g**m / eta**n)
                ratio = (
                    act0(B0) / B0 * (z ** (-a) if tau else z**m * (b0 * g / eta) ** n)
                )
                if klist[i] % 2:
                    ratio *= rad / ((2 * y * y + 11 * y - 8) * ds[i])
                assert (ratio**2 - 1).valuation() > 40
                assert (B0**2 * z**a * g**m * eta**n / rad - 1).valuation() > 80
                F.append(int((ratio + 1).valuation() > 30))
            R0 = project[1 - tau, 1 - even]
            U = sum(
                (ki + 4 * (fi + xi)) * N for N, ki, fi, xi in zip(Ns, klist, F, R0)
            ) + 2 * sum(F) * Ns.sum(0)
            h = (P0 - proj(U)) % 8
            Xg = (U + h * Ns.sum(0)) % 8
            assert h == 4
            print(
                "o mod 2", 1 - even, "tau" if tau else "Phi", klist, F, P0, Xg.tolist()
            )
            if tau:
                H = Xg @ np.diag([-1, 1])
            else:
                J = 5 * Xg - (5 if even else 3) * I
                HH = np.stack([np.array([[-2, 8], [0, 0]]), H, even * I], axis=2)
                JJ = np.stack([np.array([[0, 8], [0, -8]]), J, 0 * I], axis=2)
                columns = np.hstack([HH, JJ])

                def minors(columns):
                    return np.array(
                        [
                            (
                                mul(columns[0, j], columns[1, i])
                                - mul(columns[1, j], columns[0, i])
                            )
                            % MOD
                            for i in range(4)
                            for j in range(i)
                        ]
                    )

                assert not minors(columns).any()
                for i in [0, 2]:
                    test = columns.copy()
                    test[:, i : i + 2, 1] += 4 * I
                    assert minors(test).any()
    print("Both sets of six minors and four scalar sensitivity tests passed.")


if __name__ == "__main__":
    P, A, T, V, orders = symbols()
    coefficients(P, A, T, V, orders)
    conjugation(P, A, T, V, orders)
    tangent(P, A, T, V, orders)
    calibrations(P, A, T, V, orders)
    layers.corrections()
    dy(orientation(), projective())
