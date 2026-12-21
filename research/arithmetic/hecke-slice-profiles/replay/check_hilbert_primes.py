"""Hilbert prime levels over Q(sqrt(5)), Companion P8. SageMath 10.9 + gp.

Run sage -python check_hilbert_primes.py. Input is five curve equations.
The deeper two orders are tested on Hilbert forms, not on Galois lifts.
"""

import ast
import subprocess

from check_hilbert_40289 import Action, norm, sq
from sage.all import (
    GF,
    QQ,
    ZZ,
    EllipticCurve,
    Integers,
    PolynomialRing,
    identity_matrix,
    matrix,
    vector,
)

# a1=1, a3=0. Columns a4, a6, a2, discriminant, and radical depth.
DATA = {
    21529: ((1, 1), (-3, -5), (0, -1), (-12287, -19880), 4),
    27809: ((1, 2), (0, -1), (-1, 1), (-2055, -3319), 6),
    40289: ((1, 0), (-1, 1), (-1, -1), (-830, 491), 2),
    99761: ((-1, 1), (-3, 2), (1, -1), (-1375, 817), 2),
    127649: ((-3, -4), (-4, -5), (0, 0), (-339, -43), 2),
}
FIELD = r"""
{
z=Mod(y,y^2-y-1);
[a,b,c,dd]=apply(h->h[1]+h[2]*z,co);
f=x^3+(1+4*c)*x^2+16*a*x+64*b;
if(!isprime(p)||norm(dd)!=p||trace(dd)>=0||poldisc(f)!=256*dd,error("level"));
h=liftall(f);
g=polresultant(y^2-y-1,h,y);
if(poldegree(g)!=6||!polisirreducible(g),error("sextic"));
[G,R]=polredbest(g,1);
B=bnfinit(G,1);
u0=subst(subst(h,y,0),x,R);
u1=subst(subst(h,y,1),x,R)-u0;
w=-u0/u1;
if(w*w-w!=1||u0+u1*w,error("root"));
if(B.sign!=[2,2]||B.disc!=125*p||B.no%2!=1||!bnfcertify(B),error("class group"));
U=[-1,w];
for(i=1,3,V=concat(U,[B.fu[i]]);if(matrank(Mod(matrix(4,#V,l,j,bnfisunit(B,V[j])[l]),2))==#V,U=V));
if(#U!=4,error("units"));
v=idealprimedec(B,2);
if(#v!=3||!vecmin(apply(t->t.e==1&&t.f==2,v)),error("splitting"));
L=vector(64,i,[(i-1)%8,(i-1)\8]);
bits=vector(4,j,vector(3,k,select(q->idealval(B,U[j]-q[1]-q[2]*w,v[k])>=3,L)[1]));
print([B.no,bits])
}
"""


def field(p, co):
    script = f"p={p};co={[list(t) for t in co[:4]]};\n" + FIELD
    result = subprocess.run(
        ["gp", "-fqs", "256M"], input=script, text=True, capture_output=True, check=True
    )
    if result.stderr:
        raise ValueError(result.stderr[:280])
    h, R = ast.literal_eval(result.stdout)

    def bits(a):
        s, t = sq(a)
        u, b = a
        x = s * u + t * b
        y = s * b + t * u + t * b
        return [(x - 1) // 2 % 2, y // 2 % 2, int(norm(a) % 8 in (3, 5))]

    tables = []
    for row in R:
        a, b, c = [vector(GF(2), bits(d)) for d in row]
        tables.append(matrix([a + c, b + c]).transpose())
    assert not tables[0] and not tables[1]
    L, M = tables[2:]
    assert L.augment(M).rank() == 3
    ranks = sorted(H.rank() for H in (L, M, L + M))
    assert ranks == ([2, 2, 2] if co[-1] == 2 else [1, 2, 2])
    print(p, "class number", h, "pencil ranks", ranks)


def value(pi, co):
    a, b = pi
    n = norm(pi)
    if b:
        k = GF(n)
        r = -k(a) / k(b)
    else:
        x = PolynomialRing(GF(a), "x").gen()
        k = GF(n, name="W", modulus=x * x - x - 1)
        r = k.gen()
    a4, a6, a2 = [k(s) + r * t for s, t in co[:3]]
    return int(n + 1 - EllipticCurve(k, [1, a2, 0, a4, a6]).cardinality())


def block(p, c):
    """Generalised eigencuts on rows. Include the curve and exclude constants."""
    k = GF(2)
    l, r = c[3]
    M = Action(p, -l * pow(r, -1, p) % p)
    ps = [(2, 0), (2, 1), (3, 0), (4, -1), (7, 0), (3, 1), (5, -1)][
        : {4: 6, 6: 6}.get(c[-1], 5 if p == 40289 else 7)
    ]
    ev = [value(pi, c) for pi in ps]
    assert ev[0] % 2 and any(e % 2 for e in ev[1:])
    B = identity_matrix(k, len(M.reps))
    D = []
    dims = []
    for pi, e in zip(ps, ev):
        T = matrix(ZZ, M.T(pi)) - e
        D.append(T)
        cut = B.solve_left(B * T.change_ring(k))
        while (cut * cut).rank() != cut.rank():
            cut = cut * cut
        B = cut.left_kernel_matrix() * B
        dims.append(B.nrows())
    S = [B.solve_left(B * g.change_ring(k)) for g in D]
    n = B.nrows()
    assert n == 2 * c[-1] + 2
    assert all(x**n == 0 and all(x * y == y * x for y in S) for x in S)
    print(p, "traces", ev, "cuts", dims)
    return D, B, S


def monomials(S):
    """Return words spanning the augmentation ideal, also usable integrally."""
    k = GF(2)
    n = S[0].ncols()
    V = k ** (n * n)
    span = V.subspace([])
    todo = [(j,) for j in range(len(S))]
    words = []
    rows = []
    for indices in todo:
        g = S[indices[0]]
        for j in indices[1:]:
            g = g * S[j]
        v = V(g.list())
        if v in span:
            continue
        words.append(indices)
        rows.append(g)
        span = span + V.subspace([v])
        todo.extend(indices + (i,) for i in range(len(S)))
    assert span.dimension() == n - 1 and V(identity_matrix(k, n).list()) not in span
    return words, rows


def shape(p, r, S, Y):
    k = GF(2)
    n = 2 * r + 2
    products = matrix(k, [(g * h).list() for g in Y for h in S])
    assert products.rank() == n - 6
    ann = matrix(k, [sum([(g * h).list() for h in S], []) for g in Y]).left_kernel()
    assert ann.dimension() == 5
    assert n - matrix(k, [row for g in S for row in g.rows()]).rank() == 3
    assert n - matrix(k, [col for g in S for col in g.columns()]).rank() == 3
    if r > 2:
        s = S[0]
        a = s + S[1]
        if p == 27809:
            a += s**2
        assert s**r == 0 and a * a == 0 and a * s ** (r - 1) == 0
        chains = [s**j for j in range(1, r)] + [a * s**j for j in range(r - 1)]
        rows = matrix(k, [g.list() for g in chains])
        assert rows.rank() == n - 4
        soc = ann.basis_matrix() * matrix(k, [g.list() for g in Y])
        assert rows.stack(soc).rank() == n - 1
    print(p, "depth", r, "type 5, common eigenspace 3")


def lift(D, B, N):
    """Lift the selected row lattice modulo 2^N with fixed pivot columns."""
    k = GF(2)
    R = Integers(2**N)
    n, m = B.dimensions()
    D = [x.change_ring(R) for x in D]
    piv = B.pivots()
    C = B.change_ring(ZZ)
    cols = [j for j in range(m) if j not in piv]
    assert B[:, piv] == identity_matrix(k, n)
    # On a rank-n primary summand each n-th power is divisible by 2.
    T = matrix(R, m, 0)
    for a in D:
        T = T.augment(a ** (N * n))
        if T.change_ring(k).rank() == m - n:
            break
    J = T.matrix_from_columns(T.change_ring(k).pivots())
    inv = J[cols, :].change_ring(k).inverse()
    for i in range(1, N):
        err = (C.change_ring(R) * J).change_ring(ZZ)
        assert not err % (2**i)
        bit = (err / 2**i).change_ring(ZZ).change_ring(k) * inv
        C[:, cols] += 2**i * bit.change_ring(ZZ)
    C = C.change_ring(R)
    S = [(C * d)[:, piv] for d in D]
    assert C * T == 0 and all(a * C == C * d for d, a in zip(D, S))
    return S


def point(p, S, words, N):
    """Compute both integral lengths at the augmentation defined by the curve."""
    R = S[0].base_ring()
    m = len(words)
    Y = []
    for indices in words:
        g = S[indices[0]]
        for j in indices[1:]:
            g = g * S[j]
        Y.append(g)
    G = matrix(R, [a.list() for a in [identity_matrix(R, m + 1)] + Y])
    sel = G.change_ring(GF(2)).pivots()
    inv = G[:, sel].change_ring(ZZ).change_ring(QQ).inverse().change_ring(R)
    table = matrix(R, [(a * b).list() for a in Y for b in Y])
    tab = table[:, sel] * inv
    assert tab * G == table and not tab[:, 0]
    M = tab[:, 1:].change_ring(ZZ)
    # Rows (i,j) give products Y_i Y_j. Columns j of L give multiplication by Y_j.
    L = matrix(
        ZZ,
        m * m,
        m,
        [M[m * i + j, l] for i in range(m) for l in range(m) for j in range(m)],
    )
    unit = matrix(ZZ, m * m, 1, identity_matrix(ZZ, m).list())

    def profile(T, n):
        values = [a.valuation(2) for a in T.elementary_divisors()[:n]]
        assert len(values) == n and max(values) < N
        return [v for v in values if v]

    b = {21529: 6, 27809: 3}[p]
    assert profile(M, m) == profile(L, m) == [1] * 4 + [b]
    # The augmented matrix has rank exactly m over Q2 by generic semisimplicity.
    assert profile(L.augment(unit), m) == [1] * 4
    print(p, "curve lengths", b + 4, b, "defect 4")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    for p, c in DATA.items():
        field(p, c)
        D, B, S = block(p, c)
        words, Y = monomials(S)
        shape(p, c[-1], S, Y)
        if c[-1] > 2:
            point(p, lift(D, B, 9), words, 9)
