"""Three marked mod-four probes at 431 over Q(sqrt(-31)). Sage 10.9, GP 2.15.

Run OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_four.py in this directory.
Recomputes the symbol action. The note proves the cocycle and local arguments.
"""

from ast import literal_eval
from itertools import product
import json
from pathlib import Path
from subprocess import run

import numpy as np
from sage.all import EllipticCurve, GF, Integers, PolynomialRing, matrix, vector
from check_bianchi_full import DETECT, Ring, b, ext


LIST = DETECT[31] + [(31, 16)]
Z = Integers(4)
GP = r"""
test(L)={
  my(f=x^3-x-8,g=x^2-x+8,P=polcompositum(f,g)[1],M=nfinit(P));
  my(r=Mod(nfisincl(f,P)[1],P),o=Mod(nfisincl(g,P)[1],P),pi=19+2*o);
  my(z=166+96*r+44*r^2+o*(11+7*r+3*r^2),
     w=-182144295+97425486*r-6122862*r^2+o*(-42619712-24236305*r+20282807*r^2));
  if(norm(z)!=8*431^2 || norm(w)!=431*31^2,error("support"));
  my(a=(r^2-1)/4,d=3*a^2+a/2,B=-69*r^2-149*r-255,A=9*r^2+4*r-19,C=2*r^2+11*r-8);
  if(a^3+a^2/4!=1 || A^2-B!=C^2*d || norm(B)!=961^2 || norm(d)!=(431/16)^2,error("norm"));
  my(T,m,e);
  for(i=1,6,T=idealprimedec(M,2)[i];e=lift(nfmodpr(M,o,T));
    if(idealval(M,z,T)!=1-e || idealval(M,w,T),error("dyadic")));
  for(i=1,2,T=idealprimedec(M,31)[i];e=T.f-1;
    if(idealval(M,z,T)||idealval(M,w,T)!=e||idealval(M,B,T)!=2*e|| (e&&idealval(M,A,T)),error("31")));
  for(i=1,4,T=idealprimedec(M,431)[i];e=(lift(nfmodpr(M,o,T))==206);
    if(idealval(M,z,T)!=e||idealval(M,w,T)!=e*(T.e==1),error("level"));
    if(T.e==2,
      if(idealval(M,r+12,T)!=1||nfmodpr(M,z/(r+12)^e,T)^215!=(-1)^(1-e)||
         nfmodpr(M,w,T)^215!=-1||nfmodpr(M,pi/(-431)^e,T)^215!=(-1)^e,error("sign"))));
  for(i=1,#L,
    my(p=L[i][1],j=L[i][2],V=select(t->j<0||idealval(M,o-j,t)>0,idealprimedec(M,p)));
    T=V[1];if(#V==2&&V[2].f>T.f,T=V[2]);
    if(T.f!=if(j<0,2,1)*if(#V==1,3,2),error("orbit"));
    my(chi=if(j<0,kronecker(431,3),kronecker(19+2*j,p)));
    print([(1-chi)/2,apply(u->if(idealval(M,u,T),error("unit"));if(nfmodpr(M,u,T)^((p^T.f-1)/2)==1,0,1),
                          [z,if(p==31,w/(2*o-1),w)])]);
  );
  my(R=Mod(x,f),H=9*R^2+4*R-19,J=2*R^2+11*R-8,V=-69*R^2-149*R-255);
  my(D=3*((R^2-1)/4)^2+(R^2-1)/8);
  for(i=1,3,my(k=polrootspadic(f,2,20)[i]);
    print(apply(u->lift(subst(lift(u),x,k))%128,[R,V,16*D,H,J])));
  for(i=1,2,print(apply(u->lift(subst(lift(u),x,Mod(if(i==1,24,-12),431))),[V,H,J,D])));
  if(liftall(Mod(1,31^2)*((x+23+27*31)*(x^2+101*x+590)-f))!=0,error("factor"));
};
"""


def field():
    primes = [[p, -1 if a is None else a] for p, a in LIST]
    proc = run(["gp", "-fqs", "256M"], input=GP + "test(%s)\n" % primes,
               capture_output=True, check=True, text=True)
    assert not proc.stderr, proc.stderr
    rows = list(map(literal_eval, proc.stdout.splitlines()))
    assert len(rows) == 20
    assert sorted(rows[-5:-2]) == [[59, 109, 112, 58, 51], [77, 35, 16, 18, 25],
                                  [120, 105, 1, 13, 32]]
    assert rows[-2:] == [[387, 89, 115, 27], [217, 367, 148, 0]]
    assert [pow(x, 215, 431) for x in (387, 217, 367, 2*(89+115*108))] == [430, 1, 430, 1]
    return rows[:-5]


def derivative(p):
    """Trace of the fourth-root cocycle times arithmetic Frobenius, before w."""
    q = p*p if p == 3 else p
    rotation = p in (3, 5, 19)
    k = GF(p**(24 if rotation else 8), "z")
    X = PolynomialRing(k, "X").gen()
    r = (X**3-X-8).roots(multiplicities=False)
    assert len(r) == 3
    a = [(t*t-1)/4 for t in r]
    E = EllipticCurve(k, [0, 1/k(4), 0, 0, -1])

    def half(i):
        s = a[i]
        u = (s-a[(i+1) % 3]).sqrt()
        v = (s-a[(i+2) % 3]).sqrt()
        return E(s+u*v, u*v*(u+v))

    P, Q = half(0), half(1)
    co = {i*P+j*Q: vector(Z, [i, j]) for i, j in product(range(4), repeat=2)}
    assert len(co) == 16
    M = matrix(Z, [co[E(T[0]**q, T[1]**q)] for T in (P, Q)]).transpose()
    assert M.det() == Z(q) and int(M.trace()) % 2 == int(rotation)
    J = matrix(Z, [[0, 1], [-1, 0]])
    U = [P, Q, P+Q]
    assert all(2*T == E(s, 0) for T, s in zip(U, a))
    N = [co[T].column()*co[T].row()*J for T in U]
    D = [T[0]-s for T, s in zip(U, a)]
    assert all(d*d == 3*s*s+s/2 for d, s in zip(D, a))
    A = [9*t*t+4*t-19 for t in r]
    C = [2*t*t+11*t-8 for t in r]
    B = [-69*t*t-149*t-255 for t in r]
    if p == 31:
        # Fix a fourth root of -31. Reduce B/(-31) on the degree-two orbit.
        assert B.count(0) == 2
        for i, t in enumerate(r):
            if not B[i]:
                assert not t**2-(-8*t-1)
                B[i] = -220*t-1305
    W = [v.sqrt().sqrt() for v in B]
    j = P.weil_pairing(Q, 4)
    assert j*j == -1
    R = matrix(Z, 2, 2)
    # Store one choice per index. Two calls to sqrt can give opposite roots.
    H = [(A[i]+W[i]**2).sqrt() for i in range(3)] if rotation else []
    for i in range(3):
        l = r.index(r[i]**q)
        m = [j**n for n in range(4)].index(W[i]**q/W[l])
        R += m*N[l]
        if rotation:
            dst = H[l] if m % 2 == 0 else C[l]*D[l]/H[l]
            assert H[i]**q in (dst, -dst)
            if H[i]**q != dst:
                R += 2*matrix.identity(Z, 2)
    return int((R*M).trace())


def symbols():
    base = b.ops[:]
    try:
        b.ops.extend(q for q in DETECT[31] if q not in base)
        A, m = b.run31()
        return np.vstack([A[:len(base)], A[-2:]]), m, np.array([A[b.ops.index(q)] for q in LIST])
    finally:
        b.ops[:] = base


def binary_products(P, I, ops, V):
    """The socle basis in (15) and the multiplication ranks in (18)."""
    def gf(rows):
        return matrix(GF(2), (rows % 2).tolist())

    def mul(u, v):
        return np.einsum("i,j,ijk->k", u, v, P) % 2

    e = np.eye(18, dtype=np.int64)
    assert np.array_equal(I, e[0])
    f, X, Y = ops[8:11] % 2
    z = mul(f, X)
    inv = I
    for _ in range(3):
        inv = (I + mul(inv, z)) % 2
    assert np.array_equal(mul(inv, I+z), I)
    a = (mul(mul(f, I+Y), inv) + I) % 2
    basis = [ops[0]-I, mul(I+a, X), Y, V[0]-I]
    rows = np.array([mul(a, v) for v in basis])[:, :10]
    assert not rows[:, :4].any()
    assert rows[:, 4:].tolist() == [[int(c) for c in r] for r in
                                    ("000100", "000011", "000010", "011001")]
    sq = gf(P[1:, 1:].reshape(-1, 18)).row_space()
    assert sq == gf(np.vstack([e[5]+e[6], e[7:10], e[11:]])).row_space()
    assert np.array_equal((V[0]-V[1]) % 2, e[10])
    cube = np.einsum("ai,ijk->ajk", np.array(sq.basis_matrix(), dtype=int), P)
    assert gf(cube[:, 1:].reshape(-1, 18)).row_space() == gf(e[[15, 17]]).row_space()
    m = P[10, [1, 2, 3, 4, 5, 8, 9]] % 2
    assert [np.flatnonzero(row).tolist() for row in m] == [
        [13, 14, 16], [11, 13, 16], [11, 13, 14], [12], [14], [15, 17], [17]]
    assert gf(m).rank() == 7


def layers(P, exp):
    """Integer row lattices for the ideals 2 m^j L in the Smith presentation."""
    from sage.all import ZZ, block_matrix, diagonal_matrix, identity_matrix

    orders = diagonal_matrix(ZZ, [2**int(i) for i in exp])
    e = identity_matrix(ZZ, len(exp))
    mats = [2*e] + [matrix(ZZ, m.tolist()) for m in P[1:]]
    assert not P[4:, :, :4].any()
    ideal = (2*e[4:]).stack(orders).row_module(ZZ)
    first = 2*e[4:10]
    first[0, 4], first[1, 6], first[2, 6] = 4, 2, 4
    for j, length in enumerate([16, 14, 8, 4, 2, 0]):
        H = ideal.basis_matrix()
        assert abs(H.det()) * 2**length == orders.det()
        if j:
            assert ideal == (2**(j-1)*first).stack(orders).row_module(ZZ)
        if length:
            ideal = block_matrix([H*M for M in mats] + [orders], ncols=1).row_module(ZZ)
    print("Successive kernels on 2L have dimensions 2, 6, 4, 2, 2.")


MIXED = r"""
oddpart(M,T,v)={
  my(x1=v/2^idealval(M,v,T));
  forstep(i=1,7,2,if(idealval(M,x1-i,T)>=3,return(i)));
  error("dyadic residue");
};
test(L)={
  my(f=x^3-x-8,g=x^2-x+8,P=polcompositum(f,g)[1],M=nfinit(P));
  my(r=Mod(nfisincl(f,P)[1],P),o=Mod(nfisincl(g,P)[1],P),pi=19+2*o);
  my(z=166+96*r+44*r^2+o*(11+7*r+3*r^2),u=13-6*r,v=69*r^2+149*r+255);
  my(H=[Mod(-2,P),z*pi*v,u*o*pi],T,j,p,e);
  if(apply(h->norm(h),H)!=[64,8*431^5*31^4,8^3*431^3],error("support"));
  for(i=1,2,T=idealprimedec(M,31)[i];
    if(apply(h->idealval(M,h,T),H)!=[0,2*(T.f-1),0],error("31 inertia")));
  for(i=1,6,T=idealprimedec(M,2)[i];
    e=1-lift(nfmodpr(M,o,T));j=if(idealval(M,r,T),0,oddpart(M,T,r));
    if(apply(h->idealval(M,h,T),H)!=[1,e,3*e],error("dyadic valuations"));
    print([e,j,oddpart(M,T,pi),apply(h->oddpart(M,T,h),H)]));
  for(i=1,4,T=idealprimedec(M,431)[i];if(T.e==2,
    e=(lift(nfmodpr(M,o,T))==206);
    if(idealval(M,r+12,T)!=1||apply(h->idealval(M,h,T),H)!=[0,3*e,2*e],error("tame"));
    print([e,apply(h->if(nfmodpr(M,h/(r+12)^idealval(M,h,T),T)^215==1,0,1),H)])));
  for(i=1,#L,
    p=L[i][1];j=L[i][2];
    my(V=select(t->j<0||idealval(M,o-j,t)>0,idealprimedec(M,p)));
    T=V[1];if(#V==2&&V[2].f>T.f,T=V[2]);
    if(T.f!=if(j<0,2,1)*if(#V==1,3,2),error("orbit"));
    my(R=if(p==31,2*o-1,1));
    print(apply(h->my(h0=h/R^idealval(M,h,T));if(idealval(M,h0,T),error("unit"));
      if(nfmodpr(M,h0,T)^((p^T.f-1)/2)==1,0,1),H)));
};
"""


def mixed_field():
    primes = [[p, -1 if a is None else a] for p, a in LIST]
    proc = run(["gp", "-fqs", "256M"], input=MIXED + "test(%s)\n" % primes,
               capture_output=True, check=True, text=True)
    assert not proc.stderr, proc.stderr
    rows = list(map(literal_eval, proc.stdout.splitlines()))
    assert len(rows) == 8 + len(LIST) == 23
    assert sorted(rows[:6]) == [
        [0, 0, 5, [7, 3, 1]], [0, 3, 5, [7, 3, 7]], [0, 5, 5, [7, 3, 3]],
        [1, 0, 3, [7, 3, 7]], [1, 3, 3, [7, 5, 1]], [1, 5, 3, [7, 3, 5]]]
    assert sorted(rows[6:8]) == [[0, [1, 0, 0]], [1, [1, 0, 1]]]
    return rows[8:]


def mixed(P, T, V, signs, E):
    """One functional on the second kernel, in the basis 1, U, V, UV."""
    from sage.all import kronecker

    J = np.array([[1, 0, 0, 0], [0, 0, 3, 2], [2, 1, 0, 1], [2, 1, 1, 3],
                  [0, 0, 2, 0], [0, 0, 3, 0], [0, 0, 3, 1], [0, 0, 0, 3]]
                 + [[0]*4]*10)
    # Product of basis monomials indexed by bit sets, U^2=2U and V^2=2V.
    def mul(x, y):
        out = np.zeros(4, dtype=int)
        for i, j in product(range(4), repeat=2):
            out[i | j] += x[i]*y[j]*(1 << (i & j).bit_count())
        return out % 4

    def twist(x, m, n):
        if m:
            x = mul(x, [1, 1, 0, 0])
        if n:
            x = mul(x, [1, 0, 1, 0])
        return x % 4

    assert matrix(GF(2), J.tolist()).rank() == 4
    assert np.array_equal(P @ J % 4, [[mul(x, y) for y in J] for x in J])
    assert np.array_equal(2*J[7] % 4, [0, 0, 0, 2])
    assert not (2*(J[5]+J[6]+J[7]) % 4).any()
    for (p, j), bits, row in zip(LIST, mixed_field(), T):
        a = int(E.ap(p))
        if j is None:
            a = a*a-2*p
        m = p % 4 == 3 and j is not None
        n = kronecker(431 if j is None else 19+2*j, p) == -1
        expect = twist(np.array([a]+[2*i for i in bits]), m, n)
        assert np.array_equal(row @ J % 4, expect)
    for e, sign, mark in zip((1, 0), signs, V):
        assert np.array_equal(sign @ J % 4, twist(np.array([-1, 2, 2*e, 2*e]), 1, e))
        assert np.array_equal(mark @ J % 4, [1, 0, 3, 2])
    print("Mixed quotient matches 14 detectors, 31, both signs and both units. Length 25.")


def compare(ops, m, traces):
    U = Ring(ops, m, 7, [0, 8, 9, 10])
    coord, _, exp, basis = ext(U, U.close(U.el)[0], U.el)
    data = json.loads((Path(__file__).parent.parent / "data/bianchi-marks/minus31.json").read_text())
    assert exp.tolist() == data["exponents"] == [7]*4 + [6, 5, 4, 3, 2, 2] + [1]*8
    assert coord(U.emb(U.A)).tolist() == data["operators"]
    P = np.array([coord((q // (U.mod // U.m)) @ basis) for q in basis])
    assert P.tolist() == data["products"]
    I = coord(U.emb(U.I))[0]
    assert I.tolist() == data["unit"]
    T = coord(U.emb(traces))
    V = coord(U.emb(U.root()[0]))
    binary_products(P, I, coord(U.emb(U.A)), V)
    signs = -coord(U.emb(ops[-2:]))
    # Additive columns for the constant and the two linear coefficients.
    d = np.array([1, 0, 2, 2] + [0]*14)
    s = np.array([0, 3, 2, 3, 0, 1, 1] + [0]*11)
    y = np.array([0, 1, 0, 1, 1] + [0]*13)
    assert I @ d % 4 == 1 and not ((P @ d - np.outer(d, d)) % 4).any()
    for v, c in ((s, 2), (y, 0)):
        assert I @ v % 4 == 0 and not (v[10:]).any()
        assert not ((P @ v - np.outer(d, v) - np.outer(v, d) - c*np.outer(v, v)) % 4).any()
    assert list(signs @ d % 4) == [3, 3] and list(V @ d % 4) == [1, 1]
    assert list(signs @ s % 4) == [1, 2] and list(signs @ y % 4) == [0, 0]
    assert list(V @ s % 4) == [3, 3] and list(V @ y % 4) == [1, 3]
    assert sum(np.minimum(exp, 2)) == 28
    rad = np.eye(18, dtype=np.int64) - np.outer(d % 2, I)
    square = np.einsum("ai,bj,ijk->abk", rad, rad, P).reshape(-1, 18)[:, :10] % 2
    assert not square[:, :4].any()
    assert matrix(GF(2), square.tolist()).rank() == 4
    assert not (square @ np.stack([s, y], axis=1)[:10] % 2).any()
    assert matrix(GF(2), [v[4:10].tolist() for v in (s, y)]).rank() == 2
    E = EllipticCurve([1, 0, 0, 0, -1])
    assert E.discriminant() == -431 and E.ap(431) == -1
    deriv = {p: derivative(p) for p, _ in LIST}
    assert [deriv[p] for p in (3, 5, 7, 19, 47, 67, 71, 101, 31)] == [2, 2, 2, 3, 0, 2, 0, 3, 0]
    for (p, j), (bit, (u, v)), t in zip(LIST, field(), T):
        a = int(E.ap(p))
        if j is None:
            a = a*a-2*p
        assert t @ d % 4 == a % 4
        assert t @ s % 4 == (a*bit+2*u) % 4
        assert t @ y % 4 == (deriv[p]+2*v) % 4
    layers(P, exp)
    mixed(P, T, V, signs, E)


if __name__ == "__main__":
    compare(*symbols())
