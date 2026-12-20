#!/usr/bin/env python3
"""Independent commutator directions in cubic products.

Run with Python 3.12 and PARI/GP. The 3431 calculation builds relative
Manin symbols from scratch. For the tower over 431 we check only the
arithmetic of a finite prefix and the later-probe triple. The infinite construction, old projections
and commutator identities are proved in the manuscript.
"""

import subprocess
from itertools import product

from check_7223_symbols import Composite
from check_59471_symbols import (
    add,
    divide,
    echelon,
    flat,
    mul,
    primary,
    restrict,
    shift,
)
from check_squarefree_431 import basis, profile

FIELDS = r"""
K=bnfinit(x^3-x^2+14*x-16,1);
{
if(K.disc!=-3431 || K.cyc!=[2] || !bnfcertify(K),error("3431 field"));
if(#polrootspadic(K.pol,2,70)!=3,error("2"));
for(i=1,8,
  p=[3,5,7,13,23,29,421,701][i];
  if(!isprime(p),error("operator"));
  f=vecsort(apply(a->a.f,idealprimedec(K,p)));
  if(f!=if(p==7 || p==23,[1,2],[3]),error("splitting"));
  if(p!=3 && #f==1,
    if([p%8,kronecker(47,p),kronecker(73,p)]!=[5,-1,-1],error("symbols"))
  )
);
print("3431 field and probes")
}

P=y^3-y-8; K=bnfinit(P,1); un=Mod(6*y-13,P);
roots2=polrootspadic(P,2,90);
dy(a)={my(v=vector(3,j,subst(lift(a),y,roots2[j])));if(vecmin(apply(t->padicprec(t,2),v))<3,error("precision"));apply(t->lift(t)%8,v)};
bit(a,p)={my(z=nfmodpr(K,a,p));if(!z,error("nonunit"));if(z^((p.p^p.f-1)/2)==1,0,1)};
{
if(K.disc!=-431 || !bnfcertify(K) || K.no!=1,error("431 field"));
if(nfeltnorm(K,un)!=-1 || abs(bnfisunit(K,un)[1])!=1,error("unit"));
if(dy(un)!=[3,1,5] || idealprimedec(K,3)[1].f!=3,error("base"));
r=select(a->a.e==2,idealprimedec(K,431))[1];
Q=[37,9421,14821,15053,123853,186709];
X=[-7*y^2+11*y+9,-35*y^2-209*y+617,221*y^2-73*y-879,
   13*y^2-33*y+9,17*y^2+43*y-175,-243*y^2-545*y+2321];
if(#Set(Q)!=#Q,error("repeated prime"));
for(j=1,#Q,
  q=Q[j];
  if(!isprime(q) || q%8!=5 || kronecker(-431,q)!=-1,error("prime"));
  l=select(a->a.f==2,idealprimedec(K,q))[1];
  z=Mod(X[j],P);
  if(nfeltnorm(K,z)!=-q || dy(z)!=[1,1,3] || bit(z,r) || !bit(un,l),error("reading"));
  for(i=1,#Q,if(bit(Mod(X[i],P),l),error("moving residue",i,j)))
);
print("431 primes ",Q," all 36 moving residues zero");
Q=[37,9421,12653]; X=[X[1],X[2],33*y^2-13*y-127];
for(j=1,3,
  q=Q[j];
  if(!isprime(q) || q%8!=5 || kronecker(-431,q)!=-1,error("extra prime"));
  l=select(a->a.f==2,idealprimedec(K,q))[1];
  z=Mod(X[j],P);
  if(nfeltnorm(K,z)!=-q || dy(z)!=[1,1,3] || bit(z,r) || !bit(un,l),error("extra reading"));
  for(i=1,3,if(bit(Mod(X[i],P),l)!=(i+j==5),error("extra moving residue",i,j)))
);
print("later probes ",Q," moving rows 000 001 010")
}
"""


def field_inputs():
    res = subprocess.run(
        ["gp", "-fq"], input=FIELDS, text=True, capture_output=True, check=True
    )
    assert not res.stderr, res.stderr
    assert res.stdout.splitlines() == [
        "3431 field and probes",
        "431 primes [37, 9421, 14821, 15053, 123853, 186709] all 36 moving residues zero",
        "later probes [37, 9421, 12653] moving rows 000 001 010",
    ]
    print(res.stdout, end="")


def symbols_3431():
    M = Composite(47, 73)
    assert len(M.free) == 593
    T3 = shift(M.hecke(3))
    B = primary(T3)
    assert len(B) == 48

    def trace(p):
        return restrict(M.hecke(p), B)

    d5 = shift(trace(5))
    a, b = trace(7), trace(23)
    generators = [shift(trace(2)), restrict(T3, B), d5, a, b]
    assert profile(generators, len(B)) == [1, 5, 8, 7, 3]
    # Build bases for the powers of the maximal ideal inside End(B).
    space = [[1 << i for i in range(len(B))]]

    def times(space):
        return [mul(g, x) for g in generators for x in space]

    for _ in range(4):
        space = basis(space + times(space))
    powers = []
    for expected in [24, 23, 18, 10, 3, 0]:
        assert len(space) == expected
        powers.append(echelon(map(flat, space))[0])
        space = basis(times(space))

    def inside(x, i):
        return not divide(powers[i], flat(x))[0]

    assert not inside(d5, 2)
    assert not inside(mul(a, d5), 3) and not inside(mul(b, d5), 3)
    u, v = mul(a, a), mul(a, b)
    c = mul(a, u)
    assert inside(add(u, mul(b, b)), 3)
    assert all(not inside(z, 3) for z in [u, v, add(u, v)])
    assert not inside(c, 4)
    assert inside(mul(b, u), 4) and inside(add(c, mul(b, v)), 4)
    print("3431 dimensions 593 -> 48, algebra 24, Hilbert 1 5 8 7 3")
    for p, expected in [(421, (0, 0)), (13, (0, 1)), (29, (1, 0)), (701, (1, 1))]:
        z = add(shift(trace(p)), d5)
        assert inside(z, 2)
        readings = []
        for i, j in product(range(2), repeat=2):
            x = add(z, u) if i else z
            if inside(add(x, v) if j else x, 3):
                readings.append((i, j))
        assert readings == [expected]
        tests = [mul(a, z), mul(b, z)]
        assert tuple(int(any(x)) for x in tests) == expected
        for bit, x in zip(expected, tests, strict=True):
            assert inside(add(x, c) if bit else x, 4)
        print(p, *expected, "trace coordinates, cubic products and full nonvanishing")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    field_inputs()
    symbols_3431()
