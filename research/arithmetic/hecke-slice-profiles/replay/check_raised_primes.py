#!/usr/bin/env python3
"""Check the cubic inputs and a vanishing corrected norm bit without Hecke data.

Run with Python 3 and PARI/GP. The dyadic order is always 3,1,5 for eta.
"""

import json
import subprocess
from collections import Counter
from itertools import product

GP = r"""
bits(a)={my(v=valuation(a,2));if(padicprec(a,2)<v+3,error("precision"));[v,lift(a/2^v)%8]};
at(a,j)=subst(lift(a),y,roots2[j]);
bit(a,p)={my(z=nfmodpr(K,a,p));if(!z,error("nonunit"));if(z^((p.p^p.f-1)/2)==1,0,1)};
{
for(i=1,3,
  p=[503,1559,1607][i]; q=[37,37,11][i];
  P=[y^3-13*y-20,y^3+y^2-30*y+56,y^3+y^2-18*y-40][i]; K=bnfinit(P,1);
  un=Mod([-8*y^2+14*y+83,220*y^2+726*y-5039,363*y^2-611*y-5083][i],P);
  z=Mod([-3*y^2+y+49,63*y^2+193*y-1543,71*y^2+403*y+607][i],P);
  roots2=polrootspadic(P,2,100);
  if(!isprime(p)||p%24!=23||K.disc!=-p||!bnfcertify(K)||K.no!=1||#roots2!=3,error("cubic"));
  if(nfeltnorm(K,un)!=-1||abs(bnfisunit(K,un)[1])!=1,error("fundamental unit"));
  order=vecsort(vector(3,j,bits(at(un,j))[2]),,1);
  roots2=vector(3,j,roots2[order[[2,1,3][j]]]);
  if(vector(3,j,bits(at(un,j)))!=[[0,3],[0,1],[0,5]],error("dyadic ordering"));
  if(!isprime(q)||kronecker(-p,q)!=-1||kronecker(3,q)!=1,error("q"));
  if(nfeltnorm(K,z)!=-kronecker(-1,q)*q,error("simple prime"));
  r=select(a->a.e==2,idealprimedec(K,p))[1]; l=select(a->a.f==2,idealprimedec(K,q))[1];
  if(bit(un,r)||!bit(-1,r)||!bit(un,l)||bit(z,l)||bit(z,r)||bit(-q,r),error("row"));
  print([p,q,vector(3,j,bits(at(z,j))[2]),select(t->idealprimedec(K,t)[1].f==3,[3,5,7,11,13])]);
)
}
A=-1607*z;B=11*z;
c=Mod(-42556400366488846672144975524443322070259885*y^2+96901028725806160639907501110125819842284599*y+477715315680901782878015448116227871441692762,P)/2;
d=Mod(8661319521240146937932379592981019020622759487*y^2-14819116825572461398518490226189995121673194489*y-120157857126223309535510038150536432248759087612,P)/3214;
{
if(c^2-A*d^2!=B||denominator(nfalgtobasis(K,2*c))!=1,error("integral norm"));
print([bit(A,l),bit(2*c,l)]);
for(j=1,3,
  print(vecsort(vector(2,m,if(j!=2,
    bits(at(c,j)+(-1)^m*at(d,j)*sqrt(at(A,j))),
    bits(2*at(c,j)+(-1)^m*2*sqrt(at(B,j)))))))
)
}
P=y^3-17*y-32; K=bnfinit(P,1);p=1999;q=17;
roots2=polrootspadic(P,2,100);
un=Mod(-y^2+3*y+9,P);z=Mod(-27*y^2+63*y+277,P);
{
if(!isprime(p)||K.disc!=-p||!bnfcertify(K)||K.no!=5||#roots2!=3,error("class number five"));
if(nfeltnorm(K,un)!=-1||abs(bnfisunit(K,un)[1])!=1,error("fundamental unit"));
order=vecsort(vector(3,j,bits(at(un,j))[2]),,1);
roots2=vector(3,j,roots2[order[[2,1,3][j]]]);
if(vector(3,j,bits(at(un,j)))!=[[0,3],[0,1],[0,5]],error("dyadic ordering"));
if(!isprime(q)||kronecker(-p,q)!=-1||!isprime(59)||kronecker(59,q)!=1,error("q"));
r=select(a->a.e==2,idealprimedec(K,p))[1]; l=select(a->a.f==2,idealprimedec(K,q))[1];
m=select(a->a.f==1,idealprimedec(K,q))[1];
if(bnfisprincipal(K,m,0)[1]==0||idealhnf(K,z)!=idealpow(K,m,5),error("ideal"));
if(bit(un,r)||!bit(-1,r)||!bit(un,l)||bit(z,l)||bit(z,r)||bit(-q,r),error("row"));
print([p,q,vector(3,j,bits(at(z,j))[2]),select(t->idealprimedec(K,t)[1].f==3,[3,5,7,11,13,59])]);
}
"""


def main():
    job = subprocess.run(
        ["gp", "-fq"], input=GP, text=True, capture_output=True, check=True
    )
    if job.stderr:
        raise ValueError(job.stderr)
    results = [json.loads(line) for line in job.stdout.splitlines()]
    assert results == [
        [503, 37, [5, 7, 1], [3, 7, 11, 13]],
        [1559, 37, [5, 5, 3], [3, 5, 11, 13]],
        [1607, 11, [1, 3, 1], [3]],
        [0, 1],
        [[0, 5], [0, 7]],
        [[2, 3], [8, 1]],
        [[0, 1], [0, 3]],
        [1999, 17, [1, 5, 3], [5, 11, 13, 59]],
    ], results

    # Both component choices work. The exceptional valuations are even.
    def reading(a):
        return int(a in (5, 7))  # Hilbert symbol against -2

    for (_, a), (_, b) in product(results[4], results[6]):
        assert reading(a) ^ reading(b) == 1
        assert reading(a) ^ reading(b) ^ results[3][1] * (reading(3) ^ reading(5)) == 0
    print("Cubic rows, moving bit and dyadic norm data", results)

    # Count normalized ray coordinates conditioned on inertness and
    # nonzero old trace. This checks the combinatorics, not equidistribution.
    count = Counter()
    for i, g, n in product((1, 2), product((0, 1), repeat=3), (0, 1)):
        q8 = (-1) ** (n + 1) * 5 ** sum(g) % 8
        count[q8, sum(g) - g[i]] += 1
    assert all([count[q, k] for k in range(3)] == [2, 4, 2] for q in (1, 3, 5, 7))
    print("Ray coordinates per odd class modulo eight", [2, 4, 2])


if __name__ == "__main__":
    main()
