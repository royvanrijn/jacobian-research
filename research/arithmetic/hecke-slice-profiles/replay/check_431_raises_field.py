#!/usr/bin/env python3
"""Cubic inputs and one relative norm for the 431 raises. No Hecke input.

Run with Python 3 and PARI/GP. The small matrix test checks the
four entries of the ordered equation over F2.
"""

import json
import subprocess

GP = r"""
P=y^3-y-8; K=bnfinit(P,1);
un=Mod(6*y-13,P);
roots2=polrootspadic(P,2,90);
bits(a)={my(v=valuation(a,2));if(padicprec(a,2)<v+3,error("precision"));[v,lift(a/2^v)%8]};
at(a,j)=subst(lift(a),y,roots2[j]);
bit(a,p)={my(z=nfmodpr(K,a,p));if(!z,error("nonunit"));if(z^((p.p^p.f-1)/2)==1,0,1)};
{
if(K.disc!=-431 || !bnfcertify(K) || K.no!=1 || #roots2!=3,error("cubic"));
if(nfeltnorm(K,un)!=-1 || abs(bnfisunit(K,un)[1])!=1,error("unit"));
if(vector(3,j,bits(at(un,j)))!=[[0,3],[0,1],[0,5]],error("dyadic ordering"));
r=select(a->a.e==2,idealprimedec(K,431))[1];
if(bit(un,r)!=0 || bit(-1,r)!=1,error("level bit"));
if(idealprimedec(K,3)[1].f!=3,error("cubic mod 3"));
for(i=1,4,
  q=[13,37,181,373][i];
  z=Mod([y^2+y-7,-7*y^2+11*y+9,-19*y^2+37*y+9,-9*y^2-5*y+53][i],P);
  if(!isprime(q)||q%24!=13||kronecker(-431,q)!=-1,error("q"));
  if(nfeltnorm(K,z)!=-q,error("simple prime"));
  a=select(l->l.f==2,idealprimedec(K,q))[1];
  if(!bit(un,a)||bit(z,a)||bit(z,r)||bit(-q,r),error("row normalisation"));
  print([q,vector(3,j,bits(at(z,j))[2])]);
  if(q==37,
    A=-431*z;B=-37*z;
    c=Mod(161416186*y^2-800651294*y+577458330,P);
    d=Mod(3975026105*y^2+8098133283*y+21121194397,P)/431;
    if(c^2-A*d^2!=B,error("norm"));
    h=Mod(y^2-y-2,P)/2;
    if(abs(nfeltnorm(K,h))!=2||denominator(nfalgtobasis(K,h))!=1,error("correction"));
    print(vector(3,j,bits(at(h,j))));
    for(j=1,3,
      print(vecsort(vector(2,m,if(j<3,
        bits(at(c,j)+(-1)^m*at(d,j)*sqrt(at(A,j))),
        bits(2*at(c,j)+(-1)^m*2*sqrt(at(B,j)))))))
  )))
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
        [13, [1, 7, 5]],
        [37, [1, 1, 3]],
        [[0, 3], [0, 5], [1, 7]],
        [[0, 5], [0, 7]],
        [[0, 5], [0, 7]],
        [[1, 1], [1, 3]],
        [181, [1, 7, 5]],
        [373, [5, 3, 5]],
    ]
    print("Cubic rows, norm and corrections", results)
    # Bits 1,2,4,8 are the entries in row-major order.
    e, f, g, identity = 2, 4, 15, 9

    def times(a, b):
        return sum(
            (sum(((a >> (2 * i + k)) & (b >> (2 * k + j)) & 1) for k in range(2)) % 2)
            << (2 * i + j)
            for i in range(2)
            for j in range(2)
        )

    def span(*cols):
        V = {0}
        for col in cols:
            V |= {z ^ col for z in V}
        return V

    for name, n, m in [("175", f, g), ("113", g, g), ("535", f, identity)]:
        W = span(times(e, g), e, n)
        assert len(W) == 8 and identity not in W
        assert (times(n, m) in W) == (name != "175")
        assert len(span(e, n, times(e, g), times(n, e))) == 16
    print("PASS ordered matrix ranks and complementary lines")


if __name__ == "__main__":
    main()
