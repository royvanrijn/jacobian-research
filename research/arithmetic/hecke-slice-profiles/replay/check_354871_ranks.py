#!/usr/bin/env python3
"""All 952 Frobenius elements for the squared action at 354871.

Python 3 and PARI/GP 2.15.4. The field certificate check_order17_orbits.py
supplies the polygon and unit. This check uses the cyclic presentation,
not modular symbols. It counts group elements, not conjugacy classes with
equal weights. The distribution among primes uses Chebotarev.
"""
import json
import subprocess
from collections import Counter
from fractions import Fraction


PROGRAM = r"""
{
  K=bnfinit(x^2-x+(1+354871)/4,1);
  if(!bnfcertify(K)||K.cyc!=[476]||K.disc!=-354871,error("class group"));
  e2=bnfisprincipal(K,idealprimedec(K,2)[1],0)[1];
  e7=bnfisprincipal(K,idealprimedec(K,7)[1],0)[1];
  if(e2!=17 || e7!=453 || gcd(e7,476)!=1,error("class marks"));
  e37=bnfisprincipal(K,idealprimedec(K,37)[1],0)[1];
  if((419^2+354871)!=4*2^9*7*37 || (e7^2-e37^2)%17,error("equal traces"));
  if(kronecker(7,11)!=-1 || kronecker(37,11)!=1,error("genus bits"));
  a37=lift(Mod(e37,476)/e7);
  bits=[1,7,5,3,5,5,1,5,5,5,1,1,1,1,3,1,1];
  factors=factor(Mod(polcyclo(17),2))[,1];
  for(i=1,#factors,
    z=Mod(x,factors[i]); one=z^0;
    E=sum(j=0,16,(bits[j+1]\2%2)*z^j);
    G=sum(j=0,16,((bits[j+1]^2-1)\8%2)*z^j);
    lam=(E*G^16+G*E^16)/(E*E^16);
    \\ z is the fourth power of the chosen value of psi at 7.
    w=z^13; t=w+w^16;
    if(w^4!=z || t^16!=t,error("character"));
    \\ X on h,j,Xh,Xj,hj,j^2,Xhj,Xj^2. The class parameter c-1
    \\ may differ in higher order, which disappears on squaring.
    X=matrix(8,8);
    X[3,1]=1; X[4,2]=1; X[5,3]=lam; X[5,4]=lam; X[6,4]=lam;
    X[7,5]=1; X[8,6]=1;
    U=one*(1+X);
    if(U^4!=matid(8),error("class action"));
    R=vector(952);
    for(j=0,951,
      if(j<476,
        a=w^(j%17); V=U^((e7*j)%4);
        T=a*V+a^16*V^3; t0=a+a^16,
        T=one*matrix(8,8); t0=0);
      D=(T-t0)^2;
      if(D[1..4,]!=0*D[1..4,] || D[,5..8]!=0*D[,5..8],error("layer map"));
      R[j+1]=matrank(D[5..8,1..4]));
    if(R[2]!=matrank(X^2) || R[a37+1]!=0,error("ranks at 7 and 37"));
    print([Vec(liftall(minpoly(t,y))),R]));
}
"""


def main():
    run = subprocess.run(
        ["gp", "-fq"], input=PROGRAM, text=True, capture_output=True, check=True
    )
    if run.stderr:
        raise RuntimeError(run.stderr)
    results = sorted(map(json.loads, run.stdout.splitlines()))
    if [v[0] for v in results] != [[1, 0, 0, 1, 1], [1, 1, 1, 1, 1]]:
        raise ValueError("unexpected T7 polynomials")
    for row, (poly, ranks) in enumerate(results):
        expected = [4 * row * int(j < 476 and j % 2 == 1 and j % 17 != 0)
                    for j in range(952)]
        if ranks != expected:
            raise ValueError("Frobenius test")
        counts = Counter(ranks)
        active = {i for i in range(476) if ranks[i]}
        # A nonempty support in the rotations has no reflection period.
        periods = [j for j in range(476) if {(i + j) % 476 for i in active} == active]
        if active and periods != list(range(0, 476, 34)):
            raise ValueError("rotation periods")
        degree = 952 // len(periods) if active else 1
        print(poly, dict(counts), "density", Fraction(counts[4], 952), "degree", degree)


if __name__ == "__main__":
    main()
