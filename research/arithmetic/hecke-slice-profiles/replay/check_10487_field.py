#!/usr/bin/env python3
"""Verify the quartic reading at 10487, using only field arithmetic.

Python 3.12 and PARI/GP 2.15.4. No table of Hecke operators is used.
The trace, relative norm and two ideal corrections are exact. At 2
the output lists valuation and odd part modulo eight for both signs.
"""

import json
import subprocess

GP = r"""
{
P=y^3-y^2+2*y-40; K=bnfinit(P,1);
pol=y^6+10*y^4+25*y^2+41948; L=bnfinit(pol,1);
if(!isprime(10487)||K.disc!=-10487||K.no!=1||L.no!=27||!bnfcertify(K)||!bnfcertify(L),error("fields"));
u=-22749529*y^2-362012235*y+1583996347;
if(nfeltnorm(K,u)!=-1||abs(bnfisunit(K,Mod(u,P))[1])!=1,error("unit"));
r0=-(3*y^4+25*y^2)/2128+169/532;
rr=[r0-y/2,r0+y/2,1-2*r0];
if(#Set(rr)!=3||!polisirreducible(pol)||vector(3,i,subst(P,y,Mod(rr[i],pol)))!=[0,0,0],error("normal closure"));
U=vector(3,i,subst(u,y,Mod(rr[i],pol)));
if(U[1]*U[2]*U[3]!=-1,error("conjugates"));
if(matdet(matrix(3,3,i,j,bnfisunit(L,U[j])[i]))%2==0,error("unit basis"));
a=Mod(299927/2128*y^5+96021/152*y^4-19676319/2128*y^3+13430919/152*y^2-73570582/133*y+47749063/19,pol);
b=Mod(5896089405847/1064*y^5-9086664752569/304*y^4-166014083577493/1064*y^3+255849974081997/304*y^2+3240971164667861/532*y-2497385675396383/76,pol);
if(a^2-U[3]*b^2!=U[2]||denominator(nfalgtobasis(L,2*a))!=1,error("integral unit norm"));
z3=Mod(-283441/2*y^2-729347/2*y-1586488,P);
z4=Mod(397/4256*y^5-3681/32*y^4-11233/4256*y^3+103637/32*y^2+112409/1064*y-1011785/8,pol);
if(denominator(nfalgtobasis(K,z3))!=1||abs(nfeltnorm(K,z3))!=2,error("first correction"));
if(denominator(nfalgtobasis(L,z4))!=1||abs(nfeltnorm(L,z4))!=2^27,error("second correction"));
rt=polrootspadic(pol,2,200);
if(#rt!=6,error("dyadic splitting"));
for(i=1,6,
  r=rt[i];ul=vector(3,k,subst(lift(U[k]),y,r));l=vector(3,k,lift(ul[k])%8);
  if(vecmin(vector(3,k,padicprec(ul[k],2)))<3,error("unit precision"));
  aa=subst(lift(a),y,r);bb=subst(lift(b),y,r);
  c3=subst(lift(z3),y,subst(rr[1],y,r));c4=subst(lift(z4),y,r);
  w3=vector(2,k,if(l[1]==1,(-1)^k*sqrt(ul[1]),(-1)^k*2*sqrt(-ul[1])));
  w4=vector(2,k,if(l[3]==1,aa+(-1)^k*bb*sqrt(ul[3]),2*(aa+(-1)^k*sqrt(ul[2]))));
  vals=concat([c3,c4],concat(w3*c3,w4*c4));
  print([lift(r)%256,l,vector(6,k,my(t=vals[k],v=valuation(t,2));if(padicprec(t,2)<v+3,error("precision"));[v,lift(t/2^v)%8])]))
}
"""


def main():
    job = subprocess.run(
        ["gp", "-fqs", "256M"], input=GP, text=True, check=True, capture_output=True
    )
    if job.stderr:
        raise ValueError(job.stderr)
    rows = [json.loads(row) for row in job.stdout.splitlines()]
    if sorted(r[0] for r in rows) != [22, 33, 55, 201, 223, 234]:
        raise ValueError(rows)
    for root, units, entries in rows:
        c3, c4, *local = entries
        if sorted(units) != [1, 1, 7] or any(v % 2 for v, _ in local):
            raise ValueError((root, units, entries))
        exceptional = root in (22, 55)
        if (
            (units[0] == 7) != exceptional
            or c3[0] != int(exceptional)
            or c4[0] != 27 * int(root == 223)
        ):
            raise ValueError((root, units, entries))
        if exceptional:
            bits = [int(a in (3, 5)) for _, a in local]
            if bits != [0, 0, 1, 1]:
                raise ValueError((root, bits))
            print("PASS 10487 root, corrected cubic and quartic readings", root, local)
    print("PASS 10487 fields, units, relative norm, even valuations at all six places")


if __name__ == "__main__":
    main()
