#!/usr/bin/env python3
"""Cubic products at 5791. Run with Python 3.12 and PARI/GP 2.15.4.

Field prediction before testing the good-prime marks at 179 and 307.
The block, x=T3, u=1+U5791 and the controls 19,43 are known.
Put D_l=T_l+1. All four D_l have linear term x+u. Predict, modulo m^4,

    D_43 D_179 = x^2 + x^3 + u x^2,
    D_43 D_307 = x^2.

The test uses equality up to inversion of the mod-12 classes in the
octic field. The primes are 3 mod 8 and inert in the cubic.
"""

import subprocess


FIELD = r"""
{
  P=y^3-y^2-6*y+32;
  a=Mod(-3*y^2+y+39,P);
  A=trace(a); B=trace(1/a);
  R=x^4-2*A*x^2-8*x+(A^2-4*B);
  if(norm(a)!=1 || R!=x^4-158*x^2-8*x-2651,error("quartic"));
  M=polredabs(polcompositum(R,x^2+5791)[1]);
  if(poldegree(M)!=8,error("degree"));
  W=bnfinit(M,1);
  if(W.cyc!=[132] || bnfcertify(W)!=1,error("octic class group"));
  pr=[19,43,179,307];
  b=vector(#pr,i,
    my(p=pr[i],Q=select(t->t.f==1,idealprimedec(W,p)));
    if(!isprime(p)||p%8!=3||!polisirreducible(Mod(1,p)*P)||#Q!=2,error("probe"));
    my(s=vecsort(vector(2,j,bnfisprincipal(W,Q[j],0)[1]%12)));
    if(!setsearch([[1,11],[5,7]],s),error("class pair"));
    print([p,s]); s[1]);
  if(b[1]==b[2] || b[1]!=b[3] || b[2]!=b[4],error("prediction"));
}
"""


def run_gp(source):
    result = subprocess.run(
        ["gp", "-fqs", "512M"], input=source, text=True, capture_output=True, check=True
    )
    if result.stderr:
        raise ValueError(result.stderr)
    print(result.stdout.strip())


if __name__ == "__main__":
    run_gp(FIELD)
