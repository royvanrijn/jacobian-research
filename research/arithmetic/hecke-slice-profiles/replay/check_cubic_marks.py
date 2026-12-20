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
  pr=[19,43,179,307,79,163];
  b=vector(#pr,i,
    my(p=pr[i],Q=select(t->t.f==1,idealprimedec(W,p)));
    if(!isprime(p)||p%4!=3||!polisirreducible(Mod(1,p)*P)||#Q!=2,error("probe"));
    my(s=vecsort(vector(2,j,bnfisprincipal(W,Q[j],0)[1]%12)));
    if(!setsearch([[1,11],[5,7]],s),error("class pair"));
    print([p,s]); s[1]);
  if(b[1]==b[2] || b[1]!=b[3] || b[2]!=b[4] || b[5]==b[6],error("prediction"));
}
"""


# Same two prime names at both levels. The 5791 probe actions at 79 and
# 163 are known. Before the 59471 probe run, predict D79 D163 = D79^2
# there, whereas D79 D163 = D79^2 + D79^3 at 5791. The certificate
# only needs a positive twelfth-power relation in the octic class group.
SECOND_FIELD = r"""
{
  P=y^3-y^2+26*y-88;
  a=Mod(6681116846821*y^2-1349389099077587*y+3758271130585003,P);
  if(norm(a)!=1,error("norm"));
  A=trace(a); B=trace(1/a);
  R=polredabs(x^4-2*A*x^2-8*x+(A^2-4*B));
  if(R!=x^4-19*x^2-32*x+4,error("quartic"));
  M=polredabs(polcompositum(R,x^2+59471)[1]);
  if(poldegree(M)!=8,error("degree"));
  W=bnfinit(M,1);
  pr=[79,163];
  Q=vector(2,i,my(p=pr[i],s=select(t->t.f==1,idealprimedec(W,p)));
    if(!isprime(p)||p%4!=3||!polisirreducible(Mod(1,p)*P)||#s!=2,error("probe"));s);
  found=0;
  for(i=1,2,for(j=1,2,
    v=idealdiv(W,Q[1][i],Q[2][j]);
    e=bnfisprincipal(W,v,0);
    if(e%12!=0,next);
    h=matid(8);
    for(k=1,#e,h=idealmul(W,h,idealpow(W,W.gen[k],e[k]/12)));
    J=idealdiv(W,v,idealpow(W,h,12));
    b=bnfisprincipal(W,J,5);
    if(b[1]!=0||idealhnf(W,nffactorback(W,b[2]))!=J,error("ideal identity"));
    found=1;break(2)));
  if(!found,error("no certificate"));
  print("PASS 59471 ideal ratio is a twelfth power modulo principal ideals")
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
    run_gp(SECOND_FIELD)
