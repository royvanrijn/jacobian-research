#!/usr/bin/env python3
"""Check the field inputs of Theorem 12.6 at 433223, without Hecke data."""

import json
import subprocess


GP = r"""
{
  N=7*199*311; f=x^3-x^2+14*x+248;
  if(N!=433223||!issquarefree(N)||!polisirreducible(f),error("input"));
  K=bnfinit(f,1); B=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(K)||!bnfcertify(B),error("class group certification"));
  if(K.disc!=-N||B.disc!=-N||K.no!=1||B.cyc!=[216,2],error("fields"));
  u=lift(-norm(K.fu[1])*K.fu[1]); roots=polrootspadic(f,2,70);
  if(#roots!=3||nfeltnorm(K,u)!=-1,error("unit or splitting"));
  ur=vector(3,i,subst(u,x,roots[i]));
  if(vecmin(vector(3,i,padicprec(ur[i],2)))<3,error("precision"));
  residues=vecsort(vector(3,i,lift(ur[i])%8));
  if(residues!=[5,5,7],error("dyadic residues"));
  ram=select(w->w.e==2,idealprimedec(K,7));
  if(#ram!=1||nfmodpr(K,u,ram[1])^3!=-1,error("sign at 7"));
  plist=[2,83,251,7,311];
  rows=vector(#plist);
  for(i=1,#plist,
    l=plist[i]; above=idealprimedec(B,l);
    if(#above!=if(i<=3,2,1),error("quadratic prime"));
    if((i==2||i==3)&&#idealprimedec(K,l)!=1,error("inert prime"));
    v=bnfisprincipal(B,above[1],0);
    rows[i]=[v[1]%8,v[2]%2]);
  deg2=select(w->w.f==2,idealprimedec(K,13));
  if(#deg2!=1||nfmodpr(K,u,deg2[1])^84!=-1,error("row at 13"));
  if(#idealprimedec(K,359)!=1||359%4!=3,error("inert row"));
  over=idealprimedec(B,359);
  if(#over!=2,error("splitting at 359"));
  cl=bnfisprincipal(B,over[1],0);
  if(cl[1]%8||cl[2]%2,error("dihedral class at 359"));
  print([N,residues,rows])
}
"""


def main():
    run = subprocess.run(["gp", "-fq", "-s", "128M"], input=GP, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    level, residues, (c, d, z, p7, p311) = json.loads(run.stdout)
    # Choose the basis by the two inert primes, independent of PARI's generators.
    def multiple(n, x):
        return [(n * x[0]) % 8, (n * x[1]) % 2]

    if d[0] % 2 != 1 or multiple(2, z) != [0, 0] or z[1] != 1:
        raise ValueError("the inert primes do not generate C8 x C2")
    if c not in (multiple(2, d), multiple(-2, d)):
        raise ValueError("the dyadic class is not the expected square")
    if p7 != multiple(4, d) or p311 != z:
        raise ValueError("ramified classes")
    print("PASS", level, residues, "P=C8 x C2, c=d^2 up to inversion,",
          "d at 83, complement at 251, signs at 7 and 311, unit bit at 7 is 1, rows at 13 and 359")


if __name__ == "__main__":
    main()
