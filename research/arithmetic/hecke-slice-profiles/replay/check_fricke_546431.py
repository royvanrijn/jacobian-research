#!/usr/bin/env python3
"""Verify the arithmetic inputs of the prediction at 546431. No Hecke data."""

import json
import subprocess


GP = r"""
{
  N=17*32143; f=x^3-x^2-22*x-280;
  if(N!=546431||!issquarefree(N)||!polisirreducible(f),error("input"));
  K=bnfinit(f,1); B=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(K)||!bnfcertify(B),error("certification"));
  if(K.disc!=-N||B.disc!=-N||K.no!=1||B.cyc!=[840],error("fields"));
  u=lift(-norm(K.fu[1])*K.fu[1]); roots=polrootspadic(f,2,70);
  if(#roots!=3||nfeltnorm(K,u)!=-1,error("unit or splitting"));
  ur=vector(3,i,subst(u,x,roots[i]));
  if(vecmin(vector(3,i,padicprec(ur[i],2)))<3,error("precision"));
  residues=vecsort(vector(3,i,lift(ur[i])%8));
  if(residues!=[1,1,7],error("dyadic residues"));
  ram=select(w->w.e==2,idealprimedec(K,17));
  if(#ram!=1||nfmodpr(K,u,ram[1])^8!=-1,error("sign at 17"));
  deg2=select(w->w.f==2,idealprimedec(K,31));
  if(#deg2!=1||nfmodpr(K,u,deg2[1])^480!=-1,error("row at 31"));
  if(#idealprimedec(K,3)!=1||#idealprimedec(K,83)!=1,error("inert rows"));
  ls=[2,3,83,17]; ex=vector(4);
  for(i=1,4,above=idealprimedec(B,ls[i]);
    if(#above!=if(i==4,1,2),error("quadratic prime"));
    ex[i]=bnfisprincipal(B,above[1],0)[1]%8);
  if(ex[1]%4!=2||ex[2]%2!=1||ex[3]!=0||ex[4]!=4,error("class readings"));
  print([N,residues,ex])
}
"""


def main():
    run = subprocess.run(["gp", "-fq", "-s", "128M"], input=GP, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    level, residues, classes = json.loads(run.stdout)
    print("PASS", level, "unit", residues, "classes at 2,3,83,17", classes,
          "nonsquare unit at ramified 17 and degree-two 31")


if __name__ == "__main__":
    main()
