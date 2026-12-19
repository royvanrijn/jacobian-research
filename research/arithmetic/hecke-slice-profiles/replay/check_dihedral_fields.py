#!/usr/bin/env python3
"""Field-only hypotheses and product coefficients for Section 13.

Python 3.12 and PARI/GP 2.15.4. No Hecke tables or modular forms.
A chosen quadratic factor over the reflection field specifies the two
neighbours of each root. At 2, order the embeddings by the resulting
polygon. At odd places use the same factor on the residual roots.
"""
import json
import subprocess

PROGRAM = r"""
{
for(i=1,2,
  N=[6527,17831][i]; n=[5,7][i]; q=[61,1621][i];
  p=[x^5-x^4+13*x^3+9*x^2-14*x-40,
     x^7-2*x^6+38*x^5-140*x^4+217*x^3+14*x^2-128*x-1408][i];
  u=[1079443/4*x^4-1539763/2*x^3+18255457/4*x^2-9742723/2*x-1301347,
     14652299260971/44528*x^6-52585709660369/22264*x^5+415176890827239/22264*x^4-657777745107279/5566*x^3+18510023305883543/44528*x^2-17990213948794147/22264*x+174218114318422/253][i];
  K=bnfinit(p,1); Q=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(K)||!bnfcertify(Q)||K.no!=1||Q.cyc!=[[80,140][i]],error("classes"));
  if(!issquarefree(N)||N%8!=7||K.disc!=(-N)^((n-1)/2)||Q.disc!=-N,error("disc"));
  if(!polisirreducible(p)||polgalois(p)[1]!=2*n||K.sign[1]!=1,error("group"));
  if(denominator(nfalgtobasis(K,u))!=1||nfeltnorm(K,u)!=1,error("unit"));
  prlist=[2,q,[7,17][i]];
  c=vector(3,j,bnfisprincipal(Q,idealprimedec(Q,prlist[j])[1],0)[1]);
  if(c[1]%n||c[1]%2!=1||c[2]!=Q.no/2||!(c[3]%2)||!(c[3]%n),error("marking"));
  if(#idealprimedec(K,prlist[3])!=1||#idealprimedec(Q,prlist[3])!=2,error("rotation"));
  f=nffactor(nfinit(subst(p,x,y)),p)[2,1];
  if(poldegree(f)!=2,error("edge"));
  r=polrootspadic(p,2,70); a=[[2,3,1,5,4],[1,4,7,2,3,6,5]][i];
  if(#r!=n,error("dyadic splitting"));
  v=vector(n,j,subst(u,x,r[a[j]]));
  if(vecmin(vector(n,j,padicprec(v[j],2)))<3,error("precision"));
  E=matrix(n,n,j,h,subst(lift(subst(f,x,r[a[h]])),y,r[a[j]]));
  for(j=1,n,for(h=1,n,
     if(padicprec(E[j,h],2)<40,error("edge precision"));
     if((valuation(E[j,h],2)>=40)!=(abs(j-h)==1||abs(j-h)==n-1),error("polygon"))));
  w=[[29,57,51],[436,249,308,847]][i]; z=idealprimedec(K,q);
  if(#z!=#w||K.index%q==0,error("ramification"));
  bits=vector(#w,j,
      my(t=select(b->nfmodpr(K,x,b)==w[j],z));
      if(#t!=1||t[1].e!=if(j==1,1,2)||t[1].f!=1,error("root"));
      nfmodpr(K,u,t[1])^((q-1)/2)!=1);
  for(j=1,#w,
    if(subst(lift(f),y,Mod(w[j],q))!=(x-w[if(j==1,2,j-1)])*(x-w[min(j+1,#w)])*Mod(1,q),error("odd edges")));
  if(i==1,
    if(K.index%5==0||K.index%7==0,error("good index"));
    z=idealprimedec(K,5);
    if(#z!=3||subst(lift(f),y,Mod(0,5))!=Mod(x^2+x+2,5),error("5"));
    for(j=1,3,b=z[j];if(b.f==1,if(nfmodpr(K,x,b)!=0,error("fixed")),
       if(b.f!=2||(nfmodpr(K,x^2+x+2,b)==0)!=(nfmodpr(K,u,b)^12!=1),error("5 pairs"))));
    t=nfmodpr(K,x,idealprimedec(K,7)[1]);
    if(subst(lift(subst(f,x,t^7)),y,t)==0,error("7 distance")));
  if(i==2,
    if(K.index%17==0,error("17 index"));
    t=nfmodpr(K,x,idealprimedec(K,17)[1]);
    if(subst(lift(subst(f,x,t^(17^2))),y,t)!=0,error("17 squared"));
    ff=nffactor(nfinit(subst(p,x,y)),p)[3,1];
    if(poldegree(ff)!=2,error("distance three"));
    for(j=1,n,h=subst(lift(subst(ff,x,r[a[j]])),y,r[a[1]]);
      if(padicprec(h,2)<40||(valuation(h,2)>=40)!=(j==4||j==5),error("edge at 11")));
    rr=polrootspadic(p,11,45);
    if(#rr!=1||valuation(rr[1],11)<=0,error("11 simple place"));
    w11=subst(lift(ff),y,rr[1])-(x-8)^2;
    for(j=0,1,h=polcoef(w11,j);
      if(padicprec(h,11)<1||valuation(h,11)<1,error("11 specialisation")));
    roots11=[0,1,3,8]; z=idealprimedec(K,11);
    for(j=1,4,ss=select(b->nfmodpr(K,x,b)==roots11[j],z);
      if(#ss!=1||ss[1].e!=if(j==1,1,2)||ss[1].f!=1,error("11 places"));
      if((nfmodpr(K,u,ss[1])^5!=1)!=(j==4),error("11 unit"))));
  print([N,c,vector(n,j,lift(v[j])%8),bits]));
for(i=1,2,
  N=[2631,12599][i]; q=[877,293][i]; ell=[5,3][i];
  p=[x^3-x^2+14*x-8,x^3+23*x-8][i];
  K=bnfinit(p,1); Q=bnfinit(x^2-x+(1+N)/4,1);
  if(!bnfcertify(K)||!bnfcertify(Q)||K.no!=1||Q.cyc!=[[48,144][i]],error("cubic classes"));
  if(!issquarefree(N)||N%8!=7||K.disc!=-N||Q.disc!=-N||#idealprimedec(K,ell)!=1,error("cubic"));
  u=lift(-norm(K.fu[1])*K.fu[1]); r=polrootspadic(p,2,70);
  if(#r!=3||nfeltnorm(K,u)!=-1,error("cubic unit"));
  v=vector(3,j,subst(u,x,r[j]));
  if(vecmin(vector(3,j,padicprec(v[j],2)))<3,error("precision"));
  prlist=[2,q,ell]; c=vector(3,j,bnfisprincipal(Q,idealprimedec(Q,prlist[j])[1],0)[1]);
  z=idealprimedec(K,q);
  bits=vector(2,j,my(w=select(t->t.e==j,z)[1]);nfmodpr(K,u,w)^((q-1)/2)!=1);
  print([N,c,vecsort(vector(3,j,lift(v[j])%8)),bits]))
}
"""


def main():
    run = subprocess.run(["gp", "-fqs", "512M"], input=PROGRAM, text=True,
                         check=True, capture_output=True)
    if run.stderr:
        raise ValueError(run.stderr)
    results = list(map(json.loads, run.stdout.splitlines()))
    if results != [[6527, [5, 40, 39], [1, 3, 7, 7, 3], [0, 0, 1]],
                   [17831, [7, 70, 89], [1, 3, 7, 7, 3, 3, 3], [0, 1, 1, 0]],
                   [2631, [3, 24, 35], [1, 3, 5], [0, 1]],
                   [12599, [3, 72, 137], [1, 1, 7], [0, 1]]]:
        raise ValueError(results)
    for result in results:
        print("PASS dihedral field marks", result)


if __name__ == "__main__":
    main()
