#!/usr/bin/env python3
"""Field-only inputs for the prime-depth theorem. No Hecke or table inputs.

Run with Python 3 and PARI/GP 2.15.
"""
import json
import re
import subprocess


def quartic_symbol(n, polynomial):
    """Return h(K), the two units up to sign mod 8, and their product symbol.

    Inputs are just the level and a defining polynomial from the field inventory.
    Use the whole odd class number for a. No data from a Hecke table enter.
    """
    if type(n) is not int or not re.fullmatch(r"[0-9x^* +\-]+", polynomial):
        raise ValueError((n, polynomial))
    gp = r"""
{
N=LEVEL; P=POLYNOMIAL;
if(!isprime(N)||N%8!=7||poldegree(P)!=3||!polisirreducible(P),error("input"));
K=bnfinit(P,1); a=K.no;
if(K.disc!=-N||a%2!=1||!bnfcertify(K),error("cubic data"));
u=K.fu[1]; if(nfeltnorm(K,u)==1,u=-u);
if(nfeltnorm(K,u)!=-1,error("unit"));
r=polrootspadic(P,2,100);
if(#r!=3,error("places"));
Z=vector(3,j,subst(lift(u),x,r[j]));
if(vecmin(vector(3,j,padicprec(Z[j],2)))<4,error("unit precision"));
if(vecsort(vector(3,j,lift(Z[j])%8))!=[1,1,7],error("pattern"));
j=select(k->lift(Z[k])%8==7,[1,2,3])[1];
pr=select(v->idealval(K,u+1,v)>=3,idealprimedec(K,2));
if(#pr!=1,error("exceptional prime"));
idealA=idealpow(K,pr[1],a);
gen=nfbasistoalg(K,bnfisprincipal(K,idealA,1)[2]);
if(idealhnf(K,gen)!=idealA,error("principal ideal"));
U=subst(lift(gen),x,r[j])/2^a; V=sqrt(-Z[j]);
if(min(padicprec(U,2),padicprec(V,2))<3||valuation(U,2)!=0,error("precision"));
if((lift(V)^2+lift(Z[j]))%16,error("square root"));
m=lift(U)%8; w=lift(V)%8; s=hilbert(m*w,2,2);
if(s!=hilbert(-m*w,2,2)||s!=hilbert(m*w*lift(Z[j]),2,2),error("choices"));
if(s!=(-1)^(((m*w)^2-1)/8),error("Hilbert symbol"));
print([a,min(m,8-m),min(w,8-w),s]);
}
"""
    job = subprocess.run(
        ["gp", "-fqs", "128M"],
        input=gp.replace("LEVEL", str(n)).replace("POLYNOMIAL", polynomial),
        text=True, check=True, capture_output=True,
    )
    if job.stderr:
        raise ValueError((n, job.stderr))
    return json.loads(job.stdout)


GP = r"""
{
count=0;
forprime(p=7,431,
  if(p%8!=7,next);
  L=bnfinit(x^2-x+(p+1)/4,1);
  if(!bnfcertify(L),error("quadratic certification"));
  d=bnfisprincipal(L,idealprimedec(L,2)[1],0);
  e=denominator(vector(#d,i,d[i]/L.cyc[i]));
  if(p<431,
    if(e!=L.no,error("earlier dyadic index"));
    count++,
    if([L.no,e]!=[21,7],error("431 dyadic index"))));
P=y^3-y-8; K=bnfinit(P,1); uu=Mod(6*y-13,P);
if(!bnfcertify(K)||K.disc!=-431||K.no!=1,error("431 cubic"));
if(abs(bnfisunit(K,uu)[1])!=1||nfeltnorm(K,uu)!=-1,error("431 unit"));
r=polrootspadic(P,2,40);
if(#r!=3||vecmin(vector(3,j,padicprec(6*r[j]-13,2)))<3,error("431 places"));
pattern=vecsort(vector(3,j,lift(6*r[j]-13)%8));
v=select(t->t.e==2,idealprimedec(K,431))[1];
if(nfmodpr(K,uu,v)^215!=1,error("431 ramified reading"));
v=idealprimedec(K,3)[1];
if(v.f!=3||nfmodpr(K,uu,v)^13!=-1,error("431 trace reading"));
print([count,L.no,e,K.no,pattern]);
for(i=1,2,
  N=[2351,5791][i]; P=[y^3-y^2+6*y+16,y^3-y^2-6*y+32][i];
  other=[y^3-28*y+304,y^3-11*y+118][i];
  if(!isprime(N)||!polisirreducible(P)||nfisisom(P,other)==0,error("field"));
  K=bnfinit(P,1);
  if(!bnfcertify(K)||K.disc!=-N||K.no!=[1,5][i],error("cubic data"));
  uu=Mod([355*y^2-483*y-1657,3*y^2-y-39][i],P);
  coord=bnfisunit(K,uu);
  if(#coord!=2||abs(coord[1])!=1||nfeltnorm(K,uu)!=-1,error("fundamental"));
  r=polrootspadic(P,2,100);
  if(#r!=3,error("places"));
  Z=vector(3,j,subst(lift(uu),y,r[j]));
  if(vecmin(vector(3,j,padicprec(Z[j],2)))<3,error("precision"));
  pattern=vecsort(vector(3,j,lift(Z[j])%8));
  if(pattern!=[[5,5,7],[1,1,7]][i],error("pattern"));
  v=select(t->t.e==2,idealprimedec(K,N))[1];
  if(nfmodpr(K,uu,v)^((N-1)/2)!=1,error("ramified reading"));
  v=select(t->t.f>1,idealprimedec(K,3))[1];
  if(v.f!=[3,2][i]||nfmodpr(K,uu,v)^((3^v.f-1)/2)!=-1,error("trace reading"));
  print([N,K.no,pattern,v.f]))
}
"""


def main():
    job = subprocess.run(["gp", "-fqs", "128M"], input=GP, text=True,
                         check=True, capture_output=True)
    if job.stderr:
        raise ValueError(job.stderr)
    results = [json.loads(row) for row in job.stdout.splitlines()]
    first = results.pop(0)
    if first != [20, 21, 7, 1, [1, 3, 5]]:
        raise ValueError(first)
    print("PASS first split prime 431 (smaller primes, h(-431), ord(2), h(K), unit)", first)
    if results != [[2351, 1, [5, 5, 7], 3], [5791, 5, [1, 1, 7], 2]]:
        raise ValueError(results)
    print("PASS prime fields, units, level and T3 readings", results)
    row = quartic_symbol(5791, "x^3-x^2-6*x+32")
    if row[0] != 5 or row[-1] != -1:
        raise ValueError(row)
    print("PASS 5791 depth four", row)


if __name__ == "__main__":
    main()
