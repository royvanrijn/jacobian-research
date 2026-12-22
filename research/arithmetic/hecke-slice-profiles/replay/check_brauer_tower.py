#!/usr/bin/env python3
"""Replay the 19417 double, its biquadratic field and the extension columns.

Python 3 and PARI/GP. The infinite step and Brauer argument are in
HECKE_BRAUER_TOWER.md. No rank or BSD estimates enter these checks.
"""
from check_prime_pairing import BASE, LOCAL, PENCIL
from check_selmer_line import COMMON, gp


DOUBLE = r"""
f=19417*(192*x^4-16000*x^3+149865*x^2+1957801*x+4557257);
require(G==16*f && d*19417==-338768399,"double pencil");
print("19417   Pic^2 pencil agrees up to the square 16");
"""

SEED = r"""
g=x^3-3*x^2/4-17*x/2-31/4;
a=(3*y^2+7*y)/8; u=13-6*y;
E=ellinit([1,-1,1,-9,-8]);
require(4*g==elldivpol(E,2)&&subst(g,x,Mod(a,K.pol))==0,"division field");
require(valuation(poldisc(g),431)==1,"one double root at 431");
require(polisirreducible(Mod(1,19417)*K.pol),"three-cycle");
Q=[73,239,7,103,107,131]; n=#Q; d=-73*239*19417;
require(d%8==1&&Q[3]*Q[4]==721&&Q[5]*Q[6]==14017,"parameters");
require(721%8==1&&14017%8==1&&#Set(Q)==n,"independent twists");
aa=apply(t->subst(a,y,t),roots);
sq(t)={
  my(v=valuation(t,2));
  require(v%2==0&&padicprec(t,2)>=v+3,"dyadic valuation or precision");
  lift(t/2^v)%8
};
xx=[0,2,6]; R=matrix(3,3,i,j,sq(xx[i]-aa[j]));
require(R==[7,5,3;1,5,5;5,5,1],"dyadic Kummer triples");
require(prod(i=1,3,issquare(subst(g,x,xx[i])+O(2^30))),"dyadic points");
require(#Set(vector(8,k,vector(3,j,prod(i=1,3,if(bittest(k-1,i-1),R[i,j],1))%8)))==8,"dyadic independence");
P=apply(q->idealprimedec(K,q),Q);
w=[9-4*y,2*y^2+2*y-13,2*y^2+4*y+7,4*y^2+8*y+15,3*y^2+7*y+13,-y^2+y+5];
e=[0,0,1,0,0,1];
Z=vector(n,i,Q[i]*w[i]*u^e[i]);
{
  for(i=1,n,
    my(q=Q[i],p=P[i],z=Z[i]);
    require(isprime(q)&&gcd(q,2*431*19417)==1,"vertex");
    require(#p==2&&p[1].f==1&&p[2].f==2,"transposition");
    require(nfeltnorm(K,w[i])==q&&nfeltnorm(K,z)==q^4,"global norms");
    require(idealval(K,z,p[1])==2&&idealval(K,z,p[2])==1,"odd support");
    require(dy(z)[2]%4==1&&dy(z*u)[2]%4==3,"unique unit correction"))
}
bit(i,z)={
  my(q=Q[i],v=nfmodpr(K,z,P[i][2]));
  require(v!=0,"residue is a unit");
  v^((q^2-1)/2)!=1
};
linebit(i)={
  my(t=lift(polrootsmod(K.pol,Q[i])[1]));
  require(subst(K.pol,y,t)%Q[i]==0,"linear root");
  bit(i,subst(a,y,t)-a)
};
M=matrix(n,n,i,j,if(i==j,(bit(i,Z[i]/Q[i])+linebit(i))%2,bit(i,Z[j])));
require(M==[0,0,0,1,1,1;0,0,1,1,0,1;0,1,0,1,0,0;1,1,1,0,1,1;1,0,0,1,0,0;1,1,0,1,0,0],"local matrix");
print("vertices ",Q,"   M = ",M);
s=[1,0,0,0,1,0]~; t=[0,1,0,0,0,0]~;
{
  for(k=0,3,
    my(I=concat([1,2],concat(if(k%2,[3,4],[]),if(k>=2,[5,6],[]))));
    my(H=Mod(vecextract(M,I,I),2),r=matrank(H),v=vecextract(s,I),w0=vecextract(t,I));
    require(r==if(k,#I,0),"rank");
    if(k,require(v~*H^-1*w0==1,"Schur complement"),
         require(matconcat([v,w0])==matid(2),"root columns"));
    print("twist ",[1,721,14017,721*14017][k+1],"   rank ",r,"/",#I,"   Selmer dimension ",#I-r))
}
print("extension columns pass all four tests");
/* Generate three more pairs by testing earlier classes on a new prime.
   The search bound certifies this finite prefix only. */
extend(k)={
  my(required=concat(if(k%2,Vec(s),Vec(t)),
        vector(k-1,j,k%2==0 && j%2==1 && j<k-1)));
  forprime(q=132,150000,
    if(q%8!=1 || kronecker(q,431)!=-1 || q==19417 || setsearch(Set(Q),q),next);
    my(p=idealprimedec(K,q));
    require(#p==2&&p[1].f==1&&p[2].f==2,"new transposition");
    if(vector(#Q,j,!issquare(nfmodpr(K,Z[j],p[2])))!=required,next);
    my(v=lift(nfbasistoalg(K,bnfisprincipal(K,p[1])[2])));
    v*=sign(nfeltnorm(K,v));
    my(z=q*v);
    if(dy(z)[2]%4==3,z*=u);
    require(nfeltnorm(K,z)==q^4 && dy(z)[2]%4==1,"new generator");
    require(idealval(K,z,p[1])==2&&idealval(K,z,p[2])==1,"new support");
    require(vector(#Q,j,bit(j,z))==required,"reverse evaluations");
    Q=concat(Q,[q]);P=concat(P,[p]);Z=concat(Z,[z]);
    return(q));
  error("extension prime missing")
};
more=vector(6,k,extend(k));
require(more==[2689,1201,9721,149873,144593,2801],"tower prefix");
M=matrix(#Q,#Q,i,j,if(i==j,(bit(i,Z[i]/Q[i])+linebit(i))%2,bit(i,Z[j])));
require(M==M~ && trace(M)==0,"extended local matrix");
{
  for(mask=1,31,
    my(I=concat([1,2],select(i->bittest(mask,(i-3)\2),[3..12])));
    require(matrank(Mod(vecextract(M,I,I),2))==#I,"nontrivial twist"))
}
print("next primes ",more,"   31 nontrivial twists through degree 32 checked");
"""


if __name__ == "__main__":
    for calculation, ending in [
        (BASE + PENCIL + LOCAL + DOUBLE, "Pic^2 pencil agrees up to the square 16"),
        (COMMON + SEED, "31 nontrivial twists through degree 32 checked"),
    ]:
        result = gp(calculation)
        if not result.endswith(ending):
            raise ArithmeticError("incomplete GP computation")
        print(result)
