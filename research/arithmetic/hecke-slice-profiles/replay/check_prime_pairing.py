#!/usr/bin/env python3
"""Check both second pairings at individual primes on the 73,239 plane.

Python 3 and PARI/GP. See HECKE_PRIME_PAIRING.md for the argument.
The first-plane certificates use no rank oracle. A separate first-stage
comparison across the cycle uses PARI’s Cassels pairing calculation.
"""
import json

from check_selmer_line import COMMON, EXPECTED, GP, PAIRINGS, gp


BASE = r"""
require(b,msg)=if(!b,error(msg));
E=ellinit([1,-1,1,-9,-8]); d=-73*239;
require(E.disc==-431&&ellglobalred(E)[1]==431&&d==-17447,"base");
P=[431,73,79,239,743];
admissible(p)=isprime(p)&&p%8==1&&prod(i=1,#P,kronecker(p,P[i])==1)&&polisirreducible(Mod(1,p)*(x^3-x-8));
curve(p)={
  my(T=elltwist(E,d*p));
  require(admissible(p)&&ellglobalred(T)[1]==431*(d*p)^2,"twist");
  require(polisirreducible(elldivpol(T,2)),"rational two-torsion");
  T
};
"""

POINT = r"""
T=curve(15193);
pt=[84200653749315980885109535570/214702930203232529601,3168207872350177463706469059087094226129609/3145987244294881321505131354401];
require(ellisoncurve(T,pt),"point");
require(gcd(T.disc,21)==1&&ellcard(T,3)==1&&ellcard(T,7)==10,"reduction orders");
print("15193   non-torsion point, every lifting form zero");
"""

PENCIL = r"""
T=curve(19417);
ma=[72,4,16,16;4,200,-94,96;16,-94,30,-48;16,96,-48,-176];
mb=[1304,-930,848,-382;-930,-336,-142,-60;848,-142,-974,-646;-382,-60,-646,598];
C=ma/2;D=mb/2;
require(denominator(C)==1&&denominator(D)==1,"integral equations");
G=matdet(mb-x*ma);
require(polisirreducible(G)&&poldisc(G)==-431*(17447*19417)^6*2^32,"four distinct conjugate halves");
invs(a,b,c,d,e)=[12*a*e-3*b*d+c^2,72*a*c*e+9*b*c*d-27*a*d^2-27*b^2*e-2*c^3];
g=25404*x^4-182792*x^3+265209*x^2+96068*x+12848;
A=elltwist(E,d);
require(call(invs,Vec(g))==[A.c4,2*A.c6]&&polisirreducible(g)&&issquare(subst(g,x,3196/4395)),"original plane");
require(call(invs,Vec(G))==[256*T.c4,8192*T.c6],"Jacobian");
v=[x,y,0,1]~;q=v~*C*v;j=v~*D*v;s=polresultant(q,j,x);
lin=polcoef(q,2,x)*j-polcoef(j,2,x)*q;
require(polsturm(s)==4&&poldegree(lin,x)==1&&poldegree(gcd(s,polcoef(lin,1,x)),y)==0,"real point");
pol=x^4-x^3-38*x^2+49*x+489; B=nfinit(pol);
tt=Mod((-34*x^3+193*x^2+383*x-3583)/24,pol);
th=Mod((-11*x^3+65*x^2+91*x-1049)/174,pol);
b0=Mod(964*x^3-3337*x^2-14141*x+91378,pol);
require(subst(g,x,th)==0&&norm(b0)==25404*19417*717^2,"search norm");
require(B.sign==[2,1]&&subst(G,x,tt)==0,"quartic field");
ll=Mod([-5636481*x^3+30969334*x^2+74996698*x-613256239,(-27346653*x^3+150254452*x^2+363863374*x-2975346281)/2,5264335*x^3-28924502*x^2-70045142*x+572764379,-25044711*x^3+137606607*x^2+333234621*x-2724893153],pol);
cone=mb-tt*ma; w=matinverseimage(cone,ll~);
require(matrank(cone)==3&&cone*w==ll~&&ll*w==0,"tangent");
require(mathnf(matconcat(apply(t->idealhnf(B,t),ll)))==matid(4),"primitive coefficients");
ga=-Mod((x^3-16*x^2+191)/2,pol);
require(nfeltnorm(B,ga)==(73*107)^2&&denominator(nfalgtobasis(B,ga))==1,"norm");
require(polsturm(charpoly(ga),-oo,0)==0,"real signs");
fac=idealfactor(B,ga);
require(apply(t->t.p,fac[,1])==[73,73,107]~&&fac[,2]==[1,1,2]~,"odd valuations only above 73");
"""

LOCAL = r"""
pr(p)=idealprimedec(B,p);
squareat(t,R)={
  my(u,n);
  n=nfeltval(B,t,R,&u);
  n%2==0&&issquare(nfmodpr(B,u,R))
};
squareall(t,L)=prod(i=1,#L,squareat(t,L[i]));
scalars(p)=[1,lift(znprimroot(p)),p,p*lift(znprimroot(p))];
same(t,p,L)=#select(a->squareall(a*t,L),scalars(p));
unitbit(u,R)=nfmodpr(B,(u^3-1)/2,R);
dyadicunit(a,R)={
  my(t=unitbit(ga,R)*unitbit(a/2,R));
  if(t+t^2==0,1,-1)
};
reschi(u,R)=if(issquare(nfmodpr(B,u,R)),1,-1);
tamesign(a,R)={
  my(u,v,j=nfeltval(B,ga,R,&u),k=nfeltval(B,a,R,&v));
  reschi(-1,R)^(j*k)*reschi(u,R)^k*reschi(v,R)^j
};
dyadic()={
  my(R=List([[0,0,0,0]~]),V,z,L=pr(2),a);
  require(#L==2&&vecmin(apply(t->t.f,L))==2,"two unramified dyadic fields");
  for(i=1,4,
    V=List();
    for(j=1,#R,for(k=0,15,
      z=R[j]+2^(i-1)*vector(4,l,bittest(k,l-1))~;
      if(vecmax(z%2)&&z~*C*z%2^i==0&&z~*D*z%2^i==0,listput(V,z))));
    R=V);
  require(#R==512,"primitive vectors mod 16");
  for(i=1,#R,
    a=ll*R[i];
    require(idealval(B,a,L[1])==1&&idealval(B,a,L[2])==1,"dyadic valuation");
    require(prod(k=1,2,nfhilbert(B,ga,a,L[k]))==1,"dyadic sign");
    require(prod(k=1,2,dyadicunit(a,L[k]))==1,"dyadic residue trace"));
  print("2-adic sign +1 on all 512 primitive residues modulo 16")
};
dyadic()
witness(p,n,rows,expected)={
  my(L=pr(p),values=List(),z,a,J,m,roots,symbol);
  if(p==2||squareall(ga,L),
    require(#rows==1,"one solubility witness"),
    roots=#polrootspadic(elldivpol(T,2),p,30);
    require(roots==1,"local two-torsion");
    require(#rows==1+roots,"number of projective values"));
  for(i=1,#rows,
    z=rows[i]~;a=ll*z;
    require(vecmax(z%p)&&z~*C*z%p^n==0&&z~*D*z%p^n==0,"primitive solution");
    J=matconcat([2*z~*C;2*z~*D]);
    require(matrank(J)==2,"Jacobian rank");
    m=valuation(matdet(mathnf(J)),p);
    require(n>2*m,"Hensel precision");
    for(k=1,#L,require(idealval(B,a,L[k])+2*valuation(2,p)*L[k].e<(n-m)*L[k].e,"square class precision"));
    for(k=1,#values,require(!same(a/values[k],p,L),"distinct projective classes"));
    listput(values,a);
    symbol=prod(k=1,#L,nfhilbert(B,ga,a,L[k]));
    require(symbol==expected,"local symbol");
    if(p!=2,require(prod(k=1,#L,tamesign(a,L[k]))==expected,"tame symbols")));
  print("p=",p,"  witnesses=",#values,"  sign=",symbol);
  symbol
};
eps=witness(2,10,[[71,712,366,50]],1);
eps*=witness(73,4,[[12965499,20284184,2644497,26830295],[9935364,16539563,8688477,23436124]],-1);
eps*=witness(239,1,[[198,173,134,23]],1);
eps*=witness(431,1,[[131,33,102,118],[287,74,303,269]],1);
eps*=witness(19417,1,[[894,10514,5024,7905]],1);
require(eps==-1,"obstruction");
print("19417   first form zero, second nonzero");
"""


CONTROL = r"""
T=curve(331217);
pt=[9322188438680210/1940449,1582643910334430151571383/2703045457];
require(ellisoncurve(T,pt),"second point");
require(gcd(T.disc,39)==1&&ellcard(T,3)==7&&ellcard(T,13)==16,"reduction orders");
print("331217   non-torsion point, every lifting form zero");
"""


if __name__ == "__main__":
    if gp(COMMON + GP) != EXPECTED:
        raise ArithmeticError("431 graph input changed")
    result = gp(BASE + POINT + PENCIL + LOCAL)
    if not result.endswith("19417   first form zero, second nonzero"):
        raise ArithmeticError("incomplete descent")
    print(result)

    if gp(BASE + CONTROL) != "331217   non-torsion point, every lifting form zero":
        raise ArithmeticError("incomplete second point check")
    print("331217   non-torsion point, every lifting form zero")
    data = gp(COMMON + "L=[19417,331217];\n" + PAIRINGS)
    rows = list(map(json.loads, data.splitlines()))
    if rows != [[1, [0, 1, 1]], [19417, [0, 0, 0]], [331217, [0, 0, 0]],
                [19417 * 331217, [0, 1, 1]]]:
        raise ArithmeticError("unexpected first forms on the four-cycle")
    print("19417, 331217   same first triple 000")
