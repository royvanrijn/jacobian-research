"""An unconditional lower bound in the sextic normalizer field. Python 3 + gp.

See HECKE_ICOSAHEDRAL_SIX.md. All witness coefficients are rational in the
specified power basis. There is no class group or unit group oracle.
"""
import subprocess


DATA = r"""
p=1884598182272715599;
f=x^5-2*x^4-470002*x^3-2896404516*x^2-6745798382927*x-3487480185551130;
g=x^6-x^5-1190626*x^4-705716898*x^3-221563290355*x^2-84458712492925*x-8974515698151500;
W=1464185*x^5-2858426*x^4+7624801*x^3-10116557*x^2+9112950*x-8055881;
Y=-5487284*x^5-14991102*x^4-13537729*x^3-80379513*x^2-1523763*x-100964529;
pencil(m,n)=(m^3-9*m*n^2)*W+(m^2*n-n^3)*Y;
F(m,n)=22727*m^6+397784*m^5*n+5638814*m^4*n^2-3977840*m^3*n^3-10254913*m^2*n^4+3580056*m*n^5+6047900*n^6;
primeform(a,b)=F(52*a-32*b,b)/8788;
\\ Denominator, then numerator coefficients in descending order.
{rows=[
  [46378900176626775040, 107694435401, 25607135061238, -144175407371310520,
   -105936958955592279482, -24516795300597691468897, -1716335262105835661604620],
  [23189450088313387520, -92381447893, 15124115300434, 111334688378742952,
   48825467140311251298, 8946205786577198939197, 4087576889737457737085020],
  [927578003532535500800, 202142216989, -1136039573801074, 691237316310837896,
   771137209343541766238, -200281928933338384822965, 65319503922005316451773700],
  [57973625220783468800, 159544171339, -53872985423934, -180607951645256744,
   -37158268158882234702, -25342157422506162057235, -2615363514733120143129700]
];}
probes=[[37,34],[311,299],[113,110],[151,25]];
require(ok,msg)=if(!ok,error(msg));
"""


VERIFY = r"""
\\ Exact identification. Hensel witnesses can lose at most four bits.
pentagons(P)={
  my(n=1536, modulus=2^(n-4), roots=lift(polrootspadic(P,2,n)));
  my(bound=1+vecmax(abs(Vec(P))), R=1, C, value);
  require(#roots==5,"root count");
  for(i=1,5,
    my(r=roots[i]);
    require(valuation(subst(P,x,r),2)>=n && valuation(subst(deriv(P),x,r),2)<=4,"Hensel");
    for(j=1,i-1,require((r-roots[j])%modulus!=0,"root collision"))
  );
  require(2*64*(100*bound^4)^6 < modulus,"resolvent modulus");
  \\ Start at vertex one, orient by the smaller neighbour and require
  \\ the edge {1,2} to choose one of two complementary cycles.
  forperm(4,u,
    if(u[1]>u[4] || (u[1]!=1 && u[4]!=1),next);
    C=concat([1],Vec(u)+vector(4,j,1));
    value=2*sum(j=1,5,roots[C[j]]*roots[C[j%5+1]])-polcoef(P,3);
    R*=x-value^2
  );
  require(poldegree(R)==6,"cycle count");
  return(centerlift(R*Mod(1,modulus)))
};
samefield(P,Q)={
  my(a=nfisincl(P,Q,1));
  require(poldegree(P)==poldegree(Q) && polisirreducible(P) && a!=0,"inclusion");
  require(subst(P,x,Mod(a,Q))==0,"substitution")
};
fields()={
  require(isprime(p) && p>5 && p%4==3,"prime");
  require(polisirreducible(f) && polisirreducible(g),"irreducibility");
  require(polsturm(f)==1 && polsturm(g)==2,"signatures");
  require(nfdisc(f)==p^2 && nfdisc(g)==p^2,"field discriminants");
  require(vecsort(apply(t->[t.e,t.f],idealprimedec(nfinit(f),p)))==[[1,1],[2,1],[2,1]],"local type");
  samefield(pentagons(f),g);
  print("p = ",p,", quintic (1,2), split at two, D=I=C2, sextic (2,2), both discs p^2")
};
family()={
  my(H=pencil(z,1),B=pencil(-564,185),J=F(z,1),D=Mod(z,z^2+3));
  my(Z=subst(H,z,-D),Q=divrem(Z,(x-D)^3),T=subst(subst(H,z,-D+y),x,D+y*x));
  my(E=polcoef(T,3,y),c=Mod(z,J),L=gcd(subst(H,z,c),subst(deriv(H,x),z,c)));
  require(F(-4,11)==4*1628697788147,"earlier parameter");
  samefield(pencil(-4,11),x^5-x^4-16856*x^3+4125716*x^2-219860368*x+12448279680);
  require(gcd(W,Y)==1 && polisirreducible(J) && polsturm(J)==0,"pencil");
  require(poldisc(H,x)==2^8*109^20*(z^2+3)^6*J^2,"discriminant identity");
  require(poldegree(subst(H,z,c),x)==5 && poldegree(L)==2 && poldisc(L)!=0,"generic double roots");
  require(Q[2]==0 && norm(poldisc(Q[1]))==2^8*109^12,"remaining two roots");
  require(valuation(T,y)==3 && E==subst(Q[1],x,D)*x^3+polcoef(E,0),"triple root");
  require(norm(polcoef(E,0))==2^6*13*109^5 && norm(polcoef(E,3))==2^6*13*109^7,"units");
  require(denominator(primeform(y,z))==1 && primeform(103,185)==p,"parameter");
  require(poldisc(B)==2^12*3^6*13^12*109^20*10789^6*p^2,"seed discriminant");
  require(gcd(polcoef(B,5),2^50*3*13*109)==8,"seed leading coefficient");
  require(factormod(B,7,1)[,1]==[5]~ && factormod(B,19,1)[,1]==[1,1,3]~,"seed cycles");
  samefield(B,f);
  print("pencil, parameter (103,185), local rescaling and branch checks passed")
};
\\ A check over F_17 of the branch divisors and the number of sextic points.
reduction()={
  my(H=pencil(z,1),J=F(z,1),ff=factormod(J,17),count=0,d=Mod(1,17));
  require(ff[,2]==[1,1,1]~ && poldegree(gcd(d*W,d*Y),x)==0,"good pencil");
  for(i=1,3,
    my(c=Mod(z,ff[i,1]),h=subst(H,z,c),L=gcd(h,deriv(h,x)));
    require(poldegree(ff[i,1],z)==2 && poldegree(h,x)==5,"branch degree");
    require(poldegree(L,x)==2 && poldisc(L,x)!=0,"double roots at 17"));
  for(i=0,17,
    my(B=if(i==17,W,subst(H,z,i)),j=poldegree(gcd(d*(x^17-x),d*B),x)+(polcoef(B,5)%17==0));
    require(poldisc(B)%17!=0,"rational branch");
    require(j==[0,0,2,0,1,1,1,1,2,1,2,2,2,2,0,1,0,0][i+1],"quintic root count");
    count+=if(j==0,1,j==1,2,j==2,0,j==5,6,error("cycle type")));
  require(count==18,"point count");
  print("sextic cover over F_17 has ",count," points")
};
characters()={
  my(K=nfinit(g),two=idealprimedec(K,2),bits=matrix(4,4));
  my(Ky=nfinit(subst(g,x,y)));
  my(boxes=[[-141,-140],[136514/100,136515/100]]);
  require(#two==6 && #rows==4 && #probes==4,"sizes");
  for(i=1,4,
    my(row=rows[i],A=Pol(row[2..7])/row[1],w=Mod(A,g));
    require(denominator(nfalgtobasis(K,w))==1 && w!=0,"integrality");
    my(Af=idealfactor(K,w),v=Af[,2]);
    for(j=1,#v,require(isprime(Af[j,1].p) && v[j]%2==0,"odd ideal valuation"));
    require(idealfactorback(K,Af[,1],v)==idealhnf(K,w),"ideal factorization");
    for(j=1,6,
      my(P=two[j],u=w/2^idealval(K,w,P));
      require(idealval(K,u-1,P)>=2,"dyadic unit"));
    for(j=1,2,
      my(a=boxes[j][1],b=boxes[j][2]);
      require(polsturm(g,a,b)==1 && polsturm(A,a,b)==0 && subst(A,x,a)>0,"real sign"));
    require(idealnorm(Ky,rnfdisc(Ky,x^2-Mod(subst(A,x,y),Ky.pol))[1])==1,"relative discriminant");
    for(j=1,4,
      my(l=probes[j][1],t=Mod(probes[j][2],l),s);
      require(isprime(l) && l>2 && row[1]%l!=0,"probe");
      require(subst(g,x,t)==0 && subst(deriv(g),x,t)!=0,"simple root");
      s=kronecker(lift(subst(A,x,t)),l);
      require(abs(s)==1,"probe unit");
      bits[j,i]=(1-s)/2)
  );
  my(K5=nfinit(f),col=vector(4,j,
    my(l=probes[j][1],d=apply(P->P.f,idealprimedec(nfinit(f),l)));
    (1-kronecker(-p,l)*if(setsearch(Set(d),2),-1,1))/2));
  require(col==[0,1,1,1],"canonical character");
  require(bits==matid(4),"independence");
  print("unramified at all finite places, positive at both real places, bits = ",bits)
};
fields();
family();
reduction();
characters();
print("ordinary 2-rank >= 4")
"""


def replay(inputs=DATA):
    result = subprocess.run(
        ["gp", "-qfs", "256M"], input=inputs + VERIFY, text=True, capture_output=True
    )
    if (result.returncode or result.stderr.strip()
            or not result.stdout.endswith("ordinary 2-rank >= 4\n")):
        raise RuntimeError(result.stderr or result.stdout)
    return result.stdout


if __name__ == "__main__":
    print(replay(), end="")
