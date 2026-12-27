"""Ordinary degree certificates, cubic readings and central values at 431.

Run from the repository root with Python 3 and PARI/GP 2.15.4.
The modular symbols do not use the cubic readings. The two absolute
normalizations use the small-conductor argument in HECKE_RADO_VALUES.md.
"""
from check_selmer_line import COMMON, LOCAL_TESTS, gp


CHECK = r"""
E=ellinit([1,-1,1,-9,-8]);
require(ellglobalred(E)[1]==431 && E.disc==-431,"minimal curve");
require([ellap(E,2),ellap(E,3)]==[-1,3],"Hecke eigenvalues");

\\ The two reference symbols will prove nonvanishing. Bound the
\\ central values from above by rational numbers including the tail.
bound(F,n,l,h)={
  my(a=ellan(F,n));
  2*sum(j=1,n,a[j]*if(a[j]>0,h,l)^j/j)+4*h^(n+1)/(1-h)
};
require(bound(E,30,0,3/4)<3,"positive scale");
T=ellminimalmodel(elltwist(E,-3));
require(ellglobalred(T)[1]==3879 && ellglobalred(T)[3]==1,"reference at -3");
require(bound(T,100,9/10,91/100)<7/2,"negative scale");

M=msinit(431,2);
Z=matker(mshecke(M,2)+1);
Z=Z*matker((mshecke(M,3)-3)*Z);
require(matsize(Z)==[73,2],"joint space");
line431(s)={
  my(B=Z*matker((msstar(M)-s)*Z));
  require(matsize(B)==[73,1] && msissymbol(M,B[,1]),"signed line");
  B[,1]
};
twistsum(D,B)=sum(a=0,abs(D)-1,kronecker(D,a)*mseval(M,B,[oo,a/abs(D)]));
plus431=line431(1); minus431=line431(-1);
sp=twistsum(1,plus431); sm=twistsum(-3,minus431);
require(sp && sm,"nonzero reference sums");
\\ Paired symbols on every Manin path. Representatives with bottom
\\ rows (1,r) and (0,1) cover the projective line modulo 431.
pairedplus=2*plus431/sp; pairedminus=2*minus431/sm;
{
  for(r=0,431,
    my(path=if(r==431,[oo,0],if(r==0,[0,oo],[0,-1/r])),
       b=mseval(M,pairedplus,path),c=mseval(M,pairedminus,path));
    require(denominator(b)==1 && denominator(c)==1 && (b-c)%2==0,
            "integral congruent signs"))
}
{
  my(v=vector(4,j,my(a=lift(Mod(5,16)^(j-1)));
       mseval(M,pairedplus,[oo,a/16])-mseval(M,pairedplus,[oo,a/8])));
  require(v==[-6,-1,-8,-1],"ordinary measure at 16");
  print("432 Manin paths, ordinary differences at 16: ",v)
}

\\ The real quartic cyclotomic layer. Compute all 2-units, pairing
\\ their norm projections with local classes at the formal root.
layer431()={
  my(P=x^4-4*x^2+2,C=polcompositum(P,x^3-x-8,1),
     L,pi4,y4,pr,formal,other,U,W,H,J,xx);
  require(#C==1 && poldegree(C[1][1])==12,"compositum");
  C=C[1];pi4=C[2];y4=C[3];L=bnfinit(C[1],1);
  require(subst(P,x,pi4)==0 && y4^3-y4==8,"subfields");
  require(L.sign==[4,4] && L.cyc==[4] && bnfcertify(L)==1,"class group");
  pr=idealprimedec(L,2);
  require(#pr==3 && vecmin(apply(v->v.e,pr))==4,"three dyadic places");
  require(vecmax(apply(v->bnfisprincipal(L,v,0)[1]%2,pr))==1,"2-class killed");
  xx=(3*y4^2+7*y4)/8;
  require(subst(elldivpol(E,2),x,xx)==0,"division point");
  formal=select(v->idealval(L,xx,v)<0,pr);
  other=select(v->idealval(L,xx,v)>=0,pr);
  require(#formal==1 && idealval(L,y4-13,formal[1])>=20,"formal coordinate");
  U=apply(t->nffactorback(L,t),bnfunits(L,pr)[1]);
  require(#U==11,"2-units");
  W=concat([pi4],vector(5,i,1+pi4^[1,3,5,7,8][i]));
  J=matrix(6,6,i,j,nfhilbert(L,W[i],W[j],formal[1])<0);
  H=matrix(6,#U,i,j,nfhilbert(L,W[i],U[j],other[1])!=
                    nfhilbert(L,W[i],U[j],other[2]));
  require(matrank(Mod(J,2))==6 && matrank(Mod(H,2))==5,"Hilbert ranks");
  print("quartic layer: class group C4 killed away from 2, Hilbert ranks 6,5")
};
layer431();

value(Q)={
  my(D=prod(i=1,#Q,kronecker(-1,Q[i])*Q[i]),F,R);
  require(D%4==1 && gcd(D,431)==1 && issquarefree(D),"signed product");
  F=ellminimalmodel(elltwist(E,D)); R=ellglobalred(F);
  require(F.disc==-431*D^6 && R[1]==431*D^2,"twist model");
  require(R[3]==2^#Q && elltors(F)[1]==1,"Tamagawa product and torsion");
  if(D>0,twistsum(D,plus431)/sp,twistsum(D,minus431)/sm)/R[3]
};

\\ The singleton has even valuations away from q and at the linear
\\ prime above q. Enforce the second dyadic condition of this curve.
singleton(v)={
  my(z=v[3]*u^v[4][2]);
  require(bits(z)[2]==0 && nfeltnorm(K,z)==v[1]^4,"singleton representative");
  z
};
checkpairs(Q,expected)={
  my(n=#Q,V=apply(vertex,Q),A=apply(singleton,V),H,B);
  H=matrix(n,n,i,j,if(i!=j,localbit(V[i],A[j],0),0));
  require(H==H~,"oriented cubic readings");
  B=matrix(n,n,i,j,if(i<j,value([Q[i],Q[j]]),0));
  require(B==expected,"central values");
  require((B+B~)%2==H,"unit graph");
  print(Q,"  ",B);
  H
};
Q=[7,13,17,31,37,43];
H=checkpairs(Q,[0,0,1,16,1,1;0,0,1,1,1,1;0,0,0,4,1,4;0,0,0,0,4,16;0,0,0,0,0,0;0,0,0,0,0,0]);
patterns=vector(4,j,my(i=[2,4,5,6][j]);[H[1,i],H[3,i]]);
require(#Set(patterns)==4,"extensions of 7 and 17");
print("patterns at 7 and 17: ",patterns);
{
  for(i=4,5,
    my(b=value([7,13,17,Q[i]]),J=vecextract(H,[1,2,3,i],[1,2,3,i]));
    require(b==if(i==4,1,4) && (b-matdet(J))%2==0,"four primes");
    print("fourth prime ",Q[i],"  ",b))
}
cycle431=checkpairs([73,79,239,743],[0,1,0,9;0,0,25,100;0,0,0,225;0,0,0,0]);
require(cycle431==[0,1,0,1;1,0,1,0;0,1,0,1;1,0,1,0],"original cycle");
print("21 pairs and 2 four-prime products passed");
"""


if __name__ == "__main__":
    result = gp(COMMON + LOCAL_TESTS + CHECK)
    if not result.endswith("21 pairs and 2 four-prime products passed"):
        raise ArithmeticError("incomplete replay")
    print(result)
