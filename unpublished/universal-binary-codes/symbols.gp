require(b,s)=if(!b,error(s));
E=ellinit([1,-1,1,-9,-8]);
require(ellglobalred(E)[1]==431 && E.disc==-431,"minimal curve");
require([ellap(E,2),ellap(E,3)]==[-1,3],"Hecke eigenvalues");


require(ellap(E,23)==1 && polisirreducible(x^3-x-8) && nfdisc(x^3-x-8)==-431,"residual field");
require(#idealprimedec(nfinit(x^3-x-8),2)==3,"dyadic splitting");
{
  my(K=nfinit(x^3-x-8), g=[(x^2-x-2)/2,(x^2-3*x+2)/2,x-2]);
  require(#Set(apply(a->idealhnf(K,a),g))==3,"distinct dyadic ideals");
  for(i=1,3,
    require(denominator(nfalgtobasis(K,g[i]))==1 && nfeltnorm(K,g[i])==2,"dyadic generator"));
  require(nfeltnorm(K,13-6*x)==1,"balancing unit");
  forprime(p=3,5,require(#idealprimedec(K,p)==1,"inert small prime"))
}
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
  my(t4=(y4^2-y4)/2,
     uu=[y4,t4,t4-pi4^2*y4,
         -4+23*pi4+pi4^2-7*pi4^3+(-9+7*pi4+3*pi4^2-2*pi4^3)*y4+(-7+3*pi4+2*pi4^2-pi4^3)*t4,
         17+20*pi4-6*pi4^2-5*pi4^3+(13+19*pi4-5*pi4^2-5*pi4^3)*y4+(11+8*pi4-4*pi4^2-2*pi4^3)*t4]);
  require(apply(v->nfeltnorm(L,v),uu)==[4096,4096,1024,-4,2],"witness norms");
  require(vecmin(apply(v->denominator(nfalgtobasis(L,v))==1,uu)),"integral witnesses");
  require(bnfisprincipal(L,formal[1],0)[1]%4==0,"formal prime principal");
  require(vecmin(apply(v->bnfisprincipal(L,v,0)[1]%2,other))==1,"other primes generate");
  H=matrix(5,5,i,j,nfhilbert(L,W[i],uu[j],other[1])!=nfhilbert(L,W[i],uu[j],other[2]));
  require(H==[1,0,1,0,1;0,1,1,0,0;0,0,1,0,1;0,0,0,0,1;0,0,0,1,1],"explicit Hilbert matrix");
  require(matrank(Mod(H,2))==5,"explicit witnesses");
  print("Five explicit two-units, pairing matrix ", H);
  print("quartic layer: class group C4 killed away from 2, Hilbert ranks 6,5")
};
layer431();

\\ Compare exact negative twist ratios with the separate lattice counts.
small=[3,7*13,7*17,7*37,7*73,7*89,3*13*17,3*13*37,3*13*73];
print("Ratios ",vector(#small,i,twistsum(-small[i],minus431)/sm));
print("Checks complete")
