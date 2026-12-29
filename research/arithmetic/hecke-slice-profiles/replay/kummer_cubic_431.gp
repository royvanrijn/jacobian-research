\\ PARI/GP 2.15.4. Require no errors and the final pass message.
check(ok,msg)=if(!ok,print("FAIL ",msg);quit(1))
f(a,b)=8*a^3-556*a^2*b-38642*a*b^2-530029*b^3
sextic(a,b)=-f(a,b)*f(-a,b)
p=11; F=Mod(1,p)*f(x,1);
{
check(polisirreducible(Mod(1,3)*f(x,1)) &&
      poldisc(f(x,1))==-2^22*317^2*431,"branch action");
check(sextic(x,1)==64*634^3*((x^2/634-19321/2536)^3-139*(x^2/634-19321/2536)-634),"gluing identity");
disc=poldisc(f(x,1)+y*f(-x,1),x);
check(poldegree(disc,y)==4 && poldisc(disc,y)!=0 && subst(disc,y,0)!=0 &&
      polcoef(disc,1,y)!=0,"critical values of f/g");
check(polisirreducible(F) && poldisc(Mod(1,p)*sextic(x,1))!=0,"reduction at 11");
}
u=ffgen(F,'r); v=u^p; w=v^p;
full(A,B,k)=max(poldegree(A),poldegree(B))==k && poldegree(gcd(A,B))==0
row(z,t,k)=my(R=vector(k+1,i,z^(i-1)));concat(R,-t*R)
{
fit(Z,Y,k,S)=
  \\ One equation over F_(11^3) per Frobenius orbit, expanded over F_11.
  my(T=vector(6,i,row(Z[i],Y[i],k)));
  my(M=matrix(18,2*k+2,i,j,polcoef(T[1+(i-1)\3][j].pol,(i-1)%3)));
  my(K=matker(Mod(M,p)),d=matsize(K)[2]);
  if(d==0,return([0,0,0]));
  \\ A coprime pair of full degree would span the entire kernel.
  if(d>1,return([1,0,0]));
  my(A=Polrev(K[1..k+1,1]),B=Polrev(K[k+2..2*k+2,1]));
  if(!full(A,B,k),return([1,0,0]));
  for(i=1,6,check(subst(A,x,Z[i])==Y[i]*subst(B,x,Z[i]),"interpolation"));
  my(Q=divrem(sextic(A,B),S));
  check(Q[2]==0 && poldegree(Q[1])==6*k-18,"marked fibres");
  [1,1,issquare(Q[1]/pollead(Q[1]))]
}
{
cubic(B,c)=
  my(A=(x*B)%F+c*F);
  if(!full(A,B,3),return());
  good++;
  my(P=polrootsmod(A-u*B,u),N=polrootsmod(A+u*B,u));
  if(#P!=3||#N!=3,return());
  splitcount++;
  my(S=sextic(A,B));
  check(poldegree(S)==18 && poldisc(S)!=0,"distinct marks");
  P=select(z->z!=u,P);
  check(#P==2,"normalization");
  for(i=1,2,for(j=1,6,
    my(Z=concat([u,P[i],P[3-i]],vecextract(Vec(N),numtoperm(3,j-1))));
    if(splitcount==1 && i==1 && j==1,
      check(fit(Z,[u,u,u,-u,-u,-u],3,S)==[1,1,1],"positive control t=s");
      check(fit(Z,[v,u,u,-u,-u,-u],3,S)==[0,0,0],"changed orbit"));
    counts[1,]+=fit(Z,[u,-v,-w,u,-v,-w],6,S);
    counts[2,]+=fit(Z,[u,v,w,-u,-v,-w],7,S);
    counts[3,]+=fit(Z,[u,-v,-w,-u,v,w],7,S);
  ))
}
good=0; splitcount=0; counts=matrix(3,3);
{
\\ All monic denominators of degree zero through three, then all lifts.
for(n=0,3, for(i=0,p^n-1,
  B=Mod(1,p)*(x^n+Pol(digits(i,p)));
  for(c=0,p-1,cubic(B,c))
));
print("Cubics and split cubics ",[good,splitcount]);
print("Nonzero kernel, full degree, square residual ",counts);
check([good,splitcount]==[14508,1089],"cubic counts");
check(counts==[2,2,0;7,6,0;12,10,0],"second maps");
print("Cubic 431 checks passed.");
}
quit
