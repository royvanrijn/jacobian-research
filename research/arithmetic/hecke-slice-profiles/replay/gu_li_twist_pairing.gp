\\ Exact certificates for HECKE_GU_LI_TWISTS.md. Run from the repository root.
require(b,msg) = if(!b,error(msg));
m = 94574786321691514818630542453164741573;
q = 196375809688292829164869970064773;
certificate = "research/arithmetic/hecke-slice-profiles/data/gu_li_twist_norms.txt";

factors(n) = {
  require(n!=0 && type(n)=="t_INT","factor domain");
  my(F=factor(abs(n)));
  require(prod(i=1,matsize(F)[1],isprime(F[i,1])*F[i,1]^F[i,2])==abs(n),"factorization");
  F
};

two_descent() = {
  require(401*1201*q==m && isprime(401) && isprime(1201) && isprime(q),"primes");
  require(m%8==5 && m%3==1 && Mod(2,1201)^400==570,"local types");
  my(P=[401,q],r,p,g,z,signs=matrix(2,3));
  my(a=[x-1,401*(1+6*x+x^2),q*(4424621753-8574016828*x+36172286525*x^2)]);
  require(apply(b->norm(Mod(b,x^3-2)),a)==[1,401^4,q^4],"pure cubic norms");
  for(i=1,2,
    p=P[i]; require(p%3==2,"linear factor");
    r=Mod(2,p^2)^((2*p-1)/3);
    r-=(r^3-2)/(3*r^2);
    require(r^3==2,"lift");
    for(j=1,3,
      g=a[j]/if(j==i+1,p,1);
      z=lift(subst(g,x,r));
      if(j==i+1,require(valuation(z,p)==1,"valuation");z=3*z/p);
      signs[i,j]=kronecker(z,p)));
  require(signs==[1,1,-1;-1,-1,1],"odd local signs");
  require(polcoef(a[1]*a[2],1)%2==1,"dyadic obstruction");
  print("2-descent signs ",signs,", surviving product excluded at 2 for -m")
};

calibrate() = {
  my(a=ffgen(Mod(1,7)*(x^3-2),'a),E=ellinit([0,16],a));
  my(R=[a+3,4*a^2+a+1]);
  require(ellisoncurve(E,R) && ellmul(E,R,3)==[3,6],"third of Q");
  require(ellsub(E,apply(z->z^7,R),ellmul(E,R,4))==[0,4],"Frobenius sign")
};

\\ h is w at an imaginary prime (side=1), s at a real prime (side=2).
\\ The symbol at the conjugate Kummer element has the inverse value.
symbol(p,h,row,side) = {
  my([X,Y,Z]=row,f=if(p%3==1,1,2));
  my(d=if(f==1,sqrt(Mod(-3,p)),Mod(Mod(1,p)*x,x^2+3)),z=(d-1)/2);
  my(b=Y+if(side==1,6*h*d,2*h/d)*Z^3);
  if(b==0,require(Y%p,"common divisor");b=1/Mod(2*Y,p));
  b=b^((p^f-1)/3);
  for(k=0,2,if(b==z^(k*f%3),return(k)));
  error("cubic symbol")
};

\\ Sum the nine characters on the ideal with displayed norm and root.
evaluate_ideal(X,U,V,rows,side) = {
  my(F=factors(X),p,h,R=vector(9));
  for(i=1,matsize(F)[1],
    p=F[i,1]; if(p<=3 || m%p==0,next);
    h=-U/Mod(V,p);
    require(h^2==if(side==1,-m,3*m),"quadratic root");
    R+=F[i,2]*vector(9,j,symbol(p,h,rows[j],side)));
  R%3
};

check_point(row,k) = {
  my([X,Y,Z]=row);
  require(X^3==Y^2-k*Z^6 && Z>0 && gcd(X,Z)==1,"Mordell input")
};

corrected(row,c,P) = {
  my([X,Y,Z]=row,[u,v]=c,s=Mod(x,x^2-3*m));
  my(a=(Y+6*Z^3*s)/s^(3*valuation(X,3)));
  require(u%3 && lift(Mod(1,27)*lift(a-(u+v*s)^3))==0,"local ninth power");
  require(gcd(u,v)==2^valuation(gcd(u,v),2),"odd content");
  evaluate_ideal(X,Y,6*Z^3,P,2)-evaluate_ideal(u^2-3*m*v^2,u,v,P,2)
};

\\ Record the signed valuations of each f(t) by prime and root t mod p.
norm_row(i,data,P,{other=0}) = {
  my(radicand=if(other,-m,3*m),scale=if(other,-36,4));
  my([X,Y,Z]=P[i],f=x^3-3*X*x-2*Y,L=Map(),A,F,t,p,R=vector(9),v,b,s,k);
  for(h=1,2,
    A=data[3*i-2+h];
    for(j=1,#A,
      t=A[j]; F=factors(subst(f,x,t));
      for(l=1,matsize(F)[1],
        p=F[l,1];
        if(!mapisdefined(L,p),mapput(L,p,[]));
        mapput(L,p,concat(mapget(L,p),[[t%p,(3-2*h)*F[l,2]]])))));
  require(mapisdefined(L,3),"missing norm prime");
  my(keys=Vec(L));
  for(j=1,#keys,
    p=keys[j]; v=mapget(L,p);
    require((sum(l=1,#v,v[l][2])-(p==3))%3==0,"norm mod cubes");
    if(p<=3 || m%p==0 || kronecker(radicand,p)!=1,next);
    b=polrootsmod(f,p);
    require(#b==3,"split roots");
    s=(b[2]-b[3])*(b[1]^2-X)/(scale*Z^3);
    require(s^2==radicand,"orientation");
    k=0;
    for(l=1,#v,
      require(subst(f,x,v[l][1])%p==0,"root assignment");
      k+=v[l][2]*if(v[l][1]==b[2],1,if(v[l][1]==b[3],-1,0)));
    if(k%3,R+=k*vector(9,l,symbol(p,s,P[l],2-other))));
  R%3
};

\\ The two specializations and the quadratic coefficient for the 27-test.
\\ The ith auxiliary prime is inert in K, split in L, and -1 mod 27.
aux = [593,647,809,863,1511,2699,2753,2861,2969];
u = 3*m;
rad = apply(p->sqrt(Mod(u,p)),aux);
delta(p) = if(p%3==1,sqrt(Mod(-3,p)),Mod(Mod(1,p)*x,x^2+3));
bval(P,i,w) = P[i][2]+2*P[i][3]^3*w;
rootsF(p) = {
  my(r=polrootsmod(x^3-3*x+1,p)[1]);
  [r,2-r-r^2,r^2-2]
};

\\ Ninth root compatible with the FIRST root of the cyclic cubic and d.
residue9(a,d,p,f) = {
  my(z=(d-1)/2,r=rootsF(p)[1],t=(z+r)/(r^2-1),b=a^((p^f-1)/9));
  require(t^3==z && t+1/t==r,"root compatibility");
  for(k=0,8,if(b==t^(k*f%9),return(k)));
  error("ninth residue")
};

\\ Local coordinate in L at 3 modulo rational scalars, s and 27th powers.
slope(a,b) = {
  if(valuation(a,3)>valuation(b,3),[a,b]=[u*b,a]);
  my(v=Mod(b/a,27),z=0);
  for(k=0,26,if(z==v,return(k));z=(z+1)/Mod(1+u*z,27));
  error("slope")
};

\\ Valuations of the minus projection of the product. Verify all primes.
real_lift(terms) = {
  my(H=Map(),a,b,e,F,p,k,s,t=0,V=vector(9));
  for(i=1,#terms,
    [a,b,e]=terms[i];require(gcd(a,b)==2^valuation(gcd(a,b),2)*3^valuation(gcd(a,b),3),"content");
    t+=e*slope(a,b); F=factors(a^2-u*b^2);
    for(j=1,matsize(F)[1],
      p=F[j,1]; if(p<=3 || m%p==0,next);
      s=sqrt(Mod(u,p));k=e*F[j,2]*if(a+b*s==0,1,-1);
      mapput(H,p,k+if(mapisdefined(H,p),mapget(H,p),0))));
  require(t%27==0,"strict at three");
  my(keys=Vec(H));
  for(i=1,#keys,p=keys[i];k=14*mapget(H,p)%27;
    if(setsearch(aux,p),V[setsearch(aux,p)]=k,require(!k,"unwanted ramification")));
  V
};

\\ X(6) on a split K-prime. Remove uniformizer powers before reduction.
real_frob(terms,p,w) = {
  my(d=delta(p),s=w*d,f=if(p%3==1,1,2),z=1,a,b,e,n,h);
  for(i=1,#terms,
    [a,b,e]=terms[i];n=a^2-u*b^2;h=valuation(n,p);
    z*=if(!h,(a+b*s)/(a-b*s),
       if(a+b*s==0,(n/p^h)/(a-b*s)^2,(a+b*s)^2/(n/p^h)))^(e%9));
  5*residue9(z,d,p,f)%9
};

\\ X(0) on principal ideals by reciprocity. Rational factors cancel.
principal(g,V) = {
  if(type(g)=="t_INT" || type(g)=="t_FRAC",return(0));
  require(type(g)=="t_COL" && #g==2,"ideal multiplier");
  my([a,b]=Vec(g));
  sum(i=1,9,my(p=aux[i],d=delta(p),k=valuation(gcd(a,b),p));
    2*V[i]*residue9(a/p^k+(b/p^k)*(rad[i]/d),d,p,2))%9
};

\\ Track compact principal factors under reduction. All exponents here
\\ are integers. The final reduced ideal must actually be the unit ideal.
constant_frob(p,w,values,ray) = {
  my([K,J,invC,cv,V]=ray,c=lift(invC*values),I=[p,lift(-w);0,1]);
  my(N=2755289051405732304/3^9);
  for(i=1,9,if(c[i],I=idealmul(K,I,idealpow(K,J[i],-c[i]))));
  my(A=matid(2),h=0,e,g,B);
  my(bits=binary(N));
  for(i=1,#bits,
    B=idealpow(K,A,2);if(bits[i],B=idealmul(K,B,I));
    e=idealred(K,[B,1]);A=e[1];g=e[2];
    require(idealmul(K,A,idealhnf(K,g))==B,"principal factor");
    h=(2*h+principal(g,V))%9);
  require(A==matid(2),"principal power");
  (cv*c+h*lift(Mod(N,9)^-1))%9
};

beta(v,r,w) = sum(j=1,6,v[j]*r^((j-1)%3)*w^((j-1)\3));
trace1(p,s,bb) = {
  my(d=delta(p),w=s/d,T=rootsF(p));
  my(z=prod(j=1,3,(beta(bb[1],T[j],w)*beta(bb[2],T[j],w))^(j-1)));
  residue9(z,d,p,2)%3
};

\\ Precision is increased above the denominator valuation. Reject zeros.
valbeta(p,wr,v) = {
  my(den=denominator(v),k=valuation(den,p),q=p^6,w=Mod(lift(wr),q),r,T=rootsF(p),a);
  for(i=1,3,w-=(w^2+m)/(2*w));
  require(w^2==-m,"quadratic lift");
  vector(3,j,r=Mod(lift(T[j]),q);for(i=1,3,r-=(r^3-3*r+1)/(3*r^2-3));
    a=lift(beta(v*den,r,w));require(a!=0 && r^3-3*r+1==0,"cubic lift");
    valuation(a,p)-k)
};

\\ Sum the coefficients of U and U^2 outside the auxiliary primes over K.
transfer(i,v,P,S,left,ray,terms) = {
  my(w=Mod(y,y^2+m),r=Mod(x,x^3-3*x+1),n=P[i][1],den=denominator(v));
  require(#v==6 && norm(beta(v,r,w))==bval(P,i,w),"cyclic norm");
  my(tt=factors(n*den),c=[0,0],p,h,b,t,values,z,g,k,d);
  for(j=1,matsize(tt)[1],
    p=tt[j,1]; if(p==2,next);
    require(!setsearch(aux,p) && p!=3 && kronecker(-m,p)==1,"norm support");
    h=sqrt(Mod(-m,p));
    forstep(sign=-1,1,2,
      w=sign*h;b=bval(P,i,w);
      values=vector(9,l,symbol(p,w,S[l],1))~; z=left*values%3;
      if((p^2-1)%9,
        require(den%p && valuation(n,p)==1,"inert norm");
        if(b==0,c[2]+=z);next);
      t=valbeta(p,w,v);require(vecsum(t)==if(b==0,3*valuation(n,p),0),"valuation sum");
      if(t==[0,0,0],next);
      g=constant_frob(p,w,values,ray); k=real_frob(terms,p,w);
      require(g%3==z && k%3==z && sum(l=1,3,t[l])%3==0,"Frobenius compatibility");
      d=2*(k-g)/3%3;
      c+=[(t[2]+2*t[3])*z,(t[2]+2*t[3])*d+t[3]*z]));
  c%3
};

higher(oldP,oldS,C,D,M,ker) = {
  my(data=readvec("research/arithmetic/hecke-slice-profiles/data/gu_li_isogeny.txt"));
  require(#data==111,"isogeny certificate length");
  my(S=vector(9,i,data[3*i-2]),P=concat(oldP,[data[28]]),bb=data[29..30]);
  my(U=matrix(9,9),E=U,X,Y,Z);
  my(left=lift(ker[1..9,1]~),mix=lift(ker[1..9,2]~),right=lift(ker[10..18,2]));
  check_point(P[10],-4*m);
  for(i=1,9,
    check_point(S[i],108*m);[X,Y,Z]=S[i];
    require((Z==1 || Z==2) && slope(Y,6*Z^3)%3==0,"other strict basis");
    [X,Y,Z]=P[i];E[,i]=evaluate_ideal(X,Y,2*Z^3,S,1)~;
    U[i,]=norm_row(i,data,S,1));
  my(W=Mod(E,3)/C,aa=lift(left/W),H=W^-1*U*(W~)^-1);
  require(matrank(H)==8 && H+H~==0*H,"other alternating block");
  require(lift(left*H)==[0,0,0,1,1,1,0,0,0] && left*H*mix~==0,"correction");
  require(matrank(matconcat([H,M;-M~,0*M]))==16,"intermediate pairing");
  print("opposite block in new basis = ",U);
  print("opposite row = ",lift(left*H),", correction 0");

  my(terms=concat(vector(9,i,[S[i][2],6*S[i][3]^3,aa[i]]),
       apply(t->[t[1]+sqrtint(u),1,3*t[2]],concat(data[31..111]))));
  my(V1=real_lift(terms),cv=(left*C)%3,K=nfinit(x^2+m),J=vector(9),r);
  for(i=1,9,
    [X,Y,Z]=P[i];
    r=if(X%2,lift(Mod(Y,X)/(2*Z^3)),lift(Mod(Y/2,X/2)/Z^3));
    if(X%2==0 && r%2==0,r+=X/2);
    J[i]=[X,r;0,1];
    require(idealpow(K,J[i],3)==idealhnf(K,bval(P,i,x)),"ideal cube");
    require(isprime(aux[i]) && (aux[i]+1)%27==0 && rad[i]^2==u,"auxiliary place"));
  my(F=matrix(9,10,i,j,my(d=delta(aux[i]));residue9(bval(P,j,rad[i]/d),d,aux[i],2)));
  my(Yb=(F[,9]+F[,10])%9); F=F[,1..9];
  require(matrank(Mod(F,3))==9 && Yb%3==(F*right)%3,"dual coordinates");
  my(G=lift(Mod(F,3)^-1),V0=15*cv*G);
  V0=(V0+(15*cv-V0*F)*G)%27;
  require((2*V0*F-3*cv)%27==0*cv && (2*V1*F-3*left*D)%9==0*cv,"endpoints");
  require((2*V1-V0)%9==0*cv && V0%3==0*cv,"order-nine lift");
  print("V(0) = ",V0,", V(6) = ",V1,", y = ",Yb);
  my(ray=[K,J,Mod(C,3)^-1,cv,V0],sumF=[0,0]);
  for(i=1,2,
    my(c=transfer(i+8,bb[i],P,oldS,left,ray,terms));
    print("norm ",i+8," coefficients ",c);sumF+=c);
  my(vt=(2*(V1-V0)/3)%3,yt=vector(9,i,trace1(aux[i],rad[i],bb))~);
  require((2*vt*Yb-sumF[1])%3==0,"linear reciprocity");
  my(c2=(2*sumF[2]-vt*yt)%3,pair=((2*V1-V0)*Yb+18*c2)%27);
  print("linear vectors ",vt,", ",yt);
  print("scalar endpoints ",[V0*Yb,V1*Yb]%27,", quadratic coefficient ",c2,", value at 12 = ",pair);
  require(pair==18,"higher pairing");
  print("passed: higher entry 2 in units of -1/3, e = 2")
};

run() = {
  two_descent(); calibrate();
  my(data=readvec(certificate));
  require(#data==27,"certificate length");
  my(P=vector(9,i,data[3*i-2][1]),S=vector(9,i,data[3*i-2][2]));
  my(C=matrix(9,9),D=C,U=C,w=Mod(x,x^2+m),h=[1,1,1,0,2,2,1,0,2]);
  for(i=1,9,
    check_point(P[i],-4*m);check_point(S[i],108*m);
    my([X,Y,Z]=P[i]);
    require(lift(Mod(1,9)*lift((Y+2*Z^3*w)^8-1-6*h[i]*w))==0,"wild line");
    C[,i]=evaluate_ideal(X,Y,2*Z^3,S,1)~;
    D[i,]=corrected(S[i],data[3*i-2][3],P);
    U[i,]=norm_row(i,data,P));
  my(M=(C+D)%3,N=(U-(U[,1]+U[1,]~-U[1,1]*h~)*h)%3);
  require(matrank(Mod(C,3))==9,"basis");
  require(matrank(Mod(M,3))==8 && (N+N~)%3==0*N,"pairing blocks");
  my(T=Mod(matconcat([0*M,M;-M~,N]),3));
  my(K=Mod([1,2,0,2,2,2,0,1,1,0,0,0,0,0,0,0,0,0;1,2,1,1,2,0,2,0,0,1,0,2,1,0,2,2,0,1]~,3));
  require(matrank(T)==16 && matrank(K)==2 && T*K==0*K,"radical");
  print("C = ",C);print("D = ",D%3);print("U = ",U);
  print("M = ",M);print("N = ",N);print("radical rows = ",lift(K~));
  print("passed: nine norms, mixed rank 8, alternating rank 16, radical dimension 2");
  higher(P,S,C,D,M,K)
};
iferr(run(),err,print(err);quit(1));
quit(0);
