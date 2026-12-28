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
norm_row(i,data,P) = {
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
    if(p<=3 || m%p==0 || kronecker(3*m,p)!=1,next);
    b=polrootsmod(f,p);
    require(#b==3,"split roots");
    s=(b[2]-b[3])*(b[1]^2-X)/(4*Z^3);
    require(s^2==3*m,"orientation");
    k=0;
    for(l=1,#v,
      require(subst(f,x,v[l][1])%p==0,"root assignment");
      k+=v[l][2]*if(v[l][1]==b[2],1,if(v[l][1]==b[3],-1,0)));
    if(k%3,R+=k*vector(9,l,symbol(p,s,P[l],2))));
  R%3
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
  print("passed: nine norms, mixed rank 8, alternating rank 16, radical dimension 2")
};
iferr(run(),err,print(err);quit(1));
quit(0);
