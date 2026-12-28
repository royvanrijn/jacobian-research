\\ Exact inputs and replay for HECKE_THETA_HIGHER_RANK.md, PARI/GP 2.15.4.
require(b,msg)=if(!b,error(msg));

\\ A row [A,U,V] represents (U+V sqrt(D))/2, norm A^3.
virtual(row,D)={
  my([A,U,V]=row);
  require(U^2-D*V^2==4*A^3 && gcd(A,6*D*V)==1,"virtual unit");
  require(polisirreducible(x^3-3*A*x-U),"trivial class");
};

\\ side 1 evaluates X at w in K, side 2 evaluates Y at s in L.
symbol(p,h,row,side)={
  my([A,U,V]=row,f=p%3,d=if(f==1,sqrt(Mod(-3,p)),Mod(Mod(1,p)*x,x^2+3)));
  my(z=(d-1)/2,b=(U+V*h*if(side==1,d,1/d))/2);
  if(b==0,require(U%p,"nonprimitive");b=1/Mod(U,p));
  b=b^((p^f-1)/3);
  for(k=0,2,if(b==z^(k*f%3),return(k)));
  error("cubic symbol")
};

ideal_values(n,row,tests,side)={
  my([A,U,V]=row,F=factor(abs(A)),p,h,R=vector(#tests));
  for(i=1,matsize(F)[1],
    p=F[i,1];require(isprime(p) && (6*n*V)%p,"ideal support");
    h=-U/Mod(V,p);require(h^2==if(side==1,-n,3*n),"quadratic root");
    R+=F[i,2]*vector(#tests,j,symbol(p,h,tests[j],side)));
  R%3
};

corrected(n,row,Y)={
  my([A,U,V]=row,e=lift(Mod(V/U,9))/3,s=Mod(x,x^2-3*n));
  my(z=lift((U+V*s)/(1+2*s)^(3*e)));
  require(type(e)=="t_INT" && valuation(polcoef(z,0),3)==0 && valuation(polcoef(z,1),3)>=2,"strict correction");
  (ideal_values(n,row,Y,2)-e*ideal_values(n,[1-12*n,1,2],Y,2))%3
};

\\ Compute det(P) det(B) without assuming the 3-part has exponent 3.
orientation(n,K,X,Y,C)={
  my(r=#X,G=[],J=[],p,w,z,I,P,B,E,orders=vector(r,i,3^valuation(K.cyc[i],3)));
  forprime(p=5,211,
    if(kronecker(-n,p)!=1,next);
    w=sqrt(Mod(-n,p)); z=vector(r,i,symbol(p,w,X[i],1))~;
    if(matrank(Mod(Mat(concat(G,[z])),3))==#G,next);
    I=idealhnf(K,p,Mod(x-lift(w),x^2+n));
    G=concat(G,[z]); J=concat(J,[bnfisprincipal(K,I,0)]);
    if(#G==r,break));
  require(#G==r && matdet(Mat(J))%3,"character basis");
  P=lift(Mat(G)*Mod(Mat(J),3)^(-1));
  B=matrix(r,r);E=matdiagonal(orders)/3;
  for(j=1,r,
    my([A,U,V]=Y[j]);
    I=idealhnf(K,abs(A),Mod(U+V*x,x^2+n));
    require(idealpow(K,I,3)==idealhnf(K,Mod((U+V*x)/2,x^2+n)),"ideal cube");
    B[,j]=E^(-1)*bnfisprincipal(K,I,0));
  require(denominator(B)==1 && matdet(B)%3 && (P*E*B-C)%3==0*B,"ideal coordinates");
  lift(Mod(matdet(P)*matdet(B)/(2^(r+1)*(K.no/vecprod(orders))),3))
};

\\ A list of [t,sign] certifies one row of N or H'. Only entries
\\ strictly above the diagonal are used. The second test vanishes at 3.
norm_entry(n,row,test,side,pairs)={
  my([A,U,V]=row,D=if(side==2,3*n,-n),f=x^3-3*A*x-U);
  my(values=apply(t->subst(f,x,t[1]),pairs),res=0);
  require(ispower(abs(prod(k=1,#pairs,values[k]^pairs[k][2])/3),3),"norm");
  my(pr=Vec(factor(abs(vecprod(values)))[,1]));
  for(j=1,#pr,
    my(p=pr[j]);require(isprime(p),"prime");
    if(p==3 || kronecker(D,p)!=1,next);
    require((2*V)%p,"bad support");
    my(b=polrootsmod(f,p));require(#b==3,"split roots");
    my(h=(b[2]-b[3])*(b[1]^2-A)/(if(side==2,1,-3)*V));
    require(h^2==D,"orientation");
    my(v=sum(k=1,#pairs,my(t=pairs[k][1]);pairs[k][2]*valuation(values[k],p)*((t==b[2])-(t==b[3]))));
    res+=v*symbol(p,h,test,side));
  res%3
};

diagonal(n,rows,side,data)={
  my(r=#rows,T=matrix(r,r));
  if(side==2,
    for(j=2,r,my([A,U,V]=rows[j],b=(U+V*Mod(x,x^2+n))/2);
      require(lift(Mod(1,9)*lift(b^8-1))==0,"wild test")));
  for(i=1,r-1,for(j=i+1,r,T[i,j]=norm_entry(n,rows[i],rows[j],side,data[i])));
  (T-T~)%3
};

\\ Complete the square in x, then test both possible signs.
theta_value(n)={
  my(count=0,v);
  for(z=-sqrtint(n\27),sqrtint(n\27),
    for(y=-sqrtint(n\27),sqrtint(n\27),
      if(issquare(n-27*(y^2+z^2),&v) && (v+z)%2==0,count+=1+(v!=0))));
  for(z=-sqrtint(n\27),sqrtint(n\27),
    for(y=-sqrtint(2*n\27),sqrtint(2*n\27),
      if(issquare(7*n-108*(y^2+y*z+2*z^2),&v),
        count-=((v-2*y-z)%7==0)+(v!=0 && (-v-2*y-z)%7==0))));
  count/2
};

\\ The polynomial has integral coefficients after multiplying by 9.
cohen(n)={
  my(d=3*n,F=-9*d^13*subst(bernpol(14),x,x/d)/14);
  require(denominator(F)==1,"Bernoulli denominator");
  my(t=vector(2187,i,lift(Mod(subst(F,x,i),2187))));
  my(z=sum(k=1,d,kronecker(d,k)*t[1+(k-1)%2187]));
  require(z%9==0,"special value integrality");
  (n^7*z/9)%243
};

points(n,P,Q)={
  my(E=ellinit([0,-16*n^3]),F=ellinit([0,-16*n^3],13));
  require(ellisoncurve(E,P) && ellisoncurve(E,Q) && n%13,"rational points");
  require(1+sum(a=0,12,1+kronecker(a^3-16*n^3,13))==9,"point count");
  my(A=lift(ellmul(F,P,1)),B=lift(ellmul(F,Q,1)));
  require(#A==2 && #B==2 && A[1]!=B[1] && ellmul(F,A,3)==[0] && ellmul(F,B,3)==[0],"independence");
  print("  reductions ",A," ",B)
};

example(n,cyc,X,Y,ny,hx,a,b,c,expected)={
  my(r=#X,K=bnfinit(x^2+n,1),C,D,M,N,H,unit,lam,S,t,R,L,v,scalar,kappa,q);
  require(n%12==7 && issquarefree(n) && K.disc==-n && isfundamental(3*n),"progression");
  require(bnfcertify(K)==1 && K.cyc==cyc && #cyc==r && #Y==r && vecmin(cyc)%3==0,"class group");
  for(i=1,r,virtual(X[i],3*n);virtual(Y[i],-n));
  C=Mat(apply(t->ideal_values(n,t,X,1)~,Y));
  D=Mat(apply(t->corrected(n,t,Y)~,X))~;
  M=(C+D)%3;
  unit=orientation(n,K,X,Y,C);
  if(n==4027,
    my(edges=[[221,6326,28],[247,3265,111]]);
    for(i=1,2,virtual(edges[i],-n));
    require(Mat(apply(t->ideal_values(n,t,X,1)~,edges))==[2,0;2,2],"coherent triangle"));
  N=diagonal(n,Y,2,ny); H=diagonal(n,X,1,hx);
  require(matrank(Mod(M,3))==r-1 && a*M%3==vector(r) && M*c~%3==vector(r)~,"nullspaces");
  require((b*M+c*N)%3==vector(r),"radical");
  lam=0;for(i=1,2,if((matadjoint(M)-i*c~*a)%3==0*M,lam=i));
  require(lam && unit && a!=vector(r) && c!=vector(r),"adjugate");
  S=cohen(n);t=theta_value(n);R=(t-S)/27%3;
  L=sum(i=1,n\3,(n-6*i)*kronecker(i,n));v=valuation(L,3);
  require(valuation(S,3)==r+1 && (S-n^7*(4*L-6*K.no))%27==0,"Tate values");
  scalar=lift(Mod(unit*S/3^(r+1)/lam,3));kappa=a*H*b~%3;q=(scalar+kappa)%3;
  print(n," C=",C," D=",D," M=",M," N=",N," H'=",H);
  print("  [B,b2,c,S,R,unit,lambda,scalar,correction,q] ",[L,v,t,S,R,unit,lam,scalar,kappa,q]);
  require([C,D,N,H,L,t,S,R,unit,lam,scalar,kappa,q]==expected,"example");
  require((lam*kappa/unit-(t-S)/3^(r+1))%3==0,"signed comparison");
};

run()={
  example(4027,[3,3],[[-47,2558,24],[73,2918,24]],[[13,69,1],[19,153,1]],
    [[[0,1],[-4,-1]]],[[[2,-1],[-5,1],[6,1],[-7,1],[8,-1]]],
    [2,1],[2,0],[1,1],
    [[2,1;0,2],[0,0;2,2],[0,1;2,0],[0,2;1,0],-92772,0,189,2,2,2,1,2,0]);
  points(4027,[273836/25,-64866916/125],[4135729/225,7670512817/3375]);
  example(124231,[63,3],[[-89,731,3],[-83,1033,3]],[[1033,66342,8],[563,26708,2]],
    [[[-15,1],[-27,1],[29,1],[-42,-1]]],[[[8,-1],[14,1]]],
    [1,0],[0,1],[0,1],
    [[0,1;0,2],[0,2;2,1],[0,2;1,0],[0,1;2,0],-8651124,27,135,2,2,1,1,1,2]);
  example(124771,[33,3],[[1033,68006,24],[199,40768,66]],[[47,539,1],[37,279,1]],
    [[[0,-1],[-3,1],[-4,1],[7,-1]]],[[[-10,-1],[-13,-1],[-16,1],[-21,1],[-23,-1]]],
    [1,0],[0,2],[2,1],
    [[1,0;0,2],[2,0;1,2],[0,2;1,0],[0,0;0,0],-15274764,27,189,0,2,2,1,0,1]);
  example(3321607,[63,3,3],[[-281,965,3],[-143,8831,3],[1087,72299,3]],
    [[533,23506,4],[859,17028,26],[1189,17118,44]],
    [[[1,-1],[-23,-1],[23,1]],[[0,-1],[-6,-1],[-13,1],[-27,-1]]],
    [[[1,-1],[-3,1],[-5,-1],[-10,1],[-11,-1],[11,1],[12,1],[28,-1],[-33,1]],[[5,-1]]],
    [1,0,1],[1,0,0],[0,2,1],
    [[0,1,0;1,0,1;0,2,0],[2,0,1;1,0,2;1,0,2],[0,1,0;2,0,1;0,2,0],[0,0,2;0,0,0;1,0,0],-1324766340,0,162,0,1,1,2,1,0]);
  points(3321607,[1248924232/9,44132292249796/27],[1513299475589999277072217/65344882450855401,1817130612888743677276273280974055195/16703880391924348071811851]);
  print("passed")
};
iferr(run(),err,print(err);quit(1));
quit(0);
