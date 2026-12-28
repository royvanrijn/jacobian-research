\\ The ICARM #5641 parameter line, and three small specializations.
require(b,why) = if(!b,error(why));
f=6174784*x^6-12102720*x^5+10989213*x^4-5815388*x^3+1819860*x^2-334464*x+36352;
g=[2016*x^3-1971*x^2+1458*x-288,-235440*x^3+375381*x^2-201258*x+36288];
u=[4*(49*x^2-32*x+10),2*(1322*x^2-1405*x+380)];
check_line() = {
  my(a=-7/8,b=-5/8,c=-1/4,d=3/16,A=a^3+1,R=a^2*d^2-b*c);
  my(H=b*x^2-c*x-a*d,G=(b^3-d^3)*x^3+3*b*R*x^2-3*c*R*x-(2*a^3*d^3+c^3+d^3));
  my(t=2822744/6978815,m=94574786321691514818630542453164741573);
  require(A+b^3+c^3+d^3+3*a*b*c*d==0 && A^2/4*(G^2+4*A*d^3*H^3)==(13/512)^6*f,"line");
  require(subst(f,x,t)==2^8*3^9*m/6978815^6,"record point");
  require(poldisc(f)!=0 && polsturm(f)==0,"smooth positive sextic");
  for(i=1,2,
    require(g[i]^2+3*f==3*u[i]^3,"norm");
    my(z=polresultant(g[i],u[i]));
    require(z && 13828542^10%z==0,"resultant"));
};
check_at(t,tests) = {
  my(F=-3*subst(f,x,t),U=subst(u,x,t),G=subst(g,x,t),B=matrix(2,2));
  for(i=1,2,require(bitand(gcd(G[i],U[i]),gcd(G[i],U[i])-1)==0,"coprime"));
  for(j=1,2,
    my([p,r,w]=tests[j]); require((F-r^2)%p==0 && r%p && isprime(p) && w%p!=1 && (w^3-1)%p==0,"residue field");
    for(i=1,2,
      my(s=Mod(3*(G[i]+r),p)^((p-1)/3));
      require(s!=0,"nonunit");
      B[j,i]=if(s==1,0,if(s==w,1,2))));
  require(matrank(Mod(B,3))==2,"dependent residues");
  print(t," residue exponents ",B);
};
\\ Direct point count over F_p and F_{p^2} using a nonsquare n.
jac(p,n,k) = {
  require(kronecker(n,p)==-1 && (k*pollead(f)*poldisc(f))%p!=0,"bad reduction");
  my(s=kronecker(k*pollead(f),p),t=1,z=Mod(1,p)*Mod(y,y^2-n));
  for(a=0,p-1,
    s+=kronecker(k*subst(f,x,a),p);
    for(b=0,p-1,
      my(h=lift(k*subst(f,x,a+b*z)));
      t+=kronecker(lift(polcoef(h,0)^2-n*polcoef(h,1)^2),p)));
  my(n1=p+1+s,n2=p^2+1+t,J=(n1^2+n2)/2-p);
  print([p,k,n1,n2,J]); J
};
count_forms(D) = {
  my(h=0);
  require(D<0 && isfundamental(D),"discriminant");
  forstep(b=D%2,sqrtint((-D)\3),2,
    my(v=(b^2-D)/4,L=divisors(v));
    for(i=1,#L,
      my(a=L[i]); if(a^2>v,break);
      if(a>=b,h+=if(!b || a==b || a^2==v,1,2))));
  h
};
run() = {
  check_line();
  for(t=0,1023,if(t%8==0 || t%8==6,
    my(z=(-3*subst(f,x,t))%1024); require(z==512 || z==768,"dyadic test")));
  require(kronecker(subst(f,x,8),7)==-1 && kronecker(subst(f,x,14),43)==-1 && kronecker(subst(f,x,-16),43)==-1,"unit exception");
  check_at(8,[[37,15,10],[61,2,13]]);
  check_at(14,[[7,2,2],[19,3,7]]);
  check_at(-16,[[13,5,3],[67,20,29]]);
  require(jac(17,3,-3)==315 && jac(37,2,-6)==1519,"Jacobian order");
  my(A=[Qfb(14502,6714,1022389),Qfb(8110,7918,1828741),Qfb(96238,-29622,156225)]);
  for(i=1,3,require(A[i].disc==-59261663316 && A[i]^3==A[i]^0,"extra class"));
  require(#Set(vector(27,i,Vec(qfbred(A[1]^((i-1)%3)*A[2]^(((i-1)\3)%3)*A[3]^((i-1)\9)))))==27,"extra rank");
  my(B=Qfb(175362,130260,193159)^428);
  require(B.disc==-118523326632 && B^27==B^0 && B^9!=B^0,"order 27");
  for(i=1,3,
    my(t=[8,14,-16][i],d=-3*subst(f,x,t),D=quaddisc(d),E=quaddisc(2*d),h=count_forms(D),k=count_forms(E));
    require(valuation(h,3)==if(i==1,3,2) && valuation(k,3)==3*(i==1),"specialization ranks");
    print([t,D,E,h,k]));
  print("line, reductions and class counts passed");
};
iferr(run(),err,print(err);quit(1));
quit(0);
