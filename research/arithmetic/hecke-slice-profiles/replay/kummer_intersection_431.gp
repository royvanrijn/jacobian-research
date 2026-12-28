\\ Run at repository root with gp -q -f -s 512M on standard input.
read("research/arithmetic/hecke-slice-profiles/replay/kummer_infinite_431.gp");
\\ R,S above are the two abscissae of the matched translation, s is k/h.
halfpoly(q)=sum(i=0,9,polcoef(q,2*i,s)*x^i);
{
quotient(q)=
  my(P=halfpoly(numerator(q))/halfpoly(denominator(q)));
  check(subst(P,x,s^2)==q,"even parametrization");
  P;
}
dup(q)=(q^4-2*a*q^2-8*b*q+a^2)/(4*F(q));
swap(q)=subst(q,x,y);
eq(P,Q)=numerator(P)*swap(denominator(Q))-denominator(P)*swap(numerator(Q));
crit(t)=((e-t*b)^2*27+4*c^3+4*t^2*a^3)^2-64*c^3*t^2*a^3;
red(q)=Mod(1,19)*q;
cop(P,Q)=poldegree(gcd(red(P),red(Q)))==0;
{
  X=quotient(descend(R)); V=quotient(descend(S));
  check(G(V)==F(X)/x^3,"ratio");
  H=denominator(X)/x;
  check(poldegree(H)==6 && type(H)=="t_POL" && subst(H,x,0)!=0,"poles");
  check(poldegree(denominator(V)/(x^2*H))==0 && type(denominator(V)/(x^2*H))!="t_RFRAC","same poles");
  check(poldegree(gcd(H,deriv(H)))==0 && poldegree(gcd(H,subst(H,x,x/4)))==0,"direction collisions");
  for(i=1,3,
    P=[X,V,dup(X)][i]; n=[9,9,36][i];
    check(poldegree(red(numerator(P)))==n && cop(numerator(P),denominator(P)),"map degrees"));
  U=eq(X,dup(X)); W=eq(V,V);
  L=polresultant(U,W,x); L=L/content(L);
  check(poldegree(polresultant(red(U),red(W),x))==396,"forward degree mod 19");
  Q=L/(y^9*swap(H)^8); Q=Q/content(Q);
  check(type(Q)=="t_POL" && poldegree(L)==396 && poldegree(red(Q))==339,"boundary removal");
  check(cop(Q,deriv(Q)) && cop(Q,swap(x*H*numerator(F(X)))),"affine etale");
  bad=numerator(crit(x^(-3)));
  check(cop(Q,swap(bad)) && cop(Q,polresultant(red(U),red(bad),x)),"smooth parameters");
  \\ The other projection has no repetitions either.
  rev=polresultant(red(U),red(W),y);
  check(poldegree(rev)==396,"reverse degree");
  rev=rev/gcd(rev,red(x*H)^10);
  check(poldegree(rev)==339 && poldegree(gcd(rev,deriv(rev)))==0,"separate branches");
  pat=apply(poldegree,factor(red(Q))[,1]);
  check(Vec(pat)==[1,1,1,5,7,12,15,44,100,153],"cycle lengths");
  print("Residual degree 339, mod 19 degrees ",Vec(pat));
  roots=lift(polrootsmod(Q,19));
  check(Vec(roots)==[2,14,17],"rational parameters");
  for(i=1,3,
    j=roots[i]; h=Mod(j,19);
    g=gcd(subst(U,y,h),subst(W,y,h));
    check(poldegree(g)==1,"one partner");
    k=lift(-polcoef(g,0)/polcoef(g,1));
    check(k==[2,8,17][i] && kronecker(j,19)==if(i==3,1,-1) && kronecker(j*k,19)==1,"sign lift");
    print("r,w and characters ",[j,k,kronecker(j,19),kronecker(k,19)]));
  check(lift(subst([X,V],x,Mod(17,19)))==[6,15] && Mod(F(6),19)!=0,"fixed point");
  check(Vec(lift(polrootsmod(H,19)))==[12,16] && kronecker(12,19)==-1 && kronecker(16,19)==1,"square poles");
  check(subst(deriv(H),x,Mod(12,19))==0 && subst(deriv(H, x),x,Mod(16,19))!=0,"pole multiplicity");
  check(poldegree(gcd(red(H),red(deriv(H))))==1,"one double pole");
  LE=8608*61*8689; LA=173760*61*8689;
  for(i=1,2,
    l=[19,4861][i]; M=traces(l);
    orders=[l+1-M[1],l+1+M[1],l+1-M[2],l+1+M[2]];
    check(isprime(l) && orders==[[13,27,17,23],[4997,4727,4757,4967]][i],"template orders");
    check(#polrootsmod(F(x),l)==0 && #polrootsmod(G(x),l)==0,"three cycles");
    check(pollead(crit(x^2))%l && #polrootsmod(crit(x^2),l)==0,"all members smooth");
    if(i==2,
      LE*=60*64*8772; LA*=4*62*60*8690*8688;
      check(poldisc(H)%l && pollead(H)%l && subst(H,x,0)%l,"good sextic");
      poles=lift(polrootsmod(H,l));
      check(Vec(poles)==[1332,3004,4779] && Vec(select(j->kronecker(j,l)==1,poles))==[3004],"second template"));
    check(gcd(l,LE*LA*prod(j=1,4,orders[j]))==1,"template levels");
    check(gcd(LE,orders[1]*orders[2])==1 && gcd(LA,orders[3]*orders[4])==1,"old returns");
    print("Template ",l," orders ",orders));
  print("Kummer intersection checks passed.");
}
\\ Spot checks of the local graph argument. All valuations are far below precision.
{
testgraph(p,x0,q0,rev,vals,obs)=
  my(fc=F(center), jt=(F(x0)-fc)/(x0-center), pq=634^(-3)*G(634*q0+75313433/10144+offsetV),
     ds, lam, A, B, C, Lc, Xc, Z2, dif, w0, Eroots, val);
  check(issquare(F(x0)*634^3*pq),"local chart");
  if(rev,
    Xc=pq/(fc*(x0-center)+(pq-fc^2)/q0); lam=q0-Xc; ds=lam;
    Lc=(634*ds/fc)^3; dif=vector(3,i,lam-qr[i]),
    Xc=F(x0)/(q0+jt); lam=x0-Xc; ds=lam-center;
    Lc=(634*ds)^3; dif=vector(3,i,lam-ar[i]));
  [A,B,C]=vector(3,i,-prod(j=1,3,if(j==i,1,dif[j]))/ds);
  val=vector(3,i,valuation([A,B,C][i],p));
  check(concat([valuation(Lc,p),valuation(Xc,p)],vecsort(val))==vals,"quartic valuations");
  Z2=Lc*Xc*(Xc-A)*(Xc-B)*(Xc-C);
  check(issquare(Z2),"quartic square");
  w0=-Lc*A*B*C/Xc; Eroots=-Lc*[B*C,A*C,A*B];
  check(valuation(prod(i=1,3,w0-Eroots[i])-(Lc*A*B*C)^2*Z2/Xc^4,p)>=12,"monic identity");
  if(obs,
    check(valuation(w0-Eroots[star],p)%2 || valuation(w0-Eroots[star%3+1],p)%2,"halving obstruction"),
    check(valuation(w0,p)==0 && vecmin(vector(3,i,valuation(Eroots[i],p)))>0,"smooth additive point"));
}
{
  for(hh=1,2,
    p=[61,8689][hh]; ar=polrootspadic(F(x),p,50);
    qr=vector(3,i,F(center)/(ar[i]-center));
    star=select(i->valuation(qr[i],p)==0,[1,2,3])[1];
    check(valuation(F(center),p)==2 && valuation(ar[star]-center,p)==2,"star");
    for(i=1,3,
      xx=ar[i]+p; qq=F(xx)/(634*p^2);
      testgraph(p,xx,qq,0,if(i==star,[3,2,-1,0,0],[0,2,0,1,1]),0);
      testgraph(p,xx,qq,1,if(i==star,[6,-1,-2,-2,0],[3,-1,-1,-1,1]),1);
      if(i!=star,
        qq=qr[i]+p^3; xx=G(634*qq+75313433/10144+offsetV)/p^6;
        testgraph(p,xx,qq,1,[0,4,0,1,3],0);
        testgraph(p,xx,qq,0,[9,-1,-3,-1,-1],1)));
    print("Both graph orientations at ",p," passed."));
}
