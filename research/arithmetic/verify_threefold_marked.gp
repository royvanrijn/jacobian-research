\\ Exact checks for ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md.
\\ Run with gp -fq from the repository root.
check(ok, label) = if(!ok, error(label));

\\ Count the points on y^2 = f(x) including infinity, over all three fields.
countpoints(f, r, k) = {
  my(z = ffgen(ffinit(r, k, 't), 'a), n = r^k, m = 1);
  for(i = 0, n-1,
    my(u = subst(f, x, subst(Pol(digits(i,r)), x, z) + 0*z));
    m += if(u == 0, 1, 2*issquare(u))
  );
  m
};

testcurve(f, r, ell, counts, P, node=3) = {
  my(N, a, b, c);
  check(poldegree(f)==7 && poldisc(f)%r && pollead(f)%r && r!=ell, "bad Frobenius input");
  check(poldegree(gcd(Mod(1,node)*f, Mod(1,node)*deriv(f)))==1 && pollead(f)%node, "one node");
  N = vector(3, j, countpoints(f, r, j));
  check(N == counts, "point counts");
  a = r+1-N[1];
  b = (a^2 - (r^2+1-N[2]))/2;
  c = (r^3+1-N[3] - a^3 + 3*a*b)/3;
  check(P == x^6-a*x^5+b*x^4-c*x^3+r*b*x^2-r^2*a*x+r^3, "Newton identities");
  check(a!=0 && polisirreducible(Mod(1,ell)*P), "irreducible with nonzero trace");
  print("r=",r," counts=",N," P=",P," irreducible mod ",ell)
};

examples() = {
  my(f = x*(x-1)*(4*(x^5+x+1)+x*(x-1)), g, h, v=x^3, t0);
  check(poldisc(f)==2^12*3^2*11^2*105701 && isprime(105701), "discriminant");
  forprime(l=3,11, if(poldisc(f)%l==0,
    check(poldegree(gcd(Mod(1,l)*f,Mod(1,l)*deriv(f)))==1, "multiple roots")
  ));
  testcurve(f,13,7,[13,179,2254],x^6-x^5+5*x^4+14*x^3+65*x^2-169*x+2197);
  g = 4*(x^7-3*d^2*x^4+3*d^4*x+d^6)+d^6*x^2;
  check((d^3+d^3*x^2/2)^2-x^2*g/4==(d^2-x^3)^3, "cubic norm");
  check(polisirreducible(Mod(1,7)*subst(g,d,1)), "unique rational branch");
  testcurve(subst(g,d,1),7,23,[11,55,359],x^6+3*x^5+7*x^4+17*x^3+49*x^2+147*x+343);
  h = 4*(x^7-3*x^4+3*x+t)+t^2*x^2;
  check((1+t*x^2/2)^2-x^2*h/4==(1-x^3)^3,"reducible norm");
  my(h1=subst(h,t,1));
  check(poldisc(h1)%11 && vector(3,i,countpoints(h1,11,i))==[16,110,1276],"rank-one counts");
  check(1+4+2-32+22+484+1331==1812 && valuation(1812,3)==1,"rank-one order");
  t0 = x*(5*v^2-6*v-3)/2;
  check(2*h-x*deriv(h)==8*(t-t0), "critical parameter");
  check(x*deriv(deriv(h))-deriv(h)==4*(35*v^2-24*v-3), "second derivative");
  check(2*subst(deriv(h),t,t0)==(v-1)^3*(25*v^2+15*v-24), "critical polynomial");
  check(polresultant(25*x^2+15*x-24,35*x^2-24*x-3)==-2^3*3^4*5^2*7, "resultant");
  print("discriminant, nodes, branch, norm and resultant checks passed")
};

\\ Lower bounds via Machin, gamma > H_(2^16-1) - 16 log(2), positive exp series.
ranges() = {
  my(pi0=314159/100000, g0=5772/10000, a, b, log2up, H);
  a=sum(j=0,5,(-1)^j/((2*j+1)*5^(2*j+1)));
  b=sum(j=0,2,(-1)^j/((2*j+1)*239^(2*j+1)));
  check(16*a-4*b>pi0,"pi");
  log2up=2*sum(j=0,12,1/((2*j+1)*3^(2*j+1)))+2/(27*3^27*(1-1/9));
  H=sum(j=1,2^16-1,10^12\j)/10^12;
  check(H-16*log2up>g0,"gamma");
  check((4*pi0)^3*sum(j=0,40,(3*(1+g0))^j/j!)>474^2,"unconditional");
  check((8*pi0)^3*sum(j=0,40,(3*(pi0/2+g0))^j/j!)>3159^2,"ERH");
  check(nextprime(475)==479 && nextprime(3160)==3163,"prime endpoints");
  print("product bounds 474 and 3159, next primes 479 and 3163")
};

\\ Two quintics encode a factorization of x^2 v^3 - (x-1)^2 u^3.
quinticnorm(A) = polresultant(subst(A,x,y), x-(x-1)*y^3, y);
integralpoly(P) = type(P)=="t_POL" && denominator(P,1)==1 && \
    prod(i=0,poldegree(P),type(polcoef(P,i))=="t_INT" || type(polcoef(P,i))=="t_POL");

pencil(A,m,varying=1) = {
  my(C=(x-1)*A, M=matrix(4,6,i,j,polcoef(x^(j-1)*C,3*i-2)), b0=polcoef(A,0));
  my(B,H,u,v,N1,N2,G1,G2,F,w);
  check(pollead(A)==1 && matdet(M[,2..5])!=0,"quintic system");
  w=matsolve(M[,2..5],M[,6]-b0*M[,1]);
  B=b0-x^5+sum(i=1,4,x^i*w[i]);
  H=C*B;
  check(vector(4,i,polcoef(H,3*i-2))==[0,0,0,0],"missing powers");
  u=-sum(j=0,3,polcoef(H,3*j)*x^j*(x-1)^(3-j));
  v=sum(j=0,3,polcoef(H,3*j+2)*x^j*(x-1)^(3-j));
  N1=quinticnorm(A); N2=quinticnorm(B);
  check(N1*N2==x^2*v^3-(x-1)^2*u^3,"quintic norms");
  G1=m^3*(N1+N2)/(x-1); G2=m^3*(N1-N2)/x;
  F=(G1^2+4*m^3*(m*u)^3)/x^2;
  check(F*(x-1)^2==G2^2+4*m^3*(m*v)^3,"second cubic norm");
  my(L=[F,m*u,m*v,G1,G2]);
  check(vector(5,i,poldegree(L[i]))==[7,3,3,4,4] && prod(i=1,5,integralpoly(L[i])),"integrality");
  if(varying, check(polcoef(u,0)/pollead(u) != subst(polcoef(u,0)/pollead(u),t,8),"varying support"));
  L
};

\\ Divisors of Y minus the interpolant and Y minus its negative remainder.
supports(L) = {
  my([F,U,V,G,H]=L, a,b,ans=[U,V]);
  check(poldegree(gcd(U,V))==0 && poldegree(gcd(U*V,F))==0 && polcoef(U,0)*subst(V,x,1)!=0,"disjoint sheets");
  a=Mod(-G/x,U); b=Mod(-H/(x-1),V);
  forstep(j=-1,1,2,
    my(T=lift(chinese(a,j*b)),R=(T^2-F)/(U*V),S,Z);
    check(poldegree(T)==5 && type(R)=="t_POL" && poldegree(R)==4,"first interpolation");
    S=lift(Mod(-T,R)); Z=(S^2-F)/R;
    check(type(Z)=="t_POL" && poldegree(Z)==3 && poldegree(gcd(Z,F))==0,"second interpolation");
    ans=concat(ans,[Z/content(Z)])
  );
  ans
};

seedfields(L, moving) = {
  my(W=supports(L), d=vector(4,j,poldisc(W[j])), witnesses);
  if(moving,
    check(W==[-3*(-52*x^3+130*x^2-78*x-9),-3*(-52*x^3+52*x^2+65*x-66),
      832*x^3+1248*x^2-3003*x+1234,1300*x^3-57629*x^2+35100*x+26820],"seed cubics");
    check(vector(4,j,centerlift(Mod(-13*polcoef(W[j],0)/pollead(W[j]),13)))==[1,3,-1,-3],"local units");
    witnesses=[167,73,11,317],
    check(gcd(d[1],d[2])==4,"seed gcd");
    check(prod(j=1,4,poldegree(W[j]*Mod(1,59))==3 && polisirreducible(W[j]*Mod(1,59))),"four irreducible");
    witnesses=[13,181,193,3938063]
  );
  for(j=1,4,
    check(isprime(witnesses[j]) && polisirreducible(W[j]),"field degree");
    for(i=1,4,check(valuation(d[i],witnesses[j])==(i==j),"independent squareclasses"))
  );
  print("four supports ",W," with discriminant witnesses ",witnesses)
};

\\ A degree drop to six means a double point at infinity. At S=0
\\ the outer cubic records the three roots going to infinity.
outer(F,S) = sum(i=4,7,polcoef(F,i)/S^(i-4)*x^(i-4));
checksplit(F,S) = {
  my(G=outer(F,S),B=sum(i=0,4,polcoef(F,i)*x^i));
  check(integralpoly(G) && gcd(S,pollead(B)*pollead(G)*poldisc(B)*poldisc(G))==1,"four plus three roots")
};
degenerations(F,D,S,m,T) = {
  my(P=F/D,P1=deriv(P),r=gcd(polresultant(P,P1),polresultant(P,deriv(P1))));
  check(integralpoly(P) && poldegree(S)==2 && poldisc(S)!=0,"pencil data");
  my(c=r/(D^12*S^9*m^3*T^3));
  check(c==polcoef(c,0,t) && c!=0,"elimination gcd");
  check(gcd(D*S,m*T)==1 && gcd(D,S)==1 && gcd(m,T)==1,"separate loci");
  for(i=1,2, my(w=if(i==1,m,T));
    if(w!=1,
      check(polisirreducible(w),"degree drop prime");
      my(z=Mod(1,w)*P);
      check(poldegree(z)==6 && poldegree(gcd(z,gcd(deriv(z),deriv(deriv(z)))))==0,"degree six, no triple")
    )
  );
  checksplit(F,S);
  if(D!=1,
    check(polisirreducible(D) && vector(8,i,valuation(polcoef(F,i-1),D))==[1,1,2,2,2,3,3,3],"cubic scaling");
    my(z=Mod(1,D)*sum(j=0,2,polcoef(F,3*j+1)/D^(j+1)*x^(3*j+1)));
    check(poldegree(z)==7 && poldisc(z)!=0,"smooth cubic limit")
  );
  print("degenerations checked, resultant gcd degree ",poldegree(r,t))
};

seedreduction(F,q,moving) = {
  my(h=x^3+x^2+x,M=factor(abs(poldisc(F)*pollead(F))),p,z);
  check(denominator((F-h^2)/4,1)==1 && poldegree(gcd(h*Mod(1,2),deriv(h)*Mod(1,2)))==0,"dyadic model");
  for(i=1,matsize(M)[1],
    p=M[i,1]; check(isprime(p),"seed prime");
    if(p==2 || p==q,next);
    z=F*Mod(1,p);
    check(poldegree(z)>=6 && poldegree(gcd(z,gcd(deriv(z),deriv(deriv(z)))))==0,"odd nodal model")
  );
  if(moving,
    check(vecmin(vector(8,i,3*valuation(polcoef(F,i-1),13)-(i-1)))==2,"13-integral scaling");
    check(centerlift(Mod(1,13)*sum(j=0,2,polcoef(F,3*j+1)*x^(3*j+1)/13^(j+1)))==4*x^7+6*x,"good model at 13"),
    checksplit(F,q)
  );
  check(poldegree(F*Mod(1,if(moving,31,29)))==7 && polisirreducible(Mod(1,if(moving,31,29))*F),"one rational mark");
  print("seed primes ",M[,1]~)
};

\\ Exhaust all smooth quotient equations with split three-torsion.
localprofile(p,expected) = {
  my(n=0);
  for(a=0,p-1,for(b=1,p-1,
    if((a^2-4*b)%p==0,next);
    my(r=polrootsmod(3*x^4+4*a*x^3+6*b*x^2-b^2,p));
    if(#r!=4 || !prod(i=1,4,issquare(r[i]^3+a*r[i]^2+b*r[i])),next);
    my(C=vector(4,j,r[j]^((p-1)/3)),D=Set(C));
    check(vecsort(vector(#D,j,sum(i=1,4,C[i]==D[j])))==expected,"local partition");
    n++
  ));
  check(n>0,"empty quotient list");
  print("q=",p," smooth pairs=",n," multiplicities=",expected)
};

\\ Simple factors of the septic discriminant. Check that the interpolation
\\ for both sums specializes regularly even at the chosen bad prime.
movingfactor(L,d,r,t0,q) = {
  my(F=L[1],D=poldisc(F),R=gcd(D,deriv(D)),P=D/R,Q=P/gcd(P,R)/d);
  check(type(Q)=="t_POL" && poldegree(Q)==r && polisirreducible(Q),"simple factor");
  Q=Q/content(Q);
  check(gcd(Q,pollead(F)*R*d)==1 && isprime(q) && valuation(subst(Q,t,t0),q)==1,"simple seed");
  my([f,U,V,G,H]=subst(L,t,t0),z=f*Mod(1,q));
  check(pollead(f)%q && valuation(poldisc(f),q)==1 && poldegree(gcd(z,deriv(z)))==1,"simple node");
  check(polresultant(U,V)%q && polcoef(U,0)%q && subst(V,x,1)%q,"regular interpolation");
  forstep(j=-1,1,2,
    my(T=lift(chinese(Mod(-G/x,U),Mod(-j*H/(x-1),V))),A=(T^2-f)/(U*V));
    my(S=lift(Mod(-T,A)),Z=(S^2-f)/A);
    for(i=1,5,
      my(g=[U,V,T,A,Z][i]);
      check(valuation(content(g),q)>=0 && valuation(pollead(g),q)==0,"unit leading term");
      if(i<=2 || i==5,check(poldegree(g)==3 && valuation(poldisc(g),q)==0,"unramified cubic"))
    )
  );
  print("simple factor degree ",r,", four unit discriminants at ",q)
};

\\ A general direction through the common quintic B(3).  The two
\\ resultants and the outer chart give open conditions on the direction.
directions(A) = {
  my(C=A+t*(x^4+3*x^3-6*x^2+2*x-5),m=-23*t^2+2*t-3,S=61*t^2-17*t+13);
  my(T=-(t-1)*(17*t+12),Z=pencil(C,m),F=Z[1],D=deriv(F),E=deriv(D));
  check(matdet(matrix(4,4,i,j,polcoef(x^j*(x-1)*C,3*i-2)))==polcoef(C,0)*m,"determinant");
  check(polresultant(C,x^2+x+1)==S && pollead(Z[2])==S*T && pollead(F)==4*(m*S*T)^3,"leading factors");
  check(poldisc(m*S*T)!=0 && poldegree(F,t)==18 && poldisc(polcoef(F,18,t))!=0,"direction at infinity");
  my(P=polresultant(F,D),Q=polresultant(F,E));
  check(poldegree(P)==234 && poldegree(Q)==216 && poldegree(gcd(P,Q))==30,"forced resultant gcd");
  checksplit(F,S);
  for(i=1,3,
    my(w=[m,t-1,17*t+12][i],z=Mod(1,w)*F);
    check(polisirreducible(w) && poldegree(z)==6 && poldegree(gcd(z,gcd(deriv(z),deriv(deriv(z)))))==0,"finite triple at degree drop")
  );
  print("direction through B(3): resultant degrees 234,216 and gcd degree 30")
};

avoidance(F) = {
  my(B=subst(F,t,3)/729,h=x^3+x^2+x,C=(B-h^2)/4,bad=[17,233,1831,159023,999907]);
  check(C*Mod(1,2)==x^4*Mod(1,2),"two dyadic nodes");
  forstep(q=3,5,2,my(z=B*Mod(1,q));check(poldegree(z)==7 && poldegree(gcd(z,deriv(z)))==2,"two odd nodes"));
  check(factor(abs(poldisc(B)*pollead(B)))[,1]~==concat([2,3,5,13],bad),"seed bad primes");
  for(i=1,#bad,my(q=bad[i],z=subst(F,t,Mod(1,q)));check(poldegree(z)==7 && poldisc(z)!=0,"avoid fixed node"));
  my(A=[x^5-2*x^4-2*x^3+x^2-2,x^5-2*x^4-3*x^3-x-2,x^5+x^3-6*x^2-6*x-2]);
  for(i=1,3,
    my(q=[2,3,5][i],m=[6,2,-4][i],a=A[i],f=pencil(a,m,0)[1]);
    check(matdet(matrix(4,4,j,k,polcoef(x^k*(x-1)*a,3*j-2)))==polcoef(a,0)*m,"local determinant");
    if(q==2,
      my(g=(subst(f,x,x/2)/16-h^2)/4,z=x^2+x);
      check(denominator(g,1)==1 && Mod(1,2)*(g-z*(z+h))==0 && poldisc(f)!=0,"split dyadic chart"),
      check(pollead(f)%q && poldisc(f)%q,"good small prime")
    )
  );
  print("seed nodes at 2,3,5 replaced by ranks 3,0,0 and good substitutes for ",bad)
};


fourlines() = {
  my(A=x^5+x^3-6*x^2-6*x-3, B=x^5+(t^2-3*t)*x^4+(t^2-t-5)*x^3+(4*t-2*t^2)*x^2+(3-t^2)*x-t);
  my(m=t^4-6*t^3+12*t^2-16*t+18,L=pencil(A+t,t+3),N=pencil(B,m),P);
  check(poldisc(3*x^4+4*a*x^3+6*b*x^2-b^2)==-3*(48*b^2*(a^2-4*b))^2,"division quartic");
  localprofile(13,[2,2]); localprofile(19,[1,1,2]);
  check(gcd(poldisc(L[2]),poldisc(L[3]))==1,"coprime discriminant polynomials");
  degenerations(L[1],1,t^2+7*t+13,t+3,1);
  degenerations(N[1],t^2+t+1,7*t^2-38*t+52,m,t^4-8*t^3+16*t^2-3*t-12);
  movingfactor(L,t+5,19,2,32237);
  movingfactor(N,t^2-8*t+10,56,3,999907);
  directions(subst(B,t,3)); avoidance(N[1]);
  L=subst(L,t,2); N=subst(N,t,3);
  seedfields(L,0);seedfields(N,1);
  seedreduction(L[1],31,0);seedreduction(N[1]/729,13,1);
  P=x^6-x^5+14*x^3-121*x+1331;
  testcurve(L[1],11,19,[11,121,1373],P,7);
  check(valuation(subst(P,x,1),3)==2,"three-rank bound A");
  P=x^6+2*x^5+25*x^4+52*x^3+475*x^2+722*x+6859;
  testcurve(N[1]/729,19,13,[22,408,6874],P,17);
  check(valuation(subst(P,x,1),3)==2,"three-rank bound B")
};

iferr({examples(); ranges(); fourlines()}, E, print(E); quit(1));
quit(0)
