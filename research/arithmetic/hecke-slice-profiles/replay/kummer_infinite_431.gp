\\ Exact identities for the two tangents, the translation and the prime sieve.
\\ Run with gp -q -f -s 256M, using this file on standard input.
check(ok, label) = if(!ok, error(label));
a = -139; b = -634; offsetV = 5/12;
c = -14279023/2 - 3*offsetV^2;
e = -1122817707359/4 + 14279023/2*offsetV + 2*offsetV^3;
F(x) = x^3+a*x+b;
G(v) = v^3+c*v+e;
t = s^(-3); r = s^2;
third(m,h,x,y) = -3*m^2*h/(m^3-t^2)-x-y;
throughI(h,x) = -(3*h^2/r+c/r-a*t^2)/(3*h/r^2)-x;
descend(q) = subst(lift(numerator(q)),z,0)/subst(lift(denominator(q)),z,0);
alpha = Mod(z,F(z)); center = -19321/2536;
beta = 634*F(center)/(alpha-center)+75313433/10144+offsetV;
{
curve(X,V,deg,matched,npoles) =
  my(U=numerator(F(X)), W=numerator(G(V)), den=denominator(X), poles);
  check(G(V)==t^2*F(X), "pencil");
  check(poldegree(numerator(X))==deg && poldegree(numerator(V))==deg, "degrees");
  check(poldegree(den)<deg && poldegree(denominator(V))<=deg, "at infinity");
  check(poldegree(U)==3*deg && poldegree(gcd(U,W))==3*deg && poldegree(W)==3*deg, "zeros");
  check(subst(U,s,0)!=0 && poldegree(gcd(U,deriv(U)))==0, "simple");
  check(poldegree(gcd(numerator(X-alpha),numerator(V-beta)))==matched, "matched");
  poles=den/s^valuation(den,s);
  check(valuation(den,s)%2==0 && (deg-poldegree(den))%2==0, "end poles");
  check(poldegree(poles)==npoles && poldegree(gcd(poles,deriv(poles)))==0, "poles");
  print([deg,matched,(deg-matched)/2,(3*deg+npoles-2)/2]);
}
Em = ellinit([1,-1,1,-9,-8]); Am = ellinit([1,1,1,-7139512,-280704426840]);
traces(p) = [ellap(Em,p),ellap(Am,p)];
{
  check(G(z+offsetV)==z^3+5*z^2/4-14279023*z/2-1122817707359/4, "depression");
  check(polisirreducible(F(z)) && G(beta)==0, "matching");
  x1=(e*r^3-b)/(a-c*r^2); v1=x1/r;
  curve(x1,v1,6,2,4);
  m=t^2*(3*x1^2+a)/(3*v1^2+c); h=v1-m*x1;
  x2=third(m,h,x1,x1); v2=m*x2+h;
  curve(x2,v2,30,10,28);

  \\ The line joining the other two root pairs.
  m=634*(alpha-center); h=(m*alpha-beta)/2;
  check((z^2+alpha*z+alpha^2+a)*(z-alpha)==F(z),"cofactor");
  check((m*z+h-75313433/10144-offsetV)*(z-center)-634*F(center)==m*(z^2+alpha*z+alpha^2+a),"line");
  u=third(m,h,0,-alpha); v=m*u+h;
  h=beta-alpha/r; X=throughI(h,alpha); V=X/r+h;
  check(G(V)==t^2*F(X) && G(v)==t^2*F(u), "residuals");
  m=(V-v)/(X-u); h=v-m*u;
  R=third(m,h,X,u); S=m*R+h;
  check(R==descend(R) && S==descend(S), "descent");
  curve(descend(R),descend(S),18,2,12);

  check(Em.disc==-431 && Am.disc==-431*530029^4, "discriminants");
  check(traces(2)==[-1,-1] && traces(7)==[2,-2], "small traces");
  check(traces(1583)==[13,53] && isprime(1583), "template");
  bad=[1531,1571,1583,1597,1637];
  check([1584-53,1584-13,1583,1584+13,1584+53]==bad,"orders");
  for(i=1,#bad,
    L=bad[i]; q=[2,2,5,5,2][i];
    check(isprime(L) && gcd(L,431*530029)==1, "good prime");
    check(traces(q)==if(q==2,[-1,-1],[-3,-3]), "witness");
    check(kronecker(traces(q)[1]^2-4*q,L)==-1, "irreducibility"));
  print("Template ",traces(1583),", exceptional primes ",bad,". All checks passed.");
}
{
generator(P,X,n) =
  check(ellisoncurve(P,X) && ellcard(P)==n && ellmul(P,X,n)==[0],"group");
  forprime(q=2,n,if(n%q==0,check(ellmul(P,X,n/q)!=[0],"generator")));
}
{
  p=9491; orders=[9527,9511,9457,9473];
  check(isprime(p) && gcd(8608*173760*61*8689*19*13*27*17*23*p,prod(i=1,4,orders[i]))==1,"CRT");
  for(i=1,2,
    ss=Mod([1,4][i],p); tt=ss^(-3);
    xx=subst(descend(R),s,ss); vv=subst(descend(S),s,ss); w=F(xx);
    dx=subst(deriv(descend(R)),s,ss); dv=subst(deriv(descend(S)),s,ss);
    check(dx*dv!=0 && G(vv)==tt^2*w && kronecker(lift(w),p)==(-1)^(i-1),"unit row");
    check(polresultant(polresultant(G(z)-tt^2*F(y),3*z^2+c,z),3*y^2+a,y)!=0,"smooth");
    generator(ellinit([a*w^2,b*w^3]),[w*xx,w^2],orders[2*i-1]);
    generator(ellinit([c*w^2,e*w^3]),[w*vv,tt*w^2],orders[2*i]);
    row=lift([ss,xx,vv,w,dx,dv]);
    check(row==[[1,7714,8118,3172,7357,4259],[4,3530,1637,119,4650,1715]][i],"values");
    print(row));
  print("Both directions at 9491 passed.");
}
