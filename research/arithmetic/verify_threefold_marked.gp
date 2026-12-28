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

testcurve(f, r, ell, counts, P) = {
  my(N, a, b, c);
  check(poldegree(f)==7 && poldisc(f)%r && r!=ell, "bad Frobenius input");
  check(poldegree(gcd(Mod(1,3)*f, Mod(1,3)*deriv(f)))==1, "one node at 3");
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

iferr({examples(); ranges()}, E, print(E); quit(1));
quit(0)
