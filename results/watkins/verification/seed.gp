\\ Appendix A.1. Certify the integer and finite field calculations.
\\ Run with gp -q -f verification/seed.gp.  The last column uses the cubic.
column = [1,-1,5,-5,2,-2,10,-10,0];
five = [5,5,19,19,31,11,19,11,5];
three = [7,13,41,7,7,37,13,13,17];

degrees(f,p) = {
  my(g = Mod(1,p)*f, a = Mod(x,g));
  if(!isprime(p) || poldegree(gcd(g,deriv(g))) != 0, error("bad reduction ",p));
  apply(j -> poldegree(gcd(g,lift(a^(p^j)-a))), [1,2,3,5])
}

verify(i) = {
  my(d=column[i], P,Q,f,D);
  if(d,
    P=x*(x^2-d)*(x^2-4*d);
    Q=21025*x^4-52925*d*x^2+21316*d^2,
    P=(x^3-2)*(x^2+3);
    Q=6912*x^4+20016*x^3+67705*x^2+93312*x+111747
  );
  f=P+2^16*Q;
  D=polresultant(f,deriv(f));
  if(D<=0 || sqrtint(D)^2!=D, error("discriminant ",i));
  if(degrees(f,five[i])!=[0,0,0,5], error("five-cycle ",i));
  if(degrees(f,three[i])!=[2,2,5,2], error("three-cycle ",i));
  print(if(d,d,"S3"),"  ",sqrtint(D),"  ",five[i],"  ",three[i])
}
for(i=1,#column,verify(i))
