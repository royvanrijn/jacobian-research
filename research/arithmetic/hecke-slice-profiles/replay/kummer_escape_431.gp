\\ Run with gp -q -f from the repository root.
\\ The second coordinate is q, so Hq(q) = H(634*q + 75313433/10144).
F(t) = t^3-139*t-634;
H(u) = u^3+5*u^2/4-14279023*u/2-1122817707359/4;
Hq(t) = H(634*t + 75313433/10144);
c = -19321/2536; f = F(c);
J(t) = t^2+c*t+c^2-139;
M(t,r) = f*(r+J(t))/((t-c)*r-f);
graph(t,r) = my(d=((t-c)*r-f)/(r+J(t))); [r/d-t-c, f/d];
check(test,label) = if(!test,error(label));
{
  check(F(x)-f==(x-c)*J(x),"divided difference");
  check(matdet([f,f*J(x);x-c,-f])==-f*F(x),"determinant");
  d=l-c;
  q=(f+d*J(x))/(x-l);
  [z,s]=graph(x,q);
  check(s==f/d && M(x,q)==s,"pencil parameter");
  check(z==l+F(l)/(d*(x-l)),"monic abscissa");
  check(graph(z,s)==[x,q] && M(z,s)==q,"inverse");
  check(Hq(s)==634^3*f^2*F(l)/d^3,"quartic");
  check((634^3*d*F(l))^3*F(z)==(634^3*d^3*F(l)/f)^2*F(z)*Hq(s),"cover scale");
  \\ On a fixed graph the two surface equations differ by a square.
  ratio=F(x)*Hq(q)/(F(z)*Hq(s));
  check(issquare(ratio),"lift over Q");
  check(kronecker(-67,7)==-1 && kronecker(-67,13)==-1,"residual tests");
  print("Graph, inverse, square lift and residual tests passed.");
}
