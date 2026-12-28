\\ Exact curves and maps over Q. Run gp -qf on this file.
check(ok, msg) = if(!ok, print("FAIL: ",msg); quit(1))
F(t) = t^3 - 139*t - 634
H(t) = t^3 + 5/4*t^2 + (-7139512+1/2)*t - 280704426840+1/4
degree4(v) = max(poldegree(numerator(v)),poldegree(denominator(v))) == 4

{
D = -431;
c = -19321/2536;
h = 634*F(c);
r = -75313433/10144;
check(poldisc(F(x)) == 16^2*D && !issquare(D), "discriminant");
check((x-c)^3*H(h/(x-c)-r) == 634*h^2*F(x), "quartic model");
check(kronecker(D,19)==1, "twist at 19");

X = c + x^2/634;
G2 = F(X);
check(poldegree(G2)==6 && poldisc(G2)!=0, "smooth C2");
check(x^2*G2 == 634*(X-c)*F(X), "C2 second projection");
check(8^2*634^3*G2 ==
      (8*x^3-556*x^2-38642*x-530029)*(8*x^3+556*x^2-38642*x+530029),
      "C2 branch triples");
print("C2: squarefree, two projections and cubic factors verified.");

G4 = -317*(4700788915508*x^6 + 6754544816760*x^5 + 570353507889513*x^4
           - 165246096563523*x^3 + 16212720559599746*x^2
           - 55840044952453823*x + 127011762911795819);
R = -634*(13498*x^4 + 331550*x^3 + 2229837*x^2 + 16587934*x + 29618431)
    /(1304*x^2 + 10177*x + 59769)^2;
S = (894979664579113583123452*x^4 - 3946471955225575183894844*x^3
     + 52493199257028003901634895*x^2 - 236887138497685227682245114*x
     + 557808785053164417502701211)
    /(4*(1013806816*x^2 - 32715149485*x - 8127244741)^2);
L = 221062486*x - 1050388376;
M = 239652*x + 1782808;
check(poldegree(G4)==6 && poldisc(G4)!=0, "smooth C4");
check(degree4(R) && degree4(S), "degrees after cancellation");
check(G4*deriv(R)^2 == L^2*F(R), "degree four to E");
check(G4*deriv(S)^2 == M^2*D*H(S), "degree four to twisted A");
check(G4*deriv(S)^2 != M^2*H(S), "untwisted negative control");
print("C4: squarefree, both reduced degrees 4, both map identities verified.");

\\ Optional reconstruction of the sextic from the twisted intermediate curve.
\\ t is the generator of the cubic field. The variable y is an abscissa.
a = Mod(t,F(t));
q = [ -D*(-139/2*a^2 + 634*a + 19321/4), -16*D*a/(3*a^2-139), 1 ]/(634*D);
Q = q*[1,y,y^2]~;
check(polresultant(F(t),lift(Q),t)==F(c+y^2/(634*D)), "intermediate norm");
B = matrix(3,3,i,j,trace(q[i]*a^(j-1)));
check(matdet(B)!=0, "trace basis");
V = B^(-1)*[x^2,-2*x,1]~;
check([1,y,y^2]*B*V == (y-x)^2, "dual quadratics");
P = [1,a,a^2]*V;
N = polresultant(F(t),lift(P),t);
T = (348679*x-1656764)/(378*x+2812);
check(-D*subst(N,x,T)*(378*x+2812)^6 == 1884359584^2*G4, "C4 norm and sign");
print("Twisted intermediate norm, trace duality and signed sextic verified.");
}
