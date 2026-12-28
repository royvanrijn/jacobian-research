\\ From the repository root, run gp -qf -s 128M on this file.
read("research/arithmetic/hecke-slice-profiles/replay/check_kummer_gluing_431.gp");
degmap(v)=max(poldegree(numerator(v)),poldegree(denominator(v)));
{
  fc=F(c); gc=3*c; hc=3*c^2-139;
  Q4=(S+r)/634; B4=(R-c)*Q4-fc;
  Xdif=numerator(R)*subst(denominator(R),x,y)-denominator(R)*subst(numerator(R),x,y);
  Ydif=numerator(S)*subst(denominator(S),x,y)-denominator(S)*subst(numerator(S),x,y);
  check(poldegree(gcd(Xdif,Ydif),x)==1,"birational pair");
  U4=G4*deriv(R)*deriv(S)/(L*M);
  check(D==-431 && U4^2==D*F(R)*H(S),"signed lift");
  check(degmap(U4/F(R))==9 && degmap(U4/B4)==6,"two pencil degrees");
  check(degmap(c+B4/(Q4+(R-c)^2+gc*(R-c)+hc))==6
        && degmap(fc*B4/(fc*(R-c)+Q4^2+hc*Q4+gc*fc))==6,"graph degrees");
  check(poldegree(gcd(numerator(F(R)),numerator(H(S))))==6
        && numerator(F(R))%G4==0 && numerator(H(S))%G4==0
        && numerator(B4)%G4==0,"exactly the six matched branches");
  check(poldegree(gcd(denominator(R)*denominator(S),G4))==0
        && poldegree(gcd(deriv(numerator(F(R))),G4))==0
        && poldegree(gcd(deriv(numerator(H(S))),G4))==0,"simple");
  check(poldegree(gcd(denominator(R),denominator(S)*numerator(H(S))))==0
        && poldegree(gcd(denominator(S),numerator(F(R))))==0
        && poldegree(numerator(F(R)))==12 && poldegree(numerator(H(S)))==12,
        "no other simultaneous branch, including infinity");
  print("Matched branches and degrees 9 and 6 passed.");
}
\\ Generic coordinates x=X, y=W in the plane cubic, q second abscissa.
{
  q='q; h='h; b='b;
  J=x^2+g*x+h; A=x*J+f; P=q^3+h*q^2+g*f*q+f^2; B=x*q-f;
  check(substvec(P,[g,h,f],[gc,hc,fc])==H(634*q-r)/634^3,"second cubic");
  C=(x+g)*J-f+k+y*(h*J-k*x+f*(3*x+g))+y^2*f*(g*x+2*h)+y^3*f^2;
  v=q+J; n=q*v-(x+g)*B; m=n*v-B^2;
  check(x*v-B==A && J*B+f*v==q*A,"inverse");
  check(sum(i=0,3,polcoef(C,i,y)*v^i*B^(3-i))==A*(A*P-k*B^2),"plane model");
  check(n^3+g*n^2*B+h*n*B^2+f*B^3==P*m
        && f*v^3+h*v^2*B+g*v*B^2+B^3==A*m,"graph preserves pencil square");
  check(sum(i=0,3,polcoef(C,i,y)*x^(3-i))==A^2,"matched points on the cubic");
  print("Plane model, graph and matched points passed.");
}
\\ Projection from (b,1/b), where b^3+g*b^2+h*b+f=0.
{
  fb=-b*(b^2+g*b+h);
  T=subst(subst(subst(C,f,fb),y,1/b+t*(x-b)),x,x+b)/x;
  check(poldegree(T,x)==2 && poldegree(denominator(T),x)==0,"quadratic");
  W4=poldisc(T,x);
  check(poldegree(W4,t)==4,"quartic");
  [a0,a1,a2,a3,a4]=vector(5,i,polcoef(W4,5-i,t));
  I4=12*a0*a4-3*a1*a3+a2^2;
  J4=72*a0*a2*a4+9*a1*a2*a3-27*a0*a3^2-27*a1^2*a4-2*a2^3;
  U=k^2+(18*f-2*g*h)*k+poldisc(A,x);
  I0=U^2-48*f*k^3; Delta=f^2*k^6*(U^2-64*f*k^3);
  check(I4==subst(I0,f,fb) && 4*I4^3-J4^2==6912*subst(Delta,f,fb),"quartic invariants");
  a='a; poly=(x-e)*(x^2-a);
  check(deriv(poly,x)^2+4*(e-2*x)*poly==x^4+2*a*x^2-8*e*a*x+4*e^2*a+a^2,
        "duplication");
  print("Quartic invariants and duplication passed.");
}
\\ Use the quadratic algebra, including in the split case.
{
testrow(p,s,b,i,out,q0,z0)=
  my(g0=Mod(gc,p),h0=Mod(hc,p),k0=Mod(s^2/634^3,p),J0=x^2+g0*x+h0,
     H0=h0*J0-k0*x,eps=kronecker(lift(poldisc(H0)),p),N=p-eps,
     root=Mod(x,H0),other=-polcoef(H0,1)/h0-root,
     v=(b-root)^(1+12*i)*other^(4*i),w=lift(v),q1,z1,
     l=if(p==61,8689,61),M0=16*(l^2-1));
  check(kronecker(-431,p)==1 && valuation(fc,p)==2 && h0!=0,"old prime");
  check(subst(J0,x,b)==0 && b%p && eps==if(p==61,-1,1),"node and root");
  check(poldegree(w)==1 && -polcoef(w,0)/polcoef(w,1)==Mod(out,p),"normalized output");
  check(subst(H0,x,out)!=0 && out%p && subst(J0,x,out)!=0,"regular image");
  q1=k0*out/subst(J0,x,out)-h0; z1=k0/subst(J0,x,out);
  check(q1==q0 && z1==z0 && q1!=0 && q1+subst(J0,x,out)!=0,"graph output");
  check(kronecker(lift(z1*subst(J0,x,z1)),p)==1,"square twist");
  check(gcd(1+12*i,N*p)==1 && gcd(N*M0,p*l)==1
        && gcd(N,M0)==if(p==61,2,48) && (4*i/gcd(N,4))%gcd(N/gcd(N,4),M0)==0,"returns");
  print([p,s,b,i,out,q0,z0]," passed.");
}
testrow(61,1,7,7,27,1,6);
testrow(61,1,23,1,29,11,48);
testrow(8689,3,3124,48,5741,2951,7145);
testrow(8689,3,3467,48,8389,6950,7956);
print("All trace checks passed.");
