\\ PARI/GP 2.15.4. Require the final message and no errors.
check(ok,msg)=if(!ok,print("FAIL ",msg);quit(1))
F(t)=t^3-139*t-634
H(t)=t^3+5/4*t^2-14279023/2*t-1122817707359/4
f(t)=8*t^3-556*t^2-38642*t-530029
g(t)=-f(-t)
R(s,t)=2224*s^2*t^2+2120116*(s^2+t^2)+12862592*s*t-10240690309
c=-19321/2536; b=634*F(c);
X(t)=c+t^2/634
U(t)=b/(X(t)-c)+75313433/10144
d=73674031; h=1863811613543; B=(h^2+d^3)/4;
quart(t)=d^2+8*h*t^2-16*d*t^4
rhs(t)=t*(t^2-h*t+B)
{
parameters(P)=
  my(s=d*P[1]/(2*P[2]),w=(16*P[1]-8*h)*s^2/(2*d)-d);
  [s,(4*w-12862592*s)/(2*(2224*s^2+2120116))]
}
{
check(f(x)*g(x)==64*634^3*F(X(x)), "branch factorization");
check(f(x)*g(y)-g(x)*f(y)==4*(x-y)*R(x,y), "residual curve");
check(poldisc(R(x,y),y)==16*quart(x) && poldisc(quart(x))!=0,"quartic");
check(poldegree(poldisc(f(x)-y*g(x),x),y)==4 && poldisc(poldisc(f(x)-y*g(x),x),y)!=0,"critical values");
w=Mod(y,y^2-quart(x));
u=(2*d*(w+d)/x^2+8*h)/16; v=d*u/(2*x);
check(v^2==rhs(u) && (16*u-8*h)*x^2/(2*d)-d==w,"Weierstrass map");
check(B==2^10*5*317^6*186397 && d==61*139*8689,"factorizations");
pr=[2,5,61,139,317,8689,186397];
check(prod(i=1,#pr,isprime(pr[i])),"prime list");
M=ellinit([0,-h,0,B,0]); N=ellminimalmodel(M);
check(N[1..5]==[1,0,0,-11844354815242671721341,1907178278875117968179858704138225],"integral model");
check(N.disc==-2^12*5^2*d^3*317^12*186397^2 && gcd(N.c4,N.disc)==1,"semistable");
check(vector(#pr,i,ellap(N,pr[i]))==[1,-1,1,1,1,1,1] && ellrootno(N)==-1,"sign");
print("Quartic, elliptic model and multiplicative signs passed.");
}
classes(L)=vector(2^#L,i,prod(j=1,#L,if(bittest(i-1,j-1),L[j],1)))
{
dyadic(u)=
  my(squares=Set(vector(128,i,i^2%128)));
  for(i=0,127,
    if(setsearch(squares,(u*i^4+2*h*i^2-d^3/u)%128) ||
       setsearch(squares,(u+2*h*i^2-d^3/u*i^4)%128),return(1)));
  0
}
{
C=select(u->prod(i=3,6,if(i==5,1,kronecker(u,pr[i])==1)),classes([-1,2,5,317,186397]));
check(Set(C)==[1,5,186397,931985],"first restriction");
check(kronecker(-h,317)==1,"second discriminant");
C2=select(u->kronecker(u,317)==1 && dyadic(u),classes([-1,61,139,8689]));
check(Set(C2)==[-d,1],"second restriction");
print("Isogeny Selmer upper lists ",Set(C)," and ",Set(C2));
}
p=12373; pp=p^2;
\\ Arithmetic on y^2=x^3+a*x^2+b1*x+b0 modulo p^2.
\\ Only use affine additions whose denominators are units.
{
addpt(a,b1,P,Q)=
  my(m=if(P==Q,(3*P[1]^2+2*a*P[1]+b1)/(2*P[2]),(P[2]-Q[2])/(P[1]-Q[1])));
  my(z=m^2-a-P[1]-Q[1]);
  [z,m*(P[1]-z)-P[2]]
}
{
multpt(a,b1,P,k)=
  if(k==1,return(P));
  my(Q=multpt(a,b1,P,k\2));
  Q=addpt(a,b1,Q,Q);
  if(k%2,addpt(a,b1,Q,P),Q)
}
liftpt(u)=my(Y=Mod(5858,pp)); [u,Y+(rhs(u)-Y^2)/(2*Y)]
{
digit(a,b1,P,m)=
  my(Q=multpt(a,b1,P,m-1),dx=lift(Q[1]-P[1]));
  check(dx%p==0 && lift(Q[2]+P[2])%p==0 && lift(P[2])%p!=0,"negative point");
  dx/p
}
{
J=ellinit(M,p); P0=Mod([5306,5858],p);
check(isprime(p) && poldisc(Mod(1,p)*quart(x))!=0 && ellgroup(J)==[3072,4],"base group");
check(ellisoncurve(J,P0) && ellorder(J,P0)==3072,"long generator");
check(kronecker(5,p)==-1 && kronecker(186397,p)==-1,"class five");
T=[1498467850640,794231416406868560];
check(ellisoncurve(M,T) && ellmul(M,T,6)==[0] && ellmul(M,T,2)!=[0],"rational three-part");
count4=2;
for(i=1,p-1,
  u=Mod(i,p);
  if(issquare(rhs(u),&v) && ellmul(J,[u,v],4)==[0],
    check(kronecker(i,p)==1,"four-torsion class");count4+=if(v,2,1)));
check(count4==16,"four-torsion size");
P=liftpt(Mod(5306,pp)); k=lift(Mod(digit(-h,B,P,3072),p)/3072);
P=liftpt(Mod(5306+p*k,pp));
check(P[2]^2==rhs(P[1]) && digit(-h,B,P,3072)==0,"torsion lift");
print("12373 base, four-torsion and torsion lift ",lift(P));
}
{
testpair(coef,P,Q,n)=
  my(J0=ellinit(lift([0,coef[1],0,coef[2],coef[3]]),p),A0=Mod(lift(P),p),B0=Mod(lift(Q),p));
  check(ellgroup(J0)==[n,2],"invariant factors");
  for(i=1,2,my(V=if(i==1,P,Q));
    check(V[2]^2==V[1]^3+coef[1]*V[1]^2+coef[2]*V[1]+coef[3],"lifted elliptic equation"));
  my(r=ellorder(J0,A0),s=ellorder(J0,B0));
  my(rows=polrootsmod(x^3+Mod(lift(coef[1]),p)*x^2+Mod(lift(coef[2]),p)*x+Mod(lift(coef[3]),p),p));
  my(L=matrix(2,2,i,j,kronecker(lift(if(i==1,A0,B0)[1]-rows[j]),p)==-1));
  check(#rows==3 && A0[2]*B0[2]!=0 && matdet(L)%2!=0,"two classes");
  check(r==n && n%s==0,"orders");
  my(z=digit(coef[1],coef[2],P,r));
  check(z!=0,"first formal digit");
  print("  ",[n,2]," orders ",[r,s]," labels ",L," digit ",z);
}
{
for(i=1,2,
  V=multpt(-h,B,P,if(i==1,4,52));
  check(V[2]^2==rhs(V[1]),"base lift");
  pair=parameters(V); s=pair[1];t=pair[2]; D=F(X(s)); v=g(t)/g(s);
  check(R(s,t)==0 && D*v^2==F(X(t)),"common twist");
  check(kronecker(lift(D),p)==(-1)^i && Mod(lift([s,t,D]),p)==Mod(if(i==1,[6176,102,8872],[10708,10549,9230]),p),"unit row");
  print("Lift ",lift([s,t,D]));
  testpair([0,-139*D^2,-634*D^3],[D*X(s),D^2],[D*X(t),D^2*v],if(i==1,6142,6232));
  testpair([5/4*D,-14279023/2*D^2,-1122817707359/4*D^3],
    [D*U(s),D^2*b*s/(X(s)-c)^2],[D*U(t),D^2*b*t*v/(X(t)-c)^2],if(i==1,6250,6124)));
}
\\ The ratio-one pencil. [] denotes the point [1:1:0].
{
chord(P,Q)=
  my(m=if(#P,(P[2]-Q[2])/(P[1]-Q[1]),1),v=Q[2]-m*Q[1],pol=H(m*x+v)-F(x));
  check(poldegree(pol)==if(#P,3,2),"residual degree");
  my(u=-polcoef(pol,poldegree(pol)-1)/pollead(pol)-Q[1]-if(#P,P[1],0));
  check(H(m*u+v)==F(u),"chord");
  [u,m*u+v]
}
{
check(Mod(polresultant(poldisc(F(x)-y,x),poldisc(H(x)-y,x),y),p)!=0,"smooth pencil");
roots=polrootsmod(F(x),p);
matches=vector(3,i,[roots[i],b/(roots[i]-c)+75313433/10144]);
check(#roots==3 && prod(i=1,3,H(matches[i][2])==0),"matches");
other=vector(3,i,chord(matches[i%3+1],matches[(i+1)%3+1]));
Z=matrix(3,3,i,j,if(i==j,other[i],chord(other[6-i-j],
  chord([matches[i][1],matches[j][2]],matches[6-i-j]))));
I0=chord(other[1],chord([],matches[1]));
check(F(I0[1])*prod(i=1,3,prod(j=1,3,F(Z[i,j][1])))!=0,"ordinary exits");
print("Exits ",lift(matrix(3,3,i,j,Z[i,j][1]))," and ",lift(I0));
print("All simultaneous twist checks passed.");
}
