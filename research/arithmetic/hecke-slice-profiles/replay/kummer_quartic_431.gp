\\ PARI/GP 2.15.4. Run gp -qf -s 256M, require no errors and final pass.
check(ok,msg)=if(!ok,print("FAIL ",msg);quit(1))
f(x)=8*x^3-556*x^2-38642*x-530029
g(x)=-f(-x)
R=(g(x)*g(y)-f(x)*f(y))/(x+y);
quartic(Q)=poldegree(Q,x)==4 && poldisc(Q,x)!=0
{
check(quartic(poldisc(R,y)),"residual biquadratic");
E=ellinit([1,-1,1,-9,-8]); A=ellinit([1,1,1,-7139512,-280704426840]);
check(E.disc*A.disc%23!=0 && [ellap(E,23),ellap(A,23)]==[1,-7],"good Frobenius");
check(kronecker(1-4*23,3)==-1 && kronecker(49-4*23,3)==-1,"no line");
}
\\ Conditions at six off-diagonal and three matched double points.
mon=vector(25,i,x^((i-1)%5)*y^((i-1)\5));
ev(u,v,h)=subst(subst(if(h==0,mon,deriv(mon,h)),y,v),x,u)
r=Mod([12,13,24],41);
diag(h)=matrix(3,25,i,j,ev(-r[i],r[i],h)[j])
off(h)=matrix(6,25,i,j,ev(r[1+(i-1)%3],-r[1+(i+(i>3))%3],h)[j])
{
check(Vec(polrootsmod(f(x),41))==r && poldisc(Mod(1,41)*f(x)*g(x))!=0,"split prime");
M=matconcat([diag(0);diag(x);diag(y);off(0);off(x);off(y)]);
check(matrank(M)==25,"double points");
print("Frobenius at 23 and rank 25 at 41 passed.");
}
\\ Normalize every ordered triple to 0,1,infinity and compare finite images.
cross(a,b,c,X)=(X-a)*(b-c)/((X-c)*(b-a))

field=ffgen(ffinit(41,4),'w);
{
marks=List();
for(i=1,3,
  l=cross(r[1],r[2],r[3],-r[i]);
  V=polrootsmod((x^2+1)^2-4*l*x^2,field);
  for(j=1,#V,listput(marks,V[j]))
);
Z=Vec(marks);
check(#Z==12 && #Set(Z)==12,"distinct geometric marks");
}
normalized(i,j,k)=Set([cross(Z[i],Z[j],Z[k],Z[h])|h<-[1..12],h!=k])
{
normal=normalized(1,2,3);
n=0;
for(i=1,12,for(j=1,12,if(i!=j,for(k=1,12,if(k!=i&&k!=j&&normalized(i,j,k)==normal,n++)))));
check(n==4,"stabilizer of the marked set");
print("Twelve marks at 41 have exactly four automorphisms.");
}
\\ Both orientations of the common branch at infinity.
{
p=Pol(vector(4,i,polcoef(f(x)*g(x),8-2*i)));
check(subst(p,x,x^2)==f(x)*g(x),"squared roots");
for(i=1,2,
  if(i==2,p=polrecip(p));
  q=subst(p,x,y);
  H=(p-q)/(x-y); K=(p*y-q*x)/(x-y);
  check(quartic(poldisc(K,y)),"parameter at infinity");
  D=poldisc(subst(H+z*K,x,0),y);
  check(poldegree(D,z)==1,"one finite parameter");
  z0=-polcoef(D,0,z)/polcoef(D,1,z);
  check(quartic(poldisc(H+z0*K,y)),"positive genus");
  print("Biquadratic parameter ",z0," gives four simple branch values.")
);
}
\\ A rational projective root would reduce to a root at the chosen prime.
{
no_root(Q,p)=
  check(type(Q)=="t_POL" && denominator(Q)==1 && pollead(Q)%p!=0,"integral and no root at infinity");
  check(#polrootsmod(Q,p)==0,"no affine root")
}
{
Q=(y-x)^2+(x+y)*(a*x*y+b*x+c*y+d);
Delta=poldisc(Q,y);
check(Delta-poldisc(subst(subst(subst(Q,b,t),c,b),t,c),y)==-4*x*(b-c)*(a*x^2-d),"transpose");
check(subst(Delta,c,b)==(a*x^2-d)^2-8*a*x^3-16*b*x^2-8*d*x,"symmetric");
e1=556/8;e2=-38642/8;e3=530029/8;
check(f(x)==8*(x^3-e1*x^2+e2*x-e3),"symmetric functions");
W=(e3+e2*x)^2-e3*x*(e1+x)^2;
no_root(denominator(W)*W,5);
check(subst(subst(Delta,a,0),d,0)==x^2*((b-c)^2-8*(b+c)),"asymmetric");
}
{
L=(z^2-1)*x+((z-2)^2-1)*y;
H=(x-y)^2*R+g(x)*g(y)*L;
check(subst(H,z,1)==(x-y)^2*R,"degenerate member");
D=poldisc(H,y)/g(x)^2;
check(type(D)=="t_POL" && poldegree(D,x)==18 && poldegree(D,z)==12,"first discriminant");
check(poldegree(content(D)/(z-1)^2,z)==0 && type(content(D)/(z-1)^2)!="t_RFRAC","content");
P=D/content(D);
G=poldisc(P,x);
check(poldegree(G,z)==262,"second discriminant");
T=G/content(G)/(z-1)^10;
check(poldegree(T,z)==252 && subst(T,z,1)!=0,"exceptional factor");
no_root(T,19);
print("Residual discriminant of degree 252 has no projective root modulo 19.");
print("Quartic 431 checks passed.");
}
quit
