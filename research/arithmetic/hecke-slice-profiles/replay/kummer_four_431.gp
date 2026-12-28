\\ Fisher pairings on four A twists and scalar action on the valuation-one units.
ck(b,m)=if(!b,print("FAIL ",m);quit(1))
A0=ellinit([0,5/4,0,-14279023/2,-1122817707359/4]);
invs(g)={my(a,b,c,d,e);[a,b,c,d,e]=Vec(g);[12*a*e-3*b*d+c^2,72*a*c*e-27*a*d^2-27*b^2*e+9*b*c*d-2*c^3]}
Z(g,t)={my(a,b,c,d,e);[a,b,c,d,e]=Vec(g);(4*a*t+3*b^2-8*a*c)/3}
normform(g,d)={my(k=invs(g)[1]/A0.c4/d^2);if(k==16,g=g/4);ck(invs(g)==[A0.c4*d^2,2*A0.c6*d^3],"invariants");g}
hessian(g)={
  my(a,b,c,d,e,h);[a,b,c,d,e]=Vec(g);
  h=(3*b^2-8*a*c)*x^4+4*(b*c-6*a*d)*x^3+2*(2*c^2-24*a*e-3*b*d)*x^2+4*(c*d-6*b*e)*x+3*d^2-8*c*e;
  h
}
Hess(g,t,ii)={
  my(G=(4*t*g+hessian(g))/3,H=deriv(deriv(G,x),x)/12+2*(ii-t^2)/9);
  ck(H^2==Z(g,t)*G,"Hessian identity");H
}
loc(g,G,a,p)={
  my(r,z,h);
  if(p>2,
    my(roots=polrootsmod(g/content(g),p));
    for(k=1,#roots,for(n=0,30,
      r=lift(roots[k])+p*n;z=subst(g,x,r);h=subst(G,x,r);
      if(z && h && issquare(z+O(p^(valuation(z,p)+4))),return(hilbert(a,h,p)))
    ))
  );
  for(n=0,2000,for(i=0,3,
    if(i>1 && !n,next);
    r=if(i<=1,n,1/n)*(-1)^i;z=subst(g,x,r);h=subst(G,x,r);
    if(z && h && if(p,issquare(z+O(p^(valuation(z,p)+4))),z>0),return(hilbert(a,h,p)))
  )); error([g,p])
}
primesof(n)={my(L=factor(n)[,1]);for(i=1,#L,ck(isprime(L[i]),"support"));L}
pairval(g,a,H,m,t)={
  my(G=polcoef(liftall(H*m/Z(g,t)),2,y),pr,v);
  G=G/content(G);
  pr=primesof(210*abs(numerator(a))*denominator(a)*abs(numerator(poldisc(g))));
  v=loc(g,G,a,0);
  for(j=1,#pr,v*=loc(g,G,a,pr[j]));(1-v)/2
}
\\ Compare the actual ell2cover abscissa in the function field.
cross(v,d,t)={
  my(g=normform(v[1],d),f=48*(v[2][1]+5*d/12)*g-hessian(g));
  my(num=subst(numerator(f),x,'z),den=subst(denominator(f),x,'z),rel=y^2-subst(v[1],x,'z));
  ck(num%rel==0 && den%rel!=0,"cover abscissa");
  Hess(g,t,A0.c4*d^2);Z(g,t)
}
test(row)={
  my(d,B,S,T,ii,jj,t,N,ec,L,U,Q0,checkdim=Set([]),C=matrix(3,3),ct=0);
  [d,B,S,T]=row;B=apply(g->normform(g,d),B);S=apply(g->normform(g,d),S);
  [ii,jj]=invs(B[1]);N=nfinit(y^3-3*ii*y+jj);t=Mod(y,N.pol);
  my(pr=primesof(210*abs(numerator(poldisc(B[1])))));
  for(k=1,6,my(g=concat(B,S)[k]);ck(poldisc(g)==poldisc(B[1]) && pollead(g),"quartic");Hess(g,t,ii);loc(g,1,1,0);for(j=1,#pr,loc(g,1,1,pr[j])));
  ec=ellinit([0,5*d/4,0,-14279023*d^2/2,-1122817707359*d^3/4]);
  setrand(42);L=apply(v->cross(v,d,t),ell2cover(ec));ck(#L==3,"dimension");
  for(k=1,7,my(z=prod(i=1,3,Z(B[i],t)^bittest(k,i-1)),hit=0);
    for(j=1,7,if(#nfroots(N,x^2-z*prod(i=1,3,L[i]^bittest(j,i-1))),hit=j;break));
    ck(hit,"span");checkdim=setunion(checkdim,[hit])
  );ck(#checkdim==7,"independence");
  for(i=2,3,for(j=1,i-1,
    ct++;my(z=Z(B[i],t)*Z(B[j],t)*Z(S[ct],t),m=nfroots(N,x^2-z)[1]);
    ck(m^2==z,"product");C[i,j]=C[j,i]=pairval(B[i],pollead(B[j]),Hess(B[i],t,ii),m,t)
  ));
  ck(C==T,"pairing");U=lift(matker(Mod(C,2)));ck(matsize(U)==[3,1],"radical");
  Q0=prod(i=1,3,Z(B[i],y)^U[i,1]);print(d," ",C," ",U[,1]);
  for(k=1,2,my(p=if(k==1,61,8689));
    my(f=select(h->valuation(h-(-12*75313433/10144-5)*d,p)>=2,polrootspadic(N.pol,p,30)));
    ck(#f==2,"close");for(j=1,2,my(z=subst(Q0,y,f[j]),v=valuation(z,p));
       ck(v%2 && v<padicprec(z,p),"valuation");if(p==61,ck(kronecker(lift(z/p^v),p)==if(d==-34330774||d==-191147385982,-1,1),"unit bit")))
  )
}

checkunits()={
  my(p=61,r=-75313433/10144,D=-101,E=ellinit([0,5*D/4,0,-14279023*D^2/2,-1122817707359*D^3/4]),u,a,P,V);
  for(i=1,60,
    u=p*i-r+O(p^24);
    P=[D*u,sqrt((D*u)^3+5*D/4*(D*u)^2-14279023*D^2/2*(D*u)-1122817707359*D^3/4)];
    for(j=1,3,a=[5,9,17][j];V=(ellmul(E,P,a)[1]/D+r)/p;
       ck(padicprec(V,p)>0 && V==48^((a-1)/4)*i^a+O(p),"second scalar"))
  )
}
{
\\ Twist, basis, pair sums (21,31,32), expected first pairing.
ck(nfdisc(x^3-139*x-634)==-431 && bnfcertify(bnfinit(x^3-139*x-634)),"root field");
rows=readvec("research/arithmetic/hecke-slice-profiles/data/kummer_four_431.txt");
ck(apply(v->v[1],rows)==[-34330774,-2071126849,-5419173565,-191147385982],"twists");
for(i=1,#rows,test(rows[i]));
checkunits();
print("Four Selmer radicals, eight valuations, four unit bits and 180 scalar tests passed.")
}
