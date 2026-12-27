\\ Exact inputs for HECKE_FIXED_LAMBDA_SHA.md. PARI/GP 2.15.4.
\\ Test two generators against the local two-torsion Kummer images.
require(b,s)=if(!b,error(s));
E=ellinit([1,-1,1,-9,-8]);
f=y^3-y-8; a=(3*y^2+7*y)/8; u=13-6*y;
require(E.disc==-431 && subst(elldivpol(E,2),x,Mod(a,f))==0,"division field");
require(polisirreducible(f) && polresultant(f,u)==1,"cubic and unit");
require(Set(apply(t->lift(t)%32,polrootspadic(f,2,64)))==[13,24,27],"dyadic labels");
seed(p,ap,g,R,W,e,soluble)={
  my(A=apply(t->subst(a,y,Mod(t,p)),R),passes=0);
  require(isprime(p) && p%4==1 && p!=431 && ellap(E,p)==ap,"prime and trace");
  require(2^valuation((p^2-1)/8,2)==g,"cyclotomic index");
  require(#R==3 && #Set(A)==3 && prod(i=1,3,subst(f,y,R[i])%p==0),"split");
  for(i=1,2,
    my(w=W[i],z=p*w*u^e[i]);
    require(polresultant(f,w)==p && subst(w,y,R[i])%p==0,"specified prime generator");
    require(polresultant(f,z)==p^4 && subst(z,y,13)%4==1,"norm and dyadic image");
    for(j=1,3,if(i!=j,
      my(t=subst(z/p,y,Mod(R[j],p))/(A[i]-A[j]));
      require(t!=0 && issquare(t)==soluble,"local Kummer comparison");
      passes+=issquare(t))));
  print([p,ap,g,2+2*g,passes])
};
seed(61,2,1,[30,19,12],[2*y+1,-y^2+3*y-1],[1,0],1)
seed(11833,-22,2,[2867,10792,10007],[8*y^2+16*y-71,8*y^2-4*y-23],[0,0],1)
seed(109,-14,1,[47,103,68],[y^2-3*y+3,4*y^2+8*y+13],[0,0],0)
