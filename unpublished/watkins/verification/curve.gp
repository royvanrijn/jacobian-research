\\ One record per curve. No modular degree or rank supplied to GP.
checkcurve(a)={
  my(E=ellinit(a), f=ellglobalred(E)[4], D=E.disc, n=valuation(factorback(f),2));
  my(al=(n==1), T=elltors(E)[1], G=if(T%2,if(issquare(D),3,6),0));
  my(bonus=0, pp, dep, top, aa, unit, vodd=0);
  my(g=0, e=0, b, d, z, j, P, r, S=-1, lo=0, hi=99);
  if(G,
    for(i=1,matsize(f)[1],
       if(f[i,2]==1 && valuation(D,f[i,1])%2==0,al=0));
    for(i=1,matsize(f)[1],
      pp=f[i,1]; dep=valuation(D,pp);
      if(pp==2,vodd=(n==1 && (dep%2 || ellap(E,2)==1) && G==6);next);
      if(f[i,2]>1,bonus++;next);
      if(G==3 && dep%2,error("unexpected odd cyclic depth"));
      if(dep%2,bonus++;next);
      unit=Mod(D/pp^dep,pp)/E.c4^3;
      top=min(valuation(dep,2),valuation(pp-1,2));
      aa=0;
      while(aa<top && unit^((pp-1)/2^(aa+1))==1,aa++);
      if(G==3 && !aa,error("unexpected cyclic transvection"));
      if(aa,bonus+=aa-1,bonus+=(ellap(E,pp)==1)));
    r=ellrank(E); lo=r[1]; hi=r[2]; S=hi+r[3];
    if(n>=2,
      d=valuation(D,2); z=D/2^d;
      j=#polrootspadic(elldivpol(E,2),2,d+12);
      if(!setsearch([0,1,3],j),error("invalid number of roots"));
      g=if(j==3,1,if(j==1,if(d%2==0 && z%8==5,2,4),if(d%2==0 && z%8==1,3,6)));
      b=vecmin(concat([n],apply(h->elllocalred(elltwist(E,h),2)[1],[-4,8,-8])));
      if(b<2,e=2,b==2,e=if(n==2,3,6),b==3 || b==7,e=24,b==5,e=8,
        b==8,
          P=factor(elldivpol(E,3))[1,1];
          P=subst(P,x,x/pollead(P))*pollead(P)^(poldegree(P)-1);
          e=2*idealprimedec(nfinit(P),2)[1].e;
          if(e!=4 && e!=8,error("unexpected quartic index")),
        error("unclassified exponent"));
    ),
    al=0);
  print([factorback(f),T,G,al,n,g,e,lo,hi,S,matsize(f)[1],bonus,vodd])
};
