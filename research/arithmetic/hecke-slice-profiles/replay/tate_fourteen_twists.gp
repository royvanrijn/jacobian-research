\\ Exact controls for HECKE_TATE_FOURTEEN_TWISTS.md. PARI/GP 2.15.4.
require(ok,msg) = if(!ok,error(msg));

\\ L(1-h, chi_d) by the generalized Bernoulli formula, in Q.
special(d,h) = {
  my(f=d^(h-1)*subst(bernpol(h),x,x/d));
  -sum(a=1,d,kronecker(d,a)*subst(f,x,a))/h
};

check_values(n,cyc,B,shifted,residue,pairs) = {
  my(K=bnfinit(x^2+n,1),d=3*n);
  require(n%12==7 && issquarefree(n) && K.disc==-n && isfundamental(d),"discriminants");
  require(bnfcertify(K)==1 && K.cyc==[cyc] && cyc%3==0,"class group");
  require(special(d,2)==B && B==sum(j=1,n\3,(n-6*j)*kronecker(j,n)),"first value");
  require(sum(j=1,n\3,(n-3-6*j)*kronecker(j,n))==shifted && shifted==B-6*K.no,"shifted sum");
  print("t=",-n," Cl=",K.cyc," L(-1)=",B," shifted=",shifted);
  for(i=1,#pairs,
    my([h,v]=pairs[i],z=special(d,h));
    require(valuation(z,3)==v,"valuation");
    if(h==14,
      require(lift(Mod(z,81))==residue,"residue at weight 14");
      require(Mod(z-4*B+6*K.no,27)==0 && (v==2)==(valuation(shifted,3)==2),"congruences")
    );
    print("  h=",h," v3=",v," L(1-h) mod 81=",lift(Mod(z,81)))
  )
};

\\ Certify independent classes modulo three using a good reduction.
check_points(n,P,Q,p,m,U,V) = {
  my(E=ellinit([0,-16*n^3]),F=ellinit([0,-16*n^3],p));
  require(ellisoncurve(E,P) && ellisoncurve(E,Q),"rational points");
  require(isprime(p) && (6*n*denominator(P[1])*denominator(Q[1]))%p,"good prime");
  require(1+sum(a=0,p-1,1+kronecker(a^3-16*n^3,p))==9*m && m%3,"point count");
  require(lift(ellmul(F,P,m))==U && lift(ellmul(F,Q,m))==V,"reductions");
  require(U[1]!=V[1] && ellmul(F,U,3)==[0] && ellmul(F,V,3)==[0],"independence");
  print("t=",-n," p=",p," #E=",9*m," mP=",U," mQ=",V)
};

run() = {
  check_values(31,3,-36,-54,27,[[2,2],[4,1],[6,1],[8,2],[14,3],[32,6],[50,3]]);
  check_values(1399,27,-10692,-10854,54,[[2,5],[14,3],[32,3],[50,3]]);
  check_values(3559,45,-43812,-44082,9,[[2,2],[14,2],[32,2],[50,2]]);
  check_points(31,[248,3844],[3472/9,203732/27],7,1,[3,1],[0,3]);
  check_points(1399,[2070520/441,2262524356/9261],[150687689/2500,1849580388613/125000],79,7,[0,4],[75,30]);
  print("passed: three class groups, special values and two bases modulo three")
};
iferr(run(),err,print(err);quit(1));
quit(0);
