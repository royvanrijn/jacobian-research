\\ Exact checks for HECKE_THETA_TATE.md, PARI/GP 2.15.4.
require(ok,msg) = if(!ok,error(msg));
bound(N,k) = k*N*prod(p=1,#factor(N)[,1],1+1/factor(N)[p,1])/12;

\\ Return H(14,m) for m=3n, n=1 mod 3. Use primitive L-values.
cohen14(m) = {
  if(m%4>1,return(0));
  my([d,f]=coredisc(m,1));
  require(d*f^2==m && isfundamental(d) && valuation(d,3)==1,"discriminant");
  my(poly=d^13*subst(bernpol(14),x,x/d));
  my(z=-sum(a=1,d,kronecker(d,a)*subst(poly,x,a))/14);
  require(denominator(z)%3,"3-integrality");
  z*sumdiv(f,b,moebius(b)*kronecker(d,b)*b^13*sigma(f/b,27))
};

\\ Independently enumerate both lattices in a box by Cauchy-Schwarz.
counts(M,B) = {
  my(v=vector(B),U=M^-1,s=vector(3,i,sqrtint(floor(B*U[i,i]))));
  forvec(w=vector(3,i,[-s[i],s[i]]),
    my(n=w*M*w~);
    if(n>0 && n<=B,v[n]++)
  );
  require(v==2*Vec(qfrep(M,B)),"lattice counts");
  v/2
};

run() = {
  my(B=bound(324,38),K=bound(1728,2),L=3559);
  require(B==2052 && K==576,"Sturm bounds");
  my(A=[4,0,-2;0,27,0;-2,0,28],C=[7,2,1;2,16,8;1,8,31]);
  for(i=1,2,
    my(M=if(i==1,A,C),U=54*M^-1);
    require(matdet(M)==54^2 && denominator(U)==1 && denominator(vector(3,j,U[j,j])/2)==1,"Gram")
  );
  my(c=counts(A,L)-counts(C,L),h=mfcoefs(mfEH(29/2),L,3));
  my(table=[-1,-1,0,2,2,-1,1,1,1,-2,-2,3,-1,-1,-2,-3]);
  my(odd=select(n->n%12==7 && issquarefree(n),[1..199]));
  require(vector(#odd,k,c[odd[k]])==table,"Table 1 signs");
  require(c[7]==-1 && h[8]==-58982900813371084,"first values");

  my(th=1+2*sum(k=1,sqrtint(L\3),q^(3*k*k))+O(q^(L+1)));
  my(g=Ser(concat([0],c),q),t=1-Mod(th,3)^4);
  my(R=g*(-1+t^5+t^6-t^7+t^8-t^10-t^18));
  require(serprec(R,q)>L,"correction precision");
  my(terms=0,fund=0,sqf=0);
  for(n=0,B,
    my(z=0,a=if(n,c[n],0));
    if(n%3==1,
      z=cohen14(3*n);
      require(z==h[n+1],Str("Cohen at ",n));
      if(n%4==0 || n%4==3,
        terms++;fund+=isfundamental(3*n);sqf+=(n%12==7 && issquarefree(n))
      )
    );
    require(Mod(a-n^7*z-27*lift(polcoef(R,n)),81)==0,Str("corrected congruence at ",n))
  );
  print("mod 81 through ",B,": ",terms," eligible, ",fund," fundamental, ",sqf," odd squarefree");
  my(N=q*prod(j=1,K\6,1-q^(6*j)+O(q^(K+1)))*prod(j=1,K\18,1-q^(18*j)+O(q^(K+1)))*th);
  require(serprec(N,q)>K,"eta precision");
  forstep(n=3,K,4,require(polcoef(N,n)==if(n%8==3,3,1)*c[n],Str("normalization at ",n)));
  print("Nekovar projections through ",K,": exact");
  my(checks=[[7,-1,53,1],[19,-1,26,2],[31,0,27,2],[43,2,2,0],[139,3,57,1],[199,-3,51,1],[1399,0,54,1],[3559,9,36,2]]);
  for(i=1,#checks,
    my(n=checks[i][1],z=cohen14(3*n),v=lift(Mod(n^7*z,81)),r=lift(polcoef(R,n)));
    require(issquarefree(n) && n%12==7 && z==h[n+1],"control inputs");
    require([n,c[n],v,r]==checks[i] && (c[n]-v-27*r)%81==0,"control values");
    print([n,c[n],v,r])
  );
  require((c[7]-7^7*h[8])%81!=0 && polcoef(R,343)==0,"sharpness and T(49)");
  print("passed")
};
iferr(run(),err,print(err);quit(1));
quit(0);
