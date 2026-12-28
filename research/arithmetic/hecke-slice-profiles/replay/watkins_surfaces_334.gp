\\ PARI/GP 2.15.4. The rows i=1,2 are DK's 334B and 334D.
require334(ok, msg) = if(!ok,error(msg));
\\ T3 alone has an old collision. Use T3+T11 and test the ranks.
orbit334(C,i,mult) = {
  my(D=if(i==1,C+3,C^2+12*C+31), W=matrixqz(matker(D),-2));
  my(H=matrixqz(matimage(D),-2), B=concat(W,H));
  require334(denominator(C)==1 && #W==2*mult && matdet(B)!=0,"orbit rank or separation");
  [W,matsnf(B,4)];
};
order334(space,bound) = {
  my(mf=mfinit([334,2],space),Q=mfcoefs(mf,bound)~, H=mathnf(Q));
  require334(denominator(Q)==1 && #H==mfdim(mf),"dual coefficient lattice");
  my(C=H^-1*(mfheckemat(mf,3)+mfheckemat(mf,11))~*H);
  [#H,vector(2,i,orbit334(C,i,1)[2])];
};
\\ Express every T_n in the new orbit as a+b*T3. Compare the two
\\ F4-valued systems using the same root of X^2+X+1.
systems334(bound) = {
  my(mf=mfinit([334,2],0), C=mfheckemat(mf,3)+mfheckemat(mf,11));
  my(T=vector(bound,n,mfheckemat(mf,n)), red);
  for(i=1,2,
    my(W=matker(if(i==1,C+3,C^2+12*C+31)), U=matinverseimage(W,T[3]*W));
    my(f=if(i==1,x^2+x-1,x^2+3*x+1), seq=vector(bound));
    require334(#W==2 && charpoly(U)==f && poldisc(f)==5 && polisirreducible(Mod(1,2)*f),"a3");
    for(n=1,bound,
      my(D=matinverseimage(W,T[n]*W), b=D[1,2]/U[1,2], a=D[1,1]-b*U[1,1]);
      require334(denominator([a,b])==1 && T[n]*W==W*(a+b*U),"eigenvalue order");
      seq[n]=[a,b];
    );
    require334(seq[2]==[2*i-3,0] && seq[7]==[1-2*i,2*i-4],"sign or trace at 7");
    if(i==1,red=seq%2,require334(red==seq%2,"residual comparison"));
    print(["334B","334D"][i],": a2=",seq[2][1],", minpoly(a3)=",f,", a7 in [1,a3]=",seq[7]);
  );
  print("Common reduction through n=",bound," with a3 matched");
};
verify334() = {
  my(N=334,b=mfsturm([N,2]),full,newpart,M,L,P,H,T,C);
  require334(b==84,"Sturm bound");
  print("PARI ",version(),", N=",N,", Sturm bound ",b);
  systems334(b);
  full=order334(1,b); newpart=order334(0,b);
  require334(full==[41,[[20,4],[132,12]]] && newpart==[13,[[4,4],[4,4]]],"Hecke Smith factors");
  print("Hecke [rank, nonunit Smith factors B and D]: full ",full,", new ",newpart);
  M=msinit(N,2,0); L=mslattice(M,mscuspidal(M)); P=mspetersson(M,L);
  T=mshecke(M,3)+mshecke(M,11); C=matinverseimage(L,T*L);
  require334(#L==82 && L*C==T*L && denominator(P)==1 && P==-P~ && matdet(P)==1 && C~*P==P*C,"integral pairing");
  H=msnew(M)[1];
  for(i=1,2,
    my(R=orbit334(C,i,2),W=R[1],X=L*W,G=W~*P*W,sn=full[2][i],s=2*i-3,m=sn[1]*sn[2]);
    require334(H*matinverseimage(H,X)==X && mshecke(M,2)*X==s*X && mshecke(M,167)*X==s*X,"newness or signs");
    require334(R[2]==[sn[1],sn[1],sn[2],sn[2]] && matsnf(G)==R[2] && matdet(G)==m^2,"polarization");
    require334(valuation(m,2)==4 && valuation(sn[1],2)==valuation(sn[2],2),"inert length");
    print(["334B","334D"][i],": a167=",s,", cuspidal ranks ",[#L,#X],", Smith ",R[2],", m=",m,", v2=",valuation(m,2));
  );
};
iferr(verify334(),err,print(err);quit(1));
quit(0);
