\\ PARI/GP 2.15.4. Run with gp -fq -s 256M watkins_surface_318.gp </dev/null
\\ f is the unique new orbit at 318 with a_5^2-a_5-4=0.
requiretest(ok, msg) = if(!ok,error(msg));
poly5(C) = C^2-C-4;
\\ C acts by T_5 in a basis of a full integral lattice. The two
\\ saturated sublattices are the f-space and its rational complement.
splitdata(C, mult) = {
  my(D=poly5(C), W=matrixqz(matker(D),-2), H=matrixqz(matimage(D),-2));
  my(B=concat(W,H), inv=B^-1, sn=matsnf(B,4), dep);
  requiretest(denominator(C)==1 && #W==2*mult, "T5 action or f-rank");
  requiretest(denominator(inv*D)==1, "polynomial on quotient");
  requiretest(valuation(denominator(inv),2)<=3, "need roots beyond mod 8");
  \\ The two roots mod 8 are 4,5. 5-C projects onto the even root.
  dep=[valuation(denominator(inv*(5-C)),2),valuation(denominator(inv*(C-4)),2)];
  requiretest(valuation(abs(matdet(B)),2)==mult*vecsum(dep), "lost length");
  [sn,dep,W];
};
\\ The T_n in the dual cusp basis are coefficient functionals.
\\ Restricting them to the new space computes the image of the same order.
heckedata(N,space,bound) = {
  my(mf=mfinit([N,2],space), Q=mfcoefs(mf,bound)~, H=mathnf(Q));
  requiretest(denominator(Q)==1 && #H==mfdim(mf), "coefficient lattice");
  my(C=H^-1*mfheckemat(mf,5)~*H, R=splitdata(C,1));
  [#H,R[1],R[2]];
};
verify318() = {
  my(N=318, bound=mfsturm([N,2]), full, newpart, M,L,C,R,W,P,gram);
  requiretest(bound==108 && polisirreducible(x^2-x-4), "Sturm bound or field");
  full=heckedata(N,1,bound); newpart=heckedata(N,0,bound);
  requiretest(full==[51,[104,4],[2,3]], "full congruence data");
  requiretest(newpart==[9,[4,4],[2,2]], "new congruence data");
  M=msinit(N,2,0); L=mslattice(M,mscuspidal(M));
  C=matinverseimage(L,mshecke(M,5)*L);
  requiretest(#L==102 && L*C==mshecke(M,5)*L, "cuspidal action");
  R=splitdata(C,2); W=L*R[3];
  my(H=msnew(M)[1]);
  requiretest(H*matinverseimage(H,W)==W, "orbit is not new");
  requiretest((mshecke(M,7)+mshecke(M,5))*W==W, "a7");
  for(p=1,3,requiretest(mshecke(M,[2,3,53][p])*W==W, "bad sign"));
  P=mspetersson(M,L);
  requiretest(P==-P~ && denominator(P)==1 && matdet(P)==1 && C~*P==P*C, "pairing");
  gram=R[3]~*P*R[3];
  requiretest(matsnf(gram)==[104,104,4,4] && matsnf(gram)==R[1], "polarization");
  requiretest(R[2]==full[3] && matdet(gram)==416^2, "degree comparison");
  print("PARI ",version(),", N=",N,", Sturm bound ",bound);
  print("a5^2-a5-4=0, a7=1-a5, a2=a3=a53=1");
  print("Hecke [rank, nonunit Smith factors, even and odd depths]");
  print("full ",full,", new ",newpart);
  print("cuspidal rank ",#L,", f-rank ",#W,", Smith factors ",R[1],", depths ",R[2]);
  print("polarization type [4, 104], m_f=416, v2=5");
};
iferr(verify318(),err,print(err);quit(1));
quit(0);
