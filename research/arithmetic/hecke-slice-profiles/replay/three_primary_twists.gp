\\ Exact rows in HECKE_THREE_PRIMARY_TWISTS.md. No sampling.
require(ok,msg) = if(!ok,error(msg));

field(D) = {
  my(B=bnfinit(x^2-D,1));
  require(B.disc==D && bnfcertify(B)==1,"field certification");
  B
};

check_row(row) = {
  my([n,h,b,value,zeroC,zeroD,zeroM]=row,d=3*n);
  require(n%12==7 && issquarefree(n),"progression");
  my(K=field(-n),L=field(d),R=field(8*d));
  require(K.cyc==[h] && h%3==0 && (L.no*R.no)%3,"three-ranks");
  my(e=lift(L.fu[1]),a0=abs(2*polcoef(e,0)),b0=abs(2*polcoef(e,1)));
  require(a0^2-d*b0^2==4 && a0%27==2 && b0%27==b && b0%3==0,"unit");
  my(v=sum(j=1,n\3,(n-6*j)*kronecker(j,n)));
  require(v==value && 2*d*v==-sum(j=1,d,j^2*kronecker(d,j)),"special value");
  require((h%9==0)==zeroC && (b0%9==0)==zeroD,"ideal terms");
  require(v%3==0 && (v%9==0)==zeroM,"mixed entry");
  if(n==31,require(a0==29 && b0==3,"unit at 31"));
  print([n,K.cyc,L.cyc,R.cyc,[a0%27,b0%27],v,[zeroC,zeroD,zeroM]])
};

check_cancel() = {
  my(s=Mod(x,x^2-93),e=(29+3*s)/2,c=7*(1+s));
  require(norm(c)==-92*49 && norm(c)^3%27==1 && Mod(1,27)*lift(e-c^3)==0,"correction");
  my(z=Mod(Mod(1,2)*x,x^2+x+1));
  require(13-3*z==z^2 && z!=1,"symbol at 2");
  my(d=Mod(Mod(1,23)*x,x^2+3),r=(d-1)/2);
  require(kronecker(-3,23)==-1 && ((1-1/d)/2)^176==r^2 && r!=1,"symbol at 23")
};

\\ z = zeta_9 + 1/zeta_9. The generator sigma negates w and sends z to z^2-2.
\\ Count surjections on Cl(B) for the two actions of the cubic factor.
check_nonic(n,expected) = {
  my([f,w,z,k]=polcompositum(x^2+n,x^3-3*x+1,3),s=z^2-2-k*w);
  require(n%12==7 && issquarefree(n) && poldegree(f)==6,"sextic input");
  require(subst(f,x,s)==0 && subst(lift(w),x,s)==-w && subst(lift(z),x,s)==z^2-2,"generator");
  my(B=bnfinit(f,1),c=B.cyc,a=#c);
  require(B.disc==-3^8*n^3 && bnfcertify(B)==1,"sextic certification");
  my(D=matdiagonal(c),M=matrix(a,a));
  for(j=1,a,M[,j]=bnfisprincipal(B,nfgaloisapply(B,lift(s),B.gen[j]),0));
  if(n==139,require(c==[63] && M[1,1]%63==38,"inverse action at 139"));
  my(h=[0,0],total=0);
  forvec(v=vector(a,i,[0,8]),
    if(v*D%9!=0,next);
    total++;
    if(v%3==0,next);
    for(j=1,2,if((v*M+[4,7][j]*v)%9==0,h[j]++))
  );
  require(total==prod(i=1,a,gcd(9,c[i])),"all homomorphisms");
  require(h==expected,"primitive orientations");
  if(n==4027,
    my(K=field(-n),v=sum(j=1,n\3,(n-6*j)*kronecker(j,n)));
    require(K.cyc==[3,3] && v==-92772 && valuation(v,3)==3,"rank two")
  );
  print([n,c,h])
};

run() = {
  my(rows=[[31,3,3,-36,0,0,1],[139,3,9,-564,0,1,0],[199,9,21,-588,1,0,0],[1399,27,9,-10692,1,1,1],[5827,15,9,-165972,0,1,0]]);
  for(i=1,#rows,check_row(rows[i]));
  require(rows[4][1]%27==22 && rows[5][1]%27==22,"matched discriminants");
  check_cancel();
  my(nonics=[[7,[0,0]],[31,[6,0]],[139,[0,6]],[199,[0,0]],[1399,[6,6]],[5827,[0,6]],[4027,[18,18]]]);
  for(i=1,#nonics,check_nonic(nonics[i][1],nonics[i][2]));
  print("passed: five primary tests, matched residues, cancellation at 31 and seven sextic character counts")
};
iferr(run(),err,print(err);quit(1));
quit(0);
