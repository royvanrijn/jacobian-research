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

\\ Evaluate F(gamma-1) in the first layer, gamma = sigma^2.
\\ For j prime to 3, log gives -i where j = +/-4^i mod 9.
check_layer(n,c,M,h,expectedA) = {
  my(K=field(-n),m=valuation(K.no,3),e=vector(3),log4=[0,1,0,2,2,0,1,0]);
  for(j=1,9*n,if(j%3,e[1+log4[j%9]]-=j*kronecker(j,n)));
  e=e/(9*n);
  require(denominator(e)==1 && vecsum(e)==2*K.no,"layer augmentation");
  my(a=(e[2]+2*e[3])%3,B=sum(j=1,n\3,(n-6*j)*kronecker(j,n)));
  require(a==expectedA && (B-2*K.no+3*a)%9==0,"linear coefficient");
  my(d=#c,I=matid(d),g=M^2,T=g-I,D=matdiagonal(c));
  my(r=#select(u->u%3==0,K.cyc),s=#select(u->u%3==0,c),lifts=0);
  if(d,
    my(F=e[1]*I+e[2]*g+e[3]*g^2);
    for(j=1,d,require(F[j,]%3^valuation(c[j],3)==0,"layer annihilation"));
    require(valuation(vecprod(matsnf(concat(D,T))),3)==m,"norm quotient")
  );
  if(r==1,
    my(b=(2*K.no/3)%3);
    require(h==[6*(a==b),6*((a+b)%3==0)],"signed lifts");
    forvec(v=vector(d,i,[0,2]),
      if(v*D%3==0 && v*T%3!=0 && v*T^2%3==0 && v*(M^3+I)%3==0,lifts++)
    );
    require((s>1)==(a==0) && lifts==6*(a==0),"elementary lifts");
    if(a,
      my(q=T[1,1]/3^m);
      require(valuation(c[1],3)==m+1 && denominator(q)==1 && (q*a+2*K.no/3^m)%3==0,"action scalar")
    )
  );
  if(setsearch([247,1219,2515],n),
    require(n%27==4 && K.no==6 && field(3*n).no==2 && field(24*n).no==4,"matched triple")
  );
  print([n,c,h,e,a,s,if(r==1,lifts,"-")])
};

\\ z = zeta_9 + 1/zeta_9. The generator sigma negates w and sends z to z^2-2.
\\ Count surjections on Cl(B) for the two actions of the cubic factor.
check_nonic(n,expected,expectedA) = {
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
  check_layer(n,c,M,h,expectedA)
};

run() = {
  my(rows=[[31,3,3,-36,0,0,1],[139,3,9,-564,0,1,0],[199,9,21,-588,1,0,0],[1399,27,9,-10692,1,1,1],[5827,15,9,-165972,0,1,0]]);
  for(i=1,#rows,check_row(rows[i]));
  require(rows[4][1]%27==22 && rows[5][1]%27==22,"matched discriminants");
  check_cancel();
  my(nonics=[[7,[0,0],2],[31,[6,0],2],[139,[0,6],1],[199,[0,0],1],[211,[0,0],0],[1399,[6,6],0],[5827,[0,6],2],[4027,[18,18],0],[247,[0,6],2],[1219,[6,0],1],[2515,[0,0],0]]);
  for(i=1,#nonics,check_nonic(nonics[i][1],nonics[i][2],nonics[i][3]));
  print("passed: five primary tests, cancellation at 31, eleven first layers, both actions and matched residues")
};
iferr(run(),err,print(err);quit(1));
quit(0);
