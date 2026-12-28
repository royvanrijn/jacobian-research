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

run() = {
  my(rows=[[31,3,3,-36,0,0,1],[139,3,9,-564,0,1,0],[199,9,21,-588,1,0,0],[1399,27,9,-10692,1,1,1],[5827,15,9,-165972,0,1,0]]);
  for(i=1,#rows,check_row(rows[i]));
  require(rows[4][1]%27==22 && rows[5][1]%27==22,"matched discriminants");
  check_cancel();
  print("passed: five primary tests, matched residues and cancellation at 31")
};
iferr(run(),err,print(err);quit(1));
quit(0);
