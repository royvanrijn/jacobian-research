\\ PARI/GP 2.15.4. Run from the repository root with gp -fq -s 512M.
\\ At positive layers bnf data are used only to find witnesses.
require(ok, msg) = if(!ok, error(msg));
rank2(M) = matrank(Mod(M,2));

checkclasses(L,U) = {
  my(M=matrix(0,#U),O,pr);
  for(j=1,#U,
    O=idealfactor(L,U[j]);
    for(k=1,matsize(O)[1],
      require(O[k,1].p==2 || O[k,2]%2==0,"odd ramification")));
  forprime(t=3,2000,
    pr=idealprimedec(L,t);
    for(k=1,#pr,
      if(vecmin(apply(z->idealval(L,z,pr[k])==0,U)),
        M=matconcat([M;matrix(1,#U,i,j,!nfislocalpower(L,pr[k],U[j],2))])));
    if(rank2(M)==#U,break));
  require(rank2(M)==#U,"independence of squareclasses")
};

layer(f,m,split) = {
  my(g=[x,x^2-2,x^4-4*x^2+2][m+1],n=2^m,C=polcompositum(g,f,1));
  require(#C==1 && poldegree(C[1][1])==3*n,"compositum");
  my(L=bnfinit(C[1][1],1),p=C[1][2],r=C[1][3],D=idealprimedec(L,2));
  require(subst(g,x,p)==0 && subst(f,x,r)==0 && L.sign==[n,n],"embeddings");
  my(F=select(v->idealval(L,r,v)==0,D),O=select(v->idealval(L,r,v)>0,D));
  require(#F==1 && F[1].e==n && F[1].f==1 && #O==1+split,"formal place");
  my(U=apply(t->nffactorback(L,t[,1],lift(Mod(t[,2],2))),bnfunits(L,D)[1]));
  my(W,H,P,J,R,s=-1);
  checkclasses(L,U);
  require(#U==2*n+#D,"number of dyadic units");
  if(m==0,
    require(bnfcertify(L)==1,"cubic class and unit data");
    require(bnfsunit(L,D)[5].no%2==1,"odd inverted class number"));
  W=if(m==0,[2,-1,5],concat([p],vector(n+1,i,1+p^min(2*i-1,2*n))));
  J=matrix(n+2,n+2,i,j,nfhilbert(L,W[i],W[j],F[1])<0);
  require(rank2(J)==n+2,"local basis");
  H=matrix(n+2,#U,i,j,prod(k=1,#O,nfhilbert(L,W[i],U[j],O[k]))<0);
  if(m==0 && split,
    P=matrix(1,#U,i,j,nfhilbert(L,2,U[j],F[1])*nfhilbert(L,2,U[j],O[1])<0);
    R=matrix(1,#U,i,j,nfhilbert(L,-1,U[j],F[1])*nfhilbert(L,-1,U[j],O[1])<0);
    require(rank2(matconcat([H;P;R]))==#U-2,"C must be trivial");
    s=#U-2-rank2(matconcat([H;P]));
    if(s==1,
      R=matrix(1,#U,i,j,nfhilbert(L,5,U[j],F[1])*nfhilbert(L,5,U[j],O[1])<0);
      require(rank2(matconcat([H;P;R]))==rank2(H),"formal unit on B0")));
  [#U,rank2(H),#U-(n+1)-rank2(H),s]
};

test(v,N,s,expected) = {
  my(E=ellinit(v),f=16*subst(elldivpol(E,2),x,x/4),split=(s>=0),rows);
  require(E.disc==-N && N%2 && issquarefree(N) && ellglobalred(E)[1]==N,"conductor");
  require(ellap(E,2)%2 && polisirreducible(f),"ordinary and S3");
  if(split,require(v[1..4]==[1,0,0,1] && v[5]%16==8,"dyadic model"));
  rows=vector(3,i,layer(f,i-1,split));
  require(rows[1][4]==s && apply(u->u[1..3],rows)==expected,"ranks and rational test");
  print(N," | ",s," | ",expected)
};

\\ Octic layer. Two explicit elements and three conjugates suffice.
octic() = {
  my(g=x^8-8*x^6+20*x^4-16*x^2+2,f=x^3+x^2+16*x-1536);
  my(C=polcompositum(g,f,1));
  require(#C==1 && poldegree(C[1][1])==24,"octic compositum");
  my(L=nfinit(C[1][1]),p=C[1][2],r=C[1][3],D=idealprimedec(L,2));
  require(subst(g,x,p)==0 && subst(f,x,r)==0 && L.sign==[8,8],"octic embeddings");
  my(O=select(v->idealval(L,r,v)>0,D));
  require(#D==3 && #O==2 && vecmin(apply(v->v.e,D))==8,"octic places");
  my(z=[
    [-240,-1696,6368,7680,-4320,-4144,704,592;
     -185,68,600,332,-289,-227,37,35;
     -9,4,56,28,-33,-19,5,3],
    [1632,-2624,-3616,2624,1712,-864,-224,96;
     4,496,12,-512,0,174,-2,-20;
     20,32,-36,-64,16,30,-2,-4]]);
  my(U=vector(5),q=p,W=[p,1+p,1+p^3,1+p^5,1+p^7],A,H);
  for(j=1,5,
    U[j]=sum(i=1,3,r^(i-1)*subst(Polrev(z[min(j,2)][i,]),x,q))/16;
    A=idealfactor(L,U[j]);
    require(vecmax(lift(Mod(A[,2],2)))==0,"octic ideal square");
    if(j>=2,q=q^3-3*q));
  H=matrix(5,5,i,j,prod(k=1,2,nfhilbert(L,W[i],U[j],O[k]))<0);
  require(rank2(H)==5,"octic projected minor");
  print("250599 | octic minor ",H)
};

{
test([1,0,0,-2,1],61,-1,[[4,2,0],[6,3,0],[10,5,0]]);
test([1,0,0,1,8],27143,0,[[5,3,0],[7,3,1],[11,5,1]]);
test([1,0,0,1,-24],250599,1,[[5,2,1],[7,1,3],[11,1,5]]);
octic();
print("three layer comparisons and octic minor passed")
}
