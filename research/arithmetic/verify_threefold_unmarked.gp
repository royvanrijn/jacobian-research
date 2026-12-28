\\ Exact checks for ABELIAN_THREEFOLD_UNMARKED_UNIFORMITY.md.
\\ The first three points are sent to infinity, zero and one.
bracket(P,Q) = P[1]*Q[2]-P[2]*Q[1];
coordinate(P,i) = bracket(P[i],P[2])*bracket(P[3],P[1]) / (bracket(P[i],P[1])*bracket(P[3],P[2]));

\\ Differentiate the relabelling followed by renormalization, moving
\\ one free coordinate at a time. Use the actual cross ratios throughout.
differential(P,s) = {
  my(Q=concat([[1,0],[0,1],[1,1]],vector(5,i,[coordinate(P,i+3),1])));
  my(D=matrix(5,5),R);
  for(j=1,5,
    R=Q;
    R[j+3][1] += x + O(x^2);
    R=vector(8,i,R[s[i]]);
    for(i=1,5,
      my(u=coordinate(R,i+3));
      if(polcoef(u,0,x)!=Q[i+3][1],error("configuration is not fixed"));
      D[i,j]=polcoef(u,1,x);
    );
  );
  D;
}

checktype(e,m) = {
  my(n=e*m,z=Mod(t,polcyclo(e,t)),P,s,D,r,f=8-n,count=0);
  \\ Long orbits with distinct radii, then zero and infinity as needed.
  P=vector(n,i,[(1+(i-1)\e)*z^((i-1)%e),1]);
  if(f>=1,P=concat(P,[[0,1]]));
  if(f==2,P=concat(P,[[1,0]]));
  for(k=1,e-1,
    if(gcd(e,k)>1,next);
    s=vector(8,i,if(i>n,i,1+e*((i-1)\e)+(i-1+k)%e));
    D=differential(P,s);
    r=vector(e,i,5-matrank(D-z^(k*(i-1))*matid(5)));
    if(vecsum(r)!=5 || r[1]!=m-1,error("fixed dimension",e,m,k,r));
    if(e==6 && r!=[0,1,1,1,1,1],error("six-cycle",k,r));
    if(e==7 && r!=[0,0,1,1,1,1,1],error("seven-cycle",k,r));
    if(e==8 && r!=[0,0,1,1,1,1,1,0],error("eight-cycle",k,r));
    if(k==1,print("order ",e,", long orbits ",m,", multiplicities ",r));
    count++;
  );
  count;
}

\\ Test a single unit edge on every stable split. Keep label 8 at
\\ infinity initially. Index 8 becomes finite after inversion at j.
checksplits() = {
  my(count=0);
  for(mask=0,127,
    my(A=vector(8,i,bittest(mask,i-1)),k=vecsum(A));
    if(k<2 || k>6,next);
    my(b=(k-1)-2*binomial(k,2)/7);
    if(b!=[5,8,9,8,5][k-1]/7 || b<binomial(k,2)/21,error("weight",k));
    for(j=1,7,
      my(B=if(A[j],vector(8,i,1-A[i]),A));
      for(i=1,7,for(l=i+1,8,
        if(i==j || l==j,next);
        my(w=A[i]*A[l]-A[i]*A[j]-A[l]*A[j]+A[j]);
        if(w!=B[i]*B[l],error("inversion",mask,j,i,l));
      ));
      count++;
    );
  );
  count;
}

runchecks() = {
  my(types=[[2,3],[2,4],[3,2],[4,2],[6,1],[7,1],[8,1]]);
  my(n=sum(i=1,#types,checktype(types[i][1],types[i][2])),c=checksplits());
  if(n!=18 || c!=119*7,error("coverage",n,c));
  print("PASS ",n," generators and ",c," split/inversion cases");
}

iferr(runchecks(),err,print(err);quit(1));
