/* Internal controls for GM1-GM2. PARI/GP 2.15.4, gp -q -f -s 512M. */
bits(n)=hammingweight(n);
vf(n)=n-bits(n);
increment(K,e,i)={
  my(a=K-3*i-e,b=K-2*i);
  4*i-1+e+bits(a)+bits(2*a+3*(i+e)-1)-bits(b)-bits(b-1)
};
raw(K,e,i)={
  4*i-1+e-(i-1+e)\2+sum(u=2*i+1,3*i+e-1,valuation(K-u,2)) - sum(u=(3*i-e)\2+1,2*i-1,valuation(K-u,2))
};
checkright(K,e)={
  my(w=4*K+2*e-1,d=(K-e)\3);
  for(j=K-d,K+16,
    my(y=4*j+e+bits(2*j-K)+bits(2*j-1-K)-bits(3*j-e-2*K)-bits(3*j+e-1-K));
    my(z=if(j<K,-raw(K,e,K-j),if(j>K,raw(-K,1-e,j-K),0)));
    if(raw(K,e,j)!=y || y!=w+z,error("right increment ",[K,e,j]))
  )
};

/* Maximize all prefix averages and compare the two expressions for E. */
lastdepth(r,q0)={
  my(total=0,best=0);
  for(j=0,(r-1)\2,
    my(n=r-2*j,x=q0-1+3*j);
    my(E=2*n+1+bits(x)+bits(n)+bits(n-1)-bits(3*n+x));
    if(E!=n+vf(3*n+x)-vf(x)-vf(n)-vf(n-1),error("E ",[r,q0,j]));
    total+=E;
    best=max(best,total/(j+1))
  );
  if(best<2*r || best>2*r+1+logint(r,2)+bits(q0-1),error("prefix bound ",[r,q0,best]));
  best
};

/* Recompute the first segment from all the classical increments (BC2 (20)). */
interval(r,q0,e,p)={
  my(t=3*r+2*q0-2*e,K=t+2^p,a=r+q0-e,c=2*t-1+e);
  if(t>2^p || a+r>(K-e)\3,error("outside interval"));
  my(total=0,best=oo,len=0);
  for(j=0,r,
    total+=increment(K,e,a+j);
    if(j==0 || total<=(j+1)*best, best=total/(j+1);len=j+1)
  );
  if(total!=c*(r+1),error("midpoint ",[r,q0,e,p]));
  [best,len]
};
threshold(p,tab)={
  my(ans=oo);
  for(r=1,p,for(q0=1,3,
    my(L=tab[r,q0],t=3*r+2*q0-2);
    if(t<=2^p && L>p,
      my(y=2*t+p-L);
      if(denominator(y)!=1,error("nonintegral first slope"));
      if(interval(r,q0,1,p)[1]!=y || interval(r,q0,1,p+1)[1]!=y+1,error("lifts ",[r,q0,p]));
      ans=min(ans,y)
    )
  ));
  if(ans<3*p+2-3*logint(p+2,2) || ans>3*p+4 || ans<=p+2,error("cost ",[p,ans]));
  ans
};

small()={
  my(tab=[[ [3],[3,7],[3,8],[3,7],[3],[3,7],[3,8],[3,7] ],
          [ [5,8],[4],[6,6],[4,8],[5],[4],[6,6],[4,8] ]]);
  my(slopes=vector(63,i,Vecrev(newtonpoly(charpoly(mfheckemat(mfinit([2,2*i+2],1),2)),2))));
  my(bad=[3,3,4,5,8,9,11]);
  for(i=1,#slopes,
    my(k=2*i+2,H=min(8,k-2),t=(k\4-1)%8+1,e=k\2%2);
    if(select(x->x<=H,slopes[i])!=select(x->x<=H,tab[1+e][t]),error("small table ",k));
    for(j=i+1,#slopes,
      my(m=valuation(2*(j-i),2),h=min(k-2,bad[m+1]-1));
      if(select(x->x<=h,slopes[i])!=select(x->x<=h,slopes[j]),error("stability ",[k,2*j+2]))
    )
  );
  print("63 direct level-two spectra, table and pair comparisons passed")
};

/* Full T_2 matrix from a triangular Fourier basis, without BC1. */
spectrum(k)={
  my(K=k\4,e=k\2%2,d=(K-e)\3,order=2*d+1);
  my(E4=1+240*sum(i=1,2*d,sigma(i,3)*q^i)+O(q^order));
  my(E6=1-504*sum(i=1,2*d,sigma(i,5)*q^i)+O(q^order));
  my(Delta=(E4^3-E6^2)/1728, step=Delta/E4^3);
  my(f=E4^(K-e)*E6^e,A=matrix(d,d),B=matrix(d,d));
  for(j=1,d,
    f*=step;
    for(i=1,d,
      A[i,j]=polcoef(f,i);
      B[i,j]=polcoef(f,2*i)+if(i%2,0,2^(k-1)*polcoef(f,i\2))
    )
  );
  Vecrev(newtonpoly(charpoly(A^(-1)*B),2))
};
checkall()={
  for(K=1,64,for(e=0,1,checkright(K,e)));
  my(L=matrix(128,3,r,j,lastdepth(r,j)));
  if(L[9,1]!=19,error("first pivot alone misses the merger"));
  my(B=vector(62,i,threshold(i+2,L)));
  if(B[1..8]!=[9,11,15,16,17,21,23,30],error("threshold table"));
  for(N=2,4,my(r=2^N-1);if(B[2*r+N-3]!=6*r-1,error("logarithmic family")));
  for(e=0,1,for(i=1,2,
    my(r=if(i==1,5,1029),c=6*r+3-3*e);
    if(interval(r,1,e,2*r-1)!=[c-1,if(i==1,2,6)] || interval(r,1,e,2*r)!=[c,r+1],error("QF3 ",[e,r]))
  ));
  print("Right increments, 384 prefix bounds, m=5..66 and four QF3 pairs passed");
  small();
  my(A=spectrum(550),C=spectrum(1062));
  if(A[1..7]!=[5,8,17,18,18,19,29] || C[1..7]!=[5,8,18,18,18,18,29],error("first difference 17"));
  print("Full level-one Fourier matrices at weights 550 and 1062 passed")
};
iferr(checkall(),E,print(E);quit(1))
