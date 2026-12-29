/* Exact finite controls for BC2-BC4. Run gp -q -f -s 512M < this file. */
bits(n) = hammingweight(n);
pairloss(n,m,c) = bits(3*n+c)-bits(n)-bits(n+m);
increment(k,i) = {
  my(e=k/2%2, a=k\4-3*i-e, b=k\4-2*i);
  4*i-1+e+bits(a)+bits(2*a+3*(i+e)-1)-bits(b)-bits(b-1)
};

carries(u,v) = {
  my(n=0,b=0);
  while(u || v,
    b=(u%2+v%2+b)\2;
    n+=b; u=u\2; v=v\2
  );
  n
};

weight(k) = {
  my(K=k\4, e=k/2%2, d=(K-e)\3, z=K-e-3*d, w=k-1, L=1+logint(k/2-1,2));
  my(H=4*d-1+e+bits(z), B=d+e+z, c=k/2-1, n=K-1-2*d);
  my(P=charpoly(mfheckemat(mfinit([1,k],1),2)), s=Vecrev(newtonpoly(P,2)));
  if(#s!=d || H>w\3, error("level-one dimension or bound at ",k));
  my(total=0, suffix=0, run=0, mult=0, D=0);
  for(i=1,d,
    my(v=increment(k,i), a=K-3*i-e, b=K-2*i);
    if(v-4*i+1-e!=carries(a,3*b-1-a)-carries(b-1,2*b),error("carry identity at ",[k,i]));
    my(raw=4^i*(k-8*i)!*(k-8*i-3)!*(k-12*i-2)/((k-12*i)!*(k-6*i-1)!));
    if(v!=valuation(raw,2), error("digit identity at ",[k,i]));
    total+=increment(k,d+1-i);
    suffix=max(suffix,total/i);
    if(total>i*H || (i>1 && total==i*H), error("suffix at ",[k,i]));
    if(denominator(s[i])!=1 || abs(s[i]-(4*i-1+e))>L, error("slope at ",[k,i]));
    run=if(i>1 && s[i]==s[i-1],run+1,1);
    mult=max(mult,run);
    D=max(D,max(i/d-3*s[i]/w,3*s[i]/w-(i-1)/d))
  );
  if(d,
    if(s[d]!=suffix || (suffix==H)!=(pairloss(B-1,1,2-z)==0), error("maximum at ",k));
    if(D>(3*L+13)/w || mult>1+logint(K-2,2)\2, error("distribution at ",k))
  );
  if(k==372 && (increment(k,d-1)!=124 || s[d]!=121),error("missed overshoot"));
  if(k>148,return());
  my(Q=charpoly(mfheckemat(mfinit([2,k],1),2)), diff=if(K%2,0,(-1)^(e+1)));
  my(old=simplify(x^d*subst(P,x,x+2^w/x)));
  my(mid=(x-2^c)^((n+diff)/2)*(x+2^c)^((n-diff)/2));
  if(Q!=old*mid, error("cuspidal characteristic polynomial at ",k));
  my(U=charpoly(mfheckemat(mfinit([2,k],4),2)));
  if(U!=Q*(x-1)*(x-2^w), error("Eisenstein factors at ",k));
  my(t=concat([s,vector(n,i,c),vector(d,i,w-s[d+1-i])]));
  if(t!=Vecrev(newtonpoly(Q,2)),error("spectrum at ",k));
  if(k==14 && Q!=x^2-4096,error("sign control"))
};

checkall() = {
  for(m=1,32, for(n=0,511, for(c=0,2,
    if(pairloss(n,m,c)>if(m==1,0,logint(m-1,2)+1), error("carry at ",[n,m,c]))
  )));
  if(pairloss(2,2,1)!=1,error("missing carry loss"));
  for(r=1,32,
    my(p=2*r+1+3*(1+logint(3*r,2)), t=3*r+2, a=r+1, k=4*(t+2^p), y=0);
    for(i=a,t-a,
      y+=increment(k,i)-(2*t-1);
      if(y<0,error("prefix at ",[r,i]))
    );
    if(y,error("centered mean at ",r))
  );
  print("49152 digit comparisons and 32 centered intervals passed");
  my(weights=concat(vector(63,i,2*i+2),[148,192,198,200,372]));
  for(i=1,#weights,weight(weights[i]));
  print(#weights," exact level-one spectra and 64 level-two spectra passed")
};
iferr(checkall(),E,print(E);quit(1))
