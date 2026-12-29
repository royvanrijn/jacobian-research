/* Exact cross-check of BC1 in the PARI cusp basis. Use gp -q -f -s 512M. */
series(F,n) = Polrev(mfcoefs(F,n),q) + O(q^(n+1));

checkweight(k) = {
  my(M=mfinit([1,k],1), d=mfdim(M), K=floor(k/4), e=k/2%2);
  if(d!=floor((K-e)/3), error("dimension at ",k));
  if(!d, if(k!=14,error("empty space at ",k)); return());

  my(T=mfheckemat(M,2), f=1, b=1);
  for(i=1,d,
    b *= 4^i*(k-8*i)!*(k-8*i-3)!*(k-12*i-2)/((k-12*i)!*(k-6*i-1)!);
    f += b*x^i
  );
  if(newtonpoly(charpoly(T),2)!=newtonpoly(polrecip(f),2), error("polygon at ",k));
  if(k==12 && T[1,1]!=-24, error("Delta normalization"));

  /* Convert the PARI basis to B^K A^e G^j coordinates directly by series. */
  my(n=2*d, D=series(mfDelta(),n+1), G=64*subst(D,q,q^2)/D);
  my(B=240*series(mfeisenstein(4),n)/(1+4*G));
  my(A=-504*series(mfeisenstein(6),n)/(B*(1-8*G)));
  my(gens=vector(n,j,B^K*A^e*G^j), W=matrix(n,n,i,j,polcoef(gens[j],i,q)));
  my(basis=mfbasis(M), F=Mat(vector(d,j,Col(mfcoefs(basis[j],n)[2..n+1]))));
  my(V=matsolve(W,F), C=matrix(d,n,i,j,
    4^(i+j)*(binomial(i+j-K-1,2*i-j)+(1+3*e)*binomial(i+j-K-1,2*i-j-1)/2)));
  my(U=matrix(d,d,i,j,F[2*i,j]), old=matrix(d,d,i,j,if(i%2,0,F[i/2,j])));
  if(W[1..d,1..d]*C*V!=U, error("rectangle at ",k));
  if(F[1..d,]*T!=U+2^(k-1)*old, error("Hecke action at ",k))
};

{
  my(weights=concat(vector(123,i,10+2*i),[260,264,384,386,512,516,520,576]));
  iferr(for(i=1,#weights, checkweight(weights[i])), E, print(E); quit(1));
  print(#weights," weights passed, including the empty space at 14")
}
