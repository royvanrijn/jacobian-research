\\ Run with gp -fq -s 512M check_sl28_symbols.gp (PARI/GP 2.15.4).
\\ Necessary size of a block with nonzero descent, including all
\\ three coefficient conjugates and both symbols at infinity.
slbound(N) = 24 * 2^(omega(N) + (N % 4 == 1));

slmatrix(M, p) = {
  my(T = mshecke(M,p));
  if(denominator(T) != 1, error("Nonintegral matrix at ",p));
  T * Mod(1,2)
}

\\ An order-seven dihedral character at 4289 uses part of the same
\\ primary space. Count reduced forms of fundamental discriminant -17156.
sldihedral() = {
  my(D = -4*4289, f = Qfb(3,2,1430), count = 0, c);
  for(a=1,sqrtint((-D)\3),
    for(b=-a,a,
      c = (b^2-D)/(4*a);
      if(denominator(c)!=1 || a>c, next);
      if((a==c || abs(b)==a) && b<0, next);
      count++
    )
  );
  if(count!=112 || qfbpow(f,16)!=Qfb(21,-20,209), error("Class check"));
}

sltest(N) = {
  my(M = msinit(N,2), T = slmatrix(M,2), n = matsize(T)[1]);
  my(bd = slbound(N), h = 2^logint(2*n,2), V, C, L, X, Y, Z, K);
  if(h <= n, error("Primary exponent"));
  V = matker((T-1)^h);
  if(matsize(V)[2] < bd, return(1));
  C = [V];
  forprime(p=3,13,
    if(N % p == 0, next);
    T = slmatrix(M,p)^h;
    L = List();
    for(i=1,#C,
      V = C[i]; X = T*V; Y = T*X; Z = T*Y;
      \\ Four irreducible factors of x^8 - x over the binary field.
      for(j=1,4,
        K = matker([X,X+V,Z+X+V,Z+Y+V][j]);
        if(N==4289 && p==3 && j==4,
          if(matsize(K)[2]!=96,error("Unexpected primary dimension"));
          print("4289: 96 symbols, including the dihedral system");
          next
        );
        if(matsize(K)[2] >= bd, listput(L,V*K))
      )
    );
    C = Vec(L);
    if(!#C, return(2))
  );
  \\ A new block must already meet the same bound on the new subspace.
  \\ Saturate at two before reducing. Check the independent columns.
  V = matrixqz(msnew(M)[1],2) * Mod(1,2);
  if(matrank(V) != matsize(V)[2], error("New lattice at ", N));
  K = matker((slmatrix(M,2)-1)^h*V);
  print("new ",N," dimension ",matsize(V)[2]," ordinary ",matsize(K)[2]," need ",bd);
  if(matsize(K)[2] >= bd, error("Surviving level ", N));
  3
}

slrun() = {
  my(counts=matrix(2,3),i,j);
  sldihedral();
  forstep(N=5,5000,2,
    if(!issquarefree(N),next);
    i=if(isprime(N),1,2);
    if(i==2 && N>1500,next);
    j=sltest(N);
    counts[i,j]++
  );
  print("Prime then composite, by last test: ",counts);
  print("PASS")
}

iferr(slrun(),err,print(err);quit(1))
