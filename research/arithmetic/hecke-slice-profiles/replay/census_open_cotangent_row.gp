\\ Census of the open cotangent row (PARI/GP 2.15.4).
\\ Usage: gp -fq -s 512M < census_open_cotangent_row.gp
\\
\\ For primes p = 7 mod 8 up to 200000 and each cubic field K of discriminant -p in which 2 splits
\\ completely, compute Cl(K) with bnfinit (GRH-conditional, not certified).  Print the fields whose
\\ 2-class group is cyclic of order 2^m >= 4 and whose three dyadic primes all lie in 2 Cl(K): the
\\ row h = 1, 4 | n, b = 000.  For each such field print the coordinates w of the dyadic classes on the
\\ cyclic 2-part Z/2^m and the depths j with w in 2^j Z/2^m (j = m for the trivial class).  Finally
\\ certify the class groups of the fields found with bnfcertify.
\\ The retained output is ../data/open_cotangent_row_census_200000.txt.
depth(v, c) = { my(j = 0); if (v % c == 0, return(valuation(c, 2))); while (v % 2^(j+1) == 0, j++); j };
census(X) = {
  my(cnt = 0, tot = 0, h1 = 0, found = List());
  forprime (p = 7, X,
    if (p % 8 != 7, next);
    my(L = nflist("S3", p, 1));
    for (i = 1, #L,
      my(f = L[i], nf = nfinit(f), D = idealprimedec(nf, 2));
      if (#D != 3, next);
      my(K = bnfinit(nf, 1), cyc = K.cyc, ev = [j | j <- [1..#cyc], cyc[j] % 2 == 0]);
      tot++;
      if (#ev != 1, next);
      h1++;
      my(j = ev[1], c2 = 2^valuation(cyc[j], 2));
      if (c2 < 4, next);
      my(e = vector(3, k, bnfisprincipal(K, D[k], 0)[j]));
      my(odd = cyc[j] / c2, w = vector(3, k, (e[k] * odd) % c2));
      if (vecmax(vector(3, k, w[k] % 2)) == 0,
        cnt++;
        listput(found, f);
        print([p, f, K.no, cyc, c2, w, vector(3, k, depth(w[k], c2))]))));
  print("fields with 2 split: ", tot, "  h=1: ", h1, "  open row: ", cnt);
  for (i = 1, #found, my(K = bnfinit(found[i], 1)); print("certified ", found[i], ": ", bnfcertify(K), " ", K.cyc));
}
census(200000);
