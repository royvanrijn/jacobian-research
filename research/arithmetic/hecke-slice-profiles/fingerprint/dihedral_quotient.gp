default(parisize, 200000000);
default(colors, "no");
\\ Class group data of k = Q(sqrt D), D < 0, for the dihedral quotient of a mod 2 Hecke factor with image S_3.
\\
\\ Environment: BLOCK_LEVELS, a PARI vector of odd squarefree levels, and SYMBOL_BOUND (default 37).  For every level
\\ N with D = -N = 1 mod 8 and every cubic field F of discriminant D in which 2 splits completely, one JSON entry:
\\   "class_group"  the cyclic factors c_i of Cl(k), with generators g_i (PARI's bnf.gen);
\\   "two_part"     the 2-parts of the c_i that are even; their product is "h2", the order of the 2-Sylow subgroup P;
\\   "rows"         one entry [p, kind, a, v] for p = 2, the odd primes p <= SYMBOL_BOUND prime to N and the primes
\\                  of N.  kind 0: p is inert in k (a and v are empty).  kind 1: p splits; kind 2: p ramifies.  For
\\                  a prime P of k above p, psi(P) = zeta_3^a and v is the component of the class of P in P, as
\\                  exponents of the g_i modulo the entries of two_part.
\\ psi is a cubic character of Cl(k) with psi(P) = 1 exactly when the prime below P splits completely in F; it is
\\ found by comparing all cubic characters with the splitting of the primes below 3000, and is unique up to inversion.
\\ [a, v] for the class of the prime ideal Q: psi(Q) = zeta_3^a for the character with exponents ch on the cyclic
\\ factors idx, and v the exponents modulo the 2-parts on the factors sel
classdata(bq, Q, ch, idx, sel, two) =
{
  my(ex = bnfisprincipal(bq, Q, 0));
  [sum(j = 1, #idx, ch[j] * ex[idx[j]]) % 3, vector(#sel, j, ex[sel[j]] % two[sel[j]])];
}
onerow(bq, N, D, p, ch, idx, sel, two) =
{
  my(kind = if(N % p == 0, 2, kronecker(D, p) == 1, 1, 0), c);
  if(kind == 0, return([p, 0, [], []]));
  c = classdata(bq, idealprimedec(bq, p)[1], ch, idx, sel, two);
  [p, kind, c[1], c[2]];
}
entry(pol, N, D, bound) =
{
  my(cub = nfinit(pol), bq = bnfinit('x^2 - 'x - (D - 1) / 4, 1), cyc, idx, two, sel, ch = 0, good, ex, rows = List(), f);
  cyc = bq.cyc;
  idx = select(i -> cyc[i] % 3 == 0, [1..#cyc]);
  two = vector(#cyc, i, 2^valuation(cyc[i], 2));
  sel = select(i -> two[i] > 1, [1..#cyc]);
  forvec(v = vector(#idx, i, [0, 2]),
    if(vecmax(v) > 0 && ch === 0,
      good = 1;
      forprime(p = 3, 3000,
        if(N % p && kronecker(D, p) == 1,
          ex = bnfisprincipal(bq, idealprimedec(bq, p)[1], 0);
          if((sum(j = 1, #idx, v[j] * ex[idx[j]]) % 3 == 0) != (#idealprimedec(cub, p) == 3), good = 0; break)));
      if(good, ch = vector(#idx, j, v[j]))));
  if(ch === 0, error("no cubic character found"));
  listput(rows, onerow(bq, N, D, 2, ch, idx, sel, two));
  forprime(p = 3, bound, if(N % p, listput(rows, onerow(bq, N, D, p, ch, idx, sel, two))));
  f = factor(N)[, 1];
  for(i = 1, #f, listput(rows, onerow(bq, N, D, f[i], ch, idx, sel, two)));
  Str("{\"level\": ", N, ", \"disc\": ", D, ", \"polynomial\": \"", pol, "\", \"class_group\": ", cyc, ", \"two_part\": ",
      vector(#sel, j, two[sel[j]]), ", \"h2\": ", prod(j = 1, #sel, two[sel[j]]), ", \"rows\": ", Vec(rows), "}");
}
{
  lv = eval(getenv("BLOCK_LEVELS"));
  bound = if(getenv("SYMBOL_BOUND"), eval(getenv("SYMBOL_BOUND")), 37);
  print("{\"pari_version\": \"", version(), "\", \"levels\": ", lv, ", \"bound\": ", bound, ", \"fields\": [");
  first = 1;
  for(i = 1, #lv,
    N = lv[i]; D = -N;
    if(D % 8 == 1,
      L = nflist("S3", N, 1);
      for(j = 1, #L,
        if(#polrootspadic(L[j], 2, 20) == 3,
          print(if(first, "", ","), entry(L[j], N, D, bound));
          first = 0))));
  print("]}");
}
quit
