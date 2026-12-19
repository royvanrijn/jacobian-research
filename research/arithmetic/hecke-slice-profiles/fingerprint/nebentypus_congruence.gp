default(parisize, 400000000);
default(colors, "no");
\\ Cusp forms of weight 2 and level N with trivial character and with the even quadratic character chi_d, modulo 2.
\\
\\ For each pair [N, d] of the list (N odd squarefree, d | N, d = 1 mod 4) one JSON entry with the dimensions of
\\ S_2(Gamma_0(N)) and S_2(N, chi_d), the field "etale" (N has a prime = 3 mod 4, or d = 1 mod 8: the hypothesis of the
\\ theorem on twist gradings for even characters) and the field "agree": the dimensions differ by 1 and
\\   charpoly(T_p | S_2(Gamma_0(N))) = (x - 1 - p) charpoly(T_p | S_2(N, chi_d))  modulo 2
\\ for every prime p <= 23 that does not divide N.  This compares semisimplifications only.
entry(N, d) =
{
  my(m0 = mfinit([N, 2], 1), m1 = mfinit([N, 2, d], 1), ok = 1, f = factor(N)[, 1], et);
  et = (d % 8 == 1) || #select(l -> l % 4 == 3, f);
  if(mfdim(m0) != mfdim(m1) + 1, ok = 0,
    forprime(p = 2, 23,
      if(N % p && (charpoly(mfheckemat(m0, p)) - charpoly(mfheckemat(m1, p)) * ('x - 1 - p)) * Mod(1, 2) != 0, ok = 0)));
  Str("{\"level\": ", N, ", \"d\": ", d, ", \"etale\": ", if(et, 1, 0), ", \"dim_trivial\": ", mfdim(m0),
      ", \"dim_character\": ", mfdim(m1), ", \"agree\": ", ok, "}");
}
{
  my(L = [[21, 21], [55, 5], [65, 5], [65, 13], [65, 65], [77, 77], [85, 5], [85, 17], [85, 85], [91, 13], [145, 5], [145, 29],
          [145, 145], [221, 13], [221, 17], [221, 221], [231, 21], [231, 33], [231, 77], [287, 41], [295, 5], [391, 17],
          [407, 37], [415, 5]]);
  print("{\"pari_version\": \"", version(), "\", \"prime_bound\": 23, \"pairs\": [");
  for(i = 1, #L, print(if(i > 1, ",", ""), entry(L[i][1], L[i][2])));
  print("]}");
}
quit
