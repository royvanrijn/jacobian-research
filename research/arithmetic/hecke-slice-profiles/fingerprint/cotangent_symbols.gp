default(parisize, 200000000);
default(colors, "no");
\\ Residue symbols that describe the cotangent space of the anemic Hecke algebra of a factor with image S_3.
\\
\\ Environment: BLOCK_LEVELS, a PARI vector of odd squarefree levels such as "[431,2071]", and SYMBOL_BOUND, a bound
\\ for the primes p (default 37).  For every level N and every cubic field F of discriminant D = N or -N, D = 1 mod 8,
\\ in which 2 splits completely, one JSON entry is printed.
\\
\\ The group X consists of the classes a in F^*/F^*2 whose valuation is even at every prime of F other than the
\\ unramified primes above the primes of N.  Its generators here are -1, the fundamental units, a generator of g^c for
\\ each cyclic factor <g> of even order c of the class group, and the primes l of N.  "generators" is their number and
\\ "selmer_dim" the number of those before the primes of N.
\\
\\ "rows" has one entry [p, type, bits] for each odd prime p <= SYMBOL_BOUND not dividing N.  The type is 1, 2 or 3:
\\ p splits completely in F, has a prime of degree 2, or is inert.  bits[i] is 1 when the i-th generator is not a
\\ square in the residue field of the prime of degree 2 or 3 above p, and 0 for type 1.
\\ "level_rows" has one entry [l, bits] for each prime l of N: bits[i] is 1 when the i-th generator, divided by an even
\\ power of a uniformiser, is not a square at the ramified prime above l.
\\ "split_rows" has one entry [p, [bits at P1, bits at P2, bits at P3], symbols of D] for each prime p of type 1, with
\\ the same symbols at the three primes of degree 1 above p.
\\ "two_adic" has, for each of the three primes above 2, the two vectors of twoadic below, and "real_signs" the signs of
\\ the generators at the real places.
\\ "disc_row" is the same for the element D at all these primes, in the order of rows and then level_rows; the note
\\ proves that it is zero.  "even_at_2" is 1 when every generator has even valuation at the three primes above 2.
selbasis(bnf) =
{
  my(v = List(), c = bnf.cyc, g = bnf.gen, t);
  listput(v, Mod(-1, bnf.pol));
  for(i = 1, #bnf.fu, listput(v, bnf.fu[i]));
  for(i = 1, #c, if(c[i] % 2 == 0,
    t = bnfisprincipal(bnf, idealpow(bnf, g[i], c[i]), 3);
    if(t[1] != 0, error("not principal"));
    listput(v, nfbasistoalg(bnf, t[2]))));
  Vec(v);
}
\\ 1 when a, of even valuation at P, is a non-square in the residue field after an even power of a uniformiser is removed
symbol(nf, a, P) =
{
  my(w, y);
  w = nfeltval(nf, a, P, &y);
  if(w % 2, error("odd valuation"));
  !issquare(nfmodpr(nf, y, nfmodprinit(nf, P)));
}
\\ for each of the three roots of pol in Q_2: [e, g] with e[i] = 1 when the i-th generator, divided by an even power
\\ of 2, is 3 modulo 4 there, and g[i] = 1 when it is 3 or 5 modulo 8
twoadic(pol, B) =
{
  my(R = polrootspadic(pol, 2, 60), z, w, u);
  vector(3, j, my(e = vector(#B), g = vector(#B));
    for(i = 1, #B,
      z = subst(lift(B[i]), variable(pol), R[j]); w = valuation(z, 2);
      if(w % 2, error("odd valuation at 2"));
      u = truncate(z / 2^w) % 8;
      e[i] = (u % 4 == 3); g[i] = (u == 3 || u == 5));
    [e, g]);
}
\\ for each real root of pol: s[i] = 1 when the i-th generator is negative there
realsigns(pol, B) =
{
  my(R = polrootsreal(pol));
  vector(#R, j, vector(#B, i, subst(lift(B[i]), variable(pol), R[j]) < 0));
}
entry(pol, N, D, bound) =
{
  my(bnf = bnfinit(pol, 1), B = selbasis(bnf), ns = #B, f = factor(N)[, 1], rows = List(), lrows = List(), drow = List());
  my(P, t, Q, P2, even = 1, dd = Mod(D, pol), srows = List());
  for(i = 1, #f, B = concat(B, [Mod(f[i], pol)]));
  P2 = idealprimedec(bnf, 2);
  if(#P2 != 3, error("2 does not split completely"));
  for(i = 1, #B, for(j = 1, 3, if(nfeltval(bnf, B[i], P2[j]) % 2, even = 0)));
  forprime(p = 3, bound,
    if(N % p,
      P = idealprimedec(bnf, p);
      t = if(#P == 3, 1, #P == 2, 2, 3);
      if(t == 1,
        listput(rows, [p, 1, vector(#B, i, 0)]); listput(drow, 0);
        listput(srows, [p, vector(3, j, vector(#B, i, symbol(bnf, B[i], P[j]))), vector(3, j, symbol(bnf, dd, P[j]))]),
        Q = if(t == 2, select(q -> q.f == 2, P)[1], P[1]);
        listput(rows, [p, t, vector(#B, i, symbol(bnf, B[i], Q))]);
        listput(drow, symbol(bnf, dd, Q)))));
  for(i = 1, #f,
    P = select(q -> q.e == 2, idealprimedec(bnf, f[i]));
    if(#P != 1, error("ramification at a prime of the level"));
    listput(lrows, [f[i], vector(#B, j, symbol(bnf, B[j], P[1]))]);
    listput(drow, symbol(bnf, dd, P[1])));
  Str("{\"level\": ", N, ", \"disc\": ", D, ", \"polynomial\": \"", pol, "\", \"generators\": ", #B, ", \"selmer_dim\": ", ns,
      ", \"even_at_2\": ", even, ", \"rows\": ", Vec(rows), ", \"level_rows\": ", Vec(lrows), ", \"disc_row\": ", Vec(drow),
      ", \"split_rows\": ", Vec(srows), ", \"two_adic\": ", twoadic(pol, B), ", \"real_signs\": ", realsigns(pol, B), "}");
}
{
  lv = eval(getenv("BLOCK_LEVELS"));
  bound = if(getenv("SYMBOL_BOUND"), eval(getenv("SYMBOL_BOUND")), 37);
  print("{\"pari_version\": \"", version(), "\", \"levels\": ", lv, ", \"bound\": ", bound, ", \"fields\": [");
  first = 1;
  for(i = 1, #lv,
    N = lv[i];
    for(s = 0, 1,
      D = if(s, -N, N);
      if(D % 8 == 1,
        L = nflist("S3", N, if(D < 0, 1, 0));
        for(j = 1, #L,
          if(#polrootspadic(L[j], 2, 20) == 3,
            print(if(first, "", ","), entry(L[j], N, D, bound));
            first = 0)))));
  print("]}");
}
quit
