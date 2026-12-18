default(parisize, 200000000);
default(parisizemax, 4000000000);
default(colors, "no");
\\ Class-field fingerprint of the mod-2 Hecke factors with residual image S_3 in which 2 splits completely.
\\
\\ For every odd squarefree N in [FINGERPRINT_LO, FINGERPRINT_HI] and D = N or -N with D = 1 mod 8 and 3 | h(D),
\\ every cubic field F of discriminant D in which 2 splits completely gives one line
\\
\\     N;D;polynomial of F;description of k = Q(sqrt D);description of F
\\
\\ A description is [certified, class group, rows].  The rows are a basis of the 2-Selmer group
\\ {a in K^*/K^*2 : all valuations even}: -1, the fundamental units, and a generator of g^c for each cyclic
\\ factor <g> of even order c of the class group.  Each row is [at 2, signs, at N]:
\\   at 2:   for each embedding K -> Q_2, [u = 3 mod 4, u = 3 or 5 mod 8] for the unit part u;
\\   signs:  for each real place, 1 if negative;
\\   at N:   for each prime P above l | N, [l, e(P), f(P), 1 if a non-square unit at P] (-1 if f(P) > 1).
\\ "certified" is 1 when bnfcertify succeeded, so that the class group and units do not depend on GRH.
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
local2(pol, a) =
{
  my(r = polrootspadic(pol, 2, 60), out = List(), z, w, u);
  if(#r != poldegree(pol), error("2 does not split completely"));
  for(i = 1, #r,
    z = subst(lift(a), variable(pol), r[i]);
    w = valuation(z, 2);
    if(w % 2, error("odd valuation at 2"));
    u = truncate(z / 2^w) % 8;
    listput(out, [u % 4 == 3, u == 3 || u == 5]));
  Vec(out);
}
localN(bnf, a, N) =
{
  my(out = List(), f = factor(N)[, 1], P, w, b, r);
  for(i = 1, #f,
    P = idealprimedec(bnf, f[i]);
    for(j = 1, #P,
      w = nfeltval(bnf, a, P[j]);
      if(w % 2, error("odd valuation"));
      \\ l has valuation e(P) at P, so a / l^(w / e(P)) is a unit at P when e(P) divides w
      if(w % P[j].e, error("valuation not divisible by the ramification index"));
      b = a / f[i]^(w / P[j].e);
      if(nfeltval(bnf, b, P[j]) != 0, error("normalisation"));
      r = nfmodpr(bnf, b, nfmodprinit(bnf, P[j]));
      listput(out, [f[i], P[j].e, P[j].f, if(P[j].f == 1, !issquare(r), -1)])));
  Vec(out);
}
describe(pol, N) =
{
  my(bnf = bnfinit(pol, 1), B = selbasis(bnf), rows = List(), cert);
  cert = iferr(bnfcertify(bnf), E, 0);
  for(i = 1, #B,
    listput(rows, [local2(pol, B[i]), apply(s -> s < 0, nfeltsign(bnf, B[i])), localN(bnf, B[i], N)]));
  [cert, bnf.cyc, Vec(rows)];
}
{
  lo = eval(getenv("FINGERPRINT_LO")); hi = eval(getenv("FINGERPRINT_HI"));
  print("pari;", version());
  print("range;", lo, ";", hi);
  forstep(N = lo + (lo % 2 == 0), hi, 2,
    if(issquarefree(N),
      for(s = 0, 1,
        D = if(s, -N, N);
        if(D % 8 == 1 && quadclassunit(D).no % 3 == 0,
          L = nflist("S3", N, if(D < 0, 1, 0));
          for(j = 1, #L,
            if(#polrootspadic(L[j], 2, 20) == 3,
              print(N, ";", D, ";", L[j], ";", describe(x^2 - x - (D - 1) / 4, N), ";", describe(L[j], N))))))));
  print("done");
}
quit
