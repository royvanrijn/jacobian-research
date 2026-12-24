\\ watkins_scalar_survey.gp
\\ Elliptic curves of odd prime conductor N with E[2](Q)=0 and E[2] contained in E(Q_2)
\\ (the scalar-at-2 regime), one curve per isogeny class, from reduced minimal models with
\\ a1,a3 in {0,1}, a2 in {-1,0,1}, |a4|,|a6| <= 40 and N <= 300000, processed by increasing N
\\ within a wall-clock budget.
\\
\\ Predictions fixed before the first run (K = cubic field of E[2], h2 = dim Cl(K)[2],
\\ s = dim Sel2(K3) = r1 + r2 + h2):
\\  P1 (2-descent):  sel2(E) <= s - 1.
\\  P2 (2-parity):   sel2(E) = (1 - rootno)/2 mod 2.
\\  P3 (conditional on e(A) = 1 + s and Wiles defect <= 2):  v2(m_E) >= s - 1.
\\ Columns: N, model, sign of disc K, h2, s, root number, Fricke sign W=-a_N, sel2 (ell2cover),
\\ v2 of ellmoddegree, ellrank bounds, bnfcertify result.
\\ See research/arithmetic/HECKE_WATKINS_SCALAR_AT_TWO.md.  The retained output, PARI/GP 2.15.4, is
\\ ../data/watkins_scalar_survey.txt, made by
\\   nice -n 19 gp -q watkins_scalar_survey.gp < /dev/null 2>&1 | grep -v Warning
\\ The wall-clock budget was not reached in that run ("stopped on budget: 0").
default(parisize, "1G");
print(version());
A = 40; Bm = 40; Nmax = 300000; budget = 300000;  \\ ms
cand = List();
{
for (a1 = 0, 1, for (a2 = -1, 1, for (a3 = 0, 1, for (a4 = -A, A, for (a6 = -Bm, Bm,
  my(E = ellinit([a1,a2,a3,a4,a6]), D, k, p);
  if (E == [], next);
  D = abs(E.disc);
  if (D % 2 == 0, next);
  k = ispower(D, , &p); if (!k, p = D);
  if (p > Nmax || !isprime(p), next);
  listput(cand, [p, [a1,a2,a3,a4,a6]]))))));
}
cand = vecsort(Vec(cand), 1);
print(#cand, " models with |disc| an odd prime power <= ", Nmax);
seen = Map(); out = List(); t0 = getwalltime(); stopped = 0;
{
for (i = 1, #cand,
  if (getwalltime() - t0 > budget, stopped = 1; break);
  my(N = cand[i][1], a = cand[i][2], E = ellinit(a), gr = ellglobalred(E), T, key, K, h2, s, rn, sel, md, v, rk, cert);
  if (gr[1] != N || gr[2] != [1,0,0,0], next);
  T = 'X^3 + E.b2*'X^2 + 8*E.b4*'X + 16*E.b6;
  if (!polisirreducible(T), next);
  if (#polrootspadic(T, 2, 10) != 3, next);
  key = [N, vector(12, j, ellap(E, prime(j + 1)))];
  if (mapisdefined(seen, key), next);
  mapput(seen, key, 1);
  K = bnfinit(T, 1);
  cert = bnfcertify(K);
  h2 = #select(c -> c % 2 == 0, K.cyc);
  s = K.r1 + K.r2 + h2;
  rn = ellrootno(E);
  sel = #ell2cover(E);
  md = ellmoddegree(E); v = valuation(md, 2);
  rk = ellrank(E)[1..2];
  listput(out, [N, a, sign(nfdisc(T)), h2, s, rn, -ellap(E, N), sel, v, rk, cert]);
  print(out[#out]));
}
{
print("stopped on budget: ", stopped, "   classes: ", #out, "   all fields certified: ", #select(r -> r[11] != 1, out) == 0);
print("P1 failures: ", #select(r -> r[8] > r[5] - 1, out));
print("P2 failures: ", #select(r -> (r[8] - (1 - r[6])/2) % 2 != 0, out));
print("P3 failures: ", #select(r -> r[9] < r[5] - 1, out));
print("odd m_E: ", #select(r -> r[9] == 0, out));
for (sg = -1, 1, if (sg, for (h = 0, 3,
  my(R = select(r -> r[3] == sg && r[4] == h, out));
  if (#R, print("D sign ", sg, ", h2 = ", h, ": classes ", #R,
     ", min v2(m)-(s-1) ", vecmin(apply(r -> r[9] - r[5] + 1, Vec(R))),
     ", equality v2(m)=s-1 in ", #select(r -> r[9] == r[5] - 1, R),
     ", sel2 = s-1 in ", #select(r -> r[8] == r[5] - 1, R),
     ", sel2 = v2(m) in ", #select(r -> r[8] == r[9], R))))));
}
