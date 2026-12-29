\\ watkins_raises_survey.gp
\\ Watkins's inequality at transvection raises: the Selmer bound and the congruence bound on actual curves.
\\ Usage, from this directory:
\\   nice -n 19 gp -q watkins_raises_survey.gp < /dev/null 2>&1 | grep -v Warning > ../data/watkins_raises_survey.txt
\\ Scope (HECKE_WATKINS_TRANSVECTION_RAISES.md): E/Q of odd squarefree conductor N, Gal(Q(E[2])/Q) = S3,
\\ cubic 2-division field K of odd discriminant (so E is ordinary at 2 and E[2] is unramified at 2).
\\ For p | N put n_p = v_p(Delta_min). If n_p is even, E[2] is unramified at p and Frobenius is a
\\ transvection (p = P1*P2 in K, a prime of Q) or trivial (p splits completely, a prime of R).
\\   t = #Q, r = #R, B = sum_{q in Q} (1 + v2(n_q)), s = r1 + r2 + dim Cl(K)[2].
\\ Predictions, fixed before the runs of this script:
\\   P1 (descent, proved in the note):          sel2(E) <= s - 1 + t + 2r.
\\   P2 (exact pairs of Theorem C, with ARS):   v2(m_E) >= B >= 2t.
\\   P3 (Watkins in Selmer form):               sel2(E) <= v2(m_E); this follows from P1 and P2 when B >= s - 1 + t + 2r.
\\   P4 (431 family with r = 0, type three):    v2(m_E) >= B + 1 >= 2t + 1 and sel2(E) <= t + 1.
\\ An observation, not a prediction: an exploratory run over a smaller box (123 curves) showed
\\   O5: v2(m_E) - B >= k, the number of bad primes with n_p odd.
\\ It was added to this script after that run and after a first run of this script without it.
\\ Prediction P6, added on 24 December 2026 together with the last entry of each row (the sign of disc K)
\\ and with Part 3. It is the theorem "The base primes" of the note:
\\   P6: v2(m_E) - B >= k if disc K < 0, and v2(m_E) - B >= k + 1 if disc K > 0.
\\ For disc K < 0 this is O5, already observed. For disc K > 0 it was not known, with one exception: a scratch
\\ computation before this rerun showed that the rows printed by the earlier run (in Part 1 these include every
\\ class with v2(m) - B <= 1) all have disc K < 0. So for k = 1 in Part 1 the real case of P6 was known not to
\\ fail. Real classes with k >= 2, and all of Part 3, were not looked at before P6 was written.
\\ Part 1: reduced minimal models in a coefficient box, one curve per isogeny class, t >= 1.
\\ Part 2: curves y^2 = minpoly(alpha) for alpha in the cubic field of discriminant -431, minimal twist.
\\ Part 3: the box of Part 1, t = r = 0 (conductor |disc K|), N <= NMAX0; only v2(ellmoddegree) is computed.
\\ ellmoddegree returns m/c^2 for the Manin constant c, so its valuation is a lower bound for v2(m).
default(parisize, "4G");
print(version());
NMAX0 = 20000; NMAX1 = 60000; NMAX2 = 400000; NMAX3 = 1500000;
seen = Map(); seen3 = Map(); rows3 = List();
nP1 = 0; nP2 = 0; nP3 = 0; nO5 = 0; tot = 0; cover0 = 0; cover1 = 0; mism = 0;
nP6 = 0; nreal = 0; cover2 = 0; tab2 = Map();
tab = Map();
\\ data of one curve: [N, model, primes [p, n_p, type], t, r, s, B, sel2, v2(m), rank bounds, sign of disc K], or 0 if out of scope
dat(E, tmin, nmax1, nmax2) = {
  my(N = ellglobalred(E)[1], f2, K, fa, D, t = 0, r = 0, B = 0, s, sel, er, vm, typ = List(), key);
  if (N % 2 == 0 || N > nmax2 || !issquarefree(N), return(0));
  key = concat([N], vector(8, i, ellap(E, prime(i + 10))));
  if (mapisdefined(seen, key), return(0)); mapput(seen, key, 1);
  f2 = elldivpol(E, 2);
  if (!polisirreducible(f2) || issquare(poldisc(f2)), return(0));
  K = bnfinit(polredbest(f2), 1);
  if (K.disc % 2 == 0, return(0));
  if (ellap(E, 2) % 2 == 0, error("supersingular with unramified 2-torsion"));
  D = E.disc; fa = factor(N)[,1];
  for (i = 1, #fa,
    my(p = fa[i], e = valuation(D, p), pd);
    if (e % 2, listput(typ, [p, e, "ram"]); next);
    pd = idealprimedec(K, p);
    if (vecmax(vector(#pd, j, pd[j].e)) > 1, error("ramified with even valuation at ", p));
    if (#pd == 2, t++; B += 1 + valuation(e, 2); listput(typ, [p, e, "Q"]),
        #pd == 3, r++; listput(typ, [p, e, "R"]),
        error("inert bad prime ", p)));
  if (t < tmin || (t == 1 && N > nmax1), return(0));
  if (!bnfcertify(K), error("bnfcertify"));
  s = K.r1 + K.r2 + #select(x -> x % 2 == 0, K.cyc);
  sel = #ell2cover(E); er = ellrank(E);
  if (sel != er[2] + er[3], mism++);
  vm = valuation(ellmoddegree(E), 2);
  [N, E[1..5], Vec(typ), t, r, s, B, sel, vm, er[1..2], sign(K.disc)]};
\\ Part 3: [N, model, sign of disc K, k, v2(m)] if every bad prime ramifies in K, else 0
dat0(E, nmax) = {
  my(N = ellglobalred(E)[1], f2, D, key);
  if (N % 2 == 0 || N > nmax || !issquarefree(N), return(0));
  f2 = elldivpol(E, 2);
  if (!polisirreducible(f2) || issquare(poldisc(f2)), return(0));
  D = nfdisc(f2);
  if (D % 2 == 0 || abs(D) != N, return(0));
  key = concat([N], vector(8, i, ellap(E, prime(i + 10))));
  if (mapisdefined(seen3, key), return(0)); mapput(seen3, key, 1);
  [N, E[1..5], sign(D), omega(N), valuation(ellmoddegree(E), 2)]};
tally(R) = {
  my(t = R[4], r = R[5], s = R[6], B = R[7], sel = R[8], vm = R[9], bound = s - 1 + t + 2*r, k, v, kk, sg = R[11]);
  tot++;
  if (sel > bound, nP1++; print("P1 FAILS ", R));
  if (vm < B, nP2++; print("P2 FAILS ", R));
  if (sel > vm, nP3++; print("P3 FAILS ", R));
  if (B >= bound, cover0++); if (B + 1 >= bound, cover1++);
  if (vm - B < #R[3] - t - r, nO5++; print("O5 FAILS ", R));
  kk = #R[3] - t - r; if (sg > 0, nreal++);
  if (vm - B < kk + (sg > 0), nP6++; print("P6 FAILS ", R));
  if (B + kk + (sg > 0) >= bound, cover2++);
  v = if (mapisdefined(tab2, [sg, kk]), mapget(tab2, [sg, kk]), [0, 100]);
  mapput(tab2, [sg, kk], [v[1] + 1, min(v[2], vm - B)]);
  k = [t, r, #R[3] - t - r, s];
  v = if (mapisdefined(tab, k), mapget(tab, k), [0, 100, 0, 0, 0]);
  mapput(tab, k, [v[1] + 1, min(v[2], vm - B), max(v[3], sel), v[4] + (sel == bound), v[5] + (B >= bound)])};
report(name) = {
  print(name, ": ", tot, " curves; P1 fails ", nP1, ", P2 fails ", nP2, ", P3 fails ", nP3,
        "; ell2cover and ellrank disagree on sel2 at ", mism);
  print("  the bound B alone gives 2^sel2 | m_E (B >= s-1+t+2r) at ", cover0, "; B+1 does at ", cover1);
  print("  O5 (v2(m) - B >= k) fails at ", nO5);
  print("  [t, r, k, s]: curves, min(v2(m)-B), max sel2, curves with sel2 = s-1+t+2r, curves with B >= s-1+t+2r");
  my(ks = vecsort(Vec(tab)));
  for (i = 1, #ks, print("  ", ks[i], ": ", mapget(tab, ks[i])));
  print("  P6 (v2(m) - B >= k for disc K < 0, >= k+1 for disc K > 0) fails at ", nP6, "; classes with disc K > 0: ", nreal);
  print("  B + k (disc K < 0) or B + k + 1 (disc K > 0) is at least s-1+t+2r at ", cover2);
  print("  [sign of disc K, k]: classes, min(v2(m)-B)");
  ks = vecsort(Vec(tab2));
  for (i = 1, #ks, print("  ", ks[i], ": ", mapget(tab2, ks[i])))};
print("PART 1: coefficient box a1,a3 in {0,1}, a2 in {-1,0,1}, |a4| <= 40, |a6| <= 60; t >= 1; N <= ", NMAX1, " (t = 1), N <= ", NMAX2, " (t >= 2)");
print("rows: [N, model, [p, n_p, type], t, r, s, B, sel2, v2(ellmoddegree), rank bounds, sign of disc K]");
print("printed in Part 1: rows with t >= 2, sel2 >= 3, v2 - B <= 1, or disc K > 0");
{
forvec (v = [[0,1],[-1,1],[0,1],[-40,40],[-60,60]],
  my(E = ellinit(v), R);
  if (#E == 0 || E.disc == 0, next);
  E = ellminimalmodel(E);
  R = dat0(E, NMAX0); if (!(R === 0), listput(rows3, R));
  R = dat(E, 1, NMAX1, NMAX2);
  if (R === 0, next);
  if (R[4] >= 2 || R[8] >= 3 || R[9] - R[7] <= 1 || R[11] > 0, print(R));
  tally(R));
report("PART 1");
}
print("PART 2: the 431 family, alpha = b*w2 + c*w3 in the cubic field of discriminant -431, 0 <= b <= 40, |c| <= 40, N <= ", NMAX3);
{
my(E1 = ellinit([1,-1,1,-9,-8]), nf = nfinit(polredbest(elldivpol(E1, 2))), f4 = 0, sub = 0);
print("field ", nf.pol, ", discriminant ", nf.disc, ", integral basis ", nf.zk);
seen = Map(); tab = Map(); nP1 = 0; nP2 = 0; nP3 = 0; nO5 = 0; tot = 0; cover0 = 0; cover1 = 0; mism = 0;
nP6 = 0; nreal = 0; cover2 = 0; tab2 = Map();
for (b = 0, 40, for (c = -40, 40,
  if (gcd(b, c) != 1 || (b == 0 && c < 0), next);
  my(f = minpoly(nfbasistoalg(nf, [0, b, c]~)), E, R);
  E = ellinit([0, polcoef(f, 2), 0, polcoef(f, 1), polcoef(f, 0)]);
  E = ellminimalmodel(ellinit(elltwist(E, ellminimaltwist(E, 1))));
  if (ellglobalred(E)[1] % 431, next);
  R = dat(E, 0, NMAX3, NMAX3);
  if (R === 0, next);
  print(R);
  tally(R);
  if (R[5] == 0, sub++; if (R[9] < R[7] + 1 || R[8] > R[4] + 1, f4++; print("P4 FAILS ", R)))));
report("PART 2");
print("  P4 on the ", sub, " curves with r = 0: fails ", f4);
}
print("PART 3: the box of Part 1, every bad prime ramified in K (t = r = 0, conductor |disc K|), N <= ", NMAX0);
print("rows: [N, model, sign of disc K, k, v2(ellmoddegree)]; printed: rows with disc K > 0 and rows with v2 = k");
{
my(f6 = 0, t3 = Map(), ks, v, R);
for (i = 1, #rows3,
  R = rows3[i];
  if (R[3] > 0 || R[5] <= R[4], print(R));
  if (R[5] < R[4] + (R[3] > 0), f6++; print("P6 FAILS ", R));
  v = if (mapisdefined(t3, [R[3], R[4]]), mapget(t3, [R[3], R[4]]), [0, 100]);
  mapput(t3, [R[3], R[4]], [v[1] + 1, min(v[2], R[5])]));
print("PART 3: ", #rows3, " curves; P6 fails ", f6);
print("  [sign of disc K, k]: classes, min v2(m)");
ks = vecsort(Vec(t3));
for (i = 1, #ks, print("  ", ks[i], ": ", mapget(t3, ks[i])));
}
