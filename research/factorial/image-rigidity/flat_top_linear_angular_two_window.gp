\\ Exact checks for FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md.
\\
\\ Run from this directory:
\\     gp -q -s 3000000000 flat_top_linear_angular_two_window.gp > flat_top_linear_angular_two_window.txt
\\
\\ Notation.  n variables, S = x_1+...+x_n, f = S^D + c x_1 S^(D-2), M = m+n-1, q = (D-1)m+n,
\\     P_m(c) = sum_{k=0}^m binomial(M,k) (q)_k c^(m-k),      (q)_k the rising factorial,
\\     G(N,y)(c) = sum_{k=0}^N binomial(N,k) (y)_k c^(N-k).
\\ A window prime of (n,D,m) is a prime p > m+max(n,D-1) such that the least j >= 0 with
\\ p | q+j satisfies D-1 <= j <= m.
\\
\\ What was known before the first run of this file (25 December 2026).  Scratch runs had shown the
\\ identities of Parts A and C, the reduction of Part B for n <= 4, D <= 7, m <= 90, the factorisation
\\ of the resultants of Part D, the inequality of Part E and the exception lists of Part F.  They are
\\ not predictions.  Predictions written before the first run:
\\   P1 (high confidence).  Part B holds in the wider range n <= 5, D <= 10, m <= 60, and every unit
\\       gcd found there has degree at most one.
\\   P2 (high confidence).  For D = 2 and D = 3 and n <= 12 the orders m <= 300 without a prime in
\\       [q+D-1, q+m] are all smaller than n+10.
\\   P3 (high confidence).  In Part G the first trial prime 1000003 certifies every order.
\\   P4 (moderate confidence).  Part Z2 finds a prime outside the window at which the unit gcd does
\\       not divide the reduction of b, so the hypothesis on the prime is not vacuous.
\\
\\ Added after an internal second reading (same day): both residual polynomials are tested in B1,
\\ check B3, the degrees, leading coefficients and sign test in D1, and Part I.  The facts of B3 and
\\ of the sign test were reported by that reading before they were run here; they are replays.
\\ Prediction written before Part I was run in a scratch file: every root of P_m has negative real
\\ part (two variables; held for D <= 12, m <= 60) and every root of b has positive real part (wrong
\\ from D = 6 on).
\\
\\ Part J was added later the same day for the section on the recurrence in the top degree.  The
\\ recurrence and the Casoratian of J1 were derived by hand and confirmed in a scratch run before
\\ they were run here (a first version with the index off by one failed that scratch run).
\\ Prediction written before J2 was run (high confidence): wherever b_r and gamma~_r have a common
\\ root, the inequality (*) fails at every prime dividing q+M.  It held.
\\
\\ Part K was added later the same day for the section on the shifted factors.  The closed form of
\\ K1 was guessed from the coefficients for r <= 8 in a scratch run and then proved by induction;
\\ the statement of K3 was found from a scratch factorisation of the resultant on the lines
\\ sigma = -i and then proved.  K1 to K3 had run in scratch before they were run here, so they are
\\ replays and not tests of predictions.
\\
\\ Part L was added later again for the section on exponent bounds.  The bound was proposed by the
\\ repository owner; L1 and L3 had run in scratch before they were run here.  No prediction was
\\ written before those scratch runs.  L2 and L4 were first run here.
\\
\\ Parts M and N were added later again, still on 25 December 2026.  The product bound was proposed
\\ by the repository owner.  M2 had run in scratch before it was run here, with no prediction
\\ written before that scratch run; M1 was first run here.  Predictions written to a file before
\\ the scratch run of M3, for 24 <= D <= 120: the order m = 1 meets every divisor condition exactly
\\ when 2D+1 is composite; m = 2 meets them only if 3D-1, 3D+1, 3D+2 are D-smooth, and it does at
\\ D = 96; no order D/2 <= m <= 2D meets them.  They held in that scratch run.  The first D at
\\ which m = 2 meets them is 51, which a search by hand had missed.  For N2 the exact counts had
\\ run in scratch for D = 13..16 with a larger table; the blocks were first run here.
\\ M4 was first run here.  An internal second reading of Parts M and N found that the first label
\\ of M3 overlooked the prime D at the shift D-3; the label was corrected and a check added.
\\
\\ Part O was added later again, still on 25 December 2026.  The repository owner proposed to study
\\ the resultant of P_m and P_(m+1) as a polynomial in D-2, and reported positive coefficients for
\\ m <= 15 and a failure in D-1 at m = 8; a scratch run with the symbolic resultant reproduced this.
\\ Predictions written to a file before the orders 16 to 26 were computed in scratch: a root of the
\\ resultant with positive real part in D-2 appears at m = 16 or 17 (wrong: the largest real parts
\\ are -0.015 and -0.011); the coefficients in D-2 stop being all positive at some order between 17
\\ and 26, held with even odds (it happens at m = 25); no real root D >= 1 up to the order 26
\\ (held).  O1 to O4 had run in scratch before they were run here.
\\
\\ Part P was added later again, still on 25 December 2026.  The repository owner proposed to exclude
\\ integer zeros of the resultant by congruences after removing the factor D, reported for m <= 15
\\ the least primes at which the cofactor has no root in the residue field, pointed to a theorem on
\\ primes in short intervals, and observed that the count of primes inside the interval fails at
\\ D = 40, m = 1760.  The lowest term at D = 0 was derived by hand.  Predictions written to a file
\\ before the scratch runs: the least primes for m <= 15, found without a resultant, are the owner's
\\ (held); the lowest term is +-E D^n (held); for every 4 <= m <= 100 the least prime is below m^2
\\ (wrong at m = 6 and m = 7, held at the other 95 orders); of the primes above m^2+1 a proportion
\\ between 0.25 and 0.50 qualifies (held: 291 of 720); 151 primes at D = 40, m = 1760 (held); the
\\ cofactor of D^2 is irreducible for m <= 12 (held); the integers R(1) are not smooth (held).  No
\\ prediction was written before the product of all window primes was computed in scratch.  P1 to P6
\\ ran in a test harness before they were run here; its first run failed in P4 and P6 through two
\\ errors of the script (a gcd compared without being made monic, a closure that took the rest of a
\\ block as its body).
\\
\\ Part Q was added later again, still on 25 December 2026.  The repository owner stated the lemma on
\\ the roots near a circle with its proof (hypothesis D >= 128(m+1), constants 20, 30, 60) and asked
\\ for it to be checked.  It was checked by hand first; a scratch run then confirmed the intermediate
\\ bounds.  No prediction was written before the scratch runs of Part Q.  The inequality of Q3 was
\\ first seen to hold for D >= 3 at the orders up to 30 and at a few larger ones; it then failed at
\\ real D between 2 and 3 at larger orders, a saddle-point estimate made afterwards predicted a
\\ failure for D = 3 at large orders, and a run found one at m = 400.  Q1 to Q4 ran in a test harness
\\ before they were run here.  Q1 and Q3 are in floating point; the maxima printed in Q1 are rounded up
\\ to three decimals.  No statement of the note rests on Part Q.
\\
\\ Part R was added later again, still on 25 December 2026.  The repository owner stated that every
\\ root of P_m in two variables lies in the disc |c| <= 2Dm+4, with a proof by the tridiagonal matrix
\\ of the Laguerre recurrence, and proposed to use it in the estimate for the product of primes.  The
\\ proof was checked by hand, and the bound for b on the disc and the function PHIR were derived by
\\ hand.  A scratch run then measured the last orders below the bounds, and the constants 6 and 4 of
\\ the proposition were chosen after a scratch evaluation of PHIR.  No prediction was written before
\\ these runs.  R1 to R4 ran in a test harness before they were run here.  The root checks of R1 and
\\ the values of PHIR in R3 are in floating point.  No statement of the note rests on Part R.
\\
\\ Part S was added later again, still on 25 December 2026.  The repository owner proposed to compare
\\ the radial errors of the root circles of two consecutive orders, which have the same leading term:
\\ first for the orders up to a multiple of D, then with explicit estimates for D >= 10000 at every
\\ order, by the logarithm of a determinant as a series in traces and a trace-norm bound for the
\\ change of the traces from one order to the next.  The argument was checked by hand and written out
\\ with the tridiagonal matrix of Part R.  The chain of constants was revised after scratch runs: first
\\ with the norm of the matrix alone, then with Schur's inequality and the exact first two
\\ coefficients.  No prediction was written before these runs.  S1 to S5 ran in a test harness before
\\ they were run here.  S2 and S3 are in floating point.  S4 evaluates the number X of the
\\ proposition of the note at the three pairs of its statement twice: in exact rational arithmetic
\\ with every intermediate result rounded up, which gives upper bounds because each number of the
\\ chain is a non-decreasing function of the earlier ones, and in floating point.  The monotony of X
\\ and the least D with X < 1 in S4 are in floating point.  The exact evaluation was added after the
\\ first run of Part S.  An internal second reading then pointed out that X is already below 1 at
\\ D = 63, n = 200; the pairs of S4 were changed from (110, 4), (66, 30), (64, 200) to (105, 4),
\\ (65, 30), (63, 200), the least integers D with X < 1 at these orders, and the script was run
\\ again.  The note says what rests on S4.
\\
\\ Part T was added later again, still on 25 December 2026.  The repository owner passed on a proposal
\\ of another agent for the top degrees 24 to 99 at the orders from 200 on: exact polynomials in the
\\ order for the traces of the powers of the integer matrix n D A_n, bounds for the coefficients of the
\\ logarithm from them, an annulus from the theorem of Rouche, and a comparison of the two orders by a
\\ derivative along a chord, with eight sums for D = 24 and for the group 25 <= D <= 99 that were to be
\\ computed again.  Each step was checked by hand and is written out in the note.  Part T computes the
\\ trace polynomials and the sums with code written for this file; the traces come from the series of
\\ det(1 - s W), and T1 compares them with matrix powers.  T5 and T6 are the numbers of the proposal.
\\ T8 is the certificate that the note uses: each D by itself, with the tails from the lemmas of the
\\ note.  A scratch version of T1 to T8 ran before this part was written, and its first run gave the
\\ sixteen sums of the proposal to all six decimals.  The numbers to be reproduced were those of the
\\ proposal; no other prediction was written.  T1 to T10 ran in a test harness before they were run
\\ here.  T9 is in floating point.  The note says what rests on Part T.
\\
\\ A finite computation proves nothing beyond its range.  The note says which statements rest on
\\ which part of this file.

c; y; nn; m;
FAIL = 0;
report(name, tot, bad) = { FAIL += bad; print(name, ": ", tot, " cases, ", bad, " failures"); };

LG(N, yy) = sum(k = 0, N, binomial(N, k) * prod(i = 0, k - 1, yy + i) * c^(N - k));
ABk(N, yy, K) = { my(A = vector(K), B = vector(K), s = yy + N);
  A[1] = 0; B[1] = 1; A[2] = -N; B[2] = c + s - 1;
  for (k = 1, K - 2,
    A[k + 2] = (c + s - 1 - k)*A[k + 1] - (N - k)*c*A[k];
    B[k + 2] = (c + s - 1 - k)*B[k + 1] - (N - k)*c*B[k]);
  [A, B] };
alb(N, yy, r) = { my(v = ABk(N, yy, r + 1)); [c*v[1][r] - v[1][r + 1], c*v[2][r] - v[2][r + 1]] };
RMAX = 9;
ALB = vector(RMAX, r, alb(nn, y, r));
\\ a(c), b(c): alpha_r, beta_r at N = -q, y = -M  (r = D-1)
aform(D, q, M) = subst(subst(ALB[D - 1][1], nn, -q), y, -M);
bform(D, q, M) = subst(subst(ALB[D - 1][2], nn, -q), y, -M);
PN(n, D, mm) = { my(q = (D - 1)*mm + n, r = 1, v = vector(mm + 1));
  v[1] = 1;
  for (k = 1, mm, r *= q + k - 1; v[k + 1] = binomial(mm + n - 1, k) * r);
  Pol(v, c) };
PM(n, D, mm, l) = { my(q = (D - 1)*mm + n, M = mm + n - 1, v = vector(mm + 1), a = Mod(1, l));
  v[1] = a;
  for (k = 1, mm, a = a * (M - k + 1) * (q + k - 1) / k; v[k + 1] = a);
  Pol(v, c) };
\\ number of trial primes used to find l with gcd(P_m, P_{m+1}) = 1 modulo l; 0 if none in 20 trials
cert(n, D, mm) = { my(l = 1000003, tr = 0, g);
  while (tr < 20, tr++;
    g = gcd(PM(n, D, mm, l), PM(n, D, mm + 1, l));
    if (poldegree(g) == 0, return(tr));
    l = nextprime(l + 1));
  0 };
winp(n, D, mm) = { my(q = (D - 1)*mm + n, L = List(), j);
  forprime (p = mm + max(n, D - 1) + 1, q + mm,
    j = (-q) % p;
    if (j >= D - 1 && j <= mm, listput(L, [p, j])));
  Vec(L) };
absm(P) = sum(i = 0, poldegree(P, m), abs(polcoef(P, i, m)) * m^i);
\\ unit part of gcd(P_m, P_{m+1}) modulo p
ugcd(P0, P1, p) = { my(g = gcd(Mod(P0, p), Mod(P1, p))); g / c^valuation(g, c) };

print("Part A.  Contiguity relations for G(N,y)");
{ my(bad = 0, tot = 0, g);
  for (N = 1, 12, g = LG(N, y); tot++;
    if (deriv(g, c) != N*LG(N - 1, y), bad++);
    if (g - LG(N, y - 1) != N*LG(N - 1, y), bad++);
    if (c*deriv(deriv(g, c), c) - (c + y + N - 1)*deriv(g, c) + N*g != 0, bad++));
  report("A1 derivative, parameter step and differential equation, N = 1..12", tot, bad); }
{ my(bad = 0, tot = 0, g, v, dk);
  for (N = 2, 12, g = LG(N, y); v = ABk(N, y, RMAX + 1); dk = g;
    for (k = 1, RMAX + 1, dk = deriv(dk, c); tot++;
      if (c^(k - 1)*dk != v[1][k]*g + v[2][k]*deriv(g, c), bad++)));
  report("A2 c^(k-1) G^(k) = A_k G + B_k G', k = 1..10, N = 2..12", tot, bad); }
{ my(bad = 0, tot = 0, g, ab);
  for (r = 1, RMAX, for (N = r, r + 6, g = LG(N, y); ab = alb(N, y, r); tot++;
    if (c^r * (N!/(N - r)!) * LG(N - r, y - 1) != ab[1]*g + ab[2]*deriv(g, c), bad++)));
  report("A3 c^r N(N-1)..(N-r+1) G(N-r,y-1) = alpha_r G + beta_r G', r = 1..9, N = r..r+6", tot, bad); }
{ my(bad = 0, tot = 0, be);
  tot++; if (ALB[1][2] != -(y + nn - 1), bad++);
  for (r = 2, RMAX, be = ALB[r][2]; tot++;
    if (poldegree(be, c) != r - 1, bad++);
    if (polcoef(be, r - 1, c) != 1 - y, bad++);
    if (subst(be, c, 0) != -prod(i = 1, r, y + nn - i), bad++));
  report("A4 beta_1 = -(y+N-1); beta_r has degree r-1, leading coefficient 1-y, beta_r(0) = -prod(y+N-i), r = 2..9", tot, bad); }

print("Part B.  Reduction at a window prime (Theorem 4)");
{ my(bad = 0, tot = 0, hist = vector(3), P0, P1, M, q, b, W, p, j, g0, g1, u, d, sq);
  for (n = 2, 5, for (D = 2, 10, for (mm = 1, 60,
    M = mm + n - 1; q = (D - 1)*mm + n; W = winp(n, D, mm);
    if (#W, P0 = PN(n, D, mm); P1 = PN(n, D, mm + 1); b = bform(D, q, M));
    for (i = 1, #W, p = W[i][1]; j = W[i][2]; tot++;
      g0 = LG(j, -M); g1 = LG(j - D + 1, -M - 1);
      if (Mod(P0, p) != c^(mm - j)*Mod(g0, p), bad++);
      if (Mod(P1, p) != c^(mm + D - j)*Mod(g1, p), bad++);
      if (Mod(subst(g0, c, 0), p) == 0 || Mod(subst(g1, c, 0), p) == 0, bad++);
      sq = gcd(Mod(g0, p), deriv(Mod(g0, p), c)); if (poldegree(sq) > 0, bad++);
      sq = gcd(Mod(g1, p), deriv(Mod(g1, p), c)); if (poldegree(sq) > 0, bad++);
      if (D == 2, if (Mod(b, p) == 0, bad++), if (Mod(polcoef(b, D - 2, c), p) == 0 || polcoef(b, D - 2, c) != mm + n, bad++));
      u = ugcd(P0, P1, p); d = poldegree(u);
      if (d > D - 2, bad++);
      if ((Mod(b, p) % u) != 0, bad++);
      hist[min(d, 2) + 1]++))));
  report("B1 reductions, simple roots, unit gcd divides b mod p, n = 2..5, D = 2..10, m = 1..60", tot, bad);
  print("   degree of the unit gcd over these prime cases: 0 in ", hist[1], ", 1 in ", hist[2], ", 2 or more in ", hist[3]); }
{ my(q, ex, tr, bad = 0, tot = 0, big = 0);
  for (D = 2, 3, for (n = 2, 12, ex = List();
    for (mm = 1, 300, q = (D - 1)*mm + n; tot++;
      if (nextprime(q + D - 1) > q + mm, listput(ex, mm)));
    for (i = 1, #ex, tr = cert(n, D, ex[i]); if (tr == 0, bad++); big = max(big, tr); if (ex[i] >= n + 10, bad++));
    print("   D=", D, " n=", n, ": orders m <= 300 without a prime in [q+D-1, q+m]: ", Vec(ex))));
  report("B2 a prime in [q+D-1, q+m] or a modular certificate, D = 2, 3, n = 2..12, m = 1..300", tot, bad);
  print("   largest number of trial primes used for these certificates: ", big); }
{ my(bad = 0, n = 8, D = 5, mm = 17, p = 29, q, M, W, u, b, isw = 0);
  q = (D - 1)*mm + n; M = mm + n - 1; W = winp(n, D, mm);
  for (i = 1, #W, if (W[i][1] == p, isw = 1));
  if (!isw, bad++);
  u = ugcd(PN(n, D, mm), PN(n, D, mm + 1), p); b = bform(D, q, M);
  if (poldegree(u) != 2, bad++);
  if ((Mod(b, p) % u) != 0, bad++);
  report("B3 a window prime at which the unit gcd has degree 2: n = 8, D = 5, m = 17, p = 29", 1, bad); }

print("Part C.  Exact identities");
{ my(bad = 0, tot = 0, al, be, H, sg);
  for (r = 1, 8, for (M = 1, 7, for (q = 1, 9, tot++;
    al = aform(r + 1, q, M); be = bform(r + 1, q, M); H = LG(M, q); sg = q + M;
    if ((-1)^r * prod(i = 0, r - 1, q + i) * LG(M + 1, q + r) != (c*al - sg*be)*H + c*be*deriv(H, c), bad++))));
  report("C1 (-1)^r (q)_r G(M+1,q+r) = (c a - sigma b) G(M,q) + c b G'(M,q), r = 1..8, M = 1..7, q = 1..9", tot, bad); }
{ my(bad = 0, tot = 0, M, q, sg, r, al, be, ga, K, P0, P1);
  for (D = 2, 10, for (mm = 1, 12, tot++;
    r = D - 1; M = mm + 1; q = (D - 1)*mm + 2; sg = q + M;
    al = aform(D, q, M); be = bform(D, q, M); K = prod(i = 0, M - 1, q + i);
    ga = (-1)^r * prod(i = 0, r, sg + i) - c*al + sg*be;
    if (subst(ga, c, 0) != 0, bad++);
    P0 = PN(2, D, mm); P1 = PN(2, D, mm + 1);
    if ((-1)^r * prod(i = 0, r - 1, q + i) * P1 != (c*al + (1 - sg)*be)*P0 + c*be*deriv(P0, c) - K*(ga/c), bad++)));
  report("C2 (-1)^r (q)_r P_(m+1) = (c a + (1-sigma) b) P_m + c b P_m' - K_m gamma~, n = 2, D = 2..10, m = 1..12", tot, bad); }

print("Part D.  The polynomials b and gamma~ are coprime at every order (two variables)");
BS = vector(10); GS = vector(10);
{ my(M = m + 1, q, sg, r, al, be, ga);
  for (D = 2, 10, r = D - 1; q = (D - 1)*m + 2; sg = q + M;
    al = aform(D, q, M); be = bform(D, q, M);
    ga = (-1)^r * prod(i = 0, r, sg + i) - c*al + sg*be;
    BS[D] = be; GS[D] = ga/c);
  print("   D=2: b = ", BS[2], ",  gamma~ = ", GS[2]);
  print("   D=3: b = ", BS[3], ",  gamma~ = ", GS[3]);
  print("   D=4: b = ", BS[4]);
  print("        gamma~ = ", GS[4]); }
{ my(bad = 0, tot = 0, R, rr, f, R1, sg);
  for (D = 3, 10, tot++;
    if (poldegree(BS[D], c) != D - 2 || poldegree(GS[D], c) != D - 3, bad++);
    if (polcoef(BS[D], D - 2, c) != m + 2, bad++);
    if (D >= 4 && polcoef(GS[D], D - 3, c) != (m + 1)*(m + 2), bad++);
    R = polresultant(BS[D], GS[D], c);
    if (R == 0, bad++);
    rr = nfroots(, R);
    if (#select(x -> x > 0 && denominator(x) == 1, rr), bad++);
    \\ second test, without nfroots: after m -> m+1 all coefficients have one sign, so no real root m >= 1
    R1 = subst(R, m, m + 1); sg = sign(polcoef(R1, 0, m));
    if (sg == 0, bad++);
    for (i = 0, poldegree(R1, m), if (sign(polcoef(R1, i, m)) != sg, bad++; break));
    f = factor(R);
    print("   D=", D, ": Res_c(b, gamma~) has degree ", poldegree(R, m), " in m; rational roots ", rr,
          "; degrees of its irreducible factors ", vector(#f~, i, poldegree(f[i, 1], m))));
  report("D1 Res_c(b, gamma~) is not zero and has no real root m >= 1; degrees and leading coefficients of b and gamma~; D = 3..10", tot, bad); }

print("Part E.  The size inequality (two variables)");
{ my(bad = 0, tot = 0, bh, rho, L, t, dl, v);
  for (D = 4, 10, tot++;
    bh = sum(k = 0, poldegree(BS[D], c), absm(polcoef(BS[D], k, c)));
    rho = (m + 1)*((D - 1)*m + 2); L = (D - 1)*m + D + 1; t = 3*D - 4;
    dl = subst(L^t - bh*rho^(D - 2), m, m + 1);
    for (i = 0, poldegree(dl, m), if (polcoef(dl, i, m) < 0, bad++; break));
    if (polcoef(dl, 0, m) <= 0, bad++);
    for (mm = 1, 40, v = subst(BS[D], m, mm);
      if (sum(k = 0, poldegree(v, c), abs(polcoef(v, k, c))) > subst(bh, m, mm), bad++)));
  report("E1 ((D-1)m+D+1)^(3D-4) > bhat(m) ((m+1) q_m)^(D-2) for all m >= 1; bhat(m) >= |b|_1 for m = 1..40; D = 4..10", tot, bad); }
{ my(bad = 0, tot = 0, v);
  for (n = 2, 4, for (D = 2, 10, for (mm = 2, 40, tot++;
    v = Vec(PN(n, D, mm));
    for (k = 2, mm, if (v[k + 1]*v[k - 1] >= v[k]^2, bad++; break));
    if (v[2] != (mm + n - 1)*((D - 1)*mm + n), bad++))));
  report("E2 the coefficient ratios a_(k+1)/a_k decrease and a_1 = M q, n = 2..4, D = 2..10, m = 2..40", tot, bad); }

print("Part F.  Number of primes in [q+D-1, q+m] (two variables, m < 25000)");
XMAX = 460002;
pc = vectorsmall(XMAX);
forprime (p = 2, XMAX, pc[p] = 1);
for (i = 2, XMAX, pc[i] += pc[i - 1]);
XL = vector(10, D, List());
{ my(cnt, t, mn);
  for (D = 4, 10, t = 3*D - 4; mn = 10^9;
    for (mm = 1, 24999, cnt = pc[D*mm + 2] - pc[(D - 1)*mm + D];
      if (cnt < t, listput(XL[D], mm));
      if (mm >= 20000, mn = min(mn, cnt)));
    print("   D=", D, ": orders m < 25000 with fewer than ", t, " primes: ", #XL[D], ", the largest is ", XL[D][#XL[D]],
          "; least count for 20000 <= m < 25000: ", mn)); }
{ my(bad = 0, tot = 0);
  for (D = 4, 10, tot++; if (XL[D][#XL[D]] > 250, bad++));
  report("F1 every order 250 < m < 25000 has at least 3D-4 primes in the window, D = 4..10", tot, bad);
  print("   numeric margins for the tail: exp(11) = ", precision(exp(11.), 9), " < 75000;  (3*25000-188)/(22 log(250002)) = ",
        precision((3*25000 - 188)/(22*log(250002.)), 9)); }

print("Part G.  Modular certificates of coprimality (two variables)");
{ my(bad = 0, tot = 0, big = 0, tr, P0);
  for (D = 2, 6, for (mm = 1, 12, tot++; P0 = PN(2, D, mm);
    if (PM(2, D, mm, 1000003) != Mod(P0, 1000003), bad++)));
  report("G0 the modular builder agrees with the exact polynomial, D = 2..6, m = 1..12", tot, bad);
  bad = 0; tot = 0;
  for (D = 2, 10, for (mm = 1, 250, tot++; tr = cert(2, D, mm); if (tr == 0, bad++); big = max(big, tr)));
  report("G1 a prime l with gcd(P_m, P_(m+1)) = 1 modulo l, D = 2..10, every m <= 250", tot, bad);
  print("   largest number of trial primes used: ", big); }

print("Part H.  The example at the prime two (D = 3, m = 23)");
{ my(bad = 0, s23, s24);
  s23 = Set(newtonpoly(PN(2, 3, 23), 2)); s24 = Set(newtonpoly(PN(2, 3, 24), 2));
  if (s23 != Set([15/16, 11/6, 2]), bad++);
  if (s24 != Set([7/8, 1, 16/15]), bad++);
  if (#setintersect(s23, s24), bad++);
  report("H1 2-adic root valuations 15/16, 11/6, 2 of P_23 and 7/8, 1, 16/15 of P_24, none shared", 1, bad); }

print("Part I.  Numerical experiment on root locations (two variables; floating point; used in no proof)");
{ my(np, nb, rt, q, M);
  default(realprecision, 60);
  for (D = 2, 10, np = 0; nb = 0;
    for (mm = 1, 60,
      rt = polroots(PN(2, D, mm)); np += #select(z -> real(z) >= 0, rt);
      if (D >= 3, q = (D - 1)*mm + 2; M = mm + 1; rt = polroots(bform(D, q, M));
        if (#select(z -> real(z) <= 0, rt), nb++)));
    print("   D=", D, ": roots of P_m with real part >= 0 over m <= 60: ", np,
          if (D >= 3, Str("; orders m <= 60 at which b has a root with real part <= 0: ", nb), "")));
  for (n = 3, 4, np = 0;
    for (mm = 1, 50, rt = polroots(PN(n, 3, mm)); if (#select(z -> real(z) >= 0, rt), np++));
    print("   n=", n, ", D=3: orders m <= 50 at which P_m has a root with real part >= 0: ", np)); }

print("Part J.  The recurrence in the shift r, the Casoratian and the prime-power criterion for gcd(b, gamma~) = 1");
\\ a_r, b_r for r = 0..R from the three-term recurrence; entries [r+1] hold index r
abrec(q, M, R) = { my(a = vector(R + 1), b = vector(R + 1), sg = q + M);
  a[1] = 1; b[1] = -1; a[2] = -q; b[2] = sg + 1;
  for (r = 1, R - 1,
    a[r + 2] = (c - sg - r - 1)*a[r + 1] + c*(q + r - 1)*a[r];
    b[r + 2] = (c - sg - r - 1)*b[r + 1] + c*(q + r - 1)*b[r]);
  [a, b] };
kapr(sg, r) = (-1)^r * prod(i = 0, r, sg + i);
norm1(P) = sum(i = 0, poldegree(P), abs(polcoef(P, i)));
\\ the inequality (*) of the note at the prime p for integers q, M and the shift r
star(q, M, r, p) = { my(sg = q + M);
  valuation(sg, p) > (r - 1)*valuation(prod(i = 1, r, sg + i), p) + (r - 1)*valuation(M + 1, p) + valuation(prod(i = 0, r - 2, q + i), p) };
qq; MM;
{ my(bad = 0, tot = 0, v = abrec(qq, MM, RMAX), a = v[1], b = v[2], sg = qq + MM, ga, r);
  for (r = 1, RMAX, tot++;
    if (a[r + 1] != subst(subst(ALB[r][1], nn, -qq), y, -MM) || b[r + 1] != subst(subst(ALB[r][2], nn, -qq), y, -MM), bad++);
    if (a[r + 1]*b[r] - a[r]*b[r + 1] != (-1)^r*(MM + 1)*prod(i = 0, r - 2, qq + i)*c^(r - 1), bad++);
    if (subst(b[r + 1], c, 0) != (-1)^(r + 1)*prod(i = 1, r, sg + i), bad++);
    if (subst(a[r + 1], c, 0) != (-1)^r*qq*prod(i = 2, r, sg + i), bad++);
    if (r >= 2 && (poldegree(b[r + 1], c) != r - 1 || polcoef(b[r + 1], r - 1, c) != MM + 1), bad++);
    ga = (kapr(sg, r) - c*a[r + 1] + sg*b[r + 1])/c;
    if (denominator(content(ga)) != 1 || poldegree(denominator(ga), c) > 0, bad++));
  report("J1 recurrence in r for a_r and b_r against the definition, the Casoratian, constant and leading terms, gamma~ a polynomial; q, M symbols; r = 1..9", tot, bad);
  print("   gamma~_2 = ", factor((kapr(sg, 2) - c*a[3] + sg*b[3])/c), "   (it vanishes at q = M)"); }
{ my(bad = 0, tot = 0, com = 0, v, a, b, ga, sg, f, R = 6);
  for (q = -40, 40, for (M = -40, 40, sg = q + M; v = abrec(q, M, R);
    for (r = 2, R,
      if (sg == 0 || M + 1 == 0 || prod(i = 0, r - 2, q + i) == 0 || prod(i = 1, r, sg + i) == 0, next);
      a = v[1][r + 1]; b = v[2][r + 1]; ga = (kapr(sg, r) - c*a + sg*b)/c; tot++;
      if (ga != 0 && poldegree(gcd(b, ga)) == 0, next);
      com++; f = factor(abs(sg))[, 1];
      for (i = 1, #f, if (star(q, M, r, f[i]), bad++)))));
  report("J2 integers |q|, |M| <= 40 and r = 2..6: wherever b_r and gamma~_r have a common root, the inequality (*) fails at every prime dividing q+M", tot, bad);
  print("   parameter triples with a common root: ", com); }
{ my(bad = 0, tot = 0, QD, E, ex, q, M, sg, r, f, ok, v, b, a, ga, pr);
  for (D = 4, 12, r = D - 1; QD = 1; ex = 0;
    pr = factor(r! * (2*D - 3) * prod(i = 0, D - 3, abs(D*(i - 1) + 3)))[, 1];
    for (k = 1, #pr, E = (r - 1)*valuation(r!, pr[k]) + (r - 1)*valuation(2*D - 3, pr[k]) + sum(i = 0, D - 3, valuation(D*(i - 1) + 3, pr[k])); QD *= pr[k]^E);
    for (mm = 1, 3000, q = (D - 1)*mm + 2; M = mm + 1; sg = q + M; tot++;
      if (QD % sg == 0, ex++; next);
      f = factor(sg)[, 1]; ok = 0;
      for (i = 1, #f, if (star(q, M, r, f[i]), ok = 1; break));
      if (!ok, bad++));
    for (mm = 1, 300, q = (D - 1)*mm + 2; M = mm + 1; sg = q + M; tot++;
      v = abrec(q, M, r); a = v[1][r + 1]; b = v[2][r + 1]; ga = (kapr(sg, r) - c*a + sg*b)/c;
      if (poldegree(gcd(b, ga)) > 0, bad++);
      if (norm1(b) > (2*(sg + r))^r, bad++));
    print("   D=", D, ": Q_D has ", #Str(QD), " digits and ", numdiv(QD), " divisors; largest prime factor ", pr[#pr], "; orders m <= 3000 with Dm+3 dividing Q_D: ", ex));
  report("J3 if Dm+3 does not divide Q_D then (*) holds at a prime (m <= 3000); gcd(b, gamma~) = 1 and the bound for the norm of b (m <= 300); D = 4..12", tot, bad); }

print("Part K.  The coefficients of b_r in closed form and the large primes of the upper shifted factors");
pochK(x, n) = prod(t = 0, n - 1, x + t);
\\ V(r,k) of the note: the coefficient of c^k in b_r is (-1)^(r-k+1) (M+1) V(r,k)
VK(q, M, r, k) = sum(j = 0, min(k - 1, r - k - 1), (-1)^j*binomial(k - 1, j)*binomial(r - 1 - j, k)*pochK(q, j)*pochK(q + M + 2 + j, r - k - 1 - j));
QDK(D) = { my(r = D - 1, Q = 1, pr, E);
  pr = factor(r! * (2*D - 3) * prod(i = 0, D - 3, abs(D*(i - 1) + 3)))[, 1];
  for (k = 1, #pr, E = (r - 1)*valuation(r!, pr[k]) + (r - 1)*valuation(2*D - 3, pr[k]) + sum(i = 0, D - 3, valuation(D*(i - 1) + 3, pr[k])); Q *= pr[k]^E);
  Q };
\\ 1 if the hypothesis of the theorem on upper shifted factors holds for (q, M, r) at some shift i and prime p
upperK(q, M, r) = { my(x, g, P = pochK(q, r), sm = r!);
  for (i = (r + 1)\2 + 1, r, x = abs(q + M + i); if (x == 0, next);
    g = gcd(x, sm); while (g > 1, x /= g; g = gcd(x, g));
    forprime (p = 2, r, x /= p^valuation(x, p));
    g = gcd(x, P); while (g > 1, x /= g; g = gcd(x, g));
    if (x > 1, return(1)));
  0 };
{ my(bad = 0, tot = 0, v = abrec(qq, MM, 12), b);
  for (r = 2, 12, b = v[2][r + 1];
    for (k = 1, r - 1, tot++; if (polcoef(b, k, c) != (-1)^(r - k + 1)*(MM + 1)*VK(qq, MM, r, k), bad++)));
  report("K1 the coefficient of c^k in b_r is (-1)^(r-k+1) (M+1) V(r,k); q, M symbols; r = 2..12, k = 1..r-1", tot, bad); }
{ my(bad = 0, tot = 0, mu);
  for (r = 2, 14, for (i = (r + 1)\2 + 1, r, mu = r - i + 1; tot++;
    if (2*mu > r, bad++);
    if (VK(qq, -i - qq, r, mu) != (-1)^i*((i - 1)!/mu!)*pochK(qq + i, mu - 1), bad++);
    for (k = 1, mu - 1, if (VK(qq, -i - qq, r, k) != 0, bad++));
    if (mu >= 2,
      if (VK(qq, -i - qq, r - 1, mu - 1) != (-1)^i*((i - 1)!/(mu - 1)!)*pochK(qq + i, mu - 2), bad++);
      for (k = 1, mu - 2, if (VK(qq, -i - qq, r - 1, k) != 0, bad++)))));
  report("K2 on sigma = -i with (r+1)/2 < i <= r and mu = r-i+1: V(r,k) = 0 for k < mu, V(r,mu) = (-1)^i (i-1)!/mu! (q+i)_(mu-1), and the same for r-1 and mu-1; r = 2..14", tot, bad); }
{ my(bad = 0, tot = 0, com = 0, hyp = 0, v, a, b, ga, sg, R = 7, cr);
  for (q = -30, 30, for (M = -30, 30, sg = q + M; v = abrec(q, M, R);
    for (r = 2, R,
      if (M + 1 == 0 || prod(i = 0, r, sg + i) == 0, next);
      a = v[1][r + 1]; b = v[2][r + 1]; ga = (kapr(sg, r) - c*a + sg*b)/c; tot++;
      cr = (ga == 0 || poldegree(gcd(b, ga)) > 0); if (cr, com++);
      if (upperK(q, M, r), hyp++; if (cr, bad++)))));
  report("K3 integers |q|, |M| <= 30 and r = 2..7: no common root of b_r and gamma~_r where a prime p > r divides q+M+i for some (r+1)/2 < i <= r and does not divide (q)_r", tot, bad);
  print("   triples with a common root: ", com, "; triples where the hypothesis holds: ", hyp); }
{ my(bad = 0, tot = 0, Q, PR, r, q, sg, x, g, P, ex, left, lst, N);
  for (D = 4, 60, for (i = D\2 + 1, D - 1, if (i == D - 3, next);
    for (j = 0, D - 2, tot++; N = D*(j - i - 1) + i + 3; if (N == 0 || abs(N) >= D^2, bad++))));
  for (D = 4, 12, r = D - 1; Q = QDK(D); PR = prod(i = 1, primepi(D^2 - 1), prime(i)); ex = 0; left = 0; lst = List();
    for (mm = 1, 200000, q = (D - 1)*mm + 2; sg = D*mm + 3; tot++; P = pochK(q, r);
      for (i = D\2 + 1, D - 1, if (i == D - 3, next);
        x = sg + i; g = gcd(x, PR); while (g > 1, x /= g; g = gcd(x, g));
        if (x > 1 && gcd(x, P) > 1, bad++));
      if (Q % sg == 0, ex++; if (!upperK(q, mm + 1, r), left++; listput(lst, mm))));
    print("   D=", D, ": orders m <= 200000 with Dm+3 dividing Q_D: ", ex, "; of these not excluded by an upper shifted factor: ", left, " ", Vec(lst)));
  report("K4 the integers D(j-i-1)+i+3 are nonzero and below D^2 in absolute value (D = 4..60); a prime >= D^2 dividing Dm+3+i, i in I_D, does not divide (q)_r (D = 4..12, m <= 200000)", tot, bad); }

print("Part L.  Exponent bounds at the upper shifted factors, the divisor bounds Q_(D,i), and top degrees 11 and 12");
vfL(n, p) = valuation(n!, p);
\\ the theorem on exponents: from w = v(M+1), H = v((q)_(r-1)), g, g' it returns [T, R, i-mu];
\\ its hypothesis is e > T and (i-mu) e != R, where e = v_p(sigma+i)
thrL(r, i, p, w, H, g, gp) = { my(mu = r - i + 1, L = 0, KB, KBp, Kk, x, xp, G, T, R);
  for (t = 1, i, L = max(L, valuation(t, p)));
  KB = vfL(i - 1, p) + vfL(r - i, p); Kk = vfL(i, p) + vfL(r - i, p);
  x = w + g;
  if (mu >= 2, KBp = vfL(i - 1, p) + vfL(r - 1 - i, p); xp = w + gp; G = max(g, max(gp, KB)), xp = vfL(r - 1, p); gp = 0; G = max(g, KB));
  T = max(L, max(g, max(gp, w)));
  T = max(T, r*G + w + H - Kk);
  if (mu >= 2, T = max(T, mu*(xp - KBp) + (mu - 1)*(KB - x)));
  R = i*(x - KB) + mu*(Kk + xp - w - H);
  [T, R, i - mu] };
hypL(q, M, r, i, p) = { my(mu = r - i + 1, e = valuation(q + M + i, p), w = valuation(M + 1, p), H = valuation(pochK(q, r - 1), p), g, gp = 0, t);
  g = vfL(i - 1, p) - vfL(mu, p) + valuation(pochK(q + i, mu - 1), p);
  if (mu >= 2, gp = vfL(i - 1, p) - vfL(mu - 1, p) + valuation(pochK(q + i, mu - 2), p));
  t = thrL(r, i, p, w, H, g, gp);
  e > t[1] && t[3]*e != t[2] };
NijL(D, i, j) = D*(j - i - 1) + i + 3;
\\ the exponent T_p(D,i) of the note
TpL(D, i, p) = { my(r = D - 1, mu = r - i + 1, dl = valuation(D, p), A, nu, w, H, g, gp = 0, t);
  A = valuation(2*D - 3 - i, p); nu = vector(r, j, valuation(NijL(D, i, j - 1), p) - dl);
  for (j = 1, r, A = max(A, nu[j] + dl));
  w = valuation(2*D - 3 - i, p) - dl;
  if (w < 0 || vecmin(nu) < 0, return(A));
  H = sum(j = 0, r - 2, nu[j + 1]);
  g = vfL(i - 1, p) - vfL(mu, p) + sum(t = i, i + mu - 2, nu[t + 1]);
  if (mu >= 2, gp = vfL(i - 1, p) - vfL(mu - 1, p) + sum(t = i, i + mu - 3, nu[t + 1]));
  t = thrL(r, i, p, w, H, g, gp);
  max(A, max(t[1], t[2]\t[3])) };
QDiL(D, i) = { my(Q = 1); forprime (p = 2, D^2, Q *= p^TpL(D, i, p)); Q };
IDL(D) = select(i -> i != D - 3, vector(D - 1 - D\2, k, D\2 + k));
{ my(bad = 0, tot = 0, com = 0, hy = 0, R = 7, v, a, b, ga, sg, cr, f, ok);
  for (q = -30, 30, for (M = -30, 30, sg = q + M; v = abrec(q, M, R);
    for (r = 2, R, if (M + 1 == 0 || prod(i = 0, r, sg + i) == 0 || pochK(q, r) == 0, next);
      a = v[1][r + 1]; b = v[2][r + 1]; ga = (kapr(sg, r) - c*a + sg*b)/c; tot++;
      cr = (ga == 0 || poldegree(gcd(b, ga)) > 0); if (cr, com++);
      ok = 0;
      for (i = (r + 1)\2 + 1, r, if (2*(r - i + 1) > r, next); f = factor(abs(sg + i))[, 1];
        for (k = 1, #f, if (hypL(q, M, r, i, f[k]), ok = 1)));
      if (ok, hy++; if (cr, bad++)))));
  report("L1 integers |q|, |M| <= 30 and r = 2..7: no common root of b_r and gamma~_r where the hypothesis of the theorem on exponents holds at some upper shift and prime", tot, bad);
  print("   triples with a common root: ", com, "; triples where the hypothesis holds: ", hy); }
{ my(bad = 0, tot = 0, I, Qs, q, x, f, ok);
  for (D = 4, 12, I = IDL(D); Qs = vector(#I, k, QDiL(D, I[k]));
    forprime (p = D^2, D^2 + 200, for (k = 1, #I, tot++; if (TpL(D, I[k], p) != 0, bad++)));
    for (mm = 1, 20000, q = (D - 1)*mm + 2;
      for (k = 1, #I, x = D*mm + 3 + I[k]; if (Qs[k] % x == 0, next); tot++;
        f = factor(x)[, 1]; ok = 0;
        for (t = 1, #f, if (valuation(x, f[t]) > TpL(D, I[k], f[t]), if (hypL(q, mm + 1, D - 1, I[k], f[t]), ok = 1, bad++)));
        if (!ok, bad++))));
  report("L2 two variables, D = 4..12, m <= 20000: where v_p(Dm+3+i) > T_p(D,i) the hypothesis of the theorem on exponents holds; T_p = 0 for primes above D^2", tot, bad); }
SURVL = vector(14);
{ my(bad = 0, tot = 0, DL = [4, 5, 6, 7, 8, 9, 10, 11, 12, 14], D, r, I, Qs, nd, bi, Q0, cand, surv, cm, mm, ok, q, v, b, ga);
  for (t = 1, #DL, D = DL[t]; r = D - 1; I = IDL(D); Qs = vector(#I, k, QDiL(D, I[k])); nd = vector(#I, k, numdiv(Qs[k]));
    bi = 1; for (k = 1, #I, if (nd[k] < nd[bi], bi = k));
    Q0 = QDK(D); cand = 0; surv = List(); tot++;
    fordiv (Qs[bi], d, if (d <= 3 + I[bi] || (d - 3 - I[bi]) % D, next); mm = (d - 3 - I[bi])/D; ok = 1;
      for (k = 1, #I, if (Qs[k] % (D*mm + 3 + I[k]), ok = 0; break));
      if (ok, cand++; if (Q0 % (D*mm + 3) == 0, listput(surv, mm))));
    cm = 0;
    for (k = 1, #surv, mm = surv[k]; q = (D - 1)*mm + 2; v = abrec(q, mm + 1, r); b = v[2][r + 1];
      ga = (kapr(q + mm + 1, r) - c*v[1][r + 1] + (q + mm + 1)*b)/c; if (poldegree(gcd(b, ga)) > 0, cm++));
    if (cm, bad++); SURVL[D] = Vec(surv);
    print("   D=", D, ": shifts ", I, ", digits of Q_(D,i) ", vector(#I, k, #Str(Qs[k])), ", divisors ", nd);
    print("      orders with Dm+3+i dividing Q_(D,i) for every i: ", cand, "; of these with Dm+3 dividing Q_D: ", Vec(surv), "; of these with a common root of b and gamma~: ", cm));
  report("L3 complete enumeration: no order m >= 1 meets all divisor conditions and has a common root of b and gamma~; D = 4..12 and 14", tot, bad); }
XL2 = vector(12, D, List());
{ my(bad = 0, tot = 0, big = 0, cnt, t, mn, tr);
  for (D = 11, 12, t = 4*D - 6; mn = 10^9;
    for (mm = 1, 24999, cnt = pc[D*mm + 2] - pc[(D - 1)*mm + D];
      if (cnt < t, listput(XL2[D], mm));
      if (mm >= 20000, mn = min(mn, cnt)));
    print("   D=", D, ": orders m < 25000 with fewer than ", t, " primes: ", #XL2[D], ", the largest is ", XL2[D][#XL2[D]],
          "; least count for 20000 <= m < 25000: ", mn);
    tot++; if (XL2[D][#XL2[D]] > 400, bad++);
    for (mm = 1, 400, tot++; tr = cert(2, D, mm); if (tr == 0, bad++); big = max(big, tr)));
  report("L4 D = 11, 12: every order 400 < m < 25000 has at least 4D-6 primes in the window, and a prime l with gcd(P_m, P_(m+1)) = 1 modulo l for every m <= 400", tot, bad);
  print("   largest number of trial primes used: ", big, ";  numeric margins for the tail: 2 log(250011) = ", precision(2*log(250011.), 9),
        ";  (0.074*25000-11)/log(300002) = ", precision((0.074*25000 - 11)/log(300002.), 9)); }

print("Part M.  The product bound, a shift free of the dominant primes, and the exceptional orders for D <= 23");
E0M(D, p) = { my(r = D - 1); (r - 1)*valuation(r!, p) + (r - 1)*valuation(2*D - 3, p) + sum(i = 0, D - 3, valuation(D*(i - 1) + 3, p)) };
\\ shifts J = [0, I_D], primes P below D^2, exponents M[a,b] of P[b] in the bound for Dm+3+J[a]:
\\ E_p(D) for the shift 0, T_p(D,i) otherwise, lowered to v_p(3+i) where v_p(3+i) < v_p(D)
tabM(D) = { my(J = concat([0], IDL(D)), P = primes(primepi(D^2 - 1)), M = matrix(#J, #P), e, dl, cc);
  for (a = 1, #J, for (b = 1, #P, e = if (J[a] == 0, E0M(D, P[b]), TpL(D, J[a], P[b]));
    dl = valuation(D, P[b]); cc = valuation(3 + J[a], P[b]);
    if (dl > 0 && cc < dl, e = min(e, cc));
    M[a, b] = e));
  [J, P, M] };
\\ lambda_p(i): the largest v_p(i - i') over the other shifts i'
lamM(J, a, p) = { my(l = 0); for (b = 1, #J, if (b != a, l = max(l, valuation(J[a] - J[b], p)))); l };
\\ exponent B_p(S) of the product bound for the shifts with indices S, and the product over the primes
bpM(J, p, col, S) = { my(best = 0, s);
  for (a0 = 1, #S, s = col[S[a0]]; for (a = 1, #S, if (a != a0, s += min(col[S[a]], valuation(J[S[a]] - J[S[a0]], p))));
    best = max(best, s));
  best };
pexactM(J, P, M, S) = prod(b = 1, #P, P[b]^bpM(J, P[b], M[, b], S));
plogM(J, P, M, S) = sum(b = 1, #P, bpM(J, P[b], M[, b], S)*log(P[b]));
totndM(M, LM, Hs) = { my(n = matsize(M)[1], np = matsize(M)[2]); sum(a = 1, n, prod(b = 1, np, 1 + if (setsearch(Hs, b), LM[a, b], M[a, b]))) };
\\ a set of #J - 1 primes (as indices), chosen by local search to make the lists short; any choice is valid
chooseHM(J, P, M) = { my(n = #J, np = #P, LM = matrix(n, np, a, b, min(M[a, b], lamM(J, a, P[b]))), gain = vector(np), perm, Hs, cur, improved = 1, best, bestH, T, cc);
  for (b = 1, np, gain[b] = sum(a = 1, n, log((M[a, b] + 1.)/(LM[a, b] + 1))));
  perm = vecsort(gain, , 5); Hs = vecsort(vector(n - 1, k, perm[k])); cur = totndM(M, LM, Hs);
  while (improved, improved = 0; best = cur;
    for (k = 1, #Hs, for (b = 1, np, if (setsearch(Hs, b) || gain[b] == 0, next);
      T = Set(concat(vecextract(Hs, Str("^", k)), [b])); cc = totndM(M, LM, T);
      if (cc < best, best = cc; bestH = T)));
    if (best < cur, cur = best; Hs = bestH; improved = 1));
  Hs };
\\ all orders m >= 1 with Dm+3+i dividing its bound for every shift i in J; returns [orders, number with a common root]
genM(D) = { my(t = tabM(D), J = t[1], P = t[2], M = t[3], n = #J, Hs = chooseHM(J, P, M), Qf, bestx = 10^9, bestS, S, x, Xb, Qr, tot = 0, inb = 0, cand = List(), mm, ok, cm = 0, r = D - 1, q, v, b, ga);
  Qf = vector(n, a, prod(b = 1, #P, P[b]^M[a, b]));
  forsubset (n, S0, S = Vec(S0); if (#S == 0, next); x = plogM(J, P, M, S)/#S; if (x < bestx, bestx = x; bestS = S));
  Xb = sqrtnint(pexactM(J, P, M, bestS), #bestS) + 1 + D;
  for (a = 1, n, Qr = prod(b = 1, #P, P[b]^if (setsearch(Hs, b), min(M[a, b], lamM(J, a, P[b])), M[a, b]));
    fordiv (Qr, d, tot++; if (d > Xb, next); inb++; if (d <= 3 + J[a] || (d - 3 - J[a]) % D, next); mm = (d - 3 - J[a])/D; ok = 1;
      for (k = 1, n, if (Qf[k] % (D*mm + 3 + J[k]), ok = 0; break));
      if (ok, listput(cand, mm))));
  cand = Set(Vec(cand));
  for (k = 1, #cand, mm = cand[k]; q = (D - 1)*mm + 2; v = abrec(q, mm + 1, r); b = v[2][r + 1];
    ga = (kapr(q + mm + 1, r) - c*v[1][r + 1] + (q + mm + 1)*b)/c; if (poldegree(gcd(b, ga)) > 0, cm++));
  print("   D=", D, ": shifts ", J, "; H = ", vector(#Hs, k, P[Hs[k]]), "; product bound from the shifts ", vector(#bestS, k, J[bestS[k]]), ": Dm+3 has at most ", #Str(Xb), " digits; divisors listed ", tot, ", within the bound ", inb, "; orders meeting every condition ", cand, "; of these with a common root ", cm);
  [cand, cm] };
{ my(bad = 0, tot = 0, t, J, P, n, mm, X, Mx, S, Hs, y, fr);
  setrand(1);
  for (D = 13, 16, t = tabM(D); J = t[1]; P = t[2]; n = #J;
    for (tr = 1, 500, mm = 1 + random(10^12); tot++;
      X = vector(n, a, D*mm + 3 + J[a]); Mx = matrix(n, #P, a, b, valuation(X[a], P[b]));
      y = vector(n, a, prod(b = 1, #P, P[b]^Mx[a, b]));
      S = select(a -> random(2), vector(n, a, a)); if (#S == 0, S = [1]);
      if (pexactM(J, P, Mx, S) % prod(k = 1, #S, y[S[k]]), bad++);
      Hs = Set(vector(n - 1, k, 1 + random(#P))); fr = 0;
      for (a = 1, n, if (sum(k = 1, #Hs, Mx[a, Hs[k]] > lamM(J, a, P[Hs[k]])) == 0, fr = 1));
      if (!fr, bad++)));
  report("M1 the product bound and the free shift for 2000 random orders, with the exact valuations as bounds, D = 13..16", tot, bad); }
GENL = vector(23);
{ my(bad = 0, tot = 0, g);
  for (D = 4, 23, tot++; g = genM(D); GENL[D] = g[1]; if (g[2], bad++);
    if ((D <= 12 || D == 14) && g[1] != Set(SURVL[D]), bad++));
  report("M2 no order m >= 1 meets every divisor condition and has a common root of b and gamma~, D = 4..23; for D = 4..12 and 14 the list agrees with L3", tot, bad);
  g = tabM(13);
  print("   D=13: exponents of 2, 3, 5, 7, 11 at the shift 0: ", vector(5, b, g[3][1, b]), "; digits of the six integers prod p^(t_p(i)): ", vector(#g[1], a, #Str(prod(b = 1, #g[2], g[2][b]^g[3][a, b])))); }

\\ exponent bound of the prime p at the shift i of D (i = 0 or i in I_D), as in tabM
expoM(D, i, p) = { my(e, dl, cc);
  if (p >= D^2, return(0));
  e = if (i == 0, E0M(D, p), TpL(D, i, p));
  dl = valuation(D, p); cc = valuation(3 + i, p);
  if (dl > 0 && cc < dl, e = min(e, cc));
  e };
\\ does the order mm meet every divisor condition?  mp is a Map of exponent bounds already computed
passM(D, J, mm, mp) = { my(x, f, key, e);
  for (a = 1, #J, x = D*mm + 3 + J[a]; f = factor(x);
    for (k = 1, matsize(f)[1], key = [J[a], f[k, 1]];
      if (!mapisdefined(mp, key, &e), e = expoM(D, J[a], f[k, 1]); mapput(mp, key, e));
      if (f[k, 2] > e, return(0))));
  1 };
smoothM(x, y) = { my(f = factor(x)); f[matsize(f)[1], 1] <= y };
\\ at m = 1: is there a prime p > D-1 dividing D+3+i for some i in I_D and not dividing (q)_r, q = D+1 ?
largeM(D) = { my(I = IDL(D), f, p, hit = 0);
  for (a = 1, #I, f = factor(D + 3 + I[a]);
    for (k = 1, matsize(f)[1], p = f[k, 1];
      if (p > D - 1 && prod(j = 0, D - 2, Mod(D + 1 + j, p)) != 0, hit = 1)));
  hit };
{ my(bad = 0, tot = 0, J, mp, L, n1 = 0, big = List());
  for (D = 7, 120, J = concat([0], IDL(D)); mp = Map(); L = List(); tot++;
    for (mm = 1, 2*D, if (passM(D, J, mm, mp), listput(L, mm)));
    L = Vec(L);
    if ((#L > 0 && L[1] == 1) != !isprime(2*D + 1), bad++);
    if (largeM(D) != isprime(2*D + 1), bad++);
    if (isprime(D), for (mm = 1, 2*D, if ((prod(j = 0, D - 2, Mod((D - 1)*mm + 2 + j, D)) != 0) != (mm % D == 1), bad++)));
    if (setsearch(Set(L), 2) && !(smoothM(3*D - 1, D) && smoothM(3*D + 1, D) && smoothM(3*D + 2, D)), bad++);
    for (k = 1, #L, if (2*L[k] >= D, bad++); if (L[k] == 1, n1++, listput(big, [D, L[k]])));
    if (D <= 23 && L != select(z -> z <= 2*D, GENL[D]), bad++));
  report("M3 small orders, D = 7..120, m <= 2D: m = 1 meets every divisor condition exactly when 2D+1 is composite, and exactly then no large prime applies at m = 1 at a shift of I_D; for prime D the prime D does not divide (q)_r exactly at the orders m = 1 mod D; m = 2 only if 3D-1, 3D+1, 3D+2 are D-smooth; no order m >= D/2; agreement with M2 for D <= 23", tot, bad);
  print("   m = 1 meets every condition at ", n1, " of these ", tot, " degrees; the pairs [D, m] with 2 <= m <= 2D meeting every condition: ", Vec(big));
  print("   an exponent above one at a prime above D: T_17(9,5) = ", TpL(9, 5, 17)); }

{ my(bad = 0, tot = 0, I, Qs, Q0, q, x, f, ok, sg);
  for (D = 4, 23, tot++; if (QDK(D) != prod(k = 1, primepi(D^2 - 1), prime(k)^E0M(D, prime(k))), bad++));
  for (D = 13, 23, I = IDL(D); Qs = vector(#I, k, QDiL(D, I[k])); Q0 = QDK(D);
    if (D <= 16, print("   D=", D, ": shifts ", I, ", digits of Q_(D,i) ", vector(#I, k, #Str(Qs[k])), ", divisors ", vector(#I, k, numdiv(Qs[k]))));
    forprime (p = D^2, D^2 + 200, for (k = 1, #I, tot++; if (TpL(D, I[k], p) != 0, bad++)));
    for (mm = 1, 3000, q = (D - 1)*mm + 2; sg = D*mm + 3;
      if (Q0 % sg, tot++; f = factor(sg)[, 1]; ok = 0;
        for (t = 1, #f, if (star(q, mm + 1, D - 1, f[t]), ok = 1; break));
        if (!ok, bad++));
      for (k = 1, #I, x = sg + I[k]; if (Qs[k] % x == 0, next); tot++;
        f = factor(x)[, 1]; ok = 0;
        for (t = 1, #f, if (valuation(x, f[t]) > TpL(D, I[k], f[t]), if (hypL(q, mm + 1, D - 1, I[k], f[t]), ok = 1, bad++)));
        if (!ok, bad++))));
  report("M4 two variables, D = 13..23, m <= 3000: where Dm+3 does not divide Q_D the inequality (*) holds at a prime, and where v_p(Dm+3+i) > T_p(D,i) the hypothesis of the theorem on exponents holds; T_p = 0 for primes above D^2; the two computations of Q_D agree for D = 4..23", tot, bad); }

print("Part N.  Top degrees 13 to 23: primes in the window and modular certificates");
{ my(bad = 0, tot = 0);
  for (D = 13, 400, tot++;
    if (exp(D) < 8*D^4 || 2*D*(D - 1)*(4*D^2 - D - 6) + D > 8*D^4 || 2*exp(D) + 2 >= exp(D + 1), bad++));
  report("N1 the inequalities exp(D) >= 8 D^4 >= D + 2D(D-1)(4D^2-D-6) and 2 exp(D) + 2 < exp(D+1), D = 13..400", tot, bad); }
{ my(bad = 0, tot = 0, big = 0, t, M0, M1 = 20000, L, ms, cnt, mk, s, lo, hi, c, nch, tr, f0);
  for (D = 13, 23, t = 4*D - 6; M0 = floor(exp(D)/(D - 1)) + 1; L = List();
    \\ the lemma on large orders at M0
    tot++; f0 = (M0/(2*D) - D)/log(D*M0 + 2.);
    if (log((D - 1)*M0 + D + 0.) < D || f0 < t, bad++);
    \\ exact counts below M1
    for (mm = 1, M1 - 1, cnt = pc[D*mm + 2] - pc[(D - 1)*mm + D]; if (cnt < t, listput(L, mm)));
    ms = L[#L];
    \\ blocks of orders mk, ..., mk+s-1 from M1 up to M0: primes in ((D-1)(mk+s-1)+D, D mk+2]
    mk = M1; nch = 0;
    while (mk < M0, s = max(1, mk \ (2*D)); lo = (D - 1)*(mk + s - 1) + D; hi = D*mk + 2; c = 0; tot++; nch++;
      forprime (p = lo + 1, hi, c++; if (c >= t, break));
      if (c < t, bad++);
      mk += s);
    \\ certificates for the orders up to ms
    for (mm = 1, ms, tot++; tr = cert(2, D, mm); if (tr == 0, bad++); big = max(big, tr));
    print("   D=", D, ": M0 = ", M0, ", lower bound of the lemma at M0 at least ", floor(f0), "; orders m < ", M1, " with fewer than ", t, " primes: ", #L, ", the largest is ", ms, "; blocks from ", M1, " to M0: ", nch));
  report("N2 D = 13..23: the lemma applies from M0 = floor(exp(D)/(D-1)) + 1; every block of orders between 20000 and M0 has 4D-6 primes common to its windows; below 20000 the count is below 4D-6 only up to the order shown; a prime l with gcd(P_m, P_(m+1)) = 1 modulo l for every order up to that one", tot, bad);
  print("   largest number of trial primes used: ", big); }

print("Part O.  Fixed orders: the resultant of P_m and P_(m+1) as a polynomial in the top degree");
td; nv; ud; wd;
\\ Newton interpolation from the values at 0, 1, ..., #v-1; the entries may be polynomials in other variables
NEWT(v, x) = { my(d = #v - 1, a = vector(d + 1), P);
  for (k = 0, d, a[k + 1] = v[1] / k!; v = vector(#v - 1, i, v[i + 1] - v[i]));
  P = a[d + 1]; forstep (k = d - 1, 0, -1, P = a[k + 1] + (x - k)*P); P };
\\ the resultant at top degree t0 + 2 in n variables, and as a polynomial in td = D - 2 (degree at most m(m+1))
RVO(n, mm, t0) = polresultant(PN(n, t0 + 2, mm), PN(n, t0 + 2, mm + 1), c);
RTO(n, mm) = NEWT(vector(mm*(mm + 1) + 1, i, RVO(n, mm, i - 1)), td);
\\ as a polynomial in td and nv = n - 2 (degree at most m(m+1) in td and 2m(m+1) in nv)
RTNO(mm) = NEWT(vector(2*mm*(mm + 1) + 1, j, RTO(j + 1, mm)), nv);
nonposO(P) = { my(L = List()); for (i = 0, poldegree(P, td), if (polcoef(P, i, td) <= 0, listput(L, i))); Vec(L) };
RTL = vector(30);
{ my(bad = 0, tot = 0, R, R2, d);
  \\ O1: the interpolation against the symbolic resultant and against values outside the nodes
  for (mm = 1, 7, tot++; R = RTO(2, mm);
    if (R != polresultant(PN(2, td + 2, mm), PN(2, td + 2, mm + 1), c) || poldegree(R, td) != mm*(mm + 1), bad++));
  for (mm = 8, 12, d = mm*(mm + 1); R = RTO(2, mm);
    foreach ([d + 1, d + 7, 3*d, -1, -4, 1/2, -5/3], t0, tot++; if (subst(R, td, t0) != RVO(2, mm, t0), bad++)));
  for (mm = 1, 3, tot++; R2 = RTNO(mm);
    if (R2 != polresultant(PN(nv + 2, td + 2, mm), PN(nv + 2, td + 2, mm + 1), c), bad++));
  R2 = RTNO(4);
  foreach ([[100, 7], [45, 1/3], [2, 90], [61, -1/2]], x, tot++; if (subst(subst(R2, nv, x[1] - 2), td, x[2]) != RVO(x[1], 4, x[2]), bad++));
  report("O1 the resultant from its values at D-2 = 0..m(m+1) equals the symbolic resultant (n = 2, m <= 7; n symbolic, m <= 3) and its values elsewhere (n = 2, m = 8..12; n and D both free, m = 4)", tot, bad); }
{ my(bad = 0, tot = 0, R, g, L, L1 = List(), S, z, z0, ex);
  for (mm = 1, 30, tot++; R = RTO(2, mm); RTL[mm] = R;
    if (poldegree(R, td) != mm*(mm + 1) || denominator(content(R)) != 1, bad++);
    \\ the repeated factor
    g = gcd(R, deriv(R, td)); g = g / pollead(g, td);
    if (g != if (mm == 1, 1, td + 2), bad++);
    \\ signs of the coefficients in D-2 and in D-1
    L = nonposO(R); ex = if (mm == 25, [24, 25, 26], []);
    if (L != ex, bad++);
    if (#nonposO(subst(R, td, td - 1)), listput(L1, mm));
    \\ a second certificate: no real root with D >= 1 - 2/(m+1), by isolation of the real roots
    S = R / gcd(R, deriv(R, td));
    if (polsturm(S, [-1 - 2/(mm + 1), +oo]) != 0 || subst(R, td, 0) <= 0, bad++));
  if (Vec(L1) != [8, 11, 13, 14, 17, 19, 20, 21, 23, 24, 25, 26, 27, 28, 29, 30], bad++);
  print("   orders with a nonpositive coefficient in D-1: ", Vec(L1));
  \\ order 25: the three negative coefficients, the shifts D-2.1 and D-3, and the pair of roots near the real axis
  R = RTL[25];
  tot++; if (vector(3, i, sign(polcoef(R, 23 + i, td))) != [-1, -1, -1] || polcoef(R, 23, td) <= 0 || polcoef(R, 27, td) <= 0, bad++);
  tot++; if (#nonposO(subst(R, td, td + 1/10)) || #nonposO(subst(R, td, td + 1)), bad++);
  tot++; foreach ([nextprime(10^18), nextprime(2*10^18)], p,
    if (polresultant(PN(2, td + 2, 25)*Mod(1, p), PN(2, td + 2, 26)*Mod(1, p), c) != R*Mod(1, p), bad++));
  localprec(120); z0 = 0.06114374117 + 0.01196032127*I; z = z0;
  for (i = 1, 8, z -= subst(R, td, z)/subst(deriv(R, td), td, z));
  tot++; if (abs(z - z0) > 1e-9 || abs(subst(R, td, z)/polcoef(R, 0, td)) > 1e-80, bad++);
  print("   order 25: negative coefficients at (D-2)^24, ^25, ^26; a root at D = ", precision(2 + real(z), 19), " + ", precision(imag(z), 19), " i");
  report("O2 two variables, m = 1..30: degree m(m+1); gcd(R, R') is 1 for m = 1 and D for m >= 2; all coefficients in D-2 positive except three at m = 25; none nonpositive in D-2.1 and D-3 at m = 25; no real root with D >= 1 - 2/(m+1); the resultant at m = 25 again modulo two primes", tot, bad); }
{ my(bad = 0, tot = 0, R2, d, neg, zer, cf);
  for (mm = 1, 10, tot++; R2 = RTNO(mm); d = mm*(mm + 1); neg = 0; zer = 0;
    for (i = 0, d, cf = polcoef(R2, i, td); for (j = 0, 2*d, my(x = polcoef(cf, j, nv)); if (x < 0, neg++); if (x == 0, zer++; if (i + j <= 2*d, bad++))));
    if (neg || zer != d*(d + 1)/2 || subst(R2, nv, 0) != RTL[mm] || poldegree(R2, td) > d || poldegree(R2, nv) > 2*d, bad++));
  report("O3 n variables, m = 1..10: as a polynomial in D-2 and n-2 the resultant has no negative coefficient; the coefficient of (D-2)^i (n-2)^j is positive for i + j <= 2m(m+1) and zero otherwise; at n = 2 it is the polynomial of O2", tot, bad); }
{ my(bad = 0, tot = 0, R, neg, cf);
  for (mm = 1, 5, tot++; R = polresultant(PN(2, 2 + ud/mm, mm), PN(2, 2 + (ud + wd)/(mm + 1), mm + 1), c); neg = 0;
    for (i = 0, poldegree(R, ud), cf = polcoef(R, i, ud); for (j = 0, poldegree(cf, wd), if (polcoef(cf, j, wd) < 0, neg++)));
    if (neg || subst(subst(R, ud, mm*td), wd, td) != RTL[mm], bad++));
  report("O4 two variables, m = 1..5, parameters q = m+2+u and q' = q+1+w: no negative coefficient in u and w; on u = m(D-2), w = D-2 it is the polynomial of O2", tot, bad); }

print("Part P.  Integer top degrees, and all window primes: the lowest term of the resultant at D = 0, one prime for an order and all integer D, the product of all window primes");
\\ the monic Laguerre polynomials of the lemma, with parameter al
LAG(N, al) = sum(k = 0, N, (-1)^k * binomial(N + al, k) * (N!/(N - k)!) * c^(N - k));
EEP(n, mm) = (((mm - n)!)^2 * (n - 1)! * (n - 1) * binomial(mm + n - 1, 2*n - 1) * binomial(mm + n - 1, n - 1) * (mm + n))^n * prod(k = 1, mm - n, (k*(k + 2*n - 1))^k);
SGP(n, mm) = (-1)^(n*(mm - n) + (mm - n)*(mm - n + 1)/2);
\\ the Taylor coefficient of order j at D = 0 of a polynomial in td = D - 2
TAY0(R, j) = { my(S = R); for (i = 1, j, S = deriv(S, td)); subst(S, td, -2)/j! };
RNDP(d, mon) = { my(v = vector(d + 1, i, random(19) - 9)); if (mon, v[1] = 1); if (v[d + 1] == 0, v[d + 1] = 3); Pol(v, c) };
{ my(bad = 0, tot = 0, R, A, B, U, V, P, Q, da, db, e);
  \\ P1: the three-term recurrence with a symbolic parameter y, the resultant of two consecutive polynomials,
  \\ and the lemma on the lowest term on random integer examples (wd plays the role of epsilon)
  for (N = 1, 40, tot++; if (LAG(N + 1, y) != (c - 2*N - y - 1)*LAG(N, y) - N*(N + y)*LAG(N - 1, y), bad++));
  foreach ([3, 5, 7], al, for (N = 0, 20, tot++;
    if (polresultant(LAG(N, al), LAG(N + 1, al), c) != (-1)^(N*(N + 1)/2) * prod(k = 1, N, (k*(k + al))^k), bad++)));
  setrand(20261225);
  for (n = 1, 4, for (t = 1, 6, tot++; da = 1 + random(3); db = 1 + random(4);
    A = RNDP(da, 1); B = RNDP(db, 1); U = RNDP(n + da - 1, 0); V = RNDP(n + db - 1, 0);
    P = c^n*A + wd*U + wd^2*RNDP(n + da - 1, 0); Q = c^n*B + wd*V + wd^2*RNDP(n + db - 1, 0);
    R = polresultant(P, Q, c);
    e = (-1)^(n*da) * (subst(A, c, 0)*subst(V, c, 0) - subst(B, c, 0)*subst(U, c, 0))^n * polresultant(A, B, c);
    if (valuation(R, wd) < n || polcoef(R, n, wd) != e, bad++)));
  report("P1 the recurrence of the monic Laguerre polynomials (parameter symbolic, N <= 40), the resultant of two consecutive ones (parameters 3, 5, 7, N <= 20), and the lemma on the lowest term on random examples (n = 1..4)", tot, bad); }
{ my(bad = 0, tot = 0, R, E, f);
  \\ P2: the theorem.  n = 2 from the polynomials of O2; n = 3, 4 by interpolation; the order m = n - 1
  for (mm = 2, 30, tot++; R = RTL[mm]; E = EEP(2, mm);
    if (TAY0(R, 0) != 0 || TAY0(R, 1) != 0 || TAY0(R, 2) != SGP(2, mm)*E, bad++);
    f = factor(E, mm + 3); if (f[#f~, 1] > mm + 2, bad++));
  for (n = 3, 4, for (mm = n, 7, tot++; R = RTO(n, mm); E = EEP(n, mm);
    for (j = 0, n - 1, if (TAY0(R, j) != 0, bad++));
    if (TAY0(R, n) != SGP(n, mm)*E, bad++);
    f = factor(E, mm + n + 1); if (f[#f~, 1] > mm + n, bad++)));
  for (n = 2, 7, tot++; if (polresultant(PN(n, 0, n - 1), PN(n, 0, n), c) != (binomial(2*n - 2, n - 1)*(n - 1)!)^n, bad++));
  print("   E for n = 2, m = 2, 3, 4: ", EEP(2, 2), ", ", EEP(2, 3), ", ", EEP(2, 4));
  report("P2 the resultant is (-1)^(nN+N(N+1)/2) E D^n modulo D^(n+1), N = m-n, with every prime factor of E at most m+n (n = 2, m = 2..30; n = 3, 4, m = n..7); at m = n-1 its value at D = 0 is (binomial(2n-2,n-1)(n-1)!)^n (n = 2..7)", tot, bad); }
{ my(bad = 0, tot = 0, S);
  \\ P3: the primitive part of R/D^2 is irreducible over Q
  for (mm = 2, 30, tot++; S = RTL[mm] / (td + 2)^2; S = S / content(S);
    if (poldegree(S) != mm*(mm + 1) - 2 || !polisirreducible(S), bad++));
  report("P3 two variables, m = 2..30: the resultant divided by D^2 and by its content is irreducible over Q", tot, bad); }
\\ P_m modulo p at D = D0 in two variables
MODPP(mm, D0, p) = { my(q = Mod((D0 - 1)*mm + 2, p), r = Mod(1, p), v = vector(mm + 1));
  v[1] = Mod(1, p);
  for (k = 1, mm, r *= q + k - 1; v[k + 1] = binomial(mm + 1, k) * r);
  Pol(v, c) };
GDEG(mm, D0, p) = poldegree(gcd(MODPP(mm, D0, p), MODPP(mm + 1, D0, p)));
SCANP(mm, p) = { my(ok = 1); for (D0 = 1, p - 1, if (GDEG(mm, D0, p) > 0, ok = 0; break)); ok };
CERTP = [7, 11, 23, 11, 19, 41, 59, 43, 47, 53, 109, 89, 67, 103, 107, 163, 173, 167, 157, 103, 107, 181, 257, 173, 229, 241, 193, 199, 383, 277, 251, 163, 337, 173, 353, 293, 337, 193, 317, 367, 331, 467, 347, 491, 227, 373, 521, 631, 347, 607, 563, 367, 479, 547, 277, 677, 461, 641, 769, 787, 491, 563, 317, 647, 587, 599, 739, 683, 347, 353, 571, 509, 661, 373, 677, 383, 619, 787, 797, 563, 569, 577, 751, 1181, 853, 433, 1229, 797, 983, 1181, 1097, 1019, 937, 661, 859, 773, 683, 691, 797, 907, 709, 1747, 1447, 1153, 739, 1063, 859, 1193, 983, 773, 1117, 787, 1021, 1031, 577, 1051, 1291, 829, 1193, 1087, 971, 613, 863, 1367, 877, 1013, 1021, 1283, 907, 1307, 919, 2521, 1069, 1213, 947, 1777, 1787, 971, 1949, 983, 1559, 997, 1291, 1301, 727, 1171, 1031, 1483, 2089, 2111, 1213, 1069, 1229, 1699, 1553, 1097, 1733, 1427, 797, 1123, 1129, 1789, 1637, 2473, 827, 1663, 2011, 1181, 1187, 1193, 1201, 1381, 3121, 1747, 877, 1237, 1597, 1429, 2693, 1987, 907, 1277, 1283, 2399, 1297, 1307, 937, 1699, 947, 2473, 1531, 1733, 967, 1361, 977, 983, 2957, 1987, 1597, 2203];
{ my(bad = 0, tot = 0, p, q, g0, ix, pm, good = 0, tried = 0);
  \\ P4: one prime for each order.  m = 1 has no factor D; for m >= 2 the class D = 0 is covered by P2
  tot++; for (D0 = 0, 6, if (GDEG(1, D0, 7) > 0, bad++));
  for (mm = 2, 200, tot++; p = CERTP[mm];
    if (!isprime(p) || p <= mm + 2 || !SCANP(mm, p), bad++);
    g0 = gcd(MODPP(mm, 0, p), MODPP(mm + 1, 0, p));
    if (poldegree(g0) != 2 || polcoef(g0, 0) != 0 || polcoef(g0, 1) != 0, bad++));
  \\ the primes are the least ones for m <= 40, and no prime up to 2m qualifies for m <= 60
  for (mm = 2, 40, tot++; q = mm + 3; while (!(isprime(q) && SCANP(mm, q)), q++); if (q != CERTP[mm], bad++));
  for (mm = 2, 60, tot++; forprime (l = 2, 2*mm, if (SCANP(mm, l), bad++)));
  tot++; if (#CERTP != 200 || vector(15, i, CERTP[i]) != [7, 11, 23, 11, 19, 41, 59, 43, 47, 53, 109, 89, 67, 103, 107], bad++);
  \\ how often a prime above m^2+1 qualifies: the first 20 such primes for m = 5..40
  for (mm = 5, 40, q = mm^2 + 1; for (i = 1, 20, q = nextprime(q + 1); tried++; if (SCANP(mm, q), good++)));
  tot++; if ([good, tried] != [291, 720], bad++);
  pm = vecmax(CERTP, &ix);
  print("   the primes for m = 1..20: ", vector(20, i, CERTP[i]), "; largest for m <= 200: ", pm, " at m = ", ix, "; largest p/m for 20 <= m <= 200: ", strprintf("%.3f", vecmax(vector(181, i, CERTP[i + 19]/(i + 19)))), "; sum of the 200 primes: ", vecsum(CERTP));
  print("   of the first 20 primes above m^2+1 for m = 5..40, ", good, " of ", tried, " qualify");
  report("P4 two variables: for each order m = 2..200 a prime p > m+2 with gcd(P_m, P_(m+1)) = 1 modulo p at every D = 1..p-1 and gcd = c^2 at D = 0 (m = 1: p = 7, every D); these are the least such primes for m <= 40 and the owner's list for m <= 15; no prime up to 2m qualifies (m <= 60); the count of qualifying primes above m^2+1", tot, bad); }
\\ P5: all window primes.  The largest prime factor of every integer up to the largest window used
DMAXP = 100;
NWP = 16*DMAXP*DMAXP + 50*DMAXP;
LPF = vectorsmall(NWP, i, 1);
forprime (p = 2, NWP, forstep (x = p, NWP, p, LPF[x] = p));
\\ the product W of all window primes of (2, D, m), and their number
WPR(D, mm) = { my(B = mm + D - 1, W = 1, k = 0, l);
  for (x = (D - 1)*mm + D + 1, D*mm + 2, l = LPF[x]; if (l > B, W *= l; k++));
  [W, k] };
\\ the lower bound of the proposition for ln W - (4D-6) ln p0
PHI(D, mm) = { my(L = mm - D + 2, p0 = (D - 1)*mm + D + 1);
  (L - 4*D + 6)*log(p0) - L*log(L) + L - log(L)/2 - 1 - 1.01624*(mm + D - 1) - 2.51012*sqrt(D*mm + 2) };
{ my(bad = 0, tot = 0, W2, j, q, L, p0, U, B, th, r, worst = 0, wD = 0, lo = 100, lD = 0, last, big = 0, l, t);
  \\ the definition of a window prime against the description by divisibility
  foreach ([[4, 6], [5, 40], [13, 100], [24, 384], [40, 1760], [3, 9], [30, 29]], v, my(D = v[1], mm = v[2]);
    tot++; q = (D - 1)*mm + 2; W2 = 1;
    forprime (p = mm + max(2, D - 1) + 1, D*mm + 2 + mm, j = (-q) % p; if (D - 1 <= j && j <= mm, W2 *= p));
    if (W2 != WPR(D, mm)[1], bad++));
  \\ the lemma: ln W >= L ln p0 - ln L! - theta(B) - pi(sqrt U) ln U, with exact theta and pi
  for (D = 3, 60, foreach ([D - 1, D, 2*D, 5*D, 10*D, 16*D], mm, tot++;
    L = mm - D + 2; p0 = (D - 1)*mm + D + 1; U = D*mm + 2; B = mm + D - 1;
    th = 0; forprime (p = 2, B, th += log(p));
    if (log(WPR(D, mm)[1]) < L*log(p0) - log(L!) - th - primepi(sqrtint(U))*log(U), bad++)));
  for (L = 1, 3000, tot++; if (lngamma(L + 1) > L*log(L) - L + log(L)/2 + 1, bad++));
  \\ the proposition: PHI(D, 16D) > 0 for D = 24..29 by evaluation, and for D >= 30 through the bound of the note;
  \\ PHI increases with the order from 16D on
  print("   PSI(D, 16D) for D = 24..29: ", strjoin(vector(6, i, strprintf("%.2f", PHI(23 + i, 16*(23 + i)))), ", "));
  for (D = 24, 29, tot++; if (PHI(D, 16*D) < 40, bad++));
  for (D = 30, 3000, tot++; t = 7*D*log(D) - 22.9*D + 13.5*log(D) + 17; if (t <= 0 || PHI(D, 16*D) < t, bad++));
  for (D = 24, 60, tot++; for (mm = 16*D, 40*D, if (PHI(D, mm + 1) <= PHI(D, mm), bad++)));
  \\ exact products: every order from 16D to 16D+40, the last order below with W < p0^(4D-6), and the order 1760 at D = 40
  for (D = 24, DMAXP, tot++; last = 0;
    for (mm = D - 1, 16*D + 40, p0 = (D - 1)*mm + D + 1; if (WPR(D, mm)[1] < p0^(4*D - 6), last = mm));
    if (last >= 16*D, bad++);
    if (last/D > worst, worst = last/D; wD = D);
    if (last/D < lo, lo = last/D; lD = D));
  print("   24 <= D <= ", DMAXP, ": the last order with W < p0^(4D-6) lies between ", strprintf("%.3f", lo), " D (at D = ", lD, ") and ", strprintf("%.3f", worst), " D (at D = ", wD, ")");
  r = WPR(40, 1760); p0 = 39*1760 + 41;
  tot++; if (r[2] != 766 || primepi(40*1760 + 2) - primepi(39*1760 + 40) != 151 || r[1] <= p0^154, bad++);
  print("   D = 40, m = 1760: 151 primes in the interval, 766 window primes; W has ", #Str(r[1]), " digits, p0^154 has ", #Str(p0^154));
  \\ every order below 16D for 24 <= D <= DMAXP: one prime modulo which P_m and P_(m+1) are coprime
  for (D = 24, DMAXP, for (mm = 1, 16*D - 1, tot++; l = 1000003; t = 1;
    while (t <= 5 && poldegree(gcd(PM(2, D, mm, l), PM(2, D, mm + 1, l))) > 0, l = nextprime(l + 1); t++);
    if (t > 5, bad++); big = max(big, t)));
  print("   largest number of trial primes used: ", big);
  report(Str("P5 all window primes: the description by divisibility; the lower bound for ln W; PSI(D, 16D) > 0 for 24 <= D <= 3000, and PSI increasing in the order; W >= p0^(4D-6) at every order from 16D to 16D+40 for 24 <= D <= ", DMAXP, "; the order 1760 at D = 40; a prime l with gcd(P_m, P_(m+1)) = 1 modulo l at every order m < 16D for 24 <= D <= ", DMAXP), tot, bad); }
{ my(bad = 0, tot = 0, D = 40, cnt = 0, last = 0, g, Ls);
  \\ P6: the count of primes inside the interval at D = 40, and the comparison with primes in short intervals
  for (mm = 1, 20000, if (primepi(D*mm + 2) - primepi((D - 1)*mm + D) < 4*D - 6, cnt++; last = mm));
  tot++; if ([cnt, last] != [1766, 1781], bad++);
  print("   D = 40: 154 primes inside the interval are needed by the count; ", cnt, " orders up to 20000 have fewer, the largest is ", last);
  \\ with D = exp(L): (9/100) (2 D^(40/19))^(21/40) / ln(2 D^(40/19)) >= 4D  iff  g(L) >= 1
  g = (L -> (9/100) * 2^(21/40) * exp(2*L/19) / (log(2) + 40*L/19) / 4);
  Ls = 0; for (L = 20, 400, if (g(L) >= 1, Ls = L; break));
  tot++; if (Ls != 82 || 4.^(-19/40) >= 0.52 || 4*(2^19.)^(21/19) < 16*2^19. || 4*(2^19. - 1)^(21/19) >= 16*(2^19. - 1), bad++);
  print("   0.09 x^0.525/ln x primes in (x, x + x^0.525] give 4D-6 primes in the interval for m >= 4 D^(21/19) only from D = exp(", Ls, ") on; 4 D^(21/19) >= 16 D from D = 2^19 on");
  report("P6 D = 40: the orders up to 20000 with fewer than 154 primes inside the interval; the arithmetic of the comparison with a theorem on primes in short intervals, in floating point", tot, bad); }
{ my(rej = 0);
  \\ P7: negative controls
  if (!SCANP(10, 47), rej++);
  if (TAY0(RTL[5], 2) != SGP(2, 5)*EEP(2, 6), rej++);
  if (polcoef(polresultant(c^2*(c + 3) + wd*(c + 1), c^2*(c^2 + 5) + wd*(2*c + 7), c), 2, wd) != (3*7 - 5*1)^2 * polresultant(c + 3, c^2 + 1, c), rej++);
  if (WPR(40, 300)[1] < (39*300 + 41)^154, rej++);
  print("P7 negative controls rejected: ", rej, " of 4");
  if (rej != 4, FAIL++); }

print("Part Q.  Roots near a circle at large top degrees; every prime above m+D-1 dividing K_m");
\\ moments of H = Y - m, Y a gamma variable of shape q = (D-1)m+2 and scale 1/D; D may be rational
HMOM(D, mm, k) = { my(q = (D - 1)*mm + 2); sum(i = 0, k, binomial(k, i) * (-mm)^(k - i) * prod(t = 0, i - 1, q + t) / D^i) };
\\ a positive real number rounded up to three decimals, as a string
UP3(x) = strprintf("%.3f", ceil(1000*x)/1000.);
\\ the quantities of the lemma on the circle at (D, m):
\\ [sum |E H^k| 4^k/k! (k <= 60), K(4), ||M-1|| at radius 2, ||log M|| at radius 2 (80 terms),
\\  max |z|, max 1/|z|, max |t| N, max |t| D/(1-cos), max |S| D/|u|^2, min of -2 Re(u) m/|u|^2]
QCIRC(D, mm) = { my(N = mm + 1, q = (D - 1)*mm + 2, mu, s4, K4, Mp, nM, Lg, nL, rt, u, z, t, th, S,
    zmax = 0., zinv = 0., tN = 0., tr = 0., sr = 0., re = 10.^9);
  mu = vector(60, k, HMOM(D, mm, k));
  s4 = sum(k = 1, 60, abs(mu[k]) * 4.^k / k!);
  K4 = abs(mm - 2)*4./D + q*(-log(1 - 4./D) - 4./D);
  Mp = 1 + sum(k = 1, N, binomial(N, k) * mu[k] / mm^k * c^k);
  nM = sum(k = 1, N, abs(polcoef(Mp, k)) * 2.^k);
  Lg = log(1.*Mp + O(c^81));
  nL = sum(k = 1, 80, abs(polcoef(Lg, k)) * 2.^k);
  rt = polroots(PN(2, D, mm));
  for (i = 1, #rt, u = rt[i]/D; z = 1 + u/mm; t = log(abs(z)); th = arg(z); S = norm(u + mm) - mm^2;
    zmax = max(zmax, abs(z)); zinv = max(zinv, 1/abs(z)); tN = max(tN, abs(t)*N);
    tr = max(tr, abs(t)*D/(1 - cos(th))); sr = max(sr, abs(S)*D/norm(u));
    re = min(re, -2*real(u)*mm/norm(u)));
  [s4, K4, nM, nL, zmax, zinv, tN, tr, sr, re] };
{ my(bad = 0, tot = 0, v, e, al, w4 = 0., wK = 0., wM = 0., wL = 0., wt = 0., ws = 0., wo = 0., wot = 0., x);
  default(realprecision, 115);
  \\ Q1: the elementary inequalities of the proof
  for (k = 1, 200, tot++; if (k^2 > (9/8)*2^k || k*exp(k/8.) > 2.^k || 1 - cos(k*0.37) > k^2*(1 - cos(0.37)) + 1e-30, bad++));
  tot++; if (4 + 8*129/124 > 13 || (exp(13/128.) - 1)/(13/128.) > 14/13. || -log(1 - 14/128.)/(14/128.) > 8/7. || 18*exp(3/8.) > 27, bad++);
  tot++; al = 14/128.; if ((1 + al)/4 >= 1 - al || 4*(1 - al/2) <= 1 + al || 54*1 + 27 >= 128*2, bad++);
  \\ the proof step by step at top degrees D >= 128 m, some of them not integers
  foreach ([1, 2, 3, 5, 8, 13, 21, 34], mm, foreach ([128*mm, 128*mm + 1/3, 128*(mm + 1), 1000*mm], D, tot++;
    v = QCIRC(D, mm); e = mm/(1.*D);
    if (v[2] > 13*e || v[1] > exp(v[2]) - 1 || exp(v[2]) - 1 > 14*e || v[3] > v[1] || v[3] > 14*e || v[4] > 16*e, bad++);
    if (v[5] >= 2 || v[6] >= 2 || v[7] > 1/4. || v[8] > 18 || v[9] > 27 || v[10] < 1 - 27./D, bad++);
    w4 = max(w4, v[1]/e); wK = max(wK, v[2]/e); wM = max(wM, v[3]/e); wL = max(wL, v[4]/e); wt = max(wt, v[8]); ws = max(ws, v[9])));
  print("   over 32 pairs with D >= 128 m: K(4) <= ", UP3(wK), " m/D; sum |E H^k| 4^k/k! <= ", UP3(w4), " m/D; ||M-1|| <= ", UP3(wM), " m/D; ||log M|| <= ", UP3(wL), " m/D; |t| D/(1-cos) <= ", UP3(wt), "; |S| D/|u|^2 <= ", UP3(ws));
  \\ the theorem at D = 128(m+1): the exact resultant is not zero
  for (mm = 1, 12, tot++; if (polresultant(PN(2, 128*(mm + 1), mm), PN(2, 128*(mm + 1), mm + 1), c) == 0, bad++));
  \\ outside the hypothesis the conclusion of the lemma still holds at these pairs (an observation, not a proof)
  foreach ([[64, 16], [40, 20], [20, 20], [10, 30], [5, 40], [3, 40]], w, tot++; v = QCIRC(w[1], w[2]);
    if (v[9] > 27, bad++); wo = max(wo, v[9]); wot = max(wot, v[8]));
  print("   at (D, m) = (64,16), (40,20), (20,20), (10,30), (5,40), (3,40), outside the hypothesis: |S| D/|u|^2 <= ", UP3(wo), " and |t| D/(1-cos) <= ", UP3(wot));
  default(realprecision, 38);
  report("Q1 the circle: the elementary inequalities; the chain of bounds and the conclusions at 32 pairs with D >= 128 m, in floating point; the resultant at D = 128(m+1), m = 1..12; six pairs outside the hypothesis", tot, bad); }
\\ the product of the primes above m+D-1 dividing K_m = (q)_(m+1), and the product W of the window primes
WPP(D, mm) = { my(B = mm + D - 1, W = 1, l);
  for (x = (D - 1)*mm + 2, D*mm + 2, l = LPF[x]; if (l > B, W *= l));
  W };
{ my(bad = 0, tot = 0, q, M, P0, P1, b, f, p, u, nb, cnt = 0, W, Wp, p0, B, lastc, lastcp, lastw, lastwp, got);
  \\ Q2: beta_r at N = j is divisible by G(j, y) for j < r
  for (r = 2, RMAX, for (j = 0, r - 1, tot++; if (divrem(subst(ALB[r][2], nn, j), LG(j, y), c)[2] != 0, bad++)));
  for (r = 2, RMAX, tot++; if (subst(ALB[r][2], nn, r - 1) != (1 - y)*LG(r - 1, y), bad++));
  \\ at every prime p > m+D-1 dividing q+j with j <= D-2: G(j,-M) divides b modulo p, and so does the unit gcd of P_m, P_(m+1)
  for (D = 4, 14, for (mm = 1, 40, q = (D - 1)*mm + 2; M = mm + 1; b = alb(-q, -M, D - 1)[2];
    P0 = PN(2, D, mm); P1 = PN(2, D, mm + 1);
    for (j = 0, min(D - 2, mm), f = factor(q + j)[, 1];
      for (i = 1, #f, p = f[i]; if (p > mm + D - 1, tot++; cnt++;
        if ((Mod(b, p) % Mod(LG(j, -M), p)) != 0, bad++);
        u = ugcd(P0, P1, p);
        if (poldegree(u) > j || (Mod(LG(j, -M), p) % u) != 0 || (Mod(b, p) % u) != 0, bad++);
        if (j == 0 && poldegree(u) > 0, bad++))))));
  print("   primes above m+D-1 dividing q+j with j <= D-2, for D = 4..14, m = 1..40: ", cnt);
  \\ the last order in [D-1, 12D] below the bound, for the window primes and for all primes above m+D-1 dividing K_m
  got = List();
  foreach ([24, 40, 60, 100], D, tot++; lastc = lastcp = lastw = lastwp = 0;
    for (mm = D - 1, 12*D, q = (D - 1)*mm + 2; p0 = q + D - 1;
      W = WPR(D, mm)[1]; Wp = WPP(D, mm);
      if (Wp % W != 0, bad++);
      nb = vecsum(abs(Vec(alb(-q, -(mm + 1), D - 1)[2]))); B = nb * ((mm + 1)*q)^(D - 2);
      if (B >= p0^(4*D - 6), bad++);
      if (W < p0^(4*D - 6), lastc = mm); if (Wp < p0^(4*D - 6), lastcp = mm);
      if (W < B, lastw = mm); if (Wp < B, lastwp = mm));
    listput(got, [lastc, lastcp, lastw, lastwp]);
    print("   D = ", D, ": last order up to 12D with W < p0^(4D-6): ", lastc, "; with W+ < p0^(4D-6): ", lastcp, "; with W < ||b|| rho^(D-2): ", lastw, "; with W+ < ||b|| rho^(D-2): ", lastwp));
  tot++; if (Vec(got) != [[239, 219, 160, 132], [405, 362, 272, 225], [603, 540, 403, 342], [1004, 902, 668, 565]], bad++);
  report("Q2 below the window: beta_r at N = j is G(j,y) times a polynomial (r = 2..9, j < r); modulo every prime above m+D-1 dividing q+j with j <= D-2, G(j,-M) and the unit gcd of P_m, P_(m+1) divide b (D = 4..14, m = 1..40); the last orders below the bounds with W and with W+ for D = 24, 40, 60, 100", tot, bad); }
\\ the polynomial H_m = c P_m + K_m = G(m+1, q_m) in two variables; D may be rational
HQ(D, mm) = { my(q = (D - 1)*mm + 2); sum(k = 0, mm + 1, binomial(mm + 1, k) * prod(i = 0, k - 1, q + i) * c^(mm + 1 - k)) };
\\ the largest value of |H_(m+1)(theta)| / H_(m+1)(0) over the roots theta of P_m
QNEST(D, mm) = { my(H = HQ(D, mm), H1 = HQ(D, mm + 1), K1, rt, mx = 0.);
  K1 = polcoef(H1, 0); rt = polroots((H - polcoef(H, 0))/c);
  for (i = 1, #rt, mx = max(mx, abs(subst(H1, c, rt[i])/K1)));
  mx };
\\ the exponential rate of |H_m|/K_m at the points c = (m+1)((2-D) +- 2i sqrt(D-1)), by a saddle-point heuristic
GCB(D) = ((D - 1)/2.)*log(D - 1.) - (D/2.)*log(D) + 1;
{ my(bad = 0, tot = 0, x, w, w2 = 0., H, K, la, lb);
  \\ Q3: an observation, not used in any proof
  foreach ([3, 4, 10, 100], D, w = 0.;
    for (mm = 1, 30, tot++; default(realprecision, 60 + 2*mm); x = QNEST(D, mm); if (x >= 1, bad++); w = max(w, x));
    print("   D = ", D, ", m = 1..30: the largest |H_(m+1)|/K_(m+1) at a root of P_m is ", strprintf("%.6f", w)));
  default(realprecision, 700); tot++; x = QNEST(4, 200); if (x >= 1, bad++);
  print("   D = 4, m = 200: the largest value is ", strprintf("%.6f", x));
  for (mm = 1, 30, default(realprecision, 60 + 2*mm); w2 = max(w2, QNEST(2, mm)));
  tot++; if (w2 <= 1, bad++);
  print("   D = 2, m = 1..30: the largest value is ", strprintf("%.4f", w2), ", so the inequality fails for D = 2");
  default(realprecision, 1300); tot++; x = QNEST(3, 400); if (x <= 1, bad++);
  print("   D = 3, m = 400: the largest value is ", strprintf("%.4f", x), ", so the inequality fails for D = 3");
  \\ the rate at the branch point against the heuristic value, at D = 3, m = 400 and at D = 4, m = 200
  H = HQ(3, 400); K = polcoef(H, 0); la = log(abs(subst(H, c, 401*(-1 + 2*I*sqrt(2.)))/K))/401;
  default(realprecision, 700);
  H = HQ(4, 200); K = polcoef(H, 0); lb = log(abs(subst(H, c, 201*(-2 + 2*I*sqrt(3.)))/K))/201;
  tot++; if (GCB(2) <= 0 || GCB(3) <= 0 || GCB(4) >= 0 || GCB(24) >= 0 || abs(la - GCB(3)) > 0.01 || abs(lb - GCB(4)) > 0.01, bad++);
  print("   heuristic rate g: g(2) = ", strprintf("%.4f", GCB(2)), ", g(3) = ", strprintf("%.4f", GCB(3)), ", g(4) = ", strprintf("%.4f", GCB(4)), ", g(24) = ", strprintf("%.4f", GCB(24)), "; measured ", strprintf("%.4f", la), " at D = 3, m = 400 and ", strprintf("%.4f", lb), " at D = 4, m = 200");
  default(realprecision, 38);
  report("Q3 observation in floating point: at every root of P_m the polynomial H_(m+1) = c P_(m+1) + K_(m+1) is smaller in absolute value than K_(m+1), for D = 3, 4, 10, 100 and m = 1..30 and for D = 4, m = 200; it fails for D = 2 and for D = 3 at m = 400", tot, bad); }
{ my(rej = 0, v);
  \\ Q4: negative controls
  default(realprecision, 115);
  v = QCIRC(128*5, 5); if (v[9] > 1/2, rej++);
  default(realprecision, 38);
  if (divrem(subst(ALB[4][2], nn, 4), LG(4, y), c)[2] != 0, rej++);
  if (WPP(40, 100) < (39*100 + 41)^154, rej++);
  if (polresultant(PN(2, 0, 3), PN(2, 0, 4), c) == 0, rej++);
  print("Q4 negative controls rejected: ", rej, " of 4");
  if (rej != 4, FAIL++); }

print("Part R.  A disc for the roots; the primes above m+D-1 dividing K_m from 6D on");
{ my(bad = 0, tot = 0, p0, p1, t, q, Q, H, rt, rp, w1 = 0., w2 = 0., w3 = 0.);
  \\ R1: the identity G(k+1, y-1) = (c+y-k-1) G(k, y) + k y G(k-1, y+1)
  for (k = 1, 30, tot++; if (LG(k + 1, y - 1) != (c + y - k - 1)*LG(k, y) + k*y*LG(k - 1, y + 1), bad++));
  \\ the recurrence with diagonal 2k-Q and products -k(Q+1-k) of the off-diagonal entries gives H_m = c P_m + K_m, exactly
  foreach (concat([2..12], [5/2, 7/3, 129/4]), D, for (mm = 1, 30, tot++; q = (D - 1)*mm + 2; Q = q + mm;
    p0 = 1; p1 = c + Q;
    for (k = 1, mm, t = (c - (2*k - Q))*p1 + k*(Q + 1 - k)*p0; p0 = p1; p1 = t);
    if (p1 != HQ(D, mm) || p1 != c*PN(2, D, mm) + prod(i = 0, mm, q + i), bad++)));
  \\ in floating point: the zeros of H_m in the disc of radius Q and left of m-q, the roots of P_m in the disc of radius 2Q
  default(realprecision, 60);
  foreach ([2, 3, 4, 10, 40, 100, 5/2], D, foreach ([1, 2, 5, 12, 30, 60], mm, tot++;
    q = (D - 1)*mm + 2; Q = q + mm; rt = polroots(HQ(D, mm)); rp = polroots(PN(2, D, mm));
    for (i = 1, #rt, if (abs(rt[i]) > Q || real(rt[i]) > mm - q, bad++); w1 = max(w1, abs(rt[i])/Q));
    for (i = 1, #rp, if (abs(rp[i]) > 2*Q, bad++); w2 = max(w2, abs(rp[i])/(2*Q)); w3 = max(w3, abs(rp[i])/q))));
  print("   at 42 pairs (D, m): the largest |zero of H_m|/Q is ", UP3(w1), "; the largest |root of P_m|/(2Q) is ", UP3(w2), "; the largest |root of P_m|/q is ", UP3(w3));
  default(realprecision, 38);
  report("R1 the disc: a three-term identity for G (k = 1..30); the recurrence of the tridiagonal matrix gives H_m (D = 2..12 and three rational D, m = 1..30); the zeros of H_m and the roots of P_m at 42 pairs, in floating point", tot, bad); }
{ my(bad = 0, tot = 0, b, s, sg, v);
  \\ R2: the sum of |coefficient| (2 sigma)^k of b_r is at most (3.6 (sigma + r))^r, exactly
  for (r = 1, RMAX, for (q = 1, 30, for (M = 0, 30, tot++; b = alb(-q, -M, r)[2]; s = q + M;
    if (sum(k = 0, poldegree(b), abs(polcoef(b, k)) * (2*s)^k) > (36*(s + r)/10)^r, bad++))));
  \\ an observation that no proof uses: the coefficients of b alternate in sign
  for (D = 3, 40, foreach ([1, 2, D, 4*D], mm, tot++; b = alb(-((D - 1)*mm + 2), -(mm + 1), D - 1)[2];
    v = Vec(b); sg = sign(v[#v]);
    for (i = 0, #v - 1, if (sign(v[#v - i]) != sg*(-1)^i, bad++; break))));
  report("R2 the polynomial b on the disc: its majorant at the radius 2 sigma against (3.6 (sigma + r))^r (r = 1..9, q = 1..30, M = 0..30); alternating signs of its coefficients (D = 3..40, four orders each)", tot, bad); }
\\ the lower bound of the proof of the proposition for ln W+ - (D-1) ln(3.6 (Dm+D+2))
PHIR(D, mm) = (mm + 1)*(log(D - 1.) - 0.01624) - 1.01624*(D - 2) - 3 - log(mm + 1.)/2 - 2.51012*sqrt(D*mm + 2.) - (D - 1)*log(3.6*(D*mm + D + 2));
{ my(bad = 0, tot = 0, q, Q, U, Y, Wp, W, lw, lo, th, B, hat, b, last, rmin = 10.^9, rmax = 0., dmin, dmax, ii = 0,
    la = vector(4), lb = vector(4), lc = vector(4), ld = vector(4), fl = vector(4));
  \\ R3: the lemma with the exact values of theta and pi, and PHIR below the true difference, at six orders for each D = 3..60
  for (D = 3, 60, foreach ([1, 2, D, 2*D, 6*D, 10*D], mm, tot++; q = (D - 1)*mm + 2; U = D*mm + 2; Y = mm + D - 1;
    Wp = WPP(D, mm); lw = log(Wp); th = 0.; forprime (p = 2, Y, th += log(p));
    lo = (mm + 1)*log(q) - lngamma(mm + 2) - th - primepi(sqrtint(U))*log(U);
    if (lw < lo - 1e-9 || lw - (D - 1)*log(3.6*(D*mm + D + 2)) < PHIR(D, mm), bad++)));
  \\ PHIR increases with the order from 2D on; its values at 6D and at 4D against the bounds of the proof
  for (D = 24, 100, tot++; for (mm = 2*D, 12*D, if (PHIR(D, mm + 1) <= PHIR(D, mm), bad++; break)));
  for (D = 24, 5000, tot++; if (PHIR(D, 6*D) <= 0 || PHIR(D, 6*D) < 4*D*log(D) - 10.61*D, bad++));
  for (D = 100, 5000, tot++; if (PHIR(D, 4*D) <= 0 || PHIR(D, 4*D) < 2*D*log(D) - 8.82*D, bad++));
  print("   PHIR(24, 144) = ", strprintf("%.1f", PHIR(24, 144)), "; PHIR(100, 400) = ", strprintf("%.1f", PHIR(100, 400)), "; PHIR(24, 96) = ", strprintf("%.1f", PHIR(24, 96)), "; PHIR(81, 324) = ", strprintf("%.1f", PHIR(81, 324)), "; PHIR(82, 328) = ", strprintf("%.1f", PHIR(82, 328)));
  \\ the last order from 2D to 6D with PHIR <= 0
  foreach ([24, 100, 1000, 3000, 10000], D, tot++; last = 0;
    for (mm = 2*D, 6*D, if (PHIR(D, mm) <= 0, last = mm));
    if (last >= 6*D || (D >= 100 && last >= 4*D), bad++);
    print("   D = ", D, ": PHIR <= 0 last at the order ", last, " = ", strprintf("%.3f", 1.*last/D), " D"));
  \\ exactly, for 24 <= D <= 100: the last order up to 6D+40 with W+ <= (3.6 (Dm+D+2))^(D-1)
  for (D = 24, DMAXP, tot++; last = 0;
    for (mm = 1, 6*D + 40, if (10^(D - 1) * WPP(D, mm) <= (36*(D*mm + D + 2))^(D - 1), last = mm));
    if (last >= 6*D || (D == 100 && last >= 4*D), bad++);
    if (last/D < rmin, rmin = last/D; dmin = D); if (last/D > rmax, rmax = last/D; dmax = D));
  print("   for D = 24..100 the last order up to 6D+40 with W+ <= (3.6 (Dm+D+2))^(D-1) lies between ", strprintf("%.3f", 1.*rmin), " D (at D = ", dmin, ") and ", strprintf("%.3f", 1.*rmax), " D (at D = ", dmax, ")");
  \\ the last order up to 8D below the bound, for W and W+, with the majorant of b at the radius 2Q and with (3.6 (Dm+D+2))^(D-1)
  foreach ([24, 40, 60, 100], D, tot++; ii++;
    for (mm = 1, 8*D, q = (D - 1)*mm + 2; Q = q + mm; b = alb(-q, -(mm + 1), D - 1)[2];
      hat = sum(k = 0, D - 2, abs(polcoef(b, k)) * (2*Q)^k); B = (36*(D*mm + D + 2))^(D - 1);
      W = WPR(D, mm)[1]; Wp = WPP(D, mm);
      if (abs(subst(b, c, -2*Q)) != hat || 10^(D - 1)*hat > B || Wp % W != 0, bad++);
      if (W <= hat, la[ii] = mm); if (Wp <= hat, lb[ii] = mm);
      if (10^(D - 1)*W <= B, lc[ii] = mm); if (10^(D - 1)*Wp <= B, ld[ii] = mm));
    \\ no bound of this kind can hold where (m+1)(1 + ln D) <= (D-1) ln(Dm)
    for (mm = 1, 8*D, if ((mm + 1)*(1 + log(D)) <= (D - 1)*log(D*mm), fl[ii] = mm));
    print("   D = ", D, ": last order up to 8D with W <= max |b| on the disc: ", la[ii], "; with W+ <= max |b|: ", lb[ii], "; with W <= (3.6 (Dm+D+2))^(D-1): ", lc[ii], "; with W+ <= the same: ", ld[ii], "; last order with (m+1)(1 + ln D) <= (D-1) ln(Dm): ", fl[ii]));
  tot++; if ([la, lb, lc, ld] != [[79, 129, 198, 324], [53, 89, 134, 224], [82, 138, 202, 339], [61, 95, 142, 235]], bad++);
  tot++; for (i = 1, 4, if (fl[i] >= lb[i], bad++));
  report("R3 the product W+ of the primes above m+D-1 dividing K_m: the lower bound of the lemma and PHIR (D = 3..60); PHIR increasing from 2D on, positive at 6D for D = 24..5000 and at 4D for D = 100..5000; exactly, W+ above the bound from the last order found up to 6D+40 for D = 24..100; the last orders below the bounds for D = 24, 40, 60, 100", tot, bad); }
{ my(rej = 0, q, Q, rp, w = 0., p0, p1, t, b);
  \\ R4: negative controls
  q = 99*30 + 2; Q = q + 30; rp = polroots(PN(2, 100, 30)); for (i = 1, #rp, w = max(w, abs(rp[i]))); if (w > Q, rej++);
  q = 2*5 + 2; Q = q + 5 + 1; p0 = 1; p1 = c + Q;
  for (k = 1, 5, t = (c - (2*k - Q))*p1 + k*(Q + 1 - k)*p0; p0 = p1; p1 = t);
  if (p1 != HQ(3, 5), rej++);
  q = 23*96 + 2; b = alb(-q, -97, 23)[2];
  if (sum(k = 0, 22, abs(polcoef(b, k)) * (2*(q + 97))^k) > (15*(q + 97 + 23)/10)^23, rej++);
  if (10^23 * WPP(24, 61) <= (36*(24*61 + 26))^23, rej++);
  print("R4 negative controls rejected: ", rej, " of 4");
  if (rej != 4, FAIL++); }

print("Part S.  The matrix A_n and its traces; the root circles of two consecutive orders; real top degrees from 63 on");
\\ a real matrix similar to A_n = 1 + T_n/(nD): diagonal (2j-2)/(nD) for j = 0..n, entries 1 above the diagonal,
\\ entries -j(Dn+3-j)/(nD)^2 below it
SAR(D, no) = matrix(no + 1, no + 1, i, j, if (i == j, (2*i - 4)/(no*D), if (j == i + 1, 1, if (i == j + 1, -(j*(D*no + 3 - j))/(no*D)^2, 0))));
\\ the coefficients l_1..l_K of L_n(s) = log det(1 - s A_n)/(n+1): l_k = -tr(A_n^k)/(k(n+1))
SELL(D, no, K) = { my(A = SAR(D, no), X = matid(no + 1), v = vector(K)); for (k = 1, K, X = X*A; v[k] = -trace(X)/(k*(no + 1))); v };
{ my(bad = 0, tot = 0, A, v, v1, fr, dg);
  \\ S1, exact: the characteristic polynomial of A_n gives H_n; l_1, l_2 and their differences; the sum of the
  \\ squares of the entries of A_n; the diagonal of A_(n+1) - (A_n + 0)
  foreach (concat([2, 3, 7, 24, 64, 110], [5/2, 129/4]), D, for (no = 1, 14, tot++;
    A = SAR(D, no);
    if ((no*D)^(no + 1) * subst(charpoly(A, 'z), 'z, 1 + c/(no*D)) != HQ(D, no), bad++);
    v = SELL(D, no, 2); v1 = SELL(D, no + 1, 2);
    if (v[1] != -1/D + 2/(no*D) || v[2] != 1/(2*D) - (no - 1)*(no - 2)/(no^2*D^2), bad++);
    if (v1[1] - v[1] != -2/(no*(no + 1)*D) || v1[2] - v[2] != -(no - 1)*(3*no + 2)/(no^2*(no + 1)^2*D^2), bad++);
    fr = sum(j = 0, no, ((2*j - 2)/(no*D))^2) + 2*sum(j = 1, no, j*(D*no + 3 - j)/(no*D)^2);
    if (fr != (no + 1)*(1/D + (2/3)*(1 + (6 - no)/no^2)/D^2) || (no >= 4 && fr > (no + 1)*(1/D + 3/(4*D^2))), bad++);
    dg = sum(j = 0, no, abs((2*j - 2)/((no + 1)*D) - (2*j - 2)/(no*D))) + 2*no/((no + 1)*D);
    if (dg != (3*no^2 - no + 2)/(no*(no + 1)*D) || dg > 3/D, bad++)));
  report("S1 the matrix A_n, exactly: its characteristic polynomial against H_n, the coefficients l_1 and l_2 and their differences, the sum of the squares of its entries and its bound from n = 4 on, the diagonal of A_(n+1) - A_n (eight values of D, n = 1..14)", tot, bad); }
\\ the constants a, e_1, epsilon, f of the lemma on the size of A_n (D >= 24, n >= 4)
SCO(D) = [2/D + 2/sqrt(D), 3/D + 2.81/sqrt(D), 2*sqrt(D + 1/16)/D, (4*D + 3)/(16*D + 1)];
\\ the largest singular value and the sum of the singular values of a complex square matrix
SSV(E) = { my(N = matsize(E)[1], R, sv);
  R = matrix(2*N, 2*N, i, j, if ((i - 1) \ N == (j - 1) \ N, real(E[(i - 1) % N + 1, (j - 1) % N + 1]),
    if (i <= N, -imag(E[(i - 1) % N + 1, (j - 1) % N + 1]), imag(E[(i - 1) % N + 1, (j - 1) % N + 1]))));
  sv = qfjacobi(mattranspose(R)*R)[1];
  [sqrt(vecmax(sv)), sum(i = 1, #sv, sqrt(max(sv[i], 0)))/2] };
\\ the complex symmetric matrix A_n in floating point
SCA(D, no) = matrix(no + 1, no + 1, i, j, if (i == j, (2*i - 4.)/(no*D), if (abs(i - j) == 1, I*sqrt(min(i, j)*(D*no + 3. - min(i, j)))/(no*D), 0.)));
{ my(bad = 0, tot = 0, co, a, e1, ep, f, K = 24, v, v1, A, A1, E, sA, sE, rt, rho, w = vector(5));
  \\ S2, floating point: the norm of A_n, the trace norm of A_(n+1) - (A_n + 0), the spectral radius, and the
  \\ bounds for l_k and for l_k(n+1) - l_k(n), 3 <= k <= 24
  default(realprecision, 60);
  foreach ([24, 64, 110, 1000, 129/4], D, co = SCO(D); a = co[1]; e1 = co[2]; ep = co[3]; f = co[4];
    foreach ([4, 5, 12, 30, 60], no, tot++;
      v = SELL(D, no, K); v1 = SELL(D, no + 1, K);
      A = SCA(D, no); A1 = SCA(D, no + 1);
      E = matrix(no + 2, no + 2, i, j, A1[i, j] - if (i <= no + 1 && j <= no + 1, A[i, j], 0));
      sA = max(SSV(A)[1], SSV(A1)[1]); sE = SSV(E)[2];
      rt = polroots(HQ(D, no)); rho = vecmax(vector(#rt, i, abs(1 + rt[i]/(no*D))));
      if (sA > a || sE > e1 || rho > ep, bad++);
      w[1] = max(w[1], sA/a); w[2] = max(w[2], sE/e1); w[3] = max(w[3], rho/ep);
      for (k = 3, K,
        if (abs(v[k]) > f*ep^k/k || abs(v1[k]) > f*ep^k/k || abs(v1[k] - v[k]) > (e1*a^(k - 1) + f*ep^k/k)/(no + 2), bad++);
        w[4] = max(w[4], abs(v[k])*k/(f*ep^k));
        w[5] = max(w[5], abs(v1[k] - v[k])*(no + 2)/(e1*a^(k - 1) + f*ep^k/k)))));
  print("   at 25 pairs (D, n), the largest ratios to the bounds: norm of A_n ", UP3(w[1]), "; trace norm of the difference ", UP3(w[2]), "; spectral radius ", UP3(w[3]), "; |l_k| ", UP3(w[4]), "; |l_k(n+1) - l_k(n)| ", UP3(w[5]));
  default(realprecision, 38);
  report("S2 the size of A_n in floating point: norm, trace norm of A_(n+1) - A_n, spectral radius, and the bounds for l_k and its difference for 3 <= k <= 24 (D = 24, 64, 110, 1000, 129/4 and n = 4, 5, 12, 30, 60)", tot, bad); }
\\ the sums over k >= 3 of x^k, k x^k and k^2 x^k
SU1(x) = x^3/(1 - x);
SU2(x) = x^3*(3 - 2*x)/(1 - x)^2;
SU3(x) = x^3*(9 - 11*x + 4*x^2)/(1 - x)^3;
\\ the constants of the theorem: [X, r, beta, gamma, omega, chi, rho], or 0 if a side condition fails
SCH(D, no) = { my(co = SCO(D), a = co[1], e1 = co[2], ep = co[3], f = co[4], lA, lR, r, be, ga, eta, dA, dR, rho, l1, lW, ka);
  if (2*ep >= 1, return(0));
  r = 1/(1 - 2*ep);
  lA = 2/(no*D) + 4/D^2 + f*SU2(ep);
  for (it = 1, 4, if (ep*r >= 1, return(0));
    lR = 2/(no*D) + 2*r/D^2 + f*SU1(ep*r)/r;
    if (r*lR >= 1, return(0));
    r = min(r, exp(((1 + r)^2/(2*D) + 2*lA)/(1 - r*lR))));
  if (a*r >= 1, return(0));
  lR = 2/(no*D) + 2*r/D^2 + f*SU1(ep*r)/r;
  if (r*lR >= 1, return(0));
  be = (r^2/(2*D) + lA*r/2)/(1 - r*lR); ga = 2*be*r^2; eta = 1/2 + be*r;
  dA = 2/(no*(no + 1)*D) + 12/(no^2*D^2) + (e1*SU3(a)/a + f*SU2(ep))/(no + 2);
  dR = 2/(no*(no + 1)*D) + 6*r/(no^2*D^2) + (e1*SU2(a*r)/(a*r) + f*SU1(ep*r)/r)/(no + 2);
  rho = 1/r - (1 + r)/(no + 1); if (rho <= 0, return(0));
  rho = 1/rho; if (ep*rho >= 1, return(0));
  l1 = 2/((no + 1)*D) + 2/D^2 + f*SU1(ep);
  lW = 4*rho^2/((no + 1)*D) + 6*rho^3/D^2 + f*rho*(SU2(ep*rho) + SU1(ep*rho));
  ka = dA*r/2 + dR*r*be + (rho^3/D + l1*eta + lW)/(no + 1);
  [2*(no + 1)^2*ka*r^2/no + (3 + 1/no)*ga, r, be, ga, eta, ka, rho] };
\\ The same chain in exact rational arithmetic for a rational D, with every intermediate result rounded up to
\\ 30 decimals.  Each number of the chain is a non-decreasing function of a, e_1, epsilon and of the numbers
\\ before it, so the result is an upper bound for X; 0 if a side condition fails for the upper bounds.
SUP(x) = ceil(x*10^30)/10^30;
\\ a rational lower and a rational upper bound for the square root of a positive rational
SQL(x) = sqrtint(floor(x*10^60))/10^30;
SQU(x) = (sqrtint(floor(x*10^60)) + 1)/10^30;
\\ an upper bound for exp(x), for a rational 0 <= x < 1: the remainder after x^24/24! is at most x^25/(25! (1-x))
SEXU(x) = SUP(sum(j = 0, 24, x^j/j!) + x^25/(25!*(1 - x)));
SCHU(D, no) = { my(a, e1, ep, f, lA, lR, r, be, ga, eta, dA, dR, rho, l1, lW, ka, tau);
  a = SUP(2/D + 2/SQL(D)); e1 = SUP(3/D + (281/100)/SQL(D)); ep = SUP(2*SQU(D + 1/16)/D); f = (4*D + 3)/(16*D + 1);
  if (2*ep >= 1, return(0));
  r = SUP(1/(1 - 2*ep));
  lA = SUP(2/(no*D) + 4/D^2 + f*SU2(ep));
  for (it = 1, 4, if (ep*r >= 1, return(0));
    lR = SUP(2/(no*D) + 2*r/D^2 + f*SU1(ep*r)/r);
    if (r*lR >= 1, return(0));
    tau = SUP(((1 + r)^2/(2*D) + 2*lA)/(1 - r*lR));
    if (tau < 1, r = min(r, SEXU(tau))));
  if (a*r >= 1, return(0));
  lR = SUP(2/(no*D) + 2*r/D^2 + f*SU1(ep*r)/r);
  if (r*lR >= 1, return(0));
  be = SUP((r^2/(2*D) + lA*r/2)/(1 - r*lR)); ga = 2*be*r^2; eta = 1/2 + be*r;
  dA = SUP(2/(no*(no + 1)*D) + 12/(no^2*D^2) + (e1*SU3(a)/a + f*SU2(ep))/(no + 2));
  dR = SUP(2/(no*(no + 1)*D) + 6*r/(no^2*D^2) + (e1*SU2(a*r)/(a*r) + f*SU1(ep*r)/r)/(no + 2));
  rho = 1/r - (1 + r)/(no + 1); if (rho <= 0, return(0));
  rho = SUP(1/rho); if (ep*rho >= 1, return(0));
  l1 = SUP(2/((no + 1)*D) + 2/D^2 + f*SU1(ep));
  lW = SUP(4*rho^2/((no + 1)*D) + 6*rho^3/D^2 + f*rho*(SU2(ep*rho) + SU1(ep*rho)));
  ka = SUP(dA*r/2 + dR*r*be + (rho^3/D + l1*eta + lW)/(no + 1));
  2*(no + 1)^2*ka*r^2/no + (3 + 1/no)*ga };
\\ at the roots of P_n, with z = 1 + c/(nD), t = log |z|, z' = 1 + c/((n+1)D) and
\\ t* = Re(L_(n+1)(1) - L_(n+1)(1/z')) = log |z'| - log(|H_(n+1)(c)|/K_(n+1))/(n+2): the largest values of
\\ max(|z|, 1/|z|), |t|/|z-1|^2, |e^(2t)-1|/|z-1|^2, |Re(z-1)|/|z-1|^2, |t*-t|/|z-1|^2,
\\ |V| n/|u|^2 and |V|/|2 Re u| for V = (n+1)^2 (e^(2t*)-1) - n^2 (e^(2t)-1), and the least |2 Re u| n/|u|^2
SRT(D, no) = { my(H1 = HQ(D, no + 1), K1 = polcoef(H1, 0), rt = polroots(PN(2, D, no)), u, z, zp, t, ts, V, d2, w = vector(8));
  w[8] = 10.^9;
  for (i = 1, #rt, u = rt[i]/D; z = 1 + u/no; zp = 1 + u/(no + 1); t = log(abs(z)); d2 = norm(z - 1);
    ts = log(abs(zp)) - log(abs(subst(H1, c, rt[i]))/K1)/(no + 2);
    V = (no + 1)^2*(exp(2*ts) - 1) - no^2*(exp(2*t) - 1);
    w[1] = max(w[1], max(abs(z), 1/abs(z)));
    w[2] = max(w[2], abs(t)/d2);
    w[3] = max(w[3], abs(exp(2*t) - 1)/d2);
    w[4] = max(w[4], abs(real(z - 1))/d2);
    w[5] = max(w[5], abs(ts - t)/d2);
    w[6] = max(w[6], abs(V)*no/norm(u));
    w[7] = max(w[7], abs(V)/abs(2*real(u)));
    w[8] = min(w[8], abs(2*real(u))*no/norm(u)));
  w };
{ my(bad = 0, tot = 0, ch, w, mx = vector(7));
  \\ S3, floating point: the constants of the theorem against the values at the roots of P_n
  default(realprecision, 100);
  foreach ([64, 110, 1000, 257/4], D, foreach ([4, 5, 12, 30, 60], no, tot++;
    ch = SCH(D, no); w = SRT(D, no);
    if (ch == 0 || w[1] > ch[2] || w[2] > ch[3] || w[3] > ch[4] || w[4] > ch[5] || w[5] > ch[6] || w[6] > ch[1] - ch[4] || w[8] < 1 - ch[4] || w[7] >= 1, bad++);
    if (ch != 0, mx[1] = max(mx[1], (w[1] - 1)/(ch[2] - 1)); for (i = 2, 5, mx[i] = max(mx[i], w[i]/ch[i + 1])); mx[6] = max(mx[6], w[6]/(ch[1] - ch[4])); mx[7] = max(mx[7], w[7]))));
  print("   at 20 pairs (D, n) with D >= 64, the largest ratios of the values at the roots to the constants: r-1 ", UP3(mx[1]), "; beta ", UP3(mx[2]), "; gamma ", UP3(mx[3]), "; omega ", UP3(mx[4]), "; chi ", UP3(mx[5]), "; the bound for |V| ", UP3(mx[6]), "; the largest |V|/|2 Re u| is ", UP3(mx[7]));
  \\ observations below the range of the theorem: the values at the roots only
  foreach ([[24, 4], [24, 60], [24, 120], [10, 60], [4, 60], [3, 60]], pr, tot++; w = SRT(pr[1], pr[2]);
    if ((pr[1] >= 10 && w[7] >= 1) || (pr[1] <= 4 && w[7] < 1), bad++);
    print("   D = ", pr[1], ", n = ", pr[2], ": largest |t| D/|z-1|^2 = ", UP3(w[2]*pr[1]), "; largest |t*-t| D n/|z-1|^2 = ", UP3(w[5]*pr[1]*pr[2]), "; largest |V| n D/|u|^2 = ", UP3(w[6]*pr[1]), "; least |2 Re u| n/|u|^2 = ", strprintf("%.3f", w[8]), "; largest |V|/|2 Re u| = ", UP3(w[7])));
  default(realprecision, 38);
  report("S3 the constants of the theorem against the values at the roots of P_n in floating point (D = 64, 110, 1000, 257/4 and n = 4, 5, 12, 30, 60); the values at the roots at six pairs with D <= 24", tot, bad); }
{ my(bad = 0, tot = 0, x, x1, xu, th = vector(6), n0 = [4, 5, 8, 30, 200, 0], D);
  \\ S4: the number X of the theorem at the pairs of the proposition: exact upper bounds, and the values in floating
  \\ point; its monotony and the least integer D with X < 1, in floating point
  foreach ([[105, 4], [65, 30], [63, 200], [512, 4]], pr, tot++; xu = SCHU(pr[1], pr[2]); x = SCH(pr[1], pr[2]);
    if (xu == 0 || type(xu) != "t_FRAC" || xu >= 1 || x == 0 || xu < x[1] || xu - x[1] > 10.^-20, bad++);
    print("   D = ", pr[1], ", n = ", pr[2], ": X <= ", ceil(xu*10^6), "/10^6, in exact rational arithmetic with every step rounded up"));
  foreach ([[105, 4], [65, 30], [63, 200]], pr, tot++; D = pr[1]; x = SCH(D, pr[2]); if (x == 0 || x[1] >= 1, bad++);
    print("   D = ", D, ", n = ", pr[2], ": a = ", UP3(SCO(D)[1]), ", e_1 = ", UP3(SCO(D)[2]), ", epsilon = ", UP3(SCO(D)[3]), ", f = ", UP3(SCO(D)[4]), ", r = ", UP3(x[2]), ", beta D = ", UP3(D*x[3]), ", gamma D = ", UP3(D*x[4]), ", omega = ", UP3(x[5]), ", chi D n = ", UP3(D*pr[2]*x[6]), ", rho = ", UP3(x[7]), ", X = ", UP3(x[1])));
  tot++; x = SCH(512, 4); if (x == 0 || x[1] >= 1, bad++);
  print("   D = 512, n = 4: X = ", UP3(x[1]));
  \\ X does not increase with the order
  foreach ([64, 110, 1000], D, tot++; x = SCH(D, 8)[1];
    for (no = 9, 600, x1 = SCH(D, no)[1]; if (x1 > x, bad++; break); x = x1));
  \\ X does not increase with D
  foreach ([4, 30, 200], no, tot++; x = SCH(110, no)[1];
    for (D = 111, 3000, x1 = SCH(D, no)[1]; if (x1 > x, bad++; break); x = x1));
  for (i = 1, 6, tot++; D = 40;
    while (1, x = SCH(D, if (n0[i], n0[i], 16*D)); if (x != 0 && x[1] < 1, break); D++);
    th[i] = D);
  if (th != [105, 89, 74, 65, 63, 63], bad++);
  print("   the least integer D with X < 1 for n = 4, 5, 8, 30, 200 and for n = 16 D: ", th);
  report("S4 the number X of the theorem: exact upper bounds below 1 at D = 105, n = 4, at D = 65, n = 30, at D = 63, n = 200 and at D = 512, n = 4, and the same in floating point; in floating point, not increasing with n (D = 64, 110, 1000, n = 8..600) or with D (n = 4, 30, 200, D = 110..3000); the least integer D with X < 1 at six orders", tot, bad); }
{ my(rej = 0, x, A, A1, E, w);
  \\ S5: negative controls
  x = SCH(60, 960); if (x == 0 || x[1] >= 1, rej++);
  x = SCHU(62, 200); if (x == 0 || x >= 1, rej++);
  A = SCA(110, 30); A1 = SCA(110, 31);
  E = matrix(32, 32, i, j, A1[i, j] - if (i <= 31 && j <= 31, A[i, j], 0));
  if (SSV(E)[2] > SCO(110)[2]/2, rej++);
  if (SELL(7, 5, 2)[2] != 1/14 + 12/(25*49), rej++);
  default(realprecision, 100);
  w = SRT(3, 60); if (w[7] >= 1, rej++);
  default(realprecision, 38);
  print("S5 negative controls rejected: ", rej, " of 5");
  if (rej != 5, FAIL++); }

print("Part T.  Exact trace polynomials and the chord between two consecutive orders; top degrees 24 to 99 from the order 200 on");
\\ W_n = n D A_n: rows and columns 0..n, diagonal 2j-2, entries next to the diagonal 1 above and -j(Dn+3-j) below
TKT = 16;
TW(D, no) = matrix(no + 1, no + 1, i, j, if (i == j, 2*i - 4, if (j == i + 1, 1, if (i == j + 1, -j*(D*no + 3 - j), 0))));
\\ det(1 - s W_n) modulo s^(K+1), by the recurrence of the leading minors
TPSI(D, no, K) = { my(p0 = 1 + O('tqs^(K + 1)), p1 = 1 + 2*'tqs + O('tqs^(K + 1)), t);
  for (j = 1, no, t = (1 - (2*j - 2)*'tqs)*p1 + j*(D*no + 3 - j)*'tqs^2*p0; p0 = p1; p1 = t);
  p1 };
\\ the traces of W_n^k for k = 1..K, from -log det(1 - s W) = sum_k tr(W^k) s^k / k
TTR(D, no, K) = { my(lg = log(TPSI(D, no, K))); vector(K, k, -k*polcoef(lg, k)) };

{ my(bad = 0, tot = 0, W, X, v);
  \\ T1: the matrix gives the moment polynomial, and the traces from the series are those of the matrix powers
  foreach ([[24, 5], [25, 9], [7, 6], [99, 12], [40, 17]], pr, tot++;
    W = TW(pr[1], pr[2]);
    if (subst(charpoly(W, 'tqx), 'tqx, c + pr[2]*pr[1]) != HQ(pr[1], pr[2]), bad++);
    v = TTR(pr[1], pr[2], TKT); X = matid(pr[2] + 1);
    for (k = 1, TKT, X = X*W; if (trace(X) != v[k], bad++)));
  report("T1 det(c + nD - W_n) = H_n(c), and the traces from the series are those of the matrix powers", tot, bad); }

\\ for one D: the polynomials tr(W_n^k)/(n+1) in n, by interpolation at n = 16..17+k, with checks at the other
\\ orders n <= 60 and at n = 200, 201, 1000, and with the division by n+1
TN0 = 16; TN1 = 60;
TPOL(D) = { my(tr = vector(TN1, no, TTR(D, no, TKT)), big = [200, 201, 1000], trb = vector(#big, i, TTR(D, big[i], TKT)), v = vector(TKT), P, bs = 0, bl = 0, bb = 0, bd = 0);
  for (k = 1, TKT, P = polinterpolate(vector(k + 2, i, TN0 + i - 1), vector(k + 2, i, tr[TN0 + i - 1][k]), 'tqn);
    if (poldegree(P) > k + 1, bd++);
    for (no = 1, TN0 - 1, if (subst(P, 'tqn, no) != tr[no][k], bs++));
    for (no = TN0 + k + 2, TN1, if (subst(P, 'tqn, no) != tr[no][k], bl++));
    for (i = 1, #big, if (subst(P, 'tqn, big[i]) != trb[i][k], bb++));
    if (P % ('tqn + 1) != 0, bd++);
    v[k] = P \ ('tqn + 1));
  [v, bs, bl, bb, bd] };
\\ the coefficients a_j of l_k(n) = sum_j a_j n^(-j), and the bounds mu_k, eta_k for the orders n >= N
TAB(D, q, N) = { my(A = vector(TKT), B = vector(TKT), a);
  for (k = 1, TKT, a = vector(k + 1, j, -polcoef(q[k], k - (j - 1))/(k*D^k));
    A[k] = D*sum(j = 0, k, abs(a[j + 1])/N^j); B[k] = D*sum(j = 0, k, j*abs(a[j + 1])/N^j));
  [A, B] };

TDL = 24; TDH = 99; TNB = 200;
TAV = vector(TDH); TBV = vector(TDH); TQV = vector(TDH); TSV = vector(TDH);
{ my(bs = 0, bl = 0, bb = 0, bd = 0, x, ab);
  \\ T2: the trace polynomials for 24 <= D <= 99 and k <= 16
  for (D = TDL, TDH, x = TPOL(D); TQV[D] = x[1]; bs += x[2]; bl += x[3]; bb += x[4]; bd += x[5];
    ab = TAB(D, x[1], TNB); TAV[D] = ab[1]; TBV[D] = ab[2]);
  print("   values that differ from the interpolating polynomial: ", bs, " at n < 16, ", bl, " at 18+k <= n <= 60, ", bb, " at n = 200, 201, 1000; degree above k+1 or division by n+1 not exact: ", bd);
  report("T2 the 1216 polynomials tr(W_n^k) for 24 <= D <= 99, k <= 16: interpolation at k+2 orders, the values at the other orders n <= 60 and at n = 200, 201, 1000, the exact division by n+1", (TDH - TDL + 1)*TKT, bs + bl + bb + bd); }

{ my(bad = 0, tot = 0, q);
  \\ T3: the first two coefficients are those of the lemma on the coefficients
  for (D = TDL, TDH, tot++; q = TQV[D];
    if (-q[1]/(D*'tqn) != -1/D + 2/('tqn*D), bad++);
    if (-q[2]/(2*D^2*'tqn^2) != 1/(2*D) - ('tqn - 1)*('tqn - 2)/('tqn^2*D^2), bad++));
  report("T3 l_1 and l_2 from the trace polynomials are those of the note", tot, bad); }

\\ the sums of y^k, k y^k and k^2 y^k over k >= N
TG0(y, N) = y^N/(1 - y);
TG1(y, N) = y^N*(N - (N - 1)*y)/(1 - y)^2;
TG2(y, N) = y^N*(N^2 - (2*N^2 - 2*N - 1)*y + (N - 1)^2*y^2)/(1 - y)^3;
{ my(bad = 0, tot = 0);
  \\ T4: the three closed forms: the step from N to N+1 as an identity in y, and one value against the series
  for (N = 15, 30, tot++;
    if (TG0('tqy, N) - 'tqy^N != TG0('tqy, N + 1), bad++);
    if (TG1('tqy, N) - N*'tqy^N != TG1('tqy, N + 1), bad++);
    if (TG2('tqy, N) - N^2*'tqy^N != TG2('tqy, N + 1), bad++));
  tot++; if (abs(TG2(0.5, 17) - suminf(k = 17, k^2*0.5^k)) > 1e-30, bad++);
  report("T4 the closed forms of the three tails", tot, bad); }

\\ the eight sums s_1..s_8 of the note, from the bounds for k <= 16 and from mu_k <= cA q^(k-2)/k, eta_k <= cB q^(k-2) for k >= 17
TRR = 86/100; TRO = 849/1000; THH = 14/93;
TSUMS(A, B, cA, cB, q) = { my(R = 1/TRR, N = TKT + 1, w = q^(-2));
  [ sum(k = 1, TKT, A[k]) + cA*w*TG0(q, N)/N,
    sum(k = 1, TKT, A[k]*R^k) + cA*w*TG0(q*R, N)/N,
    sum(k = 1, TKT, k^2*A[k]) + cA*w*TG1(q, N),
    sum(k = 1, TKT, k*A[k]*R^k) + cA*w*TG0(q*R, N),
    sum(k = 1, TKT, k*A[k]/TRO^k) + cA*w*TG0(q/TRO, N),
    sum(k = 2, TKT, k^2*A[k]/TRO^k) + cA*w*TG1(q/TRO, N),
    sum(k = 1, TKT, k^2*B[k]) + cB*w*TG2(q, N),
    sum(k = 1, TKT, k*B[k]*R^k) + cB*w*TG1(q*R, N) ] };
UP6(x) = strprintf("%.6f", ceil(10^6*x)/10.^6);
\\ the conditions (13), (14) of the note for the divisor D: [all side conditions, left side minus right side of (14),
\\ kappa, v_1, v_2, v_3, sigma]; T0 = 0 means sigma = s_3/(D - s_4), otherwise T0 must be at least that
TFIN(S, D, T0) = { my(R = 1/TRR, T, K, v1, v2, v3, ok);
  if (S[4] >= D, return([0, -1, 0, 0, 0, 0, 0]));
  T = if (T0, T0, S[3]/(D - S[4]));
  K = (R^2 - 1)*T/(2*THH*TRR);
  v1 = ((1 - K)/2 - 1/(TNB + 1))*(1 - S[5]/D)/R^2;
  v2 = max(0, S[6] - (1 - 2/(TNB + 1))*TRR)/(D*TRO^3);
  v3 = (S[7] + S[8]*T)/(2*TRR*D);
  ok = (S[1] + S[2] < D*THH) && (S[5] < D) && (S[3]/(D - S[4]) <= T) && ((1 - K)/2 > 1/(TNB + 1));
  [ok, TNB/(TNB + 1)*(v1 - v2) - v3, K, v1, v2, v3, T] };

\\ the tail constants of the proposal
TCA0 = 1168/1000; TCB0 = 882/100; TQ0 = 492/1000;
{ my(bad = 0, tot = 0, A1, B1, A2, B2, S1, S2, f1, f2, cl1, cl2, x);
  \\ T5: the eight sums of the proposal, for D = 24 and for the group 25 <= D <= 99 with the largest bound for each k
  A1 = TAV[24]; B1 = TBV[24];
  A2 = vector(TKT, k, vecmax(vector(TDH - 24, i, TAV[24 + i][k]))); B2 = vector(TKT, k, vecmax(vector(TDH - 24, i, TBV[24 + i][k])));
  S1 = TSUMS(A1, B1, TCA0, TCB0, TQ0); S2 = TSUMS(A2, B2, TCA0, TCB0, TQ0);
  cl1 = [1542155, 1917472, 3714850, 2839654, 2907834, 4189292, 153969, 134039];
  cl2 = [1570501, 1954851, 3804622, 2907069, 2976590, 4293753, 153493, 133796];
  print("   the sums rounded up to six decimals, D = 24:     ", vector(8, i, UP6(S1[i])));
  print("   the sums rounded up to six decimals, D = 25..99: ", vector(8, i, UP6(S2[i])));
  for (i = 1, 8, tot += 2; if (ceil(10^6*S1[i]) != cl1[i], bad++); if (ceil(10^6*S2[i]) != cl2[i], bad++));
  report("T5 the eight sums with the tail constants of the proposal, rounded up to six decimals, are the sixteen numbers of the proposal", tot, bad);
  \\ T6: exp(14/93) < 1/0.86, the chord stays outside the radius 0.849, and (14) with the sigma of the proposal
  bad = 0; tot = 0;
  tot++; x = THH; if (sum(j = 0, 24, x^j/j!) + x^25/(25!*(1 - x)) >= 1/TRR, bad++);
  tot++; if (TRR - (1 + 1/TRR)/(TNB + 1) < TRO || TRO < 1/2, bad++);
  f1 = TFIN(S1, 24, 176/1000); f2 = TFIN(S2, 25, 173/1000);
  tot += 2; if (!f1[1] || f1[2] <= 12/1000, bad++); if (!f2[1] || f2[2] <= 16/1000, bad++);
  print("   D = 24: kappa <= ", UP6(f1[3]), ", v_1 = ", precision(f1[4]*1., 9), ", v_2 = ", precision(f1[5]*1., 9), ", v_3 = ", precision(f1[6]*1., 9), ", left side minus right side of (14) = ", precision(f1[2]*1., 9));
  print("   D = 25: kappa <= ", UP6(f2[3]), ", v_1 = ", precision(f2[4]*1., 9), ", v_2 = ", precision(f2[5]*1., 9), ", v_3 = ", precision(f2[6]*1., 9), ", left side minus right side of (14) = ", precision(f2[2]*1., 9));
  for (D = 25, TDH, tot++; x = TFIN(S2, D, 173/1000); if (!x[1] || x[2] < f2[2], bad++));
  report("T6 exp(14/93) < 1/0.86, the chord condition, and the inequality (14) with the numbers of the proposal: above 0.012 for D = 24, above 0.016 for D = 25, not smaller for 26 <= D <= 99", tot, bad); }

\\ rational upper bounds for a, e_1, epsilon, and f, D f epsilon^2, D e_1 a + D f epsilon^2/17
TCO(D) = { my(a = 2/D + 2/SQL(D), e1 = 3/D + (281/100)/SQL(D), ep = 2*SQU(D + 1/16)/D, f = (4*D + 3)/(16*D + 1));
  [a, e1, ep, f, D*f*ep^2, D*e1*a + D*f*ep^2/(TKT + 1)] };
{ my(bad = 0, tot = 0, x);
  \\ T7: the tail constants of the proposal are implied by the lemmas of the note
  for (D = TDL, TDH, tot++; x = TCO(D); if (x[1] > TQ0 || x[3] > x[1] || x[5] > TCA0 || x[6] > TCB0, bad++));
  x = TCO(24);
  print("   at D = 24: a <= ", UP6(x[1]), ", epsilon <= ", UP6(x[3]), ", D f epsilon^2 <= ", UP6(x[5]), ", D e_1 a + D f epsilon^2/17 <= ", UP6(x[6]));
  report("T7 for 24 <= D <= 99: epsilon <= a <= 0.492, D f epsilon^2 <= 1.168 and D e_1 a + D f epsilon^2/17 <= 8.82", tot, bad); }

{ my(bad = 0, tot = 0, S, f, mn = 1, mnD, mn2 = 1, co);
  \\ T8: the certificate of the note: each D by itself, with its own bounds, sigma = s_3/(D - s_4) and the tails from the lemmas
  for (D = TDL, TDH, tot++; co = TCO(D);
    if (co[1]/TRO >= 1 || co[3] > co[1], bad++);
    S = TSUMS(TAV[D], TBV[D], co[5], co[6], co[1]); TSV[D] = S; f = TFIN(S, D, 0);
    if (!f[1] || f[2] <= 0, bad++);
    if (f[2] < mn, mn = f[2]; mnD = D); if (D >= 25, mn2 = min(mn2, f[2]));
    if (D <= 26 || D == 62 || D == 63 || D == 99, print("   D = ", D, ": sigma <= ", UP6(f[7]), ", kappa <= ", UP6(f[3]), ", left side minus right side of (14) = ", precision(f[2]*1., 9))));
  print("   the least value of the left side minus the right side of (14) is ", precision(mn*1., 9), " at D = ", mnD, "; for D >= 25 it is at least ", precision(mn2*1., 9));
  if (mn <= 129/10000 || mnD != 24 || mn2 <= 33/1000, bad++);
  report("T8 the conditions (13) and (14) for each D = 24..99 by itself, in exact rational arithmetic", tot, bad); }

\\ T9, in floating point: the steps of the proof at every root of P_n
TRCK(D, no, S) = { my(H = HQ(D, no), K0 = polcoef(H, 0), P = (H - K0)/c, H1 = HQ(D, no + 1), K1 = polcoef(H1, 0), dH1 = deriv(H1, c), rt, R = 1./TRR,
    f = TFIN(S, D, 0), T = f[7]*1., K = f[3]*1., v1 = f[4]*1., v2 = f[5]*1., v3 = f[6]*1., z, t, th, zm, g1, dg, w = vector(6), cc, s, x, gp, nb = 0);
  rt = polroots(P);
  for (i = 1, #rt, z = 1 + rt[i]/(no*D); t = log(abs(z)); th = arg(z); zm = norm(z - 1);
    if (abs(z) <= TRR || abs(z) >= R, nb++);
    x = abs(t)/(T*(1 - cos(th))); if (x > 1, nb++); w[1] = max(w[1], x);
    x = abs(norm(z) - 1)/(K*zm); if (x > 1, nb++); w[2] = max(w[2], x);
    cc = (no + 1)*D*(z - 1); g1 = log(abs(subst(H1, c, cc)/K1))/(no + 2);
    x = abs(g1)/(v3*zm/no); if (x > 1, nb++); w[3] = max(w[3], x);
    for (j = 0, 2, s = no/(no + 1.) + j/(2*(no + 1.)); cc = (no + 1)*D*s*(z - 1);
      dg = real(subst(dH1, c, cc)/subst(H1, c, cc)*(no + 1)*D*(z - 1))/(no + 2);
      x = dg/zm; if (x < v1 - v2, nb++); if (w[4] == 0 || x < w[4], w[4] = x));
    cc = no*D*(z - 1); gp = log(abs(subst(H1, c, cc)/K1))/(no + 2);
    x = -gp/zm; if (x < (v1 - v2)/(no + 1) - v3/no, nb++);
    x = x*(no + 1); if (w[5] == 0 || x < w[5], w[5] = x));
  print("   D = ", D, ", n = ", no, ": ", #rt, " roots; largest |t|/(sigma (1 - cos)) = ", UP3(w[1]), ", largest ||z|^2 - 1|/(kappa |z-1|^2) = ", UP3(w[2]), ", largest |G(z)| n/(v_3 |z-1|^2) = ", UP3(w[3]),
    "; least dG/ds / |z-1|^2 = ", strprintf("%.3f", w[4]), " against v_1 - v_2 = ", strprintf("%.3f", v1 - v2), "; least -(n+1) G(z')/|z-1|^2 = ", strprintf("%.3f", w[5]));
  nb };
{ my(bad = 0, tot = 0);
  default(realprecision, 700);
  foreach ([[24, 200], [99, 200]], pr, tot++; bad += TRCK(pr[1], pr[2], TSV[pr[1]]));
  default(realprecision, 38);
  report("T9 at every root of P_n: the annulus, the bounds with sigma and kappa, the bound for G(z), the derivative along the chord at three points, and G(z') < 0 (floating point)", tot, bad); }

{ my(rej = 0, S, f, co, ab, tr, P, old = TNB);
  \\ T10: negative controls
  \\ the order bound 60 in place of 200 at D = 24
  co = TCO(24); ab = TAB(24, TQV[24], 60); S = TSUMS(ab[1], ab[2], co[5], co[6], co[1]);
  TNB = 60; f = TFIN(S, 24, 0); TNB = old; if (!f[1] || f[2] <= 0, rej++);
  \\ the divisor 12 with the sums of D = 24
  f = TFIN(TSV[24], 12, 0); if (!f[1] || f[2] <= 0, rej++);
  \\ a trace polynomial interpolated from one wrong value does not pass the test at another order
  tr = vector(40, no, TTR(24, no, TKT));
  P = polinterpolate(vector(6, i, 15 + i), vector(6, i, tr[15 + i][4] + (i == 3)), 'tqn);
  if (subst(P, 'tqn, 30) != tr[30][4], rej++);
  \\ a number sigma below s_3/(D - s_4) is not accepted
  f = TFIN(TSV[24], 24, 17/100); if (!f[1] || f[2] <= 0, rej++);
  print("T10 negative controls rejected: ", rej, " of 4");
  if (rej != 4, FAIL++); }

print("Part Z.  Negative controls (each must be rejected)");
{ my(rej = 0, g, ab, found, P0, P1, b, u, q, M, sg, r, al, be, ga, K, l, cnt);
  \\ Z1: a wrong beta breaks the identity of A3
  g = LG(5, y); ab = alb(5, y, 2);
  if (c^2 * 20 * LG(3, y - 1) != ab[1]*g + (ab[2] + 1)*deriv(g, c), rej++);
  \\ Z2: outside the window the unit gcd need not divide b modulo p
  found = 0;
  for (D = 3, 6, for (mm = 2, 40, if (!found,
    q = (D - 1)*mm + 2; M = mm + 1; P0 = PN(2, D, mm); P1 = PN(2, D, mm + 1); b = bform(D, q, M);
    forprime (p = 3, mm + D - 1, u = ugcd(P0, P1, p);
      if (poldegree(u) > 0 && (Mod(b, p) % u) != 0, found = [D, mm, p]; break)))));
  if (found != 0, rej++);
  print("   Z2 example outside the window: [D, m, p] = ", found);
  \\ Z3: the certificate routine sees a planted common factor
  l = 1000003;
  if (poldegree(gcd(PM(2, 4, 30, l)*(c^2 + c + 1), PM(2, 4, 31, l)*(c^2 + c + 1))) >= 2, rej++);
  \\ Z4: a wrong sign of the constant term breaks the identity of C2
  r = 3; M = 6; q = 17; sg = q + M; al = aform(4, q, M); be = bform(4, q, M); K = prod(i = 0, M - 1, q + i);
  ga = (-1)^r * prod(i = 0, r, sg + i) - c*al + sg*be;
  P0 = PN(2, 4, 5); P1 = PN(2, 4, 6);
  if ((-1)^r * prod(i = 0, r - 1, q + i) * P1 != (c*al + (1 - sg)*be)*P0 + c*be*deriv(P0, c) + K*(ga/c), rej++);
  \\ Z5: the prime count flags a small order
  cnt = pc[10*30 + 2] - pc[9*30 + 10];
  if (cnt < 26, rej++);
  \\ Z6: the resultant test sees a common root
  if (polresultant(BS[4], BS[4]*(c + 1), c) == 0, rej++);
  print("Z1 negative controls rejected: ", rej, " of 6");
  if (rej != 6, FAIL++); }
print("total failures: ", FAIL);
