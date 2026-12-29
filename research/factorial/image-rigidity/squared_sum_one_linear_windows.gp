\\ Exact checks for SQUARED_SUM_ONE_LINEAR_TERM_BESSEL_WINDOWS.md.
\\
\\ Run from this directory (PARI/GP 2.15.4, one core, a few minutes):
\\   gp -q squared_sum_one_linear_windows.gp > squared_sum_one_linear_windows.txt
\\
\\ Notation.  L_n(x^e) = prod e_i!,  S = x_1 + ... + x_n.  For
\\   f = S^D + c x_1^a S^b
\\ the moment L_n(f^m) is a polynomial Mom(n, D, a, b, m) in c of degree m.
\\ D = 2, a = 1, b = 0 is the family S^2 + c x_1 of the note (c = 2z).
\\ For D >= 3 three families are tested in two variables:
\\   G1: S^D + c x S^(D-2)   (a = 1, b = D-2)
\\   G2: S^D + c x^(D-1)     (a = D-1, b = 0)
\\   G3: S^D + c x           (a = 1, b = 0)
\\
\\ Parts A-C check identities and statements that the note proves.
\\ Parts D-F are experiments.  The predictions below were written before
\\ the first run of this file.
\\
\\   P1 (Part D).  D = 2, n = 4, ..., 8, 1 <= m <= 200: consecutive moment
\\      polynomials are coprime.  The note proves only a window of length
\\      floor(n/2) + 1 there.
\\   P2 (Part E).  D = 3, ..., 8, n = 2, families G1, G2, G3, 1 <= m <= 80:
\\      consecutive moment polynomials are coprime.
\\   P3 (Part E, lower confidence).  Every moment polynomial in Part E with
\\      m <= 30 is irreducible over Q, and so is every moment polynomial of
\\      S^2 + c x_1 for n = 2, 3 and m <= 60.
\\   P4 (Part F).  This is a proved statement, checked: for G1, D >= 3, if a
\\      prime p > m + D - 1 divides (D-1)m + 2, the monic form of the moment
\\      polynomial of order m is c^m modulo p and that of order m + 1 has a
\\      constant term prime to p.
\\ A failure of P1 or P2 would be a pair of consecutive moments with a
\\ common zero in the parameter.  It would be reported as found.
\\
\\ The first run (Parts A-F without B8-B10, 25 December 2026, under two
\\ seconds) showed no failure.  Checks B8-B10 and Parts G and Z were added
\\ after it.  B8-B10 check the identities on which the proofs rest.  Part G
\\ repeats the tests of P1-P3 on wider ranges and in three variables; the
\\ predictions are the same.  Part Z applies the same tests to inputs on
\\ which they must fail.

default(parisize, "4G");
x; y; w; c; z;

LF2(P) =
{ my(s = 0, Pi);
  if (P == 0, return(0));
  for (i = 0, poldegree(P, x),
    Pi = polcoef(P, i, x);
    if (Pi != 0, for (j = 0, poldegree(Pi, y), s += polcoef(Pi, j, y) * i! * j!)));
  s };

LF3(P) =
{ my(s = 0, Pi, Pij);
  if (P == 0, return(0));
  for (i = 0, poldegree(P, x),
    Pi = polcoef(P, i, x);
    if (Pi != 0, for (j = 0, poldegree(Pi, y),
      Pij = polcoef(Pi, j, y);
      if (Pij != 0, for (k = 0, poldegree(Pij, w), s += polcoef(Pij, k, w) * i! * j! * k!)))));
  s };

\\ L_n(x_1^i S^k) = (i+k+n-1)! i! / (i+n-1)!
LxS(n, i, k) = (i + k + n - 1)! * i! / (i + n - 1)!;
Mom(n, D, a, b, m) = sum(i = 0, m, binomial(m, i) * LxS(n, a*i, D*(m - i) + b*i) * c^i);
prim(P) = P / content(P);

\\ Normalised reverse Bessel polynomial and the Bessel polynomial of
\\ Filaseta and Trifonov.
BB(n) = sum(j = 0, n, binomial(n, j) * (2*n - j)! * (2*z)^j) / (2*n)!;
YY(n) = sum(j = 0, n, (n + j)! / (2^j * (n - j)! * j!) * z^j);
Tail(P, k) = (P - (P % z^k)) / z^k;
\\ The moment of S^2 + 2 z x_1 in n variables, and its constant kappa.
Mz(n, r) = subst(Mom(n, 2, 1, 0, r), c, 2*z);
kap(n, r) = polcoef(Mz(n, r), 0) / polcoef(BB(r + n - 1), n - 1);

bad = 0;
report(name, total, fails) =
{ print(name, ": ", total, " cases, ", fails, " failures");
  bad += fails; };

print("PARI/GP ", version());

\\ ---------------------------------------------------------------- Part A
\\ Closed formula against direct expansion.
{ my(t = 0, f = 0);
  for (D = 2, 5, for (m = 1, 5,
    my(fam = [[1, D-2], [D-1, 0], [1, 0]]);
    for (k = 1, 3,
      my(a = fam[k][1], b = fam[k][2]);
      t++;
      if (LF2(((x + y)^D + c * x^a * (x + y)^b)^m) != Mom(2, D, a, b, m), f++))));
  report("A1 closed formula, n = 2, D <= 5, m <= 5, three families", t, f);
  t = 0; f = 0;
  for (D = 2, 3, for (m = 1, 4,
    my(fam = [[1, D-2], [D-1, 0], [1, 0]]);
    for (k = 1, 3,
      my(a = fam[k][1], b = fam[k][2]);
      t++;
      if (LF3(((x + y + w)^D + c * x^a * (x + y + w)^b)^m) != Mom(3, D, a, b, m), f++))));
  report("A2 closed formula, n = 3, D <= 3, m <= 4, three families", t, f);
  t = 0; f = 0;
  for (n = 1, 8, for (D = 2, 8, for (m = 1, 40,
    t++;
    if (poldegree(Mom(n, D, 1, 0, m)) != m, f++))));
  report("A3 degree of the moment polynomial is m (n <= 8, D <= 8, m <= 40)", t, f); }

\\ ---------------------------------------------------------------- Part B
\\ Bessel identities for D = 2.
{ my(t = 0, f = 0);
  for (n = 1, 220,
    t++;
    if (BB(n) != n! * 2^n / (2*n)! * polrecip(YY(n)), f++));
  report("B1 B_n = n! 2^n/(2n)! z^n y_n(1/z), n <= 220", t, f);
  t = 0; f = 0;
  for (n = 1, 220,
    t++;
    if (BB(n + 1) != BB(n) + z^2 * BB(n - 1) / ((2*n + 1) * (2*n - 1)), f++));
  report("B2 B_(n+1) = B_n + z^2 B_(n-1)/((2n+1)(2n-1)), n <= 220", t, f);
  t = 0; f = 0;
  for (m = 1, 200,
    t++;
    if (subst(Mom(2, 2, 1, 0, m), c, 2*z) != (2*m + 1)! * (BB(m + 1) - 1) / z, f++));
  report("B3 L_2(f^m) = (2m+1)! (B_(m+1) - 1)/z, m <= 200", t, f);
  t = 0; f = 0;
  for (m = 1, 200,
    my(M = (BB(m + 1) - 1) / z, B = BB(m));
    t++;
    if (polcoef(B, 0) != 1 || polcoef(B, 1) != 1 || polcoef(M, 0) != 1
        || polcoef(M, 1) != m / (2*m + 1) || poldegree(B) != m || poldegree(M) != m, f++));
  report("B4 constant and linear coefficients and degrees of B_m and (B_(m+1)-1)/z, m <= 200", t, f);
  t = 0; f = 0;
  for (n = 2, 8, for (r = 1, 60,
    t++;
    if ((r + 1) * c * Mom(n, 2, 1, 0, r) != Mom(n - 1, 2, 1, 0, r + 1) - (2*r + n)! / (n - 2)!, f++)));
  report("B5 (r+1) c M_r^(n) = M_(r+1)^(n-1) - (2r+n)!/(n-2)!, n = 2..8, r <= 60", t, f);
  t = 0; f = 0;
  for (n = 1, 8, for (r = 1, 60,
    my(Mn = subst(Mom(n, 2, 1, 0, r), c, 2*z), T = Tail(BB(r + n - 1), n - 1));
    t++;
    if (Mn * polcoef(T, 0) != polcoef(Mn, 0) * T, f++)));
  report("B6 M_r^(n) is a multiple of z^(1-n) Tail_(n-1) B_(r+n-1), n = 1..8, r <= 60", t, f);
  t = 0; f = 0;
  for (D = 3, 6, for (n = 2, 5, for (r = 1, 20,
    t++;
    if ((r + 1) * c * Mom(n, D, 1, 0, r) != Mom(n - 1, D, 1, 0, r + 1) - (D*(r + 1) + n - 2)! / (n - 2)!, f++))));
  report("B7 the same reduction for S^D + c x_1, D = 3..6, n = 2..5, r <= 20", t, f);
  t = 0; f = 0;
  for (n = 1, 8, for (r = 1, 60,
    t++;
    if (kap(n, r) != (2*(r + n - 1))! * r! / (2^(n - 1) * (r + n - 1)!)
        || Mz(n, r) != kap(n, r) * Tail(BB(r + n - 1), n - 1)
        || polcoef(Mz(n, r), 0) != (2*r + n - 1)! / (n - 1)!, f++)));
  report("B8 M_r^(n) = kappa(n,r) z^(1-n) Tail_(n-1) B_(r+n-1) with the stated kappa, n = 1..8, r <= 60", t, f);
  t = 0; f = 0;
  for (r = 1, 200,
    t++;
    if (Mz(2, r + 1) / kap(2, r + 1) - Mz(2, r) / kap(2, r) != z * BB(r) / ((2*r + 3) * (2*r + 1)), f++));
  report("B9 two variables: M_(r+1)/kappa - M_r/kappa = z B_r/((2r+3)(2r+1)), r <= 200", t, f);
  t = 0; f = 0;
  for (n = 3, 8, for (r = 1, 60,
    my(N = r + n - 1);
    t++;
    if (Mz(n, r + 1) / kap(n, r + 1) != Mz(n, r) / kap(n, r)
        + Mz(n - 2, r + 1) / (kap(n - 2, r + 1) * (2*N + 1) * (2*N - 1)), f++)));
  report("B10 n >= 3: linear relation between M_(r+1)^(n), M_r^(n) and M_(r+1)^(n-2), n = 3..8, r <= 60", t, f); }

\\ ---------------------------------------------------------------- Part C
\\ The statements proved in the note for n = 2 and n = 3, checked directly.
{ my(t = 0, f = 0);
  for (n = 2, 3,
    my(prev = prim(Mom(n, 2, 1, 0, 1)), cur);
    for (m = 1, 200,
      cur = prim(Mom(n, 2, 1, 0, m + 1));
      t++;
      if (poldegree(gcd(prev, cur)) != 0, f++; print("  common factor: n = ", n, ", m = ", m));
      prev = cur));
  report("C1 coprime consecutive moment polynomials, D = 2, n = 2, 3, m <= 200", t, f);
  t = 0; f = 0;
  for (m = 1, 60,
    t++;
    if (!polisirreducible(prim(BB(m) * (2*m)!)), f++; print("  reducible Bessel polynomial at ", m)));
  report("C2 B_m irreducible, m <= 60 (Filaseta-Trifonov prove all m)", t, f); }

\\ ---------------------------------------------------------------- Part D
{ my(t = 0, f = 0);
  for (n = 4, 8,
    my(prev = prim(Mom(n, 2, 1, 0, 1)), cur);
    for (m = 1, 200,
      cur = prim(Mom(n, 2, 1, 0, m + 1));
      t++;
      if (poldegree(gcd(prev, cur)) != 0, f++; print("  common factor: n = ", n, ", m = ", m));
      prev = cur));
  report("D1 (prediction P1) coprime consecutive moment polynomials, D = 2, n = 4..8, m <= 200", t, f); }

\\ ---------------------------------------------------------------- Part E
{ my(names = ["G1", "G2", "G3"]);
  for (D = 3, 8,
    my(fam = [[1, D-2], [D-1, 0], [1, 0]]);
    for (k = 1, 3,
      my(a = fam[k][1], b = fam[k][2], t = 0, f = 0, ti = 0, fi = 0, red = List(),
         prev = prim(Mom(2, D, a, b, 1)), cur);
      for (m = 1, 80,
        cur = prim(Mom(2, D, a, b, m + 1));
        t++;
        if (poldegree(gcd(prev, cur)) != 0, f++; print("  common factor: ", names[k], ", D = ", D, ", m = ", m));
        if (m <= 30,
          ti++;
          if (!polisirreducible(prev), fi++; listput(red, m)));
        prev = cur);
      report(Str("E1 (prediction P2) coprime consecutive, ", names[k], ", D = ", D, ", m <= 80"), t, f);
      report(Str("E2 (prediction P3) irreducible, ", names[k], ", D = ", D, ", m <= 30"), ti, fi);
      if (#red, print("  reducible at m = ", Vec(red))))) }

{ for (n = 2, 3,
    my(ti = 0, fi = 0, red = List());
    for (m = 1, 60,
      ti++;
      if (!polisirreducible(prim(Mom(n, 2, 1, 0, m))), fi++; listput(red, m)));
    report(Str("E3 (prediction P3) irreducible, D = 2, n = ", n, ", m <= 60"), ti, fi);
    if (#red, print("  reducible at m = ", Vec(red)))) }

\\ ---------------------------------------------------------------- Part F
\\ The prime criterion for G1.
{ for (D = 3, 8,
    my(t = 0, f = 0, cov = 0);
    for (m = 1, 80,
      my(q = (D - 1)*m + 2, pr = factor(q)[, 1], p = pr[#pr]);
      if (p > m + D - 1,
        my(M1 = (m + 1) * Mom(2, D, 1, D - 2, m) / ((D - 1)*m + 1)!,
           M2 = (m + 2) * Mom(2, D, 1, D - 2, m + 1) / ((D - 1)*(m + 1) + 1)!);
        cov++; t++;
        if (denominator(content(M1)) != 1 || denominator(content(M2)) != 1
            || polcoef(M1, m) != 1 || polcoef(M2, m + 1) != 1
            || (M1 - c^m) % p != 0 || polcoef(M2, 0) % p == 0
            || poldegree(gcd(prim(M1), prim(M2))) != 0, f++)));
    report(Str("F1 (statement P4) prime criterion, G1, D = ", D, ", orders m <= 80 covered: ", cov), t, f)) }

\\ ---------------------------------------------------------------- Part G
\\ Wider ranges, added after the first run.
{ my(t = 0, f = 0);
  for (n = 2, 8,
    my(prev = prim(Mom(n, 2, 1, 0, 201)), cur);
    for (m = 201, 400,
      cur = prim(Mom(n, 2, 1, 0, m + 1));
      t++;
      if (poldegree(gcd(prev, cur)) != 0, f++; print("  common factor: n = ", n, ", m = ", m));
      prev = cur));
  report("G1 coprime consecutive, D = 2, n = 2..8, 201 <= m <= 400", t, f); }

{ my(names = ["G1", "G2", "G3"], t = 0, f = 0);
  for (D = 3, 10,
    my(fam = [[1, D-2], [D-1, 0], [1, 0]]);
    for (k = 1, 3,
      my(a = fam[k][1], b = fam[k][2], m0 = if (D <= 8, 81, 1), prev = prim(Mom(2, D, a, b, m0)), cur);
      for (m = m0, 200,
        cur = prim(Mom(2, D, a, b, m + 1));
        t++;
        if (poldegree(gcd(prev, cur)) != 0, f++; print("  common factor: ", names[k], ", D = ", D, ", m = ", m));
        prev = cur)));
  report("G2 coprime consecutive, n = 2, three families, D = 3..8 with 81 <= m <= 200 and D = 9, 10 with m <= 200", t, f);
  t = 0; f = 0;
  for (D = 3, 6,
    my(fam = [[1, D-2], [D-1, 0], [1, 0]]);
    for (k = 1, 3,
      my(a = fam[k][1], b = fam[k][2], prev = prim(Mom(3, D, a, b, 1)), cur);
      for (m = 1, 100,
        cur = prim(Mom(3, D, a, b, m + 1));
        t++;
        if (poldegree(gcd(prev, cur)) != 0, f++; print("  common factor: n = 3, ", names[k], ", D = ", D, ", m = ", m));
        prev = cur)));
  report("G3 coprime consecutive, n = 3, three families, D = 3..6, m <= 100", t, f);
  t = 0; f = 0;
  for (D = 3, 8,
    my(fam = [[1, D-2], [D-1, 0], [1, 0]]);
    for (k = 1, 3,
      my(a = fam[k][1], b = fam[k][2]);
      for (m = 31, 60,
        t++;
        if (!polisirreducible(prim(Mom(2, D, a, b, m))), f++; print("  reducible: ", names[k], ", D = ", D, ", m = ", m)))));
  report("G4 irreducible, n = 2, three families, D = 3..8, 31 <= m <= 60", t, f); }

\\ ---------------------------------------------------------------- Part Z
\\ Negative controls: each test must reject an input built to fail.
{ my(ok = 0, tot = 0, P = prim(Mom(2, 2, 1, 0, 7)), Q = prim(Mom(2, 2, 1, 0, 8)));
  tot++; if (poldegree(gcd(P * (c + 1), Q * (c + 1))) != 0, ok++);
  tot++; if (!polisirreducible(P * (c + 1)), ok++);
  tot++; if (subst(Mom(2, 2, 1, 0, 5), c, 2*z) != (2*5 + 1)! * (BB(5) - 1) / z, ok++);
  tot++; if (BB(6) != BB(5) + z^2 * BB(4) / ((2*5 + 1) * (2*5 + 3)), ok++);
  tot++; if (LF2(((x + y)^2 + c * x)^3) != Mom(2, 2, 1, 0, 3) + 1, ok++);
  tot++; if (poldegree(gcd(prim(BB(9) * 18!), subst(P, c, 2*z) * prim(BB(9) * 18!))) == 9, ok++);
  print("Z1 negative controls rejected: ", ok, " of ", tot);
  if (ok != tot, bad++); }

print("total failures: ", bad);
