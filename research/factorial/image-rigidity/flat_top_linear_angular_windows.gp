\\ Exact checks for FLAT_TOP_LINEAR_ANGULAR_TERM_WINDOWS.md.
\\
\\ Notation.  S is the sum of the n variables, f = S^D + c x_1 S^(D-2), and
\\ L is the factorial functional.  The moment of order m is
\\   L(f^m) = m! ((D-1)m+n-1)!/(m+n-1)! * P_m(c),
\\   P_m(c) = sum_(k=0..m) binomial(m+n-1, k) (q)_k c^(m-k),  q = (D-1)m+n,
\\ with (q)_k = q(q+1)...(q+k-1).  In two variables
\\   (m+1) c L(f^m) = I(A, B) - (Dm+2)!,  A = (D-1)m+1,  B = m+1,
\\   I(a, b) = L_1(X^a (X+c)^b).
\\
\\ Parts A-F check statements that the note proves.  Part F also carries
\\ the exact computations on which two theorems rest: the sign of a
\\ discriminant (D = 3) and the rational roots of resultants (D = 3..10).
\\
\\ Part G is an experiment with Newton polygons.  Its history:
\\  - Predictions Q1 and Q2 were written before the first run, which was made
\\    with a scratch script on 25 December 2026:
\\      Q1. For D = 3..6 and m <= 150 the Newton polygons of P_m and P_(m+1)
\\          at all primes, with the fact that a common factor has even
\\          degree, certify gcd(P_m, P_(m+1)) = 1 at every m (moderate
\\          confidence).
\\      Q2. They certify irreducibility of P_m for at least 90 percent of
\\          these m; failures leave only small candidate degrees (low
\\          confidence).
\\  - H1 and H2 were formulated after that run, from its output:
\\      H2. The primes dividing (m+1)(m+2) alone, with the even degree,
\\          certify gcd = 1.
\\      H1. For a prime p > 4D-5 with p^e exactly dividing N = m+1 or
\\          N = m+2, every common degree admissible at p is a multiple of p^e.
\\    Scratch runs on the same day tested H2 for D = 3..8, m <= 240 (it
\\    failed only at D = 6, m = 2 and at D = 7, m = 6) and H1 for m <= 300
\\    (it failed at 14 prime powers for D = 3 and 6 for D = 4, each with
\\    N/p^e > p).  For those ranges the run here is a replay.
\\  - Written before the first run on the new orders:
\\      H2 holds for D = 3..8 at all orders 241 <= m <= 400 (moderate
\\      confidence).
\\      H1'. Every exception to H1 at orders 301 <= m <= 400 has N/p^e > p
\\      (moderate confidence).
\\
\\ Part Z applies the tests to inputs on which they must fail.
\\
\\ Run:  gp -q flat_top_linear_angular_windows.gp
default(parisize, "8G");
x; y; w; c; m; nv; dv; av;
bad = 0;
report(name, total, fails) = { print(name, ": ", total, " cases, ", fails, " failures"); bad += fails; };
print("PARI/GP ", version());

\\ ---------- definitions ----------
LF2(P) = { my(s = 0, Px);
  for (i = 0, poldegree(P, x), Px = polcoef(P, i, x);
    if (Px != 0, for (j = 0, poldegree(Px, y), s += i! * j! * polcoef(Px, j, y))));
  s };
LF3(P) = { my(s = 0, Px, Py);
  for (i = 0, poldegree(P, x), Px = polcoef(P, i, x);
    if (Px != 0, for (j = 0, poldegree(Px, y), Py = polcoef(Px, j, y);
      if (Py != 0, for (k = 0, poldegree(Py, w), s += i! * j! * k! * polcoef(Py, k, w))))));
  s };
Mom(n, D, mm) = sum(i = 0, mm, binomial(mm, i) * c^i * (D*mm - i + n - 1)! * i! / (i + n - 1)!);
PN(n, D, mm) = { my(q = (D - 1)*mm + n, r = 1, v = vector(mm + 1));
  v[1] = 1;
  for (k = 1, mm, r *= q + k - 1; v[k + 1] = binomial(mm + n - 1, k) * r);
  Pol(v, c) };
kap(n, D, mm) = mm! * ((D - 1)*mm + n - 1)! / (mm + n - 1)!;
Iab(a, b) = sum(k = 0, b, binomial(b, k) * c^k * (a + b - k)!);

\\ valuations of the roots at p, as a sorted list of [value, multiplicity]
sgn = newtonpoly(c - 7, 7)[1];
segs(P, p) = { my(v = vecsort(sgn * newtonpoly(P, p)), L = List(), i = 1, n = #v, j);
  while (i <= n, j = i; while (j < n && v[j + 1] == v[i], j++); listput(L, [v[i], j - i + 1]); i = j + 1);
  Vec(L) };
mult0(S) = sum(i = 1, #S, if (S[i][1] == 0, S[i][2], 0));
common(S1, S2) = { my(L = List());
  for (i = 1, #S1, for (j = 1, #S2, if (S1[i][1] == S2[j][1], listput(L, [S1[i][1], min(S1[i][2], S2[j][2])]))));
  Vec(L) };
\\ degrees d <= n that a rational factor can have if its roots at p have
\\ valuations taken from S: each value s contributes a multiple of its
\\ denominator, at most its multiplicity (Dumas)
adm(S, n) = { my(ok = vector(n + 1), nk, st);
  ok[1] = 1;
  for (i = 1, #S,
    st = denominator(S[i][1]); nk = ok;
    forstep (l = st, S[i][2], st, for (d = 0, n - l, if (ok[d + 1], nk[d + l + 1] = 1)));
    ok = nk);
  ok };
maxprime(N) = { my(f = factor(N)[, 1]~); f[#f] };

\\ transfer matrices for V(a,b) = (I(a,b), I(a+1,b))
Ta(a, b) = [0, 1; (a + 1)*c, a + b + 2 - c];
Tb(a, b) = [c, 1; (a + 1)*c, a + b + 2];
Phi(D, mm) = { my(A = (D - 1)*mm + 1, B = mm + 1, M = Tb(A, B)); for (i = 0, D - 2, M = Ta(A + i, B + 1) * M); M };
\\ T_m / e_(m-1), with e_j = (Dj+2)!; mm may be the symbol m
Traw(D, mm) = { my(P = Phi(D, mm), Q = Phi(D, mm - 1), e1, e2);
  e1 = prod(i = 1, D, D*mm - D + 2 + i);
  e2 = prod(i = 1, 2*D, D*mm - D + 2 + i);
  Q[1,2] * e2 - (P[1,1]*Q[1,2] + P[1,2]*Q[2,2]) * e1 + P[1,2] * matdet(Q) };
Tred(D) = { my(T = Traw(D, m)); T = T / c^valuation(T, c); T / content(T) };

\\ ---------- Part A: formulas ----------
{ my(t = 0, f = 0);
  for (D = 2, 5, for (mm = 1, 4,
    t++; if (LF2(((x + y)^D + c*x*(x + y)^(D - 2))^mm) != kap(2, D, mm) * PN(2, D, mm), f++)));
  for (D = 2, 4, for (mm = 1, 3,
    t++; if (LF3(((x + y + w)^D + c*x*(x + y + w)^(D - 2))^mm) != kap(3, D, mm) * PN(3, D, mm), f++)));
  report("A1 moment = constant times P_m, against direct expansion (n = 2, 3)", t, f);
  t = 0; f = 0;
  for (n = 2, 6, for (D = 2, 8, for (mm = 1, 30,
    t++; if (Mom(n, D, mm) != kap(n, D, mm) * PN(n, D, mm), f++))));
  report("A2 closed formula = constant times P_m, n = 2..6, D = 2..8, m <= 30", t, f);
  t = 0; f = 0;
  for (D = 2, 8, for (mm = 1, 30,
    t++; if ((mm + 1) * c * Mom(2, D, mm) != Iab((D - 1)*mm + 1, mm + 1) - (D*mm + 2)!, f++)));
  report("A3 (m+1) c L(f^m) = I(A,B) - (Dm+2)!, D = 2..8, m <= 30", t, f);
  t = 0; f = 0;
  for (n = 2, 6, for (D = 2, 8, for (mm = 1, 30,
    my(Pt = Mom(n, D, mm) / polcoef(Mom(n, D, mm), 0), A = D*mm + n - 1);
    t++;
    if (polcoef(Pt, 1) != mm / (n*A) || polcoef(Pt, 2) != mm*(mm - 1) / (n*(n + 1)*A*(A - 1)), f++))));
  report("A4 normalised linear and quadratic coefficients, n = 2..6, D = 2..8, m <= 30", t, f); }

\\ ---------- Part B: P_m does not divide P_(m+1) ----------
{ my(t = 0, f = 0, lhs, rhs, mrat);
  mrat = (av - nv + 1) / dv;      \\ m in terms of A = Dm+n-1
  lhs = nv*(mrat + 1)*av^2*(av - 1) - nv*(mrat - 1)*av*(av + dv)*(av + dv - 1) - (nv^2 - 1)*(av - 1)*(av + dv - 1);
  rhs = (nv^2 + nv*dv - 3*nv + 1)*av^2 + (nv^2 + nv*(dv - 1)^2 + dv - 2)*av + (nv^2 - 1)*(dv - 1);
  report("B1 the polynomial identity behind the comparison of quadratic coefficients", 1, lhs != rhs);
  for (n = 2, 6, for (D = 2, 8, for (mm = 1, 60,
    t++; if (PN(n, D, mm + 1) % PN(n, D, mm) == 0, f++))));
  report("B2 P_(m+1) mod P_m is not zero, n = 2..6, D = 2..8, m <= 60", t, f); }

\\ ---------- Part C: no real zeros at even order ----------
{ my(t = 0, f = 0);
  for (n = 2, 4, for (D = 2, 8, forstep (mm = 2, 40, 2,
    t++; if (polsturm(PN(n, D, mm)) != 0, f++))));
  report("C1 P_m has no real root for even m <= 40, n = 2..4, D = 2..8", t, f); }

\\ ---------- Part D: primes above m + max(n, D-1) ----------
{ my(t = 0, f = 0, tu = 0, fu = 0);
  for (n = 2, 4, for (D = 2, 8, for (mm = 1, 80,
    my(P0 = PN(n, D, mm), P1 = PN(n, D, mm + 1), q = (D - 1)*mm + n);
    for (jj = 0, 2*D + 2,
      my(p = maxprime(q + jj), j, S0, S1, cm, u0, u1);
      if (p > mm + max(n, D - 1),
        j = jj % p;
        S0 = segs(P0, p); S1 = segs(P1, p); cm = common(S0, S1);
        u0 = min(j, mm); u1 = if (j < D - 1, mm + 1, min(j - D + 1, mm + 1));
        t++;
        if (mult0(S0) != u0 || mult0(S1) != u1 || #select(s -> s[1] != 0, cm) > 0
            || poldegree(gcd(P0, P1)) > min(u0, u1)
            || (min(u0, u1) <= 1 && poldegree(gcd(P0, P1)) != 0), f++))))));
  report("D1 unit roots and common valuations at a prime p > m + max(n, D-1) dividing q+j, 0 <= j <= 2D+2", t, f);
  forprime (p = 7, 603,
    my(mm = (p - 3)/2, R0 = Vecrev(PN(2, 3, mm)), R1 = Vecrev(PN(2, 3, mm + 1)), ok = 1);
    \\ Vecrev lists the coefficients of P from c^0 upward; reverse for R
    R0 = Vecrev(R0); R1 = Vecrev(R1);
    for (k = 0, mm, if (valuation(R0[k + 1], p) != (k >= 2), ok = 0));
    for (k = 0, mm + 1, if (valuation(R1[k + 1], p) != 0, ok = 0));
    tu++; if (!ok, fu++));
  report("D2 n = 2, D = 3, p = 2m+3 prime, m = 2..300: valuations 0,0,1,...,1 for R_m and 0,...,0 for R_(m+1)", tu, fu);
  t = 0; f = 0; tu = 0; fu = 0;
  for (n = 2, 4, for (D = 2, 8, for (mm = 2, 60,
    my(q = (D - 1)*mm + n, p = maxprime(q), p1 = maxprime(q + 1));
    if (p > mm + n - 1 && valuation(q, p) == 1,
      t++; if (!polisirreducible(PN(n, D, mm)), f++));
    if (mm % 2 == 0 && p1 > mm + n - 1 && valuation(q + 1, p1) == 1,
      tu++; if (!polisirreducible(PN(n, D, mm)), fu++)))));
  report("D3 P_m irreducible when a prime p > m+n-1 exactly divides q (Eisenstein), m <= 60", t, f);
  report("D4 P_m irreducible when m is even and a prime p > m+n-1 exactly divides q+1, m <= 60", tu, fu); }
\\ odd D, two variables, order M = 2^K: the coefficient a_k of X^k in R_M has
\\ 2-adic valuation at least k for 0 < k < M and exactly M-1 for k = M
{ my(t = 0, f = 0);
  forstep (D = 3, 11, 2, for (K = 1, 9,
    my(M = 2^K, P = PN(2, D, M), R = Vecrev(P), ok = 1);
    \\ R[i+1] is the coefficient of c^i in P_M, that is a_(M-i)
    for (k = 1, M - 1, if (valuation(R[M - k + 1], 2) < k, ok = 0));
    if (valuation(R[1], 2) != M - 1, ok = 0);
    if (segs(P, 2) != [[(M - 1)/M, M]], ok = 0);
    if (M <= 64 && !polisirreducible(P), ok = 0);
    t++; if (!ok, f++)));
  report("D5 n = 2, odd D = 3..11, M = 2^K <= 512: 2-adic coefficient valuations, one root valuation (M-1)/M, irreducible for M <= 64", t, f);
  print("D6 for comparison, root valuations at 2 of P_8 for D = 4, 6, 8: ", segs(PN(2, 4, 8), 2), " ", segs(PN(2, 6, 8), 2), " ", segs(PN(2, 8, 8), 2)); }

\\ ---------- Part E: primes dividing (m+1)(m+2), two variables ----------
predI0(p, a) = if (a == 1, [[2/(p - 1), p - 1]], [[1/p, (a - 1)*p], [2/(p - 1), p - 1]]);
predI1(p, a) = if (a == 1, [[0, 1], [1/(p - 1), p - 1]], [[0, 1], [1/p, (a - 1)*p], [1/(p - 1), p - 1]]);
predII0(p, a, D) = { my(L = [[0, 2*D - 4], [1/(p - 2*D + 2), p - 2*D + 2]]);
  if (a > 1, L = [L[1], [1/p, (a - 1)*p], L[2]]);
  L };
admI(N, D) = { my(p = maxprime(N)); if (p >= max(3, 2*D - 3) && D*(N/p) <= p - 1, p, 0) };
admII(N, D) = { my(p = maxprime(N)); if (p >= 2*D - 1 && D*(N/p) <= p - 1, p, 0) };
bshift(D, j) = if (j <= D - 2, j, j - D + 1);
\\ The degree d of gcd(P_m, P_(m+1)) is even, is a multiple of each
\\ admissible prime, is at most the multiplicity of the common valuation at
\\ such a prime, and is at most bshift(D, j) for a prime above m+D-1 that
\\ divides q+j.  The pair is certified if no positive d satisfies this.
\\ mode 1: divisors of (m+1)(m+2) only; 2: primes above m+D-1 only; 3: both
cert(D, mm, mode) = { my(B = mm, step = 2, p1 = admI(mm + 1, D), p2 = admII(mm + 2, D), q = (D - 1)*mm + 2);
  if (p2 == 4*D - 5, p2 = 0);
  if (mode != 2,
    if (p1, step *= p1; B = min(B, mm + 1 - p1));
    if (p2, step *= p2; B = min(B, mm + 2 - p2)));
  if (step > B, return(1));
  if (mode != 1,
    for (j = 0, min(step + D - 2, mm + D - 1),
      if (bshift(D, j) < step && maxprime(q + j) > mm + max(2, D - 1), return(1))));
  0 };
{ my(t1 = 0, f1 = 0, t2 = 0, f2 = 0, t3 = 0, f3 = 0);
  for (D = 3, 8,
    my(P0, P1 = PN(2, D, 1), p);
    for (mm = 1, 300,
      P0 = P1; P1 = PN(2, D, mm + 1);
      p = admI(mm + 1, D);
      if (p, t1++;
        if (segs(P0, p) != predI0(p, (mm + 1)/p) || segs(P1, p) != predI1(p, (mm + 1)/p), f1++));
      p = admII(mm + 2, D);
      if (p, t2++;
        if (segs(P0, p) != predII0(p, (mm + 2)/p, D) || segs(P1, p) != predI0(p, (mm + 2)/p), f2++));
      if (cert(D, mm, 3), t3++; if (poldegree(gcd(P0, P1)) != 0, f3++))));
  report("E1 root valuations of P_m and P_(m+1) at an admissible prime dividing m+1, D = 3..8, m <= 300", t1, f1);
  report("E2 root valuations of P_m and P_(m+1) at an admissible prime dividing m+2, D = 3..8, m <= 300", t2, f2);
  report("E3 gcd(P_m, P_(m+1)) = 1 at the orders m <= 300 certified by the theorem on certified orders", t3, f3);
  for (D = 3, 8,
    my(M = 20000, nd = 0, ns = 0, nu = 0, first = 0);
    for (mm = 1, M,
      my(a = cert(D, mm, 1), b = cert(D, mm, 2), u = cert(D, mm, 3));
      nd += a; ns += b; nu += u;
      if (!u && !first, first = mm));
    print("E4 D = ", D, ": orders m <= ", M, " certified by divisors of (m+1)(m+2): ", nd,
          "; by primes above m+D-1: ", ns, "; by both together: ", nu, "; first order not certified: ", first)); }

\\ ---------- Part F: the three-term recurrence ----------
{ my(t = 0, f = 0);
  for (D = 2, 8, for (mm = 1, 8,
    my(A = (D - 1)*mm + 1, B = mm + 1);
    t++;
    if (Tb(A, B) * [Iab(A, B); Iab(A + 1, B)] != [Iab(A, B + 1); Iab(A + 1, B + 1)]
        || Ta(A, B) * [Iab(A, B); Iab(A + 1, B)] != [Iab(A + 1, B); Iab(A + 2, B)]
        || Phi(D, mm) * [Iab(A, B); Iab(A + 1, B)] != [Iab(A + D - 1, B + 1); Iab(A + D, B + 1)], f++)));
  report("F1 transfer matrices for (I(a,b), I(a+1,b)), D = 2..8, m <= 8", t, f);
  t = 0; f = 0;
  for (D = 2, 8,
    my(Ts = Traw(D, m));
    for (mm = 2, 10,
      my(P = Phi(D, mm), Q = Phi(D, mm - 1), E, e, k1, k2, k3, Tn);
      E = vector(3, i, Iab((D - 1)*(mm - 2 + i) + 1, mm - 1 + i));
      e = vector(3, i, (D*(mm - 2 + i) + 2)!);
      k1 = Q[1,2]; k2 = P[1,1]*Q[1,2] + P[1,2]*Q[2,2]; k3 = P[1,2]*matdet(Q);
      Tn = k1*e[3] - k2*e[2] + k3*e[1];
      t++;
      if (k1*E[3] - k2*E[2] + k3*E[1] != 0 || Tn != e[1] * subst(Ts, m, mm)
          || Tn + k1*(E[3] - e[3]) - k2*(E[2] - e[2]) + k3*(E[1] - e[1]) != 0, f++)));
  report("F2 three-term recurrence for E_m and the polynomial T_m, D = 2..8, m = 2..10", t, f);
  t = 0; f = 0;
  for (D = 2, 10,
    my(T = Traw(D, m), v = valuation(T, c), ct);
    T = T / c^v; ct = content(T);
    t++;
    if (D == 2, if (v != 2 || poldegree(T, c) != 0, f++),
      if (v != 1 || poldegree(T, c) != 2*D - 3 || ct / pollead(ct) != m*(m + 1), f++)));
  report("F3 T_m = c^2 times a constant for D = 2; order 1 at c = 0, content m(m+1), degree 2D-3 for D = 3..10", t, f); }
{ my(T = Tred(3), W, dsc, s, f = 0, lead, cnt = 0, a3, a2, a1, a0);
  W = -2*(2*m + 1)*(m + 2)*c^3 + (63*m^3 + 207*m^2 + 194*m + 52)*c^2
      - 27*(m + 1)*(m + 2)*(3*m + 1)*(3*m + 2)*c + 9*(3*m + 1)^2*(3*m + 2)*(3*m + 4);
  if (T != W && T != -W, f++);
  dsc = poldisc(W, c);
  s = subst(dsc, m, m + 1);
  if (poldegree(s, m) != 14 || vecmin(Vec(s)) <= 0, f++);
  \\ the discriminant again, from the classical formula for a cubic
  a3 = polcoef(W, 3, c); a2 = polcoef(W, 2, c); a1 = polcoef(W, 1, c); a0 = polcoef(W, 0, c);
  if (dsc != a2^2*a1^2 - 4*a3*a1^3 - 4*a2^3*a0 - 27*a3^2*a0^2 + 18*a3*a2*a1*a0, f++);
  report("F4 D = 3: the cubic; its discriminant, computed twice, has positive coefficients in m-1 (degree 14)", 3, f);
  f = 0;
  for (mm = 2, 3000, cnt++; if (polsturm(subst(W, m, mm)) != 3, f++));
  report("F5 D = 3: three real roots of the cubic at m = 2..3000 (Sturm)", cnt, f); }
{ my(t = 0, f = 0, tn = 0, fn = 0);
  for (D = 3, 10,
    my(T = Tred(D), R = polresultant(T, subst(T, m, m + 1), c), r = nfroots(, R), l = nfroots(, pollead(T, c)), U0, U1);
    t++;
    if (R == 0 || #select(z -> z >= 1, r) > 0 || #select(z -> z >= 1, l) > 0, f++);
    U1 = subst(T, m, 2);
    for (mm = 2, 300,
      U0 = U1; U1 = subst(T, m, mm + 1);
      tn++; if (poldegree(U0, c) != 2*D - 3 || poldegree(gcd(U0, U1)) != 0, fn++));
    print("F6 D = ", D, ": resultant of T~_m and T~_(m+1) has degree ", poldegree(R, m), " in m; rational roots ", r,
          "; rational roots of the leading coefficient ", l));
  report("F6 no rational root m >= 1 of the resultant or of the leading coefficient, D = 3..10", t, f);
  report("F8 T~_m and T~_(m+1) are coprime of degree 2D-3 at each m = 2..300, D = 3..10", tn, fn);
  for (D = 4, 10,
    my(T = Tred(D), S = Set(vector(39, i, polsturm(subst(T, m, i + 1)))));
    print("F7 D = ", D, ": number of real roots of T~_m for m = 2..40: ", S)); }

\\ ---------- Part G: Newton polygon experiment ----------
{ for (D = 3, 6,
    my(M = 150, P0, P1 = PN(2, D, 1), nq = 0, nirr = 0, bi = List(), okg, oki, a, S0, S1, B);
    for (mm = 1, M,
      P0 = P1; P1 = PN(2, D, mm + 1);
      okg = vector(mm + 1, d, (d - 1) % 2 == 0);
      oki = vector(mm + 1, d, mm % 2 == 1 || (d - 1) % 2 == 0);
      forprime (p = 2, D*(mm + 1) + 3,
        S0 = segs(P0, p); S1 = segs(P1, p);
        a = adm(common(S0, S1), mm); for (d = 1, mm + 1, okg[d] = okg[d] && a[d]);
        a = adm(S0, mm); for (d = 1, mm + 1, oki[d] = oki[d] && a[d]));
      if (sum(d = 1, mm, okg[d + 1]) == 0, nq++);
      B = select(d -> oki[d + 1], [1..max(mm - 1, 1)]); if (mm == 1, B = []);
      if (#B == 0, nirr++, listput(bi, [mm, B])));
    print("G1 D = ", D, ", m <= ", M, ", all primes: gcd(P_m, P_(m+1)) = 1 certified at ", nq, " orders; P_m irreducible certified at ", nirr);
    print("   not certified irreducible [m, admissible degrees]: ", Vec(bi)));
  for (D = 3, 8,
    my(M = 400, P0, P1 = PN(2, D, 1), fail = List(), okg, a, pr, g, tot = 0, exc = List(), small = 0, pe, N);
    for (mm = 1, M,
      P0 = P1; P1 = PN(2, D, mm + 1);
      okg = vector(mm + 1, d, (d - 1) % 2 == 0);
      pr = factor((mm + 1)*(mm + 2));
      for (i = 1, #pr~,
        a = adm(common(segs(P0, pr[i, 1]), segs(P1, pr[i, 1])), mm);
        for (d = 1, mm + 1, okg[d] = okg[d] && a[d]);
        if (pr[i, 1] > 4*D - 5,
          tot++; g = 0; for (d = 1, mm, if (a[d + 1], g = gcd(g, d)));
          pe = pr[i, 1]^pr[i, 2]; N = if ((mm + 1) % pe == 0, mm + 1, mm + 2);
          if (g % pe != 0,
            listput(exc, [mm, pr[i, 1], N/pe]);
            if (N/pe <= pr[i, 1], small++))));
      if (sum(d = 1, mm, okg[d + 1]) > 0, listput(fail, mm)));
    print("G2 D = ", D, ", m <= ", M, ", primes dividing (m+1)(m+2) only: not certified at m in ", Vec(fail));
    print("G3 D = ", D, ": prime powers with p > 4D-5: ", tot, "; exceptions to H1: ", #exc,
          "; of these with N/p^e <= p: ", small, "; [m, p, N/p^e]: ", Vec(exc))); }

\\ ---------- Part Z: negative controls ----------
{ my(rej = 0, tot = 0, P0, P1, S0, S1, cm, a, Q, k1, k2, k3, E, e, P);
  \\ a shift outside {0, 1, D-1, D}: two common unit roots are possible
  tot++; P0 = PN(2, 6, 3); P1 = PN(2, 6, 4); cm = common(segs(P0, 19), segs(P1, 19));
  if (sum(i = 1, #cm, cm[i][2]) == 2, rej++);
  \\ a polynomial against itself is never certified
  tot++; P0 = PN(2, 3, 12); a = adm(common(segs(P0, 13), segs(P0, 13)), 12);
  if (a[13], rej++);
  \\ a forced common factor c^2+1 survives at every prime
  tot++; P0 = (c^2 + 1)*PN(2, 3, 9); P1 = (c^2 + 1)*PN(2, 3, 10); a = 1;
  forprime (p = 2, 40, a = a && adm(common(segs(P0, p), segs(P1, p)), 11)[3]);
  if (a && poldegree(gcd(P0, P1)) == 2, rej++);
  \\ the recurrence fails for a wrong index
  tot++; P = Phi(3, 5); Q = Phi(3, 4);
  E = vector(3, i, Iab(2*(3 + i) + 1, 4 + i));
  k1 = Q[1,2]; k2 = P[1,1]*Q[1,2] + P[1,2]*Q[2,2]; k3 = P[1,2]*matdet(Q);
  if (k1*E[3] - k2*E[2] + k3*E[1] == 0 && k1*E[3] - k2*E[2] + k3*Iab(2*4, 5) != 0, rej++);
  \\ a cubic with one real root
  tot++; if (poldisc(c^3 + c + 1) < 0 && polsturm(c^3 + c + 1) == 1, rej++);
  \\ the valuation pattern fails without the size condition on the prime
  tot++; a = 0;
  for (mm = 1, 300, my(p = maxprime(mm + 1));
    if (p >= 5 && 3*((mm + 1)/p) > p - 1 && (mm + 1) % p^2 != 0 && (mm + 1)/p < p,
      if (segs(PN(2, 3, mm), p) != predI0(p, (mm + 1)/p), a++)));
  if (a > 0, rej++);
  print("Z1 negative controls rejected: ", rej, " of ", tot);
  if (rej != tot, bad++); }
print("total failures: ", bad);
