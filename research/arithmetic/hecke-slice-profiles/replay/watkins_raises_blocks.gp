\\ watkins_raises_blocks.gp
\\ The congruence ideal of an elliptic curve in the full 2-adic Hecke block and in the quotient that is
\\ new with fixed signs at its transvection primes (HECKE_WATKINS_TRANSVECTION_RAISES.md).
\\ Usage, from this directory:
\\   nice -n 19 gp -q watkins_raises_blocks.gp < /dev/null 2>&1 | grep -v Warning > ../data/watkins_raises_blocks.txt
\\ Prediction, fixed before the first run: for each listed curve E, with Q its transvection primes,
\\ n_q = v_q(Delta_min) and PT the image of the block algebra T on the kernel of all U_q - a_q(E), q in Q,
\\     lPsi_T(E) = sum_{q in Q} (1 + v2(n_q)) + lPsi_PT(E),     lPsi_T(E) = v2(ellmoddegree(E)),
\\ where lPsi_R(E) is the length of Z_2/lambda_E(Ann_R ker lambda_E). Also the special fibres of T and PT
\\ have the same socle dimension (Theorem C of Volume I).
\\ Method. Modular symbols of both signs (PARI msinit(N,2,0)). On its basis the Hecke operators and the
\\ star involution are integral at these levels; the script checks this. The lattice is the saturated
\\ integer kernel of star - 1. The block is the joint generalized eigenspace modulo 2^K of T_p - a_p(E)
\\ mod 2 for all primes p up to the Sturm bound psi(N)/6, and for the primes dividing N. These T_p
\\ generate the Hecke algebra as a ring (Agashe-Stein). The second block starts from the saturated integer
\\ kernel of star - 1 and of the U_q - a_q(E). The algebra generated does not depend on the lattice.
\\ The method of the block and of the algebra closure is that of watkins_defect_4481.gp.
\\ The script also computes the rank of the block of E[2] at the base level N/prod(Q); see baserank.
\\ Another script may set NOMAIN = 1 and read this file to use run(cv) on other curves; the list CV is then
\\ not run. After run(cv) the global LAST holds
\\   [N, disc K, number of ramified bad primes, #Q, sum over Q of 1 + v2(n_q), v2(ellmoddegree), data of T, data of PT, base rank].
\\ (changing parisize restarts the evaluation at top level, which would abort a read() of this file)
if (type(NOMAIN) == "t_POL", default(parisize, "12G"));
print(version());
K = 140; q = 2^K;
\\ conductors 649, 749, 849, 1477, 1819, 2505, 2815 and 5603 = 13*431 with one transvection prime each,
\\ and 7923 = 3*19*139 with two
CV = [[1,0,0,-1,4], [1,0,0,-4,-5], [1,1,1,5,-4], [1,0,0,-6,7], [1,-1,0,8,-1], [1,0,0,-10,-25], [1,0,0,10,-25], [1,1,1,-14,18], [1,1,1,8,-28]];
t0 = getwalltime();
tm() = (getwalltime() - t0)\1000;
invmod(P) = {my(n = matsize(P)[1], X = lift(Mod(P, 2)^-1), e = 1);
  while (e < K, e = min(2*e, K); X = (X * (2*matid(n) - P*X)) % 2^e); X % q};
rowsof(Mx, R) = vecextract(Mx, Vec(R), vector(matsize(Mx)[2], j, j));
colsof(Mx, C) = vecextract(Mx, vector(matsize(Mx)[1], i, i), Vec(C));
freecols(G) = colsof(G, matindexrank(Mod(G, 2))[2]);
selrows(G) = matindexrank(Mod(G, 2))[1];
\\ The joint generalized eigenspace inside a saturated lattice, one prime at a time, so that only one
\\ Hecke matrix of the full level is held in memory. A block in progress is [Bg, Ig, Pinv, Cs]: the
\\ lattice modulo q, rows on which it is invertible, the inverse there, and the list of [p, T_p restricted].
blockinit(Bg) = {my(Ig = selrows(Bg));
  if (#Ig != matsize(Bg)[2], error("starting lattice not saturated"));
  [Bg, Ig, invmod(rowsof(Bg, Ig)), List()]};
\\ restrict T = T_p to the current lattice and cut it to the generalized eigenspace of the residue ep
blockstep(S, p, ep, T) = {
  my(Bg = S[1], Ig = S[2], Pinv = S[3], Cs = S[4], r = matsize(Bg)[2], C, X, Y, s);
  if (r == 0, return(S));
  C = (Pinv * ((rowsof(T, Ig) * Bg) % q)) % q;
  X = C - ep*matid(r); s = ceil(log(r*K + 1)/log(2)) + 1; Y = X;
  for (i = 1, s, Y = (Y*Y) % q);
  if (matrank(Mod(Y, 2)) == r, return([matrix(matsize(Bg)[1], 0), [], 0, List()]));
  if (Y % 2 != 0,
    my(Kg = matkermod(Y, q), Kb, I2, Q2);
    Kb = freecols(Kg % q);
    if (matsize(Kb)[2] != r - matrank(Mod(Y, 2)), error("kernel rank at ", p));
    if ((Y*Kb) % q != 0, error("kernel check at ", p));
    I2 = selrows(Kb); Q2 = invmod(rowsof(Kb, I2));
    for (j = 1, #Cs, Cs[j][2] = (Q2 * rowsof(Cs[j][2]*Kb, I2)) % q);
    C = (Q2 * rowsof(C*Kb, I2)) % q;
    Bg = (Bg*Kb) % q; r = matsize(Kb)[2];
    Ig = selrows(Bg); Pinv = invmod(rowsof(Bg, Ig)));
  listput(Cs, [p, C]);
  [Bg, Ig, Pinv, Cs]};
\\ returns [rank, [p, T_p restricted]]
blockend(S) = {my(Cs = S[4]);
  if (matsize(S[1])[2] == 0, error("empty block"));
  for (i = 1, #Cs, for (j = i + 1, min(#Cs, i + 6),
    if ((Cs[i][2]*Cs[j][2] - Cs[j][2]*Cs[i][2]) % q != 0, error("restricted operators do not commute"))));
  [matsize(S[1])[2], Vec(Cs)]};
\\ the lattice of star = +1 in the modular symbols M
starlattice(M) = {my(d = msdim(M), st = msstar(M), Wp);
  if (denominator(st) != 1, error("nonintegral star involution"));
  Wp = matrixqz(matker(st - matid(d)), -2);
  if (st*Wp != Wp || matrank(Mod(Wp, 2)) != matsize(Wp)[2], error("lattice of star = +1"));
  [st, Wp]};
integralhecke(M, p) = {my(T = mshecke(M, p)); if (denominator(T) != 1, error("nonintegral Hecke matrix at ", p)); T};
\\ Rank of the block of E[2] at the level Nb = N/prod(Qs). The residues are those of E, and 0 at the
\\ primes of Qs, where Frobenius is a transvection. All primes up to the Sturm bound Bnd of the full level
\\ N are used: a mod 2 eigensystem of level Nb with these residues gives, with U_q = 1 at the primes of
\\ Qs, a mod 2 eigenform of level N with the coefficients of E up to that bound. It is then the
\\ reduction of E. So a nonzero rank is equivalent to: E[2] occurs at level Nb.
baserank(E, Nb, Qs, Bnd) = {
  my(fa = factor(Nb)[,1], M = msinit(Nb, 2, 0), PR = primes([2, Bnd]), S);
  for (i = 1, #fa, if (fa[i] > Bnd, PR = concat(PR, [fa[i]])));
  S = blockinit(starlattice(M)[2]);
  for (k = 1, #PR, my(p = PR[k]);
    S = blockstep(S, p, if (setsearch(Set(Qs), p), 0, ellap(E, p) % 2), integralhecke(M, p)));
  matsize(S[1])[2]};
coordof(Hi, Bs, q2, y) = {my(x = Hi*y);
  if (denominator(x) != 1, error("element not in the algebra"));
  if ((Bs*x - y) % q2 != 0, error("coordinate check"));
  x % q2};
\\ the Z_2-algebra generated by the restricted operators, with the eigenvalue of E as an extra coordinate.
\\ returns [rank, Hilbert function of the special fibre, socle dimension, Phi, lPhi, lPsi]
blockalg(Cs, r, E) = {
  my(n2 = r*r + 1, G, H, Sg = List(), Bs, nb, piv, asum, jmin, K2, q2, Hi, one, gam, lam, lam2, mA, cur, dims = List(), soc, kk, k0, J, Z, sn, ph, An, la, psi);
  my(aug = (C, lv) -> concat(vector(r*r, k, C[(k-1)%r + 1, (k-1)\r + 1]), [lv % q])~);
  my(unaug = v -> matrix(r, r, i, j, v[(j-1)*r + i]));
  my(spv = Hh -> select(j -> valuation(Hh[j,j], 2) < K/2, vector(n2, j, j)));
  G = vector(#Cs, k, [Cs[k][2], ellap(E, Cs[k][1])]);
  H = mathnfmodid(Mat(aug(matid(r), 1)), q);
  \\ a generator already in the lattice is skipped; the final lattice is closed under the kept
  \\ generators and contains all of them, so it is the algebra generated by all of them
  for (k0 = 1, #G,
    if (mathnfmodid(concat(H, Mat(aug(G[k0][1], G[k0][2]))), q) == H, next);
    listput(Sg, k0);
    for (round = 1, 200,
      my(B0 = colsof(H, spv(H)), new = List(), H2);
      for (a = 1, matsize(B0)[2], my(b = B0[,a], tb = unaug(b));
        for (j = 1, #Sg, my(k = Sg[j]); listput(new, aug((tb*G[k][1]) % q, b[n2]*G[k][2]))));
      H2 = mathnfmodid(concat(B0, Mat(Vec(new))), q);
      if (H2 == H, break);
      if (round == 200, error("closure did not stabilise"));
      H = H2));
  for (k0 = 1, #G, if (mathnfmodid(concat(H, Mat(aug(G[k0][1], G[k0][2]))), q) != H, error("generator not in the algebra")));
  piv = spv(H); Bs = colsof(H, piv); nb = #piv;
  if (nb != r, error("algebra rank ", nb, " differs from block rank ", r));
  asum = sum(k = 1, nb, valuation(H[piv[k], piv[k]], 2));
  jmin = vecmin(concat([K], select(v -> v >= K/2, vector(n2, j, valuation(H[j,j], 2)))));
  K2 = jmin - 2*asum - 8; q2 = 2^K2;
  if (K2 < 48, error("precision exhausted: ", [jmin, asum]));
  Hi = matsolve(H~, colsof(matid(n2), piv))~;
  my(coord = y -> coordof(Hi, Bs, q2, y));
  one = coord(aug(matid(r), 1));
  gam = matrix(nb, nb, i, j, coord(aug((unaug(Bs[,i])*unaug(Bs[,j])) % q, Bs[n2,i]*Bs[n2,j])));
  my(mult = (x, y) -> sum(i = 1, nb, sum(j = 1, nb, x[i]*y[j]*gam[i,j])) % q2);
  my(ev = k -> vector(nb, i, i == k)~);
  lam = vector(nb, k, Bs[n2, k]);
  \\ special fibre: Hilbert function and socle
  lam2 = lam % 2;
  mA = matker(Mod(Mat(lam2), 2));
  cur = mA; listput(dims, matrank(cur));
  while (matrank(cur) > 0,
    my(P = List());
    for (a = 1, matsize(cur)[2], for (b = 1, matsize(mA)[2],
      listput(P, Mod(mult(lift(cur[,a]), lift(mA[,b])), 2))));
    cur = matimage(Mat(Vec(P))); listput(dims, matrank(cur)));
  if (matsize(mA)[2] == 0, soc = nb,
    soc = nb - matrank(Mod(matconcat(vector(matsize(mA)[2], b, matrix(nb, nb, i, k, mult(ev(k), lift(mA[,b]))[i]))~), 2)));
  \\ Phi = J/J^2 and Psi = Z_2/lam(Ann J) for J = ker lam
  kk = K2 - 10;
  my(qq = 2^kk);
  for (k = 1, nb, if (lam[k] % 2, k0 = k; break));
  if (nb == 1, return([nb, [1], 1, [], 0, 0]));
  J = vector(nb - 1, i, my(k = if (i < k0, i, i + 1)); (ev(k) - lift(Mod(lam[k], qq)/Mod(lam[k0], qq))*ev(k0)) % qq);
  Z = List();
  for (a = 1, #J, for (b = a, #J, my(z = mult(J[a], J[b]) % qq);
    listput(Z, vector(nb - 1, i, z[if (i < k0, i, i + 1)])~)));
  sn = matsnf(mathnf(concat(Mat(Vec(Z)), qq*matid(nb - 1))));
  ph = select(x -> x != 1, apply(x -> gcd(x, qq), sn));
  if (#select(x -> x == qq, ph), error("Phi not finite at this precision"));
  An = matrix(nb*(nb - 1), nb, row, col, my(b = (row - 1)\nb + 1, i = (row - 1)%nb + 1); mult(ev(col), J[b])[i]);
  la = matkermod(An % qq, qq);
  psi = vecmin(vector(matsize(la)[2], c, my(v = sum(k = 1, nb, lam[k]*la[k, c]) % qq); if (v, valuation(v, 2), kk)));
  if (psi > kk - 20, error("Psi not determined at this precision"));
  [nb, concat([1], vector(#dims - 1, i, dims[i] - dims[i+1])), soc, ph, sum(i = 1, #ph, valuation(ph[i], 2)), psi]};
run(cv) = {
  my(E = ellinit(cv), N = ellglobalred(E)[1], fa = factor(N)[,1], Kf = nfinit(polredbest(elldivpol(E, 2))),
     Bnd, M, d, PR, Qs = List(), Bsum = 0, X, st, Wp, W0, S1, S2, F, A1, A2, vm, Nb, rb, typ = List());
  Bnd = (N*prod(i = 1, #fa, 1 + 1/fa[i]))\6;
  for (i = 1, #fa, my(p = fa[i], e = valuation(E.disc, p), np = #idealprimedec(Kf, p));
    listput(typ, [p, e, ellap(E, p), if (e % 2, "ram", np == 2, "Q", "R")]);
    if (e % 2 == 0 && np == 2, listput(Qs, p); Bsum += 1 + valuation(e, 2)));
  vm = valuation(ellmoddegree(E), 2);
  print("curve ", cv, ": conductor ", N, " = ", fa~, ", cubic field discriminant ", Kf.disc,
        ", [p, n_p, a_p, type] = ", Vec(typ), ", a_2 = ", ellap(E, 2));
  print("  sel2 = ", #ell2cover(E), ", rank bounds ", ellrank(E)[1..2], ", v2(ellmoddegree) = ", vm, ", sum over Q of 1 + v2(n_q) = ", Bsum);
  M = msinit(N, 2, 0); d = msdim(M);
  PR = primes([2, Bnd]); for (i = 1, #fa, if (fa[i] > Bnd, PR = concat(PR, [fa[i]])));
  [st, Wp] = starlattice(M);
  X = matconcat(concat([st - matid(d)], vector(#Qs, i, integralhecke(M, Qs[i]) - ellap(E, Qs[i])*matid(d)))~);
  W0 = matrixqz(matker(X), -2);
  if (X*W0 != 0 || matrank(Mod(W0, 2)) != matsize(W0)[2], error("kernel of the signs"));
  print("  modular symbols of dimension ", d, ", star = +1 lattice of rank ", matsize(Wp)[2], ", lattice of the signs of rank ",
        matsize(W0)[2], ", Sturm bound ", Bnd, ", ", #PR, " primes, precision 2^", K, "  (", tm(), " s)");
  S1 = blockinit(Wp); S2 = blockinit(W0);
  for (k = 1, #PR, my(p = PR[k], ep = ellap(E, p) % 2, T = integralhecke(M, p));
    S1 = blockstep(S1, p, ep, T); S2 = blockstep(S2, p, ep, T));
  F = blockend(S1); A1 = blockalg(F[2], F[1], E);
  print("  full block T:  rank ", A1[1], ", Hilbert function ", A1[2], ", socle dimension ", A1[3],
        ", Phi = ", A1[4], ", lPhi = ", A1[5], ", lPsi = ", A1[6], "  (", tm(), " s)");
  F = blockend(S2); A2 = blockalg(F[2], F[1], E);
  print("  quotient PT:   rank ", A2[1], ", Hilbert function ", A2[2], ", socle dimension ", A2[3],
        ", Phi = ", A2[4], ", lPhi = ", A2[5], ", lPsi = ", A2[6], "  (", tm(), " s)");
  Nb = N/vecprod(Vec(Qs)); rb = baserank(E, Nb, Vec(Qs), Bnd);
  print("  block of E[2] at the base level ", Nb, ": rank ", rb,
        if (#Qs == 1, Str(";  rank T - 2*(base rank) - rank PT = ", A1[1] - 2*rb - A2[1], " (forms new at q with the other sign)"), ""),
        "  (", tm(), " s)");
  print("  formula lPsi_T = sum + lPsi_PT: ", A1[6], " = ", Bsum, " + ", A2[6], ": ", A1[6] == Bsum + A2[6],
        ";  lPsi_T = v2(ellmoddegree): ", A1[6] == vm, ";  socle dimensions agree: ", A1[3] == A2[3]);
  LAST = [N, Kf.disc, #select(x -> x[4] == "ram", Vec(typ)), #Qs, Bsum, vm, A1, A2, rb];
  [A1[6] == Bsum + A2[6], A1[6] == vm, A1[3] == A2[3]]};
{
if (type(NOMAIN) == "t_POL",
  my(ok = [0, 0, 0]);
  for (c = 1, #CV, my(R = iferr(run(CV[c]), err, print("  FAILED: ", err); [0, 0, 0])); ok += vector(3, i, R[i]));
  print("curves: ", #CV, "; formula holds at ", ok[1], "; lPsi_T = v2(ellmoddegree) at ", ok[2], "; socle dimensions agree at ", ok[3]));
}
