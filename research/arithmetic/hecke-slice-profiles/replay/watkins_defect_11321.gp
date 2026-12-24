\\ watkins_defect_11321.gp
\\ The integral ordinary 2-adic Hecke block at level 11321 and the Wiles defects of its Z_2-points.
\\ Same method and code as watkins_defect_4481.gp; only the level and the curves change.
\\ Usage, from this directory (about 28 minutes, 4.5 GB):
\\   nice -n 19 gp -q watkins_defect_11321.gp < /dev/null 2>&1 | grep -v Warning > ../data/watkins_defect_11321.txt
\\ Curves. LMFDB lists three curves of conductor 11321, each alone in its isogeny class. Two have
\\ discriminant +11321: 11321.a1=[1,0,0,-26,-53] (rank 2, modular degree 692) and 11321.c1=[1,1,0,-13,-24]
\\ (rank 1, modular degree 528); their 2-torsion fields are the cubic field of discriminant 11321, so they
\\ lie in the block. 11321.b1=[1,1,0,6,1] has discriminant -11321 and a different residual representation;
\\ the script only checks that its a_p differ mod 2 from the block's.
\\ Prediction fixed before the first run (HECKE_WATKINS_SCALAR_AT_TWO.md, hypothesis (D)), written after
\\ the LMFDB modular degrees were seen, so only delta and Phi are blind:
\\   E_a=11321.a1: lPsi = 2 = v2(692), delta = 2, Phi = (Z/2)^4;
\\   E_c=11321.c1: lPsi = 4 = v2(528), delta = 2, lPhi = 6 with Phi/2Phi = (Z/2)^4;
\\   special fibre with e(A) = 4 (Theorem I.1.4.1).
\\ Method. Modular symbols of sign +1 (PARI msinit); the Hecke matrices are integral on PARI's basis,
\\ so this Z^d is a Hecke-stable lattice. The block is the joint generalized eigenspace (computed modulo
\\ 2^K) of T_p - a_p(E_a) mod 2 for all primes p <= (N+1)/6 = 1887, the Sturm bound; these residues
\\ determine the maximal ideal, and the T_p with p <= 1887 generate the Hecke algebra (Agashe-Stein,
\\ appendix to Lario-Schoof). The block algebra is generated as a Z_2-algebra by the restricted T_p; its
\\ elements carry the eigenvalues of the listed curves as extra coordinates. The closure keeps the block
\\ rank only if each listed eigenvalue system is a ring homomorphism on the block algebra.
default(parisize, "8G");
print(version());
N = 11321; K = 120; q = 2^K; Bnd = (N + 1)/6;
CV = [["E_a", [1,0,0,-26,-53]], ["E_c", [1,1,0,-13,-24]]];
nc = #CV; EC = vector(nc, c, ellinit(CV[c][2]));
{
my(Eo = ellinit([1,1,0,6,1]), P = select(p -> ellap(Eo, p) % 2 != ellap(EC[1], p) % 2, primes([3, 200])));
print("11321.b1 [1,1,0,6,1]: conductor ", ellglobalred(Eo)[1], ", primes p < 200 with a_p different mod 2 from E_a: ",
      P[1..min(#P, 5)], ", outside the block: ", #P > 0);
}
t0 = getwalltime();
tm() = (getwalltime() - t0)\1000;
invmod(P) = {my(n = matsize(P)[1], X = lift(Mod(P, 2)^-1), e = 1);
  while (e < K, e = min(2*e, K); X = (X * (2*matid(n) - P*X)) % 2^e); X % q};
rowsof(Mx, R) = vecextract(Mx, Vec(R), vector(matsize(Mx)[2], j, j));
colsof(Mx, C) = vecextract(Mx, vector(matsize(Mx)[1], i, i), Vec(C));
freecols(G) = colsof(G, matindexrank(Mod(G, 2))[2]);
selrows(G) = matindexrank(Mod(G, 2))[1];
{
for (c = 1, nc, my(E = EC[c]);
  print(CV[c][1], " ", CV[c][2], ": conductor ", ellglobalred(E)[1], ", root number ", ellrootno(E),
        ", W_N = ", -ellap(E, N), ", ellrank bounds ", ellrank(E)[1..2], ", sel2 (ell2cover) ", #ell2cover(E),
        ", v2(ellmoddegree) = ", valuation(ellmoddegree(E), 2)));
}
M = msinit(N, 2, 1); d = msdim(M);
PR = primes([2, Bnd]);
print("level ", N, ", modular symbols of dimension ", d, ", Sturm bound ", Bnd, ", ", #PR, " primes, precision 2^", K);
Bg = matid(d); r = d; Ig = vector(d, i, i); Pinv = matid(d);
Cs = List();
{
for (k = 1, #PR,
  my(p = PR[k], Tp, C, X, Y, ep = ellap(EC[1], p) % 2, s);
  for (c = 2, nc, if (ellap(EC[c], p) % 2 != ep, error("residual mismatch at ", p)));
  Tp = mshecke(M, p);
  if (denominator(Tp) != 1, error("nonintegral T_", p));
  C = (Pinv * (rowsof(Tp, Ig) * Bg)) % q;
  X = C - ep*matid(r); s = ceil(log(r*K + 1)/log(2)) + 1; Y = X;
  for (i = 1, s, Y = (Y*Y) % q);
  if (Y % 2 != 0,
    my(Kg = matkermod(Y, q), Kb, I2, Q2);
    Kb = freecols(Kg % q);
    if (matsize(Kb)[2] != r - matrank(Mod(Y, 2)), error("kernel rank at ", p));
    if ((Y*Kb) % q != 0, error("kernel check at ", p));
    I2 = selrows(Kb); Q2 = invmod(rowsof(Kb, I2));
    for (j = 1, #Cs, Cs[j][2] = (Q2 * rowsof(Cs[j][2]*Kb, I2)) % q);
    C = (Q2 * rowsof(C*Kb, I2)) % q;
    Bg = (Bg*Kb) % q; r = matsize(Kb)[2];
    Ig = selrows(Bg); Pinv = invmod(rowsof(Bg, Ig));
    print("  T_", p, " - ", ep, ": joint generalized eigenspace of rank ", r, "  (", tm(), " s)"));
  listput(Cs, [p, C]));
}
print("block rank ", r, " after all primes <= ", Bnd, "  (", tm(), " s)");
Wn = msatkinlehner(M, N);
Cw = (Pinv * (rowsof(Wn, Ig) * Bg)) % q;
{
my(ok = 1);
for (i = 1, #Cs, if ((Cs[i][2]*Cw - Cw*Cs[i][2]) % q != 0, ok = 0);
  for (j = i + 1, min(#Cs, i + 12), if ((Cs[i][2]*Cs[j][2] - Cs[j][2]*Cs[i][2]) % q != 0, ok = 0)));
print("restricted operators commute (all with W, neighbours among T_p): ", ok);
print("W_N^2 = 1: ", (Cw*Cw - matid(r)) % q == 0, "   Fricke ranks (+1,-1): ",
      [(r + centerlift(Mod(trace(Cw), q)))/2, (r - centerlift(Mod(trace(Cw), q)))/2]);
}
\\ ---- the block algebra as a Z_2-lattice, with one eigenvalue coordinate per listed curve
n2 = r*r + nc; ix(c) = r*r + c;
aug(C, lv) = concat(vector(r*r, k, C[(k-1)%r + 1, (k-1)\r + 1]), lv % q)~;
unaug(v) = matrix(r, r, i, j, v[(j-1)*r + i]);
G = vector(#Cs, k, [Cs[k][2], vector(nc, c, ellap(EC[c], Cs[k][1]))]);
\\ PARI's HNF of L + 2^K Z^n can put pivots 2^(K-c), c small, in rows below a non-saturated projection;
\\ those columns lie in 2^(K-c) L and are precision artifacts. A genuine direction has a small pivot.
smallpiv(H) = select(j -> valuation(H[j,j], 2) < K/2, vector(matsize(H)[2], j, j));
basecols(H) = colsof(H, smallpiv(H));
{
H = mathnfmodid(Mat(aug(matid(r), vector(nc, c, 1))), q);
for (round = 1, 20,
  my(Bs = basecols(H), new = List(), H2);
  for (a = 1, matsize(Bs)[2], my(b = Bs[,a], tb = unaug(b));
    for (k = 1, #G, listput(new, aug((tb*G[k][1]) % q, vector(nc, c, b[ix(c)]*G[k][2][c])))));
  H2 = mathnfmodid(concat(Bs, Mat(Vec(new))), q);
  print("  closure round ", round, ": algebra rank ", matsize(basecols(H2))[2], "  (", tm(), " s)");
  if (H2 == H, break); H = H2);
}
Bs = basecols(H); nb = matsize(Bs)[2];
piv = smallpiv(H);
print("HNF pivot valuations below 2^K: ", select(v -> v < K, vector(n2, j, valuation(H[j,j], 2))));
amax = vecmax(vector(nb, k, valuation(H[piv[k], piv[k]], 2)));
jmin = vecmin(concat([K], select(v -> v >= K/2, vector(n2, j, valuation(H[j,j], 2)))));
K2 = jmin - 2*amax - 8; q2 = 2^K2;
print("Hecke block algebra: Z_2-rank ", nb, " (= block rank ", r, "), largest pivot 2^", amax, ", working precision 2^", K2);
coord(y) = {my(x = matsolve(H, y)); if (denominator(x) != 1, error("element not in the algebra"));
  vector(nb, k, x[piv[k]] % q2)~};
one = coord(aug(matid(r), vector(nc, c, 1)));
{
print("W_N lies in the algebra generated by T_p, p <= ", Bnd, ": ",
      iferr(coord(aug(Cw, vector(nc, c, -ellap(EC[c], N)))); 1, err, 0));
}
gam = matrix(nb, nb, i, j, coord(aug((unaug(Bs[,i])*unaug(Bs[,j])) % q, vector(nc, c, Bs[ix(c),i]*Bs[ix(c),j]))));
mult(x, y) = sum(i = 1, nb, sum(j = 1, nb, x[i]*y[j]*gam[i,j])) % q2;
ev(k) = vector(nb, i, i == k)~;
TPc = vector(9, k, coord(aug(G[k][1], G[k][2])));
\\ ---- special fibre
{
my(lam2 = vector(nb, k, Bs[ix(1), k] % 2), mA, dims = List(), cur);
mA = matker(Mod(Mat(lam2), 2));
cur = mA; listput(dims, matrank(cur));
while (matrank(cur) > 0,
  my(P = List());
  for (a = 1, matsize(cur)[2], for (b = 1, matsize(mA)[2],
    listput(P, Mod(mult(lift(cur[,a]), lift(mA[,b])), 2))));
  cur = matimage(Mat(Vec(P))); listput(dims, matrank(cur)));
print("special fibre: length ", nb, ", e(A) = ", dims[1] - dims[2], ", Hilbert function ",
      concat([1], vector(#dims - 1, i, dims[i] - dims[i+1])));
}
\\ ---- Wiles defect at a point lam (vector of values on the basis), modulo 2^kk:
\\ Phi = J/J^2 for J = ker lam, Psi = Z_2/lam(Ann J), delta = lPhi - lPsi.
defect(lam, kk) = {
  my(qq = 2^kk, k0 = 0, J, Z, sn, ph, An, la, psi);
  for (k = 1, nb, if (lam[k] % 2, k0 = k; break));
  J = vector(nb - 1, i, my(k = if (i < k0, i, i + 1)); (ev(k) - lift(Mod(lam[k], qq)/Mod(lam[k0], qq))*ev(k0)) % qq);
  Z = List();
  for (a = 1, #J, for (b = a, #J, my(z = mult(J[a], J[b]) % qq);
    listput(Z, vector(nb - 1, i, z[if (i < k0, i, i + 1)])~)));
  sn = matsnf(mathnf(concat(Mat(Vec(Z)), qq*matid(nb - 1))));
  ph = select(x -> x != 1, apply(x -> gcd(x, qq), sn));
  An = matrix(nb*(nb - 1), nb, row, col, my(b = (row - 1)\nb + 1, i = (row - 1)%nb + 1); mult(ev(col), J[b])[i]);
  la = matkermod(An % qq, qq);
  psi = vecmin(vector(matsize(la)[2], c, my(v = sum(k = 1, nb, lam[k]*la[k, c]) % qq); if (v, valuation(v, 2), kk)));
  [ph, sum(i = 1, #ph, valuation(ph[i], 2)), psi]};
{
for (c = 1, nc,
  my(lam = vector(nb, k, Bs[ix(c), k]), D = defect(lam, K2 - 10));
  print(CV[c][1], " ", CV[c][2], ": Phi = ", D[1], ", lPhi = ", D[2], ", lPsi = ", D[3],
        ", delta = ", D[2] - D[3], ";  v2(ellmoddegree) = ", valuation(ellmoddegree(EC[c]), 2)));
}
\\ ---- all Z_2-points of the block, from a generic element
{
my(cg = vector(nb, k, k^2 + 3*k + 1)~, Rg, f, fa, nlin = 0, kk = 60);
Rg = matrix(nb, nb, i, j, mult(cg, ev(j))[i]);
f = charpoly(Rg);
fa = factorpadic(f, 2, kk);
print("Q_2-factors of a generic element: degrees ", apply(poldegree, fa[,1]~), ", exponents ", fa[,2]~);
for (i = 1, #fa[,1], if (poldegree(fa[i,1]) == 1,
  my(rho = truncate(-polcoef(fa[i,1], 0)/polcoef(fa[i,1], 1)), Lk, best, lam, D, kv = 40, tag = "other");
  nlin++;
  Lk = matkermod((Rg~ - rho*matid(nb)) % 2^kv, 2^kv);
  best = 0; for (j = 1, matsize(Lk)[2], if ((Lk[,j]~*one) % 2, best = j; break));
  if (!best, error("no unit eigencovector"));
  lam = lift(Mod(Lk[,best]~, 2^kv) / Mod(Lk[,best]~*one, 2^kv));
  for (c = 1, nc, if (lam % 2^30 == vector(nb, k, Bs[ix(c), k]) % 2^30, tag = CV[c][1]));
  D = defect(lam, kv - 12);
  print("  Z_2-point ", nlin, " (", tag, "): Phi = ", D[1], ", lPhi = ", D[2], ", lPsi = ", D[3], ", delta = ", D[2] - D[3]);
  print("    a_p for p = 2..23, centred modulo 2^", kv, ": ", vector(9, k, centerlift(Mod(lam*TPc[k], 2^kv))))));
print("number of Z_2-points: ", nlin, "  (", tm(), " s)");
}
