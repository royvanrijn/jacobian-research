\\ Weight-one doubling at the level of the cubic discriminant: a test of statement (W) of
\\ HECKE_WATKINS_TRANSVECTION_RAISES.md, section "The exponent is positive".
\\
\\ Setting. K is a non-Galois cubic field of odd squarefree discriminant D in which 2 is not inert
\\ (Frobenius at 2 has order at most two in S_3). rho is the representation of G_Q on F_2^2 through
\\ Gal(normal closure / Q) = S_3 = GL_2(F_2). Define phi = sum c_n q^n in F_2[[q]] by
\\   c_n multiplicative;
\\   c_{p^j} = 1                                   for p | D;
\\   c_l = trace rho(Frob_l), c_{l^(j+1)} = c_l c_{l^j} + c_{l^(j-1)}   for l not dividing D
\\ (so c_l = 1 exactly when l is inert in K; in particular c_2 = 0).
\\
\\ PREDICTION, written before the first run:
\\   (W)  phi(q) and phi(q^2) are both reductions modulo 2 of forms in S_2(Gamma_0(|D|); Z),
\\        for every field in the list, complex or real.
\\ For D < 0 this is proved in the note by theta series. For D > 0 it is derived there from Wiese's
\\ theorem on dihedral representations and the diamond descent of Volume I; this run is the only
\\ numerical test of that derivation.
\\ CONTROL: phi(q^w), w the least odd prime not dividing D, has level w|D| and is not expected to lie
\\ in the reduction at level |D|. The control is reported; it is not a prediction of the note.
\\
\\ Method. The cusp space is mfinit([|D|,2],1). Its coefficient matrix to B = 2*Sturm + 20 terms is
\\ saturated with matrixqz(,-2); since B is at least the Sturm bound psi(|D|)/6, the saturated lattice is
\\ S_2(Gamma_0(|D|); Z) truncated at B. Membership modulo 2 is tested by matinverseimage. A truncated
\\ membership is evidence for (W), not a proof.
\\
\\ Usage: nice -n 19 gp -q watkins_raises_weight_one.gp < /dev/null 2>&1 | grep -v Warning > ../data/watkins_raises_weight_one.txt

default(parisize, "3G");

XC = 600;    \\ complex fields: |D| <= XC
XR = 1300;   \\ real fields: D <= XR

sturm(N) = { my(f = factor(N)[,1], psi = N); for (i = 1, #f, psi = psi*(1 + 1/f[i])); floor(psi/6) };

\\ coefficients c_1..c_B of phi
phivec(K, D, B) =
{ my(c = vector(B), t, dec, pw, p1, p2, cur, f);
  c[1] = 1;
  forprime (l = 2, B,
    if (D % l == 0, t = -1,
      dec = idealprimedec(K, l);
      t = (#dec == 1 && dec[1].f == 3));
    p2 = 1; p1 = if (t == -1, 1, t); pw = l; c[pw] = p1;
    while (pw*l <= B,
      pw *= l;
      cur = if (t == -1, 1, (t*p1 + p2) % 2);
      c[pw] = cur; p2 = p1; p1 = cur));
  for (n = 2, B,
    f = factor(n);
    if (#f~ > 1, c[n] = prod(i = 1, #f~, c[f[i,1]^f[i,2]]) % 2));
  c
};

\\ c(q) -> c(q^w), truncated
vshift(c, w) = { my(B = #c); vector(B, n, if (n % w == 0, c[n/w], 0)) };

testfield(pol) =
{ my(K = nfinit(pol), D = K.disc, N = abs(D), dec2 = idealprimedec(K, 2));
  my(B = 2*sturm(N) + 20, mf = mfinit([N, 2], 1), d = mfdim(mf));
  my(A = mfcoefs(mf, B), L, L2, c, w, res);
  A = A[2..B+1, ];                         \\ drop the constant terms
  L = matrixqz(A, -2);
  if (matsize(L) != [B, d], error("lattice rank"));
  L2 = Mod(L, 2);
  if (matrank(L2) != d, error("lattice not saturated at 2"));
  c = phivec(K, D, B);
  w = 3; while (N % w == 0, w = nextprime(w + 1));
  res = vector(3, i, #matinverseimage(L2, Mod(vshift(c, [1, 2, w][i])~, 2)) > 0);
  print([D, pol, if (#dec2 == 3, "2 split", "2 = p1 p2"), d, sturm(N), B, res[1], res[2], [w, res[3]]]);
  [D, res]
};

good(pol) =
{ my(D = nfdisc(pol), dec);
  if (D % 2 == 0 || !issquarefree(D), return(0));
  dec = idealprimedec(nfinit(pol), 2);
  !(#dec == 1 && dec[1].f == 3)
};

print("PARI/GP ", version());
print("rows: [D, polynomial, splitting of 2, dim S_2(Gamma_0(|D|)), Sturm bound, B, phi(q) in lattice mod 2, phi(q^2) in lattice mod 2, [w, control phi(q^w)]]");
{
  my(LC = select(good, nflist("S3", [1, XC], 1)), LR = select(good, nflist("S3", [1, XR], 0)));
  my(okc = 0, okr = 0, ctl = 0, r);
  print("complex cubic fields, odd squarefree discriminant, 2 not inert, |D| <= ", XC, ": ", #LC);
  for (i = 1, #LC, r = testfield(LC[i]); if (r[2][1] && r[2][2], okc++); if (r[2][3], ctl++));
  print("real cubic fields, odd squarefree discriminant, 2 not inert, D <= ", XR, ": ", #LR);
  for (i = 1, #LR, r = testfield(LR[i]); if (r[2][1] && r[2][2], okr++); if (r[2][3], ctl++));
  print("SUMMARY: (W) holds at ", okc, " of ", #LC, " complex fields and at ", okr, " of ", #LR, " real fields; control in the lattice at ", ctl, " of ", #LC + #LR);
}
