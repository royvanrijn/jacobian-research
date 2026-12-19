\\ The regular representation of T/2T with named operators, for odd squarefree level N.
\\
\\ Environment: HECKE_LEVEL, HECKE_WORK and optionally HECKE_SEED (default 1) and HECKE_PRECISION (K, default 256).
\\ Writes named_<N>.json in HECKE_WORK: the matrices mod 2 on L/2L of T_p for the primes p <= 37 and of U_l for the
\\ primes l dividing N, where L is the Z_2-span of the vectors T_n v, n <= B.  For l dividing N the operator
\\ T_l is U_l.
\\
\\ S is PARI's cuspidal subspace of the modular symbols of sign +1 and level N, of dimension g, with PARI's basis.
\\ The matrices of the Hecke operators in that basis are rational; no integral structure on S is used.  For p the
\\ largest prime factor of n = pm,
\\     T_n = T_p T_m - [p does not divide N and p divides m] p T_{m/p} .
\\ B = floor(index/6) for the index of Gamma_0(N) in SL_2(Z), which is at least index/6 - (index - 1)/N.
\\ The vectors T_n v are multiplied by their common denominator; this does not change the module they span.
\\
\\ L' = mathnfmodid(W, 2^K) is the Hermite form of L + 2^K Z^g.  If its index 2^e has e < K then 2^e Z_2^g lies
\\ in L + 2 * 2^e Z_2^g, hence in L by Nakayama, so L' and L have the same 2-adic closure and L has full rank.
\\ The matrix X of an operator T in the basis L' solves L' X = T L'.  With T = A / (2^a c), A integral and c odd,
\\ L' Z = A L' is solved modulo q = 2^(2K+8), where the solution is the true one modulo q / 2^e; Z must vanish
\\ modulo 2^a, and X = Z / 2^a modulo 2.
\\
\\ The work is one block, so that an error stops it before the final line is printed.

\\ HECKE_STACKMAX (bytes) raises the limit of PARI's stack and HECKE_THREADS sets the number of threads.  With
\\ several threads the kernel computations of mscuspidal ran out of thread stack at level 13823; one thread uses
\\ the main stack, which can grow.
default(parisize, 400000000);
default(parisizemax, if(getenv("HECKE_STACKMAX"), eval(getenv("HECKE_STACKMAX")), 8000000000));
if(getenv("HECKE_THREADS"), default(nbthreads, eval(getenv("HECKE_THREADS"))));
solveL(Y) = {
  my(X = Y % q);
  forstep(t = #sp, 1, -1,
    my(i = sp[t], r = X[i,]);
    if(i < g, r = r - L[i, i+1..g] * X[i+1..g, ]);
    r = r % q;
    if(r % L[i,i] != 0, error("not divisible"));
    X[i,] = r / L[i,i]);
  X
};
jl(v) = Str("[", strjoin(apply(x -> Str(x), v), ","), "]");
{
  N = eval(getenv("HECKE_LEVEL")); work = getenv("HECKE_WORK");
  K = if(getenv("HECKE_PRECISION"), eval(getenv("HECKE_PRECISION")), 256);
  seed = if(getenv("HECKE_SEED"), eval(getenv("HECKE_SEED")), 1);
  if(!issquarefree(N) || N % 2 == 0 || N < 100, error("an odd squarefree level above 100 is expected"));
  t0 = getwalltime();
  M = msinit(N, 2, 1); D = msdim(M);
  S = mscuspidal(M); g = matsize(S[1])[2];
  ell = factor(N)[, 1]~;
  index = prod(i = 1, #ell, ell[i] + 1); B = index \ 6;
  print("level ", N, ": symbols ", D, ", cusp forms ", g, ", bound ", B, ", ", getwalltime() - t0, " ms");

  named = vecsort(concat(primes(12), select(l -> l > 37, ell)));
  \\ HECKE_EXTRA, optional: a vector of further primes not dividing 2N to record, such as "[71]"
  if(getenv("HECKE_EXTRA"), named = vecsort(concat(named, eval(getenv("HECKE_EXTRA"))),, 8));
  todo = vecsort(concat(primes([2, B]), select(p -> p > B, named)));
  setrand(seed); u = vectorv(g, i, random(7) - 3);
  W = matrix(g, B); have = vector(B); W[,1] = u; have[1] = 1;
  KEEP = List(); worst = 1;
  for(t = 1, #todo,
    p = todo[t]; C = mshecke(M, p, S);
    if(matsize(C) != [g, g], error("unexpected Hecke matrix"));
    worst = lcm(worst, denominator(C));
    for(m = 1, B \ p, if(have[m],
      W[,p*m] = C * W[,m] - if(N % p != 0 && m % p == 0, p * W[,m \ p], 0); have[p*m] = 1));
    if(vecsearch(named, p), listput(KEEP, C)));
  if(vecmin(have) != 1 || #KEEP != #named, error("missing columns"));
  den = denominator(W); W = W * den;
  print("Hecke vectors done, denominators ", worst, " and ", den, ", ", getwalltime() - t0, " ms");

  L = mathnfmodid(W, 2^K);
  if(matsize(L) != [g, g], error("unexpected shape"));
  for(i = 2, g, for(j = 1, i - 1, if(L[i,j] != 0, error("not upper triangular"))));
  e = sum(i = 1, g, valuation(L[i,i], 2));
  if(prod(i = 1, g, L[i,i]) != 2^e, error("pivots are not powers of two"));
  if(e > K - 1, if(matrank(W) < g, error("the Hecke vectors do not span: change the seed"), error("precision too low")));
  for(i = 1, g, if(L[i,i] == 1, for(j = i + 1, g, if(L[i,j] != 0, error("unexpected Hermite form")))));
  sp = select(i -> L[i,i] != 1, [1..g]);
  print("2-adic Hermite form: index 2^", e, ", ", #sp, " nontrivial pivots, ", getwalltime() - t0, " ms");

  q = 2^(2*K + 8);
  f = Str(work, "/named_", N, ".json");
  write(f, "{\"level\": ", N, ", \"symbol_dim\": ", D, ", \"cusp_dim\": ", g, ", \"bound\": ", B, ",");
  write(f, "\"precision\": ", K, ", \"index_valuation\": ", e, ", \"seed\": ", seed, ",");
  write(f, "\"pari_version\": ", jl(version()), ", \"primes\": ", jl(named), ", \"level_primes\": ", jl(ell), ",");
  write(f, "\"columns\": [");
  for(k = 1, #named,
    dC = denominator(KEEP[k]); a = valuation(dC, 2);
    if(a + e + 8 > K, error("precision too low"));
    Z = solveL(((KEEP[k] * dC) * L) % q);
    if(Z % 2^a != 0, error("the lattice is not stable"));
    X = (Z / 2^a) % 2;
    write(f, jl(vector(g, j, fromdigits(Vecrev(X[,j]), 2))), if(k < #named, ",", "")));
  write(f, "]}");
  print("done named, ", getwalltime() - t0, " ms");
}
quit
