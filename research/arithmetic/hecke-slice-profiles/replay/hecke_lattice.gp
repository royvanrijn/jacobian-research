\\ The regular representation of T/2T from the Hecke vectors, for prime level N.
\\
\\ Environment: HECKE_LEVEL, HECKE_PARTS, HECKE_WORK and optionally HECKE_PRECISION (K, default 256).
\\ Reads the files written by hecke_vectors.gp and writes mats_<N>.json: the matrices mod 2 of
\\ T_2, ..., T_37 on L/2L, where L is the Z_2-span of the vectors T_n v, n <= B.  The run stops with
\\ "precision too low" unless the 2-adic index 2^e of L has e < K, and with "change the seed" if the
\\ vectors do not span, which happens when v has no component along some eigenform.
\\
\\ The cuspidal subspace is the kernel of the functional eisf with eisf T_3 = 4 eisf.  Dropping a
\\ coordinate i0 at which eisf is odd identifies its 2-adic integral points with Z_2^g, g = D - 1.
\\ L' = mathnfmodid(W', 2^K) is the Hermite form of L + 2^K Z^g.  If its index 2^e has e < K then
\\ 2^e Z_2^g lies in L + 2 * 2^e Z_2^g, hence in L by Nakayama, so L' and L have the same 2-adic
\\ closure and L has full rank.  The matrix C of T_l in the basis L' solves L' C = pi(T_l lift(L')),
\\ computed modulo q = 2^(2K+8); a solution modulo q is the true one modulo q / 2^e.
\\
\\ The work is one block, so that an error stops it before the final line is printed.

default(parisize, 400000000);
default(parisizemax, 16000000000);
put(n, c) = { if(have[n], error("column set twice")); W[,n] = c; have[n] = 1; };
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
  N = eval(getenv("HECKE_LEVEL")); parts = eval(getenv("HECKE_PARTS")); work = getenv("HECKE_WORK");
  K = if(getenv("HECKE_PRECISION"), eval(getenv("HECKE_PRECISION")), 256);
  t0 = getwalltime();
  base = read(Str(work, "/base_", N, ".bin"));
  if(base[1] != N, error("wrong level"));
  D = base[2]; B = base[3]; KEEP = base[4]; g = D - 1; seed = base[7];
  W = matrix(D, B); have = vector(B);
  for(t = 1, #base[5], put(base[5][t], base[6][t]));
  for(r = 0, parts - 1, X = read(Str(work, "/big_", N, "_", r, ".bin")); for(t = 1, #X[1], put(X[1][t], X[2][t])));
  if(vecmin(have) != 1, error("missing columns"));
  print("level ", N, ": ", B, " Hecke vectors loaded, ", getwalltime() - t0, " ms");

  small = primes(12);
  if(#KEEP != 12, error("twelve Hecke matrices expected"));
  H3 = KEEP[2];
  E = matker((H3 - 4)~);
  if(matsize(E)[2] != 1, error("the Eisenstein functional is not unique"));
  eisf = E[,1]; eisf = eisf / content(eisf);
  if(eisf~ * W != 0, error("the Hecke vectors are not cuspidal"));
  i0 = 0; for(i = 1, D, if(i0 == 0 && eisf[i] % 2, i0 = i));
  if(i0 == 0, error("no odd coordinate"));
  print("Eisenstein functional found, coordinate ", i0, " dropped, ", getwalltime() - t0, " ms");

  Wp = W[^i0, ];
  L = mathnfmodid(Wp, 2^K);
  if(matsize(L) != [g, g], error("unexpected shape"));
  for(i = 2, g, for(j = 1, i - 1, if(L[i,j] != 0, error("not upper triangular"))));
  e = sum(i = 1, g, valuation(L[i,i], 2));
  if(prod(i = 1, g, L[i,i]) != 2^e, error("pivots are not powers of two"));
  if(e > K - 1, if(matrank(Wp) < g, error("the Hecke vectors do not span: change the seed"), error("precision too low")));
  for(i = 1, g, if(L[i,i] == 1, for(j = i + 1, g, if(L[i,j] != 0, error("unexpected Hermite form")))));
  sp = select(i -> L[i,i] != 1, [1..g]);
  print("2-adic Hermite form: index 2^", e, ", ", #sp, " nontrivial pivots, ", getwalltime() - t0, " ms");

  q = 2^(2*K + 8);
  c = vector(g, j, lift(Mod(-eisf[if(j < i0, j, j + 1)], q) / eisf[i0]));
  crow = (c * L) % q;
  Lfull = matrix(D, g, i, j, if(i < i0, L[i,j], if(i == i0, crow[j], L[i-1,j])));
  if((eisf~ * Lfull) % q != 0, error("lift is not cuspidal"));
  f = Str(work, "/mats_", N, ".json");
  write(f, "{\"level\": ", N, ", \"symbol_dim\": ", D, ", \"cusp_dim\": ", g, ", \"bound\": ", B, ",");
  write(f, "\"precision\": ", K, ", \"index_valuation\": ", e, ", \"dropped\": ", i0, ", \"seed\": ", seed, ",");
  write(f, "\"pivot_rows\": ", jl(sp), ", \"pivot_valuations\": ", jl(apply(i -> valuation(L[i,i], 2), sp)), ",");
  write(f, "\"pari_version\": ", jl(version()), ", \"primes\": ", jl(small), ",");
  write(f, "\"columns\": [");
  for(k = 1, 12,
    Y = ((KEEP[k] * Lfull) % q)[^i0, ];
    C = solveL(Y) % 2;
    write(f, jl(vector(g, j, fromdigits(Vecrev(C[,j]), 2))), if(k < 12, ",", ""));
    print("T_", small[k], " on L/2L, ", getwalltime() - t0, " ms"));
  write(f, "]}");
  print("done lattice, ", getwalltime() - t0, " ms");
}
quit
