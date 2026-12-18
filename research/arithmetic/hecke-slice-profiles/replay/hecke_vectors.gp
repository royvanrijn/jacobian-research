\\ Hecke vectors T_n v for n <= B on weight 2 modular symbols of sign +1 and prime level N.
\\
\\ Environment: HECKE_LEVEL, HECKE_PART, HECKE_PARTS, HECKE_WORK and optionally HECKE_SEED (default 1),
\\ the seed of the random vector u.  Part r of HECKE_PARTS computes the columns T_{pm} v for every
\\ r-th prime p above the cut; part 0 also saves the columns with all prime factors at most the cut
\\ and the matrices of T_2, ..., T_37.
\\
\\ M is the full space of sign +1, of dimension D, in PARI's basis; the Hecke matrices are integral
\\ in that basis.  v = (T_3 - 4) u lies in the cuspidal subspace because T_3 acts as 4 on the
\\ Eisenstein quotient.  For p the largest prime factor of n = pm,
\\     T_n v = T_p (T_m v) - [p divides m] p T_{m/p} v ,
\\ valid because p does not divide the level (B < N).
\\
\\ The work is one block, so that an error stops it before the final line is printed.

default(parisize, 400000000);
default(parisizemax, 8000000000);
hecke(p) = { my(H = mshecke(M, p)); if(denominator(H) != 1, error("non-integral Hecke matrix")); H };
{
  N = eval(getenv("HECKE_LEVEL")); part = eval(getenv("HECKE_PART")); parts = eval(getenv("HECKE_PARTS"));
  work = getenv("HECKE_WORK");
  if(!isprime(N) || N < 100, error("a prime level above 100 is expected"));
  t0 = getwalltime();
  M = msinit(N, 2, 1); D = msdim(M);
  B = (N + 1) \ 6 + 1;                     \\ at least the Sturm bound (N + 1)/6 for Gamma_0(N), N prime
  cut = 43; if(B \ (cut + 1) > cut || B < 37, error("level outside the range of this script"));
  print("level ", N, " part ", part, "/", parts, ": symbol space ", D, ", bound ", B, ", ", getwalltime() - t0, " ms");

  seed = if(getenv("HECKE_SEED"), eval(getenv("HECKE_SEED")), 1);
  setrand(seed); u = vectorv(D, i, random(7) - 3);
  W = matrix(D, B); have = vector(B);
  H3 = hecke(3);
  W[,1] = H3*u - 4*u; have[1] = 1;
  KEEP = List();
  forprime(p = 2, cut,
    H = if(p == 3, H3, hecke(p));
    for(m = 1, B \ p, if(have[m], W[,p*m] = H*W[,m] - if(m % p == 0, p*W[,m \ p], 0); have[p*m] = 1));
    if(p <= 37, listput(KEEP, H)));
  print("primes up to ", cut, " done, ", getwalltime() - t0, " ms");

  big = primes([cut + 1, B]);
  idx = List(); cols = List();
  for(t = 1, #big, if((t - 1) % parts == part,
    p = big[t]; H = hecke(p);
    for(m = 1, B \ p, if(!have[m], error("missing base column")); listput(idx, p*m); listput(cols, H*W[,m]));
    if(t % 20 < parts, print("prime ", p, ", ", getwalltime() - t0, " ms"))));
  writebin(Str(work, "/big_", N, "_", part, ".bin"), [Vec(idx), Vec(cols)]);
  if(part == 0,
    low = select(n -> have[n], [1..B]);
    writebin(Str(work, "/base_", N, ".bin"), [N, D, B, Vec(KEEP), low, vector(#low, t, W[,low[t]]), seed]));
  print("done part ", part, ", ", getwalltime() - t0, " ms");
}
quit
