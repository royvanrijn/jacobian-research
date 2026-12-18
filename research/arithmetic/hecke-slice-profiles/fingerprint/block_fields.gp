default(parisize, 200000000);
default(colors, "no");
\\ Cubic fields that can carry the residual representation of a block of T/2T at an odd squarefree level N.
\\
\\ Environment: BLOCK_LEVELS, a PARI vector of levels such as "[431,503]".  Prints a JSON array with one entry
\\ {"level", "disc", "polynomial"} for every non-cyclic cubic field of discriminant D with |D| = d or 4d, d > 1 a
\\ divisor of N, as returned by nflist.  A representation G_Q -> GL_2(F_2) = S_3 with image S_3 that is
\\ unramified outside 2N, with inertia of order 2 at the odd primes where it ramifies, cuts out such a field or one
\\ whose discriminant has a higher power of 2; the latter are not listed.
{
  lv = eval(getenv("BLOCK_LEVELS"));
  print("{\"pari_version\": \"", version(), "\", \"levels\": ", lv, ", \"fields\": [");
  first = 1;
  for(i = 1, #lv,
    N = lv[i];
    fordiv(N, d,
      if(d > 1,
        for(k = 0, 1,
          L = nflist("S3", d * 4^k);
          for(j = 1, #L,
            print(if(first, "", ","), "{\"level\": ", N, ", \"disc\": ", nfdisc(L[j]), ", \"polynomial\": \"", L[j], "\"}");
            first = 0)))));
  print("]}");
}
quit
