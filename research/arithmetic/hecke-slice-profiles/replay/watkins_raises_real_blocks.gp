\\ watkins_raises_real_blocks.gp
\\ Integral 2-adic Hecke blocks of elliptic curves whose cubic 2-division field K is real
\\ (HECKE_WATKINS_TRANSVECTION_RAISES.md, the theorems "The exponent is positive" and "The base primes").
\\ Usage, from this directory:
\\   nice -n 19 gp -q watkins_raises_real_blocks.gp < /dev/null 2>&1 | grep -v Warning > ../data/watkins_raises_real_blocks.txt
\\ Setting: E of odd squarefree conductor, K real of odd discriminant, k bad primes ramified in K, Q the
\\ transvection primes, no bad prime split completely in K. T is the 2-adic Hecke block of E[2] at the conductor,
\\ PT its quotient new at Q with the signs of E (PT = T if Q is empty), B = sum over Q of 1 + v2(n_q).
\\ PREDICTIONS, written on 24 December 2026 before the first run of this script:
\\   R1  lPsi_PT(E) >= k + 1.
\\   R2  rank PT is divisible by 2^k, and rank PT >= 2^(k+1)   (PT is free over Z_2[C_2^k] with a quotient of rank >= 2).
\\   R3  the block of E[2] at the base level N/prod(Q) has rank divisible by 2^k and at least 2^(k+1).
\\   R4  lPsi_T = B + lPsi_PT (the formula of the note; here also for real K).
\\ What was known before the run. The survey watkins_raises_survey.txt gives v2(ellmoddegree) for these curves:
\\ 3, 5, 3, 2, 5 (with B = 3) and 4. If lPsi_T = v2(ellmoddegree), which holds when the Manin constant is odd, and R4
\\ holds, then R1 is already implied by those values; four of the six curves were chosen with v2 - B = k + 1, so that R1
\\ is sharp there. No rank of a block with real K had been computed or looked at. R2 and R3 are the new tests.
\\ For complex K the corresponding statements have k - 1 in place of k (ranks 4, 6, 2, 4, 2, 8, 4, 4, 2 in
\\ watkins_raises_blocks.txt, with k = 2 at the rank 8 and k = 1 elsewhere).
\\ The functions are those of watkins_raises_blocks.gp.
\\ A first attempt on the same day computed nothing: the functions were not loaded, because the file read below
\\ changed parisize, which aborts a read. No block was computed before the predictions above were written.
default(parisize, "12G");
NOMAIN = 1;
read("watkins_raises_blocks.gp");
\\ conductors 229, 469 = 7*67, 1101 = 3*367, 2089, 3687 = 3*1229 (3 a transvection prime) and 5685 = 3*5*379
CVR = [[1,0,0,-2,-1], [1,-1,1,-12,18], [1,0,1,-7,-7], [1,1,1,-5,-6], [1,1,1,-12,0], [1,1,0,-7,4]];
{
my(ok = [0, 0, 0, 0], n = 0);
for (c = 1, #CVR,
  my(R = iferr(run(CVR[c]), err, print("  FAILED: ", err); 0), k, A1, A2, rb, r);
  if (R === 0, next);
  if (LAST[2] < 0, print("  not a real field: skipped"); next);
  n++; k = LAST[3]; A1 = LAST[7]; A2 = LAST[8]; rb = LAST[9];
  r = [A2[6] >= k + 1, A2[1] % 2^k == 0 && A2[1] >= 2^(k+1), rb % 2^k == 0 && rb >= 2^(k+1), A1[6] == LAST[5] + A2[6]];
  print("  real field, k = ", k, ": R1 lPsi_PT >= k+1: ", r[1], ";  R2 rank PT = ", A2[1], " = 2^k * ", A2[1]/2^k, ": ", r[2],
        ";  R3 base rank = ", rb, " = 2^k * ", rb/2^k, ": ", r[3], ";  R4: ", r[4]);
  ok += r);
print("real-field curves: ", n, " of ", #CVR, "; R1 holds at ", ok[1], "; R2 at ", ok[2], "; R3 at ", ok[3], "; R4 at ", ok[4]);
}
