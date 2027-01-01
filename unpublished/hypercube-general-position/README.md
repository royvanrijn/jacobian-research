# An improved exponential lower bound for general position sets in the hypercube

[Review PDF](hypercube-general-position.pdf) · [LaTeX source](main.tex) · [Edition and checksums](metadata.json) · [Exact count](intervals.py)

**Ready for mathematical review.** Theorem 1 concerns the lower limit of
the binary rate. Proposition 3 (pp. 1–2) gives the separate elementary
improvement using twenty bits. The proof gives existence for all
sufficiently large lengths. It supplies neither an efficient deterministic
algorithm nor a proof that the rate converges. No submission or deposit.

## Standalone build and replay

Use TeX Live 2023/Debian (pdfTeX 1.40.25, latexmk 4.83) and CPython
3.12.3 from this directory or the extracted review bundle.

~~~sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=hypercube-general-position -interaction=nonstopmode -halt-on-error main.tex
python3 intervals.py
~~~

There are no stored data, solver dependencies, random draws, tolerances
or time cutoffs. The probability argument is analytic. The program
uses arbitrary precision integers and fractions. It prints the orbit
representatives, coefficients and brackets for the rates, and exits
with an error on a failed comparison.

## Adversarial audit of 1 January 2027

The authoring assistant examined the [research proof](../../research/combinatorics/HYPERCUBE.md)
and [original program](../../research/combinatorics/replay/check_hypercube.py)
at repository revision `7e928f671`. Both that replay and a separate
implementation in this directory passed. The two share the interval
criterion, the choice of blocks and the profile inversion. No conclusions
about other finite sets or the optimality of the weights are needed.

- **Deletion.** The ordered event permits repetitions. A uniform union
  bound over three choices of middle handles overlapping events. Two
  equal sampled words are excluded only once at least three indices
  survive, which exponential growth ensures. The fixed-sum class costs
  at most a polynomial factor and makes each product of weights one.
  Zero padding handles every residue of the length. The 47-bit block
  itself need not be a general position set.
- **Elementary block.** Multiplication of the six-term polynomial,
  independently of the intersection formula, reproduced all six grouped
  counts, size 203,490 and total 26,646,341,337,630. The strict comparison
  uses $316U<M^3$ and $316^5>11^{12}$. The rate lies between
  0.20761981069 and 0.20761981070.
- **Shortening.** The original program traverses 14,336 full profiles
  and 62 second-profile orbits. Its normalization uses 48 possible marks
  and two equal bit values, with the exponent reversed for a marked one.
  Translating block indices permutes centres up to complementation,
  which interchanges the two permitted distances. The new program
  instead fixes the zero bit throughout and uses a two-coordinate local
  polynomial at that block. Direct matrix multiplication followed by
  actual distance checks leaves 11,648 profiles. The three first-profile
  classes have sizes 2,688, 4,480 and 4,480. For every second profile
  bit-set intersections keep precisely the third profiles with nonzero
  products. No division by 96 or second-profile reduction is used.
  The program also checks the three printed representatives, correcting
  two transcription errors found during preparation.
- **Numerics.** Both routes give size 423,263,232 and exactly the five
  coefficients in Proposition 5, totalling 92,319,716,532,523,576,320.
  Changing the coefficient of degree −2 by one in a disposable copy
  failed the comparison. At $160/159$ the sum is exactly
  $5186376144441519575093847/56180$. Independent of the original series
  for logarithms, 48 binary digits by outward-rounded squaring on a
  $2^{-128}$ grid put the rate strictly between 0.20901816672 and
  0.20901816673. A clean TeX-only build reproduced the PDF byte for
  byte. All five pages were rendered for inspection. The final log
  has no box warnings, missing citations or unresolved references.

## Exact comparisons

The literature search on 1 January 2027 covered hypercube general
position, binary (2,1)-separating systems, two-frameproof codes,
intersecting codes and the nonsquare-alphabet concatenation. The
comparisons below do not imply that every earlier construction or
unpublished claim has been located.

| Source inspected | Scope and comparison |
|---|---|
| [Randriambololona, v7](https://arxiv.org/pdf/1010.5764v7), Theorem 1, pp. 3–4 and (10), 10 January 2012, and [Chandran, Klavžar and Tuite, v5](https://arxiv.org/pdf/2501.19385v5#page=19), p. 19, 16 August 2026 | The benchmark for the limsup is $(3/50)\log_2 11$ using 121 words of length 15 and outer rate 9/20. Both block arguments give larger lower limits. |
| [Bassa, Beelen, Garcia and Stichtenoth, v2](https://arxiv.org/pdf/1202.5922v2), Theorems 1.1–1.2, Corollary 3.2 and (26), 19 May 2013, with Randriambololona, Theorem 2, Lemma 9 and Corollary 11 | The coprime split 3+4 gives $A(128)\ge105/11>4$. The perfect-field argument includes characteristic two. The full 128-word alphabet therefore gives $(7/15)(47/105)=47/225$ for the limsup. This is a deduction from prior results, not a quotation of that numerical rate. The 20-bit bound is below it. The unweighted length-47 sum already beats it by $M^{675}>2^{94\cdot47}U^{225}$. |
| [Klavžar, Patkós, Rus and Yero, v4](https://arxiv.org/pdf/1907.04535v4#page=17), Theorem 5.1 and star example, 9 May 2021 | The power argument and restricting the support of sampling have precedent. The interval is still measured in the ambient cube. Here one counts a particular support and biases the middle via a fixed-sum class. |
| [Yuan and Zhu, v2](https://arxiv.org/pdf/2611.11262v2), Lemmas 2.1 and 3.1, 12 November 2026 | Related failure probabilities with replacement and parity restrictions in perfect hashing. Three distinct symbols at one coordinate are impossible in binary. The present event requires a designated middle to differ from both endpoints. |

The auxiliary [shortened-code check](../../research/combinatorics/replay/check_hypercube_small.py)
also passed, giving pair counts 4,480, 960 and 2,688 at distances
6, 8 and 10. Only the comparison in Section 4 uses the intersecting-code
and tower results. Neither is needed for Theorem 1 or Proposition 3.

## Review requested

Give a reader only the PDF first. Ask what is new, why it works, where
the hardest step is proved, what is limited, and what prevents
verification. Then supply the program and request an independent
count of the five coefficients, especially the effect of shortening
on the middle and the two endpoints. Check the threshold comparisons
and the passage from a subsequence to the lower limit.

PDF-only blind reading is outstanding. No external replay, formal
verification or human review is claimed. Refresh comparisons and
check the chosen venue's requirements before submission.
