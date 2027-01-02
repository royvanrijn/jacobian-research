# Weighted probabilistic constructions for separating codes and general position in the hypercube

[Review PDF](hypercube-general-position.pdf) · [LaTeX source](main.tex) · [Edition and checksums](metadata.json) · [Bent enumeration](bent.cpp) · [Cube arithmetic](intervals.py) · [Separating-code checks](../../research/combinatorics/replay/check_separating.py)

[Hexagon form draft](HEXAGON.txt) · [Source ZIP for review](source.zip)

**Ready for mathematical review.** Theorem 2 gives the common
composition argument. The same codeword can serve as source and
target because its block counts are fixed. The following results
concern lower limits over code lengths.

| Problem | Result | Where to check |
|---|---|---|
| Binary general position | More than 0.21368717814 bits per coordinate | Theorem 1, Section 4, Appendices B–D |
| Ternary four-frameproof codes | More than 0.05515468 trits per coordinate, versus less than 0.050078 for the optimal one-coordinate independent-entry calculation | Proposition 5 |
| Separation from a pair of outsiders | Ternary leading coefficient above 1.2493 in nats at scale $s^{-3}$ | Proposition 11 and Corollary 12 |
| Short blocks and growing coalitions | For fixed alphabet and outsider count, blocks of length $o(s)$ preserve the leading coefficient of the optimized one-coordinate deletion calculation | Theorems 14 and 16, Appendix A |

The ceilings in Proposition 10 concern only the specified partitions.
Theorems 14 and 16 concern the deletion calculation, even with exact
common-type counts. The unrestricted exponent, efficient deterministic
constructions and global priority remain unsettled here. No submission
or deposit has been made.

## Hexagon files

The ZIP contains a standalone `main.tex` with its bibliography. After
extracting it, run the two commands below from the extraction directory.

~~~sh
python3 anc/intervals.py < anc/bent.log
python3 anc/check_separating.py
~~~

The log is the standard output of the [C++20 enumerator](https://github.com/royvanrijn/jacobian-research/blob/a5cde85f008bda298ba8571c3f0d7a50aedc3d0e/unpublished/hypercube-general-position/bent.cpp)
for this edition. It contains 198 distance rows and 27 ordered triple
counts. The first command checks those inputs against the printed
tables, computes the remaining 98 entries and verifies both subdivision
certificates. The second checks the separating-code calculations.
The generator is linked in the public comments because Hexagon does
not accept C++ in `anc/`. To reproduce the log, use the compilation
command below and redirect the executable’s standard output to a
separate file for comparison with `anc/bent.log`.

On 2 January 2027 the full enumeration and both Python checks passed
locally. A clean extraction reproduced the 17-page PDF byte for byte
with the recorded build command. Both extracted checks reproduced the
outputs of the local runs byte for byte. This was an internal replay.

## Standalone build and replay

Use Bash, GCC 13.3 with unsigned 128-bit integer support, CPython 3.12.3
and TeX Live 2023/Debian (pdfTeX 1.40.25, latexmk 4.83) on 64-bit
Linux. The enumeration uses memory for full half-word lists and a
hash table. Allow 2 GiB of RAM. OpenMP is optional. The full replay
generates all inputs. There is no solver, seed, tolerance or time cutoff.

~~~sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=hypercube-general-position -interaction=nonstopmode -halt-on-error main.tex
g++ -std=c++20 -O3 -march=native -Wall -Wextra -D_GLIBCXX_ASSERTIONS -fopenmp bent.cpp -o /tmp/hypercube-bent
set -o pipefail && OMP_NUM_THREADS=6 /tmp/hypercube-bent | python3 intervals.py
~~~

The C++ program writes 198 distance rows for unordered class pairs
and 27 ordered triple counts in the units of Proposition 9. The Python
program checks both printed tables, computes the 98 additional entries
and verifies the 20-, 47- and 63-bit rates. Expect 97, 279 and 523
nonzero orbits. The upper bounds take 161 tests through depth 34 for
the three classes and 2613 tests through depth 76 for the five.

For a short check run `python3 intervals.py --tables` in this directory.
It uses the two tables printed on pages 6 and 16 as inputs and checks
the shell counts, both first derivatives, bounds and subdivisions.
It skips the generation of the bent tables and the 20- and 47-bit proofs.

The coding comparisons in Sections 3 and 5 are checkable from the
printed formulas alone. For an exact internal replay run the following
from the repository root with CPython 3.12 and the standard library.

~~~sh
python3 research/combinatorics/replay/check_separating.py
~~~

## Internal audit of the combined edition

The [separating-code proof](../../research/combinatorics/SEPARATING.md)
and the manuscript use natural logarithms for the deletion exponent.
Divide by the logarithm of the alphabet size before comparing rates.

- **Common composition.** A fixed vector of block counts cancels the
  weight ratio in every ordered tuple. Repeats between groups force
  failure. Appendix A uses diagonal tuples for integer padding and
  corrects the single outsider together with one source to keep the
  joint law positive on the failing tuples.
- **Frameproof codes.** Direct enumeration of the $3^4$ ordered coalitions
  per target and fourth-root enclosures give the interval
  $(0.05515468,0.05515469)$ for the trial. Changing to the uniform
  distribution fails the trial check. The polynomial and logarithm
  tests give the stated independent-entry ceiling.
- **Several outsiders.** The exact coefficient ratios exceed 1.30600
  for a single outsider and 2.30 for the ternary two-outsider trial,
  each relative to its specified comparison. For the latter, each
  different rare letter appears once in the avoidance exponent.
- **Uniform estimates.** The hit inequality passed 512 ordered triples
  of subsets of a three-point space of masses $(1,2,3)/6$. Three
  singleton sets disprove the stronger product with no draw loss.
  The proof of Lemma 13 uses resampling. The analytic passage to
  Theorem 16 uses the inverse moment with fixed exponent parameter
  $a=\ell$, then the second outsider to bound the conditional
  probability away from zero. The finite checks do not prove these
  limiting assertions.

### Hypercube counts

The full cube replay above passed for this edition. The earlier
[research replay](../../research/combinatorics/HYPERCUBE.md#replay)
used the same unchanged arithmetic inputs. The methods share the interval criterion,
the sampling classes and symmetry reductions. A clean TeX-only build
reproduced the designated PDF byte for byte. All 17 pages were
inspected. The log has no box warnings or unresolved references.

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
- **Shortening.** The [original profile program](../../research/combinatorics/replay/check_hypercube.py) traverses 14,336 full profiles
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
  coefficients in Proposition 19, totalling 92,319,716,532,523,576,320.
  Changing the coefficient of degree −2 by one in a disposable copy
  failed the comparison. At $160/159$ the sum is exactly
  $5186376144441519575093847/56180$. Independent of the original series
  for logarithms, 48 binary digits by outward-rounded squaring on a
  $2^{-128}$ grid put the rate strictly between 0.20901816672 and
  0.20901816673.

- **Six variables.** The [original enumerator](../../research/combinatorics/replay/check_hypercube_bent.cpp)
  constructs 32-bit halves by joining pairs of 16-bit spectra. Here
  all five-variable polynomials of degree at most three are enumerated
  by their coefficients modulo the affine terms. This restriction is
  part of the choice of block. The independent enumeration gives
  14,054,656 halves and 36,518 transform supports. Matching complementary
  supports gives 5,425,430,528 words. The new implementation counts
  derivative kernels over all 64 directions. The three stabilizer
  orders times the full class sizes equal the group order. Near counts
  include zero and the discarded rank-zero class. Orbit marking
  uses a hash table with exact key comparisons. Completeness follows
  from walking every short difference, without any random selection.
- **Rotations and shortening.** With the middle complemented, the three
  exceptional-bit counts are permuted. They are even and sum to 64.
  For a tied minimum the new program uses three cyclic rotations and
  the original uses six permutations. Each weighted cyclic contribution
  uses the agreement count for its own new middle. The total factor
  128 comes from 64 positions and two bit values. The empty difference
  is evaluated separately from the whole distance distribution. The
  programs agree in all 27 ordered entries, with total 157,168,473,449,103,986,688.
- **Sphere counts.** Class 4 has radius 9 around linear words.
  Class 5 has radius 8 around their complements in length 63.
  Distinct centres have distance at least 31. The pair histogram uses
  full words before marking, and the Walsh sign calculation uses
  words fixed to zero at the origin. The [research checker](../../research/combinatorics/replay/check_hypercube_rate.py)
  counts one sphere by binomial coefficients and uses exponent triples
  for two or three spheres. Here a single polynomial rule covers every
  case. Encoding the exponents in radix 11 works because truncation
  keeps each at most 9 before each step. Each coefficient fits in 168
  bits since the sum is at most $6^{63}$. The three-centre calculation
  fixes the first linear index and runs through all ordered choices
  of the other two. All 125 entries matched individually. Their sum
  is 12017617171428112281628402180096. Both polynomial routines agreed
  with direct counts for all triples of three-bit centres up to translation
  and every choice of radii. Altering the distance-8 count 112 to 113,
  or increasing the first bent tensor entry by one, failed the input checks.
- **Lower bound and optimization.** At the three-class trial, the
  normalized first costs $ZW_h/(3V)$ are both strictly between 0.749
  and 0.750. A numerical search suggested the two radii and weights.
  Only the displayed rational choices enter the proof. In the five-class
  trial $Z=253268998062970978816$ and the new classes together receive
  less than 0.15 percent of the probability. The certificates fix the
  auxiliary vector alone. The code here expands in endpoint masses
  and collects each child coefficient from its parent terms. The
  research code quarters triangles for the three-class result and
  distributes parent coefficients to children by the binomial theorem
  for the degree-ten calculation. Both checks of the five-class ceiling
  use the same weighted edge rule. The logarithm bounds use outward
  binary squaring here and a rational series in the research proof.

## Exact comparisons

The literature search on 1 January 2027 covered hypercube general
position, binary (2,1)-separating systems, two-frameproof codes,
intersecting codes and the nonsquare-alphabet concatenation. The
comparisons below do not imply that every earlier construction or
unpublished claim has been located.

| Source inspected | Scope and comparison |
|---|---|
| [Shangguan, Wang, Ge and Miao, v1](https://arxiv.org/abs/1411.5782v1), Theorem V.1 and Remark V.1 | The biased construction assumes $q\le s+1$. The trial in Proposition 5 beats the whole one-coordinate independent-entry objective for $q=3,s=4$. |
| [Vorob’ev (2017)](https://doi.org/10.1134/S0032946017010021), Theorem 3 and (20)–(22) | The rare-symbol bound uses at most $\ell$ different symbols. Section 5 keeps the actual number. The gain for one outsider comes from the different role weights. |
| [D’yachkov et al. (2014)](https://doi.org/10.1134/S0032946014010037), (4)–(8) and Theorem 4, with the [2016 erratum](https://doi.org/10.1134/S0032946016020083) | The one-outsider binary cover-free coefficient is known. The erratum identifies a mistake at (69) and leaves Theorems 2, 4 and 5 unproved. Appendix A and Theorem 16 delimit that counting method. |
| [D’yachkov et al., v5](https://arxiv.org/abs/1410.8385v5), Theorem 3 | List parameter one gives the binary frameproof coefficient. Larger list sizes impose a different condition from separating whole groups. |
| [Randriambololona, v7](https://arxiv.org/pdf/1010.5764v7), Theorem 1, pp. 3–4 and (10), 10 January 2012, and [Chandran, Klavžar and Tuite, v5](https://arxiv.org/pdf/2501.19385v5#page=19), p. 19, 16 August 2026 | The benchmark for the limsup is $(3/50)\log_2 11$ using 121 words of length 15 and outer rate 9/20. All three blocks give larger lower limits. |
| [Bassa, Beelen, Garcia and Stichtenoth, v2](https://arxiv.org/pdf/1202.5922v2), Theorems 1.1–1.2, Corollary 3.2 and (26), 19 May 2013, with Randriambololona, Theorem 2, Lemma 9 and Corollary 11 | The coprime split 3+4 gives $A(128)\ge105/11>4$. The perfect-field argument includes characteristic two. The full 128-word alphabet therefore gives $(7/15)(47/105)=47/225$ for the limsup. This is a deduction from prior results, not a quotation of that numerical rate. The 20-bit bound is below it. The unweighted length-47 sum already beats it by $M^{675}>2^{94\cdot47}U^{225}$. |
| [Klavžar, Patkós, Rus and Yero, v4](https://arxiv.org/pdf/1907.04535v4#page=17), Theorem 5.1 and star example, 9 May 2021 | The power argument and restricting the support of sampling have precedent. The interval is still measured in the ambient cube. Here one counts a particular support and biases the middle via a fixed-sum class. |
| [Yuan and Zhu, v2](https://arxiv.org/pdf/2611.11262v2), Lemmas 2.1 and 3.1, 12 November 2026 | Related failure probabilities with replacement and parity restrictions in perfect hashing. Three distinct symbols at one coordinate are impossible in binary. The present event requires a designated middle to differ from both endpoints. |
| [Polujan and Pott, v3](https://arxiv.org/pdf/2003.12308v3#page=8), Table IV.1, 3 May 2021 | The scalar count and the four equivalence classes are prior results. The total agrees with the separate construction here. The classification supplies no interval tensor or asymptotic rate. |

The auxiliary [shortened-code check](../../research/combinatorics/replay/check_hypercube_small.py)
also passed, giving pair counts 4,480, 960 and 2,688 at distances
6, 8 and 10. Only the comparison in Section 4.6 uses the intersecting-code
and tower results. Neither is needed for Theorem 1 or Proposition 7.

## Review requested

A PDF-only reading of the 17-page edition identified in
[the verification record](metadata.json) remains outstanding.
A fresh reader should identify the contribution, the cancellation
mechanism, the hardest proof, the limits of each comparison and any
barriers to checking the proofs. Then check the supplement separately.
In particular, recompute the 125 entries and the two subdivision
certificates, and check the uniformity of the bounds in Section 6.

The recorded checks were internal, with access to the source and
research notes. No external replay, formal verification or human review
is claimed. Refresh comparisons and check the chosen venue's
requirements before submission.
