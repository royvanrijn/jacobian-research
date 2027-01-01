# Rational fibres of the compact X1020 pencil

The [alternate rank-17 fibration](../x1020/README.md) has two smooth
fibres over $\mathbb Q$ with **at least 27 independent points** each.
The last column is a root number computed separately. It guided follow-up
searches and plays no role in the independence proof. For both leading
curves the [conditional analytic bound](#conditional-analytic-bounds) is
27 under GRH. We have no unconditional algebraic upper bound of 27.

| Compact $r$ | Independent sections retained | Further independent points | Rank at least | Root number |
|---:|---:|---:|---:|---:|
| $3183/6877$ | 17 | 10 | 27 | $-1$ |
| $-7401/4184$ | 17 | 10 | 27 | $-1$ |
| $-5713/2297$ | 17 | 9 | 26 | $+1$ |
| $13817/12392$ | 17 | 9 | 26 | $+1$ |
| $28166/7495$ | 17 | 9 | 26 | $+1$ |
| $2218/4843$ | 17 | 9 | 26 | $+1$ |

The search found no certificate for 29, 30 or 32. The point counts
provide algebraic lower bounds. Neither saturation nor the absence of further rational points
is asserted. The six fibres have different $j$-invariants.

## ICARM size comparison

**No overall size record for the six leading fibres.** We compared each
curve to every entry with at least its certified rank lower bound, including
higher ranks. The [ICARM database](https://elliptic-rank.icarm.cloud/database.json)
retrieved on 1 January 2027 at 22:55 UTC contained 9,449 entries. Of these,
440 qualified at 27 and 527 at 26. Smaller values win. Each ICARM row
combines the best values column by column.

| Parameter or minima | Rank threshold | $\log N$ | $\log\lvert\Delta\rvert$ | Faltings | Naive |
|---|---:|---:|---:|---:|---:|
| ICARM minima | 27 | 222.61 | 271.66 | 21.46 | 283.24 |
| $-7401/4184$ | 27 | 310.41 | 370.99 | 29.63 | 379.49 |
| $3183/6877$ | 27 | 320.56 | 377.45 | 30.24 | 388.26 |
| ICARM minima | 26 | 209.57 | 249.90 | 19.54 | 258.38 |
| $-5713/2297$ | 26 | 241.30 | 325.76 | 25.91 | 335.77 |
| $13817/12392$ | 26 | 286.29 | 377.27 | 30.31 | 390.05 |
| $28166/7495$ | 26 | 334.25 | 411.60 | 33.13 | 423.32 |
| $2218/4843$ | 26 | 314.96 | 376.72 | 30.21 | 388.08 |

The conductor and other three records belong respectively to entries
[8519](https://elliptic-rank.icarm.cloud/curve/8519) and
[8180](https://elliptic-rank.icarm.cloud/curve/8180) at 27, and to
[9011](https://elliptic-rank.icarm.cloud/curve/9011) and
[6652](https://elliptic-rank.icarm.cloud/curve/6652) at 26.
The [full comparison](icarm.csv) gives each fibre's values and the
applicable minima. None of the 365 minimal $(c_4,c_6)$ pairs occurred in
the download. This is a database comparison only.

At the bounds in the original roster, none of the 365 fibres matched or beat a discriminant or height
record. We checked 125 conductors without a record. The other 240 remain
undetermined here and have blank cells. We used the saved bad primes,
trial division through $10^5$ and bounded PARI factorization attempts.
The smallest checked gap in $\log N$ was 20.60 at $-198/5$ (rank at
least 24). For the other three fields the smallest gaps all occurred at
$543/97$ (rank at least 25).

[icarm.py](icarm.py) follows the board's
[height definitions](https://github.com/icarm/elliptic-rank/blob/3a00184c9531346e15c31a33354174ab60c9eb1d/src/verify.ts)
and [placement rule](https://github.com/icarm/elliptic-rank/blob/3a00184c9531346e15c31a33354174ab60c9eb1d/src/gate.ts).
It uses global minimal models and natural logarithms. The height columns
are $-\tfrac12\log|\operatorname{Im}(\overline{\omega_1}\omega_2)|$
and $\log\max(|c_4|^3,c_6^2)$. PARI computes the periods at 80 decimal
digits. The height comparisons use numerical values. Conductors are
products of local factors after checking prime support against the
minimal discriminant.

Run `sage -python icarm.py` from this directory to reproduce the CSV
against the [saved minima and prime supports](icarm.json).
Add `--database /path/to/database.json` to rebuild the minima and
placements from a full download. A later database may differ. The
saved digest identifies the original input. We cross-checked the four
fields on entries 8519, 9086, 8953 and 8180.

This comparison uses the Elliptic Curve Rank Leaderboard maintained by
the Institute for Computer-Aided Reasoning in Mathematics (ICARM) with
support from NSF grant DMS 2425401.

## Certificates

Write $r=a/b$ in lowest terms with $b>0$. Use the homogeneous specialization
of the [compact model](../x1020/model.json)

$$
 E_{a,b}:\quad y^2=x^3+b^8A(a/b)x+b^{12}B(a/b).
$$

Multiply each section's coordinates by $b^4,b^6$, respectively. Divide by
those powers to use a stored point with `load_surface(a/b)`.
The frozen [four original certificates](witnesses.json) keep the first
nine extra points on each rank-26 leader. The [full roster](results.json)
stores additional points in order. The first two records include a shorter
integral representative of point 27. In each, `translate` gives the
coefficients of the first 26 points to add to that point. This preserves
independence. We used an approximate height matrix and closest-vector search
to choose the translation. No minimality is claimed.

[verify.py](verify.py) checks the rational identities and smoothness, then
proves independence by reduction. For each tested odd prime $p$ of good reduction
it counts $N_p$ directly. An odd count at one prime excludes rational
2-torsion by injectivity of good reduction on prime-to-$p$ torsion. For even
$N_p$, reduction followed by multiplication by $N_p/2$ has image of order
at most two. Indeed the 2-primary part is either cyclic or has exponent
dividing $N_p/2$. Encode the identity as zero and the possible nonidentity
image as one. A point with a pole in $x$ reduces to the identity.

The rows span the full binary coordinate space for every retained point
set. A nontrivial integer relation would have all coefficients even.
Dividing by two still gives a relation because there is no rational
2-torsion. Iteration is impossible. The checker repeats the test with
each integral replacement. It needs only Python 3 and the stored data.

For $-61/50,37/3,-13/2$ the search kept 16 section images before adding
points. The zero-based `omit` indices record the exclusions. A failed
mod-two test does not prove a dependence over $\mathbb Q$. Across the
365 parameters the certified set sizes in the original roster are as follows.
The [score-selected follow-up](#score-selected-follow-up) adds points to
seven sets without overwriting the inputs to either the search or the ICARM comparison.

| Size | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Fibres | 208 | 41 | 24 | 21 | 15 | 14 | 14 | 12 | 10 | 4 | 2 |

## Bounded search

The screening follows the $S_1$ score reviewed by
[Elkies and Klagsbrun, pp. 2–5](https://www.math.auckland.ac.nz/~sgal018/ANTS/papers/Elkies-Klagsbrun.pdf).
Their discussion of adding new searches after a point is found also
motivates the adaptive pass. Here the pointed quartics are birational
charts. We do not enumerate a Selmer group.

[score.py](score.py) screens $0<|a|\le H$, $1\le b\le H$ with $\gcd(a,b)=1$.
For primes $5\le p\le4093$, it sums $(2-a_p)\log(p)/(p+1-a_p)$ at smooth
reductions of the displayed equation. Singular reductions contribute zero.
A zero denominator modulo $p$ uses the homogeneous value at infinity.
The negative pass reverses the nonzero finite residues. Scores are in units
of $10^{-12}$, rounded per prime at first and per extension band thereafter.

| $H$ | Fractions | Retained at 4093 | Selected at 65536 |
|---:|---:|---:|---:|
| 32 | 1,294 | 32 | 32 |
| 256 | 79,790 | 128 | 32 |
| 1024 | 1,275,854 | 256 | 32 |
| 8192 | 81,606,438 | 2,048 | 64 |
| 32768 | 1,305,549,534 | 8,192 | 256 |

These regions overlap. There were 10,065 distinct survivors and 365
distinct point-search parameters. A final score through 1,048,576 was
computed only for those 365. The three cumulative scores are stored in
order. They are selection heuristics, with no implication for rank.

[search.py](search.py) starts with [73 norm-12 section combinations](centres.json),
chosen by enumerating short vectors in the generic Gram form, retaining a
shortest candidate per parity mask and selecting those of norm 12. Replay
uses this fixed list and checks the norms. No optimality or completeness
of that enumeration is needed. For a known centre $Q=(u,v)$ the slope
$t=(y+v)/(x-u)$ gives the quartic

$$
 z^2=t^4-6ut^2-8vt-3u^2-4b^8A(a/b).
$$

The historical routines clear denominators and reduce the binary quartic
by an integral change of variables. PARI searches its rational arguments
to the stated height. We check the square exactly and include the point at
infinity when applicable. The two lifts sum to the known centre, so a
single sign suffices for the binary independence filter. During discovery,
quadratic characters at primes where the cubic has one root select points
to keep. The proof recomputes independence from scratch using the group law.

For each pass `stages` gives the starting set and the subsequent filter
counts. The four numeric passes start from the sections. The table counts
only increases over the best size already reached on that fibre, in the
order shown. Thus overlapping searches never double-count a gain. The
first four rows consolidate the independent restarts by increasing bound.
Intermediate counts describe this run. The separate certificates concern
the final independent sets.

| Pass | Height | Fibres | Charts | Fibres improved | Total increase |
|---|---:|---:|---:|---:|---:|
| 4096 | 4,096 | 139 | 10,147 | 115 | 446 |
| 8192 | 8,192 | 256 | 18,688 | 46 | 67 |
| 32768 | 32,768 | 18 | 1,314 | 3 | 3 |
| 65536 | 65,536 | 16 | 1,168 | 5 | 11 |
| adapt | 32,768 | 25 | 3,200 | 6 | 15 |
| repeat | 65,536 | 11 | 2,176 | 5 | 12 |
| diverse | 98,304 | 10 | 1,280 | 3 | 21 |
| low | 65,536 | 6 | 768 | 1 | 1 |
| seed, short, full | 131,072 | 2 | 768 | 0 | 0 |

The adaptive passes combine the original masks with one or two new
directions. The subsequent passes sample 4,096 parity masks per round,
order representatives using the numerical height pairing rounded at
$10^{-6}$ and test 128 charts. The diverse pass combines 96 larger and
32 smaller norms. It took $3183/6877$ from 18 to 27 and $-7401/4184$ from
18 to 26. The low pass selected the 128 smallest sampled norms and added
point 27 on $-7401/4184$. Finally we tried larger norms in the initial
18-point set and both ends of the distribution in the full 27-point
set. All final admissions were measured against the full set.

[roots.py](roots.py) checks the [minimal discriminant factors and local signs](signs.json)
with PARI and includes the real sign $-1$. Root numbers guide the point search and give analytic parity. PARI `ellrank` with the known points returned no upper bound
for any of the six leaders within 120 seconds per curve on the retry
with a 6 GB stack limit. The cubic field class-group work remained incomplete.
The initial smaller runs also returned no usable bound on eight rank-25
fibres and $-198/5$. No prioritization by a completed descent was possible.

## Point-search replay

From this directory run `python3 verify.py` and `sage -python roots.py`.
Add `--descent` to the latter for a bounded retry. The full search used
Ubuntu 24.04, GCC 13, SageMath 10.9, PARI 2.17.3 in Sage and fpylll 0.6.4.
Only discovery needs historical helpers. [prepare.py](prepare.py) retrieves
them from commit `8cea0cf2ad1a546fffe25ef8017f5199b8b2be2a` and checks
their hashes. From the repository root use an empty scratch directory.

```sh
src="$PWD/research/arithmetic/x1020-search"
mkdir -p .scratch
work=$(mktemp -d .scratch/x1020-replay.XXXXXX)
cd "$work"
python3 "$src/prepare.py"
export PYTHONPATH="$PWD" OPENBLAS_NUM_THREADS=1
sage -python "$src/search.py" --hits
sage -python "$src/score.py"
sage -python "$src/search.py" 3183/6877 -7401/4184
```

The `--hits` command reconstructs all ten additions on each leading fibre
from their chart arguments without rerunning the sieve.

Omit the fractions to replay the entire point roster. Point replay uses
the recorded roster and can run without the score step. Numerical chart
ordering can vary with the environment. These are internal checks.

## Additional odd-sign fibres

We then took all 35 other fibres with a lower bound of 23 to 25 and
the 39 remaining fibres scoring above 215 at the last prime cutoff.
Of the 74, local calculations with an 18-second budget per curve gave
16 negative signs and 19 positive signs. The other 39 entered the next
selection with unknown sign.
[The promotion roster](promotion.json) stores each starting size and every
completed factorization and local sign. For each of the 16 negative signs
we ran the diverse pass again on its own best set. This gave 11 new
directions across six curves in 2,048 charts. Another 768 low-norm charts
on those six gave no additional direction. These follow-ups are separate
from the table of passes above and included in the certified final sizes.

| $r$ | Before | After diverse | After low |
|---:|---:|---:|---:|
| $-5531/7019$ | 21 | 25 | 25 |
| $-62/219$ | 23 | 25 | 25 |
| $-22948/14035$ | 17 | 19 | 19 |
| $19202/10309$ | 18 | 19 | 19 |
| $6248/22485$ | 18 | 19 | 19 |
| $-11293/32117$ | 17 | 18 | 18 |

A further 128 charts per fibre on these six and the two promoted
rank-25 seeds used fresh masks, favouring the larger norms, with height
98,304. Only $19202/10309$ improved, from 19 to 21. Another 128 charts
on its enlarged set gave no increase. These are passes `odd0` and `odd1`.
In all, the 16 promoted fibres gained 13 independent directions across
3,968 charts. The first six leaders were excluded from this follow-up.

## Score-selected follow-up

Of the 39 unknown signs we selected the 16 highest final scores, breaking
ties by the ordered numerator and denominator. In parallel we retried
factorization for up to 90 seconds per selected curve. We found signs
$-1$ at $221/224$ and $+1$ at $-25/11$ and $183/172$. Thirteen timed out
and 23 were outside this batch. The two earlier odd-sign improvements
at $-5531/7019$ and $-62/219$ received the same point search. Both
retained 25 independent points with no gain.

Each round drew a fresh sample of 4,096 masks and tested the 128 representatives
with largest estimated norms at height 98,304. After a gain we rebuilt the
height matrix and continued for at most four rounds. All 18 searches
ended with a zero-gain round. In 31 rounds (3,968 charts) the following
seven sets gained **33 independent points** in total. The six leaders
were outside the batch. No fibre in it reached 26.

| $r$ | Initial count | Gains by round | Final count |
|---:|---:|---:|---:|
| $4968/6125$ | 17 | 3, 3, 2, 0 | 25 |
| $1320/199$ | 21 | 4, 0 | 25 |
| $-31573/3712$ | 17 | 1, 1, 0 | 19 |
| $-5282/4777$ | 19 | 5, 1, 0 | 25 |
| $-1679/1185$ | 19 | 2, 1, 3, 0 | 25 |
| $25183/8155$ | 17 | 1, 0 | 18 |
| $-1151/2259$ | 18 | 6, 0 | 24 |

Run `sage -python followup.py` here to check the [supplement](followup.json)
against the original roster. This verifies selection, local signs where
known, point coordinates and the full independence certificates.
In the scratch environment above, `sage -python "$src/followup.py" --hits`
also reconstructs every gain from its chart. For discovery, run the
same script with `--search` and `--local` in separate processes there.
These write `point_runs.json` and `local.json` in roster order. The
supplement joins them by parameter and includes the final sieve score.
Factorization times and chart order can vary. The stopping rule provides
no upper bound. The [base changes](../x1020-raise/README.md) give larger
generic starting sets.

## Conditional analytic bounds

We used Sabrina Hackfort's [radix-rank](https://github.com/sectio-aurea-q/radix-rank)
at revision `7f96064adeb96a13e2c91ec5860abab30a761be4`.
The [paper, §2](https://github.com/sectio-aurea-q/radix-rank/blob/7f96064adeb96a13e2c91ec5860abab30a761be4/paper/radix_rank.tex)
gives the needed inequality. Assume GRH for the individual Hasse–Weil
$L$-function. With central point normalized to $1/2$, the zero ordinates
$\gamma$ are real. Use the real even polynomial window
$f(x)=\sum_{k=0}^9 c_k P_{2k}(x/L)$ on $[-L,L]$, extended by zero.
Its Fourier transform is real on the real axis. The explicit formula
for $g=f*f$ gives

$$
 r_{\rm an}\,\widehat f(0)^2 \le
 \sum_\gamma \widehat f(\gamma)^2 = W_E(f).
$$

The first coefficient is nonzero, so $\widehat f(0)=2Lc_0\ne0$.
This uses one test function per curve and requires no optimality claim.
Since the functional equation has sign $-1$, the analytic rank is odd.
An interval strictly below 29 therefore gives $r_{\rm an}\le27$.
The algebraic lower bound alone gives no analytic lower bound here.
Equality of the two ranks would follow from the rank part of BSD. A
separate algebraic argument could also give an algebraic upper bound.

| $r$ | $L$ | Primes in support | Enclosure of $W_E(f)/\widehat f(0)^2$ | GRH upper bound |
|---:|---:|---:|---:|---:|
| $-7401/4184$ | 10.70 | 96,701,308 | $28.93894557\pm 8.07\cdot10^{-9}$ | 27 |
| $3183/6877$ | 11.05 | 188,240,551 | $28.9586365\pm 5.94\cdot10^{-8}$ | 27 |

[The inputs and enclosures](analytic.json) retain the conductor, the final
polynomial, the trace-block digest and intermediate intervals. We checked
the minimal discriminant factorizations, multiplied the local conductor
factors and used the package's `ap`, `radix_stream` and `cert_fast.py`.
The last step encloses the finite sum by outward-rounded intervals and
uses Arb for the remaining terms. The supported prime powers satisfy
$p^k<\exp(2L)$. [analytic.py](analytic.py) rechecks the full prime lists
with a segmented sieve and all Hasse ranges. It compares three traces
per ten-million block with PARI. For the other traces it relies on the
pinned point counter. The reported enclosures are computational evidence
under these implementation assumptions.

## Analytic replay

With the Sage environment above, stable Rust and `uv` available, start in
the same scratch directory as the search or a fresh one with `src` set.
Use a fresh `rr` directory when recomputing the traces. The verifier
uses the stored polynomials directly. Only the optimisation step is skipped.

```sh
git clone https://github.com/sectio-aurea-q/radix-rank radix
git -C radix checkout --detach 7f96064adeb96a13e2c91ec5860abab30a761be4
cargo build --manifest-path radix/Cargo.toml --release --locked --bin ap --bin radix_stream --bin cert_sum
uv venv --python 3.12 rr-env
uv pip install --python rr-env/bin/python python-flint==0.9.0
sage -python "$src/analytic.py" radix rr-env/bin/python
```
