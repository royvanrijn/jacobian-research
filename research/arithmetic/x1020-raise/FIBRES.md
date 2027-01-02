# Two rank-28 lower bounds with integral witnesses on X1020

On the compact [X1020 pencil](../x1020/README.md) at $r=-13029/1165$ and
$r=-2777/8489$, the global minimal models each have **28 independent
integral points**. The first has at least 1,422 distinct affine integral
points, the second at least 1,426. These counts include both signs.
We make no claim of saturation, exact rank or completeness of the
integral point lists.

## Certificates

The [point data](fibres.json) contain the rational points in the homogeneous
coordinates of the [specialization search](../x1020-search/README.md#certificates).
The two leading rows also give minimal coefficients, integral abscissas
and 28 integer words in the original witnesses. The determinant of the
word matrix is $+1$ for the first curve and $-1$ for the second. Thus the
integral points generate the same subgroup as the original 28 points.

[The checker](fibres.py) checks smoothness and the curve equation and
replays the binary reduction certificate for every row. At each good
odd prime with even group order $N$, multiplication by $N/2$ after
reduction has image of size at most two. The resulting binary rows have
full column rank. An odd group order at another good odd prime excludes
rational 2-torsion. Hence every integral relation has even coefficients
and can be divided by two indefinitely, proving independence.
The two sets of 28 are checked again after the integral basis change.

To find small points, we enumerated short combinations using the PARI
height pairing rounded after scaling by $10^5$, with quadratic form
bound $70\cdot10^5$. Only exact tests enter the certificate. For a minimal
model $y^2+a_1xy+a_3y=x^3+a_2x^2+a_4x+a_6$ the checker verifies that
each stored integer $x$ is distinct and that
$$
 (a_1x+a_3)^2+4(x^3+a_2x^2+a_4x+a_6)
$$
is a positive square with root congruent to $a_1x+a_3$ modulo 2. Thus
each $x$ gives two distinct integral points. The group-law checks on the
28 words use the minimal model obtained by PARI.

## Search sample and ICARM comparison

For discovery we searched the [40,076 covers](README.md) for finite
parameters of height at most 32,768 and merged repeated parameters.
We scored the original fibres with the projective sieve, tested
sections from the covers, and applied the pointed quartic searches
to promising fibres. The frozen sample consists of 127 sets of at
least 25 points available during the run, including 83 of size 25,
31 of size 26, 11 of size 27 and two of size 28. All 127 minimal
invariant pairs are distinct. These are individual certificates,
independent of search order or completeness.

The [ICARM database](https://elliptic-rank.icarm.cloud/database.json)
retrieved 2 January 2027 at 17:44 UTC had 9,456 entries. None of the 127
minimal invariant pairs occurred there. Following the [size conventions](../x1020-search/README.md#icarm-size-comparison)
we compare each curve to entries of at least its certified rank.
Smaller values win. All four minima at threshold 28 belonged to entry
9207. There were 354 eligible entries.

| Curve | $\log N$ | $\log\lvert\Delta\rvert$ | Faltings height | Naive height |
|---|---:|---:|---:|---:|
| ICARM 9207 | 227.60 | 277.86 | 21.91 | 287.70 |
| $-13029/1165$ | 319.66 | 365.61 | 29.26 | 376.45 |
| $-2777/8489$ | unknown | 389.78 | 31.23 | 399.47 |

No measured field matched or beat a minimum. The [comparison table](sizes.csv)
gives hypothetical places, one plus the number of strictly smaller
ICARM values. Conductors and root numbers are certified for 53 curves,
including sign $+1$ for $-13029/1165$. For those rows the checker
verifies the full prime factorization of the minimal discriminant and
computes the local conductor exponents and signs, including the real
sign $-1$ in the global product. Blank cells indicate unresolved
factorizations. The height comparisons use numerical values.

Run `sage -python fibres.py` to check the certificates, recompute the
fields and compare with the stored minima. Supplying the original
database file as the sole argument additionally checks the SHA-256,
cohorts, minima, absence of matches and places. The checks are internal.
The comparison uses the Elliptic Curve Rank Leaderboard maintained by
the Institute for Computer-Aided Reasoning in Mathematics (ICARM)
with support from NSF grant DMS 2425401.
