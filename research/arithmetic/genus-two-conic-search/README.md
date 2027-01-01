# Genus two curves from conic crossings on four-node double planes

**Best observed lower bound per curve, 570 rational points.** Two different
curves attained it. This finite experiment did not beat 738. Neither the
search for sections nor the point lists are claimed complete.

[Andrew Sutherland's November 2026 search](https://math.mit.edu/~drew/g2ratpoints738.html)
tested lines on 2,381 models with one, two or three nodes. His broader
lattice census also discusses four nodes. Here we searched lines on 1,024
four-node models constructed from the same Elkies surface. They lie outside
that published line search. Priority for these models or curves is unknown.

| Model | Line in the reduced plane | Points through height 100,000 | Added by cubics | Verified total |
| --- | --- | ---: | ---: | ---: |
| m1676 | (77, 683, −344) | 482 | 88 | 570 |
| m0087 | (40, 157, −9) | 492 | 78 | 570 |

Each has 285 distinct projective x-values and two points over each.
The first has two points at infinity. All points on the second are affine.
A further direct search through height 5,000,000 returned 552 of the 570
points on each, with no additions. The equations are \(y^2=\sum_{i=0}^6 f_i x^i\)
with coefficients in **ascending** order.

```text
m1676   87237598771449 15210106867032 -2021205792458 -267976873352 13359072049 774012816 11451456
m0087   -72324864 619295040 2523564564 728900844 -422973636 -75279057 35273709
```

## Why keep two ways of choosing lines?

A conic with an identity \(S=g^2+qh\) supplies square values of the branch
sextic \(S\) at every rational point of \(q=0\). We used points lying on
at least three such conics as anchors. The line on m1676 contains

```text
(79,47,111)   (23,79,162)   (664,112,371).
```

[The nine splitting identities](crossings.txt) certify three smooth distinct
conics at each of these points. The line had only 15 eligible surface
points. It was 196th on the shortlist, saved by reserving places for lines
of height above 400. Its height 683 exceeds the published cutoff in these
coordinates. Line height depends on the plane coordinates.

The line on m0087 had 33 eligible surface points but just one qualifying
crossing in our data, (11,−2,14). Requiring three crossings would miss it.
On the first 256 models the conic search selected 51,200 sections and sent
20 to cubic interpolation, with a best count of 506. The additional search
selected 102,343 other sections and sent 24 to interpolation, reaching 570.
The samples differ in size and selection. These counts give no estimate of
the chance of breaking the record.

## Search and limits

1. Use the [upstream programs and Elkies data](https://github.com/AndrewVSutherland2/g2ratpoints738/tree/32f1f72184c6c84ee92a78f1b0ff618f037f2d68).
   Pair conic lifts of intersection number three. Their sum has square two.
   Keep the 30,562 distinct vectors with four mutually orthogonal roots
   up to sign in the upstream enumeration. Omit 20 where the line components
   and roots fail the index-one test. Group by the upstream configuration
   hash and choose one pair per group, giving 5,240 candidates from this
   base alone. Take the first 256 in the upstream ordering and the 768
   smallest SHA-256 digests of the remaining hash strings, as in
   [spread.py](spread.py). Hashes only guide sampling.
2. Build each sextic and apply the PARI frame reduction. We skipped Magma
   minimisation and made no minimality assumption. Check the four-node
   locus and distinguish the projective models as described below.
   [identity.gp](identity.gp) also checked each symbolic pullback. With
   \(F\) the triple of sections on the affine Elkies cover
   \(y^2=S_E(a,b,1)\) and \(M\) the frame change, it verifies
   \(S(MF)=r(y\det(F,F_a,F_b))^2\) for a nonzero rational square \(r\)
   and a nonzero determinant. This test alone does not certify birationality.
3. [sieve.c](sieve.c) filters smooth conics modulo 41 using nonsquare
   values before the upstream binary form test. Lift to 35 digits with
   [extra incidence equations](patch_lift.py) through nodes met modulo 41.
   Keep exact rational identities \(S=g^2+qh\) with degrees 3, 2 and 4
   for \(g,q,h\). The single prime, lifting constraints and reconstruction
   can lose conics. The run recovered 681,068 conics counted across models.
4. Use `k3pts` through plane height 1,400, omitting the supplied special
   lines. [incidence.cpp](incidence.cpp) found 4,426,749 qualifying crossings
   among 301,555,799 eligible plane points across models. Consider lines
   through at least three crossings and no node, with no further bound on
   line height. Test collinearity over the integers and score by **all**
   eligible points on the line. There were 65,432,605 candidates. Take the
   top 160 per model plus the best 40 remaining of height above 400.
5. On the first 256 models also run `k3inc` on the same height range,
   requiring at least 15 incidences and skipping lines through nodes or
   already selected. Take up to 80 by score in each line height interval
   1–50, 51–100, 101–200, 201–300 and 301–400. No conic condition applies.
6. Restrict the sextic, discard degenerate sections and reduce with
   PARI `hyperellred`. Use `g2rp` on the reduced curves. To advance at
   x-height 2,000, 10,000 and 100,000 require at least 220, 315 and 410
   points respectively. Run `cubic` to closure on the survivors. Cubics
   through four known points can yield two more rational intersections.
   All thresholds are heuristic.

| Method | Models | Selected | At 2,000 | At 10,000 | At 100,000 | Cubic closure |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Conic crossings | 1,024 | 204,800 | 204,791 | 19,023 | 667 | 67 |
| Additional lines | 256 | 102,343 | 102,338 | 6,530 | 234 | 24 |

The columns count sections entering each stage. Twelve of the 91 final
sections have line height above 400. We have not deduplicated the 91
sections up to curve isomorphism.

## Exact checks on the retained data

Run from this directory with Python 3 and NumPy, with assertions enabled.

```sh
python3 -B verify.py
python3 -B verify.py --csv ../../../.scratch/genus-two-leaders.csv
```

The optional CSV records weighted projective triples \((X,Y,Z)\), with
\(x=X/Z, y=Y/Z^3\) for \(Z\ne0\). Use a fresh output filename.
The verifier has no dependency on the search binaries.

* [models.jsonl](models.jsonl) gives the source pair, branch sextic, nodes,
  recovered conic count, incidence statistics and stage counts. Homogeneous
  coefficients of degree \(d\) run in order
  \(z_0^{d-t}z_1^{t-j}z_2^j\) for \(0\le j\le t\le d\), with \(t\)
  outermost. The same order applies to each of the three blocks
  \(q\), \(g\), \(h\) in the crossing certificates. The six incidence
  entries count eligible points, crossings of multiplicity at least three
  and at least four, candidate lines, candidates above 400, and the maximum
  score. The arrays `runs` and `extra` use the last five count columns in
  the table followed by the best final count, or zero if none.
* [sections.jsonl](sections.jsonl) retains all 91 final sections. Each has
  a line, reduced sextic, parametrization, scale, counts and primitive
  projective pairs \((X,Z)\). [verify.py](verify.py) checks that the two
  independent vectors \(U,V\) span the stated line and
  \(S(tU+V)=s^2 f(t)\) by seven exact evaluations. It checks smoothness by
  good reduction, then reconstructs and verifies both signs by integer
  square roots of the homogeneous sextic, counting a zero root once.
  The search statistics beyond these certificates require a search replay.
* [prepare.py](prepare.py) checks four distinct projective zeros of the
  gradient and rank 116 modulo 1,000,003 for all degree-nine monomial
  multiples of the three partials in the 120 dimensional space of degree
  14 forms. Thus the quotient in degree 14 has dimension at most four
  over the rationals. A further singularity or a nonreduced one would
  supply a subscheme of length five over the algebraic closure. It imposes
  five independent conditions already in degree four. Indeed choose an
  affine chart containing its support. The spaces generated by successive
  degrees in its coordinate algebra grow until they span it, since
  equality at one step gives stability under both coordinates. This rules
  out extra length. Reduced isolated critical points have nonsingular
  affine Hessian, hence are ordinary nodes.
* [node_invariants.py](node_invariants.py) uses the homogeneous Hessian
  bilinear form \(B_p\) at each node \(p\). For each noncollinear triple
  \(p,a,b\) of nodes record
  \(B_p(a,b)^2/(B_p(a,a)B_p(b,b)-B_p(a,b)^2)\).
  Coordinate changes and rescalings cancel. The sorted multisets grouped
  by node distinguish all 1,024 plane models.
* For m1676 at primes 53, 41, 107 and m0087 at 37, 41, 113 the squarefree
  factor degrees are respectively (6), (1,5), (1,1,1,1,2). Frobenius
  therefore gives a transitive group containing a 5-cycle and a
  transposition. A point stabilizer is transitive on the other five
  letters, so conjugation supplies every transposition. Both groups are
  \(S_6\). [Zarhin, Theorem 2.1](https://arxiv.org/pdf/math/9909052#page=2)
  applies to these irreducible sextics in characteristic zero and gives
  geometric endomorphism ring \(\mathbb Z\), hence absolutely simple
  Jacobians. The good reductions at 41 have 59 and 57 points respectively,
  so the curves are distinct over the rationals.

## Reproducing the search

The run used Ubuntu 24.04 on x86-64, GCC/G++ 13.3.0 with native SIMD,
GMP, PARI/GP 2.15.4, Python 3.12.3 and NumPy 1.26.4. Use Bash, GNU
Make, Git and an upstream checkout at the linked revision. The script
checks each required file against [upstream.blobs](upstream.blobs).
Set `UPSTREAM` to that checkout. Give each run a fresh working directory.
Different reduction software can change coordinates and rankings.

```sh
bash replay.sh "$UPSTREAM" ../../../.scratch/g2-leaders 4 leaders
bash replay.sh "$UPSTREAM" ../../../.scratch/g2-sample 10 all
python3 -B verify.py --deeper ../../../.scratch/g2-leaders/src/g2rp
```

The first command rebuilds both leaders directly from their conic pairs
and compares their model and point records. The second regenerates the
candidate list, searches the full sample and compares both JSONL files.
The third repeats the larger direct height check. The candidate list
and both leading model searches were regenerated locally. The complete
sample was run once, with the retained certificates checked separately.
There has been no independent replay or formal verification.
