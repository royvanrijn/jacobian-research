# Residual signs and an integral deformation comparison

The [paper](../../unpublished/hecke-blocks/hecke-blocks.pdf) gives the full
proofs in §§2–3 and 5–7. The [source](../../unpublished/hecke-blocks/main.tex)
specifies the lattices, the row computation and every local equation.
The claims below have internal written proofs. Independent review of
the new deformation argument remains outstanding.

## From a residual representation to a sign group

**Corollary (Residual representations).**

Suppose a good system occurs in
weight two at odd squarefree level \(N\ge5\) with trivial character,
including a choice of residual \(T_2\). Suppose the odd traces are those
of an absolutely irreducible representation over a finite field of
characteristic two with determinant one, unramified at 2 and of
conductor \(N\). On the full block the conclusions of the
[residual sign criterion](HECKE_ATKIN_LEHNER_FREENESS.md) hold for
all level involutions if the cyclotomic kernel modulo \(4N\) acts
absolutely irreducibly. Otherwise the image permutes two lines.
If the resulting quadratic discriminant \(D_0\) is positive use all
involutions. For negative \(D_0\) use any subgroup avoiding
\(|D_0|\). Scalar Frobenius at 2 is allowed.

In the first case each cyclotomic coset spans the matrix algebra,
so the sign conditions can be imposed with nonzero trace. In the
second case the sign conditions can be made compatible with a
diagonal coset precisely for the stated subgroups. The kernel
contains a nonscalar diagonal element, giving a nonzero trace in
that coset. Chebotarev gives auxiliary primes and ramification at
the level primes forces newness. See Corollary 2.2.

## Even weights and exact divisors

**Theorem (Even weights and exact divisors).**

Let \(N\ge5\) be odd.
Take a good residual system on the weight \(2h\ge2\) cusp lattice
of \(\Gamma_0(N)\) in characteristic two. Let \(H\) be a subgroup
of exact divisors of \(N\) containing no square other than 1.
Require a good prime \(l>3\) congruent to 3 modulo 4 with
\(X_1(Nl)\) of genus at least two, \((-d/l)=-1\) for each
\(1\ne d\in H\), and nonzero residual \(T_l\). In weight two at
nonsquarefree level also require a good odd prime \(s\equiv1\bmod N\)
with nonzero residual \(T_s\). Then the good summand is free over
the residue group ring of \(H\), with equal sign multiplicities.
If every lift is new at every level prime and \(H\) uses only
primes occurring once, this gives freeness by multiplication on
the unique full reduced algebra.

At a cusp the truncated denominator valuation changes from \(v\)
to \(a-v\) at \(p^a\parallel d\). Some \(a\) is odd. For \(h>1\)
the cusp bundle of \(h\)-fold differentials with poles of order at
most \(h-1\) descends along the free cover. Riemann–Roch gives
freeness, and the trace composite is \(l^{1-h}T_l\). In weight two
use the residue-removal step before projection. At repeated primes
the newspace equation \(U_p=0\) does not identify a sign.
See Theorem 3.4, including the failure of the trace test alone in
characteristic three at level 67.

## The refined deformation problem

**Theorem (Integral comparison).**

Let the cubic field have odd
squarefree discriminant \(\pm N\) and split completely at 2.
Use its natural two-dimensional residual representation and the
integral ordinary weight-two full Hecke factor \(\mathcal T\).
Take strict equivalence classes of lifts unramified outside \(2N\)
and infinity with cyclotomic determinant \(\chi\) and inertia
trace 2 at every level prime. At 2 require the underlying finite
module to be finite flat over \(\mathbf Z_2\) in the sense of
generic fibres. Include a unit \(\alpha\) lifting 1, giving an
unramified character \(\psi\) with this arithmetic Frobenius value.
For every \(g,h\) at 2 impose

\[
 \operatorname{tr}\rho(g)=\chi(g)\psi(g)^{-1}+\psi(g),\qquad
 (\rho(g)-\chi(g)\psi(g)^{-1}I)(\rho(h)-\psi(h)I)=0 .
\]

The representing ring \(R\) surjects onto \(\mathcal T\), with
\(\alpha\) mapping to the unit root at 2. For every allowed \(H\)
of Theorem 1.1 and multiplicity \(M\) on \(J_1(N)\), the vector
space \(R/2R\) has dimension at least \(2M|H|\). For the
unrestricted fixed-determinant problem without the parameter the
bound is \(M|H|\), also for framed lifts. The comparison map for
the specified refined problem is an **integral isomorphism** at
[4481 and 11321](HECKE_ATKIN_LEHNER_FREENESS.md), under the
[elementary hypotheses](HECKE_GENUS_AND_SLICES.md) of Theorem 6.1
and under the [one higher cyclic factor hypotheses](HECKE_ONE_CYCLIC_FACTOR.md)
of Theorem 7.1.

Theorem 7.2 uses absolute irreducibility for global representability
and subquotient closure for the local finite-flat condition.
The trace ring together with the unit generates every Artinian
quotient modulo 2. The trace pairing and the embedded flat trace
module give the same row bound as on the modular side. The local
quadrics then bound the two real examples and the elementary case.
In the remaining case remove \(d-1\) square-zero shifts. The
cyclic trace quotient has length \(m\). Its kernel \(J=(a,b)\)
satisfies \(w^2J\subset\mathfrak n J^2\) for the trace radical
\(\mathfrak n\), and \(J^3=w^m J\subset\mathfrak n^2 J^3\)
since \(m\ge4\). Thus \(J^3=0\). Each of \(J/J^2,J^2\) has
length at most four, and the ordinary unit preserves \(J\).
This gives the upper bound \(2^{d-1}(2m+8)\) without a grading
on the deformation ring. The modular lower bounds force equality.
Torsion-freeness of the target and Nakayama lift the isomorphism
from the special fibre. The resulting obstruction to formal
smoothness concerns the refined problem only.

The local ordered equation has a quadratic term depending only
on the first-order cochains and the extra parameter. Section 5.4
explains why this contains information beyond the unrestricted
global cup class. The opening matrices are the annihilator of
the local quadrics once completeness is proved.

The [two-factor case at 26855](HECKE_MIXED_PRODUCT.md#integral-comparison-at-26855)
also satisfies the refined comparison. Its length is 160. The lower
bound uses two signs acting on the dihedral kernel.

## Separate regular-action calculation

The [operator checker](hecke-slice-profiles/replay/check_opening_operators.py)
reads the stored [4481](hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz)
and [11321](hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz)
PARI actions. In the bases of §5.6 it verifies every radical product
and the following six elements.

| Level | \(T_2\) | \(T_3\) | \(T_7\) | \(T_{11}\) | \(T_{17}\) | \(T_{23}\) |
|---|---|---|---|---|---|---|
| 4481 | \(1+t\) | \(b\) | \(1+a\) | \(1+a\) | \(c\) | \(0\) |
| 11321 | \(1+t\) | \(0\) | \(1+p\) | \(q\) | \(1+t^2\) | \(r\) |

[Reproduction instructions](../../unpublished/hecke-blocks/README.md)
include regeneration from modular symbols. The two-line locus is at
4481 and the one-line locus at 11321. This check uses the same PARI
implementation as the stored data. None of the three results above
uses this numerical check.
