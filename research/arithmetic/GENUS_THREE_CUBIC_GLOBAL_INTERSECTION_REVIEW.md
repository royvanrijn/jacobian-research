# Internal review of HG21

**Outcome, 2 December 2026:** no unresolved mathematical flaw found in
the stated HG21a/HG21b conclusions or the remaining intersection problem.
This is targeted internal AI proof review and exact same-environment
corroboration, not external specialist review, independent external replay,
formal verification or a priority determination.

| Reviewed file | SHA-256 |
|---|---|
| [HG21 note](GENUS_THREE_CUBIC_GLOBAL_INTERSECTION.md) | `e77e92654c19a2c24f027bd3a848da7e25650bf3f5c4e5e5171495837d2d6c0e` |
| [Checker](verify_genus_three_cubic_global_intersection.py) | `a31734f182ff80184954771915f1d81d983763428600553c98dd88b1547788d4` |

This review covers the frozen edition above. The subsequent
[HG22 local-solvability proof](GENUS_THREE_HG21_LOCAL_MARKED_SOLVABILITY.md)
has its own exact certificates and assurance scope; it is not part of
this earlier review.

## Uniform coefficient tube and local torsion

The proof applies to every tuple in R0, including nonintegral rational
tuples whose denominators are prime to 5,13,17. Such coefficients are
integral at these three primes. Multiplication by M fixes the entire
polynomial modulo 5^13 and its reductions modulo 13 and 17.

Multifactor Hensel lifting requires the four quadratic blocks to be
pairwise coprime modulo 5; it does not require each block to be separable.
The distinct residues 0,1,2,3 supply exactly that hypothesis. Uniqueness
then gives the asserted congruences of the four monic quadratic factors
modulo 5^13. More explicitly, writing a lifted block as

`(x-i)^2-5^n+5^13(Ax+B)`, with A,B in Z5,

its completed-square constant is

`delta=5^n-5^13(iA+B)+5^26 A^2/4`.

Since n is 3,6,9 or 12, its valuation is exactly n uniformly. The other
three blocks give a local unit with square residue, so the unit-square
change yields `uv=-delta`. This proves the claimed split nodes and
thicknesses over Q5; half-integral branch-root distances cause no issue.
Both components and all resolved chains remain rational, so Frobenius
acts trivially on the graph and component group.

The length matrix has Smith factors 3,3,150 and determinant 1350.
Its three-primary group has exponent three and order 27. The identity
group is the split torus of rank three with 64 residue-field points.
The LC3 lifting argument is valid here: multiplication by three is
bijective on both the formal kernel and the identity subgroup. Hence
component classes lift uniquely to actual local three-primary torsion.
The conclusion is genuinely `J(Q5)[3^infinity]=(C3)^3`, rather than a
component-group bound alone.

The actual semistable component-group and graph-pairing statements were
inspected in DDMM, Section 2.1 equations (2.4)-(2.8), Section 2.2
(2.10)-(2.13) and Lemmas 2.21-2.22. The generalized-Jacobian sequence
and its justification were inspected in BLR, Section 9.2, Example 8,
pp.246-247. Their hypotheses are supplied by the displayed stable model
and regular resolution, and they support the precise uses in HG20/HG21.

## Global bounds and simplicity

The fixed squarefree reductions make every octic in the tube smooth of
genus three. Their orders 2943 and 6912 have gcd 27; the other reduction
also excludes each residue prime's possible rational torsion. Embedding
global torsion into the actual local group at 5 excludes order nine.
Thus the full rational torsion is elementary of rank at most three,
without asserting a nonzero global lower bound.

The octic B is isomorphic to the node curve by the stated square
coordinate change. The checker's auxiliary normalization of the odd
node polynomial is also harmless: its leading coefficient is
`64/729=(8/27)^2`, so this introduces no quadratic twist.

Irreducibility of P13 and exclusion of all 71 permitted root-of-unity
orders give absolute simplicity. The cutoff is complete by degree at
most 36 and `phi(m)^2>=m/2`. Distinct powers of all six conjugates imply
degree six after every power, not merely simplicity over F13.
The Howe-Zhu sufficient direction applies, and the good-reduction
specialization argument then excludes a geometric factor in
characteristic zero. Its sufficient direction does not require
ordinarity, although the middle-coefficient control also supplies it.

## Circle obstruction and visible sections

The circle constraints give the split cubic
`Z^3+Z^2-Z-m` with discriminant `-(m-1)(27m+5)`.
If m-1=w^3, distinctness excludes w=0. The stated substitutions send
every remaining candidate to an affine point of `y^2=x^3-432`.
The exact rank-zero calculation and complete torsion list force
w=-2/3 and m=19/27. The required cubic is irreducible modulo 5,
contradicting rational splitting. This proves only the specified
extra-point-at-infinity obstruction; it neither excludes other Mestre
charts nor establishes the absence of a third Jacobian torsion class.

The visible-section functions have residues 2 and 1 at the two points
above T=1, and pole order 12 at infinity. Their other zero multiplicities
are divisible by three. Thus the exponent condition is exactly sum(e_i)=0
modulo three. Its dimension is two, so their multiplicative combinations
give at most two directions. Neither independence of those two possible
directions nor an upper bound on the entire Jacobian three-torsion group
is inferred from this calculation.

## The 24 equations and the open obligation

Each Hermite row has eight parameters: two for ell, four for r and two
for k. Reduction modulo the monic ell squared takes place over the
integer coefficient ring. Since a is congruent to r cubed and b to r
squared, `a^2-b^3` is divisible by ell squared universally. The additional
terms in (8) preserve this divisibility. The quotient has leading
coefficient c squared, so eight nonleading coefficient equations per
row suffice. Three rows and the eight z parameters therefore give
exactly 24 polynomial equations in 32 rational variables.

When c is nonzero, the recovered q is allowed to be cubic, with its
quadratic coefficient normalized to one, as in HG18. The recovered g
is monic of degree six and its norm identity is exactly
`g^2-f ell^2=c q^3`. There is no missing quadratic-degree constraint.
The coprimality and independence requirements remain necessary and
are stated explicitly. A rational simultaneous solution would therefore
settle the desired exact group in this tube.

The note correctly keeps that solution open. Rational points at infinity
on the monic octics, the actual local torsion group at 5 and finite spans
of size 27 at 13 and 17 do not supply points in the chosen simultaneous
marked charts. Their marked local solubility, global rational solubility
and independence are not established. No local-to-global implication or
rationality claim for the simultaneous equations is hidden in HG21.

## Executed checks and assurance

The retained checker exited zero under SageMath 10.9:

```sh
sage -python research/arithmetic/verify_genus_three_cubic_global_intersection.py
```

A focused scratch probe, which did not import that checker, also passed:
PARI returned rank interval [0,0] for the Mordell gate and mwrank
returned certain rank zero; reductions at 5 and 7 bounded its torsion
order by three. An exact function-field divisor calculation verified
the representative visible section's residues 2,1 and pole 12.
The probe checked the component Smith form and directly counted the
displayed CRT octic over three extensions at each good prime, obtaining
`(17,191,2165)` at 13 and `(24,284,4824)` at 17. Separate cyclotomic-field
gcd tests confirmed all 71 root-ratio exclusions for P13. These are
additional internal controls using the same Sage ecosystem.

The finite checks do not replace the uniform Hensel, lifting, divisor,
specialization or remaining-existence arguments. The final novelty
paragraph has the correct narrow scope. No manuscript, checker,
canonical proof, status DAG or navigation was edited by this reviewer;
only this review record was added to retained research files.
