# Internal review of the complete HG1 three-torsion field

**Outcome, 2 December 2026:** no unresolved mathematical flaw found in HG19.
The field, faithful representation, complete intermediate-field lattice,
universal dimension criterion, densities and quadratic-twist corollary are
supported by the written argument and the exact checks below.

This is internal AI mathematical review. A separate derivation and checker
were completed before the reviewer read the new main note or checker.
The task supplied the proposed field and densities, and the coordinate
derivation was communicated to the coordinating agent before its note was
finished. The checks also share Sage's arithmetic implementation. This is
therefore separate internal corroboration, not independent external review,
external replay, formal verification or proof of historical priority.

## Reviewed edition

| Source | SHA-256 |
|---|---|
| [HG19 note](GENUS_THREE_THREE_TORSION_FIELD.md) | `cc53fa26c83495621c0eb1af74e48a15d4367fd4e8ca6b48f56043a7bc542db5` |
| [Main checker](verify_genus_three_three_torsion_field.py) | `7c9659a64e9dc0929c14e51d2aac7329091dce829b644fe27daa1bfd5985c3dd` |
| [Separate review checker](verify_genus_three_three_torsion_field_review.py) | `e7ce9b87b95fe2c790c878a288b5e952acb243ce1f41074288a896fc7058391a` |
| [Review output](genus_three_three_torsion_field_review_output.txt) | `7c7d8e496489352da7aa5b325e9a08ee4e74d6cdb6866d7fcfe259303a0650e4` |

## Mathematical findings

The explicit second elliptic torsion point has nonzero x-coordinate,
order three, and recovers both the cubic generator and sqrt(-3).
Consequently the field equalities have both inclusions; they are stronger
than merely exhibiting torsion points in a candidate field. The three
radicands give the distinct Kummer lines 2, 5 and 10. Valuations above 2
and 5 prove that their joint Kummer rank is two. The HG5 isogeny is prime
to three and defined over Q, so transporting the complete Galois module
also transports its representation kernel. This proves the claimed
degree-eighteen field for J, rather than only for its elliptic factors.

The signs in the representation agree with the stated action on the
radicals. Reversing the chosen second basis point in factors one and
three gives exactly the linear forms a, b and a+b. All 18 coordinate
actions and all 324 matrix multiplication identities were verified.
Each elliptic extension representation is nonsplit over Q: the relevant
cubic Kummer extension is nontrivial. A rational order-three point alone
would not establish nonsplitting.

The subgroup enumeration is complete: one trivial subgroup, four
order-three lines, nine reflections, twelve order-six subgroups, the
order-nine translation group and the full group. The separate checker
also checks the actual number-field generators of every named field:
their exact stabilizers match these 28 subgroups. It verifies all 78
cover relations. Thus the cubic and degree-nine phase conventions and
the incidence condition in (10) are consistent. The fourth sextic
K(cuberoot(50)) correctly has dimension three, unlike the other three
sextics.

For an arbitrary number field F, using the image
Gal(L/(L intersection F)) is valid without a normality hypothesis.
A subgroup containing a reflection has fixed dimension three. In the
translation group, two extra fixed directions would annihilate two
distinct linear forms, forcing the subgroup to be trivial and supplying
the third extra direction as well. This establishes the unrestricted
exclusion of dimension five; the finite subgroup table is not being
mistaken for a bounded-degree test. The complete possibilities are
exactly three, four and six with the containment criterion in (4).

The element counts are 11, 6 and 1 for dimensions three, four and six.
These are conjugacy-invariant sets. Good-reduction specialization and
Chebotarev therefore yield the stated natural densities. The direct
finite-field examples are useful controls, not a proof of density.
The primewise cubic-residue rule has the same signs and kernels as the
representation.

The added twist assertion is also correct. The generalized dihedral
group has only one nontrivial quadratic character, its cyclotomic sign.
A quadratic character outside L supplies an element acting by -I on
the twisted module. For the cyclotomic twist, translation invariants
are the three rational P directions and a reflection negates that
entire subspace. Both cases have zero invariant space. This proves
the assertion for every nonsquare rational d, without making a rank,
Selmer-size or Sha claim.

## Primary-source scope

The reviewer inspected the actual statement and proof of
[Fisher's Lemma 4.1, p.378](sources/fisher-nine-congruent-2015.pdf),
under the paper's characteristic-zero convention. It already gives
the general elliptic identity
K(E[3])=K(zeta_3,cuberoot(Delta)) when E has a rational order-three
point, and exhibits a basis in Tate form. Both conventions for changing
the present model to Tate form give the stated discriminants and cubic
classes. The retained primary PDF hash is
`31b5864a6b733804699ea18f220332d7e446d2afcefb3e95ffed1d3507bccea1`.

Van Beek-Fisher, arXiv:1711.02432v1, Section 2.3 and Example 4.2,
were also inspected for the nonsplit stabilizer representation and an
explicit coordinate model. The actual HLP Proposition 14/proof,
Levin-Yan-Wiljanen Theorem 9/question and Mueller-Reitsma
Theorem 1.1/Remark 1.2 had been inspected in the earlier HG1 paper
review. Those sources supply the stated gluing and scope comparisons;
they do not independently assert this exact six-dimensional field
calculation. The natural-density form of Chebotarev was checked in
[Milne's Algebraic Number Theory, Theorem 8.31](https://www.jmilne.org/math/CourseNotes/ANT.pdf).

The reviewed citation revision explicitly identifies the remaining
classical inputs. The actual statement, proof and section hypotheses of
[Milne, Fields and Galois Theory v5.10, Theorem 5.30,
pp.75-76](sources/milne-fields-galois-510.pdf) were inspected: the field
must contain a primitive nth root of unity, and the extension degree
equals the index of the radical subgroup modulo nth powers. Here n=3,
K has characteristic zero and contains mu_3, and the two independent
valuation classes give index nine. The source hash is
`5c43ea0bf4ec190b819727fe720414a80e09f9e762533d08bad5b8a0b6de7273`.
The actual [Lenstra Theorem 3.1 and density discussion,
pp.3-4](sources/lenstra-chebotarev-density-notes.pdf) were also inspected:
they give the conjugacy-class formula for a finite Galois extension and
explicitly distinguish natural from analytic density, stating the result
for either. The source hash is
`695466dfe7053b18957adf0e17207bc6829cccf9b51c320fe93f93e3dbc9cd94`.
Both added citations support their precise uses; no mathematical claim
or checker changed in this revision.

The note appropriately describes an explicit consequence of classical
elliptic torsion-field theory and the earlier construction. This bounded
comparison does not establish historical priority or imply a theorem
for arbitrary genus-three Jacobians.

## Executed checks and limits

Both commands exited zero in the canonical Ubuntu-24.04 checkout with
SageMath 10.9:

```sh
sage -python research/arithmetic/verify_genus_three_three_torsion_field.py
sage -python research/arithmetic/verify_genus_three_three_torsion_field_review.py
```

The main checker includes the primary PDF hash and compares its residue
rule with direct elliptic enumeration for every prime from 7 to 149.
The separate checker imports neither the main checker nor its outputs;
it constructs the exact number-field tower, explicit point actions,
subgroup closures, field-generator stabilizers and fixed spaces. It
also verifies the twist constraints and direct reduction controls at
7, 13 and 127. Its compact output is linked above.

The unrestricted field-growth, twist and density conclusions depend
on the written arguments and their classical inputs. No formal proof
assistant, external reviewer or comprehensive priority search was
part of this review. No manuscript, shared status DAG or navigation
file was edited by this reviewer.
