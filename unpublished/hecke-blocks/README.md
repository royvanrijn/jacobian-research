# Multiplication in mod 2 Hecke blocks attached to cubic fields

[Read the paper](hecke-blocks.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json)

A single unpublished draft by Roy van Rijn. The local equations bound
the multiplication table from above. Freeness for level involutions
bounds its length from below. Theorem 2.1 gives a residual criterion without an
ordinarity hypothesis. Theorem 7.2 identifies the integral Hecke ring
with a finite-flat deformation ring carrying an ordinary parameter
in the three reconstruction cases. The same proof extends to 26855 in §9.

Pages 3–4 group the main results by application and give a one-page
chart of hypotheses, lengths, radical Hilbert series and types.
[The two filtration formulas](../../research/arithmetic/HECKE_DYADIC_CLASS.md#hilbert-series-and-the-kernel-filtration)
track the degree shifts from the level powers. Theorem 10.5 treats
linear reciprocity tests in relative 2-Selmer groups. Propositions
8.1 and 9.2 bound the size of Gorenstein quotients and obstruct
tensor decompositions.

Theorem 7.3 allows simultaneous ramification at any finite set
of primes congruent to 3 modulo 4 with nonzero unramified residual
trace and twist-stable remaining conditions. Primes congruent to 3
modulo 8 transport the refinement at 2. The example at 4481 uses
11 and 19 to see a mixed term in the level difference of T2. Restoring unramifiedness sets the corresponding
variables to zero in any order. The diagram on page 2 shows how
the two branches for one prime agree modulo 2 in the lower block
B. For two primes the alternating sum around the square must also
belong to 4B. Corollary 7.4 applies this to the twists at 7 and 23 over
level 67. The table on page 37 separates the alternating sum of
branch values in B from the difference ΔT₅ of the four transported
operators. All four entries of ΔT₅ vanish modulo 2B, yet ΔT₅
retains a mixed quadratic term and its cubic correction in the
upper special fibre.

| Residual image | Levels | New nonzero product modulo 2 | Deformation comparison |
|---|---|---|---|
| S₃ | 4481 → 219569 | vT₃, the change in T₃ | Refined universal ring |
| A₅ | 67 → 3283 | v(U₆₇ − 1), spanning the radical square | Characteristic-zero point quotient |
| A₅ | 67 → 1736707 | (1 + αu)vw, the four-level difference of T₅ | Characteristic-zero point quotient |

All three upper blocks have residual U₇ = 0, and the last also
has residual U₂₃ = 0. Here u is the lower U₆₇ − 1 and α is the
residual value of T₇ at 67. The comparison at 67
takes the image on crystalline lifts before reducing modulo 2.

Corollary 6.2 constructs blocks of unbounded length at squarefree levels.
At negative prime discriminant Theorem 6.3 gives a quotient realising
the cubic class characters and an independent ordinary parameter.
Proposition 9.2 uses Frobenius powers to test tensor decompositions.
Two level signs and the quadratic character of conductor 41 show that
`z^4 + w^16 = z^2 w^16 = 1 + T_3^4` is nonzero. The two powers are
independent and the full block of dimension 160 stays tensor
indecomposable over an algebraic closure. Theorem 9.4 computes the
zero action of `w^2` on the dihedral kernel. It gives presentations of
the odd trace algebra of length 96 and of the full ordinary block.
Section 10 gives a finite reconstruction under field hypotheses
for two cyclic factors. A relative norm gives the first two
multiplication matrices and a full presentation when the second
factor has order four. Theorem 10.3 computes the action of `X^2`
at 231519 through degree seven. Theorem 10.4 proves the same
cancellation by testing the projected class and its `q`-multiple
against one explicit element using Hilbert reciprocity. Theorem 10.5
shows that square-norm 2-units suffice for every such test when
the composite \(\mathcal H\to W\to\mathbb F_2^t\) of dyadic
localisation and the inertia reading is injective on global classes.
The boxed example works backwards from the two determinant rows.
Theorem 10.4 uses the element found in §10.5. Theorem 10.6
fixes the orientation using Frobenius at 11 and reads the two
powers at 337 and 3, completing the length-320 presentation.

Theorem 10.7 goes in the other direction. Three products recover
the marked dyadic restrictions of an order-eight dihedral extension.
At 165783 and 67802599 the marked abelian 2-data agree, but the
kernel actions have ranks eight and zero. The same connecting
homomorphism on relations describes this action and the obstruction
to weight-two descent in §12.1. This comparison concerns modules
over a polynomial presentation.

Theorem 10.1 now covers every position of the dyadic class
\(c\) with \(m=|c|\ge4\), under the split cubic, odd class
number, unit and sign hypotheses. The two layers are free of
rank two over the binary form of the group algebra of
\(P/\langle c^2\rangle\), giving
\[
             \dim A=2|P|+8|P|/m.
\]
Use page 53 for the hypotheses, page 54 for the single sign and
pages 55–56 for the reconstruction. Theorem 12.1 proves the scalar
descent used in the lower bound. The earlier integral argument,
theta controls and finite supersingular check remain in the notes.
Theorem 11.1 distinguishes transfer of the presentation from
transfer of actual operators using a larger marked quotient.

At 893751 neither the dyadic class nor a square root generates a
direct factor. The field calculation gives length 64 and two
independent named products. The extrapolation to trivial \(P\)
fails at 5791 and 2351.
Theorem 13.1 treats induced odd order class characters under the
projected unit and ramified sign conditions. When the dyadic
class generates the quadratic 2-class group, two coefficients
from one unit give a closed presentation. Corollary 13.2 proves
the identity \(T_5^2=(T_7^2+T_7+1)^{16}\) at 6527 from field
inputs. The action of the squared trace parameter on the odd
kernel is zero there. At 17831 the same action surjects onto the
second layer. The two cubic examples 12599 and 2631 give the
two behaviours at the same length and the same dyadic order.

Theorem 10.5 counts the full reciprocity test space using ordinary
and 2-inverted class groups. The injectivity condition is needed
for the stronger conclusion about 2-units. Section 12.1 explains
the obstruction to applying the same descent to the missing
prime-level cotangent directions.

Theorem 7.8 separates the jobs of two kinds of auxiliary primes.
At negative prime discriminant the trace-zero dual Selmer group
is the dual of the cubic class group modulo 2. Split primes test
two independent characters at a time. A separate scalar prime
controls the integral lattice while all split-prime operators are
retained.

The stored tables show two limits of the
argument. At 7223 the kernel cube survives. At 13823 adjoining
the ordinary operator enlarges the kernel.

At 354871 Theorem 13.4 keeps the extension fixed. The two
order-17 character orbits give length 16 over \(\mathbb F_{16}\)
but ranks zero and four for the same squared trace shift. The
algebras already differ in degree two after scalar extension.

Theorem 12.3 computes the Fricke quotient from the ordinary
fixed points. Theorem 12.4 gives a normal form at prime level
for odd cubic class number. Proposition 12.5 isolates the four
extra directions at 13823. Corollary 13.5 distinguishes the
unmarked algebras at 165783 and 67802599.

## Results and evidence

| Sections | Result and proof | Reproducible part |
|---|---|---|
| 1–4 | [Residual sign criterion and its cubic specialisation](../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md). Proposition 3.2 gives the retraction. Corollary 3.3 proves sign balance in two classes at 67 with traces outside the binary field. | [Five theta series at 67 and auxiliary prime checks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py). The general prime choices use Chebotarev. |
| 2.1, 3.4 | [Residual representations, higher weights and exact divisors](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md). Corollary 2.2 assumes occurrence. Theorem 3.4 distinguishes sign balance on forms from freeness by multiplication at repeated primes. | The failure of the implication in characteristic three uses the same polynomial at 67. |
| 5 | [Trace ring, flatness and local equations](../../research/arithmetic/HECKE_SLICE_PROFILES.md). Theorem 5.1 gives both real presentations in named generators. | [Field rows, signs and relation ranks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) at 4481 and 11321. Freeness supplies the lower bound. |
| 5.4–5.6 | The two matrices are dual to the local quadratic quotients. The modular-symbol calculation checks the laws separately. | [Named operators and all products](../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py) from the PARI matrices at [4481](../../research/arithmetic/hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz) and [11321](../../research/arithmetic/hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz). |
| 6 | [Twists, the dihedral quotient and the elementary case](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md). | [Field examples](../../research/arithmetic/hecke-slice-profiles/replay/check_genus_splitting.py). |
| 6.3–6.4 | [Squarefree levels and prime-level cotangent directions](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md). At prime level the embedding dimension lies between max(3,h+1) and h+3 for cubic class group 2-rank h and negative discriminant. | [Arithmetic examples](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_directions.py) with six level primes and two independent degree-two prime classes at 36191. |
| 7 | [One higher cyclic factor](../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md). Theorem 7.1 derives the possibilities and the last sign quotient from three field hypotheses. | [Field checks and a separate witness at 38519](../../research/arithmetic/hecke-slice-profiles/replay/check_one_cyclic_factor.py). The family theorem does not depend on that witness. |
| 7.1 | [Integral deformation comparison](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md). Theorem 7.2 specifies determinant, level inertia, finite flatness and the ordered ordinary equations with a chosen unit. | Written proof. The unrestricted fixed-determinant ring gets a lower bound only. |
| 7.2–7.4 | [Changing ramification at several primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#changing-ramification-at-several-primes). The order is determined by the alternating sums on the faces. Each squarefree monomial shifts the lower filtration by its degree. | [One-prime inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_ramification_7.py) and [the level-67 coefficients for the square](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py). The raised Hecke orders follow from the written proof. |
| 9 | [Mixed power, integral comparison and tensor indecomposability](../../research/arithmetic/HECKE_MIXED_PRODUCT.md). Theorem 9.1 gives the stronger equality, length and type. Theorem 9.3 determines the last Frobenius ideal and its annihilator quotient. | The [field checker](../../research/arithmetic/hecke-slice-profiles/replay/check_field_26855.py) checks the class groups, the unit, the ramified and simple rows and the signs. The [prediction](../../research/arithmetic/hecke-slice-profiles/data/pilot/prediction_26855.json) in the companion data concerns only the original mixed power. |
| 7.5 | [Integral sign control and dual restriction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-specialisation-and-dual-restriction). | At 37087 and 11 the sign controls the lattice but the dual unit class survives. |
| 7.6 | [Class characters and auxiliary primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#class-characters-and-auxiliary-primes). | [Class columns and sign primes at 37087 and 36191](../../research/arithmetic/hecke-slice-profiles/replay/check_separate_primes.py). |
| 9.3 | [Multiplication on the dihedral kernel](../../research/arithmetic/HECKE_MIXED_PRODUCT.md#multiplication-on-the-dihedral-kernel). Theorem 9.4 uses restriction to the real quadratic field of discriminant 41 to compute the two kernel products and then the extra ordinary products. | [Sextic field and abstract algebra checks](../../research/arithmetic/hecke-slice-profiles/replay/check_kernel_26855.py). The Hecke identification uses the written proof. |
| 10 | [Reconstruction for arbitrary dyadic class](../../research/arithmetic/HECKE_DYADIC_CLASS.md#reconstruction-in-every-position). | [Field-only calculation at 893751](../../research/arithmetic/HECKE_DYADIC_CLASS.md#a-mixed-dyadic-class-at-893751). |
| 10.1 | [Two cyclic factors](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md). Theorem 10.1 computes the length and reduces reconstruction to a finite linear system. Theorem 10.2 gives the relative norm formula. At 165783 the map from the first layer to the second has binary rank eight. | [Field checks at 26855, 165783 and 231519](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py). At 231519 the smaller calculation gives the two actions modulo the fourth power of the second parameter. |
| 10.3 | [Lifting the zero at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#lifting-the-zero-at-231519). Two nonzero contributions to the kernel action cancel. The first norm gave zero only modulo `Y^4`. A second norm gives exact vanishing of `X^2 J`. | [Projected finite system and one-unit norm test](../../research/arithmetic/hecke-slice-profiles/replay/check_lift_231519.py) with exact units and all eight orders of the four vertices. Section 10.6 fixes the orientation for the individual coefficients. |
| 10.4 | [Reciprocity at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#reciprocity-at-231519). The first norm and the element from §10.5 give `L1 = K1 G1` without solving the second norm equation. | [Reciprocity checker](../../research/arithmetic/hecke-slice-profiles/replay/check_reciprocity_231519.py) gives a separate test of the same two equations in all eight vertex orders. |
| 10.5 | [Completeness of the reciprocity tests](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#completeness-of-the-reciprocity-tests). If the composite is injective on global classes, square-norm 2-units give the full annihilator. | [Binary search for the two rows](../../research/arithmetic/hecke-slice-profiles/replay/synthesize_reciprocity_231519.py) at 231519. One element suffices in every order. |
| 10.6 | [Full presentation at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#the-presentation-at-231519). The two powers follow from the coinvariant line. | [Level readings and orientation](../../research/arithmetic/hecke-slice-profiles/replay/check_powers_231519.py). |
| 10.7 | [Recovering the dyadic restrictions](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#recovering-the-dyadic-restrictions). | [Matched fields and products](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py). |
| 11 | [Transfer from marked finite quotients](../../research/arithmetic/HECKE_DYADIC_CLASS.md#transfer-from-marked-finite-quotients). | The larger quotient uses two elementary abelian steps and the local map at 2. |
| 12.4–12.6 | [Fricke quotient, normal form and conductor](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-fricke-quotient). | [Fricke ranks and conductor quotient](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py). |
| 13.5 | [Cyclic classification and its limit](../../research/arithmetic/HECKE_DYADIC_CLASS.md#geometric-classification-and-its-limit). | [Relative norm inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py). |
| 12.3 | [Two prime-level controls](../../research/arithmetic/HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351). | [Field and sign-plus symbol checks, also including 6527](../../research/arithmetic/hecke-slice-profiles/replay/check_dyadic_position.py). |
| 13 | [Odd order class characters](../../research/arithmetic/HECKE_DYADIC_CLASS.md#odd-order-class-characters) and [the prediction at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#an-order-seven-prediction-at-17831). | [Field inputs for the four dihedral blocks](../../research/arithmetic/hecke-slice-profiles/replay/check_dihedral_fields.py). |
| 13.3–13.4 | [Symbols and a connecting map at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-symbol-pencil-at-17831) and [two characters at 354871](../../research/arithmetic/HECKE_DYADIC_CLASS.md#two-characters-at-354871). | [Plus symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py) and [order-17 field checker](../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py). |
| 6, 8, 12 | [Unit patterns and the tensor bound](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md#the-unit-patterns-and-the-tensor-bound). Proposition 8.1 explains the deficit at 3471. [A length criterion at index two](../../research/arithmetic/HECKE_DYADIC_CLASS.md#index-two-in-a-cyclic-group). | [Field checks and prediction inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_residue_patterns.py). |
| Control | [The top layer at 345991](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-top-layer-at-345991). Odd and full lengths 24 and 32. | [Two-operator certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_345991.py), [input masks](../../research/arithmetic/hecke-slice-profiles/replay/masks_345991.txt) and [norm counter](../../research/arithmetic/hecke-slice-profiles/replay/theta_345991.cpp). Four Sturm comparisons through 59530. |
| 12 | [Weight lowering by Fricke](../../research/arithmetic/HECKE_DYADIC_CLASS.md#fricke-cancellation-and-survival). The mixed product survives at 433223 and 546431. | [Field inputs at 546431](../../research/arithmetic/hecke-slice-profiles/replay/check_fricke_546431.py). The proof needs no Hecke computation at either new level. |
| 12.2 | [A square in a cyclic direct factor](../../research/arithmetic/HECKE_DYADIC_CLASS.md#a-square-in-a-cyclic-direct-factor). The theorem gives bases before passing to the fibre. | [Field inputs at 433223](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_complement.py). Theorem 10.1 gives length 64. |
| Control | [Weight lowering at 14351](../../research/arithmetic/HECKE_DYADIC_CLASS.md#supersingular-correction-at-14351). The doubled supersingular restriction is cancelled by a square. | [Two isogeny correspondences](../../research/arithmetic/hecke-slice-profiles/replay/check_supersingular_14351.py) on 1216 points. |
| 12 | [Level 14351 and the three index-two tables](../../research/arithmetic/HECKE_DYADIC_CLASS.md#level-14351). The proof computes the second socle and the maximum slice rank. | [Field and theta certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_14351.py) and [separate comparison on stored tables](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py). |

## Companion data for Section 8

The paper uses the existing machine-readable tables in this checkout.
The [153 complete multiplication tables](../../research/arithmetic/hecke-slice-profiles/data/decoded_gf2_lexdesc.json)
are decoded from [parsed records](../../research/arithmetic/hecke-slice-profiles/data/records.json)
using the [decoder](../../research/arithmetic/hecke-slice-profiles/src/decode2.py).
The [22 certificates](../../research/arithmetic/hecke-slice-profiles/data/singular_factor_certificates.json)
pair square-zero ideals with matching functionals. The [stored profiles](../../research/arithmetic/hecke-slice-profiles/data/profiles_gf2.json)
cover 142 tables of length at most 26. The source archive is not bundled.
The rank statements refer to the decoded algebras. Establishing the original
encoding and the modular origin of every table by independent replay remains open.

## Reproduction and review

Run from the repository root with Python 3.12 and PARI/GP 2.15.4.
The 345991 checker also uses g++ with C++17 and OpenMP.

```sh
cd research/arithmetic/hecke-slice-profiles
python3 replay/check_sign_freeness.py
python3 replay/check_opening_operators.py
python3 replay/check_genus_splitting.py
python3 replay/check_one_cyclic_factor.py
python3 replay/check_ramification_7.py
python3 replay/check_separate_primes.py
python3 check_slice_profiles.py
python3 replay/check_field_26855.py
python3 replay/check_kernel_26855.py
python3 replay/check_dyadic_position.py
python3 replay/check_two_factors.py
python3 replay/check_reciprocity_231519.py
python3 replay/synthesize_reciprocity_231519.py
python3 replay/check_lift_231519.py
python3 replay/check_powers_231519.py
python3 replay/check_residue_patterns.py
python3 replay/check_prime_directions.py
python3 replay/check_index_two_14351.py
python3 replay/check_supersingular_14351.py
python3 replay/check_index_two_345991.py
python3 replay/check_index_two_complement.py
python3 replay/check_fricke_546431.py
python3 replay/check_index_two_tables.py
```

The original §12 checks passed. The first uses PARI/GP 2.15.4 and verifies
1254 lattices and two pairs of images through coefficient 2432.
The choice of operators used the stored table. The verification of
the two pairs is independent of it. The comparison in §12.3 uses the three stored tables.

The two-factor field check and the search in §10.5 suffice for §10.4. Both passed with PARI/GP 2.15.4. The power and residue checks also passed.
The projected system and one-unit calculation
in §10.3 and the other eight checks passed in earlier drafts. The default survey run checks the top
rank of every table and recomputes 134 of the 142 stored distributions.
Use `python3 check_slice_profiles.py --full` for the other eight
distributions. The [two theta calculations](../../research/arithmetic/hecke-slice-profiles/replay/check_mixed_26855.py)
through degree 5544 are optional cross-checks. The proof uses
the general dihedral quotient of §6 and requires neither special
witness. Only the original mixed product was predicted in advance.

To regenerate the two regular actions from modular symbols in a fresh
directory, run the following in the same profile directory in Bash.
The second command for PARI uses 12 processes. A smaller positive
process count works as well.

```sh
work=$(mktemp -d)
mkdir -p "$work/replay"
cp replay/{hecke_vectors.gp,hecke_lattice.gp,ms_tables.py,run_replay.sh} "$work/replay/"
cp check_slice_profiles.py "$work/"
for spec in "4481 3" "11321 12"; do
  read -r level parts <<< "$spec"
  bash "$work/replay/run_replay.sh" "$level" "$parts" "$work/stage_$level" 1
  for file in "hecke_mod2_$level.json.gz" "ms_replay_$level.json"; do
    cmp "$work/data/replay/$file" "data/replay/$file"
  done
done
```

Local regeneration with seed 1 gave byte-identical matrices and block
summaries for both levels. This repeats the same implementation.
The Galois proof and the freeness bound use no modular symbols.

Build with TeX Live (including TikZ) and latexmk from this paper directory.

```sh
SOURCE_DATE_EPOCH=1797638400 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=hecke-blocks main.tex
```

The extra simple and degree-two residues at 7 and 3 passed with
PARI/GP 2.15.4. The table replay checks the scalar twist on the
32-dimensional odd algebra at 14351, the values 0 and 1 on the two
products and their radical orders 19 and 5. The proof of the general
criterion and weight-four construction is internal. It uses no table.

The supersingular replay with Python 3.12.3 verified the dimensions
101, 20 and 3 over the four-element field, the count congruences
for 240 binary basis pairs and the polarisations on 9600 triples.
The field-only function in the 14351 checker was rerun separately.

The field checker at 433223 passed with PARI/GP 2.15.4. The
root tests at 11 and 19 for the level-4481 cubic passed. The
unramified twist of the finite flat model and the integral
intersection in the supporting note are written arguments. The
totally real calculation in §11 concerns the Galois side only.

The field checker at 546431 and the unit checker including 37087
passed locally. The two-factor field checker now includes 67802599.
It and the new auxiliary prime checker passed with PARI/GP 2.15.4.
Theorem 12.1 uses no precomputed dimensions at 14351. The prediction is recorded in revision
8fbe53198fe78e87e76c0198d414ca0725a309f8. There is no independent
table calculation for 546431 or 433223.

The dyadic position checker passed with PARI/GP 2.15.4.
It verifies the field marks at 893751 and computes sign-plus
symbol bounds and Jordan ranks at 5791, 2351 and 6527. The
first two were already in the survey. Their predicted lengths
of 10 failed. At 6527 the binary space has dimension 80.
No Hecke calculation was made at 893751. The twist descent,
reconstruction and transfer proofs are written arguments.

The field checker for Section 13 passed with PARI/GP 2.15.4.
It uses no Hecke data. The prediction at 17831 is recorded in
revision 3b880b410. A separate local symbol calculation at
17831 gave binary dimension 48 and separated the two products
over \(\mathbb F_8\). The connecting map in §13.3 is on filtered
forms. The checker at 354871 passed with PARI/GP 2.15.4 and
python-flint 0.9.0. It uses only field inputs.

A separate internal reader checked the nonprimitive case of
the lower bound in Theorem 10.1. The revision makes explicit the
Jordan blocks on the quotient and the diamond introduced by
dualising marked isogenies in §12. The comparison at the
[unrestricted prime 193](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-unrestricted-prime-at-37087)
in the supporting note is on modular points only.

The extended symbol and table checks passed locally using Python
3.12 and PARI/GP 2.15.4. The Fricke quotient, conductor argument
and geometric rank minimum are written proofs. The 13823 quotient
uses the stored table. The two prime-level lengths and vanishing
power corrections still use modular symbols.

The PDF was rebuilt locally and the revised pages inspected. The LaTeX log
had no overfull boxes or unresolved references. Proof review and
computations are internal. No independent replay, external or blind
reader review, formal verification, submission or release is claimed.
