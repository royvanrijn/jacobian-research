# Multiplication in mod 2 Hecke blocks attached to cubic fields

[Read the paper](hecke-blocks.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json)

A single unpublished draft by Roy van Rijn. The local equations bound
the multiplication table from above. Freeness for level involutions
bounds its length from below. Theorem 2.1 gives a residual criterion that requires no ordinarity.
Proposition 9.2 uses Frobenius powers to test tensor decompositions.
Together with two theta certificates the test proves that the full
ordinary block at 26855 stays tensor indecomposable over an algebraic
closure.

## Results and evidence

| Sections | Result and proof | Reproducible part |
|---|---|---|
| 1–4 | [Residual sign criterion and its cubic specialisation](../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md). Proposition 3.2 gives the retraction. Corollary 3.3 proves sign balance in two classes at 67 with traces outside the binary field. | [Five theta series at 67 and auxiliary prime checks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py). The general prime choices use Chebotarev. |
| 5 | [Trace ring, flatness and local equations](../../research/arithmetic/HECKE_SLICE_PROFILES.md). Theorem 5.1 gives both real presentations in named generators. | [Field rows, signs and relation ranks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) at 4481 and 11321. Freeness supplies the lower bound. |
| 6 | [Twists, the dihedral quotient and the elementary case](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md). | [Field examples](../../research/arithmetic/hecke-slice-profiles/replay/check_genus_splitting.py). |
| 7 | [One higher cyclic factor](../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md). Theorem 7.1 derives the possibilities and the last sign quotient from three field hypotheses. | [Field checks and a separate witness at 38519](../../research/arithmetic/hecke-slice-profiles/replay/check_one_cyclic_factor.py). The family theorem does not depend on that witness. |
| 8 | [Rank bounds and the decoding convention](../../research/arithmetic/HECKE_SLICE_PROFILES.md). | [Survey checker](../../research/arithmetic/hecke-slice-profiles/check_slice_profiles.py) and the companion data below. |
| 9 | [Mixed power and geometric tensor indecomposability](../../research/arithmetic/HECKE_MIXED_PRODUCT.md). Theorem 9.3 determines the last Frobenius ideal and its annihilator quotient. | The [prediction](../../research/arithmetic/hecke-slice-profiles/data/pilot/prediction_26855.json) in commit `a85871f3b` concerns only the mixed power. The [checker](../../research/arithmetic/hecke-slice-profiles/replay/check_mixed_26855.py) uses `MASK` for that product and the later `FOURTH_MASK` for the fourth power of the shift at 3. Both use the [integer substitutions](../../research/arithmetic/hecke-slice-profiles/replay/check_arithmetic_lower_bound.py). |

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

```sh
cd research/arithmetic/hecke-slice-profiles
python3 replay/check_sign_freeness.py
python3 replay/check_genus_splitting.py
python3 replay/check_one_cyclic_factor.py
python3 check_slice_profiles.py
python3 replay/check_mixed_26855.py
```

The two revised checkers for signs and the mixed product passed locally.
The other three checks passed in the preceding draft. The default survey run checks the top
rank of every table and recomputes 134 of the 142 stored distributions.
Use `python3 check_slice_profiles.py --full` for the other eight
distributions. The mixed calculation checks both images through degree 5544. The
proof excludes arbitrary tensor factors. Computing the complete
presentation at 26855 and replacing the two nonvanishing certificates
by a field-only argument remain open.

Build with TeX Live and latexmk from this paper directory.

```sh
SOURCE_DATE_EPOCH=1797638400 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=hecke-blocks main.tex
```

The PDF was rebuilt locally and the pages inspected. The LaTeX log
had no overfull boxes or unresolved references. Proof review and
computations are internal. No independent replay, external or blind
reader review, formal verification, submission or release is claimed.
