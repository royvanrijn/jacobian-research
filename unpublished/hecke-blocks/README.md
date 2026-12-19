# Multiplication in mod 2 Hecke blocks attached to cubic fields

[Read the partial draft](hecke-blocks.pdf) · [LaTeX source](main.tex)

One developing paper. The title, order and division into main text
and appendices are proposals. No submission, release or companion
paper is planned as a separate action here.

The current ten-page draft contains the opening comparison, the
local sign theorem with its proof, and two applications formulated
as algebraic criteria. The proofs identifying the field rows, the
family presentations and the mixed-power certificate are in the
linked research sources below. They still need to be integrated
into the article. The PDF should not yet be cited as proving those
arithmetic identifications.

## The question the paper should answer

How much of multiplication in a residual Hecke block can be recovered
from the field before computing the block? The proposed main theorem
should state both the input tests and what the tests determine.
The freeness theorem deserves its own early statement and a proof
that can be read independently. The larger result needs both halves
of the argument. Local equations give a candidate algebra. A global
constraint on its length prevents unnoticed relations.

Three possible openings lead to different papers. Opening with
signs makes the left inverse easy to appreciate, but gives little
reason to study multiplication afterwards. Opening with 153 tables
puts the cost of auditing the database before the first theorem.
The two cubic fields give a one-page question, two visible answers
and a proof target the reader can keep in mind. Use the other two
openings as independent entry points through the contents.

## Proposed reading order

| Part | Question and answer | Proof source |
|---|---|---|
| 1. Two lines or one | The two length-eight examples have the same usual numerical invariants. Write the two matrices on page one. State the field reconstruction results, freeness and the mixed product together, with exact scopes. | [Two nets of forms](../../research/arithmetic/HECKE_SLICE_PROFILES.md#two-algebras-with-hilbert-function-143) |
| 2. A lower bound inside one residual class | Prove local sign balance. Present the fixed-point argument, the free logarithmic modules and the actual retraction before using any presentation. Compare Martin's exact full-newspace dimensions with the residual projector. | [Freeness and localisation](../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) |
| 3. What the field gives | Construct the trace representation over the algebra, prove the ordinary identity integrally, then compute Kummer rows at good primes, level primes, 2 and infinity. State explicitly where there is only a surjection on cotangent spaces. | [Trace and finite-flat inputs](../../research/arithmetic/HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family) and [ordinary equations](../../research/arithmetic/HECKE_SLICE_PROFILES.md#ordinary-descent-at-2) |
| 4. Close the opening examples | Put the lower and upper bounds together at 4481 and 11321. Derive the named products and the determinant loci without a dimension measurement. This is the first complete worked reconstruction. | [Two real cubics](../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md#two-real-cubics) |
| 5. Genus characters and the class group | Pass to negative discriminants. Construct the dihedral quotient and the even twist grading. Show why the 4-rank counts the unsplit directions. Recover the elementary family, with 6167 and 3471 as examples. | [Twists, square-zero coordinates and elementary blocks](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md#the-arithmetic-calculation) |
| 6. When cubics survive | Use 5447 to explain the failure of a quadratic reconstruction. State the uniform one-cyclic-factor presentation before its proof. Bound the kernel, expose the three candidate lengths, and use the sign theorem a second time to select the largest. Show the resulting power delay at 38519. | [Higher powers and completeness](../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md) |
| 7. What multiplication detects | Return to slices as lengths of Gorenstein quotients. Prove the free-extension formula, compute the deficits for both families and explain why rational attainment requires a separate argument. Place the 153-table comparison here, including the nine prime-level exceptions to attaining the type bound. | [Quotient lengths](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md#lengths-of-quotients-under-a-free-extension) and [top ranks](../../research/arithmetic/HECKE_SLICE_PROFILES.md#the-largest-slice-rank) |
| 8. The first mixed power | End with 26855. Explain the two specified operators before stating the relation. Its proof uses the same ordinary identities. A single norm-count witness proves it survives. End on the precise open problem of recovering a whole block with two long factors. | [Mixed product and evidence](../../research/arithmetic/HECKE_MIXED_PRODUCT.md) |

Keep the proof of freeness together, even if a shorter route to an
individual example becomes available. Readers concerned only with
signs should be able to read Parts 1 and 2. Readers concerned with
reconstruction can read Parts 1–6 and 8 without the database.
Part 7 should need the statements of the presentations, independently
of how the bounds were proved.

### What belongs with this release

* Put the hypotheses, maps, proof of exactness and one worked example
  for each transition in the main text. Keep the two distinct uses
  of the auxiliary level visible. The 2-primary diamond action gives
  the character and type transfer. The Atkin–Lehner action gives the
  size of the quotient after imposing signs.
* Use appendices for the integer lattice substitutions, the explicit
  operator masks, the finite versus geometric rank example, tight
  ideal families, and the precise table provenance and conductor
  checks. The experiment ledger should distinguish predictions at
  5447 (truncation), 8759 and 38519 (full blocks), 6167 (field
  criterion) and 26855 (one product). A retrospective match at
  4481 or 11321 has a different evidentiary role.
* Put executable certificates and their exact input manifests beside
  this paper in the same versioned release. Include a short replay
  path that uses no modular symbols, and a separate path for the
  measured tables. Make clear which results rely on stored data.
  Do not count the alternative 38519 witness and the family theorem
  as two independent blind predictions.
* The integral split-order and tensor-rank observations can be a
  concluding limitation on what the invariants see. If the connection
  to the main question is too weak, keep the full argument in the
  research notes and cite it from the evidence guide. This decision
  is still open.

## Release sequence and checks

1. **Proof circulation.** Complete one integrated draft. Ask for
   separate mathematical readings of the retraction and localisation,
   the integral ordinary identity, and the two generator calculations.
   Resolve dependencies before describing the draft as ready.
2. **Evidence freeze.** Rebuild the paper and both replay paths from
   a clean copy. Pair every principal claim with its inputs and a
   human-readable explanation of what the checker proves. Preserve
   pre-computation commits. Record discrepancies and qualifications.
3. **One public edition, subject to author approval.** Release the
   article and matching evidence together. A short exposition can
   then use the two lines, the retraction, and the mixed product
   in that order. A classification of all two-factor blocks is a
   further problem, unnecessary for this edition.

## Build and verification

Run in this directory with TeX Live and latexmk.

```sh
SOURCE_DATE_EPOCH=1797638400 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=hecke-blocks main.tex
```

The PDF was built locally. The log had no overfull boxes or unresolved
references. All pages were rendered for an internal visual check.
The local proof and computation records are linked above. No blind
reader review, independent replay, external review, or formal
verification of this paper has occurred.
