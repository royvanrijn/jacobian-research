# Prescribing Two-Primary Tate–Shafarevich Groups with One Varying Prime

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.12593v1) · 30 December 2026 · [Deposited files](published/)

[Paper](paper.pdf) · [LaTeX](main.tex) · [Source and supplement](source.zip) · [Literature](LITERATURE.md) · [Reproduction](REPRODUCE.md)

The local source bundle includes the computational supplement. Hexagon’s [public source](published/source.zip) contains only the matching `main.tex`.

The paper studies quadratic twists of the elliptic curve with coefficients [1, −1, 1, −9, −8] and discriminant −431. All prime factors are transpositions in its two-division field. The only parameter that varies after the preparation is one common rational prime.

| Question | Result and boundary |
|---|---|
| Can several complete groups be prescribed at once? | Theorems 1.1 and 4.1 give every assignment of pairs of cyclic factors up to a fixed height H. The preparation uses 2H−1 auxiliary fixed primes. Each assignment occurs with positive upper prime density. The approximation to the full history law is along common cutoffs and the choices may depend on the tolerance. |
| Can the first pairing bits obey prescribed parity checks? | [Theorem 3.2](paper.pdf#page=7) realizes every binary affine code without constant coordinates. A single prime gives a uniform word, with no reference subtraction after preparation. In the example, changing one auxiliary prime switches the parity of the first three bits. A one gives rank zero and group (ℤ/2ℤ)². A zero gives a lift to four-Selmer and leaves later pairings undetermined. |
| What if only four prime factors are allowed? | Theorem 6.1 bounds the exceptions by one per first-pairing type for each starting nonedge. At least two of the three choices 73, 181, 193 with the starting pair 13, 137 have infinitely many groups (ℤ/4ℤ)². |
| What about a particular third prime? | Theorem 7.1 gives an unconditional relative sign formula. Theorem 8.1 assumes the short character sum conjecture C₁₇₂₈ for relative density 1/4 at the second stop. Theorem 8.2 gives an unconditional alternative involving many large character sums. |

Infinitude at the second stop for 13, 137, 181 remains open here. The paper does not establish a geometric law at all heights for this triple, a natural density at arbitrary prepared height, or unbounded exponents for any one sequence with all other factors fixed.

## Provenance and proof review

* Sections 2–5 develop the [simultaneous construction](../../research/arithmetic/HECKE_SHA_PROGRAMMING.md). The base descent uses the cubic calculation in [the prime comparison](../../research/arithmetic/HECKE_PRIME_PAIRING.md). The algebraic proof recovers the group from successive alternating forms without the analytic valuation identity. Checked the local roles of 2 and 431, the residual action, the invariant-vector argument after restriction, the orthogonal lift test, the Fourier expansion on formal histories and the order of the two limits.
* Section 3.3 connects [Universal Binary Codes in One Modular Form](../universal-binary-codes/) with the dependent case of Theorem 3.1. On an existing pool the exterior products have exactly the column relations, so subtracting one reference word in the same refined row suffices. For raw bits, (3.4) compares the insertion of the same auxiliary prime before and after the other twists. Checked local vanishing at the new primes, the split lift, the unramified quadratic extension at two, the dimension of the surviving plane and the shift for each row. Neither argument uses the valuation formula in §9.
* Section 6 develops the [comparison between third primes](../../research/arithmetic/HECKE_FIXED_FOUR.md). The two observed entries remove the moving kernel direction on an edge. Only products in a connected component are balanced. This is the reason no specific exceptional prime can be excluded by that calculation.
* Sections 7–8 develop the [individual sign calculation](../../research/arithmetic/HECKE_FOUR_SPIN.md). Checked the normalized markings, the local repair, its two cancelling terms, the reversal at conjugate inertia and the direction count. The appendix adapts the author's [directed-relation argument](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/spin.tex). The fixed-divisor tail and the two multiplicity estimates are included. The bilinear estimate alone gives no individual quarter law.
* Section 9 uses the normalization of [Universal Binary Codes in One Modular Form](../universal-binary-codes/). The supplementary comparison (9.2) is required to interpret the higher columns arithmetically. It is not an input to Theorems 1.1–8.2. The two manuscripts have separate scopes. [Literature review](LITERATURE.md) records the primary references and differences of hypotheses. There is no priority claim.

## Computation and build

The reference runs on 30 December used the [documented toolchain and bounds](REPRODUCE.md). PARI/GP two-descent and SageMath with exact C++ ternary counts agreed on the ordered list of 567 primes and all first pairing bits, with 279 nonzero. The coefficient column for valuation four has 160 entries. Sixteen coefficients vanish. The finite permutation, inertia, two-entry and simultaneous-example tests were also replayed. The scripts in the archive have the same bytes as the replayed versions. No numerical evaluation of the degree-96 spin at the full set of primes is claimed.

The [finite model](bridge.py) of §3.3 checked 50,784 pairs of rows and alternating forms in dimensions two through four, including a repeated column. The [GP descent](bridge.gp) verified 38 pair dimensions and the 16 twists in the parity example. These tests check the construction and examples. The density assertion uses the proof in §3.

The source archive rebuilt the 33-page PDF byte for byte with no missing references or layout warnings. All pages were rendered for visual inspection, including the parity example, displayed cochains, numerical tables and bibliography. The final hashes are in [metadata.json](metadata.json).

## Blind reading and remaining review

A fresh isolated Codex reader received only the first compiled PDF, SHA-256 0be6e4f66846647ccb5e66c1108fbaba5b04744ab2552c8cf49ebe1db4fac6ac, with the five blind-reading questions. It had no research history or accompanying explanation. This was an internal communication test.

1. The reader identified the uniform choice of fixed primes for all simultaneous assignments, the exceptional-set bound and the individual sign formula.
2. The reader traced the mechanism from isolated edges through the radicals and the isogeny to Frobenius translations.
3. The reader located the hardest step in Lemma 5.1 and §5.3, where weights convert signed cancellation into a mean absolute error. The second point of difficulty was the local calculation (7.6)–(7.8).
4. The reader distinguished height dependence, upper density, the possible exception at 181 and the conditional quarter law.
5. The PDF alone did not allow the reader to inspect the two Morgan–Smith references, rerun the supplement or assess priority relative to the author's other work. It also exposed a broken sentence in the primitive calculation and two copy errors in §§6 and 8.1.

The revision repaired all three passages, expanded the cup and local lift calculations and displayed the cancellation of the repair explicitly. The affected text and pages were rechecked. The references and supplement were reviewed separately as described above.

A second isolated Codex reader received only the expanded PDF, SHA-256 434560d9ab49693982bcbd3c2492d41d741bd37ea07141d357289f82b9c9d61c, with the blind-reading questions. It identified the common preparation, the passage through successive radicals, the weighted descent in §5 and the distinction between the first and later laws. It traced the local comparison and the auxiliary changes in (3.4). The reader flagged the scope of the constant-coordinate obstruction, reuse of twists, conjugation of the weights and bibliographic locators. It could not verify the cited comparisons or computations from the PDF alone.

The revision limits the obstruction to planes under Theorem 3.1, explains repetitions and the local argument, and states explicitly that the weights in (5.4) may be complex. The product already conjugated the second factor. References [2] and [13] now have identifiers. Reference [14] is the companion manuscript linked above, with section locators. The revised pages were checked internally without a further blind reading.

External human review, independent replay and formal verification remain open. Specialist review should focus on the comparison over auxiliary fields, the quantifiers in Lemma 5.1, the normalized ray classes and local signs in §7, and the short-factor sieve in Appendix A.
