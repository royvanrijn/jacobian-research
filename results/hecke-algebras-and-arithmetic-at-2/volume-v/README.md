# Hecke Algebras and Arithmetic at 2. Volume V. Tate–Shafarevich Groups and the Limits of Reconstruction

[Read Volume V](volume-v.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

One tower realises prescribed character groups and determines all cyclic factors above the field degree. A second tower has zero two-Selmer on every rational twist and primary exponent equal to the degree over every finite subfield.

Volume III supplies the squarefree level results. Volume IV supplies the pairings, cube reciprocity and the general calculation with two relaxed primes. Follow the [twist by 19417](../volume-iv/prime-pairings.tex) through Chapters 5–7 and 10–11. Chapter 7 ends with the auxiliary pairing used in the distribution in Chapter 9 and the construction in Chapter 10. Chapter 12 and the epilogue return to the untwisted second curve in [I.1](../volume-i/01-method/introduction.tex).

Build this volume from this directory with `python3 ../build.py --article V`.

## Contents

- [Introduction](introduction.tex)
- [1. Exact Tate–Shafarevich groups at squarefree conductor](squarefree.tex)
- [2. Elements of order four and eight](exponent-four.tex)
  - [The example of exponent eight](exponent-eight.tex)
- [3. Higher lifting at squarefree conductor](lifting.tex)
- [4. Rational Kummer images on common twists](kummer.tex)
  - [Two quartics, the Brauer obstruction and Hasse failures](surfaces.tex)
- [5. Integral arithmetic over multiquadratic fields](multiquadratic.tex)
- [6. Unbounded exponent with fixed rational groups](equal-four.tex)
- [7. Sharp exponent bounds and Galois actions](actions.tex)
  - [Regular fields and the auxiliary pairing](auxiliary.tex)
- [8. Counting the factors of maximal order](multiplicity.tex)
- [9. The distribution of exponents with fixed rational groups](distribution-start.tex)
  - [The equal-four specialisation and distribution proofs](distribution.tex)
- [10. What all proper subfields miss](subfields.tex)
- [11. Prescribing character groups and Brauer obstructions](brauer.tex)
  - [One tower for all character prescriptions and every Brauer multiplier](characters.tex)
- [12. Maximal exponent with trivial rational Selmer groups](paths.tex)
- [Series epilogue · Returning to 431](epilogue.tex)

## Proof sources

- [Rational images and the exterior-square test](../../../research/arithmetic/HECKE_SELMER_SPECTRUM.md)
- [Marked coverings and Brauer evaluations](../../../research/arithmetic/HECKE_KUMMER_VARIETIES.md)
- [Four outcomes and the counts](../../../research/arithmetic/HECKE_KUMMER_NORMS.md)

- [Exponent four at squarefree level above 431](../../../research/arithmetic/HECKE_SQUAREFREE_FOUR.md)
- [A squarefree elliptic curve with two independent classes of order eight](../../../research/arithmetic/HECKE_SQUAREFREE_EIGHT.md)
- [Testing the exponent after a squarefree raise of the 431 curves](../../../research/arithmetic/HECKE_SQUAREFREE_LIFTING.md)
- [Unbounded exponent with every rational group fixed at four](../../../research/arithmetic/HECKE_EQUAL_FOUR.md)
- [The largest exponent over a totally real multiquadratic field](../../../research/arithmetic/HECKE_SHA_EXPONENT.md)
- [Two full fields above the same proper-subfield diagram](../../../research/arithmetic/HECKE_PROPER_SUBFIELDS.md)
- [Conditional distributions and the sharp exponent](../../../research/arithmetic/HECKE_EQUAL_FOUR_LAW.md)
- [Simultaneous Selmer dimensions and all finite products](../../../research/arithmetic/HECKE_SELMER_SPECTRUM.md)
- [One genus-one curve and two towers](../../../research/arithmetic/HECKE_BRAUER_TOWER.md)
- [Paired primes and elementary divisors in degree eight](../../../research/arithmetic/HECKE_PAIRED_PATHS.md)
- [Multiplicity and the cost of ramification](../../../research/arithmetic/HECKE_SHA_MULTIPLICITY.md)

## Computations

[Computational index](../computations-index.pdf) · [Replay package](../computations.zip) · [References](bibliography.tex)

## Review

For [Chapter 4](kummer.tex) check the local coboundary lift at split ramified primes, where the fixed-point-free comparison alone would be insufficient. Check the use of G on one common exterior square. The stable radical gives a corank. Identifying rational images uses the cited October low-corank converse preprint.

For the [surface calculation](surfaces.tex) check that evaluation can be matched before imposing odd dimensions. The cross class and the negative answers do not need the converse. Check the local choices at 431, the symbol at 239, the exceptional prime five and the two distinct prime means in the squarefree count. Commands 139–140 verify the marking and coefficient, local table inputs and residue tests. Among 148 eligible positive squarefree parameters through 3000, the direct comparison has 147 cases, including 78 negative signs. At 1969 the ambient binary Selmer group is larger and the rank bounds do not isolate the marked pairing. The script checks the different output there separately.

For [higher lifting](lifting.tex) distinguish vanishing of the Brauer class from the construction of a primitive by norm equations. The [change of field](multiquadratic.tex) uses (CU1)–(CU8) of IV, Chapter 6. Formula (CU6) specifies the rational groups at finite first failure. The integral character subgroups are needed to obtain (CU9).

For the fixed quartic, the constant prescription in [Chapter 11](characters.tex) identifies the restriction of its class in the trivial summand. The [explicit seed](brauer.tex) remains necessary to prescribe the first two fields.

For the [prescribed tower](characters.tex), apply [simultaneous retention](../volume-iii/retention.tex) with zero retained space and check independence on fresh inertia coordinates. The [successive prime argument in Chapter 4](kummer.tex) retains extra local tests on every remaining prime after differencing. Only the successive-prime portions of IV, G and H enter. Test the restriction of a specified Brauer class in its own summand when a different character has larger exponent.

**Internal check of the [zero-Selmer tower](paths.tex).** The modulus \(8\prod_{\ell\mid N_E,\ \ell\ne2}\ell\) includes the sign character even when it ramifies at two. Pair products are squares at the old bad places. Fresh ramification keeps the sign field out of the tower. [Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9) permits arbitrary evaluations of the independent old classes at a transposition with the abelian action fixed.

Each signed restriction is injective, so each adjoint trace is onto. In (D3) a pair first occurring at step \(k\) contributes \(2^k\) local binary coordinates at each of \(2^{r-k}\) nodes. In (D4) the middle variety is the Weil restriction. The two local summands are ordered by the characters, as in [Morgan–Smith, (6.4)–(6.5)](https://arxiv.org/pdf/2103.08530v3#page=42). The same functional acts on both inverse matrices. For any nonzero character space a shortest spanning interval forces one surviving entry in the second graph. In the archived test through six pairs this entry criterion succeeds on all 2,824 nonzero subspaces in dimension six. The path alone fails on 393. The arbitrary-dimensional conclusion uses the interval argument.

For the [explicit fields](subfields.tex) sharing \(\mathbb Q(\sqrt{145})\), [the trace calculation](../../../research/arithmetic/hecke-slice-profiles/replay/check_trace_pairings.py) tests five quadratic and two biquadratic pairings. The separate proper-subfield check evaluates formal modules in ranks two through five. The Brauer calculation verifies the quartic and all 31 nonempty products through degree 32. The paired-prime calculation verifies four sextic readings, both graph families through six pairs and the finite doubling calculation on 2825 subspaces. The distribution calculation tests Smith forms and tensor identities on finite inputs. The prime selections, the order of limits in the exponent law and the infinite tower arguments require mathematical review.

Current revision supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

For [Chapter 8](multiplicity.tex), check the contraction formula and the criterion for equality. The [ramification problem](../../../research/arithmetic/HECKE_SHA_MULTIPLICITY.md) includes the internal exhaustive check of the small graph minima and intermediate multiplicities through degree 64. Review the realisation by primes there, including the distinction between transposition and split primes. In [Chapter 9](distribution.tex), check conditional fairness on the octic stratum. In [Chapter 12](paths.tex), check the descent to every finite subfield, including subfields generated by products of the chosen square roots. The original pairing reviews 20 and 21 remain in [Volume IV](../volume-iv/README.md#review).
