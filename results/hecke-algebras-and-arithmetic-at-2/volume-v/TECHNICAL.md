# Hecke Algebras and Arithmetic at 2. Volume V. Tate–Shafarevich Groups and the Limits of Reconstruction · Technical companion

[Reading guide](README.md)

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

Current revision supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../TECHNICAL.md#review).

For [Chapter 8](multiplicity.tex), check the contraction formula and the criterion for equality. The [ramification problem](../../../research/arithmetic/HECKE_SHA_MULTIPLICITY.md) includes the internal exhaustive check of the small graph minima and intermediate multiplicities through degree 64. Review the realisation by primes there, including the distinction between transposition and split primes. In [Chapter 9](distribution.tex), check conditional fairness on the octic stratum. In [Chapter 12](paths.tex), check the descent to every finite subfield, including subfields generated by products of the chosen square roots. The original pairing reviews 20 and 21 remain in [Volume IV](../volume-iv/TECHNICAL.md#review).
