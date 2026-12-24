# Hecke Algebras and Arithmetic at 2. Volume II. Integral Geometry and Modular Quotients

[Read Volume II](volume-ii.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Connected lines detect the Manin index at 431. At level 1077931 a common Hecke order acts on three lattices with residual multiplicities 2, 8 and 18.

Start with the third nonzero two-torsion point on each elliptic curve at 431. Their sum has a cyclotomic half in the Jacobian and none in the kernel. The missing differential is detected by the congruence between the first two Fourier coefficients. Chapters 3–6 follow the raised packet through three lattices. The six directed minima concern the contribution of the chosen maximal ideal to the degree valuation.

Papers 1 and 2 of Volume I supply the local equations, the sign lattices and the scalar raising theorem.

## Contents

- [Introduction](introduction.tex)
- [1. Connected lines and four-torsion](connected.tex)
- [2. The Manin index](quotients.tex)
  - [A bound from other forms with the same signs](sign-bound.tex)
- [3. Optimal quotients and their embedded duals](polarisation.tex)
- [4. Integral Jacquet–Langlands correspondence](transfer.tex)
- [5. Component groups and polarisations](components.tex)
- [6. Minimal isogenies and their kernels](isogenies.tex)
- [P4 · The connected lattice and the Manin index](P4.tex)

## Proof sources

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Scalar primes and the type of the simultaneous new quotient](../../../research/arithmetic/HECKE_SCALAR_RAISES.md)
- [Three integral lattices in one Jacquet–Langlands packet](../../../research/arithmetic/HECKE_INTEGRAL_JL.md)
- [Minimum Jacquet–Langlands isogenies at two](../../../research/arithmetic/HECKE_JL_MINIMA.md)

Build this volume from this directory with `python3 ../build.py --article II`.

## Computations

[Computational index](../computations-index.pdf) · [Replay package](../computations.zip) · [References](bibliography.tex)

## Review

The dual in the [polarisation sequence](polarisation.tex) carries the Tate twist \((1)\). This is separate from the equation label (S1). The [component calculation](components.tex) distinguishes the integral comparison from the numerical check on the example.

[Release scope](../README.md#release-scope) · Internal mathematical review in progress.

Current revision supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

### Findings on this edition

For the projection argument, Česnavičius, Proposition 3.15 bounds the étale quotient length from above. Subtracting from the common rank gives the required lower bound on the rank modulo two. In P4, Abbes–Ullmo, Appendix A, pp. 280–285 supplies connected full faithfulness and the multiplicative comparison. The twisted connecting cocycle has two-torsion values, so multiplying by the cyclotomic sign preserves its class. Česnavičius, Corollary 3.12 applies to both Lie cokernels over \(\mathbb Q_2\). At levels divisible by two exactly once, Lemma 5.4 applies on the orbit. The marked calculation at 431 uses the two optimal elliptic maps in addition to the connected lines. Item 05 records the point and the inputs.

The 1319 replay returned splitting lengths 33 and 70 and primary ranks 2 and 8. The two component calculations give lengths 155 and 156. The polarisation has length 622. The six directed minima and the two distinct kernel lists for the arrow from the optimal quotient to the Shimura Jacobian agree with the computation. Each of the latter lists has weighted sum 151. The degree valuation on that summand is 302. The raised packet computations use the integral transfer and lattice identifications listed under Further checks.

### Proof checklist

- [x] **05. Audit the four-torsion criterion and recover the marked input at 431.**
  For the [four-torsion criterion](quotients.tex), check full faithfulness on connected finite flat groups and the dual Bockstein in [P4](P4.tex). Identify the marked quotient or dual inclusion used by the inertia test. Compute the [marked torsion at 431](../../../research/arithmetic/HECKE_PRIME_DEPTH.md#a-four-torsion-test-for-the-manin-index) from [halves](connected.tex) independently of the [integral lattice calculation](../volume-i/01-method/integral-data.tex).
  **Internal check.** Over an unramified base the connected full-faithfulness result of Abbes–Ullmo, p. 280, applies to the morphism from \(\mu_2\). The dual connecting class has the stated sign and kernel. The two half calculations in §1.1 select \(P_1^{(0)}\) and \(P_2^{(1)}\). For the degree-24 quotient, P4.b uses the dual inclusions of the two optimal elliptic curves and Česnavičius, Lemma 2.10. The two copies of \(P_3\) induce the same nonzero functional on the connected line modulo the maximal ideal. Their sum has a cyclotomic half in the Jacobian and none in the kernel. This gives rank one on the binary block without using the projection lengths. It does not construct the full division field of the Jacobian.
- [x] **17. Verify the connected lattice, multiplier ring and the index at 1319.**
  In [P4.1–3 and P4.g](P4.tex), check connected saturation, the socle argument for two generators and completion of the endomorphism order. At 1319 verify the integral path basis, the projected lattice modulo four, the local order and both coefficient conditions. Recover the splitting lengths 33 on the order and 70 on cohomology, with primary ranks 2 and 8 respectively. The three larger residue degrees tested for the one-line obstruction leave the unbounded-degree rank test and the realisation of the P4.6 model on a single orbit to investigate. Check the [bound from the other forms](sign-bound.tex) before drawing conclusions about index eight.
  **Internal check.** In P4.b–c the saturated connected lattice gives the dual quotient. The socle inequality forces the two coordinates to generate for multiplicity at most two. A scalar preserving the projected Tate lattice extends through completion by divisibility on torsion. In P4.g the path evaluations have rank 221 modulo two. The lift test modulo four gives a kernel of dimension 41. At the two quadratic lifts the derivative has valuation one and the error has valuation at least three. The projected order has radical generated modulo two by \(T_2-1\) and \(T_3(T_2-1)\) over the binary field, giving both coefficient conditions. The local loss \(4-2\) accounts for the global \(70/2-33\). The sign bound counts the matching old directions as well. The three larger residue-degree examples and the local model do not establish an unbounded family.
- [x] **23. Check both projectors and the semistable Manin index argument.**
  In [the twists at 431 and the family at \(8623q\)](quotients.tex), verify the direction of the quotient inequality in Česnavičius, Proposition 3.15, and identify the dual lattice after projection. Distinguish the twist projector's scalar denominator from the inertia generator used for the new sign. The modular-symbol exponents \((1,1,3,3)\) at 431 and \((2,2,4,4)\) at 3879 do not directly measure the Néron lattice. Check saturation for the new sign, the divided ordinary identity over the rank-three order and that the two surviving embeddings belong to one rational orbit. The argument counts only the specified block at two.
  **Internal check.** In [Česnavičius, Proposition 3.15 and (3.16.2)](https://arxiv.org/pdf/1703.02951v3#page=14), the étale quotient length is at most the de Rham length. The resulting lower bound on the binary rank attains the rational rank, giving saturation. Self-adjointness gives \((PH)^\vee=H\cap PH^0=aPH\). The determinant terms cancel twice against once. The generators are \(2^tP\) for twists and \(b_q(1+\sigma U_q)\) for a new sign by I.2. The archived replay reproduced the exponents at 431 and 3879 and the seed data at 8623. The length comparison, using [Proposition 5.8](https://arxiv.org/pdf/1703.02951v3#page=20), gives the Néron contribution. In the rank-three order the augmentation gives \(\mathfrak m^2\subseteq2\mathfrak m\). Dividing the ordered identity by four gives \(\beta^3=1\), and the spanning calculation makes the residual quadratic factor a field. Its lift accounts for two embeddings of one orbit. This proves a contribution of one at the specified maximal ideal and leaves other blocks of the semistable family uncounted.

### Further checks

Audit the [integral transfer](transfer.tex), [component corrections](components.tex), [polarisations](polarisation.tex) and [six directed minima](isogenies.tex) separately.
