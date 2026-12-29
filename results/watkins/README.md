# Modular degree and two-Selmer groups

[Paper](watkins.pdf) · [LaTeX](main.tex) · [Source archive](watkins-hexagon-source.zip) · [Technical companion](VERIFICATION.md)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.11038v1) · 29 December 2026 · [Deposited files](published/)

The text is primarily AI-generated. The proposed proof awaits human verification. [Questions for independent review](VERIFICATION.md#questions-for-independent-review) identify specific steps to check.

Watkins conjectured that every independent rational point of infinite order contributes a factor of two to the modular degree. This paper proposes a stronger bound. Each independent element of order two in the Tate–Shafarevich group contributes another factor of two, even when the curve has rank zero.

For an elliptic curve $E/\mathbb Q$ of conductor $N$, let $m_E$ be the least degree of a nonconstant map $X_0(N)\to E$ defined over $\mathbb Q$. [Corollary 1.2](watkins.pdf#page=2) states

$$
v_2(m_E)\ \ge\ \operatorname{rank} E(\mathbb Q)
+\dim_{\mathbb F_2}\mathrm{Ш}(E/\mathbb Q)[2].
$$

The right side equals the dimension of the two-Selmer group minus the dimension of the rational two-torsion. This description uses the Kummer sequence and requires no finiteness assumption on the full Tate–Shafarevich group. The target curve matters because an even-degree isogeny can change this difference.

## Two routes to the bound

**Without rational two-torsion**, the three nonzero points of order two form a single Galois orbit. The argument constructs an integral functional on the Hecke algebra and uses it to bound the denominator of the projector onto the elliptic factor. A weight-zero differential supplies the functional even when the local resolution extends beyond the expected degree.

**With rational two-torsion**, [Theorem 14.3](watkins.pdf#page=109) uses two-isogeny descent and quadratic twists. The difficult case arises when the cusp $0$ has nonzero image under the parametrization sending $\infty$ to the origin. [Section 14.7](watkins.pdf#page=114) treats the surviving translation using real fixed points, a quadratic trace and specialization of a point of order four.

## Comparison with Patrick Allen

[Allen’s Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf#page=2) applies when $2\parallel N$, rational two-torsion vanishes and the minimal discriminant has odd valuation at every multiplicative prime. On this family the sharper estimate in Theorem 1.1 recovers Allen’s exponent exactly. It is the two-Selmer dimension plus $\omega(N)-1$, where $\omega(N)$ counts the distinct prime divisors of $N$.

## Numerical comparison

Section 15 compares the bound on all 199,530 curves of conductor below 30,000 in Cremona’s first three data blocks. The data give 490 equalities and no failures. Of the equalities, 384 occur without rational two-torsion and 106 with it. The comparison includes 725 curves matched against LMFDB records.

[Tables and programs](verification/) · [Proof dependencies](VERIFICATION.md#theorem-obligations) · [Auxiliary Lean results](lean/Watkins.lean) · [Related Hecke monograph](../hecke-algebras-and-arithmetic-at-2/)
