# Sharp multiplicity one for K3 point counts modulo p

[Paper](k3-multiplicity-one.pdf) · [LaTeX](main.tex) · [Source archive](k3-multiplicity-one-hexagon-source.zip) · [Technical companion](VERIFICATION.md)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.11048v1) · 29 December 2026 · [Deposited files](published/)

The text is primarily AI-generated. The proposed proof awaits [independent specialist review](VERIFICATION.md#review-scope).

How often can two projective K3 surfaces over $\mathbb Q$ have the same point count modulo $p$? At each prime of good reduction for both surfaces, compare

$$
\#X(\mathbb F_p)\equiv \#Y(\mathbb F_p)\pmod p.
$$

[Theorem 1](k3-multiplicity-one.pdf#page=1) gives a sharp threshold. If the primes where the counts agree have density **greater than 39/40**, the congruence holds at every common good prime. The transcendental Galois representations of the two surfaces are then isomorphic for every prime $\ell$.

## Why 39/40 is sharp

Consider the two surfaces given by

$$
y^2=x^3-t(t^{11}+1),\qquad 2y^2=x^3-t(t^{11}+1).
$$

The counts can differ modulo $p$ only when $p$ splits completely in $\mathbb Q(\zeta_{66})$. Those primes have density $1/20$, and the quadratic twist changes the residue at half of them. At $p=67$, for example, the counts are $23$ and $46$ modulo $67$. The agreement density is exactly $39/40$.

[Section 5](k3-multiplicity-one.pdf#page=6) gives a second pair with the same density for which no quadratic twist over $\mathbb Q$ relates the representations.

## Recognizing equality

[Theorem 2](k3-multiplicity-one.pdf#page=2) computes the density for any pair. Equality at $39/40$ occurs precisely when the two surfaces share a Hodge endomorphism field $E$ of degree $20$ and the ratio of two nonzero periods, one for each surface, generates a quadratic extension of $E$. The periods come from rational two-forms and rational cycles. The criterion is independent of these choices.

[Proof and review scope](../../research/arithmetic/K3_MULTIPLICITY_ONE.md) · [Build and point counts](VERIFICATION.md) · [Publication and review record](metadata.json)
