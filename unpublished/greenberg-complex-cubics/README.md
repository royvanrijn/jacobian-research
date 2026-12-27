# Greenberg's generalized conjecture at two for a positive proportion of complex cubic fields

[Read the paper](paper.pdf) · [LaTeX source](main.tex) · [Edition and review record](metadata.json)

Theorem 1 gives lower density at least \(1/2\) by absolute discriminant,
both overall and at every fixed dyadic algebra, optionally with squarefree
odd discriminant part. Theorem 2 gives the fieldwise implication. When two
splits completely, the characteristic ideal downstairs is \((\gamma-1)\)
and the coinvariants upstairs are exactly the finite torsion downstairs.
For all other dyadic algebras the cyclotomic module is finite.

## Application to division fields

In the [height theorem](../../research/arithmetic/HECKE_GREENBERG_HEIGHT.md#a-height-count-for-residual-fields),
equation (7) is exactly (1) of this paper with \(K_m=LF_m\).
The three dyadic completions are rational. Applying Theorem 2 to each
field therefore gives \(\mu=0,\lambda=1\) for the ordinary class module
and pseudo-nullity over the compositum of all \(\mathbb Z_2\)-extensions
for the same \(\gg X^{5/6}\) distinct fields realized below curve height
\(X\). These invariants concern ideal classes. The classical elliptic
Selmer height question remains separate.

Theorem 1 counts fields directly. With complete splitting and squarefree
discriminant, the lower limit of the simultaneous count divided by the
discriminant bound is at least \(1/(72\zeta(2))\). This imposes no
realization by an elliptic curve in a given height range. No exact
density or general vanishing of the upstairs module is asserted.

## Proof inputs and review

The field count uses [Bhargava, Theorem 1.3, §4.3 and (49)](../../research/arithmetic/sources/bhargava-geometric-sieve-1402.0031v1.pdf).
The odd local conditions allow all discriminant exponents at most one
for large primes. The dyadic cutoff is rescaled separately for each
quartic algebra. The [class field theory](../../research/arithmetic/sources/milne-cft403.pdf)
and [unit theorem](../../research/arithmetic/sources/milne-ant308.pdf)
references are identified in the paper. Yanagisawa and Klagsbrun provide
comparisons. Neither an odd-prime criterion nor the base class-group
mean supplies the asserted dyadic tower result.

Build from this directory with TeX Live and latexmk 4.83.

~~~sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

This is an unpublished draft. The proof uses no computational premise.
The review record lists the remaining independent checks.
