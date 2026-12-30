# Greenberg's conjectures at two in families of cubic fields

[Read the paper](paper.pdf) · [LaTeX source](main.tex) · [Edition and review record](metadata.json)

Theorem 1 gives generalized Greenberg at two in lower density at
least \(3/4\) for totally real cubics and \(1/2\) for complex cubics.
Corollary 1.1 gives **both classical and generalized Greenberg** in
lower density at least \(3/4\) among totally real cubics. These are
limits inferior by absolute discriminant, overall and for each fixed
dyadic algebra, also with squarefree odd part imposed.

The test uses ordinary class groups in the totally real case and narrow
class groups in the complex case. It suffices to check generation modulo
squares by the dyadic primes at layer one, or layer two for
\(\mathbb Q_2\times\mathbb Q_2(\sqrt2)\). Theorem 2 gives the fieldwise
implication. In the totally real case the conclusions concern ordinary
class modules. For complex cubics both real-place conventions work.

## Where the unit rank enters

Theorem 1 and Theorem 2 do not use the recent Leopoldt result. At one
or two dyadic primes the ordinary cyclotomic module is finite on the
tested subfamily. These cases alone give \(19/28\) among all totally
real cubics. At complete splitting Theorem 2 gives \(\mu=0,\lambda=2-r\)
with \(r\) the rank of the diagonal unit logarithms. Only Corollary 1.1
uses [OpenAI, Theorem 1.2(i), §2.3](../../research/arithmetic/sources/openai-leopoldt-gross-kuzmin-0a7d702ba75d.pdf)
to take \(r=2\) for split totally real cubics. The PDF dated December 8
is pinned at openai/math commit 0a7d702ba75d in the December 11 release.

[Sutherland's report](https://math.mit.edu/~drew/leopoldt/) records
successful checks of the PadicLogarithms challenge at that commit.
Its leopoldt statement gives the rank of the matrix on fundamental
units indexed by embeddings into the completed algebraic closure.
At complete splitting these rows are the three dyadic coordinates
after scalar extension. The report distinguishes checking challenge
files from interpreting the paper. We did not rerun Lean, and these
checks do not cover the cubic density argument.

## Passing to finite layers

The [inheritance theorem and cubic application](../../research/arithmetic/GREENBERG_DECOMPOSITION.md#what-follows-for-cubic-fields)
apply the same lower bounds to bases for which generalized Greenberg
holds throughout every finite chain of layers, forming the full tower
again at each step. This argument uses the logarithm theorem.
For complex cubics the [first passage to all finite layers](../../research/arithmetic/GREENBERG_CUBIC_PROPAGATION.md)
also has a proof independent of it. Inheritance works at any prime
once the starting field satisfies generalized Greenberg there.
The density estimates in this paper are at two.

## Application to division fields

In the [height theorem](../../research/arithmetic/HECKE_GREENBERG_HEIGHT.md#a-height-count-for-residual-fields),
equation (7) is the complex case of (1) of this paper with \(K_m=LF_m\).
The three dyadic completions are rational. Applying Theorem 2 to each
field therefore gives \(\mu=0,\lambda=1\) for the ordinary class module
and pseudo-nullity over the compositum of all \(\mathbb Z_2\)-extensions
for the same \(\gg X^{5/6}\) distinct fields realized below curve height
\(X\). These invariants concern ideal classes. The classical elliptic
Selmer height question remains separate.

Theorem 1 counts fields directly. For complex cubics with complete
splitting and squarefree discriminant, the lower limit of the simultaneous count divided by the
discriminant bound is at least \(1/(72\zeta(2))\). This imposes no
realization by an elliptic curve in a given height range. No exact
density or general vanishing of the upstairs module is asserted.

## Proof inputs and review

The field count uses [Bhargava, Theorem 1.3, §4.3 and (49)](../../research/arithmetic/sources/bhargava-geometric-sieve-1402.0031v1.pdf).
The odd local conditions allow all discriminant exponents at most one
for large primes. The dyadic cutoff is rescaled separately for each
quartic algebra. The [class field theory](../../research/arithmetic/sources/milne-cft403.pdf)
and [unit theorem](../../research/arithmetic/sources/milne-ant308.pdf)
references are identified in the paper. Jaulent's logarithmic criterion,
Yanagisawa's odd-prime criteria and Klagsbrun's base class-group means
are comparisons. The first moments in Proposition 5 count nonidentity
characters over non-Galois cubics only. Cyclic fields are negligible
in the denominator of the density statement. No estimate for their
character sum is used.

Build from this directory with TeX Live and latexmk 4.83.

~~~sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

This is an unpublished draft. The proof uses no computational premise.
The review record lists the remaining independent checks.
