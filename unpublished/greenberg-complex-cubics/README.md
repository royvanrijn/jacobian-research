# Greenberg's conjectures in cubic families and inheritance in multiple ℤₚ-extensions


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

## Where the unit rank enters the density proof

Theorem 1 and Theorem 2 do not use the recent Leopoldt result. At one
or two dyadic primes the ordinary cyclotomic module is finite on the
tested subfamily. These cases alone give \(19/28\) among all totally
real cubics. At complete splitting Theorem 2 gives \(\mu=0,\lambda=2-r\)
with \(r\) the rank of the diagonal unit logarithms. In the density proof Corollary 1.1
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

Theorem 6 proves the [decomposition criterion](../../research/arithmetic/GREENBERG_DECOMPOSITION.md)
at any prime \(p\) using OpenAI's Theorem 1.1 and Corollary 2.3.
Every decomposition group above \(p\) in the compositum of all
\(\mathbb Z_p\)-extensions has rank at least two exactly when the
field has a complex place. In (8) the row for a rational completion
is deleted before specialization. Its surviving complex partner
recovers the missing archimedean value of the uniformizer column.
Corollary 6.1 gives exact ranks for CM fields and for doubly transitive
actions on embeddings.

Theorem 7 assumes generalized Greenberg at the starting field for
the chosen prime. At each finite layer it gives pseudo-nullity for
every multiple extension containing the old full tower, in particular
for the new full tower. Lemma 8 uses the stabilizers of the relative
inertia groups. Section 6.1 explains how a quotient can lose a direction.
Corollary 7.1 counts **cubic bases at two** for which every finite
chain works. It gives no density for the resulting higher degree fields
or for other primes.

Proposition 9 gives a [separate proof for complex cubics](../../research/arithmetic/GREENBERG_CUBIC_PROPAGATION.md)
at any prime, assuming the starting conjecture there. It avoids logarithmic
independence for the first passage to all finite layers. General iteration
uses Theorem 7. Section 1.3 compares Marshall's inheritance theorem,
Kleine's account of Minardi's criterion and Yanagisawa's work on
restricted ramification.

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

## Reproduction and internal reading

Build in this directory with TeX Live 2023 and latexmk 4.83.

~~~sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

A clean build using only the source reproduced all 16 pages byte for
byte. The log had no unresolved references or box warnings and all
pages were inspected. We compared the logarithm specialization with
Theorem 1.1, Lemma 2.1 and Corollary 2.3 in the pinned preprint and
the inheritance hypotheses with Marshall, Theorem 6, Kleine, Lemma 2.2
and Remark 4.2(1), and Yanagisawa v2, Proposition 8.17.

An internal AI reader received a PDF copy (SHA-256
`9642050dae1ca350bba1c892d987b632d18574661b57e64a3acc6750e4043807`)
and the five reading questions. The reader recovered the density and
inheritance arguments, including the rank calculation after deleting
rows. Theorem 1 now repeats the fieldwise condition (1) before the module
conclusions. The abstract makes the reliance of general inheritance on
the logarithm theorem explicit, Corollary 7.1 repeats that dependence
and the bibliography prints the preprint revision alongside its link.

A fresh internal AI reader used only the text of the final PDF (SHA-256
`f8dc8af607bb1674ca02d5121d59ef1f39eafc99b72530f0693e522ab3452f2b`) for the five questions. The reader recovered
the proportions, all-prime criterion and scope of inheritance, explaining
the quadratic descent, quartic cutoff and stabilizer argument. The
hardest points identified were the exceptional dyadic case on pages 6–7
and the extra decomposition direction in (8) on pages 10–12. The reader
distinguished lower bounds from exact densities and recognized the
separate complex cubic result and the classical bound of 19/28 without
the logarithm input. Neither the logarithm theorem nor Bhargava's count
could be verified from the article alone.

Both readings used fresh sessions without prior mathematical discussion
or file inspection beyond the supplied PDF. Repository instructions
were visible, so a fully isolated blind test remains open. This is an
unpublished draft. External specialist review, independent replay and
formal verification of the paper remain open.
