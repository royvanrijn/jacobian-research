# Square-full sums, additive triples and the truncated Vojta conjecture

[Paper](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) · [Review record](verification.json)

For an ordered positive square-full triple \(a_1+a_2=a_3\le X\), write
\(a_i=x_i^2y_i^3\) with \(y_i\) squarefree. Let \(P\) impose primitive
entries, \(Q\) primitive roots \(x_i\), and \(A\) no gcd condition.

## Unconditional results

[Theorem 1.3](paper.pdf#page=2) gives the conic main terms
\(c_{\mathrm{BVV}}\sqrt X\) and \(C\sqrt X\) for \(P\) and \(Q\)
restricted to \(\max y_i\le X^v\), \(0<v<1/6\), with saving
\(\min(v/2,1/2-3v)\) up to \(\varepsilon\). The saving equals
\(1/14\) at \(v=1/7\). In particular
\[
 Q(X)\ge(C-o(1))\sqrt X,\qquad
 A(X)\ge(C/2)\sqrt X\log X-O(\sqrt X).
\]
Section 4 establishes the densities and a summable bound. Lemma 5.1
and [Appendix A](paper.pdf#page=15) give the uniform error
\(O_\varepsilon((4d_1d_2d_3)^\varepsilon U^{1/4}\log(2+U))\).
A divisor sum imposes the content on lattices of parameters.
Dividing by the modulus on each lattice before reducing the height
form removes the need to bound the initial rational point.
The inversion (8) on page 8 keeps all common divisors supported on
the cube factors. The inversion on p. 209 of [Browning and Van Valckenborgh](https://doi.org/10.1080/10586458.2011.605733)
keeps only the term with common divisor one. This changes some leading
terms. Their Theorem 1.2 still follows by positivity and the identification
of (2–2) in Section 4.2. Identity (11) on page 12 restores common squares.
Both identities hold without any conjectural input. [Lemma 5.2](paper.pdf#page=10)
classifies least square-full representatives and their multipliers
unconditionally.

## Lean proof of the pointwise theorem

The [Lean project](../../research/arithmetic/formal/square-full/README.md)
builds the joint radical bound from the pinned OpenAI sources, specializes it
to rational triples and proves the upper bound in Erdős 943 and its
bounded-difference analogue without a conjectural parameter.
The [Formal Conjectures proof](../../research/arithmetic/formal/square-full/SquareFull/Erdos943.lean)
uses Google DeepMind's definitions and accounts for the two possible
representations with a zero summand. The project also proves
the large-cube tail at integer heights, identity (11), the finite bounds
for the gcd law and the exact fixed-conic decompositions.
The conic estimates and limiting formulas still require
the written arguments. The PDF retains its stated hypotheses.

## Conditional results

- [Theorem 1.1](paper.pdf#page=1) assumes the product case of truncated
  Vojta in (1), specialized from Vojta [10]. In dimension \(m\ge2\) it gives
  \(R_\pm(N;X)\ll_{m,\varepsilon}X^\varepsilon\operatorname{rad}(N)^{2/m}\).
  Assuming every dimension gives the upper bound in Erdős problem 943
  and the analogous estimate for bounded differences. Reference [7]
  appears only in a remark about a claimed proof.
- [Lemma 2.1](paper.pdf#page=4) counts primitive additive triples
  sharing a radical divisor over all heights. The [Fermat and Mordell
  applications](../../research/arithmetic/ERDOS_943_TRUNCATED_VOJTA.md#generalized-fermat-equations-and-mordell-curves)
  under the seven-dimensional hypothesis are separate.
- [Theorem 1.2](paper.pdf#page=2) assumes a power saving for \(Q\) with
  \(\max y_i>X^v\) for some \(0<v<1/6\). It gives the full asymptotics,
  the coefficient of \(\sqrt X\) in the two-term formula for \(A\), and
  the joint law of the normalized logarithm of the gcd and the cube
  factors. The error \(O(1/\log X)\) is sharp and uniform over all
  thresholds and sets of vectors. Whether the second coefficient
  vanishes is open.
- [Theorem 5.4](paper.pdf#page=11) deduces \(\mathrm T(1/7,1/22)\)
  from \(\mathrm V_4\). According to the median cube factor, use
  the radical of its entry or the product of the other two cube
  factors. This bounds the large-product range for least representatives.
  Restoring primitive-root multiples gives savings of \(1/22\) for
  \(P,Q\) and \(1/24\) for \(A\). [Section 6.3](paper.pdf#page=13)
  also counts distinct ratios and gives the square-gcd proportion.
- [Corollary 5.5](paper.pdf#page=11) reduces the three-factor case to
  [a restricted family of least representatives](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md#a-remaining-family-in-dimension-three).
  A power saving for that family is open. Any such saving would
  suffice under \(\mathrm V_3\) for a positive saving in all three counts.
- [Corollary 3.1](paper.pdf#page=5) gives a sufficient average over
  targets with large squarefree cube factor. A pointwise exponent
  \(\theta<1/12\) suffices. The four-dimensional argument
  bypasses the pointwise estimate.

[Section 7](paper.pdf#page=13) compares exact counts through \(10^9\)
with partial sums of the constants. [Appendix B](paper.pdf#page=16)
derives the local factors and proves the normalized error \(O_T(X^{-1/6})\)
at fixed least product cutoff \(T\). The [finite-height comparison](paper.pdf#page=14)
separates the weights of multiplier classes missing at \(T=30\) from the
errors on classes already represented. It also shows how smaller heights
contribute to the large negative residual for \(A\). The sign of \(D\)
remains open. The [reproduction instructions](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md#numerical-comparisons)
distinguish finite checks from the asymptotic claims.

The [pointwise proof](../../research/arithmetic/ERDOS_943_TRUNCATED_VOJTA.md)
and [triple estimates](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md)
record the supporting arguments. The [higher-order paper](../powerful-triple-asymptotics/)
is separate.

## Build and review

Run in this directory with TeX Live and latexmk.

~~~sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

The bibliography is included in the source. The build needs no other
project files. Section 5.1 compares the published text of [3]. Section 4.3
distinguishes the sharper box estimate in arXiv Lemma 3 from journal
Lemma 4.1. Either suffices for the stated asymptotics. Review to date is internal. The normalization in Section 4.2,
the inversion, Appendix A and the local factors still need independent
specialist review.
