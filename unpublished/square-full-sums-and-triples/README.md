# Pointwise bounds and asymptotics for square-full sums

[Paper](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) · [Review record](verification.json)

For an ordered positive square-full triple \(a_1+a_2=a_3\le X\), write
\(a_i=x_i^2y_i^3\) with \(y_i\) squarefree. Let \(P\) impose primitive
entries, \(Q\) primitive roots \(x_i\), and \(A\) no gcd condition.

## Unconditional results

[Theorem 1.3](paper.pdf#page=2) gives the conic main terms
\(c_{\mathrm{BVV}}\sqrt X\) and \(C\sqrt X\) for \(P\) and \(Q\)
restricted to \(\max y_i\le X^{1/7}\), with a saving of \(1/132\)
up to \(\varepsilon\). In particular
\[
 Q(X)\ge(C-o(1))\sqrt X,\qquad
 A(X)\ge(C/2)\sqrt X\log X-O(\sqrt X).
\]
Section 4 establishes the densities and a summable bound. Lemma 5.1
and [Appendix A](paper.pdf#page=12) give a uniform error for each conic.
The inversion (8) on page 9 keeps all common divisors supported on
the cube factors. Identity (11) on page 11 restores common squares.
Both identities hold without any conjectural input.

## Conditional results

- [Theorem 1.1](paper.pdf#page=1) assumes the product case of truncated
  Vojta in (1). In dimension \(m\ge2\) it gives
  \(R_\pm(N;X)\ll_{m,\varepsilon}X^\varepsilon\operatorname{rad}(N)^{2/m}\).
  Assuming every dimension gives the upper bound in Erdős problem 943
  and the analogous estimate for bounded differences. Reference [7]
  appears only in a remark about a claimed proof.
- [Lemma 2.1 and Corollary 2.2](paper.pdf#page=4) count primitive
  additive triples over all heights. Dimension seven suffices for
  an absolute bound on the number of ordered triples of pairwise
  coprime terms in \(Ax^p+By^q=Cz^r\) for fixed nonzero coefficients
  across all signatures with \(1/p+1/q+1/r<1\). This gives a uniform
  bound for coprime integral points on \(x^2-y^3=k\), \(k\ne0\).
- [Theorem 1.2](paper.pdf#page=2) assumes a power saving for \(Q\) with
  \(\max y_i>X^v\) for some \(0<v<1/6\). It gives the full asymptotics,
  the coefficient of \(\sqrt X\) in the two-term formula for \(A\), and
  the uniform law for the normalized logarithm of the gcd. Whether the
  second coefficient vanishes is open.
- [Corollary 3.1](paper.pdf#page=6) gives a sufficient average over
  targets with large squarefree cube factor. A pointwise exponent
  \(\theta<1/12\) suffices. The product conjecture in dimension 11
  gives a positive saving, and dimension 12 gives the savings \(1/132\)
  for \(P,Q\) and \(1/134\) for \(A\). Section 5.4 gives a separate
  argument for \(P\) in dimension five.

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
project files. The review record distinguishes the internal reading,
the finite inversion check and the unperformed external review.
