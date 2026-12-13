# Pointwise bounds and asymptotics for square-full sums

[Paper](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) · [Review record](verification.json)

Theorem 1.1 gives the upper bound in Erdős problem 943 and the same uniform
bound for bounded differences. Theorem 1.2 counts positive ordered
square-full triples with primitive entries, with primitive \(x_i\) in
\(a_i=x_i^2y_i^3\), and with arbitrary gcd. The first two counts have a
power saving of \(1/132\) up to \(\varepsilon\). The unrestricted count is
\[
  (C/2)\sqrt X\log X+D\sqrt X+O_\varepsilon(X^{1/2-1/134+\varepsilon}).
\]
The coefficient \(D\) is given by an absolutely convergent integral and
Euler's constant. Its nonvanishing is open. The logarithm of the common
divisor divided by \(\log X\) has a uniform limit law.

## Reading the proof

- Lemma 2.1 deduces the common radical divisor estimate directly from
  [OpenAI, Theorem A](../../research/arithmetic/sources/openai-vojta-2026-12-11.pdf#page=2).
  The [higher-order paper](../powerful-triple-asymptotics/) uses the same lemma.
  Neither its expansions nor its proof are needed here.
- Sections 3 and 4 suffice for the leading terms of the two restricted
  counts. Section 5.3 gives the alternative primitive tail argument.
- Equation (8) retains all common divisors supported on the cube factors.
  The example on page 7 explains the correction. Appendix A proves the
  uniform conic estimate with the required sign convention.
- Section 6 isolates the coefficient of \(\sqrt X\) and proves the gcd law.

The [pointwise proof](../../research/arithmetic/ERDOS_943_TRUNCATED_VOJTA.md)
and [triple estimates](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md)
record the supporting arguments and sources.

## Build and review

Run in this directory with TeX Live and latexmk.

~~~sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

The bibliography is included in the source. The build needs no other
project files. Theorem A is used as a cited result. Its proof was not
replayed. The internal reading and finite inversion check are recorded
separately. Author and specialist review remain open, particularly on the
uniformity in Lemma 2.1, the local measures in Section 4, the inversion
in Section 5 and the coefficient dependence in Appendix A.
