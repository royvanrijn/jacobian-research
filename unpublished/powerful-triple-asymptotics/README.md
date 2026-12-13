# Asymptotic counts for powerful triples with arbitrary common divisor

[PDF](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) ·
[Verification record](verification.json)

For all fixed fullness orders at least three, ordered positive triples
\(a+b=c\le X\) with arbitrary common divisor have a positive main term
of order \(X^{1/M}\) with power saving, where \(M\) is the largest order.
Theorem 6.4 gives the error exponent
\(\max(1/(M+J+1),17/(18M))+\varepsilon\) after \(J+1\) terms
for \(17J<M\) and \(J(J+1)\le2M\). Even \((3,3,18)\) has a negative
second term, with exponent \(1/19\) exceeding \(17/324\) by \(1/6156\).
At three twos, Pythagorean
triangles give an extra logarithm in a lower bound.

From order four, Theorem 6.3 gives alternating terms through
\(X^{1/(M+J)}\) for \(3J<M\) and \(J(J+1)\le2M\). There are always
two terms, three for \(M\ge7\), and four for \(M\ge10\).
The error exponent before the epsilon allowance is
\(\max(1/(M+J+1),3/(4M))\). Corollary 7.1 gives the exact
total variation rate \(X^{-1/(M(M+1))}\) whenever two terms are available.

Lemma 6.2 uses [truncated Vojta on products](../../research/arithmetic/sources/openai-vojta-2026-12-11.pdf#page=2)
to count quotients sharing an arbitrary radical divisor.
The [research note](../../research/arithmetic/POWERFUL_TRIPLES_COMMON_DIVISOR_BOUND.md#shared-divisors-and-the-threshold-at-three)
records the dependence on this input and the distinct-quotient saving.
Theorems 1.1 and 6.1 retain the separate argument with the
[one-dimensional logarithmic radical bound](../../research/arithmetic/EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum).
Section 8 compares the cumulative count of Bernert, Browning, Lichtman and Teräväinen.

## Build

Run the following command from this directory with TeX Live and `latexmk`.

```sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
```

## Review

The EffectiveABC kernel checks concern the one-dimensional radical inequality alone. The transfer,
summation, and quotient law are written proofs. An isolated internal reader reviewed the PDF text.
Independent specialist review remains outstanding, particularly of the
varying-square argument on pages 11–12 and the shared-divisor application on page 9.
