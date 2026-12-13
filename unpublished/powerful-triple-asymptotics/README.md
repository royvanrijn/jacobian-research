# Asymptotic counts for powerful triples with arbitrary common divisor

[PDF](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) ·
[Verification record](verification.json)

For three fixed fullness orders at least six, the count of ordered positive
triples \(a+b=c\le X\) has a positive leading term of order \(X^{1/M}\),
where \(M\) is the largest order. No ratio condition is required.
Theorem 1.1 gives the expansion in absolute sum over primitive quotients,
including two terms for \(M\ge16\). Corollary 1.2 gives the quotient law.

Section 3 uses the [logarithmic radical inequality](../../research/arithmetic/EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum).
It combines the [exact cost of the common divisor](../../research/arithmetic/POWERFUL_TRIPLES_COMMON_DIVISOR_BOUND.md#an-arbitrary-order-upper-bound-with-common-divisors)
with elementary counts, including the valuation-one argument of
Bernert, Browning, Lichtman and Teräväinen. Section 6 uses fourth moments to
prove the sharp exponent for every fixed triple of orders at least four.
It gives a negative second term for all orders at least six, including
\((6,6,6)\) with error \(O_\varepsilon(X^{2/15+\varepsilon})\).
It gives a positive leading term with power saving except possibly for
permutations of \((4,4,M)\), \(M>4\). Section 7 proves that whenever
two terms are available the total variation distance is asymptotic to
a positive constant times \(X^{-1/(M(M+1))}\).
Section 8 gives a shorter
argument using their Theorem 1.2 in a narrower range that includes
\((6,6,100)\).

## Build

Run the following command from this directory with TeX Live and `latexmk`.

```sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
```

## Review

The external kernel checks concern the radical inequality. The transfer,
summation, and quotient law are written proofs. Independent mathematical
review and a fresh PDF-only reading of this edition remain outstanding.
