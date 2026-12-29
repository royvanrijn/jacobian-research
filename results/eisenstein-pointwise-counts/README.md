# Pointwise representation counts for Eisenstein restricted sums

[Paper](paper.pdf) · [LaTeX](main.tex) · [Source archive](source.zip) · [Deposited edition](published/)

Let $A$ consist of 1 and the positive integers whose prime factors are all congruent to 1 modulo 3. How often can an integer be split into two such numbers if one summand must lie in a prescribed interval?

The paper counts distinct ordered representations $n=a+b$ for $n\equiv 2\pmod 6$ and $n=a+3b$ for $n\equiv 4\pmod 6$, with $a,b\in A$. Either actual summand can be restricted to the interval.

For a window of length $H$ centered at $x$, put $M=\min(x,n-x)$. For fixed $0<\varepsilon<1$, if $H\le M$ and $H^3\ge n^{1+\varepsilon}M$, the count has order

$$
\frac{H}{\log n}\prod_{\substack{p\mid n,\ p>2\\p\equiv2\pmod 3}}\frac{p-1}{p-2}
$$

for every sufficiently large admissible $n$. The bound covers central windows of width $n^\theta$ for $2/3<\theta<1$ and windows near a smaller summand of comparable size to the width for $1/2<\theta<1$.

[Moving windows](../../research/arithmetic/EISENSTEIN_MOVING_WINDOWS.md) · [Exact sumsets](../eisenstein-restricted-prime-sums/) · [Correlations](../pointwise-binary-splitting-semigroups/) · [Build and metadata](metadata.json) · [Supporting records](verification.json)
