# Erdős Problem 943 and the Asymptotics of Square-Full Triples

[Paper](paper.pdf) · [LaTeX](main.tex) · [Source archive](Erdos-943-source.zip) · [Deposited edition](published/) · [Technical companion](TECHNICAL.md)

A positive integer is square-full if every prime dividing it occurs at least twice. For every $\varepsilon>0$, the number of ordered pairs of square-full integers $a,b\le X$ with $a+b=N$ or $a-b=N$ is $O_\varepsilon(X^\varepsilon)$, uniformly for $1\le N\le 2X$. The sum estimate gives the upper bound in **Erdős Problem 943**.

The proof applies OpenAI’s joint radical theorem to products of marked lines. The [Lean development](../../research/arithmetic/formal/square-full/) covers the pointwise bound and the estimate for triples with a large cube factor.

## From pairs to triples

Write each entry of $a+b=c\le X$ uniquely as $x^2y^3$ with $y$ squarefree. Requiring the entries to be coprime, or requiring their three roots $x$ to be coprime, gives two counts of order $\sqrt X$. The paper determines both leading constants with error $O_\varepsilon(X^{3/7+\varepsilon})$.

Allowing an arbitrary common divisor introduces a logarithm. The full count is

$$
A(X)=\frac{C}{2}\sqrt X\log X+D\sqrt X+O_\varepsilon(X^{7/16+\varepsilon}),
$$

where $C$ is the leading constant for primitive roots. The paper also determines the joint limiting law of the normalized logarithm of the common divisor and the cube factors.

[Palomar proof](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-18-000012&version=1) · [Lean sources](erdos943-lean.zip) · [Submission history](TECHNICAL.md#draft-and-submission-history) · [Build and metadata](metadata.json) · [Supporting records](verification.json)
