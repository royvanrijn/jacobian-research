# Exact Sumsets of Primitive Quadratic Norms

[Paper](paper.pdf) · [LaTeX](main.tex) · [Source archive](source.zip) · [Deposited edition](published/) · [Technical companion](TECHNICAL.md)

Which positive integers are sums of two primitive quadratic norm values? A value is primitive here if it has a representation with coprime coordinates. We count numerical values, so different coordinate representations give the same summand.

For every $N\ge 2$ the following conditions are necessary and sufficient.

| Discriminant | Quadratic form | When $N$ is a sum of two values |
|---|---|---|
| $-3$ | $x^2-xy+y^2$ | $N$ is even and is neither 0 nor 12 modulo 18 |
| $-7$ | $x^2+xy+2y^2$ | $49\nmid N$ and $N\notin\{7,77,203\}$ |
| $-8$ | $x^2+2y^2$ | $16\nmid N$ |
| $-11$ | $x^2+xy+3y^2$ | $N$ is even and $121\nmid N$ |

The three exceptions at discriminant $-7$ are the only ones beyond the local conditions. The proof combines bounds for classical Hecke operators with local restrictions on quaternionic norm shells. Multiplicative descent and exact finite certificates cover the remaining targets.

The [window problem](../eisenstein-pointwise-counts/) asks how many such representations remain when one summand is restricted in size.

[Certificates](certificates/) · [Replay instructions](TECHNICAL.md#replay-the-exact-certificates) · [TeX archive](hexagon-source.zip) · [Build and metadata](metadata.json) · [Supporting records](verification.json)
