# Quantitative Gaussian Simplex Stability at Small Positive Correlations

[Paper](plurality-small-positive-correlations.pdf) · [LaTeX](main.tex) · [Source archive](source.zip) · [Deposited edition](published/) · [Technical companion](TECHNICAL.md)

Take two positively correlated Gaussian observations and a partition into $k$ cells of equal Gaussian measure. For each fixed $k\ge2$ and all sufficiently small positive correlations, the centered regular simplex partition maximizes the probability that both observations fall in the same cell.

The theorem measures how much agreement a competing partition $A$ loses relative to a simplex partition $T$.

$$
S_\rho(T)-S_\rho(A)\ \ge\ c_k\rho\,d_k(A)^2.
$$

Here $d_k(A)$ is the least total Gaussian measure of the symmetric differences between corresponding cells of $A$ and a labeled simplex partition. Both the positive constant and the correlation threshold depend only on $k$, uniformly in dimension $d\ge k-1$. Equality of the two agreement probabilities characterizes the simplex orbit up to null sets.

The proof combines a first-moment comparison with a local bound on changes across cell faces. The [many-observation paper](../gaussian-many-sample-agreement/) explains why this optimality can fail when more samples must agree.

[Analytic argument](../../research/plurality-stability/SMALL_POSITIVE_CORRELATION_INTERVAL.md#dimension-independent-local-comparison) · [Build and metadata](metadata.json) · [Supporting records](verification.json)
