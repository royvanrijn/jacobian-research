# Asymptotically Optimal Partitions for Agreement of Many Gaussian Samples

[Paper](gaussian-many-sample-agreement.pdf) · [LaTeX](main.tex) · [Source archive](source.zip) · [Deposited edition](published/)

Divide Gaussian space into $k$ cells of equal measure. What is the greatest probability that $m$ correlated observations all land in the same cell?

For fixed $k\ge3$ and pairwise cross-covariance $\rho I$ with $0<\rho<1$, the optimal agreement probability is asymptotic to $2H_m$, uniformly in the dimension. Here $H_m$ is the probability that all observations fall in a given halfspace of mass $1/k$, and

$$
H_m=m^{-(1-\rho)/\rho+o(1)}.
$$

**One coordinate suffices.** Divide it into equal-mass intervals. The two outer intervals supply the leading contribution. The regular simplex has a larger decay exponent by a factor $2(k-1)/k$.

This resolves the many-observation proposal in [Isaksson and Mossel, §8](https://arxiv.org/pdf/0903.3362v3#page=26) in the negative. It also gives exactly balanced low-influence voting rules with greater unanimous agreement than plurality for sufficiently many correlated copies. The [two-observation problem](../plurality-small-positive-correlations/) has a different answer at small positive correlations.

[Gaussian and discrete arguments](../../research/plurality-stability/MULTI_SAMPLE_SIMPLEX_COUNTEREXAMPLE.md) · [Build and metadata](metadata.json) · [Supporting records](verification.json)
