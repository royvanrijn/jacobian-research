# Cut approximation consequences of Gaussian stability

Heilman's arXiv:2608.00333v1 uses two distinct Gaussian comparisons. Three-cell partitions give the MAX-3-CUT and MAX-2-LIN(3) soundness bounds. Maps into a Euclidean ball give the rank-constrained and quantum MAX-CUT bounds. The extremal inequalities are analytic and computational statements independent of the Unique Games Conjecture (UGC). The preprint states its complexity deductions under UGC. The following later theorem supplies that input.
[Heilman v1](https://arxiv.org/abs/2608.00333v1).

## Unique Games input

OpenAI's *The Unique Games Theorem*, Theorem 1.1 at commit
`adc7f1241b42e322a6451854ab7e4b4c146bf78a`, gives for every fixed
\(\epsilon,\delta\in(0,1/2)\) a deterministic polynomial-time 3SAT reduction
to an explicit unweighted simple bipartite graph of translation constraints
with fixed alphabet \(\mathbb F_2^s\), completeness at least \(1-\epsilon\)
and soundness at most \(\delta\). Each translation is a permutation of the
outer label alphabet. In the folded verifier the outer alphabet indexes
long-code coordinates and the inner output alphabet is \(\mathbb Z/3\mathbb Z\).
The two sizes are independent. In particular this application uses ordinary
permutation Unique Label Cover and requires no prime-modulus translation
variant of the outer hardness. Section 7 assembles the explicit reduction.
Moshkovitz's TR26-353 independently presents its construction and soundness
argument. The repository imports the stated theorem and checks its application.
The supplied Lean development was outside this replay.
[OpenAI, Theorem 1.1 and §7](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf).
[Moshkovitz, TR26-353](https://eccc.weizmann.ac.il/report/2026/353/).

## MAX-3-CUT

For uniform ternary votes the noise at \(\rho=-1/2\) sends each input label to a uniformly chosen different label. Heilman's Theorem 7.1 bounds Gaussian three-cell stability from below for free masses, and the same-partition fractional extension retained here applies to the simplex-valued Gaussian transfer. Isaksson–Mossel, Theorem 7.1 and Appendix A.4, analyze the Unique Games verifier at this correlation. The acceptance probability is one minus the averaged noise stability of its simplex-valued functions. Dictators give completeness tending to one. The Gaussian regular three-sector value therefore gives soundness \(1-S(-1/2)\), where \(S\) is the same-label Gaussian stability of the regular three-sector partition. This equals the approximation ratio \(\alpha_3\) in Heilman's equation (2), approximately \(0.83600811464\). Thus Theorem 1.4 together with the Unique Games theorem gives NP-hardness for every ratio \(\alpha_3+\varepsilon\), matching the Frieze–Jerrum approximation. The proof uses the negative endpoint and places no requirement on the positive-correlation extension.
[Isaksson–Mossel, Appendix A.4](https://arxiv.org/pdf/0903.3362v3).

## MAX-2-LIN(3)

For fixed \(0<\rho<1\), the folded verifier of Khot–Kindler–Mossel–O'Donnell, §11, p. 35, has completeness tending to \(c(\rho)=(1+2\rho)/3\). All constraints produced have the form \(x_i-x_j=c\bmod 3\). Additive folding makes every purported long code balanced. The soundness calculation is the average of \(\operatorname{Stab}_\rho(g_v)\) over left vertices \(v\), where \(g_v\) is the average over the independently sampled neighbors of their permuted folded long codes. Each \(g_v\) is balanced and simplex-valued. If every degree-\(D\) influence is at most \(\tau\), bounded-degree plurality stability implies \(\operatorname{Stab}_\rho(g_v)\le S(\rho)+\delta\). If the average exceeds \(S(\rho)+2\delta\), a positive fraction of the vertices violate this low-influence bound. Applying the same low-degree influence decoding used in §11 to those vertices gives a Label Cover assignment with positive value depending only on \(D,\tau,\delta\), beyond the allowed Unique Games soundness. Completeness and soundness errors can therefore be made arbitrarily small. The value in Heilman's Appendix B is
\[
 S(\rho)=\frac13+\frac{3}{4\pi^2}
       \big(\arccos(-\rho)^2-\arccos(\rho/2)^2\big).
\]
The printed Khot–Kindler–Mossel–O'Donnell theorem uses the one-cell comparison in its soundness estimate. The substitution here uses the actual folded-verifier inputs and the balanced simplex-valued low-degree theorem.
[Khot–Kindler–Mossel–O'Donnell, Theorem 12 and §11](https://www.stat.berkeley.edu/~mossel/publications/max_cut_final.pdf).

Heilman's Theorem 1.5 uses \(\rho=2/5\) and obtains \(S(2/5)/c(2/5)\approx0.8157235\). The repository's balanced simplex-valued discrete theorem through \(3/5\) already gives the gap \(11/15-\varepsilon\) versus \(S(3/5)+\varepsilon\) and approximation hardness factor \(15 S(3/5)/11+\varepsilon\), with \(15 S(3/5)/11\approx0.7965143\). The theorem through \(69/100\) gives the best factor from this verifier:
\[
 a_*=\inf_{0<\rho\le 69/100}\frac{3S(\rho)}{1+2\rho}.
\]
It equals the infimum over \(0<\rho<1\). Indeed, \(S(\rho)\) has nonnegative Hermite series coefficients and at least one strictly positive coefficient in degree at least two, since the nonconstant sector indicators are bounded and hence cannot be affine Gaussian functions. Thus \(S''(\rho)>0\) on \((0,1)\). The sign of the ratio's derivative is the sign of \(H(\rho)=(1+2\rho)S'(\rho)-2S(\rho)\), and \(H'=(1+2\rho)S''>0\). One has \(H(3/5)\in(-0.021,-0.020)\) and \(H(16/25)\in(0.038,0.039)\), so the unique optimizer lies strictly between those correlations. For example, these enclosures and the strict improvement at \(3/5\) follow by using \(3.14159<\pi<3.14160\), replacing \(\arccos x\) by \(\pi/2-\arcsin x\), and truncating the positive arcsine Taylor series after the \(x^{23}\) term with remainder bounded by \(x^{25}/(1-x^2)\) for \(0<x<1\). Enclose square roots by rational interval endpoints of mesh \(10^{-8}\) by squaring. This also encloses the factors at \(3/5\) and \(2/5\) in \((0.79651,0.79652)\) and \((0.81572,0.81573)\), respectively. The optimizer is near \(0.615\) and the hardness ratio near \(0.79642\). Rational correlations can be chosen arbitrarily close to the optimizer, with the error absorbed into the additive promises by continuity of \(S\) and \(c\). The minimization optimizes this verifier. Matching the approximation threshold also requires an algorithm with a matching guarantee. The cited complex SDP algorithm has guarantee \(0.793733\) for MAX E2LIN3.
[Existing discrete interval](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md).
[Goemans–Williamson, approximation algorithm](https://www.sciencedirect.com/science/article/pii/S0022000003001454).

## Vector-valued Gaussian stability

In Heilman's Theorems 2.1–2.2, let \(n\ge k\ge3\), \(f:\mathbb R^n\to B^k\) be measurable, and let \(F^*(k,\rho)\) denote the stability at correlation \(\rho\) of \(x_{\le k}/\|x_{\le k}\|\). The centered positive result gives \(\operatorname{Stab}_\eta(f)\le F^*(k,\eta)\) for \(\int f\,d\gamma_n=0\) and \(0<\eta\le5843/10000\) if \(k=3\), or \(0<\eta\le3/5\) if \(k\ge4\). The negative result gives \(\operatorname{Stab}_{-\eta}(f)\ge F^*(k,-\eta)\) on the same ranges of \(\eta\) with no centering hypothesis. The spherical optimizers are the normalized \(k\)-coordinate projections, up to orthogonal transformations and null sets (Theorem 1.6).

For the positive result, Hwang–Neeman–Parekh–Thompson–Wright, Theorem 6.1, supplies existence and reduction to at most \(k\) coordinates for a centered ball-valued maximizer. In dimension \(k\), Heilman Proposition 3.5 treats the spherical mean and the higher angular modes separately. The nonconstant radial Laguerre block bounds the remaining mean penalty by \(\|A_\eta^{(k)}\|\) in (22). Proposition 4.5 obtains \(\|A_\eta^{(3)}\|<0.987\) and \(\|A_\eta^{(k)}\|<0.989\) for \(k\ge4\) on the stated ranges, using the \(k=3,4\) finite block bounds, the trace estimates for the infinite tails, and the gamma-sum compression for \(k\ge5\).
In Proposition 4.4 after (48), the needed bound with the \(Z_\eta\) of (33) is
\[
 \eta^{2j}(T_\eta+r_kB_{\eta,4})
 \preceq \eta^2\bigl(T_\eta+(15/16)B_{\eta,4}\bigr)=Z_\eta
 \quad(j\ge1).
\]
Here \(T_\eta,B_{\eta,4}\) are positive operators and \(r_k\le15/16\). This gives the displayed conclusion following (48), with both factors kept in the comparison. The strict norm bound forces equality to have zero mean on almost every radius. Hwang et al., Lemma 5.4, supplies the normalized-projection equality case. For the negative result, Heilman Lemma 5.1 decomposes \(f\) into even and odd parts. The even part contributes nonnegative stability at \(-\eta\), and the odd part is centered and ball-valued and contributes the negative of its stability at \(+\eta\). The sign follows from the Hermite eigenvalues. In an equality case the even part vanishes by strict positivity of \(T_\eta\).
[Hwang–Neeman–Parekh–Thompson–Wright v3, §§5–6](https://arxiv.org/pdf/2111.01254v3).

The standard-library code at commit \(6b720fe57bfe\) was inspected and replayed internally with Python 3.12. It uses exact rational row bounds and directed rational square-root bounds. The two scripts reproduced bounds below \(0.987\), \(0.962\), and \(0.989\) for the corresponding operators in Propositions 4.1 and 4.3. The replay concerns the explicit operator bounds, with the reduction and comparison justifications as separate written arguments.
[Rank-three certificate](https://raw.githubusercontent.com/sheilman77/cut_bounds/6b720fe57bfe/certify_quantum_cut.py).
[Rank-three and rank-four certificate](https://raw.githubusercontent.com/sheilman77/cut_bounds/6b720fe57bfe/certify_rank_k_cut.py).

## Rank-constrained and quantum MAX-CUT

For each fixed \(k\ge3\), set \(\alpha_{\mathrm{BOV},k}=\inf_{-1<\rho<0}(1-F^*(k,\rho))/(1-\rho)\). The rank-three minimizer is \(\rho_{\mathrm{BOV},3}\approx-0.5842676623\), within the rank-three Gaussian interval. This endpoint can be checked with the
positive series of Proposition 6.1. In its notation, at \(q=5843/10000\),
the sum through \(j=7\) of
\((1/2)_j^2((2j+1)q^{2j}+2jq^{2j+1})/((5/2)_j j!)\)
exceeds \(1.1781124>3\pi/8=1/g_3\) by rational comparison and
\(\pi<3.14160\). Thus \(H_3(q)>0\) while \(H_3(0)=g_3-1<0\), and
strict monotonicity places the root in the interval.
Heilman's Proposition 6.1 places the unique worst correlation for every \(k\ge4\) in \((-3/5,0)\), using the positive-coefficient hypergeometric series for \(F^*\). At these correlations the Gaussian result supplies the hypothesis of the rank-\(k\) extension of the Hwang et al. dictator-test reduction (§§10–11 and Appendix C). With the Unique Games input, Heilman's Theorems 1.7–1.8 give NP-hardness above the Briët–de Oliveira Filho–Vallentin ratios, approximately \(0.9563372685\) in rank three. Rank-three assignments correspond to product states via their Bloch vectors. Corollary 1.9 gives the same hardness bound for the unrestricted maximum energy, by Hwang et al. Theorem 11.3's separate soundness bound for that energy. Sharpness for the unrestricted objective requires a matching algorithm.
[Hwang–Neeman–Parekh–Thompson–Wright v3, Theorems 10.1 and 11.3 and Appendix C](https://arxiv.org/pdf/2111.01254v3).

Hwang et al. Theorem 8.2 also supplies the product-state SDP integrality gap \(\alpha_{\mathrm{BOV},3}\) once the Gaussian comparison at \(\rho_{\mathrm{BOV},3}\) holds. Their Gaussian graph has product optimum \((1-F^*(3,\rho))/4\) and SDP value tending from below to \((1-\rho)/4\); the discretization in §8 preserves the resulting gap. This consequence has no UGC premise. The corresponding sharp gap for their separate full-quantum SDP uses \(\rho_{\mathrm{GP}}\approx-0.97\) and requires a different Gaussian correlation.
[Hwang–Neeman–Parekh–Thompson–Wright v3, §8](https://arxiv.org/pdf/2111.01254v3).
