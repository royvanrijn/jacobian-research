# A four-cell bound from parity and conditional variance

Let \(f:\mathbb R^d\to\Delta_4\) be measurable in finite Gaussian
dimension. Write \(p_i=\mathbb E f_i\), \(u=\mathbf1/4\),
\(P=\sum_i p_i^2=1/4+\|p-u\|^2\), \(b_i=\mathbb E[Xf_i(X)]\),
and \(w=\sum_i\|b_i\|^2\). The correlation is \(-1/3\), and the
masses are unrestricted.

**Theorem.** With \(S_\rho(f)=\sum_i\langle f_i,T_\rho f_i\rangle\),
\[
 S_{-1/3}(f)\ge
 \frac{7922689}{60277500}
 +\frac{873827}{1004625}\|p-u\|^2
 +\frac{4744}{24111}(0.3581-w)
 >0.131436.                                               \tag{FP1}
\]
In particular the [MAX-4-CUT threshold](MAX_K_CUT_THRESHOLD.md)
is at most \(1-7922689/60277500<0.868564\).

We use [Heilman–Jagannath–Naor, Theorem 1.1](https://www.stevenheilman.org/~heilman/papers/PropR3.pdf)
for \(w\le9/(8\pi)<0.3581\). To check the dimension restriction,
the four \(b_i\) sum to zero. Condition onto their span, padding to
dimension three. This preserves first moments. Resolve fractional
labels by one uniform variable using the cumulative masses at each
point. Apply the three-dimensional partition theorem at every fixed
uniform parameter and use convexity of the squared norm. This is the
same first-moment input as in the
[opposite-observation argument](FOUR_CUT_INTERPOLATION.md).

## Odd and even degrees

Let \(W_j\) be the total squared Hermite norm at level \(j\), so
\(W_0=P,\ W_1=w\). The expansion converges absolutely even at
\(-1\), by Parseval. Since \(S_{-1}=\sum_i\mathbb E f_i(X)f_i(-X)\ge0\)
and \(\sum W_j\le1\), the total odd mass is at most \(1/2\).
Keeping the even contribution of degree two and charging only the
remaining odd mass at \(1/27\) gives
\[
 S_{-1/3}\ge P-1/54-(8/27)w+W_2/9 .                       \tag{FP2}
\]
In fact the exact slack in this inequality is
\[
 \frac{1/2-\sum_{j\ {\rm odd}}W_j}{27}
 +\sum_{j\ge4,\ j\ {\rm even}}3^{-j}W_j
 +\sum_{j\ge5,\ j\ {\rm odd}}(1/27-3^{-j})W_j .
\]
This isolates the loss from ignoring higher moments.

## Center the weighted quadratic tests

Choose \(v_i\) in the direction of \(b_i\) when nonzero and choose
the other unit vectors in the same span. If all moments vanish,
choose a common unit vector, padding with a dummy coordinate if
necessary. Thus the span has dimension at most three. Set
\[
 A_i=\mathbb E[(XX^T-I)f_i(X)],\quad U_i=p_i v_i v_i^T,\quad
 \bar U=\tfrac14\sum_i U_i .
\]
Write \(m_i=\|b_i\|/p_i\) and \(s_i^2=\operatorname{Var}(v_i\cdot X)\)
under the probability law \(f_i\,d\gamma_d/p_i\). Omit zero-mass
cells in these definitions and their weighted sums. Put
\(D=\sum_i p_i^2s_i^2\). The second Hermite normalization is
\(2W_2=\sum_i\|A_i\|_F^2\). Since \(\sum A_i=0\),
\[
 \sum_i\langle A_i,U_i-\bar U\rangle_F=w+D-P,\qquad
 \sum_i\|U_i-\bar U\|_F^2
 =P-\tfrac14\|\sum_i U_i\|_F^2\le P-1/12 .
\]
Indeed \(\sum_i U_i\) has trace one and rank at most three. This
uses mass-weighted directions in the
[second-moment test](NEGATIVE_VOTING_INTERVAL.md). Expanding the
squared distances from \(A_i\) to \(h(U_i-\bar U)\) gives for \(h>0\)
\[
 W_2/9\ge [2h(w+D-P)-h^2(P-1/12)]/18 .                    \tag{FP3}
\]

## A lower bound on the within-cell variance

The law \(\nu_i\) of the scalar \(v_i\cdot X\) inside cell \(i\)
has density at most \(1/p_i\) relative to the standard Gaussian
\(\gamma_1\), so its relative entropy is at most \(-\log p_i\).
Its variance is positive by absolute continuity. Subtracting the
nonnegative relative entropy to the Gaussian with the same two
moments gives
\[
 -\log p_i\ge \operatorname{KL}(\nu_i\|\gamma_1)
 \ge \tfrac12(m_i^2+s_i^2-1-\log s_i^2).
\]
The last expression follows by integrating the log ratio of two
normal densities. Use weights \(\lambda_i=p_i^2/P\) in Jensen's
inequality for the logarithm. Then
\[
 \log(D/P)\ge\sum_i\lambda_i\log s_i^2
 \ge \frac{w+D}{P}-1+\log P+\sum_i\lambda_i\log\lambda_i
 \ge \frac{w+D}{P}-1+\log(P/4).
\]
Thus \(D\ge (P^2/4)\exp((w+D)/P-1)\).
The supporting line to the exponential at \(0.54\) and \(P\ge1/4\)
give
\[
 D\ge 0.107(w+D-0.54P),\qquad
 w+D\ge(w-0.107\cdot0.54P)/0.893 .                         \tag{FP4}
\]
When the bracket is nonpositive the first inequality is automatic.
Otherwise use \(e^{0.54}>16\cdot0.107\), already true through
degree four of its Taylor series.

Insert (FP4) into (FP3) with \(h=4/5\), then into (FP2).
The result is
\[
 S_{-1/3}\ge \frac{873827}{1004625}P-\frac{4744}{24111}w
                 -\frac7{450}.
\]
Centering at \(P=1/4,\ w=3581/10000\) proves (FP1). All decimal
constants in the inequalities are exact rationals.

## The remaining comparison

Any assignment tying or beating the tetrahedron must have
\(S_{-1/3}\le0.142513\) by
[García-Soriano–Miyauchi, Theorem 4.8 and Table 3](https://arxiv.org/pdf/2609.35453).
Consequently (FP1) requires \(\|p-u\|^2<0.012735\) and \(w>0.3018\)
simultaneously. The full affine inequality gives a joint restriction.
The [local theorem](TETRAHEDRAL_NEGATIVE_PAIRED_LOCAL.md) excludes
strict improvements sufficiently close to the tetrahedral orbit.
These conditions leave a gap. In particular no sharpness of the
propeller inequality at four equal masses is assumed.

## A test for a 0.86 ceiling

The next odd degree gives a concrete sufficient target. Define
\[
 R(f)=80W_1+8W_3-27W_2-243\|p-u\|^2 .
\]
Keep \(W_3\) at its true coefficient in (FP2) and charge only
the remaining odd mass at \(1/243\). Then
\[
 243 S_{-1/3}(f)\ge 243/4-1/2-R(f)=60.25-R(f).             \tag{FP5}
\]
Thus proving \(R(f)\le26.23\) for all four-label partitions would
give \(S_{-1/3}\ge0.14\) and \(B_4\le0.86\). For this implication
it suffices to treat the region
\[
 \frac{873827}{1004625}\|p-u\|^2+
 \frac{4744}{24111}(0.3581-W_1)
 < 0.14-\frac{7922689}{60277500}.
\]
Outside it (FP1) already suffices. At the tetrahedron,
[the sign-coordinate moment calculation](FOUR_CELL_FR4_BENCHMARK.md)
gives \(W_1<177/500,\ W_2=1/\pi^2,\ W_3<1/15\), so
\(R(T)<80(177/500)+8/15-27(7/22)^2<26.12\).
Thus there is room for the proposed inequality even with the tail
discarded. By contrast, substituting the tetrahedron in (FP2)
gives a right side of about \(0.138086\), below the target.
A [second correlation and the spherical cap comparison](FOUR_CUT_CAPS.md)
give the stronger ceiling \(0.859695\) without the proposed inequality.
The bound on \(R\) is open here. A violation would refute this
sufficient condition alone, since the omitted tail in (FP5) can
be positive.
