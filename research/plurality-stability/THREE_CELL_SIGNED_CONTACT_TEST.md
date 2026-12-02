# A finite Hermite comparison at a right simplex contact

At a simplex tie approached through larger simplex-optimal
correlations, the fixed-partition deficit has nonnegative derivative.
Subtracting a positive multiple of that derivative leaves only finitely
many adverse Hermite degrees. At \(r=3/4\) and multiplier \(\eta=1/3\),
the resulting degree-two comparison holds near the simplex orbit for
ordinary measurable partitions. A separate moment test excludes right
contacts through \(3/4\) when the circular mixing or impurity is at most
\(61/200\). The comparison on the remaining distant profiles is open.

## The finite test and the side of contact

Let \(D_r=S_r(T)-S_r(A)\), \(e_i=1_{A_i}-1_{T_i}\), and
\[
 L_r=\sum_{i\ne j}\int_{T_i\cap A_j}
                 T_r(1_{T_i}-1_{T_j})\,d\gamma .
\]
The derivatives here hold \(A\) and the reference simplex fixed.
For \(\eta>0\) put \(K=T_r-\eta r\partial_rT_r\),
\(L_K=L_r-\eta rL'_r\), and \(w_m=(1-\eta m)r^m\).
Balance kills the degree-zero transfer term. The Hermite expansion
and its differentiated series converge absolutely at every interior
\(r\). Thus
\[
 D_r-\eta rD'_r = F_{r,\eta}(A;T)+
       \sum_{m:\,w_m<0}(-w_m)W_m(e),\qquad
 F_{r,\eta}=2L_K-\sum_{m:\,w_m>0}w_m W_m(e).                 \tag{SC1}
\]
If simplex-optimal correlations decrease to a tie at \(r\), then
\(D_r=0\) and \(D'_r\ge0\). Equation (SC1) implies
\(F_{r,\eta}(A;T)<0\) whenever \(A\ne T\) up to null sets. Indeed
zero omitted cost would make all the bounded \(e_i\) finite-degree
polynomials. A bounded Gaussian polynomial is constant, and balance
would give \(e_i=0\). Thus a *nonstrict* lower certificate
\(F_{r,\eta}\ge0\) on nonsimplex candidates already suffices.
At a first tie approached through smaller simplex-optimal
correlations the slope has the opposite sign.
[One-sided contact slopes](GAUSSIAN_FIRST_CONTACT_SLOPE.md)

For a fixed dimension, this discarded cost has a strictly positive
minimum on any fractional balanced assignment class with
\(\int\sum_i1_{T_i}(1-f_i)\,d\gamma\ge\delta>0\).
The class is weakly compact in \(L^2\), the mismatch condition is
weakly closed, and the omitted-tail operator is compact by exponential
Hermite decay and finite multiplicities. Its quadratic form is weakly
continuous. A zero minimum would again force the bounded mean-zero
transfer to be a finite-degree polynomial. This argument also works
uniformly on a compact positive correlation band with fixed \(\eta\).
It gives no numerical lower bound for the minimum.

At a tie, dimension reduction applies to the actual maximizer for
the original OU objective. It reduces the three-cell contact
comparison to a plane. The signed functional (SC1) can then be
tested on that plane even though its higher multipliers are negative.
[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)

## A directed degree-two gap at three quarters

For three cells the pointwise pair-gap bound (CT3) gives
\[
 K(1_{T_i}-1_{T_j})(x)\ \ge\
 \left(1-\frac{5\eta}{4(1-r^2)}\right)
             T_r(1_{T_i}-1_{T_j})(x),\qquad x\in T_i .
                                                                  \tag{SC2}
\]
At \(r=3/4,\eta=1/3\) the factor is \(1/21\), so the modified
regret still controls the usual transfer cost. This holds for
cylindrical simplices because both scores depend only on the active
plane. The comparison remains strict with a uniform positive factor
on a small open band about \(3/4\).
[Pointwise score growth, CT2–CT3](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth)

On a simplex ray let \(R\ge0\) be distance from the junction,
\(d\nu=(2\pi)^{-1}e^{-R^2/2}\,dR\),
\(u=rR/\sqrt{1-r^2}\), and \(b(u)=2\phi(0)\Phi(u)+
\phi(\sqrt3 u/2)\Phi(-u/2)\). The normal derivative of the
modified score at the target parameters is
\[
 a_K(R)=\frac{r}{\sqrt{1-r^2}}\,
                       \frac{5b(u)-16u b'(u)}{21}.              \tag{SC3}
\]
Indeed the OU normal derivative is
\((r/\sqrt{1-r^2})b(u)\), so (SC3) follows by differentiation.
In (S15), \(b(u)\ge 3\phi(0)/2\); also
\(b'(u)=3\phi(0)\phi(u)/2-3u\phi(\sqrt3u/2)\Phi(-u/2)/4\).
Since \(u\phi(u)\le\phi(1)\), this gives the uniform lower bound
\((r/\sqrt{1-r^2})(3\phi(0)/2)(5-16\phi(1))/21>9/250\).

Take the ordinary mass constraint and the rotation gauge from a
nearest regular moment matrix. On balanced facet speeds this
gauge is ordinary \(L^2(d\nu)\) orthogonality to rotations by
(S8)–(S9). The retained form is the interaction of degrees
one and two, with factors \(1/2\) and \(3/16\). Write
\(\langle\cdot,\cdot\rangle_\nu\) for the radial pairing. Its
complete nonzero scalar blocks, after imposing the constraints, are
\[
\begin{array}{c|c|l|c}
\text{extra Hermite degree}&\text{sector}&\text{retained interaction}&
  \text{upper norm in }L^2(a_K\,d\nu)\\ \hline
0&\text{sign}&(9/64)\langle R^2,h\rangle_\nu^2&2/25\\
0&\text{standard}&(3/4)\langle R,h\rangle_\nu^2+
                (27/128)\langle R^2,h\rangle_\nu^2&3/4\\
1&\text{sign}&(9/16)\langle R,h\rangle_\nu^2&67/100\\
1&\text{standard}&(9/32)\langle R,h\rangle_\nu^2&13/100\\
2&\text{standard}&(9/16)\langle1,h\rangle_\nu^2&4/5
\end{array}                                                       \tag{SC4}
\]
In degree zero the sign gauge is \(\langle R,h\rangle_\nu=0\)
and the standard constraint is zero ordinary mean. The extra
degree-one standard sector also has zero ordinary mean, by the
rotations mixing the active plane with the extra directions.
Use the active-plane kernels \(2(M_1-M_{-1/2})\) and
\(2M_1+M_{-1/2}\) in (S14). The first two coefficients after
the constant term of \(M_c\) are
\(cRS\) and \(1-(R^2+S^2)/2+c^2R^2S^2/2\).
A tensor product with an extra Hermite factor shifts the degree
by that factor's order. The constant coefficients of the sign
and standard kernels are respectively zero and three.
These facts give exactly the five entries of (SC4).
[Interface decomposition and rotation gauge, S8–S15](SIMPLEX_INTERFACE_SYMMETRY.md)

The directed checker encloses
\(I_j=\int R^j/a_K(R)\,d\nu(R)\), \(0\le j\le4\), by radial
interval sums and incomplete gamma tails using \(a_K>9/250\).
For a zero mean, the Gram matrix of \((R,R^2)\) has entries
\(I_{i+j}-I_iI_j/I_0\) for \(i,j=1,2\), with the respective
kernel factors included. For the sign gauge, the retained squared
norm is \(I_4-I_3^2/I_2\) before its scalar factor. Thus (SC4)
gives the common strict bound \(4/5\) uniformly in ambient dimension.
The same strict inequality with a slightly weaker constant holds
near \(3/4\) by dominated continuity of the Gram integrals.
[Directed checker](check_three_cell_signed_contact_interface.py)
[Verification receipt](three_cell_signed_contact_interface_verification.json)

For each fixed ambient dimension, the interface comparison gives
a measurable local lower bound \(F_{r,1/3}\ge c L_K\) near the
simplex orbit and near \(3/4\). Here is the normal-flux argument.
Align each approaching partition by a nearest regular moment
matrix, and normalize its transfer measure by \(s=\sqrt{L_K}\).
By (SC2), the weighted half-space estimates (B3) and (B5) give
tightness and bounded second-moment tails of these normalized
measures. Their limits are balanced facet fluxes \(f\) in the
exact rotation gauge. The sharp strip cost in (B13), with
\(a_K\) in place of its original row, gives
\(\int a_K f^2\,d\nu\le2\). The retained interaction divided by
\(L_K\) converges to the corresponding facet interaction by
convergence of the first and second moments. By (SC4) its limit
is at most \(8/5\), contradicting any sequence with
\(F_{r,1/3}/L_K\) below a positive constant smaller than \(2/5\)
at the central parameter. The open band follows by the same
compactness argument or continuity of the Gram bounds. This
local result allows arbitrary measurable transfers, including
transfers with no regular interface description.
[Normal-flux comparison, B11–B14](POSITIVE_CORRELATION_CONTINUATION.md#an-interface-gap-implies-a-uniform-measurable-local-comparison)

## A right-contact purity cut through three quarters

In the active plane define
\[
 E=\int (1-\max_i p_i)\,d\nu,\qquad
 M=1-\int\sum_i p_i^2\,d\nu
\]
using circular masses and the ordinary radial law. At a right tie,
(HC1) gives
\[
 W_1(A)\ge C(r)=2(S_r(T)-1/3)/r-S'_r(T)>2473/10000
                            \quad (0<r\le3/4).                \tag{SC5}
\]
Indeed \(C(r)=\sum_{m\ge1}(2-m)r^{m-1}W_m(T)\) is
nonincreasing, and the checker evaluates its endpoint by the exact
simplex formula.
[First-moment inequality at a tie, HC1](THREE_CELL_HERMITE_CONTACT_BOUNDS.md#a-first-moment-bound-at-a-tie-with-nonnegative-slope)

The magnitude of a circular first moment with mass \(p_i\)
is bounded by \(\sin(\pi p_i)/\pi\), by selecting the highest
values in its maximizing direction. Cauchy–Schwarz in the radial
law, using \(\int |x|^2\,d\gamma_2=2\), and
\(\sin^2(\pi p_i)\le4p_i(1-p_i)\) give \(W_1(A)\le8M/\pi^2\).
The sine inequality follows from
\(\sin(\pi |1-2p_i|/2)\ge |1-2p_i|\) by concavity.

For the other bound, let \(B_i\) be the radial majority labeling
and set \(C_i=(A_i\setminus B_i)\cup[-(B_i\setminus A_i)]\).
The union is disjoint because \(B_i\) is radial, and
\(\int_{A_i}x\,d\gamma=\int_{C_i}x\,d\gamma\) since
\(\int_{B_i}x\,d\gamma=0\). Also
\(\gamma(C_i)\le E\) for each \(i\) and
\(\sum_i\gamma(C_i)=2E\). Rearrangement in any first-moment
direction gives a squared centroid bound \(I(q)^2\) for a set
of mass \(q\), where \(I(q)=\phi(\Phi^{-1}(q))\).

For \(0\le q\le1/2\) one has \(I(q)^2\le(81/200)q\).
To verify it, let \(t=-\Phi^{-1}(q)\) and
\(h(t)=\phi(t)/\Phi(-t)\). The logarithmic derivative of
\(\phi(t)^2/\Phi(-t)\) is \(h(t)-2t\). This function is strictly
decreasing, since \(h'(t)=h(t)(h(t)-t)<1\) from the positive
variance \(1+t h(t)-h(t)^2\) of the normal conditioned above
\(t\). The checker brackets its zero by \(612/1000\) and
\(6121/10000\). On that bracket the ratio is bounded above by
the numerator at the left endpoint divided by the denominator
at the right endpoint, less than \(81/200\).
For \(E\le61/200\) every \(\gamma(C_i)<1/2\). Hence
\(W_1(A)\le (81/100)E\). Both this bound at \(E=61/200\)
and \(8M/\pi^2\) at \(M=61/200\) fall strictly below (SC5).
Therefore a right contact through \(3/4\) must satisfy both
\(M>61/200\) and \(E>61/200\).

## The fixed multiplier can reverse the score at four fifths

For the fixed \(\eta=1/3\) at \(r=4/5\), set the scaled
tangential ray coordinate to \(u=7/10\). The signed normal
slope is negative precisely when \(u b'(u)/b(u)>2/25\).
The directed checker gives an enclosure around \(0.119236\),
strictly above \(2/25\). Reflection and continuity thus give
a compact patch \(P\) strictly inside one of the sectors with
strictly negative modified pair gap. Exchange any sufficiently
small positive-measure subset of \(P\) with its reflected subset
across the pair line. Both masses are preserved. The signed
regret is strictly negative with magnitude at least a constant
times the exchanged Gaussian mass. The full signed quadratic
interaction is bounded in absolute value by a constant times
the square of that mass, by boundedness of the Mehler kernel and
its derivative on the compact support. Thus this exchange strictly
improves the signed objective. The degree-two lower bound in (SC1)
is also strictly negative.

This example obeys the nearest-moment gauge. The label transfer
changes the two centroids by opposite multiples of the pair
normal \(n\), so the active centroid cross matrix with the
simplex changes by a symmetric multiple of \(nn^{\mathsf T}\).
The matrix is positive definite for a small enough swap, fixing
the given nearest orientation. The example concerns the fixed
multiplier \(1/3\), which can be adjusted when changing correlation.

## A finite optimization on distant candidates

Take the moment body of balanced assignments on the active plane,
with the nearest-moment gauge and the score \(L_K\) kept as
linear features. The two purity coordinates in (SC5) apply as
necessary cuts on actual right contacts. The signed test has
the finite form \(F_{r,\eta}(f)=2L_K(f)-|z(f)|^2\), where
\(z\) collects the positive-weight Hermite coefficients of
\(f-1_T\), scaled by \(\sqrt{w_m}\). At the target parameters
\(z\) has ten coordinates after imposing the sum of the three
labels, before rotational alignment. One may minimize by an
outer search over \(v\) using
\[
  \min_f F_{r,\eta}(f)
  =\min_{v}\left[|v|^2+
                      \min_f(2L_K(f)-2v\cdot z(f))\right].    \tag{SC6}
\]
The search for \(v\) may be restricted to a compact box containing
all feasible \(z(f)\). On a slice with affine moment constraints,
the inner problem is a linear support test. Its pointwise
minimum assigns one of the allowable labels minimizing the
priced score. Compactness of the moment body and separation
give the exact dual for a feasible slice, without requiring
strict feasibility. The ordinary realizers of that body
remain valid for the signed objective.
[Exact finite moment body](THREE_CELL_HERMITE_SEPARATION.md#finite-upper-bounds-for-the-common-moment-body)

For an actual maximizer one can restrict the labels allowed
under that pointwise minimum. Use the original winner equations
for \(T_rf_i-\beta_i\), with centered prices satisfying
\(|\beta_i-\beta_j|\le1\) because both labels have positive
mass and their unpriced scores are in \([0,1]\). For fixed
\(r<\sigma<1\), the score error after degree \(N\) is at most
\[
 (r/\sigma)^{N+1}\sqrt{M_{\sigma^2}(x,x)/3}
\]
by Hermite Cauchy–Schwarz and \(\|f_i\|_2^2=1/3\).
On a box of candidate moments and prices, discard a label
where its upper head score is below another label's lower
head score by more than twice that error. This gives
a directed restriction of the pointwise priced optimization
on a compact core. Outside the core all labels may be kept.

The cutoff \(\eta=1/(N+1)\) also gives an exact signed necessary
inequality for every \(N\ge1\) at the same contact. Several cutoffs
can use the same head and price variables. The adjacent-degree
transport constraints give additional independent tests on
the actual maximizer moments.
[Gaussian measure-preserving Hermite variations](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md)

The omitted terms of (SC1) may also be retained up to any
larger degree as positive squared moments of the same
assignment. The positive-weight outer dimension in (SC6)
stays fixed. The remaining obligation is a strict moment
cover or a separate rigidity argument for distant actual
right-contact maximizers.
