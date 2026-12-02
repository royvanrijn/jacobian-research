# The upper correlation slope at a first simplex contact

Fix \(k\ge3\), let \(T\) be the regular \(k\)-cell Gaussian simplex,
and work with ordinary balanced partitions of \(\mathbb R^{k-1}\).
Write \(D_r(A)=S_r(T)-S_r(A)\), with \(D'_r(A)\) always differentiating
in \(r\) at fixed \(A\). The proposed comparison is \(D'_r(A)>0\) for
every nonsimplex maximizer at a correlation where \(T\) also maximizes.
The reduction below is conditional on that comparison. It identifies a
modified Gaussian operator whose optimization would prove it.

## The first appearance of a nonsimplex maximizer

Suppose the simplex is uniquely optimal on an initial positive interval
and satisfies (B10) at every interior correlation. Let \(B\) be the set
of correlations with a nonsimplex global maximizer. If \(B\ne\varnothing\),
its infimum \(r_*\) belongs to \(B\cap(0,1)\). Indeed, take maximizers
\(A_j\) at \(r_j\in B\) tending to \(r_*\). Strong compactness of maximizing
sequences gives a subsequential maximizing limit at \(r_*\). If the limit
were a simplex, (B11) near \(r_*\) would strictly favor the simplex over
\(A_j\), which is impossible. By continuity the simplex is still optimal
at \(r_*\). For every nonsimplex maximizer there we have \(D_{r_*}(A)=0\)
and \(D_s(A)>0\) for \(0<s<r_*\). Consequently \(D'_{r_*}(A)\le0\).
The strict proposed sign at global ties would therefore give both
optimality and equality rigidity. The same proof works in any dimension
\(d\ge k-1\) by Heilman–Tarter dimension reduction. The interface input
is currently available for all positive correlations at \(k=3,4,5\).
For higher cell counts an additional nonrotational simplex zero mode
at the first endpoint remains a separate possibility.
[Maximizer compactness and the initial interval](SMALL_POSITIVE_CORRELATION_INTERVAL.md#a-rigorous-continuation-boundary-in-correlation)
[B10 and B11](POSITIVE_CORRELATION_CONTINUATION.md#an-interface-gap-implies-a-uniform-measurable-local-comparison)
[Three-cell gap](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)
[Four-cell gap](TETRAHEDRAL_STANDARD_GAP.md#all-positive-correlations-by-a-dihedral-comparison)
[Five-cell gap](FIVE_CELL_A3_BRIDGE.md)
[Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://doi.org/10.1017/fms.2021.56)

For \(V(r)=\max_A S_r(A)\), the right derivative is the greatest slope
\(S'_r(A)\) among the maximizers at \(r\), and the left derivative is the
least. For the right derivative, a fixed maximizing partition gives a
lower bound on the right difference quotient. A maximizer at \(r+h\)
gives an upper bound by its own correlation difference quotient. As
\(h\downarrow0\), strong compactness passes these moving maximizers to
maximizers at \(r\). The first two correlation derivatives of the OU
operators are bounded in operator norm on compact positive bands, by
their Hermite multipliers. This gives uniform Taylor remainders and
continuity of the slopes in the strong label topology. The left
difference quotient interchanges the extremum. In particular at the
first contact, a negative \(D'_{r_*}(A)\) gives strict improvement by
that fixed shape immediately above \(r_*\). If all tied slopes agree,
\(V-S(T)\) is differentiable with zero derivative and a moving competitor
can still matter. Approaching a simplex-optimal endpoint from higher
correlations instead gives \(D'_r(A)\ge0\). Its exclusion needs the
opposite strict inequality.
[Joint volume and correlation derivative, VV6](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#joint-volume-and-correlation-slopes-at-a-tie)
[Tangential contact and moving competitors, FC1–FC2](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#motion-from-a-tangential-endpoint-tie)

Each stability function is convex by its nonnegative Hermite weights,
so \(V\) is convex as well. A tied pair with slope difference at least
\(\delta>0\) forces a jump of \(V'\) of size at least \(\delta\).
On a compact band \([a,b]\), the total jump size is at most
\((1-1/k)\sup_{m\ge1} m b^{m-1}\), since this bounds the right derivative
and all fixed-shape slopes are nonnegative. Transverse global ties
therefore occur at only countably many correlations. On a compact band,
only finitely many can have slope difference bounded below by
\(\delta>0\).

## A bound relative to the simplex score loss

Fix a compact band \(I\subset(0,1)\). Use any orientation of \(T\),
let \(e_i=1_{A_i}-1_{T_i}\), and use the exact comparison \(D_r=2L_r-Q_r\),
where \(L_r=\sum_{i\ne j}\int_{T_i\cap A_j} T_r(1_{T_i}-1_{T_j})\,d\gamma\)
and \(Q_r=\sum_i\langle e_i,T_re_i\rangle\). There is a constant \(C_I\)
depending on \(k\) and the band such that
\[
                   |D'_r(A)|\le C_I L_r(A;T),\qquad r\in I .       \tag{1}
\]

For a central polyhedral cone \(C\), put \(P_C(w)=\Pr(w+Z\in C)\),
where \(Z\) is standard Gaussian. If \(F\) ranges over the facets with
outward normals \(n_F\), and \(P_F\) is the corresponding Gaussian
convolution of the facet indicator in its supporting hyperplane,
Gaussian integration by parts gives
\[
 w\cdot\nabla P_C(w)=-\sum_F(w\cdot n_F)\phi(w\cdot n_F)
                           P_F(\operatorname{proj}_{n_F^\perp}w).
\]
The Euler derivative and its gradient are bounded globally. The normal
factor and its derivative are bounded, as are \(P_F\) and its gradient
by differentiation of the Gaussian convolution. Since
\(T_r1_C(x)=P_C(u x)\) for \(u=r/\sqrt{1-r^2}\), the derivative in \(r\)
is the displayed Euler derivative multiplied by \(u'/u\). Thus the
derivative of each simplex pair-score gap is uniformly bounded and
Lipschitz in \(x\) on the band. It vanishes on the pair bisector by
reflection, so it is bounded in absolute value by \(C\min(t,1)\),
where \(t\) is distance to that plane. The reflected score lower bound
in (A4) bounds \(L_r\) below by \(c_I\sum_{i\ne j}\int_{T_i\cap A_j}
\min(t,1)\,d\gamma\). This proves the bound for \(L'_r\).

For \(Q'_r\), the derivative of the Mehler kernel is bounded by
\(C w_\alpha(x)w_\alpha(y)\) by the argument for (B4), with \(\alpha\)
chosen by (B2) for the upper end of \(I\). By the full-space (B5), the
square of the \(w_\alpha\)-mass of each ordered transfer is at most
\(C\int_{T_i\cap A_j}\min(t,1)\,d\gamma\). Summing the finitely many
transfers gives \(|Q'_r|\le C L_r\) and proves (1).
[Mehler and reflected score bounds, B2–B5](POSITIVE_CORRELATION_CONTINUATION.md#relative-exterior-control-below-every-fixed-correlation-bound)

## A spectral objective for the upper comparison

Let \(J\subset(0,1)\) be compact and suppose the simplex is globally
optimal and satisfies (B10) at every \(r\in J\). The strict upper slope
comparison on all nonsimplex ties in \(J\) is equivalent to the following
uniform penalized inequality. There exist \(c,\lambda>0\) such that
every balanced ordinary \(A\) in the active dimension satisfies
\[
             D'_r(A)+\lambda D_r(A)
                     \ge c\,d(A,\operatorname{Orb}T)^2,
                \qquad r\in J.                               \tag{2}
\]
Here distance is Gaussian label distance to the simplex orbit. Taking
a tie proves one implication. For the other, near the simplex orbit,
(B11) in the nearest-moment orientation gives \(D_r\ge c_0 L_r\) and
\(L_r\ge c_1 d(A,\operatorname{Orb}T)^2\), with uniform constants by
a finite cover of \(J\). Then (1) proves (2) locally for sufficiently
large \(\lambda\). For any fixed distance cutoff inside this
neighborhood, failure of a positive uniform lower bound outside it
would give \(r_j\in J\) and distant \(A_j\) with
\(D'_{r_j}(A_j)+jD_{r_j}(A_j)\le1/j\). Since \(D_{r_j}(A_j)\ge0\) and
the slopes are bounded, \(D_{r_j}(A_j)\to0\). After extracting a weak
limit in the fractional class, compactness of \(T_r\) and continuity in
\(r\) show the limit maximizes at the limiting correlation. Strict
convexity of the fixed-mass objective forces it to be ordinary, so
the indicator norms give strong convergence. It is a distant tie with
\(D'_r(A)\le0\), contradicting the strict slope assumption. The resulting
positive uniform margin bounds a positive multiple of \(d^2\), since
\(d\le1\).

Dividing (2) by \(\lambda\) compares the simplex for the operator
\(K_{r,\epsilon}=T_r+\epsilon\partial_rT_r\), where
\(\epsilon=1/\lambda\). Its multipliers on degree \(m\ge1\) are
\(w_m=r^m+\epsilon m r^{m-1}>0\). They decrease strictly when
\(0<\epsilon<1-r\), since \(w_{m+1}/w_m=r+\epsilon r/(r+\epsilon m)\),
and decay exponentially on compact bands. Hence the existing spectral
dimension reduction applies to the modified objective too. A strict
comparison for this objective in dimension \(k-1\) lifts, with equality
rigidity, to every higher dimension. This gives an equivalent comparison
at a simplex-optimal \(r\) with (B10). A merely non-strict comparison for
\(K_{r,\epsilon}\) at a first contact would force every tied maximizer to
have \(D'_r(A)=0\) and to maximize both objectives. Subtracting their
first variations then forces the mixed shape–correlation derivative to
vanish along every smooth exactly balanced shape path at \(A\). The
fixed-shape equality \(D'_r(A)=0\) alone supplies no such implication.
[Spectral dimension reduction, SD1–SD3](GAUSSIAN_SPECTRAL_DIMENSION_REDUCTION.md)
[Heilman, conditional hyperstability theorem, Definition 1.3 and Theorem 1.5](https://arxiv.org/pdf/2209.11216)

For a finite-moment test of the modified objective, use the balanced
core moment body of (B17) with the quadratic weights \(w_m\) instead of
\(r^m\) and use the modified linear regret \(L_r+\epsilon L'_r\).
The derivative bound for \(L'_r\) above keeps this regret comparable
to \(L_r\) for small \(\epsilon\). The Mehler derivative obeys the
same weighted exterior bound. Positivity of the centered multiplier
gives the mixed-term Cauchy–Schwarz bound. For truncation, fix
\(b<s<1\). The ratios \(w_m/s^m\) have a uniformly exponentially
decaying upper bound in \(m\) for \(r\in[a,b]\). The support-function
formula and moment constraints still apply and the errors again
vanish with the tail and degree cutoffs. The strict comparison on the
distant moment body still has to be certified.
[Compact core comparison, B17](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band)

## A joint Hermite tail bound for a planar first contact

For three cells, use the aligned transfer \(e=1_A-1_T\) and its
Hermite weights \(W_m(e)=\sum_i\|\Pi_m e_i\|_2^2\). Put
\(P_N(r)=\sum_{m=1}^N r^m W_m(e)\). At a first contact from
below, \(Q_r=2L_r\) and \(Q'_r\ge2L'_r\). Fix \(\sigma>r\)
and use the relative Mehler bound \(Q_\sigma\le C_r L_r\) in
the proof of the planar tail estimate (3) in the linked note.
Set \(p=r/\sigma\) and
\[
 q=2L_r-P_N(r),\qquad B=C_r L_r-P_N(\sigma).
\]
Then \(B\ge0\), \(0\le q\le p^{N+1}B\), and every integer
\(j\ge N+1\) gives the necessary inequality
\[
 2L'_r\le P'_N(r)
       +\left(\frac{j}{r}-\frac{1}{\sigma-r}\right)q
       +\frac{p^j}{\sigma-r}B.                                  \tag{6}
\]
Indeed, for each omitted degree \(m>N\) put \(x_m=p^m\) and
\(y_m=(m/r)p^m\). These lie on the concave graph
\(y=x\log(x)/(r\log p)\). The line through the adjacent
points for \(j,j+1\) lies above all the other discrete
points. Its slope is \(j/r-1/(\sigma-r)\) and its intercept
is \(p^j/(\sigma-r)\). Sum the line inequality with weights
\(\sigma^m W_m(e)\). The weighted sum of the \(x_m\) is
exactly \(q\), whereas the total weight is at most \(B\).
The positive intercept permits this upper bound on the total
weight. The weighted sum of the \(y_m\) is \(Q'_r-P'_N(r)\).

For \(r\le18/25\), the choice \(\sigma=31/32\) gives
\(p\le3/4\). Using the relative tail estimate with
\(\tau_N=2^{18}(3/4)^N\) also gives the simple constraints
\[
 0\le q\le\tau_N L_r,\qquad
 2rL'_r-rP'_N(r)-(N+1)q\le (81/64)\tau_N L_r.                    \tag{7}
\]
For the second bound, weight the omitted terms by \(m-(N+1)\)
and apply \(\max_{u\in\mathbb Z_{\ge0}} u(3/4)^u=81/64\).
This bounds the resulting sum by
\((81/64)p^{N+1}C_r L_r\le(81/64)\tau_N L_r\).

The explicit lower interval ends at \(69/100\). On
\([69/100,18/25]\), the existing bounds exclude a nonsimplex
contact with aligned first-moment regret \(R\le2^{-770}\) or
first Hermite weight \(W_1(A)\le3/50\). For the remaining
class, the common finite moment body can retain both linear
features \(L_r,L'_r\) and impose (6) or (7) jointly with the
tie residual \(q\). A strict infeasibility certificate on
\([69/100,7/10]\) would extend optimality and rigidity through
\(7/10\). Testing the rational point \(7/10\) would assess
the feasibility relaxation there. The interval comparison
still requires the full slab.
[Relative Hermite tail, local cutoff and moment body](THREE_CELL_HERMITE_SEPARATION.md#relative-truncation-on-the-full-plane)
[Certified lower interval](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md#directed-correlation-cover)

## The normal energy and a bulk criterion

Let \(U_i=T_r1_{A_i}\). The slope has an unconditional Hermite formula
\[
             S'_r(A)=\frac1r\sum_i\|\nabla T_{\sqrt r}1_{A_i}\|_2^2.
                                                               \tag{3}
\]
For a finite-perimeter partition this is the interface quadratic energy
of the physical normals, by Gaussian integration by parts. At a planar
three-cell maximizer, the adaptive direction supremum is saturated by
these normals. With \(a_{ij}=|\nabla(U_i-U_j)|\) on the regular interface
and \(\nu_{ij}\) its Gaussian surface measure, the translation identity
gives \(S'_r(A)=\mathcal F_r(A)^2=r^{-1}\sum_{i<j}\int a_{ij}\,d\nu_{ij}\).
The left-contact target is an upper comparison of this energy at the
exact maximizing level. The weighted perimeter bound supplies a lower
comparison and is aligned with continuation from higher correlations.
[Normal saturation, NS1–NS2](THREE_CELL_ADAPTIVE_NORMAL_SATURATION.md#normal-saturation-and-the-scalar-interface-form)
[Weighted perimeter criterion](THREE_CELL_WEIGHTED_PERIMETER_CONTACT.md)

The normal energy in (3) is the appropriate extension of the slope away
from the maximizing level in (2). The adaptive supremum is unbounded
even arbitrarily close to \(T\) in label distance. In the plane, take
\(N\) disjoint thin Gaussian strips on one side of a compact piece of a
simplex ray and exchange their labels with their reflections on the
other side. The strips can have a fixed tangential length and widths
with total tending to zero. This preserves balance and introduces at
least \(2N\) regular pair-interface segments of uniformly positive
Gaussian arclength in a fixed compact set. In the adaptive supremum
choose a common unit direction on these segments and zero elsewhere.
Their pair kernel is \(2M_r(x,y)\), bounded below there, so their squared
energy grows at least as \(c_r N^2\). The stability and its derivative
converge to those of \(T\) by operator-norm bounds and convergence in
label distance. Thus an upper penalty in terms of \(D_r\) cannot use the
adaptive supremum over arbitrary partitions.

For an actual balanced planar maximizer choose centered label prices
\(\beta_i\), and set
\[
 J_A(x)=\sum_i1_{A_i}(x)\,[U_i(x)-(1+r^2)\beta_i].
\]
The corresponding simplex prices are zero. From (VV13), write
\(X=\sqrt{(1+r)/2}\,Z+\sqrt{(1-r)/2}\,W\) for its standardized midpoint
and difference coordinates. The mixed moment vanishes by interchange
symmetry. Taking the trace of the resulting identity for
\(\mathbb E[(XX^{\mathsf T}-I)1_{\{A(X)=A(Y)\}}]\) gives
\[
 r(1-r^2)S'_r(A)=\int (|x|^2-2)J_A(x)\,d\gamma_2(x).          \tag{4}
\]
At a tie, \(J_A-J_T\) has zero integral by balance and equality of
stability. If \(H_A(t)=\int_{|x|\le t}(J_A-J_T)\,d\gamma_2\), then
integration in \(t\) gives
\[
                 r(1-r^2)D'_r(A)=2\int_0^\infty t H_A(t)\,dt .    \tag{5}
\]
The integral converges absolutely by Gaussian tails and boundedness of
the fixed scores and prices. Thus a nonnegative cumulative radial gap
with strictness at some radius would suffice, even though the interface
energy itself is nonlocal. The local gap controls the simplex
neighborhood in (2). The outstanding comparison is the sign of (5),
or the equivalent modified-operator comparison, for distant actual
maximizers at the exact tie.
[Midpoint and difference moment identities, VV13](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#gaussian-midpoint-and-difference-moments-at-a-tie)
