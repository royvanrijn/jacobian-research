# Same-label source required by a cluster of short lenses

Consider an actual balanced planar three-cell Gaussian noise-stability
maximizer at \(4/5\le r<1\). In particular the statements apply to a
hypothetical simplex right contact on this range. Use \(h=\sqrt{1-r^2}\).
Let \(S_j\) be a nonempty finite or countable family of disjoint
short lenses of label \(k\) satisfying the geometric and moment
hypotheses of the \(r\ge4/5,\ R\le1/10\) comparison preceding
[(LX6)–(LX7)](THREE_CELL_SHORT_LENS_EXTERIOR_CURVATURE.md#aggregate-interaction-of-many-short-lenses).
In particular each center has physical norm at most one, the
rival equality arc has noise-coordinate normal slope at most
\(1/5\) and curvature at most one, and the moment singular
value is at least \(3/8\).

Write \(\ell_j\) for the noise-coordinate longitudinal span,
\(\Lambda=\sum_j\ell_j^2\), and \(m=\gamma_2(\bigcup_j S_j)\).
Consider a measurable set \(H\subset A_k\setminus\bigcup_jS_j\)
of further same-label sources. For each chart \(j\), decompose
the remaining sources into \(G_j\sqcup F_j\) such that:

- The function \(T_r1_{G_j}\) is convex along that rival equality
  arc and is at most \(\eta\) there.
- Relative to the normal axis \(v_j\) of the chart, every source
  \(y\in F_j\) satisfies \(|(y-rx)\cdot v_j|\ge b h\) at all
  observation points \(x\) on the arc.

These decompositions may differ between charts. They are interpreted
up to null sets. In particular \(F_j\) may contain all spectator
sources outside a bounded graph corridor in its transverse coordinate.
No perimeter or angular graph condition is imposed on those sources.
The set \(H\) measures the additional same-label mass inside the
corridors that is neither captured by the lenses nor placed in a
convex background.

Put \(w=\gamma_2(H)/h^2\), and define
\[
 \tau_b= 2\big(2\phi(1)+1/25\big)\overline\Phi(b)+2\phi(b),
 \qquad
 v_b=e^{-1.06^2/2}\big[1/4-\eta-2\overline\Phi(b)\big]_+ .
\]
When \(\Lambda<6/41\), the actual maximizing partition obeys
\[
 \boxed{\quad
       .6\,w\ \ge\ (.6-4.1\Lambda)v_b-\Lambda\tau_b .
       \quad}                                               \tag{CB1}
\]
Thus a family of arbitrarily small total spans can still demand
a fixed positive noise-scale amount of genuinely new same-label
source. If all the sources are captured by the lenses, the safe
block and the lateral tail, then \(H=\varnothing\) and a positive
right side excludes the whole family.

## Normal-tail curvature

For a fixed arc write \(x=x_0+h\chi(t)\), with
\(\chi=tu+n(t)v\) in its orthonormal frame. Let \(Z=(y-rx)/h\)
be the centered conditional Gaussian source, and put
\(a^2=1+n'(t)^2\).
Differentiating the conditional Gaussian density in \(t\), the
negative second derivative of the score from \(F_j\) is bounded
above by
\[
 r^2\mathbb E\!\left[
    \big(a^2-(Z_t+n'(t)Z_n)^2\big)_+
                              1_{\{|Z_n|\ge b\}}\right]
 + r|n''(t)|\mathbb E[|Z_n|1_{\{|Z_n|\ge b\}}].
\]
Here the two expectation coordinates are independent standard
Gaussians, and the second term uses the normal direction of
\(\chi''\). Conditional on \(Z_n\), the first integrand has
largest expectation when the tangential shift is zero.
Indeed the superlevel sets of \(x\mapsto(a^2-x^2)_+\) are
centered intervals, and each has largest Gaussian probability
without translation. Also
\[
 \mathbb E(a^2-Z_t^2)_+
 \le \mathbb E(1-Z_t^2)_++1/25
 = 2\phi(1)+1/25 .
\]
The identity integrates the derivative of \(z\phi(z)\) on
\([-1,1]\). The second expectation equals \(2\phi(b)\).
It follows that the tail negative curvature is at most
\(\tau_b\), while its score is at most \(2\overline\Phi(b)\).

## Combining curvature and source occupancy

The quota-price bound
[(PE2)](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)
and the simplex angular bound (PE6) imply
\[
 \beta_k\ge -\frac{\arccos(r)}{2\pi}+\frac{1-r}{6}
              >-1/12\qquad(r\ge4/5).
\]
The right side before the last inequality increases on this
range, since \(h\le .6\). At \(4/5\) use
\(\arccos(4/5)<2/3\), from the fourth-order upper bound for
\(\cos(2/3)\), and \(\pi>3\).
Every winning point of label \(k\) thus has unadjusted score
\(T_r1_{A_k}\ge1/3+\beta_k>1/4\), since the three adjusted
scores sum to one. Choose a strict spectator win on one of
the rival equality arcs.

The relative Mehler density has the uniform bound
\(\sup_y M_r(x,y)=h^{-2}\exp(|x|^2/2)\).
Since \(|x|\le1.06\) on the chart, the union of the lenses and
\(H\) contributes at most \(e^{1.06^2/2}(m/h^2+w)\)
at this winning point. The safe and lateral blocks contribute
at most \(\eta+2\overline\Phi(b)\). Therefore
\[
                        m/h^2+w\ge v_b .                   \tag{CB2}
\]
The remaining background in (LX7) has negative curvature
at most \(\tau_b+4.1w\) on each chart. Here \(G_j\) is
convex, the normal-tail bound applies to \(F_j\), and the
global pointwise Mehler derivative bound used in (LX6)
bounds the contribution from \(H\).
Consequently (LX7) gives
\[
 (.6-4.1\Lambda)m/h^2\le\Lambda(\tau_b+4.1w).
\]
Substitute (CB2) using \(\Lambda<6/41\) and rearrange to
obtain (CB1).

## Explicit corridor alternatives

For \(b=3\), Mills' bound and \(\phi(3)<.0045\) give
\(2\overline\Phi(3)<.003\) and \(\tau_3<.011\).
Also \(e^{1.06^2/2}<1.76\).
If the safe score is at most \(.17\), then \(v_3>.043\).
Consequently a cluster with no further source \(H\) must
have \(\Lambda>.137\). More quantitatively, if
\(\Lambda\le.05\), then \(\gamma_2(H)>.027 h^2\).
If the safe score is at most \(.028\), use \(v_3>.124\)
to get \(\Lambda>.143\) when \(H\) is empty and
\(\gamma_2(H)>.08h^2\) if \(\Lambda\le.05\).

For \(b=4\), \(\phi(4)<.000135\) gives
\(\tau_4<.00031\) and \(2\overline\Phi(4)<.0000675\).
With safe score at most \(.17\), this gives \(v_4>.045\),
and a cluster with \(H=\varnothing\) must have
\(\Lambda>.146\).

The safe score assumption can be verified without a score
price fit. For example, on a straight rival arc, any
background contained in the backward tangential halfspace
has convex score once every conditional center is at least
one noise length in front of it. Its score is then at most
\(\overline\Phi(1)<.17\), by the integrated lower bound
\(\phi(t)\ge\phi(0)(1-t^2/2)\) for \(0\le t\le1\).
If the gap is two noise lengths it is at most
\(\overline\Phi(2)<.028\).
For a curved rival arc, one can instead use the pointwise
forward-cone criterion in the final section of
[the short-lens comparison](THREE_CELL_SHORT_LENS_EXTERIOR_CURVATURE.md#a-geometric-sufficient-condition-for-convex-background).

The result bounds the mass of additional same-label sources
needed inside the collars. Obtaining the stipulated safe or
transversely separated source decomposition for every actual
right contact remains open. The sum of the tangential spans
also still needs to be related to the loss along an auxiliary
tagged arm in the truncated-arm comparison.

## Recolor the captured sources together

There is a complementary test when the lenses and the additional
same-label sources in their corridors can be collected into one
subset, even if none of the pieces are balanced separately.
Let \(S\subset A_k\cap B_M\) have Gaussian mass \(m>0\), and set
\[
 a=C(S,S)/m,\qquad b=C(S,A_k\setminus S)/m,
 \qquad C(E,F)=\langle1_E,T_r1_F\rangle.
\]
Assume the mass condition of
[(BL4)](THREE_CELL_BALANCED_LENS_REMOVAL.md#balance-repair-by-translation-at-an-arbitrary-interior-rate)
with least moment singular value \(\sigma\). Set
\[
 \eta_{\rm inv}=(\sqrt2 M+8/\sigma)m/\sigma,\qquad
 Q=\frac{\sqrt2m}{\sigma(1-\eta_{\rm inv})},\qquad
 \Theta=\exp[-M Q-(2M Q+Q^2)/(1+r)] .
\]
An actual balanced maximizing partition satisfies
\[
 [1-a-3b+3\beta_k]_+
 \ \le\
  2a(1-\Theta)+\frac{4\phi(0)h}{1+r}Q
                          +\frac{10}{3}e^{-MQ}\frac{Q^3}{m}.
                                                               \tag{CB3}
\]

In fact consider the two ordinary changes recoloring all of \(S\)
to one rival \(i\) or the other. The gain for the price-adjusted
functional \(\mathscr F(C)=S_r(C)-2\beta\cdot\boldsymbol\gamma(C)\)
is
\[
 \Delta_i=2[C(S,A_i)-C(S,A_k\setminus S)]
                                     -2(\beta_i-\beta_k)m.
\]
The mean of these two gains is \(m(1-a-3b+3\beta_k)\).
If this is positive, select the rival giving at least the mean,
and denote its unbalanced competitor by \(B\).
Its quadratic transfer term is exactly \(2am\), so its linear
term is \(\Delta_i-2am\le0\), the sign following from the
actual winner inequalities.

Apply the same translation repair as in
[the short-lens translation estimate (LX4)](THREE_CELL_SHORT_LENS_EXTERIOR_CURVATURE.md#sharper-translation-repair-for-a-short-lens-removal).
The displacement satisfies \(|q|\le Q\), by the true contraction
bound \(\eta_{\rm inv}\le1/2\) of the fixed-point map.
The exact translated score identity and the sign of the
original pointwise regret bound the moved linear term below by
\[
 e^{M Q}(\Delta_i-2am)
                           -\frac{4\phi(0)h}{1+r}e^{M Q}mQ .
\]
All changed points use the same source and destination labels,
so their quadratic transfer dot product is exactly two.
The joint translated kernel ratio bounds the moved quadratic term
below by \(2am e^{-(2M Q+Q^2)/(1+r)}\).
The original partition's price-adjusted translation functional
loses at most \(10Q^3/3\), since its derivative is zero,
its Hessian nonnegative and its third directional derivatives
are bounded by twenty, as in (LX4).
The balanced repaired \(B+q\) cannot increase stability.
These bounds give (CB3) after division by \(me^{MQ}\).
If the mean initial gain is nonpositive the same assertion is
immediate.

For example, let \(r\ge4/5\), \(M\le2\), \(\sigma\ge3/8\),
\(m\le1/400\), \(a\le .24\) and \(b\le.163\).
The price bound above gives \(3\beta_k>-7/30\), so the left
side of (CB3) exceeds \(.037\).
The repair mass condition holds, and
\(\eta_{\rm inv}<.162\), \(Q/m<4.51\), \(Q<.0113\).
Thus the three terms on the right are bounded by
\[
  .48\big(2Q+(4Q+Q^2)/1.8\big)
        +\frac{1.6\cdot .6}{1.8}Q+\frac{10}{3}\frac{Q^3}{m}
       <.032 .
\]
This excludes the cluster. One sufficient geometric condition
for \(a\le .24\) is containment of the entire chosen \(S\) in
strips whose widths sum to at most \(3h/5\): each conditional
Gaussian puts at most its width times \(\phi(0)/h\) in a strip.
Alternatively \(S\subset B_{1.06}\) and \(m/h^2\le.13\)
give \(a<.24\) by the uniform relative kernel bound.
For \(b\le .163\) it suffices that at each conditional center
\(rx\) for \(x\in S\), all the remaining own-label sources
are either at least \(h\) behind it in the chosen longitudinal
projection or have transverse distance at least \(3h\).
Their two conditional probabilities sum to less than
\(\overline\Phi(1)+2\overline\Phi(3)<.163\).
For the first tail bound one may integrate
\(e^{-t^2/2}\ge1-t^2/2+t^4/8-t^6/48\) on \([0,1]\).

This larger comparison may recolor the hidden same-label source
along with all the neighboring lenses. Exact Gaussian balance is
restored after the joint edit, without matching the individual
lens masses. Finding a capture region for arbitrary actual right
contacts is distinct from this exclusion once the capture
conditions are available.
