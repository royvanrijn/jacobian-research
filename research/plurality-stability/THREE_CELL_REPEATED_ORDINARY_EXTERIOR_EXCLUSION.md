
# Stationary three-label exterior profiles with just one disconnected phase

For a balanced planar Gaussian maximizer, consider a stationary ordinary scalar
exterior chart of the type in SD6 and TD8. Throughout \([39/50,9/10]\), if
all three labels are present, at least two labels must have disconnected
essential open phases.

Indeed, if both labels 1 and 2 have interval representatives, label 0 is
their complement and occupies at most three intervals. Up to reflection and
relabeling, the resulting words are 012, 0120, 0102, and 01020. The first
two are excluded by OS1–OS3. The two remaining cases have certified priced
stability smaller than the simplex stability by more than 1/100. This
contradicts the strict escaping-window energy floor TD8.

## Price and wall bounds

Put \(\sigma=\sqrt{1-r^2}\) and \(k=(1-r)/\sigma\). Write beta for the centered
inherited stationary price vector and U_i=T_r 1_{B_i}. The price inequalities
PE2 and s >= S_r(T) yield |beta_i|<1/10 on [39/50,9/10]. To replay this
claim, the checker uses 24 equal correlation intervals [l,u]. Their
simplex lower bound is the exact formula evaluated at l, and the respective
lower and upper enclosures for PE2 use acos(u) and the upper endpoint u
also in the terms with 1-r. At any maximally tied wall, the tied adjusted
scores are at least the mean of the three adjusted scores, 1/3. Thus
each incident label has U_i>7/30 at the wall. Also k>=1/sqrt(19)>2/9.

For word 0102 with walls a<b<c, B1=(a,b), B2=(c,infinity).
At c, U2(c)>=7/30 and U2(c)<=3/5. For the upper bound use the tie
U2(c)-U0(c)=beta2-beta0 and U1(c)>=0 to get 2U2(c)<=1+beta2-beta0.
Since U2(c)=1-Phi(kc), these inequalities force -2<c<4, using
Phi(4/9)>3/5 and 1-Phi(8/9)<7/30. Also
U1(b)<=Phi(kb) forces b>-4. The bounds U0(a)>=Phi(ka) and
U0(a)<=3/5 force a<2. The remaining bound a>-8 follows because
a<=-8 and b>-4 would imply
U0(a)<=Phi(ka)+Phi((ra-b)/sigma)
<=Phi(-16/9)+Phi(-(56/25)/sqrt(1-(39/50)^2))<7/30.
Thus a,b,c lie in [-8,2], [-4,4], [-2,4], respectively.

For word 01020 with a<b<c<d, B1=(a,b), B2=(c,d).
At the right and left endpoints of each of these intervals, the
own-label conditional mass lower bound gives b,d>-4 and a,c<4.
The bound a>-8 follows exactly as for 0102, because on the source
line label 0 lies in (-infinity,a) union (b,infinity). Reflection gives
d<8. Also each of b-a and d-c exceeds
(7/30)*sqrt(1-(9/10)^2)*sqrt(2*pi)>1/4, using the supremum of the conditional
density. The roots are therefore [-8,4], [-4,4], [-4,4], [-4,8].
The ordering inequalities are strict for a minimal interval word. A
collapsed internal interval of label 0 can only reduce the word to one
of the already covered ordered-strip types.

## Directed replay

At the 0/1 walls the contrast 2U1+U2-1 equals beta1-beta0,
and at the 0/2 walls U1+2U2-1 equals beta2-beta0. The checker
encloses these contrasts with the exact normal CDF. It discards a box
if the relevant walls' contrast enclosures are disjoint. It obtains
beta_i from the two contrasts and sum beta=0, and tests the known
price bound and the necessary lower bound on both adjusted
winning scores. No stationarity outside the sampled walls is
needed for this certificate.

For each remaining box it bounds stability using the degree-eight
Hermite head. If W_n is the total squared degree-n coefficient and
p is the mass vector, then W_0=sum p_i^2 and sum W_n=1. Hence

    S_r(B)-2 beta.p <= r^9 + sum_{n=0}^8 (r^n-r^9) W_n - 2 beta.p.

For the exact simplex lower bound the checker uses
\[
 S_r(T)=\frac13+\frac{3}{4\pi^2}
       \big(\arccos(-r)^2-\arccos(r/2)^2\big).
\]
Its monotonicity follows from the Hermite expansion.

The half-line coefficient at boundary x for degree n>=1 is
-phi(x) H_{n-1}(x)/sqrt(n), for Gaussian-normalized Hermite
polynomials H_j. The coefficients add with the signed label jumps.
The finite sum, its price term, and the monotone lower bound on
S_r(T) are enclosed in 100-bit Arb ball arithmetic. Each box whose
upper energy bound is strictly below S_l(T)-1/100 is discarded.
Any remaining box is bisected, with exact rational endpoints and
a guard that fails if the prescribed finite depth is exhausted.

The 0102 run over [39/50,9/10] closed 658510 leaf boxes.
For \(01020\), the two interval centers have opposite signs.
If the center \(m_1=(a+b)/2\) of label \(1\) were nonnegative,
then \(rm_1\le m_1\) would give \(U_1(b)\ge U_1(a)\).
The center \(m_2\) of label \(2\) lies to its right, so
\(rm_1<m_2\) gives \(U_2(b)>U_2(a)\). These inequalities
contradict the two equal \(0/1\) wall contrasts. Reflection
gives \(m_2>0\). Thus each spectator interval's score on
the other interval is maximized at the nearest endpoint.

In the checker write \(H_i=2U_i+U_{\rm other}\) for
\(i=1,2\), let \(K_i=1+\beta_i-\beta_0\) be its common
wall value, and let \(m_i\) denote the Gaussian mass of
island \(i\) in the following display. Quadratic expansion gives
\[
  \mathscr F_r(B)
    =-\tfrac13+\sum_{i=1}^2\left[
        K_i(\tfrac23-2m_i)+\int_{B_i}H_i\,d\gamma_1
      \right].
\]
The checker bounds each integral by the mass times an upper
bound on \(H_i\). It uses the centered Gaussian interval
probability for the own score and the nearest endpoint for
the spectator. This bound is checked alongside the Hermite
head. The \(01020\) replay on six adjacent slabs through
\(9/10\) closes \(3{,}208{,}921\) leaves.
The comparison covers arbitrary allowed centered prices throughout
each band, and no contact-slope assumption enters. No assertion is
made here about scalar profiles in which two or three labels have
disconnected essential open phases.



[Ordered exterior strips (OS1–OS3)](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md)

[Inherited price bounds (PE2)](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md)

[Strict escaping-window energy floor (TD8)](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

    .venv/bin/python -B research/plurality-stability/check_three_cell_repeated_exterior_0102.py
    .venv/bin/python -B research/plurality-stability/check_three_cell_repeated_exterior_01020.py

## Confinement with a prescribed finite wall count

The inherited price bounds also give a domain for any finite
ordinary interval word at \(39/50\le r\le9/10\). Let \(x\) be
a wall. The two incident labels each have conditional probability
greater than \(7/30\) at \(x\). The conditional Gaussian centered
at \(rx\) assigns less than \(7/30\) to \(\{|y-rx|>1\}\).
Both labels thus occur inside \([rx-1,rx+1]\), so this interval
contains a wall. This gives a directed map from each wall to a
wall within one unit of its contracted location.

On a cycle of this map the maximum absolute wall position is at
most \(1/(1-r)\). If the profile has \(m\) walls, every wall
reaches a cycle in at most \(m-1\) steps. Iterating
\(|x|\le (|x_{\rm next}|+1)/r\) back from the cycle gives
\[
                    |x|\le\frac{2r^{-(m-1)}-1}{1-r}.
\]
This gives a finite search domain for each fixed word.
It gives no uniform wall count.

## Proportional resizing has no unrestricted convexity

One possible extension of the ordered-strip argument is to vary
the two free quotas while maintaining each label's relative
distribution across its own intervals. Such proportional quota
changes move the wall quantiles affinely. The restriction of
the quantile Hessian to this affine family can be negative.

For the label order \(01210\), take \(r=49/50\) and walls
\((-2320,-1,1,2320)/8000\). Set the quota derivative to
\((-5,4,1)\). Each of the two disconnected labels has equal-mass
left and right intervals under the Gaussian law. The resulting
wall quantile velocities are \(v=(-5,-1,1,5)/2\). For ordered
walls \(a_j\) with left-minus-right label vectors \(d_j\),
the half-Hessian in direction \(v\) is
\[
  \sum_{j,k}(d_j\cdot d_k)M_r(a_j,a_k)
       \left(v_jv_k-r v_j^2
               \frac{\phi(a_k)}{\phi(a_j)}\right).
\]
This follows by differentiating the wall score contrasts,
with no hypothesis on the sign of their label dot products.
The expression is less than \(-1\) for the stated data.
The example addresses unrestricted proportional convexity.
The four walls are nonstationary.

[Directed proportional-curvature counterexample](check_three_cell_exterior_proportional_resize_counterexample.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_exterior_proportional_resize_counterexample.py


## Reflection-even layers

A different repeated word, \(01210\), is excluded when its layers
are symmetric under reflection and \(0<r\le\sqrt{15}/4\).
The reflection center must be zero. If all labels were even
about \(c\), the scores would be even about \(c/r\).
Distinct ordinary labels with positive mass have no identically
equal adjusted scores by Gaussian injectivity. Hence the strict
winner rule gives symmetry of the labels about \(c/r\) as well.
Composing the two reflections gives a period unless \(c=0\),
whereas this finite layer word is nonconstant and constant on
each sufficiently distant tail.

Let \(0<x_1<x_2\) be the two positive walls and use their
absolute-value Gaussian quantiles \(u_j=2\Phi(x_j)-1\).
Write \(\eta(x)=2\phi(x)\) for the density of \(|X|\),
\(\sigma=\sqrt{1-r^2}\), and \(p_\sigma\) for the Gaussian
density with variance \(\sigma^2\). The two symmetric kernels
\[
  M^\pm(x,y)=\frac{p_\sigma(y-rx)\pm p_\sigma(y+rx)}{\eta(y)},
  \qquad N=M^+-rM^-
\]
The kernels \(M^+\) and \(M^-\) give the source boundary and
observation derivatives respectively. In fact the derivative in \(x\) of the conditional probability
of \([0,y]\) for the folded variable is \(-r\eta(y)M^-(x,y)\).
Differentiating the two layer score contrasts then gives the
half-Hessian \(B\) of stability with entries
\[
 B_{11}=2N_{11}+rM^-_{12}\frac{\eta(x_2)}{\eta(x_1)},\qquad
 B_{22}=2N_{22}+rM^-_{12}\frac{\eta(x_1)}{\eta(x_2)},\qquad
 B_{12}=-M^+_{12}.
\]
The two layer jumps each have squared norm two and their dot
product is minus one. The diagonal terms are positive. Since
\(M^-_{12}>0\), the arithmetic-geometric mean inequality gives
\[
 B_{11}B_{22}\ge \big(2\sqrt{N_{11}N_{22}}+rM^-_{12}\big)^2.
\]

Put \(t=rx_1x_2/\sigma^2\), \(t_j=rx_j^2/\sigma^2\) and
\(f(z)=(1-r)e^z+(1+r)e^{-z}\). The Gaussian factors cancel
in the ratio \(N_{12}/\sqrt{N_{11}N_{22}}
=f(t)/\sqrt{f(t_1)f(t_2)}\).
The log-convex function \(f\) decreases up to
\(z_0=\operatorname{arctanh}r\) and increases thereafter.
If \(t\ge z_0\), use \(t\le(t_1+t_2)/2\) and log-convexity
to bound the ratio by one. If \(0<t<z_0\), use
\(f(t_1)\ge f(t)\), \(f(t)<2\), and \(\min f=2\sigma\).
The squared ratio is then strictly below \(1/\sigma\le4\).
In both cases \(2\sqrt{N_{11}N_{22}}>N_{12}\),
which proves strict positive definiteness of \(B\).

The price term is affine in the quantiles. A stationary
chart therefore minimizes priced energy within the symmetric
layer family. At \(u_1=1/3,u_2=2/3\), that family contains an
ordinary balanced competitor whose energy is at most that of
the original maximizer. The strict exterior floor contradicts
the minimizing property.

Above \(\sqrt{15}/4\) this unrestricted folded convexity fails.
Let \(x_1\) tend to zero and fix \(rx_2^2/\sigma^2=z_0\).
The \(M^-_{12}\) term tends to zero, and the determinant
after removing its positive Gaussian factor tends to
\(16\sigma-4<0\). This only tests the Hessian away from the
stationary equations.

## A stationary profile without a balancing translation

At \(r=4/5\) and equal prices, give label \(1\) the interval
\((a,b)\), label \(2\) the reflected interval \((-b,-a)\),
and label \(0\) the rest. The map with components
\((2U_1+U_2-1)(a)\) and \((2U_1+U_2-1)(b)\)
has a zero in the box centered at
\((-106869,-24684)/100000\) with coordinate half-width \(10^{-5}\).
The directed checker verifies that subtracting the map
times the inverse Jacobian at the center defines a
contraction on the box. Its infinity norm displacement at
the center is below \(9/10\) of the half-width and the
derivative norm is below \(1/10\). It also verifies
positive spatial derivative of \(U_1-U_0\) at \(a\)
and negative spatial derivative at \(b\).

These crossings give the global winner rule.
On the left half-line \(U_1>U_2\) by reflection of the
negative interval and monotonicity of the Gaussian density
in distance from its conditional center. The source of
\(U_1-U_0\) has at most two sign changes, with signs
\(-,+,-,0,-\) in order. Gaussian convolution, followed by
rescaling, retains at most two sign changes. Thus the
two verified crossings force the sign on the three
left-half-line intervals, with possible isolated ties
irrelevant to the partition. Reflection gives the
right-half-line rule.
[Schoenberg's variation-diminishing theorem](https://acta.bibl.u-szeged.hu/13626/1/math_012_pars_b_097-106.pdf)

For the translate by \(q\), the two minority masses can
agree only for \(q=0\). The Gaussian density centered at
nonzero \(q\) is strictly larger on the reflected island
on its own side. At \(q=0\) the checker bounds both masses
by \(27/100\). No translation balances this stationary
profile. The priced energy exclusion above still applies
to the profile, so it cannot arise with the strict
exterior floor of an actual maximizer.

    .venv/bin/python -B research/plurality-stability/check_three_cell_repeated_exterior_no_balancing_translation.py
