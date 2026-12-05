# Exact consecutive arcs for local angular comparisons

For a circle partition with label widths \(p\), write \(u_{i,m}\)
for its \(m\)-th complex moment with respect to normalized angular
measure. For widths \(p,q\), define \(\Delta_m\) as the difference
between the sum of the three separately aligned arc pairings
and the actual sum \(\sum_i\operatorname{Re}(u_{i,m}\overline{v_{i,m}})\).
In particular the first two separately aligned pairings use
positive arc moments \(\sin(m\pi p_i)/(m\pi)\) on the width
domain below.

**Two harmonics.** If \(\max_i |p_i-1/3|\) and
\(\max_i |q_i-1/3|\) are at most \(1/100\), then for
\(\lambda>0,\ 0\le\mu\le\lambda/2\), the maximum of the
coupled first- and second-harmonic objective is attained by
two consecutive-arc partitions with the same cyclic order.
Every pair of maximizing assignments has this form up to null sets.
In particular
\[
 \lambda\Delta_1+\mu\Delta_2
       \ge (.12\lambda+.107\mu)\,|p-q|^2.                 \tag{CA1}
\]
The two mode costs refer to the same angular assignments.

**Full kernel.** For every \(A<\infty\), there is a width
neighborhood of \(b=(1/3,1/3,1/3)\) on which every pair
maximizing the full angular kernel \(e^{a\cos\theta}\),
\(0<a\le A\), has the same consecutive-arc description.
On that neighborhood the deficit from independently aligned
arcs is bounded below by
\[
 \left(\frac{e^a-e^{-a/2}}{12}-C_A a\delta\right)|p-q|^2,
 \qquad
 \delta=\max(\|p-b\|_\infty,\|q-b\|_\infty).                \tag{CA2}
\]
The leading coefficient is attained in the small-width limit.
This result keeps the angular concentration bounded while
the widths approach balance. The
[noise-scale limit for separated widths](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md)
has additional modes at concentrations tending to infinity.

**Gaussian consequence.** For every compact band
\(I\subset(1/3,1)\) there exist \(0<L<U<\infty\), \(\delta>0\)
and \(\eta>0\) with the following property.
For any \(r\in I\), suppose the circular widths of a balanced
planar partition differ from \(b\) by at most \(\delta\) on
\([L,U]\) in \(t=|X|^2/2\), outside an exceptional set of
\(e^{-t}dt\)-measure at most \(\eta\).
Then its stability is strictly below the simplex value unless
it is a regular simplex. Both the central disk and the exterior
have unrestricted widths. Angular fragmentation is unrestricted
throughout. The proof gives a compact-band basin of positive
integrated squared width radius. It leaves the global entry
condition open.

## Exact support for the first two harmonics

Normalize \(\lambda=1\) and put \(\tau=\mu/\lambda\).
Write \(\alpha_i=\sin(\pi p_i)/\pi\) and
\(b_i'=\sin(2\pi p_i)/(2\pi)\), and let
\(\alpha_-,\alpha_+,b_-,b_+,c_-,c_+\) bound the corresponding
arc first moments, second moments and \(\cos(\pi p_i)\)
on the entire cube. The same bounds apply to \(q\).
The [two-mode tradeoff (GAC20)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac7-first--and-second-harmonic-bounds-on-aligned-arc-obstructions)
gives \(\Delta_2\ge-K\Delta_1\) with
\(K=(c_+/c_-)(1-c_-^2)<.87\).
Choose consecutive arcs as a trial pair, with the same cyclic
order and a common rotation making the three center shifts have
sum zero. In radians, the shift difference between two labels
is \(\pi\) times the signed width difference of the complementary
label. The sum of the three squared shifts is therefore
\(\pi^2|p-q|^2/3\).
Using \(1-\cos s\le s^2/2\) for the two harmonics, the loss
of the trial is at most \((\alpha_+^2+2b_+^2)\pi^2|p-q|^2/6\).
Hence every maximizing pair has
\[
 \Delta_1\le B=
 \frac{(\alpha_+^2+2b_+^2)\pi^2(8\delta_0^2)}{6(1-K/2)},
 \qquad \delta_0=1/100.                                   \tag{CA3}
\]
Here \(|p-q|^2\le8\delta_0^2\) is the diameter squared of
the centered width hexagon.

Each actual first moment has length at least
\(\alpha_- - B/\alpha_-\). In fact each label's contribution
to \(\Delta_1\) is at least its cap deficit in length times the
partner cap. The three first moments close. Set
\(l=\alpha_--B/\alpha_-\) and \(u=\alpha_+\).
Their pairwise angle cosines belong to
\([l^2/(2u^2)-1,u^2/(2l^2)-1]\).
The cosine rule gives the bounds because the cosine increases
with the opposite length and decreases with either adjacent
length when \(u^2<2l^2\).
Orient a reference equilateral triple using the phase of
the first label and the orientation of the closing triple.
The other two phases differ from the reference by at most
\(\omega\), the maximum distance of the two bounding angles
from \(2\pi/3\).

For the second moment, rotate the phase of the first moment
to zero. If \(e\) is the difference of the density and the
centered arc, then \(\int e=\int e\sin\theta=0\) and
\[
 \int |e|\,|\cos\theta-c|\,d\sigma
     =\alpha_i-|u_{i,1}|,\qquad c=\cos(\pi p_i).
\]
The identity follows from the sign of the difference
inside and outside the arc. After subtracting the constant
\(2c^2-1\) and the imaginary term \(2ic\sin\theta\) from
\(e^{2i\theta}\), the remainder is
\(2(\cos\theta-c)(e^{i\theta}+c)\). Thus the second moment
is within \(2(1+c_+)B/\alpha_-\) of the moment of
the arc in its first-moment phase.

Put \(\alpha_*=\sqrt3/(2\pi)\) and \(b_*'=\alpha_*/2\).
Each first moment then differs from the equilateral reference
by at most
\(\max(\alpha_*-l,u-\alpha_*)+\alpha_*\omega\).
For the second moment the bound is
\(\max(b_*'-b_-,b_+-b_*')+2b_*'\omega+2(1+c_+)B/\alpha_-\).
The checker gives the resulting uniform errors in a pairwise
score contrast and its first two angular derivatives as
\(E_0<.064,\ E_1<.09,\ E_2<.134\), respectively.
A reference pairwise contrast, after an angular shift and
orientation, is \(H\sin s(1+\tau\cos s)\) where
\(H=\sqrt3\alpha_*\).

Maximizers exist if one allows simplex-valued functions in the
two circles by weak compactness and continuity of finitely
many moments. In either slice a maximizing pair solves a
linear assignment with the partner held fixed. Since the three
slice masses are positive, the finite-dimensional supporting
hyperplane theorem for the linear assignment value as a
function of those masses gives prices. Each label wins where
its score minus its price is largest. The same argument for
Gaussian and angular support is described in
[(GAC18)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#priced-support-on-a-distant-moment-body).

The reference derivative divided by \(H\) is
\(\cos s+\tau(2\cos^2s-1)\).
It is at most \(-1/4\) for \(\cos s\le-1/4\),
as seen at the endpoints of the convex quadratic, and
at least \(.65+(2(.65)^2-1)/2\) for \(\cos s\ge.65\).
Between these cosine values the reference second derivative has
the sign of \(-\sin s\) and magnitude at least
\(H\sqrt{1-.65^2}/2\).
The directed \(E_1,E_2\) inequalities preserve all three signs.
Consequently the adjusted level set for any two labels is a
single arc or the full or empty circle. Its boundary has zero
measure.

To see that intersecting the two comparisons for a label
still gives an arc, bound the price spread. A largest-price
label \(j\) can only win inside its reference sector enlarged
by \(h=.14\) radians at each end. For example, on the side
of an adjacent label, at angular distance \(s\in[h,2\pi/3]\)
past the boundary, the reference contrast of \(j\) is
\(-H\sin s(1+\tau\cos s)\). This magnitude exceeds \(E_0\):
the factor is unimodal on \([0,\pi]\) by its derivative,
and the two endpoints satisfy the bound. On the other
side use the other adjacent label. The largest-price label
has angular length at least \(2\pi/3-2\pi\delta_0\).
On the edge of its sector adjacent to a smallest-price label
it must win at points approaching within
\(h+2\pi\delta_0\) of the reference boundary, or farther
toward that adjacent label. Thus its price difference is
at most \(E_0+(3H/2)(h+2\pi\delta_0)\).
The checker bounds this plus \(E_0\) below
\(H\sqrt3(3/4)/2\). At the antipode of every reference
label center, both other reference scores beat the label
by at least this last quantity. The price-adjusted actual
scores therefore exclude that antipode in both pairwise
comparisons. The two winning arcs for the label are
intervals on the circle cut at its antipode. Their
intersection is an interval. This proves that maximizing
assignments are ordinary and consecutive in both slices.

For each label the actual phase difference at a maximizing
pair has modulus less than \(1/10\). Indeed \(\Delta_1\le B\)
first excludes nonpositive phase cosine, and then
\(B<\alpha_-^2(1-\cos(1/10))\) gives the bound.
These phase displacements preserve the cyclic order since
the phase gaps of each closing triangle exceed \(1/5\).
For the two consecutive partitions, the differences
between their three shifts are again \(\pi\) times the
complementary width differences, with signs fixed by their
common order. In particular \(\sum_i\theta_i^2\ge
\pi^2|p-q|^2/3\), regardless of the choice of common rotation.
The scalar Taylor lower bound on \(1-\cos(m\theta_i)\)
for \(m=1,2\), and the arc moment caps from below, give (CA1).
The checker certifies both coefficients with strict margins.

### Monotone extraction

For \(a>0\), subtract \(\lambda z+\mu(2z^2-1)\) from \(e^{az}\),
where \(z=\cos\theta\). The remainder is nondecreasing if
\(\lambda+4\mu z\le ae^{az}\).
Let \(v=107/480\). For \(a\le480/347\) take the tangent
at \(v\). Its coefficients satisfy the ratio constraint and
achieve the largest value in (CA1), by evaluating the derivative
constraint at \(v\). For larger \(a\) take the tangent at
\(z_0=1/a-1/2\), for which \(\lambda=2\mu\).
This also maximizes the value. In fact
\(\lambda+4v\mu\le(\lambda+4z_0\mu)(2+4v)/(2+4z_0)\)
because \(z_0<v\) and \(\lambda\ge2\mu\).
The remainder obeys circular rearrangement by layer cake, with a
constant added if needed. The bound also holds for fractional slices
by maximizing each label separately over its fixed mass in each
circle.
[Christ–Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368). The resulting loss from independently aligning the
full kernel is bounded below by \(P(a)|p-q|^2\), where
\[
 P(a)=
 \begin{cases}
  (3/25)a e^{107a/480}, & 0\le a\le480/347,\\
  (347/4000)a^2e^{1-a/2}, & a\ge480/347 .
 \end{cases}                                               \tag{CA4}
\]
The tangent at \(-1/2\) gives a simpler global lower bound
\(a e^{-a/2}(.12+.08675a)\), with a signed polar expansion.
For the four-exponential control of the
[additional midpoint comparison](THREE_CELL_ADDITIONAL_MIDPOINT_RESERVE.md),
the simpler bound pays more than \(.00021233\) per unit
squared width amplitude at \(r=.95\). The checker integrates each
power against the exact Gamma tilt. This is a fixed-profile
comparison, with angular loss separate from the cost of
upper-bounding the aligned objective.

## The full angular kernel at bounded concentration

Normalize the nonconstant part by using
\(k_a(\theta)=(e^{a\cos\theta}-1)/a\), with \(k_0=\cos\theta\).
For \(a\in[0,A]\) one can extract \(e^{-A}\cos\theta\)
and leave a nondecreasing remainder. The \(C^2\) norm of
\(k_a\) is uniformly bounded. A consecutive-arc trial as
in (CA3) gives an aligned loss \(O_A(|p-q|^2)\)
by twice differentiating the shifted arc pairing.
Hence every maximizing pair has \(\Delta_1=O_A(|p-q|^2)\).
Existence in the fractional class now follows from weak
compactness and continuity of the bilinear pairing under
weak convergence, since the smooth angular convolution
operator is compact.

The resulting first-moment cap deficits tend uniformly to zero
as \(p,q\to b\), and the closing triples approach an equilateral
triple after a common rotation and choice of orientation in
each slice. In each label the fractional density converges
in \(L^1\) to its phase-aligned arc. To see the quantitative
bound, let \(d_i=\int|e||\cos\theta-c|\,d\sigma\) as above.
The set where \(|\cos\theta-c|\le h\) has angular measure
\(O(h)\) uniformly for \(c\) near \(1/2\).
Off that set \(\int |e|\le d_i/h\); take \(h=\sqrt{d_i}\).
The density therefore differs from the equilateral reference
by \(O_A(\delta)\) in \(L^1\). Convolving with \(k_a\) gives
the same estimate in \(C^2\) for the three scores.

For two adjacent reference arcs, put their common boundary
at \(\theta=0\). The derivative of the score contrast, with
appropriate orientation, is
\[
 s'_a(\theta)=\frac{2e^{a\cos\theta}
           -e^{a\cos(\theta-2\pi/3)}
           -e^{a\cos(\theta+2\pi/3)}}{2\pi a}.
\]
It tends at \(a=0\) to \(3\cos\theta/(2\pi)\).
For \(a>0\) its sign is that of
\(e^{3a\cos\theta/2}-\cosh(\sqrt3 a\sin\theta/2)\).
It is strictly negative when \(\cos\theta\le0\), and
on \([0,\pi/2]\) that sign function decreases strictly
from positive to negative. By reflection it has
exactly two roots, both simple. At \(a=0\) the limiting
roots remain simple. By compactness, all sufficiently
small \(C^2\) perturbations on \(a\in[0,A]\) preserve the
two-critical-point property uniformly.

The price spread tends uniformly to zero as \(\delta\to0\).
For a sequence approaching balance, rotate each slice
by its own reference phase. Its conditional linear
assignment still uses the partner in that same frame.
The prices are bounded after centering because every label
has positive mass and the scores are uniformly bounded.
Pass to a subsequence so that those scores and prices
converge, and \(a\) converges in \([0,A]\).
By the first-moment bound the two slices align their reference
phases to each other in the limit. The limit reference
sectors obey the price-adjusted winner rule, by the
\(L^1\) limit of the densities and uniform convergence
of the scores. At each adjacent sector boundary the
unadjusted reference scores coincide, and the two
reference sectors win up to the boundary from opposite
sides. Their prices must therefore coincide.

At the antipode of a reference center the other two
reference scores are strictly higher. Indeed the score of a
single centered arc strictly decreases as its angle varies
from zero to \(\pi\), by the difference of its two boundary
kernel values. This holds also for \(k_0\). The gap at the
antipode is uniformly positive on \([0,A]\).
With the preceding price and \(C^2\) estimates, intersect
the two winning intervals for each label on the circle cut
at its antipode as before. This proves the consecutive-arc
description uniformly on the compact concentration range.


Consequently the full two-circle optimum in this neighborhood is
the maximum of a scalar rotation problem
\[
  \max_{\theta\in\mathbb R/2\pi\mathbb Z}
      \sum_i L_a(p_i,q_i,\theta+\vartheta_i),
\]
where \(L_a\) is the individual arc pairing with the indicated
center shift and the offsets \(\vartheta_i\) come from placing
the two triples in one cyclic order.
The maximizing rotation is unique modulo \(2\pi\) for the
fixed order and offset convention. All optimizing shifts are
small by the first-moment bound. On this interval the normalized
pairing has strictly negative second derivative, by continuity
from the coefficient \((e^a-e^{-a/2})/(4\pi^2 a)\) below and
its positive limit at \(a=0\).

For the unnormalized full kernel the loss of an individual
centered arc pairing for a small shift \(\theta_i\) is
\[
 \frac{\theta_i^2}{4\pi^2}
 [e^{a\cos(\pi(p_i-q_i))}-e^{a\cos(\pi(p_i+q_i))}]
       +O_A(a\theta_i^4).
\]
This follows by integrating the second angular derivative
over the two arcs and Taylor expanding the even pairing.
At a maximizing pair \(|\theta_i|=O_A(|p-q|)\)
by the first-moment bound. The prefactor differs from
\((e^a-e^{-a/2})/(4\pi^2)\) by \(O_A(a\delta)\).
Minimizing the squared shift cost gives (CA2).
The trial with shifts of mean zero shows the same leading
coefficient from above.

## From bounded concentrations to an unrestricted Gaussian exterior

Write \(d=1-r^2,\ W=d^{-1}e^{-r^2(t+s)/d}\),
\(a=2r\sqrt{ts}/d\), and \(z(t)=p(t)-b\).
For two good radii \(t,s\), the arc primitive Taylor
comparison has quadratic terms
\((e^{-a/2}|z(t)+z(s)|^2-e^a|z(t)-z(s)|^2)/4\).
The Taylor error is bounded by
\(C_A a\delta (|z(t)|^2+|z(s)|^2)\) for \(a\le A\);
at \(a=0\) the primitive is quadratic.
Subtract (CA2). The resulting quadratic kernel and diagonal
are precisely those of [(LO3)–(LO4)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions).
In pair notation they are
\[
 k(t,s)=\tfrac23 W(e^a+\tfrac12 e^{-a/2}),\qquad
 D(t)=\int\tfrac23 W(e^a-e^{-a/2})\,d\nu(s).
\]
The relative error after integrating on a fixed bounded
core is at most \(C_{I,U}\delta\int w|z|^2\,d\nu\),
where \(w(t)=\min(\sqrt t,1)\), since \(a\) has a factor
\(\sqrt t\). On all other pairs use the
[sharp aligned pair estimate (AP1)](THREE_CELL_SHARP_ALIGNED_PAIR.md).
Write \(K_G,D_G\) for the summed quadratic comparison on a
good set \(G\), using the local quadratic on \(G^2\)
and (AP1) elsewhere.

Both diagonal pair factors, after removing \(W\), dominate
a fixed positive multiple of \(I_0(a)\min(a,1)\).
For the local factor this follows from its logarithmic
growth and its first Taylor coefficient. For the AP
factor \(3S_b^u-2S_h^u\) it follows from the positive
polar coefficients, the positive first coefficient,
and convergence of the normalized angular kernel to
a point mass at zero as \(a\) grows.
The radial Mehler row applied to \(\min(a,1)\)
is bounded below by \(c_I w(t)\).
For small \(t\), integrate its conditional radial
law over \(1\le\sqrt s\le2\). This law has uniformly
positive mass there, and \(\min(a,1)\) is
bounded below by a multiple of \(\sqrt t\).
For large \(t\), the conditional radius exceeds
\(r\sqrt t-O_I(1)\) with uniformly positive
probability by the Euclidean Gaussian representation,
so \(\min(a,1)=1\) there. Continuity and positivity
handle the remaining compact radii. Thus
\(D_G/w\ge c_I'>0\) for every \(G\).

After division of both input coordinates by \(\sqrt w\),
the two pair kernels have a common square-integrable
majorant on \(I\). They are bounded by a fixed multiple
of \(We^a/\sqrt{w(t)w(s)}\). In \(x=\sqrt t,y=\sqrt s\)
coordinates the squared integrand has Gaussian
decay with exponent at most
\(-[(1-r)^2/d](x^2+y^2)\), since \(2xy\le x^2+y^2\).
The origin factors \(x/w(t)\) and \(y/w(s)\) are bounded
on compact intervals. These kernels are therefore
Hilbert–Schmidt uniformly on \(I\).


For a bounded balanced width direction \(z\), take
\(p_\epsilon(t)=b+\epsilon z(t)\) and divide the two-radius
loss from independently aligning the labels by \(\epsilon^2\).
By (CA2) its pointwise limit is
\((e^a-e^{-a/2})|z(t)-z(s)|^2/12\).
A consecutive-arc trial bounds the quotient from above
by a constant times \(e^a(1+a^2)|z(t)-z(s)|^2\).
This follows from the second angular derivative of
the kernel and the exact centered shift squares used above.
The upper bound is integrable against \(W\,d\nu(t)d\nu(s)\)
at every fixed \(r<1\). Thus the integrated loss in the
exact two-circle upper comparison has this quadratic
coefficient as well. In particular (LO4) gives strict
negative quadratic curvature for each nonzero bounded
balanced direction when arbitrary angular assignments
are admitted. The full quadratic angular loss on the
four-exponential control at \(r=.95\) exceeds \(.0004094\)
per unit squared amplitude, larger than its \(.00033881\)
phase-only upper coefficient from the midpoint comparison.

We claim that when the complement of \(G\) has sufficiently
small \(\nu\)-measure, the mixed quadratic is uniformly
at most \(-c\int w|z|^2\,d\nu\) on balanced \(z\),
for some \(c>0\). If not, take \(r_n\in I\),
\(G_n\) with \(\nu(G_n^c)\to0\), and normalized
\(h_n=\sqrt w z_n\) whose gains tend to or exceed zero.
Pass to a subsequence with \(r_n\to r\in I\),
\(1_{G_n}\to1\) almost everywhere and \(h_n\rightharpoonup h\).
Balance is weakly closed since \(1/\sqrt w\in L^2(\nu)\).
The normalized paired kernels converge in Hilbert–Schmidt
norm by dominated convergence. Their quadratic pairings
converge to the corresponding pairing of \(h\) because
the limit operator is compact.
The diagonal rows converge almost everywhere, and on
every compact subinterval of \(t>0\) they converge
uniformly on the good radii. The latter follows from
uniform integrability in \(s\) of both pair factors for
\(t\) in that compact interval. Equivalently, on each
such interval the diagonal divided by \(w\) is bounded
and converges by dominated convergence.
For completeness, write \(D_{G_n}/w=c_I'+j_n\) with
\(j_n\ge0\). On a compact subinterval, multiplication by
\(\sqrt{j_n}\) is uniformly bounded and tends strongly
to multiplication by its limit, so
\(\sqrt{j_n}\,h_n\) converges weakly there.
Weak lower semicontinuity and increasing compact intervals
give a diagonal liminf at least
\(\int(D/w)|h|^2\,d\nu+c_I'(1-\|h\|_2^2)\).

If the limiting diagonal integral is infinite this
contradicts the finite paired limit. Otherwise apply (LO4)
to \(h/\sqrt w\), which is balanced and has finite
\(D\)-norm. It bounds the limiting gain above by
\(-\gamma_I\|h\|_2^2-c_I'(1-\|h\|_2^2)<0\),
where \(\gamma_I>0\) follows from (LO4) and \(\sqrt t\ge w\).
This proves the claim without requiring convergence in
norm of the diagonal operators.

Choose \(L,U,\eta\) so that the omitted disk, exterior and
exceptional set together have sufficiently small radial measure.
The good concentrations are then in a fixed bounded interval.
Choose \(\delta\) in the angular basin so that the Taylor
error is less than the relative gap.
Nonconstant widths give strict loss; at constant widths
the equality condition follows from circular rearrangement
and the [common equal-width simplex characterization](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).
Finally \(\int |p-b|^2\,d\nu\le \eta\delta^2\) suffices for
the exceptional-set hypothesis by Markov's inequality.

## Replay

The directed checker verifies the explicit two-harmonic constants
and the fixed-profile angular reserve. The full-kernel and
Gaussian compact-band arguments are analytic.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_consecutive_two_harmonics.py
