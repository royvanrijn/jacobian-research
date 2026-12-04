# Localized order tests for three Gaussian interfaces

Fix \(0<\rho<1\). This comparison relates two ordinary
competitors, [selective Gaussian fiber rotations](THREE_CELL_CONDITIONAL_FIBER_ROTATIONS.md)
and [quantile stacks](THREE_CELL_JOINT_BORELL_STACKING.md).
Near a scalar source the two constructions give exactly
the same averaged infinitesimal test. For a general actual
maximizer the label-order calculation also gives a localized
bound on variation of its interface normals.

## Near-axis rotations of scalar interval colorings

Let \(f\) be an ordinary three-label coloring of the Gaussian
line with positive quotas. Assume its switching set is locally
finite and has polynomial counting growth. At each switch
\(x_j\), write \(D_j=e_{\mathrm{right}}-e_{\mathrm{left}}\).
Let \(c^2+d^2=1\), \(c,d>0\), and regard \(f(cu+dv)\) as a
planar partition. For bounded continuous \(\psi\), apply the
conditional angle \(\epsilon\psi(u)\) in the \(v,w\) plane,
where \(w\) is a new standard Gaussian coordinate. Write
\(S(\epsilon)\) for the resulting stability.
With \(K_\rho\) the ordinary bivariate Gaussian density,
\[
 \lim_{d\downarrow0}\frac{-S''(0)}{d^2}
 =\rho\sum_{j,k}K_\rho(x_j,x_k)\,
             D_j\cdot D_k\,[\psi(x_j)-\psi(x_k)]^2.         \tag{LO1}
\]
Every competitor preserves all three quotas exactly.

To prove (LO1), use (SR4) for the fibers of the planar
partition. The mixed Gaussian density derivative in the
fiber correlation parameter is its mixed spatial derivative.
Two integrations by parts for the scalar step functions
give the sum of products of label jumps, with each joint
density evaluated at
\(((x_j-cu)/d,(x_k-cu')/d)\). Thus after changing variables
in \(u,u'\), the normalized \(j,k\) term is
\[
 \frac{\rho}{c^2}D_j\cdot D_k\,\mathbb E_\rho
   \left[K_\rho\left(\frac{x_j-dV}{c},\frac{x_k-dV'}{c}\right)
   \left\{\psi\left(\frac{x_j-dV}{c}\right)-
          \psi\left(\frac{x_k-dV'}{c}\right)\right\}^2\right].
\]
The expectation of the density alone is exactly
\(c^2 K_\rho(x_j,x_k)\), because the sum of the two independent
correlated pairs with coefficients \(c,d\) is again a
standard pair of rate \(\rho\). Hence the normalized terms
are majorized absolutely by a constant times \(K_\rho(x_j,x_k)\).
Their absolute sum is finite under the counting hypothesis.
The derivative formula for infinitely many switches follows
by truncation. For fixed \(c,d\), truncating to finitely many
switches converges in Gaussian \(L^2\), and the differentiated
fiber operator has bounded multipliers \(m\rho^m\).
The same density majorant gives convergence of the endpoint
sum. Dominated convergence now proves (LO1).

For each total label order choose \(\psi(x_j)=+1\) if the
jump follows that order and \(-1\) otherwise. A bounded
continuous function interpolating these values exists since
the switching set is locally finite. Reversing the total
order leaves (LO1) unchanged, so average the three choices
of middle label. If two switches have the same unordered
label pair, their averaged coefficient
\(D_j\cdot D_k(\psi(x_j)-\psi(x_k))^2\) is zero for equal
orientation and \(-8\) for opposite orientation.
If they share just one label, let \(\sigma\) be the product
of that label's two signed jumps. The average is \(4/3\)
for \(\sigma=1\) and \(-8/3\) for \(\sigma=-1\).
Indeed the shared label is the middle one with probability
one third. These values are exactly minus one third of the
coefficients of (BS8) and (BS9).
Thus the average normalized \(S''(0)\) is
\(L'_0(f)>0\) in the limit. At some sufficiently small
positive \(d\), at least one order gives \(S''(0)>0\).
The stability is even in \(\epsilon\) by reversing \(w\).
A small nonzero angle therefore improves it strictly.

For a compact edit retain the same angle only at auxiliary
radius \(\sqrt{v^2+w^2}\le R\), using (SR5).
The rotation preserves the base and auxiliary radius, so
balance remains exact. Its stability converges to the
untruncated improved value by the changed-mass bound.
Moreover the same fixed transformation improves all
ordinary planar partitions in a Gaussian label neighborhood
of this source. In fact if its gain at the source is
\(\Delta>0\), the gain at label mismatch probability
\(\delta\) is at least \(\Delta-4\delta\), since both the
source and the rotated output change on mass at most
\(\delta\). This gives a compact resampling witness in an
ordinary planar neighborhood of every such scalar coloring.

## Localizing the order test on actual interfaces

Let \(A\) be an actual balanced three-cell maximizer.
Use the tagged Gaussian interface measures \(\nu_e\),
oriented normals \(N_e\), label differences \(D_e\), and
relative Gaussian kernel \(M_\rho\) of (AR1).
Write \(c_{ef}=(D_e\cdot D_f)N_e(x)\cdot N_f(y)\) and let
\(b_{ef}=2\) for the same unordered pair and \(1/3\) for
different pairs. For any bounded nonnegative cutoff
\(\chi\) on the tagged interfaces,
\[
 \begin{split}
 \sum_e\iint_{e\times e}
     M_\rho\,\chi(x)\chi(y)|N_e(x)-N_e(y)|^2\,d\nu_e(x)d\nu_e(y)
 \ \le\;& \sum_{e\ne f}\iint_{e\times f}
     M_\rho\,\chi(x)\chi(y)\,[c_{ef}-1/3]\,d\nu_e(x)d\nu_f(y)\\
 &+\frac12\sum_{e,f}\iint_{e\times f}
        M_\rho\,c_{ef}\,(\chi(x)-\chi(y))^2\,d\nu_e(x)d\nu_f(y).
 \end{split}                                                     \tag{LO2}
\]
The cutoff can in particular be a common spatial function.
This requires no connectedness or normal graph hypothesis.

Use the stability form \(L=a/\rho-K\succeq0\) and translation
kernel \(L(v\cdot N)=0\) from
[the interface second variation (AR1)](GAUSSIAN_MAXIMIZER_ADJACENCY_NORMAL_RANK.md).
For one total label order choose \(s_e=\pm1\) according
as the orientation of \(D_e\) follows or opposes that order.
Test \(L\) on the scalar speed \(\chi s_e\), whose local term
is \(\sum_e\int(a_e/\rho)\chi^2d\nu_e\). Average over the
orders. The resulting interaction coefficient is
\((D_e\cdot D_f)\mathbb E(s_e s_f)=b_{ef}\), including for
different edges with a common label. Testing the translation
equations in the coordinate directions and summing gives
\[
 a_e(x)/\rho=\sum_f\int M_\rho(x,y)c_{ef}(x,y)\,d\nu_f(y)
\]
for almost every point on that interface. Insert this identity
in the local term and symmetrize \(\chi(x)^2\) with
\(\chi(y)^2\). The difference from \(\chi(x)\chi(y)\) is
\((\chi(x)-\chi(y))^2/2\). For the same edge
\(2-c_{ee}=|N_e(x)-N_e(y)|^2\). This gives (LO2).
All signed integrals are absolutely convergent by the
weighted kernel bounds in (AR1).

A label-plane choice strengthens (LO2). Take an orthonormal
basis \((e_a)\) of the centered label plane. Test \(L\) on
\(\chi(D_e/\sqrt2)\cdot e_a\) and sum over \(a\).
The local terms again add to the same weighted norm.
The interaction coefficient is now
\[
             \frac12(D_e\cdot D_f)^2,
\]
which equals two on a single pair and \(1/2\) across
different pairs. Consequently (LO2) holds with \(1/2\)
in place of \(1/3\), with the same cutoff charge. For
\(\chi=1\) this comparison is saturated by the simplex:
its physical unit normals are the label-plane vectors
\(D_e/\sqrt2\) under an isometry, so the two tests are
translation zero modes. This comparison therefore retains
the reference geometry's exact cross-interface coefficient.
A proof for an arbitrary maximizer still needs control
of how the different interface pairs contribute to the
signed cross term.

One may bound the right side by a nonnegative expression
using \(c_{ef}-1/2\le1/2\) in the label-plane version and
\(|c_{ef}|\le|D_e\cdot D_f|\) in the cutoff charge.
For instance suppose \(E,F\) are disjoint pieces of one
interface, \(\chi=1\) on both, and
\(|N_e(x)-N_e(y)|\ge\eta\) almost everywhere on \(E\times F\).
Then \(2\eta^2\iint_{E\times F}M_\rho\) is a lower bound
on the left side. If the support of \(\chi\) meets only
that pair, the first sum on the right vanishes. This
gives a comparison of competing interface orientations
against a cutoff cost, with no topological separation
required between \(E\) and \(F\).
Obtaining a sharp enough cutoff or exterior estimate for
every nonsimplex maximizer remains open.

## A sharp angle criterion for simplex rigidity

Suppose an actual balanced three-cell maximizer satisfies
\(c_{ef}(x,y)\le1/2\) for almost every pair on different
interfaces. Then it is the simplex.

In the label-plane version of (LO2) set \(\chi=1\). Its
nonnegative left side is at most a nonpositive right side.
Thus each interface has a constant oriented normal,
by strict positivity of \(M_\rho\). Complete adjacency
and equality force \(c_{ef}=1/2\) for every pair of
different interfaces. The Gram matrix of the three
constant normals is therefore the Gram matrix of the
centered label-plane vectors \(D_e/\sqrt2\).
There is an isometry \(O\) from that plane onto the active
plane with \(N_e=O D_e/\sqrt2\).

Let \(v_i\) be the negative images under \(O\) of the standard
label vertices projected to the centered plane. With the
outward orientation from (AR1), \(v_j-v_i=\sqrt2N_e\)
on the \(ij\) interface. Hence the distributional derivative
of \(F=\sum_i v_i1_{A_i}\) is a positive symmetric
matrix measure, with summands
\(\sqrt2 N_eN_e^{\mathsf T}\) against ordinary surface measure.
Convolving gives smooth bounded curl-free vector fields
with positive semidefinite derivatives. Their potentials,
normalized to vanish at the origin, are convex and
uniformly Lipschitz. A locally uniform limit has gradient
\(F\). A convex function with these three gradient values
is the maximum of three affine functions with slopes
\(v_i\): the supporting planes with the same slope agree,
and their supporting values agree with the function on
the full-measure differentiability set.
Thus the cells are the affine winners of regular simplex
slopes. Their three intercepts must coincide by balance.
In fact the Gaussian scores of the simplex slopes have
the distribution of independent equal-variance Gaussian
scores with their common mean subtracted. Swapping the
two scores for a pair of different intercepts sends
every winner of the lower intercept to a winner of the
higher one, and strict inclusion follows on an open set
where the scores are close and the third score is low.
The balanced affine winners are therefore centered
simplex sectors.

In particular a nonsimplex maximizer must have
\(c_{ef}>1/2\) on a set of positive product surface
measure across two different interfaces. The inequality
is sharp at the simplex and remains an open restriction
on nonflat candidates.

## A three-sign bound for reversal of projected normals

Use cyclic edge orientations, so \(D_e\cdot D_f=-1\)
for \(e\ne f\). Fix a direction \(v\), put \(p_e=v\cdot N_e\),
and write
\[
 X_{ef}=\iint_{e\times f} M_\rho\, |p_e(x)p_f(y)|\,d\nu_e(x)d\nu_f(y),
 \qquad
 Y_{ef}=\iint_{e\times f} M_\rho\, p_e(x)p_f(y)\,d\nu_e(x)d\nu_f(y).
\]
The three sign choices in (AR1) give
\[
 \sum_e(X_{ee}-Y_{ee})+\sum_{e<f}(X_{ef}+Y_{ef})
                     \le 2\min_{e<f}X_{ef}.                 \tag{LO4}
\]
Indeed \(p\) is a translation zero mode. A field
\(\epsilon_e|p_e|\) has the same local quadratic term.
Choose the signs with their one equal-sign pair at the
least cross interaction, so that its interaction term
is \(2\sum_e X_{ee}+2\sum_{e<f}X_{ef}-4\min_{e<f}X_{ef}\).
The comparison with the translation gives (LO4).
The two sums on the left are nonnegative. In particular
if one interface is flat, projection perpendicular to its
normal forces the projected normals of each other pair to
have a fixed sign, with the two signs opposite when both are
nonzero. At the simplex (LO4) is saturated for every \(v\):
its three cyclic normal projections sum to zero, and its
cross-interface kernel integrals are equal by symmetry.

## The label-plane surface interaction

For an ordinary planar three-cell partition with pair
interface measures \(\nu_e\), define its label-plane
surface interaction
\[
 \mathcal L_\rho(A)=2\sum_e\iint_{e\times e}M_\rho\,d\nu_e\,d\nu_e
                +\sum_{e<f}\iint_{e\times f}M_\rho\,d\nu_e\,d\nu_f .
\]
At an actual maximizer the label-plane test gives
\[
                   S'_\rho(A)\ge\mathcal L_\rho(A),
              \qquad S'_\rho(T)=\mathcal L_\rho(T).            \tag{LO5}
\]
Indeed the local term of the test with \(\chi=1\) is
\(\sum_e\int a_e/\rho\,d\nu_e=S'_\rho(A)\), using
the [interface derivative identity](THREE_CELL_ADAPTIVE_AT_NOISE_MAXIMIZERS.md).
The weighted interaction in the test is \(\mathcal L_\rho\),
and the test is saturated by the simplex translation modes.

## Comparison for three centered interface arms

Suppose each of the three different unordered interface pairs
contains an injective arc starting at the origin and extending
to infinity. Each arc must be locally rectifiable and agree
with the corresponding tagged interface up to a set of zero
length. Additional interface components are allowed. Then
\[
             \mathcal L_\rho(A)\ge\mathcal L_\rho(T)
                    \quad(0<\rho<1),                              \tag{LO6}
\]
with equality only for the regular centered tripod as a
partition, up to rotation, relabeling and null sets. In
particular no nonsimplex right contact has these three arms,
by (LO5) and the right-contact derivative inequality.

Parameterize the chosen arcs by length, as \(X_i(t)\) for
\(t\ge0\), \(1\le i\le3\). All pair contributions are
nonnegative, so discarding the other components gives a
lower bound. The Gaussian kernel times the two Gaussian
surface densities, at points \(x,y\), is
\[
 \frac1{(2\pi)^2(1-\rho^2)}
 \exp\left(-\frac{(1-\rho)(|x|^2+|y|^2)+\rho|x-y|^2}
                   {2(1-\rho^2)}\right).
\]
On each individual arc, \(|X_i(t)|\le t\) and
\(|X_i(t)-X_i(s)|\le |s-t|\). Thus its self interaction
is at least that of a straight ray. Equality forces
\(|X_i(t)|=t\) almost everywhere, hence everywhere by
continuity. Since the curve has unit speed, equality in
the length bound on \([0,t]\) forces the arc there to be
a straight segment. Therefore each equality arc is a ray.

For \(0<t<s\) put \(a_i=X_i(t)/t\),
\(k=s-t\), \(b_i=(X_i(s)-X_i(t))/k\), and
\(\bar a=\tfrac13\sum_i a_i\). All \(a_i,b_i\) have norm
at most one. Let \(\mathbb E_{i\ne j}\) be the uniform
average over the six ordered different pairs. The
different-arc squared distances satisfy
\[
 \begin{split}
 \mathbb E_{i\ne j}|X_i(t)-X_j(s)|^2
  &=t^2\mathbb E_{i\ne j}|a_i-a_j|^2
    +k^2\mathbb E_j |b_j|^2
    -2tk\mathbb E_{i\ne j}(a_i-a_j)\cdot b_j\\
  &\le 3t^2+k^2+3tk=t^2+s^2+ts.                                 \tag{LO7}
 \end{split}
\]
Here \(\mathbb E_{i\ne j}|a_i-a_j|^2
=3(\mathbb E_i|a_i|^2-|\bar a|^2)\le3\).
For a fixed \(j\) the mean of \(a_i-a_j\) over \(i\ne j\)
is \(3(\bar a-a_j)/2\). Cauchy–Schwarz gives
\(\mathbb E_j|a_j-\bar a|\le1\), proving the estimate for
the mixed term. The limiting cases \(t=s\) or \(t=0\)
also hold.

The bound in (LO7) is the common squared distance for
different rays of a regular tripod. The mean sum of the
two squared radii is at most \(t^2+s^2\). Jensen's
inequality for the exponential therefore bounds the sum
of the six different-arc kernels below by the regular
tripod sum at \((t,s)\). Exchange \(t,s\) for the other
half of the integration domain. This proves (LO6).

For equality the self comparisons already give three rays.
When their unit directions have nonzero sum, the first
term of (LO7) is strict for \(t>0\). Three unit directions
summing to zero are the regular tripod. Every positive-length
extra interface strictly increases the interaction since the
kernel is positive. The labels are constant almost everywhere
in each open sector when there are no other interfaces of
positive length: the cell indicators have zero distributional
derivative there. The three distinct interface pairs then
identify the three different labels.

The same comparison holds if some tags repeat, provided
the three arcs are pairwise disjoint up to sets of zero
length and each lies in one fixed tag. Treat them as
distinct in the lower bound. If a tag repeats, the
true cross coefficient for that pair of arcs is larger,
and the excess is strict by positivity of the kernel.

This comparison covers centered polar graphs with arbitrary
slopes and angles and allows the arms themselves to backtrack.
An origin away from the three arms, or the absence of one
unbounded arm of its own label pair, falls outside (LO6).
Controlling these possibilities for an arbitrary actual
right-contact maximizer remains open.

### Finite-arm form

The same argument tests arcs that terminate. Suppose each
tagged interface contains such an arc of length at least \(R\)
from the origin. Put \(u_i(t)=t^2-|X_i(t)|^2\) and
\(\bar X(t)=\tfrac13\sum_i X_i(t)\). Write \(c_0=(2\pi
\sqrt{1-\rho^2})^{-1}\), let \(K_\rho\) be the bivariate
standard Gaussian density, and set
\(K_\times(t,s)=K_\rho(t,s)\exp[-3\rho ts/(2(1-\rho^2))]\).
Then
\[
\begin{split}
 \mathcal L_\rho(A)-\mathcal L_\rho(T)\ \ge{}&
 -18c_0[1-\Phi(R)]\\
 &+\frac{2c_0}{1+\rho}\sum_i
      \int_0^R u_i(t)\int_0^R K_\rho(t,s)\,ds\,dt\\
 &+\frac{9c_0\rho}{2(1-\rho^2)}
       \int_{[0,R]^2}K_\times(t,s)|\bar X(\min(t,s))|^2\,dt\,ds .
                                                                  \tag{LO9}
\end{split}
\]
To obtain the second term, retain the two nonnegative
radial defects in the self comparison and use
\(e^z\ge1+z\). For the third term the first summand in
(LO7) saves at least \(3|\bar X(t)|^2\) for \(t\le s\);
use this in Jensen's inequality for the different-arc
kernels, again followed by \(e^z\ge1+z\).
The missing reference tail consists of six copies of
the self-ray integral and three copies of the smaller
cross-ray integral outside \([0,R]^2\) in the positive
quadrant. Each is at most \(2c_0[1-\Phi(R)]\), by the
union bound on the two Gaussian radial variables.
This proves (LO9). In particular terminating arms can
serve as a strict right-contact exclusion when their
measured stress gain exceeds the explicit tail.

There is also a test for a displaced common apex \(a\).
Define the defects in (LO9) using \(X_i(t)-a\) in
place of \(X_i(t)\). Add \(\mathcal L_\rho(T)\) to the
right-hand side of (LO9), then multiply the resulting
lower bound on \(\mathcal L_\rho(A)\) by
\[
             \exp\left(-\frac{|a|^2+2|a|R}{1+\rho}\right).
\]
Indeed the two arc coordinates relative to \(a\) have
norms at most \(R\); the common translation changes only
the two squared radii in the exponent. This gives
exclusions with a finite apex tolerance when the centered
test has a strict positive margin.

## Effective proximity from three long arms

Let \(J=[l,u]\subset(0,1)\), \(D=1-u^2\), and \(R\ge2\).
Suppose \(A\) is balanced with \(\mathcal L_\rho(A)\le
\mathcal L_\rho(T)\) for \(\rho\in J\). It contains three injective fixed-tag arcs of length
at least \(L\) from a common apex \(a\), with \(p=|a|\le1\).
The arcs are pairwise disjoint up to sets of zero length.
Set
\[
 \Delta=\frac{D}{R+1},\qquad c=\frac{\Delta e^{-(R+p+\Delta)^2/(2D)}}{(2\pi)^2},\qquad
 c_*=\frac{e^{-(R+1)^2/(1+l)-u/(2D)}}{(2\pi)^2},\qquad
 B=\frac{18}{2\pi\sqrt D}\big(p+1-\Phi(L)\big).
\]
Choose \(Q\ge3\) such that
\((2\pi)^{-2}D^{-1}e^{-(Q-1)^2/(1+u)}\le c_*/2\)
and assume \(L\ge Q+1\). Put
\[
 \begin{split}
 b_0&=(2\pi)^{-2}e^{-2Q-3-1/(2D)-(Q+1)^2/(1+l)},\\
 b_1&=(2\pi)^{-2}e^{-6-8/D},\\
 v&=2\sqrt{B/b_0},\qquad
 \xi=3\left(v+2\sqrt{B/(9lb_1)}\right),\\
 w&=p+v+8Q\xi,\qquad
 E=4Rw+\frac{8RB}{\min(c,c_*)}.
 \end{split}
\]
If \(\xi\le1/100\) and \(E<(1-e^{-R^2/2})/3-1/6\),
then the label distance to some rotated and relabeled
simplex satisfies
\[
                     d_3(A)\le E+e^{-R^2/2}.                 \tag{LO11}
\]

Write \(X_i(t)=a+V_i(t)\) for the chosen length
parameterizations up to time \(L\). The planar Gaussian
surface kernel \(K(x,y)\) satisfies
\[
 K(X_i(t),X_j(s))\ge
             e^{-p(p+t+s)/(1+\rho)}K(V_i(t),V_j(s)).
\]
The distance term in the exponent is unchanged, and the
radial bound follows from \(|V_i(t)|\le t\).
Apply (LO6) and (LO7) to the \(V_i\), using the
coefficient for distinct tags between arcs. Use as reference the
centered tripod on \([0,L]^2\) with the exponential factor
on the right. Every self comparison and every summed
cross comparison has nonnegative excess over that
reference. All other interactions have positive
coefficients. The part of the unweighted reference
discarded beyond \([0,L]^2\) contributes at most
\(18(2\pi\sqrt D)^{-1}[1-\Phi(L)]\).
On the retained reference, the loss from the exponential
factor is at most \(18(2\pi\sqrt D)^{-1}p\). Indeed
\(1-e^{-p(p+t+s)/(1+\rho)}\le p(1+t+s)\), and the
bivariate Gaussian integral of \(1+t+s\) in the positive
quadrant is less than two, for either reference kernel
after removing its common factor. Thus the sum of all
the excesses and extra interactions is at most \(B\).

On \([Q,Q+1]^2\) the exponent cost of the aligned
reference, before translation, is
\((t-s)^2/(2(1-\rho^2))+ts/(1+\rho)\). The weighted
density is therefore at least \(b_0\). Retain the term
\(t^2-|V_i(t)|^2\) in the exponent, with coefficient
\(1/(2(1+\rho))\), and use the self-kernel weight two.
The excess is at least
\(\frac{b_0}{2}\int_Q^{Q+1}[t^2-|V_i(t)|^2]\,dt\).
The function \(t-|V_i(t)|\) is nonnegative and
nondecreasing by the Lipschitz bound. Hence
\(\delta_i=Q-|V_i(Q)|\le2B/(b_0Q)\).
For \(\tau_i=V_i(Q)/|V_i(Q)|\),
projection onto \(\tau_i\) gives
\[
         |V_i(t)-t\tau_i|^2\le2t\delta_i\le v^2
                      \qquad(0\le t\le Q).
\]
Here the smallness hypothesis on \(\xi\) ensures
\(\delta_i<Q\). The weighted reference cross density on
\([1,3/2]\times[2,3]\) is at least \(b_1\) by its
explicit exponent. The cross excess there bounds
\((9lb_1/2)\int_1^{3/2}|\bar V(t)|^2dt\) as in
(LO9). There is a time \(t_0\) in that interval with
\(|\bar V(t_0)|\le2\sqrt{B/(9lb_1)}\). Thus
\(|\sum_i\tau_i|\le\xi\).
The three directions are within distance \(8\xi\)
of a regular triple in a common rotation: the pair dot
products differ from \(-1/2\) by at most
\(\xi+\xi^2/2\). The inverse cosine has derivative
bounded by two on these intervals, and the second and
third directions must occupy opposite choices of side
from the first. The portions of the actual arcs with
\(t\le Q\) lie within distance \(w\) of the three
reference rays.

For a return \(X_i(t)\in B_R\) at \(Q\le t\le L\), pair
it with \(s\in[t-1,t]\) on its own arc. The actual
density is at least \(c_*\), since both radii are at
most \(R+1\) and the points are within distance one.
The weighted reference density is at most \(c_*/2\)
by the choice of \(Q\), using the term \(ts/(1+\rho)\)
in its exponent. The total returning length costs
at least \(c_*\) times its length using the self
coefficient two. Unselected length in \(B_R\) costs
at least \(c\) times its length in interactions with the
first length-\(\Delta\) segment of any chosen arc, using both orders of the pair. The factor
\(\Delta\) is the segment length, and its points lie in
\(B_{p+\Delta}\). Their sum is bounded by
\(2B/\min(c,c_*)\).

Intersect each regular reference sector with \(B_R\) and
the two halfplanes obtained by shifting its supporting
lines inward by \(2w\). The omitted Gaussian mass is
at most \(4Rw\) in total. The three resulting convex
sets avoid the early arcs. The two bounding rays are
at least \(2w\) away, and the distance from the third
ray to a point in the sector is its radius. Only the
return and unselected interfaces can contribute perimeter
in these subsets. On each convex subset \(\Omega\),
\(\int_\Omega |g-g_\Omega|\le4\operatorname{diam}(\Omega)
|Dg|(\Omega)\) for a bounded-variation function \(g\).
For smooth functions integrate along segments between
two independently uniform points of \(\Omega\). On the
first half use the first endpoint for change of variables
and on the second half use the second. Both Jacobians
are at least \(1/4\). Approximation proves the inequality
for indicators. Sum over labels, use
\(\sum_i m_i^2\le(\max_i m_i)|\Omega|\) for the Lebesgue
label masses \(m_i\), and bound the Gaussian density
by \((2\pi)^{-1}\). The Gaussian mass not assigned
to the Lebesgue majority in its subset is at most
\(8RB/\min(c,c_*)\) in total. Every majority label therefore
occupies Gaussian mass at least
\((1-e^{-R^2/2})/3-E>1/6\).
Balance forces the majorities to be distinct.
Add the Gaussian mass outside \(B_R\) to prove (LO11).

For a right contact (LO5) yields the stress hypothesis.
Given the
[local label-distance radius (DL1)](GAUSSIAN_SIMPLEX_DIMENSION_FREE_LOCAL_GROWTH.md), take
\(R\) so the exterior Gaussian mass is smaller than
half that radius, then enforce the explicit tests above
by taking \(p\) small and \(L\) large. This supplies
finite-arm and apex bounds for any band with a supplied
local radius (LO10).

## Long arms and contraction of phases

Fix a compact correlation band \(J=[l,u]\subset(0,1)\)
and a ball radius \(D>0\). Suppose a planar partition has
\(\mathcal L_r(A)\le\mathcal L_r(T)\) at \(r\in J\)
and three disjoint fixed-tag arcs of length at least \(L\)
from the origin, as in (LO6). There is a radius \(M\),
depending on \(D,J\), such that
\[
  \sup_{M\le |z|\le rL}\min_i |A_i\cap B_D(z)|\longrightarrow0
                    \qquad(L\to\infty) .                  \tag{LO12}
\]
The inner measure is ordinary planar area. Convergence is
uniform over the partitions and rates with the given
hypotheses.

For actual balanced maximizers, (PP2) puts uniformly
positive area of all three labels in \(B_D(rx)\) at
each genuine triple junction \(x\), for one fixed \(D\)
on the band. Thus sufficiently long selected arms at a
right contact leave no genuine triple junction with
\(M/r\le |x|\le L\). If the shortest of three centered
arms terminates at a genuine junction at length \(L\),
its endpoint has radius at most \(L\), and the estimates
below make its radius grow with \(L\).
Consequently such a terminating arm has bounded length at
a right contact. The bound uses the source area recurrence
and the stress inequality directly.
[Contracted source windows at triple points (PP2)](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#contractive-recentering-and-isolated-ends)

It suffices first to work on a subband with
\(u<\sqrt{(1+l)/2}\), and then to use finitely many such subbands.
Choose \(q\) strictly between \(\max(u,1/2)\) and
\(\sqrt{(1+l)/2}\). Write \(G_r\)
for the Gaussian joint density on the pair of physical endpoints.
Discard interfaces outside the three selected arcs but retain
their contribution as a nonnegative error \(E_{\rm ext}\).
The comparison on the square \([0,L]^2\) in (LO6) and (LO7)
gives the budget
\[
  E_{\rm self}+E_{\rm cross}+E_{\rm ext}
        \le B_L:=18(2\pi\sqrt{1-u^2})^{-1}[1-\Phi(L)].       \tag{LO13}
\]
Here \(E_{\rm self}\) is twice the integral of each arc's
self density minus the matching straight-ray density,
\(E_{\rm cross}\) is the corresponding summed cross-ray
excess, and \(E_{\rm ext}\) contains all terms with at least
one unselected endpoint. Each term is nonnegative. Repeated
tags, if present, only add nonnegative energy. All estimates
below are uniform on the chosen subband.

The prefixes \(0\le t\le qL\) lie within \(o(1)\) of three
unit-speed rays with angles \(120^\circ+o(1)\). For details,
put \(\delta_i=qL-|X_i(qL)|\). The radial defect \(t-|X_i(t)|\)
is nondecreasing. On \([qL,qL+1]^2\) the reference density
is bounded below by \(c\exp[-(qL+1)^2/(1+r)]\) with \(c>0\)
uniform, since \(|t-s|\le1\). Retaining the radial defect
in the exponential as in (LO9) gives
\[
   \delta_i\le \frac{C B_L}{qL}
                       \exp\left(\frac{(qL+1)^2}{1+r}\right).
\]
Since \(q^2/(1+l)<1/2\), this tends to zero exponentially in
\(L^2\). Put \(\tau_i=X_i(qL)/|X_i(qL)|\), well-defined for
large \(L\). The function \(t-X_i(t)\cdot\tau_i\) is
nondecreasing and equals \(\delta_i\) at \(qL\), so
\[
 \sup_{0\le t\le qL}|X_i(t)-t\tau_i|
               \le (2qL\delta_i)^{1/2}=:\eta_i .
\]
On the fixed rectangle \([1,3/2]\times[2,3]\), retain the
nonnegative mean-position defect from (LO7), as in (LO9).
Since the reference cross density has a positive uniform
lower bound on this rectangle, there is a \(t\in[1,3/2]\)
with \(|\sum_i X_i(t)|\le C\sqrt{B_L}\).
Hence \(|\sum_i\tau_i|\le C\sqrt{B_L}+\sum_i\eta_i=o(1)\).
For any distinct \(i,j\), the identity
\(\tau_i+\tau_j=-\tau_k+\sum_h\tau_h\) then gives
\(\tau_i\cdot\tau_j=-1/2+o(1)\).

For a possible endpoint \(p=X_1(L)\), the Lipschitz bound
gives
\[
 |p|\ge |X_1(qL)|-(1-q)L\ge (2q-1)L-\delta_1 .
\]
This diverges uniformly as \(L\to\infty\).

Take any \(z\) with \(M\le |z|\le rL\), and put \(B=B_D(z)\).
For large \(L\) the ray angles are bounded below by
\(\pi/2\), and each prefix is within distance one of
its ray. If the ball meets two of the ray neighborhoods
of width one, points on the two rays lie in \(B_{D+1}(z)\).
Their squared distance is at least the sum of their
squared radii, since their angle is obtuse. Thus their
distance is at least \(\sqrt2(|z|-D-1)\) and at most
\(2(D+1)\), which is impossible if \(M=4(D+1)\).
For \(x,y\in B\) the actual density satisfies
\[
       G_r(x,y)\ge c_D
          \exp\left(-\frac{(rL+D)^2}{1+r}\right)=:g_L,
\]
because \(|z|\le rL\) and \(|x-y|\le2D\). Let \(m\) be the total
unselected length in \(B\). The weights on all pair products
are at least \(1/2\), so \(g_L m^2/2\le E_{\rm ext}\le B_L\).
Also for returning portions of a selected arc, define
\[
 S_i=\{t\in[qL,L]:X_i(t)\in B\}.
\]
On \(S_i\times S_i\) the actual self density is again at least
\(g_L\). The reference self density is at most
\(C\exp[-q^2L^2/(1+r)]\), which is at most \(g_L/2\) for
large \(L\) since \(q>u\). Integrating the self excess shows
\(g_L|S_i|^2\le B_L\). Both \(m\) and the three returning
lengths tend to zero uniformly, since
\(r^2/(1+r)<1/2\) uniformly on the compact band.

If no selected prefix reaches \(B\), its total interface length
tends to zero. Otherwise the selected prefixes in \(B\) lie in
a strip of width \(2\max_i\eta_i\) around the supporting line of
one ray. The removed strip area is at most \(4D\max_i\eta_i\).
The two open caps left by removing the strip are convex, and
only returning or unselected interface portions meet their
interiors. On a bounded convex set \(\Omega\), integration along
segments gives
\(\int |f-f_\Omega|\le4\operatorname{diam}(\Omega)|Df|(\Omega)\);
the same inequality applies to finite-perimeter indicators
by approximation, as in (LO11). Thus within each cap a
single majority label occupies all but at most \(8D\) times
its internal interface length. At least one of the three labels
has area in \(B\) at most
\[
        4D\max_i\eta_i
            +8D\left(m+\sum_i|S_i|\right)=o(1).
\]
The case with no prefix follows by using the whole ball as one
convex piece. This proves (LO12).

All constants here can be taken from explicit Gaussian density
bounds, the normal tail, and the prescribed \(D\) and source area lower bound. The
argument only needs pointwise recurrence of incident label
area at contracted centers. It does not impose connectedness
on any label or require that source wall tags agree in advance.

## Common-endpoint restriction for the surface interaction

Write \(\vartheta=\sqrt\rho\) and \(d_0=1-\rho\).
For a shared reveal \(z\), let \(\ell_e(z)\) be the Gaussian
interface length of edge \(e\) after translating by
\(-\vartheta z\) and dividing by \(\sqrt{d_0}\).
Factoring the OU kernel and changing variables on each
interface gives \(T_\vartheta\nu_e(z)=d_0^{-1/2}\ell_e(z)\).
Consequently
\[
 \mathcal L_\rho(A)=d_0^{-1}\mathbb E_z
      \left[2\sum_e\ell_e(z)^2+\sum_{e<f}\ell_e(z)\ell_f(z)\right].
                                                                  \tag{LO8}
\]
Optimizing the bracket at each fixed conditional set
of masses separately admits a strict improvement over
the shifted simplex whenever its apex is nonzero.
For a shifted tripod with apex \(a\),
the ray length in direction \(\tau_e\) is
\((2\pi)^{-1}e^{-|a|^2/2}\int_0^\infty
 e^{-t^2/2-t\,a\cdot\tau_e}\,dt\).
These three lengths are unequal unless \(a=0\).
The three tensions in the first variation of the
bracket are \(w_e=3\ell_e+\sum_f\ell_f\).
Hence the vector \(\sum_e w_e\tau_e\) is nonzero.

To make a same-mass variation, move the apex in that
vector's direction with a smooth field of bounded
amplitude supported in a disk of radius \(\delta\) at
the apex. The derivative of the weighted length is
\(-\phi_2(a)\sum_e w_e\tau_e\cdot V(a)+O(\delta)\),
by integration by parts on the outgoing rays. The
bulk integrals are \(O(\delta)\) because the
amplitude and the Gaussian derivatives are bounded
on the disk. Its two independent mass derivatives
are also \(O(\delta)\). Use supported normal
variations on two different rays away from the disk
to repair the masses. Their incidence vectors span
the mass plane, so the implicit function theorem
gives exact masses and repair derivatives \(O(\delta)\).
Their contributions to the stress derivative are
\(O(\delta)\) as well. At sufficiently small
\(\delta\) the resulting variation strictly decreases
the bracket. Thus a sharp comparison based on (LO8)
needs consistency between the conditional windows
of one endpoint partition.

The [optimized normal sign interaction](THREE_CELL_ABSOLUTE_INTERFACE_SIGN_COMPARISON.md)
uses different weights. Its unconstrained geometric
minimum fails at \(393/500\) under a small radial twist.

## Compact Gaussian flows for transverse normal speeds

An exact volume-preserving implementation is available for
compactly supported normal tests. For a smooth compactly
supported base vector field \(B(x)\) and even smooth
compactly supported \(\chi_0(w)\), use the field on the
lifted space
\[
 \left(\big[w\chi_0(w)-\chi_0'(w)\big]B(x),
              \ \chi_0(w)\operatorname{div}_{\gamma} B(x)\right).
                                                               \tag{LO3}
\]
Here \(\operatorname{div}_{\gamma}B=\operatorname{div}B-x\cdot B\).
Taking the Gaussian divergence in the two blocks gives
opposite terms that cancel. The smooth compact field flows
globally and preserves Gaussian measure by the continuity
equation. Its normal speed on a cylindrical interface is
\([w\chi_0(w)-\chi_0'(w)]B\cdot N\).
Thus the cutoff displacement of the transverse linear
mode can be realized by a genuine ordinary compact auxiliary
edit, with exactly fixed Gaussian masses throughout the
flow. Taking cutoffs equal to one on increasing intervals
recovers the linear mode in Gaussian \(L^2\).
