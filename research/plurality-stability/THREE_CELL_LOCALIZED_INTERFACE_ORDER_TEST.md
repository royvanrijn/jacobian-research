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

## A positive stress comparison in a centered polar chart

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

Suppose the three interfaces are radial graphs with
angles \(2\pi j/3+h_j(r)\), \(0<r<\infty\), in one fixed
orientation. After choosing it, assume
\[
 |h_j(r)|\le\pi/12,\qquad
 \sup_{j,r}|r h_j'(r)|\le A,\qquad
             (1+A^2)^{3/2}<\frac{1+\rho}{2\rho},             \tag{LO6}
\]
where the functions are locally continuously differentiable.
Then \(\mathcal L_\rho(A)\ge\mathcal L_\rho(T)\), with
equality only for the regular centered tripod.
The angular bound in (LO6) can be omitted if the three
functions \(h_j\) coincide. In particular a nonsimplex
right contact cannot have this polar geometry: (LO5) would
give \(S'_\rho(A)>S'_\rho(T)\), contrary to the necessary
right-contact derivative inequality.

For the proof put \(d=1-\rho^2\) and
\(\kappa=\rho rs/d\). After including the two Gaussian
surface weights, the kernel for two aligned radial
coordinates is a positive common multiple of the
one-dimensional joint density \(K_\rho(r,s)\).
On a single graph with angle correction \(h\) its multiplier
is
\[
    \ell(r)\ell(s)\exp\big(-\kappa[1-\cos(h(r)-h(s))]\big),
              \qquad \ell(r)=\sqrt{1+r^2 h'(r)^2}.
\]
Write \(b(r)=r^2h'(r)^2\) and \(B=1+A^2\).
The multiplier minus one is bounded below by
\[
           \frac{b(r)+b(s)}{2\sqrt B}
                    -\frac{B\kappa}{2}(h(r)-h(s))^2.         \tag{LO7}
\]
Use the length lower bound
\(\ell(r)-1\ge b(r)/(2\sqrt B)\), the bound
\(\ell(r)\ell(s)\le B\), and \(1-e^{-x}\le x\).
For \(r<s\), Cauchy–Schwarz with weight \(t^2\) gives
\[
 rs\,|h(r)-h(s)|^2\le (s-r)\int_r^s b(t)\,dt .
\]
Also
\[
 \int_{-\infty}^t\int_t^\infty (s-r)K_\rho(r,s)\,ds\,dr
                           =(1-\rho)\phi(t).
\]
To see this integrate
\((s-r)K_\rho=(1-\rho)(\partial_r-\partial_s)K_\rho\);
the two terms on the boundary at \(t\) add to \(\phi(t)\).
Over \(0<r<t<s\) the integral is at most that value.
Meanwhile the positive-ray row is
\(\int_0^\infty K_\rho(t,s)\,ds
=\phi(t)\Phi(\rho t/\sqrt d)\ge\phi(t)/2\).
After integrating (LO7), the single-ray contribution minus
its reference value is at least the common positive
kernel constant times
\[
 \left(\frac1{2\sqrt B}-\frac{B\rho}{1+\rho}\right)
                      \int_0^\infty b(t)\phi(t)\,dt .
\]
It is positive for every nonconstant \(h\).

For the different-interface terms fix \(r,s\) and sum over
all ordered different pairs. The six angles can be written
as the three cyclic forward gaps from radius \(r\) to \(s\)
and those from \(s\) to \(r\), since cosine is even.
Including the wraparound, their sum is \(4\pi\).
Under the angular bound in (LO6) all six angles are in
\([\pi/2,5\pi/6]\). The function \(z\mapsto e^{\kappa\cos z}\)
is convex there. Jensen bounds the sum below by
\(6e^{-\kappa/2}\), the reference value.
The length factors are all at least one.
For a common angle correction \(h\), the same comparison
follows without angular bounds by summing
\(e^{\kappa\cos(2\pi/3+\delta)}+e^{\kappa\cos(2\pi/3-\delta)}
=2e^{-\kappa\cos(\delta)/2}\cosh(\sqrt3\kappa\sin(\delta)/2)\)
with \(\delta=h(r)-h(s)\).
The different-interface stress therefore never pays
for a decrease of the single-ray term.
If all \(h_j\) are constant, strict convexity in the
cyclic gaps gives strict excess unless their differences
are zero. This proves the claimed rigidity in the chart.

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
