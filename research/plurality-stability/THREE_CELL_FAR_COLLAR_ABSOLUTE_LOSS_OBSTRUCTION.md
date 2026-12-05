# Exponentially small absolute loss does not control a far-collar fit

Fix \(9999/10000\le r<1\), put \(h=\sqrt{1-r^2}\), and use
the minimal launch radius \(R=2h/[3(1-r)]\) from
[(SX0)](THREE_CELL_EXTERIOR_FINITE_ANNULUS.md#first-longitudinal-occurrence-in-a-confined-exterior).
There are ordinary balanced planar partitions \(A\) with these
properties.

- They agree with the centered simplex \(T\) away from the three
  radius-\(10h\) disks centered at \(x_e=2Ru_e\), and every
  reference tube of aperture \(1/17\) is binary wherever it
  contains these edits. In particular
  \(\gamma_2(A\ne T)\le150h^2\exp(-3.38/h^2)\).
- They strictly optimize exact Gaussian noise stability over
  all changes confined to the union of the three radius-\(h/100\)
  disks centered at \(x_e\), with the rest of the assignment fixed.
- In each small window there is a genuine pair tie \(x_e^*\).
  At that tie every binary halfplane whose normal into the upper
  label makes angle at most \(.06\) with the reference ray normal
  has conditional disagreement greater than \(.13\).

In particular, arbitrarily small absolute signed calibration
residual, together with a small-window exact maximizing condition,
does not give the needed conditional fit throughout the launch
annulus. The examples do not assert global maximality. Their
purpose is to distinguish a Gaussian-density-normalized local
residual condition from an absolute estimate.

## A balanced ordinary window optimizer

On the interior of the large disk for ray \(e\), outside its
small free window, use the binary partition \(P_e\) cut by a
line through \(r x_e\) whose upper normal makes angle \(1/2\)
with the reference upper normal, tilted towards \(u_e\).
Outside the large disks use \(T\). The prescription is
equivariant under cyclic rotation and relabeling.
The large disks are disjoint and lie inside their respective
reference tubes. Indeed \(2R/h=4/[3(1-r)]\) exceeds \(10^4\).
The three disk centers have equal density
\(\omega=\phi_2(x_e)\).

As in the
[short-lens window argument](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md#uniform-transversality-and-uniqueness-on-the-union-of-windows),
maximize \(S_r\) over simplex-valued assignments on the union of
the small windows, with the remaining labels fixed. Weak compactness
and compactness of \(T_r\) give existence. Strict positivity of
the Mehler quadratic form rules out a nonordinary optimizer by
a two-sided transfer. Every optimizer is a winner in its free
windows, with no price term, since no mass constraint was imposed
in this local optimization.

Write \(a_0=1/100\) for the noise-coordinate observation radius.
At any observation point in a small window its Gaussian
conditional law has mean within \((4/3+a_0)h\) of the large
disk center. The conditional probability of hitting the
undetermined small window is at most \(a_0^2/2\), and that
of leaving the large disk is at most \(e^{-32}\).
Thus the actual assignment under the conditional law differs
from \(P_e\) by less than \(10^{-4}\), irrespective of the free
window contents. In particular the spectator cannot win in the
free window, because its conditional score is less than
\(10^{-4}\), while at least one incident score is at least
\((1-10^{-4})/2\).

Let \(n'\) be the tilted upper normal of \(P_e\).
In the noise-coordinate \(n'\) direction the reference contrast
derivative is \(2r\phi(z)\), with \(|z|\le r a_0\).
The derivative error from the small window is at most
\(a_0^2\), since the directional derivative of the planar unit
Gaussian density has absolute value at most \(1/(2\pi)\) and
the contrast difference is at most two. The error from the
large disk exterior is at most
\(2\mathbb E[|Z|1_{\{|Z|\ge8\}}]<a_0^2\).
Consequently the actual incident contrast derivative is
strictly greater than \(3/4\) there.

For any other ordinary assignment in the free windows, let
\(m_e\) be its disagreement area in window \(e\) in noise
coordinates. For a transfer between the two rivals, the
area of a regret sublevel \([0,t]\) is at most \(6a_0t\)
by slicing along \(n'\). For a transfer to the spectator
the regret exceeds \(2/5\), and the same bound on the
sublevel area holds trivially. The Gaussian marginal density
lies between \(.97\omega\) and \(1.03\omega\) throughout
these windows. In fact \(|x_e|h=4(1+r)/3<8/3\), and the
absolute logarithmic density change is less than \(.027\).
Layer cake, using even the bound \(60a_0t\) for all transfers
together, gives
\[
 2L\ge\omega h^2\,\frac{.97}{60a_0}\sum_e m_e^2,\qquad
 Q_r(d)\le\omega h^2\,\frac{3.09}{\pi}\sum_e m_e^2 .
\]
The second inequality uses the conditional density bound and
\(|d(x)\cdot d(y)|\le2\), summing over all the windows.
The exact deficit is strictly positive when the change has
positive measure. Uniqueness forces cyclic symmetry, hence
ordinary balanced masses.

## The local fit fails at a genuine tie

The model contrast vanishes at \(x_e\). At
\(x_e\pm .002h n'\) it has the corresponding strict signs
with magnitude greater than \(.0015\). The conditional error
above changes the contrast by less than \(.0002\).
The actual monotone contrast therefore has a nondegenerate
tie \(x_e^*\) between those observations. Since the spectator
cannot win there, it is an actual pair tie of the window
optimizer.

For \(Y\sim N(rx_e^*,h^2I)\), replace \(P_e\) by the
parallel halfplane through the conditional center.
This changes its conditional labels on a probability
of at most \(.002\phi(0)\). Hence the actual assignment is
within \(.001\) of this centered tilted halfplane.
Any comparison upper normal of angle at most \(.06\)
with the reference normal is separated from \(n'\) by
at least \(.44\), and by at most \(.56<\pi/2\).
For a centered Gaussian, among comparisons with that
prescribed upper normal the centered threshold minimizes
disagreement with the centered target halfplane.
Indeed conditional on the comparison's normal coordinate
\(z\), the probability of the target upper label is
\(\Phi(z\cot\theta)\) with \(\theta\) the angle of the
two normals. Its threshold is zero at probability \(1/2\).
The resulting disagreement is \(\theta/\pi\) by polar
symmetry. This is greater than \(.14\) for \(\theta\ge.44\).
The triangle inequality now gives the claimed obstruction.

Finally every edited point has norm at least \(2R-10h\).
The total Gaussian mismatch is bounded by the combined disk
area times its largest density, hence by
\(150h^2\exp[-(2R-10h)^2/2]\).
Here \(h(2R-10h)>2.6\), yielding the displayed exponential.
The absolute change of noise stability is at most twice
this mismatch. For a bounded signed calibration integrand
as in
[(NCW2)](THREE_CELL_LOCAL_PHASE_CLEARING.md#a-signed-midpoint-comparison-localizes-the-raw-cut),
the absolute change of its integrated residual is at most
six times the mismatch, because changing the residual requires
an edited endpoint. The absolute slope change is also
exponentially small: Cauchy--Schwarz bounds it by
\(\sqrt{2\gamma_2(A\ne T)}\|\partial_r\log\pi_r\|_{L^2(\pi_r)}\),
where the last norm is at most \(2/h^2\) by the independent
midpoint and difference coordinates.
