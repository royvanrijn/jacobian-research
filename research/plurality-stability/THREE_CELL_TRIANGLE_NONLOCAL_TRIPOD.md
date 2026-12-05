# A tagged nonlocal tripod calibration with linear scale error

Let \(Y\) be a regular planar tripod with arbitrary apex, orientation
and labels. Set \(b_*=\sqrt3/3-3/(2\pi)<1/10\). Let \(A\) be an ordinary three-label configuration.
Use the Gaussian kernel \(G_\delta\) of variance \(\delta^2 I_2\).
For a compact change of \(Y\) supported in \(B_s(c)\), write
\[
 E=\frac1\delta\iint G_\delta(x-y)
   \bigl(1_{\{A(x)\ne A(y)\}}-1_{\{Y(x)\ne Y(y)\}}\bigr)\,dx\,dy.
\]
For \(B_m(z_0)\subseteq B_s(c)\) and \(0<\delta\le\min(m,s/2)\),
\[
             |(A\ne Y)\cap B_m(z_0)|
                    \le44m\sqrt{s(E+b_*\delta)}.                  \tag{NTC1}
\]
This is a nonlocal counterpart of
[the paired trace estimate](THREE_CELL_STEINER_TRACE_TRANSFER.md).
It keeps the actual labels and has no graph or perimeter hypothesis.
The reference translation and rotation are fixed in the comparison.
A local version below allows arbitrary exterior assignments and
uses a boundary mismatch term.

## Three-point calibration for the isotropic kernel

Choose coordinates and cyclic labels so that the normals
\(n_{12},n_{23},n_{31}\), directed from the first label to the
second, make angles \(0,2\pi/3,4\pi/3\), respectively.
The outgoing tripod ray of \(n_{12}\) is at angle \(-\pi/2\),
and the other rays are its rotations by \(2\pi/3\) and \(4\pi/3\).
Indeed the three sectors are the winners of the minimum of the
three affine functions with gradients \(q_i\), where
\(q_i-q_j=n_{ij}\), centered at the apex. A reflection can be
used first if the cyclic normal angles increase in the opposite
direction.

Choose a radius \(h\) with the law of \(|N(0,\delta^2 I_2)|\)
and an independent angle \(\theta\) uniform on \((0,\pi/3)\).
At a triangle center \(w\), use the three vertices
\[
                w+r_\ell,\qquad
 r_\ell=\frac{h}{\sqrt3}
          (\cos(\theta+2\pi\ell/3),\sin(\theta+2\pi\ell/3)),
 \qquad \ell=0,1,2 .
\]
Each side has length \(h\). The three oriented side bearings,
together with their opposites, differ by multiples of \(\pi/3\).
Consequently their equally weighted average has uniform angular
law. In an integral over all triangle centers, either orientation
of an unordered side gives the same disagreement integral, by
translation. It follows that the sum of the three expected pair
costs, integrated over \(w\), is three times the isotropic
Gaussian ordered cut. This applies to differences for compact
changes even when the separate whole-plane costs are infinite.

At vertex \(\ell\), call label \(\ell+1\) its low label and assign
potentials
\[
     a_{\ell i}=\frac23-2\,1_{\{i=\ell+1\}}\qquad(i=1,2,3).
\]
Indices of labels are cyclic below. For an ordinary labeled
triangle let \(C\) be the number of disagreeing pairs, let
\(\nu\) be the number of vertices carrying their low label, and
define the slack
\[
   L=\sum_\ell a_{\ell,A(w+r_\ell)}=2-2\nu,\qquad S=C-L .
\]
For a constant labeling \(\nu=1\) and \(S=0\). For two labels
\(C=2\) and \(S=2\nu\). For three labels \(C=3\) and
\(S=1+2\nu\). Thus \(0\le S\le7\).
For either directed 3-cycle on the vertices, \(S\) dominates
the count of edges along which the source carries its low label
and the target carries a different label. If the labeling is
constant this count is zero. Otherwise the count is at most
\(\nu\), and the displayed formulas apply.

The calibration saturates a binary halfplane of each reference
face. For face \(12\), the vertex of maximal projection on
\(n_{12}\) is 0 and the vertex of minimal projection is 1
at every \(\theta\in(0,\pi/3)\).
As the line passes through the triangle, any nonconstant labeling
has either singleton label 2 at vertex 0 or singleton label 1
at vertex 1. In either case no vertex has its low label, so
\(S=0\). The other faces follow by cyclic permutation.

The reference slack has an exact integral. Vertex \(\ell\)
maximizes both outward normal projections of its low label,
since its bearing is between those two normal directions and
within \(\pi/3\) of each. If it carries that label, all three
vertices carry it. Thus the reference slack is exactly the
indicator that the three vertices have different labels.

Set \(c_j=(h/\sqrt3)\cos(\theta+2\pi j/3)\) and
\(z=(w-p)\cdot(n_{12},n_{23},n_{31})\), with the dot product
taken against each normal to obtain the three components.
Here \(c_1\le c_2\le c_0\) and both triples sum to zero.
The only labelings with nonzero slack are the two
derangements \((2,3,1)\) and \((3,1,2)\).
Their requirements are respectively
\(z_j\in[-c_0,-c_2]\) for all \(j\) and
\(z_j\in[-c_2,-c_1]\) for all \(j\).
If \(c_2<0\), the second region is empty and the lower bounds
of the first are automatic, since \(c_0=-c_1-c_2\ge-2c_2\).
If \(c_2>0\), the first is empty and the upper bounds of the
second are automatic by \(-c_1=c_0+c_2\ge2c_2\).
The remaining region is an equilateral triangle of inradius
\(|c_2|\) in the \(w\)-plane, with area \(3\sqrt3 c_2^2\).
At \(c_2=0\) both regions have zero area.
Using \(\mathbb E h^2=2\delta^2\) and
\[
  \frac3\pi\int_0^{\pi/3}\cos^2(\theta+4\pi/3)\,d\theta
        =\frac12-\frac{3\sqrt3}{4\pi}
\]
gives the exact coefficient
\[
          \frac1{3\delta}\mathbb E\int S_Y(w,h,\theta)\,dw
            =b_*\delta,\qquad
 b_*=\frac{\sqrt3}{3}-\frac3{2\pi}<\frac1{10}.                 \tag{NTC2}
\]
For a compact change, the integrals of \(L_A-L_Y\) cancel
after translating each vertex because each column of
\(a_{\ell i}\) sums to zero.
Thus the mean integrated slack of \(A\), divided by \(3\delta\),
is at most \(E+b_*\delta\).

## The label-specific exit estimate

For a face of label \(i\) toward \(j\), let \(M_{ij}(t)\) be
the area in \(B_m(z_0)\) carrying label \(i\) at depth at least
\(t\) in its forbidden halfplane
\(n_{ij}\cdot(x-p)>0\).
Take \(0<t\le s\) and \(\delta\le h\le2\delta\).
For label 1 on the forbidden side of face 12, use the directed
edge from vertex 0 to vertex 2, of bearing \(\theta+7\pi/6\).
If \(\pi/3-t/(4s)<\theta<\pi/3\), this edge points within
\(t/(4s)\) of the outgoing ray and its signed normal projection
has absolute value less than \(t/(4s)\).
For the opposite face of label 1, use edge \(0\to1\), of
bearing \(\theta+5\pi/6\), with \(0<\theta<t/(4s)\).
The normal of face \(13\) has angle \(\pi/3\), giving the same
bound. Rotate these constructions cyclically for the other
four oriented faces. In each of the two angle cones the three
selected edges constitute a directed 3-cycle.

Move from a point counted by \(M_{ij}(t)\) in lattice steps
along its chosen edge direction. The first point outside the
comparison disk is reached within distance \(2s+h\le3s\)
and remains in the forbidden halfplane. Under exact pinning it
cannot carry label \(i\). Thus a step before exit leaves label
\(i\), with its source at the corresponding low vertex.
Integrate along lines parallel to the edge, splitting each line
into residue classes modulo \(h\). Each class has at most
\(2m/h+1\le3m/\delta\) starting points in the observation
disk. Whenever it has a counted starting point, it has at
least one protected exit. Consequently the area of protected
exits for this tag is at least \(\delta M_{ij}(t)/(3m)\).
These statements hold almost everywhere in the line slicing,
since the countably many step translates preserve null sets.

Integrate the pointwise slack over both angle cones,
using \(t=4s\alpha\) for the angle \(\alpha\in[0,1/4]\)
from the tangential direction. The density of each cone
in this parameter is \(3/(4\pi s)\). The allowed length
event has probability \(p_h=e^{-1/2}-e^{-2}\), independent
of the angles. The three protected exit counts in each
cone therefore give
\[
 \frac1{3\delta}\mathbb E\int S_A(w,h,\theta)\,dw
     \ge \frac{p_h}{12\pi sm}\int_0^s
                            \sum_{i\ne j}M_{ij}(t)\,dt.          \tag{NTC3}
\]
If \(M=|(A\ne Y)\cap B_m(z_0)|\), every mismatched point
lies in at least one of its actual label's two forbidden
halfplanes. The six strips of depth \(t\) have total
area at most \(12mt\) in the observation disk. Thus
\(\sum M_{ij}(t)\ge(M-12mt)_+\). Its integral up to \(s\)
is \(M^2/(24m)\), since \(M\le\pi m^2\) and \(m\le s\).
Now (NTC2) and (NTC3) give (NTC1), with
\(\sqrt{288\pi/p_h}<44\).

## Localized version with arbitrary exterior geometry

Let \(D=\{A\ne Y\}\), and for disks centered at the fixed point \(c\)
define the one-endpoint relative cut
\[
 E_{\rm loc}(b)=\frac1\delta\int_{B_b(c)}\int G_\delta(x-y)
   \bigl(1_{\{A(x)\ne A(y)\}}-1_{\{Y(x)\ne Y(y)\}}\bigr)\,dy\,dx .
\]
For \(h\) with the Gaussian radial law used above, set
\[
 W_\delta(b)=\frac1\delta\,\mathbb E_h
                 |D\cap\{x:\,||x-c|-b|\le2h\}|,\qquad
 D^+(s)=|D\cap(B_{s+2\delta}(c)\setminus B_s(c))|.
\]
Write \(T_\delta(b)\) for the mean integral of triangle slack
\(S_A\) over centers \(w\in B_b(c)\), divided by \(3\delta\).
Then
\[
 T_\delta(b)\le E_{\rm loc}(b)+b_*\delta+4 W_\delta(b).           \tag{NTC4}
\]
To see this, subtract the reference triangle slack, using
(NTC2) for the latter.
For every side use the mean of its two directed representations
and shift the center variable to that side's initial vertex
\(x\). Replacing its shifted integration disk by \(B_b(c)\)
changes the relative side integral only where an endpoint is
in \(D\) and its radius lies within \(2h\) of \(b\).
Indeed the shift of the initial point is of size at most
\(h/\sqrt3\), and the other endpoint is at distance \(h\)
from it. Charging the two possible defective endpoints
gives an error at most twice the indicated shell area per
side. The directed main terms now give \(3\delta E_{\rm loc}(b)\)
by the isotropic direction averaging.
For the linear terms, translate each vertex integration to
that same disk. The main terms cancel by the zero column sums.
Each label potential changes by at most two and is unchanged
outside \(D\), so the remaining three charges are at most
six times that shell area. These two shell estimates prove
(NTC4) after division by \(3\delta\).

For every observation disk contained in \(B_s(c)\) and
\(\delta\le\min(m,s/2)\), the unpinned exit estimate is
\[
 |(A\ne Y)\cap B_m(z_0)|\le
       \frac{6m}{\delta}D^+(s)+44m\sqrt{s\,T_\delta(s+2\delta)} .
                                                               \tag{NTC5}
\]
In the lattice proof, the first point outside the comparison
disk still lies in the forbidden halfplane.
If it carries label \(i\), it is a defective terminal point
in the exterior \(2\delta\) shell. Otherwise a protected exit
occurs with source inside the comparison disk, so the center
of its triangle lies in \(B_{s+2\delta}(c)\).
On a line and residue class either event can pay for the at
most \(3m/\delta\) counted starts. For each of the two angle
cones sum the three labels. The terminal charges involve
different labels and sum to at most \(D^+(s)\).
In the integrated angular comparison (NTC3) subtract
the combined terminal charge \(D_m=6m D^+(s)/\delta\)
from \(\sum_{i\ne j}M_{ij}(t)\), taking the positive part
by nonnegativity of the slack for each selected angle.
The integral is consequently at least
\((M-D_m)_+^2/(24m)\). The constant \(\sqrt{288\pi/p_h}<44\)
gives (NTC5).

## Getting the excess by local comparison

Suppose \(A\) is \(\eta\)-minimal in \(B_b(c)\) for the normalized
ordered Gaussian cut, allowing all ordinary replacements in
the disk. The local objective counts a pair when either of
its endpoints is in the disk. In particular replacing the
inside of \(A\) by \(Y\) lowers that local cut by at most \(\eta\).
Then
\[
                 E_{\rm loc}(b)\le \eta+3 W_\delta(b),
 \qquad T_\delta(b)\le \eta+b_*\delta+7 W_\delta(b).               \tag{NTC6}
\]
To check the first inequality let \(E_{\rm in,in}\) and
\(E_{\rm in,out}\) be the relative cut terms of \(A\) against
\(Y\) with the indicated endpoints, already divided by \(\delta\).
The one-endpoint cut equals their sum.
The gain under the stated replacement equals
\(E_{\rm in,in}+2E_{\rm in,out}-2R_{\rm in,out}\),
where \(R_{\rm in,out}\) is the relative cross cost of using
\(Y\) inside and \(A\) outside instead of \(Y\) at both.
Let \(I\) and \(O\) count, respectively, boundary-crossing
pairs with their inside or outside endpoint in \(D\),
in this endpoint orientation and divided by \(\delta\).
Then \(|E_{\rm in,out}|\le I+O\) and
\(|R_{\rm in,out}|\le O\) by the possible changed endpoints.
It follows that \(E_{\rm loc}(b)\le\eta+I+3O\).
By symmetry, \(I+O\) is the integral over defective endpoints
of their probability of a Gaussian step across the circle,
divided by \(\delta\).
Such a step has length at least \(||x-c|-b|\), so
\(I+O\le W_\delta(b)\).
This proves (NTC6).

Averaging makes both boundary terms depend only on ordinary
annular mismatch, plus a Gaussian tail. For \(R\ge100\delta\),
write \(D_R=D\cap(B_{3R}(c)\setminus B_{R/2}(c))\) and put
\[
       B=\frac{8|D_R|}{R}
                +\frac{10R^2}{\delta}e^{-R^2/(128\delta^2)}.
\]
There is an \(s\in[R,2R]\) with
\[
               W_\delta(s+2\delta)+D^+(s)/\delta\le B.         \tag{NTC7}
\]
Indeed the average of \(D^+(s)/\delta\) is at most \(2|D_R|/R\)
because each endpoint contributes for at most \(2\delta\)
of the possible radii. For \(h\le R/8\) in
\(W_\delta(s+2\delta)\), every charged point lies in the same
annulus. The interval of possible \(s\) at a point has length
at most \(4h\), and \(\mathbb E h/\delta=\sqrt{\pi/2}<3/2\).
This contribution to the average is therefore at most \(6|D_R|/R\).
For \(h>R/8\), the charged shell lies in a disk annulus with
area at most \(24\pi R h+4\pi h^2\), since \(s+2\delta<3R\).
For \(a=R/8\), the Rayleigh tail moments obey
\(\mathbb E[h1_{\{h>a\}}]\le(a+\delta^2/a)e^{-a^2/(2\delta^2)}\)
and
\(\mathbb E[h^21_{\{h>a\}}]=(a^2+2\delta^2)e^{-a^2/(2\delta^2)}\).
Using \(\delta\le R/100\) gives the displayed tail allowance.

If \(A\) is \(\eta\)-minimal through \(B_{2R+2\delta}(c)\), the
same favorable radius works for every observation disk
\(B_m(z_0)\subseteq B_R(c)\) with \(m\ge\delta\). Combining
(NTC5)–(NTC7) gives
\[
        |(A\ne Y)\cap B_m(z_0)|
        \le 6mB+44m\sqrt{2R(\eta+b_*\delta+7B)}.                 \tag{NTC8}
\]
Thus a single annular area discrepancy controls the entire
tagged inner comparison without a uniform overlap condition
or a boundary graph.


## Sharper annular bound from the exact mixed interaction

The previous bounds exploit the local stress without pinning
the configuration outside the comparison disk.
If replacement by the reference is admissible through the
\(\eta\)-minimality hypothesis of (NTC6), pinning at a
favorable radius gives an estimate with an interaction term
that charges only pairs of defective endpoints.

Let \(A^s\) equal \(A\) inside \(B_s(c)\) and \(Y\) outside and
write \(E_{\rm pin}(s)\) for its global normalized relative cut
against \(Y\) as in (NTC1). Put
\[
 I_\delta(s)=\int_{B_s(c)}\int_{B_s(c)^c}G_\delta(x-y)
                  1_D(x)1_D(y)\,dy\,dx .
\]
Then \(\eta\)-minimality in \(B_s(c)\) gives
\[
               E_{\rm pin}(s)\le \eta+\frac{4I_\delta(s)}{\delta}.
                                                                    \tag{NTC9}
\]
Indeed use the ordinary label vectors \(f_A,f_Y\) and
\(v=f_A-f_Y\). The cut gain for the replacement of \(A\)
inside \(B_s\) by \(Y\) equals \(E_{\rm pin}(s)\) minus
\(2/\delta\) times the one-orientation interaction of \(v\)
inside and outside the disk. Since \(|v(x)\cdot v(y)|\le2\)
and this product vanishes unless both endpoints lie in \(D\),
(NTC9) follows.

For \(R\ge2\delta\), let
\(D_R=D\cap(B_{3R}(c)\setminus B_{R/2}(c))\) and set
\[
 B_{\rm mix}
   =\frac1{R\delta}\iint_{D_R^2}|x-y|G_\delta(x-y)\,dx\,dy
      +\frac{4\pi R^2}{\delta}e^{-R^2/(8\delta^2)}.
\]
There is an \(s\in[R,2R]\) with \(I_\delta(s)/\delta\le B_{\rm mix}\).
This is the radius averaging of AG1. For a pair of endpoints
in the annulus, the radii with \(|x-c|\le s<|y-c|\) form an
interval of length at most \(|x-y|\). Pairs in a crossing
with an endpoint outside the annulus have separation at
least \(R/2\), and their inside endpoint lies in \(B_{2R}(c)\).
Hence their contribution to the radial average is at most
the displayed Gaussian tail term.

If \(A\) is \(\eta\)-minimal through \(B_{2R}(c)\), applying
(NTC1) to \(A^s\) at this favorable common radius proves
\[
          |(A\ne Y)\cap B_m(z_0)|\le
                44m\sqrt{2R(\eta+b_*\delta+4B_{\rm mix})}
                                                                    \tag{NTC10}
\]
for every observation disk contained in \(B_R(c)\) with
\(m\ge\delta\).
The estimate requires neither uniform annular strip overlap
nor graph representations on the exterior. It retains the
exact mixed defect interaction, which can be much smaller
than an annular area charge alone.

A second bound uses the interaction of *both* defective endpoints.
Under the same replacement hypothesis, put
\[
  B_{\mathrm{mix}}=\frac1{2R\delta}
        \iint_{D_R^2}|x-y|G_\delta(x-y)\,dx\,dy
       +\frac{\pi R^2}{4\delta}e^{-R^2/(8\delta^2)}
       +\frac{4\pi R^2}{\delta}e^{-R^2/(2\delta^2)}.
\]
Then the same observation disks satisfy
\[
 |(A\ne Y)\cap B_m(z_0)|
      \le44m\sqrt{2R(\eta+b_*\delta+4B_{\mathrm{mix}})} .
                                                              \tag{NTC11}
\]
Indeed, fix \(s\in[R,2R]\) and take the ordinary partition
equal to \(A\) inside \(B_s(c)\) and \(Y\) outside.
Its relative normalized cut exceeds the gain from replacing
\(A\) by \(Y\) inside the same disk by the signed cross
interaction of the inside and outside label differences.
By [(AG1)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#averaging-the-mixed-defect)
this signed difference is at most \(4I(s)/\delta\), where
\(I(s)\) counts the \(G_\delta\)-interactions joining defects
on both sides of the comparison circle. The radius average
[(AG2)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#averaging-the-mixed-defect)
gives some \(s\) with \(I(s)/\delta\le B_{\mathrm{mix}}\),
after translating to \(c\) and scaling by \(\delta\).
Apply (NTC1) to the pinned partition there. As in (NTC6),
only the one comparison obtained by installing \(Y\) is used.

## Gaussian maximizers at mesoscopic scale

The same fit bound applies directly to an actual balanced planar
Gaussian maximizer under coarse proximity and a local annular fit.
Assume its Gaussian label mismatch from a centered simplex is at
most \(10^{-8}\), put \(h=\sqrt{2(1-r)}\), and take \(c\in B_1\).
If \(100h\le R\le4\cdot10^{-13}\), then (NTC8) and
(NTC11) hold with
\[
                        \delta=h,\qquad \eta=1700R^2.          \tag{NTC9}
\]
The annular mismatch \(D_R\) is taken from the actual maximizer
to the chosen Euclidean reference tripod \(Y\), with its own
translation and rotation. This conclusion requires that annular
fit as input. In particular it does not bound the noise-scale
junction mismatch by a small constant.

Here is the weighted-to-unweighted comparison. Consider changing
the labels only inside \(B_b(c)\), with \(h\le b\le10^{-12}\).
Let \(f\) be the Gaussian mass of the changed set. The physical
part of the price-adjusted remote repair in
[(FI1)](THREE_CELL_FINITE_LABEL_ISLAND.md#exact-gain-repair-and-averaging-over-the-rivals)
applies to any ordinary change supported in \(B_b(c)\), since it
uses only the bound \(\|\Delta\boldsymbol{\gamma}\|_2\le\sqrt2 f\)
and the separation from the two fixed radius-three repair fields.
Indeed \(B_b(c)\subset B_2\) and \(f\le b^2/2<10^{-18}\).
No condition on an interface in the ball is used. It bounds the
gain in the priced objective by \(10^{23} h f^2\).
The centered prices satisfy \(\beta_i>-s\) for all labels,
where \(s=\sqrt{1-r^2}\le h\), by the price bound in the
[complementary-gate comparison](THREE_CELL_BALANCED_AUXILIARY_ISLAND_EXCLUSION.md#ruling-out-very-small-enclosed-masses).
Their range is at most \(3h\). Thus the actual gain after
recoloring, divided by \(h\), is at most
\[
                    6 f+10^{23}f^2<4 b^2.                    \tag{NTC10}
\]

In midpoint and difference coordinates the Gaussian joint density
is \(G_h(y-x)\phi_a((x+y)/2)\), with
\(a^2=1-h^2/4\) and \(\phi_a\) the planar density of
covariance \(a^2 I_2\). The Jacobian of these coordinates is one.
We have
\(\sup\phi_a<.17\), \(\phi_a(c)>.09\) and
\(\sup|\nabla\phi_a|<.2\).
Let \(J(U)\) denote the Gaussian cut divided by \(h\), counting
pairs with at least one endpoint in \(B_b(c)\).
For a displacement \(z\), the area of points \(x\) in the disk
with \(x+z\) outside it is at most \(2b|z|\), by parallel
chord slicing. Thus making the disk a single label gives a cut
of at most \(4(.17)b\,\mathbb E|Z|\) for \(Z\sim\gamma_2\).
By (NTC10) the original cut is \(J(A)<2b\).
For \(B\) obtained by installing \(Y\) in the disk and keeping
\(A\) outside, the cross part has the same upper bound. On
inside-inside pairs a disagreement must cross one of the
three supporting lines of \(Y\). The admissible \(x\) for each
has area at most \(2b|z|\), so \(J(B)<3b\).
We used \(\mathbb E|Z|=\sqrt{\pi/2}<1.3\).

For \(|y-x|\le b\) the midpoint density differs from
\(\phi_a(c)\) by at most \(.3b\) on the participating pairs.
It is at least \(.08\) there. Replacing it by the constant
and then normalizing to the Lebesgue cut costs at most
\(4b(J(A)+J(B))/.08<250b^2\) in the energy difference.
For \(|y-x|>b\), bound the ratio error by
\(3(b+h|Z|)\) using the global density gradient, and the
possible starting area by \(2\pi b^2\) in the two endpoint
orders. The additional error is at most
\[
  6\pi b^2\,\mathbb E[
      (b/h+|Z|)1_{\{|Z|>b/h\}}]<50b^2 .
\]
Combining (NTC10), divided by \(\phi_a(c)\), with these two
errors gives a normalized Euclidean gain at most \(400b^2\)
for installing \(Y\) in the disk.

Only the comparison with the single replacement by
\(Y\) is used in (NTC6). For every tested radius in
(NTC7)–(NTC8), \(b=s_0+2h\) with \(R\le s_0\le2R\).
Then \(b\le2.02R<10^{-12}\) and \(400b^2<1700R^2\).
Substituting this bound gives (NTC9). The density error has
order \(R^2\) in the normalized cut because it is charged
against the two local cut energies of order \(R\).
