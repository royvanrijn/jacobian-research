# Width-family and joint angular comparisons for the .920 fixture

Let \(q\) be the affine radial width profile in the exact
[cyclic-frequency fixture](three_cell_d900_cyclic_frequency_obstruction_0920.json).
For \(4/5\le\lambda\le1\), put
\(q_\lambda=(1-\lambda){\bf1}/3+\lambda q\).
Write
\[
 d_1(p,q_\lambda)=\int\sum_i|p_i(t)-q_{\lambda,i}(t)|\,e^{-t}\,dt,
 \qquad t=|x|^2/2 .
\]
Every balanced planar partition with circular widths \(p\)
and \(d_1(p,q_\lambda)\le.013\) for some \(\lambda\) in the
stated interval satisfies
\[
          S_r(T)-S_r(A)>.001\qquad (.892\le r\le .950).        \tag{FW1}
\]
The entire angular arrangement is free. The same result
holds if widths are measured after the finite radial averaging
described below. The direct joint angular constraint in (FW3)
also gives an extra quantified reserve on two annuli at .920.

The result excludes actual contact maximizers over this
width region, including every ordinary realization of the
exact cyclic-frequency fixture. The region is specified by
width distance or radial panel means. The four physical D900
coordinates alone do not supply those restrictions, so this
does not close the entire low positive D900 ray. The proof
does not impose or verify the first or second variation
equations MP1–MP6. Their formal feasibility after adding other
spectral or winner constraints is a different question.
[Formal frequency fixture](THREE_CELL_D900_CYCLIC_FREQUENCY_OBSTRUCTION_0920.md)
· [Measure-preserving Hermite variations](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md).

## A complete width comparison

At each radius replace each label by its centered arc of the
same width. Circular rearrangement gives an upper on the
original stability. Denote the stability of the resulting
triple of arc indicators by \(V_r(p)\). For balanced width
laws \(p,v\), one has
\[
              |V_r(p)-V_r(v)|\le d_1(p,v).                   \tag{FW2}
\]
Indeed the difference is the sum of the inner products of
differences of arc indicators against the OU scores of their
sums. Each difference has integral zero by balance, so
subtract one from each score. Its absolute value is then
at most one. The changed mass for that label at each radius
is exactly the absolute width difference.

The checker evaluates the midpoint step profile of \(q\)
in radial survival coordinates on 192 panels. The integrated
width error is exactly the sum of the successive knot
\(\ell^1\) differences divided by \(4\cdot192\).
The step profile has the same exact masses as \(q\).
Replace the amplitude \(\lambda\) by the midpoint of its
subinterval of length \(1/100\). The additional integrated
width error is bounded by \(1/200\) times the distance
of the step profile from the constant widths \({\bf1}/3\).
Together these two charges are below .005597.

For each midpoint amplitude, evaluate arc coefficients in
the polar Hermite basis. The coefficient in angular
frequency \(\ell\) and radial index \(j\) uses the orthonormal
radial factor
\[
       \sqrt{j!/(j+\ell)!}\ t^{\ell/2}L_j^{(\ell)}(t).
\]
Its integral over a radial panel is a finite sum of
incomplete gamma differences. Use the actual signed sine
coefficient \(\sin(\ell\pi p_i)/(\ell\pi)\) on that panel.
The retained block includes \(\ell\le42\) and total
Hermite degree at most 112. Let \(E\) be the squared norm
omitted from this block, and let \(E_{\rm ang}\) be the
mass in frequencies above 42. The first is obtained from
the measured projected norms and the second from exact
circular Parseval. The omitted energy is at most
\[
       r^{113}(E-E_{\rm ang})+r^{43}E_{\rm ang}.
\]
Thus both portions come from one common Parseval mass.
On every product of an amplitude and a correlation slab,
the directed upper for the stability excess after all width
charges is below \(-.001\). The worst verified upper is
\(-.0010533052\). [Polar expansion and compatibility](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac6-positive-polar-features-with-an-explicit-compatibility-hierarchy).

### Finite radial panel means

In physical radius \(R=|x|\), average the label functions at
fixed angle on each of the 3,000 intervals of length \(1/500\)
in \([0,6]\), leaving the exterior unchanged. Denote this
self-adjoint projection by \(P\), and the width profile after
averaging by \(\bar p\). It suffices in (FW1) that
\(d_1(\bar p,q_\lambda)\le.008\).

For \(0\le h\le1\), the Gaussian conditional score
\(T_r h\) has spatial Lipschitz bound
\(L_r=r/\sqrt{2\pi(1-r^2)}<5/4\) on this band.
This follows by differentiating the conditional Gaussian
and bounding \(|\mathbb E[(e\cdot Z)h]|\) by
\(\mathbb E[(e\cdot Z)_+]\) in any unit direction \(e\).
Use
\[
 S_r(f)-S_r(Pf)=\langle f-Pf,T_r(f+Pf)\rangle.
\]
At each fixed angle subtract the midpoint value of each score
on its radial panel. This leaves the integral unchanged.
The resulting score bound is \(L_r/500\), since each
score has two terms and each point of the panel is within
\(1/1000\) of the midpoint. The sum of absolute label
differences is at most two, giving stability cost at most .005.
The profile \(\bar p\) and all the angular components of \(Pf\)
come from the same spatial assignment. The centered-arc
comparison applies to the fractional triple \(Pf\) by
width-preserving angular purification, followed by compactness
of the planar OU operator. Thus the panel cost and the
width-mean error together fit within .013.
[Width-preserving purification and radial averaging](THREE_CELL_BOX_SHAPE_ANGULAR_EXTRACTION.md#transfer-to-width-profiles-with-finely-averaged-balance).

For example, set \(\lambda=1\) and use only pure widths on each
inner radial panel, with proportions given by the reference
panel means. Leave the exterior equal to \(q\). Such profiles
can be constructed by cutting each panel in survival
coordinates in those proportions. They are exactly balanced.
The reference has total width slope less than \(25/4\) in
survival coordinates, and \(R e^{-R^2/2}<5/8\), so its distance
from its own panel average is below \(1/128<.008\).
The distance of the pure profile from that panel average is
twice the integral of one minus the squared norm of the
panel-mean widths on the inner panels. Jensen and the explicit
reference norm then give distance from \(q\) greater than 1.05,
even after subtracting \(1/128\). This exhibits width profiles
in the projected region far outside the original radial
\(L^1\) neighborhood.

## A joint first-mode loss on two annuli

Let \(\mu_r\) be the Gamma law of shape \(3/2\) and scale \(1-r\)
in \(t\), and let \(J,K\) be the annuli with survival intervals
\([.70,.83]\) and \([.83,.96]\). Suppose
\[
 r\in[.9199,.9201],\qquad
 \int_{J\cup K}\sum_i|p_i-q_{\lambda,i}|\,d\mu_r\le1/8000
\]
for some \(4/5\le\lambda\le1\). Then
\[
                   V_r(p)-S_r(A)>1.5\cdot 10^{-6}.           \tag{FW3}
\]
This loss comes from the joint assignment of all three labels
to the same two radial windows. It can be added to (FW1)
where both hypotheses hold.

Write \(a_i(t)\) for the first complex angular coefficient
of the actual label and \(h_i(t)=\sin(\pi p_i(t))/\pi\).
Use \(U_i=\int_J a_i\,d\mu_r\) and \(V_i=\int_K a_i\,d\mu_r\),
with caps \(A_i=\int_J h_i\,d\mu_r\) and \(B_i=\int_K h_i\,d\mu_r\).
Both triples close by label disjointness. For their pairing
deficit \(D=\sum_i D_i\), where
\(D_i=A_iB_i-\operatorname{Re}(U_i\overline V_i)\), put
\(x_i=U_i/A_i\) and \(y_i=V_i/B_i\). Then
\[
     1-|x_i|^2,\ 1-|y_i|^2,\ |x_i-y_i|^2
                         \ \le\ 2D_i/(A_iB_i).
\]
Closure gives
\[
 k_A=\frac{A_1^2-A_2^2-A_3^2}{2 A_2 A_3},
 \qquad
 |\operatorname{Re}(x_2\overline{x_3})-k_A|
      \le \frac{\max_i(A_i/B_i)}{A_2 A_3}\,D ,
\]
and the corresponding estimate with \(B,y\).
Apply the triangle and Cauchy–Schwarz inequalities to the
difference between the two normalized moment pairings. It follows
that
\[
 |k_A-k_B|
 \le
 \left(\frac{\max_i A_i/B_i}{A_2A_3}+
       \frac{\max_i B_i/A_i}{B_2B_3}\right)D+
 \sqrt{2\left(\frac1{A_2B_2}+\frac1{A_3B_3}\right)D}.
\]
The directed cap integrals give \(D>1/40000\) throughout
the amplitude and rate ranges. Their errors include the
allowed width perturbation since \(\sin(\pi p)/\pi\) is
one-Lipschitz. Each row uses the same tilted measure and
the true reference widths at both annuli.

For angular kernel \(e^{a\cos\theta}\), extract
\(ae^{-a}\cos\theta\). The remainder is nondecreasing in
\(\cos\theta\), so its arc comparison remains valid.
With \(d=1-r^2\) and \(a=2r\sqrt{ts}/d\), use
\(2\sqrt{ts}\le t+s\) to retain the separable part of the
extracted coefficient. The resulting product radial law
is precisely \(\mu_r\otimes\mu_r\).
The two orders of \(J,K\) then give angular loss at least
\(\pi r(1-r) D/(1+r)^2\); all other pair losses are
nonnegative. This proves (FW3).
[Shared angular first moments](THREE_CELL_SIMULTANEOUS_FIRST_MOMENT_ENVELOPE.md).

## Quadratic radial averaging for the asymmetric .995 family

For a balanced planar partition of finite Gaussian cluster perimeter
\(\mathcal P\), radial averaging on panels of physical diameter at
most \(\delta\) obeys
\[
           |S_r(f)-S_r(Pf)|\le 4 L_r\mathcal P\,\delta^2,
           \qquad L_r=\frac{r}{\sqrt{2\pi(1-r^2)}}.           \tag{FW4}
\]
As before, \(P\) may be the identity outside the averaged panels.
For the proof use \(w(R)=R e^{-R^2/2}\).
On one panel \(I\) of mass \(m\), let \(W_-(u),W_+(u)\) be the
weighted masses to the left and right of \(u\). For any
one-dimensional BV slice \(h\) with weighted mean \(\bar h\),
\[
 \int_I |h-\bar h|w
 \le \frac1m\iint_{I^2}|h(R)-h(S)|w(R)w(S)\,dR\,dS
 \le \frac2m\int_I W_-(u)W_+(u)\,d|Dh|(u).
\]
Since \(w\) is unimodal, the side pointing away from its mode
has weighted mass at most \(|I|w(u)\).
Thus \(W_-W_+/m\le |I|w(u)\).
Integrate over the angles and sum the labels. Weighted
BV slicing in the polar chart gives a total radial variation
at most \(2\mathcal P\), since the normal's radial component
has magnitude at most one and each interface is counted in
two label perimeters. This follows first on punctured annuli
and extends to the origin by increasing the slice domains.
It follows that \(\sum_i\|f_i-Pf_i\|_1\le4\delta\mathcal P\).
In the stability difference formula, midpoint subtraction
bounds each score by \(L_r\delta\) on the panel, giving (FW4).

Apply this to the core transfer for the .995 tail-asymmetric
law in (ST30). Keep the tail law from (TA9) and the original
integrated mean-discrepancy condition \(e_p\le10^{-9}\) on the
core. For a partition of perimeter at most \(11/5\), the
physical radial panel lengths may be as large as \(10^{-5}\).
On \([.994988,.9950016]\) the directed endpoint check gives
\(L_r<4\). The combined averaging and recoloring costs are at
most \(3.52\cdot10^{-9}+2\cdot10^{-9}\). Subtracting these from
the (TA9) reserve \(30\cdot10^{-9}\) gives simplex deficit
greater than \(24\cdot10^{-9}\) on the same correlation band.

The requisite perimeter bound holds for every actual
right-contact maximizer on this band. In fact (IB2) gives
\(\mathcal P^2<S'_r(A)\le S'_r(T)\), and the checker verifies
\(S'_{.9950016}(T)<(11/5)^2\); simplex derivative monotonicity
holds by Hermite positivity. This transfer controls arbitrary
core variation with the specified panel means, subject to
the stated perimeter bound.
[Core and tail transfer (ST30)](THREE_CELL_BOX_SHAPE_ANGULAR_EXTRACTION.md#combining-the-core-and-tail-perturbations)
· [Tail-asymmetric comparison (TA9)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#asymmetry-on-three-quarters-of-the-radial-mass)
· [Perimeter inequality (IB2)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux).

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_cyclic_fixture_width_family.py

[Directed replay](check_three_cell_d900_cyclic_fixture_width_family.py) ·
[Exact knot packet](three_cell_d900_cyclic_frequency_obstruction_0920.json).
