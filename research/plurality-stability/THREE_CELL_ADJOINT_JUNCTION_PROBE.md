# An adjoint probe for the planar Gaussian junction

Let \(T\) be the regular planar tripod. Number its three rays
cyclically, with unit tangents \(u_e\) pointing out from the
origin and normals \(n_e=Ju_e\) into the next label.
Set \(h=\sqrt{1-r^2}\) and \(c_0=\sqrt{2/\pi}\).
Fixed smooth Gaussian-preserving fields detect the displacement
of the junction to first order at every positive correlation.
They do not depend on the correlation or the exterior fit.
Their normal traces on the rays are
\[
              g_e(t)=\xi_e(t-c_0),\qquad \sum_e\xi_e=0.       \tag{AJ1}
\]
The mixed noise-stability Hessian against these traces consists
of a microscopic Gaussian-scale probe and a constant Gaussian
volume multiplier. The volume multiplier vanishes to first
order for exactly balanced competitors.

Here is a nonlinear consequence. Suppose \(A=(I+w)(T)\)
is balanced and stationary for Gaussian noise stability,
where \(w\) is a smooth compactly supported displacement
and \(\eta=\|w\|_{C^1}\) is sufficiently small. Put \(p=w(0)\).
Uniformly for \(r\) sufficiently close to one,
\[
                       |p|\le C(\eta^2+h\eta).              \tag{AJ2}
\]
There is also a version with weighted deformation energies
below. No matching of the outer deformation to a prescribed
translated model is required. The coarse chart itself is a
hypothesis.

## The Gaussian-preserving adjoint fields

For a fixed centered triple \(\xi_e\), choose a linear polynomial
\(L\) and a trace-free homogeneous quadratic \(Q\) with
\(L(u_e)=Q(u_e)=\xi_e\). Both interpolation problems are
invertible on the centered triple plane, by the regular
three-direction frame, also for the doubled angles.
Write \(G(s)=\phi_2(su_e)\), independent of the ray, and let
\[
 F_o(s)=-c_0\int_0^s G(t)\,dt,\qquad
 F_e(s)=G(0)-G(s),\qquad F=F_o+F_e.
\]
Near zero define the stream function to be
\[
            \psi(x)=L(x)\frac{F_o(|x|)}{|x|}
                           +Q(x)\frac{F_e(|x|)}{|x|^2}.
\]
It is smooth at zero by parity. Outside a fixed disk use
\(\psi(x)=L(x/|x|)F(|x|)\), and interpolate by a smooth
radial cutoff preserving both formulas' traces on the rays.
Set \(V=\phi_2^{-1}J\nabla\psi\). Then \(V\) has zero Gaussian
divergence, and its normal trace is (AJ1) because
\(F'(s)=G(s)(s-c_0)\).
The fields are smooth, of at most linear growth, and have
bounded spatial derivatives of positive order. Indeed
\(F(\infty)=0\) and outside the fixed disk
\[
 \frac{F(s)}{G(s)}
                 =-1+c_0\int_0^\infty e^{-s z-z^2/2}\,dz .
\]
This radial function and its derivatives have the requisite
uniform bounds. Thus the Gaussian-preserving flow is complete.
If stationarity is initially formulated only for compactly
supported fields, radially truncate \(\psi\) on increasing
balls before forming \(\phi_2^{-1}J\nabla\psi\).
The resulting fields have the same polynomial bounds uniformly
and converge locally to \(V\). Dominated convergence in the
Gaussian density derivative passes stationarity to \(V\).

For comparison, for any compactly supported smooth ray
speeds \(f_e\), the Gaussian perimeter mixed Hessian is
\(\sum_e\int(f'_e g'_e-f_e g_e)G\,dt\).
Integration by parts gives
\[
       c_0\sum_e\xi_e\int_0^\infty f_e G\,dt
                 -G(0)\sum_e\xi_e f_e(0).
\]
The adjoint removes all exterior geometry from the first
term once the first-order Gaussian volumes are fixed.

## Exact finite-rate mixed Hessian

Use cyclic edge label vectors \(d_e=e_i-e_j\). Their
diagonal inner products are two and cross inner
products are minus one. Let \(\mathsf K\) be the signed
interface operator with conditional Mehler surface kernel,
and let \(a_r(t)>0\) be the negative inward derivative
of the appropriate pair score contrast. In the centered
ray sector, translation gives
\[
     a_r(t)=r\big(2I_0(1)+I_0(-1/2)\big).
\]
Here \(I_j(c)\) is the conditional integral on a ray at
angle cosine \(c\), with integrand its arclength coordinate
raised to power \(j\). Put \(z=rt/h\). Direct integration
on the half-line gives
\[
 \begin{split}
 I_0(c)&=\frac{\phi(0)}h e^{-(1-c^2)z^2/2}\Phi(cz),\\
 I_1(c)&=crt\, I_0(c)+\phi(0)\phi(z).
 \end{split}
\]
All three off-ray integrals use \(c=-1/2\).
Consequently on \(g\) in (AJ1),
\[
 \bigl((\mathsf K-a_r)g\bigr)_e(t)
   =\xi_e\left[-\frac{2c_0(1-r)\phi(0)}h
                              +B(z)+E_r(z)\right],         \tag{AJ3}
\]
where
\[
 \begin{split}
 B(z)&=3\phi(0)\left[
    \phi(z)-\frac z2e^{-3z^2/8}\Phi(-z/2)\right],\\
 E_r(z)&=\frac{c_0(1-r)\phi(0)}h
                \left[2\Phi(-z)-e^{-3z^2/8}\Phi(-z/2)\right].
 \end{split}
\]
To check the signs, before subtracting the constant in
(AJ3), the \(t\)-part of \(g\) contributes
\(3\phi(0)\phi(z)-(3/2)rt I_0(-1/2)\);
the constant part contributes
\(-c_0(1-r)(2I_0(1)+I_0(-1/2))\).
The factor \(a_r\) is \(r\mathsf K\) on the constant
centered translations.

One has \(B(z)>0\) for \(z\ge0\), by the strict Gaussian
tail inequality \(x\Phi(-x)<\phi(x)\) for \(x=z/2\).
Also \(|E_r(z)|\le C h e^{-c z^2}\) and
\[
                         \int_0^\infty B(z)\,dz=\phi(0).
\]
For the integral of the term being subtracted in the
bracket, change \(z=2x\) and integrate by parts:
\[
 \int_0^\infty 2x e^{-3x^2/2}\Phi(-x)\,dx
       =\tfrac13-\tfrac23\int_0^\infty e^{-3x^2/2}\phi(x)\,dx
       =\tfrac16.
\]
With the Gaussian arclength weight on the ray it follows that
\[
 h^{-1}\int_0^\infty (B+E_r)(rt/h)G(t)\,dt
                         =\phi(0)^3+O(h).
\]

## Uniform nonlinear error on a coarse chart

Let \({\cal F}_{r,V}(A)\) be the derivative of
\(h^{-1}(1-S_r)\) along the frozen field \(V\).
At \(T\) this derivative is zero for every field,
because the adjacent pair scores tie on the rays.
For \(\Phi_s=I+sw\), \(0\le s\le1\), pull the joint
density in \({\cal F}_{r,V}(\Phi_s T)\) back to \(T\)
on both endpoints. Use midpoint \(m\) and normalized
chord \(u\) as in (DJ5), with \(x_\pm=m\pm hu/2\).
The differentiated midpoint and chord are respectively
\((w(x_-)+w(x_+))/2\) and
\((w(x_+)-w(x_-))/h\). The density, the spatial Jacobians,
and the signed logarithmic test have uniform second
parameter derivatives bounded by a Gaussian-polynomial
majorant times
\[
 |w(x_-)|^2+|w(x_+)|^2+|Dw(x_-)|^2+|Dw(x_+)|^2
                         +h^{-2}|w(x_+)-w(x_-)|^2 .
\]
Here the small \(C^1\) bound ensures bi-Lipschitzness
of the transformed chord and uniform derivative
bounds on the two Jacobians. The log-density test
has polynomial first two derivatives in \((m,u)\)
by the growth and derivative bounds on \(V\);
its last chord quotient is an integral of \(DV\).
A disagreement in \(T\) confines the midpoint to
within \(h|u|/2\) of a supporting line. Hence the
normalizing \(h^{-1}\) is canceled by the strip
thickness, giving second parameter derivative
\(O(\eta^2)\).

More precisely, for a sufficiently small fixed \(c>0\)
define the thickened trace energy
\[
 {\cal A}_h(w)=\sum_e h^{-1}\int_{\mathbb R^2}
       e^{-c|x|^2-c\,\operatorname{dist}(x,\mathbb R u_e)^2/h^2}
                 \bigl(|w(x)|^2+|Dw(x)|^2\bigr)\,dx .
\]
The same bound for the second parameter derivative is
\(C{\cal A}_h(w)\). For the chord term use Cauchy–Schwarz
on its integral of \(Dw\) along the segment. Every point
\(x\) of that segment then lies within \(h|u|\) of the
supporting line in the strip test. Change variables to
that point and integrate the resulting Gaussian tail
in \(u\), absorbing the polynomial factor by decreasing
\(c\). The two endpoint terms are the same calculation
without segment averaging.

The first derivative in the chart parameter is the
mixed shape Hessian
\[
 \left.\frac d{ds}{\cal F}_{r,V}(\Phi_s T)\right|_{s=0}
             =-\frac2h\sum_e\int_0^\infty
                    f_e(t)((\mathsf K-a_r)g)_e(t)\,G(t)\,dt,
 \qquad f_e(t)=w(tu_e)\cdot n_e .
\]
Indeed the pair-density derivative of the moving cells
gives the interaction against \(\mathsf K\), and the
derivative of their observation points gives \(-a_r\).
All first-variation density and tangential terms multiply
a score contrast that vanishes on the reference interface.

By differentiating the masses along the moving rays,
exact balance of \(A\) and \(T\) gives
\[
     \left|\sum_e\xi_e\int_0^\infty f_e G\,dt\right|
                    \le C {\cal A}_{\rm tr}(w),\qquad
 {\cal A}_{\rm tr}(w)=\sum_e\int_0^\infty e^{-ct^2}
                  (|w(tu_e)|^2+|Dw(tu_e)|^2)\,dt .
\]
For verification, the mass derivative on the \(e\)-th
ray is its oriented line integral with numerator
\(w(tu_e)\cdot J(u_e+sDw(tu_e)u_e)\) and density at
\(\Phi_s(tu_e)\). Its parameter derivative is
bounded by a Gaussian weight times
\((1+t)|w|^2+|w||Dw|\).
The centered ray triple \(\xi\) is a linear combination
of the three mass constraints via the vectors \(d_e\).
Thus the constant \(O(h)\) in (AJ3) costs at most
\(C{\cal A}_{\rm tr}(w)\) after normalization.

Replace \(f_e(t)\) in the microscopic part of (AJ3)
by \(p\cdot n_e\). The error is at most
\[
 {\cal A}_{\rm mic}(w)=
 C h^{-1}\sum_e\int_0^\infty
          e^{-ct^2/h^2}|w(tu_e)-p|G(t)\,dt .
\]
The probe has positive leading mass \(\phi(0)^3\).
Use the two centered triples
\(\xi_e=n_e\cdot e_j\), \(j=1,2\), where \(e_1,e_2\)
are the physical coordinate vectors.
The frame identity gives \(\sum_e\xi_e n_e=(3/2)e_j\).
On actual stationary \(A\) both frozen flow derivatives
vanish. Combining the linear and quadratic estimates
proves
\[
             |p|\le C\bigl({\cal A}_h(w)+{\cal A}_{\rm tr}(w)
                                       +{\cal A}_{\rm mic}(w)\bigr).
                                                               \tag{AJ4}
\]
The first two energies are at most \(C\eta^2\); the
last is at most \(C h\eta\) by the Lipschitz bound.
This concludes (AJ2).

Unlike a comparison to a fixed balanced displaced model,
the adjoint probe does not impose any first-order exterior
fit. The remaining requirements are the coarse chart or
analogous control of the three deformation quantities in
(AJ4). This argument alone does not supply those requirements
for arbitrary maximizers.
