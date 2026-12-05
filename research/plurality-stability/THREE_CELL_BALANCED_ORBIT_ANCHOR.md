# Balanced orbit assignments for the cyclic dilation anchor

Let \(f=1_A\) be an ordinary balanced planar three-cell assignment,
\(P=(I+G+G^2)/3\) the cyclic projection, and \(F=Pf,\ H=f-F\).
Let \(R\) denote physical rotation by \(120^\circ\), \(C\)
the matching label cycle, and
\[
                        Gf(x)=C^{-1}f(Rx).
\]
Fix a base \(0<r<1\) and a rate \(0<s<1\) at which the
centered simplex \(T\) is globally optimal. This permits
proved lower anchors and conditional upper anchors at a
rightmost contact. With
\(\lambda^2=r(1-s^2)/(s(1-r^2))\), let
\(J(s)=S_s(T)-S_s(D_\lambda F)\), where
\(D_\lambda F(x)=F(x/\lambda)\).

A permutation of the three rotation-coded labels on each physical
orbit preserves \(F\) pointwise. It gives six alternatives, including
alternatives to the cyclic mixtures restricted to radial sets.
The displacement scale and two quota conditions admit exact
finite priced support on this larger family. The resulting
reserve is for the same \(J(s)\) and positive angular loss used
in the bound on the dilation probe (DC6).
[Original radial phase comparison](THREE_CELL_BALANCED_ANGULAR_ANCHOR.md)
[Angular-matched \(J(s)\) identity](THREE_CELL_ANGULAR_MATCH_CONTACT_EXIT.md)

## OA1. The exact quotient-orbit support

Choose a fixed fundamental wedge \(\Omega\) of opening
\(2\pi/3\), and for \(x\in\Omega\) put
\[
 L_j(x)=C^{-j}f(R^j x),\qquad \bar L(x)=\tfrac13\sum_j L_j(x)=F(x).
\]
The three \(L_j\) are ordinary label vectors. Up to boundary
sets of measure zero each orbit meets \(\Omega\) once.
For \(\pi\in S_3\) define the replacement on the orbit by
\[
               f^\pi(R^j x)=C^j L_{\pi(j)}(x).
\]
Its cyclic projection equals \(F\), since the three rotation-coded
labels have the same multiset. The choices may depend measurably
on \(x\), or be mixed with simplex-valued probabilities
\(u_\pi(x)\). Write \(p_*=(1,1,1)/3\) and define
\[
  \zeta_\pi(x)=\tfrac13\sum_j C^j(L_{\pi(j)}-\bar L)(x).
\]
It is the new orbit mean minus \(p_*\), since the orbit
average of \(F\) is \(p_*\).
For the scaled problem take the quotient law
\(d\mu_\lambda(x)=3\lambda^2\phi_2(\lambda x)\,dx\) on
\(\Omega\). Then balance is exactly
\[
                  \int_\Omega\sum_\pi u_\pi\,\zeta_\pi
                                         \,d\mu_\lambda=0 .
\]
For \(Q\in L^2(\gamma_2)^3\), let
\[
 a_\pi(x)=\tfrac13\sum_j
  [C^j(L_{\pi(j)}-\bar L)(x)]
             \cdot (T_{\sqrt s}Q)(\lambda R^j x).
\]
The exact support in direction \(Q\) of the scaled smoothed
residuals of this balanced family is
\[
 \mathcal M_s(Q)=\inf_{\xi\in\mathbf1^\perp}
       \int_\Omega\max_{\pi\in S_3}
                    (a_\pi(x)-\xi\cdot\zeta_\pi(x))
                                                        \,d\mu_\lambda .
                                                               \tag{OBA1}
\]
To justify exactness, the set of six-component measurable
weights is weak-* compact and its linear image in the
two quota dimensions and one score dimension is compact
and convex. All the displayed linear functionals are
integrable; this follows from the bounded labels and
Cauchy--Schwarz on the scaled physical law. Each orbit
has three possible histograms. When the coded tuple is
constant, the quota deviation vanishes. For a coded
two-equal tuple, the attainable quota vectors are the
three rotations of one vector of norm \(\sqrt2/3\).
For a coded all-distinct tuple, they include \(e_i-p_*\)
for all \(i\), and zero. These claims follow by enumerating
the position of the singleton in the two-equal case,
and by distinguishing the two cyclic orders in the
all-distinct case. Consequently the quota image contains
a centered disk of radius
\[
 \frac12\left[\frac{\sqrt2}{3}\mu_\lambda(D_2\cap\Omega)
                   +\sqrt{\frac23}\mu_\lambda(D_3\cap\Omega)\right],
\]
where \(D_j\) denotes the rotation-invariant set of orbits
with \(j\) distinct coded labels. One obtains the disk by
integrating the support of the equilateral triangle
available at each orbit. Unless the residual vanishes,
this gives an interior point and a finite supergradient
in the two quota dimensions. Its two coordinates yield
(OBA1). For a zero residual the identity is immediate.
The uniform mixture has zero residual, so the support
is nonnegative.

The mixed competitor is simplex-valued and balanced,
and is admissible in the value comparison at \(s\)
by the usual fractional purification. Its orthogonal
cyclic and noncyclic parts have no cross energy, even
after scaling. Consequently
\[
                           J(s)\ge \mathcal M_s(Q)^2
                  \qquad(\|Q\|_{L^2(\gamma_2)}=1).           \tag{OBA2}
\]
This contains the radial phase comparison (BA2)–(BA5),
since the cyclic rotations of the coded tuple are
among its six choices. It also permits different
choices at different quotient angles of one radius.

## OA2. A closed first-degree reserve

Write
\[
       I_3=\int_{\lambda D_3}|x|\,d\gamma_2(x),\qquad
       m_2=\gamma_2(\lambda D_2),\qquad
       c_1=\frac{3\sqrt3}{2\pi}.
\]
An explicit consequence of the same competitor family is
\[
                    J(s)\ \ge\ \frac{2s}{3}
                 \left(\frac{c_1}{\sqrt2}I_3+
                                   \frac{m_2^{3/2}}9\right)^2 .
                                                               \tag{OBA3}
\]
Here each \(D_j\) is the union of complete physical orbits.
Use complex label encoding \(1,\omega,\omega^2\),
\(\omega=e^{2\pi i/3}\). A centered label vector's squared
norm is \(2/3\) times the squared modulus of its complex
encoding.

On \(D_3\), \(F=p_*\). Each orbit can take any phase of
the reverse cyclic order in physical labels. These three
options preserve balance separately on the orbit.
The normalized reverse linear harmonic is
\(z_-(x)=(x_1-i x_2)/\sqrt2\). Choose the pointwise nearest
reverse phase to \(e^{i\alpha}z_-(x)\); equivariance makes
this choice consistent across the orbit. Averaging over
\(\alpha\) gives the best projected real inner product
at least \((c_1/\sqrt2)I_3\): the circular mean of the
largest cosine against the three roots is \(c_1\).
We choose this entire contribution with one fixed
probe orientation \(\alpha\).

For \(D_2\), let \(d\) denote the difference of the two
coded complex roots, singleton minus repeated root.
If the singleton occupies position \(j\) and
\(\eta=\omega^j\), the physical invariant part of the
residual is \(d\eta/3\), and its reverse cyclic part
at the chosen representative is \(d\bar\eta/3\).
These formulas follow by expanding the three-element
Fourier transform of the coded tuple and multiplying
the \(j\)-th physical entry by \(\omega^j\).
In the scaled physical wedge, impose zero mean of
the invariant part on \(D_2\) alone. For any chosen
orientation \(\alpha\), the support in reverse-linear
direction \(e^{i\alpha}z_-\) is bounded below by
\[
  \inf_{\xi\in\mathbb C}
    \int_{\lambda D_2\cap\Omega}
       \max_{\eta^3=1}\frac13
       {\rm Re}\{\eta(\bar d e^{i\alpha}z_-(x)-\bar\xi d)\}
                                                          \,3d\gamma_2(x).
\]
This is the exact scalar price formula on this part,
with an interior quota image from the three available
phases. It is at least
\((\sqrt3/6)\inf_{\xi}\int |z-\bar\xi|\,d\sigma(z)\),
where \(\sigma\) is the image of \(3\gamma_2\) restricted
to \(\lambda D_2\cap\Omega\) by
\(z=e^{i\alpha}z_-(x)\bar d/d\). We used
\(\max_{\eta^3=1}{\rm Re}(\eta z)\ge |z|/2\) and
\(|d|=\sqrt3\). The three possible factors \(\bar d/d\)
are \(-1,-\omega,-\omega^2\). The corresponding images
of the fundamental wedge after reflection and scaling
have disjoint interiors. Thus this image measure,
of mass \(m_2\), has density bounded by \(3/\pi\).
For any point \(z_0\),
\[
 \int |z-z_0|\,d\sigma(z)\ge
   \int_0^{\sqrt{m_2/3}}(m_2-3t^2)\,dt
                       =\frac{2m_2^{3/2}}{3\sqrt3}.
\]
This gives the \(m_2^{3/2}/9\) term for every
orientation of the probe. It combines with the
chosen contribution from \(D_3\) since the two parts
are individually balanced. \(D_1\) has zero residual.
Keep their common normalized first-degree probe in
the residual energy at \(s\), multiply by \(s\) and
by \(2/3\) for the complex normalization, to prove
(OBA3).

## OA3. Strict gain in the relaxation and the remaining gap

For a balanced radial partition, \(F=p_*\) and every
orbit lies in \(D_3\). The orbit comparison can
choose the exact reverse simplex at the scaled rate
and attains the full residual reserve
\(S_s(T)-1/3\). Radial phases leave every candidate
radial and cannot obtain a nonzero first-degree
probe. In fact at \(s=.90\) their full value is below
\(.768\), by the radial degree-two and degree-four
caps in (JR10) and the upper spectral factor \(s^6\)
on the remaining nonconstant degrees. The simplex
value from (D0) is above \(.79\). This proves strict
improvement of the comparison class for an ordinary
balanced input. The radial input is an example of
the two competitor families, not a maximizing
partition or a contact.
[Exact radial moment caps](THREE_CELL_JOINT_RADIAL_DUAL.md#a-strict-comparison-near-pure-radial-profiles)
[Simplex stability value](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

For a contrasting pilot, the conical three-shift field
\((T+T_\delta+T_{-\delta})/3\) with \(\delta\approx .3445\)
has only two-equal and constant coded tuples, if used
as a putative \(F\). Indeed within distance \(\delta<\pi/3\)
of a ray the shifted copies have exactly two labels,
and away from these disjoint strips they agree.
Thus \(m_2=3\delta/\pi\approx .329\) and \(I_3=0\).
At \(s=.8825\), the elementary lower reserve (OBA3)
is about \(2.6\cdot10^{-4}\). It is only about
\(0.0036\) in the normalization \(J(s)/(C(s)B)\)
of (FLC4), using \(r=.90,B=.06\).
Hence this universal first-degree lower bound does
not by itself eliminate that moderate-defect profile.
Indeed the reverse cyclic residual amplitude on a
two-equal orbit is exactly \(1/\sqrt3\). On the
conical \(D_2\) it follows that every admissible
normalized complex first-degree support is at most
\(m_2\sqrt\pi/(2\sqrt3)\) by the radial first
Gaussian moment. Thus even the optimized certificate
using only the first-degree probe contributes at most
\(s\pi m_2^2/18\), about \(.0167\) or \(.23\) in the
normalized reserve. This is below the illustrative
\(.945\) lower-anchor reserve in (FLC4).
A floating-point 36-orientation pilot with 48-point
Laguerre and Legendre quadratures and numerical prices
gave a first-degree test near \(.00316\), or normalized
reserve \(.0434\). The exact support (OBA1) can use other
probes and the true joint orbit assignments. The pilot treats
the field as a shape input only; it is not an
actual right contact.
[Lower-anchor moment dual](THREE_CELL_FINITE_LOWER_ANCHOR_DILATION_CAP.md#fourth-moment-certificate-and-explicit-conditional-entry)

At a contact, the positive angular loss has mass
\(B=S_r(f-Pf)\). Inserting (OBA2) or (OBA3) into that
same lower-anchor moment dual improves the admissible
DC6 radial moment constraint and keeps score geometry,
balance and value on one assignment. It does not
supply an unconditional upper bound on the DC6 probe
on \([.90,.91]\) or establish equality of any new
global simplex interval.
