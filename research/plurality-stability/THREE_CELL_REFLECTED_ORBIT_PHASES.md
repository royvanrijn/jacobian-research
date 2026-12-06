# Reflection pairing and balanced phase exchanges on mixed orbits

Use the physical \(120^\circ\) rotation characters of an ordinary
balanced planar three-cell assignment encoded by
\(u\in\{1,\omega,\omega^2\}\). Let \(D\) be its physical two-equal
orbit set, \(D_j=1_Du_j\), \(W_0=1_{E_0}u_0\), and
\(U_-=1_{E_-}u_2\). The masking by missing coded label \(\ell\)
gives \(D_2=-\bar\ell\,\overline{D_0}\) on \(D^\ell\) by (PH1).
We prescribe the following geometry of this mixed support.

Choose one reference ray for each \(\ell\), with rays related by a
\(120^\circ\) rotation and the matching label cycle. At each radius,
\(D^\ell\) is the angular strip of half-width \(a(R)\in[0,\pi/6]\)
about its ray. In this strip the two available coded labels are
\(i,j\ne\ell\). The repeated coded label is \(i\) on the positive
half and \(j\) on the negative half, with consistent conventions
on all radii and on rotated copies. A reflection-odd assignment
has \(D_0(R,-\theta)=-D_0(R,\theta)\) in coordinates about each
ray. In particular it interchanges \(i,j\) in each coded slot
under reflection. No reflection condition is placed on the
pure assignments outside \(D\).
[Physical rotation types](THREE_CELL_CYCLIC_ORBIT_EXCHANGES.md#oe1-exact-orbit-types-and-rotation-cuts)
· [Mixed phase law (PH1)](THREE_CELL_MIXED_ORBIT_PHASE.md#exact-conditional-phase-and-covariance)

When \(D\) has positive mass and \(E_0,E_-\) are null, no
reflection-odd assignment with this geometry is a Gaussian
noise-stability maximizer at any \(0<r<1\). There is a strict
ordinary balanced improvement with the same cyclic projection.
The proof also gives a uniform exchange reserve for a specified
two-band family with arbitrary exterior \(E_0,E_-\). These
statements concern the reflected class.

## The exact folded kernel and the best odd phase

Represent each mixed orbit by its point in \(D^1\), orient the
ray of \(D^1\) at angle zero, and let \(d\mu=3d\gamma_2|_{D^1}\).
For score rate \(s\), the mixed energy is
\[
 Q_s(D_0)+Q_s(D_2)
    =\operatorname{Re}\iint_{(D^1)^2}
       \overline{D_0(x)}D_0(y)K_s(x,y)\,d\mu(x)d\mu(y),
 \qquad
 K_s(x,y)=\tfrac13\sum_{j=0}^2(1+\omega^j)M_s(x,R^jy).
                                                               \tag{RO1}
\]
The invariant term contributes \(1\) on each rotation.
For the reverse term use \(D_2=-\overline{D_0}\) on \(D^1\) and its
character two on rotated copies. Conjugation inside the real part
gives the factor \(\omega^{-2j}=\omega^j\).
The resulting Hermitian form is nonnegative on arbitrary complex
perturbations of \(D_0\), since it is the sum of two OU energies.

For fixed radii, write \(K_s(\theta)\) for the kernel with angular
difference \(\theta\) from \(x\) to \(y\). It satisfies
\(K_s(-\theta)=\overline{K_s(\theta)}\). Its real part is a positive
radial factor times
\[
 2e^{b\cos\theta}
   +\tfrac12\big[e^{b\cos(\theta+2\pi/3)}
                        +e^{b\cos(\theta-2\pi/3)}\big],
 \qquad b=\frac{s|x||y|}{1-s^2}.
\]
It is strictly decreasing on \(0<\theta\le\pi/3\).
Indeed the negative of the sum of the two satellite
\(\sin(\theta\pm2\pi/3)e^{b\cos(\theta\pm2\pi/3)}\) terms,
divided by \(\sin\theta\,e^{b\cos\theta}\), equals
\[
 e^{-v}\big[\cosh u+\sqrt3\,\cot\theta\,\sinh u\big],
 \qquad u=\tfrac{\sqrt3}{2}b\sin\theta,\quad
 v=\tfrac32b\cos\theta.
\]
Here \(0\le u\le v\) and \(\sqrt3\cot\theta\,u=v\).
Monotonicity of \(\sinh u/u\) bounds the expression by
\(e^{-v}(\cosh v+\sinh v)=1\). The derivative of the main
term therefore dominates the satellites with strict sign.

For a reflection-odd assignment, folding both source halves
in (RO1) leaves the real kernel
\[
 2\big[\operatorname{Re}K_s(\alpha-\theta)
                   -\operatorname{Re}K_s(\alpha+\theta)\big]>0
 \qquad(\alpha,\theta>0),
\]
at the two respective source radii. The range of widths ensures
\(\alpha+\theta\le\pi/3\). On the positive half of \(D^1\) the
possible \(D_0\) values are the same three phases of one
constant \(c\) with \(|c|=1/\sqrt3\). On the negative half they
are the opposite phases. Thus constant \(D_0=c\) on the positive
half and \(D_0=-c\) on the negative half maximizes the odd mixed
energy. Any odd assignment using more than one phase on positive
measure has strictly smaller mixed energy. This compares the
mixed energy alone, allowing separate interactions with \(E_0,E_-\)
in the full objective.

## A strict balanced improvement without an exterior residual

Take one of the best odd phases just described. Its folded
complex score on the ray at radius \(R\) is \(2ic I_s(R)\), where
\[
 I_s(R)=\int_{D^1\cap\{\theta>0\}}
                   \operatorname{Im}K_s(R,0;y)\,d\mu(y).
\]
For \(R>0\) the imaginary part of the kernel equals a positive
factor times
\(e^{b\cos(\theta+2\pi/3)}-e^{b\cos(\theta-2\pi/3)}<0\)
on this half-strip. Consequently \(I_s(R)<0\) for every \(R>0\).
It is real analytic in \(R\), since the integral is a linear
combination of Gaussian-smoothed bounded fields, and \(I_s(0)=0\).
In particular its values cannot be constant almost everywhere
on the positive-measure radial support of \(D\).

Choose two bounded subsets of the radial support of positive
radial measure on which the values are separated, with the
larger value on the first. They can be chosen with strip
half-width bounded below by a positive constant on both sets.
At angles sufficiently close to zero choose one patch on the
positive side in the first radial set and another of equal
\(\mu\)-mass on the negative side in the second. Multiply \(D_0\)
on both patches by \(\omega\) and \(D_2\) by \(\bar\omega\).
These choices are ordinary coded-slot permutations by (PH1).
The equal masses with opposite \(D_0\) balance the perturbation
exactly. The folded linear score gain is strictly positive.
Indeed on the ray the two contributions to
\(\int\overline{D_0}K_sD_0\) per unit mass are \(2i|c|^2 I_s\)
and \(-2i|c|^2 I_s\), respectively.
The change multiplies their sum by \(\bar\omega-1\).
Its real part is strictly positive at the separated radii,
and stays positive uniformly for sufficiently short angular
patches by continuity of the score. The quadratic remainder
is nonnegative by (RO1). This proves strict improvement over
the best odd phase, hence over every odd phase.

When \(E_0=E_-=\varnothing\), the fixed positive cyclic field is
orthogonal to this balanced residual. The strict comparison is
then for the full objective, independently of its values outside
\(D\). With external residual fields, their linear pairing must
also be accounted for.

## Exact winner implications with an arbitrary exterior

Suppose now that the reflected assignment is an actual winner
for adjusted scores at its base rate \(r\), with complex price
\(\beta\) in the convention that label \(j\) maximizes
\(\operatorname{Re}(\bar j(T_ru-\beta))\).
Let \(\tau\) be the unit direction of the ray with missing
coded label \(\ell\). The coded scores at the three rotated
observations are
\[
 Z_j=T_ru_1+\omega^{-j}(T_ru_0-\beta)+\omega^jT_ru_2
 \qquad(j=0,1,2),
\]
evaluated on the representative. For almost every radius where
the mixed strip has positive width, approach the ray from
opposite sides. The two available labels interchange in every
coded slot by reflection oddness, so they tie in each limiting
\(Z_j\). After multiplying by \(\bar\ell\), this means that all
three \(Z_j\) are real. Taking the three discrete rotation
coefficients yields, on this ray,
\[
 \operatorname{Im}(\bar\ell T_ru_1)=0,\qquad
 T_ru_0-\beta=\bar\ell\,\overline{T_ru_2}.
                                                               \tag{RO2}
\]
The identities extend to the full supporting line by real
analyticity because the radial support has positive measure.
In particular the original adjusted pair scores tie on the
three full reference lines. For an actual maximizer the existing
exact-line consequences apply, including disconnection of all
strict-winner cells in the nonsimplex case.
[Geometry of exact pair-score lines](THREE_CELL_EXACT_LINE_GEOMETRY.md)

At the origin \(T_ru_2=0\) by its character, so \(\beta=T_ru_0(0)\).
The derivative of the invariant score vanishes there.
A real-linear map with character two is a complex multiple
of \(z\mapsto\bar z\), so differentiating (RO2) in the ray
direction gives \(D(T_ru_2)(0)=0\) in the whole plane.
This is the vanishing reverse first moment under the Gaussian
variance \(1-r^2\) in the derivative formula at the origin.

The second equality in (RO2) also gives an exterior source
constraint. Let \(n\perp\tau\), and let \(\gamma_\sigma\) be
the centered scalar Gaussian with variance
\(\sigma^2=1-r^2\). Injectivity of longitudinal Gaussian
convolution on bounded functions gives
\[
 \int\big[W_0(t\tau+vn)-\bar\ell\,\overline{U_-(t\tau+vn)}\big]
                          d\gamma_\sigma(v)=\beta
 \quad\text{for almost every }t>0 .                             \tag{RO3}
\]
In fact the line identity gives this formula first for
\(u_0-\bar\ell\,\overline{u_2}\) on all real fibers. On positive
fibers the other two mixed strips are absent, since their
angles are at least \(\pi/2\) from \(\tau\). On the remaining
strip the mixed expression is \(2D_0\), odd in the transverse
coordinate, and its integral is zero. This proves (RO3)
without bounding the exterior terms. In particular if \(E_0\)
is null, the price vanishes by evaluating \(T_ru_0\) at the
origin and using the reflected mixed strips.

## A uniform two-band reserve for the signed anchor

Suppose the mixed support lies in two radial sets contained in
\([1,1.01]\) and \([3,3.2]\), with half-width at most \(\pi/30\).
Assume the Gaussian mass of the mixed support in each band is
the same number \(m>0\). There is no radial smoothness assumption.
For instance one may use two annuli of equal Gaussian mass
\(1/200\) in the displayed bands and constant half-width
\(\pi/30\). This gives \(m=1/2000\).
Start with the best odd phase from (RO1). On the positive
and negative halves use phase multipliers \((1,\omega)\)
in the inner band and \((\omega,1)\) in the outer band.
The two invariant means cancel exactly, since each half
has mass \(m/2\) in the quotient. Call the resulting mixed
assignment the compensated phase assignment.

For \(s\in[.90,.94]\), its scalar mixed energy exceeds that
of every odd phase by at least
\[
                      \Delta_s=\frac{11m^2}{25(1-s^2)}.        \tag{RO4}
\]
Within a band, same-sign label products do not change.
An opposite-sign pair gains the real part of
\((1-\omega)K_s/3\), or its conjugate variant.
In the rotation \(j=0\) this gives \(M_s(x,y)/3\).
The other rotations give nonnegative gains, since
\(\operatorname{Re}[(1-\omega)(1+\omega^j)]\ge0\), and the
same holds with \(\bar\omega\). Across bands the absolute
product change is at most \(2/3\), and
\(|K_s|\le(4/3)\max_jM_s(x,R^jy)\).
There are \(m^2\) total ordered opposite-sign pairs within
bands and \(2m^2\) ordered cross-band pairs.

The same-copy density on each band is greater than
\(\exp(.29)/(1-s^2)\). The different-band rotated density
is less than \(\exp(-6.6)/(1-s^2)\).
Use the factorization
\[
 M_s(x,y)=(1-s^2)^{-1}
   \exp\left[\frac{s}{2(1+s)}(|x|^2+|y|^2)
                    -\frac{s}{2(1-s^2)}|x-y|^2\right].
\]
Within each band with radii from \(a\) to \(b\),
the squared distance is at most
\((b-a)^2+2b^2(1-\cos(2\pi/30))\).
Between bands the distance is at least \(1.99\), including
after rotation. The directed remaining coefficient
\(e^{.29}/3-(16/9)e^{-6.6}\) exceeds \(11/25\), proving (RO4).

Keep \(W_0,U_-,u_1\) outside the patch fixed. The compensated
invariant and reverse fields can be given conjugate phase
multipliers \(\zeta,\bar\zeta\) for each \(\zeta^3=1\)
without changing their energy or balance. Averaging over
those variants eliminates both of the new exterior cross
pairings. In particular an actual maximizer with the original
odd field must satisfy
\[
 2\operatorname{Re}\big(\langle D_0,T_r W_0\rangle+
                         \langle D_2,T_r U_-\rangle\big)
                   \ge \Delta_r .
\]
This excludes the reflected branch whenever its measured
exterior pairings cannot pay the stated reserve, including
the case of a null exterior. More generally the unflipped
competitors in (OC2), with \(V=U_-\), give the signed bound
\[
               \Gamma_s\ \ge\
                 \tfrac23\Delta_s
                      -\tfrac43\operatorname{Re}\langle D_0,T_sW_0\rangle .
                                                               \tag{RO5}
\]
The \(U_-\) interaction cancels in this lower bound, because
the reference for \(\Gamma_s\) already omits that cross.
Formula (RO5) applies at \(s=129r/125\) for every
\(r\in[.90,.91]\) and can be inserted directly in (OC4)
under its upper-anchor hypothesis.
[Joint signed exchange gain (OC2–OC4)](THREE_CELL_JOINT_ORBIT_UPPER_ANCHOR.md#signed-dilation-inequality)

The reflected support conditions in these statements are
additional hypotheses. The compensating phase example
shows that even with an exactly reflected coded palette the
unrestricted balanced residual optimization cannot impose
reflection oddness. Arbitrary maximizing mixed regions need
not have the stated strip geometry, and the full middle
correlation band is still open.

## An inner tilted-moment exclusion with arbitrary outer fields

Fix \(.90\le r<1\), put \(a=9/4\) and \(\sigma^2=1-r^2\).
Suppose the mixed strips inside \(B_a\) satisfy the preceding
reflection-odd geometry, with no restriction outside \(B_a\).
Suppose \(a(R)\ge\pi/30\) on a radial set
\(I\subset[1,101/100]\) of standard Gaussian radial mass
at least \(1/200\).
If \(U_-\) is even inside \(B_a\), every one of the three
mixed phases on the positive half-strip must carry more
than \(1/20\) of the weighted mixed first moment described
below. In particular, if this half-strip uses at most two
phases inside \(B_a\), the assignment cannot be a winner
for its own adjusted Gaussian scores. The all-equal field
\(W_0\) is arbitrary, and the negative field need not be even
outside \(B_a\).

Indeed the proof of (RO2) needs only a positive-measure
radial set of reflected strips, supplied by \(I\), so its
reverse tilted moment consequence holds with the stated
inner-only hypotheses. Write \(z=y_1+iy_2\) in the coordinates
of the ray of \(D^1\). Differentiating at zero gives
\[
                        \int z u_2(y)\,d\gamma_{\sigma^2 I_2}(y)=0 .
\]
On \(D^1\) use the positive-half phases \(D_0=c\omega^j\),
with \(|c|=1/\sqrt3\), and define their nonnegative weights
\[
 m_j=\int_{\substack{y\in D^1\cap B_a,\;\theta>0\\D_0(y)=c\omega^j}}
                 |y|\sin\theta\,d\gamma_{\sigma^2 I_2}(y),
       \qquad M=\sum_{j=0}^2 m_j.
\]
Reflection pairs opposite phases at the same radius, and
\(z D_2\) is invariant under the three physical rotations.
Using \(D_2=-\overline{D_0}\) on \(D^1\) therefore gives
\[
       \int_{B_a} z D_2(y)\,d\gamma_{\sigma^2 I_2}(y)
                         =-6i\bar c \sum_{j=0}^2\bar\omega^j m_j .
\]
The inner contribution of \(U_-\) vanishes by evenness.
All contributions outside \(B_a\) together have magnitude
at most \(T_\sigma=(a+\sigma^2/a)e^{-a^2/(2\sigma^2)}\),
using \(|u_2|\le1\) and integrating the Gaussian radial
first moment by parts. Hence every such actual winner obeys
\[
 \left|\sum_j\bar\omega^j m_j\right|\le \frac{T_\sigma}{2\sqrt3},
 \qquad
 \frac{m_j}{M}\ \ge\ \frac{1-T_\sigma/(\sqrt3 M)}3
                  \quad(j=0,1,2).                              \tag{RO6}
\]
The second inequality uses
\(\operatorname{Re}(\omega^j\sum_k\bar\omega^k m_k)
 =(3m_j-M)/2\). Without evenness, the outer tail and the
signed tilt of \(U_-\) inside \(B_a\) must together cancel
the displayed inner mixed moment.

Set \(b=101/100\) and \(\vartheta=\pi/30\). Integrate
\(\sin\theta\) from \(0\) to \(\vartheta\) on \(I\).
The tilted radial density relative to the standard radial
density is \(\sigma^{-2}e^{-(\sigma^{-2}-1)R^2/2}\).
Since \(1\le R\le b\) on \(I\), this gives
\[
 \sqrt3 M\ \ge\
 L_\sigma=\frac{\sqrt3(1-\cos\vartheta)}{400\pi\sigma^2}
                      e^{-(\sigma^{-2}-1)b^2/2}.
\]
The ratio \(L_\sigma/T_\sigma\) decreases with \(\sigma^2\).
Up to a positive constant it is
\(e^{(a^2-b^2)/(2\sigma^2)}/[\sigma^2(a+\sigma^2/a)]\).
Its smallest value on the stated range is at \(\sigma^2=.19\).
The directed ratio exceeds \(1.18\) there, which gives
\(m_j/M>1/20\) in (RO6).
This restriction uses ordinary balance and winner consistency
but no shear chart, cyclic defect cap, or independently proved
upper anchor.

## A connected thin annulus forces a phase imbalance

For \(.90\le r\le.96\), let \(a=29/10\) and
\(\alpha=1/1000\). Suppose an actual balanced planar
maximizer has, inside \(B_a\), the reflected-odd mixed strip
geometry on the single radial interval \(J=[1/4,3/4]\), with
half-width in \([\alpha/2,\alpha]\) almost everywhere on \(J\).
Assume there is no other mixed support in \(B_a\), and that \(U_-\)
is even there. This is impossible. The mixed phases are
unrestricted, the all-equal field is arbitrary, and no
geometric condition is needed outside \(B_a\).

Indeed (RO2) again gives the exact pair lines and the vanishing
reverse tilted moment. For each of the three slots write \(g_j\)
for its adjusted difference of the two available scores in the
original indicator normalization, expressed about the reference ray.
It vanishes on the line. Its normal derivative there is a
real-analytic function of radius.

On the open thin wedge with angular distance \(<\alpha/2\) and
radius in the interior of \(J\), the third label cannot be a
strict winner. Otherwise an open set would violate the
prescribed coded palette. Reflection oddness interchanges
the other two labels across the ray. Wherever the normal
derivative is nonzero, the line segment is therefore a
genuine binary interface. If the normal derivative vanished
identically, take the first transverse Taylor coefficient of
\(g_j\) that is nonzero on an open subinterval. Such a coefficient
exists by analyticity and the presence of the two opposite strict
winners. Opposite labels across the ray force its order to be
odd. The line would be a genuine jump arc with zero gradient,
contradicting the reciprocal-gradient bound (IB1). An isolated
zero of the normal derivative inside \(J\) is impossible as
well. Along the adjacent regular line segments its absolute
value would be at most a constant times the distance to the
zero, making the reciprocal integral infinite. Thus all three
normal derivative signs are constant throughout \(J\).
They select the same singleton phase at sufficiently small
positive angle on each radius.
[Reciprocal-gradient bound (IB1)](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux)

Put \(t=1-r^2\) and \(b=3/4\). The operator norm of the
Hessian of a pair score is at most \(H=r^2/t\).
For a unit direction, its second derivative is
\((r^2/t)\mathbb E[(Z^2-1)\,g(Y)]\), where \(g\) is the
difference of the two label indicators, \(Y\) is the conditional
endpoint and \(Z\) its standardized component in that direction.
Thus \(|g|\le1\) and \(\mathbb E|Z^2-1|=4\phi(1)<1\).
At radius \(R\in J\) and angle \(0<\theta\le\alpha\), advance
normally from \((R\cos\theta,0)\), and compare the normal
derivative with its value at \((R,0)\). The error after
dividing the pair score by the positive normal displacement
is at most
\[
 A=H b\big(1-\cos\alpha+\tfrac12\sin\alpha\big).
\]
Call a radius bad if any of the three normal gradient lengths
there is at most \(A\). At every other radius, all three slot
signs persist throughout its strip, so its entire positive
half has the common near-ray phase. Trace (IB1) gives
\(\sum_e\int_{\Sigma_e} a_e^{-1}d\nu_e<1/r\).
The three segments are actual interfaces, hence the bad radial
set satisfies \(\int_{\rm bad}\phi_2(R)\,dR\le A/r\), where
\(\phi_2(R)=(2\pi)^{-1}e^{-R^2/2}\).

Let \(I_t=\int_J R\,d\nu_t(R)\), where \(\nu_t\) is the
radial law of variance \(t\), and use the weights \(m_j,M\)
from (RO6) on this inner mixed support. Since
\[
 \frac{(R^2/t)e^{-R^2/(2t)}}{\phi_2(R)}\le \frac{4\pi}{e r^2},
\]
the fraction of tilted paired weight on the bad radii is at most
\[
 \frac{1-\cos\alpha}{1-\cos(\alpha/2)}
                  \frac{4\pi A}{e r^3 I_t}
 \ \le\ \frac{16\pi b(1-\cos\alpha+\sin\alpha/2)}{e r t I_t}
 \ <\ .358 .                                                    \tag{RO7}
\]
To enclose this ratio, \(tI_t=\int_JR^2e^{-R^2/(2t)}\,dR\)
increases with \(t\), so use \(t=1-.96^2\) and \(r=.90\)
in the favorable denominator. The single good phase gives
\(\left|\sum_j\bar\omega^jm_j\right|\ge(1-2(.358))M\).
Also \(M\ge(1-\cos(\alpha/2))I_t/(2\pi)\).
The same directed calculation bounds the resulting inner
reverse tilt below in magnitude by \(2.22\cdot10^{-9}\).
The even negative field supplies zero inner tilt. Without
any exterior assumption, \(|u_2|\le1\) bounds the outer tilt
above by \((a+t/a)e^{-a^2/(2t)}<7.26\cdot10^{-10}\);
use \(t=.19\) for the upper bound. This contradicts the
vanishing reverse tilt.

This is a stationary-geometry exclusion using second-variation
stability for the gradient budget. It removes the assumed
phase-count restriction of (RO6) for the stated connected
thin mixed annulus. It does not impose a corresponding
annular geometry on arbitrary maxima.

## Replay

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_reflected_orbit_phases.py
~~~

[Directed uniform two-band margin](check_three_cell_reflected_orbit_phases.py)
