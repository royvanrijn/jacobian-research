# Cyclic replacement of balanced all-equal orbit support

Let \(f\) be an ordinary balanced planar three-cell maximizer at
\(0<r<1\). Encode labels by \(u(x)\in\{1,\omega,\omega^2\}\) for
\(\omega=e^{2\pi i/3}\), and rotate physical space by \(R\) through
\(120^\circ\). Suppose there are no two-equal rotation orbits, up to
null sets. Let \(O\) be the all-equal orbit support and write
\(u=u_0+u_++u_-\) for its invariant and two cyclic characters.
Thus \(u_0=u1_O\), and \(u_\pm\) are the assignments on the two
all-distinct orbit types. Put
\[
 Q(v)=\langle v,T_r v\rangle_{\mathbb C},\qquad d=1-r^2,
 \qquad S_r(f)=\tfrac13+\tfrac23Q(u).
\]
Here the complex inner product is conjugate-linear in its first
argument, and \(Q\) is real and nonnegative. Rotation commutes with
\(T_r\), so different characters are orthogonal in \(Q\).

There is simplex rigidity in this class in each of the following
situations.

* All of \(O\) lies in a centered disk of radius \(a\) with
  \(ra^2/(1-r^2)\le.39\).
* All of \(O\) lies in the three disks of radius \(a\) centered at
  \(x_0,Rx_0,R^2x_0\), for \(|x_0|>0\) and
  \(a/|x_0|<3/(4\sqrt3+8(1-r))\).

The two replacements below also give exclusions for a balanced
central portion of \(O\) with little interaction with the
remaining all-equal assignment. These tests use global maximality
through a finite competitor. They allow disconnected supports
and do not need the local seam equations.
[Rotation types and character energy](THREE_CELL_CYCLIC_ORBIT_EXCHANGES.md) ·
[Invariant seam rigidity](THREE_CELL_CYCLIC_MONO_PURE_GLUING.md)

## A balanced cyclic replacement test

Take a rotation-invariant measurable \(C\subset O\), with equal
Gaussian masses of its three original labels. Let \(u_C=u1_C\),
\(u_{\rm ext}=u_0-u_C\), and \(b_+=T_ru_+\). For a competitor
supported on \(C\) taking all-distinct cyclic labels,
write \(w_C\) for its complex assignment, with
\(w_C(Rx)=\omega w_C(x)\). Each orbit is balanced, so the replacement
of \(u_C\) by \(w_C\) leaves all masses unchanged. Orthogonality
of the three characters gives the necessary inequality
\[
   Q(u_C)+2\operatorname{Re}\langle u_C,T_r u_{\rm ext}\rangle
       \ge Q(w_C)+2\operatorname{Re}\langle w_C,b_+\rangle .      \tag{CP1}
\]
In particular, multiplying \(w_C\) by one of the three roots
makes its cross term nonnegative. Alternatively choose at each
orbit a phase maximizing \(\operatorname{Re}(\overline{w_C}b_+)\).
Since \(b_+(Rx)=\omega b_+(x)\), the maximizing phase can be made
equivariant by choosing it on a fundamental sector and extending
by rotation. The self term is nonnegative, giving
\[
 Q(u_C)+2\operatorname{Re}\langle u_C,T_r u_{\rm ext}\rangle
    \ge 2\int_C\max_{j\in\{1,\omega,\omega^2\}}
                         \operatorname{Re}(\bar j b_+)\,d\gamma_2
    \ge \int_C |b_+|\,d\gamma_2 .                               \tag{CP2}
\]
Thus interactions with the remaining all-equal assignment must
pay for both the cyclic fill energy in (CP1) and the original
cyclic score on the proposed patch in (CP2). We use (CP1)
with an explicit fill in the next two sections.

The entire set \(O\) has equal label masses: each all-distinct
orbit contributes equally to all labels, and \(f\) is balanced.
Taking \(C=O\) in (CP1) eliminates \(u_{\rm ext}\).

## A centered disk comparison

Suppose \(C\) lies in \(B_a(0)\). Put
\(I=\int_C|x|\,d\gamma_2(x)\), \(z=ra^2/d\), and set
\[
      k(z)=\tfrac13(e^z+2 e^{-z/2}),\qquad
      c_1=\tfrac{3\sqrt3}{2\pi}.
\]
Consider centered regular cyclic sectors with rotation angle
\(\phi\), taking root value \(T(\arg x-\phi)\) on \(C\).
Averaging their self energy over \(\phi\) gives
\[
  \int Q(1_C T(\arg x-\phi))\,\frac{d\phi}{2\pi}
       =\sum_{m\in\mathbb Z}|\widehat T(m)|^2 Q(1_Ce^{im\arg x})
       \ge c_1^2 Q(1_Ce^{i\arg x}).                              \tag{CP3}
\]
The right inequality keeps the first angular harmonic of the
three sectors, whose normalized Fourier coefficient is \(c_1\).
Each Fourier energy is nonnegative. Hence (CP1) holds with
\(c_1^2 Q(1_Ce^{i\arg x})\) in place of its right side.

Write \(t=r|x||y|/d\), \(\theta=\arg y-\arg x\), and
\[
  K(t,\theta)=\tfrac13\sum_{j=0}^2
                      e^{t\cos(\theta+2\pi j/3)} .
\]
This is the average of the angular Mehler factor in the
invariant character. Its first derivative in \(t\) is the
corresponding real factor for \(Q(1_Ce^{i\arg x})\).
Indeed \(C\) is invariant under rotation of \(y\), and the
real inner product of the phase characters contributes
\(\cos(\arg y-\arg x)\). The second and third moments of the
three cosines are \(1/2\) and \(\cos(3\theta)/4\).
Jensen applied with weights proportional to their squares yields
\[
 K''(t,\theta)\ge \tfrac12 e^{-t/2},\qquad
 K'(t,\theta)\ge \tfrac t2 e^{-t/4}.
\]
For the last inequality integrate from zero, where \(K'=0\),
and apply Jensen to the integral. The Mehler factor outside this
angular average is \(d^{-1}\exp[-r^2(|x|^2+|y|^2)/(2d)]\).
Using \(|x||y|\le(|x|^2+|y|^2)/2\) and the radius bound gives
\[
                 Q(1_Ce^{i\arg x})
        \ge \frac{r}{2d^2}\,e^{-(r+1/4)z} I^2 .                \tag{CP4}
\]

For \(u_C\), the same Mehler average uses \(K(t,\theta)\).
One has \(1\le K(t,\theta)\le k(t)\). The lower bound is Jensen
using the mean-zero cosines. For the upper bound, the angular
Fourier series of \(e^{t\cos\theta}\) has nonnegative coefficients
for \(t\ge0\), by the power-series expansion of
\(\exp(t e^{i\theta}/2)\exp(t e^{-i\theta}/2)\). The average over
the three rotations keeps only multiples of three, so the maximum
occurs at \(\theta=0\). Also \((k(t)-1)/t^2\) is increasing: its
power-series coefficients are nonnegative, and the linear term
of \(k(t)\) vanishes. For the constant-one part of the kernel,
balance gives
\[
 \left|\int e^{-r^2|x|^2/(2d)}u_C\,d\gamma_2\right|
   \le \frac{r^2}{2d}\int_C |x|^2d\gamma_2
   \le \frac{r^2 a}{2d} I.
\]
For the remaining part, bound \(K-1\) by
\(t^2(k(z)-1)/z^2\), take absolute values of the label product,
and drop the Gaussian attenuation factors. It follows that
\[
     Q(u_C)\le\frac{r}{d^2}
                   \left[\frac{r^2 z}{4}+\frac{k(z)-1}{z}\right]I^2.
                                                               \tag{CP5}
\]
In particular (CP1), (CP3), and (CP5) require
\[
 2\operatorname{Re}\langle u_C,T_r u_{\rm ext}\rangle
     \ge \frac{r}{d^2}
       \left[\frac{c_1^2}2e^{-(r+1/4)z}-\frac{r^2z}{4}
                           -\frac{k(z)-1}{z}\right]I^2.         \tag{CP6}
\]
The bracket decreases with both \(r\) and \(z\). The directed
calculation at \(r=1,\ z=.39\) gives a positive lower bound.
Therefore if \(C=O\) and \(ra^2/d\le.39\), then \(I=0\) and
the all-equal type is null. The circular widths are consequently
all \(1/3\). The strict equal-width comparison proves the
simplex.

For a concrete separated-region consequence take \(r\in[.90,.91]\),
\(C\subset B_{1/4}(0)\), and let \(m=\gamma_2(C)\ge10^{-3}\).
Assume the remaining all-equal support is outside \(B_{13/5}(0)\).
The planar density bound gives \(I\ge (2\sqrt2/3)m^{3/2}\)
by filling the lowest radii first. Conditional on \(X=x\in C\),
the Ornstein–Uhlenbeck endpoint \(Y=rx+\sqrt d\,G\) can reach
\(O\setminus C\) only when
\(|G|\ge(13/5-r/4)/\sqrt d\). The left side of (CP6) is thus
at most \(2m\exp[-(13/5-r/4)^2/(2d)]\). The directed calculation
shows this is strictly less than the lower bound in (CP6).
Hence such a balanced central all-equal patch is impossible.

## Three off-center disks

Suppose \(C=C_0\cup RC_0\cup R^2C_0\) with the copies disjoint,
\(C_0\subset B_a(x_0)\), and the three original label masses on
\(C\) equal. Since \(u_C\) is invariant, the label masses on each
copy are equal. Write \(m_0\) for the mass of one copy, and choose
a fill \(w_C\) equal to the single root \(\omega^j\) on copy \(j\).
Comparing the self energies, each within-copy different-label
pair gains \(3/2\) in the real complex product, and each between-copy
same-label pair loses \(3/2\). Other pairs are unchanged.
The within-copy gain occupies measure \(2m_0^2/3\) per copy.
The between-copy loss occupies \(m_0^2/3\) per ordered pair of
copies. Consequently
\[
 Q(w_C)-Q(u_C)\ge 3m_0^2
    \bigl(\inf_{\rm same\ copy} M_r-\sup_{\rm different\ copies}M_r\bigr).
\]
The Gaussian density relative to the product law is
\[
 M_r(x,y)=d^{-1}
   \exp\left[\frac{r}{2(1+r)}(|x|^2+|y|^2)
                         -\frac{r}{2d}|x-y|^2\right].
\]
Write \(p=|x_0|\). Within one copy, distance is at most \(2a\);
between copies it is at least \(\sqrt3p-2a\). All radii are
in \([p-a,p+a]\) under the stated ratio condition.
Thus the same-copy minimum strictly exceeds the different-copy
maximum whenever
\[
      (\sqrt3p-2a)^2-4a^2
            >2(1-r)((p+a)^2-(p-a)^2),
\]
which is exactly \(a/p<3/(4\sqrt3+8(1-r))\). In particular all
three disks are disjoint at this ratio. For \(C=O\), (CP1)
contradicts the strict gain whenever \(m_0>0\), proving the
second assertion. For a proper balanced subset \(C\) the same
positive self gain is a lower bound for its necessary remaining
all-equal interaction.

    .venv/bin/python -B research/plurality-stability/check_three_cell_cyclic_core_purification.py

[Directed numerical checks](check_three_cell_cyclic_core_purification.py)
