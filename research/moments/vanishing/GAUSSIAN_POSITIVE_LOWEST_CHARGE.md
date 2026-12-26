# A positive lowest charge on the Gaussian weight-five face

Let \(W,Z\) be a circular pair with \(E[W^i Z^j]=[i=j]i!\)
and \(Y\) an independent standard Gaussian. All coefficients
may be complex. A charge means \(i-j\) in \(W^i Z^j Y^k\).

**Theorem AP.** Give \(W,Z,Y\) weights \(0,2,1\).
Suppose the entire highest part is
\[
                        W^3 Z^2 Y F(W),\qquad F(0)\ne0,
\]
and there is no \(ZY^2\) term. If any negative charge occurs then
infinitely many positive moments are nonzero. If all charges are
nonnegative, purity implies safety.

The restriction on \(ZY^2\) holds in particular for a constant
quadratic fibre. There is no bound on the ordinary degree. For
negative charges, we first treat a tie involving three terms.
In that case a contour for one angular variable can be chosen
to keep the other angular maximum under control.

## The three terms of weight four

**Lemma AJ.** For weights \((-1,3,1)\) on \(W,Z,Y\) suppose the
entire highest part is
\[
           a W^2 Z^2 + b W^3 Z^2Y + c ZY,\qquad abc\ne0 .        \tag{1}
\]
Then infinitely many positive Gaussian moments are nonzero,
allowing arbitrary lower weights.

Divide the polynomial by \(a\), retaining \(a,b,c\) in the ratios
below. Write \(q=m^{-1/2},\ WZ=m u,\ Y=\sqrt m\,t,\ W=q X\).
As in [the moment integral of AC](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#from-moments-to-local-integrals)
the moment, up to a nonzero common factor, is the integral
against \(du\,dt\,dX/(2\pi i X)\) of the \(m\)-th power of
\[
 G=e^{-u-t^2/2}\left(u^2+(b/a)u^2t X+(c/a)u t/X+O(q)\right).
\]
Here \(u>0,\ t\) real, and the angular integral extracts the
constant term. Each monomial in the remainder contains
\(q^{4+i-3j-k}u^j t^k X^{i-j}\) with a positive integral power
of \(q\). At each radial point we may choose any angular cycle of
winding one in \(\mathbb C^*\).

Use coordinates
\[
 u=v\cos^2\phi,\qquad t=\sqrt{2v}\sin\phi,\qquad
 v>0,\quad -\pi/2<\phi<\pi/2,\qquad du\,dt=\sqrt{2v}\cos\phi\,dv\,d\phi .
\]
On a compact interior rectangle to be specified set
\(X=\sqrt{c/b}\,\zeta/(\sqrt v\cos\phi)\).
Then the angular measure is \(d\zeta/(2\pi i\zeta)\). At \(q=0\)
we have
\[
 G_0=e^{-v} v^2 f(\phi,\lambda z),\qquad
 z=(\zeta+\zeta^{-1})/2,\quad
 \lambda=2\sqrt2\,b\sqrt{c/b}/a,\quad
 f(\phi,T)=\cos^3\phi\,(\cos\phi+T\sin\phi).                    \tag{2}
\]
We construct contours with only finitely many absolute maxima,
all stationary with negative definite real part of the log Hessian.
An important feature is that the central maximum at \(z=0\)
and a possible endpoint maximum at \(z=1\) can be separated
even when their moduli agree.

### The horizontal contour

For \(|w|\le1/\sqrt3,\ 1-3w^2\ne0\) set
\[
    T(w)=\frac{4w}{1-3w^2},\qquad
    H(w)=\frac1{(1-3w^2)(1+w^2)},\qquad \phi_0=\arctan w
\]
using the branch from zero. On \(\phi=\phi_0+\eta\) for real
\(\eta\) one has
\[
 \frac{f(\phi,T(w))}{H(w)}
       =(\cos\eta-w\sin\eta)^3(\cos\eta+3w\sin\eta).
\]
The arithmetic mean of the squared moduli of the four factors
is \(\cos^2\eta+3|w|^2\sin^2\eta\le1\). Hence the modulus of
the product is at most one. Inside the disk equality requires
\(\eta=0\bmod\pi\). On the boundary one can also have
\(\tan\eta=-\Re w/|w|^2\), by equating the two squared moduli.
This second point has \(\tan\phi=-\bar w\) and value
\(H(-\bar w)\). Both points are stationary because
\(T(w)=T(-1/(3w))\) and differentiation in \(\phi\) gives the
critical equation \(T=4\tan\phi/(1-3\tan^2\phi)\).
For \(\Re w\ne0\) the two equality points on the boundary are
distinct and strict quadratic maxima in real part of the log.
Indeed the log second derivative at the first is \(-4(1+3w^2)\),
and at the second use \(-\bar w\) in its place. The derivative
at the first also has negative real part in the open disk.

At the vertical ends \(\phi=\pm\pi/2+i y\) let \(r=\tanh y\)
run from zero to \(\tanh(\Im\phi_0)\). Then \(r\) has the sign
of \(\Im w\), with \(|r|\le|\Im w|\) by the tangent addition
formula. On either end
\[
 \left|\frac{f}{H}\right|
 =\frac{|r|^3}{(1-r^2)^2}|1+w^2|\,
                      |r(1-3w^2)+4 i w|\le\frac23 .             \tag{3}
\]
For the last inequality, the final squared modulus is at most
\(16|w|^2\), since its two additional terms are
\(r^2|1-3w^2|^2-8r(1+3|w|^2)\Im w\le0\).
Also \(|1+w^2|^2\le16/9-4r^2\).
Use that \(x^3(16/9-4x)\) is increasing on \([0,1/3]\)
and \(r^2\le1/3\). Thus the horizontal contour can start and
end at real parts just inside \(\pm\pi/2\), with vertical joins
having a uniform strict gap on any compact set of these parameters.

### Choosing the second angle

Choose \(w_*\) with \(T(w_*)=\lambda\) in the closed disk.
This is possible since the two roots have product \(-1/3\).
Put \(M=\max(1,|H(w_*)|)\). We need an arc from zero to \(w_*\)
such that \(|H|<M\) away from the ends, with an imaginary initial
segment. It can be taken simple and disjoint from its negative
except at zero. Here are the details.

For \(w=r e^{i\theta}\), \(h=\cos(2\theta)\),
\[
       |H(w)|^{-2}=(1+9r^4-6r^2 h)(1+r^4+2r^2 h).
\]
This is strictly concave in \(h\) for \(r>0\). On the imaginary
radius \(|H|^{-1}=1+2r^2-3r^4>1\) away from zero.
Take an imaginary radius on the same side as the endpoint,
then turn on the circle of radius \(|w_*|\) toward the endpoint
within a quadrant. The two displayed facts give the strict
interior bound. For a real endpoint turn at a smaller positive
radius and finish on the real axis, since \(|H|\) there increases
strictly. For a purely imaginary endpoint the radius suffices.
Where \(|H(w_*)|=M\), the final approach has strictly positive
derivative of \(\log|H|\) along the path. On a nontrivial final
circular arc this follows from strict concavity and the strictly
larger inverse modulus at the imaginary end.

If \(|w_*|=1/\sqrt3\), keep the arc in the open disk except
at its endpoint. For a nontrivial circular arc one can reduce
the radius along it by a small positive multiple of the remaining
angular distance, adjusting the initial radius accordingly.
The strict gap persists by compactness off the ends and the
strict derivative at a maximizing endpoint. At a nonmaximizing
endpoint use the strict gap there. The pieces are real analytic.
The points \(w_*=\pm i/\sqrt3\), at which \(T'\) vanishes,
are nonmaximizing since \(|H|=3/4\).

Reflect the arc by \(w\mapsto-w\) to run from \(-w_*\) to \(w_*\)
and set \(z=T(w)/\lambda\). This gives a simple arc from \(-1\)
to \(1\), since distinct preimages under \(T\) have product
\(-1/3\), and the only possible two boundary points on the arc
map to different endpoints. Its full inverse under
\(\zeta\mapsto(\zeta+\zeta^{-1})/2\) is a simple closed curve
separating zero and infinity. Indeed the two sheets join at
the two branch points. Over the simply connected complement of
the arc in the sphere the sheets separate, one containing zero
and one infinity. Orient this curve with winding one around zero.
The transformation \(\zeta\mapsto-\zeta\) preserves the oriented
curve. The lift is piecewise smooth, including the square-root
parameter at a regular endpoint. At a double endpoint of the
parameter map \(T\) the square root instead has a simple zero.

### Localization and noncancellation

Take \(v\) in a compact interval about 2 and
\(|\phi|\le\pi/2-\epsilon\) initially. On the complement take
\(|X|=1\) in the original moment integral. By first enlarging
the interval and then decreasing \(\epsilon>0\), the modulus there
is strictly below \(4e^{-2}M\) with uniform gap for small \(q\).
Indeed the leading terms vanish at \(u=0\), and the tails have
the fixed integrable polynomial times exponential majorant
in \(u,t\) from AC. On the rectangle take the lifted curve,
then for each \(\zeta\) translate the \(\phi\) interval to
height \(\Im\phi_0(w)\) with vertical joins. The integrand is
holomorphic in the intervening strip since \(\cos\phi\ne0\).
The joins have a strict gap by (3). All negative powers from
the scaling of \(X\) are bounded on this fixed compact deformation.
The equality points described above lie in the interior for small
\(\epsilon\), since their real parts are \(\Re\arctan w\) or
its negative. We now have a strict gap off small boxes around
the finitely many maxima.

At each maximum \(v=2\) gives an independent negative radial
second derivative. At the center \(w=0\), use \(w=i y\) with
real \(y\) on the initial segment, and \(\eta=\phi-\phi_0(w)\)
real. The angular log has quadratic part \(-2y^2-2\eta^2\),
by the product formula. At a maximizing endpoint use a real
coordinate \(\xi\) on the lift, with the remaining path parameter
equal to \(\xi^2\). The derivative of \(\zeta\) in \(\xi\) is
nonzero. In local coordinates given by \(\xi\) and the horizontal
displacement from the equality point, the first derivatives
vanish. There is no mixed second derivative since \(w\) and
the horizontal height vary by \(O(\xi^2)\). The real log drops
by at least a positive multiple of \(\xi^2\) by the bound
\(|H(w)|\) and the strict final derivative. This applies to
both horizontal equality points when there are two. Together
with the computed horizontal curvature it proves the asserted
negative definiteness. All parameterizations are real analytic
near these maxima, with nonzero measure density there.

The maximal boxes occur in pairs under
\((\zeta,\phi)\mapsto(-\zeta,-\phi)\). Their frequencies are
the values of \(f/M\). There is at most one pair per frequency.
Indeed \(H(w_*)=1\) would require \(w_*^2=0\) or \(-2/3\),
both impossible. When the second boundary point is also maximal,
\(H(-\bar w_*)=\overline{H(w_*)}\ne H(w_*)\), since the imaginary
part of \(1/H(w_*)\) is
\(-2\Im(w_*^2)(1+3\Re(w_*^2))\), nonzero in this case.
The central points lift to \(\zeta=\pm i\), and the endpoints
to \(\zeta=\pm1\).

If all late moments vanished, [AS](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#separating-the-frequencies-on-integer-orders)
would force the normalized sum for each pair to be exponentially
small in \(m\). Indeed, divide \(G\) by its central value in
each box and use the analytic logarithm vanishing at the center
for \(q=0\). In the relative complex disks of AS the unperturbed
real part of the exponent is still nonpositive on the box for
a small enough relative radius, by the strictly negative quadratic
bound and the vanishing first derivatives. The perturbation costs
\(O(\sqrt m)\) in the exponent.

Use identical local parameters for the two members after the
symmetry. The densities agree, since the angular orientation is
preserved and the reversal in \(\phi\) is compensated by reversing
the interval. Replacing \((X,t)\) by \((-X,-t)\) replaces \(q\)
by \(-q\) in the normalized factor, by the parity of \(4+i-3j-k\).
For \(q=m^{-1/2}>0\) the two local integrals therefore have form
\[
             q^3 e^{\pm B/q}(C+o(1)),\quad C\ne0 .
\]
Indeed scale the three centered real parameters by \(q\) and
expand the log to order two. After removal of the constant linear
perturbation, the limiting exponent is a negative-real-part
quadratic form plus a linear form and a constant. The perturbation
changes the sign of the linear form between boxes and preserves
the constant at second order. The Gaussian integral is the same
and nonzero in both, by completing the square or analytic
continuation from positive real matrices. A Gaussian times an
exponential linear in the norm gives domination by the strict
quadratic bound.

If \(\Re B\ne0\) one member dominates. Otherwise take a subsequence
where \(e^{i\Im B\sqrt m}\to1\), by rounding the squares of integer
multiples of \(2\pi/|\Im B|\) when \(B\ne0\). The two terms
add along this subsequence. This contradiction proves AJ.

## The positive lowest charge

We now prove AP. For nonnegative charges the
[invariant-core theorem IC](GAUSSIAN_INVARIANT_CORE_SCALAR_CLASSIFICATION.md)
gives the assertion. Suppose there is a negative charge.
In the initial scaling \(W=x,\ Z=m u/x,\ Y=\sqrt m\,t\), remove
the common factor \(q^{-5}\) from the phase. The highest part
becomes \(u^2t x F(x)\). Since \(ZY^2\) is excluded, the entire
negative part and the neutral term at order \(q\) are
\[
 q u^2(c_2 x^{-2}+c_1 x^{-1}+e)
        +q^2 u t c_3 x^{-1}+q^3 u c_4 x^{-1}.                  \tag{4}
\]
Every other lower term is either \(O(q x)\) with positive angular
power or \(O(q^2)\) with zero charge, for bounded radial variables
and small \(x\).

Select the first nonzero coefficient in \(c_2,c_1,c_3,c_4\),
writing its factor as \(q^h x^{-d}\). Put \(x=q^\alpha X\) with
\(\alpha=h/(d+1)\), respectively \(1/3,1/2,1,3/2\).
At order \(q^\alpha\) this term and the term \(u^2t x F(0)\)
are the only two leading terms if \(\alpha<1\) or \(e=0\).
Their charges are opposite and the maximizing balanced distribution
is unique. Indeed at this scaling each monomial contributes
the power \(5-2j-k+\alpha(i-j)\), whose balanced mean is five
minus the mean ordinary degree. A minimizing distribution must
therefore be supported on the two terms, with proportions fixed
by balance. Apply [BS2](../../foundations/extended-geometry/GAUSSIAN_BALANCED_SUPPORT_RESTRICTIONS.md#a-unique-maximizing-pair).

For \(e\ne0,\ \alpha=1\) the extra leading term gives precisely
(1) with \(a=e,\ b=F(0),\ c=c_3\). Thus AJ applies.

For \(e\ne0,\ \alpha=3/2\) the neutral term would occur earlier.
Assume eventual vanishing and specialize to algebraic coefficients
with the same support, by the weak Nullstellensatz as in BS2.
Instead take \(x=q^{4/3}X\) and divide out \(q\). After factoring
out \(e u^2\), the local polynomial factor near \(u=2,t=0\) is
\[
         1+q^{1/3}\frac{F(0)}e t X+
                 q^{2/3}\frac{c_4}{e u X}+O(q).
\]
For the radial log including \(-u-t^2/2\), the first perturbation
vanishes at the center. Its derivative in \(t\) shifts that
coordinate by \(q^{1/3} F(0)X/e+O(q^{2/3})\). The derivative
in \(u\) is zero at first order. Substitution into the radial
critical value gives first angular coefficient
\[
             \frac{F(0)^2}{2e^2}X^2+\frac{c_4}{2e X}
                   \qquad\text{at order } q^{2/3}.
\]
Both coefficients are nonzero. This is exactly the situation of
[AN](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#a-neutral-leading-term),
which gives the last contradiction. This proves AP.
