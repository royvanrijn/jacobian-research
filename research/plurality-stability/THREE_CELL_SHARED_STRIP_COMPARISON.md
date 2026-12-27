# Sharing the third label across a radial interval

The two-circle obstruction [AK2–AK3](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md)
uses a thin strip of the first label at the interface of the other
two. Its best width depends on the partner circle. Here we retain
the **same strip length** for a circle against every partner, including
when the set in question is disconnected. The price for this length
can be written as a bounded difference across radii. Its cost on a
whole band is then a boundary error.

* SSC1–SSC2 give the shared scalar inequality. It applies to arbitrary
  measurable colorings, with a precise error for imperfect angular cuts.
* SSC3 gives a finite Gaussian band comparison. The leading cost is
  sharp for equal-pair slopes through \(\sqrt3\), including the full
  slope range of the translated part of AK3. It tests one label at a
  time and allows unequal remaining widths.
* SSC4–SSC5 exclude a family of shrinking cores with an explicit
  relation between core size, return radius and noise. In particular
  the test pays the whole excess on the specified AK3 profiles.
  The unrestricted middle interval remains open.

The [three-circle comparison EAB6–EAB8](THREE_CELL_EXACT_ANGULAR_BOX.md)
gives a positive debit against separate pair optimization. The
[fixed-profile result PF2–PF3](THREE_CELL_POLAR_PERIMETER_FLOW.md)
already gives the sharp limiting cost through slope \(\sqrt{105}/4\)
under its hypotheses. The point here is a uniform finite inequality
on moving bands, without a regularity assumption on the angular
sections or the two remaining width functions.

## SSC1. One length per circle

Use a circle of circumference \(L\) with Lebesgue length. Choose
three distinct marks, one for each label, common to every circle.
On circle \(u\) write \(X_u\) for the length of label 1 and \(z_u\)
for its length in the gap between marks 2 and 3 that avoids mark 1.
For \(Z\) standard normal with density \(\phi\), set
\[
 c=\mathbb E|Z|=\sqrt{2/\pi},\quad
 g(t)=\mathbb E|Z+t|,\quad H(t)=g(t)-t\quad(t\ge0).
\]
Write \(D_{uv}\) for the expected length of disagreement of
\(F_u(x-Z/2)\) and \(F_v(x+Z/2)\). With \(\Delta X=X_u-X_v\),
\(y=(z_u-z_v)/2,\ a=(z_u+z_v)/2\),
\[
 D_{uv}+E_{uv}\ge
 2g(\Delta X/2-y)+2g(y)-H(a).                                \tag{1}
\]
A sufficient error, using periodic extensions at marks \(m_i\), is
\[
 E_{uv}=2\sum_{w=u,v}\sum_{i=1}^3
 \int_{\mathbb R}\Pr(|Z|\ge2|t|)\,1_{\{F_w(m_i+t)\ne i\}}\,dt .
\]
The two occurrences of a repeated index are counted separately.

Indeed extend each marked gap to the line by its left label on
the left and right label on the right. For a fixed shift the change
inside a gap is bounded by the wrong lengths in adjacent strips
of width \(|Z|/2\) beyond its ends. Outside the gap the extended
pair disagrees only if an inward shifted point has a wrong label
within the same distance of the end. These statements also hold
for long shifts, using the periodic original for the inside error.
Summing gives at most the displayed allowance.

On each of the two gaps incident to mark 1, keep just the binary
disagreement of that label. Its signed integral on the extended
line equals the original gap length difference for that label
plus or minus \(Z\), by the constant ends. The two expected
absolute values sum to at least \(2g(\Delta X/2-y)\) by convexity.
On the remaining gap use half the sum of all three binary costs.
The two endpoint labels contribute at least \(g(y)\), since their
unshifted differences sum to \(-2y\). For label 1 the sets are
bounded. Their expected intersection is at most that of centered
intervals of the same lengths by scalar rearrangement. One can
apply [Christ and Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368)
to each box layer on a sufficiently large circle containing the
sets and the relevant shifts. Half the symmetric difference for
the intervals is \(\min(a,\max(|Z|,|y|))\), of mean
\(g(y)-H(a)\). This proves (1).

The expression on the right is attainable in the ideal line
problems for equal-pair widths. Split label 1 into intervals of
lengths \(X_u-z_u\) and \(z_u\) centered at opposite points, with
labels 2 and 3 in the two intervening gaps. On the circle the
calculation is exact for shifts that do not reach the artificial
cuts in the pure regions. For long shifts (1) retains its error.
The mixed derivative of the right side in \(z_u,z_v\) is nonpositive
since \(g\) is convex and the last term is \(a-g(a)\).
Discarding the dependence on the sum of the lengths would lose
the cost of maintaining a strip on both circles.

## SSC2. A bounded correction to the radial price

For any real \(d\), set
\[
 s=g'(d)=2\Phi(d)-1,\qquad P=g(d)-ds=c e^{-d^2/2},
 \qquad f(z)=1-e^{-z/(3c)},\qquad B(z)=3c f(z),
\]
where \(\Phi\) is the standard normal distribution function.
Then (1) implies
\[
 D_{uv}+E_{uv}\ge
 c+2P+s(\Delta X-\Delta B)
             +(2P-c)\frac{f(z_u)+f(z_v)}2 .                   \tag{2}
\]
Here \(\Delta B=B(z_u)-B(z_v)\). This is an unrestricted test
price. In particular \(d\) need not be a width increment.

Use the tangent at \(d\) in the first term of (1). It suffices to
show, for \(a\ge |y|\),
\[
 2g(y)-2sy+s\Delta B-H(a)
       \ge c+(2P-c)\frac{f(a+y)+f(a-y)}2 .                   \tag{3}
\]
At infinity this is \(g(y)-sy\ge P\). At \(a=t=|y|\), put
\(b=f(2t)\). The left side is at least
\(c+3cb-(c-H(t))\), since \(B(2t)\le2t\).
The right side is at most \(c+cb/2\). Now
\[
 c-H(t)\le\min(t,c)\le(5c/2)(1-e^{-2t/(3c)}),
\]
by concavity up to \(t=c\) and monotonicity thereafter.
For intermediate \(a\), all the terms except \(H(a)\) are affine
in \(e^{-a/(3c)}\), and
\[
 H(a)\le H(t)e^{-(a-t)/(3c)} .
\]
Indeed \(H(a)/(-H'(a))\) is the mean excess of a standard normal
above \(a\). On the positive half-line its excess density is
proportional to \(e^{-ax-x^2/2}\), whose mean is at most its
value \(c\) at \(a=0\) by opposite monotonicity. Interpolating
proves (3). The bound on \(B\) is independent of every width.

## SSC3. A Gaussian band with arbitrary measurable sections

Take \(u,v\in[0,T]\). Write \(\mathcal D=\iint\phi(u-v)D_{uv}\,du\,dv\)
and assume the three mean fractions over this band are at least
\(m>0\). No pointwise lower bound is needed. Put
\[
 n=\lceil T\rceil,\qquad
 \eta=\frac{12\sqrt{2\pi}\,n^2}{\phi(1)mLT}.
\]
For \(|\alpha|\le\sqrt3\), let
\(q=\alpha/\sqrt{1+\alpha^2}\), \(s(t)=2\Phi(\alpha t)-1\).
Then
\[
 \begin{split}
 (1+\eta)\mathcal D\ \ge\ &
 c(1+2\sqrt{1-q^2})T-6c^2\\
 &+\iint\phi(u-v)s(u-v)(X_u-X_v)\,du\,dv .                 \tag{4}
 \end{split}
\]
In particular if \(X\) is \(K\)-Lipschitz, the last integral
is at least \(cq(X_T-X_0)-K\).

**Choosing the marks.** For independent uniform rows,
\[
 \iint D_{uv}\,du\,dv\le n^2\mathcal D/\phi(1).
\]
Split the radial step into \(n\) equal steps. Use jointly normal
angular steps each standard normal with standard normal sum
(pairwise correlation \(-1/n\) for \(n>1\), a positive definite
correlation matrix). The triangle inequality and translation
invariance bound \(D_{uv}\) by the sum of the step costs.
The change from the original pair to any adjacent pair has
Jacobian \(1/n\), and its distance is at most one. This proves
the estimate. Choose a uniform point in the band and circle
conditional on color \(i\), retaining only its angular coordinate
as mark. Since \(\Pr(|Z|\ge2|t|)\le\sqrt{2\pi}\phi(t)\),
the expected error integrated against the radial kernel is at
most \(4\sqrt{2\pi}\iint D_{uv}\,du\,dv/(mLT)\) per mark.
Here the other radial marginal is at most one. Independent marks
are distinct almost surely. We may average the inequality over them.

**Integrating (2).** Use \(d=\alpha(u-v)\). For each row the
coefficient of \(f\) has nonnegative integral. On each side of the
row, \(2P-c\) changes sign at most once from positive to negative,
and its mean against the full standard normal is
\(c(2/\sqrt{1+\alpha^2}-1)\ge0\). The restriction to a shorter
half-interval thus also has nonnegative integral. The constant
term contributes its full-line mean times \(T\) less at most
\(3c\int |t|\phi(t)dt=3c^2\). For the bounded difference term
and \(0<t<T\),
\[
 \left|\int_t^T(B(z_u)-B(z_{u-t}))\,du\right|\le3ct
\]
by cancellation, giving another \(3c^2\). This proves (4).
For the Lipschitz assertion replace \(\int_t^T(X_u-X_{u-t})du\)
by \(t(X_T-X_0)\), with error at most \(Kt^2\), also for
\(t>T\) when the former integral is defined as zero.
Integration by parts gives \(\int t s(t)\phi(t)dt=cq\).

For affine \(X\) of slope \(2\alpha\), (4) gives the coefficient
\(c(1+2\sqrt{1+\alpha^2})\) as \(T\to\infty\) and \(T/(mL)\to0\).
Consecutive arcs with the first centered and the others meeting
at its antipode have cost at most this coefficient times \(T\)
by the sum of the absolute endpoint motions and Gaussian integration.
Thus the leading coefficient is exact. The cancellation in (4)
works even when individual edges fail the two-circle price test.

## SSC4. A finite exclusion test for a core and its return annulus

Write \(r\ge .9,\ r<1,\ h=\sqrt{1-r^2}\) and \(N=1-S_r\).
Let \(x(t)\) be the fraction of label 1 at physical radius \(t\).
Fix \(h\le B<D\) and \(0<m\le1/3\). Assume

* labels 2 and 3 have fractions at least \(m\) at almost every
  radius, and label 1 has fraction at least \(m\) beyond \(B\),
* on \([B,D]\), \(x\) has a \(C/B\)-Lipschitz representative and
  \(x(D)-x(B)\ge1/3-\delta\) with \(\delta\ge0\).

There is no requirement on \(x\) inside the core. Split \([B,D]\)
into \(J\) panels \([a,b]\) of lengths at least \(h\). Put
\[
 \gamma=\min_{[a,b]}
 \frac{(a/b)^2 e^{-b^2/(1+r)}}{1+80(b-a)/(bm)},\qquad
 \sigma=\sqrt3/2.
\]
For the regular tripod \(T_*\) and any ordinary planar realization,
\[
 \boxed{\quad
 \frac{2\pi}{ch}(N-N(T_*))\ge
 \frac{\sigma^2 B^2}{D}-2\pi\sigma B\delta-3D(1-\gamma)
 -h\left[14+1/m+J(8+8DC/B)\right].
 \quad}                                                       \tag{5}
\]
The right side may be negative. The hypotheses do not require
balance. A positive value excludes all balanced realizations too.

**Polar normalization.** For radii \(R,S\) the raw density times
the relative-angle law, using turns \(\theta\), is
\[
 \frac{RS}{h^2}e^{-(R-S)^2/(2h^2)-RS/(1+r)}
       e^{rRS(\cos(2\pi\theta)-1)/h^2}\,dR\,dS\,d\theta .
\]
This follows from the joint planar normal density by integrating
the common angle. Disagreement at a fixed relative angle is
measured as a fraction of a turn. In units \(ch/(2\pi)\), use
the following baseline on pairs outside all same-panel squares.
Write \(y=(R+S)/2,\ d=(R-S)/h\). A label with both widths at
least \(m\) gives at least
\[
 \phi(d)e^{-RS/(1+r)}
                 (1-e^{-2\pi^2m^2RS/h^2})\,dy\,dd.            \tag{6}
\]
Here and below the integrands in polar coordinates refer to
disagreement, summed as half the three binary differences.
Indeed by circular rearrangement center the two intervals for
this label in the angular integral. For shifts of magnitude at
most \(m\) their half symmetric difference is at least the
magnitude of the shift, since both complements also have length
at least \(m\). Outside this range discard the nonnegative
integrand. Lower the exponential by
\(e^{-2\pi^2RS\theta^2/h^2}\) and integrate to get (6).

Integrate this baseline first over **all** pairs, counting two
labels always and the third if \(\min(R,S)\ge B\).
For a lower bound restrict to \(h|d|\le y\), so
\(3y^2/4\le RS\le y^2\). Against three full integrals of
\(e^{-y^2/(1+r)}\phi(d)\) on \(y>0\), this restriction costs at
most \(3ch\), and the missing third label costs at most
\(B+ch/2\). The exponential subtraction in (6) costs at most
\(3\int_0^\infty e^{-3\pi^2m^2y^2/(2h^2)}dy<h/m\).
The three full integrals sum to \(3\sqrt{\pi(1+r)}/2\).
The tripod has \(N(T_*)\le3\arccos(r)/(2\pi)\) by the union
bound on crossing its three rays. A full line has Gaussian
sign disagreement \(\arccos(r)/\pi\) by planar rotation and
each ray gets half by symmetry. Thus the scaled tripod exceeds
the three full integrals by at most \(8h^2\), using
\(\arccos(r)/h\le1/r\) and \(r\ge .9\).
Deleting all same-panel squares from the baseline costs at most
\(3(D-B)\), by integrating first in \(S\) at fixed \(R\).

**Same-panel squares.** On \([a,b]\) set
\[
 R=a+hu,\quad S=a+hv,\quad T=(b-a)/h,\quad
 L=2\pi b/h,\quad X_u=Lx(R).
\]
The angular exponential is at least \(e^{-L^2\theta^2/2}\).
Changing angular variable to \(L\theta\), and measuring agreement
lengths in the same units, gives a lower bound in the units of
(5) of
\[
 \frac{h}{c}(a/b)^2 e^{-b^2/(1+r)}
       \left(\mathcal D-TL\Pr(|Z|>L/2)\right).               \tag{7}
\]
The two factors of \(1/L\) are for the angular differential
and the conversion of disagreement length to a fraction.
The dropped Gaussian tail in (7) costs at most
\(2(b-a)e^{-\pi^2b^2/(2h^2)}\) by the first moment on the tail.
Their sum is below \(h\) by integrating the decreasing exponential.

In (4) take \(q=\sigma B/b\), so \(0<\alpha\le\sqrt3\).
Here \(K=2\pi b C/B\) suffices and
\(\eta\le80(b-a)/(bm)\) since \(n\le2T\).
The nonnegative costs permit using the common factor \(\gamma\)
on the right even if a panel estimate is negative.
After division by \(c\) the two errors in (4) are bounded by
\(8+8DC/B\) per panel. Since \(qLh=2\pi\sigma B\), the width
terms telescope. The intercept is increasing with the radius,
so right endpoint evaluation gives at least the integral. The
positive part of (7) before the error allowances is therefore
bounded below after summation by \(\gamma\) times
\[
 \int_B^D(1+2\sqrt{1-(\sigma B/t)^2})\,dt+
                       2\pi\sigma B(1/3-\delta).              \tag{8}
\]
Indeed the error allowances can be subtracted without \(\gamma\).

Finally
\[
 2\int_B^\infty (1-\sqrt{1-(\sigma B/t)^2})\,dt
   =2B(\sigma\arcsin\sigma+\sqrt{1-\sigma^2}-1)
   =2\pi\sigma B/3-B.
\]
The tail beyond \(D\) is at least \(\sigma^2B^2/D\) by
\(2(1-\sqrt{1-z})\ge z\). Thus (8) covers \(3(D-B)+B\)
with remainder at least \(\sigma^2 B^2/D-2\pi\sigma B\delta\).
Also (8) is at most \(3D\). These estimates and the preceding
losses imply (5).

## SSC5. An application to the obstruction with a moving core

For example take \(M\ge2,\ 0<R\le1/(20M^2)\), and let
\[
 B=(1+.02/M)R,\quad D=2MR,\quad m=.003/M,\quad
 C=1,\quad \delta=.012/M,\quad h\le10^{-11}R/M^6 .
\]
Every profile under the SSC4 hypotheses with these parameters
satisfies
\[
                 N-N(T_*)>.20\, chR/(2\pi M).                 \tag{9}
\]
Indeed take \(J=\lceil 10^7 M^3(D-B)/B\rceil\) equal panels.
Then \(J\le 2.1\cdot10^7 M^4\), the lengths exceed \(h\),
and \((b-a)/b\le10^{-7}/M^3\). Thus
\[
 1-\gamma\le 2\cdot10^{-7}/M^3+D^2+80\cdot10^{-7}/(.003 M^2)
      <.013/M^2 .
\]
In units \(R/M\) the positive term in (5) is at least .375.
The width debit is below .067, the factor debit below .078
and the entire \(h\) debit below .005. This proves (9).

In particular use the equal-pair profile of
[AK3](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md#the-exact-independent-pair-envelope-can-exceed-the-simplex)
with core radius \(R\), translated portion
\(x(t)=1/3-\arcsin(\sigma R/t)/\pi\) up to \(MR\), linear return
to \(1/3\) at \(D\), and the stated tent repair beyond radius one.
On \([R,B]\) its derivative lies between \(.45/R\) and \(.56/R\)
by differentiation. Hence \(.009/M\le x(B)\le .0112/M\).
On \([B,D]\) it increases with Lipschitz bound \(1/B\), since the
derivative on the translated part decreases and the return slope
is at most \(1/(3MR)\). The repair has height at most
\(43 M^2R^2/2<1/6\). Thus both other fractions are at least
\(1/4\) and (9) applies. It also applies without equality of those
two fractions under the stated floors. No angular realization is
prescribed.

The constants above are conservative. For fixed profiles the
asymptotic exclusion was already available, and at very small
\(h\) there is also an unrestricted theorem. The new comparison
tracks the core and the return simultaneously, including moving
profiles. To use it throughout the remaining interval one needs
control of the available angular marks, the width return or a
different price for competitors without this geometry. The proof
does not derive that geometry from optimality.
