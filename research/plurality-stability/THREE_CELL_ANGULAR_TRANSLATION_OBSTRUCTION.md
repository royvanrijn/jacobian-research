# A translation obstruction to a fixed angular approximation

The exact Hessian of the angular pairing has a translation mode at the
Euclidean noise scale. A fixed underestimation of the angular
compatibility loss leaves a positive direction in the radial upper
bound at all sufficiently high correlations. The shortfall may be arbitrarily small and confined to a compact set of angular concentrations. A cutoff of order \((1-
ho)^{-1}\) and a Taylor polynomial of the same degree restore the quadratic comparison for every balanced width direction at \(
ho\ge0.95\).

## Pairwise compatibility and the quadratic coefficient

Use \(d=1-\rho^2\), \(t=|X|^2/2\), \(d\nu(t)=e^{-t}dt\), and
\[
 a=\frac{2\rho\sqrt{ts}}d,\qquad
 W=\frac1d e^{-\rho^2(t+s)/d}.
\]
Fix a centered unit vector \(v\in\mathbb R^3\). A bounded scalar
profile \(g\) with \(\int g\,d\nu=0\) gives the ordinary feasible
widths \(p(t)=p_*+\varepsilon v g(t)\) for small \(|\varepsilon|\).
At each fixed \(0<\rho<1\), the quadratic coefficient of the
independently aligned-arc stability excess, in units of
\(\varepsilon^2\), is
\[
 Q_{\mathrm{arc}}^\rho(g)
 =\iint W\left[\frac14e^{-a/2}(g(t)+g(s))^2
                 -\frac14e^a(g(t)-g(s))^2\right]d\nu(t)d\nu(s).
\]
This follows from (EA1). For a pair of angular slices the exact
coefficient from (JA4) subtracts
\[
     c_*(a)(g(t)-g(s))^2,\qquad c_*(a)=\frac{e^a-e^{-a/2}}{12}.
\]
Here (JA4) is applied with the unnormalized angular kernel
\(e^{a\cos\theta}\). The factor \(I_0(a)\) cancels when converting
its normalized kernel to these units. Circular arcs in two slices
need not be independently centered label by label.

For a measurable function \(0\le c(a)\le c_*(a)\), let
\(Q_c^\rho\) be the aligned-arc coefficient with
\(\iint W c(a)(g(t)-g(s))^2\,d\nu(t)d\nu(s)\) subtracted.
The claim concerns this class of pairwise quadratic approximations. It leaves comparisons that couple multiple radii open.

## The exact translation identity

For a compactly supported nonnegative \(F\) on the positive half-line
such that \(f(x)=F(x)/x\) is bounded, use
\[
 g_\rho(t)=f(\sqrt{t/d})-m_d,\qquad
 m_d=\int f(\sqrt{t/d})\,d\nu(t).
\]
Set \(x=\sqrt{t/d},y=\sqrt{s/d}\) and write
\[
 M_+^\rho(x,y)=e^{-x^2-y^2+2\rho xy},\qquad
 M_-^\rho(x,y)=e^{-x^2-y^2-\rho xy}.
\]
The product \(W\,d\nu(t)d\nu(s)\) is \(4dxy\,e^{-x^2-y^2}\,dx\,dy\)
and \(a=2\rho xy\). After division by \(d\), the integrand of
\(Q_{c_*}^\rho(g_\rho)\) is therefore
\[
 4xy\left[-\frac13 M_+^\rho(f(x)-f(y))^2
       +M_-^\rho\left(\frac{(f(x)-f(y))^2}{12}
                     +\frac{(f(x)+f(y)-2m_d)^2}{4}\right)\right].
\]
The Euclidean expression \(\mathscr Q_*(F)\) is obtained by
\(\rho=1,m_d=0\) in this integral. Write \(M_\pm=M_\pm^1\).
Integration by parts in \(y\) gives
\[
 \frac2x\int_0^\infty y(M_+-M_-)(x,y)\,dy
            =\int_0^\infty(2M_++M_-)(x,y)\,dy.
\]
Indeed the boundary term \(e^{-x^2}/2\) cancels in the
difference. Expanding the quadratic and using this row identity yields
\[
 \mathscr Q_*(F)
       =-\frac23\int_0^\infty\int_0^\infty
          (2M_++M_-)(x,y)(F(x)-F(y))^2\,dx\,dy .                 \tag{AT1}
\]
The constant \(F\) is the infinitesimal translation of the
Euclidean tripod, whose angular width changes are proportional to
\(1/x\). For the proof it suffices to approximate this constant by
bounded ordinary width perturbations.

Take \(F=x/\delta\) on \([0,\delta]\), \(F=1\) on \([\delta,R]\),
linear from one to zero on \([R,2R]\), and zero beyond \(2R\).
Split it as the tail taper minus the function supported on
\([0,\delta]\) that decreases linearly from one to zero.
Since \(M_-\le M_+=e^{-(x-y)^2}\), the latter function costs at
most \(4\sqrt\pi\,\delta\) in the \(M_+\) difference energy.
For the tail taper extend constantly to the negative axis and use
Cauchy–Schwarz on the interval between \(x\) and \(y\), giving energy
at most \((\sqrt\pi/2)\int|F'_{\mathrm{tail}}|^2=\sqrt\pi/(2R)\).
The squared difference of the two functions' difference is at
most twice the sum of their squared differences. Thus
\[
          \mathscr Q_*(F)\ge -16\sqrt\pi\,\delta-2\sqrt\pi/R.      \tag{AT2}
\]
The Gaussian comparison satisfies
\[
 \frac1d Q_{c_*}^\rho(g_\rho)
           \ge\mathscr Q_*(F)-16dR .                             \tag{AT3}
\]
For this direction \(0\le F\le1\) and
\(0\le m_d=2d\int F(x)e^{-d x^2}dx\le4dR\).
As \(\rho\) decreases from one, \(M_+^\rho\le M_+\) and
\(M_-^\rho\ge M_-\). These changes improve the respective negative
and positive expressions. Charging the subtraction of \(m_d\)
therefore costs at most
\(4m_d\iint xy M_-(f(x)+f(y))\,dx\,dy\).
This integral is bounded by
\(\iint e^{-x^2-y^2}(x+y)\,dx\,dy=\sqrt\pi/2<1\).

## A strict loss of compatibility is fatal near one

Suppose \(c<c_*\) on a set of positive Lebesgue measure. Under the
map \(a=2xy\) choose a compact rectangle in the strictly positive
quadrant on which
\[
 4xy e^{-x^2-y^2}\big(c_*(2xy)-c(2xy)\big)(1/x-1/y)^2
\]
has positive integral \(J\). Such a rectangle exists by the linear
change of variables \(a=2xy\) at each fixed \(x>0\). The diagonal
has measure zero. Choose \(\delta\) smaller than the rectangle's
coordinates and \(R\) larger, so the trial has \(f(x)=1/x\) there.
They can also make the error in (AT2) smaller than \(J/4\).
The missing contribution on this rectangle tends to \(J\) as
\(\rho\uparrow1\). This follows by dominated convergence for
continuous \(c\). For measurable \(c\) change \(y\) to \(\rho y\)
first. The measurable factor then has constant argument and the
remaining bounded factors, including rectangle indicators,
converge almost everywhere. Since the reserve outside this
rectangle is nonnegative, (AT3) proves
\[
                        Q_c^\rho(g_\rho)>0
 \qquad\text{for all sufficiently high } \rho<1.                 \tag{AT4}
\]
The same conclusion holds when rate-dependent approximations
have a uniform positive shortfall on such a rectangle. A local
quadratic test using a fixed strictly incomplete coefficient
cannot prove the global inequality through the near-one regime.
The witness already lies arbitrarily near the balanced width
profile, by taking \(\varepsilon\) small at each fixed rate.

## Quantitative consequence for a concentration cutoff

Suppose \(c=0\) for \(a>K\), where \(K\ge0\), and let
\(L=\sqrt{K+1}\), \(\delta=10^{-7}/L\), \(R=10^5 L\).
For \(d\le10^{-10}/L^2\), test the missing contribution on
\(L\le x\le2L\), \(x+1\le y\le x+2\).
Here \(a=2\rho xy>K\), since \(\rho>1/2\) and \(xy\ge L^2\).
Also \(xy\le8L^2\), \(1\le y-x\le2\), and
\(M_+^\rho-M_-^\rho=e^{-(x-y)^2-2(1-\rho)xy}(1-e^{-3\rho xy})
>1/100\). Indeed \(2(1-\rho)xy\le16dL^2<1/10\) and
\(3\rho xy>3\). Use
\(e^{4.1}<(11/4)^4(10/9)<70\) and \(e^3>10\)
to see the claimed \(1/100\) margin.
On this strip \(f(x)=1/x,f(y)=1/y\).
Thus the contribution to \(Q_c^\rho(g_\rho)/d\) omitted from
the exact correction is at least
\[
 \frac13\int_L^{2L}\int_{x+1}^{x+2}
        (M_+^\rho-M_-^\rho)\frac{(y-x)^2}{xy}\,dy\,dx
                       \ge\frac1{2400L}.
\]
Combine (AT2) and (AT3). Using \(\sqrt\pi<2\), the total negative
allowance is below \(0.000204/L<1/(2400L)\).
Consequently a method that uses only pairwise corrections of
this form must take
\[
                      K+1>\frac{10^{-10}}{1-\rho^2}
\]
to avoid a positive quadratic direction. The scale comes from
the Euclidean translation mode, rather than from an additive
spectral truncation bound.

A useful sufficient alternative for a uniform local comparison
would be an error controlled by the weighted difference energy
in (AT1), after treating the common translation separately.
An absolute error in pair loss, independent of \(1-\rho\),
cannot serve that purpose.

## A matching sufficient order for the compensated Hessian

The scaling of the necessary concentration cutoff is also sufficient,
up to absolute factors. Keep the notation \(d,x,y,M_\pm^\rho\),
but now take \(F(x)=xg(dx^2)\) for any bounded balanced profile.
Write
\[
  \mathcal K_\rho=2M_+^\rho+M_-^\rho,\qquad
  \mathcal R_\rho(x)=\int_0^\infty\mathcal K_\rho(x,y)\,dy .
\]
Integration by parts as in (AT1) now has the factor \(\rho\) on
the right. Without taking the Euclidean limit it gives
\[
 \frac1d Q_{c_*}^\rho(g)
 =-\frac23\mathcal D_{\mathcal K_\rho}(F)
   +\frac43(1-\rho)\int_0^\infty \mathcal R_\rho(x)F(x)^2\,dx,   \tag{AT5}
\]
where \(\mathcal D_P(F)=\iint P(x,y)(F(x)-F(y))^2\,dx\,dy\),
with both integrations on the positive half-line.
Balance becomes \(\int e^{-d x^2}F(x)\,dx=0\).

Compare with the reflected kernel
\[
 P_\rho=M_+^\rho+e^{-x^2-y^2-2\rho xy},\qquad
 r_\rho(x)=\int_0^\infty P_\rho(x,y)\,dy=\sqrt\pi e^{-d x^2}.
\]
It satisfies \(\mathcal K_\rho\ge(3/2)P_\rho\) pointwise.
In fact \(M_-^\rho\) bounds the reflected second term from
above and \(M_+^\rho\) also bounds it from above.
For the row, \(\mathcal R_\rho\le2r_\rho\). To see this,
substitute \(y'=2y\) in twice the row of the reflected second
term and compare its factor \(e^{-(y')^2/4}\) with \(e^{-(y')^2}\)
in the row of \(M_-^\rho\).
The Markov operator \(r_\rho^{-1}P_\rho\) is the
one-dimensional Ornstein–Uhlenbeck operator at correlation
\(\rho\) on even functions. Invariance uses the Gaussian
density proportional to \(e^{-d x^2}\) on the positive axis.
Every nonconstant even Hermite degree is at least two, so
\[
 \mathcal D_{P_\rho}(F)\ge 2(1-\rho^2)\int r_\rho F^2.
\]

For \(x\ge y>0\) and any \(\eta>0\),
\[
 xy(g(dx^2)-g(dy^2))^2
  \le (1+\eta)(F(x)-F(y))^2
       +(1+\eta^{-1})\frac{(x-y)^2}{xy} F(y)^2 .
\]
This follows by writing the difference as
\(\sqrt{y/x}(F(x)-F(y))+(y-x)F(y)/\sqrt{xy}\).
For the right-hand tail \(x\ge y\) one has the row estimate
\[
 \int_y^\infty M_+^\rho(x,y)(x-y)^2\,dx
             \ \le\ \frac{\sqrt\pi}{4}e^{-d y^2}.
\]
Indeed \(x-\rho y\ge x-y\ge0\), so use the positive half-Gaussian
quadratic moment after writing
\(M_+^\rho(x,y)= e^{-d y^2}e^{-(x-\rho y)^2}\).
If the exact compensation is omitted on \(a>K\), use
\(1/(xy)\le2/K\) and \(\eta=1/10\). The error divided by \(d\)
is then at most
\[
          \frac{11}{60}\mathcal D_{\mathcal K_\rho}(F)
                       +\frac{11}{3K}\int r_\rho F^2 .
\]
Here the coefficient of the difference energy also uses
\(\mathcal K_\rho\ge2M_+^\rho\).
If, additionally, a fraction \(\epsilon\) of the exact
compensation is omitted on any other pairs, their error
can be charged by bounding the full exact compensation.
Use \(\eta=1\) and
\((M_+^\rho-M_-^\rho)/xy\le3\rho M_+^\rho\).
This gives a cost at most
\(\epsilon[\mathcal D_{\mathcal K_\rho}(F)/3+\rho\int r_\rho F^2]\).
Since \(\mathcal D_{\mathcal K_\rho}(F)\le4\int\mathcal R_\rho F^2
\le8\int r_\rho F^2\), the latter bound is at most
\((11/3)\epsilon\int r_\rho F^2\).

It follows that, for \(\rho\ge 19/20\), keeping the exact
pointwise coefficient through
\[
           K=\frac{32}{1-\rho}
\]
with relative shortfall at most \(\epsilon=(1-\rho)/200\)
there, and discarding the compensation beyond \(K\), still gives
\[
           \frac1d Q_c^\rho(g)
                   \le -\frac{1-\rho}{40}\int r_\rho F^2 .     \tag{AT6}
\]
In fact the resulting coefficient of \(-(1-\rho)\int r_\rho F^2\)
is
\((29/20)(1+\rho)-8/3-11/96-11/600\).
Its value at \(\rho=19/20\) is \(67/2400>1/40\).
In the original width variable this bounds
\(Q_c^\rho(g)\) by
\(-\sqrt\pi(1-\rho)/(80\sqrt d)\int\sqrt t\,g(t)^2\,d\nu(t)\).

This compensation can be obtained from an explicit finite
angular order. Keep the polynomial
\[
       P_N(z)=e^{-a}\sum_{n=0}^N\frac{a^n(1+z)^n}{n!},
                       \qquad z=\cos\theta .
\]
Its residual in \(e^{az}\) is nondecreasing. Thus circular
rearrangement bounds the residual by its independent-arc
pairing. The polynomial has nonnegative Fourier coefficients,
positive first coefficient, and derivative at least \(a e^{-a}\)
on \([-1,1]\). The compactness and endpoint proof of (JA2)–(JA4)
applies to this kernel as well. After subtracting a constant
and dividing by \(a\), its limiting kernel at \(a=0\) is
\(\cos\theta\), as needed for uniformity on \([0,K]\).
The compensation it yields at quadratic order is
\(c_N(a)=[P_N(1)-P_N(-1/2)]/12\).
For \(K\ge1\) and \(N\ge12K\),
\[
 0\le \frac{c_*(a)-c_N(a)}{c_*(a)}
 \le \frac43\frac{\sum_{n>N}(2a)^n/n!}{e^{2a}-1}
 \le \frac43\,2^{-N}\qquad(0<a\le K).
\]
For the last inequality use \(e^{2a}-1\ge2a\),
\((2K)^n/n!\le(6K/n)^n\le2^{-n}\), and \(2K\ge1\).
Consequently
\[
 N\ \ge\ \max\left(\left\lceil 12K\right\rceil,\
               \left\lceil\log_2\frac{1000}{1-\rho}\right\rceil\right)
\]
suffices in (AT6). This is a quantitative local result at the
balanced width profile. (RMA12) supplies a qualitative finite-order
angular correction on each compact correlation interval, using its
scalar-comparison baseline. The new conclusions concern the exact
aligned-arc Hessian and give both a lower bound against every fixed
concentration cutoff and an explicit sufficient order as
\(\rho\uparrow1\). These quadratic estimates leave the finite-amplitude
global comparison open.

## Necessary order for the same Taylor extraction

For this explicit polynomial family the sufficient order has
the correct growth even without discarding the polynomial gain
at large concentrations. If \(a\ge\max(2N,4)\), then
\[
 \frac{c_N(a)}{c_*(a)}
 \le \frac43\,\frac{\sum_{n=0}^N(2a)^n/n!}{e^{2a}-1}
 \le \frac83\,2^N e^{-a}\le\frac83e^{-a/2}<\frac12 .
\]
The middle estimate uses
\(\sum_{n=0}^N(2a)^n/n!\le2^N e^a\) and
\(e^{2a}-1\ge e^{2a}/2\). The final strict inequality follows
from \(e^2\ge 1+2+2+4/3>16/3\).
Take \(K=\max(2N,4)\) in the preceding cutoff construction.
On its strip \(a>K\) there is still at least half the exact
missing compensation. This gives a positive contribution of
\(1/(4800L)\) in place of \(1/(2400L)\). The same parameters work,
since the total negative allowance has coefficient at most
\[
             \frac{32}{10^7}+\frac4{10^5}+\frac{16}{10^5}
             =\frac{127}{625000}<\frac1{4800}.
\]
Thus \(Q_{c_N}^\rho\) has a positive balanced direction whenever
\[
        1-\rho^2\le\frac{10^{-10}}{\max(2N,4)+1}.
\]
Combining this with (AT6) gives the inverse-gap order of growth
for Taylor extraction at the level of the exact-arc Hessian,
regardless of whether a separate concentration cutoff is used.

## Dependencies

Equation (EA1) is in
[the exact aligned Hessian](THREE_CELL_EXACT_ALIGNED_HESSIAN.md).
Equation (JA4) is in
[the exact angular pairing](THREE_CELL_JOINT_ANGULAR_ENVELOPE.md).
The positive test direction concerns the relaxed Hessian. The finite-amplitude comparison for actual partitions remains open.
