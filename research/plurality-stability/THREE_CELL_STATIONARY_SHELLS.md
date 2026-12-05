# Stationary three-shell partitions with two absent labels on every circle

There is a balanced ordinary planar partition that obeys its own
strict Gaussian adjusted-score assignment at \(r=19/20\), at
\(r=97/100\), in neighborhoods of these two rates, and throughout
an interval ending at one. At almost every positive radius it
assigns the whole circle to a single label. Thus stationarity
and exact balance alone cannot imply even a positive radial
measure of three-positive circular width vectors.
The example has zero first moments and is excluded from actual
maximizers by the translation test.

## The exact winner test

Write \(a=\sqrt{2\log(3/2)}\) and \(b=\sqrt{2\log3}\). Label the
concentric regions \(R<a\), \(a<R<b\), and \(R>b\) as 1, 2, 3,
respectively. The radial law of \(R^2/2\) is exponential of
mean one, giving masses \(1/3\).
Let \(U_i(R)=T_r1_{A_i}(R)\), and put
\[
 c=U_1(a)-U_2(a),\qquad h=U_2(b)-U_3(b).
\]
Choose centered prices with differences
\(\beta_1-\beta_2=c\) and \(\beta_2-\beta_3=h\).
The adjusted adjacent contrasts are
\(D=U_1-U_2-c\) and \(E=U_2-U_3-h\).
In particular \(D(a)=0\) and \(E(b)=0\).

It suffices that the following strict inequalities hold:
\[
 |c|<1,\quad 0<h<1,\qquad
 D(0)>0,\quad D(b)<0,\quad E(0)<0,\quad E(a)>0 .               \tag{SH1}
\]
To prove sufficiency, use the strictly totally positive radial
kernel \(I_0(r R s/(1-r^2))\). The radial Gaussian conditional
density includes positive factors at each endpoint, which
do not affect strict total positivity or the zero count for
the resulting integral. The power-series and determinant
proof in the [radial variation-diminishing calculation](THREE_CELL_CIRCULAR_SCORE_RIGIDITY.md#a-zero-count-for-angular-score-coefficients)
also applies to \(I_0\): the positive coefficients start with
the head exponent zero. Consequently a real radial source
with at most two nonzero sign changes has at most two
distinct positive zeros of its smoothed score.

When \(c<0\), the source \(1_{A_1}-1_{A_2}-c\) has signs
\(+,-,+\) on the shells. We have \(D(b)<0\), \(D(0)>0\) and
\(\lim_{R\to\infty}D(R)=-c>0\). Thus there is a zero below
\(b\) and another above \(b\). The first must be \(a\), by the
zero bound. Hence \(D>0\) before \(a\) and \(D<0\) between
\(a\) and \(b\).
For \(c\ge0\), the source has one sign change \(+\) to
\(-\), allowing a zero-valued tail. For \(R<a\), divide the
kernel row at \(R\) by that at \(a\). This ratio is strictly
decreasing in \(s\) by the positive two-by-two minors.
Compare it to its value at the source radius \(a\) in the
integral giving \(D(a)=0\). The positive first part then
has strictly larger relative weight and the negative part
has strictly smaller relative weight. Thus \(D(R)>0\).
For \(R>a\) the comparison reverses.

The source \(1_{A_2}-1_{A_3}-h\) has signs \(-,+,-\).
We have \(E(0)<0\), \(E(a)>0\) and \(E(\infty)=-1-h<0\).
It follows that there is a zero below \(a\) and a zero above
\(a\), with the latter necessarily equal to \(b\).
Thus \(E>0\) between \(a\) and \(b\), and \(E<0\) after \(b\).
In particular label 2 wins strictly throughout \((a,b)\).

Finally \(U_1\) is strictly decreasing and \(U_3\) strictly
increasing on positive observation radii. For a disk,
conditioning on the coordinate perpendicular to the center
line expresses its probability by a Gaussian interval of
fixed symmetric endpoints translated by the increasing
mean \(rR\). Each nonempty slice probability strictly
decreases for positive mean, by differentiating its two normal
CDF terms. This also handles the complement of the exterior
disk. Therefore \(D+E\) is strictly decreasing. It is
positive at \(a\) by \(E(a)>0\), and negative at \(b\) by
\(D(b)<0\). Label 1 consequently beats 3 on \((0,a)\),
while 3 beats 1 on \((b,\infty)\). With the previous adjacent
comparisons this verifies all three strict winner regions.

## Directed checks at the two rates

For \(x=R^2/2\), \(t\) the squared cutoff radius divided by two,
\(d=1-r^2\), \(\lambda=r^2 x/d\) and \(z=t/d\), the conditional
disk probability is
\[
 \Pr\{|rRe_1+\sqrt d\,Z|^2/2\le t\}
   = e^{-\lambda}\sum_{k\ge0}\frac{\lambda^k}{k!}
      \left(1-e^{-z}\sum_{j=0}^k\frac{z^j}{j!}\right).         \tag{SH2}
\]
Indeed expand the \(I_0\) term in the radial conditional density
in its positive power series and integrate each gamma density
of integer shape \(k+1\).
Every parenthesis is in \([0,1]\). After degree 128 the tail
is bounded by the degree 129 Poisson weight divided by
\(1-\lambda/130\) when the denominator is positive.
This uses the ratio bound for all subsequent Poisson weights.
The [checker](check_three_cell_stationary_shells.py) encloses
the finite sum and tail with Arb. It verifies at both rates
\[
 |c|<.02,\qquad .06<h<.07,\qquad
 D(0)>.96,\quad E(0)<-.047,\quad E(a)>.38,\quad D(b)<-.47.
\]
Fixed-point score integrals vary continuously with the
correlation in the open unit interval. The strict bounds (SH1)
therefore hold on a nonempty open neighborhood of each rate.

## Persistence near correlation one

Put \(\sigma=\sqrt{1-r^2}\). At a disk's own boundary radius
\(R>0\), the elementary conditional CDF expansion gives
\[
 2\Pr\{|rRe_1+\sigma Z|<R\}-1
       =\phi(0)\sigma(R-1/R)+O(\sigma^3).
\]
For each fixed \(R\), expand the upper normal endpoint
\((\sqrt{R^2-\sigma^2 Z_2^2}-rR)/\sigma\).
Its first term is \(\sigma(R/2-Z_2^2/(2R))\).
Integrating the linear part in the normal CDF gives this
formula. One can truncate at \(|Z_2|\le\sigma^{-1/4}\) and
bound the discarded terms by Mills to justify the uniform
Taylor remainder on compact positive radius intervals.

The probability of the nonincident cell at either shell
boundary is exponentially small in \(1/\sigma^2\), because
the two boundaries have a fixed positive distance apart and
the conditional mean converges to the observation. Therefore
\(c=\phi(0)\sigma(a-1/a)+O(\sigma^3)\) and
\(h=\phi(0)\sigma(b-1/b)+O(\sigma^3)\). In particular \(h>0\)
near one, since \(a<1<b\). At the origin, \(U_2(0)\) and
\(U_3(0)\) are exponentially small, so \(E(0)<0\) and
\(D(0)>0\). At \(a\), the incident label probabilities tend
to \(1/2\) and the spectator tends to zero, giving
\(E(a)>0\). At \(b\) the analogous limits give \(D(b)<0\).
This yields (SH1) for every \(r\) sufficiently close to one.

The example uses a rank-zero stationary shape. The translation
spectral conditions for actual maximizers exclude fully radial
partitions.

Replay from the repository root.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stationary_shells.py

## A stationary shell throughout [.892,.920]

For every \(r\in[223/250,23/25]=[.892,.920]\), the three concentric balanced shells with cutoffs \(a=\log(3/2)\), \(b=\log 3\) in \(t=|x|^2/2\) obey the adjusted-score winner condition almost everywhere. Their circular widths are vertices on almost every radius. Consequently stationary score ordering and exact balance alone do not imply entry into an annular width basin anywhere in this band.

Use the contrasts from (SH1)–(SH2) above. Let \(D=U_1-U_2-c\), \(E=U_2-U_3-h\), with \(c=U_1(a)-U_2(a)\) and \(h=U_2(b)-U_3(b)\). The sufficient signs for the present range are
\[
 |c|,|h|<1,\quad D(0)>0,\quad D(b)<0,\quad E(a)>0,
      \quad D'(a)<0,\quad E'(b)<0.
\]
There are at most two distinct positive zeros of each contrast, by strict total positivity of the radial \(I_0\) kernel applied to its three constant source values on the shells. The indicated crossing derivative fixes the signs in small neighborhoods of its corresponding tie. If \(D<0\) somewhere below \(a\), \(D(0)>0\) and its positive sign just below \(a\) would force two extra zeros. If \(D>0\) between \(a,b\), the negative signs just above \(a\) and at \(b\) would also force two extra zeros. Thus \(D\) is nonnegative before \(a\) and nonpositive between \(a,b\), with equality only on a null set. The same argument for \(E\) uses \(E(a)>0\) and \(E(\infty)=-1-h<0\); it is nonnegative between \(a,b\) and nonpositive beyond \(b\). Finally \(D+E=U_1-U_3-c-h\) is strictly decreasing because disk probability decreases with observation radius and exterior disk probability increases. Its signs at \(a,b\) settle the two remaining nonadjacent comparisons.

Write \(F(r,x,t)\) for the conditional disk probability with observation coordinate \(x=|X|^2/2\), cutoff \(t\), and set \(d=1-r^2,\ \lambda=r^2x/d,\ z=t/d\). Its exact derivative in the observation coordinate is
\[
 \partial_xF(r,x,t)
   =-\frac{r^2}{d}e^{-\lambda-z}
                 \sum_{n\ge0}\frac{\lambda^n z^{n+1}}{n!(n+1)!}.
\]
Differentiate the Poisson mixture of integer Gamma CDFs in (SH2), then use the difference between adjacent Gamma CDFs. The checker uses 129 nonnegative terms and a geometric upper tail. It checks all signs with minimum directed margin greater than \(.29780\) on 560 slabs of width \(.00005\).

These shells do not maximize stability. The old degree-2/4/6 radial cap already gives a gap above \(.02239\) for completely pure radial profiles throughout this band, independent of stationarity. Adding the first angular moment estimate (EA5) excludes \(M\le1/16\) with gap above \(2.01\cdot10^{-5}\). The improved comparison below covers larger \(M\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stationary_shells_0920.py
