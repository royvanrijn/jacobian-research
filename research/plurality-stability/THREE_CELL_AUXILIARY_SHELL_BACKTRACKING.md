# Auxiliary Gaussian replacement of alternating radial shells

A planar Gaussian noise-stability maximizer at \(r\)
remains optimal among ordinary balanced assignments in one
additional independent Gaussian coordinate. This follows from
dimension reduction for the balanced three-label maximum in
every admissible ambient dimension. [Dimension reduction](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences) The competitor below changes
only a selected radial set of the planar input and need not
satisfy any stationarity assumptions at its boundary.

Use \(t=|x|^2/2\), \(d\nu=e^{-t}dt\), radial Mehler \(K_r\),
and let \(f(x)\) be the original ordinary labeling. Put \(p=P_0f\).
Let \(H\) be a radial set of mass \(M\), \(w=M^{-1}\int_Hp\,d\nu\).
Take any ordinary one-dimensional Gaussian assignment \(G\) of
masses \(w\). On \(H\) replace \(f(X)\) by \(G(Z)\) for an
independent standard Gaussian coordinate \(Z\), leaving the
exterior alone. This is ordinary and exactly preserves masses.
With \(\tilde p=p1_{H^c}+w1_H\), \(z=p-\tilde p\), and
\(g=f-p\), its exact gain is
\[
  \iint_{H^2} K_r\,d\nu^2 \bigl(S_r(G)-|w|^2\bigr)
  -\langle z,K_rz\rangle-2\langle z,K_r\tilde p\rangle
  -\langle 1_Hg,T_r1_Hg\rangle-2\langle 1_Hg,T_r1_{H^c}g\rangle .
                                                               \tag{AS1}
\]
The two noisy auxiliary coordinates have correlation \(r\)
independently of both planar inputs. This gives the first term.
The exterior coupling of the competitor sees just \(w\), and
both of its old angular interactions involving \(H\) are
subtracted. In contrast with an in-plane sector, its new
internal covariance is independent of the angular concentration.
At exactly pure radii all the old angular terms vanish.

There is also a width-preserving version. Choose thresholds
\(G_t\) in the auxiliary coordinate with each radius's actual
widths \(p(t)\) and a fixed ordered label palette. Its gain is
\[
 \iint_{H^2} K_r(t,s)\sum_i\operatorname{Cov}
                 (G_{t,i}(Z),G_{s,i}(Z'))\,d\nu(t)d\nu(s)
  -\langle 1_Hg,T_r1_Hg\rangle-2\langle 1_Hg,T_r1_{H^c}g\rangle.
                                                               \tag{AS2}
\]
All radial costs vanish. The covariance sum inside \(H\) is
\(\sum_{n\ge1}r^n\langle h_n1_H,K_r(h_n1_H)\rangle\) with
\(h_n(t)\) the vector of the auxiliary Hermite coefficients
at radius \(t\). This exact positivity permits retention of the
first mode alone for a lower bound. If an extreme interval
has width \(p_i(t)\), its first Gaussian Hermite coefficient
has constant sign and magnitude \(\phi(\Phi^{-1}(p_i(t)))\).
Thus the first term in (AS2) has a computable positive
radial bound. It is zero on exactly pure receiving rows
and by itself cannot defeat a large outside angular coupling.

## Uniform derivative bound for radial score pressure

Put \(\kappa=r^2/(1-r^2)\). For every \(\|F\|_\infty\le1\) and
every nonnegative integer \(j\),
\[
                  |(K_rF)^{(j)}(t)|\le \kappa^j .              \tag{AS3}
\]
Indeed conditional on \(t\), the variable \(s/(1-r^2)\) has
Gamma law of shape \(N+1\), where \(N\) is Poisson of mean
\(\kappa t\). Denote the integrals of \(F\) against these
Gamma laws by \(a_n\). The derivative of the Poisson average
of \(a_n\) is \(\kappa\) times the Poisson average of the forward
differences \(a_{n+1}-a_n\). Iterate this identity, justified
by absolute convergence of the Poisson series and its
derivatives on each compact interval in \(t\).
The \(j\)th forward difference of the shape \(n+1\) Gamma
densities is the convolution of the shape \(n\) Gamma law
(with the Dirac law for \(n=0\)) and
\((-1)^j L_j(x)e^{-x}1_{x>0}\). This follows by the positive
integer shape addition law and the Laguerre binomial
formula. Its \(L^1\) norm is at most one by convolution
contraction and \(\int |L_j| e^{-x}\le\|L_j\|_2=1\).
This gives (AS3), including \(t=0\) by continuous extension.

If \(H\) consists of exact pure tags \(i,j\) of equal radial
mass \(m\), let \(v=1_H(p_i-p_j)\), \(b=1_{H^c}(p_i-p_j)\).
Replacing the shell by an auxiliary binary halfspace has gain
\[
 \frac{\arcsin r}{\pi}\iint_{H^2}K_r
                     -\langle v,K_r(b+v/2)\rangle.             \tag{AS4}
\]
Since \(\|b+v/2\|_\infty\le1\), after matching the two first
raw moments \(\int_Hv=\int_Htv=0\), the last term is bounded
in absolute value by
\[
       \frac{\kappa^2}{2}\int_H (t-t_0)^2|v(t)|\,d\nu(t)        \tag{AS5}
\]
for any expansion center \(t_0\). This is signed pressure
cancellation. At a measured nonzero first moment add
\((K_r(b+v/2))'(t_0)\int tv\,d\nu\), keeping its sign if known.

## No near-pure radial backtracking of sufficient occupancy

The following holds throughout \([.892,.920]\). Suppose three
ordered radial intervals in \(t\in[0,1/10]\) have predominant
tags \(i,j,i\) respectively, with \(i\ne j\). They may be
tested using only measurable widths. Let \(g_0\) be
the gap between the first and second intervals. Assume that for
some \(0<m\le1/200\) each interval has radial mass at least
\(m\), \(g_0\le m/10\), and each prescribed tag has width
at least \(1-m/40\) almost everywhere on its interval. The last
condition can be replaced by a bound of \(m^2/20\) on the sum
of the three wrong-label masses with respect to \(
u\). Then an
ordinary balanced competitor in an auxiliary coordinate improves
stability by more than \(.12m^2\). There is no assumption on
the actual angular arrangements, the exterior radial assignment,
the second gap, or whether any whole centered circle is an
interface. The shell portions used in the proof needn't
fill the intervening radial gaps.

Here is the subpart calculation. At the right endpoint \(t_0\)
of the first interval, take its rightmost mass \(m\). Take
the leftmost mass \(m\) of the second, starting at \(t_0+g_0\).
Let \(\lambda_0=.9\), a strict lower on radial density on the
full core. Quantile offsets measured in probability mass \(u\)
from either of these endpoints are at most \(u/\lambda_0\).
The needed increase in the first interval's \(t-t_0\) moment,
to match the selected second interval, is therefore at most
\(mg_0+m^2/\lambda_0\). Replace a varying amount of the
first interval's selected mass by the leftmost same mass of
the third interval. The moment changes continuously and
strictly increasingly from below the second interval's
selected moment to above it. Hence use the unique amount
that matches. If all selected radii lie within distance \(W\le.1\)
of \(t_0\), the positive moment contributed by the distant
third portion is at most \(mg_0+m^2/\lambda_0\), even if its
mass is arbitrarily tiny. Its second moment about \(t_0\)
is thus bounded by \(W(mg_0+m^2/\lambda_0)\).
The near pieces contribute at most
\(mg_0^2+g_0m^2/\lambda_0+2m^3/(3\lambda_0^2)\).
In total the ideal pure mask satisfies
\[
 \int_H|v(t)|(t-t_0)^2d\nu
  \le m g_0(g_0+W)+(g_0+W)m^2/\lambda_0+2m^3/(3\lambda_0^2)
  < .126m^2 .                                                 \tag{AS6}
\]
This is proportional to \(m^2\), because the small amount
placed at distant radii is charged by its compensated first
moment. Replacing it by a bound that charges the entire
selected mass through the full comparison diameter would
lose this property.

Over the stated rate band, \(\kappa<5.511\),
\(\arcsin r/\pi>.35\), and
\(K_r(t,s)\ge \exp(-2\kappa/10)/(1-.892^2)>1.60\) on the core.
The ideal pure mask's gain in (AS4) therefore exceeds
\(2.24m^2-(5.511)^2(.126)m^2/2> .32m^2\).
This ideal comparison doesn't require the intermediate
template to have globally balanced masses. Its old and new
template shell masses are exactly the same.

For the real profile let \(\delta_H\) be the wrong-tag mass
in the selected shell. Changing to the ideal pure tagging
alters exactly \(\delta_H\) probability mass. In the ideal
auxiliary halfspace assignment choose measurable transfers
of auxiliary Gaussian mass to attain the real shell quotas.
Their total variation from the ideal quotas is at most
\(\delta_H/(2m)\). The second modification thus changes at
most \(\delta_H\) probability mass of the full competitor,
and makes it exactly globally balanced. Each change of
probability mass \(\delta_H\) costs at most \(2\delta_H\)
in stability by a union bound at the two noisy endpoints.
The pointwise condition gives
\(\delta_H\le2m(m/40)=m^2/20\).
The net gain exceeds \(.12m^2\) for every angular realization.

More generally, without any adjacency requirement one may use
any two groups of equal mass with equal radial first moments.
The gain follows directly from (AS4)--(AS5) and the impurity
transport charge \(4\delta_H\). This is a separate
non-adjacent signed-pressure family whenever their second
radial moment is sufficiently small. The thin subpart
construction is what makes (AS6) hold uniformly for exact
adjacency even when one of the three intervals is exceedingly
short.

## Several alternating intervals with independent gaps

Let \(n\ge2\) be the number of ordered positive-length intervals
\(I_j\subset[0,T]\) with pairwise disjoint interiors. Alternate two fixed ideal labels on these intervals. There are weights
\(0<a_j\le1\) such that
\[
  \sum_{j=0}^{n-1}(-1)^j a_j \int_{I_j} t^h\,d\nu=0
                       \qquad(0\le h\le n-2).
\]
To find them, take the unsigned maximal cofactors of the rectangular
matrix with rows \(t^h\) integrated on each interval and divide by
their maximum. By multilinearity each maximal minor is the
integral of the positive Vandermonde determinant over the ordered
product of the remaining intervals. The signed cofactors belong
to the kernel, as follows by expanding a square determinant with
two identical rows.

Select subsets \(E_j\subset I_j\) with all their moments
\(0\le h\le n-2\), their wrong-tag mass and their absolute moment
of order \(n-1\) about a chosen \(t_0\) equal to \(a_j\) times
those of \(I_j\). Here is a finite-dimensional matching argument.
The admissible weights in \([0,1]\) with these finitely many
integrals fixed are weak-star compact and convex and contain the
constant \(a_j\). At an extreme point, if the weight is separated
from both endpoints on a positive-measure set, divide that set
into more pieces of positive mass than there are tested integrals.
A nonzero linear combination of their indicators with zero tested
integrals gives a two-sided perturbation after scaling. This
contradicts extremality. Such an extreme point thus selects a
measurable subset, with all the prescribed integrals exact.

For \(H=\bigcup_j E_j\), write \(M=\nu(H)\) and \(\delta_H\) for the
wrong-tag mass there. Reuse the ordinary auxiliary halfspace
assignment and correct its quotas as in (AS6). By (AS3) and
Taylor's remainder, the gain is at least
\[
 \frac{\arcsin r}{\pi}\,\underline K M^2
 -\frac{\kappa^{n-1}}{(n-1)!}
           \sum_j a_j\int_{I_j}|t-t_0|^{n-1}\,d\nu
 -4\delta_H,                                                    \tag{AS7}
\]
where \(\underline K\) is any lower bound for \(K_r\) on
\((\bigcup_j I_j)^2\). The first \(n-1\) Taylor coefficients of
the radial pressure pair to zero. This argument allows each gap
to have a different size and uses the same measured impurity
before and after selection.

As a quantitative consequence valid throughout \([.892,.944]\),
take four intervals \([a+js,a+js+h]\), \(j=0,1,2,3\), where
\[
 0\le a\le .01,\qquad .018\le s\le.027,\qquad .008\le h\le.013.
\]
If the wrong-tag fraction on each interval is at most \(1/1000\)
in radial Gaussian mass, the stability gain exceeds \(M/250\).
Here one can set \(a_j=\binom{3}{j}e^{js}/(3e^{2s})\).
The selected masses are in binomial proportion, and the degree
two moments cancel by the third finite difference of a polynomial.
Their sum is \(M=(8/3)e^{-a-2s}(1-e^{-h})\). For
\(t_0=a+3s/2+h/2\) the normalized absolute moment of order three
is at most
\[
 \frac14(3s/2+h/2)^3+\frac34(s/2+h/2)^3.
\]
Use \(T=.104\). The kernel lower \((1+\kappa)e^{-2T\kappa}\)
has its minimum over the rate interval at an endpoint, by the
concavity of its logarithm as a function of \(\kappa\).
The directed replay gives the resulting margin in (AS7).
In this family the first gap may exceed the small-gap bound
in (AS6), and no pointwise purity condition is needed.

## Backtracking at the noise scale

There is a scaled version of (AS6) for \(r\ge.89\).
Put \(d=1-r^2\) and take all three intervals in \(t\le d/2\).
Use \(m\le d/50\), \(g_0\le m/10\), and wrong-label mass
summed over the intervals at most \(m^2/(50d)\).
The density on the core exceeds \(.9\), and the right side in
(AS6) is less than \(.625dm^2\) by using \(W=d/2\).
The kernel is at least \(e^{-1}/d\), and
\(\arcsin r/\pi>.34\). The radial debit is at most
\(.3125m^2/d\), and the impurity costs at most \(.08m^2/d\).
The gain is greater than \(.10m^2/d\).

## Separated alternation away from the core

At any \(t>0\), the same Poisson representation gives
\[
  |(K_rF)^{(j)}(t)|\le \sqrt{j!}\,(\kappa/t)^{j/2},
                            \qquad \|F\|_\infty\le1.             \tag{AS8}
\]
Indeed for \(N\) Poisson of mean \(\lambda=\kappa t\), write
\(L_u(N)=p_{\lambda+u}(N)/p_{\lambda}(N)\) for its probability ratio.
The Poisson generating function gives
\(\mathbb E[L_u(N)L_v(N)]=\exp(uv/\lambda)\) for small \(u,v\).
Differentiating \(j\) times in each variable at zero shows that
the squared \(L^2\) norm of the \(j\)th derivative of \(L_u\)
there is \(j!/\lambda^j\). The conditional Gamma expectation
of \(F\) at each \(N\) has absolute value at most one.
Cauchy–Schwarz and the factor \(\kappa^j\) give (AS8).
The derivative interchange follows from absolute convergence
of Poisson exponential moments locally in \(u,v\).

For every \(.892\le r<1\), put \(d=1-r^2\) and
let \(d\le a\le2\). Use four intervals \([a+js,a+js+h]\),
with common hop \(s\) and width \(h\) satisfying
\[
  .105 \le s/\sqrt{ad}\le .120,\qquad
  .060 \le h/\sqrt{ad}\le .070 .
\]
If the wrong-tag fraction on each alternating interval is at
most \(1/2500\) in Gaussian radial mass, an ordinary balanced
competitor improves stability by more than \(.0006M\),
with \(M\) defined after (AS7). To see this, write \(W=3s+h\)
and use the density factor \(e^{\alpha}\) in the Bessel integral.
For \(\alpha=2r\sqrt{tu}/d\) and \(t,u\in[a,a+W]\), the
angular range \([0,1/\sqrt{1+\alpha}]\) and
\(\cos\theta\ge1-\theta^2/2\) give
\[
 I_0(\alpha)\ge e^{\alpha-1/2}/(\pi\sqrt{1+\alpha}).
\]
Also
\[
 -\kappa(t+u)+\alpha
 =\frac{r}{1+r}(t+u)-\frac r d(\sqrt t-\sqrt u)^2
 \ge \frac{2ra}{1+r}-\frac{W^2}{4ad}.
\]
Thus one may use
\[
 K_{\min}M\ \ge \frac{8e^{-1/2}}{3\pi}\,
 \frac{h}{\sqrt{ad}}\,
 \frac{\exp[-(1-r)a/(1+r)-W-W^2/(4ad)]}
      {\sqrt{d/a+2+2W/a}}.
\]
Here \(M\ge(8/3)e^{-a-W}h\).
For \(c=.43\) use \(W\le c\sqrt{ad}\), \(W/a\le c\),
\(W\le c\sqrt{2(1-.892^2)}\). The third-moment pressure
bound in (AS7), using (AS8) and dividing by \(M\), is at most
\[
 \frac1{\sqrt6}\left[\tfrac14(.215)^3+\tfrac34(.095)^3\right],
\]
because \((\kappa/a)^{3/2}(ad)^{3/2}=r^3\le1\).
Subtract \(4/2500\) for the impurity. The checked lower
margin exceeds \(.0006\) in units of \(M\).

## A linear width constraint for actual maximizers

For a fixed choice of intervals, let \(i_j\) be their alternating tags.
The following is a linear necessary condition on the width law of
every actual maximizer:
\[
 \sum_j a_j \int_{I_j}(1-p_{i_j})\,d\nu
 \ \ge\ \frac14\left[
   \frac{\arcsin r}{\pi}\underline K M^2
  -\frac{\kappa^{n-1}}{(n-1)!}\sum_j a_j\int_{I_j}|t-t_0|^{n-1}d\nu
 \right].                                                       \tag{AS9}
\]
It follows from (AS7) with the exact selected impurity and does
not need an a priori width-closeness hypothesis. The same test
can use any sharper pressure derivative bound across the
interval hull. In a joint radial-angular model its left side
is measured on the same assignment as the other observations.

The comparison for exactly pure adjoining intervals overlaps
the [centered circular-interface exclusion (IC15)](THREE_CELL_ISOLATED_SUBCLUSTERS.md#circular-interfaces-and-pockets-in-a-thin-annulus).
The near-pure assertion above requires no actual circular
interface. The independent auxiliary competitor also differs
from the in-plane sector replacement (SH1), whose angular
head vanishes with small shell radius. Neither argument
implies every unresolved maximizer contains a core sequence
meeting these new conditions.

[Directed margin replay](check_three_cell_auxiliary_shell_backtracking.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_auxiliary_shell_backtracking.py
~~~
