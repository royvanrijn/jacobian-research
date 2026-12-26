# Sorting the two sides of a Gaussian circular cut together

Use \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and set
\[
 g=2\cdot10^{-13},\qquad a=3100000,\qquad b=4800000 .
\]
Use ordinary measurable balanced Gaussian triples, and the adjusted
triple ties of [STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **RSO1.** A fractional three-label profile on a circle with enough
  of each label and small Gaussian disagreement excess admits a
  three-arc approximation with squared error controlled by the
  excess, in the precise form (2) below. A radial Gaussian comparison
  (3) allows the same trace to be used at twice the variance.
* **RSO2.** At any adjusted triple tie in \(B_{15.5}\) of a planar
  maximizer for \(0<e\le g\), there is a tripod fit on a disk with
  radius \(H\in[a,b]\) in noise units and mixed integral \(I<1/2\).
* **RSO3.** All these ties are regular and distinct ties there have
  distance greater than \(2950000e\).
* **RSO4.** In every dimension \(d\ge2\) the regular simplex cylinder
  uniquely maximizes balanced three-cell Gaussian noise stability up
  to symmetries and null sets for
  \[
                          1-2\cdot10^{-26}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

The key is to average the indicators in the **radial** direction
before paying for sorting in the angular direction. This keeps both
sides of a possible cut in the same profile. The Gaussian of half
variance is forced by the pair kernel. The second comparison only
doubles the cost when passing back to full variance, even though
the density ratio is unbounded.

For comparison, [Laux and Swartz, Lemma 1.19](https://ems.press/content/serial-article-files/36582#page=18)
compare two one-dimensional superlevel sets with terms for
monotonicity in a transition band, the difference of the functions
and the threshold. In [ACE1](THREE_CELL_ANGULAR_CENTROID_EXCESS.md)
the transition band costs too much for the available excess.
Here a one-dimensional inversion estimate compares a fractional
profile directly with a step of matching mass. We use no confidence
threshold in this comparison. The earlier, coarse disk search and
the smaller-scale refitting use [WT1–WT3](THREE_CELL_WINNER_TRACE.md).

## RSO1. A fractional profile and two variances

Write \(\phi,\Phi\) for the scalar standard normal density and cdf,
\(f=\phi(0)\), and \(\eta(t)=\exp(-t^2)/\sqrt\pi\).

### Sorting one transition

For \(0\le p\le1\) on the line equal to \(1_{x<0}\) outside
a compact set, translate the step to match the total mass change.
In these translated coordinates let
\(u=\int_{x<0}(1-p)=\int_{x>0}p\). Then
\[
 \int_{x<y}(1-p(x))p(y)\phi(y-x)\,dx\,dy
 \ \ge\ \int_0^u\int_0^u\phi(v+w)\,dv\,dw .                    \tag{1}
\]
To see this, parametrize the holes on the left by their distances
\(X(v)\) from zero in increasing order, and the excess on the
right by \(Y(w)\), for \(0<v,w<u\). These are quantiles of
measures with density at most one, so \(X(v)\ge v,\ Y(w)\ge w\).
For a hole at distance \(X(v)\), the contribution from occupied
points between that hole and zero is at least
\(\int_v^{X(v)}\phi(t)\,dt\). Indeed the missing mass there is
\(v\), and removing the closest points costs most. Likewise the
other side contributes at least \(\int_w^{Y(w)}\phi(t)\,dt\)
per excess point. These terms cover replacing
\(\phi(X(v)+Y(w))\) by \(\phi(v+w)\) in the cross integral.
For example
\[
 \int_0^u[\phi(v+Y(w))-\phi(X(v)+Y(w))]\,dw
 \le\int_0^\infty[\phi(v+t)-\phi(X(v)+t)]\,dt
 =\int_v^{X(v)}\phi(t)\,dt .
\]
Here the image measure of \(Y\) has density at most one.
The second replacement uses the same bound. Equality is possible
by exchanging the two adjoining intervals of length \(u\).

The ordered binary disagreement for independent labels at the two
points equals \(2f\) plus four times the left side of (1). Indeed
on positive lags \(l\) the signed difference integrates to
\(\int(p(x)-p(x+l))\,dx=l\). The same formula holds after reflection.

### Sorting on a circle

Fix \(q\ge3000,\ R=q+20\). On the circle of length \(2\pi R\)
use length coordinates, the shorter arc distance \(d\), and a
measurable profile \(p\) valued in the probability simplex. Assume
\(\int p_i\ge.04q\) for each label. Define
\[
 J_q=\iint \phi(d(x,y))(1-p(x)\cdot p(y))\,dx\,dy,\qquad
 D_q=(1+106/q)J_q+10^{-27}-6f .
\]
Then \(D_q\ge0\). There is a measurable labeling \(T\) with
\[
 M_q=\int(1-p_{T(x)}(x))\,dx
 \le\begin{cases}
  3\sqrt{D_q} & D_q\le.24,\quad T\text{ has three arcs},\\
  11D_q & D_q>.24,\quad T\text{ arbitrary in form}.
 \end{cases}                                                     \tag{2}
\]

Choose three marks, one per label, with mutual distances at least
12. At a mark \(x\) of label \(i\) charge
\[
             2\int (1-p_i(y))\Phi(-d(x,y))\,dy .
\]
Its integral against \(p_i(x)\) is bounded by
\(2.52\iint p_i(x)(1-p_i(y))\phi(d(x,y))\,dx\,dy\),
since \(\Phi(-t)/\phi(t)\le1/(2f)\) for \(t\ge0\) by translating
the tail. Choose the marks successively, excluding length at most
48. The sum of charges can be made at most
\(2.53J_q/(.04q-48)<106J_q/q\). The strict slack allows a
positive measure of choices at each selection.

Extend each intervening arc to the line by its left and right
mark labels on the corresponding exterior halflines. The sum of
the three ordered ternary disagreements on these lines is at most
\(6f+D_q\). The terms within an arc are dominated by the circle
kernel. The terms joining an arc to the adjacent exteriors are
covered by the mark charges, since distance along the arc is at
least the shorter distance. The two exterior halflines on each
line contribute at most \(2\int_{12}^\infty t\phi(t)\,dt\).

On an extended arc with end labels \(i,j\), the disagreement is
half the sum of the three ordered binary disagreements. Thus it
is \(2f+D_{\rm arc}\), with
\[
 D_{\rm arc}=2(I_i+I_j)+C,\quad
 C=\int p_k-\iint p_k(x)p_k(y)\phi(y-x)\,dx\,dy ,
\]
where \(I_i,I_j\) are the two inversion integrals with the
appropriate orientations and \(k\) is the third label. For
\(m=\int p_k\), the double integral is at most that for a single
interval of length \(m\). Indeed its mass quantiles are separated
by at least the differences of their parameters. Thus
\(C\ge m-2\int_0^m(m-t)\phi(t)\,dt\), increasing as a lower
bound in \(m\), and \(C\ge m-fm^2\).

If \(D_q\le.24\), we have \(m<.3,\ C\ge.87m\). For the smaller
of the two half-errors \(u\) of the matching steps, (1) gives
\(u<.45\) and \(D_{\rm arc}\ge4(.35)u^2+.87m\).
Indeed the mean density on the square of side \(v\le.45\)
is at least \(f(1-7v^2/12)>.35\) by the quadratic lower bound
on the exponential. Use the corresponding step between \(i,j\).
Its expected mismatch is at most \(2u+m\), hence at most
\(1.7\sqrt{D_{\rm arc}}\). To check this, maximize
\(1.7\sqrt{D_{\rm arc}-.87m}+m\) at \(m=0\) using
\(2\sqrt{.24}<.87(1.7)\). The step lies on the arc by mass
matching. Sum by Cauchy–Schwarz. Every label occurs by its
mass bound, so the resulting cyclic trace has exactly three arcs.
For \(D_q>.24\) use the largest coordinate at every point.
The row integral of the circle kernel is at least
\(1-10^{-30}\), and \(1-p(x)\cdot p(y)\ge1-\max_i p_i(x)\).
This proves (2), allowing the negligible row loss.

All choices can be made measurably in a parameter \(q\) for a
jointly measurable profile in angle coordinates. For the marks,
sample independent uniform angles successively until the indicated
strict bounds hold. Fubini gives a fixed sequence working at almost
every \(q\). Break ties in the other choices by label order.

### Changing the variance on both sides

Let \(A(s,\theta),T(s,\theta)\) now be unit coordinate vectors
for labels, with \(s\) real and \(\theta\) an angle. For a common
nonnegative compactly supported Lipschitz weight \(w\), define
\[
 E_k=\tfrac12\int k(s-q)
 |w(q)T(q,\theta)-w(s)A(s,\theta)|^2\,ds\,dq\,d\theta .
\]
Then
\[
                             E_\phi\le2E_\eta .                 \tag{3}
\]
Indeed let \(P\) convolve with \(\eta\) in \(s\), so convolution
with \(\phi\) is \(P^2\). For \(F=wT,\ G=wA\) the difference
\(2E_\eta-E_\phi\) is
\((\|F\|^2+\|G\|^2)/2-\langle F,(2P-P^2)G\rangle\).
The multiplier \(2z-z^2\) is in \([0,1]\) since the Gaussian
multiplier \(z\) is there. Cauchy–Schwarz proves the assertion.
In \(E_k\) the mismatch is weighted by \(w(q)w(s)\). The
remaining term is \(\pi\int k(s-q)(w(q)-w(s))^2ds\,dq\),
at most \(\pi\operatorname{Var}(k)\int|w'|^2\) by integrating
the derivative, where the variance is that of the centered kernel.

## RSO2. A common annular budget

Fix an adjusted triple tie \(p_0\) as in RSO2. Use coordinates
\(p_0+ex\), the unit planar displacement kernel and the unweighted
ordered cut \(K(H)\) touching \(B_H\), as in WT1. All radii
through \(27b+1000\) have physical size below .0004.
The WT1 disk comparison, flux, variation and area estimates
continue to hold. In particular the midpoint factor differs
from one by at most \(16eH\) through displacement 32 for
\(H\ge2900\), its global bound is \(\exp(130)\), and a
supported improvement costs at most \(120eH^2+10^{-99}\).
Use [RTR1](THREE_CELL_RADIAL_TRACE.md) for the area table and
[SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md) for the flux, as
in WT1. Their hypotheses use the same physical radii, the
posterior lower bound .331 and the price and replacement
estimates from [STT1](THREE_CELL_SEPARATED_TRIPLE_TIES.md).
The log bounds there still hold at this \(g\).

### Radial probabilities

For \(3000\le q\le 1.8b\) form the RSO1 profile
\[
 p_i(q,R\theta)=\frac{1}{m_0}\int_{-20}^{20}
     \eta(t)1_{A_i}((q+t)\omega_\theta)\,dt,\qquad
 m_0=\int_{-20}^{20}\eta,\quad R=q+20 .
\]
Here \(\omega_\theta\) is the corresponding unit vector. We verify
\(\int p_i\,dx\ge.04q\) in circle length \(x=R\theta\).

The same-label flux from the disk to its exterior is above \(.19q\)
for each label by RTR1. Displacements above 20 contribute at most
\(\pi q^2\exp(130-200)<.001q\). On the rest the weight is below
1.001. From an exterior point at depth \(t\), reaching the disk
requires crossing a supporting line, of probability \(\Phi(-t)\).
For \(0\le t\le2\) this is at most \(3\eta(t)\). Through one
use \(\Phi(-t)\le\exp(-t^2/2)/2\), then use \(\phi(t)/t\).
Also \(\int_2^\infty\Phi(-t)\,dt=\phi(2)-2\Phi(-2)<.009\).
Thus if the mass bound fails the flux is at most
\[
       .001q+1.001(3(.04)q+2\pi(q+20)(.009))<.19q ,
\]
a contradiction.

For any \(3000\le L\le 1.8b-20\), the kernel product gives
\[
 \int_{3000}^L (1-80/q)m_0^2 J_q\,dq\le K(L+20).                \tag{4}
\]
Indeed for two contributing radii \(s,t\) and angle difference
\(|\alpha|\le\pi\), the squared planar distance is at most
\((s-t)^2+R^2\alpha^2\), and \(st\ge(1-80/q)R^2\).
Use \(\int\eta(s-q)\eta(t-q)\,dq=\phi(s-t)\) after dropping
the restrictions on \(q\) in this nonnegative integral. This is
why the fractional profile in (2) retains the angular interactions.

Put \(c(q)=(1-80/q)m_0^2/(1+106/q)\ge1-187/q\).
From (4), for \(3020\le H\le1.8b\),
\[
 K(H)\ \ge\ 6fH-11000+\int_{3000}^{H-20}c(q)D_q\,dq .           \tag{5}
\]
The entire loss is bounded by
\(6f(3020+187\log(1.8b/3000))+1\), including the scalar tail
allowance in (2).

### Finding an outer comparison

Use the three coarse searches of [WT1](THREE_CELL_WINNER_TRACE.md#the-common-excess-budget).
In that notation the angular variation shortfall integrates to at
most 58000 and the circular peak deficit to at most 1350 on each
dyadic interval. The exterior error at confidence .99 integrates
to at most \(350R\) on any search interval ending at \(R\).
At confidence .75 use \(18R\) by [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range).
A straight filling of length \(kq\), with at most four jumps and
exterior error at most \(T\), gives
\[
 \frac{K(q)}{2f}\le kq+B(q,T),\qquad
 B(q,T)=80+(2T+1+120gq^2)/(2f).
\]
The same bound holds for the smoothed variation in \(B_{q-40}\).

1. On \([9b,27b]\) take \(T=40000\) and confidence .99.
   The variation bound \(4.21(27b)-27b+58000\) is below
   \(4.9(18b-350(27b)/T)\). Choose \(q_1\) of variation below
   4.9, with \(k\le3.65\) and \(B(q_1,T)<.014q_1\).
2. On \([1.8b,q_1-50]\) take \(T=30000\) and confidence .99.
   The variation bound \(3.664q_1-3(1.8b)+58000\) is below
   \(3.92(q_1-1.8b-200-350q_1/T)\). Choose \(q_2\) of variation
   below 3.92, with \(k\le3\).
3. On \([b+20100,1.8b-60]\) take \(T=400\) and confidence .75.
   The positive variation excess above three integrates to at
   most \(B(27b,30000)+120+58000\), below
   \(.4(.8b-20200-18(1.8b)/T-1350/.04)\).
   Take \(q_3\) with variation below 3.4 and peak deficit at
   most .04. A repeated confident label would cost at least
   .5 above the sum of ranges, at least \(3-.08\) before
   that extra cost. Thus there are three jumps and \(k=3\).

Consequently on
\(L=[a-20000,b+20000]\), with length \(\ell\), (5) gives
\[
          \int_L D_q\,dq < 1.001(11000+2f B(1.8b,400))
                  < K_0=1.001(14000).                        \tag{6}
\]
Here \(1/c(q)<1.001\) on \(L\). The coarse search uses the
clock transformation. The rest of the fit uses the actual radial
probabilities instead.

### A radius with small error on both sides

Use the measurable \(T(q,\theta)\) in (2) on \(L\).
Then \(\int_L M_q\,dq\le3\sqrt{\ell K_0}+11K_0\).
Use (3) with \(w(q)=\sqrt{q+20}\,\chi(q)\), where \(\chi=1\)
on \([a,b]\), decreases linearly to zero in the two margins
of \(L\), and vanishes elsewhere. Extend the labelings arbitrarily
as needed at zero weight. For \(|s-q|\le20\) we have
\(w(q)w(s)\le1.001(q+20)\). Thus
\[
 E_\eta\le1.001(3\sqrt{\ell K_0}+11K_0)+2001 .
\]
Indeed the derivative term is at most
\(\frac{\pi}{2}[\ell/(2(a-20000))+4(b+20020)/20000]<2000\).
The narrow Gaussian tail costs less than one even charging the
whole weighted annulus.

On \([a+20,b-20]\) the product of weights is at least \(s\) at
lags through 20. Remove \(D_q>.24\), costing length at most
\(K_0/.24\). By (3) some remaining \(H\) has a three-arc trace
with
\[
 \int_{-20}^{20}\phi(t)
 \int_{\partial B_{H+t}}1_{\{A\ne T(H,\cdot)\}}\,ds_{\rm arc}\,dt
 \le\frac{2 E_\eta}{b-a-40-K_0/.24}<.81 .                      \tag{7}
\]

For the unit jump directions \(y_i\) let \(k(z)=\sum_i|z-y_i|\).
The radial exterior error of TRF is at most \(1.26(.81)\)
by (7). Comparing the filling from \(Hz\) to (5) gives
\[
 3-\min k\le(11000+2f(60)+5)/(2fa)+120gb/(2f)<.18^2/6 .
\]
The argument of WT1 gives \(|\sum y_i|<.18\), an interior
minimizer and vertex offset below \(.16H\). Indeed start with
.36 and iterate \(x\mapsto.12+x^2\) four times. For the tripod
from this vertex, [ACE1 (3)](THREE_CELL_ANGULAR_CENTROID_EXCESS.md#mixed-pairs)
applied to (7) gives
\[
 I\le \tfrac14\left(.81+9f(.16)/\sqrt{1-.16^2}\right)^2<1/2 .
\]
This uses just the product and swept length estimates of ACE1.
No rival probability or small-excess hypothesis from its trace
selection is needed.

## RSO3. Refitting on shorter disks

Use [WT2](THREE_CELL_WINNER_TRACE.md#wt2-local-separation) with
the following changes. Write \(X^2\) for the ordered relative cut
of the splice against the tripod, \(E=X/\sqrt H\), and
\(N=X/(gH^{3/2})\). Shrink by \(\sigma=.56\) until \(H<6200\),
so even the last radius is at least 3472. The support radii
used in the area estimate of [STR2](THREE_CELL_STRIP_TRANSPORT.md)
are at least 6200, since the first is \(H\) using the actual
projection interval, and every new one is 1.01 times the **parent**
radius. Thus its coefficients 20.2 and 8800 still fit. The
directional estimate WT2 (3) is unchanged since \(2gb<.00001\),
the local weight is below 1.001, and its tails still fit.

Initially \(E<E_1=.00122\), by RSO2 and the endpoint tests
\[
 (.99-27.5(8800)gH)E_1^2>
      27.5(20.2)gH E_1+2.03/H,\qquad H=a,b .
\]
Use concavity between them. The available fraction on the first
cut exceeds .187 since \(.225-.001-81(300)E_1^2>.187\).
Use the WT2 averaged mismatch estimate with this fraction and
\(E_1\) on the first cut. On subsequent binary cuts retain .14,
increased to .22 for \(E\le.0003\). The square coefficient now
exceeds .75 throughout. As in WT2 (4),
\[
 X'\le A(H)gH^{3/2}+BE,\qquad
 A(H)=\frac{565}{.99-27.5(8800)(1.01)gH}<754 ,
\]
where \(B=750\) on the first cut, then \(33+35000E\), reduced
to \(28+35000E\) when \(E\le.0003\).

We maintain \(E\le E_0=.0018,\ N\le6000\).

* Initially \(E_1<6000ga\). On the first cut
  \(754gH+750E_1/\sqrt H<E_0\sqrt\sigma\) by convexity at
  the two endpoints, and \(754+750E_1/(ga^{3/2})<6000\sigma^{3/2}\).
* For later parents with \(H\ge100000\) the bound
  \(E\le\min(E_0,6000gH)\) gives \(B/\sqrt H<.28\)
  by checking 100000 and the crossing point as in RTR3.
  Then \(754+.28(6000)<6000\sigma^{3/2}\) and
  \(754gb+.28E_0<E_0\sqrt\sigma\).
* For the last six steps start with \(n=6000\) and for
  \(i=6,\ldots,1\), put \(R_i=6200/\sigma^i\) and replace
  \[
    n\ \longleftarrow\
       \frac{A(R_i)+(28+35000ngR_i)n/\sqrt{\sigma R_i}}{\sigma^{3/2}} .
  \]
  All earlier parents have \(H\ge R_6>100000\), and \(R_6<a\).
  Each of these six parents has \(\sigma R_i\le H<R_i\),
  with \(ngR_i<.0003\) and all resulting \(n<6000\).
  Finally \(N<3860,\ X<.00038\).

Here are the checks allowing the same geometric induction.
For the small winner disks use coefficient .008 in the
[RTR1 table](THREE_CELL_RADIAL_TRACE.md#winner-area-and-same-label-flux)
starting at \(55e\). The log lower bound \(-17t\) for physical
radius \(t\) still covers displacements through five since
\(16(1+2.5/55)<17\). In SE (2) use \(k>.20\) from four,
giving \([.20(1-4/55)/2]^2>.008\).
Now \(.016H\ge55\), and the height test in RTR3 still gives
error below \(.0425H\) at \(H=3472\) using \(E_0\).
For \(H\ge187500\) the area test is unchanged. For smaller
radii use both \(E\le6000g(187500)\) and \(E/H\le6000g\) in
\[
 .032(500000/H+240)E^2+\sqrt{160000(.032)}E/H<.008(.016)^2 .
\]
This gives the same sector error \(.0585H\) on the observation
disk, apex offset below \(.068H\) and annular exclusion of
other ties beyond \(.136H\) through radius \(.96H\).

The section and cap construction is only used at \(H\ge6200\).
The first center coefficient 15 and the binary coefficient 3.2
follow respectively by
[IL1 (4)](THREE_CELL_INTEGRATED_LAGS.md) for the center alone
and [RTR2 (4)](THREE_CELL_RADIAL_TRACE.md#pinning-the-center-from-the-right)
with this lower radius. Thus the slope and motion bounds
\(24E,.075H\) still apply. The crossing pairs stay inside the
observation disk since \(.912+.068+20/6200<.984\), and the
circular crossing is farther than \(.29H\) from the rays by
\((.912-20/6200)^2-.86^2>.29^2\). The flat cuts have positive
forward coordinate in both frames, and \(.635-23/6200>.63\)
keeps the enlarged windows binary after the first cut.

### Sorting all fibers with one width correction

The following estimate is useful on its own. In any ray frame
of any ordinary compact modification of the Euclidean tripod,
let \(J\) be its ordered relative cut. For each of the two outer
labels \(i\) let \(\delta_i(s)\) be the mismatch length of the
fiber at \(s\) from its mass-matching halfline. Write \(E_i(s)\)
for four times the inversion integral in (1) with density \(\eta\)
and the appropriate orientation. Then
\[
 \int\sum_i E_i(s)\,ds\le 2\sqrt{14}\,J,\qquad
 \int\sum_i\min(\delta_i(s),1)^2\,ds\le20J .                   \tag{7a}
\]
In particular the coefficient 1600 in [IL1 (5)](THREE_CELL_INTEGRATED_LAGS.md#two-sorting-thresholds)
can be replaced by 20. There is no lag restriction or exceptional
set for large center or width increments.

Take \(s>t,\ l=s-t,\ \lambda=\sqrt3l\). Use the two indicators
\(A,1-B\), both descending at infinity, with matching thresholds
\(a_s=c_s-q_s,\ b_s=c_s+q_s\) as in
[J11–J13](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement).
Let \(D_i(h)\) denote the binary disagreement length between
the fiber at \(s\) and that at \(t\) evaluated at \(x+h\).
The signed integral equals \(h+\Delta_i\), with
\(\Delta_i=a_s-a_t\) or \(b_s-b_t\). Put \(v=|q_s-q_t|\),
\(r=\min(v,\lambda)\) and \(F(z)=\int\phi(h)|h+z|\,dh\).

By [QJ8–QJ10](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-third-label-pays-for-large-width-increments)
the available pair cost is at least
\[
 \phi(l)\left[\sum_i\int\phi(h)D_i(h)\,dh-2F(v)\right]+W(s,t).
\]
Here the binary terms already account for both orders and their
half factor. For the scalar width slack \(W\) use just one order.
It pays the full error of replacing \(F(v)\) by its tangent at \(r\), as follows.
\[
 W\ge4\phi(l)\int_0^{v-r}(v-r-z)\phi(r+z)\,dz
    =2\phi(l)[F(v)-F(r)-F'(r)(v-r)] .
\]
Indeed if \(v>\lambda\), the common score interval of QJ9 has
length \(\sqrt3 d=|q_s-(q_t-\lambda)_+|\ge v-\lambda\)
in coordinates scaled by \(\sqrt3\). Take a subinterval of
length \(v-\lambda\). At scaled separation \(z\) the inversion
triangle has slice length \(v-\lambda-z\), normal displacement
at most \(\lambda+z\) and unit Jacobian. The calibration slack
is two and the kernel contains twice the direct Gaussian. For
\(v\le\lambda\) the right side is zero.

Set \(b=\operatorname{sgn}(q_s-q_t)r\) locally, and use shifts
\(b_i=-b,b\) for the two indicators in order. Subtract
\(\operatorname{sgn}(h+b_i)(h+\Delta_i)\) from \(D_i(h)\).
The residues are nonnegative by J12. The subtracted terms
integrate against \(\phi\) and sum to exactly
\(2[F(r)+F'(r)(v-r)]\), since the common center increment
cancels. Thus the residues times the pair density are covered
by the preceding pair cost.

In each residue use \(\phi(h)\ge e^{-b_i^2}\eta(h+b_i)/\sqrt2\)
by completing the square. In the new displacement \(h+b_i\)
we are comparing the first fiber to a translate of the second.
The signed term integrates to \(\int |x|\eta(x)\,dx\).
The cross disagreement of two indicators \(U,V\) at density
\(\eta\) is at least the average of their self disagreements.
The difference is \(\langle U-V,\eta*(U-V)\rangle\ge0\)
by the Gaussian convolution square, with \(U-V\) compactly
supported. By the line identity after (1), the residue integral
at this density is therefore at least \((E_i(s)+E_i(t))/2\).
Consequently the pair cost dominates
\[
 \frac{\phi(l)e^{-3l^2}}{2\sqrt2}
             \sum_i(E_i(s)+E_i(t)).
\]
Integration over \(s>t\) gives the first inequality of (7a),
since \(\int_{\mathbb R}\phi(l)e^{-3l^2}dl=1/\sqrt7\).
For the second, apply (1) with \(\eta\) on a square of side
\(\min(\delta_i,1)/2\). Its mean density is at least
\((1-7/24)/\sqrt\pi>.39\) by \(e^{-x^2}\ge1-x^2\).
Thus the coefficient is at most \(2\sqrt{14}/.39<20\).

### Symmetric weighting at the last disk

In the WT2 orientation test, keep the index \(i=1,\ldots,20\)
of the target half-unit cell. With the same seed in the preceding
cell the mean threshold cost on cell \(i\) is at most
\(2\sqrt{4i(33)}X+5920X^2\) by the chain of \(i\) edges.
For either Gaussian density used there, the upper cell weights
are symmetric about the observation point. Thus the mean index
is 10.5, and Jensen replaces \(\sqrt{20}\) by \(\sqrt{10.5}\)
after weighting. For each outer label the sorting error inside the
observation disk costs at most \(\min(\delta_i,10)\).
Cap it at one and use (7a) with Cauchy–Schwarz, since the
squared tangential density integrates to at most \(f\).
The excess over one costs at most nine on a set of summed
length at most \(20J\). The weighted mismatch length is below
\[
 B_*=(1+f)(2\sqrt{4(10.5)(33)}X+5920X^2)
      +\sqrt{40f}\,X+180fX^2 .
\]
The score and gradient row errors
\(fB_*+.00001,\ 4\exp(-1/2)fB_*+.0001\) remain below .024 and
.057, with \(1000g<10^{-9}\) for the conditional perturbations.
Thus the [TRF1 orientation and degree argument](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk)
still applies. All zeros have the same regular orientation and
the disk of radius \(.96H\) has absolute degree one. Uniqueness
propagates through the nested disks. The zero relative cut case
uses the tripod directly as in RTR3. Since \(.96a>2950000\)
this proves RSO3.

## RSO4. The contact estimate with local strip perimeter

For \(e\le5\cdot10^{-14}\) use WT3. In the added band take
an actual balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\) at fixed shapes, \(T\) the regular
simplex. Clip as in [WT3](THREE_CELL_WINNER_TRACE.md#wt3-a-preliminary-packing-estimate-at-contact)
and count genuine junctions through the clipping radius plus
\(16h\), with total density \(W=\sum_p\rho(p)\) for standard
planar Gaussian density \(\rho\). The end count is three per
junction by RSO3. The same calculation gives, with \(P\) the
clipped Gaussian perimeter, \(P_*=3f/2\), and \(m\) the Euclidean
mass distance from balance,
\[
       P-P_*+12m^2\le\epsilon=.005h+1.21hW .
\]
The missing-end coefficient before division is at most
\(3f\exp(256h)\). The multiplier \(1-10000h^2-10^{-55}\),
short-loop exclusion and seam bounds of STT2 apply since
\(4.9\cdot10^{-14}<h\le g\).

Use radius 1470000 in noise units around each junction. The
families of pairs touching those disks through displacement 32
are disjoint by RSO3. By (5), after removing the tail and keeping
the factor .99, the physical contribution at \(p\) exceeds
\(3450000e^2\rho(p)\). Hence \(hW\le.48/3450000\). For the
first Hermite deficit \(D\) the bound \(D\le200\epsilon/11\)
of [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) still gives
\(4\sqrt{2P_*14D}<.031\). Use the same
[MR1](THREE_CELL_RATIO_REGRET.md) translated linear scores as
in WT3, obtaining \(D\ge.849L-.00001h\) and
\(Y=\max(L,\mathcal T)\le23\epsilon\) for linear regret and tilt.

In the RTR4 deletion argument start at \(d_0=2950000e\) and
cap at .002 as before. Use final disjoint disks of radius
\(t=.00098\). At most one remaining center has radius below
\(2t\). At the others the lowest linear label costs at least
\((\sqrt3-1)t\) throughout its disk, which contains area
above \(.25t^2\) of that label. With the same rim and density
bounds this gives
\[
             W\le.161+(42000/d_0+7\cdot10^9)Y .
\]
The feedback coefficient is below .44. Thus \(Y<8.3h\), and
the weight outside the possible central survivor is below .14.
At most one junction lies in \(B_{.1}\).

At physical norm at most five a winner occupies area at least
\(.13(.03)^2\) on its radius-.03 disk. Indeed in SE (2) take
the factors .83 and 1.2 by the log bounds with coefficient six,
and the same outward coefficient .411. Start at 200 with .84,
then at 300 with 1.36 as in RTR1. A gap above .08 at such a
winner would therefore cost at least
\(.05(.13)(.03)^2\rho((5.03,0))>8.3g\).
On the radius-.1 circle every lowest linear label is omitted
since \(.1\sqrt3/2>.08\). The STT2 covering argument gives
a genuine junction inside and all junctions in \(B_5\) must
lie inside this same circle.

We sharpen [STR1](THREE_CELL_STRIP_TRANSPORT.md#str1-strip-estimate)
by using the ordinary perimeter \(P_0\) of interfaces within
the swept region \(B_t(p)+[0,s]v\). With Gaussian density at
least \(\rho_0\) there,
\[
 P_0\le s+2\pi t/\sqrt3+Y/\rho_0,\qquad
 \frac{|A_i\cap B_t(p)|}{2t}\le
       \sqrt{2P_0Y/\rho_0}+\frac{Y}{\rho_0 s(d-t)} .           \tag{8}
\]
Indeed subtracting ordinary tilt from \(P_0\) gives the outward
flux of the piecewise constant field with values \(c_i\), the
pair-distance-one simplex vectors. The two straight sides together
contribute at most \(s\) by their opposite normals and the unit
diameter. The two caps have total length \(2\pi t\), and the
field norm is \(1/\sqrt3\). This is the divergence identity of
[TI1](THREE_CELL_TILT_INVERSION_COMPARISON.md) with interior
traces, or by exhaustion from smaller generic swept regions.
The second inequality follows by Cauchy–Schwarz on the ordinary
negative variation term of STR1.

For \(p\in B_{.1}\) use \(d=.0000605,\ t=.000042,\ s=.34\)
and \(\rho_0=f\phi(.1+s+t)\). The upper bound in (8) is
below \(.26t/2\), contradicting the winner area bound for any
such gap. The junction lies within \(2d/\sqrt3<.00007\) of zero.
The .08 bound on \(B_5\) suffices to start
[AS4](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation) since
\(2.65\sqrt3/2-2.2>.08\) on the initial axial balls and the
opposite gap on the wedges is at least \(\sqrt3|x|/2\) at
radii from 2 to 4.2. As in STT2, use PRJ2 and the internal cut
to exclude further junctions through radius 21. Hence
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the simplex.

A failure including a tie outside the simplex orbit would
give such a nonsimplex maximizer by
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=2\cdot10^{-26}\), this proves RSO4.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [real-power openness on compact subsets at power two](REAL_POWER_TRIPOD_PHASES.md)
apply as in WT3. No power neighborhood uniform to one is asserted.

## Verification and scope

With assertions enabled and python-flint installed run in this directory

    python3 check_three_cell_radial_sorting.py
    python3 check_three_cell_winner_trace.py
    python3 check_three_cell_radial_trace.py
    python3 check_three_cell_strip_transport.py
    python3 check_three_cell_integrated_lags.py
    python3 check_three_cell_transverse_refitting.py
    python3 check_three_cell_separated_triple_ties.py

The [directed arithmetic](check_three_cell_radial_sorting.py)
checks scalar margins. The inherited checks use their original
parameters. The analytic proofs above give the changes of range.
These are internal checks. The [unrestricted gap](THREE_CELL_COVERAGE.md)
remains \((.9335,1-2\cdot10^{-26})\). The angular excess now
controls squared mismatch directly. The principal remaining costs
in this argument include the loss in (5) at small radii, the
absolute error requirement on the last disk, and the inverse
spacing in the junction deletion estimate.
