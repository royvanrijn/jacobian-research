# Oriented winner and joint Gram exclusions on the .920 low ray

Throughout \([.918,.922]\), one oriented centroid, one linear radial
probe and four local mass observations exclude score winners. A second
test excludes any formal right-contact spectrum throughout \([.892,.922]\)
under the stated shared angular Gram and conditional covariance
constraints. The exact ordinary low-positive-ray width fixture
satisfies both sets of observations with strict margins.
[Reference and earlier frequency obstruction](THREE_CELL_D900_CYCLIC_FREQUENCY_OBSTRUCTION_0920.md).

These are regions in measured moment data. In particular the second
test requires full radial integrals in four specified Fourier
frequencies, as well as a finite radial Hermite head. Neither
region is the whole four-coordinate D900 low ray.

## A winner contradiction in an oriented centroid frame

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), and normalized angular
measure. For label \(i\), let \(p_i(t)\) be its width and
\(a_i(t)=\int e^{i\theta}1_{A_i(t)}(\theta)\,d\sigma(\theta)\)
its first angular coefficient. Set \(h(u)=\sin(\pi u)/\pi\).
The circle cap is \(|a_i(t)|\le h(p_i(t))\).
Use \(q_1(t)\) from the exact reference widths, and define the
fixed linear radial probe, including its constant term,
\[
 \Phi(p_1)=\int\sqrt t\,(1-e^{-\kappa_+t})
           [h(q_1(t))+\cos(\pi q_1(t))(p_1(t)-q_1(t))]\,d\nu(t),
 \qquad
 \kappa_+=\frac{.922^2}{1-.922^2}.
\]
Fix a unit direction \(v\), identified with a complex unit vector.
The observations are
\[
\begin{gathered}
 \operatorname{Re}\!\left(\bar v\int\sqrt t\,a_1(t)\,d\nu(t)\right)
       \ge .111,\qquad
 \Phi(p_1)\le .104,\\
 \gamma_2(A_i\cap B_{.01})\ge 10^{-10}\quad(i=1,2,3),\\
 \gamma_2(A_1\cap\{.07\le |x|\le .09\})
    \ge .9\,\gamma_2(\{.07\le |x|\le .09\}).
                                                               \tag{OG1}
\end{gathered}
\]
A common rotation of the partition and the frame leaves the
comparison unchanged. The ordinary reference uses \(v=e^{i\pi/3}\).
The replay verifies the centroid projection above \(.11392587\)
and the tangent probe below \(.10309085\). The three disk masses
are each above \(1.49\cdot10^{-10}\), and label one has width
greater than \(.9\) throughout the indicated annulus.

For \(d=1-r^2\) and \(\kappa=r^2/d\), the projection of the
score gradient onto \(v\) at the origin is
\[
 \partial_v T_r f_1(0)
  =\frac{\sqrt2\,r}{d^2}
       \operatorname{Re}\!\left(\bar v
          \int\sqrt t\,e^{-\kappa t}a_1(t)\,d\nu(t)\right).
\]
The tangent of the concave \(h\) at \(q_1(t)\) is a nonnegative
upper for \(h(p_1(t))\).
Because \(1-e^{-\kappa t}\le1-e^{-\kappa_+t}\), subtracting
the two dipoles and applying this cap shows that the real
projection in the display is at least \(.111-.104=.007\).
This controls all the unseen frequency-one radial coefficients
in the score gradient by the actual width field. The derivative
is greater than \(52(.007)=.364\).
Since the scores sum to one, there is some \(j\ne1\) such that
the contrast \(W=T_r(f_1-f_j)\) has
\(|\nabla W(0)|>.546\).

For every unit vector \(e\), differentiating the conditional
Gaussian gives
\[
 |\partial_e W|\le\frac r{\sqrt d}\mathbb E|Z|<2,\qquad
 |\partial_e^2 W|\le\frac{r^2}{d}\mathbb E|Z^2-1|<6 ,
\]
where \(Z\) is standard normal and \(\mathbb E|Z^2-1|=4\phi(1)<1\).
The bounds hold throughout the band. If the partition were a
score winner with prices \(\beta_i\), the two labels occurring
inside \(B_{.01}\) would imply
\(|W(0)-(\beta_1-\beta_j)|<.02\).
Thus at radius \(R\in[.07,.09]\), label one can win only where
\[
   \frac{\nabla W(0)}{|\nabla W(0)|}\cdot\frac{x}{R}
        \ \ge -\frac{.02/R+3R}{.546}.
\]
The numerator is convex in \(R\), so use its maximum at an
endpoint. Its ratio to \(.546\) is below \(\sin(2\pi/5)\).
The winning angular fraction is strictly below .9 throughout
the annulus, contradicting (OG1). This comparison uses the
same centroid, radial width and winner scores of the candidate.

## A coupled covariance and labelled Gram bound

For the second comparison define
\[
 \begin{aligned}
 A_i&=\int\sqrt t\,a_i(t)\,d\nu(t),&
 B_i&=\int\sqrt t(2-t)a_i(t)\,d\nu(t),\\
 I_i&=\int\sqrt t\,h(p_i(t))\,d\nu(t),&
 d\zeta_i&=I_i^{-1}\sqrt t\,h(p_i(t))\,d\nu(t).
 \end{aligned}
\]
Let \(\mu_i,\sigma_i^2\) be the mean and variance of \(2-t\)
under \(\zeta_i\). When \(I_1>0\), the conditional inequality
(CF1) bounds the squared degree-three frequency-one weight
of label one by
\[
 C_1=\left(|\mu_1 A_1|+
           \sqrt{(I_1^2-|A_1|^2)\sigma_1^2}\right)^2 .
\]
When \(I_1=0\) the first angular field vanishes and we set
\(C_1=0\).

Write \(W_{m,\ell}\) for the total Hermite weight in degree
\(m\) and angular frequency \(\ell\), and \(U_\ell=\sum_m W_{m,\ell}\).
Define \(K\) as the frequency-one matrix of labelled inner
products with its degree-one matrix removed, and put
\(Q_d=d^{\mathsf T}Kd\) for \(d=(1/2,1,0)\).
The basis normalization in degree three gives
\(W_{3,1}=\sum_i|B_i|^2\). Closure \(\sum_iB_i=0\)
gives an identity that uses the same labelled Gram as the
conditional cap:
\[
 W_{3,1}=\tfrac32|B_1|^2+2|B_2+B_1/2|^2
             \ \le\ \tfrac32 C_1+2Q_d.                       \tag{OG2}
\]
The last squared term is one contribution to \(Q_d\).
Neither payment can use an independently chosen label
coefficient.

Here are the upper observations used by the comparison.

| Quantity | Upper bound | Verified reference value, rounded |
| --- | ---: | ---: |
| \(W_{1,1}\) | .265 | .26399425 |
| \(W_{2,2}\) | .0076 | .00742962 |
| \(U_2\) | .060 | .05861215 |
| \(U_3\) | .036 | .03527216 |
| \(U_4\) | .017 | .01577319 |
| \(Q_d\) | .0085 | .00823159 |
| \(C_1\) | .016 | .01425214 |

Also require the one finite radial observation
\[
 R_r=\sum_{m=2,4,\ldots,24}(m-5)r^m W_{m,0}\ \ge -.158 .
                                                               \tag{OG3}
\]
All of these bounds hold for the reference, with (OG3) verified
on the entire rate band. The first weight, second weight
and radial head are genuine Hermite observations. The
cyclic Gram constraints refer to the full radial field in
each of the named angular frequencies.

At an exact value contact, \(S_r(A)=S_r(T)\). Thus
\[
 rS'_r(A)-rS'_r(T)
 =5(S_r(T)-1/3)-rS'_r(T)+
    \sum_{m\ge1,\ell}(m-5)r^m W_{m,\ell}.
\]
Discard nonnegative unmeasured terms and use (OG2) on
degree three. The resulting lower is
\[
 \begin{split}
 5(S_r(T)-1/3)-rS'_r(T)+R_r
 &-4rW_{1,1}-(3r^2-r^4)W_{2,2}\\
 &-2r^3(\tfrac32 C_1+2Q_d+U_3)-r^4(U_2+U_4).
 \end{split}                                                   \tag{OG4}
\]
This follows because frequency two has remaining
mass \(U_2-W_{2,2}\) available at degree four, and
all modes beyond degree four have nonnegative coefficient.
The reported observations give (OG4) greater than \(.0029\)
on every one of the 600 directed slabs in \([.892,.922]\).
Using the exact reference observations at .920 yields a
lower greater than \(.024\). Both contradict the right-contact
slope inequality. The proof covers every formal completion
that retains these observations and satisfies the shared
conditional covariance and Gram constraints.

## An attained part of both regions outside the earlier width bounds

In survival coordinate \(y=e^{-t}\), set \(h=1/25\) on
\([.15,.25]\), \(h=-1/25\) on \([.25,.35]\), and \(h=0\)
elsewhere, ignoring the interval endpoints. Define
\[
             \widetilde q=(q_1,q_2+h,q_3-h).
\]
These widths are exactly balanced and positive. Take the
ordinary consecutive arcs with the same boundary convention
as the original fixture, now using \(\widetilde q\).
The perturbation leaves the first radial width and the
origin occupancy observations unchanged. Its centroid
projection and all observations in (OG2)–(OG3) are inside
the stated bounds by the directed check. Its physical D900
head pairs near
\((.22199776,.11075538)\), \((.11399984,.06106945)\)
remain in the low positive ray.

For every \(q_\lambda=(1-\lambda){\bf1}/3+\lambda q\) with
\(.8\le\lambda\le1\), on the two changed intervals the
difference between the two spectator widths differs from
that of \(q_\lambda\) by at least
\[
  2|h|-(1-\lambda)|q_2-q_3|\ge .08-.006=.074.
\]
Here the exact knot table gives \(|q_2-q_3|<.03\) on both
intervals. Consequently
\(d_1(\widetilde q,q_\lambda)\ge .0148>.013\).

For radial panel averaging as in the earlier width
comparison, panels wholly contained in one of the two sign
intervals together have radial probability at least
\(.2-4(.002)(5/8)=.195\). Only panels meeting either end
of an interval can be lost. The bound \(5/8\) is an upper
on the physical radial density \(R e^{-R^2/2}\).
On each whole panel \(h\) is constant, and the change in
the reference's spectator difference under panel averaging
is at most \(1/128\), by the physical radial Lipschitz bound
in that comparison. Thus the panel-averaged width distance
is at least \(.195(.074-1/128)>.0129\), above the old
threshold .008. Both observed-moment regions therefore
cover actual data outside the previous width and
panel-mean neighborhoods.
[Earlier width and panel-mean bounds](THREE_CELL_D900_CYCLIC_FIXTURE_WIDTH_FAMILY.md).

### Transport of a right endpoint reserve

For a fixed competitor write \(D(s)=S_s(A)-S_s(T)\).
Before assuming equality at a rate, the signed Hermite identity yields
\[
 sD'(s)-5D(s)>.0029
\]
whenever the same observations and (OG3) hold there. This is the
quantity bounded from below by (OG4). If (OG3) holds on \([a,b]\)
inside \([.892,.922]\), multiply by \(s^{-6}\) and integrate to get
\[
 D(a)<(a/b)^5 D(b)-\frac{.0029}{5}\bigl(1-(a/b)^5\bigr)
 \qquad(a<b).
\]
Thus any right endpoint simplex upper on the same region gives
a strict comparison throughout the preceding interval. The
right-contact exclusion itself uses the observations at just one
rate and needs no endpoint upper.

## Relation to the transport equations

The winner test and the Gram-slope test each suffice on
its own region. They apply in particular to candidates
subject to MP1–MP6. No claim is made that the flow equations
alone exclude a whole low-positive-ray region.

In a separate floating-point check on one shared coefficient
field, shifting a portion of the omitted frequency-one
Gram out of degree three brought its total weight below
the earlier aggregate CF1 cap. Solving for the angular
orientations gave MP1 residual below \(3\cdot10^{-11}\) and
the two MP3 Hessian eigenvalues about \(-.205,-.179\),
with contact energy to \(8\cdot10^{-12}\) and slope slack
about \(.02685\). The negative Hessian also satisfies the
MP6 trace test numerically. MP2 and MP4 are tail bounds;
MP5 concerns continuous cellwise symmetry. The flow
calculation is a finite numerical check and does not
certify an infinite formal completion. Its degree-three
frequency-one label-one squared weight was about .0392,
which violates the individual cap in (OG2). Thus passing
the aggregate CF1 cap and separate flow tests is not enough
to pass the joint Gram test.
[Transport equations MP1–MP6](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md).

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_oriented_winner_and_gram_0920.py

[Directed replay](check_three_cell_d900_oriented_winner_and_gram_0920.py) ·
[Exact ordinary reference](three_cell_d900_cyclic_frequency_obstruction_0920.json).

## A circular occupancy test without angular moments

Take a balanced planar maximizer at correlation \(r\). For any
center \(q\), let \(p_i(q,t)\) be the circular fraction of label \(i\)
at radius \(t\). Define the set of linked radii
\[
  \mathcal E_i(q,R)=
  \{\,0<t<R:\ 0<p_i(q,t)<1,\quad p_i(q,4t/3)\ge9/10\,\}.
\]
Write \(\phi\) and \(\phi_2\) for the standard normal densities,
\(d=1-r^2\), and \(M_r\) for the Mehler density relative to the product
Gaussian measure. Set
\[
 \underline\phi=\min_{B_R(q)}\phi_2,\qquad
 \underline M=\min_{B_R(q)\times B_R(q)}M_r.
\]
Then every maximizer satisfies
\[
   \int_{\mathcal E_i(q,R)}\frac{dt}{t}
       \ \le\ \frac{2r\phi(1)}{d\,\underline\phi\,\underline M}.
                                                               \tag{OG5}
\]
This test uses one label's circular fractions, with no restriction
on the arrangement or the widths of its two spectators. It applies
to a global maximizer without a value contact or slope hypothesis.

In particular, at every \(r\in[.892,.922]\), **every ordinary
realization** of any balanced radial law with
\[
 p_i(0,t)\ge9/10\text{ for almost every }t\in[1/300,8/75],
 \qquad
 p_i(0,t)<1\text{ for almost every }t\in[1/300,2/25]
                                                               \tag{OG6}
\]
is excluded as a maximizer. The low-ray width packet of
[the radial localization test](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md)
satisfies these conditions. The widths in (OG6) can vary arbitrarily
within the stated bounds, and the exterior law is arbitrary. No
lower bound on the positive spectator mass is required.

For a second application, put \(R=\sqrt d/4\). If
\(\sqrt d\,(1+|q|)\le1/50\), the left side of (OG5) is less than
\(7/2\). Thus a nearly pure label cannot have a mixed circular
slice at almost every radius \(R/34<t<R\) while retaining the
nine-tenths majority at the companion radii. This applies in
noise-scale windows away from the origin as well.

There is also a local density consequence. Under the same
noise-scale hypotheses, suppose a connected active arc of
label \(i\) traverses the annulus from radius \(R/64\) to \(R\).
Almost every intermediate circle then has strictly mixed
width: on the traversing arc its intersection is transverse
outside a null set. The set of companion radii \(u=4t/3\)
with \(p_i(q,u)<9/10\) has logarithmic measure at least
\(\log64-7/2\), and each \(u\) is at least \(R/48\).
The Euclidean area of the other labels in \(B_{4R/3}(q)\)
is therefore greater than
\[
  \frac{\pi}{5}(R/48)^2(\log64-7/2) > R^2/6000 .
\]
This conclusion is independent of the slope and topology of
the traversing wall. It gives a finite lower bound on
mismatched area in a near-pure exterior window when the
wall persists across that annulus. It does not supply
uniform occupancy on every exterior window.

### A linear inequality for an almost pure core

Let \(I\subset(0,R)\) be a compact annulus interval and assume
\(p_i(q,t)\ge1-\eta_0\) on \(I\) for a fixed \(0<\eta_0<1\).
Then (OG5) also bounds the linear probe
\[
  \int_I\left[
     \frac{1-p_i(q,t)}{\eta_0}
       -10\bigl(1-p_i(q,4t/3)\bigr)
     \right]\frac{dt}{t}.                                    \tag{OG7}
\]
Indeed on \(I\), \(\mathbf 1_{\{0<p_i(q,t)<1\}}\) is at least
\((1-p_i(q,t))/\eta_0\). The indicator of failure of the
companion majority bound is at most \(10(1-p_i(q,4t/3))\).
Subtract and integrate. Thus (OG7) needs neither a lower
spectator bound at any individual radius nor a pointwise
dominance bound on the companion annulus.

At \(q=0\) this is an affine Gaussian radial probe. The measure
\(dt/t\) is \(dx/(2x)\) for \(x=t^2/2\), and the companion
uses \(16x/9\); on a compact annulus both weights relative to
\(e^{-x}dx\) are explicitly bounded. For the reference low-ray
widths, use \(\eta_0=1/1250000\), \(R=2/25\) and \(I=[R/64,R]\).
Its probe exceeds \(34/10\), whereas the uniform upper on
\([.892,.922]\) is \(31/10\). This gives a second region
excluding maximizers, with a linear observable and a fixed
core floor, allowing pure radii and an arbitrary outer law.
It can use the exact same radial assignment as the other
priced comparisons.

### Normal derivative on each majority wall

Let \(x\) be a regular wall point between labels \(i,j\), set
\(t=|x-q|>0\), and write \(g\) for the adjusted score of \(i\)
minus that of \(j\). It vanishes at \(x\). Write \(a=|\nabla
g(x)|\) and \(n=\nabla g(x)/a\). Differentiating the Gaussian
conditional density in any unit direction twice gives
\[
 \|D^2g\|_{\mathrm{op}}\le H=\frac{4r^2\phi(1)}d .
\]
Indeed the label contrast takes values in \([-1,1]\), and the
expectation of \(|Z^2-1|\) for a standard normal \(Z\) is
\(4\phi(1)\). Prices are constant and have zero Hessian.

At \(y=q+Lt\theta\), \(L=4/3\), use Taylor's bound at \(x\).
Put \(K=a/(Ht)\), \(z=(x-q)/t\), and \(c=-n\cdot\theta\).
Keep the linear term and the displacement in the quadratic
remainder together:
\[
 \begin{aligned}
 \frac{g(y)}{Ht^2}
 &\le -K Lc+\frac{L^2+1}{2}-(Kn+L\theta)\cdot z\\
 &\le -K Lc+\frac{L^2+1}{2}+|Kn+L\theta|.
 \end{aligned}
\]
For \(c\ge19/20\) and \(K\ge3/2\), the last expression is
negative. For fixed \(K\) it decreases in \(c\). At \(c=19/20\)
it decreases in \(K\), since the norm has Lipschitz constant one
in \(K\) and \(Lc>1\). Its value at \(K=3/2\) is
\(-23/45+\sqrt{41/180}<0\).
The angular fraction with \(c\ge19/20\) exceeds \(1/10\),
since \(\cos(\pi/10)>19/20\).
The winner rule forbids label \(i\) at all these angles. Hence
a wall point at a radius with \(p_i(q,4t/3)\ge9/10\) must
satisfy \(a\le3Ht/2\).

### Sum the two interfaces before applying the reciprocal bound

Orient both walls incident to \(i\) outward from \(i\). For each
let \(w_e=\int_{\Sigma_e\cap B_R(q)}a_e^{-1}\,d\nu_e\) and
let \(w\) be their sum. The two label vectors have squared
norm two and mutual inner product one. Applying the
[extra-coordinate stability inequality (G1)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)
to the reciprocal gradients on **both** walls gives
\[
    w\ \ge\ r\,\underline M\bigl(w^2+w_{ij}^2+w_{ik}^2\bigr)
          \ \ge\ \tfrac32 r\,\underline M\,w^2 .
\]
For rigor use nonnegative smooth approximations to the bounded
truncations of \(a_e^{-1}\) on compact regular interior portions.
The pointwise inequality \(a_e g_e^2\le g_e\) applies before
smoothing. Pass to the limits by (G20) and monotone convergence.
This gives \(w\le2/(3r\underline M)\).

For almost every \(t\in\mathcal E_i(q,R)\), a circle intersects
the regular boundary of label \(i\) at least twice. This follows
from the locally finite analytic wall description in
[G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
and one-dimensional coarea. Junction radii, tangencies and
exceptional slices can be discarded. On every counted
intersection \(a_e\le3Ht/2\). The radial distance is
\(1\)-Lipschitz along an arc. Consequently coarea gives
\[
 w\ \ge\ \frac{4\underline\phi}{3H}
         \int_{\mathcal E_i(q,R)}\frac{dt}{t}.
\]
Combining the two bounds proves (OG5).

For explicit constants, the Mehler formula gives
\[
 \underline M\ge d^{-1}
   \exp\left[
     \frac{r|q|^2}{1+r}-\frac{2r|q|R}{1+r}
                       -\frac{rR^2}{1-r}
       \right],\qquad
 \underline\phi\ge \frac{e^{-(|q|+R)^2/2}}{2\pi}.
\]
The right side of (OG5) is thus at most \(4\pi r\phi(1)e^A\),
where
\[
 A=\frac{1-r}{2(1+r)}|q|^2+
      \left(1+\frac{2r}{1+r}\right)|q|R+
      \left(\frac12+\frac{r}{1-r}\right)R^2.
\]
At \(q=0,\ R=2/25,\ r\le461/500\) this upper bound is less than
\(31/10\). Conditions (OG6) instead require the left side to be
at least \(\log24>31/10\). The rational low-ray packet has constant
first width \(6442446649/6442450944\) on
\(e^{-t^2/2}\in[11/12,1]\), which contains all the radii in
(OG6). For \(R=\sqrt d/4\) with the stated restriction on \(q\),
the three terms of \(A\) are bounded by \(1/5000,1/100,1/8\).
This gives the bound \(7/2\), strictly below \(\log34\).

## Annular price-quantile exclusion past the width hulls

Let \(\rho\in[.91999,.92001]\). Work in the dimension-reduced plane
with radial coordinate \(t=|x|^2/2\), radial law \(d\nu(t)=e^{-t}dt\) and
normalized angle. Write \(p_i(t)\) for the circular width and
\(a_i(t)=\int e^{i\theta} f_i(t,\theta)d\sigma\) for the labelled first
angular coefficient. For a fixed physical radius \(R=.39\), put
\[
  K_\ell(R,t)=(1-\rho^2)^{-1}
    e^{-\rho^2(R^2/2+t)/(1-\rho^2)}
    I_\ell\!\left(\rho R\sqrt{2t}/(1-\rho^2)\right),
\]
and write \(K_{\rm pk}\) for the same prefactor with the exponential of
the Bessel argument in place of \(I_\ell\). Set
\(M(R,t)=K_{\rm pk}(R,t)-K_0(R,t)-2K_1(R,t)\ge0\).

For each actual winner let \(W=T_\rho(f_1-f_3)\) and \(\beta=\beta_1-\beta_3\).
Its score on radius \(R\) has Fourier mean \(q(R)=\int K_0(R,t)(p_1-p_3)d\nu\).
Its first harmonic has amplitude \(A(R)=|2\int K_1(R,t)(a_1-a_3)d\nu|\).
The remainder beyond these two terms is bounded uniformly by
\[
 E(R)=\int M(R,t)\,[b(p_1(t))+b(p_3(t))]\,d\nu(t),\qquad
 b(u)=\sin(\pi u)/\pi.
\]
Use the circle cap on every Fourier mode and the positive Bessel expansion.

The following measured conditions exclude a score winner. All angle
coefficients and vectors use one common physical frame.

* Label three has positive Gaussian mass inside \(B_{.02}\).
* Label one occupies at least fraction \(.90\) of the physical annulus
  \(.38\le |x|\le .40\).
* \(q(0)-q(R)>.13\) and \(E(R)<.23\).
* In a common unit direction \(v\), the oriented centroid projection
  \(m_v=\operatorname{Re}\overline v\int\sqrt t(a_1-a_3)d\nu\) is
  greater than \(.30\), and the labelled damped difference
  \[
    \operatorname{Re}\overline v\int [2K_1(R,t)-\sqrt t]\,
                                 (a_1-a_3)(t)d\nu(t)
  \]
  exceeds \(-.02\).

Since \(|\nabla W|\le \rho\sqrt{2/\pi}/\sqrt{1-\rho^2}<2\), label
three yields \(\beta\ge q(0)-.04\) from a point in the inner ball.
The annular mass condition provides a radius in the annulus with at
least \(.90\) label one. Move its test scores to radius \(R\), paying
at most \(.02\). The essential infimum of \(\cos(\theta-\theta_0)\) on a set of
circular mass at least \(p\) is at most \(\cos(\pi p)\), by evaluating
the lengths of the strict superlevel arcs. This gives
\[
 \beta\le q(R)+\cos(.90\pi)A(R)+E(R)+.02.
\]
The two first-moment observations imply \(A(R)>.28\). The negative
cosine coefficient therefore gives contradictory price bounds with
margin \(.13-.23-.28\cos(.90\pi)-.06>.10629\).

This is a finite moment region. In the higher-mode test one can take
the affine upper tangent to each concave \(b\) about the test profile
below, since \(M\ge0\). The resulting stronger requirement is a
linear width probe and has the same value at that profile.

### An exact test profile beyond the width hull neighborhoods

Start with the exact balanced step law fit215 in
\(\texttt{three_cell_d900_width_hulls_0920.json}\). In survival
\(y=e^{-t}\), split \([1/12,1/4]\) into 64 half-panels of length
\(1/384\). Add alternately \(+.09,-.09\) to label two and subtract
the same increment from label three. Both labels remain positive and
the ordinary balance stays exact. Keep label one unchanged everywhere.
At every radius take consecutive arcs with first arc starting at
\((p_3-p_1)/3\) turns. In the directed replay take
\(v=((1-z^2)/(1+z^2),2z/(1+z^2))\), \(z=1519/1024\).

For any law \(h\) in any of the three certified hulls let
\(b_h=(q_2-q_3)-(h_2-h_3)\) on the altered interval, with \(q=\)
fit215. Compare paired adjacent half-panels at the same offset.
Since their alternating increments in \(p_2-p_3\) differ by
\(4(.09)\), the absolute-difference integral is bounded below by
\[
  2(.09)(1/4-1/12) - (1/384)\,\operatorname{TV}_{[1/12,1/4]}(b_h).
\]
The TV is bounded by the TV of fit215 plus the largest TV of an
anchor, using convexity. All widths are affine on their listed
pieces, so their TV on this interval is exact rational. Since
\(|\delta_2-\delta_3|\le|\delta|_1\) and
\(|\delta_2-\delta_3|^2\le2|\delta|^2\), the ordinary L1 distance
from all hulls exceeds .02727644 and the weighted square distance
exceeds .00371654. These are above every displayed hull neighborhood
radius. Against the newer cyclic width comparison, the
directed \(L^2(\nu)\) distance from the cyclic reference is above
\(.33845161\), and the degree-40 radial projection distance is above
\(.17677169\). These exceed both the cyclic width-ball radius
and the finite-predicate threshold on every slab retaining degree
40 or higher. The degree-40 distance also exceeds the .025 bound
in the [cyclic moment comparison](THREE_CELL_D900_CYCLIC_MOMENT_FIBRE.md)
with the same reference. The other reference in that comparison and
the other low-ray tests have their own measured hypotheses.

The directed checker verifies that the four physical probes are near
\((.21632976668,.10902136477;.10290767299,.05198619070)\) and
obey the low-positive-ray ranges. Label three has mass
\(2.99970002\cdot10^{-11}\) inside the core disk and label one has
width greater than .90 throughout the outer annulus. At the midpoint
rate, the zero-score drop, centroid projection, first score
projection and higher-mode upper are respectively
\(.13836341,.30381165,.29836412,.22358662\).
All displayed gate thresholds hold directly over the closed rate band.

For the replay, write \(x=\sqrt t\). On each exact survival
step, expand \(e^{cx}, I_0(cx), I_1(cx)\) through degree 44,
with \(c=\rho R\sqrt2/(1-\rho^2)\), and integrate monomials against
\(2x e^{-x^2/(1-\rho^2)}dx\). The conditional angular Fourier
moments of the literal arcs are exact sines and cosines. The omitted
integrated exponential terms are bounded by the complete radial
Gamma integrals, whose successive ratios for \(n\ge45\) are at
most \(c\sqrt{1-\rho^2}\sqrt{1+n/2}/(n+1)\), by Gamma
log-convexity. This bounds the omitted Bessel coefficients as well.
Incomplete radial Gaussian moments, orientation, proof values and
the rate interval are evaluated with Arb.

[Directed annular replay](check_three_cell_d900_annular_winner_gate_0920.py).

### Coupling the annular price to the shared first-residue Gram

Keep the first three annular predicates, namely core label-three
presence, label-one annular occupancy, and the score-mean drop and
higher-mode cap. The same lower and upper price bounds give the
orientation-independent necessary inequality
\[
 |2\int K_1(R,t)(a_1-a_3)(t)\,d\nu|
 \le\frac{.23+.06-.13}{-\cos(.90\pi)}<.17 .                    \tag{AW1}
\]
It holds for every score winner satisfying these radial predicates,
independently of its observed centroid. In particular the actual
damped coefficient is bounded above in modulus.

Use \(w(t)=2K_1(R,t)\) as a radial test in the labelled angular
block of (AL15), applied to the contrast of labels \(1,3\).
Sign choices in the Fourier convention leave the following
quadratic form unchanged. Put
\[
 u_m=\int w(t)(a_{1,m}(t)-a_{3,m}(t))\,d\nu,\qquad
 B_w=\sum_{m\equiv1\ (16)}\frac{|u_m|^2}{m^2}.
\]
Thus \(B_w\) is the corresponding quadratic form of the first
residue of the jittered Gram after dividing out its main-frequency
sinc square. Every alias in this residue has \(|m|\ge15\), and
at most one member of each conjugate pair lies in the residue.
For the same contrast on the same assignment, circular Parseval
and radial Minkowski give
\[
 \sum_{m>0}|u_m|^2\le
 \frac12\left(\int w(t)
       \sqrt{p_1(t)+p_3(t)-(p_1(t)-p_3(t))^2}\,d\nu(t)\right)^2
 =:V_w .
\]
The integrand is the angular standard deviation of the
indicator contrast before averaging in radius. Since that
contrast takes values in \([-1,1]\), and since
\(0\le K_1\le K_0\) with \(\int K_0(R,t)\,d\nu(t)=1\), we have
\(V_w\le2\). Combining this with (AW1) yields the common Gram row
\[
 B_w\le \frac{224}{225}|u_1|^2+\frac1{225}V_w
       \le \frac{224}{225}(.17)^2+\frac2{225}<.038.           \tag{AW2}
\]
This is an affine upper on the squared Gram coordinate in the
signed direction of the actual rate probe. It can be imposed
together with the other label and overlap rows without estimating
the damped coefficient and its aliases from separate assignments.

To exhibit an attained region where the earlier oriented
centroid predicate fails, use the same exact test width law.
Rotate all circles with survival coordinate \(y\le1/4\) by
half a turn, leaving the other circles fixed. This preserves
the radial predicates, including the two occupancy conditions.
Over the closed rate band the directed replay bounds the
contrast centroid norm by .120 and the damped projection along the
fixed rational direction is greater than .285. The partition cannot
satisfy the old centroid threshold .30 in any direction.
It has \(B_w\ge|u_1|^2>.081\) and fails (AW2) by more than
.043. The whole region with the stated radial predicates and
\(B_w\ge.038\) is excluded for score winners. The exact rotated
partition provides an attained set of such observations.

[Shared radial covariance and angular alias budgets (AL15)–(AL18)](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-radial-covariance-budget-shared-by-the-labelled-angular-blocks)
· [Directed replay](check_three_cell_d900_annular_winner_gate_0920.py).

### Radial mean separation forces a pure core

The first-residue row can be replaced by a radial-only exclusion when
the outer majority is strong. Write \(W=T_r(f_i-f_j)\), let \(\beta\)
be the price difference, and write \(q_{ij}(s)\) for the circular mean
of \(W\) about the origin. Put
\[
  L=\frac{r}{\sqrt{1-r^2}}\sqrt{\frac2\pi},\qquad
  H=\frac{4r^2\phi(1)}{1-r^2}.
\]
The usual Gaussian score derivative bounds give
\(\|\nabla W\|_\infty\le L\) and
\(\|D^2W\|_{\mathrm{op},\infty}\le H\). Fix
\(R>\delta>0\), \(\varepsilon>0\), and \(0<p\le 1\). Suppose
label \(j\) has positive mass in \(B_\varepsilon\) and label \(i\)
occupies at least fraction \(p\) of the Gaussian annular mass
on \(R-\delta\le |x|\le R+\delta\). Then every score winner satisfies
\[
\begin{aligned}
 q_{ij}(0)-q_{ij}(R)
 \ \le\ L(\varepsilon+\delta)
 +\min\left\{
   \frac{\pi}{2}L(R+\delta)(1-p)^2,\quad
   \frac{\pi^2}{3}\big[L(R+\delta)+H(R+\delta)^2\big](1-p)^3
 \right\}.
                                                        \tag{AW3}
\end{aligned}
\]
A positive core intersection supplies
\(\beta\ge q_{ij}(0)-L\varepsilon\). By Fubini there is a good test
radius \(s\in[R-\delta,R+\delta]\) with circular width at least
\(p\) and the score winner condition holding for almost every
assigned angle. On this circle let \(g(\theta)=W(s,\theta)-\beta\).
Its open negative set has arc lengths \(l_k\) with
\(\sum_k l_k\le 2\pi(1-p)\). Its endpoints have score zero.
Within a component, at angular distance \(u\) from its left endpoint,
\[
  g_-(u)\le Ls\min(u,l_k-u),\qquad
  g_-(u)\le \tfrac12(Ls+Hs^2)u(l_k-u).
\]
The first bound uses \(|g'|\le Ls\). The second follows by
concavity of \(g(u)+(Ls+Hs^2)u(l_k-u)/2\), using
\(g''\le Ls+Hs^2\) by the chain rule.
Sum the integrals, divide by \(2\pi\), and use
\(\sum l_k^m\le(\sum l_k)^m\) for \(m=2,3\).
Since \(q_{ij}(s)-\beta\ge-\int g_-\,d\sigma\) and
\(|q_{ij}(R)-q_{ij}(s)|\le L\delta\), this proves (AW3).

In particular, at every \(r\in[.892,.922]\), every score winner
satisfies at least one of the following three *affine radial*
conditions, with \(R=.39\):
\[
\begin{array}{ll}
 \text{core:}& \gamma(A_j\cap B_{.005})=0,\\
 \text{annulus:}&
 \gamma(A_i\cap\{.38\le|x|\le .40\})<.78\,\gamma(\{.38\le|x|\le .40\}),\\
 \text{mean score:}& q_{ij}(0)-q_{ij}(.39)\le .087 .
\end{array}                                                    \tag{AW4}
\]
The directed check gives the upper bound \(.087\) in (AW3).
The mean score drop is the single linear probe
\(\int [K_0(0,t)-K_0(.39,t)](p_i-p_j)\,d\nu(t)\).
If the last two branches fail for both spectators, the entire
core ball has label \(i\) almost everywhere. These conclusions
apply before any value-contact or slope condition.

There is also a shared affine cut on the mass variables. Write \(a\)
for the fraction of the annulus occupied by \(i\), and \(c_j\)
for the fraction of the core occupied by \(j\). On a region where
\(q_{ij}(0)-q_{ij}(.39)>.087\), (AW4) implies
\[
                          a+.22c_j\le1.                       \tag{AW5}
\]
If both spectators have the strict score margin, one may replace
\(c_j\) with \(\sum_{j\ne i}c_j\). Indeed, either the sum vanishes,
or (AW4) for a positive term forces \(a<.78\) and the sum is at most
one. The mass variables and the linear score probes in this cut
are evaluated on the same width law.
For the original (AW1)–(AW2) radial hypotheses with \(p=.90\),
\(\varepsilon=.02\), and \(L<2\), the quadratic bound alone gives
a mean drop less than \(.073\), in contradiction with the required
drop greater than \(.13\). No higher angular cap or measured
angular moment is needed for those widths.

#### An attained radial region with a mostly pure core

Modify the preceding oscillatory balanced law only on
\(y=e^{-t}\ge 11/12\), where both spectators have width \(3/20000000\).
Concentrate each spectator's width in the survival interval
\[
 [\,1-10^{-5},\,1-5\cdot10^{-6}\,].
\]
Its width on that interval is exactly \((3/20000000)(1/12)/(5\cdot
10^{-6})=1/400\). Off that interval both spectators have width zero
for \(y\ge11/12\). The first label is the remainder, so this
preserves both ordinary balance constraints exactly. The modified
law gives both spectators positive mass in \(B_{.005}\) and
the first label occupies the entire annulus \([.38,.40]\).
The directed replay verifies both radial mean drops exceed
\(.1019\) and the (AW3) right side is below \(.087\)
uniformly over the full closed band \([.892,.922]\).
Thus every angular realization of the measured (AW4) violation
is excluded, with all exterior widths free subject to the given
three observations.

The core change has radial \(L^2(\nu)\) norm less than .00002 and
keeps the physical D900 head near
\((.2163297584,.1090213606;.1029076789,.0519861936)\).
The test profile stays outside the three width-hull neighborhoods
since their earlier separating integral is supported on \([1/12,1/4]\).
It also stays outside the displayed cyclic reference width ball
and CB6 head region by contraction of the degree-40 orthogonal
projection and the triangle inequality. Centered (OG6) fails
because the core contains pure circles on a set of positive radial
measure. The linked logarithmic measure in centered (OG5) up
to radius \(.08\) is less than \(.347\), since mixed radii there
are confined to the new narrow ring. This comparison concerns
the centered occupancy tests. If an ordinary angular realization
is chosen periodic under a half-turn, all of its odd harmonics
vanish. It then satisfies the numerical Gram upper bound in
(AW2), including its aliases, but violates (AW4).

For the directed mean score evaluate \(I_0(cx)\) through degree
32 at the midpoints of sixty slabs of width .0005, where
\(x=\sqrt t\), \(c=rR\sqrt2/(1-r^2)\), and \(K=(1-r^2)^{-1}\).
In the normalized Gaussian radial integral the omitted terms
begin at \(k=17\), with term
\((c/2)^{2k}/(k!K^{k+1})\) before the common score prefactor.
This complete radial integral bounds the absolute contribution
of each omitted term since \(|p_i-p_j|\le1\); the consecutive
ratio is at most \((c/2)^2/(18K)\).
To transport the midpoint result to the whole rate slab,
differentiate the conditional Gaussian density. Its derivative
divided by the density is
\(x_0\cdot Z/\sqrt{1-r^2}+r(2-|Z|^2)/(1-r^2)\), with \(Z\)
a standard planar Gaussian at score location \(x_0\).
Because \(\mathbb E||Z|^2-2|=4/e\), the absolute rate derivative of the
score difference between the origin and the circle of radius \(R\)
is bounded by \(R\sqrt{2/\pi}/\sqrt{1-r^2}+8r/(e(1-r^2))\).
The replay applies this bound to each midpoint reserve.

[Directed radial-mean replay](check_three_cell_d900_annular_mean_winner_0920.py).

## Circular occupancy with variable companions

The Taylor and coarea argument in (OG5) has a free geometric parameter.
Fix \(0<c<1\) and \(L>1/c\), and set
\[
 K_*(L,c)=\frac{L^2-1}{2(Lc-1)}\ge1,qquad
 b_c=1-\frac{\arccos c}{\pi}.
\]
At any regular wall between label \(i\) and a spectator at radius \(t\),
its normal score derivative is at most \(K_*(L,c)Ht\) whenever
\(p_i(q,Lt)\ge b_c\).

Indeed the Taylor bound above is
\(-KLc'+(L^2+1)/2+\sqrt{K^2+L^2-2KLc'}\) in direction
\(c'=-n\cdot\theta\). At \(K=K_*\), \(c'=c\), its norm term equals
\(K_*-1\) by \(K_*(Lc-1)=(L^2-1)/2\), so the bound is zero.
It decreases strictly with \(K\ge K_*\) at fixed \(c'\ge c\)
by the unit Lipschitz bound on the norm. If \(K>K_*\),
strict negativity extends by continuity to a cap wider than
\(\arccos(c)/\pi\); the winner condition contradicts the companion
occupancy. This gives the claimed derivative bound, including equality
in the occupancy hypothesis. Minimizing over \(L\) gives
\(L=(1+\sqrt{1-c^2})/c\) and the minimum
\(K_*=(1-\sqrt{1-c^2})^{-1}\).

Write \(\mathcal E_{i,L,c}(q,R)\) for the radii in \((0,R)\) at which
\(0<p_i(q,t)<1\) and \(p_i(q,Lt)\ge b_c\). The reciprocal-gradient
bound from (G1) remains \(w\le 2/(3r\underline M)\) on the two
incident walls together. Coarea with the new derivative cap gives
\[
 \int_{\mathcal E_{i,L,c}(q,R)}\frac{dt}{t}
 \le \frac{K_* H}{3r\underline\phi\underline M}
 \le \frac{8\pi K_* r\phi(1)}{3}\exp(A),
\]
where \(A\) is the same exponent as in (OG5). This applies to every
balanced planar global maximizer. For \(c=4/5,L=2\) one has
\(K_*=5/2\) and \(b_c<4/5\). At \(q=0,R=1/25\), the upper bound is
less than \(4.77\) for \(r\in[.892,.922]\). In particular no angular
realization of a balanced law is globally maximizing if
\[
 0<p_i(0,t)<1 \quad\text{for a.e. }1/3200<t<1/25,
 \qquad
 p_i(0,u)\ge 4/5 \quad\text{for a.e. }1/1600<u<2/25.
\]
The left side is then at least \(\log128>4.85\). More generally it
suffices that the linked logarithmic measure is greater than \(4.77\).
The proof gives the affine variant of (OG7) with companion weight
\((1-b_c)^{-1}\) on any shell with a certified lower core occupancy.
For every fixed \(b>1/2\), choose \(c\) with \(b_c\le b\). A
predominant label that stays mixed on linked radii of infinite
logarithmic measure is excluded. No uniform positive lower bound on
the minority widths is needed.

An exact balanced width law outside the earlier centered occupancy
condition is obtained from the oscillatory law \(W\) in the two-annulus
test. In the survival coordinate \(y=\exp(-|x|^2/2)\), replace the
widths on \([.9968,1]\) by \((.8,.2,0)\) and on
\([.92310,.93035]\) by \((.779,.1105,.1105)\).
Subtract the total change divided by the interval length from the widths
on \([1/4,1/3]\) to restore the two balance equations. The replay verifies
the correction leaves widths in the simplex and that the head lies on the
low-positive ray. It also checks the previous width hull, cyclic
neighborhood and endpoint trace separations. The core cannot satisfy
(OG6) and only one spectator occurs there. The second modified interval
contains the entire physical \([.38,.40]\) annulus and keeps its
majority below the .78 gate in (AW4). The new test excludes every angular
realization of this law, with exterior widths arbitrary subject to
ordinary balance and the displayed occupancy conditions. It places no
condition on the angular or score moments or on a contact slope.

[Directed replay](check_three_cell_four_fifths_central_collar_0920.py).
