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
