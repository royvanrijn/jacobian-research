# Full angular comparison at nearby interior widths

Let \(0<m\le1/3\), \(A>0\), and let \(p,q\in\Delta_3\) have every
coordinate at least \(m\). Let \(0<a\le A\) be the angular concentration.
Use circular probability measure \(d\theta/(2\pi)\), and let \(L_a(p,q)\)
be the deficit of the maximum angular pairing from separately centered arcs:
\[
 L_a(p,q)=
 \sum_{i=1}^3\langle 1_{I_{p_i}},e^{a\cos}*1_{I_{q_i}}\rangle
 -
 \max_{f,g}\sum_{i=1}^3\langle f_i,e^{a\cos}*g_i\rangle ,
 \tag{ND1}
\]
where \(I_x=[-\pi x,\pi x]\). The maximum ranges over simplex-valued
circular assignments of the respective masses, with a single assignment
in each circle.

For the explicit \(\delta_*(m,A)>0\) below, if
\(\delta=|p-q|\le\delta_*(m,A)\), all maximizing pairs in (ND1)
are ordinary partitions into consecutive arcs of the same cyclic order.
Define
\[
 c_i=\frac{e^{a\cos(\pi(p_i-q_i))}
                   -e^{a\cos(\pi(p_i+q_i))}}{2\pi^2},
 \qquad C=c_1+c_2+c_3 .
\]
Then each \(c_i\) is positive and
\[
 \left|L_a(p,q)-
  \frac{\pi^2}{2C}\big[
          c_2c_3(p_1-q_1)^2+c_1c_3(p_2-q_2)^2+c_1c_2(p_3-q_3)^2
            \big]\right|
 \le a C_4\,\delta^4 .
 \tag{ND2}
\]
The coefficient captures the full kernel at fixed angular concentration.
The statement extends the small balanced-width full-kernel comparison in
[CA2](THREE_CELL_CONSECUTIVE_TWO_HARMONICS.md) to neighborhoods of every
interior width vector. It does not impose any prior arc structure on
the actual maximizers in (ND1).

## Constants

Put
\[
\begin{gathered}
 s=\sin(\pi m),\quad b=s/\pi,\quad B_2=1+A,\quad B_4=1+7A+6A^2+A^3,\\
 D=e^{2A}B_2\pi^2/6,\qquad H=D/b,\qquad
 C_\eta=\pi\sqrt{2D}/b,\qquad C_{\rm ang}=40H/(sb^2),\\
 E=4\sqrt{H/(\pi s)}+1+(\sqrt{20H}/b+C_\eta)/\pi,\qquad
 J=(4+6\pi)E,\\
 v=s^2/[\pi(1+2As^2)],\qquad h=\min(\pi m/4,\pi v/4).
\end{gathered}
\]
One may use
\[
\begin{split}
 \delta_*=\min\left\{
  \frac12,\sqrt{\frac{b}{2H}},\frac{sb}{\sqrt{80H}},
  \frac{s^{3/2}}{2\sqrt{\pi H}},\frac{m}{8E},
  \frac{vh}{8J},\frac{v}{4E},\frac{\pi}{4C_\eta}\right\},
 \qquad C_4=\frac{e^A B_4\pi^4}{8}.
 \tag{ND3}
\end{split}
\]

## First-mode caps give closeness of the actual assignments

Work first with the normalized kernel
\[
 k_a(\theta)=e^{-a}(e^{a\cos\theta}-1)/a,\qquad k_0(\theta)=\cos\theta .
\]
The normalization preserves the maximizers and divides the deficit by
\(a e^a\). For \(a\in[0,A]\), differentiation gives
\(\|k_a\|_\infty,\|k_a'\|_\infty\le1\),
\(\|k_a''\|_\infty\le B_2\) and
\(\|k_a^{(4)}\|_\infty\le B_4\). The derivative with respect to the
cosine variable is \(e^{a(z-1)}\) (one at \(a=0\)).
Hence \(k_a-e^{-2A}\cos\) is nondecreasing in \(\cos\theta\).
Apply circular rearrangement separately to each label, adding a constant
if necessary. It is valid also for the individual simplex-valued densities, since the
linear paired optimization at any one fixed mass is attained by
indicators before applying circle rearrangement.
[Christ and Iliopoulou, Theorems 1.1 and 1.5](https://arxiv.org/abs/1808.08368)

Take consecutive arcs of the same order as a trial. In each label let
\(\theta_i\) be the difference of the two arc center positions after
subtracting the common mean difference. For distinct \(i,j,k\), the
absolute difference \(|\theta_i-\theta_j|\) equals \(\pi|p_k-q_k|\),
as follows by writing the arc centers in cyclic order. Consequently
\(\sum_i\theta_i^2=\pi^2\delta^2/3\).
For each label its normalized paired energy as a function of its
relative shift is even. Its second derivative is bounded by
\(p_iq_iB_2\le B_2\). The normalized loss of the trial is thus at most
\(B_2\pi^2\delta^2/6\).

A maximizing pair exists for the fractional problem. The mass-constrained
simplex-valued sets are weakly compact in \(L^2\), and angular convolution
by \(k_a\) is compact, so the bilinear objective is weakly sequentially
continuous on their product. Let \(u_i,v_i\) be the first complex
moments of a maximizing pair. Put
\(\alpha_i=\sin(\pi p_i)/\pi,\ \zeta_i=\sin(\pi q_i)/\pi\).
The extraction and trial imply
\[
  \Delta_1=\sum_i(\alpha_i\zeta_i-\operatorname{Re}(u_i\bar v_i))
       \le D\delta^2.
\]
Every summand is nonnegative by the first moment cap.
Since \(p_i,q_i\in[m,1-2m]\) and
\(\sin(2\pi m)\ge\sin(\pi m)\), both caps are at least \(b\).
For each label the two cap losses in length are at most \(H\delta^2\).
They each follow by bounding the other length by its cap in the summand.
By (ND3), both actual lengths are at least \(b/2\). If \(\eta_i\) is
their wrapped phase difference, the same summand bounds
\((b/2)^2(1-\cos\eta_i)\). Using
\(1-\cos x\ge2x^2/\pi^2\) for \(|x|\le\pi\) gives
\[
 |\eta_i|\le C_\eta\delta .                                           \tag{ND4}
\]

The closure \(\sum_i u_i=0\) determines the three cosines from their
lengths. The reference consecutive arcs of widths \(p\) give the cap
triangle, whose angle for labels \(i,j\) has cosine
\(-\cos(\pi p_k)\), of sine at least \(s\).
Write one cosine as \((l_k^2-l_i^2-l_j^2)/(2l_il_j)\).
Replacing the three \(l_i\) by their caps changes the numerator by at most
\(6H\delta^2\) and its denominator by at most \(4H\delta^2\), since all
lengths are at most one. The actual denominator is at least \(b^2/2\).
Using that the reference cosine has modulus at most one therefore gives
a change at most \(20H\delta^2/b^2\le s^2/4\).
The mean value bound for arccos gives angular change at most
\(40H\delta^2/(sb^2)\). The sine signs of the second and third vectors
relative to the first are opposite by closure. Rotate the first vector
onto its reference center and choose the reference orientation by
the sine sign of the second. In this frame all first phases differ from
their consecutive-arc references by at most \(C_{\rm ang}\delta^2\).
The other slice's phases differ by at most this amount plus
\(C_\eta\delta\), by (ND4). The third bound in (ND3) gives
\(C_{\rm ang}\delta^2\le(\sqrt{20H}/b)\delta\).

For a fractional single-label density \(f\) of width \(x\), rotate its
first moment to the positive real axis. Let \(I\) be the centered arc
and put \(d=\sin(\pi x)/\pi-|\int f e^{i\theta}d\sigma|\).
Equal masses and the signs of \(f-1_I\) give
\[
 d=\int |f-1_I|\,|\cos\theta-\cos(\pi x)|\,d\sigma.
\]
For \(0\le\theta\le\pi\), the latter absolute cosine difference
is at least \((s/2)\min(|\theta-\pi x|,s/2)\). Indeed the sine
stays at least \(s/2\) on the first segment of length at most \(s/2\)
starting at \(\pi x\), by its unit Lipschitz bound.
For angular half-width \(r\le s/2\), the two boundary collars have
circular measure at most \(2r/\pi\). Thus
\(\|f-1_I\|_1\le 2r/\pi+2d/(sr)\).
Use \(r=\sqrt{\pi H/s}\,\delta\), with the zero case following directly
from the integral identity. This costs \(4\sqrt{H/(\pi s)}\,\delta\). Translations of an arc change its
\(L^1\) norm difference by at most their angular distance divided by
\(\pi\), and a mass change at fixed center changes it by precisely the
absolute mass change. It follows that **both** actual densities for
each label have distance at most \(E\delta\) from the same
consecutive-arc reference of widths \(p\).

## Reference scores and actual prices

Let \(U_i\) denote the normalized score of the reference arc of width
\(p_i\), and set its reference price
\[
 \beta_i^0=\frac1{2\pi}\int_0^{2\pi p_i} k_a(t)\,dt .
\]
The score equals this price at both endpoints of the arc. On
unwrapped distance \(\theta\in(0,\pi)\) from that arc's center
its derivative is
\([k_a(\theta+\pi p_i)-k_a(\theta-\pi p_i)]/(2\pi)<0\).
The sign follows from the strict inequality between the cosines,
\(-2\sin\theta\sin(\pi p_i)<0\).
Therefore the reference score minus price is positive inside the
arc and negative outside. At either endpoint the derivative magnitude
is
\[
  \frac{k_a(0)-k_a(2\pi p_i)}{2\pi}
      =\frac{1-e^{-a(1-\cos(2\pi p_i))}}{2\pi a}\ge v .
\]
For the last inequality use \(1-e^{-x}\ge x/(1+x)\) and
\(1-\cos(2\pi p_i)\ge2s^2\). Differentiating the arc endpoint
formula gives \(\|U_i''\|_\infty\le1/\pi\).
On an angular collar of width \(h\)
at an endpoint its slope magnitude is still at least \(v/2\).
At points on either side at distance at least \(h\) from both endpoints,
monotonicity then gives reference price gap of magnitude at least
\(vh/2\), with its correct sign. For the spectator label in a shared
boundary collar, its nearest endpoint is at distance at least
\(2\pi m-h\ge h\), so its reference price gap is below \(-vh/2\).
At least one of the two adjacent reference labels contains the point,
so their maximum reference price-adjusted score is nonnegative.

Fix either slice of a maximizing pair and call its scores \(V_i\),
formed by convolving the other slice. The preceding \(L^1\) estimate
gives
\(\|V_i-U_i\|_\infty,\|V_i'-U_i'\|_\infty\le E\delta\).
The maximization in the chosen slice with the other slice held fixed
is a linear assignment with specified masses. Its optimum as a
function of masses is concave, finite and has a supporting vector
\(\beta\) at the given interior mass. For every fractional maximizer
this vector makes each positively assigned label a pointwise winner
among \(V_i-\beta_i\), almost everywhere. To see the last statement,
apply the supporting inequality to the masses of every unconstrained
assignment and then use the pointwise optimal assignment to the
largest adjusted score.

For a pair of adjacent reference arcs \(i,j\), examine the strips of
angular length \(\ell=3\pi E\delta\) just to the two sides of their
boundary. For \(\delta>0\), each strip contains a point where its
reference label is positively assigned and obeys the winning inequality:
absence would cost \(3E\delta/2>E\delta\) in that label's \(L^1\) error.
The strips lie in the relevant arcs because \(\ell\le3\pi m/8\).
At their shared endpoint \(U_i-U_j=\beta_i^0-\beta_j^0\).
The scores at the two points differ from there by at most \(2\ell\)
in their contrast plus \(2E\delta\) for the score perturbation.
The winning inequalities for \(i\) and \(j\) hence give, in both
directions,
\[
 |(\beta_i-\beta_j)-(\beta_i^0-\beta_j^0)|
       \le (2+6\pi)E\delta .                                        \tag{ND5}
\]
For \(\delta=0\) the first-mode cap equality and the above exact
\(L^1\) identity already give the identical reference arcs.

Each pairwise adjusted contrast differs from its reference by at most
\(J\delta\le vh/8\). Outside the three disjoint collars this gives
the original strict winner. Inside a shared boundary collar the
spectator stays strictly below the higher of the two adjacent scores.
The adjacent contrast has derivative of magnitude at least \(2v\)
at the reference boundary, since the two single-arc derivatives
there have opposite signs. Its derivative throughout the collar
changes by at most \(2h/\pi\) for the reference and \(2E\delta\) for the
actual score. These two changes total at most \(v\) by (ND3).
Hence it crosses once, with the original opposite signs at the two
collar ends. This proves that each maximizing slice has three
consecutive arcs in the reference order, with exactly the specified
masses. No pairwise critical-point classification away from the
shared boundaries is needed.

## Pair curvature and the order of the remainder

Let \(g_i\) be the normalized angular pairing of the arcs of widths
\(p_i,q_i\) when their centers differ by an angle \(\theta\).
It is even and \(\|g_i^{(4)}\|_\infty\le B_4\).
Integrating the second derivative in the two arc variables gives
\[
 -g_i''(0)=\frac{k_a(\pi(p_i-q_i))-k_a(\pi(p_i+q_i))}{2\pi^2}
         =\frac{c_i}{a e^a}.
\]
The numerator is positive because the two cosines differ by
\(2\sin(\pi p_i)\sin(\pi q_i)>0\).
For either pair of consecutive arcs the three phase differences
have the form \(\theta_i=\lambda+o_i\) modulo \(2\pi\), with
\(|o_i-o_j|=\pi|p_k-q_k|\). This follows by cutting the circle
at the first boundary in each slice and writing the centers in
the common cyclic order. At a maximizer these differences have
lifts with \(|\theta_i|\le C_\eta\delta\) by (ND4).
Since \(2C_\eta\delta\le\pi/2\) and the raw differences
\(|o_i-o_j|\) are at most \(\pi\delta\le\pi/2\),
these lifts also satisfy the additive formula for a common real
\(\lambda\). In fact each of these lifted maximizing angles has
modulus at most \(\pi\delta\). To see this, write \(U_{q_i}\) for the
single centered arc score. The pair derivative is
\[
  g_i'(\theta)=
      [U_{q_i}(\theta+\pi p_i)-U_{q_i}(\theta-\pi p_i)]/(2\pi).
\]
Since \(U_{q_i}\) strictly decreases as its circular distance from
zero increases, the sign of \(g_i'\) is negative for \(0<\theta<\pi\)
and positive for \(-\pi<\theta<0\), by the same cosine comparison.
At an optimal common shift \(\sum_i g_i'(\theta_i)=0\), so the small
lifted angles straddle zero or all vanish. Their diameter is at most
\(\pi\delta\), giving the stated bound.

Taylor's formula gives per label an error at most
\(B_4|\theta_i|^4/24\) in replacing \(g_i(0)-g_i(\theta_i)\)
by \((c_i/(a e^a))\theta_i^2/2\).
Minimizing this quadratic in \(\lambda\) uses the weighted mean.
Its value, multiplied by \(a e^a\), is the quadratic in (ND2).
At a maximizer the total error is bounded using \(\pi\delta\).
For the opposite comparison, use as a trial the common shift
minimizing the quadratic. Its three shifted angles lie in an
interval of diameter \(\pi\delta\) about their weighted mean zero,
so each is at most \(\pi\delta\) in modulus. These two bounds prove
(ND2) with (ND3).

Retaining the actual pair widths is essential if the alternative
is freezing the coefficients at one endpoint. At \(p=(1/3,1/3,1/3)\)
and \(q=p+\varepsilon(1,1,-2)\), their common rotation gauge gives
phase vector \((\pi\varepsilon,-\pi\varepsilon,0)\), up to a common
additive constant. For the normalized kernel,
\(\partial_{q_i}(c_i/(a e^a))=\sqrt3\,e^{-3a/2}/(4\pi)\) at \(p=q\).
Differentiating the weighted minimum at the equal coefficients
therefore gives raw cubic term
\(a\pi\sqrt3\,e^{-a/2}\varepsilon^3/4\) after the quadratic
computed at \(p=q\). The quartic error in (ND2) cannot absorb this
nonzero cubic. Freezing at the midpoint \(s=(p+q)/2\) instead
preserves quartic accuracy: \(p_i+q_i=2s_i\) exactly and
\(|k_a(\pi(p_i-q_i))-k_a(0)|\le B_2\pi^2\delta^2/2\).
The quadratic minima for the two sets of coefficients are then
within \(O_{m,A}(a\delta^4)\), by testing each at the other's
minimizing shift.

The quartic order in (ND2) is attained on the same path for every
\(a>0\). Let \(Q_a(p,q)\) denote the quadratic in (ND2) with the
actual pair coefficients. The stationarity equation for the optimal
common rotation and the odd Taylor expansion of each \(g_i'\) give
\(\sum_i c_i\theta_i=O_{m,A}(a\delta^3)\). The optimizing rotation
therefore differs from the quadratic minimizer by \(O_{m,A}(\delta^3)\):
indeed \(C\ge 3a e^{-A}s^2/\pi^2\) by evaluating the cosine derivative
of the raw kernel between its two arguments. This displacement
changes the quadratic by \(O_{m,A}(a\delta^6)\). The arc pairings'
fourth derivatives vary continuously with the widths. At \(p=q=(1/3,1/3,1/3)\)
the fourth derivative of the raw arc pairing is
\[
  \frac{a e^a+(a/2+3a^2/4)e^{-a/2}}{2\pi^2},
\]
obtained by applying the endpoint differentiation formula to the
second derivative of \(e^{a\cos\theta}\).
Substituting the leading phases \((\pi\varepsilon,-\pi\varepsilon,0)\)
shows that
\[
 \lim_{\varepsilon\to0}\frac{L_a(p,q)-Q_a(p,q)}{\varepsilon^4}
 =-\frac{\pi^2}{24}
        \left[a e^a+(a/2+3a^2/4)e^{-a/2}\right]<0.
\]
Thus keeping the pair widths removes the cubic error while leaving
a genuine fourth-order term.

## Scope of the radial application

The result applies to pairs of radii where both width vectors have
all entries at least \(m\), their difference lies within (ND3), and
the von Mises concentration is at most \(A\). There the lower
version of (ND2) can replace the angular rearrangement slack in an
aligned radial comparison, including the signed Gamma comparison.
A measurable profile satisfies the resulting integrated bound by
pointwise application. Pairs outside these conditions can retain
their ordinary nonnegative rearrangement slack. This statement
does not certify entry into the near-diagonal width class for the
remaining .920 profiles.
