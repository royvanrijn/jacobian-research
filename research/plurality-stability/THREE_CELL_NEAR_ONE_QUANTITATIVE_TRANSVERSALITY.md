# Quantitative transversality by circular recoloring

Let \(f=(1_{A_1},1_{A_2},1_{A_3})\) be an ordinary partition
of the plane, \(P_i=G*1_{A_i}\), and \(G\) the standard
planar Gaussian density. A label is an \(\epsilon\)-winner
if its score is within \(\epsilon\) of the largest score.
Use relative cut with ordered pairs and kernel \(G\).

Suppose the actual labels are \(\epsilon\)-winners almost
everywhere on \(B_{1/8}\), labels 1 and 2 are \(\epsilon\)-winners
at its center, and no replacement supported in \(B_{1/8}\)
decreases the cut by more than \(10^{-19}\), where
\(\epsilon\le10^{-17}/4\). Then
\[
                        |\nabla(P_1-P_2)(0)|>10^{-9}.
\]
The bound does not require the Hessian size to be bounded below.
The exponents below are conservative, to leave simple rational
margins in the robust circular integral.

## Uniform derivative bounds and the three-label case

For any unit direction \(v\), Gaussian differentiation at any
point gives
\[
 |D_v^2P_i|\le2\phi(1),\qquad
 |D_v^2(P_1-P_2)|\le4\phi(1)<0.968,\qquad
 |D_v^3(P_1-P_2)|\le4 .
\]
For the first bound the multiplier is \(Z_v^2-1\), of mean
zero, and \(\mathbb E[(Z_v^2-1)_+]=2\phi(1)\).
For the pair bound use that the pair indicator difference
has absolute value at most one. For the third bound use
\(\mathbb E|Z_v^3-3Z_v|\le5\sqrt{2/\pi}<4\).
The same pair Hessian bound by \(1\) holds for
\(Q=(P_1+P_2)/2-P_3\) since the underlying indicator
combination lies in \([-1,1]\).

Put \(R=1/8\), \(\Delta=Q(0)\), \(v=\nabla Q(0)\),
\(F=P_1-P_2\), and \(d=|\nabla F(0)|\). Assume \(d\le10^{-9}\).
The contender assumptions give \(|F(0)|\le\epsilon\) and
\(\Delta\ge-\epsilon\). Because the three scores sum to one,
their largest central value exceeds \(1/3\) by at most
\(\Delta_+/3+\epsilon\), and the maximum gradient norm is
at most \(2|v|/3+d/2\).

If \(\Delta\le R^2/25\) and \(|v|\le R/25\), recolor
all of \(B_R\) to each of the three labels in turn and
average the changes. For a defect \(h=f_{\rm new}-f\),
the change in cut is \(2\int (P_{\rm old}-P_{\rm new})
-\langle h,G*h\rangle\). Taylor's bound with the second
derivative of each score shows the first term, on average
and divided by \(\pi R^4\), is at most
\[
 \phi(1)+\frac{2\Delta_+}{3R^2}+\frac{2\epsilon}{R^2}
                   +\frac{4}{3R}\left(\frac23|v|+\frac d2\right).
\]
Here \(\int_{B_R}|x|=2\pi R^3/3\) and
\(\int_{B_R}|x|^2=\pi R^4/2\).
For a recolor to constant label \(\ell\), every defect
dot product is nonnegative, since
\((e_\ell-e_i)\cdot(e_\ell-e_j)\) is zero if either
\(i\) or \(j\) is \(\ell\), and otherwise is \(1+\delta_{ij}\).
Use \(G(x-y)\ge G(0)e^{-2R^2}\) in the ball.
If its area is \(m\) and the label areas are \(m_i\),
the average constant-kernel product is
\(m^2/3+\sum_i m_i^2\ge 2m^2/3\).
Thus the averaged interaction divided by \(\pi R^4\) is
at least \(e^{-2R^2}/3\).
Its excess over the regret is strictly greater than
\[
 (1-2R^2)/3 - 0.242-2/75-8/225-10^{-8}>0.018.
\]
This contradicts the assumed near minimality.

## The robust two-label half disk

Outside that case take \(r=10^{-4}\) and use the half disk
\(D=B_r\cap\{v\cdot x\ge0\}\), choosing an arbitrary half disk
if \(v=0\). Let \(E\) be its part labeled 1 or 2. A label-3
point satisfies \(Q(x)\le\epsilon\) by the winner assumption.
If \(\Delta>R^2/25\), this is impossible since
\(Q(x)\ge\Delta-r^2/2\) on \(D\). Otherwise
\(|v|>R/25=1/200\), and every such point has coordinate
along \(v\) at most \(200(r^2/2+2\epsilon)\), using
\(\Delta\ge-\epsilon\) and the Hessian bound of \(Q\).
A strip of this width in \(D\) has area at most twice \(r\)
times the width. The omitted area divided by \(|D|\) is
therefore at most
\[
                \zeta_s=0.013.
\]

Write \(H=D^2F(0)\),
\(q(\theta)=H[v_\theta,v_\theta]=a+b\cos(2\theta-\alpha)\)
with \(b\ge0\), and let \(p\) be the fraction of directions
in the half circle for which \(q>0\). If the quadratic is
nonzero, the ideal masses on \(D\), according to its sign,
are \(p,1-p\) in units of \(|D|\).
The half-circle distribution is independent of its rotation.
It satisfies a uniform strict margin
\[
                p^2+(1-p)^2-\mathbb E_\theta|q|>0.032.
\]
For a single sign this is the pair Hessian bound.
For mixed sign, \(b\le \frac12\mathbb E|Z_1^2-Z_2^2|=2/\pi\);
indeed use an eigenbasis of \(H\) and rotate the independent
Gaussians by \(45^\circ\). Setting \(u=\arcsin(|a|/b)\),
direct integration gives
\[
 p^2+(1-p)^2=\tfrac12+2u^2/\pi^2,\qquad
 \mathbb E_\theta|q|=\tfrac{2b}{\pi}(\cos u+u\sin u).
\]
The lower bound for their difference is at least
\(1/2-4/\pi^2>0.094\): after multiplication by \(\pi^2\)
the derivative of this lower bound as a function of \(u\)
is \(4u(1-\cos u)\ge0\).

Set \(m_q=\mathbb E_\theta|q|\). We will use the
relatively large circular margin in the mixed case,
and the absence of small angular values in the
single-sign case with large \(m_q\). The arcsine density
gives
\[
  \mathbb P_\theta(|q|\le t)\le \frac4\pi\sqrt{t/b}
                          \quad(b>0).
\]
To see this, an interval of length \(L\) in \([-1,1]\)
has arcsine probability at most
\((2/\pi)(\sqrt{L_+}+\sqrt{L_-})\), where \(L_+\)
and \(L_-\) are the lengths in the two half intervals.
Use \(L=L_++L_-\le2t/b\).

At \(x=r\lambda v_\theta\), Taylor's formula gives
\[
 |F(x)-\tfrac12r^2\lambda^2 q(\theta)|
       \le |F(0)|+d r\lambda+\tfrac23r^3\lambda^3 .
\]
If the actual label in \(E\) disagrees with the ideal sign,
the winner assumption and this bound require
\[
 |q|\le t(\lambda)=A/\lambda^2+B/\lambda+C\lambda,\qquad
 A=2(|F(0)|+\epsilon)/r^2,\quad B=2d/r,\quad C=4r/3.
\]
We have \(A\le10^{-9}\), \(B\le2\cdot10^{-5}\), and
\(C=4\cdot10^{-4}/3\). Integrating the three square roots
against the density \(2\lambda\) on \([0,1]\) gives
\[
 \int_0^1 2\lambda\sqrt{t(\lambda)}\,d\lambda
 \le 2\sqrt A+\tfrac43\sqrt B+\tfrac45\sqrt C<0.015265 .
\]

Recolor \(E\) entirely to label 1 or entirely to label 2
and average the two cut changes. Each recolor is a
constant label transfer on its changed set, so its
interaction is at least twice \(G(0)e^{-2r^2}\) times
the squared area of that set. Write \(p'_i\) for the actual
label-1 and label-2 areas in units of \(|D|\).
The averaged interaction divided by \(\pi r^4/8\) is at
least \(e^{-2r^2}((p'_1)^2+(p'_2)^2)\).
When an ideal sign estimate is useful, temporarily fill
the omitted portion by the ideal signs. If the proportion
of wrong signs is \(\zeta_q\), the label-1 fraction differs
from \(p\) by at most \(\zeta_q\), so the change in the sum of
the two squared fractions is at most \(2\zeta_q\).
Removing the omitted area can lose at most \(2\zeta_s\)
more in that sum. The averaged twice-regret is no more
than \(\int_D |F|\), and thus its normalized value is
at most
\[
 m_q +4|F(0)|/r^2 +(8/3)d/r+(16/15)r<m_q+0.000134 .
\]

* If \(m_q\le0.45\), no signs are needed. The normalized
  interaction is at least
  \(e^{-2r^2}(1-\zeta_s)^2/2>0.48708\). The normalized
  gain exceeds \(0.036\).
* If \(q\) changes sign and \(m_q>0.45\), then \(b\ge m_q\):
  the expectation \(\mathbb E|a+b\cos\theta|\) increases
  with \(|a|\) and equals \(b\) at \(|a|=b\). Thus the
  angular sublevel coefficient is less than \(1.9\), and
  \(\zeta_q<0.0291\). The circular margin \(>0.094\)
  leaves normalized gain greater than \(0.009\), using
  the two area losses, the stated regret error, and
  \(1-e^{-2r^2}\le2r^2\).
* If \(q\) has a single sign and \(0.45<m_q\le0.8\),
  its circular margin is at least \(0.2\). The angular
  sublevel coefficient is bounded by \(2.55\) for
  \(b\ge1/4\). For \(b<1/4\) use
  \(\min|q|=|a|-b>0.2\) and
  \(1_{\{t>0.2\}}\le\sqrt{5t}<2.55\sqrt t\) instead.
  Hence \(\zeta_q<0.039\), leaving normalized gain
  greater than \(0.095\).
* If \(q\) has a single sign and \(m_q>0.8\), then
  \(\min|q|=|a|-b>0.8-2/\pi>0.16\). For
  \(\lambda\ge0.03\), the whole threshold \(t(\lambda)\)
  is less than \(0.001\). Thus \(\zeta_q\le0.03^2=0.0009\).
  The strict circular margin \(>0.032\) then leaves
  normalized gain greater than \(0.004\).

In every case some cut improvement is larger than
\(0.004\pi r^4/8>10^{-19}\), a contradiction. In
particular the near-zero Hessians were within the
first, sign-free case.

## A variant using only local near-minimality

The pointwise winner hypothesis away from the test center
can be omitted if the cut improvement tolerance is at most
\(10^{-30}\). Recolor all points in \(B_{1/8}\) whose score
regret exceeds \(\epsilon=10^{-17}/4\) to their winning label.
The cut decrease is at least twice the integrated regret,
because the Gaussian defect interaction is nonnegative by
its positive Fourier multiplier. Thus the exceptional area
is at most \(10^{-30}/(2\epsilon)\le2\cdot10^{-13}\).
In the pair half disk this is less than \(1.3\cdot10^{-5}\)
of its area. Charge this fraction as extra spectator mass
and as extra wrong-sign mass, the latter estimate being
needed only when signs are used. The two charges reduce the
normalized margin by less than \(5.2\cdot10^{-5}\), which
the checked margins absorb. The full-disk three-label case
used only the upper bound of actual scores by their maximum
and is unchanged. The two labels must still contend at the
test center. This variant is unnecessary for the actual
Gaussian transfer, which gives pointwise near winners.

## Explicit transfer to bounded Gaussian noise windows

Let an actual balanced planar Gaussian maximizer \(A\)
have label distance \(\gamma_2(A\ne T)\le10^{-8}\)
from some central simplex \(T\). Put \(e=\sqrt{2(1-r)}\)
and \(a^2=1-e^2/4\). On any fixed physical ball \(B_M\), take
\[
                        e(1+M)\le10^{-33}.
\]
Every winning tie then satisfies
\[
                 e|\nabla (U_i-U_j)(x)|\ge9\cdot10^{-10},
                 \qquad U_i=T_r1_{A_i}.
\]
The coarse distance hypothesis can itself be guaranteed at
a computable, though unevaluated, threshold by (EL5).

Use two open reference rays of different pair types. On
each ray take three fixed bump fields, centered at radial
distances 1, 2 and 3. Their mutually disjoint supports
have radius \(1/10\). The field is the pair normal times
\((1-100|x-c|^2)_+^3\), a \(C^2\) field. On each ray one
can select a supported field a fixed positive distance
from any window of radius at most \(e/8\). The fields
have size at most \(1\), first derivatives at most \(60\),
and second derivatives at most \(3000\) in operator norm.
For example differentiation of the quadratic factor gives
the bound \(2400+600\) on the Hessian. Their Gaussian
divergences have absolute value at most \(64\).
The reference volume column is its pair incidence vector
times a positive flux of at least
\((1/10)(3/4)^3(2\pi)^{-1}e^{-3.1^2/2}>10^{-5}\),
by integrating the central half of the section.
The two incidence columns have minimum singular value
one before flux multiplication. Actual volume columns
differ by an operator of norm at most
\(64\sqrt6\,\gamma_2(A\ne T)<160\cdot10^{-8}\),
by the bulk divergence formula. Their inverse on the
centered label plane has norm at most \(2\cdot10^5\).

For smooth compact flow parameters \(|t_j|\le10^{-12}\)
the disjoint supports allow the two flows to be composed
without interaction. The second volume derivatives have
aggregate operator norm at most \(10^6\). In fact their
integrands, against the pulled-back Gaussian probability
density, are
\((\operatorname{div}_\gamma V)^2+
 \nabla(\operatorname{div}_\gamma V)\cdot V\) in the
individual coordinates, bounded by \(10^4\) from the
field bounds and \(|x|\le4\) on the supports. The mixed
derivatives vanish. The quantitative volume inverse with
this bound repairs any sufficiently small mass error
\(\Delta m\) using parameter norm at most
\(4\cdot10^5|\Delta m|\) in this parameter box.

Here are explicit bounds for the cut derivative.
For \(e\le1/10\), set \(w=(x+y)/2\), \(z=(y-x)/e\)
at the original endpoints. On any active pair for a
parameter derivative at least one endpoint is in a
bump support, so \(|w|\le4+e|z|/2\). The flow moves
points by at most \(10^{-12}\) and changes its differential
from identity by less than \(10^{-9}\).
The logarithmic first parameter derivative of the pulled-back
pair density is at most \(200(1+|z|^2)\).
Indeed the two area terms are at most \(120\), the midpoint
derivative at most \(6+|z|/10\), and the difference term
at most \(62|z|^2\), since the spatial Lipschitz bound on
the parameter derivative of the endpoint map is at most
\(61\). The deformed density including both area factors
divided by the undeformed density at noise length \(2e\)
is at most \(16e^{-|z|^2/4}\). To see this compare the
difference exponents, which supply at most \(-0.37|z|^2\).
The midpoint exponent increase is bounded by
\(2 e^2|w|^2+2\cdot10^{-12}|w|\le0.65+0.001|z|^2\).
The density prefactor and area ratios are less than five.
These estimates give a derivative bound by \(6400\)
times the wider density. The nonnegative Hermite series
gives \(N_{2e}\le4N_e\). Since the reference disagreement
is at most \(3\arccos(r)/(2\pi)\le e\), an actual
maximizer has \(N_e(A)\le e\). The same inequality with
\(2e\) on the right holds for a partition changed only
in \(B_{e/8}(x_*)\), by the two-marginal estimate.
For these partitions the cut derivative in each flow
parameter is at most \(10^6 e\).
Stationarity and the independent volume columns therefore
give \(|\beta|\le10^{12}e\) for centered prices.

A change within \(B_{e/8}(x_*)\) has volume error at
most \(e^2\phi_a(x_*)\). Indeed, for \(|u|\le1/8\)
and \(e(1+M)\le1/100\), expansion of the two Gaussian
densities gives
\[
  \frac{\phi_1(x_*+eu)}{\phi_a(x_*)}
    \le \exp\big(e^2M^2/(8a^2)+eM/8\big)<2 .
\]
Multiply by the ball area in noise units and by the
maximum label transfer length \(\sqrt2\).
The correction uses the same remote columns and has
cut cost at most \(10^{13}e^3\phi_a(x_*)\).

In coordinates \(x=x_*+eu\), divide the relative
Gaussian cut by \(e^2\phi_a(x_*)\). The weight relative
to the unit Gaussian pair is the midpoint ratio
\(\phi_a(x_*+eq)/\phi_a(x_*)\), \(q=(u+v)/2\).
If one endpoint lies in \(B_{1/8}\) then
\(|q|\le1/8+|u-v|/2\le1+|u-v|\).
For \(\delta=e(1+M)\le1/100\), the absolute ratio
error is bounded by
\[
  \delta(2|q|+|q|^2)\exp(2\delta|q|).
\]
In fact the log ratio has absolute value at most
\(2\delta|q|+\delta|q|^2\) and its positive part is at
most \(2\delta|q|\). Integrating the ratio error on
the two orders of pairs meeting the ball costs
less than \(100\delta\). For example, with
\(t=|u-v|\), use \(2t\le1+t^2\) to dominate the
factor by \(\delta(3+4t+t^2)\exp((3+t^2)/100)\).
Its Gaussian integral in \(u-v\) is less than
\(20\delta\), and the area factor \(2|B_{1/8}|<1\).
The free Euclidean near-minimality error is therefore
at most \(10^{13}e+100\delta\). Factoring out the
local density in both terms avoids an inverse Gaussian
tail in the physical radius.

The actual rescaled conditional Gaussian at observation
\(w\) has mean \(r w-e x_*/2\) and standard deviation \(a\).
On \(B_{1/8}\) its score differs from \(G*1_{A_i^{(e)}}\),
where \(A_i^{(e)}=\{u:x_*+eu\in A_i\}\), by at most
\(100(M+1)e\). The same bound applies at \(0\) for the
scaled pair gradient. For example interpolate means and
standard deviations in the Gaussian densities and their
mean derivatives. The first and second spatial derivative
\(L^1\) norms and the standard-deviation derivative of
the mean derivative are bounded by \(20\) for
\(a\in[\sqrt{0.99},1]\), by Gaussian moments.
The change in mean on the ball is at most
\(e(M+1)\), the standard-deviation change at most
\(e^2/4\), and the score differentiation contributes
a multiplier \(r\). The stated bound then allows ample
slack. With the price estimate, all actual labels and
the two central contenders are Euclidean
\(10^{13}(M+1)e\)-winners. The displayed threshold on
\(e\) makes this at most \(10^{-17}/4\), the free-cut
error less than \(10^{-19}\), and the scaled derivative
error less than \(10^{-10}\). The Euclidean
transversality theorem now gives the claimed Gaussian
bound. This establishes pairwise transversality, not
independence of the two gradients at a triple tie.

[Rank-two criterion and local counterexample](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)

The rational margins can be replayed with

    python3 research/plurality-stability/check_three_cell_circular_recoloring.py
