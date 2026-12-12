# Paying for returns at a Gaussian three-cell junction

Fix \(r=\cos t\ge .899\), \(r<1\), and put \(h=\sin t\),
\(z=\cos(2t)=2r^2-1\), \(H=2rh\). Use one ordinary planar
assignment \(A\), a reference regular simplex \(T\), the Gaussian
triple \(X_0,X_1,X_2\) and its order \(q_A\) from
[the cyclic comparison](THREE_CELL_CYCLIC_TWO_STEP.md). Write
\[
 D=N_A(t)-N_T(t),\quad R=\Pr(A(X_0)=A(X_2)\ne A(X_1)),\quad
 L=\int l(x,A(x))\,d\gamma_2(x),
 \qquad l(x,b)=T_r1_{T_a}(x)-T_r1_{T_b}(x),\quad a=T(x).
\]
Here \(T_i\) is the region of label \(i\). A strict return costs
two in the two-step slack. An order test alone can never recover
it. This note shows how to pay for **all** returns near the simplex,
leaving a positive fraction of the ordinary score regret.

For any \(r_* \in [.899,1)\) there is an \(\eta>0\)
such that at every \(.899\le r\le r_*\), if \(A\) is balanced and
its Gaussian label distance to the simplex orbit is below \(\eta\),
one can choose a reference frame in which
\[
       D-R\ \ge\ {\cal B}(A,T)\
               \ge\frac{1-r_*^2}{1000}\,L.                     \tag{RC1}
\]
The lower bound \({\cal B}\) uses only integrals of one and two
assigned labels. Its formula below also applies to competitors
outside the neighborhood. No graph hypothesis is imposed. The
existence of \(\eta\) is uniform on the stated band and its value is
not quantified.

The first inequality of (RC1) is global. Proving
\(\sup_T{\cal B}(A,T)\ge0\) on the remaining nonsimplex
[worst witnesses](THREE_CELL_WORST_RATIO_EXCLUSION.md) would settle
value and uniqueness, since their return probability is
[strictly positive](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md#rigidity-of-a-zero-two-step-return).
The global sign is open. We will also see why even optimizing
**all** displacement signs in (CY8) cannot give an unrestricted
comparison by itself.

## Single changes and the missed order

Use linear scores \(\ell_i\) of the centered simplex with pairwise
unit distances between gradients. Let \(\chi(Z)\) be the order
of their slopes in direction \(Z\), as in (CY7). Call a triple
opposite if \(\chi(Z)q_A=-1\), and denote its probability by \(O\).
By (CY1) and (CY9),
\[
 \begin{split}
 F(A,T)&=\tfrac12\big(N_A(2t)+Q_\chi(A)-2N_T(t)\big)\\
       &=D-R-O=D-2P^-_{12}+P^-_{02}.                            \tag{RC2}
 \end{split}
\]
At the reference \(R=O=0\), and \(P^-_{lm}=0\) for
\(lm=01,12,02\) by the ordering of the slopes in CY7.

For each position \(j\) condition on \(X_j=x\). Change only
that position's reference label to \(b\), leaving the other two
labels from \(T\). Let \(o(x,b)\) be the **sum** over \(j\) of
the three conditional opposite probabilities, and define
\(u(x,b)\) similarly for returns. They vanish when \(b=T(x)\).
The one-position coefficient of \(F\) is therefore
\[
                   f(x,b)=2l(x,b)-u(x,b)-o(x,b).
\]
This follows either by first-order expansion in label variables,
or by summing changes on each triple. Equivalently, if \(m=1_{\{A\ne T\}}\),
\(\chi_{xy}=\chi(y-rx)\), and \(e_i(x)=1_{A_i}(x)-1_{T_i}(x)\), then
\[
 \begin{split}
 F(A,T)&=\int f(x,A(x))\,d\gamma_2(x)
      +\iint e(x)^\top K(x,y)e(y)\,d\gamma_2(x)d\gamma_2(y),\\
 K(x,y)&=-\tfrac12 M_z(x,y)I+
 \tfrac16\left[M_r(x,y)(\chi_{xy}-\chi_{yx})
                        -M_z(x,y)\chi(y-x)\right]C .            \tag{RC3}
 \end{split}
\]
Here \(C_{ij}=c(i,j)\) is the skew cyclic matrix of CY1 and
\(M_b\) denotes the Mehler density relative to product Gaussian
measure. For the two short pairs the signs are recovered from
\(X_2-rX_1\) and \(rX_1-X_0\). For the long pair the sign comes
from \(X_2-X_0\). Antisymmetry gives the displayed kernel.

The following pointwise bound is central to the repair:
\[
       2l(x,b)-u(x,b)\ \ge\ (1-1/(2r^2))\,l(x,b).              \tag{RC4}
\]
Assume \(b\ne a=T(x)\). Write \(p_j=T_r1_{T_j}(x)\), and let
\(c\) be the remaining label. For the middle change, a return
requires both endpoints in \(T_a\) by convexity and homogeneity.
For the pair \(a,j\), \(j\ne a\), let \(d=(\ell_a-\ell_j)(x)\),
\(q=rd/h\), and take the normal pointing into \(a\), with
tangential coordinate along the positive ray. In noise units
the conditional tangent mean is \(s\). The chance of both
endpoints in \(T_a\) is at most the chance of \(X_2\in T_a\)
with its normal coordinate between 0 and \(2q\). This is
\[
 \int_0^{2q}\phi(v-q)\Phi(s+v/\sqrt3)\,dv
 \le \int_0^\infty[\phi(v-q)-\phi(v+q)]
                           \Phi(s+v/\sqrt3)\,dv=p_a-p_j .
\]
Indeed the subtracted term is bounded by the omitted positive
tail by shifting \(v\) by \(2q\). Thus the middle cost is at most
\(p_a-\max(p_b,p_c)\).

For a changed endpoint a return requires the other endpoint in
\(T_b\) and the middle in \(T_j\) with \(j\ne b\).
From \(X_0+X_2=2rX_1\), this requires
\(0<(\ell_j-\ell_b)(X_1)\le(\ell_j-\ell_b)(x)/(2r)\).
If the upper endpoint is positive use \(q,s\) for the \(j,b\)
normal and tangent as above. The conditional probability is
bounded by
\[
 \int_0^{q/(2r^2)}\phi(v-q)\Phi(s+v/\sqrt3)\,dv
                  \le (p_j-p_b)/(4r^2).
\]
The integrand is increasing through \(q\), and the integral
through \(q\) is at most half the one through \(2q\) by
reflection. Sum over the two positions and the two labels.
Writing \(l=p_a-p_b\) and \(k=(p_c-p_b)_+\), we obtain
\(u\le l-k+(l+k)/(2r^2)\), proving (RC4).

## A balanced obstruction to displacement sorting

We need an explicit form of \(f\). For a label \(j\ne b\)
write \(d_j=(\ell_j-\ell_b)(x)\) and let \(s_j\) be the tangential
coordinate of \(x\) on that reference line. For \(0<v<1\)
and \(w>0\), set
\[
 I_v(j,w)=\int_0^{w/\sqrt{1-v^2}}
      \phi\left(y-\frac{vd_j}{\sqrt{1-v^2}}\right)
      \Phi\left(\frac{vs_j}{\sqrt{1-v^2}}+\frac{y}{\sqrt3}\right)dy .
\]
Reading off the reverse steps in (RC2) gives
\[
 f=2l-2\sum_{d_j>0}
       [I_r(j,rd_j)+I_r(j,d_j/r)-I_z(j,d_j)].                 \tag{RC5}
\]
Indeed the first two strips concern a change at the middle
and at the endpoint of the short step, respectively. In the
latter case condition on \(X_2=x\) and use
\(hZ=x-rX_1\). Each long-step endpoint supplies the same strip.

Fix \(r<1\) in the stated range and approach the origin on a
ray of ties between \(a\) and \(c\), with \(b\) their spectator.
There \(d_a=d_c=d>0\). The score gap is
\(l=(3r/2)\phi(0)d/h+O_r(d^2)\) by the reflected integral
in (RC4), or [S15](SIMPLEX_INTERFACE_SYMMETRY.md#three-cells-a-full-positive-correlation-sign-sector-theorem).
The sum in (RC5) is
\((r+1/(2r))\phi(0)d/h+O_r(d^2)\). Hence
\[
                      f=-\frac{h}{r}\phi(0)d+O_r(d^2).
\]
The first-order coefficient is continuous in the direction
on the \(a\) side. Take a small fixed angular interval on that
side where the coefficient remains strictly negative, and
switch from \(a\) to \(b\) there at radii \(\epsilon<|x|<2\epsilon\).
Make the two rotated changes with the corresponding cyclic
labels. The resulting \(A_\epsilon\) is exactly balanced and
even has uniform circular widths. Its value deficit is strictly
positive of order \(\epsilon^3\) by the linear expansion of
\(D\). The quadratic terms in \(D\) and (RC3) are \(O_r(\epsilon^4)\)
by bounded kernels on the compact core. Thus \(F< -c_r\epsilon^3\)
for small enough \(\epsilon\).

This persists after optimizing over **all** signs depending
on \(Z\). In (CY7)–(CY8) one has
\(\|b_{A_\epsilon}-b_T\|_\infty=O_r(\epsilon^2)\)
by bounded conditional observation densities given \(Z\).
Under the Gaussian law of \(Z\),
\[
       \Pr(|b_T|\le v)=O_r(v(1+|\log v|))\qquad (v\downarrow0).
\]
On each of the six order cones the rectangle formula dominates
a positive constant times the product of its two side lengths
capped at one, by restriction to the unit square. These side
lengths are linear coordinates given by an invertible linear map. Use the bounded joint density on the
unit square and bounded marginal densities outside it.
The gain from replacing \(\chi\) by the best sign is therefore
\(O_r(\epsilon^4(1+|\log\epsilon|))\), since a reversal needs
\(|b_T|=O_r(\epsilon^2)\). Consequently
\[
       N_{A_\epsilon}(2t)+\int |b_{A_\epsilon}|\,d\gamma_2
                                      <2N_T(t).                \tag{RC6}
\]
This falsifies the unrestricted displacement test. These
competitors are strictly suboptimal at \(t\), and no such
construction of a maximizing witness is implied.

## A correction with only pair costs

Define the charged overlap at \(x\) by
\[
        v(x)=4T_r m(x)+2T_z m(x).
\]
There are four ordered short pairs and two ordered long pairs.
Define
\[
 {\cal B}(A,T)=F(A,T)+
               \int\big(o(x,A(x))-v(x)\big)_+\,d\gamma_2(x).
                                                                    \tag{RC7}
\]
For any measurable set \(E\) of selected changes, count the
opposite events created by those changes one position at a
time. Whenever exactly one position changes, each counted
event is an actual opposite event. At a triple with multiple
changes, charge each selected position once for every other
changed position, which covers every spurious count. Thus
\[
 O\ge\int_E(o(x,A(x))-v(x))\,d\gamma_2(x).
\]
Take the positive set to obtain \(D-R\ge{\cal B}\).
Equivalently (RC7) is the supremum of quadratic expressions
for fixed choices of \(E\). It keeps the same original
assignment in every term. One can use \(o=2l-u-f\) with
the exact conditional returns, or just (RC4) to lower bound
\(o\). In the annular construction of (RC6) all the charged
overlap costs on changes are \(O_r(\epsilon^4)\). Thus (RC4)
gives strict positivity for the corrected test on that family.

## The comparison on the three rays

Let \(\mu(ds)=2\phi(s)ds\) on \(s>0\). Use density kernels
against Lebesgue measure on the positive quadrant. Their
forms act on \(L^2(\mu)\). Put
\[
 P_v(s,w)=\frac{2}{2\pi\sqrt{1-v^2}}
       \exp\left(-\frac{s^2+w^2-2vsw}{2(1-v^2)}\right),\qquad
 C_r(s,w)=\frac{2}{2\pi h}
       \exp\left(-\frac{s^2+w^2+rsw}{2h^2}\right).
\]
Here \(C_r\) is a scalar cross-ray kernel. For such a kernel \(B\)
write \(B[g]=\iint B(s,w)g(s)g(w)\,ds\,dw\),
\(b(s)d\mu(s)=\int B(s,w)\,dw\,ds\), and
\[
 {\cal E}_B(g)=\int b g^2\,d\mu-B[g]
              =\tfrac12\iint B(s,w)(g(s)-g(w))^2ds\,dw.
\]
Write \(p_v(s)=\Phi(vs/\sqrt{1-v^2})\) and
\(c_r(s)=\exp(-3r^2s^2/(8h^2))\Phi(-rs/(2h))\) for the rows
of \(P_v,C_r\). In particular \(c_r\le2(1-p_r)\):
use \(\Phi(-u)/\phi(u)=\int_0^\infty e^{-uy-y^2/2}\,dy\)
and change \(y\) to \(2y\) for the ratio at \(u/2\).

Let
\[
 a_0=r(2p_r+c_r),\qquad
 a=(r-1/r)p_r+r c_r+p_z/(2r).
\]
On each open reference ray with positive arclength parameter
\(s\), for a transfer to the other incident label at normal
distance \(d\), (RC5) gives
\[
 l=\frac{\phi(0)}h a_0(s)d+o(d),\qquad
 f=\frac{2\phi(0)}h a(s)d+o(d).                                \tag{RC8}
\]
Only the starting label has positive \(d_j\) near the ray.
Use (S15) for the first formula and differentiate the strip
endpoints for the second one. The estimates are uniform on
compact subintervals of the open ray and compact correlation
bands. Here \(a_0\le 2r\) and
\(a\ge (r^2-3/4)/r>.06\).

Take the cyclic tags \(i\to i+1\), with outward rays \(\tau_i\)
and transfer vectors \(d_i=e_{i+1}-e_i\). For two points on
the same ray the pairing of their transfer vectors in (RC3)
is \(-M_z\). On distinct rays it is \(+M_r\). Indeed
\(d_i^\top C d_j=3c(i,j)\) for distinct tags. The signs
\(\chi_{xy},-\chi_{yx},\chi(y-x)\) all equal \(c(i,j)\)
for \(x=s\tau_i,\ y=w\tau_j\) with \(s,w>0\).
For \(j=i+1\), every vector \(w\tau_j-b s\tau_i\), \(b>0\),
has increasing projections in order \(i,i+1,i+2\), by the
two pairs of tied scores on the rays. Interchanging the
roles proves the other case. This also shows continuity of
the paired kernel at such pairs, including for varying rates.
On the same tag the skew term vanishes identically.
With ray measure \(d\nu=\phi(0)\phi(s)\,ds\) the resulting
interaction, in units of \(\phi(0)^2/(2h)\), has diagonal
\(-P_z/(2r)\) and off-diagonal \(C_r\).

The matrix on the three tags splits into the common component
and its two-dimensional orthogonal complement. We claim, for
every real \(g\in L^2(\mu)\) with \(\int g\,d\mu=0\),
\[
 \mathcal H_\xi(g):=\int a g^2\,d\mu-\frac{P_z[g]}{2r}
                         +\xi C_r[g]
      \ \ge\ .009 h^2 \|g\|^2,\qquad \xi=2,-1.                 \tag{RC9}
\]
The scalar zero mean in the common component will come from
the choice of rotation. The proof uses the reflection of the
**doubled** step together with the cross-ray kernel at the
**original** step.

### The negative part of the cross-ray form

Normalize \(C_r\) by its row to a Markov operator \(K_c\)
reversible for the probability law proportional to \(c_r\,d\mu\).
In coordinates \(x=s/h,\ y=w/h\) the transition has density
proportional to \(\exp(-y^2/2-rxy/2)\) on \(y>0\). Its variance
is at most \(1-2/\pi\). Indeed for the decreasing densities
proportional to \(\exp(-y^2/2-by)\), \(b\ge0\), the variance
derivative in \(b\) is minus the third central moment. That
moment is nonnegative. Subtract the squared mean times the
first central moment, which vanishes. Pair the displacements
\(u,-u\) about the mean \(m_0\) for \(0<u<m_0\).
The positive displacement has smaller density and
\(u^3-m_0^2u\le0\), while for \(u>m_0\) the contribution is
positive. At zero tilt the stated variance is exact.

Differentiation of \(K_c g\) gives \(-r/2\) times the conditional
covariance of \(g(Y)\) and \(Y\) in these coordinates. By two
independent copies this contracts Lipschitz constants by a
factor at most \((1-2/\pi)/2<1/5\). For a centered Lipschitz
function the \(L^2\) norm of \(K_c^n g\) is therefore at most
a constant depending on \(g\) times \(5^{-n}\), by the same
two-copy estimate under the reversible law. Self-adjointness
and repeated Cauchy–Schwarz at powers of two give
\(\|K_c g\|_2\le\|g\|_2/5\) for such functions. Pass by
density and split off the constant to obtain
\[
            C_r[g]\ge-\tfrac15\int c_r g^2\,d\mu .
\]
In particular \({\cal E}_{C_r}+3C_r[g]\ge
\tfrac12{\cal E}_{C_r}\). Using this for \(\xi=2\), and
the trivial bound \({\cal E}_{C_r}\ge0\) for \(\xi=-1\), gives
\[
 \begin{split}
 \mathcal H_\xi(g)&\ge
    \frac1{2r}{\cal E}_{P_z+r C_r}(g)-\frac{h^2}{r}\|g\|^2,\\
 \frac{h^2}{r}p_r+(1-r)c_r &\le h^2/r .
 \end{split}                                                     \tag{RC10}
\]

### Recovering the quadratic Hermite direction

Set \(N=P_z+P_{-z}\), \(D_o=P_z-P_{-z}\), and \(B=D_o+2rC_r\),
so that \(2(P_z+rC_r)=N+B\).
Use \(e_2(s)=(s^2-1)/\sqrt2\) and \(m_2=\langle e_2,g\rangle_\mu\).
The even extension to the line gives, by
[the Hermite calculation S30–S31](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem),
\[
 {\cal E}_N(g)\ge H^2 m_2^2+(1-z^4)(\|g\|^2-m_2^2).
\]
The first term alone loses a factor near the lower end of the
gap. The second kernel \(B\) pays for precisely that direction.
Define
\[
 I=\tfrac12\iint\frac{N(s,w)^2}{B(s,w)}
                   (e_2(s)-e_2(w))^2\,ds\,dw .
\]
Since \((I_{\rm op}-N)e_2=H^2 e_2\) in operator notation with
the row measure \(\mu\), Cauchy–Schwarz in the difference
form gives \(H^4 m_2^2\le I{\cal E}_B(g)\). We show
\[
                              I<4H^2 .                           \tag{RC11}
\]

In \(N^2=D_o^2+4P_zP_{-z}\), the first contribution is at most
\({\cal E}_N(e_2)=H^2\), since \(B\ge D_o\) pointwise.
Put \(s=Hx,\ w=Hy,\ q=(x^2+y^2)/2,\ b=xy\), and \(m_0=1+2z\).
The other contribution equals
\[
 \frac{H^5}{\pi}\iint_{x,y>0}
   \frac{(x^2-y^2)^2 e^{-q}}
   {2\sinh(zb)+4r^2\exp(-m_0q-2r^3 b)}\,dx\,dy .
\]
Indeed \(H/h=2r\). On each half of the quadrant the Jacobian
of \((q,b)\) has absolute value \(|x^2-y^2|\le2q\).
Thus the last expression is bounded by \(4H^5/\pi\) times
\[
 J=\int_0^\infty q e^{-q}\int_0^q
 \frac{db\,dq}{2\sinh(zb)+4r^2\exp(-m_0q-2r^3 b)} .
\]
For \(b\le b_0=.3\), replace the denominator by the lower
bound \(2zb+4r^2\exp(-m_0q-2r^3b_0)\), integrating up to
\(b_0\) even if \(q<b_0\). Above \(b_0\) keep just the
hyperbolic sine and extend to infinity. With
\(c=zb_0\exp(2r^3 b_0)/(2r^2)\), this gives
\[
 J\le\frac{2m_0+\log(c+(1+m_0)^{-2})-\log\tanh(zb_0/2)}{2z}.
\]
Here the first integral contributes
\(\log(1+c\exp(m_0q))/(2z)\). Subtract \(m_0q\) inside the
logarithmic expression and use Jensen with law \(qe^{-q}\,dq\).
Since \(z\ge .616\), \(c\le .15\exp(.6)\),
\((1+m_0)^{-2}<.096\) and \(\tanh(zb_0/2)>.092\), we have
\(J<4.76\) and \(1+4H^3J/\pi<4\). This proves (RC11).

Consequently \({\cal E}_B(g)\ge H^2m_2^2/4\). As
\(1+z^2>5/4\), the two kernels together give
\({\cal E}_{P_z+r C_r}(g)\ge5H^2\|g\|^2/8\).
Finally \((5/8-1/(1+z))H^2/(2r)>.009h^2\), using
\(H^2=4r^2h^2\) and \(z\ge .616\). Apply (RC10) to obtain
(RC9).

## Arbitrary measurable changes

We give details of the passage to the rays since the kernel
in (RC3) has discontinuities and (RC6) rules out an argument
using the uncorrected first variation. The underlying normal
projection method is that of [measurable local growth](GAUSSIAN_SIMPLEX_DIMENSION_FREE_LOCAL_GROWTH.md#normal-flux-with-a-fixed-active-cutoff).

Suppose (RC1) fails on a sequence whose distance to the simplex
orbit tends to zero. Pass to a subsequence of rates converging
to \(r\in[.899,r_*]\). With an initial closest labeled frame,
rotate the reference through a further angle \(\omega=o(1)\)
to achieve
\[
                        \int c(T(x),A(x))\,d\gamma_2(x)=0 .
\]
Indeed the left side is continuous in the rotation. Replacing
\(A\) there by the initial reference gives \(-3\omega/(2\pi)\)
for \(|\omega|<2\pi/3\), with error at most twice the initial
distance. Hence a root exists tending to zero. Keep the new
reference fixed by changing coordinates. For the tag \(i\to i+1\)
let \(m_i\) be the indicator of transfers in this direction
minus that of transfers in the opposite direction. Then
\[
        e=\sum_i d_i m_i,\qquad
        m=\sum_i |m_i|,\qquad \int m_i\,d\gamma_2=0\quad\text{for all }i.
\]
Balance makes the three signed masses equal and the rotation
makes their sum zero.

Write \(\epsilon=\sqrt L\to0\), suppressing sequence indices.
We may take \(\epsilon>0\). Denote by \((s,u)\) the tangent
and normal coordinates on each tag's full line.
The score bound of CY6 gives \(l\ge c_0\min(|u|,1)\)
on each transfer with a fixed \(c_0>0\). Define the projected
heights
\[
       g_i(s)=\epsilon^{-1}\int_{\mathbb R}
                         m_i(s,u)e^{-u^2/2}\,du .
\]
They are bounded in \(L^2(\phi(s)ds)\). For \(|u|\le1\) use the
fact that a density bounded by one on a half-line with mass
\(b\) has first moment at least \(b^2/2\). This follows by
comparison with \([0,b]\). The two transfer directions are
on opposite sides, so the squared signed integral is bounded
by the sum of their squared masses. For \(|u|>1\) use the
finite Gaussian integral and the bound on \(l\).
The same boundedness holds for absolute projections, with
an extra factor two on squared norms.

In fact for \(w(x)=\exp(\alpha |x|^2)\),
\(\alpha=r_* /(2(1+r_*))<1/4\), we have
\[
       \int wm\,d\gamma_2=O(\epsilon),\qquad
       \lim_{K\to\infty}\limsup_{\epsilon\to0}
       \epsilon^{-1}\int_{|x|>K}wm\,d\gamma_2=0.                \tag{RC12}
\]
On \(|u|\le1\) use the projection bounds and Cauchy–Schwarz
in \(s\). On any \(|u|\ge\delta>0\), the transferred mass
is \(O_\delta(\epsilon^2)\) so its weighted mass is
\(o_\delta(\epsilon)\) by integrability of \(w^2\) and absolute
continuity. On \(|s|\le\delta,\ |u|\le1\) the weighted mass is
\(O(\sqrt\delta\,\epsilon)\). Away from this short interval,
negative \(s\) requires a normal distance bounded away from
zero for an incident label to win in \(T\).

Pass to weak limits \(g_i\rightharpoonup G_i\). They are
supported on \(s\ge0\), with zero \(\mu\)-mean. The signed
measures \(m_i\,d\gamma_2/\epsilon\) converge weakly to
\(G_i\,d\nu\) on their rays by normal concentration.
All kernels in (RC3) are bounded by a constant depending on
the band times \(w(x)w(y)\), by \(2x\cdot y\le|x|^2+|y|^2\).
Consequently the quadratic integral in (RC3), divided by
\(\epsilon^2\), converges to
\[
 \frac{\phi(0)^2}{2h}\left[
    -\sum_i\frac{P_z[G_i]}{2r}
    +\sum_{i\ne j}\iint C_r(s,w')G_i(s)G_j(w')\,ds\,dw'\right].
                                                                    \tag{RC13}
\]
Indeed cut first to compact positive ray intervals with small
normal thickness, using (RC12) to bound the discarded terms.
On distinct tags the signs are constant in sufficiently thin
tubes on these intervals, and on equal tags their coefficients
vanish. Approximation by finite sums of products of continuous
tests now gives the limit. The restrictions to intervals
can equivalently use continuous cutoffs.

For the linear term in the corrected comparison use
\[
        E=\{x:f(x,A(x))<l(x,A(x))/20\}.
\]
It is supported on changes. By (RC8), \(2a/a_0>.06\), so
each compact positive ray interval has a tube free of \(E\)
for transfers on that tag, uniformly on the band. Hence
\(\int_E w\,d\gamma_2=o(\epsilon)\) by the same cutoff
estimates. In (RC7) the cost \(\int_E v\,d\gamma_2\) is
\(o(\epsilon^2)\) by (RC12). The remaining linear integrand
\[
                f(x,A(x))+1_E o(x,A(x))
\]
is at least \(l/20\) everywhere by (RC4). Subtract \(b L\)
with \(b=(1-r_*^2)/500\). The residual integrand is nonnegative.
On any compact positive ray interval use (RC8) in a thin tube,
apply the one-sided first-moment bound to each normal slice
and pass by weak lower semicontinuity. This gives
\[
 \liminf_{\epsilon\to0}\frac{\int (f+1_E o-b l)\,d\gamma_2}{\epsilon^2}
       \ \ge\ \frac{\phi(0)^2}{2h}\sum_i
                     \int(a-b a_0/2)G_i^2\,d\mu .               \tag{RC14}
\]
Explicitly, on a sufficiently thin tube the coefficient of
\(|u|\) is bounded below by
\((2\phi(0)/h)(a-b a_0/2-\delta)\) for any prescribed
\(\delta>0\), with coefficients at the limiting rate.
The integral of \(|u|\) against the transferred normal density
\(e^{-u^2/2}\) in that tube dominates half the square of the
signed normal mass. Its normalized signed projection has the
same weak limit by (RC12). Take disjoint tubes on the three
compact intervals, then send \(\delta\) to zero and exhaust
the positive rays.

Adding (RC13) and (RC14) gives a nonnegative lower limit
for \({\cal B}/L-b\) by (RC9) and \(b a_0/2\le .002h^2\).
This contradicts failure of (RC1) and proves the theorem.
The argument uses planar compactness of the projections.
For the unrestricted conjecture only actual maximizers need
be reduced to the plane.

## What remains

The task outside the neighborhood is to prove that (RC3)
with the correction (RC7) is nonnegative for a suitable
alignment at every remaining worst witness, or to supply a
different comparison there. The obstacle in (RC6) has been
removed even for measurable competitors approaching the
orbit. For competitors at positive distance the correction
can be consumed by overlaps. No argument here controls those
overlaps together with the full interaction in (RC3) at that
distance.

The [scalar checker](check_three_cell_return_comparison.py)
uses directed Arb bounds for the endpoints of the analytic
estimates and exact enumeration for the three-position
ordering and overlap accounting. The functional inequalities,
normal projection and compactness argument are analytic.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_return_comparison.py
```
