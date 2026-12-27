# An explicit polynomial neighborhood throughout the upper three-cell interval

For an ordinary measurable balanced planar three-cell partition \(A\), put
\[
 .9335\le r<1,\quad h=\sqrt{1-r^2},\qquad
 L=\min_T L_T(A),\qquad
 L_T(B)=\langle 1_T-1_B,T_r1_T\rangle_{\gamma_2}.
\]
The minimum runs over labeled regular tripods centered at zero.
It exists by compactness. This is the integrated score regret of
using the labels of \(B\) against the reference scores. It is
nonnegative, vanishing only for \(B=T\) up to null sets.

**Local comparison.** With \(S_r\) denoting Gaussian agreement,
\[
 L\le 10^{-130}h^{22}\quad\Longrightarrow\quad
 S_r(T)-S_r(A)\ \ge\ 10^{-80}h^{20} L^{10/9}.                 \tag{1}
\]
In particular Gaussian disagreement from some tripod at most
\(10^{-130}h^{22}\) suffices. No condition on circular widths,
angular order, the number of components, or winner scores is needed.
There is also a test requiring **only widths**. If \(P(R)\)
is the vector of circular fractions, then
\[
 \int_0^\infty \min(1,R/h)|P(R)-\mathbf1/3|^2
                      R e^{-R^2/2}dR\le10^{-190} h^{34}
\]
suffices for strict comparison unless \(A\) is a regular tripod.
The angular placement can be arbitrary on every circle. The radii
of both neighborhoods are conservative. General entry remains open.

The key is to center on the **unadjusted** smoothed probabilities,
then calculate the cost of returning to the balanced frame. The
first-order term from the displaced mass more than pays for translating
the reference tripod. This removes a translation obstruction to
independent angular alignment. A separate global estimate (6) controls
angular fragmentation and twisting by the width energy of any competitive
profile. The two estimates have different powers of the same error.
That difference gives (1).

The [local winner theorem](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md)
uses the interface form and compactness. Here we use
[OWC1–OWC3](THREE_CELL_ORIGIN_WIDTH.md) directly on measurable
partitions. Its circular rearrangement input also appears in
[Heilman, Appendix A, Corollary A.3](https://arxiv.org/pdf/2608.00333v1).
Theorem A.1 there concerns \(0<r\le2/5\). No extension of its
final correlation bound is used.

## PN1. A weighted radial gap

Use the physical Gaussian radial law \(d\mu=R e^{-R^2/2}dR\),
scaled radii \(x=R/h,\ y=S/h\), \(a=rxy\), and the correlated
radial law \(\omega\) of OWC1, with both marginals \(\mu\).
In particular conditionally on \(x\), \(y=|(rx+U,V)|\) for
independent standard normals \(U,V\). Write
\[
 \chi=\min(1,x),\qquad
 \mathcal D(f)=\iint \min(1,a)|f(x)-f(y)|^2\,d\omega .
\]
For a bounded vector function there is a constant \(c\) such that
\[
 \int\chi|f-c|^2d\mu\le 30 h^{-4}\mathcal D(f).                \tag{2}
\]
If \(\int f\,d\mu=0\) one may take \(c=0\) with constant 120.

Indeed take \(c\) to be the mean conditional on \(x\ge t=h/2\),
and extend \(f-c\) by zero below \(t\). This extension has mean
zero, and its radial Hermite expansion starts at degree at least
two by evenness. Thus the unweighted pair difference integral is
at least \(2h^2\) times its squared norm. The conditional probability
of \(y<t\) is at most \(t^2/2\) by the planar normal density.
The two crossing terms therefore cost at most \(t^2\) times
that squared norm. On the retained square the weight is at least
\(rt^2\), so the squared norm is at most \(3h^{-4}\mathcal D(f)\).
For \(x<t\) average
\(|f(x)-c|^2\le2|f(x)-f(y)|^2+2|f(y)-c|^2\)
over \(y\ge t\), where the weight is at least \(rt x\).
The resulting constant is at most
\(3+(4h^3/r+6)/(1-h^2/8)<20\), giving (2).
For mean zero use \(\int1/\chi\,d\mu\le1+h^2\)
and Cauchy–Schwarz to bound \(|c|^2\) by \(1+h^2\) times the
left side of (2). The squared triangle bound costs
at most \(20(2+2(1+h^2))<120\).

## PN2. Angular self comparison at all concentrations

Use turns on the probability circle. Put \(k_a=e^{a\cos(2\pi t)}/I_0(a)\).
For an indicator \(f\) of mass \(p\in[1/6,2/3]\), let \(I\) be
an arc of mass \(p\), \(u=\int e^{2\pi i t}f(t)dt\),
\(s(p)=\sin(\pi p)/\pi\). Then
\[
 V_a(f)=\langle 1_I,k_a*1_I\rangle-\langle f,k_a*f\rangle
 \ \ge\ 10^{-24}\frac{\min(a,1)}{1+a}(s(p)-|u|).              \tag{3}
\]
For all other masses retain \(V_a\ge0\). For \(a\le1\) split
off \(a e^{-a}(1+\cos(2\pi t))/I_0(a)\) as in
[GAC2](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md). The deficit
in this term is its coefficient times \(s(p)^2-|u|^2\).

For \(a\ge1\) use the smaller kernel \(K=e^{a(\cos(2\pi t)-1)}\),
a scalar multiple of \(k_a\). Suppose its self deficit is below
\(10^{-24}/a\), since otherwise we are done. Let \(b=10^{-5}/\sqrt a\).
The [two box lengths and coarea argument](THREE_CELL_ANGULAR_BOX_CUT_RIGIDITY.md#coarea-makes-a-single-arc-then-orders-the-arcs)
applies to this single set. For clarity write \(D(v)\) for its
self deficit with kernel \(1_{\{|t|\le v\}}\), nonnegative by
[circular rearrangement, Theorem 1.1](https://arxiv.org/abs/1808.08368).
The layer density \(-K'(v)\) is at least
\(8\pi a v e^{-8\pi^2ab^2}\) on \([b/2,2b]\). Consequently
\[
 b^{-1}\int_b^{2b}[D(v)+4D(v/2)]dv
 \le \frac{17\cdot10^{-24}}{8\pi a^2 b^2 e^{-8\pi^2ab^2}}
 < b^2/16 .
\]
For the selected \(v\), the two deficits are at most \(v^2/16\)
and \((v/2)^2/16\). As in the cited proof, one can smooth at
a length in \([3v/4,v]\) with variation at most \(16/7\) and
mean absolute error at most \(17v/24\). Thresholding between
\(1/5\) and \(4/5\) gives a nontrivial interval by coarea.
Restoring mass yields an arc within \(85v/12\le15b\) in
\(L^1\). These steps use only the two self deficits.

Center this arc at zero. Shift its center by at most \(15b\)
so that \(e=f-1_I\) has zero integral on each of the **original**
two semicircles \([0,1/2],[-1/2,0]\). The arc's mass on the first
semicircle changes at unit speed over this range. Now \(\|e\|_1\le45b\).
For \(t\) in either semicircle write \(d(t)\) for its distance
to the shifted endpoint in that semicircle. The potential
\(K*1_I\) decreases with distance from the arc center up to
the antipode. Its slope in absolute value within \(.01/\sqrt a\)
of each endpoint is at least \(.25\). Indeed the near kernel
is at least \(e^{-2\pi^2(.01)^2}\), and the other kernel is at
most \(\exp(\cos(2\pi(1/6-.01))-1)\). The original semicircle
cuts stay farther than \(.01/\sqrt a\) from both endpoints.
Thus, subtracting the common endpoint value,
\[
 -2\langle e,K*1_I\rangle\ge .005\int |e|\min(d,1/\sqrt a).
\]
In \(K*e\) subtract the kernel value at the respective endpoint
in each semicircle. Since \(\|K'\|_\infty\le4\sqrt a\) and
\(0<K\le1\),
\[
 |\langle e,K*e\rangle|
 \le4\sqrt a\,\|e\|_1\int |e|\min(d,1/\sqrt a).
\]
The coefficient is at most .0018. Finally
\(s(p)-|u|\le2\pi\int|e|d\) by the same subtraction in the
first harmonic. Since \(d\le1\), this proves (3).

## PN3. Widths control the entire assignment

For any ordinary balanced \(A\), let \(z(x)\) be its width vector
minus \(\mathbf1/3\), \(u_i(x)\) its angular first moments as planar
vectors, and define
\[
 Z=\int\chi |z|^2d\mu,\qquad D=(S_r(T)-S_r(A))_+ .
\]
Use the angular kernel \(k_a\) at each pair of radii. Its nonconstant
harmonics are positive semidefinite by the exponential series.
Polarize the pairing in those harmonics into the average of the
two self pairings minus half the squared difference. For each
self pairing the excess over a tripod after removing the constant
harmonic is at most
\[
 6\min(1,a)|z(x)|^2-\sum_i V_a(1_{A_i(x)}).
\]
Indeed the centered-arc excess before removing that harmonic is
at most \(P_0^*|z|^2/I_0(a)\) by [SP2](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)
and OWC1 (3). For \(a\le1\) use
\(e^a-1\le 2a\) since \(I_0\ge1\). For \(a\ge1\) the triangular
average \(R_a(-2/3)\) has density at most 3 on \([0,1]\)
in the angle divided by \(\pi\), and \(R_a(1/3)\le1\).

The remaining constant cross term integrates to at most \(2Z\)
by \(2|z_x||z_y|\le\chi_x|z_x|^2/\chi_y+\chi_y|z_y|^2/\chi_x\)
and \(\mathbb E[1/\chi_y\mid x]\le2\) by the planar density bound.
Also \(\mathbb E[\min(1,a)\mid x]\le3\chi_x\).
The first harmonic in the subtracted half difference contributes
\(I_1(a)|u(x)-u(y)|^2/I_0(a)\), summed over the three vectors.
This ratio is at least \(.1\min(1,a)\) by the series for \(a\le1\)
and monotonicity thereafter (differentiate the tilted cosine mean).
Consequently
\[
 \iint\sum_i V_a(1_{A_i(x)})d\omega + .1\mathcal D(u)
                   \le D+20 Z .                              \tag{4}
\]

Put \(\lambda=\chi/(1+x^2)\). With conditional probability at
least .1, \((1+x)/2\le y\le3(1+x)\), by taking \(U\in[.5,1.5]\)
and \(|V|\le1\) in PN1. Here \(\min(1,a)/(1+a)\ge .05\lambda\).
Outside the width range in (3) some \(|z_i|\ge1/6\).
Hence (2)–(4) give constant vectors \(c_i\) with
\[
 B:=\int\lambda\left(|z|^2+\sum_i(s(P_i)-|u_i|)
                            +|u-c|^2\right)d\mu
                 \le 10^{29}h^{-4}(D+Z),                    \tag{5}
\]
where \(P_i=z_i+1/3\).

To fit one orientation, take a radius where the parentheses are
at most \(2B/\int\lambda\,d\mu\). At this radius the three vectors
sum to zero and their squared length errors from
\(s_*=s(1/3)>.27\), meaning \(\sum_i(|u_i|-s_*)^2\),
are at most twice the parentheses. There are unit vectors \(a_i\)
spaced by \(120\) degrees with
\(\sum_i|u_i-s_*a_i|^2\le 10^4\sum_i(|u_i|-s_*)^2\).
Indeed the row Gram of the three vectors is determined by their
lengths via \(2u_i\cdot u_j=|u_k|^2-|u_i|^2-|u_j|^2\).
Its Frobenius distance from the target Gram is at most 6 times
the Euclidean length error. On the zero-sum plane the target
Gram is \(3s_*^2/2\) times the identity. Align singular vectors
by an orthogonal fit and use
\(|t-\sqrt c|\le|t^2-c|/\sqrt c\) for nonnegative singular
values. Applying the triangle inequality through \(c_i\) gives
\(\int\lambda\sum_i|u_i-s_*a_i|^2d\mu\le 2\cdot10^5 B\).

The linear angular regret \(g=\sum_i(s_*-a_i\cdot u_i)\)
is nonnegative by the tripod winner rule for linear scores.
The squared-distance identity and Taylor expansion of
\(s(p)^2\) about \(1/3\), with linear terms summing to zero,
give \(\int\lambda g\,d\mu\le10^6B\). Here
\(|(s^2)''|\le2\) and \(s(p)^2-|u_i|^2\le2(s(p)-|u_i|)\).
The Gaussian score contrast on an \(i\)-to-\(j\) transfer
is at most \(x(a_i-a_j)\cdot\theta\) at unit direction \(\theta\),
by reflection and the Gaussian derivative bound in PN5.
Thus \(L\le\int xg\,d\mu\). Since \(0\le g\le2\) and
\(x/\lambda^{.9}\le 2 h^{-2.8}(1+R^3)\), Hölder gives the
global estimate
\[
                  L\le 10^{40} h^{-8}(D+Z)^{.9}.             \tag{6}
\]
For example \(\|1+R^3\|_{10}\le1+(2^{15}15!)^{1/10}<60\).
No smallness or stationarity entered (2)–(6).

## PN4. Recovering a radial difference term and removing the width floors

For a partition \(B\), now possibly unbalanced, write
\[
 \eta_B=\mathbb E[1_B(hZ_0)]-\mathbf1/3,\quad
 d\nu=x e^{-x^2/2}dx,\qquad J_B=\int x|z_B|^2d\nu
\]
with \(Z_0\) a planar standard normal. When \(B\) meets the
width floors of [OWC1 (1)](THREE_CELL_ORIGIN_WIDTH.md),
the proof there gives
\[
 S_r(B)-S_r(T)
 \le h^2(|\eta_B|^2-.04rJ_B)-10^{-9}\mathcal D(z_B).          \tag{7}
\]
Here is the extra reserve. In the notation of OWC1–OWC3
let \(d=|z_B(x)-z_B(y)|\). Off the special far pairs
\(\mathcal F,\mathcal L\), the difference charge \(N\) exceeds
\(M_jd^2/(4I_0)\) by at least \(10^{-9}\min(1,a)d^2\).
Indeed the three Jensen exponents at difference limits \(1,5/6,1/2\)
exceed \(.4,.54,.68\) respectively by at least .004. For
\(a\le20\) the reserve is at least \(.001a e^{-.6a}d^2\).
For \(a\ge20\) the [CWF1 negative bound](THREE_CELL_CLIPPED_WIDTH_FLOW.md)
gives the unnormalized Taylor factor at least
\(.29 e^a/\sqrt a\), using \(d\le2\). Use
\(I_0(a)\le e^a/\sqrt a\) by the quadratic upper bound
\(1-2\theta^2/\pi^2\) for the cosine on \([-\pi,\pi]\).
On \(\mathcal F\) the same reserve fits even in \(.10N\)
after subtracting the model since \(a>1100\).
On \(\mathcal L\) the bound \(H-N-Q\le3\) in OWC3 has
allowance 4 in its tail calculation. This leaves the entire
[AWC3–AWC4 drift argument](THREE_CELL_ANNULAR_WIDTH.md#awc3-arbitrary-far-widths)
unchanged. This proves (7).

Fix a reference tripod \(T\), let \(F=\{B\ne T\}\), and assume
\[
                         \gamma_2(F)\le 10^{-60}h^2.         \tag{8}
\]
Replace \(B\) by \(T\) on every circle failing a floor, obtaining
\(B'\). Let \(\Delta=\gamma_2(B\ne B')\). The changed circles
are in \(h\le R<16\) with disagreement fraction at least \(2/15\).
By the pointwise radial argument in
[RDC1 (2)](THREE_CELL_RADIAL_DEFECT.md), the linear cost
\(2(L_T(B)-L_T(B'))\) is at least \(.04\Delta\).
For any partition \(B\), \(e=1_B-1_T\) satisfies
\[
 S_r(B)-S_r(T)=-2L_T(B)+Q(e),\qquad Q(e)=\langle e,T_r e\rangle .
\]
The change of \(Q\) is at most \(4\int_{\{B\ne B'\}}T_r1_F\,d\gamma_2\).
The conditional density relative to \(\gamma_2\) at observation
radius \(R\) is at most \(e^{R^2/2}/h^2\) by completing the square.
Thus (8) bounds the change by \(.001\Delta\).
Also \(|\eta_B-\eta_{B'}|\le\sqrt2\Delta/h^2\).
Using \(\Delta\le10^{-60}h^2\) in (7) gives
\[
 S_r(B)-S_r(T)\le
 2h^2|\eta_B|^2-.037h^2 J_{B'}-.038\Delta
                      -10^{-9}\mathcal D(z_{B'}).             \tag{9}
\]
Only the estimate is made on \(B'\). In particular no balance
at the modified widths is needed.

Apply this first at the original \(B=A\) if (8) holds. We have
\(\int |z_A-z_{A'}|^2d\mu\le2\Delta\), so
\(\mathcal D(z_A)\le2\mathcal D(z_{A'})+16\Delta\).
By balance and (2),
\[
                  Z\le10^{12}h^{-4}(D+h^2|\eta_A|^2).         \tag{10}
\]
The origin term in (10) is the only one still to estimate.

## PN5. Returning from a displaced center using balance

Take \(T\) attaining \(L\) and assume \(0<L\le10^{-130}h^{22}\).
By RDC1, if \(w\) is the angular fraction of \(A\ne T\),
\(\int\chi w^2d\mu\le L/.15\). Thus
\(\gamma_2(A\ne T)\le4\sqrt L\) and
\[
 |\eta_A|\le6\sqrt L/h .
\]
For the latter use \(d\nu/d\mu=h^{-2}e^{-r^2x^2/2}\),
\(|z_A|\le\sqrt2w\), and
\(\int e^{-r^2x^2}\chi^{-1}d\mu\le2h^2\).

**Choosing the center.** There is a vector \(q\) with
\(u=|q|\le30\sqrt L\) such that \(B(x)=A(q+x)\) has
\(\eta_B=0\). To see this, consider the centered probability
vector \(F(v)=\mathbb E[1_A(h(v+Z_0))]-\mathbf1/3\).
For \(T\) its derivative at zero has rows
\((\sqrt3/2)\phi(0)a_i\), with \(a_i\) the unit sector axes
and \(\phi\) the standard normal density. Both singular values
exceed .42 on the active planes. The change in derivative at
zero for \(A\) is at most
\(\sqrt{2\Pr[A(hZ_0)\ne T(hZ_0)]}\) by Cauchy–Schwarz,
and this probability is at most \(4\sqrt L/h^2\).
All mixed unit second derivatives have vector norm at most
\(\sqrt2\) by differentiating the Gaussian. Hence on
\(|v|\le30\sqrt L/h\) the derivative differs from the tripod
matrix \(M\) by less than .01. The map \(v-M^{-1}F(v)\)
contracts this closed ball into itself. Take \(q=hv\) at
its fixed point. We also have \(h|\eta_A|\le u\) by the
unit first derivative bound.

**Translation terms.** Put \(b=(1-r)/h=h/(1+r)\),
\(U(t)=\mathbb E[1_T(t+Z_0)]\), and \(e=1_B-1_T\).
Use \(d\gamma_q(x)=e^{-q\cdot x-u^2/2}d\gamma_2(x)\),
\(L_B=L_T(B)\), and let \(L_q\) denote the same integral as
\(L_B\) with \(\gamma_q\) in place of \(\gamma_2\).
Under translation back, \(A(x)=B(x-q)\). Consequently
\[
\begin{split}
 S_r(A)-S_r(T)={}& S_r(B)-S_r(T)+ S_r(T(\cdot-q))-S_r(T)\\
 &+2(L_B-L_q)+Q(e(\cdot-q))-Q(e)\\
 &+2\int e(x)\cdot[U(rx/h-bq)-U(rx/h)]d\gamma_q(x).
\end{split}                                                  \tag{11}
\]
This follows by expanding the two squares around the respective
reference tripods.

Here are useful bounds on the second line. One has
\(\gamma_2(B\ne T),\gamma_q(B\ne T)\le100\sqrt L\),
using the original disagreement, the Gaussian shift cost at
most \(u\) and the probability of crossing one of three lines
at most \(3\phi(0)u\). In particular (8) holds for both frames.
Also \(L_B\le6000 L/h\). Indeed the original regret integrated
at the shifted Gaussian costs at most \(L+2u\sqrt L\) by
Cauchy–Schwarz, since the norm of the density change is
\((e^{u^2}-1)^{1/2}\le2u\). Holding the two labels fixed
changes their score contrast by at most \(u/h\), on shifted
disagreement of mass at most \(4\sqrt L+u\).
Changing the reference label across the three lines costs
another \(3\phi(0)u^2/h\), since that contrast vanishes at
the crossing. The unit derivative bound for a scalar contrast
follows by integrating the standard normal derivative against
a function bounded by one.

By (9) in the centered frame \(Q(e)\le2L_B\).
For a measurable \(0\le f\le2\) of Gaussian mean \(m\),
translation of the Gaussian by \(v\), \(|v|\le.01\), changes
the integral by at most \(30|v|m^{.98}\). Indeed integrate
the density derivative along the segment, using Hölder with
exponents 50 and \(50/49\). The normal derivative factor
has \(L^{100}\) norm at most 11, and the density ratio has
\(L^{100}\) norm at most \(e^{99|v|^2/2}\).
Apply this to the regret and to \(|T_{\sqrt r}e|^2\),
whose mean is \(Q(e)\) and whose Gaussian shift is \(-q/\sqrt r\).
Thus the absolute cost of the second line of (11) is at most
\(200u L_B^{.98}\), and \(L_q\le 2 L_B^{.98}\).

**The signed linear term.** Put \(\phi_0=\phi(0)\),
let \(\Phi\) be the normal distribution function, and write
\(Wv=\sum_i a_iv_i/\sqrt3\). It takes a label difference
to the corresponding unit normal and has operator norm \(1/\sqrt2\).
For an \(i\)-to-\(j\) transfer use normal coordinate \(w\ge0\)
pointing into \(i\) and tangential coordinate \(t\ge-w/\sqrt3\)
along their ray, at the point \(rx/h\). The contrast of \(U\) is
\[
 G(w,t)=\int_0^\infty[\phi(z-w)-\phi(z+w)]\Phi(t+z/\sqrt3)\,dz .
\]
As in RDC1, \(G\ge .34\min(w,1)\). On the ray its gradient is
\(2\phi_0 H(t)n_{ij}\), where
\[
 H(t)=\int_0^\infty z e^{-z^2/2}\Phi(t+z/\sqrt3)\,dz,\qquad
 0\le1-H(t)\le\tfrac14e^{-t^2/2}\quad(t\ge0).
\]
Indeed \(H(0)=3/4\) by integration by parts and the tail bound
follows by translating the normal density. Replacing the gradient
at \((w,t)\) by the ray gradient at the same radius costs at
most \(12G\). For \(w\le1\) the distance moved is at most
\(2w\) and the contrast Hessian norm is at most \(\sqrt2\).
For \(w\ge1\) use the unit gradient bound on both terms.

In the last line of (11), the constant part of this replacement
is therefore
\[
             -4\phi_0 b\,q\cdot W\int e\,d\gamma_q .           \tag{12}
\]
The absolute Taylor and gradient errors are bounded by
\(\sqrt2 b^2u^2\gamma_q(B\ne T)+24bu L_q\).
The remaining \(1-H\) correction in absolute value is at most
\[
 4\phi_0 bu\left[
  2u\sqrt{\gamma_2(B\ne T)}+\tfrac14\Delta+
 \frac{h^2}{4\sqrt2}(\pi/2)^{1/4}\sqrt{J_{B'}}\right].         \tag{13}
\]
First remove the density shift by Cauchy–Schwarz and then
the bad circles of PN4. In the remaining radial integral
use \(1-H(rR/h)\le e^{-r^2x^2/2}/4\), the norm of \(W\),
and \(\int d\nu/x=\sqrt{\pi/2}\). The last summand in
(13), including its prefactor, is at most
\(.02h^2J_{B'}+.033bu^2\) by Young's inequality, since
\(h<.36,\ b<.187\). The middle one costs less than \(.008\Delta\).

**Cancellation by balance.** Use \(n_{ij}=(a_i-a_j)/\sqrt3\)
and write \(l_{ij}(\tau)\) for the Gaussian line integral
along the \(ij\) ray translated by \(\tau q\). Then
\[
 q\cdot W\int e\,d\gamma_q =
 \int_0^1\sum_{i<j}(q\cdot n_{ij})^2 l_{ij}(\tau)d\tau .
\]
In fact the integral of \(1_B\) here is exactly \(\mathbf1/3\)
by the original balance. The displayed identity follows by
differentiating translated sector masses. For stability the
same differentiation has a factor two and the score contrast
on that translated ray. Its absolute value is at most
\(2\phi_0 \tau b|q\cdot n_{ij}|\) by the integral for \(G\),
dropping the distribution function factor. These differentiations
follow also by moving boundary strips, since the vertex has
zero line measure and the kernel has smooth Gaussian marginals.
Therefore the reference stability gain in (11) plus (12) is at most
\[
 -4\phi_0 b\int_0^1(1-\tau)\sum_{i<j}
           (q\cdot n_{ij})^2 l_{ij}(\tau)d\tau
                       \le -.21bu^2 .                        \tag{14}
\]
Here \(l_{ij}\ge\phi_0 e^{-u^2/2}\Phi(-u)\), \(u\le.1\)
and the three squared projections sum to \(3u^2/2\).

Combining (9) for \(B\) with (11)–(14), using the small mass
bounds above and discarding the remaining negative terms, gives
\[
 S_r(A)-S_r(T)\le -.1bu^2+10^7 u L^{.98}/h .                 \tag{15}
\]
This step is where the displaced center matters. The mass
correction has a definite sign independently of winner prices.

## PN6. Closing the local comparison

Since \(b\ge h/2\), (15) and Young's inequality imply
\[
 h^2|\eta_A|^2\le u^2
       \le 40D/h+4\cdot10^{16}L^{1.96}/h^4 .
\]
Equations (10) and (6) now yield
\[
 Z\le10^{29}h^{-8}(D+L^{1.96}),\qquad
 L\le 10^{67}h^{-16}(D+L^{1.96})^{.9}.
\]
Thus \(D+L^{1.96}\ge10^{-75} h^{18}L^{10/9}\).
Under the hypothesis of (1), \(L^{1.96-10/9}\le
10^{-100}h^{18}\). Hence \(D>0\) for \(L>0\) and (1)
follows. When \(L=0\) the reference is attained.
For the width-only test take \(D=0\) in (6). The stated
width threshold gives \(L\le10^{-131}h^{22.6}\), bringing
(1) into force. Hence \(L=0\).

For the [local aligned obstruction](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)
this argument works for every fixed bounded centered truncation
and all sufficiently small amplitudes in the consecutive-arc
realization. Indeed its disagreement is bounded by a constant
times the amplitude by moving three endpoints. More generally
there is no prescribed radial direction or restriction on the
physical angular realizations in (1). The sign of the independently aligned
quadratic alone gives no lower bound for the actual agreement.
The argument here applies the aligned bound in a frame with
vanishing origin term and keeps (12) in returning to balance.

The global estimate (6) and the signed identities (11)–(14)
remain available outside the small neighborhood. The proof of
(15) uses the smallness hypothesis, in particular to absorb
the change of angular and quadratic costs in (11) and to pay
for deficient circles using (8). No unrestricted rate extension
follows without controlling these costs or proving entry.

The [scalar checker](check_three_cell_polynomial_neighborhood.py)
uses directed python-flint arithmetic. Run it with assertions
enabled together with the [origin row](check_three_cell_origin_width.py)
and [far drift](check_three_cell_annular_width.py) checks.
The geometric and analytic implications are written proofs.
