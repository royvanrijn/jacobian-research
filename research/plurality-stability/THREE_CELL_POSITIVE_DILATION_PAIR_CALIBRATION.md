# Positive radial pair calibration and exactly balanced conditional competitors

Let \(f=1_A\) be an ordinary balanced planar three-partition, and let \(t=1_T\) be any labeled centered regular simplex. Write \(S_r(f)=\sum_i\langle f_i,T_rf_i\rangle\) and \(G(X,Y)=f(X)\cdot f(Y)\) under the \(r\)-correlated Gaussian pair. At an actual maximizing partition the polynomial in (DC6) is the geometric dilation energy \(\mathcal A_b\). The identity below isolates a nonnegative pair square with large coefficient and calibrates it exactly at \(T\) using angular label tests. An independent conditional radial competitor provides an exact mass-preserving finite test. Neither argument establishes an unconditional interval.

## A completed square for the mixed dilation probe

Set \(a=|X|^2,\ b=|Y|^2,\ c=X\cdot Y,\ d=1-r^2\), and define
\[
 Q(X,Y)=(a-c)^2+(b-c)^2,\quad
 J_r(f)=\mathbb E_r[G(a+b)c],\quad P_r(f)=\mathbb E_r[GQ].
\]
The volume polynomial in (DC6) is exactly
\[
 \frac{2r^2}{d}(a+b)-\frac{3r}{d}c
       +\frac{r}{2(1+r)^2}(a+b)c-\frac{r^2}{2d^2}Q.              \tag{CPQ1}
\]
Indeed \(U=(a+b+2c)/(2(1+r))\), \(V=(a+b-2c)/(2(1-r))\), and \(C^2=(a-b)^2/(4d)\) in (DC6). Expanding the quadratic terms gives
\[
 -\frac{r^2}{2d^2}(a^2+b^2+2c^2)
                  +\frac{r(1+r^2)}{2d^2}(a+b)c.
\]
Completing the square leaves (CPQ1). In particular the large quartic part is a nonnegative pair square with negative coefficient.

For an actual maximizer write \(\Lambda=2\beta\cdot d_{\rm flux}\), where the centered stationary prices are \(\beta\) and \((d_{\rm flux})_i=\int (2-|x|^2)f_i\,d\gamma_2\). The fixed-candidate identities in the one-score version of (DP3) imply
\[
 \mathcal A_b
 =\frac{2r^2}{d} S_r(f)+r(4r^2-3)S'_r(f)
  -\frac{r^2(2r^2-1)}{d}\Lambda
  +\frac{r}{2(1+r)^2}J_r(f)-\frac{r^2}{2d^2}P_r(f).              \tag{CPQ2}
\]
To check the substitution, put \(\mathcal W_r=\mathbb E_r[G(a+b)]\) and \(C_r=\mathbb E_r[G c]\). Then \(\mathcal W_r-2r C_r=d(4S_r-\Lambda)\), and \(\mathcal W_r=4S_r+2rd S'_r-(1+r^2)\Lambda\). Insert these into the first two terms of (CPQ1). At a right contact in \([.90,.91]\), \(r(4r^2-3)>0\) and \(S'_r(f)\le S'_r(t)\). Subtracting the conical reference identity yields
\[
 \mathcal A_b
 \le-\frac{r^2(2r^2-1)}{d}\Lambda
  +\frac{r}{2(1+r)^2}\bigl(J_r(f)-J_r(t)\bigr)
  -\frac{r^2}{2d^2}\bigl(P_r(f)-P_r(t)\bigr).                    \tag{CPQ3}
\]
Thus the only mixed unsigned endpoint moment left in this expression has coefficient \(r/[2(1+r)^2]\). [Dilation probe and entry (DC6)](THREE_CELL_DILATION_CONICAL_ENTRY.md#volume-probe-for-the-dilation-cap) · [Mixed probe (DP3)–(DP5)](THREE_CELL_DILATION_PAIR_MOMENT_OBSTRUCTION.md#an-exact-mixed-probe-for-actual-assignments)

There is also a fixed-assignment derivative form for the isotropic part \(I_r\) of (DP3). For any fixed \(f\), define \(B(q)=\partial_\lambda S_q(\lambda A)|_{\lambda=1}\). Direct differentiation of the joint density gives
\[
 \mathcal W_q=4 S_q+2q(1-q^2)S'_q-(1+q^2)B(q).
\]
Since the polynomial for \(I_q\) is \((qs/2)\partial_q\log M_q-s+(s-2q c)/(1-q^2)\), with \(s=a+b\), one has \(I_q=(q/2)\mathcal W'_q-\mathcal W_q+4S_q-B(q)\). Differentiating the first displayed identity gives
\[
 I_r=(1-r^2)(rS'_r+r^2S''_r)-\frac{r(1+r^2)}2\,B'(r).           \tag{CPQ4}
\]
All derivatives here keep \(A\) fixed. No differentiable family of maximizers is assumed.

## A sharp angular calibration of the positive square

Let \(c_i\) be the unit bisectors of \(T\), and put \(w_i(x)=2c_i\cdot x/|x|\) away from zero. Let \(Q_r\) be the symmetric integral operator with kernel \(Q(x,y)M_r(x,y)\) against Gaussian measure. The scores \(V_i=Q_r f_i\) are nonnegative. At each point of \(T_i\), \(w_i\ge1\) and \(w_j\le1\) for \(j\ne i\). Thus \((1-w_i)(f_i-t_i)\ge0\) for each label almost everywhere, giving
\[
 \begin{split}
 P_r(f)&=\sum_i\left[
       \langle t_i,V_i\rangle+\langle w_i(f_i-t_i),V_i\rangle
                   +\langle (1-w_i)(f_i-t_i),V_i\rangle\right]\\
       &\ge\sum_i
       \big[\langle t_i,V_i\rangle+\langle w_i(f_i-t_i),V_i\rangle\big].
 \end{split}                                                    \tag{CPQ5}
\]
This calibration is exact at \(T\). Denote its right side by
\(\widetilde P_r(f;T)\) and the last sum by \(\mathcal R\). The right
side is a known reference-score test plus a weighted actual pair
feature. Both terms use the same assignment \(f\).

### Retaining the calibration regret

Suppose \(f\) is an actual right-contact maximizer on \([.90,.91]\).
Write \(\tau=S'_r(T)-S'_r(A)\ge0\), \(h^2=d=1-r^2\), and
\[
H_{\rm cal}
=-\frac{r^2(2r^2-1)}d\Lambda
+\frac{r}{2(1+r)^2}\bigl(J_r(f)-J_r(t)\bigr)
-\frac{r^2}{2d^2}\bigl(\widetilde P_r(f;T)-P_r(t)\bigr).
\]
Subtract the conical identity in (CPQ2), retaining the slope term and
\(P_r(f)=\widetilde P_r(f;T)+\mathcal R\), to obtain
\[
H_{\rm cal}
=\mathcal A_b+r(4r^2-3)\tau+\frac{r^2}{2h^4}\mathcal R .
\tag{CPQ9}
\]

Here is a lower bound for the positive row \(V_i\). For fixed \(x\)
write \(p_i(x)=T_r1_{A_i}(x)\) and \(Y=rx+hZ\), where \(Z\) is standard
planar Gaussian. The identity
\[
 Q(x,Y)=\tfrac12|Y-x|^4+\tfrac12(|Y|^2-|x|^2)^2
\]
allows each term to be estimated on the same event \(Y\in A_i\). The
Gaussian mass of a disk of radius \(s\) is at most that of the disk
of radius \(s\) centered at the conditional mean. Indeed the
superlevel sets of the conditional density are disks about the
mean, and intersection with another disk is bounded by the smaller
of the two areas. Thus the conditional mass of
\(\{|Y-x|^2/h^2\le u\}\) is at most \(1-e^{-u/2}\). In addition
\(|Y|^2/h^2\) has density bounded by \(1/2\): an annulus defined by a
squared-radius interval of length \(u\) has area \(\pi h^2u\), and
the planar conditional density is at most \(1/(2\pi h^2)\).
Consequently
\(\Pr(\big||Y|^2-|x|^2\big|/h^2\le u\mid X=x)\le u\).
Integrating the two resulting lower quantiles on the event of mass
\(p_i(x)\) gives
\[
 \frac{V_i(x)}{h^4}\ge
 \Psi(p_i(x)),\qquad
 \Psi(p)=2\int_0^p[-\log(1-v)]^2\,dv+\frac{p^3}6 .
\tag{CPQ10}
\]
For the quantile step, if \(\Pr(B\le u)\le F(u)\) for \(B\ge0\) then
\(\Pr(E,\ B>u)\ge(\Pr(E)-F(u))_+\). Integration against \(2u\,du\)
gives the claimed bound for the squared observable. In particular
\(V_i(x)\ge(2/3)h^4p_i(x)^3\ge h^4/96\) when \(p_i(x)\ge1/4\).

The winning posterior bound in
[the finite-annulus comparison](THREE_CELL_EXTERIOR_FINITE_ANNULUS.md#first-longitudinal-occurrence-in-a-confined-exterior)
follows from the centered price bound and the winner rule. It gives
\(p_i(x)\ge41/150\) almost everywhere on \(A_i\), independently of
exterior confinement. From \(-\log(1-v)\ge v+v^2/2+v^3/3\), we have
\[
 \Psi(41/150)
 \ \ge\ \frac56(41/150)^3+\frac12(41/150)^4+
              \frac{11}{30}(41/150)^5\ >\ \frac1{50}.
\]
Define the incoming angular regret
\(\mathscr C(A,T)=\sum_i\int_{A_i\setminus T_i}(1-w_i)\,d\gamma_2\)
and \(\delta_i=\gamma_2(A_i\setminus T_i)\),
\(\delta=\sum_i\delta_i\). For fixed \(\delta_i\), the integral is
smallest when the angular strip of width \(\pi\delta_i\) immediately
outside each of the two boundaries of \(T_i\) is included at every
radius. This follows by thresholding \(1-w_i=1-2\cos\alpha\),
where \(\alpha\in[\pi/3,\pi]\) is distance in angle from the sector
bisector. The minimum at mass \(s\) is
\[
 I(s)=s-\frac2\pi
      \bigl(\sin(\pi/3+\pi s)-\sin(\pi/3)\bigr).
\]
Since \(0\le\delta_i\le1/3\), \(I(0)=I'(0)=0\) and
\(I''(s)\ge\sqrt3\pi\) on the relevant interval. Hence
\[
 \mathscr C(A,T)\ \ge\ \sum_i I(\delta_i)
 \ \ge\ \frac{\sqrt3\pi}{6}\delta^2
 \ >\ \frac9{10}\delta^2\qquad(\delta>0).
\]
The outgoing terms in the regret are nonnegative, so
\(\mathcal R\ge h^4\mathscr C(A,T)/50\). This verifies in particular
\(\mathcal R\ge h^4\delta^2/128\) and the requested penalty
\(r^2\delta^2/256\). A stronger candidate bound is
\[
 \mathcal A_b+r(4r^2-3)\tau+\frac{9r^2}{1000}\delta^2
 \ \le\
 \mathcal A_b+r(4r^2-3)\tau+\frac{r^2}{100}\mathscr C(A,T)
 \ \le H_{\rm cal}.
\tag{CPQ11}
\]
In particular, at the best alignment the proposed contact test holds in
its stated normalization,
\[
 \mathcal A_b+r(4r^2-3)\tau+\frac{r^2}{256}\delta^2
       \le H_{\rm cal}.
\]
The factor \(h^4\) in the regret cancels the \(h^{-4}\) in (CPQ9).
The stronger penalty in (CPQ11) holds for every labeled centered \(T\).

### Keeping the same categorical orbit across tests

Use the quotient by rotation through \(2\pi/3\) from
[the physical orbit comparison](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md#pa3-full-physical-permutations-fix-the-invariant-component).
On its fundamental wedge take the three reference labels in order,
and let \(\alpha\in[-\pi/3,\pi/3]\) be the signed angle to the wedge
bisector. For a categorical tuple \(o=(o_0,o_1,o_2)\), its incoming
cost is the mean of \(1-w_{o_j}\) at its three points. This cost
is affine in masses assigned to the 27 categorical tuples. It is
at least \((2+2\cos\alpha)/3\) on an all-equal tuple or an
all-distinct tuple of opposite orientation. In either case one
label is correct and the other two have oriented shifts
\(2\pi/3\) and \(-2\pi/3\), so this is in fact their exact cost.
A two-equal tuple has at least one error, whose least possible cost
is \(1+\cos\alpha-\sqrt3|\sin\alpha|\). Thus for the physical
orbit types \(E_0,E_-,D\) in the aligned orientation,
\[
 \mathscr C(A,T)\ \ge\
 \gamma_2(E_0\cup E_-)
 +\frac13\int_D(1+\cos\alpha-\sqrt3|\sin\alpha|)\,d\gamma_2 .
\tag{CPQ12}
\]
Here \(\alpha\) is extended by the rotation to all points in the
orbit. Favorable-orientation tuples with a nontrivial cyclic phase
also have positive cost, recorded by the exact tuple expression.
Use the larger of the angular quadratic bound and the tuple bound
when only those summaries are retained. The value, slope, pair
moments and balanced permutation tests must use the same assignment
and the same tuple choice at each orbit. Their necessary conditions
follow from exact balanced competitors (PA6), together with (CPQ7)
and (CPQ8) below. From
[the chart-free entry (DC7)](THREE_CELL_DILATION_CONICAL_ENTRY.md#retaining-the-angular-density-in-the-score-comparison),
a sufficient exclusion is a uniform upper bound
\(H_{\rm cal}\le 2.5\cdot10^{-8}+r(4r^2-3)\tau+
(r^2/100)\mathscr C(A,T)\) on the surviving contacts.

There is a convex envelope retaining the disjoint categorical types
at every radius. Let \(m\) and \(n\) be the circular masses of
\(D\) and \(E_0\cup E_-\), and put \(x=\pi m/3\), \(y=\pi(m+n)/3\).
The distance \(\zeta\) in angle from the reference sector edge is
uniform on \([0,\pi/3]\). In (CPQ12) before weakening the
\(E_0,E_-\) cost, the two cost functions are
\[
 u(\zeta)=\frac{1-\cos\zeta+\sqrt3\sin\zeta}{3},\qquad
 v(\zeta)=\frac{2+\cos\zeta+\sqrt3\sin\zeta}{3}.
\]
Both increase, so in the mass-only minimization the union of the
two types fills \([0,y]\). Indeed exchanging an occupied angle with
a smaller unoccupied angle decreases its cost irrespective of its
type. Since \(v-u=(1+2\cos\zeta)/3\) decreases, the cheaper type
occupies \([0,x]\) and the other occupies \([x,y]\). The resulting
circle lower bound on \(\mathscr C\) is
\[
 C(m,n)=
 \frac{2y+\sin y+\sqrt3(1-\cos y)-x-2\sin x}{\pi}.
\tag{CPQ13}
\]
It is convex: the primitive of \(v\) is convex, and the primitive
of \(u-v\) is convex. Both arguments are affine in \((m,n)\).
Hence tangents to \(C\) give valid linear penalties on the same
categorical moments, including after integrating over any radial
bin with the Gaussian radial law.

Write \(P\) for the orthogonal average under combined rotation and
label cycling in the selected orientation, and \(B=S_r(f-Pf)\)
for its discarded stability, with \(S_r\) interpreted as a
quadratic form. The squared label norm discarded on the circle is
\(M=(4/9)m+(2/3)n\). Indeed the sum of the three rotation
characters in the complex label code has norm one on each orbit,
and its favorable character has squared norm \(1/3\) on \(D\)
and zero on \(E_0\cup E_-\). Conversion to squared real label
norm multiplies this complex norm by \(2/3\).
For a fixed \(M\), the derivative of \(C\) as \(m\) increases
along \(n=(3/2)M-(2/3)m\) is
\(v(y)/3-(v(x)-u(x))\le4/9-2/3<0\).
The minimizer therefore takes \(m=9M/4,n=0\) for \(M\le4/9\),
and \(m=3-9M/2,n=9M/2-2\) for \(4/9\le M\le2/3\).
In the first case \(u'(\zeta)\ge\sqrt3/3\) gives
\(C(m,0)\ge(\sqrt3\pi/18)m^2\).
In the second case the derivative of the minimum with respect to
\(M\) is \((9/2)(v(x)-u(x))\ge3\), larger than the derivative of
\((9\sqrt3\pi/32)M^2\) on this interval. This proves the
pointwise bound \(C\ge(9\sqrt3\pi/32)M^2\).
Balance gives \(f-Pf\) mean zero, so the OU norm on the
mean-zero space implies \(B\le r\int M\,d\nu\), where
\(d\nu(t)=e^{-t}dt\) at \(t=|x|^2/2\). Jensen then yields
\[
 H_{\rm cal}\ \ge\
 \mathcal A_b+r(4r^2-3)\tau+\frac{9\sqrt3\pi}{3200}B^2.
\tag{CPQ14}
\]
The bound via (CPQ13) retains the full categorical types and their
radial localization. The coarser quadratic in \(B\) is a
consequence of the same penalty budget in (CPQ11).

### A shared score-moment lower bound on the same regret

For a measurable receiving panel \(C\) and label \(i\), set
\(\xi_i=(1-w_i)(f_i-t_i)\ge0\). For the conditional law \(Y=rx+hZ\)
put
\[
 g_i(x)=\mathbb E[(a-c,b-c)1_{A_i}(Y)\mid X=x].
\]
The three probes \(\xi_i p_i,\xi_i g_{i,1},\xi_i g_{i,2}\) on \(C\)
use the same assigned \(x\) and the same conditional labels of \(Y\)
as \(H_{\rm cal}\). Cauchy–Schwarz against the measure
\(1_C(x)\xi_i(x)1_{A_i}(y)\,d\Pr_r(x,y)\) gives
\[
 \int_C \xi_i V_i\,d\gamma_2
 \ \ge\ \frac{|\int_C \xi_i g_i\,d\gamma_2|^2}
                   {\int_C \xi_i p_i\,d\gamma_2} .
\tag{CPQ15}
\]
Use zero when the denominator vanishes. Summing over any panel
partition and all labels bounds the full regret, including the
outgoing term. The ratios are convex quadratic perspectives
of the three panel probes. The probes can use direct pair kernels
or the same actual score jets:
\[
 \begin{split}
 g_{i,1}&=(1-r)|x|^2p_i-\frac{h^2}r x\cdot\nabla p_i,\\
 g_{i,2}&=(r^2-r)|x|^2p_i+2h^2p_i+
     \bigl(2-\tfrac1r\bigr)h^2 x\cdot\nabla p_i+
                 \frac{h^4}{r^2}\Delta p_i .
 \end{split}
\]
These identities follow by differentiating the conditional Gaussian
kernel to express the conditional first moment of \(Y-rx\) and
the conditional second moment of \(|Y-rx|\) with the label indicator
present. Take the stronger of (CPQ15) and the angular bound on the same
regret budget, or apply them on disjoint test panels. For the small-bin
categorical example in the pilot, the numerical weighted row-moment
bound retains about half of the full regret term. A positive remainder
in the calibration comparison is still present on that off-contact
example.

A similar sharp lower bound for the original hidden square \(\mathbb E_r[G(a-b)^2]\) follows from the latent conditional representation. Use \(X=\sqrt r Z+\sqrt{1-r}W\) and \(Y=\sqrt r Z+\sqrt{1-r}W'\) for independent Gaussian \(Z,W,W'\), distinct from the midpoint-displacement variables used in (DC6). For each \(z\) put \(v_i=\mathbb E[f_i(X)\mid Z=z]\), \(u_i=\mathbb E[a f_i(X)\mid Z=z]\), and \(s_i=\mathbb E[a^2 f_i(X)\mid Z=z]\). Then
\[
 \mathbb E_r[G(a-b)^2]=2\int \sum_i(v_i s_i-u_i^2)\,d\gamma_2(z).
\]
The first-moment probe is a conditional score jet,
\[
 u_i=(r|z|^2+2(1-r))v_i
       +2(1-r)z\cdot\nabla v_i+\frac{(1-r)^2}{r}\Delta v_i.
\]
These follow by conditional independence and Gaussian differentiation. Write \(b_i=\mathbb E[a^2(c_i\cdot X/|X|)f_i(X)\mid Z]\), with reference analogues \(s_i^T,b_i^T\). Applying the same sign as in (CPQ5) gives
\[
 \mathbb E_r[G(a-b)^2]\ge
 2\int\sum_i \big[v_i(s_i^T+2b_i-2b_i^T)-u_i^2\big]\,d\gamma_2(z). \tag{CPQ6}
\]
Again this is exact at \(T\).

A radial-only relaxation keeps \(v_i,u_i\) and minimizes \(\sum_i v_i s_i\) over conditional radial label allocations \(p(a)\in\Delta_3\) for the noncentral Gaussian radial law \(\nu_z\). Its exact finite-price lower bound is
\[
 \sum_i(\lambda_i v_i+\eta_i u_i)
       +\int \min_i(v_i a^2-\lambda_i-\eta_i a)\,d\nu_z(a).
\]
This lower bound follows directly from the pointwise minimum. Integration uses the upper or lower envelope of three quadratics in one variable. The relaxation fails sharpness at the simplex for generic \(z\), even with unrestricted prices. Two posterior label masses differ there, and both reference conditional radial label densities are positive on a compact interval away from zero. Transfer a small multiple of \(a^2\) minus its orthogonal projection onto \(\{1,a\}\) between those two labels on that interval. This keeps both masses and first radial moments, and strictly reduces the weighted second moment by one sign choice. A diagnostic quadrature at \(r=.905\) also found substantial slack in this radial-only bound: on the successful latent nodes the hidden square was about .5965 at the reference and the relaxed lower value about .5190. About .197 of the latent quadrature weight was omitted because the numerical LP was unresolved at extremely small conditional label masses. This numerical experiment has no role in the sharp bound (CPQ6).

## Exactly balanced conditional radial permutations

Fix \(0<\kappa<1\). On independent standard planar \(Z,W\) set \(X=\sqrt\kappa Z+\sqrt{1-\kappa}W\). Conditional on \(Z=z\) and \(e_\theta=X/|X|\), the radius \(s=|X|>0\) has density proportional to
\[
                s\exp\left(-\frac{s^2-2\sqrt\kappa s z\cdot e_\theta}
                                    {2(1-\kappa)}\right).
\]
Its CDF \(U_{z,\theta}(s)\) is strictly increasing with range \((0,1)\). For any measurable family of Lebesgue-measure-preserving bijections \(\pi_{z,\theta}\) of \((0,1)\), put
\[
  X'=U_{z,\theta}^{-1}\big(\pi_{z,\theta}(U_{z,\theta}(|X|))\big)e_\theta,\qquad
  W'=(X'-\sqrt\kappa Z)/\sqrt{1-\kappa}.
\]
Thus \((Z,W)\mapsto(Z,W')\) preserves the product Gaussian measure and \(f^\pi(Z,W)=f(X')\) is an exactly balanced ordinary partition in four dimensions. It has the same conditional label quotas at each \((Z,\theta)\), and any conical \(f\) is fixed pointwise. One concrete family exchanges two equal-probability intervals of posterior radial quantile, on selected measurable ranges of \(z,\theta\).

At a simplex-optimal anchor \(q\), dimension reduction gives \(S_q^{(4)}(f^\pi)\le S_q^{(2)}(T)\). The positive Hermite expansion then gives the finite convex inequality
\[
         \sum_{n=1}^N q^n W_n^{(4)}(f^\pi)
                                     \le S_q^{(2)}(T)-1/3.       \tag{CPQ7}
\]
For a fixed transformation, each projected coefficient is a linear probe of the same original assignment \(f\), by changing variables using the inverse transformation and then conditioning on \(X\). These probes include dependence on the auxiliary coordinates. Averaging over the auxiliary coordinates first still gives a balanced fractional assignment, with no larger \(q\)-stability than the four-dimensional competitor by orthogonal projection.

There is an exact positive comparison using just two local swaps. For a fixed \((z,\theta)\), take equal conditional-mass radial subsets \(E_i\subset A_i\) and \(E_j\subset A_j\) in the corresponding ray. They can be matched by conditional quantile increasing maps, giving a concrete permutation in the preceding family. Put \(U_q^{ij}=T_q(f_i-f_j)\), and let
\[
 L_{z,\theta}=\int_{E_j} U_q^{ij}(s e_\theta)\,d\nu_{z,\theta}(s)
               -\int_{E_i} U_q^{ij}(s e_\theta)\,d\nu_{z,\theta}(s).
\]
Write \(\Delta f=f^\pi-f(X)\) in four dimensions. Then the exact quadratic expansion gives
\[
 S_q(T)-S_q(f)\ge
        2\,\mathbb E_{Z,\theta} L_{Z,\theta}
                    +\|T_{\sqrt q}^{(4)}\Delta f\|_2^2.         \tag{CPQ8}
\]
Indeed \(T_q^{(4)}f(X)= (T_q^{(2)}f)(X)\) because \(X\) is an orthogonal Gaussian projection. The linear part is the conditional score integral shown. Thus a reversal of the two label scores on different radial regions provides a positive candidate-specific witness, with the same actual assignment determining both the swapped slices and the score. More generally one may maximize the linear improvement by keeping the three conditional quotas and solving a two-price assignment problem on the ray. Replacing the quadratic term by any finite Hermite head preserves the inequality.

The competitor conditions require an anchor and a proposed transformation or measurable swapped slices. They do not by themselves prove radial score reversal for an arbitrary nonsimplex maximizer. The unresolved comparison is to derive sufficient positive gain, or sufficiently strong bounds in (CPQ3)–(CPQ5), across every remaining right-contact configuration.

[Shared-assignment competitor experiments at .905](THREE_CELL_CPQ_BALANCED_COMPETITOR_PILOT.md)

[Centered conditional variance and balanced swaps in the same regret budget](THREE_CELL_CALIBRATION_VARIANCE_AND_SWAPS.md)

[Balanced angular quota corrections and their regret gain](THREE_CELL_CALIBRATION_ANGULAR_QUOTA.md)
