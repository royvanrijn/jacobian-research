# Terminal small-amplitude comparison at \(393/500\)

At \(r=393/500\), retain the joining reserve \(1/4000\).
On the stage-112 adverse cone reached after the gain \(17/5\)
at stage 100, this comparison excludes \(0<A\le21/500\),
where \(A\) is the Euclidean norm of the label modal amplitude.
The original adverse cone excludes \(A=0\) for a nonconstant
profile. The larger amplitude branches remain open.

## A common budget for both positive Taylor terms

Use \(H_1=H(c)\), \(H_2=H(2c^2-1)\) and
\(T=H(c^2)+4H_1/5\), with \(H\) the positive slack of (PT5).
For every \(a\ge0\) and every width midpoint,
\[
  H(e^{ac})\ge a\left(\frac45 H_1+\frac9{125}H_2\right)
                       +\frac{11}{40}a^2T .                   \tag{ST1}
\]
On each \([l,u]\subset [0,11]\), verify nonnegative slack for
\[
 e^{-u}\sum_{j=1}^{13}\frac{l^{j-1}(1+c)^j}{j!}
   -\frac45 c-\frac9{125}(2c^2-1)
   -\frac{11u}{40}(c^2+4c/5).
\]
The shifted-power slacks and \(T\) are nonnegative, so this
gives (ST1) after multiplying by \(a\). Two scalar tests
use the (PT6) and (SPT1) shifted-power bases. For the latter,
\(H_1+(9/100)H_2\ge(16/25)H_1\) because
\(4c+2c^2-1\) is increasing and convex on the kernel range,
so its slack is nonnegative. Then \(T\le(25/8)(H_1+(9/100)H_2)\).
The replay covers 1,151 exact angular intervals, using
the direct shape test (PT7) when necessary. For \(a\ge11\),
use \(H(e^{ac})\ge(59/78)a^2H_1\) and the upper bounds
\(T\le2H_1,\ H_2\le4H_1\), since
\(11(59/78-2\cdot11/40)>4/5+4\cdot9/125\).
The separate negative Taylor terms keep their coefficients.

The inherited positive second-degree comparison uses (AP1)
with weight \(3/10\). The change to (ST1) forfeits at most
\(1/12\) of this positive second term. Its scalar floor
\(\pi^2\mathbb E T\ge bV_2\) has \(b\le5/16\) in
(AP3), (AP6), and (AP7). In (AP3) use \(k_\eta\le5/4\).
The other floors have upper bounds \((11/100)/24\) and
\(1/24+(3/4)/48\) by discarding nonpositive terms; the inner
minimization in (AP7) includes zero. A maximum of these floors
or an earlier retained floor preserves the cap. Every earlier
conditional floor applies to the present smaller adverse set.
In each coefficient keep the independent negative term and
scale the additive part alone before taking their maximum.
The cost after division by \(1-r^2\) is at most
\[
  (3/10-11/40)\frac{4r^2}{\pi^2}\frac5{16}V_2
                         =\frac{r^2V_2}{32\pi^2}.
\]
The full adverse resolvent (TRF2) verifies \(R_2/A^2<91/100\)
at price 3. In its core polynomial diagonal replace the
first tilt \(2/\sqrt\pi\) by \(y\). On \(y\ge10\) use the
upper bound \(100e^{-100r^2}\) on \(y^2e^{-r^2y^2}\);
the mean probe moves to degree two. Thus the cost per
\(A^2\) is below \(.001781\).

## The shaped completion

Let \(z=p-p_*\), \(R=\mathbb E|z|^2\) and \(\mu=\mathbb E z\)
under the first tilt. Apply (SM2) on the full stage complement
with \(\delta=447/500\) and the directed upper bound
\(f=273001/100000\) for the inherited first coefficient.
With \(\theta=4/5,\ \chi=9/125\), (PT7) and (SPT2) give
\[
 P_R=f+11\theta/4+2(1-\theta)+27\chi/16,\quad
 P_M=f+5\theta/4+2(1-\theta)-27\chi/16 .
\]
Use the four features
\(g_j(p)=(\sin(\pi p),\cos(\pi p),\sin(2\pi p),\cos(2\pi p))_j\)
with signed weights
\(c=((1+\theta)/2,(1-\theta)/2,\chi/8,-\chi/8)\).
Let \(s_j=g_j(1/3)\), \(d_j=g_j'(1/3)\), and
\(b_j(x)=g_j(1/3+x)-s_j-d_jx\).
Expansion of the squared tilted features yields
\(\mathcal K(z)=-2\sum_{i,j}c_j s_j
(g_j(1/3+z_i)-s_j)\). Complete the square in each
\(\mu_i\) with \(\Delta=P_M-\sum_jc_jd_j^2>0\).
Bound the resulting signed matrix above by
\[
 M_+=\operatorname{diag}((c_j)_+)
                     +(c_jd_j)_j(c_jd_j)_j^{\mathsf T}/\Delta .
\]
The correction is at most \(P_RR-\mathbb E\mathcal K(z)+CR^2\),
where
\[
 C=\tfrac12\sup_{x\in[-1/3,2/3]}
               (b(x)/x^2)^\mathsf T M_+(b(x)/x^2)\le24.
\]
Use the continuous extensions at zero. The factor \(1/2\)
follows from \(\sum_i(\mathbb E z_i^2)^2\le R^2/2\), by the
triangle inequality for the mean of \((z_i^2)_i\) and the
centered identity \(\sum_i z_i^4=|z|^4/2\).
The replay uses directed Taylor bounds for the remainders.
The equilateral width mesh proves \(\mathcal K(z)\ge6|z|^2\);
the cubic and quartic estimates as in (SM4) also give
\(\mathcal K(z)\ge k(|z|)|z|^2\), with decreasing
\(k(b)=k_0-k_1 b-k_2 b^2\).

Let \(A_0=21/500\) and use the resolvent bound \(R\le M A^2\).
The global floor ensures \(P_R+CM A_0^2<6\).
In the modal square, write \(g\) for the completed profile in
(SM2) and put \(\tau=|z|/(A|g|)\) when \(g\ne0\).
The pointwise charge per \(A^2\) is bounded below by
\[
 g^2 W\left[\delta(\tau-1)^2+
 \frac{\lambda w_1}{W}\left(
   \max(6,k(A_0|g|\tau))-P_R-CM A_0^2\right)\tau^2\right].
                                                                  \tag{ST2}
\]
Here \(W>0\) is the stage row at positive radius and
\(\lambda=r/(2\pi)\). Cauchy–Schwarz in the common label
plane gives the first square. The actual width also
satisfies \(|z|\le\sqrt{2/3}\), which caps the argument of
\(k\) in the lower bound. For \(\tau>2\) the expression
exceeds its value at \(\tau=0\). For \(g=0\) use zero.

Integrate on \(0\le y\le6\), where 10,000 radius panels
enclose the completed-square radial density. On each panel
use 520 intervals covering \(0\le\tau\le2\). For each
interval bound the nonnegative \(\tau^2\) coefficient below
at the largest shape argument, then minimize the quadratic.
Multiply the smallest such value by the radial density lower
bound. The omitted radial contribution is nonnegative.
The resulting charge exceeds \(.1191211447\); the completed
modal upper including the lost second tilt is below \(.118806\).
The positive difference excludes this entire amplitude branch
at the prescribed joining reserve.

[Signed modal completion (SM2–SM4)](THREE_CELL_SIGNED_MODAL_TERMINAL.md)
· [Two positive tilt terms (AP1–AP7)](THREE_CELL_ADDITIVE_POSITIVE_EXTRACTION.md)
· [Second harmonic (SPT1–SPT2)](THREE_CELL_TWO_HARMONIC_EXTRACTION.md)
· [Stage-100 activation](THREE_CELL_786_HIGH_ELLIPSE_PRICE.md)

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_joint_shaped_additive_extraction.py --workers 2
.venv/bin/python -B research/plurality-stability/check_three_cell_stage112_shaped_terminal.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 112
~~~
