# Coupled cross-width reserves for the quarter-floor exception test

Let \(p(t)\) be the width law of a balanced ordinary planar partition. With \(b=(1/3,1/3,1/3)\), set \(z=p-b\). Use \(W,a,d\nu\) as in (AP4), and write \(\beta_m(a)=I_m(a)/I_0(a)\). The three disjoint width regions are
\[
 R=\{\min_i p_i\ge1/4\},\qquad
 B=\{\min_i p_i\le2/25,\ \max_i p_i\le7/10\},\qquad
 D=\{\max_i p_i\ge4/5\}.
\]
Write \(B_0\subset B\) for the narrower region with minimum at most \(1/20\) and maximum at most \(13/20\). An arbitrary complement is allowed. No hypotheses relate the annuli using the regions, the label achieving their minimum or maximum, or the angular arrangement.

## Pairwise restoration on cross regimes

Let \(A_a(p,q)=\frac12d_a(|p-b|^2+|q-b|^2)-\frac12(1+\xi_a)|p-q|^2\) be the AP1 upper bound on the aligned gain. For a pair of rows in different designated regions,
\[
 A_a(p,q)-\bigg[\sum_i L_a(p_i,q_i)-S_a(b)\bigg]\ge \omega_{LM}\beta_1(a),\qquad
 \begin{array}{c|ccc}
 LM&RB&RD&BD\ \hline
 \omega_{LM}&1/40&2/25&1/40 .
 \end{array}                                                    \tag{QX1}
\]
The \(B_0D\) bound improves to \(1/25\). All bounds hold at every angular concentration \(a>0\).

To prove it, put \(V=|p-b|^2+|q-b|^2\), \(Z=|p-q|^2\), and \(s_{h,m}=4\,1_{m\ {\rm odd}}\), \(s_{b,m}=(9/2)1_{3\nmid m}\). The exact reserve on the left of (QX1) is \(\sum_{m\ge1}\beta_m(a)c_m\), where
\[
 (\pi m)^2 c_m=3(s_{h,m}-s_{b,m})V
 -(2s_{h,m}-3s_{b,m}/2)Z+s_{b,m}
 -2\sum_i \sin(\pi m p_i)\sin(\pi m q_i).
\]
Indeed the zero-frequency part of AP1 equals \(z(p)\cdot z(q)\), as does the zero-frequency part of the exact paired gain. The sine moments of the arc of width \(w\) are \(\sin(\pi m w)/(\pi m)\) in the complex Fourier convention. The self-stabilities of a half-binary palette and equal thirds have the positive coefficients \(s_{h,m}/(\pi m)^2\) and \(s_{b,m}/(\pi m)^2\).

The coefficients \(\beta_m(a)\) are decreasing to zero in \(m\). One proof uses
\[
 I_m(a)=\frac{(a/2)^m}{\sqrt\pi\,\Gamma(m+1/2)}
        \int_{-1}^1 e^{a x}(1-x^2)^{m-1/2}\,dx .
\]
This identity follows by termwise integration and the beta integral. The ratio \(I_{m+1}(a)/I_m(a)\) is the mean of \(x\) under the probability proportional to the displayed integrand, by integration by parts. It belongs to \((0,1)\). Write \(s_m=I_{m+1}(a)/I_m(a)\). Integration by parts also gives \(s_m^2+(2m+1)s_m/a\le1\) by Jensen under the same probability. Evaluating this quadratic at \(a/(a+m+1/2)\) gives a value at least one, so \(s_m\le a/(a+m+1/2)\). Use \(I_m-I_{m+2}=2(m+1)I_{m+1}/a\) to get
\[
 \frac{\beta_{m+1}-\beta_{m+2}}{\beta_m-\beta_{m+1}}
   =-1+\frac{2(m+1)}a\frac{s_m}{1-s_m}
   \le \frac{2m+3}{2m+1}.
\]
In Abel summation of \(\sum_m\beta_m c_m\), the prefix \(P_m=\sum_{j=1}^m c_j\) has weight \(v_m=\beta_m-\beta_{m+1}\). In particular \(v_2\le(5/3)v_1\). It suffices to check \(P_m\ge\omega_{LM}\) for \(m\ne2\) and \(3P_1+5P_2\ge8\omega_{LM}\). If \(P_2<\omega_{LM}\), the latter inequality pays the shortfall using the \(P_1\) surplus and the bound on \(v_2\). The integral and recurrence also appear in [DLMF 10.32.2](https://dlmf.nist.gov/10.32.E2) and [DLMF 10.29.1](https://dlmf.nist.gov/10.29.E1).

For large \(M\), the exact full sum is \((|p-q|_1-|p-q|^2)/2\). To see this, set all angular eigenvalues to one, so the centered arcs have agreement \(\sum_i\min(p_i,q_i)\), while \(d_a=\xi_a=0\) in the resulting identity-convolution comparison. An upper bound on the tail of this full sum is
\[
 \sum_{m>M}c_m\le\frac{12V+(27/4)Z+21/2}{\pi^2M}.
\]
Use \(3(s_{h,m}-s_{b,m})\le12\), \(-2s_{h,m}+3s_{b,m}/2\le27/4\), and \(s_{b,m}-2\sum_i\sin(\pi m p_i)\sin(\pi m q_i)\le21/2\). These identities cover all \(M\ge48\), and the verifier checks the first 48 prefixes with the same cover. Each width region is parametrized by two variables in \([0,1]\). Order the binary slice by its small, large and intermediate labels. Label permutations reduce the regular-dominant and regular-binary checks to one case each, and leave the three choices of dominant label for each binary-dominant comparison. Bisection and directed trigonometric enclosures cover all four-dimensional boxes. The result uses no numerical thresholds for \(a\).

## The same regular first moments against every binary neighbor

For an actual circular assignment write \(a_i(p)\) for its complex first moments and \(A_i(p)=\sin(\pi p_i)/\pi\) for the corresponding caps. Both the caps and the first moments use normalized angular Haar measure. When \(p\) is regular, set
\[
 d_i=A_j+A_k-|a_j-a_k|\quad(\{i,j,k\}=\{1,2,3\}).
\]
These quantities are nonnegative. Closure \(a_i+a_j+a_k=0\) yields
\[
 |a_j-a_k|^2+|a_i-a_j|^2\le A_i^2+A_k^2+4A_j^2 .
\]
Thus \(d_i+d_k\ge(2+\sqrt2-\sqrt{10})/\pi>1/(4\pi)\). In minimizing \(A_i+A_k+2A_j-\sqrt{2(A_i^2+A_k^2+4A_j^2)}\), the expression increases with \(A_i,A_k\) and decreases with \(A_j\) on the cap box \([1/(\sqrt2\pi),1/\pi]^3\). The minimum is at the two lower caps and the upper common cap.

The identity \(\sum_{i<j}|a_i-a_j|^2=3\sum_i|a_i|^2\) gives
\[
 \sum_i d_i\ge 2\sum_i A_i-3\sqrt{\sum_iA_i^2}>14/(25\pi).
\]
The concave expression on the right is bounded below by its least value at the eight corners of the same cap box. Therefore for weights ordered \(w_{(1)}\ge w_{(2)}\ge w_{(3)}\ge0\),
\[
 \sum_i w_i d_i\ge \frac{w_{(2)}/4+(31/100)w_{(3)}}{\pi}.          \tag{QX2}
\]
Expand the weighted sum into a term with coefficient \(w_{(1)}-w_{(2)}\), the two-index sum with coefficient \(w_{(2)}-w_{(3)}\), and the full sum with coefficient \(w_{(3)}\).

For a binary neighbor \(q\) choose a smallest label \(i\) and put \(B_\ell=\sin(\pi q_\ell)/\pi\), \(\overline B=(B_j+B_k)/2\). If its actual first moments are \(b_\ell(q)\), then
\[
 \Re\sum_\ell a_\ell\overline{b_\ell}
 =\tfrac12\Re[(a_j-a_k)\overline{(b_j-b_k)}+3a_i\overline{b_i}]
 \le \overline B\,|a_j-a_k|+\tfrac32 A_i q_i .
\]
Hence the first-mode difference from independently aligned arcs is at least
\[
 \overline B\,d_i - e(q_i),\qquad
 e(c)=\frac{2-1/\sqrt2}{2\pi}\,c+\frac{\pi c^3}{6}.              \tag{QX3}
\]
Use \(|B_j-B_k|\le q_i\) from \(q_j+q_k=1-q_i\) and the unit Lipschitz bound for \(\sin(\pi q)/\pi\). Also \(B_i\ge q_i-\pi^2q_i^3/6\) and \(|A_j-A_k|\le(1-1/\sqrt2)/\pi\). For any exactly binary width, \(q_i=0\), the bound holds with no error and arbitrary two nonzero widths.

For the full von Mises weight, separate \(a e^{-a}\cos\theta\) from \(e^{a\cos\theta}\). After adding a constant the remainder is nonnegative and nonincreasing with angular distance, so circular rearrangement bounds its pairing by aligned arcs. The conditional angular first-mode loss divided by \(I_0(a)\) therefore multiplies \(a e^{-a}\). At a fixed regular \(t\), integrate its binary neighbors against \(W(t,s)a e^{-a}d\nu(s)\). Let \(B_i\) be the binary radii for which the selected small label is \(i\). Use the three weights
\[
 w_i(t)=\int_{B_i} W(t,s)a e^{-a}\overline B(p(s))\,d\nu(s),
\quad E(t)=\int_B W(t,s)a e^{-a}e(\min_i p_i(s))\,d\nu(s).
\]
The actual gain from independent alignment on these neighbors is at least
\[
 {\cal J}(t)=\left[
 \frac{w_{(2)}(t)/4+(31/100)w_{(3)}(t)}{\pi}-E(t)
 \right]_+ .                                                  \tag{QX4}
\]
This joint gain can be positive even if every separate binary neighbor could attain a vanishing first-mode gap with a different realization of the regular circle. The same bound applies if the weights and error are evaluated on a measurable subset of \(B\), since the individual rearrangement gaps outside that subset are nonnegative. For example, on the narrower region \(B_0\), \(\overline B\ge4/(5\pi)\) and \(q_i\le1/20\). If the three exact interaction weights on this narrower region coincide, (QX4) on \(B_0\) is strictly positive whenever their sum is positive. Its uniform lower coefficient in units of \(\int_{B_0} W a e^{-a}d\nu\) exceeds \(1/250\), using \((14/25)(4/5)/(3\pi^2)-e(1/20)>1/250\). The weights in (QX4) remain the exact weights even for nonuniform proportions of the three binary labels.

## Combined exception test

Let \({\cal C}^{1/4}_r(p)\) be the two-end debit of (QF4), including the missing regular-pair angular correction. The single ordinary partition satisfies throughout \([.892,.920]\)
\[
 \begin{split}
 S_r(T)-S_r(A)\ \ge{}&
 .00012\int W_{\rm lo}(t)|z(t)|^2\,d\nu(t)-{\cal C}^{1/4}_r(p)\
 &+2\sum_{\{L,M\}\subset\{R,B,D\}}\omega_{LM}
           \iint_{L\times M}W(t,s)I_1(a)\,d\nu(t)\,d\nu(s)\
 &+\frac3{100}\iint_{B_0\times D}W(t,s)I_1(a)\,d\nu(t)\,d\nu(s)
   +2\int_R {\cal J}(t)\,d\nu(t).                               \tag{QX5}
 \end{split}
\]
The pairwise restoration (QX1) subtracts from the AP1 fallback only on cross-regime exception pairs. The term (QX4) comes from actual versus aligned angular assignments on the regular-binary pairs and is separate from the aligned AP1 reserve. The factors two count the two orders of each disjoint cross region. In particular (QX5) has a strict reserve whenever its right side is strictly positive, with no bound on the number, arrangement or relative radial support of regime changes. A cheaper lower bound on each cross integral follows from \(I_1(a)\ge a/2\). It is \(r/(1-r^2)^2\) times the product of \(\int_L\sqrt t\,e^{-r^2t/(1-r^2)}d\nu(t)\) and the same moment on \(M\).

The floor debit can remain positive after these corrections. For instance, large-\(a\) floor comparisons charge \(2|p-q|^2\) on the differences, but at the polar diagonal limit an actual concentric pure-to-regular comparison charges \(|p-q|_1/2\). These differ for a pure and an equal-third row. Thus a direct extension by declaring all cross-regime pairs individually to satisfy the original quarter-floor pair inequality would be false. The sufficient condition (QX5) controls a common weighted exception debit and leaves the case where that debit exceeds these reserves open.

[Directed Fourier-prefix replay](check_three_cell_quarter_width_switches.py)
· [Quarter-width relative comparison](THREE_CELL_QUARTER_WIDTH_COMPATIBILITY.md)
· [Paired arc estimate](THREE_CELL_SHARP_ALIGNED_PAIR.md).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_quarter_width_switches.py --workers 4


## A signed comparison across an arbitrary exception set

Let \(E\) be an allowed set of exceptional radii and put \(G=E^c\).
Assume the quarter floor only on \(G\). Write \(K=WI_0(a)\).
Use the midpoint upper coefficient \(d_{1/4}(a)\), difference
coefficient \(C(a)\), and angular kernel \(D=(\tau/2)h(t)h(s)\)
from the verified slab of (QF4). The full regular pairing and row
kernels are
\[
 A_F=K(C+d_{1/4}/2)+2D,\qquad
 B_F=K(C-d_{1/4}/2)+2D.
\]
Let \(w=W_{\rm lo}\) be that slab's lower row and \(\delta=3/25000\).
The directed quadratic comparison applies to any ordinarily
centered scalar field \(v\). In particular
\(\langle v,A_Fv\rangle\le(1-\delta)\int wv^2\,d\nu\).
Set \(U=A_F1-(1-\delta)w\). Since \(w\le\int B_F\,d\nu\) and
\(A_F-B_F=Kd_{1/4}\ge0\), \(U\ge0\).

On pairs incident to \(E\) choose a symmetric pairing kernel
\(A(t,s)\) and a possibly ordered row kernel \(B(t,s)\) such that
the paired gain is at most
\[
 A(t,s) z(t)\cdot z(s)
 -\tfrac12\big[B(t,s)|z(t)|^2+B(s,t)|z(s)|^2\big].
\]
The fallback (AP1) gives \(A=K(F_a(1)+d_a/2)\) and
\(B=K(F_a(1)-d_a/2)\). On \(G\times E\) one may replace \(F_a(1)\)
in both kernels by \(F_a(3/4)/(3/4)^2\). The good coordinates
are in \([1/4,1/2]\), so each difference is at most \(3/4\) and
\(F_a(v)/v^2\) is decreasing. One may also replace \(d_a\) there by
\[
 \min\left(d_a,\frac{2M_-+M_+}{3}\right),\quad
 M_-=\int_0^1\frac{2(1-v)e^{a\cos(2\pi(1/3-5v/24))}}{I_0(a)}\,dv,\quad
 M_+=\frac{8e^{-a/2}+1}{9I_0(a)} .
\]
The mixed midpoint coordinates lie in \([1/8,3/4]\).
In the scalar Taylor formula use the maximal negative displacement
\(5/24\) for the negative-side coefficient. For a positive displacement,
the cosine is at most \(-1/2\) up to segment parameter \(2/3\), and
at most zero after it. The two triangular weights are \(8/9\) and
\(1/9\). The negative-side exponential majorant dominates this
piecewise positive-side majorant. At most two thirds of the squared
centered mass is negative, which gives the displayed coefficient.
These improvements use (AP2). In combining them with (QX1), retain
the larger guaranteed aligned reserve on a pair. The separate
actual-angular loss (QX4) is still available.

For \(t\in G\) set \(V(t)=\int_E(B_F-B)(t,s)\,d\nu(s)\).
For \(t\in E\) define \(w_E(t)=\int B(t,s)\,d\nu(s)\) and assume it
is positive almost everywhere there. This is automatic for the
fallback and the mixed improvements above. Indeed the angular
factor of the fallback row is the integral against \(r_a(v)\) of
\(1-5v/2\) on \([0,2/3]\) and \(-2(1-v)\) on \([2/3,1]\).
This function has mean zero and changes sign at \(2/5\). Subtract
the constant \(r_a(2/5)\) to obtain strict positivity for \(a>0\).

Define \(\eta=\operatorname{ess\,sup}_{G}V/w\).
Let \(k\) bound the top quadratic ratio of the kernel on \(E^2\)
\[
 \frac{A(t,s)-\int U\,d\nu}{\sqrt{w_E(t)w_E(s)}} ,
\]
and let \(m\) bound the \(L^2(\nu)\) operator norm from \(E\) to \(G\)
of the kernel
\[
 \frac{A(t,s)-U(t)}{\sqrt{w(t)w_E(s)}} .
\]
If
\[
       \eta<\delta,\qquad k<1,\qquad
       m^2<(\delta-\eta)(1-k),                               \tag{QX6}
\]
then the simplex wins strictly for every nonconstant width law in
this class. The ordinary equal-width comparison handles the
constant case.

To see this, write \(g=1_Gz\), \(b_E=1_Ez\), and
\(\mu=\int b_E\,d\nu=-\int g\,d\nu\).
Apply (QF4)'s quadratic comparison to \(g+\mu\). Expanding gives
\[
 \langle g,A_F g\rangle-(1-\delta)\int w|g|^2\,d\nu
 \le -2\mu\cdot\int Ug\,d\nu-|\mu|^2\int U\,d\nu .
\]
The two terms on the right produce exactly the two corrected kernels.
Consequently the gain is bounded by
\(-(\delta-\eta)X^2+2mXY-(1-k)Y^2\), with
\(X^2=\int_Gw|z|^2\,d\nu\) and \(Y^2=\int_Ew_E|z|^2\,d\nu\).
The determinant in (QX6) makes this negative unless \(X=Y=0\).
The criterion preserves the signed cross kernel from ordinary
balance and uses the actual row on exceptional radii.

## A sharper ordered row for a nearly pure endpoint

Put \(P_a=S_a(b)-1/3\), using \(b=(1/3,1/3,1/3)\) as in (QX1).
If one width \(q\) has \(\max_i q_i\ge1-\varepsilon\) with
\(0\le\varepsilon<2/9\), then for every other width \(p\),
\[
 \sum_i L_a(p_i,q_i)-S_a(b)
 \le (p-b)\cdot(q-b)-(1-9\varepsilon/2)P_a .                  \tag{QX7}
\]
At a pure endpoint, equality holds in (QX7) for every \(p,a\).

To prove the bound, let \(k_a=e^{a\cos\theta}/I_0(a)\) and use
normalized angular Haar measure. For any even nonincreasing
probability density in angular distance, layer cake reduces
\(\|k_a-1\|_1\le 2\int k_a\cos\theta\,d\sigma=2\beta_1(a)\)
to a centered arc of half-angle \(\theta\).
For this arc the left side before normalization is
\(2(\theta/\pi)(1-\theta/\pi)\) and the cosine integral is
\(\sin\theta/\pi\). The inequality
\(\sin\theta\ge\theta(1-\theta/\pi)\) follows from
\(\sin\theta\ge\theta-\theta^3/6\) for \(\theta\le\pi/2\) and
reflection for the other half. The layer-cake triangle inequality
preserves the direction after subtracting the mean.

Replace the three comparison arc indicators at the nearly pure
endpoint by the constant pure label of largest width. The sum of
the three \(L^1\) changes is \(2(1-\max_i q_i)\). Convolution of
any other label indicator with \(k_a-1\) is bounded in absolute
value by \(\|k_a-1\|_1/2\), since the indicator lies in \([0,1]\)
and \(k_a-1\) has mean zero. Thus the nonconstant angular correction
above \(p\cdot q\) is at most \(2(1-\max_i q_i)\beta_1(a)\).
At equal thirds the first Fourier coefficient alone gives
\(P_a\ge9\beta_1(a)/(2\pi^2)\). This proves (QX7), including
for the aligned-arc upper comparison.

A sharper quadratic row follows by keeping
\(|q-b|^2\le2/3-2e+2e^2\) for \(e=1-\max_iq_i\).
The quotient \((1-9e/2)/(1-3e+3e^2)\) decreases on
\([0,2/9]\). Thus in the pair convention of (QX6) take \(A=K\)
and put the full row \(3KP_a(1-9\varepsilon/2)/(1-3\varepsilon+3\varepsilon^2)\)
on the nearly pure endpoint. The other row is zero. When both
endpoints are nearly pure, use half that row on each. This handles
interactions with all other regimes without prescribing a common
dominant label or charging the regular endpoint for the purity
loss.

A floating-point test at \(r=.920\) used every width at
\(\sqrt t\in[.01,2.2]\) above the quarter floor, with arbitrary
outer widths. The centered quadratic ratio was approximately
\(1.0040\) with the strengthened generic mixed fallback.
Using the exact pure row on the inner disk gave \(0.9947\).
With an exactly pure core enlarged to \(\sqrt t<.1\), it gave
\(0.9990\). The sharper nearly pure row gave \(0.9978\) for a
core \(\sqrt t<.02\) with largest width at least \(.95\) on every
core radius. These are numerical tests of the block comparison.
The interval verification and the treatment of central widths
that are neither near-pure nor regular remain open.


## A uniform row for nearly binary widths

Let \(J_a(w)=L_a(w,w)-w^2\) be the nonconstant angular self energy
of one arc. For all width triples \(p\),
\(\sum_i J_a(p_i)\le P_a\). Indeed (DV7) applies to each power
\(\cos^n\theta\) after removing its constant mode, and the
coefficients of the exponential series are nonnegative. All the
\(J_a(w)\) are nonnegative by the Fourier expansion.

For \(0\le w\le1/2\), the quantity \(J_a(w)/(w(1-w))\) increases
with \(w\), using the continuous value at zero. To verify this,
represent the even decreasing angular density as a mixture of
uniform densities on centered angular caps. For the cap of
radius \(v\) in turns, the quotient is
\[
 1-\frac{v}{2w(1-w)}\quad (v\le w),\qquad
 \frac{w}{1-w}\left(\frac1{2v}-1\right)\quad(w\le v).
\]
Both formulas increase with \(w\le1/2\) and agree at \(w=v\).
Thus the monotonicity holds for the mixture. In particular
\(J_a(e)/P_a\le b_e=(3/2)e(1-e)\) when \(e\le1/3\).
Also \(J_a(w)=J_a(1-w)\), and \(J_a(w)\) increases up to \(1/2\).
A regular width contributes at least \(3P_a/16\) in each
label, since \(J_a(1/4)\ge(9/16)J_a(1/3)\) by the decreasing
ratio \(F_a(v)/v^2\).

The two active label energies in a width with minimum coordinate
\(e\le1/6\) sum to at most \(2J_a(1/2)\). In fact their sum is
at most \(2J_a((1-e)/2)\). Use concavity of \(J_a\) on
\([1/4,3/4]\) if both widths are there, since
\(J_a''(w)=2(r_a(2w)-1)\le0\) on that interval. Otherwise the
smaller active width \(w\) is below \(1/4\). Reflect the larger
width to \(e+w\); both \(w\) and \(e+w\) are at most \((1-e)/2\).
Moreover
\[
 2J_a(1/2)=\frac4{\pi^2}\sum_{\substack{m\ge1\\m\ {\rm odd}}}
              \frac{\beta_m}{m^2}\le\frac89P_a .
\]
Compare with \(P_a=(9/(2\pi^2))\sum_{3\nmid m}\beta_m/m^2\).
Each odd multiple of three on the left is paired with the even
nonmultiple of three one index lower on the right, using the
decreasing sequence \(\beta_m/m^2\).

If \(p\in R\) and \(\min_i q_i=e\le2/25\), the paired gain is at most
\[
 z(p)\cdot z(q)-\gamma_e P_a,\qquad
 \gamma_e=1-\sqrt{13/18}-\sqrt{3b_e/16}>0.                    \tag{QX8}
\]
The stronger uniform coefficient \(\gamma_e=2/25\) is valid on
this entire range. To derive the bounds, apply Cauchy–Schwarz in
the positive nonconstant angular pairing, separating the smallest label of \(q\) from
the two active labels. If that first label accounts for
\(\alpha P_a\) of the regular self energy, the upper angular
correction above \(p\cdot q\) is at most
\(P_a[\sqrt{\alpha b_e}+\sqrt{(1-\alpha)8/9}]\).
Here \(\alpha\ge3/16\) and the displayed function decreases on
\([3/16,1]\), as \(b_e/(b_e+8/9)<3/16\).
At \(e=0\) the displayed analytic coefficient is \(1-\sqrt{13/18}\).

For the uniform directed improvement retain the exact energies
\(J_a(1/4)\), \(J_a(2/25)\), and \(2J_a(1/2)\), denoted by \(L\),
\(Q\), and \(M\), respectively. The maximal Cauchy–Schwarz upper
bound occurs at missing-label energy \(L\). Indeed
\(Q/(Q+M)\le b_{2/25}/(b_{2/25}+2/3)<3/16\) by monotonicity of
\(J_a\), while \(L/P_a\ge3/16\).
Young's inequality with \(\lambda=12/25\), \(\mu=26/25\) bounds
twice the resulting upper value by
\[
 2\big(\sqrt{LQ}+\sqrt{(P_a-L)M}\big)
 \le \mu P_a+(\lambda-\mu)L+Q/\lambda+M/\mu.
\]
To bound the right side by \(2(1-2/25)P_a\), let
\(b_0=2(1-2/25)-\mu=4/5\). The difference has Fourier weights
\[
 c_m=\frac{1}{(\pi m)^2}\left[
 \frac92 b_0\,1_{3\nmid m}
 -2(\lambda-\mu)\sin^2(\pi m/4)
 -\frac2\lambda\sin^2(2\pi m/25)
 -\frac4\mu\sin^2(\pi m/2)\right].
\]
The verifier checks that the first 128 prefixes of \(\sum_m c_m\)
are positive. The full sum is \(11/2600\), by the identity-kernel
limit \(J_a(w)\to w(1-w)\). Every upper omitted tail for a
prefix of length at least 128 is at most
\([(9/2)b_0-2(\lambda-\mu)]/(128\pi^2)<11/2600\)
using the positive terms alone. Thus all prefixes are positive,
and Abel summation against the decreasing \(\beta_m(a)\) gives
the stated uniform reserve for all \(a>0\). Replay this bound with

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_quarter_width_switches.py --binary-row-only
~~~

For two widths each having minimum at most \(e\le2/25\), the
same inequality holds with coefficient \(1/9-b_e>0\), by the
bound \(8/9+b_e\) on both normalized self energies. If their
chosen smallest labels differ, the coefficient improves to
\[
             \frac59-\frac43\sqrt{b_e}.
\]
Indeed each smallest-label pairing is at most
\(P_a\sqrt{(4/9)b_e}\), and the pairing of the common active
label is at most \(4P_a/9\). The individual bound \(4P_a/9\)
is \(J_a(1/2)\).

These are alternative upper pairings to (AP1) with (QX1),
and do not add a second payment for the same aligned
comparison. They work for independently aligned arcs.
The additional actual-angular loss (QX4) remains separate
on regular–binary pairs. Like (QX7), the bounds can be used
as ordered rows with \(A=K\) in (QX6), assigning the guaranteed
loss to an endpoint by a known upper bound on its squared width
deviation. They do not prove global absorption of the exception
set.


[The latent impurity comparison](THREE_CELL_LATENT_GROUP_IMPURITY.md#application-to-the-signed-quarter-width-estimate)
adds an actual-angular reserve to this signed block estimate. In (IP9)
charge any regular-pair loss already spent on \(D\), while (IP10)
covers broad varying dominant-to-regular and dominant-to-binary
widths with no within-group oscillation constraint on either
spectator. The deficit still depends on coexistence of the relevant
width groups under the same Gaussian radial law.
