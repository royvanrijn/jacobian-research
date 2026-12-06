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
