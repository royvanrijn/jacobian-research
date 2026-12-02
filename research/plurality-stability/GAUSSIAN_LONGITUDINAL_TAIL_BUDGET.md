# Logarithmic longitudinal dissipation for Gaussian winner partitions

Let \(f=(1_{A_i})_{i=1}^3\) satisfy the stationary Gaussian
winner rule at \(0<r<1\) with constant prices \(\beta_i\). This
includes actual maximizers. Choose any longitudinal axis and
write \((s,y)\) for longitudinal and transverse coordinates.
Put \(\sigma=\sqrt{1-r^2}\), let \(H_B^s\) be ordinary
Gaussian convolution of standard deviation \(B\), and set
\(K_B=H_B^s\otimes T_r^y\), \(a(s,y)=f(s/r,y)\).
Exactly, \(a\) chooses a largest coordinate of \(K_\sigma f-\beta\).

For every \(R>0\), the following three integrals over \(s>R\),
with measure \(ds/s\,d\gamma_1(y)\), are finite:
\[
 \begin{gathered}
 \int_R^\infty\int
   |\partial_s(H_{\sqrt{1-r}}^s\otimes T_{\sqrt r}^y)f|^2
                                          \,d\gamma_1(y)\frac{ds}{s},\\
 \int_R^\infty\int
   |(H_{\sigma/\sqrt2}^s\otimes T_{\sqrt r}^y)(a-f)|^2
                                          \,d\gamma_1(y)\frac{ds}{s},\\
 \int_R^\infty\int (a-f)\cdot(K_\sigma f-\beta)
                                          \,d\gamma_1(y)\frac{ds}{s}.
                                                               \tag{LT1}
 \end{gathered}
\]
The integrands are nonnegative and the bounds are independent of
the chosen axis. These estimates give a one-dimensional transverse
winner profile in logarithmically typical distant windows. The
related isotropic dilation result varies both coordinates at once.
Here the transverse Gaussian smoothing remains fixed.
[Periodic chart dissipation](GAUSSIAN_PERIODIC_INTERFACE_TAIL_OBSTRUCTION.md#dissipation-along-a-sequence-of-scaled-charts)
[Isotropic outward threshold limit](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md#energy-along-the-outward-orbit)

## Weighted energy and commutators

Use \(ds\,d\gamma_1(y)\) for unweighted pairings. Fix \(L>R\)
and put \(w(s)=1_{\{R<s<L\}}/s\). For bounded vector functions
\(g,h\), set
\[
 E_{w,B}(g)=\langle wg,K_Bg\rangle,\qquad
 F_{w,B}(g)=E_{w,B}(g)-2\langle w,\beta\cdot g\rangle .
\]
The total variation of \(w\) is \(2/R\), so
\(\int|w(s+h)-w(s)|ds\le2|h|/R\). Symmetry of \(K_B\) gives
\[
 \begin{aligned}
 |E_{w,B}(g)-\langle\sqrt w g,K_B(\sqrt w g)\rangle|
    &\le \|g\|_\infty^2 B\sqrt{2/\pi}/R,\\
 |\langle wg,K_Bh\rangle-\langle wh,K_Bg\rangle|
    &\le 2\|g\|_\infty\|h\|_\infty B\sqrt{2/\pi}/R .
                                                               \tag{LT2}
 \end{aligned}
\]
For the first estimate, the difference is the symmetric kernel
pairing with weight \((\sqrt{w(s)}-\sqrt{w(t)})^2/2\), bounded
by \(|w(s)-w(t)|/2\). For the second use the antisymmetric
weight \(w(s)-w(t)\). The transverse pairings are bounded in
absolute value by the product of the vector sup norms, and the
longitudinal Gaussian integrates \(|s-t|\) to \(B\sqrt{2/\pi}\).

Expand \(F_{w,\sigma}(a)-F_{w,\sigma}(f)\) and use (LT2) to
replace the two cross terms by \(2\langle w(a-f),K_\sigma f\rangle\)
up to \(C_r/R\). The remaining quadratic term is \(E_{w,\sigma}(a-f)\).
The scale identity \(K_\sigma a(s,y)=(K_{\sigma/r}f)(s/r,y)\)
and invariance of \(ds/s\) show that \(F_{w,\sigma}(a)\) is
the \(\sigma/r\) energy of \(f\) integrated over \([R/r,L/r]\).
Replacing this by \([R,L]\) costs at most
\(2(1+2\|\beta\|_\infty)\log(1/r)\) because the integrand is
bounded and the logarithmic measure of the symmetric difference
is at most \(2\log(1/r)\). Apply (LT2) again to the quadratic
terms to get
\[
 \begin{split}
 &2\langle w(a-f),K_\sigma f-\beta\rangle\\
 &\quad+\langle\sqrt w(a-f),K_\sigma(\sqrt w(a-f))\rangle\\
 &\quad+\langle\sqrt w f,(K_\sigma-K_{\sigma/r})\sqrt w f\rangle
  \le 2(1+2\|\beta\|_\infty)\log(1/r)+C_r/R .
                                                               \tag{LT3}
 \end{split}
\]
All three terms on the left are nonnegative. This uses the
pointwise winner rule for the first and the longitudinal Gaussian
Fourier multipliers and transverse Mehler positivity for the rest.

The second term in (LT3) is the squared norm of
\((H_{\sigma/\sqrt2}^s\otimes T_{\sqrt r}^y)(\sqrt w(a-f))\).
The third term is exactly
\[
 \frac12\int_{\sigma^2}^{\sigma^2/r^2}
     \|\partial_s(H_{\sqrt{t/2}}^s\otimes T_{\sqrt r}^y)
                                    (\sqrt w f)\|_2^2\,dt.   \tag{LT4}
\]
This follows by differentiating \(e^{-t\xi^2/2}\) in the
longitudinal Fourier variable \(\xi\). The norm is nonincreasing
in \(t\). Since \(\sigma^2<2(1-r)<\sigma^2/r^2\), restricting
(LT4) to the part up to \(2(1-r)\) bounds the norm at that
parameter. To commute \(\sqrt w\) across either longitudinal
convolution or its derivative, let \(p\) be the corresponding
kernel. Minkowski's inequality gives
\[
 \|\sqrt w\,(p*g)-p*(\sqrt w g)\|_2
 \le \|g\|_\infty\sqrt{2/R}
                          \int |p(h)|\sqrt{|h|}\,dh.         \tag{LT5}
\]
Here \(\|\sqrt w(\cdot+h)-\sqrt w\|_{L^2(ds)}^2
\le2|h|/R\). Transverse Mehler smoothing preserves the sup norm
bound and commutes with the weight. Apply (LT5) to the two
bounded norms and send \(L\to\infty\) by monotone convergence
in the resulting nonnegative local integrands. This proves (LT1).

## Typical windows and the limiting equation

Let \(P_t(s,y)=f(t+s,y)\). Integrate the sum of the first two
squared integrands of (LT1) on \((t-M,t+M)\times(-M,M)\)
against \(ds\,d\gamma_1(y)\), calling the result \(D_M(t)\).
Fubini and \(1/t\le2/s\) for \(t>2M+R\) and \(|s-t|\le M\)
give
\[
              \int_{2M+R}^\infty D_M(t)\,\frac{dt}{t}<\infty .
                                                               \tag{LT6}
\]
Thus every set \(\{t>2M+R:D_M(t)\ge\varepsilon\}\) has finite
logarithmic measure, also after any fixed scale change
\(t\mapsto r^j t\).

Take a sequence \(t_n\to\infty\) with \(D_M(r^jt_n)\to0\)
for every integer \(M\ge1\) and \(j\in\mathbb Z\), by avoiding
finitely many such exceptional sets at each step. Pass to a
subsequence on which each \(P_{r^j t_n}\) converges weak-*
locally to a simplex-valued \(P^{(j)}\). Gaussian smoothing
takes this weak convergence to local uniform convergence of
the smoothed functions and derivatives. To see this, restrict
the source integrals to compact sets for the weak limit, then
use Gaussian tails uniformly on compact observation sets.
Higher derivative bounds give equicontinuity.

The first vanishing diagnostic gives
\(\partial_s(H_{\sqrt{1-r}}^s\otimes T_{\sqrt r}^y)P^{(j)}=0\).
Gaussian convolution is injective on bounded functions.
Apply injectivity to longitudinal translation differences to
conclude \(P^{(j)}(s,y)=p^{(j)}(y)\) almost everywhere. At
center \(r^j t_n\) the translated \(a\) equals
\(P_{r^{j-1}t_n}(s/r,y)\). The second vanishing diagnostic
and injectivity give \(p^{(j-1)}=p^{(j)}\). Thus the weak
limits all agree with a single transverse profile \(p\).

The exact winner inequality passes to
\[
   p_i(y)>0\quad\Longrightarrow\quad
   T_r^{[1]}p_i(y)-\beta_i
                =\max_\ell (T_r^{[1]}p_\ell(y)-\beta_\ell)
                                  \quad\text{a.e.}          \tag{LT7}
\]
A strict losing gap of the limiting score persists locally
on a compact observation neighborhood for all large \(n\).
The corresponding label of the translated \(a\) is absent
there almost everywhere, so its weak limit vanishes there.
The limiting scores are independent of \(s\), giving (LT7).
If \(p\) is ordinary, convergence is strong locally in label
distance, by testing the weak convergence against the
indicators of the limiting labels. In contrast, weak
convergence to a fractional \(p\) by itself gives no such
conclusion.

## Fractional transverse profiles

Group the labels by identity of their adjusted analytic
scores \(T_r^{[1]}p_i-\beta_i\) on the line. A group is the
unique maximizing group on its win set almost everywhere,
since distinct analytic scores tie only on a null set.
Within a group \(G\), Gaussian injectivity gives
\(p_i-p_j=\beta_i-\beta_j\) almost everywhere, for \(i,j\in G\).
Summing coordinates over the group on its win set \(W_G\)
shows
\[
 p_i=\frac1{|G|}+\beta_i-\frac1{|G|}\sum_{\ell\in G}\beta_\ell
                   \quad\text{on }W_G,\quad i\in G.         \tag{LT8a}
\]
All its coordinates vanish outside \(W_G\). If \(W_G\) and
its complement have positive measure, the constant
differences show that prices in \(G\) are equal and its
winning labels share the probability uniformly.

Consequently a nonconstant fractional three-label profile
has, after relabeling,
\[
        p_i=p_j=\tfrac12 1_\Omega,\qquad p_k=1_{\Omega^c},
                  \qquad\beta_i=\beta_j,                    \tag{LT9}
\]
where \(\Omega,\Omega^c\) have positive measure. Its
two-group rule is exactly
\[
       \Omega=\{y:T_r^{[1]}1_\Omega(y)>
                     \tfrac23(1+\beta_i-\beta_k)\}
                                  \quad\text{a.e.}          \tag{LT10}
\]
The threshold lies in \((0,1)\); equivalently
\(-1<\beta_i-\beta_k<1/2\). With centered prices the threshold
is \(2/3-\beta_k\). The other fractional possibility is a
constant probability vector with support \(S\) and
\[
 p_i=\beta_i+\lambda>0\ (i\in S),\qquad
 \lambda=\frac{1-\sum_{i\in S}\beta_i}{|S|},\qquad
 \lambda\ge-\beta_j\ (j\notin S).                             \tag{LT11}
\]
In particular for exactly two labels \(i,j\) the
probabilities are \((1+\beta_i-\beta_j)/2\) and
\((1+\beta_j-\beta_i)/2\). For centered prices the missing
label condition is \(\beta_k\ge-1/3\). Actual maximizers
have the strict bound \(\beta_k>-1/3\).
[Positive winning-score thresholds](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set)

If an original cell is bounded, it is absent from every
limiting transverse profile on an outgoing ray. In this
case each typical limit is either an ordinary two-label
stationary profile or the single constant split of the
two exterior labels. The estimates do not use a second
variation and leave open whether actual maximizing tails
attain the fractional alternatives.
