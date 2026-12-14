# A shared radial profile and the unrestricted comparison through .90365

**CRM2.** In every dimension \(d\ge2\) and for \(0<r\le18073/20000=.90365\),
the regular simplex cylinder uniquely maximizes Gaussian noise
stability among balanced measurable three-cell partitions, up to
orthogonal maps, relabeling and null sets. The low-influence voting
bound follows for each fixed rate.

At the [JAM3 obstruction](THREE_CELL_JOINT_ANGULAR_MIXTURES.md#a-limit-of-the-three-separate-tests),
every angular mixture from the stated family gives less than .000062
of certified reserve. Retaining the radial error of three of those
same prices gives more than .00007285. The reason is that the
different radial tests all approximate **one** width function. We
can charge their discrepancies even though their quadratic forms
are different.

Use the [MS1 reduction and domain](THREE_CELL_D900_STOPPING.md#the-same-profile-at-every-rate).
Write \(f=p-\mathbf1/3\) for the centered circular proportions,
\(q=R^2/2,\ d\nu=e^{-q}dq\), and \(G(r)\le X_r\) for the ordinary
gain and the separately centered arc gain over the tripod. Use one
labeling with \(\beta_1=(x,y-x,-y)\) decreasing, \(B=|\beta_1|\)
and \(\beta_2=(u,v-u,-v)\). Put
\(a=.9025,\ b=.90365,\ c=.906,\ s(r)=\sqrt{1-r^2}/r\).

## Keeping the radial error

**CRM1.** On the remaining MS1 domain with \(B>.0128\), at least
one of the following holds.
\[
 X_a<-.0507 B^2,\qquad X_a<-.0000691,\qquad
 B<.05\ \text{and}\ X_a+.477X_c<-.0167 B^2.                 \tag{1}
\]
On that domain with \(B>.04\) we also have \(X_a<-.0000698\).

Use the [JAM1 prices, permutations and angular distances](THREE_CELL_JOINT_ANGULAR_MIXTURES.md#a-common-quadratic-optimization).
We improve only mixtures of single prices at \(a\).
Let \(L=(L_1,\dots,L_{48})^\top\) be the ordinary Laguerre
polynomials, \(S=\operatorname{diag}(a^j)_{j=1}^{48}\),
\(Y(g)=\int L g^\top d\nu\), and \(d\) the physical coefficient
column of the first probe, so \(d^\top Y(f)=\beta_1^\top\).
For price \(i\) use the stored balanced radial test \(g_i\), schedule
\(c_i(q)\), tail allowance \(e_i\), moment coefficient \(\tau_i\)
and fine sharp row \(w\) at \(a\). Put \(m_i=(c_i-e_i)w\).

In the [radial completion](check_three_cell_radial_residual_price.py)
the nonnegative form on balanced functions is
\[
 R_i(g)=\int m_i|g|^2d\nu-\|SY(g)\|_F^2
                         +\tau_i\|d^\top Y(g)\|^2 .
\]
After the tail estimate, the radial upper is
\(\int c_i w |f|^2d\nu+\tau_i B^2-R_i(f)\).
The support computation replaces the last term by
\(R_i(g_i)-2R_i(f,g_i)\), with the associated bilinear form.
This increases the upper by exactly \(R_i(f-g_i)\).
The [support checker](check_three_cell_radial_angular_price_secants.py)
keeps the fixed cost and the allowance for approximating the linear
coefficients. The separate angular tangent has its own squared error.
Consequently we can subtract \(R_i(f-g_i)\) **in addition** to
the angular error used in JAM1.

Let \(M_i\) be the Gram matrix of \(SL\) after subtracting its mean
in \(d\nu/m_i\), integrated against this same unnormalized measure.
The reciprocal weight is integrable, including at the origin.
For balanced \(g\), projecting \(m_i g\) onto these centered
polynomials gives
\[
 R_i(g)\ge\operatorname{tr}(Y(g)^\top H_iY(g)),\qquad
 H_i=S(M_i^{-1}-I)S+\tau_i dd^\top .
\]
These are the positive definite matrices from the
[annular Gram test](check_three_cell_radial_angular_probe_transition.py)
in physical coordinates. In particular centering is done separately
for each price, while \(Y(f)\) is common.

For weights \(t_i\ge0\) summing to one set \(Z_i=Y(g_i)\),
\(H=\sum t_iH_i,\ J=\sum t_iH_iZ_i,\ K=\sum t_i\operatorname{tr}(Z_i^\top H_iZ_i)\).
The averaged radial error is at least
\[
 K+2\lambda\beta_1-
 \operatorname{tr}\big((J+d\lambda)^\top H^{-1}(J+d\lambda)\big)   \tag{2}
\]
for every row \(\lambda\in\mathbb R^{1\times3}\).
Indeed add \(2\lambda(\beta_1-Y(f)^\top d)=0\) before minimizing
the quadratic over the common matrix. At the box center \(\beta_0\)
choose
\[
 \lambda=(\beta_0^\top-d^\top H^{-1}J)/(d^\top H^{-1}d).
\]
Keep this row fixed throughout the box. Subtracting (2) from the
JAM1 price changes only its affine part, preserving convexity.
At \((x,y)=(.0247,.0345)\), WC1 indices \(14,12,15\) in stored
order with weights \(.293654,.381142,.325204\) gain more than
.000011 from (2), independently of the second moment.

The checker computes the template integrals by differencing
\(e^{-q}(L_{j-1}(q)-L_j(q))\) at the step boundaries. It encloses
the solves in Arb and rounds each coefficient of the **negative**
of (2) upward on a \(10^{-16}\) grid, valid since \(x,y\ge0\).
Use the same integer subdivision and separate vertex maxima as
JAM1. The first cover gave 2,845 relative, 953 absolute and 173
two-rate leaves, including 354 using (2). There were 37 inner and
328 exterior leaves. The separate cover for \(B>.04\) gave 3,376
absolute leaves including 211 using (2), with 35 inner and 238
exterior leaves. Both use the JAM1 later prices unchanged.

## Propagation and equality

For the first alternative of (1) apply the
[AVM2 four-slab bound](THREE_CELL_ANGULAR_VARIANCE_MIXTURES.md#propagating-the-two-alternatives).
With \(z=(s(a)-s(r))/(s(a)-s(.9165))\) the upper on
\(s(r)X_r/B^2\) is \(-.0507(1-z)s(a)+.2753z\), increasing
and negative at \(b\).

For the last alternative suppose \(X_r\ge0\) somewhere on \([a,b]\).
With \(t=(s(a)-s(r))/(s(a)-s(c))\), the conditional
[SC92 comparison](THREE_CELL_D900_SIGNED_BAND_0920.md#a-weighted-endpoint-test-with-only-the-first-norm)
gives
\[
 0\le \frac{s(r)X_r}{(1-t)s(a)}
 \le X_a+\frac{ts(c)}{(1-t)s(a)}X_c+\frac{.02422t}{s(a)} B^2 .
\]
The two coefficients are below .477 and .0167. When \(X_c\ge0\)
this contradicts (1). When \(X_c<0\), [AVM1](THREE_CELL_ANGULAR_VARIANCE_MIXTURES.md)
gives at least \(\min(.0255,.000042/.05^2)=.0168\) in units of \(B^2\).

For the absolute alternative use the actual partition. Denote its
centered stability by \(F\), the tripod's by \(T\), and its Hermite
weights by \(W_n\) for \(n\ge1\). With \(\Delta=b-a\), set
\[
 (v,u_0)=(.9476,.42),\quad w_0=2v^2-1,\qquad
 (h,k,\ell,\delta)=(6.205367,.413991,5.838913,.015406).
\]
The following inequality holds for all positive integers \(n\).
\[
 \frac{b^n-a^n}{\Delta}+h a^n <
 k u_0^n+\ell(2v^n-w_0^n)+
 \delta(\tfrac12\mathbf1_{n=1}-\mathbf1_{n=3}).
\]
Check through 49 by rationals. For \(n\ge50\) the left side divided
by \(v^n\) is bounded by \((n/b+h)(b/v)^n\), decreasing from below
\(\ell\). By [JAM4](THREE_CELL_JOINT_ANGULAR_MIXTURES.md#a-necessary-relation-that-excludes-the-spectral-example)
we have \(W_1/2-W_3\le27/(64\pi)\).
Summing and applying [WC2](THREE_CELL_D900_WEIGHTED.md) at \(u_0\)
and the [rotation inequality](THREE_CELL_ROTATION_SLOPE.md) at \(v\) gives
\[
 F(b)\le (1-h\Delta)(T(a)-.0000691)
  +\Delta(kT(u_0)+2\ell/3+27\delta/(64\pi))<T(b)-2\cdot10^{-7}.
\]
Here \(1-h\Delta>0\). Also \(T(a)-.0000691<T(b)-\Delta T'(b)\).
The chord of \(F\) is strictly below the tangent of \(T\) at \(b\).
Both functions are convex by their nonnegative Hermite weights.

For \(0<B\le.0128\) AVM1 gives \(X_a\le-.0255B^2\).
Use the first [CT1 annular witness](THREE_CELL_D900_CONTACT_9025.md)
at \(b_1=.9037\) with the schedule adjustment of
[JAM2](THREE_CELL_JOINT_ANGULAR_MIXTURES.md#the-inner-region-and-equality),
\(\tau=.65498757\), tail .0007454477, width denominator 480 and
density 1100. The directed tests give the following bounds.

| Range of \(B\) | Grouped contrasts | Upper on \(X_{b_1}/B^2\) |
| --- | --- | ---: |
| \((0,.003]\) | no | −.037 |
| \([.003,.006]\) | no | −.022 |
| \([.006,.012]\) | no | −.006 |
| \([.012,.0128]\) | yes | −.002 |

The first test uses the ball comparison with no lower cap.
For any hypothesized competitive profile the SC92 chord on
\([a,b_1]\), at fraction \(p\) of its length in \(s\), costs
\(.02422t(b_1)^2p(1-p)B^2\), where \(t\) is the fraction on
\([a,c]\). Since \(.02422t(b_1)^2<.0255s(a)\), the left reserve
pays the debit. The right reserve ensures strictness.

At \(B=0\) use [IB92](THREE_CELL_D900_INNER_0920.md) and
[equal-width rigidity, dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).
The outer exclusions of MS1 and the earlier interval from JAM2
finish CRM2. By [CR6](THREE_CELL_CROSS_ROTATION.md) and IS92 a
finite cross-rotation level succeeds on \([a,b]\) at the cutoff
\(9/(8\pi)-1.68\cdot10^{-7}\). No level size is claimed.

## A necessary spectral condition at the two longer targets

**CRM3.** Suppose a balanced planar partition has moments in the
remaining MS1 domain with \(B>.04\). Write \(T_j\) for the tripod
weights and set
\[
 c_j=\sum_{\substack{1\le i\le j\\i\equiv j\bmod 2}}(W_i-T_i),
 \qquad P_m(d)=\sum_{j=2}^m(j-1)d^{j-2}c_j .
\]
If \(G(r)\ge0\) anywhere in \([a,d]\), then
\(\max_{2\le m\le N} P_m(d)>L\) in the corresponding row.

| \(d\) | \(N\) | \(L\) |
| ---: | ---: | ---: |
| .92 | 256 | .023824 |
| .95 | 512 | .008777 |

Indeed \(G(x)/(x(1-x^2))=\sum_{j\ge1}c_j x^{j-1}\).
Each \(|c_j|\le2/3\), giving uniform differentiability of the
series on \([a,d]\). If every prefix is at most \(L\), the derivative
through term \(N\) is at most \(L\) throughout that interval by
summation by parts with decreasing multipliers \((x/d)^{j-2}\)
starting at one. The absolute derivative tail is at most
\[
 E_N=\frac23\,d^{N-1}\frac{N-(N-1)d}{(1-d)^2}.
\]
In each row \((L+E_N)(d-a)a(1-a^2)<.0000698\), contradicting
the initial deficit from CRM1.

For example, consider **all** nonnegative normalized spectra whose
difference from the centered tripod is
\[
 x(1-x^2)(\alpha+\eta x)
   +\sum_{m\ge4,\ k\ge1} h_{mk}(x^{m+2k}-x^m),
 \qquad h_{mk}\ge0,\quad\sum h_{mk}<\infty .
\]
Here \(c_2=\eta\) and \(c_j\le0\) for \(j\ge3\), by division of
each difference by \(x(1-x^2)\). Nonnegativity at degree four gives
\(\eta\le T_4=15/(64\pi^2)<.023824\). Thus the first row excludes
this entire family on \([a,.92]\) in the stated region. It includes
the [FMP5 example](THREE_CELL_FIXED_MOMENT_095.md#why-all-the-odd-tests-still-leave-both-targets-open)
at the JAM3 moment pair. The second row alone does not exclude it,
since its \(c_2=.0235\).

There is no sign assumption on the \(c_j\) in the necessary test.
A blanket upper bound for actual partitions in the stated domain
fails by [SH3](THREE_CELL_SPECTRAL_HEADS.md#two-limitations).
The same note proves a joint first and second degree restriction
for competitors and gives a different finite test. The
restriction to the MS1 domain is explicit, especially at .95 where
the earlier outer exclusions have not been used. CRM3 gives no
unrestricted extension to either longer target.

## Replay

Run the [checker](check_three_cell_radial_mixtures.py) with assertions
enabled, NumPy and python-flint.

    python3 research/plurality-stability/check_three_cell_radial_mixtures.py

It checks the two covers, example, new inner comparisons, secant,
chord constants and derivative tails. The option `--cover-only` assumes
the four new inner comparisons. Both modes use the inherited
continuum caps including the JAM1 later prices, positive radial
forms, curvature bounds and reductions. This is an internal
computer-assisted proof.
