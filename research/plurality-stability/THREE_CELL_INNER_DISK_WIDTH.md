# Exclusion near a width supported on the inner Gaussian disk

Write \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), and
\[
B=[0,\log(3/2)],\qquad C=[0,\infty)\setminus B.
\]
Thus \(\nu(B)=1/3\). A width profile is a measurable function
\(p:[0,\infty)\to\Delta_3\) with \(\int p_i\,d\nu=1/3\)
for each label \(i\). Let \(X_r(p)\) denote the aligned-arc gain relative
to the regular three-sector simplex.

For every \(r\in[.88,.95]\), if any width satisfies
\[
\int |p_i-1_B|\,d\nu\le \frac{3}{250},
\]
then \(X_r(p)<0\). This excludes a neighborhood of the entire face with one
label placed on the inner disk. The other two widths are unrestricted
apart from balance and the pointwise simplex constraint. Circular
rearrangement transfers the bound to actual balanced partitions having
such a width. This is a profile exclusion over the indicated band.

## A balanced split on the complement of the disk

First fix \(p_3=1_B\). On \(C\), write \(p_1=1/2+h\) and
\(p_2=1/2-h\), where \(|h|\le1/2\) and \(\int_C h\,d\nu=0\).
The comparison profile \(p^{\rm disk}\) sets \(h=0\). Only pairs of
radii in \(C\times C\) affect the difference in the aligned pairing.

Use the angular primitive \(F_a\) from [the sharp pair
comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md) and define
\[
G_a(v)=\frac{F_a(1+v)+F_a(1-v)}2-F_a(1).
\]
For \(x,y\in[-1/2,1/2]\), the change of the joint angular pairing of the
two labels from equal widths to the splits \(x,y\) is
\[
G_a(x+y)-F_a(x-y).
\]
Indeed the two sum arguments are \(1+x+y\) and \(1-x-y\), and the two
difference arguments are opposites.

On \(0\le v\le1\), \(G_a''(v)=e^{-a\cos(\pi v)}/I_0(a)\) is
increasing, and \(G_a(0)=G_a'(0)=0\). Thus \(G_a(v)/v^2\) is
increasing. Also \(F_a(v)/v^2\) is decreasing, since \(F_a''\) is
decreasing on \([0,1]\). The normalized kernel is even and
two-periodic with mean one, so \(F_a(2)=2\). We obtain
\[
G_a(x+y)-F_a(x-y)
 \le (1-F_a(1))(x+y)^2-F_a(1)(x-y)^2
 = 2xy-2\sigma_a(x^2+y^2),
\]
where \(\sigma_a=F_a(1)-1/2\). This bound holds for every pair
of splits, including pure values.

Let \(K_0\) be the radial Mehler kernel and define
\[
J_r(t)=2\int_C K_0(t,s)\,\sigma_{2r\sqrt{ts}/(1-r^2)}\,d\nu(s).
\]
Extending \(h\) by zero on \(B\), integration gives
\[
X_r(p)\le X_r(p^{\rm disk})
   +2\left(\langle h,K_0h\rangle_\nu-\int_C J_r h^2\,d\nu\right).
\]
The directed comparison below establishes
\[
\langle h,K_0h\rangle_\nu
   \le \frac{99}{100}\int_C J_r h^2\,d\nu
\]
on the mean-zero subspace supported on \(C\), simultaneously for
all \(r\in[.88,.95]\).

## Directed restricted radial comparison

For each fixed \(r\), the row \(J_r(t)\) is nondecreasing in \(t\).
The function \(\sigma_a=\int_0^1(1-u)e^{a\cos(\pi u)}\,du/I_0(a)-1/2\)
is increasing in \(a\), by the nonnegative covariance of \(1-u\) and
\(\cos(\pi u)\) under the tilted law. Also \(K_0(t,s)d\nu(s)\) is a
stochastically increasing family in \(t\). With \(d=1-r^2\) and
\(k=r^2/(1-r^2)\), its law is a mixture of
\(\operatorname{Gamma}(1+j,d)\) with \(j\sim\operatorname{Poisson}(kt)\),
as follows from the power expansion of \(I_0\). The conditional gamma
laws increase in \(j\). The nonnegative test function
\(1_C(s)\sigma_{2r\sqrt{ts}/d}\) increases in both variables.

For the lower bound on each slab \([\ell,u]\), expand \(J_r(t)/2\)
in the positive odd polar powers. If
\(\cos^n\theta=\sum_m q^+_{n,m}\cos(m\theta)\), its \(n\)th coefficient
for odd \(n\), including the gamma tail from integration on \(C\), is
\[
\frac{(2\sqrt{kt})^n\Gamma(1+n/2)}{n!}\,e^{-kt}
\,\operatorname{Pr}\!\left\{G_n\ge (1+k)\log(3/2)\right\}
\sum_m\frac{2q^+_{n,m}}{(m\pi)^2},
\qquad G_n\sim\operatorname{Gamma}(1+n/2,1).
\]
Each summand is log-concave in \(k>0\). This follows from
log-concavity of \(k^{n/2}e^{-kt}\) and of the gamma survival
function. For a gamma density \(f\) of shape \(\alpha\ge1\) and rate one,
the survival divided by the density is
\(\int_0^\infty(1+y/x)^{\alpha-1}e^{-y}\,dy\) at \(x>0\).
It decreases in \(x\), so the logarithmic derivative of the
survival, \(-f(x)/\Pr\{G\ge x\}\), decreases. Taking the smaller value of each
summand at the two slab endpoints, then summing through odd
degree \(135\), gives a lower bound. Combining it with monotonicity
in \(t\) gives a positive step row \(w(t)\le J_r(t)\) on \(C\)
for the whole slab.

The nonconstant Laguerre modes \(L_j(t)\) of the radial OU operator
have eigenvalues \(r^{2j}\). For a finite head \(1\le j\le N\), form
the Gram matrix \(G\) of the functions \(u^j L_j\) on \(C\) under
\(d\nu/w\), after subtracting their means under that measure.
The centering leaves the \(h\)-moments unchanged by ordinary balance.
The Gram operator norm bounds the finite head, in units of
\(\int_C w h^2\,d\nu\). The omitted contribution is at most
\(u^{2(N+1)}/\inf_C w\) in the same units, by Parseval. The
checker tests positive pivots after subtracting \(G\) and this
tail bound from \((99/100)I\). It evaluates the Gram entries by
half-integer exponential moments of the step row.

On the same slabs the checker evaluates the upper polar-series
bound for \(X_u(p^{\rm disk})\) and adds
\(S_u(T)-S_\ell(T)\). This bounds \(X_r(p^{\rm disk})\) since
the noise stability of the fixed aligned-arc indicators is
nondecreasing in \(r\). The polar coefficient bound, tail, and
gamma panel integrations are the same as in the
[directed sharp midpoint comparison](check_three_cell_aligned_pair_midpoint.py).
All 60 adjoining slabs have a baseline upper bound strictly below
\(-.024\). The least negative enclosures, on the last slab, are
below \(-.02445028\).

## Transfer to the width neighborhood

For a balanced \(p\) with \(\int|p_3-1_B|\,d\nu\le3/250\),
form \(\widetilde p\) with \(\widetilde p_3=1_B\) by removing
the first two widths on \(B\). On \(C\), set the third width to
zero and distribute its former value to the first two labels
in the fixed proportions of their removed masses. The removed
total on \(B\) equals the available total on \(C\) by balance.
Thus \(\widetilde p\) is a balanced width profile, and
\[
\int\sum_i|p_i-\widetilde p_i|\,d\nu
 =2\int|p_3-1_B|\,d\nu.
\]
For each label choose centered arc indicators \(f_i,g_i\)
with widths \(p_i,\widetilde p_i\). Their \(L^1\) difference
equals the ordinary radial \(L^1\) difference of the widths.
The change of aligned stability is
\[
\sum_i \langle f_i-g_i,T_r(f_i+g_i)\rangle.
\]
Every score \(T_r(f_i+g_i)\) lies in \([0,2]\). The integral
of each \(f_i-g_i\) vanishes by balance, so the change is at
most \(\sum_i\|f_i-g_i\|_1\). This argument applies to
possibly overlapping centered arcs because each label is paired
separately. The transfer costs at most \(.024\), which is
strictly below the certified baseline gap.

## A linear probe cutoff at rate .90

At \(r=.90\) the directed point check gives
\(X_{.90}(p^{\rm disk})<-.0454\) and the same restricted spectral
bound. Hence the width neighborhood grows to distance
\(\delta=.0227\) at this rate.

Let \(\varphi\) be the probe of the point \(.90\) receipt in
[AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md), using its stored sign.
For each width \(p_i\), write
\(\beta_i=\int\varphi(t)(p_i(t)-1/3)\,d\nu(t)\).
If a profile survives the disk exclusion, then
\[
\int_Bp_i\,d\nu <1/3-\delta/2
\]
for each label by ordinary balance. For every
\(\lambda\in\mathbb R\) and \(\xi\ge0\), it follows that
\[
\beta_i
\le
\frac{\lambda}{3}+\xi\left(\frac13-\frac{\delta}{2}\right)
+\int [\varphi-\lambda-\xi1_B]_+\,d\nu
-\frac13\int\varphi\,d\nu.
\]
Indeed the price terms enforce the two mass bounds and
\((\varphi-\lambda-\xi1_B)p_i
\le [\varphi-\lambda-\xi1_B]_+\) pointwise.

In the check, let \(t_\pm=-\log(2/3\mp\delta/2)\),
\(\lambda=\varphi(t_+)\) and
\(\xi=\varphi(t_-)-\varphi(t_+)\). The latter is verified positive.
The probe is a polynomial in \(\sqrt t\). On \(0\le t\le50\)
the directed integral splits at the disk radius and uses shifted
polynomial range tests, exact Gaussian moments on sign-definite
intervals, and a range upper bound on the remaining small intervals.
On \(t>50\), the Cauchy–Schwarz tail costs at most
\(\|\varphi\|_{L^2(\nu)}e^{-25}+|\lambda|e^{-50}\).
The probe norm is bounded by the separate ordinary and associated
Laguerre norms and the squared triangle inequality. These tests give
\(\beta_i<.236917\) for each surviving label. The inner-disk width
itself has \(\beta_i>.23725\). This allows the disk exclusion
to remove a high-projection region in the fixed-rate radial probe
search without a grid hypothesis on the competing widths.

[Directed checker](check_three_cell_inner_disk_width.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_inner_disk_width.py --workers 6
