# A common width moment region for the labelled .920 comparison

The mixed-label certificate of (AL21) also bounds width laws that
are far from the fitted step law in absolute width distance.
The same pair inequalities can be used after changing the width
law. The conditional covariance and overlap debits have a common
quadratic upper in the new labelled widths.

[Mixed angular marginals and the fitted-law certificate (AL19)–(AL22)](THREE_CELL_D900_LABELLED_MARGINALS_0920.md)
· [The rational fitted law and the ordinary width hulls](THREE_CELL_D900_WIDTH_HULLS_0920.md)

## A width-dependent bound from one fixed dual

Let \(q\) be the fitted width law called fit208. Use the same
nonnegative Bernstein state densities and real centered label
frame as in (AL21). Let \(\Phi(t)\in\mathbb R^{21}\) comprise
the fourteen state densities followed by the seven signed
polynomial remainders in that certificate. Write \(p\) for the
widths of one ordinary balanced partition and
\(P_a(p)=\int\Phi_a(t)p(t)\,d\nu(t)\) for \(a\le14\).
Define
\[
 V(p)=1-|p|^2,\qquad
 \Gamma(p)=\operatorname{diag}(p)-pp^{\mathsf T},\qquad
 \delta=p-q .
\]
Here \(p,q,\delta\) in expressions under an integral are evaluated
at the same radius. Let \(D_0(p)\) denote the angularly constant
part of the signed head at \(r_0=.920\), with the exact finite
radial Hermite probes. Let \(U_q\) denote the directed AL21 upper,
less than \(2.76832\).

Once the dual factors are fixed, the Fourier coefficient of
each inequality in the replay is independent of \(p\).
All pair, circle, local covariance, and angular grid bounds
involving the state means are therefore unchanged if
\(P_a(p)=P_a(q)\) for every \(a\le14\).
The full covariance and its radial panel compressions are the
remaining covariance budgets. The full one is
\[
 S(p)=\int \mathcal B(t)^{\mathsf T}\Gamma(p(t))
                       \mathcal B(t)\,d\nu(t),\qquad
 \mathcal B(t)=\Phi(t)^{\mathsf T}\otimes L ,
\]
where the columns of \(L\) give the orthonormal two-dimensional
centered label frame. In this formula \(L\) maps from
the two centered coordinates to the three labels, so
\(\mathcal B(t)\) has size \(3\) by \(42\).

The arithmetic and geometric mean inequality controls the
entrywise dual residual at the new law using a linear functional
of \(S(p)\). For indices \(i,j\) and positive \(d_i=\sqrt{S(q)_{ii}}\),
\[
 \sqrt{S(p)_{ii}S(p)_{jj}}
 \le \tfrac12\left(\tfrac{d_j}{d_i}S(p)_{ii}
                        +\tfrac{d_i}{d_j}S(p)_{jj}\right).
\]
The right side equals the original residual bound at \(q\).
All \(d_i\) are positive because \(q\) is strictly inside
the label simplex and each feature is nonzero on positive
radial measure. Thus the residual adds a fixed nonnegative
diagonal multiplier to the full covariance budget. Combine
it with the full and panel covariance multipliers in the
proof of (AL21). More explicitly, embed every panel multiplier
in the full coordinates of its panel, multiplying by the
ordinary panel mass, and conjugate the scaled full multiplier
by its fixed positive diagonal scaling map. Add these positive
semidefinite matrices and denote their sum by \(Z_*\). Put
\(K(t)=\mathcal B(t) Z_* \mathcal B(t)^{\mathsf T}\).

For the signed radial remainder with weight function \(h_j\),
the total normalized covariance cap is \(I_j(p)^2\), where
\(I_j(p)=\int |h_j|\sqrt{V(p)}\,d\nu\).
Cauchy–Schwarz with the same radius law throughout gives
\[
 I_j(p)^2
 \le I_j(q)\int\frac{|h_j|}{\sqrt{V(q)}}\, V(p)\,d\nu .
\]
This too is equality at \(p=q\).
With the nonnegative dual multipliers \(\mu_j\) on these caps,
define
\[
 g(t)=\sum_j \mu_j I_j(q)\frac{|h_j(t)|}{\sqrt{V(q(t))}},
 \qquad M(t)=K(t)+g(t) I_3 .
\]
The single-frequency signed overlap caps are independent of
the widths and contribute the same terms as before. Expanding
the other covariance terms at \(q\) gives the bound
\[
 H_{r_0}(A)\ \le U_q+D_0(p)-D_0(q)
  +\int \bigl(\operatorname{diag}(K)-2Mq\bigr)\cdot\delta\,d\nu
  -\int\delta^{\mathsf T} M\delta\,d\nu
             \qquad(P_a(p)=P_a(q)\text{ for }a\le14).          \tag{AL23}
\]
All linear width terms use the same reference \(q\) and one
common set of labelled covariances. The negative quadratic
is control of variation within the radial states.

## One signed profile test and the full comparison band

Put \(a_m=(8-m)r_0^m\) and let \(u_m(t)\) be the normalized
angularly constant radial Hermite probe for \(m=2,4,6\).
Set \(d_m(q)=\int u_m(q-\mathbf1/3)\,d\nu\).
Use the rational \(3\) by \(14\) matrix \(\Lambda\) of the
[profile projection input](three_cell_d900_profile_projection_0920.json).
For \(m=2,4,6\) in order, write
\[
 e_m(t)=\sqrt{a_m}u_m(t)-\sum_{a=1}^{14}\Lambda_{ma}\Phi_a(t).
\]
The replay verifies
\[
   \sum_{m=2,4,6}\int \frac{|e_m(t)|^2}{g(t)}\,d\nu(t)<.052,
                \qquad \|\Lambda\|_{\mathrm F}^2<.55.         \tag{AL25}
\]
The bound uses the scalar curvature \(g\) alone. For each
piecewise polynomial term in \(g\) the checker bounds its
variation with centered Taylor coefficients on a subinterval.
It retains a positive lower bound for the sum of absolute
values. It then integrates the exact polynomial numerator by
Gaussian moments. In the last radial panel a term of \(g\)
has absolute value bounded below by the value at \(x=8\)
on the entire tail \(x\ge8\). The replay verifies its unit
positive slope and positive value there. Thus the tail uses
only exact polynomial Gaussian moments and a constant
positive lower denominator.

Let \(s\) be the \(14\) by \(3\) array of state mean changes
\(s_a=P_a(p)-P_a(q)\), and let \(D=\int g|\delta|^2\,d\nu\).
Cauchy–Schwarz and (AL25) give
\[
 \left(\sum_{m=2,4,6} a_m\left|\int u_m\delta\,d\nu\right|^2
                                                     \right)^{1/2}
 \le \sqrt{.052D}+\|\Lambda s\|_{\mathrm F}.
\]
The square of the right side minus \(D\) is at most
\(\|\Lambda s\|_{\mathrm F}^2/(1-.052)\).
In particular, for fixed state means at least \(.948D\)
of the scalar curvature remains after the radial Hermite
quadratic has been paid. Define the linear score of the
width difference by
\[
 {\cal T}(p)=\int\left[
   \operatorname{diag}(K)-2Mq+
        2\sum_{m=2,4,6} a_m u_m(t)d_m(q)
                    \right]\cdot\delta(t)\,d\nu(t).
\]

The same dual inequalities apply for variable state widths.
Let \(F(P)\) be the sum of the dual upper bounds that depend
only on the state table \(P=(P_a(p))_{a\le14}\).
These are the pair constants, circle and alias caps,
finite grid caps, mixed and same-label marginal constants,
and local label covariance budgets. The derivative of the
radial constant has already been included in \({\cal T}\).
The comparison for any balanced width law now gives
\[
 H_{r_0}(A)
 \le U_q+F(P(p))-F(P(q))
         +{\cal T}(p)+\frac{\|\Lambda s\|_{\mathrm F}^2}{1-.052}.
                                                               \tag{AL26}
\]
In fact the nonnegative \(K\) curvature remains available.
The displayed bound keeps the state and radial quantities
belonging to the same \(p\).

The following single budget defines a width moment region:
\[
  90\|s\|_{\max}+{\cal T}(p)
        +\frac{\|\Lambda s\|_{\mathrm F}^2}{1-.052}\le .00115 .
                                                               \tag{AL27}
\]
For example, the replay verifies this throughout either
of the following rectangular measured regions:
\[
\begin{array}{c|c}
 \|s\|_{\max}\text{ at most}&{\cal T}(p)\text{ at most}\\ \hline
 10^{-6}&.001\\
 10^{-5}&.00024
\end{array}
\]
The replay verifies that \(F\) is Lipschitz with constant
less than \(90\) in the state maximum norm. To obtain the
constant, charge twice the table change on pair products
and on a same-label collision constant. Each circle or alias
cap costs at most half the table change, by differentiating
the sine-square or Bernoulli-variance formula. In a projected
three-label triangle, three pair products and at most
three one-label marginals cost at most nine times the table
change. For each local \(\Gamma\) block the operator-norm
difference is at most five times the table change, since
\(\|P_a\|,\|P_a(q)\|\le1\). Multiply by the positive dual
trace. Finally a two-mode grid cap with weights \(c_j\)
is \(2\sum c_j\)-Lipschitz in the scalar grid mean. An array
of grid mean \(\mu\) can be adjusted to mean \(\mu'\) within
the unit cube with average absolute change \(|\mu-\mu'|\).
Its Fourier amplitudes have modulus at most one. Every
contrast used in the replay changes its mean by at most
twice the table change. The state Lipschitz estimate thus
requires no preservation of the integer strip of the grid
mean. Summing these bounds against the dyadic multipliers
gives the stated constant.

An alternative region retains the curvature debit explicitly.
Using \(2\sqrt{.052D}\|\Lambda s\|_{\mathrm F}
\le .208D+\tfrac14\|\Lambda s\|_{\mathrm F}^2\)
in the same argument gives the sufficient condition
\[
 90\|s\|_{\max}+{\cal T}(p)+\tfrac54\|\Lambda s\|_{\mathrm F}^2
  -\int\delta^{\mathsf T}K\delta\,d\nu-.74D \le .00115 .
                                                               \tag{AL28}
\]
Under (AL27) or (AL28) the replay obtains \(H_{r_0}(A)<2.76947\)
for every ordinary angular realization. To extend the
comparison in \(r\), for \(r\le r_0\) the head is at most
\(r/r_0\) times its \(r_0\) upper, since all its degrees
are positive. Above \(r_0\) use the ratio to the seventh
power. The necessary right-contact threshold \(C_8(r)\)
from (AL21) has \(C'_8(r)<2.76947/r_0\) on
\([.892,r_0]\) and is increasing on \([r_0,.92006]\).
The checker verifies these derivative inequalities directly
from the exact simplex formula on rational intervals.
It also verifies the comparison at the upper endpoint
using \(C_8(r_0)\). This yields a strict right-contact
margin greater than \(.0004\) on \([.892,.92006]\) for
both width regions.

## A class defined by exact linear moments

Split the radial axis at the step-law boundaries of \(q\), the
Bernstein support boundaries, and all roots in those pieces
of the finitely many nonzero \(h_j\). Write \(E\) for any
resulting interval. Suppose that for each label and each
integer \(k\) from zero through fourteen,
\[
                 \int_E x^k p_i\,d\nu
                    =\int_E x^k q_i\,d\nu,\qquad x=\sqrt t .
                                                               \tag{AL24}
\]
On each interval, \(\Phi\) is polynomial of degree at most
seven in \(x\), all the \(h_j\) have a fixed sign, and \(q\)
is constant. Thus the state means and the exact radial
Hermite head agree. The linear integrand in (AL23) is
piecewise polynomial of degree at most fourteen and its
integral against \(\delta\) vanishes. The quadratic debit
is nonnegative. It follows that \(H_{r_0}(A)<2.76832\) for
every ordinary angular realization with (AL24).

This can also be seen at the level of the individual
budgets. The signed linear terms of the local categorical
covariance cancel by (AL24), leaving
\(-\int\Phi\Phi^{\mathsf T}\otimes
              L^{\mathsf T}\delta\delta^{\mathsf T}L\,d\nu\).
Jensen's inequality for \(\sqrt{1-|p|^2}\) with density
\(|h_j|\) makes the residual variance cap smaller. Each
scalar bound involving only the state means is unchanged.

### Distance from the earlier width neighborhoods

The finite moment equations permit width laws with large
oscillations on the intervals. On each \(E\), apply the
finite atomless partition lemma of Dvoretzky, Wald, and Wolfowitz
with weights \(q_{E,i}\). Use the measures \(x^k\,d\nu\) for
\(0\le k\le14\) on \(E\), together with the extra finitely
many measures specified below. This gives a pure three-label
radial law \(p^\sharp\) satisfying the moment equations. Put
\(p_s=(1-s)q+sp^\sharp\) for \(0<s<1\). These ordinary width
laws have positive components at almost every radius and can
be realized, for example, by successive arcs on each circle.

Include the two labelled physical D900 probe densities
through their positive and negative parts in the atomless
partition lemma. Include the densities of all components
of the eleven anchors of the width hulls, with and without
the factor \(\sqrt{2t}\), and also the density \(\sqrt{2t}\).
All are integrable and atomless. For every width law \(h\)
in the hulls, the cross term between \(p^\sharp-q\) and \(q-h\)
now vanishes for both of these radial norms. The exact
matching label masses on each interval and the extra
\(\sqrt{2t}\) moment give
\[
 \begin{split}
 \int |p_s-h|^2\,d\nu
 &=\int |q-h|^2\,d\nu+s^2\int V(q)\,d\nu,\\
 \int \sqrt{2t}|p_s-h|^2\,d\nu
 &=\int\sqrt{2t}|q-h|^2\,d\nu
                       +s^2\int\sqrt{2t}V(q)\,d\nu.
 \end{split}
\]
At \(s=1/4\) the last terms exceed \(0.033\) and \(0.015\),
respectively. The first is also a lower bound for
\(\int\sum_i|p_{s,i}-h_i|\,d\nu\), since each difference has
absolute value at most one. These laws retain both physical
probe vectors of fit208. They satisfy (AL27) with zero
state and linear score change, and lie outside AL17 and
all the ordinary or weighted hull neighborhoods. Their ordinary
radial trace at \(s=1/4\) is the trace of \(q\) plus
\(\int V(q)\,d\nu/16\), by the same moment calculation around
the constant balanced law. The replay shows \(G(p_s)>.268\)
at this value of \(s\), so these widths also lie outside the
[tilted trace gate (TT1)](THREE_CELL_D900_TILTED_TRACE_0920.md).

[Atomless vector measure partition lemma, proof of Theorem 4](https://msp.org/pjm/1951/1-1/pjm-v1-n1-p06-s.pdf)


[Directed profile-moment replay](check_three_cell_d900_profile_moment_fibre_0920.py)
· [Rational state projection](three_cell_d900_profile_projection_0920.json)
