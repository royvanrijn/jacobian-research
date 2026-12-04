# Angular variance and phase prices at high correlations

For every positive correlation \(r<1\) and every nonzero angular
mode, the angular Mehler variance controls the corresponding
row-weighted variance with coefficient \(1-r^2\). This estimate can
retain part of the angular energy as a nonlinear loss in the priced
width comparison. At \(r=19/20\), a directed witness shows why this
can matter. The earlier linear phase pricing bound has a positive
floor for a particular balanced mixture of widths, even if it uses
all angular modes and arbitrary phase prices. Two rational inputs test stronger prices. A grouped variance
reserve from the first harmonic makes both mixture functionals
strictly negative.

[Exact diagonal and radial variance](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Fixed radial probes and local comparison](THREE_CELL_HIGH_ALIGNED_HERMITE.md)
· [Ollivier, Wasserstein contraction and \(L^2\) spectral gaps](https://arxiv.org/abs/math/0701886)

## Row-weighted angular variance

Use \(d=1-r^2\), \(d\nu(t)=e^{-t}dt\), and the modified Bessel
function \(I_m\). For each integer \(m\ge1\) define the nonnegative
joint density, row weight and variance form by
\[
 K_m(t,s)=d^{-1}e^{-r^2(t+s)/d}I_m(2r\sqrt{ts}/d),\qquad
 R_m(t)=\int K_m(t,s)\,d\nu(s),
 \qquad
 V_m(f)=\tfrac12\iint K_m(t,s)|f(t)-f(s)|^2\,d\nu(t)d\nu(s).
\]
In the aligned-arc gain, \(f_i(t)=\sin(m\pi p_i(t))/(m\pi)\)
for the three labels, and the loss from this mode is \(2\sum_i V_m(f_i)\).
For every \(f\in L^2(R_m\,d\nu)\),
\[
 V_m(f)\ \ge\ (1-r^2)\inf_b\int R_m(t)|f(t)-b|^2\,d\nu(t).
 \tag{HV1}
\]

To prove (HV1), normalize the joint density using its total mass,
and write \(\pi_m\) for the normalized marginal \(R_m\,d\nu\).
Set \(a=1+m/2\). The power series for \(I_m\) expresses the joint law of
\((T,S)\) as a mixture in an integer \(J\ge0\). Given \(J=j\),
\(T\) and \(S\) are independent Gamma variables of shape \(j+a\)
and scale \(d\). Before normalization the weights are
\[
 \omega_j=\frac{d\,r^{m+2j}\Gamma(j+a)^2}{j!\Gamma(j+m+1)}.
\]
The conditional law of \(J\) given \(T=t\) has weights proportional to
\[
 \frac{x^j\Gamma(j+a)}{j!\Gamma(j+m+1)},\qquad x=r^2t/d.
\]
By the beta integral this law is Poisson with a random mean \(xU\).
The density of \(U\) is proportional to
\(e^{xu}u^{a-1}(1-u)^{a-2}\) on \(0<u<1\).
Indeed, integrating the Poisson probabilities against that density
cancels the exponential and leaves the beta moments.

For \(x_2>x_1>0\), the conditional likelihood ratio for \(J\)
increases in \(j\), so the conditional distributions are
stochastically ordered. Their means satisfy
\[
 0\le \mathbb E[J\mid x_2]-\mathbb E[J\mid x_1]\le x_2-x_1 .
\]
For the upper bound write the mean as \(x-\mathbb E[Y_x]\), where
\(Y_x=x(1-U)\). The density of \(Y_x\) is proportional to
\(e^{-y}y^{a-2}(1-y/x)^{a-1}\) on \(0<y<x\). For \(x_2>x_1\) the
density ratio increases on \((0,x_1)\), and \(Y_{x_2}\) also has mass
above \(x_1\). Thus \(\mathbb E[Y_x]\) is nondecreasing. The same
inequalities hold at \(x_1=0\) by continuity.

Couple the two conditional counts monotonically, then couple
the gamma variables by adding independent exponential increments
of mean \(d\) for the excess in the larger count. The resulting
Markov operator \(P_m\) for \(S\) given \(T\) contracts the Lipschitz
seminorm in \(t\) by a factor at most \(r^2\). It is self-adjoint
on \(L^2(\pi_m)\) by symmetry of \(K_m\).
Since \(I_m(v)\le I_0(v)\) for \(v\ge0\) by the cosine integral,
\(R_m\le R_0=1\). In particular \(\pi_m\) has finite second moment.
For each centered bounded Lipschitz \(f\), invariance of \(\pi_m\)
and iteration of the contraction give
\[
 \|P_m^n f\|_{L^2(\pi_m)}
 \le r^{2n}\operatorname{Lip}(f)
           \|t+\mathbb E_{\pi_m}T\|_{L^2(\pi_m)}.
\]
The spectral theorem places the spectral measure of \(f\) in
\([-r^2,r^2]\), and density gives the same spectral bound on the
centered space. The identity
\(V_m(f)=(\int R_m\,d\nu)\langle f,(I-P_m)f\rangle_{\pi_m}\)
now gives (HV1). The coupling and estimate apply on the whole
radial half-line.

## Retaining the variance in a priced comparison

Let \(V_m^+\) be the positive semidefinite form obtained by
subtracting the right side of (HV1) from \(V_m\), and let \(B_m^+\)
be its associated bilinear form. For any phase test \(\psi\),
\[
 V_m(f)\ \ge\
 2 B_m^+(f,\psi)-V_m^+(\psi)
       +d\int R_m|f-b_f|^2\,d\nu,\qquad
 b_f=\frac{\int R_m f\,d\nu}{\int R_m\,d\nu}.
 \tag{HV2}
\]
This follows by expanding the nonnegative \(V_m^+(f-\psi)\).
It uses part of the original variance. Adding the new loss
on top of the original phase price would count that part twice.

Fixing the mean \(b_f\) gives a new pointwise negative quadratic
term in the width support problem. The mean is common across all
radial panels. It can be bounded by additional moment information
or covered by finitely many offsets. For an offset \(b\) with
\(|b-b_f|\le\eta\), replace \(b_f\) in (HV2) by \(b\) and subtract
\(d\eta^2\int R_m\,d\nu\) from the lower bound. This is the exact
mean-square error for an offset. On unselected angular modes
the original price bound remains available.

There is also a way to retain selected gamma conditional variances.
The same mixture gives the equality
\[
 V_m(f)=\sum_{j\ge0}\omega_j
          \operatorname{Var}_{\operatorname{Gamma}(j+a,d)}(f).
\]
A finite subcollection is a nonnegative form and can be reserved
in place of (HV1) in (HV2), using its own gamma-weighted means.
For a group of consecutive indices \(j_0,\ldots,j_1\) a
single offset suffices. Write \(g_j\) for the corresponding
gamma density relative to Lebesgue measure. Its logarithm is
concave in the shape parameter, so
\(g_j\ge\min(g_{j_0},g_{j_1})\) pointwise on the group. Taking
the infimum in the definition of variance gives the lower form
\[
 \sum_{j=j_0}^{j_1}\omega_j\operatorname{Var}_{\operatorname{Gamma}(j+a,d)}(f)
 \ \ge\
 \left(\sum_{j=j_0}^{j_1}\omega_j\right)
 \inf_b\int_0^\infty \min(g_{j_0},g_{j_1})(t)|f(t)-b|^2\,dt .
 \tag{HV4}
\]
If \(j_0<j_1\), the two densities cross at
\(d[\Gamma(j_1+a)/\Gamma(j_0+a)]^{1/(j_1-j_0)}\).
Thus the offset and both integrals involve explicit gamma weights.
Disjoint groups can be summed. One can also take convex combinations
of the resulting lower form and (HV1). All penalties use the same
widths \(p(t)\) and the same three label constraints.
For general reserve measures \(d\kappa_g(t)\), let \(M_g=\int d\kappa_g\)
and let \(b_g=M_g^{-1}\int f\,d\kappa_g\).
One pointwise price comparison at fixed offsets \(c_g\) also
covers all true offsets in any region satisfying
\[
 2\sum_g M_g|b_g-c_g|^2\le\epsilon
\]
if the comparison has spare margin \(\epsilon\). This follows by
completing the square in each variance. The same candidate
must supply the offsets and the projected radial moments. For
example, support bounds for their joint domain come from pricing
\(\int f_m\,d\kappa_g=M_g b_g\) together with the ordinary balance
and radial probe identities in the same pointwise label optimization.


## Obstruction to linear phase pricing at \(19/20\)

Fix the annulus-dependent rank-two radial row and probes in the
[input](three_cell_phase_price_obstruction.json). In the notation
of (SD5), write this row as \(A(t)\) and its penalty at the retained
moments as \(\mathcal Q(\beta_1,\beta_2)\). The checker verifies the
directed Gram inequality and radial tail bound for this row.

A probability distribution \(\lambda_t\) of width vectors on
each radial panel defines a balanced mixture when
\(\int \mathbb E_{\lambda_t}p_i\,d\nu=1/3\).
A pointwise support bound is at least its average under
\(\lambda_t\). The moment and balance Lagrange multipliers cancel
at the mixture's actual moments, for any choice of those prices.
The radius panels in the input are specified by rational endpoints
in the variable \(e^{-t}\), so balance is checked in exact rational
arithmetic. Each panel has finitely many rational width vectors.

For each \(m\), let \(f_m\) be the vector of the three sine
coefficients as above, \(\bar f_m=\mathbb E_{\lambda_t}f_m\),
and \(f_{m,*}\) the constant at equal widths. Linearized angular
variance with phase test \(\psi_m\) supplies a loss
\(2 B_m(f_m,\psi_m)-V_m(\psi_m)\), where \(B_m\) is the
bilinear form of \(V_m\). After averaging over \(\lambda_t\),
this is at most \(V_m(\bar f_m)\), by positivity of
\(V_m(\bar f_m-\psi_m)\). Therefore any such pointwise support
bound, with the fixed radial comparison, is at least
\[
 \mathcal Q(\beta_1,\beta_2)+\int A(t)\mathbb E_{\lambda_t}|p-p_*|^2\,d\nu
 +2\sum_{m\ge1}
   \left[
       \langle \bar f_m,K_m\bar f_m\rangle_\nu
       +\int R_m\left(\mathbb E_{\lambda_t}|f_m-\bar f_m|^2
                         -|f_{m,*}|^2\right)d\nu
   \right].
 \tag{HV3}
\]
The term \(\int R_m|f_m|^2\) comes from the exact diagonal and
has already been averaged. The quadratic pairing with \(K_m\)
uses the mean sine vector. The argument applies even to
arbitrary phase tests in every mode. A restricted family of tests
can only increase the lower bound on the priced value.

Using the exact rational mixture of 794 widths on 118 panels, the
checker encloses (HV3) in \((.0037,.0039)\).
Replacing the radial row and probe penalty in this expression by
the true radial energy of the mean widths gives a value below
\(-.02728\). This is an obstruction for the specified radial row
and the family of linear phase prices.

For a mode priced using (HV2), the corresponding functional of
the same mixture deducts
\[
 2d\int R_m(t)\mathbb E_{\lambda_t}|f_m(t)-\bar f_m(t)|^2\,d\nu(t)
\]
from (HV3). In fact \(b_f\) can be treated as an unrestricted offset
in the support bound. The best value for the fixed mixture is
then the row mean of \(\bar f_m\), independently of the pointwise
mixture variance. The optimal phase test for the fixed mixture is
\(\bar f_m\) in the form \(V_m^+\). The first harmonic alone
reduces this mixture's value below \(-.00039\); the first two
reduce it below \(-.0023\).

A [second balanced mixture](three_cell_phase_price_three_mode_obstruction.json)
for the same row still has a positive floor greater than \(.00013\)
after retaining the reserves (HV1) for the first three modes.
The first-harmonic estimate (HV4) with consecutive index groups
\([0,2],[3,6],[7,12],[13,20]\) instead makes the two mixture
functionals less than \(-.01663\) and \(-.00856\), respectively.
These numbers use (HV4) in place of (HV1). A certificate over a
moment region still has to handle all mixtures and all required
offsets.

The checker evaluates the angular kernel by positive powers
of \(r\), grouped by \(n=m+2j\) in the gamma mixture.
The coefficient before the binomial angular average is
\(d(2r)^n\Gamma(1+n/2)^2/n!\le d r^n(n+1)\).
This bound follows for \(n=1,2\) and then by the recurrence in steps
of two. For each width vector the squared sine sum is at most three,
and the absolute deviation from the simplex, including the pairing
and the within-panel variance, is bounded by the triangle inequality.
The checker adds the explicit upper bound
\(6d\sum_{n>N}r^n(n+1)/\pi^2\) for the discarded signed tail.
For the two fixtures it uses \(N=300\) and \(N=410\),
respectively. It computes the block deductions by splitting
gamma survival integrals at the exact crossings from (HV4).

[Directed obstruction and variance replay](check_three_cell_phase_price_obstruction.py)
· [Rational mixture, probes and radial row](three_cell_phase_price_obstruction.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_phase_price_obstruction.py


## Stronger variance with two shared means

In this section use \(h(t)=\sin(\pi p(t))\) componentwise.
The first-harmonic loss in the gain is \(2V_1(h/\pi)\).
For a nonempty finite group \(J\) of latent indices, let
\[
 u_j=\ell^{2j}\frac{\Gamma(j+3/2)^2}{j!(j+1)!},\qquad
 g_j(x)=\frac{e^{-x}x^{j+1/2}}{\Gamma(j+3/2)},\qquad
 w_J(x)=\sum_{j\in J}u_jg_j(x).
\]
Here \(\ell\) is a fixed lower correlation anchor and \(x=t/d\).
Put \(M_J=\sum_{j\in J}u_j\). Write \(G_{jk}\) for the Gram matrix
\[
 G_{jk}=\sqrt{u_ju_k}\int_0^\infty \frac{g_j(x)g_k(x)}{w_J(x)}\,dx,
 \qquad e_j=\sqrt{u_j/M_J}.
\]
It satisfies \(Ge=e\). The functions
\(\sqrt{u_j}\,g_j/w_J\) have matrix \(G\) in \(L^2(w_J\,dx)\).
Their projections off constants have matrix \(G-ee^{\mathsf T}\).
Thus if \(G-ee^{\mathsf T}\preceq(1-\gamma_J)I\), Bessel's
inequality for this finite family gives
\[
 \sum_{j\in J} u_j\operatorname{Var}_{g_j\,dx}(f)
 \ \ge\ \gamma_J\inf_b\int_0^\infty w_J(x)|f(x)-b|^2\,dx .
\]
For \(r\ge\ell\), coefficientwise monotonicity of \(r^{2j}\)
in the exact gamma mixture implies
\[
 2V_1(h/\pi)
 \ \ge\ \frac{2dr}{\pi^2}\sum_J \gamma_J
     \inf_b\int_0^\infty w_J(x)|h(dx)-b|^2\,dx .                 \tag{HV5}
\]
The groups in the sum must be disjoint.
The same reasoning applies to just the first 12 latent
components of the original variance. A finite phase expansion
that contains polar degrees through 23 can therefore use (HV5)
in its residual variance.

The directed Gram evaluation gives the following choices both
for \(\ell=22/25\) and for \(\ell=19/20\).
The second anchor gives the stronger row at \(r=19/20\).

| Choice | Latent indices | Certified \(\gamma_J\) |
| --- | --- | ---: |
| One mean | \(0,\ldots,5\) | \(1/2\) |
| Two means, first group | \(0,\ldots,3\) | \(16/25\) |
| Two means, second group | \(4,\ldots,11\) | \(3/5\) |

Only one vector of three label means per group is required.
At \(r=19/20\), the two groups give more variance than the
four minimum-density groups on both rational test mixtures.
The directed upper bounds on their priced functionals become
\(-.0189\) and \(-.0098\). The single group gives upper bounds
\(-.0094\) and \(-.0039\) on the same fixtures.

To verify a Gram entry, factor \(w_J\) as
\(e^{-x}x^{\min J+1/2}P(x)\).
The polynomial \(P\) has strictly positive coefficients and
positive constant term. On each interval of width \(1/256\)
up to \(x=32\), bound \(1/P(x)\) using its two endpoint values.
The numerator integral is a gamma moment and uses half-integer
survival values. Beyond 32 use \(1/P(32)\) for the upper tail.
The checker encloses \(G-ee^{\mathsf T}\) and verifies the
positive pivots of the difference from \((1-\gamma_J)I\).

[Directed spectral variance checker](check_three_cell_phase_spectral_reserve.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_phase_spectral_reserve.py

## The joint label domain of one sine mean

Each normalized mean \(b\) of \((\sin(\pi p_i))_{i=1}^3\)
under any common radial probability lies in the exact body
\[
 \mathcal C=\left\{b\in[0,1]^3:\ b_i\le\sum_{j\ne i}b_j,\
                         \sum_i\arcsin b_i\le\pi\right\}.        \tag{HV6}
\]
This is the convex hull of all pointwise sine vectors.
The triangle inequalities hold because widths \(p_i\) are
angles in units of \(\pi\), so their sines are proportional
to the lengths of the sides of a triangle, including degenerate
limits. Also \(\arcsin(\sin(\pi p_i))\le\pi p_i\).
Convexity of \(\arcsin\) on \([0,1]\) gives the convex hull inclusion.

For the other direction, the cube cut by the three triangle
inequalities has vertices \(0\), \((1,1,1)\), and permutations
of \((1,1,0)\). Indeed a vector with coordinate sum at most two
is a convex combination of the origin and the three pair
vertices, with coefficients \((b_i+b_j-b_k)/2\) on
the pair \(ij\). If its sum \(s\) exceeds two, subtract
\(s-2\) from every coordinate and divide by \(3-s\) to reach
the face of sum two. Each resulting coordinate is in \([0,1]\)
and the triangle inequalities follow from the sum and the upper
coordinate bound. The case \(s=3\) is the triple-one vertex.
An extreme point of \(\mathcal C\) with slack in the
\(\arcsin\) bound must be a vertex of this polytope.
The triple-one vertex is outside \(\mathcal C\). All the
remaining polytope vertices in \(\mathcal C\) are sine vectors.
At an active \(\arcsin\) constraint the inverse angles
\(p_i=\arcsin b_i/\pi\) already give a width vector.
This proves the claim. Different normalized radial means are
further constrained by their common width profile.
