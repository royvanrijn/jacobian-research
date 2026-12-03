# Higher-order conditional radial comparison through 3503/5000

For \(69/100\le\rho\le3503/5000\), the exact independently
aligned-arc objective of every balanced measurable three-label
radial profile is at most the simplex value. Equality forces
all circular masses to be \(1/3\) almost everywhere.
Consequently the unrestricted balanced Gaussian three-cell
comparison and equality rigidity extend to \(0<\rho\le3503/5000\)
in every dimension \(d\ge2\).

## The directed extension

Apply the shifted conditional bootstrap (CC9)–(CC10) to the
sharp quadratic radial comparison. The starting gain \(12/25\)
uses the same-label and quartic inequalities within the aligned
objective. The proof leaves the angular deficit from enforcing
a joint partition available as a separate remainder. Thus the
bootstrap applies to every balanced simplex-valued radial mass
profile, including the independent aligned-arc representation.
[Conditional bootstrap and preceding interval](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md#directed-correlation-cover)
[Same-label angular reserve within the aligned objective](THREE_CELL_SAME_LABEL_VARIANCE_PENALTY.md)

On each rational correlation slab, use degrees through 224
or 256 at **every** stage. The larger Gram block reduces
the positive feature tail in the adverse-mode and residual
bounds used to improve the gain. Each strictly improved
coefficient is rounded down to a multiple of \(1/10000\).
The terminal comparison bounds the full centered norm,
including the omitted positive feature trace, by \(1999/1000\).
The preliminary radial reserve \(10^{-5}\), the row order
96 and the radial quadrature on \([0,12]\) with 512 panels
are kept throughout. The condition \(1/2<\kappa=\rho^2/(1-\rho^2)<1\)
ensures the weighted moment controls used by the bootstrap
have their stated domain.

The four adjacent covers use the following exact input widths.

| Interval | Slabs | Width | Feature degree |
| --- | ---: | ---: | ---: |
| \([69/100,3451/5000]\) | 16 | \(1/80000\) | 224 |
| \([3451/5000,6911/10000]\) | 45 | \(1/50000\) | 256 |
| \([6911/10000,173/250]\) | 45 | \(1/50000\) | 256 |
| \([173/250,1731/2500]\) | 10 | \(1/25000\) | 256 |

Strict negativity holds for every nonconstant balanced profile
because the final upper norm is below two and the row is positive
at every positive radius. Circular rearrangement transfers the
pointwise result to planar balanced partitions. Equality at
constant masses is the regular three-sector partition by the
equality case of circular rearrangement. Heilman–Tarter,
Theorem 1.9, reduces fixed-mass maximizers to a plane at positive
correlation. The interval adjoins the earlier unrestricted
certificate through \(69/100\).
[Equality for circular balance](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md)
[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)

## Six additional slabs

The same comparison with the settings of the last row certifies
six adjoining slabs of width \(1/25000\), beginning at \(1731/2500\).
Each uses the degree-256 Gram block and the full positive feature tail.
The largest terminal upper bound is below \(1.990786\).
The strict gain steps and terminal comparison extend both optimality
and equality rigidity through \(4329/6250=0.69264\).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_higher_order_conditional_shift_extension.py --verify --workers 6
~~~

[Extension checker](check_three_cell_higher_order_conditional_shift_extension.py)
· [Extension receipt](three_cell_higher_order_conditional_shift_extension_verification.json)

## Replay of the initial cover

Run each command from the repository root with Python 3.12.3,
python-flint 0.9.0, NumPy 1.26.4 and 110-bit Arb arithmetic.
The receipt normalizes the directed runs with the four band
settings above and stores every accepted gain path. The fixed
replay command rechecks the same slabs and asserts adjacency
and strict terminal comparison. The largest recorded upper
bound is (1.998990543487889).

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_higher_order_conditional_shift.py --workers 12
~~~

[Checker](check_three_cell_higher_order_conditional_shift.py)
[Verification receipt](three_cell_higher_order_conditional_shift_verification.json)


## Mixing two radial tilts

The direct comparison extends from \(4329/6250\) through \(3503/5000\).
The argument below uses no right-contact hypothesis. The comparison is strict
for every nonconstant balanced radial mass profile in the exact
independently aligned-arc objective. Circular rearrangement and
planar reduction give simplex optimality and its equality case for
all ordinary balanced three-cell partitions at every rate in the new interval.

Let \(d=1-\rho^2\), \(\kappa=\rho^2/d\), \(x=\sqrt t\), and
\[
 f_j(t)=t^{j/2}e^{-\kappa t},\qquad
 Z_j=\Gamma(1+j/2)d^{1+j/2},\qquad
 d\mu_j=\frac{f_j}{Z_j}d\nu,\qquad
 C=\frac{\rho d}{2\pi}.
\]
Write \(V_j=\operatorname{Var}_{\mu_j}(p)\) and
\(R_j=\int |p-p_*|^2d\mu_j\). The first-tilt gain in CC4–CC10
pays for \(Cg_1V_1\) using the linear coefficient of the
negative Taylor remainder and the positive Taylor remainder.
In the negative Taylor estimate (SR2), the coefficient
\((M(a)-I_0(a))/4\) has nonnegative odd Taylor coefficients
and vanishing even coefficients. Its cubic term alone pays for
\[
 C\,\frac{7\rho^2}{6}\,
      \mathbb E_{\mu_3\otimes\mu_3}[D(1-D/2)]
 \ \ge\ C\,\frac{7\rho^2}{6}(2/3-R_3)V_3,
 \qquad D=|p-q|^2 .
\]
Here the coefficient follows from the cosine-power expansion
in (SR7) and (JR3), and the last bound is
\(\mathbb E[D(1-D/2)]\ge V_3(1-\mathbb E_{\mu_3}|p|^2)\).
This is a distinct negative Taylor term.
[Sharp scalar remainders](THREE_CELL_SHARP_SCALAR_REMAINDERS.md)
[Radial separation of the cubic term](THREE_CELL_JOINT_RADIAL_DUAL.md#the-first-tilt-obstruction)

At each stage use the quadratic comparison with current
gains \(Cg_jV_j\) for \(j=1,3\), initially \(g_1=12/25\)
and \(g_3=0\). For the cubic correction add
\(2d Cg_3/Z_3\) to the quadratic coefficient of the positive
row polynomial and \(Cg_3/Z_3^2\) to the cubic kernel feature.
This is the variance identity (SV2). It includes the cubic row
term in the norm defining the trial direction and its residual.
The modal splitting, clipping and moment bounds establishing the
next first-tilt gain are unchanged. They apply whenever the new
corrected scalar upper form is nonnegative.

To update the cubic gain let \(J^\#\) denote the truncated
corrected row weight, with density \(xQ(x)e^{-\kappa x^2}/(4d)\)
relative to \(d\nu\). Write \(Q(x)=\sum_{j\ge0}q_jx^j\).
The directed centered operator calculation bounds an adverse
profile by \(p-p_*=A v\phi+z\), with unit \(v\phi\) in
\(L^2(J^\#\nu)\), \(\langle v\phi,z\rangle_{J^\#}=0\),
\(\|z\|_{J^\#}\le Ah\), and \(A\le A_{\max}\) by signed clipping.
For \(x>0\), two applications of AM–GM give
\[
 \frac{Q(x)}{x^2}\ge Q_{\rm low}
   :=q_2+2\sqrt{q_0q_4}+2\sqrt{q_1q_3}.
\]
Consequently
\[
 R_3\le
 \frac{4d}{Z_3Q_{\rm low}}
       A_{\max}^2(1+h^2).
\]
The right side comes from the supremum of \(d\mu_3/d(J^\#\nu)\)
and the exact orthogonal norm decomposition. Use its directed
upper bound in the cubic variance gain. Take each of the two new
gains to be the larger of the preceding valid gain and the
downward-rounded new lower bound. Induction applies to the same
hypothetical balanced profile of stability at least the simplex
value, because the two gain bounds spend disjoint terms.

### Mixed endpoints in scaled radial coordinates

On a slab \([l,u]\), set \(y=\sqrt{t/d}\) and divide the radial
form by \(d>0\). The radial kernel exponent becomes \(2\rho yz\)
and the two radial measures become
\(2y^{j+1}e^{-y^2}dy/\Gamma(1+j/2)\) for \(j=1,3\).
Hence both tilt variances use fixed measures in the new variables.
For the scalar row, let \(Q_\rho(y)=\sum_{n\ge1}b_n^\rho y^{n-1}\).
The normalized coefficients of the row and kernel are respectively
\[
 b_n^\rho =
     \frac{(2\rho)^n(M_n-P_n)\Gamma(1+n/2)}{n!},
 \qquad
 k_n^\rho =
     \frac{(2\rho)^n(M_n+P_n)}{2n!}.
\]
The two variance updates have coefficients linear in \(\rho\)
and preserve positivity of the row and kernel features. Therefore
the normalized finite positive kernel is bounded above by its
coefficient list at \(u\). The normalized positive row is bounded
below by the retained row polynomial at \(l\).
In the scaled quadratic form the respective diagonal and kernel
weights are \(y^2Q_\rho(y)e^{-y^2}dy/2\) and
\[
 \sum_n k_n^\rho
       \left|\int 2y^{n+1}e^{-y^2}(p(dy^2)-p_*)\,dy\right|^2 .
\]
There is no uniform replacement of the physical Gaussian balance
by balance at a single endpoint. With \(k=\rho^2\), the actual
condition is \(\int 2y e^{-(1-k)y^2}(p(dy^2)-p_*)\,dy=0\).
The three centered Gram integrals use exponents \(1,1-k,1-2k\)
for respectively two kernel features, a feature and the balance
vector, and the squared balance vector. The checker encloses
\(k\) on the full slab. The tilted trial moments and the
normalized-mean constraint are transformed by the same change
of variables. For the cubic density ratio the factor \(4d/Z_3\)
in the unscaled formula becomes \(4/\Gamma(5/2)\) for this row.

The positive feature tail is bounded by \(\tau\) times the
full corrected row norm. Thus any hypothetical improving profile
must satisfy that its finite kernel term is at least \(2-\tau\)
times the full corrected row norm. After division by \(d\) and
since \(2-\tau>0\), it also satisfies the same bound for the
left-endpoint polynomial row. The terminal norm test and the
amplitude estimates may therefore use the mixed endpoints together
with the tail coefficient on the whole slab.

### A smaller positive feature tail

For the folded even difference \(M_{2j}-P_{2j}\), its density
on \([0,1/3]\) is \(2-9v\). Its sign changes at \(v=2/9\).
The interval \([0,1/32]\) has mass \(119/2048\) in the positive
density, with \(\cos^2(\pi v)>99/100\). On the negative region
the squared cosine is below \(3/5\). Pairing the remaining
positive mass with the negative mass, then summing the even
series as in (SV5), gives for \(x\ge2,\ \kappa\ge1/2\),
\[
 J(t)\ge\frac{119}{8192}e^{-\kappa x^2}
       \big(e^{99\kappa x^2/100}-e^{3\kappa x^2/5}\big)
       \ge\frac{119}{16384}e^{-\kappa x^2/100}.
\]
The second inequality uses
\(1-e^{-39\kappa x^2/100}\ge1/2\).
Also the sum of the densities of \(M_n\) and \(P_n\) is at most
\(8/3\), so
\[
 M_n+P_n\le \frac{8}{3}\int_0^1|\cos(\pi v)|^n\,dv
            \le\frac{8}{3}\sqrt{\frac{2}{\pi n}}\qquad(n>0).
\]
For the last bound use \(\cos u\le e^{-u^2/2}\) on
\([0,\pi/2]\), which follows by integrating \(\tan u\ge u\).
With \(N\) the first omitted feature, \(\eta=1+199\kappa/100\)
and \(b=(2\rho/d)/\eta\), the same monomial integration as in (SV5)
bounds the outer tail by
\[
 \frac{16384b^N}{119d\eta(1-b)}\,\frac43\sqrt{\frac{2}{\pi N}}.
\]
Use the old small-radius bound and the smaller of the two valid
total tail bounds. The row corrections are nonnegative, so \(J\)
still gives a valid denominator bound in the trace estimate.

### Directed comparison through \(3503/5000\)

The directed comparison uses a degree-224 block, 64 direction bins,
128 amplitude bins and 512 Hermite quadrature panels through scaled
radius 17. The lower cover consists of one slab of width \(1/2500\)
and eight of width \(37/100000\) through \(87/125\).
Twenty-three further slabs of width \(1/5000\) extend it through
\(3503/5000=0.7006\). Each slab starts at the same two unconditional
gains and independently certifies a full centered norm below
\(1999/1000\), including the positive feature tail. The largest
upper bound on the 32 slabs is below \(1.998497\). This adjoins the
previous certificate and closes the unrestricted lower interval
through \(3503/5000\).

### Voting consequence

For balanced voting rules on \(\{1,2,3\}^n\) with independent
uniform votes, replace each vote independently by a fresh uniform vote
with probability \(1-\rho\). For any sequence of balanced rules with
maximum coordinate influence tending to zero, Theorem 7.1 of
Isaksson–Mossel transfers the stability asymptotically to that of
an ordinary Gaussian partition of the same masses. Lemma 7.3
identifies the limiting stability of plurality as the Gaussian
simplex stability. Thus for every fixed \(0<\rho\le3503/5000\) the
limsup stability of these rules is at most that of plurality.
[Isaksson–Mossel, Theorem 7.1 and Lemma 7.3](https://arxiv.org/pdf/0903.3362)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_cubic_tilt_comparison.py --verify --workers 12
~~~

[Two-tilt checker](check_three_cell_cubic_tilt_comparison.py)
· [Directed receipt](three_cell_cubic_tilt_comparison_verification.json)


### Limits of the two-tilt bound

The same point comparison succeeded at \(0.702\), but the
\(1/5000\)-wide slabs immediately above \(0.7006\) stalled
in the gain update in the tested run. At the point \(0.705\)
the update also stalled. In these tests the gains ceased to
increase before the centered norm reached the terminal bound.

The next unused odd coefficient in (SR2) supplies
\(C(149\rho^4/120)(2/3-R_5)V_5\), with \(R_5,V_5\)
defined using \(\mu_5\). Indeed
\(\cos^5 a=(10\cos a+5\cos(3a)+\cos(5a))/16\)
gives \(M_5-I_{0,5}=596/(225\pi^2)\).
Radial integration multiplies the coefficient of \(a^5\)
by \((2\rho)^5 d\Gamma(7/2)^2\).
A test using only the supremum of \(d\mu_5/d(J^\#\nu)\)
gave a raw-moment upper bound above \(0.81\) at the stall
at \(0.705\), so it supplied no usable fifth-tilt coefficient.
The weighted moment bound (CC8) or the signed clipping
reserve (CC9) can incorporate the radial variation of this
density ratio.


## Weighted odd-tilt extension through 1763/2500

### Capped weighted odd moments

Work in the scaled radius \(y=\sqrt{t/(1-\rho^2)}\) and use the same
mixed-endpoint row \(dJ^\#=y^2Q(y)e^{-y^2}dy/2\) as in the two-tilt
comparison. The coefficients of \(Q\) are nonnegative. Put
\[
 dm_j(y)=\frac{2y^{j+1}e^{-y^2}}{\Gamma(1+j/2)}\,dy,\qquad
 W_j=\frac{dm_j}{dJ^\#}.
\]
An adverse profile \(z=p-p_*\) with amplitude \(A\le A_{\max}\) and
orthogonal modal residual bounded by \(AH\) obeys
\(\int |z|^2dJ^\#\le E=A_{\max}^2(1+H^2)\).
For every \(\lambda\ge0\), the simplex constraint \(|z|^2\le2/3\) gives
\[
 \int |z|^2dm_j
 \le \lambda E + \frac23\int (W_j-\lambda)_+\,dJ^\# .
\]
This follows by subtracting \(\lambda\int|z|^2dJ^\#\) from the objective
and maximizing its remaining integrand pointwise over \([0,2/3]\).
The same inequality applies to a nonnegative linear combination of
the tilted densities.

For the single-tilt bound, replace each coefficient of \(Q\) in the
positive part by a directed lower endpoint \(q_k\), giving a lower
row \(Q_-\). The support of the positive part is one interval
because \(Q_-(e^s)e^{-(j-1)s}=\sum_k q_k e^{(k-j+1)s}\) is convex
in \(s=\log y\). For a selected rational \(\lambda>0\), a certified
positive sample brackets the two roots against zero and a
certified negative exterior sample. Let \([a_-,a_+]\) and
\([b_-,b_+]\) be the resulting root enclosures. An explicit upper
bound for the residual integral is
\[
 m_j([a_-,b_+])-\lambda
 \int_{a_+}^{b_-}\frac12 y^2 Q_-(y)e^{-y^2}\,dy .
\]
Every integral is a finite sum of incomplete gamma evaluations,
with the row integrand terms carrying factor \(q_k/4\) and shape
\((k+3)/2\). The numerical proposal of \(\lambda\) determines only
the rational witness. Each replay uses directed positive and
negative root signs and the directed gamma integral. If the
bracket is unavailable, the universal bound \(R_j\le2/3\) suffices.

The optional cubic resolver uses (CC8) above with the exact modal
orthogonality. For \(B\ge\sup W_3\) and \(\Lambda>B\), write
\[
 R_3\le A_{\max}^2\left[
   \Lambda(1+H^2)-\frac{\Lambda}
   {1+\int \phi^2(\Lambda-W_3)^{-1}dm_3}\right].
\]
Here \(\phi\) is the same normalized trial in the modal proof.
The checker obtains \(B\) by bracketing the unique minimum of
\(Q_-(e^s)e^{-2s}\) and evaluating all monomials at the minimizing
endpoint of that bracket. It bounds the integral on \([0,6]\) by
interval Riemann sums. On \([6,\infty)\), use
\(W_3\le B_{\mathrm{out}}\) obtained by retaining any row monomial
of degree at least three. Since \(\int \phi^2dJ^\#=1\),
the exterior cost is at most
\(B_{\mathrm{out}}/(\Lambda-B_{\mathrm{out}})\). Different
\(\Lambda\) values all give valid bounds and the checker takes the
smallest. It also retains the orthogonal spectral-cap estimate
\((\sqrt{M}+H\sqrt{B-M})^2A_{\max}^2\) when the upper bound
\(M\) on \(\int\phi^2\,dm_3\) is below \(B/(1+H^2)\).

To obtain all four odd gains in one iteration, the degree \(j\)
coefficient of \(M-I_0\) in (SR2) has
\[
 M_j-I_{0,j}
  = \frac{2^{3-j}}{\pi^2}
      \sum_{a=0}^{(j-1)/2}\frac{\binom ja}{(j-2a)^2},
 \qquad j=3,5,7,9.
\]
Indeed the binomial cosine expansion and
\(\int_0^1(1-2v)\cos(m\pi v)\,dv=4/(m\pi)^2\) for odd \(m\)
give the formula. Thus the independent retained coefficient in
units of \(C=\rho(1-\rho^2)/(2\pi)\) is
\[
 c_j(\rho)
 = \frac{4\rho^{j-1}\Gamma(1+j/2)^2}{\pi j!}
      \sum_{a=0}^{(j-1)/2}\frac{\binom ja}{(j-2a)^2}.
\]
The bound from this coefficient is \(c_j(2/3-R_j)V_j\).
The four gains and the original first-tilt gain are valid for
the same hypothetical profile. The third and fifth negative orders
supply their quartic terms directly. For the seventh and ninth
use (SR21)–(SR22), including the displayed fractions of the sixth,
eighth and tenth negative Taylor orders. The positive remainder
allocated to the first tilt is separate. The iteration can
update the five gains simultaneously, rounding every lower bound down.
[Simultaneous tilted quartic reserves](THREE_CELL_SHARP_SCALAR_REMAINDERS.md#simultaneous-tilted-quartic-reserves)

### Common-profile support for several tilts

Let \(w=\sum_j c_j\,dm_j/d\nu\), with \(c_j\ge0\), and write
\(J=dJ^\#/d\nu\). For any centered \(\xi\), \(\lambda\ge0\),
and \(\beta\in\mathbb R\), the ordinary balance and exact modal
orthogonality give
\[
 \sum_j c_j R_j\le
 \lambda A^2H^2+\beta A+
 \int\max_{z\in\Delta_3-p_*}
 [ w|z|^2-\lambda J|z-A\phi v|^2
       -\xi\cdot z-\beta J\phi v\cdot z]\,d\nu .
\]
Indeed the residual in the penalty is bounded by \(A H\), while
\(\int z\,d\nu=0\) and \(\int J\phi v\cdot z\,d\nu=A\).
For a fixed radius put \(a=w-\lambda J\) and
\(b=(2\lambda A-\beta)J\phi v-\xi\). The variable part of the
integrand is \(a|z|^2+b\cdot z\). If \(a\ge0\), its maximum
is attained at a vertex. If \(a<0\), it is attained at the
Euclidean projection of \(-b/(2a)\) onto the triangle.
This optimization is finite for every \(\lambda\ge0\).

For retention of \(\sum_j c_j(2/3-R_j)V_j\), the profile also
couples its tilted variances. Put \(\Gamma_j=\Gamma(1+j/2)\)
and \(d\eta(y)=2y e^{-y^2}dy\). Then
\[
 \Gamma_j^2 V_j=\tfrac12\iint |z(y)-z(y')|^2
       (yy')^j\,d\eta(y)d\eta(y').
\]
Hence \(\Gamma_{2n+1}^2V_{2n+1}\) is the sequence of moments
of \((yy')^2\) for the nonnegative weight
\((yy')|z(y)-z(y')|^2/2\) against \(d\eta(y)d\eta(y')\).
Likewise \(\Gamma_{2n+1}R_{2n+1}\) is the sequence of moments
of \(y^2\) for the weight \(y|z(y)|^2\,d\eta(y)\).
The Hankel and shifted Hankel matrices built from these
sequences are positive semidefinite. In particular the
variance coefficients in a combined raw-moment loss cannot
be varied independently of the profile. The retained
computations evaluate the earlier separate tilted bounds.


For independent copies \(P,Q\) under one tilt, let
\(X=P-\mathbb EP\), \(V=\mathbb E|X|^2\), and
\(\Sigma=\mathbb E XX^{\mathsf T}\). The exact quartic reserve is
\[
 \mathbb E[|P-Q|^2(1-|P-Q|^2/2)]
   =2V-\mathbb E|X|^4-V^2-2\operatorname{tr}(\Sigma^2).
\]
Expanding \(|X-X'|^4\) gives the formula since the two
mixed cubic-linear terms vanish by centering and independence.
The odd gains below use the lower bound in (SR7).
[Exact phase variances and radial feasibility](THREE_CELL_JOINT_RADIAL_DUAL.md)

### Directed extension with the capped moments

At \(141/200=0.705\) the initial capped estimates give
\(R_3<0.494197\), \(R_5<0.575942\), \(R_7<0.635504\), and
\(R_9<0.657912\). The fifth gain rounds down to \(0.0278\).
The cheap bound alone certifies this point, with centered norm
upper \(1.991731194263\).

The adjoining cover also uses the cubic resolvent.
Its 32 directed slabs extend the unrestricted interval
from \(3503/5000\) to \(1763/2500=0.7052\). The largest
full centered norm upper is below \(1.997415\).
The proof uses the same aligned comparison, circular
equality, planar reduction and fixed-rate voting transfer.
Replay checks exact adjacency and the same strict norm bound
including the positive trace tail on every slab.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_weighted_tilt_comparison.py --verify --workers 9
~~~

[Weighted-tilt checker](check_three_cell_weighted_tilt_comparison.py)
· [Directed receipt](three_cell_weighted_tilt_comparison_verification.json.xz)
