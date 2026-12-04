# Relative radial cutoff for the exact Gaussian transfer energy

A smooth radial partition of unity retains the exact Mehler
kernel and reduces the compact assignment comparison to
\(B_{12}\) on \([.90,.91]\) and \(B_{16}\) on \([.90,.95]\).
The exterior keeps a strict positive score-regret coefficient.
The proof applies to ordinary and fractional balanced
partitions in the plane.

Let \(f=1_A-1_T\) denote the label transfer, with the
simplex indicators fixed in the definition of \(f\).
Write
\[
 Q_r(g)=\langle g,T_rg\rangle,\qquad
 L[h]=-\langle h f,T_r1_T\rangle\quad(h\ge0).
\]
Here \(L[h]\) is nonnegative for a nonnegative weighting,
by the winner rule of \(T\). The exact deficit is
\(2L[1]-Q_r(f)\).
For fractional competitors use \(f=A-1_T\) for the corresponding
simplex-valued assignment.

## Exact cutoff identity

Fix a start radius \(R_0\) and a transition of length three.
Take \(\theta(x)\) to be zero on \(B_{R_0}\), equal to
\(\pi/2\) beyond \(B_{R_0+3}\), and affine in the radius in between.
Set \(\chi=\cos\theta\), \(\eta=\sin\theta\).
Then
\[
\begin{split}
 S_r(T)-S_r(A)
 &=2L[\chi^2]-Q_r(\chi f)+2L[\eta^2]-Q_r(\eta f)-E,\\
 E&=\iint f(x)\cdot f(y)\,[1-\cos(\theta(x)-\theta(y))]
                  M_r(x,y)\,d\gamma_2(x)d\gamma_2(y).
\end{split}                                                     \tag{IC1}
\]
The two energy terms retain their original common assignment.
This identity follows by expanding the two cut-off energies and
using \(\cos(\theta(x)-\theta(y))=\chi(x)\chi(y)+\eta(x)\eta(y)\).

The (ECP3) estimate gives \(Q_r(\eta f)\le k_b(R_0)L[\eta^2]\)
on the band \([.90,b]\). To check the weighting, on each ordered
transfer fiber in its reference pair coordinates let the depth
be \(t\ge0\). The weight \(\eta(\sqrt{s^2+t^2})\) is
nondecreasing in \(t\). Hence for \(0\le u<t\le2/5\) its value
at \(u\) is at most its value at \(t\). Apply the one-sided
fiber estimate of (ECP3) to the transfer times \(\eta\),
placing \(\eta(t)^2\) on the charge at \(t\). For fractional
transfers the product of the two assigned probabilities is at most
the assigned probability at \(t\). The deep \(L^2\) estimate
uses the same \(\eta^2\) weight. The signed edge grouping is
unchanged.

## A relative bound on the cutoff error

Conjugate \(M_r\) to Lebesgue measure, as in (ECP3).
Let \(K_\lambda\) be the isotropic two-dimensional Gaussian
density with variance \(\lambda^2=(1-r^2)/r\). The conjugated
kernel is \(K_\lambda(x-y)\) times
\[
          r^{-1}\exp\left(-\frac{1-r}{4(1+r)}
                                        (|x|^2+|y|^2)\right).
\]
Put \(a=9/10\), \(\lambda_{\max}^2=(1-a^2)/a\),
\(\lambda_{\min}^2=(1-b^2)/b\), and define
\[
 W(u,v)=a^{-1}\exp\left(-\frac{1-b}{4(1+b)}(u^2+v^2)\right).
\]
If the two radii are at least \(u,v\), this bounds the multiplier
from above. Write \(\ell=\pi/6\) for the cutoff Lipschitz bound.
For \(s=|x-y|\) the elementary widening bound is
\[
 [1-\cos(\theta(x)-\theta(y))]K_\lambda(x-y)
 \ \le\ \frac{4\ell^2\lambda_{\max}^2}{\exp(1)}
                                   K_{\sqrt2\lambda}(x-y).
                                                               \tag{IC2}
\]
Indeed the cosine difference is at most \(\ell^2s^2/2\).
Divide \(K_\lambda\) by \(K_{\sqrt2\lambda}\), obtaining
\(2e^{-s^2/(4\lambda^2)}\), and maximize the resulting
quadratic times exponential.

Here are two relative bounds for convolution of
\(g=|f|\sqrt{\phi_2}\) with \(K_{\sqrt2\lambda}\).
For support outside \(B_u\) with \(u\ge4\), the (ECP3) score
bounds give shallow cost at least \(c_s t\) and deep cost at
least \(c_d\), where \(c_s=29/20,c_d=49/100\) and the split
depth is \(H=2/5\).
For unrestricted support take \(c_s=1/2,c_d=1/5\):
the lower score bound from (ECP2) is concave in the depth,
increasing, and at \(H\) is greater than \(1/5\).
In either case, after restriction to the support of \(g\),
\[
 \langle g,K_{\sqrt2\lambda}*g\rangle\le C(c_s,c_d)L[1_{\rm supp}],
 \qquad
 C(c_s,c_d)=\frac{24 e^{H^2/4}}
      {c_s \sqrt{2\pi}\sqrt2\,\lambda_{\min}}+\frac2{c_d}.       \tag{IC3}
\]
To see this, apply the one-sided fiber estimate of (ECP3) to
each of the six shallow ordered transfers. Positivity and the
triangle inequality for the convolution form bound the
energy of \(\sqrt2\) times their sum by twelve times the sum
of their individual energies. On the deep transfers,
convolution contracts \(L^2\), and the sum of assigned
probabilities is at most one. Sum the shallow and deep
norm bounds by Cauchy–Schwarz against the two regret shares.
For fractional transfers, \(|f|\) is bounded by \(\sqrt2\)
times the total transfer probability, and its square is
bounded by twice that total. The same proof applies.

Set \(R_1=R_0-2\). A nonzero cutoff difference has some
endpoint at radius at least \(R_0\). For both endpoints
outside \(B_{R_1}\) apply (IC2) using \(W(R_1,R_0)\), and
then (IC3) with the exterior cost constants. This part of
\(E\) is bounded by \(c_1 L[1_{B_{R_1}^c}]\), where
\[
 c_1= \frac{4\ell^2\lambda_{\max}^2}{\exp(1)}
                     W(R_1,R_0) C(29/20,49/100).
\]
For the remaining pairs just one endpoint is in \(B_{R_1}\).
Then \(s\ge2\) and the cutoff angle difference is at most
\(\ell(s-2)\). Write \(s=2+t\). The bound obtained by dividing
by \(K_{\sqrt2\lambda}\) is at most
\[
 \ell^2 e^{-1/\lambda^2}
       \max_{t\ge0} t^2 e^{-t/\lambda^2}
       =4\ell^2\lambda^4\exp(-2-1/\lambda^2).
\]
Use \(W(0,R_0)\), absorb both orders together into the full
convolution, and use (IC3) with the unrestricted constants.
Thus \(E\le c_1 L[1_{B_{R_1}^c}]+c_0 L[1]\) with
\[
             c_0=4\ell^2\lambda_{\max}^4
            \exp(-2-1/\lambda_{\max}^2)W(0,R_0)C(1/2,1/5).
\]

## Compact comparison and finite exact features

Both bands have \(c_0<.0012\).
Substitute the bounds into (IC1), using that \(\eta=0\) on
\(B_{R_1}\) and \(2-k_b(R_0)-c_0-c_1>m_o\).
This gives
\[
\begin{split}
 S_r(T)-S_r(A)\ \ge{}&
 1.9988L[\chi^2\,1_{B_{R_1}}]
 +(1.9988-\bar c_1)L[\chi^2\,1_{B_{R_1}^c}]
 -Q_r(\chi f)+m_o L[\eta^2],\\
 &\begin{array}{c|c|c|c|c|c}
 b&R_1&R_0&\text{core radius}&\bar c_1&m_o\\\hline
 .91&7&9&12&.313&.360\\
 .95&11&13&16&.285&.510
 \end{array}
\end{split}                                                     \tag{IC4}
\]
All core features use the same pointwise label probabilities.
The smaller core reduces the region on which the joint
priced assignment must be optimized in the B17 strategy.

One may truncate \(Q_r(\chi f)\) to Hermite degree \(N\),
including its constant term. At any fixed \(r_*>b\), every
omitted interaction is at most
\[
 (b/r_*)^{N+1}Q_{r_*}(\chi f)
 \ \le\ (b/r_*)^{N+1}C_* L[1_{B_{R_0+3}}],
\]
where \(C_*\) is (IC3) with unrestricted score constants,
\(\sqrt2\,\lambda_{\min}\) replaced by
\(\sqrt{(1-r_*^2)/r_*}\), and the entire constant multiplied
by \(1/r_*\). For the last estimate use the unrestricted
conjugated kernel multiplier \(1/r_*\), the bound
\(|\chi f|\le |f|1_{B_{R_0+3}}\), and the actual-rate
score lower bounds. The weighted stability coefficients,
weighted regret, ordinary core masses and first moments
are linear features of a single assignment. Thus the
finite support calculation retains exact common prices,
ordinary balance with its exterior tolerance, and one shared
label vector. A strict sign for this remaining joint core
optimization has to be proved separately.

## The remaining candidate body on \([.90,.91]\)

By the [larger winner chart](THREE_CELL_LARGER_WINNER_BASIN.md),
a nonsimplex maximizer at any rate in the band must have mismatch
greater than \(D_*=1/2500\) with every centered simplex. Choose a
centroid-aligned reference and restrict its transfers to \(B_{12}\).
The restriction has mismatch greater than \(D_*-e^{-72}\).
Each core cell mass is at most \(1/3\), and the three nonnegative
mass deficits sum to \(e^{-72}\).

Let \(g_i=1_{A_i\cap B_{12}}\) and
\(\pi_r(x)=T_r1_{B_{12}^c}(x)\).
Each core point of \(A_i\) satisfies the necessary adjusted-score
comparison
\[
        T_rg_i(x)-T_rg_j(x)-(\beta_i-\beta_j)\ge-\pi_r(x)
                       \qquad (j\ne i).
\]
Indeed the omitted ordinary exterior label contrast takes values
between \(-1\) and \(1\), with support outside the core.
The tolerance can be computed as the conditional radial Gaussian
probability, or bounded above by
\(\exp[-(12-r|x|)^2/(2(1-r^2))]\) on the core.
The other score constraints can be retained together with this
same assignment and the same centered prices.

## A positive core score-loss bound and a shorter Hermite tail

Write \(D=\gamma_2(A\ne T)\) and let \(L_7\) be the unweighted
simplex score loss on \(B_7\). The mass of transfers in this disk is
at least \(D-e^{-49/2}\). For each ordered transfer use coordinates
\(t\ge0\) for the inward depth and \(z\) along the reference ray.
The reference cell is contained in \(z\ge-t/\sqrt3\).
For \(0\le s\le\tau=1/1000\), the Gaussian mass of all six
shallow transfer strips at depth at most \(s\) is at most
\(6\phi(0)\Phi(\tau/\sqrt3)s<1.2s\). The reference score gap
\(g_a(t)=[\Phi(2at/\sqrt{1-a^2})-1/2]/2\) at \(a=.90\)
satisfies \(g_a(t)\ge .82\min(t,\tau)\) by concavity and
monotonicity. Layer cake therefore gives
\[
          L_7\ \ge\ F(D):=.82\int_0^\tau
                               (D-e^{-49/2}-1.2s)_+\,ds.        \tag{IC5}
\]
The ratio \(F(D)/D\) is nondecreasing for \(D>0\), by dividing
the integrand by \(D\). At \(D_*\), the directed bounds give
\[
            F(D_*)>5.46\cdot10^{-8},\qquad
            2D_*/F(D_*)<14650 .
\]
Since \(\chi=1\) on \(B_7\), a candidate of stability at least
the simplex must have \(Q_r(\chi f)\ge1.9988L_7>1.09\cdot10^{-7}\)
by (IC4). Parseval also bounds the Hermite tail after degree \(N\)
in the exact compact interaction by \(2D(.91)^{N+1}\).
Throughout the remaining range \(D>D_*\), this is at most
\(14650(.91)^{N+1}L_7\). Degree 160 thus retains the entire
interaction with an additional regret charge below \(.004L_7\).
The degree-zero term is still required.

Consequently any remaining candidate satisfies the adverse sign of
the weighted core comparison in (IC4), its exact core mass and
mismatch tests, and these winner restrictions. A full core exclusion
must rule out their intersection, including every moment box beyond
the local radius. This reduction leaves no exterior-only branch.



## A finite core obstruction through .95

The [composed winner basin](THREE_CELL_NESTED_CONE_GEOMETRY.md)
on \([.91,.95]\) requires \(D>1/20000\) for any remaining
nonsimplex maximizer. In (IC4) use the \(B_{16}\) core.
Its mismatch exceeds \(1/20000-e^{-128}\), and its three mass
deficits sum to \(e^{-128}\). In the winner restriction use
\(\pi_r(x)=T_r1_{B_{16}^c}(x)\) with the same core assignments
and common prices.

Since \(\chi=1\) on \(B_7\) and this disk is inside the inner
regret range of (IC4), the same \(F(D)\) in (IC5) applies.
The directed bounds at \(D_*=1/20000\) give
\[
  F(D_*)>8.54\cdot10^{-10},\qquad 2D_*/F(D_*)<117100 .
\]
A candidate at least as stable as the simplex has
\(Q_r(\chi f)\ge1.9988 L_7>1.70\cdot10^{-9}\).
Parseval bounds the tail after degree 340 by
\(117100(.95)^{341} L_7<.004L_7\) throughout
\([.91,.95]\). Thus the remaining high-band comparison
uses one compact assignment with its exact score, retained
degree-zero and higher moments, imbalance tolerances, and
relative exterior residual. Its strict sign remains open.


## A centroid alignment obstruction for pair-moment relaxations

A relaxation that imposes centroid alignment only on averaged moments
can admit a distant feasible point even when it uses the exact Mehler
kernel, common prices and a single system of pair-assignment moments.

Fix the reference \(T\), and let \(T_\alpha\) denote its rotation by
\(\alpha\) with labels carried along. Put \(\theta=\pi/60\). Use one
latent fair coin to pick \(T_\theta\) or \(T_{-\theta}\) across the entire
plane. For the lifted variables use the average of their indicators
and the average of their pair products, with the **same** coin at both
endpoints. Each sample has zero centered winner prices. Each is
balanced and attains \(S_r(T)\) at every rate. Thus every affine
constraint in those first and pair moments that holds for these
assignments before imposing a gauge also holds for their average.
In particular the common assignment pair moments realize the exact
kernel energy, satisfy the lifted core winner inequalities, and
give the adverse sign of (IC4). This remains true for joint Gram
constraints valid for each sample before imposing alignment.

To check the gauge, let
\[
 b_i=\int x1_{T_i}(x)\,d\gamma_2(x),\qquad
 G(A)=\sum_i \left(\int x1_{A_i}(x)\,d\gamma_2(x)\right)b_i^{\mathsf T},
 \qquad
 \sum_i b_i b_i^{\mathsf T}=\lambda I_2.
\]
Here \(\lambda=9/(16\pi)>0\). For the two samples,
\(G(T_{\pm\theta})=\lambda R_{\pm\theta}\), so
\(\mathbb E G=\lambda\cos(\theta) I_2\succeq0\). The two rotated
simplexes differ on Gaussian mass \(3\theta/\pi=1/20\).
The triangle inequality gives average mismatch at least \(1/40\)
to every fixed labeled simplex, including any relabelled reference.
The example lies far beyond the basin \(1/2500\) in these lifted
distance tests. In the actual aligned assignment problem each sample
rotates back to its own simplex and has zero orbit distance.
The fractional assignment given by the pointwise mean alone
has stability \(S_r(T)-Q_r(1_{T_\theta}-1_{T_{-\theta}})/4\),
strictly less than \(S_r(T)\) by positivity of all OU eigenvalues.
The lifted agreement uses the mean of the products, which supplies
precisely the missing quadratic term.

### Lift the gauge along with the energy

Perform the orbit alignment before forming any pair products.
Its exact consequences include \(G=G^{\mathsf T}\) and \(G\succeq0\).
Define the weighted mismatch feature and a constant by
\[
 J(A)=\int |x|1_{\{A\ne T\}}(x)\,d\gamma_2(x),\qquad
 c=\max_{i,j}|b_i-b_j|.
\]
The representation \(G(A)-\lambda I_2=\int
x(b_{A(x)}-b_{T(x)})^{\mathsf T}\,d\gamma_2(x)\) gives
\(\|G-\lambda I_2\|_{\rm op}\le cJ\). Consequently every eigenvalue
\(g\) of an aligned moment matrix satisfies
\(0\le g\le\lambda+cJ\), hence \(g^2\le(\lambda+cJ)g\).
The resulting two tests are affine in the lifted pair moments:
\[
 \mathbb E(G_{12}-G_{21})^2=0,\qquad
 \mathbb E\big[(\lambda+cJ)\operatorname{tr}G-\|G\|_F^2\big]\ge0 .
\]
Indeed \(J\) and each entry of \(G\) are linear assignment features,
and the products use the same pair moments as the energy.
For the compact version, denote their restrictions to \(B_{12}\)
by \(J_c,G_c\). With \(m=\max_i|b_i|\) and
\(\Lambda=(12+1/12)e^{-72}\), integration by parts in the radial
Gaussian density gives \(0\le J-J_c\le\Lambda\) and
\(\|G-G_c\|_F\le m\Lambda\).
Thus the two directed tolerances can use
\[
  \mathbb E(G_{c,12}-G_{c,21})^2\le2m^2\Lambda^2,\qquad
  \mathbb E[(\lambda+cJ_c)\operatorname{tr}G_c-\|G_c\|_F^2]\ge-9\Lambda.
\]
For the second, use \(|\operatorname{tr}B|\le\sqrt2\|B\|_F\),
\(m<1/2,\ c<1,\ \lambda<1/4,\ \int |x|d\gamma_2<2\).
In particular \(\|G\|_F,\|G_c\|_F<1\). These estimates on each
linear feature bound the change of the second quadratic by less
than \(9\Lambda\). The restriction of each explicit rotated
sample has \(G_c=\alpha\lambda R_{\pm\theta}\) with \(\alpha>1/2\)
by radial integration. Its squared skew exceeds
\(\lambda^2\sin^2\theta\), so the core tolerance still rejects
the lift of that example.

On a mixture of orthogonal images of \(T\), the first test leaves
only the identity, the half turn and reflections.
The second term is zero at the identity, strictly negative at
the half turn, and equals \(-2\lambda^2\) for each reflection.
The combined tests therefore force the mixture to be supported
on the reference simplex. Both tests concern alignment before
averaging. General pair-moment candidates that pass them still
require a complete cover.

[Exact transfer and exterior score estimates](THREE_CELL_EXACT_KERNEL_CORE_PILOT.md)
· [Finite comparison (B17)](POSITIVE_CORRELATION_CONTINUATION.md)
· [Directed constants](check_three_cell_relative_radial_cutoff.py)

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_relative_radial_cutoff.py
~~~

## Continuous weighted panel moments for the compact interaction

For the three-sector reference \(T\), let \(f=1_A-1_T\) as a label vector. Let
\(L[\omega]\) denote simplex score regret weighted by \(\omega\). A balanced
partition is needed only when applying (IC4). Everything below about
approximating the interaction holds for all simplex-valued assignments.
The Gaussian core cutoff is \(\chi\) from IC4, with \(\chi^2+\eta^2=1\).
Use (IC1)–(IC4). For \(a=9/10\le r\le b=91/100\), set \(d=1-r^2\),
\(\lambda^2=d/r\), and \(\lambda_{\min}^2=(1-b^2)/b\). The planar Gaussian
density with covariance \(\lambda^2 I\) is \(K_\lambda\).

Use Lebesgue measure and define
\[
 b_r(x)=(2\pi)^{-1/2}\exp(-|x|^2/[2(1+r)]),
 \qquad g(x)=\chi(x)b_r(x)f(x).
\]
The conjugated Mehler kernel in ECP3 gives the exact identity
\[
 Q_r(\chi f)=r^{-1}\iint K_\lambda(x-y)g(x)\cdot g(y)\,dx\,dy.
\]
Partition the compact core into finitely many measurable panels \(C\)
with chosen centers \(c_C\) and \(|x-c_C|\le h_C\) on the panel. Keep
the common label-vector features, for \(j=1,2\),
\[
 m_C=\int_C g(x)\,dx,\qquad
 v_{Cj}=\int_C(x_j-c_{Cj})g(x)\,dx.
\]
They are linear in the actual assignment. Put
\[
 {\cal Q}_{\rm lin}=
 r^{-1}\sum_{C,D}\left[
 K_\lambda(c_C-c_D)m_C\cdot m_D+
 \sum_{j=1}^2\partial_j K_\lambda(c_C-c_D)
       (v_{Cj}\cdot m_D-m_C\cdot v_{Dj})
 \right].
\]
The sums use both orders including the diagonal. The same formula applies to arbitrary intra-panel assignments.

### Uniform relative error

Suppose \(h=\max_C h_C\le\lambda_{\min}/10\). For any pair
\(x\in C,y\in D\), let \(z'\) run along the segment from \(c_C-c_D\)
to \(x-y\). Put \(u=|z'|/\lambda\) and \(v=|x-y|/\lambda\), so
\(v\le u+1/5\). The two eigenvalues of \(D^2 K_\lambda(z')\)
in radial and orthogonal directions have absolute values at most
\(\lambda^{-2} K_\lambda(z')\max(1,|u^2-1|)\).
Since
\[
 -u^2/2+v^2/4\le -u^2/5+3/50,\qquad
 \max_{u\ge0}\max(1,|u^2-1|)e^{-u^2/5}=5e^{-6/5},
\]
division by \(K_{\sqrt2\lambda}(x-y)\) bounds the Hessian by
\[
 \|D^2K_\lambda(z')\|
 \le \frac{10e^{-57/50}}{\lambda^2}K_{\sqrt2\lambda}(x-y).
\]
Taylor's theorem, with the factor \(1/2\) in its remainder and
\(|(x-c_C)-(y-c_D)|\le 2h\), gives
\[
 |Q_r(\chi f)-{\cal Q}_{\rm lin}|
 \le \frac{20e^{-57/50}h^2}{1-b^2}
       \langle |g|,K_{\sqrt2\lambda}*|g|\rangle
 \le 1600 h^2 L[1].
\]
For the last inequality, \(|g|\le\sqrt{\phi_2}|f|\), so by positivity
and IC3 the convolution is at most
\(C(1/2,1/5)L[1]\). The scalar check is included below.
A mesh radius \(h=3/2000\) charges less than \(.0036 L[1]\).
Since \(L[1]=L[\chi^2]+L[\eta^2]\), subtract this coefficient from
both IC4 regret channels using the same assignment. No cutoff derivatives
enter the interaction approximation. Main limitations are the large
uniform mesh count and the indefinite finite quadratic dependence on
the centered moments, which require a separate global optimization.

### Local error aggregation for adaptive panels

The sharper valid remainder uses one fixed majorant \(H_{CD}\) on
\(\|D^2K_\lambda(z')\|\) over all segments above. Define the linear
absolute transfer features
\[
 D_C=\int_C \chi(x)b_r(x)
         \sum_{j\ne T(x)}1_{A_j}(x)\,dx .
\]
For fractional assignments, replace the label indicators inside that
sum by their probabilities. At each point, \(|f|\) is at most
\(\sqrt2\) times the outgoing transfer probability. Thus
\(\int_C|g|\le\sqrt2 D_C\). Taylor's theorem gives the alternative
\[
 |Q_r(\chi f)-{\cal Q}_{\rm lin}|
  \le \frac1r\sum_{C,D} (h_C+h_D)^2 H_{CD} D_C D_D .
\]
For an explicit distance-decaying choice let
\(s_{CD}=(|c_C-c_D|-h_C-h_D)_+\) and \(u_0=s_{CD}/\lambda\).
The above derivative formula gives
\[
 H_{CD}\le \frac1{2\pi\lambda^4}
 \max\left(e^{-u_0^2/2}, (w^2-1)e^{-w^2/2}\right),
 \qquad w=\max(u_0,\sqrt3).
\]
Indeed \(e^{-u^2/2}\) decreases on the positive half-line and
\((u^2-1)e^{-u^2/2}\) increases to \(\sqrt3\) and then decreases.
This retains weighted joint transfer products, so a pure panel costs
zero and separated coarse panels interact with an explicit Gaussian
factor. Use this estimate alone or take its minimum with the previous
relative bound. Boxes for the candidate moment vector and the rate can
enclose the right side directly. Panel moments, winner rows and prices
must continue to describe one assignment. This is a relative enclosure
for the interaction, with no numerical exclusion of the complete B12
candidate body yet.

The [directed scalar replay](check_three_cell_relative_radial_cutoff.py)
encloses the coefficient of \(h^2 L[1]\) by \(1578.66\).
