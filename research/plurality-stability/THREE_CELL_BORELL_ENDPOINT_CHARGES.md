# Initial Borell charge and conditional centroid dissipation

Fix \(0<\rho<1\). Let \(A\) be an ordinary planar
three-cell partition, and write \(f_i=1_{A_i}\). For the
surface formulas suppose the cells have locally finite
perimeter, their reduced boundaries have polynomial
Euclidean length growth, and on compact sets consist
of regular arcs except a surface-null closed exceptional
set. These hypotheses hold for a planar actual
noise-stability maximizer. The semigroup identities
at strictly positive times below apply more generally
to ordinary Gaussian partitions in any finite dimension.
[Regularity and growth at actual maximizers](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md)

Put \(h=e^{-s}\), \(t=h^2\), \(u_i=P_s f_i=T_hf_i\),
\(v_i=\Phi^{-1}(u_i)\), \(a_i=\nabla v_i\), and
\(\mathcal I(p)=\phi(\Phi^{-1}p)\). Let \(\nu_i\) be the
Gaussian perimeter measure of cell \(i\), including each
incident interface once for that cell. Define the unsigned
perimeter interaction
\[
        \Xi_\rho(A)=\sum_i\iint M_\rho(x,y)\,
                              d\nu_i(x)d\nu_i(y).
\]
Thus a single tagged wall has weight two in an own-tag
pairing, and two different tags have weight one.

## The exact initial charge

For \(F_s(A)=\mathbb E_\rho\sum_iJ_\rho(u_i(X),u_i(Y))\)
of (BS2), the right derivative at the ordinary partition is
\[
             F_{0+}'(A)=2\rho\,[\Xi_\rho(A)-S_\rho'(A)].
                                                               \tag{EC1}
\]
Here \(S_\rho'\) differentiates in \(\rho\) with \(A\) fixed.
More generally, on the separated two-charge path in
(OS2) with fixed residual \(r_0\in(0,\rho)\), its first
two-point charge tends at the initial time to
\(2r_0[\Xi_\rho(A)-S_\rho'(A)]\).
[The joint two-point dissipation (BS2)](THREE_CELL_JOINT_BORELL_STACKING.md)
[The separated observation path](THREE_CELL_BORELL_OBSERVATION_SCHEDULE.md#a-path-that-separates-the-two-joint-charges)

For the limit, near a regular boundary point \(x_0\) of
cell \(i\) with inward unit normal \(n_i(x_0)\), use
\(hx=x_0+\sqrt{1-t}\,v n_i(x_0)\). The Gaussian
halfspace blow-up gives
\(u_i(x)\to\Phi(v)\) and
\(\sqrt{1-t}\,a_i(x)\to n_i(x_0)\).
This follows by rescaling inside the Gaussian
conditional integral, also differentiating its density
once to obtain the numerator of \(a_i\). The normal
coordinate Jacobian for one endpoint is
\(\sqrt{1-t}\,h^{-2}(1+o(1))\) on compact regular
subarcs at bounded \(v\). Thus (BS2) converges to the
surface pairing of \(|n_i(x)-n_i(y)|^2\), since the
two-coordinate integral of \(k_\rho(v,w)\) is one.
In the separated path the observation correlation tends
to \(\rho\) and \(k_{r_0}\) again integrates to one.
Expanding the squared norm gives twice the unsigned
pairing minus twice the oriented normal pairing. The
latter is \(S_\rho'(A)\) by differentiating the Gaussian
density in correlation and integrating its mixed spatial
derivatives twice. Gaussian cutoffs justify this
integration by parts by the polynomial length condition.

Here is a domination argument for the limit that does not
require uniform tube geometry, junction angles, or a
uniform number of arcs near infinity. In the plane every
locally finite-perimeter set \(E\) satisfies
\[
 \sqrt{\min\{(G_1*1_E)(z),1-(G_1*1_E)(z)\}}
    \le C\int_{\partial^* E}e^{-|z-y|^2/C}\,d\mathcal H^1(y),
                                                               \tag{EC2}
\]
where \(G_1\) is the Euclidean standard Gaussian density.
The right side may be infinite. Translate to \(z=0\),
and choose the side \(E_0\) of the set whose volume in
\(B_1\) is at most \(|B_1|/2\). The other side then has
volume at least \(\pi/2\) in each \(B_j\), \(j\ge1\).
The relative planar isoperimetric inequality in \(B_j\)
therefore gives
\[
      |E_0\cap B_j|^{1/2}\le C j\,P(E;B_j).
\]
Indeed if \(E_0\) is the smaller side use the relative
inequality directly. Otherwise use it for the other
side, whose square-root volume is at least
\(\sqrt{\pi/2}\), while the square-root volume of
\(E_0\cap B_j\) is at most \(\sqrt\pi j\).
Decompose its Gaussian mass into successive shells and
use the subadditivity of the square root to obtain a
bound by \(C\sum_{j\ge1} j\,e^{-(j-1)^2/4}P(E;B_j)\).
Interchanging the sum and the positive perimeter measure
gives (EC2), since the sum of coefficients over
\(j\ge |y|\) is at most \(C e^{-|y|^2/C}\).

Scaling (EC2) at conditional variance \(1-t=\sigma^2\)
bounds \(\sqrt{\min(u_i,1-u_i)}\) by \(\sigma\) times
a wider Gaussian convolution of Euclidean arclength
at \(hx\). For any pair correlation \(c\) in a compact
subinterval of \((-1,1)\),
\[
 k_c(v,w)\le C_c
       \sqrt{\min(\Phi(v),1-\Phi(v))\,
              \min(\Phi(w),1-\Phi(w))}.
\]
Indeed \(k_c\le C_c e^{-(v^2+w^2)/(2(1+|c|))}\) and
\(1/(1+|c|)>1/2\); the scalar Gaussian lower tail bound
absorbs the polynomial factor. Also
\(\mathcal I(p)\le C\sqrt{\min(p,1-p)}\). These estimates
and \(\sigma|a_i|\le h\) dominate the normalized products
in (EC1) and the limit in (EC5) below by two widened
Gaussian surface convolutions. On integrating them
against the joint observation density, use
\(G_c(x,y)\le C e^{-c_0(|x|^2+|y|^2)}\) and complete
the square against the widened kernels. This gives
integrable weights \(C e^{-c_1(|z|^2+|w|^2)}\) on the
arclength source pair, uniformly for small \(\sigma\).
The observation tail \(|x|>R\) or \(|y|>R\) gives the
same bound times \(C e^{-c_2 R^2}\) by reserving half
of its Gaussian decay. A shrinking observation
neighborhood of the exceptional set in a fixed disk
has negligible contribution: split the corresponding
arclength sources between its doubled neighborhood
and its complement. The first term tends to zero
by the null exceptional-perimeter assumption and the
second has Gaussian suppression at scale \(\sigma\).
The same argument permits retaining disjoint smaller
compact regular subarcs, discarding the remainder
with arbitrarily small local surface measure. On the
retained normal charts the part with large scaled
normal coordinate is controlled by the Gaussian
widened kernel, and the halfspace blow-up applies
on bounded normal coordinates. This proves the
claimed limit. Continuity of \(F_s\) at zero and the
existence of the finite limit of \(F_s'\) give the
right derivative as in (EC1).

## Exact positive integrals along the zero-residual path

Set \(s_\rho=-\frac12\log\rho\). For \(0<s<s_\rho\)
let the observation correlation be \(\lambda=\rho/t\).
The two endpoint windows then have residual correlation
zero. Put
\[
 U_A(s)=\mathbb E_{\lambda}\sum_i
                     \mathcal I(u_i(X))\mathcal I(u_i(Y)),
 \qquad
 Q_A(s)=\frac{U_A(s)}{1-t}-S_\rho'(A).
\]
For brevity put \(I_i=\mathcal I(u_i(X))\) and use
primes at \(Y\). The two identities are
\[
 \begin{split}
 \frac{d}{ds}\big[(1-t)Q_A(s)\big]
        &=\mathbb E_\lambda\sum_i I_i I_i'|a_i-a_i'|^2,\\
 -\frac{d}{ds}Q_A(s)
        &=\frac{1}{1-t}\,\mathbb E_\lambda\sum_i I_i I_i'
              \left[\frac{2t}{1-t}-|a_i|^2-|a_i'|^2\right].
                                                        \tag{EC3}
 \end{split}
\]
Both right sides are nonnegative. They use the actual
same-label posteriors at both locations. In particular
\(Q_A(s)\ge0\), \(Q_A\) is nonincreasing, and
\((1-t)Q_A\) is nondecreasing. These implications
also hold without surface hypotheses, by the first
formula and the zero initial value of \((1-t)Q_A\).

To derive (EC3), use \(\mathcal I''(u)=-1/\mathcal I(u)\).
The off-diagonal second derivative of the product
\(\mathcal I(u_i(X))\mathcal I(u_i(Y))\) from the two
Ornstein–Uhlenbeck generators is cancelled by the
changing observation correlation, since \(\lambda'=2\lambda\).
The remaining two second derivatives give
\[
 U_A'(s)=\mathbb E_\lambda\sum_i I_i I_i'
                              (|a_i|^2+|a_i'|^2).
\]
For the mixed pairing of the gradient sizes one has
\[
 \mathbb E_\lambda\sum_i I_i I_i' a_i\cdot a_i'
 =\mathbb E_\lambda\sum_i\nabla u_i(X)\cdot\nabla u_i(Y)
 = t S'_{\lambda t}(A)=tS_\rho'(A).                         \tag{EC4}
\]
The Hermite contribution of degree \(m\) before
differentiation is multiplied by \(t^m\lambda^m\);
after the mixed derivative it has the multiplier
\(m t^m\lambda^{m-1}\), which gives (EC4).
For rigorous integration by parts first affinely clip
\(u_i\) to \([\varepsilon,1-\varepsilon]\).
Concavity of \(\mathcal I\) preserves the normalized
gradient cap, so the exact identities pass to the
limit on compact intervals of positive times. The
endpoint \(\lambda=1\) is obtained by the Gaussian
coupling and continuity.

Under the stated surface hypotheses the initial
halfspace calculation and domination used for (EC1)
give \(\lim_{s\downarrow0}U_A(s)/(1-t)=\Xi_\rho(A)\).
At \(s=s_\rho\), the observation is shared and the
two factors in the product agree. Let \(U\sim N(0,\rho I)\)
and write \(p_i,b_i,P_i\) for the mass, centroid and
Gaussian perimeter of the conditional standardized
cell \((A_i-U)/\sqrt{1-\rho}\). Then \(U_A(s_\rho)
=\mathbb E\sum_i\mathcal I(p_i)^2\).
A conditional normal integration by parts, or (EC4)
with \(\lambda=1\), gives
\(\mathbb E\sum_i |b_i|^2=(1-\rho)S_\rho'(A)\).
Thus the two limits are
\[
 Q_A(0+)=\Xi_\rho(A)-S_\rho'(A),\qquad
 Q_A(s_\rho)=D_{\rho,\rho}(A)/(1-\rho),                     \tag{EC5}
\]
where \(D_{\rho,\rho}\) is the unweighted conditional
centroid deficit in (BR2).

In particular integrating (EC3) gives two positive
representations:
\[
 \begin{split}
 D_{\rho,\rho}(A)
      &=\int_0^{s_\rho}
          \mathbb E_{\rho/t}\sum_i I_i I_i'|a_i-a_i'|^2\,ds,\\
 \Xi_\rho(A)-S_\rho'(A)-\frac{D_{\rho,\rho}(A)}{1-\rho}
      &=\int_0^{s_\rho}\frac{1}{1-t}\,
          \mathbb E_{\rho/t}\sum_i I_i I_i'
               \left[\frac{2t}{1-t}-|a_i|^2-|a_i'|^2\right]ds .
                                                              \tag{EC6}
 \end{split}
\]
The surface assumption is unnecessary for the first integral
because \(U_A(0+)=0\) for ordinary indicators. Despite zero
residual correlation, the first integral contains genuinely
different observing points for \(s<s_\rho\).

## Conditional perimeter and an actual-maximizer constraint

For \(U=\sqrt\rho X\) and a conditional cell as above,
\[
 P_i=\sqrt{1-\rho}\,(T_{\sqrt\rho}\nu_i)(X),\qquad
 b_i=-\sqrt{1-\rho}
              (T_{\sqrt\rho}(N_i\nu_i))(X),
\]
with \(N_i\) the outward normal of \(A_i\). This follows
by Gaussian scaling and integration by parts in the
conditional cell. Mehler semigroup then gives
\[
  \mathbb E\sum_i P_i^2=(1-\rho)\Xi_\rho(A),\qquad
  \mathbb E\sum_i |b_i|^2=(1-\rho)S_\rho'(A).
\]
Consequently the exact endpoint connection is
\[
 \frac{1-\rho}{2\rho}F'_{0+}(A)-D_{\rho,\rho}(A)
        =\mathbb E\sum_i(P_i^2-\mathcal I(p_i)^2)\ge0 .
                                                               \tag{EC7}
\]
The inequality follows by Gaussian isoperimetry for
the three conditional cells separately. The conditional
squared-perimeter slack equals \(1-\rho\) times the
second nonnegative integral in (EC6).

One can retain all three posterior masses in the lower
bound for this slack. Let \(\Gamma(p)\) be the minimum
total interface perimeter at masses \(p\). Gaussian
three-bubble gives \(\sum_iP_i\ge2\Gamma(p)\), while
individual isoperimetry gives \(P_i\ge I_i=\mathcal I(p_i)\).
Among nonnegative vectors \(x_i\ge I_i\) with
\(\sum_i x_i\ge2\Gamma(p)\), the smallest squared norm
is attained at \(x_i=\max(I_i,\tau)\), with \(\tau\)
chosen to attain the necessary sum, or zero if the sum
constraint is redundant. This follows by convexity and
pairwise exchange between coordinates above their floor.
Therefore
\[
 \mathbb E\sum_i(P_i^2-I_i^2)
      \ge \mathbb E\sum_i[\max(I_i,\tau(p))^2-I_i^2].
                                                               \tag{EC8}
\]
For an interior mass vector, a regular translated
simplex minimizes \(\Gamma\), and every cell is
strictly worse than a halfspace at its own mass.
Thus \(2\Gamma(p)>\sum I_i\) and the integrand in
(EC8) is strictly positive.
[Gaussian multi-bubble theorem of Milman and Neeman](https://arxiv.org/abs/1805.10961)

The slack has a positive uniform lower bound for
balanced planar partitions on every compact
correlation band inside \((0,1)\). For instance, for
a bounded set of shared observations choose a fixed
physical ball containing at least Gaussian mass \(1/6\) from
each cell. The conditional Gaussian
density on this ball is bounded below relative to
the ordinary density uniformly on the band and
bounded observation set, so all three conditional
masses are bounded away from zero there. This
observation set has probability bounded below.
The profile bound (EC8) is continuous and strictly
positive on the resulting compact interior mass
domain. For continuity of \(\Gamma\) there, use
the translated simplex mass parametrization and
its nonsingular centered facet Laplacian.

If \(A\) is an actual maximizer, let
\(\mathcal J_\rho=2\sum_e W_{ee}+\frac12\sum_{e\ne f}W_{ef}\)
be the positive equilateral surface test, with ordered sums.
Then \(\Xi_\rho=\mathcal J_\rho+\frac12\sum_{e\ne f}W_{ef}\).
Let \(R_\rho(A)\) be the flux-corrected squared residual
of (JT4). Combining (EC5)–(EC7) with (JT4) gives
\[
 \frac{D_{\rho,\rho}(A)
              +\mathbb E\sum_i(P_i^2-I_i^2)}{1-\rho}
      +\frac{1-\rho}{\rho}R_\rho(A)
       \ \le\ \frac12\sum_{e\ne f} W_{ef}.                  \tag{EC9}
\]
At a rightmost contact, \(S_\rho'(A)\le S_\rho'(T)\), so a
second necessary constraint from the same formulas is
\[
 \frac{\mathbb E\sum_i\max(I_i,\tau(p))^2}{1-\rho}
              \ \le\ \Xi_\rho(A),\qquad
 \frac{\mathbb E\sum_i |b_i|^2}{1-\rho}
              \ \le\ S_\rho'(T).
\]
The first bound in this last pair holds for every partition
in the stated surface class; only the second uses the
right-contact derivative. Formula (EC9) uses actual
maximality through the translation stability margin.
[Simultaneous label-direction test and residual (JT4)](THREE_CELL_COUPLED_TRANSLATION_TEST.md#a-lower-bound-using-unoriented-interface-measures)

These are constraints on two differently weighted conditional
defects. The lower bound (EC8) depends on the conditional
mass distribution itself. Neither the regularization
monotonicities nor the positivity of the slack compares it
between two different partitions.

## Both endpoint charges can favor the wrong balanced input

There is a concrete obstruction to making this comparison
using only separate endpoint orderings for all balanced
inputs. Let \(B\) be the ordinary balanced three slabs with
edges at \(\pm a\), \(a=\Phi^{-1}(2/3)>2/5\). For
\(997/1000\le\rho<1\) one has simultaneously
\[
          F_{0+}'(B)<F_{0+}'(T),\qquad
          D_{\rho,\rho}(B)<D_{\rho,\rho}(T).
\]
The second inequality is (BR3), derived by comparing the
conditional middle interval to its nearer halfspace. The
outer slab cells have no conditional centroid deficit.
For the first inequality only the middle label has two
different normals, so
\[
  F_{0+}'(B)=8\rho\,\phi_{2,\rho}(a,-a)
        =\frac{4\rho}{\pi\sqrt{1-\rho^2}}e^{-a^2/(1-\rho)} .
\]
At \(T\) the cross-ray pairing is
\[
 J_o=\frac{\pi/2-\arcsin(\rho/2)}
                  {4\pi^2\sqrt{1-\rho^2/4}}
       \ge\frac{1}{12\pi},\qquad F'_{0+}(T)=6\rho J_o.
\]
The formula follows by integrating the planar joint density
along rays at angle \(120^\circ\), or equivalently using
the quadrant probability at correlation \(-\rho/2\).
For \(d=1-\rho\le3/1000\), the slab charge is bounded by
\(4e^{-4/(25d)}/(\pi\sqrt d)\), which increases in \(d\)
on this interval and is less than \(1/100\) at \(d=3/1000\).
The tripod charge exceeds \(1/100\). Both strict reversed
endpoint comparisons thus occur in one ordinary balanced
partition, not just in incompatible conditional data.
The slab is not asserted to satisfy the right-contact
slope cap, and it is not an actual-maximizer example.
[Single-observation reversal (BR3)](THREE_CELL_BORELL_REVEAL_INTERPOLATION.md#the-single-observation-formula-and-a-strict-reversal)


## Dependence on the common endpoint

The conditional profile in (EC8) cannot by itself prove a
strict endpoint ordering from the balanced mean,
\(\mathbb E|p|^2=S_\rho(T)\), and the right-contact centroid
cap. This remains true if every individual posterior cell
partition is ordinary and all its masses are positive.

For a concrete test let \(\rho=4/5\), \(S=S_\rho(T)\), and
take \(x=(1+\sqrt{2S-1})/2\). Use a binary halfspace partition
with masses \((x,1-x,0)\), and uniformly permute the
three labels as an abstract conditional law. Then
\(\mathbb E p=(1/3,1/3,1/3)\) and
\(\mathbb E|p|^2=S\) exactly. Both perimeter-square and
centroid-square sums are \(2\mathcal I(x)^2\), with zero
conditional centroid deficit. This common value is
strictly below \((1-\rho)S_\rho'(T)\), and hence below
\((1-\rho)\Xi_\rho(T)\). Indeed the explicit simplex
formulas (D0)–(D2) give \(x>\Phi(91/100)\) and
\((1-\rho)S_\rho'(T)>29/200\).
Since \(x>1/2\),
\(2\mathcal I(x)^2\le2\phi(91/100)^2<7/50\).
The three numeric inequalities were checked by
96-bit Arb directly on those formulas.

For strictly positive masses, fix a small
\(\varepsilon>0\), solve
\(x_\varepsilon^2+(1-x_\varepsilon-\varepsilon)^2+
\varepsilon^2=S\) on the branch tending to \(x\), and
use consecutive slabs with masses
\((x_\varepsilon,1-x_\varepsilon-\varepsilon,\varepsilon)\).
The last cell is a far Gaussian tail. Their two boundary
densities tend to \(\mathcal I(x)\) and zero respectively,
so both strict inequalities persist and the conditional
centroid deficit tends to zero as \(\varepsilon\) decreases.
Uniform label permutation again gives the specified mean
and exactly the specified \(\mathbb E|p|^2\).
This is an abstract law of posterior partitions.
It does not come from conditioning one compatible
endpoint partition. Its role is to show that a
lower bound using only the two displayed mass statistics,
the upper centroid cap, and separately realizable
conditional partitions cannot force the desired ordering.
[Simplex value and derivative (D0)–(D2)](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

There is nevertheless a useful continuity conclusion for
actual maximizing sequences. Let \(A_n\to A\) in
Gaussian label distance and \(\rho_n\to\rho\) in a compact
interior correlation band, all \(A_n\) actual planar
maximizers. A subsequential tagged-surface limit can
only replace a portion \(\xi\) of one actual pair wall
\(i,j\) by equal walls \(i,k\) and \(k,j\), on a
dormant-score arc. This keeps the total perimeter
measures of \(i,j\) unchanged and adds \(2\xi\) to
the spectator perimeter measure. Thus if \(\xi_i\)
denotes the total split measure with spectator \(i\),
the limiting cell perimeter measures are
\(\nu_i^A+2\xi_i\). Kernel convergence on compact sets
and the uniform smoothed-tails estimate (TS7) allow
passage to the unsigned energies along the subsequence.
Writing \(\langle\mu,M_\rho\nu\rangle\) for the kernel
pairing, the excess above \(\Xi_\rho(A)\) equals
\[
 4\sum_i\big[
       \langle \nu_i^A,M_\rho\xi_i\rangle
             +\langle \xi_i,M_\rho\xi_i\rangle
       \big]\ge0 .
\]
It is strictly positive if there is nonzero splitting.
The fixed-shape derivatives converge by the Hermite
multiplier bound. Therefore \(\Xi_\rho\) and \(F'_{0+}\)
are lower semicontinuous along actual maximizing
sequences, with equality along every tagged limit if
there are no dormant-wall splits. The other charge
\(D_{\rho,\rho}\) is continuous along the sequence:
its \(\mathbb E\sum\mathcal I(p_i)^2\) term converges
from the strong \(L^2\) convergence of
\(T_{\sqrt{\rho_n}}1_{A_{n,i}}\), boundedness and
continuity of \(\mathcal I^2\), and its remaining term
is \(-(1-\rho_n)S_{\rho_n}'(A_n)\).
[Tagged averaging and smoothed kernel tails (TS1)–(TS7)](THREE_CELL_MAXIMIZER_TAGGED_SURFACE_COMPACTNESS.md)


## Signed variation of the raw boundary deficit

There is a further exact identity along varying endpoint
correlation. Let \(C_i\) be the conditional centered
second Hermite tensor
\[
 C_i=\int_{(A_i-U)/\sqrt{1-\rho}}
                  (zz^{\mathsf T}-\mathrm{Id})\,d\gamma(z),
 \qquad q_i=\Phi^{-1}(p_i).
\]
Then for every fixed ordinary partition with all label
masses positive,
\[
 \frac{d}{d\rho}D_{\rho,\rho}(A)
   =\frac{1}{1-\rho}\mathbb E\sum_i
                  \big[q_i^2|b_i|^2-\|C_i\|_{\rm F}^2\big].
                                                               \tag{EC10}
\]
Indeed \((\mathcal I^2)''(p)=2[(\Phi^{-1}p)^2-1]\).
Gaussian integration by parts with \(u_i=T_{\sqrt\rho} f_i\)
and \(s=-\tfrac12\log\rho\) yields
\[
 \frac d{d\rho}\mathbb E\sum_i \mathcal I(u_i)^2
    =\frac1\rho\mathbb E\sum_i(q_i^2-1)|\nabla u_i|^2
    =\frac1{1-\rho}\mathbb E\sum_i(q_i^2-1)|b_i|^2.
\]
The integrals are justified by affine clipping and the
normalized gradient bound. In particular
\(q_i^2|b_i|^2\le q_i^2\phi(q_i)^2\) is uniformly bounded.
Mehler differentiation gives
\(\nabla^2u_i=\rho C_i/(1-\rho)\).
The squared norm of this Hessian, integrated and summed
over labels, is \(\rho^2 S_\rho''(A)\) by the Hermite
multipliers \(m(m-1)\rho^m\). Subtracting the derivative of
\((1-\rho)S_\rho'\) gives (EC10).

The raw boundary deficit need not be monotone on
ordinary balanced inputs. Choose \(0<a<1<b\) such that
\(a\phi(a)=b\phi(b)\) and \(\gamma_1([a,b])=1/3\).
For \(a\in(0,1)\) the first equation determines a
unique \(b>1\), continuously, since \(x\phi(x)\) is
strictly increasing up to \(1\) and strictly decreasing
afterward. The interval mass tends to \(1/2\) as
\(a\downarrow0\) and zero as \(a\uparrow1\).
Use the labels \([a,b]\), \([-b,-a]\) and the complement,
with a cylindrical extension if desired. All three
ordinary second Hermite tensors vanish, since
\(\int_a^b(x^2-1)\phi(x)\,dx=a\phi(a)-b\phi(b)\).
The two mirrored intervals have nonzero opposite
first moments. In (EC10), as \(\rho\downarrow0\),
the posterior masses, centroids and second moments
converge to the ordinary ones. The integrands are
dominated by the scalar gradient bound and the
unconditional Gaussian second moment bound. Hence
\(D_{0,0}'(A)=\Phi^{-1}(1/3)^2 W_1(A)>0\).
On the other hand \(D_{\rho,\rho}\to0\) as
\(\rho\uparrow1\), since the smoothed indicators
converge to the original indicators and
\(0\le D_{\rho,\rho}\le\mathbb E\sum_i\mathcal I(u_i)^2\).
This only rules out universal monotonicity of the raw
endpoint charge. It does not impose its derivative sign
at an actual maximizer.

[Directed scalar checker](check_three_cell_borell_endpoint_charges.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_borell_endpoint_charges.py
