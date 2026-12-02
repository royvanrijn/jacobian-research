# Constrained adaptive calibration at a three-cell contact

Let \(A\) range over ordinary balanced planar three-cell Gaussian
partitions and \(T\) be the regular simplex. Write \(V(r)=\max_A S_r(A)\)
and \(D_r(A)=S_r(T)-S_r(A)\). Use \(\mathcal F_{r,D}\) for the
adaptive surface energy with \(2\le D\le\infty\) direction coordinates.
The normal field of a finite-energy partition has squared energy
\(S'_r(A)\). It attains the adaptive supremum at a global maximizer
and at \(T\). The planar class suffices for the unrestricted Gaussian
optimum by fixed-mass dimension reduction.
[Normal saturation](THREE_CELL_ADAPTIVE_NORMAL_SATURATION.md)
[Adaptive directions and perimeter compactness](THREE_CELL_ADAPTIVE_SURFACE_VARIATIONAL_PROBLEM.md)
[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)

## Local calibration and the global obstruction

On each compact correlation band \(I\subset(0,1)\) there are
\(\epsilon,c,\lambda>0\) such that, for every \(r\in I\),
\[
 \mathcal F_{r,D}(A)^2-S'_r(T)+\lambda D_r(A)
                       \ \ge\ c\,d(A,\operatorname{Orb}T)^2
 \quad\text{if }d(A,\operatorname{Orb}T)<\epsilon .          \tag{CA1}
\]
Indeed, use the nearest first-moment alignment \(T_A\).
Measurable local growth gives \(D_r(A)\ge c_0 L_r(A;T_A)\)
and \(L_r(A;T_A)\ge c_1 d(A,\operatorname{Orb}T)^2\).
The holomorphic score-regret bound gives
\(|D'_r(A)|\le C L_r(A;T_A)\), with the shape and its alignment
held fixed in the derivative. The normal competitor gives
\(\mathcal F_{r,D}(A)^2-S'_r(T)\ge-D'_r(A)\).
Choose \(\lambda>C/c_0\).
[Measurable local growth (DL1)](GAUSSIAN_SIMPLEX_DIMENSION_FREE_LOCAL_GROWTH.md)
[Score-relative derivative bound (CT5)](THREE_CELL_CORRELATION_CONTACT.md#a-holomorphic-estimate-relative-to-score-regret)

Let \(J_0\) be a compact subset of correlations where \(T\) is
globally optimal. A uniform version of (CA1) for **all** balanced
planar \(A\), without the distance restriction, is equivalent to
strictness on all nonsimplex ties at \(r\in J_0\):
\[
            S_r(A)=S_r(T),\quad A\notin\operatorname{Orb}T
              \quad\Longrightarrow\quad
                  \mathcal F_{r,D}(A)^2>S'_r(T).           \tag{CA2}
\]
Necessity follows by substituting the tie. For sufficiency, (CA1)
handles the local neighborhood. If no finite penalty gives a
positive uniform lower bound outside it, choose \(r_n\in J_0\)
and \(d(A_n,\operatorname{Orb}T)\ge\epsilon\) with
\(\mathcal F_{r_n,D}(A_n)^2-S'_{r_n}(T)+nD_{r_n}(A_n)\le1/n\).
Here \(D_{r_n}(A_n)\ge0\), so the energies are bounded and
\(D_{r_n}(A_n)\to0\). The perimeter bound
\(P_\gamma(A)\le \mathcal F_{r,D}(A)\) gives planar Gaussian
label compactness. Take a limit \(r,A\). Stability is continuous
under label convergence and in \(r\). The adaptive functional is
jointly lower semicontinuous: each fixed smooth compact test
in the bulk divergence representation (AS2) depends uniformly
continuously on \(r\) on its spatial support, and the functional
is a supremum of these tests (also over finite ranks for
\(D=\infty\)). The limit therefore ties, stays at distance at
least \(\epsilon\), and has \(\mathcal F_{r,D}(A)^2\le S'_r(T)\).
This contradicts (CA2). A positive lower bound outside the
neighborhood bounds a positive multiple of \(d^2\), since the
label distance is at most one.

At a tie \(A,T\) approached by simplex-optimal correlations
from above, \(D_r(A)=0\) and \(D'_r(A)\ge0\). Thus
\(\mathcal F_{r,D}(A)^2=S'_r(A)\le S'_r(T)\).
A proof of (CA2) at such a contact would extend the simplex-optimal
component downward from its near-one interval, by strong
maximizer compactness and (CA1)'s local stability input (DL1).
At a tie approached
from below alone the slope inequality reverses.

## Adaptive response to a change in correlation

Fix an actual balanced maximizer \(A\) at \(s\).
Orient each regular interface \(e=(i,j)\) from \(i\) to \(j\), with
normal \(N_e\), tangent \(\tau_e=JN_e\) for the positive right-angle
rotation \(J\), and Gaussian surface measure \(\nu_e\).
Let \(a_e=|\nabla T_s(1_{A_i}-1_{A_j})|\), write \(\nu\) for
the tagged measure, and set \(\|u\|_a^2=\int a|u|^2\,d\nu\).
Use the scalar interaction \(K_t\) with kernel
\((d_e\cdot d_f)M_t(x,y)\) and tensor energy
\(\mathcal E_t(u)=\langle u,K_tu\rangle_\nu\). Define the
first extra-coordinate form
\(Q_s^{(1)}(u)=\|u\|_a^2-s\mathcal E_s(u)\).
The gap away from translations is at least \(1-s\) in
the \(a\,d\nu\) norm.
[First extra-coordinate gap (G17)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#negative-index-and-the-higher-hermite-blocks-at-a-maximizer)

The frame estimate (DSM1) is uniform for balanced planar
maximizers on compact correlation bands. Here is the
compactness point in that uniform assertion. The matrix measure
\(\Sigma=aNN^{\mathsf T}\nu\), viewed on the physical plane, is
weakly continuous on compact tests along strongly convergent
actual maximizers with convergent correlations. For any compact
smooth scalar test \(\chi\), polarize (G24) with a spatial cutoff,
or use Gaussian divergence directly:
\[
 \int\chi aN_\alpha N_\beta\,d\nu
 =-\frac12\sum_\ell\int_{A_\ell}
 \operatorname{div}_\gamma
 \{\chi(e_\alpha\partial_\beta U_\ell+
                  e_\beta\partial_\alpha U_\ell)\}\,d\gamma ,
 \qquad U_\ell=T_s1_{A_\ell}.
\]
The right sides converge by local smooth score convergence
and strong label convergence. The total weighted Gram matrices
also converge by (G24). For symmetric constant \(H\), the total
variation of \(H:\Sigma\) is \(\int a|N^{\mathsf T}HN|\,d\nu\)
because the regular tags overlap only on surface-null sets.
This norm on symmetric matrices is uniformly bounded below on
the unit sphere. Otherwise take a convergent sequence \(H_n\)
on the sphere and use strong maximizer compactness and lower
semicontinuity of total variation on compact tests to obtain
\(H:\Sigma=0\) at a limiting maximizer. Its normals include at
least three unoriented lines by the direction argument in DSM1.
A nonzero planar homogeneous quadratic form cannot vanish on
three lines. The proof of DSM1 now gives a uniform constant:
the translation Gram matrix has a uniform positive lower bound,
so the coefficients of the projected direction field stay bounded,
and the preceding norm comparison controls its deviation from
an isometry uniformly.
[Normal frames and the three-line criterion (DSM1–DSM2)](THREE_CELL_ADAPTIVE_AT_NOISE_MAXIMIZERS.md#normal-frames-at-all-actual-maximizers)
[Weighted normal compactness (G24)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-uniform-gap-from-conical-geometry)

On compact subintervals of positive correlations, write
\(c_s=s/[2(1+s)]\). The measure \(d\lambda_s=e^{2c_s|x|^2}d\nu/a\)
has bounded mass in unit balls, uniformly over actual maximizers
in the band. The measures \(\nu\) have uniformly polynomial
arclength growth before applying the Gaussian density. These
bounds give control of kernel perturbations on the unbounded
interface. In detail, for \(h=t-s\) small and \(|w|\le2\),
\[
 |\langle w,(K_t-K_s)w\rangle_\nu|
                   \le C |h|\,\|w\|_a^{3/2}.              \tag{CA3}
\]
Choose \(\alpha>c_s\) uniformly slightly larger than
\(c_t\) for all correlations between \(s\) and \(t\). The Mehler
formula, absorbing the derivative polynomial into this margin,
bounds the absolute difference kernel by
\(C|h|e^{\alpha(|x|^2+|y|^2)}\).
For \(\theta=3/4\) and small \(\epsilon_0>0\) factor the
integrand \(e^{\alpha|x|^2}|w|\) as
\[
 (a|w|^2)^{\theta/2}
 \left(\frac{e^{(2c_s-\epsilon_0)|x|^2}}{a}\right)^{\theta/2}
 e^{(\alpha-\theta c_s+\theta\epsilon_0/2)|x|^2}|w|^{1-\theta}.
\]
Use Hölder with reciprocal exponents \(\theta/2,\theta/2,1-\theta\).
The first factor contributes \(\|w\|_a^\theta\).
The second uses \(\int e^{-\epsilon_0|x|^2}d\lambda_s\).
Choose the margins small enough that the last Gaussian surface
exponent \((\alpha-\theta c_s+\theta\epsilon_0/2)/(1-\theta)\)
is below \(1/2\). The bound on \(|w|\) and the arclength growth
control this factor. Squaring proves (CA3).
[Critical reciprocal-gradient measure (EI2–EI3)](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-critical-measure-for-compactness)
[Uniform polynomial interface growth](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#polynomial-growth-of-the-network)

The linear perturbation of the normal field obeys the stronger
dual norm estimate
\[
 \|(K_t-K_s)N\|_{L^2(d\nu/a)}\le C|h|,\qquad
 h^{-1}(K_t-K_s)N\longrightarrow K'_sN
                      \text{ in }L^2(d\nu/a).              \tag{CA4}
\]
The fixed interfaces have
\((K_tN)_e=-t^{-1}\nabla T_t(1_{A_i}-1_{A_j})\).
Differentiating a Gaussian conditional density once in space
and once in correlation gives the uniform bound
\(C(1+|x|)\) for its correlation derivative, after integration
against an indicator. The needed polynomial reciprocal mass
is finite uniformly by the unit-ball bound for \(\lambda_s\)
and \(c_s\) bounded away from zero. Dominated convergence
proves the asserted derivative.
[Normal field identity (NS1)](THREE_CELL_ADAPTIVE_NORMAL_SATURATION.md#normal-saturation-and-the-scalar-interface-form)

For each admissible direction field \(u\), put
\(\delta=\mathcal E_s(N)-\mathcal E_s(u)\ge0\). Rotate the direction
space so that the isometric frame in the uniform DSM1 estimate
is the physical normal frame. This preserves all energies.
Writing \(w=u-N\), we have \(\|w\|_a\le C\sqrt{\delta}\) and
\(|w|\le2\). Equations (CA3) and (CA4) bound the energy difference
at \(s+h\) above by \(-\delta+C|h|\sqrt{\delta}\), after absorbing
the bounded \(\delta^{3/4}\) term into a constant times \(\sqrt\delta\).
Taking the supremum yields
\[
 0\le \mathcal F_{s+h,D}(A)^2-S'_{s+h}(A)\le C_I h^2,        \tag{CA5}
\]
uniformly on compact interior bands of reference correlations \(s\)
and for \(2\le D\le\infty\).

There is an exact coefficient at each fixed \(A,s\). On tag \(e=(i,j)\)
write \(g_e=\partial_s T_s(1_{A_i}-1_{A_j})\), the derivative at
fixed cells. Then
\[
 \lim_{h\to0}\frac{\mathcal F_{s+h,D}(A)^2-S'_{s+h}(A)}{h^2}
  = \frac1s\sup_{\psi\in L^2(a\,d\nu)}
          \left\{-2\int\psi\,\partial_\tau g\,d\nu
                         -Q_s^{(1)}(\psi N)\right\}.       \tag{CA6}
\]
For the upper bound, take \(u_h\) attaining the energy at \(s+h\)
to error \(o(h^2)\), and align its frame as above. The same
energy difference inequality implies \(\delta_h=O(h^2)\). The
weighted length defect satisfies \(\int a(1-|u_h|^2)\,d\nu
\le s\delta_h\) by (DSM2). With \(w_h=u_h-N\), the identity
\(2N\cdot w_h=-(1-|u_h|^2)-|w_h|^2\) makes \(N\cdot (w_h/h)\)
tend to zero in weighted \(L^1\). The sequence \(w_h/h\) is
bounded in weighted \(L^2\), so any weak limit is tangent.
Only the physical two coordinates are needed for weak
compactness, since the orthogonal coordinates add nonnegative
\(Q_s^{(1)}\) cost and have zero forcing from \(K'_sN\).

The exact difference of energies is
\[
 -s^{-1}\left[Q_s^{(1)}(w_h)+\int a(1-|u_h|^2)\,d\nu\right]
 +2\langle (K_{s+h}-K_s)N,w_h\rangle_\nu
 +\langle w_h,(K_{s+h}-K_s)w_h\rangle_\nu .
\]
The last term is \(o(h^2)\) by (CA3).
The forcing converges by (CA4), and the quadratic form is
weakly lower semicontinuous since it is nonnegative. For the
planar weak tangent field \(\psi\tau\), the linear term in the
limit is \(-2s^{-1}\int\psi\,\partial_\tau g\,d\nu\), and
\(Q_s^{(1)}(\psi\tau)=Q_s^{(1)}(\psi N)\) by the fixed coordinate
rotation \(J\). Dropping the nonnegative length defect proves
the upper bound. For the lower bound insert
\(u_h=(N+h\psi\tau)/\sqrt{1+h^2\psi^2}\) with bounded real
\(\psi\). The length defect is zero and
\((u_h-N)/h\to\psi\tau\) strongly in weighted \(L^2\).
Use the same expansion and then density of bounded fields.

In particular the coefficient in (CA6) is at least
\[
                       \frac1s\int\frac{|\partial_\tau g|^2}{a}\,d\nu .
\]
Use \(Q_s^{(1)}(\psi N)\le\|\psi\|_a^2\) from positive
Mehler interaction. The coefficient is zero exactly when
\(g\) is constant along each connected regular arc. This
condition allows different constants on disjoint components
of a pair.

The tangent form in (CA6) is coercive modulo constants in
\(\psi\). In fact, project \(\psi JN\) onto the vector translation
space, writing the projection as \(DN\). Since \(\psi JN\) is
tangent, \(\int a|N^{\mathsf T}DN|\) is bounded by a constant
times \(\|\psi JN-DN\|_a\). The three-line norm bound
controls the symmetric part of \(D\). The skew part is a
constant multiple of \(J\), so the gap away from translations
controls \(\inf_c\|\psi-c\|_a^2\). Also
\(\int\partial_\tau g\,d\nu=0\) by differentiating
\(\langle K_tN,JN\rangle=0\), which holds by kernel symmetry.
If \(L_{\rm tan}\) represents \(Q_s^{(1)}(\psi N)\) on the
weighted-mean-zero subspace, the coefficient is
\(s^{-1}\langle \partial_\tau g/a,L_{\rm tan}^{-1}
(\partial_\tau g/a)\rangle_a\).

## Isolated saturation for a fixed nonsimplex maximizer

For a fixed nonsimplex partition \(A\) that is an actual
balanced maximizer at some positive correlation, normal
saturation \(\mathcal F_{t,D}(A)^2=S'_t(A)\) occurs at only
finitely many \(t\) in each compact subinterval of \((0,1)\).
The proof uses the geometry of the actual interfaces at the
reference correlation.

For a real compact smooth scalar test \(\chi\) consider
\[
 H_\chi(t)=
    \sum_{e=(i,j)}\int\chi(JN_e)\cdot\nabla T_t(1_{A_i}-1_{A_j})\,d\nu_e .
\]
The volume formula is
\(-\sum_i\int_{A_i}(\nabla\chi-x\chi)\cdot J\nabla T_t1_{A_i}\,d\gamma_2\),
by Gaussian divergence and \(\operatorname{div}J\nabla=0\).
Thus \(H_\chi\) is holomorphic on the unit disk, using the
locally uniform \(L^2\) gradient series for \(T_z\).
Let \(m_i=\int_{A_i}x\,d\gamma_2\). If \(H_\chi'(0)=0\) for
all \(\chi\), then testing in a neighborhood of each regular
pair arc gives \((JN_e)\cdot(m_i-m_j)=0\) along the arc.
The centroids have full rank, so \(m_i-m_j\ne0\) for every
pair. Each tag would have one fixed unoriented normal line,
which forces \(A=T\) up to its orbit by the two-pair rigidity
theorem. Therefore some \(H_\chi'(0)\ne0\).

At an arbitrary \(t>0\), vary the direction field to
\(u_\epsilon=R_{\epsilon\chi(x)}N\) with \(R_\theta\) the
planar rotation by angle \(\theta\). The first derivative
of \(\mathcal E_t(u_\epsilon)\) at zero is \(-2H_\chi(t)/t\).
Its second derivative is bounded for \(t\) in a compact band:
the factors \(\chi,\chi^2\) are bounded and \(M_t\) is
integrable on the interface product by polynomial arclength
growth and Gaussian decay. Taylor's inequality in
\(\epsilon\), with a choice proportional to \(-H_\chi(t)\),
therefore gives
\[
          \mathcal F_{t,D}(A)^2-S'_t(A)\ \ge\ c\,|H_\chi(t)|^2
                                                               \tag{CA7}
\]
on the band. The zeros of the nonzero holomorphic witness are
isolated, proving the assertion. This argument uses only
tangential variations of the direction field. It imposes no
connectivity assumption on the actual partition.
[Full centroid rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
[Two fixed pair directions force rigidity](THREE_CELL_TWO_PARALLEL_TAG_RIGIDITY.md)

## The constrained surface profile and its penalty

With the balance constraint understood, write
\(\Delta_r(A)=V(r)-S_r(A)\) and let \(P_\lambda(r)\) be the
infimum of \(\mathcal F_{r,D}(A)^2+\lambda\Delta_r(A)\).
Using (CA5), for \(h>0\) small one obtains the compensated
comparison
\[
 \inf_A\left[
    \mathcal F_{r,D}(A)^2+\frac{\Delta_r(A)}{h}
                         -\frac h2 S_r''(A)\right]
       = \frac{V(r)-V(r-h)}{h}+O_I(h^2).                    \tag{CA8}
\]
All derivatives on the left keep \(A\) fixed. Indeed backward
Taylor expansion of stability rewrites the objective as
\[
 \frac{V(r)-S_{r-h}(A)}h
      +\big(\mathcal F_{r,D}(A)^2-S'_r(A)\big)+O_I(h^2).
\]
The remainder is uniform in \(A\) by bounded third derivatives
of the Hermite multipliers on compact interior bands.
Both terms give the lower bound, by the definition of \(V\)
and the normal competitor. For the upper bound use an actual
maximizer at \(r-h\) and apply (CA5) at \(r\).
In particular \(P_\lambda(r)\) differs from the backward
value secant with \(h=1/\lambda\) by \(O_I(1/\lambda)\),
since \(S''_r(A)\) is uniformly bounded.

The minimum of the exact-level adaptive energy is
\[
       \min_{\Delta_r(A)=0}\mathcal F_{r,D}(A)^2=V'_-(r) ,
                                                               \tag{CA9}
\]
by normal saturation, strong maximizer compactness and the
left directional value derivative in (VV6) with no quota
variation. When \(T\) is globally optimal at \(r\), this is
the adaptive minimum on the stability constraint of (CA2).
If it remains optimal just to the right, the right value
derivative is \(S'_r(T)\), whereas the left derivative is
the least slope among all tied maximizers. Equality of
the two derivatives alone allows several tied shapes.

There is also a limitation to a finite penalty on a singular
level. Suppose \(A\) minimizes the adaptive energy on
\(\Delta_r=0\), and an exactly balanced compact smooth shape path
\(A_t\) with regular speed \(f\) has mixed pairing
\(G=\int g f\,d\nu\ne0\). Put \(q=Q_0(f)\ge0\).
Then \(P_\lambda(r)<\mathcal F_{r,D}(A)^2\) for every finite
\(\lambda\), and
\[
 \liminf_{\lambda\to\infty}
    \lambda[\mathcal F_{r,D}(A)^2-P_\lambda(r)]
               \ \ge\ \sup_{u\ge0}(2|G|u-qu^2).             \tag{CA10}
\]
Indeed \(\Delta_r(A_t)=q t^2+o(t^2)\) by stationarity and
stability. The shape derivative of \(\mathcal F_{r,D}^2\)
at this maximizer is \(2G\) by (DSM3)–(DSM4).
Take the decreasing sign of the path, and for (CA10)
use \(t=u/\lambda\) in that sign. These comparisons allow
the level constraint to be critical at its exact minimizer.
[Derivative of the optimum (VV6)](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#joint-volume-and-correlation-slopes-at-a-tie)
[Adaptive shape derivative (DSM3–DSM4)](THREE_CELL_ADAPTIVE_AT_NOISE_MAXIMIZERS.md#balanced-stationarity-and-the-dilation-obstruction)

## Balanced dilation and the interface kernel

Suppose now that \(A\) is an actual balanced maximizer at \(r\)
with connected strict winners. Its actual interfaces form one
proper tripod, with one arc per tag and a common vertex. Write
\(b=x\cdot N\). By full cell-moment rank there is a unique
translation \(w=v\cdot N\) with the same mass flux as \(b\).
Dilate by \(1-t\) and translate by \(tv+O(t^2)\), choosing
the translation by the inverse function theorem to preserve
the masses exactly. This is possible since the planar
translation flux is invertible. Let \(A_t\) denote the
resulting balanced path, with initial normal speed \(w-b\).
[Connected winner topology](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md)
[Translation flux and the dilation identity (MR1)](THREE_CELL_MIXED_DILATION_RESOLVENT.md#the-mixed-variation-and-the-mass-flux)

If the scalar response coefficient in (CA6) vanishes and
\[
  \liminf_{t\to0}
       \frac{\mathcal F_{r,D}(A_t)^2-S'_r(A_t)}{t^2}=0,     \tag{CA11}
\]
then either \(A\) is the simplex or the balanced form \(Q_0\)
has a nonrotational null speed with a nonzero translation
projection. The latter speed is \(h=b-w\).

To verify this, pull the interface energies for \(A_t\) back
along the affine motions. The normals are unchanged. The
kernel derivative for shrink alone multiplies \(M_r(x,y)\) by
\[
       -2+\frac{|x|^2+|y|^2-2r x\cdot y}{1-r^2}.
\]
It equals \(((1-r^2)/r^2)\Delta_x M_r+|x|^2 M_r\).
For a translation by \(tv\) the derivative is
\(-v\cdot(x+y)M_r/(1+r)\), or
\(-((1-r)/r)\partial_v M_r-(x\cdot v)M_r\).
These claims follow by differentiating \(M_r\) and the two
Gaussian tangential Jacobians. Terms that are multiples of
\(K_r N\) vanish after tangential projection. With
\(U_{ij}=T_r(1_{A_i}-1_{A_j})\) and \(\alpha=r/(1+r)\), the
tangential forcing is therefore
\[
       -\frac{1-r^2}{r^3}\,
         \partial_\tau\big(\Delta U_{ij}-\alpha\,\partial_v U_{ij}\big).
\]
Insert the normalized tangential test
\((N+t\psi\tau)/\sqrt{1+t^2\psi^2}\) with compact bounded \(\psi\)
as in the lower bound of (CA6). The pullback derivative is
justified by polynomial arclength growth and Gaussian kernel
decay, also after small affine motions. A nonzero forcing on
any regular arc gives a strictly positive quadratic lower
bound, by choosing a sufficiently small multiple of a test
of the appropriate sign. Hence (CA11) makes
\(\Delta U_{ij}-\alpha\,\partial_v U_{ij}\) constant on each
regular arc.

The vanishing scalar response makes \(g_{ij}\) constant there
as well. There is only one arc for each tag and the three cyclic
contrasts sum to zero at the common vertex, by continuity.
Both collections of constants are therefore additive label
differences. The OU equation
\(r g_{ij}=x\cdot\nabla U_{ij}-\Delta U_{ij}\) shows that the
function \(a(b-\alpha w)\) is also given by additive label
differences on the interfaces. Thus \(b-\alpha w\) is
orthogonal to \(\ker C\) in the \(a\,d\nu\) norm, where \(C\)
is the mass flux. Moreover \(B b\perp\ker C\) by (MR1), with
\(B=(1-r^2)I+r^2Q_0\) in the weighted space.

For \(h=b-w\), these orthogonalities give
\(\langle w,h\rangle_a=-(1+r)\|h\|_a^2\) and
\(\langle B b,h\rangle_a=0\). Since translations satisfy
\(Q_0 w=-(1-r)w/r\), substitution into the latter identity gives
\(r^2 Q_0(h,h)=0\). If \(h=0\), the cells are conical about
\(v\), and translated-cone rigidity gives the simplex. Otherwise
\(\langle w,h\rangle_a\ne0\). Rotation speeds are orthogonal to
the translations by their interaction equation, so \(h\) is
a nonrotational balanced null speed. In particular at a
tangential tie with \(D''_r(A)=0\) and accumulating simplex-optimal
correlations, (G10) supplies vanishing scalar response.
The balanced dilation then has strictly positive quadratic
excess at every nonsimplex connected contact whose balanced
kernel consists only of rotations. The kernel condition here
is a condition at \(A\). The spectral gap at \(T\) does not
supply it.
[Mixed contact inequality (G10)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-first-crossing-obstruction-at-the-level-of-hermite-weights)
[Conical maximizers about arbitrary centers](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#cones-centered-at-an-arbitrary-point)

## A balanced radial shape probe without connectedness

Every nonsimplex actual balanced maximizer admits a compact
exactly balanced smooth shape path with radial initial
velocity for which
\[
            \liminf_{t\to0}\frac{\mathcal F_{r,D}(A_t)^2
                                         -S'_r(A_t)}{t^2}>0 .
                                                               \tag{CA12}
\]
Radial initial velocities preserve the simplex rays. The
assertion uses neither connectedness of the maximizing cells
nor a condition on the balance of their radial moments.

For a compact smooth flow \(\Phi_t\) with initial velocity
\(X\) and regular normal speed \(f=X\cdot N\), the material
derivative of the pair score along the old wall is
\[
            \left.\partial_t(U_{ij,t}\circ\Phi_t)\right|_0
                                      =K_r f-a f .
\]
The shape derivative of the integral defining \(U_{ij,t}\)
contributes \(K_r f\). Evaluation at the moving wall gives
\(\nabla U_{ij}\cdot X=-a f\). Write \(j_t\) for the Gaussian
tangential Jacobian and pull the physical \(N_t,\tau_t\) back
along the flow. In the transported pairing the tangential
component of the interaction of \(N_t\) is
\[
  (K_t^{\rm flow}N_t)\cdot\tau_t
     =-\frac{j_t}{r|D\Phi_t\tau|}
                                  \partial_\tau(U_{ij,t}\circ\Phi_t).
\]
Its first derivative is \(-r^{-1}\partial_\tau(K_r f-a f)\),
since the initial score is constant on the interface.
Thus a nonzero such derivative yields (CA12) by the same
compact tangential test as in (CA11). The \(O(t^2)\) upper bound
follows from (DSM3).

A nonsimplex actual maximizer has a regular point \(x_0\ne0\)
where both \(x_0\cdot N\) and \(x_0\cdot\tau\) are nonzero.
Otherwise analyticity gives, on each regular arc, either
\(x\cdot N\equiv0\) or \(x\cdot\tau\equiv0\). The arcs are
then centered radial lines or centered circles, respectively.
At a nonzero genuine triple they would have at most two
unoriented tangent lines, excluding a noncollinear triple.
At a collinear cusp the two distinct same-side walls with the
same tangent would have to belong to the same radial line
or the same circle, which is impossible. Thus no genuine
junction occurs away from the origin. Regular pair arcs
continue at every other finite endpoint by the analytic
pair-score equation and the nonvanishing interface gradient.
Each circular interface would continue around its entire
circle, and an existing radial interface would extend from
the origin to infinity. These two types cannot coexist since
they would intersect at a nonzero point. All circles give
radial labels with zero first moments. All radial lines give
centered conicality. Both alternatives are excluded for a
nonsimplex actual maximizer by full rank and conical rigidity.
[Analytic arcs and genuine junctions (G20)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
[Full rank and conical rigidity](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)

Choose smooth compactly supported radial velocities
\(X_n(x)=q_n(|x|)x\) on a fixed annulus about \(|x_0|\), with
\(|q_n|\le1\) and \(q_n'(|x_0|)\to\infty\). Make their first
volume flux zero by subtracting a linear combination of
fixed compact fields of the same radial form spanning the image of the radial
flux map. The original fluxes are bounded by compact support
and the uniform amplitude bound, so the correction coefficients
are bounded. On a regular patch around \(x_0\), the tangential
derivative of \(K_rf_n\) remains bounded because \(f_n=X_n\cdot N\)
has bounded amplitude on a fixed compact set. In contrast
\(\partial_\tau(a f_n)\) at \(x_0\) has an unbounded leading term
\(a(x_0)(x_0\cdot N)q_n'(|x_0|)\partial_\tau|x_0|\).
For some \(n\) the material score derivative therefore has
nonzero tangential derivative. Correct the path exactly for
both independent volumes using compact transports of order
\(t^2\). These corrections preserve the first material derivative
and give the required balanced path.

## Joint Hermite restrictions on ordinary ties

Two ordinary balanced maximizers with indicators \(f,g\) obey
a stronger cut test than the nonnegative summed patch deficit.
Put \(d=f-g\), \(c=f+g\), and let \(u=1_E d\) for any
measurable cut \(E\) with \(\int u\,d\gamma_2=0\). Exchanging
labels on \(E\) produces the two ordinary balanced partitions
\(f-u,g+u\), so
\[
         \langle u,T_r(d-u)\rangle
                             \ge |\langle u,T_r c\rangle| . \tag{CA13}
\]
Indeed the two gains from exchange are
\(-\langle u,T_r(d-u)\rangle\mp\langle u,T_r c\rangle\),
respectively. Both are nonpositive. This keeps the signed
interaction between the cut and the common label scores.
The separate Hermite weight sequences of \(f\) and \(g\)
do not record that interaction.

If \(u_m,w_m,c_m\) denote the degree-\(m\) projections of
\(u,w=d-u,c\), define \(C_N=\sum_{m\le N}r^m\langle u_m,w_m\rangle\)
and \(L_N=\sum_{m\le N}r^m\langle u_m,c_m\rangle\).
A finite necessary condition follows with no assumption on parity:
\[
 |L_N|-C_N \le r^{N+1}\|u_{>N}\|_2
                                \big(\|w_{>N}\|_2+\|c_{>N}\|_2\big).
\]
The right side follows by Cauchy–Schwarz and the tail multiplier.

For a three-cell tie with \(g=1_T\), an orientation with symmetric
overlap exists by the rotation argument for (FC3). Every pair cut
is then balanced independently. For a cyclic tag \(e=(i,j)\) write
\(u_e=d_e q_e\), with \(q_e=1_{A_i\cap T_j}-1_{A_j\cap T_i}\).
Equation (CA13) reads
\[
 \sum_{f\ne e}\langle q_e,T_r q_f\rangle
                      \le-|\langle u_e,T_r c\rangle|.
\]
For example, the constraint is strict if a regular interface
of \(A\) between one of \(i,j\) and the third label crosses the
reference \(i,j\) ray transversely away from triple points.
The patch formed from \(T\) by this pair exchange has only two
labels locally, with a corner formed by the crossing curves.
Such a corner cannot occur at a maximizer, since the nonzero
pair-score gradient extends to the corner by (G20) and gives
a unique analytic tangent. That patch is strictly suboptimal,
which gives strictness in its one-sided exchange bound and
hence strict negativity of the scalar row sum. The absolute-value
bound itself is strict if both patches are suboptimal.
[Symmetric overlap and single-pair cuts (FC3)](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#balanced-cuts-using-only-two-labels)
[Regular pair-score levels (G20)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

The outstanding calibration is (CA2) away from the simplex
orbit. Isolated saturation constrains a fixed competitor and
the pair cuts constrain joint label geometry, but neither orders
the correlation slopes of different saturated partitions.
On an accumulating right contact the slope ordering required to
exclude the competitor is strict \(\mathcal F_{r,D}(A)^2>S'_r(T)\)
at the exact tie, where the stability penalty vanishes.
