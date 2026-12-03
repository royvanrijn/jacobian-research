# Global interface and volume-flux bounds for three cells

The stationary scores give polynomial growth of the planar
interface length. At actual maximizers the translation index
gives bounds on volume flux and Gaussian perimeter, as well as
a stronger form of the normal-flux cut inequality.

Use the score, orientation, and weighted quadratic form
conventions of the [maximizer analysis](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).
In particular $N_e$ points from cell $i$ to cell $j$, and
$d_e=e_i-e_j$ with $e=(i,j)$ denotes its label vector.

## Polynomial growth of the network

Consider a planar partition of positive cell masses with
locally finite perimeter. Assume every pair interface lies
up to surface-null sets in a stationary pair level
$F_{ij}=T_\rho(1_{A_i}-1_{A_j})-c_{ij}=0$ at $0<\rho<1$.
The union of interfaces in $B_R$ has Euclidean length
$O_{A,\rho}(1+R^4)$. For actual balanced maximizers the
constant is uniform on compact intervals of correlations.

The Gaussian convolution extends $F_{ij}$ to an entire
function of $z\in\mathbb C^2$ by using the quadratic form
without complex conjugation in the conditional density.
Taking the absolute value inside the convolution bounds it
by $C\exp(\rho^2|\operatorname{Im}z|^2/(2(1-\rho^2)))$,
uniformly in the real part. No $F_{ij}$ vanishes identically,
by injectivity of $T_\rho$ and positivity of the disjoint
cell masses. Choose three noncollinear real points $p_1,p_2,p_3$
off the zero sets of all three functions. Along any complex
line $p_l+z e$, with $e$ a real unit direction, Jensen's
formula in the disk of radius $2(R+|p_l|+1)$ bounds the number
of zeros in the disk of half that radius by $C(1+R^2)$.
The constants use the nonzero values at the three base
points and are independent of $e$. One may take a limiting
sequence of disk radii if a boundary contains a zero.

For a unit tangent $\tau$ of a rectifiable interface at $x$,
the angular Jacobian along the interface of the projection
$x\mapsto \arg(x-p_l)$ is
$|J(x-p_l)\cdot\tau|/|x-p_l|^2$, where $J$ rotates by a right
angle. The maximum of the three numerators is bounded below
by a positive constant depending only on the base points:
subtract two numerators before taking absolute values and
use that the two base-point differences span the plane.
Consequently the sum of their Jacobians is at least
$c/(1+R^2)$ on $B_R$. Coarea for each angular projection bounds
its integral by $C(1+R^2)$, since all points in a fiber lie
on the corresponding radial line and are zeros of a pair
contrast. Combining gives the length estimate.

For actual balanced maximizers at correlations in a compact
interval, take any sequence of partitions and correlations.
Strong maximizer compactness gives a subsequential limit
partition and normalized score prices converge along a
further subsequence. The prices are bounded since each
label wins on a set of positive mass and the scores lie
between zero and one. Score convergence at the three base
points chosen for the limit preserves a common positive
lower bound on all their contrast moduli. The same points
and Jensen estimates work along that subsequence, proving
uniformity by contradiction. In particular the Euclidean
surface measure is integrable under every positive quadratic
Gaussian weight, also after multiplication by a polynomial.

## A global matrix bound on volume flux

For an actual maximizer and a compact regular speed $f$, let
$Bf=\sum_e d_e\int f_e\,d\nu_e$ be its volume flux. Gaussian
Mehler factorization on the vector measure
$m_f=\sum_e d_e f_e\nu_e$ gives
\[
 \langle f,K f\rangle
   =\left\|\int M_{\sqrt\rho}(\cdot,y)\,dm_f(y)\right\|_{L^2(\gamma_2)}^2
   \ge |Bf|^2 .
\]
The inequality is the contribution from the constant
projection. Thus (G1) implies $\rho|Bf|^2\le\|f\|_a^2$.
Extend $B$ by density to $L^2(a\,d\nu)$. Testing one edge
by truncated reciprocals shows $w_e=\int a_e^{-1}d\nu_e<\infty$.
Cauchy–Schwarz with these weights also identifies the extension
of $B$ with the absolutely convergent flux integral. Consequently
\[
 \rho BB^*=\rho\sum_e w_e d_e d_e^{\mathsf T}\prec I
             \quad\text{on the label sum-zero space}.           \tag{IB1}
\]
For strictness, suppose that $\rho BB^*\lambda=\lambda$ for
some nonzero centered $\lambda$. At $f=B^*\lambda$, equality
would then hold both in (G1) and in the constant projection
bound. The signed vector surface measure $m_f$ therefore
has constant Mehler smoothing. The identity extends from
compact speeds by the weighted norm bound on $K$ in (G1)
and convergence of $m_f$ in total variation. For each fixed
real $x$, the kernel $M_{\sqrt\rho}(x,y)$ is bounded in $y$,
so the pointwise formula agrees with the Hilbert-space limit.
Injectivity on finite signed measures follows by writing the
kernel integral as a Laplace transform after Gaussian damping
in $y$, then using uniqueness of the Fourier transform.
Thus $m_f=(Bf)\gamma_2$, which contradicts its surface support
since $Bf=\lambda/\rho\ne0$.

Taking traces in (IB1) gives $\rho\sum_e w_e<1$. Summing
Cauchy–Schwarz over the interfaces, and using (G3), yields
\[
 P_\gamma(A)^2<S'_\rho(A) .                                    \tag{IB2}
\]
Here $P_\gamma(A)=\sum_e\nu_e(\Sigma_e)$ is Gaussian cluster
perimeter, with each interface counted once. At the simplex,
its square is the first Hermite weight and the bound becomes
an equality in the limit $\rho\downarrow0$.

There is also a bound on flux that retains its coupling to the
translations. Let $L v=s_v=v\cdot N$, $G=L^*L$ in the weighted
space, $C=BL$, and $P$ the weighted orthogonal projection
onto $V=\operatorname{ran}L$. The map $C$ is invertible from
the active plane onto the label sum-zero space by full
cell-moment rank. Put $\tau_f=L C^{-1}Bf$. Then $f-\tau_f$
is balanced. The ordinary form $Q_0$ is nonnegative on this
balanced speed, by compact approximation with fixed mass
bumps and continuity of the flux. By (G2) the splitting
into $V$ and $V^{\perp_a}$ is $Q_0$-orthogonal, and
\[
 Q_0(f-Pf)\ge \frac{1-\rho}{\rho}\|\tau_f-Pf\|_a^2,
 \qquad Q^{(1)}(f)\ge(1-\rho)
          [\|f-Pf\|_a^2+\|\tau_f-Pf\|_a^2].                  \tag{IB3}
\]
Since $K$ is positive semidefinite, the first inequality
implies $\|\tau_f-Pf\|_a\le\sqrt{\rho/(1-\rho)}\|f-Pf\|_a$.
The triangle inequality and weighted orthogonality then give
$\|\tau_f\|_a^2\le \|f\|_a^2/(1-\rho)$, equivalently
\[
 (1-\rho)BB^*\preceq C G^{-1} C^{\mathsf T} .                  \tag{IB4}
\]
Applied to $f=1_Ds_v$, (IB3) adds a nonnegative term to the
right-hand side of (G18). Its extra term compares the
translation with the same cell fluxes as the cut to the
weighted projection of that cut onto translations. The
first inequality of (IB3) also implies that every vector in
the unrestricted $Q_0$ operator kernel is balanced: it is
orthogonal to the translation space by (G2), hence its
balancing translation has norm zero.

## Schur complement bound for translations and cell volume flux

Fix an actual balanced planar three-cell maximizer at correlation
$r\in(0,1)$, including a possible right contact. The notation, regular
surface measures $d\nu_e$, positive score contrasts $a_e$, and orientation
$d_e=e_i-e_j$ are those of
(IB1)–(IB4) and
[Global maximizer obstructions](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).
All the Hilbert space assertions used here follow from (G1), (G2),
(G17) and (IB1)–(IB3). In particular the form with interface kernel
$K$ induces a bounded positive operator $\mathcal K$ on
$\mathcal H=L^2(a\,d\nu)$, equal to $a^{-1}K$ in the pointwise notation,
and constrained stability gives $I-\mathcal K\succeq 0$ on $\ker F$, where
$Ff=\sum_e d_e\int f_e\,d\nu_e$. The label space is
$E=\mathbf 1^\perp\subset\mathbb R^3$. Mehler factorization and constant
projection give $\mathcal K\succeq F^*F$ on $\mathcal H$. Put $J=FF^*$.
By (IB1), $rJ\prec I_E$. The translation subspace
$V=\{s_v=v\cdot N:v\in\mathbb R^2\}$ has dimension two, is an
eigenspace of $\mathcal K$ with eigenvalue $1/r$, and the restriction
$U=F|_V$ is an isomorphism by full cell-moment rank. Let $Z=V^\perp$,
$W=F|_Z$, and $L=UU^*\succ0$, so that $J=L+WW^*$.

For $h\in Z$ the speed $h-U^{-1}Wh$ is balanced. Orthogonality under
$I-\mathcal K$ and the translation eigenvalue imply the first bound below.
For the second, take the Schur complement of $\mathcal K-F^*F$ over $V$.
That block is $r^{-1}I_V-U^*U\succ0$ by $L\preceq J\prec I_E/r$.
The resulting bounds are
\[
 I_Z-\mathcal K_Z \succeq (1-r)r^{-1} W^*L^{-1}W,\qquad
 \mathcal K_Z\succeq W^*(I_E-rL)^{-1}W.
\]
In the second bound we used
$I_E+U(r^{-1}I_V-U^*U)^{-1}U^*=(I_E-rL)^{-1}$.
Add the bounds and set
$B=(I_E-rL)^{-1}+(1-r)r^{-1}L^{-1}$.
Since $\|B^{1/2}W\|_{\mathrm{op}}\le 1$, it follows that
$WW^*\preceq B^{-1}$. Combining this with $J=L+WW^*$ gives
\[
\boxed{J\preceq L[(1-r)I_E+r^2L]^{-1},\qquad
       L\succeq (1-r)J(I_E-r^2J)^{-1}.}                    \tag{IB7}
\]
For the algebra, $B^{-1}=rL(I_E-rL)[(1-r)I_E+r^2L]^{-1}$.
The inverse map between the displayed inequalities is order preserving
on $0\preceq X\prec I_E/r^2$ since
$X(I_E-r^2 X)^{-1}=r^{-2}[(I_E-r^2 X)^{-1}-I_E]$.
For an actual interface both orders in (IB7) are strict.
Indeed, a nonzero \(\lambda\) in the null space of
\(B^{-1}-WW^*\) gives \(h=W^*\lambda\) with
\(Wh=B^{-1}\lambda\ne0\) and \(W^*BWh=h\).
Both positive block remainders then vanish on \(h\).
Let \(v=(r^{-1}I_V-U^*U)^{-1}U^*Wh\).
The Schur identity implies
\(\langle v+h,(\mathcal K-F^*F)(v+h)\rangle=0\),
whereas \(F(v+h)=(I_E-rL)^{-1}Wh\ne0\).
The equality case of the constant Mehler projection, used
in (IB1), would make its signed surface flux the nonzero
constant vector times Gaussian measure. This contradicts
surface support. Hence \(WW^*\prec B^{-1}\).
In particular (IB7) strictly strengthens (IB4).

### Conversion to existing Hermite head coordinates

Define the centroid and second moment matrices by
\[
 Cv=-(\langle m_i,v\rangle)_i,\quad
 m_i=\int_{A_i}x\,d\gamma_2(x),\qquad
 B_i=\int_{A_i}(xx^{\mathsf T}-I_2)\,d\gamma_2(x).
\]
Gaussian divergence gives $Cv=Fs_v$. Write $\Pi_m f_i$ for the
degree-$m$ Hermite projection of $f_i=1_{A_i}$. The finite matrix
\[
 M_A=\sum_{m\ge1}r^{m-1}\sum_i\int
           \nabla\Pi_m f_i\,(\nabla\Pi_m f_i)^{\mathsf T}\,d\gamma_2
\]
is the directional Gaussian derivative energy. To see the connection to
the surface form, the weighted directional distributional derivative of
$f_i$ is the signed surface flux measure. Its Hermite coefficient against
$H_\alpha$ is $\langle f_i, (x_v-\partial_v)H_\alpha\rangle$, the same as
the derivative coefficient from the next Hermite degree. Applying the same
Mehler factorization as in (IB1) to $m_{s_v}$, and then (G2), gives
$\langle s_v,s_w\rangle_{\mathcal H}=r\,v^{\mathsf T} M_A w$.
Since $V$ is parameterized by translations, $L=C(rM_A)^{-1}C^{\mathsf T}$.
Also $\operatorname{tr}M_A=S'_r(A)$ by the Hermite derivative identity.

For a positive definite lower bound $J\succeq\kappa I_E$ the Schur result
and inversion give
\[
 rM_A\preceq \frac1{1-r}C^{\mathsf T}(J^{-1}-r^2I_E)C
 \preceq \frac{1-r^2\kappa}{(1-r)\kappa}\,C^{\mathsf T}C.
\]
The following finite head is therefore necessary:
\[
\boxed{\quad C^{\mathsf T}C+r\sum_i B_i^2
       \preceq M_A
       \preceq \frac{1-r^2\kappa}{r(1-r)\kappa}\,C^{\mathsf T}C.\quad}
                                                               \tag{IB8}
\]
The first inequality is positive semidefinite truncation.
The quadratic Hermite polynomial $\Pi_2 f_i(x)$ is
$(x^{\mathsf T}B_i x-\operatorname{tr}B_i)/2$, hence its derivative energy
matrix is exactly $B_i^2$. If the degree-two coordinates for each label
are $(c_{20},c_{11},c_{02})$ in the orthonormal basis
$((x_1^2-1)/\sqrt2,x_1x_2,(x_2^2-1)/\sqrt2)$, then
$B_i=\left(\begin{smallmatrix}\sqrt2 c_{20}&c_{11}\\
c_{11}&\sqrt2 c_{02}\end{smallmatrix}\right)$. Labels are coupled through
$\sum_i m_i=0$ and $\sum_i B_i=0$.
Directional evaluations against fixed rational vectors are quadratic
forms in the shared head, affine in its lift. They can be used on
correlation bands with outward bounds for the scalar coefficient.
The sign of this cut does not require the unknown higher Hermite
coefficients. Retaining them would give additional necessary constraints.

### Explicit lower bounds on flux

Let $p_*=\phi(\Phi^{-1}(1/3))$. Gaussian isoperimetry gives
$\sum_{j\ne i}\ell_{ij}\ge p_*$ for each label, where
$\ell_{ij}=\nu_{ij}(\Sigma_{ij})$ and reduced pair interfaces
carry the cell perimeter. The conditional score contrast takes
values in $[-1,1]$ before smoothing. Therefore
$a\le a_{\max}=r\sqrt{2/\pi}/\sqrt{1-r^2}$ by differentiating
the conditional Gaussian expectation in the unit normal direction
and applying $\mathbb E|Z_1|=\sqrt{2/\pi}$.
Given $\lambda\in E$, put the labels in ascending order of $\lambda_i$
and let $u,v\ge0$ be the consecutive differences. Then
\[
a_{\max}\lambda^{\mathsf T}J\lambda
\ge \ell_{12}u^2+\ell_{23}v^2+\ell_{13}(u+v)^2
\ge p_*(u^2+v^2)\ge p_*|\lambda|^2.
\]
In the last step use $|\lambda|^2=2(u^2+uv+v^2)/3$.
Thus $\kappa_1=p_*\sqrt{1-r^2}/(r\sqrt{2/\pi})$ is valid
for every balanced maximizer.

At a rightmost contact, $S'_r(A)\le S'_r(T)$. Cauchy–Schwarz on the
interfaces, (G3), and counting the outer labels in the sorted order
give the stronger directional estimate
\[
 \lambda^{\mathsf T}J\lambda
 \ge \frac{(\sum_{ij}|\lambda_i-\lambda_j|\ell_{ij})^2}
          {r S'_r(A)}
 \ge \frac{p_*^2}{rS'_r(T)}(\max_i\lambda_i-\min_i\lambda_i)^2.
\]
Indeed, $\sum_{ij}|\lambda_i-\lambda_j|\ell_{ij}
=u(\ell_{12}+\ell_{13})+v(\ell_{23}+\ell_{13})\ge p_*(u+v)$.
Since $(u+v)^2\ge 3|\lambda|^2/2$, the scalar bound can use
$\kappa=\max(\kappa_1,\kappa_2)$ where
$\kappa_2=3p_*^2/(2rS'_r(T))$.

The right-contact bound also gives $J\succeq b\,d_{ij}d_{ij}^{\mathsf T}$
for each pair, with $b=p_*^2/(rS'_r(T))$.
The order-preserving Schur conclusion with this rank-one lower bound
yields
\[
 L \succeq \frac{(1-r)b}{1-2r^2b}\,d_{ij}d_{ij}^{\mathsf T}.
\]
The denominator is positive because $2b\le\|J\|<1/r$.
For any nonzero vector $n$ perpendicular to the spectator centroid $m_k$,
full centroid rank gives $C n=-(m_i\cdot n)d_{ij}$ with $m_i\cdot n\ne0$.
Congruence by $C^{-1}$ and the formula for $L$ thus give
\[
 \boxed{
   r(1-r)b\left[2(m_i\cdot n)^2+r\sum_\ell |B_\ell n|^2\right]
    \le (1-2r^2 b)(m_i\cdot n)^2.}
\]
This amounts to using $2b$ in place of $\kappa_2=3b/2$ in
the spectator direction. In the current Procrustes gauge,
$m_i=B v_i$ with $B=\left(\begin{smallmatrix}a&b_0\\b_0&d\end{smallmatrix}\right)$.
Taking $n=J_{\mathrm{rot}}m_k$, where $J_{\mathrm{rot}}$ is the planar
quarter-turn, gives $(m_i\cdot n)^2=3(\det B)^2/4$.
An exact symmetric polynomial form of the three cuts is therefore
\[
 r^2(1-r)b\sum_\ell |B_\ell J_{\mathrm{rot}}m_k|^2
 \le (1-2rb)\frac{3}{4}(\det B)^2,\quad k=1,2,3.
\]
One may also use a centroid gauge with one centroid horizontal and evaluate
the cut with the fixed perpendicular direction. The three spectator cuts
constrain actual contact partitions independently of the signed spatial SOCP.

This derivation uses the existing first extra-coordinate second variation
and its exact translation eigenspace from the repository. The primary
source for the Gaussian dimension reduction and translation variation
identities is [Heilman–Tarter](https://arxiv.org/abs/2011.05583).

### Scope of the Schur improvement

The bound (IB7) is sharp as an estimate for the stated abstract
operator inequalities. For any \(0<L<I/r\), take \(V=Z=E\),
\(U=L^{1/2}\), \(W=B^{-1/2}\) with \(B\) as in the proof, and
\(\mathcal K_Z=W^*(I-rL)^{-1}W\). The two lower bounds on the
blocks attain equality in their sum and \(J=L+B^{-1}\).
Also \(\mathcal K_Z\preceq I\), since its scalar values in the
eigenbasis of \(L\) are \(r l/(1-r+r^2l)\le1\).
Thus a stronger order bound needs information about the
nonconstant Mehler terms or about the interface geometry.

A floating-point screen of the degree-two consequences tested
48 fixed directions and the three spectator conditions on the
original representative boxes in five correlation bands.
It found no direct exclusions. That screen did not use
projected contraction of those boxes or coupling with the
spatial conic model. Equations (IB7) and (IB8) are necessary
conditions on actual maximizers, with no new directed exclusion
inferred from this experiment.

## The same bounds for ordinary stable stationary partitions

Let a planar three-cell partition with positive masses have
locally finite perimeter and stationary pair scores on the
interfaces. Assume the regular interface interiors carry all
surface measure and the usual constrained second variation
$Q_0(f)=\int a f^2d\nu-\langle f,Kf\rangle\ge0$ holds for
smooth compact speeds there with $Bf=0$. Here
$a_e=-\partial_{N_e}(U_i-U_j)$ is initially signed. Assume
the interface normals span the plane in surface measure, so
no nonzero translation has speed zero almost everywhere.
Then $a>0$ almost everywhere, the ordinary form has index
exactly two on unrestricted speeds, and (IB1)–(IB4) hold
without assuming global maximality or stability in an added
coordinate.

First, on any compact part of the interior of one regular
interface, the second variation extends to bounded measurable
speeds of zero surface mean by approximation in $L^2(d\nu)$
using one fixed bump to correct the mean. The kernel and $a$
are bounded there. A positive-measure subset on which $a\le0$
would support a nonzero bounded speed of mean zero. Its kernel
quadratic form is strictly positive by the Mehler factorization
and injectivity for finite signed measures used above. Thus
second-order stability forces the positive orientation.

Polynomial length growth and bounded score gradients give
integrability of all translation terms. For the double integral,
$M_\rho(x,y)\phi_2(x)\phi_2(y)$ has a strictly positive
Gaussian quadratic decay rate in $(x,y)$, so bounded speeds
are integrable against it on the interface product. Gaussian
integration by parts therefore gives (G2) and (G3) as above.
Approximation by bounded compact speeds, with fixed independent
mass bumps, extends the balanced second variation to bounded
balanced speeds. The bumps exist since the interface graph
is connected by the finite-perimeter argument for (G1).

For a nonzero translation $s_v$, (G2) gives
$Q_0(s_v)=-(1-\rho)\|s_v\|_a^2/\rho<0$. Thus $C=BL$ is
injective by constrained stability, and it is an isomorphism
onto the centered two-dimensional label space. The negative
space of translations has dimension two, while the balanced
subspace has codimension two. This proves the index assertion.
For a compact speed $f$ we can now use its balancing
translation $\tau_f$, and the proof of (IB3) gives
$Q^{(1)}(f)\ge0$. The weighted-space extension, the strict
matrix inequality and the subsequent bounds then follow by
the same arguments. Under the planar second-variation
hypothesis, the first extra-coordinate block is therefore
nonnegative with kernel exactly the translations.

## A perimeter bound that retains the score pressures

Let $c=\phi_1(0)$, $\sigma=\sqrt{1-\rho^2}$, and take
$U_i-U_j=c_{ij}$ on the interface $e=(i,j)$.
For the maximizers and stable stationary partitions above,
\[
 \sigma S'_\rho(A)\le 2cP_\gamma(A)
  -\frac{1}{4c}\sum_{e=(i,j)}\int_{\Sigma_e}
             (c_{ij}^2+U_k(x)^2)\,d\nu_e(x),
           \qquad \{i,j,k\}=\{1,2,3\}.                       \tag{IB5}
\]
To see this, differentiate the conditional Gaussian
representation of the scores in direction $N_e$. The
largest possible negative derivative of the score difference
at the conditional masses $U_i,U_j$ is bounded by
$\rho[I(U_i)+I(U_j)]/\sigma$, where
$I(p)=\phi_1(\Phi^{-1}(p))$. For each label this follows by
selecting the corresponding upper or lower tail of one
standard normal coordinate. Since $I''=-1/I\le-1/c$ and
$I'(1/2)=0$, one has
\[
 I(U_i)+I(U_j)
  \le 2c-\frac{(U_i-U_j)^2+(1-U_i-U_j)^2}{4c}.
\]
Integrate and use (G3). Together, (IB2) and (IB5) bound the
pressure and third-score integral strictly by
$4cP_\gamma(A)(2c-\sigma P_\gamma(A))$.
