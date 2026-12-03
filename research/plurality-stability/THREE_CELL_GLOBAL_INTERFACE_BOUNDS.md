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

### Coupling all three edge perimeters

Write $P=P_\gamma(T)=3/(2\sqrt{2\pi})$, and put $s=S'_r(A)$.
For every actual balanced maximizer,
\[
 \operatorname{tr}J\ge \frac{2P^2}{rs},\qquad
 \sqrt{\det_E J}\ge \frac{\eta P^2}{rs},
 \qquad
 \eta=\frac{(b+4\sqrt{b^2/4+3/b^2})^2}{50}>\frac{39}{40},
 \qquad b=(18-2\sqrt{33})^{1/4}.                              \tag{IB9}
\]
The trace bound counts all interfaces since $|d_e|^2=2$.
The determinant bound also uses the three individual
Gaussian isoperimetric inequalities.

In fact for every positive definite matrix $N$ on $E$,
\[
 \operatorname{tr}(NJ)
 \ge \frac{(\sum_e \ell_e\sqrt{d_e^{\mathsf T}Nd_e})^2}{rs}.
\]
This follows from Cauchy--Schwarz on the union of the
interfaces, because $\sum_e\int_{\Sigma_e}a_e\,d\nu_e=rs$.
For $N=I_E$, use the Gaussian multi-bubble bound
$\sum_e\ell_e\ge P$. For the determinant, minimize over
$\det_E N=1$ and use $\inf_N\operatorname{tr}(NJ)=2\sqrt{\det_E J}$.
In this minimization the normalized lengths $\ell_e/P$ are
nonnegative, their sum is at least one, and their pairwise sums
are at least $3/5$. Indeed, $\Phi(11/25)>2/3$ by
$\phi(0)>199/500$ and the integral of $1-x^2/2$ on $[0,11/25]$.
This gives $p_*/P=(2/3)\exp(-\Phi^{-1}(1/3)^2/2)>3/5$.

The minimum of the linear length cost occurs at a permutation
of $(0,3/5,3/5)$ or $(1/5,2/5,2/5)$. With one zero length,
the other two must both be at least $3/5$. With all lengths
positive, a vertex needs three independent active constraints
and the three pairwise equations alone violate the total bound.
Thus the total and two pairwise bounds are active.
Choose the cyclic orientations of $d_e$. The three vectors
$z_e=N^{1/2}d_e$ sum to zero and the magnitude of the area
determinant of any two is $\sqrt{3}$. The first vertex has
weighted cost at least $(6/5)3^{1/4}$, by AM--GM.
For the second, put $b'=|z_1|$ on the edge of weight $1/5$.
The transverse components of $z_2,z_3$ relative to $z_1$
have magnitude $\sqrt{3}/b'$, and their longitudinal
components sum to $-b'$. Convexity of the Euclidean norm
therefore bounds the weighted cost below by
$(b'+4\sqrt{(b')^2/4+3/(b')^2})/5$.
Its minimum occurs at $b'=b$. The derivative equation,
after squaring, gives $(b')^4=18\pm2\sqrt{33}$, and the
unsquared equation requires $(b')^4<12$. The cost diverges
at either endpoint. At $b'=b$ it is less than the first
vertex bound, as is already seen by evaluating at $b'=\sqrt2$.
For the rational comparison in (IB9), squaring gives
$15973/10000<b<15975/10000$ and
$b^2/4+3/b^2>(13466/10000)^2$ from those bounds.
Thus $\eta>(15973+4\cdot13466)^2/(50\cdot10000^2)>39/40$.
The perimeter comparison here is the balanced planar
case of the [Gaussian multi-bubble theorem](https://arxiv.org/html/1805.10961v3).

### A determinant cut with the derivative tail

Put $X=C^{\mathsf T}C\succ0$, $D=\sum_i B_i^2$,
$H_r=rX+(1-r)M_A$, and $H_0=X+r(1-r)D$.
From (IB7) and the translation formula for $L$,
$J^{-1}\succ r^2I_E+r(1-r)C^{-\mathsf T}M_AC^{-1}$.
Equivalently, $J\prec r^{-1} C H_r^{-1} C^{\mathsf T}$.
By (IB9) and the determinant of this positive order,
\[
 \det H_r < \left(\frac{s}{\eta P^2}\right)^2\det X .
                                                               \tag{IB10}
\]
For a right contact, this implies the finite polynomial head cut
\[
 \det X+v\operatorname{tr}(\operatorname{adj}(X)D)+v^2\det D
 < \left(\frac{S'_r(T)}{\eta P^2}\right)^2\det X,\qquad v=r(1-r).
                                                               \tag{IB11}
\]
The two coefficients of positive degree in $v$ are nonnegative.
On a band $[l,u]\subset[1/2,1)$, testing (IB11) with $r=u$
as a fixed coefficient gives a valid necessary condition
throughout the band, since $v$ decreases and $S'_r(T)$ increases.
The trace bound in (IB9) also gives the head cut
\[
 (2-\kappa)\det X
   >(\kappa-1)v\operatorname{tr}(\operatorname{adj}(X)D)
     +\kappa v^2\det D,\qquad \kappa=2P^2/S'_r(T).
                                                               \tag{IB12}
\]
Indeed, $\operatorname{tr}(XH_0^{-1})\ge
\operatorname{tr}(XH_r^{-1})>2P^2/s$.
The leftmost trace is $(2\det X+v\operatorname{tr}(\operatorname{adj}(X)D))/\det H_0$.

To keep the derivative tail, let $h=\operatorname{tr}(X+rD)=W_1+2rW_2$.
The matrix $M_A-X-rD$ is positive semidefinite with trace $s-h$,
so in two dimensions
\[
 \det H_0+(1-r)(s-h)\lambda_{\min}(H_0)
 < \left(\frac{s}{\eta P^2}\right)^2\det X .                   \tag{IB13}
\]
This uses the determinant expansion and
$\operatorname{adj}(H_0)\succeq\lambda_{\min}(H_0) I_2$.
At a right contact, the equality of stability and the derivative
bound give
\[
 h+\frac3r\max\{0,S_r(T)-1/3-rW_1-r^2W_2\}
     \le s\le S'_r(T).
\]
The lower endpoint follows by multiplying each tail weight in
stability by its degree, which is at least three. The interval
can be tightened by other contact or anchor inequalities.
For any certified two endpoints, subtract the right side of
(IB13) from its left side. The resulting function is concave
in $s$. If it is nonnegative at both endpoints, (IB13)
fails throughout the interval.

### Joint interface constraints and anisotropic tail elimination

Retain the three edge integrals \(\ell_e\), \(w_e\), and
\(t_e=\int_{\Sigma_e}a_e\,d\nu_e\) from above. At a right contact,
\[
 \ell_e^2\le w_et_e,\qquad
 \sum_e t_e\le T_r:=rS'_r(T),\qquad
 \ell_{ij}+\ell_{ik}\ge p_*,\qquad \sum_e\ell_e\ge P .
                                                               \tag{IB16}
\]
The three variables on each edge are nonnegative. The pointwise
bound on \(a_e\) also gives
\(t_e\le a_{\max}\ell_e\) and \(\ell_e\le a_{\max}w_e\).
Each product constraint in (IB16) is a rotated second-order cone.
For a fixed matrix upper bound \(U_B\), the additional condition
\(\sum_e w_e d_e d_e^{\mathsf T}\preceq U_B\) is one ordinary
second-order cone. For a real symmetric two-by-two matrix \(M\)
the exact test is
\(\|(M_{11}-M_{22},2M_{12})\|_2\le\operatorname{tr}M\).

There is an immediate restriction on the contact topology.
Take a unit label vector perpendicular to one \(d_e\).
Its squared projection onto each of the other two edge vectors
is \(3/2\). The weighted Cauchy--Schwarz lower bound and (IB1)
give
\[
  \frac{3}{2}(\ell_f+\ell_g)^2
    \le rS'_r(A)\,v^{\mathsf T}Jv < S'_r(A).
\]
Adding the two individual perimeter constraints incident to \(e\)
now gives
\[
             \ell_e>p_*-\sqrt{S'_r(T)/6}                        \tag{IB16a}
\]
at a right contact. The right side exceeds \(0.0479\) for
\(r\le7/10\) and \(0.00068\) for \(r\le83/100\).
Use the monotonicity of \(S'_r(T)\) and enclose the endpoint
values by the explicit simplex slope [formula](check_three_cell_signed_contact_band.py).
At a fixed \(r\), a directed upper enclosure for
\(v^{\mathsf T}U_Bv\) can strengthen the lower bound on \(\ell_e\)
by replacing \(S'_r(T)\) under the square root with
\(r S'_r(T)v^{\mathsf T}U_Bv\). In particular all three pairs
must have positive Gaussian interface measure in the first
correlation band.

A fixed lower matrix \(Q_-\preceq Q=C^{-\mathsf T}D C^{-1}\)
gives such an upper bound on a band \([l,u]\). Put
\(c=\min\{l^2(1-l),u^2(1-u)\}\). As \(Q\succeq0\),
\[
 J^{-1}\succ rI+r^2(1-r)Q\succeq lI+cQ_- .
\]
When the last matrix is positive definite, take its inverse as
\(U_B\). For a moment box whose centroid map is too close to
singular to invert by intervals, one can take \(Q_-=0\).

There is an exact weighted support characterization of (IB16)
with the two \(a_{\max}\) inequalities omitted. For a positive
semidefinite \(N\) let
\[
 L_N=\min_{\ell}\sum_e\ell_e\sqrt{d_e^{\mathsf T}N d_e},
\]
where the length constraints are those in (IB16).
The minimum is the smaller cost among permutations of
\((0,p_*,p_*)\) and \((2p_*-P,P-p_*,P-p_*)\).
In fact \(3p_*/2<P<2p_*\). The first inequality follows from
\(p_*<\phi(0)\), and the second from \(p_*/P>3/5\) above.
The same active-constraint argument as in (IB9) gives the
listed vertices, including the case of zero cost on an edge.

For any \(T_r>0\), the joint cone with the \(a_{\max}\)
inequalities omitted is feasible under \(J\preceq U_B\) if and
only if
\[
                       L_N^2\le T_r\operatorname{tr}(N U_B)
                       \quad\text{for all }N\succeq0 .         \tag{IB17}
\]
Indeed the infimum of \(\operatorname{tr}(N J)\) at a fixed
feasible length vector is the squared weighted length cost
divided by \(T_r\). To see sharpness when the edge costs are
all positive, let \(t_e\) be proportional to
\(\ell_e\sqrt{d_e^{\mathsf T}N d_e}\) and put \(w_e=\ell_e^2/t_e\)
on contributing edges. Edges with zero length may have both
integrals zero. If a positive length has zero weight, allocate
a positive amount tending to zero to its \(t_e\). This gives
the same infimum. For sufficiency, the sum of the feasible
flux-matrix set and the positive semidefinite cone is convex
and closed. In a convergent sequence in this sum, its two
positive semidefinite summands have bounded traces. This
bounds each \(w_e\), each \(t_e\) by the total cap, and then
each \(\ell_e\) by Cauchy--Schwarz. Subsequence limits preserve
the inequalities. A separating functional must be nonnegative
on the positive semidefinite cone and so is represented by
\(N\succeq0\). Its exact infimum gives (IB17). Thus the full
family of probes couples all three edges. A few preselected
directions may give a weaker test.

The gradient caps can also be retained in the support test.
For \(\xi_e=d_e^{\mathsf T}N d_e\), \(a=a_{\max}>0\), and
\(\lambda\ge0\), set
\[
 \psi_a(\xi,\lambda)=
 \begin{cases}
 2\sqrt{\xi\lambda}, & \xi\le a^2\lambda,\\
 \xi/a+\lambda a, & \xi\ge a^2\lambda .
 \end{cases}
\]
Minimizing \(\xi w+\lambda t\) under \(wt\ge\ell^2\) and
\(0\le t\le a\ell\) gives \(\ell\psi_a(\xi,\lambda)\).
For \(\ell>0\), put \(t=z\ell\) and minimize
\(\xi/z+\lambda z\) over \(0<z\le a\). Zero coefficients
are interpreted by taking the infimum, including \(z\downarrow0\).
The inequality \(\ell\le a w\) follows from the same
two constraints. For \(\ell=0\) the minimum is zero.

Dualizing \(\sum_e t_e\le T_r\) now gives the exact capped
support
\[
 \inf_{\text{capped edge data}}\operatorname{tr}(NJ)
 =\sup_{\lambda\ge0}\left[
    \min_{\ell}\sum_e\ell_e\psi_a(\xi_e,\lambda)-\lambda T_r
   \right].
\]
The constraints are convex and have a strict feasible point
before imposing any upper bound on \(J\). Choose strictly
feasible lengths, positive \(t_e\) small enough to satisfy
both upper bounds strictly, and large \(w_e\). Thus the
one-constraint dual has no gap. The inner minimum again uses
the six perimeter vertices. In particular any fixed
\(N\succeq0\) and rational \(\lambda\ge0\) for which the
bracket exceeds \(\operatorname{tr}(N U_B)\) certify
infeasibility of the capped cone.

For the tail comparison put
\[
 h=W_1+2rW_2,\qquad
 U_{\rm tail}=S_r(T)-1/3-rW_1-r^2W_2,\qquad
 k=\frac{3(1-r)}r U_{\rm tail}.
\]
An actual contact has \(U_{\rm tail}\ge0\). In (IB10) write
\(Z=(1-r)(M_A-X-rD)\), so \(Z\succeq0\) and
\(\operatorname{tr} Z\ge k\). For \(N\succeq0\), set
\(A_N=C^{\mathsf T}NC\). The exact maximum over this tail
relaxation is
\[
 \sup_{\substack{Z\succeq0\\\operatorname{tr}Z\ge k}}
      \operatorname{tr}\big(A_N(H_0+Z)^{-1}\big)
  =\operatorname{tr}(A_NH_0^{-1})-
    k\,\lambda_{\min}
      \big(H_0^{-1}A_NH_0^{-1},I+kH_0^{-1}\big).
                                                               \tag{IB18}
\]
Here \(\lambda_{\min}(B,W)=\min_{v\ne0}v^{\mathsf T}Bv/(v^{\mathsf T}Wv)\).
Inverse monotonicity permits reducing the trace to \(k\).
The objective is convex in \(Z\), since for each vector \(a\),
\(a^{\mathsf T}(H_0+Z)^{-1}a\) is the supremum over \(v\) of
\(2a^{\mathsf T}v-v^{\mathsf T}(H_0+Z)v\). A decomposition
into rank-one matrices of trace \(k\) therefore bounds the
value by the largest rank-one value. For \(Z=kvv^{\mathsf T}\),
\(|v|=1\), inverting the rank-one update subtracts
\(k v^{\mathsf T}H_0^{-1}A_NH_0^{-1}v/
(1+kv^{\mathsf T}H_0^{-1}v)\) from the trace without \(Z\).
Minimizing this subtraction proves (IB18). When \(k=0\) the
claim follows directly by taking \(Z=0\).

For every nonzero \(N\succeq0\), combining (IB7), (IB16) and
(IB18) gives the strict test
\[
 L_N^2 <
 S'_r(T)\left[
    \operatorname{tr}(A_NH_0^{-1})-
    k\,\lambda_{\min}
      \big(H_0^{-1}A_NH_0^{-1},I+kH_0^{-1}\big)
 \right].                                                       \tag{IB19}
\]
The strict inequality comes from the positive definite
Schur gap. The correction vanishes for a rank-one probe
and is positive for a positive definite probe if the tail
value is positive.

The cap-free comparison has a stronger form using the entire
available slope budget. Put \(s=S'_r(A)\), \(s_T=S'_r(T)\) and
\[
 \widehat J=(s/s_T)J,\qquad
 \widehat w_e=(s/s_T)w_e,\qquad
 \widehat t_e=(s_T/s)t_e.
\]
Here \(s>0\) by (IB2) and the perimeter comparison.
The new variables preserve edge Cauchy--Schwarz and the lengths,
with \(\sum_e\widehat t_e=r s_T\). Define the positive Schur slack
\[
 \widehat G=\frac1r C^{\mathsf T}\widehat J^{-1}C-H_0 .
\]
By (IB7) and the derivative identity, with \(Z\) as in (IB18),
\(\widehat G\succ(s_T/s)Z+(s_T/s-1)H_0\).
Using \(\operatorname{tr}Z=(1-r)(s-h)\) and
\(\operatorname{tr}H_0-(1-r)h=rW_1\) gives
\[
 \operatorname{tr}\widehat G>
       (1-r)(s_T-h)+(s_T/s-1)rW_1 .
\]
Consequently some positive semidefinite \(\widehat Z\prec\widehat G\)
has trace \(\widehat k=(1-r)(s_T-h)\), by scaling \(\widehat G\).
Apply (IB18) with \(\widehat k\) and apply Cauchy--Schwarz to
the hatted integrals to obtain (IB19) with \(\widehat k\)
in place of \(k\). This only strengthens (IB19) because
\(s_T-h\ge 3U_{\rm tail}/r\) and the maximum in (IB18)
decreases with the required trace. The two gradient caps are
available for the original edge integrals. Rescaling them can
invalidate either cap.

For fixed genuine edge data one can also eliminate the tail
while retaining a common orientation across every probe.
Given \(J\succ0\) and a required trace \(k_*\ge0\), a matrix
\(Z\succeq0\) with \(\operatorname{tr}Z=k_*\) and
\(H_0+Z\prec C^{\mathsf T}J^{-1}C/r\) exists precisely when
\(G=C^{\mathsf T}J^{-1}C/r-H_0\succ0\) and
\(\operatorname{tr}G>k_*\).
Necessity follows by tracing the strict order. Sufficiency
follows by scaling \(G\). For the unscaled edge data take
\(k_*=(1-r)(\sum_e t_e/r-h)\). After multiplying by \(\det J\)
the trace test is
\[
 \sum_e w_e\big(2W_1-|C^{\mathsf T}d_e|^2\big)
 >
 3\left(r^2 W_1+(1-r)\sum_e t_e\right)
          \sum_{e<f} w_e w_f .                                 \tag{IB20}
\]
For this expansion use
\(\operatorname{adj}(J)=(\operatorname{tr}J)I-J\) and
\(\det J=3\sum_{e<f}w_e w_f\). This retains the slope and the
orientation with the same edge data. Its polynomial constraint
is generally nonconvex.

At a fixed head and rate, the difference between the squared
weighted length cost and the right side is concave in \(N\).
For a fixed length vector, the squared cost is a sum of linear
terms and positive multiples of geometric means of two linear
forms. Its minimum over the vertices is concave. The smallest
generalized eigenvalue in (IB18) is an infimum of linear
functions of \(N\). Thus one can search for the strongest
probe over the positive semidefinite trace-one disk by
convex optimization. A rational probe has the same validity
regardless of how it was found. To enclose the correction from
below, for positive definite \(B,W\) in two dimensions use
\[
 \lambda_{\min}(B,W)=
 \frac{2\det B}{\operatorname{tr}(\operatorname{adj}(W)B)+
     \sqrt{\operatorname{tr}(\operatorname{adj}(W)B)^2-4\det W\det B}} .
\]
In a box the upper endpoint of the denominator and a
nonnegative lower endpoint of \(\det B\) give the required
direction. This supports a directed cut only when the interval
also verifies an invertible \(C\) and positive \(H_0\).

### Rotation and translation in the same Mehler block

Use the notation of (IB8), and let \(J_{\mathrm{rot}}\) be the planar
quarter-turn, distinct from the label-flux matrix \(J=FF^*\). Set
\[
 c_A=\sum_i B_i J_{\mathrm{rot}}m_i,\qquad
 R_A=\sum_{n\ge1}r^n\Omega_n,\qquad
 \Omega_n=\sum_i\|(J_{\mathrm{rot}}x)\cdot\nabla\Pi_n f_i\|_2^2 .
\]
An actual balanced planar maximizer satisfies the strict block inequality
\[
 \boxed{
 \begin{pmatrix}
 M_A-C^{\mathsf T}C-r\sum_i B_i^2 & r c_A\\
 r c_A^{\mathsf T} & R_A-rW_1(A)
 \end{pmatrix}\succ0 .}                                                \tag{IB14}
\]
In particular the lower bound in (IB8) can include the positive
rank-one term \(r^2c_Ac_A^{\mathsf T}/(R_A-rW_1(A))\). It may be
kept together with the upper bounds on \(M_A\) from (IB7)–(IB8).
The same argument applies under the hypotheses on ordinary stable
stationary planar partitions above.

Write \(X(x)=J_{\mathrm{rot}}x\) and \(s_{\rm rot}=X\cdot N\). For any
speed \(s\), let \(m_{s,i}\) be its signed Gaussian surface flux out of
label \(i\), with the conventions of (IB8). Differentiating a rotation
of the partition gives \(m_{s_{\rm rot},i}=-X\cdot\nabla f_i\) in the
Gaussian distribution convention. The OU operator commutes with
rotations. Therefore on the regular interface \(e=(i,j)\),
\[
 (K s_{\rm rot})_e=-X\cdot\nabla(T_r f_i-T_r f_j)
                  = a_e s_{{\rm rot},e}.
\]
The interface prices are constant along each interface and remain
unchanged when the entire partition is rotated. Polynomial interface
length growth, the Gaussian decay of the joint kernel, and the bound on
\(a_e\) justify the use of this at-most-linear speed in \(\mathcal H\)
and in the kernel form. Thus \(\mathcal K s_{\rm rot}=s_{\rm rot}\) and
\(\langle s_{\rm rot},\mathcal K s_{\rm rot}\rangle_a=R_A\), the latter
by the Mehler expansion of the signed flux. The translation speed
\(s_v=v\cdot N\) has \(\mathcal K s_v=r^{-1}s_v\) by (G2).
The speeds are orthogonal since the eigenvalues differ.

The constant and linear Hermite moments of the two fluxes follow from
Gaussian divergence:
\[
 \begin{array}{c|cc}
     & \displaystyle\int dm_{s,i} &
       \displaystyle\int x\,dm_{s,i}\\ \hline
 s_v & (Cv)_i & -B_i v\\
 s_{\rm rot} & 0 & J_{\mathrm{rot}}m_i .
 \end{array}
\]
Indeed \(X\) has Gaussian divergence zero, and differentiating the
coordinate test function \(x_j\) along \(X\) gives \((J_{\mathrm{rot}}x)_j\).
In particular \(s_{\rm rot}\ne0\) since the centroid map has full rank.
By the translation identity of (IB8), the kernel form on
\(s_v+t s_{\rm rot}\) is \(v^{\mathsf T} M_Av+t^2 R_A\).
Subtract its constant and linear Mehler contributions, as given by
the table. The remaining quadratic form is exactly (IB14).
It is nonnegative because it is a sum of the higher squared Hermite
moments with positive weights. If it vanishes, each signed flux of
\(s_v+t s_{\rm rot}\) has no moments of degree at least two. Subtracting
its affine Hermite density times Gaussian measure leaves a finite
signed measure with all Hermite moments zero and Gaussian tails.
The same uniqueness argument as in (IB1) makes that measure zero.
The original flux is supported on the interfaces and singular to
Gaussian measure, so it too is zero. Its kernel form then vanishes.
The translation and rotation norms are positive on their respective
nonzero speeds and the eigenspaces are orthogonal. Hence \(v=0=t\),
which proves strictness.

#### Upper bounds for the rotational remainder

The first two angular energies are
\[
 \Omega_1=W_1(A),\qquad
 \Omega_2=\tfrac12\sum_i\|[J_{\mathrm{rot}},B_i]\|_{\rm F}^2 .
\]
The second formula follows by differentiating
\(\Pi_2 f_i(x)=(x^{\mathsf T} B_i x-\operatorname{tr} B_i)/2\);
the centered quadratic associated to a symmetric matrix \(B\) has
squared norm \(\|B\|_{\rm F}^2/2\).
A polynomial of total degree at most \(n\), restricted to each
circle, has no angular Fourier frequency with absolute value greater
than \(n\). Angular Parseval and radial integration give
\(\Omega_n\le n^2W_n(A)\).

At a right contact put
\[
 \begin{split}
 M&=\tfrac23-W_1-W_2,\\
 U&=S_r(T)-\tfrac13-rW_1-r^2W_2,\\
 V&=rS'_r(T)-rW_1-2r^2W_2 .
 \end{split}
\]
Here \(M,U\) are the exact tail mass and value and \(V\) is an upper
bound for the tail slope, all from degree three onward. In
particular the rotational remainder is bounded above by
\[
 \overline R_1=r^2\Omega_2+K_r M,\qquad K_r=\max_{n\ge3}n^2r^n.
\]
The maximum is attained at \(3\) or an integer adjacent to
\(-2/\log r\), as follows by differentiating \(x^2r^x\).
More generally, any constants \(\lambda,\eta,\nu\) with \(\nu\ge0\)
and \(\lambda r^{-n}+\eta+\nu n\ge n^2\) for \(n\ge3\) give the bound
\(r^2\Omega_2+\lambda M+\eta U+\nu V\).
If \(s\) is a valid upper anchor, a term \(\zeta(s/r)^n\), with
\(\zeta\ge0\), can be added to this majorant and contributes at most
\(\zeta(S_s(T)-1/3-sW_1-s^2W_2)\) to the bound.

A second bound uses smoothing and avoids large maximum multipliers
near \(r=1\). Put \(u_i=T_{\sqrt r}f_i\), and for \(x\ne0\) let
\(\tau(x)=J_{\mathrm{rot}}x/|x|\) and
\(q(x)=((1-r)/r)\sum_i|\partial_{\tau(x)}u_i(x)|^2\).
For a conditional standard Gaussian \(Z\), differentiation gives
\[
 \sqrt{(1-r)/r}\,\partial_{\tau}u_i(x)
   =\mathbb E[(\tau\cdot Z)f_i(\sqrt r\,x+\sqrt{1-r}Z)].
\]
These three moment numbers sum to zero. The sum of the positive
numbers is at most \(\mathbb E[(Z_1)_+]=\phi(0)\), and the sum of the
absolute values of the negative numbers has the same bound. Their
sum of squares is therefore at most \(2\phi(0)^2=1/\pi\).
Also \(q(x)\le 1-\sum_i u_i(x)^2\) by applying Cauchy–Schwarz
to the centered label indicators. Its total integral is at most
\(((1-r)/r)\sum_i\|\nabla u_i\|_2^2=(1-r)S'_r(A)\).
The latter is at most \(1-S_r(A)\), term by term in the Hermite
expansion. At a right contact take
\(\nu_*=\min(1/\pi,(1-r)S'_r(T))\), so that
\(0\le q\le 1/\pi\) and \(\int q\,d\gamma_2\le\nu_*\).

Since \(|X_{\gamma}|^2/2\) for \(X_{\gamma}\sim\gamma_2\) has the
unit exponential law, the largest \(\int |x|^2q\,d\gamma_2\) with
these constraints fills the upper tail with density \(1/\pi\).
To verify this directly, subtract \(2\log(1/(\pi\nu_*))\) from
\(|x|^2\) and compare the integrands inside and outside that upper
tail, then use the mass upper bound. Thus
\[
 R_A=\frac r{1-r}\int |x|^2q(x)\,d\gamma_2(x)
 \le \frac{2r}{1-r}\nu_*[1+\log(1/(\pi\nu_*))].
\]
Subtract \(rW_1\) for a second upper bound \(\overline R_2\) on the
rotational remainder. The function in square brackets times
\(\nu_*\) is understood by continuity at zero.

If \(\overline R\) is any of these upper bounds, the trace and Schur
complement in (IB14) imply the strictly necessary right-contact cut
\[
                  r^3|c_A|^2 < V\,\overline R .                      \tag{IB15}
\]
All of \(c_A,\Omega_2,W_1,W_2\) are affine in the shared quadratic
Hermite-head lift. A simple uniform rotated second-order cone for
\(r\in[l,u]\subset(0,1)\) uses \(l^3|c_A|^2\) on the left,
\(\overline V=uS'_u(T)-lW_1-2l^2W_2\) and
\(\overline R=u^2\Omega_2+K_u M\) on the right, with both upper
budgets nonnegative. The enclosure directions use nonnegativity
of the Hermite weights, angular energies and tail mass. This is a
condition on actual maximizers or verified stable stationary
partitions with the requisite contact slope. It does not impose
an angular eigenvalue estimate for arbitrary competitors.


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

A separate floating-point check at \(r=0.749\) evaluated (IB11)–(IB15)
on 1,328 centroid-coupled LP heads from the lower-gap frontier.
The determinant and trace cuts did not reject any head that passed
the isotropic and spectator tests. The scalar rotation test failed
at two additional heads, both of which already failed the exact
contact slope budget. The new block can be used jointly with (IB7)
without reducing it to this scalar test. These are point-head
observations.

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
