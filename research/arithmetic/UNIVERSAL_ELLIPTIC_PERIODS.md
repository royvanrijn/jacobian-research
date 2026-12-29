# Elliptic product periods on powers of the universal abelian variety

Work over \(\mathbb C\), with rational Chow and ordinary rational
cohomology of stacks. Let \(g\ge2,\ s\ge0,\ m=g+s-1\) and
\(d=g(g+1)/2+gs\). On the universal power \(\mathcal X_g^s\) put
\[
 P_{g,s}=[\mathrm{PR}_{g,s}],\qquad
 D_{g,s}=P_{g,s}-\mathsf{taut}_s(P_{g,s}).
\]
Use the pushforward from **one ordered splitting** \(E\times Y\)
with all \(s\) points in \(0\times Y\). This is the family over
\(S=\mathcal A_1\times\mathcal A_{g-1}\) in
[Canning et al. (C), v3, §§5.7 and 6.3](https://arxiv.org/pdf/2601.04353).
For \(s=0\) take the ordered product on \(\mathcal A_g\). For the
distinction from independent choices of splittings in (18), particularly
in genus two, see [the product convention in U2](UNIVERSAL_HODGE_PAIRING.md#the-product-convention-in-the-stated-codimension).
With \(M_{ii}=\theta_i,\ M_{ij}=\eta_{ij}/2\) for \(i\ne j\), C,
Definition 42 and Theorem 12 give
\[
 R_s=\mathbb Q[\lambda_i,\theta_i,\eta_{ij}]\subset{\rm CH}^*(\mathcal X_g^s),
 \qquad
 \mathsf{taut}_s(P_{g,s})=
 \frac{g\lambda_{g-1}\det M}{6|B_{2g}|\prod_{j=0}^{s-1}(g+j/2)}.       \tag{1}
\]
The fibre divisors are rigidified. Empty products and determinants are one.

**Theorem UP1 (Direct period).**
If \(g+s\ge6\) is even, there is a
real class in \(H_c^{2d-2m}(\mathcal X_g^s)\) annihilating
\({\rm cl}(R_s^m)\) and detecting \(P_{g,s}\). For \(s>0\) it detects
the projection to
\[
       H^{2g-2}(\mathcal A_g,\mathbb V_{s,s})
       \ \subset\ H^{2m}(\mathcal X_g^s),                        \tag{2}
\]
where \(\mathbb V_{s,s}\) has symplectic highest weight
\((s,s,0,\ldots,0)\) and fibre weight \(2s\). In particular
\[
 D_{7,1}=P_{7,1}-\tfrac17\lambda_6\theta
 \quad\text{pairs to }5/13\text{ with a class in }
 H_c^{56}(\mathcal X_7,\mathbb R).
\]

**Theorem UP2 (Propagation).**
For \(g+s\ge6\), provided \(s\ge1\)
or \(g\) is even, \(P_{g,s}\) is non-tautological even in cohomology.
In particular \(D_{g,s}\ne0\) in rational Chow throughout this range.
Every odd \(g\ge5\) works from the first coordinate onward.

**Corollary UP3 (Small weights).**
For \(s\ge1\), the class
\({\rm cl}(D_{g,s})\) is nonzero exactly when \(g+s\ge6\). For
\(g+s=6,8,10\) and \(s>0\) its projection to (2) spans the
one-dimensional lowest-weight part there. In genus seven with one
coordinate the whole difference in cohomology lies on this line.
The upper bounds here use intersection cohomology computations.

In the [genus-eight path](GENUS_EIGHT_ELLIPTIC_PERIOD.md), six pairs
of shear and translation directions correspond to the six lower axes.
In genus \(g\) there are \(g-2\) such pairs. Each pair changes sign
between two elliptic branches. A universal coordinate supplies another
such sign, through a plane isotropic for the full polarization whose
projection to the selected elliptic plane has signed area. The path
therefore sees \(g+s\) in the parity and the modular weight. The test
works independently of the [universal homomorphism theorem](UNIVERSAL_HODGE_PAIRING.md)
and of modularity of any series of cycles. [Petersen, §§5.4–5.5,
Theorem 5.1](https://arxiv.org/pdf/1310.7369) uses the middle modular
symbol for a genus-two Gysin map with coefficients \(\mathbb V_{2a,2a}\).
The construction below realizes the coefficient test on the universal
powers in every genus. For the unmarked case, [E1](EVEN_GENUS_ELLIPTIC_PERIODS.md)
also treats arbitrary homomorphism degree by Hecke operators.
UP4 isolates the restriction map needed for C, Conjecture 19. UP5
reduces the genus-seven case to intersection numbers on stable
genus-five curves with six marks. The rank comparison remains open.

## A compact current with fibre directions

Use marked periods \(Z=X+iY\) and real torus coordinates
\(z_\nu=p_\nu+Zq_\nu\) modulo \(\mathbb Z^g+Z\mathbb Z^g\).
Write \(r=g-2,\ c=100g^2,\ H=I_r+\mathbf1\mathbf1^t/10\).
For \(B\in M_{r,2}(\mathbb R),\ X\in{\rm Sym}_g(\mathbb R)\), set
\[
 h_B=\begin{pmatrix}I_2&0\\ B&I_r\end{pmatrix},\quad
 Q_t=\begin{pmatrix}1&t\\ t&1\end{pmatrix},\quad
 Z=X+ic\,h_B\operatorname{diag}(Q_t,4H^{-1})h_B^t,
 \qquad t\in I=[-1/2,1/2].                                    \tag{3}
\]
Omit the lower block for \(g=2\). The group \(N\) with product
\((B,X)(B',X')=(B+B',X+h_B X'h_B^t)\) acts by
\(Z'\mapsto h_B Z'h_B^t+X\). On Betti coordinates its action is
\[
 \rho(B,X)(p,q)=(h_Bp-Xh_B^{-t}q,\ h_B^{-t}q).                  \tag{4}
\]
Indeed the new complex coordinate is \(h_B z'\). This is a symplectic
representation preserving the lattice at integral arguments.

Use the semidirect product \(\widetilde N=N\ltimes_\rho(\mathbb R^{2g})^s\)
with product \((n,u)(n',u')=(nn',u+\rho(n)u')\) diagonally on the
\(s\) slots. On \(L=\widetilde N(\mathbb Z)\backslash\widetilde N\)
use Haar probability measure \(\mu\). Unit cubes for \(B\), the upper
triangle of \(X\), and \(u=(p_\nu,q_\nu)_\nu\), reduced in that order,
give a fundamental domain with ordinary product measure. Both translations
have Jacobian one by triangularity, \(\det h_B=1\) and (4). In particular
\(L\) is compact. Equations (3)–(4) define a family \(f:I\times L\to
\mathcal X_g^s\) factoring through the quotient using only integral
Siegel parabolic changes of marking and lattice translations.

For \(v=(a,b)^t,\ \ell_v=(-b,a)\), extend both \(v\) and
\(w=\ell_v^t\) by lower zeros when used as \(g\)-vectors. In the Lie
algebra take the following fields, extended by left translation.
Unspecified entries vanish. The \(e_j\) are the lower basis vectors.
\[
 \begin{array}{c|l}
 A & \delta X=vv^t\\
 B_j & \delta B=e_j\ell_v\\
 C_j & \delta X=ve_j^t+e_jv^t\\
 D_\nu & \delta q_\nu=w\\
 P_\nu & \delta p_\nu=v
 \end{array}
\]
Thus at \((B,X,u)\) the last two fields in their slot are
\((-Xw,w)\) and \((h_Bv,0)\). In particular the first entry of
\(D_\nu\) must change with the real translation. The base fields keep
\(u\) fixed. For fixed \(v\) all fields commute. A shear generator \(b_j\)
in the lower left block kills \(v\), and \(b_j^tw=0\). For each displayed
translation matrix \(T\), \(b_jT+Tb_j^t=0\) and \(Tw=0\). These identities
kill the brackets both in \(N\) and in its action (4). The fibre group
is abelian. Define the linear map from \({\rm Sym}^{2m}\mathbb R^2\) by
\[
 W((ax+by)^{2m})=A\wedge
       \bigwedge_{j=1}^r(B_j\wedge C_j)\wedge
       \bigwedge_{\nu=1}^s(D_\nu\wedge P_\nu).
\]
The polynomial degree is \(2+2r+2s=2m\), and the wedge has length
\(2m-1\). For \(G\in{\rm SL}_2(\mathbb Z)\), \(k=\operatorname{diag}(G,I_r)\)
acts by \(B\mapsto BG^{-1},\ X\mapsto kXk^t,\ (p,q)\mapsto(kp,k^{-t}q)\).
This is a lattice and measure preserving automorphism. It intertwines
\(W\) with the column action since \(\ell_{Gv}=\ell_vG^{-1}\).

Take \(F\) satisfying
\[
 SF=-F,\qquad (1+U+U^2)F=0,\qquad
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 U=\begin{pmatrix}1&-1\\1&0\end{pmatrix}.
                                                                    \tag{5}
\]
For a smooth \(2m\)-form \(\alpha\) set
\[
 T_F(\alpha)=\int_I\!\int_L (f^*\alpha)(\partial_t\wedge W(F))\,d\mu\,dt.
                                                                    \tag{6}
\]
On each pure power, expanding \(d\beta\) leaves only endpoint terms.
Indeed brackets vanish, and the fields on \(L\) preserve the measure
by right translation. At the positive endpoint \(U\) preserves \(Q_t\)
by congruence, and at the negative endpoint \(SUS^{-1}\) does. In each
endpoint integral the change of variables above thus replaces \(F\)
by its transform without changing the integral. The three-term orbit
sum vanishes at both ends by (5). This proves closure already on the
parabolic quotient. Compact support follows from the parameter domain.
Oriented orbifold de Rham duality gives a class in \(H_c^{2d-2m}\).
One can equivalently lift to a neat finite level and average.

Any term containing a positive Hodge class pairs to zero. On the
parabolic quotient the frame of constant holomorphic differentials
has constant transition matrices, so the Hodge bundle is flat there.
For simultaneous multiplication by \(n\ge2\) on the fibres,
\(T_F([n]^*\alpha)=n^{2s}T_F(\alpha)\). The map \(u\mapsto nu\) preserves
torus probability measure, multiplies the \(2s\) fibre fields by \(n\)
and preserves the base fields. A pure divisor monomial in \(\theta,\eta\)
of codimension \(m\) has eigenvalue \(n^{2m}\) by symmetry and
rigidification, or C, (42). Since \(m>s\), this proves all the
tautological vanishing.

## Which component the test detects

Write \(V=R^1\pi_*\mathbb Q\) for the universal abelian variety.
On a marked torus the changes of \((p,q)\) are constant linear maps.
Forms using invariant vertical differentials compute cohomology. This
is the torus de Rham quasi-isomorphism on contractible base charts,
hence globally by fine resolutions, as in [U3, (4)](UNIVERSAL_HODGE_PAIRING.md#splitting-and-lifting-the-fibre-degrees).
In particular the piece of fibre multidegree \((2,\ldots,2)\) in
degree \(2m\) is
\[
 H^{2g-2}(\mathcal A_g, L_s),\qquad L_s=(\textstyle\bigwedge^2 V)^{\otimes s}.
                                                                    \tag{7}
\]
Over \(\mathbb Q\) the same splitting follows by the distinct
multiplication eigenvalues in each slot of Leray. Fibre multiplication
acts by \(n^j\) in degree \(j\), forcing degeneration and splitting
the filtration. In the invariant model all base fields in (6) are
horizontal, so the test uses only (7).

For \(s>0\) the vertical tensor evaluated by (6) at each pure power is
\[
  \big((-Xw,w)\wedge(h_Bv,0)\big)^{\otimes s}\in L_s^\vee .
\]
For \(v\ne0\) these two vectors are independent and span an isotropic
plane by (4) and \(\ell_v v=0\). Complete them to a symplectic basis.
Thus this tensor is a symplectic translate of
\((e_1\wedge e_2)^{\otimes s}\) in a standard symplectic basis with
\(e_1,e_2\) in its first Lagrangian. This is a highest weight vector of
weight \((s,s,0,\ldots,0)\). That weight space has dimension one since
each wedge factor must contribute both first weights. Complete
reducibility shows that the orbit spans the single irreducible of this
weight. Its dual in (7) gives (2). The projection is defined over
\(\mathbb Q\) by the unique highest weight summand of the split symplectic
group. If this component of a class vanishes, represent it using the
other flat summands, which the tensor annihilates. This proves the
factorization in UP1.

## The elliptic branches

On a marked chart a polarized elliptic splitting amounts to a
complex-linear orthogonal projector of rank one preserving the lattice.
Indeed its image and kernel split the lattice integrally, and the
unimodular alternating form restricts unimodularly on each summand.
Conversely the polarized splitting supplies the projector. A symplectic
basis adapted to the splitting exhibits the branch by the \(g-1\)
complex off-block periods and the \(s\) zero elliptic coordinates.
The proper product map is locally a sum of such embedded branches.
Pulling back to the marked chart fixes the target identification, so
each projector occurs once, including at a self-intersection. For \(g=2\)
the two orders of the base product count separately.

Here are bounds uniform in all the remaining coordinates. For the
polarization metric, the squared length of \(m_0+Zn\) is
\((m_0+Xn)^tY^{-1}(m_0+Xn)+n^tYn\). A nonzero integral \(n\) costs at
least \(c\min(1/2,4/(1+r/10))>1\), by separating the cases with and
without lower entries. On real lattice vectors \(m_0=(u_0,z_0)\) the
squared length multiplied by \(c\) is
\[
 u_0^tQ_t^{-1}u_0+\tfrac14(z_0-Bu_0)^tH(z_0-Bu_0).              \tag{8}
\]
One may take the entries of \(B\) in a centered unit cube. The upper
basis vectors then cost at most \(2+r(1+r/10)/16<c\)
in (8), and the lower ones cost \(11/40\). Hence every basis vector
has unscaled squared length less than one. Contractivity forces the
projector to preserve the real lattice. It is a real integral matrix
\(R\) acting complex linearly.

A nonzero upper component costs at least \(2/3\) in (8), so \(R\)
preserves the lower lattice. Its restriction there is either zero or
the identity. Indeed the coordinate vectors have shortest nonzero
\(H\)-length squared \(11/10\) and are mutually nonorthogonal.
Under an integral orthogonal splitting each must belong to one summand,
and all to the same one. For \(r>1\) rank excludes the identity.

When the lower block is killed, self-adjointness puts the image in
the graph of \(B\). Thus
\[
 R=\begin{pmatrix}R_0&0\\ BR_0&0\end{pmatrix},
\]
where \(R_0\) is an integral rank-one orthogonal projector for
\(Q_t^{-1}\). Up to scaling this binary norm is
\(u_1^2+u_2^2-2tu_1u_2\), with minimum one on both basis vectors.
They must be eigenvectors with distinct eigenvalues, forcing \(t=0\).
For the chosen axis \(k=1,2\), \(B_{\cdot k}\) is integral, so reduce
it to zero by an integral shear. The other possibility occurs only
for \(g=3\). Projection onto the lower line along the graph of \(B\)
then has last row \((-B,1)\), so the entire row \(B\) is integral.
Reduce it to zero, with \(k=3\) and \(t\) free.

In either reduced chart \(R\) is coordinate projection and \(Y\)
is block diagonal at that axis. In \(RZ=C_0+ZD_0\) with integral
\(C_0,D_0\), imaginary parts give \(D_0=R\), leaving exactly integrality
of the off-diagonal entries of column \(k\) of \(X\). Translate them
to zero, transforming the Betti coordinates by (4). The remaining
conditions are \(p_{\nu k}=q_{\nu k}=0\bmod1\) for every slot.
Conversely these data give the required splitting with all points in
its complement.

## Evaluation and endpoint tensors

Take normal pairs in real, imaginary order for
\(Z_{12},Z_{k,3},\ldots,Z_{k,g}\) on a binary branch, then the
pairs \(p_{\nu k},q_{\nu k}\). These last pairs are positively
oriented since \(p+Z_{kk}q\) has real determinant \(Y_{kk}>0\).
Using the actual complex coordinates adds multiples of the base
normal rows from \(dZ\,q_\nu\) at the branch and multiplies both the
normal volume and absolute Jacobian by \(Y_{kk}^s\).

The imaginary base normals divided by \(c\) are
\(t,B_{jk}+tB_{j,3-k}\). Together with the real off-diagonal entries
and the selected fibre pairs these give transverse equations with
absolute Jacobian \(c^{g-1}\). The residual measure has mass one.
Use centered cubes with the specified entries zero, leaving the other
shear column, the other real entries and the other Betti coordinates
free in unit intervals. Integral changes of chart are triangular with
unit absolute determinant on these remaining variables. For the lower
branch in genus three the two imaginary cross entries are \(cBQ_t\),
also transverse since \(Q_t\) is invertible, even on each endpoint
face.

To evaluate (6), use smooth Thom representatives shrinking to the
proper immersion, one term per branch. In the compact parameter domain
the limit is integration over these transverse inverse images, evaluating
the ordered normal volume on the wedge and dividing by the absolute
Jacobian. Indeed locally straighten the normal equations, rescale
the normal variables by the Thom radius and integrate the resulting
approximate identity. Only the purely normal top term survives, with
fibre integral one. Smooth terms with fewer normal differentials tend
to zero after rescaling. A partition of unity on the immersion over
the compact image suffices, and one may use invariant finite charts.
At a transverse endpoint face one keeps the interval coordinate
among the free variables, with the same limit and no endpoint atom.
Each representative gives the same pairing by closure.

At a binary branch evaluate on \(\partial_t\wedge W((ax+by)^{2m})\).
The translation fields there have values \(h_BT h_B^t\). On \(A\)
the real \(12\) entry is \(ab\), and on the \(C_j\) it vanishes.
The other real rows on the \(C_j\) give \(v_k I_r\).
The imaginary rows on \(\partial_t,B_j\) are triangular with diagonal
\(c,c\ell_{v,k},\ldots,c\ell_{v,k}\). The base fields put imaginary
before real in each pair. The two vertical columns in slot \(\nu\)
on its last two rows give
\[
 \det\begin{pmatrix}-(Xw)_k&v_k\\ \ell_{v,k}&0\end{pmatrix}
       =-\ell_{v,k}v_k .
\]
On the lower branch \(B=0\) and \(P_\nu\) has zero normal projection.
Even without fibre slots the \(\partial_t\) column vanishes there.
Thus only the two binary terms remain, with normalized values
\[
 (-1)^m ab(\ell_{v,k}v_k)^{r+s},\qquad
 \ell_{v,1}v_1=-ab,\quad \ell_{v,2}v_2=ab.
\]
For \(g=7\) the exponent \(r+s\) changes from five to six in passing
from zero to one slot. In general \(r+s=m-1\), so by linearity
\[
 T_F(P_{g,s})=
 (-1)^m(1+(-1)^{m-1})\,\frac{[x^my^m]F}{\binom{2m}{m}}.        \tag{9}
\]
The two signs cancel for odd \(g+s\). For \(g+s=8\) use the
[N8.1 tensor](GENUS_EIGHT_ELLIPTIC_PERIOD.md#a-closed-current-on-the-parabolic-quotient)
\[
 36(x^{13}y+xy^{13})-245(x^{11}y^3+x^3y^{11})
 +539(x^9y^5+x^5y^9)-660x^7y^7 .
\]
It satisfies (5) by substitution, and gives \(1320/3432=5/13\).
For \(g+s=6\) one can use
\(-4(x^9y+xy^9)+25(x^7y^3+x^3y^7)-42x^5y^5\), giving \(1/3\).

For every even \(g+s\ge6\) take the weight \(K=2m+2=2g+2s\)
level-one cusp form \(f_K=\Delta E_4^{(K-12)/4}\). It is strictly
positive on the positive imaginary axis. For completeness, with
\(E_j\) the lattice Eisenstein sum of weight \(j=4,6\) divided by
\(2\zeta(j)\), take \(\Delta=(E_4^3-E_6^2)/1728\).
Absolute convergence and reindexing give modularity, and
\[
 E_j(z)=1+\frac{(-2\pi i)^j}{(j-1)!\zeta(j)}
                    \sum_{a,b\ge1} b^{j-1}e^{2\pi iabz}.
\]
This follows by differentiating the partial fractions of
\(\pi\cot(\pi z)\) \(j-1\) times on each positive lattice row and
pairing opposite rows. Thus \(E_4(iy)>1\), and \(E_6(iy)\) increases
from \(E_6(i)=0\) by inversion symmetry to \(1\) on \(y\ge1\).
This gives positivity there and hence everywhere on the axis by
the transformation law in weight divisible by four. Vanishing of the constant term gives
exponential decay at infinity.

Use the real part of the tensor integral
\[
                 \int_0^{i\infty} f_K(z)(zx+y)^{2m}\,dz .       \tag{10}
\]
The differential transforms by the column action since
\(K-2m-2=0\). Inversion gives convergence at zero. The image of the
path under \(S\) reverses it, and its images under \(1,U,U^2\) join
\(0,\infty,1,0\) cyclically. The integral around that triangle
vanishes by holomorphy, truncating in cusp coordinates where the
connecting arcs give exponentially small errors. This proves (5).
The middle coefficient is
\(\binom{2m}{m}i^{m+1}\int_0^\infty f_K(iu)u^m\,du\), real and nonzero
since \(m\) is odd. Rational tensors would also suffice since (5)
has rational coefficients. This proves UP1 without requiring an
eigenform or a general central-value conjecture.

## Forgetting a universal coordinate

Let \(p:\mathcal X_g^{s+1}\to\mathcal X_g^s\) forget the last point and
write
\[
 {\cal L}_s(z)=p_*\left(\frac{\theta_{s+1}^{g-1}}{(g-1)!}z\right).
\]
On the selected splitting that point varies in the principally polarized
\((g-1)\)-fold \(Y\), on which the indicated class has degree one. Thus
\[
 {\cal L}_s(P_{g,s+1})=P_{g,s},\qquad
 {\cal L}_s(D_{g,s+1})=D_{g,s}.                                \tag{11}
\]
For the second identity, \(p_*,p^*\) preserve the tautological rings
by C, Propositions 40–41 and the paragraph after Definition 42.
The adjoint on tautological tests for the top Hodge pairing is
\(b\mapsto p^*b\,\theta_{s+1}^{g-1}/(g-1)!\), by pushing both
integrals to \(\mathcal A_g\). Perfection (C, Theorem 43) gives
commutation with projection. This proves (11) in Chow and hence in
cohomology. Iteration uses exponent \(g-1\) **per forgotten point**,
as is also forced by codimension in [C, Remark 49](https://arxiv.org/pdf/2601.04353).

If \(g+s\) is odd in the range of UP2, then \(s\ge1\) and
\(g+s-1\) is even and at least six. Apply UP1 one slot lower.
A tautological cohomology class upstairs would give one downstairs
by \({\cal L}_{s-1}\), a contradiction. Equivalently pull back the
compact test along the proper map and multiply by the same normalized
theta power. This proves UP2. It also explains why cancellation in
(9) for odd sums is compatible with nonvanishing.

## Small weights and the genus-seven line

First identify the coefficient class. Over the ordered product
\(i:S\to\mathcal A_g\), let \(u_E\in\bigwedge^2 V\) be the class of a
point on the elliptic factor, extended by zero on the complement. It
is a flat tensor of Hodge type \((1,1)\). The class of \(P_{g,s}\)
has only multidegree \((2,\ldots,2)\) and corresponds in (7) to
\[
                            i_!(u_E^{\otimes s}).                 \tag{12}
\]
Indeed the elliptic zero divisor equals the rigidified theta class
rationally. Its restriction at zero is \(-\lambda_1=0\) on
\(\mathcal A_1\) by the discriminant, and it is symmetric of degree
one. Its multiplication eigenvalue is \(n^2\). Proper Gysin along the
base splitting commutes with the fibre eigenprojectors and acts on
(7) by coefficient Gysin. In a base chart the Thom factor comes from
the base and multiplies the flat fibre form, with branches added under
descent. This also proves (12) in the invariant model. Each term of
\(\det M\) has multidegree \((2,\ldots,2)\) by its row and column
indices.

The symplectic invariant component of (12) is
\[
         {\rm cl}(P_{g,0})\,\frac{\det M}{\prod_{j=0}^{s-1}(g+j/2)}.
                                                                    \tag{13}
\]
In fact projection to the invariant summand commutes with \(i_!\).
It is characterized on a fibre by pairings with invariants, since
complementary invariants pair perfectly and all other irreducibles
pair trivially with them. Those invariants are the fibre tautological
ring by C, Theorems 35 and 43, so C, Proposition 47 computes precisely
this projection. By [García–Greer–Iribar López, v1, Theorem A and
(4)](https://arxiv.org/pdf/2611.37860), at degree one
\[
 {\rm cl}(P_{g,0})=\frac{g}{6|B_{2g}|}\lambda_{g-1}
                 \qquad(g=2,3,4,5,7).                            \tag{14}
\]
Degree one gives exactly the ordered splitting since a degree-one map
identifies the elliptic curve with a principally polarized factor.
Equivalently the modular form of weight \(2g\) in these cases is a
multiple of the normalized Eisenstein series, with constant term
\((-1)^g\lambda_{g-1}/24\). Thus (13) cancels (1) in these genera.

Here are the precise dimension inputs. Write \(\mathbb V_\lambda\)
for a symplectic coefficient system of weight \(|\lambda|\).
The lowest weight \(k+|\lambda|\) part of
\(H^k(\mathcal A_g,\mathbb V_\lambda)\) has dimension at most that of
\(IH^k(\mathcal A_g^{\rm Sat},\mathbb V_\lambda)\), by
[Peters–Saito, Theorem 3.7, p. 14](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/12952BFFED86B0372F753CF583AA6DD3/S0027763000010503a.pdf/lowest-weights-in-cohomology-of-variations-of-hodge-structure.pdf#page=14).
Use a neat normal level with projective Satake compactification. These
are polarizable summands of tensor powers from a smooth proper family,
with quasi-unipotent monodromy at infinity. Take finite group invariants
in the surjection there. The finite map of compactifications takes the
intersection complex to the middle extension of the direct image on the
open, since finite pushforward is perverse exact and commutes with the
image defining middle extension. Taking invariants recovers the level-one
complex. In using the \(\ell\)-adic tables below only dimensions enter.
Ordinary complex algebraic to étale comparison with constructible
coefficients identifies dimensions also for middle extensions, by
compatibility with the open immersion functors and the stalk and costalk
conditions defining perverse truncation. No comparison of Hodge–Tate
weights is needed.

An irreducible in \(L_s\) has the form
\(\mathbb V_\lambda(-b)\) with \(|\lambda|+2b=2s,\ b\ge0\), by
decomposing tensor powers with symplectic contractions. The projections
are morphisms of variations since the Hodge action factors through
symplectic similitudes. The coefficient in (12) has lowest weight
\(2g-2+2s\). Indeed before Gysin it comes from a morphism
\(\mathbb Q(-s)\to i^*L_s\), and proper Gysin shifts weight by
\(2g-2\). Equivalently use the algebraic multiplication projectors
on the cycle class and the Leray graded mixed Hodge structures as in
[U3](UNIVERSAL_HODGE_PAIRING.md#splitting-and-lifting-the-fibre-degrees).
This weight statement also holds for (1).

Apply [Canning–Petersen–Taïbi, v1, Theorem 2.4 and Tables 2–4](https://arxiv.org/pdf/2601.05888)
at \(k=2g-2\), removing any Tate twist before consulting a table.

* If \(g+s<6\), then \(k+|\lambda|\le 2m\le8\). The tables have no
  contribution in this range for \(\lambda\ne0\). Only (13) remains
  and (14) applies. This proves cohomological vanishing below the
  threshold, also for the small even sums with zero slots.
* For \(s>0,\ g+s=6,8,10\), use \(\lambda=(s,s,0,\ldots,0)\).
  The weights \(k+|\lambda|=10,14,18\) are within the limit 23.
  In [Table 3](https://arxiv.org/pdf/2601.05888) the respective
  rows have parameters \(\Delta_{11}[2]\oplus[2g-3]\),
  \(\Delta_{15}[2]\oplus[2g-3]\), \(\Delta_{19}[2]\oplus[2g-3]\).
  The first term is a single \(\mathbb L^{m}\) in each case.
  Tables 2 and 4 add nothing for these coefficient weights.
  UP1 shows that this upper bound of one is attained in ordinary
  cohomology, by (12) projected to (2).
* At \((7,1)\), \(\bigwedge^2 V=\mathbb Q(-1)\oplus\mathbb V_{1,1}\).
  Equations (13)–(14) remove the first summand from the difference.
  Since \(B_{14}=7/6\), this gives exactly
  \[
    W_{14}H^{12}(\mathcal A_7,\mathbb V_{1,1})
       =\mathbb Q\,{\rm cl}(P_{7,1}-\lambda_6\theta/7)
  \]
  under (7). Here (11) sends this nonzero difference to zero in
  cohomology on \(\mathcal A_7\).

This proves UP3. Vanishing in cohomology alone gives no Chow equality.

## What remains on compact type

Write \(B=\mathcal M_g^{\rm ct}\), \(j:B\to\mathcal A_g\) for Torelli,
and \(a:\mathcal M_{g,2s}^{\rm ct}\to\mathcal X_g^s\) for the disjoint
differences of C, (56)–(58). Denote the class in (7) corresponding to
\({\rm cl}(D_{g,s})\) by \(\delta_{g,s}\).

**Proposition UP4 (Restriction criterion).**
For \(g\ge2,\ s\ge1\),
\[
  a^*{\rm cl}(D_{g,s})\ne0
   \quad\Longleftrightarrow\quad
  j^*\delta_{g,s}\ne0
      \ \text{in }H^{2g-2}(B,j^*L_s).                            \tag{15}
\]
In fact the pair-difference pullback over \(B\) is split injective on
the entire summand of multidegree \((2,\ldots,2)\) of the relative
Jacobian power, in every base degree.

Factor \(a\) through the Jacobian power over \(B\). Here is a left
inverse for its pair-difference step using one auxiliary mark. The invariant vertical
differential on a torus gives a canonical class \(\tau\) in degree one
with values in \(V^\vee\), the identity on fibre homology. In a Betti
frame it is the column of all \(dp,dq\), with the corresponding
homology basis. It descends by constant changes of marking. On the
relative Jacobian power a base class with coefficients in \(j^*L_s\)
is realized by contraction with the vertical exterior products in each
slot. For a decomposable coefficient \(u\wedge v\) use the ordinary
wedge of the two one-forms, so evaluation on two vectors is the
determinant. This construction commutes with base pullback. Rationally
one can also define \(\tau\) as the degree-one fibre eigencomponent of
the identity in Leray. Thus the forward implication is immediate.

Pull a class on the \(2s\)-pointed space back by forgetting an
auxiliary mark \(0\). Multiply in order by the \(2s\) classes
\(\tau_i\) pulled from \(\tau\) by the differences \(p_i-p_0\).
These maps exist over all of compact type by C, (56), and the previous
differences are unchanged by stabilization. Push to
\(B_1=\mathcal M_{g,1}^{\rm ct}\) retaining only mark \(0\), using
the tensor product of the pulled-back local systems. The projection
formula shows that on the indicated summand this operation applies
a flat tensor map
\[
                   L_s\longrightarrow (V^\vee)^{\otimes 2s}
\]
over \(B_1\) to the pulled-back base coefficient. Indeed the vertical
insertion for that summand and the \(2s\) extra classes have total
degree \(4s\), exactly twice the relative dimension. Their pushforward
with the coefficient indices left free belongs to \(H^0\).
So it suffices to compute over a smooth pointed curve \((C,p_0)\).
The fibre there maps properly with degree one to \(C^{2s}\) by
stabilizing the moving marks onto \(C\), with inverse on the locus of
distinct points away from \(p_0\). All differences factor through
this product, so collisions give no correction.

For each pair the resulting map sends \(u\wedge v\), tested against
\(w,z\in H^1(C)\), to
\[
 \int_{C^2}(u_1-u_2)(v_1-v_2)w_1z_2
       =\langle u,w\rangle\langle v,z\rangle
         -\langle v,w\rangle\langle u,z\rangle ,
\]
where the pairing is cup product on \(C\). Here the Abel map induces
the canonical identification on first cohomology, directly from its
period lattice. The map is split by inverse polarization on both
indices followed by half the exterior quotient. Take its tensor power
over all pairs. Finally pullback from \(B\) to \(B_1\) is split by
multiplication by \(\psi_0/(2g-2)\) and proper pushforward, since the
cotangent class has degree \(2g-2\) on a smooth fibre. This proves
(15) with no smoothness assumption on the forgetful fibres at the
boundary.

## Testing the genus-seven restriction on two nonseparating nodes

Set \(X=\overline{\mathcal M}_{7,2}\), \(Y=\overline{\mathcal M}_{6,4}\),
\(Z=\overline{\mathcal M}_{5,6}\), with ordered gluing maps
\[
 Z\xrightarrow{\eta}Y\xrightarrow{\xi}X,\qquad \nu=\xi\eta .
\]
Keep the original labels 1 and 2, let \(\xi\) identify \(x,y\), and
let \(\eta\) identify \(u,v\). Superscript \({\rm ct}\) denotes the
compact-type open. Use ordinary cohomological degrees. Take a symmetric
stable lift \(A\in H^{14}(X)\) of
\(\alpha=a^*{\rm cl}(D_{7,1})={\rm cl}(\Delta_{7,1})\).
For instance, lift the tree expression in [C, Theorem 51, first proof,
(66)–(67)](https://arxiv.org/pdf/2601.04353#page=54) with elliptic
insertion \(\theta_1\) and subtract \(\lambda_6 Q(1,-1)/7\) using
(59), then average over the two labels. The difference is symmetric
by inversion. Take all lifts **before** restriction to a nonseparating
divisor.

**Proposition UP5 (Two-node test).**
In rational cohomology,
\[
 j^*\delta_{7,1}\ne0
 \quad\Longleftrightarrow\quad
 \nu^*A\notin\nu^*\xi_* H^{12}(Y)
 \quad\Longleftrightarrow\quad
 \exists z\in RH^{22}(Z):
 \quad \xi^*\nu_*z=0,\qquad \int_Z z\,\nu^*A\ne0.                 \tag{16}
\]
One may take \(z\) invariant under interchanging the original marks,
swapping either pair of branches and interchanging the two nodes.
Thus the degree-26 test on \(X\) can be taken to be a pushforward
from the locus with **two** specified nodes and connected partial
normalization. This strengthens the
[one-boundary duality test](GENUS_EIGHT_ELLIPTIC_PERIOD.md#modularity-and-the-torelli-question)
for this class. Nonzero restriction of an arbitrary lift alone would
not suffice.

**Inputs.** Use the full cohomology row in
[Canning–Larson–Schmitt (CLS) v2, proof of Lemma 9](https://arxiv.org/pdf/2607.02249)
for restriction from stable curves to compact type. In degree \(k\)
the image is \(W_k H^k\) and the kernel is the nonseparating pushforward
from degree \(k-2\). The ordered double cover has the same image over
\(\mathbb Q\). By [Canning–Larson–Payne (CLP) v3, Theorem 1.5(3)
and §6](https://arxiv.org/pdf/2307.08830), **homology** in degree 14
is tautological. By duality this gives tautological cohomology in
degrees \(26,24,22\) on \(X,Y,Z\) respectively, of dimensions
\(20,19,18\) as stacks. We also need \(H^{12}(Y)=RH^{12}(Y)\).
Here use [Canning–Larson–Payne–Willwacher, Lemma 3.6 and its proof](https://web.ma.utexas.edu/users/sampayne/pdf/ModuliSpacesWithPolynomialPointCounts.pdf#page=13)
at \(2\cdot6+4=16\). In the semi-tautological extension generated
by \(H^{11}(\overline{\mathcal M}_{1,11})\), the operations of CLP
Definition 1.2 preserve degree or raise it by an even number, apart
from adding degrees in products. An even term involving this odd
generator needs at least two copies, hence degree at least 22.

**The two possible losses.** Write \(\lambda_i\) for the corresponding
stable Hodge class, specifying the space when necessary. Then
\[
 \ker(\xi^*:H^{14}(X)\to H^{14}(Y))=\mathbb Q\lambda_7,\qquad
 \ker(\eta^*:H^{14}(Y)\to H^{14}(Z))=\lambda_6 H^2(Y).            \tag{17}
\]
Indeed the duals of these kernels are the compact-type images in
codimensions 13 on \(X\) and 12 on \(Y\), by the preceding exact row
and the projection formula. These are precisely the tautological
groups since the stable sources in the dual degrees are tautological
and all decorated trees lift. Both socles have codimension 13.
The first image is one-dimensional and the second pairs perfectly
with divisors by CLS (3)–(4) and Theorem 4. Those duals are realized
by multiplying lifts of the tests by the top Hodge class, as the
Hodge bundle on a nonseparating normalization has a trivial residue
quotient. This proves (17), including nondegeneracy on the divisor
quotient. We also use that each top Hodge class of positive genus
vanishes on compact type by Torelli and
[Canning–Oprea–Pandharipande, (3)](https://arxiv.org/pdf/2408.08718#page=3).

**Divisors after normalizing once.** Suppose \(\nu^*A=\nu^*\xi_*c\).
Average \(c\) over \(1,2\) and \(x,y\), and set \(R=A-\xi_*c\).
Then \(\xi^*R=\lambda_6 D\) by (17), with \(D\) a divisor invariant
under these same swaps. We show that on compact type \(R\) is
\(\lambda_6\) times a combination of \(\kappa_1,\psi_1+\psi_2\) and
the two-mark rational tail.

Use [Arbarello–Cornalba, Lemmas (1.2)–(1.4) and Theorem (2.2)(a)](https://arxiv.org/pdf/math/9803001)
with logarithmic \(\kappa_1\) and each boundary divisor counted once.
Modulo \(\delta_{\rm irr}\) there is a basis on \(Y^{\rm ct}\) of
\(\kappa_1\), the four cotangent classes and the separating divisors
indexed by unordered stable splits. The same holds for tautological
divisors in genus at least three, by the degree-two exact row. By (1.3),
\[
 \xi^*\delta_{\rm irr}^X=\delta_{\rm irr}^Y-\psi_x-\psi_y+
            \sum_{x\mid y}\delta ,
\]
where the sum runs over the splits separating \(x\) from \(y\).
Since \(\xi^*\lambda_6^X=\lambda_6^Y\), adding a multiple of
\(\lambda_6^X\delta_{\rm irr}^X\) to \(R\) removes the coefficient
of \(\psi_x+\psi_y\) in \(D\). This preserves the compact-type image.
Ignore \(\delta_{\rm irr}^Y\), killed by \(\lambda_6^Y\).

In this normalization every coefficient of a split \(x\mid y\) is zero.
Indeed, write the two genera as \(h,k\), with \(h\ge3\), and name
the flags of that separating edge \(p,q\). Say \(x,p\) lie on the
\(h\)-side and \(y,q\) on the other, interchanging \(x,y\) if needed.
On the product of **stable** moduli spaces for the split, pulling
back \(\xi^*R\) gives the same answer after exchanging \(p,x\)
and \(q,y\) simultaneously. The two maps to \(X\) glue the same
two edges. The Hodge factor is \(\lambda_h\boxtimes\lambda_k\),
with \(\lambda_0=1\). Consequently the divisor pulled back to
the \(h\)-factor is invariant under \(p,x\) on compact type.
To see this, take the component of bidegree \((2h+2,2k)\).
The class \(\lambda_k\) is nonzero on the stable factor by socle
evaluation. Multiplication by \(\lambda_h\) detects compact-type
divisors on the first factor by CLS Theorem 4. This uses the
proper product before passage to compact type.

But the coefficient of \(\psi_x\) there is zero, and that of
\(\psi_p\) is the negative of the coefficient of the selected split.
Indeed its self-intersection gives \(-\psi_p-\psi_q\), the other
cuts give boundary terms, and logarithmic \(\kappa_1\) is additive.
Independence of the two cotangent classes from the other generators
forces the asserted zero. This argument includes a rational component
on the smaller side.

For every remaining cut let \(a\) be the genus on the side without
\(x,y\), carrying \(S\subseteq\{1,2\}\). Denote by \(j_{a,S}\)
the stable separating gluing in \(X\) of genera \(a,7-a\) with the
same distribution of original marks. Then
\[
 \xi^*j_{a,S*}(\lambda_a\boxtimes\lambda_{6-a})
                  =\lambda_6^Y\delta_{a,S}^Y.                    \tag{18}
\]
A separating edge and a nonseparating edge are distinct, with
independent smoothing parameters. On the branch normalizing the
first factor its top Hodge class pulls back to zero. On the branch
normalizing the second the two classes become the top classes of
the two factors. Ordered \(x,y\) specify the branch identification,
and the two separating genera in \(X\) are different. This gives
multiplicity one, including when a normalized factor has genus zero.
For \(a>0\) the displayed lift vanishes on \(X^{\rm ct}\) by
\(\lambda_a=0\) there. For \(a=0\) it is \(\lambda_6^X T\), with
\(T=\delta_{0,\{1,2\}}^X\). The other remaining terms lift by
\(\lambda_6^X\kappa_1,\lambda_6^X(\psi_1+\psi_2)\). Subtracting these
lifts leaves an element of the first kernel in (17), also zero on
compact type.

**Eliminating the remaining three terms.** On \(X^{\rm ct}\) let
\(K\) be the pullback of unmarked \(\kappa_1\), and \(P_i\) the
cotangent class pulled back retaining only mark \(i\).
Then \(\psi_i=P_i+T\) and \(\kappa_1=K+P_1+P_2+T\).
Thus the preceding conclusion reads
\[
             \alpha=\lambda_6\big(lK+b(P_1+P_2)+tT\big).          \tag{19}
\]
There are two independent identities for this particular \(\alpha\).

* On the section placing both marks on a three-pointed rational
  tail the Abel–Jacobi difference is zero. Its pullback of the
  class vanishes by the positive fibre degree in (12), or by
  multiplication by two fixing zero. On the section \(T\) pulls
  back to \(-\psi\) and both \(P_i\) to \(\psi\). Hence
  \(\lambda_6(lK+(2b-t)\psi)=0\) on the one-mark space.
  Forgetting that mark gives \(12(2b-t)\lambda_6=0\).
* Forgetting mark 2 sends \(\alpha\) to zero by
  [D2, (1)](COMPACT_TYPE_DELTA.md) and (14) at \(g=7\).
  The fibre degrees of \(P_2,T\) are \(12,1\), and \(P_1,K\)
  come from downstairs. Thus \((12b+t)\lambda_6=0\).

Pull the first scalar identity back to the one-mark space and
divide by 12. The determinant is 14, so \(b\lambda_6=t\lambda_6=0\)
there. The section identity now kills \(lK\lambda_6\) there as well.
Pulling back gives \(\alpha=0\) without dividing by a Hodge class.
Conversely if \(\alpha=0\), the stable exact row gives \(A=\xi_*c\).
This proves the first equivalence of (16) using UP4.

**The certificate.** Dualize the middle condition of (16) by
Poincaré duality on \(Z\) and \(Y\). The transpose of
\(\nu^*\xi_*\) is \(\xi^*\nu_*\). The full testing group
\(H^{22}(Z)\) is tautological as above. Averaging over the indicated
group preserves the target evaluation and annihilation since \(\nu\)
forgets both nodes and their orders and \(A\) is symmetric. This
proves (16). Changing the lift adds an element of the tested subspace.

For explicit linear algebra take \(C_i\) spanning the symmetric part
of \(\xi_* H^{12}(Y)\) and \(z_j\) spanning the indicated invariants
in \(RH^{22}(Z)\). Form the rational matrix and column
\[
       M_{ji}=\int_Z z_j\,\nu^*C_i,\qquad
       t_j=\int_Z z_j\,\nu^*A.                                  \tag{20}
\]
Nonvanishing is equivalent to \({\rm rank}[M\mid t]>{\rm rank}\,M\).
A sparse rational combination of rows killing every \(C_i\) and
taking value one on \(A\) suffices. Failure on a subset of rows
is inconclusive. The entries use stable intersection numbers with
the excess factor \(-\psi-\psi'\) for each common edge. No assumption
of completeness of 3-spin relations is needed.

For the \(C_i\) take connected stable graphs of genus seven in
codimension seven with two interchangeable legs and at least one
edge on a cycle. Use the gluing pushforward from labelled flags,
averaged over the original legs. Cutting any cycle edge produces a
connected genus-six source for \(\xi\). Conversely \(H^{12}(Y)\)
is tautological, so gluing such sources spans the required space.
We may require every vertex of genus \(h\) to have decoration
degree at most \(\max(0,h-1)\). Indeed a positive-genus decoration
of degree at least \(h\) expands on graphs with more edges by
[CLS Theorem 14](https://arxiv.org/pdf/2607.02249#page=10).
In genus zero positive degrees expand on the boundary by the same
theorem. Refining does not remove all cycles, and at most seven
edges occur. Apply the same local bound to the rows on \(Z\),
where the codimension is eleven. In particular every row can be
taken to have at least seven rational vertices by Theorem 14.

The [column generator](check_genus_seven_boundary.py) enumerates
these \(C_i\) up to graph isomorphism. It grows ordinary trees by
a leaf and then adds edges, including loops. Deletion of a leaf
or a cycle edge proves coverage. For each underlying graph it
assigns legs, stable genera summing to \(7-b_1\), partitions for
the positive \(\kappa\) indices and individual flag and leg powers.
It minimizes over permutations of equal-degree vertices for the
underlying graph, then over its automorphisms for the decoration.
Sorting the decorated ends and the edge list handles loop reversals
and parallel edges. The counts before cohomological relations are

| \(b_1\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Columns | 207241 | 289524 | 154724 | 32915 | 2724 | 81 | 1 |

Run `python3 research/arithmetic/check_genus_seven_boundary.py`
from the root with CPython 3.12.3, standard library only. With
`--emit` each JSON line gives the vertex list and edge list.
A vertex records genus, \(\kappa\) indices and ordinary leg powers
including zeros. An edge records two zero-based vertex indices
each followed by its flag power. These 687,210 columns are a
spanning list. The checker compares all underlying graphs through
four edges with exhaustive edge multisets and tests symmetries of
decorated loops and parallel edges. It computes no intersections.

**Open question (genus-seven Torelli restriction).**
Does (20) have
a rational row combination with the required evaluations? Neither
a witness nor a dependence of the target column has been established.
A witness would imply nonvanishing in cohomology and hence Chow for
every \(\Delta_{7,s}\), \(s\ge1\), by iteration of D2. The starting
case has kernel membership by [C, Theorem 52(i)](https://arxiv.org/pdf/2601.04353#page=57).
For further pairs membership requires a separate argument, as in
[U2](UNIVERSAL_HODGE_PAIRING.md). The cofinite assertion of C,
Conjecture 19, is stronger than this single row.

## Checks and review scope

Run `python3 research/arithmetic/check_universal_elliptic_period.py`
at the repository root with CPython 3.12.3, standard library only.
The [checker](check_universal_elliptic_period.py) imports the degree-14
tensor and matrix utilities from [the N8.1 checker](check_genus_eight_period.py).
It uses rational elimination on \(2m+1\) slopes for fixed rational
charts and actual moving complex fibre normals. In the internal run
all splits with \(g\ge2\) at sums six and eight give \(1/6\) and
\(5/26\) per binary branch respectively, with zero on the lower branch
in genus three. The two base determinants at \((7,0)\) cancel. Corrupt
middle coefficients and replacing the dual by \(v\) are rejected.

These finite controls check arithmetic only. The proofs above give the
uniform branch bounds, closure, arbitrary weights and propagation.
Independent review remains open for the semidirect action, stack
multiplicities, transverse limit at the genus-three endpoints,
coefficient projection, use of the intersection cohomology tables,
the left inverse in (15), the exchange of the two edges after (17)
and the ordered multiplicities in (18). No independent replay, formal verification,
external review or priority claim is made.
