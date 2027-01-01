# Primitive elliptic periods and the Noether–Lefschetz dimension

For the dimension and pure cohomology the shortest proof is the
[direct period on the unmarked space](../../unpublished/primitive-elliptic-periods/main.tex)
(Theorem 2 and Proposition 3). The marked argument below also determines
the primitive coefficient on the universal abelian variety. The two
periods have different exponents.

In genus nine the restriction of the product to the rank-one link
detects the class
\[
 [\mathrm{PR}_{8,1}]-\tfrac18\Theta\,\pi^*[\mathcal A_1\times\mathcal A_7]
 \quad\text{in}\quad H^{14}(\mathcal A_8,\mathbb V_{1,1})
                 \subset H^{16}(\mathcal X_8,\mathbb Q).
\]
Here \(\pi\) forgets the point, \(\Theta\) is rigidified and the point
lies on the complementary sevenfold. The image **modulo**
\(\Theta H^{14}(\mathcal X_8)\) is nonzero. A test from a rational Manin
polynomial has value one. Its series is \(\Delta E_6\).

The change from the [central period](EVEN_GENUS_ELLIPTIC_PERIODS.md)
is to place the large binary block **above a fixed abelian variety**
in the cusp. Both extension directions for each fixed coordinate then
read the same linear factor. The mark contributes one of each factor
and kills the polarization. In weight 18 the resulting Mellin argument
is 15. The central argument 9 would give zero. This change works in
both parities and for every homomorphism degree.

## Statements

Theorem N4 below identifies the entire lowest weight space and the
restriction map from Satake intersection cohomology.

Use ordinary rational cohomology on complex stacks, extending scalars
for the tests. In genus \(g\ge2\) take the conventions of
[García–Greer–Iribar López (GGL), v1, Theorem A and (2)](https://arxiv.org/pdf/2611.37860#page=3).
Write \(Z_{g,d}\) for the pushforward counting **all** homomorphisms
from elliptic curves with pullback polarization of degree \(d>0\),
\(Z_{g,0}=(-1)^g\lambda_{g-1}/24\), and \(\mathrm{NL}_g\) for the span.
For a map \(u:E\to A\) write \(u^\dagger:A\to E\) for its polarized
adjoint. On \(\mathcal X_h\), \(h=g-1\), let \(P_{h,d}\) count these
maps to the base abelian variety together with a point in
\(\ker u^\dagger\), including all components. In particular
\(P_{h,1}=[\mathrm{PR}_{h,1}]\) uses one ordered splitting. Put
\[
 C_{h,d}=P_{h,d}-\frac d h\Theta\,\pi^* Z_{h,d}.
 \tag{1}
\]

**Proposition N1 (Rank-one restriction).**
For \(h=g-1\ge2\) the pullback of \(Z_{g,d}\), \(d>0\), to the
rank-one circle bundle over \(\mathcal X_h\) is the pullback of
\(C_{h,d}\). On the summand
\[
 H^{2h-2}(\mathcal A_h,\mathbb V_{1,1})\subset H^{2h}(\mathcal X_h)
 \tag{2}
\]
containing (1), circle pullback is injective. Hodge polynomials
restrict from the base \(\mathcal A_h\).

**Theorem N2 (Primitive period).**
For \(g\ge5\) and each \(f\in S_{2g}(\mathrm{SL}_2(\mathbb Z))\) there is
a compactly supported test on (2) with
\[
 \mathcal T_f(C_{h,d})=-2\int_0^{i\infty}(T_d f)(z)z^{2g-4}\,dz,
 \qquad d\ge1.                                                \tag{3}
\]
The corresponding test on \(H^{2h}(\mathcal X_h)\) annihilates the
entire theta ideal in that degree. The operator has \(a_1(T_df)=a_d(f)\).
For \(g=9\), a Manin polynomial gives \(1\) on \(C_{8,1}\) and
\(-528\) on \(C_{8,2}\).

**Theorem N3 (Every genus).**
For all \(g\ge2\) the map
\[
 M_{2g}(\mathbb Q)^\vee\longrightarrow\mathrm{NL}_g,\qquad
 a_d\longmapsto Z_{g,d}
\]
is an isomorphism. Its dimension is
\(1+\lfloor g/6\rfloor-\mathbf{1}_{g\equiv1\bmod6}\).
With \(s=\dim S_{2g}\), the classes \(Z_{g,0},\ldots,Z_{g,s}\)
form a basis. For \(g\ge5\) the rank-one primitive coefficients span
a copy of \(S_{2g}(\mathbb Q)^\vee\), and the positive indices of the
basis are independent modulo Hodge polynomials. This gives the dimension
assertion of [GGL, Conjecture 2](https://arxiv.org/pdf/2611.37860#page=3).

The [universal construction, UP1–UP2](UNIVERSAL_ELLIPTIC_PERIODS.md)
at \((8,1)\) detects the unmarked class after forgetting the point.
Its direct middle coefficient cancels, leaving the primitive question.
[Canning–Petersen–Taïbi, Theorem 2.4 and Table 3](https://arxiv.org/pdf/2601.05888#page=13)
give the \(\Delta_{17}[2]\) rows with first Tate term \(\mathbb L^8\)
for \((8,(1,1))\) and \((9,0)\), in degrees 14 and 16. These are
intersection cohomology contributions. The calculation below proves
survival in ordinary cohomology directly.
[Yao, §§3–4](https://arxiv.org/pdf/2611.37619) caps the image of a
cycle times a truncated modular curve in an orthogonal quotient to
prove modularity. Here the homological test is constructed inside a
symplectic parabolic quotient. We use GGL's cohomological modularity
for the upper bound. No assumption on Hecke orbits or central values
is needed.

## Direct proof of independence

In the notation of (8)–(14) below, take the base genus to be \(g\)
itself, \(r=g-2\ge2\), and omit the fibre homology factor
\(D_v\wedge V_v\). The vertical wedge has degree \(2g-3\) and
polynomial degree \(2g-2\). The changes of marking act on the complex
torus by constant linear maps, so the Hodge bundle of the family is
flat. This kills the Hodge polynomials directly. For compact support
subtract the differential of a cutoff times the primitive of the
cusp differential vanishing at infinity, extended equivariantly.
The geodesic integrals stay unchanged.

The normal determinant alone gives
\(-(\ell_pv)(n^tv)^{2g-3}\) after removing the height and transverse
density. Pair in the order \(\omega_f\wedge\beta\) to cancel the sign.
The two lattice densities remain one and the adjugate substitution
gives
\[
  \mathcal P_f(Z_{g,d})=\int_0^{i\infty}(T_df)(z)z^{2g-3}\,dz .
\]
See the [complete construction and proof](../../unpublished/primitive-elliptic-periods/paper.pdf),
§§3–4. This holds for \(g\ge4\), \(d>0\), \(f\in S_{2g}\).
A relation modulo Hodge polynomials makes the period vanish on the
image of the same linear combination of Hecke operators. A nonzero
image contains a common eigenform by commutativity. Its Euler product
at \(2g-2>g+1\) is absolutely convergent and nonzero. Thus the
operator vanishes. Taking first coefficients proves independence for
\(1\le d\le s\) by the triangular basis in N3. For \(g<4\) this is
empty. This route to the lower bound in N4 needs neither N1 nor
cohomological modularity.

## The link and its two branches

In marked coordinates let \(T\in\mathfrak H_h\), \(z=x+Ty\) and
\[
 \Omega=\begin{pmatrix}T&z\\ z^t&w\end{pmatrix},\qquad
 w=t+y^tTy+iR,\qquad R>0 .
\]
Keep a generator of the last real isotropic line. The integral
translations of \((x,y,t)\) act on the left by the law
\[
 (x,y,t)(x',y',t')=(x+x',y+y',t+t'+2y^tx').
\]
They come from lower triangular congruence with last row \((y^t,1)\)
and real symmetric translation with off-block \(x\) and last entry
\(t\). The block \(\mathrm{Sp}_{2h}(\mathbb Z)\) acts by the usual
Betti change on \((x,y)\), fixing \(t-x^ty\) and \(R\). Indeed conjugate
the translations by the block action, or substitute
\(T'=(AT+B)(CT+D)^{-1}\), \(z'=(CT+D)^{-t}z\),
\(w'=w-z^t(CT+D)^{-1}Cz\). Thus for fixed \(R\) this quotient gives
a circle bundle \(b:L\to\mathcal X_h\) and a map \(j_R:L\to\mathcal A_g\).
Changing \(R\) is a homotopy. The generator convention works on the
double cover of the Kummer boundary and requires no division by two
in a pullback.

The connection \(dt-2y^tdx=d(t-x^ty)+x^tdy-y^tdx\) has curvature
\(2\sum dx_i\wedge dy_i\). The symplectic form here represents the
rigidified polarization. Indeed the Betti torus is flat, and translation
invariant vertical forms compute its cohomology over the base by the
torus quasi-isomorphism on contractible charts and fine resolutions.
Multiplication by \(n\ge2\) acts by \(n^j\) in fibre degree \(j\),
so this grading is rational, also obtained by splitting Leray into
distinct eigenvalues. The symmetric rigidified class has eigenvalue
\(n^2\) by the theorem of the cube and has the displayed fibre class.
The normal line has class \(-2\Theta\) in the convention of
[Erdenberger–Grushevsky–Hulek, (8)](https://arxiv.org/pdf/0707.1274#page=5).
Either circle orientation gives
\[
 \ker\big(b^*:H^{2h}(\mathcal X_h)\longrightarrow H^{2h}(L)\big)
 =\Theta H^{2h-2}(\mathcal X_h) .                               \tag{4}
\]
This follows from the circle Gysin sequence. In fibre degree two the
ideal is precisely the polarization line with base coefficients. In fact
for \(V=R^1\pi_*\mathbb Q\) one has
\(\bigwedge^2 V=\mathbb Q\Theta\oplus\mathbb V_{1,1}\), with the
second summand the kernel of symplectic contraction. Restriction of
the Hodge bundle has the genus-\(h\) bundle as a subbundle and trivial
quotient. The change on differential coefficients is upper triangular,
with diagonal \(CT+D,1\) for the block action and \(I_h,1\) for the
translations.

On a marked abelian variety an elliptic map up to source isomorphism
is a rank-two sublattice on a complex line. The line modulo that
sublattice recovers the source, also for a nonsaturated sublattice.
Automorphisms over the marked target are trivial since their difference
from the identity maps into a finite kernel. Each label occurs once.
For a fixed label the condition is smooth of complex codimension
one less than the target genus. A real symplectic change making the
plane the first symplectic plane gives the off-block equations.
The branches are locally finite at fixed degree. On compact charts
the polarization metric is uniformly equivalent to the Euclidean
metric, and the area bounds the integral exterior product of a basis,
giving finitely many planes and indices. We may therefore compute
Gysin classes by adding the marked branches, using neat level and
transfer if needed.

Write a lattice vector as \((a,a_0;b',b_0)\), meaning
\((a,a_0)+\Omega(b',b_0)\). For any period matrix \(X+iY\) the squared
norm of a period with real and imaginary labels \(A,B\) is
\[
 (A+XB)^tY^{-1}(A+XB)+B^tYB.                                  \tag{5}
\]
On a complex line metric area is polarization area. Work over compact
lifts in \(T,x,y,t\). If the last imaginary coordinate on the elliptic
lattice has image \(\ell\mathbb Z\), \(\ell>0\), choose a generator
\(e\) of its kernel and a second basis vector with last coordinate
\(\ell\). By (5) any real multiple of \(e\) added to the latter leaves
norm at least \(\ell\sqrt R\). Hence \(d\ge\|e\|\ell\sqrt R\). The norm
of \(e\) dominates the norm of its projected period \(a+Tb'\), by block
inversion in (5). For large \(R\) the projection must be zero. Thus
\(e\) is \(m>0\) times the last real generator, \(m\ell=d\), and the
other period must satisfy \(a+Tb'+\ell z=0\). Its last real label is
arbitrary modulo \(m\). This gives \(m\) copies of the \(\ell\)-torsion
locus for each factorization.

If the last imaginary coordinate vanishes identically, projection
identifies the lattice with that of a degree-\(d\) map \(u:E\to A_T\).
Indeed the projection on the complex line is nonzero since otherwise
the periods would be entirely real, and the pairing is unchanged.
The last coordinate of a lift differs from \(y^t(a+Tb')\) by the real
number \(a_0+x^tb'-y^ta\). A complex-linear map from a complex line
with real values is zero. Consequently the lift exists uniquely
exactly when \(y^ta-x^tb'\) is integral on the projected lattice.
This is the condition \(u^\dagger z=0\), by adjunction for the
alternating forms. Its complex equation is regular since the adjoint
is surjective. More explicitly, on the projected branch the two
periods have ratio \(\tau_E\) in the upper half-plane. The last
coordinate of the second period must be \(\tau_E\) times that of
the first. On the two real discrepancies this equation has real
rank two. Together with the projected equations this gives
multiplicity one, with complex orientation.

In both cases the equations are independent of \(w\), and restricting
to fixed height is transverse. It follows that
\[
 j_R^* Z_{g,d}=b^*\left(P_{h,d}+\sum_{m\ell=d}m[\mathcal X_h[\ell]]\right).
 \tag{6}
\]
The height bound need only hold near the support of each compact
homology test. One can raise the height there, pull back Thom forms
of the transverse branches, and use homotopy invariance. This proves
the equality on the whole link.

Each torsion locus is of pure top fibre degree. For the zero section
this follows from \([n]_*[0]=[0]\), since pushforward in fibre degree
\(j\) acts by \(n^{2h-j}\), and then one pulls back by \([\ell]\).
Thus its class is \(\ell^{2h}\Theta^h/h!\).
Over the elliptic map space the kernel divisor has class
\((u^\dagger)^*[\mathbf0_E]\) of pure fibre degree two by the same
argument. Base Gysin commutes with the fibre grading, seen either
by the multiplication action or by a base Thom form. If \(e_1,e_2\)
are the images of a positive symplectic basis of the source then the
coefficient is
\[
 \kappa_u(t_1,t_2)=
 \det\begin{pmatrix}
 \langle t_1,e_2\rangle & \langle t_2,e_2\rangle\\
 \langle e_1,t_1\rangle & \langle e_1,t_2\rangle
 \end{pmatrix},\qquad
 \langle (a,b),(a',b')\rangle=a^tb'-b^ta'.                       \tag{7}
\]
There is no division by \(d\), since the map to the elliptic torus is
the adjoint. Contraction of (7) gives \(\langle e_1,e_2\rangle=d\),
while contraction of \(\Theta\) gives \(h\). This proves (1), (2)
and N1 by (4) and (6).

## A compact current on the rank-two parabolic

From now on \(h=g-1\ge4\), \(r=h-2\ge2\), \(N=2g-2=2r+4\).
Take \(T\in\mathfrak H_r\) with no elliptic subvariety. Such matrices
exist. Each rational symplectic two-plane cuts out a proper analytic
locus of compatible complex structures, given after a symplectic change
by vanishing of the first off-block. The countable union of these proper loci has
measure zero.
For \(z=u_0+iv_0\in\mathfrak H\), let
\[
 Q_z=v_0^{-1}\begin{pmatrix}|z|^2&u_0\\u_0&1\end{pmatrix},
 \quad h_B=\begin{pmatrix}I_2&B\\0&I_r\end{pmatrix},
 \quad S_0=\begin{pmatrix}X&P\\P^t&0\end{pmatrix}.
\]
Here \(B,P\) are real \(2\times r\) matrices and \(X\) is real symmetric
of size two. Use the family with height \(H>0\)
\[
 \Phi_H(z,B,P,X)=S_0+h_B\operatorname{diag}(iH Q_z,T)h_B^t
 =\begin{pmatrix}X+iH Q_z+BTB^t&P+BT\\P^t+TB^t&T\end{pmatrix}.
 \tag{8}
\]
The real group \(U\) acting by this congruence and translation has law
\[
 (B,P,X)(B',P',X')=(B+B',P+P',X+X'+BP'^t+P'B^t).
\]
Its integral left quotient \(D=U(\mathbb Z)\backslash U\) is compact.
Unit cubes, reducing \(B,P\) first and then the three entries of \(X\),
give Haar probability \(d\mu\). Both translations are triangular with
Jacobian one. The action on Betti homology is
\[
 \rho(B,P,X)(a,b)=(h_Ba-S_0h_B^{-t}b,h_B^{-t}b).                 \tag{9}
\]
It is symplectic and follows by writing the new period as \(h_B\) times
the old one. Integral group elements give changes of marking.

Let \(\Gamma=\mathrm{SL}_2(\mathbb Z)\) act on \(z\) and on the
group by \((B,P,X)\mapsto(\gamma B,\gamma P,\gamma X\gamma^t)\).
This is a lattice and measure preserving automorphism. Since
\(Q_{\gamma z}=\gamma Q_z\gamma^t\), (8) transforms by congruence
with \(k=\operatorname{diag}(\gamma,I_r)\), acting on Betti pairs by
\((k,k^{-t})\).

For a two-column \(v\) put \(\ell_v=(-v_2,v_1)\), \(w=\ell_v^t\).
Extend \(v,w\) by lower zeros in \(h\) dimensions. Use the following
left-invariant fields, specified at the identity, with \(e_j'\) the
lower coordinate vectors,
\[
 A:\delta X=vv^t,\qquad P_j:\delta P=v(e_j')^t,\qquad
 B_j:\delta B=v(e_j')^t .
\]
Define a field with coefficients in fibre homology at \(n_0=(B,P,X)\)
by
\[
 \begin{split}
 D_v&=\rho(n_0)(0,w),\qquad V_v=\rho(n_0)(v,0),\\
 W(v^N)&=\left(A\wedge\bigwedge_{j=1}^r(P_j\wedge B_j)\right)
                      \otimes(D_v\wedge V_v).                   \tag{10}
 \end{split}
\]
In particular the imaginary label of \(D_v\) is
\((w,-B^tw)\) in block notation, and its real label is \(-S_0\)
times that column. The pairing \(\Theta(D_v,V_v)\) is zero since
\(w^tv=0\). The field has exterior degree \(1+2r=2h-3\) on the
parameter group. Polynomial degree \(N\) defines it linearly on
\(V_N=\operatorname{Sym}^N\mathbb C^2\), writing
\(v^N=(v_1x+v_2y)^N\). Equivariance follows from (9) and
\(\ell_{\gamma v}=\ell_v\gamma^{-1}\).

Here is the compact modular-symbol input, with the normalization of
[E1, (2)–(4)](EVEN_GENUS_ELLIPTIC_PERIODS.md). Choose \(F\in V_N\)
satisfying
\[
 SF=-F,\qquad (1+U_0+U_0^2)F=0,\quad
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 U_0=\begin{pmatrix}1&-1\\1&0\end{pmatrix}.                    \tag{11}
\]
There is a smooth affine-equivariant \(\Psi:\mathfrak H\to V_N\)
constant high in every translated cusp, with
\(\Psi(\gamma\infty)-\Psi(\gamma0)=\gamma F\).
In fact the translation parts \(-F,U_0F\) on \(S,U_0\) satisfy
the order two and three relations of \(\mathrm{PSL}_2(\mathbb Z)\)
by (11). The translation part on \(U_0S\) is zero, so prescribe
zero high at infinity and transport on disjoint horoballs. Extend
by local averaging at finite stabilizers and affine partition of
unity on the quotient. Then \(\omega=d\Psi\) transforms linearly,
is closed and compactly supported modulo \(\Gamma\).

For a degree \(2h-2\) form \(\alpha\) on \(\mathcal A_h\) with
coefficients in \(\bigwedge^2 V\), put
\[
 \beta_\alpha(\xi)(F')=\int_D
       (\Phi_H^*\alpha)(\xi\wedge W(F'))\,d\mu,\qquad
 \mathcal T_F(\alpha)=2\int_{\Gamma\backslash\mathfrak H}
                      \langle\beta_\alpha\wedge\omega\rangle .   \tag{12}
\]
Contract the coefficient on the last tensor factor of (10). Use
the complex orientation and one ordinary fundamental domain, or a
torsion-free level divided by its index in the effective group.
The scalar integrand descends by equivariance, including the
measure-preserving change on \(D\) for the central sign.

Integration in (12), horizontal arguments first, commutes with the
flat differential. For a pure power the only nonzero brackets of
the displayed fields are \([P_i,B_j]=-2\delta_{ij}A\), whose insertion
repeats \(A\). The coefficients \(D_v,V_v\) are parallel along every
displayed field. At the identity the translation matrices kill \(w\),
the shear kills \(v\) and its transpose kills \(w\). Use (9) and
left translation elsewhere. There is no \(z\) or \(H\) dependence in
these Betti coefficients. Thus the remaining vertical derivatives
integrate to zero by right invariance of Haar. Real pure powers span
after complexification. Stokes with \(\omega\) proves closure and
the same calculation with \(H\) as an extra variable proves height
independence on closed classes. The support on the parameter quotient
is compact. Equivalently, contract vertical volume against (10) and
pair with \(\omega\) to obtain the smooth complementary form there.
Pushing the resulting current forward gives the compact test.

First projecting to fibre degree two extends (12) to the cohomology
of \(\mathcal X_h\). It factors through (2) by isotropy, so (4) makes
it well defined on the image of \(b^*\). Extend linearly to the
cohomology of \(L\) in this degree and precompose with \(j_R^*\).
This gives a test on \(\mathcal A_g\), represented by compactly
supported complementary cohomology by duality. Its values on the
\(Z_{g,d}\) and Hodge polynomials are independent of the extension.

## Elliptic lattices and the signed wall

Fix \(d>0\). Raise \(H\) on compact lifts of the support of \(\omega\)
with a small buffer. For the imaginary label \((n,b')\) in (8) the
imaginary part of the metric in (5) contributes
\[
 H n^t Q_z n+(b'+B^tn)^t\operatorname{Im}(T)(b'+B^tn).
\]
In particular it dominates \(cH\|n\|^2\) for a uniform \(c>0\).
The \(n\)-projection of a degree-\(d\) lattice has rank at most one.
Indeed two independent integral images have exterior norm at least one,
forcing area at least \(cH\). Rank zero would project the complex line
to the fixed \(T\)-block with both periods in its lattice. A nonzero
projection would give an elliptic subvariety, while zero projection
would make both periods real since then \(a+Tb'=0\) forces \(a=b'=0\).

In rank one choose the kernel generator and a complementary period
with upper imaginary label \(n\ne0\). As in (5) the kernel generator
has norm at most \(d/\sqrt{cH}\). For a period in the kernel with
lower labels \(a,b'\) the squared norm is at least
\[
 (a+\operatorname{Re}(T)b')^t\operatorname{Im}(T)^{-1}
 (a+\operatorname{Re}(T)b')+(b')^t\operatorname{Im}(T)b'
\]
by block inversion. Its lower labels therefore vanish for large \(H\).
In top and bottom blocks the two homology vectors are now
\[
 e_1=(p,0\,;\,0,0),\qquad e_2=(q,a\,;\,n,b'),\qquad p^tn=d .
\]
All labels are integral. The choices left are simultaneous sign
and \(q\bmod\mathbb Zp\). In particular one may not replace \(p\)
by a primitive ambient vector.

Let \(s_1,s_2\) be the upper and lower parts of the complex period
of \(e_2\). The normal equations are \(\ell_p s_1=0,\ s_2=0\),
eliminating the source modulus along \(p\). On the full Siegel space
these are regular holomorphic equations since symmetric variations
send the nonzero imaginary label onto arbitrary columns. Subtract
\(\ell_p B s_2\) from the first normal. At a zero this is a complex
triangular row change of determinant one on the differential. We get
\[
 \begin{split}
 \ell_p(s_1-Bs_2)&=\ell_p(q+Xn+Pb'-B(a+P^tn))+iH A_M(z),\\
 s_2&=a+P^tn+T(b'+B^tn),\\
 M&=(p,(-n_2,n_1)^t),\quad A_M(z)=\ell_p Q_z n,\quad\det M=d .
 \end{split}                                                    \tag{13}
\]
Conversely these equations give a lattice on a complex line with
the required orientation because \(p^tn>0\). At the wall \(Q_z n\)
is a positive multiple of \(p\). Hence
\((p^tQ_z^{-1}p)(n^tQ_z n)=d^2\), bounding both integral vectors
uniformly on the compact lifts. Then (13) bounds \(a,b'\) and \(q\)
after reducing the real multiplier of \(p\) modulo one.

The wall is oriented from \(M0\) to \(M\infty\), since
\[
 Q_{M\zeta}=M Q_\zeta M^t/d,\qquad
 A_M(M\zeta)=d\,\operatorname{Re}\zeta/\operatorname{Im}\zeta .
\]
Thus increasing \(A_M\) followed by that tangent gives the complex
orientation. The real first equation is transverse in \(X\) and
the lower equations are transverse in \(P,B\). For the latter replace
the pairs of real and imaginary rows by the pairs
\(a_j+(P^tn)_j,\ b'_j+(B^tn)_j\). The positive determinant
\(\det\operatorname{Im} T\) cancels the inverse density change.

Evaluate the ordered real, imaginary normal volume on
\(\xi,A,P_1,B_1,\ldots,P_r,B_r\). Only \(\xi\) contributes to
the first imaginary row, by \(H\,dA_M(\xi)\). The real first
row on \(A\) is \((\ell_p v)(n^tv)\). The lower paired block
on the remaining columns is \((n^tv) I_{2r}\). Left translation
of \(P_j\) also changes \(X\) by
\(Be_j'v^t+v(e_j')^tB^t\), affecting only the unused entries in
the first real row. With the row replacement just made the result is
\[
 -H\,dA_M(\xi)(\ell_p v)(n^tv)^{2r+1}.
\]
In (7), \(V_v\) has real label \((v,0)\) and zero imaginary label,
and \(D_v\) has upper imaginary label \(w\). The coefficient
determinant is
\[
 \det\begin{pmatrix} *&n^tv\\p^tw&0\end{pmatrix}
       =(\ell_p v)(n^tv).
\]
Thus both the sign and the imbalance in the exponents are fixed.
The factor \(H\) cancels against the delta density of \(H A_M\).

For clarity the delta calculation pairs a transverse pullback with
a smooth compactly supported form from (12). One can shrink smooth
Thom representatives on the labelled branches. Straightening (13)
near a zero and rescaling the normal variables leaves the normal
volume times the delta density of the equations, with flat coefficient
(7). Terms with fewer normal differentials vanish in the limit.
Local partitions on the immersion suffice, so even coincident images
are summed without multiplying singular currents.

For fixed \(p,n\), integrate the remaining deltas over \(D\).

* Put \(e=\gcd(p_1,p_2)>0\). The map
  \(\mathbb Z^2/\mathbb Zp\to e\mathbb Z\) given by \(\ell_p\)
  has fibres of size \(e\). At fixed \(P,B,a,b'\), the map
  \(X\mapsto\ell_p X n\bmod e\mathbb Z\) from the symmetric
  translation torus is onto by its nonzero differential. It sends
  probability Haar to probability Haar. The sum over \(q\) in the
  real first equation therefore integrates to \(e/e=1\).
* After that integral, sum over all \(a,b'\). Both \(P\mapsto P^tn\)
  and \(B\mapsto B^tn\) are onto on the respective tori. Each periodic
  delta has integral one, regardless of the content of \(n\).
  The cube computation is valid across faces. An integral left
  translation \((B_0,P_0,X_0)\) replaces \(a,b'\) by
  \(a-P_0^tn,b'-B_0^tn\) and \(q\) by
  \(q+B_0a-X_0n-P_0(b'-B_0^tn)\) modulo \(\mathbb Zp\), by (9).

These Haar statements can also be applied to smooth periodic approximate
identities of unit mass. The full term in \(\beta\) is therefore
\[
 -L_M\,\delta(A_M)dA_M,\qquad
 L_M(v^N)=(\ell_p v)^2(n^tv)^{2g-4}.                            \tag{14}
\]
For \(g=9\) the two powers are 2 and 14. In the central period both
would be 8, forcing cancellation by (11).

## Unfolding and the genus-nine witness

Let \(\mathcal M_d\) denote all integral matrices of determinant \(d\).
The pairs in (13) correspond to \(\mathcal M_d/\{\pm1\}\).
The effective modular group acts freely on these labels since \(M\)
is invertible, even at a point with stabilizer or when two walls
coincide. We have \(A_{\gamma M}(\gamma z)=A_M(z)\) and
\(L_{\gamma M}(\gamma F')=L_M(F')\). In (12) one may insert a
compactly supported cutoff upstairs whose translates sum to one on
the support modulo the group. Changing variables for each label and
summing the cutoffs reduces the integral on each orbit to the
oriented line integral of \(\omega\) on its representative. The local
finiteness proved above permits this unfolding, and the two ends lie
in rational cusps. Thus
\[
 \mathcal T_F(C_{h,d})=-2
 \sum_{M\in\Gamma\backslash\mathcal M_d}
 L_M\big(\Psi(M\infty)-\Psi(M0)\big).                           \tag{15}
\]
The representatives by row reduction are
\(M=\left(\begin{smallmatrix}a&b\\0&c\end{smallmatrix}\right)\)
with \(ac=d,\ a,c>0,\ 0\le b<c\). Scalar matrices remain in the
sum. The factor two is our normalization in (12). In particular
a rational \(F\) gives rational values on the entire span of the
\(C_{h,d}\), by the integral edge description in (11).

For \(d=1\) the value is
\(-2[x^{N-2}y^2]F/\binom N2\). In genus nine write
\(t_j=x^{16-j}y^j\) and take
\[
 F_9=-\tfrac{15}{2}\big(8(t_2-t_{14})-25(t_4-t_{12})
                                      +26(t_6-t_{10})\big).
\]
Substitution gives (11) and the value \(1\), proving primitive
survival already without modularity. For degree two the diagonal
representatives contribute \(2^{14}+2^2\) together. The remaining
matrix has \(a=b=1,c=2\). Its cusp difference is \(F_9-\gamma F_9\)
for \(\gamma=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)\)
by splitting at zero. Since \(\operatorname{adj}(M)\) has rows
\(n^t,\ell_p\), apply the degree-one coefficient rule to
\(\operatorname{adj}(M)(F_9-\gamma F_9)\) in the column representation.
This contributes \(-16916\), giving \(-528\).

For (3) set
\[
 \nu=f(z)(zx+y)^N dz,\qquad F_f=\int_0^{i\infty}\nu .
\]
This closed differential satisfies \(\gamma^*\nu=\gamma\nu\) by
weight \(N+2\). Exponential decay in cusp coordinates dominates
all polynomial factors, giving convergent integrals between rational
cusps. Path reversal by \(S\) and the triangle with vertices
\(0,\infty,1\) cycled by \(U_0\) give (11). The cusp differences
of \(\Psi\) for \(F_f\) agree with these integrals along every
unimodular edge and hence between all rational cusps by continued
fractions. Only the differences are replaced in (15). The test in
(12) remains compact.

For \(M\) with bottom row \((C,D_0)\), substitute \(z=M\zeta\).
The column \((z,1)^t=M(\zeta,1)^t/(C\zeta+D_0)\) and the two
rows of the adjugate give
\[
 M^*(L_M(\nu))=
 \frac{d^{N+1}}{(C\zeta+D_0)^{N+2}} f(M\zeta)\zeta^{N-2}\,d\zeta .
\]
The sum is exactly (3) for \(\mathcal T_f=\mathcal T_{F_f}\).
Indeed with \(k=N+2\) the operator is
\(T_df=d^{k-1}\sum_{ac=d} c^{-k}\sum_{0\le b<c}f((az+b)/c)\).
It preserves cusp forms by right permutation of cosets and the
expansion at infinity. Summing roots of unity gives
\[
 a_j(T_df)=\sum_{b\mid(d,j)} b^{k-1}a_{dj/b^2}(f).               \tag{16}
\]
This proves N2.

## The full rank argument

Here is a way to use every cusp form without a nonvanishing hypothesis.
Let \(k=2g\), \(\sigma=2g-3\) and \(g\ge5\).
For a cusp form \(f\), boundedness of
\((\operatorname{Im} z)^{k/2}|f(z)|\) and Fourier inversion at
height \(1/n\) give \(a_n(f)=O_f(n^g)\). Thus \(\sigma>g+1\)
is in the range of absolute convergence. The operator
\[
 \mathcal D=\sum_{n\ge1} n^{-\sigma}T_n
\]
on \(S_k\) is invertible. To see norm convergence, use finitely many
Fourier coefficients defining a norm on this finite dimensional
space and apply (16) with each fixed \(j\) on a basis. This gives
\(\|T_n\|=O(n^g)\). Formula (16) gives \(T_bT_c=T_{bc}\) for
coprime indices by separating the divisors, and
\(T_pT_{p^j}=T_{p^{j+1}}+p^{k-1}T_{p^{j-1}}\) for \(j\ge1\)
by separating off the divisors containing \(p\). Hence the operators
commute and
\[
 \mathcal D^{-1}=\prod_p(I-p^{-\sigma}T_p+p^{k-1-2\sigma}I).
\]
Indeed each local factor inverts the corresponding absolutely
convergent prime-power sum by the recurrence. The inverse products
converge in norm since both error series are summable, and the products
of the prime-power sums converge to \(\mathcal D\) by absolute
convergence. Equivalently on each normalized eigenform the scalar
is \(L(f,2g-3)\ne0\).

Termwise Mellin integration in (3) is now justified since even the sum
of the absolute integrals is finite. We obtain
\[
 \mathcal T_f(C_{h,d})=
 -2\,i^\sigma\frac{\Gamma(\sigma)}{(2\pi)^\sigma}
                   a_d(\mathcal D f).                          \tag{17}
\]
Here \(a_n(T_df)=a_d(T_nf)\) by (16). In particular these series
exhaust \(S_{2g}\).

By [GGL, v1, §3, (25) and the proof of Theorem A](https://arxiv.org/pdf/2611.37860#page=16)
the full series of \(Z_{g,d}\) is modular in ordinary cohomology with
the specified constant. In its restriction to \(L\) all coefficients
are in the image of \(b^*\) by N1. On this image project any preimage
to (2), well defined by (4). The result is a cusp series with
coefficients \(C_{h,d}\), since the Hodge term has fibre degree zero.
Consequently \(a_d|_{S_{2g}}\mapsto C_{h,d}\) is well defined and
surjective onto their span. Equation (17) proves injectivity over
\(\mathbb C\), hence over \(\mathbb Q\). The same projection kills
all Hodge polynomials. In particular any relation on \(Z_{g,d}\)
modulo Hodge polynomials has coefficient functional in the annihilator
of the cusp space, namely \(\mathbb Q a_0\).

Finally \(\lambda_{g-1}\ne0\) in ordinary cohomology for every \(g\ge2\).
Use the compact-support argument of
[E2, The dimension argument](EVEN_GENUS_ELLIPTIC_PERIODS.md#the-dimension-argument).
By [Canning–Molcho–Oprea–Pandharipande, Theorem 3 and §3.2](https://arxiv.org/pdf/2401.15768)
on a smooth proper toroidal compactification the top class \(\lambda_g\)
vanishes on the boundary and
\(\int\lambda_1\cdots\lambda_g=\prod_{j=1}^g \frac{|B_{2j}|}{4j}\ne0\).
For the restriction to the union one may use normal crossings on neat
level. The kernel of restriction to the components in degree \(2g\)
has weights at most \(2g-1\) by the resolution by multiple intersections,
so receives zero from the pure degree \(2g\) of the compactification.
Lift \(\lambda_g\) to compact supports and pair with
\(\lambda_1\cdots\lambda_{g-1}\) on the open. This gives the displayed
nonzero integral. Thus the coefficient map is injective also on
\(\mathbb Q a_0\). For \(2\le g\le4\) the cusp space vanishes, and
modularity and this last argument alone suffice.

For the basis assertion write \(k=12m+r_0\) with
\(r_0\in\{0,4,6,8,10,14\}\), \(m\ge0\). Use
\(G_{r_0}=1,E_4,E_6,E_4^2,E_4E_6,E_4^2E_6\), respectively.
The forms \(\Delta^j E_4^{3(m-j)}G_{r_0}\) for \(0\le j\le m\)
start at \(q^j\) with coefficient one. The valence formula bounds
order at infinity by \(m\). For \(r_0=14\) use the forced zeros at
\(i\) and \(e^{2\pi i/3}\) by their stabilizers, costing at least
\(1/2+1/3\). Thus \(s=m\) and the first \(s+1\) coefficient
functionals are a basis, with the positive ones a basis on cusp forms.
This proves N3 and identifies the normalized genus-nine series
as \(\Delta E_6\).

## Pure cohomology in degree 2g−2

**Theorem N4 (Pure cohomology).**
Put \(k=2g-2\), \(g\ge2\), and
\(s=\dim S_{2g}\). Restriction induces an isomorphism
\[
 IH^k(\mathcal A_g^{\rm Sat},\mathbb Q)
 \xrightarrow{\sim} W_k H^k(\mathcal A_g,\mathbb Q)
 = RH^k(\mathcal A_g)\oplus\bigoplus_{d=1}^s\mathbb Q Z_{g,d}.
 \tag{18}
\]
Here \(RH\) denotes the Hodge Chern subring. The dimension is the number
of partitions of \(g-1\) into distinct parts plus \(s\), and the Hodge
type is \((g-1,g-1)\). Also \(IH^{2g-1}=0\) for \(g\ge6\).
This gives the pure-generation conclusion of
[GGL, p. 3 and Remark 4.2](https://arxiv.org/pdf/2611.37860#page=3).
GGL already state the bound on the quotient. We detail the uniform
argument because a parity assertion in the older literature differs.

By [Giansiracusa–Kupers–Tshishiku, Theorem 13](https://arxiv.org/pdf/1907.07782v2#page=8)
the square-free monomials in \(\lambda_1,\ldots,\lambda_{g-1}\) form
a rational cohomology basis of \(RH\). Equation (17) and the Fourier
basis in N3 give independence modulo \(RH\) for the indicated positive
indices, without using modularity of the cycle series. For \(g<5\)
there are no such indices. Algebraic classes have weight \(k\) here.
Restriction from projective Satake surjects onto this lowest weight
by [Durfee, Lemma 2(2)](https://arxiv.org/pdf/alg-geom/9302004v1#page=3).
Indeed the next term of the boundary costalk sequence has weights
at least \(k+1\), and the open coarse space is a rational homology
manifold by its finite complex quotient charts. Rational cohomology
agrees with that of the stack.

For the other inequality use the level-one Betti formula of
[Canning–Petersen–Taïbi (CPT), §7, Theorem 7.1](https://arxiv.org/pdf/2601.05888v1#page=29)
with trivial coefficients, including the graded Zucker isomorphism.
This imports the endoscopic classification for the split symplectic
group. For the weighted fundamental lemma caveat on CPT p. 5 we use
[Halleck-Dubé, Theorems 1.1 and 1.4 and §1.14](https://arxiv.org/pdf/2611.26750v1#page=15).
That preprint supplies the standard and nonstandard results in good
characteristic and explains why excluding finitely many places suffices.

Write \(D=g(g+1)/2\). By [Taïbi in Hulek–Tommasi (HT), Appendix,
Definitions 4–5 and Remark 4](https://arxiv.org/pdf/1712.03771v3#page=38),
a parameter has blocks \(\pi_i[d_i]\) of sizes \(n_i d_i\) for
self-dual level-one cuspidal \(\pi_i\) on \(\mathrm{GL}_{n_i}\).
The shifted weights \(w+(d_i-1)/2-j\) over all infinitesimal weights
\(w\) of each factor and \(0\le j<d_i\) give exactly \(-g,\ldots,g\).
The unique odd block has \(d_0=2c+1\), \(n_0\) odd. For \(i>0\),
\(n_i\) is even and is divisible by four if \(d_i\) is odd
([Taïbi, Remark 3.1.4](https://arxiv.org/pdf/2510.00656v2#page=28)).
Put \(r_i=\lfloor n_i/2\rfloor\), so \(\sum_i r_i d_i=g-c\).

In the notation of CPT §7 the standard torus coordinates have exponent
pairs for \(z,\bar z\)
\[
 (j,j)\ (1\le j\le c),\qquad (w+b/2,-w+b/2)
 \quad(w>0,\ b=d_i-1,d_i-3,\ldots,1-d_i).
\]
These choose one from each reciprocal pair. Before restricting to the
prescribed half-spins, Hodge pairs equal \((D/2,D/2)\) plus half the
signed sum of these coordinates, each sign pattern once. This is the
spin weight formula with central twist \(\sum_i|\tau_i|=D\). The dual
in CPT uses Deligne's convention. Thus the degree is at least
\[
 D-\frac{c(c+1)}2-\sum_i r_i\lfloor d_i^2/4\rfloor
 \ \ge\ B(c)=D-\frac{c(c+1)}2-\frac{(g-c)^2}{4}.               \tag{19}
\]
Here \(\sum_b |b|/2=\lfloor d_i^2/4\rfloor\) for one string and
\(\sum_i r_i d_i^2\le(\sum_i r_i d_i)^2\).
This is the degree estimate of [HT, proof of Theorem 33](https://arxiv.org/pdf/1712.03771v3#page=45)
in spin coordinates.

For \(g\le5\) use HT Theorem 32. For \(g\ge6\), \(c=g\) gives only
the trivial parameter \([2g+1]\), with polynomial
\(\prod_{j=1}^g(1+t^{2j})\). The value \(g-c=1\) is impossible by
the block sizes. On \(0\le c\le g-3\) the concave function \(B\) has
minimum at an endpoint, with both \(g(g+2)/4\) and \(3g-21/4\)
strictly above \(2g-1\). For \(c=g-2\) the odd block is \([2g-3]\).
The remaining size four has weights \(g,g-1\) and their negatives.
For a \(\mathrm{GL}_4\) block with \(d_i=1\) the first bound of
(19) is already \(D-(g-2)(g-1)/2=2g-1\).
Only \(\pi[2]\) remains, one possibility per normalized weight-\(2g\)
level-one cusp eigenform. Its full spin already has at most one
lowest line, since none of the degree shifts is zero. This proves the
upper bound in (18), hence equality and injectivity of restriction.

For the parity issue compute the sign from [CPT, p. 11, Type C](https://arxiv.org/pdf/2601.05888v1#page=11)
and [Taïbi, (4.7.3)](https://arxiv.org/pdf/2510.00656v2#page=86).
The positions of the two weights are \(J_1=\{1,2\}\) with one even
position. Thus \(u_1=-\epsilon(1/2,\pi)^{\min(2,2g-3)}=-1\).
The two exponent pairs are \((g,1-g),(g-1,-g)\).
Equal signs give \((2g-1,0),(0,2g-1)\) after the block twist,
the positive half-spin in CPT. Opposite signs give the selected
\((g-1,g-1),(g,g)\). The parameter contributes
\[
 (t^{2g-2}+t^{2g})\prod_{j=1}^{g-2}(1+t^{2j}).
\]
For the adjacent odd degree it remains to exclude the
\(\mathrm{GL}_4\) possibility. That block would require a weight-two
elliptic cusp form by [Taïbi, Propositions 3.5.2 and 6.2.1](https://arxiv.org/pdf/2510.00656v2#page=120),
since the difference of the two weights is one. Hence there is
no contribution in degree \(2g-1\). In particular
[HT, Appendix, Remark 6(ii)](https://arxiv.org/pdf/1712.03771v3#page=46)
is incompatible with the later formula for odd \(g\ge9\). The strict
range of Theorem 33 is unaffected. In genus nine the \(\Delta_{17}[2]\)
term with \([15]\) starts at \(\mathbb L^8\), as in
[CPT, Table 3](https://arxiv.org/pdf/2601.05888#page=13).
All seven dimensions survive, six tautological and one detected
modulo them by the product period. The table illustrates the formula
within its weight cutoff of 23.

## Rational Chow in genus four

**Theorem N5 (Chow kernel and elliptic modularity in genus four).**
Work on the complex stack at full level with rational Chow groups.
Let \(J\) be the closed Jacobian locus, \(U=\mathcal A_4\setminus J\),
and \(C_{g,d}\) the Chow lift given by the defining pushforward of
\(Z_{g,d}\) (including its constant convention). Then
\[
 \ker(\mathrm{CH}^3(\mathcal A_4)\to\mathrm{CH}^3(U))
 =\mathbb Q\lambda_1^3\oplus\mathbb Q\lambda_3,\qquad
 \sum_{d\ge0}C_{4,d}q^d=\frac{\lambda_3}{24}E_8(q).
\]
In particular the product class is \(20\lambda_3\) and for \(d>0\)
the coefficient is \(20\sigma_7(d)\lambda_3\), counting all maps.

The [complete proof](../../unpublished/primitive-elliptic-periods/main.tex)
is Theorem 6, §6, (14)–(15). It is independent of the cohomology and
classification arguments. The issue raised in [Canning–Oprea–Pandharipande,
v3, p. 45](https://arxiv.org/pdf/2408.08718v3#page=45) is the class
itself. Annihilation of the difference by \(\lambda_1\) alone
does not give the equality.

* The Schottky divisor kills \(\lambda_1\) on \(U\).
  [Izadi, §1.1 and Corollary 6.20](https://mathweb.ucsd.edu/~eizadi/papers/JReineAng1995.pdf#page=56)
  supplies the rank-five space of \(2\Theta\)-sections vanishing to
  order four and basepoint freeness of its quartic terms. This applies
  to every point of \(U\), including vanishing theta-nulls.
  With the rigidified bundle the even jet quotient has ranks one and
  ten. Riemann–Roch and the symmetric-square cubic power sum give
  \(c_3(V)=-8\lambda_3\) for the kernel. In the lines convention on
  \(\mathbb P(\mathbb E^\vee)\), \(p_*\xi^6=+\lambda_3\).
  Pushing (14) times \(\xi\) therefore gives
  \((4^5+8\cdot4^2)\lambda_3=0\) on \(U\).
* Remove decomposables first. Proper Torelli and
  [Di Lorenzo, v1, Theorem 4.2 and §4.5](https://arxiv.org/pdf/2201.06024v1#page=32)
  give at most one independent seven-cycle from the remaining Jacobians.
  Only the dimension bound is used. The nonhyperelliptic open has zero
  codimension-two Chow and the hyperelliptic locus is irreducible of
  dimension seven. This avoids the erroneous exponent three for its
  class in the proof of Corollary 4.4. Decomposables contribute at most
  one more seven-cycle. Both independent Hodge classes are in the kernel.
  This makes the product tautological, so
  [CMOP, v4, Theorem 6, (9)](https://arxiv.org/pdf/2401.15768v4#page=7)
  fixes its class. No multiplicativity conjecture is used.
* [Iribar López, v2, §1.6 and Proposition 18](https://arxiv.org/pdf/2411.09910v2)
  gives the proper map and the Hecke approach. The rank count of
  [GGL, (38)–(39)](https://arxiv.org/pdf/2611.37860v1#page=24)
  works on the labelled stacks. In (15) the operator subtracts
  \(p^{g-1}+p^g\) after normalization. The coefficient of the
  lower index is \(p^{2g-1}\), including imprimitive maps.

## Rational Chow in genus five

**Theorem N6 (Cycle map and elliptic modularity in genus five).**
At complex level one and for \(0\le k\le4\), the cycle map identifies
\(\mathrm{CH}^k(\mathcal A_5)_{\mathbb Q}\) with
\(W_{2k}H^{2k}(\mathcal A_5,\mathbb Q)\). In codimension four the
basis is \(\lambda_1\lambda_3,\lambda_4\). Using the all-map convention
of N5 we obtain
\[
 [\mathcal A_1\times\mathcal A_4]=11\lambda_4,\qquad
 \sum_{d\ge0}C_{5,d}q^d=-\lambda_4 E_{10}/24,\qquad
 C_{5,d}=11\sigma_9(d)\lambda_4\quad(d>0).
\]

The [article, Theorem 7 and Lemmas 8–9](../../unpublished/primitive-elliptic-periods/main.tex)
contains the proof. [Canning–Oprea–Pandharipande, Proposition 38](https://arxiv.org/pdf/2408.08718v3#page=45)
prove the identity after Torelli pullback. To prove it on the ambient
stack we use the following inputs.

* [Carasca–Redigolo v1, Theorem I.2](https://arxiv.org/pdf/2612.21938v1#page=2)
  gives finite generation on the open obtained by removing the product
  and Pryms of bielliptic genus-six curves. Passing to the complement
  of the closures preserves this by localization. The extra assumption
  on the Chow ring of \(\mathcal A_4\) in
  [Corollary 9.3](https://arxiv.org/pdf/2612.21938v1#page=95)
  treats the removed product. We use the open theorem as a preprint
  input. Finite generation gives finite-dimensional rational Chow groups
  by bounded grading. The product has dimension eleven. The second
  locus has dimension at most ten from the ten branch points on a
  varying elliptic curve modulo translation and the finite choices of
  root and connected étale double cover of the genus-six curve.
* Let \(X\subset\bar X=Y/G\), with \(Y\) smooth projective
  of dimension \(n\), \(G\) finite, \(F=\bar X\setminus X\). Take a
  dense open \(V\subset X\), \(D=X\setminus V\), \(m=n-k\).
  Suppose \(W_{-2m}H_{2m}^{BM}(F)\) is algebraic,
  \(\dim D\le m\), and \(\mathrm{CH}_i(V)_{\mathbb Q}\) is
  finite-dimensional for \(0\le i\le m\). A homologically trivial
  \(m\)-cycle on \(X\) lifts by strictness and subtraction of a boundary
  cycle to a homologically trivial cycle on \(\bar X\), then by transfer
  to a homologically trivial \(a\in\mathrm{CH}^k(Y)_{\mathbb Q}\).
  Apply the [Bloch–Srinivas method as in Laterveer, Lemmas 1–3](https://arxiv.org/pdf/1507.04484v1#page=3)
  to the graph over \(V\). Generic restriction in first codimensions
  \(0,\ldots,m\) leaves products, support over a first factor of
  dimension \(<k\), and support over \(\bar X\setminus V\) in the
  second factor. The first two terms kill \(a\) by degrees and moving.
  Over \(X\) the last term gives a homologically trivial top cycle
  **on \(D\)** by cap product and proper pushforward. It is zero there,
  regardless of any dependence among the images of the components in
  \(X\). This proves injectivity even at equality \(\dim D=m\).
* For any \(g\) and \(1\le k\le\min(5,n)\) the boundary condition holds
  for a regular projective toroidal compactification. By strictness
  and duality it suffices to realize lowest cohomology in degrees
  \(2(k-c)\le8\) on every stratum of codimension \(1\le c\le k\).
  [CPT, §3.1 and Lemma 4.1](https://arxiv.org/pdf/2601.05888v1#page=17)
  reduce this via finite transfer, punctured line bundles and Leray
  to the base and symplectic systems. Lowest weight is a quotient of
  Satake intersection cohomology by the intermediate extension argument
  dual to CPT Proposition 4.4. The nonconstant systems have no such
  contribution by [CPT, Theorem 2.4 and Tables 2–4](https://arxiv.org/pdf/2601.05888v1#page=11)
  since the first exceptional weight is ten. We use the classification
  inputs of N4. The trivial summands are realized by polarizations
  and Poincaré classes by symplectic invariant theory, times Hodge
  monomials from the base by [HT, Proposition 2, Theorems 17 and 33](https://arxiv.org/pdf/1712.03771v3#page=15).
  No inference from Tate type alone to algebraicity is needed.

Now \(n=15\) and \(m\ge11\). This proves injectivity in the claimed
range, with codimension zero immediate. Hodge monomials realize the
pure image, and GGL Theorem A with the negative constant term gives
the stated series because \(M_{10}=\mathbb C E_{10}\).

### Remaining Chow question

At \(k=g-1\) these conditions imply modularity in any genus.
For \(g=6\) the boundary condition holds. The other would follow from
a dense open with complement of codimension at least five and
finite-dimensional rational Chow groups in dimensions zero through
sixteen. No such input is established here.

For \(g=7\) or \(g\ge9\), put \(n=g(g+1)/2\), \(p=4g-6\). On **every**
dense open some rational Chow group of dimension index \(i\le n-p\)
is infinite-dimensional. Otherwise the same graph decomposition
truncated at \(n-p\) kills the pullback of a nonzero holomorphic
\(p\)-class from the toroidal compactification, which exists by
[CPT, §6.1, proof of Theorem 1.10](https://arxiv.org/pdf/2601.05888v1#page=26).
The first support has dimension less than \(p\) and the proper second
support has no homology of type \((p-n,-n)\). The graph instead returns
the degree times the original class. This excludes uniform finiteness.
It says nothing against Chow modularity, and the argument makes no
finiteness assertion for genus eight.


For \(s=\dim S_{2g}>0\), let \(B(a_i)=C_{g,i}\) on the coefficient
basis \(0\le i\le s\). Section 6 reduces Chow modularity to
\(B(a_d)=C_{g,d}\) at primes \(d>s\) and the finite set of
\(d=pj\) for primes \(p\le s\), \(1\le j\le s\).
The small-prime identities give intertwining on a basis, then lift
each large prime to its first \(s\) multiples. This is still an
infinite family. N3 shows why no cohomological period can distinguish
the proposed differences.

For \(s=0\) the degree-one identity suffices. Genera two and three
already have tautological Chow by Canning–Oprea–Pandharipande,
Theorem 1(iii). In genus six the basis \(E_4^3,\Delta\) gives the
first open test \(C_{6,2}+24C_{6,1}=8190\lambda_5\).
In genus seven the test is \([\mathcal A_1\times\mathcal A_6]=\lambda_6\).
Chow modularity for \(g\ge6\) remains unresolved here.

## Evidence and review

Run `python3 research/arithmetic/check_primitive_elliptic_periods.py`
from the repository root. The [checker](check_primitive_elliptic_periods.py)
uses only the standard library and the existing [Manin and Farey
functions](check_even_genus_periods.py) and [matrix functions](check_genus_eight_period.py).
On CPython 3.12.3 the internal run verified (11) and compared (15)
through degree eight to direct Fourier products for \(F_9\) and two
genus-fifteen inputs. The latter have first two coefficients
\((1,0),(0,1)\) and give
\(E_6\Delta(E_4^3-192\Delta),E_6\Delta^2\), respectively.
Adding one in slot \(t_2\) violates (11). Omitting \(2I\)
changes the degree-four genus-nine value by \(2^{16}\).

At \(p=(2,4)^t,\ n=(2,2)^t\), with nonzero \(B,P\) and both
generators of content two, the checker differentiates the original
complex normals and the adjoint rows on \(\mathcal X_8\). It checks
transport in (9), isotropy and the signed determinant at 17 slopes
\(v=(1,t)^t\), obtaining \(-(2t-4)^2(2+2t)^{14}\) after division
by \(H d\det\operatorname{Im} T\) in the \(M\zeta\) chart at \(\zeta=i\).
The rational local data test one branch only. The exclusion of other
branches uses the generic \(T\) argument in the proof.

For the direct test take \(g=9\) and the symmetric odd degree-16
Manin polynomial with coefficients \(\tfrac23(24,-154,273,-143)\)
at \(y\)-degrees \(1,3,5,7\) and reflected degrees. On each edge
read slot 1 divided by 16 in place of the marked slot 2. The checker
matches \(\Delta E_6\) through degree eight, with the three contributions
\(32768,-33298,2\) in degree two and the scalar contribution \(2^{16}\)
in degree four. For the same degree-twelve label in base genus nine,
the determinant without the two marked rows or columns, divided by
\(H d\det\operatorname{Im} T\), equals \(-(2t-4)(2+2t)^{15}\)
at all 17 integer slopes from \(-8\) to \(8\). Both the marked and
direct checks passed on CPython 3.12.3.

These are finite controls on an internal written argument. An internal
AI cross-check covered both branch counts, the transported coefficient,
normal signs and the Hecke argument. The checker uses the entire
transported covector, including its lower block even though (7) only
reads its upper imaginary entries in the determinant. Independent
review should reconstruct (6) on a marked cusp, the primitive projection,
the bracket and covariant derivative calculation in (10)–(12), the two
lattice densities and the labelled unfolding, then check the imported
modularity and top Hodge pairing.
Review of (18) should check the level-one packet restrictions, spin weights,
the exceptional size-four case and the sign against the primary sources.
For N5, audit the quartic evaluation, localization and Hecke normalization.
The same checker tests the symmetric-square cubic identity on 256 tuples
and compares the rank counts for genera four and five with the signed
coefficients of E₄²/24 and −E₄E₆/24 and divisor sums through degree 64.
For N6, independently check the open theorem of Carasca–Redigolo,
the two different supports, the cap product on the omitted locus,
and algebraicity on the boundary strata.
See the [manuscript review record](../../unpublished/primitive-elliptic-periods/README.md).
There is no claim of external review,
independent replay, formal verification, priority, all-genus Chow modularity or
Torelli nonvanishing.
