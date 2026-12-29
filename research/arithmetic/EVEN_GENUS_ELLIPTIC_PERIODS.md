# Elliptic Noether–Lefschetz periods in even genus

Work on the complex stack \(\mathcal A_g\). Write \(Z_d=[\mathrm{NL}_{g,d}]\)
for the pushforward counting **all** degree-\(d\) homomorphisms from
elliptic curves, \(d>0\), and \(Z_0=(-1)^g\lambda_{g-1}/24\).
Here \(d\) is the degree of the pulled-back principal polarization.
Let \(\mathrm{NL}_g\) be their rational span in ordinary
\(H^{2g-2}(\mathcal A_g,\mathbb Q)\). Use level one throughout.

**Theorem E1 (Geometric Hecke comparison).** Let \(g\ge 4\) be even and
\(m=g-1\). For each \(f\in S_{2g}\) there is a compactly supported test
\(T_f\) of complementary degree \(g(g+1)-2m\) with complex coefficients
which annihilates degree-\(2m\) Hodge polynomials and satisfies
\[
 T_f(Z_d)=-2\int_0^{i\infty}(T_d f)(z)z^m\,dz,\qquad d\ge1.       \tag{1}
\]
Here \(T_d\) is the classical Hecke operator with \(a_1(T_df)=a_d(f)\).
More generally (6) below gives the test on any Manin polynomial.
It has exactly the path normalization of [N8.1](GENUS_EIGHT_ELLIPTIC_PERIOD.md).

**Theorem E2 (Even genera).** Using the cohomological modularity theorem of
[García–Greer–Iribar López, Theorem A](https://arxiv.org/pdf/2611.37860)
and [Jin, Theorem 1](https://arxiv.org/pdf/2612.28377), for every even
\(g\ge2\) the coefficient map is an isomorphism
\[
 M_{2g}(\mathbb Q)^\vee \ \xrightarrow{\ \sim\ }\ \mathrm{NL}_g,\qquad
 a_d\longmapsto Z_d,\qquad
 \dim_{\mathbb Q}\mathrm{NL}_g=1+\lfloor g/6\rfloor .
\]
This is Conjecture 2 of García–Greer–Iribar López in even genus.
For \(s=\lfloor g/6\rfloor\), the classes \(Z_0,\ldots,Z_s\) form a basis.
The classes \(Z_1,\ldots,Z_s\) are independent modulo Hodge polynomials.

The idea is to let the binary block of the [genus-eight
construction](GENUS_EIGHT_ELLIPTIC_PERIOD.md) move over the upper
half-plane. A degree-\(d\) branch singles out an integral column \(p\)
and a covector \(n^t\) with \(n^tp=d\). Its locus on this surface is the
image of the imaginary axis by the matrix with columns \(p\) and
\((-n_2,n_1)^t\). The other coordinates of the branch integrate out
with total density one, even for imprimitive data. This produces the
full determinant-\(d\) sum. A compactly supported differential on the
surface allows walls passing through the endpoints of the original path.

[Petersen, §§5.2–5.5](https://arxiv.org/pdf/1310.7369) relates a
genus-two product Gysin map with local coefficients to the central
symbol. García–Greer–Iribar López, Proposition 4.4 and Corollary 4.5,
give geometric Hecke compatibility and an invariant kernel. Invariance
alone allows individual eigenlines in the kernel. Formula (1) evaluates
on each eigenline directly. Its proof uses neither their modularity nor
Jin's nonvanishing.

## From a binary polynomial to a compact test

Put \(r=g-2\), \(V=\operatorname{Sym}^{2m}\mathbb C^2\),
\(\Gamma=\mathrm{SL}_2(\mathbb Z)\), and let \(x,y\) be the column basis.
For \(v=(a,b)^t\) write \(v^{2m}=(ax+by)^{2m}\) and
\(\ell_v=(-b,a)\). Use the left column action. Take \(F\in V\) with
\[
 SF=-F,\qquad (1+U+U^2)F=0,\qquad
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 U=\begin{pmatrix}1&-1\\1&0\end{pmatrix}.                        \tag{2}
\]
There are cusp values \(\Phi(c)\in V\), \(c\in\mathbb P^1(\mathbb Q)\),
normalized by \(\Phi(\infty)=0\), with
\[
 \Phi(\gamma\infty)-\Phi(\gamma 0)=\gamma F .
\]
Indeed use the affine action \(v'\mapsto\gamma v'+b_\gamma\) with
\(b_S=-F,\ b_U=UF\). Equations (2) give the two relations of
\(\mathrm{PSL}_2(\mathbb Z)=\langle S,U\mid S^2=U^3=1\rangle\).
For this presentation, \(US\) acts by translation by one, so generation
follows by the Euclidean algorithm. On the real line \(S\) sends positive
numbers to negative ones and \(U,U^2\) send negative numbers into
\((1,\infty),(0,1)\) respectively. A cyclically reduced mixed word
conjugated to begin with a power of \(U\) and end with \(S\) thus cannot
be the identity. Since \(b_{US}=0\), the stabilizer of infinity fixes the
origin in the affine action. Take \(\Phi(\gamma\infty)=b_\gamma\).
In particular \(\Phi(0)=-F\). Differences transform linearly, and the
unimodular edges connect the cusps.

Extend these values to a smooth affine-equivariant \(\Phi\) on
\(\mathfrak H\), constant sufficiently far up each translated cusp. Such an extension
is a section of the affine bundle on the quotient. Prescribe zero high
at infinity and transport this prescription on disjoint horoballs.
On the rest, local sections exist by averaging over finite stabilizers,
and an invariant partition of unity glues them by affine combinations.
Then \(\omega=d\Phi\) transforms linearly and has compact support modulo
\(\Gamma\). Its integral from \(c\) to \(c'\) along a geodesic equals
\(\Phi(c')-\Phi(c)\).

For \(z=u+iv_0\in\mathfrak H\), use
\[
 Q_z=\frac1{v_0}\begin{pmatrix}|z|^2&u\\u&1\end{pmatrix},\quad
 h_B=\begin{pmatrix}I_2&0\\B&I_r\end{pmatrix},\quad
 Z=X+iH\,h_B\operatorname{diag}(Q_z,RD)h_B^t .                 \tag{3}
\]
Here \(H,R>0\), \(D\) is real symmetric positive definite of size \(r\),
\(B\in M_{r,2}(\mathbb R)\), and \(X\) is real symmetric of size \(g\).
Call the family \(\pi\). As in N8.1, the group \(N\) has product
\((B,X)(B',X')=(B+B',X+h_B X'h_B^t)\). Its left integral quotient
\(L\) is compact with probability Haar measure \(d\mu=dB\,dX\) on unit
cubes (upper triangle for \(X\)). Reduce the shear first. Both left and
right translations have Jacobian one. For \(\gamma\in\Gamma\) acting on
\(z\), act by \(B\mapsto B\gamma^{-1},\ X\mapsto kXk^t\) with
\(k=\operatorname{diag}(\gamma,I_r)\). This preserves the measure and
lattice. The identity \(Q_{\gamma z}=\gamma Q_z\gamma^t\) makes the
combined change an integral parabolic change of marking.

Use the following left-invariant fields in the Lie algebra coordinates
of \(N\), with \(e_j\) the lower coordinate vectors.
\[
 \begin{split}
 A(v)&=(0,\operatorname{diag}(vv^t,0)),\qquad B_j(v)=(e_j\ell_v,0),\\
 C_j(v)&=\left(0,\begin{pmatrix}0&ve_j^t\\e_jv^t&0\end{pmatrix}\right),\\
 W(v^{2m})&=A(v)\wedge B_1(v)\wedge C_1(v)\wedge\cdots
                        \wedge B_r(v)\wedge C_r(v).
 \end{split}
\]
Homogeneity of degree \(2+2r=2m\) defines a linear \(W\) on \(V\).
For real \(v\) the fields in each pure wedge commute since \(\ell_v v=0\), preserve
\(\mu\) by right translation and transform as indicated by
\(\ell_{\gamma v}=\ell_v\gamma^{-1}\). The real powers span after
complexification, so the resulting identities extend linearly. In
particular \(W\) is equivariant.

For a smooth \(2m\)-form \(\alpha\) on the integral Siegel parabolic
quotient or on \(\mathcal A_g\), form the \(V^\vee\)-valued one-form
\[
 \beta_\alpha(\xi)(P)=\int_L
       (\pi^*\alpha)(\xi\wedge W(P))\,d\mu,\qquad
 T_F(\alpha)=2\int_{\Gamma\backslash\mathfrak H}
                 \langle\beta_\alpha\wedge\omega\rangle .        \tag{4}
\]
Use the complex orientation, the order written, and one ordinary modular
fundamental domain. Equivalently, on a torsion-free principal level
\(\Gamma'\) of level at least three, divide the integral by the index
of its image in \(\mathrm{PSL}_2(\mathbb Z)\). The scalar integrand
descends because \(\beta_\alpha\) transforms contragrediently, including
the measure-preserving change of fibre for \(-I\).

Integration against \(W\) with horizontal arguments first commutes with
exterior differentiation. On each pure power the vertical derivatives
integrate to zero and the bracket terms involving vertical fields vanish.
Thus closed \(\alpha\) gives closed \(\beta_\alpha\), and exact
\(\alpha\) gives exact \(\beta_\alpha\) in the flat bundle. Stokes with
compact support proves that (4) defines a closed compactly supported
current. Equivalently on \(\Gamma'\backslash(\mathfrak H\times L)\) the
functional on arbitrary \(2m\)-forms is integration against a smooth
compactly supported complementary form, by contracting vertical volume
with \(W\) and pairing with \(\omega\). The same calculation proves that
this form is closed. Push forward and use oriented de Rham duality.
The homotopy formula on the parameter space shows independence of
\(H,R,D\) on closed classes, since the support there stays compact.
The Hodge bundle on the parabolic quotient has constant changes of
frame in the coordinates of \(\mathbb C^g\), hence is flat. This proves
the Hodge vanishing.

To see the normalization, integrate on the standard fundamental domain
\(\mathcal F\). For closed \(\alpha\),
\(\langle\beta_\alpha\wedge d\Phi\rangle=-d\langle\beta_\alpha,\Phi\rangle\).
The vertical sides cancel and \(\Phi=0\) at the top. On the circular arc
\(J\) oriented from left to right, \(S\) reverses orientation and
\(S^{-1}\Phi(Sz)=\Phi(z)+F\). Thus twice the boundary integral of
\(\langle\beta_\alpha,\Phi\rangle\) equals
\(-\int_J\beta_\alpha(F)\), giving
\[
                     T_F(\alpha)=\int_J\beta_\alpha(F).
\]
Here \(Q_z=(1-u^2)^{-1/2}\left(\begin{smallmatrix}1&u\\u&1\end{smallmatrix}\right)\).
Removing the scalar by homotopy gives precisely the path of N8.1 with
\(r\) lower directions. Throughout the homotopy the endpoint stabilizers
\(U,SUS^{-1}\) still fix the two endpoint forms, so the endpoint terms
vanish by averaging (2) also on the homotopy cylinder. We will evaluate
(4) on the surface, where every wall is transverse in its base normal.

## The full branch list

Fix \(d>0\). We may choose the heights anew for this coefficient by
the homotopy in (4). All estimates are on compact lifts of the support
of \(\omega\) with a small buffer, and bounded lifts of the fibre.
Choose \(D\) so that no nonzero integral vector \(h\) has \(Dh\)
parallel to a nonzero integral vector. This is possible for \(r\ge2\).
For each pair the excluded symmetric matrices form a proper linear
subspace since \(D\mapsto Dh\) is onto. A countable union of these
subspaces has measure zero in the positive cone.

In a marked chart, a homomorphism up to isomorphism of its source is
specified by the image of its period lattice, a rank-two sublattice
in a complex line in \(\mathbb C^g\) with oriented polarization area
\(d\). Indeed the map on universal covers identifies the source with
that line modulo the chosen sublattice. Saturating it would discard the
kernel data. Any automorphism over the marked target has difference
from the identity mapping into a finite kernel, hence is the identity.
Thus each such lattice is counted once, including when several give the
same branch image.

Write \(Y=\operatorname{Im} Z\). The squared metric length of \(q+Zl\)
for integral \(q,l\) is
\[
           (q+Xl)^tY^{-1}(q+Xl)+l^tYl.
\]
The alternating polarization is the metric area on a complex line
(as is seen using the Hermitian matrix \(Y^{-1}\)). For \(R\ge1\)
we have \(Y\ge cH I_g\) with \(c>0\) uniform on our lifts. If the
two \(l\)'s of a basis are independent, orthogonal projection to the
imaginary part already has area at least \(cH\), since their integral
wedge has norm at least one. Choose \(cH>d\). Rank zero would put a
complex line in a totally real space. Thus projection has rank one,
and a basis can be written
\[
             P=(p,w),\qquad q+Zl,\quad l=(n,h),\qquad P^tl=d,
\]
with integral entries in blocks of sizes \(2,r\). Here \(P\) generates
the real kernel **in this sublattice**. The residual choices are the
simultaneous sign and addition of a multiple of \(P\) to \(q\).

In particular one must sum over \(q\bmod\mathbb Z P\), even if
\(P\) is divisible in the ambient real lattice.

The imaginary equation is \(Yl/H=\tau P\), with \(\tau>0\) by pairing
with \(l\). In blocks this gives
\[
 Q_z(n+B^th)=\tau p,\qquad RDh=\tau(w-Bp),\qquad
 d=\tau p^tQ_z^{-1}p+R h^tDh/\tau .
\]
If \(p,h\) are both nonzero, the last expression is at least
\(2\sqrt{R(p^tQ_z^{-1}p)(h^tDh)}\), impossible for large enough \(R\)
uniformly by compactness. If \(p=0\), then \(h^tw=d\) and \(RDh=\tau w\) contradict the
choice of \(D\). Consequently
\[
 l=(n,0),\qquad n^tp=d,\qquad Q_z n=\tau p,\qquad Bp=w.
\]
The remaining equation is \(q+Xl\in\mathbb R P\). Conversely these
conditions give the complex line, the lattice and its required degree.
Only finitely many labels occur over compact lifts. Indeed
\((p^tQ_z^{-1}p)(n^tQ_z n)=d^2\) bounds both nonzero integral vectors,
\(Bp\) bounds \(w\), and reducing the real multiplier of \(P\) modulo
one bounds \(q\).

## The signed density of one wall

For each \(p,n\) put
\[
 M=(p,(-n_2,n_1)^t),\quad A_M(z)=\ell_p Q_z n,\qquad
 L_M(v^{2m})=\big((\ell_p v)(n^tv)\big)^m .
\]
Then \(\det M=d\), \(\ell_p M=(0,d)\) and \(n^t M=(d,0)\).
The real function \(A_M\) cuts out the oriented geodesic \(M(0,i\infty)\)
from \(M0\) to \(M\infty\). In fact
\(Q_{M\zeta}=M Q_\zeta M^t/d\) and
\[
                  A_M(M\zeta)=d\,\operatorname{Re}\zeta/
                                          \operatorname{Im}\zeta .
\]
Hence increasing \(A_M\) followed by the stated tangent gives the complex
orientation. The simultaneous sign identifies \(M\) with \(-M\).

For fixed \(P,l,q\) use the \(m\) complex normal functions
\[
 K(q+Zl),\qquad K(s,t)=
       \big(\ell_p s,\ t-w(n^t s)/d\big),\quad
                      (s,t)\in\mathbb C^2\oplus\mathbb C^r .     \tag{5}
\]
Their kernel condition is exactly membership in \(\mathbb C P\).
In a marked deformation the source modulus is the scalar multiplying
\(P\), uniquely recovered and holomorphic on this locus. Explicitly one
eliminates it from \(q+Zl=z_E P\) by \(n^t/d\) on the first block.
Since symmetric variations send \(l\ne0\) onto arbitrary columns, these
are regular holomorphic equations of the expected codimension. Take
real then imaginary part for each component. The real normals vary
surjectively with \(X\). The imaginary normals divided by \(H\) are
\[
      A_M(z),\qquad BQ_z n-w(n^t Q_z n)/d .
\]
Along \(A_M=0\) the latter are \(\tau(Bp-w)\), transverse in \(B\).
Thus the family on the surface is transverse to each branch even when
several walls or labels coincide.

For precision one may pull back the proper cycle to the finite-level
parameter manifold of (4) near its compact support. Transversality gives
the dual of the inverse image with one term per marked branch. Locally
this is obtained by shrinking a Thom form in (5), using the product of
delta densities times the ordered normal differentials. Pairing is with
the smooth complementary form of (4). A partition on the source of the
proper immersion sums the terms, so intersections of branch images
require no products of singular currents. The calculation uses marked
charts, or equivalently their pullbacks to a torsion-free level and
transfer. No target stabilizer order is inserted in a marked pullback.

Evaluate the normal differentials on \(\xi\wedge W(v^{2m})\) at a
zero. A left-invariant translation \(T\) has matrix \(h_BT h_B^t\).
On \(A(v),C_1(v),\ldots,C_r(v)\) the real block has first row
\(((\ell_p v)(n^tv),0,\ldots,0)\) and lower right block
\((n^tv)I_r\). On \(\xi,B_1(v),\ldots,B_r(v)\) the imaginary block
has first row \((H\,dA_M(\xi),0,\ldots,0)\) and lower right block
\(H\tau(\ell_v p)I_r\). The wedge has imaginary before real in every
pair. Using \(\ell_v p=-\ell_p v\) and \(m=r+1\), the determinant is
\[
 (-1)^m H^m \tau^r dA_M(\xi)
   (\ell_p v)(n^tv)^m(\ell_v p)^r
      =-H^m\tau^r dA_M(\xi)L_M(v^{2m}).
\]
The imaginary delta densities contribute
\(H^{-m}\tau^{-r}\delta(A_M)\delta(Bp-w)\). Two integral multiplicities
remain to be checked.

* **Real translations.** Write \(e=\gcd(P_1,\ldots,P_g)>0\).
  The projected lattice \(\Lambda=K\mathbb Z^g\) has covolume \(e\)
  in \(\mathbb R^m\). Indeed
  \(\det[Ku_1,\ldots,Ku_m]=\det[P,u_1,\ldots,u_m]\), by subtracting
  \(w n^t/d\) times the top block from the bottom. Complete \(P/e\)
  to a unimodular basis. Moreover \(\mathbb Z^g/\mathbb Z P\to\Lambda\)
  has fibres of size \(e\). On the symmetric translation torus the map
  \(X\mapsto KXl\bmod\Lambda\) is onto by surjectivity of its differential,
  so it pushes probability Haar to probability Haar. Consequently the
  integral of \(\sum_{q\bmod\mathbb Z P}\delta(K(q+Xl))\) is \(e/e=1\).
  This works also when \(l\) is imprimitive.
* **Shears.** After this integral the sum over \(w\in\mathbb Z^r\) of
  \(\delta(Bp-w)\) has integral one on the shear torus. Indeed
  \(B\mapsto Bp\bmod\mathbb Z^r\) is an onto torus map. An integral
  shear reindexes \(w\) by adding its value on \(p\) and acts unimodularly
  on the translation torus. Thus the iterated calculation applies on
  \(L\) even across cube faces.

Both delta identities can equally be evaluated with smooth periodic
approximate identities of unit mass for Lebesgue measure. In particular
the nonprimitive real generator makes no residual content factor.
The contribution to \(\beta\) is exactly
\(-L_M\,\delta(A_M)dA_M\).

## Unfolding and central periods

Write \(\mathcal M_d\) for the integral \(2\times2\) matrices of determinant
\(d\). They correspond bijectively to the ordered data \(p,n\) above.
The action on signed pairs modulo simultaneous sign is left multiplication
on \(\mathcal M_d/\{\pm1\}\) by \(\bar\Gamma=\mathrm{PSL}_2(\mathbb Z)\).
It is free, even when a group element stabilizes the *unlabelled* wall.
Indeed \(M\) is invertible. We have
\(A_{\gamma M}(\gamma z)=A_M(z)\) and
\(L_{\gamma M}(\gamma P')=L_M(P')\) for \(P'\in V\).
Thus the wall sum in (4) unfolds to
\[
 \boxed{\displaystyle
 T_F(Z_d)=-2\sum_{M\in\Gamma\backslash\mathcal M_d}
         L_M\big(\Phi(M\infty)-\Phi(M0)\big).}                  \tag{6}
\]
Explicitly, split the compactly supported integrand on the quotient
by a smooth partition lifted to compact sets in \(\mathfrak H\)
whose \(\bar\Gamma\)-translates sum to one on the support. Such a cutoff
is obtained by dividing a nonnegative bump by its translate sum there.
For each orbit change variables back to its representative. The cutoffs
sum to one along the wall wherever \(\omega\ne0\), and
\(\delta(A_M)dA_M\wedge\omega\) integrates \(\omega\) along the wall in
the orientation just computed. This also handles walls on a domain side.
Local finiteness follows from the bounds above on \(p,n\), and the ends
of each representative leave the support in cusp charts. The orbit set
is finite by integral row reduction, with representatives
\[
        \begin{pmatrix}a&b\\0&c\end{pmatrix},
      \qquad ac=d,\quad a,c>0,\quad 0\le b<c .
\]
This includes scalar multiples of integral matrices of smaller determinant.
For example \(M=2I\) at \(d=4\) contributes \(2^{2m} T_F(Z_1)\)
since both linear factors of \(L_M\) double and the endpoints stay fixed.
The factor two in (6) comes from (4). In particular
\(T_F(Z_1)=-2[x^my^m]F/\binom{2m}{m}\), giving \(5/13\) for N8.1.

Now take
\[
 \nu_f=f(z)(zx+y)^{2m}dz,\qquad
 F_f=\int_0^{i\infty}\nu_f .
\]
Weight \(2m+2\) gives \(\gamma^*\nu_f=\gamma\nu_f\). The form is
closed and its integrals converge at rational cusps by the exponential
decay in cusp coordinates. Its primitive has well-defined limits there
along ideal geodesics, since in the infinity chart the polynomial growth
is dominated by the exponential, uniformly for bounded real parts.
Reversal by \(S\) and the triangle with vertices \(0,\infty,1\) cycled
by \(U\) give (2). The differences of these limiting values agree with
those of \(\Phi\) for \(F=F_f\) on every unimodular edge, hence on every
pair of cusps. Only the differences are being used. The smooth compact
test remains the one in (4).

Set \(T_f=T_{F_f}\). For \(M\) with bottom row \((C,D_0)\), substitute
\(z=M\zeta\). The column \((z,1)^t\) equals
\(M(\zeta,1)^t/(C\zeta+D_0)\), so
\[
 L_M(\nu_f)=
    \frac{d^{2m+1}}{(C\zeta+D_0)^{2m+2}}
       f(M\zeta)\zeta^m\,d\zeta
 \quad\text{after pullback}.
\]
Thus (6) gives (1). In weight \(k=2m+2\) the resulting operator is
\(d^{k-1}\sum_{ac=d}c^{-k}\sum_{0\le b<c}f((a\zeta+b)/c)\).
Summing the roots of unity in each Fourier term gives
\[
         a_j(T_df)=\sum_{a\mid(d,j)} a^{k-1}a_{dj/a^2}(f).
\]
In particular the power of \(d\) and the convention on all isogenies
agree with García–Greer–Iribar López (37). This proves E1.

## The dimension argument

For \(g\ge 6\) even, let \(f\) run over a normalized simultaneous
eigenbasis of \(S_{2g}\) over \(\mathbb C\). Recall briefly why this
requires no irreducibility over \(\mathbb Q\). The displayed coefficient
formula gives \(T_bT_c=T_{bc}\) for coprime indices and
\(T_p T_{p^j}=T_{p^{j+1}}+p^{k-1}T_{p^{j-1}}\) for \(j\ge1\).
Thus the operators commute. They preserve cusp forms by right permutation
of the cosets in the slash sum and the expansion at infinity. They are
self-adjoint for the Petersson product. Indeed, after factoring out
\(d^{k/2-1}\) use the slash operation with determinant factor \(d^{k/2}\).
For one double coset \(\Gamma M\Gamma\), unfolding its left cosets
integrates \(f|_kM\) against the second form over
\((\Gamma\cap M^{-1}\Gamma M)\backslash\mathfrak H\). Changing variables
by \(M\) moves the inverse slash to the second form and conjugates this
group to \(\Gamma\cap M\Gamma M^{-1}\). Folding back gives the double
coset of \(d M^{-1}\), since positive scalars act trivially. Adjugation
permutes the full collection. Simultaneous diagonalization applies,
and \(a_1(T_df)=a_d(f)\) forces \(a_1(f)\ne0\) on a nonzero common
eigenvector. After normalization the eigenvalues are \(a_d(f)\).

Consequently
\[
          T_f\left(\sum_{d\ge0} Z_d q^d\right)
     =-2\,i^g\frac{\Gamma(g)}{(2\pi)^g}L(f,g)\, f(q).           \tag{7}
\]
Indeed \(T_f(Z_0)=0\), and the Mellin integral of \(f(it)\) converges
at both ends, first giving the completed \(L\)-function by termwise
integration in a right half-plane and then at \(g\) by continuation.
[Jin, arXiv:2612.28377v1, Theorem 1 and §§2–3](https://arxiv.org/pdf/2612.28377)
gives \(L(f,g)>0\) for exactly these normalized eigenforms with even
half-weight \(g\). This is the single nonvanishing input. Formula (7)
therefore realizes an entire basis of cusp forms by tests killing Hodge
polynomials. A linear combination of coefficient functionals mapping to a
Hodge polynomial must vanish on all cusp forms.

It remains to separate the constant coefficient. As in García–Greer–Iribar
López, Remark 4.2, \(\lambda_{g-1}\ne0\) in ordinary cohomology. To see
the cohomological point, on a smooth proper toroidal compactification
with simple normal crossings boundary, \(\lambda_g\) vanishes on each
boundary component by [Canning–Molcho–Oprea–Pandharipande,
Theorem 3 and §2.5](https://arxiv.org/pdf/2401.15768). Its restriction
to the union is zero in cohomology too. The kernel of restriction from
the union to the components in degree \(2g\) has weights at most
\(2g-1\), by the alternating resolution by multiple intersections
(the terms in positive simplicial degree are cohomology in lower
degree of smooth proper strata). The image from the compactification
is pure of weight \(2g\) by strictness. Thus \(\lambda_g\) lifts to
compact supports by the relative exact sequence. Pair the lift with
\(\lambda_1\cdots\lambda_{g-1}\) on the open. By their §3.2, (19) and
the following evaluation, this gives
\(\int_{\overline{\mathcal A}_g}\lambda_1\cdots\lambda_g
=\prod_{j=1}^g \frac{|B_{2j}|}{4j}\ne0\), where \(B_{2j}\) are Bernoulli
numbers. One may do the
argument at neat level and divide the integral by the degree.

By [García–Greer–Iribar López, arXiv:2611.37860v1, Theorem A,
(2) and the pushforward of (25)](https://arxiv.org/pdf/2611.37860)
the map in E2 is well defined and onto, including the stated \(Z_0\).
Its complex kernel annihilates \(S_{2g}\) by (7), so is contained in
\(\mathbb C a_0\). The nonzero \(Z_0\) finishes injectivity and hence
the rational result. This proof also works for \(g=2,4\) with the
cuspidal argument omitted since \(S_4=S_8=0\).

For clarity, \(k=2g\) is divisible by four. Use
\(E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n\) and
\(\Delta=q\prod_{n\ge1}(1-q^n)^{24}\). The forms
\(\Delta^j E_4^{k/4-3j}\) for \(0\le j\le s=\lfloor k/12\rfloor\)
have distinct initial powers \(q^j\) with coefficient one, and the
level-one valence bound excludes order greater than \(k/12\) for any
nonzero form. Hence these give a rational basis and the first \(s+1\)
coefficient functionals are a basis of the dual. The positive indices
\(1,\ldots,s\) restrict to a basis of the cusp dual, proving the last
assertion of E2.

## Explicit tests in genera ten and fourteen

For odd \(m\) let \(P_m(c_1,c_3,\ldots,c_m)\) be symmetric in \(x,y\),
of degree \(2m\), with coefficients \(c_j\) on \(x^{2m-j}y^j\) for
odd \(1\le j\le m\), and zero even coefficients. Count the middle
term once. The following three inputs satisfy (2).
\[
 \begin{aligned}
 F_{10}&=-17 P_9(108,-715,1452,-1560,1430),\\
 F_{14}&=-\tfrac59 P_{13}(-5565492,36525125,-71341998,64135500,\\
        &\hspace{42mm}-28433405,0,9360540),\\
 G_{14}&=-\tfrac5{792}P_{13}(-91548,601711,-1182522,1091442,\\
        &\hspace{42mm}-552805,133722,0).
 \end{aligned}
\]
For \(d=2\) the diagonal representatives contribute \(2^{m+1}T_F(Z_1)\)
together. The last representative has \(a=b=1,c=2\), so the cusp
difference is \(F-\gamma F\) with
\(\gamma=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)\)
by splitting at zero. Its functional on \((u x+v y)^{2m}\) is
\((v(2u-v))^m\) and on the transformed power it is
\((-v(2u+v))^m\). Thus for the symmetric odd inputs
\[
  T_F(Z_2)=2^{m+1}T_F(Z_1)-
       4\sum_{\substack{1\le j\le m\\ j\ {\rm odd}}}
           \frac{\binom mj 2^j}{\binom{2m}j}\,[x^jy^{2m-j}]F .
\]
This gives
\[
 \begin{aligned}
 (T_{F_{10}}(Z_1),T_{F_{10}}(Z_2))&=(1,456),\\
 \begin{pmatrix}
 T_{F_{14}}(Z_1)&T_{F_{14}}(Z_2)\\
 T_{G_{14}}(Z_1)&T_{G_{14}}(Z_2)
 \end{pmatrix}
 &=\begin{pmatrix}1&20936\\0&1\end{pmatrix}.
 \end{aligned}
\]
In particular a tensor invisible to the product detects \(Z_2\).
These examples use no central nonvanishing theorem. By cohomological
modularity and the initial coefficients the three series are respectively
\(E_4^2\Delta,\ E_4^4\Delta+20000 E_4\Delta^2,\ E_4\Delta^2\).

## Evidence and review

Run `python3 research/arithmetic/check_even_genus_periods.py` at the
repository root. The [checker](check_even_genus_periods.py) uses the
standard library and the matrix utilities and N8.1 tensor from
[the earlier checker](check_genus_eight_period.py). The internal run on
CPython 3.12.3 verified the two relations coefficientwise, the matrices
above and (6) through degree eight against direct \(q\)-products, including
N8.1. It rejects corrupted middle coefficients. Omitting \(2I\) at
degree four changes the genus-ten period by \(2^{18}\). It also checks
the normal determinant and projected covolume for \(p=(2,4)^t\),
\(n=(2,2)^t\), all lower entries of \(w\) equal to two, at \(z=Mi\)
for \(g=10,14\), using \(2m+1\) distinct slopes in each case.
These tests concern finite arithmetic. The proof for all degrees and
genera is the calculation above.

This is an internal written argument. Independent review should reconstruct
the passage from the compact test to the path, the marked lattice count,
the two torus densities, the sign and the unfolding at elliptic points.
The modularity and central nonvanishing theorems are imported preprint
results. There is no claim of independent replay, formal verification,
external review, priority, Chow modularity, or a Torelli pullback result.
