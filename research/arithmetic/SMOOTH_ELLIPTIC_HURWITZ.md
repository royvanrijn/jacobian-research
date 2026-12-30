# Elliptic Hurwitz classes on smooth curves

Work on complex stacks in ordinary rational cohomology. Write \(H_{g,d}\)
for the degree-\(d\) Hurwitz **pushforward** in
\(H^{2g-2}(\mathcal M_g)\), counting all maps to varying elliptic curves
up to target isomorphisms including translations. Thus isogeny factors
are allowed. Put \(\rho_g=\dim\langle H_{g,d}:d\ge2\rangle\).
Use \(M_w,S_w\) at level one, zero in negative weight, and put
\[
 s_w=\dim S_w,\qquad D_w=\{f\in S_w:a_1(f)=0\}=\Delta^2 M_{w-24}.
\]
Products of spaces mean their linear span. To read relations in the
cycles, consider the space of scalar series
\[
 V_g=\left\{\sum_{d\ge2}L(H_{g,d})q^d:L\in H^{2g-2}(\mathcal M_g,\mathbb C)^\vee\right\}.
\]
Its complex dimension is \(\rho_g\). A relation holds exactly when its
coefficient functional kills \(V_g\).

**Theorem H1 (Rank on the smooth locus).**
For all \(g\ge2\), \(V_g\subset D_{2g}\). The following spaces lie in \(V_g\).

* For even \(g\), the squares \(f^2\) of all normalized Hecke eigenforms
  \(f\in S_g\), and the entire product \(D_g D_g\).
* For odd \(g\), the entire product \(S_{g-1}D_{g+1}\).

Consequently, with
\(U_g=\dim D_{2g}=\max(0,\lfloor g/6\rfloor-1-\mathbf1_{g\equiv1\bmod6})\),
\[
 \max(0,U_g-2)\ \le\ \rho_g\ \le\ U_g,\qquad
 \rho_g=g/6+O(1).                                             \tag{1}
\]
For \(g\equiv0,4\bmod12\) there is equality on the right.
In particular \(H_{24,2},H_{24,3},H_{24,4}\) form a basis, and the
kernel on the ambient elliptic span in genus 24 is exactly
\(\langle Z_{24,0}, Z_{24,1}\rangle\).
Each nonzero combination on the smooth locus is non-tautological by
[Looijenga, Theorem (1.2) and its proof](https://arxiv.org/pdf/alg-geom/9501010).
Independence passes to Chow by the cycle map. The upper bound and the
kernel description concern cohomology.

Here is the distinction between the two tests in genus 24.
Gluing two elliptic curves at 23 pairs of points detects \(I,2T_2\)
for degrees two and three on \(S_{24}\). They are independent since
\(a_1(\Delta^2)=0\) and \(a_1(T_2\Delta^2)=1\). This already proves the
two-class assertion without the genus-two inputs below. The operator
space has only two dimensions. Gluing two genus-two curves at 21 pairs
instead uses \(S_{22}\ni\Delta E_4 E_6\) and produces
\((\Delta^2)^2\), which first sees degree four.

## Inputs and comparison

Use the all-homomorphism classes \(Z_{g,d}\) of
[the ambient dimension theorem N3](PRIMITIVE_ELLIPTIC_PERIODS.md).
[García–Greer–Iribar López (GGL), v1, Theorem D and its proof](https://arxiv.org/pdf/2611.37860#page=26)
give
\[
 H_{g,d}=\mathrm{Tor}^*Z_{g,d},\qquad
 \mathrm{Tor}^* Z_{g,0}=\mathrm{Tor}^* Z_{g,1}=0 .
 \tag{2}
\]
On a smooth curve the identification sends \(u:E\to J(C)\) to the
Abel map followed by \(u^\dagger\), its polarized adjoint. Changing
the base point translates the target. Conversely pullback of line
bundles recovers \(u\). This is the smooth restriction of
[Greer–Lian, Proposition 3.12](https://arxiv.org/pdf/2404.10826#page=12),
with a base point chosen locally. The smooth Hurwitz space has
the expected dimension \(2g-2\), so the pullback counts the ordinary
class. The two vanishings use tautological vanishing and the impossibility
of degree one. Theorem D gives \(V_g\subset D_{2g}\) directly. N3
identifies the domain of the Torelli restriction with \(M_{2g}^\vee\)
and is needed only for assertions about that domain.

[Lian, v3, §5.1, Lemmas 5.2–5.4 and Proposition 5.1](https://arxiv.org/pdf/2101.11050#page=15)
obtains a sum of products of two isogeny correspondences in the
weight-twelve test. [Arena et al., v2, Fact 2.1 and Theorem B](https://arxiv.org/pdf/2402.03874#page=12)
use holomorphic forms to retain a diagonal contribution on the open
moduli space for double covers. We compute the isogeny test **on a
family of smooth curves**. Unequal rates of smoothing exclude every
elliptic lattice that runs out the cusp. All remaining maps are counted
on the abelian part, so one need not assume any extension of the
admissible-cover intersection formula or of Chow excision to cohomological
relations. Alternation will retain the cusp-form contribution even when
the vertices have genus two.

## The two-vertex test

Let \(h,h'\in\{1,2\}\), let \(k\ge3\) be odd and put
\[
 r=k-1,\qquad g=h+h'+r .
\]
Use \(B_1=\mathcal A_1\) and \(B_2=\mathcal M_2\), the open complement
of the product divisor in \(\mathcal A_2\) by genus-two Torelli.
On each base write \(C_h\) for the universal curve and \(\mathbb V_h\) for
its \(H^1\), identified with \(H^1\) of its Jacobian. We use the same
notation for the system on \(\mathcal A_h\). The origin on the elliptic
curve is auxiliary. Write \(X_h=C_h^k\) for the fibre power and \(U_h\)
for the locus of pairwise distinct points. Set \(X=X_h\times X_{h'}\),
\(U=U_h\times U_{h'}\).

Let \(F_{h,a}\) parametrize \(u:E\to J(C)\) of positive polarization
degree \(a\), for \(C\) over \(B_h\), with maps \(p\) to \(B_h\)
and \(t\) to \(Y=\mathcal A_1\). Write \(\widehat F_{h,a}\) for the
same space over all of \(\mathcal A_h\). The map \(p\) is proper with
finite fibres by [Greer–Lian, Lemma 3.4](https://arxiv.org/pdf/2404.10826#page=7)
and the marked lattice description below. Locally with \(E\) recorded
a branch is the choice of its complex structure and that on the
symplectic complement. Thus \(t\) is smooth of relative dimension \(h-1\).
Define
\[
 R_{h,a}(\alpha)= t_!\big((\operatorname{Sym}^r u^*)p^*\alpha\big)
       \quad\text{in } L_r=H^1_!(Y,\operatorname{Sym}^r\mathbb V_1),
 \qquad
 \alpha\in H_c^{2h-1}(B_h,\operatorname{Sym}^r\mathbb V_h).         \tag{3}
\]
Here integrate with compact supports, then take the image in ordinary
cohomology. Tate twists in pairings are suppressed. The induced cup
pairing on \(L_r\) is perfect. Indeed cup of two compact classes
factors through this image on each side by duality. Use \(\widehat R\)
on the full base.

**Proposition H2 (Smooth test).**
For any two compact classes as in (3) the series
\[
 \sum_{a,b\ge1}\langle R_{h,a}(\alpha),R_{h',b}(\beta)\rangle
                     q^{a+b} \quad\text{belongs to } V_g .        \tag{4}
\]

### The limit of the periods

Glue \(x_i\) to \(y_i\) for the \(k\) ordered pairs on \(U\).
Let \(b:P\to U\) be the product of the unit circles of the smoothing
lines \(N_i=T_{x_i}C\otimes T_{y_i}C'\). The maps from this link to
\(\mathcal M_g\) smooth all nodes. For precision, use orbifold charts
or finite level and transfer. Choose positive, rationally independent
\(\ell_i\in(1,3/2)\). On compact subsets take radii
\(\exp(-2\pi s\ell_i)\) for \(s\) sufficiently large. One may use a
smooth exponential map for the labelled gluing immersion from
\(\mathcal M_{h,k}\times\mathcal M_{h',k}\) with a complex linear
normal splitting. Pull it back to \(U\) by forgetting auxiliary origins.
The ordered components orient every seam. In local plumbing coordinates
each parameter is a nonzero factor times its prescribed normal component
plus \(O(\|\mathrm{normal}\|^2)\). The error divided by *any* radius
tends uniformly to zero. This also constructs a global map by letting
the initial \(s\) be a continuous sufficiently large function on the
base, using a locally finite cover. Increasing it on any compact test
is a homotopy through smooth curves.

Choose the graph cycles \(e_i-e_k\), \(1\le i\le r\), and use the seam
lattice as the last \(r\) real periods. With \(v_i\) the coordinate
columns and \(v_k=-\mathbf1\), put \(Q=\sum\ell_i v_i v_i^t\).
On compact lifts in local markings the periods have the form
\[
 \Omega_s=\begin{pmatrix}T_s&Z_s\\ Z_s^t&W_s+i s Q\end{pmatrix},
 \qquad (T_s,Z_s,W_s)\longrightarrow (T,Z,W),                    \tag{5}
\]
where \(T\) represents \(A=J(C)\times J(C')\) and the columns of \(Z\)
modulo periods are
\[
 z_i=([x_i-x_k],[y_k-y_i])\in A,\qquad 1\le i\le r .
\]
Indeed the graph block has logarithmic part
\(\sum v_i v_i^t\log(t_i)/(2\pi i)\) for node parameters \(t_i\).
See [Amini–Bloch–Burgos Gil–Fresán, Propositions 3.4–3.5, Theorem 5.6 and (5.14)–(5.17)](https://arxiv.org/pdf/1512.04862#page=35).
In particular the shared last seam contributes to off-diagonal entries.
To see the constants and phases, normalize stable differentials by
component \(A\)-periods and seam periods. These functionals remain
invertible at zero by residues and normalization on the components.
In a plumbing \(zw=t_i\) write a differential as \(H(z,w)\,dz/z\).
Its constant Laurent coefficient is the seam integral divided by
\(2\pi i\). The other terms integrate across the neck with holomorphic
remainders by integrating positive powers of \(z\) and \(w\) separately.
The component differentials have zero residues. Their integrals over
the graph cycles give the two oppositely oriented paths displayed above.
This proves (5) with continuous local logarithms on the link.

For \(R\) large replace \(T_s,Z_s,W_s\) at \(s=R\) by their limits,
keeping \(i RQ\) fixed. This is a homotopy in \(\mathcal A_g\).
Use the matrices \(\Omega_s-i(s-R)Q\) for \(R\le s\le\infty\),
with the correction placed only in the last block. They are positive
in imaginary part by the Schur complement on each compact test.
The changes of marking fix each oriented seam, hence commute with
these translations. Indeed the translations are sums of the commuting
symplectic transvections along those seams with complex parameters.
The fractional linear identities hold also for complex parameters
where defined. Thus the homotopy descends. The limiting pair \(T,Z\)
is independent of the angles as a point of the \(r\)-fold universal
abelian variety.

### Which elliptic maps can occur

Over the universal \(r\)-fold power in dimension \(h+h'\), take the
incidence of all degree-\(d\) maps \(u:E\to A\) satisfying
\[
                         u^\dagger z_i=0\quad(1\le i\le r).      \tag{6}
\]
Push the fundamental class forward and pull it back using \(T,z_i\)
on **all** of \(X\). Denote the class by \(J_d\), of codimension
\(h+h'-1+r=g-1\). If \(j:P\to\mathcal M_g\) is the smoothing above,
then
\[
                         j^*H_{g,d}=b^*(J_d|_U).                 \tag{7}
\]
We give the lattice argument, including the exclusion that fails for
a single degenerating period.

On marked charts a map up to source isomorphism is a rank-two
sublattice on a complex line. Quotienting the line by that lattice
recovers its source even for nonsaturated lattices. The stabilizer
over the marked target is trivial. On compact charts only finitely
many labels occur, since the polarization area \(d\) bounds the
integral exterior product in any fixed Euclidean norm. A fixed
symplectic plane being complex is a smooth branch given by the
off-block equations in an adapted real symplectic basis.

Use labels \((a,m;c,n)\) for the vector \((a,m)+\Omega(c,n)\)
at the endpoint of (5), with \(m,n\) the last \(r\) entries.
For \(\Omega=X_0+iY_0\) the squared norm is
\[
 (A_0+X_0 B_0)^tY_0^{-1}(A_0+X_0 B_0)+B_0^tY_0B_0,\qquad
 A_0=(a,m),\quad B_0=(c,n).
\]
By block inversion its square root is comparable, uniformly on
compact lifts, to
\[
               |a|+|c|+R^{-1/2}|m|+R^{1/2}|n|.
\]
If there are lattices with nonzero last imaginary projection for
arbitrarily large \(R\), pass to such a sequence and take a reduced
basis \(v,w\), shortest first. The product of lengths is at most
\(2d/\sqrt3\), since the metric area on a complex line is \(d\).
Thus \(v\) has bounded length, \(n(v)=0\), and \(n(w)\ne0\).
It follows that \(\|v\|=O(R^{-1/2})\), so \(v\) is a pure seam
\(m\ne0\). Both \(m,n(w)\) are bounded integral vectors, hence fixed
after passage to a subsequence. The real plane is spanned by \(v,iv\).
Taking imaginary parts shows that \(n(w)\) is proportional to the
last block of \(Y_0^{-1}(0,m)^t\), which after multiplying by \(R\)
tends to \(Q^{-1}m\). Therefore \(Qn(w)\) is parallel to \(m\).

This is impossible. Wedge the sum defining \(Qn(w)\) with \(m\)
and use rational independence of the \(\ell_i\). Every \(v_i\) with
\(v_i^t n(w)\ne0\) must be parallel to \(m\). There are at least two
nonparallel such columns, either two coordinate columns or one and
the all-ones column. Here \(r\ge2\) is essential.

For lattices with \(n=0\), projection to the first block preserves
area and identifies the lattice with that of an elliptic map into
\(A\). Write \(Z=X_1+TY_1\) in real Betti coordinates. The last
coordinates minus \(Y_1^t\) times the projected complex vector are
\[
                    m+X_1^tc-Y_1^ta .
\]
They are real on both basis periods. A complex linear map on the
projected line real on a real basis is zero. Thus a lift exists
exactly when \(Y_1^ta-X_1^tc\) is integral on the lattice. These
are (6) by polarization adjunction, and the lift is unique. All
components of the kernels occur. On the projected branch the two
periods have nonreal ratio \(\tau_E\). Each remaining period equation
takes the two real discrepancies to their difference with multiplier
\(\tau_E\), of real rank two. Equivalently (6) consists of \(r\)
submersive complex equations on the independent point variables.
They give the reduced branch with complex orientation.

In particular on a neighbourhood of each compact test at large
height the ambient branches are the inverse images of (6) by the
projection forgetting the last block. This comparison is before
pullback to the curves, so no transversality of the map from \(X\)
is presumed. More explicitly, on the marked space of matrices with
the seam lattice fixed this projection is a holomorphic submersion
to the universal power, taking the cross columns modulo periods.
A change of symplectic basis fixing the seams changes the projected
marking and adds periods to the columns. This follows by taking
the symplectic quotient by the seams and changing lifts of the dual
graph paths by cycles in the seam orthogonal. The branch comparison
therefore descends, with multiplicity one, by naturality of Thom
classes under a submersion. One may work on the quotient by the
integral pointwise stabilizer of the seams, with the open condition
that no branch with nonzero last imaginary projection occurs.
Local finiteness makes this open and the homotopy endpoint lies
there. Pull back along that endpoint and apply (2). Every homology
cycle has compact support, so this proves (7) for each \(d\).

### Recovering a class from the link

Set \(m_0=2g-2\). Suppose a finite combination of the \(H_{g,d}\)
is zero, and let \(J\) be the same combination of the \(J_d\).
It has weight \(m_0\) as an algebraic class. Replace each circle
by its algebraic punctured line bundle, which retracts to the circle.
The Gysin sequence and strictness of weights give
\[
 W_{m_0} H^{m_0}(P)=
 W_{m_0} H^{m_0}(U)\Big/
 \sum_i c_1(N_i) W_{m_0-2} H^{m_0-2}(U).
 \tag{8}
\]
Indeed for one punctured line the next term
\(H^{m_0-1}(U)(-1)\) has weights at least \(m_0+1\).
Repeat in both relevant degrees, since all the intermediate bases
are smooth. Here \(W\) is the increasing weight filtration.
By (7), \(J|_U\) is in this ideal. Lowest weights on \(U\) lift to
\(X\) by using a smooth proper compactification and the lowest-weight
image theorem, as in [Arena et al., §2](https://arxiv.org/pdf/2402.03874#page=10).
The line classes extend as minus the sums of the two relative
canonical classes in the indicated slots.

Take the sign projector on each set of \(k\) slots independently.
The kernel of \(H^*(X)\to H^*(U)\) dies under this double projection.
Indeed stratify the collision locus by the two equality partitions.
On each stratum some transposition fixes every point, and fixes
the stratum. Its Borel–Moore homology and the sum over its orbit
therefore have zero double sign part by induction of representations.
Filter by the number of distinct points and use localization and
duality. This also handles intersections of collision divisors.

After alternation on each factor, evaluate the last slot at the
origin or at a Weierstrass section, then project the first \(r\)
slots to the negative eigenspaces of inversion or the hyperelliptic
involution separately. For genus two one can order the six Weierstrass
points by finite étale base change throughout this step. This pullback
is injective by transfer. The relative canonical class at genus one
vanishes rationally since the discriminant trivializes the twelfth
power of the Hodge line. At genus two the class on the universal
curve is twice the chosen section. Indeed \(K_C\sim 2w\) fibrewise,
so the difference comes from the base, whose rational Picard group
is zero. With the six points labelled this base is a finite gerbe
over \(\mathcal M_{0,6}\) by the double-cover description, and fixing
three labels exhibits the latter as a principal open of affine space.
Consequently evaluation kills a canonical class in the last slot.
In any other slot its product with an arbitrary class is pushed from
the fixed Weierstrass section by the projection formula and dies under
the negative projector. The ideal is stable under permutation if
enlarged to the ideal of the individual canonical classes. Thus the
indicated operation annihilates \(J\).

The negative eigenspace in each curve fibre is precisely \(H^1\).
After the projections the Leray sequence has a single fibre row,
of degree \(r\) per factor. Sign on the retained slots is ordinary
symmetry of the \(H^1\) tensors by the graded permutation rule.
Take base bidegree \((2h-1,2h'-1)\). We obtain a vanishing in
\[
 H^{2h-1}(B_h,\operatorname{Sym}^r\mathbb V_h)\otimes
 H^{2h'-1}(B_{h'},\operatorname{Sym}^r\mathbb V_{h'}).             \tag{9}
\]
The computation below is intrinsic on the original bases, so equality
after the labelling cover suffices.

### Counting the contributions

Pull the elliptic map incidence back to the product abelian variety
\(J(C)\times J(C')\). A map is a pair \((u,u')\) from a common elliptic
curve, with degrees \(a+b=d\). If a projection is zero the class is
independent of every marking on that factor and its sign part is zero.
In detail, pull back first in the base with the point variables still
free. The zero projection imposes no conditions on the corresponding
base factor. The excess normal bundle for this branch depends only on
the base and the elliptic map. This follows directly by taking the
off-block equations between its plane and the unused factor, which
vanish identically on the product. The equations (6) remain submersive
in the other point variables. Thus even the excess contribution pulls
back from the space forgetting the unused markings.

When \(a,b>0\) the base branch is
\[
                        F_{h,a}\times_Y F_{h',b}.
 \tag{10}
\]
It is transverse. In local markings the equations with \(E\) recorded
say separately that both component maps are complex linear. Each
condition is regular and the two restrictions to \(Y\) are smooth.
Equivalently the base intersection has smooth scheme structure by
this fibre product and codimension
\((2h-1)+(2h'-1)-(h+h'-1)=h+h'-1\), exactly the ambient codimension.
Here \(\dim B_h=2h-1\) for the two allowed genera. These are ordered
components and the isomorphism of elliptic sources is included in
(10). The stack fibre product therefore counts each actual map once,
also for \(a=b\). For example, on fixed marked targets the two
identifications differing by source inversion give the two relative
signs. Simultaneous inversion gives the same lattice. Neither operation
introduces a degree-dependent stabilizer.

Over (10) the remaining class is the pullback of the relative
diagonal of \(E^r\) by the two lists of differences
\(\phi(x_i)-\phi(x_k)\) and \(\phi'(y_i)-\phi'(y_k)\), with
\(\phi=u^\dagger\circ\mathrm{Abel}\) and likewise for \(\phi'\).
Only its fibre degree \(2r\) contributes. Indeed after last-slot
evaluation and the odd projections the relative system has just
that row, and the base Gysin from (10) commutes with these operations
by base change along curve bundles. Thus the relative class of
degree \(2r\) after projection is determined by its restriction to
each fibre.

On one side the pullback of a degree-one class \(\xi\) in coordinate
\(i\) is \((\phi^*\xi)_i-(\phi^*\xi)_k\).
After permuting slots and evaluating the last, the map between
the \(r\) difference coordinates has determinant the sign of the
permutation, since it is the standard representation on differences.
Projecting to one degree per retained slot and symmetrizing the
coefficient tensors gives this determinant times their symmetric
product. To see it, expand the \(r\) degree-one factors. Only
bijections to the retained slots survive, with their exterior signs.
This proves that alternation preserves the answer with the last
slot fixed. A term with two classes from one difference coordinate
has repeated rows and dies. Thus only the \(H^1\otimes H^1\) term of
each elliptic diagonal survives. The resulting tensor is the inverse
symplectic pairing on \(\operatorname{Sym}^r H^1(E)\) transported by
the two \(\phi^*\)'s, up to a common nonzero sign from ordering factors.
Indeed the tensor power of the inverse pairing followed by the two
symmetrizers is the inverse of the restricted pairing on symmetric
tensors.

The adjoint of \(\phi^*\) for the intersection forms is \(u^*\).
Pairing (9) with \(\alpha\otimes\beta\) and integrating over (10)
therefore gives (4) coefficient by coefficient up to that common
sign, by fibre integration over \(Y\). There is no factor depending
on either degree. Compact supports in the two bases suffice because
the maps to those bases are proper and the diagonal of \(Y\) is proper.
Every finite relation is annihilated, so these numbers define a
linear functional on the span, which extends to the full group.
This proves H2.

## The elliptic vertices

By Eichler–Shimura, \(L_r\) has holomorphic and antiholomorphic
summands \(S_{r+2}\) and its conjugate, paired perfectly. We also use
\[
 \operatorname{Gr}_{r+1}^W H_c^1(Y,\operatorname{Sym}^r\mathbb V_1)
       =L_r,
 \tag{11}
\]
since the kernel has weight zero. See [Petersen, §5, p. 1215 and
Theorem 6.2](https://msp.org/ant/2012/6-6/ant-v6-n6-p05-s.pdf#page=18)
and [Sweeting, §3.7](https://arxiv.org/pdf/2211.10838#page=13).
For the holomorphic summand one can use
\(f(\tau)d\tau\wedge dz_1\wedge\cdots\wedge dz_r\)
on the elliptic power. Its squared integral is proportional to the
Petersson integral with density \((\Im\tau)^r\,dx\,dy\). Thus it extends
across a smooth normal crossings compactification by the Laurent
criterion for a square-integrable top form. This is the component
used in holomorphic-form detection.

For \(h=1\), (3) acts by \(T_a\) on this summand. Indeed fixing the
source of \(u\) and summing pullbacks over quotients of degree \(a\)
gives the maps
\[
 (\tau,z_i)\longmapsto
 \left(\frac{A\tau+B}{C\tau+D},\frac{a z_i}{C\tau+D}\right),
 \quad \begin{pmatrix}A&B\\C&D\end{pmatrix}
 \in \mathrm{SL}_2(\mathbb Z)\backslash\mathrm{Mat}_2(\mathbb Z)_{\det=a}.
\]
These are all index-\(a\) lattice choices, including noncyclic ones.
The differential gives \(a^{r+1}(C\tau+D)^{-r-2}\), as in
[Lian, Lemma 5.4](https://arxiv.org/pdf/2101.11050#page=17).
This is the classical normalization \(a_1(T_a f)=a_a(f)\).
The conjugate action is the same in a real eigenbasis.

**Corollary H2a (The first two degrees).**
In every even genus with \(s_g\ge2\), in particular in genus 24,
\(H_{g,2}\) and \(H_{g,3}\) are linearly independent on smooth curves.

For \(h=h'=1\), \(r+2=g\). Taking opposite signs at the two
vertices yields the matrix coefficients of
\[
                         G_d=\sum_{a+b=d,\ a,b>0}T_a T_b,        \tag{12}
\]
by self-adjointness, or by pairing opposite lines for the same
normalized eigenform. The latter choice gives \(f^2\) after rescaling.
In particular \(G_2=I,\ G_3=2T_2\). If a linear combination of
the two classes is zero, all matrix coefficients of the corresponding
combination of these operators vanish. Applying \(a_1\) gives the
same combination of \(a_1,2a_2\), independent for \(s_g\ge2\)
by the unit triangular cusp basis below. In genus twelve
the test gives exactly \(\Delta^2\), agreeing with GGL Corollary D.2.

**Corollary H3 (Odd degrees in even genus).**
For even \(g\) the elliptic-vertex test has rank exactly \(s_g\).
The \(s_g\) classes of degrees \(3,5,\ldots,2s_g+1\) are independent.

Indeed all operators lie in the Hecke algebra of dimension \(s_g\).
[The odd coefficient theorem HS1](HECKE_EIGENFORM_SQUARES.md)
gives the matching minor. This additional conclusion uses the
integral factorization in BC1. It is unnecessary for H1.

## The genus-two vertices

Fix \(r>0\) even. The content of the next assertion is that a
single elliptic eigenline can carry a whole space of scalar series.
For \(f\) a normalized eigenform of weight \(r+2\), write \(e_f^\pm\)
for nonzero vectors on its two lines in \(L_r\).

**Proposition H4 (Genus-two periods).**
For each such \(f\) and either sign the set of series
\[
 \sum_{a\ge1} R_{2,a}(\alpha)q^a=F(q)e_f^\pm
 \tag{13}
\]
obtainable with compact support on \(\mathcal M_2\) consists of all
\(F\in D_{r+4}\). With hats and compact support on \(\mathcal A_2\)
it consists of all \(F\in S_{r+4}\).

### Modularity with coefficients

First work on \(\mathcal A_2\). The series of \(\widehat R_{2,a}\)
has weight \(r+4\) and is cuspidal. Here are the details of the
coefficient adaptation of [Greer–Lian, v4, §5, Propositions 5.1 and
5.3](https://arxiv.org/pdf/2411.00957#page=11).
Use the lattice
\[
 W=\operatorname{Hom}(M,\Lambda),\qquad
 M=\mathbb Z^2,\quad \Lambda=\mathbb Z^4,\qquad
 Q_W(x)=\langle x e,x f_0\rangle_\Lambda
\]
for a symplectic basis \(e,f_0\) of \(M\), with both lattices
unimodular symplectic. This quadratic lattice is four hyperbolic
planes. Use [Funke–Millson, Theorem 1.1, Definition 3.12, §4 and
Theorems 7.5–7.6](https://arxiv.org/pdf/math/0408050#page=36)
with signature \((4,4)\), Siegel degree one and partition \((r)\).
There is one nonzero row, giving cuspidality, and the weight is
\(\dim W/2+r\). The hyperbolic exception of Remark 7.4 does not
apply. Use the full lattice sum on a neat orthogonal cover, summing
the congruence cosets of §7 if necessary. The modular level is one.
Translation fixes the lattice Schwartz function since the norm is
integral and Fourier transform fixes it by self-duality with split
Weil index one. These give the two generators in the theta
transformation of Proposition 7.1. All comparisons can be made after
passing to compatible neat levels on the two symplectic factors and
descending by transfer.

On \(Y\times\mathcal A_2\) the negative four-plane consists of the
antilinear maps, the positive one of the complex linear maps.
Orthogonality of \(x\) to the negative plane is exactly the condition
for \(u\) with lattice map \(x\). At \(Q_W(x)=a>0\) this condition
is transverse. In coordinates adapted to the image line, varying the
surface complex structure evaluates a symmetric complex two-by-two
infinitesimal variation on the first basis vector, surjecting to
\(\mathbb C^2\). The orientation comparison is constant by real
symplectic changes and positive scaling. Count marked vectors,
including both signs before taking the quotient. Equivalently a
fixed degree contributes the sum of the Thom classes of all local
branches over a marked target and source. Quotient by the two
marking groups gives exactly the stack convention of (3).

The coefficient on this orthogonal cycle is the harmonic projection
of \(x^{\otimes r}\). Symmetrize separately on the two tensor factors
of \(M^\vee\otimes\Lambda\). Every inserted inverse metric is killed
since it is alternating in each factor separately. The projection
therefore gives \(\operatorname{Sym}^r x\), or on cohomology the
contraction \(\operatorname{Sym}^r u^*\), with no division by a power
of \(a\). Pairing the pulled-back class with two compact inputs
gives exactly the pairing of \(\widehat R_{2,a}\) with the elliptic
input, up to a single nonzero normalization. This proves modularity
in \(L_r\) by its perfect pairing.

### The periods at level one

We spell out the passage from the tower of levels to all degrees.
The main input is [Sweeting, v3, Theorem 7.2.7 and proof,
pp. 36–37](https://arxiv.org/pdf/2211.10838#page=36).
For each normalized level-one eigenform \(l\) of weight \(r+4\)
take the pair \((l,f)\) over \(\mathbb Q\). Use unitary normalization,
trivial central characters and complex coefficients. The weights
\(m_1=r+4,m_2=r+2\) have equal parity and \(m_1=m_2+2\ge4\).
Formula (5.8) gives \((\ell_1-3,\ell_2-3)=(r,0)\), exactly the
symmetric power on the surface. The elliptic coefficient is the
same symmetric power. Similitude twists used for the tower are
trivial on the symplectic groups at fixed level.

We use the following precise facts.

1. For the generic packet (empty set of places), the finite
   representation \(\Pi_{l,f}\) has a spherical line at full level
   and contributes two lines in compactly supported middle degree,
   mapping isomorphically to the corresponding interior lines.
   See [Petersen, v5, §4.3.4 and Proposition 4.2](https://arxiv.org/pdf/1310.2508#page=14)
   for the completely unramified case \((a,b)=(r,0)\), including
   the finite place two, and [Sweeting, §§5.2–5.3, Theorem 5.2.2
   and Propositions 5.3.2 and 5.3.4](https://arxiv.org/pdf/2211.10838#page=18).
   For fixed \(f\) the finite representations are inequivalent
   for different \(l\). Their unramified spin parameters are the
   direct sums for \(l\) and \(f\), so equality would identify the
   \(l\) parameters and hence all their Fourier coefficients.
2. On these representations the product cycle of
   [Sweeting, (7.9)–(7.10) and Definition 7.2.2](https://arxiv.org/pdf/2211.10838#page=33)
   restricts a surface test to the ordered product and projects its
   coefficient to the first elliptic factor. It integrates out the
   second. On the tower its pairing with elliptic cusp tests is zero
   for an eigenrepresentation other than \(f\). For \(f\) the map
   factors as a nonzero linear map on the finite-adelic smooth
   representations tensored with a surjection on the
   cohomological multiplicity spaces, by Theorem 7.2.7. The latter
   spaces have dimension two on both sides. In particular for either
   prescribed output line choose a preimage under this surjection.
   The tensor assertion matters here, as the same choice works
   for all finite translates.

Choose the resulting full-level compact test \(\alpha_l\) using a
nonzero spherical vector, and let \(\beta_f\) be a spherical compact
elliptic test pairing with the prescribed output line. Use the dual
elliptic representation here, identified by polarization and the
trivial central character as in Sweeting, Proposition 7.2.5(2).
The translates
of the product period, restricted to the tests
\(\alpha_l\otimes\beta_f\), span their entire dual. Indeed if a
nonzero combination were annihilated by all translates, its orbit
under the two finite adelic groups would still be annihilated by the
original period. This orbit spans the direct sum of the irreducible
summands appearing in the combination. They are pairwise inequivalent,
and each nonzero component generates its summand. This contradicts
the nonzero finite factor on each. We are translating **tests** in
the direct limit. This requires neither smoothness of a functional
on that limit nor a nonzero value on any particular spherical pair.

We next show why the translated periods on spherical tests are
precisely accounted for by elliptic maps and ordinary elliptic Hecke
operators. Write \(G=\mathrm{GSp}_4\times\mathrm{GL}_2\),
\(K=\mathrm{GSp}_4(\widehat{\mathbb Z})\times
\mathrm{GL}_2(\widehat{\mathbb Z})\).
The subgroup \(H=\mathrm{GL}_2\times_{\mathbb G_m}\mathrm{GL}_2\)
acts on the two planes of the product with the same determinant,
and on \(M\) by the first factor. Write \(i:M\to\Lambda\) for the
first inclusion.

*An orbit at level one.* A rational injection \(x:M_\mathbb Q\to
\Lambda_\mathbb Q\) with positive multiplier defines the period
over complex structures making \(x\) complex linear, modulo its
integral stabilizer in \(\mathrm{Sp}_4\times\mathrm{SL}_2\).
Use the coefficient \(\operatorname{Sym}^r x^*\). Clearing a scalar
to give integral entries of content one only rescales this period.
Let \(L\) be the saturated image lattice and \(L'\) its integral
orthogonal complement. If \(L\) has area \(j\), then \(L'\) also
has area \(j\) and the overlattice \(\Lambda\) is obtained from
\(L\oplus L'\) by the graph of an anti-isometry of discriminant
groups \((\mathbb Z/j)^2\). Indeed restriction from the unimodular
lattice surjects onto each dual since each sublattice is primitive.
Modulo the direct sum these two maps are injective as well, and
integrality gives the opposite pairings. Reduction
\(\mathrm{SL}_2(\mathbb Z)\to\mathrm{SL}_2(\mathbb Z/j)\) is
surjective by elementary matrices and Chinese remaindering.
Consequently all such gluings are equivalent, and the plane
stabilizer induces all of \(\mathrm{SL}_2(\mathbb Z)\) on \(L\)
by matching any action on its discriminant by one on the complement.
Ordinary Smith reduction now classifies the content-one maps
by \(j\) and the elementary divisors \((1,t_0)\) into \(L\).
The bases can be oriented because the multiplier is positive.

*Comparison with the translated integral.* For a finite translate
\(g_f=(g_4,g_2)\), integrate (7.10) of Sweeting at a sufficiently
small compact open level of \(H\). On a connected component with
finite representative \(v\in H(\mathbb A_f)\), choose positive
rational similitudes \(s_i\) with \(s_i v_i g_i=k_i\in K_i\),
where \(v_i\) are the two images in \(G\). To see this, the lattice \(v_i g_i\widehat{\mathbb Z}^{\,i}\cap\mathbb Q^i\)
becomes unimodular symplectic after dividing the pairing by the
positive rational generator of its content ideal, as can be checked
locally. Choose a symplectic basis. The maps of symmetric domains
are now the product and its first projection transformed by \(s_4,s_2\).
The rational injection on this component is
\[
               x_v=s_4 i s_2^{-1}
                   = k_4 g_4^{-1} i g_2 k_2^{-1}.             \tag{14}
\]
The domain group has finite index in the integral stabilizer of
\(x_v\). Indeed the rational positive stabilizer is the conjugate of
\(H(\mathbb Q)^+\) since the map determines the action on its
first plane, and the two compact open conditions are commensurable.
The coefficient is the transported projection in (7.9), hence a
scalar times \(\operatorname{Sym}^r x_v^*\). Concretely, the
projection on the original inclusion is restriction of covectors
up to a fixed nonzero scalar by (7.9). For even \(r\), Sweeting,
§§2.1.4 and 3.6.1, uses the extension with trivial central character,
\(\rho_i(s)=\nu_i(s)^{r/2}\operatorname{Sym}^r((s^{-1})^*)\)
where \(\nu_i\) is the symplectic multiplier. Hence
\[
 \rho_2(s_2)\operatorname{Sym}^r(i^*)\rho_4(s_4)^{-1}
 =(\nu_2(s_2)/\nu_4(s_4))^{r/2}\operatorname{Sym}^r(x_v^*).
\]

All components have the same rational multiplier ratio, content
and Smith data by (14) at every prime. In fact one can take \(v\)
in the integral maximal compact of \(H\) since the two rank-two lattices
have the same area ideal, so their two positive rational basis
changes have the same determinant. Hence each \(s_i\) has a fixed
positive multiplier, determined by \(g_i\). All component integrals
are positive covering and volume multiples of the same orbit
period times a common nonzero scalar. Conversely, for any rational
\(x\) as above, extend it to a rational similitude \(s_4\) by
choosing a basis of the complementary rational plane of the required
area. Take \((g_4,g_2)=(s_4^{-1},1)\). Formula (14) then gives
precisely this orbit up to scalar. This proves both directions
of the comparison.

*Removing the Smith condition.* Let \(P_j\) be the transform (3)
on the full surface base with \(u\) an embedding of polarization
degree \(j\). Factor each map uniquely through its image. The
content-one orbit \((j,t_0)\) first applies \(P_j\), then takes the
cyclic isogeny correspondence of degree \(t_0\) on the elliptic
output. Indeed on the fibre product the coefficient is the composite
pullback by functoriality. The stabilizers are those of this
factorization, since the image and its inclusion are intrinsic.
Denote by \(T_t^{\rm cyc}\) this elliptic correspondence. On \(L_r\)
we have
\[
 T_t=\sum_{c^2\mid t}c^r T_{t/c^2}^{\rm cyc},\qquad
 \widehat R_{2,a}=\sum_{jt=a} T_t P_j .                        \tag{15}
\]
For the first identity divide the map by its content \(c\), which
scales its coefficient by \(c^r\). The second uses all isogenies.
Both formulas invert recursively from index one.

Consequently on the chosen tests the only elliptic outputs are on
the specified line for \(f\), since every orbit integral is a
translated one up to scalar. Every \(T_t^{\rm cyc}\) acts on that
line by a scalar. Conversely the separating translates are therefore
in the span of the \(P_j\) rows on these tests, equivalently of
the \(\widehat R_{2,a}\) rows. The resulting \(s_{r+4}\) scalar
series indexed by \(l\) are independent. By modularity they fill
\(S_{r+4}\). This also covers a zero-dimensional cusp space.

### Removing the product divisor

Let \(D=\operatorname{Sym}^2\mathcal A_1\) be the decomposable
divisor, with the stack quotient convention. The map
\[
 H_c^3(\mathcal A_2,\operatorname{Sym}^r\mathbb V_2)
 \longrightarrow H_c^3(D,\operatorname{Sym}^r\mathbb V_2)
\]
is restriction. On the ordered cover decompose the coefficient by
symmetric powers of the two summands. In degree three the only
possibilities are compact degrees \((1,2)\) and \((2,1)\). Degree
two vanishes for every nonconstant symmetric power by duality and
absence of invariants. Since \(r>0\), taking swap invariants leaves
exactly one copy of
\(H_c^1(Y,\operatorname{Sym}^r\mathbb V_1)(-1)\).
The identification projects to the first coefficient and integrates
over the second curve. This is precisely the degree-one transform
before passing to the interior: a degree-one map singles out the
first factor of the ordered product.

If the series on the full base has \(a_1=0\), the restriction
vanishes on \(\operatorname{Gr}_{r+3}^W\) by (11). The compact-support
sequence for the complement stays exact on this graded piece.
Thus the test lifts from \(B_2\) modulo weights at most \(r+2\).
Those lower weights map to zero under every \(\widehat R_{2,a}\).
Indeed pullback and the coefficient map preserve weights and
integration along a smooth relative curve takes the result to
\(H_c^1(Y,\operatorname{Sym}^r\mathbb V_1)(-1)\), whose interior
quotient has weight \(r+3\) with the twist. All these operations
are algebraic. Equivalently realize the symmetric powers in the
fibre powers of the abelian schemes by the degree-one projectors
and symmetrization and use the ordinary mixed Hodge operations
there. Extension by zero commutes with (3) by proper pullback and
composition of integration with compact supports. Conversely there
are no degree-one embeddings over \(B_2\). This proves H4.

## Ranks and remaining relations

For odd \(g\) use \((h,h')=(1,2)\), \(r=g-3\).
For each normalized \(f\in S_{g-1}\), take the elliptic test
on one line and (13) on the opposite line. Their pairing gives
\(fD_{g+1}\) in (4). For even \(g\) use \((2,2)\), \(r=g-4\).
Whenever \(D_g\ne0\) we have \(s_{g-2}>0\) by the dimension formula.
Fix a single normalized \(f\in S_{g-2}\) and use opposite lines
in (13). This gives all of \(D_g D_g\), including squares since
the two tests have opposite signs. The pairing is nonzero on
opposite lines by elliptic duality. In the low genera for which
the indicated \(r\) is too small the corresponding product space
is zero. This proves the inclusions of H1.

For clarity, write \(w=12m+t\) for even \(w\ge0\), with
\(t=0,4,6,8,10,14\). If \(m\ge0\) use the basis
\[
  G_t\Delta^i(E_4^3)^{m-i},\quad 0\le i\le m,\qquad
  G_t=1,E_4,E_6,E_4^2,E_4E_6,E_4^2 E_6
\]
respectively. This follows from the level-one ring and
\(E_6^2=E_4^3-1728\Delta\). The orders are exactly \(i\).
For \(w=2\) take the empty basis. A product of two nonempty
intervals of this basis spans the sum interval, since the common
factor is fixed and distinct orders give independence. In particular
the following lower bounds certify consecutive independent degrees.

* If \(g\) is even and \(s_g\ge1\), the rank is at least \(2s_g-1\).
  For \(s_g=1\) use degree two. Otherwise (12) covers degrees two
  and three and \(D_gD_g\) gives leading orders \(4,\ldots,2s_g\).
  Thus the initial degrees \(2,\ldots,2s_g\) are independent.
* If \(g\) is odd, \(s_{g-1}\ge1\) and \(s_{g+1}\ge2\), the product
  gives leading orders \(3,\ldots,s_{g-1}+s_{g+1}\). These degrees
  are independent, a lower bound of \(s_{g-1}+s_{g+1}-2\).
* Take the lower bound zero in the other cases. In every genus
  the degrees \(2,\ldots,U_g+1\) span by the same basis for \(D_{2g}\).

For \(g\ge27\) subtracting these bounds from \(U_g\) gives
\[
\begin{array}{c|rrrrrrrrrrrr}
g\bmod12 &0&1&2&3&4&5&6&7&8&9&10&11\\ \hline
U_g-\text{lower bound}&0&1&2&2&0&1&1&1&1&2&1&1 .
\end{array}
\]
For \(2\le g\le26\) the upper bound is at most two except at
24 and 26, where the lower bounds are three and one against three.
The equalities for residues zero and four in this range follow
at \(4,12,16,24\). This proves (1) and H1. In genus 24 more
explicitly the dual series space is
\[
 D_{48}=\langle\Delta^2 E_4^6,\Delta^3 E_4^3,\Delta^4\rangle .
\]
Thus any proposed relation can be checked against just these three
expansions. By N3 the ambient dimension is five and its first
five coefficients form a basis, giving the asserted kernel by (2).

**Open question (Residual rank).**
When the two bounds differ, which further functionals on \(D_{2g}\)
vanish on \(V_g\)? In odd genus all products here have order at least
three, so where \(U_g>0\) they do not decide the bielliptic class.
In even genus the common elliptic-point zeros of the products can
also cost dimensions. No exact rank in the remaining cases follows
from the upper bound alone.

## Evidence and review

These are internal written proofs. The two-class argument uses
(2)–(12) only for elliptic vertices. The sharper ranks use H4,
including the level comparison (14), the coefficient normalization
in (15) and compact-support excision on the top weight. Independent
review should reconstruct (5)–(7) on overlaps, the sign projections
in (8)–(10), the spherical tests at every finite place and the passage
to the complement of the product divisor. H3 has a separate arithmetic
dependency. The triangular basis gives the residue table without a
computational hypothesis. No external review, formal verification,
priority assertion or modularity in Chow is claimed.
