# Independent periods and hypergeometric values in the two Zheng pencils

The residue lines give **39 explicit independent period ratios per pair**.
Keeping derivatives gives 441 independent coordinates per pair. There is
also a version involving only ordinary hypergeometric series with rational
parameters. All independence assertions here are **conditional on (O)**
below. The differential equation and its normalization are separate
geometric calculations.

Use the quartic \(S(t)\) and cubic fourfold \(X(t)\) of
[ZM1–ZM2](ZHENG_MIXED.md), with
\[
 t=t_p=\frac{12p^2}{(p^2+3)^2},\qquad p>5\text{ prime},\quad
 p\bmod 13\in\{2,5,8,11\}.
\]
Fix any \(r\ge1\) distinct such primes and take both varieties at each.
Write \(k=\overline{\mathbf Q}\subset\mathbf C\), \(T=2\pi i\), and
\[
 E:\quad y^2+xy+y=x^3-x^2-9x-8 .
\]
This is the [base curve in the 431 programme](HECKE_PRIME_PAIRING.md).
Let \(K\) be generated over \(k\) by \(T\) and **all** entries of the
de Rham to Betti comparisons of the varieties in all degrees, in algebraic
de Rham and rational Betti bases. Write \(K_E\) for the field after
including \(E\). Taking the full cohomology of their product gives the
same field by Künneth, using the units in degree zero for the reverse
inclusion.

**Input (O).** Assume [OpenAI, *Monodromy and algebraic relations among
periods*, Theorem 7.3, pp. 41–42](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf),
with the presentations of §§5.3 and 8.1. For a compatibly presented
system at a number field point the connected dyadic algebraic monodromy
group in Betti coordinates descends to \(\mathbf Q\), and every
\(k\)-polynomial relation at \(\Pi=c^{-1}\) persists on
\(G(\mathbf C)\Pi\). The PDF is dated December 9 in the December 11
directory. The assumption includes adjoining a Fermat curve for the
last assertion on ordinary series. No Chow lifting or determinant
cycle assumption from ZM3 enters.

**Theorem ZP1 (full fields, conditional on O).**
\[
 \operatorname{trdeg}_k K=441r+1,\qquad
 \operatorname{trdeg}_k K_E=441r+4 .
\]
The field of the twisted primitive matrices alone has transcendence
degree \(441r\). The four elliptic periods and quasiperiods are
algebraically independent over this latter field. Concretely integrate
\[
  \eta=\frac{dx}{2y+x+1},\qquad x\eta
\]
over any integral homology basis. The second differential has a
single double pole at infinity, hence zero residue. Its class is
independent of the regular differential since an exact difference
would require a function with just one simple pole on a genus-one
curve.

[Desai, Hexagon 2612.01676v1](https://hexagonmath.org/pdf/2612.01676v1),
Remark 2.7, Theorems 6.1–6.2, Remark 6.3 and Theorem 7.1, gives the
single K3 comparison and cone calculation, including the ratio count.
His Theorem 8.4 concerns second cohomology. Here the cubic contribution
comes from degree four. We need the **joint** group even for several
quartics. We use the group calculation of ZM2 and give the upper bound
directly by cup products.

## The numbers

In each row below divide every integer by the indicated denominator
to get two sets \(A,B\), each of size \(N\). **Order \(A\) with zero
first, then the remaining entries in increasing order**, writing
\(a_1=0,a_2,\ldots,a_N\).

| Pencil | Set | Denominator | Numerators |
|---|---|---:|---|
| \(S\) | \(A\) | 27 | −5, −4, −2, −1, 0, 1, 2, 4, 5, 7, 8, 9, 10, 11, 13, 14, 16, 17, 18, 19, 20 |
| \(S\) | \(B\) | 36 | −5, −2, −1, 1, 2, 5, 7, 9, 10, 11, 13, 14, 17, 18, 19, 22, 23, 25, 26, 27, 29 |
| \(X\) | \(A\) | 32 | −7, −5, −4, −3, −1, 0, 1, 3, 4, 5, 7, 9, 11, 12, 13, 15, 16, 17, 19, 20, 21, 23 |
| \(X\) | \(B\) | 48 | −7, −5, −4, −1, 1, 4, 5, 7, 11, 13, 16, 17, 19, 20, 23, 25, 28, 29, 31, 32, 35, 37 |

For \(a\in A,\ j\ge0\), use the ordinary series
\[
 F_{a,j}(t)={}_NF_{N-1}\left(
 \begin{matrix}(1+a-v+j)_{v\in B}\\
 (1+a-u+j)_{u\in A\setminus\{a\}}\end{matrix}\,\middle|\,t\right).
\]
Here the subscripts on lists index parameters. The \(m\)-th term is
\(t^m/m!\) times the product of the upper rising factorials of length
\(m\) divided by the product of the lower ones. All parameters are
positive and \(0<t_p<1\). On that interval set
\[
 C_a=\Gamma(-1/2)
 \frac{\prod_{u\ne a}\Gamma(1+a-u)}
      {\prod_{v\in B}\Gamma(1+a-v)},\qquad
 G_a(t)=t^a F_{a,0}(t)/C_a,\qquad \theta=t\,d/dt,                 \tag{1}
\]
with positive real powers. Products over \(u\ne a\) use \(u\in A\).

**Proposition ZP2 (period coordinates).**
Let \(2b=\dim Y\) and \(V_Y=H^{2b}_{\rm prim}(Y)(b)\).
At every algebraic \(0<t<1\) the matrix
\[
       \left(\theta^j G_{a_i}(t)\right)_{1\le i\le N,\ 0\le j<N}
                                                                    \tag{2}
\]
is the comparison for \(V_Y\) up to algebraic changes of bases.
The first column represents the top line, of untwisted type \((2,0)\)
or \((3,1)\). Formula (6) below gives periods of integral cycles up to
one common normalization.

**Theorem ZP3 (explicit independence, conditional on O).**
At the chosen \(t_p\), take the union over both pencils and all primes in
each of the following prescriptions.

* The ratios \(G_{a_i}/G_0\), \(2\le i\le N-1\), are \(39r\)
  algebraically independent numbers over \(k\). The same holds for
  the alternative list of integral-cycle ratios in (6). Each list
  attains the transcendence degree of the joint field of ratios
  taken within the individual top lines.
* The triangular list
  \[
       \theta^j G_{a_i}(t_p),\qquad
       1\le i\le N-1,\qquad 0\le j\le N-1-i                       \tag{3}
  \]
  is a transcendence basis for the twisted primitive field. Append
  \(T\) for a basis of \(K\), or the four entries of a comparison
  matrix of \(H^1(E)\) for a basis of \(K_E\). Each ratio list above
  is also independent jointly with these respective additions.
* The **unscaled** values \(F_{a_i,j}(t_p)\) on exactly the indices
  (3) are algebraically independent even over
  \(k(\Gamma(x):x\in\mathbf Q_{>0})\). Thus there are \(441r\)
  independent ordinary series values. This last assertion concerns
  independence, without asserting that the unscaled series themselves
  belong to \(K\).

For example \(p=11\) gives \(363/3844\). The values of \(F_{0,0}\) in
the two pencils lie respectively in
\[
 (1.006987421019791385,\ 1.006987421019791386),\qquad
 (1.008360100910297491,\ 1.008360100910297492).
\]
The formulas specify the numbers exactly. The intervals only illustrate
their size.

## The joint comparison

The system is the direct sum of all \(V_Y\), one \(\mathbf Q(-1)\)
and optionally \(H^1(E)\), at the common point over \(\mathbf Q\).
Each variety is smooth projective by ZM1 or the discriminant below.
On middle cohomology the ambient projection is
\[
 x\longmapsto h^b\,\operatorname{Tr}(xh^b)/d,\qquad
 h=c_1(\mathcal O_Y(1)),\quad d=\deg Y .
\]
Use the Chern class with its Tate twist, cup product and trace, so
this is a weight-preserving rational Hodge projector. Its complement
defines the primitive summand. All these operations are defined over
the base, filtered in algebraic de Rham cohomology and equivariant on
arithmetic étale cohomology, with the same maps under the two
comparisons. Horizontality at a point is automatic. We use rational
systems, so division by 4 causes no dyadic lattice condition, taking
saturated intersections for subspaces as in §8.1. Tate lines are allowed
explicitly. Thus neither the different degrees nor the different
weights require an identification between their realizations.

In the de Rham to Betti direction the line \(\mathbf Q(-1)\) contributes
\(T\), and a twist by \(b\) divides an ordinary period by \(T^b\).
All remaining cohomology of each hypersurface is ambient by weak
Lefschetz and duality. Hence the indicated block matrices generate
precisely the fields in ZP1. Denote the twisted matrices by \(M_Y\).
For \(H=\prod_Y\mathrm{SO}(V_{Y,B})\), ZM2 gives exactly
\(H_{\mathbf Q_2}\) on these blocks together.

The curve has \(\Delta=-431,\ c_4=417\), so has multiplicative
reduction at 431 and good reduction elsewhere. Here is a local check
of geometric non-CM. The traces at 5 and 7 are \(-3,2\), with
discriminants \(-11,-24\). No ratio of the two eigenvalues at
either prime is torsion, since that would make \(a_p^2/p\) a
rational algebraic integer. Every positive power therefore has the
same two-dimensional centralizer over \(\mathbf Q_3\), split at 5
and a field at 7. Geometric endomorphisms are defined over a finite
extension and act faithfully after tensoring with \(\mathbf Q_3\)
on the Tate module. They commute with suitable powers of both
Frobenii. A quadratic algebra cannot equal both centralizers.
By [Serre, §4.4, Théorème 3, p. 299](https://www.college-de-france.fr/media/jean-pierre-serre/UPL5874918517843398173_Serre_proprie_te_s_galoisiennes_des_courbes_elliptiques.pdf)
the dyadic projection on \(H^1\) is Zariski dense in
\(\mathrm{GL}_2\), also on passing to the dual.

Without the curve the connected closure is \(H\times\mathbf G_m\).
With the curve it is \(H\times\mathrm{GL}_2\), the action on the
Tate line being the determinant since \(\bigwedge^2 H^1=\mathbf Q(-1)\).
Indeed the connected closure surjects on each of the two indicated
groups since the projected closures are connected, using the infinite
cyclotomic image in the first case. Over an algebraic closure a
subdirect Lie algebra identifies quotients of the two Lie algebras
(quotient by the ideals supported on a single side). No common
nonzero quotient exists. The first is semisimple of types \(B_{10}\)
and \(D_{11}\), the second abelian or of derived type \(A_1\).
Equality follows by dimension. These products in Betti coordinates
are defined over \(\mathbf Q\), hence are the descended groups by
faithful scalar extension.

By (O) the locus of the comparison contains its whole orbit. On the
other hand \(M_Y^t Q_{Y,B} M_Y=Q_{Y,\rm dR}\) by the twisted cup
pairing. The determinant is one of two algebraic roots of a fixed
nonzero scalar. Fixing the actual root gives a single SO torsor over
\(k\) per block. The additional variable is either \(T\) or an
invertible elliptic matrix, whose determinant determines \(T\) up to
\(k^\times\). In the space of invertible matrices this upper locus is
exactly the orbit. Thus the comparison is generic on this product.
Its dimension is \(r(21\cdot20/2+22\cdot21/2)\) plus 1 or 4.
Projection proves the remaining statements of ZP1.

## From the residue to the scalar equation

Write \(F\) for the defining polynomial with all terms on the left,
\(\Omega\) for contraction of the affine volume form with the Euler
field and \(\omega=\operatorname{Res}(\Omega/F^b)\). We use the
residue with tube factor \(1/(2\pi i)\).
[Carlson–Griffiths, §3a, pp. 5–6, (i)–(iii)](https://publications.ias.edu/sites/default/files/infinitesimalvariations_0.pdf)
give the primitive filtration and Jacobian criterion. Here
\(bd=2b+2\), the numerator is 1, and the adjoint level is \(b-1\).
Thus \(\omega\) spans \(F^{b+1}\) and is defined algebraically.
Write \(f_\delta=T^{-b}\int_\delta\omega\) for a flat primitive
middle cycle on a simply connected patch.

We use the **geometric** spectra and reflection in
[Geometric orders](ZHENG_MIXED.md#geometric-orders), from
[Abdelraouf–Gugiatti, Theorems 1.1–1.2 and §3.1](https://arxiv.org/pdf/2602.14204v1).
Both exponent vectors are primitive, reduced and balanced, the
dimensions are positive even, and the weight piece has the entire
primitive rank as checked there. This is the torus identification in
[Zheng, §2.2, (2.2)–(2.3)](https://hexagonmath.org/pdf/2612.07734v1).
In particular monodromy at 1 differs from the identity by rank one,
and the spectra at zero and inverse infinity are disjoint. They are
unchanged as sets by duality. This implies irreducibility. Given a
nonzero proper invariant subspace, the rank-one difference either
vanishes on it or has image contained in it, hence acts as zero on
the quotient in the latter case. On one nonzero piece zero and inverse
infinity would then have identical spectra. The map from cycles to
solution germs \(f_\delta\) is nonzero by the residue calculation.
Its kernel is invariant, so its image has dimension \(N\).

The spectra alone would leave integer shifts in a differential equation
undetermined. To compute them, vary the \(n+1\) nonzero coefficients
\(z_i\) of the monomials with exponent columns \(m_i\), in the order
\[
 x_1^d,\ x_1^{d-1}x_2,\ \ldots,\ x_{n-1}^{d-1}w,\ w^d,
 \qquad n=2b+2 .
\]
Let \(D_i=z_i\partial_{z_i}\). The following rows satisfy
\(\sum\gamma_i m_i=0,\ \sum\lambda_i m_i=\mathbf 1\).
The columns have rank \(n\), and \(\gamma_n=1,\lambda_n=0\)
using indices from zero.

| Pencil | \(\gamma\) | \(\lambda\) |
|---|---|---|
| \(S\) | \(27,-36,12,-4,1\) | \(-5,7,-2,1,0\) |
| \(X\) | \(32,-48,24,-12,6,-3,1\) | \(-7,11,-5,3,-1,1,0\) |

Rescaling coordinate \(x_l\) rescales \(\Omega\) by the same factor,
so the Euler equations on the period are
\(\sum_i m_{li}D_i f=-f\). Thus \(D_i f=(\gamma_i D_n-\lambda_i)f\).
The commuting Euler operators allow iteration. On the pencil
\(D_n=\theta\) and \(z^\gamma=t\prod\gamma_i^{\gamma_i}\).
Differentiating a tube integral on a locally fixed tube gives
\[
 \prod_{\gamma_i>0}\partial_{z_i}^{\gamma_i} f
 =\prod_{\gamma_i<0}\partial_{z_i}^{-\gamma_i} f .
\]
Indeed the total orders coincide and the two products of monomials
agree. Expanding \(z^h\partial_z^h=D(D-1)\cdots(D-h+1)\) cancels
the signed scalar \(\prod\gamma_i^{\gamma_i}\). Form multisets
\[
 A'=\bigsqcup_{\gamma_i>0}\left\{\frac{\lambda_i+l}{\gamma_i}\right\},
 \qquad
 B'=\bigsqcup_{\gamma_i<0}\left\{1+\frac{\lambda_i+l}{\gamma_i}\right\},
 \qquad 0\le l<|\gamma_i|.
\]
Cancel the multiset intersection and obtain exactly \(A,B\) above.
With \(D(s)=\prod_{u\in A'\cap B'}(s-u)\) the equation becomes
\[
 D(\theta)L f=0,\qquad
 L=\prod_{u\in A}(\theta-u)-t\prod_{v\in B}(\theta+1-v).           \tag{4}
\]
The shift by 1 makes this a **left** factorization since
\(D(\theta)t=tD(\theta+1)\). To remove \(D\), the map \(f\mapsto Lf\)
intertwines continuation with a system having trivial monodromy at
1, namely the solutions of \(D(\theta)y=0\). Its kernel contains
the nonzero image of the difference from identity at 1. By
irreducibility \(Lf=0\).

All entries of \(A\) are distinct modulo 1. Substitution of a series
starting with \(t^a\) in (4) gives the consecutive coefficient ratio
\(\prod_{v\in B}(m+a-v)/\prod_{u\in A}(m+a-u)\) at step \(m\ge1\).
Thus \(h_a=t^aF_{a,0}\) give a full solution basis. Equation (4) is
ordinary throughout \(0<t<1\). Its Wronskian in powers of \(\theta\)
never vanishes there by uniqueness. Consequently
\(\omega,\nabla_\theta\omega,\ldots,\nabla_\theta^{N-1}\omega\)
form a de Rham basis on this interval, algebraic at algebraic points
by the algebraic Gauss–Manin connection.

## Fixing the constants at the node

To replace a complex basis change by an algebraic one we compute the
coefficient of \(\sqrt{1-t}\) on both sides.

At \(t=1\) there is a torus singularity at the point of signed
monomial values proportional to \(\gamma\), by the torus isomorphism
in ZM2 and the gradient equations. In the chart \(w=1\) write
\(F=f(x)-ct\), with \(c=(27/256)^7\) or \((4/27)^{11}\).
This critical point is nondegenerate. In the torus the first gradient
equation solves \(x_2=d x_1/(d-1)\). With \(e=d-1\) and \(x_n=w\),
each next one solves \(x_{l+1}=-x_{l-1}^e/(e x_l^{e-1})\).
Successively they give nonzero rational multiples of \(x_1\) through
\(w\), and \(w=1\) fixes \(x_1\) by a simple linear equation.
All divisions were by units, so the gradient has invertible Jacobian.

Take complex Morse coordinates with \(f-c=\sum_{l=1}^{2b+1} y_l^2\),
\(s=c(t-1)\). The Jacobian of the coordinate change at zero is
nonzero algebraic since its square is fixed by the Hessian.
Over a ray take the vanishing sphere \(\delta\) given by
\(y=\sqrt s\,u,\ u\in S^{2b}\). It is primitive since it lies in the
affine chart, and continuation around 1 is antipodal, hence negates
it. For a simple pole the residue integral has leading term
\[
   J(0)\,\frac{\operatorname{vol}(S^{2b})}{2}\,s^{b-1/2}
\]
up to sign, by radial integration of the volume form with Jacobian
\(J(y)\). The sphere average of \(J(\sqrt s\,u)\) is analytic in \(s\)
by parity. For pole order \(b\), differentiate the fixed-tube integral
\(b-1\) times in \(s\) and divide by \((b-1)!\).
As \(\operatorname{vol}(S^{2b})/2=\pi^{b+1/2}/\Gamma(b+1/2)\)
is a rational multiple of \(\pi^b\), on the branch \(0<t<1\) this gives
\[
 f_\delta(t)=\kappa\sqrt{1-t}\,(1+O(1-t)),\qquad \kappa\in k^\times. \tag{5}
\]
The factor \(T^{-b}\) is essential for this algebraicity.

The table gives \(\sum B-\sum A=3/2\). Stirling's formula gives
\[
 [t^m]F_{a,0}=\frac{C_a}{\Gamma(-1/2)}m^{-3/2}(1+O(m^{-1})).
\]
In particular \(h_a\) stays bounded at 1 from below. At 1 the
anti-invariant solution space is spanned by (5). The invariant part
of \(h_a\) is single-valued meromorphic there since (4) is regular
singular (the leading coefficient has a simple zero). Boundedness
along the interval excludes a pole. Now
\(\sqrt{1-t}\sum_{m\ge1}m^{-1/2}t^m\to\sqrt\pi\), by the integral
Riemann sum with mesh \(-\log t\). The error after differentiation is
summable and differentiating \(t^a\) gives a bounded term. Hence
\(\sqrt{1-t}\,h_a'(t)\to-C_a/2\). Each \(G_a\) in (1) therefore
has the same square-root coefficient 1.

Write \(z_x=\exp(2\pi i x)\), and let \(M_0,M_1\) act on columns of
solution coefficients in the \(G_a\) basis by positive continuation,
with paths to zero and one along the interval. Put
\(U=f_\delta/\kappa=\sum d_a G_a\). Then \(M_0=\operatorname{diag}(z_a)\)
and \(M_1=I-2d\mathbf 1^t\) by the preceding coefficients.
The spectrum of \(M_1M_0\) is that of inverse infinity,
\(\{z_v:v\in B\}\), also read off from (4) by substituting \(1/t\).
Evaluate its characteristic polynomial at each \(z_a\) by the
rank-one determinant formula. We obtain
\[
 d_a=\frac{\prod_{v\in B}(z_a-z_v)}
            {2z_a\prod_{u\ne a}(z_a-z_u)},\qquad
 R_m(t)=\sum_{a\in A}d_a z_a^m G_a(t),\qquad
 \boxed{\frac{R_m(t_p)}{R_0(t_p)},\quad 1\le m\le N-2.}           \tag{6}
\]
The \(d_a\) are nonzero algebraic by disjointness. Thus
\(\kappa R_m\) are the normalized periods of integral translates of
the same vanishing sphere. For \(0\le m<N\) the change of basis is
invertible over \(k\) by Vandermonde. These cycles form a rational
basis. Together with the de Rham derivative basis this proves ZP2.
It also shows that the row for \(a=0\) in (2) is nonisotropic for
the dual form. Indeed it spans the simple eigenline for eigenvalue 1
of an orthogonal operator with simple spectrum, so only that line
can pair nontrivially with it.

## Projection to independent coordinates

In each twisted block the first column is a nonzero isotropic vector
by the Hodge filtration. Its SO orbit consists of all such vectors
by extension of isometries, adjusting the determinant on an orthogonal
complement. Thus the joint locus of the projective columns is the
product of quadrics of dimensions \(N-2\). In **any** algebraic row
basis, any \(N-1\) entries of one such column are independent on the
cone. Indeed the irreducible quadratic equation depends on the omitted
coordinate by nondegeneracy, so its ideal contains no nonzero polynomial
in the others. In particular every chosen denominator is nonzero at
the generic point. Dividing the remaining \(N-2\) by the first retains
independence and attains the upper bound. This proves both ratio
claims, including (6), by ZP1 and ZP2. Before projectivizing,
the top vectors themselves have joint transcendence degree
\((20+21)r=41r\), since the cones have dimensions \(N-1\).

For (3) we give the projection argument because arbitrary selections
of many matrix entries can contain a whole pairing relation. Work on
one SO torsor over \(\mathbf C\), with columns \(v_1,\dots,v_N\)
in the coordinates (2), and symmetric bilinear form \(Q\) on the
target. In column \(l\) keep the first \(N-l\) entries. Let \(D_l\)
be the span of the last \(l\) coordinate vectors. For a general
translate of the matrix, the pairing between
\(W_l=\langle v_1,\ldots,v_l\rangle\) and \(D_l\) is perfect
for all \(1\le l<N\).

Indeed \(D_l^\perp\) contains the vector dual under \(Q\) to the
first row, which has nonzero norm by ZP2. In projective space,
\(\mathbf P(D_l^\perp)\) has codimension \(l\) on the nonisotropic
orbit, and its intersection with the isotropic quadric is empty or
has codimension \(l\) in that quadric. For any fixed line in the
original \(\mathbf P(W_l)\), the translates sending it into
\(\mathbf P(D_l^\perp)\) thus have codimension at least \(l\) in SO,
since each orbit map has equidimensional fibres. Varying the line
costs at most \(l-1\) dimensions. This proves the claim on a dense
open, simultaneously for all \(l\) by irreducibility. For \(l=N\)
the pairing is automatically perfect.

In the kernel of the differential of this projection, a column
variation \(\dot v_l\) belongs to \(D_l\). Once all earlier variations
vanish, the fixed pairings with earlier columns and the fixed norm
give \(Q(v_i,\dot v_l)=0\) for \(i\le l\). Induction gives
\(\dot v_l=0\) for every \(l\). The number of retained entries is
\(N(N-1)/2\), the dimension of the smooth torsor. Hence the projection
is dominant. Applying this independently on every block establishes
(3), with the asserted additions, by genericity.

## Ordinary series without Gamma factors

For this step apply (O) to the same system enlarged by \(H^1\) of
the smooth projective Fermat curve \(x^m+y^m=1\), for any fixed
\(m\ge3\), over a field containing \(\mu_m\). This is another
compatible direct sum. The connected closure on that last block is
commutative. Indeed scaling the two coordinates gives distinct
characters \((a,b)\) on the holomorphic forms
\(x^{a-1}y^{b-m}dx\), \(a,b\ge1,\ a+b<m\), by adjunction.
Conjugation supplies the disjoint opposite characters. All eigenspaces
on \(H^1\) are lines, also after dyadic comparison over an algebraic
closure, and the Galois action commutes with the scalings.

Consequently the enlarged group contains \(H\) acting trivially
on the Fermat, Tate and optional elliptic blocks. Its derived group
projects onto the original derived group and trivially to the
commutative factor. The inclusion descends from the dyadic realization
by (O) and faithful scalar extension. Hence (3) remains independent
over the field of the extra periods, including \(T\) and the elliptic
matrix. Clear denominators in any proposed relation and vary \(H\)
while fixing those coefficients. Dominance just proved forces each
specialized coefficient to be zero.

For \(1\le j\le m-2\), the integral of \(y^{j-m}dx\) from \((0,1)\)
to \((1,0)\) along the positive arc is \(B(1/m,j/m)/m\) by
substitution. Applying \((1-\sigma_x)(1-\sigma_y)\) to the arc
for primitive root scalings closes it and multiplies the integral
by \((1-\zeta_m)(1-\zeta_m^j)\ne0\). The last beta value, for
\(j=m-1\), is \(\pi/\sin(\pi/m)\). Multiplying these \(m-1\)
beta values gives \(\Gamma(1/m)^m\), and the successive beta
identities then recover all \(\Gamma(j/m)\) algebraically.
Every finite set of positive rational arguments is covered by taking
a common multiple of denominators and applying the Gamma recurrence.
Independence is preserved under algebraic extension. This argument
requires no conjecture on relations between Gamma values.

Finally, within each row the derivative orders in (3) are consecutive
from zero. The change from \(\theta^j G_a\) to \(F_{a,j}\) is
triangular over this enlarged coefficient field. Its forward formula
for \(\theta^j G_a\) has leading coefficient
\[
  \frac{t^{a+j}}{C_a}
  \frac{\prod_{v\in B}(1+a-v)_j}
       {\prod_{u\ne a}(1+a-u)_j}\ne0
\]
by differentiation of the series, with \((x)_j\) now the rising
factorial. This proves the last assertion of ZP3. It also gives
independence of the unscaled list jointly with the four elliptic
entries over \(k\), since the list is independent over the field
including those entries and the entries are independent over \(k\).

## Exact checks and scope

From the repository root with unoptimized CPython 3.12.3, standard
library only, run the [parameter checker](verify_zheng_periods.py) and
the underlying [mixed certificate](verify_zheng_mixed.py).

```sh
python3 research/arithmetic/verify_zheng_periods.py
python3 research/arithmetic/verify_zheng_mixed.py
```

The internal runs reproduced the parameter table, the two intervals,
the elliptic data and the four Frobenius certificates of ZM2.
For the intervals the sorted \(A,B\) satisfy \(u_i<v_i\) termwise,
so the ratio of successive terms for \(a=0,j=0\) is below \(t\).
After degree 20 the omitted sum is bounded by the last term times
\(t/(1-t)\). As a check on the shift, the first negative entry
\(-36\) with \(\lambda=7\) contributes \(29/36,\ldots,-6/36\)
before cancellation. The last cancels \(-2/12\) on the positive
side. The checker also rejects the unshifted cancellation.

These finite checks do not test transcendence. Independent review of
the geometric normalization and the orbit argument remains open.
The statement and proof of the orbit implication in the cited version
were inspected, without an independent verification of its underlying
comparison estimates. All uses of (O) remain conditional.
