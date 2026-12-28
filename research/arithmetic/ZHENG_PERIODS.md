# Independent periods and hypergeometric values in the two Zheng pencils

The residue lines give **39 explicit independent period ratios per pair**.
With (O) for arbitrary finite mixed enlargements,
[projective descent](PROJECTIVE_PERIOD_RATIOS.md#the-zheng-fields)
shows that the algebraic closure of their field contains no
transcendental extended period.
Keeping derivatives gives 441 independent coordinates per pair. There is
also a version involving only ordinary hypergeometric series with rational
parameters. These 441 values per pair stay independent over all
positive rational Gamma values, all multiple zeta values and the
periods of all abelian varieties over \(\overline{\mathbf Q}\) of
dimension at most 511, simultaneously. [ZP4](#the-enlarged-coefficient-field)
gives the sharp thresholds for both pencils. All transcendence
lower bounds here are **conditional on (O)** below. The differential
equation and its normalization are separate geometric calculations.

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
directory. We assume this for each finite sum used below, including
the Fermat, mixed Tate and abelian enlargements in ZP4. No Chow
lifting or determinant cycle assumption from ZM3 enters.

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

## The enlarged coefficient field

Write \(\mathcal F_S,\mathcal F_X\) for the two lists of **unscaled**
values \(F_{a_i,j}(t_p)\) indexed by (3), of sizes \(210r,231r\).
For an integer \(d\ge0\) put
\[
 L_d=k\bigl(\Gamma(\mathbf Q_{>0}),\ \text{all convergent multiple zeta values},
              \ \operatorname{Per}(A): A/k\text{ abelian},\ \dim A\le d\bigr).
\]
Here \(\operatorname{Per}(A)\) consists of all comparison entries in
algebraic de Rham and rational Betti bases. Degree one suffices by the
exterior algebra description of abelian cohomology. The bound is **per
variety**, with no bound on the number of varieties or their fields of
definition. The Tate period belongs to \(L_0\) by \(\Gamma(1/2)^2=\pi\).

**Theorem ZP4 (coefficient fields, conditional on O).**
The transcendence degree over \(L_d\) of the field obtained by adjoining
\(\mathcal F_S\cup\mathcal F_X\) is
\[
 \begin{cases}
 441r & 0\le d\le511,\\
 231r & 512\le d\le1023,\\
 0 & d\ge1024 .
 \end{cases}                                                     \tag{7}
\]
In the first range the whole list is algebraically independent. In
the second range precisely the cubic list remains independent and
the quartic values already belong to \(L_d\). The same conclusions
hold for the normalized triangular list. For either ratio prescription
the corresponding degrees are \(39r,20r,0\).

**Proposition ZP5 (containment at the cutoffs).**
Without (O), for each individual quartic there exists an abelian
variety over \(k\) of dimension 512 whose comparison field over \(k\)
contains every entry of its twisted primitive matrix. For each cubic
the analogous dimension is 1024. Thus all its indicated ordinary
values belong to \(L_{512}\) or \(L_{1024}\), respectively, by ZP2
and the invertible triangular change of coordinates. The abelian
variety may depend on the member. Even without Gamma values, the ordinary
values at these cutoffs are algebraic over the field generated over \(k\) by
all abelian periods up to the respective dimension.

The reason for the two different cutoffs is that the odd orthogonal
spin representation fits in one polarized \(H^1\) of rank 1024.
For the even orthogonal group the two half-spin representations are
dual to one another and both must occur. The argument below proves
the dimension bounds using the **joint dyadic image** and the reverse
inclusions using **algebraic de Rham maps**. The second step is needed
to turn a representation of the right dimension into a period relation.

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

## Presenting multiple zeta values

**Lemma ZP6 (normal crossings and multiple zeta values).**
Every finite list of convergent multiple zeta values occurs among
comparison entries, up to \(k\)-linear combinations, of a finite
compatible system with solvable connected dyadic closure.

Use [Goncharov–Manin, (5), Corollary 3.2, (14)–(15) and Theorem 4.1](https://arxiv.org/pdf/math/0204102).
In their increasing-index convention the last exponent is at least two.
In weight \(n\), set \(Z=\overline M_{0,n+3}\setminus A(\epsilon)\)
and \(D=B\cap Z\). The closed real cell misses the poles and has
boundary in \(D\). The algebraic top form restricts to zero on every
component of \(D\). Thus the relative group \(H^n(Z,D)\), with the
actual cell and form as lifts, gives the value up to sign. This avoids
an ambiguity in choosing lifts of a framing on the weight gradeds.

Its dyadic representation has a filtration by Tate characters.
Indeed each open boundary stratum is a product of spaces \(M_{0,s}\),
including the one-vertex case for the interior. Fixing three marks
identifies each factor with a rational affine hyperplane arrangement
complement. Its compactly supported cohomology is built from Tate
characters by removing hyperplanes one at a time and using localization
on their induced arrangements in smaller dimensions. The same holds
for products and finite stratifications, since this class of
representations is closed under subquotients and extensions. Apply
this to \(Z\) and to every intersection of components of \(D\), then
use duality on these smooth spaces and the alternating restriction
complex for the relative group. After a finite base extension
splitting the strata, the image is triangular in a filtration basis.

The presentation needs an extra step. Section 8.1 of (O) starts with
**smooth** divisors, while \(D\) has simple normal crossings. We
extend the suspension in the proof of its Lemma 8.1 as follows.
On a smooth quasi-projective \(Z\) write the boundary \(D=E\cup B'\)
with \(E\) one smooth component. For the canonical section \(\sigma_E\)
of \(\mathcal O(E)\) set
\[
 R=\{uv=\sigma_E\}\subset\operatorname{Tot}(\mathcal O\oplus\mathcal O(E)),
 \quad F=\{v=0\},\quad J=\{u=0\},\quad B_R=R\times_Z B'.
\]
Here \(R\) is smooth quasi-projective and \(F,J,B_R\) together have
simple normal crossings. Locally at \(E\) replace its parameter by
\(uv\), leaving the other boundary parameters unchanged. Off \(E\)
the projection is a product with \(\mathbf G_m\). This open is dense
in the pullback of each remaining component by the same coordinates,
so \(B_R\) has one fewer component than \(D\).

Restriction away from \(J\) induces an isomorphism
\[
 H^a(R,F\cup B_R)\ \xrightarrow{\sim}\
 H^a\bigl(Z\times\mathbf G_m,(E\cup B')\times\mathbf G_m\bigr).       \tag{8}
\]
To see this, first work on the inverse image of any intersection
\(Z_I\) of the components of \(B'\), including \(Z_\varnothing=Z\),
relative just to \(F_I\). In the localization sequence the complex
with supports is the shifted cone of restriction from supports in
\(J_I\) to supports in \(J_I\cap F_I\) on \(F_I\). By purity and
transversality this is restriction from a line bundle on \(E\cap Z_I\)
to its zero section, with the same shift and twist on both sides.
It is an isomorphism on cohomology, so the cone is acyclic. Taking
the alternating complex in \(I\) proves (8).

Under (8) take the Künneth summand
\(H^{a-1}(Z,D)\otimes H^1(\mathbf G_m)\) and forget \(F\).
The kernel of forgetting in \(H^a(R,F\cup B_R)\to H^a(R,B_R)\)
comes from \(H^{a-1}(F,F\cap B_R)\)
by the triple sequence. On the open \(u\ne0\) the map from this
last group factors through the degree-zero summand of the torus,
since \(F=E\times\mathbf A^1\) with the other boundary pulled back.
The connecting homomorphism on the open is the product connecting
map and preserves torus degree. Hence forgetting is injective on
the selected summand. We obtain
\[
                 H^{a-1}(Z,D)(-1)\hookrightarrow H^a(R,B_R).
\]

For clarity, these computations with intermediate pairs take place
before applying (O). Resolve the union by its intersections, using the
augmented alternating complex with the ambient variety in degree zero.
On Betti and étale sheaves exactness of the resolution of the union
is the simplex calculation on stalks. Algebraic de Rham comparison is
applied to the same diagram of smooth terms. Restriction, forgetting
and exterior product are maps of these complexes, functorial for the
mixed Hodge structures, algebraic and filtered on de Rham cohomology,
and arithmetic on the dyadic side. It suffices to check (8) and the
injection on Betti cohomology by comparison. Inverting (8) respects
the filtrations by strictness. After all components have been removed
the original group, up to twist, is consequently a subobject of
**absolute** cohomology of a smooth quasi-projective variety, with
corresponding subspaces in all three realizations. Untwist by a Tate
line and take saturated lattices as in §8.1. All data spread over one
number field for any finite list, with horizontality automatic. This
proves ZP6 without assuming closure of the presentation category under
arbitrary extensions.

## Separating the abelian periods

**Proposition ZP7 (dyadic separation).**
Take any finite selection from ZM2 and finitely many abelian varieties
over \(k\). If a quartic is selected require every dimension to be
below 512. With only cubics require every dimension to be below 1024.
The joint connected dyadic closure contains the product of the selected
SO groups acting trivially on every abelian \(H^1\). This persists on
adjoining any finite auxiliary system with solvable connected closure.

Work first without the solvable system. Enlarge the number field of
definition so the closure is connected and polarizations are defined.
Passing to finite index preserves the connected closure. By ZM2 the
projection to the selected primitive blocks is their full product
\(H\). The joint group is reductive. Each abelian \(H^1\) is
semisimple by [Faltings, §5, Satz 3](sources/faltings-1983-endlichkeitssaetze.pdf)
by dualizing the rational Tate module, and the primitive blocks are
semisimple by ZM2. The unipotent radical acts trivially on each
simple constituent, hence on the faithful direct sum.

Over \(\mathbf C_2\), each simple Lie algebra \(\mathfrak{so}(V_Y)\)
receives exactly one simple ideal \(\mathfrak s\) of the joint Lie
algebra isomorphically. Indeed the images of the simple ideals are
commuting ideals, and the centre maps to zero. Distinct blocks use
distinct ideals by surjectivity to the product. If the required
inclusion fails, one such \(\mathfrak s\) acts nontrivially on the
\(H^1\) of **one** abelian variety \(A\).

Fix a place above two. By [Scholze, Theorem 1.6 and Corollary 1.8](https://arxiv.org/pdf/1205.3463v2#page=4)
the entire sum is Hodge–Tate, with grading given by the Hodge numbers.
The varieties are smooth proper over the local field, whose residue
field is perfect. No good reduction at two is required. The grading
cocharacter lies in the local monodromy group, hence in the
joint group, by [Serre, §1.4, pp. 158–159](https://www.numdam.org/article/AST_1979__65__155_0.pdf).
Choose the sign giving weights \(0,1\) on \(H^1\). On \(V_Y\) the
weights are \(-1,0,1\) with multiplicities \(1,N-2,1\), by the
primitive Hodge numbers and the twist. Consequently the component
\(h\) of the grading operator in \(\mathfrak s\) is, in orthogonal
torus coordinates, conjugate to \((1,0,\ldots,0)\). We identify
\(\mathfrak s\) via the **given vector representation** on \(V_Y\).

Here is the weight calculation, also used below for the complex Hodge
grading. It is the case of [Pink, Table 4.2](https://people.math.ethz.ch/~pink/ftp/AMT-v3.pdf#page=27)
with first fundamental coweight, as in
[Charles, Lemma 4.6 and Proposition 4.7](https://arxiv.org/pdf/2106.11069#page=16).
On an isotypic summand \(U\otimes M\) for \(\mathfrak s\), the grading
has the form \(h_U\otimes1+1\otimes b_M\), as the remaining ideals
and centre commute with \(\mathfrak s\). Thus the spread of
\(h_U\) on a nontrivial irreducible \(U\) is at most one. For a
dominant highest weight \(\lambda=(\lambda_1,\ldots,\lambda_l)\)
it is at least \(2\lambda_1\). The Weyl orbit gives both signs of the
first coordinate, changing another sign too in type D. All coordinates
are integers or all are half-odd-integers and
\(\lambda_1\ge\cdots\ge\lambda_{l-1}\ge|\lambda_l|\), with
\(\lambda_l\ge0\) in type B. Thus all absolute values are \(1/2\).
In particular the \(D_{11}\) standard module would have spread two.
Its occurrence in Pink's table uses a **different cocharacter**.

The surviving modules are the \(B_{10}\) spin and the \(D_{11}\)
half-spins, each of dimension \(2^{10}\). Their weights have all sign
patterns on the halves in type B and one parity in type D, each with
multiplicity one, as seen in the exterior algebra spin model. In
particular \(b_M=\tfrac12 I\) since the grading is semisimple and
both resulting weights must lie in \(\{0,1\}\). In type D negating
eleven signs interchanges parities, so the two half-spins are
inequivalent duals. A polarization gives a perfect alternating pairing
on \(H^1(A)\) up to a character, trivial on \(\mathfrak s\).
Both duals must therefore occur with equal multiplicity. We have
\(2\dim A\ge1024\) for a quartic and \(2\dim A\ge2048\) for a
cubic, contradicting the respective dimension bounds.

The pure group thus contains \(H\) on its own blocks by Lie algebra
inclusion and connectedness. On adding the solvable system, project
the new Lie algebra onto the pure one. Its iterated derived algebras
surject onto the corresponding derived algebras of the pure image,
which all contain \(\operatorname{Lie}H\). After sufficiently many
steps the solvable projection vanishes. This proves ZP7 also for
nonsemisimple auxiliaries. The argument concerns shared ideals with
the specified grading. It allows unrelated factors of the same
abstract Lie type on the abelian side.

## Attaining both cutoffs

We prove ZP5. Write \(V=V_Y\). The Hodge group of \(V\) is the
full SO by ZM1. [Charles, Theorems 4.3 and 4.8](https://arxiv.org/pdf/2106.11069)
describe the simple Kuga–Satake factors and force one to occur
when \(V\) embeds in a tensor construction on the first cohomology of a
complex torus. We give the argument for our two rational forms
inside the cohomology of an abelian variety over \(k\). This controls
the field of definition and the de Rham comparison as well as the
dimension.

**An abelian source.** Use the abelian-motive input already in ZM1,
[Commelin, §§4.1–4.3, Definition 4.11, Remarks 4.12 and 10.4(iii)–(iv)](https://content.algebraicgeometry.nl/2019-6/2019-6-028.pdf#page=26).
After passing to \(k\), \(V\) is a direct summand of a finite sum
\(P\) of tensor constructions on \(W=H^1(B)\) for an abelian variety
\(B/k\), with duals and Tate twists allowed. Indeed Artin factors
split over \(k\), we may take products, and the higher degrees are
exterior powers. The splitting has rational Betti and algebraic
de Rham maps compatible under comparison. One can use motives for
absolute Hodge cycles here, as in §4.1. Equivalently, motivated
operations in §4.2 have such realizations since algebraic cycles
and Lefschetz decompositions do. Include an elliptic factor if needed
to realize the Tate line by a determinant.

It follows that \(\mathrm{MT}(W)\) maps onto
\(\mathrm{MT}(V)=\mathrm{SO}(V)\). The Hodge projector commutes with
the group, and its image group on \(V\) is generated algebraically
over \(\mathbf Q\) by the induced Hodge morphism. The group on \(W\)
is reductive by polarizability. Its derived Lie algebra therefore
has a rational simple ideal \(\mathfrak s\) mapping isomorphically to
\(\mathfrak{so}(V)\), by splitting off the kernel. It acts nontrivially
on \(W\) by faithfulness. Apply the weight calculation of ZP7 to
the Hodge grading (weight \(p\) on type \((p,q)\)). On
\([\mathfrak s,W]_{\mathbf C}\) that grading equals \(h+\tfrac12 I\),
with \(h\) the lift in \(\mathfrak s_{\mathbf C}\) of the grading on
\(V\). In particular **every rational \(\mathfrak s\)-submodule**
of \([\mathfrak s,W]\) is a Hodge substructure. Its complexification
is stable under the grading, which determines the decomposition in
weight one.

**Rational spin modules.** Use minus cup product for the quartic
and cup product for the cubic. With \(U\) the hyperbolic plane,
the rational spaces in question are
\[
 V=L\perp D,\qquad L=U^2\perp E_8^2,\qquad
 D=\langle4\rangle\ \text{or}\
 \begin{pmatrix}2&1\\1&2\end{pmatrix},
\]
respectively. See [Madapusi Pera, §§2.10, 4.1 and 5.13](sources/madapusi-pera-1301.6326v3.pdf).
For the quartic the complement of \(e-2f\) in the extra hyperbolic
plane is spanned by \(e+2f\). The hyperplane is primitive by rank
one and evenness. The cubic uses the degree-four primitive lattice.
Use the Clifford convention \(v^2=(v,v)/2\).

The graded algebra \(C(L)\) is a split endomorphism algebra on
a graded space of dimension \(2^{10}\). For each \(U\) use exterior
multiplication and contraction on the exterior algebra of one line.
For \(E_8\) the rational quadratic form is \(\sum x_i^2/2\),
isometric to eight squares by \(x_{2i-1}=u_i+v_i,\ x_{2i}=u_i-v_i\).
Use the octonions with norm eight squares over \(\mathbf Q\).
On two copies take \(x\) to the odd operator with off-diagonal
blocks \(L_x,L_{\bar x}\) of left multiplication. It squares to
the norm by alternativity. These representations are isomorphisms
of Clifford algebras onto full endomorphism algebras by simplicity
in even dimension and equality of dimensions. Take their graded
tensor product, of module dimension \(2^2\cdot16^2\).

Let \(P_L\) be the parity operator on this module. The ordinary tensor
product \(C(L)\otimes C(D)\) represents \(V\) by \(x\otimes1\) on
\(L\) and \(P_L\otimes y\) on \(D\). This generates the full tensor
product and respects parity. The even algebra has diagonal blocks in
\(C^+(D)\) and off-diagonal blocks in \(C^-(D)\). Conjugating on the
second block by an invertible vector of \(D\) makes **all** blocks
even. It follows that
\[
 C^+(V)\simeq M_{1024}(C^+(D)),\qquad
 C^+(D)=\mathbf Q\quad\text{or}\quad\mathbf Q(\sqrt{-3}).
\]
In the binary case an orthogonal basis has quadratic values \(1,3/4\),
so its Clifford product squares to \(-3/4\).

Let \(S\) be the simple rational column module, of dimension \(1024\)
or \(2048\). It stays simple as a rational \(\mathfrak s\)-module
since bivectors and scalars generate \(C^+(V)\). Over \(\mathbf C\)
this is spin or the sum of the two half-spins. Indeed for a split
even space the exterior algebra of a maximal isotropic space realizes
the full Clifford algebra, with the two parities giving the even
algebra modules. In odd dimension the even algebra acts on the whole
exterior algebra, by identifying it over \(\mathbf C\) with the full
Clifford algebra on the complement of a unit vector. The diagonal
bivectors act by the occupation operators minus \(1/2\), giving the
weights used above.

Thus \(\operatorname{Hom}_{\mathfrak s}(S,W)\ne0\) after extension to
\(\mathbf C\), and hence over \(\mathbf Q\) by linear equations.
Embed \(S\) in \([\mathfrak s,W]\). This Hodge summand is \(H^1(A)\)
for an isogeny factor \(A\) of \(B\) over \(k\). Indeed a Hodge
projector exists by polarization. After clearing denominators it is
induced by an endomorphism of the complex abelian variety by the
description via lattices and complex structures. This endomorphism
descends to \(k\) by rigidity (spread it to a connected base over
\(k\) and specialize at a \(k\)-point). Take its image.

**From the factor to periods.** The full \(C(V)\) is a direct sum
of copies of \(S\) as a left \(C^+(V)\)-module. Left multiplication
gives \(V\hookrightarrow\operatorname{End}_{\mathbf Q}(C(V))\),
equivariant for the bivector Lie action since the commutator with
a vector is the orthogonal action. Some matrix block is a nonzero
\(\mathfrak s\)-map \(V\to\operatorname{End}(S)\), necessarily
injective. It is Hodge because the scalar \(1/2\) drops out in
the commutator with the grading.

To verify algebraic de Rham coordinates, precompose with the
projection \(P\to V\) above. This is now a Hodge map between
tensor constructions on abelian varieties over \(k\). By
[Deligne, Proposition 2.9(a) and Main Theorem 2.11](https://www.jmilne.org/math/Documents/Deligne82.pdf)
it is absolute Hodge and has de Rham realization over \(k\).
Indeed polarizations and Künneth put each tensor in the twisted
cohomology of a product of abelian varieties. Apply the theorem
over \(\mathbf C\) and descend the absolute class to the algebraically
closed field \(k\). Compose with \(V\to P\) to recover the injection
with this compatibility. If \(j_B,j_{\rm dR}\) are its two matrices,
and \(M_A\) is the degree-one comparison, then
\[
       j_B M_Y=(M_A\otimes M_A^{-t})j_{\rm dR}.
\]
A rational left inverse of \(j_B\) gives the promised field inclusion.
This proves ZP5 independently of (O) and of the algebraicity of a
Kuga–Satake cycle.

## Passing to all coefficients

To prove ZP4 choose a finite list of coefficients from \(L_d\).
Use the selected primitive blocks (both types for \(d<512\), cubics
for \(512\le d<1024\)), the Tate line, one Fermat curve covering all
Gamma arguments including the \(C_a\), the finitely many systems
of ZP6, and the finitely many abelian \(H^1\)'s needed to write the
coefficients. All of these are compatibly presented over one number
field. The Fermat and Tate blocks and the ZP6 systems together have
solvable connected closure, being a subgroup of a product of such
groups after a finite extension.

By ZP7 the dyadic group contains the selected \(H\) fixing all these
auxiliaries. This inclusion holds for the descended group in (O) by
faithful scalar extension. First work over the actual field of auxiliary
matrix entries. Clearing denominators and applying (O) gives vanishing
on the entire product of the selected SO torsors at the **fixed**
auxiliary matrices. The dominant projection proved for (3) forces all
specialized coefficients to vanish. For the ratios use the projective
quadric argument, clearing the denominators on its nonempty open.
Thus the respective lists stay independent over the auxiliary field.
The Fermat argument and algebraic extension then permit every required
Gamma value (use the recurrence also at \(-1/2\)), so the invertible
row transformations give independence for the ordinary series too.
Every relation over \(L_d\) would use
only finitely many generators. This proves the claimed independence
over the whole field. ZP5 supplies the other inclusions in (7).

In fact at each cutoff, even if the Gamma values are omitted from
the coefficient field, the ordinary values of the corresponding block
are **algebraic** over the abelian periods alone. All Gamma arguments
in (1) have denominators dividing 108 for the quartic or 96 for the
cubic. Use the Fermat curve of that degree. The eigenspaces described
above group into rational character orbits of size at most
\(\varphi(m)\le36\). The sum of the character idempotents in an orbit
is a rational group algebra projector, acting on the Jacobian over
\(k\). Clearing denominators and taking its image gives an isogeny
factor of dimension at most 18. The projectors sum to the identity
on \(H^1\), so the Fermat periods lie in the field of these small
abelian periods by the Abel–Jacobi isomorphism in degree one and
isogeny invariance. The Tate period follows from an elliptic
determinant. The beta identities now give the required algebraicity.
Thus adjoining Gamma values does not lower either first dimension
of dependence.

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
The normal-crossings suspension, the shared grading, the rational
spin factors and the de Rham descent in ZP4–ZP7 are written arguments
and also await independent review.
The statement and proof of the orbit implication in the cited version
were inspected, without an independent verification of its underlying
comparison estimates. All uses of (O) remain conditional.
