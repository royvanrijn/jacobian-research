# Averaging the degree-ten pair components for Erdős #364

Let \(C(X)\) count centers \(2\le n\le X\) of three consecutive positive powerful integers. Using the fixed-shift component and lattice estimates of [Plymesser's powerful-products preprint](sources/plymesser-powerful-products-hexagon2611.00602-v1.0.1.pdf) and the published affine curve bounds of [Castryck–Cluckers–Dittmann–Nguyen](sources/castryck-cluckers-dittmann-nguyen-dimension-growth-2020.pdf),

\[
C(X)\ll_\varepsilon X^{\vartheta+\varepsilon},\qquad \vartheta=\frac6{25}-10^{-7}.
\]

The degree-ten components are counted by averaging over pair intervals. A large leading form gives a direct gain in the affine curve count. When both of two leading forms are small, a boundary point determines a short list of reduced lattice directions, which bounds the number of such intervals. A varying rectangle in the contact determinant keeps the few poorly balanced pair windows within this budget. The argument counts all pair points on the selected components, so it applies in particular to those that extend to fundamental triples.

A [separate pointwise estimate](#scope-of-the-elliptic-estimate) gives a subpower bound on every smooth bidegree-two pair component using class-group torsion and a uniform cubic count.

## Pair selection and the contact width

Use the notation and [stability estimate for the old pairwise bound](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#the-only-maximizer-of-the-pairwise-bound). Work where the old envelope is greater than \(\vartheta\). The tolerance \(77/320-\vartheta=1/1600+10^{-7}\) is less than \(1/1500\). All three pair sums are within \(\kappa=(8/9)\sqrt{1/1600+10^{-7}}\) of \(1/3\), since the middle sum lies between the two adjacent sums in sorted order. Put the three exponents in increasing order, write \(s_* = 103/305\), and select whichever adjacent pair in this ordering has sum \(s\) farther from \(s_*\). The shifts in the original integers are still 1 or 2. If \(\Delta\) is the difference of the selected kernel exponents and \(\tau=s_*-s\), then \(\Delta\le 2|\tau|\): the difference of the two adjacent sums is the span of the three exponents. The bounds \(|\tau|\le\kappa+4/915<1/35\) and \(\Delta\le2\kappa<1/20\) have fixed slack.

Write the selected fixed-shift equation as \(e^3v^2-d^3u^2=h\) with \(h\in\{1,2\}\). The size parameters \(D,E,U,V\) satisfy \(D^3U^2=E^3V^2\), the common pair-window scale. This is comparable to the dyadic height \(X\), with \(O(1/\log X)\) changes in the window exponents. Set

\[
m_0=\frac{57}{305},\qquad \xi=10^{-8},\qquad
m=m_0-\min\{\tau^2/2,1/5000\}+\xi.
\]

There is a bounded-degree pair auxiliary equation in each normalized kernel-ratio interval of width \(X^{-m}\). To prove this, use contact polynomials as in [the quadratic companion, §§5.2–5.3](sources/plymesser-powerful-quadratics-hexagon2611.00699-v1.0.1.pdf), but vary the degree rectangle with \(s\). Let \(b=3(1+\tau)\) and \(a=2(1-\tau)\), and take the integer rectangle of bidegree \((\lfloor bL\rfloor,\lfloor aL\rfloor)\) for a sufficiently large fixed \(L\). The first slope locally has weight \(m\), and the error from its smooth graph has weight 1. The graph in normalized coordinates is \(z=r^{3/2}+O_h(X^{-1})\). Each contact polynomial of bidegree \((2,1)\) or \((1,2)\) can be chosen with weighted order at least \(5m\), by imposing five homogeneous conditions on the six coefficients to cancel the pure first-variable jets. The weight-1 terms cause no loss since \(5m<1\).

Here is the resulting weight calculation for the variable rectangle. For \(a\le b\le2a\), spend \(rL\) factors on the two contacts. The maximal residual area in units of \(L^2\) is

\[
\mathcal A(r)=\begin{cases}
(b-2r)(a-r),&0\le r\le b-a,\\
(b+a-3r)^2/4,&b-a\le r\le(b+a)/3.
\end{cases}
\]

Indeed the residual rectangle for \(kL\) factors of bidegree \((2,1)\) and \((r-k)L\) of bidegree \((1,2)\) has sides \(b-r-k,a-2r+k\). These sides become equal at the maximizing choice \(k=(b-a+r)/2\) when it is feasible, and otherwise the maximizing choice is \(k=r\). Taking integer parts incurs an \(O(L)\) error in the area. The number of jets below weight \(zL\) is \(z^2 L^2/(2m)+O(L)\) at bounded nonnegative \(z\). Multiplication by the chosen contact factors therefore gives a lower bound of \(L^2(\mathcal A(r)-(z-5mr)_+^2/(2m))+O(L)\) on the dimension of the order-\(zL\) subspace. Integrating a nonnegative lower envelope of these dimensions gives a lower bound on the weight of any full rank Taylor coefficient minor, by counting how many of its independent functionals can have weight below each level.

For the integral, write \(j=b-a\) and \(k=2a-b\). The maximizer leaves \(r=0\) at \(z_1=(b+2a)/5\), reaches \(r=j\) at \(z_2=5mj+3k/5\), and reaches \(r=(a+b)/3\) at \(z_3=5m(a+b)/3\). This follows by differentiating the two quadratic expressions for \(\mathcal A(r)-(z-5mr)^2/(2m)\), with \(r\le z/(5m)\). The envelope is \(ab-z^2/(2m)\) up to \(z_1\), adds \((5z-b-2a)^2/(2(25m-4))\) up to \(z_2\), and equals \(9(z_3-z)^2/(2m(50m-9))\) up to \(z_3\). Its integral is

\[
I=\left(\frac{10m}{3}+\frac8{15}\right)j^3
 +\left(\frac{15m}{2}+\frac65\right)j^2k
 +\left(5m+\frac9{10}\right)jk^2
 +\left(\frac{10m}{9}+\frac15\right)k^3.
\]

The weight lower bound is \(I L^3+O(L^2)\). Clearing the rows and undoing the column normalization in the full rectangle costs \((D E)^{\lfloor bL\rfloor/2}(U V)^{\lfloor aL\rfloor/2}\) per row up to a fixed factor. Thus the leading cost of the determinant is \(ab(sb+(1-3s/2)a)L^3/2\) in the exponent of \(X\). The window convention changes coordinate exponents by only \(O(1/\log X)\). The surplus in the leading coefficient is

\[
\frac{305}{18}(m-m_0) + 18\tau^2 +\frac{25}{6}(m-m_0)\tau
 +\left(\frac52-\frac{175m}{6}\right)\tau^2
 +\left(\frac{77}{30}+18s-\frac{935m}{18}\right)\tau^3.
\]

This is uniformly positive. For example, use \(m-m_0\ge-\tau^2/2+\xi\), \(|m-m_0|\le\tau^2/2+\xi\), \(5/2-175m/6>-3\), and \(|77/30+18s-935m/18|<2\) on the indicated intervals. The lower bound has positive coefficients on both \(\tau^2\) and \(\xi\) after using \(|\tau|\le1/35\). Taking \(L\) fixed large enough for the strict surplus, the same Taylor truncation and integer determinant argument as in the preprint gives the auxiliary equation. Cofactors of the bounded-size evaluation matrix have polynomial height in \(X\). Consequently its bounded number of bounded-degree components can be handled by the original pair component estimates with this value of \(m\).

## The two plane projections of a pair component

Let \(\Gamma\) be a geometrically integral \((2,2)\) component, and use the two reduced integral coordinate blocks \(\lambda,\nu\) of the pair lattice. Write \(F\) for the section \(e^3v^2-d^3u^2\), in reduced coordinates. Its boundary on \(\Gamma\) is a divisor of degree 10 since \(\Gamma\) contains points with \(F=h\ne0\). Choose bounded integer linear forms \(\ell_b(\lambda),\ell_a(\nu)\) and for the first plane projection take the three sections

\[
F/h,\qquad \ell_b^2\ell_a^2\lambda_0,\qquad \ell_b^2\ell_a^2\lambda_1 .
\]

For the second plane projection take \(F/h\) and \(\ell_b^3\ell_a\nu_i\) for \(i=0,1\). The linear forms can be chosen separately in the projections to avoid all boundary zeros and give birational maps. For the first projection the field of ratios contains the degree-two kernel-block projection field. Its deck involution fixes the \(\lambda\) ratios and does not fix the \(\nu\) ratio. For \(\ell_a=\nu_0+j\nu_1\), invariance of the resulting ratio to \(F/h\) under the involution gives a polynomial identity in \(j\) of degree at most two. This polynomial is nonzero, since invariance of all its coefficients would imply invariance of \(\nu_1/\nu_0\) by taking a ratio of the linear and constant coefficients. At most two integers are excluded this way and at most ten by the boundary. For the second projection the analogous test uses the cubic \(\ell_b^3\) and excludes at most three integers beyond the boundary exclusions. Choosing from bounded lists works uniformly, including for singular geometrically integral components.

The maps are basepoint-free on the curve and birational, so their plane images have degree 10. The fiber sizes are bounded by 10, by pulling back a line through an image point that does not contain the image. At genuine points \(F=h\) and the affine plane coordinates are integral of height \(O(B)\), where \(B=\max(1,L_1^3T_1^2)\) in the notation of the pair lattice estimates. In each projection the degree-ten part of the primitive plane equation vanishes on the corresponding reduced block ratios of every boundary point, since the ratio of the two nonzero-section coordinates at infinity is precisely that block ratio. This uses the actual affine boundary, without a Weierstrass conversion.

For a primitive degree-ten plane equation \(f\) with highest form of coefficient norm \(H=\|f_{10}\|\), [Castryck–Cluckers–Dittmann–Nguyen, Corollary 4.2.4](sources/castryck-cluckers-dittmann-nguyen-dimension-growth-2020.pdf) bounds the affine integral points by

\[
\ll B^{1/10}H^{-1/100}(1+\log H+\log(2B)) + \log(2B).
\]

Put \(\gamma=75m-14+10^{-5}>0\). If either plane projection has \(H\ge X^\gamma\), the corresponding component contributes \(\ll_\varepsilon X^\varepsilon(1+B^{1/10}X^{-\gamma/100})\). The logarithm in \(H\) is absorbed using the decreasing function \((\log H)H^{-1/100}\) above a fixed threshold; no upper bound on the full plane equation is needed. The pair exponents differ by less than \(1/20<2m/3\), so the usual reference heights satisfy \(L_*^3T_*^2\asymp X^{1-5m/2}\). Summing the lattice moments gives exponent

\[
m+\frac{1-5m/2}{10}-\frac{\gamma}{100}=\vartheta.
\]

## Counting intervals with small leading forms

Let \(\eta=1/8000\). Intervals where \(L_1>X^\eta L_*\) or \(T_1>X^\eta T_*\) are affordable by the ordinary affine bound. The two lattice tails in [Plymesser, Lemma 6.1](sources/plymesser-powerful-products-hexagon2611.00602-v1.0.1.pdf) give \(O(M2^{-2j})\) intervals where either scaled first-minimum reciprocal exceeds \(2^j\), for \(M\asymp X^m\). In bins with indices \(i,j\) for the two reciprocals, the count is \(O(M2^{-2\max(i,j)})\) and the weight from \(B^{1/10}\) is \(O(L_*^{3/10}T_*^{1/5}2^{3i/10+j/5})\), with negative indices capped at zero. Summing the tail saves \(X^{-(3/2)\eta+\varepsilon}\). Its exponent is at most \(1/10+3(m_0+\xi)/4-(3/2)\eta<0.239976442<\vartheta\). In all remaining intervals the ordinary per-component bound is \(\ll_\varepsilon X^{(1-5m/2)/10+\eta/2+\varepsilon}\).

For a degree-ten component with both leading forms of height less than \(X^\gamma\), each of the two reduced block ratios of every boundary point lies in a set of \(O(X^{11\gamma})\) directions, obtained from all nonzero integer binary forms of degree 10 with coefficients bounded by \(X^\gamma\). There is a boundary point far from the interval center in at least one original normalized block. In the ratios \(x=d/e, y=v/u\), the boundary is parametrized by \(x=t^2,y=t^3\). The pullback of a nonzero \((2,2)\) equation has degree at most 10, with no \(t^9\) term. It is nonzero since the boundary curve has bidegree \((3,2)\). If the degree drops, \(t=\infty\) is a boundary point. Otherwise the sum of the roots is zero, so a root has nonpositive real part. On rescaling \(x,y\) by \(D/E,(D/E)^{3/2}\), the same statement holds for the rescaled \(t\). A normalized boundary direction near both positive centers \(\rho,\rho^{3/2}\) would have \(t=y/x\) near \(\sqrt\rho>0\) in those rescaled coordinates. Thus the far direction has chordal distance bounded below by an absolute positive constant in at least one of the blocks, uniformly in \(\rho\) in the compact ratio chart.

Here is the interval count for a fixed direction from the small-form list. In the kernel block its lattice is obtained by scaling \((d,e)\) to \((M(d/D-\rho e/E),e/E)\), up to bounded constants. The square-part case uses \((V,U)\) and center \(\rho^{3/2}\). Denote the two physical scales for the block by \(S\ge S'\). Let \(g_1,g_2\) be the reduced lattice basis and \(P\) the corresponding unimodular basis in the original integer coordinates. The reduced angle is bounded away from zero, the covolume is comparable to \(M/(SS')\), and on the retained intervals

\[
\|g_2\|\ll X^\eta\sqrt{M/(SS')},\qquad
\|g_2\|/\|g_1\|\ll X^{2\eta}.
\]

The two normalized original rows as linear forms in reduced coordinates differ, after multiplying one by the center ratio, by a form of norm \(O(\|g_2\|/M)\). At a far complex direction this difference has size at least a constant times the maximum of their absolute values, by the chordal distance formula. Hence the reduced direction is within \(O(X^{-m+2\eta})\) of the rational kernel direction of the row of \(P\) corresponding to the larger physical scale \(S\). To see the normalization in this distance estimate, the normalized row has norm \(\gg\|g_1\|\) by the covolume and the bound on the norm of the other scaled row. This also holds for the numerator row by reversing the normalized slope, whose center is bounded above and away from zero. The primitive rational direction has height \(O(X^\eta\sqrt{MS/S'})\). Farey separation gives \(O(1+X^{4\eta}S/S')\) possibilities for it in the chordal neighborhood. The same bound applies around a nonreal direction: if the neighborhood contains rational directions, their pairwise separation inside it gives the usual real packing estimate.

A fixed such rational direction determines the corresponding integer row up to sign. It allows only boundedly many intervals. To prove this, divide each reduced basis column by its length. The scaled matrix and its inverse are bounded, so some column has its normalized larger original entry of magnitude \(\gg\|g_j\|\), where \(g_j\) is that column. At that index the ratio of the smaller raw entry to the larger is \(O(S'/S)\). All completions of the fixed primitive row to determinant \(\pm1\) differ by integral multiples of the fixed row after fixing the determinant sign. For either choice of index, the bound on the ratio allows only \(O(1)\) multiples. Finally, the matched column's normalized ratio is within \(O(1/M)\) of the interval center, or of its reciprocal if the numerator row was fixed. For the square-part block the center is the \(3/2\) power of the kernel center. Each of these center maps preserves grid separation up to fixed factors. Thus each full basis allows \(O(1)\) intervals.

In the kernel block \(S/S'\ll X^\Delta\), and in the square-part block \(S/S'\ll X^{3\Delta/2}\). Consequently at most \(O(X^{11\gamma+3|\tau|+4\eta})\) retained intervals can contain a degree-ten component with both leading forms small. Each interval has a bounded number of components. The saving of their summed bound below \(6/25\), before the arbitrary \(\varepsilon\), is at least

\[
\frac{39}{6100}+\frac{3299}{4}\min\{\tau^2/2,1/5000\}
   -3|\tau|-\frac92\eta-\frac{3299}{4}\xi-11\cdot10^{-5}.
\]

In the uncapped case the minimum of the quadratic part after the \(39/6100\) term is \(-18/3299\). In the capped case use \(|\tau|\le1/35\). The resulting upper exponent is less than \(0.239743504<\vartheta\) in both cases. This completes the degree-ten count. Curves with both bidegrees at least two other than \((2,2)\) have lifted degree at least 12 and summed exponent at most \(m+(1-5m/2)/12<0.231284162<\vartheta\) by the ordinary affine bound. A \(\mathbb Q\)-irreducible but geometrically reducible curve contributes only boundedly many rational intersections with its conjugate components. The fixed-ratio and bidegree-one cases are covered by the fixed-shift component estimates, and the exterior boxes by the old pairwise estimates. Summing the dyadic boxes yields the stated bound.

## Uniform rational points on a smooth plane cubic

For every \(\epsilon>0\), **every** smooth plane cubic \(C/\mathbb Q\)
and \(T\ge3\),
\[
             \#\{P\in C(\mathbb Q):H(P)\le T\}\ll_\epsilon T^\epsilon,
             \qquad H([x:y:z])=\max(|x|,|y|,|z|)
\]
in primitive integral coordinates. The constant is independent of the
equation. This argument uses the [bounded-degree torsion input](ABC_ROOT_RATIO_MIXED_COVERS.md#the-pointwise-torsion-input)
at order two. It is separate from the averaged argument above.

**A small model when there are many points.** With at most nine points
there is nothing to prove. Otherwise evaluate the ten cubic monomials
at ten distinct points in the box. The matrix has rank nine since any
independent second cubic would give more than nine intersections with
the smooth, hence geometrically integral, cubic by Bézout. The maximal
minors of nine independent rows give an integral equation with
coefficients \(O(T^{27})\). Choose one of the ten points and send
\([0:0:1]\) to it by a linear substitution with this point as the last
column and two coordinate vectors completing a basis. Coefficients
remain \(T^{O(1)}\). The new equation has the form
\[
             L(X,Y) Z^2 + Q(X,Y)Z + R(X,Y)=0
\]
of degrees \(1,2,3\) in the indicated binary forms, with \(L\ne0\)
by smoothness at the point. Projection to \([X:Y]\) is a degree-two
map on the smooth curve, with function field given by a square root of
\(\Delta=Q^2-4LR\). The source has genus one, so Riemann–Hurwitz
gives four geometric branch points. These are precisely the odd
multiplicity zeros of the binary quartic, which must therefore be
squarefree. By testing five distinct bounded directions, arrange
that infinity is not a root by a bounded linear substitution.

**Uniform rank bound.** Write
\(\Delta(x,1)=a\prod_{i=1}^4(x-\alpha_i)\) and let \(K\) be its
splitting field. Then \([K:\mathbb Q]\le24\) and
\(|D_K|\le T^{O(1)}\). Indeed the \(a\alpha_i\) are integral, with
all conjugates polynomially bounded by the root bound. A linear
combination of them with coefficients \(1,j,j^2,j^3\) generates \(K\)
for some bounded integer \(j\), since each pair of distinct embeddings
excludes at most three choices. Its polynomial discriminant bounds the
field discriminant by the index formula.

Over \(K\) take the branch point at \(\alpha_4\) for the origin.
With \(w^2=\Delta(x,1)\), put \(u=1/(x-\alpha_4)\) and \(v=u^2w\).
Then
\[
 v^2=a\prod_{i=1}^3(1+(\alpha_4-\alpha_i)u).
\]
Writing \(c\) for the leading coefficient on the right, scale
\((u,v)\mapsto(cu,cv)\) to obtain the monic model
\(E:y^2=\prod_{i=1}^3(x-e_i)\) of the Jacobian over \(K\).
Let \(S\) consist of the primes of \(K\) over
\(2a\operatorname{disc}(\Delta(x,1))\).
Away from \(S\) the roots \(\alpha_i\) are integral with unit
differences, so \(c\) is a unit and the \(e_i\) are integral with
unit differences. For \(P=(x,y)\in E(K)\), every nonzero \(x-e_i\)
has even valuation there. At a pole all three valuations coincide
and their sum is even. At an integral \(x\) at most one is positive,
and at a branch point the other differences are units.

Here is the descent in detail. The homomorphism
\[
 E(K)/2E(K)\longrightarrow
      \operatorname{Hom}_{\rm cont}(\operatorname{Gal}(\overline K/K),E[2]),
 \qquad P\longmapsto(\sigma\mapsto\sigma A-A),\quad 2A=P
\]
is injective since all of \(E[2]\) is rational over \(K\), and a
fixed half belongs to \(E(K)\). The origin has the trivial image.
For a finite point choose \(r_i^2=x-e_i\) with \(\prod r_i=-y\).
Writing \(s=\sum r_i\), \(t=\sum_{i<j}r_ir_j\), a half is
\((x+t,-y-st)\). Indeed the line of ordinate \(-y-sz\) at abscissa
\(x+z\) cuts out \(z(z-t)^2=0\) by expansion, including the flex
case. Thus both quadratic characters of the image factor through
the extension obtained by adjoining these square roots. The corresponding
squareclasses lie in the span of the nonzero \(x-e_i\), since the
sign characters on the roots generate the dual of the Galois group.

Let \(V\) be the group of squareclasses in \(K^\times\) having even
valuations outside \(S\). Recording parity on \(S\) gives
\[
                 |V|\le 2^{|S|+[K:\mathbb Q]}
                            |\mathrm{Cl}(K)[2]|.
\]
Indeed in the kernel of parity the principal ideal is a square
\(\mathfrak a^2\), giving the class of \(\mathfrak a\) in two-torsion.
The remaining kernel is units modulo squares. Its size is at most
\(2^{[K:\mathbb Q]}\) since the logarithmic unit image is discrete
in the norm hyperplane (bounded conjugates give finitely many
algebraic integers), with finite cyclic kernel. A discrete subgroup
of a real vector space is free of rank at most its dimension.

The rational integer defining \(S\) is nonzero of size \(T^{O(1)}\).
Thus \(2^{|S|}\ll_\eta T^\eta\) for every \(\eta>0\), by bounding
\(2^{24\omega(n)}\ll_\delta |n|^\delta\) for each fixed \(\delta>0\).
The torsion input gives the same estimate for \(|\mathrm{Cl}(K)[2]|\).
By [Mordell–Weil over number fields](sources/milne-elliptic-curves-2006.pdf),
Chapter IV, finite basis theorem, for \(r=\operatorname{rank}\operatorname{Jac}(C)(\mathbb Q)\)
we obtain, with exponents chosen sufficiently small,
\[
              2^r\le 2^{\operatorname{rank}E(K)}
                   \le |E(K)/2E(K)|\le |V|^2\ll_\eta T^\eta
                    \qquad(\eta>0).
\]

**Choosing the descent parameter.** [Tran, Theorem 1](sources/tran-smooth-cubic-curves-1605.07856v2.pdf#page=2)
(J. Number Theory 189, p. 139) bounds the count on a smooth integral
plane cubic equation uniformly by
\[
                      \ll m^r(T^{2/(3m^2)}+m^2)\log T
\]
for every integer \(m\ge1\). Choose \(m\ge2\) fixed with
\(2/(3m^2)<\epsilon/3\), then take \(\eta<\epsilon/(3\log_2 m)\)
above. This bounds \(m^r\ll_\epsilon T^{\epsilon/3}\) and proves
the claim after absorbing the logarithm. The order of choices matters.
The bound with \((\log T)^{r/2}\) alone would need finer rank control.

## Scope of the elliptic estimate

On any smooth geometrically integral \((2,2)\) curve over \(\mathbb Q\)
in \(\mathbb P^1\times\mathbb P^1\), the number of rational points
with both coordinate heights at most \(H\ge 3\) is
\(O_\epsilon(H^\epsilon)\), uniformly in the curve. If there is a
point in the box, send it to \((\infty,\infty)\) by separate linear
fractional transformations with integral entries \(O(H)\) (use a
primitive row vanishing at each coordinate and a coordinate row).
The new heights are \(O(H^2)\). Apart from at most four points on
the two infinity fibres, the equation is affine of total degree at
most three, as the \(x^2y^2\) coefficient vanishes. Its plane closure
is integral and birational to the original curve of genus one by
adjunction. It is therefore a smooth cubic, since a line, conic or
singular integral cubic has geometric genus zero. Clearing the two
denominators puts its points at projective height \(O(H^4)\). Apply
the uniform cubic bound with a smaller epsilon.

For a fixed interval of the pair argument use the original block
ratios \([d:e]\), \([u:v]\). The lattice changes are invertible on
each projective line, preserving smoothness and bidegree. The positive
coordinates have height \(O(X)\) since \(d^3u^2,e^3v^2\le X+1\).
Each ratio pair determines the four positive integers uniquely:
the two common divisors have cube and square, respectively, dividing
\(h\in\{1,2\}\) and hence are one. Thus there are \(O_\epsilon(X^\epsilon)\)
primitive points per smooth component even before imposing extension
to a fundamental triple. This implies the requested
\(O_\epsilon(X^\epsilon(1+B^{162/1625}))\) with
\(B=\max(1,L_1^3T_1^2)\). Singular components and the joint-cell
collision question are outside this argument. The averaged proof
of the global estimate above uses neither the torsion input nor Tran.
