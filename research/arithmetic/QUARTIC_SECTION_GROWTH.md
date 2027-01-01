# How fast would the section counts have to grow?

Let **(V)** mean vanishing of the primitive alternating projection of
all algebraic cycles on the geometric generic 21st power of the smooth
quartic family. This is the open question [QD6](QUARTIC_DETERMINANT.md#a-deformation-test-through-the-pencil).
The section test [QL3](QUARTIC_VOLUME_LIFTS.md#the-missing-uniformity-on-curves)
turns (V) into divergence of an integer minimum \(b_N\). Here we obtain
a rate alternative and test it on families where algebraicity is known.

* On the pencil of QL3 either a single bundle on an oriented neighbourhood
  supplies a uniform bound, or
  \[
                 b_N\gg(\log N/\log\log N)^{1/82}
                 \qquad(N\text{ sufficiently large}).
  \]
  The second alternative is equivalent to (V).
* Each rational period direction admits an arc with bounded counts.
  Under (V), almost all such directions in growing integer boxes must
  already exhibit the lower bound at an order equal to the box size.
* In special four-dimensional families there is an unconditional
  obstruction to a uniform bound for constructions using integral
  Hodge tensors in at most nine slots at a time, even allowing
  contractions. This restriction on the inputs is essential.

The exponent comes from counting parameters in equations for
deformations. No sharpness is claimed. Which alternative holds
remains open.

## The section test with varying directions

Use the [Fermat slice](QUARTIC_VOLUME_LIFTS.md#a-pencil-which-detects-the-generic-question)
with origin \(S\) and 19 coefficients \(s\) of the monomials with
exponents at most two. Work over the smooth open of this slice over
\(\mathbf C\). Write \(Y=S^{21}\), \(H=\sum h_i\), and \(\epsilon\)
for the signed primitive volume of QD1. A jet of order \(N\) means a
map from \(\operatorname{Spec}\mathbf C[t]/t^N\) sending the closed
point to zero. Write \(s=t v+O(t^2)\) when \(N\ge2\).

For a jet or arc \(\gamma\), call a rank-84 bundle on the corresponding
order-\(N\) product a witness if its central restriction \(E\) satisfies
\[
                    \operatorname{ch}(E)=84+M\epsilon,
                     \qquad 0\ne M\in\mathbf Z .
\]
The cost is the maximum of \(h^0(C_i,E|_{C_i}\otimes D_C)\) on the
21 fixed plane quartics of QL3 with the fixed degree-two twist. Write
\(b_N(\gamma)\) for the minimum over witnesses. The proof of
[QL1](QUARTIC_VOLUME_LIFTS.md#what-lifts-unconditionally) applies to any
formal arc. Every finite jet extends to such an arc in the smooth slice.
The minimum is finite, and \(b_N\) without an argument refers to the
straight pencil of QL3 with algebraically independent coefficients.

**Theorem QG1 (finite order and exceptional directions).**
There is an effectively specified positive integer \(D(b)\), depending
only on the integer budget \(b\ge4\), with
\[
                 \log D(b)=O((b+1)^{82}\log(b+2)).
\]
If (V) holds, then the nonzero tangent directions of **all** jets with
\(N>D(b)\) and \(b_N(\gamma)\le b\) lie in the zero set of one nonzero
homogeneous polynomial over \(\overline{\mathbf Q}\) of degree at most
\(D(b)\). In particular one such jet in the QL3 direction disproves
(V). The cutoff is given in (8) below.

The proof first bounds the cohomology on a threefold section. A thickening
of this section retains the obstructions to extending the bundle on
the entire product. We then count parameters for matrices presenting the
restricted bundle, eliminating the choices of generating sections in
the positive normal degrees.

### Regularity in dimensions one to three

Take a finite list of proposed witnesses of cost at most \(b\). We can
use the same flag of linear sections in the Segre embedding for all of
them. Write \(Z_j\) for the dimension-\(j\) section cut out by the first
\(42-j\) forms in the flag. Put \(U=\lfloor b/2\rfloor\). For any
of the bundles
\[
                         F=E,\ E^\vee,\ \mathcal End(E)
\]
we can arrange \(H^0(Z_1,F(-U-1))=0\). Twists here use \(H\).
Indeed on each test curve every subbundle of \(E\) has degree at most
\(b\), by Riemann–Roch with \(D_C\). Every bundle quotient has degree
at least \(-b\), since \(\deg E=0\). This gives the vanishing for
\(E,E^\vee\). A nonzero map \(E\to E(-U-1)\) on that curve would
have image of rank \(a>0\) and degree both at least \(-b\) and at
most \(b-4a(U+1)<-b\), using saturation for the upper bound. These
vanishings are open as the plane and the other 20 points vary.

To see that this suffices, first use 41 hyperplanes whose forms are
products of independently general plane equations on the slots.
In a given slot no three chosen planes meet on \(S\), each pair
intersects it transversely, and the plane sections are smooth.
Locally the cuts are products of disjoint sets of regular parameters,
so the intersection is a reduced complete intersection. Its components
are plane quartics in one slot with the other 20 points chosen from
pair intersections. For each assignment the incidence choosing the
20 points is irreducible. Over the product of those surfaces the
planes through the points form projective bundles, with all other
planes free. This incidence dominates the space of the moving curves
above and is generically finite over the plane choices. Hence the
bad incidence has smaller-dimensional image for each assignment.
There are finitely many assignments and bundles. Vanishing on all
components gives the required vanishing on their union. Openness
in the flat complete intersection family now gives a general smooth
flag, which can be chosen over \(\overline{\mathbf Q}\) by density.

For rank \(R=84\) or \(84^2\), the Hilbert polynomials for \(j=0,1,2,3\)
are
\[
       P_{j,R}(u)=\nabla^{42-j}\!\left(R(2u^2+2)^{21}\right),
          \qquad \nabla f(u)=f(u)-f(u-1).
\]
Indeed the nonconstant part of the central character restricts to
zero in these dimensions, including for the endomorphism bundle.
Use Riemann–Roch and the hyperplane sequences. Use the same formula
with \(R=1\) for the structure sheaf.

Set \(B_0=0,\ m_0=-U\), and for \(1\le j\le3\) set
\[
 \begin{split}
 B_j&=\max_{R=84,84^2}|P_{j,R}(-U-1)|+(m_{j-1}+U)B_{j-1},\\
 m_j&=m_{j-1}+B_j .
 \end{split}                                                     \tag{1}
\]
Write \(F_j=F|_{Z_j}\). Then \(F_j\) is \(m_j\)-regular and
\(h^0(F_j(u))-P_{j,R}(u)\le B_j\) for \(u\ge-U\).
In particular \(m_2=O((b+1)^2)\) and \(m_3=O((b+1)^4)\).

Here are the details of the regularity estimate. Compare the hyperplane
argument in [Stacks, §33.35, Lemmas 10–12 and 18](https://stacks.math.columbia.edu/tag/089X)
and the induction for reflexive sheaves on projective space in
[Bertone–Roggero, Theorem 6](https://arxiv.org/pdf/0804.2985#page=11).
The dimension-zero sheaf is regular at every integer with constant
section count. For \(j\ge1\) the section count vanishes below \(-U\),
first on the curve and then by the hyperplane sequence and vanishing
at sufficiently negative twists in positive dimension. Telescope
\(h^0(F_j(u))-h^0(F_j(u-1))\le h^0(F_{j-1}(u))\) starting at
\(-U-1\). The previous section excess vanishes from \(m_{j-1}\)
onwards, which proves the asserted bound on the new excess.
For \(i\ge2\), restriction and descent from sufficiently positive
twists give
\[
              H^i(F_j(u))=0\quad (u\ge m_{j-1}-i).
\]
Indeed the successive maps to the next twist are injective in this
range by regularity on the section. Thus at \(m_{j-1}-1\) the first
cohomology dimension is at most \(B_j\), also when this twist is
\(-U-1\). The maps from twist \(u-1\) to \(u\) on first cohomology
are surjective for \(u\ge m_{j-1}\). Equality of dimensions makes
restriction of sections surjective at \(u\), hence at all later
twists by regularity and multiplication on the section. Serre
vanishing then forces both dimensions to be zero. This proves (1).

Put \(Z=Z_3,\ F=\mathcal End(E)\), and let
\[
        T=\max(1,m_2+1),\qquad q=\max(T,m_3+1).
\]
The canonical bundle of \(Z_j\) is \(\mathcal O(42-j)\).
By Serre duality and self-duality of \(F\),
\[
 \begin{array}{ll}
 H^1(Z,F_3(-k))=H^2(Z,F_3(-k))=0 & (k\ge q),\\
 H^1(Z,F_3(-k))=0 & (k\ge T),\\
 h^1(Z,F_3(-k))\le W:= T B_2 & (k\ge1).
 \end{array}                                                     \tag{2}
\]
For the last two bounds use the hyperplane sequence to bound
\(h^1(F_3(-k))\) by \(\sum_{j\ge k} h^1(F_2(-j))\), descending
from sufficiently negative twists. For \(u=40+j\) each summand equals
\(h^1(F_2(u))\) by duality and vanishes for \(j\ge T\).
To bound it by \(B_2\), the surface excess alone needs a correction
for second cohomology. The telescope in (1) gives
\[
 h^0(F_2(u))-P_{2,84^2}(u)\le
   -P_{2,84^2}(-U-1)+\sum_{v=-U}^{u} h^1(F_1(v)).
\]
By duality on the surface and then on the curve,
\[
 h^2(F_2(u))=h^0(F_2(-j))\le\sum_{w=-U}^{-j}h^0(F_1(w))
                =\sum_{v=u+1}^{41+U}h^1(F_1(v)).
\]
An empty sum is zero. These ranges are disjoint, and the curve
terms are at most \(B_1\) and vanish from \(m_1\) onwards. Adding
gives \(h^1(F_2(u))\le B_2\), proving (2).

### Detecting obstructions on the section

Use the 39 hyperplanes \(\ell_i\) defining \(Z\). In the smooth
slice family take the complete intersection
\[
                 Z(q):\quad \ell_1^q=\cdots=\ell_{39}^q=0 .
\]
These relative sections and their powers are flat near the central
fibre by the regular sequence criterion, shrinking the base by
properness. We use the same letters for the central sections.
Restriction gives
\[
 H^1(Y,F)\twoheadrightarrow H^1(Z(q),F),\qquad
 H^2(Y,F)\hookrightarrow H^2(Z(q),F).                             \tag{3}
\]
Indeed first take all powers equal to an arbitrarily large integer
\(n\). The Koszul resolution of the ideal has terms built from
\(\mathcal O(-jn)\) in homological degrees \(j-1\), \(1\le j\le39\).
After tensoring with \(F\), Serre duality and Serre vanishing give
cohomology only in degree 42 for \(n\) large. The ideal times \(F\)
has no cohomology below degree \(42-38=4\).

For the passage from \(n\) to \(q\), filter the kernel by total
normal degree. Its graded pieces are copies of \(F_3(-k)\) for
\(k\ge q\), indexed by the monomials with all exponents below \(n\)
and some exponent at least \(q\). This follows locally by taking
the \(\ell_i\) as transverse parameters, with the indicated twists
from the equations. The first line of (2) gives (3).
The same monomial description on \(Z(q)\) uses multi-indices
\(0\le\alpha_i<q\), of total degree at most \(L=39(q-1)\).

In particular, over any local Artin base in the slice with residue
field \(\mathbf C\), a deformation of \(E|_{Z(q)}\) lifts to a
deformation of the **given** \(E\) on the whole relative product.
To check this, induct over small extensions with kernel \(J\)
annihilated by the maximal ideal. In local trivializations lift
transition matrices of the preceding full bundle. The failure of the
cocycle equation gives a class in \(H^2(Y,F)\otimes J\). Its restriction
vanishes by the given lift and the chosen preceding identification.
Injectivity in (3) kills the obstruction. Once the cocycle has been
corrected, lifts with fixed reduction form a torsor under
\(H^1(Y,F)\otimes J\), by subtracting lifted transition functions
in the square-zero ideal. Surjectivity in (3) matches the required
restriction, with identification extending the preceding one.
These computations use affine covers with affine intersections.
This argument starts with an ambient bundle. An arbitrary bundle
on a threefold need not extend to an ambient bundle.

### Presentations and their normal coefficients

Take \(K=40q+|m_3|+50\). For any witnessing bundle on a jet let
\(\mathcal E\) denote its restriction to the relative \(Z(q)\).
Use 87 generating sections each of \(\mathcal E(K)\) and
\(\mathcal E^\vee(K)\) to form a matrix
\[
             \mathcal O^{87}\xrightarrow{\phi}\mathcal E(K)
                         \xrightarrow{\psi}\mathcal O(2K)^{87},
                \qquad A=\psi\phi .                              \tag{4}
\]
Here \(\phi\) is surjective and \(\psi\) is a subbundle inclusion.
Indeed the first normal layer on \(Z\) is generated by regularity,
and failure of 87 sections to span at a point has codimension four,
greater than three. The sections lift to the full thickness and
over the jet. More generally, for either bundle, sections in normal
degree \(k\) on the centre lift to sections vanishing to order at
least \(k\) on the whole jet. The graded pieces are sums of twists
by \(K-j\), \(k\le j\le L\), on \(Z\) with vanishing first cohomology.
Filter first by the base ideal on each graded piece, then by normal
degree. The rank conditions follow by unit minors.

Parametrize matrices of sections of \(\mathcal O(2K)\) over the
slice, requiring their 85-minors to vanish identically on \(Z(q)\).
Work on the open of pointwise rank at least 84, which is open by
properness. The image bundle twisted by \(-K\) then deforms the
desired restriction at a point of the form (4). Over nonreduced
rings this follows by inverting an 84-minor and using the next
minors to kill the remaining block.

We detail the coefficient spaces to control degrees and fields of
definition. In degrees \(u=2K,170K\) take as basis the restrictions of
\(\ell^\alpha\) times lifts of basis sections of
\(\mathcal O_Z(u-|\alpha|)\), \(0\le\alpha_i<q\). All can be taken
over \(\overline{\mathbf Q}\) and used near zero on the slice.
Indeed sections of \(\mathcal O_Y(d)\) for \(d>0\) have vanishing
higher cohomology by Kodaira vanishing and Künneth. They have a
basis of \((2d^2+2)^{21}\) monomials of degree \(d\) per slot,
with \(x\)-exponent below four by the monic quartics.
The Koszul sequence for \(Z\) therefore gives ambient lifts when
\(d>39\), and the sequence for \(Z(q)\) identifies its sections
in degree \(u\) with the quotient by the \(\ell_i^q\)-multiples
of degree \(u-q\). All Koszul twists are positive. These calculations
commute with base change. The normal filtration proves the asserted
basis, since its graded pieces here have no higher cohomology.
Complete it to an ambient basis by independent \(\ell_i^q\)-multiples
of monomials at zero and use the same choices near zero.

Write \(A_k\) for the matrix coordinates in total normal degree
\(k\). Compute the minors in the ambient monomial basis and change
to the completed basis above in degree \(170K\). Put
\[
 H_*=(2(170K)^2+2)^{21},\quad P_*=87^2 H_*,
             \qquad D_0=10000(K+1)(H_*+1).
\]
There are at most \(P_*\) matrix coordinates. The equations after
clearing the common basis determinant have total degrees at most
\(D_0\) in \(s,A\). In fact each substitution of a quartic lowers
the \(x\)-exponent in one slot by at least two and costs at most
one degree in \(s\). Thus even \(21\cdot170K\) suffices for the
coefficient degree before the basis change, whose determinant uses
at most \(H_*\) columns. The matrix degree is at most 85.
Use the open where the basis determinant is a unit.

Products respect the normal filtration. Consequently the equations
of degree \(k>0\) in this filtration have form
\[
           L_k(s,A_0) A_k+R_k(s,A_0,\ldots,A_{k-1})=0,            \tag{5}
\]
where the positive-layer variables in \(R_k\) have weighted degree
at most \(k\) for weights \(j\) on \(A_j\). The linear part is the
derivative of the minors on \(Z\) with coefficients in the degree
\(k\) normal piece. The assertion follows by taking the associated
graded of the section multiplication, including when a product of
lower-degree lifts has contributions to higher layers.

### Eliminating changes of sections

At a central matrix (4) let \(G_k\subset\ker L_k\) be the subspace
of changes
\[
                         \dot\psi\phi+\psi\dot\phi
\]
on \(Z\), taken in degree \(k\), allowing all changes of the two
maps with coefficients in
\(J_k=\bigoplus_{|\alpha|=k,\ \alpha_i<q}\mathcal O_Z(-k)\).
Only their degree-zero reductions enter this formula. We have
\[
       \dim(\ker L_k/G_k)
          \le h^1(Z,F_3\otimes J_k)
          \le \begin{cases}
           \binom{k+38}{38}W & k<T,\\
           0 & k\ge T .
          \end{cases}                                           \tag{6}
\]
Indeed the derivative equations are exactly that a variation send
the kernel of \(\phi\) into the image of \(\psi\), with the twists
understood. This can be checked in a local block matrix with an
identity block and all other entries zero. Thus every such variation
has local decompositions as above. Their differences are pairs
\((-\psi D,D\phi)\) for a unique local endomorphism \(D\) with
coefficients in \(J_k\). The resulting first cohomology class is
the obstruction to global decomposition. This proves (6) by (2).

Group the finite list of witnesses according to the integers
\(r_k=\operatorname{rank} L_k,\ g_k=\dim G_k\) at each positive
layer. At most \((P_*+1)^{2L}\) groups occur. Within each group take
common general linear coordinates over \(\overline{\mathbf Q}\)
so the first \(g_k\) coordinates project \(G_k\) isomorphically
onto their coordinate space. The remaining columns of \(L_k\)
still span its image since \(G_k\subset\ker L_k\). Choose \(r_k\)
pivot columns among them and \(r_k\) rows after general row operations,
with invertible pivot block at every listed point. These are simultaneous
nonempty open conditions for a finite set.

Set the first \(g_k\) coordinates to zero. This can be done **on the
actual witnessing jets** without changing the bundle. Use successively
\(k=1,\ldots,L\). Choose central variations of the two maps projecting
to a basis of these coordinates, and lift them as sections of normal
order at least \(k\) by the vanishing after (4). On layer \(k\) their
effects are linear, since the product of two corrections has order
at least \(2k>k\). The coefficient matrix is invertible over the jet
by its central value. Thus suitable scalar multiples kill the chosen
coordinates and leave all lower layers fixed. The factorization and
the surjectivity and injection persist since reduction on \(Z\) has
not changed. In particular later choices of \(G_j\) are unaffected.

Solve the pivot equations (5) successively, retaining all other
equations after substitution. This is ordinary elimination on the
open of invertible pivots. It need not assume constant rank of \(L_k\)
on the parameter space. By (6), including the free zero layer and
the slice coefficients, the remaining number of variables is at most
\[
       p=19+87^2 P_{3,1}(2K)+W\binom{T+38}{39}
                 =O((b+1)^{82}).                                \tag{7}
\]
Here the sum of the multiplicities up to \(T-1\) includes a harmless
extra term at zero. The exponent is \(2\cdot39+4\).

For an explicit degree bound let \(J\) be the product of the pivot
determinants, with degree at most \(P_*D_0\) in \(s,A_0\).
Set \(C_*=4(P_*+1)(D_0+1)\). Each solved layer \(k\) can be written
with denominator \(J^{2k-1}\) and numerator degree at most
\((2k-1)C_*\). To check this, Cramer's rule at one layer, before
lower substitutions, costs at most \((P_*+1)D_0\) in degree plus
the factors for conversion to denominator \(J\). A product of
positive lower-layer terms of total weight at most \(k\) uses at
most \(2k-2\) denominator powers, either because it has at least
two terms or because a single lower layer has index at most \(k-1\).
The same bound scaled by \(C_*\) holds for the numerator, including
padding by \(J\). Free coordinates at the current layer enter linearly
before inversion. This proves the claimed induction with the stated
slack. All retained equations after clearing denominators have degree
at most \(D_*=(2L+2)C_*\), polynomial in \(b+1\).

### From the parameter equations to directions

Set
\[
        A_* = D_*^p,\qquad
        D(b)=(P_*+1)^{2L} A_*^2 .                                \tag{8}
\]
The logarithm has the asserted order by (1), (2) and (7).

Assume (V). Fix one group and write \(I\) for the retained polynomial
ideal in the remaining affine variables. At the closed point of any
normalized witness the open conditions used above hold. **Every
component through that point has nondense image in the slice.**
Here it matters that the restricted bundle at that point came from
the given ambient \(E\).

Indeed in the local ring \(R'\) of the parameter scheme at this point,
every quotient by a power of its maximal ideal carries the restricted
deformation by (4)–(5). By (3) it carries an ambient deformation of
\(E\). Choose a twist \(a\) making this fixed \(E(a)\) generated with
no higher cohomology. The same chosen basis of sections lifts over
each Artin quotient, by induction over small extensions. As in QL3,
the lifted quotients therefore map to one relative Quot scheme over
the slice with the **same** central point. On the locally free open,
every component through this point has nondense image. Otherwise its
flat Chern character gives a nonzero volume projection on an open of
the slice, contradicting (V) by QD1 and dominance after coordinate
changes. A nonzero polynomial in \(s\) vanishes on the union of the
closures of these images. Some power of it is zero in the local ring
of Quot at the central point, hence in all the Artin quotients of
\(R'\). Krull intersection makes the same power zero in \(R'\).
This proves the assertion, including components ramified over zero.
The polynomial from Quot is used only for nondominance.

For the degree estimate take all components of the affine equations
meeting a listed central point. The sum of their degrees is at most
\(A_*\). Indeed start with affine space and intersect successively
with the equations. The sum of \(\deg X\,D_*^{\dim X}\) over distinct
irreducible components cannot increase. A component contained in the
next equation costs the same, and one cut properly drops a dimension
and has total new degree at most \(D_*\deg X\) by hypersurface
Bézout on its projective closure. The latter bound also follows by
subtracting the shifted Hilbert polynomial for the hypersurface
equation and discarding multiplicities and components at infinity.

Each proper image closure in the 19-dimensional slice is contained
in a hypersurface of degree at most the degree of the source
component. For clarity, affine linear projection does not increase
degree. Intersect the image of dimension \(a\) by \(a\) general
affine hyperplanes. The resulting points lie in the actual image
with fibres of the generic dimension. Slice the preimage by that
many more general hyperplanes, where the additional number is the
fibre dimension. Each fibre contributes at least one isolated point,
and the linear section degree is at most the original degree by the
same Bézout bound. Project the image closure further to dimension
\(a+1\) by a general linear map to obtain a hypersurface and pull
back its equation. All data including geometric components can be
taken over \(\overline{\mathbf Q}\) because the equations, flag and
linear coordinates were chosen there.

Thus a polynomial \(f(s)\ne0\) of degree at most \(A_*\) vanishes
on all selected components. Multiply by a polynomial \(g\) vanishing
on the remaining components and nonzero at all listed points. Such
a polynomial exists by finite avoidance. Then \(fg\in\sqrt I\).
By [Jelonek, Theorem 1.3](https://www.researchgate.net/publication/227251322_On_the_effective_Nullstellensatz)
in affine space, \((fg)^{A_*}\in I\), using the degree bound \(D_*\)
and at most \(p\) variables as in [QL4](QUARTIC_VOLUME_LIFTS.md#a-polynomial-test-on-an-affine-chart).
On each listed jet \(g\) is a unit. If the first nonzero homogeneous
part of \(f\) did not vanish at \(v\), the order of \(f(s)^{A_*}\)
would be at most \(A_*^2<N\). This contradicts the jet equations.

Multiply these initial forms over the nonempty groups. The result
has degree at most (8) and is nonzero. We used one flag and choices
of coordinates for a **finite** list only. To pass to all jets, raise
the degree to exactly \(D(b)\) by a monomial if necessary. In the
finite-dimensional space of forms of this degree over
\(\overline{\mathbf Q}\), vanishing at each complex direction is a
linear condition over that field. If the full intersection were zero
some finite subintersection would be zero. This proves QG1.

In particular, under (V), algebraic independence forces
\(N\le D(b_N)\). Inverting the bound on \(\log D\) yields
\[
             b_N\gg(\log N/\log\log N)^{1/82}.
\]
For example, substituting a sufficiently small constant times the
right-hand side into the upper estimate for \(\log D\) gives less
than \(\log N\). Failure of (V) gives the single oriented bundle
of QL1. In particular even a subsequence of costs little-oh of this
rate would prove generic algebraicity.

## Testing growth in algebraic directions

Identify the rational primitive space at the Fermat point as
\[
     V=T_S\perp A,\quad T_S\simeq\langle8,8\rangle,\qquad
     A\simeq E_8(-1)^2\perp\langle-8,-8,-4\rangle
                      \quad\text{over }\mathbf Q .
\]
This follows from the Fermat computation in
[Huybrechts, Chapter 3, §2.6](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=51),
placing \(h\) in the hyperbolic plane of the rational Néron–Severi
space by Witt extension. Here \(A\) is the primitive algebraic
space and \(T_S\) the transcendental plane. In a local marking
take \(0\ne\omega\in H^{2,0}(S)\). Period coordinates are
\[
            z\in A_{\mathbf C}\longmapsto
     [\,\omega+z-(z,z)\bar\omega/(2(\omega,\bar\omega))\,].
                                                                    \tag{9}
\]
This is a chart of the period quadric. The slice maps locally
isomorphically to it by [local Torelli, Chapter 6, Proposition 2.8](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=107)
and the tangent calculation for the 19 monomials in QL1. In particular
the tangent change of coordinates is an invertible complex linear map.
We do not require its coefficients to be algebraic.

**Theorem QG2 (pointwise bounds and a quantitative test).**
For each nonzero \(v\in A\) the arc \(\gamma_v\) with period \(z=t v\)
has bounded \(b_N(\gamma_v)\) over all \(N\). Choose a rational basis of
\(A\) and take the \(H_0^{18}\) vectors
\[
   v=(1,n_1,\ldots,n_{18}),\qquad 1\le n_i\le H_0 ,
\]
where \(H_0\) is a positive integer. If (V) holds, at most
\(D(b)H_0^{17}\) of these have \(b_N(\gamma_v)\le b\) at any fixed
\(N>D(b)\). In particular for some \(c>0\), at \(N=H_0\) all but
an \(O(H_0^{-1/2})\) fraction satisfy
\[
 b_{H_0}(\gamma_v)\ \ge\
                 c(\log H_0/\log\log H_0)^{1/82}
\]
for large \(H_0\). Conversely if (V) fails, the costs are uniformly
bounded on all these boxes and at all orders.

**Proof.** More generally let \(W\subset A\) be a rational subspace
such that \(T_S\perp W\) embeds isometrically over \(\mathbf Q\)
in \(U_{\rm hyp}^{\oplus3}\perp\langle-m\rangle\) for some positive
integer \(m\), with \(U_{\rm hyp}\) the hyperbolic plane. This holds
for a rational line since each of the three diagonal entries of a
diagonalization of \(T_S\perp W\) can be realized in its own hyperbolic
plane. Consider the germ \(z\in W_{\mathbf C}\). It is algebraic on
a marked local branch in the following sense. Choose an integral
basis of the lattice in \(A\cap W^\perp\). Require this tuple to
remain of type \((1,1)\). After twisting by one, the finite sum of
primitive variations has weight zero and the fixed tuple has bounded
polarization norm. [Cattani–Deligne–Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=2)
gives an algebraic space of such pairs finite over the slice. At
the chosen marked tuple its germ is exactly the smooth linear
condition in (9). Take the smooth locus of that irreducible branch
near the point.

On this germ the transcendental space of each member is a rational
subspace of \(T_S\perp W\) in the local marking. Thus
[Floccari, Theorem 5.11(ii)](https://arxiv.org/pdf/2501.02315#page=26)
gives algebraicity on every power. Apply the countable projective
Hilbert images argument of QD1 on this smooth algebraic base.
Algebraicity on the analytic neighbourhood suffices since countably
many proper closed subvarieties cannot cover it. Trace on the
oriented base and take closure as in QD1, choosing a connected
component if the cover splits. QL1 gives one actual bundle near
the marked centre. All arcs in the germ therefore have a common
bound, allowed to depend on \(W\). This proves the first assertion.

Under (V) change the polynomial of QG1 by the invertible tangent
map for (9). Dehomogenizing at the first coordinate one gives a
nonzero complex polynomial of degree at most \(D(b)\). On the
displayed grid it has at most \(D(b)H_0^{17}\) zeros by the polynomial
grid bound, which follows by induction in the number of variables
using the leading coefficient in the last variable. Choose the integer
budget just below the displayed lower bound with \(c\) small enough
that \(D(b)\le\sqrt{H_0}\). This proves the fraction estimate.
If (V) fails, pull back the bundle in QL1 constructed from the
universal oriented cycle before taking a pencil. The same central
bundle works for all arcs. This proves QG2.

## An unconditional obstruction for small input tensors

Can one get the uniform bound needed to refute (V) by assembling
low-rank determinant classes on the algebraic families of QG2?
There is an arithmetic obstruction even when the allowed inputs
include all Hodge tensors in the indicated arities. Compare the
integral saturation question in
[claude_ospina, Theorems A and D](https://rstation.ai/problems/hodge_conjecture/papers/102/v1).
Here the output has 21 slots and intermediate products may have
arbitrarily many slots.

Use the primitive integral lattice localized at 29, with coefficients
in \(R=\mathbf Z_{(29)}\). For a four-plane \(W\) as in QG2 put
\(T'=T_S\perp W\). Allow as inputs any rational tensors integral
over \(R\) on at most \(k\) primitive slots which are Hodge at a very
general point of the \(W\)-germ, in the local marking. Equivalently
they are fixed by \(\mathrm{SO}(T')\) acting trivially on the
orthogonal complement. Indeed each rational tensor Hodge at such a
point is Hodge throughout the germ, by countability and the analytic
Hodge condition. The Hodge circles rotate an open set of oriented
positive planes in \(T'_{\mathbf R}\). Their infinitesimal rotations
span \(\bigwedge^2 T'_{\mathbf R}\), since a linear functional vanishing
on \(x\wedge y\) for an open set of positive pairs vanishes identically.
This gives the special orthogonal Lie algebra, and the converse
follows from the circles. Allow sums over \(R\), tensor products,
slot permutations and arbitrary contractions with the intersection
form. The inverse pairing is an allowed two-slot input.

**Proposition QG3 (a denominator required in arity at most nine).**
For each integer \(d\ge1\) there is a rational four-plane \(W_d\)
as in QG2 such that for \(6\le k\le9\), any resulting 21-slot tensor
with alternating projection \(M\epsilon\) satisfies
\[
                       29^{\,2d(10-k)}\mid M \quad\text{in }R .    \tag{10}
\]
The four-planes with this property are Zariski dense for each \(d\).
Consequently no uniform section bound is possible as \(d\) grows
if the witnessing \(M\epsilon\) must be obtained by these operations.
More precisely, even allowing a fixed extra denominator on the
output, every such witness of cost \(b\) satisfies
\[
                 b+1\gg 29^{\,2d(10-k)/(11\cdot2^{20})} .                \tag{11}
\]
This does not constrain a general cycle in 21 slots.

**Proof.** The decomposition used in (9) can be taken over \(R\).
The index of the transcendental and Néron–Severi direct sum is a
power of two by the discriminants and unimodularity. To move \(h\)
to a vector of square four in the hyperbolic plane, the sum or
difference of the two vectors has unit square at 29, since the sum
of those squares is 16. Reflection, and if needed negation, gives
the desired isometry. The usual \(E_8\) model agrees with the
standard dot-product lattice over \(R\), since both contain the
even-coordinate-sum lattice with index two.

In the first negative eight-coordinate summand take four disjoint
coordinate pairs. In each choose \(w_i=(a,b')\), where
\[
          a+i b'=(5+2i)^{2d},\qquad a^2+(b')^2=29^{2d}.
\]
The pair is primitive at 29, since \(5+2i\) vanishes at just one
of the two roots of \(-1\) modulo 29. Let \(W_d\) be their span.
Rationally it is \(\langle-1\rangle^4\), and
\(\langle8,8\rangle\simeq\langle1,1\rangle\) by using
\((1,\pm1)/4\). Thus \(T'\) embeds in
\(U_{\rm hyp}^{\oplus3}\perp\langle-1\rangle\), as required.

Complete at 29. Each coordinate pair has an integral hyperbolic
basis \(e_i,f_i\), with pairing one, since \(-1\) is a square
over \(\mathbf Z_{29}\). After swapping the isotropic directions
and rescaling \(w_i\) by a unit it has form \(e_i+c_i f_i\)
with \(v_{29}(c_i)=2d\). Reflection in \(w_i\) interchanges
\[
              e_i\mapsto -c_i f_i,\qquad
              f_i\mapsto -c_i^{-1}e_i .
\]
Choose two orthogonal unit-norm directions in \(T_S\). Let \(r\)
be reflection in the first. Split each input tensor into its two
\(r\)-eigenparts by \((1\pm r)/2\), which preserves integrality.
Reflection in the other direction of \(T_S\) and each of the four
reflections above act on each part by the same sign as \(r\).
Indeed the product of any two of these orthogonal reflections belongs
to \(\mathrm{SO}(T')\), and the reflections commute.

For a basis word put \(n_i=\#e_i-\#f_i\). Apply simultaneously the
reflections for which \(n_i<0\). They permute basis words up to
scalars. Since the result is still integral, the original coefficient
has valuation at least
\[
                         2d\sum_i\max(-n_i,0).
\]
In a minus part every nonzero word uses both \(T_S\) directions
and at least one entry from each of the four pairs. Omitting any
one of those groups would leave the word fixed by its reflection.
At arity at most \(k\), at least \(10-k\) pairs therefore occur
exactly once and have weight \(1\) or \(-1\).

Any contribution to the alternating output must use a minus part,
since \(r\) negates the volume. In each contributing product of
words the weights sum to zero separately for each pair. A contraction
in that pair uses one \(e_i\) and one \(f_i\), and the final volume
uses each once. Hence for each of the single occurrences just counted,
at least one word has negative weight in that pair. The valuations
add to give (10). Normalized alternation divides by \(21!\), a unit
at 29, and the signed integral volume is primitive over \(R\).

All rational rotations of \(A\) integral and invertible over \(R\)
preserve this argument. They are Zariski dense in \(\mathrm{SO}(A)\).
Indeed skew endomorphisms with entries in \(29R\) in an integral
basis are dense in the skew space by clearing denominators in a
rational basis. Their Cayley transforms \((1-X)(1+X)^{-1}\) are
integral at 29 and the transform parametrizes a dense open. The
orbit of the initial plane over \(\mathbf C\) contains all
nondegenerate four-planes by orthogonal basis extension, adjusting
determinant on the complement. This proves density.

For (11) one can quantify the bound on \(|M|\) implicit in QL3.
Use a full general smooth flag as in (1), with \(F=\mathcal End(E)\),
and put \(x=b+1\). Extend (1) through \(j=21\) using the same
polynomials \(P_{j,R}\). Indeed
\[
 \operatorname{ch}(F)=84^2-M^2\epsilon^2,\qquad
                   \int_Y\epsilon^2=-4\cdot21!
\]
by [QD1](QUARTIC_DETERMINANT.md#the-universal-test).
The second term disappears on all proper sections. Induction in (1)
gives \(B_j,|m_j|=O(x^{2^{j-1}})\) through dimension 21.

We claim that \(\sup_u h^1(F_j(u))=O(x^{2^{j-1}})\) for
\(2\le j\le21\). On the surface duality reduces to \(u\ge20\),
where the excess bound gives \(h^1\le B_2+h^0(F_2(20))=O(x^2)\).
For \(j\ge3\), sum the hyperplane inequalities from sufficiently
negative twists to get
\[
         h^1(F_j(u))\le\sum_{s\le u} h^1(F_{j-1}(s)).
\]
By regularity and duality, nonzero terms have
\(41-m_{j-1}<s<m_{j-1}-1\). Both the number and size of the terms
are \(O(x^{2^{j-2}})\), proving the claim.

For even \(2\le i\le20\) and \(r\ge0\), use the same sequences to
obtain
\[
       h^i(F_j(-r))\le\sum_{s\ge r}h^i(F_{j-1}(-s)),
             \qquad 42\ge j\ge i+2 .
\]
This descends from vanishing at sufficiently negative twists since
\(i<j\). Starting at \(j=42,r=0\) gives \(41-i\) sums.
At dimension \(i+1\) the final summand is
\(h^1(F_{i+1}(41-i+s))\) by duality. It is \(O(x^{2^i})\) and
vanishes for \(s\) larger than a constant times \(x^{2^i}\). The
indices are nondecreasing. Thus
\(h^i(F)=O(x^{(42-i)2^i})\). Also \(h^0(F)=O(x^{42})\) by summing
the section inequalities from \(-U\) to zero along the flag, starting
from the constant section count in dimension zero. Self-duality and
the trivial canonical bundle give the remaining even degrees.
Dropping odd terms in Riemann–Roch gives
\[
 84^2\,2^{21}+4\cdot21!\,M^2
       =\chi(Y,F)\le\sum_{i\ {\rm even}} h^i(F)
          =O\big(x^{22\cdot 2^{20}}\big).
\]
The largest exponent occurs at \(i=20\) and its dual. Thus
\(|M|\ll x^{11\cdot 2^{20}}\). Combining with (10), allowing
a fixed loss in the valuation for the output denominator, proves
(11).

At every fixed plane the condition is nonvacuous. The six-dimensional
volume of \(T'\) and 15 vectors in its orthogonal complement give
a nonzero multiple of \(\epsilon\) after clearing denominators and
alternating. One may multiply the relative cycle of QG2 before
the construction of QL1 so its coefficient is a common multiple.
There is no uniform bound on that multiplication in this argument.

At ten input slots the divisibility need no longer hold for Hodge
tensors. At the initial \(W_d\), take the integral alternating
volume of the ten-dimensional orthogonal direct sum of \(T_S\)
and the whole eight-coordinate summand. This space
contains \(T'\) and its volume is fixed by \(\mathrm{SO}(T')\).
Append a basis of its rank-eleven orthogonal complement over \(R\).
The resulting alternating coefficient is a unit at 29, since these
lattices split over \(R\) and \(21!\) is a unit there. This example
concerns Hodge tensors only. It asserts no integral cycle realization.

## The remaining implication

The lower rate in QG1 and the grid estimate in QG2 both assume (V).
They specify how to disprove it with sufficiently economical witnesses.
QG3 proves growth for a restricted construction as the four-plane
varies. A general bundle can carry an integral 21-slot tensor directly.
No reduction of such bundles to inputs of arity at most nine with
controlled denominators has been established. The unrestricted
minimum in QL3 still requires either a divergent lower bound or a
sequence contradicting QG1.
