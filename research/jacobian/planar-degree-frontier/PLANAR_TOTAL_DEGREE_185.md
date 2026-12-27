# Plane inversion through total degree 185

**Theorem PlanarTotalDegree185.**
Let \(K\) be a field of characteristic zero and let
\(P,Q\in K[x,y]\) have nonzero constant Jacobian.
If \(\max(\deg P,\deg Q)\le185\), then \(K[P,Q]=K[x,y]\).

The [one-row reduction](PLANAR_PAIRED_FIFTH.md) leaves a
minimal representative over \(\mathbb C\) of degrees
\(135,180\). We exclude that shape. We work over \(\mathbb C\)
below. The reduction includes passage from a finitely
generated field of definition and descent of generation
by faithful flatness.

In a reciprocal variable the leading problem is a pair
of polynomials of degrees nine and twelve. Their
Davenport–Zannier passport gives **248 classes**.
We realize them all by simple lifts at one prime.
Four further coefficient rows suffice. The crucial point
for lifting the obstruction is an exact dependence between
two translation terms and a term coming from variation
of the bracket equation.

The [finite checks](verify_total_degree_185.py) include
the inputs for all classes. This follows the strategy of
classifying leading pairs before testing lower coefficients
in [Niedbala Giraudin's degree-147 calculation](sources/niedbala-giraudin-2611.00896v1.pdf).
Here both the passport and the required polynomial charts
are different.

## Admission on the opposite side

**Lemma PlanarElevenfoldAdmission.**
Suppose a complex plane Keller pair has rectangular
supports with vertices \(u(12,33)\) present for \(u=3,4\)
and \((3,-1)\)-tops proportional to powers \(u\) of
\[
          y^{-3}t(t-D)^{11},\qquad t=xy^3,\quad D\ne0 .
\]
Use \(v=1/y,\ x=v^3(z+D)+g(v)\) for a polynomial \(g\)
of degree at most two, and then allow constant rescalings
of \(z,v\) and of the two outputs \(U,V\).
One can make these choices so that

* \(J_{z,v}(U,V)\) is proportional to \(v\) with nonzero
  constant of proportionality.
* The outputs are polynomial in \(z\), Laurent in \(v\).
  Each term \(z^i v^j\) satisfies \(j\le3u,\ 4j-i\le u\);
  the coefficient at \(v^{3u}\) is
  \(z^{11u}(1+z)^u\).
* At least one of the following holds for both outputs.
  1. Substitution of \(z=1/r,\ v=r^4(W+\ell(1/r))\)
     with \(\ell(z)=az+bz^2+cz^3\) gives polynomials
     in \(r,W\).
  2. At \(v=s^2\), substitution of \(z=Z+1/s\) and
     of \(z=Z-1/s\) gives polynomials in \(Z,s\).

**First side.** The [scalar test](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
at \(D\) applies with \(L=3,\ g_{\rm weight}=2\),
multiplicity eleven and coprime endpoint exponents
one and twelve. The slope in \(t-D\) is
\((21-2)/(77-1)=1/4\) and the remaining exponent is
\(3-11/4=1/4\). No earlier integral shift is possible.
As \(t-D=z+O(v^{-1})\), the two weight bounds and
the indicated highest coefficient up to scalings follow.
The bracket follows by differentiation.

**Splits.** The opposite calculation is the
[degree-135 chart argument](PLANAR_TOTAL_DEGREE_139.md#the-degree-135-chart)
with different powers. Here are the details needed for
this application and for the additional reciprocal chart.
Use large coordinate \(y\), transverse coordinate \(x\)
and weights \((1,-h)\) in that order. At \((-1,3)\)
the common normalized start is \((33,12)\).
The bracket mate is proportional to \(y^{-2}B(t)\) with
\(3B'-2(f'/f)B\) nonzero constant for \(f=t(t-D)^{11}\).
Uniqueness for fixed right side follows from the simple
root. Both roots force zeros, so comparison at infinity
gives degree eight. Its start is \((22,8)\).
Thus [GGV, Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
gives power \(3u\) for the first output on intervening
positive edges. The degree ratios are \(3:4\) for both
total and transverse degrees, and \(12<33\).
Commutation gives the corresponding power for the second
output. Indeed the strict inequality before the endpoint
is \(21(11-4h)>1-h\), and later ties above one of
positive weight are automatically strict.

The divided anchor is \((11,4)\), meaning that the common
weight before powers \(3u\) is \(11-4h\). Earlier pure
shifts have integral orders and preserve both degree ratios
and the primitive direction. For a genuine split the
[opposite primitive test](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side)
excludes \(h\le1\) and requires some multiplicity \(l\)
with \(l(h-1)/(11-4h)\) a positive integer.
The orbit and pole enumeration in the linked chart
argument depends only on the divided anchor and lattice.
It gives the table below, where the multiplicities refer
to the divided base. The chosen root determines \(g\).
For a nonzero chosen root at two use its shift in \(g\);
for either of the opposite doubles use the fractional
shift separately.

| First split | Roots | Chosen multiplicity |
|---|---|---|
| \(2\) | triple and simple | 3 |
| \(5/2\) | double zero, two opposite simple roots | 2 |
| \(5/2\) | two opposite doubles | 2 |
| \(8/3\) | zero and three other simple roots | 1 |

At the chosen root the divided anchor becomes \((3d,d)\)
for the indicated \(d\), by \(11-4h+hd=3d\).
The same power argument up to three applies after
centering, including in the half lattice. The previous
weights stay positive up to the shift, and the new anchor
gives positivity from there up to three. The primitive
direction and degree ratios are unchanged.
The continuation enumeration there allows only the
triple at two followed by simple zero and an opposite
pair at \(5/2\). This is excluded by
[triple split transport](PLANAR_TOTAL_DEGREE_139.md#a-triple-root-followed-by-a-split),
now with \(M=9\), since the two tops of the first output
are precisely the two displayed powers in that lemma.
There is no intervening pure shift. Thus for the opposite
doubles we have the second alternative by centering at
each sign up to slope three. Rescale \(z\) for \(D\)
and then \(v\) for the fractional coefficient.
In all other cases the outputs are polynomial in \(z,v\)
by the weight bound at three. This also holds if no
split occurs before \(11/4\), since the weight at that
endpoint is zero and the transverse exponents are
nonnegative.

**The other root.** We justify the extra assertion about
\(r,W\) in these polynomial cases. With no split before
\(11/4\), we have \(i\le4j\) by that endpoint after
subtracting the earlier shifts. The final constant shift
of \(z\) preserves the inequality. Take \(\ell=0\).

In the other three polynomial cases follow a **different**
root at the first split, simple in the divided base.
Its divided anchor is \((11-3h,1)\). The endpoint \(R\)
is \(5,7/2,3\) for \(h=2,5/2,8/3\), respectively.
Up to \(R\) this gives a bounded chart at that root
after the intervening pure shifts, as we now verify.
The same power corollary at any next tie forces a
linear base, hence only shifts in the current lattice.
Indeed after the first centering, the old monomials cover
the interval up to the centering slope and the new anchor
gives positivity until the tie. The primitive direction
is unchanged. For \(h=5/2\) the only possible further
shift before the endpoint is at three, and for \(h=2\)
the first further shift is at three or four. A shift
at three translates \(f\) but preserves the starting
point, degree ratios and mate start. Hence the same
argument still applies, also on the half lattice.

After a shift at four we use the undivided anchor
\((15,3)\) directly. Commutation until five gives powers
three and four of a base of degree three. A further
tie must have slope \(h'=13/3,9/2,14/3\) by the lattice.
All roots at a genuine split are simple by their orbits.
The required pole orders \((h'-1)/(15-3h')\) are
\(5/3,7/3,11/3\), never integral. Thus these bounded
charts follow from the weight bound at \(R\).

In \(z\) the three charts have the respective forms
\[
 \begin{array}{ll}
 h=2:   &z=A/v+B+Cv+O(v^2),\\
 h=5/2: &z=A/v^{1/2}+B+O(v^{1/2}),\\
 h=8/3: &z=A/v^{1/3}+O(1).
 \end{array}
\]
Here \(A\ne0\) because the chosen center was different.
The final residual parameter is free and bounded in
each case. Invert the center at \(r=1/z=0\), using
\(v,v^{1/2},v^{1/3}\), respectively, as uniformizer.
The inverse has nonzero linear coefficient. Keep the
terms of \(v(r)\) through \(r^3\), and add \(Wr^4\).
This gives exactly the substitution in the first
alternative. Indeed the orders of \(v(r)\) are \(1,2,3\);
an error of order four changes the center in \(z\) by
orders at least \(2,1,0\) in \(r\), respectively, within
the stated widths. Both outputs are bounded at \(r=0\)
for arbitrary fixed \(W\). They are Laurent in \(r\)
with polynomial coefficients in \(W\), so they are
polynomial. This proves admission.


## The 248 leading classes

**Proposition PlanarDegree180LeadingTrees.**
Put \(r=1/z,\ w=z^4 v\) and expand each output as a finite
Laurent sum
\[
           \sum_{k\ge0} r^{u-k} F_{u,k}(w),\qquad u=3,4.
\]
We call \(k=u-4j+i\) the deficit of \(z^i v^j\).
Through deficit four the coefficients are polynomial in
\(w\) of degree at most \(3u\), since a negative \(j\)
would give \(k\ge u+4\). Write
\[
 A=F_{3,0}=\sum_{j=1}^9 p_j w^j,\qquad
 B=F_{4,0}=\sum_{j=1}^{12} q_j w^j .
\]
Then \(p_9=q_{12}=1\), and
\[
   J_{r,w}(U,V)=\kappa r^6 w,\qquad
              3AB'-4A'B=\kappa w,\qquad p_1q_1=-\kappa\ne0 .   \tag{1}
\]
Indeed \(J_{r,w}(z,v)=-r^2\), the first terms use
\(j\ge1\) by nonnegativity of \(i\), and (1) follows
from the highest bracket.

There are exactly 248 classes of the monic \(A,B\)
in (1) up to rescaling \(w\) and restoring monicity.
All admit the normalization \(p_8=1\), and are realized
by the lifts below. Such rescaling is allowed by scaling
\(v\). In the first admission alternative this just changes
the coefficients of \(\ell\) and scales \(W\). In the
second we now allow the shifts to be \(\pm d/s\) with
\(d\ne0\).

**Tree bound.** Put \(P_0=A/w,\ Q_0=B/w\).
Both are squarefree and coprime to one another and to
\(w\), by (1). We have
\[
           \left(\frac{Q_0^3}{wP_0^4}\right)'
                  =\frac{\kappa Q_0^2}{w^2P_0^5}.
\]
The right side has order 20 at infinity. The quotient
thus differs from one to order exactly 19.
The degree-33 passport \((3^{11},4^8 1)\) has coprime parts
collectively, \(11+9\le34\), and the difference attains
degree \(14=34-11-9\). The unique simple root on the
second side fixes zero, so affine equivalence and common
scaling of the pair amount to the stated scaling after
monic normalization. By [Pakovich and Zvonkin, Assumption 1.1 and Proposition 1.4](../../foundations/extended-geometry/sources/pakovich-zvonkin-1509.07973v2.pdf)
the number of classes is bounded by the count of weighted
bicolored plane trees of this passport.

Take the unique black leaf of weight one as root.
Its edge ends at a white vertex, leaving weight two for
its ordered children. At every vertex the incoming edge
determines the start of the cyclic order. To count the
remaining forest with \(b\) black and \(w'\) white vertices,
record the parent color and remaining weight \(t\).
At \(t=0\) the count is one for the empty forest and
zero otherwise. For \(t>0\) choose a first child's edge
weight \(1\le d\le\min(3,t)\) and allocate a nonempty
subset by counts \(i,j\) of black and white vertices to
that subtree. Remove its root of opposite color, count
its children with remaining weight \(4-d\) for black
or \(3-d\) for white, and multiply by the count for the
remaining siblings at weight \(t-d\). Sum over the
weights and allocations, assigning zero to negative
counts. This counts ordered trees without vertex labels.
The initial data \(8,10\), white parent and weight two
give 248 by the function **trees**.

**Simple lifts.** Use the prime \(10007\).
The array **DATA** in the checker supplies a monic
squarefree polynomial in \(x_0\) of degree 248 with
irreducible factor degrees \(1,1,4,4,13,59,166\).
At a root take \(p_1=1/x_0\), and \(p_{9-i}\) for
\(1\le i\le7\) from the respective arrays evaluated
at \(x_0\), all arrays in increasing coefficient order.
In particular \(p_8=1\). With \(p_9=q_{12}=1\), the equations
are
\[
       \sum_{i+j=k}(7i-3k+1)p_{i+1}q_{j+1}=0,\qquad
                1\le k\le18,\quad 0\le i\le8,\quad 0\le j\le11.
\]
The omitted highest equation is automatic.
Solve downwards at \(k=18,\ldots,8\) for \(q_{k-7}\)
with multiplier \(57-3k\). The checker verifies (1)
and the invertible Jacobian of the eighteen equations
in \(p_1,\ldots,p_7,q_1,\ldots,q_{11}\).
Checking at one generator for each irreducible factor
includes all its Frobenius conjugates.

Each point lifts in the ring obtained by adjoining to
the \(10007\)-adic integers a root of a monic lift of
the corresponding factor. This is a complete unramified
ring with the specified residue field. At every step
solve the invertible linear system for the next digit. The
quadratic errors vanish modulo the next power.
The lifted \(p_1\)'s stay distinct, and \(p_8=1\)
fixes the argument scaling. Embed the field generated
over \(\mathbb Q\) by the finitely many lifted coefficients
in \(\mathbb C\). The resulting 248 inequivalent pairs
attain the tree bound. In particular no exceptional
scaling class has been omitted. Only the leading pairs
need integral representatives, and no assertion about
integral lower coefficients of a Keller pair will be used.

## Four further rows

**Lemma PlanarDegree180FourLayers.**
Normalize \(A,B\) as above. Through deficit four each
putative pair, after target adjustments, is given by the
linear constructions below with three free coefficients.
All matrices needed to compute the rows can be chosen
with unit determinants at the corresponding places.

Write \(U_k=F_{3,k}, V_k=F_{4,k}\). Subtract a multiple
of \(U\) from \(V\) so \([w^9]V_1=0\), using \(p_9=1\).
Translate the two outputs to remove their constants.
This preserves either admission condition. In particular
the constant coefficients in \(w\) vanish through deficit
four. Indeed they would require \(i=k-u\) when \(j=0\).
For \(k=u\) the translations remove them. There is one
more possibility, \([w^0]U_4\), which we address below.

At deficit \(k\) the coefficient of \(w^t\) in the bracket
after removing \(r^{6-k}\) is
\[
 \sum_{\substack{0\le d\le k\\i+j=t+1}}
       ((3-d)j-(4-k+d)i)\,[w^i]U_d\,[w^j]V_{k-d}.              \tag{2}
\]
It vanishes for \(1\le k\le4\) by (1).
At \(k=4,t=0\) only the possible constant of \(U_4\)
can contribute, with multiplier \(-q_1\ne0\).
This proves the assertion about constants.

Use a homogenizing variable \(h\), set to one for any
actual solution. Prescribe
\[
           [w^{3u}]F_{u,k}=\binom uk h^k
\]
from the full highest rows \((r+1)^u\). In (2) the
remaining terms linear in the new unknowns \(d=U_k\)
and \(g=V_k\) are the coefficients of
\[
        3Ag'-4Bd'+(3-k)dB'-(4-k)A'g .                         \tag{3}
\]
Solve for the coefficients of \(w^1,\ldots,w^8\) in
\(U_k\) and ten coefficients in \(V_k\). At \(k=1\)
these use exponents 1 to 11 except 9. Thereafter use
1 to 10 and retain \([w^{11}]V_k\) as a parameter,
denoted \(\lambda,\nu,\mu\) at \(k=2,3,4\) in order.
The indicated eighteen columns have rank eighteen for
each \(k\) and each residue representative, by **layers**
in the checker. Select the corresponding independent
rows using these columns. The minors lift to units.
Solving just these rows therefore gives necessary
conditions and commutes with reduction. Additional
equations cannot enlarge the set of solutions.
The coefficients obtained are homogeneous of weight
\(k\) in \(h,\lambda,\nu,\mu\) of weights \(1,2,3,4\),
by induction in (2).

**Two identities in characteristic zero.** We need
dependences between columns, for which a modular rank
alone would not suffice. First,
\[
                 U_1=h\,D,\qquad D=\tfrac38(wA'-A).           \tag{4}
\]
Indeed use \(V_1=\tfrac38 h(wB'-4B/3)\) up to a multiple
of \(A\) adjusting the ninth coefficient. Direct substitution
in (3) using (1) gives zero, the highest rows are correct
and the solution is unique.

Let \(U_{4,\mu}\) and \(U_{4,h\nu}\) denote the coefficient
polynomials of those monomials in \(U_4\). We claim
\[
             D'\ \in\ \operatorname{span}\{U_{4,\mu},
                                             U_{4,h\nu}\}.    \tag{5}
\]
For \(k=3,4\) use the derivation
\[
            E_k=r^{-k}\partial_w-
                        \frac{r^{1-k}}{(7-k)w}\partial_r .
\]
It preserves \(r^6w\,dr\wedge dw\) infinitesimally,
by differentiating the two coefficients after multiplication
by \(r^6w\). Acting on \(r^i F(w)\) gives
\(r^{i-k}(F'-iF/((7-k)w))\).
Thus applying \(E_k\) to both outputs gives a solution
of the linearized bracket equations at the leading row.
For \(k=3\) it also gives the variation at the next row,
using the deficit-one pair, since their bracket at
deficit one vanishes. This uses only (1) and the first
row. Equivalently apply \(1+\varepsilon E_k\) modulo
\(\varepsilon^2\). The variations lower the \(w\)-degrees,
and have no negative powers in the rows used. A constant
in the varied output at deficit \(u\) is removed by a
target translation.

For \(E_4\) the variation of \(U_4\) is \(A'-A/w\),
and that of \([w^{11}]V_4\) is \(12-4/3\).
For \(E_3\) the variation of \([w^{11}]V_3\) is \(11\);
the variation of \(U_4\) is \(h(D'-D/(2w))\).
Any accompanying variation in \(\mu\) is proportional
to \(h\). These variations satisfy the selected rows,
so uniqueness and \(D/w=\tfrac38(A'-A/w)\) prove (5).

## Both admission conditions fail

**Proposition PlanarDegree180FinalExclusion.**
Neither alternative of the admission lemma is possible.

**The two fractional charts.** Write \(u_{k,j}=[w^j]U_k\),
and now let \(d\) denote the fractional shift coefficient,
with \(s_0=d^2\ne0\). Group the terms \(z^i v^j\) in
the first output by \(N=i-2j\). For \(N>0\) the polynomial
\(R_N(t)\) formed using those coefficients at powers
\(t^i\) must be divisible by \((t^2-s_0)^N\).
Indeed the group becomes \(s^{-N}R_N(\pm d+sZ)\).
Different groups cannot cancel at a fixed pair of
exponents of \(s,Z\). This is the
[two-sign test](PLANAR_TOTAL_DEGREE_139.md#two-square-root-charts).

For \(1\le j\le8\) take \(N=2j+1\).
Here \(R_N(t)/t\) is a polynomial in \(t^2\) of degree
at most \(N+1\). Its three highest possible coefficients,
in descending order, are \(u_{0,j+2},u_{2,j+1},u_{4,j}\),
with out-of-range coefficients zero. This follows by
\(k=3+N-2j'\) at index \(j'\) in this group.
Division by \((t^2-s_0)^N\) consequently requires
\[
           u_{4,j}+N s_0 u_{2,j+1}
                   +\binom{N+1}{2}s_0^2 u_{0,j+2}=0.
\]
These are eight linear equations on
\[
     h^4,\ h^2\lambda,\ \lambda^2,\ h\nu,\ \mu,\
                 s_0 h^2,\ s_0\lambda,\ s_0^2 .
\]
The rank is eight in every residue field by **fractional**.
The same nonzero determinant excludes \(h=1\) in
characteristic zero.

**The polynomial substitution.** Introduce \(a,b,c\)
of weights \(1,2,3\) as in the admission lemma.
With \(z=1/r\), the \(r^{-1}\) coefficient in \(U\)
after substituting \(w=W+az+bz^2+cz^3\) must vanish.
In particular we have eight necessary equations
\[
         [z^4 W^j]\sum_{k=0}^4 z^k U_k(W+az+bz^2+cz^3)=0,
                      \qquad 1\le j\le8 .                    \tag{6}
\]
They are homogeneous of weight four. Regard the rows
as vectors indexed by \(j\). The terms containing
\(\mu,\nu,c\) or \(b^2\) use the five columns
\[
      \mu,\quad a\nu,\quad ac+b^2/2,\quad h\nu,\quad hc .
\]
Indeed \(ac+b^2/2\) multiplies \(A''\) by Taylor expansion.
The last column multiplies \(D'\) and so is in the span
of the first and fourth by (5), even over the lifted field.

By **polynomial** in the checker, the first four columns
have rank four modulo the prime. Eliminate them by the
unit minor and retain the other four equations. They contain
only \(h,a,b,\lambda\) of weights \(1,1,2,2\), with no
\(b^2\) term. Here it matters that (5) holds before reduction.
In particular none of the products of these equations
with monomials of weight six can contain \(b^5\).

There are 30 monomials of weight six and 91 of weight ten.
In the 90 columns of weight ten other than \(b^5\), the
120 products have rank **90** in every residue field.
This is the last check in **polynomial**. A nonzero
minor lifts, so these products span every monomial of
weight ten except \(b^5\) in characteristic zero.
In particular they span \(h^{10}\), impossible for
\(h=1\). This argument lifts a linear span in a fixed
space. It requires no specialization of a hypothetical
solution of (6).

This excludes the polynomial alternative and proves the
proposition. The one-row reduction now proves the theorem.

## Verification and scope

Run **python3 verify_total_degree_185.py** in this
directory with python-flint. The checker uses exact
arithmetic and includes the leading certificate.
The factor degrees, ranks and numbers of classes are
specified above. The proof uses the checked representatives
and the tree bound for coverage. No completeness of the
search that produced the arrays is needed.
The classification, characteristic-zero lift, chart
arguments and column identity use the written proof.
The result has internal review only. It leaves unrestricted
plane inversion open.
