# Plane inversion through total degree 164

**Theorem PlanarTotalDegree164.**
Let \(K\) be a field of characteristic zero and \(P,Q\in K[x,y]\)
have nonzero constant Jacobian. If both total degrees are at
most 164, then \(K[P,Q]=K[x,y]\).

The main step is the last [degree-150 face](PLANAR_TOTAL_DEGREE_149.md#coverage-and-the-degree-150-boundary).
On a general first fibre the second function would have
degree nine and exactly three poles. An approximate square
root has at most a simple pole at each. We prove that the
genus would then force a cubic relation and exclude it
on six leading roots. The second part of the proof extends
the direct census using Laurent coefficients and traces.

We use the contour idea of
[Manvir Jaswal, Proposition 6.2](../monodromy-theory/sources/jaswal-hexagon-2612.01596v1.pdf)
and the [nine-sheet pole argument](../monodromy-theory/SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#a-nine-sheet-test-and-the-ratio-three-to-eight).
We give the local groups, separation estimates, genus bounds
and final obstruction here. No general theorem on Keller
maps of geometric degree nine or claim about all special
fibres is a premise. The degree-150 proof can be read
independently of the higher census.

For these geometric arguments take \(K=\mathbb C\). A pair
over a general field is defined over a finitely generated
subfield of characteristic zero which embeds in \(\mathbb C\).
Generation descends by faithful flatness and then extends
to \(K\).

## A regular group at infinity

**Lemma PlanarRegularInfinityGroups.**
Use \(X\) as large coordinate and \(Y\) as transverse
coordinate, in either order. Suppose a group has center a
finite Puiseux sum \(\phi(X)=O(1)\). For \(r\) just above
\(r_0\ge0\), on substituting
\(Y=\phi(X)+\eta X^{-r}\), suppose the leading terms of the
two outputs are respectively proportional to
\[
           X^{u(A-br)}\eta^{ub},\qquad u=m,n
\]
where \(m,n>1\) are coprime, \(b\) is a positive integer,
\(A/b>r_0\) and \(A/b>1\). Assume the bracket is a nonzero
constant. Then the \(mb\) sheets of a general first level
in this group end in regular charts with exponents \(R\ge A/b\).
Each chart has a center extending \(\phi\), and the first
level reduces to a polynomial with an even number of simple
roots when \(m\) is even. Both outputs are bounded in each
chart. On a sheet of the first level the second function
differs from its limiting value by a term of exact order
\(R-1\) in \(1/X\).

**Proof.**
While \(r<A/b\), one has \((m+n)(A-br)>1-r\).
Thus the tops commute at any tie, giving powers \(m,n\)
of a degree-\(b\) common polynomial in \(\eta\) up to
scalars. Indeed substitution in the top bracket gives
the proportionality of the \(n\)-th and \(m\)-th powers
of the two coefficient polynomials. For a root of
multiplicity \(d\), add that root times \(X^{-r}\)
to the center, with new data
\[
         b'=d,\qquad A'=A-br+rd,\qquad
                  A'/d\ge A/b .
\]
A pure translation has \(d=b\). Its slope belongs to
the current exponent lattice by adjacent powers. There
are only finitely many pure steps before the fixed endpoint.
A genuine split reduces \(b\) on every path. This proves
termination, allowing finite lattice extensions at splits.
If the initial monomials come from a tie at \(r_0\), the
same proof starts immediately after centering its chosen root.

At \(R=A/b\) for the final data, both weights are zero and
the first output reduces to a polynomial of degree \(mb\)
using the final \(b\). A general level has simple reductions,
which lift uniquely. At every split the counts add up.
On such a lift, \(P_Y\) has order \(-R\) in \(1/X\)
and \(dQ/dX|_P\) is a nonzero constant divided by \(P_Y\).
Integration gives the assertion since \(R>1\).

We will also use this calculation in coordinates
\(t=xy^\lambda,\ v=1/y\). If the initial base has value
\(L\) in \(v\) and root multiplicity \(b\), the same
boundedness conclusion holds for \(L/b>\lambda-1\).
Indeed the commuting inequality becomes
\((m+n)(L-br)>\lambda-1-r\) because
\(J_{t,v}(P,Q)=-J_{x,y}(P,Q)v^{\lambda-2}\).
The same induction applies, with all exponents in finite
Puiseux lattices. Only boundedness will be needed in this
version.

## The degree-150 fibre

**Proposition PlanarSquareNineSheets.**
For the remaining degree-150 normalization the smooth
completion \(\Gamma\) of a general fibre \(P=A\) would
have genus at least 15. The function \(Q\) on it would
have exactly three poles, each of order three.

The pair has rectangles with vertices \(u(10,40)\),
\(u=2,3\), and primitive base at \((5,-1)\)
\[
                 y^{-10}t^2(t-C)^6(t-D)^2,\qquad
                 t=xy^5,\quad CD(C-D)\ne0 .
\]
We use the general fibre over \(\mathbb C\). Here is a
connectedness justification. The relative algebraic closure
of \(\mathbb C(P)\) in \(\mathbb C(x,y)\) is a finite
extension. Normalize the affine line in it. The resulting
affine curve receives a dominant map from the plane by
integral closedness of \(\mathbb C[x,y]\). A line on which
\(P\) varies dominates this curve. Its completion is rational
by [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B),
and it omits just one point since two omitted points would
give a nonconstant unit on the plane. Thus \(P\) is a
polynomial in a polynomial generator. Its outer degree must
be one since a critical value of the outer parameter would
give a vanishing gradient. Hence the generic fibre is
geometrically integral by relative algebraic closedness
and characteristic zero. The same holds for a general
complex level, also by closedness of the reducible locus
for fixed-degree forms upon homogenizing. Smoothness on
the affine part follows from the Jacobian.

Project by \(w=x+y\). In \(P(w-y,y)\) the coefficient of
\(y^{100}\) is a nonzero constant, so the cover has 100
sheets. No point at infinity lies over finite \(w\) by
monicity after scaling. We describe all sheets as \(w\)
tends to positive real infinity, using convergent Puiseux
series, or equivalently simple-root lifting in a finite
root of \(1/w\).

1. At large \(y\) the anchor gives 20 sheets in regular
   groups of final slopes at least four. Indeed consider
   \(X=y,Y=x\) at slope zero. The tops commute, with base
   degree ten in \(Y\) by the rectangle. Every root of
   multiplicity \(d\) starts the lemma at \(A=40,\ b=d\),
   using \(A\) here as the lemma's exponent. This includes
   an untied monomial.
2. At large \(x\) the first reductions in \(x^{1/5}y\)
   have base proportional to
   \((\eta^5-C)^6(\eta^5-D)^2\). The five roots over \(D\)
   each start with \(A=2+2/5,\ b=2\) at \(r_0=1/5\).
   This gives 20 further regular sheets.
3. At each of the five roots over \(C\), the
   [forced continuation](PLANAR_TOTAL_DEGREE_149.md#coverage-and-the-degree-150-boundary)
   at \(3/10\) has two different nonzero triple roots.
   There is no intervening pure shift on the fifth lattice.
   At each of these ten centers the next genuine tie is
   scalar at \(3/4\). Allow all earlier pure shifts on the
   tenth lattice. In \(y=\phi(x)+\eta x^{-3/4}\) the leading
   terms of \(P,Q\) are
   \[
                   x^{1/10}p(\eta),\qquad x^{3/20}q(\eta).
   \]
   Indeed \(23/10-3(3/4)=1/20\). Here \(p,q\) have degrees
   six and nine and
   \[
                    2p q'-3p'q\in\mathbb C^\times .             \tag{1}
   \]
   The tenth lattice and \(3/4\) force \(p\) even and
   \(q\) odd. In particular all six roots of \(p\) are
   simple and nonzero and \(q\) does not vanish at any.
   They lift for the general level, giving 60 sheets.

For clarity, these same charts work at fixed \(w\).
For any final center in the first two groups solve
\(w=X_0+\phi(X_0)\) near infinity. This is possible by
inversion in a finite Puiseux parameter since
\(\phi=O(1)\) and \(\phi'=o(1)\). Use \(Y=\phi(X_0)+\eta w^{-R}\),
\(X=w-Y\). The old residual variable is \(\eta+o(1)\)
uniformly on bounded sets. In the first group the variable
\(y=w-Y\) thus uses the opposite sign. For the third
group \(X=x\) and there is no sign change. In particular
the ten pole centers are separated from one another at
orders \(1/5\) or \(3/10\), and their distances to centers
of the other groups are at least of order \(w^{-1/5}\).
The regular centers descending from a split separate
strictly before their final radii. The 100 lifts counted
above are distinct.

Each of the 60 sheets in the third group has ramification
index exactly 20 over \(w=\infty\). The expansions lift
in \(w^{-1/20}\), and the order \(3/20\) of growth of
\(Q\) requires this full denominator. This gives three
points of pole order three. The other sheets have bounded
\(Q\), and thus \(\deg_\Gamma Q=9\).
At a point from the first group of index \(e\) over
\(w=\infty\), the regular group lemma gives ramification
index \(e(R-1)\) for \(Q\), hence ramification contribution
at least \(2e\). These indices \(e\) sum to 20.
Riemann–Hurwitz for \(Q\) therefore gives
\[
              2g(\Gamma)-2\ \ge\ -18+3(3-1)+40=28 .
\]

## The approximate square root

**Lemma PlanarSquarePoleValues.**
In the setting of the proposition there is a nonconstant
polynomial function \(H\) on the general affine fibre with
at most simple poles on the three-point pole divisor of
\(Q\) and no other poles on \(\Gamma\). In any one of the
ten pole charts, on the six lifts through the roots
\(\eta_i\) of \(p\),
\[
            w^{-1/20} H\ \longrightarrow\ c\,h(\eta_i),
            \qquad h=[\sqrt{p_{\rm monic}}]_+ ,                  \tag{2}
\]
where the subscript selects the polynomial part at infinity
and \(c\ne0\) is the same for all six lifts in that chart.

**Proof.**
Let \(L(w,Y)=P(w-Y,Y)-A\). Choose a square root of its
constant leading coefficient. The polynomial part \(H(w,Y)\)
of \(\sqrt L\) at \(Y=\infty\) has polynomial coefficients
in \(w\) by square-root recursion. Use it at \(Y=y\).
For \(w\) large and positive and \(y\) on a lift we have
\[
           H(w,y)=\frac{1}{2\pi i}
              \int_{|Y|=2w}\frac{\sqrt{L(w,Y)}}{Y-y}\,dY .
\]
This follows by Laurent expansion since all the roots
are inside. As in Jaswal's contour argument, draw discs
about the final centers with radii \(\Lambda w^{-R}\)
for the regular groups and \(\Lambda w^{-3/4}\) for the
pole groups. Choose the fixed \(\Lambda\) large enough for
all lifts to lie within half their group's radius. For
large \(w\) the discs are disjoint by the separation above.
Each contains an even number of simple zeros of \(L\),
so the exterior square root continues single-valuedly
on their complement. Deform the contour onto their boundaries.

On a regular boundary \(\sqrt L=O(1)\). On a pole boundary
it is \(O(w^{1/20})\). For any lift the contribution of
a regular boundary is \(O(1)\), by the distance to the
boundary. A pole boundary other than the lift's own contributes
at most \(O(w^{1/20-3/4+3/10})=o(1)\).
This proves boundedness at all regular points at infinity.

On the lift's own pole boundary put
\(Y=\phi_w+\eta w^{-3/4}\), where \(\phi_w\) is the center
at fixed \(w\). Then \(w^{-1/10} L\) tends uniformly to
\(p(\eta)\) on \(|\eta|=\Lambda\). The rescaled square
root tends there to one choice of \(\sqrt p\), common to
all six lifts. Indeed the quotient by a fixed such choice
has square tending uniformly to one and the exterior
choice varies continuously for all sufficiently large positive
\(w\). The kernel \(dY/(Y-y)\) limits to
\(d\eta/(\eta-\eta_i)\). The integral therefore tends
after rescaling to the polynomial part of \(\sqrt p\)
evaluated at \(\eta_i\). This proves (2). The bound is
a simple pole since \(w\) has order \(-20\) there.
A cubic \(h\) cannot vanish at all six roots, so \(H\)
is nonconstant.

## The cubic obstruction

**Lemma PlanarConsecutiveScalarValues.**
Work over any field of characteristic zero. Let \(m\ge2,\ d\ge1\)
be integers. Let \(p,q\) be monic of degrees \(md,(m+1)d\)
and assume
\[
           mpq'-(m+1)p'q\in k^\times .
\]
Write \(h=[p^{1/m}]_+\) with the monic choice at infinity.
If \(p\mid q-\lambda h^{m+1}\) for a scalar \(\lambda\), then
\[
 d=1,\quad \lambda=-1/m,\qquad
 p=h^m+r,\quad q=h^{m+1}+\frac{m+1}{m}hr,\quad r\in k^\times .
\]
Conversely these formulas with \(h\) monic linear give the
required divisibility and nonzero constant bracket. Since \(p\)
has simple roots by the bracket, the hypothesis can equivalently
be tested on its roots over the algebraic closure.

**Proof.**
The bracket with \(p^{(m+1)/m}\) in place of \(q\) is zero.
If the difference \(q-p^{(m+1)/m}\) has highest exponent \(j\),
then \(j<(m+1)d\). Its top contribution to the bracket in
degree \(md+j-1\) has nonzero multiplier \(m(j-(m+1)d)\).
Thus \(j=1-md<0\).

Set \(r=p-h^m\), of degree less than \((m-1)d\) by the
definition of \(h\). It is nonzero since \(p\) is squarefree.
Expanding at infinity gives
\[
 q=h^{m+1}+\frac{m+1}{m}hr+T,\qquad \deg T<\deg(hr).
\]
Indeed the successive terms in the binomial series fall in
degree by \(md-\deg r>0\). Since \(\deg(hr)<md\), subtraction
of \((1-\lambda)hp\) from \(q-\lambda h^{m+1}\) gives the
remainder \((\lambda+1/m)hr+T\). Vanishing forces
\(\lambda=-1/m\) and \(T=0\). Substituting back gives
\[
       mpq'-(m+1)p'q=(m+1)r\left(rh'-\frac{hr'}m\right).
\]
Thus \(r\) is a unit and \(h'\) is a unit, proving the result
in both directions.

**Proposition PlanarSquareCubicObstruction.**
The general fibre and scalar pair just obtained are impossible.

Write \(D\) for the reduced pole divisor of \(Q\), with
\(\deg D=3\), and \(D_H\le D\) for the pole divisor of \(H\).
Put \(m=\deg D_H\). If \(m=1\) the genus is zero.
If \(m=2\), the odd degree of \(Q\) gives
\(Q\notin\mathbb C(H)\). For large integers \(N\) the
\(2N-1\) functions
\[
              H^i\ (0\le i\le N),\qquad
              QH^i\ (0\le i\le N-3)
\]
are linearly independent in
\(L(ND_H+3(D-D_H))\). By [Riemann–Roch](https://stacks.math.columbia.edu/tag/0B5B)
this space has dimension \(2N+4-g(\Gamma)\), giving genus
at most five. If \(m=3\) and \(Q\notin\mathbb C(H)\),
the prime extension degree three implies independence
of \(1,Q,Q^2\) over \(\mathbb C(H)\). Add \(Q^2 H^i\)
for \(0\le i\le N-6\). The \(3N-6\) independent functions
in \(L(ND)\) give genus at most seven.
All these cases contradict the lower bound 15.

Consequently \(D_H=D\) and \(Q\) is rational in \(H\).
No finite pole of the rational function is possible since
\(H:\Gamma\to\mathbb P^1\) is onto and every pole of \(Q\)
is over infinity. Thus \(Q\) is a cubic polynomial in \(H\).
It suffices that this holds on our one general fibre.

Take one pole chart. By (2) the six leading values require
\[
                       p\mid q-\lambda h^3                         \tag{3}
\]
for a constant \(\lambda\), since the lower powers of \(H\)
disappear after multiplying by \(w^{-3/20}\). Scale \(p,q\)
individually to be monic. This changes only the constants
in (1) and (3). The lemma with \(m=2,d=3\) now gives a
contradiction. This proves the proposition.

For an additional check specific to the even sextic, write
\[
     p=\eta^6+a\eta^4+b\eta^2+d,\qquad
     h=\eta^3+a\eta/2,\qquad U=b-a^2/4.
\]
We have \(d\ne0\) since \(p\) is even and squarefree.
Equation (1) implies \(q=[p^{3/2}]_+\). Indeed a highest
term of degree \(j\le8\) in \(q-p^{3/2}\) contributes in
degree \(j+5\) with multiplier \(2j-18\), so \(j\le-5\).

On reducing \(q-\lambda h^3\) modulo \(p\), the coefficients
at \(\eta^5,\eta^3\) are
\[
          U(\lambda+1/2),\qquad (aU/2+d)(\lambda+1/2).
\]
Thus \(\lambda=-1/2\), and the remainder is now
\(3U^2\eta/8\). Hence \(U=0\). But then
\(p=h^2+d,\ q=h^3+3dh/2\), and
\[
                     2p q'-3p'q=3d^2 h'
\]
is nonconstant. This recovers the contradiction directly.

**Theorem PlanarTotalDegree150.**
Every characteristic-zero plane Keller pair of maximum total
degree at most 150 generates the polynomial ring.
Indeed the direct degree-149 argument and reduction to the
square face leave only the case just excluded.
This proof does not require the separate line-by-line
[GGHV transcription and matching task](SHAPE_EXCLUSION_BUNDLE.md#replay-and-remaining-coverage).

## Further initial states

**Proposition PlanarDegree164Rows.**
For \(150<n(a+b)\le164\) there are 974 additional initial
states in the [degree normalization](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree),
using \(na\ge30,\ 0<a<b,\ 2\le m<n,\ \gcd(m,n)=1\).
The [exact recursion](verify_total_degree_164.py) leaves
eight rows, counting the two options at \((12,42)\) together
and grouping the slope-zero splits at \((8,32)\).

| Degree | \(m,n\) | \(a,b\) | Slope | Zero multiplicity | Nonzero partition |
|---:|---|---|---:|---:|---|
| 156 | \(2,3\) | \(12,40\) | \(5/19\) | 21 | \(1\) |
| 156 | \(2,3\) | \(13,39\) | \(4/13\) | 0 | \(3\) |
| 160 | \(3,4\) | \(8,32\) | 0 | variable | one root of multiplicity 24 or 28, counting zero |
| 160 | \(3,4\) | \(10,30\) | \(3/10\) | 0 | \(2,1\) |
| 160 | \(3,5\) | \(6,26\) | \(1/6\) | 20 | \(1\) |
| 160 | \(7,10\) | \(4,12\) | \(1/4\) | 0 | \(3\) |
| 162 | \(2,3\) | \(12,42\) | \(1/6\) | 24 or 30 | \(3\) or \(2\) respectively |
| 162 | \(2,3\) | \(15,39\) | \(1/3\) | 0 | \(12,1\) |

For a positive slope \(s\) and zero multiplicity \(j\) in
the recursion the primitive base is \(y^{-L} f(t)\) with
\[
 t=xy^{1/s},\quad L=a/s-b,\qquad
 f=t^k H(t^h),\quad k=a-(b-j)s,\quad h=\operatorname{num}(s).
\]
Here \(H\) has the listed nonzero multiplicities.
Apply the [full multiplicity gcd test](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces)
including the zero root. In rows one, four, five and eight
a simple root ensures the gcd condition. At multiplicities
\(7,2,5,12\) respectively the scalar fractions are
\(63/17,63/13,25/13,28/59\), excluding all four.
Row six would have partial degrees \(28,40\), excluded by
the [gcd-four quotient floor](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#consequences-for-partial-degrees).
This uses the quotient floor itself, which goes beyond the
common bound 29. The remaining rows are two, three and seven.

## Degree 156

**Proposition PlanarDegree156Exclusion.**
The row at \((13,39)\) is impossible.

Here the primitive base is \(y^{-13/4}f(xy^{13/4})\)
with \(f=t(t^4-C)^3,\ C\ne0\). The
[coprime scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
at a nonzero root gives slope one, with possible earlier
shifts at \(1/4,1/2,3/4\). The mate has degree nine by
the same lemma. Its coefficient polynomial \(B\) has
powers congruent to one modulo four by uniqueness under
fourth roots of unity. Indeed \(B(\zeta t)/\zeta\)
satisfies the same equation, whose homogeneous solution
would be proportional to \(f^{9/13}\).

In flipped axes \(X=y,Y=x\) the mate
\(X^{-9/4}B(YX^{13/4})\) therefore belongs to the Laurent
ring with integral \(X\)-exponents. At direction \((-4,13)\)
the normalized start \((39,13)\) and mate start \((27,9)\)
give denominator 13. The ordinary and second-degree ratios
are \(2:3\), and the anchor remains positive up to slope
three exclusive with \(65(3-r)>1-r\).
[GGV Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
gives a linear base at any tie there. Remove the possible
translations of slopes \(0,1,2\), preserving the primitive
top and both ratios. Thus \(x=v^3z+g_0(v),\ y=1/v\) with
\(\deg g_0\le2\) gives polynomial outputs with bracket
a nonzero multiple of \(v\). Their \((1,4)\)-tops are
proportional to \((z(z^4-Cv)^3)^u\), for \(u=2,3\).

Set \(w=v^{1/4}\) temporarily. At the selected scalar root,
the center in \(z\) starts with \(C^{1/4}w\) for the chosen
fourth root, and the residual term is \(\eta w^{-3}\).
Indeed \(xy^{13/4}=z/w+g_0(v)v^{-13/4}\), where the last
term is \(O(w^{-5})\). The scalar value gives highest
\(w\)-exponent \(4u(13/4-3)=u\).
Invert the center at infinity, writing \(v=w^4\) as a
series in the centered \(z\). Retain its positive powers
in a quartic \(F(z)\) and put \(S=v-F(z)\). In the scalar
chart \(S\) has as its constant term a nonconstant affine
function of \(\eta\), since \(F'\) has degree three.
Consequently a polynomial in \(z,S\) has highest \(w\)-exponent
equal to its \(z\)-degree. Thus the supports satisfy
\(i\le u,\ i+4j\le13u\) in \(z^iS^j\).
In particular the \(S\)-degrees are \(6,9\), with leading
coefficients of degrees two and three in \(z\), respectively.
The indicated terms come from the \((1,4)\)-tops.
The bracket is a nonzero multiple of \(S+F(z)\).

The highest \(S\)-coefficients must be proportional to
\(h^2,h^3\) for a linear \(h(z)\), by the vanishing top
bracket. Normalize them to these powers. The
[centered Laurent calculation](PLANAR_TOTAL_DEGREE_139.md#the-polynomial-case)
applies in \(S\) with coefficient variable \(z\). The constant
row of the bracket does not enter the coefficient of \(S\).
The unique rational solution of
\(6f_0'-4(h'/h)f_0=\text{nonzero constant}\)
is proportional to \(h\), so \(K=h^{21}f_0\) is a nonzero
multiple of \(h^{22}\). In the notation of that calculation,
the \(S^{6-k}\) coefficient of the smaller output has
degree at most two in \(z\). Multiplying by \(h^{2k-2}\)
gives degree at most \(2k\) in the scaled square. These
bounds pass to the centered square root. Hence
\[
   R^3+AR+B=0,\quad R=2K/(3C_1^3),\quad
   \deg A\le4,\quad\deg B\le6 .
\]
Thus \(R\) is polynomial of degree at most two. The divisibility
\(C_1^3\mid K\) and \(3\deg C_1\ge22-2\) force \(C_1\)
to be a nonzero multiple of \(h^7\). But
\(3(3R^2+A)^2=4C_1-8\lambda h^{20}/C_1^2\)
would then have right side of degree seven, a contradiction.

## Trace at degrees 160 and 162

**Proposition PlanarDegree164TraceExclusions.**
The rows at \((8,32)\) and \((12,42)\) are impossible.

Consider \(R(y)=\operatorname{Tr}(Q^2)\) over the roots in
\(x\) on a general first level. This is rational in \(y\),
with possible finite poles only at zeros of the \(x\)-leading
coefficient of \(P\), by the
[fibre trace argument](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound).
At \(y=\infty\), use the regular group lemma with \(X=y\)
and transverse variable \(x\). The degree normalization
at slope zero gives a base of degree \(a\), with exponent
\(b\) in \(y\). All its roots have multiplicity at most
\(a\). Thus the shifts end at slopes at least \(b/a\),
with all \(ma\) sheets bounded and constant up to terms
of order at least \(b/a-1\) in \(1/y\). For the two rows
\(b/a=4,7/2\), respectively. Rationality therefore gives
\[
                         R(y)=R(\infty)+O(y^{-3}).                \tag{4}
\]
A unique finite pole of order one or two is impossible.

### The slope-zero splits at degree 160

For \((8,32)\), all 51 options have a root of multiplicity
24 or 28 at slope zero. Center it at \(y=0\). Every other
root of the leading factor has multiplicity \(d<8\).
Over such a root a sheet with \(x\) unbounded belongs to
a regular group with large \(X=x\), initial exponent 8
and height \(d\), so \(Q\) is bounded. Sheets with \(x\)
bounded are automatic. Thus the only possible pole is zero.

For multiplicity 24 the positive continuation at \((8,24)\)
is \(1/4\) with partition \(6\) and zero multiplicity zero.
The [local F24 calculation](PLANAR_TOTAL_DEGREE_134.md#the-degree-128-obstruction)
applies from this face onward. The same states
\((14,4,6;1/4)\) and \((19,8,3;3/8)\) give a nine-root
scalar polynomial with nonzero second moment. Inverting
the series with the two choices of opposite fourth powers
gives 18 distinct sheets in \(x\) with nonzero sum of
the leading coefficients of \(yQ^2\). The other six
have bounded \(x\) since \(P(x,0)\) has degree six.
Thus the pole is simple. Only the local part of that proof
is used here. Equation (4) supplies the opposite estimate.

For multiplicity 28 the continuation at \((8,28)\)
consists of the same five partitions as in the
[degree-144 triple calculation](PLANAR_TOTAL_DEGREE_143.md#triple-roots-at-degree-144).
Its scalar cut and the calculation at \(y=0\) use the
\((4,-1)\)-face, the \(x\)-degrees and the bracket.
Those data are identical here. Thus \(y^2 R\) is regular
and nonzero there, by the one-root moment or the two-root
resultant. Again this contradicts (4).

### The two positive splits at degree 162

For \((12,42)\) the first slope is \(1/6\). The leading
coefficient of \(P\) in \(x\) is proportional to \(y^{84}\).
The zero root of multiplicity 30 would give the
\((10,30)\) face of slope \(1/4\), zero multiplicity
two and partition \(6,1\), excluded by the scalar
fraction \(47/29\). For zero multiplicity 24 the
continuation at \((9,24)\) has slope \(1/3\) with
zero multiplicity zero. The partition \(6,1,1\) fails
the scalar test \(13/29\). Thus only partition \(8\)
is possible.

At the first face the base is proportional to
\(y^{-30}t^9(t-C)^3,\ t=xy^6\). The six sheets above
\(C\ne0\) have bounded \(Q\) by the regular group lemma
since \(30/3>5\). At the next face the base is
\(y^{-3}z(z-D)^8,\ z=xy^3,\ D\ne0\). The simple root
gives two bounded sheets. At the eightfold root the scalar
slope \(1/3\) needs no prior shift. With
\(z=D+y^{1/3}\xi\) the reductions of \(y^{2/3}(P-A)\)
and \(yQ\) have forms
\[
                p=\xi a(\xi^3),\qquad q=h(\xi^3)
\]
of degrees 16 and 24. They satisfy \(2p q'-3p'q\)
nonzero constant. The roots of \(p\) are simple, so these
16 further lifts exhaust the sheets.

Normalize \(a_0=h_0=1\) and \(a_1=1\) as in the
[degree-132 leading calculation](PLANAR_TOTAL_DEGREE_139.md#two-square-root-charts).
Indeed the coefficient equations are exactly
\(\sum_{i+j=k}(5i-2k+1)a_i h_j=0\) for \(1\le k\le13\).
That pinned calculation excludes \(a_1=0\) and gives two
conjugate solutions. The new moment calculation gives
\[
         \sum_{p(\gamma)=0} q(\gamma)^2
            =1+3\,\operatorname{Tr}_{k[t]/(a)}(h^2)
            =\frac{134}{39}\ \pm\ \frac{6\sqrt{-3}}{13}.
\]
It is nonzero for both solutions. Undoing the normalization
only multiplies the moment by a nonzero scalar. This gives
a double pole at zero, contradicting (4). This finishes
the trace exclusions and hence PlanarTotalDegree164.

## Verification and scope

Run `python3 verify_total_degree_164.py` here. It checks
the square-face indices and scalar remainder, the new
census and scalar cuts, and the second moment in the
quadratic field. It imports the earlier
[all-root recursion](verify_total_degree_134.py).
The local F24 and triple calculations, the Laurent identities
and the classification of the two leading solutions retain
their own checkers and dependencies. The geometric arguments
and the proof of coverage are written proofs. The internal
run used Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.
This is internal research. The unrestricted plane Jacobian
conjecture remains open here.
