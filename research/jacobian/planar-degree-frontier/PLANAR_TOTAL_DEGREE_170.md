# Plane inversion through total degree 170

**Theorem PlanarTotalDegree170.**
Over a field \(K\) of characteristic zero, if \(P,Q\in K[x,y]\)
have nonzero constant Jacobian and maximum total degree at most
170, then \(K[P,Q]=K[x,y]\).

Beyond [degree 167](PLANAR_TOTAL_DEGREE_167.md) all seven
possible rows have maximum degree 168. Two of them require
new calculations.

* At the vertex \((14,42)\) both first faces have a common
  base which is a square. One gives nine sheets. On the other
  we pass to a polynomial pair with Jacobian proportional to
  \(z^2+a z+b+cS\). Its last term contradicts the restrictions
  of three different Laurent expansions.
* At \((12,44)\) the first member has degree eight in a new
  variable. Its square root gives a divisor of a prescribed
  cubic. A polynomial square would have to belong to one of
  eight three-dimensional spaces. We count the two known
  squares with their tangent information to exclude every
  other one.

The [exact calculations](verify_total_degree_170.py) use
rational identities and two small primes. Work over an
algebraic closure except in the argument on a complex
curve. The field reduction there is as in the
[degree-150 proof](PLANAR_TOTAL_DEGREE_164.md). Generation
descends to the original field by faithful flatness.

## The seven rows

**Proposition PlanarDegree168Rows.**
A counterexample through degree 170 would normalize to one
of the rows in the following table. Here \(m,n\) are the
coprime degree quotients. The two supports are in rectangles
with vertices \(u(a,b)\), \(u=m,n\), and contain these vertices.

| \(m,n\) | \(a,b\) | Initial options | After the scalar test |
|---|---|---:|---|
| \(2,7\) | \(6,18\) | 7 | height 15 at slope zero |
| \(3,7\) | \(6,18\) | 7 | height 15 at slope zero |
| \(3,4\) | \(9,33\) | 2 | none |
| \(2,3\) | \(16,40\) | 3 | \(3/8,\ (3,1,1)\) |
| \(2,3\) | \(21,35\) | 1 | \(4/7,\ (5)\) |
| \(2,3\) | \(14,42\) | 2 | \(1/4,\ (10)\) or \(2/7,\ (6)\) |
| \(2,3\) | \(12,44\) | 5 | \(1/4,\ (7,1,1,1,1)\) |

Use the [normalization and all-root recursion](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree)
with \(2\le m<n,\ 0<a<b,\ na\ge30,\ n(a+b)=168,169,170\).
This gives 204, 44 and 126 states respectively. All retained
options are at 168. The first two rows have other multiplicities
\(3\) or \(2,1\). Centering the height 15 gives the sole
continuation at \(1/3\), with nonzero partition \((4,1)\)
or \((5)\) respectively and no zero root.

For positive slope \(s\) the last column lists the partition
per nonzero orbit. The zero multiplicity \(j\) in the recursion
is zero for all retained positive options except \(j=2\) at
\((14,42),s=1/4\). Write the primitive base as
\[
 y^{-L}f(t),\quad t=xy^{1/s},\quad
 f=t^{a-(b-j)s}H(t^h),\quad h=\operatorname{num}(s),\quad
 L=a/s-b,\quad g=1/s-1.
\]
Use the [scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
with [all root multiplicities](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces)
when their gcd is one. For each multiplicity \(r\) with
\(rg>L\), the denominator of \(h((m+n)L-g)/((m+n)r-1)\)
must divide \(mr\) or \(nr\). The failures are

| \(a\) | \(s\) | \(r\) | Fraction |
|---:|---:|---:|---:|
| 9 | \(5/21\) | 4 | \(152/27\) |
| 9 | \(1/5\) | 8 | \(16/11\) |
| 12 | \(1/4\) | 4 | \(17/19\) |
| 12 | \(1/4\) | 8 | \(17/39\) |
| 16 | \(3/8\) | 4 | \(35/19\) |
| 16 | \(1/3\) | 12 | \(38/59\) |

In particular the partition \(7,4\) at \(a=12\) fails at
four. Both options at \(a=14\) are kept without this test.

## Traces and lines

**Proposition PlanarDegree168ShortExclusions.**
Only the last two rows can remain.

At \((16,40)\) the three triple roots of \(f\) form a single
orbit. The other roots, including zero, are simple.
Here \(L=8/3,\ g=5/3\). On a general first level the simple
roots give bounded \(Q\) by the
[regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity).
At a triple root the scalar slope in \(t\) is \(5/6\) and
the remaining exponent \(E=L-3(5/6)=1/6\). The lattice of
thirds gives even and odd polynomials of degrees six and nine
for the reductions of \(y^{2E}(P-p_0), y^{3E}Q\) after the
allowed translations. The scalar bracket is constant and
nonzero. Thus each triple root contributes six simple lifts
and a nonzero leading sum of \(yQ^2\) by the
[triple-root moment](PLANAR_TOTAL_DEGREE_167.md#multiple-roots-at-the-fifth-slope).
All three sums agree by continuation in \(y^{1/6}\), since
\(yQ^2\) is defined downstairs and the labels are permuted
transitively. These groups account for the full \(x\)-degree 32.
The [trace of \(Q^2\)](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound)
therefore has a simple pole at zero, its only possible
finite pole by the monomial leading coefficient in \(x\).
At infinity the regular groups have exponent at least
\(40/16\), so the trace is constant modulo \(y^{-2}\).
This is impossible.

We detail the opposite-side test used here and below. Flip
the axes to \(X=y,Y=x\). If the primitive base has degree
\(a\) in \(t\), its homogeneous bracket mate is proportional
to \(X^{-g}B(t)\), with \(LB'-g(f'/f)B\) nonzero constant.
In each use \(f^{g/L}\) is nonrational. Hence the mate is
unique for fixed right side, and comparison at infinity gives
\(\deg B=ag/L\) since it vanishes at all the distinct roots.
Its start has ratio \(g/L\) to the normalized primitive
start. The following are the data for
[GGV, Corollary 7.4](https://arxiv.org/pdf/1401.1784v3).

| Vertex | Primitive direction in \(X,Y\) | Start | \(g/L\) | Denominator \(q\) | Opposite anchor divided by \(q\) |
|---|---|---|---|---:|---|
| \(6,18\) | \((-1,3)\) | \(15,6\) | \(2/3\) | 3 | \(6,2\) |
| \(21,35\) | \((-4,7)\) | \(35,21\) | \(3/7\) | 7 | \(5,3\) |
| \(14,42\) | \((-2,7)\) | \(42,14\) | \(5/14\) | 14 | \(3,1\) |
| \(12,44\) | \((-1,4)\) | \(44,12\) | \(3/4\) | 4 | \(11,3\) |

Indeed the ordinary and \(Y\)-degree ratios are \(m:n\).
The primitive start has first coordinate larger than the
second. The rectangle vertex keeps the weight positive
from that direction through \((0,1)\) and up to the
opposite endpoint \(r=b/a\) exclusive for \((1,-r)\).
Thus before that endpoint any first tie from the ordinary
top in this interval of slopes \(r\ge0\) gives powers
\(qu\) of a base of the indicated anchor. The second power
follows by commutation, since \((m+n)(b-ar)>1-r\).
In the first row the start uses the centered height 15,
while the ordinary vertex still has height 18.

We use the [opposite rational primitive and slope-one tests](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side).
At a tie with anchor \((d,e)\) after division, nonzero
roots occur in orbits of size the denominator of \(r\).
A genuine split before one would require
\(e(1-r)/(d-er)\ge2\), impossible. A tie at one, even
a pure shift, is impossible after polynomial translations.
A group with \(Y\sim c/X,\ c\ne0\) on a general level
would give a nonzero residue of \(Y\,dX\), which is exact
there. For a split after one some multiplicity \(l\) must
have \(l(r-1)/(d-er)\) a positive integer. Pure shifts
are integral and may be removed. Such shifts with
\(r<1/s\) preserve the primitive face and the degree
ratios. After centering a split in the integral lattice,
the same power corollary applies while the new anchor has
positive weight, with the old anchor covering the interval
through the split. At a tie after one the bracket inequality
is automatic for positive weight.

At \((6,18)\) the corollary already at \((0,1)\) makes all
the multiplicities in the normalized \(x\)-leading coefficient
multiples of three. Hence besides 15 there is one triple
root. Translate that root to zero for a separate calculation
with large \(x\). The anchor is now \((6,3)\) in the original
order. Before slope two the same rational primitive and
residue tests apply directly to this base by commutation
of the tops. The only possible split slopes after one
are \(4/3,3/2,5/3\), with simple nonzero orbits and at
most a simple zero. None passes. There is no intervening
integral shift. Continuity gives weight zero at two,
so both functions are constant on the translated line
\(y=0\), contrary to the Jacobian.

At \((21,35)\) the opposite anchor \((5,3)\) permits only
\(4/3,3/2\) after one and before \(5/3\). Only \(3/2\)
passes, with a simple zero and two opposite roots. At
zero the new anchor is \((2,1)\), with no tie before two.
With or without this split the outputs are constant on
\(Y=0\) after the initial constant translation. This again
contradicts the Jacobian.

## The two square faces

**Proposition PlanarDegree168SquarePaths.**
At \((14,42)\) the first slope \(1/4\) is impossible. For
\(2/7\) the possible next splits after centering are
\[
 (3/7\,;\,5,1),\qquad (4/7\,;\,3,3),\qquad
 (3/5\,;\,1,1,1,1,1,1).
\]
In the last split five roots are conjugate and one is zero.
Every descending continuation in this list has scalar slope
\(9/14\).

For slope \(1/4\) the first zero group starts at \((4,2)\)
and gives four regular sheets. At each of the four other
roots the recursion starts at \((24,4,10)\), in the notation
\((a,\ell,b)\) of the all-root lemma. Its only split,
at \(1/2\), has a sextuple root and four simple roots,
allowing a zero among these. The simple roots start with
\(A=3/2,\ b=1\) and give 32 regular sheets altogether.
The sextuple group has state \((16,4,6)\) and splits at
\(5/8\) into two opposite triple roots. State \((17,8,3)\)
has only the scalar slope \(11/16\), with \(E=1/16\).
All statements here allow the earlier pure shifts.

Apply the [nine-sheet proof](PLANAR_TOTAL_DEGREE_164.md#the-degree-150-fibre)
on a general first level with \(w=x+y\). The 28 sheets
at large \(y\) have regular exponents at least three. In
the eight scalar charts the leading parts are \(x^{1/8}p\)
and \(x^{3/16}q\), with \(p,q\) even and odd of degrees
six and nine, by the eighth lattice. Thus all 48 sheets
lift simply and have index exactly 16 over \(w=\infty\),
by the denominator of the order of \(Q\). Together the
groups give \(4+32+28+48=112\) sheets. The three poles
of \(Q\) have order three. Riemann–Hurwitz gives
\(2g-2\ge-18+6+28=16\) from these poles and the large
\(y\) groups alone.

For the [approximate square root](PLANAR_TOTAL_DEGREE_164.md#the-approximate-square-root)
all regular discs have even counts. The worst separation
exponent between scalar centers is \(5/8\), and separation
from regular centers is at least as large in distance.
Thus other scalar contours contribute
\(O(w^{1/16-11/16+5/8})=O(1)\), sufficient for boundedness
on regular groups and zero after rescaling by \(w^{-1/16}\)
on a scalar group. The same integral gives at most three
simple poles and the six leading values of the polynomial
part of \(\sqrt{p_{\rm monic}}\), up to a common factor.
The [cubic obstruction](PLANAR_TOTAL_DEGREE_164.md#the-cubic-obstruction)
needs only genus greater than seven. It would force
\(p\mid q-\lambda[\sqrt{p_{\rm monic}}]_+^3\), impossible
at degree six by the consecutive scalar lemma.

For slope \(2/7\) the seven roots of height six give
\((26,7,6)\). The recursion gives the three listed splits
and a possible \(4,1,1\) at \(3/7\). At the latter the
common coefficient polynomial has a simple root. Apply
the polynomial subtraction of the scalar lemma in
\(t=x^{3/7}(y-\phi(x))\) with \(\phi\) the earlier center.
Here the pole variable is \(1/x\), the lattice is sevenths,
the base weight is \(8/7\) and the volume exponent is
\(1-3/7=4/7\), since \(dx\wedge dy=x^{-3/7}dx\wedge dt\).
The simple root gives integrality in the subtraction. The
rest uses only the lattice, polynomiality in \(t\) and the
bracket. At height four the required fraction is
\(7(5\cdot8/7-4/7)/19=36/19\), impossible.
For the remaining splits the states
\((23,7,5),(14,7,3),(5,7,1),(25,35,1)\) give exactly
the asserted scalar slope.

## A chart with quadratic Jacobian

**Lemma PlanarQuadraticJacobianChart.**
For the remaining square face there are polynomial outputs
\(U,V\) in \(z,S\) with
\[
           J_{z,S}(U,V)=\kappa(z^2+a z+b+c S),\qquad \kappa c\ne0.       \tag{1}
\]
The three cases have the following bounds and tops, up
to nonzero scalars. A monomial is \(z^i S^j\) and \(u=2,3\)
respectively.

1. For \(5,1\), \(i+j\le8u,\ 2i-j\le u\).
   The coefficient of \(z^{3u}\) is \(S^{5u}\) up to scale
   and this is the highest \(z\)-degree.
2. For \(3,3\), \(i\le2u\), with coefficient of
   \(z^{2u}\) proportional to \((S^2-1)^{3u}\). In powers
   of either \(S-1\) or \(S+1\) we have \(2i-j\le u\).
3. For the orbit of five and zero, \(i\le2u\) with coefficient
   of \(z^{2u}\) proportional to \(S^{6u}\). Also
   \(5i-j\le4u\) with top proportional to
   \((zS(zS^5+\delta))^u,\ \delta\ne0\), and \(2i-j\le u\).

In all cases there are \(d_1,d_2\) for which both outputs
are bounded at \(S=\infty\) under
\[
             z=d_1/S+d_2/S^2+t/S^3                                    \tag{2}
\]
coefficientwise in \(t\).

**Proof.**
The primitive base is \(y^{-7}t^2(t^2-C)^6\), \(t=xy^{7/2}\).
The opposite power argument above at anchor \((3,1)\)
leaves only integral shifts before three, excluding one.
Hence the weight at three is zero after these shifts. Put
\[
        y=1/v,\qquad x=v^3z+g(v),\qquad \deg g\le2 .
\]
The outputs are polynomials in \(z,v\) with bracket
proportional to \(v\). Take
\(v=A z^2+Bz+D+E_0 S\), \(A E_0\ne0\), giving (1).

Here is the correspondence with the recursion. Set \(x=L^7\).
For \(y\sim\alpha L^{-2}\) with \(\alpha^7=C\) we have
\(z\sim\alpha^3 L,\ v\sim\alpha^{-1} L^2\), so use \(A=1/C\).
The derivative of \(v-Az^2-Bz-D\) in \(y\) at fixed \(x\)
starts with \(-7\alpha^{-2}L^4\). Indeed
\(z=xy^3-g(1/y)y^3\), and the correction is \(O(L^{-2})\).
Thus the slopes \(3/7,4/7,3/5,9/14\) correspond to widths
\(L^1,L^0,L^{-1/5},L^{-1/2}\) in \(S\). Choose \(B\)
to center the root followed at \(3/7\) or remove a pure
shift. Choose \(D,E_0\) to center the continued root or
put the two roots at \(4/7\) at \(\pm1\), using zero
for an absent shift. The curves with fixed \(S\) have
ordinary Laurent expansions in \(1/L\) after rescaling
by \(L^2\), by the nonzero derivative. Hence all terms
after the constant centering are \(O(L^{-1})\), below all
widths used here. Between \(4/7\) and \(9/14\) there is
no pure shift on the seventh lattice. For the five-root
orbit we use the scalar bound only on its zero continuation.

More explicitly, a substitution at a listed slope \(r\)
has \(z/L\) tending to a nonzero constant and the scaled
displacement in \(S\) tending to a nonconstant affine
function of the residual variable. Thus highest terms for
\(i+(4-7r)j\) cannot cancel identically, since they have
distinct \(j\). Their polynomials are read from the
corresponding split. At \(3/7\) the split \(5,1\) gives
a top proportional to \(z^{2u}S^{5u}(S+\delta z)^u\).
At \(4/7\) the unsplit or two-root cases give exactly
the stated degree \(2u\) terms. The \(3/5\) split has
weight \(4u/5\) with six simple base roots including zero.
The scalar slope gives weight \(u/2\). These facts imply
all three support assertions, including the first by
combining its two inequalities.

Finally choose \(d_1,d_2\) to make \(z+g(v)/v^3=O(S^{-3})\)
in (2). The coefficients of orders one and two in \(1/S\)
are determined successively since \(v=E_0 S+D+O(S^{-1})\).
Then \(x,y\) are bounded and polynomiality in the original
source proves the assertion.

## A sextic in the chart

**Proposition PlanarDegree168FiveOne.**
Case 1 of the chart lemma is impossible.

Scale the two outputs to have leading coefficients
\(S^{10},S^{15}\) in \(z\). In the Laurent expansion of
\(V-U^{3/2}\) at \(z=\infty\) a term of highest degree
\(j>-3\) must commute at the top, since \(6+j-1>2\).
Its coefficient is proportional to \(S^{5j/3}\), so
\(3\mid j\). Subtract a multiple of \(U\) and a constant
from \(V\) and absorb a multiple of \(U^{1/2}\) by a constant
translation of \(U\). Thus \(V-U^{3/2}=O(z^{-3})\).
These operations preserve the support bounds and (1).

Write \(Z=S^2z,\ F=S^2 U,\ G=S^3 V\), which are polynomials
in \(Z,S\) by the scalar bound. Translate \(X=Z+d(S)\) to
depress the monic sextic \(F\). By \(i+j\le8u\) the
coefficient of \(Z^i\) in \(F\) has degree at most
\(3(6-i)\) in \(S\), so \(\deg d\le3\) and the bounds
persist in \(X\). We have \(G=[F^{3/2}]_+\) in \(X\) and
\[
 \mathcal J=S(F_XG_S-F_SG_X)+2FG_X-3F_XG
     =\kappa((X-d)^2+a S^2(X-d)+(b+cS)S^4).                       \tag{3}
\]
Let \(L\) be the coefficient at \(X^{-3}\) of \(F^{3/2}\).
The coefficients at \(-1,-2\) vanish. At \(X^2\) in (3)
substitute \(G-F^{3/2}=-LX^{-3}+\cdots\) for \(G\).
This gives \(24L-6SL'=\kappa\), so \(L=\kappa/24+\ell S^4\)
has no multiple roots.

Write
\[
 F=(X^3+A X+B)^2+2C X^2+2D X+2(AC+E).
\]
The first two negative coefficients yield
\(AC^2+2CE+D^2=BC^2-2DE=0\).
If \(C=0\) then \(D=0,\ L=3E^2/2\), so \(E\) is constant.
With \(Y=X^3+AX+B\) we have \(G=Y^3+3EY\) and
\(\mathcal J=12E^2(3X^2+A)\). Thus \(d(0)=A(0)=0\), so
\(F_X(0,0)=0\). This contradicts the scalar top. In fact
at \(S=0\) in (1), the term \(z^2\) must come from the
\(z\) term of \(U(z,0)\) and the \(z^2\) term of \(V_S(z,0)\)
by \(2i-j\le u\). Therefore \([Z]F(Z,0)\ne0\) in the
untranslated variable.

Otherwise \(R=D/C\) satisfies \(R^3+AR+B=0\).
It is polynomial of degree at most three by integral
closedness and the degree bounds. Put \(M=A+3R^2\).
The third negative coefficient gives
\(8L=-C^2(4C-3M^2)\). Thus \(C\) is a nonzero constant,
and \(M^2\) is a constant plus a multiple of \(S^4\).
We first exclude a zero constant term in this square.

At \(S=0\) the derivative term in (3) vanishes. If \(M(0)=0\),
substituting
\[
 A=M-3R^2,\quad B=2R^3-MR,\quad D=RC,\quad
 E=C(R^2-M/2)
\]
in \(2FG_X-3F_XG\) gives discriminant \(81C^6 R(0)^2\)
there. The right side has zero discriminant, forcing
\(R(0)=0\). Then \(F(X,0)=X^6+2CX^2\) and the quadratic
has no linear term, so \(d(0)=0\), again impossible.
Hence \(M(0)\ne0\) and \(M\) is constant by the square
identity.

With \(T=SR'\), expansion of (3) now gives discriminant
\(9C^4\) times
\[
  16C^2 M+4CM^3-12M^5+
  9C^2(R+T)^2+72CM^2 R(R-T)+36M^4 R^2 .                         \tag{4}
\]
It must have degree five and order at least four at zero
by (3). Thus \(\deg R=3\). The coefficient at degree six
in (4) divided by the squared leading coefficient of \(R\)
is \(36(2C-M^2)^2\). Consequently (4) is
\(C^2(-24M+9(T-3R)(T-11R))\).
Its constant term forces \(R(0)\ne0\), then the coefficients
at \(S^i\), \(1\le i\le3\), successively force \([S^i]R=0\)
by the nonzero multipliers \(9C^2 R(0)(66-14i)\).
This contradicts degree three.

## Two triple roots

**Proposition PlanarDegree168ThreeThree.**
Case 2 of the chart lemma is impossible.

Let \(H=S^2-1\). Normalize the leading coefficients in
\(z\) to \(H^6,H^9\). As in the previous argument,
in \(V-U^{3/2}\) any highest degree \(j>-1\) requires a
coefficient proportional to \(H^{3j/2}\). Hence \(j\)
is even and the same output changes give \(O(z^{-1})\).
Put \(Z=H^2z,\ F=H^2 U,\ G=H^3 V\). These are polynomials
by the two scalar bounds. Depress the monic quartic by
\(X=Z+d(S)\), obtaining
\[
 F=X^4+A X^2+B X+C,\qquad G=[F^{3/2}]_+,\qquad
 \deg A\le2,\quad\deg B\le3,\quad\deg C\le4 .
\]
Indeed (2) puts \(Z\) at a polynomial center with width
\(S\) at infinity, so in the shifted variable \([Z^i]F\)
has degree at most \(4-i\). To see the bound, \(F=O(S^4)\)
under that substitution, and the scaled displacement tends
to an affine function of \(t\) with nonzero slope. Distinct
powers cannot cancel at an excessive highest order.
Depressing preserves these bounds.

The bracket now reads
\[
 H(F_XG_S-F_SG_X)+H'(2FG_X-3F_XG)
  =\kappa((X-d)^2+aH^2(X-d)+(b+cS)H^4).
\]
Put \(L=[X^{-1}]F^{3/2}=3B(C-A^2/4)/4\).
The \(X^2\) coefficient gives \(4HL'-14H'L=-\kappa\).
The homogeneous solution is proportional to \(H^{7/2}\),
so by substitution \(L\) is a nonzero multiple of
\[
                     S(16S^6-56S^4+70S^2-35).                    \tag{5}
\]
In particular \(B\) is cubic.

At \(S=\pm1\), in the untranslated \(Z\), we have
\[
     F=Z^4+r Z^3+5r^2 Z^2/8+3r^3 Z/32,\qquad r\ne0 .
\]
Indeed use the scalar variable \(H\sqrt z\), with residual
\(U/z,\ V/z^{3/2}\) even and odd of degrees six and nine.
Their bracket is a nonzero constant in the scalar equation
by (1). The [even sextic calculation](PLANAR_TOTAL_DEGREE_167.md#multiple-roots-at-the-fifth-slope)
gives the formula after multiplying by \(Z\). Consequently
\(A=r^2/4,\ B=-3r^3/32\) at each end. Also \(L\) is
proportional to \(r^7\) with the same nonzero multiplier.
Thus \((B(1)/B(-1))^7=-1\).

This forces \(B\) odd. Indeed (5) has seven distinct roots
modulo 263, namely \(0,\pm62,\pm111,\pm117\).
Of the 35 triples only those consisting of zero and an
opposite pair give the required seventh power, by direct
enumeration. This test is necessary for every characteristic-zero
factor by reduction at a prime over 263 in the splitting
field. The leading coefficient and values at \(\pm1\)
are units there. The bijection on roots respects negation,
so the same description holds before reduction.

The two \(r\)'s now have ratio \(-1\) since its cube and
seventh power are both \(-1\). Hence \(A(1)=A(-1)\), making
\(A\) even. By (5) so is \(C\). The simultaneous negation
of \(X,S\) preserves \(F,G\) and the entire left side of the
bracket. Its discriminant in \(X\) must be even in \(S\).
But the right side has discriminant
\(\kappa^2 H^4(a^2-4b-4cS)\), a contradiction.

## Five conjugate roots and zero

**Proposition PlanarDegree168FiveOrbit.**
Case 3 of the chart lemma is impossible.

Normalize the leading coefficients to \(S^{12},S^{18}\).
Set \(Z=S^5 z,\ F=S^8 U,\ G=S^{12} V\).
These are monic polynomials of degrees four and six in \(Z\)
by the \(5i-j\) bounds. At \(S=0\) they are the square
and cube of \(Z(Z+\delta)\). Depress \(F\) by \(X=Z+T(S)\)
and write \(F=(X^2+A)^2+BX+C\).
By (2) the center in \(Z\) has degree at most four and
the width is \(S^2\). The same coefficient argument gives
\[
     \deg T\le4,\quad\deg A\le4,\quad\deg B\le6,\quad\deg C\le8 .
\]
The Jacobian equation is
\[
 \mathcal J=S(F_XG_S-F_SG_X)+8FG_X-12F_XG
     =\kappa S^6((X-T)^2+aS^5(X-T)+(b+cS)S^{10}).                \tag{6}
\]

We give the local orders used next. At \(X=T\) we have
\(F=O(S^8),\ F_X=O(S^3),\ G=O(S^{12})\) by polynomiality
in \(z,S\). The two critical points of \(F\) reducing to
the distinct double roots lift simply as critical points.
At the first the critical value has order at least six
since the derivative at \(T\) has order at least three.
At the other the critical value has order at least three.
Here are details establishing the latter bound directly.
Near \(Z=-\delta\) solve \(F_X=0\) for the critical point
\(X_*(S)\). If its value has order \(e<3\), translate
to this center and give the displacement order \(e/2\).
Then \(F\) starts with \(S^e\) times a squarefree
quadratic. In these coordinates the two outputs are
\(S^{-8}F,S^{-12}G\), with Jacobian in \(X,S\)
of order \(-15\) by (6) at the nonzero root.
After substitution of the scaled displacement the Jacobian
has order \(-15+e/2\). The candidate order from the two
tops is at most \(-21+5e/2\), strictly lower, since the
cubic term in \(G\) gives order at most \(3e/2\) there.
The commuting equation requires the leading coefficient
of \(G\) to be a power of the squarefree quadratic with
exponent \((12-\operatorname{ord}G)/(8-e)\). This exponent
is at least \(3/2\), and the degree is at most three,
impossible. Thus both critical values vanish modulo \(S^3\).
Equivalently \(B,C=O(S^3)\). Indeed at each successive
order below three the first variation of the critical
values of \((X^2+A)^2+BX+C\) is the linear remainder
evaluated at the two distinct roots of \(X^2+A(0)\).
It follows also that \(T^2+A=O(S^3)\) by \(F_X(T)\),
and \(BT+C=O(S^6)\).

In \(z\) the commutation argument above now permits every
integral degree \(j>-1\). After removing \(U,1\) terms
from \(V\) and translating \(U\) to absorb the degree-two
term, the polynomial part of \(G\) is the sum of those of
\[
        F^{3/2},\quad l S^2 F^{5/4},\quad h S^6 F^{3/4},
                    \quad d S^{10}F^{1/4}
\]
for constants \(l,h,d\). Translation of \(U\) can change
the degree-one term, which is allowed. All the previous
orders and bounds persist. Scale \(Z\) and renormalize
the monic outputs so \(T(0)=1,\ A(0)=-1\), absorbing the
scalings in (6). At \(X=T\) the polynomial part of
\(F^{3/2}\) has order at least six, whereas that of
\(F^{5/4}\) at \(S=0,X=1\) gives \(1-5/2+15/8\ne0\).
Thus \(l=0\). With \(Y=X^2+A\) this gives
\[
     G=Y^3+3Y(BX+C)/2+3B^2/8
                 +h S^6(X^3+3AX/2+3B/4)+d S^{10}X.
\]
At \(T\) the sixth coefficient gives \(h=3([S^3]B)^2/4\).
If \([S^3]B=0\) then \(C=O(S^4)\) too, and the coefficient
of \(S^6 X^2\) in (6) vanishes by substitution. Therefore
scale \(S\) to make \([S^3]B=1\).

Write
\[
 A=-1+\sum_{1}^4 A_i S^i,\quad
 B=S^3(1+\sum_{1}^3 B_i S^i),\quad C=S^3(-1+\sum_{1}^5 C_i S^i).
\]
Here and below the sums use index \(i\).
The remaining coefficient checks are short. Form
\(\mathcal J/S^6=D X^2+E X+L\) from the displayed polynomials.
By (6) we must have
\[
 D=-15,\qquad N=E/30=T-aS^5/2,\qquad
 L+15N^2=-15(b-a^2/4+cS)S^{10}.
\]
The value \(-15\) is obtained at zero. In orders one and
two set the coefficients in \(D,N^2+A,(BN+C)/S^3\) equal
to zero in that order. This gives
\(A_i=B_i=C_i=0\) for \(i=1,2\). Orders three through five
in \(D\) give
\[
 C_3=3A_3/4+B_3+3/4,\quad C_4=3A_4/4+2d/3,\quad C_5=0 .
\]
Now \(1440[S^8]N=(9A_4+8d)^2=0\). Substituting
\(d=-9A_4/8\) gives \([S^8](L+15N^2)=108A_4^2/80=0\).
Hence \(A_4=d=0\), making the coefficient at eleven zero
as well. This contradicts \(c\ne0\) and finishes the two
square faces.

## The octic chart

**Lemma PlanarDegree168OcticChart.**
At \((12,44)\) there would be polynomials \(U,V\) in \(z,v\)
of \(v\)-degrees eight and twelve, with Jacobian \(\kappa v^2\),
\(\kappa\ne0\). Their leading coefficients can be normalized
to \(h^2,h^3\) for \(h=z^7 H(z)\) with \(H(0)=1\) squarefree
of degree five. There is a cubic \(G\), \(G(0)=1\), satisfying
\[
           4zHG'+(zH'-17H)G=-17.                                  \tag{7}
\]
For \(u=2,3\) respectively the supports satisfy \(2j-i\le u\)
on \(z^i v^j\).

Indeed the primitive base is \(y^{-4}f(xy^4)\). Translate
the root of multiplicity seven to the origin of its argument
and normalize the coefficient polynomial to \(h\). The
mate equation gives \(4B'-3(h'/h)B\) nonzero constant,
with \(B\) of degree nine vanishing simply at each of
the six roots. Thus \(B\) is proportional to \(zHG\) with
(7). In particular \(G\) is squarefree and prime to \(zH\).

Use the opposite anchor \((11,3)\) of the
[power calculation](#traces-and-lines). After integral
shifts, a genuine split at \(1<r<11/3\) has denominator at
most three and must have some \(l(r-1)/(11-3r)\) integral.
For \(r=4/3,3/2,5/3,2,7/3,5/2,8/3,3,10/3,7/2\), the
orbit and multiplicity conditions leave only three and
\(7/2\). At three choose a double root if present, else a
simple one. The new anchor is \((8,2)\) or \((5,1)\).
A split of the double before four could only be at \(7/2\),
with pole order \(5/2\) at a simple root, impossible.
The linear base has no tie before four. At an initial split
at \(7/2\), choose the simple zero, giving \((4,1)\).
Thus, allowing also no split before \(11/3\), we have a
chart \(y=1/v,\ x=v^4(z+C)+g(v)\), \(\deg g\le3\), in
which the outputs are polynomial. Indeed the weights at
four are nonpositive after centering, since this already
holds at the first zero of the anchor weight and all
transverse powers are nonnegative. Take \(C\) to be the
original root of multiplicity seven. The correction \(g/v^4\)
is \(O(v^{-1})\) at infinity, so both the primitive face and
the scalar slope \(1/2\) in its argument persist. This gives
the stated bounds and differentiation gives the bracket.

## From a square root to a cubic divisor

**Proposition PlanarOcticSquareCondition.**
For the preceding chart there must be a monic divisor
\(D_0\mid G\), possibly constant, such that
\[
          H^2+\alpha H G/D_0+\beta z^4 D_0^4                         \tag{8}
\]
is a polynomial square, with \(\alpha\ne0\).

This extends the [centered Laurent calculation for degree six](PLANAR_TOTAL_DEGREE_139.md#the-polynomial-case)
to degree eight. One must control the poles of four consecutive
coefficients **before** centering.

Let \(L=\sqrt U\) with leading term \(h v^4\). Until degree
\(-5\) in \(v\), a highest term of \(V-L^3\) of degree
\(j>-5\) has coefficient proportional to \(h^{j/4}\), since
its top bracket in degree \(7+j\) vanishes. The simple
roots of \(H\) force \(4\mid j\). As before normalize the
outputs by subtracting a multiple of \(U\) and a constant
from \(V\), and translating \(U\) by a constant. Then
\[
      V=L^3+\lambda L^{-1}+f_0 h^{-2}v^{-5}+O(v^{-6}).
\]
The coefficient of \(v^2\) in the bracket gives
\(8 f_0'-6(h'/h)f_0\) a nonzero constant, so by (7)
and uniqueness \(f_0\) is proportional to \(zHG\).

Put \(X=z^2 v\) and \(T=(z/H)L(z,X/z^2)\), monic of degree
four. Write
\[
 T=X^4+m X^3+A_0 X^2+B_0 X+C_0+
      D/X+E/X^2+F/X^3+I/X^4+\cdots .
\]
Then \(T^2\) is polynomial in \(X\) over \(k(z)\).
Multiplying the last expansion of \(V\) by \((z/H)^3\)
shows the negative coefficients through degree \(-5\) of
\[
          T^3+\lambda z^4 H^{-4}T^{-1}+K X^{-5},
           \qquad K=k_0 G/H^4,\qquad k_0\ne0                     \tag{9}
\]
must vanish. In fact \(k_0 G/H^4=z^{13} f_0/(H^3 h^2)\).

Every displayed coefficient of \(T\) through \(F\) has
denominator dividing \(H\), and \(I\) has denominator
dividing \(H^2\). The scalar bound gives regularity at
zero directly in \(T^2=z^2 U(z,X/z^2)/H^2\) and hence
in its monic root. Elsewhere only zeros of \(H\) matter.
At a simple root \(r\) put \(w=1/v\) and
\(W=w^8 U(z,1/w)\). We claim the critical point of \(W\)
in \(z\) reducing to \(r\) has critical value \(O(w^8)\).
Indeed the simple-root chart in the
[regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity)
has \(L=4,\ g=3\) in its notation. The root is simple in
the base, so all earlier translations have integral slopes
by adjacent powers. Thus \(U\) is bounded coefficientwise
at \(z=\phi(w)+w^4 t\), \(\phi(0)=r\).
This gives \(W(\phi)=O(w^8),\ W_z(\phi)=O(w^4)\).
Since \(W_{zz}\) is a unit there, the critical point differs
by \(O(w^4)\), proving the claim.

In the complete local ring at \((w,z-r)=(0,0)\), \(W\)
minus this critical value is a square, by Taylor expansion
about the critical point and the unit square root. Choose
the sign reducing to \(h\). Thus the expansion of \(\sqrt W\)
at fixed \(z\) has regular coefficients through \(w^7\),
and at most a simple pole at \(w^8\), by the first correction
divided by \(2h\). This proves the claimed denominators,
including after the constant translation of \(U\).

Now replace \(X\) by \(X-m/4\) and denote the new polynomial
part of \(T\) by \(X^4+AX^2+BX+C\), its next coefficients
by \(D,E_1,F_1,I_1\). Translation preserves \(K\) in (9).
The three negative coefficients at \(-1,-2,-3\) give
\[
 \begin{aligned}
 2ADE_1+BD^2+2DI_1+2E_1F_1&=0,\\
 AE_1^2-CD^2+2E_1I_1+F_1^2&=0,\\
 3BE_1^2+6CDE_1+D^3-6F_1I_1&=0 .
 \end{aligned}
\]
If \(D=0\) the first two give \(F_1=0\), then \(BE_1^2=0\).
In both alternatives the coefficient at \(-5\) of \(T^3\)
is zero by expansion, contradicting (9), since \(T^{-1}\)
has no such term.

Define
\[
 R=E_1/D,\quad Y=F_1/D,\quad Z=I_1/D,\quad
 u=Y-R^2,\quad v_1=Z-RY,\quad M=A+3R^2+3Y .
\]
The first two equations determine
\(B=-2AR-2Z-2RY,\ C=AR^2+2RZ+Y^2\).
The third and the next two coefficients give
\[
 \begin{aligned}
 D&=6uv_1,\qquad 2K=D^3 M,\\
 2\lambda z^4/H^4&=3D^2((M-u)u^2-(2Ru-v_1)^2).
 \end{aligned}                                                    \tag{10}
\]
For a direct expansion let \(P_0\) be the polynomial part
of the centered \(T\) and \(W_0=T-P_0\). The negative
part of \(T^3\) is that of \(3P_0 W_0^2/2+W_0^3\) since
\(T^2\) is polynomial. It suffices to find the terms of
\(W_0\) down to degree \(-8\) by squaring. This is the
calculation in the checker.

Put \(D_*=HD,\ E_*=HE,\ F_*=HF\), all polynomials.
Undoing the translation gives
\[
 M=A_0+3m E/D+3(E/D)^2+3F/D,\qquad
 u=(D_*F_*-E_*^2)/D_*^2.
\]
Thus \(H D_*^2 M\) is polynomial. By (10),
\(2k_0 G=D_*^3 H M\), so \(D_*\mid G\).
Since \(G\) is squarefree and prime to \(H\), at a zero
of \(D_*\) the expression \(H D_*^2 M\) is nonzero.
Consequently \(E_*\) is nonzero there, so \(u\) has a pole.
At any other point \(v_1\) has denominator dividing \(H\)
locally. Indeed with \(r=m/4\) it equals
\(I/D-EF/D^2+2ru\), using the uncentered coefficients.
Thus \(u\) has no finite zero by \(6uv_1=D_*/H\), even
at \(H=0\). Its numerator is a nonzero constant \(\gamma\).

Finally rearrange (10) as
\[
  (H D_*^3(2Ru-v_1))^2
      =2k_0\gamma^2 HG/D_*-\gamma^3 H^2
          -(2\lambda/3) z^4D_*^4 .
\]
A rational square root of a polynomial is polynomial.
Scaling the square and taking the monic associate of
\(D_*\) gives (8).

## Counting the squares

**Proposition PlanarDegree168SquareTest.**
No pair \(H,G\) as in (7) permits (8).

Write \(G=1+a z+b z^2+c z^3\). In (7) determine the
coefficients of \(H\) through degree five successively
using multipliers \(j-17\). Degree eight cancels.
Impose degrees six and seven with \(c[z^5]H\) inverted.
At \(a=0\) the ideal contains one. Thus by rescaling \(z\)
we take \(a=1\), which preserves the form of (8).
Lexicographic elimination gives \(c\) polynomial in \(b\)
and the irreducible equation
\[
 42625920 b^7-19444880 b^6-109705497 b^5+
 139907625 b^4-108490800 b^3+91312650 b^2-
 53065155 b+11962665=0 .
\]
The checker computes this presentation over the rationals
and verifies the specialization \(b=-26,\ c=20\) modulo
83. The leading coefficient of the septic and all needed
denominators are units. In this residue field
\[
 H=1-6z+37z^2+11z^3-9z^4+27z^5,\qquad
 G=1+z-26z^2+20z^3
\]
and the three roots of \(G\) are \(-5,-18,16\).
Since the presentation gives one field, we may use the
same specialization for each embedding by transport.
Extend the prime to the splitting field. The roots are
integral there and reduce distinctly, so every monic
divisor specializes to one of the eight tested divisors.

Here is the lifting argument, which must account for the
known squares. For \(i=\deg D_0\) take \(N=\max(5,2i+2)\)
and \(W=\sum_{j=0}^N w_j z^j\). In the projective space
of its coefficients impose
\[
             W^2\in\langle H^2, HG/D_0, z^4 D_0^4\rangle .          \tag{11}
\]
The three generators have rank three in every listed
reduction. Thus the quadrics can be formed integrally at
the chosen prime by using a unit minor, and reduce to the
same span of quadrics as using a nullspace over the residue
field. The checker computes the dimension and multiplicity
of the homogeneous coordinate ring by a Gröbner basis over
\(\mathbb F_{83}\). The entries refer to each individual
divisor.

| \(i\) | Number of divisors | \(N\) | Ring dimension | Multiplicity |
|---:|---:|---:|---:|---:|
| 0 | 1 | 5 | 1 | 3 |
| 1 | 3 | 5 | 1 | 3 |
| 2 | 3 | 6 | 1 | 3 |
| 3 | 1 | 8 | 1 | 3 |

In particular the Hilbert function is three in all
sufficiently high degrees. In each degree the rank of the
matrix of monomial multiples of the equations cannot fall
on passing to characteristic zero, by nonvanishing minors.
So the characteristic-zero quotient has dimension at most
three in each sufficiently high degree.

There are always the two distinct points \(H,z^2 D_0^2\).
At \(H\) there is also a nonzero tangent direction \(G/D_0\)
in (11), by squaring modulo the square of a parameter.
Any third distinct point would force quotient dimension
at least four in high degrees. Indeed evaluations at the
three points and this directional derivative annihilate
the ideal. They are independent by interpolation. To
isolate the derivative use a linear form vanishing at
\(H\) with nonzero derivative and multiply by forms
vanishing at the other two points but nonzero at \(H\).
Ordinary evaluations are independent by the same separation
of points. Degrees can be raised by forms nonzero at the
point in question. Thus only the two known points occur.
Neither has a nonzero middle coefficient in the independent
span in (11). This proves the proposition.

The octic chart, the two square faces and the short
exclusions now exhaust the census, proving the theorem.

## Verification and scope

Run the following from the repository root with SymPy
and Singular available.

```bash
.venv/bin/python research/jacobian/planar-degree-frontier/verify_total_degree_170.py
```

The checker imports the all-root recursion from
[the degree-134 checker](verify_total_degree_134.py).
It verifies the new census, square continuations, coefficient
identities, septic tests and specializations. The geometric
arguments and admission to the charts are written proofs.
This internal proof requires any planar counterexample to
have a component of total degree at least 171. Unrestricted
plane inversion remains open.
