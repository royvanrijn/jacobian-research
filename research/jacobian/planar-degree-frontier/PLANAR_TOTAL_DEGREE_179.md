# Two branches of an approximate root and plane inversion through degree 179

**Theorem PlanarTotalDegree179.**
Let \(K\) be a characteristic-zero field and \(P,Q\in K[x,y]\)
have nonzero constant Jacobian. If both total degrees are at
most 179 then \(K[P,Q]=K[x,y]\).

The main family result concerns the corner \((5,20)\).
At a triple root we take an approximate root of the smaller
output in a polynomial chart. On a level of this approximate
root the remaining variable satisfies a **quadratic** equation.
Boundedness on both branches at infinity and a bound at the
ramified end force the smaller output to descend. This
excludes the triple-root shapes for all degree ratios.

The other two arguments use the opposite Newton side in
different ways. At \((10,25)\) it restricts the coefficient
space. At \((16,28)\) it supplies ramification on a general
fibre. The [checker](verify_total_degree_179.py) covers the
finite census, the coefficient obstruction and the list
of splits used for the ramification estimate.

Work over \(\mathbb C\). A hypothetical counterexample is
defined over a finitely generated subfield of \(K\) which
embeds into \(\mathbb C\). Generation descends by faithful
flatness and then extends to \(K\).

## The triple root at the fifth slope

**Theorem PlanarFifthCornerTripleRootExclusion.**
Let \(2\le m<n\) be coprime. A Keller pair of total degrees
\(25m,25n\) cannot have highest forms at weight \((5,-1)\)
proportional to the powers \(m,n\) of
\[
           y^{-5}t(t-C)^3(t-D),\qquad
           t=xy^5,\qquad CD(C-D)\ne0.
\]
These are the triple-root data with quotient degrees
of F3 and F4 in the [GGHV table, p. 25](https://arxiv.org/pdf/1708.07936v1),
allowing exchange of labels. We derive the alternatives
directly. The complementary double-root result is the
[exclusion for F2](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#double-roots-and-the-family-f2),
following [Niedbala Giraudin](sources/niedbala-giraudin-f2-2611.00685v1.pdf).
A quadruple root is outside both statements.

**Scalar data.** Put \(N=m+n\). By the
[fifth-corner scalar test](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-polynomial-identity-at-the-corner-520),
at \(t=C\) the scalar slope and remaining exponent are
\[
  \sigma=\frac{5N-4}{3N-1},\qquad E=5-3\sigma=\frac7{3N-1}.
\]
The reduced denominator \(d\) of \(\sigma\) divides \(m\)
or \(n\). The cancellation divides seven and must be seven
since \(3N-1>n\). Thus \(E=1/d\). As
\(2d>m,\ d<n<3d\), the alternatives are
\[
         d=m,\quad n=(4m+1)/3,\qquad\text{or}\qquad
         n=2d,\quad d=3m-1 .
\]
Before this slope only the integral shift \(\beta y\)
is possible, with \(\beta=0\) allowed. At
\(t=C+\beta y+y^\sigma\xi\) the reductions after removing
\(y^{-mE},y^{-nE}\) have degrees \(3m,3n\) in \(\xi\).
Call them \(p,q\). The scalar bracket
\(E(mpq'-np'q)\) is a nonzero constant up to the output
scalings, so the roots are simple and disjoint.

If \(d=2\), the degrees are \(50,75\). By the
[earlier bound](PLANAR_TOTAL_DEGREE_174.md) the pair
would be invertible. Yet on a general first level the
simple roots of \(p\) lift and \(Q\) grows as a nonzero
multiple of \(y^{-3/2}\). In a local uniformizer this
is a pole of order at least three. On an invertible
first level \(Q\) is a coordinate of the affine line
and has just one simple pole on its completion.
Henceforth \(d\ge3\). Write
\[
             \delta=\sigma-1=(2-E)/3,\qquad
             0<\delta<2/3,\quad E+\delta<1.
\]

**Polynomial chart.** Use the opposite chart in the
[double-root proof](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#double-roots-and-the-family-f2)
up to the point where a double root is assumed. The argument
there uses the simple root at zero, the \((5,-1)\) top and
the total degrees alone. In particular the \(x\)-degrees
are \(5m,5n\) with leading coefficients proportional to
\(y^{20m},y^{20n}\). In flipped coordinates the start
\((20,5)\) and bracket mate start \((16,4)\) give opposite
anchor \((4,1)\) by
[GGV, Corollary 7.4](https://arxiv.org/pdf/1401.1784v3).
Removing the earlier integral translations gives
\(x=v^4Z+g(v),\ y=1/v\) with \(g\) a Laurent polynomial
of largest exponent at most three. Both outputs are
polynomial in \(Z,v\). Set \(Z=z+Cv+\beta\) and denote
the outputs by \(U,V\), with \(U\) scaled to be monic
in \(z\). Their Jacobian in \(z,v\) is a nonzero
multiple of \(v^2\).

Since \(t=C+(z+\beta)/v+O(v^{-2})\), the ordinary
top of \(U\) is
\[
              \big[z^3(z+Cv)(z+(C-D)v)\big]^m.
\]
Indeed the total degree after substitution is bounded
termwise by the original weight \(5i-j\) of \(x^iy^j\).
The scalar substitution is now \(z=v^{-\delta}\xi\)
up to a smaller translation. Thus every monomial
\(z^i v^j\) in \(U\) satisfies \(j-\delta i\le mE\),
and \(v^{-mE}U(v^{-\delta}\xi,v)\) tends to \(p(\xi)\)
with the chosen scaling.

**The approximate root.** Fix a general level \(A\)
and form the monic polynomial part at \(z=\infty\)
\[
                     H=[(U-A)^{1/m}]_+ .
\]
Monic recursion gives polynomial coefficients in \(v\).
The coefficient of \(z^{5-i}\) has degree at most \(i\)
in \(v\), by the same bounds on successive coefficients
of \(U\). Its degree-five homogeneous part is therefore
\(z^3(z+Cv)(z+(C-D)v)\).

Here are estimates on whole discs, including points
off the level \(U=A\). The simple roots \(0,D\) of the
base give groups centered at
\(\phi_1(v)\sim-Cv,\ \phi_2(v)\sim(D-C)v\), respectively.
At each, both outputs are bounded at
\(z=\phi_i(v)+v^{-4}\eta\) for bounded \(\eta\).
Indeed the simple-root argument in the double-root proof
removes integral translations in \(t\) up to width \(y^5\),
which becomes \(v^{-4}\) in \(z\). These centers may be
taken to be Laurent polynomials. Each group gives \(m\)
simple lifts of \(U=A\). The scalar group at zero gives
\(3m\) more, exhausting degree \(5m\).

For large positive \(v\) take discs with these centers
and radii \(\Lambda v^{-4},\Lambda v^{-4},\Lambda v^{-\delta}\),
choosing \(\Lambda\) large so the lifts lie in the half discs.
As in [Jaswal, Proposition 6.2](../monodromy-theory/sources/jaswal-hexagon-2612.01596v1.pdf),
the root chosen at infinity is single-valued outside the
discs because each count is divisible by \(m\).
For \(z\) in a half disc integrate this root against
\(d\zeta/(2\pi i(\zeta-z))\) on a large circle.
The integral is \(H(z,v)\) by Laurent expansion. Deform
onto the three boundaries. The root there is respectively
\(O(1),O(1),O(v^E)\). The own boundary contributes at
most a constant times its bound and any other contributes
at most its bound times its radius divided by a constant
times \(v\). Thus \(H\) is bounded at the simple centers
and \(H(v^{-\delta}\xi,v)=O(v^E)\) for bounded \(\xi\).
The latter estimate forces \(j-\delta i\le E\) for every
term, by evaluating the highest coefficient polynomial
in \(\xi\).

Together with total degree five, \(E+\delta<1\) and
\(3\delta+E=2\), this gives
\[
          H=a z^3v^2+z^2 l(z)v+h(z),\qquad
          a=C(C-D)\ne0,\quad \deg l\le2,\quad
          h\ \text{monic of degree five}.                       \tag{1}
\]

**Comparison on a general level of \(H\).** With \(T\)
indeterminate, reduce \(U\) modulo \(H-T\) in
\(\mathbb C[T,z,z^{-1}][v]\). The leading coefficient in
(1) is a unit. Write the remainder \(R(z,T)+vS(z,T)\).

At \(z=\infty\) the two values of \(v\) are asymptotic to
distinct nonzero multiples of \(z\). On **both** branches
\(U\) is bounded. To see the required precision, at each
simple center \(H(\phi_i,v)=O(1)\), and \(H_z(\phi_i,v)\)
is asymptotic to a nonzero multiple of \(v^4\) by the
degree-five part. In \(H(\phi_i+v^{-4}\eta,v)-T\) the
reduction at infinity is affine in \(\eta\) with nonzero
slope, by total degree. Lift it over \(\mathbb C(T)\)
and invert \(z\sim\lambda_i v\). These two series give
the two branches and the bounds on \(U\) apply there.
Consequently \(S=O(1/z)\) and \(R=O(1)\) at infinity.

At zero the quadratic gives
\[
       v_\pm\sim\pm\sqrt{(T-h(0))/a}\ z^{-3/2}.
\]
On each branch \(U=O(z^{-3mE/2})\) since
\(j-2i/3\le j-\delta i\le mE\). As \(mE\le1\),
subtracting the values and dividing by \(v_+-v_-\)
shows \(S\) has no pole at zero. Being Laurent in \(z\)
and vanishing at infinity, it is zero.

If \(d=m\), then \(3n=4m+1\) and the exponents in \(q\)
are congruent to one modulo \(m\). Thus \(q(0)=0\)
and \(p(0)\ne0\). The term \(p(0)v\) is the only term
of \(U\) with \(j-2i/3=1\), by strict inequality for
\(i>0\). The two leading coefficients would be opposite,
contradicting \(S=0\). If \(d=3m-1\), then \(3mE/2<1\).
The Laurent polynomial \(R\) cannot have a pole at zero
and is constant in \(z\). Substituting \(T=H\) yields
\(U=R(H)\), where the outer polynomial has degree \(m>1\).
Then \(R'(H)\) of positive \(z\)-degree divides the
Jacobian proportional to \(v^2\), again impossible.

## The six remaining rows

**Proposition PlanarDegree175Rows.**
A counterexample through degree 179 would normalize to
\((m,n,a,b)=(2,5,10,25)\) or \((3,4,16,28)\), with
the precise faces below.

Use the [normalization](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree)
and [all-root recursion](PLANAR_TOTAL_DEGREE_134.md#a-recursion-on-all-large-roots).
After minimizing, the [bound through 174](PLANAR_TOTAL_DEGREE_174.md)
leaves coprime \(2\le m<n\) with \(0<a<b,\ na\ge30\),
\(175\le n(a+b)\le179\). Each support is in the rectangle
with upper vertex \(u(a,b)\), present for \(u=m,n\).
The counts of initial states are \(160,145,77,0,0\).
Here are all successful rows. The slope \(s\) gives
weight \((1,-s)\), \(j\) is the multiplicity at zero
and partitions give multiplicities per nonzero orbit.

| Maximum | \(m,n\) | \(a,b\) | \(s\) | \(j\) and partitions |
|---:|---|---|---|---|
| 175 | \(2,5\) | \(7,28\) | 0 | 29 options, all containing height 21 |
| 175 | \(3,5\) | \(7,28\) | 0 | 29 options, all containing height 21 |
| 175 | \(4,7\) | \(5,20\) | \(1/5\) | \(0:(2,1,1),(2,2)\) |
| 175 | \(5,7\) | \(5,20\) | \(1/5\) | \(0:(3,1)\) |
| 175 | \(2,5\) | \(10,25\) | \(1/3\) | \(1:(8)\) |
| 176 | \(3,4\) | \(16,28\) | \(1/2\) | \(0:(12,1,1),(12,2)\) or \(2:(12,1)\) |

For a positive slope write the base as
\(y^{-L} f(t)\) with \(t=xy^{1/s},\ L=a/s-b,\ g=1/s-1\).
Then \(f=t^{a-(b-j)s}H(t^{\operatorname{num}(s)})\)
with nonzero roots of \(H\) as in the partition.
The two rows at \((5,20)\) are excluded respectively by
the double-root theorem and the triple-root theorem above.
At \((16,28)\) the first and third options have a simple
root. At the root of multiplicity 12 the
[scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
with the [multiplicity gcd criterion](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces)
requires the denominator of \((7\cdot4-1)/(7\cdot12-1)=27/83\)
to divide 36 or 48. This leaves only the partition \((12,2)\).

We record the opposite data used here and below. As in the
[degree-168 application](PLANAR_TOTAL_DEGREE_170.md#traces-and-lines),
flip to \(X=y,Y=x\). The homogeneous bracket mate is
proportional to \(X^{-g}B(t)\) where
\(LB'-g(f'/f)B\) is a nonzero constant. The rational
primitive argument gives this equation up to a scalar,
and the mate from GGV has the same equation after scaling.
There is no homogeneous ambiguity since \(f^{g/L}\) is
nonrational in every row. The equation rules out poles
and forces zeros at every root, so
\(\deg B=a g/L\) by comparison at infinity.
In the first two rows center the height 21 by a constant
translation in \(y\). The sole continuation is \(s=2/7\)
with \(j=0\) and partition \((3)\) or \((2,1)\), respectively,
using \(b=21\) in the formula for \(L\).

| Original vertex | Direction in \(X,Y\) | Start | \(L,g\) | Mate start | Denominator of \(g/L\) |
|---|---|---|---|---|---:|
| \(7,28\) | \((-2,7)\) | \(21,7\) | \(7/2,5/2\) | \(15,5\) | 7 |
| \(10,25\) | \((-1,3)\) | \(25,10\) | \(5,2\) | \(10,4\) | 5 |
| \(16,28\) | \((-1,2)\) | \(28,16\) | \(4,1\) | \(7,4\) | 4 |

For [GGV, Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
the starts are common after division by \(u\), have larger
first coordinate, and the ordinary and \(Y\)-degree ratios
are \(m:n\). The start has positive weight at the primitive
direction, and through \((0,1)\). In the last two rows
it stays positive through every opposite weight \((1,-r)\)
before \(r=b/a\). Thus with the indicated denominator
\(q_0\) the first top is a \(q_0 m\)-th power in the Laurent
ring there. At a first tie the second top uses the same
base to power \(q_0 n\) by commutation, as
\((m+n)(b-ar)>1-r\).

At \((7,28)\), already at \((0,1)\) the normalized leading
coefficient in \(Y\) must have all nonzero root multiplicities
divisible by seven. The centered root at zero has height
21 and the degree is 28. This requires another root of
height seven, forbidden at slope zero by the recursion
condition \(cr\ne1\) with \(c=1/7\). This finishes the
reduction.

For both later rows we use the
[opposite-side tests](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side).
For a divided anchor \((d,e)=(b,a)/q_0\) a genuine split
before one requires \(e(1-r)/(d-er)\ge2\), impossible.
A constant shift is removed if necessary. A tie at one
would contradict exactness of \(Y\,dX\) on a general
first level in these polynomial coordinates. For a split
after one some multiplicity \(l\) must have
\(l(r-1)/(d-er)\) a positive integer. Pure shifts require
integral slopes.

## The eightfold root at (10,25)

**Proposition PlanarDegree175Layers.**
There is no Keller completion of the \((2,5,10,25)\)
row above.

Here \(t=xy^3\) and \(f=t^2(t-C)^8,\ C\ne0\).
The [scalar argument](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
works despite the square. In its subtraction step \(w\)
is an integer and the order at zero of a commuting
coefficient is \(2w/5\), forcing \(5\mid w\).
This is the only use of primitivity in the argument.
Thus at \(C\) the scalar slope is
\((7\cdot5-2)/(7\cdot8-1)=3/5\), with no prior integral
shift and remaining exponent \(1/5\).

**Admission.** We use the two-sided polynomiality method of
[Niedbala Giraudin, Section 5](sources/niedbala-giraudin-2611.00896v1.pdf)
as in [the F7 and F8 admission](PLANAR_TOTAL_DEGREE_149.md#admission-to-the-degree-147-systems).
The opposite anchor after division by five is \((5,2)\).
Before \(5/2\) a split requires \(2r\) integral. The
tests above leave only two, since \(3/2\) gives simple
roots with required order \(1/4\). Work after the possible
constant shift in \(x\), which changes \(t\) by \(O(y^3)\).
Put \(v=1/y,\ \tau=xy^2-Cv\). Let \(\alpha,\beta\)
be the two roots at slope two in \(xy^2\), allowing
zero and repeated roots. In case of a double root, center
there. There is no further tie before \(5/2\). At each
simple root the new divided anchor is \((3,1)\), with
no further tie before three. Indeed each centering is
\(x\mapsto x+\alpha y^{-2}\) or its analogue, preserving
the primitive face, ordinary and \(Y\)-degree ratios.
The old anchor supplies positivity up to two and the
centered one afterwards, so the power corollary still applies.

Hence in a Laurent expansion in \(v\) with polynomial
coefficients in \(\tau\), the coefficient at \(v^{-j}\),
\(j>0\), is divisible by \(((\tau-\alpha)(\tau-\beta))^j\).
In fact the outputs have nonpositive weight at the endpoint.
The width in \(\tau\) is \(v^{1/2}\) at a double root
or \(v\) at each simple root, and different powers
of the residual variable cannot cancel. Set
\[
  z=t-C-\alpha/v,\qquad \Delta=\alpha-\beta,\qquad
  Y_1=zv,\qquad Y_2=z(zv+\Delta).
\]
Thus both outputs \(U,V\) belong to
\(\mathbb C[v,Y_1,Y_2]\), with \(J_{z,v}(U,V)\) proportional
to \(v\). From \(Y_1^2+\Delta Y_1=vY_2\) the basis indexed
by \(0\le i\le2j\) is
\[
 M_{ij}=Y_2^{\lfloor i/2\rfloor}Y_1^{i\bmod 2}v^{j-\lceil i/2\rceil}
       =\sum_{d\ge0}\binom{\lfloor i/2\rfloor}d
                  \Delta^d z^{i-d}v^{j-d}.                      \tag{2}
\]
The leading indices are distinct. The primitive and scalar
bounds imply
\[
          j\le5u,\qquad k=u-5j+3i\ge0,\qquad u=2,5 .
\]
Indeed the shift in \(t\) has order at least one, and
the extra terms in (2) increase the deficit \(k\) by \(2d\).
The coefficient of \(v^{5u}\) is proportional to
\(z^{8u}(1+z/C)^{2u}\).

**Leading equations.** The deficit-zero polynomials are
\(zv A(z^5v^3), v B(z^5v^3)\), of respective inner degrees
three and eight. Their constant coefficients \(a_0,b_0\)
must be nonzero by the coefficient of \(v\) in the bracket.
Scale them to one. The bracket is now \(v\), and
\[
               \sum_{i+j=k}(1+7i-2k)a_i b_j=0
                      \qquad(1\le k\le11).                    \tag{3}
\]
Here \(a_3 b_8\ne0\). Solve successively for \(b_1,\ldots,b_8\)
using the factors \(1-2k\). The last equation is automatic.
Writing \(a=a_1,b=a_2,c=a_3\), the equations at nine and
ten, with \(tc=1\) for an auxiliary variable \(t\), give
the unit ideal at \(a=0\). Rescale \(z\) to make \(C=1\)
and \(v\) to make \(a=1\), renormalizing the outputs.
These scalings preserve (2) with rescaled \(\Delta\).
Exact elimination at \(a=1\) now gives
\[
 \begin{split}
   13601984 b^3-13311555 b^2+4381200 b-486000&=0,\\
                735c&=3058 b^2-1790b+300 .
 \end{split}                                                    \tag{4}
\]
The cubic is irreducible over \(\mathbb Q\). Both eliminations
are checked over \(\mathbb Q\) by the function `leading`.

**Twelve lower layers.** Remove constants and subtract
multiples of \(U^2\) and then \(U\) from \(V\) to kill
its basis coefficients at \((2,2),(1,1)\). Indeed \(U^2\)
has top term at \((2,2)\) with coefficient one on its
own scalar face, while \(U\) has no term there and has
coefficient one at \((1,1)\). This preserves (3) and
the top rows.

Give an unknown basis coefficient weight \(k\), give
\(\Delta\) weight two, and homogenize by \(h\) of weight
one. The coefficient at \(j=5u\) is prescribed as
\[
         L_u\binom{2u}{i-8u} h^k,\qquad L_2=a_3,\ L_5=b_8 .
\]
A solution before homogenizing has \(h=1\). Take all
bracket equations of deficits 1 through 12, expanding
(2). A pair of ordinary indices \((i,j),(i',j')\)
contributes the product times \(ij'-ji'\) at
\((i+i'-1,j+j'-1)\), with deficits adding. Hence these
equations are homogeneous and linear in each new layer.

Specialize the **whole** system modulo 151 at
\(b=-55,c=36\). This is a homomorphism from the ring
generated by \(b\) over \(\mathbb Z_{(151)}\) by (4)
since the leading coefficient is a unit there. All
denominators used to define \(c,B\) are units as well.
After row reduction of each successive layer the free
basis indices are \((39,24),(38,23),(40,24)\) in \(V\).
Together with \(\Delta,h\) this gives weights \(2,1,2,4,5\).
The numbers of nonzero compatibility equations in layers
seven through twelve are \(1,1,3,3,4,5\), with none earlier.
The 652 monomial multiples in weight 20 span all 273
monomials of that weight by exact elimination modulo 151.
In particular the ideal contains a power of each variable.
The specialized quotient is finite dimensional, since
all eliminated variables are polynomial in these five.

The [homogeneous specialization lemma](PLANAR_TOTAL_DEGREE_167.md#polynomiality-and-homogeneous-compatibility)
applies before the modular row reductions. Thus no nonzero
solution exists over any extension of the cubic field,
contradicting \(h=1\). This covers every embedding without
assuming that ranks of intermediate systems stay constant.

## A nine-sheet obstruction at (16,28)

**Proposition PlanarDegree176NineSheets.**
The remaining \((3,4,16,28)\) row cannot occur.

We have \(t=xy^2,\ f=t^2(t-C)^{12}(t-D)^2\) with
\(CD(C-D)\ne0\). Use the smooth completion \(\Gamma\)
of a general fibre \(P=A\), connected by the
[general-level argument](PLANAR_TOTAL_DEGREE_164.md#the-degree-150-fibre).
Project by \(w=x+y\). The polynomial \(P(w-Y,Y)-A\)
has degree 132 in \(Y\) with constant leading coefficient
by the rectangle. All points at infinity lie over
\(w=\infty\).

**Pole groups.** For large \(x\) the initial base in
\(\eta=x^{1/2}y\) is proportional to
\((\eta^2-C)^{12}(\eta^2-D)^2\), with exponent 2 in \(x\).
Each of the two roots over \(D\) gives six regular sheets
by the [regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity)
with \(A_{\rm exp}=2+2/2=3,\ b=2\). At each root over
\(C\), the state \((16,2,12;1/2)\) has just one
continuation, a split at \(5/8\) with no zero root
and one orbit of four triple roots. There is no intervening
half-integral shift. The new exponent is \(1/2\) and
the state \((19,8,3;5/8)\) forces the scalar slope
\(25/32\), allowing earlier pure shifts on the eighths
lattice. The remaining exponent is
\(19/8-3(25/32)=1/32\).

Thus at each of eight centers \(y=\phi(x)+x^{-25/32}\xi\)
the leading terms are \(x^{3/32}p(\xi), x^{4/32}q(\xi)\).
The polynomials have degrees nine and twelve with
\(3pq'-4p'q\) a nonzero constant. The eighths lattice
forces the exponents to be congruent respectively to one
and zero modulo four. Thus \(p\) has eight simple nonzero
roots and one simple root at zero, with \(q\) nonvanishing
at all nine. Each root gives a lift in \(x^{-1/32}\).

These 72 sheets give **three points**. A nonzero root
gives index exactly 32 over infinity because the term
of exponent \(25/32\) is present and the preceding
exponents lie in eighths. The 64 such sheets give two
points of pole order four for \(Q\). The other eight
sheets are stable under continuation, since the nonzero
displacements are permuted among themselves. Growth
\(x^{1/8}\) of \(Q\) forces index divisible by eight,
so they give one point of pole order one. Here \(x\)
and \(w\) have the same pole orders since \(y=o(1)\).

**Regular groups at large \(y\).** These give the
remaining \(3\cdot16=48\) sheets. The regular group
lemma starts at ratio \(28/16=7/4\). On a final group
of width \(y^{-R}\), a point of index \(e\) over
\(w=\infty\) contributes \(e(R-1)-1\) to ramification
for \(Q\). Indeed \(w\sim y\) there. We claim the sum
of these contributions is at least 24.

Apply the opposite tests above at \((7,4)\). With no
split before \(7/4\), the general reductions have
nonzero displacement at \(7/4\), forcing \(4\mid e\).
This gives at least \(e/2\). Otherwise the complete
list from the checker is as follows. Multiplicities
refer to the divided anchor.

* At \(3/2\) two opposite double roots give \(e\ge2\)
  and \(R\ge3/2+(7-4\cdot3/2)/2=2\), giving at least
  \(e/2\).
* At \(3/2\) a double zero and two opposite simple
  roots give \(R\ge2\) and \(R\ge5/2\) respectively.
  The latter have \(e\ge2\) and hence contribute at
  least \(e\). They account for half the sheets.
* At \(5/3\) a simple zero and three simple nonzero
  roots give \(R\ge2\). The nonzero groups have
  \(e\ge3\), hence contribute at least \(2e/3\)
  on three quarters of the sheets.

The bounds on \(R\) use the update in the regular
group lemma, with all multiplicities and the exponent
multiplied by four before applying it. The bounds on
\(e\) use the indicated nonzero fractional terms.
Thus every case gives the claim. All regular sheets
have bounded \(Q\), so \(\deg_\Gamma Q=4+4+1=9\).
By [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B),
\[
             2g(\Gamma)-2\ge-18+6+24=12 .
\]

**Approximate cube root.** Take the polynomial part
\(H=[(P(w-Y,Y)-A)^{1/3}]_+\) at \(Y=\infty\), fixing
a cube root of the leading constant. It has polynomial
coefficients in \(w\). Use it at \(Y=y\). We detail the
changes from the
[approximate square root estimate](PLANAR_TOTAL_DEGREE_164.md#the-approximate-square-root).

At fixed large positive \(w\) each chart in a large
coordinate \(X\) with transverse center \(\phi(X)\)
is recentered by solving \(X_0+\phi(X_0)=w\). This
works in finite Puiseux series fields since the centers
are bounded with derivative \(o(1)\). A bounded residual
variable at the final width changes by \(o(1)\), up to
sign for large \(y\). Each final regular disc contains
a multiple of three lifts by the regular group lemma,
and each pole disc contains nine. Take radii a sufficiently
large fixed multiple of \(w^{-R}\) or \(w^{-25/32}\)
so the lifts are in the half discs. Different groups
separate strictly before their final radii. Every pole
center is separated from other centers by at least a
constant times \(w^{-5/8}\), by the two splits.

The exterior cube root thus continues single-valuedly.
Deforming the integral for the polynomial part onto the
discs, each regular boundary contributes \(O(1)\) at
any lift. A pole boundary at a lift outside its group
contributes at most
\(O(w^{1/32-25/32+5/8})=o(1)\).
At a pole group's own lifts the bound is \(O(w^{1/32})\).
After division by \(w^{1/32}\) the integral there
tends to the polynomial part of \(p(\xi)^{1/3}\)
evaluated at the corresponding root, with the same
choice on all nine lifts. Indeed the rescaled radicand
tends uniformly to \(p\) on the residual circle, and
the kernel tends to \(d\xi/(\xi-\xi_i)\) for the lift
through \(\xi_i\). A cubic cannot vanish on all nine
roots. Thus \(H\) is nonconstant. It has at most simple
poles at the two points of index 32 and is regular at
the point of index eight, by integrality of pole orders.

Degree one contradicts \(g\ge7\), so \(H\) has degree
two. Write \(D_H\) for its pole divisor and \(B\)
for the remaining pole of \(Q\). Since nine is odd,
\(Q\notin\mathbb C(H)\). For large \(N\) the functions
\(H^i\) for \(0\le i\le N\) and \(QH^i\) for
\(0\le i\le N-4\) are linearly independent in
\(L(ND_H+B)\). By [Riemann–Roch](https://stacks.math.columbia.edu/tag/0B5B)
this gives \(2N-2\le2N+2-g\), hence \(g\le4\),
a contradiction.

## Verification and scope

The two exclusions finish the six-row reduction and
prove the stated bound. Run `python3 verify_total_degree_179.py`
in this directory with SymPy. The checker imports the
all-root recursion from [the degree-134 checker](verify_total_degree_134.py)
and the split enumeration from [the degree-139 checker](verify_total_degree_139.py).
Its arithmetic checks do not verify the written geometric
arguments or the imported theorems. The total-degree result
is internal. The family theorem requires the specified
Newton face and supplies no unrestricted degree cutoff
beyond 179.
