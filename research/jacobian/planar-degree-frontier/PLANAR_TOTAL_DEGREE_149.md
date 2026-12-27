# Two cube faces, polynomial recovery and plane inversion through degree 149

**Theorem PlanarTotalDegree149.**
Let \(P,Q\in K[x,y]\) over a field of characteristic zero have
nonzero constant Jacobian. If both total degrees are at most
149, then \(K[P,Q]=K[x,y]\).

We start with the [two cube faces at degree 144](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces).
The obstacle to the scalar test there is a genuine cube.
We make the subtraction **after** passing to the next face,
then transport its degree back to the opposite side.
This forces polynomiality in one chart. Polynomiality in
the original source then yields a second chart of degrees
just two and three in one variable.

For degree 147 we derive the common subring and support
conditions of [Niedbala Giraudin, F7 and F8](sources/niedbala-giraudin-2611.00896v1.pdf)
directly, and use that paper's exact systems. The degree
coverage here uses the [all-root recursion](PLANAR_TOTAL_DEGREE_134.md#a-recursion-on-all-large-roots).
The tables of [GGHV, Sections 5 and 6](https://arxiv.org/pdf/1708.07936v1)
are a comparison, with no census completeness assumption.
We work over an algebraic closure \(k\) and select highest
weights.

## The second faces

**Lemma PlanarCubeSuccessors.**
In the degree-144 normalization let \(v=1/y\).
The outputs have ratios \(u=2,3\) and rectangles with
upper vertices \(u(12,36)\). At the primitive face \((4,-1)\)
the common base, raised to powers \(u\) up to scalars, is
\[
           y^{-12}(xy^4-C_0)^9(xy^4-C_1)^3,\qquad
                   \{C_0,C_1\}=\{0,C\},\quad C\ne0 .
\]
Set \(z=x/v^3-C_0v-\mu\) with constant \(\mu\) specified
below. Write \(U,V\) for the outputs. They are Laurent in
\(v\), polynomial in \(z\), with bracket \(-J(P,Q)v\).
Their ordinary tops are proportional to
\[
                     \left(z^3(z+(C_0-C_1)v)\right)^{3u}.
                                                                  \tag{1}
\]
Exactly the following alternatives need to be tested.

* In case I, \(\mu=0\). The highest power of \(v\) is \(3u\)
  with coefficient proportional to \(h(z)^u\), with \(h\)
  of degree nine, one root of multiplicity eight and a simple
  root. Center \(z\) further at the root of multiplicity eight.
  Every \(z^iv^j\) satisfies \(3j-i\le u\).
* In case II, \(C_0\ne0\). For \(\xi=zv^{1/4}\) the highest
  part for weights \((-1,4)\) is proportional to
  \[
                 (v^{3/4}h(\xi))^u,\qquad
                 h(\xi)=\xi^5(1+\sigma \xi^4),\quad\sigma\ne0 .
  \]
  Every term satisfies \(4j-i\le3u,\ 3j-i\le u\).

Here and below ordinary top for Laurent support uses \(i+j\).
Formula (1) follows by substituting into the primitive face.

First take \(C_0=0\). The zero-root successor in the
recursion is \((9,1,24;1/4)\) in its four-entry notation.
Its only slope is \(1/3\), with zero multiplicity zero and
nonzero orbit partition \(6,1,1\) or \(8\). Thus at the
weight selecting the largest \(v\)-exponent the base is
\(v^3h(z)\), with \(h\) of degree nine and a simple zero
at zero. The other multiplicities are the partition entries.

For \(C_0\ne0\) center in the original recursion at
\(y=\lambda x^{-1/4}\), \(\lambda^4=C_0\).
The state \((21,4,9;1/4)\) has just the following options,
up to the labeling of zero.

| Slope \(r\) | Multiplicities |
|---:|---|
| \(1/2\) | \(6,1,1,1\) or \(8,1\) |
| \(9/16\) | zero of multiplicity five and four simple roots in one orbit |

For \(r=9/16\) allow a prior pure shift at \(1/2\).
To check the coordinates, set \(x=X^4\) and
\[
             y=\lambda X^{-1}+\eta X^{-2}+T X^{-4r}
\]
where \(\eta=0\) for \(r=1/2\). For the second row take
\(\mu=4\lambda^2\eta\). Indeed \(v\) starts with
\(X/\lambda\) and \((xy^4-C_0)v-\mu\) starts with
\(4\lambda^2 T X^{2-4r}\). For the first row the latter
formula holds with \(\mu=0\). These distinct powers of
\(T\) prevent cancellation at fixed weight. The normalized
\(X\)-degrees are \(4(21/4-9r)=3,3/4\), respectively.
This gives the stated leading forms before the scalar test.

We use the [scalar proof](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
with the [full multiplicity gcd](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces).
It applies also after the Laurent translations in \(x\)
here. Indeed \(x'=x-C_0v^4-\mu v^3\) still gives constant
bracket in \(x',y\). With \(t=x'y^{\rho/h_0}\) the
coefficients lie in the same \(y^{1/h_0}\) Laurent lattice,
polynomial in \(t\), which is all the subtraction uses.
In case I take \(\rho/h_0=3,\ L=3,\ g=2\). A root of
multiplicity six fails the test \(13/29\), while multiplicity
eight gives slope \(1/3\) without any earlier integral shift.
In case II take \(\rho/h_0=11/4,\ L=3/4,\ g=7/4\).
The zero root of multiplicity five gives slope \(1/12\)
with no earlier shift on the quarter lattice.
Since \(t=\xi=zv^{1/4}\), the total decay exponent in \(z\)
is \(1/4+1/12=1/3\) here too. This proves the lemma.

## Transporting the subtraction

**Lemma PlanarCubePolynomialChart.**
In both cases one can replace \(z\) by a new variable via
\(z=z_{\rm new}+g_0(v)/v^3\), \(\deg g_0\le2\), so that
both outputs become polynomial. All top forms and bounds
of the lemma persist.

Normalize the outputs at the second face. Apply the scalar
subtraction there to \(V^2-U^3\), calling the result \(W\).
All subtracted monomials \(U^i V^j\) have \(2i+3j<6\).
The top of \(W\) is a nonzero multiple of
\(v^{L+g} h B\), with \(B\) the mate polynomial of degree
\(9g/L\). Use \(z\) centered as above in case I and
\(\xi=zv^{1/4}\) in case II. In particular we know the
following data.

| Case | Degree of \(B\) | Weight used | Value of \(W\) | Term present |
|---|---:|---|---:|---|
| I | 6 | \(j\) | 5 | \(z^{15}v^5\) |
| II | 21 | \(4j-i\) | 10 | \(z^{30}v^{10}\) |

Let \(d\) be the ordinary degree of \(W\). The table gives
\(d\ge20,40\), respectively. The bracket of \(U,W\) has
degree at most 37, being a multiple of \(v(2V+\alpha U+\beta)\).
Since \(24+d-2>37\), the ordinary tops commute. By (1)
and the two coprime linear factors this makes the top of
\(W\) proportional to \((z^3(z+(C_0-C_1)v))^{d/4}\),
with integral exponent. Indeed at a positive weight the
commuting homogeneous forms have proportional powers, by
the Euler identity. The term \(z^{3d/4}v^{d/4}\) in this
power has the weight \(d/4\) in **either** row of the table.
Hence \(d=20,40\), respectively.

Now return to the original \(x,y\) before opposite-side
shifts. At \((4,-1)\) the upper endpoint of \(W\) is
\((d,3d)\), since the top includes \(z^d\). There is no
larger ordinary term in \(x,y\) from a lower primitive
weight that can replace this endpoint. Here is the full
argument for propagation. Follow weights \((-s,1)\)
in \(x,y\), from \(s=-1\) to \(s<3\), as long as
\(P,Q\) have the anchors \(u(12,36)\), including a first
tie. In these coordinates the \(P,W\) bracket is proportional
to \(2Q+\alpha P+\beta\). The value of \(W\) is at least
\(d(3-s)\) and
\[
               (24+d)(3-s)-(1-s)>36(3-s).
\]
Thus the tops commute. Before any tie the \(P\) top is a
monomial, so the \(W\) top must be at \((e,3e)\). This
gives \(e\ge d\), while its primitive weight gives \(e\le d\).
By continuity the value is still \(d(3-s)\) at the tie.
This proof repeats after each shift below, since the original
primitive tops persist and the bracket is preserved.

The flipped primitive direction \((-1,4)\) has normalized
start \((36,12)\). The mate \(X^{-3}B_0(X^4Y)\) has
\(\deg B_0=3\), from \(12B_0'-3(f'/f)B_0=\text{constant}\)
for \(f=(t-C_0)^9(t-C_1)^3\). Both roots force zeros, and
comparison at infinity gives the degree. Hence the mate
starts at \((9,3)\), with denominator four. The ordinary
and second-degree ratios are \(2:3\) in flipped coordinates.
The anchor is positive on the required interval and
[GGV Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
makes the \(P\) top at a tie an eighth power. The \(P,Q\)
tops commute as well, so a tie of either is simultaneous.

Commutation with \(W\) requires a further power divisible
by three, since \(24/\gcd(24,d)\) is six or three.
Thus the \(P\) top is a 24th power in the Laurent ring,
up to a scalar. Equivalently, writing the tops as monomials
in \(y\) times polynomials in \(xy^s\), all multiplicities
in the latter polynomial are divisible by 24. Its degree
is 24, so the only tie is a pure translation at an integral
slope. Remove it and continue, preserving the degree ratios.
There are only the shifts \(s=0,1,2\), collected in \(g_0\).
At slope three the weights are zero, giving polynomiality.
The correction to \(z\) is \(O(v^{-1})\) at infinity,
strictly below all the second and scalar faces, as required.

## Case I by a Laurent square root

**Proposition PlanarCubeFirstExclusion.**
Case I is impossible.

In the polynomial chart we have \(i+j\le12u,\ j\le3u,\ 3j-i\le u\).
Center the eightfold root at zero and scale to \(h=z^8(1+z)\)
in the top \(v\)-row. Use the
[centered Laurent identities](PLANAR_TOTAL_DEGREE_139.md#the-polynomial-case),
which require polynomiality in \(v\), top coefficients
\(h^2,h^3\) and bracket a nonzero multiple of \(v\).
Here \(h\) has a simple root, so the removal of the powers
of \(U^{1/2}\) and the uniqueness of \(f_0\) are unchanged.
The equation \(6f_0'-4(h'/h)f_0=\text{nonzero constant}\)
has a polynomial solution proportional to the second-face
mate, of degree six. Write it as \(z(1+z)G\) up to a scalar.
The four zeros of \(G\) are simple and disjoint from
\(z(1+z)\) by the differential equation.

For precision, in the notation of the cited calculation the
coefficient of \(v^{6-k}\) in \(U\) has order at least
\(16-3k\) and degree at most \(18+k\) in \(z\). Both bounds
survive the constant changes and target subtractions used
there. Multiplying by \(h^{2k-2}\) gives order at least
\(13k\) and degree at most \(19k\) in the scaled square.
The bounds pass to the centered monic square root
\[
           T=v^3+Av+B+C_1/v+D_1/v^2+\cdots .
\]
Thus \(K=h^{21}f_0\) has degree 195, and the same four
negative-coefficient identities give
\[
  2K=3C_1^2 D_1,\quad R=D_1/C_1,\quad R^3+AR+B=0,
  \qquad 3(3R^2+A)^2=4C_1-8\lambda h^{20}/C_1^2 .
\]
Here \(R\) is polynomial of degree at most 19 by the bounds
on \(A,B\). The order 169 of \(K\) and the lower bounds
52 and 65 force \(C_1\) to have order 52. Since \(C_1^3\)
divides \(K\), only \(1+z\) can be another factor and its
exponent is at most seven. But \(3\deg C_1\ge195-19\)
requires all seven. Divide the last identity by
\(z^{52}(1+z)^6\). It would make \(1+z+\nu z^4\) a
polynomial square. Its square root with constant one would
have linear coefficient \(1/2\) and quadratic coefficient
\(-1/8\), giving a nonzero cubic coefficient in the square.
This contradiction proves the proposition.

## Case II by recovery in the original source

**Proposition PlanarCubeSecondExclusion.**
Case II is impossible.

Here \(U,V\) are polynomial in \(z,v\) with
\(3j-i\le u,\ 4j-i\le3u\). The highest parts for \(3j-i\)
have the forms
\[
      zv\sum_{i=0}^3 a_i(z^3v)^i,\qquad
       v\sum_{i=0}^5 h_i(z^3v)^i.
\]
The two highest coefficients are nonzero by the common
endpoint with the \(4j-i\) face. Comparing the bracket at
\(v\) gives \(a_0h_0\ne0\). Normalize both to one, so
\(J_{z,v}(U,V)=v\). The remaining equations are
\[
           \sum_{i+j=k}(5i-2k+1)a_i h_j=0,\qquad 1\le k\le7 .
\]
The equation at eight vanishes identically. The first
five determine \(h_1,\ldots,h_5\), and the last two give
\[
  4a_1a_2a_3-3a_2^3+24a_3^2=0,\qquad 12a_1a_3=5a_2^2.
\]
Thus \(a_1\ne0\). Scale \(z,v\) and renormalize the
outputs so \(a_1=\sigma=1\). This is possible since the
multipliers for these coefficients are \(r^3s,r^4s\)
under \(z\mapsto rz,v\mapsto sv\). Then
\(a_2=8/25,\ a_3=16/375\). The highest parts for \(4j-i\)
are
\[
           a_3 z^{10}v^4(1+z^4v)^2,\qquad
           h_5 z^{15}v^6(1+z^4v)^3 .                          \tag{2}
\]

Here the original-source condition has a strong consequence.
Even after the scalings, for constants \(A_0 B_0 c\ne0\)
and a polynomial \(g_1\) of degree at most two,
\[
           x=v^3(A_0 z+B_0 v+\mu_0)+g_1(v),\qquad y=c/v .
\]
Set
\[
       z=1/w,\qquad
       v=d_0/w+d_1+d_2 w+d_3w^2+t w^3,\qquad d_0=-A_0/B_0 .
\]
Choose \(d_1,d_2,d_3\) so \(x\) has no negative powers
of \(w\). After fixing \(d_0\), the coefficients at
\(w^{-3},w^{-2},w^{-1}\) determine them successively,
each with multiplier \(B_0 d_0^3\). Then \(y\) too is
regular at zero over \(k(t)\). The original-source
polynomials are regular there. Since the chart outputs
are Laurent polynomials in \(w\) with polynomial coefficients
in \(t\), they must be polynomials in \(w,t\).

The two weight bounds now give \(w\)-degrees at most \(2,3\)
and total degrees at most \(6,9\), respectively.
Indeed \(z^i v^j\) becomes
\[
          w^{3j-i}(t+d_3/w+d_2/w^2+d_1/w^3+d_0/w^4)^j.
\]
The top \(w\)-coefficients are
\(A=t\sum a_i t^i,\ H=t\sum h_i t^i\). By (2) the
ordinary tops are \(a_3 t^4(w+t)^2,\ h_5 t^6(w+t)^3\).
The Jacobian in \(w,t\) is \(-wv\), hence equals
\(-tw^4\) plus a polynomial of degree at most three in
\(w\) alone.

Write the new pair as
\[
            Aw^2+Bw+D_0,\qquad Hw^3+Kw^2+Lw+M_0,
            \qquad D=D_0',\quad M=M_0',
\]
with coefficients in \(k[t]\). The coefficients of positive
powers of \(t\) must vanish in the following four polynomials,
ordered by decreasing \(w\)-degree.
\[
\begin{aligned}
 &2AK'+BH'-2A'K-3B'H,\\
 &2AL'+BK'-A'L-2B'K-3DH,\\
 &2AM+BL'-B'L-2DK,\\
 &BM-DL .
\end{aligned}
\]
The degrees of \(B,K,L,D,M\) are \(5,7,8,5,8\), with
leading coefficients \(2a_3,3h_5,3h_5,6a_3,9h_5\).
Subtract a multiple of the first polynomial output from
the second to kill \([t^4]K\) using \([t^4]A=a_3\).
This preserves the tops and bracket.

The [exact computation](verify_total_degree_149.py) row
reduces the first three systems before specialization,
retaining every compatibility condition. The successive
numbers of rows, unknowns and ranks are \((9,12,8)\),
\((10,13,9)\), \((11,8,8)\). The specified coefficient
of \(K\) is free. After setting it to zero the remaining
variables are the coefficients in degrees two through four
of \(B\) and one through four of \(D\). The compatibility
conditions and the fourth system give 15 nonzero equations
in these seven variables. Their reduced Gröbner basis over
\(\mathbb Q\) is \(\{1\}\). This finishes degree 144.

## Admission to the degree-147 systems

**Proposition PlanarDegree147F7F8.**
The two degree-147 rows of the direct recursion at \((6,15)\)
cannot occur.

The rows have ratios \((m,7)\) with \(m=2,3\) and rectangles
with vertices \(u(6,15)\) for \(u=m,7\). Their slope is \(1/3\).
With \(t=xy^3\) the primitive base is \(x h(t)\).
Scaling gives respectively
\[
  \mathrm{F7}:\quad h=(t-1)^4(t-c),\quad c\ne0,1,\qquad
  \mathrm{F8}:\quad h=(t-1)^5 .
\]
The scalar lemma gives \(3B'-2(f'/f)B=\text{nonzero constant}\)
for \(f=th(t)\), with \(\deg B=4\). For F7 substituting
\(B=t(t-1)(t-c)(t-b)\) up to scale gives \(2c^2-5c+5=0\),
as in [Niedbala Giraudin, Lemma 1.4](sources/niedbala-giraudin-2611.00896v1.pdf).
The scalar slopes at one are \(5/7,4/7\) respectively, so
no prior positive integral translations are possible.

For completeness we derive entry into that paper's
(S1)–(S3) directly from these data. In flipped axes the
primitive direction \((-1,3)\) has normalized start
\((15,6)\) and mate start \((10,4)\). With the given
degree ratios the power corollary gives exponents \(3u\)
on the opposite side up to slope \(5/2\) exclusive.
The base starts at \((5,2)\). The anchor stays positive,
and the tops commute since \((m+7)(15-6r)>1-r\).
Before \(5/2\) a genuine split requires \(2r\) integral.
The [rational primitive and residue tests](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side)
exclude a split before or at one. At \(3/2\) the required
pole order at a simple root would be \(1/4\). Thus a split
is possible only at two. Remove any pure shifts of slopes
zero and one, continuing to use \(x\) for the translated
variable. This preserves the primitive and scalar data
since the correction to \(t\) has order at least two in \(y\).
For this admission step Laurent translations are enough.

Put \(\tau=xy^2-v,\ v=1/y\). At slope two let
\(\alpha,\beta\) be the two roots of the quadratic base
in \(xy^2\), counting multiplicity, including the monomial
case. With a double root \(\alpha\), center at it. There
is no subsequent tie before \(5/2\), since even a half-integer
strictly between two and \(5/2\) is impossible. With two
simple roots center at each separately. The normalized anchor
divided by three becomes \((3,1)\). The same corollary gives
a linear base until three, with no intervening integral slope.
The positivity interval follows from the old anchor up to
two and the new one thereafter. Both degree ratios and the
primitive face survive each centering.

Thus a Laurent coefficient at \(v^{-j}\), \(j>0\), in the
polynomial variable \(\tau\) is divisible by
\(((\tau-\alpha)(\tau-\beta))^j\).
Indeed the weight at the final slope is nonpositive.
In the double-root case \(\tau-\alpha\) has vanishing order
\(1/2\) relative to \(v\), and in the simple-root case it
has order one at that root. In each substitution the leading
coefficient is a nonconstant affine function of the residual
variable, so terms of equal weight and different powers
cannot cancel. This gives membership in
\[
     k[v,Y_1,Y_2],\qquad Y_1=\tau-\alpha,\quad
                 Y_2=(\tau-\alpha)(\tau-\beta)/v .
\]

Write \(s=t-1-\alpha y,\ \delta=\alpha-\beta\). Then
\(Y_1=sv,\ Y_2=s(sv+\delta)\).
Using \(Y_1^2+\delta Y_1=vY_2\) gives the basis
\(v^iY_2^jY_1^\epsilon\) for \(i,j\ge0,\ \epsilon=0,1\).
Its leading term \(s^b v^a\) has
\((b,a)=(2j+\epsilon,i+j+\epsilon)\). The indices are
distinct and cover \(0\le b\le2a\). Further terms of each
basis element decrease both indices by the same positive
integer. The \(v\)-exponent satisfies \(a\le3u\), with
top coefficient proportional to
\(((s+1)h(s+1))^u\) by the primitive face. The scalar
faces require \(7a-5b\le u\) for F7 and \(7a-4b\le u\)
for F8. Indeed the correction \(\alpha y\) lies strictly
below the chosen scalar term, and the normalized remaining
weights are \(3-4(5/7)=3-5(4/7)=1/7\).
The Jacobian in \(s,v\) is a nonzero constant times \(v\).
These are precisely (S1)–(S3) in Section 5, with the
required F7 parameter. No successor assumption from
Standing Data 1.1 is needed in this derivation.

Use Lemma 5.1 and Proposition 5.2 of the cited paper.
For F8 the normalized leading equations give the cubic
\(162a^3-162a^2+45a-4=0\), and for F7 the parameter
\(H=1/(1-c)\) satisfies \(2H^2+H+2=0\). Constants and
allowed powers of the smaller output are removed as in
the lemma. The remaining layers give five free coefficients
besides \(\delta\) in each system. The exact certificates
express one as a polynomial combination of ten of the
sixteen compatibility conditions for F8 and eight of the
seventeen for F7, over the corresponding number fields.
They apply at every embedding. The checker replays both
certificates and the planted controls from the
[ancillary archive](sources/niedbala-giraudin-2611.00896v1.zip).

## Coverage and the degree-150 boundary

**Proposition PlanarDegree150FirstFaces.**
Beyond the two cube cases, the only initial rows through
degree 149 are the two just excluded. At 150 there are two
further possible normalized vertices, \((10,40),(15,35)\),
both of ratio \(2:3\).

Use [the same degree normalization](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree)
with coprime \(2\le m<n,\ 0<a<b,\ na\ge30\).
For \(144<n(a+b)\le149\) there are 208 states.
The recursion leaves the two rows at \((6,15)\), both
having zero multiplicity zero and the nonzero orbit
partitions \(4,1\) and \(5\), respectively. The 138
additional states at 150 give the two vertices stated.
This proves the proposition. The cube exclusions, F7 and
F8 exclusions and faithful flat descent now prove
PlanarTotalDegree149.

**Corollary PlanarDegree150SquareResidual.**
If a counterexample exists with maximum total degree at most
150, a normalized one has degrees \(100,150\), common partial
degrees \(20,30\), vertex \(u(10,40)\), and primitive base
at \((5,-1)\)
\[
      y^{-10}t^2(t-C)^6(t-D)^2,\qquad
                      t=xy^5,\quad CD(C-D)\ne0.
\]
At the sixfold orbit the next split is required at \(3/10\)
in the recursion weights, with one orbit of two triple roots.
Its required scalar slope in those weights is \(3/4\).

Indeed at \((15,35)\) the only option is \(2/5\) with
zero multiplicity zero and partition \(5,1,1\).
At \((10,40)\) all slope-zero splits have a root of
multiplicity 30. After centering it, the next option
is \(1/4\) with zero multiplicity two and partition \(6,1\).
For positive initial slopes at \((10,40)\) the options are
\(1/5\) with zero multiplicity zero and partition \(5,2,1\),
\(6,1,1\) or \(6,2\), and \(1/7\) with zero multiplicity
33 and partition \(1\).

In every case except \(6,2\) the primitive polynomial has
a simple root. Apply the full multiplicity gcd test,
including at zero, with \(N=5\). For the \((15,35)\)
case and the centered \((10,30)\) case the scalar fractions
\(h_0(5L-g)/(5r-1)\) are \(11/12,47/29\).
For the remaining three rejected entries they are
\(23/12,46/29,36/11\), the last using the root of
multiplicity nine at zero. No denominator divides \(2r\)
or \(3r\). For \(6,2\) the multiplicity gcd is two.
The recursion at \((16,5,6;1/5)\) then
\((23,10,3;3/10)\) gives the claimed further slopes.
This necessary shape is not a completion.

## Verification

Run `python3 verify_total_degree_149.py` here. It reuses the
[all-root recursion](verify_total_degree_134.py), checks
the degree-144 successors and degree transport arithmetic,
solves the leading and lower equations of case II, enumerates
the remaining initial states, checks the scalar cuts and
requires all 34 checks of the pinned F7/F8 script, including
both exact combination certificates. The 400-index search
inside the archive is not used to justify any unbounded
exclusion. The internal run used Python 3.12.3, SymPy
1.14.0, python-flint 0.9 and Singular 4.3.2. The geometry,
degree transport, coordinate changes and scope arguments
are written proofs. Review is internal only. The degree-150
exclusion and unrestricted planar inversion remain open here.
