# An elevenfold face and a reciprocal quadratic and cubic

**Theorem PlanarDegree185TwoRows.**
A noninvertible plane Keller pair in characteristic zero
of maximum total degree at most 185 would have a minimal
representative over \(\mathbb C\) of maximum degree 180
in row A or I of the
[degree-180 census](PLANAR_TOTAL_DEGREE_180.md#census-with-earlier-faces-retained).
Thus the remaining normalized vertices are \((10,50)\)
with quotients \(2,3\) and \((12,33)\) with quotients \(3,4\).
The three second-face partitions in A still have to be
considered. This reduction leaves inversion through 179
as the unconditional bound.

We exclude row F. A trace moment first prevents splitting
on the opposite side. We classify its possible leading
pairs by a degree-22 Davenport–Zannier passport. A second
coordinate change then keeps both outputs polynomial and
reduces their degrees in one variable to two and three.
Their new Jacobian is prescribed and nonconstant.

## Five classes and a second moment

**Lemma PlanarElevenfoldMoment.**
Let \(p=\xi A(\xi^3),\ q=B(\xi^3)\) have degrees \(22,33\)
over \(\mathbb C\), with \(2pq'-3p'q\) constant and nonzero.
There are five classes under independent nonzero output
scalings and a common nonzero argument scaling. For all of them
\[
                        \sum_{p(\gamma)=0}q(\gamma)^2\ne0 .
\]

**The upper bound.** Both polynomials are squarefree and
coprime. Normalize \(A(0)=B(0)=1\). With \(t=\xi^3\)
the bracket identity becomes
\[
              (A+3tA')B-2tAB'=1.                              \tag{1}
\]
The polynomials \(B^2,tA^3\) have degree 22. In fact
\[
             \left(\frac{B^2}{tA^3}\right)'=-\frac{B}{t^2A^4}.
\]
This derivative has order 19 at infinity as a rational
function. Thus the quotient differs from its nonzero limit
\(\lambda\) by a term of exact order 18, and
\(\deg(B^2-\lambda tA^3)=4\).
The passport is \((2^{11},3^7 1)\), with gcd one and
\(11+8\le23\). The difference attains \(23-11-8=4\).

Apply [Pakovich and Zvonkin, Assumption 1.1 and Proposition 1.4](../../foundations/extended-geometry/sources/pakovich-zvonkin-1509.07973v2.pdf).
The unique simple root on the second side fixes the origin.
Common scaling is fixed by the first value at zero.
Taking factors with constant coefficient one recovers
\(A,B\). Thus equivalence of the two-polynomial data
amounts precisely to scaling \(t\), which lifts to scaling
\(\xi\).

A weighted plane tree here has 18 edges, four of weight
two since the weight sum is 22 and no edge weighs more than
two. Each such edge attaches a white leaf of degree two
to a distinct black vertex of degree three. Delete these
leaves and suppress each remaining bivalent white vertex.
This leaves three trivalent vertices and five leaves, one
distinguished by the original black degree one. The deleted
leaves are recovered uniquely at the four undistinguished
leaves. The three internal vertices form a path. Starting
at the middle vertex's unique leaf, cyclic order distinguishes
the two ends of the path. At each end the incoming edge
orders its two leaves. Hence there are five choices for
the distinguished leaf with the orientation retained.

**Attaining the bound.** Write \(A=\sum a_i t^i,\ B=\sum b_j t^j\).
Use \(a_1=1\) only to construct examples. In addition to
\(a_0=b_0=1\) impose the seventeen equations
\[
        \sum_{i+j=k}(3i-2j+1)a_i b_j=0,\qquad 1\le k\le17 ,
\]
where \(i\le7,\ j\le11\). At 18 the coefficient is identically
zero. These equations are exactly (1). The unknowns are
\(a_2,\ldots,a_7,b_1,\ldots,b_{11}\).
The [finite calculation](verify_elevenfold_reciprocal.py)
gives five points modulo \(1000003\), over the quadratic
extension with \(h^2-77961h-173623=0\). It supplies the six
free coefficients of \(A\) and solves the first eleven
equations successively for \(b_j\), with divisors \(2j-1\).
It checks the full system, nonzero leading coefficients and
the invertible seventeen by seventeen Jacobian at each point.

For the normalized moment
\[
       M=1+3\,\operatorname{Tr}_{k[t]/(A)}(B^2)
\]
the results are as follows. Here \(k\) is the field of
the coefficients at that point.

| \(a_7\) | \(M\) |
|---|---|
| \(-87861\) | \(-407505\) |
| \(-226205\) | \(-444997\) |
| \(262338\) | \(-221663\) |
| \(59255h+434805\) | \(-495055h-257445\) |
| \(-59255h\) | \(495055h-124515\) |

Indeed the contribution from zero is one and each root of
\(A\) has three preimages. The checker squares the matrix
of multiplication by \(B\) for the trace. Only powers of
the unit \(a_7\) occur as denominators in monomial reduction.

Lift each point in the complete ring obtained by adjoining
a root of the displayed monic quadratic to the \(1000003\)-adic
integers. At each digit the invertible Jacobian solves for
the correction, since quadratic terms vanish modulo the next
power of the prime. Completeness gives solutions, all with
nonzero moments. Embed the field generated over \(\mathbb Q\)
by their finitely many coefficients into \(\mathbb C\).
The five \(a_7\)'s stay distinct and the gauge \(a_1=1\)
fixes the argument scaling. These classes exhaust the upper
bound, including any possible exceptional gauge. Vanishing
of the moment is invariant under the allowed scalings.
This proves the lemma.

## A quadratic and a cubic

**Lemma PlanarReciprocalQuadraticCubic.**
Over a field of characteristic zero let
\[
 U=a(w)r^2+b(w)r+c(w),\qquad V=d(w)r^3+e(w)r^2+f(w)r+g(w)
\]
have polynomial coefficients. Assume \(a(0)=d(0)=0\),
\(a'(0)\ne0,\ \deg a=D\ge2,\ \deg b\le D-2,\ \deg d>D-1\).
Suppose their Jacobian in order \(r,w\) is
\[
             \kappa w r^4 + L r^3 + L_2 r^2+L_1 r+L_0
\]
with constant coefficients and \(\kappa L_0\ne0\).
If \(b(0)=L a'(0)/\kappa\), these conditions are inconsistent.

**Proof.**
The first two rows give
\[
 2ad'-3a'd=\kappa w,\qquad
 2ae'+bd'-2a'e-3b'd=L .
\]
For \(S=2ae-3db\) this implies
\[
              a'S-\tfrac a2(S'-L)=\kappa w b.                  \tag{2}
\]
The right side has degree at most \(D-1\). If \(\deg S>1\),
the coefficient at degree \(D+\deg S-1\) forces
\(\deg S=2D\). Subtract a multiple of \(a^2\) to remove
that term without changing (2). The same comparison now
gives degree at most one. Since \(S(0)=0\), we have
\(S=\lambda a^2+tw\). Comparing degree \(D\) in (2) gives
\((2D-1)t=-L\). Comparing the linear coefficient instead
gives \(\kappa b(0)=a'(0)(t+L)/2\), so \(t=L\).
It follows that \(L=t=0,\ b=0,\ e=\lambda a/2\).

Replace \(V\) by \(V-\lambda U/2\) to remove \(e\).
The constant coefficient gives \(-c'f=L_0\), so
\(c'\) and \(f\) are nonzero constants. At \(r^2\) we get
\(-a'f-3dc'=L_2\), impossible by the degrees.

## The chart at the elevenfold root

**Proposition PlanarDegree180ElevenfoldExclusion.**
There is no complex plane Keller pair \(P,Q\) with supports
in the rectangles with upper vertices \(u(15,45)\) present,
\(u=2,3\) respectively, and \((4,-1)\)-tops proportional to
\[
           (y^{-15}t^4(t-C)^{11})^u,\qquad t=xy^4,\ C\ne0 .
\]

**Forcing a polynomial chart.**
Put \(v=1/y\). At \(C\) the
[scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
applies with \(\gcd(4,15)=1,\ L=15,\ g=3,\ 15/11<3\).
The scalar slope is \((75-3)/(55-1)=4/3\), with
\(15-11(4/3)=1/3\). A preceding integral shift can only
have slope one. Thus at
\[
                  t=C+\beta/v+v^{-4/3}\xi
\]
the leading outputs are \(v^{2/3}p(\xi),v q(\xi)\).
The integral lattice before the last substitution gives
\(p=\xi A(\xi^3),\ q=B(\xi^3)\) of degrees 22 and 33,
and the bracket gives the nonzero constant Wronskian
of the moment lemma.

Trace \(Q^2\) over the roots in \(x\) on a general level
\(P=T\), as a rational function of \(y\). Its only possible
finite pole is zero, since the \(x^{30}\) coefficient
is proportional to \(y^{90}\) by the rectangle and the
primitive top. At zero the 22 simple roots of \(p\) lift.
The remaining eight roots have bounded \(Q\) by the
[regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity)
at \(t=0\), since \(15/4>3\). Hence the coefficient of
\(v^2\) is the nonzero second moment. There is an exact
double pole.

At large \(y\), the two highest coefficients in \(y\)
are proportional to powers \(2,3\) of a degree-15
polynomial in \(x\), by the leading bracket and the
rectangle. Every root of multiplicity \(l\) starts a
regular group with ratio \(45/l\ge3\). A genuine split,
including distinct roots at this first step, raises
**every** final ratio above three, since earlier pure
translations preserve the initial ratio. The trace
would then be constant up to terms of order strictly
greater than two in \(v\), by the regular group lemma.
A rational function bounded at infinity with its only
pole a double pole at zero cannot do this. Thus there
are only integral translations of orders zero, one and
two before the endpoint three. For some \(g_0\) with
\(\deg g_0\le2\) we obtain the chart
\[
                y=1/v,\qquad x=v^3(z+Cv+\beta)+g_0(v).
                                                                    \tag{3}
\]
Both outputs are polynomials in \(z,v\). Indeed they
are Laurent in \(v\) and bounded for a free residual
variable at the endpoint, which remains free after
the translation by \(Cv+\beta\).

Write the outputs as \(U,V\). Their \(z,v\) Jacobian is
a nonzero constant times \(v\). In (3) the scalar
variable is \(\xi=v^{1/3}z+O(v^{-2/3})\). Thus every
monomial \(z^i v^j\) satisfies \(3j-i\le u\), with
equality parts
\[
                     zv A(z^3 v),\qquad v B(z^3 v).
\]
Here \(A,B\) have their original scalings.

**The reciprocal variable.**
Set \(r=1/z,\ w=z^3v+\ell(z)\) with
\(\ell(z)=\sum_{j=1}^4\ell_j z^j\).
Choose \(\ell\) so \(x\) stays bounded at \(r=0\)
for arbitrary fixed \(w\). To see this, write \(v=zH\).
Then \(r^4 x=H^3(1+CH+\beta r)+r^4 g_0(H/r)\).
At \(r=0\) the root \(H=-1/C\) is simple. Solve
successively through degree three in \(r\) there and
take \(-r^4\ell(1/r)\) equal to that truncation.
In particular \(\ell_4=1/C\ne0\).
Adding \(r^4 w\) to \(H\) leaves \(x\) bounded, and
\(y=r/H\) tends to zero. Since the original outputs
are polynomial in \(x,y\), the Laurent expressions in
\(r\) with coefficients in \(\mathbb C[w]\) have no
negative powers.

The upper bound \(3j-i\le u\) gives degrees two and
three in \(r\) after \(v=r^3(w-\ell(1/r))\).
In the notation of the quadratic and cubic lemma
the leading coefficients are \(a=w A(w),\ d=w B(w)\)
of degrees eight and twelve. Their new Jacobian is
\[
                   \kappa r^4(w-\ell(1/r))
\]
for a nonzero constant \(\kappa\), because the Jacobian
of \(z,v\) in \(r,w\) is \(-r\).
Thus \(L=-\kappa\ell_1,\ L_0=-\kappa\ell_4\ne0\).
Before translating by \(\ell\), every term of \(r\)-degree
one in \(U\) has a factor \(w\), since \(3j-i=1\)
requires \(j\ge1\). Translation of the quadratic term
therefore gives \(b(0)=-\ell_1 a'(0)\), as required.

**The missing degree bound.**
In the original variables every monomial \(x^i y^j\)
satisfies \(i-2j\le 2u\). Indeed immediately above
slope \(1/4\) for weights \((1,-s)\) the upper monomial
comes from \(t^4\), giving the anchor \((4,1)\) before
taking powers. At a first tie below two the strict
inequality \(5(4-s)>1-s\) gives commuting tops.
The common base has degree one in \(x^s y\).
An adjacent term forces integral \(s\), leaving only
one, impossible by the
[slope-one residue](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side).
This proves the claimed support bound, allowing a tie
at two.

Now set \(w=\eta r^{-1/2}\) with free \(\eta\).
The construction of \(H\) gives \(x=O(r^{-1/2})\)
and \(y=O(r)\), so \(U=O(r^{-2})\). Different powers
of \(w\) are distinguished by powers of \(\eta\).
Thus a term \(r w^j\) has \(1-j/2\ge-2\), giving
\(\deg b\le6\). The quadratic and cubic lemma applies
and contradicts (3). This proves the proposition.
Together with the
[three-row reduction](PLANAR_TOTAL_DEGREE_180.md)
it proves the theorem.

## Verification

Run **python3 verify_elevenfold_reciprocal.py** in this
directory with SymPy. The five input tuples, prime and
quadratic polynomial are in the checker. The output is
the table above with the generator denoted by \(x\).
The tree bound, lifting, chart construction and polynomial
obstruction are written arguments. The proof and arithmetic
have internal review only.
