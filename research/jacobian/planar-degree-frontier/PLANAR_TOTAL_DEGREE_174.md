# An eightfold root and plane inversion through total degree 174

**Theorem PlanarTotalDegree174.**
Let \(K\) be a characteristic-zero field. If \(P,Q\in K[x,y]\)
have nonzero constant Jacobian and maximum total degree at most
174, then \(K[P,Q]=K[x,y]\).

The only new row beyond [degree 170](PLANAR_TOTAL_DEGREE_170.md)
belongs to a family with an eightfold root. We exclude that
family by combining two constraints on **one** coefficient
of a Laurent square root. The Jacobian bounds its order above,
and regularity at the simple roots bounds it below. This
eliminates the choice of divisors in the
[earlier sextic calculation](PLANAR_TOTAL_DEGREE_139.md#the-polynomial-case).

## A local coefficient before centering

**Lemma PlanarSimpleRootLaurentOrder.**
Work over an algebraically closed characteristic-zero field.
Let \(U\in K[z,v]\) have leading term \(h(z)^2 v^{2m}\)
in \(v\), \(m\ge1\). Suppose \(r\) is a simple root of \(h\)
and there is a series \(\phi(w)\) with \(\phi(0)=r\) for which
\[
             U(\phi(w)+w^m t,1/w)
\]
is regular at \(w=0\) coefficientwise in \(t\).
Let \(L=\sqrt U\) with leading term \(h v^m\).
Then \([v^{-j}]L\) is regular at \(r\) for \(1\le j<m\).
For \(m\ge2\), the coefficient at \(X^{-1}\) in
\[
               h^{2m-1} L(z,X/h^2)
\]
has order at least \(2m+1\) at \(r\). This last bound
persists under any translation of \(X\) by an element of
\(K(z)\).

Indeed \(W=w^{2m}U(z,1/w)\) has
\(W(\phi)=O(w^{2m}), W_z(\phi)=O(w^m)\). The second
derivative in \(z\) is a unit at \((r,0)\), so the nearby
critical point differs by \(O(w^m)\). Its critical value
has order at least \(2m\). Subtracting that value gives
a square in the completed local ring by expansion at the
critical point and taking a unit square root. Thus the
root reducing to \(h\) in \(K(z)[[w]]\) has regular
coefficients through degree \(2m-1\), by comparison over
\(K((z-r))\). This is the [local argument for the octic](PLANAR_TOTAL_DEGREE_170.md#from-a-square-root-to-a-cubic-divisor).
Now \(L=w^{-m}\sqrt W\), the indicated scaled coefficient
is \(h^{2m+1}[v^{-1}]L\), and translation preserves the
coefficient at \(-1\) of any Laurent series at infinity.

## The family and its opposite chart

**Proposition PlanarEightfoldOpposite.**
Suppose a Keller pair has rectangular supports with upper
vertices \(u(a,3a-3)\), \(u=2,3\) respectively, and tops
for \((3,-1)\) proportional to the corresponding powers of
\[
      y^{-3} f(xy^3),\qquad f(t)=(t-C)^8 H(t-C),
      \quad H(0)=1,\quad \deg H=d=a-8\ge7
\]
with \(H\) squarefree. Assume the vertices are present.
Then \(d=7,10,13\), and for some polynomial \(g\) of degree
at most two,
\[
                 y=1/v,\qquad x=v^3(z+C)+g(v)
\]
gives polynomial outputs \(U,V\) with bracket \(\kappa v\),
\(\kappa\ne0\). Their monomials \(z^i v^j\) have
\(3j-i\le u\) respectively. After scaling, the leading
terms in \(v\) are the powers \(u\) of \(h v^3\) where
\(h=z^8 H\).

**Proof.**
The [scalar lemma with all multiplicities](PLANAR_TOTAL_DEGREE_143.md#the-two-cube-faces)
applies by the simple roots, including if \(C=0\).
The mate satisfies \(3B'-2(h'/h)B\) nonzero constant and
has degree \(2a/3\), since it vanishes simply at the roots
of \(h\). Write \(B\) proportional to \(zHG\) with
\(G(0)=1\). Then
\[
   3zHG'+(zH'-13H)G=-13,\qquad
                   \deg G=(13-d)/3 .                             \tag{1}
\]
The other zeros of \(B\) are simple by its differential
equation. This proves the restriction on \(d\).
At the eightfold root the scalar slope in \(t\) is
\((15-2)/(40-1)=1/3\) and the remaining weight is \(1/3\).
Any \(g\) as stated preserves these data since the change
to \(t\) is \(O(v^{-1})\) at infinity. This gives the
support and leading terms once polynomiality is known.

There must be a regular group at large \(y\) on a general
first level with final exponent at most three. In fact
the [trace](PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md#a-trace-bound)
of \(Q^2\) over the roots in \(x\) has its only possible
finite pole at zero by the monomial leading coefficient
in \(x\). The \(d\) simple roots give \(2d\) bounded values
by the [regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity)
since \(3>2\). The sixteen other sheets have the same
nonzero leading second moment as in the
[degree-162 calculation](PLANAR_TOTAL_DEGREE_164.md#the-two-positive-splits-at-degree-162).
Indeed the reductions of \(y^{2/3}(P-p_0), yQ\) are
\(\xi A(\xi^3),D(\xi^3)\) of degrees 16 and 24 with the
same scalar equation, the argument using only that equation
and the indicated powers. Thus the trace has a double pole.
At infinity all groups start with ratio at least
\((3a-3)/a>1\), so are regular. If every final exponent
exceeded three, the trace would be constant modulo \(y^{-3}\),
impossible.

Flip to \(X=y,Y=x\) and put \(k=a/3=5,6,7\).
The primitive direction \((-1,3)\) has normalized start
\((3a-3,a)\) and mate start in ratio \(2/3\) by (1).
The ordinary and \(Y\)-degree ratios are \(2:3\).
As in the [opposite-side calculation](PLANAR_TOTAL_DEGREE_170.md#traces-and-lines),
[GGV Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
gives powers \(3u\) up to a first split at slope \(r\)
before \(3-1/k\). The anchor \((3k-1,k)\) after division
by three keeps the required weights positive, and
\(15(3k-1-kr)>1-r\) gives simultaneous ties. Remove
any pure integral shifts, excluding one by the residue
obstruction. They preserve the degree ratios and primitive
face.

The [enumeration](verify_total_degree_174.py) uses the
rational primitive test. Before one a split would require
\(k(1-r)/(3k-1-kr)\ge2\), and after one some root of
multiplicity \(l\) must give \(l(r-1)/(3k-1-kr)\) a
positive integer. Nonzero orbits have size the denominator
of \(r\). The surviving slopes are \(r=3-1/j\),
\(1\le j<k\). Every root has multiplicity \(l\le k-j\).
Its new ratio is
\[
                  r+(3k-1-kr)/l=3-1/j+(k-j)/(jl)\ge3 .
\]
By the regular group lemma ratios do not decrease, and
a genuine further split strictly increases the ratio.
Thus equality must occur at some root and along a
continuation with no further split before three.
In particular the two options at \(k=5,r=5/2\) with
simple zero and no multiplicity three fail. This use of
the trace is essential when the zero group alone gives
a ratio strictly above three.

An equality root can be centered in the integral lattice.
For \(j=1\) this is immediate. Otherwise a nonzero such
root would use \(j(k-j)\) of the \(k\) available degrees,
possible only at \(j=k-1\) for \(k\ge5\). Then all
roots are simple, including zero. We verify the choice
of **zero** in this last case. Its anchor after the
division is \((3,1)\). The same power corollary applies
while that anchor has positive weight, using the previous
anchor through the first split. A linear base allows no
tie strictly between \(3-1/(k-1)\) and three, since it
would require an integral slope. Thus zero does give
a continuation to three. In all other cases we use an
equality root on the path guaranteed by the trace.
After centering, any pure shift has integral slope by
adjacent powers. At three the weight is zero. Without
a first split the weight already reaches zero at
\(3-1/k\). In either case it is nonpositive at three,
which proves polynomiality after the stated substitution.
The bracket follows by differentiation.

## The square condition

**Theorem PlanarEightfoldExclusion.**
No Keller pair satisfies the hypotheses of the preceding
proposition. In particular this excludes the prescribed
shapes at degrees \((114,171),(138,207),(162,243)\).

In the new chart apply the [centered sextic calculation](PLANAR_TOTAL_DEGREE_139.md#the-polynomial-case).
[GGHV Theorem 5.1](https://arxiv.org/pdf/2204.14178v1)
treats a different endpoint with leading coefficient
involving \(z^8(z+1)\). We use the Laurent method, giving
the inputs and the order argument for our endpoints here.

Put \(L=\sqrt U\) with leading term \(h v^3\). In
\(V-L^3\) the highest degree \(j>-4\) would require a
coefficient proportional to \(h^{j/3}\). This follows
by commutation in degree \(5+j>1\), and a simple root
forces \(3\mid j\). Subtract a multiple of \(U\) and a
constant from \(V\), and translate \(U\) by a constant
to absorb the \(L\) term. Thus
\[
 V=L^3+\lambda/L+F v^{-4}+O(v^{-5}),\qquad h^2 F=c zHG
\]
for \(c\ne0\). The second assertion follows by taking
the coefficient of \(v\) in the bracket, which gives
\(6(h^2F)'-4(h'/h)h^2F\) nonzero constant, and using
(1) and uniqueness. These operations preserve the
support inequalities and the bounded simple-root charts.

Translate \(X\) to remove the quadratic term of
\(h^5 L(z,X/h^2)\), obtaining
\[
 T=X^3+A X+B+C_1/X+D_1/X^2+\cdots .
\]
Its coefficients are polynomial in \(z\), with
\([X^{3-i}]T\) of order at least \(13i\) at zero.
Indeed the coefficient in the square before centering
at \(X^{6-i}\) comes from \([v^{6-i}]U\), of order at
least \(16-3i\) by the scalar bound, multiplied by
\(h^{2i-2}\). For \(i=0\) the result is one. The
bounds persist by monic square-root recursion and translation.

As in the cited calculation, the negative coefficients
through degree \(-4\) of
\[
              T^3+\lambda h^{20}/T+K X^{-4},
              \qquad K=c z^{169}H^{22}G
\]
vanish since \(V\) is polynomial. The resulting identities,
using polynomiality of \(T^2\), are
\[
 2K=3C_1^2 D_1,\qquad R=D_1/C_1,\qquad R^3+AR+B=0,
 \qquad 3(3R^2+A)^2=4C_1-8\lambda h^{20}/C_1^2.                    \tag{2}
\]
They use only the displayed expansions, with \(K=h^{21}(h^2F)\).
In particular \(R\) is polynomial, so \(C_1^3\mid K\).
The orders at zero of \(C_1,D_1\) are at least 52 and
65, hence exact since \(2\cdot52+65=169\).

At each root of \(H\) the order of \(C_1\) is at most
seven by (2). The local coefficient lemma makes it at
least seven as well. Indeed each such root is simple in
the primitive base and has a regular chart with width
\(v^{-3}\) by the simple-root argument, including any
earlier integral translations. The shift \(g(v)/v^3\)
just changes the center in that lemma. Its conclusion
applies with \(m=3\) to the translated square root.
Since the remaining factor \(G\) in \(K\) is squarefree,
\[
                     C_1=c_1 z^{52} H^7,\qquad c_1\ne0 .
\]
Dividing the last identity in (2) by the square
\(z^{52} H^6\) and scaling gives a necessary polynomial
square \(H+\nu z^4\), since a rational square root of
a polynomial is polynomial.

The odd degrees seven and thirteen are impossible.
For degree ten, scale \(z\) to set \(G=1+z\) in (1).
The coefficients of \(H\) are determined through degree
ten by the multipliers \(i-13\) in ascending order.
Compute the square root with constant term one through
degree five and call this polynomial \(S\). The coefficients
in degrees six and seven of \(H+\nu z^4-S^2\) must vanish.
Their primitive parts are
\[
            -853079040\nu+894807979,\qquad
             176242176\nu-227644157 .
\]
They have no common zero. This proves the theorem.

## Census through degree 174

**Proposition PlanarDegree171Row.**
A counterexample of maximum degree at most 174 would
normalize to the specified eightfold-root shape at 171.

Use [degree 170](PLANAR_TOTAL_DEGREE_170.md) and the
[direct normalization and recursion](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree)
with \(2\le m<n\) coprime, \(0<a<b,\ na\ge30\).
For \(n(a+b)=171,172,173,174\) there are respectively
135, 55, 0 and 83 new states. Only \((m,n,a,b)=(2,3,15,42)\)
survives. At slope \(1/3\) the zero multiplicity in the
recursion is zero, so \(f(t)\) has a simple zero at zero.
The five nonzero orbit partitions are
\[
             (6,1^8),\ (6,6,1,1),\ (8,1^6),\ (8,6),\ (9,1^5).
\]
The scalar fractions \(13/29,13/44\) exclude multiplicities
six and nine. The remaining partition is exactly the case
\(d=7\) of the family theorem. This proves the proposition
and the inversion bound by faithful flat descent.

## Verification

Run the following command at the repository root.

```bash
.venv/bin/python research/jacobian/planar-degree-frontier/verify_total_degree_174.py
```
The checker imports the [recursion](verify_total_degree_134.py)
and [opposite split test](verify_total_degree_139.py).
It verifies the new census, split lists and square
calculation. The Laurent identities and trace inputs
are used from the linked proofs. This is an internal
proof. For arbitrary shapes the lower bound on the maximum
component degree of a counterexample is 175.
