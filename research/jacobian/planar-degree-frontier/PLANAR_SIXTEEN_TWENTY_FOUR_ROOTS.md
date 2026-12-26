# The leading roots of a planar pair of partial degrees (16,24)

**Theorem PlanarSixteenTwentyFourRoots.**
Let \(P,Q\) be a noninvertible planar Keller pair over a field
of characteristic zero with \(x\)-degrees \(16,24\). Normalize the
leading coefficients to \(h(y)^2,h(y)^3\) with \(h\) monic. Then
\[
                  h=A^{28},\qquad A\ \text{squarefree},
                  \qquad r=\deg A\ \text{positive and even}.
\]
In particular the degree in \(y\) of the leading coefficient of \(Q\)
is a positive multiple of \(168\). At **every** geometric root of \(A\)
the scalar edge has the five-class leading system of the
[degree-28 calculation](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#the-five-covers-and-the-laurent-bands).
The configurations of \(A\) have a three-point covering constraint
and the geometric degree of the Keller map is \(21r\).

**Corollary PlanarPartialTwentyFourLeadingCutoff.**
A planar Keller pair of common partial degree at most \(24\)
in one source variable is invertible if every component of degree
\(24\) in that variable has leading coefficient of degree less than
\(168\) in the other variable. The corresponding statement holds
for generation by a rank-one Weyl pair with nonzero scalar
commutator, using differential order and leading-coefficient degree.

The proof uses a local polynomial Jacobian identity, a two-moment
version of [Niedbala Giraudin's residue argument](sources/niedbala-giraudin-f2-2611.00685v1.pdf)
and both sides of the Newton polygon. The single-root case of
multiplicity \(28\) enters the two excluded polynomial systems
directly. We do not assume that the total-degree census is complete.
The [two-root comparison](PLANAR_TWO_ROOT_LAURENT_MATCHING.md)
also excludes \(y^{28}(y-1)^{28}\) up to affine normalization,
raising the leading-coefficient cutoff to \(336\).

## Standard corners

Work over an algebraic closure, using faithful flatness for descent.
We use \(x\) for the capped variable throughout the proof.
As in the [cap-23 proof](PLANAR_PARTIAL_DEGREE_TWENTY_THREE.md#partial-degree-twenty-four-and-the-transfers),
a triangular source change preserves the two leading rows and gives
total degrees \(2(8+d),3(8+d)\), \(d=\deg h\ge28\). The
[axial equation](PARTIAL_DEGREE_SLICES_AND_HESSIAN_TRANSFER.md#one-translation-for-the-two-leading-coefficients)
provides a polynomial \(B_0\) with
\[
 B_0'-\frac{h'}{8h}B_0=1
\]
and a root of \(h\) of multiplicity \(\mu>8\). Translate **any**
such root to zero. This is a standard pair in the sense of
[Guccione, Guccione and Valqui (GGV), Definition 4.3](https://arxiv.org/pdf/1401.1784v3).
The normalized right edge runs from \((8,\mu)\) to \((8,d)\).

Use the [small-gcd corner argument](SMALL_PARTIAL_GCD_STANDARD_CORNERS.md#planar-pairs)
with \(u=8\). For the primitive corner \((i,j)\) the mate denominator
\(q_0\) divides \(i\), exceeds two and divides eight if \(i<8\).
Thus \(4\le i\le8\) leaves only \(4,8\).
For \(i=4\), GGV Theorem 7.11 and Proposition 6.4 give
\((4,12)\), other endpoint \((1,0)\), direction \((4,-1)\).
For \(i=8\) we have \(j=\mu\), \(12<j\le56\) and
\(\gcd(8,j)>2\). The following table includes all choices with
an admissible other endpoint. To reproduce it, take the multiples
of four from 16 to 56 and \(f_1=2,3,5,6,7\). Require \(f_2=jf_1/8\)
integral. Divide \((f_2-1,1-f_1)\) by its positive gcd to obtain
\((\rho,\sigma)\), require \(\rho\le8\), then solve
\(\rho i'+\sigma j'=8\rho+\sigma j\) for \(0\le j'<i'<8\).

| \(j\) | Mate | Direction | Other endpoint | \(q_0\) |
|---:|---|---|---|---:|
| 16 | \((2,4)\) | \((3,-1)\) | \((3,1)\) | 4 |
| 16 | \((3,6)\) | \((5,-2)\) | \((2,1)\) | 8 |
| 20 | \((2,5)\) | \((4,-1)\) | \((3,0)\) | 4 |
| 24 | \((3,9)\) | \((4,-1)\) | \((2,0)\) | 8 |
| 28 | \((6,21)\) | \((4,-1)\) | \((1,0)\) | 4 |
| 56 | \((7,49)\) | \((8,-1)\) | \((1,0)\) | 8 |

When \(q_0=8\), GGV Corollary 7.10 forces \(d=j\) with only one
root. This eliminates the rows with \(q_0=8,\ j<28\).

## A polynomial identity local to the primitive edge

Set \(t=xy^\rho\). In the remaining directions \((\rho,-1)\)
the initial forms are, after scaling, \(R^2,R^3\), where
\[
 R=y^{-L} f(t),\qquad f=t^k H(t),\qquad
 H(0)\ne0,\quad \deg f=i,\quad L=\rho i-j .
\]
This follows from the zero highest bracket and the two endpoints.
Here \(k=i'\), and \(\gcd(k,i)=1\) in every row, including
\((4,12)\). The construction below needs no bound on the rest of the
Newton polygon. In particular it works when \(i\) is smaller than
the full partial-degree gcd.

Start with \(W=Q^2-P^3\). Its weight is below \(6L\). As long as
its weight \(w\) exceeds \(L+\rho-1\), its top must commute with
\(R\). Indeed, \(J(P,W)=J(P,Q)\partial_Q W\) has weight \(3L\)
with leading term \(2J(P,Q)R^3\), a fact preserved by the
subtractions below. Writing the top as \(y^{-w}U(t)\), commutation
means \(L f U'=w f'U\). Thus \(kw/L\) and \(iw/L\) are integers
by the orders at zero and infinity, so \(w/L\) is an integer.
It lies in \(\{2,3,4,5\}\), and \(U\) is proportional to \(f^{w/L}\).
Subtract the corresponding multiple of \(P,Q,P^2,PQ\), respectively.
The derivative of the subtraction in the abstract variable \(Q\)
has weight at most \(2L\). The process terminates, and a weight
below \(L+\rho-1\) cannot give the required Jacobian.

Write the resulting top as \(y^{-(L+\rho-1)}w(t)\). Since
\(J(t,y)=y^\rho\), the bracket identity gives
\[
 L f w'-(L+\rho-1)f'w=C f^2,\qquad C\ne0 .
\]
At a root of \(f\) of multiplicity \(l\), order \(v\le l\) in \(w\)
has nonzero multiplier \(Lv-(L+\rho-1)l\) and gives order below
\(2l\). Order above \(l+1\) gives order above \(2l\). Thus \(B=w/f\)
is polynomial, with a simple zero at each root of \(f\), and
\[
                 L B'-(\rho-1)(f'/f)B=C .
\]
Since \(B\) has at least two zeros, comparison at infinity gives
\(\deg B=i(\rho-1)/L\).

## The first scalar edge

Choose a nonzero root of \(f\) of multiplicity \(m\) with
\(L/m<\rho-1\). In \(t=c+\tau\) give \(\tau\) order \(s\)
and \(y\) order one, using **pole** weight, the negative of order.
Initially the leading powers in \(\tau\) are \(2m,3m,m+1\)
for \(P,Q,W\). Until the first tie for either output the
corresponding weights are \(2D,3D,\omega_0\), where
\[
              D=L-ms,\qquad \omega_0=L+\rho-1-(m+1)s .
\]
The third is a lower bound for the weight of \(W\). A tie must
occur before \(s=L/m\), since a bracket has weight at most the sum
of the weights minus \(\rho-1-s\). At any tie the corresponding
coefficient polynomials in \(\xi=\tau/y^s\) have degrees \(2m,3m\).
The top of \(W\) has degree at most \(m+1\) in \(\xi\), since higher
powers lose weight faster than its retained term.

If \(5D>\rho-1-s\), the tops commute and their coefficients
are proportional to \(g^2,g^3\) for a polynomial \(g\) of degree \(m\).
A weight \(\omega>\omega_0\) for \(W\) would force commutation
with \(P\), since \(2D+\omega_0-(\rho-1-s)=3D\). It would imply
\[
             \omega\le D(m+1)/m<\omega_0
\]
by degree comparison, the strict difference being \(\rho-1-L/m\).
At weight \(\omega_0\) the coefficient \(V\) of \(W\) satisfies
\(V'-(\omega_0/D)(g'/g)V=C_1g\) for \(C_1\ne0\).
The same order comparison gives order at least \(l+1\) at each
root of \(g\) of multiplicity \(l\). Hence \(g\) has only one root.
It is nonzero because there was a tie. The adjacent binomial powers
imply \(s\) integral. Translating \(\tau\) by this root times \(y^s\)
preserves all three leading powers and raises the next slope.
Only finitely many such integers lie below \(L/m\).

Consequently a scalar tie occurs, with
\[
              s=\frac{5L-\rho+1}{5m-1},\qquad
              2p q'-3p'q\in K^\times,
\]
where \(p,q\) are the coefficient polynomials. Indeed the bracket
coefficient is \(D(2p q'-3p'q)\). The denominator of \(s\) must
divide \(2m\) or \(3m\), since otherwise both \(p,q\) vanish at
zero. Here are the tests, taking \(m\) maximal among nonzero roots.
The bounds on \(m\) use \(\deg H=i-k\) and the at most
\(\deg B-1\) distinct nonzero roots.

| Corner | \(L,k,\deg B\) | \(m\) in order | Denominators in order |
|---|---|---|---|
| \((4,12)\) | \(4,1,3\) | 2, 3 | 9, 14 |
| \((8,16)\) | \(8,3,2\) | 5 | 12 |
| \((8,20)\) | \(12,3,2\) | 5 | 8 |
| \((8,28)\) | \(4,1,6\) | 2 to 7 | 9, 14, 19, 24, 29, 2 |
| \((8,56)\) | \(8,1,7\) | 2 to 7 | 3, 14, 19, 8, 29, 34 |

All entries satisfy the required strict inequality \(L/m<\rho-1\).
Thus only \((8,28)\) with \(m=7\) and \((8,56)\) with \(m=2\)
survive. In the first case \(f\) is proportional to \(t(t-c)^7\)
and \(s=1/2\), with no intermediate shift. The exponents in \(p,q\)
are respectively even and odd. These are precisely the scalar
polynomials of degrees \(14,21\) in the five-class calculation,
up to scaling of the variable and outputs. In the second case
every multiple root has multiplicity two, and each has \(s=11/3\).

## A test on the other side

We give details for directions of weight \((1,-s)\) in variables
\(X,Y\), with \(X\) allowed Laurent powers. Suppose the top of
one member is \(X^{bL}f(t)^b\), \(t=X^s Y\), with \(L>0\),
\(s\) rational. The necessary equation is
\[
             B'-\lambda(f'/f)B=1,\quad
             \lambda=(1-s)/L,\qquad B\in K(t).
\]
Indeed, at fixed \(t\), formally invert the first member \(P\)
at \(X=\infty\), using \(U=P^{1/(bL)}\) with leading term
\(X f^{1/L}\). This takes place in Laurent series with fractional
exponents over a finite algebraic extension of \(K(t)\), by
successive binomial expansion and reversion. Then
\[
          \partial_t Q|_P=\frac{J(P,Q) X^{-s}}{\partial_X P|_t}.
\]
The coefficient of \(U^{1-s-bL}\) is a nonzero constant times
\(f^{-\lambda}\). Hence \(f^{-\lambda}\) has an algebraic
primitive \(V\). Taking the normalized trace of \(V f^\lambda\)
down to \(K(t)\) gives the displayed solution, since differentiation
extends uniquely and commutes with trace.

At a root of multiplicity \(l\) a pole requires \(\lambda l\)
to be a negative integer, and there are no other finite poles.
If \(\lambda\ne0\) and there are no poles, the polynomial \(B\)
vanishes at each root. With two or more roots this forces
\(\deg B=\lambda\deg f\ge2\) by comparison at infinity.
For \(s=1\) in polynomial coordinates we use the elementary
slope-one obstruction of
[GGV, Corollary 1.6](https://arxiv.org/pdf/1605.09430v2).
Indeed \(J(P,Q)Y\,dX-Q\,dP\) is a closed polynomial form,
hence exact. An edge at \(s=1\) would give a branch of a
generic \(P\)-fibre with \(Y\sim c/X,\ c\ne0\) by the Newton
polygon, impossible by its residue. We only use this when the
edge has positive weight.

First this rules out multiplicity four in \(h\). Translate
that root to zero, with \(X=x,Y=y\). The leading monomials
for small positive \(s\) have normalized exponent \((8,4)\).
A first tie must occur before \(s=2\), since at least one of
\(P(X,0),Q(X,0)\) is nonconstant by the Keller condition.
At that tie the weight sum \(5(8-4s)>1-s\) forces commuting
tops, hence powers \(2,3\) of a common form with \(L=8-4s\)
and \(\deg f=4\). It has at least two roots unless it is
a shifted fourth power, which would require integral \(s\).
For \(s<1\), \(0<4\lambda<1\), impossible. For \(1<s<2\)
the denominator divides a difference of exponents of \(f\)
since its common homogeneous form belongs to the Laurent
polynomial ring by unique factorization. The possibilities are
\[
 \begin{array}{c|ccccc}
 s&5/4&4/3&3/2&5/3&7/4\\
 -\lambda&1/12&1/8&1/4&1/2&3/4 .
 \end{array}
\]
None admits a pole. In the \(5/3\) column the only exponents in
\(f\) are \(4,1\), so all roots are simple. This proves the
exclusion, including the case of arbitrary other roots of \(h\).
It is the local instance of the last-corner restriction of
GGV Proposition 3.29 needed here.

## The opposite chart for one root

Suppose \(h=y^j\) for \(j=28\) or \(56\). Now use \(X=y,Y=x\).
The primitive edge in these axes has direction \((-1,\rho)\).
The polynomial \(y^{-(\rho-1)}B(t)\) from the local identity,
up to scalar, is its bracket mate. It is unique after scaling
to bracket equal to the initial form of \(P\), since a commuting
difference would require \(L\mid \rho-1\) by the same orders at
zero and infinity. Its high-\(x\) endpoint is
\((\rho\deg B-\rho+1,\deg B)\), proportional to \((j,8)\)
with ratio \(6/8\) or \(7/8\), respectively.
Thus [GGV Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
applies with denominator \(q=4\) or \(8\). The total-degree and
second-variable degree ratios are \(2:3\), and the starting point
\((j,8)\) has \(j>8\).

Follow the monomial \(X^{2j}Y^{16}\) from \(s=-1\) toward
\(s=j/8\), including a possible tie for ordinary degree.
At the first tie strictly before \(j/8\), the common top
for \(P,Q\) is raised to powers \(2q,3q\). Indeed all intermediate
weights of the anchor are positive, so Corollary 7.4 gives
the power for \(P\), and commutation gives it for \(Q\)
since \(5(j-8s)>1-s\). A tie for either member is a tie for
both. The common base has degree \(8/q\) in \(Y\).
If its coefficient polynomial has a single root, then \(s\)
is integral by the adjacent powers. A translation of \(Y\)
by a multiple of \(X^{-s}\) removes the tie. Each shift
preserves the primitive forms, both top rows and total degrees,
so the same argument applies, with increasing \(s\), in the
Laurent ring. The mate remains unique there.

For \(j=56\) the base is linear. Therefore, with \(v=1/y\),
some Laurent polynomial \(g(v)\) supported in degrees \(-1\)
through \(6\) gives
\[
       \widehat P(z,v)=P(zv^7+g(v),1/v),\qquad
       \widehat Q(z,v)=Q(zv^7+g(v),1/v)
\]
polynomial, because the anchor has weight zero at \(s=7\).
The bracket in \(z,v\) is \(-J(P,Q)v^5\).
The \(z\)-leading coefficients are constants, and the total
highest forms are proportional to
\((v^8 f(z/v))^2,(v^8 f(z/v))^3\).
Indeed \(t=xy^8=z/v+g(v)/v^8\), and the correction has
degree at most \(-2\) in \(v\).

For \(j=28\) the base has degree two and \(L=7-2s\)
in the rational test above. A split into two distinct roots
before \(s=7/2\) requires \(2s\) integral. For \(s<1\) we
have \(0<2\lambda<1\). At \(s=1\) the earlier shifts were
polynomial, so the slope-one obstruction applies. For
\(s=3/2,2,5/2\), respectively, \(\lambda=-1/8,-1/3,-3/4\)
gives no pole at a simple root. Thus a split requires \(s=3\).
This also recovers the split test at \((7,2)\) in
[Guccione et al., Proposition 1.5](https://arxiv.org/pdf/1708.09367v2).

## Admission at the single root of multiplicity 28

Write \(x=x'+g(v)\) for the shifts just obtained. In the split
case include the shift at \(3\) taking one root to zero.
Now the normalized endpoint after the split is
\((16,4)\) in \(X,x'\) coordinates. Its weights stay positive
until \(s=4\). A new tie strictly between \(3,4\) would again
give an eighth power for \(P\), by the same corollary from the
unchanged primitive edge. Its base would have degree one in
\(x'\), forcing an integer strictly between three and four.
Thus at \(s=4\) the weights are zero. Without a split the
weights are already zero at \(7/2\).

Put \(Z=x'y^4-c\), where \(c\) is the nonzero root of \(f\).
Then \(x=(Z+c)v^4+g(v)\), \(y=1/v\) and
the bracket in \(v,Z\) is \(J(P,Q)v^2\). For a term \(v^i Z^j\)
in \(P,Q\), respectively, we have
\[
\begin{array}{ll}
 i\le 8,12, & 2i-j\le2,3,\\
 j\le 2i & \text{without a split},\\
 i\ge0,\quad j-i\le 8,12 & \text{with a split}.
\end{array}
\]
Here the first bound comes from the primitive edge and the
second from \(t-c=Z+g(v)/v^4\), since the correction has
order at least one in \(y\) and the scalar slope is \(1/2\).
The remaining bounds are exactly the opposite weights at
\(7/2\), or at \(4,3\), respectively. At these opposite
weights subtracting the constant \(c\) in \(Z\) preserves the
bounds. At equality for \(s=4\) it acts by an invertible
translation on the coefficient polynomial. In particular
there are no negative powers of \(v\).

The \(i=8,12\) coefficients are proportional to
\((Z+c)^2 Z^{14},(Z+c)^3 Z^{21}\). The scalar equation makes
\(p(0)\ne0,\ q'(0)\ne0\), giving the vertices \((1,0),(2,1)\).
A possible \((1,0)\) term in \(Q\) is removed by subtracting
a multiple of \(P\), without changing its required vertices.
In the split case the vertices \((0,8),(0,12)\) are present
by the endpoint \((16,4)\) of the translated split face.
We can add constants to ensure the origin occurs, and scale
the bracket. These are precisely the two polygons of
[GGHV Proposition 4.3](https://arxiv.org/pdf/2204.14178v1).
The [exact Laurent exclusion](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#excluding-both-exact-laurent-polygon-systems)
therefore applies to both. This proves the single-root exclusion
at \(28\) without a minimality or census hypothesis.

## Two residue moments exclude the corner (8,56)

At this corner we strengthen the residue sum of
[Niedbala Giraudin, Sections 4–6](sources/niedbala-giraudin-f2-2611.00685v1.pdf)
by inserting a polynomial that distinguishes the double roots.
Normalize \(f\) monic and the two primitive forms to \(R^2,R^3\).
Use the complete normalization of a generic fibre \(\widehat P=p_0\)
in the chart \(z,v\) above, summing over components if necessary.
Consider the differentials
\[
           y^4 Q\,dQ,\qquad T y^4 Q\,dQ,\qquad
           T=z/v=t-g(v)/v^8.
\]
At \(v=0\) the degree-16 polynomial \(\widehat P(z,0)-p_0\)
has simple roots by genericity. The bracket there gives
\(d\widehat Q=-J(P,Q)v^5\,dv/\widehat P_z\) on the fibre,
so both forms are regular. They are regular everywhere else
in the affine chart. At infinity \(v\) has a pole since
\(\widehat P\) is monic in \(z\). The total highest form
forces \(z/v\) to tend to a root of \(f\). Thus \(y\to0\)
and \(T,t\) have that same limit.

At a simple root the leading powers in \(t-c\) are \(2,3\).
At any first tie with \(0<s<8\) the tops commute since
\(5(8-s)>7-s\). They must be the square and cube of a
linear polynomial times powers of \(y\). An integral shift
removes the tie. After finitely many shifts, at \(s=8\)
both weights are zero. Substitution of the shifted variable
\(y^8\xi\) gives regular polynomials in \(\xi,y\), with a
quadratic at \(y=0\) for the first output. No root on the
given branch can have separated earlier, since the initial
monomial could not then cancel in \(P-p_0\). Thus \(\xi\)
is bounded, \(Q\) is regular and these places give no residues.

At a double root \(c\), let \(U_c\ne0\) be the coefficient
of \((t-c)^2\) in \(f\). The scalar slope \(11/3\) gives \(D=2/3\).
After the intermediate integral shifts, the terminal coefficients
of \(y^{-4/3}\) and \(y^{-2}\) in \(P,Q\) are
\[
 p=U_c^2\,\xi(\xi^3-a),\qquad
 q=U_c^3\,(\xi^6-3a\xi^3/2+3a^2/8),\qquad a\ne0.
\]
Indeed the powers differ by multiples of three, the top coefficients
are preserved by the shifts, and cancellation of the two nonconstant
powers in \(2p q'-3p'q\) gives these coefficients. The constant
term gives \(J(P,Q)=3U_c^5a^3/4\). Write \(G_c=3U_c^3a^2/8\).
Then \(G_c^3=C_0/U_c\), where \(C_0\) is nonzero and independent of \(c\).

The four simple roots of \(p\) give the four Puiseux solutions
at this double root. More explicitly, use \(y=w^3\) and
\[
 t=c+\sum_{j=1}^3 c_j y^j+w^{11}\xi .
\]
After multiplication by \(w^4\), the fibre equation is regular
with reduction \(p\), so all four lift uniquely. They exhaust
the cluster of multiplicity four in \(y^{16}(P-p_0)\) at \(y=0\).
The zero root is fixed by the cubic action and the other three
are permuted transitively. The two places have indices \(1,3\)
over \(y=0\), with limits of \(y^2 Q\) equal to \(G_c,-G_c/3\).
At index \(e\) and limit \(G\ne0\) the first residue is
\(-2eG^2\), and the second is \(c\) times this. Hence
\[
                  \sum_c G_c^2=0,\qquad \sum_c c G_c^2=0.
\]
There are at least one and at most three double roots since
\(H\) has degree seven and zero is simple in \(f\). The two
moments require exactly three.

Write \(f=A^2 D_0\) with \(A\) the monic cubic of the double
roots and \(D_0\) monic quadratic. The nullspace of the two
moment rows is spanned by \(1/A'(c)\), by interpolation.
Cubing \(G_c^2\propto1/A'(c)\) and using
\(U_c=A'(c)^2D_0(c)\) gives
\[
                    D_0^2\equiv h_0 A'\pmod A .
\]
On the other hand \(B\) has degree seven and vanishes on the
five roots. Rescale it to \(A D_0 L_0\) with \(L_0\) monic quadratic.
The local identity gives
\[
       (A D_0'-6A'D_0)L_0+8A D_0 L_0'=\text{constant}.
\]
These two identities are incompatible. For explicit arithmetic,
translate \(t\) to center \(A\) and put
\[
 A=t^3+p t+q,\quad D_0=t^2+d t+e,\quad L_0=t^2+l t+m .
\]
The two highest nonconstant coefficients and the top two
remainder coefficients give
\[
 l=-d/8,\quad m=(9d^2-16e+96p)/128,\quad
 h_0=(d^2+2e-p)/3,\quad q=2d(e-p).
\]
The next two coefficients of the differential identity and
the constant remainder require
\[
\begin{aligned}
 d(17d^2-560e+544p)&=0,\\
 -645d^2 e+686d^2 p-48e^2+64ep+64p^2&=0,\\
 -12d^2 e+11d^2p+3e^2-2ep+p^2&=0 .
\end{aligned}
\]
If \(d=0\) the resultant in \(e\) of the last two is \(76032p^4\),
forcing \(p=q=0\), contrary to separability. Otherwise scale to
\(d=1\) and put \(e=(17+544p)/560\). The last two equations,
after clearing scalar factors, give
\[
 88064p^2+63744p-21369=65792p^2-18848p-12597=0.
\]
Their resultant is \(-6970094302617600000\). This excludes \(56\).

## The remaining cover and the degree

Every high root therefore has multiplicity \(28\). There is
more than one root by the single-root exclusion. The denominator
four at the primitive corner divides the common power exponent
on the vertical face by GGV Theorem 7.6(8), so every multiplicity
is divisible by four. Multiplicity eight contradicts the axial
equation at a simple zero of \(B_0\), and four was excluded above.
Thus \(h=A^{28}\) as claimed. At infinity the axial equation
forces \(\deg B_0=7r/2=:D\), so \(r\) is even.

As in the [gcd-six passport](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#a-residue-passport-for-the-mixed-gcd-six-family),
the map \(S=B_0^2/A^7\) has \(S'/S=2/B_0\).
At each root of \(A\), \(B_0\) vanishes simply. Its remaining
zeros are simple by the equation. Thus after scaling \(S(\infty)=1\)
this degree-\(5r\) map has the three partitions over \(0,\infty,1\)
\[
                 2^{5r/2},\qquad 5^r,\qquad
                 (D-1)1^{5r-D+1}.
\]
There is no further ramification by the logarithmic derivative,
which also gives index \(D-1\) at infinity.

To compute the geometric degree, the places of the generic
\(P\)-fibre above \(y=\infty\) must be checked too. In flipped
axes \(X=y,Y=x\) the vertical initial form is
\(Y^{16}h(X)^2\). The bracket mate for \((0,1)\) is a scalar
multiple of \(Y B_0(X)\) by the axial equation. It is unique
up to normalization, since a difference would require a Laurent
polynomial proportional to \(h^{1/8}=A^{7/2}\).
Its starting point \((D,1)\) has ratio \(1/8\) to \((28r,8)\).
As in the opposite-chart argument, GGV Corollary 7.4 applies
from \((0,1)\), with denominator eight. The high-\(Y\) anchor
stays positive until \(s=D\), and all ties before then are
removed by integral shifts. These preserve the full vertical
form and the mate. Thus \(x=zv^D+g(v),\ y=1/v\) gives two
polynomials, the coefficient of \(z^{16}\) in the first a
unit at \(v=0\). On the generic fibre \(z\) is bounded there,
so \(Q\) has no poles over \(y=\infty\).

Above a finite point off \(A=0\) the leading coefficient in
\(x\) is a unit. At a root \(a\) put \(u=y-a,\ t=xu^4\).
The reduction of \(u^8(P-p_0)\) is proportional to
\(t^2(t-c)^{14}\). At zero the two branches have bounded \(x\)
since \(P(x,a)\) has degree two by the primitive face and
\(p_0\) is generic. At \(c\) use \(u=w^2,\ t=c+w\xi\).
The fourteen simple roots of \(p\) lift uniquely, since
\(w^2(P-p_0)\) reduces to \(p\). They are nonzero and pair
under sign change. The seven places have poles of order three
for \(Q\), since \(w^3 Q\) reduces to \(q\) coprime to \(p\).
Thus the total pole degree is \(21r\). This is the degree of
\(Q\) on the generic fibre, equivalently the geometric degree
of the pair, summing over the geometric components.

Finally use the [cap-24 reduction](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md)
and [Weyl central transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees).
A reduced pair retaining maximum degree or order \(24\)
retains an original member of that size up to scaling, since
each target subtraction strictly lowers the changed member.
The transfer preserves the numerical leading-coefficient degrees.
The transferred nondividing pair cannot be invertible since the
simultaneous shear gives nondividing total degrees, as in the
transfer proof.
The theorem gives the cutoff in both settings. It leaves open
the simultaneous realization of the multiple-root systems for
even \(r\ge2\).


## Compatibility between different high roots

**Proposition PlanarSixteenTwentyFourMoments.**
Keep the hypotheses and normalization of the theorem.
At each root \(a\) of \(A\), put \(d_a=A'(a)\), \(u=A(y)\)
and \(t=xu^4\). Write \(C_a\ne0\) for the nonzero root of the
monic primitive polynomial \(f_a=t(t-C_a)^7\) in these coordinates.
Then \(d_a C_a^5\) is independent of \(a\).
In \(\xi=(t-C_a)/u^{1/2}\) write the scalar terms as
\[
 P\sim u^{-1} C_a^2 p_a(\xi),\qquad
 Q\sim u^{-3/2} C_a^3 q_a(\xi),
\]
with \(p_a,q_a\) monic. Their scalar brackets \(2p_a q_a'-3p_a'q_a\)
are the same at every root. Set
\[
             M_a=\sum_{p_a(\beta)=0} q_a(\beta)^2 .
\]
Every \(M_a\) is nonzero. The values \(C_a M_a\) at the \(r\)
distinct points \(a\) must be interpolated by **one polynomial of
degree at most \(r/2\)**. This imposes \(r/2-1\) linear conditions
on those values, starting at \(r=4\).

To see why the local normalizations agree, take the polynomial
\(W\) constructed at one root, in the original normalized outputs.
It has \(x\)-degree fourteen and leading coefficient \(K A^{49}\)
for a nonzero constant \(K\). Indeed, in weights \((1,-s)\)
on \(x,y-a\), \(0<s<1/4\), \(P\) has monomial top of weight
\(p=16-56s\), and \(Q\) has weight \(3p/2\).
The highest-\(t\) term of \(w\) supplies a monomial of weight
\(14-49s=7p/8\) in \(W\). Since \(3p/8>1-s\), its top must
commute with that of \(P\). The monomials commuting with
\(x^{16}(y-a)^{56}\) lie on a single ray. At a fixed positive
weight only one of them can occur. The displayed monomial
wins just below \(1/4\) and thus throughout the interval, by
continuity and the impossibility of a tie. At \(s=0\) the
bracket still forces commutation. The top \(x^{14}b(y)\) then
satisfies \(16 b'/b=14 (A^{56})'/A^{56}\), proving the claim.
Two local choices of \(W\) differ by a linear combination of
\(P,Q,P^2,PQ\), with distinct \(x\)-degrees all greater than
fourteen. Hence they are identical.

The replacement of \(y-a\) by \(u\) is invertible formally.
The new \(t\) differs from the old parameter by a unit factor
\(d_a^4+O(u)\), so the coefficient of order \(1/2\) is only
rescaled. Monicity of \(f_a\) follows from the leading rows.
In \(t,u\) the bracket multiplier is \(u^4 A'(y)\).
Writing \(W\sim u^{-7} w_a(t)\) on the primitive face gives
\[
       4 B_a'-3(f_a'/f_a) B_a=\kappa/d_a,\qquad
       B_a=w_a/f_a,\quad \kappa=J(P,Q).
\]
Its degree-six coefficient is \(K\) by the leading row of \(W\).
The equation has at most one polynomial solution since its
homogeneous solution has a fractional order at zero.
Replacing \(t\) by \(C_a T\) and dividing \(B_a(C_a T)\)
by \(\kappa C_a/d_a\) gives the same equation at each root.
Thus \(K d_a C_a^5/\kappa\) is constant. The scalar bracket
calculation now gives
\[
               \frac{d_a C_a^5}{2}(2p_a q_a'-3p_a' q_a)=\kappa .
\]

For the nonvanishing of \(M_a\), scaling the variable and outputs
preserves the zero test. Write \(p=E(\xi^2),\,q=\xi F(\xi^2)\)
in the gauge \(E\) monic of degree seven, \(E(0)=1\) and
\[
                EF+2tEF'-3tE'F=1,\qquad \deg F=10 .
\]
The [leading-field proof](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#excluding-both-exact-laurent-polygon-systems)
shows the 35 solutions are conjugate over \(\mathbb Q\).
It suffices to check a single lift. Here is a small certificate
modulo 37, listing coefficients in ascending order.
\[
 E=(1,21,17,29,33,0,22,1),\qquad
 F=(1,14,17,12,5,24,29,35,29,12,34).
\]
The displayed equation holds modulo 37. If \(H(E,F)\) denotes
its bilinear left side, the matrix with columns
\(H(t^i,F)\) for \(1\le i\le6\), then \(H(E,t^j)\) for
\(0\le j\le10\), in rows of degrees 0 through 16, has determinant
\(16\bmod37\). Thus the solution lifts to characteristic zero by
successively solving with this matrix for each next base-37 digit.
By interpolation the moment is
\(2[t^6](t F^2 E'\bmod E)=22\bmod37\).
This proves nonvanishing for the lift, hence for every conjugate.

Finally take \(y^j A(y)^3 Q\,dQ\) on the same generic fibre for
\(0\le j\le r/2-2\). At \(y=\infty\), \(dQ\) vanishes to order
at least \(D-2\) in \(v\), by the chart bracket
\(-\kappa v^{D-2}\) in \(z,v\) and generic simplicity at \(v=0\).
Thus the forms are regular there. At each of the seven pole places
over \(a\), \(u=w^2\), and the residue is
\(-3 a^j C_a^6 q_a(\beta)^2\). The two choices of sign of
\(\beta\) give the same square. Summing yields
\[
         \sum_{A(a)=0} a^j C_a^6 M_a=0,\qquad
         \sum_{A(a)=0}\frac{a^j C_a M_a}{A'(a)}=0 .
\]
These last sums vanish exactly when the interpolant has degree
at most \(r/2\), by the expansion of its quotient by \(A\)
at infinity. For \(r=2\) interpolation is automatic. Even then
the common fifth-power constraint and common scalar bracket hold.


## Arithmetic checks

Run `python3 verify_sixteen_twenty_four_roots.py` from this
directory with SymPy. The [checker](verify_sixteen_twenty_four_roots.py)
verified the corner and scalar tables, the double-root bracket
and elimination, and the mod-37 moment certificate with Python
3.12.3 and SymPy 1.14.0. These are internal arithmetic checks.
The degree-28 exclusion uses the separate [full Laurent replay
and supporting inputs](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#replay).
