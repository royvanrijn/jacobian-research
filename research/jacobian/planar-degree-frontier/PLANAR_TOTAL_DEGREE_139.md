# Plane Keller maps through total degree 139

**Theorem PlanarTotalDegree139.**
Let \(P,Q\in K[x,y]\) over a field of characteristic zero with
\(J(P,Q)=P_xQ_y-P_yQ_x\in K^\times\). If the larger total degree
is at most \(139\), then \(K[P,Q]=K[x,y]\).

The [degree-134 argument](PLANAR_TOTAL_DEGREE_134.md#conclusion)
leaves one first face through degree 135. Its opposite side
can require a square root of the local parameter. In that case
polynomiality in **both** charts determines part of each new
coefficient layer from earlier layers. The first five layers
suffice. In the polynomial chart we use a Laurent square root
and a restriction on a quartic.

We work over the algebraic closure \(k\) until the conclusion.
All weights select the maximum. We use
[GGHV, Section 6](https://arxiv.org/pdf/1708.07936v1)
for comparison of the shapes. Coverage comes from the direct
recursion, independently of completeness of those tables.

## A triple root followed by a split

**Lemma PlanarTripleSplitTransport.**
Let \(P,Q\in k[X^{\pm1},Y]\) over an algebraically closed
field of characteristic zero have nonzero constant Jacobian.
For any integer \(M\ge1\) the following two tops of \(P\)
cannot occur together, up to nonzero scalars. In the first
use weight \((1,-2)\), in the second \((1,-5/2)\).
\[
 \begin{aligned}
   &X^{3M} f(T)^M,\qquad T=X^2Y,\qquad f(T)=T^3(T-A),\\
   &X^{3M/2}\big(\eta(\eta^2-B)\big)^M,\qquad
       \eta=X^{5/2}Y,\qquad AB\ne0 .
 \end{aligned}
\]
The obstruction concerns the same centered variable \(Y\)
on both faces. Compare the transport of fractional powers
in [Jaswal, Lemma 5.1](../monodromy-theory/sources/jaswal-hexagon-2612.01596v1.pdf).
That lemma treats descending directions. We give the
argument for these weights directly.

**Proof.**
Normalize the first top to have scalar one and put \(e=3M\).
In the coordinates
\[
           S=X^{-1}T^{-2},\qquad X=S^{-1}T^{-2},\qquad Y=S^2T^5
\]
the two tops say exactly that \(P=S^{-e}T^{-e}U(S,T)\)
with \(U\) polynomial,
\[
               U(0,T)=(T-A)^M,\qquad U(S,0)=c(1-BS)^M
\]
for \(c\ne0\). Indeed the exponents in \(S,T\) before
factoring are the negatives of the first weight and twice
the second weight, respectively. The common vertex makes
\(U\) a unit at the origin. Choose
\[
              Z=P^{1/M}=S^{-3}T^{-3}U^{1/M}
\]
in \(k[[S,T]][S^{-1},T^{-1}]\) by the binomial series.
Its expansions along each axis have rational coefficients
in the other variable. In fact the two displayed restrictions
of \(U\) have rational \(M\)-th roots and the remaining
coefficients follow recursively. At fixed \(T\) the root can
be chosen to start with \(X^3 f(T)\).

Subtract finitely many constant multiples of integral powers
of \(Z\) from \(Q\), allowing negative powers, to get \(W\)
of highest \(X\)-exponent \(-e-1\) at fixed \(T\). To see this,
\(J_{X,T}(P,Q)=\kappa X^{-2}\) with \(\kappa\ne0\), unchanged
by the subtractions. If the current highest term is
\(X^j R(T)\) for \(j>-e-1\), vanishing of the highest bracket
gives \(eR'=jM(f'/f)R\). Rationality at the simple root
\(A\) forces \(3\mid j\), and the term is the top of a
constant times \(Z^{j/3}\). Exponents are integral, and
going below \(-e-1\) would miss the bracket.

Now write the term at \(-e-1\) as \(X^{-e-1}f^{-M}D(T)\).
Its bracket gives
\[
             D'+\tfrac13(f'/f)D=\kappa/e .
\]
The unique rational solution is
\[
       D=\frac{\kappa}{eT}
          \left(\frac37(T-A)^2+\frac{3A}{4}(T-A)\right).
\]
This follows by substitution since the homogeneous solution
is proportional to \(f^{-1/3}\). The pole at zero is simple
because \(3/7-3/4\ne0\). Thus every \(S\)-exponent in \(W\)
is at least \(e+1\), and the coefficient at \(S^{e+1}\) has
exact \(T\)-order \(2(e+1)-3M-1=e+1\).

Let \(b\) be the lowest \(T\)-exponent in \(W\), with nonzero
rational coefficient \(W_0(S)\). We have \(b\le e+1\) and
\(\operatorname{ord}_{S=0}W_0\ge e+1\). Put
\(P_0=cS^{-e}(1-BS)^M\). Since \(J_{S,T}(P,W)=-\kappa T^2\)
and \(b-e-1\le0\), the coefficient at \(T^{b-e-1}\) gives
\[
                bP_0'W_0+eP_0W_0'=0 .
\]
At zero this forces \(\operatorname{ord}_0 W_0=b\), hence
\(b=e+1\). At \(1/B\) it forces order
\(-bM/e=-(3M+1)/3\), impossible for a rational function.
This proves the lemma.

## The degree-135 chart

**Lemma PlanarDegree135Charts.**
In the remaining normalization of degrees \(90,135\), put
\[
 t=xy^3,\qquad
 f(t)=t(t-C)^8\prod_{\ell=1}^3(t-D_\ell).
\]
Here \(C,D_1,D_2,D_3\) are distinct and nonzero. There is a
polynomial \(g\) of degree at most two such that after
\[
            y=1/v,\qquad x=v^3(z+C)+g(v)
\]
the outputs \(U,V\) have bracket \(-J(P,Q)v\) in \(z,v\).
For \(u=2,3\) respectively their terms \(z^iv^j\) satisfy
\[
              0\le i\le12u,\qquad j\le3u,\qquad 3j-i\le u.       \tag{1}
\]
The coefficient of \(v^{3u}\) is proportional to \(h^u\),
where \(h=z^8 H(z)\) is a scalar multiple of \(f(z+C)\) and
\(H(0)=1\). Either both outputs are polynomial in \(z,v\),
or for some \(a\in k^\times\) both become polynomial in \(Z,w\)
under **each** of the substitutions
\[
                 v=w^2,\qquad z=Z\pm a/w.                        \tag{2}
\]

To prove the lemma, the primitive tops for direction \((3,-1)\)
are the powers \(u\) of \(y^{-3}f(t)\) up to constants.
The [coprime scalar lemma](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees)
at \(C\) gives slope \(13/39=1/3\), with no preceding
positive integral translation. Thus for \(t-C\) of pole
weight \(-1/3\) in \(y\) the output weights are \(u/3\).
Since \(t-C=z+g(v)/v^3\) and the correction has order at
least one in \(y\), these weights and tops survive. This
gives (1), using also the primitive direction and the original
\(x\)-degrees. The bracket follows by differentiation.

It remains to construct \(g\). In flipped axes \(X=y,Y=x\)
the primitive direction \((-1,3)\) has positive value and
common normalized start \((33,12)\). The homogeneous bracket
mate in [GGV, Theorem 2.6 and Corollary 7.4](https://arxiv.org/pdf/1401.1784v3)
has form \(X^{-2}B(t)\), with
\[
                  3B'-2(f'/f)B=\kappa\ne0 .
\]
This mate is unique for fixed right side, even in the Laurent
lattices below, since \(f^{2/3}\) is not rational. Homogeneity
and polynomiality in \(Y\) give polynomiality in \(t\).
Each root forces a simple zero of \(B\), so comparison at
infinity gives degree eight. Its start is \((22,8)\), giving
reduced proportionality denominator three.

Follow weights \((1,-s)\) from \(s=-1\), where the tops are
single monomials, towards \(11/4\). At a first tie strictly
before that value the tops are powers \(3u\) of
\[
                   X^{11-4s}A(X^sY),\qquad \deg A=4 ,
\]
up to scalars. Indeed the ordinary and \(Y\)-degree ratios
are \(2:3\), and the anchor has positive weight all the
way from the primitive direction to the tie. Thus the
corollary gives the power for the first output. The tops
commute since \(15(11-4s)>1-s\), which gives the other
power and makes a tie simultaneous. More explicitly, in
the variable \(X^sY\) the two coefficient polynomials
have proportional cube and square, respectively. If the
base has only one root it is nonzero and \(s\) is integral
by adjacent powers. Shift \(Y\) by this root times \(X^{-s}\)
and continue. These increasing shifts preserve the primitive
forms and both degree ratios since \(-1<s<3\).

For a split into at least two roots use the
[rational primitive test](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side).
It requires a rational solution of
\[
         D'-\lambda(A'/A)D=1,\qquad \lambda=(1-s)/(11-4s).
\]
For \(s<1\) this would give a polynomial vanishing at all
roots with degree \(4\lambda<1\). At \(s=1\) prior shifts
were polynomial, so the slope-one residue obstruction
[GGV, Corollary 1.6](https://arxiv.org/pdf/1605.09430v2)
applies. Indeed a branch with \(Y\sim c/X\), \(c\ne0\),
would give a nonzero residue of \(Y\,dX\) on a generic
first fibre, whereas \(J_{X,Y}(P,Q)Y\,dX-Q\,dP\) is exact.
For \(s>1\) there must be a pole, hence a multiplicity \(r\)
with \(-\lambda r\) a positive integer.

Nonzero roots occur in orbits of size the denominator of
\(s\), or of \(\ell s\) in the \(X^{1/\ell}\) lattice.
The [split enumeration](verify_total_degree_139.py) gives
the following list. The last column is a root multiplicity
we choose for the continuation.

| \(s\) | Possible split | \(d\) |
|---|---|---:|
| \(2\) | triple and simple | 3 |
| \(5/2\) | double zero and a simple pair, or two opposite doubles | 2 |
| \(8/3\) | four simple roots including zero | 1 |

Center the chosen root, choosing zero whenever it has the
specified multiplicity. After the split the new normalized
anchor divided by three is \((3d,d)\), since \(11-4s+sd=3d\).
Apply the same corollary from the unchanged primitive direction.
The new anchor has positive weight up to any further tie
strictly before 3, with value zero at the primitive direction
where the actual weight is positive. Hence the entire required
interval has positive weight. The new base has degree \(d\)
and exponent \(d(3-s')\) at a later slope \(s'\).

The same pole and orbit tests leave just one possible
further split, from \(d=3\) at \(s'=5/2\), with simple
zero and two opposite simple roots. This would give anchor
\((4,1)\) after division by three at the zero root, whose
weight at slope three is still positive. We must exclude
this split. In the coordinates centered at the triple root
of the slope-two base, the two tops of \(P\) would be
exactly those of PlanarTripleSplitTransport with \(M=6\).
Indeed the first base is \(T^3(T-A)\) up to scale and the
second has degree three with roots \(0,\pm\sqrt B\),
by the same power corollary. No pure translation can
intervene in the integral lattice between \(2\) and \(5/2\).
The lemma gives the contradiction.

For \(d=2\) in the half-integral lattice
the only candidate is \(11/4\), giving pole order \(7/2\)
at a simple root. There are no later pure translations,
since \(\ell s'\) would have to be integral. This verifies
all continuations. With no split before \(11/4\) the
weight there is zero, hence at 3 it is nonpositive as well.
After a split the weight at 3 is zero by continuity.

Collect the integral shifts in \(g(v)\). Nonpositive weight
at 3 means no negative powers of \(v\) after replacing the
last \(Y\) by \(v^3(z+C)\). The only fractional shift possible
was \(\pm a v^{5/2}\) in the case of two opposite doubles.
This gives (2) for both signs, also by \(w\mapsto-w\).
This proves the lemma.

## The quartic restriction

**Lemma PlanarDegree135Quartic.**
After scaling \(z\) we can take
\[
 H=1+z+bz^2+cz^3+dz^4,\qquad
             d\ne0,\quad 2c\ne b-1/4,\quad c\ne2b .
\]
The possible triples satisfy a quintic equation in \(b\),
with \(c,d\) determined polynomially by \(b\).

In fact \(B(z+C)\) from the mate equation is proportional
to \(zHG\) with \(G\) cubic and \(G(0)=1\). The equation
becomes
\[
             6zHG'+(2zH'-26H)G=-26.                         \tag{3}
\]
All zeros of \(G\) are simple and disjoint from \(zH\)
by (3). Write the linear coefficient of \(H\) first as \(A\).
The equations in degrees \(1,2,3\) eliminate the coefficients
of \(G\) with multipliers \(6i-26\). Degree seven cancels.
For \(A=0\) scale \(b\) to one if nonzero. In both cases
the equations in degrees \(4,5,6\) with \(Zd-1=0\) give
the unit ideal over \(\mathbb Q\). Thus normalize \(A=1\).
The lexicographic basis eliminating \(Z,d,c,A\) in that
order gives \(c=c_0(b), d=d_0(b)\) and
\[
 M(b)=2359878125 b^5-5478536250 b^4+1682729640 b^3
        +2318045040 b^2-2281653360 b+617888736=0.
\]
Both forbidden differences have gcd one with \(M\).
The checker derives the basis and uses the resulting
polynomials directly. No choice of a particular quintic
root is needed.

## The polynomial case

**Proposition PlanarDegree135PolynomialExclusion.**
The polynomial alternative of the chart lemma is impossible.

Use the Laurent calculation of
[GGHV, Section 5](https://arxiv.org/pdf/2204.14178v1)
in the [centered form used for partial degrees \(18,27\)](PLANAR_PARTIAL_DEGREE_TWENTY_SEVEN.md#centering-and-elimination).
Here the degree of \(h\) is twelve and its four simple
zeros matter. Scale the outputs to have leading coefficients
\(h^2,h^3\) in \(v\). In \(k(z)((v^{-1}))\) put \(L=U^{1/2}\)
with leading term \(hv^3\). In \(V-L^3\) any highest term
of exponent \(j>-4\) has coefficient proportional to \(h^{j/3}\),
since its bracket with \(U\) must vanish in degree \(j+5>1\).
Thus \(3\mid j\) by the simple zeros, and the corresponding
multiple of \(L^{j/3}\) can be removed. Subtract a multiple
of \(U\) and a constant from \(V\), and absorb a term
\(\alpha L\) by adding \(2\alpha/3\) to \(U\) and taking
the new square root. This gives
\[
             V=L^3+\lambda L^{-1}+Fv^{-4}+O(v^{-5}).
\]
The coefficient of \(v\) in the bracket gives
\(6f_0'-4(h'/h)f_0=\text{nonzero constant}\) for \(f_0=h^2F\).
Hence \(f_0\) is proportional to \(zHG\) by (3) and uniqueness.

Set \(D=h^5 L(v/h^2,z)\), writing the series variable first,
and replace \(v\) by \(v-[v^2]D/3\) to obtain
\[
       T=v^3+Av+B+C_1v^{-1}+D_1v^{-2}+E_1v^{-3}+\cdots .
\]
Then \(T^2\) is polynomial. The coefficient at \(v^{3-k}\)
is polynomial in \(z\) of order at least \(13k\) at zero
and degree at most \(24k\). Indeed in \(D^2\) the coefficient
at \(v^{6-k}\) comes from an order at least \(16-3k\) and
degree at most 24 by (1), multiplied by \(h^{2k-2}\), with
leading coefficient one for \(k=0\). The bounds pass to the
monic square root and the translation by additivity.

Apply the same substitution and translation to \(h^{15}V\).
The negative coefficients through degree \(-4\) of
\[
                  T^3+\lambda h^{20}/T+K v^{-4},
                  \qquad K=h^{21}f_0
\]
must vanish, since \(V\) is polynomial in \(v\). Centering
makes the inverse term contribute only in degree \(-3\).
Eliminating \(T\)'s coefficients in degrees \(-4\) through
\(-10\) by the vanishing negative coefficients of \(T^2\)
gives from degrees \(-1,-2,-4\)
\[
 AC_1^2+2C_1E_1+D_1^2=0,\qquad
 BC_1^2-2D_1E_1=0,\qquad 2K=3C_1^2D_1 .
\]
Thus \(R=D_1/C_1=2K/(3C_1^3)\) satisfies
\(R^3+AR+B=0\) and \(2E_1=-C_1(A+R^2)\).
In particular \(R\) is polynomial by integral closedness,
of degree at most 24 since \(\deg A\le48,\deg B\le72\).
The coefficient in degree \(-3\) now gives
\[
            3(3R^2+A)^2=4C_1-8\lambda h^{20}/C_1^2 .          \tag{4}
\]

Up to a scalar \(K=z^{169}H^{22}G\), of degree 260.
The order bounds 52 and 65 on \(C_1,D_1\) are attained
since \(2\cdot52+65=169\). As \(C_1^3\) divides \(K\),
its other roots belong to \(H\), each with multiplicity
at most seven in \(C_1\). Also \(3\deg C_1\ge260-24\).
Thus the four multiplicities in \(C_1\) are all seven
or three sevens and one six.

In the first case divide (4) by the square \(z^{52}H^6\).
Then \(H+\nu z^4\) is a square for some constant \(\nu\).
Comparison with \((1+z/2+\beta z^2)^2\) gives \(2c=b-1/4\).
In the second case write \(H=lN\), with \(l=1-z/\theta\)
the factor of multiplicity six in \(C_1\). The same division
gives a square \(N+\nu z^4l^2=S^2\). Both conclusions concern
polynomial squares since a rational square root of a polynomial
is polynomial. Now \(\deg N=3\) forces \(\nu\ne0\).
The two factors \(S\pm\sqrt{\nu}\,z^2l\) multiply to \(N\).
One has degree three, so the other is constant. Hence
\(N=1+\beta z^2l\). Since \(H'(0)=1\) this gives \(l=1+z\)
and \(c=2b\). The quartic lemma rules out both cases.

## Two square-root charts

**Proposition PlanarDegree135FractionalExclusion.**
The alternative (2) is impossible.

For clarity, the following admission argument works for
any Laurent polynomial in \(v\) polynomial in \(z\).
Group its terms by \(N=i-2j\), and write
\(R_N(t)=\sum_{i-2j=N}p_{ij}t^i\). Under (2) the group
becomes \(w^{-N}R_N(\pm a+wZ)\). Different \(N\) cannot
cancel for a fixed pair of \(w,Z\) exponents. Thus polynomiality
in both charts is equivalent to
\[
                   (t^2-s)^N\mid R_N(t)\quad(N>0),\qquad s=a^2.
                                                                  \tag{5}
\]
In particular a nonempty group has \(N\le6u\) by (1),
so \(j\ge-3u\). At deficit \(k=u-3j+i\), a coefficient
with \(i<2N\), equivalently \(j<k-u\), is forced. It is the
negative of the corresponding coefficient in the remainder
of the terms of degree at least \(2N\) modulo \((t^2-s)^N\).
An index \(i+2d\) in this group has second index \(j+d\)
and deficit \(k-d\). Thus every forced coefficient uses
only earlier layers. This last ordering is essential.

At deficit zero the outputs have forms
\[
        zv\sum_{i=0}^5 a_i(z^3v)^i,\qquad
        v\sum_{j=0}^8 h_j(z^3v)^j .
\]
The bracket at \(v\) gives \(a_0h_0\ne0\). Normalize both
to one, so the bracket is \(v\). For \(1\le k\le13\)
the equations are
\[
              \sum_{i+j=k}(5i-2k+1)a_i h_j=0.
\]
These are exactly the leading equations of
[Niedbala Giraudin, Lemma 6.1](sources/niedbala-giraudin-2611.00724v2.pdf),
with \(a_5 h_8\ne0\). We use only this leading calculation
from the [degree-132 replay](PLANAR_TOTAL_DEGREE_134.md#the-degree-132-system).
It excludes \(a_1=0\) and gives just two conjugate solutions
over \(\mathbb Q(\sqrt{-3})\) after scaling to \(a_1=1\).
Scale \(z\) first for the quartic and then \(v\) for \(a_1\),
renormalizing the two outputs. The chart parameter \(s\)
is still free and nonzero. Remove constants and subtract a
multiple of \(U\) from \(V\) to set \([z^{16}v^6]V=0\).
These operations preserve (1), (2) and the top rows.

Fix one leading solution. The two coefficients at \(v^{3u}\)
are \(a_5 z^{16}H^2\) and \(h_8 z^{24}H^3\).
Work over \(\mathbb Q(\sqrt{-3})[x,y,s,b]\) modulo \(M(b)\),
where \(x,y\) here denote the coefficients of \(V\) at
\((23,8),(24,8)\). The [checker](verify_total_degree_139.py)
fills each layer by (5), the top rows and the normalizations.
All remaining terms of the new layer enter the bracket
linearly against the leading layer. A pair of indices
\((i,j),(i',j')\) contributes \(ij'-ji'\) times the product
at \((i+i'-1,j+j'-1)\). For fixed sum of deficits the
second index determines the first. Row reduction over the
constant field on the matrix augmented by the identity
gives the following counts.

| Deficit | Unknowns | Rank | Nonzero compatibility equations |
|---:|---:|---:|---:|
| 1 | 12 | 12 | 0 |
| 2 | 13 | 12 | 0 |
| 3 | 13 | 12 | 1 |
| 4 | 12 | 12 | 1 |
| 5 | 10 | 10 | 4 |

The only free columns are the two just named. The six
compatibility equations together with \(M(b)\) and \(st-1\)
in one additional variable \(t\) give the reduced Gröbner
basis \(\{1\}\) in Singular. Conjugation gives the same
conclusion for the other leading solution. This excludes
(2) and completes degree 135.

## Beyond degree 135

**Proposition PlanarDegree143FirstFaces.**
After excluding degrees through 135, the only initial rows
through 143 have \((a,b)=(7,21)\), slope \(2/7\) and zero
multiplicity zero. At \((m,n)=(2,5)\) the nonzero orbit
partition is \(3\), and at \((3,5)\) it is \(2,1\).

Indeed apply the [same degree normalization and recursion](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree)
to all \(2\le m<n\) coprime, \(0<a<b\), \(na\ge30\) and
\(135<n(a+b)\le143\). There are 388 additional states,
131 below 140. The checker uses the original recursion
on each of them. Both rows have maximum degree 140.
Together with the two degree-135 exclusions and faithful
flat descent this proves PlanarTotalDegree139.

**Lemma PlanarDegree140Systems.**
In either row, up to scalar multiples the primitive tops
are powers \(u=m,n\) of
\[
           y^{-7/2}f(t),\qquad t=xy^{7/2},\qquad
           f=t(t^2-C)^r(t^2-D)^{3-r},
\]
where \(r=3,2\), respectively. In the second case \(D=3C/2\).
There are coordinates \(z,v\) on the open chart and two
polynomial outputs there of bracket proportional to \(v\).
After scaling, at weights \((1,2)\) their tops are powers of
\[
                  z(z^2-v)^r(z^2-3v/2)^{3-r}.
\]
In each case introduce \(S\) by
\[
                v=z^2+\alpha z+\beta+\gamma/z+S ,
\]
where \(\gamma=0\) for \(r=3\). Then for terms \(z^i S^j\)
we have \(i+2j\le7u\) and respectively
\[
           5i-j\le2u\quad(r=3),\qquad 5i-7j\le u\quad(r=2).
                                                                  \tag{6}
\]
The coefficient at \((i,j)=((7-2r)u,ru)\) is nonzero.
The bracket in \(z,S\) is proportional to the displayed \(v\).

The primitive forms follow from the rows as in the
degree-134 normalization, allowing the constant translation
before the first face. The scalar lemma gives
\(7B'-5(f'/f)B=\text{nonzero constant}\) and \(\deg B=5\).
For \(r=2\), \(B\) must be proportional to
\(t(t^2-C)(t^2-D)\) since all five roots are distinct.
The coefficient of \(t^2\) gives \(4D-6C=0\).

In flipped axes the primitive direction \((-2,7)\) has
normalized start \((21,7)\). Its mate \(X^{-5/2} B(t)\)
is in the Laurent ring since \(B\) is odd, by uniqueness
and the oddness of \(f\). The mate starts at \((15,5)\).
The ordinary and second-degree ratios are \(m:n\).
Apply GGV Corollary 7.4 as above, now with denominator
seven. Until slope 3 the anchor has positive weight and
the base at any tie is linear. The commuting inequality
is \(7(m+n)(3-s)>1-s\). Remove the possible shifts of
slopes \(0,1,2\), preserving the primitive forms and both
ratios. Thus for \(y=1/v,\ x=v^3z+g(v)\), \(\deg g\le2\),
the outputs are polynomial. The primitive tops give the
stated weighted tops after scaling \(v\) by a constant.
The bracket follows by differentiation.

For details of (6), the scalar slope at \(t=C^{1/2}\)
is \(11/10\) for \(r=3\), and \(17/10\) for \(r=2\).
In the parameter \(w\) with \(w^2=v\), the scalar lemma
gives a center for \(t\) with intervening terms of orders
\(w^{-j}\) for positive integers \(j<2s\), where \(s\)
denotes this scalar slope. This includes any zero
translation coefficients. As \(z\) equals \(tw\) up to
constant scaling and the translation \(g(v)/v^3\), its
center is a Laurent series \(z_0(w)\) with nonzero
linear leading term. In
\[
                    z=z_0(w)+\eta w^{1-2s}
\]
with \(\eta\) indeterminate, the weight in \(w\) of the
output is \(2u(7/2-rs)\), with top a degree-\(ru\)
polynomial in \(\eta\).

Invert the center at infinity. The series expressing \(w^2\)
in \(z_0\) starts with \(z_0^2\) after the above scaling.
Keep just the exponents strictly larger than \(2-2s\),
giving \(z^2+\alpha z+\beta+\gamma/z\) with the stated
convention. Then \(S\) has leading term a nonzero constant
times \(\eta w^{2-2s}\), by the linear variation of this
quadratic leading term. Distinct monomials at fixed weight
have distinct \(\eta\)-powers. This proves (6) by multiplying
the weights by five. The top coefficient at the specified
index follows also from the \((1,2)\) form.

**Proposition PlanarF11Degree140Exclusion.**
The row of degrees \(56,140\) is impossible.

Here \(r=3\), so the outputs in \(z,S\) are polynomial.
The coefficient of \(zS\) in the first is nonzero. Indeed
the nonzero \(z^2\) in the bracket has weight 10 for
\((5,-1)\), hence comes from the two leading layers.
Their possible indices are \((1,1),(2,6)\) and
\((2,0),(3,5),(4,10),(5,15)\), respectively. Only the
first index of each can supply \(z^2\). Translate \(z\)
to remove the linear term in the bracket and change the
sign of \(S\). We have precisely (S1)–(S2) in
[Niedbala Giraudin, Section 6](sources/niedbala-giraudin-2611.00717v1.pdf).
This proves entry without the successor assumption of
Standing Data 1.1.

For clarity, scaling the variables with weights \(1,2\)
and the two outputs sets \(p_{1,1}=p_{2,6}=q_{5,15}=1\).
Remove constants and use the square and first power of
the first output to kill \(q_{4,12},q_{2,6}\). These
changes respect both inequalities. The exact rational
elimination in Lemma 6.1 and Proposition 6.2 through
deficit eleven forces \(p_{0,7}=-4,\ q_{3,16}=-10\).
The coefficients at \(z^2S^{22}\) and \(S^{23}\) give
\[
       -21p_{0,7}q_{3,16}+28q_{1,17}=0,\qquad
                    -7p_{0,7}q_{1,17}=0 .
\]
Thus \(q_{1,17}=30\) and \(840=0\), a contradiction.

## Remaining case and verification

**Corollary PlanarDegree143Residual.**
If a counterexample exists through maximum total degree
143, there is a normalized one of degrees \(84,140\),
common partial degrees \(21,35\), in the \(r=2\) system.
In particular its primitive base is proportional to
\(x(x^2y^7-C)^2(x^2y^7-3C/2)\) with \(C\ne0\).

In this case polynomiality is required in \(z,S+\gamma/z\).
One cannot simply discard negative \(z\)-powers in \(z,S\).
At fixed \(j-i\), increasing both exponents by one raises
the deficit \(u-5i+7j\) by two. Thus the remainder
calculation used for (5) would now depend on later layers.
This is a necessary system only. The degree-150 coverage
question and unrestricted planar inversion remain open here.

Run `python3 verify_total_degree_139.py` in this directory.
The checker reuses the [all-root recursion](verify_total_degree_134.py).
It verifies the split lists, the triple-root differential equation,
the quartic restrictions, Laurent identities, the five layers, the unit ideal and the further
census. The degree-132 leading classification is covered by
the earlier pinned replay. For degree 140 the checker
extracts the [pinned archive](sources/niedbala-giraudin-2611.00717v1.zip)
and requires all 17 checks of the rational route. It deliberately
skips that script's optional second route. The internal run
used Python 3.12.3, SymPy 1.14.0, python-flint 0.9 and
Singular 4.3.2. Geometric reductions and passage to the
systems are written proofs. Review is internal only.
