# An obstruction on a ruled surface at eighteen sheets

**Theorem (the two markings).** No complex plane Orevkov map has
either of the two [remaining eighteen-sheet profiles](OREVKOV_SMALL_BOUNDARY_DATA.md#the-eighteen-sheet-profiles).
Their common boundary gives a rational ruling with a section of
square three. Off the section the Jacobian curve becomes the graph
of a quartic. The top three coefficients of the Jacobian, together
with regularity at the missing ruling fiber, give a contradiction.

## Contracting the boundary

Use the geometric meanings in [Adachi I, Definitions 2.10 and 5.17
and Remark 5.20](sources/adachi-2612.00809v3.pdf). Here
\(\tilde d_D=1\) and \(\iota_D=d_D\). All first-twig indices on
either side are full, including the marked one. Exchanging the
names therefore does not change either geometric partition. Name
the side of determinant two first, so that \(d_R=2,d_D=3\).
The partitions on the unique lift \(T\) of \(L_1\) are
\((2^9),(3^6),(14,1^4)\). The marked lift \(V\) of \(L_2\) has
partitions \((14),(13,1),(2,1^{12})\) at the connector, the outer
twig and the branch. Both lifts have transverse index one. There
is one dicritical curve \(B\), of degree one and transverse index
two. The affine tail is empty since its determinant is one.

We use the [affine description, target coordinates and covering
lattices](OREVKOV_BOUNDARY_REDUCTION.md#the-affine-part) with
these indices, as in the [small pencil calculations](OREVKOV_TWO_SMALL_PENCILS.md#input-and-local-calculations).
In particular these are hypotheses on actual boundary data. Write
\(P,Q\) for the pulled-back target coordinates. With \(c=(-1,-1)\)
and \(b=(0,1)\), the two distinguished rays are
\(w=(3,1)\) and \(W=(13,56)\). The signed pole orders on \((i,j)\)
are \(i,i-j\) in the first fan and \(3i,2i\) in the second.
The four index-one connectors give four copies of the second
modification, removable over \(T\). Indeed their transverse indices
and restriction indices at the connector are one, and their lifts
are unramified at the branch since the unique ramification is on
the marked sheet. A restriction cover with at most one remaining
branch value has degree one by Riemann–Hurwitz. At the marked
branch crossing the lattice has basis \((1,0),(0,2)\), so \(B\)
meets \(V\) transversely away from the twigs.

Here are the retained subdivisions. At the outer ends the unramified
vector \(c\) or \(b\) and the cover index determine the lattice.
At the connector use \((1,0)\) and index fourteen. Consecutive
wedges are the lattice index. The squares follow from neighbor
sums and we retain the diagonal on the first fan as before.

| Ends | Copies | Lattice | Interiors | Squares |
|---|---:|---|---|---|
| \(c,w\) | 9 | \(2\mid i-j\) | none | |
| \(w,b\) | 6 | \(3\mid i\) | \((3,2),(3,3)\) | \(-2,-1\) |
| \((1,0),W\) | 1 | \(14\mid j\) | \(C_j=(3j+1,14j),\ 1\le j\le3\) | \(-2,-2,-2\) |
| \(W,b\) | 1 | unrestricted | \(U_3=(3,13),U_2=(2,9),U_1=(1,5)\) | \(-5,-2,-2\) |
| \(W,b\) | 1 | \(13\mid i\) | none | |

The six arms at \(T\) end in sections of the morphism \(Q\).
Indeed the polar orders on each arm are one and zero, so the last
curve meets the polar fiber once. On \(T,C_1,C_2,C_3,V,U_3,U_2,U_1\)
the orders are \(2,8,14,20,26,6,4,2\). Intersecting that fiber with
\(T,V\) gives \(2T^2+6+8=0,\ 26V^2+20+6=0\).

Contract \(V,C_3,C_2,C_1,U_3,U_2,U_1\) in that order. Each has
square \(-1\) at its turn. The first four raise \(U_3^2\) to
\(-1\) and \(BU_3\) to four. Indeed each contracted curve meets
\(B\) once and \(U_3\) once, and passes an intersection one with
\(B\) to its neighbor toward \(T\). Thus \(BT=1\) after these
four contractions. Each of the last three adds four to \(BT\),
passing intersection four to the next curve if present.
The image branch is unique since the initial exceptional chain met
\(B\) in a single point. It has multiplicity four by \(BU_1=4\)
just before the last contraction. Now \(BT=13\), at a point \(r\)
away from the arms, and \(T^2=-3\).

Contract the six sections and then the six adjacent arm components.
These are again smooth rational curves of square \(-1\) at their
turns. The resulting smooth rational surface \(Z\) has just \(B,T\)
as boundary of the original affine source. Here \(T\) is smooth
rational with \(T^2=3\), and the branch of \(B\) at \(r\) is
unchanged. The pole divisors of \(P,Q\) are \(3T,2T\). A general
finite \(Q\)-fiber passes through the six distinct arm attachments
on \(T\), by its intersections with the sections before contraction.
These account for its full intersection \(2T^2=6\). In particular
the section defining that fiber does not vanish at \(r\).

## The ruling and its two charts

The boundary classes freely generate the Picard group by localization
at the affine plane and its constant units. Thus \(K_Z^2=8\) by the
[rational surface formulas](OREVKOV_BOUNDARY_REDUCTION.md#surface-facts).
The form \(dP\wedge dQ\) has order one on \(B\) by transverse
ramification and is nonvanishing on the original plane. Adjunction
gives \(K_Z T=-5\), so its divisor is \(B-6T\). Squaring gives
\(B^2=56\). In particular no complete curve misses \(T\). Both
functions would be constant on such a curve, forcing the form to
vanish along it, whereas \(B\) meets \(T\).

Put \(F=B-4T\). Then \(F^2=0,\ FT=1,\ K_Z F=-2,\ BF=4\).
Riemann–Roch gives \(h^0(F)\ge2\) since \((K_Z-F)T<0\) and
\(T\) is nef. Restriction to \(T\) is injective since \((F-T)T<0\).
It is therefore an isomorphism onto the sections of
\(\mathcal O_{\mathbb P^1}(1)\). There is no fixed component, as
any such curve would meet \(T\), and no base point by \(F^2=0\).
Every fiber is reduced and irreducible since it meets \(T\) once
and every component meets \(T\). Its arithmetic genus is zero, so
the pencil gives a ruling with section \(T\).

Choose base coordinate \(x\) with pole at the fiber through \(r\).
On \(Z\setminus T\) there are fiber coordinates \(y\) over finite
\(x\), and \(Y\) near infinity, with
\[
                       Y=x^3(y+h(x)),\qquad h(x)=O(1).
\]
Here and below orders in \(x\) are at infinity. To justify the charts,
push forward \(\mathcal O_Z(T)\) along the ruling. On each fiber it
has degree one with \(H^1=0\), so cohomology and base change gives
a rank-two bundle with evaluation onto the fiber sections. The
section cutting out \(T\) is nowhere zero in that bundle and the
quotient is \(\mathcal O_T(T)\) by the restriction sequence.
Choose lifts of its frames on each affine base chart and divide by
the section cutting out \(T\). The fiberwise coordinates give
isomorphisms to the product charts by properness and degree one
on each fiber. The linear transition factor is \(x^3\) since
\(T^2=3\). The additive term is Laurent polynomial and subtracting
a polynomial from the finite coordinate removes all positive powers
of \(x\) in \(h\).

The fiber through \(r\) meets \(B\) there with intersection at
least four by its multiplicity. This exhausts \(BF\). Thus on the
normalization of \(B\), \(x\) has a unique pole of order four.
There \(Y\) has pole order thirteen since \(1/Y\) cuts out \(T\)
near \(r\). Consequently \(y=Y/x^3-h\) has one simple pole and
is a rational coordinate on the normalization. It follows that
\(B\) on the finite chart is \(x=f(y)\) for a polynomial of degree
four. By the divisor of the form,
\[
                 J(P,Q)=P_x Q_y-P_y Q_x=\gamma(x-f(y)),
                 \qquad \gamma\ne0 .
\]
Write \(P=A y^3+B_2 y^2+C y+E,\ Q=D y^2+L y+G\) with polynomial
coefficients in \(x\), using the pole orders along \(T\).
The section \(Q\) of \(\mathcal O_Z(2T)\) has nonzero leading
coefficient at \(r\), as seen from the general fiber. Therefore
\(D/x^6\) is regular and nonzero at infinity. Regularity of the
other two coefficients in \(Y\) gives
\[
             \deg D=6,\qquad L-2Dh=O(x^3),\qquad
             G-Lh+Dh^2=O(1).
\]
In particular \(\deg L\le6\) and \(G-L^2/(4D)=O(1)\).
This is the input for the following polynomial obstruction.

## A cubic and a quadratic along the fibers

**Lemma (quartic graph obstruction).** Over \(\mathbb C\), let
\(P=A y^3+B_2 y^2+C y+E,\ Q=D y^2+L y+G\) have coefficients in
\(\mathbb C[x]\), with \(\deg D=6,\ \deg L\le6\) and
\(G-L^2/(4D)=O(1)\) at infinity. Then \(J(P,Q)\) cannot equal
\(\gamma(x-f(y))\) for any \(\gamma\ne0\) and any quartic \(f\).

Suppose such an identity holds. Scale \(Q\) and translate \(x\)
to make \(D\) monic with vanishing quintic coefficient. The
coefficient of \(y^4\) gives
\[
                        2DA'-3AD'=c\ne0
\]
with \(c\) constant. Necessarily \(\deg A=9\), since for degree
\(j\) the coefficient at degree \(j+5\) is \(2j-18\) times the
leading coefficient of \(A\). Scale \(P\) to make \(A\) monic,
using \(c\) for the resulting constant. These operations preserve
the form of the identity.

### Removing the next terms

Put \(N=2DB_2-3AL\). The constant coefficient \(j_3\) of \(y^3\)
in the Jacobian satisfies
\[
        D N'-2D'N=D j_3-2cL .
\]
The right hand side has degree at most six. For a polynomial of
degree \(j\) the operator on the left has leading factor \(j-12\)
at degree \(j+5\). Subtracting a multiple of \(Q\) from \(P\)
changes \(N\) by a multiple of \(D^2\), so we can take \(N=cH\)
with \(H=ax+b\) of degree at most one. Now
\(L=HD'+(j_3/c-a)D/2\). Translate \(y\) by a constant to obtain
\[
                    L=HD',\qquad B_2=HA'.
\]
Indeed \(N\) is unchanged and the second identity follows from the
first and the equation for \(c\). Completing the square shows that
\(G-L^2/(4D)\) is unchanged too. If \(H=0\), then \(G\) is constant
and \(dQ\) vanishes along \(y=0\), which contradicts the prescribed
Jacobian there. Thus \((a,b)\ne(0,0)\).

In Laurent polynomials substitute \(x-H(x)/y\) for \(x\), keeping
\(y\). This multiplies the substituted Jacobian by \(1-a/y\),
so its coefficient of \(y^2\) is still a constant \(k\). The
substituted functions begin
\[
 A y^3+R y+O(1),\qquad D y^2+S+O(y^{-1}),\qquad
 S=G-\tfrac12H^2D''-aHD',
\]
with \(R,S\) polynomial in \(x\). In particular \(\deg S\le6\).
The \(y^2\) equation and its consequence for \(M=2DR-3AS\) are
\[
 2DR'-D'R-3AS'=k,\qquad
                  2D M'-3D'M=2D k-3cS .
\]
By the leading factor \(2j-18\) again, subtracting a constant
multiple of \(A\) leaves \(M\) of degree at most one, since the
operator applied to \(A\) is constant. Thus for constants
\(m,n,l\) we must have
\[
 H^2\left(\frac{D'^2}{4D}-\frac{D''}{2}\right)-aHD'
                  =mD+(nx+l)D'+O(1) .                     \tag{1}
\]
Here the order is again at \(x=\infty\). We used the condition on
the completed square to replace \(G\). This is where regularity at
the missing fiber matters.

### Coefficient comparison

Write
\[
 q=x^3+\tfrac u2 x+\tfrac v2,\quad
 D=q^2+I,\qquad I=W x^2+Z x+R_0 .
\]
The coefficients of \(x^6,x^5\) in (1) give
\(m=-12a^2-6n,\ l=-3ab\). The remaining positive powers give
\[
 \begin{aligned}
 (5a^2+2n)u&=6b^2,& (6a^2+3n)v&=-2abu,\\
 (6a^2+4n)W&=0,& (5a^2+5n)Z&=4abW .
 \end{aligned}                                             \tag{2}
\]
For example, multiply (1) by \(4D\) and equate terms above
degree six. Equivalently in the polynomial part of the left
side minus the right, the \(x^2\) coefficient is the third residual
in (2) plus \(u/2\) times the first. The \(x\) coefficient is the
fourth plus \(v/2\) times the first and \(u/2\) times the second.

The equation for \(c\) forces
\[
                A=q^3+\tfrac32 q I+\tfrac38(W^2 x+2WZ).
\]
Indeed \((A/D^{3/2})'=c/(2D^{5/2})=O(x^{-15})\) in the Laurent
expansion with monic square root. Thus \(A\) is the polynomial
part of \(D^{3/2}\). In \(2DA'-3AD'\) the coefficients at
\(x^4,x^3\) are respectively
\[
 -\tfrac{15}{4}(-4R_0 W+W^2u-2Z^2),\qquad
 -\tfrac{33}{8}(-4R_0 Z+W^2v+2WZu).
\]
Both must vanish.

If \(W=0\), the first forces \(Z=0\). Then
\(2DA'-3AD'=3R_0^2 q'\), which cannot be a nonzero constant.
If \(W\ne0\), (2) gives \(n=-3a^2/2\), and \(a=0\) would also
give \(b=0\). Divide (2) by \(a^2\), writing \(t=b/a\).
This gives
\[
             u=3t^2,\qquad v=-4t^3,\qquad Z=-8tW/5 .
\]
The same two coefficients now force \(100R_0+53Wt^2=0\) and
\(t(-8R_0+17Wt^2)=0\), hence \(t=R_0=0\). The coefficient at
\(x^2\) is then \(-3W^3/2\ne0\). This completes the contradiction
and proves the lemma and the theorem.

The [exact calculation](verify_orevkov_ruled.py) checks the
intersection updates, the differential identities, (1)–(2) and
the two alternatives over the rationals. The construction of the
ruling and its use for actual maps are written arguments.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_ruled.py
~~~
