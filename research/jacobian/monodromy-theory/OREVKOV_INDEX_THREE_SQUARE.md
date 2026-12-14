# The index-three profile at fifteen sheets

**Theorem (profile F).** No complex plane Orevkov map has the
full marked data F of the [small-profile table](OREVKOV_SMALL_BOUNDARY_DATA.md#the-next-two-profiles).
The main difference from [Adachi II, §§3–5](sources/adachi-2612.01005v1.pdf)
is an extra \((-2)\)-curve over an affine point. It forces a second
contraction in the genus-one fibration. On the resulting plane the
Jacobian is the **square** of a quartic. We give a separate obstruction
to that equation. Neither the exclusion of \(\mathfrak S(e)\) nor
the three local patterns in Adachi III cover F.

## Boundary calculation

Take the actual data in [Adachi I, Definitions 2.10 and 5.17](sources/adachi-2612.00809v3.pdf).
The field degree is fifteen. The target determinants in order are
\(d_R=3,d_D=7,d_Q=28,d_2=3\). The one dicritical \(B\) has
degree one and transverse index three. Its affine tail has determinant
two. Over \(L_1\) there is one divisor \(T\) of transverse index one.
Its restriction partitions are \((3^5),(1,7,7),(7,1^8)\).
The marked divisor \(V\) over \(L_2\) has transverse index one and
degree seven. It is totally ramified at the connector and has
partitions \((1,3,3),(3,1^4)\) at the remaining special points.

Apply the [affine description](OREVKOV_BOUNDARY_REDUCTION.md#the-affine-part)
and [covering lattice calculation](OREVKOV_BOUNDARY_REDUCTION.md#lattices-of-the-covers).
The minimal affine tail is a single \((-2)\)-curve \(H\) meeting
\(B\) once, as the initial determinants strictly increase. In the
[adapted target coordinates](OREVKOV_BOUNDARY_REDUCTION.md#coordinates-on-the-target),
the distinguished rays are \(w=(7,4)\), \(W=(3,28)\), with outer
rays \(b=(0,1),c=(-1,-1)\) as there. Write \(P,Q\) for the pulled
back coordinates. The pole orders of \(P,Q\) on \((i,j)\) are
\(i,i-j\) in the first fan and \(7i,3i\) in the second.

At the branch crossing, the local index is three because \(B\)
has degree one. The transverse indices one and three already
account for it, so \(B\) meets \(V\) transversely on a smooth
chart. The eight other connectors are of degree one and give
ordinary copies of the second modification, removable over \(T\).
Indeed the corresponding lifts over \(L_2\) have transverse
index one, with unramified restriction at the connector and over
the branch point since \(B\) is accounted for. The only other
possible ramification value is the remaining marked point, forcing
degree one by Riemann–Hurwitz.

The interiors retained on the marked sheets are as follows. The
lattices at the outer ends follow from the unramified vector \(b\)
or \(c\), and at the connector from index seven and \((1,0)\).
As in the [small fan calculations](OREVKOV_TWO_SMALL_PENCILS.md#input-and-local-calculations)
consecutive wedges give the lattice indices. Only interior curves
in the pole fiber of \(Q\) are removed on passing to these fans.

| Ends | Lattice | Interiors |
|---|---|---|
| \(c,w\) | \(3\mid i-j\) | empty |
| \(w,b\) | unrestricted | \((5,3),(3,2),(1,1)\) |
| \(w,b\), twice | \(7\mid i\) | \((7,5),(7,6),(7,7)\) |
| \((1,0),W\) | \(7\mid j\) | \(R=(1,7)\) |
| \(W,b\), twice | \(3\mid i\) | empty |
| \(W,b\) | unrestricted | \(U_2=(2,19), U_1=(1,10)\) |

From \(T\) there are three arms with \(Q\)-pole orders \(2,1,0\).
The first two curves in each have square \(-2\) by neighbor sums.
The horizontal tips are \(O\) of square \(-3\) and \(S_1,S_2\)
of square \(-1\), with \(P\)-pole orders \(1,7,7\) respectively.
Along \(T,R,V,U_2,U_1\) the orders of \(Q\) are \(3,3,9,6,3\).
Neighbor sums give squares \(-4,-2,-2\) for \(R,U_2,U_1\).
The polar fiber intersects \(T,V\) trivially, giving
\(3T^2+6+3=0\) and \(9V^2+3+6=0\).

Contract \(V,U_2,U_1,R\), each of square \(-1\) at its turn.
The first three contractions each raise \(R^2\) and \(BR\) by one,
since \(R\) and \(B\) meet the successive contracted curves once.
Thus the last contraction raises \(T^2\) to \(-2\) and leaves \(B\)
meeting \(T\) at one point \(r_0\) away from the arms, with
intersection and multiplicity three. The branch there is unique,
since the exceptional locus originally met \(B\) in one point.
One blow-up makes it smooth, by the intersection one with \(U_1\)
before its contraction. The affine tail has been untouched.

## Two vertical contractions

On this surface \(X\) the fiber at infinity is \(3T\) with three
arms of multiplicities \(2,1\), all of square \(-2\).
A tip section gives connected fibers. Adjunction gives genus one
on the general fiber \(F_0\). The twelve boundary curves, including
\(B,H\), freely generate the Picard group by localization at the
affine plane and its constant units. Thus \(K_X^2=-2\).
Apply the [adjoint argument](OREVKOV_BOUNDARY_REDUCTION.md#surface-facts)
twice. There is a contraction of a vertical \((-1)\)-curve and a
second such contraction since the canonical square is then \(-1\).
Both are away from the fiber at infinity, which has no such curve.
The final surface \(Y\) has \(K_Y\sim-F_0\), writing the same symbol
for the fiber. On \(X\) write \(K_X\sim-F_0+Z\). Here \(Z\) is
effective with support exactly the two exceptional curves. By
adjunction
\[
           ZS_i=0,\qquad ZO=2,\qquad ZH=0 .
\]
In particular the images of the sections are still disjoint,
and all have square \(-1\) on \(Y\).

In fact \(H\) is contracted. Otherwise \(ZH=0\) makes it disjoint
from the contractions, hence still disjoint from all sections and
the fiber at infinity. Contract each section, then its two arm
components successively. These are smooth \((-1)\)-curves at their
turns, leaving a rank-one rational surface with \(T^2=1\), hence
the plane with line \(T\) by the
[line construction](OREVKOV_BOUNDARY_REDUCTION.md#from-the-elliptic-surface-to-the-polynomial).
The image of \(H\) would be a complete curve in the affine plane.

Therefore \(H\) is the second contracted curve. The first, say
\(E\), meets it once to raise its square to \(-1\), and \(Z=2E+H\).
In particular \(EO=1\). Away from infinity
\[
             \operatorname{div}(dP\wedge dQ)=
                           2B+H-8S_1-8S_2-2O .
\]
Indeed the transverse index on \(B\) is three and the coefficient
on \(H\) is one by \(K_XH=0\). The other orders follow by normal
differentiation at the sections, and the original affine source
adds no divisor. Intersect with \(E\). This gives
\(-1=2BE+1-2\), so \(BE=0\). The blow-down of \(E\) makes \(H\)
meet \(O\) once while \(B\) still misses \(O\) and meets \(H\)
once. Blowing down \(H\) now gives \(BO=1\) at a smooth point
\(s_0\) of \(B\) on \(Y\).

## The plane equation

After contracting the sections and arms, \(B\) has degree four.
Indeed \(BT=3\) gains one from \(BO=1\) passed down the third arm,
and nothing from the other two. Thus the line at infinity cuts it
three times at \(r_0\) and once at the third attachment point.
On the plane chart \(P,Q\) have degrees seven and three by their
orders at \(T\). The Jacobian has divisor twice the affine part of
\(B\). The cubic leading form of \(Q\) has three distinct factors,
since a general fiber passes through each attachment point.

Use the [plane coordinates and translations](OREVKOV_BOUNDARY_REDUCTION.md#the-point-on-the-third-section)
with the third direction \(z=0\), the other two \(x=\pm z\),
and \(a=x-uz\) cutting out the tangent at \(r_0\). In fact the
tangent has contact four. A transverse parameter has order three,
and for tangent order \(k>3\) the first blow-up gives multiplicity
\(\min(3,k-3)=1\). Translations set the \(x^2\) term of \(Q\)
to zero and place this tangent at \(a=0\). After rescaling and a
constant shift write
\[
 t=Q=z(x^2-z^2)+2z(cx-\lambda z)+v z-mx .
\]
By Bézout \(a\) has no affine zero on \(B\). On its normalization
it has a simple zero at \(r_0\) and a single simple pole at the
third point. Thus \(a\) is a rational coordinate. The function
\(z\) has pole order three at \(r_0\) and is regular at the third
point because the line at infinity is transverse there and the
numerator vanishes. Near \(s_0\), \(t\) is finite. Substitution of
\(x=a+uz\) and division by \(a^2\) give \(z=m/a+O(a^{-2})\)
as \(a\) tends to infinity on this branch. It follows that
\[
                 z=m/a+b/a^2+d/a^3,\qquad d\ne0 .
\]
Consequently \(a^3z-ma^2-ba-d\) defines the irreducible quartic
by degree. Absorb the scalar of the Jacobian into \(P\). This gives
the impossible equation below.

## A square obstruction

**Lemma (quartic square).** Over \(\mathbb C\), for the displayed
\(a,t\) and arbitrary constants with \(d\ne0\), there is no polynomial
\(g\) of degree at most seven satisfying
\[
                 J(g,t)=(a^3z-ma^2-ba-d)^2.
\]

Write \(t_i,g_i\) for homogeneous pieces. At degree \(k+1\)
subtract \(J(g_{k+1},t_2)+J(g_{k+2},t_1)\) from the right hand
side. On \(x^i z^{k-i}\) the remaining operator \(J(-,t_3)\)
has coefficients \(3i-2k,-3i\) at \(x\)-degrees \(i+1,i-1\).
Solve downwards in \(i\). At \(3i=2k\) the corresponding residual
must vanish and the free coefficient can be set to zero by
subtracting a multiple of \(t^{k/3}\). The final constant in
\(x\) must vanish too. This is the
[triangular calculation](OREVKOV_SERIES_JACOBIAN_OBSTRUCTIONS.md#the-triangular-calculation)
with the squared target.

Put \(s=u^2\). At \(k=7\) the condition is
\[
                  f(s)=11s^3-45s^2+81s+81=0 .
\]
Modulo 13 the values on \(0,\ldots,12\) are
\(3,11,8,8,12,8,10,6,10,10,7,2,9\).
The cubic is therefore irreducible over the rationals. At \(k=6\)
the first condition is \(c=0\), after which the other is
\((-30s^2+120s+230)\lambda=0\). Hence \(\lambda=0\) too.
At \(k=5,4\) the conditions give
\[
 m A+v L=0,\quad b(5s^2-18s-27)=0,\qquad
 A=u(77s^2-330s+1485),\quad L=-105s^2+486s+1971 .
\]
Thus \(v=-mA/L\) and \(b=0\). At \(k=3\) we obtain
\[
 \begin{aligned}
 d+um^2+mv&=0,\\
 H d+U m^2+V mv+Wv^2&=0,\\
 H&=u(154s-462),& U&=7s^2-105s+126,\\
 V&=u(1650-110s),& W&=99s+1749 .
 \end{aligned}
\]
Substitution and multiplication by \(L^2\) give
\(m^2[H(AL-uL^2)+UL^2-VAL+WA^2]=0\).
The bracket is a polynomial in \(s\) with remainder
\(2s^2+3s+2\) modulo \(13,f\). Since 11 is invertible modulo
13, divisibility by \(f\) over the rationals would give zero
remainder there. Irreducibility forces \(m=0\) and hence \(d=0\),
a contradiction.

The [exact checker](verify_orevkov_square.py) recomputes all five
levels and the modular remainders. Its arithmetic is separate from
the geometric construction.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_square.py
~~~
