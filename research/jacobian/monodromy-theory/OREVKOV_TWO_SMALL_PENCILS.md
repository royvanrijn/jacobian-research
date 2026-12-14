# Two small Orevkov profiles and their pencils

**Theorem (two profile exclusions).** Neither C nor D in the table
below can be the actual boundary data of a complex plane Orevkov map.
The [integer calculation](OREVKOV_SMALL_BOUNDARY_DATA.md) identifies
these profiles. The proof here starts with their geometric meaning,
without assuming that the integer system classifies all maps.

We follow the compactification method of [Adachi II, §§3–5](sources/adachi-2612.01005v1.pdf)
at twelve sheets. The resulting plane chart has a quartic double
cover pencil. At fourteen sheets we specialize the proof of
[Adachi IV, Theorem 4.9 and Proposition 6.3](sources/adachi-2612.01169v1.pdf).
In that case a simple pole on a genus-one curve suffices.

## Input and local calculations

Use [Adachi I, Definitions 2.10 and 5.17](sources/adachi-2612.00809v3.pdf)
and the notation of the integer calculation. In both rows
\(m=i_D=i_2=k_D=k_2=1,\ i_\Lambda=2,\ d_R=2\).

| Profile | \(N\) | \(n\) | \(d_H\) | \(n_1,m_1\) | \(n_2,m_2\) | \(d_D,d_2,d_Q\) | \(k_R,i_Q,k_Q\) | \(t_1,t_Q,L,p_2\) |
|---|---:|---:|---:|---|---|---|---|---|
| C | 12 | 2 | 1 | 2,6 | 1,8 | 5,7,44 | 3,4,2 | 2,11,1,26 |
| D | 14 | 4 | 3 | 1,14 | 2,4 | 13,3,44 | 7,8,6 | 1,11,2,34 |

In particular the unique dicritical \(B\) has degree one over the
branch curve. The unique lift \(T\) over \(L_1\) has restriction
partitions \(2^{k_R}, (1,d_D), (i_Q,1^{k_Q})\) at the three marked
points. The distinguished lift \(V\) over \(L_2\) is totally ramified
at the connector, with partitions \((1,d_2)\) and \((2,1^{m_2-2})\)
at the other two points. The indices transverse to these curves are
\(n,n_1,n_2\) on \(B,T,V\), respectively. These are hypotheses on
actual data, including the incidence of the marked points.

We detail the fan computations using the proofs of
[the affine description](OREVKOV_BOUNDARY_REDUCTION.md#the-affine-part),
[the coordinate construction](OREVKOV_BOUNDARY_REDUCTION.md#coordinates-on-the-target)
and [the lattice description](OREVKOV_BOUNDARY_REDUCTION.md#lattices-of-the-covers).
The arguments there before substituting the series parameters use
only the one dicritical, the two characteristic pairs and the local
cover indices. In particular the compactified source can be taken
smooth, with a tree of rational curves. Over the affine target it
has just \(B\) and the minimal contracted chain \(H\), empty in C.
Use the affine target coordinates in the construction and denote their
pullbacks by \(P,Q\).

The smaller first determinant is two. Thus the distinguished rays
in the two fans are \(w=(d_D,d_D-2)\) and \(W=(d_2,44)\), respectively.
The outer rays are \(c=(-1,-1), b=(0,1)\) in the first fan, and
\((1,0),b\) in the second. The signed pole orders of \(P,Q\) on a
lifted ray \((i,j)\) are \(i,i-j\) in the first fan and \(d_D i,2i\)
in the second. Lifted rays are primitive in the covering lattice.
We list the interiors of regular subdivisions after removing surplus
curves. Consecutive determinants are the lattice index, and the sum
of the neighbors is the middle vector multiplied by the negative of
the self-intersection. Changes of subdivision are made through a
common refinement, never modifying the original affine source.
Interior rays of positive \(Q\)-pole order can be removed between
regular cones preserving the morphism to the \(Q\)-line, as all
contracted curves map to infinity. We retain the diagonal on the
\(b\) side throughout this step. The cone from the lifted diagonal
to \(b\) is already regular.

* From \(c\) to \(n_1w\) there is no interior. The unramified
  outer vector belongs to the lattice and the determinant is the
  full local index \(2n_1\). From \(n_1w\) to \(b\) the two lattices
  have \(I\mid i\) for \(I=n_1,n_1d_D\) since \(b\) is unramified.
* The main connector from \((n_1,0)\) to \(n_2W\) has index
  \(n_1i_Q=n_2m_2=8\). In C its lattice has \(4\mid j\) and
  \(i\equiv j/4\bmod 2\). Indeed projection to \(j\) has image
  \(4\mathbb Z\) and the lattice contains \((7,44)\). In D it has
  \(8\mid j\).
* At the crossing with the branch curve the local index of the
  component containing \(B\) is \(n\), by degree one. In order
  coordinates for \(L_2\) and the branch the end rays are
  \((n_2,0),(0,n)\). They give a regular cone in C. In D the
  lattice has basis \((2,0),(1,2)\) by the index and primitivity
  of both ends. Retain the single interior \((1,2)\), called \(M\).
  The pole order of \(Q\) there is \(2d_2=6\) since it has order
  \(2d_2\) on the target \(L_2\) with unit coefficient at the
  crossing.
* Toward \(b\) from \(n_2W\) the lattices have \(I\mid i\) for
  \(I=n_2,n_2d_2\). The latter cone is regular without interiors.
  In the former, the interiors appear below.

Here is why the other connectors contribute no retained curves.
Their local indices at \(T\) are \(n_1\), hence one in D. In C,
a lattice of index two with first primitive ray \((2,0)\) has
\(i\equiv 0\) or \(i\equiv j\bmod 2\). Neither contains \(W=(7,44)\).
Thus each remaining point at the connector lies on a lift of \(L_2\)
of transverse index two and has restriction index one. Such a lift
is unramified over the branch crossing, since \(B\) is already
accounted for, and away from the three special points by the
transverse disk description. It could ramify only over the \(b\)
side, so its restriction degree is one by Riemann–Hurwitz. The same
argument applies to the index-one sheets in D. To check the gluing, remove the axes of the second fan.
Along the annulus on \(L_2\) joining the two chains, the meridian of
the transverse branch at the remaining puncture acts trivially on
each extra sheet. Indeed the only ramification over that branch is
on \(B\), attached to the distinguished lift. The cover therefore
extends across the deleted branch on those sheets. The two chains
and this filled annulus give the same two-circle calculation as for
one fan. Thus the lattice agrees on both sides. It has index \(n_1\)
and contains \(b\), hence is given by \(n_1\mid i\). The regular cone from \((n_1,0)\) to \(b\) now removes the
whole extra sheet of exceptional curves.

## Twelve sheets

The nonempty interiors in C are as follows.

| Ends | Interior vectors |
|---|---|
| \(2w,b\), index 2 | \((8,5),(6,4),(4,3),(2,2)\) |
| \(2w,b\), index 10 | \((10,7),(10,8),(10,9),(10,10)\) |
| \((2,0),W\) | \(R=(1,4), U=(4,24)\) |
| \(W,b\), index 1 | \(E_3=(3,19), E_2=(2,13), E_1=(1,7)\) |

The two first arms each have three \((-2)\)-curves of \(Q\)-pole
orders \(3,2,1\), followed by a horizontal curve. Call these last
curves \(O,S\), of squares \(-2,-1\) and \(P\)-pole orders \(2,10\)
respectively. The chain
\(T,R,U,V,E_3,E_2,E_1\) has \(Q\)-pole orders
\(4,2,8,14,6,4,2\). The squares of \(R,U,E_3,E_2,E_1\) are
\(-6,-2,-3,-2,-2\). Intersection with the polar fiber gives
\(4T^2+3+3+2=0,\ 14V^2+8+6=0\).

Contract \(V,U,E_3,E_2,E_1\) in order. Each has square \(-1\)
at its turn. For clarity, contracting a curve \(C'\) adds
\((A C')(A' C')\) to the intersection of two surviving curves,
also for \(A=A'\). Initially \(B\) meets \(V\) transversely away
from its two neighbors. After contracting \(V\) it meets \(U,E_3\)
once each. After \(U\) it meets \(R\) once and \(E_3\) twice.
Each subsequent contraction adds two to \(BR\) and passes the
intersection two to the next tip if present. Thus \(R^2=-2\),
\(BR=7\) at one point away from \(T\), and the image of \(B\)
there has multiplicity two, its intersection with the last
exceptional curve before contraction.

### A ruled surface

Call this surface \(X\). The infinity fiber \(F\) of \(Q\) consists
of \(4T+2R\) and the two arms with multiplicities \(3,2,1\),
all of square \(-2\). The other boundary curves are \(S,O,B\).
The sections \(S,O\) give connected fibers and \(K_X F=0\) gives
genus one by adjunction. The eleven boundary curves freely generate
the Picard group by the trivial Picard group and constant units of
the open affine plane. Thus \(K_X^2=-1\).

By the [surface argument](OREVKOV_BOUNDARY_REDUCTION.md#surface-facts)
there is a vertical \((-1)\)-curve \(G\). It lies off \(F\).
After its contraction the new surface has canonical square zero
and canonical class minus a fiber, by the same argument. Hence
\(K_X\sim-F+G\). Adjunction gives \(GS=0,\ GO=1\). Off \(F\)
the divisor of \(dP\wedge dQ\) is
\[
                        B-11S-3O .
\]
Indeed the form has no zero or pole on the original affine plane,
the normal ramification at \(B\) is two and \(Q\) is a parameter on
each section. Intersecting with \(G\) gives \(-1=BG-3\), so \(BG=2\).
On the contracted surface both sections now have square \(-1\).
The image of \(B\) meets \(O\) with intersection two and misses \(S\).

Contract each section followed by its three arm components, starting
at the tip. They are successively smooth rational curves of square
\(-1\). On the resulting rational surface \(Z\) of Picard rank two,
\[
       T^2=0,\quad R^2=-2,\quad TR=1,\quad BT=2,\quad BR=7 .
\]
Indeed the intersection two with \(O\) passes down the arm to \(T\).
The point of multiplicity two on \(R\) has not changed. The polar
divisors of \(Q,P\) are respectively \(4T+2R,\ 10T+5R\), read
off from the retained rays. The only other component of the divisor
of \(dP\wedge dQ\) is \(B\), with coefficient one.

Here are coordinates on \(Z\). The restriction sequence for \(T\)
and \(H^1(\mathcal O_Z)=0\) give a base point free pencil with member
\(T\), section \(R\) and connected fibers. Every fiber is irreducible
and reduced. Otherwise some component misses the section and has
intersection zero with both \(T,R\), impossible since they span the
numerical classes and an ample divisor has positive degree on it.
Adjunction gives smooth rational fibers. Take \(x\) on the base with
pole at \(T\) and zero at the fiber through \(B\cap R\). Use
\(H^1(\mathcal O_Z(2T))=0\), by the restriction sequences for \(T,2T\),
to lift a nonzero constant on \(R\) to a section of
\(\mathcal O_Z(R+2T)\). Dividing by the section of divisor \(R+2T\)
gives \(y\). On each finite fiber it has one simple pole at the
section, so is an affine coordinate off it. At infinity \(y/x^2\)
works in the same way. These coordinates give the two product charts
off \(R\), since the respective fiberwise degree-one maps to the
projective line are isomorphisms (proper quasi-finite and birational
onto a smooth surface).

### Polynomial contradiction

Thus \(Z\setminus(R\cup T)\) has coordinates \(x,y\) with weights
\(1,2\) for the pole along \(T\). The pole is exactly the weighted
degree, by the coordinate \(y/x^2\) on \(T\). Completing the square
and rescaling gives
\[
                     t=Q=y^2-p(x)
\]
with \(p\) monic quartic. In detail the quadratic coefficient is
constant and nonzero by the pole on \(R\). The general \(Q\)-fiber
on \(Z\) meets \(T\) in the two distinct arm attachment points,
once each. Indeed it meets the two sections once before their
contractions, misses the arms, and its intersection number with
\(T\) on \(Z\) is two. The leading quadratic in \(y/x^2\) therefore
has distinct roots. This gives degree four after completing the
square and permits rescaling \(x\) fixing zero. At each of the two
points \(x\) has a simple pole on the general fiber. At the point
from \(O\), \(P\) restricted to this fiber has pole order at most two,
as seen before contracting the section. A general fiber avoids the
center of the contraction of \(G\).

Put \(J=P_x t_y-P_y t_x\). On the affine chart its divisor is
exactly \(B\) restricted there. On a general ruling fiber it has
two zeros counted with multiplicity, so \(\deg_y J=2\). Write
\(J=j_2(x)y^2+j_1(x)y+j_0(x)\). At \(R\) over finite \(x\),
the local equation of the closure in coordinate \(z=1/y\) is
\(j_2+j_1z+j_0z^2=0\), since there is no component at \(z=0\).
Hence \(j_2=c x^7\) for \(c\ne0\) by \(BR=7\) at \(x=0\).
The fiber \(x=0\) already meets \(B\) with multiplicity at least
two on \(R\), so cannot meet it in the affine chart.

Reduce powers of \(y\) by \(y^2=t+p\). The weight bound on \(P\)
gives uniquely
\[
 P=A(x,t)+yC(x,t),\qquad C=C_0(x)+C_1(x)t+C_2t^2
\]
with constant \(C_2\ne0\) by the pole of order five on \(R\).
The chain rule gives
\[
 J=2y A_x+2(t+p)C_x+p'C .
\]
The odd part forces \(A_x\) independent of \(t\), and the coefficients
of \(t^2,t\) in the even part give
\[
 2C_1'+p'C_2=0,\qquad 2C_0'+2p C_1'+p'C_1=c x^7.
\]
Thus for constants \(a,b\),
\[
 C_1=a-\tfrac12 C_2 p,\qquad
 C_0=\tfrac{c}{16}x^8+\tfrac38 C_2p^2-\tfrac a2p+b .
\]
Expand at the point from \(O\) for general fixed \(t\), using
\(y=\pm\sqrt{p+t}\) at infinity. Each coefficient of \(x^k\) for
\(k>2\) must vanish identically as a polynomial in \(t\).
Taking its linear term and using that the coefficient of \(t\) in
\(A\) is constant shows that
\(\sqrt p\,C_1+C_0/(2\sqrt p)\) has pole order at most two.
Multiplying by \(2\sqrt p\) gives
\[
             \deg_x\bigl(\tfrac c{16} x^8-\tfrac58 C_2 p^2
                                  +\tfrac32 a p+b\bigr)\le4 .
\]
Comparing degrees eight through five gives \(c=10C_2\) and
\(p=x^4+\text{constant}\). Now \(dt=0\) at \((0,0)\). This forces
\(J(0,0)=0\), contrary to the absence of affine points of \(B\)
on \(x=0\). This excludes C.

## Fourteen sheets

Here the nonempty interiors, before dropping the long first arm, are

| Ends | Interior vectors |
|---|---|
| \(w,b\), index 1 | \(A=(7,6), A'=(1,1)\) |
| \(w,b\), index 13 | \((13,12),(13,13)\) |
| \((1,0),2W\) | \(C_j=(j,16j-8),\quad 1\le j\le5\) |
| \(2W,b\), index 2 | \(U_2=(4,59), U_1=(2,30)\) |

There is also \(M\) at the branch crossing, as computed above.
The first arm has squares \(-2,-7\), and the second has squares
\(-2,-1\). On both arms the \(Q\)-pole orders are \(1,0\).
The general zero divisor of \(Q-c\) meets the last curve on each
arm once by intersection with the poles. It can meet the rest of the
boundary only on \(B\), since \(Q\) is a morphism and the contracted
tail \(H\) maps to a point. Contract the second arm starting at its
end. The resulting smooth surface \(X\) may have a base point for
\(Q\). The image \(Z_c\) of the general zero divisor meets \(T\)
once at the former attachment point by the blow-down formula,
away from \(A,C_1\). It misses the other polar components.

The squares along the connector are \(-3,-2,-2,-2,-2\), and
\(U_2,U_1,M\) have square \(-2\). The signed orders give
\[
  (Q)_\infty=2G+A,\qquad
  G=T+\sum_{j=1}^5 j C_j+6V+4U_2+2U_1+3M .
\]
In particular \(1=Z_c T=2T^2+2+1\) and
\(0=Z_c V=12V^2+10+8+6\), so \(T^2=-1,\ V^2=-2\).
Consequently \(G\) has intersection zero with each of its components,
\(GA=1\), and \(K_X G=0\) by adjunction.

For the pencil step compare IV, Lemmas 4.4–4.7. Blow down \(T\).
The image \(G'\) has just one smooth component of multiplicity one
at the center, the image of \(C_1\), and pulls back to \(G\).
The images of \(Z_c\) and \(A\) meet \(G'\) only at that center
with intersection one, so their restrictions there define the same
Cartier divisor on \(G'\). This also holds on the whole possibly
nonreduced \(G'\), since both miss the rest. The difference of their
pullbacks is \(Z_c-A\), since both originally met \(T\) once.
Thus \(\mathcal O_G(2G)\) is trivial.

In fact \(\mathcal O_G(G)\) is trivial. On the reduced tree it is
trivial by degree zero on each rational curve, rescaling the
trivializations successively at the nodes. The kernel of restriction
on Picard groups is a complex vector group. Indeed the kernel sheaf
on units is \(1+\mathcal I\) for the nilpotent ideal of the reduction,
identified with \(\mathcal I\) by the finite logarithm. Global units
on the reduced connected projective tree are constants and lift, so
the Picard kernel is \(H^1(G,\mathcal I)\). This rules out two-torsion.

Lift a trivializing section to \(\mathcal O_X(G)\) using rationality
and \(H^1(\mathcal O_X)=0\). Together with the section cutting out
\(G\) it gives a base point free pencil with member \(G\) and section
\(A\). Its general member is smooth and connected by generic smoothness
and Stein factorization, and has genus one by \(G^2=K_XG=0\).
Yet \(Q\) on this member has just one simple pole, at its intersection
with \(A\). Indeed the member misses \(G\), and its point on \(A\)
is general because \(A\) is a section. A degree-one function would
make this curve rational. This excludes D.

## Scope of the calculation

The two exclusions concern the marked boundary data in the table.
They do not exclude every map with the corresponding component
degrees. The [arithmetic checks](verify_orevkov_boundary_data.py)
verify the rows and the ray computations. The geometry and the
passage from a general fiber to the polynomial identity are written
arguments.
