# Equal-pair angular untwisting and its fragmentation limit

Suppose each circular slice of a planar partition has three
consecutive arcs with widths \((1-2b(t),b(t),b(t))\).
At every positive correlation, a common center for label 1 and
a common cyclic order maximize stability among these partitions
with the same widths. There are balanced widths of this form for
which a partition with a fragmented label achieves strictly greater
stability for \(0<r\le1/500\).

## Untwisting consecutive arcs

Use angular coordinates in turns. Fix two radii with narrow widths
\(b,c\in[0,1/2]\), set \(\delta=|b-c|/2\), \(s=(b+c)/2\),
and let \(f\) be the overlap of centered arcs of widths \(b,c\)
at relative angle \(x\). It is even and periodic. On \([0,1/2]\)
it equals \(\min(b,c)\) up to \(\delta\), decreases linearly to
zero at \(s\), and is then zero.

For the same cyclic order the combined overlap for labels 2 and 3
as a function of angle is \(g_\delta(x)=f(x+\delta)+f(x-\delta)\).
It is even and nonincreasing on \([0,1/2]\). In the second term,
\(x-\delta<0\) occurs only in the plateau. In the first, wraparound
cannot activate the support before \(x=1-s-\delta\ge1/2\).
Consequently its pairing with an even nonincreasing kernel is
maximized at zero relative rotation. The label-1 overlap has
the same monotonicity. For centered arcs of arbitrary lengths,
add the line overlap at separations \(x\) and \(1-x\).
For \(0<x<1/2\), a positive derivative in the wraparound
contribution can occur only where the direct contribution
is decreasing with slope \(-1\), so their sum is nonincreasing.

For opposite cyclic orders the two-label overlap has the form
\(f(x+s)+f(x-s)\). The shorter separation of the two centers is
\(\min(b+c,1-b-c)\ge |b-c|\).
The sum of two translates of \(f\) becomes less concentrated as
their circular separation increases. For smooth convex \(\Phi\)
and nonnegative \(u,v\), use
\[
 \Phi(u+v)-\Phi(u)-\Phi(v)+\Phi(0)
     =\int_0^u\int_0^v\Phi''(a+b)\,da\,db .
\]
Apply it to the translates and integrate over the circle.
The mixed term is an average of overlap measures of level arcs,
which decrease in their separation. Approximate
\(\Phi(z)=(z-\lambda)_+\) by smooth convex functions.
The maximum integral of a nonnegative function \(g\) over sets
of mass \(m\) equals \(\inf_\lambda[m\lambda+\int(g-\lambda)_+]\).
Thus the decreasing rearrangement of the opposite-order overlap
has no larger integral on any centered arc than \(g_\delta\).
Layer cake against the even decreasing Gaussian angular kernel
bounds its pairing by the same-order pairing at zero.
These bounds are attained for every radial pair simultaneously.

## A balanced fragmented competitor

Set \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\) and
\(T=\log(19/15)\), so \(\nu([0,T])=4/19\).
Use \(b=1/12\) inside and \(b=2/5\) outside. Then
\(\int b\,d\nu=1/3\).
Keep the maximizing untwisted consecutive partition on the
outer slices. On each inner slice take labels 2 and 3 as disjoint
arcs of width \(1/12\) centered at angles \(\pm5\pi/6\) in radians.
Their complement is label 1. The corresponding consecutive
inner centers are \(\pm11\pi/12\).

Let \(m_0=\int_0^T\sqrt t\,d\nu(t)\),
\(m_1=\sqrt\pi/2-m_0\),
\(A=m_0\sin(\pi/12)/\pi\), and \(B=m_1\sin(2\pi/5)/\pi\).
For inner angles \(\pm(\pi-\theta)\) the first Hermite weight is
\[
 W_1(\theta)=12\big(A\cos\theta+B\cos(2\pi/5)\big)^2
            +4\big(A\sin\theta+B\sin(2\pi/5)\big)^2 .
\]
The first angular moment of an arc is its center phase times
\(\sin(\pi b)/\pi\). The three angular moments sum to zero.
Multiply by the radial factor \(\sqrt{2t}\), integrate, and square
the three planar centroid norms to obtain the formula.
The directed checker verifies \(W_1(\pi/6)-W_1(\pi/12)>7/5000\).
Each ordinary balanced partition has Hermite mass \(2/3\) above
the constant, and each higher degree contributes at most \(r^2\)
times its mass. The fragmented partition beats the best consecutive
partition at these same widths by more than
\(7r/5000-2r^2/3\ge r/15000\) for \(0<r\le1/500\).

[Directed first-energy checker](check_three_cell_equal_pair_untwisting.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_equal_pair_untwisting.py
