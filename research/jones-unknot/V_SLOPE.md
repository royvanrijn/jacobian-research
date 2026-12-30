# The concordance jump of all rational knot fillings

Assume a [preferred quotient](FILLING_TRIANGLES.md) with positive
mod-two Watson rank and zero integer Watson Euler polynomial.
Choose the sign of a test slope so that the parallel crossing at slope 1
is positive. For a rational slope \(s=p/q\), in lowest terms with
\(p\) odd, let \(K(s)\) be the knot filling and \(Q(s)\) the two-bridge
knot obtained by replacing the quotient tangle by two straight strands.
Write \(v=\Upsilon(1)\). Work over \(\mathbb F_2\).

With no rank bound or hypothesis on the component knots,
\[
 v(K(s))-v(Q(s))=
  -\operatorname{sgn}(\lambda)\,
   {\bf1}_{\min(0,\lambda)<s<\max(0,\lambda)}.                       \tag{1}
\]
The right hand side is zero at the meridian \(\infty\). In particular for every
integer \(p\),
\[
             v(K(2p+1))=-p-{\bf1}_{2p+1<\lambda}.                    \tag{2}
\]
Thus \(\lambda\) is the unique even integer for which the two adjacent
odd twists have equal \(v\). Every other step of two positive twists
decreases \(v\) by one. For **even denominator**, including the
meridian, the difference \(\tau(K(s))-\tau(Q(s))\) is the negative
of (1). In particular all \(K(1/(2j))\), \(j\ne0\), have
\(\tau=\operatorname{sgn}(\lambda)\) on the side of a nonzero
\(\lambda\), and \(\tau=0\) on the other side or when \(\lambda=0\).

## The parity of the surviving diagonal

For a knot \(X\) unknotted by one arbitrary rational replacement,
let \(r=\dim\widehat{HFK}(X)\). Then
\[
           \Delta_X(-1)\equiv (-1)^{v(X)}r\pmod4.                  \tag{3}
\]
Use the normalized symmetric Alexander polynomial. By
[Eftekhary, v1, Definition 1.1, Theorems 1.2 and 2.2, §4 and
Proposition 4.1](https://arxiv.org/pdf/2203.09319v1)
the primed torsion order is at most one. For a band to the unknot,
[Gong–Marengon, v2, Corollary 1.9](https://arxiv.org/pdf/2010.06577v2)
suffices. As in [the linear differential argument](BAND_FLOER.md#the-two-first-differentials),
the reduced unoriented complex has differential
\(U(v_1+w_1)+O(U^2)\), and \(v_1+w_1\) has homology of dimension one.
It preserves the diagonal \(d=M-A\), so there is exactly one
odd-dimensional diagonal. Its value is \(v(X)\). To see this,
use [Ozsváth–Stipsicz–Szabó, v3, §3 and Proposition 4.9](https://arxiv.org/pdf/1407.1795v3)
at parameter one, with polynomial coefficients, grading \(M-A\)
and disk weight \(U^{n_w+n_z}\).
A homogeneous nontorsion cycle \(z\) of maximal degree represents
a nonzero class modulo \(U\) in the homology of \(v_1+w_1\).
Otherwise we could subtract \(U^{-1}\partial y\) for a homogeneous
lift \(y\) of a preimage, leaving a cycle divisible by \(U\).
The subtracted cycle is torsion in homology, so dividing the
remaining cycle by \(U\) gives a nontorsion class of larger
degree. The linear homology has dimension one, and is necessarily
on the odd-dimensional level, proving the assertion.

Every other diagonal has even dimension. Replacing its sign in the
Euler sum for \(\Delta_X(-1)\) by \((-1)^{v(X)}\) changes that sum
by a multiple of four. This proves (3).

If the replacement is proper, preserving endpoint matching, the
unprimed bound of the same Theorem 1.2 also gives torsion order at
most one for the one-variable vertical complex. Thus \(v_1\) has
one-dimensional homology. The unique vertical survivor is on the
same odd diagonal, in degree \(M=0,A=\tau(X)\) by the filtration
definition of \(\tau\) in
[Ozsváth–Szabó, p. 616](https://arxiv.org/pdf/math/0301149#page=2),
over our field as in the proof of Proposition 1.6 of the cited
\(\Upsilon\) paper.
Consequently \(v(X)=-\tau(X)\). Replacing a rational filling with
odd numerator by the meridian is proper exactly for even denominator,
by the mod-two slope classification.

Both \(K(s)\) and \(Q(s)\) are taken to the unknot by meridional
replacement. The [through coefficient](STRONG_INVERSION_JONES.md#recovering-the-shift-and-proving-the-criterion)
gives identical Jones
polynomials, hence identical values of \(\Delta(-1)\) by
[the skein specialization](BAND_FLOER.md#the-two-neighboring-knots).
By [the filling ranks](FILLING_TRIANGLES.md#the-meridional-pairing),
their respective ranks are \((N-|\lambda|)|q|+|p-\lambda q|\)
and \(|p|\). Since \(4\mid N,\lambda\), these odd ranks are
congruent modulo four unless \(p\) and \(p-\lambda q\) have
opposite signs, in which case they are negatives modulo four.
By (3), the difference \(v(K(s))-v(Q(s))\) is odd exactly in
the open interval in (1).

## Integer twists

For \(n=2p+1\), the two-braid Conway recursion gives
\(\Delta_{Q(n)}(-1)=(-1)^p n\), including negative \(n\)
by mirroring. Thus (3) and \(r\equiv |n-\lambda|\pmod4\)
give \(v(K(n))\equiv p+{\bf1}_{n<\lambda}\pmod2\).

Resolve one of the \(|n|\) crossings by the meridional smoothing.
This nonorientable saddle takes \(K(n)\) to the unknot, with
normal Euler number \(2n\). Indeed, use
[Ozsváth–Stipsicz–Szabó, v1, Lemma 4.3 and the single-band inequality in the proof of Theorem 1.1, p. 21](https://arxiv.org/pdf/1508.03243#page=15)
with the incoming knot the diagram before resolution. The formula
is the incoming writhe minus the outgoing writhe plus the sign
of the resolved crossing. In the braid box, the remaining
\(|n|-1\) crossing signs reverse. Outside, reversing one strand
preserves the writhe because the signed sum of mixed crossings
is twice the linking number in the straight closure, zero.
This gives \(n+(n-\operatorname{sgn}(n))+\operatorname{sgn}(n)=2n\).
The one-band bound therefore gives
\[
                        |v(K(n))+n/2|\le1/2.
\]
Only \(-p,-p-1\) are available, and parity proves (2).
For the straight tangle the same argument gives the formula with
\(\lambda=0\). Subtracting proves (1) at every odd integer.

## Farey propagation

Take two finite knot slopes \(p/q,r/u\), with positive denominators
and \(|pu-qr|=1\). Their fillings are related by a nonorientable
saddle. To see the crossing picture, use the standard half-twists
of adjacent endpoints acting on slopes by the elementary integral
shears. Indeed the lift of either half-twist to the branched
torus is a Dehn twist on the preimage of the joining arc.
The two arcs can be chosen with lifts the coordinate circles,
so these twists add one basis element to the other up to sign.
Since the primitive vectors form a lattice basis up to sign,
a product of these shears takes the crossing and meridional smoothing
at \(1,\infty\) to the two chosen slopes. This follows by the Euclidean
algorithm, choosing vector signs to give determinant one. Apply
the twists in a collar outside the crossing ball, so the two
rational tangles still have diagrams differing at a single resolution.
The resolution is unoriented because both closures are knots.

For the same two slopes the saddle for the straight tangle has the
same normal Euler number. In the crossing picture all signs outside
the quotient tangle agree between the two versions since endpoint
connectivity agrees. In each diagram the total contribution of mixed
crossings inside the quotient tangle is zero in either orientation.
Its self-crossings have fixed signs before and after the saddle,
so they cancel from the writhe difference. Lemma 4.3 applies
again. By that single-band inequality the two \(v\)-increments are therefore within
\(1/2\) of the same number. Their difference has absolute value at
most one.

No even integer \(k\) lies strictly between these two finite slopes.
Otherwise the two distances to \(k\) would be at least \(1/q,1/u\),
whose sum exceeds \(1/(qu)\). Thus the difference in (1) has
constant parity on the edge, so it is constant.

Finally, every finite knot slope of denominator \(q>1\) has such a
neighbor with smaller positive denominator. Take \(1\le u<q\)
with \(pu\equiv 1\pmod q\), put \(r=(pu-1)/q\), and use
\(r/u\) or \((p-r)/(q-u)\). Both have determinant of absolute
value one with the original slope, and exactly one has odd
numerator. Descent ends at an odd integer, proving (1).
The meridian is immediate. The assertion for full twists uses
that \(Q(1/(2j))\) is the unknot.

These formulas determine a concordance obstruction without
restricting the Alexander polynomial away from its determinant
specialization. They do not by themselves exclude a nonzero slope.
