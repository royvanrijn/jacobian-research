# The genus-one start of the positive twist family

Use a [preferred quotient](WATSON_ENDPOINTS.md) of positive mod-two
Watson rank \(R\) with zero integer Watson Euler polynomial. Assume
the [Floer slope](FILLING_TRIANGLES.md) is nonzero and mirror so
that \(\lambda>0\) in coordinates with positive parallel crossing
at \(1\). Write \(K_n\) for the knot at odd integer test \(n\),
and \(L_n\) for the coherently oriented two-component link at
even \(n\). Assume **\(g(K_1)=1\)**.

Then \(\lambda=4\), and for every \(p\ge1\)
\[
 \begin{split}
   g(K_{2p+1})&=p+1,\\
   \dim_{\mathbb Q}\widehat{HFK}(K_{2p+1},p+1;\mathbb Q)
     &=\dim_{\mathbb Q}\widehat{HFK}(K_3,2;\mathbb Q)\ \ge 4 .
 \end{split}                                                     \tag{1}
\]
The same equality and bound hold over \(\mathbb F_2\). The rank
in Alexander grading \(p\) is at least as large in each field.
All these knots have the Alexander and Jones polynomials of
\(T(2,2p+1)\). Moreover \(N\ge24\), and **\(N\ge32\) if either
component of \(L_0\) is unknotted**. In particular at Watson ranks
24 and 28 the smaller-rank neighbor of a nonzero slope must have
genus at least two.

Thus a single such tangle cannot produce the [proposed positive
family](FLOER_SLOPE.md) even at higher ranks. We use its genus-one
start, without requiring the proposed graded formula, maximal
\(\tau\) at large twists, or a component hypothesis for (1).

## The first three knots

All parallel closures have the stated Jones substitution by the
[through coefficient](STRONG_INVERSION_JONES.md#recovering-the-shift-and-proving-the-criterion).
The two components in every even test have the same individual
knot types as at zero, since deleting one braid strand leaves
a trivial arc. Their quadratic Conway coefficients sum to zero
by [the component calculation (7)](WATSON_ENDPOINTS.md#the-component-knots).
Their linking number at test \(2j\) is \(j\).

In the pairing for \(K_1\) the rational curve contributes, up
to shifts, the group for \(T(2,1-\lambda)\) tensored with a
two-dimensional factor of Alexander width one. The coherent
orientation, tensor factor and torus width are explained in
[the rational calculation](FLOER_SLOPE.md#tracking-two-of-the-special-squares).
Since \(\lambda\ge4\) is divisible by four, its width
\(\lambda-1\) is at most \(2g(K_1)+1=3\). Thus \(\lambda=4\).
The corresponding contribution at \(-1\) has width five,
giving \(g(K_{-1})\ge2\).

Write \(H_n(t)\) for the unsigned Alexander dimensions over
\(\mathbb F_2\) at odd \(n\), and \(V_j=t^{j/2}+t^{-j/2}\).
Apply [Zibrowius, v3, Remark 2.18, Theorems 3.7 and 6.4 and
Figures 43–46](https://arxiv.org/pdf/1712.05050v3#page=70)
to two twists with the remaining positive crossing outside the
ball. The three tests are \(3,-1,1\), all knots. The graded
terms, each up to translation, have dimension polynomials
\[
           V_1H_3,\qquad V_1H_{-1},\qquad V_2 V_1H_1 .
\]
Indeed the gluing factor in Theorem 3.7 is \(V_1\) each time.
Only the two copies of the zero-twist module in the cone carry
the additional shifts \(\pm2\) in doubled units, giving \(V_2\).
This distinguishes the two roles of the letter \(V\) in the
triangle. By the filling formula
\[
             r(3)+r(-1)=(N-3)+(N+1)=2r(1).
\]
Thus the third term is the sum of the first two in dimensions,
including gradings with the triangle's translations. Its width
is five. Consequently \(g(K_3),g(K_{-1})\le2\).

The [concordance formula](V_SLOPE.md#integer-twists) gives
\(v(K_3)=-2\), so
\[
              2\le g_4(K_3)\le g(K_3)\le2
\]
by [Ozsváth–Stipsicz–Szabó, Theorem 1.11](https://arxiv.org/pdf/1407.1795v3#page=2).
As checks on normalization, \(v(K_1)=-1\) and \(v(K_{-1})=0\).
At \(K_1,K_3\), equality of \(-v\) with genus also forces \(\tau\)
equal to genus. Indeed the slopes of \(\Upsilon\) are bounded in
absolute value by genus, so equality at one forces linearity on
\([0,1]\), with initial slope \(-\tau\) by Propositions 1.4–1.6.
Both summands in the triangle have the full width and hence
the same center as the sum. Canceling \(V_1\) now gives
\[
                   H_3+H_{-1}=(t+t^{-1})H_1.                      \tag{2}
\]

For genus at most two, the Jones polynomial determines the entire
Alexander polynomial. Indeed write it as
\(1+b(t+t^{-1}-2)+c(t^2+t^{-2}-2)\). The Jones polynomial
determines \(1-4b=\Delta(-1)\) and \(b+4c=a_2\) by the
[derivative and specialization identities](BAND_FLOER.md#the-two-neighboring-knots).
Thus \(\Delta_{K_{\pm1}}=1\) and
\(\Delta_{K_3}=t+t^{-1}-1\). The Conway skein recurrence with
parallel orientations determines the Conway polynomial at each
new test from the preceding two. At zero it vanishes by comparing
the two one-crossing knots, so it agrees with the straight-tangle
answer throughout the integer family.

## The linking-one obstruction and propagation

At the last crossing of \(K_3\) the crossing change gives \(K_1\)
and the oriented resolution is \(L_2\). This is exactly the
[linking-one obstruction](LINKING_ONE.md). The component sum,
four-ball genus, genus jump and vanishing genus coefficient have all
been checked. Thus the rational and mod-two top ranks are at least
four.

Use [Ozsváth–Szabó, *Holomorphic disks and knot invariants*, (7),
(8), Theorem 10.2 and Proposition 9.2](https://arxiv.org/pdf/math/0209056)
over either field. For the intermediate links use the knotification
definition throughout. The sequences preserve the Alexander splitting.
For three successive tests with odd outer indices the middle link
term is unmodified. With even outer indices the middle knot is
tensored with a factor in Alexander degrees \(-1,0,1\) of dimensions
\(1,2,1\), respectively. This is the Borromean factor in (32).
Only its top Alexander line is needed. The field versions follow
from the same chain triangles, or by changing coefficients in the
finite free hat mapping cones.

Since the top indices of \(K_1,K_3\) are 1 and 2, the triangle
identifies the top group of \(L_2\) at 2 with that of \(K_3\),
and all groups above 2 vanish. Suppose \(L_{2p},K_{2p+1}\) both
have top index \(p+1\) with those same dimensions. The triangle
for \(L_{2p+2},L_{2p},K_{2p+1}\) gives top index \(p+2\) for
\(L_{2p+2}\) with the same rank, from the top line of the tensor
factor. The next triangle gives this index and rank for
\(K_{2p+3}\). This proves (1) by genus detection.
[Wang, v1, Theorem 1.1](https://arxiv.org/pdf/2612.31249v1)
gives the claimed next-to-top bound, even separately from each
top Maslov grading to the grading one lower.

## The rank cost at the negative neighbor

Let \(u,w\) be the mod-two top ranks of \(K_3,K_{-1}\), respectively.
Both are even, with \(u\ge4\) and \(w\ge2\). The coefficient
of \(t^2\) in (2) gives
\[
                              u+w=N/4 .                            \tag{3}
\]
Indeed \(H_1\) has rank \(N-1\) and the [diagonal matching](BAND_FLOER.md#the-alexander-polynomial-and-the-rank)
writes it as a sum of copies of \(T_0=t+2+t^{-1}\) with a single
central correction of \(-1\). This already gives \(N\ge24\).

Suppose \(w=2\). Use [the squares for the straight link](HFL_SQUARES.md)
in the parallel orientation, with centers \((x,y)\), and let
\(s=x+y\). There is no exceptional pair. By [the splitting
(2)](FILLING_TRIANGLES.md#two-orientations-of-the-straight-link)
the extreme total Alexander grading is 2 with exactly two classes.
Thus \(-1\le s\le1\) for the centers. Exactly two squares have
\(s=1\), and their signs are opposite since the Euler coefficient
there comes from \(\widehat{HFK}(K_{-1},2)\) with a common shift
and vanishes. At \(s=-1\) we have their central reflections with
unchanged signs.

We claim the two positive extreme centers coincide. With \(z=X/Y\)
the signed center polynomial has the form
\[
             Y A(z)+B(z)+Y^{-1}A(z^{-1}),
 \qquad A(z)=z^a-z^b,\qquad B(z)=B(z^{-1})
\]
for half-odd-integers \(a,b\). Setting first \(Y=1\) and then
\(X=1\) gives zero by the row and column balances. Eliminating
\(B\) gives
\[
                 (z-1)\big(A(z^{-1})-z^{-1}A(z)\big)=0 .
\]
Hence \(A(z)=z A(z^{-1})\). If its monomials were distinct,
each would be fixed separately by reflection of the exponent
about \(1/2\), impossible. Thus \(a=b\).

The two rational centers differ by \((1,1)\) up to order, by
the coherent \(T(2,4)\) calculation in the square description.
They therefore occupy the two extreme sums. The centers at sum
one coincide and the negative centers are their opposites, so
the positive ones are both \((1/2,1/2)\).

Now assume the component indexed by \(x\) is unknotted. If the
largest center coordinate \(x=A\) exceeds \(1/2\), all centers
there must have \(y=-A\). The extreme vertex column \(x=A+1/2\)
then has just two adjacent occupied positions. Forgetting the
other component in either direction has zero target there.
Both opposite unit maps would be isomorphisms, contrary to
[anticommutativity (2)](FLOER_NEIGHBORS.md#first-differentials-in-two-directions).
Only the unknot hypothesis on the **retained** component is used.
Thus \(x=\pm1/2\) at every center, which also forces \(y=\pm1/2\)
since the other centers have sum zero.

At vertex column \(x=1\) the two center heights must have equal
multiplicities by [the three-position argument (4)](FLOER_NEIGHBORS.md#excluding-a-nonzero-polynomial).
Indeed the middle dimension is the sum of the two ends, so both
matchings use only unit pairs, and anticommutativity bounds each
end by half the middle dimension. The two positive extreme centers
therefore force two squares at each of the four positions by
conjugation. This gives \(N/2=8\), contrary to (3). Thus \(w\ge4\)
when either component is unknotted, and \(N\ge32\).

For \(R\le28\) at least one component is unknotted by
[the component rank product bound](WATSON_ENDPOINTS.md#the-component-knots).
Since \(N\le R\), the genus-one start is impossible in this range.
Genus zero is already impossible by the rational width.
The unrestricted slope-four problem remains open. In particular
the filling rank function alone gives no upper bound of one for
\(g(K_1)\), and (1) permits higher top ranks.
