# Integer twists at nonzero Floer slope

Assume the [preferred quotient hypotheses](WATSON_ENDPOINTS.md) with
positive Watson rank and zero integer Watson Euler polynomial. Suppose
\(N=16\) in the [Floer filling formula](FILLING_TRIANGLES.md) and both
components of the straight link are unknots. These conditions hold
at Watson ranks 16 and 20. Use \(\mathbb F_2\) throughout.

Here we consider **nonzero** Heegaard Floer slope, necessarily
\(|\lambda|=4\) by the [square calculation](HFL_SQUARES.md).
Write \(K_n\), for odd \(n\), for the closure using \(n\) crossings
on parallel strands, positive for \(n>0\). Mirror if necessary so
that \(K_1\) is the knot of smaller Floer rank, 15. Use \(D,E\)
for the even and odd diagonals of [the straight link](FLOER_NEIGHBORS.md).
Then
\[
  E=-1,\qquad
  \tau(K_{2p+1})=g_4(K_{2p+1})=g(K_{2p+1})=p+1 \qquad(p\ge0),        \tag{1}
\]
where \(\tau\) denotes the knot Floer concordance invariant.
In particular \(K_1\) has genus one and \(K_{-1}\) has genus two.
For \(p\ge2\) we obtain the full graded dimensions on the positive side.
\[
 \sum_{M,A}\dim\widehat{HFK}_{M,A}(K_{2p+1})\,t^A Z^{M-A}
 =Z^{-p}I_{p-2}+Z^{-p-1}T_p+Z^{D-p}(T_p+T_{p-1}),                  \tag{2}
\]
where
\[
 I_i=\sum_{a=-i}^i t^a,\qquad T_i=t^i+t^{-i}+t^{i+1}+t^{-i-1}.
\]
In particular \(\Upsilon_{K_{2p+1}}(1)=-p\) for \(p\ge2\), although
the initial slope of \(\Upsilon\) is \(-p-1\).
The argument uses arbitrarily large twists to decide which end
of one small group of generators must survive the vertical
filtration. It does not impose a cutoff on \(|D-E|\).

## Tracking two of the special squares

Use [Zibrowius, v3, Remark 2.18, Theorems 3.7 and 5.9](https://arxiv.org/pdf/1712.05050v3#page=63)
with the [meridional pairing conventions](FILLING_TRIANGLES.md#the-meridional-pairing).
For any knot filling the pairing includes a tensor factor
\(V_1=t^{1/2}+t^{-1/2}\) in ordinary Alexander units, on a
single diagonal. Write \(V_j=t^{j/2}+t^{-j/2}\).
An integer test paired with the single rational curve gives,
up to shifts, the pairing for the two-strand torus knot or link
whose braid exponent has magnitude \(|n-4|\). Indeed the rational
component is an integer tangle with the same endpoint matching,
and gluing the two integer tangles adds their signed twists,
with cancellation at test 4. In the parallel orientation this is
a coherent braid closure.

In particular the rational contribution at \(-1\), including
\(V_1\), has Alexander width 5. The torus knot \(T(2,\pm5)\)
has Alexander polynomial of width four and adding the tensor
factor increases this by one. Here and below the symmetric
polynomial of \(T(2,\pm(2i+1))\) is \((-1)^i I_i(-t)\), by the
Conway skein relation on the last crossing, with initial values
zero and one for the straight unlink and the one-crossing unknot.
Thus \(g(K_{-1})\ge2\), and the [neighboring genus pair](FLOER_NEIGHBORS.md#orientation-and-knot-gradings)
gives the claimed genera at \(\pm1\).

At the straight test, of the eight unit squares in the link group,
the two contributed by the rational curve have centers
\((1/2,1/2)\) and \((-1/2,-1/2)\). Indeed their displacement is
\((1,1)\) by the [coherent torus link calculation](HFL_SQUARES.md#the-graded-squares),
and these are the only such two positions in the small rectangle.
They lie on a common diagonal, say \(a_0\). On that diagonal the
other two squares have centers summing to zero in the total
Alexander coordinate, individually. Call the vertical special curves
giving these two squares group A. The four remaining special squares
are group B, on the other diagonal.

For an integer test \(n\), write \(a_n,b_n,c_n\) for the diagonals
of group A, group B and the rational contribution respectively,
in \(d=M-A\) for the knots. Here \(A\) in \(M-A\) denotes the Alexander
grading. These are well-defined for odd \(n\). The
[intersection counts](FILLING_TRIANGLES.md#the-meridional-pairing)
give dimensions \(4,8,|n-4|\) respectively in knot units, i.e.
half the pairing dimensions. We have
\[
  b_n-a_n=b_0-a_0,\qquad
  c_n-a_n=\begin{cases}
           0 & n<4,\\
           \eta & n>4,
          \end{cases}
             \qquad \eta\in\{1,-1\}.                               \tag{3}
\]

For (3) use [Kotelskiy–Watson–Zibrowius, v3, pp. 2–3,
Definition/Lemma 4.17, Corollary 4.18 and Theorem 4.19](https://arxiv.org/pdf/2105.06308v3#page=21).
The relative diagonal between pairings with two vertical curves
is independent of the test by the equal-slope case of transitivity.
For the rational and vertical curves the relative diagonal is
constant on each of the two intervals cut out by their slopes,
and changes by one between the intervals. Explicitly let \(s,r,h\)
denote a test, the rational curve and one vertical curve, using
the authors' \(\delta\). For the decreasing order \((s,h,r)\),
\(\delta(s,r)-\delta(s,h)=\delta(h,r)\). For the opposite cyclic
order the difference is \(-\delta(r,h)=\delta(h,r)-1\).
The authors' \(\delta\) is the negative of \(d\), and we retain
both signs to allow either slope convention. At the zero test
the rational and group A diagonals coincide by construction.
At test 1 the rational contribution and group A together give
the unique odd-dimensional diagonal. By the
[central correction rule](FLOER_NEIGHBORS.md#orientation-and-knot-gradings)
for the smaller positive knot this is \(E\), while group B is
at \(D\). In particular
\[
                        b_n-a_n=D-E.
\]

## Alexander support in the twist triangle

For \(n=2p+1\ge3\), apply
[Zibrowius, v3, Theorem 6.4, Figures 43–46 and proof, pp. 70–72](https://arxiv.org/pdf/1712.05050v3#page=70)
to group A alone. The triangle applies to this summand because
the displayed cone equivalence is on the test modules before
pairing. Pairing with a direct sum of peculiar modules splits the
cone and its maps over the summands. In particular we may use the
summands corresponding to the chosen curves in the immersed curve
description of Theorem 5.9. Only relative Alexander grading is
used. The terms at \(n,-n\) have dimension eight each, and the
zero test tensored with \(V_n\) has dimension sixteen. Hence
the latter is the sum of the former two in graded dimensions, up
to the translations in the triangle. Thus the group A contribution
at \(n\), **including** the tensor factor, fits up to translation
in the following polynomial, coefficient by coefficient.
\[
                       2(t+2+t^{-1})V_n .                          \tag{4}
\]
The two shifts \(\pm n/2\) in (4) are \(\pm n\) in the doubled
Alexander convention of Theorem 6.4.

Write \(H_j\) for the unsigned Alexander dimension polynomial of
a whole diagonal \(j\) in the knot. The
[matching on each diagonal](BAND_FLOER.md#the-alexander-polynomial-and-the-rank)
applies to all these knots, since replacing the integer tangle by
the meridional one gives the unknot. We only need the matching
before imposing any determinant hypothesis. Each even-dimensional
diagonal is a sum of \(T_i\)'s and the unique odd-dimensional
diagonal additionally has a central correction of sign determined
by the rank modulo four. The exceptional diagonal is \(c_n\) by
the pairing dimensions.

Suppose \(n\ge5\). Then \(a_n\) is separate from \(b_n,c_n\) by
(3), with dimension four. Thus \(H_{a_n}=T_i\) for some \(i\).
The polynomial \(V_1T_i\) is the sum of two translates of
\(t+2+t^{-1}\), with centers at distance \(2i+1\). For it to
fit in (4), each translate must occupy one of the two intervals
of width two on the right, which are separated by a gap.
The two centers are distinct, so \(2i+1=n\), proving
\[
                               H_{a_n}=T_p .                       \tag{5}
\]

The [Conway substitution](CONWAY_FILLINGS.md) gives
\(\Delta_{K_n}(-t)=(-1)^p I_p(t)\). Since \(a_n\) has opposite
parity to both \(b_n,c_n\), evaluating at \(t=1\) gives
\(c_n\equiv p\bmod2\). The combined polynomial on \(b_n,c_n\)
is then \(I_p+T_p\). If the two levels are distinct, the rational
one is \(I_{p-2}\). In fact pairing with the rational component
gives \(T(2,\pm(n-4))\) up to shifts, concentrated on one
diagonal, so the absolute coefficients of its Alexander polynomial
give the dimensions. Cancel \(V_1\) and use symmetry in Alexander
grading on this whole diagonal to center the result. Hence the
other level contributes \(T_p+T_{p-1}\). If the levels coincide
the sum is the same. In particular \(g(K_n)=p+1\).

For \(n=3\) the rank-five level \(a_3=c_3\) has polynomial
\(1+T_i\). Including the tensor factor, the rational curve
contributes a translate of \(V_1\) on this level. Removing that
translate leaves the group A contribution. If \(i\ge2\), the
initial width \(2i+3\) of \(V_1(1+T_i)\) can drop by at most
one, since only one extreme can be affected and its neighbor
has multiplicity at least two. This violates the width five of
(4). Thus \(i\le1\), and the Euler calculation with
\(\Delta_{K_3}(-t)=-I_1\) gives \(H_{b_3}=T_i+T_0\).
In particular \(g(K_3)\le2\).

## The vertical survivor at large twists

We show \(|\tau(K_n)|=p+1\) for \(p>|D-E|+5\).
For this argument only, pass to the mirror of the knot if needed
so \(c_n-a_n=1\). Mirroring negates diagonals and reflects
Alexander degrees, leaving our symmetric dimension polynomials
unchanged. Write \(a,b,c\) for the resulting levels, so
\(c=a+1\), \(|b-a|=|D-E|\), and \(b,c\equiv p\bmod2\).
Use the vertical spectral sequence on
[the reduced complex](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials).
There is exactly one surviving class, in \(M=0\) at \(A=\tau\),
by the filtration definition of
[Ozsváth–Szabó, p. 616](https://arxiv.org/pdf/math/0301149#page=2)
over our field, also used in
[Ozsváth–Stipsicz–Szabó, v3, proof of Proposition 1.6](https://arxiv.org/pdf/1407.1795v3).
A cancellation of length \(j\) lowers \(A\) by \(j\) and increases
the diagonal by \(j-1\). At length one the vertical and horizontal
maps \(v_1,w_1\) are related by reflection and satisfy
\(v_1w_1+w_1v_1=0\).

On level \(a\) there is one class at each of
\(\pm p,\pm(p+1)\). Exactly one of the vertical unit pairs
\[
                        p+1\to p,\qquad -p\to-p-1
\]
occurs, by [Wang's bound (3)](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials)
on this diagonal. We will also use the following observations.

* A longer cancellation between \(a\) and \(c\) has length two,
  directed towards \(c\). Between \(a\) and \(b\) its length is
  \(|b-a|+1\), from the lower to the higher diagonal.
* In testing endpoints on \(a\) against the \(T_p+T_{p-1}\) part
  at \(b\), the two ends of the Alexander support are too far apart
  to interact. Within either end the positions on these two levels
  differ by at most two. Thus the only possible longer pairing
  between them has \(|b-a|=1\) and length two.
  The \(I_{p-2}\) part of \(c\) ends at \(\pm(p-2)\).
  If \(b=c\), these parts occupy disjoint Alexander positions.

Suppose first \(p+1\to p\) occurs on \(a\). Then \(-p\) on \(a\)
is unmatched vertically. It cannot map further down in Alexander
degree by two, and the only possible longer source would be on
\(b=a-1\) at \(-p+2\), absent. The class at \(-p-1\) must then
be hit from \(b=a-1\) at \(-p+1\). In particular that source
survives the first page, so its vertical unit map vanishes.
But the two classes at \(-p\) on \(b\) now have no incoming
maps, since \(b\) is the lowest diagonal. They can only map to
the one class at \(-p-1\) on \(b\), as a longer drop would
leave the support. This gives another survivor, a contradiction.

Thus \(-p\to-p-1\) occurs on \(a\). We claim the class at
\(p+1\) on \(a\) survives. Its only possible cancellation is to
\(p-1\) on \(b=c=a+1\). In that case the two extreme classes
at \(\pm(p+1)\) on \(b\) cannot survive because their Maslov
degrees are odd. The positive extreme must map by \(v_1\) to
\(p\) since \(b\) is highest. The negative extreme must be hit
by \(v_1\) from \(-p\), since there is no class at \(-p+1\)
on \(a\). Hence on \(b\) the composition from \(p\) through
\(p+1\) back to \(p\) by \(w_1\) then \(v_1\) is nonzero,
as its intermediate space is one-dimensional. By anticommutativity
the opposite composition through \(p-1\) is also nonzero.
The unique class at \(p-1\) is therefore hit by \(v_1\) and
cannot be used in a longer cancellation. This proves the claim
and hence the asserted value of \(|\tau|\).

## Returning to the first twist

Use [Ozsváth–Stipsicz–Szabó, v3, pp. 1–3, Propositions 1.4–1.7,
1.9–1.10 and Theorem 1.11](https://arxiv.org/pdf/1407.1795v3#page=2).
Increasing \(p\) by one is a negative-to-positive crossing
change, since changing one of the new crossings back cancels
the two. Thus \(\tau\) increases by zero or one and \(v=\Upsilon(1)\)
decreases by zero or one. Also \(|\tau|\le g_4\le g\).
Since \(g(K_1)=1\), the absolute value \(p+1\) at arbitrarily
large \(p\) must have positive sign, with initial value 1 and
every step an increase by one. This proves (1), including equality
in the genus bound for \(K_3\). It also shows that no mirror
was needed in the vertical survivor calculation, as that calculation
produced a **positive** survivor. Hence \(\eta=1\) in (3).

For these integer knots \(v\) is the absolute degree \(c_n\) of
the odd-dimensional diagonal. Indeed the \(t=1\) modified
complex in the cited paper (§3 and Proposition 4.9, polynomial coefficients) uses grading \(M-A\) and disk weight
\(U^{n_w+n_z}\). After reduction as in the
[proof for the two first differentials](BAND_FLOER.md#the-two-first-differentials)
its differential is \(U(v_1+w_1)+O(U^2)\).
A homogeneous nontorsion cycle \(z\) of maximal degree represents
a nonzero class modulo \(U\) in the homology of \(v_1+w_1\).
Otherwise we could subtract \(U^{-1}\partial y\) for a homogeneous
lift \(y\) of a preimage, leaving a cycle divisible by \(U\).
The subtracted cycle is torsion in homology, so dividing the
remaining cycle by \(U\) gives a nontorsion class of larger
degree. The linear homology has dimension one, and is necessarily
on the odd-dimensional level, proving the assertion.

In genus one \(v=-\tau\), since every slope of \(\Upsilon\)
has absolute value at most one and at a slope jump of size
\(j\) at \(t\), the number \(tj\) must be an even integer.
Thus \(E=c_1=-1\). For arbitrarily large \(p\), the survivor
has \(M=0,A=p+1\) on \(a_n\), so \(v=c_n=-p\).
Consequently for any \(p\ge2\) the step bounds from the first
twist and from large twists give
\[
                        -p-1\le c_n\le-p.
\]
Since \(c_n\equiv p\bmod2\), we have \(c_n=-p\),
\(a_n=-p-1\) and \(b_n=D-p\). This proves (2).

The proof gives necessary conditions at nonzero slope. It neither
determines the even level \(D\) nor excludes this slope, and
makes no realization or independent verification claim.
