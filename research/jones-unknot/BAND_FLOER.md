# The one-crossing fillings rule out Watson rank twelve

Let \(K\) be a nontrivial knot in \(S^3\) with determinant one and
quadratic Conway coefficient \(a_2(K)=0\). Suppose a single unoriented
band surgery takes \(K\) to the unknot. Then
\[
  \boxed{\quad r(K):=\dim_{\mathbb F_2}\widehat{HFK}(K)
         \ \ge 15,\qquad r(K)\equiv 1\ \text{or}\ -1\pmod 8 .\quad}     \tag{1}
\]
The same conclusion holds for one arbitrary rational replacement,
using a separate torsion bound below. In particular a knot of
unknotting number one with Jones polynomial 1 would satisfy (1).

For a preferred strong inversion quotient with positive Watson rank
\(R\) over \(\mathbb F_2\) and vanishing integer Watson Euler polynomial,
the knots obtained by adding **one crossing of either sign** have the
band property. Each has reduced Khovanov rank \(R+1\). This gives
**\(R\ge16\)**, independently of the number and lengths of the special
components. At rank sixteen the diagonal counts of elementary blocks
must all be even.

## The two first differentials

Work over \(\mathbb F_2\). Use \(A,M\) for the Alexander and Maslov
degrees on \(H=\widehat{HFK}(K)\) and write \(d=M-A\).
Let \(v_1,w_1\) be the vertical and horizontal first differentials
of the [reduced knot complex](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials).
They preserve \(d\) and change \(A\) by \(-1,+1\), respectively.
We will use
\[
                 \dim H_*(H,v_1+w_1)=1 .                           \tag{2}
\]
Here is the input and the passage to the linear term.

* In [Gong–Marengon, v2, Definition 1.8 and Corollary 1.9,
  §4.1 equation (7), Definitions 4.2–4.3 and Remark 4.4](https://arxiv.org/pdf/2010.06577v2)
  the unoriented torsion order is at most the number of bands needed
  to obtain an unlink. In particular it is at most one here.
  The doubly based complex \(CFK'\) counts disks with weight
  \(U^{n_w+n_z}\), and its homology over \(\mathbb F_2[U]\) has one
  free summand. All torsion is therefore killed by \(U\).
* For the rational replacement extension use
  [Eftekhary, v1, Definition 1.1, Theorems 1.2 and 2.2, §4 and
  Proposition 4.1](https://arxiv.org/pdf/2203.09319v1).
  His primed invariant uses \(w=u\), giving precisely the same disk
  weight. In the singly marked knot formula on p. 10 it is the largest
  torsion exponent when torsion is present. Extra markings only repeat
  the summands. The upper bound is the distance \(u'_q\) allowing arbitrary
  rational replacements, including changes in endpoint connectivity.
  A crossing change is one such replacement. The band argument for the
  Watson bound uses Gong–Marengon alone for this step.

Cancel drop-zero pivots as in the reduced complex. Each such pivot
has coefficient 1 also after specialization. Indeed the endpoints
determine both drops by equation (1) of the linked proof, so there
is no additional term at a different power. The remaining free
module reduces modulo \(U\) to \(H\) with zero differential. Its
differential has the form \(U(v_1+w_1)+O(U^2)\), since precisely the
two unit drops have sum one. Hence the linear coefficient squares
to zero.

Take a basis of cycles in which the submodule of boundaries is
diagonal, using the elementary divisor theorem over the polynomial
ring. The cycles are a direct summand because the image of the
differential is free. Lift the basis of boundaries to complete the
basis of the whole module. Every nonzero diagonal entry is divisible
by \(U\), since the differential vanishes modulo \(U\) and the cycles
split off. Every such entry divides \(U\) by the torsion bound.
Thus the resulting pairs have differential \(U\) and one free class
remains. Reduction of the change of basis modulo \(U\) conjugates the
linear coefficient, proving (2). No grading preservation of this last
change of basis is needed.

## The Alexander polynomial and the rank

Define
\[
 T_k(t)=t^k+t^{-k}+t^{k+1}+t^{-(k+1)},\qquad
 f(k)=(-1)^k(2k+1),\qquad k\ge0 .
\]
The two terms at zero in \(T_0\) count separately. For any knot
satisfying (2) with determinant one there are multisets \(P,N\) of
the **same** cardinality \(h\) and a sign \(\epsilon=\pm1\) such that
\[
 \begin{split}
  r(K)&=8h+\epsilon,\\
  \Delta_K(t)&=1+\sum_{p\in P} T_p(-t)-\sum_{n\in N} T_n(-t),\\
  a_2(K)&=\sum_{n\in N} f(n)-\sum_{p\in P} f(p).                    \tag{3}
 \end{split}
\]
If \(\epsilon=-1\), then \(0\in N\).

To prove this, fix a level \(d\). There is a disjoint matching of
nonzero entries of \(v_1+w_1\) leaving just its homology dimension
unmatched. Indeed choose source coordinates projecting to a basis
modulo the kernel. Projection off those coordinates is injective on
the image, which is contained in the kernel. A nonzero maximal minor
on the remaining target coordinates gives the matching. All edges
join adjacent Alexander degrees. There is only one unmatched vertex
overall, at some level \(d_*\).

By [knot Floer symmetry](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials)
the multiplicities at \(A\) and \(-A\) agree at each level. Reflect
the numerical matching if needed so that the unmatched vertex is at
\(A\le0\). Keep the edges incident to positive Alexander gradings
and count each together with its reflection. This counts every
noncentral vertex exactly once. An edge between \(k\) and \(k+1\)
contributes \(T_k\) together with its reflection.
At \(A=0\) this counting can have an excess or a deficit. Since each
edge uses one even and one odd Alexander degree, the required central
correction is exactly the original even count minus the odd count.
It vanishes except at \(d_*\), where it is \(\epsilon=\pm1\).
In particular for sign \(-1\) a \(T_0\) is necessary at \(d_*\).
This argument counts dimensions and requires no reflection symmetry
of individual arrows.

Collect the indices at even \(d\) in \(P\) and those at odd \(d\)
in \(N\). The Alexander polynomial is the Maslov Euler sum, so
each level contributes its dimension polynomial evaluated at
\(-t\) times \((-1)^d\). Since \(\Delta_K(1)=1\) and
\(\Delta_K(-1)\equiv1\bmod4\) by symmetry, the determinant gives
\[
     1=\Delta_K(-1)=4(|P|-|N|)+\epsilon(-1)^{d_*}.
\]
Thus \(|P|=|N|\) and \(\epsilon(-1)^{d_*}=1\), as needed. Finally
the second derivative of \(T_k(-t)\) at 1 divided by two is
\((-1)^k(k^2-(k+1)^2)=-f(k)\), proving (3).

If \(a_2=0\) and \(h=1\), injectivity of \(f\) forces the two indices
to agree. Thus \(\Delta_K=1\) for \(h\le1\). In those cases \(r\le9\),
contradicting the [lower bound of eleven for nontrivial knots](LOW_RANK_FLOER.md#trivial-alexander-polynomial)
using Wang's first-differential inequality. This proves (1).

## The two neighboring knots

The Jones hypothesis \(V_K=1\) implies both numerical hypotheses
above. In the convention
\(t^{-1}V_+-tV_-=(t^{1/2}-t^{-1/2})V_0\), specialization at
\(t^{1/2}=i\) gives the Conway skein relation with variable \(-2i\),
and the same unlink values. Hence \(V_K(-1)=\Delta_K(-1)\).
Also \(V_K''(1)=-6a_2(K)\). Indeed set \(t=e^x\) and change a
crossing of a knot. The linear coefficient gives invariance of
\(V_K'(1)\), hence vanishing. The quadratic coefficient gives
\((V_+''(1)-V_-''(1))/2=V_0'(1)=-3\operatorname{lk}(L_0)\),
using the [two-component derivative](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization).
The Conway coefficient changes by \(\operatorname{lk}(L_0)\), by
the Conway skein relation since the linear coefficient for two
components increases by one under a negative-to-positive mixed
crossing change and vanishes on split links. Both knot coefficients
vanish on the unknot.

Let \(T\) satisfy the hypotheses at the start and let \(K_\pm\) be
its integer fillings at \(\pm1\), with parallel strands at the
crossing. The [through coefficient](STRONG_INVERSION_JONES.md#recovering-the-shift-and-proving-the-criterion)
is 1 and the other bracket coefficient is zero. Thus both Jones
polynomials are 1 by the [two-braid formula](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial).
Smoothing the crossing toward the meridional caps is one unoriented
band surgery and gives the unknot. This is the other smoothing from
the one giving the straight link.

The rational slope is zero. The [integer filling ranks](ZERO_WATSON_EULER.md#reflection-and-the-rank-of-the-double)
give reduced Khovanov dimension \(R+1>1\), so both knots are
nontrivial. Apply (1) to their mirrors, which also have the band
property. By [Nahm, v1, Theorems 1.1–1.2, Corollary 11.17 and
Remark 11.18](https://arxiv.org/pdf/2505.01914v1#page=52),
\[
 15\le r(\overline{K_\pm})\le
       \dim_{\mathbb F_2}\widetilde{Kh}(K_\pm)=R+1.
\]
Together with [\(4\mid R\)](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations)
this proves \(R\ge16\). The three rank-twelve configurations from
the [endpoint calculation](WATSON_ENDPOINTS.md#rank-eight-at-arbitrary-span)
are all excluded.

The same argument gives a useful bound **without assuming slope
zero**. Suppose only that the through coefficient is 1 and the lift
is nontrivial. Let \(d_0\) be the absolute rational slope. Then
\[
                            R+d_0\ge16 .
\]
Indeed \(R>d_0\) by the [surgery argument](STRONG_INVERSION_JONES.md#what-nonzero-stable-homology-would-have-to-do).
The [elementary block formula](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
expresses the signed evaluation at \(-1\) as a sum of terms \(\pm2\),
so \(d_0\) is even. For \(d_0>0\) the smaller of the two neighboring
reduced ranks is \(R+d_0-1>1\). Both knots again have Jones
polynomial 1, and smoothing toward the meridian unknots them.
The same lower bound of 15 applies to the smaller rank.
In particular the straight closure of any nontrivial band example
has reduced rank at least 16, and at least 18 at slope zero.

## Cancellations by diagonal

At every rank there is a further restriction on the stable gradings.
For the [elementary blocks](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
write \(m_d\) for the number starting at diagonal \(d=j-u\) with
\(j=q/2\), using any common translation. Sort the diagonals with
odd \(m_d\) as \(d_1<\cdots<d_{2b}\). Their number is even because
\(\sum m_d=R/2\). Put
\[
        B=\sum_{i=1}^{b}(d_{2i}-d_{2i-1}) .
\]
For either neighboring knot, with \(h\) as in (3) for its mirror,
\[
                     8\le4h\le R/2-2B .                            \tag{4}
\]

Indeed each elementary block has two classes on the same diagonal,
one in each \(j\) parity. The knot filling adds one rational class.
Nahm's spectral sequence respects relative \(j\) parity as relative
Alexander parity and the relative diagonal as \(M-A\). Each
cancellation deletes two classes at the same \(j\) parity on adjacent
diagonals. By symmetry the odd Alexander count is even at every
level. It therefore comes from the parity with \(R/2\) classes,
since the other starts with \(R/2+1\). Its final count is \(4h\)
by the level decomposition in (3).

Each deletion in this parity crosses one cut between consecutive
integer levels. At every cut with an odd number of initial classes
on its left, at least one deletion must cross it. There are exactly
\(B\) such cuts. This proves (4). In particular \(R\ge16+4B\).
At rank sixteen every \(m_d\) is even, both neighboring knot Floer
ranks are 15 or 17, and no cancellation can use the parity mapping
to odd Alexander degrees. These tests are necessary conditions only.
