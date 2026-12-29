# Low-rank knot Floer restrictions from the two filtrations

Let \(K\subset S^3\), with symmetric Alexander polynomial normalized by
\(\Delta_K(1)=1\). Use either \(k=\mathbb Q\) or \(k=\mathbb F_2\) and put
\[
 H=\widehat{HFK}(K;k),\qquad d=M-A,
\]
where \(M\) is the Maslov and \(A\) the Alexander grading. Dimensions
and Euler characteristics are integers. The following consequences use
the first-differential inequality in Wang's preprint, including the
intermediate bound in its proof.

* If \(K\) is nontrivial and \(\Delta_K=1\), then \(\dim H\ge11\).
  In genus one the bound is \(13\).
* Set \(E_i=t^i+t^{-i}-2\). Suppose
  \(\Delta_K=1+E_a+E_{g-1}-E_g\), where \(a^2=2g-1\) and
  \(0<a<g-1\). If \(\dim H=7\), then, up to simultaneous negation
  of all \(d\) gradings, the levels at \(|A|=g,g-1,a,0\) are respectively
  \[
          D,\qquad D,\qquad D+g+a-1,\qquad D+g-2.
  \]
  In particular the three distinct levels have gaps at least three.
  This is a necessary form and gives no realization.

The key constraint in both cases comes from composing a horizontal
arrow with a vertical one in the full knot complex. A nonzero
composition needs a second intermediate generator of the right degree,
even when terms lowering both filtrations are allowed.

## The reduced complex and its two first differentials

We use [Ozsváth–Szabó, *Holomorphic disks and knot invariants*, v4,
equation (1), §§2–3, especially §§3.4–3.5 and the discussion between
Propositions 3.9 and 3.10](https://arxiv.org/pdf/math/0209056)
and [*Holomorphic disks and genus bounds*, Theorem 1.2 and its proof
in §5](https://arxiv.org/pdf/math/0311496). In particular the top
Alexander grading is the genus \(g\), and the signed sums by Maslov
parity give \(\Delta_K\). The rational top is nonzero. The integral
chain groups are free, so universal coefficients give at least this
dimension over \(\mathbb F_2\), with the same upper genus cutoff from
the diagram bound and the same Euler coefficients.

Use the coordinates in [Wang, *On the top and next-to-top terms of
knot Floer homology*, v1, §3 and the proof of Theorem 1.1,
especially (3.5) and (6.3)](https://arxiv.org/pdf/2612.31249v1).
In \(CFK^\infty\) a basis element \([x,i,j]\) has
\(j-i=A_x\) and Maslov degree \(M_x+2i\). An arrow to a translate
of \(y\) lowers \((i,j)\) by \((p,q)\), where \(p,q\ge0\). Thus
\[
 A_y-A_x=p-q,\qquad M_y-M_x=2p-1,\qquad d_y-d_x=p+q-1.             \tag{1}
\]
In particular the endpoints determine both drops. We call an arrow
vertical if \(p=0\), horizontal if \(q=0\).

Cancel the arrows of drop \((0,0)\) over the field, including all
simultaneous diagonal translates of each pivot. Explicitly, rescale
the pivot to one, replace its target by the differential of its
source, and quotient by that contractible pair. There is no other
translate of the target in that differential by (1). The basis
change and its inverse preserve the filtrations, and the cancelling
homotopy preserves them as well. Each correction through the pivot
adds the drops of the two remaining arrows. There are finitely many
basis orbits, and after cancellation their representatives correspond
to a homogeneous basis of \(H\), the homology for drop \((0,0)\).
Now \(p+q\ge1\), so all arrows reverse Maslov parity and satisfy
\[
                    d_y-d_x\ge |A_y-A_x|-1.                       \tag{2}
\]
For a vertical arrow equality holds and \(A_x>A_y\).

On the slice \(i=0\) the vertical terms form a differential \(v\)
with one-dimensional homology \(\widehat{HF}(S^3;k)\). Its part
\(v_1\) of drop \((0,1)\) is the first spectral sequence differential.
Likewise \(w_1\) of drop \((1,0)\) is the first differential on the
other slice. Both square to zero. Interchanging the filtrations
preserves the total Maslov degree. On \(H\) this reflects
\((A,M)\) to \((-A,M-2A)\), preserving \(d\) and intertwining
\(v_1\) with \(w_1\). Hence their ranks agree at reflected
bidegrees. This only uses the equivalence on the first pages.

Write \(h=g-1\), and \(H_{b,D}\) for the group at \((A,d)=(b,D)\).
For \(g\ge2\), Wang's (6.3) at \(s=D-g\) reads
\[
 \dim H_{g,D}\ \le \operatorname{rank}(v_1:H_{g,D}\to H_{h,D})
 +\operatorname{rank}(v_1:H_{-h,D}\to H_{-g,D})
 \ \le\ \dim H_{h,D}.                                          \tag{3}
\]
Indeed his first map at the bottom is \(w_1\), of the rank of the
reflected top map. When both outside dimensions are one, exactly one
of the two displayed arrows occurs. In the vertical complex a top
arrow is the only possible incoming entry at its target, and a
bottom arrow the only possible outgoing entry at its source, by (1)
and extremality. Cancelling either in that complex simply deletes
the pair with no corrections. We use these deletions to find
nonzero entries of \(v\). **All compositions are checked in the full
reduced complex before these vertical deletions.**

A differential on a finite graded vector space has disjoint nonzero
entries numbering its rank. In each Maslov degree choose basis
vectors projecting to a basis modulo the kernel. Their images form a
basis of the next boundary space. Projection off the chosen source
coordinates there is injective on boundaries, since the sources span
a complement of the kernel. Select a nonsingular minor on the
remaining coordinates and a nonzero permutation term of that minor.
The resulting pairs are disjoint, leaving exactly the homology
dimensions unmatched. We use this for \(v\) after the deletions.

We can also transpose the full matrix of arrows, negating \(A,M\)
and retaining the drops. This reverses each arrow and preserves
(1), the square-zero equation, the reflected first-page ranks and
(3), with \(D\) negated. It reverses a vertical matching and swaps
its two ends. This algebraic symmetry suffices for the choices
of direction below.

## Trivial Alexander polynomial

Suppose \(K\) is nontrivial with \(\Delta_K=1\). The rational top
dimension \(r\) is positive and even. In genus one, \(r=2\) is
excluded by [Baldwin–Sivek, *Floer homology and non-fibered knot
detection*, Theorem 1.2, Table 1 and §1.4](https://arxiv.org/pdf/2208.03307).
Their rational classification gives determinant seven or nine,
whereas here it is one. Thus \(r\ge4\), and Wang's Corollary 1.2
gives central dimension at least \(r\), hence at least \(r+1\) by
odd parity. This gives \(3r+1\ge13\) over the rationals and therefore
also over \(\mathbb F_2\).

For \(g\ge2\) suppose \(\dim H\le9\). The top dimension over \(k\)
is at least two, the next is at least as large by (3), and there
are their reflections and an odd central dimension. Thus all nine
dimensions are used. At each of \(A=\pm g,\pm h\) there are two
generators at the same two levels \(L<U\) by (3) and symmetry.
The difference \(b=U-L\) is odd by the vanishing top coefficient.
There is one generator \(z\) at \(A=0\), of level \(Z\). Denote a
generator at level \(L\) by its Alexander grading with subscript \(L\),
and similarly for \(U\).

Delete the two vertical pairs given by (3). Of the five remaining
generators two disjoint pairs must occur, so at least one pair
avoids \(z\). A pair on the same side of zero would have length
one and equal levels, contrary to (3) for the undeleted ends.
Across zero the level must increase, so the positive ends left are
\(g_L,h_L\) and the negative ends are \((-g)_U,(-h)_U\). The deleted
arrows were therefore
\[
       (-h)_L\to(-g)_L,\qquad g_U\to h_U.
\]
The cross pair must have odd level increase \(b\) and hence even
Alexander drop \(b+1\). Its only possibilities are
\[
 g_L\to(-g)_U\quad (b=2g-1),\qquad
 h_L\to(-h)_U\quad (b=2g-3).
\]
They cannot both occur. The other pair meets \(z\). By transposing
if necessary, take that pair directed into \(z\). Transposition
reverses the order of the two levels, so the displayed form of the
cross pair is unchanged after relabelling.

* If \(b=2g-1\), then \(h_L\to z\), giving \(Z-L=g-2\).
  The full differential has a nonzero composition
  \(g_L\to(-g)_U\to(-h)_U\), using the horizontal reflection of
  \(g_U\to h_U\) for the second step. No other intermediate is
  possible. At level \(L\) a first step could only go to \(h_L\),
  forbidden by (3). At level \(U\) a last step could only come
  from \((-g)_U\), since the step would have length one. Finally
  \(g_L\to z\) violates (2).
* If \(b=2g-3\), then \(g_L\to z\), giving \(Z-L=g-1\).
  Now \(h_L\to g_L\to z\) is nonzero, the first arrow being
  horizontal by reflection. No other intermediate at level \(L\)
  is adjacent to \(h_L\). For \(g>2\) one has \(Z<U\), so an arrow
  from level \(U\) to \(z\) is impossible by (1). For \(g=2\),
  \(Z=U\) and the only candidates are \(h_U\to z\) and
  \((-h)_U\to z\). The first would contradict \(v_1^2=0\) on
  \(g_U\), and the second \(w_1^2=0\) on \((-g)_U\).

Both unique compositions contradict the square-zero equation. Each
uses one-dimensional intermediate groups and fixed translates by (1).
The total dimension is odd, proving the bound of eleven.

## A seven-dimensional sparse polynomial

Now assume the second set of hypotheses. Then \(a\ge3\) is odd,
\(g=(a^2+1)/2\ge5\), and the coefficient norm is seven. Every
nonzero Alexander coefficient therefore accounts for exactly one
generator, with no others. Genus detection identifies \(g\) with
the genus. Denote the generators by Alexander degree. Their levels
at \(\pm g,\pm h\) are a common \(D\) by (3) and reflection.
Write \(X\) at \(\pm a\) and \(Z\) at zero.

Transpose if needed so that \(-h\to-g\) occurs vertically. Delete
this pair in the vertical complex. Of \(g,h,a,0,-a\), the odd
Maslov generators are \(g,0\) by the signs of the coefficients.
Both must be matched. Since \(g\to h\) is excluded by (3),
\(g\to e\) must occur with \(e=\pm a\), giving
\(X-D=g-e-1\).

In the full matrix \(h\to g\to e\) is nonzero by horizontal
reflection. An alternative intermediate has odd Maslov grading,
so it can only be \(-g\) or \(0\). The former is too far from
\(h\) at level \(D\). Thus \(h\to0\to e\) must also occur, and (2)
gives
\[
                     Z-D\ge g-2,\qquad X-Z\ge a-1.
\]
These exclude \(e=a\). The other vertical pair must be \(h\to0\)
since \(a\to0\) would give \(Z>X\). Consequently
\(Z-D=g-2\) and \(X-D=g+a-1\), as asserted.

### Bridge index and unknotting number

In this seven-dimensional case **over \(\mathbb F_2\)**,
\[
      \operatorname{br}(K)-1\ \ge\ g+a,\qquad u(K)\ge g+a\ge8.
\]
Here \(\operatorname{br}\) denotes the bridge index and \(u\) the
unknotting number.

Indeed the three matched vertical arrows are the only vertical
entries. The only possible drop within a level is one, already
accounted for by \(-h\to-g\) and the exclusion of \(g\to h\).
From \(D\) to \(Z\) the drop must be \(g-1\), giving only
\(h\to0\). From \(D\) to \(X\) it must be \(g+a\), giving only
\(g\to-a\). From \(Z\) to \(X\) a drop of \(a+2\) would be required
but only \(a\) is available. Transposing back if necessary preserves
all three lengths and the disjointness of the pairs.

Use [Juhász–Miller–Zemke, *Knot cobordisms, bridge index, and torsion
in Floer homology*, v3, Definition 1.1 and equation (10) with the
discussion immediately following it](https://arxiv.org/pdf/1904.02735).
For their doubly based knot complex over \(\mathbb F_2[v]\) retain
only terms with \(p=n_w=0\) and weight each by \(v^q\) for \(q=n_z\).
The drop-zero cancellations above work over this ring since the
pivots are units and the drops add. Thus the minus homology consists
of one free tower and cyclic torsion summands of exponents
\(1,g-1,g+a\), one for each pair. The torsion order is exactly
\(g+a\). Apply their Corollary 1.9 for the bridge index and
[Alishahi–Eftekhary, *Knot Floer homology and the unknotting number*,
v2, Theorem 1.1 and §4, Proposition 4.1](https://arxiv.org/pdf/1810.05125)
for the unknotting number. The latter uses the exponent annihilating
the torsion after setting the first variable to zero, denoted
\(\widehat t\) there, as also identified in Juhász–Miller–Zemke,
Remark 1 after Corollary 1.7.
