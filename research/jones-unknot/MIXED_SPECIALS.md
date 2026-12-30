# Ordinary lifts with the stable dimensions of \(Y_2\)

Suppose \(S_T=0\) and \(R_T=16\) for the preferred quotient of a
strong inversion. Work over \(\mathbb F_2\). Assume the stable dimensions
of [\(Y_2\)](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization),
so \(b=1,k=2\) in the [rank-sixteen table](RANK_SIXTEEN.md#two-diagonals-and-the-matching-of-all-starts).
Specials have length two or four. Call the latter long in this
note. There are zero, one or two longs. Translate the elementary starts in
\((u,j)\), homological and half-quantum degree, to
\[
                   (j,j), (j+1,j),\qquad 0\le j\le 3 .
\]

**The long starts must be chosen from \((1,0),(1,1)\).** In particular
the other two possibilities \((0,0),(2,1)\) are excluded. There is also
a restriction on the entire minimal ordinary Bar–Natan complex \(Y\)
before forming its reduced cone. Apart from shifts, reflection and
graded chain isomorphism, there is a standard form for each number
of longs, with at most four possible modifications in each case.
In particular at least one of the explicit groups of rows below splits
off as a direct summand, independently of the position of the extra
straight generator. In all cases [both neighboring knots](#torsion-in-both-neighboring-knots)
have proper rational unknotting number at least two.

We prove the statement using the full square of the
[reverse-saddle deformation](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential).
Positive controls for the equations are formal solutions. The separate
[nearly fibered obstruction](NEARLY_FIBERED.md) excludes geometric
realization of all three partitions.

## The forms

Use the [quiver and cone conventions](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
A row of half-length \(h\) starts at a straight vertex \(L_i=(u_i,j_i)\),
ends at a straight vertex \(R_i=(u_i+2h+1,j_i+2h)\), and has \(2h\)
cap vertices between them. The row points right with labels
\[
                    s,D,s\qquad\text{or}\qquad s,D,s^2,D,s
\]
for \(h=1,2\), respectively. Each arrow raises \(u\) by one and
\(q=2j\) by minus the quantum degree of its label. Write \(p\) for
the number of rows. Number the left ends \(0,\ldots,p-1\), the
corresponding right ends \(p,\ldots,2p-1\), and the extra straight
generator \(U\) by \(2p\). All further arrows have both ends straight,
with label \(D^{\Delta j}\).

With **no longs**, use the order
\[
      (0,0), (1,0), (1,1), (2,1), (2,2), (3,2), (3,3), (4,3).
\]
With **one long**, reflect if needed to start it at \((1,0)\).
The ordered list of left ends is
\[
      (1,0), (0,0), (1,1), (2,1), (2,2), (3,3), (4,3).
\]
With **two longs**, they come first in the following list
\[
      (1,0), (1,1), (0,0), (2,1), (2,2), (4,3).
\]
In each list the other rows are short. These are the standard
additional arrows, grouped by the resulting direct summands.

| Longs | Rows | Additional arrows |
| --- | --- | --- |
| 0 | \(0,2\) | \(0\to2,\ 8\to10\) |
| 0 | \(1,4\) | \(1\to4,\ 9\to12\) |
| 0 | \(3,6\) | \(3\to6,\ 11\to14\) |
| 0 | \(5,7\) | \(5\to7,\ 13\to15\) |
| 1 | \(0,4,6\) | \(0\to4,\ 6\to11,\ 7\to13\) |
| 1 | \(1,2\) | \(1\to2,\ 8\to9\) |
| 1 | \(3,5\) | \(3\to5,\ 10\to12\) |
| 2 | \(0,4,5\) | \(0\to4,\ 5\to10,\ 6\to11\) |
| 2 | \(1,2,3\) | \(2\to1,\ 3\to8,\ 9\to7\) |

In the standard form \(U\) is isolated at an unspecified degree.
Alternatively **replace just one arrow** according to the next
table. Its last column prescribes the degree of \(U\) in the same
translated coordinates.

| Longs | Old | New | \((u,j)\) of \(U\) |
| --- | --- | --- | --- |
| 0 | \(1\to4\) | \(16\to4\) | \((1,0)\) |
| 0 | \(9\to12\) | \(16\to12\) | \((4,3)\) |
| 0 | \(3\to6\) | \(3\to16\) | \((3,2)\) |
| 0 | \(11\to14\) | \(11\to16\) | \((6,5)\) |
| 1 | \(0\to4\) | \(14\to4\) | \((1,0)\) |
| 1 | \(6\to11\) | \(14\to11\) | \((4,3)\) |
| 1 | \(3\to5\) | \(3\to14\) | \((3,2)\) |
| 1 | \(10\to12\) | \(10\to14\) | \((6,5)\) |
| 2 | \(0\to4\) | \(12\to4\) | \((1,0)\) |
| 2 | \(5\to10\) | \(12\to10\) | \((4,3)\) |
| 2 | \(3\to8\) | \(3\to12\) | \((3,2)\) |
| 2 | \(9\to7\) | \(9\to12\) | \((6,5)\) |

With two longs at least one of the two three-row summands remains
unchanged. They are reflections of one another. With one long at
least two groups of rows remain unchanged. With no longs at least
three remain unchanged. The standard form in that case occurs in the
[formal contracting construction](ALL_SHORT.md#formal-models-for-every-allowed-gap).
No uniqueness is claimed among the forms.

## Recovering the ordinary rows

Here we justify testing the ordinary differential in a prescribed
basis. Use right-to-left composition in the argument. On the cap
space \(V\) of the minimal ordinary complex let \(H,N\) denote
the coefficients of \(D,s^2\). Let \(a\) and \(b\) be the coefficients
of \(s\) into and out of \(V\), and put \(A=\operatorname{im}a\),
\(K=\ker b\). Write \(c\) for the number of longs. There are \(p+c\)
elementary starts. By the [cap calculation](SHORT_SPECIALS.md#the-cap-subspace-determined-by-the-ordinary-arrows)
we have
\[
   V=W\oplus HW,\qquad A\subset W\subset K,\qquad
   \dim W=p+c,\qquad W=A+N(HW\cap K).
\]
The last equality uses the stabilized recursion defining \(W\).

Choose left ends as in the [endpoint flag](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space).
Write \(A_i=aL_i\). For the shorts the \(bHA_i\) are independent
and give their right ends. For the longs \(bHA_i=0\).
The \(HA_i\) for longs therefore form a basis of \(HW\cap K\),
since \(b\) maps \(HW\) onto its image of dimension \(p\).
Consequently the vectors \(J_i=NHA_i\) for longs complete the
\(A_i\) to a basis of \(W\). Take \(bHJ_i\) for the remaining
right ends. They complete the short right ends to a basis because
the kernel on \(HW\) has just been identified. Their degrees are
the prescribed ones. Since \(H^2=0\), these choices already give
the required \(a,b,H\). A basis of \(K\) consists of the \(A_i\)
and, for the longs, \(HA_i,J_i\). Write \(B_i\) for the last
cap vertex of each row, so \(bB_i=R_i\).

We can take \(N\) to be just the arrows \(HA_i\to J_i\) on the
long rows, and the straight \(s^2\) coefficient \(L\) to be zero.
Here are details. Conjugation by an identity plus single-\(s\)
terms \(T:V\to B_\bullet\), \(T':B_\bullet\to V\) changes the two
coefficients by
\[
                 \Delta N=aT+T'b,\qquad \Delta L=Ta+bT'.
\]
It leaves first arrows unchanged. Use \(T\) on \(K\) to remove
the excess in \(N\) there. This is possible since \(N(A)\subset A\)
and \(N(J_i)\in A\) by \(N^2(K)\subset A\). Use \(T'\) on the
\(R_i\) to kill \(N(B_i)\). With the corrected \(N\), the
\(s^3\) equations give \(aL=Na=0,\ Lb=bN=0\).
Thus \(L\) maps left ends into the span of \(U\) and the right
ends, vanishes on the right ends, and maps \(U\) into the right
ends by homological degree. A further \(T\) on the \(A_i\) with
values in \(\ker a\) kills \(L\) on the left ends. A further \(T'\)
on \(U\) kills \(L\) there. Neither changes \(N\).
All these corrections are homogeneous after including their \(s\)
labels, using graded sections of \(a,b\) on their images. They
are invertible changes because the positive-path corrections
strictly raise generator quantum degree.

Finally all higher \(D\) terms on the cap and higher \(s\) terms
can be removed. These changes do not affect one another or the
straight \(D\) terms since \(sD=Ds=0\). For the cap \(D\) part,
regard the matrix as a polynomial differential and divide it by
\(D\). It still squares to zero. Replace the basis vectors \(Hw\)
by the images of their partners \(w\) under this divided differential.
The changes from the identity are positive powers of \(D\).
For the \(s\) part do the same after division by \(s\), first for
the two end arrows on each row. Namely replace the targets by the
images of their sources. Remove components into these new targets
from the other columns by adding multiples of the corresponding
sources. No component into those sources can remain by the square-zero
relation. These changes start in \(s^2\) since the original \(s^2\)
arrows involve only interior positions disjoint from the end arrows.
On the remainder divide the original polynomial differential by
\(s^2\) instead. Its constant pairs are the interior \(HA_i\to J_i\).
The same procedure isolates them by positive-power changes, leaving
only \(U\), on which a degree-one differential is zero.
In these polynomial operations an even power of \(s\) connects equal
vertices and an odd power connects opposite vertices, as required
for the quiver. Each change is homogeneous and invertible by the
same degree argument. This proves the claimed row normalization.

## Testing the curved differential

The [checker](verify_mixed_specials.py) uses the following five
placements, including the case with no longs. A long uses \(j=0,2\) or \(j=1,3\) on one diagonal.
Reflection of the tangle, negating the degrees and exchanging ends,
reflects the translated elementary starts by
\((u,j)\mapsto(4-u,3-j)\). Thus for a single long it suffices to
start at \(j=0\). For two longs both must be on the same homological
parity and use different starting \(j\)'s. Put their left ends at
\((e,0)\), and also at \((2-e,1)\) if there are two, for \(e=0,1\).
All remaining elementary starts are short rows.

Transport the full deformation through the ordinary graded changes.
On all generators use two Boolean matrices \(D_*,S_*\), corresponding
to evaluation with \(D=1,s=0\) on both vertices or with \(D=0,s=1\)
respectively. The first is block diagonal for the two vertices.
Write \(\ell=u-q\), with no change of cap degrees in this calculation.
The bidegrees of a possible entry satisfy
\[
          \Delta u=1-2i,\qquad \Delta\ell=1-k,
          \qquad i,k\ge0,\quad (i,k)\ne(0,0).
\]
Here \(i\) is reverse order and \(k\) is path quantum cost, so the
label is \(s^k\) or \(D^{k/2}\) in the two different path families.
Parity of \(q\) distinguishes the two vertices. When \(k=0\) require
equal entries in the two matrices. This is the scalar coefficient.
At \(i=0\) require exactly the prescribed row arrows for \(S_*\) and
the cap block of \(D_*\), leaving its ordinary straight block \(O\)
to be determined. The only unknown degrees are the unrestricted
integers \(u(U),j(U)\).

The curved square gives
\[
           S_*^2=0,\qquad D_*^2=0_{B_\bullet}\oplus I_V .
\]
On the straight generators require the ordinary single-loop map
to preserve the flag of right ends inside right ends plus \(U\),
and to commute with the map taking the short left ends to their
right ends and vanishing elsewhere. These are the
[single-arrow restrictions](RANK_SIXTEEN.md#mixed-lengths).
Finally \(O\) has one homology generator at \(u(U)\) by the
[ordinary specialization](WATSON_ENDPOINTS.md#the-ordinary-matching-and-its-missing-degree).
The straight scalar differential \(C\) has one at \(\ell(U)\) by
[graded splitting](GRADED_WATSON.md#splitting-with-the-variable-retained)
and the [two unknotted components](BRANCH_FLOER.md). In either
case impose
\[
                       h d+d h=I+x y
\]
where \(h\) lowers the indicated grading by one and the outer
product \(x y\) is supported on the surviving degree. Such an
identity follows by contracting the boundary pairs over the field.

These constraints have no solution for \(e=0\). For \(e=1\) and for the all-short case the
checker excludes all ordinary straight supports outside the two
tables, allowing the elementary changes below. The checker uses
row matrices throughout. The ordinary straight support determines
every label since the relative degrees are fixed.

## Basis changes in the support test

In the one-long case, if \(U\) is at \((3,2)\), first allow the
change \(U\mapsto U+R_1\) where \(R_1\) has index 8. This preserves
the row arrows. With no longs allow \(U\mapsto U+8\) at \((3,2)\)
or \(7\mapsto 7+U\) at \((4,3)\), then optionally \(7\mapsto 7+10\).
Here numbers denote generators. Each change adds a right end to
a left end or to \(U\), or adds \(U\) to a left end, preserving the
row maps and both degrees. The remaining support test allows the
following variations.

* On a standard arrow \(a\to b\) allow an extra \(U\to b\) if
  \(j(U)<j(a)\), or if equality holds and \(a\) is a right end.
  Replace \(U\) by \(U+D^{j(a)-j(U)}a\) to remove the extra arrow.
  Also allow an extra \(a\to U\) if \(j(U)>j(b)\), or if equality
  holds and \(b\) is a left end. Replace \(b\) by
  \(b+D^{j(U)-j(b)}U\).
* In a replacement case the old arrow may also still be present.
  If \(U\) replaces the source \(a\), add \(D^{j(U)-j(a)}U\)
  to \(a\) to kill the old arrow. If \(U\) replaces the target
  \(b\), change \(U\) to \(U+D^{j(b)-j(U)}b\). In the tables
  each exponent is zero or one. At exponent zero the replaced
  source is a left end or the replaced target a right end.
* With no longs also allow simultaneous extras \(16\to7,16\to10\)
  at \(u(U)=3,j(U)<2\), or \(5\to16,8\to16\) at \(u(U)=4,j(U)>3\).
  These are two removals of the first type on disjoint standard
  edges. Both extras point out of \(U\) or both point into \(U\),
  so neither removal changes the other.

Only one such variation is needed after the initial changes.
The standard arrows use disjoint vertices. Positive \(D\) powers
kill any extra \(s\) compositions, and the zero-exponent changes
preserve the incoming and outgoing row maps. These operations
therefore give precisely the claimed reduction to the tables.

## Torsion in both neighboring knots

For either [one-crossing knot](BAND_FLOER.md#the-two-neighboring-knots)
the reduced Bar–Natan homology over \(\mathbb F_2[G]\) has one
free tower and eight torsion summands. In the standard case there
are **four of exponent two and four of exponent one** for both
knots. In a replacement case the two numbers of exponent-two
summands are **three and four**, in some order, and all other
torsion summands have exponent one. In particular both knots have
**proper rational unknotting number at least two**.

Here is a calculation before setting \(G=0\). Resolving the crossing
gives a cone between the straight and meridional closures, in
opposite directions for the two signs. Ignore grading shifts. The
straight closure on a straight vertex gives
\[
             \mathbb F_2[G,D]/(D^2=GD)
\]
with basis \(1,D\), and on a cap gives the single generator
\(s\) over \(\mathbb F_2[G]\). The two saddle directions send
\(1\mapsto s,\ D\mapsto0\), and \(s\mapsto G+D\), respectively.
These are multiplication and comultiplication with the marked
dot zero. On the meridional closure the vertices are exchanged.
In particular the straight \(D\) arrows act by zero there. Each
row is then contractible by the
[meridional calculation](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
Projection and inclusion at \(U\) are inverse homotopy equivalences
with the remaining free generator.

Consequently, when the meridional side maps into the straight side,
use just its inclusion at \(U\) in the cone. The crossing sends
that generator to \(G+D\) at \(U\), so quotient out this primitive
vector. When the meridional side is the target, compose with its
projection at \(U\). The crossing is the surjection there sending
\(1\mapsto 1,D\mapsto0\), so keep just its kernel generated by
\(D\). These replacements are ordinary unit cancellations.

In the straight closure of each row retain the generator \(D\)
at the left end and the class of \(1\) modulo \(G+D\) at the right
end. Indeed \(1\) on the left cancels with the first cap and
\(G+D\) on the right with the last cap. Interior \(D\) arrows
act by zero, and each interior \(s^2\) contributes one \(G\)
pair. The unit cancellations give no further corrections. No
additional arrow hits the left \(1\) coordinate, and none leaves
the right \(G+D\) coordinate because \(D(G+D)=0\).

Give an end weight \(w=1\) for the retained generator \(D\) and
\(w=0\) for the retained class of \(1\), also at \(U\).
An additional \(D^r\) arrow from \(a\) to \(b\) now contributes
\[
                         G^{r+w(a)-w(b)}.
\]
This follows from \(D^r=G^{r-1}D\) and \(D=G\) in the quotient.
The arrows in either table have disjoint endpoints after the
indicated replacement. In each standard list the exponent-two
arrows are precisely the four old edges in the replacement table.
All other arrows have exponent one. In a replacement the new
edge has exponent one for one choice of \(w(U)\) and two for the
other. This proves the counts.

Finally [Iltgen–Lewark–Marino, Theorem 1.1, §1.2 and Definition 1.7](https://arxiv.org/pdf/2110.15107#page=4)
give maps to and from the unknot complex over \(\mathbb Z[G]\)
whose composites are homotopic to \(G^\lambda\), where their
\(\lambda\) is at most the proper rational unknotting number.
Reducing the maps and homotopies modulo two gives the theory
used here, with \(X^2=GX\) and the marked reduction. The composite
on homology kills torsion because it factors through a free tower.
Thus the exponent-two summands force the lower bound. The
meridional band used to produce the unknot changes endpoint
pairing, so is not a proper rational replacement.

## Replay and scope

Run with Python 3.12.3 and z3-solver 5.5.0.0 from the repository root.

~~~sh
python3 research/jones-unknot/verify_mixed_specials.py
~~~

Internal execution rejected the two even placements and all three
negations of the support tests for the odd placements and the
all-short case. For each of these three tests the standard support with \(U=(0,0)\) and the four
replacement supports passed as positive controls. This uses Z3
decisions over Boolean combinations of linear integer constraints
without a grading cutoff. No independent solver certificate or
external review is claimed. The tests impose necessary conditions
only, so the surviving ordinary forms need not be realized.
