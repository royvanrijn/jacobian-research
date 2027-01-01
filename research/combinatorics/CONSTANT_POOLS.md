# Fourteen factors on 27 primes and the cost of a common width

In the [one-moving-prime model](THETA_UNIVERSAL_POOLS.md#1-the-model-and-the-simplex-test)
write \(h=2p+b\) with \(p=2\lfloor h/4\rfloor\) and \(0\le b\le3\).
The optimal factor limit is \(L=2h-p\). The minimum pool size at this
limit is \(N_{\le}(h)\). Requiring exactly \(L\) factors in every index,
including the zero reading, gives \(N_{=}(h)\). We count the moving
prime in the width and only fixed primes in the pool.

## The missing entry in dimension nine

**Theorem.** \(N_{=}(9)=27\). Further,
\[
 33\le N_{\le}(11)\le N_{=}(11)\le36,\qquad
 35\le N_{\le}(12)\le N_{=}(12)\le41.
\]
Only the dimension-nine value is determined here.

Use [Theorem 4.4 and Appendix C](../../unpublished/universal-binary-codes/main.tex)
for \(N_{\le}(9)=27\), [the length obstruction](BINARY_ELEVEN.md#the-length-obstruction)
for \(m(11,2)\ge33\), and Proposition 4.3 of the manuscript for
\(m(12,2)\ge35\). The latter two lower bounds apply already to
unrestricted pools. Chubenko and Kurz's classification used in the
manuscript concerns the unrestricted minimum at nine. It does not
test the widths at length 27.

For the upper bounds take \(X\) to consist of the \(h\) unit vectors
followed by \(3\cdot4^i\) for \(0\le i<p\), in low-bit-first notation.
These are \(p\) independent lines and \(b\) singletons. At nine use
the following fourteen helper columns \(Y\).
\[
      105,127,146,157,181,202,281,302,327,348,378,395,417,487 .
\]
For \(u\ne0\) let \(r_D(u)\) be the rank of the columns of \(D\)
annihilated by \(u\). The important change from the 27-point
construction in Section 4 is that the helpers have at least four
independent zeros on **every** hyperplane. Each active line has a
zero as well. For the 511 masks the rank counts are

| \(r_Y\) | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|
| masks | 39 | 145 | 170 | 126 | 31 |

The combined rank is always eight. Reproduce the counts by starting
with the span \(\{0\}\) for each list and taking its union with its
translate by each retained column. The base-two logarithm of the
final size is the rank. The [checker](replay/check_constant_pools.py)
gives the full lists for eleven and twelve as well. In all three
cases it verifies
\[
             r_{X\cup Y}(u)=h-1,\qquad r_Y(u)\ge h-1-p .
\]
The three helper list sizes are \(14,21,23\), respectively.
To search for the first list one can fix the singleton row on eight
of the fourteen helper positions, then add pairs of rows for the four
lines. Keep all nonzero sums of rows at total weight at least nine and
helper weight at most ten, then test the ranks. The displayed certificate
is independent of the search.

Here is why these tests suffice. Put the pullback of a nonsingular
alternating form on the quotient by the evaluation space of \(X\)
on the active vertices. The quotient has dimension \(p\).
Join each helper to any active vertices summing to its column.
For a nonzero mask choose a basis of \(u^\perp\) with \(p\) active
columns and \(h-1-p\) helpers. Such a basis exists by basis exchange
since \(r_X(u)\ge p\) and the displayed conditions hold. Omit those
active vertices and include the chosen helpers. The splitting lemma
of Section 4 gives kernel the desired evaluation line at width
\[
                 (h+p)-p+(h-1-p)+1=L .
\]
No edge between helpers is needed in this proof. For zero use the
first \(L-1\) vertices in active-first order. At nine these are exactly
the thirteen active vertices, of rank four. At eleven adding two
helpers leaves nullity at least nine. At twelve the seventeen active
vertices used have rank at most six.

At nine the checker includes 27 explicit primes in \(\mathcal P_1\),
the largest 187861. It uses [the paper's selector](../../unpublished/universal-binary-codes/pools.py)
to give the thirteen fixed factors for every mask. With any moving
\(q\in\mathcal P_3\) the product \(n\) is already three modulo four.
Every output test is \(c(n)\equiv128\bmod256\). The graph theorem
supplies uniformity as \(q\) varies.

### Replay

Run from the repository root with assertions enabled.

~~~sh
python3 research/combinatorics/replay/check_constant_pools.py --binary
sage -python research/combinatorics/replay/check_constant_pools.py
~~~

The graph test checks the support, the kernel and the width for all
512, 2048 and 4096 masks, respectively. In the first command the
realization of the fixed graph by primes is existential throughout.
The second command also tests primality and residue classes at nine
and recomputes the 78 active pairs and 182 active-helper pairs using
[the Brandt line](../../unpublished/universal-binary-codes/verify.py)
and [the lattice counter](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp).
In the internal run with SageMath 10.9 and GCC 13.3.0 the largest
pair index was 58009034607. The two higher-dimensional lists use
abstract vertices. The proof uses the matching theorem at the full
indices. Direct coefficient enumeration covers the pair inputs only.

## Active sets when the dimension is one modulo four

**Proposition.** For \(b=1,\ h\ge9\), any realizing pool at the
optimal limit has, up to change of basis, one of these active lists.

* \(p\) independent lines and a singleton.
* \(p-1\) independent lines and a Fano plane with one point removed.
* \(p-1\) independent lines and a full Fano plane.

All the blocks have independent spans. A Fano plane means the seven
nonzero vectors of a three-dimensional binary space. This refers to
the active vertices of an embedded simplex word space. Zero helper
columns and repetitions among helpers are allowed.

**Proof.** Write \(t=h+s\) for the maximum active weight, and \(r\)
for the rank of the active zeros there. Appendix C.1, equation (*),
gives \(0\le s\le b\) and \(p+s\le r\le\lfloor t/2\rfloor\).
The inequalities follow by the forced-column bound and the two
complementary evaluations on a maximum support, without minimality
of the pool. The maximum support spans all \(h\) dimensions, since a nonzero
mask vanishing there would increase the weight by addition.
At \(s=0\) Appendix C.2 gives the first list.
At \(s=1\) we have \(r=p+1,\ t=2r\). Choose a basis of the zero
span \(U\) from the zeros. Group the support by its images modulo
\(U\). We recall the reduction of Appendix C.2. Assign ones to
the zero basis except on a set \(I\) of positions. The signed sum
of the support evaluations has absolute value at most \(2|I|\)
for every extension, by complementing on the support. At \(I=\varnothing\)
each group is balanced, by character orthogonality. There are at least
\(p\) groups. The differences in the groups of size two have odd,
pairwise disjoint supports in the zero basis, by the mean square
bound for one flip. Thus we have either \(p+1\) pairs with unit
differences or \(p-1\) pairs and a four-group with independent
images. The weight-three exception in the latter case is excluded
by the one-flip argument at the end of the \(b=1\) case in Appendix C.2.

In the all-pairs case the active list contains \(r\) lines, one
for each pair and its unit difference. There are no additional
zero columns. With no flip or one flip one can reach \(t\) from
the listed vertices by orienting the affected pair to have two
ones. Any further column must vanish on all these assignments to
the zero basis, which span \(U^*\). The lines span dimension
\(2r-1\), so their abstract direct sum maps onto the active space
with one-dimensional kernel. In each line choose one zero point,
using the component of a generator of that kernel wherever nonzero.
The functional with those zeros and two ones on each line descends
to the quotient. It has weight \(t\) but dependent zeros, contradicting
the required rank \(r\).

In the remaining case let \(J\) be the \(p-1\) pair positions in
the zero basis, and \(a,b'\) the two unused positions. Write the
four offsets relative to one representative in \(U\). Flipping
any subset of \(J\) uses the entire allowance on the pairs, since
the images are independent and the pair signs can be oriented
freely. Thus the four offsets are balanced separately at each
projection on \(J\), by character orthogonality. Any further
active zero column vanishes on all these assignments and can
only be \(a+b'\), identifying positions with basis vectors.

If the four projections coincide, the offsets in the last two
positions are the four distinct possibilities. To see this,
balance requires two corners of each parity, counted with
multiplicity. Repeating both parity classes would leave their
differences of rank one in these two positions, whereas the maximum
support spans. If only one corner repeats, flipping \(a\) gives
a three-to-one split. Orienting this to have three ones reaches
\(t\) and excludes any extra \(a+b'\). Now take the no-flip
assignment and orient the repeated corner to give both zeros.
These coincide among just \(r\) zeros, contradicting rank \(r\).
This leaves the full square. Its four points and \(a,b'\) are
a punctured Fano plane. At most one further \(a+b'\) is possible
by a single flip of \(a\), which leaves weight \(t-1\) on the
listed vertices.

Otherwise there are two different projections on \(J\), each
with one even and one odd offset. They give two edges of the
two-bit square. Parallel edges are impossible. Flipping their
common direction and a suitable subset of \(J\) makes all four
signs equal, exceeding the remaining allowance of two. Perpendicular
edges meet at a corner. Flipping just one of their directions
allows a maximum with three ones in the four-group, excluding
any extra \(a+b'\). Now flip exactly the positions of \(J\) on
which the two projections differ. Orient the affected pairs to
give two ones and the two offsets at the common corner to give
zeros. This reaches \(t\). Those two zeros sum to the sum of
the flipped zero basis vectors, also zeros. There are just \(r\)
zeros, contradicting their rank. This proves the proposition.

## A test on helper relations

For \(b=0\) the only active list at the optimum is the \(p\) lines
of Appendix C.2. For these lines, or either of the first two lists
above when \(b=1\), put \(c=|X|-h\). Given a strong blocking list
\(X\cup Y\), let \(Y\) also denote the matrix of the helper columns.
Write \(J_u\) for its positions vanishing on \(u\). In the following
test \(\mathbb F_2^{J_u}\) is embedded by zero extension.

**Corollary.** For each of these active lists a constant optimal count
is possible exactly when a single alternating form \(B\) on \(\ker Y\)
satisfies for all \(u\ne0\)
\[
 \operatorname{rank}\big(B|_{\ker Y\cap\mathbb F_2^{J_u}}\big)
             \ \ge\ L-2-c-2r_Y(u).
\]
In particular a necessary test before choosing \(B\) is
\[
           |J_u|+r_Y(u)\ge L-2-c.
\]
At \(h=4d\ge8\) this gives an exact minimization over helper
lists alone, with the \(p\) lines fixed in standard position. One
must allow zero or repeated helpers in this minimization.

Indeed \(c=p\) for lines with at most one singleton and \(c=p+2\)
for the punctured plane case. In each case the largest weight \(t\)
has \(2t-L=c\). The rank bound on that support in Appendix C.1
forces the active alternating form to have its full possible rank
\(c\). Thus its radical is precisely the evaluation space, and the
helper restrictions there are prescribed. The local width condition
holds for any nonsingular form on the quotient. In fact
\(r_X(u)\ge(c+p)/2\), since a punctured plane has at least two
independent zeros. Apply the splitting lemma. Splitting off the
active nonsingular part now gives exactly the displayed global
rank test of Appendix C.1. The proof there uses minimality of the
pool only to remove repeated and zero labels. Keeping these as
separate helper vertices leaves the rank computation, augmentation
and zero reading unchanged. The second inequality bounds the rank
of the restriction by its dimension. The full Fano case can still
be tested by the original criterion with helper extensions.

## Independent lines in the remaining residue classes

**Proposition.** At the optimal factor limit the active list contains
at least \(p-4\) independent lines for \(b=2\) and at least \(p-6\)
for \(b=3\). These estimates are useful for growing dimension. For
small dimensions the individual cases below can give more information.

Keep \(t,r,s\) from above. For \(s=0\) the disjoint even supports
outside a maximum basis in Appendix C.2 give at least \(p-1\)
lines. Otherwise put \(q=h-r\) and \(e=t-2r\). There are at least
\(q\) groups, and the allowance for the absolute signed sum is now
\(e+2|I|\). Any three group images are independent since the
maximizing functional takes value one on all of them.

For \(e\le1\) every group is balanced at no flips except possibly
one odd group. The pair differences have disjoint odd supports as
in Appendix C.2. Indeed two affected pairs on one flip already
consume eight in the mean square bound \((e+2)^2\), so for \(e=1\)
there could be just the odd group's unit imbalance left. The three
signs could then align, violating the bound three. Choose \(q\)
independent images. Of these at least
\[
        M=(4q-3e-t)/2
\]
are pairs, by charging four positions per nonpair with a discount
of at most three for the odd group. Among \(m\ge M\) such pairs
at most \(\lfloor(r-m)/2\rfloor\) have a nonunit difference.
Each unit difference gives a line, and the selected images and
the units are independently spanning in the quotient and in \(U\),
respectively. Substitution gives the following lower bounds.

| \(b\) | \(s\) | \(r-p\) | \(e\) | \(M\) | lines |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | \(p-1\) | \(p-2\) |
| 2 | 2 | 2 | 0 | \(p-2\) | \(p-4\) |
| 3 | 1 | 2 | 0 | \(p\) | \(p-1\) |
| 3 | 2 | 2 | 1 | \(p-2\) | \(p-4\) |
| 3 | 3 | 3 | 0 | \(p-3\) | \(p-6\) |

Only \(e=2\) remains, with \(b=3,s=1,r=p+1,q=p+2,t=2q\).
At no flips the mean square bound four allows at most four odd
groups. Four would all contribute one in magnitude with every
other contribution zero. This case deserves care since the four
signs need not be independent.

Choose \(q\) independent images. At most two further images occur,
since each singleton saves only one position from \(2q\) and there
are at most four. Including all groups, at most four singletons
and at most four groups of size three or more can occur, with the
latter paid for by singletons. Let \(g\) denote the number of groups.

* If \(g=q\), the absolute contributions can be aligned. There are
  either \(q\) pairs with at most one imbalanced, or two odd groups
  and at most one further nonpair. A flip affects at most two balanced
  pairs. Regard a position affecting two as an edge on those pairs.
  Two disjoint edges would give four affected pairs on two flips,
  exceeding the allowance six. Deleting the endpoints of any one
  edge therefore makes all remaining balanced pair supports disjoint.
  This leaves at least \(q-5=p-3\) independent balanced pairs.
* Suppose \(g>q\). There are at least two singletons. Write
  \(o=2\) or \(4\) for the number of odd groups. Their images have
  rank two or three respectively. Indeed with four, their images
  must sum to zero or the four signs could align at no flips. In
  either case their span contains no further group image, since
  all images take value one under the maximizing functional.
  Modulo this span the even group images are nonzero and have at
  most one independent relation. For \(o=2\) we have \(g=q+1\)
  and for \(o=4\) we have \(g\le q+2\). All even groups are
  balanced at no flips by the mean square bound.

  On a single flip there are at most three nonzero even-group
  contributions, by the mean square bound sixteen and the odd
  groups. If two or more occur, their images must be dependent
  modulo the odd span. Otherwise fix an extension on the odd
  span giving absolute sum at least two there, possible by the
  mean square on that span. Align the nonzero even contributions
  independently to exceed four. Thus any overlap of pair supports
  activates the unique relation, of size two or three. If it has
  size two, drop both groups. If it has size three, drop any two.
  At most one nonzero even contribution can now remain on each
  single flip. For a longer relation no overlap is possible and
  dropping one group suffices for independence. At most five
  nonpairs occur since the singletons must pay at least two
  positions for the excess group count, leaving at most two
  for a larger even group. More explicitly, four odd groups with
  two larger even groups would require at least six singletons.
  Hence at least \(g-5-2\ge p-4\) independent pairs have disjoint
  differences.

For \(p-4\) retained pairs in \(p+1\) coordinates at most two
differences can be nonunit. Bounds with nonpositive right side are
understood as vacuous.

## A uniform upper bound for common width

**Theorem.** For \(h\ge8\) one has
\[
 N_{=}(h)\le h+p+1+\left\lceil\log_{4/3}(7^p3^b)\right\rceil
            =\left(\tfrac32+\tfrac12\log_{4/3}7\right)h+O(1).
\]
The leading constant is less than 4.883. This improves the \(6h\)
common-width construction of Section 3.

Use the same \(X\) as in the dimension-nine construction and
\(a=1+\lceil\log_{4/3}(7^p3^b)\rceil\) independent uniform helpers
in the entire binary space. Two words disjoint on the active
positions cannot both be nonzero on any one line. Thus at most
\(7^p3^b/2\) unordered pairs of distinct nonzero messages require
an intersection. Each misses it with probability \((3/4)^a\).
The probability the combined list fails strong blocking is at most
\(3/8\), by the binary equivalence with intersecting supports.

Put \(d=h-1-p\). For any fixed nonzero \(u\) the number \(j\)
of vanishing helpers is binomial with parameters \(a,1/2\).
Averaging \(5^{-j}\) gives
\[
 \Pr(j\le d+1)\le5^{d+1}(3/5)^a .
\]
Conditional on \(j\), these columns are uniform independent points
of the \((h-1)\)-space \(u^\perp\). If \(j\ge d+2\), the probability
their rank is below \(d\) is at most \(4\cdot2^{-3(p+1)}\).
Indeed the number of \((d-1)\)-spaces is at most
\(4\cdot2^{(d-1)(p+1)}\) by counting ordered independent bases.
The denominator correction uses
\(\prod_{i\ge1}(1-2^{-i})\ge(1/2)(3/4)(1-\sum_{i\ge3}2^{-i})>1/4\).
The probability of containment in any specified one is
\(2^{-j(p+1)}\).

Summing both errors over the masks costs at most
\[
 \tfrac35\big(20(3/5)^{\log_{4/3}7}\big)^p
          \big(10(3/5)^{\log_{4/3}3}\big)^b+2^{b-p-1}
 \le \tfrac35(0.64)^4(1.43)^3+\tfrac14 <\tfrac58 .
\]
For the decimal bounds one can use
\((4/3)^{676}<7^{100}\) and \((4/3)^{381}<3^{100}\),
then raise to the hundredth power. Thus some choice passes both
rank tests. Repeated helper labels cause no problem since their
vertices are distinct. The same splitting proof gives width \(L\).
For zero, \(L-1=|X|+b-1\). If \(b=0\) the active subset has
nullity at least \(h-1\), and otherwise adding \(b-1\) helpers
leaves nullity at least \(h-b+1\).

The exact costs from dimension eleven onward remain open in general.
In particular the certificates at eleven and twelve prove existence,
with no exclusion at smaller admissible lengths.
