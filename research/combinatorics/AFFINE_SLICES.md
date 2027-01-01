# Twelve products are necessary at length 23

**Theorem (Affine positions).** Let a uniform binary input of any
dimension give a uniform distribution on 128 words of length 23, all
of the same parity, at mutual distance at least ten. Suppose each
coordinate is affine or a product of two independent linear forms
plus an affine form. Then **at most eleven positions are affine**.
If eleven are affine and the translation kernel is trivial, their
slopes have rank seven and just one possible configuration up to
linear equivalence and reordering. The finite checks below remove the
kernel hypothesis at equality and require two distinct planes to
intersect nontrivially.

Here a product is counted once per genuinely quadratic coordinate.
These are exactly the quadratics of polar rank two, since a rank-two
alternating form has a single symplectic pair and functions with
identical polars differ by an affine function. A seven-bit injective
encoder automatically has the required uniformity. The bound also
covers equal fibres with redundant inputs. It strengthens the
[earlier ten-product bound](POLAR_SCREEN.md#screening-nine-products)
and disposes of all the [ten-plane stabilizers](STABILIZER_ORBITS.md)
without enumerating any affine completions. A general two by two
affine determinant can have polar rank four. The bound leaves those
coordinates and the unrestricted size question open.

## Fixing four positions

Write \(a\) for the number of affine coordinates. Assume \(a\ge11\).
Suppose four of their slopes have rank \(r\le3\). On fixing any
attainable pattern there are \(M=128/2^r\) distinct words with that
pattern, since the input on each fibre is uniform and every word has
the same number of preimages. Delete the four fixed positions and
put the resulting words in the rows of an \(M\times19\) matrix \(R\)
with bits \(b\) represented by signs \((-1)^b\). Write \(G=RR^T\),
and let \(\mathbf1\) denote an all-ones vector. Off-diagonal entries
are at most \(-1\), so
\[
  0\le \|R^T\mathbf1\|^2\le M(20-M).
\]
Thus \(M=16\) and \(r=3\).

Every column sum is divisible by eight. Indeed on the affine input
fibre the average sign of a product plus an affine form belongs to
\(\{0,\pm1/2,\pm1\}\). If the two factors remain independent,
average over their common kernel first. The affine term either
cancels the sum or leaves a two-bit product plus an affine term.
Dependent factors give an affine restriction. Equal multiplicity
allows the same average over the 16 distinct rows. This argument
also gives divisibility by eight for the dot product of any column
with a surviving affine column, since multiplying the signs adds
an affine function to the bit.

The upper bound on the squared norm is 64. If it is positive,
exactly one column has sum \(\pm8\) and equality forces
\(G=20I-J\), where \(J\) is all ones. Then \(G\mathbf1=4\mathbf1\),
impossible since \(R(R^T\mathbf1)\) has entries \(\pm8\).
All columns are therefore balanced. Since distances are even,
\[
                 G=20I-J-4P
\]
where \(P\) has zero diagonal and nonnegative integer entries.
The equation \(G\mathbf1=0\) gives row sums one for \(P\).
By symmetry it pairs the rows in a perfect matching. Matched
rows have distance twelve and all other distinct rows distance ten.

Let \(y\) be a surviving affine sign column. The largest eigenvalue
of \(G\) is at most 24, since \(P\) is orthogonal. No two columns
can be equal up to sign, as their two outer products alone would
give a Rayleigh quotient of 32. Hence all other columns \(z\)
have \(z^Ty\) equal to zero or \(\pm8\). Expanding \(Gy\) first
by columns and then by the matching gives
\[
  \frac{y-Py}{2}=
  \sum_{z\ne y,\ z^Ty\ne0}\frac{z^Ty}{8}\,z .
\]
If there are \(t\) summands, every entry on the right has parity
\(t\bmod2\). Odd \(t\) would force \(Py=-y\), and taking the dot
product with \(y\) would give \(16=8t\), a contradiction. Thus
\(Py=y\) and the same dot product gives \(t=0\).

The surviving \(a-4\) affine columns are mutually orthogonal and
balanced, and constant on the eight matching pairs. This space has
dimension seven. Consequently \(a\le11\). At equality these seven
columns and the constant vector span **all** pair-constant vectors.
Every product column is orthogonal to that space and takes opposite
values on each pair. The same proof applies to every fixed pattern.
The word zero on all eleven affine positions and one on all twelve
products is therefore a translation period of the entire code.

## When every four slopes are independent

It remains to consider the case where every four affine slopes are
independent. Their joint rank is at most seven because the affine
projection has at most 128 values. Adjoin zero to the slopes in
\(\mathbb F_2^7\). The resulting set is Sidon, meaning that all sums
of distinct unordered pairs are distinct. For the correspondence
with linear codes and a size-twelve example see
[Czerwinski and Pott, Table 1](https://arxiv.org/pdf/2304.07906#page=7).
We give a short count that both rules out thirteen points and fixes
the equivalence type at twelve.

For any twelve Sidon points \(s\) take the binary kernel \(D\) of
the matrix with columns \((1,s)\). It has dimension at least four,
and its nonzero words have even weight at least six. A binary
linear code of dimension \(k\) and minimum distance \(d\) has length
at least \(\sum_{i=0}^{k-1}\lceil d/2^i\rceil\). Indeed deleting
the support of a minimum word drops the dimension by one, and
comparing the two lifts of a nonzero residual word gives residual
distance at least \(\lceil d/2\rceil\). Iteration proves the bound.
Since \(6+3+2+1=12\), \(D\) has dimension four and a generator has
no zero column.

Index the nonzero words by nonzero \(u\in\mathbb F_2^4\), with
weights \(6+2e_u\). Summing weights gives \(12\cdot8\), so
\(\sum e_u=3\). For any nonzero column label \(x\) Fourier inversion
gives its multiplicity
\[
 m_x=\frac1{16}\left(12-4\sum_{u\ne0}e_u(-1)^{u\cdot x}\right)
     =\frac12\sum_{u\cdot x=1}e_u .
\]
Indeed the transform of the column multiplicities is length minus
twice the corresponding weight. Integrality forces
\(\sum e_u u=0\). The three nonzero labels counted with
multiplicities \(e_u\) must be distinct and form the nonzero points of a
plane. Thus there are exactly twelve weight-six words. If thirteen
Sidon points existed, deleting any one would leave twelve six-subsets
summing to zero. Each such subset is counted seven times, whereas
\(13\cdot12\) is not divisible by seven. This proves \(a\le11\).

The formula for \(m_x\) also says that the generator uses every
label outside the annihilator of that plane exactly once. Its
stabilizer is transitive on those twelve labels by basis extension.
Consequently the codes \(D\) are permutation equivalent even with
one distinguished position. Taking that position to be zero in
the Sidon set, the other eleven columns of the original slopes are
determined up to a linear change. Indeed the augmented check
matrices have full row rank and the same kernel after relabelling.
The row change preserves their constant first row and fixes the
column \((1,0)\), so it acts linearly on the slopes.

## The remaining twelve-product case

With eleven affine positions the dependent case is excluded below.
The slopes have rank seven, since the twelve Sidon points give 66 distinct
nonzero sums. The affine projection alone thus separates all 128
words. Even with redundant inputs one can restrict to a seven-dimensional
section of the projection. Every product stays nonlinear there
by the bound just proved.

Use decimal masks for binary linear forms, a mask \(v\) evaluating
as the parity of the bits in \(v\mathbin{\&}x\). One representative is
\[
                 1,2,4,8,16,32,64,15,51,85,106 .
\]
The following table gives all five-subsets summing to zero and
the seven nonzero directions in the common kernel \(H\) of each.
The six other forms restrict to six different nonzero forms on
\(H\). The middle column lists directions changing three affine
positions, the last column those changing four.

| Five masks | Three changes | Four changes |
|---|---|---|
| 1, 2, 4, 8, 15 | 16, 32, 64, 112 | 48, 80, 96 |
| 1, 2, 16, 32, 51 | 4, 8, 64, 76 | 12, 68, 72 |
| 1, 4, 16, 64, 85 | 8, 10, 32, 34 | 2, 40, 42 |
| 2, 8, 32, 64, 106 | 4, 5, 16, 17 | 1, 20, 21 |
| 4, 8, 51, 85, 106 | 17, 34, 67, 112 | 51, 82, 97 |
| 16, 32, 15, 85, 106 | 5, 10, 67, 76 | 15, 70, 73 |

To check the representative, take its 55 pairwise XORs and the
eleven masks themselves. All 66 are distinct and nonzero. The
five-subsets can be read off by taking the last four masks as free
coefficients of a relation, and including the basis masks selected
by their XOR. Of the fifteen nonempty choices, six have total
weight five as displayed. Equivalently, the twelve weight-six words
of \(D\) include six through the marked point. The table gives a
test on just thirty directions before comparing all pairs of words.

### Two possible distance patterns

**Proposition (Six kernels).** For twelve products and trivial
translation kernel, every listed \(H\) must obey one of the following
two distance patterns and one of the three derivative patterns below.
If every nonzero derivative label has even multiplicity throughout the
thirty directions, the twelve planes must form six equal pairs.

Each coset of such an \(H\) yields eight sign rows of length 18
after removing the five fixed positions. There are two cases.

* All columns are balanced. Distances are ten except for a perfect
  matching at twelve.
* One column is unbalanced with sign sum of magnitude four.
  Distances are ten except for the pair of its minority entries,
  at fourteen.

To prove this, write \(R\) for the sign matrix and
\(RR^{\mathsf T}=20I-2J-4M\), where \(M\) has zero diagonal and
off-diagonal entries \((d-10)/2\). Thus
\(\|R^{\mathsf T}\mathbf1\|^2=32-4\mathbf1^{\mathsf T} M\mathbf1\le32\).
Each sum is a multiple of four by the rank bound on the restricted
quadratic. Two unbalanced columns would give \(M=0\) and
\(RR^{\mathsf T}\mathbf1=4\mathbf1\), although the sum of two vectors
with entries \(\pm4\) is zero modulo eight. With one such column
orient it to sum to four. The row sums of \(M\) are twice the
indicator of the two minority entries, proving the second case.
When all columns are balanced all row sums of \(M\) are one.

The alternatives are uniform over all cosets of each fixed \(H\).
Indeed an unbalanced column must have polar rank two there, since
a restricted affine coordinate is balanced or constant. Its two
product factors restrict independently, so changing coset changes
its linear term only by their span. Its imbalance persists, and
the two minority entries differ by the unique nonzero direction
in the common kernel of the factors on \(H\). Hence if this
direction belongs also to a second five-sum kernel, the second
kernel too must have the unbalanced type with that same exceptional
direction.

### A filter on the twelve planes

For a direction \(u\ne0\) the distance \(d(x,x+u)\) between
outputs gives the sum of derivative signs
\[
  S_u(x)=23-2d(x,x+u)=\sum_j \epsilon_j(u)(-1)^{(B_j u)(x)}
\]
where \(B_j\) is the polar at position \(j\) and
\(\epsilon_j(u)\) is a sign. Let \(O(u)\) consist of the **nonzero**
labels \(B_j u\) occurring an odd number of times. Those are exactly
the nonzero frequencies whose character coefficients in \(S_u\)
are odd. Hence a constant \(S_u\) forces \(O(u)=\varnothing\).
For each of the six kernels the only patterns left by this test are

* all \(O(u)\) empty,
* two directions with the same four labels and the rest empty,
* four directions with three labels each and the rest empty.

In the last case the four directions are precisely those with an
odd number of active products, where active means \(B_j u\ne0\).
Each triple sums to zero, and each label occurs in an even number
of triples. The test only needs the planes and the eleven slopes.

For the proof first suppose one column is unbalanced. Write it as
\(ab+\ell\). On \(H\) the linear part of \(\ell\) is
\(\alpha a+\beta b\), since otherwise the column is balanced.
Completing the product gives \((a+\beta)(b+\alpha)\) plus a function
constant on each coset of \(H\). Thus the minority pair in each
coset is cut out by the same two equations
\(a+\beta=b+\alpha=1\). In its direction \(S_u\) is three minus
eight times the indicator of this codimension-two affine space.
The three nonconstant Fourier coefficients are all \(\pm2\).
Consequently every \(O(u)\) on \(H\) is empty. Moreover each nonzero
label in the plane of this column must occur at least twice in
that direction.

In the balanced case let \(p(u)\) be the fraction of all starting
points at which \(u\in H\setminus\{0\}\) gives distance twelve.
The mean sign sum \(3-4p(u)\) is the sum of the inactive signs.
Thus \(4p(u)\) is an integer congruent modulo two to the number
of active products. The matching implies \(\sum p(u)=1\).
Active parity is linear, since the nonzero indicator of the pair
\((a(u),b(u))=(s,t)\) is \(s+t+st\) over the binary field and
the sum of the polar forms vanishes by output parity.

If active parity vanishes on \(H\), either one \(p\) equals one
or two equal \(1/2\). In the second case the two distance-twelve
events are complementary, so the two nonconstant spectra are
opposite. Their squared norms are four by the variance of \(S_u\)
and character orthogonality. Integer coefficients allow one
\(\pm2\) or four \(\pm1\), giving the first two patterns.

Otherwise the four odd directions all have \(p(u)=1/4\). Each
\(S_u\) has variance three, giving exactly three coefficients of
magnitude one outside zero. Their labels sum to zero since
\(\sum_j B_j=0\). The three frequencies span a plane, so the
distance-twelve event is a union of cosets of their common kernel.
Its density forces a single coset. The four events partition the
input space, hence the four nonconstant spectra sum to zero. This
proves the last restriction. Passing the six tests still leaves
the simultaneous affine terms to be determined.

### When all thirty directions have even multiplicities

Suppose \(O(u)\) is empty for all thirty directions. Work on
the seven-dimensional section above. The planes must span all
seven dimensions, since a nonzero common radical direction would
give a constant nonzero difference and hence a translation period.
Conversely in this case full span suffices for triviality. The
eleven affine positions separate the words, so any translation
period would act by a fixed input translation.

For each nonzero label \(v\), in every plane \(P_i\) containing
\(v\) choose a complementary basis vector \(w_{i,v}\). Set
\(c_v=\sum_{P_i\ni v}w_{i,v}\) modulo \(v\). The parity of the
multiplicity of label \(v\) at direction \(u\) is the function
\[
                  f_v(u)=(1+v(u))c_v(u).
\]
Testing the 127 choices of \(v\) and 63 nonzero quotient classes for
\(c_v\) against all 30 directions in the six kernels leaves only the
following pairs \((v,c_v)\), using the smaller representative.
\[
                         (24,8),(36,4),(87,2),(107,1).
\]
The four first entries have just one relation, their sum. Since
\(\sum_v v f_v(u)=0\) for every \(u\) by even parity, all four functions
must be the same, taking an absent one to be zero. Their nonzero
possibilities are distinct, as the support of \(f_v\) then spans
\(\ker v\). Thus every \(c_v\) vanishes modulo \(v\).

Keep only the \(m\) distinct planes of odd multiplicity. Any point
of their union is on at least three, since each incident plane gives
a distinct nonzero class modulo the point and the classes sum to zero.
Consequently the union has at most \(m\le12\) points. If \(m>0\)
and every degree is at least four, there are at most nine points and
each has at least eight neighbors. Every pair of points then lies
on a retained plane, so adjoining zero gives a subspace of cardinality
ten, impossible.

At a degree-three point the three planes give a line in the quotient
by the zero-sum property. The union therefore contains the seven
points of a binary three-space \(D\). If there are \(k\le5\) points
outside \(D\), each represented nonzero coset of \(D\) must contain
at least three of them. Indeed if it contains \(j\), a point in it
can have at most \(j-1+\lfloor(k-j)/2\rfloor\) incident planes, by
whether they meet \(D\) nontrivially. When any outsiders occur, at least four
are needed since each incident plane uses at least one other outsider.
For \(m\le10\) no outsiders are possible and the seven points support
at most seven planes, whereas \(m\) is even and at least seven. At
\(m=12\) there is at most one nonzero coset and the rank is at most
four. Both cases are impossible, proving \(m=0\).

### Excluding the period from four dependent positions

**Proposition (Dependent slopes).** At eleven affine positions every
four slopes are independent, even when a period is allowed.

Indeed, in the dependent case the seven surviving affine columns
separate the eight matching pairs in each slice. The eleven-position
projection therefore has \(8\cdot8=64\) values. Translate to zero.
This projection is a binary linear code \(E\) of dimension six.
Each value has two lifts, complementary on the remaining twelve
positions. Comparing one lift to both lifts of another value gives
minimum distance at least four on \(E\).

First we classify \(E\). The eleven columns of a rank-five parity
check are distinct, nonzero and contain no zero-sum triple. They
lie in an affine hyperplane avoiding zero. Otherwise some odd subset
sums to zero, since the equations requiring one linear functional to
be one on all columns would be inconsistent. A shortest such subset
is a circuit (a proper even relation would shorten it), so has size
five by the rank bound. These five columns span a four-space. In
each coset of this space the chosen columns must avoid differences
equal to any of the five. Identify the four-space with subsets of
five indices modulo complementation, by taking sums of the columns.
After translating a nonempty selection to contain zero, represent
each difference from zero by its unique even subset. Only two-sets
are allowed besides zero, and they must pairwise intersect, since
a four-set represents a singleton. At most four such two-sets exist
(they form a star or lie in a triangle). Two cosets then give at
most ten columns.

Thus \(E\) is even and the check columns are \((1,s)\) for eleven
distinct four-bit labels. The five omitted labels have affine rank
four or three. In rank three there is one relation among the augmented
columns, on four of them. Choosing an affine basis in either case
gives the two omitted sets in the table below. An affine change of
labels is a check-row operation.

Choose a linear section of the input onto \(E\). Write \(g(x)\) for
its twelve remaining bits, with \(x\) in six binary dimensions.
The full code has both \(g(x)\) and its complement above each value.
Write \(a(u)\) for the weight in \(E\), \(b(x,u)\) for the weight
of \(g(x+u)+g(x)\). Both are even. For \(u\ne0\),
\[
                   |6-b(x,u)|\le a(u)-4.
\]
We show that the half-distance modulo two
\(h(x,u)=(a(u)+b(x,u))/2\bmod2\) depends only on \(u\).
At \(a(u)=4\) it is identically one.

For an even binary vector \(z\), half its weight modulo two is
\(\sum_{i<j}z_i z_j\). Hence for fixed \(u\), \(h\) has degree at
most two in \(x\), since a quadratic derivative is affine. For fixed
\(x\), the difference \(h(x,u)+h(0,u)\) has degree at most two in
\(u\) as well. Indeed the derivative vector changes by a vector \(L\)
linear in \(u\), and the cross term on even vectors is the ordinary
binary dot product. In a product position with factors \(p,q\) the
only potential cubic term is
\[
             p(u)q(u)(p(x)q(u)+q(x)p(u)),
\]
of degree at most two since bits square to themselves. This is where
the single-product hypothesis enters.

On either projection the space of degree-at-most-two functions
vanishing at zero and on the weight-four directions has dimension
one, generated by \(a(u)/2\bmod2\). Its support spans all six
dimensions. The [checker](replay/check_affine_slices.py) verifies
these small ranks by elimination on monomial evaluations. Thus
\(h(x,u)=F(u)+(a(u)/2\bmod2)J(x)\), with \(F(u)=h(0,u)\).
The identity \(h(x+u,u)=h(x,u)\) gives every direction in that
support as a period of \(J\). Hence \(J=0\) since \(J(0)=0\).
Moreover \(F\) has degree at most three. For every fixed \(x\),
\(F(u+x)+F(u)\) equals \(F(x)\) plus the dot product of the
two section words at \(x,u\) translated by the word at zero.
It has degree at most two in \(u\), so taking coordinate differences
excludes monomials of degree above three.

For each nonzero direction put
\[
 t(u)=\mathop{\rm mean}_x ((6-b(x,u))/2)^2.
\]
It vanishes at \(a=4\). At \(a=6,8,10\), put \(k=(a-6)/2\).
The integer inside the square has parity \(k+F(u)\) and absolute
value at most \(k+1\), so
\[
                 (k+F(u))\bmod2 \le t(u)\le(k+F(u))^2.
\]
For every character \(\chi_v(u)=(-1)^{v\cdot u}\),
\[
       \sum_{u\ne0}\chi_v(u)t(u)\ \ge\
                      48\,{\bf1}_{v=0}-9 .
\]
Indeed the square is one sixteenth of the square of the sum of
twelve difference signs. Its constant term is \(12/16\) and each
cross term gives a nonnegative squared character sum after averaging
over \(x\) and summing over \(u\). The diagonal contributes nine.

| Omitted labels | Weight-four directions | Cubics | After trivial character | After adding each single character to the trivial one | After remaining tests |
|---|---:|---:|---:|---:|---:|
| 0,1,2,4,8 | 25 | 65536 | 57364 | 832 | 0 |
| 0,1,2,3,4 | 26 | 32768 | 26012 | 728 | 0 |

For reproducibility, order the eleven retained labels increasingly.
Adjoin the least word outside the current span in \(E\) as the next
basis vector, low bit first. Eliminate on all 41 nonconstant squarefree
monomials through degree three to impose value one on the weight-four
directions. Enumerate one solution plus every sum of kernel basis
vectors. For each nonnegative integer combination of character tests,
bound the left side above using the upper endpoint for positive
coefficients of \(t(u)\) and the lower endpoint for negative ones.
The fixed lists **CUTS** in the checker give the last eight and two
combinations respectively. The first entry counts trivial characters
and the rest list masks with repetition. For example, the last test
for the second projection adds masks \(27,45,54\) to the trivial
character. Their sum with the trivial character is four on the common
kernel and zero elsewhere. The lower bound is \(39-3\cdot9=12\).
These integer tests exclude every cubic. No claim about a general
nonlinear projection or a general weight-twelve period is needed.

### Two distinct planes must intersect

**Proposition (Disjoint planes).** In the rank-seven configuration,
on any seven-bit section, two distinct polar planes share a nonzero
mask. This holds for arbitrary multiplicities and translation kernel.

Suppose otherwise. Group the products by plane. The distance patterns
and character tests of the six kernels apply without a kernel
assumption, since they only use the indicated slopes, parity and the
product condition. Count nonzero labels of odd multiplicity over the
seven directions of each kernel, counting shared directions twice.
Their total is at most \(6\cdot12=72\). Every plane occurring oddly
contributes at least 20, because no other plane can supply its active
label. The minimum 20 follows by evaluating the six restrictions of
each of the 2667 binary planes. Thus at most three planes occur oddly.
Their number is even, and two different planes cannot have zero polar
sum since their images differ. All multiplicities are even.

There must be at least four distinct planes. Otherwise their span has
dimension at most six. If it is at most five, the common radical has
dimension at least two. Along this subspace every derivative is
constant, giving a translation kernel of dimension at least two by
injectivity. This contradicts the [quadratic kernel bound](FIVE_FACTOR_CODES.md#the-next-length).
If the span has dimension six, there are three planes with independent
joint bases. Use one product \(ab\) throughout each group, absorbing
basis changes into the affine terms. For any direction \(u\) one can
make the three product differences zero simultaneously. Indeed on a
pair of factors the equation is
\(a(u)b(x)+b(u)a(x)=a(u)b(u)\), soluble even in an inactive pair.
Thus deleting all quadratic terms preserves the distance bound and
injectivity, contrary to the affine-position theorem.

#### What the group slopes force

Write \(2k\) for the group size and \(l\) for the slope of the sum
of its bits. All group slopes XOR to the XOR of the eleven affine
masks. At direction \(u\) where the group is active, its sign
coefficient is \(2k-2j\), with \(j\) the number of derivative bits
equal to one at zero. Since \(j\bmod2=l(u)\), call the group
**forced** when active and \(l(u)\ne k\bmod2\). Its coefficient
then has magnitude at least two. No other group can change it.

On a balanced kernel, at most two directions have nonconstant sign
sum, each with one coefficient of magnitude two. Indeed active parity
is even and all coefficients are even, so only the single-frequency
alternative for the matching can vary. The unbalanced case is
impossible. In the exceptional direction all three labels in the
unbalanced column's plane would have to occur, but its entire group
is inactive there and all other planes are disjoint from it. Thus
each kernel permits at most two forced occurrences in total.

For one group and one kernel this count cannot be one. For odd \(k\)
it is the size of \(\ker l\) in the kernel minus the size after also
annihilating the two factors. The former size is at least four.
For even \(k\) start instead with the set \(l=1\), either empty or
of size four, and subtract its intersection with the common radical,
either empty or of power-of-two size. Consequently the sets of kernels
used by different groups are disjoint. A zero slope with odd \(k\)
would force at least four directions on a kernel where the plane is
active. A zero slope with even \(k\) never forces a contribution.

#### Testing the remaining directions

For arbitrary \(u\), let \(n\) be the number of forced groups and \(r\)
the rank of their labels. The maximum over starting inputs of the
total active sign contribution is at least
\[
                        b(u)=\max(0,4r-2n).
\]
Here is why larger coefficients and optional contributions do not
invalidate the bound. There are at least four groups and twelve
positions, hence at most one group of six or two of four, with all
other groups of size two. Unforced nonzero coefficients have magnitude
four and their labels are independent, since there are at most two
and they are distinct. Include these \(j\) labels first in a basis
for all contributing labels. If a forced coefficient has magnitude
six, it is the only one of that magnitude and there are no optional
nonzero terms, so include it first instead. Complete the basis to
rank \(R\) with forced labels. The independent signs can all be made
positive. Every remaining coefficient has magnitude two. This gives
at least
\[
               4j+2(R-j)-2(n-R+j)=4R-2n .
\]
The mean is zero, and \(R\ge r\). This argument will also let us
increase \(r\) when a particular optional label is known to contribute.

For \(s=1,2,3\) take the common kernel \(K\) of any \(s\) affine
slopes. The inactive signs sum nonnegatively on \(K\) since each
is a character on the subspace where its polar label vanishes.
The affine signs contribute at least \(s|K|\). Sum the maximum
sign sums on \(K\), including the value 23 at zero, to obtain
\[
       \sum_{u\in K} b(u)\le (3-s)2^{7-s}+20
                              \ \in\ \{148,52,20\}.
\]

Enumerate every plane as \(a<b<a\mathbin{\rm xor}b\), and every
nonzero \(l\). Use O and E for odd and even \(k\). Exactly 15252
O choices and 1873 E choices force at most two occurrences on
each kernel. Omit groups of type E with \(l=0\) temporarily.
Choose groups in a fixed order within types, requiring disjoint
point sets and disjoint sets of used kernels, then test the slope
XOR. Repetitions in the following list of possible multiplicities
are intentional. A six has the same forced test as a two.

| Group sizes before omissions | Types tested | Choices | \(s\) | Smallest maximum over \(K\) | Survivors |
|---|---|---:|---:|---:|---:|
| 2,2,2,2,2,2 | OOOOOO | 1064 | 1 | 184 | 0 |
| 4,2,2,2,2 | EOOOO | 9120 | 1 | 168 | 0 |
| 4,2,2,2,2 or 6,2,2,2 | OOOO | 17008 | 2 | 60 | 0 |
| 4,4,2,2 | EEOO | 1608 | 1 | 152 | 0 |
| 4,4,2,2 | EOO | 8460 | 2 | 56 | 0 |
| 4,4,2,2 | OO | 2250 | 3 | 16 | 24 |

#### Two groups of four with zero total slope

Take one omitted group on plane \(P\), writing the four coordinates
with the same product. The four affine terms have slopes whose
differences span a space \(D\) of dimension at most two, by the zero
sum. In an active direction the coefficient has magnitude four
exactly on \(D^\perp\), where all four derivatives agree. Thus
\[
                  D^\perp\setminus P^\perp
\]
must avoid the thirty directions. If \(D=P\), deleting these four
products preserves every distance. Inactive product differences
are zero and active directions always have two of the four bits
changing, with or without the common product. This violates the
affine-position bound. Otherwise enlarge \(D\), if needed, to any
plane different from \(P\). This can only shrink the displayed set,
so the remaining directions still guarantee a coefficient of
magnitude four.

There are 5882 ordered plane choices \((P,D)\) with \(P\ne D\)
passing the avoidance test. For each of the 24 survivors take all
such choices with \(P\) disjoint from the two already chosen planes.
In each guaranteed direction increase \(r\) by one if the label
from \(P\) is independent of the forced labels. The two original
labels, when both present, are distinct and independent. Hence it
suffices to check that the new nonzero label differs from the XOR
of the present labels, as equality with either single label is
already excluded. The strengthened bound for \(s=3\) fails on all
105432 choices. No test on the second omitted group is needed.

This leaves the case of intersecting distinct planes. The group
counts above would no longer be valid because contributions from
different planes can cancel at a common label. The unrestricted
code question does not require a quadratic encoder at all.

### Replay and use

Run the [slope checker](replay/check_affine_slices.py) with assertions
enabled, using Python 3.10 or later and its standard library.

~~~sh
python3 research/combinatorics/replay/check_affine_slices.py
~~~

It checks the two projections and their cubic exclusions, the disjoint
plane counts, the table of kernels by evaluating all masks, and the four
\((v,c_v)\) possibilities by testing the displayed formula. As
a separate check of the slope classification, fix a basis chosen
among the slopes. Each of the four extra masks has weight at least
four, and their pairwise sums have weight at least three. Keep
the unordered quadruples passing the 66-sum test. All 21,840
normalized lists are reached from the displayed one by adjacent
basis swaps and exchanges of a basis element \(e_i\) with an
extra mask \(x\) having bit \(i\) set. The latter is the
involution \(v\mapsto v+v_i(x+e_i)\). The lower bound of twelve products itself is
independent of these computations. Excluding dependent quadruples at
equality uses the cubic tests. The disjoint plane proof uses the
quadratic part of the [kernel argument](FIVE_FACTOR_CODES.md#the-next-length),
including its split character certificates.

The function **passes** takes twelve pairs of basis masks in
the displayed affine coordinates. It checks full span, the polar sum,
a nontrivial intersection of distinct planes, the three local patterns
and the even-multiplicity conclusion.
A positive return is only a necessary condition. The internal run
used Python 3.12.3.
