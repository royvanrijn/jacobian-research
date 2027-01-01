# Screening polar matrices for 128 words of length 23

We seek a quadratic encoder on seven binary inputs with 128 distinct
even-weight outputs of length 23 and minimum distance at least ten.
The [unrestricted table](https://aeb.win.tue.nl/codes/binary-1.html)
lists \(96\le A(23,10)\le150\). The exclusions below leave the
unrestricted bounds unchanged.

For the main exclusion assume trivial translation kernel and polar
rank at most two at each position. The translation kernel consists
of all \(w\) for which \(C+w=C\). A product means a genuinely
quadratic position, counted with multiplicity. Such a position is
\(a_i b_i+\ell_i\) for independent linear forms \(a_i,b_i\) and an
affine form \(\ell_i\). Its polar plane is the span of \(a_i,b_i\).
Over the binary field this plane determines the alternating matrix
\(a_i\otimes b_i+b_i\otimes a_i\). A basis change adds at most a
linear term to the product. Every such position has a two by two
affine determinant reading. General affine determinants may have
higher polar rank.

## Screening nine products

**Theorem (At least ten products).** Under the main hypotheses at
least ten of the 23 positions must be genuinely quadratic.

In fact it suffices to assume that the polar planes together span
the full seven-dimensional dual space, in place of the trivial
translation kernel. A direction annihilating the span gives a
constant derivative and hence a nonzero period by injectivity.
This is the only use of triviality, also in the earlier reduction
through eight products. The kernel bound on a *replacement* code
applies regardless of the kernel of the original code.

### Independent choices in a single direction

Translate the zero message to zero. Write \(Q_i\) for the quadratic
part, \(L_i\) for the linear part, \(B_i\) for the alternating matrix
of \(Q_i\). For affine coordinates put \(Q_i=B_i=0\). Even weight
requires \(\sum_i B_i=0\). This removes the quadratic part of the
parity condition, leaving just the linear equations on the slopes.
For direction \(u\ne0\) the derivative in position \(i\) is
\[
   (B_i u)\cdot x+z_i,\qquad z_i=Q_i(u)+L_i(u).
\]
Group identical \(v=B_i u\), including zero. If a group has size
\(m_v\) and \(j_v\) of its offsets are one, its sign coefficient
is \(m_v-2j_v\). The direction passes precisely when integers
\(0\le j_v\le m_v\) exist with \(\sum_v j_v\) even and
\[
              \max_x\sum_v(m_v-2j_v)(-1)^{v\cdot x}\le3.
\]
Indeed the sum equals 23 minus twice the derivative weight, and
its parity constraint on the offsets gives even weight for all
starting points. Here the offsets are free in this direction only.

Let \(a\) be the number of active positions (\(v\ne0\)), \(D_u\)
the image of \(x\mapsto((B_i u)\cdot x)_i\) on them, \(r=\dim D_u\)
and \(\rho\) its covering radius on these \(a\) positions. At most
\(23-a+\rho\) can be guaranteed as the minimum derivative weight,
and this is attained without parity by setting all inactive bits
to one and taking a farthest coset on the active positions. Every
word in the coset has the same parity. If the bound is odd and at
least eleven, changing one offset restores parity with loss at most
one. Thus the independent test is exactly \(a-\rho\le13\).
In particular **every direction passes for at most thirteen products**.
The important restriction is that the offsets in different directions
must come from the same linear forms.

### A simultaneous necessary condition

Use the [seven-bit argument](SEVEN_BIT_CODES.md#how-many-nonlinear-coordinates)
for the previous lower bound of nine products, its shortening test
and its subspace inequality. Suppose there are nine products. The
fourteen affine slopes must be distinct and nonzero. Put
\(b(u)=a-2\rho\ge2r-a\), \(b(0)=0\). Every offset gives a maximum
active sign sum at least \(b(u)\). For \(s\) selected affine slopes
with common kernel \(H\),
\[
                \sum_{u\in H}b(u)\le(3-s)|H|+20 .
\]
Indeed the inactive signs do not vary with \(x\). Each sums
nonnegatively on \(H\), since on the subspace where a product is
inactive its derivative sign is a character. The selected slopes
contribute \(s|H|\). The full sign sum is bounded by three except
at zero, where it is 23.

The resulting limits for zero, one, two and three slopes are
404, 148, 52 and 20, respectively, including dependent triples.
For speed use the unnormalised Walsh transform
\(\widehat b(c)=\sum_u b(u)(-1)^{c(u)}\). For a list of \(s\)
slopes take the mean of \(\widehat b\) at all \(2^s\) subset sums,
with repetitions. This expands the common-kernel indicator, giving
the left side exactly. Keep slopes passing the single tests, join
pairs passing the pair tests and require fourteen mutually joined
slopes. For the stronger test every triple must also pass. Branch
in increasing order, retaining only candidates satisfying every new
pair and triple with the selected slopes. Prune when too few remain.

### Exhausting the polar planes

The [nine-product checker](replay/check_nine_products.cpp) uses
the graph reduction proved in the seven-bit note, following
[Danielsen and Parker, Theorems 6 and 11](https://arxiv.org/abs/math/0504522).
The eighteen forms span seven dimensions, since a common radical
would give a period. Their joint image is totally isotropic by the
polar sum. Extend to dimension nine. Up to changes of basis in
each pair this gives the graph pairs \(x_i,(Ax)_i\) for a symmetric
binary matrix \(A\) with zero diagonal. Vertex permutations and
local complementation preserve the allowed restrictions with all
affine terms free.

Start with one vertex. Extend each preceding representative by
every possible neighbourhood, then traverse local complementations
up to vertex permutations. These operations on the old graph lift
to the extended graph, with the extra neighbourhood unrestricted.
For relabelling, refine vertex colours by degrees and neighbour
colours and minimise the edge string over permutations within ties.
Permuting a class of twin vertices leaves the graph unchanged.
Equal keys exhibit an actual relabelling. The counts at orders two
through nine are \(2,3,6,11,26,59,182,675\), with 274668 unlabelled
graphs visited at order nine.

For each of the 675 graphs use all 43435 two-dimensional spaces
of equations on nine bits. Take the two smallest nonzero masks
\(f<g<f\mathbin{\mathrm{xor}}g\) in each and eliminate their pivots.
Discard any restriction in which a product pair becomes dependent.
There are 18488344 remaining presentations, including repetitions.

| First applicable test | Presentations |
| --- | ---: |
| 0. Simultaneous linear replacement | 983085 |
| 1. Sum of \(2r-a\) exceeds 404 | 3327799 |
| 2. Sum of \(b\) exceeds 404 | 6006411 |
| 3. No fourteen slopes pass the single and pair tests | 7936241 |
| 4. Direct component spanning as many dimensions as products | 30488 |
| 5. Retained for further tests | 204320 |

For test 0 extend \(D_u\) by zeros on inactive products and use
\(Q\) on the nine products. Solve \(Bu+Q(u)\in D_u\) for every
nonzero \(u\) simultaneously, by testing against a basis of
\(D_u^\perp\). This is a linear system on 63 bits. Replacing
\(Q(x)\) by \(Bx\) would preserve injectivity and the distance
bound since all new differences already occurred in the same
direction. This contradicts the [length-23 kernel bound](FIVE_FACTOR_CODES.md#the-next-length).
For tests 1 to 3 compute each radius by breadth-first distances
from the zero syndrome using single active coordinate flips.
Test 4 uses the direct-component argument of the seven-bit note.

The survivors reduce to 366 representatives. Incidence degrees
and active counts only select possible matches. To discard a case,
the checker matches planes bijectively and tries all six ordered
bases in each target plane. It maintains an injective linear map
on the span constructed so far. Adjoining a new generator maps
the translate of that span to the corresponding translate by its
image. At completion the map is an isomorphism of seven-spaces.

* The triple test excludes 342 representatives.
* Three more admit a direct linear replacement. Split the planes
  into two nonempty parts with complementary spans. Test the same
  linear system as in test 0 on one part alone, using all masks
  annihilating the restricted derivative image. The starting
  points for the two parts can be chosen independently since their
  spans are complementary. Replacing the first part leaves a common
  radical of dimension at least two, again violating the kernel bound.
* Each of the last 21 representatives has one to three disjoint
  pairs of equal planes. The sum of the two positions of a pair
  has a nonzero slope by shortening. Try all 127 slopes per pair.
  For an active pair its two offsets must sum to that slope on
  \(u\). For each partial assignment minimise the maximum active
  sign sum over compatible active offsets, enumerating all offsets
  and all 128 starting points. This strengthens \(b(u)\). Inactive
  pairs still satisfy the previous nonnegative sum argument.
  Apply the subspace and fourteen-slope tests including triples
  after each choice. No branch survives.

This proves the theorem. No time limit or heuristic rejection is
used for these finite exclusions.

## Five doubled planes

**Proposition (Five doubled planes).** Consider an even quadratic
seven-bit encoder of length 23 and size 128 with thirteen affine
positions and five pairs of positions having the same rank-two
polar matrix within each pair. If the planes together span seven
dimensions, the minimum distance is at most eight. This includes
every such encoder with trivial translation kernel, and excludes
every choice of affine terms for the ten-product example of the
seven-bit search.

**Proof.** Write the five products as \(Q_i=a_i b_i\), absorbing
changes of basis in a plane into the affine terms. The ten forms
span dimension seven by hypothesis.
The three-dimensional space of relations has a generator matrix
with ten columns. A change of basis within a pair allows us to
retain just the span of its two columns in the three-space. This
gives 15 possibilities, including zero and the whole list of lines
and planes. Conversely recover the forms by taking the ten coordinate
vectors modulo the row space. The [verifier](replay/check_five_pairs.cpp)
enumerates unordered lists of five spans, identifying changes of
basis by all 168 invertible maps. It discards deficient relation
matrices and dependent pairs in the quotient. There are 109 cases.

For a direction \(u\) put \(T_u(x)=Q(x+u)+Q(x)+Q(u)\),
\(D_u=\operatorname{im} T_u\) on the five positions before duplication.
Try coordinate projections \(P\) onto subsets whose removal leaves
at most five independent forms. Require \(P D_u\subseteq D_u\)
for every \(u\) and solve simultaneously for a linear map \(B\)
such that \(Bu+P Q(u)\in D_u\). The verifier tests the requirements
against all vectors annihilating \(D_u\). Replace \(Q\) by
\((I-P)Q+Bx\), retaining both copies and their original affine terms.
Every resulting difference in direction \(u\) is still realized by
the original map in that direction, since
\((I-P)T_u(x)+Bu+P Q(u)\in D_u\).
Hence the new encoder is injective with distance at least ten, but
its kernel has dimension at least two by the common radical of the
remaining products. The length-23 kernel bound excludes 83 cases.

In the last 26 cases let \(l_i\) be the slope of the sum of the two
positions in pair \(i\). These slopes are nonzero and the thirteen
affine slopes are nonzero and distinct by the shortening argument in
[the seven-bit note](SEVEN_BIT_CODES.md). For each \(u\) process the
nonzero rows of \(T_u\) in each of the 120 orders of the five pairs.
Give an independent new row score \(+1\), a dependent row \(-1\)
and a zero row zero. Write \(c_i(u)\) for its total score.
The two active signs in pair \(i\) cancel unless \(l_i(u)=0\).
On the greedily selected basis one can simultaneously make the first
sign in each pair positive by solving for \(x\). The other active
pairs cost at most two each when their signs agree. Averaging over
orders bounds the maximum active sign sum below by
\[
               \frac{2}{120}\sum_i c_i(u)[l_i(u)=0].
\]
This choice of basis need not depend on the unknown slopes.

Take any \(s=2,3\) of the thirteen affine positions, with common
slope kernel \(H\). As in the seven-bit note, inactive signs have
nonnegative sum on \(H\). The full sign sum is at most three away
from zero and equals 23 there. Consequently
\[
 \sum_i F_i(l_i)\le 60((3-s)|H|+20),\qquad
 F_i(l)=\sum_{u\in H}c_i(u)[l(u)=0].
\]
The right sides are respectively \(120\cdot26\) and \(120\cdot10\),
including dependent triples. With \(U=H^\perp\),
\(2|U|F_i(l)=\sum_{z\in U}(\widehat c_i(z)+\widehat c_i(z+l))\)
by character orthogonality.

For each pair or triple of proposed affine slopes retain \(l\ne0\)
for pair \(i\) only if \(F_i(l)+\sum_{j\ne i}\min_{k\ne0}F_j(k)\)
meets the displayed budget. Build the thirteen slopes in increasing
order, intersecting these five lists on every new pair and triple.
An empty intersection or too few remaining candidates prunes the
branch. Every feasible set must occur, since the true slopes would
persist in the five lists. All 26 trees close after 5591398 visited
nodes in total. The checker separately repeats the screen on the
particular five planes of the search example. This proof assumes
neither pairwise independence of columns nor a choice of affine
terms. It leaves other ten-product configurations open.

The dimension matters to this screen. For example take the five
planes with basis masks
\[
           (1,2),\ (4,8),\ (16,32),\ (16,37),\ (32,37).
\]
They span six dimensions. The checker verifies that the replacement
test above fails to exclude them, and that the affine slopes
\[
     2,3,8,12,16,48,50,53,56,64,74,119,125
\]
leave \(1,4,32,37,21\) in the respective five lists after all
pair and triple tests. These are individual survivors. Taken
together their sum differs from the sum of the thirteen slopes
by mask 15, violating even parity. This example only checks the
limits of the necessary conditions.

## Reassigning the affine terms of the ten-product example

The first distance-eight example of [the search](replay/search_seven.cpp) has five
polar planes, each repeated twice. In binary masks their bases and
the set of its thirteen affine slopes are
\[
 P=((121,53),(4,20),(54,2),(10,98),(93,76)),\qquad
 A=\{123,20,7,90,87,3,2,54,68,50,11,32,96\}.
\]
The planes span all seven dimensions. The preceding proposition
already excludes this example with every affine term free. The
following separate calculation tests how many choices survive
the independent sign test and how to solve the simultaneous
constraints exactly.

**Proposition (Up to four replacements).** No even code of length
23 on seven bits with 128 words and distance at least ten
has these ten polar parts and at least nine of the thirteen slopes
in \(A\) among its affine positions. All ten linear terms on the
products may change. Constants have no effect on distance and we
can translate the all-zero input to the zero word. This exclusion
allows arbitrary translation kernels. The length-21 and length-22
bounds in [the seven-bit note](SEVEN_BIT_CODES.md) show that the
affine slopes of a solution must be distinct and nonzero.

Here is the [exact search](replay/check_pair_slopes.cpp).
For direction \(u\ne0\) let \(w(u)\) be the number of the chosen
thirteen slopes nonzero on \(u\). For \(P_i=(a_i,b_i)\) write
\(Q_i=a_i b_i\), and let
\(t_i=a_i(u)b_i+b_i(u)a_i\).
Let \(z\) count the inactive **positions** among the ten products,
so each \(t_i=0\) contributes two. The mean derivative weight over
the starting point is at most \(w+5+z/2\). This bound is attained
pointwise by assigning opposite signs within each active pair and
ones to inactive positions. If that weight is odd, changing any one
derivative bit drops the minimum by at most one and restores parity.
The exact independent-sign test is therefore \(w\ge5-z/2\).
When generating possible replacements of affine slopes we can cut
a branch if even setting all remaining slopes to one on a direction
fails the test. The omitted completions are counted by the binomial
coefficient.

At equality every inactive derivative must be one and every group
of equal nonzero \(t_i\) must have half its derivatives one at the
zero starting point, by independence of distinct characters. Taking
this latter count modulo two gives one linear equation per group.
The terms \(Q_i(u)\) cancel within each pair, and they vanish on
inactive positions. Impose these equations and the seven parity
equations by elimination on the seventy product-slope bits.

To finish, solve for two linear maps \(d,r\) from seven bits to
five bits. Their values give the pairwise slope differences and
the first slope of each pair. The two derivatives at starting point
\(x\) in pair \(i\) are
\[
       e_i=r_i(u)+Q_i(u)+t_i(x),\qquad e_i+d_i(u).
\]
For each \(u\) tabulate all \(32^2\) choices of \(d(u),r(u)\).
The test is that
\[
              w(u)+\operatorname{wt}(d(u))
                  +2\#\{i:d_i(u)=0,\ e_i=1\}
\]
is even and at least ten for every vector in the image of
\(x\mapsto(t_i(x))_i\). Project to domains for \(d\) first. On
fixing \(d\) use the corresponding domains for \(r\). For either
map replace the domain at \(u+v\) by its intersection with the
sum of the two domains at \(u,v\) for distinct nonzero directions.
The checker can skip large-domain tests for speed but always
checks singleton pairs. Branch on every value of a smallest
nonsingleton domain. Empty domains exclude a branch. At singleton
leaves all additive identities hold, which is exactly linearity
with the zero value at zero.

| Replacements | Slope sets | Independent signs | Linear equations | First propagation on \(d\) | Solutions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1 | 0 | 0 | 0 |
| 1 | 1482 | 65 | 0 | 0 | 0 |
| 2 | 502398 | 5539 | 25 | 2 | 0 |
| 3 | 68772704 | 339163 | 3870 | 78 | 0 |
| 4 | 4771106340 | 13584406 | 197562 | 5366 | 0 |

In total, 13929174 of 4840382925 sets pass the independent tests,
201457 pass the linear equations, and 5446 survive the first
propagation. None solve the simultaneous constraints.
Row \(k\) starts with \({13\choose k}{114\choose k}\) sets.
The controls recover a distance-eight solution using the original
pair differences and reject a corrupted nonadditive assignment.

## Reproduction

Run from the repository root with GCC 13.3, assertions enabled.
The first program uses OpenMP. All three are internal finite checks.

    mkdir -p .scratch
    for k in nine_products five_pairs pair_slopes
    do
        g++ -O3 -march=native -Wall -Wextra -Werror -fopenmp -std=c++17 \
            "research/combinatorics/replay/check_$k.cpp" -o ".scratch/$k" || exit 1
        OMP_NUM_THREADS=7 ".scratch/$k" || exit 1
    done
