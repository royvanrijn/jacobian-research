# The length-23 search and exact group patterns

The target is 128 binary words of length 23 and minimum distance ten.
[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html) lists
\(96\le A(23,10)\le150\). See the [upper bound of 149](BINARY_23_UPPER.md).
Here are two exclusions, finite searches and a construction transferring
distances to exact two-primary groups.

Use \(C_i,f_i\) from [the five-factor construction](FIVE_FACTOR_CODES.md).
Numbers describing words have bit zero first. A quadratic map here
has degree at most two on the binary cube. The periods \(w\) satisfying
\(C+w=C\) form the translation kernel. Distances are Hamming distances.

## The proposed extension

**Theorem (Keeping the first half).** Each \(C_i\) has covering
radius eight. No distance-ten code of length 23 can contain more than
64 words if puncturing one position gives a set containing any \(C_i\).
More generally suppose the punctured code contains the 64 distinct words
\[
                        f_2(x)+w h(x)
                    \quad (x\in\mathbb F_2^6)
\]
for a fixed 22-bit mask \(w\) and a quadratic Boolean function \(h\).
Then the sharp maximum is 76. The same maximum holds if instead
the 64 projections are specified by any quadratic map agreeing with
\(f_2\) on at least 41 labelled inputs.

**Proof.** Puncturing preserves size and leaves minimum distance at
least nine. Conversely appending parity to a distance-nine code gives
distance at least ten. The [covering check](replay/check_extension.py)
compares all \(2^{22}\) possible words against the three sets. Every
word has distance at most eight from some member. Words attaining
eight are 1469 for the first two codes and 7339 for the third. Thus
even one new word is impossible, whatever the appended bits.

### Exact Boolean constraints

For \((f_2(x)+tL(x),t)\), write \(W_x=f_2(x)\) and introduce
22 Boolean variables \(Y_{xj}\) for each row at \(t=1\).
The polar form of \(q\) is \(q(s+r)+q(s)+q(r)+q(0)\).
For \(q=uv+\ell\) with independent linear forms \(u,v\) and affine
\(\ell\), its matrix has row space \(\langle u,v\rangle\).
Adding \(tL\) preserves rank two precisely when the slope of \(L\)
is in this plane. The new border is this slope, and an alternating
matrix gains two in rank if the border lies outside its row space.
At an affine coordinate any slope is allowed. Constants are always free.

For the specified labelling there are 18 planes and four affine
positions. This gives \(18\cdot3+4\cdot7=82\) coefficient bits.
The [SAT replay](replay/check_extension.py) uses these Boolean equations
and cardinality constraints.

| Constraint | Number |
| --- | ---: |
| \(Y_{xj}=W_{xj}+L_j(x)\) over the binary field | 1408 |
| \(\sum_jY_{xj}=1\bmod 2\) | 64 |
| \(d(Y_x,W_z)\ge9\) for all ordered \(x,z\) | 4096 |
| \(d(Y_x,Y_z)\ge10\) for \(x<z\) | 2016 |

The fixed first half is checked separately. For \(Y_0\) alone the 64
cross constraints at threshold eight are satisfiable. Raising that
threshold to nine makes them unsatisfiable, as is the full formula.
The covering proof certifies the result independently of the SAT solver.

### Changing the first half

A nonzero function of degree at most two in six bits has support
of size at least 16. Fix the variables outside a highest-degree
monomial. The sum over the remaining cube is one modulo two.
Two distinct nonzero such functions have supports with union of
size at least 24, by adding their two weights and the weight of
their sum and dividing by two. With 41 agreements, the vector
difference is supported on at most 23 inputs. Its nonzero components
therefore coincide. This proves the claimed reduction to \(w h\).

Here are the details of the [finite exclusion](replay/check_rank_one.cpp).
Take \(w\ne0\) and normalize \(h(0)=0\) by translation. Put
\[
       N(v)=\{i:d(v,W_i)<9\},\qquad T=\{i:h(i)=1\}.
\]
On the 64 inputs join \(i,j\) when \(j\in N(W_i+w)\). A switch
preserves the distance threshold precisely when \(h\) is constant
on each connected component. Indeed only pairs with one switched
endpoint change distance. A component larger than 48 rules out a
nonconstant switch by the weight bound on \(h,1+h\).

Of all \(2^{22}-1\) nonzero masks, 9599 survive this test. The edge
equations are linear in the 21 coefficients of the singletons and
pair products. A further word \(v\) can be used exactly when
\[
                  N(v)\subseteq T,\qquad N(v+w)\cap T=\varnothing .
\]
When the solution dimension is at most twelve the checker enumerates
all 44509 nonzero solutions across those masks, grouping the 13722
different supports after optional complementation. Complementation
translates the set by \(w\). The search for \(v\) groups words by
the first sixteen bits of \(N(v)\), testing only submasks of the
corresponding part of \(T\), then both full conditions. For the other
24 masks, instead enumerate every \(v\), impose both conditions as
linear equations on \(h\), and list all surviving solutions. This
reversal omits only switches with no possible extension.

In total 564420 normalized switches have at least one candidate.
The largest list has 60 words. Join candidates at mutual distance
at least nine. A recursive clique test, retaining only later neighbours
of each chosen vertex, gives a maximum of twelve additional words.
Every clique occurs in increasing order. A list no larger than the
current best can be skipped.

For equality take \(w=434728\) and the support of \(h\) encoded by
the 64-bit integer \(650217119196143760\). Its weight is 16. Its
squarefree monomials have variable masks \(4,5,6,12,33,34,36,40\).
Append these twelve 22-bit words and then extend all 76 by parity.
\[
\begin{gathered}
4104969,\ 4057530,\ 3589474,\ 3474845,\ 2455629,\ 2396374,\\
1977684,\ 1927143,\ 995989,\ 848490,\ 480312,\ 441507 .
\end{gathered}
\]
This example agrees on 48 labelled inputs and attains both maxima.
There is no quadratic restriction on the twelve extra words.

## How many nonlinear coordinates

**Theorem (At least nine products).** Suppose an injective quadratic
encoder on seven bits has length 23, only even-weight words,
minimum distance at least ten and trivial translation kernel.
If every output has polar rank at most two, at least nine of the
23 outputs are genuinely quadratic.

This rules out fifteen or more affine positions in such a code.
The polar-rank condition includes all products plus affine forms
and all balanced two by two affine determinants, by the
[balanced determinant test](FIVE_FACTOR_CODES.md). Replacing a
position by the parity of the others can increase its polar rank.

**Proof.** The length-22 bound of the five-factor note excludes a
constant position. Two positions differing by a constant are impossible
as well. Fix their more frequent pattern and delete them. The result
has at least 64 words at length 21 and distance ten, all of the same
parity. Translate to even words.

In the [binary Krawtchouk convention](https://arxiv.org/abs/1212.1913)
write \(X=21-2d\), where \(d\) is the distance, and \(K_j\) for
the elementary symmetric sum of degree \(j\) in the 21 difference signs.
Then
\[
 (X-1)(X+7)(X+11)=280+120K_1+34K_2+6K_3 .
\]
The right side sums to at least 280 times the square of the code
size over ordered pairs, since each \(K_j\) sums to a sum of squares.
The left side is 17920 on the diagonal and nonpositive elsewhere.
Thus equality at 64 is necessary. It forces distances \(10,14,16\)
and vanishing of every sign sum of degrees one to three. From each
word, the counts \(r,s,t\) at these distances then satisfy
\[
 r+s+t=63,\qquad 21+r-7s-11t=0,\qquad
 21^2+r+49s+121t=64\cdot21 .
\]
Hence \(t=7\). After translation to zero the seven words of weight
16 would have pairwise disjoint zero sets of size five, impossible.

### The graph reduction

Write the \(m\) nonlinear outputs as \(a_i b_i+\ell_i\) with \(a_i,b_i\)
independent linear forms and \(\ell_i\) affine. A change of basis in a
pair changes the product only by a linear form. The image of the map
\(x\mapsto(a_i(x),b_i(x))_{i=1}^m\) has dimension seven. A kernel
direction would give a constant word difference and hence, by
injectivity, a nonzero period. Even weight gives
\[
                   \sum_i (a_i\otimes b_i+b_i\otimes a_i)=0 .
\]
Thus this image is totally isotropic for the direct sum of the \(m\)
alternating pairings. In particular \(m\ge7\), and the image extends
to an isotropic space of dimension \(m\) by adjoining vectors in the
orthogonal complement.

We use the graph representation and local complementation of
[Danielsen and Parker, Theorems 6 and 11](https://arxiv.org/abs/math/0504522).
Here is a direct proof of the required reduction. On the extended
space any \(k\) pairs span at least \(k\) dimensions of forms, since
their common kernel is isotropic on the \(m-k\) remaining pairs.
One can select an independent first form from each pair. Induct on
the number of pairs. For a nonempty proper subcollection attaining
equality, solve first on it, then in the quotient by its span, where
the same inequalities persist. If all proper inequalities are strict,
choose any nonzero first form and pass to the quotient by it. This
proves the selection, with a single pair immediate.

In these coordinates the pairs have the form \((x_i,(Ax)_i)\).
Isotropy makes \(A\) symmetric. Adding a first form to its second
removes any diagonal entry. Thus \(A\) is a simple graph. Local
complementation at \(v\) toggles the edges among the neighbours of
\(v\). Indeed, add the second form to the first at \(v\) and the
first to the second at each neighbour. Re-expressing in the new
first forms gives exactly this graph operation. These changes and
vertex permutations preserve the search with arbitrary affine terms.

When \(m=7\), all the graph products can be dropped simultaneously
while keeping each resulting difference among the original differences.
For direction \(u\) restrict to its support \(S\). Set the starting
point outside \(S\) to zero. On \(S\) the required equations for
zero product differences are
\[
                 (A[S]+\operatorname{diag}(d))x_S=d,\qquad
                  d=A[S]\mathbf1 .
\]
A symmetric binary matrix has its diagonal in its image, since
\(y^\mathsf{T}My\) is the dot product of \(y\) with that diagonal
and vanishes on the kernel. Thus these equations are soluble.
The resulting affine code is injective with distance at least ten,
contrary to the [length-23 kernel bound](FIVE_FACTOR_CODES.md).

The same argument eliminates a direct component of \(k\ge2\) pairs
whose forms span \(k\) dimensions complementary to the span of all
other pairs. The two sets of variables are independent, and isotropy
holds separately on both. Drop the graph products on the component
while keeping the other starting coordinates unchanged. The new
quadratic code has every difference in the original difference set,
with every nonzero input direction still giving nonzero differences.
Its kernel contains the \(k\)-space of changes in the component,
again impossible.

### A necessary inequality for affine positions

For \(m=8\) we have a hyperplane in the graph on eight vertices.
For each nonzero direction \(u\) let \(Q(x)=(a_i(x)b_i(x))_i\), and
\[
 T_u(x)=Q(x+u)+Q(x)+Q(u),\qquad D_u=\operatorname{im} T_u .
\]
The difference on the nonlinear positions belongs to a coset of
\(D_u\). The active positions are those where \(T_u\) is nonzero.
Let \(a\) be their number, \(r=\dim D_u\), and \(\rho\) the covering
radius of \(D_u\) on those positions only. Put
\[
            b(u)=a-2\rho\ge2r-a,\qquad b(0)=0 .
\]
Indeed matching any \(r\) independent positions proves \(\rho\le a-r\).
In every coset we can realize an active weight at most \(\rho\), hence
an active sign sum at least \(b(u)\).

For a subspace \(H\) of directions on which \(s\) of the affine
slopes vanish, we claim
\[
                   \sum_{u\in H}b(u)\le(3-s)|H|+20 .
\]
For \(u\ne0\) the full difference sign sum is at most \(23-2\cdot10=3\)
and at zero it is 23. The inactive signs are constant as the starting
point varies. Each nonlinear position is inactive on the common
kernel of its two forms, and there the sign is the character of the
linear part of \(\ell_i\). Summing on the intersection with \(H\)
gives zero or the size of that intersection. Every affine position
also gives a nonnegative sum on \(H\), including \(|H|\) for each
of the \(s\) specified slopes. This proves the claim.

The bounds on the whole space, a slope kernel and the intersection
of two distinct slope kernels are respectively 404, 148 and 52.
Make a graph of the nonzero slopes passing the second test. Join
two that pass the third together. The fifteen affine positions must
give a clique of size fifteen, since their slopes are distinct and
nonzero. For speed the checker uses the Walsh transform
\(\widehat b(c)=\sum_u b(u)(-1)^{c(u)}\). The test on the common
kernel of \(c,d\) sums its values at \(0,c,d,c+d\) and divides by
four. This follows by expanding the two kernel indicators.

### Exhaustive check at eight products

The [integer verifier](replay/check_eight_products.cpp) constructs
graphs by extending representatives by one vertex with each possible
neighbourhood. On up to seven vertices take orbits under adjacent
transpositions and local complementations by exhaustive traversal.
These operations on an induced graph lift to the larger graph, where
the extra neighbourhood remains unrestricted. The numbers at orders
two through seven are \(2,3,6,11,26,59\). At order eight keep all
\(59\cdot128=7552\) extensions. For each of the 255 nonzero hyperplane
equations eliminate its first pivot. Skip any restriction in which a
pair ceases to be independent. The resulting 1253144 tests can include
equivalent presentations. The counts by first successful exclusion are

| Test | Count |
| --- | ---: |
| 0. Linear differences | 255239 |
| 1. Sum of \(2r-a\) exceeds 404 | 198481 |
| 2. Sum of \(b\) exceeds 404 | 97320 |
| 3. No fifteen affine positions pass the clique test | 693565 |
| 4. Direct component as above | 7781 |
| 5. Equal polar planes | 758 |

For test 0 ask for a linear map \(B\) from seven bits to eight bits
such that \(Bu+Q(u)\in D_u\) for every nonzero \(u\). Each basis
vector of \(D_u^\perp\) gives one linear equation on the 56 bits of
\(B\). A solution allows replacement of \(Q\) by \(B\) in the encoder.
Every resulting nonzero-direction difference is realized at that
direction by the original map. This again contradicts the kernel bound.

For tests 1 to 3, elimination produces a basis of \(D_u\) with
low-bit pivots. Setting one free bit at a time and solving backwards
gives the orthogonality checks. Keep the checks for active free
positions. Single coordinate flips add the corresponding column of
the check matrix to the syndrome. Breadth-first distances from zero
therefore give the minimum weight in each coset, and their maximum
gives \(\rho\). The clique search branches in increasing order and
prunes if fewer candidates remain than needed.

In all remaining presentations there are exactly two disjoint pairs
of equal polar planes. The sum of the two outputs in either pair is
affine with a nonzero slope. Try all 127 possibilities per slope.
The two members of a pair are active together. When active, their
difference bits must sum to the chosen slope evaluated at \(u\).
Compute \(b(u)\) again by testing all active offsets and taking the
largest minimum coset weight subject to these extra constraints.
The same sign inequality applies. Test the first slope alone before
trying the second. Every choice fails the necessary clique or sum
test. This completes the exclusion.

### Searching beyond the exclusion

The [seven-bit search](replay/search_seven.cpp) works with all 128
messages at once. A position has the form
\((a\cdot x)(b\cdot x)+l\cdot x\). It starts with five doubled
planes and thirteen affine outputs, closing parity at the last
position. Changes add the same linear form or product to a pair of
positions and preserve even weight. For example, changing products
\(ab,uv\) to \(a(b+u),u(v+a)\) adds \(au\) to both. The first run
filters proposals for balanced columns and at least nine products.
The score penalizes distances eight, six and below six by 1, 12 and
120 respectively per unordered pair. The search uses simulated
annealing with the explicit shifts, cooling schedule and thresholds
in the source. It tests distinctness and the full translation kernel
for improvements at distance at least eight.

With seed 315 and 100 rounds of 50000 proposals, the best retained
example has ten products and 616 pairs at distance eight. Its 23
columns are balanced and every pair of columns is independent.
The program prints the complete masks and re-evaluates all words.

For this fixed example a second search exhausts adding an arbitrary
quadratic \(q\) to the same two positions, keeping distance at least
eight. Ignore constants by translation. There are 28 binary
coefficients. The only possible drops below eight are on old
distance-eight pairs differing at both selected positions. Equating
the two values of \(q\) there gives a linear system. For every choice
of positions, enumerate all solutions in a basis of its kernel.

Here is how the count is accelerated. Index a solution by \(l\) and
the evaluation functional at \(x\) in that basis by \(v_x\). A pair
is separated when \(l\cdot(v_x+v_y)=1\). Give it weight \(+1\)
if it has distance ten and differs in both positions, \(-1\) if it
has distance eight and agrees in both, and zero otherwise. Collect
weights in \(t(v_x+v_y)\). The change in the number of distance-eight
pairs is \((\sum t-\widehat t(l))/2\). This checks 34620298 choices
of position pair and polynomial, with minimum 568 such pairs.
Among choices with trivial kernel and some polar rank above two,
the minimum is 592.

A further 50 rounds of 50000 proposals with seed 20270101 allow
arbitrary polar ranks using common monomial and product changes at
any two positions. They give no further improvement in that latter
class. The two retained spectra are

| Search | 8 | 10 | 12 | 14 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Polar ranks at most two | 616 | 3272 | 2040 | 1624 | 512 | 64 |
| Some polar rank above two | 592 | 3300 | 2152 | 1424 | 584 | 76 |

The two-position exhaustion is local to the specified first example.
Both annealing searches are heuristic. The distance-ten question
remains open for more general encoders. The [polar screen](POLAR_SCREEN.md)
extends the lower bound to ten products under the same hypotheses
and rules out five doubled planes at ten, including the first
example here with every affine term free.

## Exact groups with four factors

For \(E=[1,-1,1,-9,-8]\) put
\(X(D)=\operatorname{Sha}(E^{(D)}/\mathbb Q)[2^\infty]\) and
\(G_0=0,\ G_1=(\mathbb Z/2)^2\).
Use the arithmetic graph, theta normalization and ordinary comparison
of [the coefficient paper](../../unpublished/universal-binary-codes/main.tex)
(Theorem 2.1, **prop:theta** and Theorem 6.1).

**Proposition (Four factors).** For any binary code given by simultaneous
minors of orders at most two with affine entries, one fixed set of ten
primes suffices to realize every word as an ordered list of rank-zero
twists, with \(X(-n)=G_{1-b}\) at bit \(b\). Each \(n\) has four
distinct prime factors. A twist may recur in this finite construction.
The indices are chosen using separate affine column labels, with no
test on the output bit.

**Proof.** Write \(\mathcal P_i\) for the primes congruent to \(i\)
modulo four that are nonsquares modulo 431. Use the fixed row primes
\(p=13,q=73\), nonadjacent since \(c(3pq)=0\). For each two by two
matrix \(N\) label each column separately by its bits from top to
bottom. Pad a scalar \(L\) by using \(\operatorname{diag}(1,L)\).
In order \(00,01,10,11\) take the two lists
\[
  (u_i)=(137,269,101,17),\qquad (v_j)=(7,79,43,67).
\]
Here \(p,q,u_i\in\mathcal P_1\) and \(v_j\in\mathcal P_3\). The
cross adjacencies to the two rows are precisely these labels,
obtained from \(c(3tu_i)/2\) and \(c(tv_j)/2\) modulo two,
\(t=p,q\). The product \(n=pqu_i v_j\) is already three modulo
four, so the graph rule requires no factor three. With the column
labels \(i,j\) of \(N\), matching parity gives \(c(n)/4\equiv\det
N\pmod2\). The [signed counts](replay/check_four_factor_groups.py)
give the full matrix
\[
  \big(c(pqu_i v_j)\big)_{i,j}
   =\begin{pmatrix}
      -24&24&40&-8\\
      -24&-8&36&-44\\
      -24&-68&-88&68\\
      -24&12&-20&8
     \end{pmatrix}.
\]
Thus \(v_2(c(n))=3-b\) for all sixteen matrices, even the zero
matrix. The discriminant \(-n\) is odd, fundamental and inert at 431.
Each of the four transposition primes contributes one in the
ordinary comparison. Hence
\[
 \operatorname{length}_{\mathbb Z_2}\operatorname{Sel}_{2^\infty}
     (E^{(-n)}/\mathbb Q)=2v_2(c(n))-4=2(1-b).
\]
Kummer gives rank zero and identifies this finite group with
\(X(-n)\). The perfect alternating Cassels–Tate pairing forces the
two order-two factors at length two, as in Theorem 7.9.

The distance between group lists, counting coordinates with
nonisomorphic groups, is exactly the binary Hamming distance.
Consequently any distance-ten example corrects up to four arbitrary
coordinate errors or nine erasures. This finite table gives no
frequency assertion for primes and makes no claim on the odd part.

### Distinct indices for affine products

Suppose each reading is \(b=xy+z\) for affine forms \(x,y,z\).
This includes affine coordinates and the three length-22 codes.
Replace its matrix by
\[
        N=\begin{pmatrix}z&z+x\\z+y&z+x+y+1\end{pmatrix}.
\]
Its determinant is \(b\), since \(z^2=z\). The column parities
are \(y\) and \(1+y\), so one column is a unit vector and the other
is either \(00\) or \(11\). On these eight inputs the alternate lists
\((137,181,37,257)\) and \((127,359,239,31)\), in the same label
order, even give \(|c(n)|=2^{3-b}\), as the same replay verifies.

One can require distinct indices at all positions in a word while
keeping four factors, at the cost of more available primes. Prepare
fresh lists for each position. First choose the \(00,11\)
representatives in both classes by Theorem 2.1. For a unit column,
take \(p,q\) and the opposite \(00\) representative as old vertices.
They are independent in the graph. Prescribe the new vertex's
adjacency to the first two by the unit column, and to the third by
zero. The enlarged graph has one edge. Its Selmer plane is supported
on the two isolated vertices and equals the old kernel intersected
with the annihilator of the prescribed row. By **lem:rowform**
in Section 8.2 the first pairing on this plane is uniform among
the two alternating forms in this row, in either prime class.
Choose the nonzero form. Its radical vanishes, giving \(G_1\)
and rank zero by the lifting argument of Section 8.1. Against the
opposite \(11\) representative the determinant is one, so the group
is automatically trivial and the rank zero. Repeat for the other
unit columns. Each step admits infinitely many choices. Thus
\(2+8n\) available primes suffice at length \(n\), with two fixed
rows and \(2n\) distinct column primes used per word. Preparing
separate lists per input as well permits pairwise distinct twists
throughout an entire finite table.

The first table uses a different prime class for one column from the
original all-moving-\(\mathcal P_3\) model. It uses a finite list of
representatives for each individual affine column. The five-factor
minimum for nonlinear minors in the earlier model is unchanged.
For the three codes the [group checker](replay/check_four_factor_groups.py)
uses their existing six by seven arrays, takes each selected minor
separately, and verifies all 4224 entries of the resulting patterns.
The arithmetic statement concerns the entire two-primary subgroup.
The odd-primary subgroups are undetermined.

## Reproduction

Run at the repository root with assertions enabled. The covering test
uses Python 3.10 or later. Omit **--sat** to run it without Z3.
The Boolean replay used Z3 4.15.3. The arithmetic replay used
SageMath 10.9, the [form construction](../../unpublished/universal-binary-codes/verify.py)
and [lattice counter](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp).
The C++ runs used GCC 13.3 on x86-64 Linux. The annealing runs use
floating-point thresholds. Their reported spectra and the finite
exclusions are checked by integer calculations.

~~~sh
f=research/combinatorics/replay
mkdir -p .scratch
.venv/bin/python "$f/check_extension.py" --sat
for k in check_rank_one check_eight_products search_seven
do
    g++ -O3 -march=native -std=c++17 -Wall -Wextra "$f/$k.cpp" -o ".scratch/$k"
    ".scratch/$k"
done
sage -python "$f/check_four_factor_groups.py"
~~~

The last command checks 56 signed counts through index 87557587.
Add **--csv** and a fresh path to retain the group table. Each row
records the code number, information mask, coordinate, four primes,
negative discriminant, signed coefficient, bit and subscript of \(G\).
Its SHA-256 is
~~~
d2af5bbf4caec303aef0ed6166ab6cc646940aa96198dc684e693e513ccae611
~~~
These internal replays check the indicated finite claims. The
identification of the groups uses the arithmetic theorems cited above.
