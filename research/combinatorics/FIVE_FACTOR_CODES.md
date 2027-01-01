# Nonlinear binary codes from small minors

Four prime factors per Fourier coefficient suffice for positive rate and
positive relative distance. Concatenation gives a first example. A direct
construction with quadratic coordinates reaches the binary Gilbert–Varshamov
rate and has full affine span. By reusing columns as rows in later
blocks, [the same rate and leading pool bound](#uniform-exact-groups-at-the-full-rate)
hold for uniform readings from exact two-primary Tate–Shafarevich
groups of rank-zero twists. At length 22 a search gives three inequivalent
codes of size 64 and distance ten. They beat the linear distance bound and
match the unrestricted size record. We give exact costs for those codes
and an obstruction to improving the next length.

## Concatenation

Use the fixed weight-\(3/2\) form of level 1724, with coefficients \(c(n)\),
from [Universal Binary Codes in One Modular Form](../../unpublished/universal-binary-codes/main.tex).
We use its simultaneous minors theorem and its systematic octacode
construction, labelled **thm:minors** and **prop:octacode** in the source.
Write \(\mathcal P_i\) for the odd primes congruent to \(i\) modulo
four that are nonsquares modulo 431. The mixed model allows fixed
primes from either class, still with no edges between them. The
following conventions describe the original model used for all
five-factor cost comparisons at length 22.

* Take an \(m\) by \(r\) matrix \(M\) of bits \(c(p_iq_j)/2\bmod 2\).
  The fixed primes \(p_i\) are 1 modulo four with no edges between them,
  meaning \(c(3p_i p_j)\equiv0\bmod4\) for distinct indices. The moving
  primes \(q_j\) are distinct and 3 modulo four. All have Legendre
  symbol \(-1\) modulo 431.
* The input matrix is asymptotically uniform as the individual prime
  bounds tend to infinity. An affine restriction of codimension \(e\)
  has relative density \(2^{-e}\). Equivalently, prescribe the matrix
  by affine forms in independent uniform bits. Its parametrization has
  equal fibres. No output is tested.
* A reading is one fixed minor. For rows \(i,h\) and columns \(j,l\)
  of a two by two minor its value is
  \[
                 c(3p_i p_h q_j q_l)/4 \pmod 2 .
  \]
  An entry uses two factors, and the empty minor is one. Order three
  already uses six. The number \(m+r\) counts the pool without the
  fixed multiplier 3. Each density limit is taken at fixed code length.

**Proposition (Concatenation).** A linear \([N,K,D]\) outer code over
\(\mathbb F_{256}\), with \(K>0\), gives a uniform, nonaffine binary
code with parameters
\[
            n=16N,\qquad M_{\rm words}=2^{8K},\qquad d\ge 6D .
\]
Each index can use exactly four prime factors in the mixed model,
or five in the original model. One can
take rate \(1/4\) and relative distance at least \(3/32\) for arbitrarily
large \(N\).

**Proof.** Choose a binary basis for the field. The \(8N\) outer symbol
bits are linear forms in the \(8K\) message bits. Use them as the
message digits of the systematic Nordstrom–Robinson map, in the same
order at each symbol. Its eight systematic outputs are linear, and
its eight other outputs are two by two minors with affine entries.
Substitution preserves affinity. Replace a linear reading \(L\) by the
determinant of \(\operatorname{diag}(1,L)\) if desired. All blocks fit
in one matrix, for instance in disjoint rectangles in a square array
of \(\lceil\sqrt N\rceil^2\) slots. Both encoders are injective. Every
differing symbol contributes at least six binary differences. Some outer
coordinate is nonzero as a linear functional and hence surjective.
The corresponding block projection is the full Nordstrom–Robinson code.
An affine image could only have affine projections.

For the four-factor version give each output its own two by two
rectangle. Stack rectangles on disjoint row pairs or put them
side by side on disjoint column pairs. Put the first prime of
each row pair in \(\mathcal P_3\) and its second in \(\mathcal P_1\).
The mixed calculation below applies to each rectangle. Tiling a
square of \(\lceil\sqrt{16N}\rceil^2\) rectangle slots still needs
only \(O(\sqrt N)\) primes.

For even \(N\), take a uniformly random \(N/2\) by \(N\) generator over
the field. A fixed nonzero input gives a uniform word, so the probability
that any such input has weight below \(\lceil N/4\rceil\) is at most
\[
       256^{-N/2}\,2^N\,255^{N/4}<2^{-N}.
\]
Indeed, sum over supports and then over nonzero inputs. Success also
forces injectivity. This proves the claimed parameters. Searching
generators in a fixed order and checking all messages gives a finite
deterministic construction at each length.

The pairing of an eight-bit outer symbol with an inner word has a
[finite Reed–Solomon precedent](https://patents.google.com/patent/US20030221156A1/en)
in the discussion of Fig. 2 and paragraph 0034, before puncturing. The
argument here uses unbounded outer lengths over a fixed field.

## Direct construction

Write \(H_2(t)=-t\log_2 t-(1-t)\log_2(1-t)\). The benchmark is the
[Gilbert–Varshamov bound, Theorem 4.2.1 of Guruswami, Rudra and Sudan](https://cse.buffalo.edu/faculty/atri/courses/coding-theory/book/prev-ver/web-coding-book-Jan31-2022.pdf).
The estimate below proves the rate directly within the minor model.

**Theorem (Full span with four factors).** Fix \(0<\delta<1/2\) and
\(0<R<1-H_2(\delta)\). For all sufficiently large \(n\), put
\(k=\lfloor Rn\rfloor\). There are systematic codes with \(2^k\) words,
minimum distance at least \(\lceil\delta n\rceil\), and affine span
\(\mathbb F_2^n\). They admit uniform readings with exactly four prime
factors per index in the mixed model, or five in the original model.
In both versions the prime pool has size \(2\sqrt n+O(1)\) and
the affine restriction has codimension \(n-k+O(\sqrt n)\).
There are at least
\[
        (1-o(1))\,2^{k(n-k)}/(2^n n!)
\]
inequivalent such codes under binary Hamming isometries.

**Proof.** Use a graph \(G\) with \(k\) vertices and \(n-k\) distinct
edges meeting only \(s=O(\sqrt n)\) vertices. Write
\(Q(x)_{ij}=x_i x_j\) on the edges. For a binary \(k\) by \(n-k\)
matrix \(B\) take the encoder
\[
                        x\longmapsto (x,xB+Q(x)).
\]
It is injective and contains zero. A linear dependence of its
coordinates would have to cancel each distinct quadratic monomial,
and then the systematic coordinates. Squarefree monomials are independent
as functions on the cube, for instance by successive binary differences.
Thus the span is full. This also distinguishes the construction from
any blockwise Nordstrom–Robinson concatenation. Each of the latter's
length-16 blocks has span at most twelve by the four products in the
systematic generator.

For \(u\ne0\) the possible differences are
\[
                (u,uB+Q(x+u)+Q(x)).
\]
There are at most \(2^s\) offsets for fixed \(u\), regardless of \(B\).
Taking the entries of \(B\) independently uniform makes \(uB\) uniform.
For \(d=\lceil\delta n\rceil\), summing first over \(u\) by weight
bounds the probability of a short difference by
\[
  2^{s-(n-k)}
  \sum_{j=1}^k {k\choose j}\sum_{h=0}^{d-1-j}{n-k\choose h}
  \ \le\ 2^{s-(n-k)}\sum_{i<d}{n\choose i}
  \ \le\ 2^{s-(n-k)+nH_2(\delta)}=o(1).
\]
In the binomial expansion of \((\delta+(1-\delta))^n\), the multiplier
of each binomial coefficient with \(i<d\) is at least
\(2^{-nH_2(\delta)}\). For fixed \(G\) the systematic positions determine
the input, so distinct \(B\)'s give distinct sets. Divide by the order
of the Hamming isometry group. Indeed, after a translation fixes zero,
the images of the unit vectors determine all coordinates by distances.

Here is a common matrix, including a triangle useful below. Put
\[
 a=\lceil\sqrt n\rceil,\quad b=\lceil k/a\rceil,\quad
 c=\lceil(n-k+1)/a\rceil .
\]
Use an \((a+1)\) by \((b+c+1)\) array with top left entry one,
left boundary \(x_1,\ldots,x_a\), and top boundary consisting of \(b\)
zeros followed by \(x_2,x_{a+1},\ldots,x_{a+c-1}\). There are enough
input bits eventually. In the first \(b\) interior columns place the
\(k\) systematic bits. In the other \(c\) columns omit the cell with
both labels \(x_2\). Choose \(n-k\) cells, including the three for
the triangle on \(1,2,a+1\). Their unordered label pairs are distinct.
They define \(G\). Place the corresponding entries of \(xB\) in them.
Leave unused cells free. The minor on each occupied cell and the
top left pivot gives exactly the desired bit. The affine codimension
is \(e=n-k+a+b+c+1\), since the \(k\) systematic entries
recover all labels and the unused interior entries are free.

**Mixed prime classes.** Choose the fixed pivot row prime
\(p_0\in\mathcal P_3\) first. Take the other \(p_i\in\mathcal P_1\)
successively with no edges to earlier rows. This is possible by the
[arithmetic graph theorem](../../unpublished/universal-binary-codes/main.tex)
(**thm:graph**). The moving \(q_0,\ldots,q_{b+c}\in\mathcal P_3\)
are distinct from one another and from \(p_0\). The cross entries,
including the pivot column, are
\[
 M_{0j}=c(3p_0q_j)/2,\qquad M_{ij}=c(p_iq_j)/2\quad(i>0)
 \pmod2 .
\]
The graph theorem gives every column with relative density
\(2^{-(a+1)}\). At each fixed length multiply the column counts
and discard coincidences of density zero as the individual bounds
grow. Thus the same affine subspace has relative density \(2^{-e}\)
and uniform messages, without any test on the outputs. The pool
size is \(a+b+c+2\), counting the vertices as before.

Every perfect matching on rows \(0,i\) and columns \(0,j\) pairs
the two rows with the two columns, regardless of the moving edge.
The product of these vertices is three modulo four. Thus
\[
       \det M[\{0,i\},\{0,j\}]
         =c(p_0p_iq_0q_j)/4\pmod2 .
\]
The multiplier 3 in the auxiliary top-row entries never occurs in
an output. This proves the theorem. Four is optimal for a nonaffine
code in this mixed square-minor model. A minor of order \(s\)
uses at least \(2s\) distinct primes. With at most three factors
there are only entries and constants, whose image on an affine
restriction is affine.

**Cost of the restriction.** The order of growth in the total pool is
optimal since \(mr\ge k\). Positive rate and relative distance also
force exponentially small selection density in this model. In fact
\[
                  d\le (e+1)\lfloor 4n/k\rfloor
\]
for any uniform \(2^k\)-word code with \(k>0\) and minor orders at most
two. Count for each cell the readings using it. Freeze the \(k-1\)
busiest cells at any admitted values. Each remaining cell occurs in at
most \(\lfloor4n/k\rfloor\) readings. If the original affine space had
dimension \(h\), this slice has dimension at least \(h-k+1\).
Its directions are generated by vectors of weight at most \(e+1\),
by solving the original \(e\) equations on the remaining cells with
one free coordinate active at a time. If the inequality failed, each
such step would leave the output unchanged, since fewer than \(d\)
positions could change. The slice would then exceed the common fibre
size \(2^{h-k}\). In particular the linear order of the codimension
is also optimal. Nothing here bounds prime heights or search time.

## Linear subspaces of the difference set

A search using just products between two disjoint groups of variables
cannot improve on the best linear distance for the same size and length.

**Proposition (Bipartite induced subgraphs).** For the systematic
construction with any simple graph, the largest dimension of a linear
subspace of \(C+C\) is the maximum size of a vertex set inducing a
bipartite subgraph of \(G\).

**Proof.** Subtract \(uB\) in the parity positions by a linear shear.
The remaining coordinates on an edge \(ij\) are
\[
                 u_i x_j+u_j x_i+u_i u_j .
\]
If \(u\) is supported on an induced bipartite graph, take \(x\) equal
to \(u\) on one side and zero elsewhere. All these coordinates vanish.
This gives the lower bound.

Conversely, projection to \(u\) is injective on any linear subspace
of the difference set, because \(u=0\) forces the zero difference.
Choose independent systematic positions \(I\) of size its dimension.
On this subspace \(u_I\) ranges over the whole cube and the sheared
edge coordinates are linear in \(u_I\). For \(i,j\in I\) the edge
coordinate vanishes whenever \(u_i=u_j=0\), so uses only those two
bits. The coefficient of \(u_i\) is common to all neighbours \(i\)
of \(j\) in \(I\). Indeed, set \(u_j=0\) and all these neighbours to
one, when every such edge reads the same \(x_j\). Call this coefficient
\(c_j\). At \(u_I=\mathbf1\) we get
\(c_i+c_j=x_i+x_j+1\) on every induced edge. Thus \(c_i+x_i\)
gives a two-colouring, with isolated vertices arbitrary.

Consequently, a bipartite graph gives a linear code of dimension \(k\)
and distance at least \(d(C)\), since every nonzero difference has
weight at least \(d(C)\). A triangle removes this particular obstruction.
It does not guarantee a distance gain.

## Exact groups on full-span families

For \(E=[1,-1,1,-9,-8]\) put
\(X(D)=\operatorname{Sha}(E^{(D)}/\mathbb Q)[2^\infty]\) and
\(G_j=(\mathbb Z/2^j\mathbb Z)^2\) for \(j\ge0\). We use the
[coefficient paper](../../unpublished/universal-binary-codes/main.tex),
in particular **prop:profiles**, **thm:sha** and **lem:rowform**.
The graph kernel and length arguments apply in the mixed classes.
All four primes have the required nonsquare symbol, and the negative
of each index is an odd fundamental discriminant inert at 431.
In this section write \(m\) for an individual index.

For each bit \(b\), the two-Selmer dimension is \(2(1-b)\). The unit
pivot gives corank exactly \(1-b\) and the restriction of the moving
alternating matrix to a space of dimension at most one is zero.
If \(c(m)\ne0\) the proof of Theorem 7.9 gives rank zero and
\(X(-m)=G_{v_2(c(m))-2}\). In particular this holds with \(G_0\) at
ones. A zero does not itself specify the height. For example the
all-ones two by two matrix has determinant zero. Removing any one
vertex leaves at least one cross edge and thus an alternating matrix
of rank two on three vertices. The old kernel has dimension one,
so Lemma 8.2 controls only a zero alternating restriction, for every
choice of the last vertex and of the moving edge. The lemma alone
does not supply the desired variation of the pairing on this plane.

### A larger array with exact groups on the same codes

**Proposition (Exact groups with extra columns).** For the same
full-span codes every message has a simultaneous realization with
distinct four-prime indices, all ranks zero and \(X(-m_i)=G_{1-b_i}\)
at every bit. Given a complete admitted cross matrix, the required
first pairings have iterated relative density \(2^{-Z}\), where
\(Z\) counts the zeros of the word. The group isomorphism types
therefore encode every pairwise distance. This asserts only the
two-primary part.

**Proof.** Keep the same \(a+1\) rows and their prime classes,
the \(b\) systematic columns, one moving pivot \(q_0\), and two
columns for each of the \(c\) parity columns. The input labels are
affine. Put \(Y_i\) for the original left boundary of row \(i\)
and \(X_j\) for the original top boundary of parity column \(j\).
All moving columns are in \(\mathcal P_3\). On a systematic cell read
\[
 \begin{pmatrix}0&1\\ x_s&*\end{pmatrix}
\]
with \(q_0\) second and its lower entries arbitrary. On the cell
with linear form \(L_{ij}\) and product \(Y_i X_j\), use
\[
 \begin{pmatrix} X_j & 1+X_j\\ L_{ij} & L_{ij}+Y_i\end{pmatrix}.
\]
It has determinant \(L_{ij}+X_jY_i\). Leave both lower entries
free at an unused cell. With \(r=1+b+2c\) columns the affine
codimension is \(r+2(n-k)\). Indeed the \(k\) systematic bits
recover the message, and \(r+k+2(n-k)\) cells are prescribed by it.
The pool is \(a+1+r\). For the original arrays this is
\((3-R)\sqrt n+O(1)\). If choosing the graph anew, one can take
\(a=\lceil\sqrt{2n-k}\rceil,\ b=\lceil k/a\rceil,\
c=\lceil(n-k+1)/a\rceil\) in the same full-span proof. Then the
pool is \(2\sqrt{2n-k}+O(1)\).

Fix a complete cross matrix in this restriction. In each parity pair
take the column with top entry zero first and the other last. For the
systematic block take all top-zero columns first and \(q_0\) last.
Use iterated prime densities, varying each last column in the inner
limit for its block. In a zero cell the first column must be \(00\).
The old vertices \(p_0,p_i,q\), with \(q\) that first column prime,
have no edges between them. The last column has row \((1,y,t)\)
on them, where \(t\) is its unrestricted edge to \(q\). The full
two-Selmer plane is the old plane
\[
        \langle p_i+y p_0,\ q+t p_0\rangle .
\]
For all zero cells handled by this particular last column the wedges
are independent. Each has coefficient one on the private pair
\(p_i\wedge q\), zero there for all others. Fix the entire row to the
old vertices, including any previous columns, and refine by compatible
residues. Lemma 8.2 makes these first pairings independent fair bits
because restriction from the ambient alternating forms is onto. The
law is independent of the unspecified edges and the residue choices,
so it persists after summing over them. Repeat for all blocks.
Consequently conditional on the matrix, the probability of nonzero
first pairings on all \(Z\) zero cells is \(2^{-Z}\) in these iterated
limits. On this event the first radicals vanish. The lifting argument
in Theorem 7.9 then gives rank zero and exactly \(G_1\) at every zero,
and \(G_0\) holds throughout at ones.

The order within parity pairs depends only on the boundary bits \(X_j\),
never on the lower entries. No single common-bound density is proved
for the pairing conditions. Uniformity of the message holds at the
affine-restriction stage. Selecting the additional event on unsampled
messages would in general bias them by \(2^{-Z}\). One can sample
the input first and then realize its groups.

### Keeping the leading pool and affine costs at a lower rate

**Proposition (Exact groups on paths).** Fix \(0<\delta<1/2\) and
\(0<R<(1-H_2(\delta))/2\). For \(k=\lfloor Rn\rfloor\) and all
large \(n\), full-span systematic codes with minimum distance at
least \(\lceil\delta n\rceil\) admit the preceding conditional exact
group assertion, with four factors per reading, \(2\sqrt n+O(1)\)
primes and \(n-k+O(\sqrt n)\) affine restrictions. The additional
pairing mass per message is still \(2^{-Z}\).

**Proof.** Take \(a=\lceil\sqrt n\rceil\) lower rows in \(\mathcal P_1\) and
two pivot rows in \(\mathcal P_3\), all independent. Choose a fixed
integer \(h>(1-R)/R\). Divide the \(n-k\) parity coordinates as
equally as possible into \(h\) blocks. Keep the \(k\) systematic
positions in a separate block. In a block with \(N\) positions use
a path of \(\lceil N/a\rceil+1\) moving columns in \(\mathcal P_3\).
Place one position in each row-edge slot, leaving excess slots unused.
Separate the paths for different blocks. Their total number of columns
is \(r=\sqrt n+O(1)\).

In parity block \(l\) put \(t=x_l\). In the systematic block put
\(t=0\). Number vertices from zero and put alternating entries
\(t,1+t,t,\ldots\) on the first pivot row, and their complements
on the second. For edge \(j,j+1\) use the first pivot for even \(j\)
and the second for odd \(j\). Thus the selected top row is always
\((t,1+t)\). Each systematic edge reads its first lower entry, so
put its assigned systematic bit there. For every parity block and
each lower row choose independent uniform linear forms \(L_j\) on
the \(k\) bits at all its vertices. The edge output is
\[
                        L_j+t(L_j+L_{j+1}).
\]
Prescribe all unused cells as well. The systematic slots recover
the input, giving affine codimension \((a+2)r-k=n-k+O(\sqrt n)\).

For two distinct inputs the differences on the parity positions
are independent uniform bits. If one input is zero, the other uses
distinct cells because its switches are constant along each path.
For two nonzero inputs, evaluation of any one random linear form
at them gives independent uniform bits, and the same distinct-cell
argument applies separately to each input. A union bound over the
first input and difference \(u\ne0\) gives failure probability at
most
\[
  2^{k-(n-k)} \sum_{u\ne0}\ \sum_{j<\lceil\delta n\rceil-|u|}
                          {n-k\choose j}
       \le 2^{2k-n+nH_2(\delta)}=o(1).
\]
In each block the differences \(L_j+L_{j+1}\) are independent uniform
forms since they are edge differences on disjoint paths. Project their
coefficient vectors away from the first \(h\) bits. A block of \(N\)
positions has dependency probability at most \(2^{N-(k-h)}\), which
decays exponentially by the choice of \(h\). When all these vectors
are independent within their blocks, the mixed quadratic terms
\(x_l x_v\), \(v>h\), force independence modulo the systematic
positions. Zero is present, so the affine span is full. For each
occupied parity edge, restricting its output to \(x_l=1\) determines
the entire linear form \(L_{j+1}\), since this affine hyperplane
spans the message space. These forms are distinct random parameters
for different edges. As the code is systematic this gives at least
\((1-o(1))2^{k(n-k)}/(2^n n!)\) isometry classes.

Finally traverse each path forward when \(t=0\), backward otherwise.
At each edge the new endpoint then has top one on the selected pivot
and the preceding endpoint top zero. Apply the previous wedge argument
to all zero cells on this edge at once. The new vertex can be used
as an old vertex on the next step, which does not change any preceding
twist. The iterated assertion follows using the reverse order of
bounds as before. The traversal depends only on the designated
message switches. It requires no additional output test.

### Uniform exact groups at the full rate

There are two separate savings. A pair of new columns can serve as
two rows in every later block. This lets us spend two edges per
parity position while using at most \(2\sqrt n+O(1)\) primes. To
balance the selection, give each position a second twist with an
always singular matrix. Test its pairing only when the data matrix
is nonsingular. A constant number of new primes supplies all these
auxiliary twists.

**Theorem (Uniform exact groups).** Fix \(0<\delta<1/2\),
\(0<R<1-H_2(\delta)\) and \(\lambda>\sqrt{4-2R}\), in particular
\(\lambda=2\). For all sufficiently large \(n\), put \(k=\lfloor Rn\rfloor\).
There are systematic binary codes of size \(2^k\), full affine span
and minimum distance at least \(\lceil\delta n\rceil\) with the
following realization.

* Use at most \(\lambda\sqrt n+O(1)\) distinct primes per tuple,
  including all the auxiliaries. The \(n\) labelled data indices
  \(m_i\) are distinct products of four primes. On the selected tuples
  every \(E^{(-m_i)}\) has rank zero and
  \[
                 X(-m_i)\simeq
                 \begin{cases}
                    (\mathbb Z/2)^2 & b_i=0,\\
                    0 & b_i=1 .
                 \end{cases}
  \]
* Impose an affine restriction of codimension \(e=2(n-k)+O(\sqrt n)\)
  on the graph edges with at least one moving endpoint. At every
  complete admitted graph the additional pairing event has relative
  density \(2^{-n}\). In the single iterated counting rule below, the
  selected tuples have relative density \(2^{-e-n}\), and each word
  has conditional probability \(2^{-k}\).

The pool bound is for **successive blocks of minors**. Some edges
between moving primes carry information. The construction does not
give the same result in one rectangle with all row primes fixed,
or retain the direct construction's \(n-k+O(\sqrt n)\) affine cost.
All limits fix \(n\). There is no common-cutoff or height estimate.
The rate and distance count just the \(n\) data twists. Their group
isomorphism types alone preserve all Hamming distances, so they
correct up to \(\lfloor(\lceil\delta n\rceil-1)/2\rfloor\) errors.
The auxiliary twists are selection tests and need not be transmitted.

**Proof.** Choose a fixed integer \(h\ge2\) with
\(\lambda^2(1-1/h)/2>2-R\). Put \(a=\lceil\lambda\sqrt n/h\rceil\).
Use \(h\) disjoint blocks \(V_1,\ldots,V_h\) of \(a\) primes each in
\(\mathcal P_3\). Fix \(W=V_1\) and pivots \(p_j\in\mathcal P_1\)
for \(2\le j\le h\), all mutually nonadjacent by Theorem 2.1 of
the coefficient paper. In block \(j\) use \(p_j\) and any one row
\(v\in V_1\cup\cdots\cup V_{j-1}\), imposing \(A_{p_jv}=0\).
No two of the data rows need occur together in a minor. The free
edges from the earlier blocks to \(V_j\) give \((j-1)a\) slots per
column. In total there are
\[
             \binom h2 a^2 \ \ge\ (2-R+\eta)n
\]
slots for some fixed \(\eta>0\). Each edge is budgeted just once,
at its later endpoint.

Take single columns in block order until their capacity reaches
\(k\), overshooting by less than \(ha\). Pair off the remaining
columns within each block, losing at most \(h\) columns. This leaves
at least \(n-k+1\) row and column-pair slots for large \(n\). In
each block with single columns add a common terminal column \(s_j\)
in \(\mathcal P_3\), outside all blocks. The matrices on the two
kinds of occupied slots, with the pivot first, are
\[
       \begin{pmatrix}0&1\\ x_i&*\end{pmatrix},
       \qquad
       \begin{pmatrix}T&1+T\\ L&L+Y\end{pmatrix}.
\]
The right column in the first matrix is \(s_j\). The second matrix
uses one designated pair in \(V_j\). Its switch \(T\) is common to
all rows of that pair. The determinants are \(x_i\) and \(L+TY\).
Each product contains one \(\mathcal P_1\) and three \(\mathcal P_3\)
primes. Its pivot identifies the block, then the earlier row and
the two column primes identify the slot. Neither the edge between
the columns nor edges between different rows enter the determinant.

Give the pairs distinct message variables \(T\) and the possible
rows distinct variables \(Y\) from a disjoint list. There are only
\(O(\sqrt n)\) labels. One can also keep the triangle in the direct
construction. Identify the first pair label with the second row
label in \(W\), omit their common slot and use the first row with
that pair and both rows with the second pair. All unordered products
are still distinct. Fill out \(n-k\) parity slots and take independent
uniform linear forms \(L\) in them. This is exactly the encoder of the
[direct construction](#direct-construction) for a simple graph on
\(O(\sqrt n)\) active variables. Its monomial proof gives full span.
For a nonzero message difference there are at most \(2^{O(\sqrt n)}\)
quadratic offsets and the linear difference is uniform. Thus the
probability of a short difference is at most
\(2^{O(\sqrt n)-(n-k)+nH_2(\delta)}=o(1)\). Fix a successful choice.

The systematic entries recover all \(k\) independent bits. The two
lower entries in every occupied parity slot then impose two equations
on fresh edges. The pivot edges to earlier rows, single columns,
terminals and paired columns cost only \(O(\sqrt n)\) more equations.
Unused lower entries and the stars are free. The auxiliary construction
below adds only a constant number of equations. This proves the
codimension count.

**One counting rule.** Count distinct labelled tuples with an upper
bound for each successive prime choice. Visit blocks in increasing
order. Within a block visit single columns before their terminal and
visit the pairs in a fixed order. In each pair assign the first bound
to the column with smaller pivot entry, breaking ties in label order.
This convention is defined even off the affine restriction. Take
limits from the last bound back to the first, with the auxiliary
primes below visited last. Thus the bounds attach to roles, and the
two labels of a pair can exchange bounds.

To verify the normalization, partition **all** tuples by the full
labelled graph extending the fixed vertices. On any one graph the
permutation of the bounds is fixed. Divide its count by the product
of the numbers of \(\mathcal P_3\) primes up to the respective bounds.
The product is invariant under that permutation. At each step with
\(d\) earlier vertices the specified row contributes \(2^{-d}\) by
the arithmetic graph theorem, with finitely many coincidences
excluded. Consequently every graph has limiting mass \(2^{-M}\),
where \(M\) counts all edges with a moving endpoint. These finitely
many masses sum to one. In particular the affine event has mass
\(2^{-e}\) and uniform messages. This argument uses a common counting
domain for all words, without first drawing a message.

**Pairings.** Fix the whole admitted graph. In each parity pair the
top zero now precedes the top one. At any data zero the old triple
\(p_j,v,q\), with \(q\) the top-zero column, is edgeless. For a
systematic zero the same holds with the single column as \(q\).
The last column sees \((1,y,t)\). As in the extra-column proof the
plane has wedge
\[
                    (v+y p_j)\wedge(q+t p_j).
\]
For a given last column the coefficient of \(v\wedge q\) distinguishes
each such slot, including different single columns using one terminal.
Lemma 8.2 therefore gives independent fair pairing bits at this step.
It applies with **all** earlier primes fixed, since each old triple is
a subset of them and the entire new row is prescribed. Every earlier
test is already determined by those primes. Taking the innermost
limit first multiplies the conditional factors even when a column
is reused later as a row. This gives mass \(2^{-Z}\) for the data
zeros alone.

Partition the \(n\) positions into batches of size at most
\(\binom a2\), and within each batch assign distinct unordered pairs
\(\{u,v\}\subset W\). For each batch use one fresh \(t\in\mathcal P_3\)
with \(A_{p_2t}=1\). Its auxiliary indices are \(p_2uvt\).
They are distinct from the data indices, which use at least two
moving primes. The old triple \(p_2,u,v\) is edgeless and the plane
has wedge
\[
             (u+A_{ut}p_2)\wedge(v+A_{vt}p_2).
\]
The private coefficients of \(u\wedge v\) give the same independence
within each batch. Pairs can be reused with the next \(t\). This
costs \(\lceil n/\binom a2\rceil=O(1)\) primes and equations.

At each position require a nonzero first pairing on the data plane
if the determinant vanishes, and on the assigned auxiliary plane
otherwise. The latter requirements contribute \(2^{-(n-Z)}\) after
all data primes are fixed. Hence the joint probability is \(2^{-n}\)
on **every** admitted graph. Each word has mass \(2^{-e-k-n}\)
before normalizing. On the data planes the radical is \(2\mathrm{Sel}_4\).
Its vanishing excludes a free Mordell–Weil direction and any element
of order four in the two-primary group by Kummer, since there is no
rational two-torsion. At ones even the two-Selmer group is zero.
This proves the claimed groups and ranks. No condition is needed on
the unused auxiliary pairings or on odd-primary groups.

**Two ways to balance a rectangle.** The same auxiliary argument
works in both preceding rectangular constructions. Reserve one
lower fixed row as the auxiliary pivot and take the other lower rows
as the pool for unordered pairs. These fixed primes are all in
\(\mathcal P_1\), so use \(\mathcal P_3\) for the batch primes.
The auxiliary supports now have three fixed vertices. Only \(O(1)\)
primes are added, with no change in the leading affine cost. Use
the same ordering convention on column pairs, or on a path start
at the left end if its first pivot entry is zero and at the right
end otherwise. The full-graph normalization applies verbatim.
In particular the path result can be made uniform at its stated rate.

Literal complementary determinants are another option if more
columns are allowed. In the extra-column array duplicate all single
columns and parity pairs with fresh primes, retaining the systematic
terminal. Replace \(x_i\) by \(1+x_i\) in the copies of systematic
slots and replace \(L\) by \(1+L\) in the copies of parity slots,
keeping \(T,Y\) unchanged. The determinants are \(b_i,1+b_i\).
Exactly one plane per pair needs a nonzero pairing. The same private
wedges work even at the common terminal. All \(2n\) twists then
have rank zero and complementary exact groups at conditional cost
\(2^{-n}\), with \(1+2b+4c\) moving columns in the earlier notation.
Merely changing the top row on the original pair cannot always do
this. If \(L=Y=0\) then every determinant on that lower row vanishes.
The batch construction avoids storing the complementary bits.

**Arithmetic inputs.** The random linear estimate in
[Theorem 4.2.1 of Guruswami, Rudra and Sudan](https://cse.buffalo.edu/faculty/atri/courses/coding-theory/book/prev-ver/web-coding-book-Jan31-2022.pdf#page=83)
concerns random generators. Here the small set of possible offsets
permits the same exponent. On the arithmetic side
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
requires fixed-point-free Frobenius at the new ramified primes.
Here Frobenius fixes a line. The input is the common-class calculation
of **lem:rowform** in the coefficient paper, where both old classes
vanish locally at the new prime. Its comparison uses
[Morgan–Smith, §8.2, (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35).
The radical rule is [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
for the Kummer conditions on \(E[2],E[4],E[2]\) of each twist.
No distribution theorem for a further common twist is needed.

### A six-position arithmetic example

For \((x,y,z)\) read
\[
           (x,y,z,z+xy,x+yz,y+zx).
\]
The three products force full span. A change in one systematic
bit also changes its opposite parity, and \(000,100\) attain
distance two. Take \(W=(43,67,199)\) and pivots \(37,101\).
The systematic products are \(37wrs\) for \(w\in W\). Reuse \(r\)
as a row with pivot \(101\) and three fresh column pairs, taking
\((T,Y,L)=(x,y,z)\) and its cyclic rotations. Here the lower
increment varies with the pair, which leaves the wedge argument
unchanged. For \(000\) take
\[
           (r,s)=(383,1867),\qquad (7,71),(127,311),(167,1051).
\]
The six coefficients are \((-120,-216,-24,-56,-120,232)\), all of
valuation three. The two auxiliary primes \(107,991\) each use all
three pairs of \(W\) with pivot \(37\). For \(111\) the word is
\(111000\), so the first three pairing requirements move to the
first auxiliary batch.

The [replay](replay/check_uniform_groups.py) contains all eight
tuples. Run at the repository root with assertions enabled.

~~~sh
sage -python research/combinatorics/replay/check_uniform_groups.py
~~~

With SageMath 10.9, GCC 13.3 and PARI/GP 2.15.4 the internal run
checked 116 distinct edge indices and 53 distinct four-prime indices
through \(6789524111\) by signed lattice counts. On each four-prime
twist the first three [ellrank](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellrank)
entries were \((0,0,2(1-b))\), with \(b=0\) for every auxiliary.
These are the two rank bounds and the dimension of
\(\operatorname{Sha}[2]/2\operatorname{Sha}[4]\). The identified
two-Selmer dimensions give the exact groups. This checks the
example only. The uniformity and asymptotic statements use the proof.

## Three codes at length 22

For the rest of this note the cost comparisons use the original
model with every fixed prime in \(\mathcal P_1\) and every moving
prime in \(\mathcal P_3\).

**Theorem (Three systematic codes).** The following codes have length
22, size 64 and minimum distance ten. They are pairwise inequivalent.
Each is uniform in the affine minor model. The last column gives the
minimum number of coordinates needing five factors when all indices
have at most five.

| Code | Binary rank | Translation kernel dimension | Five-factor readings |
| --- | ---: | ---: | ---: |
| \(C_0\) | 9 | 3 | 7 |
| \(C_1\) | 10 | 1 | 11 |
| \(C_2\) | 11 | 0 | 13 |

In particular the last two are inequivalent to the parity extension
of the 64-word construction described in the [abstract of Östergård,
*Two New Four-Error-Correcting Binary Codes*](https://link.springer.com/article/10.1007/s10623-004-1723-3).
That construction is a union of cosets of a three-dimensional space.
Parity extension preserves this action. The comparison uses only this
public description. It does not classify the known examples.

The [unrestricted record table](https://aeb.win.tue.nl/codes/binary-1.html)
and the [entry for length 22 and distance ten](https://leapsinbounds.org/constants/binary-code-22-10/)
give \(64\le A(22,10)\le84\). The construction matches that lower
bound. It exceeds the maximum linear distance nine, as tabulated by
[Grassl](https://www.codetables.de/BKLC/BKLC.php?q=2&n=22&k=6).
The following comparisons are proved here.

### Words and search

Number positions from zero, least significant bit first. Use the
following 22-bit masks, written in decimal.
\[
\begin{aligned}
(A,B,C)&=(3982095,4129776,4193280),\\
(X,Y,Z)&=(265198,620646,1174154),\\
(P,Q,R)&=(41504,163880,133582),\\
(S,T)&=(2098193,81937).
\end{aligned}
\]
For \(a,b,c,x,y,z\in\mathbb F_2\) use bitwise addition modulo two and set
\[
\begin{aligned}
 f_0&=aA+bB+cC+xX+yY+zZ+xyP+xzQ+yzR,\\
 f_1&=f_0+(a+b)(a+c)S,\\
 f_2&=f_1+(c+y+z)(1+a+b)T .
\end{aligned}
\]
Take all 64 inputs. As a check, \(a=1\) with all other bits zero
gives \(A,A+S,A+S\). The supports of \(S,T\) avoid those of \(P,Q,R\).
Their two products share the factor \(a+b\) after removing linear
terms. Each quadratic on three bits is one product plus an affine
form, as follows also from the polar test below. Thus each coordinate
already has a reading of order at most two.

The [binary checker](replay/check_five_factor_codes.py) reconstructs
the search. It starts with the linear part on \(a,b,c\). Its three
rows have column multiplicities \(0,4,4,2,4,2,2,4\) in binary order.
Of the even cosets, 18,616 have minimum weight at least ten. Use
representatives zero at positions 0, 4 and 10. Join two representatives
when their sum is admissible. Starting with zero, find the first
increasing list of seven mutually adjacent candidates whose sum is
zero. This is equivalent to searching the quadratic coefficients on
\(x,y,z\), since the sum of the eight values is exactly the cubic
coefficient. The resulting eight representatives in binary order are
\[
0,\ 265198,\ 620646,\ 905640,\ 1174154,\ 1532236,\ 1743650,\ 1880772 .
\]

For each of \(f_0,f_1\) test all four-position changes on all affine
codimension-two flats of the six input bits avoiding zero. There are
\({22\choose4}\) masks and 1,953 flats, the latter obtained as products
of two independent affine forms taking value one on the flat. A change
preserves the minimum distance exactly when it separates no pair whose
difference plus the mask has weight below ten. Retain the coordinates
with polar ranks at most two. The first search gives 15 switches with
kernel size two and nine with size four. The second gives nine each
with sizes one and two, and three with size eight. The displayed choices
are among these. This finite search fixes the starting linear part.

For each resulting code the numbers of unordered pairs at distances
\(10,12,14,16,18\) are \(1376,192,384,32,32\), accounting for all
2,016 pairs. The checker spans each set and tests every possible
period \(v\) by \(C_i+v=C_i\). Since zero is present it suffices to
try the words themselves. The rank is the affine dimension here.
Both that dimension and the dimension of the translation kernel are
invariant under isometry.

### Parameter comparisons

If a binary linear code has minimum weight \(d\), delete the support of
a minimum word. The dimension drops by one by minimality and the new
distance is at least \(\lceil d/2\rceil\) by comparing the two lifts.
Iterating bounds length below by the sum of the successive ceilings
of \(d/2^i\), starting with \(i=0\).

A linear \([22,6,\ge10]\) must have distance exactly ten. Deletion gives
a \([12,5,\ge5]\) code and parity extension gives a \([13,5,\ge6]\)
code. The same length inequality forces distance six there. Deleting
six positions gives a \([7,4,3]\) code. Its three-row check matrix
contains all seven nonzero columns. The even subcode \(E\) has dimension
three and all seven nonzero words of weight four, since the seven
zero-sum triples are the lines and their complements have weight four.
The odd words are these triples and the all-ones word.

Lifting the seven positions gives a linear map to
\(\mathbb F_2^6/\langle\mathbf1\rangle\) on the deleted positions.
It preserves parity and is injective on \(E\) by distance six. Thus
the image of \(E\) has codimension one among the even classes.
The eight odd images form a coset of this three-space and at most
one can be a unit class, because each triple needs weight three
on both lifts. But the six unit classes split between the two odd
cosets in nonzero even counts. Indeed, extend a separating functional
to the whole quotient. Its six binary values sum to zero, and they
cannot be constant since unit differences span the even classes.
This contradiction proves the linear exclusion.

For general binary codes replace the last coordinate by the parity of
the others. At distance at least ten this preserves size and the distance
bound, since distances become even and drop by at most one. For a pair
of words at distance \(t\), let \(X=22-2t\). Write \(K_j\) for the
degree-\(j\) elementary symmetric function in the 22 coordinate signs
of their difference. The [Delsarte convention in Cohn and Zhao,
Section II](https://arxiv.org/abs/1212.1913) gives
\[
        (X-2)(X+6)(X+10)=188+92K_1+28K_2+6K_3 .
\]
Each \(K_j\) has nonnegative sum over ordered pairs, a sum of squares
of sign sums. The left side is nonpositive at every allowed off-diagonal
value \(2,-2,-6,-10,-14,-18,-22\), and is 17920 on the diagonal.
Thus the size is at most \(17920/188<96\). In particular 64 is optimal
among power-of-two sizes, which include all uniform affine readings.
Distance eleven at size 64 would give distance twelve after adding
a parity position. The sum of unordered distances would be at least
\(12{64\choose2}>23\cdot32^2\), impossible by counting per position.
This proves optimality of the distance and of the maximum factor count
at these parameters. With fewer than five factors all readings are
affine and translation would give a linear code.

### Testing improvements without a size restriction

Even allowing nonuniform supports and unrestricted encoders, no
larger code of distance ten can retain at least 54 words of any of
the three sets. To see the exact scope, first replace the last bit
by parity, fixing every retained word. Enumerate the even outside
words and record, for each, the mask of old words at distance below
ten. An admissible set of replacements has pairwise distances at
least ten and the union of its masks is contained in the deleted set.

The [integer search](replay/check_five_factor_kernel.cpp) tests the
outside words in increasing order. After every addition keep only
later candidates compatible with every choice so far and with mask
union of size at most ten. Every feasible set occurs along this
recursion because the union only grows. At every node the number
inserted is at most the size of the union. For the three codes the
initial lists contain 261760, 283776 and 294192 words respectively.
At most six outside words fit and there are 864, 480 and 344 such
six-sets. Thus an unrestricted improvement would need a more extensive
change. The test does not assert global optimality.

## How many coefficients need five factors

Fix a code and arrange its 64 words in rows. Every column is balanced
and every pair has the four patterns equally often. For a quadratic
function \(q\) on six independent bits define the polar matrix by
the mixed coefficients, with diagonal zero. The following criterion
uses equality of functions on the binary cube.

* A balanced two by two determinant of affine forms has polar rank
  at most two. If the four linear parts are independent, their four
  affine values are uniform and the determinant is one in exactly
  six of the sixteen cases. Otherwise the alternating rank is at most
  three and hence at most two.
* Conversely a quadratic of polar rank two is \(L+uv\) with \(u,v\)
  independent linear forms and \(L\) affine. Choose any basis of the
  polar row space. In those two forms the only nonzero alternating
  form is their polar product. Subtracting the product leaves an affine
  function. Use the determinant with rows \((1,u),(v,L)\).

Suppose some output coordinates are affine readings. Their column
rank is at most six, since we can choose an input above the zero word
as origin and the image has only 64 words. For rank at most five,
enumerating the spans of five of the 22 columns shows that at most
nine columns can lie in any such span, for each code. Every smaller
choice extends to one of size five.

For rank six, six independent such positions are an information set,
meaning they project the code bijectively to the binary six-cube.
Any additional input bits cause no problem. Take an affine section
of that projection on the input space. All outputs then have degree
at most two in the six bits and every polar rank is at most two.
The checker tests all \({22\choose6}=74613\) choices by binary
differences. The counts in the last three columns refer to the
successively restricted choices.

| Code | Information sets | All degrees at most two | All polar ranks at most two | Most affine outputs |
| --- | ---: | ---: | ---: | ---: |
| \(C_0\) | 10184 | 10184 | 10184 | 15 |
| \(C_1\) | 4862 | 342 | 246 | 11 |
| \(C_2\) | 3307 | 57 | 48 | 9 |

The sets \((0,1,2,4,7,10)\) for \(C_0\) and \((1,2,6,7,8,11)\) for
both other codes attain the maxima. Taking the complement of the
last column in 22 proves the three factor counts, even with redundant
inputs and arbitrary uniform labellings.

The checker packs the optimal readings of each code into a six by
seven matrix. As an explicit example for \(C_2\), an integer in the
array denotes the parity of the indicated subset of the six information
bits, with bit 6 of the mask indicating a constant one. The rows are
\[
\begin{pmatrix}
64&3&12&15&64&6&6\\
3&2&41&53&17&43&45\\
21&36&7&54&33&58&60\\
22&4&34&19&48&29&27\\
25&14&16&51&0&0&0\\
1&8&32&63&0&0&0
\end{pmatrix}.
\]
For example, output zero uses rows \(0,1\) and columns \(4,5\),
so it reads form 43 plus the product of forms 6 and 17.
The function **layout** specifies and evaluates every minor on every
input. The three arrays with unused cells fixed at zero have dimension
six in 42 cells and relative density \(2^{-36}\).

With fixed primes \(13,181,241,401,557,577\), take the least unused
admissible moving prime for each column in order, restarting for each
word. The largest moving primes are 16703, 15647 and 15647 respectively.
The arithmetic replay counts 4011 pair coefficients directly, including
the fifteen fixed-pair tests. It checks all 4224 output bits using the
minor identity for five-factor indices. The finite lists witness existence.
The density assertion uses the theorem on all prime tuples.

## The next length

[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html) lists
\(96\le A(23,10)\le150\). A uniform output beating 96 must have at
least 128 words. Translation by a word \(w\) preserves the code exactly
when \(w\) belongs to its translation kernel. We call such \(w\) a period.

**Theorem (Restrictions at length 23).** Let \(C\) be a binary code
of length 23 and minimum distance at least ten.

1. If \(C\) is the uniform output of a quadratic Boolean map on any
   number of independent bits and has at least 128 words, its translation
   kernel has dimension at most one. After replacing the last bit by
   parity of the others and translating a word to zero, every nonzero
   period of the resulting code has weight twelve and is orthogonal
   to every word.
2. With translation kernel dimension at least two the maximum size for
   such uniform quadratic outputs is 64. With dimension at least four
   the maximum is 64 even without any encoding hypothesis.

Both size bounds hold at length 22 and minimum distance nine as well.
They leave open the existence of a 128-word five-factor example with
trivial kernel or with a single nonzero period.

**Proof.** Replace the last bit as stated, or append parity at length
22. Distances are now even and at least ten. The operation is linear
and injective on the code, hence also injective on its kernel with
image in the new kernel. Translate by a word. We have an even code
containing zero. A uniform quadratic encoding remains one under both
operations. Its size divides a power of two.

### A consequence of quadratic encoding

Form the matrix \(A\) indexed by codewords whose \(u,v\) entry is one
if \(d(u,v)\) is divisible by four and zero otherwise. On even words
\[
           A_{uv}=1+q(u+v)\pmod2,\qquad
           q(z)=\sum_{i<j}z_i z_j .
\]
Thus a difference of two rows over the binary field is affine in the
column word. It pulls back to a function of degree at most two on
the uniform input cube. If nonzero it has weight at least a quarter.
Fix all variables outside a highest-degree monomial. On the remaining
cube the sum modulo two is one. Uniformity transfers the weight bound
to the rows themselves.

Write \(\beta\) for the density of ones and \(p_v\) for the column
densities. Equal rows imply \(A_{uv}=1\) by the diagonal. The mean
relative distance of two independent uniform rows therefore gives
\[
       (1-\beta)/4\ \le\ \mathop{\rm mean}_v 2p_v(1-p_v)
                    \ \le\ 2\beta(1-\beta).
\]
In particular \(\beta\ge1/8\). Equality at \(1/8\) forces all column
densities to be equal and the probability of equal rows to be
\(\beta\). Then \(A_{uv}=1\) exactly on pairs of equal rows. These
classes have equal size, so there are eight of them.

### Testing a single period

Suppose now that the size is at least 128. For a nonzero period of
weight \(W\) choose one representative of each of the \(M\ge64\)
two-word cosets. Between distinct representatives let \(a,b\) be
the distances outside and inside the support. Necessarily
\[
                  a+b\ \text{is even},\qquad a+\min(b,W-b)\ge10 .
\]
For blocks of sizes \(n_i\) and distances \(t_i\) consider the polynomials
\[
 F(t)=\sum_j c_j\prod_i K_{j_i}(t_i;n_i),\qquad
 K_l(x;n)=\sum_{h=0}^l(-1)^h{x\choose h}{n-x\choose l-h}.
\]
With all \(c_j\ge0\), the sum of \(F\) over ordered representative
pairs is at least \(c_0M^2\). For each product choose coordinate
subsets of the specified sizes in each block. Summing its character
expansion gives a sum of squares, as in the length-22 argument.

The integer coefficients in **bound23** of the
[checker](replay/check_five_factor_codes.py) satisfy
\[
       F(a,b)+B(b\bmod 2)\le0\quad\text{off the diagonal},
       \qquad F(0,0)<64c_0+24B.
\]
The following are all the tests, with the slack in the strict inequality.

| \(W\) | \(B\) | \(c_0\) | Admissible profiles | Slack |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 0 | 78 | 37 | 384 |
| 12 | 10 | 53 | 34 | 48 |
| 14 | 0 | 6 | 28 | 128 |
| 16 | 10 | 4 | 21 | 16 |
| 18 | 0 | 1 | 15 | 32 |
| 20 | 0 | 34 | 10 | 176 |
| 22 | 0 | 6 | 5 | 144 |

For \(B=0\) summation gives an immediate contradiction. For \(B>0\)
the parity of intersection with the period is constant on each coset.
If it varies, each value occurs on at least a quarter of the cosets
by the quadratic weight bound applied to both values. At least \(3/8\)
of ordered pairs then have odd \(b\). Summing forces
\(MF(0,0)\ge M^2(c_0+3B/8)\), again impossible. Consequently all
words are orthogonal to the period, since zero is present.

### Ruling out weight sixteen

Here the outside seven positions are even. No two representatives
can agree there, since \(\min(b,16-b)\le8\). Thus \(M=64\) and the
projections give every even seven-bit word. From any representative
the outside distances \(2,4,6\) occur \(21,35,7\) times. Put
\(T=8-b\), even with \(|T|\le a-2\) for distinct representatives.
Let \(r,u,v\) be the mean numbers per row in the cases
\((a,|T|)=(4,0),(6,2),(6,0)\), respectively. Write \(s=3u+4v\).

Sum over the second representative and average over the first.
The mean row sum of \(T^2\) is at least \(4M\), since \(T\) is half
the sum of the sixteen inside signs and its square has constant
term four and nonnegative character coefficients. The mean row sum
of \((7-2a)T^2\) is nonnegative by multiplying by the outside sign sum.
Counting the allowed values gives
\[
      316-4(r+s)\ge256,\qquad -252+4r+20s\ge0.
\]
Indeed the two constant terms here are \(64+35\cdot4+7\cdot16\)
and \(7\cdot64-35\cdot4-5\cdot7\cdot16\). Hence \(r+s\le15\)
and \(r+5s\ge63\), giving \(r\le3\).

Complementing all inside positions preserves distance modulo four,
since \(b\) is even. The cases divisible by four are the diagonal
coset and those counted by \(r,u\). It follows that
\[
     64\beta=1+r+u\le1+r+(15-r)/3\le8 .
\]
Equality is necessary, so \(r=3,u=4,v=0\). The eight equal-row
classes each consist of eight whole cosets. Within each class the
eight outside words have minimum distance at least four, since
\(a=2\) forces total distance ten. Their unordered distance sum is
at least \(4{8\choose2}=112\) and at most \(7\cdot4^2=112\).
Every pair must therefore have outside distance four, contradicting
\(u=4\).

### Ruling out two independent periods

The three nonzero periods in a two-space must all have weight twelve.
Grouping positions by their two generator bits \(00,10,01,11\)
gives block sizes \(5,6,6,6\), since each pair of nonzero block sizes
sums to twelve. Take \(M=|C|/4\ge32\) representatives. In each
distance profile \(t=(a,b,c,e)\) the sum is even and \(b,c,e\) have
the same parity by orthogonality. Complementing none or two of the
last three blocks gives four distances between cosets. All must be
at least ten off the diagonal. Let \(h(t)\) count those divisible
by four with multiplicities. Each distance occurs four times in the
corresponding ordered coset pair, so
\(\sum h=4\beta M^2\ge M^2/2\).

The last coefficient list in **bound23** has \(c_0=83\). On all
63 admissible off-diagonal profiles it gives \(F(t)+24h(t)\le0\),
while \(F(0)+24h(0)=32\cdot83+16\cdot24-32\). Summing gives
\((83+12)M^2\le M(F(0)+24h(0))\), impossible. This proves the
quadratic exclusion, including every uniform affine restriction with
minors of order at most two.

### Four independent periods without an encoding assumption

Choose a four-dimensional subspace \(K\) of periods. The
[coset checker](replay/check_five_factor_kernel.cpp) tests whether
five cosets of \(K\) can coexist. Write the nonzero weights of its
generator map as \(10+2h_u\) for \(0\ne u\in\mathbb F_2^4\).
If \(m\) columns are zero then
\[
  \sum_{u\ne0} h_u=(8(23-m)-150)/2,\qquad
  m_i=\frac{10-2\sum_{u\ne0}h_u(-1)^{i\cdot u}}8
                  \quad(i\ne0).
\]
Here \(m_i\) is the multiplicity of column \(i\). Each nonzero
column contributes eight times to the weight sum. The second formula
follows by summing the weights against the indicated character,
which gives \(-8m_i\).

Choose basis messages successively maximizing \(h_u\) outside the
span so far. The checker enumerates all compositions subject to
these upper bounds, discards nonintegral or negative multiplicities
and removes changes of basis using the 20160 ordered bases. This gives
519 types, with coordinates sorted by column type.

Translate one coset to zero. Each even coset has a unique representative
zero at the four pivot positions. One more position fixes parity, so
the representatives are linearly indexed by 18 bits. Keep nonzero
cosets of minimum weight at least ten. Two kept cosets are compatible
exactly when their sum is kept. To choose the second coset we may
permute positions in each equal-column block to sort its representative
there, fixing \(K\). For each such choice search its compatible
neighbours for three mutually compatible cosets. This is equivalent
to fitting five cosets including zero. Across the 519 types the totals
are 5607866 kept cosets, 550396 choices of second coset and 43136592
neighbour incidences. There is no triangle. Thus at most four cosets,
or 64 words, fit.

Both bounds are attained. Six binary generator rows in the same
integer convention are
\[
  7989669,\quad8286662,\quad8356344,\quad8388096,\quad4372884,\quad5102836 .
\]
The first four generate \(K\). The last two represent compatible
nonzero cosets, so including their sum gives 64 words. This linear
map is also quadratic in the degree-at-most-two convention.
Puncturing gives the stated length-22 example.

## Reproduction

Run at the repository root with assertions enabled. The Python check
uses only the standard library unless prime counts are requested.
The separate C++ search checks the two finite exclusions involving
unrestricted encoders.

~~~sh
python3 research/combinatorics/replay/check_five_factor_codes.py
mkdir -p .scratch
g++ -std=c++17 -O3 -march=native -Wall -Wextra \
  research/combinatorics/replay/check_five_factor_kernel.cpp \
  -o .scratch/check_five_factor_kernel
.scratch/check_five_factor_kernel
sage -python research/combinatorics/replay/check_five_factor_codes.py --primes
~~~

For the 192 prime witnesses replace **--primes** with **--csv** and
a fresh output path. Each row gives the code number, the six-bit
information mask, the fixed and moving primes, the 22 indices and
the corresponding bits in position order. The SageMath 10.9 replay
uses [the form construction](../../unpublished/universal-binary-codes/verify.py)
and [the lattice counter](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp)
compiled with GCC 13.3. The CSV has SHA-256
~~~
afe51b05c9480bcb891e4db1c8f78d9131f1ddd7902f917dc8b9395918c9e8ab
~~~

These are internal finite checks. The prime law and the asymptotic
existence proofs do not follow from the finite lists. The comparisons
with published codes do not settle priority or improve the unrestricted
table entries.
