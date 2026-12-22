# How many cyclic factors attain the trace bound?

Fix \(T=([1,-1,1,-9,-8]^{(-17447)})^{(19417)}\), with residual
module \(V=T[2]\). Write \(n=2^r\), \(r\ge1\). We consider totally real
multiquadratic \(F/\mathbb Q\) of degree \(n\), with every rational
character twist \(T^\chi\) of rank zero and with two-primary
Tate–Shafarevich group \((\mathbb Z/4)^2\), including the original curve.
Write \(X=\Sha(T/F)[2^\infty]\).

The prime budget has two different answers.

* In the transposition construction, **exactly \(2n\)** ramified
  transposition primes are necessary and sufficient for all \(2n\)
  possible factors of order \(4n\). This improves the two trees,
  which cost \(4(n-1)\). We give exact intermediate costs in degrees
  four, eight and sixteen below.
* If completely split residual primes can also ramify, the minimum
  count of transposition primes alone is **zero for every multiplicity**.
  One split prime can supply two coordinates. For the maximum, \(n\)
  such primes suffice and are optimal when they are the only places
  moving the planes.

We count ramification of the extension, once per prime. In both
constructions we also use three-cycle primes to adjust local square
classes or higher pairings. We do not minimise the total conductor.

## The exact last layer

**Theorem (Multiplicity by contraction).**
Regard
\(S_\chi=\operatorname{Sel}_2(T^\chi/\mathbb Q)\) as planes in
\(H^1(\mathbb Q,V)\). Put \(U=\sum S_\chi\) and
\(\Omega=\sum_\chi \omega_\chi\in\bigwedge^2 U\), where
\(\omega_\chi\) is the unique nonzero bivector of its plane. Then
\[
  2nX=\operatorname{res}(\operatorname{im}(\Omega^\sharp:U^*\to U)),
  \qquad
  \boxed{\#\{\text{cyclic factors of order }4n\}
                      =\operatorname{rank}_{\mathbb F_2}\Omega^\sharp.}
\]
The maximum is attained precisely when the planes are in direct sum.

Indeed [the signed trace calculation](HECKE_SHA_EXPONENT.md#the-last-doubling-is-a-sum-of-exterior-squares)
gives finiteness, \(4nX=0\), injectivity of restriction on \(U\), and
\(\langle 2nx,y\rangle=\tfrac12(l_x\wedge l_y)(\Omega)\).
Here \(l_x\) is pairing against restriction in binary coordinates.
Every functional occurs. Perfectness identifies \(2nx\) with restriction
of \(\Omega^\sharp(l_x)\). Only factors of order \(4n\) contribute to
this image, each once. Its rank is at most \(\dim U\le2n\), and in
the direct sum case the matrix is a sum of disjoint hyperbolic blocks.
This proof uses no graph hypothesis.

## Paying for the moving coordinates

In the transposition model the bad places of \(T\), two and infinity
are locally square for every character, and the good ramified primes
are transpositions or three-cycles. Only the former move the planes.
The lower bounds also work if the original conditions simply stay
unchanged. Let \(m\) count distinct ramified transposition primes.
The two auxiliary roots used to write the matrix do not ramify.

By [the switching construction](HECKE_SHA_EXPONENT.md#a-matrix-for-switching-the-kummer-conditions)
there is an alternating binary matrix
\[
 M=\begin{pmatrix}0&B\\B^t&A\end{pmatrix}
\]
on the two roots and \(m\) other vertices. For a character \(x\) keep
both roots and the support of \(c(x)=(d_i\cdot x)_i\), where
\(d_i\ne0\) records which generators ramify at \(i\). The plane is the
kernel of this principal submatrix, extended by zero. The same matrix
works for every character, even with overlapping prime supports.
The ramified line at a transposition is independent of the unit part.
The code \(C=\operatorname{im}c\) is even by nullity two. When the
multiplicity is positive, \(c\) is injective, since any repetition
by translation cancels the entire sum in characteristic two.

**Proposition (Prime lower bounds).**
Suppose the multiplicity is
\(2a>0\). Put \(d=\lceil\log_2 a\rceil\) and
\[
 h(d)=\min\{h\ge1:d+h\le 2^{h-1}\}.
\]
Then
\[
 m\ge\max(2a,r+h(d)).
\]
If transposition supports can be made disjoint by choosing generators,
then \(m\) is even and
\[
 m\ge \max(2a,\ 2r+2d,\ 2\lceil(a+2r)/2\rceil\ \text{if } a>1).
\]
Here and below the final term is omitted for \(a=1\).

First, if \(B\) has rank less than two, every plane contains the
same nonzero root vector, so their sum of bivectors has rank at most
two. Otherwise both root rows cut the ambient dimension to \(m\).
For \(a=1\) injectivity into the even code already gives \(m\ge r+1\).

### Compressing every weight-two switch at once

Join two coordinates when their sum as unit vectors belongs to \(C\).
Within each resulting class every even subset belongs to \(C\).
Let \(C_0\) be the sum of these even subcodes, of dimension \(t\),
and let \(b=m-t\) be the number of classes including singletons.
We claim that **each coset of \(C_0\) contributes rank at most two**
to \(\Omega\). Thus \(a\le 2^{r-t}\).

Here is a matching proof. A coset specifies one parity per class.
Make a matrix \(N\) from \(M\) by adding a complete graph on every
class, with one extra vertex in that clique if the class size has
the wrong parity for the specified support. Extra vertices have
no original edges. The matrix has even size. Expand its Pfaffian
over binary matchings, distinguishing original edges from added
ones even when they cancel. For a retained subset the remaining
clique vertices can be matched with total weight one if their
number is even, and zero otherwise. This includes the empty clique.
Roots must be retained. Consequently
\[
 \operatorname{Pf}N=\sum_{c\text{ in coset}}\operatorname{Pf} M[J_c]=0,
\]
where \(J_c\) includes the roots. Adjoin two probes with arbitrary
linear functionals as rows on the original vertices, zero elsewhere,
and no edge between them. The identical expansion now sums the
evaluations of the plane bivectors. Indeed for any singular even
alternating matrix the two-probe Pfaffian is zero in corank above
two, and in corank two it evaluates the kernel bivector. Split off
hyperbolic planes to see this, using that every basis determinant
is one over the binary field. Applied to \(N\) this proves the claim,
including for cosets of nonzero parity.

The quotient code on class parities has length \(b\), dimension
\(r-t\), and no words of weight one or two. A weight-two word could
be lifted to a single pair by toggling within classes. A parity
check matrix of rank \(m-r\) may take the all-ones row first, and
its columns are distinct. Hence
\(d+m-r\le b\le2^{m-r-1}\), proving the shared-support bound.

For separate blocks, \(t\) blocks have size two, and all others have
size at least four. Thus \(m\ge 4r-2t\ge 2r+2d\). There is a second
constraint. Retain the \(t\) pairs permanently, toggling their
internal edges in \(M\). On each support of the other blocks, the
two-probe calculation now uses just the principal matrix of this
one modified graph, with the two roots and \(2t\) permanent vertices.
There are no dummy vertices. If these \(2+2t\) rows of the whole
modified matrix are dependent, a common nonzero vector on the
permanent vertices lies in every such kernel by symmetry. All
nonzero contributions then have that factor in common, giving
\(a\le1\). Otherwise the row constraints give \(2a\le m-2t\).
Combining with \(m\ge4r-2t\) gives \(m\ge a+2r\) for \(a>1\).
In particular seven pairs of top factors in degree sixteen cost
at least sixteen primes in separate blocks, even though the
ambient dimension bound alone gives fourteen.


## Realising the graphs and the higher pairings

Call a graph eligible for the following construction if every support
kernel is a plane and there is a basis of the character space in which
the wedges in each batch
\(\{x:\max\{j:x_j=1\}=i\}\) are linearly independent. This is a
sufficient lifting condition. No independence across batches is required.

**Lemma (Realisation with one or two coordinates per prime).**
Any such graph with a faithful even support code is realised by
infinitely many fields as above with its specified transposition
labels. Moreover, any number of disjoint pairs of vertices with
equal labels can each be replaced by one good prime splitting
completely in \(\mathbb Q(V)\). This replacement preserves the
entire configuration of planes up to linear identification.

For single coordinates use the construction cited above, choosing
transpositions \(1\bmod8\), nonsquare modulo 431 and square at
the remaining original odd places. For double coordinates take
good split primes square at all original places. We can make all
graph primes pairwise quadratic residues. Evenness gives the
required square classes at 431 since a double coordinate removes
two identical labels.

We give details of the double coordinate. At a split prime the
unramified plane \(L\) has **two** transverse quadratic Lagrangians.
Both occur, one for each ramified local character, by
[Klagsbrun–Mazur–Rubin, Proposition 5.8](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=16)
with coefficient prime two. Fix one as reference, and take dual
bases of the two planes. The other is its graph into \(L\) by the
unique nonzero alternating two-by-two matrix.

As in the single-coordinate construction, switch the two auxiliary
roots to obtain the zero Selmer structure. Relaxing at a fresh split
prime supplies exactly two basis classes with prescribed transverse
coordinates. Indeed the transverse coordinates inject this relaxed
space into a plane. Replace just one unramified basis line by its
dual transverse line, retaining the other unramified line. This is
a quadratic Lagrangian differing in codimension one, so
[Theorem 3.9 there](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9)
gives odd dimension, necessarily one. Doing this for the other line
supplies the second basis class. One can thus take these two classes
unramified at every other new vertex. Together with the previous
classes they form a basis, by projecting to the relaxed coordinates
relative to the zero structure. Global quadratic reciprocity gives
the alternating matrix as before.

At the choice of a new split prime, prescribe the unramified
evaluations of the existing classes in **all of \(V\)** by
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
with residual element the identity, and Chebotarev. Choose a place
above the prime to fix the basis. This sets its two off-block rows.
It leaves one internal edge unspecified. Switching the reference
ramified character toggles exactly that edge in the equations and
leaves the other entries unchanged.

To make this a global choice, use initial squarefree products with
the given labels. At each split prime \(p\) give generator \(j\)
local square class \(\xi_p^{d_{p,j}}\), where \(\xi_p\) is the
chosen ramified class. Its valuation already agrees. Correct all
the remaining unit bits simultaneously for that generator with a
fresh three-cycle prime. Such primes can have arbitrary square
labels at the split primes while square at the original places
and the other graph primes. The only overlap of the residual field
with the abelian prescriptions is its quadratic sign field, on
which a three-cycle is trivial. Use positive primes, \(1\bmod8\).
These choices can also be square at earlier correcting primes.
Every character now uses either the chosen ramified condition or
the unramified one. At three-cycle primes \(H^1(\mathbb Q_p,V)=0\).
This explains why choosing a ramified plane independently at each
vertex of the character cube would be unnecessary and unjustified.

Finally use the batch basis, whether or not it is the basis in which
the supports were first specified. For each successive direction,
multiply its square class by a product of two fresh three-cycle
primes, individually locally square at all original, graph and
earlier auxiliary primes. The planes do not change. By
[the two-prime form of Theorem H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
and [the simultaneous prescription](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex),
the first forms can all be zero and the second forms all nonzero
on this batch. The proportion at this step is
\(4^{-2^{i-1}}\) for the fixed preceding choices. Indeed wedge
independence gives all first translations, and, conditional on
their vanishing, all second translations. The enlarged fixed set
of local square conditions is permitted as in
[the original lifting argument](HECKE_SHA_EXPONENT.md#setting-the-orders-without-changing-the-planes).
Earlier batches are unchanged. The empty character already has
the required group. The radical rule now gives rank zero and
exactly \((\mathbb Z/4)^2\) at each character. Changing back to
the initial basis restores the given graph labels. The fields
have degree \(n\), are totally real, and varying the final auxiliary
primes gives infinitely many distinct fields. No simultaneous
density over all the choices is asserted.

### When all planes share a line

The preceding wedge test runs out of room for the cheapest one-pair
example at degree sixteen. The following variant separates the
two lifting steps. Here all graph primes are transpositions.

**Lemma (Simultaneous lifting with a common line).**
Suppose every support kernel is a plane through one fixed
\(0\ne l\in S_0\), the label code is faithful and even, and in
some character basis the tensors
\[
                      x\otimes\omega_x
\]
are independent **within each batch**. Then the graph can be
realised with all the specified rational primary groups.

First realise the graph before the three-cycle adjustments. Write
\(S_x=\langle l,v_x\rangle\), taking all \(v_x\) in a fixed
complement to \(l\) in the ambient graph space. At each graph prime
the localisation of \(l\) is zero, since both local lines occur.
We claim that the initial first bits have the form
\[
                     B_{1,x}(l,v_x)=\sum_j x_j f_j(v_x)            \tag{1}
\]
for fixed functionals on that complement.

To prove this choose one cocycle for \(l\). For each \(x\) it
has a global cocycle lift into \(T^x[4]\), without imposing local
conditions on the lift. The obstruction is locally zero by local
Kummer lifting. Its group of locally trivial classes in
\(H^2(\mathbb Q,V)\) vanishes by
[Morgan–Smith, (3.6)](https://arxiv.org/pdf/2103.08530v3#page=13).
Indeed a locally trivial \(V\)-class in degree one restricts to
zero over the residual field by Chebotarev, and
\(H^1(S_3,V)=0\) by the normal group of order three with no fixed
vector. Use the Weil self-duality of \(V\).

Choose the lift at zero in the actual four-Selmer group, possible
because the base first form is zero. Fix cocycle lifts for the
basis characters with exactly the same reduction, correcting by
coboundaries if needed. The lift at zero plus the sum of the
corresponding differences with weights \(x_j\) works globally
at \(x\). Indeed the actions on the additive group \(T[4]\)
differ by multiplication by \(1+2\chi_x(g)\), with twist bit
\(\chi_x(g)\) linear in \(x\). On differences valued in \(V\)
the action does not change.

Choose local Kummer lifts with the same affine dependence.

* At original places use the base lift, since the twists are
  locally square there.
* At a graph prime the cocycle for \(l\) is a coboundary.
  Lift its primitive once into \(T[4]\) and take its coboundary
  for each twisted action.
* At a good unramified place away from two, an unramified
  cocycle lift suffices. Fix a lift of the Frobenius value,
  taking the base cocycle value there. The cocycle on the
  procyclic quotient then varies affinely by the same action
  calculation. At any three-cycle adjustment prime the local
  \(H^1\) for \(V\) vanishes.

By [Morgan–Smith, proof of Proposition 3.5](https://arxiv.org/pdf/2103.08530v3#page=14),
the first bit is the sum of local pairings of global minus local
lifts against \(v_x\). Each difference is an affine family of
\(V\)-cocycles. Only finitely many places contribute, by
unramified orthogonality outside the fixed ramification of all
basis lifts and classes. The constant term can only come from
the graph primes. There it pairs a class in the unramified line
(the base lift is Kummer) against \(v_x\), hence is a multiple of
the transverse coordinate \(v_{x,p}\). This equals
\((d_p\cdot x)v_{x,p}\) since it vanishes off the support.
This absorbs the constant term and proves (1).

Every \(f_j\) extends to an alternating functional on wedges by
prescribing its values on \(l\wedge v\) for \(v\) in the complement.
Apply [Theorem G](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
once per direction to the entire affected list \(x_j=1\).
The corrections add, with all earlier auxiliary primes included
in the fixed local labels. Thus **every first form becomes zero**
before the second step, even in the presence of relations among
the first bits.

For the second step, adjust direction \(i\) again with two fresh
individually admissible primes. Condition on preserving the zero
first forms on the entire list \(x_i=1\), an event of positive
proportion. We need the second bits only on its current batch.
A nonzero character of those bits with nonzero total wedge is
balanced by H. For a cancelling character, let \(J\) be its
support. Then \(\sum_{x\in J}v_x=0\) in the chosen complement.
The [vertex-test proof, (V1)–(V3)](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/shared-planes.tex)
applies with the following two changes.

1. The matrix \(\sum_{x\in J}l v_x^t\) is already zero. No
   auxiliary graph lines are needed. Append \((l,0),(0,v_x)\)
   on duplicate copies for each pair \((l,v_x)\). All rows of
   the two coordinate tuples are now mutually orthogonal for
   the binary dot product. Pad by zeros to even length and
   extend to a self-dual code (adjoin the all-ones vector,
   then complete a Lagrangian modulo that vector in its
   orthogonal). All appended tests have value zero.
2. By tensor independence there is a linear functional \(d\)
   with \(\sum_{x\in J}d(x)\omega_x\ne0\). In (V3) take \(g\)
   fixing \(V\) with twist bits \(d(x)\). This is possible
   because the current totally real multiquadratic field is
   disjoint from the residual field, whose only quadratic
   subfield is imaginary. The duplicate copies have the same
   twist bits.

Explicitly the quotient by the code on two-torsion has the
principal polarisation used in (V2). Both tuples die on projection,
so their second test is the first test on orthogonal lifts there.
In (V1) use \([g,h],h'\) with \(h,h'\) fixing all torsion actions
at this step, namely those on the binary modules of the list and
the code quotient. Formula (V3) makes the added form factor through
the projection back to \(V\)-coordinates, so it kills the vertical
kernel and preserves the orthogonal lift conditions. On our test
it evaluates \(\sum_{x\in J}d(x)\omega_x\) by the alternating form
from evaluation at \(h,h'\). These forms span by the residual
evaluation lemma, since the quotient action over the residual
field uses only quadratic characters. The translation fixes all
first forms on the original curves, including the other affected
batches, since their two-torsion action of \(g\) is trivial.
So a translation flips this character while preserving the
conditioning. The fixed-list translation estimate of the vertex
proof gives balance. Fourier inversion gives joint uniformity on
the batch. Set all its second bits to one and proceed in increasing
order. Later adjustments leave completed batches alone.



## A recursion with no wasted coordinates at the maximum

**Theorem (Optimal maximum and all intermediate multiplicities).**
In the transposition model the least cost for \(2n\) factors of
order \(4n\) is \(2n\), even with separate blocks. For every
\(1\le a\le n\) there is a separate-block construction of exactly
\(2a\) factors costing at most
\[
 n+\begin{cases}0&a=1,\\2\lceil a/2\rceil&a>1.\end{cases}
\]
If split primes are permitted, zero transpositions suffice in
every case. For the maximum the minimum weighted cost \(m_1+2m_2\)
is \(2n\), counting good transposition and split primes respectively
and keeping the original local conditions fixed.

### Doubling a pair of graphs

Here is the linear algebra used twice below. Take two alternating
graphs \(A,A'\) with the same \(b\) roots and \(s\) nonroots, \(s\)
even. On every support, including the roots, the kernel has dimension
\(b\). In each graph the extended kernels span a space of dimension
\(s\) complementary to \(\ker\Delta\), where
\(\Delta=A+A'\) has rank \(s\). Take
\(\Delta=PJP^t\) with \(P\) of full column rank and \(J\) a sum
of exchange pairs. Let \(S\) be block diagonal on those pairs
with blocks \(\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)\).
It preserves \(J\), and \(1+S\) is invertible. Add one direction
of \(s\) vertices, using the alternatives
\[
 H=\begin{pmatrix}A&P\\P^t&J\end{pmatrix},\qquad
 H'=\begin{pmatrix}A'&PS\\S^tP^t&J\end{pmatrix}.
\]
When inactive the old kernels remain. When active, eliminating
\(J=J^{-1}\) interchanges the graphs on every old support.
In \(H\) the new coordinates are \(JP^tv\) for an old \(A'\)
kernel vector \(v\), and in \(H'\) they are \(JS^tP^tv\) for
an \(A\) vector. These maps identify the opposite spans with the
entire new coordinate space, since \(\ker P^t=\ker\Delta\).
Inactive and active spans are therefore disjoint. The new
difference has kernel exactly \(\ker\Delta\oplus0\), by the
off-diagonal block \(P(1+S)\). This proves the hypotheses again
with \(2s\). In particular independent kernel vectors, or
independent plane wedges, remain independent. For planes the
two contraction ranks add, since the two spans are disjoint.

Start with one root and two vertices in one direction. Join just
the first vertex to the root, or just the second in the alternative.
The two extended kernel vectors in either graph are the root and
the isolated vertex, complementary to the line spanned by the sum
of the two vertices. Doubling produces \(n\) independent vectors
on \(n\) nonroots in even blocks of sizes \(2,2,4,\ldots,n/2\)
(start with just \(2\) at \(r=1\)). Take two disjoint copies
with corresponding labels. All \(n\) planes form a direct sum,
so the lifting lemma applies and the lower bound is attained.


### Varying just the second root

Keep the first one-root graph. On the other root we only need
nonzero kernel vectors whose span has dimension \(a\). Indeed
writing the vectors as \(v_x,w_x\), the wedges \(v_x\wedge w_x\)
are independent by independence of the \(v_x\). In the direct
sum of the two coordinate spaces their sum has off-diagonal
block of rank exactly \(\dim\langle w_x\rangle\).

For \(a=1\) take just an isolated root. For a power of two \(a>1\)
use the one-root graph on the first \(\log_2 a\) directions. In
the remaining cases write \(a=k+u\), with \(k\) the largest power
of two below \(a\), \(1\le u<k\). For \(k=2,\ a=3\) append a new exchange
pair to the two-vertex construction and join one member to the
root. With the new pair active its other member copies the root
coordinate, adding exactly one dimension. For \(k\ge4\) write
the graph on \(k\) nonroots in its last doubling form
\(H=\left(\begin{smallmatrix}A&P\\P^t&J\end{smallmatrix}\right)\).
Let \(H_C\) replace \(P\) by \(PC\), with \(CJC^t=J\) and
\(\operatorname{rank}(1+C)=\lfloor u/2\rfloor\). Every such rank
is possible by taking identity, transvection or order-three blocks
on the exchange pairs. The graph \(H_C\) is obtained by changing
basis within the last block. Its kernel vectors still span a
complement to the old radical \(R=\ker P^t\oplus0\), which is a line.

Now \(H+H_C\) has just the off-diagonal blocks
\(P(1+C)\) and its transpose, so has rank \(2\lfloor u/2\rfloor\)
and kills \(R\). Factor it as \(QJ_0Q^t\) with that many independent
columns. For odd \(u\) append a further column annihilating \(R\)
independent of these columns, and its zero partner, extending
\(J_0\) by one exchange pair. This is possible since \(R^\perp\)
has dimension \(k\). The difference is unchanged. Add one block
using \(H,Q,J_0\) in the doubling display. The inactive span has
dimension \(k\), and the projection of the active span to the
new block has dimension \(u\). To see that the total is **exactly**
\(k+u\), a zero projection gives \(Q^tv=0\), so
\((H+H_C)v=0\). The root rows then put \(v\) in the inactive
span: the latter is the kernel of the nonzero root row of \(H\)
by dimension. Thus no extra vector occurs. This costs
\(k+2\lceil u/2\rceil\) vertices. Directions unused by the
second graph are harmless because the first graph uses all of them.

All labels occur in even packets. Replacing pairs by split primes
proves the zero-transposition assertion. Conversely, even when
the unit part at a split prime varies with the character, relaxing
all moving primes adds at most \(m_1+2m_2\) dimensions to the
space with both roots switched and Selmer zero. After relaxing
the roots too there are two more coordinates. Restoring both
roots imposes the same two linear equations on every plane.
If their rank is less than two a common root line survives.
Otherwise the span has dimension at most \(m_1+2m_2\), as claimed.
For multiplicity zero the original [three-cycle family](HECKE_EQUAL_FOUR.md)
suffices, since all its planes coincide.

## Small minima and more sharp families

**Theorem (Exact costs in small degrees and on eight progressions).**
The entries below count ramified transposition primes in the
transposition model, in order \(a=1,\ldots,n\). Each entry is
the minimum. At degree thirty-two, the shared-support minimum
for one pair is six.

| Degree | Shared supports allowed | Separate blocks |
|---:|:---|:---|
| 2 | 2, 4 | 2, 4 |
| 4 | 3, 5, 6, 8 | 4, 6, 8, 8 |
| 8 | 4, 6, 7, 8, 10, 12, 14, 16 | 6, 8, 10, 10, 12, 12, 14, 16 |
| 16 | 5, 7, 8, 8, then \(2a\) | 8, 10, 12, 12, 14, 14, 16, 16, then \(2a\) |

For \(n=16\cdot2^j\) and \(a=c\cdot2^j\), \(8\le c\le15\),
the minimum is \(2a\) in both models for all \(j\ge0\).
The case \(c=16\) is the general maximum above.

For the proof the lower bounds are those in the proposition.
For the upper bounds the [binary certificates](hecke-slice-profiles/replay/check_sha_multiplicity.py)
give the graph, support labels and lifting basis for each finite
case beyond degree two. Each hexadecimal label is one column,
and the first two low bits of every matrix row are the roots.
The checker forms every principal kernel, embeds it by zero,
computes the contraction rank and tests independence separately
on each batch. For instance the degree-eight cost four uses
labels \(1,2,4,7\) and flag rows \(4,1,3\). Testing just the
sum of wedges would omit the simultaneous lifting check.
The lemma gives arithmetic existence in every certified case.
For one pair in degrees sixteen and thirty-two use the common-line
lemma with second root isolated and labels the coordinate vectors
followed by their sum. The respective rows in hexadecimal are
(0c,00,01,11,68,50,30) and (1c,00,01,51,29,d0,a8,60).
The flag masks in decimal are (8,4,2,1) and (16,8,4,1,3).
In both cases the last batch is too large for wedge independence,
and the checker tests the tensors instead. At degree two a single
edge from a root to one of two vertices
in the only block gives \(a=1\). Two copies give \(a=2\).

For the progressions the checker also supplies the partner
matrices at degree sixteen. Both alternatives have independent
wedges, full contraction rank \(2c\), and spans of dimension
\(2c\) complementary to the radical of their difference.
The two-root doubling argument therefore applies indefinitely.
The checker tests the first doubling as a finite cross-check. It also
tests the general intermediate construction for every positive
multiplicity in every degree up to sixty-four.

### Replay and scope of exhaustion

Run from the repository root:

    python3 research/arithmetic/hecke-slice-profiles/replay/check_sha_multiplicity.py --exhaust

The small search exhausts faithful even label codes and all
root-rank-two matrices up to the following reductions for
\(r=2,3\), \(r+1\le m\le6\). Root rank below two is already
settled for the exclusion of \(a>1\). Permute vertices and
change character basis, then use a root basis to set the first
two independent columns to the coordinate columns. A shear of
the root coordinates by \(Lz\) in the nonroot coordinates
replaces \(A\) by \(A+B^tL+L^tB\). Eliminate all edges meeting
either pivot vertex, choosing the pivot-pivot edge once, then
the two entries at every other vertex. This preserves all support
spaces under one change of basis as the roots are always present.

| Degree | \(m\) | Matrices scanned | Largest \(a\) at root rank two, or 0 if none |
|---:|:---|:---|:---|
| 4 | 3, 4, 5, 6 | 7, 70, 1240, 83328 | 0, 1, 2, 3 |
| 8 | 4, 5, 6 | 70, 1240, 124992 | 0, 1, 2 |

Beyond this range the search for minima uses the proved cost
bounds to discard every smaller size and checks witnesses at
the claimed sizes. It does not enumerate every graph at those
sizes. The certificate is finite linear algebra. It does not
enumerate number fields or compute Tate–Shafarevich groups.

### What remains

The transposition-only intermediate minima in general degree
are open here. At cost \(r+1\) the faithful code would be the
entire even code. Every pair of columns of \(B\) must be dependent,
since otherwise switching that pair gives zero kernel. A common line
then confines all wedges to a space of dimension at most \(r+1\)
(rank zero gives constant planes). Even the labelled tensors span
at most \(r(r+1)\) dimensions, less than the final batch size
\(2^{r-1}\) from \(r=7\) on. This limits the independence argument.
It does not rule out compatible dependent pairings. The cost bounds
also do not address extensions changing the original bad or dyadic
local conditions.
