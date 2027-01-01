# Nonlinear encoders from one moving prime

All sixteen Nordstrom–Robinson coordinates can use the third bit
of the same level-1724 form with **six prime factors each**. One
prime moves. A selector of density \(2^{-23}\) uses just first and
second bits. The arithmetic point is that we can make the six
entries in each four-space agree with the very same pair probes
wherever those entries recur.

Three products cannot encode every quadratic with affine entries.
The third bit handles every balanced quadratic of polar rank at
most four and precisely one rank-six type. Higher layers give all
Boolean maps. Allowing further second bits in affine equations
changes the model, as explained at the end.

## Readings and cost

Use the graph, curve and marking of
[Universal Binary Codes in One Modular Form](../../unpublished/universal-binary-codes/main.tex),
§§2, 6 and 8. The primes in \(\mathcal P_i\) are odd, congruent
to \(i\bmod4\) and nonsquare modulo 431. Fix an odd subset \(S\)
of a finite pool in \(\mathcal P_1\) and vary \(q\in\mathcal P_3\).
For \(s\ge0\) read
\[
 b_{s+1}(S)=2^{-s-(|S|+1)/2}c(q\prod_{p\in S}p)\pmod2 .
\]
Require integrality for **every** \(q\) before selection. Densities
are relative natural densities among these moving primes. By the
[layer law](HIGHER_BITS.md#proof-of-the-single-coordinate-law)
a nonzero reading for \(s\ge1\) requires old nullity \(2s+1\).
On a detecting adjacency row \(z\) it reads the Pfaffian of the
first pairing on the surviving \(2s\)-space. Indeed the Selmer
length must equal the two-torsion dimension. On an undetected
row the bit is zero. Thus at least \(2s+2\) factors are necessary
even with unrestricted selection.

Take an edgeless pool with a pivot \(t\). Impose \(z_t=b_1(\{t\})=1\)
at cost one bit. Other vertices have corrected classes \(v_i=i+z_i t\).
Use the probes
\[
                 P_{ij}=b_2(\{t,i,j\}),\quad i<j.
\]
They read the pairing on \(v_i,v_j\) on their own twists.
Conditional on the pivot all remaining row bits and all \(P_{ij}\)
are independent fair bits in the limit. The graph theorem gives the
row. For each row refine by the residues in Lemma 8.2 of the manuscript.
The \(v_i\) form a basis, so an arbitrary common alternating form
gives every list of entries exactly once, even after translation.
This works inside every compatible fixed reduced progression.

Our main model takes **one nonempty affine subspace** in these uniform
coordinates, of codimension \(e\) after imposing the pivot. Its total
density is \(2^{-1-e}\). The labelled input is an affine surjection to
\(h\) bits there. Unused free coordinates are allowed. Each output
uses \(S=\{t\}\cup I\) for a fixed \(2s\)-set \(I\) outside the pivot.
We arrange for the actual matrix on \(I\) to be \(P[I]\) or a specified
affine translate as below. The main model uses \(s\ge2\). We never test the requested bits. The
cost counts independent equations, without a prime-height or running
time assertion.

As in the manuscript the arithmetic results use its ordinary
comparison at 431, including the review obligations in its
[verification record](../../unpublished/universal-binary-codes/README.md).
The constructions below choose primes by existence. The joint
law for three-spaces in [Exterior codes, E1](EXTERIOR_CODES.md)
uses a full core and auxiliary primes. Its E2 illustrates why
simply dropping the other vertices of an arbitrary core can
change the answer. Here we choose the core itself to control
each insertion.

## Prescribing changes of pairing

**Lemma (Independent changes at a third vertex).**
On an arbitrarily large finite labelled edgeless pool one may
prescribe arbitrary bits \(d_{k;ij}=d_{k;ji}\) for distinct \(k,i,j\).
On any old subset containing \(i,j\) and omitting \(k\), inserting
\(k\) changes their pairing by this bit. In the presence of \(q\)
the change on old classes killed by its row is the restriction
of the same matrix of changes.

Use twists by products of signed primes even for subsets not used as
indices. Choose the vertices successively, each 1 modulo eight and
all earlier vertices, and 13 modulo 431, with zero row. Their quadratic
characters split at one another by reciprocity.

First, the change on adjoining \(k\) to \(\{i,j\}\) is unchanged in
the presence of further old vertices. On a whole old set the change,
restricted to classes killed by the row, is likewise unchanged by
also adjoining \(q\). Indeed use the sum pairing for two twists in
Morgan–Smith, [Field change](https://arxiv.org/pdf/2206.13403#page=35),
Example 4.6 and §8.2, (8.2)–(8.4). Write \(V=E_0[2]\), \(\chi_k\)
for the character of \(k\). The sequence is
\[
  0\longrightarrow V \xrightarrow{\Delta}
  \operatorname{Ind}_{\ker\chi_k}^{G_{\mathbb Q}} V
   \xrightarrow{\nu} V\longrightarrow0
\]
with sum, induced Kummer and intersection local conditions. The
maps are diagonal and sum in geometric coordinates. Compare the
two insertions with the same cocycles, cochain lift and primitive
in Morgan–Smith, [Definition 3.2](https://arxiv.org/pdf/2103.08530v3),
as in the manuscript's Lemma 8.3. At two, infinity and all other
old vertices the character splits. At \(k\) the inputs vanish
locally by the zero row. At \(q\) they vanish by the row equations
in the comparison involving \(q\). A local coboundary lifting the
first cocycle then works for both curves. At 431 all parameters
are units and become squares over the unramified quadratic extension
of \(\chi_k\), giving identical induced conditions. Elsewhere the
conditions are unramified. Thus identical local lifts work. Apply
bilinearity on the old set before adding \(q\).

The same independence of the insertion holds on any edgeless
pool in these prime classes. At another old vertex where
\(\chi_k\) does not split it is unramified quadratic. For a
retained vertex the two base parameters differ by a unit, which
becomes a square in that extension. At a changing old vertex
both retained classes vanish locally. At two all extra signed
prime twists are unramified, so the same split or unramified
comparison works. The special congruences above simplify the
prescription step.

At the step adding \(j\), prescribe the changes with \(j\) inserted
on earlier pairs by Lemma 8.2 on the full earlier set. We must also
prescribe, for **every ordered pair** of different earlier vertices
\(k,i\), the effect of inserting \(k\) on \(i,j\).

For each such pair use the displayed sequence first for the base
twist by \(i\) alone. Its common two-Selmer space with the twist by
\(ik\) is the line on \(i\), by the graph description. The sum
pairing vanishes on the line by alternation. The left kernel theorem
([Field change](https://arxiv.org/pdf/2206.13403#page=36), Theorem 8.4)
gives an induced Selmer lift of \(a_i\), the vertex cocycle. Adjust
by a coboundary to lift the chosen representative exactly. Write it
\[
              (a_i,0)+\Delta b_{k,i},\qquad
              db_{k,i}=\chi_k\cup a_i .
\]
Choose these lifts before choosing \(j\), avoiding their finite
ramification at the new prime.

Use this global cocycle lift now for the base twist by \(ij\). In
Definition 3.2 the primitive can be zero. Away from \(j\) the
lift still satisfies the local condition. At \(i,k\) and two the
new unit is square, at 431 use the unramified extension as above,
the other good odd places retain unramified conditions and the
real sign is unchanged. At \(j\), \(\chi_k\) splits and \(a_i\)
has zero local class. The lift has two equal unramified local
classes represented by \(b_{k,i}(\sigma)\) modulo \((\sigma-1)V\)
for Frobenius \(\sigma\). A coboundary lift is locally admissible.
The discrepancy paired with \(a_j\) is exactly the bit of this
coinvariant. Indeed the unramified and transverse Kummer lines
are distinct self-annihilating lines in a perfect two-dimensional
local pairing and \(a_j\) generates the transverse one (§6.1).
This computes \(d_{k;ij}\).

Finally these bits can all be changed independently without disturbing
the prescription on old pairs. For \(g,f\) fixing \(V\),
\[
 b_{k,i}([g,f])=\chi_k(g)a_i(f)+\chi_k(f)a_i(g).
\]
Choose \(g\) with all old evaluations zero and character vector the
unit at \(k\), and \(f\) with characters zero and arbitrary evaluations
on the old vertices. These choices follow from §6.2. The characters
are independent over \(\mathbb Q(V)\) by their separate ramification,
and cyclotomic data are disjoint over that field from the old
evaluation extension. Left multiplying \(\sigma\) by this commutator
fixes its row, residual action and congruences, and adds \(a_i(f)\)
only in the block with first index \(k\). In the proof of Lemma 8.2
the corresponding translation on all old pairings is zero since
every old cocycle vanishes on \(g\). Use one common finite Galois
quotient also retaining the lifts. The prescribed local classes
and pairing bits are conjugacy invariant, so Chebotarev gives the
next prime. This completes the induction. In contrast,
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
assumes no fixed vectors at the new ramified primes. Here they
are transpositions with a fixed line.

Consequently on \(I\) the actual entry is
\[
 P_{ij}+
 \sum_{k\in I\setminus\{i,j\}}
       (d_{k;ij}+z_i d_{k;tj}+z_j d_{k;ti}).                 \tag{1}
\]
Insert the missing vertices into the probe triple and evaluate
on \(v_i,v_j\). In particular all offsets can be **zero** without
any residue thinning, calibration table or further row equations.
Setting \(d_{k;ab}=1\) for selected leaves \(k\), with all other
changes zero, toggles the \(ab\) entry on exactly the four-sets
\(\{a,b,i,j\}\) crossing the chosen cut. Formula (1) accounts for
the compatibility of shifts on overlaps.

## Nordstrom–Robinson

**Theorem (Six factors).** Ten fixed primes suffice. Every admitted
prime gives the specified Gray encoding, with each word of limiting
conditional mass \(1/256\). The density \(2^{-23}\) is optimal for the
labelled layout below with its common unit entry and zero offsets.
Six factors per output are optimal throughout the third layer.

Use the systematic octacode generator \([I_4\mid A]\) with
\[
 A=\begin{pmatrix}3&1&2&1\\1&2&3&1\\3&3&3&2\\2&3&1&1\end{pmatrix}.
\]
This is the row reduction in the manuscript's Proposition 7.7 of
[Hammons et al., (51), Theorem 12](https://arxiv.org/pdf/math/0207208v1#page=23).
The Gray map sends digits \(u+2v\) to \((v,v+u)\), interleaved by
symbol. Write the message \(x+2y\). For a column \(a+2b\),
\[
 u=a\cdot x,\qquad v=L+\sum_{i<j}a_i a_j x_i x_j,\qquad
 L=a\cdot y+b\cdot x.
\]
The carry of \(m\) units is \(\binom m2\bmod2\). Put
\(D=x_1+x_3,\ E=x_2+x_4,\ U=x_1+x_2,\ V=x_3+x_4\).
The products for columns 5 through 8 are \(DU,DV,EV,EU\),
with respective affine remainders \(R=L+x_i\) for \(i=1,3,4,2\).
For instance \(DU\) includes the extra square \(x_1^2=x_1\).

Besides \(t\), use hubs \(a,b\) and leaves 1 through 7. Set all
changes to zero. Write \(p_i=(P_{ai},P_{bi})\). Set \(P_{ab}=1\).
Each reading on \(a,b,i,j\) now gives
\[
                 P_{ij}+\det(p_i,p_j).                       \tag{2}
\]
Use all fifteen pairs among leaves 1 through 6 and the pair 17.
Set
\[
 (p_1,\dots,p_7)=((D,0),(D,0),(E,0),(E,0),(0,U),(0,V),(*,0))
\]
where the star is free. The first six spokes and the entries on
the following eight pairs produce the last four Gray symbols.

| Column | Pair for \(v\) | Pair for \(v+u\) | Entries \(P_{ij}\) respectively |
|---|---|---|---|
| 5 | 15 | 25 | \(R_5,R_5+u_5\) |
| 6 | 16 | 26 | \(R_6,R_6+u_6\) |
| 7 | 36 | 46 | \(R_7,R_7+u_7\) |
| 8 | 35 | 45 | \(R_8,R_8+u_8\) |

In order on \(12,13,14,23,24,34,56,17\) leave eight entries free
and interpret them in pairs as \(y_i,y_i+x_i\). Their determinants
vanish. This defines the input by an invertible linear change of
eight free probes. Equating the hub entry, thirteen spoke entries
and eight table entries costs exactly \(1+13+8=22\) independent
equations beyond the pivot. No output coefficient is probed.
Every input has the same number of completions. All sixteen old
sets are edgeless of size five and the pivot detects every one.
Thus (2) proves the assertions on the actual coefficients.

Here is sharpness for this layout. Keep the listed supports and
assigned Gray functions, zero offsets and \(P_{ab}=1\), but allow
any affine selector and any affine input surjection. Project to
the 31 entries in (2), including all spokes. The input is determined
by the outputs, so it descends affinely to this projection. Choose
an affine section over the input. On its first six spokes let the
two columns of linear parts evaluated in a direction \(x\) be
\(A(x),B(x)\in\mathbb F_2^6\). A variation in a fixed input fibre
with spoke columns \(c,d\) satisfies
\[
                 c\wedge B(x)+d\wedge A(x)=0
\]
for every \(x\), by taking mixed differences of all fifteen outputs.
If \(c,d\) are independent, extending them to a basis shows both
columns lie in their span for every \(x\). Then all output polars
on these pairs span at most a line. If \(c,d\) span one dimension,
change the two hub coordinates to put \(d=0\). Then \(B(x)\)
is proportional to \(c\), so all those polars have a common
linear factor. Both alternatives are impossible. The polars of the four products
span the full exterior square of the three independent forms
\(D,E,U\), since \(V=D+E+U\). Their planes have zero total
intersection. Hence all first six spokes are fixed on each fibre.
The first spoke varies with the input since pair 15 is nonlinear.
The same mixed difference at 17 therefore allows at most a line
of variations on spoke 7. Once all spokes and the input are fixed,
every leaf entry in the projection is forced by (2). The projection
has dimension at most nine, proving \(e\ge31-9=22\). This does
not minimize over other support systems or arbitrary relabellings.

## Quadratics and exact factor tests

**Theorem (Affine Pfaffian order).** For labelled inputs in the
main model the least common order \(s\ge2\) is the maximum of
the individual least orders \(s\ge2\) of pointwise affine Pfaffian
representations of size \(2s\). The optimal maximum factor count
at that order is \(2s+2\) for any map with a nonzero coordinate.
An all-zero map also has readings on these supports. The worst
order for all quadratics in \(h\) inputs is
\[
             \max(2,1+\lceil\lfloor h/2\rfloor/2\rceil).       \tag{3}
\]

Indeed take an affine section over the input. By (1) every entry
is affine there. Conversely use zero changes, separate sets for
the matrices, and impose the entries as affine forms in free
probes outside them. Pad smaller orders by constant alternating
unit pairs. One may share every identically labelled submatrix.
The factor assertion follows from the layer law. This proves an
exact finite test even for a general coordinate. At order \(s\)
enumerate the \(2^{(h+1)\binom{2s}2}\) lists of affine entries
and compare on all \(2^h\) inputs. The constructions below bound
the orders to test. No equality of formal polynomials is required.

For a quadratic \(Q\), polarize by
\(Q(x+y)+Q(x)+Q(y)+Q(0)\), and let the rank be \(2r\). Splitting
off symplectic pairs gives, in affine coordinates, one of
\[
 H_r=\sum_{i=1}^r X_i Y_i,\qquad 1+H_r,\qquad Z+H_r .
\]
Indeed subtracting the hyperbolic products leaves an affine form.
Translate the paired variables to remove their linear terms. A
nonzero radical slope absorbs the constant into \(Z\).

At the third layer the exact criterion is
\[
              r\le2\quad\text{or}\quad Q\simeq H_3 .
\]
For \(r\le2\) use the remaining product for the affine term times
one. Rank six forces an onto linear part in the six entries and
therefore gives precisely the split function \(H_3\) with possible
unused variables. Larger rank is impossible. In particular three
products do not permit an independent extra linear term at full
rank.

At any order \(s\), one can realize \(2s-2\) products plus an affine
term. Give the first \(2s-2\) vertices a fixed perfect matching
of ones and no other internal edges. From the last two vertices
use vectors \(U,V\) to these vertices and join the last two with
entry \(L\). The matching expansion is
\[
                  L+\sum_i U_i V_{\pi(i)}
\]
where \(\pi\) exchanges partners. This proves the upper bound in
(3), and also handles \(r=0\).

For necessity fix any zero of a nonconstant coordinate and a
nonzero kernel vector \(v\) of its alternating matrix there.
The equations \(M(x)v=0\) give a flat of zeros of codimension at
most \(2s-1\), since \(v^t M(x)v=0\). Its directions are isotropic,
so it has codimension at least \(r\). Equality would require the
whole radical and a Lagrangian in the quotient. A nonzero radical
slope forbids this. So does \(1+H_r\) for \(r>0\). In fact if
a quadratic vanishes on such a flat, translate the flat to the
origin. Summing its sign over the cosets of the direction space
gives a positive sum, since on each other coset a nontrivial
linear character cancels. But the sign sum of \(1+H_r\) is
\(-2^{h-r}\) by multiplication over pairs. Thus \(2s-2\ge r\)
for these two types. Taking \(1+H_{\lfloor h/2\rfloor}\) for
\(h\ge2\) proves (3). For \(H_r\) the bounds coincide for even
\(r\). For odd \(r\ge5\) only the smaller candidate \(s=(r+1)/2\)
needs the finite test above, on just \(2r\) variables by restriction
and extension. We do not give a closed classification of that test.
The kernel-vector method here is the alternating version of the
[Gray cost argument](../../unpublished/universal-binary-codes/main.tex)
in Theorem 7.8.

### Selection for one quadratic

With \(h\) designated external input bits independent of the six
entries, zero offsets and one four-space, the exact additional
codimension \(e\) is \(3+r\) for \(H_r\), and \(4+r\) for the other
two types, whenever representable. This includes constants.
For split products pin both entries in each active pair, and just
one zero in each unused pair. The extra affine term, if needed,
pins both entries of one more pair.

Conversely project the admitted space to the input and six entries.
The common fibre direction \(T\) in the entries is isotropic for
the polar form of \(H_3\). On an affine section with entries \(p(x)\),
constancy in each fibre gives
\(H_3(t)+\langle p(x),t\rangle=0\) for every \(t\in T\), with
brackets denoting the polar form. Hence \(p(x)\) lies in one coset
of \(T^\perp\). There \(H_3\) descends to a nonsingular quadratic
on \(6-2\dim T\) variables. Its sign sum is positive, since all
other cosets of \(T^\perp\) cancel by translation by elements of
\(T\), and the full sign sum is positive. Consequently \(r\le
3-\dim T\), with equality possible only in the split case by
surjectivity on this quotient. Now \(e\ge6-\dim T\). Equations
solving for entries outside this projection cannot lower its cost.

## Arbitrary maps and the cost of selection

**Theorem (Higher layers and worst costs).** In the main model
every Boolean map on \(h\) inputs occurs, with mass
\(2^{-h}|f^{-1}(u)|\) at \(u\) conditional on selection.
For a fixed \(s\ge2\) the worst additional codimension over
arbitrary lists of order-\(s\) affine Pfaffians is
\(\Theta_s(2^{(2s-1)h})\) as \(h\) grows. In particular it is
\(\Theta(8^h)\) for all third-layer quadratics together.

Put \(N=2^h\). For all Boolean maps of arbitrary finite output
length, optimizing separately, the worst minimum costs are

| Quantity | Order of growth |
|---|---|
| Maximum factors per output | \(\Theta(\sqrt{N/h})\) |
| Additional codimension \(e\) with unrestricted order | \(\Theta(N^2)\) |
| \(\log_2(1+e)\) at maximum factor count \(O(\sqrt{N/h})\) | \(\Theta(\sqrt{Nh})\) |

These last three bounds also hold for uniform codes of size \(N\)
with arbitrary labelling and equal fibres. All limits here concern
families of finite constructions. There is no uniform Chebotarev
estimate with growing parameters.

### Upper bounds

An affine determinant of order \(s\) is the Pfaffian with off-diagonal
blocks \(M,M^t\) and zero diagonal blocks, by bipartite matching.
Hence any binary formula with \(a\) multiplication gates suffices
at order \(\max(2,a+1)\). Indeed add path sums by parallel composition
and multiply by series composition. Negation adds a direct edge of
weight one. There are \(a+2\) vertices. For the weighted adjacency
\(D\) in topological order the source-sink entry of \((1+D)^{-1}\)
is the path sum. Deleting the sink row and source column gives that
cofactor, with parallel labels added in the field. This is the
construction of [Corollary 7.5](../../unpublished/universal-binary-codes/main.tex)
following Valiant. The affine input law gives the fibre formula.
An order \(s\) bit has Boolean degree at most \(s\), so a conjunction
of \(h\ge2\) inputs needs exactly \(2h+2\) factors in this model,
using the diagonal determinant. Uniform supports have power-of-two
size by equal fibres, and any such size works by a bijection.

For the unrestricted-order selection bound use a full binary
decision tree with branch weights \(x_i,1+x_i\) at level \(i\).
Join the leaves to one sink by unit edges. Deleting the unwanted
leaves in both copies of the cofactor construction retains precisely
the desired indicator. A single alternating matrix of size \(O(N)\)
with \(O(N^2)\) prescribed entries handles all truth tables, at
zero offsets. Small orders can use a common extra unit pair.

For the better factor bound use the Boolean determinant construction
proved in [Theorem 7.6](../../unpublished/universal-binary-codes/main.tex).
To recall the saving, split the inputs into \(y,v,z\) of lengths
\(a,b,t\) with \(t=\lfloor\log_2 h\rfloor-2\) for \(h\ge4\)
and \(a,b\) balanced. Put \(w_i=y_i+M_i(z)\) for the list of
\(l=2^t-1-t\le h/4\) nonlinear squarefree monomials, and \(w_i=y_i\)
otherwise. After this involution any truth table is
\(\sum_{S,T} w_S L_{ST}(y,v,z)v_T\) with affine \(L_{ST}\).
Replace a nonlinear \(z\)-monomial by \(y_i+w_i\) and use idempotence.
Grow the subset tree for \(w\) by adding the largest element last,
expanding each shifted edge into a direct edge and a parallel
monomial path. Only \(2^l-1\) edges need expansion. Join to the
reversed subset tree for \(v\) using the \(L_{ST}\). The cofactor
order is at most \(2^a+2^b+t2^l=O(\sqrt{N/h})\). This use of
Boolean reduction differs from the formal polynomial spanning
hypothesis in [Boralevi et al., Proposition 5.2](https://arxiv.org/pdf/1607.04873#page=10).

For either a fixed or a growing order, every affine labelling of a
\(2s\)-clique is available from a common pool. Assign each of the
\(h+1\) coefficient bits of each edge to one endpoint, splitting
evenly. For an odd remainder orient the remaining copies cyclically
on \(2s\) positions, balancing indegrees to within one (orient the
antipodal matching arbitrarily). Each position stores at most
\(b=\lceil(2s-1)(h+1)/2\rceil\) bits. Make one vertex per possible
string there. Prescribe each cross edge by assembling its affine
label from the endpoints, with external free inputs. Choosing one
vertex per position now gives any desired matrix. This costs
at most \(\binom{2s}2 2^{2b}\) equations, proving both claimed
upper bounds involving order. All choices of supports are made
before varying \(q\).

### Counting distinct readings

At fixed \(s\), put \(m=\binom{2s}2\). Use \(m\) input bits as
the individual matrix entries and add an arbitrary linear form
of the other \(h-m\) bits to each. This gives \(2^{m(h-m)}\)
distinct functions for \(h\ge m\). In fact with the other inputs
fixed, the coefficient of a matching on the complement of an edge
in degree \(s-1\) recovers the shift on that edge. Choose all these
functions as columns.

In any realization take the matrix of the \(e\) selector and
\(h\) input equations on the pairing variables alone. Choose one
set of at most \(e+h\) pivot edges. For any one of these nonzero
outputs choose an admitted point giving one. Hold its row bits
and input fixed. All nonpivot edges remain free, since the system
is consistent and its coefficient matrix is unchanged. Set these
edges to cancel their offsets in this particular output. The bit
must still be one. Thus its support contains a perfect matching of
pivot edges. The chosen values may differ for different outputs,
but the pivot **set** is common. Consequently
\[
           2^{m(h-m)}\le \binom{e+h}{s},
\]
since a matching determines its vertex set. This proves the
fixed-order lower bound, including \(s=2\). The specialization
to an output value here is only a proof about a putative realization.
It is never part of a selector.

### Lower bounds allowing arbitrary labelling

Request the code with one column for every truth table on \(N\)
words. A uniform realization, even with extra free bits, has a
section of the following weaker kind. Map \(h\) bits affinely into
the admitted space using a uniform origin and independent uniform
directions. Two distinct arguments give independent uniform points.
The expected number of colliding word pairs is \(\binom N2/N\),
so some map hits at least \(N/2\) distinct words. All patterns on
representatives occur as columns. If the maximum order is \(s\),
the entries on this map are affine and padding gives
\[
             (h+1)\binom{2s}2\ge N/2.
\]
This is the collision argument of Theorem 7.6 with alternating entries.

For the other bounds take the \(h\) columns giving an address of
each word. At a point giving address zero, for each address matrix
fix one nonzero kernel vector. Requiring it to remain in the kernel
costs at most \(2s-1\) equations per matrix by affinity. Freeze
the row at this point for the proof, and work in **all** pairing
variables. We have an affine space of codimension at most
\[
                    D=e+h(2s-1).
\]
Throughout it the word is fixed, so at least \(2^{N-1}\) distinct
supports give nonsingular matrices everywhere. Again, these are
consequences within a proof, never extra selection tests. The
pivot-edge argument gives at most \(\sum_{j=0}^s\binom Dj\)
such supports. Thus \(N-1\le s\log_2(D+1)\), proving the
logarithmic cost lower bound at small order.

A stronger count is needed when \(s\) is unrestricted. In this
argument take \(s\) to be the maximum order among the **nonconstant**
columns. Address columns are nonconstant, and discarding the
constant one still leaves \(2^{N-1}-1\) supports. To control \(s\)
choose the word fixed above to have a one in a maximum-order
nonconstant column, complementing the address labels as necessary
by choosing the bijection with zero at that word.

**Lemma (Counting nonsingular restrictions).** On an affine space
of alternating entries of codimension at most \(D\), the number of
distinct supports on which a principal submatrix plus a fixed
alternating offset is always nonsingular is at most
\(2^{O(\sqrt D)}\). The offsets may depend on the support. Each
such support has size at most \(\sqrt{8D}\).

Let \(W\) be the space of linear equations (annihilator of the
direction space). For a vertex set \(J\), let \(W_J\) consist of
the equations supported on edges inside \(J\). For any qualifying
support \(I\) with \(k=|I\setminus J|\),
\[
                \dim W_{J\cup I}-\dim W_J\ge k^2/8.           \tag{4}
\]
Indeed the projection to \(I\) has exactly the equations \(W_I\)
with their constants. Start at one admissible nonsingular matrix,
including its offset. Regard its inverse as a symplectic form on
the covectors. Among the \(k\) new coordinate covectors choose
an isotropic subspace of dimension \(l=\lceil k/2\rceil\) in
their span, using symplectic pairs and the radical. Complete a
basis of that subspace to a symplectic basis with its partners
and the remaining pairs. In these coordinates vary just the
\(l\)-by-\(l\) block between the chosen covectors and their
partners, together with its transpose. These variations are sums
of wedges with a new covector and leave all edges inside \(J\)
unchanged. In this basis the original form also has standard
symplectic matrix, since that matrix is its own inverse. Thus an
allowed variation \(T\) must have \(1+T\) invertible.

Here the space of allowed \(T\) has dimension at most \(\binom l2\)
by the trivial-spectrum bound over arbitrary fields
([de Seguins Pazzis, Theorem 1](https://arxiv.org/pdf/1102.2493#page=3)).
For completeness, over the binary field choose a nonzero \(x\)
such that no rank-one operator in the space has image the line
on \(x\). Otherwise choose \(x f_x\) for each nonzero \(x\).
Then \(f_x(x)=0\), and \(f_x(y)=f_y(x)=1\) is impossible since
the sum fixes \(x+y\). But the \((2^l-1)2^{l-1}\) directed
incidences exceed the number of unordered pairs. Now evaluation
at \(x\) has rank at most \(l-1\). Its kernel injects on the
quotient by \(x\) by the choice of \(x\), and still has no
eigenvalue one there (lift a fixed coset by adjusting by \(x\)).
Induction from dimension zero proves the bound. So restriction
of \(W_I\) to these variations has rank at least \(l(l+1)/2\).
It kills \(W_I\cap W_J\), proving (4).

Greedily take a qualifying support adding the most new vertices
to the union \(J\) so far, until none adds any. Write \(k_i\)
for those positive increments. They decrease weakly and
\(\sum k_i^2\le8D\) by (4). In particular the first increment
bounds the maximum size. Group added vertices by the dyadic
range \(b\le k_i<2b\). There are at most \(8D/b\) vertices in
this group and any one qualifying support takes at most \(2b\)
of them by greediness at the start of the group. The logarithm
of the number of choices is \(O(b\log_2(2+D/b^2))\) by the
binomial sum bound (or count all subsets when the group has
fewer than \(4b\) vertices). Sum over powers of two up to
\(\sqrt{8D}\). After dividing by \(\sqrt D\) this is bounded
by a constant times \(\sum_{j\ge0}(1+j)2^{-j}\). This proves
the lemma, including the empty support when \(D=0\).

It follows that \(D=\Omega(N^2)\) and \(2s\le\sqrt{8D}\).
Thus \(e\ge D-O(h\sqrt D)=\Omega(N^2)\), as claimed.

### All quadratic encoders at once

Put \(d=1+h+\binom h2\). For all labelled quadratics with
unrestricted order the worst minimum \(e\) is \(\Theta(d^2)\).
Indeed at a fixed input \(2^{d-1}\) distinct columns are one.
Apply the counting lemma at a row giving this input, after fixing
the input with at most \(h\) equations. For the upper bound make
one parallel path with an internal vertex for each monomial,
padding degree zero and one with unit edges to give length two.
Delete the unwanted internal vertices in both copies of the
cofactor. Prescribing the whole alternating matrix costs \(O(d^2)\).

At the optimal order (3), \(\log_2(1+e)=\Theta(h)\).
The pivot-edge count gives \(2^{d-1}\le\binom{e+h}s\) for the full
list padded to common order \(s\) (use a sum through \(s\) if
orders vary). For the upper bound use the bordered matching in the
proof of (3). Make a class per core vertex with a copy per pair
of affine entries to the two final vertices. Give the first final
vertex one copy per possible \(L\) and use one second final vertex.
Prescribe every cross edge by its intended label. There are at most
\(O(h\,2^{2h+2})\) vertices, so even prescribing all edges gives the
claimed logarithmic bound. These two cost statements optimize
separately.

### A finite selection minimum for any fixed list

For given orders and a labelled list, enumerate identifications
of vertices across the disjoint output supports, keeping each
support injective. For each layout enumerate the binary triple
changes in (1), or only zero in the common-matrix version. Take
the union of the supports and retain its row and pair variables.
Adjoin \(h\) fresh independent probes. Enumerate affine subspaces
of these variables and all affine surjections to the input. Check
the desired identities on every point of each candidate space.
The smallest codimension among passing cases is exact. For uniform unlabelled codes instead test equality of
the fibre counts and use no fresh probes.

To see completeness, project any realization to the retained
variables. Projection is uniform on the affine image. For labelled
inputs keep also the independent components of the input on the
kernel of this projection, at most \(h\) linear functionals of
the omitted coordinates. Extend them to independent linear
coordinates there. Projection to these and the retained variables
cannot increase codimension, and the input descends to it.
Unused fresh probes can stay free. Conversely the lemma on changes
realizes every enumerated tensor and free probes are available on
additional vertices. This is a finite optimization, with no
efficiency assertion. Even if minimizing selection alone for a
fixed nonempty labelled list, an initial upper bound on \(e\)
bounds the sizes of nonzero supports by the counting lemma with
\(D=e+h\), on a fixed input and row giving one.
An identically zero column on \(n\) vertices requires
\(e\ge n-1\). Fix the row and project to those entries. Echelonize
a basis of directions with leading edges of greatest weight, taking
edge weights \(2^i+2^j\) for numbered vertices. If fewer than
\(n-1\) edges fail to lead, a uniform perfect matching misses all
those exceptional edges with positive probability, by expectation.
Vary along the directions leading on that matching. In the Pfaffian
the product of all \(n/2\) parameters occurs once. Any alternative
using a lower edge would decrease total weight, whereas every
perfect matching has the same weight. Multilinear reduction cannot
alter this full degree coefficient. This contradicts identical zero.

## If affine equations may use all lower probes

An affine equation in arbitrary **raw** lower bits need not cut out
an affine space of independent entries. With zero changes and
\(z_t=1\), on a triple outside \(t\),
\[
             b_2(\{i,j,k\})=z_iP_{jk}+z_jP_{ik}+z_kP_{ij}.    \tag{5}
\]
If the row vanishes there, both sides vanish. Otherwise its kernel
plane has basis wedge obtained by contracting \(i\wedge j\wedge k\)
with \(z\). Replacing all vertices by their corrected classes leaves
this wedge unchanged. Inserting the pivot and any missing vertices
preserves the form on this plane by the lemma. This proves (5).

With **all** raw first and second probes available, six factors
suffice for *every* Boolean map. Use private triples for
intermediate AND gates. Set \(z_i=L,\ z_j=z_k=0,\ P_{jk}=M\),
where \(L,M\) are affine combinations of input probes and earlier
gate probes. The gate value is the left side of (5). Each step costs
four fresh independent bits conditionally on all previous data.
The equations themselves are affine in the raw first and second
bits. They need no multiplication by the selector.

For each output leave the final operation to a four-space. For
example write a nonlinear polynomial as the XOR of its monomials,
leaving one nonlinear monomial as a product of two proper factors.
Compute the factors and the remaining nonlinear monomials by
private gates. The final expression is \(LM+R\) with \(R\) affine
in available probes. In a fresh four-space set the three opposite
pairs to \((L,M),(1,R),(0,*)\). For affine outputs use
\((1,R),(0,*),(0,*)\). This costs five or four more bits
respectively. Across \(g\) private gates, \(a\) affine outputs
and \(b\) nonlinear outputs, this construction has exact density
\(2^{-1-4g-4a-5b}\) by successive counting. The inputs remain
uniform. No output is used in the equations.

Here six is the optimal **universal** maximum with one common
output layer and selection strictly below it. A first-layer
affine selection gives an affine image. With only first bits
and congruences for selection a second bit has frequency at most
one half by the row law, excluding even the OR of two uniform
inputs. Some individual nonlinear expressions already occur in
(5) if inputs can combine row and pairing bits.

### Optimal worst selection cost with raw first and second probes

**Theorem (Fixed order with raw probes).** Retain the pivot, (1),
and a fixed \(s\ge2\). Allow one system of affine equations on
arbitrary raw first and second bits from the pool. Measure additional
cost by \(-\log_2\) of the admitted fraction after the pivot. For
all output lengths together the worst minimum costs are
\[
  \Theta_s(2^{d/s}),\qquad
  d=\begin{cases}
  1+h+\binom h2 &\text{all labelled quadratic maps},\\
  2^h &\text{all Boolean maps or all uniform codes of size }2^h.
  \end{cases}                                                \tag{6}
\]
The labelled inputs here are the \(h\) free input probes, or affine
in the independent pivot coordinates, uniform on selection. For
the uniform-code lower bound there is no input requirement.

Indeed use a shared basis of the \(d\) squarefree monomials.
Compute each nonlinear one by a private gate as above from a
previous monomial and one variable, at cost at most \(4d\) bits.
The output columns are specified by their coefficient vectors.
Partition those \(d\) positions among \(2s\) classes as evenly as
possible. Make a vertex per possible substring in each class.
Use the first class as a centre. Between any two other classes put
ones. On each edge from the centre to a different class prescribe
the sum specified by the substring at that other endpoint. Add
the centre's own sum only on edges to class two. These are affine
equations in the raw probes. Select one vertex per class according
to each coordinate's coefficients. Expansion at the centre sums
exactly the intended terms, since a complete even graph has an odd
number of perfect matchings. The cost beyond the gates is at most
\(\binom{2s}2 2^{2\lceil d/(2s)\rceil}\). All gate and output
vertices are separate, and all equations solve for fresh independent
bits in order. The selected family may be fixed before choosing
the list of outputs. For codes use the truth tables of a bijection.

Conversely ask for all \(2^d\) columns. Freeze any row with nonempty
selection. On that row all raw probes are affine in the independent
pairing entries by the row lemma, or directly by (1) and contraction
on triples with their fixed offsets. Indeed the restriction to any
triple's surviving plane is obtained from the full old pairing by
subtracting the changes on adjoining all missing vertices. A
higher-nullity second probe is zero. Thus selection on this row
has some codimension \(E\). In the labelled case fix the input
of one point with at most \(h\) further equations. For unlabelled
codes use the address argument choosing address zero at its word,
at cost at most \(h(2s-1)\). Exactly half the columns are one at
this word, since the functions include constants and are closed
under complementation. The pivot-edge argument gives
\[
                \binom{E+h(2s-1)}s\ge 2^{d-1}.
\]
Thus every nonempty row costs \(\Omega_s(2^{d/s})\) bits.
Averaging its admitted fraction, with empty rows contributing
zero, proves (6). In particular all quadratics together at six
factors cost \(\Theta(2^{(1+h+\binom h2)/2})\) in this model,
where the third layer alone with affine entries cannot even
represent the list for \(h\ge6\).

For labelled quadratics, (6)'s two bounds before taking asymptotics
also give \(\log_2(1+\text{cost})=d/s+O(\log h)\) at the order in
(3), since then \(s\) grows linearly with \(h\). At unrestricted
order the same \(\Theta(d^2)\) argument as for affine entries
works on each nonempty row, fixing the word by its affine input.

With order unrestricted, the same freezing argument and (4)
give worst cost \(\Theta(N^2)\) for Boolean maps and uniform
codes, using the tree for the upper bound. For the lower bound,
let \(s\) now be the maximum order among the balanced columns.
A column attaining this maximum is one on half the selected mass.
On every row meeting this half, choose such a word as the zero
address. All address columns are balanced, so the address equations
cost at most \(h(2s-1)\) on that row. The counting lemma gives
\(E+h(2s-1)=\Omega(N^2)\) and \(2s\le\sqrt{8(E+h(2s-1))}\),
even if other columns have larger orders. Thus \(E=\Omega(N^2)\)
on all these rows. Their total admitted mass bounds half the
selection density from above.

### Excluding four factors for Nordstrom–Robinson

Even the unlabelled code cannot use four factors with first and
second readings on a single affine row selection. We allow any
pool in the original prime classes and keep global divisibility.
First readings are linear in the row. A fair second reading of at
most four factors requires an edgeless old triple, detected on every
positive-mass selected row cell. Otherwise the frequency is strictly
below one half. Repeated triples are impossible since distinct code
coordinates agree on exactly half the words, as checked below.

Call a vertex active if its row bit is one on some positive-mass
selected cell. For every triple and every active vertex in it, its
opposite edge must occur in at least six triples. Indeed on a
cell detecting that vertex, vary the common alternating form by
the elementary dual wedge on the opposite edge. The row lemma
realizes both choices, refining residues as needed. The change
flips this coordinate by the contraction formula and can affect
only triples through that edge. The first readings stay fixed.
Apply minimum distance six.

No triple contains two active vertices. Otherwise fix its third
vertex and consider the graph of pairs of active vertices completing
this vertex to a reading. At a nonisolated endpoint, the edge formed
by that endpoint and the fixed vertex is opposite an active vertex.
On a cell detecting this opposite vertex, at least six triples
**change**, each with an active third vertex. Thus every nonisolated
endpoint has degree at least six. This requires at least 21 triples.
So each triple has exactly one active vertex, whose row bit must
be one throughout selection.

For a fixed opposite pair \(i,j\) of inactive vertices, all these
readings agree up to fixed complements, even across row cells.
Indeed compare insertion of the signed prime \(-q\) on the
classes \(i,j\) into base twists \(ij\) and \(ijk\) for the active
third vertex \(k\). The sum-pairing calculation used for (1) gives
the same change. At \(k,q\) both inputs vanish locally. At \(i,j\)
the character of \(-q\) either splits or gives the unramified
quadratic extension over which the extra unit \(k\) is square.
At 431 it splits, at two it is unramified and all twists have
good reduction (if nonsplit, the unramified twist by \(k\)
also becomes trivial there). The extra positive unit is square
at infinity and all remaining conditions are unramified.
Hence the difference from the pairing on \(i,j\) after inserting
\(q\) alone is constant. This contradicts the required sixfold
multiplicity. With no second readings the affine row image cannot
be this code. Only this last step needs one affine row space.
Arbitrary unions of rows could simply select a first-layer word.

The optimal selection bounds above concern the single affine
space of independent probes. The triangular gate count gives an attained
cost for individual lists. Arbitrary raw-probe equations can have unequal
fibre sizes, and their number alone need not give a density.
The numerical maximum density for Nordstrom–Robinson across
all layouts remains open here, even in the main model.

## Finite checks

Run `python3 research/combinatorics/replay/one_prime_pfaffians.py`
from the repository root without optimization. This deterministic
standard-library check was run with CPython 3.12.3. It reduces
the alternating matrices by binary row elimination and compares
the resulting 8,192 bits (256 inputs, both stars, 16 coordinates)
with direct modular-four multiplication and the Gray table. It
finds 512 distinct arrays of affine dimension nine on the 31
entries. Flipping entry 15 changes just the intended coordinate
in all 512 arrays. The 256 words have rank 11, minimum distance six,
weight counts 1, 112, 30, 112, 1 at weights 0, 6, 8, 10, 16,
balanced columns and 120 balanced pair differences. Thus this
support containing zero is not affine.

It also checks the bordered formula by elimination for 32, 512
and 8,192 matrices at orders two through four, (1) on 16 rows
and 30 unit changes for a four-space, and (5) on all 64 rows
and forms of a triple. These are internal checks of the finite
binary model. They do not find prime witnesses, check the
ordinary comparison, or establish the unbounded assertions.
