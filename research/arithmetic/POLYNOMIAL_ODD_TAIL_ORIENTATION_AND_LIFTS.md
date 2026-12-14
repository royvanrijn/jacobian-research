# Equal degrees and finite group labels for odd polynomial tails

Consider a minimal polynomial factorization with one distinguished
permutation \(g\) of **strict** type
\(\lambda=(\ell_1<\cdots<\ell_k)\), including fixed points.
Every other factor is nonidentity and has only odd cycles. List all
their nontrivial cycles as \(u_i\) of lengths \(q_i\), initially
allowing several cycles at the same branch. Then
\[
 N=\sum_j\ell_j,\qquad k=1+\sum_i(q_i-1).
\]
Assume at least one such cycle. In particular \(k\ge3\) is odd.
The product in order is \(P_N=(0\,1\,\ldots\,N-1)\), with composition
right to left. Absolute classes divide out simultaneous relabeling
by powers of \(P_N\). We allow all prescribed placements under full
braids. The distinguished type occurs once since \(N\ge k(k+1)/2\)
gives \(2(N-k)>N-1\).

A determinant gives two equally large invariant sets even with grouped
cycles. For a single cycle at each of \(s\ge2\) other branches, these
are exactly the two components. Put \(D=\gcd_j\ell_j\). The components
have different intrinsic branch classes if all \(\ell_j/D\) are odd.
Otherwise their intrinsic classes coincide and a double cover of their
actual group separates them.

## Inputs and comparison

* [H1](POLYNOMIAL_PASSPORT_COMPONENTS.md) gives the incidence tree.
  [F1–F3](POLYNOMIAL_SINGLE_CYCLE_TAIL_COMPONENTS.md) give the component
  count and group for single cycles. F2 uses Chen, Gendron, Prado and
  Tahar, [Theorem 1.7 and Section 8.4](sources/chen-gendron-prado-tahar-isoresidual-curves-2026.pdf),
  on labeled differentials with nonresonant residues. In our split
  case there are at least two even-order zeros and \(k+1\ge6\)
  simple poles. Grouping cycles imposes a critical-value diagonal
  outside that application. The ordered total uses
  [Jones and Zvonkin, Section 1.3](sources/jones-zvonkin-braid-cacti-2002.pdf)
  with the [index convention of K1](POLYNOMIAL_STABLE_HERMITE_CONNECTIVITY.md).
* Caracciolo, Masbaum, Sokal and Sportiello,
  [arXiv:0812.3593v1, p. 3, equation (10)](https://arxiv.org/pdf/0812.3593v1),
  describe the exterior sign of oriented hypertrees, including
  commutation for odd edge sizes. We prove the sign calculation
  and its behavior under polynomial braids directly.
* For the central extensions use [D1 and D7](POLYNOMIAL_INTRINSIC_CLASSES_AND_LIFTING.md),
  the [Schur presentation, Theorem 2.2](sources/akita-kawasaki-satoh-schur-covers-2024.pdf)
  and the [reduction convention, Section 4B](sources/roberts-venkatesh-hurwitz-monodromy-2015.pdf).
  We require equivariance for classes in the generated group,
  including the product at infinity. We use no stable braid theorem.

## Theorem F4. The two orientations have equal size

Label the cycles of \(g\) by increasing length. For a sheet \(x\)
write \(b(x)\) for its label. In the sum-zero lattice on these
\(k\) labels orient a cycle \(u=(x_0,\ldots,x_{q-1})\) by the columns
\[
 e_{b(x_0)}-e_{b(x_1)},\quad\ldots,\quad
 e_{b(x_{q-2})}-e_{b(x_{q-1})}.
\]
Concatenate over the \(u_i\), delete row \(k\), and take the
determinant \(\epsilon\). This gives a braid invariant with values
\(\pm1\). On each fixed ordered passport each sign has exactly
half the literal tuples and half the absolute classes.

**Proof.** Contract the cycles of \(g\) in H1. The bipartite graph
on labels and \(u_i\) is a tree, also when a sheet meets several
cycles. Each \(u_i\) meets distinct labels and any two lists share
at most one. Replacing each cycle vertex by a path on its neighbors
gives a tree on \(k\) labels. Its reduced incidence determinant is
a unit by removing leaves. The wedge of a path's columns is
alternating in its list of labels, by changing to the differences
from its first vertex, or by adjoining a row of ones to the vertex
coordinates in affine volume. In particular cyclic shifts of an
odd list preserve it. Each list contributes even degree, so the
lists may be reordered.

Apply \(Q(X,Y)=(Y,Y^{-1}XY)\). If \(Y=g\), moving \(X\)'s sheets
within \(g\)-cycles preserves every label. If neither is \(g\),
the change in each column of \(X\) is in the span of the columns
of \(Y\), since a point and its \(Y^{-1}\)-image lie in the same
cycle of \(Y\). The latter columns remain present. If \(X=g\),
simultaneously relabel the result by \(Y\). This restores \(g\)
and \(Y\), and conjugates all other factors by \(Y\). The same
column argument applies. The sign is unchanged by any simultaneous
relabeling, so this also proves the fixed-product assertion.

For balance work up to simultaneous sheet relabeling, allowing the
product to be any full cycle. Choose the lexicographically first
sorted label set of a tail cycle. These sets are distinct. Start
the cycle at its smallest label and interchange the next two
entries in the list. This involution respects relabeling, leaves
the support and all other cycles unchanged and reverses the sign.
The new product is again a full cycle. Indeed each cycle can
be expanded into a path of transpositions on its sheets. Together
these form a tree, hence each transposition merges two previously
separate components in any order. Normalizing the product back
to \(P_N\) gives a well-defined absolute class.

A common centralizer preserves every \(g\)-cycle by length and
each tail cycle by its label set. Every shared attachment is then
fixed, and each \(g\)-cycle has an attachment. Thus the deck group
is trivial. Each absolute class gives \(N\) literal tuples.
This proves both equalities. \(\square\)

## Corollary F5. Separate component degrees

Now assume there are \(s\ge2\) other branches, with one cycle
of length \(q_i\) at each. Write
\[
 L_0=(s+1)!/\prod_q(\#\{i:q_i=q\})!.
\]
Each of the two full components has literal and absolute sizes
\[
 \frac{L_0 N^s(k-1)!}{2},\qquad
 \frac{L_0 N^{s-1}(k-1)!}{2},
\]
respectively. At a fixed placement divide both by \(L_0\).
Indeed the class count in F1–F3, equation (10), gives the total,
F4 gives equal halves, and F2 gives exactly two components.
Consequently this sign and the geometric parity give the same
partition up to choice of names. For the two tripods at lengths
\(1,2,3,4,5\) this gives \(8100\) literal tuples per component.

For grouped odd cycles F4 still gives two nonempty invariant sets
whenever the passport occurs. It gives no upper bound of two on
the number of components there.

## Theorem F6. Intrinsic classes via one return permutation

Keep the hypotheses of F5. Write \(n=N/D,\ d_j=\ell_j/D\), so
\(n\ge15\). Identify \(B_i=\{i+Dx:0\le x<n\}\) with \(n\) letters
for \(0\le i<D\), and put \(K=A_n^D\).
By F3 the actual group is \(G=K\langle P_N\rangle\), each tail
belongs to one block and \(g\in KP_N\). Each \(x\in KP_N\)
maps block \(i\) to \(i+1\bmod D\) via a permutation \(x_i\).
Its return at zero is
\[
             r(x)=x_{D-1}\cdots x_0 .
\]
Two such elements are \(G\)-conjugate exactly when their returns
are \(A_n\)-conjugate. The two components have different intrinsic
classes of \(g\) exactly when all \(d_j\) are odd. In the other
case the two components have identical intrinsic data.

**Proof.** The transitions have fixed signs in this coset, even
except possibly for the last, since \(P_N\) has identity
transitions and a final \(P_n\). Conjugating \(x\) by an element
of \(G\) can be done by an element of \(K\), since \(x\) generates
\(G/K\) modulo \(K\). For \(y=bxb^{-1}\), \(b\in K\), we have
\(y_i=b_{i+1}x_i b_i^{-1}\). Conversely, given an even conjugator
\(b_0\) of the returns, set \(b_{i+1}=y_i b_i x_i^{-1}\).
All are even and the last equation closes. This proves the criterion,
including \(D=1\).

The cycles of \(r(g)\) have lengths \(d_j\). With distinct lengths
the symmetric centralizer consists of independent powers of these
cycles. It contains an odd element exactly when some \(d_j\) is
even. Thus there is one alternating conjugacy orbit in that case,
two otherwise. Each tail type is a single intrinsic class, since
\(n-q_i\ge2\) gives an odd centralizer on that block and \(P_N\)
moves blocks transitively. Infinity is fixed.

To check realization, place \(g\) first. Let \(T_i\) be the product
in order of the tails supported in \(B_i\), read inside the block.
The product condition is equivalent to
\[
      g_i=(P_N)_i T_i^{-1},\qquad
      r(g) T_0 T_1\cdots T_{D-1}=P_n.                       \tag{1}
\]
Indeed the second equation follows by multiplying the specified
transitions. Conversely for any allocation to blocks and a
degree-\(n\) tuple in the resulting block order, the first equation
recovers a unique \(g\) with the required return and cycle lengths.

When every \(d_j\) is odd, put all tails in block zero. Choose
a permutation \(h\) of type \((d_j)\), one marked point in each
cycle, and one central marked point. Use it in every tail,
partitioning the other \(k-1\) marked points among their remaining
slots. This tree gives a full product \(hT_0\). Interchange two
consecutive noncentral slots of one tail. In the product cycle
this exchanges the two consecutive runs through the corresponding
leaf cycles of \(h\). Indeed \(T_0\) is one cycle on the marks
with each tail's noncentral list consecutive, and after a jump
to the next mark the product traverses its \(h\)-cycle from its
successor through that mark. Reading from the central mark, the
two runs have odd lengths, so the permutation matching the two
product lists is odd. Normalization to \(P_n\) therefore gives
two opposite \(A_n\)-classes of \(h\), independent of rotations
since \(n\) is odd. Equation (1) realizes both upstairs.
Intrinsic classes are braid invariant, so F5 proves the assertion.
\(\square\)

## Theorem F7. A reduced double cover when the classes agree

Suppose some \(d_j\) is even. The two components in F5 are
separated by a reduced quadratic lifting invariant in \(G\).
This works in both parities of \(n\) and for every \(D\).

**An oriented section on one block.** Use the double cover
\(\widetilde S_n\) realized by products of unit differences
\((e_a-e_b)/\sqrt2\) in the real Clifford algebra of D7.
For a permutation \(h\) with strictly increasing cycle lengths
\(d_1,\ldots,d_k\), a lift is obtained by expanding each cycle
into the successive transpositions along its list. Its top
exterior part \(W\) has degree \(m=n-k\) and is nonzero,
the wedge of those roots. Indeed the word has length \(m\),
contractions lower degree, and the paths are trees within
the separate cycles. Choose the sign of this lift by requiring
\[
          W\wedge e_{a_1}\wedge\cdots\wedge e_{a_k}>0          \tag{2}
\]
in the standard volume orientation, with one sheet \(a_j\) from
each cycle in order. Changing a representative adds a vector
in the span already wedged. The two lifts are opposite, so (2)
determines a section. Use it also on full cycles with \(k=1\).
It is equivariant under \(A_n\). Indeed conjugation by a lift of
a transposition acts on vectors by the negative of that reflection,
so conjugation above an even permutation acts by that permutation
and preserves the volume. This suffices even for odd \(h\).

For a tail take its successive-root lift in cycle order.
Rotating the list preserves the top wedge because the cycle is
odd in length. Since the lifts differ only by sign this choice is
unambiguous. It is equivariant under \(S_n\), since the extra minus
on vectors for an odd conjugator occurs an even number of times.

For \(h t_1\cdots t_s=P_n\), with single-cycle tails, the product
of the chosen lifts is \(\epsilon\) times the chosen lift of \(P_n\).
To see this take top exterior degree \(n-1\) and append one
representative of the last \(h\)-cycle. The first \(n-k\)
columns are the oriented part of \(h\). Modulo their span
each tail root is a positive multiple of precisely the label
difference in F4. The last column maps to the last label.
Relative to (2) the sign is therefore the reduced determinant
of F4. The two products above \(P_n\) can differ only by sign.

**Passing to all blocks.** Form the extension of \(S_n^D\rtimes C_D\)
by taking
\[
  \left((\widetilde S_n)^D /
       \{(z_i)\in\{\pm1\}^D:\prod z_i=1\}\right)\rtimes C_D ,
\]
where the top cyclic group shifts the coordinates. Restrict over
\(G\). The kernel is one central sign. It lies in the derived
group, since in one alternating block the commuting permutations
\((12)(34),(13)(24)\) have lifts with commutator \(-1\).
Conjugating the two disjoint roots of the first by the second
interchanges them, and they anticommute. This proves stemness.

Over \(x\in KP_N\) take transition lifts with product in return
order equal to the chosen lift of \(r(x)\). This fixes a unique
lift modulo the displayed central subgroup, since changing an
odd number of signs changes the return sign. Under conjugation by
lifts of \(K\) the intervening factors cancel and the return is
conjugated above \(b_0\in A_n\). Thus (2) gives equivariance.
For every \(x\) in the coset a conjugator in \(G\) is a product of
an element of \(K\) and a power of \(x\). The latter fixes either
lift of \(x\), proving full equivariance. Use the same rule for
\(P_N\) and invert its lift at infinity. Tail lifts are supported
in their single blocks and equivariant under block permutations
and internal conjugations. Consequently all relevant centralizer
commutators vanish and D1 gives a reduced lift invariant.

Finally choose all tails in block zero as in (1). The lifted
return of the total product is exactly the chosen lift of
\(r(g)\) times the tail lifts in order. Its comparison with the
lift of \(P_n\) takes both signs by F4 in degree \(n\).
The central kernel sign is precisely the return sign, so these
are also opposite lifting values upstairs. F5 gives exactly two
components, and F6 shows their intrinsic classes agree. Thus this
lift and F4 distinguish the same partition up to naming the signs.
No computation of the entire reduced multiplier is needed.
\(\square\)

## From the period classification to all polynomial passports

For grouped cycles F4 supplies a necessary component label on the
[period diagonals of G1–G2](POLYNOMIAL_PERIOD_DIAGONALS_AND_POWER_PHASES.md).
Here is a separate **conditional** implication for arbitrary profiles,
without strictness or oddness. Suppose one classifies all those
labeled cell graphs, their finite quotients including change of a
repeated distinguished branch, with the exact total per full
component and its actual group, block, deck and lifting data.
Then the full polynomial component problem, including the forgotten
or retained branch labels, follows.

Indeed for at least three finite values, G1–G2 give the component
set before forgetting labels. Forget internal pole and zero labels
as specified in G1. Keep finite branch markings, including the
choice of distinguished branch, until the corresponding finite
action is computed. In particular switching distinguished values
uses translation and a new root fiber. A single chart does not
supply this operation. With all branch markings and an ordered
list of types this gives pure absolute orbits by the polynomial
braid correspondence. The full twist is pure and supplies every
fixed-product relabeling, so pure literal orbits have the same
indexing. Equivalently, on the full orbit the normal pure braid
subgroup has a transitive set of orbits under the strand permutation
group. These orbits all have equal size, since a braid maps one
bijectively to the next. Count them using the labeled components
across the different placements and divide the full total by
that number. For partial markings sum over the allowed subgroup
orbits on this set. Group and deck are unchanged by braid moves,
and intrinsic and prescribed lifting data are transported with
the branch classes. One and two finite values are elementary
or covered by [H4](POLYNOMIAL_PASSPORT_COMPONENTS.md). With one,
the only factor is the prescribed full cycle and the group is
cyclic. This direction requires the full cell classification
and its data. The existence of a finite reduction alone leaves
the general question open.
