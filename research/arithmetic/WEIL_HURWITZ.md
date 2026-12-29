# The nineteen-point reflection covers and divisibility at seven

The spare branch parameter can be removed. Both kinds of collision of
distinct reflections give a full sixteen-dimensional period image. On
both families the sharp correspondence loss is still \(7^8\). In fact
these two families and the doubled family exhaust the **full Hurwitz
components** that can dominate with the group and representation of
[W9](WEIL_TRANSFER.md). A divisor inside the twenty-point family is a
different possibility. We give a test for a drop there.

Work over \(\mathbb C\), with the faithful action of \(G\) on
\(K^6\), \(K=\mathbb Q(\omega)\), and reflection numbers of W9.
Take regular connected covers with this group, using the multiplicity
space of this representation or its dual. A full component allows
the distinct branch points to vary freely. We allow reorderings and
finite markings. We use \(R=\mathbb Z_7,\ F=\mathbb Q_7\) and the
convention on Hodge tensors in [W13](WEIL_DESCENT.md). The results
below are internal, with exact finite checks and no independent review.

[Severn, Theorem 1.1 and Proposition 2.1](https://hexagonmath.org/pdf/2610.00386v1)
separate the supplier condition and full period rank, and give the
defect count. [Severn, Theorem A, §§7–9 and Appendix A](https://hexagonmath.org/pdf/2610.00387v2)
give rational algebraicity for split eightfolds, using twenty
reflections. We use those roots and change the tree of twists.
[Reflection-type cover sources, Theorem A(iii)](https://rstation.ai/problems/hodge_conjecture/papers/75)
includes nineteen points as a numerical possibility for \(G_{34}\)
under its primitive reflection hypothesis. It allows a hypersurface
image as well. These comparisons do not supply a rank certificate
for either collision or an integral descent assertion.

## Which branch types can occur?

**Proposition W23 (Reflection tuples up to braiding).**

Suppose the multiplicity in degree one is eight and there are at
least sixteen moduli of the pointed base. Up to Hurwitz moves,
simultaneous \(G\)-conjugacy and relabelling, the possibilities are

| Branch points | Inertias | Representative |
|---|---|---|
| 20 | Twenty reflections | Doubled tuple of W9 |
| 19 | Eighteen reflections and a rank-two involution | Merge \(s_2,s_5\) |
| 19 | Eighteen reflections and a rank-two element of order three | Merge \(s_2,s_4\) |

Here rank of inertia \(g\) means \(\operatorname{rk}(1-g)\).
To merge \(a,b\), put their doubled pairs next to one another and
replace \(a,a,b,b\) by \(a,ab,b\). Each representative has product
one and generates \(G\), since both single entries are retained.
The merger gives a different smooth covering problem, even though
it can be suggested by a collision in a compactification.

Indeed for base genus \(h\) the rank equals
\(6(2h-2)+\sum_g\operatorname{rk}(1-g)\), summing over the punctures.
This follows by Euler characteristic with invariant stalks as in W9
and zero invariants and coinvariants over \(K\). Thus \(h\ge2\) is
impossible and \(h=1\) gives at most eight marked points and at most
eight parameters. On the sphere the sum is twenty. Each term costs
at least one by faithfulness, while at least nineteen points are
needed. In particular with nineteen points the exceptional entry can
be moved to the end and is the inverse product of the other eighteen.
Those eighteen already generate \(G\).

We give the finite reduction in detail. It suffices to find covering
lists for two lengths of reflection words. We do not assume a
transitivity theorem for complex reflection groups.

### Identifying every reflection

Use the [W18 orbit](WEIL_ROOT_IMAGES.md) of 756 vectors, scaled by
three as in its checker. Modulo the six units these give 126 lines.
They are distinct even as complex lines, by the pairwise Gram test.
The reflection in any one has formula
\(u\mapsto u-t\langle t,u\rangle/9\) for its scaled normal \(t\).
They form a single conjugacy class containing the ten generators.

For completeness every rank-one element is on this list. It is
unitary with determinant \(-1\), since all generator determinants
are \(-1\). Conjugate it to move the first vector \(x\), possible
because the orbit spans. For each of the 755 possible images \(u\)
put \(v=x-u\), \(n=\langle v,v\rangle\). A necessary test is
\(2\langle v,x\rangle=n\). For each survivor check that
\(t-2v\langle v,t\rangle/n\) belongs to the orbit for every line
representative \(t\). The [checker](check_weil_hurwitz.py) verifies
by equality in Cauchy–Schwarz that every surviving normal is on an
existing line, with 81 distinct lines moving \(x\).
The table \(t_s(r)=srs\) on the 126 letters is now obtained by
reflecting their normals. The closure of a word is the union of
the orbits of its entries under their generated subgroup, computed
with this table. It has size 126 exactly for generation of \(G\),
since all letters are conjugate and generate.

### A finite reduction by prefixes

[The word checker](check_weil_braids.cpp) retains words representing
all needed classes, possibly with repetitions up to equivalence.
For each state \(v\) and letter \(r\) a transition gives a state
\(a\) for \(vr\) and a permutation \(p\) of the letters induced
by an inner automorphism. This certifies that conjugating \(vr\)
by \(p\) and then braiding gives \(a\). On appending a suffix one
must conjugate that suffix by \(p\) too. A loop at a state has the
same meaning with identical initial and final words. At length
zero start with all 126 conjugations as loops.

To construct the next layer make one vertex for each state with
one letter appended. Join vertices by the following labelled edges.

1. For a loop \(h\) at \(a\), join \(ar\) to \(a\,h(r)\) with label
   \(h\).
2. For two transitions \(vr\to a,\ vs\to b\) with labels \(p,q\),
   join \(a\,p(s)\) to \(b\,q(srs)\) with label \(qp^{-1}\).
   Undo the first reduction, braid \((r,s)\) to \((s,srs)\), and
   perform the second reduction.
3. For generating \(v\), also join the reductions of \(vrr\) and
   \(vss\), with the same label rule, fixing \(r\) at the first
   letter of the alphabet. A doubled pair can be conjugated by
   any entry of \(v\) while leaving \(v\) fixed. Indeed move the
   pair as a block of product one next to the entry, pass the
   entry across it conjugating both letters, and move the block
   back without changing any letters. This realizes every conjugator
   in \(G\).

The labels compose in path order, with inverses on reverse edges,
since braids commute with simultaneous conjugation. A forest stores
the map from each vertex to its component representative. If an edge
\(i\to j\) has label \(m\) and the two maps to representatives have
labels \(u_i,u_j\), the map between representatives is
\(u_j m u_i^{-1}\). At equal representatives this is a loop. Loops
transport by conjugation when components join. Keeping at most
twenty distinct nonidentity loops per representative is sufficient
here. Omitting a loop only omits possible identifications. Thus an
edge never identifies words merely because two invariants agree.

Through length seven use every word. The first seven list sizes
are \(1,3,9,32,90,227,400\). At length seven the checker requires
in **every** component an incoming transition with unchanged closure
size. For that word its last entry belongs to the subgroup of the
first six, since the two closures are nested and have the same size.
Closure size is invariant under the moves. Hence any seven letters
can be put in this form. In a longer word move the redundant letter
to the end by \((r,s)\mapsto(s,srs)\), preserving the other entries.
The remaining prefix still generates the original subgroup. Repeat
within the prefix until six entries suffice. Simultaneous conjugations
in a prefix calculation are applied to the whole word.

Consequently from length eight on we may discard nongenerating
states and skip edges using discarded transitions. Any generating
word has an equivalent word with every prefix of length at least
six generating. Reducing such a prefix and conjugating the suffix
preserves this property for longer prefixes. This proves coverage
by induction even with the discards. The remaining list sizes for
lengths eight through twenty are
\[
  70,\ 75,\ 86,\ 79,\ 90,\ 79,\ 90,\ 79,\ 90,\ 79,\ 90,\ 79,\ 90 .
\]
For each of lengths eighteen and twenty, the counts by rank
\(0,\ldots,6\) of \(1-\prod s\) modulo \((13,\omega-3)\) are
\[
                         (1,0,2,2,13,14,58).
\]
The computation acts on nine times the six coordinate vectors.
A rank over the residue field is a lower bound in characteristic
zero. The rank-zero candidate is exactly the identity. Of the
two rank-two candidates one has square one and trace two, the
other cube one and trace three, checked over the Eisenstein
integers. These traces give exact rank two in both cases (in
order three the nonreal eigenvalues have equal multiplicities).
Thus there is room for at most one class in each row of W23.
The explicit representatives realize them all. For ordered points
the full braid moves can permute labels. Relabelling identifies
the resulting families, and taking a finite cover that fixes labels
retains powers of all stabilizing loops.

## Sixteen directions with nineteen meridians

**Proposition W24 (Dominance and marking).**

All three types have period rank sixteen on a nonempty open set.
The rational Hermitian space is split and the multiplicity lattice
of [W12](WEIL_SYLOW.md) has the WT5 marking locally at seven.

For the last two rows take the following orders of the ten pairs
before doubling and merging. In both cases merge positions 10 and
11 in the expanded word (numbered from one).

| Order of pairs | Merged product | Determinant modulo 13 |
|---|---|---|
| \(8,3,7,10,2,5,6,9,1,4\) | \(s_2s_5\) | \(12\) |
| \(7,5,10,6,2,4,1,9,3,8\) | \(s_2s_4\) | \(5\) |

Write \(a,b\) for the adjacent reflections, \(v_a,v_b\) for their
normalized roots. On parabolic cocycles replace the two values
\(\lambda v_a,\mu v_b\) by
\[
                      \lambda v_a+\mu a v_b .                    \tag{41}
\]
This is the value of the product meridian. The two displayed
directions span \(\operatorname{im}(1-ab)\), since this product
moves the two-plane with no fixed vector there. Their Gram
determinant is 4 or 3, respectively. They are a basis of the
plane lattice at 7 and 13 as well, since these determinants are
units and the two vectors are integral there. The image of
\(1-ab\) is the whole plane lattice at these primes by the same
determinants of \(1-ab\) on the plane. Formula (41) respects the
product relation and sends coboundaries to coboundaries. It
identifies the parabolic modules on the reflection representation
with those in W9 (10). This is a calculation on local systems.
It gives no identification of the two Hodge filtrations or of
the full regular curve cohomologies.

In the expanded numbering use the W9 intervals with \([11,12]\)
deleted and \([9,10]\) replaced by \([9,11]\). For clarity the
resulting list **after** contraction is
\[
\begin{gathered}
 [1,8], [1,17], [2,8], [3,8], [4,8], [5,6], [5,8], [7,8],\\
 [9,10], [9,11], [9,15], [9,16], [9,17], [12,13], [12,15], [14,15].
\end{gathered}
\]
The intervals are disjoint or nested. Every expanded interval
contains both merged slots or neither. Conjugating its enclosed
meridians conjugates their product, so (41) intertwines the squared
twists exactly. At most one doubled pair is cut in the expanded
numbering. In particular the interval \([9,11]\) there has product
\(b\), even in the order-three case. Its diagonal entry on the
complete pair before passing to the quotient is
\(4-|\langle v_a,v_b\rangle|^2\), respectively 4 and 3.

For the reordered normalized Gram matrix \(B\), evaluate the W9
maps (11) from \(\ker B\) to \(K^{10}/\operatorname{im}B\).
The checker acts on ten common-value vectors and four lifts of
kernel vectors by the affine meridian words, and compares with
(11). It flattens each map with left kernel index first, then
right kernel index, using free columns in increasing order for
both kernels. The displayed determinants use the interval order
above. Rank six of \(B\) modulo 13 gives a unit minor, so both
kernel bases lift over the localization. The two nonzero
determinants therefore prove rank sixteen over \(K\).

To recall the geometric step, the images span the four-space
\(I\) of common values and all maps vanish on \(I\). Preservation
of the Hermitian pairing by powers of each twist makes its
logarithm skew-adjoint. Hence all images pair to zero, proving
splitness. Make the sixteen clusters by nested disjoint small
discs and square each scale parameter as in W9. Their loops fix
the marked tuple, since each boundary product has square one.
On the universal cover write the definite Hodge plane as a graph
over \(M/I\), possible by isotropy of \(I\). Its matrix changes
by translations by these sixteen logarithms up to signs. The
wedge of the sixteen single-valued entry differentials integrates
over the product of circles to their nonzero determinant. The
holomorphic period map thus has rank sixteen somewhere. With
nineteen branch points the map is locally invertible there after
normalizing three points and taking markings.

For the pairing use W12 with the same trace metric. The full
monodromy group on coefficients is unchanged, so both coinvariant
groups vanish. All inertia orders are units at seven, making the
boundary coinvariants free by averaging. Relative to absolute
surface cohomology therefore has saturated image with perfect
pairing by the duality argument of W12. The rational Hodge
realization still uses the diagonal map into regular copies.
Both lattices are locally self-dual and rationally split, so the
rational hyperbolic bases integral at seven of W6 give the required
matching. This compares the multiplicity lattice, without dividing
an integral projector by the group order.

## The correspondence obstruction on all three components

**Theorem W25 (Sharp loss for full Hurwitz families).**

For every full Hurwitz component in W23, at a very general point,
[W13 (16) and W14](WEIL_DESCENT.md) hold unchanged. In particular
for every \(m\), either embedding \(X\) and every integral Hodge
functional \(f\) at seven,
\[
                 f(\bigwedge^8 L_X(m))\subseteq 7^8R .            \tag{42}
\]
On the primitive W10 kernel volume, the minimum valuation of
the Weil projection under integral Hodge correspondences is eight,
also when restricted to algebraic correspondences over \(R\).
The same obstruction holds at the very general point of any
algebraic family of these marked covers whose image is dense in
its component. This includes **every** dominating nineteen-point
family in this construction, by the dimension of that component.

### Why the independent actions persist

Use the representatives of W24. The triple \(a,ab,b\) has product
one. The other eight doubled pairs can be reordered as blocks, since
all block products are one. The triple and the doubled pairs for
the other four indices of the core \(1,2,3,4,5,10\) generate \(G\).
In particular neither merger used the pair with index 1 or any of
the four spare pairs \(6,7,8,9\). Push each spare disc around core
meridians as in W15 to conjugate it to \(s_1,s_1\). Together with
the original pair of index 1 this gives ten equal initial entries.
Outside the first two pairs the entries still generate \(G\).

This is exactly what W15 uses. In particular the first nine entries
supply the unimodular eight-coordinate summand \(S(E)\) for *every*
coefficient system, by (18). The second disc can be avoided when
pushing the first around any \(g\in G\). The two differences and
insertions transform as in (19) since their boundaries have matrix
one. Thus the same two-disc twists and the eight adjacent twists
give the separate \(\mathfrak{sl}_{8r_\tau}\) on \(S(\tau)\) and
the dual action, for a fixed nonreal central character. No twist
inside the exceptional triple is needed. The marked-family and very
general Hodge tensor argument of W13 applies with nineteen sections
and transverse maps of degree two or three.

The test in W16 depends only on the group. So does the matrix
coefficient computation (20). As \(T(X)\) still has rank eight,
\(S(X)=T(X)\) and
\[
                       L_X(m)=7c_X S(R[G]^m).
\]
For each argument lift its projection divided by seven in the
eight-coordinate summand, then apply W16 coordinatewise. The other
components of the lifts have the same central character and
\(r_\tau\ge2\). Any term containing one has between one and eight
standard arguments for its separate special linear group of
dimension at least sixteen and no dual arguments. The centre
annihilates that invariant. This proves (42) as in W13. The W14
argument for maps involving intermediate Jacobians uses only this
independence, the absence of Sylow-seven invariants, and normalized
trace when the subgroup order is a unit. Its index calculation
uses the unchanged pairing multiplier \(|G|\). On a dense family
pull back the countably many very general exclusions, each still
proper.

### Attainment, including inertia of order three

The W10 sequence (15) is still exact. Averaging on invariant stalks
requires only that the inertia orders be units, and W24 gives the
same vanishing of degree two. The permutation and Sylow calculations
of W11–W12 are unchanged. For the order-three merger we must also
justify the cyclic volume step, since [W7](WEIL_TRANSFER.md) is
stated for inertia of order at most two.

In a cyclic subcover \(C/\ker\lambda\to C/B\) used by W11, above
the order-three branch point with inertia generator \(g=ab\), the
only possible branching comes from fixed sheets of \(g\) on \(G/B\).
Orbits of length three have already used the full ramification
index downstairs. A fixed sheet \(xB\) has local cyclic label
\(\lambda(x^{-1}gx)\), up to a common inversion. Left multiplication
by \(a\) permutes the fixed sheets and inverts their labels, since
\(aga=g^{-1}\). Thus the nontrivial order-three labels pair off
with their inverses. The order-two labels occur an even number of
times by the product relation in the cyclic quotient.

Here is the extension of W7 to these pairs. The Euler count there
uses the zero stalk at each nontrivial branch label for a faithful
character. Pair the opposite labels in the residue construction.
The two incidence meridians have sum zero in the cyclic group,
so blowing up their intersection gives trivial exceptional
monodromy and the same disjoint lifts of the projective space.
The normal bundle calculation uses only the incidence equations.
On each exceptional line minus its two branch sections one gets
a rank-one system with nontrivial monodromy, possibly of order
three. Its circle complex has invertible differential over the
characteristic-zero splitting field, so the compactly supported
cohomology again vanishes. The character lines and the integration
calculation (8) therefore persist, with the cyclic degree still a
unit at seven. This proves the required extension, including covers
with both kinds of pairs. For cyclic degree at most two use the
symplectic case of W12 directly.

Consequently the contraction in (15) gives the primitive algebraic
ambient volume. Applying the retraction multiplies it by \(|G|^8\),
of valuation eight. Scalar extension to split auxiliary characters
can be removed on the cycle image by faithful flatness as in W6.
This proves sharpness.

### The two smaller root curves

For the order-two and order-three mergers the root stabilizer
quotients of [W18](WEIL_ROOT_IMAGES.md) have genera **1603 and
1648** respectively. The exceptional permutation fixes 72 or 108
of the 756 vectors, by the finite check. Its other cycles have
length \(d=2\) or \(3\). Thus with \(f_d\) fixed vectors the genus is
\[
         1-756+\tfrac12\big(18\cdot243+(756-f_d)(d-1)/d\big).
\]
The pushforward lattice (25) and first homology formula (33) hold
for either new root curve with very general source and target.
Indeed the mixed test (26) uses the same independent actions just
proved. The vector orbit, trace multiplier 252, and coefficient
injection in (27) are unchanged. The unimodular cluster gives
injectivity modulo seven on \(T\), and the preceding attainment
argument supplies both ambient volumes. These are all the cover
inputs of (28)–(30). Equations (32)–(35) then use only that
pushforward lattice, the prime-local surjection and its adjoint,
and the very general target, available simultaneously by W24.
In particular the change of genus by itself gives no saving in
the exponent.

## What a special twenty-point source would have to change

A proper irreducible algebraic subfamily with dominant periods
must have image closure a divisor in the twenty-point space, by
W23 and dimension. A failure of (42) at its very general point
requires extra Hodge tensors. More precisely, for each fixed power
the lattice \(L_X(m)\) is flat. An offending rational Hodge tensor
outside the generic space is necessary, since extending scalars
on an unchanged rational space and intersecting the same lattice
does not change the test. By the bounded Hodge locus argument of
W13 such a divisor must itself be a component of a proper Hodge
locus on a marked base. Indeed the countable exceptional sets
cannot cover its very general points unless one contains the
divisor, and a proper closed subset containing a divisor has it
as a component. This leaves at most countably many exceptional
divisors, without proving that the list is empty.

The following sharper test applies to the specific kernel volume.
It uses only a single copy of the Jacobian. It does not impose
the monodromy of the ambient Hurwitz component on a special fibre.

**Proposition W26 (A residual determinant test).**

Fix any of the covers in W23 and one embedding \(X\). On the right
of the regular coefficient module use the idempotent
\(q=e p_z\), where \(e=(1-s_1)/2\) and \(p_z\) projects to the
central eigenvalue of \(X\) as in W16. Put
\[
 H=T(R[G]q),\quad c=c_X,\quad M_0=cH,\quad N_0=(1-c)H,\quad
 M=M_0\otimes F,\quad N=N_0\otimes F.
\]
These are images inside rational cohomology extended to \(F\).
Then \(M_0\) has rank eight and \(H\cap M=7M_0\). There is a
canonical surjection
\[
    \delta:N_0\longrightarrow M_0/7M_0,\qquad
    (1-c)y\longmapsto cy\bmod 7M_0\quad(y\in H).                 \tag{43}
\]
Assume the matched \(A\) has complexified Hodge group
\(\mathrm{SL}_8\) in its standard and dual representations, and
that the rational factor giving \(N\) together with its conjugate
contains no further isogeny factor \(A\). These hypotheses separate
the possibility of extra degree-one maps from the following test.

Choose a unit volume functional \(d\) on \(M_0\). The minimum
valuation on the W10 kernel volume for integral Hodge functionals
is either seven or eight. It is **seven** exactly when there exists
an \(F\)-valued Hodge functional \(b\) on \(\bigwedge^8 N\),
integral on \(\bigwedge^8 N_0\), with
\[
                    b\bmod 7=\delta^*(d\bmod 7).                 \tag{44}
\]
The same minimum holds for the Weil projection under integral
Hodge correspondences. This last assertion concerns Hodge tensors.
Realizing a new one by an algebraic correspondence is an additional
requirement.

**Proof.** All the coefficient projectors here induce Hodge maps
after extension of scalars. The rational pair for \(N\) is obtained
by taking the two conjugate projectors together, since \(e\) is
rational, \(p_z+\bar p_z\) is rational and the two reflection blocks
are conjugate. On the matrix block for \(X\) right multiplication
by \(q\) selects one copy, since \(e\) has rank one there. Formula
(21) of W13 is a lattice calculation valid throughout the component.
All of the \(X\)-block belongs to the eight-coordinate summand, so
\(c_X S(R[G])=c_X T(R[G])\) by functoriality and the splitting
(18). Apply the integral right summand \(q\) to obtain the asserted
intersection. This proves (43), and the image of \(H\) in
\(M_0\oplus N_0\) consists exactly of the pairs
\((u,v)\) with \(u\bmod 7=\delta(v)\), by changing the lift by an
element of \(7M_0\).

To identify the input, choose an integral primitive row \(\phi\)
of \(X^*\) with \(\phi s_1=-\phi\). Compose the diagonal inclusion
\(i\) of (15) with coordinate contraction by \(\phi\). Its image
lies in \(R[G]q\) and its coefficient at \(g\) is
\(\phi(g^{-1}x)\). The rows \(\phi g\) span \(X^*\) integrally,
since \(R[G]\) maps onto the full matrix algebra by W13. Hence
linear combinations of right translations recover all six rows
of \(i\) from this one, integrally. On \(T\) the contracted copy is
therefore primitive by (15), and equals \(H\cap M\) by rank.
Both directions extend to integral maps of the ambient systems
using \(q\) and the coordinate maps. Taking exterior powers shows
that testing the W10 input is equivalent to testing
\(\det(7M_0)\) inside \(\bigwedge^8 H\).

By the independent simple ideal argument of [WT1](WEIL_PRYM_THETA.md)
the special linear group on \(M\) acts trivially on \(N\) under
the hypotheses. Its centre excludes all mixed terms of a Hodge
functional \(f\) on \(\bigwedge^8(M\oplus N)\). Thus it is a sum
of pure functionals \(f_M+f_N\). Insert one argument from \(7M_0\)
and seven arbitrary lifts from \(M_0\). Integrality gives
\(7f_M\) integral on \(M_0\). This forces valuation at least
seven on \(\det(7M_0)\). At equality rescale by a unit so
\(7f_M=d\). On arbitrary lifts, \(b=-7f_N\) must then be integral
on \(N_0\) and satisfy (44). Conversely \((d-b)/7\), using the
two rational projections, is integral on \(H\) by (43)–(44) and
attains seven. Here \(d\) is Hodge because the reflection space
is balanced. The pure functional \(d\) always attains eight.
Finally pair a correspondence with the opposite Weil generator
as in W13. Conversely a functional times a primitive Weil generator
defines an integral Hodge correspondence by the perfect cohomology
pairing and Künneth decomposition. This proves W26.

## Replay and remaining scope

Run from the root with CPython 3.12.3, the standard library and
GCC 13.3.0, with assertions enabled.

~~~sh
python3 research/arithmetic/check_weil_transfer.py
python3 research/arithmetic/check_weil_sylow.py
python3 research/arithmetic/check_weil_descent.py
python3 research/arithmetic/check_weil_root_images.py
python3 research/arithmetic/check_weil_hurwitz.py
~~~

The last command constructs the table from the W9 roots, compiles
the C++17 checker in temporary storage and tests its representatives
and the two period determinants. The exact internal results are
given above. Independent review should reconstruct the transport
labels and prefix deletion, check (41) and the surviving disc motions,
audit inverse-label pairing in cyclic subcovers and verify the
integrality in (43)–(44).

For a proper dominating divisor [W27–W30](WEIL_HODGE_DIVISORS.md)
reduce both tests to one complementary representation of dimension
120. Only finitely many divisors can qualify. Determining the
divisorial components of the two section jumps and establishing
algebraicity for a proposed bypass remain open.
The test only addresses the kernel volume. W25 imposes no
lower bound on the index of arbitrary cycles on \(A\). Taking
reduced images and the homology test of W20 remain separate
possibilities. No assertion here covers different groups, auxiliary
covers with a kernel in the coefficient action, or the primes two
and three.
