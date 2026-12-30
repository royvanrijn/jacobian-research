# Every countable graph on rank-zero two-prime twists

**Theorem 1 (Two primes by height).**
A positive lower proportion of elliptic curves \(G/\mathbb Q\) have
the following property. For every simple graph on the nonnegative
integers there are increasing primes \(p_0<p_1<\cdots\) such that,
for every \(i<j\), the quadratic twist \(D=G^{(p_i p_j)}\) satisfies
\[
 \operatorname{rank}D(\mathbb Q)=0,\qquad
 \operatorname{Sha}(D/\mathbb Q)[2^\infty]\simeq
 \begin{cases}
  0 & ij\text{ an edge},\\
  (\mathbb Z/2)^2 & ij\text{ a nonedge}.
 \end{cases}                                                     \tag{1}
\]
All primes are good for \(G\), are \(1\bmod 840\) and act as
transpositions on \(G[2]\). We can require \(p_j\equiv1\bmod p_i\)
for \(i<j\). One increasing sequence works for every graph by taking
subsequences. The whole sequence has rank zero on every pair.
We count rational isomorphism classes by
\(H=\max(4|A|^3,27B^2)\) in the short integral model with no common
fourth and sixth power scaling.

For **finite** graphs there is a more precise choice of base. For
each output \(E\) of the [height construction](HECKE_RADO_FAMILY.md#positive-lower-density-by-height),
one of \(E,E^{(-7)}\) works for all finite graphs. The selection for
countable graphs below uses four candidates on a smaller family.
In both cases the base is fixed before the graph. Every twist in
(1) uses just the two primes labelling its vertices.

The [four-prime theorem](HECKE_FOUR_HEIGHT.md) keeps a fixed Selmer
plane and reads the second pairing. Here the plane varies with the
nonedge and we need the **first** pairing to be nonzero on each such
plane. We can prescribe differences of those bits along a whole row.
Induced Ramsey then suffices for finite graphs. For countable graphs
we distinguish the two ways a shorter binary string can branch away
from a longer one and arrange a separate change of bit for each.

## 1. Bases with the same prime graph

Take an output \(E\) as above, after the possible switches at 3 and
5. The action on \(V=E[2]\) has image \(S_3\). Use the labels
\[
 \mathcal D=\{1\}\cup\{\ell^*=(-1)^{(\ell-1)/2}\ell\mid
   \ell>5\text{ a good prime of }E,\quad
   \operatorname{Frob}_\ell\text{ a three-cycle on }V,\quad
   \ell^*\equiv1\bmod8\}.
\]
In particular \(-7\in\mathcal D\) by the construction. Write
\(G_d=E^{(d)}\) for \(d\in\mathcal D\). Subscripts on \(G\)
index candidate bases. Quadratic twists preserve the marked
two-torsion module \(V\).

All these bases have the same Kummer conditions on \(V\), and
\(\operatorname{Sel}_2(G_d)=0\). We use the
[local checks for the height outputs](HECKE_FOUR_HEIGHT.md#1-the-curves-and-the-local-conditions).
At the prime \(\ell\) underlying \(d\ne1\),
\(H^1(\mathbb Q_\ell,V)=0\) by local duality and the Euler
characteristic formula, since the self-dual module has no fixed
vector there. The twist is square at two. At infinity the real
locus is connected. At the other odd primes a unit twist preserves
the good and \(I_1\) conditions by
[Mazur–Rubin, Lemma 2.10](https://arxiv.org/pdf/0904.3709#page=7).
At a switched 3 or 5 it keeps the unique transverse singular line
of the original good transposition fibre, by the same local checks.

For a good transposition \(a\equiv1\bmod8\) outside \(3,5,7\),
write \(x_a\) for the nonzero class of the switch at \(a\) alone.
It is ramified there and unramified at the other vertex primes.
The [graph kernel formula](HECKE_RADO_FAMILY.md#the-exact-graph-criterion)
gives the same symmetric adjacency matrix \(A\) for every \(G_d\).
At a distinct vertex \(b\), \(A_{ab}\) is the binary unramified
localization of \(x_a\). The two-Selmer group of \(G_d^{(ab)}\) is
zero for an edge and is \(\langle x_a,x_b\rangle\) for a nonedge.
In the latter case let \(B_d(a,b)\in\mathbb F_2\) be the value of the
first Cassels–Tate form on this basis, with \(1/2\) read as one.

Thus (1) holds whenever **every nonedge has bit one**. Indeed, the
first form has zero radical both on the zero space and on a plane
with bit one, by alternation. Kummer puts the rational points
modulo doubling in the radical, giving rank zero and identifying
two-Selmer with \(\operatorname{Sha}[2]\). If \(w\) had order four
in \(\operatorname{Sha}\), then \(2w\ne0\) would pair trivially
with \(\operatorname{Sha}[2]\) by bilinearity. This excludes every
higher two-power order as well. See the
[lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
No finiteness assumption on the full group or BSD input is needed.

## 2. Simultaneous comparison

**Lemma 2 (The difference row).**
Take distinct \(d_0,\ldots,d_s\in\mathcal D\), listing 1 first
if present. Fix distinct vertices \(a_1,\ldots,a_m\) as in Section 1.
Vary the good transposition prime \(b\) subject to
\[
        b\equiv1\pmod{\operatorname{lcm}(840,|d_0|,\ldots,|d_s|,a_1,\ldots,a_m)}.
\]
This set has positive prime density. Prescribe \(A_{a_i b}\) for
all \(i\) and let \(I\) be the indices with prescribed zero.
For each \(i\in I\) and \(1\le j\le s\) prescribe any bit
\[
          D_{ij}(b)=B_{d_0}(a_i,b)+B_{d_j}(a_i,b).                \tag{2}
\]
The joint relative natural density among those transpositions is
\(2^{-m-s|I|}\). In particular, conditional on the row, the
differences for \(E\) and \(E^{(-7)}\) have density \(2^{-|I|}\)
for each word. No condition on pairs of old vertices is required.

**Proof.** The residual sign field is imaginary, is split at 7
and has an odd squareclass representative by good reduction at two. Thus some odd prime
ramifies in it, since the only other possibility would be
\(\mathbb Q(i)\). No odd prime of the modulus ramifies in the sign
field, by good reduction before the switches at 3 and 5 and good
reduction at the other specified primes. We can complete the
progression to have negative sign, hence transposition Frobenius.
The [progression law](HECKE_RADO_FAMILY.md#the-exact-graph-criterion)
gives the prescribed adjacency row with relative density \(2^{-m}\).

### The local test for each entry

Fix \(i\in I\) and \(j>0\). Set \(a=a_i,\ x=x_a,\ y=x_b\), and put
\[
 K_j=\mathbb Q(\sqrt{d_0d_j}),\qquad C=G_{d_0}^{(a)},\qquad
 R=\operatorname{Res}_{K_j/\mathbb Q} C_{K_j}.
\]
The twist of \(C\) by \(d_0d_j\) is \(G_{d_j}^{(a)}\). The module
\(W_j=R[2]\) depends only on \(j\), since the extra twist by \(a\)
is invisible on \(V\). In \(W_j=V\oplus V\) the quadratic
character interchanges the coordinates in addition to the usual
action on \(V\). Write \(\Delta,\pi\) for diagonal and sum.

We detail the [single-pair test](HECKE_FOUR_HEIGHT.md#4-finding-a-nonedge-with-zero-first-form)
to make its simultaneous use precise. By
[Morgan–Smith, (8.2)–(8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)
the projection of \(T=\operatorname{Sel}_2(R)\) is the radical
of the sum of the two first forms on the common Selmer group.
The kernel of the projection is the diagonal of the Selmer group
for the local sums. Here the local conditions agree and the common
group is a line, so alternation gives
\[
                 \pi T=\langle x\rangle,\qquad
                 \ker(\pi|_T)=\Delta\langle x\rangle .
\]
Fix a lift \(X_{ij}\in T\) of \(x\) before varying \(b\).
The prime \(b\) splits in \(K_j\) by reciprocity. Since \(x\)
vanishes locally there, \(X_{ij}\) localizes to the diagonal of
two copies of the unramified line \(L_b\).

We claim
\[
             D_{ij}(b)=1\quad\Longleftrightarrow\quad
                          \operatorname{loc}_b X_{ij}\ne0.        \tag{3}
\]
Write \(U=\operatorname{Sel}_2(R^{(b)})\). Its conditions agree
with those of \(T\) away from \(b\). Indeed, over \(K_j\) use
[Shapiro and the Kummer conditions](https://arxiv.org/pdf/2206.13403#page=13).
The twist \(b\) is square at \(2,3,5,7,a\), at the supports of
\(d_0,d_j\) and at infinity. Elsewhere away from \(b\) it is a
unit. At a nonsplit place there it becomes square over the
unramified quadratic extension, and at a split place both copies
have good or \(I_1\) reduction.

If the localization is zero, \(X_{ij}\in U\), so \(x\) is in the
radical on the new common plane. Conversely, if \(x\in\pi U\),
a lift \(X'\in U\) localizes in the two ramified lines at \(b\)
with zero sum. It therefore agrees there with \(\delta\Delta y\)
for some binary \(\delta\). We have \(\Delta y\in U\), so
\(X_{ij}+X'+\delta\Delta y\) belongs to \(T\) and projects to zero.
Its localization at \(b\) equals that of \(X_{ij}\), while
\(\Delta x\) vanishes there. This proves (3), since the radical
of an alternating form on the plane contains \(x\ne0\) precisely
when its bit is zero.

### Translating all the tests together

Choose cocycles for the \(x_{a_i}\), and representatives of \(X_{ij}\)
projecting to these cocycles, adjusting by coboundaries. Work in a
common finite Galois quotient through which all the actions,
cocycles and residue conditions factor. The old classes are
independent by their separate ramification. Consequently on elements
\(h\) fixing \(V\) and all \(K_j\), their evaluation vector ranges
over \(V^m\). Indeed \(H^1(S_3,V)=0\) by the order-three subgroup.
A proper image on the kernel of the residual action would be killed
by a nonzero scalar combination of the projections, since \(V\)
is simple with endomorphism ring \(\mathbb F_2\). Inflation-restriction
excludes this. Further fixing an abelian extension preserves the
image since \(V^m\) has no nonzero quotient with trivial action.

For each \(j>0\), inertia at the prime \(|d_j|\) fixes \(V\)
and every other \(K_k\) but can interchange the two coordinates
of \(W_j\). Choose such an element \(g_j\). For \(h\) as above,
\(c=[g_j,h]=g_j h g_j^{-1}h^{-1}\) acts trivially on every module,
fixes the cyclotomic data and satisfies
\[
 x_{a_i}(c)=0,\qquad
 X_{ik}(c)=(g_j-1)X_{ik}(h)=
 \begin{cases}
    \Delta x_{a_i}(h)& k=j,\\
    0 & k\ne j.
 \end{cases}                                                     \tag{4}
\]
The first equality for \(X_{ik}\) follows from the cocycle identity
because \(h\) acts trivially. The groups \(T\) may be different
for different \(i\). We need only the common module for each \(j\).

Discarding the finitely many primes ramified in the quotient,
we can read all unramified localizations on Frobenius.
Fix a residual transposition \(\sigma\). Left multiplication of
Frobenius by \(c\) fixes all old cocycle values and translates
the \(j\)-th column of (3) by the images of \(x_{a_i}(h)\) in
\(V/(\sigma-1)V\). This is a binary line, and its diagonal embeds
in the coinvariants of \(W_j\) since \(b\) splits. Each translation
is a bijection on the fibre, and (4) allows arbitrary translations
of each column separately. The tests are conjugacy invariant
because they record vanishing of local classes. Thus counting
elements above each \(\sigma\) and applying
[Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
proves the formula. \(\square\)

For example, against three vertices with row \((0,1,0)\), each
of the four possible difference words for \(E,E^{(-7)}\) has
joint density \(1/32\) with the row. The individual first bits
on \(E\) have not been counted.

## 3. Finite graphs with two candidate bases

**Proposition 3 (Induced Ramsey on the complement).**
For any two distinct labels in \(\mathcal D\), one of their bases
satisfies (1) for every finite ordered graph, on subsequences of
one increasing sequence with (1) on every pair. In particular at
most one label fails this finite assertion.

**Proof.** By Lemma 2 we can build any finite or infinite sequence
of vertices, in increasing prime order, with specified
adjacency and differences. At each step there are just finitely
many earlier vertices and we take a larger prime. In this section
set the difference to one on every nonedge.

For \(n\ge2\) take a finite graph \(U_n\) which, in **every**
ordering of its vertices, contains all ordered \(n\)-vertex graphs
as induced ordered subgraphs. Here is a short existence argument.
Among \(N\) vertices greedily pack \(n\)-sets intersecting pairwise
in at most one vertex. Each choice removes at most
\(\binom n2\binom{N-2}{n-2}\) candidates, giving at least
\(c_n N^2\) sets for large \(N\), with \(c_n>0\). In the random
graph with independent fair edges the events of matching a given
pattern on these sets in a fixed order are independent. The chance
of any missing pattern in any ordering is at most
\[
 N!\,2^{\binom n2}(1-2^{-\binom n2})^{c_n N^2},
\]
which tends to zero.

By [Fox–Sudakov, Corollary 1.5](https://arxiv.org/pdf/0706.4112#page=7)
there is a finite host \(H_n\) such that any two-colouring of its
edges gives an induced copy of \(\overline{U_n}\) with all its
edges one colour. Indeed the target has an edge and we can bound
its degeneracy by its order. Realize **\(\overline{H_n}\)** as the
prime adjacency graph. Colour each edge of \(H_n\) by the unique
base with bit one. On the monochromatic copy the prime graph
is exactly \(U_n\), since the copy is induced. Its nonedges all
have bit one for that base, giving (1).

Build these hosts in successive blocks for \(n=2,3,\ldots\),
requiring \(A=1\) between blocks. One base wins for unbounded \(n\).
Keep only its winning copies. Pairs across copies have zero
two-Selmer on both bases. Every finite ordered graph occurs
arbitrarily far out by padding it to size \(n\), including the
empty and one-vertex cases. \(\square\)

## 4. Countable graphs with four candidate bases

**Proposition 4 (Two directions of branching).**
Among any four distinct labels of \(\mathcal D\), one base works
for every countable graph as in Theorem 1. In particular at most
three labels fail this assertion.

**Proof.** We need no consistency between the finite copies of
Section 3. Instead index the four bases by \(z=(z_0,z_1)\in\mathbb F_2^2\),
with \(00\) the reference \(d_0\) in Lemma 2. Denote their first
bits by \(b_z\). The binary labels only name the four curves. No multiplicative
relation between the twist parameters is required.

Take the full tree \(2^{<\omega}\) of finite binary strings, with
positions starting at zero. Assign distinct increasing primes to
its nodes in order of increasing length, breaking ties arbitrarily.
For incomparable \(u,v\) with \(|u|<|v|\) make the pair a nonedge
exactly when \(v(|u|)=1\). Make all remaining pairs edges. This
uses the usual [passing number coding](https://arxiv.org/pdf/1904.00266v5#page=8)
on the complement. On a nonedge write \(w=u\wedge v\) for the
longest common prefix and \(i=u(|w|)\) for the direction taken
by the shorter node at the split. Impose
\[
                b_z(u,v)=b_{00}(u,v)+z_i.                        \tag{5}
\]
Lemma 2 realizes these prescriptions successively. For \(i=0\)
we prescribe differences \(0,1,1\) against \(01,10,11\), and for
\(i=1\) the differences are \(1,0,1\). We leave the reference bit unknown.

A strong subtree of height three is a copy \(f:2^{<3}\to2^{<\omega}\)
with a common strictly increasing map of levels, where \(f(tj)\)
extends \(f(t)j\) for \(j=0,1\). Its root can be anywhere. Colour
it by the two actual bits
\[
       \big(b_{00}(f(0),f(11)),\ b_{00}(f(1),f(01))\big).
\]
Both entries concern nonedges, since the longer node passes
through the 1-branch at the shorter node's level. By
[Milliken's tree theorem, stated as Theorem 2.26](https://arxiv.org/pdf/2007.09739v2#page=27)
there is an infinite strong subtree \(S\) on which every such
three-level subtree has the same colour \((e_0,e_1)\).
Here the tree is binary without leaves and there are four colours.
The strong subtrees are those of Definition 2.20 in that source.
See [Anglès d'Auriac et al., §4.1, Theorem 4.6](https://arxiv.org/pdf/2007.09739v2#page=51)
for the proof with the colouring included in the oracle.

Every nonedge \(u,v\) in \(S\) with \(|u|<|v|\) occurs in the
indicated position of such a subtree. Use their meet for the root.
On the middle level use \(u\) and the ancestor of \(v\) at that
level in \(S\). On the last level \(v\) extends the 1-branch of
that ancestor, and the other three branches can all be filled
at the same level. Thus \(b_{00}(u,v)=e_i\). Choose once and for all
\[
                        z=(1+e_0,1+e_1).
\]
Equation (5) now gives one on every nonedge of \(S\). In particular
the entire sequence of primes in \(S\) has (1) for its own graph.

To see all graphs in this sequence, write \(h:2^{<\omega}\to S\)
for the strong embedding with level map \(L\). For any graph on
\(\mathbb N=\{0,1,\ldots\}\), take strings \(t_n\) of length
\(2n+1\). Their even positions are zero except \(t_n(2n)=1\),
and for \(j<n\) put \(t_n(2j+1)=1\) exactly for a nonedge \(jn\).
The strings form an antichain since \(t_j,t_n\) differ at \(2j\).
The embedding preserves branches, so
\[
           h(t_n)(|h(t_j)|)=h(t_n)(L(2j+1))=t_n(2j+1).
\]
Their primes increase and give the desired graph. \(\square\)

## 5. Counting the bases

For the finite result use \(1,-7\) in Proposition 3. The
[original height count](HECKE_FOUR_HEIGHT.md#4-finding-a-nonedge-with-zero-first-form)
gives the same lower bound \(C_{\mathcal F}/(2\cdot105^5)\)
for the liminf of the number of successful bases of height below
\(X\) divided by \(X^{5/6}\). The choice is injective since only
the second candidate is bad at 7.

For Theorem 1 impose on the **input** family \(\mathcal F\) of
the [height proof](HECKE_RADO_FAMILY.md#positive-lower-density-by-height)
the extra condition
\[
                   (A,B)\equiv(1,3)\pmod{17\cdot23}.
\]
The cubic \(x^3+x+3\) has discriminant \(-247\) and no root at
either prime. Indeed for \(0\le x\le(p-1)/2\) the sets of residues
of \(x^3+x\) at 17 and 23 are respectively
\[
 \{0,1,2,10,11,13\},\qquad\{0,2,5,7,8,10,14,15,21,22\}.
\]
Both avoid \(\pm3\), and the other inputs give the negatives.
Hence both fibres are good with three-cycle Frobenius, also after
the switches at 3 and 5.

Write \(\mathcal F'\) for this refined family. Its count divided
by \(X^{5/6}\) still tends to a positive constant \(C_{\mathcal F'}\).
Indeed the two new congruence balls have positive measure and lie
inside the old squarefree conditions. The large-family argument
and uniform tail of [Bhargava–Shankar, Proposition 3.16 and Theorem 3.17](https://arxiv.org/pdf/1006.1002v3#page=32)
apply unchanged, including inside any further admissible local ball.
For \(\mathbb Q(\sqrt{-3},\sqrt5)\) the two new local mass ratios
in [Paterson, Corollary 5.14](https://arxiv.org/pdf/2401.08836v1#page=27)
are both one. All four twists there have the good unramified
condition and the local two-torsion is trivial. The other local
conditions and the real region are unchanged. Thus the average
of the size minus one of the Selmer group strict at 3 and 5
is still \(2\cdot(1/2)\cdot2\cdot(1/2)^2=1/2\). At least half in
lower density have trivial strict group. As in the height proof,
switching a subset of 3 and 5 gives an output \(E\) with zero
two-Selmer. This costs a factor at most \(15^6\) in height and the
switched subset is recovered from bad reduction at 3 and 5.

Now \(1,-7,17,-23\in\mathcal D\). Select one successful base from
Proposition 4. It has height at most \(23^6H(E)\) by the short
twist equation. Among \(7,17,23\) it is bad exactly at the prime
used in this final twist, if any. At that prime the twisted good
model has discriminant valuation six and is minimal. Untwisting
therefore recovers \(E\), so the entire selection is injective.
Consequently
\[
 \liminf_{X\to\infty}
 \frac{\#\{G:H(G)<X,\ G\text{ satisfies Theorem 1}\}}{X^{5/6}}
 \ \ge\ \frac{C_{\mathcal F'}}{2\cdot345^5}>0 .
\]
The total count is \(O(X^{5/6})\) by counting the box. This
proves Theorem 1. \(\square\)

Neither construction assumes the short character sum conjecture.
The [bare row problem at 431](HECKE_RADO_PRIME_ROWS.md) prescribes
the base and old primes in advance. Here the base is selected and
the vertex set is thinned. We obtain no first-bit law for a
specified base on arbitrary old vertices. Nor does Proposition 4
select between just \(E,E^{(-7)}\) for every height output.
