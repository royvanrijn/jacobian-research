# Exact density of countable two-prime graphs at 431

Put \(E=[1,-1,1,-9,-8]\), \(G_d=E^{(d)}\) and
\[
 \mathcal D(X)=\{1\le d\le X:\ d\text{ squarefree},\quad
      d\equiv1\bmod8,\ (d/431)=1\}.
\]
The last symbol is the Legendre symbol. We take **all** nonzero square
residues at 431, as in the
[central-value family](HECKE_RADO_FAMILY.md#positive-density-inside-twist-families).
Write \(\mathcal D=\bigcup_X\mathcal D(X)\) and
\(Z=\{d\in\mathcal D:\operatorname{Sel}_2(G_d/\mathbb Q)=0\}\).

Call \(d\) **universal** if there is one increasing sequence of good
transposition primes for \(G_d\) carrying a simple graph such that
every simple graph on \(\mathbb N=\{0,1,\ldots\}\) occurs as an
induced graph on a subsequence in its given order.
On **every** pair \(p<q\) in the sequence require, for \(D=G_d^{(pq)}\),
\[
 \operatorname{rank}D(\mathbb Q)=0,\qquad
 \operatorname{Sha}(D/\mathbb Q)[2^\infty]\simeq
 \begin{cases}
 0 & \text{on an edge},\\
 (\mathbb Z/2)^2 & \text{on a nonedge}.
 \end{cases}                                                     \tag{1}
\]
Include the congruences of the [two-prime theorem](HECKE_TWO_HEIGHT.md),
\(p\equiv1\bmod840\) and \(q\equiv1\bmod p\) for every \(p<q\).
Denote the set of universal parameters by \(U\).

**Theorem 1 (Exact twist density).**
For any fixed nonsquare \(c\bmod431\), let \(U_c\) also require
\(p\equiv c\bmod431\) and \(p\equiv1\bmod d\) at every vertex.
Then
\[
 U_c\subseteq U\subseteq Z,\qquad
 \#((Z\setminus U_c)\cap\mathcal D(X))\ll X/(\log X)^{1/6}.          \tag{2}
\]
In particular
\[
 \lim_{X\to\infty}\frac{\#(U\cap\mathcal D(X))}{\#\mathcal D(X)}
   =\prod_{j\ge1}(1-2^{1-2j})=0.41942244\ldots .                    \tag{3}
\]
The same limit holds for \(U_c\), and even if we only ask to
realize each graph separately using good odd transpositions with
no congruence restrictions.

The main point is a uniform bound of **two** failures in each
group of twists described below, provided its common two-Selmer
group vanishes. We extend the comparison of first pairings to
products of three-cycle primes. An extra marked level in the binary
tree gives two ways to code a nonedge, so three candidate bases
suffice. This avoids any independence assumption on four labels.
The final count uses Smith's distribution theorem for the base
twists. That theorem alone gives no simultaneous control of the
first pairings on the countably many new pairs.

## 1. Why the base group must vanish

The [base descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
and [residual description](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
give \(\operatorname{Sel}_2(E)=0\), conductor 431, minimal discriminant
\(-431\) and \(S_3\) acting on \(V=E[2]=G_d[2]\), with sign field
\(\mathbb Q(\sqrt{-431})\). At odd \(p\ne431\) the sign is \((p/431)\).
There is no rational two-torsion on any twist.

Write \(W_d=\operatorname{Sel}_2(G_d)\subset H^1(\mathbb Q,V)\).
Its dimension is even. The twist is locally trivial at \(2,431,\infty\).
At an odd prime dividing \(d\), the local distance from the good
condition is \(\dim V^{\operatorname{Frob}_p}\), odd exactly for
transpositions, by [Mazur–Rubin, Lemmas 2.10–11](https://arxiv.org/pdf/0904.3709#page=7).
All other distances are zero. The product of signs is \((d/431)=1\),
so [the parity formula, Theorem 3.9](https://arxiv.org/pdf/1111.2321#page=7)
gives the assertion.

Consider the infinite complete graph, even allowing its own sequence.
An edge has zero two-Selmer by Kummer and (1). At each vertex \(p\)
the localization of \(W_d\) takes values in the unramified binary
line. There are finitely many such functionals on \(W_d\) and finitely
many tuples of local squareclasses of \(p\) at \(2,431,\infty\) and
the primes dividing \(d\). Pick two vertices with both data equal.
If \(W_d\ne0\), it has dimension at least two, so their common
kernel contains a nonzero class. It survives the twist by \(pq\)
since it vanishes at both new primes, the product is square at the
old places, and all other good conditions are unchanged. This
contradicts the edge condition. Thus even this weaker property
forces \(d\in Z\).

## 2. Grouping by local conditions

Partition the primes away from \(2,431\) by Frobenius on \(V\)
into three-cycles \(\mathcal C\), transpositions \(\mathcal T\)
and completely split primes \(\mathcal S\). Write uniquely
\[
             d=nt,\qquad p\mid n\Rightarrow p\in\mathcal T\cup\mathcal S,
             \qquad p\mid t\Rightarrow p\in\mathcal C.
\]
For fixed \(n\), group the eligible products \(t\) by
\[
                 \big((t/\ell)\big)_{\ell\mid n,\ \ell\in\mathcal S}.       \tag{4}
\]
We call each nonempty group a fibre. If \(s(n)\) counts the split
prime divisors of \(n\), there are at most \(2^{s(n)}\) fibres.
For instance, when \(n=1\) there is one fibre, containing \(d=1\),
so all but at most two eligible products of three-cycle primes
already lie in \(U_c\) by Proposition 3 below.

Throughout a fibre the Kummer conditions on \(V\) coincide.
At a split divisor of \(n\) the ratio of two parameters is a local
square by (4). At a transposition divisor both twists are ramified
twists of the good curve \(E\). Their Kummer lines are transverse
to the unramified line and singular for the same nondegenerate
quadratic form, by Mazur–Rubin as above and
[Klagsbrun–Mazur–Rubin, Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1111.2321#page=12).
A binary hyperbolic plane has only one other singular line. At a
three-cycle prime \(H^1(\mathbb Q_p,V)=0\) by local duality and
the Euler characteristic formula since \(V\) is self-dual with
no fixed vector there. At \(2,431,\infty\) use the defining local
conditions, and elsewhere use good reduction. Consequently a fibre
is contained in \(Z\) or disjoint from it.

Fix a fibre in \(Z\) and finitely many distinct members \(d_0,\ldots,d_k\).
For this list use the common vertex progression
\[
 p\equiv1\bmod M,\qquad p\equiv c\bmod431,\qquad
 M=\operatorname{lcm}(840,d_0,\ldots,d_k).                         \tag{5}
\]
These are good transpositions. The twist by such a prime preserves
every old condition, including at 431 by multiplicative reduction
of discriminant valuation one and Mazur–Rubin, Lemma 2.10(iii).
Thus the [graph kernel argument](HECKE_RADO_FAMILY.md#the-exact-graph-criterion)
gives the same singleton generator \(x_a\) at each vertex \(a\)
and the same adjacency \(A_{ab}\) on all bases. Indeed switching
just at \(a\) injects the group into the ramified line and changes
parity. The resulting \(x_a\) is ramified there. Off the diagonal
\(A_{ab}\) is its unramified localization at \(b\). Reciprocity
gives symmetry, and subtracting ramified coordinates leaves a
base class, hence zero. A pair twist therefore has zero two-Selmer
if \(A_{ab}=1\) and the plane \(\langle x_a,x_b\rangle\) otherwise.

On this plane let \(B_j(a,b)\in\mathbb F_2\) be the first Cassels–Tate
pairing on the indicated basis for \(G_{d_j}^{(ab)}\), reading
\(1/2\) as one. A nonedge with bit one gives (1) on that base.
In fact the alternating form then has zero radical, as on an edge.
It kills rational points modulo doubling, giving rank zero, and
Kummer identifies the group with \(\operatorname{Sha}[2]\).
The double of an element of order four would be a nonzero radical
element by bilinearity. This [excludes all higher two-power orders](HECKE_TWO_HEIGHT.md#1-bases-with-the-same-prime-graph).

## 3. Affinely independent products

**Lemma 2 (Simultaneous differences in a fibre).**
Suppose the squareclasses \(d_0d_j\), \(1\le j\le k\), are linearly
independent over \(\mathbb F_2\). Fix distinct old vertices
\(a_1,\ldots,a_m\) in (5). Among primes \(b\) in (5) with
\(b\equiv1\bmod a_i\) for every \(i\), prescribe the \(m\) adjacencies
\(A_{a_i b}\) and, at the \(r\) prescribed nonedges, all the bits
\[
                  D_{ij}=B_0(a_i,b)+B_j(a_i,b),\qquad 1\le j\le k .
\]
Each prescription has relative natural density \(2^{-m-kr}\).

**Proof.** The progression is reduced by the Chinese remainder
theorem. The old classes \(x_{a_i}\) are independent by separate
ramification at the vertices. Their evaluations give the adjacency
row with relative density \(2^{-m}\) by the
[progression argument](HECKE_RADO_FAMILY.md#the-exact-graph-criterion).
We check the two points in the [difference row proof](HECKE_TWO_HEIGHT.md#2-simultaneous-comparison)
affected by the general labels.

First fix a nonedge index \(i\), set \(a=a_i,\ x=x_a\) and take
\[
 K_j=\mathbb Q(\sqrt{d_0d_j}),\qquad C=G_{d_0}^{(a)},\qquad
 R_j=\operatorname{Res}_{K_j/\mathbb Q}C_{K_j}.
\]
Write \(W_j'=R_j[2]=V\oplus V\) with the two factors interchanged
by the character of \(K_j\) in addition to the action on \(V\).
This module is independent of \(a\) since twisting does not change
\(V\). Write \(\Delta,\pi\) for diagonal and sum. By
[Morgan–Smith, (8.2)–(8.4), Theorem 8.4 and Remark 8.5](https://arxiv.org/pdf/2206.13403#page=35),
\(\pi\operatorname{Sel}_2(R_j)\) is the radical of the sum of the
two first forms on the common group for \(C,G_{d_j}^{(a)}\).
This group is \(\langle x\rangle\), so alternation gives a lift
\(X_{ij}\) of \(x\) before \(b\) is chosen. The kernel is
\(\Delta\langle x\rangle\), since the local sums equal the common
conditions.

Now let \(b\) give the prescribed row. The same comparison applies
after twisting by \(b\). By [Shapiro and Kummer compatibility](https://arxiv.org/pdf/2206.13403#page=13)
we can check equality of the local conditions for \(R_j\) and
\(R_j^{(b)}\) away from \(b\) on \(C\) over \(K_j\). Indeed \(b\)
is square at \(2,\infty,a\) and at **every** prime divisor of \(d_0d_j\),
including the common divisors. At 431 the field \(K_j\) splits,
and the unramified twist preserves the multiplicative condition
on each copy. Elsewhere away from \(b\) the curve has good reduction
and the twist is unramified. At \(b\) the field splits by (5) and
quadratic reciprocity. Since \(x\) vanishes there, \(X_{ij}\)
localizes to the diagonal in two copies of the unramified line.
Its binary coordinate is exactly \(D_{ij}\). Indeed, zero gives a
lift in the new group, so \(x\) is in the new radical. Conversely,
if \(D_{ij}=0\), the sum form on the plane is zero. A new lift of
\(x\) then has diagonal localization in the ramified lines. Add
a multiple of \(\Delta x_b\) in the new group to make it zero
there. Its sum with \(X_{ij}\) belongs to the old kernel, which
vanishes at \(b\). This proves the coordinate formula.

Second, put \(d_j=nt_j\). The binary matrix with rows the prime
supports of \(t_0t_j\) **modulo two** has row rank \(k\). Its
columns are the vectors of quadratic characters on inertia at
the respective three-cycle primes. More precisely, at each such
prime a generator of the quadratic tame quotient has entries one
exactly for the ramified characters. These inertia elements fix
\(V\). Taking products gives elements \(g_j\) fixing \(V\) and
interchanging the factors of \(W_j'\) while fixing all other comparison
modules. This works even if no prime is private to one label.

Choose cocycles for the lifts projecting to the chosen cocycles
for \(x_{a_i}\). This is possible by lifting the correcting coboundary
through the surjection \(\pi\). Work in a common finite Galois quotient
including the residue data. For \(h\) fixing \(V\) and all \(K_j\), the vector
\((x_{a_i}(h))_i\) ranges over \(V^m\). Indeed \(H^1(S_3,V)=0\)
by the normal subgroup of order three. A proper image on the
residual kernel would be killed by a nonzero linear combination
of the projections, since \(V\) is simple with scalar endomorphisms.
Inflation-restriction rules this out. Fixing an additional abelian
extension preserves the image, since \(V^m\) has no nonzero quotient
with trivial action.

The commutator \(u=g_j h g_j^{-1}h^{-1}\) fixes the residue data and all modules.
Since \(h\) acts trivially on every comparison module, the cocycle
identity gives
\[
 x_{a_i}(u)=0,\qquad
 X_{i\ell}(u)=(g_j-1)X_{i\ell}(h)=
                   \mathbf1_{\ell=j}\Delta x_{a_i}(h).
\]
Above each residual transposition \(\sigma\), left multiplication
by \(u\) therefore preserves the row and translates column \(j\)
arbitrarily in the binary coinvariants \(V/(\sigma-1)V\) at the
nonedges. The diagonal embeds in the two copies since \(b\) splits.
These bijections make all \(2^{kr}\) words equally frequent.
Discard the finitely many ramified primes of the quotient. The
local tests are conjugacy invariant, so
[Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
proves the formula. \(\square\)

## 4. Two ways to code a nonedge

**Proposition 3 (At most two exceptions per fibre).**
In any fibre contained in \(Z\), at most two members fail to lie in
\(U_c\), without a bound on the number or size of the prime factors.

**Proof.** Pick any three distinct members \(d_0,d_1,d_2\). They
are affinely independent since \(d_0d_1,d_0d_2\) are distinct nonzero
squareclasses in a binary vector space. Use Lemma 2 to prescribe
two differences on each nonedge. We never prescribe the reference
bit \(B_0\).

Index vertices by \((u,r)\) with \(u\) a finite binary string and
\(r>|u|\) an integer. The integer marks a second level at which
later strings will specify their relation to this vertex.
Assign increasing primes in order of increasing
\(r\), breaking ties arbitrarily. Each block is finite. Impose (5)
and congruence to one modulo all earlier primes at every step.
For vertices \((u,r),(v,s)\) with \(u,v\) incomparable and
\(|u|<r<|v|<s\), read the two bits
\[
                        w=v(|u|)\,v(r)
\]
using positions starting at zero and concatenating the two bits.
Use \(10,01\) as nonedges with
\((B_0+B_1,B_0+B_2)=w\). Make all other pairs edges. This is a
succession of finite prescriptions of the lemma.

A strong subtree of height five is a copy \(f:2^{<5}\to2^{<\omega}\)
with a strictly increasing level map \(L\), such that \(f(uj)\)
extends \(f(u)j\) for each bit \(j\). The root is unrestricted.
Colour it by the four actual reference bits on the pairs
\[
 \big(f(i),L(2)\big),\quad\big(f((1-i)w),L(4)\big),
 \qquad i=0,1,\quad w=10,01,                                     \tag{6}
\]
where \((1-i)w\) denotes concatenation. The longer string passes
through the two specified branches at levels \(L(1),L(2)\), so
these really are nonedges of code \(w\). By
[Milliken's tree theorem, Definition 2.20 and Theorem 2.26](https://arxiv.org/pdf/2007.09739v2#page=27)
on the leafless binary tree with sixteen colours, there is an
infinite strong subtree \(S\) homogeneous for (6). See also the
[proof, §4.1](https://arxiv.org/pdf/2007.09739v2#page=51).

Consider such a nonedge with \(u,v\in S\) and both \(r,s\) in the
image of the level map of \(S\), measured in the ambient tree.
The reference bit now depends only on \(w\) and the direction
\(i=u(|u\wedge v|)\) taken by the shorter string at their meet.
Indeed use their meet as root and the four levels
\(|u|,r,|v|,s\) after it. Use \(u\) and the ancestors of \(v\)
on the intervening levels, completing the unused branches at
each level in \(S\). This gives exactly (6). Marking \(r\) is
important because successive levels of \(S\) may have gaps.

For each direction \(i\) write \(e_i\) for the resulting word of
two reference bits, in code order \(10,01\). The three bases have
words
\[
                     e_i,\qquad e_i+10,\qquad e_i+01 .
\]
At most one word can be \(00\). The two directions together
therefore exclude at most two bases. Fix a remaining base and
for each \(i\) choose a code \(w_i\) giving bit one on that base.

Let \(h:2^{<\omega}\to S\) be the strong embedding with level map
\(H\). Given a graph on \(\mathbb N\), construct strings \(t_n\)
of length \(3n+1\) with \(t_n(3n)=1\) and \(t_n(3j)=0\) for \(j<n\).
Fill the pairs of positions \(3j+1,3j+2\) in increasing order of
\(j<n\). At this point \(t_j,t_n\) have already diverged by
position \(3j\), so their meet and the direction \(i\) taken by
\(t_j\) are known. Put \(00\) for an edge \(jn\) and \(w_i\)
for a nonedge. The vertices
\[
                           (h(t_n),H(3n+2))
\]
increase in prime order and read precisely those codes because
\(h(t_n)(H(k))=t_n(k)\) for \(k<|t_n|\). The embedding
preserves the branch at the meet, so Section 2 gives (1) on every
pair.

To obtain one sequence, apply this construction to the graph in
which \(j<n\) is adjacent to \(n\) exactly when bit \(j\) of \(n\)
is one. Every prescription on finitely many earlier indices occurs
arbitrarily late by choosing a fresh higher bit. Hence every graph
on \(\mathbb N\) embeds by successive choices of a subsequence.
Three failures in the fibre would contradict the construction.
\(\square\)

## 5. Counting the exceptions

For a fixed \(n\), Proposition 3 and (4) bound the number of
exceptions in (2) by \(2\cdot 2^{s(n)}\), even before truncating
\(t\). Define the nonnegative multiplicative function \(f\)
supported on squarefree integers by
\[
 f(p)=
 \begin{cases}
  2 & p\in\mathcal S,\\
  1 & p\in\mathcal T,\\
  0 & \text{otherwise}.
 \end{cases}
\]
Thus the exceptional count is at most \(2\sum_{n\le X}f(n)\).
The saving comes from deleting the three-cycles of density \(1/3\)
while doubling the weight only on the split class of density \(1/6\).

For completeness, squarefreeness and \(\sum_{p\le y}\log p\ll y\)
give
\[
 \sum_{n\le X}f(n)\log n
 \le \sum_{m\le X} f(m)\sum_{p\le X/m}2\log p
 \ll X\sum_{m\le X}\frac{f(m)}m .
\]
The prime bound follows by bounding the product of primes in
\((k,2k]\) by \(\binom{2k}{k}\le4^k\) and summing over powers of two.
The same upper bound for the sum with \(\log(X/n)\) follows from
\(\log(X/n)\le X/n\). Adding gives
\[
 \sum_{n\le X}f(n)\ll\frac X{\log X}
                  \prod_{p\le X}(1+f(p)/p)
       \ll \frac X{\log X}(\log X)^{1/2+2/6}
       =\frac X{(\log X)^{1/6}} .
\]
For the last bound apply [Arango-Piñeros–Keliher–Keyes, Theorem A (1.6)](https://arxiv.org/pdf/2103.14747v2#page=3)
to the transposition and identity classes of the fixed Galois
extension \(\mathbb Q(V)/\mathbb Q\), using
\(1+f(p)/p\le(1-1/p)^{-f(p)}\). This proves (2). There is no
uniformity requirement in (5) as \(n\) varies.

Finally \(\#\mathcal D(X)\asymp X\) by expanding the squarefree
indicator over square divisors in the allowed reduced classes
modulo \(8\cdot431\). The [fixed-local calculation](HECKE_RADO_FAMILY.md#positive-density-inside-twist-families)
uses [Smith II v2, Case 2.13, Theorem 2.14 and Example 3.3](https://arxiv.org/pdf/2207.05143v2#page=9)
for \(E[2^\infty]\) with its usual conditions. The trivial tuple
at \(2,431,\infty\) gives exactly \(\mathcal D(X)\) in Smith's
height, since the ramified primes outside that tuple have product
\(d\). Every twist is admissible and favoured. The only residual
submodules are zero and \(V\), and quotient by \(V\) is multiplication
by two, so both Tamagawa ratios are one. The \(S_3\) case has scalar
centralizer and no nonzero universal class, the latter already by
\(W_1=0\). There is no rational two-torsion correction, and the
parity is even by Section 1.

Smith's first dimension is therefore \(\dim W_d\), with the limiting
nullity law in even size. The probability of nullity zero for an alternating binary
matrix chosen uniformly in size \(2m\) is \(\prod_{j=1}^m(1-2^{1-2j})\). Indeed
the first row is nonzero with probability \(1-2^{1-2m}\), and
splitting off its hyperbolic plane leaves a uniform alternating
matrix of size \(2m-2\). To see this, condition on the nonzero
row and change the other basis vectors to make the row a unit
vector. The alternating block on those other vectors stays uniform,
and the determinant reduces to that on the complementary block.
Thus the mass of zero initial dimension
is the product in (3). By (2) this gives (3) for all the stated
properties. Zero initial dimension forces every later dimension
to vanish. Thus [Smith's estimate for the all-zero sequence](https://arxiv.org/pdf/2207.05143v2#page=10)
gives an error \(O(\exp(-c_0\sqrt{\log\log\log X}))\) in these
proportions for some \(c_0>0\). The stronger logarithmic saving
in (2) measures only the loss from \(Z\). \(\square\)

The proof uses no central-value comparison or BSD assumption.
It does not decide whether every member of \(Z\) works, or even
whether \(d=1\) works. Nor does it determine the
[absolute first-pairing row](HECKE_RADO_PRIME_ROWS.md)
at a specified base and arbitrary prescribed old primes.
