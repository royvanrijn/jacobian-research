# A universal graph of exact central valuations

On the [prime graph at 431](HECKE_RADO_VALUES.md) one bit tells
whether a normalized central value is a unit. Allow each prime to
carry additional prime factors. Then one fixed sequence realizes
**every countable assignment of nonnegative integer weights to
unordered pairs**, with no vanishing pair values. The prime graph
still specifies exactly the pairs of weight zero.

Write \(E_0=[1,-1,1,-9,-8]\), \(E_D=E_0^{(D)}\), and use
\[
 V(D)=v_2\left(\frac{L(E_D,1)}{\Omega_D\prod_\ell c_\ell(E_D)}\right),
 \qquad V(D)=+\infty\quad\text{if }L(E_D,1)=0 .
\]
All discriminants below are odd and prime to 431. Torsion is trivial.
By the [ordinary comparison (6)](HECKE_431_ORDINARY.md), \(V\)
is the length of the full two-primary Selmer group, possibly infinite.

## One sequence with all weights

**Theorem (Countably many colours at 431).**
Let \(p_1<p_2<\cdots\) be **all** primes \(13\bmod3448\).
Fix \(\delta=1\) or \(-3\). There is an increasing sequence of
pairwise coprime positive odd squarefree integers \(b_i=p_i m_i\),
prime to \(3\cdot431\), with the following properties. Each \(m_i\)
is \(1\bmod8\) and supported on three-cycle primes of \(E_0[2]\).
For all \(i<j\) there is a finite integer \(k_{ij}\ge0\) with
\[
 \begin{aligned}
 V(\delta b_i b_j)&=2k_{ij},&
 v_2\left(\frac{L(E_{\delta b_i b_j},1)}{\Omega_{\delta b_i b_j}}\right)
     &=2+2k_{ij},\\
 \operatorname{rank} E_{\delta b_i b_j}(\mathbb Q)&=0,&
 \operatorname{Sha}(E_{\delta b_i b_j})[2^\infty]
     &\simeq(\mathbb Z/2^{k_{ij}}\mathbb Z)^2 .
 \end{aligned}                                                     \tag{1}
\]
The group for \(k_{ij}=0\) is trivial. In both constructions
\(k_{ij}=0\) exactly on the edges of the original graph on \(p_i,p_j\).

For every finite set \(I\) of old indices and prescribed \(k_i\ge0\),
the relative density of later \(j\) satisfying \(k_{ij}=k_i\)
for every \(i\in I\) is
\[
                         2^{-\sum_{i\in I}(k_i+1)} .                \tag{2}
\]
This holds even on further restricting \(p_j\) to any fixed compatible
reduced progression. The density is along this constructed sequence.
Since both labels increase, one may cut off either \(p_j\) or \(b_j\),
using the matching denominator. This is no assertion of positive
density of the \(b_j\) among integers.

Moreover, for **every** finite set \(S\), simultaneously for
\(\epsilon=1,-3\), put \(D=\epsilon\prod_{i\in S} b_i\). Then
\[
 \operatorname{corank}_{\mathbb Z_2}\operatorname{Sel}_{2^\infty}(E_D)
       = |S|\bmod2,\qquad
 L(E_D,1)\ne0\quad\Longleftrightarrow\quad |S|\text{ is even}.        \tag{3}
\]
For the even sets the rank is zero. No analytic rank one assertion
is needed for odd sets. The sequence can depend on \(\delta\).
The exact weights in (1) are prescribed for the chosen sign only.

Every finite or countable complete graph coloured by nonnegative
integers embeds with all colours preserved, in increasing order.
Indeed (2) supplies infinitely many witnesses to each finite extension
request. The usual [back-and-forth argument](https://arxiv.org/pdf/1301.7544)
works with exact colours in place of binary edges, giving uniqueness
among countable graphs with this extension property. For example any
sequence of ordinary graphs on the same countable vertices in which
each pair occurs only finitely often can be encoded at once, by
using the integer whose set bits list the graphs containing the pair.

## A finite distribution before choosing the sequence

**Proposition (One common auxiliary twist).**
Start with distinct transposition primes \(p_i\equiv1\bmod4\)
and a nonempty finite list of distinct unordered pairs. For each
pair \(ij\) fix
\[
                 D_{ij}=p_i p_j d_{ij},
\]
where \(d_{ij}\) is an odd fundamental discriminant or 1, supported
away from 431 on three-cycle primes. The \(d_{ij}\) may overlap.
Take a common positive squarefree \(m\) supported on new three-cycle
primes, locally square at two, infinity and all bad primes of the
listed curves, as in [Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings).
One can include other twists of \(E_0\) in the list defining these
local requirements.

On the prime graph's edges \(V(mD_{ij})=0\). On the nonedges prescribe
arbitrary positive integers \(h_{ij}\). Among admissible \(m\) in
increasing order the joint relative density of
\[
                   V(mD_{ij})=2h_{ij}
                    \quad\text{on every nonedge}
\]
is
\[
                           2^{-\sum h_{ij}} .                     \tag{4}
\]
All pairs then have the ranks and groups of (1). The same formula
holds with exactly \(s\) auxiliary prime factors, for fixed
\(s\ge\max(\{1\}\cup\{h_{ij}\})\), even requiring each auxiliary
prime individually admissible. In particular every finite symmetric
array of off-diagonal weights \(0,\ldots,H\), \(H\ge1\), is realized
with just \(H\) common auxiliary primes beyond the vertex primes,
taking all \(d_{ij}=1\). Choose the zero graph first by the prime
extension theorem. This is a sufficient bound.

**Proof.**
The marked two-Selmer spaces are unchanged by the three-cycle
factors. At their primes there are no local fixed vectors on
\(E_0[2]\), so local \(H^1\) vanishes by duality and the Euler
characteristic. At a transposition prime the ramified Kummer line
is independent of the unit part. At every remaining place use
[the unchanged conditions and the kernel calculation](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
In particular these statements hold even if some \(d_{ij}<0\).
The Selmer space of an edge is zero. For a nonedge it is exactly
\(\langle a_{p_i},a_{p_j}\rangle\), on the two distinguished
singleton classes. Their separate ramification makes the whole
list of singleton classes independent. Hence the nonedge wedges
\(a_{p_i}\wedge a_{p_j}\) are linearly independent, even when
the pairs share vertices.

Apply [Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
and [Theorem H and the flag count](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
The common marked module is \(E_0[2]\) of image \(S_3\). At each
successive step the surviving planes have independent fair pairing
bits. Indeed every nonempty sum of their wedges is nonzero, so
all the corresponding nontrivial Fourier coefficients vanish
in the limit. Extra curves in the list cause no obstruction. Give
their wedges coefficient zero and sum over their finitely many
earlier histories, using the zero-extended character estimate in
Theorem H. At the first step use the restriction law of Theorem G.

On a plane a zero bit keeps both dimensions, and a one kills
both. The event that the first one occurs at step \(h\) has
probability \(2^{-h}\). To see the exact equivalence with the
valuation, let \(F_r=2^{r-1}\operatorname{Sel}_{2^r}\) in
two-Selmer. The next space is the radical of the form on \(F_r\).
Since there is no rational two-torsion, the finite-level groups
identify with the subgroups killed by the corresponding powers of
two in \(\operatorname{Sel}_{2^\infty}\). Thus the length is the
sum of the dimensions of the \(F_r\), with infinity allowed.
The first one at \(h\) gives length \(2h\), exactly two cyclic
factors of order \(2^h\), and rank zero by Kummer. Conversely a
finite length on a plane forces this stopping rule. This proves
(4), including the fixed-count version by Theorem H. For unrestricted
products the probabilities add to one. In particular vanishing
has relative density zero on this finite list.

## Keeping every subproduct at minimum corank

For any finite list of twists as above, including twists with any
number of transposition primes, allow unrestricted admissible
products. On a given curve let \(a\) be its initial two-Selmer
dimension. At each fixed depth, conditional on its earlier history
of positive limiting probability, the next form is uniform alternating
on the surviving space by Theorems G and H. This marginal statement
also holds in an enlarged list by the same zero-coefficient argument.
The dimension is nonincreasing and keeps its parity. Whenever it
exceeds one, the chance of no drop is at most \(1/2\), since that
requires the zero form.

For clarity, for \(a\ge2\) take \(\lfloor a/2\rfloor\) successive
intervals of \(r\) steps. Unless the minimum dimension \(a\bmod2\)
is reached, some interval passed without a drop while the dimension
exceeded one. Its upper limiting probability, summed over intervals,
is at most \(\lfloor a/2\rfloor 2^{-r}\). Take the conductor limit
for fixed \(r\) first, then let \(r\) grow. The eventual dimension
is the corank by the structure of the cofinitely generated Selmer
group. Thus minimum corank has relative density one. This remains
true simultaneously on any fixed finite list by a union bound,
even when the exterior squares have relations. Intersecting with
(4) preserves its positive density. This last argument uses the
unrestricted product population.

## Constructing the countable graph

The primes \(13\bmod3448\) are transpositions since
\((13/431)=-1\). Fix distinct additional transposition primes
\(r_{i,h}\) for \(i,h\ge1\), all \(3\bmod4\). They exist by the
[prime extension theorem](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
and none is a vertex label \(p_j\). Write \(A\) for the original
binary adjacency matrix. For \(i<j\) define the target
\[
 k_{ij}=\begin{cases}
 0,& A_{p_i p_j}=1,\\
 \min\big(\{j\}\cup\{1\le h<j:A_{r_{i,h},p_j}=1\}\big),& A_{p_i p_j}=0.
 \end{cases}
\]
For fixed requests take \(j\) larger than every index and requested
weight. Weight zero requires one bit. A positive weight \(k\)
requires a nonedge, then \(k-1\) zeros followed by a one on the
additional primes. These are \(\sum_i(k_i+1)\) distinct readings
on a fixed prefix of the full prime graph. Its extension density,
also in progressions, proves (2). The cutoff at \(j\) makes the
rule finite even at exceptional primes. Thus (2) is a density we
arrange, whereas (4) is a distribution over all admissible twists.

Suppose \(b_i\) have been fixed for \(i<j\). Before adjoining \(m_j\),
list both signs of all new products
\[
        \epsilon p_j\prod_{i\in T}b_i,\qquad
        T\subseteq\{1,\ldots,j-1\},\quad \epsilon\in\{1,-3\}.
\]
The prime 3 acts by a three-cycle since \(a_3(E_0)=3\). The
kernel formula therefore gives two-Selmer dimension of parity
\(1+|T|\), by even rank of an alternating matrix. Choose \(m_j\)
from the density-one minimum-corank event for this list and impose
(4) on the pairs with \(\epsilon=\delta,\ T=\{i\}\), using
\(d_{ij}=\delta m_i\). When there are no requested nonedges use
just the density-one event. The intersection has positive relative
density, so \(b_j=p_jm_j\) can exceed its predecessor. Admissibility
excludes all previous factors and 3, and gives \(m_j\equiv1\bmod8\).
No future \(p_i\) is a three-cycle. Old products remain unchanged.

This proves (3) by the ordinary comparison, including the empty
set by the two reference values. Only the two transposition factors
have nontrivial Tamagawa indices in a pair, each two. This proves
(1). Even the ordinary degree in
[(8)](HECKE_431_ORDINARY.md#the-analytic-degree) is fixed at six
for every pair. Each \(p_i\equiv5\bmod8\) generates the cyclotomic
group modulo sign, and the three-cycle factors contribute zero.

## One Fourier expansion

**Corollary (All countable integer colourings at squarefree indices).**
Let \(g=\sum c(n)q^n\) be the [fixed integral cusp form of weight
\(3/2\) and level 1724](../combinatorics/CODE_THETA.md#the-form-and-the-uniform-identity).
For the sequence with \(\delta=-3\),
\[
                       v_2(c(3b_ib_j))=1+k_{ij}.
\]
Thus every countable array of **positive** integer off-diagonal
valuations occurs on a subsequence of this one sequence. All the
read coefficients are nonzero. Even \(c(3\prod_{i\in S} b_i)\)
is nonzero for every finite even \(S\).

Indeed \(d=3\prod_{i\in S} b_i\) is squarefree and \(3\bmod4\).
For even \(S\), \((-d/431)=-1\) because 3 and the auxiliary
primes have positive sign, the vertex primes negative sign and
\((-1/431)=-1\). The squarefree identity \(c(d)^2=L(E_{-d},1)/
\Omega_{-d}\) applies. Now use (1) and (3).

## What remains on prime vertices

The unmodified graph on prime vertices already gives every zero
versus positive-or-infinite pattern. Does every finite array of
exact finite weights occur with \(D_{ij}=p_i p_j\) alone, all
\(p_i\equiv13\bmod3448\)? Even prescribing a row of exact positive
weights requires new information about moving transposition primes.
The auxiliary products in (4) instead move through three-cycle
primes. Neither (2) nor (4) asserts a geometric law for the bare
prime pairs.
