# Uniformity on unmarked hyperelliptic genus-three moduli

The cost of ordering eight branch points can exhaust the local
canonical contribution at a symmetry of the smooth configuration.
There is still a global gain. The boundary of the ordered space
already carries a big divisor. Keep its height separate from the
height of the exceptional divisors over the interior. This permits
**equality at additive places** and preserves the strict inequality
at semistable boundary contacts.

## Statement

Fix a number field \(F\) and a finite set \(S_*\) of finite places
containing those of residue characteristic at most seven. For a smooth
projective geometrically connected hyperelliptic curve \(C/F\) of
genus three put \(J=\operatorname{Jac}(C)\). Assume that at every
\(v\notin S_*\) where \(J\) is **not semistable**, \(C\) acquires
smooth proper reduction over a finite extension. Call such places
additive. We allow arbitrarily many of them.

Over an algebraic closure, send branch label \(i\) to infinity and
write \(r_j\) for the other seven coordinates. Define
\[
 h_i=\max_{a\ne i}h_{\mathbb P^5}\bigl([r_j-r_a]_{j\ne i,a}\bigr),\qquad
 h_*=\max_i h_i .
\]
These are absolute logarithmic heights. The projective tuples are
invariant under the remaining affine freedom. Maximizing over the
reference label \(a\) as well makes \(h_*\) exactly symmetric.

**Theorem (Unmarked moving witnesses and uniform image).**

There are a nonempty Zariski open \(U\) of
\(\mathcal H_3=M_{0,8}/S_8\) over \(F\) and a bound \(B\), depending
only on \(F,S_*\), with the following properties. For every such
curve with geometric moduli point in \(U\), there is a semistable
place outside \(S_*\) with geometric toric rank \(t_v=1\) or \(2\)
and geometric component group \(\Phi_v\) of order at most two.
In fact, for every fixed finite \(S\supset S_*\),
\[
 \sum_{\substack{v\notin S,\ J\ {\rm semistable}\\
                  t_v\in\{1,2\},\ |\Phi_v|\le2}}
 \frac{\log {\rm N}v}{[F:\mathbb Q]}
 \ \ge\ \frac{h_*}{20}-O_{F,S}(1).                              \tag{1}
\]
If also \(\operatorname{MT}(J)=\operatorname{GSp}_6\), then
\[
             \bar\rho_{J,p}(G_F)=\operatorname{GSp}_6(\mathbb F_p)
                    \quad\text{for every prime }p>B .
\]
No rational Weierstrass point or rational torsion is required.
The quotient conic may be nonsplit over \(F\).

We use the same inputs as the [marked theorem](ABELIAN_THREEFOLD_MOVING_WITNESSES.md#the-open-set-in-marked-moduli),
in particular the December 2026 truncated Vojta theorem and the
[threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md).
The witness assertion uses neither the Mumford–Tate assumption nor
the threefold alternative.

[Goel, Conjecture 8.1 and the discussion on p. 19](https://hexagonmath.org/pdf/2612.04096v3#page=19)
ask for symplectic containment uniformly in bounded degree and identify
the tensor obstruction in dimension three. Here the field is fixed.
[Arias-de-Reyna et al., Theorem 4.1](https://lmbp.uca.fr/~rebolledo/page-fichiers/Wine_Project2.pdf)
give congruence conditions for genus-three Jacobians over \(\mathbb Q\)
at a prescribed residual prime, using an auxiliary good fibre chosen
for that prime. Here a single place on each curve excludes the tensor
for all sufficiently large primes at once.

## The symmetric boundary

Order the eight geometric branch points over their splitting field
\(K/F\), the fixed field of the kernel of the permutation action.
It is Galois of degree at most \(8!\). A branch point splits the
quotient conic over \(K\). The ordered configuration \(z\in M_{0,8}(K)\)
satisfies \(\gamma z=\sigma_\gamma z\) for the induced relabelling,
since a change of parametrization of the conic disappears in moduli.
Taking all orderings will let us work with a single open downstairs.
Over an algebraically closed field of characteristic zero the branch
configuration determines the double cover up to isomorphism, and the
hyperelliptic pencil is unique. This is the coarse unmarked space.

We give coordinates for the stable configuration compactification
\(M=\overline M_{0,8}\) to verify the divisor and local orders used
below. Choose one temporary label at infinity. For every subset \(A\)
of at least two of the other seven labels record the projective tuple
of differences on \(A\), in
\(\mathbb P(\mathbb Q^A/\mathbb Q{\bf1})\). Take the closure in the
product. The projection \(f\) for all seven is birational onto
\(Y=\mathbb P^5\), with open complement of the 21 equalities
\(H_{ij}\) as in the marked calculation. Write \(H=\sum H_{ij}\).

**Charts.** Partition the seven labels by equality in the top
tuple. For each nonsingleton part repeat using its own tuple.
The result is a tree rooted next to infinity, with at least two
children at every internal vertex. At each vertex choose a
representative leaf recursively from its first child. Normalize
the representatives of the first two children to 0 and 1 in the
vertex tuple. The other child representatives give free position
coordinates. For each internal child \(A\) let \(t_A\) be the
difference (second minus first) of its first two representatives
in the parent coordinates. Reconstruct the positions inside that
child by
\[
                 x_{\rm parent}=b_A+t_A x_A ,
\]
where \(b_A\) is its representative position in the parent.

These parameters give an open chart. Require positions of leaves in
different children to be distinct in the tuple of their vertex.
For any subset read its tuple by restriction from the smallest vertex
containing it, which separates at least two of its leaves. This
reconstructs all projections by regular maps. Conversely the indicated
normalizations and differences are regular on the corresponding open
of the closure. The maps are inverse on the dense locus with all
\(t_A\ne0\), hence everywhere on these opens. The chosen point is
covered since restriction of a tuple to a nonconstant subtuple agrees
projectively with the recorded subtuple, by closure. This proves
smoothness (there are five parameters, since a vertex of arity
\(d\) contributes \(d-2\) positions and every nonroot vertex
with children adds one scale). It gives the normal crossings boundary \(\Delta\) with
equations \(t_A=0\). The vertices are the component lines with the
incoming flag at infinity and the children at their indicated
positions. Joining at the zero parameters gives precisely the stable
tree description. Only this projective chart model is needed.

For a split \(A\mid A^c\) take the side away from infinity, of size
\(2\le k\le6\). Its boundary divisor is denoted by \(\Delta_A\).
Indeed the stratum with only that split parametrizes independent
distinct positions on the two component lines modulo affine changes
on each, hence is irreducible. The charts show that it is dense
in the locus of that split.
For a finite place, normalize \(v(F_v^\times)=\mathbb Z\) and extend
this valuation to the ordering field. In the top tuple use primitive
differences, so their minimum valuation is zero. Then
\[
 w_{ij}=v(r_i-r_j)-\min_{l<m}v(r_l-r_m)
       =\sum_{A\supset\{i,j\}} v(t_A).                           \tag{2}
\]
Indeed each difference picks up the scale factors down to the
vertex where the leaves separate, followed by a unit. Thus \(v(t_A)\)
is the relative depth of the cluster, with zero for absent edges.
One can recover these clusters by taking the equivalence classes
of \(w_{ij}\ge s\) for successive positive thresholds \(s\).

Changing infinity to \(j\) uses \(1/(x-r_j)\), sending the old
infinity to zero. In differences this subtracts \(w_{ij}+w_{lj}\)
from \(w_{il}\), and gives \(-w_{ij}\) for the pair of \(i\) and
the old infinity, before a common shift. Add back one \(v(t_A)\)
for each \(A\ni j\). The indicator of both leaves in \(A\) is then
replaced by the indicator of both in \(A^c\) for these edges, and
all other edges are unchanged. The new minimum is zero, attained
across two children at the new root. This computation works also
with monomials times units in the charts. In each subtuple cancel
all common scale factors. Two leaves separating at its smallest
vertex give a unit difference, so the resulting map is regular,
with inverse given by the reverse change. Thus the splits and
lengths are independent of infinity and the full relabelling action
extends.

**Divisor.** At a generic \(k\)-fold collision the pullback of \(H\)
has order \(\binom{k}{2}\), and the relative canonical divisor of
\(f\) has order \(k-2\). Indeed, among the \(k-1\) transverse
differences one is the scale and the others are the scale times
free coordinates. The differential determinant gives \(k-2\)
factors. Since \(K_Y\sim_{\mathbb Q}-2H/7\) and \(f\) is an
isomorphism on the interior,
\[
 K_M+\Delta\sim_{\mathbb Q} L
   =\sum_{A\mid A^c} b_{|A|}\Delta_A,\qquad
 b_k=k-1-\tfrac27\binom{k}{2}=\frac{(k-1)(7-k)}7 .                \tag{3}
\]
Count each split once. The weights \( (5,8,9,8,5)/7 \) agree on
complementary sides. For **each** choice of infinity,
\(L\ge f^*H/21\) coefficientwise. Hence on the interior
\[
                             h_L\ge h_*-O(1).                   \tag{4}
\]
This follows from the lower bound for heights of effective divisors
away from their support, applied to finitely many presentations.
Write \(W_v=\sum b_{|A|}v(t_A)\) for the local weight. It is the
same above every place over \(v\), by the relabelling action.

## The interior contribution

**Lemma (Ordering at a smooth specialization).**

There is a smooth projective modification \(\pi:X\to M\) with
\(D=(\pi^*\Delta)_{\rm red}\) normal crossings and
\[
  K_X+D\sim_{\mathbb Q}\pi^*L+R,\qquad
  R=K_{X/M}+D-\pi^*\Delta\ \ge0 .                              \tag{5}
\]
Away from fixed model exclusions, at any place of potentially
smooth curve reduction the configuration specializes in the
interior. If its generic point avoids the modification centres,
the local weight of \(R\) at each lift is at least \(1-1/e\),
where \(e=e(K/F)\) at the place.

**Proof.** Work in residue characteristic greater than seven.
Over the local ordering field we can send a branch point to infinity
and use a septic equation. By [DDMM, Theorem 10.3(3)](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf)
potential smooth reduction excludes every cluster of size two
through six. Thus \(W_v=0\). The field \(K/F\) is tame here, and
inertia of order \(e\) acts faithfully on the labels. If \(e=1\)
there is no cost. Otherwise an inertia generator induces a
permutation \(\sigma\) fixing the reduced ordered moduli point,
because inertia acts trivially on residues.

The eight reduced points are distinct. The projective transformation
realizing \(\sigma\) is unique and of exact order \(e\). Over the
algebraic closure it is conjugate to \(x\mapsto\lambda x\) for a
primitive \(e\)-th root \(\lambda\). This follows by diagonalizing a
lift, since the order is prime to the characteristic. At most two
labels are fixed and every remaining orbit has length \(e\). With
\(m\) long orbits the fixed locus in the interior has dimension
\(m-1\). Choose the two poles, normalize them to 0 and infinity,
and choose one nonzero entry per orbit modulo simultaneous scaling.
The choices of primitive root, assignment of fixed labels and
interchange of poles are finite. Compare [Moon–Swinarski,
Definition 2.5 and Lemma 3.1(1)](https://faculty.fordham.edu/dswinarski/publications/1406.2196.pdf#page=5).
We use the dimension count for each component and take all
conjugates.

| Cycle type | Codimension on \(M\) | Cost \(1-1/e\) | Guaranteed weight of \(R\) |
|---|---:|---:|---:|
| \(1^2 2^3\) | 3 | \(1/2\) | \(2/2\) |
| \(2^4\) | 2 | \(1/2\) | \(1/2\) |
| \(1^2 3^2\) | 4 | \(2/3\) | \(3/3\) |
| \(4^2\) | 4 | \(3/4\) | \(3/4\) |
| \(1^2 6\) | 5 | \(5/6\) | \(8/6\) |
| \(1\,7\) | 5 | \(6/7\) | \(8/7\) |
| \(8\) | 5 | \(7/8\) | \(8/8\) |

For the last three rows blow up the reduced union of the isolated
fixed points in the interior. Above each such point \(a\), blow up
the reduced union of the tangent eigenlines for **all** the indicated
permutations fixing \(a\). To see that the second centre is finite,
use the tangent representation
\[
   T_a M=\left(\bigoplus_i T_{r_i}\mathbb P^1\right)
                    \big/ H^0(\mathbb P^1,T_{\mathbb P^1}).
\]
Indeed the three infinitesimal changes of coordinates inject by
evaluation, and fixing three labels gives a slice. Use the permutation
and the compensating projective map, choosing the generator up to
inversion. A long orbit contributes the regular representation, as
the product of the derivatives around the orbit is one. Fixed poles
contribute exponents \(1,-1\) respectively when present. Remove
\(0,1,-1\) for the vector fields, by the action on
\(\partial_x,x\partial_x,x^2\partial_x\). The remaining exponents
modulo \(e\) are
\[
 \begin{array}{c|c}
 6&1,2,3,4,5\\
 7&1,2,3,4,5\quad\text{up to sign}\\
 8&2,3,4,5,6 .
 \end{array}
\]
In each case there are five distinct lines fixed in
\(\mathbb P(T_aM)\) for that generator. Both centres are invariant
under relabelling and Galois. They spread as finite étale centres
after fixed exclusions. The lift after the first blowup still
satisfies \(\gamma z_1=\sigma z_1\) by uniqueness on the generic
isomorphism locus. Specializing puts it on a fixed line, regardless
of the order of the first displacement. For the two blowups
\(f_1,f_2\) with exceptional divisors \(E_1,E_2\) the relative
canonical contribution is \(4f_2^*E_1+4E_2\). Both ideals vanish
on the respective specializations and each contributes order at
least \(1/e\). The **total pullback** retains the first order even
when the strict transform is missed.

For the other rows take the closures of their interior fixed loci,
one union per type. On the model after the two blowups principalize
the product of their pulled-back ideals and the boundary ideal by
[Bierstone–Milman, Theorem 1.10](sources/bierstone-milman-resolution-9508005v2.pdf#page=7).
Each factor then becomes invertible, since locally its product
with the remaining factors is a nonzero principal ideal. This gives
\(X,D\). Include in \(D\) only the inverse image of the boundary,
with multiplicities removed. The fixed-locus tests apply after
reduction outside a fixed finite set. Indeed on the interior the
fixed schemes are equalizers of the relabellings and identity, and
their generic supports lie in the stated unions. The complementary
incidences have empty generic fibre, hence vanish after inverting
finitely many primes by constructibility. The same applies on the
first exceptional fibres. All the charts, divisor identities and
principalizations spread after such exclusions.

For a prime divisor on \(X\) with centre of codimension \(c\) on
\(M\), let \(r\) be the number of boundary components containing
the centre and \(m_i\) their orders. Its log discrepancy over smooth
\(M\) satisfies
\[
      1+\operatorname{ord} K_{X/M}\ \ge\ \sum_{i=1}^r m_i+c-r .
\]
Extend the boundary equations at the generic centre to \(c\)
parameters there. In the pullback of a volume form the differentials
contribute at least the orders of the parameters except for one
possible loss of one along the differential of a uniformizer.
The remaining \(c-r\) parameters have order at least one.
Thus (5) has coefficient at least \(c-r\) for \(r>0\), and at
least \(c-1\) for \(r=0\). Further blowups over the interior preserve
the earlier lower bounds by effectivity of the relative Jacobian
divisor. A lift reducing over a fixed locus of codimension \(c_0\)
in the interior meets a divisor above it by principalization.
That divisor has \(c\ge c_0\) even at intersections, and local
order at least \(1/e\). For these orders one may separate geometric
components over a fixed splitting extension unramified outside the
exclusions. A local equation vanishing at the reduction then has
positive valuation in \(\tfrac1e\mathbb Z\). This proves the first
four rows and (5).
\(\square\)

## Semistable contacts without a global mark

**Lemma (Small boundary weight).**

Suppose \(J\) is semistable at \(v\) of residue characteristic
greater than seven. If \(W_v=0\), then \(e=1\). If
\(0<W_v<15/14\), the only splits, recording the smaller sides
and their lengths, are as follows.

| Splits | \(W_v\) | \(t_v\) | \(\#\Phi_v\) |
|---|---:|---:|---:|
| One pair of length \(1/2\) | \(5/14\) | 1 | 1 |
| One pair of length \(1\) | \(5/7\) | 1 | 2 |
| Two disjoint pairs of length \(1/2\) each | \(5/7\) | 2 | 1 |

**Proof.** Finite unramified extensions preserve the normalization,
inertia, geometric toric rank and geometric component group. We may
split the conic this way. Indeed a diagonal ternary equation has two
coefficients of the same valuation parity, and the negative ratio
becomes a square after an unramified extension in odd residue
characteristic. We can then choose infinity off the branch locus
and use a separable octic equation. By [DDMM, Definitions 1.4–1.7
and Theorem 10.3(1)](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf)
the ramification index on the roots is at most two, every
nonsingleton cluster is invariant under inertia, and every principal
cluster has integral depth.

First suppose inertia fixes a branch point. After a further finite
unramified extension use it as infinity. For this septic all clusters
of size three through six are principal. The top has integral depth
even when it has a six-element child. In that case the distance
between the mean of the six and the remaining root has valuation
equal to the top depth, and both are inertia fixed. Thus relative
depths for sizes three through six are positive integers and those
for pairs are positive multiples of \(1/2\). If there is no collision,
subtract the mean of the seven and divide by a power of the base
uniformizer at top depth. The seven residues are distinct, forcing
trivial inertia.

By (3) a size three, four or five costs at least \(8/7\). A six
costs at least \(5/7\) and gives the complementary pair including
infinity. A pair costs at least \(5/14\). Below \(15/14\) these
give exactly the rows displayed. For the two-pair row both are
finite and disjoint. The even clusters present have odd children
and their parent also has an odd child. The geometric length
pairing is diagonal with entries twice the relative depths by
[DDMM, Theorem 9.3 and Lemma 2.22](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf).
Its rank and cokernel give the last two columns, including the
six-element case.

Now suppose inertia fixes **no** branch point. Return to the octic
over the unramified extension. The generator interchanges four
pairs. Every nonsingleton cluster has even cardinality by invariance.
For each exchanged pair \(r,r'\), consider the smallest cluster
containing both. Its depth \(v(r-r')\) is nonintegral. Indeed if
it were integral, dividing the difference by a corresponding power
of the base uniformizer would give a unit negated by inertia,
impossible on residues. Consequently this cluster cannot be
principal. Each member is a singleton child of that cluster,
since a larger child containing one would be invariant and contain
both.

A cluster of size four or six in this octic is principal. Thus an
exchanged pair either forms a twin (a cluster of size two) or
consists of two singleton children of the top. In the latter case
the top is nonprincipal. It cannot have exactly two children since
those two singletons do not exhaust the eight labels. It must
therefore have a child of size six, leaving room for only one such
pair. **At least three twins remain.**

Choose infinity at a label outside three of these twins, now over
the ordering field for the purpose of computing \(W_v\). Each
selected twin survives this change. For a twin \(r,s\), another
root \(u\) and new infinity \(j\) distinct from these, inversion
changes the difference of valuations
\(v(r-s)-v(r-u)\) to
\[
                 v(r-s)-v(r-u)+v(u-j)-v(s-j).
\]
Here letters denote root coordinates. Since \(v(s-j)=v(r-j)\)
and \(v(u-j)\ge\min(v(r-u),v(r-j))\), this is at least
\(v(r-s)-\max(v(r-u),v(r-j))>0\). All valuations lie in
\(\tfrac12\mathbb Z\). Thus each twin contributes length at
least \(1/2\) in (2), and \(W_v\ge3\cdot5/14\). No choice of
ramified mark was used to infer semistability or a component group.
\(\square\)

For example, over \(\mathbb Q_{11}\) the octic
\(\prod_{a=0}^3((x-a)^2-11)\) gives four swapped twins of relative
depth \(1/2\). The top has depth and \(\nu\) zero, so the criterion
gives semistability. The four pair splits have weight \(10/7\)
in total and the toric rank is three by DDMM, Theorem 10.3(7).
This fixed-point-free case belongs on the high-weight side.

## Separating the two heights

Let \(x\) be the unique lift of \(z\) on the isomorphism open.
Apply [OpenAI, *Vojta’s conjecture and strong Bombieri–Lang*,
11 December 2026, Theorem A (1.1)](sources/openai-vojta-2026-12-11.pdf#page=2)
over \(F\) to \((X,D)\), relative degree bound \(8!\), big line
bundle \((f\pi)^*\mathcal O_Y(1)\) and tolerance \(1/30\).
The bundle is big since the maps are birational. Outside a proper
closed subset, functoriality and (5) give
\[
 h_L(z)+h_R(x)
 \ \le\ d(K)+N_K^{(1)}(D,x)+h_*/30+O(1),\qquad
 d(K)=\frac{\log|\operatorname{disc}K|}{[K:\mathbb Q]} .         \tag{6}
\]
Indeed \(F(x)\subset K\). When passing to \(K\) the decrease in
the truncated count at each contact is covered by the increase
in the field term, since the different exponent is at least the
ramification index minus one (proof of Corollary 1.1 there).

Work in units \(\log{\rm N}v/[F:\mathbb Q]\), averaging local
orders over the places above \(v\) with weights
\([K_w:F_v]/[K:F]\). The base contribution \(d(F)\) is constant.
Outside \(S_*\) and fixed model exclusions, tameness gives relative
discriminant cost \(1-1/e\). Counting each contact once costs
\(1/e\) when the reduction is on the boundary, even at a crossing.
This uses transitivity of discriminants and
\(\sum_{w\mid v} e f_{w/v}=[K:F]\). The excluded places cost
\(O(1)\) since their number is fixed and local degrees are bounded.
For either effective divisor \(L,R\), any subsum of the nonexcluded
finite local weights in these units is bounded above by its height
plus \(O(1)\). Indeed the other model orders are nonnegative and
the local Weil functions at the excluded and infinite places are
bounded below uniformly off the support, as seen by writing the
effective divisor as the zero divisor of a section with a bounded
metric on the projective model.

At additive places there is no boundary contact. The interior
lemma pays the entire field cost from \(h_R+O(1)\), including the
equalities at \(2^4\) and \(4^2\). At semistable places with no
boundary contact the cost vanishes. At all remaining semistable
places it is one. Let \(T\) be the places of the small-weight table
outside the exclusions, and write \(\ell(T)\) for their normalized
log norm sum. At these places \(W_v\ge5/14\), so
\[
  1\le \tfrac{14}{15}W_v+\tfrac23 .
\]
At every other contact \(1\le(14/15)W_v\). Hence
\[
  d(K)+N_K^{(1)}(D,x)
      \le h_R(x)+\tfrac{14}{15}h_L(z)+\tfrac23\ell(T)+O(1).
\]
Cancel \(h_R\) in (6). The strict saving is entirely on the
boundary. By (4),
\[
 \tfrac23\ell(T)\ge h_L(z)/15-h_*/30-O(1)
                  \ge h_*/30-O(1).
\]
This proves (1), since discarding any further fixed list loses
at most its normalized log norm sum.

## The open and the image

Remove from the ordered interior the images of the exceptional
sets in (6), the modification centres and their relabellings.
The images from the projective modification are closed of dimension
at most four. The finite quotient sends their union to a proper
closed subset. For the initial exclusions, configurations without
a table place on the remaining open have bounded \(h_*\) by (1)
with the proved bound for \(T\). The ordered points have bounded
absolute degree and one projective tuple determines the ordered
configuration. Northcott therefore gives only finitely many such
points. Delete their images and conjugates as well. This gives
the asserted nonempty open over \(F\), independent of any further
finite list. Finiteness is needed only for configurations, so
arbitrarily many twists over one configuration cause no difficulty.

The [exact toric test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-exact-toric-test)
requires \(t_v-\dim_{\mathbb F_p}\Phi_v[p]\in\{0,3\}\) in the
exceptional tensor, including at \(v\mid p\). A table place violates
it for every \(p>2\). For full Mumford–Tate group the threefold
alternative now gives symplectic containment with one cutoff.
Increase the cutoff past all rational primes ramified in \(F\).
Then total ramification of
\(\mathbb Q(\zeta_p)\) at \(p\) gives
\(F\cap\mathbb Q(\zeta_p)=\mathbb Q\), so the cyclotomic multiplier
gives equality. This proves the theorem.

## Scope and evidence

This is a written deduction using the stated preprint inputs of the
marked result. The fixed-locus dimensions, tangent characters,
total exceptional pullback, semistable cases and height constants
are derived above. Independent review of this argument and of the
imported proofs remains pending.

Run `gp -fq research/arithmetic/verify_threefold_unmarked.gp` from the
repository root. The [supporting check](verify_threefold_unmarked.gp)
differentiates the relabelling in cross-ratio coordinates over
\(\mathbb Q(\zeta_e)\) using first-order series. Take one tuple per
row with orbits of \(1,\ldots,m\) and add \(0,\infty\) in that
order as needed. For every generator it checks the fixed dimension
and, in the isolated cases, all five characters. The seven-cycle
uses the opposite sign convention to the displayed list.
It also checks (3), the coefficient bound in (4) and the inversion
rule for all \(119\) splits with initial infinity 8 and all seven
new choices. The internal PARI/GP 2.15.4 run passed 18 generator
tests and 833 split/inversion cases. These finite checks supply
no premise for the general geometric or arithmetic deductions.

Uniformity on the exceptional closed subset is open here, even in
the [marked case](ABELIAN_THREEFOLD_MOVING_WITNESSES.md#evidence-and-remaining-question).
Restricting (6) to a subvariety inside its exceptional set is not
justified. The proof also gives no control of \(d(F)\) as \(F\)
varies in bounded degree, and potential good reduction of the
Jacobian alone does not ensure an interior specialization of the
curve.
