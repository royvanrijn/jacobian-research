# Uniformity on unmarked hyperelliptic genus-three moduli

A boundary contact costs one in the truncated height inequality,
including the discriminant of the field ordering the branches.
There are two ways to recover this cost geometrically. The edge
lengths contribute boundary height, and inertia moving the nodes
or the component moduli contributes relative canonical height.
At small total weight the remaining places give a direct test of
the exceptional tensor. One test uses the component group **after**
a bounded extension. The other detects an elliptic tail even when
the Jacobian has potential good reduction.

## Statement

Fix a number field \(F\) and a finite set \(S_*\) of finite places
containing those of residue characteristic at most seven. For a smooth
projective geometrically connected hyperelliptic curve \(C/F\) of
genus three put \(J=\operatorname{Jac}(C)\). We impose **no reduction
hypothesis**.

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

Assume the truncated Vojta inequality specified in (9). There is
a nonempty Zariski open \(U\) of \(\mathcal H_3=M_{0,8}/S_8\) over
\(F\), depending only on \(F,S_*\), with the following properties.
Every such curve in \(U\) has a place outside \(S_*\) of at least
one of the following types.

* **Toric.** Over a local extension of ramification index at most
  30 the Jacobian is semistable of toric rank one or two and the
  first Smith entry of its geometric monodromy pairing is at most 88.
* **Elliptic tail.** The stable branch tree has just one split,
  of type \(3+5\). Inertia fixes the five labels individually
  and acts nontrivially on the three. Up to a common sign the
  six descent eigenvalues are four copies of 1 and a primitive
  reciprocal pair of order 3, 4 or 6.

Writing \(T_C\) for these places, for every fixed finite \(S\supset S_*\)
we have
\[
 \sum_{v\in T_C\setminus S}\frac{\log {\rm N}v}{[F:\mathbb Q]}
 \ \ge\ \frac{h_*}{20}-O_{F,S}(1).                              \tag{1}
\]
Under the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
and its uniformity inputs, there is a single \(B=B(F,S_*)\) such that
for every curve in \(U\) with \(\operatorname{MT}(J)=\operatorname{GSp}_6\),
\[
             \bar\rho_{J,p}(G_F)=\operatorname{GSp}_6(\mathbb F_p)
                    \quad\text{for every prime }p>B .
\]
Taking \(S_*\) to consist of the places through seven gives \(U,B\)
depending only on \(F\). No rational Weierstrass point or rational
torsion is required. The quotient conic may be nonsplit over \(F\).
The witness assertion uses neither the Mumford–Tate assumption nor
the threefold alternative. The upstream uniformity input to that
alternative is the [uniform endomorphism-ring bound used in residual
splitting](ABELIAN_SURFACE_ADELIC_IMAGE.md#uniform-control-of-subspaces-and-maps).
For a threefold the splitting argument uses the bound in
dimension **six** on products with isogenous threefolds and
quotients of the square, over fields of bounded degree. We take
the imported results as hypotheses throughout.

There is a sharper version of (1) under the earlier hypothesis
of potentially smooth **curve** reduction at every nonsemistable
Jacobian place outside \(S_*\). Then one can count only places
already semistable over \(F_v\) with geometric toric rank one or
two and geometric component group of order at most two.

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

## Inertia at the boundary

The lower bound in (5) over a crossing needs some care. Blowing up
a boundary stratum alone adds zero to \(R\). It does make ratios of
node parameters available, and these ratios can have nontrivial
inertia characters.

At a geometric boundary specialization \(a\) of \(z\), let \(P\) be
the open stratum of its tree in \(M\), the product of the moduli
spaces of the flagged component lines. A flag is a labelled point
or a branch of a node. Fix a generator \(\gamma\) of the tame ordering inertia
and let \(\sigma\) be the relabelling with \(\gamma z=\sigma z\).
It fixes \(a\). Write \(\zeta\) for the reduction of
\(\gamma(\varpi)/\varpi\) for a local ordering uniformizer \(\varpi\).
It has order \(e\). For a pullback on differentials with eigenvalues
\(\zeta^{j_i}\), \(0\le j_i<e\), put
\(\operatorname{age}=\sum_i j_i/e\). All lower bounds below work for
every choice of generator and primitive root.

**Lemma (Boundary discrepancy).**

One can choose a single modification in (5) retaining the interior
bounds and satisfying, at every such lift outside fixed exclusions,
\[
 R_v\ \ge\ A_v :=
 \operatorname{age}(\sigma^*|\Omega^1_{P,a}\otimes\kappa(a))
       +\sum_{O}\frac{|O|-1}{2},                               \tag{6}
\]
where \(R_v\) is the local order in base valuation units, the fibres
are geometric and \(O\) runs through the orbits of internal edges.
As before we work off the generic modification centres.

**Proof.** First blow up all intersections of boundary components,
deepest first, using their strict transforms and omitting divisors.
Denote the result by \(M'\) with reduced boundary \(\Delta'\).
Locally for \(r\) crossing parameters these are the charts of
successively ordered parameters
\[
        t_{i_1}=s_1,\quad t_{i_2}=s_1s_2,\quad\ldots,\quad
        t_{i_r}=s_1\cdots s_r .
\]
Indeed the first blowup chooses \(t_{i_1}\) and divides the others
by it. Only intersections among the remaining coordinates have
strict transforms on that chart, giving the induction. Centres of
equal depth have separated by their deeper intersections. Thus the
construction is equivariant. The components through any point
correspond to a chain of subsets of the original components, hence
a stabilizer fixes each of them. The triangular change of logarithmic
differentials has determinant one, so the log cotangent bundle pulls
back isomorphically and the relative log canonical divisor is zero.

By equivariance and uniqueness of the lift on the interior, the
local point \(z'\) on \(M'\) still satisfies \(\gamma z'=\sigma z'\).
Its specialization \(a'\) is fixed by \(\sigma\). On either space the log cotangent
fibre fits into
the residue sequence with kernel the ordinary cotangent of the open
stratum and quotient the permutation space of the local boundary
components. This follows from the basis of \(d\log t_i\) and the
differentials of the stratum coordinates. On \(M'\) the quotient is
trivial as a representation. On \(M\) a cycle of length \(m\)
contributes all the \(m\)-th roots, of total age \((m-1)/2\).
Consequently \(A_v\) is exactly the age on the ordinary cotangent
of the stratum through \(a'\).

Here is how to obtain this entire age on one model. Over a fixed
number field containing the required roots of unity, work on
\(\sigma\)-invariant neighbourhoods of the fixed locus in each
invariant stratum of \(M'\). Choose regular functions \(u_i\)
on the ambient neighbourhood with
\(\sigma^*u_i=\xi_i u_i\) whose differentials restrict to a basis
for the nontrivial characters of the stratum cotangent at the fixed
point. They exist by projecting functions onto characters, using
\(e^{-1}\sum_{k=0}^{e-1}\xi_i^{-k}(\sigma^*)^k\). One may first
choose coordinates at a geometric closed point, then shrink to
preserve independence and the character ranks on the fixed stratum.
These ranks are locally constant there by the same projectors.
Take a finite cover by quasi-compactness, for every permutation
and stratum, enlarging the fixed field as necessary.

With \(b\) a local equation of \(\Delta'\), principalize the ideals
\[
                            (u_i,b^e)                            \tag{7}
\]
simultaneously. More precisely, extend each ideal by the scheme
closure of its zero subscheme from its chart. Include all conjugates
in the product, which descends to the base field. The initial
interior blowups are disjoint from the boundary. Include the
pulled-back product in the principalization used for (5), taking
the reduced inverse boundary for \(D\) as before. Each factor is
then invertible geometrically. All finitely many chart, covering,
rank and divisor conditions spread outside fixed exclusions, by
the same constructibility argument as in the interior. Work over
unramified local extensions to use these charts and coefficients.

Shrink the charts so that the \(du_i\) together with the local
boundary logarithmic differentials extend to a basis. This is
possible by their independence on the chosen stratum and the
residue sequence. For every divisor \(E\) above the
boundary in this neighbourhood the relative log Jacobian has order
at least \(\sum_i\operatorname{ord}_E u_i\). Indeed in pulling back
a log volume form, write \(du_i=u_i\,d\log u_i\). At the generic
point of \(E\) all the logarithmic factors have at most a simple
logarithmic pole, with only one normal direction. This proves the
bound with poles measured against the **reduced** boundary upstairs.
Away from that boundary (7) is the unit ideal and the discrepancy
is nonnegative. Hence \(R\) dominates the sum of the effective
divisors of the invertible ideals (7) locally. This divisor
inequality persists on the models outside the exclusions.

Extend \(\gamma\) on the unramified compositum by the identity on
the coefficient field. Its action on the ordering uniformizer still
gives \(\zeta\). Write \(\bar\xi_i=\zeta^{j_i}\).
The equality \(\gamma u_i(z')=\xi_i u_i(z')\) shows that a nonzero
value of valuation \(n/e\) has \(n\equiv j_i\bmod e\), by dividing
out \(\varpi^n\) and reducing. Also \(e\,v(b(z'))\ge1\). Thus the
order of (7) is at least \(j_i/e\), even if \(u_i(z')=0\).
Summing proves (6).
\(\square\)

## Classifying a boundary contact

Read the stable labelled tree and its lengths from (2). Inertia
permutes the labels and hence the splits. The component maps are
determined by the flags since there are at least three on each
line. At a vertex in an orbit of length \(m\), the return map
\(\sigma^m\) is either the identity or fixes at most two flags
and acts freely on the rest, by the same diagonalization as in
the interior. The cotangent characters are computed on the flags
modulo vector fields as above. For an orbit of vertices take all
\(m\)-th roots of each return eigenvalue, since the maps cycle
the summands. This gives (6) directly from the decorated tree.

Let \(t\) be the potential toric rank. Rooting at a geometric
branch gives a septic with odd top. By [DDMM, Theorem 10.3(6)–(8)](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf#page=55),
\(t\) counts the even clusters having an odd child. In particular
\(t=0\) exactly when all splits are odd. Also \(t=3\) exactly when
every vertex has at most two odd flags, counting a leaf as odd and
a node by the parity of the split. Indeed a cluster of odd size
has an odd number of odd children and the incoming flag is odd,
including the root flag at infinity. For even size the incoming
flag is even.

**Descent spectrum for any tree.** For clarity, the following
orbit rule also covers trees where the height or rank alone suffices.
The labelled tree by itself omits the quadratic twist. Use an octic
over an unramified extension splitting the conic as in the
[semistable calculation](#semistable-contacts-without-a-global-mark),
with leading coefficient \(c\), top cluster \(\mathcal R\), depths
\(d_s\) and a tame generator \(g\) mapping to the ordering generator.
Use the depths in base units, before normalizing the top. With
\(I\) inertia and \(I_s\) the stabilizer, put \(m_s=[I:I_s]\).
Apply [DDMM, Definitions 1.4, 1.11–1.12, Notation 1.18 and Theorem 10.1](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf#page=54)
on an auxiliary Tate module away from the residue characteristic.
The following operations on spectra count multiplicities.

* For each orbit of even clusters with an odd child, including the
  top if eligible, take all \(m_s\)-th roots of
  \(\epsilon_s(g^{m_s})\). Delete the one entry \(\epsilon_{\mathcal R}(g)\)
  from the sum. This is the toric spectrum. Here for even \(s\)
  the sign is the reduction of \(g^{m_s}(\theta_{s^*})/\theta_{s^*}\),
  with \(\theta_u^2=c\prod_{r\notin u}(z_u-r)\) for a centre \(z_u\).
  Ascend from \(s\) to the first cluster whose parent has an odd
  child, stopping at the top if necessary. This gives \(s^*\),
  except that a cotwin uses its size-six child.
* For each orbit of principal clusters having an odd child, let
  \(Q_s\) be the set of odd children. A principal cluster has size
  at least three, excluding a cluster with a size-six child and
  the even top with just two children. Take the permutation
  spectrum of \(g^{m_s}\) on \(Q_s\), delete one 1 and multiply
  by a primitive root of order the prime-to-residue-characteristic
  part of the denominator of
  \[
       \frac{m_s}{2}\left(v(c)+|Q_s|d_s+\sum_{r\notin s}d_{s\wedge r}\right).
  \]
  Here \(s\wedge r\) is the smallest cluster containing both.
  For even \(s\) delete one \(\epsilon_s(g^{m_s})\) from this
  twisted spectrum. Take all \(m_s\)-th roots of each remaining
  entry. The union gives the abelian spectrum.

The orbit rule follows by restricting the induced modules to
inertia and cycling the summands. For an octic the subtraction
cancels the top summand when the top has an odd child, and
accounts for the relation in toric homology otherwise. The
full descent spectrum takes the toric list twice and the
abelian list once. Indeed the cyclotomic twist on the auxiliary
module is trivial on inertia, and the finite spectra are reciprocal.
For a septic with inertia-fixed infinity we will use just the
abelian formula for two odd principal clusters.

**Lemma (Boundary alternatives).**

At every nonexcluded contact with \(W_v>0\), either
\[
                        1\le A_v+\tfrac{14}{15}W_v                \tag{8}
\]
or it is a witness in (1). In fact with \(0<W_v<15/14\) one
can take as witnesses all rank-one and rank-two cases and all
single odd splits with inertia acting only on the triple and
nontrivially there.

**Proof.** We need only consider \(W_v<15/14\). The order \(e\)
of a permutation of eight labels is at most 15. Indeed a part of
size at least five leaves at most three labels and gives maximum
lcm \(5\cdot3\), while parts of size at most four give lcm at
most 12. Every present edge has length at least \(1/e\).

**Ranks one and two.** Over the local ordering field use a septic
and then a ramified quadratic extension. The roots are rational,
and all depths and the leading valuation in the new normalization
are even. This gives semistability by DDMM, Definition 1.7 and
Theorem 10.3(1), with ramification index \(2e\le30\) over the
base. As \(b_k\ge5/7\), the sum of relative depths of the proper
nontop clusters in this normalization is
\[
              2e\sum_A v(t_A)<2e\cdot\tfrac32\le45 .
\]
By [DDMM, Theorem 9.3(2)–(3) and Lemma 2.22](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf#page=53)
the odd top gives a free loop basis without a relation. Each
diagonal entry is twice the depth difference from the parent of
\(s^*\) down to \(s\), hence at most \(2\cdot44=88\). The positive
first Smith entry divides every entry. The formula uses depths
over the semistable field, with
\(s^*\) the first ancestor as above, including \(s\) itself.
One can apply the pairing theorem over that field with trivial
further extension. This proves the toric assertion without a
restriction on the original inertia.

**Rank three.** There are at least three internal edges by the
rank formula. The kernel of the action on internal edges has
exponent at most two. Fixing every edge fixes every vertex, since
adjacent edges have a unique common vertex and one can continue
outwards. At each vertex at most two flags are leaves, by the
odd-flag criterion. Thus the remaining permutations on labels
are disjoint transpositions. The following cases exhaust the
action on edges.

| Edge permutation | Bound | Contribution to (8) |
|---|---|---|
| Identity | \(e\le2\) | \(W_v\ge3\cdot5/14\) |
| A single transposition | \(e\le4\) by squaring | \(A_v\ge1/2,\ W_v\ge15/28\) |
| A cycle of length at least three or at least two transpositions | Any \(e\) | \(A_v\ge1\) |

In the middle row the two lower bounds give **exactly one** in
(8). Omitting the node ratios from (6) would lose this argument.

**Rank zero, two splits.** Every odd split cuts off a triple.
Two distinct compatible triples must be disjoint, so there
are at most two. With two there are three four-flag lines, the
middle one carrying the two remaining labels. If the end vertices
are exchanged, the two edges contribute \(1/2\) to (6), and the
two end cotangent lines contribute at least \(1/2\), since their
eigenvalues are opposite. Otherwise the three actions have orders
\(h_1,h_2\in\{1,2,3\}\) at the ends and \(h_0\in\{1,2\}\) in the
middle. Their lcm is \(e\). If \(e\le2\), then \(W_v\ge16/(7e)\)
suffices. For \(e=3\) at least one end contributes \(1/3\) or
more, giving \(1/3+32/45>1\) after adding the boundary term.
For \(e=6\) there must also be an involution, contributing \(1/2\),
and \(1/3+1/2+16/45>1\). Here each nontrivial action fixes an
incident node and acts faithfully on the one-dimensional moduli
tangent. Indeed on four flags it is a transposition or a three-cycle,
with the nontrivial remaining character given by the flag calculation.

**Rank zero, one split.** The line with five labels also has the
fixed node. If its action is nontrivial the only possibilities
are the following. Record exponents relative to a primitive root
of the indicated order, allowing every primitive choice.

| Order | Cycles on the six flags | Moduli exponents | Minimum age |
|---:|---|---|---:|
| 2 | \(1^2 2^2\) | \(0,1,1\) | \(1\) |
| 4 | \(1^2 4\) | \(1,2,3\) | \(3/2\) |
| 5 | \(1\,5\) | \(1,2,3\) up to sign | \(6/5\) |

Indeed one fixed pole is the node. Apply the regular-orbit and
vector-field subtraction from the interior proof. This gives (8)
even if the other line moves too. If both actions are trivial,
\(e=1\) and \(W_v\ge8/7\).

It remains to compute the spectrum when the five labels are fixed
and the triple moves. After an unramified extension choose one
of the five as infinity. In the septic let \(d\) be the top
depth and \(\delta\) the relative depth of the triple. The
four finite outside roots are fixed and separated at depth \(d\),
so \(d\in\mathbb Z\). For a transposition on the triple,
\(\delta\) has denominator two, and for a three-cycle it has
denominator three. Indeed all differences in that triple have
valuation \(d+\delta\). If integral, subtracting its inertia-fixed
mean and scaling by a base uniformizer power would separate the
three residues and force trivial action. The denominators divide
the respective prime orders.

Inertia fixes all five odd children of the top individually.
The three odd children of the triple are its singletons. In the abelian formula
the two twists have parameters
\[
 \lambda_{\rm top}=\tfrac12(v(c)+5d),\qquad
 \lambda_{\rm tail}=\tfrac12(v(c)+7d+3\delta).
\]
Thus the top gives four copies of the same sign. Remove that
sign from all six entries. A transposition leaves \(1,-1\)
before its relative twist of order four, giving the primitive
fourth roots. A three-cycle leaves the primitive cube roots, with
relative twist \(+1\) or \(-1\) according as \(3\delta\) is even
or odd. This proves the elliptic-tail assertion and completes
the cases.
\(\square\)

For example, over \(\mathbb Q_{11}\) take
\[
 y^2=(x^3-11^a)\prod_{j=1}^4(x-j),\qquad a=1,2.
\]
The three small roots separate at depth \(a/3\), the remaining
finite roots at depth zero. The top sign is positive and the
primitive pair has order six for \(a=1\) and three for \(a=2\).
A triple \(0,\pm\sqrt{11}\) instead gives order four. These
examples have the same single split. The length and the lift
of the projective action matter.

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
bundle \((f\pi)^*\mathcal O_Y(1)\) and tolerance \(1/60\).
The bundle is big since the maps are birational. Outside a proper
closed subset, functoriality and (5) give
\[
 h_L(z)+h_R(x)
 \ \le\ d(K)+N_K^{(1)}(D,x)+h_*/60+O(1),\qquad
 d(K)=\frac{\log|\operatorname{disc}K|}{[K:\mathbb Q]} .         \tag{9}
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

At an interior specialization the first lemma pays the entire
field cost from \(R_v\), including the equalities at \(2^4\) and
\(4^2\). Indeed \(W_v=0\) gives potential smooth reduction by the
same septic criterion. At every boundary contact the cost is one,
regardless of semistability. Let \(T\) consist of the small contacts
specified in the boundary alternatives lemma outside the exclusions,
namely those with \(0<W_v<15/14\) of rank one or two or with just
the moving triple. Write \(\ell(T)\) for their normalized log norm
sum. By (6) and (8) the boundary cost satisfies
\[
            1\le R_v+\tfrac{14}{15}W_v+{\bf1}_{v\in T}.
\]
This holds at each lift. Summing **once** over both kinds of
specialization gives
\[
  d(K)+N_K^{(1)}(D,x)
      \le h_R(x)+\tfrac{14}{15}h_L(z)+\ell(T)+O(1).
\]
Cancel \(h_R\) in (9). By (4),
\[
 \ell(T)\ge h_L(z)/15-h_*/60-O(1)\ge h_*/20-O(1).
\]
This proves (1), since \(T\subset T_C\) and discarding any further
fixed list loses at most its normalized log norm sum. Under the
earlier potential smooth reduction hypothesis, all boundary contacts
here are semistable over \(F_v\). The small-weight table then
applies to all of \(T\), proving the sharper version.

## The open and the image

Remove from the ordered interior the images of the exceptional
sets in (9), the modification centres and their relabellings.
The images from the projective modification are closed of dimension
at most four. The finite quotient sends their union to a proper
closed subset. For the initial exclusions, configurations without
a place in \(T\) on the remaining open have bounded \(h_*\) by
the estimate for \(\ell(T)\). The ordered points have bounded
absolute degree and one projective tuple determines the ordered
configuration. Northcott therefore gives only finitely many such
points. Delete their images and conjugates as well. This gives
the asserted nonempty open over \(F\), independent of any further
finite list. Finiteness is needed only for configurations, so
arbitrarily many twists over one configuration cause no difficulty.

For a toric witness apply the
[exact toric test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-exact-toric-test)
over the extension of semistability. In an exceptional tensor
\(t-\dim_{\mathbb F_p}\Phi[p]\) there must be zero or three.
For \(p>88\) the first Smith entry is prime to \(p\), so this
number is between one and two. The test applies even at \(v\mid p\)
after increasing the cutoff past \(90[F:\mathbb Q]+1\), since the
absolute ramification index there is at most \(30[F:\mathbb Q]\).
Only the first entry needs to survive.

For an elliptic-tail witness the
[reduction-type test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#reading-a-reduction-type)
and [tame descent at the residual prime](ABELIAN_THREEFOLD_TENSOR_TESTS.md#recovering-the-same-orders-at-the-residual-prime)
require the six descent entries, in \(\mathbb Q/\mathbb Z\), to be
\[
                         \pm x,\quad\pm(x+y),\quad\pm(x-y).
\]
At \(v\mid p\) this uses the auxiliary two-dimensional descent
factor, without identifying descent with generic \(p\)-torsion
inertia. A common sign is absorbed into \(x\). Four copies of
1 force two of \(x,x+y,x-y\) to vanish. If \(x=0\) all vanish,
and otherwise \(x=y=1/2\), giving the remaining pair of order two.
Neither permits a primitive pair of order 3, 4 or 6.

Both exclusions hold uniformly, including when a witness lies over
the prime being tested. For full Mumford–Tate group the threefold
alternative therefore gives symplectic containment with one cutoff.
Increase the cutoff past all rational primes ramified in \(F\).
Then total ramification of
\(\mathbb Q(\zeta_p)\) at \(p\) gives
\(F\cap\mathbb Q(\zeta_p)=\mathbb Q\), so the cyclotomic multiplier
gives equality. This proves the theorem.

## Scope and evidence

This is a written deduction using the stated preprint inputs of the
marked result. The height deduction assumes the stated truncated
inequality. The image deduction also uses the threefold alternative,
the toric test and tame descent with their stated input limits.
Independent review of this argument and of the imported proofs
remains pending.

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
tests and 833 split/inversion cases.

For the boundary the same run gave the following counts. The
last column sums stabilizer sizes on one representative per shape.

| Potential rank | Shapes | Labelled trees | Stabilizer elements |
|---:|---:|---:|---:|
| 0 | 2 | 336 | 864 |
| 1 | 8 | 3591 | 3288 |
| 2 | 11 | 14280 | 724 |
| 3 | 10 | 21000 | 736 |

The checker starts with no split and adds one compatible mask at
a time through five edges. Deleting any edge gives a tree from
the preceding level, so extending one representative per orbit
suffices. It uses all \(8!\) permutations to identify the resulting
orbits and count stabilizers. It checks the rank against the sum
of component genera, and tests (8) at ranks zero and three using
the least edge lengths \(1/e\). At rank zero it discards impossible
six-flag cycles and separates the five nonidentity permutations of
an isolated triple. At rank three it allows all tree automorphisms.
The four- and six-flag age bounds are also checked by cross ratios.
Both common signs for orders 3, 4 and 6 fail all \(12^2\) tensor
choices in twelfths as required. This grid suffices since the
entries recover \(x\) and \(y\) by subtraction. Order two passes
as a control. Removing the edge-orbit term in a test copy made
the exchanged-triples check fail. These are internal finite checks.
The discrepancy, spectrum, base change and height arguments are
written proofs.

Uniformity on the exceptional closed subset is open here, even in
the [marked case](ABELIAN_THREEFOLD_MOVING_WITNESSES.md#evidence-and-remaining-question).
Restricting (9) to a subvariety inside its exceptional set is not
justified. The proof also gives no control of \(d(F)\) as \(F\)
varies in bounded degree, and potential good reduction of the
Jacobian alone does not ensure an interior specialization of the
curve.
