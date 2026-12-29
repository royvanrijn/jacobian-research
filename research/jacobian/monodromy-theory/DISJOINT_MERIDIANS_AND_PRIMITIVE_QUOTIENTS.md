# Disjoint meridians and primitive quotients of plane Keller monodromy

Let \(F\) be a complex polynomial plane map with nonzero constant
Jacobian. Let \(G\) be the geometric monodromy on the \(N>1\) sheets
\(\Omega\) of the full finite target normalization \(W\) in the source
field. We use its **ramified** target curves. Other components of the
nonproperness locus do not give nonidentity meridians.

A collision of two analytic branches on the target gives two nonidentity
permutations with disjoint supports. The point that allows a classification
argument is that **each** generating meridian has such a partner, even
after passing to blocks and discarding the curves that act trivially.
The intermediate surface need never have an open affine plane.

## Meridians after passage to blocks

**Theorem M1.** Take any \(G\)-invariant partition of \(\Omega\)
into \(q>1\) blocks, allowing singleton blocks. Write \(G_Y\) for the
induced group on the set \(Y\) of blocks, and keep just the curves
\(B_i\) with nonidentity projected meridians. The projected meridians
and their conjugates generate \(G_Y\). If they move \(s_i\) blocks, then
\[
                        \sum_i s_i\le q-1 .
\]
For each retained meridian there is a second meridian, possibly a
conjugate around the same curve, with nonempty disjoint support on
\(Y\). The lifts can be chosen to be meridians with disjoint supports
on \(\Omega\) as well.

Use [Orevkov, Lemmas 2.1, 3.1 and 4.2](sources/orevkov-three-sheet-author-1987.pdf)
and the [refined identity](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#the-weighted-boundary-identity).
The omitted primes are disjoint in \(W\), and each has a single
analytic branch at each of its points. Indeed each connected affine
boundary chain has one dicritical end, and the contracted part meets
it in just one point. All branching is on these primes, since the
original plane is étale. Each target component has affine-line
normalization. A generic meridian moves
\(c_i=\sum_{E\to B_i,\ e_E>1}e_E d_E\) original sheets, with normal
index \(e_E\) and residue degree \(d_E\). Each moved block costs its
whole size. Thus
\[
 (N/q)\sum_i s_i\le\sum_i c_i
 \le\sum_E(e_Ed_E+\delta_E)=N-1,
 \qquad \delta_E=\sum_{z\in E^\nu}(\mu_z-e_Ea_z)\ge0 .
\]
Here \(\mu_z\) is local finite degree at the corresponding point
and \(a_z\) is local degree on the curve normalizations. Each term in
the excess is nonnegative.

The block representation factors through the complement of the retained
curves. Filling in a deleted curve kills precisely the normal closure of
its meridians, by perturbing paths and spanning homotopies away from the
finite singular set and transversely to the smooth strata. Applying the
same argument to all curves gives normal generation since the plane is
simply connected. In particular at least one curve is retained.

At a value with two distinct retained analytic branches, take a small
ball and split its finite inverse image into neighborhoods of the fibre
points. In each neighborhood there is at most one ramification divisor
germ, and its image belongs to just one analytic branch. By
[purity](https://stacks.math.columbia.edu/tag/0BMB) there is no
additional isolated branching. Meridians of the two branches with paths
in the ball thus move disjoint sets of sheets. This applies also to
tangent branches and singular germs. Their projections have disjoint
supports because moving a block moves every sheet in it. A common path
to the global base point and simultaneous conjugation give the assertion
for any chosen representative.

It remains to find such a value for each retained curve. If its
normalization is noninjective we are done. Otherwise it is a finite
bijection from the affine line and hence a homeomorphism. By
[Gurjar–Miyanishi, Theorem 2](sources/gurjar-miyanishi-contractible-curves-1996.pdf)
it has equation \(u^m=v^n\) in polynomial coordinates with coprime
\(m,n\). Both exceed one by
[Chau's component remark, p. 43](../affine-complements/sources/global-boundary-topology/chau-2003-two-remarks.pdf),
since a ramified curve is a nonproperness component. Every other
retained curve must meet it. Otherwise its polynomial parametrization
would give \(u(t)^m-v(t)^n\) a nonzero constant value. Both polynomials
would be nonconstant and coprime. Differentiating gives
\(u^{m-1}\mid v'\) and \(v^{n-1}\mid u'\), incompatible in degree.

Finally suppose this injectively normalized curve is the **only**
retained curve. The complement of its germ at \(0\) surjects on the
global complement group by the positive dilations
\((u,v)\mapsto(r^nu,r^mv)\). The local projected image would have to
be transitive. Sum the local degrees in \(W\) over \(0\) at points on
ramified primes dominating this curve. For each such \(E\) the sum of
the \(a_z\) is \(d_E\), since there is just one normalization point
above \(0\). Thus the degree consumed is at most
\(\sum_{E\to B,\ e_E>1}(e_Ed_E+\delta_E)\le N-1\).
There is another local sheet neighborhood, where meridians of this
curve act trivially. Even if discarded curves meet the ball, the
local group on the retained complement is normally generated by
meridians of this curve. Each conjugating path can be perturbed off
the discarded curves, and the lifted local action preserves each
sheet neighborhood. Consequently all these conjugates fix a common
sheet in the remaining neighborhood and hence its block. This
contradicts transitivity on \(q>1\) blocks. The degree estimate here
is on \(W\), with no multiplicity formula assumed on a block cover.

## Primitive and almost simple groups

**Theorem M2.** If the action on \(Y\) is primitive, its image is one of
the following groups in the indicated action.

* \(S_q\) with \(q\ge4\), or \(A_q\) with \(q\ge6\), on the \(q\) letters.
* An affine group on \(q=2^a\), \(a\ge3\), containing all translations,
  with irreducible linear stabilizer generated by transvections.
  There is exactly one retained curve. A meridian fixes an affine
  hyperplane pointwise and interchanges \(q/4\) pairs. The curve has a
  self-identification, and the original meridian moves exactly \(N/2\)
  sheets. These conclusions on the projected permutation need not
  determine the lengths of its cycles upstairs.

We use [Guralnick–Perkinson, arXiv v2, Theorem 2.17](https://arxiv.org/pdf/math/0503015v2),
including its classification input. In their terminology the product of
the two disjoint nonidentity elements in M1 is decomposable. This rules
out alternative (1). In the product action of alternative (3) on
\(d^t\) strings with \(d\ge5,\ t\ge2\), a nontrivial coordinate
permutation, even with letter permutations attached, fixes at most
\(d^{t-1}\) strings. A nontrivial element of the base moves at least
\(2d^{t-1}\) strings. Thus no element permuting coordinates nontrivially
admits a disjoint partner. By M1 all generators lie in the base.
Preserving each coordinate partition contradicts primitivity.
Alternative (2) gives the first row.

In alternative (4) a nonidentity affine permutation fixes at most
half the points. M1 forces equality for both partners, with complementary
supports. Moving the origin to a fixed point gives an invertible linear
map differing from the identity by rank one over \(\mathbb F_2\), hence a
transvection. Normal generation projects to generation of the linear
part by such maps. Two retained curves would spend at least \(q\)
blocks, so there is just one. By the proof of M1 it has a collision.
There the two conjugate meridians move at least \(N/2\) original sheets
each and are disjoint. Both must attain equality. In particular the
original meridian acts trivially within every block it fixes.

**Theorem M3.** If \(G\) is almost simple, then \(G=S_N\) or
\(G=A_N\) in its action on the original sheets. In particular no
nontrivial intermediate field occurs in this case.

Here almost simple means \(S\le G\le\operatorname{Aut}(S)\) for a
nonabelian simple group \(S\) identified with its inner automorphisms.
Choose a primitive block action, which exists by taking a maximal
proper subgroup containing a sheet stabilizer. If its kernel is
nontrivial it contains \(S\), since any normal subgroup meeting \(S\)
trivially centralizes it and \(C_G(S)=1\). Then \(S\) acts faithfully on
each block. Indeed its kernel on that block is normal in \(S\), and
trivial action there would imply trivial action on every block by
transitivity and normality. By M1 choose two disjoint meridians moving
blocks. The second fixes pointwise a block moved by the first. Its
commutators with \(S\) belong to \(S\) and fix that block pointwise,
so are trivial. This contradicts \(C_G(S)=1\).

The block action is now faithful, so M2 gives \(A_q\) or \(S_q\)
with \(q\ge5\). For a block \(D\) moved by the first meridian, the
kernel of its setwise stabilizer on \(D\) contains the second
meridian. This is a nontrivial normal subgroup of \(A_{q-1}\) or
\(S_{q-1}\). For \(q\ge6\) it contains \(A_{q-1}\). For \(q=5\) the
only extra possibility in \(S_4\) is the normal Klein four, whose
nonidentity elements move all four other blocks. That is impossible
since the second meridian fixes at least two blocks. Thus the original
sheet stabilizer contains \(A_{q-1}\). The only possible proper
refinement would be \(G=S_q\) acting on cosets of \(A_{q-1}\).
Odd elements fix no coset there, whereas every meridian has a fixed
sheet and they generate \(G\). This excludes the refinement. The result
concerns the permutation image, including at degree six where an
abstract identification can involve an outer automorphism.

## Consequences for alternating groups and traces

**Corollary M4.** Every faithful transitive action of abstract \(A_5\)
is excluded. More generally, an abstract alternating group \(A_m\),
\(m\ge5\), can occur only with \(m=N\ge6\) and full image \(A_N\).
The almost simple restriction and the alternating exclusion also hold
for the associated commutative maps of complex positional Weyl
endomorphisms in rank two, and for complex four-variable Keller
gradients under the retained structural alternative.

For \(m\ge5\) simplicity rules out the symmetric option in M3 and
orders then force \(m=N\). On five letters two nonidentity even
permutations cannot have disjoint supports. There is also a short
proof for \(A_5\) independent of classification. In a transitive
action on \(A_5/H\), the fixed fraction of \(x\) is
\(|x^{A_5}\cap H|/|x^{A_5}|\) by counting conjugators. An action of
degree below five cannot be faithful, and in degree five the image
is the index-two subgroup of \(S_5\). For larger degrees
\(|H|\le10\). The nonidentity classes have sizes \(15,20,12,12\)
for orders \(2,3,5,5\), by their centralizers. The order-three
fraction is strictly below half. A subgroup of order at most ten
contains at most one subgroup of order five by Sylow, so has at most
four elements of order five. To have eight involutions would require
order ten by divisibility into sixty, but such a subgroup already has
four elements of order five. Thus all nonidentity elements move more
than half the points, contradicting M1. Even the older support count
suffices here. Two branch curves would exceed the budget and a
[sole one moves at most half](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#the-sole-branch-curve-and-its-normalization).

The [product identifications](COTANGENT_MONODROMY_TRANSFER.md#hessian-gradients-and-weyl-position-assignments)
preserve the geometric permutation action. The gradient direction
uses the reduction of a noninvertible gradient to the displayed
product there. The positional direction uses the ordered first-order
momentum images. Neither assertion concerns arbitrary Weyl
endomorphisms. Together with the [separate \(A_4\) exclusion](PLANE_A4_MONODROMY_EXCLUSION.md)
and the fixed-sheet condition excluding regular cyclic actions,
this reduces the nontrivial alternating realization question to
natural \(A_N\) for \(N\ge6\). The
[six-sheet census](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md)
requires one 3-cycle curve at \(N=6\). The separate
[coupled slice exclusion](PLANE_COUPLED_SLICE_ROTATION.md#closing-six-sheets)
raises the minimum for actual maps to seven original sheets. It
does not exclude six blocks in a larger action. Accepting
[Jaswal v1, Corollary 1.2](sources/jaswal-hexagon-2612.01596v1.pdf)
would give at least nine sheets for the alternating case and sixteen
for primitive affine monodromy, whose next possible degree is a
power of two. These last bounds remain conditional.
The source audit for the reported all-group degree-five theorem is
separate from both proofs for \(A_5\).

**Proposition M5.** Suppose all finite ramification indices of \(W\)
are odd. Then every primitive block action of a noninvertible map is
natural alternating on at least six blocks. In particular, automatic
cubic trace regularity in the all-odd case is equivalent to excluding
such maps with an alternating primitive block action. This exclusion
allows nontrivial kernels on blocks.

Indeed the projected meridians have odd order, so generate an even
group and cannot be the affine transvections of M2. A noninvertible
map has \(N>1\) by [the degree-one argument](COTANGENT_MONODROMY_TRANSFER.md)
and hence has at least one primitive block action. Conversely a
nontrivial action precludes inversion. In the all-odd case
[trace self-duality and polarization](../../hessian/hc4-triangular-graphs/TRACE_LINKING_HALF_RAMIFICATION_AND_CUBIC_MULTIPLICATION.md)
identify inversion with regularity of all cubic traces on the
half-ramification lattice. This proves the equivalence.

In the notation of the [even moment test, equations (5)–(7)](../../hessian/hc4-triangular-graphs/EVEN_MOMENT_LATTICES_AND_SIXTH_MOMENT_TRACE_TEST.md),
the length of the \(T_2\) Gram defect at a branch curve is the sum
of the residue degrees at its even-index primes. Each such prime
contributes that many even cycles to a meridian. Thus the meridian
sign is \((-1)^{\text{length}}\). Perfection of \(T_2\) for every
actual map, together with the all-odd cubic statement, would prove
plane inversion. An even length can be positive. In particular
excluding alternating groups on the original sheets alone leaves
both the block kernel and the distinction between sign and zero defect
to be addressed.

## Half the sheets moved by transpositions

**Proposition M6.** Suppose \(N=4t\) with \(t\ge2\) and the only
ramified curve has a meridian consisting of \(t\) transpositions.
This includes primitive affine actions on the original \(2^a\) sheets
with \(a\ge3\). Then \(W\) is smooth.
The unique ramified curve \(B\) has exactly \(t\) ramified primes,
all of index two and residue degree one. There are just two possible
profiles for its affine analytic branches.

| Singular analytic branches | Unramified omitted primes |
|---|---:|
| None | \(2t-1\) |
| One ordinary cusp, alone at its value | \(t-1\) |

All self-identifications have exactly two smooth branches, with no
transversality assumption. The generic \(T_2\) defect length on
\(B\) is \(t\), positive and even in the affine case. These are necessary conditions.

For a primitive affine action over a prime field the fixed fraction
of a nonidentity element is at most the reciprocal of the prime.
M1 thus forces characteristic two. In degree at least eight its
fixed-point argument, as in M2, gives one curve with
\(t\) transpositions. The
[index-two endpoint and local power-map results](KELLER_BOUNDARY_CUSP_PROFILES_AND_OREVKOV_INVARIANT.md)
give smoothness at the ramified primes. At unramified omitted primes
the germs are étale, so \(W\) is smooth throughout. The following
local calculation explains why residue degrees cannot absorb any
of the transpositions. At each point of an index-two prime the
determinant has a simple zero, hence the differential has rank one.
Use analytic coordinates \((x,v)\mapsto(x,f(x,v))\). When the
critical curve is transverse to the kernel its image is immersed
and its local finite degree is two. Otherwise write the smooth
critical curve as \(x=v^m\) after reparametrization. The restriction
of \(x\) to it cannot be constant since \(f_v\) vanishes there and
the map is finite. Thus \(m\ge2\), and \(f_v=(x-v^m)\epsilon\)
with \(\epsilon(0,0)\ne0\). The local degree is \(m+1\). After
subtracting \(f(x,0)\), the image orders are \(m,m+1\), the latter
coefficient being \(\epsilon(0,0)m/(m+1)\) by integration. Coprimality
forces local degree one on the normalizations.

The map of affine-line normalizations has no finite ramification
and is therefore linear. There are exactly \(t\) ramified primes,
each traversing the whole normalization once. At any singular
analytic branch of multiplicity \(m\), all \(t\) contribute the
same excess \(m-1\) each. Unramified omitted primes have
[degree one](../../hessian/hc4-triangular-graphs/UNRAMIFIED_BOUNDARY_RESIDUE_DEGREE_AND_TARGET_NORMALIZATION.md)
and zero excess. With \(k\) their number, M1's original identity gives
\[
           k+t\sum_{\text{singular branches}}(m-1)=2t-1.
\]
Only the two rows are possible. Orders \(2,3\) give the ordinary
cusp by removing the even terms and rescaling the odd part by a unit.
At a self-identification two branches already cost \(2t+2t=N\),
so neither can be singular. The defect assertion follows from the
\(T_2\) length formula. Here unramified omitted primes exist in both
rows, so the [common source coordinate bounds](../../hessian/hc4-triangular-graphs/RAMIFIED_FOLD_VALUATIONS_AND_COMMON_COORDINATE_POLES.md)
apply, with their additional polarity tests still required.

**Theorem M7.** Under M6 every polynomial target coordinate has
composite degree at least six on \(B^\nu\), and at least \(a+1\)
in the primitive affine case on \(2^a\) sheets. In every
polynomial target frame the ordinary degree of \(B\) is at least
eight.

For width \(w\) the [directional cost](KELLER_DIRECTIONAL_RAMIFICATION_AND_POLAR_ENDS.md)
is \(tw\), at least \(N+1\) by the
[smooth polar bound](KELLER_SMOOTH_NORMALIZATION_POLAR_BOUNDARY.md).
Hence \(w\ge5\). The \(w\) transverse meridians generate by the
punctured-line argument. In the primitive affine case each acts as
\(z\mapsto z+(\lambda(z)+b)v\) with \(v,\lambda\ne0\) and
\(\lambda(v)=0\). The linear parts generate the irreducible
stabilizer, so the functionals span the dual space, since a common
nonzero kernel vector would be fixed. With just \(a\) generators the
independent affine equations \(\lambda(z)=b\) have a common solution,
contradicting transitivity. Therefore \(w\ge a+1\). This last argument
also applies to the width of the sole retained curve in an affine
primitive **quotient**, using the punctured line for the retained
curve alone.

If every branch is immersed, the
[immersed sole-branch theorem](KELLER_IMMERSED_SOLE_BRANCH_PROJECTION.md)
gives compositeness. For the other row we detail the application of
the [ordinary-cusp deformation](KELLER_WIDTH_FIVE_ALTERNATING_ORDINARY_CUSP_EXCLUSION.md).
Suppose two coordinate widths \(n,d\) are coprime, choosing \(n\)
odd. They are at least five. Put the cusp parameter at zero. In the
space of polynomial pairs of those degrees with first derivatives
zero there and independent second and third coefficient vectors,
a dense connected open has just this cusp and transverse nodes.
Indeed Hermite interpolation through degree five separates values
and first derivatives at two other parameters with the derivative
at zero prescribed. Thus extra critical points, collisions with zero,
nontransverse double points and triple points respectively impose
at least \(2,2,3,4\) conditions with only \(1,1,2,3\) free parameters.
Coprimality makes each parametrization birational and separates the
leading \(d\)-th powers on the \(n\) inverse branches at infinity,
uniformly along compact paths in that coefficient space.

The original representation transfers to this open. Outside small
singular balls use isotopy of the embedded smooth part, using the
separation at infinity along vertical lines. The cusp chart varies
by analytic coordinate changes. At every other singular ball the
two smooth branches have commuting meridians on disjoint supports.
The local action factors through the two linking numbers, since
each individual finite germ there is cyclic. Keep the two meridian
images and use the linking numbers with the two perturbed discs.
Their boundary restrictions agree, so van Kampen glues the actions.
An exterior generic vertical line preserves the generating meridians.
Along the nodal open the same isotopy transports this surjection.

Now approach the pair \((s^n,s^2)\) within the open. On fixed compact
generating loops for its regular first-coordinate values the \(n\)
second-coordinate points stay distinct and their braids persist.
Thus the [monic van Kampen presentation, Theorem 2.1](sources/artal-bartolo-braid-monodromy-plane-curves.pdf)
gives a meridian-preserving surjection **from** the complement group
of \(x^2=y^n\) to that for a sufficiently close pair. Extra exceptional
values can add relations. Projection to \(y\) generates the former
group by two meridians. Two elements with half support cannot generate
a transitive group here. If the supports intersect they leave a common
fixed point, and if disjoint they preserve each half. Hence coprime widths
are impossible in the cusp row. A prime width would give coprime
widths by subtracting powers of that coordinate from its companion
until the degree ceases to be divisible by the prime. The width
cannot drop below five. This proves compositeness in both rows.

The larger of the two widths equals plane degree by a generic linear
slice. If both were six, canceling leading coefficients would give
width below six. Seven is prime, proving the last bound.

The affine profile leaves a specific realization problem. Can a
polynomial source plane admit either row with primitive affine
monodromy? The bounds above give no existence assertion.
Excluding both rows for primitive affine actions on at least eight
sheets would leave only symmetric and alternating groups for primitive
plane actions by M2. A primitive quotient of an
imprimitive action has a separate lifting problem.

## Finite controls and scope

The [group checker](verify_disjoint_meridians.py) uses the GAP 4.15.1
catalogues under SageMath 10.9. Run
`sage -python verify_disjoint_meridians.py` in this directory.
For each nonidentity class representative it takes the pointwise
stabilizer of the moved tuple. This is nontrivial precisely when
a partner exists. Taking the normal closure of the eligible
representatives tests generation by all elements with partners.

The internal run tested 81 primitive actions of degrees two through
sixteen after omitting the full symmetric and alternating images in
degrees at least six. It retained the natural symmetric groups on four
and five letters, one affine action on eight letters and three on
sixteen. Among 39 almost simple transitive actions of degree at most
fifteen strictly smaller than the alternating group in order, none
passed. There are disjoint pairs in 12T183 and 14T46, but the
eligible elements generate subgroups of orders 360 and 2520 in
groups of orders 720 and 5040. These examples test the role of
generation in M3. The finite computations are controls for the
written proof. They give no plane realization, independent review
or formal verification.
