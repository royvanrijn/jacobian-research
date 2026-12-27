# What finiteness changes in the Selmer results

The all-twist argument for the factors of dimensions 108 and 87 uses
**finiteness over number fields** twice, over the rationals and over
an auxiliary imaginary quadratic field. For the limiting laws,
[one strict dyadic place](#what-volume-iii-needs-without-general-finiteness)
offers a route through a different preprint. The positive-positive
family already follows from Kummer and P11 for the algebraic claims.

## External inputs and their scope

* OpenAI, [Finiteness of Tate–Shafarevich groups of abelian varieties
  over number fields](sources/openai-sha-finiteness-2026-12-19.pdf),
  Theorem 1.1 and Corollary 1.10. These give finiteness for every
  abelian variety over a number field and an algebraic Brauer witness
  with prescribed evaluation sum for a locally soluble torsor of
  known period.
* OpenAI, [On the Birch and Swinnerton-Dyer Conjecture for elliptic
  curves over Q](sources/openai-elliptic-bsd-rank-2026-12-19.pdf),
  Theorem 1.1. This gives rank equality for elliptic curves over
  the rationals. No leading coefficient is imported.
* N. Sweeting, [Kolyvagin's conjecture, bipartite Euler systems, and
  higher congruences of modular forms](sources/sweeting-kolyvagin-conj-2026-06.pdf#page=71),
  (75), Theorem 8.1.1, §8.1.2 and Corollary 8.1.3. We use the split
  ordinary case at an odd auxiliary prime. This uses a patched input.
  It is independent of the proposed dyadic interpolation estimates.
* K. Ono and C. Skinner, [Non-vanishing of quadratic twists of modular
  L-functions](sources/ono-skinner-nonvanishing-1998.pdf#page=3),
  Corollary 3 and the definition on p. 2 of the author version. This
  allows prescribed signs of the quadratic character at a finite list
  of primes, with both signs of discriminant initially allowed.

The two December preprints are pinned at
[openai/math, 25d68c07](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints).
[Andrew Sutherland's checks](https://math.mit.edu/~drew/openai-bsd/)
concern the exported formal statements. We have checked the statements
and their application here, without independently replaying the proofs
or formalising the deductions below.

The [corrected finiteness text](sources/openai-sha-finiteness-2026-12-25.pdf#page=479)
restricts the moderateness assertion in Proposition 18.3 to the
station list. It bounds the logarithm of the generator count by
a constant times the eighteenth power of the logarithm of the degree
parameter and treats the operation arity at High. The statements of
Theorem 1.1 and Corollary 1.10 used here are unchanged. The earlier
PDF remains pinned for the original citations. The December 25
papers and correction are taken from openai/math commit
`0364b3e06d1c3b91010358658966a9ae79491f15`. The new
comparisons below and in the linked applications are conditional on
the specified December 25 statements. The external proof chains
and the Lean developments have not been independently replayed.

## Passing from Selmer to rational and analytic ranks

**Theorem (Ranks of individual twists).**
In the
[degree-one twist law](HECKE_PRIME_DEPTH.md#quadratic-twists-at-a-degree-one-place)
let \(s_d\) denote the dyadic Selmer corank, \(r_d\) the rank divided by
the degree of the coefficient field \(L\), and \(\nu_d\) the central
order of the primitive twisted newform at any embedding. For every
fundamental discriminant \(d\), including 1,
\[
 r_d=s_d,\qquad
 \min(\nu_d,s_d)\le1\ \Longrightarrow\
 \nu_d=r_d=(1-w_d)/2 .
\]
Thus coefficient rank and individual analytic order are each zero
and one with densities one half and one half. The argument here controls the coefficient rank mean. The
[analytic tail estimate](#controlling-rare-large-orders) below supplies the
mean analytic order and all fixed moments separately.

**Proof.** The exact hypotheses are weight two, trivial character,
odd squarefree level \(M\), \(L_\lambda=\mathbb Q_2\), ordinarity and
full binary residual image. Use the full integer model for primary
groups. The projected Kummer sequence and finiteness give equality
of coefficient rank and corank on every twist. The parity theorem in
[P11.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
applies to the original ordinary form and the twisting character,
including at even \(d\). This already settles the rational rank question.

For clarity, the additional analytic argument in
[Volume III, Chapter 8](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/dyadic-converse.tex)
works as follows. Fix \(d\) first. Take a large \(p>5\) outside \(2Md\)
and the discriminant of \(L\), with binary Frobenius of order three.
The coefficient at \(p\) is nonzero and has some ordinary place above
\(p\), since otherwise division by \(p\) would give a nonzero algebraic
integer of house less than one. At any such place absolute reducibility
would give a globally unramified constituent of the original form
by Steinberg inertia and good ordinarity. This forces the Eisenstein
trace at a fixed good prime modulo that place, excluding just finitely
many \(p\) by the Weil bound. Twisting preserves absolute irreducibility,
ordinarity there and nonzero monodromy at a level prime, excluding CM.

Take negative fundamental \(D<-4\) congruent to one modulo eight and
all odd primes of \(Mdp\). The companion twists \(dD\) form a set of
positive density, since this is a fixed squarefree progression before
scaling by \(|d|\). These are fundamental discriminants and their signs
are opposite to \(w_d\). Choose one having the predicted corank by P11.1.
This step would fail for a density assertion only over prime twists.

Over \(K=\mathbb Q(\sqrt D)\) the compact Selmer group of Sweeting
at index one has rank \(r_d+r_{dD}\). Indeed after inverting \(p\)
its finite conditions are the Kummer conditions on the corresponding
two-dimensional summand. Finiteness over \(K\) kills the Tate module
of Sha. The two eigenspaces of the rational points give the stated sum.
All primes of the twisted level split in \(K\), so \(N^-=1\), even
for nonsquarefree twisted level. Since \(p\) is split ordinary,
Hypothesis 8.5.4 plays no role. Corollary 8.1.3 and factorisation give
\[
 r_d+r_{dD}=1\ \Longleftrightarrow\ \nu_d+\nu_{dD}=1.
\]
If \(s_d\le1\), parity gives the left side, and signs separate the
two orders. If \(\nu_d\le1\), use the direction just proved for the
companion to get the right side. This proves the equivalence.
The density and mean statements now follow from P11.1.

**Corollary (Joint ranks and two periods).**
The
[joint sign transform](HECKE_DYADIC_CONVERSE.md#several-forms-on-a-common-twist)
applies to actual ranks and orders for a fixed finite list. At 5603
the rational ranks \((0,0),(0,87),(108,0),(108,87)\) have masses
\((1,13,13,1)/28\). The [joint primary law](HECKE_JOINT_PRIMARY.md)
now gives the actual groups on all four sign families. With positive
rank on both factors one may prescribe
\((\mathbb Z/2^{h_i})^2\) at the respective places, \(h_i\ge1\), with
density
\[
 \frac{p_1(3)}{28}\,8^{2-h_0-h_1}(7/8)^2 .
\]
There are simultaneous locally soluble torsors of these periods,
each with one algebraic Brauer class giving the constant local
evaluations of sum \(1/2^{h_i}\) in \(\mathbb Q/\mathbb Z\).

**Proof.** Intersect the finitely many density-one sets and use the
common root-number formula. At 5603 agreement is equivalent to
ramification at 13, of probability \(1/14\). A common sign bit is
fair. Finiteness identifies the quotient groups in the joint law with
the primary groups themselves. With both signs negative, start both
chains in dimension three. Each stays there with probability \(1/8\)
per transition and otherwise drops to one. The joint law makes the
transitions independent given the start. Take a class of maximum
order in each group and use Corollary 1.10 above. No explicit
equations for the torsors or Brauer representatives are asserted.

**Corollary (Coincidence of rational lines).**
At 5603 on the
double negative sign with starting dimension \(n\), the two rational
Kummer lines in the common residual space agree with limiting probability
\(1/(2^n-1)\). This holds conditional on any group prescription of
positive mass there. In particular the answer is \(1/7\) for the two
prescribed pairs above, independently of both exponents.

**Proof.** With no invariant residual torsion, write \(S_i\) for
infinite projected Selmer. Its divisible subgroup is the Kummer image.
For rank one, \(2^{j-1}S_i[2^j]\) becomes exactly the line of rational
reductions once \(2^{j-1}\) annihilates the finite primary group.
[Separating the two chains](HECKE_JOINT_PRIMARY.md#separating-the-two-chains)
proves independent uniform *forms* at every fixed depth given the past
in a common random basis. Nullity statistics alone would not suffice.
Specifying the groups fixes the dimensions down to one off a null set.
Those conditions factor by chain, preserving independence and linear
invariance. Count the lines. Without a fixed prescription the probability
that either chain has not reached one by a fixed cutoff tends to zero
as the cutoff tends to infinity, by almost sure absorption of each
limiting chain.

At 13361 on twists ramified at 31 with common negative sign and
initial dimension three, [first separation](HECKE_JOINT_PRIMARY.md#the-first-difference-at-exact-depth)
already gives a related event of conditional mass \(8^{-4}(7/8)^2\).
The four common forms vanish and the two fifth forms have rank two.
Both sixth images are rational lines by parity, finiteness and the
dimension bound. Both primary groups are \((\mathbb Z/32)^2\).
The chance of coincidence given this event is again \(1/7\). No
joint transition law after this step at 13361 is used.

When the lines differ, the two rational generators give
[reciprocal visible classes of order 32](HECKE_RECIPROCAL_VISIBILITY.md).
Their sixteenth multiples survive modulo the opposite rational line.
The same argument gives order \(2^{D-1}\) at mutual depth \(D\).

## Orders on every twist and every embedding

**Theorem (All orders from the newform component).**
Take the
degree-one twist law above and the external component theorem in
[OpenAI, Artin twists and the equivariant Birch and Swinnerton-Dyer conjecture](sources/openai-equivariant-bsd-2026-12-25.pdf#page=32),
Theorem 7.2 and Corollary 10.1 (pp. 32, 50). For every fundamental
\(d\), including 1, every embedding \(\sigma\) has
\[
  \operatorname{ord}_{s=1}L(f^\sigma,\chi_d,s)
   =\frac{\operatorname{rank} A_f^{(d)}(\mathbf Q)}{[L:\mathbf Q]}
   =s_d .
\]
This covers the exceptional twists with corank at least two.

**Proof.** For \(d\ne1\) use the quadratic extension and its sign
character. Over that extension the twist isomorphism identifies the
rational points of the twist with the anti-invariants of the original
points, after tensoring with the rationals. The isomorphism respects
the coefficient action because the twisting automorphism is central.
Thus the Hom space in Corollary 10.1 is the scalar extension of this
\(L\)-vector space at \(\sigma\). For \(d=1\) use the trivial extension.
The Euler factors here are primitive, even when the twisting and
level primes meet. The paper tensors before taking local invariants
at ramified primes (p. 50). The second equality is the projected
Kummer argument above. An order for the product of conjugates alone
would give only the sum.

Theorem 7.2 gives a zero-free global \(L\)-function in \(\Re s>1\). The functional equation for a primitive
weight-two newform, with the dual also in the list of components,
gives the critical line for the nontrivial zeros. Thus the GRH input
in the [spacing test](HECKE_TWIST_LOGARITHMS.md#the-remaining-analytic-question)
is available under this theorem. It gives no lower bound for
noncentral ordinates. The proof on p. 46 uses the Euler logarithm
and the central harmonic expansion (8.2). The application here
does not independently verify those inputs.

## Controlling rare large orders

**Theorem (A uniform analytic tail).**
For a fixed holomorphic weight-two newform of trivial character at
any level, in each fixed embedding, the number of fundamental
discriminants with absolute value at most Y and central order at
least R is at most
\[
                  C_f Y\exp(-c_f\sqrt R)\qquad(Y\ge2,\ R\ge1).
\]
The same estimate holds in signed squarefree parameters.
The [proof in Volume III, Chapter 9](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-tails.tex)
is analytic and does not use finiteness of Sha or a zero hypothesis.

The analytic input is the proof of §§2–5 of OpenAI's
[mean analytic rank preprint](sources/openai-mean-analytic-rank-2026-10-06.pdf).
Its Proposition 6.1 has polynomial decay for elliptic curves and
a restricted derivative range. The transfer to newforms uses the
primitive twist at every bad prime. The crucial changes are as follows.

* Average completed derivatives of the required parity in a Poisson
  window. The truncated power now has exponentially small error on
  the first piece, including the fixed derivatives needed for Fourier inversion.
* At shift \(K/\log X\) the first multiplier uses primes up to
  \(X^{1/\sqrt K}\). Taking the block truncation and the prime sum
  moment of order a small constant times \(\sqrt K\) keeps both
  the length and the error of complete periods under control.
* For \(K>\sqrt{\log X}\) a single later short piece suffices. This
  allows \(K\) up to \((\log X)/1000\). The individual bound from
  Jensen then covers all thresholds with the same square-root exponent.

**Corollary (Moments and the choice of height).**
In the degree-one setting of the joint sign transform every fixed
mixed rank moment converges to the corresponding sign moment. The
first size moment of the Selmer group and the analytic tail give
uniform integrability to every fixed power. At 5603 the means of
the two central orders tend to \(1/2\), and the mean of their product
tends to \(1/28\), giving correlation \(-6/7\). The same holds for
the coefficient ranks. Ordering these same twists by newform
conductor changes the correlation to \((1-\sqrt{13})/(1+\sqrt{13})\).
Indeed the conductor is \(5603d^2/\gcd(d,5603)\), so the probability
of ramification at 13 changes from \(1/14\) to \(1/(1+\sqrt{13})\).
The conditional sign calculation is unchanged. This orders twists
of fixed forms, separately from counting raised levels below.
Neither count supplies a limit for twists by single primes.

## Negative signs in conductor order

**Corollary (A rank-one lower bound).**
In the [431 conductor law](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex)
give each nonempty level equal weight and choose any qualifying
negative-sign point with the prescribed added signs. On all levels with
strict dimension \(b_Q\le1\) every such point has coefficient rank one
and analytic order one at every embedding.
Thus the lower limiting proportion is at least
\(\pi_0+\pi_1=3\pi_0/2=0.9437\ldots\).
This concerns varying squarefree levels, separately from the fixed-form
twist distribution above.

**Proof.** By the line formula and corank parity,
\(r_\lambda\le H=b_Q+\mathbf1_{W_A=D_Q}\le2\)
and \(r_\lambda\) is odd. Finiteness and projected Kummer turn this
corank into the coefficient rank. For \(b_Q=0\) the primary group
vanishes. For \(b_Q=1\) its residual dimension is exactly the line
indicator, giving zero or a nontrivial cyclic module over the local
integers. This accounts for the unresolved finite-rank frequency
without needing it for the bound. The conductor law gives the mass
of these levels, and the same limit holds in successive prime selection.

For the analytic claim no degree-one hypothesis is needed here.
For each fixed negative-sign form of level \(M\), apply Ono–Skinner,
Corollary 3 with all symbols positive at the primes of \(2M\).
Nonvanishing forces \(D<0\) since the twist sign is
\(-\operatorname{sgn}D\). Choose \(D<-4\). The companion has coefficient
rank zero by [Kato as in the rank-zero argument](HECKE_PRIME_DEPTH.md#rank-zero-after-bounded-extra-ramification).
Choose the auxiliary place **after** \(D\). Splitting in the quadratic
field is compatible with order three in the residual image, since the
intersection is at most quadratic. The nonzero trace and Steinberg
argument above works even at higher dyadic degree. Finiteness over
the quadratic field gives compact Selmer rank one and Sweeting gives
a simple zero. Thus both ranks are one on the same set of levels,
without uniformity in the companion or an assertion of exact density.

## A decision procedure for the squarefree lifting test

**Corollary (Stopping or two rational points).**
In the
[single-place stopping rule](HECKE_SQUAREFREE_LIFTING.md#one-old-prime-at-all-heights)
run the successive finite tests and enumerate rational points in
parallel. Stop at the first nonzero bit or upon finding two independent
images modulo doubling. Exactly one branch terminates, giving either
rank zero with the prescribed exact primary group, or rank two with
trivial two-primary group. This does not require the leading-term formula.

**Proof.** The two-dimensional plane persists or drops to zero.
Finiteness implies that the eventual image equals the rational Kummer
space. There is no rational two-torsion. Persistence therefore forces
rank two, exhausting the plane. To certify independence test the two
points and their sum for divisibility by two over the rationals,
a finite calculation on the fibres of multiplication by two. Enumeration
finds such a pair in rank two. Otherwise the stopping theorem gives the
first alternative. This is a pointwise termination proof with no
uniform bound on the search.

## Boundaries of the transfer

* The [individual spin calculation](HECKE_PRIME_SPIN.md#reading-every-stage-under-the-rank-zero-bsd-input)
  now distinguishes rank two from rank zero exactly. A rank law for
  all fundamental discriminants cannot be restricted to a density-zero
  set of prime parameters. The spin cancellation estimate and the
  valuation formula at nonzero coefficients have different inputs.
* For [the fixed elliptic division fields](ELLIPTIC_EXCEPTION_CLASS_GROUP_MULTIPLICITIES.md)
  only finitely many third-copy primes remain. For the
  [tangent cubics](ABC_CUBIC_TANGENT_COMMON_SELMER_CLASS.md#the-explicit-genus-one-curve-on-the-third-twist)
  any everywhere soluble failure has period three by the cubic
  extension point, hence a single Brauer witness of sum \(1/3\).
  This does not produce infinitely many such specialisations.
* Finiteness does not bound the varying [genus-three companion rank](GENUS_THREE_MORDELL_COMPANION_DESCENT.md#remaining-uniform-bound),
  force unbounded raised depth on one orbit, or prescribe Selmer lifts.
  It removes the divisible ambiguity on the negative row of the
  [split raise](HECKE_PRIME_DEPTH.md) without computing any new depth.
* The [Mordell leading term](MORDELL_RAY_CASSELS_TATE_PAIRING.md)
  and the [full spin orders](HECKE_PRIME_SPIN.md#absolute-central-values-and-full-group-orders)
  admit an equal-rank quotient comparison with small-conductor curves. Neither rank equality nor finiteness alone gives the order of
  a finite group. No comparison of integral Hecke orders, Manin
  lattices or Jacquet–Langlands kernels follows from these imports.

### How much finiteness enters the individual proof?

The application over \(K\) above can be replaced by two projections
over \(\mathbb Q\). For the auxiliary odd place \(\wp\), let
\(t_\wp(m)\) be the dimension of rational finite Selmer for the
\(\wp\)-representation of \(A_f^{(m)}\). The rank called for in
Sweeting's corollary is exactly
\[
                        t_\wp(d)+t_\wp(dD).
\]
Indeed restriction and trace on the rational representation identify
the plus space over \(K\) with the space over \(\mathbb Q\). Apply
the same argument to the quadratic twist for the minus space.
This works for the local finite conditions by the local Kummer maps,
including at nonsplit places, since the averaging idempotents act
after inverting \(p\). These identifications precede any finiteness input.

For the direction starting from \(s_d\le1\), it therefore suffices
to kill the rational Tate modules of the two projected primary
groups at \(\lambda\) and \(\wp\) over \(\mathbb Q\) for \(d\) and its
chosen companion. This gives \(s_m=r_m=t_\wp(m)\) for these two
twists. The reverse direction applies the forward assertion to the
companion, so it may require a further auxiliary twist. In particular
the original uniform argument works with finiteness over
\(\mathbb Q\) alone for these modular twists. This does not remove
its dependence on the finiteness preprint.

## What Volume III needs without general finiteness

There are three different questions here. Which signs can be handled
by Kummer alone? What suffices for the limiting joint laws? What
suffices at a specified twist? The answers use progressively more
information. Throughout, take the hypotheses, order by \(|d|\) and
full integer model of [P11](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex).
Write \(b_d=(1-w_d)/2\) and \(S_d\) for the projected divisible-coefficient
Selmer group. Write \(S_d^{\rm div}\) for its maximal divisible subgroup.

**Proposition (The exact loss in passing to rational points).**
For any finite list of these systems and any sampling measure on
common twists, the error in probability when replacing the finite
groups \(S_d/S_d^{\rm div}\) by the actual primary groups, and the
divisible subgroups by the rational Kummer images, is at most
\[
             \Pr\{\text{some }s_d>r_d\}.                         \tag{1}
\]
This holds for arbitrary joint events in these data on the same
marked modules. In particular P11 alone suffices on any fixed
positive-density all-positive sign family, up to \(o(1)\). For
the two selected places at 5603 that family has mass \(1/28\).

**Proof.** The Kummer image in \(S_d\) is divisible of corank \(r_d\).
When \(s_d=r_d\) it is the entire divisible subgroup. Indeed the
image splits as an abelian subgroup by injectivity, and the quotient
is cofinitely generated of corank zero, hence finite. The identification
of the quotient with the primary group uses the canonical Kummer map,
independently of the splitting. On this event the subgroups coincide
inside the given modules, so intersecting, transporting or marking
their finite layers costs nothing. Off it charge the whole event.
For rational reductions use \(A^{(d)}(\mathbb Q)[\lambda]=0\),
from irreducibility, to identify the Kummer images in the finite
layers. P11 gives \(s_d=0\) almost always on the indicated family.
The common signs agree exactly at \(13\mid d\) and the two common
values are equiprobable in the limit. No analytic rank assertion
is needed here.

For the other signs there is a second route. It replaces the
general finiteness input with narrower **preprint** inputs. Use
Jamie Martin, [Central orders of quadratic twists and the generalised
Goldfeld conjecture, v2](sources/martin-central-orders-2612.05682v2.pdf),
22 December 2026, [public version](https://hexagonmath.org/pdf/2612.05682v2).
The source already gives simultaneous analytic orders in Corollary
1.7. The issue for this series is the identification of the rational
subgroups in (1). We use the following two inputs in weight two
with trivial character.

* [Theorem 1.2](sources/martin-central-orders-2612.05682v2.pdf#page=4)
  bounds the count of twists with nonzero strict kernel by
  \(O_{f,\lambda}(X/\log\log X)\) at a **single** dyadic place of a
  fixed primitive form. The same input is needed for fixed auxiliary
  twists of that form.
* [Proposition 32.1 and §33](sources/martin-central-orders-2612.05682v2.pdf#page=72)
  give a nonzero CM sum under (31.1) and the irreducibility there,
  and turn it into a Heegner trace of infinite order. We use the
  single-place application described after Proposition 32.2 and in
  [§93](sources/martin-central-orders-2612.05682v2.pdf#page=193).
  Theorem 1.3 as stated requires every dyadic place. We do not apply
  that statement with one place omitted. No result on algebraic
  independence of derivatives or comparison of periods is used.

**Theorem (Transfer at a single strict place, subject to the two preprint inputs).**
Let \(V_d=V_\lambda(A_f^{(d)})\) and define
\[
 Z_d=\ker\left(H^1_f(\mathbb Q,V_d)\longrightarrow
                           H^1(\mathbb Q_2,V_d)\right).
\]
If \(Z_d=0\), then \(r_d=s_d=\nu_d=b_d\) at every complex embedding
and the selected primary group is finite. For any fixed finite list
all conclusions hold simultaneously except on
\(O(X/\log\log X)\) fundamental discriminants of size at most \(X\).
Thus the replacement in (1) costs \(O(1/\log\log X)\), also after
conditioning on any event of probability bounded below measured
before replacement.

**Proof.** We spell out the dependence on one place in
[Corollary 31.1](sources/martin-central-orders-2612.05682v2.pdf#page=69).
The rational finite conditions are the rational Kummer conditions
by the abelian variety comparison. Thus the global dimension is
\(s_d\). The finite condition at two has dimension one. Indeed
the local logarithm after inverting two gives the Lie algebra,
which has rank one over \(L\otimes\mathbb Q_2\) by the newform
differentials. Take its \(\lambda\)-projection. Hence \(Z_d=0\)
gives \(s_d\le1\), and the parity calculation in P11 gives
\(s_d=b_d\). This applies to every twist with strict kernel zero.
Ordinarity in that parity calculation belongs to the original form,
even for \(2\mid d\).

Fix \(d\) first. Use the primitive form \(g=f\otimes\chi_d\)
and write \(N_g\) for its conductor. Its coefficient field is the
same, since twisting back recovers \(f\) away from finitely many
primes. Choose negative odd fundamental \(D,D'<-4\), coprime to one
another and locally square at every prime of \(2Md\). Require \(D'\)
to lie in the squareclass of \(-1\) at the primes of \(D\).
These choices have positive density successively by squarefree
progressions. Reciprocity gives \((D/|D'|)=1\). First apply strict
density to \(g\) to choose \(D\) with \(Z_{dD}=0\). Then apply it to
\(g\) and its **fixed** primitive twist by \(D\) to obtain
\(Z_{dD'}=Z_{dDD'}=0\). No estimate uniform in a moving level has
been used. The four coranks in order \(d,dD,dD',dDD'\) are
\[
                   b_d,\quad 1-b_d,\quad 1-b_d,\quad b_d
\]
by splitting at \(N_g\) and the archimedean signs.

Put \(K=\mathbb Q(\sqrt D)\), \(H=K(\sqrt{D'})\).
Over \(K\) the finite Selmer spaces of \(V_d\) and \(V_{dD'}\)
are each lines. The rational idempotents give the two pairs of
summands above. The finite conditions split by Kummer and
restriction and trace after inverting two. Each line is nonzero
locally at **both** dyadic primes, since its generating summand over
\(\mathbb Q\) has strict kernel zero and two splits.

For either representation over \(K\), take a class zero at one
dyadic place, arbitrary at the other and finite elsewhere. Pair
it by global reciprocity against that Selmer line, using the
self-duality from the determinant. All terms except possibly the
second dyadic one vanish. There the finite line is its own
annihilator by local Kummer duality. Thus the class is finite
there too, hence belongs to the line and is zero by its first
localisation. Splitting over \(H/K\) gives exactly the vanishing
in (31.1), with either orientation and after finite scalar extension.
At an odd place the rational local \(H^1\) vanishes. Indeed \(H^0=0\)
by finiteness of local two-power torsion, \(H^2=0\) by duality,
and the local Euler characteristic is zero. Thus allowing extra
odd places in the ramification set does not enlarge this kernel. Every nontrivial character of
\(H/\mathbb Q\) ramifies at a new odd prime where \(V_d\) is
unramified. There is no such self-twist. Frobenius reciprocity
therefore gives scalar geometric endomorphisms on restriction to
\(H\), and semisimplicity under finite-index normal restriction gives
absolute irreducibility. The extension over \(\mathbb Q(\sqrt{DD'})\)
is CM, unramified at finite places by the biquadratic discriminant
formula and split over \(2N_g\).

Now apply the second preprint input to \(g\), using the connected
dyadic orientation when \(2\mid N_g\). Its Heegner trace has infinite
order in \(A_g(K)\). The primitive twist quotient is isogenous over
\(\mathbb Q\) to \(A_f^{(d)}\) by comparison of the good Euler factors.
Taking ranks and splitting over \(K\) gives
\[
              1\le r_d+r_{dD}\le s_d+s_{dD}=1 .
\]
This proves equality term by term and finiteness at the selected
place by Kummer. In particular no vanishing of a Tate module of
a Tate–Shafarevich group over \(K\) was assumed.

The point stays nonzero on extension of scalars from the coefficient
field by each embedding. Its projected height is positive. Apply
[Cai–Shu–Tian, Theorem 1.1](sources/cai-shu-tian-explicit-waldspurger.pdf#page=3)
with class character trivial, conductor one, \(D<-4\), all level
primes split and no common level prime. This gives
\(L'(g/K,1)\ne0\). The two factors have opposite signs, so their
orders are \(b_d,1-b_d\). Finally apply strict density to each
**original** form and take a finite union. For conditioning divide
the exceptional probability by the probability of the event.

### Consequences and the remaining dependency

* At 5603 the four probabilities for triples of ranks
  \((s_d,r_d,\nu_d)\) equal to the respective sign minima on both
  factors are \((1,13,13,1)/28+O(1/\log\log X)\), in the order
  \(00,01,10,11\). Counting signs uses just squarefree progressions
  at the fixed primes, with error \(O(\sqrt X)\) in counts by
  Möbius inversion. The same exceptional-set estimate transfers
  the joint **finite** quotient and last-line events at 5603 and
  13361 to actual primary groups and rational lines. It gives no
  rate for convergence of the Selmer chains to their limiting law.
* For limiting probabilities alone one can use still less of the
  preprint. Assume just minimal analytic order almost always for
  these forms and their fixed twists, as in Martin's Theorem 1.1.
  On the density-one set where P11 also gives \(s_d=b_d\), the
  positive sign needs no point. On the negative sign fix \(d\)
  and choose a negative \(D\) split as above with nonzero companion
  central value and \(s_{dD}=0\). Indeed \(dD\) runs through a
  positive-density subfamily for fixed \(d\). Gross–Zagier gives a
  nonzero trace from the simple base-change zero. The same rank
  inequality proves the claim without any assertion about the
  localisation of a Selmer generator. This qualitative argument
  by itself gives no rate for the exceptional coranks.
* At a specified negative twist, \(s_d=1\) still permits
  \(Z_d\ne0\). Neither argument recovers the all-twist assertion
  about \(s_d\) from this alone. Prescribed Brauer evaluations and
  finiteness at unrelated places are separate inputs. No proof of
  either December preprint has been independently verified here.
