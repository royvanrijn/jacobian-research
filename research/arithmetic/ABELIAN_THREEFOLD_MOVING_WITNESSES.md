# Moving toric witnesses for marked genus-three Jacobians

The [unmarked theorem](ABELIAN_THREEFOLD_UNMARKED_UNIFORMITY.md)
removes the rational Weierstrass point from the basic
[open-set theorem](#the-open-set-in-marked-moduli). Neither needs
rational torsion. Here we retain the mark for the cubic refinements.
Assume the curve acquires smooth
reduction at every prime where the Jacobian is not semistable,
apart from a fixed finite set. Ordering the seven finite roots can
then cost almost a full prime in the height inequality. At the two
largest inertia orders, a second blowup at finitely many tangent
directions more than covers that cost.

* In the **five-dimensional space of marked branch configurations**,
  outside one proper closed subset, we obtain a semistable prime of
  toric rank one or two with geometric component group of order at
  most two. This gives uniformity. There are
  [dense examples](#prescribing-the-inertia-orders) with all four
  nontrivial projective inertia orders and no rational three-torsion
  on any quadratic twist.
* With two independent rational three-torsion classes and four cubic
  support fields the witness can avoid common total ramification.
  [Dense examples with four fields](#avoiding-any-fixed-list-of-witness-primes)
  can have arbitrarily many additive primes while avoiding any fixed
  list of witnesses.
* On the **whole rational parameter lines** A and B of the
  [four-field construction](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#two-families-with-four-cubic-fields),
  all but finitely many parameters give a rank-one prime outside any
  prescribed finite set, unramified in **all four** supports. Its
  geometric component group is trivial. The full Mumford–Tate
  members of both lines have uniform large-prime image, without the
  seed congruences.

Whether four compatible cubic identities always force rank one
remains open. A two-node witness suffices for the image argument.

We work over \(\mathbb Q\). Uniformity means
\(\bar\rho_{J,p}(G_{\mathbb Q})=\operatorname{GSp}_6(\mathbb F_p)\)
for every \(p>B\) with one constant throughout the stated class,
assuming \(\operatorname{MT}(J)=\operatorname{GSp}_6\).
This is the \(d=1,g=3\) residual conclusion of
[Goel, Conjecture 8.1](https://hexagonmath.org/pdf/2612.04096v3#page=19).
We retain the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
with its imported inputs. The height arguments below use the stated
December 2026 preprint theorems, in particular the coefficient **one**
on the log root discriminant in the higher-dimensional argument.
We have checked their statements and applications here, without
independently verifying those proofs.

For comparison, [Goel, Theorem A and (1)](https://hexagonmath.org/pdf/2612.03335v2)
bounds adelic monodromy over the function field of a complex curve of
genus \(b\). For a single absolutely simple principally polarized
member of bounded dimension it assumes everywhere semistable
reduction and a bound on
\((2b-2+s)/t\), with \(s\) bad fibres and \(t>0\) rank-one fibres.
Here we find a prime of small component group over a number field
and use the threefold alternative. We need no proportion of rank-one
primes.

## Which discriminant to use

At any semistable prime \(q\), write \(t_q\) for the geometric toric
rank and \(\Phi_q\) for the geometric component group. In the exceptional
tensor, the [exact toric test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-exact-toric-test)
requires
\[
 t_q-\dim_{\mathbb F_p}\Phi_q[p]\in\{0,3\}.
\]
It includes \(q=p\) by the maximal finite flat submodule calculation.
Thus \(t_q=1,2\) and \(\#\Phi_q\le2\) suffice. One cannot apply
the [fixed-prime weight comparison](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md#positive-toric-rank)
with an unbounded auxiliary prime.

For an integral septic \(f\) with unit leading term at \(q>7\), a
single double root and all other roots simple modulo \(q\) give one
node on an integral fibre. Its thickness is \(v_q(\operatorname{disc} f)\).
Indeed over the strict henselization, separate the monic quadratic
factor, absorb the other factors into a local square and complete the
square in the quadratic. The local equation is \(uv\) equal to a unit
times its discriminant. All other discriminants and cross-resultants
are units. Resolving a node of thickness \(n\) gives a loop of length
\(n\), and the geometric component group has order \(n\), by the
length pairing in [DDMM, Lemma 2.22 and Theorem 9.3](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf).
In particular valuation one gives this case by the Sylvester matrix
corank test.

The relevant discriminant is that of the **branch locus**. For example
at the A and B seeds respectively, \(13\) and \(167\) divide the
first support discriminant exactly once while the septic has good
reduction there, by the [seed tests](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#the-two-specializations).
Odd valuation forces ramification of the sign character. Thus one
cannot infer squarefulness of the four cubic discriminants from a
local absence of toric rank one.

## The two rational lines

**Theorem (Moving single nodes).**

Use either septic \(F(t,x)\) of the four-field construction. Fix any
finite set of primes \(S_0\). For all but finitely many \(t=a/b\)
in lowest terms, the product of primes \(q\notin S_0\) giving a
single node of thickness one and unramified in all four supports
has logarithm at least
\[
             (r-4-\epsilon)\log\max(|a|,|b|)-O_{\epsilon,S_0}(1),
             \qquad r=19\ \text{in A},\quad r=56\ \text{in B}.
\]
Here \(\epsilon>0\). Use étale cubic algebras when a support splits.
Uniformity holds on **all** smooth full Mumford–Tate specializations
of these two septics.

Write \(\Delta(t)=\operatorname{disc}_x F\),
\(R=\gcd(\Delta,\Delta')\), \(P=\Delta/R\), using the parameter
derivative. The product of the multiplicity-one factors is
\(P/\gcd(P,R)\). Up to constant it is \(dQ\) with \(Q\) primitive
irreducible in \(\mathbb Z[t]\) as follows.

| Line | \(d\) | \(\deg Q\) | \(t_0\) | \(q_0\) |
|---|---|---:|---:|---:|
| A | \(t+5\) | 19 | 2 | 32237 |
| B | \(t^2-8t+10\) | 56 | 3 | 999907 |

The [checker](verify_threefold_marked.gp) computes this factorization
in `movingfactor`. At the indicated seed prime it checks
\(v_{q_0}(Q(t_0))=v_{q_0}(\Delta(t_0))=1\), unit leading term,
and four unit cubic discriminants. The interpolation computing the
two remaining cubics uses only units as denominators there, including
the resultant of \(U,V\), \(U(0),V(1)\) and the leading terms in
the divisions. Use the actual rational remainders before taking
primitive parts. In particular none of the required units vanishes
generically modulo \(Q\). Indeed the formulas are regular with those
units at the closed point \((q_0,t-t_0)\), through which the integral
divisor \(Q=0\) passes. This tests *all four* supports on the same
divisor.

By Bézout, after including finitely many primes in \(S\supset S_0\)
(including those through seven and the divisors of the leading
coefficient of \(Q\)), every \(q\notin S\) dividing
\(M=b^r Q(a/b)\) is prime to \(b\). All four support cubics then
have unit discriminants and unit leading terms in the indicated
chart. The septic has unit leading term, \(v_q(\Delta)=v_q(M)\)
and exactly one double root. For the last assertion, at the generic
point of \(Q=0\) use the valuation-one Sylvester test, then preserve
a nonvanishing minor away from finitely many primes. Thus **every**
such divisor gives rank one, with thickness \(v_q(M)\). In particular
absence of rank one here forces \(M\) to be an \(S\)-unit. An
exceptional tensor instead forces
\[
                          M=u y^p,\qquad u\in\mathbb Z[S^{-1}]^\times,
                          \quad y\in\mathbb Z.
\]

Apply [OpenAI, The abc conjecture, Theorem B](sources/openai-abc-2026-12-11.pdf#page=2)
to the fixed squarefree homogenization of \(Q\) over \(\mathbb Q\).
With \(h=\log\max(|a|,|b|)\), the sum of \(\log q\) for \(q\notin S\)
dividing \(M\) is at least \((r-2-\epsilon/2)h-O(1)\), whereas
\(\log|M|\le rh+O(1)\). Twice the first sum minus the second is
a lower bound for the sum over valuation-one primes. This proves
the estimate. The same proof works with any squarefree product of
at least five simple branch discriminant roots, provided the leading
term and the specified support tests are units there.

For the finitely many remaining full Mumford–Tate fibres use the
fixed-variety theorem of Pink and Serre as stated in
[Bisatt–Lombardo, Theorem 1.4](https://arxiv.org/pdf/1508.01293v3#page=3).
The geometric endomorphism ring is \(\mathbb Z\) by the scalar
centralizer and dimension three is outside both exceptional lists.
Taking a finite maximum finishes the proof. This gives no practical
cutoff.

There is also a way to handle parameters integral outside a fixed
finite set without the binary-form height input. Enlarge \(S\) by
that set and include the infinite place. The tensor condition gives
\(Q(t)=u y^p\) over the \(S\)-integers. When \(y\) is a nonzero
nonunit, [Bérczes et al., Theorem 2.2](https://arxiv.org/pdf/2310.09704#page=5)
bounds \(p\) independently of the unit \(u\), whose \(S\)-norm is
one. Otherwise \(Q(t)\ne0\) is an \(S\)-unit. Apply Theorem 2.1(ii)
there with exponent three, right side \(Q(t)\cdot1^3\) and all
\(m_i=3\), to bound \(h(t)\) uniformly. This alternative only
concerns the image bound and the finite \(S\)-unit exception.

## The open set in marked moduli

Let \(C/\mathbb Q\) be a smooth hyperelliptic curve of genus three,
\(J=\operatorname{Jac}(C)\). Call a prime additive if \(J\) is not
semistable there. Fix a finite set \(S_*\) containing the primes
through seven. At every additive prime outside \(S_*\) assume that
**the curve** acquires smooth proper reduction. In particular one can
take \(S_*=\{2,3,5,7\}\).

Put a rational Weierstrass point at infinity. Its image splits the
genus-zero quotient, so we have a septic equation
\(y^2=c\prod_{i=1}^7(x-r_i)\). Write
\[
  Y=\mathbb P(\mathbb Q^7/\mathbb Q(1,\ldots,1))=\mathbb P^5,
  \qquad H=\sum_{i<j} H_{ij},\quad H_{ij}=\{r_i=r_j\}.
\]
The septuple of finite branch roots modulo translation and scaling
gives \(z\in Y\setminus H\) up to permutation. Let \(h=h(z)\) be
absolute logarithmic projective height in difference coordinates.

**Theorem (Uniformity off a proper closed subset).**

There is a nonempty permutation-invariant open
\(U\subset Y\setminus H\) over \(\mathbb Q\), depending only on
\(S_*\), with the following properties. For every such marked curve
with \(z\in U\) and every fixed finite \(S\supset S_*\),
\[
 \sum_{\substack{q\notin S\ \mathrm{semistable}\\
                  \mathrm{in\ the\ table}}}\log q
           \ \ge\ h/30-O_S(1).
\]
If \(\operatorname{MT}(J)=\operatorname{GSp}_6\), the image on
\(J[p]\) is \(\operatorname{GSp}_6(\mathbb F_p)\) for every \(p>B\)
with a single bound independent of the curve. Neither assertion
requires any rational torsion. We omit singletons and the full
set and give **relative** depths.

| Remaining clusters | \(t_q\) | \(\#\Phi_q\) |
|---|---:|---:|
| One pair at depth \(1/2\) or \(1\) | 1 | 1 or 2 respectively |
| A six-element cluster at depth \(1\) | 1 | 2 |
| Two disjoint pairs, both at depth \(1/2\) | 2 | 1 |

**Corollary (Avoiding common total ramification).**

If two independent rational three-torsion classes give four
[cubic support fields](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#cubic-support-fields), the sum can
omit all primes totally ramified in all four. This uses compatibility
with the same marked curve. No hypothesis on the joint splitting
group is needed.

The log canonical divisor will give weight at least \(15/14\) at
each semistable boundary contact outside the table, against cost at
most one including the cost of ordering the roots. At additive primes
outside \(S_*\) the normalized roots are distinct. We recover the
same strict comparison from symmetries in the interior.

### Semistable clusters

Use [DDMM, Definition 1.7, Theorems 9.3 and 10.3,
Lemma 2.22](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf).
Semistability gives ramification index at most two on the roots and
integral depths for principal clusters. In each row the even clusters
listed are non-übereven, each has non-übereven parent, and the length
matrix is diagonal with entries twice the indicated depths. This gives
the last two columns. The top depth is integral even when the top has
a six-element child. Indeed the remaining root is rational locally
and its distance to the mean of the six gives the top depth. All
other nonsingleton clusters except pairs have integral depths.

### Two small loci on the boundary

Only the four-field refinement uses this subsection. For the basic
theorem omit \(Z_f,Z_\infty\) below and retain every table prime.

**Finite pairs.** In either row involving pairs, translate by the
mean and scale to top depth zero. The leading coefficient can be made
a unit by rescaling the ordinate, by evenness of \(\nu\) at the top.
The integral nodal model has a smooth mark. If a support is totally
ramified, its three points have a common reduction on this model by
inertia. That reduction cannot be infinity. Otherwise over a splitting
extension the three sections and the mark meet the same smooth point
on a regular resolution, and the class specializes to zero. Here and
below we use [BLR, §9.2 Example 8 and §9.5 Theorem 4(b)](sources/bosch-lutkebohmert-raynaud-neron-models-jacobian-excerpt.pdf)
for the normalization sequence and the multidegree-zero Picard scheme
of a regular semistable model. All components have multiplicity one.
Reduction on the identity component is injective on three-torsion
since multiplication by three is invertible on the formal kernel.

Take a function \(G+Ly\) with divisor \(3D_P-9W_\infty\), of degrees
at most four and one in its two coefficients, as in the
[septic norm description](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#cubic-support-fields).
Scale the coefficients to be jointly primitive. The reduced norm
is nonzero since the reduced septic is not a square. Thus the
reduction has norm a nonzero multiple of \((x-w)^9\) where \(w\)
is the common finite abscissa. This also forces \(L\) to retain
degree one. Over the algebraic closure, after making the septic
monic, it has the form
\[
                     f=\frac{G^2+(x-w)^9}{(x-a)^2}.
\]
Such **singular** septics lie in a locus of dimension at most two
modulo affine changes, hence codimension at least three in \(Y\).
For \(a\ne w\) set \(w=0,a=1\). The value and first derivative of
\(G\) at 1 are fixed up to simultaneous sign. The discriminant
cuts a proper subset of each resulting affine three-space.
Indeed \(G(0)=0\) cuts a hyperplane. At 1 an extra vanishing of the
numerator after division imposes a condition on \(G''(1)\).
At a varying \(x\ne0,1\) a double zero prescribes both value and
derivative up to sign, two independent conditions on the free
quadratic in \(G=G_0+(x-1)^2 B_2\). This incidence has dimension at
most two. For \(a=w=0\) a double root at zero requires \(x^2\mid G\),
giving \(f=x^2(B_2^2+x^5)\) with a remaining scaling action.
If \(G\) has only a simple zero there, \(f(0)\ne0\) and
\(f=B_3^2+x^7\). A double zero elsewhere imposes two conditions
on the cubic with one varying abscissa, again leaving dimension at
most two after scaling. The scaling orbits in these singular nodal
families have dimension one since there is a nonzero root.
Ordering the roots is finite. We take the closure
of these loci in \(H\), denoted by \(Z_f\).

**Collision with the mark.** Blow up the seven points in \(Y\)
where six entries coincide. On each exceptional \(\mathbb P^4\)
the direction records the six entries up to affine transformation.
In the second row normalize at the depth of the six. Their residues
are distinct and the seventh root has valuation \(-1\). The leading
coefficient has odd valuation since \(\nu\) for the six is even,
so we can give it valuation one. The reduced normalization is
\(B:y^2=f_6(x)\) with six distinct roots. Its two points \(A,B'\)
at infinity are identified at a node of thickness two. Indeed in
the reciprocal coordinate \(s\) the branch factors there are \(s\)
and \(s-1/r_7\) up to a unit. The mark meets the middle component
of the resolved loop, since completing the square gives both node
coordinates valuation one at \(s=0,y/x^4=0\).

Suppose all four supports are totally ramified. Over the strict
henselian base their splitting requires just one ramified cubic
extension, by uniqueness of the tame quotient of order three.
In the resolved base change the loop has length six with vertex
0 the normalization and the mark at vertex 3. Each triple meets
one vertex \(k\), since inertia fixes the two branches and hence
the subdivided graph. Before base change the component group had
order two, so each class extends in multidegree zero and still does
after pullback. The multidegree \(3[k]-3[3]\) must therefore be
cancelled by a vertical divisor. On a six-cycle this requires
\(3(k-3)=0\bmod6\), by summing degrees weighted by the vertex
indices. Thus \(k=1,3,5\).

For \(k=3\) the restriction to \(B\) is trivial. For \(k=1\) add
the vertical coefficients \((0,1,-1,-3,-2,-1)\) around the cycle.
Their second differences cancel the degrees, and the restriction
to \(B\) is \(A-B'\) up to sign. Reflect for \(k=5\). Corrections
are unique modulo the whole fibre since the graph is connected.
The plane injects under reduction and the gluing torus has only one
three-torsion dimension. Thus \(3(A-B')\) must be principal.
A function with this divisor has form \(G_3+c y\) with \(c\ne0\)
constant, by the pole bound three at both infinities and regularity
on the affine part. Its norm is constant. Consequently a monic
\(f_6\) is a monic cubic squared plus a constant. These sextics
modulo affine changes have dimension at most two (four coefficients
less two), giving a closed locus \(Z_\infty\) of codimension at least
two on the exceptional \(\mathbb P^4\), after taking closure.

All these incidence conditions spread away from finitely many
primes. For instance one can use the polynomial parametrizations
and the ordered-root equations on each indicated open stratum,
then clear denominators in the inclusions into their closures.
No implication from arbitrary common discriminant factors to total
ramification is being used.

### Inertia and the two blowups

**Lemma (Two point blowups for the isolated symmetries).**

There is a fixed sequence of two blowups of finite reduced centres
off the boundary, defined over \(\mathbb Q\). Away from finitely
many primes, if the curve has potentially smooth reduction and the
root ramification index is \(e=6\) or \(7\), the lift of any ordered
configuration outside the centres has local relative canonical
weight at least \(8/e\), normalized by \(v_q(q)=1\).

Let \(K\) be the splitting field of the septic. Fix a place of \(K\)
over a prime \(q>7\) of potentially smooth reduction. Inertia in \(K\)
is tame cyclic since \([K:\mathbb Q]\) divides \(7!\). Write \(e\)
for its order and \(\sigma\) for the corresponding permutation of
the entries given by a generator. By
[DDMM, Theorem 10.3(3)](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf)
all pairwise differences have the same valuation. A closer pair
would define a cluster of size two through six. Subtract the mean
and divide by any one difference. This gives a primitive integral
vector \(u\) with zero sum and distinct residues.

Identify the translation quotient \(V\) defining \(Y\) with the
zero-sum space. Inertia fixes the residue field, so the reduction
\([\bar u]\) is fixed by \(\sigma\) on \(Y\). Indeed Galois acts on
the tuple by the permutation, up to the scalar from the denominator.
Write \(\sigma\bar u=\lambda\bar u\). If \(\lambda^j=1\), the
permutation \(\sigma^j\) fixes each entry by distinctness. Thus
\(\lambda\) has exact order \(e\). This is also the order on the
normalized branch line, where the action is multiplication by a
\(\lambda\) or its inverse according to the permutation convention.

In particular **projectively trivial inertia has \(e=1\)**. The
root field is unramified even when a ramified quadratic twist acts
on the double cover. Ordering the roots requires no square root
of the leading coefficient.

For \(e>1\) at most one entry is zero and all nonzero orbits have
length \(e\). Thus \(e\) divides six or seven. For each row let \(Z_e\) be the reduced union in
\(Y\) of the projectivized primitive \(e\)-th root eigenspaces for
all permutations of that type. Each long cycle contributes one
dimension to a primitive eigenspace. Passing to \(V\) removes just
one trivial character.

| \(e\) | Cycle type | Components of \(Z_e\) | Codimension |
|---:|---|---|---:|
| 2 | \(1\,2^3\) | planes | 3 |
| 3 | \(1\,3^2\) | lines | 4 |
| 6 | \(1\,6\) | points | 5 |
| 7 | \(7\) | points | 5 |

The loci are defined over \(\mathbb Q\) by taking all conjugates.
The eigenprojectors are defined over cyclotomic integers with
\(e\) inverted, so the reduced point lies on the indicated locus
away from finitely many primes. In the last two rows the nonzero
entries on the single long orbit exhaust a scalar multiple of the
\(e\)-th roots of unity. Thus \(P=Z_6\cup Z_7\) is disjoint from \(H\).

Blow up the reduced finite set \(P\). Above \(a=[\ell]\in P\)
the exceptional fibre is \(\mathbb P(T_aY)\). For every generating
permutation in the last two rows producing \(a\), mark **all** its
tangent eigenlines there. To count them, put \(\lambda=\zeta^i\)
for a primitive \(e\)-th root \(\zeta\). The characters on \(V\)
have exponents \(0,\ldots,5\) for \(e=6\) and \(1,\ldots,6\) for
\(e=7\), each once. The tangent space
\(\operatorname{Hom}(\ell,V/\ell)\) therefore has exponents
\[
  \{1,2,3,4,5\}\pmod 6,\qquad
  (\mathbb Z/7)\setminus\{0,-i\}\pmod 7,
\]
respectively. In either case the projective fixed locus consists
of five points for this permutation. Blow up the reduced union
\(P'\) of all these points. Both centres are permutation invariant
and Galois stable. After excluding finitely many primes they spread
as finite étale centres with the same eigenline description.

Why must a specialization hit the second centre? Assume \(z\)
avoids the centres generically. On the first blowup the lift of
\(z\) specializes over \(a\) by properness. The permutation action
lifts because the first centre is invariant, and the Galois
generator acts on the lifted point by this permutation too.
Indeed if \(\gamma z=\sigma z\), both \(\gamma z_1\) and
\(\sigma z_1\) are the unique lift of \(\sigma z\) on the generic
fibre, where \(z_1\) lifts \(z\). They specialize to the same point
by separatedness. Inertia is trivial on residues. Consequently
the specialization in \(\mathbb P(T_aY)\) is fixed and belongs to
\(P'\). This argument allows the leading displacement to have
arbitrary positive order.

Write \(f_1,f_2\) for the two blowups and \(E_1,E_2\) for their
respective exceptional divisors. In the two isolated cases the
first blowup alone contributes at least \(4/e\), short of the
discriminant cost \(1-1/e\). The relative canonical divisor of the
composite is
\[
                    4 f_2^*E_1+4E_2 .
\]
Indeed each centre has codimension five, so in a point blowup
chart the volume form gains four factors of the exceptional
coordinate. At the point over the valuation ring the orders of
\(f_2^*E_1\) and \(E_2\) are the orders of the ideal of \(P\) at
\(z\) and of \(P'\) at its first lift. Both are positive,
at least \(1/e\) with \(v_q(q)=1\). Hence the local weight
is at least \(8/e\). The first term uses the **total pullback**,
so the estimate holds even if the lift misses the strict transform
of \(E_1\). Further blowups between smooth varieties only add an
effective relative canonical divisor by the Jacobian determinant.

### The log canonical divisor

The seven sixfold-collision points on \(H\) are disjoint from \(P\).
Blow them up as well. On this model principalize simultaneously the
boundary and the pullbacks of the ideals of \(Z_2,Z_3\). For the
four-field refinement include also the ideals of \(Z_f\) and
\(Z_\infty\) on their respective models. Use the product of these
ideals and [Bierstone–Milman, Theorem 1.10](sources/bierstone-milman-resolution-9508005v2.pdf#page=7).
A factor of an invertible product of nonzero ideals is invertible
locally, so each inverse image has divisorial support. This gives
a smooth projective model \(\pi:X\to Y\) over \(\mathbb Q\) with
\(D=(\pi^*H)_{\rm red}\) normal crossings. The extra divisors
over the symmetry locus off \(H\) are **not** included in \(D\).

For each prime divisor \(E\) of the transform or exceptional locus
write \(m_{ij}=\operatorname{ord}_E H_{ij}\), \(m=\sum m_{ij}\),
and \(a_E=1+\operatorname{ord}_E K_{X/Y}\). Since \(K_Y\sim-6H/21\),
\(K_X+D\) is rationally linearly equivalent to the divisor \(L\)
with coefficients
\[
             \lambda_E=
        \begin{cases}
           a_E-2m/7 & m>0,\\
           a_E-1 & m=0 .
        \end{cases}
\]
Here is a direct lower bound. Let \(c\) be the codimension of the
centre on \(Y\), \(b\) the rank of the differences with \(m_{ij}>0\),
and \(M(m_{ij})\) the maximum sum of weights on a forest on the
seven indices. Choose a maximum weight forest spanning the positive
edges in each connected component. Its \(b\) forms are independent
linear equations, so at the generic point of the centre extend them
to \(c\) local parameters. Then
\[
                       a_E\ \ge\ M(m_{ij})+c-b .
\]
Indeed in pulling back a local volume form, a function of order \(j\)
contributes order at least \(j\) in its differential except for a
possible loss of one along the differential of a local uniformizer
of \(E\). Only one such loss can occur in a wedge. The additional
\(c-b\) equations have order at least one. In particular a divisor
centred inside \(Z_2\) or \(Z_3\) off \(H\) has \(\lambda_E\ge2\) or
\(\lambda_E\ge3\), respectively. These bounds use the centre on
\(Y\) even where different symmetry loci intersect.

For nonnegative difference valuations \(w_{ij}\) define
\[
                   W(w)=M(w)-\tfrac27\sum w_{ij}.
\]
At threshold \(s>0\) the pairs with \(w_{ij}\ge s\) form disjoint
cliques, by the ultrametric inequality. A descending greedy forest
spans each clique at every threshold. Integrating its size and
subtracting the edge term gives each block of size \(k\) the weight
per unit depth
\[
   (k-1)-\tfrac27\binom{k}{2}
        =\frac{(k-1)(7-k)}7
        =\frac17(5,8,9,8,5)_{k=2,\ldots,6}.
\]
There is no block of size seven in locally primitive coordinates.
Hence \(W(w)\ge\sum w_{ij}/21\), even for a sixfold collision.
This proves \(L\ge\pi^*H/21\) and \(h_L\ge h-O(1)\) off the supports,
by the lower bound for heights of effective divisors on a projective
variety away from their support.

At a finite place away from a fixed exceptional set, put
\(w_{ij}=v_q(r_i-r_j)-\min_{k<l}v_q(r_k-r_l)\), with \(v_q(q)=1\).
The \(w_{ij}\) are sums of the \(m_{ij}(E)\) times local orders of
\(E\) at the lifted point. Since a maximum of linear forms is
subadditive, **the local weight of \(L\) is at least \(W(w)\)**,
plus the excess \(c-b\) times the order at each boundary divisor.
These local weights are the coefficients of \(\log q\) before
averaging by local degrees. We may calculate geometrically after
a fixed splitting extension unramified outside the excluded set.

### The cost at a prime

Order the roots over their splitting field \(K\) of degree at most
\(7!\). Apply [OpenAI, Vojta’s conjecture and strong Bombieri–Lang,
Theorem A (1.1)](sources/openai-vojta-2026-12-11.pdf#page=2) to
\((X,D)\), degree bound \(7!\), big bundle \(\pi^*\mathcal O(1)\)
and tolerance \(1/30\). Outside a proper closed subset this gives
\[
       h_L \le \frac{\log|\operatorname{disc} K|}{[K:\mathbb Q]}
                     +N^{(1)}_K(D)+h/30+O(1).
\]
Using \(K\) in place of the field of the point is valid by the
different comparison in the proof of Corollary 1.1 there. Above a
rational prime \(q>7\), \(K\) is tame. With ramification index \(e\),
the field term costs \((1-1/e)\log q\) and the truncated boundary
term at most \((\log q)/e\), even at a crossing. Finitely many
excluded primes cost \(O(1)\) by the local different bound for
bounded degree. For the lower bound on \(h_L\) we may drop those
places and the infinite places at cost \(O(1)\) since \(L\) is
effective. All model identities, incidences and divisor pullbacks
used here spread outside a fixed finite set by finite presentation
and properness.

* At an additive prime off the exclusions there is no contact with
  \(D\). For \(e=1\) the cost is zero. For \(e=2,3\) the pullback of
  the ideal of \(Z_e\) is invertible and vanishes on the reduction,
  so a divisor over \(Z_e\) is met with order at least \(1/e\).
  For \(e=6,7\) use the two blowups. In units of \(\log q\) this gives

  | \(e\) | Cost \(1-1/e\) | Lower bound for local weight of \(L\) |
  |---:|---:|---:|
  | 2 | \(1/2\) | \(2/2\) |
  | 3 | \(2/3\) | \(3/3\) |
  | 6 | \(5/6\) | \(8/6\) |
  | 7 | \(6/7\) | \(8/7\) |

  Thus cost is at most \(14/15\) times the weight in every case.

* At a semistable prime with no collision in \(Y\), the cost is zero.
  Indeed the top depth is integral and inertia fixes all roots by
  their distinct normalized residues. At a collision the cost is at
  most one. A cluster of size three through five has relative depth
  at least one, as does a six-element cluster. Pairs have relative
  depth at least \(1/2\). Thus \(W\ge15/14\) unless we are in the
  table. For example three shallow pairs cost exactly \(15/14\)
  in this lower bound, and two shallow pairs only \(5/7\).

For the four-field refinement there are two additional estimates.

* For a finite-pair row with common total ramification the reduction
  meets a divisor over \(Z_f\). Its centre has \(c\ge3\), and
  \(b\le1\) for one pair or \(b\le2\) for two pairs, since no other
  equalities hold at the reduced point. The extra weight is at
  least \(2/2\) or \(1/2\), respectively. Added to \(5/14\) or
  \(5/7\) this exceeds \(15/14\).
* In the six-element row with common total ramification work first
  on the blowup of that point. On the chart with six distinct
  directions only the exceptional divisor \(E_0\) occurs in the
  boundary. Its coefficient in the log canonical representative
  is \(5-2\cdot15/7=5/7\). At the lifted reduction its local
  order is one. On further resolution the excess over the pullback
  of this representative is nonnegative, by the same differential
  estimate with just one boundary parameter. A divisor over
  \(Z_\infty\) meeting this chart has centre of codimension at least
  three on the blowup. Its excess is at least two, with order at
  least \(1/2\). This again suffices.

Let \(T\) denote all table primes off the exclusions, deleting
common total ramification only in the refinement. The
first two terms on the right of the height inequality together are
therefore at most
\[
                      \tfrac{14}{15} h_L+\sum_{q\in T}\log q+O(1).
\]
Combining the inequalities gives
\[
             \sum_{q\in T}\log q
               \ge h_L/15-h/30-O(1)\ge h/30-O(1).
\]
Remove the images of the exceptional sets, the centres and their
permutations. They form a proper closed subset by properness and
dimension. Take just \(S_*\) and the model exclusions first.
Configurations without a witness then have bounded height, hence
are finite by the bounded degree. Remove these points and their
conjugates and permutations too. This leaves a nonempty open
descending to unordered marked configurations by the finite
quotient. Any further fixed list costs at most the sum of its
logarithms, so the open is independent of that list. We can
intersect the opens for the two assertions. For uniformity, one
retained prime excludes the exceptional tensor for **every** large
\(p\), including that very prime, by the exact toric test. The
cyclotomic multiplier gives equality. No height bound on an
exceptional subvariety follows from this use of Theorem A.

### A fixed number field

The basic theorem also holds over any **fixed** number field \(F\)
with an \(F\)-rational mark. Use a fixed finite set of places
including those of residue characteristic at most seven. Replace
\(\log q\) by \(\log\mathrm N v/[F:\mathbb Q]\) and take depths
with \(v(F_v^\times)=\mathbb Z\), so all relative depths in the
table keep their stated values. Apply Theorem A over \(F\)
with the same degree bound \(7!\) for the splitting field \(K/F\).
By transitivity of discriminants the field term is
\[
 \frac{\log|\operatorname{disc}F|}{[F:\mathbb Q]}
 +\frac{\log\mathrm N_{F/\mathbb Q}\mathfrak d_{K/F}}{[K:\mathbb Q]},
\]
where \(\mathfrak d_{K/F}\) is the relative discriminant ideal.
The first term is constant. At a tame place the second costs
\(1-1/e\) in the new units and the truncated count at most \(1/e\).
The same local proofs and finiteness argument apply. The threefold
alternative and toric test give symplectic containment. For all
sufficiently large \(p\), \(F\) is unramified at \(p\) and
\(\mathbb Q(\zeta_p)\) is totally ramified there, so their
intersection is \(\mathbb Q\) and the multiplier is onto.
The open and bound may depend on \(F\). This gives no uniform
control of the base discriminant for varying fields of bounded degree.

### When rank one is forced

In the four-field refinement, off the exceptional subset, absence of
rank one outside common total ramification forces a product of
two-node primes of logarithmic size at least \(h/30-O(1)\). At those primes the normalized
septic discriminant has valuation two, from two separate unit-thickness
nodes. Squarefulness alone loses precisely this distinction. In particular
if the branch permutation group contains no double transposition,
the table forces rank one. At a two-pair prime the nontrivial
inertia element must interchange the two members of each pair
(their difference has nonintegral valuation), and fixes the
remaining roots since their normalized residues are distinct.

## Prescribing the inertia orders

**Proposition (Dense configurations with prescribed inertia).**

Fix disjoint finite sets of primes \(A,S\), with \(q>7\) for
\(q\in A\). Assign each \(q\in A\) a number \(e_q\in\{2,3,6,7\}\)
and require at least one assignment of seven. A Zariski dense set
of marked configurations modulo permutation has a realization over
\(\mathbb Q\) with the following properties.

* There is exactly one rational Weierstrass point and \(J\) has full
  Mumford–Tate group. For every quadratic character \(\chi\),
  including the trivial one, \(J^\chi(\mathbb Q)[3]=0\).
* The additive set is exactly \(A\). At each of its primes the
  curve has potentially smooth reduction and the inertia order on
  the branch line is \(e_q\). The curve has good reduction on \(S\).

In particular the two isolated symmetry types can occur together,
arbitrarily often, even after restricting to the open of the theorem.

Use \(y^2+y=g(x)\) for a monic integral septic \(g\). At two the
affine chart is smooth by the derivative in \(y\). With \(s=1/x\)
and \(w=s^4y\) the other chart has \(w^2+s^4w=s+O(s^2)\), smooth
at the unique point over infinity. At odd primes prescribe the
completed septic \(f=g+1/4\). For \(q\in A\) put \(e=e_q\) and
write \(7=me+b\), \(b\in\{0,1\}\). Impose
\[
              f(x)\equiv x^b\prod_{j=1}^m(x^e-jq)
                    \pmod {q^{m+1}} .
\]
With \(\pi^e=q\), the polynomial \(\pi^{-7}f(\pi X)\) is integral
and reduces to \(X^b\prod_{j=1}^m(X^e-j)\), squarefree since \(q>7\).
Indeed the error has valuation at least \(m+1-7/e>0\).
Hensel lifting over an unramified extension of \(\mathbb Q_q(\pi)\)
splits it. Each original difference has valuation \(1/e\), so
the root ramification index divides \(e\) by the splitting
extension and is divisible by \(e\) by the value group. After also rescaling
the ordinate by a square root of \(\pi^7\) we have smooth reduction.
The top cluster is principal of nonintegral depth, ruling out
semistability by DDMM, Theorem 10.3(1). At a prime assigned seven
the septic is Eisenstein, so infinity is the only rational branch
point. Quadratic twisting preserves the branch action, the cluster
depths and potential smooth reduction.
Order seven thus rules out any inertia-fixed three-torsion by the
[one-mark cubic inertia proposition](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#one-mark-and-three-torsion).

For the good prime 7 prescribe
\(f\equiv x^7-3x^4+3x+1+x^2/4\bmod 7\).
This is the \(C_1\) row of the
[transvection and Frobenius test](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#checking-the-mumfordtate-hypothesis),
since multiplying \(f\) by four just rescales the ordinate. Its
Frobenius polynomial is irreducible modulo 23 with trace \(-3\).
At 3, 5 and the odd primes of \(S\) other than 7 prescribe the
squarefree \(x^7+1\). Choose another prime
\(r>7\) outside \(A\cup S\) and different from 23. Prescribe
\(f\equiv x^2(x^5-1)\bmod r\). This gives one node, hence a
transvection on \(V_{23}J\). Together with Frobenius at 7 this gives
the full Mumford–Tate group by the cited test.

It remains to prevent any other additive primes. First fix the
six nonconstant coefficients below the leading term subject to
these congruences and \(\operatorname{disc}(f')\ne0\). Such choices
are Zariski dense by the Chinese remainder theorem, since the
discriminant condition is open and holds for \(x^7+x\). Any
remaining prime \(l\) allowing a triple root divides this nonzero
integer. For each such \(l>7\), the common zeros of \(f',f''\)
give at most five forbidden residues for the constant term,
since \(f''\) has degree five modulo \(l\). Avoid them and meet
all earlier congruences by the Chinese remainder theorem. There
are infinitely many choices. At every remaining prime the special
fibre is smooth or integral nodal, since the septic is monic of odd
degree with multiplicities at most two. Resolving a node subdivides
its loop and gives semistable reduction.
The good fibre at 7 already guarantees smoothness in characteristic
zero. Infinitely many constants over a dense set of the other
coefficients give density in monic septic space. The map to
unordered marked configurations is dominant since the roots
of a monic septic can be any seven distinct finite points.

## Avoiding any fixed list of witness primes

**Proposition (Density with moving witnesses).**

For every finite list of primes and every \(n\), a Zariski dense
set of marked configurations modulo permutation has a realization
over \(\mathbb Q\) with the following properties. There is exactly
one rational mark, the Mumford–Tate group is full, the rational
three-rank is two, the joint splitting group is \(S_3^4\), and at
least \(n\) primes are additive. All additive primes are greater
than seven and give potential smooth reduction. No prime on the
list is semistable of toric rank one or two.

We use the [quintic construction and its notation](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#constructing-both-norms).
First take the B parameter close to 3 at the finitely many places
needed for the original construction, with the following changes.

1. At two the reduced equation in the integral chart is
   \(y^2+(x^3+x^2+x)y=x^4\). It has nodes at zero and infinity.
   At the other geometric zeros of the mixed coefficient the
   derivative in \(x\) is nonzero. The fibre is integral, since
   two sections would meet at all four zeros. At 3 and 5 there are
   two finite double roots and no other multiple roots. Keep these
   three reductions temporarily for the anchor. All three have
   toric rank two and will be replaced below.
2. At 13 keep the additive fibre. The other bad primes of the seed
   are \(17,233,1831,159023,999907\). At each that is on the list
   take parameter 1 modulo the prime, giving good reduction.
   These changes do not affect irreducibility at 31, the independent
   squareclasses at \(167,73,11,317\), the Eisenstein tests at 13
   or the good Frobenius at 19. At any remaining listed prime take
   the good seed reduction.
3. At all remaining fixed exceptions in the reduction argument keep
   the seed conditions. Impose \(n\) additional additive primes as
   in [family B](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#reduction-at-all-primes),
   outside the list and the preceding primes. To replace the
   monodromy test at 17, choose a further prime outside these sets
   dividing a value of \(Q\) from the B row. Such primes are infinite.
   Indeed given any finite set, substitute \(t=t_0+Q(t_0)M k\)
   with \(M\) their product and \(Q(t_0)\ne0\). The quotient by
   \(Q(t_0)\) is 1 modulo \(M\) and unbounded. Away from the leading
   coefficient and discriminant take a simple root and prescribe
   valuation one by lifting modulo the prime square.

The Chinese remainder theorem now gives infinitely many anchors.
The new node and the same good Frobenius at 19 give the
[transvection proof of full Mumford–Tate group](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#checking-the-mumfordtate-hypothesis).
All these assertions so far concern just a curve in configuration
space. We explain why the anchors can be varied in five dimensions.

### Varying the quintic

Write \(A=z^5+az^4+bz^3+cz^2+dz+e\) and use
\(m=a(e-c)+b(c-d)+d-e\). This agrees with the B clearing factor.
In the linear system the outer two equations give \(B_1=e-d\)
and \(B_4=a-1\) for the corresponding coefficients of \(B(z)\)
when \(e\ne0\). The remaining determinant is \(-m\).
Thus \(mB\) has polynomial coefficients of degree at most three
in the parameters by Cramer's rule. In particular \(U,V\) have
coefficient degrees at most four, \(G_1,G_2\) at most nine and
\(F\) at most eighteen, using homogeneity of the quintic resultants.
The norm identities persist on this open domain. Put
\[
 S=\operatorname{Res}_z(A,z^2+z+1),\qquad T=\operatorname{lc}_x(U)/S .
\]
Then \(T\) is a polynomial of degree at most two and
\(\operatorname{lc}_x(F)=4(mST)^3\). To see the divisibility,
at a generic point of either hyperplane \(A(\zeta)=0\) for
\(\zeta\) a primitive cube root, the polynomial
\((z-1)A B\) vanishes at \(1,\zeta\). With the missing powers
its restriction to \(z^3=1\) is a linear combination of \(1,z^2\),
hence zero. This kills the leading coefficients of both cubics
and forces \(B(\zeta^2)=0\). Both quintic norms lose their leading
terms, so \(S\) also divides the quartic coefficient of \(G_1\).
Here \(m\) does not vanish identically on either hyperplane, as
is seen from its displayed formula. The first norm identity now
gives \(S^{i-4}\mid [x^i]F\) for \(i=5,6,7\).

Take an affine line in quintic space through an anchor with new
coordinate \(u\) vanishing there. We need the following open
conditions on the anchor and direction.

* \(m,S,T\) are quadratics with squarefree product. At \(S=0\)
  the two quartic and cubic tests of the original
  [outer chart](ABELIAN_THREEFOLD_MARKED_WEIERSTRASS.md#reduction-at-all-primes)
  hold. At \(mT=0\) the septic drops to degree six with no finite
  triple root.
* After division by \(m^3T^3S^9\), the two resultants of \(F\)
  with \(F_x,F_{xx}\) are coprime of degrees \(234-30,216-30\)
  in \(u\).

For openness of the first conditions use the finite root schemes
of the quadratics. At the degree drop the leading sextic coefficient
is required nonzero, so a finite triple cannot escape to infinity
in the degree-six test. For the second, both fixed-degree resultants
are divisible by the leading coefficient since setting it to zero
makes both inputs drop degree. At a root of \(S\), four roots stay
finite and three have simple poles by the outer chart. The derivatives
at the latter have pole orders at most three and two respectively,
by the coefficient divisibilities. The resultant product formulas
thus give orders at least \(3\cdot6-3\cdot3=9\) and
\(3\cdot5-3\cdot2=9\). The degree bounds before division follow
from \(18(7+6),18(7+5)\). This proves the claimed openness by an
ordinary resultant of the two quotients.

The test is nonempty. At the B seed 3 take direction
\(z^4+3z^3-6z^2+2z-5\). The exact calculation gives
\[
 m=-23u^2+2u-3,\quad S=61u^2-17u+13,\quad
 T=-(u-1)(17u+12).
\]
The two resultants have degrees 234 and 216 with gcd of degree 30,
and the remaining tests pass. Thus for all but finitely many
B anchors the open set of directions is nonempty, even though the
seed itself may be prohibited by the list. Choose such an anchor
\(A_0\) and write the quintic on a line as \(A_0+uV\), where
\(V\) has degree at most four. At \(2,3,5\) impose congruences on
\(V\) so that \(A_0+V\) is sufficiently close to the following
quintics, respectively.

| Prime | Quintic | \(m\) | Reduction |
|---|---|---:|---|
| 2 | \(z^5-2z^4-2z^3+z^2-2\) | 6 | two components, four nodes |
| 3 | \(z^5-2z^4-3z^3-z-2\) | 2 | smooth |
| 5 | \(z^5+z^3-6z^2-6z-2\) | \(-4\) | smooth |

At the last two primes the leading coefficient and discriminant
are units. At two put \(x=X/2,\ Y=4(2y+h)\) with
\(h=X^3+X^2+X\). Then \((F(X/2)/16-h^2)/4\) is integral and
reduces to \(X^5+X^4\). The equation \(y^2+hy=X^5+X^4\) splits
into the sections \(X^2+X\) and \(X^2+X+h\). They meet transversely
at all four simple zeros of the homogeneous quartic for \(h\),
including infinity. This gives a stable fibre with graph rank
\(4-2+1=3\). All three tests persist for \(u\) sufficiently close
to one at these primes. The integral directions satisfying the
congruences still form a Zariski dense set after imposing the
nonempty open conditions.

On each of these lines the preceding tests spread away from
finitely many primes. At all other primes, for integral \(u\),
the only cases are an octic with at most double roots or the
four-plus-three outer chart. Both are semistable by the original
reduction proof. At 2, 3 and 5 use the new
conditions. At all other exceptions and prescribed primes take \(u\) sufficiently close to zero.
The anchor tests are open there, including its nonzero valuations,
nodal or smooth charts, and smooth model after cubic scaling at
the additive primes. This keeps the required properties for
infinitely many integral \(u\) on each such line after excluding
degenerate parameters. An open set of directions with infinitely
many points per line gives Zariski density in quintic space by
restricting any vanishing polynomial to the lines.

Finally the map from this open quintic domain to unordered marked
configurations is generically finite. On a given geometric curve
the ordered independent torsion classes have finitely many choices.
Their two functions, unique up to scalars, determine the normalized
coordinate by the zeros of the odd multipliers and the mark.
For any chosen ordinate in this coordinate the two functions can
then be normalized to odd multipliers \(x,x-1\). Their even parts
determine
\((x-1)G_1+xG_2=2m^3 N_A\) up to common scalar. Generically
\(A(1)\ne0\), so \(N_A\) has degree five and its roots recover
the roots of \(A\) up to finitely many choices from
\(z^3=x/(x-1)\). A change of ordinate only rescales the even
parts together. This proves generic finiteness, hence dominance
by the dimension five on both sides. This establishes density.

## Evidence and remaining question

Run `gp -fq research/arithmetic/verify_threefold_marked.gp`
from the repository root. The internal PARI/GP 2.15.4 replay
checks both simple factors, regular interpolation, the sample
direction, the three small-prime charts and all five good substitutions in `movingfactor`,
`directions` and `avoidance`, as well as the earlier seed tests.
The same replay checks the good fibre at 7 used for
prescribed inertia in `examples` and `testcurve`. The two blowups,
the height comparison, the congruence construction, the boundary
calculation, specialization on the six-cycle and the density
arguments are written deductions. Independent mathematical review is pending.

The remaining rank-one question includes configurations on the
exceptional closed subset and those whose small witnesses are all
two-node fibres. Under the reduction hypotheses, the remaining uniformity
question for one marked point, with or without three-torsion,
concerns the exceptional subset. There is no claim that
the four-field condition avoids that subset. In particular the
two rational lines were treated separately, since a fixed line
could be contained in it.
