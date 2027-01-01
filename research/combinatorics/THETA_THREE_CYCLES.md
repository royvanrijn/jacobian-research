# Three-prime entries and five-prime Pfaffians at 431

Use the [integral form of level 1724](CODE_THETA.md#the-form-and-the-uniform-identity)
with coefficients \(c(n)\), \(c(3)=1\), attached to
\(E=[1,-1,1,-9,-8]\). Let \(V=E[2]\), \(F=\mathbb Q(V)\) and set
\[
 \mathcal Q_-=\{q\nmid862:\ q\text{ prime},\ q\equiv3\bmod4,\
                         X^3-X-8\text{ irreducible modulo }q\}.
\]
This is the entire negative prime-discriminant family with three-cycle
Frobenius on \(V\). It has natural density **\(1/6\) among primes**.
Both \(3,7\bmod8\) work. There is no adjacency test, old-prime square
test or additional fixed factor.

For every \(m\) we can choose fixed primes \(p_1,\ldots,p_m\) so that
the following holds. Form a binary alternating matrix \(M(q)\) with
upper triangle
\[
 M_{ij}(q)=c(qp_ip_j)/4\bmod2 .
\]
It is uniform in the prime limit on \(\mathcal Q_-\), even in each
compatible fixed reduced progression. For **every** \(q\) in the family
and \(i<j<k<l\),
\[
 \boxed{\quad c(qp_ip_jp_kp_l)/16\bmod2
    = M_{ij}M_{kl}+M_{ik}M_{jl}+M_{il}M_{jk}.\quad}              \tag{1}
\]
Equivalently the five-prime coefficient is congruent modulo 32 to
the sum of the three products of complementary three-prime
coefficients. The three-prime test is \(4\bmod8\) and the five-prime test is
\(16\bmod32\). A specified matrix has relative density
\(2^{-\binom m2}\). A specified four-set gives a one with probability
\(28/64=7/16\), since for each nonzero triple in its first row
exactly four complementary triples have dot product one. The
quadratics have the joint law of these polynomials of the same matrix.

For instance \(13,181,241,653\) work in that order. At \(q=23\) the
six coefficients in lexicographic order are \(4,24,20,28,-8,4\).
The two nonzero products in (1) cancel and the last coefficient is
\(-128\). The [certificate below](#an-explicit-four-prime-pool)
proves that this pool works beyond the primes used to find it.

## Signed three-cycle twists

Use the [Selmer graph](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
on transpositions. The fixed primes are distinct vertices in
\(\mathcal P_1=\{p\equiv1\bmod4:(p/431)=-1\}\). For a set \(T\) of
labels write \(P_T=\prod_{i\in T}p_i\), and identify
\(K_T=\ker A[T]\) with its marked space of classes in
\(H^1(\mathbb Q,V)\) via the vertex classes \(a_i=a_{p_i}\).
Extend vectors by zeros. Write \(B_T(u)\) for the first Cassels–Tate
form of \(E^{(uP_T)}\), with \(1/2\) identified with \(1\in\mathbb F_2\).
Use \(u=1\) for the reference. For this section allow **all** odd good
three-cycle primes, with \(u=q^*=(-1/q)q\).

**Theorem (Signed changes of the first pairing).**
The full two-Selmer space is \(K_T\) for every \(T\) and \(q^*\).
The changes \(B_T(q^*)+B_T(1)\) agree on the intersections of the
marked spaces. On an edgeless set \(X\) of \(m\) vertices the
\(\binom m2\) changes are jointly uniform in natural density, also
after any compatible fixed congruences. In particular the actual
entries on their respective pair twists are jointly uniform.

For \(b\) independent linear readings of the changes a governing
field retaining the \(m\) cocycles and residual action has degree
\(6\cdot4^m2^b\). Including \(i=\sqrt{-1}\) to select the negative
family gives degree \(12\cdot4^m2^b\). These are degrees of the
specified constructions. No minimality is claimed.

### The local conditions

The residual group is \(S_3\) with sign field
\(\mathbb Q(\sqrt{-431})\), from the cubic above. Thus
\((q/431)=(-431/q)=1\) for a three-cycle. The sign field is the
only quadratic subfield of \(F\), so \(F\) is disjoint from
\(\mathbb Q(\zeta_8)\). Chebotarev gives density \(1/3\) for all
three-cycles, \(1/12\) per odd residue modulo eight. A progression
is compatible with \(\mathcal Q_-\) precisely when its simultaneous
conditions with \(3\bmod4\) and a nonzero square modulo 431 are
soluble. Indeed the cyclotomic intersection is at most the sign field.

At \(q\), Frobenius minus one is invertible. The unramified and tame
inertia terms of \(H^1(\mathbb Q_q,V)\) both vanish. They use the
coinvariants and the invariants respectively, since \(q\) is odd
and the mod-two cyclotomic action is trivial. At each old ramified
vertex the Kummer line is independent of the unit part. It is the
unique singular line transverse to the unramified line in the common
quadratic plane, by [Mazur–Rubin, Lemma 2.11](https://arxiv.org/pdf/0904.3709#page=7)
and [Klagsbrun–Mazur–Rubin, Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1111.2321#page=12).
The other good odd places use unramified conditions.

At the remaining places apply [Mazur–Rubin, Lemma 2.10(iii)–(v)](https://arxiv.org/pdf/0904.3709#page=7).
The following details also specify the **induced** local conditions
needed for comparing changes on different supports. Write \(L_v\)
for the quadratic algebra of \(q^*\) at \(v\).

* At two \(q^*\equiv1\bmod4\). For \(q\equiv7\bmod8\), \(-q\)
  is square. For \(q\equiv3\bmod8\), \(-q\equiv5\bmod8\) defines
  the unramified quadratic extension. All base twists have good
  reduction. In the split case use equality of Kummer images under
  unramified twisting on each copy. In the field case every ratio
  of base parameters is \(1\bmod4\) and hence square over \(L_2\).
* At 431 the base twists have multiplicative type \(I_1\) and every
  twist parameter is a unit. In the negative family **\(-q\) is a
  nonsquare** since \((-1/431)=-1\). The extension is unramified
  quadratic, over which every rational local unit becomes square.
  For positive \(q^*\) use the odd multiplicative valuation on both
  split copies.
* At infinity the discriminant remains negative. Complex conjugation
  acts by a transposition, so the kernel and image of \(1+\mathrm{conj}\)
  on \(V\) coincide and \(H^1(\mathbb R,V)=0\). In the negative
  case the induced condition is over \(\mathbb C\), with zero
  \(H^1\) as well.

Whenever a ratio becomes square the twist isomorphism induces the
given marking on two-torsion, independently of the square root.
This proves the Selmer assertion and the required comparisons of
middle local conditions at these three places.

### Comparing the pairings

[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
assumes triviality of the twisting character at the old bad places,
two, infinity and any additional ramification of the primitive.
Its proof, (3.5)–(3.6), gives the calculation at \(q\). We keep
the other local terms. This extends the [comparison for positive
primes, (16)–(19)](THETA_INTERVALS.md#keeping-a-constant-density-of-moving-primes).

Let \(x,y\) be common classes, using the same representative cocycles
throughout. Set \(\chi=\chi_{q^*}\), where \(\chi_d\) denotes the
additive quadratic character of \(\sqrt d\). By [Morgan–Smith,
Example 4.6 and §8.2, (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35)
the sum pairing uses
\[
 0\longrightarrow V\xrightarrow{\Delta}
 \operatorname{Ind}_{\ker\chi}^{G_{\mathbb Q}} V
 \xrightarrow{+} V\longrightarrow0
\]
with sum, induced Kummer and intersection conditions. Take
\(d\gamma=x\cup_e y\), using the additive Weil pairing \(e\).
Such a primitive exists by local Kummer isotropy and Brauer
reciprocity. As in [(15)](THETA_INTERVALS.md#governing-fields-for-simultaneous-first-pairings),
remove extraneous odd inertia by adding the corresponding quadratic
characters. Outside two, 431 and the old support the inputs are
unramified, so the restriction of the primitive to inertia there
is a character and only the tame quadratic one can occur.

The cochain \(f=(x,0)\) satisfies \(df=\Delta(\chi\cup x)\).
For a local cocycle lift \(f_v\) of \(x\) in the middle condition,
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
gives the contribution
\[
 \operatorname{inv}_v\big(\Delta^{-1}(f-f_v)\cup_e y
                                  +\chi\cup\gamma\big).          \tag{2}
\]
The correction has the required differential by the cup rule.
At a split place take \(f_v=f\). At an unramified good odd place
with all cochains unramified, lift the Frobenius value through the
sum map to an unramified cocycle. The local two-cocycle inflates
from the residue group and has zero invariant.

Compare two old supports on classes in both old kernels. Wherever
their membership differs, \(x,y\) lie locally in both transverse
lines and hence vanish as classes. If \(x=dP\) locally, the same
coboundary \(d(P,0)\) works for either curve, including at \(q\).
At a shared ramified vertex either \(\chi\) splits or its unramified
quadratic extension makes the ratio of base units square. At two,
431 and infinity use the induced comparisons above. Thus the same
local lifts can be used in (2) everywhere, proving agreement of
the changes. We have compared the entire expression, including its
primitive term even at places with zero local classes.

### The joint distribution

Work first on the pair \(a,b\) of an edgeless set with
\(x=a_a,\ y=a_b\). Normalize \(\gamma=\gamma_{ab}\) outside
\(2,431,p_a,p_b\). At \(\tau=\mathrm{Frob}_q\) let
\(P=(\tau-1)^{-1}x(\tau)\). The lift \(d(P,0)\) gives the cup
of \(\chi\) with the unramified character \(\gamma+e(P,y)\).
Its invariant is the Frobenius bit of that character since \(\chi\)
is ramified. Thus the term at \(q\) is
\[
                 \psi_{ab}(\tau)=\gamma_{ab}(\tau)+e(P,y(\tau)).
\]
It is conjugacy invariant by Morgan's Remark 3.2, with \(P\) replaced
under conjugation by \(g\) by \(gP+x(g)\).

For fixed data (2) at each old place depends only on the local
character and is zero for the split character. There is just one
other possibility at each place. The bits for that possibility are
\[
\begin{array}{c|c}
 v & \text{bit evaluated at }\tau\\ \hline
 2 & \chi_2\\
 431,\ \infty & \chi_{-1}\quad\text{at each}\\
 p_a,\ p_b & \chi_{p_a},\ \chi_{p_b}\quad\text{respectively}.
\end{array}
\]
Indeed \(q^*\equiv5\bmod8\) exactly when \((2/q)=-1\), and
\((q^*/p)=(p/q)\) by reciprocity. Hence the total correction to
\(\psi\) is a fixed binary linear combination of these characters.
Add that combination to \(\gamma_{ab}\) to read the entire change at
\(\tau\). This absorbs the old invariants without imposing any
splitting or assuming that either nonsplit invariant is zero.

By [simultaneous evaluation](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
the \(m\) cocycles give \(V^m\) over \(F\), even after cyclotomic
base change. On the common kernel of the action and cocycles the
corrected primitives are conjugation-invariant characters by their
differentials. For \(g,h\) fixing \(V\) we have
\[
 \gamma_{ab}([g,h])=e(a_a(g),a_b(h))+e(a_a(h),a_b(g)).
\]
Take evaluations supported at \(a\) and \(b\) respectively with
pairing one. Left multiplication by this commutator fixes all
cyclotomic and cocycle data and toggles only the indicated entry.
All data factor through a finite Galois quotient by continuity.
For \(b\) independent linear combinations retain the corresponding
combinations of primitives on the common kernel. They therefore
give exactly \(2^b\) lifts, proving both degrees. Chebotarev on the
conjugacy-invariant tests gives uniformity. The reference entries
are fixed translations.

Finite ramification is confined to \(2,431,X\), so the root
discriminant is at most \(862 P_X n\) in degree \(n\) by the
[different bound](THETA_INTERVALS.md#governing-fields-for-simultaneous-first-pairings).
For the [finite counts (20)–(21)](THETA_INTERVALS.md#finite-counts-for-a-given-pool)
on \(\mathcal Q_-\) use \(M_{\rm main}=I/6\) in place of \(I/12\)
and \(n=24\cdot4^m\) for each nontrivial parity, updating \(R,U\)
there accordingly. The signed test still cancels on each abelian
fibre by the same commutator, and the denominator uses \(F(i)\).
The two estimates retain their respective unconditional and GRH
hypotheses.

## Reading one form on many supports

Return to \(q\in\mathcal Q_-\), so the twist is directly by
\(-qP_T\). For even \(|T|\), put \(r_T=\dim K_T\), also even.
Then \(qP_T\equiv3\bmod4\) and \((-qP_T/431)=-1\). This is an
odd fundamental discriminant after negation. The [local indices](../arithmetic/HECKE_431_ORDINARY.md#notation-and-local-data)
are two per old prime and one everywhere else, including \(q\).
The [theta identity (1)](CODE_THETA.md#the-form-and-the-uniform-identity)
and the [ordinary comparison (6)](../arithmetic/HECKE_431_ORDINARY.md)
give, with infinity allowed,
\[
  2v_2(c(qP_T))=|T|+
       \operatorname{length}_{\mathbb Z_2}
          \operatorname{Sel}_{2^\infty}(E^{(-qP_T)}/\mathbb Q)
       \ \ge\ |T|+r_T.                                         \tag{3}
\]
Indeed \(V\) has no rational invariants, so the subgroups killed
by two and four are the two- and four-Selmer groups. Length equals
\(r_T\) precisely when the group is killed by two, equivalently
when \(2\operatorname{Sel}_4=0\). Any element of higher order
would give an element of order four. This image is the radical
of the alternating first form by [Morgan–Smith, Theorem 1.3 and
Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5) and
[§8.1 of the code manuscript](../../unpublished/universal-binary-codes/main.tex).
Thus in any basis of the kernel
\[
  2^{-(|T|+r_T)/2} c(qP_T)\bmod2
                         =\operatorname{Pf}(B_T(-q)).           \tag{4}
\]
Over \(\mathbb F_2\) the Pfaffian equals its square, the determinant.
The empty Pfaffian is one. In particular \(c(q)\) is odd. The
coefficient conclusions throughout depend on the internal ordinary
comparison. The signed pairing theorem does not use it.

**Theorem (Simultaneous principal Pfaffians).**
On every edgeless pool \(X\) the three-prime bits \(M_{ij}\) are
jointly uniform. Put
\[
 (C_T)_{ij}= (B_T(1)+B_{\{i,j\}}(1))(a_i,a_j),\qquad i<j\text{ in }T ,
\]
extending by symmetry with zero diagonal. For every even \(T\subseteq X\),
\[
       c(qP_T)/2^{|T|}\bmod2
                         =\operatorname{Pf}(M(q)[T]+C_T).        \tag{5}
\]
One can choose \(X\) arbitrarily large with **all** \(C_T=0\).
Then \(M(q)=B_X(-q)\) in the marked basis, including for odd \(m\).

**Proof.** On an edgeless support \(r_T=|T|\), so (4) on a pair
reads its actual entry. The signed theorem identifies the changes
on every larger set, giving (5). To remove the constant matrices,
use the [independent insertion lemma](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing)
with all \(d_{k;ij}=0\). Only its fixed-prime conclusion is needed.
It supplies edgeless vertices \(1\bmod8\), \(13\bmod431\), each
one modulo all preceding vertices. Inserting any third vertex on
any old support preserves each existing entry. Inserting the
remaining vertices successively gives \(B_T(1)=B_X(1)|_T\) for
every \(T\), proving the claim by the signed comparison. This
choice precedes the varying prime. In particular (1) holds without
reading an offset or conditioning on a pivot.

### Arbitrary planes

**Corollary (A uniform form on the whole prime family).**
For any list of planes in \(W=\mathbb F_2^t,\ t\ge2\), single
coefficient bits give the evaluations of one uniform alternating
form on those planes. At most \(17t\) fixed primes suffice for all
planes, with \(2t-1\) factors per index including \(q\). For a list
of polynomial size the respective bounds are
\(4t+O(\sqrt{t\log t})\) and \(3t/2+O(\sqrt{t\log t})\).
Uniformity here means the limiting uniform law on the evaluation
code, for every compatible progression.

**Proof.** Identify \(W\) with the edgeless core \(X\) just chosen.
Use the [helper construction](THETA_GRASSMANN.md#reading-arbitrary-planes)
directly on \(W\). For a list of linear forms \(\lambda_h\), choose
the primes \(h\) as in [Lemma 8.3 of the manuscript](../../unpublished/universal-binary-codes/main.tex).
They have the prescribed rows, zero mutual edges and
\(B_{X+h}(1)=B_X(1)\) on \(\ker\lambda_h\). Here \(X+h\)
means adjoining \(h\).

For a subset \(H\) of helpers the reference equality persists on
\(\bigcap_{h\in H}\ker\lambda_h\). Indeed insert in order. Compare
the insertion of \(h\) alone with its insertion after the earlier
helpers, using (2) with character \(\chi_h\). It splits at two,
infinity and all earlier vertices. At \(h\) the inputs are locally
zero by the row equation. At 431 the extension is unramified
quadratic so all parameter ratios become square. The same lifts
work everywhere. Now delete any unwanted core vertices, retaining
\(T\subseteq X\). Compare deletion of \(p\) with its deletion
from the full core alone, on inputs in
\[
                  W_T\cap\bigcap_{h\in H}\ker\lambda_h ,
       \qquad W_T=\langle a_j:j\in T\rangle .
\]
They are common classes at every step and vanish locally at \(p\)
by independence of the core. The character of \(p\) splits at
all other vertices, including helpers by reciprocity, at two and
at infinity. At 431 use the same unramified quadratic argument.
Thus (2) transfers the zero reference change. The signed theorem
on the intersection for \(T\cup H\) and \(X\) now transfers the
reference equality to the actual forms for every \(q\).

For a plane in \(W_T\), write \(s=|T|\) and
take \(s-2\) helpers restricting to a basis of its annihilator
in \(W_T^\vee\). Their independent columns force their own
coordinates to zero and their rows leave precisely the plane.
Equation (4) gives its evaluation as
\(c(qP_{T\cup H})/2^s\bmod2\), with \(2s-1\) factors.
A change of plane basis has determinant one. Taking \(T=X\),
the [blocking argument](THETA_GRASSMANN.md#reading-arbitrary-planes)
uses \(16t\) helper rows. For polynomial lists use the
[random basis and restricted rows](THETA_GRASSMANN.md#counting-helpers-and-factors)
with \(s=3t/4+O(\sqrt{t\log t})\) and \(3t+O(\sqrt{t\log t})\)
shared helpers. Linear evaluation gives the uniform image law.
In particular the [random puncturing result](THETA_GRASSMANN.md#the-distance-of-a-random-puncturing)
applies on the entire family. The half-density upper bound there
concerns moving transpositions.

## How large can the population be?

**Theorem (Sharp prime density for the entry matrix).**
Fix any edgeless pool as above and use the same raw three-prime
bits. On finite unions of residual Frobenius types with fixed congruence
conditions, \(\mathcal Q_-\) is the largest population up to density
zero giving uniform entries for \(m\ge2\). For \(m\ge4\), even an
arbitrary selection of primes giving the full uniform matrix law
has upper prime density at most \(1/6\). These assertions concern
fixed multipliers and the displayed normalization. They do not
bound other encodings or a single projected bit under arbitrary
selection.

**Proof.** Omit the finitely many old or bad primes. When
\(q\equiv1\bmod4\) the indices are one modulo four and all
coefficients vanish by the norm lattice definition. For moving
transpositions \(q\equiv3\bmod4\), \((-qP_T/431)=1\) on every
even support. A nonzero trace-zero vector of norm \(qP_T\) would
square to \(-qP_T\), a nonzero local square at 431. Factoring its
polynomial in the division algebra there forces the vector to
be scalar, impossible for a nonzero trace-zero vector.

It remains to consider \(q\equiv3\bmod4\) split completely in \(F\),
a set of prime density \(1/12\). Now the local Tamagawa number at
\(q\) is four. Thus (3) has the extra summand two on the right
of the equality. In particular \(c(q)\) is even. For edgeless \(T\)
let \(L_T:W_T\to V\) have columns the unramified values
\(v_i=a_i(\mathrm{Frob}_q)\). A change of Frobenius representative
acts by a common \(\mathrm{GL}_2(\mathbb F_2)\) on the columns.
The common Selmer space of the reference and negative twists is
\(\ker L_T\) by transversality at \(q\) and the other unchanged
conditions. Hence the new dimension is at least \(|T|-2\), giving
divisibility by \(2^{|T|}\). If \(\operatorname{rank} L_T<2\)
the bit at that scale vanishes.

If \(L_T\) is onto, the new space is **exactly** \(\ker L_T\).
Indeed the localization of any new class pairs to zero with every
old localization at \(q\) by reciprocity and isotropy elsewhere.
The latter fill the unramified Lagrangian in the four-dimensional
local space. Its orthogonal is itself and the new ramified
condition is transverse, forcing zero localization. In particular
on a pair the bit is one exactly at rank two. Consequently
\[
                 M_{ij}=\det(v_i,v_j),\qquad \operatorname{rank}M\le2 .
                                                                    \tag{6}
\]
Here the columns are uniform in \(V^m\) before simultaneous
conjugation, even with compatible congruences, by the same evaluation
argument. A single bit has probability \((3/4)(2/4)=3/8\).
All other excluded types give zero. Thus \(c(q)\) odd characterizes
\(\mathcal Q_-\) among odd good primes, using (4) for the converse.
Adding any positive mass of these types to the three-cycle law
gives a marginal strictly below one half.
In particular on all \(q\equiv3\bmod4\) square modulo 431 the
probability is \(11/24\). The three-cycles comprise two thirds of
this population and one third of all primes \(3\bmod4\).

For the stronger density bound take one alternating matrix of rank
four on the first four labels and zero elsewhere. Outside
\(\mathcal Q_-\) it never occurs by (6) and the vanishing cases.
Its absolute prime density is therefore \(2^{-\binom m2}/6\).
In any sample with the uniform limiting law its relative frequency
tends to \(2^{-\binom m2}\). Comparing counts gives the upper
density bound, without assuming the sample has a density.

If only uniformity of the raw matrix is required and selection
by the output is allowed, the maximum for \(m=2,3\) is \(11/48\).
Each nonzero alternating matrix then has rank two and occurs for
exactly six choices of the two rows in (6), the ordered bases of
its row space. Its absolute density is
\(2^{-\binom m2}/6+6/(12\cdot4^m)\). The zero matrix is more
frequent. Keep all nonzero outputs and take the required fraction
of zeros in order of increasing prime to equalize the masses.
Multiplying the displayed density by \(2^{\binom m2}\) gives the
bound and attainment. This selection does not give a common
marked Selmer basis, and these dimensions have no four-set probe.

**Failure of the quadratic identity at split primes.** On any fixed
four-set the right side of (1) vanishes by (6). The left side is
one with relative density \(105/256\) among these split primes.
Indeed the two rows of \(L_T\) are linearly independent with probability
\(15\cdot14/16^2\). At rank two the new space is the remaining
plane and the same length argument reads its actual first pairing.
Fix the orbit of the columns under simultaneous conjugation, so
the kernel plane and a basis \(x,y\) are fixed. In (2) compare
with the reference four-set. At \(q\), Frobenius now acts trivially
on \(V\) and \(x(\tau)=y(\tau)=0\), so use \(P=0\). The local bit
is \(\gamma_{xy}(\tau)\), conjugacy invariant here by the
coboundary equation. Old terms still depend only on the indicated
quadratic labels. Since \(x,y\) are independent, a commutator
with complementary evaluations toggles this bit while fixing the
columns and those labels. Chebotarev gives probability \(1/2\)
on every such orbit, proving the stated failure rate.

## An explicit four-prime pool

**Proposition (A certificate for all negative three-cycle primes).**
For \(X=(13,181,241,653)\) the matrix \(C_X\) in (5) is zero.
Edgelessness alone does not suffice.

**Proof.** The following direct counts list the six three-prime
coefficients in order \(12,13,14,23,24,34\) and the five-prime
coefficient. The cubic has no root modulo any of the eight primes.
All fixed primes are transpositions in \(\mathcal P_1\). The
row at 3 has all six entries divisible by four, proving
edgelessness by the [first-bit matching test](THETA_GRAPH.md#reading-the-full-graph)
with 3 in place of 23. Equivalently, (3) gives this directly since
a pair with an edge has zero Selmer group.

| \(q\) | 12 | 13 | 14 | 23 | 24 | 34 | 1234 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 0 | −4 | −20 | −4 | 8 | −16 |
| 11 | 8 | 12 | −4 | −12 | 16 | 4 | 16 |
| 19 | 8 | −4 | 8 | 8 | 32 | 16 | −32 |
| 23 | 4 | 24 | 20 | 28 | −8 | 4 | −128 |
| 59 | 4 | 0 | −8 | −12 | 8 | 4 | 16 |
| 139 | 4 | −4 | 16 | 4 | 84 | 8 | 208 |
| 151 | −4 | 12 | −16 | 20 | −28 | 92 | −288 |
| 163 | −12 | 4 | 40 | 12 | −8 | −4 | −496 |

For each \(D\in\mathbb F_2^6\) test
\(\operatorname{Pf}(M(q)+D)=c(qP_X)/16\bmod2\) on the eight rows.
Only zero survives. By (5) the true constant \(C_X\) must survive,
so the conclusion holds for every \(q\in\mathcal Q_-\).

For \(X'=(13,137,181,269)\) the six counts at 3 are
\(0,0,4,4,8,8\), again edgeless. At 19 the row is
\(4,8,-4,0,12,16\) with last coefficient \(-48\). The uncorrected
Pfaffian is zero and the five-prime bit is one.

Run
~~~sh
sage -python research/combinatorics/replay/check_theta_three_cycles.py
~~~
from the repository root. The [checker](replay/check_theta_three_cycles.py)
uses [direct counts](replay/check_code_theta.py) with the
[Brandt line](../arithmetic/hecke-slice-profiles/replay/check_prime_spin.py)
and [integer lattice enumerator](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp).
The internal run with Sage 10.9 and g++ 13.3.0 counted 67 distinct
indices through 60,358,683,047, tested all 64 offsets and checked
the failing pool. These counts determine a constant using the
signed comparison. They do not establish that comparison, the
ordinary theorem or any prime limit independently.
