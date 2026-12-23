# When two Kummer surfaces give opposite answers

Let \(\Phi(t)\), for a nonzero rational \(t\), ask for a rational
solution to
\[
  z^2=17447\,t F(x)G(y),\qquad
  \begin{aligned}
  F(x)&=-55x^4+106x^3+1323x^2+1262x-1323,\\
  G(y)&=-23y^4-537y^3-2274y^2+11435y-821 .
  \end{aligned}                                                    \tag{1}
\]
On the [admissible squareclasses](HECKE_KUMMER_VARIETIES.md#two-existential-tests-with-no-conditions-on-the-witnesses)
exactly one of \(\Phi(t),\Phi(937t)\) holds. We determine what
happens on **every positive squareclass of even valuation at 431**.
In particular, for a prime input the natural densities are

| \(\Phi(t)\) | \(\Phi(937t)\) | Density | Reason |
|---|---|---:|---|
| no | no | \(28/128\) | A local obstruction |
| yes | yes | \(78/128\) | The two marks can be separated |
| yes | no | \(11/128\) | The two marks must coexist and the first bit is zero |
| no | yes | \(11/128\) | The same constraint with first bit one |

A single quadratic norm over a fixed sextic field tests local
solubility, even for signed inputs divisible by 431. For positive
inputs away from 431, rational failure on a locally soluble surface
has a certificate with a point on the *other* surface and two
quadratic norms over a cubic field. We give existential tests in
both directions and count the failures among squarefree integers.
In particular the conditional failure rate is \(11/100\) at
primes but tends to zero at squarefree integers.

The positive global conclusions use the internal
[first pairing test (11)](HECKE_SELMER_SPECTRUM.md#the-obstruction-when-other-old-classes-must-stay)
and its external [low-corank Selmer converse, Theorem 1.1](https://raw.githubusercontent.com/openai/math/301488868beec11bfd897168433b0a64f5258559/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026/main.pdf#page=3)
(preprint). The local tests, residue calculation and Brauer
obstructions do not use that converse.

## The two marks and the local test

Use the [431 plane and quartic markings](HECKE_KUMMER_VARIETIES.md#two-quartics-from-the-431-graph).
Write \(E=[1,-1,1,-9,-8]\), \(D=-73\cdot239\), \(A=E^D\).
In \(K=\mathbb Q(u)\), \(u^3-u-8=0\), use the norm-square classes
\[
       a=73(9-4u),\qquad b=239(2u^2+2u-13).
\]
They are a basis of \(S(1)\), where \(S(d)=\operatorname{Sel}_2(A^d)\)
in the common cohomology space. The coverings \(Y^2=g_1(x)=-239F(x)\)
and \(Y^2=g_3(y)=-73G(y)\) represent \(a,b\) on \(A\). Neither
quartic has a rational root. Thus (1) asks whether \(a,b\) are
rational Kummer images on \(A^d,A^{dt}\), respectively, for
some \(d\). Indeed one takes \(d=g_1(x)\) modulo squares.
Conversely rationality on both coverings makes points dense on
the [smooth Kummer quotient](HECKE_KUMMER_VARIETIES.md#the-setting)
\(X_t\), in particular giving an affine point. Locally one can
likewise work in the free open by smoothness and local density.

Write \(S=\{2,73,239,431,\infty\}\). For \(p\notin S\) call the
prime **allowed** if at least one of \(F,G\) has a projective
root over \(\mathbb F_p\), and **common** if both do, with no
requirement that the roots agree. These tests are respectively
the union and intersection of the two conditions
\(a_p=0,\ b_p=0\) in local cohomology. Indeed the four roots are
the fixed torsor of the mark, and both forms have unit discriminant
away from \(S\). Always use the signed squarefree representative
of a nonzero squareclass in divisibility conditions.

**Lemma (Local choices and distances).**
At the finite places of \(S\) the following are exactly the local
squareclasses \(d\) for which each mark belongs to the Kummer
condition on \(A^d\).

| Place | \(a\) | \(b\) |
|---|---|---|
| 2 | \(1,5\) | All units |
| 73 | All units | All classes |
| 239 | All classes | All units |
| 431 | \(1,-1,431\) | All classes |

At two the distances between the Kummer subspaces of any two
unit twists are even. At 431 the condition for \(-431\) differs
by distance one from that for \(431\).

**Proof.** Use the [local rules for twists](HECKE_SELMER_SPECTRUM.md#the-two-local-choices)
and [Mazur–Rubin, Lemmas 2.10 and 2.11](https://arxiv.org/pdf/0904.3709#page=7).
At 73 the class \(b\) is locally zero and at 239 the class \(a\)
is locally zero. In each case the other mark has odd valuation
in the quadratic component. On the good curve \(E\) the unramified
line and the unique ramified line are transverse, and \(A\) already
uses the ramified line there. At 431 the class \(b\) vanishes
and \(a\) does not. The form \(g_1\) has unit values of both
characters at 0 and 1. Its only root modulo 431 is 191, of
multiplicity two. Every lift gives \(g_1/431\equiv90\bmod431\),
a nonzero square. The leading coefficient is a unit. This gives
the stated three choices and distinguishes the two ramified lines
of possible twist parameters. The local Kummer spaces here have
dimension one since \(E(\mathbb Q_{431})[2]\) does.

At two, \(g_1\) on primitive pairs takes only unit classes \(1,5\)
by reduction modulo eight. The values of \(g_3\) on even affine
arguments already give all unit classes. The valuations on
primitive pairs are \(0,2,4,6,8\) by reduction modulo 512, with no
zero residue. For the distance assertion note \(D\equiv1\bmod8\).
Use the split cubic coordinates of the
[point plane](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points).
The initial local image has dimension three, all valuations even
and the second odd part \(1\bmod4\). It stays fixed for \(d=5\)
by good reduction. For \(d=3,7\) the point of abscissa 1 on the
monic twist by \(d\) has odd valuations in the first and third
coordinates. The point of abscissa 55 for \(d=3\), or 7 for \(d=7\),
has even valuations and second odd part \(3\bmod4\). Thus both
images have distance at least two from the initial one. Both
contain the nonzero unramified class \(b_2\), so the distances
are two. Three-Lagrangian parity finishes the proof.

**Theorem (A sextic field tests every local obstruction).**
For any \(t\in\mathbb Q^\times\) the following are equivalent.

1. \(X_t\) has points in all completions.
2. The representative of \(t\) is odd and all its prime factors
   outside \(S\) are allowed.
3. In the sextic field \(L=K(\sqrt{ab})\) one can solve
   \[
                         U^2-aV^2=t .                              \tag{2}
   \]

**Proof.** The covering criterion is the existence at each place
of a \(d_v\) meeting the first column for \(d_v\) and the second
for \(d_vt\). At infinity both classes vanish. The table leaves
just the condition at two. At a good odd prime dividing \(t\)
exactly one twist must be ramified. The corresponding unramified
mark must vanish by transversality. Conversely put the ramification
on a side where the mark vanishes. Elsewhere away from \(S\) take
both twists unramified. This proves the first equivalence.

The classes \(a,b\) are independent in \(K^\times/K^{\times2}\)
by their valuations at 73 and 239. Thus (2) is a quadratic norm.
By the cyclic Hasse norm theorem it suffices to check it locally.
Away from \(S\) both are units at all primes of \(K\). The extension
\(L(\sqrt a)/L\) is nonsplit above a prime of \(K\) precisely
when **both** units are nonsquares there. Indeed opposite characters
give an unramified quadratic extension in the first step, which
makes both units square, and equal characters split the first step.

Over a split rational prime each nonzero mark has exactly two
nonsquare components by the square norm. Two such pairs of components
intersect. In splitting type \((1,2)\) the finite-field norm preserves
the quadratic character, so a nonzero mark has **both** components
nonsquare. In type \((3)\) the square norm
forces the unit square. Hence the quadratic norm fails exactly
when the rational valuation is odd and neither mark is zero.
All extensions here are unramified.

At each of 73, 239 and 431 at least one mark is locally square,
so \(a\) becomes square everywhere in \(L\) above it. At two
the unit triples are \((1,5,5),(5,1,5)\) modulo eight. Only the
last component tests a norm from an unramified quadratic field,
forcing even valuation. At infinity both elements are positive
at the real embedding by their positive norms. This proves (2).

The norm equation is particularly small. In the basis
\(1,u,u^2,\sqrt{ab},u\sqrt{ab},u^2\sqrt{ab}\) it gives six
quadratic equations in twelve rational variables.

## An exact test for the two surfaces

Consider the following subgroups of positive squareclasses of
even valuation at 431.

* \(\mathcal U\) consists of odd representatives supported outside
  \(S\) only on allowed primes. The primes 73 and 239 are permitted.
* \(\mathcal R\) consists of representatives prime to \(2\cdot73\cdot239\cdot431\),
  supported only on common primes, congruent to \(1\bmod4\) and
  square modulo 431.

Thus \(\mathcal R\subset\mathcal U\). Both contain 937. For
\(t\in\mathcal R\) both marks lie in \(S(t)\). Write
\(\epsilon(t)=\beta_{A^t}(a,b)\) for their first binary
Cassels–Tate pairing. On \(S(1)\) the pairing is zero, since
both marks come from rational points.

**Lemma (The residue product).**
Let \(d\) be any signed squareclass such that \(a,b\in S(d)\).
Then its support avoids \(2,73,239\) and uses only common primes
outside \(S\). For \(t\in\mathcal R\) both marks also lie in \(S(dt)\)
and
\[
 (-1)^{\beta_{A^d}(a,b)+\beta_{A^{dt}}(a,b)}
       =(-1)^{\epsilon(t)}
       =\left(\frac{t}{239}\right)\prod_{p\mid t}\lambda_p,\qquad
 B(x)=52603020x^2+499770936x+1001493943 .                          \tag{3}
\]
For \(p\ne5\) common, take **any** projective root of \(F\bmod p\)
and use the quadratic character of the homogenisation of \(B\)
there for \(\lambda_p\). Put \(\lambda_5=1\).
Thus \(\epsilon\) is a character in additive notation, and
\(\epsilon(937)=1\).

**Proof.** The support and survival assertions follow from
transversality and the table. Use the same three quartics as in
the [one-root calculation](HECKE_KUMMER_VARIETIES.md#two-quartics-from-the-431-graph)
and [Fisher, Theorem 3.1](https://arxiv.org/pdf/2208.14977#page=3).
That calculation through removal of the common rational factor
applies verbatim with parameter \(s=d\) or \(dt\). All three
classes \(a,a+b,b\) are Selmer, the leading coefficient of the
middle form is \(s\) and the cubic invariants scale by \(s^2\).
Consequently the multiplicative pairing is the product over
places of
\[
       (s,B(x_v,z_v))_v,\qquad s g_1(x_v,z_v)\text{ square},
\]
using homogeneous forms, with \(B(x_v,z_v)\ne0\).

At 431 and infinity one can take the same local arguments for
both twists, giving cancellation. At two, when \(s\) is a
nonsquare unit use \(x=0\), since \(g_1(0)\equiv5\bmod8\) and
\(B(0)\) is odd. At 73 the same argument works for nonsquare
units. At 239 for a nonsquare unit take \(x=130\).
Then \(g_1(130)/239^2\) is a nonsquare unit and \(B(130)\)
has valuation one. The local sign is therefore \((s/239)\).
At all these places a square first argument gives sign one.

At \(p\notin S\) not dividing \(s\) one can take \(B\) a unit,
as in the one-root calculation. For \(p\ge11\) use Hasse on
the smooth double cover, which has more than four residue points.
At three and seven lift the simple root zero and at five use
zero for a nonsquare unit \(s\). If \(p\mid s\), take the lift
of a projective root of \(F\) and perturb if necessary. Then
\(B\) is a unit for every such choice except possibly at five.
Indeed in the [resultant](HECKE_KUMMER_VARIETIES.md#two-quartics-from-the-431-graph)
the only other candidate outside \(S\) is \(2195879972119\),
where \(G\) factors as two irreducible quadratics. This prime
is never common.

At five the only projective root of \(F\) is at infinity.
Here \(g_1(1,5j)/5\) and \(B(1,5j)/5\) are both \(4+j\bmod5\).
Choose \(j\) so this is a unit with the character of \(s/5\).
Then \(sg_1(1,5j)\) is square locally and the symbol is one
since \(-1\) is square at five. This proves the claimed product
by using matching choices at common prime factors of \(d,dt\),
then setting \(d=1\). Independence of the root at a prime in
the product follows by changing only that choice in Fisher's
formula. Every common prime occurs in some such \(t\), as shown
below. The value at 937 is the earlier one-root test.

**Theorem (The four outcomes).**
For every positive rational \(t\) of even valuation at 431,
the two assertions, in order, have the following truth values.
\[
 (\Phi(t),\Phi(937t))=
 \begin{cases}
 (0,0)& t\notin\mathcal U,\\
 (1,1)& t\in\mathcal U\setminus\mathcal R,\\
 (1-\epsilon(t),\epsilon(t))&t\in\mathcal R.
 \end{cases}                                                       \tag{4}
\]
Every positive answer gives Zariski density on the corresponding
smooth surface. In the last row each negative answer is explained
by an algebraic Brauer class of order two.

**Proof.** The first row is local. For the last row, whenever
\(a\in S(d), b\in S(dt)\), both marks lie on both curves.
At a prime of \(t\) outside \(S\) both marks are zero locally.
At the other good odd primes the conditions agree on unramified
marks, even if both twists are ramified. At 73 and 239 the line
only depends on ramification. At two both twists are unramified
and at 431 the ratio is square.

If both marks are rational on their respective curves they
annihilate the two pairings, forcing \(\epsilon(t)=0\) by (3).
In fact the [cross class](HECKE_KUMMER_VARIETIES.md#brauer-classes-from-pairs-of-factors)
has invariant sum \(\epsilon(t)/2\) on every adelic point.
To see this, match the evaluations by a twist as in the
[adelic matching argument](HECKE_KUMMER_VARIETIES.md#an-adelic-test-for-rational-points).
Only the construction up to the parity step is needed here.
At the finite old places take the local lifts of the given
points and introduce one fresh prime on which the two marks
vanish. This step requires no local square assumption on \(t\).
Equation (2) there and (3) here give the assertion.

For sufficiency in the second and third rows we need simultaneous
Selmer membership, **odd dimensions on both sides** and the
first pairing condition. We give the local choices explicitly.
Include the primes of \(t\) with the old places. At the new
support put ramification on a side with zero local mark, as in
the norm test. At two take \(d=1\) locally. At 73 take \(d=1\),
and at 239 take \(dt=1\). Here and below these equations refer
to squareclasses.

At 431 use the following choices.

| Local unit class of \(t\) | \(d\) | \(dt\) | Distance |
|---|---|---|---:|
| Square | \(1\) | \(1\) | 0 |
| Nonsquare | \(431\) | \(-431\) | 1 |

Realise these local conditions globally as in adelic matching.
More explicitly, take a signed product of the finite old primes
where \(d\) should ramify and one auxiliary prime. Prescribe
the latter modulo eight and the odd old primes to match the
unit parts. Keep this cyclotomic condition while prescribing zero
unramified evaluations for both marks by
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
and Chebotarev. At infinity both signs work since complex
conjugation is a transposition.

By [quadratic distance parity](HECKE_SELMER_SPECTRUM.md#the-two-local-choices)
the dimensions have equal parity. Indeed the distance at two
is even. At odd primes other than 431, use the good base curve
\(E\). Only a change of ramification at a transposition contributes
odd distance. At a split prime the two ramified planes are
transverse to one another as well as to the unramified plane.
The sign from all these odd distances is
\[
             \prod_{p\mid t}\left(\frac{-431}p\right)
                    =\left(\frac{t}{431}\right)
\]
by positivity and reciprocity. The 431 row cancels this sign.
Changing the real sign of \(d\) while retaining the finite
prescriptions negates the prescribed residue of the auxiliary
prime at 431. This flips the transposition parity of that prime,
hence both dimensions. Choose the odd alternative.

Now apply [test (11)](HECKE_SELMER_SPECTRUM.md#the-obstruction-when-other-old-classes-must-stay)
to \(A^d,A^{dt}\), including the auxiliary prime in the old set.
If \(t=1\) in squareclasses we already have both points on \(A\).
Otherwise the labels are distinct even modulo the negative
discriminant. For two independent marks the only possible relation
in that test is the equality of the two occurrences of \(a\wedge b\).
It occurs exactly when both marks belong to both Selmer groups.
In the last row of (4) it passes precisely for bit zero.

In the middle row at least one of the following prevents this
relation.

* At a prime of \(t\) outside \(S\) that is allowed but not common,
  the nonzero local mark fails on the ramified side.
* At 73 or 239 dividing \(t\), the nonzero local mark fails on
  the side unramified relative to \(E\).
* If \(t\equiv3\bmod4\), the first mark fails on the second
  curve at two.
* For a nonsquare unit \(t\) at 431, the deliberate choice
  \(dt=-431\) excludes the first mark on the second curve.

Thus the test passes there without a pairing condition. Its
sufficiency proof gives a further common twist with both marks
rational. Finally \(937\in\mathcal R\) changes just the bit in
the last row by (3). This proves (4).

The sign and the valuation condition at 431 concern the global
argument. For example, at a **negative** ratio locally square
at 431 and with odd squarefree representative, the two Selmer
dimensions of a prospective solution have opposite parity. The
same product of transposition signs is then \(-1\), and the
431 conditions are identical. Forcing two lines of corank one
cannot handle that case. This does not prove insolubility.

## A Diophantine certificate of failure

**Corollary (A point on the other surface).**
Let \(P(t)\) mean that \(t>0\), \(v_{431}(t)\) is even and (1)
has a rational solution. Both \(P\) and its complement in
\(\mathbb Q\) are Diophantine. On the specified domain the exact
test for failure is
\[
  \neg\Phi(t)\ \Longleftrightarrow\
  \big[t\notin N_{L(\sqrt a)/L}L(\sqrt a)^\times\big]
  \ \lor\
  \big[t\in\mathcal R\ \land\ \Phi(937t)\big].                       \tag{5}
\]
In particular **on the locally soluble family** the failure
certificate uses only positive norm tests, fixed local conditions
and three witnesses on the companion surface.

Indeed (5) follows from (2) and (4). To test \(\mathcal R\)
impose its sign, valuation and congruence conditions at \(S\)
and use the two equations over \(K\)
\[
                     U_a^2-aV_a^2=t,\qquad U_b^2-bV_b^2=t .
\]
Away from \(S\) each tests the corresponding projective root
condition, by the same norm argument. At two and 431 the units
pass, since the extensions are unramified or split. At 73 and
239 the only ramification lies over a quadratic residue field
in which every rational unit reduces to a square. At the linear
prime the relevant class is already square. Thus no extra local
condition is introduced.

Fixed local squareclasses and their complements are Diophantine
by the [local square construction](HECKE_SELMER_SPECTRUM.md#an-exact-point-predicate-under-the-parity-hypothesis),
taking a finite union for the complement. Use four squares and
a nonvanishing test for positivity. The nonnorm in (5) is
Diophantine over \(L\) by [Eisenträger–Morrison, Theorem 1.3](https://arxiv.org/pdf/1609.09787#page=2)
with the second argument fixed at \(a\). Expand every variable
in a rational basis and equate coefficients, with \(t\) in
the rational coordinate. This gives an existential formula over
\(\mathbb Q\). Finite conjunctions and disjunctions can be
combined by sums of squares and products. For \(\neg P\) include
also zero, negative inputs and odd valuation at 431.

Thus the input need not be promised to lie in the three-cycle
family. The domain in \(P\) is part of the polynomial test.
We do not identify \(\neg P\) with failure of (1) outside that
domain. All these conditions on nonzero rationals are invariant
under square multiplication, so they cannot by themselves test
integrality.

## Small inputs and the contribution at 239

The prime 5 belongs to \(\mathcal R\). The root of \(F\) is at
infinity and \(\epsilon(5)=0\). One gets a rational point without
any converse by taking
\[
  x=-2636/1065,\qquad y=1747/5,\qquad
  z=\frac{28367149}{226845}\cdot\frac{129217008}{25}.
\]
The two fractions in \(z\) square to \(5g_1(x)\) and \(g_3(y)\).

The prime 149 also belongs to \(\mathcal R\). The roots are
106 and 103 respectively, and \(B(106)\equiv19\bmod149\) is
a nonzero square. But \((149/239)=-1\), so \(\epsilon(149)=1\).
Dropping the place 239 from (3) would reverse the verdict. Both
5 and 149 are \(5\bmod8\), outside the earlier prime test.

## Counting the exceptional parameters

**Lemma (The sign above the common primes).**
The splitting group of the two quartics together is
\(\Gamma=V^2\rtimes S_3\) with \(V=E[2]\). The allowed primes
have density \(25/32\) and the common primes density \(15/32\).
Each common prime occurs in some \(t\in\mathcal R\). On these
primes, up to finitely many exceptions, the signs
\[
                        \lambda_p(p/239)
\]
are Frobenian, with mean zero even on fixing the conjugacy class
in \(\Gamma\) and the value of \((-1/p)\).

**Proof.** Over the residual splitting field the two torsor
cocycles become homomorphisms to \(V\). Restriction is injective
on their span since \(H^1(S_3,V)=0\) by the normal three-cycle
subgroup. Their joint image is \(V^2\), for a proper submodule
would give a nonzero binary relation by simplicity and
\(\operatorname{End}_{S_3}V=\mathbb F_2\). This proves the group
claim. For fixed linear part \(\sigma\), each translation is
independent and uniform. A fixed letter exists if the translation
belongs to \((\sigma-1)V\). Thus the conditional proportions are

| Linear part | Weight | One specified root test | Union | Intersection |
|---|---:|---:|---:|---:|
| Identity | \(1/6\) | \(1/4\) | \(7/16\) | \(1/16\) |
| Transposition | \(1/2\) | \(1/2\) | \(3/4\) | \(1/4\) |
| Three-cycle | \(1/3\) | \(1\) | \(1\) | \(1\) |

Chebotarev gives the asserted densities. The abelianisation
of \(\Gamma\) has order two since the coinvariants of \(V\)
vanish. It records \((-431/p)=(p/431)\), so adjoining \(i\)
gives an independent bit. For each common \(p\) we may choose
a different common prime with the same two bits. Their product
belongs to \(\mathcal R\). In particular (3) proves that the
quadratic character is the same at all projective roots in
that formula.

Adjoin \(i,\sqrt{-239}\) and the square roots of \(B(r)\) at
all four affine roots \(r\) of \(F\) to the joint splitting field.
Away from finitely many primes the action on the square root over
a fixed letter gives \(\lambda_p\), and \(\sqrt{-239}\) records
\((p/239)\). The sign over any fixed letter is independent of
the choice for **every** element above a common class, by the
preceding root independence and Chebotarev.

For the balance take Frobenius at 937. This prime is unramified
in the enlarged field by the discriminants, leading coefficients
and resultant. Its image in \(\Gamma\) has order three, since
\(1+\sigma+\sigma^2=0\) on \(V\) for this linear part.
It fixes \(i,\sqrt{-239}\), and changes the sign over the
unique fixed letter by the [calculation at 937](HECKE_KUMMER_VARIETIES.md#two-quartics-from-the-431-graph).
Its cube thus fixes both quartic splitting fields and the two
added quadratic fields and reverses the sign over one letter.
By independence at the identity of \(\Gamma\) it reverses all
four. Multiplication by this cube pairs off the signs as claimed.

**Theorem (Prime and squarefree frequencies).**
For primes the initial table holds. In particular \(\Phi(p)\)
holds with density \(89/128\). For positive squarefree \(t\le X\)
prime to 431, let \(U(X)\) count everywhere locally soluble
surfaces and let \(H(X)\) count those among them with no rational
points. Put
\[
 c(f,\mu)=\frac{1}{\Gamma(\mu)}
       \prod_p(1+f(p)/p)(1-1/p)^\mu .
\]
Here \(\Gamma(\mu)\) denotes the gamma function. Use the prime
indicators \(u\) of allowed primes outside \(S\) together with
73 and 239, and \(v\) of common primes outside \(S\). Set
\(\chi(p)=(p/431)\). Then
\[
\begin{aligned}
 U(X)&=c(u,25/32)\frac{X}{(\log X)^{7/32}}
             +O\left(\frac X{(\log X)^{39/32}}\right),\\
 H(X)&=\frac{c(v,15/32)}8\frac{X}{(\log X)^{17/32}}
      +\frac{c(v\chi,7/32)}8\frac{X}{(\log X)^{25/32}}
             +O\left(\frac X{(\log X)^{49/32}}\right).
\end{aligned}                                                       \tag{6}
\]
All three constants are positive. The counts for the two
single-yes rows differ by \(O_A(X/(\log X)^A)\) for every fixed
\(A>0\). Thus among locally soluble inputs the failure rate
decays like a positive constant times \((\log X)^{-5/16}\).

**Proof.** A prime in \(\mathcal R\) is common with even linear
part and \(p\equiv1\bmod4\). Its density is
\((1/3+1/96)/2=11/64\). The sign lemma halves this, and the
union density gives the remaining two rows by (4).

Extend the prime functions multiplicatively on squarefree
integers, setting them to zero on higher prime powers.
Write \(\chi_4\) for the nontrivial character modulo four and
\(w(p)=v(p)\lambda_p(p/239)\) on common primes, zero elsewhere.
The indicator of failure among the locally soluble inputs is
\[
              \tfrac18(v-w)(1+\chi_4)(1+\chi)
\]
on the integers. The prime means of \(v,v\chi\) are \(15/32\)
and \(1/3+1/96-1/8=7/32\). All the other terms have prime
mean zero by independence of \(\chi_4\) in the unsigned count
and the sign lemma in the signed count.

For clarity the analytic inputs are
[Loughran–Matthiesen, Lemma 2.4(3)](https://arxiv.org/pdf/1904.12845#page=9)
for the fixed-field prime sums and
[de la Bretèche–Tenenbaum, Theorem 1.2 and (1.10)](https://arxiv.org/pdf/2010.12929#page=3)
for summation over integers. In the zero-mean case add a constant
to the prime function and subtract its prime sum. This gives
the prime error with any fixed logarithmic saving. For the
second theorem take \(r=1,\ \sigma=3/4\) in (1.11), valid by
boundedness and squarefree support. The leading coefficient is
\(c(f,\mu)\), with the product converging in prime order by
partial summation. Its factors are positive in all three nonzero
mean cases. At mean zero every expansion coefficient vanishes
by \(1/\Gamma(-j)=0\), so any fixed logarithmic saving is
available. This also applies to the signed difference of the
two single-yes rows. Keeping the two nonzero means in the failure
indicator gives (6).

## Exact local checks

Run the following block with `gp -fq` (PARI/GP 2.15.4). For the
dyadic valuation check it suffices to look at the affine chart
modulo 512 and the unit leading coefficient at infinity. At 431
the repeated root and its lifts are handled modulo \(431^2\).
The finite calculations certify the local entries and sample
residue symbols. The density calculation uses the proof above.

```gp
ck(t)=if(!t,error("failed local check"))
f=y^3-y-8; u=Mod(y,f); K=nfinit(f); D=-17447;
a=73*(9-4*u); b=239*(2*u^2+2*u-13);
F=-55*x^4+106*x^3+1323*x^2+1262*x-1323;
G=-23*x^4-537*x^3-2274*x^2+11435*x-821;
g1=-239*F; g3=-73*G;
B=52603020*x^2+499770936*x+1001493943;
ev(g,r)=subst(g,x,r)
{for(j=1,3,
  p=[73,239,431][j]; ps=idealprimedec(K,p);ck(#ps==2);
  for(i=1,2,
   P=ps[i]; ck(if(p==431,P.e,P.f)==i);
   ck(idealval(K,a,P)==if(p==73,3-i,0));
   ck(idealval(K,b,P)==if(p==239,3-i,0));
   ck(nfislocalpower(K,P,a,2)==(i==1||p==239));
   ck(nfislocalpower(K,P,b,2)==(i==1||p!=239))))}
ck(lift(polrootsmod(g1,431))==[191]~)
ck(polcoef(g1,4)%431&&ev(deriv(g1),191)%431==0)
ck(ev(g1,191)%431^2==431*90&&kronecker(90,431)==1)
ck(kronecker(ev(g1,0),431)==-1&&kronecker(ev(g1,1),431)==1)
rs=vector(3,i,select(t->lift(t)%32==[24,13,27][i],polrootspadic(f,2,64))[1]);
al=apply(t->(3*t^2+7*t)/8,rs);
units(z)=apply(t->lift(subst(lift(z),y,t))%8,rs)
ck(units(a)==[1,5,5]&&units(b)==[5,1,5])
ck(Set(vector(8,i,ev(g1,i)%8))==[1,5])
ck(Set(vector(4,i,ev(g1,1/(2*i))*(2*i)^4%8))==[1])
ck(Set(vector(4,i,ev(g3,2*i)%8))==[1,3,5,7])
ck(Set(vector(512,i,valuation(ev(g3,i),2)))==[0,2,4,6,8])
ck(polcoef(g3,4)%2==1)
{for(j=1,2,
  d=[3,7][j];r=apply(t->1-d*t,al);s=apply(t->[55,7][j]-d*t,al);
  ck(issquare(prod(i=1,3,r[i]))&&issquare(prod(i=1,3,s[i])));
  ck(apply(t->valuation(t,2)%2,r)==[1,0,1]);
  ck(apply(t->valuation(t,2)%2,s)==[0,0,0]);
  ck(lift(4*s[2])%4==3))}
ck(ev(g1,0)%8==5&&ev(B,0)%2==1)
ck(kronecker(ev(g1,0),73)==-1&&ev(B,0)%73!=0)
ck(kronecker(ev(g1,130)/239^2,239)==-1&&valuation(ev(B,130),239)==1)
ck(#polrootsmod(F,5)==0&&polcoef(F,4)%5==0)
ck(Mod(1,5)*(subst(polrecip(g1),x,5*x)/5-x-4)==0)
ck(Mod(1,5)*(subst(polrecip(B),x,5*x)/5-x-4)==0)
p=2195879972119; ck(isprime(p)&&apply(poldegree,factor(Mod(1,p)*G)[,1])==[2,2]~)
ck(5*ev(g1,-2636/1065)==(28367149/226845)^2)
ck(ev(g3,1747/5)==(129217008/25)^2)
ck(kronecker(5,239)==1&&kronecker(5,431)==1&&ev(G,1)%5==0)
ck(kronecker(149,431)==1&&kronecker(149,239)==-1)
ck(lift(polrootsmod(F,149))==[106]~&&lift(polrootsmod(G,149))==[103]~)
ck(ev(B,106)%149==19&&kronecker(19,149)==1)
print("local checks passed")
```

As a consistency check, append the following to the block and
run with `gp -fq -s 256M`. Among the 148 inputs in \(\mathcal R\)
up to 3000, 147 have binary Selmer dimension two. In all 147
cases the sign agrees with the pairing rank returned by
[PARI, `ellrank`](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellrank).
The third entry is the rank of the first alternating form,
and the second plus the third is the Selmer dimension here
since there is no rational two-torsion. At \(1969=11\cdot179\)
the dimension is four and the form has rank two. Its rank
alone does not test (3) on the marked plane, so this row is
excluded from the comparison.

```gp
rt(g,p)=(polcoef(g,4)%p==0||#polrootsmod(g,p)>0)
ok(p)=(rt(F,p)&&rt(G,p))
{lbl(p)=if(p==5,return(1));
 my(ls=Set(apply(z->kronecker(lift(ev(B,z)),p),polrootsmod(F,p))));
 if(polcoef(F,4)%p==0,ls=setunion(ls,[kronecker(polcoef(B,2),p)]));
 ck(#ls==1&&abs(ls[1])==1);ls[1]}
{tag(t)=if(t==1,return(1));
 my(r=kronecker(t,239)); forprime(p=2,t,if(t%p==0,if(!ok(p),return(0));r*=lbl(p)));r}
E=ellinit([1,-1,1,-9,-8]); setrand(1);
{c=0;n=0;
 forstep(j=1,3000,4,
  if(gcd(j,17447)>1||kronecker(j,431)!=1||!issquarefree(j),next);
  t=tag(j);if(!t,next);
  l=ellrank(elltwist(E,D*j));if(j==1969,ck(l[2]==2&&l[3]==2&&t==1);next);ck(l[2]+l[3]==2&&1-l[3]==t);
  c++;n+=(t<0));
 ck(c==147&&n==78);print([c,n])}
```
