# Two-power Selmer near-companions over number fields

Let \(K\) be a number field and let \(E,A/K\) be elliptic curves. Assume
\(\operatorname{Gal}(K(E[2])/K)=S_3\). A twist parameter is a squareclass
\(d\in K^\times/K^{\times 2}\), used on both curves. Near-companionship
at \(n\) means that for every \(d\) the two \(n\)-Selmer groups map to a
common abelian group, with kernels and cokernels of uniformly bounded order.
The bound may depend on \(K,E,A,n\).

**Theorem (Two-power near-companions).**

For every \(k\ge1\),
\[
 E,A\text{ are }2^k\text{-Selmer near-companions over }K
 \quad\Longleftrightarrow\quad
 E[2^{k+1}]\simeq A[2^{k+1}]\quad\text{as }G_K\text{-modules}.
\]
In fact \(n\)-Selmer near-companionship for \(2^k\mid n\) already implies
the displayed isomorphism. In particular this gives the Mazur–Rubin
conjecture for powers of two under the stated image hypothesis.

The direction from torsion to near-companionship is
[Mazur–Rubin, §7.3, Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16).
The arXiv numbering for the definition, theorem and conjecture is
7.11, 7.12 and 7.14, respectively (7.12, 7.13 and 7.15 in print).
The starting case is [Volume III, Theorem III.6.1 and Corollary III.6.2](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex),
which use [Yu, Theorem 2](https://arxiv.org/pdf/1610.01195#page=2) for
two-torsion. [Kim, Definition 1.5 and Theorems 1.6–1.7](https://arxiv.org/pdf/2504.10896#page=2)
concern twists by characters of order dividing a prime and comparison
at that prime. Here the twist always has order dividing two.

The key is to force full lifting on **one** curve. After that twist, take
the lifts one level below the target and impose zero localisation at a
fixed set of places. These lifts work on both curves. The difference of
the last pairings on their reductions is a sum of local forms of large
total rank. This avoids prescribing a sum of entries with cancelling
exterior products. At height two, Morgan's proof suffices directly.
For higher steps we adapt the comparison in
[Volume IV, Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
using finite averages and ray classes. We need existence only.

This is an internal written argument. It has no independent mathematical
review or formal verification. The literature comparison does not establish
priority. No finiteness hypothesis on Tate–Shafarevich groups is used.

## Lifts and pairings

For a principally polarised abelian variety \(B/K\) used below let
\[
 D_i(B)=\operatorname{Sel}_{2^i}(B/K),\qquad
 F_i(B)=2^{i-1}D_i(B)\subset D_1(B),\qquad D_0(B)=0 .
\]
All have \(B(K)[2]=0\). The inclusions of torsion identify \(D_i\)
with \(D_l[2^i]\) for \(l\ge i\). Indeed the inclusions are injective
on global \(H^1\) by vanishing of the rational two-primary torsion.
Multiplication by \(2^i\) on \(B[2^l]\) factors through \(B[2^{l-i}]\)
and its inclusion, so exactness gives the assertion on cohomology.
Local triviality of the image in \(H^1(K_v,B)\) gives the assertion on
Selmer groups. Thus \(\dim F_i\) counts the factors of order at least
\(2^i\) in \(D_l\).

Write the Cassels–Tate pairing on the images in \(\mathrm{Sha}\) as
\(\langle\, ,\,\rangle\), identifying \(\tfrac12\mathbb Z/\mathbb Z\)
with \(\mathbb F_2\) for its values killed by two. All polarisations
here come from rational symmetric divisors, so the pairing is alternating
by [Morgan, §2.2, (2.4)](https://arxiv.org/pdf/2309.02374). Put
\[
 b_{B,i}(x,y)=\langle u,y\rangle
             =2^{i-1}\langle u,v\rangle,\qquad
 x=2^{i-1}u,\quad y=2^{i-1}v,\quad u,v\in D_i(B).
\]
This is alternating on \(F_i\) with radical \(F_{i+1}\). To see this,
use [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
for \(0\to B[2]\to B[2^{i+1}]\xrightarrow{2}B[2^i]\to0\)
with Kummer conditions. On \(D_i\times D_1\) the left kernel is
\(2D_{i+1}\) and the right kernel is \(F_{i+1}\), by the dual sequence.
At index \(i-1\) this says changing \(u\) by \(D_{i-1}\) adds precisely
the functionals on \(D_1\) vanishing on \(F_i\), by finite duality
(for \(i=1\) this space is zero). The value is independent of the lift,
and a lift pairing trivially with \(F_i\) can be adjusted to lie in the
left kernel against all of \(D_1\). This proves the radical assertion.
We also use naturality for a map and its polarised dual from the same
theorem, applied to the torsion sequences.

## The local difference at every height

Fix \(k\ge2\), put \(j=k-1\), and assume an identification
\(E[2^k]\simeq A[2^k]\). Denote the common two-torsion by \(V\),
its field by \(M\), its action by \(\bar\rho\) and its additive Weil pairing by \(e\).
The marking preserves \(e\) since there is just one nonzero alternating
form on \(V\). Higher Weil pairings need no compatibility.
In compatible bases at level \(2^{k+1}\) put
\[
 Z(g)=\frac{\rho_A(g)\rho_E(g)^{-1}-1}{2^k}\pmod 2.
\]
Common twisting cancels. Multiplication and the cyclotomic determinants
give the cocycle identity for conjugation and trace zero. If the two
modules at \(2^{k+1}\) are nonisomorphic, this cocycle cannot be a
coboundary, since conjugation by \(1+2^k B\) removes a coboundary.
Now \(H^1(S_3,\operatorname{End}V)=0\). Taking invariants by the normal
order-three subgroup leaves \(\mathbb F_4\), on which the involution
acts by Frobenius, with the same image and kernel for Frobenius minus
identity. Hence \(Z|_{G_M}\) is a nonzero homomorphism in this case.
Its image contains an invertible \(D\). The three nonzero singular
trace-zero matrices are conjugate and any two distinct ones sum to an
invertible matrix.

Let \(S\) be a finite set containing all infinite, dyadic and bad places of both curves.
Suppose \(d\) is locally square on \(S\), and outside \(S\) ramifies only
at primes split completely in \(M\) or with three-cycle Frobenius.
Write \(P\) for the ramified split primes. For a residual class \(x\)
write \(n_p(x)\) for its value on a tame inertia generator at \(p\in P\).
Fix a place above each such prime to interpret this value and Frobenius
in the same coordinates.

**Proposition (Difference on common lower lifts).**

Let \(L\) be the
kernel of localisation on \(S\) in \(D_j(E^d)\). Under the marking,
\(L\subseteq D_j(A^d)\). On \(Y=2^{j-1}L\subset F_j(E^d)\cap F_j(A^d)\),
\[
 b_{E^d,j}(x,y)+b_{A^d,j}(x,y)
 =\sum_{p\in P} e\big(Z(\sigma_p)n_p(x),n_p(y)\big),                 \tag{1}
\]
where \(\sigma_p\) is a Frobenius lift. In particular for \(k=3\)
one uses common **four**-Selmer lifts to compare the second forms.

*Proof.* Away from \(S\) and ramification, the Kummer conditions at
every level are the unramified subgroups. Indeed the Kummer classes
are unramified by good reduction and étaleness of multiplication by a
power of two. Both groups have order equal to the order of the local
rational torsion at that level, by reduction and the Frobenius
coinvariant formula. At a three-cycle prime \(H^1(K_v,V)=0\)
by local duality and the local Euler characteristic, so all higher
\(H^1\)'s vanish by the filtration with factors \(V\).

At \(p\in P\), ramified inertia acts by sign on twisted two-power
torsion. Thus the local rational two-primary subgroup is exactly \(V\).
It represents points modulo every \(2^i\), since there is an open
pro-odd subgroup of finite index. For \(T\in V\), a Kummer representative
at level \(2^i\) is
\[
 g\longmapsto \chi_d(g)\rho_{2^{i+1}}(g)R-R,\qquad 2^i R=T.
\]
At \(i=j\) this uses only the common \(2^k\)-module. On reduction to
level two its inertia value is \(T\). This proves the assertion about
\(L\) and identifies \(T=n_p(x)\) for any lift of \(x\) in \(L\).

Take one global cocycle for such a lift and one for \(y\). Apply
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3)
to the **same** underlying sequence
\(0\to V\to E^d[2^k]\to E^d[2^j]\to0\) on both sides. The global
cochain lifting the first cocycle and the correction cochain for its
differential cupped with the second can be identical. Subtraction leaves
the local Tate pairings of the differences of the two local Kummer
lifts with \(y_v\). The lifts must project to the same actual cocycle.
At a split prime the two representatives above with \(i=k\) in matching
coordinates already project to identical representatives at \(i=j\).
If the chosen global restriction differs by a coboundary, lift its
zero-cochain and add the same coboundary to both. At unramified good
places one can take identical lifts by the equality of the local
conditions, and at \(S\) the second input vanishes.

At \(p\in P\) the difference of the two level \(2^k\) representatives
is \(Z(g)\bar\rho(g)T\) in \(V\). It is unramified with Frobenius
value \(Z(\sigma_p)T\), since the untwisted representations are
unramified and the residual action is trivial locally. Local reciprocity
pairs an unramified binary character with a ramified one by multiplying
the first Frobenius bit by the second inertia bit (the unramified
quadratic norm subgroup consists of elements of even valuation).
Applying \(e\) componentwise gives (1). \(\square\)

The right side is symmetric by trace zero. It need only be alternating
on the indicated subspace. At higher steps it would be unjustified to
use the entire intersection of the residual spaces without producing
common lifts.

## Making one curve lift

**Lemma (Prescribing zero forms).**

Suppose \(B/K\) is an elliptic
curve with full \(S_3\) image at two. Let \(T\) be a finite set containing all infinite,
dyadic and bad places, and fix \(h\ge1\). There are infinitely many
quadratic twists, locally trivial throughout \(T\), ramified at exactly
\(h\) further primes, each with three-cycle Frobenius on \(V=B[2]\),
for which \(D_1\) is unchanged and \(F_{h+1}=D_1\).

### The direct argument at height one

For just the existence needed when \(k=2\), without fixing the number
of new primes, apply [Morgan, Theorem 5.8 and its proof, pp. 17–18](https://arxiv.org/pdf/2309.02374#page=17)
(arXiv v2). Section 2 works with principally polarised abelian varieties
over number fields, including elliptic curves. Assumption 1.3(A,B)
holds by simplicity, scalar endomorphisms and a three-cycle.
The origin gives \(c=0\) and \(H^1(S_3,V)=0\) by the normal subgroup of
order three. In Definition 5.5 the parity condition already holds for
the existing pairing by Lemma 5.7 with trivial character. Its left
side is unchanged for the zero form, which is therefore admissible.

The control of support comes from the proof. Include \(T\) in Morgan's
\(\Sigma_0\) along with all ramification of his finite extension.
The chosen prime outside it has no residual fixed vector. In Proposition
5.2 the auxiliary set is restricted to the same residual conjugacy
class with zero readings. The character is trivial at \(\Sigma_0\)
and ramified at the chosen prime. Enlarging \(\Sigma_0\) preserves the
compatibility check since every obstructing character factors through
the residual group by Proposition 4.13 and is trivial on that class.
Iterating with old supports excluded gives infinitely many choices.
Thus if \(B=E^{d_0}\) and \(T\) includes all old twisting primes and
both bad sets, both residual Selmer spaces stay fixed, and (1) at
\(j=1\) is unchanged. This establishes the number-field step without
any joint distribution theorem.

### A finite averaging argument for all heights

The zero forms are one choice in a more general statement. Use the
[notation for lifts and pairings](#lifts-and-pairings) above.

**Theorem (Simultaneous prescription of higher pairings).**

Let \(B_1,\ldots,B_l/K\) be elliptic curves with their two-torsion
identified with one full \(S_3\)-module \(V\). Let \(T\) contain all
infinite and dyadic places and all bad places of these curves, with
\(T\) finite. Put \(S_c=D_1(B_c)\subset H^1(K,V)\). Suppose that addition
induces an injection
\[
  \bigoplus_{c=1}^l\bigwedge^2 S_c\ \longrightarrow
       \bigwedge^2 H^1(K,V).
\]
Fix \(h\ge1\). Starting at \(H_{c,1}=S_c\), prescribe any alternating
form \(A_{c,i}\) on \(H_{c,i}\) and put
\(H_{c,i+1}=\operatorname{rad} A_{c,i}\), for \(1\le i\le h\).
Infinitely many common twists \(n\), square on \(T\) and ramified at
exactly \(h\) fresh three-cycle primes and nowhere else, satisfy
\[
  F_i(B_c^n)=H_{c,i}\quad(1\le i\le h+1),\qquad
  b_{B_c^n,i}=A_{c,i}\quad(1\le i\le h).
\]
These are equalities in the original markings. In particular this
allows any prescribed flag whose successive drops are even, by
pulling back perfect alternating forms from the quotients. The
injection is sufficient. No independence is asserted for arbitrary
overlapping spaces.

*Proof.* We use the isogeny and commutators of Theorem H. We
construct a probability distribution of finite support for each
desired accuracy. All auxiliary places can then be protected at the
next step. In particular we need no estimate uniform in moving fields.
[Smith, Theorem 4.18 and Definition 4.19](https://arxiv.org/pdf/2207.05674#page=33)
use grids with active indices of identity Frobenius. The primes varied
here have nonidentity residual Frobenius.

Use a *prime parameter* \(p\in K^\times\) generating a fresh prime
ideal with three-cycle Frobenius and locally square at a prescribed
finite set containing \(T\). We also denote the prime by \(p\).
Such parameters exist outside any finite set. Use the identity ray
class for a modulus deep enough to force the squares, including all
real signs. A three-cycle acts trivially on the intersection of the
abelian ray field with \(K(V)\), so Chebotarev in the compositum applies.
Once chosen, keep the same generator in all comparisons.

Fix \(d\) disjoint pairs of such parameters \((p_r,q_r)\), labelled by
\(I=\{1,\ldots,d\}\). For \(J\subseteq I\) set
\[
 K_J=K(\sqrt{p_rq_r}:r\in J),\qquad
 W_J=V[\operatorname{Gal}(K_J/K)],\qquad \pi_J:W_J\to V
\]
with \(\pi_J\) the coordinate sum. Distinct prime supports give
independence. Consider finite lists of varieties
\[
 C=\operatorname{Res}_{K_J/K}(B_c^a)_{K_J}
\]
for various \(c,J\) and fixed products \(a\) of previously chosen
parameters, including the empty product. No comparison changes the
base curve within a factor. Across factors only the common \(V\) and
its Weil pairing are used, and the marking preserves this pairing by
uniqueness of the nonzero alternating form in dimension two. The
two-torsion is \(W_J\) with Galois acting on \(V\) and
permuting coordinates by translation. The product polarisation and
sum of origin divisors descend. The pairing on \(W_J\) is the
orthogonal sum of copies of \(e\). The augmentation filtration of
the binary group algebra has trivial graded action on the index
factor (each generator minus one squares to zero). Thus \(W_J\)
has a filtration by \(V\)'s, so \(C(K)[2]=0\), and local \(H^1\)
vanishes at fresh three-cycle primes. Any future parameter square
at the old places, including all bad places of the list, preserves
all marked \(D_1(C)\). Markings here and below identify the two-torsion
of a variety and its quadratic twists.

For a list, prescribe an exact history of forms through step \(i-1\).
Write \(H_i(C)\) for the space determined by their successive radicals,
starting with \(H_1(C)=D_1(C)\). Thus \(H_i(C)=F_i(C^n)\) on that event,
even if the untwisted \(F_i(C)\) differs. A test
is zero off the event and on it is
\[
 f(n)=(-1)^{\sum_C b_{C^n,i}(t_C)},\qquad
 t_C\in\bigwedge^2 H_i(C),\qquad
 t=\sum_{C:\,J=I}(\bigwedge^2\pi_J)t_C\ne0                       \tag{2}
\]
in \(\bigwedge^2 H^1(K,V)\), using also \(\pi_J\) for the induced map.
The history can be empty. Only the factors with the full index set
enter the nonvanishing requirement. Equivalently the character is
nontrivial on translations which add \(\pi_J^*\beta\) to just those
factors for a common alternating form \(\beta\) on the span of the
projected spaces.

We claim that given \(s\ge1\), finitely many such tests at steps
\(1\le i\le s\), possibly on different lists with different pairs,
any additional finite set to protect, and \(\epsilon>0\), there is a
**single** finite probability distribution on products \(n\) of
\(s\) distinct fresh prime parameters with
\(|\mathbb E f(n)|<\epsilon\) for each test. Each parameter is square
at the protected places and all old places for every list.
We prove the claim by induction on \(s\).

**One prime.** For \(s=1\) take representatives of bases of the marked
spaces and for each required pair \(a,b\) choose a continuous cochain
\(\gamma\) with \(d\gamma=a\cup b\) using the Weil pairing on \(W_J\).
The class vanishes by local Kummer isotropy and Brauer reciprocity.
Enlarge the protected set by the ramification of all these finite data.
For one new prime parameter the change of the first entry is
\[
 \psi_{a,b}(\sigma)=\gamma(\sigma)+
 e_{W_J}((\sigma-1)^{-1}a(\sigma),b(\sigma)).
\]
This is [Morgan, Lemma 2.8, Definition 3.1, Remarks 3.2, 3.4 and Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10).
It applies to the varieties \(C\) without a simplicity assumption
on \(W_J\). The parameter is trivial at the enlarged set, and
\(\sigma-1\) is invertible by the filtration. The reading is a class
function.

Take a finite Galois quotient recording all data of all lists and
the ray field for the enlarged set. Sample uniformly from its elements
acting trivially on the ray field and as three-cycles on \(V\). For
each element realise its conjugacy class by a distinct fresh prime
and choose a ray-trivial generator. The resulting finite distribution
has zero mean for every test, as follows.

Fix one test. Write each wedge as a sum of basis wedges and evaluate
the first forms linearly on these expressions. For the span \(U\) of its projected classes in \(H^1(K,V)\),
evaluation on \(G_{K(V)}\) fills \(\operatorname{Hom}(U,V)\).
Indeed \(H^1(S_3,V)=0\), and a proper submodule of the direct sum of
simple copies of \(V\) would yield a dependence since
\(\operatorname{End}_{S_3}V=\mathbb F_2\). Restricting further to fix
\(K_I\) preserves the image, since the lost quotient would be trivial
as an \(S_3\)-module by abelianity, whereas this sum has no trivial
quotient. Choose \(u,u'\) in that subgroup with evaluations
\(\alpha(-)v,\alpha'(-)v'\) where \(e(v,v')=1\) and
\((\alpha\wedge\alpha')(t)=1\). Such decomposable functionals separate
bivectors.

Start at \(u_0=u\) and form \(u_r=[g_r,u_{r-1}]\) with an inertia
element \(g_r\) at \(p_r\) flipping just index \(r\) and acting trivially
on \(V\). Every \(u_r\) acts trivially on the modules of this list.
The cocycle identity gives
\(a(u_r)=(g_r-1)a(u_{r-1})\). Thus \(a(u_d)=0\) on proper subsets,
and on the full set it is constant with entry \((\pi_J a)(u)\),
since the product of the differences is the group norm
\(\prod_r(1+g_r)=\sum_{\tau\in\operatorname{Gal}(K_I/K)}\tau\)
on the coordinate factor.
The commutator \(w=[u_d,u']\) kills the input cocycles of this list
and fixes all abelian fields. On the subgroup acting trivially on
\(W_J\), the coboundary identity gives
\[
 \gamma(w)=e_{W_J}(a(u_d),b(u'))+e_{W_J}(a(u'),b(u_d)).
\]
Consequently right multiplication of \(\sigma\) by \(w\) preserves
the sampling set and adds to the readings exactly the translation
by \(\alpha\wedge\alpha'\) on full factors. Indeed the correction
in \(\psi\) is unchanged and the cross term involving \(b(w)\)
vanishes. It reverses this test. Each test can use its own permutation
of the same finite uniform sample. This includes \(d=0\).

**Comparison for one pair.** Fix distinct fresh parameters \(p,q\).
For a factor \(C\) write \(C_p=C^p,C_q=C^q\), and take
\(R=\operatorname{Res}_{K(\sqrt{pq})/K}(C_p)_{K(\sqrt{pq})}\).
Suppress any further common twist by \(n\). In geometric coordinates
\[
 \phi:C_p\times C_q\to R,\qquad (P,Q)\mapsto(P+Q,P-Q).
\]
Galois conjugation interchanges the outputs exactly when the relative
sign changes, so this descends. For the product polarisations
\(\phi^\dagger\phi=[2]\). On two-torsion \(\phi\) kills the diagonal
and \(\phi^\dagger=(\pi,\pi)\) where \(\pi\) sums the two coordinates.
For \(i\ge2\) take \(x,y\in F_i(C_p)\cap F_i(C_q)\). In
\(H=F_{i-1}(R)\) with form \(b=b_{R,i-1}\), take \(X,Y\) projecting
under \(\pi\) to \(x,y\) and orthogonal to \(N=\ker(\pi|_H)\). Then
\[
 b_{C_p,i}(x,y)+b_{C_q,i}(x,y)=b(X,Y).                           \tag{3}
\]
Indeed lift \(x\) on the two sides to \(u\in D_i(C_p\times C_q)\).
Then \(2^{i-1}\phi u=0\), so \(\phi u\in D_{i-1}(R)\) by the torsion
identification. Set \(X=2^{i-2}\phi u\). Applying \(\phi^\dagger\)
gives \((x,x)\), and \(b(X,z)=\langle u,\phi^\dagger z\rangle=0\)
for \(z\in N\). With the analogous \(v,Y\) for \(y\),
\[
 b(X,Y)=2^{i-2}\langle\phi u,\phi v\rangle
       =2^{i-1}\langle u,v\rangle.
\]
Two choices differ by an element of \(N\cap N^\perp\), proving (3)
for all choices. Adding \(\pi^*\eta\) to \(b\) preserves the tests
for orthogonality and adds \(\eta(x,y)\) to the answer.

**Induction.** Choose a pool of \(L\) distinct first primes \(p\),
large enough that \(1/L<\epsilon^2/2\). We will sample one uniformly,
independently of a common remaining product \(n\) of \(s-1\) primes.
Protect the entire pool for the remaining choices. A step-one test
at \(pn\) is a step-one test on the list twisted by \(p\) with the
same projection maps. Include all these tests for the induction.

For \(i\ge2\) and fixed distinct \(p,q\) in the pool consider
\(f(pn)f(qn)\). Enlarge the index set by the pair \((p,q)\). Include
\(C_p,C_q,R\) for each old factor. The first two omit the new index.
By independence of the quadratic extensions and transitivity of Weil
restriction, \(R\) has indices \(J\cup\{d+1\}\), twist parameter
\(ap\) if \(C\) had parameter \(a\), and projection \(\pi_J\pi\).

Partition by the histories through step \(i-2\) on this enlarged list.
On each part, the product is a function of the step \(i-1\) forms.
First check the two old histories, now available on the factors
omitting the new index. If either fails set the function to zero.
Otherwise compute each sum of two entries by (3), decomposing \(t_C\)
into simple wedges. This defines a function even on formal tuples
of alternating forms, setting it to zero if any required orthogonal
lift fails to exist. The independence of choices in (3) is linear
algebra and holds on these tuples too.

Choose an alternating \(\beta\) with \(\beta(t)=1\) on the space of
old projections, extending it to include the new projections. Translation
on the new full factors by \((\pi_J\pi)^*\beta\) fixes both history
checks and all lift tests. By (3) it reverses the sign of the function
where nonzero. Its finite Fourier expansion on the tuple of form
spaces therefore uses only characters nontrivial on this translation
(pair the coefficient sum with its translate). Each has nonzero
projected total wedge for the enlarged list. With its history indicator
it is a test of type (2) at step \(i-1\).

There are finitely many expansions after the pool is fixed. Apply the
induction hypothesis **once** to their characters and all step-one
tests above, with error small enough to bound every cross expectation
by \(\epsilon^2/2\) in absolute value and every step-one mean by less
than \(\epsilon\). This is possible by summing absolute coefficients,
including all history parts. For each higher test,
\[
 \left|\mathbb E_{p,n} f(pn)\right|^2
 \le \mathbb E_n\left|L^{-1}\sum_p f(pn)\right|^2
 \le L^{-1}+\epsilon^2/2 .
\]
This proves the claim without any interchange of limits.

**Extracting a prescribed history.** Apply the claim with \(s=h\),
no pairs and the list \(B_1,\ldots,B_l\) itself. Write
\[
 \mathcal A_i=\prod_c \operatorname{Alt}(H_{c,i}),\qquad
 N_i=|\mathcal A_i|=2^{\sum_c\binom{\dim H_{c,i}}2},\qquad
 A_i=(A_{c,i})_c.
\]
Let \(P_i\) be the probability that the first \(i\) tuples equal
their targets, with \(P_0=1\). On the preceding event the domains
are exactly \(H_{c,i}\) by the radical rule. Each nonzero character
\(t\in\mathcal A_i^\vee=\bigoplus_c\bigwedge^2 H_{c,i}\) has
nonzero total wedge by the injection in the statement, since exterior
squares preserve inclusions of vector spaces. With that event as its
indicator, the character of the actual forms is thus a test \(f_{i,t}\)
of (2). Take **all** these tests at all steps in one distribution.

Fourier inversion of the singleton \(\{A_i\}\) gives
\[
 P_i=N_i^{-1}\left(P_{i-1}
      +\sum_{0\ne t\in\mathcal A_i^\vee}(-1)^{A_i(t)}
              \mathbb E f_{i,t}\right),\qquad
 \left|P_h-\prod_{i=1}^h N_i^{-1}\right|\le h\epsilon .
\]
Thus changing the target inserts signs and changes the dimensions of
later domains. There is no division by a possibly small history
probability. When \(N_i=1\) the sum is empty. Choose
\(\epsilon<h^{-1}\prod_i N_i^{-1}\), then exclude the primes of each
success before repeating. The lemma follows by taking one curve and
all forms zero. \(\square\)

## Producing the discrepancy

**Theorem (Unbounded separation at the first differing level).**

Suppose \(k\ge2\), \(E[2^k]\simeq A[2^k]\) and
\(E[2^{k+1}]\not\simeq A[2^{k+1}]\). Fix \(S\) as above. For every
\(m\ge1\) there are infinitely many common twists \(d\), square on
\(S\), with
\[
 \dim D_1(B^d)=2m+O(1)\quad(B=E,A),\qquad
 D_k(E^d)\simeq(\mathbb Z/2^k)^{\dim D_1(E^d)},\qquad
 \dim F_k(A^d)=O(1).
\]
The bounds can depend on \(K,E,A,k,S\), independently of
\(m\). The roles can be reversed.

*Proof.* We give the construction from Volume III with the changed
Frobenius prescription. First enlarge \(S\) by finitely many split
primes until the only class unramified outside \(S\) and zero at
\(S\) is zero. Indeed the original space unramified outside \(S\)
is finite by Hermite–Minkowski, and every nonzero class restricts
nontrivially to \(G_M\) by \(H^1(S_3,V)=0\). Chebotarev gives a
detecting split prime for each. A new strict class would be unramified
at all added places and hence old. Use this fixed enlargement from now on.

Let \(c_0\) be the dimension of the space unramified outside \(S\),
and \(U\) its image at \(S\). For the quadratic structure of \(E\),
\(U\) is maximal totally singular in \(\bigoplus_{v\in S}H^1(K_v,V)\).
The same holds after enlargement of the set. We use
[Klagsbrun–Mazur–Rubin, proof of Theorem 3.9](https://arxiv.org/pdf/1111.2321#page=7)
(their space \(Z\)), Lemma 3.7 and Propositions 5.8–5.9 for the
quadratic structure and the two ramified planes at split primes.
Choose a totally singular complement \(U'\) to \(U\) by a hyperbolic
basis.

At a fresh split prime \(p\), the enlarged global image has dimension
\(\dim U+2\) and localisation still has zero kernel. Projection of its
old coordinates modulo \(U'\) is surjective already on the old classes.
The two-dimensional kernel maps injectively by inertia at
\(p\) to \(V\). Indeed an unramified class there is old, with old
coordinates in \(U\cap U'=0\), hence zero. Its local image at \(p\)
is therefore a totally singular plane transverse to the unramified
plane, one of the two ramified Kummer conditions for \(E\).
Choose two global classes giving a basis by inertia.

Select \(m\) such primes successively with \(Z(\sigma_p)=D\) and all
previous pairs zero locally at the new prime. To check compatibility
start with a lift in \(G_M\) giving \(D\). Each previous pair consists
of homomorphisms on \(G_M\). Inertia at its own prime evaluates to an
ordered basis in that pair and zero on all other pairs. Conjugates
supply every ordered basis, spanning \(V^2\) additively (fixing one
entry and adding two bases gives that entry zero and any desired
nonzero other entry by varying the fixed vector). Both untwisted
division representations are unramified at these primes, so products
of those conjugates correct all evaluations without changing \(D\).
Apply Chebotarev to the finite quotient recording the representations
and classes, choosing places above the primes to realise the chosen
elements. The reverse cross evaluations vanish by global reciprocity.
The contribution at \(S\) is zero by isotropy of \(U'\), and at the
earlier prime the two inertia vectors test every unramified vector
by local duality. Everywhere else either both classes are unramified
or the earlier one is locally zero.

Choose a global squareclass \(d_0\) square on \(S\) and matching the
selected ramified conditions at \(P=\{p_1,\ldots,p_m\}\), with just
one additional ramified prime of three-cycle Frobenius. Explicitly
choose \(a\) by weak approximation with these local classes, valuation
zero at finite \(S\), valuation one on \(P\), and write
\((a)=(\prod_{p\in P}p)J\). Use a ray modulus on \(S\cup P\) forcing
local squares and including the conductor of the quadratic subfield
of \(M\). The ray field meets \(M\) in exactly this subfield by
abelianity. The ideal \(J\) has trivial quadratic Artin symbol by
reciprocity since \(a\) is square on \(S\) and \(P\) splits.
Take a prime \(r\) in the ray class of \(J\) with three-cycle
Frobenius by Chebotarev. Write \(rJ^{-1}=(b)\) with \(b\) ray-trivial
and take \(d_0=ab\).

The \(2m\) chosen classes are independent by inertia. Imposing zero
at \(S\) costs at most \(c_1=\sum_{v\in S}\dim H^1(K_v,V)\).
The rest satisfy both residual Selmer conditions by the local
calculation with \(i=1\), since \(E[4]\simeq A[4]\). Conversely,
either residual group maps by inertia to \(V^m\) with kernel of
dimension at most \(c_0\), since local cohomology vanishes at \(r\).
Thus the two dimensions are between \(2m-c_1\) and \(2m+c_0\).

Apply the lemma with \(B=E^{d_0}\), \(h=j=k-1\), protecting
\(S\cup P\cup\{r\}\). For each resulting twist \(d=d_0n\), both
marked residual spaces stay unchanged, all classes on \(E^d\) lift
to \(D_k\), and \(b_{E^d,j}=0\). In particular \(D_k(E^d)\) is free
of the asserted rank. Only now form \(L,Y\) of (1) on this final twist.
Since \(D_j(E^d)\) surjects onto \(D_1(E^d)\) by reduction, the
codimension of \(Y\) there is at most
\[
 c_j'=\log_2\left|\prod_{v\in S}H^1(K_v,E[2^j])\right|.
\]
Indeed the quotient by \(L\) embeds in this fixed finite group by
local squareness and the quotient by \(Y\) is its subquotient.
No cost proportional to the number of twisting primes occurs.

The inertia image of \(Y\) in \(V^m\) has codimension at most
\(c_1+c_j'+c_0\). By (1) the restriction of \(b_{A^d,j}\) to \(Y\)
is the pullback of the restriction of the orthogonal sum of \(m\)
copies of \(e(D-, -)\). Each block is nondegenerate. Restricting
a bilinear form to a subspace of codimension \(c\) deletes at most
\(c\) rows and \(c\) columns in adapted bases, and pullback along a
surjection preserves rank. Hence the rank on \(F_j(A^d)\) is at
least \(2m-2(c_1+c_j'+c_0)\). Since its dimension is at most
\(2m+c_0\), the radical \(F_k(A^d)\) has bounded dimension.
Reversing the curves gives the reverse separation. \(\square\)

## Deduction for near-companions

For a finite abelian group \(G\) put \(r_i(G)=\dim_{\mathbb F_2}
(2^{i-1}G)[2]\). A map with kernel and cokernel of orders at most
\(C\) has the same bounds on the induced map of \(2^{i-1}\)-multiples,
since the new cokernel is a quotient of the old one. In a short exact
sequence the two-rank of the middle group lies between the larger of
the outer ranks and their sum, by taking two-torsion and reduction
modulo two. Thus the two maps to the common group bound the difference
of the two \(r_i\)'s by \(4\log_2 C\), uniformly in the twist.

Assume \(2^k\mid n\) and near-companionship at \(n\). The case \(k=1\)
follows from Theorem III.6.1 and the bounded comparison of
\(\operatorname{Sel}_2\) with \(\operatorname{Sel}_{2^l}[2]\) in the
proof of Corollary III.6.2 for \(l=v_2(n)\) (equality if \(l=1\)).
This handles even an initially arbitrary image on \(A[2]\).
Now both curves have full residual image. Primary decomposition of
the Kummer sequence identifies the two-primary part of
\(\operatorname{Sel}_n\) with \(D_l\). Hence for \(i\le k\),
\(r_i(\operatorname{Sel}_n)=\dim F_i\). Inductively, given agreement
at \(2^i\) for \(2\le i\le k\), disagreement at \(2^{i+1}\) contradicts
the bound on \(r_i\) by unbounded separation. This proves necessity.
Mazur–Rubin with \(p=2\) gives sufficiency at \(n=2^k\). \(\square\)

**Corollary (Four-Selmer detection over number fields).**

Under the same residual hypothesis, \(4\)-Selmer near-companionship
is equivalent to \(E[8]\simeq A[8]\). Already \(4\mid n\) suffices for
the necessary direction at level eight. This case is independent of
the finite averaging argument.

*Proof.* First obtain the four-torsion marking as above. In the
separation proof take \(k=2\), so \(j=1\) and \(L=Y\) is the strict
residual space. Use the direct height-one argument from Morgan in
place of the lemma. Its possibly larger auxiliary support consists
entirely of three-cycle primes and leaves the split inertia image and
(1) fixed. The same rank bound contradicts bounded difference of
\(r_2\) unless the eight-torsion modules agree. Apply Mazur–Rubin for
the converse at \(n=4\). \(\square\)

At \(k=3\) the construction uses two additional prime parameters to
kill the first and second forms on \(E\). In (1) the matrix is
\((\rho_{A,16}\rho_{E,16}^{-1}-1)/8\bmod 2\). The first form on \(A\)
may still be nonzero. Its radical contains the reductions of the
strict four-Selmer lifts, which suffice to give the rank bound on the
second form. Thus \(8\)-Selmer near-companionship detects sixteen-torsion.

## Scope and review

The result concerns each fixed height and the full residual image.
It leaves other residual images and odd-primary detection untreated.
The finite averages give no assertion of density in conductor order.
For applications see the [exact primary-group prescriptions](HECKE_SELMER_SPECTRUM.md#exact-primary-groups-on-an-infinite-character-group).
The main points for specialist review are the common cocycle lifts
in (1), the change of index sets and orthogonality in (3), and the
simultaneous choice of a single remaining distribution in the induction.
