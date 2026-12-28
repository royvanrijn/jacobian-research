# Two-power Selmer near-companions with cyclic cubic residual image

Let \(K\) be a number field and \(E,A/K\) elliptic curves. Assume
\(M=K(E[2])\) is cyclic cubic. All twists are common quadratic twists,
parametrised by \(d\in K^\times/K^{\times2}\). Write
\[
 D_i(B)=\operatorname{Sel}_{2^i}(B/K),\qquad
 F_i(B)=2^{i-1}D_i(B)\subset D_1(B),\qquad f_i(B)=\dim_{\mathbf F_2}F_i(B).
\]
Near-companionship at \(n\) means maps from the two twisted \(n\)-Selmer
groups to a common abelian group depending on \(d\), with kernels and
cokernels of uniformly bounded order.

**Theorem (Cyclic cubic near-companions).**

For every fixed \(h\ge1\) the following are equivalent.

1. \(E,A\) are \(2^h\)-Selmer near-companions over \(K\).
2. The differences \(\log_2|D_h(E^d)|-\log_2|D_h(A^d)|\) are bounded in
   absolute value as \(d\) varies.
3. \(E[2^{h+1}]\simeq A[2^{h+1}]\) as \(G_K\)-modules.

Already \(n\)-Selmer near-companionship with \(2^h\mid n\) forces the same torsion isomorphism.
Together with the [full-image theorem](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md)
this covers every irreducible two-torsion module on one curve. The only
subgroups of \(\mathrm{GL}_2(\mathbf F_2)\) without a fixed nonzero vector
are \(C_3\) and \(S_3\).

[Mazur–Rubin, arXiv §7.3, Definition 7.11 and Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16)
give the definition and the implication from torsion to near-companionship.
[Conjecture 7.14](https://arxiv.org/pdf/1203.0620#page=17) asks for
agreement at \(n\) itself. [Yu, Theorem 2](https://arxiv.org/pdf/1610.01195#page=2)
gives agreement at two from bounded two-Selmer rank differences with
no image restriction. The issue here starts with equal two-torsion.
The [relative quadratic twist case](HECKE_FREY_MAZUR_TWISTS.md) has a
scalar difference at the first step. General pairs require treating the
part of the division action that is semilinear over \(\mathbf F_4\).

[Kim–Yu, Theorem 2](https://arxiv.org/pdf/2612.30264#page=3)
give simultaneous growth of the two-Selmer dimension and first pairing
rank for one elliptic curve over a number field. [Bartel–Morgan,
Theorem 1.3 and Remark 1.5](https://arxiv.org/pdf/2612.02246#page=2)
relate Hermitian matrix counts to two-Selmer statistics for abelian
varieties over \(\mathbf Q\) with full rational two-torsion and extra
endomorphism hypotheses. Here the scalar field comes from the residual
centralizer alone, and we need to compare two curves at arbitrary height.

The argument first identifies exactly the translations available from
commutators. At the first level where the common action ceases to be
linear over the unramified quadratic ring, a comparison of the curve
with itself determines the pairing modulo those translations. We choose
a radical there whose binary basis remains independent over \(\mathbf F_4\).
On that space the translations supply every alternating form. A block
of three split primes handles a scalar discrepancy after this transition.

## The commutator image

Put \(F=\mathbf F_4=\mathbf F_2(\omega)\), with \(\omega^2+\omega+1=0\),
\(\bar x=x^2\), and write \(\operatorname{Tr}\) for the trace to \(\mathbf F_2\).
Identify \(V=E[2]\) with \(F\), a generator acting by \(\omega\).
Then \(e(x,y)=\operatorname{Tr}(x\bar y)\) is the binary Weil pairing.
The endomorphisms by \(F\) make \(\mathcal H=H^1(K,V)\) an \(F\)-space.
We do not assume that Selmer groups are \(F\)-subspaces.

**Proposition (Image of commutators).**

Let \(U\subset\mathcal H\) have finite dimension \(a\) over \(F\). For
\(u,u'\in G_M\) let \(l,l'\) be evaluation on them. A single pairing
\[
 (x,y)\longmapsto e(lx,l'y)+e(l'x,ly)                              \tag{1}
\]
is the trace of a Hermitian form of \(F\)-rank at most two, and every
such trace occurs. Their sums are precisely the invariant alternating
forms \(b(\omega x,\omega y)=b(x,y)\), of binary dimension \(a^2\).
A Hermitian form of rank \(q\) gives binary rank \(2q\).

On a binary subspace \(W\subset U\), the sums are exactly the alternating
forms invariant on \(W_0=W\cap\omega W\). If \(\dim_F W_0=c\) and
\(\dim_{\mathbf F_2} W/W_0=b\), the image has binary dimension
\(c^2+2cb+\binom b2\).

*Proof.* Evaluation fills \(U^\vee_F\). Restriction to \(G_M\) is
injective on classes by inflation-restriction and \(H^1(C_3,V)=0\).
The evaluations form an additive subgroup of the dual, stable under
\(\omega\) by conjugation. A proper \(F\)-subspace would annihilate
a nonzero class. Restriction further to fix a finite abelian extension
of \(K\) leaves the image unchanged, since the quotient lost would have
trivial conjugation action and \(\omega-1\) is invertible.

The form before taking trace in (1) is
\(lx\,\overline{l'y}+l'x\,\overline{ly}\).
A diagonal line comes from \(l'=\omega l\). A nonsingular Hermitian plane
has an isotropic basis with mutual pairing one, so two independent
functionals give it. Indeed every Hermitian form diagonalises with
nonzero entries one by splitting off norm-one vectors. If all norms
vanish, expanding the norms of \(x+ty\) for all \(t\in F\) gives the zero
form by trace duality. In the diagonal plane \((1,1),(1,\omega)\)
are independent isotropic vectors and one can rescale the second.
This proves the assertion including singular forms by passage to the
quotient by the radical.

For any invariant symmetric binary form \(b\), define \(h(x,y)\) by
\(\operatorname{Tr}(t h(x,y))=b(tx,y)\) for every \(t\in F\).
Invariance moves \(t\) across as \(\bar t\), so \(h\) is Hermitian.
Conversely the trace is alternating since the diagonal lies in
\(\mathbf F_2\). Trace duality gives equality of the radicals. Counting
the diagonal bits and off-diagonal entries gives \(a^2\).

The subspace \(W_0\) is the largest \(F\)-subspace in \(W\).
Binary basis lifts of \(W/W_0\) are \(F\)-independent modulo \(W_0\).
Indeed a relation \(x+\omega y\in W_0\) between two binary combinations
puts \(y\), then \(x\), in \(W_0\). Extend an invariant form on \(W_0\)
using its Hermitian lift. Against each new basis vector any binary
functional on \(W_0\) is the trace of an \(F\)-linear one. Between new
vectors choose entries with the desired traces and fill the diagonal
arbitrarily in \(\mathbf F_2\). Extend to \(U\) by a basis. This also
gives the dimension formula. In particular the codimension inside
all binary alternating forms is \(c(c-1)\), zero precisely for \(c\le1\). \(\square\)

## Moving higher forms within their cosets

We use the [lifting and radical calculation](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#lifts-and-pairings).
For the varieties \(C\) below, \(C(K)[2]=0\), the polarisation comes
from a rational symmetric divisor, and the alternating form on \(F_i(C)\)
is
\[
 b_{C,i}(2^{i-1}u,2^{i-1}v)=2^{i-1}\langle u,v\rangle_{\rm CT},
 \qquad u,v\in D_i(C),\qquad \operatorname{rad} b_{C,i}=F_{i+1}(C).
\]
Use the binary identification on values killed by two.
These facts use [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
and [Morgan, §2.2](https://arxiv.org/pdf/2309.02374).

**Lemma (Translation of successive pairings).**

Fix an elliptic curve \(B\) with this residual module, a finite set
\(T\) containing infinity, two and bad reduction, and \(s\ge1\).
There is a nonempty finite collection of realised histories
\((b_1,\ldots,b_s)\) for twists of \(B\) square on \(T\), ramified
at exactly \(s\) further primes, all inert in \(M\), with unchanged
marked \(D_1\). For any prefix of length \(i-1\) in the collection,
the possible next forms in the collection are closed under addition
of all Hermitian traces restricted to the current \(F_i\) from its
\(F\)-span in \(\mathcal H\). One may exclude any further finite
set of primes.

*Proof.* We give the changes to the
[finite averaging argument, including its comparison (3)](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#a-finite-averaging-argument-for-all-heights).
In particular, there need be no predetermined zero coset.

At every choice of a new prime use the ray class group **modulo squares**
for the current protected set. Take a modulus deep enough to force
local squareness of ray-trivial elements there, including real signs.
The corresponding elementary two-extension is disjoint from \(M\).
A prime \(\mathfrak p\) trivial in this quotient has
\((p)=\mathfrak p J^2\) for a fractional ideal \(J\) and a ray-trivial
element \(p\). We call \(p\) a parameter and use the same choice whenever
it reappears. Its only odd valuation is at \(\mathfrak p\), where we
require inertness. This works even if the full ray field contains \(M\).
Here and below we use [Milne, Class Field Theory, V.3.5–3.6](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
and [Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf).

For clarity, take any list in that argument. Its factors are Weil
restrictions of earlier twists of \(B\) from
\(K_J=K(\sqrt{p_r q_r}:r\in J)\), for subsets \(J\) of an index set
\(I\) of disjoint pairs of parameters. Their two-torsion is
\(W_J=V[\operatorname{Gal}(K_J/K)]\), with the sum pairing and coordinate
sum \(\pi_J\) to \(V\). Distinct odd supports guarantee independence.
The augmentation filtration has graded pieces sums of \(V\), giving
zero rational two-torsion and zero local \(H^1\) at fresh inert primes.
The sum of the origin divisors descends. Future parameters square at
the old places preserve all marked residual groups.

Test the sign of a sum of step \(i\) entries, multiplied by the indicator
of an exact preceding history of the list. Each character is specified
by bivectors \(t_C\in\bigwedge^2_{\mathbf F_2}F_i(C)\) on the spaces
given by that history. Retain the test precisely when some Hermitian
trace \(\beta\) on the \(F\)-span of the projections satisfies
\[
       \sum_{C:\,J=I}(\pi_J^*\beta)(t_C)=1.                       \tag{2}
\]
We show that any finite family of retained tests through step \(s\)
(including tests on different lists) can have all means arbitrarily
small in absolute value under one finite probability
distribution on products of \(s\) fresh parameters.

For one prime take cocycles \(a,b\) for each required entry and
\(d\gamma=a\cup b\) with the sum Weil pairing, protecting all ramification.
[Morgan, Lemma 2.8 and Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
give the change
\(\gamma(\sigma)+e_{W_J}((\sigma-1)^{-1}a(\sigma),b(\sigma))\)
at Frobenius \(\sigma\). These results precede the simplicity hypothesis
in §4. The primitive exists by local Kummer isotropy and Brauer reciprocity.
Sample uniformly in a finite Galois quotient recording all data, imposing
trivial action on the elementary ray field and nonidentity action on \(V\).
Realise each element by a fresh prime with that Frobenius up to conjugacy.
The reading is a class function.

By (1) a single commutator suffices to reverse each retained test.
Choose \(u,u'\in G_M\) fixing \(K_I\) with the required evaluations
on the projected classes. Starting from \(u\), take successive commutators
with inertia at the \(p_r\), obtaining \(u_*\). Each operation multiplies
a cocycle value by the corresponding flip minus one, by the cocycle
identity. Their product kills proper subsets and on full factors is
the group norm, giving a constant tuple with entry \((\pi_J a)(u)\).
For \(I=\varnothing\) take \(u_*=u\). Now \(w=[u_*,u']\) fixes all
abelian fields and kills the cocycles of the tested list. On the subgroup
acting trivially on the modules, the coboundary equation gives
\[
 \gamma(w)=e_{W_J}(a(u_*),b(u'))+e_{W_J}(a(u'),b(u_*)).
\]
Thus \(\sigma\mapsto\sigma w\) adds exactly (1) pulled back on full
factors, with the correction term unchanged. This permutation of the
sample gives zero mean. Different tests may use different permutations.

For the induction take a pool of \(L\) first parameters, protecting
the whole pool for the remaining \(s-1\) choices. Step-one tests carry
over on the individually twisted lists. For \(i\ge2\) compare a test
at \(pn\) and \(qn\) for distinct first parameters, with the same
remaining product \(n\). Adjoin the pair \((p,q)\) to the indices and
for each factor use \(C^p,C^q\) and
\(R=\operatorname{Res}_{K(\sqrt{pq})/K}(C^p)_{K(\sqrt{pq})}\),
suppressing the common \(n\). Only the last can have full indices.
The isogeny \((P,Q)\mapsto(P+Q,P-Q)\) has polarised square two.
As proved in the linked comparison (3), the sum of corresponding
step \(i\) entries on \(x,y\) is \(b_{R,i-1}(X,Y)\) for lifts under
the pair sum \(\pi\) orthogonal to its kernel in \(F_{i-1}(R)\).
Indeed applying the isogeny to two step \(i\) lifts of \(x\) kills
their diagonal reduction and yields a step \(i-1\) lift on \(R\).
The adjoint on two-torsion is \((\pi,\pi)\), giving the projection
and orthogonality by naturality. Pairing two such lifts gives the
identity. Two orthogonal choices differ by an element of the kernel
orthogonal to that kernel, so the value is independent of choices.

Partition by enlarged histories through \(i-2\). The product of tests
is now a function of step \(i-1\) forms, zero on failed old histories
or failed orthogonal lift tests. Translate just the new full factors
by \((\pi_J\pi)^*\beta\) using (2), extending the Hermitian form by
a basis to the sum of the old and new projected spans if necessary.
This fixes the checks and orthogonality and
negates the product wherever nonzero. Its Fourier expansion therefore
uses only retained tests at step \(i-1\). Apply the induction once to
all these finitely many expansions and the step-one tests. Each cross
mean can be made smaller than \(\epsilon^2/2\) in absolute value by
bounding the sum of absolute Fourier coefficients. Taking the first
parameter uniformly and independently, Cauchy–Schwarz bounds the
square of each higher mean by \(1/L+\epsilon^2/2\). Take
\(1/L<\epsilon^2/2\). This proves the claim.

Finally take the single factor \(B\), no pairs, and all retained tests
over every possible history. On the finite set of histories take a
subsequential limit of these distributions as the errors go to zero.
Every positive-mass history is realised, since an absent history has
zero mass throughout. At each positive-mass prefix, the conditional
Fourier coefficients nontrivial on the translation subgroup vanish
by (2). Fourier inversion gives invariance under that subgroup. The
support of this limit is the required collection. \(\square\)

## Split primes and the next division digit

Fix \(k\ge1\) and a marking \(E[2^k]\simeq A[2^k]\). Let \(S\) be
a fixed finite set covering infinity, two and bad reduction of both
curves. Use twists square on \(S\), with ramified split primes \(P\)
outside \(S\) and all remaining ramification inert in \(M\).
Write \(n\) for the inertia map from residual classes to \(F^P\),
choosing a place and a tame generator at each prime. Use
\[
 [x,y]=\operatorname{Tr}\sum_p x_p\bar y_p,\qquad
 Q_{H,t}(x,y)=[Hx+\operatorname{diag}(t)\bar x,y],\qquad H=H^* .
                                                                    \tag{3}
\]
Here star is conjugate transpose. These are symmetric binary forms.
The semilinear summand need not be alternating on the ambient space.
The kernel of \(Q_{H,t}\) there is the kernel of its displayed operator.

Choose \(s_0\in G_K\) of image of order three in the joint representation
modulo \(2^{k+1}\) by Cauchy's theorem, since the residual kernel is
a two-group. Use compatible bases in which \(s_0\) acts by multiplication
by \(\omega\) on \(\mathcal O=(\mathbb Z/2^{k+1})[X]/(X^2+X+1)\),
where \(\omega\) also denotes the root in this ring. Indeed \(s_0-1\)
is invertible on the modules, and a lift of a nonzero residual vector
and its \(s_0\)-translate form a basis. Choose the two vectors to
match under the marking. Every endomorphism is uniquely \(a+b\tau\),
with \(\tau x=\bar x\), the involution sending \(\omega\) to \(\omega^2\).
This follows by evaluating on \(1,\omega\), since \(\omega-\bar\omega\)
is a unit. Write \(a_B(g),b_B(g)\) for these coefficients of \(\rho_B(g)\).

For \(g\in G_M\) put
\[
 Z(g)=\frac{\rho_A(g)\rho_E(g)^{-1}-1}{2^k}\bmod 2
     =\lambda(g)+z(g)\tau .
\]
This is additive on \(G_M\). The determinants agree, hence \(Z\)
has matrix trace zero. The trace of \(a+b\tau\) over the binary field
is \(\operatorname{Tr}(a)\), so \(\lambda\in\mathbf F_2\).
Under conjugation by \(s_0\) the scalar is fixed and \(z\) is multiplied
by \(\omega^2\). If the two representations are equal on \(G_M\) and
on \(s_0\) they agree everywhere.

For \(1\le l\le k\), whenever \(b_B\equiv0\bmod 2^l\) write
\(t_{B,l}(g)=b_B(g)/2^l\bmod 2\) on \(G_M\).
This is again additive by multiplication, since \(a_B\equiv1\bmod2\)
there, and transforms as \(z\) does. Vanishing of a semilinear
coefficient to a given precision on \(G_M\) gives the same vanishing
on \(G_K\) since \(s_0\) acts linearly. On \(G_M\) we also have
\(Z=(\rho_A-\rho_E)/2^k\bmod 2\). Thus the possibilities are as follows.

* **Linear through \(2^k\).** Both actions commute with \(\mathcal O\)
  modulo \(2^k\). Write \(t_E=t_{E,k}\), \(t_A=t_{A,k}\).
  Then \(z=t_E+t_A\). If \(\lambda=0\) and the two \(t\)'s are
  nonzero proportional maps, conjugating one representation by a
  power of \(\omega\) aligns them and leaves both scalar parts unchanged.
  This gives isomorphism at \(2^{k+1}\). The same holds when
  \(\lambda=t_E=t_A=0\).
* **An earlier semilinear term.** Let \(r<k\) be the first index at
  which \(t=t_{E,r}=t_{A,r}\ne0\). Equivalently, both actions are
  linear modulo \(2^r\) and cease to be so modulo \(2^{r+1}\).
  If \(\lambda=0\) and \(z\in\{0,t\}\), there is again isomorphism
  at \(2^{k+1}\). In the latter case conjugate one action by
  \(u=1+2^{k-r}\omega\). Its semilinear coefficient is multiplied by
  \(u/\bar u\equiv1+2^{k-r}\pmod{2^{k-r+1}}\), cancelling the
  difference. Its linear coefficient and \(s_0\) are unchanged.

In both cases the joint image of all semilinear readings being used
is an \(F\)-subspace, by conjugation and additivity. The scalar reading
ranges independently. Summing a reading and its two conjugates
projects to the scalar. Thus we can prescribe any point in the joint
semilinear image with scalar zero, and if \(\lambda\ne0\) we can also
prescribe scalar one with all semilinear readings zero.

### The residual graph

Given any finite list of attainable joint readings on \(G_M\), we
can choose fresh split primes realising them in order. At the same
time the residual Selmer equations on the inertia coordinates, up to bounded-dimensional
changes, can be made
\[
     Hx+\operatorname{diag}(t_{E,1})\bar x=0                         \tag{4}
\]
for **any** Hermitian matrix \(H\) over \(F\). Readings in matrices are
evaluated at our chosen Frobenius elements. For \(A\) add the operator
\(\operatorname{diag}(\lambda)+\operatorname{diag}(z)\tau\) when
\(k=1\), and add zero otherwise. Precisely, the kernel of \(n\) on
either residual group has bounded dimension and its image and the
corresponding model kernel intersect in bounded codimension in each.
All bounds here and below are independent of the number of primes.

To prove this, enlarge \(S\) once so that localisation there is
injective on classes unramified outside \(S\). The original space
is finite by Hermite–Minkowski, and every nonzero class is detected
at some fresh split prime by restriction to \(G_M\) and Chebotarev.
A class zero at the added primes is still unramified there.
By [Klagsbrun–Mazur–Rubin, proof of Theorem 3.9, space \(Z\)](https://arxiv.org/pdf/1111.2321#page=7)
the old global image is Lagrangian in the sum of the local Tate
spaces at \(S\), also after enlarging the set of places. Use only the
polar bilinear pairing. It is invariant under \(\omega\), and the
old image is \(F\)-linear. Thus by trace duality it is a Hermitian
Lagrangian and has a complementary Hermitian Lagrangian \(L\).
Indeed lift a dual basis and correct its Gram matrix \(G\) by adding
old vectors with coefficient matrix \(X\) satisfying \(X+X^*=G\).
The trace is onto on each diagonal.

With the combined condition \(L\) at \(S\), allowing ramification at
one new split prime \(p\) gives a space mapping isomorphically by
inertia to \(F\). The global image gains two binary dimensions since
the new local space has dimension four, projection at \(S\) modulo
\(L\) was already onto, and zero inertia forces an old class in the
intersection with \(L\), hence zero. This construction is \(F\)-linear.
Take the class \(x_p\) with inertia one. For a list these classes
form an \(F\)-basis under the combined condition by subtracting inertia
coordinates. Write \(C_{pq}=x_q(\sigma_p)\) for chosen Frobenius lifts.
At distinct primes \(C_{pq}=\overline{C_{qp}}\), by reciprocity applied
to arbitrary \(F\)-multiples of the two classes. The contribution at
\(S\) vanishes by isotropy, and the unramified versus inertia terms
pair by \(e\).

Select the primes successively. At the new prime all values of the
earlier \(x_q\)'s can be specified while fixing both division actions.
Start with a lift in \(G_M\) giving the required actions. At an earlier
\(q\), inertia gives one in its slot and zero in the others, fixing
both untwisted division representations by good reduction. Its
conjugates give all nonzero multiples in that slot. Multiply to correct
the evaluations and apply Chebotarev in the finite quotient recording
all data, choosing the place above the prime to realise the element.
This prescribes the off-diagonal entries.

At \(p\) a ramified twist has Kummer graph over inertia
\[
 x\longmapsto (B_p+\epsilon_p I)x,\qquad
 B_p=(\rho_{E,4}(\sigma_p)-1)/2\bmod 2 ,
\]
where the two ramified squareclasses toggle \(\epsilon_p\).
Indeed inertia by sign leaves just \(V\) as rational two-primary
torsion, and the Kummer cocycle of a point in \(V\) is computed on
a half of that point. See the [split calculation (N1)](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex).
The two-primary torsion represents points modulo every power of
two since the group has an open pro-odd subgroup of finite index.
The graph given by \(C_{pp}\) and this Kummer graph are both isotropic
for the Tate pairing, the first by reciprocity and the choice of \(L\).
Subtracting their isotropy equations cancels the inertia-inertia
term and makes their difference self-adjoint for \(e\).
The adjoint of \(a+b\tau\) is \(\bar a+b\tau\), so the linear part
of the difference lies in \(\mathbf F_2\). Its bit can thus be chosen
arbitrarily. The semilinear part is exactly \(t_{E,1}(\sigma_p)\).
This proves (4) under the combined condition.

The specified local classes and squares at \(S\) are realised with
just one extra inert prime. Take \(a\) by weak approximation, with
valuation one on \(P\) and zero at finite \(S\), and write
\((a)=(\prod_{p\in P}p)J\). Choose an inert prime \(\mathfrak q\)
in the class of \(J\) modulo squares of ray classes for \(S\cup P\).
Then \(\mathfrak q J^{-1}=(b)I^2\) with \(b\) ray-trivial, and \(ab\)
works. At inert primes the local \(H^1\) vanishes by local duality
and Euler characteristic on \(V\), then by filtration at every level.
Returning from \(L\) to the genuine conditions changes each space by
bounded codimension on intersection, since imposing zero at \(S\)
suffices for both. The kernel of inertia consists of old classes.
This proves the precise assertion. Later twists by the translation
lemma protect \(S\), \(P\) and the extra prime.

### What the self-comparison fixes

For \(1\le i<k\), on a twist as above, put
\[
 Y_i=2^{i-1}\ker\left(D_i(E^d)\longrightarrow
                   \prod_{v\in S}H^1(K_v,E^d[2^i])\right).
\]
Its codimension in \(F_i(E^d)\) is bounded by the binary log of the
order of the displayed product, fixed by local squareness. The
strict lifts agree with those for \(A\) since the marking reaches
\(2^{i+1}\). In particular \(Y_i\) is common and has bounded
codimension on both sides.

When \(i=k-1\ge1\), on \(Y_i\) we have
\[
 b_{E^d,i}+b_{A^d,i}
 =n^* Q_{\operatorname{diag}(\lambda),z}.                         \tag{5}
\]
This is the [common-lift formula (1)](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#the-local-difference-at-every-height).
Here are the hypotheses of its proof in this setting. The two
sequences with middle module \(E^d[2^{i+1}]\) agree under the marking,
including the residual pairing. In [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3)
use identical global cochains. At an unramified good place the lifts
can agree because the unramified conditions coincide. At \(S\) the
second input vanishes. Inert places outside \(S\) give no contribution.
At a ramified split place the local
\(2^i\)-Kummer representative for \(T=n_p(x)\) is computed on
\(2^iR=T\), hence uses only \(2^{i+1}\)-torsion. One level higher the
two representatives project to the same cocycle. Correct both by the
same lifted coboundary to match the global restriction. Their difference
in \(V\) is unramified with Frobenius value \(Z(\sigma_p)T\), by the
definition of \(Z\) and cancellation of the twisting signs modulo two.
The local pairing tests this against \(n_p(y)\), giving (5).
This uses no condition on the centralizer.

Suppose now that \(E\) is linear through \(2^{i+1}\). Then \(Y_i\)
is \(F\)-linear, since multiplication by \(\omega\) acts on the
strict lifts and preserves their local conditions by the same calculation.
Apply (5) with \(k\) there replaced by \(i+1\), comparing \(E\) with
itself using multiplication by \(\omega\) as marking from the first
copy to the second. In the first coordinates the second action is
\(\omega^{-1}\rho_E\omega\), which multiplies the semilinear
coefficient by \(\omega\). With \(t=t_{E,i+1}\) and \(b=b_{E^d,i}\),
\[
 b(x,y)+b(\omega x,\omega y)
     = [\operatorname{diag}((1+\omega)t)\overline{n(x)},n(y)] .
\]
The right hand side is exactly the same change for \(n^*Q_{0,t}\).
Hence \(b+n^*Q_{0,t}\) on \(Y_i\) is symmetric and invariant, so is
a Hermitian trace by the proposition. This also explains why the
ambient diagonal of \(Q_{0,t}\) causes no contradiction.

It follows that, at this step, we can arrange
\[
                   b_{E^d,i}|_{Y_i^\circ}=n^* Q_{H,t}|_{Y_i^\circ}             \tag{6}
\]
for any Hermitian \(H\), at a cost of bounded codimension.
Precisely, take one continuation of the current prefix in the lemma
and denote its \(Y_i\) by \(Y_i^\circ\). Extend the required Hermitian
translation from there to the \(F\)-span of \(F_i\) by a basis. The lemma gives a new
continuation with the desired equality on \(Y_i^\circ\).
The strict space of the new twist may differ. Intersect the two
spaces if (5) is also needed. The domain \(F_i(E^d)\) and the inertia
maps are fixed by the prefix. This argument only prescribes the next
form, without asserting control of the later strict lifts.

## Unbounded discrepancies

**Theorem (Cyclic cubic separation).**

Suppose \(E[2^k]\simeq A[2^k]\) and
\(E[2^{k+1}]\not\simeq A[2^{k+1}]\) for \(k\ge1\). Given any fixed
finite set of places and any \(m\ge1\), there are infinitely many
common twists square there with
\[
             f_k(E^d)=2m+O(1),\qquad f_k(A^d)=O(1).
\]
The bounds are independent of \(m\). The roles can be reversed.

*Proof.* Include the given places in \(S\). We call the residual graph
step \(l=1\) and the form on \(F_{l-1}\) step \(l\) for \(2\le l\le k\).
Take the split data and the initial twist as in (4). For \(k>1\) use
one collection from the translation lemma with \(B\) the initial twist
of \(E\) and \(s=k-1\). Choose its prefix successively.

Here is the dimension bookkeeping. If \(n\) maps the current space
onto a subspace of bounded codimension in \(F^P\), with bounded kernel,
and the form agrees on a subspace of bounded codimension with \(n^*Q\),
then the inertia image of its radical agrees with \(\ker Q\) up to
bounded codimensions on intersection. Indeed, on the comparison
subspace the image of the restricted radical is the radical of \(Q\)
restricted to its image \(U\). This contains \(U\cap\ker Q\) with
quotient embedding in the dual of \(F^P/U\) via \(v\mapsto Q(v,-)\). Passing from a restricted
radical back to the full one costs at most the number of omitted
equations and coordinates. This works for symmetric \(Q\) even if
its diagonal is nonzero. The kernel of \(n\) stays bounded throughout
by the residual estimate.

Consequently, as long as both actions are linear through the next
digit, use \(H=0\) in (4) or (6) with \(t=0\). The inertia image
continues to have bounded codimension in \(F^P\). Whenever we compare
the two curves at the last step, (5) holds on a subspace of bounded
codimension on both sides. For \(k=1\) we compare (4) directly.
All losses are bounded because \(k\) is fixed.

### Linear through the common level

Keep the full inertia space up to step \(k\) by the preceding rule.
At this last step the two model operators are
\[
 H+\operatorname{diag}(t_E)\tau,\qquad
 H+\operatorname{diag}(\lambda)+\operatorname{diag}(t_A)\tau .
\]
If \(\lambda\ne0\), take \(m\) primes with readings
\((\lambda,t_E,t_A)=(1,0,0)\), and \(H=0\). The operators are zero
and identity.

Otherwise, if \(t_A\ne0\), one can prescribe \((t_E,t_A)=(0,1)\).
Failure would make \(t_A\) a nonzero multiple of \(t_E\) by the
\(F\)-linear image description, excluded by nonisomorphism. Use
\(m\) such primes and \(H=0\). Conjugation of \(F\) is invertible.
If \(t_A=0\), then \(t_E\ne0\). Take \(2m\) primes with \(t_E=1\)
and \(H=I\). Now the first kernel is \(\mathbf F_2^{2m}\) and
the second is zero. This proves both estimates in every case,
including the passage from two-torsion to four-torsion.

### The common action has an earlier semilinear term

Keep the full inertia space up to step \(r<k\), the first common
semilinear term. We design the model kernel
\[
        R=\ker(H+\operatorname{diag}(t)\tau)\subset F^P
\]
at step \(r\) using (4) if \(r=1\) and (6) otherwise. We need
\(\dim_{\mathbf F_2} R=2m\), a binary basis of \(R\) independent over
\(F\), and a nonsingular restriction of the **last** difference
\(Q_{\operatorname{diag}(\lambda),z}\) to \(R\).

First suppose the joint semilinear image contains
\((t,z)=(1,\eta)\) with \(\eta\in F\setminus\mathbf F_2\).
Use \(2m\) copies with \(\lambda=0\) and \(H=I\).
Then \(R=\mathbf F_2^{2m}\) and the last difference on \(R\) is the
binary dot product since \(\operatorname{Tr}(\eta)=1\). This form
is nonsingular. Its diagonal vanishes on the actual comparison
subspace inside \(R\) by (5). We only use the rank estimate under
restriction.

Otherwise, since the joint image is \(F\)-linear and \(t\ne0\),
it is the graph \(z=\zeta t\) for \(\zeta\in\mathbf F_2\).
Nonisomorphism forces \(\lambda\ne0\) by the change of marking above.
The scalar difference vanishes on the standard binary lines.
Instead, in each of \(m\) disjoint triples of primes take
\[
 t=(1,1,0),\qquad \lambda=(0,0,1),\qquad z=(\zeta,\zeta,0).
\]
Write \(x\in F^2,\ y\in F\), put \(L=(1\ \omega)\), and choose
\[
 H=\begin{pmatrix} I_2+L^*L&L^*\\ L&1\end{pmatrix}.
\]
The bottom equation gives \(y=Lx\), and substitution in the top gives
\(x=\bar x\). Thus the kernel has basis \((1,0,1),(0,1,\omega)\)
independent over \(F\). On this basis the last difference has matrix
\[
 \begin{pmatrix}\operatorname{Tr}(\zeta)&1\\
                 1&\operatorname{Tr}(\zeta)\end{pmatrix}.
\]
Here \(\operatorname{Tr}(\zeta)=0\), and the off-diagonal entry is
\(e(1,\omega)=1\) from the third prime. Thus each triple contributes
a hyperbolic plane.

In either construction \(n(F_r(E^d))\) and \(R\) intersect in bounded
codimension in both. Within \(F_r\) take a subspace \(W\) mapping
isomorphically to this intersection. It has bounded codimension.
Its binary basis is independent over \(F\) in \(\mathcal H\) because
inertia is \(F\)-linear on \(\mathcal H\) and the same independence
holds in \(R\). At each step from \(r+1\) through \(k\) use the
translation lemma to make the current form zero on the intersection
of its domain with \(W\). This is possible by the proposition,
regardless of its original coset. The rank is at most twice the
codimension of that intersection, hence bounded. Consequently
\(f_k(E^d)=2m+O(1)\).

Finally take \(Y_{k-1}\) on the resulting twist. It has bounded
codimension in both penultimate spaces. Its intersection with \(W\)
maps onto a subspace of bounded codimension in \(R\). By (5) the
form for \(A\) there is the last difference, since the form for
\(E\) was made zero there. Restricting a nonsingular form to a
subspace of codimension \(c\) loses at most \(2c\) in rank. Thus
the form for \(A\) has rank at least \(2m-O(1)\) on a space of
dimension \(2m+O(1)\), proving \(f_k(A^d)=O(1)\).
Excluding previous auxiliary primes gives infinitely many twists
(use the extra inert prime for \(k=1\)). The argument applies in
either ordering. \(\square\)

## Deduction and scope

Near-companionship at \(2^h\) bounds the ratios of group orders in
both directions by the square of the kernel and cokernel bound.
For \(2^h\mid n\), near-companionship at \(n\) similarly bounds the
ratios for the two-primary parts, which are \(D_{v_2(n)}\) by primary
decomposition of the Kummer conditions. Thus it suffices to prove
that a bounded log difference at a single height \(h\) implies
agreement at \(2^{h+1}\), then use the possibly larger height \(v_2(n)\).

For unequal residual modules the fields differ, since the two
faithful embeddings of a given cyclic cubic group with a fixed
image are conjugate. As in the
[single-height size test](HECKE_FREY_MAZUR_TWISTS.md#one-size-at-one-height),
iterate [Yu, Theorems 4.4](https://arxiv.org/pdf/1610.01195#page=12)
[and 5.2](https://arxiv.org/pdf/1610.01195#page=13) in their respective
cases. With both field degrees divisible by three either two-Selmer
dimension can grow with the other fixed. With the other degree one
or two, grow that side only. Twisting preserves the fields. For any
curve \(B\), \(f_1(B)-2\le\log_2|D_h(B)|\le h f_1(B)\) by the
Kummer sequence, including rational two-torsion as in (2) of the
linked proof. Thus bounded log difference forces residual agreement.

Now \(B(K)[2]=0\) for both curves on all twists, so
\(\log_2|D_h|=\sum_{i=1}^h f_i\) and \(F_i\) decrease. If \(k\le h\)
is the last exponent of agreement, the sum through \(k-1\) differs
by \(O(1)\) by Mazur–Rubin applied to the common \(2^k\)-torsion
(empty sum for \(k=1\)). On the separating twists the term at \(k\)
differs by \(2m+O(1)\), and all further terms on the smaller side
are bounded. This proves the claimed implication. Mazur–Rubin gives
the converse, completing the proof.

### Finite checks and limits

The [binary linear algebra check](hecke-slice-profiles/replay/check_cyclic_cubic_selmer.py)
runs from the repository root with
`python3 research/arithmetic/hecke-slice-profiles/replay/check_cyclic_cubic_selmer.py`.
An internal run with CPython 3.12.3, standard library only, found 232
distinct single commutator forms and 512 sums on \(F^3\). It checked
the restriction dimension on all 2,825 binary subspaces and the triple
for both values of \(\zeta\). These finite checks are supplementary.
The proofs of the general statements above are independent of them.

The [cyclic cubic Watkins question](HECKE_WATKINS_ADDITIVE.md#remaining-obligations)
also involves a semilinear summand in the residual endomorphisms.
Here we detect it by evaluating two classes and using freely chosen
new primes. The vanishing of the first-order trace on that summand
persists. This argument supplies no bound on unramified class directions
at fixed level and leaves that Watkins question open.

This is an internal written proof. It makes no claim of density,
priority, independent review or formal verification. The principal
review points are the conditional translation argument, the strict
spaces in the self-comparison, the freedom of the marking and the
rank estimate through the first common semilinear term.
