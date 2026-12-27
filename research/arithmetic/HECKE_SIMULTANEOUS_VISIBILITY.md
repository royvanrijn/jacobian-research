# Simultaneous visibility at unbounded powers of two

For the elliptic curve of conductor 431 below, **every** doubled
finite abelian two-group occurs as the full two-primary
Tate–Shafarevich group on a positive density of rank-one twists,
with all its classes visible under one inclusion at the primitive
level. The [mixed exponent theorem](#arbitrary-doubled-groups-on-the-elliptic-curve)
assigns partners to the steps where the elliptic Selmer filtration
drops. For [orders four and eight](#orders-four-and-eight-together)
two raising primes suffice.
The [rank-zero theorem](HECKE_RANK_ZERO_VISIBILITY.md) realizes
the same groups in modular quotients at higher level, with one
unramified raising prime per partner. The twist by 205 gives
two independent classes detected separately at 13 and 31.

Three forms, one from each of three squarefree levels, can supply a
basis of one Selmer group. On dividing out any one rational line, the
other two then give **both** generators of the marked Tate–Shafarevich
group. Ramifying a common twist at all three raising primes puts these
generators in a single modular Jacobian.

For every \(r\ge4\) this gives a positive density of twists on which
each of the three marked groups is \((\mathbb Z/2^r)^2\) and every
class in each group is visible. The same proof works with any odd
number \(n\ge3\) of factors and \(n-1\) cyclic summands. We also obtain
an elliptic target at two fewer digits. The
[one-prime construction](HECKE_VISIBILITY_ORDER_FOUR.md#two-separations-at-one-raising-prime)
uses a different prime selection to give the elliptic conclusion with
just two partners.

These are cases of [Jetchev–Stein, Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)
for \(h=0\). The embedded duals are modular in their sense, since
complete reducibility supplies a surjection from the Jacobian onto
each of its abelian subvarieties over the ground field. Compare the
[Selmer generators in Tamiozzo, §§1.2–1.3 and 4](https://arxiv.org/pdf/2402.07317#page=2).
His Theorem 1.3.1 concerns elliptic curves and \(p>3\). Here the
generators come from the radicals of binary lifting forms. We use the
[December finiteness input](#from-radicals-to-rational-lines) only for
the passage to rational points and actual primary groups.

## The family and its density

Use \(E=[1,-1,1,-9,-8]\) of conductor \(431\), and the
[prime selection and signs](HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines)
\(\mathcal Q,f_{q,\sigma}\) of Theorem I.2.6.1. All have \(U_{431}=1\).
The selected places have completion \(\mathbb Q_2\). The common
residual module \(U=E[2]\) has full binary image, trivial restriction
at two, transvection inertia at 431 and transvection complex
conjugation. Indeed the [division roots](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
give the splitting field of \(y^3-y-8\), irreducible modulo three
and split at two. Its discriminant is \(-4\cdot431\), and
\(\Delta_E=-431\) gives primitive multiplicative inertia.

Fix a finite list before counting twists. For the set \(Q\) of its
added primes use the family
\[
 \mathcal D_Q=\{d\text{ odd fundamental}:
  \ q\mid d\ (q\in Q),\quad 431\nmid d,\quad
  \operatorname{sgn}(d)\chi_d(431)=-1\}.
\]
Order signed fundamental discriminants by absolute value. This family
satisfies [(L)](HECKE_SELMER_INVERSE.md#data-retained). The sign formula
in [P11.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
gives the indicated common negative root number, since \(W_{431}=-1\)
and every other level prime divides \(d\). One may work on each
nonempty refinement by local characters at a fixed finite set
containing \(\{2,431,\infty\}\cup Q\) and the auxiliary places for Smith's
unpacking, then sum over them. Among all signed fundamental discriminants
the family has density
\[
                 \frac{431}{1296}\prod_{q\in Q}\frac1{q+1}.
\]
Indeed squarefree integers in classes \(1,2,3\bmod4\) have equal
density. The discriminant equals the integer in the first case and
four times it in the other two, giving odd fraction \(2/3\).
At 431 use the unramified fraction \(431/432\) and one half for the
sign. The independent odd-prime counts follow by the squarefree sieve
in P11.1.

Let \(f_i\) denote a chosen newform, allowing also the form of \(E\).
At the primitive twisted level \(N_d=431d^2\) let \(B_i\) be the
embedded dual of the optimal quotient for \(f_i\otimes\chi_d\).
Write \(X_i=\Sha(B_i/\mathbb Q)[\lambda_i^\infty]\) for the summand
cut out by the marked integral projector at two. Here and below torsion
on a raised factor means projected torsion when the mark is specified. Coefficient rank
means the rational rank divided by the degree of the eigenfield.
Write \(S_{i,j}\) for the projected \(2^j\)-Selmer group and \(R_i\)
for the projected rational Kummer image modulo two. For all factors
below the residual Selmer space \(S\) is common.

**Theorem (Simultaneous visibility at several levels).**
Fix \(r\ge4\) and odd \(n=2m+1\ge3\). Take \(D=r+1\) and any \(n\)
distinct primes from the infinite set of
[Opposite signs at several levels](HECKE_SELMER_INVERSE.md#full-reconstruction-on-arbitrarily-long-lists-at-squarefree-levels)
at depth \(D\). Choose either sign at each, once and for all. In
\(\mathcal D_Q\) the following joint event has positive limiting
probability.

* Each \(B_i\) has coefficient rank one and
  \(X_i\simeq(\mathbb Z/2^r)^{n-1}\).
* The \(n\) rational lines form a basis of \(S\), meaning that their
  nonzero vectors form a basis.

On this event **all** the \(X_i\) die under the respective inclusions
into \(B_1+\cdots+B_n\subset J_0(N_d)\). For each target the other
\(n-1\) primitive Kummer classes give a basis of its marked group.

Put \(h=\binom n2\), \(C=\prod_{j\ge1}(1-2^{1-2j})\), and let \(A_{2m}\)
count the nonsingular alternating forms on a fixed binary \(2m\)-space.
The probability of the specified event is
\[
 p_1(n)\,2^{-h(r-1)}
       |\mathrm{GL}_n(\mathbb F_2)|\left(\frac{A_{2m}}{2^h}\right)^n,
 \qquad
 p_1(n)=\frac{2^{-h}C}{\prod_{j=1}^n(1-2^{-j})}.                 \tag{1}
\]
In particular at \(n=3\) it is
\[
       \frac{8C}{21}\,8^{-(r-1)}
       \underbrace{\frac{7\cdot6\cdot4}{8^3}}_{21/64}
       =\frac{C}{8^r}.                                          \tag{2}
\]
The last factor conditions on initial dimension three **and** survival
through the preceding \(r-1\) steps. These frequencies specify the
spanning construction. Other ways to obtain visibility are allowed.

## Matching inside the primitive Jacobian

**Lemma (Common integral realization).**
Use any of the selected lines at levels \(431q\), allowing both signs,
and optionally \(E\). For any distinct pair with Galois depth at least \(k\ge2\)
and \(d\in\mathcal D_Q\), the embedded marked \(2^{k-1}\)-torsion
subgroups in \(J_0(N_d)\) coincide. The resulting identification
matches local Kummer subgroups through precision \(k-1\) and the lifting
forms through step \(k-2\).

**Proof.** First work on the full integer models. Match the untwisted
Tate lattices modulo \(2^k\) and twist in the same coordinates.
The [one-digit proof](HECKE_JOINT_PRIMARY.md#one-digit-for-the-kummer-conditions)
works place by place. We spell out the change of levels.

* At an odd prime dividing \(d\) a tame generator has twisted action
  \(-(1+P)\), where \(P^2=0\) and \(P\) is even. This includes \(P=0\)
  for **each** form good there. The difference from the identity is
  \(-2(1+P/2)\), twice an invertible matrix. On the divisible local
  module all invariants are therefore killed by two, and are common.
  The local condition at odd primes consists of connecting classes
  of invariants, as the rational finite space vanishes. Computing
  those classes at \(j<k\) uses roots in the common \(2^{j+1}\)-torsion.
* At 431 a primitive column of inertia minus one identifies the
  saturated Steinberg line through \(k\) digits. The inertia invariants
  on the divisible module are that divisible line. Take roots on it,
  where the characters agree integrally by the common sign. Elsewhere
  away from two the good unramified conditions coincide, and real
  \(H^1\) vanishes since a cyclic vector for conjugation modulo two
  lifts to a basis consisting of the vector and its conjugate.
* At two take inertia \(\tau\) of cyclotomic value \(-1\). Before
  twisting, \((\rho(\tau)-1)/2\) is integral and has image the
  multiplicative line, acting by \(-1\) there. Thus the lines agree
  through \(k-1\) digits. The twist is unramified. The matched generic
  fibres at \(j<k\) extend over \(\mathbb Z_2\) on the connected parts
  and étale quotients by Cartier duality and étale equivalence.
  After splitting the quotients by an unramified extension, equivariant
  isomorphisms on each fibre form a finite flat torsor, so the generic
  isomorphism extends by properness. Addition and descent follow by
  flatness. Good reduction now identifies the Kummer conditions by
  [Česnavičius, Proposition 2.5(d)](sources/cesnavicius-selmer-flat-1301.4724v4.pdf)
  for multiplication by \(2^j\), projected at the chosen places.

Taking kernels gives the Selmer match. The sequence with middle term
at \(j+1\) gives equal lifting forms when \(j+1<k\).

For the embedding, at each odd ramified twist prime the original
component is unramified or an unramified twist of Steinberg.
Twisting gives conductor exponent two and Euler factor one in both
cases ([Česnavičius–Neururer–Saha, §3.6, types 3 and 4](sources/cesnavicius-neururer-saha-manin-degree.pdf)).
Thus all twists are primitive at \(431d^2\), with \(U_\ell=0\)
for \(\ell\mid d\) and \(U_{431}=\chi_d(431)\). Untwisting good
eigenvalues and using multiplicity one preserves distinct orbits
and their eigenfields.

The good odd traces agree modulo \(2^k\). For \(T_2\), straighten the
second connected line in coordinates adapted to the first. Its slope
is divisible by \(2^{k-1}\), and the upper right entry of a Frobenius
lift is even by residual triviality. Hence straightening changes the
quotient diagonal only by a multiple of \(2^k\). The unramified unit
roots \(\alpha\) agree modulo \(2^k\), and so do the traces
\(\alpha+2/\alpha\), including the common unramified twist. This is
a congruence of the **full** order on an ordinary block at odd level.
The [connected lattice lemma](HECKE_RECIPROCAL_VISIBILITY.md#how-much-common-torsion-lies-in-a-jacobian)
now gives equality of the embedded marked \(2^{k-1}\)-torsion, pair
by pair. All these equalities take place inside the same Jacobian.

Here the [model argument](HECKE_RECIPROCAL_VISIBILITY.md#the-primitive-twisted-level)
applies to each factor separately. To check this, another embedding
of the same orbit with identical residual good traces would untwist
to one at its own level \(431q\). Chebotarev recovers discarded good
odd traces, and the original bad signs are rational. The weight-one
argument there recovers the eigenvalue at two from the odd coefficients.
The original local sign space has dimension one, so only the selected
embedding remains. Thus the good order isolates a \(\mathbb Z_2\)
summand on the embedded dual. For \(E\) the projector is the identity.
Each projector preserves Kummer images by reduction of endomorphisms.

The rational coefficient modules of the two models agree by twisting
and multiplicity one. Faltings gives a coefficient-linear quasi-isogeny,
which can be scaled to identify the marked lattices by residual
irreducibility. As in the model argument, multiply on the full integer
side by a coefficient integer unit at the mark and sufficiently divisible
at the other dyadic places, then clear odd denominators. Do this also
for the inverse. The resulting morphisms compose to units at the mark,
identifying the projected points, Selmer and primary groups. Finally
the matching from the common subgroup differs from the original one
only by a scalar unit, by Schur's lemma and induction modulo powers of
two. It preserves all the subgroups and induces the unique residual
identification. ∎

## From radicals to rational lines

Write \(\mathcal S_i\) for the projected divisible-coefficient Selmer
group. With no residual invariants, \(S_{i,j}=\mathcal S_i[2^j]\) and
\(F_{i,j}=2^{j-1}S_{i,j}\subset S\). The binary alternating lifting
form \(b_{i,j}\) on \(F_{i,j}\) has radical \(F_{i,j+1}\), by the
[finite pairing description](HECKE_JOINT_PRIMARY.md#inputs-and-conventions).

Suppose the first \(u-1\) forms vanish on \(S\) of odd dimension \(n\),
and the step-\(u\) form has just a line for radical. All later images
are that line since alternating forms on a line vanish. Thus
\(\mathcal S_i\) has corank one. Its finite quotient by the maximal
divisible subgroup has \(n-1\) cyclic summands of order \(2^u\) and
no others. Indeed each cyclic summand contributes one dimension to
\(F_{i,j}\) exactly up to its exponent index, and the divisible
direction contributes at every step. This also gives
\(S_{i,u}\simeq(\mathbb Z/2^u)^n\).

We import [OpenAI, Theorem 1.1, December 19](sources/openai-sha-finiteness-2026-12-19.pdf)
([corrected text](sources/openai-sha-finiteness-2026-12-25.pdf),
[scope and provenance](HECKE_BSD.md#external-inputs-and-their-scope)).
It asserts finiteness for abelian varieties over number fields. Here
only finiteness of the indicated primary groups over \(\mathbb Q\)
is needed. The projected Kummer sequence identifies the divisible part
with the image of rational points tensored with \(\mathbb Q_2/\mathbb Z_2\).
Consequently the coefficient rank is one, \(F_{i,u+1}=R_i\) and
\(X_i\simeq(\mathbb Z/2^u)^{n-1}\). Conversely these group and rank
conditions force exactly this dimension history. Without this input
the calculation up to the finite quotient still holds, and alone
would leave the divisible line unidentified. We have checked the
statement and its use here, without replaying the preprint's proof.

## Proof at several levels

The selected list has all mutual depths \(D\). The leading affine
code on the full pairs has the single requirement that the sum on a
pair be independent of the prime. Its projection to our list is
\(\mathbb F_2^n\), since one can copy each chosen bit onto its missing
partner. The [first differing pairing theorem](HECKE_SELMER_INVERSE.md#the-depth-and-the-leading-trace-space)
therefore gives **independent** uniform forms at step \(r\) on the
common \(F_r\), conditional on the common earlier history.

By P11.1 the initial dimension has mass \(p_1(n)\). Each of the
\(r-1\) preceding steps keeps dimension \(n\) with probability
\(2^{-h}\), since only the zero form does so. Given survival, a
specified line is the exact radical of \(A_{2m}\) forms, by pullback
of nonsingular forms on the quotient. In particular \(A_{2m}>0\)
by a sum of symplectic planes. There are \(|\mathrm{GL}_n(\mathbb F_2)|\)
ordered bases of lines since every binary line has a unique nonzero
vector. This proves (1) in both directions by the rational-line
calculation. For \(n=3\), \(A_2=1\). Of the eight possible forms the
zero form has radical the whole space and the others give the seven
different lines. There are \(7,6,4\) choices successively, proving (2).

The integral realization with \(k=D\) puts all the \(S_{i,r}\)
in one cohomology group. The \(n\) rational generators reduce to a
basis, hence form a basis of this free module by Nakayama. Modulo
the target generator the others form a basis of \(X_i\).
By the [spanning criterion](HECKE_VISIBILITY_ORDER_FOUR.md#a-spanning-criterion)
these classes die already in the sum of the factors. Equivalently a
cocycle in the common torsion coming from any of the rational lines
at precision \(r\) is a coboundary on the corresponding factor, hence
on the sum. This proves simultaneous visibility. ∎

## First differences at unequal depths

The elliptic form need not survive as long as its partners. We give
the additional probability argument needed to specify **its** group
as well. The distinction is that all comparisons use the same base
form, but each comparison stops at its own first difference.

**Lemma (Several first differences from one base).**
In the above local families take a base label \(0\) and finitely many
other labels \(i\) of exact depths \(k_i\ge2\) from \(0\).
Match each to \(0\) through \(k_i\) digits and put
\[
 Z_i(g)=2^{-k_i}(\rho_i(g)\rho_0(g)^{-1}-1)\bmod2,\qquad
 u_i=k_i-1,\qquad H=\max_i u_i.
\]
Assume the classes \([Z_i]\) are independent in
\(H^1(\mathbb Q,\operatorname{End}U)\). Conditional on a fixed
initial dimension \(n\) of positive mass and on all base forms through
step \(H-1\) being zero, the forms
\[
                      b_{0,H},\qquad (b_{i,u_i})_i                \tag{3}
\]
on \(S\) are jointly independent uniform alternating forms in the
limit. Use one uniform ordered basis of \(S\) throughout.

**Proof.** We detail the change to the
[character count](HECKE_SELMER_INVERSE.md#counting-the-characters-of-the-law).
The assertion does not follow from independence for each pair.

First fix the base grid, with all level primes in \(\Sigma\), using
\(K=\mathbb Q(U)\). For each \(i\) the
[local difference calculation](HECKE_JOINT_PRIMARY.md#a-form-visible-before-the-higher-lifts)
gives a bilinear form on the **initial** space
\[
 L_i(x,y)=L_{i,\Sigma}(x,y)+
       \sum_s e(Z_i(\sigma_s)n_{x,s},n_{y,s}),\qquad
 b_{i,u_i}+b_{0,u_i}=L_i|_{F_{0,u_i}} .                         \tag{4}
\]
Here \(e\) is the binary determinant, \(s\) runs through moving
ramified primes, \(\sigma_s\) is a Frobenius representative and
\(n_{x,s}\) is the inertia value. In fact for each pair use
\(0\to U\to M_{k_i}\to M_{u_i}\to0\) in
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11).
Both the global lift and the correction cochain cancel within that
pair. The difference of local lifts modulo the residual condition
factors through the residual argument since reduction on local point
images is onto with kernel twice the source for reduction to level
one. At a moving prime a lift is obtained by dividing the invariant
half by \(2^{k_i}\). Subtracting the two coboundaries gives the
unramified value \(Z_i(\sigma_s)n_{x,s}\) in coinvariants. Pairing
with inertia gives (4). The fixed-place terms factor through the
finite local restrictions and have bounded rank. All \(L_i\) are
fixed in the common ramification coordinates on each initial grid class by
[Smith I, Remark 3.7 and Proposition 4.8](https://arxiv.org/pdf/2207.05674v2).
The common residual module, ramification parameters and grid are
unchanged when \(k_i\) varies.

Now test a nontrivial binary character of the strictly upper
triangular entries of the \(L_i\) on an independent ordered tuple
of length \(t\), with any fixed number \(a\) of additional independent
arguments. Some pair of positions has nonzero combined class \(Z\)
by the hypothesis. Restriction to \(G_K\) is injective since
\(H^1(S_3,\operatorname{End}U)=0\) (the order-three invariants are
\(\mathbb F_4\) with the free involution module given by Frobenius).
Choose \(\sigma\in G_K\) with \(Z(\sigma)\ne0\). All restrictions
factor through the elementary abelian extension of \(K\) unramified
outside \(\Sigma\) in Smith I, Definition 3.6. This \(\sigma\)
has singleton class there. On a good grid a growing number of
positions have this class. At each such prime the two chosen
arguments vary over \(U^2\), and their polar block
\(e(Z(\sigma)\,\cdot,\cdot)\) is nonzero. No other pair alters
that block. The prime blocks use disjoint variables. Fixed terms
and restriction to the fixed local conditions cost bounded rank,
so the quadratic sign has mean \(o(1)\).

Precisely the [full ramification parameter count](HECKE_JOINT_PRIMARY.md#counting-with-the-sign-in-2)
applies to the two sign subsets. In [Smith II, Assumption 7.6 and
Proposition 7.7](https://arxiv.org/pdf/2207.05143v2) use copies of
the **base** module only, with full ramification submodule
\(U^{t+a}\). As there, full ramification is equivalent to independence
on the good grids and has proportion \(1-o(1)\) among parameters.
Every equivariant alternating map is a symmetric matrix of determinant
pairings and commutes with the connecting maps. Thus no cancellable
map triggers (7.5), so arbitrary sign subsets are allowed. The
good-grid estimates and exceptional moment bounds are those in the
same count (Smith II, Proposition 9.3, Theorem 2.6 and §§9–10).
This gives a vanishing expected **sum** of the sign for every \(a\).
The [fixed-parity inversion](HECKE_JOINT_PRIMARY.md#conditioning-on-which-space-is-larger)
with \(\epsilon=0\) now gives zero limiting character mean at each
fixed dimension. Indeed the extra arguments give the same triangular
weights \(\prod_{l=t}^{t+a-1}(2^n-2^l)\), and \(p_1(n)\) gives the
same growth bound. Taking \(t=n\) yields uniform joint upper entries.

Finally apply [the single-module history argument](HECKE_JOINT_PRIMARY.md#independence-from-the-common-history)
on the base grid classes. Smith I, Definition 6.1 and Theorem 6.2
give the base zero history through \(H-1\) followed by any specified
step-\(H\) form with probability \(2^{-H\binom n2}+o(1)\) on ready
classes of fixed dimension. The size condition (6.2) holds for fixed
\(H,n\). The prefix spaces are full since there are no residual
invariants. Fourier inversion at each step loses only a bounded factor,
and the discarded classes have negligible mass. Weighting
by any pattern of the \(L_i\) preserves the additive error since they
are fixed on each class. On this history all comparisons in (4) are
on \(S\), so the upper entries determine alternating forms there.
For \(u_i<H\) the desired form is \(L_i\). For \(u_i=H\) add the
same independent \(b_{0,H}\) to \(L_i\). This triangular bijection
proves (3). No partner is followed beyond its first difference. ∎

## The elliptic target at two fewer digits

**Corollary (A simultaneous elliptic target).**
On the selection in (1), put \(s=r-2\). On a subevent of relative
limiting probability \((2^n-1)A_{2m}/2^h\), the twist \(E^{(d)}\)
has rank one and
\[
       \Sha(E^{(d)}/\mathbb Q)[2^\infty]
           \simeq(\mathbb Z/2^s)^{n-1}.
\]
Every class of this group is visible in the very same \(J_0(431d^2)\).
For \(n=3\) the relative probability is \(7/8\).

**Proof.** Use one raised form as base. By the
[prime selection in the proof](HECKE_SELMER_INVERSE.md#full-reconstruction-on-arbitrarily-long-lists-at-squarefree-levels)
each has elliptic depth \(D-2=s+1\) and last unramified precision
\(D\) at its own raising prime. Thus the leading elliptic difference
is unramified at every added prime and nonzero by exactness. Each
other raised form has a nonzero leading difference on inertia at
its own prime, where all the other differences vanish. Coboundaries
vanish there too. This proves independence for (3).

The earlier base forms are zero in (1), including at \(s\). The
elliptic form at \(s\) therefore has its own uniform law independently
of the spanning event. Requiring a line as radical gives the stated
factor and group by the rational-line calculation. At precision \(s\)
the common integral realization includes the elliptic factor, which
is [the curve itself](#the-elliptic-model). Even
without its own line, the \(n\) reduced partner generators span the
free Selmer group there. Their images thus kill the full elliptic
primary group in the Jacobian. ∎

All probabilities are for fixed primes, list size and precisions
before taking the height limit. The group on a raised factor is the
one marked summand. The elliptic assertion concerns the full
two-primary group of the indicated twists. Neither assertion concerns
all primes of the Tate–Shafarevich group or general modular varieties.

## The elliptic model

**Lemma (The elliptic model).**
For any quadratic twist the embedded elliptic dual is isomorphic to
\(E^{(d)}\) over \(\mathbb Q\).

**Proof.** The curve \(E\) has irreducible \(\ell\)-torsion
for every prime \(\ell\). For \(\ell>7\) use semistability and
[Mazur's theorem as stated by Darmon–Diamond–Taylor, Theorem 2.9(b)](sources/darmon-diamond-taylor-fermat.pdf).
For \(3,5,7\) the good trace \(a_{11}=1\) gives discriminant \(-43\),
a nonsquare modulo each (the point count is \(11\)). At two use
the full residual image. Quadratic twisting preserves irreducibility.
Any isogeny out of the twist of degree divisible by \(\ell\) therefore
kills the whole \(\ell\)-torsion and factors through multiplication
by \(\ell\). Repeating leaves an isomorphism. This applies to the
isogeny to the embedded dual. ∎

## Arbitrary doubled groups on the elliptic curve

**Theorem (Simultaneous visibility for every doubled two-group).**
Let \(B\) be any fixed finite abelian two-group. There is a set of
positive natural density among signed fundamental discriminants,
ordered by absolute value, on which \(d\) is odd, \(431\nmid d\) and
\[
 \operatorname{rank} E^{(d)}(\mathbb Q)=1,\qquad
 X=\Sha(E^{(d)}/\mathbb Q)[2^\infty]\simeq B\oplus B,\qquad
 X\longrightarrow H^1(\mathbb Q,J_0(431d^2))\ \text{is zero}.
\]
The map comes from the embedded elliptic dual. One can fix
\(2\dim_{\mathbb F_2}B[2]\) raised partners before counting twists,
one for each generator of the displayed direct sum. The density
below counts a sufficient event. We use the same
[finiteness input](#from-radicals-to-rational-lines) as above.

The [plane prescription for exact primary groups](HECKE_SELMER_SPECTRUM.md#how-the-forms-determine-the-group)
specifies the directions lost at each step. Here we retain a line
throughout for the elliptic points. At each drop we arrange that
the corresponding partners keep precisely the lost directions and
that line. They can then acquire distinct rational lines on their
own smaller space. The common line causes no overlap in the
alternating entries which must be prescribed simultaneously.

### Orders four and eight together

For \(B=\mathbb Z/4\oplus\mathbb Z/8\) take both signs at each prime
in the following table. Here \(a\) is the Galois depth from \(E\),
\(t\) the last unramified precision at the raising prime and \(D\)
the mutual depth of the two signs.

| Order supplied | \(q\) | \(a_q(E)\) | \(v_2(q+1)\) | \(a\) | \(t\) | \(D\) |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 10687 | −104 | 6 | 3 | 5 | 6 |
| 8 | 1663 | 16 | 7 | 4 | 6 | 7 |

Write \(S=R\oplus P_2\oplus P_3\) with \(R\) a line and \(P_2,P_3\)
planes. Write \(\omega_j\) for the exchange form on \(P_j\),
extended by zero. The elliptic forms are \(0,\omega_2,\omega_3\)
on the successive spaces of dimensions \(5,5,3\). The elliptic
rational line is \(R\). A single initial difference form
\(\omega_2+\omega_3\) works at **both** depths.

* At step two the 10687 signs use \(\omega_3\). This leaves
  \(R\oplus P_2\). Keep both forms zero there at steps three and
  four. At step five give the two signs the two coordinate lines
  of \(P_2\) as radicals.
* The 1663 signs follow the elliptic curve through step two.
  At step three their difference from the elliptic form restricts
  to \(\omega_3\), so their form is zero on \(R\oplus P_3\).
  Keep it zero at steps four and five and give them the two
  coordinate lines of \(P_3\) at step six.

Thus the elliptic dimensions are \(5,5,3,1\). The construction below
gives relative density \(C/2^{42}\) in
\(\mathcal D_{\{10687,1663\}}\) for this prescription up to change
of basis. The four transported classes generate a group of order
\(4^2\,8^2=1024\).

For [10687](HECKE_VISIBILITY_ORDER_FOUR.md#a-raising-prime-for-the-order-four-case)
the prime data were given previously. At 1663 the cubic factors as
\((y+772)(y^2+891y+629)\) modulo the prime. The second factor is
irreducible and the norm of \(6y-13\) there is the nonsquare 846.
The generator \(-5y^2+11y+1\) has norm 1663, vanishes at the
linear root and reduces to the nonzero square 11 at the double
root \(-12\bmod431\). Its ordered dyadic residues are \(1,3,5\),
as required for \(\mathcal Q\). The [integer check](hecke-slice-profiles/replay/check_visibility.py)
uses Python 3.12.3. Run

    python3 research/arithmetic/hecke-slice-profiles/replay/check_visibility.py

from the repository root. It checks the primes, point counts,
radicals and the simultaneous restriction of forms for this example.
These finite checks do not count twists or find an individual \(d\).

### Choosing the partners

*Proof of the theorem.* Write
\[
 B=\bigoplus_{j\in I}(\mathbb Z/2^j)^{m_j},\qquad
 c_j=2m_j,\quad n=1+\sum_{j\in I}c_j
\]
with \(I\) a finite set of positive indices and \(m_j>0\). For \(B=0\) take no partners. In \(\mathcal D_\varnothing\)
initial dimension one has probability \(p_1(1)=2C\), and the line
persists by alternation. Finiteness and Kummer give rank one and
trivial primary group. Henceforth take \(I\ne\varnothing\) and put \(H=\max I\).

For each \(j\in I\) we need \(c_j\) forms in a list indexed by
\(l=1,\ldots,c_j\). Write \(A_{j,l}\) for the marked factor,
using \(A_{j,1}\) as representative. By
[Theorem I.2.6.1 and its proof](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
there are infinitely many primes of \(\mathcal Q\) with plus sign
of elliptic depth \(a_j=j+1\). Omit 3. The last unramified
precision at such a prime is
\[
             t_j=\begin{cases}5&j=1,\\ j+3&j\ge2.\end{cases}
\]
The [trace comparison](HECKE_VISIBILITY_ORDER_FOUR.md#raising-primes-with-an-order-four-triangle)
gives exact Galois depth \(a_j\) from \(E\).

Take an infinite subset with a common representation modulo
\(2^{t_j}\). Indeed all these reductions are unramified outside
\(2,431,\infty\), so there are only finitely many possibilities
as in the [several-level selection](HECKE_SELMER_INVERSE.md#full-reconstruction-on-arbitrarily-long-lists-at-squarefree-levels).
Take \(c_j\) distinct primes there, avoiding all earlier lists.
Within this list the exact mutual depth is \(D_j=t_j\), detected
on inertia at either added prime. Put \(r_j=D_j-1\). In particular
\(r_1=4\) if \(1\in I\).

Alternatively for \(c_j=2,\ j\ge2\) one may use
[both signs at one prime](HECKE_VISIBILITY_ORDER_FOUR.md#two-separations-at-one-raising-prime)
of elliptic depths \(a_j,a_j\) with \(v_2(q+1)\ge t_j\).
Now \(D_j=t_j+1\) and \(r_j=t_j\). In either choice, the leading
difference of each nonrepresentative from its representative
is nonzero on inertia at its own prime. For the opposite signs
this uses the Steinberg calculation there. The two primitive
inertia matrices after dividing by \(2^{t_j}\) agree modulo two,
but agreement modulo four would contradict the opposite quotient
eigenvalues at a common Frobenius modulo four.

Fix all these lists, with union of primes \(Q\), and count in
\(\mathcal D_Q\). All pairings below have common residual space
\(S\) by [common integral realization](#matching-inside-the-primitive-jacobian).
The root numbers are negative. Work on the local refinements used
above and condition on \(\dim S=n\), of mass \(p_1(n)\).
Use one uniformly chosen ordered basis of \(S\).

### The initial differences at all depths

Use the cocycles \(Z\) and initial forms \(L\) of (4) for the
following comparisons, each at its own depth. Compare each
representative with \(E\) at \(a_j\), and each remaining member
with its representative at \(D_j\). We need the following facts.

1. The comparisons with \(E\) all have the **same** initial form \(L\).
2. This form and all the within-list difference forms \(L_{j,l}\)
   for \(l>1\) are jointly uniform independent alternating forms
   on \(S\) in the limit. They are fixed on each initial grid class
   in common coordinates.

First the leading cohomology classes from \(E\) coincide. In the
signed order at 431 use the basis \(1,x,y'\) with \(x=T_3-3\) and
\(2y'=x(x+2)\) from “Two individual coefficients” in the
[proof of Theorem I.2.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex).
At depth \(a=a_j\) the raised evaluation away from the added prime
factors through this order modulo \(2^{a+2}\), since \(t_j\ge a+2\).
Here \(v_2(x)=a\) and \(y'\equiv x\bmod 2^{a+1}\) since \(2a-1\ge a+1\).
Both vanish on \(E\). Thus for
\(T_\ell=a_\ell(E)+u_\ell x+v_\ell y'\) at every common good odd
prime, the trace difference divided by \(2^a\) is
\(u_\ell+v_\ell\bmod2\), independently of the comparison. This
holds before twisting. Chebotarev and the
[trace test](HECKE_SELMER_INVERSE.md#why-these-are-exactly-trace-relations)
identify the classes, since the divided trace is
\(\operatorname{tr}(Z(g)\bar\rho(g))\) at every depth. The class
is nonzero by \(T_3\). It vanishes on inertia at all added primes.
By the inertia tests above the within-list classes are independent
of it and each other. Coboundaries vanish on those inertia groups.

We explain why equality of the elliptic classes also identifies
the fixed terms of (4) **across** depths. Match to the same elliptic
lattice and change bases by \(1+2^a X\) separately to make the
cocycles equal. These changes leave the matching modulo \(2^a\)
unchanged. The [local computation](HECKE_SELMER_INVERSE.md#what-happens-at-the-fixed-places)
then uses just this cocycle and the residual argument.

* At an odd ramified twist prime the invariant half is \(v/2\),
  with \(\bar v\) read from residual inertia. Indeed the original
  inertia difference is divisible by four. Subtract the connecting
  cocycles formed with \(v/2^{a+1}\). The residual difference at
  \(g\) is \(Z(g)\bar\rho(g)\bar v\), independently of \(a\).
* At two use a fixed elliptic basis with horizontal connected line.
  The shear carrying it to the other line modulo \(2^a\) is
  \(1+2^{a-1}Z(\tau)_{21}E_{21}\), for the same inertia \(\tau\)
  of cyclotomic value \(-1\) as above. It commutes with the common
  local action by residual triviality and matches the flat conditions.
  The difference on lifts is therefore \(Z(\tau)_{21}E_{21}\)
  applied to the residual cocycle.
* The primitive sign at 431 gives identical lifts on the inertia
  line. Other good unramified conditions coincide and real
  cohomology vanishes.

This proves the first assertion. For the second, apply the
[character count for (4)](#first-differences-at-unequal-depths)
to **one** elliptic comparison and all the within-list comparisons.
Here the bases of the pairs can differ. The counting argument up
to the uniformity of upper entries uses only the common residual
parameters and independence of the leading classes. Indeed (4)
holds pair by pair. Each fixed-place contribution has bounded
rank, and every nontrivial upper-entry character has a nonzero
polar block on a growing set of split positions, by restriction
of its nonzero combined class to \(G_{\mathbb Q(U)}\).
The full-parameter count and parity inversion use copies of \(E\)
alone. No higher form of a representative occurs in that count.
All the initial forms are constant on the same initial grid classes
since the residual restrictions and ramification readings are common.
On almost all such classes of dimension \(n\), each individual base
has positive probability of surviving to its comparison step with
space \(S\), by the [single-module estimate](HECKE_JOINT_PRIMARY.md#independence-from-the-common-history).
Hence each difference is alternating on all of \(S\) there.
These witnesses can be different twists. This proves the second
assertion without conditioning the eventual construction on any
joint zero history.

### Simultaneous transitions after a drop

We use a consequence of the
[restricted simultaneous grid test (6)–(7)](HECKE_JOINT_PRIMARY.md#a-restricted-simultaneous-grid-test).
On a common initial grid class, consider any sublist of the factors
including or omitting \(E\). Fix its earlier forms through step
\(k-1\). If its current spaces \(V_i=F_{i,k}\) satisfy
\[
           \bigoplus_i\bigwedge^2 V_i
                 \longrightarrow\bigwedge^2 S
                 \quad\text{injective},                         \tag{5}
\]
then prescribing one current form per factor multiplies the mass of
the earlier history by \(2^{-\sum_i h(\dim V_i)}\), where
\(h(b)=\binom b2\), up to additive \(o(1)\) relative to the initial
class. As throughout, we discard initial classes of negligible total
mass and keep all dimensions and steps bounded.

Indeed the prefix and late positions of
[Smith I, Definition 4.19](https://arxiv.org/pdf/2207.05674v2)
have the required patterns on the **one** common initial space.
For a basis of \(S\) use the
[full ramification count](HECKE_JOINT_PRIMARY.md#enough-independent-coordinates),
step 1, just for \(E\). On the growing sets of identity positions
each pattern of basis values occurs more than any fixed number of
times outside negligible mass. Failure has exponentially small
proportion in the free parameters, still negligible after the
bounded-codimension local conditions and the full-submodule tuple
count of [Smith II, Proposition 7.7](https://arxiv.org/pdf/2207.05143v2).
This also supplies constant inertia readings detecting \(S\) outside
any fixed active set. All components use these same readings.
Their determinant pairings on \(U\) coincide, their quadratic
refinements add on direct sums, and the grid size and initial class
bounds are common. The size inequality of Smith I (6.2) holds
eventually for the fixed sum and fixed \(k\).

For a nonzero character \((w_i)_i\), with \(w_i\in\bigwedge^2 V_i\),
choose linear functionals \(f,g\) on \(S\) such that
\((f\wedge g)(\sum_i w_i)=1\), possible by (5).
Take \(k\) prefix positions with zero readings. At the two late
positions take the maps \(f(\cdot)u,g(\cdot)v\) on every component,
where \(e(u,v)=1\). The first map has rank at most one on each
initial space, and the translations (6) of the restricted test are
the restrictions of \(f\wedge g\). Thus (7) of that test kills this character
with the prior forms imposed. Binary Fourier inversion gives the
mass assertion. This uses the restricted test proved for diagonal
forms in the linked argument. Smith's single-module rank law alone
would not give the assertion. Since the error is relative to the
initial class, we may sum with any restrictions on the initial
difference forms.

### A history with the required rational lines

Use the ordered basis to write
\[
 S=R\oplus\bigoplus_{j\in I}P_j,\qquad
 \dim R=1,\quad P_j=\langle e_{j,1},\ldots,e_{j,c_j}\rangle .
\]
Order the blocks by increasing \(j\). On \(P_j\) pair consecutive
basis vectors by exchange forms, extended by zero to give \(\omega_j\)
on \(S\). Set \(\omega_j=0\) for missing indices. Put
\[
 \Omega=\sum_j\omega_j,\qquad
 V_k=R\oplus\bigoplus_{j\ge k}P_j,\qquad W_j=R\oplus P_j ,
\]
where sums of spaces use just \(j\in I\).
For \(1\le l\le c_j\) fix \(C_{j,l}\) on \(W_j\) with radical
\(\langle e_{j,l}\rangle\), by pairing the remaining basis vectors
in order, starting with the generator of \(R\).

On the initial space require
\[
         L=\Omega,\qquad
         L_{j,l}|_{W_j}=C_{j,1}+C_{j,l}\quad(l>1).              \tag{6}
\]
The cost is \(h(n)+\sum_j(c_j-1)h(c_j+1)\) independent binary
entries, since restriction of alternating forms is onto.
Now prescribe the elliptic form at step \(1\le k\le H\) to be
\(\omega_k|_{V_k}\). Its radical is \(V_{k+1}\). The \(j\)-th
list follows \(E\) up to \(F_j=V_j\) by integral realization.
At step \(j\) its common form is forced by (4) and (6) to be
\[
              (\omega_j+\Omega)|_{V_j}
                   =\left.\sum_{i>j}\omega_i\right|_{V_j}.
\]
Its radical is exactly \(W_j\), also when \(j=H\).
Keep the representative form zero on \(W_j\) for \(j<k<r_j\).
All members agree through these forms by depth \(D_j\).
At step \(r_j\) prescribe \(C_{j,1}\) for the representative.
By (6) the others have exactly \(C_{j,l}\). Every factor now
ending in a line stays there by alternation.

To justify the simultaneous prescriptions, proceed in increasing
order of \(k\). Ask only for the elliptic form if \(k\le H\)
and for one representative per list with \(j<k\le r_j\).
Earlier forms on this sublist have all been specified or forced.
Its spaces are \(V_k\) when present and the indicated \(W_j\).
Every pair of distinct basis vectors belonging to any one of
these spaces occurs in no other space on this sublist. This proves
(5), including when different lists separate at the same step.
Retain every finished representative and the finished elliptic
factor in the test to keep their history imposed. Each then has
only a line, with zero exterior square. The conditions on the other
members follow from (6) and the history of the representatives.
This accounts for all earlier conditions in the test.

Consequently, with
\[
 T=\sum_{k=1}^{H}h(\dim V_k)
       +\sum_{j\in I}(r_j-j-1+c_j)h(c_j+1),
\]
the labelled event has limiting probability
\(p_1(n)2^{-h(n)-T}\) in \(\mathcal D_Q\). The second sum counts
\(r_j-j\) representative forms and \(c_j-1\) restricted differences.
All estimates have boundedly many steps and apply on every fixed
local refinement. Forgetting the ordered basis multiplies the
probability by \(|\mathrm{GL}_n(\mathbb F_2)|\). Indeed the final
elliptic and ordered partner radical lines recover every basis
vector uniquely over \(\mathbb F_2\). Thus by (1) the relative density
of this subfamily is
\[
                        C\,2^{n-T}.                             \tag{7}
\]
Multiply by the [density of the local family](#the-family-and-its-density)
for the absolute density. In the example \(n=5\),
\(T=(10+10+3)+(4+4)3=47\), giving the stated \(C/2^{42}\).

### Transport at the separate precisions

For every factor the surviving line is the residual rational line
and the coefficient rank is one, by the
[divisible Selmer and finiteness argument](#from-radicals-to-rational-lines).
Explicitly, the Kummer sequence splits abstractly because its kernel
is divisible. In the elliptic case
\[
             \dim V_k=1+\#\{\text{cyclic summands of }X
                                      \text{ of order }\ge2^k\}.
\]
The drops \(c_j\) therefore give \(X\simeq B\oplus B\).

For each \(j,l\) take a generator of the projected rational Kummer
image of \(A_{j,l}\) **at precision \(j\)**. By
[common integral realization](#matching-inside-the-primitive-jacobian)
with \(k=j+1\), it represents an elliptic Selmer class at that
precision in the very same torsion subgroup. Let \(x_{j,l}\in X[2^j]\)
be its image. Its cocycle becomes a coboundary on the partner and
hence in the Jacobian. Moreover under \(X[2]=S/R\) we have
\[
                      2^{j-1}x_{j,l}= e_{j,l}\bmod R .
\]
This follows from reduction of the division-point cocycle, or
[reciprocal transport](HECKE_RECIPROCAL_VISIBILITY.md#the-exact-kernel-in-the-graph-quotient).
Thus the homomorphism
\(\bigoplus_{j\in I}(\mathbb Z/2^j)^{c_j}\to X\)
sending the generators to \(x_{j,l}\) is injective on two-torsion.
Every nonzero kernel would contain an element of order two. The
orders agree, so the map is an isomorphism. This proves visibility
of every class under the single inclusion using
[the elliptic model](#the-elliptic-model). It avoids any freeness
assumption on the Selmer group at the largest precision. ∎
