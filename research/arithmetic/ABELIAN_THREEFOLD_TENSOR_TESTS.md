# Toric rank, modular forms and one additive prime for abelian threefolds

**Theorem (One small additive prime).**

There is an absolute \(B\)
such that, for every abelian threefold \(A/\mathbb Q\) with
\(\operatorname{MT}(A)=\operatorname{GSp}_6\) and semistable reduction
outside at most one prime \(q<127\), the image on \(A[p]\) is
\(\operatorname{GSp}_6(\mathbb F_p)\) for every \(p>B\).
There is no bound on the number, size or component groups of the
semistable bad primes. Wild reduction at the exceptional place is allowed.

This is a restricted case of
[Goel, Conjecture 8.1](https://hexagonmath.org/pdf/2612.04096v3#page=19).
We use the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
with its global uniformity inputs throughout. The new uniform cutoff is
ineffective. The free choice of an arbitrarily large additive prime remains
open. We give local tests that also work when the prime moves.

The proof uses **both** projections, for different purposes. The factor
of dimension two gives a weight-two modular form. The other projection
gives a separate projective representation of degree two. For a fixed
finite ramification set its odd case is excluded using *weight one*.
In its even case the entire projective field is totally real. The
unconditional discriminant bound is then much stronger. Local eigenvalues
and a Frobenius calculation remove the last cases below 127.

## Notation and normalization

Write \(V=A[p]=U\otimes W\) in the exceptional alternative over \(K\)
of degree at most \(d\), for \(p\) sufficiently large in terms of \(d\).
Use the tensor product pairing and normalization in the
[proof of the alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#the-finite-image-in-dimension-six).
The normalized map
\(\mathrm{GL}_2\times\mathrm{SO}_3\to\mathrm{GL}_6\) is injective
since the only scalar in \(\mathrm{SO}_3\) is 1. Thus both factors
are representations, denoted by \(u,\tau\), and
\[
  \det u=\bar\chi_p,\qquad
  \mathrm{PSL}_2(\mathbb F_p)\subseteq\tau(G_K)
       \subseteq\mathrm{SO}_3(\mathbb F_p)\simeq\mathrm{PGL}_2(\mathbb F_p).
\]
Here \(\bar\chi_p\) is cyclotomic. We use arithmetic Frobenius. The
alternating form on \(U\) has multiplier \(\det u\). Also \(U\)
remains absolutely irreducible on subgroups of any prescribed bounded
index, after increasing the cutoff, since \(V\) does. In particular
\(U\) cannot be a subquotient of \(V\). Over \(\mathbb Q\) the
cyclotomic multiplier is onto, so symplectic containment gives equality
with the full similitude group.

## The exact toric test

**Proposition (Ranks including the residual place).**

At a semistable
place \(v\), let \(t\) be the toric rank and \(\Phi\) the **geometric**
component group of the Néron model. Write its invariant factors with
ones inserted as \(d_1\mid\cdots\mid d_t\). Put
\[
 r_v(p)=t-\dim_{\mathbb F_p}\Phi[p]=\#\{i:p\nmid d_i\}.
\]
In the tensor case \(r_v(p)\in\{0,3\}\). The same test applies over a
local extension of semistability of bounded absolute ramification index
at \(p\), or any local extension of semistability away from \(p\).

Here are the exact exceptional sets for this test alone.

| \(t\) | Rank and consequence |
|---|---|
| 1 | Rank 1 unless \(p\mid d_1\), when it is zero. |
| 2 | Rank 2 for \(p\nmid d_2\), rank 1 for \(p\mid d_2,\ p\nmid d_1\), zero for \(p\mid d_1\). Both positive ranks exclude the tensor. |
| 3 | Rank 1 or 2 excludes the tensor, exactly when \(p\mid d_3,\ p\nmid d_1\). Zero and three both pass. |

Indeed the integral monodromy map from the period lattice to the
cocharacter lattice of the torus is injective of rank \(t\) with
cokernel \(\Phi\) over the geometric residue field
([Gunton, §2.2, (2.22) and proof of Proposition 2.27](https://arxiv.org/pdf/1812.07936v3#page=11)).
Thus the \(d_i\) are its Smith entries. In particular \(d_1\) is the
gcd of all entries for \(t>0\). For the matrix \(\operatorname{diag}(1,p)\)
the determinant vanishes modulo \(p\) but a transvection survives.
For \(\operatorname{diag}(p,p)\) inertia can be invisible modulo \(p\).
Both matrices occur locally from products of two split Tate curves of
the indicated valuation lengths with a good elliptic curve. They
illustrate the local calculation only. Counting rational components
can miss geometric \(p\)-torsion.

Away from \(p\), \(V^{I_v}=A(K_v^{\rm nr})[p]\). Reduction identifies
this with the \(p\)-torsion of the whole geometric special fibre by
smooth lifting and invertibility of multiplication by \(p\) on the
formal kernel. The connected semiabelian part is \(p\)-divisible on
geometric points with \(p\)-torsion dimension \(6-t\). Hence the
codimension of invariants is \(r_v(p)\). On the Tate module inertia
maps into the additive group of maps from the quotient by invariants
to invariants by the Grothendieck criterion used in the alternative.
Its image factors through the pro-\(p\) tame quotient. A generator
therefore gives an inertia difference of rank \(r_v(p)\) modulo \(p\),
and every nontrivial residual image gives the same rank. Since \(\tau\)
is trivial here the difference is \((u(g)-1)\otimes 1\).

At \(v\mid p\), let \(C\) be the maximal torsion 1-crystalline
submodule functor, equivalently the maximal subrepresentation admitting
a finite flat model. For semistable reduction,
[Gunton, Theorems 3.5 and 5.3, Lemma 5.7](https://arxiv.org/pdf/1812.07936v3#page=30)
identifies \(C(T_p A)\) with the Tate module of the Raynaud extension
of rank \(6-t\), and gives
\[
 C(V)/(C(T_p A)/p)=\Phi[p].
\]
Pass to a finite unramified extension killing \(\tau\) locally, possible
by the [local tensor proposition](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#the-local-calculation).
Neither \(t\) nor the geometric \(\Phi\) changes. There \(V=U^{\oplus3}\)
and \(C\) commutes with finite sums by the projections and inclusions.
Thus \(6-r_v(p)=3\dim C(U)\) there. This is a finite flat codimension
test at \(p\), with no unipotence assertion about \(I_p\).

In particular, at one or more ranks one or two the only primes left
by those places divide the gcd of their \(d_1\)'s. A family with that
gcd bounded has uniform full containment above the larger of that bound
and the threefold cutoff. Mere existence of rank two gives no bound on
the gcd by this argument.

## The modular factor over the rationals

**Proposition (Weight two and conductor).**

Suppose \(K=\mathbb Q\).
Write \(N=N(u)\) for the prime-to-\(p\) Artin conductor and \(N_A\)
for the conductor of the threefold. Then \(U\) comes from a weight-two
newform of trivial character and level \(Np^b\mid N_A\), \(0\le b\le2\).
At a semistable \(q\ne p\) one has \(v_q(N)=r_q(p)/3\).
At a semistable \(p\) the choices are exactly as follows.

| \(r_p(p)\) | Serre weight at level \(N\) | \(b\) for the weight-two lift |
|---|---|---|
| 0 | 2 | 0 |
| 3 | \(p+1\) | 1 |

At an additive \(p\) the untwisted Serre weight is given by the local
recipe and need not be inferred from the determinant. The construction
below gives \(b=0\) for weight 2, \(b=1\) for weight \(p+1\), and
\(b=2\) otherwise.

*Conductor.* For any subgroup \(H\) of inertia at \(q\ne p\),
\(\operatorname{codim} U^H\le\operatorname{codim} V^H\).
If \(u(H)\ne1\), take one element whose first factor is nonidentity.
Its determinant on \(U\) is one. On triangularizing the other factor,
the fixed space has dimension at most the sum of three eigenspace
dimensions on \(U\), hence at most three unless \(u(g)=-1\).
In the latter case the \(-1\)-eigenspace on \(W\) has dimension
at most two. This proves the inequality even for nonsemisimple actions.
It applies to the tame term and to all positive upper ramification
groups in the Swan integral. Invariants in the integral Tate module are
saturated, so reduction can only increase invariant dimensions. Hence
\(N\mid N_A\). At semistable \(q\) the previous calculation gives the
exact exponent. More generally, if inertia acts tamely, the exponent is
2 if the semisimple part of a generator on \(U\) is nonidentity, and
otherwise is 1 or 0 according as the unipotent part is nontrivial or
trivial.

*Weight.* We use the classical Serre weight convention in
[Wintenberger, §2, pp. 4–6](https://math.sbg.ac.at/fuchsc/A%26G/Wintenberger-2009.pdf#page=4).
At a semistable \(p\), work over the unramified extension in the toric
test. If \(r_p(p)=0\), \(U\) is finite flat there.
[Raynaud, Theorem 3.3.3 and Corollaries 3.3.6, 3.4.4](https://www.numdam.org/article/BSMF_1974__102__241_0.pdf#page=30)
applies over the strict henselization, since the absolute ramification
index is one. The simple inertia characters have base-\(p\) digits
0 or 1. The determinant forces \(1,\bar\chi_p\) or the level-two
fundamental character and its \(p\)-th power. In the first case the
models of the two lines in a composition series are the constant group
and \(\mu_p\) by uniqueness. An étale subgroup mapping isomorphically
onto the étale quotient splits the connected–étale sequence (the
residue field is algebraically closed). The only possible nonsplit
order is therefore an extension of the constant group by \(\mu_p\).
Its Kummer class is a unit, by taking the finite flat torsor above 1.
All these cases give weight 2.

If \(r_p(p)=3\), then \(t=3\). On inertia the semistable
uniformization gives an extension of three trivial lines by three
cyclotomic lines (torus and period lattice, as in
[Gunton, §2.1](https://arxiv.org/pdf/1812.07936v3#page=7)).
Since \(V|_{I_p}=U|_{I_p}^{\oplus3}\), the \(\bar\chi_p\)-line
in \(U\) is a submodule and the quotient is trivial. The extension
is très ramifiée. Indeed a unit Kummer class over the maximal
unramified extension would already be a unit class over a finite
unramified extension after trivializing the two unramified twists.
The twists are unramified after removing \(\bar\chi_p\) from the
unique cyclotomic line. A unit gives a finite flat extension there
by adjoining its \(p\)-th roots over the constant quotient
([Wintenberger, §2.1](https://math.sbg.ac.at/fuchsc/A%26G/Wintenberger-2009.pdf#page=6)).
This contradicts \(\dim C(U)=1\) over every such further extension.
Thus the weight is \(p+1\).

*Obtaining trivial character also at additive primes.* Oddness follows
from the determinant. The projective image of \(u\) contains
\(\mathrm{PSL}_2(\mathbb F_p)\) by
[Faber, Theorem D](https://arxiv.org/pdf/1112.1999v4#page=4)
and absolute irreducibility through index 60. Thus restriction to
\(G_{\mathbb Q(\mu_p)}\) stays absolutely irreducible, since the
quotient is abelian and the projective commutator contains
\(\mathrm{PSL}_2\).

Choose \(j\) with \(2\le k=k(u\bar\chi_p^j)\le p+1\), taking
\(j=0\) when possible. This is the weight twist of
[Khare–Wintenberger I, §§1, 4–5 and 9](https://www.math.ucla.edu/~shekhar/papers/results.pdf#page=2).
Apply Serre modularity (Theorems 1.2 and 9.1 with Kisin's input,
as stated also in [Wintenberger, Theorem 1.1](https://math.sbg.ac.at/fuchsc/A%26G/Wintenberger-2009.pdf)),
then Theorems 5.1(2) and 4.1(2)(ii) of part I to the twist.
These give a modular weight-two lift minimal away from \(p\)
([part II, §§3.3 and 10.2–10.3](https://www.math.ucla.edu/~shekhar/papers/proofs.pdf#page=92)).
Minimality preserves the conductor and lifts the inertial determinant
by Teichmüller away from \(p\), including the scalar times unipotent
case in part I, pp. 8–9.

Untwist by \(\omega^{-j}\), where \(\omega\) lifts
\(\bar\chi_p\) by Teichmüller. Since \(k-2\equiv2j\bmod p-1\)
by the weight recipe and the determinant, the inertial Weil–Deligne
type at \(p\) is
\(\omega^j\oplus\omega^{-j}\) with zero monodromy for \(k\ne p+1\).
For \(k=p+1\) it is scalar \(\omega^{-j}\) with nonzero monodromy.
The finite character in the determinant is thus unramified everywhere
finite, hence trivial over \(\mathbb Q\). By local-global compatibility
([Saito, Theorems 0 and 1](https://arxiv.org/pdf/math/0612077v2#page=10),
degree one) and the conductor normalization of local Langlands,
the newform level has prime-to-\(p\) part \(N\) and \(p\)-exponent
0 or 1 for \(j=0\) as in the table, and 2 for nontrivial
\(\omega^j\). In fact when \(j=0\) the determinant leaves only
\(k=2,p+1\). This level divides \(N_A\) also at \(p\), since the
tame conductor of an abelian variety is its toric rank plus twice its
unipotent rank by the dimension of inertia invariants
([Silverberg–Zarhin, Proposition 2.3](https://arxiv.org/pdf/alg-geom/9706002#page=3)).
At additive reduction this is at least two.

## From polynomial divisibility to a geometric factor

**Proposition (Fixed modular witnesses).**

For the form \(f\) above
and one prime \(\lambda\mid p\) of its coefficient field, at every
good prime \(\ell\ne p\),
\[
 X^2-a_\ell(f)X+\ell\ \mid\ P_{A,\ell}(X)\pmod\lambda.
\]
Write \(P_{A,\ell}(X)=X^3 H_\ell(X+\ell/X)\), with \(H_\ell\)
a monic integral cubic by reciprocity. Equivalently
\(H_\ell(a_\ell(f))=0\bmod\lambda\), including repeated roots.
Indeed \(W\) always has eigenvalue 1, by reciprocal pairing and
determinant one. An eigenline for that one element suffices.
The equivalence also follows by reducing the displayed expression
modulo the quadratic, where \(X\) is a unit.

If a fixed weight-two newform of trivial character gives even a
**common root in characteristic zero** at a density-one set of good
primes, \(A\) and its modular abelian variety \(A_f\) have a common
geometric simple factor up to isogeny. Here the common root is between
the quadratic and \(P_{A,\ell}\). Indeed the quadratic is a factor
of the Frobenius polynomial of \(A_f\) over the coefficient field by
the Shimura construction and Eichler–Shimura relation
([Ribet–Stein, Conrad's appendix, Theorem 5.14](https://www.wstein.org/papers/serre/ribet-stein.pdf#page=77)).
Pass to a finite number field over which both varieties split up to
isogeny into geometrically simple factors and the joint algebraic
monodromy is connected. One can kill the component group for each
pair at a fixed auxiliary prime, using the connectedness criterion in
[Hui, §2.1 and Theorem 4.1](https://arxiv.org/pdf/1708.07899#page=13).
Common roots persist under powers of Frobenius. Density one persists
since degree-one primes suffice and the multiplicity over each rational
prime is bounded. If no pair is isogenous, Hui gives coprime
polynomials on a density-one set for each pair, a contradiction after
finite intersection.

For the threefold in this note such a common factor is impossible.
It is geometrically simple with endomorphism ring \(\mathbb Z\).
If it occurred in \(A_f\) with multiplicity \(h>0\), projection to
that isotypic component would embed the Hecke field of degree
\(D=\dim A_f\) unitally into \(M_h(\mathbb Q)\), forcing \(D\le h\)
whereas \(3h\le D\).

Consequently for a fixed \(A\) and **any finite list** of candidate
forms one can find even one common good prime \(\ell\) where all
\(H_\ell(a_\ell(f))\ne0\). Apply the same argument over one common
field to the finite collection of pairs and take a degree-one prime.
For each candidate the residual test forces
\[
 p=\ell\quad\text{or}\quad
 p\mid \left|\operatorname{Norm}_{\mathbb Q(f)/\mathbb Q}
             H_\ell(a_\ell(f))\right|
 \le (4\sqrt{\ell})^{3D},
\]
using the Weil bounds for \(A\) and \(A_f\). One may take all
weight-two newforms of levels dividing \(N_A\). Compare
[Anni–Lemos–Siksek, §3 before Lemma 3.5](https://arxiv.org/pdf/1508.00211#page=7)
and [Bisatt–Lombardo, §9.2, Theorem 9.14 and Lemma 9.16](https://arxiv.org/pdf/1508.01293#page=29)
for the earlier resultant test with a Jordan–Hölder constituent.
Here the input comes from a tensor factor. A single residual
congruence supplies neither characteristic-zero divisibility nor a
geometric map. Both the witness prime and the list can vary with \(A\).

## Additive reduction and inertia orders

Let \(q\) now denote the residue characteristic. Let \(\Gamma\)
be the finite quotient of inertia by the subgroup acting unipotently
on an auxiliary Tate module of residue characteristic different from
\(q\). Over the minimal extension of semistability write \(t,a=3-t\)
for the toric and abelian ranks, and \(t_0,a_0\) for the original
ranks. By [Silverberg–Zarhin, Propositions 2.3–2.4, Theorems 4.2 and 5.2
and the averaging argument on p. 8](https://arxiv.org/pdf/alg-geom/9706002#page=7)
the semisimplified characteristic polynomial of an inertia element is
\[
                            T^2 B.                              \tag{1}
\]
Here \(T\) is the degree-\(t\) polynomial on the toric lattice and
\(B\) the degree-\(2a\) polynomial on the abelian part. More precisely
the filtration consists of the toric Tate module, the abelian middle
piece and the dual toric quotient with cyclotomic twist. On inertia
the twist is trivial, and a finite integral toric action has reciprocal
spectrum. Both polynomials are integral products of cyclotomic
polynomials, with \(B\) symplectic. Their joint action is faithful
on \(\Gamma\). Its invariant dimensions on the first two pieces
are \(t_0,2a_0\). In particular when \(\Gamma\) is cyclic the
multiplicity of 1 in (1) for a generator is \(2(t_0+a_0)\).

The group has a normal \(q\)-subgroup with cyclic prime-to-\(q\)
quotient. Every element has order at most 30, since a primitive
\(m\)-th root costs \(\varphi(m)\) dimensions. One totient-six block
has order at most 18, a totient-four block of order \(5,8,10,12\)
leaves room for order \(1,2,3,4,6\), and the latter orders alone
have lcm 12. Cauchy's theorem likewise allows only prime divisors
\(2,3,5,7\), so for \(q>7\) the group is tame cyclic.

At \(q\ne p\), \(\tau\) kills the unipotent subgroup by the
square-zero argument of the alternative after semistable base
change. At \(q=p>7\) the same follows from the local tensor
proposition after the tame extension with ramification index
\(\#\Gamma\le30\) (the unique subgroup of tame inertia of that
index pulls back to the semistability subgroup). Thus at \(p\)
the image on \(W\) is cyclic of order dividing \(\#\Gamma\) and
dividing \(p-1\) or \(p+1\). The latter follows from the reciprocal
eigenvalue pair over \(\mathbb F_p\). We do not identify (1) with
the spectrum on \(A[p]\) in residue characteristic \(p\).

**Proposition (Element and group restrictions away from \(p\)).**
For any inertia element at \(q\ne p\) write \(m\) for the order of
its semisimple part on \(U\), \(n\) for its order on \(W\).
Put \(D_0=\{1,2,3,4,6\}\). The following is the complete list
for the rational cyclotomic spectrum test, before imposing the
specific reduction data.

| \(m\) | Possible \(n\) |
|---|---|
| \(1,2,3,6\) | \(D_0\) |
| 4 | \(D_0\cup\{8,12\}\) |
| \(5,10\) | 5 |
| \(7,14\) | 7 |
| \(9,12,18\) | 3 |

In particular the cyclic images on \(W\) have orders in
\[
               \mathcal E=\{1,2,3,4,5,6,7,8,12\}.
\]
For tame \(\tau\) one needs \(q^f\equiv\pm1\bmod n\) for the
generator, with \(f\) the residue degree, by Frobenius conjugation.
Always \(p\equiv\pm1\bmod n\) for any element. For noncyclic images
the list of candidates, up to conjugacy over the algebraic closure, is

* \(q=2\), dihedral groups of orders 4, 8, 16 or \(A_4\),
* \(q=3,5,7\), dihedral group of order \(2q\).

These are necessary conditions. Existence of a local threefold for
each candidate, with all descent and polarization data, is a separate
realization question.

*Proof of the table.* Record roots of unity additively in
\(\mathbb Q/\mathbb Z\), choosing compatible lifts of prime-to-\(p\)
roots. The six entries must be
\[
                  \pm x,\qquad \pm(x+y),\qquad \pm(x-y),          \tag{2}
\]
where \(x,y\) have orders \(m,n\). Indeed the determinant is one
on inertia and the other factor is special orthogonal. Reduction
preserves the orders and multiplicities from (1), since \(p>7\)
and the orders are prime to \(p\). In particular \(\operatorname{lcm}(m,n)\)
equals the order in \(\Gamma\), by recovering \(x,y\) from (2).

Count signed pairs \([z]=\{z,-z\}\), counting a self-inverse entry
twice. Rationality means a union with multiplicities of whole orbits
of these pairs. The orbit sizes one, two and three correspond to
\(D_0\), to \(5,8,10,12\), and to \(7,9,14,18\), respectively.
Normalize \(x=1/m\) by cyclotomic conjugacy.

* For orbit size three, \(x+y\) and \(x-y\) must give the two
  other pairs. Modulo \(m\) their numerators must sum to 2.
  For \(m=7,9,14,18\) they are respectively
  \((4,5),(4,7),(11,5),(7,13)\), up to exchange. This gives
  \(n=7,3,7,3\).
* For size two, take the numerator of \(x+y\) in the other pair.
  For \(m=5,8,10,12\) the options are respectively
  \(\pm2,\pm3,\pm3,\pm5\). Subtracting from 2 must leave a pair
  of size one. This keeps \(2\), neither, \(-3\), \(5\),
  respectively, giving \(n=5,\text{ none},5,3\).
* For size one, every \(n\in D_0\) works at the rationality step,
  since both factors already have rational spectrum. If both other
  pairs have size one, their entries in twelfths have numerators in
  \(S=\{0,2,3,4,6,8,9,10\}\). The only new possible denominator
  of \(y\) is 12. For a unit \(j\bmod12\), the two translates
  \(i\pm j\) of an \(i\in S\) both belong to \(S\) only for
  \(i=3,9\), giving \(m=4\). Otherwise the two pairs must be
  conjugates of denominator \(h=5,8,10,12\). Their sum \(2x\)
  has order 5 for \(h=5,10\), impossible. For \(h=8\) it has
  order 2 or 4, leaving only order 2, \(m=4,n=8\).
  For \(h=12\) their numerators sum to \(\pm4\) or \(\pm6\).
  The former gives \(x\) of order 3 or 6 and \(y\) of order 4
  (subtract half the sum, allowing a shift by \(1/2\)). The latter
  gives \(m=4\) and \(n=3\) or 6.

For the group list use [Faber, Theorem C](https://arxiv.org/pdf/1112.1999v4#page=4).
The image has order prime to \(p\). A normal Sylow \(q\)-subgroup
with cyclic quotient excludes \(S_4,A_5\), and permits \(A_4\)
only for \(q=2\). In a dihedral group with rotation order \(h\)
the commutator contains the squares of rotations. For odd \(q\)
the quotient by the normal Sylow must be cyclic, forcing \(h\)
a \(q\)-power (even \(h\) gives a noncyclic 2-quotient). For
\(q=2\) it must be a 2-group. Intersect with \(\mathcal E\).

### Reading a reduction type

For a tame generator compute (2) and retain only matches to \(T^2B\)
in (1). In particular a candidate \(T\) must use whole cyclotomic
blocks with at most half the multiplicities, with multiplicity \(t_0\)
at 1. The rest after removing two copies must have even multiplicity
at each of \(1,-1\). As examples, write \(C_i\) for the cyclotomic
polynomial of order \(i\).

| Generator polynomial | Consequence |
|---|---|
| \(C_2^6,C_3^3,C_6^3\) | \(W\) is unramified. |
| \(C_4^3\) | \(n=1\) or 2. |
| \(C_1^4 C_2^2\) | \(m=n=2\). This is the only nontrivial cyclic case of unipotent rank one. |
| \(C_1^2 C_5\) or \(C_2^2 C_{10}\) | \(n=5,\ t\le1\). |
| \(C_7,C_{14}\) | \(n=7,\ t=0\). |
| \(C_9,C_{18}\) | \(n=3,\ t=0\). |
| \(C_4 C_8\) | \(m=4,\ n=8,\ t=0\). |
| \(C_3 C_4 C_6\) | \(m=4,\ n=12,\ t=0\). |

For instance four copies of 1 require two of the three signed pairs
in (2) to vanish. In the nontrivial case this forces \(x=y=1/2\).
The last two rows follow since the order in \(\Gamma\) is 8 or 12
and the other order-12 possibilities in the table contain \(C_{12}\).
Conversely, \(n=8,12\) forces the respective last two polynomials.
If every additive place has cyclic type from the first row, including
at \(p\) by the next proposition, the alternative is impossible over
\(\mathbb Q\) by Minkowski, with no restriction on the sizes of those
places.

### Recovering the same orders at the residual prime

**Proposition (Tame descent at the residual prime).**

For \(q=p\) the cyclic image on \(W\) still has order in
\(\mathcal E\), and the preceding reduction-type tests apply to
(1) with the same \(n\). Here \(m\) denotes an auxiliary order
in a factorization of the *descent spectrum*. It does not denote
the inertial order of \(u\) on the generic fibre.

We explain why the full six entries, including multiplicities,
can be recovered for this purpose. Compare the finite-part and
support argument of [Tao, §2, (4)–(8)](https://hexagonmath.org/pdf/2612.02295v2#page=3).
Here we stay over the prime field and use small absolute ramification.

Work over the maximal unramified extension of the local field, with
inertia \(I\) its absolute Galois group. Take the cyclic extension
\(L\) cutting out \(\Gamma=I/I_L\), write \(s\) for a generator
of \(\Gamma\), and take \(p>30d+1\). In particular
\(e(L)<p-1\). One may work at a sufficiently large finite
unramified layer and then take the union. All group schemes and
maps below are of finite presentation, and the residue field in
the union is \(k=\overline{\mathbb F}_p\).

For an \(\mathbb F_p[I]\)-module whose restriction to \(I_L\)
has a finite flat model, take that model, specialize and take the
covariant Dieudonné module. Denote the resulting \(k[\Gamma]\)-module
by \(D\). Indeed the generic descent isomorphisms extend uniquely
by [Raynaud, Corollary 3.3.6](https://www.numdam.org/article/BSMF_1974__102__241_0.pdf#page=30),
hence satisfy the cocycle condition and are linear on the special
fibre. These objects are closed under subquotients by schematic
closure and finite flat quotient. Exact sequences between them
remain exact on the models by the same uniqueness. We use the
exact equivalence over the perfect residue field on finite
commutative \(p\)-groups and its compatibility with the kernel of
multiplication by \(p\) on a \(p\)-divisible group
([Chai–Oort, Theorem 4.33 and Proposition 4.53](https://cims.nyu.edu/~tschinke/books/cmi-chai-oort/chai-oort-num.pdf#page=41)).
Thus one can add the classes of \(D\) on Jordan–Hölder pieces
whenever each piece has such a model. Denote the sum by \([D](M)\).
This construction makes no assertion of a finite flat model for
an arbitrary extension of the pieces.

For \(V\) use the canonical sequence of
[Gunton, (2.3) and Proposition 2.14](https://arxiv.org/pdf/1812.07936v3#page=9).
Its finite submodule has model the Raynaud extension's \(p\)-torsion,
specializing to the semiabelian \(p\)-torsion. The quotient is
\(Y/pY\) for the character lattice of the dual torus, with étale
model. Both carry the natural descent. Equivalently, the finite
part of the **identity** model is canonical, and orthogonality
identifies the rational quotient with the Cartier dual of the dual
toric part ([Conrad in Larson–Vaintrob, Appendix A.2](https://arxiv.org/pdf/1110.0255v4#page=47)).
These constructions commute with the base automorphisms by uniqueness
of the finite part and equivariance of the pairing. The toric and
quotient contributions each give \(T\bmod p\). Indeed the torus
splits over the strictly henselian base, the Dieudonné modules of
\(\mu_p\) and \(\mathbb Z/p\) have dimension one, and the two
rational torus actions are dual up to isogeny by polarization.

On the special abelian quotient the polynomial on the Dieudonné
module modulo \(p\) is \(B\bmod p\). Here are details avoiding a
comparison assumption about multiplicities. Factor \(X^{\#\Gamma}-1\)
over \(\mathbb Z_p\) into the coprime lifts of the irreducible
factors modulo \(p\). Use the corresponding idempotents in
\(\mathbb Z_p[\Gamma]\) on the \(p\)-divisible group. For each
factor choose \(g\in\mathbb Z[X]\) congruent modulo \(p^2\)
to \(p\) on that factor and to 1 on the others, by the Chinese
remainder theorem. On the abelian part \(g(s)\) is an isogeny
since none of its eigenvalues vanish on an auxiliary Tate module.
By [Milne, I, Theorem 10.9 and Proposition 10.20](https://jmilne.org/math/CourseNotes/AV.pdf#page=52)
the \(p\)-valuation of its degree counts the roots of \(B\)
in the chosen factor with multiplicity. On the \(p\)-divisible
group the same valuation is the height of that idempotent summand,
since there the map is \(p\) times a unit and elsewhere a unit.
This height equals the Dieudonné rank. The multiplicities of the
individual roots within the factor are equal, since semilinear
Frobenius commutes with \(s\) and is invertible after inverting
\(p\). The projectors onto individual roots over the Witt vectors
are integral, so ranks persist on reduction. This proves the
assertion and gives spectrum \(T^2 B\bmod p\) on \([D](V)\).

Finally \(W\) is trivial on \(I_L\). For any finite flat piece
\(M\), \(M\otimes W\) has a model consisting of three copies with
descent multiplied by the matrices of \(W\). Thus
\(D(M\otimes W)=D(M)\otimes_{\mathbb F_p}W\).
Each simple \(I\)-piece of \(U\) is finite flat on restriction to
\(I_L\). Indeed simple \(I\)-modules are tame since the normal
wild \(p\)-group has nonzero fixed space, so their restrictions
to \(I_L\) are semisimple. Every simple constituent there occurs in
\(V|_{I_L}=U|_{I_L}^{\oplus3}\), hence is finite flat by the preceding
filtration. Taking sums proves the claim. Consequently
\[
             [D](V)=[D](U)\otimes_{\mathbb F_p}W.
\]
The two eigenvalues \(\alpha,\beta\) of the first factor
have product \(\delta\) with \(\delta^3=1\) by (1). Inverting the
six entries multiplies the multiset by \(\delta^{-1}\), since \(W\)
is reciprocal. The full multiset is reciprocal too, hence unchanged
by multiplication by \(\delta\). Replace \(\alpha,\beta\) by
\(\delta\alpha,\delta\beta\) to make their product one. This gives
exactly (2) with the original \(W\)-order and proves the proposition.

## Odd projective images at fixed ramification

**Lemma (Fixed set and weight one).**

Fix a finite set \(S\) of
rational primes and a bound on the orders of the inertia images.
For all sufficiently large \(p\notin S\), a continuous
\(\tau:G_{\mathbb Q}\to\mathrm{PGL}_2(\mathbb F_p)\) unramified
outside \(S\) at finite places with those inertia bounds and image
containing \(\mathrm{PSL}_2(\mathbb F_p)\) must satisfy \(\tau(c)=1\)
for complex conjugation \(c\).

*Lifting with controlled conductor.* Over \(\overline{\mathbb F}_p\)
the determinant-one double cover has kernel \(\mu_2\). Its obstruction
class \(\eta\) in \(H^2(G_{\mathbb Q},\mu_2)=\operatorname{Br}(\mathbb Q)[2]\)
is obtained by choosing determinant-one representatives and taking
their multiplication defects. It vanishes at unramified finite places,
where one lifts a Frobenius generator. At infinity it is nonzero
exactly when \(\tau(c)\ne1\), since a nontrivial projective involution
lifts to order four. By
[Albert–Brauer–Hasse–Noether, Hürlimann, Theorem 4](https://www.numdam.org/article/AST_1992__209__215_0.pdf#page=6)
the number of nonzero local classes is even and they determine \(\eta\).

For each finite nonzero class choose an odd Dirichlet character
ramifying only there, of order the full 2-part of \(q-1\) for
odd \(q\), or the character modulo 4 for \(q=2\). Use values in
\(\overline{\mathbb F}_p^\times\). Its obstruction to a character
square root is nonzero at infinity and zero at all other finite places
except possibly \(q\), so nonzero at \(q\) by reciprocity.
The product \(\delta\) therefore has square-root obstruction \(\eta\).
Multiplying the representatives by scalar square roots of \(\delta\)
cancels the defects up to a sign coboundary. This produces a continuous
linear lift \(\rho\) of determinant \(\delta\), over a finite field.

Off \(S\) any remaining ramified inertia is scalar quadratic. Remove
it by global quadratic twists. In detail the inertia character there
extends to the decomposition group as a quadratic character by
choosing value 1 on a Frobenius lift (the unramified quotient is free
procyclic). By local reciprocity its restriction to units is realized
by a Dirichlet character of prime-power conductor supported there,
using the action on roots of unity of that prime-power order.
Only finitely many twists are needed, including at \(p\) if necessary.
At any \(q\in S\) where \(\rho\) is locally reducible over the
algebraic closure, cancel one diagonal inertia character the same
way. Now at each remaining reducible ramified place the invariants
have dimension one, since the finite inertia order is bounded and
prime to \(p\) for large \(p\). Indeed before the last twists this
order is at most \(2\#\delta(G_{\mathbb Q})\,\#\tau(I_q)\) by
projectivization and determinant, and each cancelling character has
bounded order.

For clarity, bounded inertia order \(e\) bounds even wild conductor
at a fixed \(q\). In the finite Galois field cut out by the lift
the local different exponent \(d_q\) satisfies
\[
  \frac{d_q}{e}\le 1-\frac1e+v_q(e).                            \tag{3}
\]
Over the maximal unramified subfield take the derivative of an
Eisenstein polynomial of a uniformizer. Its nonzero terms have
distinct valuations modulo \(e\), so the leading term bounds the
valuation. Equivalently, factoring the derivative into differences
of conjugate uniformizers gives
\(d_q=\sum_{i\ge0}(\#I_i-1)\) for lower ramification groups.
The Artin conductor formula bounds the exponent for \(\rho\) by
\(4d_q/e\), using \(\#I_i\le2(\#I_i-1)\) for nontrivial terms.
Thus there are only finitely many Serre levels.

*Excluding odd lifts.* Suppose \(\tau(c)\ne1\). Then \(\rho\) is
odd and absolutely irreducible. It is unramified at \(p\), and stays
absolutely irreducible on \(G_{\mathbb Q(\mu_p)}\) by the projective
commutator. We give the fixed-level argument explicitly, allowing
scalar Frobenius at \(p\).

Apply [Calegari–Geraghty, Theorem 1.4, Corollary 1.6 and §§3.1,
3.8](https://www.math.uchicago.edu/~fcale/papers/CG.pdf).
The local twist condition in §3.1 holds by construction. For large
\(p\), no prime of \(S\) is \(\pm1\bmod p\). Thus there are no
vexing primes and no \(p\)-part of the diamond group. At each of
the finitely many possible levels \(M\), the theorem identifies
the minimal deformation ring with a localized Hecke algebra acting
on \(H^1(X_1(M),\omega)\) over the coefficient integers. Here
\(\omega\) is the line bundle of invariant differentials. We handle levels below 5 separately.

For each fixed \(M\ge5\), this coherent cohomology group is
torsion-free for all sufficiently large \(p\). Indeed compute on
the proper compactified modular curve over \(\mathbb Z[1/M]\).
The finite module has torsion at only finitely many primes and
flat base change gives the group in question. The Hecke algebra
is consequently finite torsion-free over the coefficient DVR, being
a submodule of endomorphisms. Localization at the indicated maximal
ideal is a nonzero direct factor over the complete DVR. In particular
the minimal deformation ring has a characteristic-zero point over
the integers of a finite extension, by taking a field quotient
after inverting \(p\) and using integrality. By Corollary 1.6 this
minimal lift has finite image. Its characteristic-zero projective
image surjects under reduction onto \(\tau(G_{\mathbb Q})\), since
scalar matrices remain scalar. But [Faber, Theorem C](https://arxiv.org/pdf/1112.1999v4#page=4)
in characteristic zero gives only cyclic, dihedral or groups of
order at most 60, impossible for large \(p\).

For \(M\le4\), the field of the linear lift would have unbounded
degree and root discriminant at most 4. In fact at every ramified
prime the faithful representation satisfies
\[
 \frac{d_q}{e}
 =\sum_{I_i\ne1}\frac{\#I_i-1}{e}
 \le\sum_{I_i\ne1}\frac{\#I_i}{e}\operatorname{codim}\rho^{I_i}
 =v_q(M).
\]
Here and below the root discriminant of a Galois field is
\(\prod_q q^{d_q/e_q}\). This contradicts even the asymptotic
Minkowski bound in the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#from-the-local-invariant-to-a-global-obstruction).
This proves the lemma.

## The even case and the last two inertia orders

Apply the lemma for any **fixed** finite set \(S\) of possible
ramified primes of \(W\) over \(\mathbb Q\). The inertia list gives
the required bound, since eventually \(p\notin S\). Thus in an
unbounded sequence of exceptional primes the projective fields
\(F=\overline{\mathbb Q}^{\ker\tau}\) are eventually totally real.
Their degrees grow at least as \(p(p^2-1)/2\). The unconditional
Odlyzko–Serre bound gives
\[
  \liminf \operatorname{rd}(F)\ \ge\ 4\pi\exp(1+\gamma)>60,        \tag{4}
\]
where \(\gamma\) is Euler's constant. Indeed for any subsequence
with converging bounded root discriminants pass to an asymptotically
exact subsequence as in [Tsfasman–Vlăduţ, §2 and Proposition 3.1,
§3.2](https://arxiv.org/pdf/math/0205129#page=22).
The ratios of prime counts for each fixed norm to
\(g_F=\frac12\log|\operatorname{disc} F|\) are bounded by
\([F:\mathbb Q]/g_F\), bounded by Minkowski, so a diagonal
subsequence suffices. Drop the nonnegative finite terms. The
real coefficient is \((1+\gamma+\log(4\pi))/2\), multiplied by
\([F:\mathbb Q]/g_F\), giving (4). In particular (3) and the
inertia list also give a test for several fixed additive primes
by multiplying their root discriminant contributions.

### A parity test at one tame prime

When \(\tau\) is unramified outside a single tame prime \(q\)
and is trivial on complex conjugation, the obstruction \(\eta\)
vanishes by reciprocity. For inertia order \(n>2\), let
\(\epsilon=\pm1\) describe Frobenius acting on the two eigenlines
of an inertia generator in projective degree two, with \(+1\)
meaning fixed individually. Then \(q\equiv\epsilon\bmod n\).
If \(n\) is even one needs
\[
                         q\equiv\epsilon\bmod 2n.                \tag{5}
\]
Indeed in a determinant-one lift a generator lifts to order \(2n\),
and is conjugated to its \(\epsilon\)-power. At odd \(q\) wild
inertia dies in the central kernel, so tame conjugation also gives
its \(q\)-power. In the case at issue \(q\) is odd since \(n\)
is even. This proves (5). More generally when (5) fails at the
only ramified prime the projective action must be odd. Excluding
that case by the lemma requires fixed ramification support.

### Frobenius when the tame action splits

**Lemma (Split orders seven, eight and twelve).**

Suppose \(q>7\), \(q\ne p\), \(K=\mathbb Q\),
\(n\in\{7,8,12\}\) and \(q\equiv1\bmod n\).
Then \(p\le (2q)^{\varphi(n)}\).

By the inertia table \(h=\#\Gamma\) equals \(n\) for 8 and 12,
and equals 7 or 14 for 7. In each case \(q\equiv1\bmod h\) and
the six characters are distinct. Hence the potential torus vanishes
by (1). The totally ramified extension \(L=\mathbb Q_q(q^{1/h})\)
is cyclic because \(\mu_h\subset\mathbb Q_q\). It gives semistability
and hence good reduction. Choose an arithmetic
Frobenius \(P\) fixing \(L\), and an inertia generator \(s\) modulo
the kernel on \(L\). On the good special fibre over \(\mathbb F_q\),
\(P\) acts by its Frobenius endomorphism and \(s\) by a descent
automorphism defined over \(\mathbb F_q\). This follows by extending
the descent isomorphisms of the good model by the Néron mapping
property and using trivial residue extension. Prime-to-\(q\)
torsion specializes equivariantly. In particular these actions
commute on \(T_p A\).

Label the eigenvalues of \(s\) by roots in \(E=\mathbb Q(\zeta_h)\)
using an embedding into \(\overline{\mathbb Q}_p\). For an occurring
root \(z\), the Frobenius eigenvalue on the corresponding line is
\[
                 b_z=\frac1h\sum_{j=0}^{h-1}z^{-j}
                            \operatorname{tr}(Ps^j\mid V_p A),
           \qquad V_p A=T_p A\otimes\mathbb Q_p.
\]
The traces are rational integers by the characteristic polynomial
theorem for endomorphisms of abelian varieties. Thus \(b_z\in E\),
and Galois conjugation permutes these numbers exactly as it permutes
their labels. They are algebraic integers of absolute value
\(\sqrt q\) at every embedding, since they are roots of the
Frobenius polynomial ([Milne, I, Theorem 10.9 and Proposition 10.20,
II, Theorem 1.1](https://jmilne.org/math/CourseNotes/AV.pdf)).
In particular \(b_zb_{z^{-1}}=q\).

Choose labels \(x\) of order \(m\) and \(y\) of order \(n\) lifting
one eigenvalue on \(U\) and a primitive eigenvalue on \(W\),
now written multiplicatively. The projectors reduce integrally at
\(p\), since \(p\nmid h\). Commutation of \(P,s\) in the residual
tensor implies commutation on each normalized factor. On the three
lines with the same \(U\)-label, the Frobenius eigenvalues are
therefore \(a,az,az^{-1}\) modulo a prime over \(p\). It follows that
\[
                         b_x^2-b_{xy}b_{x/y}=0\bmod\mathfrak p.
\]
This algebraic integer is nonzero. First take \(n=8,12\) and
write \(i=x\), of order four. For \(n=8\) the automorphism of
exponent 3 exchanges \(iy,i/y\) and inverts \(i\). For \(n=12\)
exponent 7 fixes both side labels (orders 3 and 6) and inverts \(i\).
Equality in \(E\) would therefore give
\(b_i^2=b_{-i}^2\), hence \(b_i^2=\pm q\). But \(b_i\in\mathbb Q(i)\)
by the label stabilizer, and neither is a square there for prime \(q\).

For \(n=7\), the two other labels are \(x^4,x^5\) for \(h=7\)
or \(x^{11},x^5\) for \(h=14\), as in the table proof. Equality
would force the valuations of the six conjugates of \(b_x\) at
a fixed prime over \(q\) to be constant. Indeed at every label the
valuation is the average of the two indicated translates by Galois
conjugation. A maximum propagates under exponent 5, which generates
the units modulo \(h\). But inverse labels have valuations summing
to 1, and \(q\) splits completely in \(E\), so the valuations are
integers. This is impossible.

In either case the absolute norm is at most \((2q)^{\varphi(n)}\)
since \([E:\mathbb Q]=\varphi(n)\). This proves the lemma, including
an explicit test when \(q\) varies.

### Proof of the one-prime theorem

Suppose \(p\) tends to infinity along counterexamples. Use the
alternative, so \(p>113\) eventually. The everywhere unramified case
is impossible. Take \(S\) to be the primes below 127, and pass to
a constant ramified prime \(q\) and inertia order \(e\) on \(W\).
The fixed-set lemma and (4) apply.

* For \(q=2\), \(v_2(e)\le4\) by the group list, giving
  \(\operatorname{rd}(F)<32\) by (3). For \(q=3,5,7\) one has
  \(v_q(e)\le1\), giving \(\operatorname{rd}(F)<q^2\le49\).
* Otherwise \(e=n\in\mathcal E\) is tame, so
  \(\operatorname{rd}(F)=q^{1-1/n}\). For \(q\le83\) this is at
  most \(83^{11/12}<60\). For \(n\le7\) it is at most
  \(113^{6/7}<60\).
* For \(n=8\), \(107^{7/8}<60\), leaving 109 and 113.
  Only 113 is \(\pm1\bmod8\), and it is \(+1\). For \(n=12\),
  among \(89,97,101,103,107,109,113\) only \(97,107,109\)
  are \(\pm1\bmod12\). The negative case 107 fails (5)
  modulo 24. All remaining cases are split, impossible for
  \(p>(2\cdot113)^4\) by the Frobenius lemma.

This contradicts (4) or the local tests in every case and proves
the theorem. No assertion about optimality of the range is intended.

### Finite cross-check

Run `python3 research/arithmetic/verify_threefold_tensor.py` from
the repository root with assertions enabled. The internal CPython
3.12.3 run gave 34 order pairs and 29 rational spectra. It tests
all \(1\le h\le30\) and all pairs of exponents generating
\(\mathbb Z/h\), checking invariance under every unit, the displayed
reduction examples and the label symmetries. It separately checks
the prime inequalities and congruences for \(11\le q\le127\) by
integer powers, using 60 as the lower threshold. The only pair left
after the split and parity tests in that range is \((127,8)\).
This checks finite arithmetic only. The proofs above supply the
cutoffs and the reasons for the tests.

## Remaining one-prime problem

The first prime beyond this range already tests a different step.
At \(q=127,\ n=8\) one has \(q=-1\bmod16\) and
\(127^{7/8}>4\pi\exp(1+\gamma)\). Frobenius exchanges eigenlines,
so the split calculation does not apply. This is a surviving set
of numerical conditions, without any assertion of realization.

Retaining the [finite-prime weights](ABELIAN_THREEFOLD_FROBENIUS_WEIGHTS.md)
and using Dedekind ERH gives uniformity below 359. At 359 the weighted
test forces simultaneous trace-zero patterns at 2, 3 and 5. Their
local spectra alone still allow unbounded orders.

For moving \(q\), even exclusion of odd projective images needs
control of torsion in weight one across varying levels or a different
argument. When \(q=p\) the fixed-set lemma is unavailable. On the
weight-two side the rank and conductor tests allow arbitrarily large
levels. A uniform way to exclude simultaneous tensor congruences in
these cases remains missing, as does the general bounded-degree
[uniformity step](ABELIAN_THREEFOLD_TENSOR_INERTIA.md#what-remains-for-arbitrary-fields).

Independent review should check the unramified base change in the
finite flat test, the untwisted level at \(p\), the integral Hecke
algebra used for fixed support, and the descent of the labelled
Frobenius lines. The arguments here are written proofs without
external review or formal verification.
