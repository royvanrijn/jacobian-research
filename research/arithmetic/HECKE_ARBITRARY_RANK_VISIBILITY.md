# Modular visibility at 431 in arbitrary rank

**Theorem (One inclusion in arbitrary rank).**
Let \(E=[1,-1,1,-9,-8]\), let \(d\) be any odd fundamental discriminant
prime to 431, and write \(D=E^{(d)}\),
\(r=\operatorname{rank}D(\mathbb Q)\),
\(X=\Sha(D/\mathbb Q)[2^\infty]\), \(n=\dim_{\mathbb F_2}X[2]\).
With the [finiteness input](#inputs-and-scope) below, there is an inclusion
over \(\mathbb Q\)
\[
      D\hookrightarrow C,\qquad
      J_0\left(431d^2\prod_{q\in Q}q\right)\twoheadrightarrow C
\]
killing all of \(X\) in \(H^1(\mathbb Q,C)\). For \(X\ne0\) one can
take \(r+n\) distinct transvection primes away from \(2\cdot431d\)
and any given finite set. Each of the \(n\) partners uses the same
\(r\) primes and one of the other \(n\). All can have arbitrarily large
prescribed minimum plus depth. For \(X=0\) take the identity and no primes.

The partner here is an abelian variety built from the **whole signed
new space** in the residual block. A weak congruence gives a map **from**
its torsion to the elliptic torsion. This direction suffices for a graph
quotient. Parity on every characteristic-zero component makes the maximal
minors of a matrix of cocycle equations vanish. One extra local equation
bounds the valuation of a cofactor. This gives a rational Kummer class
whose projection has enough digits left to detect the requested generator.
No individual eigenform of that congruence depth is asserted.

## Inputs and scope

This gives the \(h=0\) conclusion of
[Jetchev–Stein, Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)
for the two-primary part of these twists, simultaneously. It gives no
primitive-Jacobian visibility assertion. Their Proposition 7.2.1 treats
orders two and three. [Tamiozzo, Theorem 1.3.1](https://arxiv.org/pdf/2402.07317#page=2)
allows arbitrary rank for classes killed by a good ordinary prime
\(p>3\) on non-CM curves of squarefree conductor with surjective image
and the stated residual ramification. The
[simultaneous raising theorem](HECKE_DEFORMATION_COMPARISON.md#simultaneous-level-raising-and-multiplicity)
provides the weak congruence needed here. In particular we use its
scalar-at-two case beyond the hypotheses of Tsaknias–Wiese, Corollary 7.

Use [OpenAI, Theorem 1.1, December 25](sources/openai-sha-finiteness-2026-12-25.pdf)
as in [the rank-zero theorem](HECKE_RANK_ZERO_VISIBILITY.md).
Precisely, we need \(X\) finite and the rational Selmer classes on the
chosen newform components to come from points. Finiteness of the
two-primary groups of the partners suffices. The separate strong BSD
input is used **only** to identify the group in the
[numerical example](#the-twist-by-9517). The proof and replay are
internal. Neither December proof has been independently checked here.

## The two-prime test

Suppose \(r=1,\ X=(\mathbb Z/4)^2\). Write \(D_k=\operatorname{Sel}_{2^k}(D)\),
\(S=D_1\). Then \(D_2\) is free of rank three over \(\mathbb Z/4\).
Indeed the point subgroup is free of rank one and the quotient is free
of rank two. Take two primes \(p,q\) with independent localization rows
on \(S\), the first nonzero on the rational line. Require transvection
Frobenius, trivial twist there and sufficiently large plus depth as below.
The map to the two unramified lines at precision two is onto by reduction.
Its kernel is a primitive cyclic summand of order four, disjoint from
the points. A class that is nonzero modulo two and strict at both primes
therefore gives an order-four generator in \(X\). Keeping \(p\) and
using two choices of \(q\) that complete a basis of \(S^*\) gives two
independent generators. The problem is to get those classes from points
of characteristic-zero partners. We prove that step in general.

## Selecting the rows

Suppose \(X\ne0\), of exponent \(2^H\). Take a cyclic decomposition with
generators \(y_i\) of orders \(2^{h_i}\), \(1\le i\le n\). Lift \(y_i\)
to \(t_i\in D_{h_i}\). Choose generators \(P_1,\ldots,P_r\) of the
free part of the points. There is no rational two-torsion. Write \(P_{u,k}\)
for their Kummer classes. Reduction from precision \(l\) to \(k\le l\)
uses multiplication by \(2^{l-k}\) on torsion. Coefficient inclusion
goes the other way and preserves the image in \(H^1(\mathbb Q,D)\).
The residual reductions of the \(t_i\) and the \(P_{u,1}\) form a basis
of \(S\), since the former project to the basis \(2^{h_i-1}y_i\) of \(X[2]\).

Use a common precision \(a\ge 2H\), specified in (5) below. For an
added prime \(v\) require
\[
  \chi_d(v)=1,\quad \bar F_v\text{ a transvection},\qquad
  v_2(v+1-a_v(E))\ge a+1 .
\]
For \(k\le a\) the unramified local condition \(L_{v,k}\) is cyclic
of order \(2^k\). Indeed \(F_v-1\) has a unit entry and determinant
zero modulo \(2^a\). On the resulting coinvariants reduction is
ordinary reduction and coefficient inclusion multiplies by the
corresponding power of two.

Apply [localization at individual precisions](HECKE_RANK_ZERO_VISIBILITY.md#choosing-a-prime-for-a-fixed-twist)
with upper precision \(a\) to all the \(P_{u,a}\) and all the \(t_i\).
Take one prime per column. Each reads a unit on its own column and
zero on every other column at that column's precision. In particular,
**all** the other lifts, even the longer ones, are strict (locally zero).
Write \(P\) for the \(r\) primes reading the points. For column \(i\)
take \(Q_i=P\cup\{q_i\}\), where \(q_i\) reads \(t_i\).
The prime lemma gives even one more digit than required.

Fix \(i\), put \(j=h_i,\ q=q_i,\ W=Q_i\). We will use two consequences.

1. \(D_j\) maps onto \(\bigoplus_{v\in W} L_{v,j}\), by the points and
   \(t_i\). At every \(k\le a\) the points alone map isomorphically
   modulo \(2^k\) onto the lines at \(P\).
2. The subgroup of \(D_a\) strict throughout \(W\) has order at most
   \(|X|/2^j\). The image of the points has size \(2^{ar}\).
   The coefficient inclusion of \(t_i\) adds a cyclic image of order
   \(2^j\) independent of that subgroup. Now \(|D_a|=2^{ar}|X|\).

These two facts also hold for the two-prime test with merely the
independence and rational-line test above. For the second, lift a vector
of localizations \((0,1)\) at precision two and include it into \(D_a\).

## The characteristic-zero partner and the weak map

**Lemma (Signed quotient with a deep torsion projection).**
For \(W\) as above there is a finite free local \(\mathbb Z_2\)-order
\(R\) with reduced generic fibre, a representation on \(T=R^2\), and
a map \(\theta:R\to\mathbb Z/2^a\) giving \(D[2^a]\) by specialization.
The lattice \(T\) is a direct summand of the Tate lattice of an abelian
variety \(B_W\) isogenous to a product of distinct newform varieties of
level \(431d^2\prod_{v\in W}v\). Every field component of \(T[1/2]\)
has positive rational Selmer dimension over that field.

**Proof.** Before twisting, take the simultaneous new order at
\(431\prod_{v\in W}v\) above the full residual system of \(E\). It is
new at 431 by residual ramification. Impose \(U_v=1\) for \(v\in W\).
By [Theorem C](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
and [freeness for the added signs](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
this is the actual integral image on those signs. The base is ordinary,
of odd squarefree level and trivial character, with absolutely irreducible
residual image \(S_3\), trivial at two and ramified at 431.
In particular \(a_2(E)=-1,\ U_{431}(E)=1\), as in
[the two-depth theorem](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex).
All added primes are transvections.
The weak map given by \(E\) modulo \(2^{a+1}\) factors through this order
since \(a_v(E)=v+1\) there. It sends \(U_{431}\) to one.

Let \(R\) be its integral image on \(U_{431}=1\) as well. If an element
vanishes on this last subspace, multiplication by \(1+U_{431}\) kills
it on the full preceding order, by torsion-freeness. Its weak value is
therefore killed by two. This gives \(\theta\) at precision \(a\) and
also proves the subspace nonempty. This one-digit argument avoids any
freeness assumption for the original sign.

Use [four-matrix trace descent](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
on the newform representations over the field factors. The good traces
belong to \(R\), hence so do all traces by Chebotarev and closedness.
Use the valuation rings of those fields, with
stable lattices. The common residual traces identify their reductions
with the absolutely irreducible model by the four-matrix test since
the residual trace Gram determinant is a unit already from the elliptic
side. The representation over \(R\) is continuous by the trace
coordinates in that proof. The matrix-unit argument identifies the specialization by its traces with
\(E[2^a]\). The four spanning group matrices form bases on
both sides by the residual trace pairing. Their products are determined
by triple traces, and the resulting matrix-algebra isomorphism is inner
by choosing a basis for a primitive idempotent and using the other matrix
units. Twist throughout by \(\chi_d\).

By the [newform decomposition](sources/darmon-diamond-taylor-fermat.pdf)
(Theorem 1.22, Remark 1.45 and §3.1), take one variety per global orbit
represented, including **all** its dyadic places in the variety but
only the indicated ones in \(T[1/2]\). Rationally the Hecke algebra on
the selected space is the product of those completions, with one
two-dimensional representation each. Twisting preserves distinct
orbits and coefficient fields by untwisting the good traces. The
[conductor calculation](HECKE_RECIPROCAL_VISIBILITY.md#the-primitive-twisted-level)
gives the claimed levels. Inside the rational Tate module take the
lattice \(T\) on these components and any stable lattice on the
complement. After a common homothety this contains the original lattice
with finite index. Quotient by the corresponding Galois-stable finite
subgroup in the rational Tate module modulo the original lattice.
The new Tate module is the enlarged lattice, giving \(B_W\) with the
stated direct summand. In particular we have a Galois-equivariant map
\[
       \phi_W:B_W[2^a]\longrightarrow D[2^a]                     \tag{1}
\]
by projection and \(\theta\). No freeness assertion for the Tate
module of the original Hecke quotient enters here.

For parity use [Nekovář, (12.1.4.2), §12.2.2 and Theorem 12.2.3(1)](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=430).
The base fields are all \(\mathbb Q\), the starting forms ordinary at
the chosen place at two, of weight two with trivial character. The twist
is quadratic. The equality concerns dimension over the coefficient
completion, including ramified completions. The elliptic sign is
\((-1)^r\) by this parity and finiteness of \(X\). At 431 the sign is
unchanged and each new split Steinberg prime contributes \(-1\)
([local signs](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)).
Thus every selected component has sign
\((-1)^r(-1)^{r+1}=-1\), as required. ∎

## Integral equations and one extra row

Let \(G\) be the Galois group of the maximal extension of
\(\mathbb Q\) unramified outside \(\Sigma=\{2,431,\infty\}\cup\{v:v\mid d\}\cup W\).
Normalize a cocycle \(z\) by \(z(g_0)=0\) for a
fixed element acting with residual order three. This chooses a unique
representative of each class since \(\rho(g_0)-1\) is invertible.
Impose these additional linear equations, using arithmetic Frobenius
lifts \(F_v\) also for their matrices, a tame generator \(\sigma\)
of the two-part at 431 and \(\tau\in I_2\) of cyclotomic value \(-1\).
\[
\begin{array}{ll}
  (F_v-v)z(g)=0 & (v\in W,\ g\in G_v),\\
  (\rho(\sigma)-1)z(\sigma)=0 & (431),\\
  (\rho(\tau)+1)z(g)=0 & (g\in I_2).
\end{array}                                                       \tag{2}
\]
Use no extra equations at \(v\mid d\) or infinity.

These equations and the cocycle relations have a finite matrix
\(M:R^m\to R^l\) using only cocycle values on generators as variables.
Here are details to ensure specialization works. Over the residual
extension \(\mathbb Q(D[2])\) pass to the maximal pro-two
quotient of the corresponding subgroup of \(G\). Its kernel is normal
in \(G\), and both the representation and cocycles factor through the
resulting quotient of \(G\). Indeed the congruence subgroup and the
additive lattice are pro-two, so use the semidirect product.
The same applies at finite specializations and on the characteristic-zero
factors after scaling a cocycle to be integral. This pro-two group is
finitely generated. Its continuous binary characters form a finite
space by Kummer theory (units outside \(\Sigma\) modulo squares and
class group two-torsion over the residual field). Lifts of generators
of the elementary abelian quotient generate by the maximal-subgroup
test in finite two-groups. Add lifts of generators of the residual group.

On the free profinite group on these generators assign arbitrary values,
using the semidirect product. Values on every word are \(R\)-linear by
continuity. Impose zero on all relators, normalization and (2) using
lifts of the indicated elements. The rows span a finitely generated
submodule of \(R^m\). A finite generating list imposes all the equations
over \(R\) and after specialization, since evaluation of a profinite
word commutes with the maps on compact lattices. In particular the
specialized kernel at each precision \(k\le a\) consists exactly of
the normalized solutions for \(D[2^k]\).

Over each field factor this kernel is the rational finite Selmer
space. At odd finite places \(H^1(\mathbb Q_v,V)=0\) for the rational
Tate module \(V\) of an abelian variety at two, by local duality and
the Euler characteristic (invariants of both it and its Tate dual
vanish by finiteness of local two-power torsion). Thus local cocycles
are coboundaries. At \(v\in W\) their values lie in the cyclotomic
line since the quotient is trivial, and at 431 the inertia difference
squares to zero, by [Darmon–Diamond–Taylor, Theorem 3.1(e)](sources/darmon-diamond-taylor-fermat.pdf).
The real rational cohomology vanishes. At two, in the ordinary sequence
\(0\to V^+\to V\to V^-\to0\), the last equation of (2) means exactly
that the projection to the unramified quotient vanishes on inertia.
Indeed \(\rho(\tau)+1\) kills \(V^+\) and acts by two on \(V^-\).
The unramified cohomology of \(V^-\) is zero since its Frobenius unit
has complex absolute value \(\sqrt{2}\). Thus we get precisely the image of
\(H^1(\mathbb Q_2,V^+)\), the finite condition by
[Nekovář, §§12.5.3–5 and Proposition 12.5.8](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=456)
with the good ordinary starting form and unramified twist.
Unramifiedness outside \(\Sigma\) is automatic for finite classes.
Consequently **every \(m\)-rowed minor of \(M\) vanishes in \(R\)**,
by positive dimension on each field and the injection into their product.

### What the equations imply on elliptic torsion

Write \(e=v_2(\#\widetilde D(\mathbb F_2))\in\{1,2\}\) and put
\[
 c=1+2e,\qquad
 b=\log_2|X|-j+c+e+1+
           \sum_{v\mid d}\dim_{\mathbb F_2}D[2]^{G_v}.            \tag{3}
\]
Consider a normalized solution at precision \(k\le a\).

* At \(v\in W\) its localization lies in a subgroup intersecting
  \(L_{v,k}\) trivially. Indeed \(F_v-1\) and \(F_v-v\) have a unit
  entry and determinant zero. Cayley–Hamilton gives
  \(\ker(F_v-v)=\operatorname{im}(F_v-1)\) over \(\mathbb Z/2^k\),
  a free summand of rank one. Thus if the class is unramified its
  Frobenius value represents zero. The module is unramified so
  inertia values are homomorphisms through the two-part of tame
  inertia. In particular at the distinguished \(q\) one scalar
  equation \(s(z)=0\) kills the entire localization. Take one
  coordinate of \(z(\sigma_q)\) on a tame generator, chosen to be
  a unit coordinate on a generator of that summand. Take the row
  at precision \(a\) and lift it arbitrarily to \(R\).
* At 431 the condition makes the class unramified. Indeed
  \(\rho(\sigma)-1\) is primitive with square zero, so its kernel is
  its image, also modulo \(2^k\). Subtract a coboundary on inertia.
  The action factors through the two-part of tame inertia and the
  remaining kernel has no binary characters. The unramified group
  equals the Kummer group. Inertia invariants on divisible torsion
  form a divisible line, so halves of local rational two-power
  torsion can be taken there at every depth. Local points modulo \(2^k\)
  are represented by this torsion since 431 is odd. This gives containment, and both groups have
  size \(|D[2^k]^{G_{431}}|\) by coinvariants and local Kummer.
  At infinity \(H^1=0\) since conjugation interchanges a basis
  (lift a cyclic vector modulo two).
* At \(v\mid d\) the image in \(H^1(\mathbb Q_v,D)\) is killed by
  two and has size at most \(|D[2]^{G_v}|\) by local Tate duality.
  In fact the two-primary part of the local points is finite and
  inertia acts on the Tate module through a group containing \(-1\).
* At two the image in \(H^1(\mathbb Q_2,D)\) is killed by \(2^c\).
  Use the elliptic ordinary lattice sequence
  \(0\to T_D^+\to T_D\to T_D^-\to0\)
  [given by reduction](HECKE_431_ORDINARY.md#a-group-with-exact-specialization).
  By (2) twice the projection to \(T_D^-/2^k\) is unramified.
  Its unramified group is killed by \(2^e\) since the Frobenius unit
  \(\alpha\) satisfies \(v_2(1-\alpha)=e\). Hence \(2^{1+e}\)
  times the class comes from \(H^1(\mathbb Q_2,T_D^+/2^k)\).
  The obstruction to lifting this last class to compact coefficients
  lies in \(H^2(\mathbb Q_2,T_D^+)\), dual to the invariants of
  \(T_D^-\otimes\mathbb Q_2/\mathbb Z_2\), again killed by \(2^e\).
  The lifted class is rationally finite by the ordinary comparison
  above. Its reduction is Kummer by the local Kummer sequence
  (the quotient at compact level embeds in a torsion-free Tate
  module). Finally the group \(H^1(\mathbb Q_2,D)[2^c]\) has size
  at most \(2^{c+e+1}\) by local duality. The local point group has
  two-adic rank one, with torsion of two-power order of size at most
  \(2^{e+1}\), since invariants in the divisible plus line have
  size at most two by \(\tau\), and those on the minus quotient
  have size \(2^e\).

Here we use [Milne, Arithmetic Duality Theorems, I.2.3, I.2.8 and I.3.4](sources/milne-arithmetic-duality-2006.pdf)
for local duality, including the inverse limit of finite duality.
At good places off \(\Sigma\) the classes are unramified and Kummer.
In particular **reducing by \(c\) digits** makes a solution Kummer
everywhere outside \(W\) if \(k>c\), since reduction multiplies the
image in local Weil–Châtelet cohomology by \(2^c\).

### The determinant bound

**Lemma (A cofactor visible at the old system).**
If \(a>b\), some vector \(u\in\ker M\) has specialized coordinates
of minimum valuation \(t\le b\).

**Proof.** Append \(s\) to \(M\) and specialize by \(\theta\).
We claim
\[
             \big|\ker(\theta M,\theta s)\big|\le 2^b.            \tag{4}
\]
Map solutions to their local images modulo Kummer at two and at
the primes of \(d\). The image size is bounded by the local factors
in (3). In the kernel the localization at \(q\) is zero by \(s\),
and only \(P\) can still have local discrepancies. Pair globally
with the point classes \(P_{u,a}\) via the Weil pairing. Their
localizations fill the product of the unramified lines at \(P\).
Reciprocity and self-annihilation of the Kummer groups therefore
force membership in those lines separately. The intersection test
above forces zero at all of them. This is now a strict class of
\(D_a\), of which there are at most \(|X|/2^j\) by the second
row consequence. Normalization removes all coboundary multiplicity.
This proves (4).

Smith reduction over \(\mathbb Z/2^a\) gives a maximal minor with
valuation at most \(b\). Indeed any missing pivot would alone cost
\(a\) bits of kernel, and the sum of the pivot valuations is the
kernel length. This minor uses \(s\) since all maximal minors of
\(M\) vanish. Over \(R\) take the signed cofactor column of the
other \(m-1\) rows. Its product with every row of \(M\) is zero
by the same determinant identity, and its product with \(s\)
specializes to the indicated minor. This proves the claim. ∎

## From the cofactor to a basis

Take
\[
                  a=b+c+j+H .                                   \tag{5}
\]
It is independent of \(i\) by (3). Larger values work as well.
The class of \(u\) in \(H^1(\mathbb Q,T_2 B_W)\) is the Kummer
class of an element of \(B_W(\mathbb Q)\otimes\mathbb Z_2\).
Indeed after inverting two its components are finite by (2),
with zero on the complement. Finiteness of the partner Sha and
the rational Kummer sequence give a rationalized point. The integral
Kummer image is saturated since its quotient injects into
\(T_2 H^1(\mathbb Q,B_W)\), which is torsion-free. This uses the
chosen lattice on the full product, with no division by a congruence
ideal on an individual factor.

Divide the **specialized cocycle values** by \(2^t\) at precision
\(a-t\). They solve the reduced equations there by linearity and
give a nonzero class modulo two by normalization. Reduce further
to precision \(j+H\), losing at least \(c\) digits. Call this class
\(w\). It is Kummer outside \(W\). Its reduction \(w_j\) to precision
\(j\) is strict throughout \(W\). Indeed pair it with \(D_j\)
and use the first row consequence, reciprocity and the intersection
test, exactly as in (4). In particular \(w_j\in D_j\). Write \(z_i\)
for its image in \(X\). Then
\[
                        \operatorname{ord}(z_i)=2^j .
\]
Otherwise its nonzero residual reduction would be a rational
Kummer class, impossible since it is strict at \(P\) and the
rational readings there are injective.

To identify this generator use the pairing on \(D_H\times D_H\)
associated to
\[
             0\to D[2^H]\to D[2^{2H}]\to D[2^H]\to0
\]
with Kummer conditions and the Weil identification. By
[Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3)
it induces a perfect pairing on \(X\). Both kernels are the images
from \(D_{2H}\), precisely the point subgroup since \(2^H X=0\)
and point classes lift. Include \(w_j\) into \(D_H\). It has a
global cocycle lift to the middle term by including \(w\) from
precision \(j+H\) into \(2H\). That lift is already Kummer off \(W\).
For \(l\ne i\) include \(t_l\) from precision \(h_l\) into \(D_H\).
This second argument is locally zero throughout \(W\). Hence
\[
                       \langle z_i,y_l\rangle=0\qquad(l\ne i).
\]
Indeed in Definition 3.2 and the proof of Proposition 3.5 of the
same paper, use the global cocycle lift, so the coboundary and its
primitive can both be taken zero. Off \(W\) use that lift locally.
On \(W\) the local discrepancy pairs with a zero cohomology class.
Thus the character of \(z_i\) is supported on column \(i\), where
it has full order. These characters form a basis of \(X^\vee\) in
the given cyclic decomposition. This step uses the full precisions
of the other lifts even when \(h_l>j\).

Finally the division by \(2^t\) required no division of a partner
point. If \(u_a\) is the reduction of its Kummer class, the image of
\((\phi_W)_*u_a\) in \(H^1(\mathbb Q,D)\), multiplied by
\(2^{a-t-j}\), is exactly \(z_i\). On cocycles the product is the
inclusion of \(w_j\) from precision \(j\) into precision \(a\).
Reduction of a completed point modulo \(2^a\) comes from an actual point.

For the two-prime test one can take \(a=b+c+2\) instead. Reduce
directly to precision two. The independent lines already give a
basis on \(X[2]\), so the pairing with \(D_H\) is unnecessary.

## The common quotient

For each \(i\) put \(B_i=B_{Q_i}\). In \(D\times\prod_i B_i\)
divide by the finite subgroup
\[
     (u_i)_i\longmapsto
     \left(\sum_i\phi_{Q_i}(u_i),\,(-u_i)_i\right),\qquad
                 u_i\in B_i[2^a].
\]
The graph meets \(D\) trivially, even when the \(\phi_{Q_i}\)
have kernels. In the quotient each projected cocycle agrees with
its partner cocycle, a coboundary in that variety. Thus the same
inclusion kills all the \(z_i\) and hence \(X\). The elliptic and
partner levels are pairwise distinct since the last primes are
distinct. The newform decomposition at their least common multiple
surjects onto the product up to isogeny, hence onto the quotient
over \(\mathbb Q\) by clearing denominators. This proves the theorem. ∎

## The twist by 9517

**Proposition (Two simultaneous pairs at 9517, conditional on strong BSD).**
Use additionally [OpenAI, strong elliptic BSD, Theorem 1.1 and (1.1)](sources/openai-strong-elliptic-bsd-2026-12-25.pdf)
for this twist. Then \(d=9517=31\cdot307\) gives rank one and
\(X=(\mathbb Z/4)^2\). The two pairs \((p,q_1),(p,q_2)\) in the table
suffice for the common quotient.

| Prime | \(a_v(E)\) | Plus depth | Localization on the cover basis | On the point |
|---|---:|---:|---|---:|
| \(p=1049183\) | 608 | 20 | \(001\) | 1 |
| \(q_1=3537973\) | −970 | 17 | \(010\) | 0 |
| \(q_2=3542353\) | 3410 | 17 | \(100\) | 1 |

**Proof.** Here are details of the [interval and descent replay](hecke-slice-profiles/replay/check_arbitrary_rank_visibility.py).
The twist model has coefficients
\([-1,-7138,-9517,-769877715,-6680414076773]\), discriminant
\(-431d^6\) and a point \(P_0=(2065189/9,2901571511/27)\).
All discriminant valuations are less than twelve. The conductor is
\(N=431d^2\), the sign is negative, and the Tamagawa product is eight.
Indeed at 431 the type is \(I_1\) and the [auxiliary cubic](HECKE_RADO_VALUES.md#passing-to-central-values)
at 31 and 307 has one and three roots respectively. At two the
reduction has order two, excluding odd torsion. There is no rational
two-torsion.

For the height convention of the cited formula use
\(u=x/d\) and \(G(u)=4u^3-3u^2-34u-31\). We have \(dG(u)\) square
and \(u\) greater than three, as the cubic has negative discriminant
and \(G(3)<0\). For \(u=A/B\) in lowest terms with \(B>0\),
duplication sends the pair to
\[
  (A^4+17A^2B^2+62AB^3+49B^4,\ B(4A^3-3A^2B-34AB^2-31B^3)).
\]
There is no common divisor. A common prime cannot divide \(B\).
The dehomogenized resultant is \(431^2\), and the only common root
modulo 431 is \(-172\) (substitute the two roots \(-172,-194\)
of \(G\)). At \(-172\), \(G'\) vanishes modulo 431 and
\(G(-172)/431\equiv424\bmod431\), impossible for \(dG(u)\) square.
Thus \(\log A\) changes to \(4\log A+\epsilon\) with
\(0\le\epsilon\le\log129\). The height for \(2[0]\) is the limit
of the log heights divided by \(4^k\), unchanged by scaling \(x\)
by \(1/d\). After six doublings from \(217/9\) the error is bounded
by \(\log(129)/(3\cdot4^6)\). This gives
\(5.437< H(P_0)<5.440<4\log4\), whereas every nonzero point
has height at least \(\log4\). Thus \(P_0\) is primitive.

Write \(\beta\) for the real root of \(G\). Integrate the absolute
minimal differential on both sheets, substituting
\(u=\beta+(x/(1-x))^2\). The result is
\[
 \Omega=\frac2{\sqrt d}\int_0^1
 \frac{dx}{\sqrt{x^4+(3\beta-3/4)x^2(1-x)^2+
                          (3\beta^2-3\beta/2-17/2)(1-x)^4}} .
\]
The replay brackets \(\beta\) by bisection and sums interval
enclosures on \(2^{15}\) equal boxes.

With \(c_0=2\pi/\sqrt N\) and \(E_1(x)=\int_x^\infty e^{-t}\,dt/t\),
\[
             L'(D,1)=2\sum_{m\ge1}\frac{a_m(D)}m E_1(mc_0).
\]
Indeed split the Mellin integral of the weight-two form at
\(1/\sqrt N\) and use the negative functional equation. In the
variable \(y\) scaled to split at one, differentiation gives
\(2\log y\) on the upper half, and integration by parts gives this
formula after dividing by the completing factor at one.
The Euler recurrence and Hasse bound give
\(|a_m|\le\#\{l:l\mid m\}\sqrt m\le2m\). Beyond \(M=800000\)
the error is at most \(4e^{-x}/(x(1-e^{-c_0}))<10^{-7}\)
for \(x=(M+1)c_0\). The computed enclosures give
\[
    89.26209<L'(D,1)<89.26210,\qquad
    143.9<\frac{L'(D,1)}{8\Omega H(P_0)}<144.1 .
\]
Thus under the additional input the rank is one and Sha has order
144. The [PARI two-cover basis](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)
has three members, so \(\dim X[2]=2\). The two-primary order is
16 and the alternating perfect pairing forces equal elementary
divisors, proving the type.

The replay retains the three quartic coefficient lists in basis order.
At each displayed prime the twist is trivial, \((-431/v)=-1\)
and the quartics have unit leading coefficient and discriminant.
Their root counts are \((2,2,0),(2,0,2),(0,2,2)\). By
[the branch-point test](HECKE_RANK_ZERO_VISIBILITY.md#the-twist-by-205)
a root gives local zero. The point bit is nonzero precisely when
\([\#D(\mathbb F_v)/2]P_0\ne0\) on reduction, since the two-primary
subgroup is cyclic. Thus the rational vector is \(101\). The
kernel lines are \(100\) and \(010\), independent modulo \(101\).
Here \(e=1,c=3,b=4-2+3+1+1+1+2=10\). The two-prime test uses
\(a=15\), requiring plus depth at least 16, as in the table. ∎

Run from the root with Python 3.12.3, python-flint 0.8.0 (Arb at
112 bits) and PARI/GP 2.15.4, seed one.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_arbitrary_rank_visibility.py

The checker verifies each trace by a second, direct character sum.
It also tests all 64 lifts of each two-row matrix
to residues modulo four and a repeated-row control, and compares
the first 4096 coefficients with the untwisted coefficients times
the character. It computes neither newform spaces at the raised
levels nor points on the partners. The arithmetic bounds and
localization data are separate from the conditional identification
of the group and the general cofactor proof.
