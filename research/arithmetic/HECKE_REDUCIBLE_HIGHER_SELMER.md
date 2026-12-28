# Higher Selmer groups with reducible two-torsion

Let \(K\) be a number field and \(E,A/K\) elliptic curves. Twist both
by \(d\in K^\times/K^{\times2}\). Write \(D_i(B)=\mathrm{Sel}_{2^i}(B/K)\)
and \(F_i(B)=2^{i-1}D_i(B)\subset D_1(B)\), where the map is **reduction**
of torsion coefficients to \(B[2]\). Put \(f_i=\dim_{\mathbf F_2}F_i\).

**Theorem (Reducible higher separation).**

Suppose \(E[2^k]\simeq A[2^k]\) as Galois modules, \(k\ge2\),
\(V=E[2]\) has a rational nonzero point, and
\(E[2^{k+1}]\not\simeq A[2^{k+1}]\). Then
\[
                   |f_k(E^d)-f_k(A^d)|
\]
is unbounded, even with \(d\) locally square on a prescribed finite set.

**Corollary (Two-power near-companions without an image restriction).**

Over any number field, for \(h\ge1\),
\[
 E,A\text{ are }2^h\text{-Selmer near-companions}
 \quad\Longleftrightarrow\quad E[2^{h+1}]\simeq A[2^{h+1}].
\]
Near-companionship at any \(n\) divisible by \(2^h\) implies the same
isomorphism. In particular this gives the two-power case of
[Mazur–Rubin, Conjecture 7.14](https://arxiv.org/pdf/1203.0620#page=17).

*Deduction.* The converse is [Mazur–Rubin, Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16).
For necessity, near-companionship at \(n\) bounds the differences of
\(\log_2|D_j|\) for \(1\le j\le h\). Indeed the argument on subgroups
killed by two in the [four-torsion test](HECKE_REDUCIBLE_SELMER.md)
works with \(2^j\) in place of two, using the map on points given by
\(n/2^j\) and a torsion error of at most \(2^{2j}\) on each side.
Also \(\log_2|D_j|-\log_2|D_{j-1}|=f_j+O(1)\), with \(D_0=0\).
The kernel of reduction to \(D_1\) is the image of \(D_{j-1}\) by
inclusion, and that inclusion has kernel of size at most four by
the cohomology sequence. Local membership follows from vanishing in
\(H^1(K_v,B)\). Thus every \(f_j\) difference is bounded.
The four-torsion test starts the induction. In the reducible case use
the theorem successively for \(2\le k\le h\). For irreducible \(V\)
use the [full-image](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md) and
[cyclic cubic](HECKE_CYCLIC_CUBIC_SELMER.md) theorems. \(\square\)

This proof uses lower layers. For the [single-height size test and uniform
odd-isogeny theorem](HECKE_ODD_ISOGENY_SELMER.md) see the separate
argument controlling cancellation. Both arguments require review.

For reducible image the auxiliary primes can add Selmer classes. We first prove
that this causes bounded losses in a construction prescribing changes
of pairings. We then choose inertia vectors on which the changes
available at successive levels reflect the endomorphisms still lifting
at that level. In dimension two this algebra can decrease at most twice.

## Moving pairings with bounded losses

All error bounds in this section may depend on the number of steps
and a bound on the dimensions of the varieties, independently of
the primes, the initial Selmer dimensions, the list length and the
number of choices at any step. Call two subspaces close if their
intersection has bounded codimension in both. Forms on close spaces
agree up to bounded error if they agree on such a common subspace,
equivalently their difference there has bounded rank. These conventions
are transitive through a bounded number of operations. The radicals
of forms agreeing this way are close. Indeed restricting a form to
codimension \(c\) omits at most \(c\) equations and \(c\) coordinates.
We use this also for symmetric forms with possibly nonzero diagonal.

For an elliptic curve or a Weil restriction \(C\) below use the binary
alternating form on \(F_i\)
\[
 b_i(x,y)=2^{i-1}\langle u,v\rangle_{\rm CT}
         =\langle u,y\rangle_{\rm CT},\qquad
 x=2^{i-1}u,\quad y=2^{i-1}v,\quad u,v\in D_i .
\]
The product polarisation has a rational symmetric divisor, the sum of
the origins in the factors. By [Morgan, §2.2](https://arxiv.org/pdf/2309.02374)
and [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
the form is well-defined and has radical \(F_{i+1}\), also with rational
torsion. Indeed the pairing on \(D_i\times D_1\) has kernels the
reduction of \(D_{i+1}\) to \(D_i\) and \(F_{i+1}\). The image of
\(D_{i-1}\) in \(D_i\) pairs onto the annihilator of \(F_i\), by the
preceding pairing and finite duality. This is precisely the kernel
of reduction to \(D_1\). Thus a lift annihilating \(F_i\) can be adjusted
to annihilate \(D_1\), proving the claim. In this argument and below
inclusions of coefficient modules need not induce injections.

Fix a set \(P\) of odd good split primes of the original untwisted
curve, now ramified in an initial twist \(B\). Here split means trivial
action on \(V\). For a class \(x\) let \(x_p\) denote evaluation at
the chosen inertia generator at \(p\). Write \(e\) for the binary Weil
pairing. The translations needed on each successive \(F_i(B)\) are
sums of
\[
           e(x_p,g y_q)+e(y_p,g x_q),\qquad p\ne q\in P,            \tag{1}
\]
where \(g\) is any residual group element.

**Lemma (Successive translations up to bounded error).**

For fixed \(s\) there is a tree of choices of length \(s\), with a
realised twist at each leaf by \(s\) fresh prime parameters square
at a prescribed finite set covering all bad, infinite and dyadic
places and \(P\). The first space is close to the initial \(D_1\).
At step \(i\) above any prefix, one can choose any sum (1). The forms
\(b_i\) at descendant leaves agree up to bounded error with a common
reference form for that prefix plus the chosen sum, on close domains
in the fixed residual cohomology. The reference may depend on the prefix.
The next domains are given by radicals up to bounded error.
The assertion holds simultaneously for a finite list of initial curves
with common split primes and common twist parameters, using the same
pairs of primes and the same absolute Galois elements in (1), acting
on the respective residual modules.

*Proof.* We detail the uniformity because the number of branches can
grow with the initial Selmer group. Use finite lists of factors
\[
 C=\operatorname{Res}_{L/K}(B^a)_L,\quad
 W=C[2]=V[\operatorname{Gal}(L/K)]
\]
as in the [finite averaging argument](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#a-finite-averaging-argument-for-all-heights).
Here \(L\) is any compositum of quadratic extensions from earlier
prime parameters or their pair products, all split at \(P\), and
\(a\) is a product of earlier parameters. A parameter has exactly
one odd valuation, at its own fresh prime, and is square on the
protected set at its selection. Protect all old supports on later
choices. Allow each factor its own initial curve \(B\). The pairing on \(W\)
is the sum of the coordinate pairings. Use (1) simultaneously on
the list, replacing \(e\) by this sum and \(g\) by the action of
one common Galois element on the modules. The group of choices is
finite. We prove the assertion for these lists by induction on \(s\).
The bound on the dimensions may double in passing to \(s-1\).
Each new pair field is disjoint from the old fields of its
factor since the defining squareclass has a fresh odd valuation.
Different pairs in a pool need not give independent fields.
The comparisons below always pair two parameters for the same
factor. Across factors we take the joint finite Galois quotient and
record all histories in the colouring. Inertia at a fresh pool prime
fixes every old module, also when the initial curves differ.

**One step.** Choose representatives of bases of the old \(D_1(C)\)
and cochains \(d\gamma=a_1\cup a_2\) for each pair of representatives
using the sum pairing. They exist by Kummer isotropy and Brauer
reciprocity. Use a finite Galois quotient recording all cochains,
modules and cocycles, and protect all ramification. For the summand
(1) use the commutator of inertia at \(p\) and conjugated inertia at
\(q\) with the indicated conjugating element. Both inertia elements
fix the modules. Their commutator kills all cocycles, and the
coboundary identity evaluates \(\gamma\) on it as (1) on the two
inputs. Products of such commutators add the values. They fix the
abelian ray field, so Chebotarev gives a fresh prime with this
Frobenius at a chosen place and a ray-trivial generator, using a
modulus deep enough for local squares and real signs.

The old representatives vanish locally there, so they remain Selmer.
Conversely the new classes with zero inertia there are old, costing at
most \(\dim W\) dimensions. On old classes the change of \(b_1\) is
\(\gamma(\mathrm{Frob})\). Compare
[Morgan, Proposition 3.3, (3.6)](https://arxiv.org/pdf/2309.02374#page=11),
where Frobenius minus one is invertible. Here the vanishing of the
representatives replaces that hypothesis. To check the variation
directly in [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3),
use the same global cochain lifting \(a_1\) to four-torsion on both
sides, identified as groups. Twisting changes its differential by
\(\chi\cup a_1\) in two-torsion, with \(\chi\) the additive twist bit.
The global correction cochain for the cup with \(a_2\) can therefore
be changed by \(\chi\cup\gamma\). At protected places the character
is trivial and local lifts can be identical. Include ramification
of the cochains and division fields in the protection. At other
unramified places the difference factors through the unramified
quotient, of cohomological dimension one. At the fresh prime both
inputs vanish, leaving just the invariant of \(\chi\cup\gamma\),
the ramified bit times the Frobenius value as claimed.

**Comparison.** For two distinct fresh parameters \(p,q\) and a common
later twist, suppressed in the notation, put \(C_p=C^p,C_q=C^q\),
\(R=\operatorname{Res}_{K(\sqrt{pq})/K}(C_p)_{K(\sqrt{pq})}\).
Write \(\pi:R[2]\to C[2]\) for coordinate sum. For \(i\ge2\) and
\(x\in F_i(C_p)\cap F_i(C_q)\), up to a subspace of bounded codimension
there is an \(X\in F_{i-1}(R)\) with
\[
 \pi X=x,\qquad b_{R,i-1}(X,\ker\pi|_{F_{i-1}(R)})=0 .
\]
For two such inputs and lifts,
\[
           (b_{C_p,i}+b_{C_q,i})(x,y)=b_{R,i-1}(X,Y).              \tag{2}
\]
Indeed take paired lifts \(u\) in \(D_i(C_p\times C_q)\)
of \((x,x)\). The isogeny \(\phi(P,Q)=(P+Q,P-Q)\)
to \(R\) kills the diagonal residual reduction. Hence \(\phi u\)
comes from a \(w\in D_{i-1}(R)\). For \(X\) the reduction of \(w\),
the adjoint isogeny gives \((\pi X,\pi X)=(x,x)\) up to the reduction
of the kernel of \(D_{i-1}(C_p\times C_q)\to D_i(C_p\times C_q)\).
Indeed \(\phi^\dagger\phi=[2]\), which factors through reduction then
inclusion. This kernel has bounded order by the cohomology sequence.
All triples \((x,u,w)\) form a subgroup surjecting to the intersection
of the two \(F_i\)'s. Requiring the bounded discrepancy to vanish costs
bounded index in that subgroup, hence in its image. Naturality gives
\(b_{R,i-1}(X,z)=\langle u,\phi^\dagger z\rangle\), proving orthogonality.
Pairing the two images under \(\phi\) and multiplying by \(2^{i-2}\)
gives (2), since inclusion preserves the images in \(\Sha\).
Any two orthogonal lifts differ in the kernel orthogonal to that kernel.

In particular, on changing the \(R\)-form by \(\pi^*\beta\) up to
bounded error, (2) changes by \(\beta\) up to bounded error whenever
the old domains on each side stay close. To verify this, take the
common subspace of the two \(R\)-domains where the formula for the
change holds. Restrict the old orthogonal lifts to it, losing bounded
codimension of inputs. Orthogonality to its kernel persists. Impose
the bounded number of remaining orthogonality tests from the new
kernel and intersect with the new valid input space. The same lifts
now compute both values. These restrictions can all be made on binary
spaces of pairs \((x,X)\).

**Induction.** Choose a finite pool of first parameters \(p\), as
large as needed, with Frobenius trivial on the old modules and old
Selmer cocycles, using the identity also in a suitable ray field.
Thus \(D_1(C_p)\) contains the original \(D_1(C)\) with bounded
codimension. Include every \(C_p\) and every \(R\) for distinct
pool members in one application of the induction hypothesis for
\(s-1\) further parameters. Protect the entire pool. The new lists
have the required form by transitivity of Weil restriction.

Use choices at the first \(s-1\) steps lifting each old translation
to the enlarged list, fixing once and for all one lift of each
summand. They act as requested on every \(C_p\). For each full prefix
of these \(s-1\) choices take the corresponding reference leaf of
the enlarged tree. Colour each pool member by the restrictions of
its \(C_p\) histories through step \(s\) at **all** these reference
leaves to the original \(D_1(C)\), recording intersection domains and
forms there. Only finitely many colours are possible, bounded before
choosing the pool, since the original spaces and old translation choices
are fixed. Each restriction loses bounded codimension by the one-step
bound on \(D_1\) at each fresh parameter. Keep a monochromatic subset
with one member \(p_\eta\) for every possible last old translation
\(\eta\), including zero.

For a fixed prefix, vary only the last choice in the enlarged tree.
One can add zero on every \(C_p\) and simultaneously add
\(\pi^*(\eta+\eta')\) on every \(R\) for \(p_\eta,p_{\eta'}\).
Indeed for each summand of \(\eta\), add the two translations for
a lift of its group element and that lift multiplied by inertia at
\(p_\eta\). Inertia fixes all old modules and flips exactly the new
pairs involving \(p_\eta\). On a flipped pair, identity plus flip is
the diagonal embedding after coordinate sum. This proves the claimed
pullback formula even if the lift itself exchanges the two coordinates.

Use the resulting **same** later twist for every \(p_\eta\) at this
prefix. All earlier \(C_p\) forms agree with their reference values
up to bounded errors. At step \(s\) their domains remain close by
the radical rule. Before the change the two step \(s\) forms for
\(p_0,p_\eta\) agreed on a common space of bounded codimension by
the colouring. By (2) their new difference is \(\eta\) up to bounded
error. Take the new value at \(p_0\) as reference for step \(s\).
For an earlier prefix one can likewise use the reference at a single
fixed member of the monochromatic subset, since all reference
restrictions agree there for each path and the enlarged tree supplies
the earlier translations. Comparisons are pairwise, with a bounded
number of restrictions per path, never an intersection over the pool.
This proves the lemma. \(\square\)

## The obstruction spaces

Fix the common marking through \(2^k\). Work on \(G=G_{K(V)}\) and
let \(W_l\subset\operatorname{End}V\) consist of reductions of Galois
endomorphisms through \(2^l\), \(1\le l\le k\). For such an
endomorphism \(T\), also denoting its binary reduction by \(T\), put
\[
 \partial_l T(g)=
  (\rho_E(g)T\rho_E(g)^{-1}-T)/2^l\bmod 2,\qquad g\in G .
\]
Use any lift of the chosen level-\(l\) matrix. These are functions on
the finite joint image \(\Gamma\) of \(G\) through \(2^{k+1}\) and
are independent of this last lift. They have trace zero. Let
\(\mathcal D_l\) be the subspace obtained with **zero** binary
reduction. Then
\[
 \mathcal D_1=0,\quad
 \mathcal D_{l+1}=\{\partial_l T:T\text{ at level }l\},\quad
 W_{l+1}=\ker(W_l\xrightarrow{\partial_l}
               \operatorname{Map}(\Gamma,\operatorname{End}V)/\mathcal D_l).
                                                                    \tag{3}
\]
Indeed multiply by two for the second identity. For the third, cancel
a reading in \(\mathcal D_l\) by adjusting the endomorphism. The
remaining cocycle factors through the residual group and is a coboundary,
as proved at the end of the [quadratic-field argument](HECKE_REDUCIBLE_SELMER.md#quadratic-two-division-field).
Correct the lift by \(2^l X\). This proves (3) for \(l<k\).
The spaces \(\mathcal D_l\) increase and are stable under multiplication
on either side by \(W_l\), by the product rule with one zero reduction.

Use star for adjoint under \(e\), so \(T^*=T+\operatorname{tr}(T)I\)
in binary dimension two. Every \(W_l\) is a unital algebra stable
under star. Initially \(W_1\) is the full matrix algebra or
\(\langle I,N\rangle\) with \(N=e_{12}\). A strict decrease from
dimension four leaves dimension two or one. Indeed as long as \(W_l\)
is full, the four lifts of a basis span the matrix algebra modulo
\(2^l\), so the action there is scalar. Write the next digit on \(G\)
as scalar plus \(2^l B(g)\), choosing any scalar lift. Then
\(\partial_l T=[B,T]\), and the centraliser of a nonscalar binary
matrix is the plane it spans with \(I\). A further strict decrease
leaves just the scalars. Each decrease adds \(\dim W_l-\dim W_{l+1}\)
dimensions to \(\mathcal D_l\).

At the final step put
\[
       Z=(\rho_A\rho_E^{-1}-I)/2^k\bmod2\quad\text{on }G.
\]
It has trace zero. There is agreement at \(2^{k+1}\) exactly if some
unit \(s\in W_k\) has
\[
                          \partial_k s+Zs\in\mathcal D_k .          \tag{4}
\]
This follows as in (3), using the mixed action
\(T\mapsto\rho_A T\rho_E^{-1}\). An invertible reduction ensures an
invertible lift. The assertion includes all changes of the common
marking.

## The equations on inertia

Use the [reciprocal arrays](HECKE_REDUCIBLE_SELMER.md#realising-the-reciprocal-arrays)
for a list of any \(g_p\in\Gamma\), choosing \(P\) to realise them.
The proof applies with the full division data since earlier inertia
fixes them by good reduction. The initial twist has one extra prime.
Apply the translation lemma with \(s=k-1\), protecting this prime,
\(P\), and the original fixed \(S\). On all twists the inertia map
to \(V^P\) has bounded kernel, since there are only boundedly many
other ramified primes, each adding at most two inertia dimensions
to the old space. The initial inertia image is close to the kernel
of the chosen residual operator. Indeed the column construction gives
the stated lower subspace after imposing the remaining bounded number
of conditions, and the column span has bounded codimension among
classes unramified outside the allowed places. The later parameters
preserve this up to bounded error.

Call the graph step 1, and \(b_{l-1}\) on \(F_{l-1}\) step \(l\)
for \(2\le l\le k\). Use inertia coordinates for forms, restricting
to sections of the inertia map if necessary. Passing to these sections
costs bounded codimension. For a matrix-valued function \(D\) write
\[
             f_{xy}(D)=\sum_{p\in P} e(D(g_p)x_p,y_p).
\]
On a common subspace of bounded codimension at step \(l\ge2\),
for \(T\in W_l\) with a chosen lift, the form \(b=b_{E^d,l-1}\)
satisfies
\[
       b(Tx,y)+b(x,T^*y)=f_{xy}(\partial_l T),\qquad
       b_{A^d,k-1}(x,y)+b_{E^d,k-1}(x,y)=f_{xy}(Z)                 \tag{5}
\]
where the second equation is used at \(l=k\).

Here are details on the domains and noninvertible maps in (5).
Take lifts in \(D_{l-1}\) zero locally on \(S\) and all auxiliary
primes outside \(P\) at which the twist ramifies. This costs bounded
codimension by local finiteness, with uniform bounds at odd auxiliary
primes by local duality and the Euler characteristic. These strict
lifts work for both curves. They are preserved by the level-\(l\)
endomorphism and its adjugate since good unramified conditions are
functorial, and at \(p\in P\) the Kummer representative of inertia
\(x_p\) uses only level \(l\). Indeed it is the coboundary of a
\(2^{l-1}\)-division point of \(x_p\), with ramified inertia acting
by sign. Thus the strict reduction space is \(W_l\)-stable.

Apply [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3)
as in the [common-lift formula](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#the-local-difference-at-every-height).
For the first identity apply the level-\(l\) map to the global
cochain lifting the first input. Its differential pairs with the
second input exactly as before against \(T^*y\), so the same correction
cochain works. Locally compare its action on the Kummer lift with the
Kummer lift of the transformed point, using a matrix lift one digit
higher on the division point. The difference is unramified with
Frobenius value \(\partial_l T(g_p)x_p\), by subtracting the two
coboundary expressions and using trivial residual action at \(p\).
Any correction to match the actual first cocycle is carried along
by the level-\(l\) map. At good unramified places take the transformed
lift itself, and at the excluded places the second class is zero.
The unramified versus inertia pairing gives the first identity.
The same argument between curves with the identity marking gives
the second. It also gives
\(b_A(Tx,y)+b_E(x,T^*y)=f_{xy}(\partial_k T+ZT)\) at the final step.

In applying (5) to a model space stable under \(W_l\), pass to a
common large stable subspace. Intersect the actual strict space and
the model, and impose membership of all translates there for a basis
of \(W_l\). The codimension remains bounded. A section can be made
equivariant on this subspace whenever the model is free on generators
over \(W_l\), by lifting generators and applying a basis of \(W_l\).
More explicitly, discard boundedly many generator dimensions to put
the remaining generators and all translates in the strict image.
Their translates are independent, so lifting just the generators
suffices. For the full ambient \(V^P\) and full matrix algebra, use
copies of the simple column module instead, lifting the first basis
vector with the projector \(e_{11}\) and applying \(e_{21}\).
For the algebra \(\langle I,N\rangle\), \(V\) itself is free on \(e_2\).
A new choice of section changes forms by bounded rank. All statements
below about realising prescribed forms or kernels allow these errors.
At a prefix use any one continuation to read the current reference
coset by (5), then choose the translation. No particular strict lift
has to persist to a new leaf.

### Available translations

On the entire inertia space the symmetric forms satisfying
\(b(Tx,y)=b(x,T^*y)\) for every \(T\in W_1\) are the following,
in the two coordinate groups.
\[
 \begin{array}{c|c}
 W_1 & \text{matrix of the form}\\ \hline
 M_2 & \begin{pmatrix}0&S\\ S&0\end{pmatrix}\\[2pt]
 \langle I,N\rangle & \begin{pmatrix}0&S\\ S&H\end{pmatrix}
 \end{array}                                                       \tag{6}
\]
Here \(S,H\) are symmetric. This follows by testing the matrix units
or \(N\). Formula (1) gives arbitrary off-diagonals of both matrices,
using \(I\) and, when available, the sum of \(I\) and \(I+N\).
An arbitrary diagonal can be matched up to rank one by adding the
outer square of its vector and adjusting the off-diagonal entries.
Thus all (6) are available up to bounded error.

For a family of generators \(x_i=(u_i,v_i)\in V^P\) we will always
make **all** the binary columns \(u_i,v_i\) independent. On copies
\(W x_i\) for any subalgebra \(W\subset W_1\), (6) then gives every
symmetric form satisfying the adjoint rule for \(W\), up to bounded
error. Between two copies such a form is
\[
                      (R,S)\longmapsto\lambda(S^*R),
                         \quad \lambda\in W^\vee .                 \tag{7}
\]
Extend the functional to \(M_2\). The four pairings between the two
pairs of columns in the upper-right matrix of (6) give arbitrary
functionals by nondegeneracy of \(e\), and can be set independently
between different copies. For the diagonal blocks, symmetry requires
\(\lambda(a)=\lambda(a^*)\). For each basis functional of this fixed
subspace a prescribed vector of diagonal bits is accounted for by its
outer square tensored with (7), of bounded rank. Set the off-diagonal
blocks after this adjustment. These observations apply also to
restrictions to subspaces of the copies. If the domain consists of
free copies up to bounded error, (5) determines the form modulo
exactly this freedom. A difference satisfying the adjoint rule on
a large free summand extends by zero on the other copies.

### Choosing moments

Write \(\mathcal L=\operatorname{Map}(\Gamma,M_2(\mathbf F_2))\).
For any finite family of generators prescribe
\(f_{x_i x_j}\in\mathcal L^\vee\) arbitrarily for \(i<j\), with
\(f_{x_j x_i}(D)=f_{x_i x_j}(D^*)\), and set all self functionals
zero. This is possible because evaluations \(e(D(g)a,b)\) span the
dual. For each summand use three separate primes of colour \(g\)
with entries \((a,b),(a,0),(0,b)\) on the two generators and zero
on all others. This cancels both self functionals. Also give each
generator private pairs of identical slots for each \(g\) and each
basis vector, without changing any functionals. They ensure column
independence and detect every nonzero matrix-valued function applied
to a single generator. In particular every column has zero dot
product with every vector depending only on the colour, by the
paired occurrences.

## Reaching the first decrease

At the steps before the first strict decrease \(W_l\to W_{l+1}\)
keep the whole inertia space. In fact (3) gives \(\mathcal D_{l+1}=0\)
and (5) allows the zero form by (6). At step 1 the same assertion
follows directly from the reciprocal arrays. For full \(W_1\) all
readings are scalar, and for quadratic image \(c=t=0\). If there
is no decrease **before** step \(k\), cut down instead to precisely
the copies \(W_1 x_i\) at step 1 and keep them. For full \(W_1\) use
a symmetric scalar array with kernel the span of all \(u_i,v_i\).
For quadratic image use the operator
\(\left(\begin{smallmatrix}L&H\\0&L\end{smallmatrix}\right)\)
with \(L\) symmetric of kernel the span of the \(v_i\), and
\(H v_i=L u_i\) alternating, possible since all \(v_j^t L u_i=0\).
Its kernel is the span of the \(x_i,Nx_i\).

Suppose now the first decrease is at \(l<k\). We show how to obtain
the space of copies \(W_{l+1}x_i\) for arbitrary moments annihilating
\(\mathcal D_{l+1}\), with one exceptional construction described below.
Write \(r\) for the number of generators and \(n=|P|\).

### Initially full algebra

Use \(B(g)\) from (3), and set \(t_p=\operatorname{tr} B(g_p)\).
At this step we may take the operator
\[
             Q=L\otimes I+\operatorname{diag}_p B(g_p),\qquad
             L+L^{\mathsf t}=\operatorname{diag}(t)+tt^{\mathsf t}.
                                                                    \tag{8}
\]
At step 1 this is the reciprocal array. At a higher step pair the
output with the second input by the sum of \(e\). The resulting form
is symmetric up to the term \(tt^{\mathsf t}\otimes e\), and satisfies
(5) since \(Q T+T Q=\operatorname{diag}[B,T]\). Restricting to the
kernel of the \(t\)-sum removes the symmetry error on a stable space.
Thus (6) supplies exactly the required adjustment, up to bounded error.

Impose \(Qx_i=0\). This prescribes \(L\) on the \(2r\) independent
columns spanning a space \(J\). The compatibility for (8) on \(J\)
is precisely \(f_{x_i x_j}([B,T])=0\) for all matrix units \(T\).
Indeed, writing the four entries of \(B\) as diagonal arrays \(a,b,c,a+t\), the equations
for \(L u_i=a u_i+b v_i,\ L v_i=c u_i+(a+t)v_i\) on column pairs
are
\[
 \begin{split}
 u_i^t t_{\rm diag}u_j+u_i^t b v_j+v_i^t b u_j&=0,\\
 v_i^t t_{\rm diag}v_j+v_i^t c u_j+u_i^t c v_j&=0,\\
 u_i^t c u_j+v_i^t b v_j&=0 .
 \end{split}
\]
These are the commutator equations for the two off-diagonal units
and a diagonal unit. They hold by (3). A matrix with prescribed
alternating sum with its transpose and prescribed columns on a
subspace extends whenever compatible there, by completing a basis.

Here is a count ensuring bounded excess nullity. Choose the remaining
symmetric form on the quotient by \(J\) uniformly. On \(J\otimes V\)
the operator has kernel precisely the copies of \(W_{l+1}\), of
dimension \(wr\), \(w=\dim W_{l+1}\). Indeed its value on
\(\sum T_i x_i\) is \(\sum [B,T_i]x_i\), and the private slots separate
these readings. A kernel vector must be orthogonal under the sum of
\(e\) to the image of this \(4r\)-space, since the symmetry error
vanishes on it. For vectors with two independent columns modulo \(J\)
there are therefore at most \(2^{2n-(4-w)r}\) candidates. The chance
of zero is at most \(2^{-2(n-2r)+1}\), since two columns of a random
symmetric form have just one mutual constraint.

For rank one modulo \(J\), first suppose the plane direction is
**not** a common invariant line for the \(B(g)\). In a basis with
this first direction, a candidate is \((u,v)\) with \(v\in J\),
\(u\notin J\). The second equation \(cu=(L+a+t)v\) is fixed on
the right. Include \(4r\) unused slots of each colour, zero on every
generator, so \(c\) has rank at least \(4r\). There are at most
\(2^{n-4r+2r}\) candidates and each has probability at most
\(2^{-(n-2r)}\) by the first equation.

For a common invariant line and \(w=2\), in the same basis \(c=0\).
The second equation on \(v\in J\) is
\((L+a+t)v=0\). Its kernel there is precisely the span of the \(v_i\):
on \(u_i\) its value is \(t_{\rm diag}u_i+b v_i\), independent by
the private slots and nonscalarity. The first equation
\((L+a)u=bv\) has at least \(r\) fixed row constraints on \(u\)
from testing against the \(u_i\), since
\((L+a)^t u_i=t_{\rm diag}u_i+bv_i\). Hence at most \(2^n\) candidates
remain, each with the preceding probability. Summing the expectations
over the three possible directions, rank two and rank zero gives
\(O(2^{wr})\) kernel vectors for some completion, as desired, whenever
\(w=2\) or there is no common invariant line.

**A common line with \(w=1\).** Keep an extra space here. In the
triangular basis \(c=0\) the functions \(t,b\) are independent,
since otherwise all the readings modulo scalars would span at most a
line. Put \(L'=L+a\). Introduce \(r\) more independent columns \(y_i\)
on disjoint private pairs of every colour, with both entries one
in each such pair belonging to \(i\). Use
\[
 L'u_i=bv_i,\qquad L'v_i=t_{\rm diag}v_i,\qquad L'y_i=0 .
\]
Compatibility holds by disjointness and the paired entries of the
new columns. On the enlarged span of dimension \(3r\) the rank of
\(L'\) is \(2r\) by independence of \(t,b\) on the private slots.
That of its transpose is also \(2r\), with images
\(bv_i+t_{\rm diag}u_i,0,t_{\rm diag}y_i\). Outside that span at most
\(2^{n-2r}\) candidates for the kernel satisfy the fixed row tests,
each with probability \(2^{-(n-3r)}\). Some completion therefore has
nullity \(r+O(1)\). The second diagonal block is its transpose up to
rank one. Thus (8) has kernel close to
\[
       X\oplus Y,\qquad X=\langle x_i\rangle,\qquad
       Y=\langle (y_i,0)\rangle .                                  \tag{9}
\]
Indeed these \(2r\) solutions are present and block triangularity
gives the upper bound. All moments on \(Y\times Y\) vanish. This
extra space is allowed only on reaching the scalar algebra.

### Initially quadratic image

Write \(\partial_l N=c I+tN\) when the initial algebra first decreases.
This follows since the reading has trace zero and commutes with \(N\):
apply the product rule to the square of a lift, using Cayley–Hamilton
and its even trace. At step 1 these are exactly \(c,t\) in the
[quadratic array](HECKE_REDUCIBLE_SELMER.md#quadratic-two-division-field).
Write \(C,T_0\) for the corresponding diagonal matrices. At this step
we can take
\[
 Q=\begin{pmatrix}L&H\\ C&L^{\mathsf t}\end{pmatrix},
 \qquad L+L^{\mathsf t}=T_0+tt^{\mathsf t},\qquad H=H^t
                      \text{ alternating}.                       \tag{10}
\]
At step 1 the transpose replacement costs rank one. At higher steps
the form obtained by pairing the output with \(e\) is symmetric and
satisfies (5) for \(N\) up to the \(tt^{\mathsf t}\) term, removed on
the kernel of the \(t\)-sum. Use (6) as for (8).

If \(c\ne0\), prescribe
\(L^t v_i=C u_i,\ H v_i=L u_i\).
The first prescription is compatible by
\(f_{x_i x_j}(cI+tN)=0\), and the second by symmetry of
\(v_i^t L u_j=u_i^t C u_j\) with zero diagonal by the paired slots.
Choose \(L\) uniformly among completions, then \(H\) uniformly.
Writing \(J=\langle v_i\rangle\), a candidate \((u,v)\) with
\(v\notin J\) satisfies the second equation with probability at most
\(2^{-(n-r)}\) and then the first with probability at most
\(2^{-(n-r-1)}\), since the remaining choices are symmetric and
alternating forms on the quotient respectively. For \(v\in J\)
subtract a combination of \(x_i\) to reach \((u',0)\). Now \(Cu'=0\),
so there are at most \(2^{n-r}\) possibilities since \(C\) has rank
at least \(r\). Its restriction to \(J\) is injective by the private
slots. For \(u'\notin J\) the probability of \(Lu'=0\) is at most
\(2^{-(n-r)}\). Multiplying by the \(2^r\) choices subtracted, the
expected kernel size is \(O(2^r)\). Thus we obtain \(X\) up to bounded
error.

If \(c=0\), then \(t\ne0\). Take the extra columns \(y_i\) of (9).
Prescribe \(L^t v_i=0,\ L y_i=0\). This is compatible since
\(v_i^t T_0 v_j=0\), the \(y_i\) have disjoint paired slots and all
\(t\)-sums vanish. On the \(2r\)-span of the \(v_i,y_i\), both \(L\)
and its transpose have rank \(r\), by the private slots with \(t=1\).
As in (9), the expected number of kernel vectors outside this span
is at most \(2^{n-r}2^{-(n-2r)}=2^r\). Choose a completion of nullity
\(r+O(1)\) and prescribe \(H v_i=L u_i\), possible since
\(v_j^t L u_i=0\). This gives (9) by triangularity.

## A second decrease

After a decrease, if the algebra stays unchanged at a step before
\(k\), keep the current free copies by choosing zero. Indeed (3)
puts the readings in the previous obstruction space, killed by the
prescribed moments. For translates use its bimodule property and
\(f_{R x,S y}(D)=f_{xy}(S^*DR)\). Thus (5) and (7) apply. The case
of (9) with extra vectors is treated below.

There can be a second decrease only from a plane
\(W=\langle I,T\rangle\) after starting with the full algebra.
Suppose it occurs at \(l<k\), so \(D=\partial_l T\notin\mathcal D_l\).
Our target generators \(x_i\) have moments annihilating the **final**
\(\mathcal D_k\). Use additional generators \(y_i\) in the same free
construction from the start, with all mutual \(y,y\) moments zero and
\[
 f_{x_i y_j}=\delta_{ij} h,\quad
      h|_{\mathcal D_l}=0,\qquad h(D)=1 .
\]
All these moments are admissible through the preceding steps.
Let \(\lambda=h(T^*D)\). We have \(T^*D=DT\) by applying the
product rule to Cayley–Hamilton on the chosen lift. In particular
\(T^*D\) is self-adjoint.

Use (7) to set both \(b(x_i,x_j)\) and \(b(x_i,T x_j)\) to zero,
and similarly for \(x_i,y_j\) in that order and for \(y_i,y_j\).
This is consistent: on each ordered pair of distinct copies these
are the two free entries, and for a reversed pair within either
family (5) gives zero because \(f(D)=0\) there. On a single copy
all moments are zero so the zero diagonal block is allowed up to
bounded error as in (7). The other entries follow from (5).
In particular \(X\) is in the radical,
\(b(Tx_i,y_j)=\delta_{ij}\), \(b(Tx_i,Ty_j)=\lambda\delta_{ij}\)
and the entire \(W y\)-space pairs to zero with itself. Irrespective
of the \(Tx,Tx\) block the radical is therefore
\[
                  X\oplus Y,\qquad Y=\langle(T+\lambda I)y_i\rangle .
                                                                    \tag{11}
\]
As in (9), all moments on \(Y\times Y\) vanish. The variables in
(11) denote the independent generators before applying \(T+\lambda I\),
which is nonzero even when singular.

## The final rank comparison

We now specify the previously deferred target moments and complete
the proof. The choices depend only on the finite division actions,
and are made before selecting the primes. All auxiliary parameters
come after this selection.

### Scalar algebra

Suppose \(W_k=\mathbf F_2 I\). By (4), \(Z\notin\mathcal D_k\).
Choose even \(r\) arbitrarily large, and make the \(x,x\) moments
zero except on disjoint pairs, on which a functional annihilating
\(\mathcal D_k\) has value one on \(Z\). This makes
\((f_{x_i x_j}(Z))\) an invertible alternating matrix \(J_0\), since
\(Z^*=Z\). On reaching the scalars the model space is \(X\) or
\(X\oplus Y\) as in (9) or (11).

We may prescribe arbitrary alternating entries on \(X\) and arbitrary
entries between \(X\) and \(Y\), while leaving the restriction to
\(Y\) unchanged up to bounded rank. For (9) this follows directly
from the independent columns \(u_i,v_i,y_i\) in (6). For (11) use
(7) on the old plane copies, choosing the functional freely on the
nonzero \(T+\lambda I\) or its adjoint, and using zero on all pairs
of auxiliary copies. For \(X\) alone use independence of its columns.
These choices restrict to any subspace of \(Y\). At every intervening
step kill the form on \(X\) and its cross terms, leaving a radical
close to \(X\oplus Y'\) for some subspace \(Y'\subseteq Y\).
Formally one extends the reference from the common large intersection
to the model by an arbitrary alternating extension. The bounded-error
rule for radicals justifies this after each step.

At step \(k\) let the reference form on \(Y'\) be \(H\), common to
both curves up to bounded error by (5). Split off a nonsingular
summand \(Y_0\) and take a hyperbolic basis there. The discrepancy
on \(X,Y_0\) is some matrix \(M\). Split its columns into the two
halves of that basis, \(M=M_1+M_2\), filling the missing columns with
zero. Prescribe zero on \(X,X\) for \(E\), cross matrix \(M_1\) on
\(X,Y_0\) and zero against the radical of \(H\). Thus the second cross
matrix on \(X,Y_0\) is \(M_2\). Both Schur corrections
\(M_j(H|_{Y_0})^{-1}M_j^t\) vanish, since each half is isotropic for
the inverse matrix. The first rank is \(\dim Y_0\) and the second
at least \(\dim Y_0+r\), already on \(X\oplus Y_0\). This proves
separation by the radical rule, also when the extra space is empty.

### A remaining plane or full matrix algebra

Suppose \(W=W_k\) has dimension two or four. We have reached free
copies \(W x_i\) up to bounded error for any moments killing
\(\mathcal D_k\). Use two families of generators with zero moments
within each family. Between families choose any \(f\in\mathcal L^\vee\)
annihilating \(\mathcal D_k\) on each pair of generators. Suppress
the generators and denote their translates by \(R,S\in W\).

The possible model blocks of the final form on \(E\) and its partner
on \(A\) are
\[
 \begin{split}
   P(R,S)&=\lambda(S^*R)+f(S^*\partial_k R),\\
   P'(R,S)&=P(R,S)+f(S^*ZR),\qquad \lambda\in W^\vee .              \tag{12}
 \end{split}
\]
Indeed use (5) with \(R\) on the first generator and \(S\) on the
second. The unspecified row against the first generator gives the
functional \(\lambda\). Changing the lift of \(R\) has no effect
by the bimodule property, and this also proves linearity. On a
large free summand (5) gives exactly this expression with some
functionals. To be explicit about simultaneous choices, the
inhomogeneous term alone satisfies the whole first identity in (5)
on such blocks by the product rule. Fill the opposite blocks by
transposition, valid since
\(\partial_k(T^*)=(\partial_k T)^*\) modulo \(\mathcal D_k\)
(use the adjugate lift). Set both within-family forms to zero.
Thus the difference from the actual form on the common large
summand satisfies the adjoint rule and extends as in (7).
Consequently (12) can be realised simultaneously with independently
chosen parameters on every cross block, up to a single bounded-rank
error for each entire form. No error is counted per pair.

If one rectangular array of these blocks has unequal ranks on the
two sides, repeat it down a block diagonal with zero entries elsewhere.
The symmetric forms with only cross terms have twice the rectangular
ranks. Their difference in ranks is then unbounded, proving the
theorem. We show that equality for all rectangular arrays contradicts
(4).

We use the rank criterion of [Derksen–Klep–Makam–Volčič, §5.1,
Theorem 5.2](https://arxiv.org/pdf/2109.09418#page=11). Here is a
self-contained finite-field proof of the version needed. Take a basis
of the parameter space in (12), giving lists of matrices \(A_j,B_j\).
Equality for all arrays means equality of the ranks of
\(\sum U_j\otimes A_j\) and \(\sum U_j\otimes B_j\) for all rectangular
coefficient matrices. View each list as maps between two spaces.
For any test list \(C_j:L\to M\), count pairs \(P,Q\) with
\(A_jP=QC_j\), where \(P\) maps \(L\) to the source and \(Q\) maps
\(M\) to the target. On stacking the equations the coefficient
columns for \(Q\) have form \(C\otimes I\) in suitable order.
Eliminate these columns by row operations on \(C\) tensored with
identity. The remaining equations on \(P\) have coefficient matrix
\(\sum U_j\otimes A_j\), by the same stacking. Thus the count is
unchanged on replacing \(A\) by \(B\). The counts of pairs injective
on both spaces also agree, by subtraction over proper quotients of
the test list: the two kernels form a subrepresentation and every
pair factors uniquely through its kernel quotient with an injective
pair there. Induct on total dimension. Testing with \(A\) itself
gives an isomorphism by the identity pair and equality of dimensions.

Hence there are invertible binary linear maps \(L_1,L_2:W\to W\)
with \(P'(L_1 R,L_2 S)=P(R,S)\) for every parameter. The parameters
with \(f=0\) force
\[
                     (L_2 S)^*(L_1 R)=S^*R .
\]
Setting \(S=R=I\) first, and then one at a time, gives
\(L_1 R=sR,\ L_2 S=(s^*)^{-1}S\) for a unit \(s\in W\).
Now take \(R=I,\ S=s^*\) in the equality of blocks. Formula (12)
gives \(f(\partial_k s+Zs)=0\) for every functional killing
\(\mathcal D_k\). This is (4), a contradiction. This finishes the
higher separation theorem. \(\square\)

## Consequences for twists and review boundary

For a nonsquare \(a\), apply [Frengley's Lemma 3.1](https://arxiv.org/pdf/2111.05813#page=6)
with the specified character of \(a\) at modulus \(2^{h+1}\).
Near-companionship is equivalent to an invertible matrix commuting
on its kernel and anticommuting on its other coset. For non-CM
rational curves [Proposition 3.7, Table 3.1](https://arxiv.org/pdf/2111.05813#page=9)
is the corresponding image list. At height one use the
[explicit root and quadratic-field criteria](HECKE_REDUCIBLE_SELMER.md#the-minus-one-twist-and-frengleys-test).
At height two use the eight-rows with the prescribed index-two
intersection. At heights three and four the only listed possible
character is the discriminant, with the respective nonsplit tests
\(G_{55},G_{441}\). At higher heights no nonidentity non-CM twist
survives. For CM the matrix test still applies without using the
non-CM list. For full rational two-torsion the roots \(0,1,5\)
therefore give two-Selmer near-companions which fail at four.

The [binary checker](hecke-slice-profiles/replay/check_reducible_selmer.py)
also checks the commutator identity on 4,096 tuples, (7) for all nine
possible algebras and the two-dimensional Schur correction on all
16 cross matrices. These passed internally with CPython 3.12.3 and
the standard library, running from the repository root.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_reducible_selmer.py
~~~

These checks do not certify the number-field constructions or
uniform rank estimates. The proof is internal. Its key review points are the direct
variation formula with vanishing local inputs, uniformity across the prime
pool, the rational-torsion error in (2), the adjoint identity (5),
the rank-one count and extra spaces (9), (11), and simultaneous
realisation of (12). There is no independent mathematical review,
formalisation, density assertion or claim of priority.
