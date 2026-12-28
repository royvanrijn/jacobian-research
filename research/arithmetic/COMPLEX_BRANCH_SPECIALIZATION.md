# Complex specializations of hyperelliptic Jacobians

Fix \(2g+2-r\) distinct points \(B\) of \(\mathbb P^1(\mathbb C)\).
Let \(U_B\) be the open set in \((\mathbb P^1)^r\) of ordered distinct
points off \(B\). Write \(C_t\) for the smooth double cover branched
at \(B\cup\{t_1,\ldots,t_r\}\), \(J_t\) for its principally polarized
Jacobian and \(j_B\) for the map to \(S=\mathcal A_g\). Degrees on the
parameter space are degrees of closures under the Segre embedding.
In a sum of degrees, count each irreducible component once, in its own
dimension. We allow the empty set.

**Theorem B1 (Moving branches).**
For \(g\ge3\) and \(1\le r<g-1\), the locus
\[
 E_B=\{t\in U_B:\operatorname{MT}(H^1(C_t,\mathbb Q))
                         \ne\operatorname{GSp}_{2g}\}
\]
is closed in \(U_B\), proper, and has sum of component degrees at most
\(C(g,r)\), independent of the complex configuration \(B\). The bound
can be taken recursive in \(g,r\), using the period comparison of the
December 11 OpenAI preprint specified below. In particular at most
\(C(g,r)\) proper irreducible subvarieties, of total degree at most
\(C(g,r)\), cover **all nonsimple fibres**. Each is contained in the
inverse image of a proper special subvariety. The cover can include simple fibres
with smaller Mumford–Tate group.

For \(r=1\) this gives
\[
 \#\{t\in\mathbb C:f(t)\ne0,\,
 \operatorname{Jac}(y^2=f(x)(x-t))\text{ is nonsimple}\}
      \le C(g,1)
\]
for every squarefree complex \(f\) of **either** degree \(2g\) or
\(2g+1\). In even degree add infinity to the fixed roots. In odd
degree just take the roots and restrict the moving point to the affine
line. A scalar has no effect over \(\mathbb C\). Collisions give singular
models and are excluded. Even counting all collisions would cost at
most another \(2g+1\). This is the fixed-genus form of
[Ellenberg–Elsholtz–Hall–Kowalski (EEHK), arXiv v1, Question 2](https://arxiv.org/pdf/0804.2166#page=3).
It complements the [genus-two arithmetic bound](UNIFORM_SPLIT_SPECIALIZATION.md).
The absolute bound independent of \(g\) in EEHK does not follow.

**Theorem B2 (Sharp threshold).**
For \(g\ge2\) and \(g-1\le r\le 2g+2\), the points where \(J_t\)
has an elliptic factor up to isogeny are dense in \(U_B\) in the
complex topology, for every \(B\). In particular no finite union of
proper algebraic subvarieties covers them. This part uses no
Zilber–Pink input.

Even below the threshold a positive-dimensional exception can occur. For \(g\ge4,\ r=2\), fix the \(2g\) points
\(\{\pm a_i:1\le i\le g\}\) with distinct nonzero squares. The graph
\((u,-u)\) off collisions has nonsimple Jacobians. The involution
\((x,y)\mapsto(-x,y)\) of the even polynomial model has both signs on
the holomorphic differentials \(x^j\,dx/y\), \(0\le j<g\). Its two
rational projectors give the splitting. This graph has Segre degree two.

## Geometry of the moduli map

We use the usual Siegel description. Special subvarieties include
Hecke translates. They are closed, defined over \(\overline{\mathbb Q}\)
and countable in number, also in products. The smallest special
subvariety containing an irreducible image has dimension equal to
that of the complex flag orbit of its very general Mumford–Tate group.
Indeed lift a very general point to the domain. Its Mumford–Tate
subdomain gives the smallest special through it, and its tangent is
the \((-1,1)\) part of the Lie algebra, also the tangent to the flag
orbit. One avoids all special subvarieties missing the generic point.
For a tuple use the direct sum with the summands marked. The rational
projections are Hodge tensors. Adding the Tate line does not change
the orbit, since the polarization already supplies its character.

For the moduli map, subdata and changes of level see
[Moonen–Oort, §§1.3, 2.2–2.3 and 3.3–3.4](https://webspace.science.uu.nl/~oort0109/ModuliHandbook-moonenoort.pdf#page=6).
For the field assertion one can also use §3.4(b) there. Special points
are algebraic by complex multiplication and dense in each special
subvariety, so its closure descends. Full flag orbit in Siegel space
forces the full group. Indeed the Lie algebra then contains both
off-diagonal symmetric blocks, hence their brackets and all of
\(\mathfrak{sp}\), and the weight gives the scalars.

**Lemma B3 (Every pencil has full monodromy closure).**
On every coordinate line in \(U_B\) with all other points fixed, the
Zariski closure of geometric monodromy on first homology is
\(\operatorname{Sp}_{2g}\). Thus the family is Hodge generic even
when the fixed configuration has automorphisms.

*Proof.* Put one of the \(2g+1\) stationary points at infinity. Work
with the monic affine model and join the variable branch at a base
position to the other \(2g\) finite branches by embedded arcs with
disjoint interiors and distinct tangent rays, ordered around the
common endpoint. The inverse images of the arcs are circles. In a
square-root coordinate at the common endpoint their tangent lines have
angles in a half-turn, in the same order. Orient accordingly. They
meet only there and transversely, so their intersection matrix has
entries \(1\) above the diagonal, up to a common sign. It is
nonsingular in even size. Subtracting consecutive equations in its
kernel forces alternating coordinates and the first equation then
forces zero. Thus their classes \(v_i\) form a rational basis.

A small circuit of one stationary branch along its arc acts by the
square of a Dehn twist about the lifted circle. Indeed, center the two
colliding roots, divide out a local square root of the unit, and the
equation becomes \(zw=c s^2\) for branch difference \(s\) and constant
\(c\ne0\). In the annulus the relation between the two boundary angles
winds twice, with the complement trivialized over the disk. Each
crossing of the annulus adds two signed core circles. This gives
\(1\pm2N_i\) where \(N_i(x)=\langle x,v_i\rangle v_i\).
Changing the model by a quadratic twist does not affect the connected
closure, by passing to a subgroup of index at most two.

Powers give all \(1+zN_i\) in the Zariski closure. Under
\(\mathfrak{sp}(V)\simeq\mathrm{Sym}^2 V\) we get the squares, and
brackets give nonzero multiples of all \(v_iv_j\), since every
pairing is nonzero. This is the full Lie algebra and the symplectic
group is connected. The lifted period image on the universal cover
is therefore Zariski dense in the Lagrangian Grassmannian, since its
closure is monodromy invariant and the complex symplectic group acts
transitively. If the pencil lay in a proper special, its lift would
lie in a countable union of translates of proper algebraic flag orbit
closures. Baire and analytic continuation would put it in just one,
a contradiction. \(\square\)

**Lemma B4 (Codimension).**
Every proper special subvariety of \(S\) has complex codimension
at least \(g-1\). A nonsimple point lies in a special subvariety
of codimension \(a(g-a)\) for some \(1\le a\le g-1\).

*Proof.* For the second assertion take the rational symplectic subspace
of an abelian subvariety of dimension \(a\) and its symplectic orthogonal.
The restricted polarization is nondegenerate. In a rational symplectic
basis this is the block subdomain
\(\mathfrak H_a\times\mathfrak H_{g-a}\) of Siegel space, a rational
translate of the product datum with common similitude. This accounts
for arbitrary isogenies without identifying them with polarized
products. Subtract dimensions from \(N=g(g+1)/2\).

Here is a short argument for all specials. Compare the rank-one
argument in [Jaswal, Lemma 6.1](https://hexagonmath.org/pdf/2612.01646v1#page=29).
At a point of a lifted subdomain take unitary coordinates. Its tangent
\(W\subset\mathrm{Sym}_g(\mathbb C)\) satisfies
\[
 A\overline D C+C\overline D A\in W\qquad(A,C,D\in W)
\]
by bracketing the upper symmetric block with the conjugate lower
block and then another upper block in the Hodge-graded Lie algebra.
If the codimension is less than \(g-1\), the linear equations of
\(W\) cut out fewer than \(g-1\) quadrics on \(\mathbb P^{g-1}\)
under \(v\mapsto vv^t\). They have a common point by the projective
dimension theorem. After a unitary change and scaling, \(ee^t=P\in W\)
for \(e=e_1\).

Let \(L=\{Ae:A\in W\}\), of dimension \(k\ge1\). Taking \(D=P\)
above gives \(\mathrm{Sym}^2 L\subset W\), and \(e\in L\).
For \(u\in L\) take \(D=eu^t+ue^t,\ C=P\) and evaluate the result
at \(e\). This gives \(A\bar u\in L\), since the extra terms are
multiples of \(Ae\) and \(e\). Thus in unitary coordinates adapted to \(L\) all mixed
entries vanish. If \(k<g\) this costs \(k(g-k)\ge g-1\) dimensions.
If \(k=g\), \(W\) is the entire tangent space. Both contradict the
assumption of a proper subdomain of smaller codimension. \(\square\)

## From the degree theorem to parameter bounds

Use [OpenAI, *Effective Zilber–Pink for mixed Shimura varieties*,
December 11, 2026](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L189-L271)
(OAI). The source inspected has Git blob
`dbc7d0fe0e608e510acff02cbca4032bbde378b1`.
For irreducible \(Z\) let \(a(Z)\) be the dimension of its special
closure, and \(\delta(Z)=a(Z)-\dim Z\). An optimum in \(Y\) is an
irreducible relatively closed \(Z\) whose every strict irreducible
relatively closed enlargement in \(Y\) has larger defect.
OAI Theorem 1.1 bounds the degree sum of **all** optima, including
points, by \(F_S(d)\) for irreducible locally closed complex \(Y\)
of degree at most \(d\) in a fixed embedding of \(S\). Its separate
listing theorem has algebraicity requirements.

**Proof of B1 for fixed embedded data.**
Normalize three ordered fixed branches to \(\infty,0,1\). This
preserves the Segre degree. Let \(b\) vary over the remaining
\(h=2g-1-r\) ordered fixed coordinates and fix an algebraic locally
closed embedding \(S\hookrightarrow\mathbb P^n\) over
\(\overline{\mathbb Q}\). Over the collision-free open the equation is
\[
 y^2=x(x-1)\prod_{\nu=1}^h(x-b_\nu)\prod_{\ell=1}^r(x-t_\ell).
 \tag{1}
\]
The Jacobian map is algebraic over \(\overline{\mathbb Q}\) by the
relative Torelli morphism. Let \(D\) be the Segre degree of the closure
of its graph in \((\mathbb P^1)^{h+r}\times\mathbb P^n\). This is
one integer for the whole family, obtainable by Hilbert polynomial
from equations for the graph.

For every \(b\), fixing its coordinates is a linear section on the
Segre variety. The graph over \(U_B\) is exactly the part over this
open, since the original graph was closed over the smooth base.
Thus its closure \(G_b\) has degree at most \(D\), including at
special choices of \(b\). Indeed, successively cut by hyperplanes,
retaining components contained in the next hyperplane unchanged.
Projecting to any subproduct does not increase degree. For dimension
\(d\) and image dimension \(s\), the mixed intersection with \(s\)
retained and \(d-s\) forgotten hyperplanes dominates image degree
and is at most the Segre degree by expansion. Hence the closure
\(Y=\overline{j_B(U_B)}^{\,S}\) has degree at most \(D\).

All fibres have size at most
\[
                    L(g,r)=(2g+2)(2g+1)(2g)\,r!.
\]
By [Serre, Appendix §1, Théorème 1](sources/serre-strong-torelli-2001.pdf)
the polarized Jacobian determines the curve. The hyperelliptic map
is unique up to projectivity, since the canonical map factors through
it followed by the degree \(g-1\) rational normal embedding, as seen
from the differentials above. In a reference branch set choose the
ordered images of the three fixed branches. This determines the
projectivity, hence the residual unordered set, leaving at most
\(r!\) orders. Extra automorphisms can only cause overcounting.
Thus \(Y\) is irreducible of dimension \(r\).

By B3, \(\delta(Y)=N-r\). By B4 any point on a proper special has
defect at most \(N-(g-1)<\delta(Y)\). Enlarge it to a subvariety
of maximal dimension with defect strictly below \(\delta(Y)\).
This is a proper optimum. Conversely a proper optimum has smaller
defect than \(Y\), hence lies in a proper special. Thus the union
of proper optima cuts out precisely the desired locus. In higher
dimension the original point need not itself be optimal.

For a proper optimum \(Z\) of dimension \(s\) intersect \(G_b\) with
\((\mathbb P^1)^r\times\overline Z\). The latter has degree
\(\binom{r+s}{r}r!\deg Z\). The projective Bézout inequality for
components, also for improper intersections, followed by restriction
to the open graph and projection bounds the total degree of the
preimage. In fact the open graph projects isomorphically to \(U_B\).
The preimage is proper by density of the image in \(Y\). Summing gives
the valid bounds
\[
  D\,r!\binom{2r}{r} F_S(D),\qquad
  L(g,1)F_S(D)\quad\text{for the sharper one-variable count}.
 \tag{2}
\]
In the second formula use that each proper optimum is a point.
Neither formula needs generic injectivity.

There is a quantifier issue with treating (2) as an algorithm in
\(g\). OAI §§5, 6.3–6.4, 8 give a recursive bound with **fixed**
presentation data for \(S\). The statement of Theorem 1.1 alone
does not construct those data from \(g\). The following argument
removes this issue by doing the calculation on (1). It does not need
equations for the Torelli map.

## Computing a bound from the two integers

Use defect directly on a parameter variety \(X\) carrying a tuple
of these families. Set
\[
 a(A)=a(j(A)),\qquad \delta_X(A)=a(A)-\dim A
\]
for irreducible \(A\subseteq X\), where \(j\) denotes the tuple
of moduli maps. Use this defect in the definition of optimality
and write \(\sigma(X)\) for the degree sum of the resulting optima
in the parameter coordinates. Dimensions subtracted here are always
**parameter** dimensions. This convention also works for maps with
positive-dimensional fibres.

Let \(R_i\) be the open of tuples \((b,t^1,\ldots,t^i)\) for which
each \((b,t^j)\) satisfies (1) with distinct branches. Different
moving tuples may coincide. Use the \(i\) Jacobians, with no factor
for \(b\) alone, and set \(a=0\) on \(R_0\). All degrees use the
Segre embedding in the individual coordinates. Put \(m=h+1\).

**Lemma B5 (A common section in parameter coordinates).**
For every complex \(b\) one has \(\sigma(U_B)\le\sigma(R_m)\).

*Proof.* We give the adaptation of OAI Lemma 3.2 because \(b\)
need not be a Shimura coordinate. For any projection \(\pi\) retaining
a subtuple of the Jacobians and irreducible constructible \(A\subset D\),
\[
             a(A)-a(\pi A)\le a(D)-a(\pi D).                 \tag{3}
\]
Apply OAI Lemma 2.4 to the two images. Equivalently, lift to the
special domain of \(D\). The difference counts the negative first
Hodge index part of the kernel Lie algebra of the projection.
At a very general point of \(A\) its group inside that domain is
a subgroup, so this dimension can only decrease.

Suppose the optima \(T\) in \(R_m\) are finite. Let \(T_i\) denote
the relative closure of the projection in \(R_i\). For any one \(i\)
and prefix \(z\in R_{i-1}\), the sum of component degrees of the
sections \(T_i(z)\) is at most \(\sum_T\deg T\) by projection and
linear section as above. It suffices to realize any finite nonempty
list of fibre optima as components using **one** \(i,z\).

For every position and every member of the list choose a very general
point in that member, independently. Require each possible prefix
of choices to realize the special dimension of its product over \(b\).
There are finitely many prefixes, and each condition excludes only
countably many proper closed sets in the product of choices. Starting
at \(z_0=b\), choose at step \(i\) a member \(Z_i\) that is a component
of none of the \(T_i(z_{i-1})\), appending its chosen point to get
\(z_i\). Failure gives the required section.

If this succeeds \(m\) times put \(P=\{b\}\times\prod_i Z_i\).
Enlarge \(P\) to \(T\) maximal with defect at most that of \(P\).
Then \(T\) is optimal. Every component \(W_i\) of \(T_i(z_{i-1})\)
containing \(Z_i\) strictly contains it and has dimension at least
\(\dim T_i-\dim T_{i-1}\) by the fibre dimension theorem. Write
\(\Delta_i(D)=a(D_i)-a(D_{i-1})\) for \(D=T,P\). By (3), first
forgetting the last coordinate and then retaining just that coordinate,
\[
\begin{aligned}
 \Delta_i(T)-\Delta_i(P)
 &\ge a(\{z_{i-1}\}\times W_i)-a(\{z_{i-1}\}\times Z_i)\\
 &\ge a(W_i)-a(Z_i)\\
 &\ge 1+\dim T_i-\dim T_{i-1}-\dim Z_i .
\end{aligned}
\]
The first line uses equality for the slice of \(P_i\) since it contains
\(z_i\) and the prefix realizes \(a(P_{i-1})\). The last line uses
optimality in \(U_B\). Summing gives
\(a(T)-a(P)\ge m+\dim T-\dim T_0-\dim P>\dim T-\dim P\)
since \(\dim T_0\le h\), a contradiction. This proves the bound for
every finite list, hence for all optima. \(\square\)

**Proposition B6 (Recursive degree sum on the repeated family).**
Using OAI's finite-precision comparison, one can bound
\(\sigma(R_m)\) recursively from \(g,r\).

*Proof.* The relevant input is the argument of
[OAI §8, Proposition 8.1](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L2943-L3227)
with defect measured by the dimension of the generic flag orbit
minus dimension of the subvariety. We spell out why the use on a
configuration space is legitimate. In §8 the authors choose a canonical
variation on a level cover of a Shimura variety. The identification with
special dimension is the geometric part of that choice. The analytic
input, [§7.6, Theorem 7.6](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L2792-L2863),
is stated for a path-geometric system on level in the sense of §§6.1–6.3
and 7.3, allowing marked sums and a Tate line. In particular the
following use of §8 transfers its proof to a base that need not be Shimura.

On a smooth base with those data take the input \(X\) to be the
whole base. The proof of §8 bounds degree, absolute Chow field degree
and logarithmic Chow height of all algebraic optima. In detail, in
the proof-search setting of §7.2, take the maximum \(u\) of those
sizes, two and the minimum entry bound for integral vectors giving
rational bases of the generic Hodge tensor spaces in the detecting
list in the chosen marking. If it is infinite, the sampling lemmas
8.2–8.3 on an algebraic optimum \(Z\) and Theorem 7.6(ii) give
an algebraic enlargement \(Y\) with
\[
             d_Y+\dim Z\le \dim Y+d_Z,
\]
where \(d\) is flag orbit dimension. Indeed the frame-to-flag image
has dimension at most \(\dim Y+d_Z\) by the tensor equations.
Submersion supplies \(d_Y\) directions and the corrected horizontal
derivatives of the sample supply another \(\dim Z\) independent
directions in that image. These steps use the algebraic charts,
filtered connection, markings and the comparison theorem. They
require no uniformization of the base by a symmetric domain.
Optimality forces \(Y=Z\), so the three Chow sizes are \(u^{o(1)}\)
by the equations of \(Y\) of subpower complexity. Theorem 7.6(i) bounds the remaining
tensor size by \(u^{o(1)}\) as well, a contradiction. Exactly the
increasing test of §8 and Lemma 7.1 then gives one computable bound
on the three Chow sizes from the finite record. In this search
optimality is expressed using the flag dimensions in each realization.
No effectiveness of detecting a Shimura structure is used.

Here are the record and its construction. Take the \(m\) first
cohomologies of (1). Each is already a generator in OAI Definition 6.7
with unit coefficient and relative dimension one. Indeed deleting
the unique infinity section makes the family affine, and restriction
on \(H^1\) is an isomorphism by the residue sequence since the class of
one point generates \(H^2\). This holds in the Betti, de Rham and
étale realizations. The second chart uses \(z=1/x,\ w=y z^{g+1}\)
and \(w^2=z\prod(1-\alpha z)\) over the finite roots \(\alpha\).
This gives a smooth projective compactification with smooth relative
boundary. Apply OAI Proposition 10.1. Use the integral cohomology
lattices with the cup pairing, direct sum and the separate Tate line.
The systems have weight one with Hodge indices \(0,1\) before adjoining
the Tate line. The unit anchor and its endomorphisms are rational
scalars.

The operations below use only the equations of the repeated family
over \(\mathbb Q\). They detail how to supply the promise of OAI §6.3,
where existence of some record for each genus would be insufficient.

1. Compute Betti data by compatible semialgebraic triangulations of the
   compactified pairs and semialgebraic local trivializations over
   cells. For instance, triangulate the base subordinate to a
   semialgebraic triviality partition, and use fibre chains and
   transports along paths in stars in a subdivision. Over a small
   contractible open star the proper smooth family is a topological
   bundle, so restriction in cohomology from its inverse image to a
   fibre is an isomorphism. These restriction maps on stars and
   intersections can be computed instead of finding smooth
   trivializations, using compatible triangulation and ordinary
   simplicial cohomology. In a triangulation of a compactifying
   pair take open stars of barycentres of simplices off the boundary
   subcomplex. These stars cover the open base and lie in it. This computes integral bases,
   cup products, cycles at algebraic sample points and the action on
   a finite list of fundamental group generators. All sets and paths
   can be taken over the real algebraic numbers.
2. Take a connected finite étale cover trivializing this action
   modulo four. One algorithm enumerates finite locally free algebras
   over the affine coordinate ring over \(\overline{\mathbb Q}\),
   testing étaleness, nonemptiness, connectedness and triviality modulo four. Finite
   projective modules can be given by idempotent matrices with
   multiplication and unit, and the tests use polynomial identities,
   elimination and the preceding topology. Existence for the kernel
   of this finite action is Riemann existence and base change as in
   OAI §6.1. Use the number field generated by the equations and
   chosen maps. The dyadic lattices are stable by integral smooth proper
   cohomology. After geometric level the residual arithmetic action
   factors through this field's Galois group. Its kernel costs at most
   \(|\mathrm{GL}_{2gm}(\mathbb Z/4)|\) in extension degree, and a
   further factor two includes \(i\). Only a degree bound is needed.
3. Use explicit de Rham coordinates. On each affine curve the forms
   \(x^j dx/y,\ 0\le j<2g\), suffice. They are regular off infinity.
   At infinity the last \(g\) have distinct even pole orders
   \(2,4,\ldots,2g\). No nonconstant function with only that pole
   has odd order below \(2g+1\), by the affine ring basis \(1,y\)
   over the polynomial ring. Hence no nonzero combination is exact.
   Dimension \(2g\) gives a basis, with the first \(g\) holomorphic.
   For a varying root \(a\), write \(F=(x-a)G\) for the right side
   of (1). The connection in direction \(a\) sends \(p(x)\,dx/y\)
   for constant \(p\) to the class represented by
   \[
     \frac12\left(\frac{p(x)-cG(x)}{x-a}+cG'(x)\right)\frac{dx}{y},
       \qquad c=\frac{p(a)}{G(a)} .
   \]
   Indeed differentiate periods away from ramification and add
   \(c\,d(y/(x-a))\) to cancel the double pole. The expression in
   parentheses is a polynomial of degree at most \(2g-1\).
   This computes all matrices before pulling back to level.
4. Resolve the projective boundary, keeping the smooth open, and
   take the nilpotent-residue extension. Existence follows from
   unipotence on level (OAI Lemma 6.3) and the canonical extension
   for the polarized variation, including extension of the Hodge
   filtration by subbundles (OAI §§6.2, 10.1). Equivalently search
   over projective compactifications with open identification,
   bundle charts, transition matrices, logarithmic connection and
   filtered subbundles over \(\overline{\mathbb Q}\). Smoothness,
   normal crossings in supplied étale charts, nilpotence and the
   identification on the open are finite algebraic tests. Uniqueness
   of the nilpotent lattice and saturation of the filtration identify
   the result. Take finite sector charts with slightly larger charts
   and paths as in §6.2. In étale coordinates use small polydisks with
   algebraic radii and sectors bounded by algebraic rays. Inverse
   branches, inclusion margins and coverage admit real closed field
   tests, so enumeration terminates by compactness. Transport the
   markings from step 1 on these simply connected pieces. No complex
   period equality test enters the record.

Embed the cover by its graph over \(R_m\) with auxiliary projective
coordinates and take Segre degree. Every optimum upstairs is algebraic
over \(\overline{\mathbb Q}\). It is a component of the inverse image
of the special closure of its image, since a strict enlargement there
lowers defect. The maps and special subvarieties descend, and the
orbit dimension agrees with \(a\) as above. Thus the bound just proved
for algebraic optima covers every complex optimum upstairs.

For explicit accounting, for projective ambient dimension \(n'\) and
positive integer bounds \(M,Q,H\) for the three sizes, take
\[
 A=2^{Q+2QH},\quad J=Q^2(2A+1)^{Q+1},\quad
 C(g,r)=(n'+1)M^2(1+J)^{\binom{n'+M}{n'}^{n'+1}}.              \tag{4}
\]
This is the Chow count of OAI Lemma 4.1. Each normalized coefficient
has minimal polynomial with coefficients bounded by \(A\) by the
product formula, so has at most \(J\) possible values. Count arrays
with padding, dimensions and degrees and multiply by the maximum
degree. Downstairs each optimum lifts to an optimum by taking an
irreducible component dominating it. The map is finite surjective,
so any strict enlargement upstairs has strictly larger image dimension
and preserves the defect of its image. Projection does not increase
degree. This proves B6. \(\square\)

*Completion of B1.* By B3 the parameter defect of \(U_B\) is \(N-r\).
The same maximal enlargement argument as for (2), now on \(U_B\),
identifies \(E_B\) with the union of proper parameter optima. B5 and
B6 give (4). The computation is existential in the recursive sense
of OAI §7.2. No feasible running time or algorithm taking arbitrary
complex coefficients and returning individual exceptions is asserted.

## Why the range stops at g minus one

*Proof of B2.* Freeze all but \(g-1\) moving coordinates at any
given configuration. There are now \(g+3\) stationary branches.
Put one at infinity and use \(y^2=F(x)\) with \(F\) monic of degree
\(2g+1\). Work locally with marked cohomology. Write
\[
 V=H^{1,0}(C_t)=\{p(x)\,dx/y:\deg p<g\},\qquad
 \ell_i(p)=p(t_i).
\]
Evaluation at the \(g-1\) distinct moving branches gives \(g-1\)
independent forms on \(V\). The derivative of the period map in
direction \(t_i\), as a symmetric bilinear form on \(V\), is
\[
                          c_i \ell_i^2,\qquad c_i\ne0.          \tag{5}
\]
Indeed differentiate periods with \(x\) fixed along representatives
avoiding the branch points. The resulting second-kind differential
is \(p(x)\,dx/(2(x-t_i)y)\), regular except at the indicated branch.
Put \(x=t_i+z^2,\ G_i=F/(x-t_i)\). Its primitive has principal part
\(-p(t_i)/(z\sqrt{G_i(t_i)})\). Pairing with \(q(x)\,dx/y\)
by the bilinear residue formula gives
\(-2p(t_i)q(t_i)/G_i(t_i)\) up to the fixed nonzero comparison
factor. This computes the derivative modulo \(V\) and proves (5).

Choose \(v\in V\) with all \(\ell_i(v)\ne0\) and with
\(v\) nonorthogonal to the common kernel line of the \(\ell_i\)
in the positive Hodge metric. These conditions avoid finitely many
hyperplanes. Then the \(\ell_i|_{v^\perp}\) are a basis of
\((v^\perp)^*\). The complex line \(\mathbb Cv\) and its conjugate
define a real symplectic plane \(P\) in the marked cohomology.
In Siegel space the locus where this fixed real plane remains a
Hodge substructure is the block domain for \(P\oplus P^\perp\),
with normal space dual to \(\mathbb Cv\otimes v^\perp\).
Restriction of (5) to these mixed entries gives the basis
\(c_i\ell_i(v)\ell_i|_{v^\perp}\). Thus the period map is transverse
and the normal derivative is an isomorphism.

Nearby symplectic planes are carried from \(P\) by smoothly varying
real symplectic changes of basis, by completing local symplectic
frames. Apply the real implicit function theorem to the mixed block
of the period map in these bases. For every plane close enough to
\(P\) there is a nearby parameter making that plane Hodge, tending
to the original parameter as the plane tends to \(P\). Rational
planes are dense by approximating two spanning vectors. For one of
these, the rational summand gives an elliptic factor by the polarized
torus description, taking the dual plane on homology and intersecting
with the lattice. This proves density at the original configuration.
The argument applies also to \(g=2\), with one evaluation. \(\square\)

This is the moving-elliptic-factor version of the period argument
behind the Colombo–Pirola density criterion. Compare
[de Gaay Fortman, Condition 1.1 and Theorem 1.5](https://www.math.ens.psl.eu/~odegaay/realabelianvarieties.pdf#page=2).
For a line that sufficient condition asks for injectivity on
\(\mathbb Cv\otimes V\), of dimension \(g\). At the threshold there
are only \(g-1\) directions. Passing to the mixed block is essential.

## A second proof of finiteness for each pencil

**Corollary B7 (Without effective mixed Zilber–Pink).**
For any fixed \(B\) with \(r=1,\ g\ge3\), there are only finitely
many nonsimple fibres over \(\mathbb C\), using the following
curve results in place of OAI.

*Proof.* The closed moduli curve \(Y\) in \(S\) is Hodge generic
by B3 and is non-complete. Indeed a collision with a finite fixed
branch has infinite transvection monodromy. If the limit were
interior, the coarse moduli map, extended from the smooth parameter
curve by properness in the complete case, would near the puncture
land in a local finite quotient of a ball in Siegel space. The
marked period lift on the universal cover of the punctured disk
stays in one translated ball, whose stabilizer is finite by proper
discontinuity. This contradicts B3's local monodromy calculation.

* If \(Y\) descends to \(\overline{\mathbb Q}\), every intersection
  with a proper special is finite and algebraic since both varieties
  descend and the curve is Hodge generic. Use
  [Manvir Jaswal, v1, Theorem B](https://hexagonmath.org/pdf/2612.01646v1#page=2),
  specifically [Proposition 7.1](https://hexagonmath.org/pdf/2612.01646v1#page=30).
  Its first alternative gives finiteness of the nonsimple points.
  The proof counts conjugates, uses marking orbits at an end and
  concludes by Northcott. The additional zero-free hypothesis in
  Theorem C concerns simple real multiplication cases and is unused.
* Otherwise [Barroero–Dill, Theorem 1.1](https://arxiv.org/pdf/2401.11193#page=2)
  applies with \(K=\mathbb C\) to this irreducible closed curve in
  coarse \(\mathcal A_g\). Their Theorem A.2 and Remark A.3 use the
  simple adjoint group. The union of intersections with specials
  of codimension greater than one is not Zariski dense, hence finite
  on a curve. This covers the nonsimple points by B4.

In both cases pull back by the finite fibre bound above. The
dichotomy concerns the image curve, since transcendental branch
coordinates could come from a change of coordinates on an algebraic
pencil. Neither argument here bounds the number uniformly in the
pencil. \(\square\)

## Scope and review

These are written deductions with the indicated imported theorems.
The fixed-presentation conclusion uses OAI Theorem 1.1 directly.
The recursive dependence on the two integers additionally uses
the general comparison in §7.6 and the proof of §8 on explicit
families. The alternative finiteness proof uses neither of those
inputs. B2 uses just the local period calculation. No external
preprint has been independently verified here. Review should check
in particular the transfer of §8 and construction of its input,
the repeated-family sections, and the real-plane argument at equality.
The absolute EEHK bound as the genus varies remains outside these
results.
