# Prescribed abelian quotients of hyperelliptic Jacobians

Fix a complex abelian variety \(A\) of dimension \(1\le a\le g\), with
\(g\ge2\). A quotient means a surjective homomorphism \(J(C)\to A\)
up to isogeny. Clearing denominators gives an actual surjection, possibly
with disconnected kernel. We impose no polarization or degree constraint.
Write
\[
 N_j=j(j+1)/2,\qquad c=N_g-N_{g-a}=ag-\binom a2.
\]
Let \(B\) be any \(2g+2-r\) distinct stationary branches on the complex
projective line, \(1\le r\le 2g+2\). In the ordered configuration space
\(U_B\) of \(r\) distinct further branches off \(B\), let \(J_t\) denote
the Jacobian of the resulting smooth double cover. Put
\[
 d=\min(r,2g-1),\qquad Q_A=\{t\in U_B:J_t\twoheadrightarrow A\}.
\]
Three labelled branches can be normalized to \(\infty,0,1\), taking
stationary ones first. There are \(d\) free coordinates after normalization.

**The dichotomy.** For every such \(A,B\), if \(d\ge c\) then \(Q_A\) is
complex analytically dense. If \(d<c\) it is contained in a proper closed
algebraic subset of uniformly bounded total Segre degree, using the
December 11 effective Zilber–Pink preprint. The two directions have
different inputs. PQ1–PQ3 are local and independent of that preprint.
PQ4 proves the complementary bound for fixed embedded data and PQ5
gives a recursive version using the period comparison as in B6.

| Target | Required independent branch parameters | Consequence |
| --- | ---: | --- |
| Elliptic, allowed to vary | \(g-1\) | [B1–B2](COMPLEX_BRANCH_SPECIALIZATION.md) |
| Any fixed elliptic curve | \(g\) | Dense from \(r=g\) on |
| Any fixed abelian surface | \(2g-1\) | Dense in the entire hyperelliptic moduli space |
| Any fixed threefold, \(g\ge3\) | \(3g-3\) | Always exceptional, even in full hyperelliptic moduli |

The last conclusion holds for all \(3\le a\le g\) since \(c\) increases
with \(a\). For \(a>g\) a quotient is impossible. In particular three
extra projective coordinates cannot make a threefold attainable densely.
For \(a=2\) this includes products of unrelated elliptic curves, squares,
CM surfaces and simple surfaces, with any polarization.

## Fixing the entire Hodge embedding

Choose a polarization on the rational weight-one structure
\(H_A=H^1(A,\mathbb Q)\), writing its alternating form as \(e_A\).
Use the same positivity convention for cup product \(e\) on
\(H=H^1(C_t,\mathbb Q)\), identified locally by a flat marking.
A rational Hodge injection \(H_A\hookrightarrow H\) is the pullback of a
rational surjection. Indeed the dual map on real homology is complex
linear and onto. Multiplication by a common denominator makes it integral,
so it descends to a surjective map of complex tori, algebraic by Chow's
theorem applied to its graph. Here we identify the first cohomology of
the curve and its Jacobian by Abel–Jacobi. Conversely any surjection gives
an injection. The alternating form induced on its image is nondegenerate
by Hodge positivity. Its pullback need not equal the chosen \(e_A\).

**Theorem PQ1 (Density with a prescribed embedding).**
Suppose \(d\ge c\). In the bundle over \(U_B\) of real symplectic Hodge
embeddings \((H_A,e_A)_{\mathbb R}\hookrightarrow(H,e)_{\mathbb R}\),
the pairs with rational embedding are dense. They can be taken with
surjective normal derivative for the fixed embedding, so its Hodge locus
is smooth locally of codimension \(c\). For surfaces the pullback pencil
can also be required to have no base point and to separate the branch
values on the hyperelliptic line.

*Proof.* Since \(c\le 2g-1\), we have \(a=1\) or \(2\). Freeze all
but \(c\) moving branches near the chosen point. This leaves at least
three stationary labels. Use one at infinity.
Let \(F_A=H_A^{1,0}\), \(V=H^{1,0}\). **Every** complex \(a\)-plane
\(W\subset V\) occurs. Choose a unitary isomorphism \(F_A\to W\)
for the positive Hodge metrics and use its conjugate on \(\bar F_A\).
This defines a real embedding \(u\) preserving the alternating forms,
since they vanish on each type separately and their cross pairings
are determined by the metrics. There is no rationality requirement yet.

In the Lagrangian graph chart at \(V\) a nearby flag is
\(\{v+Zv:v\in V\}\) with \(Z:V\to\bar V\simeq V^*\) symmetric.
For the *fixed map* \(u\) to be Hodge this graph must contain \(W\).
Exactly the entries of \(Z\) with at least one argument in \(W\)
must vanish. Thus the conormal space is
\[
 W\cdot V=\operatorname{im}(W\otimes V\to\operatorname{Sym}^2 V)
          \simeq (W\otimes V)/\bigwedge^2 W,\qquad \dim W\cdot V=c.
 \tag{1}
\]
In particular the symmetric block on \(W\) is imposed as well as the
mixed block. Omitting the former allows the target to move.

Use \(y^2=F(x)\) with \(F\) monic of degree \(2g+1\) and identify
\(V\) with \(\mathbb C[x]_{<g}\) by \(p\mapsto p\,dx/y\). By
[the local residue calculation in B2, (5)](COMPLEX_BRANCH_SPECIALIZATION.md#why-the-range-stops-at-g-minus-one),
the dual normal derivative on (1) is
\[
                 p\cdot q\longmapsto
           (b_i p(t_i)q(t_i))_{1\le i\le c},\qquad b_i\ne0 .
 \tag{2}
\]
The calculation is local at each moving branch, independent of how
many others move. In fact differentiation gives the principal part of
\(p\,dx/(2(x-t_i)y)\). In \(x=t_i+z^2\) its primitive has pole
\(-p(t_i)/(z\sqrt{F'(t_i)})\), giving the stated nonzero multiple of
evaluation by the bilinear residue formula.

* For \(a=1\) choose a generator nonvanishing at the \(g\) chosen
  points. Equation (2) is interpolation in degree at most \(g-1\).
* For \(a=2\) view \(V\) as binary forms of degree \(g-1\).
  Take \(W=\langle P,Q\rangle\) with no common projective zero, for
  instance the two pure powers. A relation \(PR+QS=0\) with \(R,S\in V\)
  forces \((R,S)=\lambda(Q,-P)\) by coprimality and degree. This is
  precisely the exterior relation in (1). Products therefore identify
  (1) with all binary forms of degree \(2g-2\), and evaluation at
  \(2g-1\) distinct finite points is invertible. This includes \(g=2\)
  where \(W=V\).

The required planes form a dense open in their Grassmannian. For a
surface we may also insist that \([P:Q]\) take distinct values on all
\(2g+2\) branch points, including infinity. Each pair excludes a proper
determinantal locus since degree \(g-1\ge1\) separates points.
These conditions are open under simultaneous variation of flag, plane
and branches. Unitary frames over these planes approximate any given
frame, by local orthonormalization.

Fix such a good real embedding \(u\). For a nearby real symplectic
embedding \(u'\), choose smoothly \(S(u')\in\operatorname{Sp}(H_{\mathbb R})\)
with \(S(u')u=u'\) and \(S(u)=1\). Extend the image frame by projecting
a fixed complementary symplectic basis onto its new symplectic orthogonal
and applying symplectic elimination there. In the graph chart apply the
equations of (1) to \(S(u')^{-1}V(t)\). Their real derivative in the
chosen \(c\) complex parameters is invertible by (2). The implicit
function theorem gives a nearby \(t(u')\) tending to the starting point
and making the specified map \(u'\) Hodge. The rank persists, and for
fixed \(u'\) the equations are holomorphic in all branch variables.

Real symplectic embeddings are limits of rational ones. In a rational
symplectic basis of the source, approximate the image vectors by rational
vectors, divide the second vector by its pairing with the first and
project the remaining vectors off that pair. Iterate. The operations
are rational and continuous at the original frame and recover it there.
Taking these approximations for \(u'\) finishes the proof. \(\square\)

Normalization of three ordered branches identifies the full normalized
space with the ordered cover of hyperelliptic moduli. Forgetting the
order is a finite quotient. Density descends, including at curves with
automorphisms. At equality each transverse *marked* solution is isolated
on the normalized slice. The union over rational markings is dense.

The elliptic case allows **any complex analytic submanifold of dimension
at least \(g\)** in the full normalized space, even with no monodromy
hypothesis. Indeed (2) on all \(2g-1\) coordinates identifies the
cotangent space with binary forms of degree \(2g-2\). The kernel \(K\)
of restriction to the submanifold has dimension at most \(g-1\).
A general binary form \(P\) of degree \(g-1\) divides no nonzero
member of \(K\). The incidence \([PR]\in\mathbb P K\) in the product
of two projective spaces of forms has finite fibres over \(\mathbb P K\)
by unique factorization. Its projection to the first factor is closed
of dimension at most \(g-2\), or empty. Hence \(PV\cap K=0\), and
one uses \(g\) independent local directions in the same proof.

## Denominators in the local construction

**Proposition PQ2 (A local approximation bound).**
At a good frame in PQ1, for each sufficiently large integer \(n\) one
can achieve error \(O(n^{-1})\) in the frame and the branch coordinates
with a positive common denominator \(M=O(n^3)\) for a line or
\(M=O(n^7)\) for a plane. Constants depend on the local data.
The resulting integral pullback scales \(e_A\) by \(M^2\).

*Proof.* Round \(n\) times the image of a rational symplectic basis in
integral cohomology coordinates. Write \(X,Y\) for the first rounded pair,
\(k=e(X,Y)=n^2+O(n)\). Replace it by \(X/n,nY/k\). For a surface let
\(Z,T\) be the remaining rounded vectors and put
\[
 R(D)=kD-e(D,Y)X+e(D,X)Y,\quad
 p=k e(Z,T)-e(Z,X)e(T,Y)+e(Z,Y)e(T,X).
\]
Then \(R(D)\) is orthogonal to the first pair and
\(e(R(Z),R(T))=kp\), with \(p=n^4+O(n^3)\).
Use \(R(Z)/(kn),nR(T)/p\) for the second pair. This has pairing
one, the claimed errors, and common denominator dividing \(nkp\)
for all four vectors (\(nk\) for two). Allow a fixed extra integer
for expressing the integral source lattice in the chosen rational basis.
The smooth local solution in PQ1 preserves the error order. \(\square\)

For \(A=E_1\times E_2\) with the direct sum of the elliptic cup forms,
the two induced maps of the curve to the elliptic curves have the same
degree \(M^2\), by integration of pullbacks, and orthogonal pullback
spaces. This works also for \(E_1=E_2\). No optimal exponent or primitive
map is asserted.

## Maps that remain birational after isogenies

**Corollary PQ3 (Every genus on every surface).**
For any abelian surface \(A/\mathbb C\) and every \(g\ge2\), a dense set
in complex hyperelliptic moduli admits a generating map \(f:C\to A\)
which is unramified, satisfies \(f\iota=-f\) for the hyperelliptic
involution, and is birational onto its image after **every** isogeny
out of \(A\). For \(A\) defined over an algebraically closed subfield
\(K\subset\mathbb C\) the curves and maps can be taken over \(K\).

*Proof.* Compose Abel–Jacobi based at a Weierstrass point with the
integral quotient of PQ1. The relation \(x+\iota x\sim2w\) gives
the sign. Pullback of invariant differentials has image \(W\).
The canonical series is the pullback of degree \(g-1\) on the
hyperelliptic line, so the base point condition makes \(df\) nowhere
zero. Translating tangent lines to the origin, the directions at the
Weierstrass points are pairwise distinct by the separation condition.
Both properties persist under any isogeny, whose differential is an
isomorphism.

For one such composite let \(D\) normalize its image. Negation induces
an involution on \(D\) which is nontrivial since the two-torsion is finite.
The map \(C\to D\) is equivariant, and the Weierstrass points of \(C\) go to
distinct fixed points. Indeed two lying above the same point of \(D\)
would give the same tangent direction by the chain rule. If \(h=g(D)\),
Riemann–Hurwitz bounds the number of fixed points by \(2h+2\). Hence
\(h\ge g\), and Riemann–Hurwitz for \(C\to D\) forces degree one.

For the field assertion take a normalized transverse solution. Spread
its ordered curve and map over a finitely generated integral \(K\)-algebra
in \(\mathbb C\), shrinking to keep the smooth family, the marked base
point mapping to zero, and the morphism. This uses only finitely many
equations on affine charts and their gluing identities. On a small
complex neighborhood of this realization the pullback on integral
cohomology is constant in a flat marking by homotopy. The fixed-map
solution is isolated by PQ1, so the normalized branches are constant
there. The maps are then constant as well, since their action on
homology and base value determine them by Abel–Jacobi. The base is
geometrically integral since \(K\) is algebraically closed, and that
neighborhood is Zariski dense after extension to \(\mathbb C\). Thus
specializing at a closed \(K\)-point recovers the same branches and map
over \(K\). \(\square\)

## The marked exceptional locus

Work first in normalized coordinates \(X\), with \(d\) moving and
\(h=2g-1-d\) further fixed entries \(b\) besides \(\infty,0,1\).
Write \(s(Z)\) for the dimension of the smallest special containing
an irreducible image \(Z\) in a product of Siegel spaces modulo level.
We use its description by the generic Mumford–Tate flag orbit, as in
[B3 and its preliminaries](COMPLEX_BRANCH_SPECIALIZATION.md#geometry-of-the-moduli-map).
The defect of a closed irreducible subvariety is special dimension
minus dimension. It is optimal in an ambient variety if all strict
irreducible closed enlargements there have strictly larger defect.

**Theorem PQ4 (Uniform cover and the equality case).**
Using [OpenAI, *Effective Zilber–Pink for mixed Shimura varieties*,
December 11, 2026, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L189-L271),
there is a proper closed algebraic subset \(E\subset X\), of total
Segre degree bounded independently of \(A,b\), with these properties.

* For \(d<c\) it contains every solution. In particular there are
  uniformly finitely many solutions in a pencil.
* For \(d=c\), outside \(E\) the solutions are countable and dense,
  and the isogeny complement of the given quotient, if nonzero, has
  full symplectic derived Mumford–Tate group and no common simple factor
  with \(A\).

Only containment is claimed below threshold. The cover can depend on
the target. A uniform bound for its degree does not give a single
exceptional set working for all targets.

*Proof.* If there is no solution take the empty cover. Otherwise choose
one \(t_*\) and set \(L=J_{t_*}\), \(s_*=s([L])\). The point of
[marking the target as in LT11](LONG_TWO_BRANCHES.md#marking-the-target-in-zilberpink)
is to charge its special dimension on both sides. Marking **one whole
solution** works too and keeps the ambient variety fixed even as \(a\)
varies. Put
\[
 S=\mathcal A_g\times\mathcal A_g,\qquad
 Y=\overline{\{([J_t],[L]):t\in X\}}^{\,S}.
\]
The map has finite fibres by Torelli and the three fixed labels
[as in B1](COMPLEX_BRANCH_SPECIALIZATION.md#from-the-degree-theorem-to-parameter-bounds).
Thus \(\dim Y=d\). We claim
\[
      s(Y)=N_g+s_*,\qquad s([J_t],[L])\le N_{g-a}+s_*
                         \quad(t\in Q_A).                       \tag{3}
\]

For the first equality, continue the marked flags on the universal
cover. They lie in the compact dual of the generic special domain
by continuation of the generic Hodge tensors. By B3 the closure of
the flags contains the entire Lagrangian Grassmannian in the first
coordinate over the given second flag. Indeed the monodromy of even
one coordinate pencil is Zariski dense in the first symplectic group
and acts trivially on the mark. The generic group projects onto
\(\operatorname{MT}(L)\), by minimality of the Mumford–Tate group under
projection. Translating this whole fibre gives the lower bound. The
product of the two special closures gives the reverse bound.

For the inequality write \(H^1(J_t)=U\oplus U^\perp\) with
\(U\simeq H_A\), and identify \(U\) by a rational Hodge isomorphism
with a summand of \(H^1(L)\). Use the respective orthogonal projectors
and this isomorphism as Hodge tensors. On the point domain the flag
on \(U\) is therefore determined by the marked flag, and that on the
complement has at most \(N_{g-a}\) parameters. This argument uses no
matching of induced polarizations or restriction on endomorphisms.

Consequently
\[
 \delta(([J_t],[L]))\le N_{g-a}+s_*
             =\delta(Y)+d-c.                                   \tag{4}
\]
Every point of defect strictly below \(\delta(Y)\) is contained in a
proper optimum, by maximizing dimension among its enlargements with
defect strictly below \(\delta(Y)\). Take \(E\) to be the preimage
of the union of **all** proper optima. The cited Theorem 1.1 (source
blob `dbc7d0fe0e608e510acff02cbca4032bbde378b1`) bounds the sum of
degrees of all optima by \(F_S(D)\) when \(\deg Y\le D\), for fixed
embedded \(S\), even for complex coefficients and without Hodge
genericity of \(Y\) in \(S\). Thus \(E\) is closed and proper by
density of the image in \(Y\). Using just the codimension of the
unmarked splitting would lose the \(N_a\) conditions fixing the target.

In fact take \(D\) to be the Segre degree of the universal graph
over \((b,t_*,t)\) of the pair of Jacobians, in the chosen embedding
of \(S\). Fixing \((b,t_*)\) is a linear section in Segre coordinates,
and projection does not increase degree. This bounds both the degree
of the resulting graph and that of \(Y\) by \(D\). As in B1, (2),
intersect this graph with the product of the parameter space and
each optimum closure, restrict to the open and project. Bézout gives
\[
               \deg_{\rm sum} E\le
             D\,d!\binom{2d}{d} F_S(D).                         \tag{5}
\]
Degrees throughout count the projective closures of distinct irreducible
components in their own dimensions.

For \(d=c\) every solution outside \(E\) realizes equality in (3)
for its point. Its special domain maps to the product of the mark domain
and the full complementary Siegel domain. The other flag is determined,
so the differential is injective and equality makes the image locally
open. In particular the complementary tangent contains every symmetric
block with the mark held still. These blocks and their conjugates
generate the full complementary symplectic Lie algebra by brackets.
A nonzero homomorphism between the complement and \(L\) would persist
as a rational Hodge tensor on this product germ, impossible since the
complementary flag varies freely. Indeed, dualizing with polarizations
if necessary, a fixed nonzero image of a holomorphic vector from the
mark would lie in every nearby Lagrangian. Thus there is no common
simple factor with \(L\), hence none with \(A\).

For countability, each solution lies over a special of dimension at
most \(N_{g-a}+s_*\). Any positive-dimensional component of its
intersection with \(Y\) has defect strictly below \(\delta(Y)\), hence
is covered by proper optima. Only isolated intersections remain outside
\(E\), with countably many specials and finite fibres. Density there
follows from PQ1 and properness of \(E\). \(\square\)

If \(r>d\), the normalization map \(U_B\to X\) is surjective, with
the freely chosen positions of the moving labels in the normalizing
triple as the remaining parameters. The inverse image of \(E\) is proper.
For an explicit degree comparison, each normalized coordinate is a
cross ratio given by a pair of forms of degree at most one in each
moving label. The graph in the Segre embedding has degree at most
\(r!(1+d)^r\). Indeed its parametrizing coordinates have multidegree
at most \(1+d\) in each variable after the Segre product, so this
follows by pulling back \(r\) generic hyperplanes and bounding isolated
solutions by multihomogeneous Bézout. Generic sections avoid the graph
boundary. Intersecting with \((\mathbb P^1)^r\times\overline E\)
and projecting costs at most the additional factor
\(r!\binom{r+d}{r}\) times \(\deg_{\rm sum}E\). Countability at equality
refers to normalized solutions. For full moduli take the finite image
of the normalized cover under forgetting the labels.

## Uniformity from the integers

**Proposition PQ5 (Recursive degree bound).**
With the additional period comparison and the proof transfer of
[B5–B6](COMPLEX_BRANCH_SPECIALIZATION.md#computing-a-bound-from-the-two-integers),
a cover with the conclusions of PQ4 has total degree bounded recursively
in \(g,r\) alone.

*Proof.* Use parameter defect, subtracting parameter dimension throughout.
The normalized family is given by
\[
 y^2=x(x-1)\prod_{j=1}^h(x-b_j)\prod_{j=1}^d(x-t_j).
\]
Take the base \(R_0\) of pairs \((b,t_*)\) of dimension \(h+d=2g-1\)
with the Jacobian at \((b,t_*)\) as mark. For \(R_i\) append
\(i\) further tuples \(t^1,\ldots,t^i\) over the same \(b\), and use
the marked Jacobian and the \(i\) new Jacobians. Impose no disjointness
between tuples. Use \(m=2g\). In a fixed fibre \(X\) use the pair
\(([L],[J_t])\). Equations (3) and (4) hold for this parameter defect.
We may therefore use the union of proper parameter optima in \(X\)
for PQ4. The countability argument uses inverse images of specials in
\(X\) directly.

Write \(\sigma\) for the sum of degrees of parameter optima. We verify
\(\sigma(X)\le\sigma(R_m)\) because the mark matters in the common
section argument. Suppose the latter sum finite. For any finite list
of fibre optima and each position choose points independently very
generally as in B5 so every possible prefix realizes the special
dimension of the corresponding product with the fixed mark.
For each optimum \(T\) in \(R_m\) let \(T_i\) be the relative closure of
its projection to \(R_i\). With the previous prefix \(z\) fixed, try to
choose \(Z_i\) on the list which is a component of none of the sections
\(T_i(z)\), then append its chosen point. Failure gives a common section
and the degree sum bound by projection and linear section.

If this succeeds \(m\) times enlarge
\(P=\{(b,t_*)\}\times\prod_i Z_i\) to a maximal \(T\) of defect at
most \(\delta(P)\). It is optimal. Let \(W_i\) be a component of
\(T_i(z)\) containing \(Z_i\), necessarily strictly. Denote special
dimension with just the mark and one tuple by \(s_L\) and put
\(\Delta_i(D)=s(D_i)-s(D_{i-1})\). By
[OpenAI Lemma 2.4](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/build/main.tex#L763-L807),
\[
\begin{aligned}
 \Delta_i(T)-\Delta_i(P)
 &\ge s(z,W_i)-s(z,Z_i)\\
 &\ge s_L(W_i)-s_L(Z_i)\\
 &\ge 1+\dim T_i-\dim T_{i-1}-\dim Z_i .
\end{aligned}
\]
The first projection forgets the last tuple, with equality for the
product slice by the prefix choice. The second keeps **both the mark
and the last tuple**. The last line uses optimality in the marked fibre
and the dimension theorem for fibres. The initial difference
\(s(T_0)-s(P_0)\) is nonnegative. Summing contradicts
\(s(T)-s(P)\le\dim T-\dim P\) because \(m>\dim T_0\).

Finally \(R_m\) with this variation is exactly the repeated family
in the proof of B6 with \(m+1=2g+1\) copies and \(d\) variables per
copy. Only B5 used a specific repetition count. The construction
of level, marked sum, affine generators, connection, compactification
and finite comparison record in B6 applies verbatim with this count,
including \(h=0\). In particular all copies vary over a rational base
before taking sections. The argument of B6 using the preprint's
Theorem 7.6 and §8 gives a computable bound on \(\sigma(R_m)\) by its
Chow count (4) with these data. Apply the preceding normalization
estimate if required. Neither the coordinates of \(A\) nor a procedure
for finding \(t_*\) is needed as input to the bound. \(\square\)

## Comparison and review

The qualitative density statement has close general antecedents.

* [De Gaay Fortman, Condition 1.1 and Theorem 1.5](https://arxiv.org/pdf/2008.12976#page=2)
  records the Colombo–Pirola criterion. Its exactness condition is
  precisely injectivity on (1). The stated conclusion permits a varying
  abelian subvariety. PQ1 uses the same condition with a fixed source
  Hodge structure and approximates the whole embedding.
  [Lazarsfeld–Martin, Proposition 4.13 and the setup on pp. 32–33](https://www.math.stonybrook.edu/~roblaz/Reprints/Lazarsfeld.Martin.MOA.pdf#page=32)
  single out dense surface planes on components whose surfaces vary in
  three dimensions. On such a dominant component the submersion locus
  maps openly to surface moduli, where any fixed isogeny class is dense
  by rational symplectic approximation.
* [Khelifa–Urbanik, v2, Theorems 1.9 and 3.5](https://arxiv.org/pdf/2303.16179#page=11)
  distinguish admissibility from strict admissibility. In the marked
  variation the diagonal subdatum need not contain the derived group
  acting on the constant summand alone, as required by Definition 3.4.
  This issue disappears for a CM mark. The equality case concerns
  density of the requested incidence, without asserting typicality
  from strict admissibility.
* [Khelifa, v2, Definition 1.9 and Theorem 1.11](https://arxiv.org/pdf/2603.20272#page=4)
  give a route to qualitative density even with a non-CM mark. For the
  pure variation on \(X\) with constant \(H_A\) adjoined, the generic
  domain is \(\mathfrak H_g\times D_A\), by the first argument of (3)
  with \(A\) in place of \(L\). Here \(D_A\) is the mark's Mumford–Tate
  domain. Use the diagonal copy of \(D_A\) on a rational symplectic
  summand and the mark, times \(\mathfrak H_{g-a}\) on the complement.
  This is a subdatum by the direct sum representation with common
  similitude. Indeed the full first symplectic group acts independently
  by the full first tangent and its brackets, and the projection onto
  the mark is surjective. A normal quotient retaining the simple first
  adjoint factor retains period dimension \(d\) and the projected
  subdomain has codimension at most \(c\). A quotient killing that
  factor is filled by the projected subdomain. These are all the
  inequalities in Definition 1.9, since normal Lie ideals in a semisimple
  product are sums of simple ideals. The variation is a polarized
  geometric variation plus a constant one and the Lie algebra has
  weight zero. Rational translates preserve the existence of the
  required rational Hodge injection. Compare also
  [Eterović–Scanlon, Definition 3.2 and Theorem 3.3](https://math.berkeley.edu/~scanlon/papers/Likely_intersections.pdf#page=13)
  on interiors for translates of a homogeneous space. The relevant
  space in the single Siegel domain is a fixed flag times
  \(\mathfrak H_{g-a}\). PQ1 constructs an open set of successful
  translates directly, even near any specified good frame.
* [Gazaki–Love, v3, Theorems 1.3 and 3.2](https://arxiv.org/pdf/2309.06361#page=2)
  obtain infinitely many nonisomorphic curves for infinitely many genera
  for products up to isogeny, with birationality after every isogeny.
  Their discussion following Theorem 1.3 singles out \(g\equiv2\pmod4\).
  PQ3 gives every genus on every surface, including those genera, and
  gives density. It supplies neither their explicit equations nor
  number-field control over a fixed finite extension.

These are written arguments. No priority determination, independent
review or formal verification is claimed. In particular PQ4 imports
the preprint's degree theorem. PQ5 additionally depends on the transfer
of its §8 argument to parameter spaces in B6. The main review points
are the fixed-map normal equations, descent of transverse solutions,
the marked special dimensions and the common section with the mark
retained. There is no numerical evaluation of the recursive bound.
