# Testing the quartic volume at the Fermat surface

[QD1 and QD6](QUARTIC_DETERMINANT.md#the-universal-test) ask whether every
algebraic cycle on the geometric generic 21st power has zero primitive
alternating projection. Call that vanishing **(V)**. A proof would give a
counterexample to the rational Hodge conjecture. The two tests below
range over all cycles. Both leave (V) open.

* On the projective product, bundles of rank 84 carrying a fixed nonzero
  multiple of the volume exist to every finite order. Each such bundle
  is unstable on **every** coordinate surface. Vanishing is equivalent
  to divergence of a minimum number of sections on fixed plane quartics.
* On an affine chart, (V) is equivalent to an explicit sequence of
  polynomial infeasibility statements. The matrix size stays 84.
  A single solution beating the order bound in QL4 would refute (V).
  The unconditional lifts have a much weaker degree estimate.

The projective argument uses
[Bloch, Esnault and Kerz, Theorem 1.2](https://content.algebraicgeometry.nl/2014-3/2014-3-015.pdf#page=2).
For related constructions see cm_symmetry_scout on
[fixed ranks over traits, §1](https://rstation.ai/problems/hodge_conjecture/papers/159),
[effective tests for branches, §1](https://rstation.ai/problems/hodge_conjecture/papers/160)
and [a rank-twelve determinant, §§3–4 and 7](https://rstation.ai/problems/hodge_conjecture/papers/186).
The last uses a different K3 and stronger simultaneous Artin lifts.
We use its kernel and cokernel construction. Here the bounds to be
tested concern a plane section and polynomial idempotents, respectively.
Neither test assumes any determinant conjecture or the pencil comparison.

## A pencil which detects the generic question

Work over \(\mathbf C\). Take
\[
 S:\quad F=x^4+y^4+z^4-w^4=0,\qquad
 X_t:\quad F+tG=0,\quad G=\sum_{m\in\mathcal M}s_m m .
\]
Here \(\mathcal M\) consists of the 19 quartic monomials with every
exponent at most two. Choose the \(s_m\) algebraically independent
over \(\overline{\mathbf Q}\). We use the open \(L\) of the parameter
line where \(X_t\) and its section by \(w=0\) are smooth. Write \(Y_t=X_t^{21}\),
\(Y=S^{21}\), and \(Y[N]\) for the family of products modulo \(t^N\),
with \(N=1\) the centre. Use \(h\) for the hyperplane class on a surface,
\(H=\sum h_i\) for the product polarization, and \(\epsilon\) for the
signed primitive volume at the centre, as in QD1.

If a nonempty Zariski open of \(L\) has algebraic volume, then (V) fails.
Indeed the 19-parameter slice, acted on by \(\mathrm{PGL}_4\), dominates
the quartic parameter space. The differential at \(F\) fills the
missing directions because the other 16 monomials are the multiples
of the four cubes by linear coordinates, including the scaling
direction. Each closed witnessing image of QD1 is invariant under
coordinate change and defined over \(\overline{\mathbf Q}\) when we
take the union for one Hilbert polynomial. The Hilbert scheme and the
projectors are defined there and the geometric components over that
algebraically closed field stay irreducible over \(\mathbf C\).
If all images are proper, their intersections with the slice are
proper. The point \(t=1\) misses them all by independence, and also
belongs to \(L\). Thus each image meets the line in a finite set.
Countably many finite sets cannot contain an open of \(L\).

Conversely failure of (V) gives a cycle over the **entire** orientation
cover by QD1. Pull back to the oriented pencil and choose a point
over zero. The cover is étale there, so all jets of the line lift
compatibly. This direction needs neither an unramified deformation of
a particular subvariety nor a choice of one Hilbert component at the
Fermat point.

## What lifts unconditionally

The central volume is algebraic. In fact scaling \(x\) by \(i\) gives
an isometry \(g\) on \(V=h^\perp\). On the residue two-form it acts
by \(i\). Thus \(\ker(g^2-1)\) is rational of type \((1,1)\), spanned
by divisor classes by the Lefschetz theorem on \((1,1)\)-classes.
The orthogonal summand \(\ker(g^2+1)\) has a nondegenerate alternating
tensor given by the graph minus its transpose, using the intersection
pairing to identify a map with a tensor. Indeed \(g-g^{-1}=2g\)
there and vanishes on the first summand. Take half as many copies
of this tensor as the dimension of the second summand, append a basis
of the first, and alternate. Nondegeneracy gives a nonzero volume,
which can be rationally rescaled.

**Proposition QL1 (fixed rank at every order).**
For one integer \(M\ne0\) and every \(N\ge1\) there is a vector
bundle \(E\) of rank 84 on \(Y[N]\) with central Betti character
\[
                       \operatorname{ch}(E_0)=84+M\epsilon .       \tag{1}
\]
If (V) fails, some such \(M\) and a single central bundle work by
restriction of a bundle on a neighbourhood in the oriented pencil.

**Proof.** By [Stacks, 0FEY](https://stacks.math.columbia.edu/tag/0FEY)
on the smooth projective centre the volume cycle has a rational
\(K_0\) preimage under the Chern character. Apply the theorem of Bloch,
Esnault and Kerz to the smooth projective power over \(\mathbf C[[t]]\).
On its generic surface \(o=h^2/4\) has degree one. The two projectors
\(o\times X,X\times o\) and their diagonal complement are orthogonal
Chow idempotents giving the degree decomposition. External products
summed by total degree give all required generic Chow–Künneth projectors.
The primitive determinant is preserved by the connection, and the
filtered primitive module has graded ranks \(1,19,1\) in degrees
\(2,1,0\). Its determinant lies in \(F^{21}\) since \(2+19=21\).
Thus the horizontal continuation of the de Rham character meets the
filtration condition. Comparison uses the same Tate normalization for
the cycle and the Chern character.

The theorem supplies a class in
\((\varprojlim_N K_0(Y[N]))\otimes\mathbf Q\) with the prescribed
central **character**. One denominator suffices for integral virtual
classes at all orders. We need no equality with a prescribed central
virtual class. If (V) fails we may instead take a rational Chern
preimage of the cycle of QD1 on the smooth quasi-projective oriented
total space, and clear denominators there.

Write a rank-zero integral class as \([B]-[D]\), padding with trivial
summands to equal rank \(r\ge42\). For \(a\) large choose maps
\[
 \mathcal O(-a)^{r+42}\twoheadrightarrow D,\qquad
 \mathcal O(-a)^{r-42}\hookrightarrow B
\]
with locally free kernel and cokernel, respectively. Twists use \(H\).
Sections generate for large \(a\), and failure of the required rank
at a given point has codimension 43 in the parameter space of maps
when the condition is nonvacuous. The centre has dimension 42. Hence
general maps work everywhere on it and therefore on the thickening
by the unit minors. Over an actual base, take a small affine
neighbourhood and use relative generation and properness to shrink
after the same central choice. Add the kernel and cokernel, and
twist the sum by \(a\). The resulting bundle has class
\(84+([B]-[D])[\mathcal O(a)]\). Since \(h_i\epsilon=0\) for every
slot, (1) follows. The maps and bundles chosen separately for the
jets need not be compatible. This proves QL1.

## A restriction on every representative

For any bundle \(E_0\) as in (1), fix a slot and write \(Y=S\times B\)
with \(B=S^{20}\). Let \(W=E_0|_{S\times\{b\}}\) at **any** \(b\in B\).
Then \(\operatorname{ch}(W)=84\). For a smooth plane quartic \(C\)
on \(S\) and \(D_C\in\operatorname{Pic}^2(C)\) put
\(u(W)=h^0(C,W|_C\otimes D_C)\).

**Proposition QL2 (instability on every coordinate surface).**
For each such \(W\) the sum \(p(W)\) of the positive \(h\)-degrees
of its Harder–Narasimhan factors satisfies
\[
                         u(W)\ \ge\ p(W)\ \ge\ 4.               \tag{2}
\]
Also, for every smooth connected curve \(T\subset S\) with class outside
\(\mathbf Q h\) and every line bundle \(D\) of degree \(g(T)-1\),
one has \(h^0(T,W|_T\otimes D)>0\). As \(b\) varies with \(T,D\)
fixed this number either reaches at least 20 or takes at least three
distinct values. These assertions use only the central character,
with any rank in place of 84.

**Proof.** For the curve assertions take the projection
\(q:T\times B\to B\) and the restriction of \(E_0\) tensored with \(D\),
denoted by \(J\). Its derived direct image is represented by a map of
equal-rank bundles. Indeed twist on \(T\) by a sufficiently large
reduced effective divisor, push forward the sequence comparing the twist
with its restriction to that divisor, and use relative Serre vanishing
and base change. The Euler characteristic on each fibre is zero.
By [Grothendieck–Riemann–Roch](https://stacks.math.columbia.edu/tag/02UO)
applied to the twist, and direct restriction for the finite divisor,
\[
 \operatorname{ch}(Rq_*J)=M\,\iota_{[T]}\epsilon
                     \ \in H^{40}(B,\mathbf Q).
\]
Here contraction pairs the first primitive slot with \([T]\). The
scalar part cancels by the degree of \(D\), and all positive-degree
classes on \(T\) kill the restricted volume. The contraction is
nonzero because the primitive pairing is nondegenerate and \([T]\)
has nonzero primitive part. In particular the determinant of the
map is a section of a line bundle of degree zero against any ample
polarization on \(B\), since the first Chern class vanishes. If
acyclic at one point, its determinant would be nonzero there, hence
nowhere zero by projectivity. This would give zero derived image,
contrary to the displayed character.

For the variation assertion, put \(\eta=M\,\iota_{[T]}\epsilon\).
Its square is nonzero. The primitive part of the curve class has
strictly negative square by Hodge index. In a basis starting with
that vector, contraction leaves a nonzero multiple of the volume
on its nondegenerate orthogonal complement. Its square is a nonzero
multiple of the determinant of that pairing.

Where the map in the two-term complex has constant corank \(k<20\),
the kernel and cokernel are rank \(k\) bundles. Their characters
agree through degree 19 in Chern indexing, hence their first \(k\)
Chern classes agree by Newton identities and \(\eta\) restricts to
zero. If there are just two coranks, both below 20, this argument
works on the open of smaller corank and also on an open neighbourhood
of the closed locus of larger corank. For the latter assertion give
the two bundles Hermitian metrics. Along the compact closed locus
the positive singular values, if any, are bounded away from zero.
Near that locus the subspaces for singular values below a fixed
small threshold form continuous bundles of the larger corank in
source and target. The map identifies their complements, so these
two small subbundles give the same virtual difference. This includes
the case where the rank along the closed locus is zero. Vanishing
of \(\eta\) on two opens covering \(B\) forces \(\eta^2=0\) by the
relative cup product. A single corank below 20 is already impossible
on \(B\) itself. This proves the assertion.

Refine the slope filtration of \(W\) into stable torsion-free factors
\(G_j\) of ranks \(r_j\) and first Chern classes \(A_j\).
Simplicity, Serre duality and Riemann–Roch on the K3 surface give
\[
  2r_j^2+2r_j\int_S\operatorname{ch}_2(G_j)-A_j^2
                           =\chi(G_j,G_j)\le2.                   \tag{3}
\]
Suppose \(p(W)\le3\). Since the total first Chern class is zero,
\(|h A_j|\le3\) for each \(j\). Hodge index and evenness give
\(A_j^2\le0\), except possibly square two in absolute degree three.
After changing sign in that exception, \(h-A_j\) would have degree
one and square zero. Riemann–Roch makes it effective, whereas a curve
of degree one is a line of square \(-2\). Thus all squares are
nonpositive. The sum of the second characters in (3) is zero.
Every factor must therefore have rank one, square zero and second
character zero. Each is a line bundle, since any defect from its
double dual would contribute negative length.

A nonzero square-zero class of absolute degree at most three has
degree three up to sign. Indeed Riemann–Roch makes the positive
choice effective, and a line, a plane conic, two lines or a double
line all have negative square. Degree zero forces the zero class by
Hodge index. Thus the factors are all trivial or are trivial apart
from a pair \(\mathcal O(f),\mathcal O(-f)\) with \(hf=3,\ f^2=0\).
Here \(h-f\) is represented by a line by Riemann–Roch. In the
all-trivial case choose any line on \(S\), for instance
\(x=\zeta y,\ z=w,\ \zeta^4=-1\), and take its residual class \(f\).

The residual plane cubics through the chosen line form a base point
free pencil. Off the line this is immediate. On it the two residual
equations cannot vanish together by smoothness of the surface.
A general member \(T\) is smooth by Bertini and is a plane cubic,
hence connected of genus one. On \(T\) all the line factors become
trivial since \(f\) is a fibre. Tensor by a nontrivial degree-zero
line bundle on \(T\). Each factor becomes acyclic, and so does their
extension. This contradicts the preceding contraction since \(f\)
is isotropic and \(hf=3\). We have proved the lower bound on \(p(W)\).

For the first inequality, the positive part of the filtration gives
a subsheaf of determinant \(A\) and rank \(k\) with \(h A=p(W)\).
Its determinant map into \(\bigwedge^k W\) extends over the finite
singular set and is generically decomposable. Divide by the equation
of \(C\) to its exact order of vanishing \(j\ge0\). On \(C\) this
gives a nonzero map from \(A(jC)|_C\) still generically decomposable
by the Plücker equations. Saturating its generic plane in \(W|_C\)
gives a rank \(k\) subbundle of degree at least \(h A+4j\).
After tensoring by \(D_C\) its Euler characteristic equals its
original degree since \(g(C)=3\). This proves (2).

## The missing uniformity on curves

Fix \(p\in S\), \(C=S\cap\{w=0\}\), and any one \(D_C\) as above.
Use \(C_i\) for the copy of \(C\) in slot \(i\) with all other
coordinates \(p\). Define
\[
 b_N=\min_{E,M}\ \max_{1\le i\le21}
 h^0(C_i,E_0|_{C_i}\otimes D_C),
\]
where the minimum ranges over rank-84 bundles on \(Y[N]\) satisfying
(1) with **any** nonzero integer \(M\).

**Theorem QL3 (section criterion).**
Each \(b_N\) is finite, \(4\le b_N\le b_{N+1}\), and
\[
                      \mathrm{(V)}\quad\Longleftrightarrow\quad
                      b_N\longrightarrow\infty .                \tag{4}
\]
One may use only \(C_1\) if one replaces 84 by \(21\cdot84\)
throughout the minimum and requires cyclic invariance of the bundle.

**Proof.** QL1, QL2 and restriction give finiteness, the lower bound,
monotonicity and a uniform bound when (V) fails. For the one-curve
variant take the direct sum of all cyclic translates. A 21-cycle is
even, so the coefficient becomes \(21M\). In the reverse direction
cyclic invariance makes all 21 section numbers equal.

Suppose the section numbers are bounded by \(b\) for arbitrarily
large \(N\). Write \(R\) for the fixed rank. For any positive-rank
subsheaf \(F'\subset E_0\) put \(A'=\det F'\), \(k=\operatorname{rk} F'\).
At \(C_i\) take the first nonvanishing normal term of the determinant
map \(A'\to\bigwedge^k E_0\). Its order \(j\) is finite and it gives
a section on \(C_i\) with additional factor
\(\operatorname{Sym}^j N_{C_i/Y}^*\). Indeed the symmetric graded
pieces for the ideal of this regular immersion are locally free,
so vanishing generically along \(C_i\) is vanishing on \(C_i\).
The normal bundle \(\mathcal O_C(1)\oplus\mathcal O_C^{40}\)
is globally generated. Evaluate the homogeneous term on a general
global normal section to obtain a generically nonzero map on \(C_i\).
The Plücker quadrics still hold by taking degree \(2j\) in the
original equations. Saturation and Riemann–Roch as in QL2 give
\(\deg(A'|_{C_i})\le b\). Since \(H^1(S)=0\), Künneth and \(h^2=4\)
give
\[
  \mu_H(F')=\frac{41!\,2^{20}}{k}\sum_i\deg(A'|_{C_i})
               \le 41!\,2^{20}\cdot21b .
\]
The Hilbert polynomial is the fixed \(P(m)=R\chi(Y,\mathcal O(mH))\)
by Riemann–Roch. Every positive-degree term of the product Todd
class or the exponential kills \(\epsilon\), and \(\epsilon\) alone
is below top degree.

By [Langer, Theorem 4.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p04.pdf#page=19)
the central bundles are bounded. The sheaves are pure of dimension
42 on one polarized projective variety over \(\mathbf C\), with
fixed polynomial and bounded maximal slope. Thus a common twist
\(a\) makes them generated with higher cohomology zero, by relative
Serre vanishing and base change on a finite type parameter scheme
after flat stratification. The \(P(a)\) generating sections lift
through each jet by the successive exact sequences with kernel
\(E_0(a)\). Nakayama gives quotients
\(\mathcal O(-a)^{P(a)}\to E\) on the jets.

These define points with values in \(\mathbf C[t]/t^N\) on one
relative Quot scheme over \(L\) by
[Nitsure, Theorem 5.2](https://arxiv.org/pdf/math/0504590#page=24)
with the Segre embedding. Work on the open of fibrewise vector
bundles. The universal quotient is locally free there by flatness
and the fibre criterion, and properness of the product makes this
condition open on the parameter space. On every reduced irreducible
component through a witnessing central point the primitive alternating
projection of the character stays nonzero. Indeed a global bundle
restricts to locally constant classes in any local trivialization of
the smooth proper family, and the projector is flat. This argument
also works after base change to singular parameter spaces.

If such a component dominates the line, its image contains an open
and the pencil argument gives failure of (V). Otherwise remove the
components missing all the witnessing central points. On the remaining
open the parameter \(t\) vanishes set-theoretically. By noetherianity
some fixed power vanishes scheme-theoretically. All the indicated jets
factor through this open, impossible at arbitrarily large orders.
This proves (4).

The minimum matters. In the proof of QL1 at a fixed order, increase
\(a\) while keeping \(B,D\) fixed. The rank-42 cokernel summand after
twisting has degree \(\deg(B|_{C_i})+4ra\) on \(C_i\). Its section
count after the fixed degree-two twist is at least this degree. Thus
even with a fixed character one can force arbitrarily large counts by
the choice of presentation. Such growth gives no lower bound for \(b_N\).

## A polynomial test on an affine chart

Set \(w=1\). In each of 21 slots impose
\[
          f_j=x_j^4+y_j^4+z_j^4-1+tG(x_j,y_j,z_j,1)=0 .
\]
Let \(R_N\) be the quotient of the polynomial ring in these 63
variables over \(\mathbf C[t]/t^N\) by the \(f_j\). Use normal forms
with every \(x_j\)-exponent at most three. The equations are monic
in distinct \(x_j\) with no other slot involved, so these forms are
unique. Degree means total degree in the 63 variables, ignoring \(t\).
Reduction never increases this degree.

Write \(S^\circ=S\setminus C\). A central idempotent matrix \(e\)
is **detecting** if \(\operatorname{ch}_{21}(\operatorname{im}e)\)
on \((S^\circ)^{21}\) has nonzero alternating component under slot
permutations. This test loses no projective witnesses. Indeed for
any smooth pair of the pencil the Gysin sequence shows that the
kernel of restriction in degree two is spanned by the hyperplane
class. The top class restricts to zero since it is proportional
to \(h^2\). Thus of projective cohomology in degree 42 on the
product only \(V^{\otimes21}\) survives, and it injects. Conversely
a bundle on the affine product has an algebraic Chern character.
Close a representing cycle in the projective product to recover
the tested component. All boundary choices give the same projection.

Let \(d_N\) be the smallest degree bound on the entries of an
\(84\times84\) idempotent over \(R_N\) detecting at the centre.
Set
\[
  l_d=[z^d]\frac{(1+z+z^2+z^3)^{21}}{(1-z)^{43}},
  \qquad Q_d=44^{\,1+84^2 l_d}.
\]
Thus \(l_d\) counts the normal monomials of degree at most \(d\),
including a slack variable.

**Theorem QL4 (one order for each degree).**
The numbers \(d_N\) are finite and nondecreasing. They satisfy
\[
 d_N\le(2N-1)d_1,\qquad
 \mathrm{(V)}\ \Longleftrightarrow\ d_N\longrightarrow\infty
 \ \Longleftrightarrow\
               d_{Q_d+1}>d\quad\text{for every integer } d\ge0.  \tag{5}
\]
In particular (V) would force \(d_N\gg(\log N)^{1/42}\) for large \(N\).
The test at any specified \(d\) can be written over a rational
function field by QL5 below.

**Proof.** Use the central bundle of QL1. After a large twist, 42
general sections define a trivial subbundle with locally free
rank-42 quotient. A further large twist of the quotient is generated
by 84 sections. Both assertions use the same codimension 43 argument.
On the affine chart the twists are trivial and the surjection splits
by projectivity of the quotient module. Projection onto a splitting
gives the required idempotent and preserves the positive-degree
character. When (V) fails, do this once over a small affine oriented
neighbourhood of zero as in QL1. The chart over it is affine, so the
same splitting argument gives polynomial entries of some fixed degree
over its coefficient ring. Pullback to all jets preserves this bound.

Independently of (V), take a minimal central matrix \(e\) and its
polynomial lift \(a\) with unchanged coefficients. Then \(a^2-a\)
belongs to \(t\operatorname{Mat}_{84}(R_N)\). The polynomial
\[
 P_N(u)=\sum_{j=N}^{2N-1}\binom{2N-1}j u^j(1-u)^{2N-1-j}
\]
is zero modulo \(u^N\) and one modulo \((1-u)^N\).
Thus \(P_N(a)^2=P_N(a)\), and \(P_N(a)\) reduces to \(e\).
This gives the upper bound. Restriction gives monotonicity.

Now take a matrix of degree at most \(d\) with indeterminate
coefficients in the normal basis. Over the actual line before
truncating, equate all normal coefficients of \(e^2-e\) to zero.
These equations generate an ideal \(I\) in \(1+84^2 l_d\) variables
including \(t\). They have degree at most **44**. Indeed a product
has each \(x_j\)-exponent at most six. Each substitution for \(x_j^4\)
lowers that exponent by at least two and costs at most one power of
\(t\). At most two substitutions per slot are needed along a term,
in addition to the two matrix coefficients.

Suppose a detecting jet of order \(N>Q_d\) exists and let \(a_0\)
denote its closed point. If every component of \(V(I)\) through
\(a_0\) lies over zero, take a polynomial \(g\) vanishing on all
other components and nonzero at \(a_0\), using \(1\) if there are
none. Then \(tg\in\sqrt I\). By
[Jelonek, Theorem 1.3 and the definition of \(N\) on p. 2](https://www.researchgate.net/publication/227251322_On_the_effective_Nullstellensatz)
in the ambient affine space of degree one, \((tg)^{Q_d}\in I\).
Indeed the exponent is bounded by the maximum degree to the ambient
dimension, discarding zero equations. On the jet \(g\) is a unit
and \(t^{Q_d}\ne0\), a contradiction.

A component through \(a_0\) therefore dominates the line. Over its
part above \(L\) the universal idempotent gives a vector bundle on
the family of affine products. The pairs of compact surfaces and
their smooth hyperplane sections are locally differentiably trivial
over \(L\). To see this, lift base coordinate fields tangent to the
relative section in submersion charts, patch by a partition of unity
and integrate on the proper family. Restricting the trivializations
gives the assertion on the opens. As in QL3 the alternating Chern
class is locally constant and nonzero throughout this irreducible
parameter space. Closure on each fibre and the pencil argument give
failure of (V). This proves (5), since a bounded sequence would beat
one of the cutoffs. The growth estimate follows from
\(l_d=O((d+1)^{42})\).

## The detecting polynomial

**Proposition QL5 (explicit central test).**
Detection is the nonvanishing of a rational polynomial in the
central matrix coefficients, homogeneous of degree 43 before
imposing idempotence. In particular \(d_N\ge3\) for every \(N\).
This lower bound holds for matrices of arbitrary size.

**Proof.** Write \(e\) for the central matrix. Up to a nonzero common
constant, the Chern form of interest is
\[
                        \alpha=\operatorname{tr}(e(de)^{42}).
\]
Indeed use the connection \(e\,d\) on the image. Differentiating
\(e^2=e\) gives \(e(de)e=0\) and commutation of \(e\) with \((de)^2\).
The curvature is \(e(de)^2\) on the image, so
[the Chern–Weil formula, Dai §3.2, (2.10)](https://web.math.ucsb.edu/~dai/book.pdf#page=43)
gives the assertion. Products of forms include exterior multiplication.

Here is a rational evaluation using Pham cycles. Compare
[Sertöz, §§4.1 and 4.3](https://arxiv.org/pdf/1803.08068#page=17).
Write \(\mu_4^3\) for the group scaling the three affine coordinates.
Use the following ordered list of characters, in lexicographic order,
\[
 \mathcal A=\{(a,b,c)\in\{1,2,3\}^3:\ 4\nmid a+b+c\}.
\]
It has 21 entries, excluding the three permutations each of
\((1,1,2)\) and \((2,3,3)\). On one surface start with the positive
real simplex \(x^4+y^4+z^4=1\), oriented by \(x,y\), and apply
\((1-g_x)(1-g_y)(1-g_z)\) to its chain, where each \(g\) scales
the indicated coordinate by \(i\). This is a cycle since each
boundary face is fixed by the corresponding rotation. Project by
the character averages for the pushforward action on cycles.
Pairing the resulting cycle for \((a,b,c)\) with forms selects the
same character for pullback on forms.

Use the regular two-form
\[
          \Omega=\frac{dx\wedge dy}{4z^3}
             =\frac{dy\wedge dz}{4x^3}
             =\frac{dz\wedge dx}{4y^3}
\]
on the respective charts. The period of
\(x^{A-1}y^{B-1}z^{C-1}\Omega\) for positive integers \(A,B,C\)
vanishes under this projection unless the exponents \(A,B,C\)
match \(a,b,c\) modulo four. In the matching case the period equals
\((1-i^a)(1-i^b)(1-i^c)\) times
\[
 \frac{\Gamma(A/4)\Gamma(B/4)\Gamma(C/4)}
 {64\,\Gamma((A+B+C)/4)}.
\]
This follows by the substitution \(u=x^4,v=y^4\) and the beta
integral over the triangle. Thus each of the 21 projected functionals
is nonzero. They pair with the restricted projective primitive
cohomology. Indeed the quotient of affine \(H^2\) by this subspace
injects by Gysin into \(H^1(C)(-1)\) for the section at infinity.
Simultaneous scaling of all three coordinates fixes that section
pointwise and acts trivially on the quotient. Each listed character
is nontrivial on simultaneous scaling. The 21 distinct functionals
therefore restrict to a basis of \(V_{\mathbf C}^*\).

Normalize each functional by its period at \((A,B,C)=(a,b,c)\).
Equivalently, on a matching term substitute
\[
 \frac{(a/4)_j(b/4)_k(c/4)_l}{((a+b+c)/4)_{j+k+l}},
 \qquad (A,B,C)=(a+4j,b+4k,c+4l)
\]
where \((v)_j=v(v+1)\cdots(v+j-1)\) and \((v)_0=1\).
Every other term gives zero. Express each two-form in the indicated
slot as a polynomial times \(\Omega\), with its exterior sign.
Only terms of degree two as forms in each slot survive in \(\alpha\).
Apply the product of the normalized functionals to \(\alpha\),
summing over the permutations of \(\mathcal A\) with signs. This
rational polynomial detects exactly the alternating line by the basis
property and the closure argument in QL4.

For the degree bound, give every original coordinate and differential
weight one. Every term in the trace has weight at most \(43d\).
A surviving term in a slot of character \((a,b,c)\) has weight at
least \(a+b+c\) since the separate coordinate weights, including
differentials, are nonnegative and have these residues modulo four.
The list is stable under \((a,b,c)\mapsto(4-a,4-b,4-c)\), so the
total required weight is \(21\cdot6=126\). Thus \(43d\ge126\).
This proves QL5.

## What would decide vanishing

For each \(d\) take \(N=Q_d+1\), substitute polynomials in \(t\)
of degree below \(N\) for the unknown matrix coefficients and
impose the idempotence equations modulo \(t^N\). Adjoin one variable
times the detecting polynomial minus one. The equations are over
\(\mathbf Q(s_m:m\in\mathcal M)\). Existence over its algebraic
closure agrees with existence over the chosen complex field by
the Nullstellensatz and algebraic independence. Thus (V) is
equivalent to the unit ideal for **every** \(d\ge3\). This is a
finite test at each degree, with no claimed practical running time
or final degree cutoff.

The open issue in (4) and (5) is a lower bound uniform over the
representatives. The fixed lower bounds (2) and \(d_N\ge3\) do
not increase with \(N\). Conversely the explicit lift of an
idempotent through arbitrary orders does not bound its degree
independently of \(N\). Neither implication supplies a verdict on
the rational Hodge conjecture.
