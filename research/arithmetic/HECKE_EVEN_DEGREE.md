# The degree of higher pairings on even subproducts at 431

The first four-term relation **breaks at the second pairing**. On five
active vertices with all first forms zero, put
\(c_I=C_{I,2}(x_1,x_2)\). Then
\[
             c_{1245}=c_{12}+c_{1234}+c_{1235}+\kappa .
\]
In the growing-base limit \(\kappa\) is a fresh fair bit, independent
of the three displayed inputs. In fact **all forty** second entries
are independent fair bits. There are ten on pairs and six on each
of five four-vertex sets. Below we identify \(\kappa\) arithmetically
as a difference of first pairings over \(\mathbb Q(\sqrt{p_3p_4})\).

There is a replacement for the first relation. Under full earlier
survival, a level \(h\) entry is a Boolean polynomial of degree at
most \(h\) in the extra twist directions. Each degree up to this
bound occurs with the uniform law. For example, on six active
vertices with all first forms zero, the eight second entries at
\(x_1,x_2\) indexed by
\[
           12,\ 1234,\ 1235,\ 1236,\ 1245,\ 1246,\ 1256,\ 123456
\]
sum to zero. This is their only relation in the limit.

## Law on the vanishing history

Use [the even-subproduct notation and sampling](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions).
In particular \(E=[1,-1,1,-9,-8]\), \(V=E[2]\), \(G_d=E^{(d)}\),
\(d\in Z\) has trivial two-Selmer group, and \(D_I\) is its twist by
the product of the vertices of \(I\). Take fixed \(k\ge2\) labelled
distinct primes in one cell. Write sets of indices also for their
squareclasses, with addition by symmetric difference. Condition on
\(\Gamma=0\) and on **every** even subproduct having zero forms
through level \(h-1\). Call this event \(E_h\). Thus
\(F_{I,h}=\langle x_i:i\in I\rangle\) for every even \(I\).
For a pair \(P=\{i,j\}\) put
\[
 f_{h,P}(T)=C_{P\cup T,h}(x_i,x_j),\qquad
 T\subseteq [k]\setminus P,\quad |T|\text{ even}.
\]
Order the pair once. If there are extra vertices choose one of them
as pivot \(o\). The directions \(a_r=\{r,o\}\) for the other extras
are coordinates on the even subsets. With no extras use a point.

**Theorem 1 (Uniform polynomials).** For every fixed \(h\ge1\),
on \(E_h\) the functions \(f_{h,P}\) have degree at most \(h\)
pointwise. In the limit they are independent across \(P\), each
uniform on the space of all such functions. Use precisely
[range (3)](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions),
including the single-scale extension and its own exceptional sets.
Thus for \(a>0,\ 0<\lambda<1/2,\ 0<A<(1-2\lambda)/3\) the conclusion
holds outside \(O(X/(\log X)^A)\) bases up to \(X\), uniformly in
the cell and \(X^a\le Y\le\exp\exp((\log X)^\lambda)\). For one
common scale replace \(\lambda\) by \(2\lambda\) in the upper bound.
The convergence is in total variation.

With \(n=\max(k-3,0)\), write
\[
 N_h=\binom{k}{2}\sum_{l=0}^{\min(h,n)}\binom nl .
 \qquad
 \Pr(E_h)\longrightarrow
       2^{-\binom{k}{2}-\sum_{b=1}^{h-1}N_b}.                  \tag{1}
\]
Indeed \(N_h\) counts the coefficients, the initial graph is uniform,
and \(E_{h+1}\) asks that they all vanish at this step. At five
vertices \(N_1=30,\ N_2=40\). Conditional on activity, the full
zero first history has limiting probability \(2^{-30}\).

The four-term conclusion also holds if just the four indicated first
forms vanish. More precisely, given **any** full first history of
positive limiting probability on five active vertices for which
\(x_1,x_2\) survive on all four twists, the four second entries on
these inputs are jointly uniform. We prove this extension separately.
The [mixed-radical theorem](HECKE_EVEN_SECOND.md#conditional-law)
gives the joint second law for every active first history, including
all the surviving forms at once on five vertices.

### Ingredients

The first-form law is [Theorem 1 of the even-subproduct proof](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions).
Its higher translation detects the constant and linear coefficients.
The [overlapping-cube argument](HECKE_OVERLAPPING_CUBES.md#reciprocity-on-every-subspace)
works with directions where local cohomology vanishes. Here a new
vertex changes the Kummer space and introduces new classes. We track
them under each restriction of scalars. In the final average there
are two different roles for a moving vertex. To treat an input vertex
we move the obstruction onto that vertex by a second field change.

We use [Morgan–Smith, §8.2, (8.2)–(8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)
for an abelian variety and a quadratic twist. On the common
two-Selmer classes the sum of their first pairings is the pairing for
the diagonal and sum sequence. Its kernel condition is the local
**sum** of the two Kummer conditions, its middle condition is Kummer
on the restriction, and its quotient condition is the **intersection**.
The common left radical is the image under coordinate sum. For the
cochain rule and naturality use [Morgan–Smith, Theorem 1.3, Example
1.4 and Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5).
These results alone give neither the dimensions below nor an averaging
statement for the changing fields.

## Restricting along the extra directions

Fix \(o\). For nonempty \(D\subseteq[k]\setminus\{o\}\) put
\[
 K_D=\mathbb Q(\sqrt{p_rp_o}:r\in D),\quad
 U_D=D\cup\{o\},\quad l=|D|,\quad
 W_D=V[\operatorname{Gal}(K_D/\mathbb Q)] .
\]
The roots are independent by inertia at the \(r\)'s. For **any**
\(J\subseteq[k]\setminus U_D\), let \(J^+\) adjoin \(o\) to \(J\)
if needed to make it even. Put
\[
 A_D(J)=\operatorname{Res}_{K_D/\mathbb Q}(D_{J^+})_{K_D},\quad
 T_D(J)=\operatorname{Sel}_2(A_D(J)),\quad \pi_D:W_D\to V
\]
with \(\pi_D\) the full coordinate sum. The two-torsion is \(W_D\)
with orthogonal coordinate pairing. Its filtration by copies of \(V\)
gives zero global invariants. Write \(A_\varnothing(J)=D_J\) for
even \(J\), with identity projection. Use the same \(C\) and \(F\)
notation for the restrictions, with the product polarisation.

On \(E_h\), for \(1\le l<h\) we claim
\[
\begin{split}
 \dim T_D(J)&=2^l|J|+2^{l-1}(l+1),\\
 J\subseteq J'&\ \Longrightarrow\ T_D(J)\subseteq T_D(J'),\\
 \pi_D T_D(J)&=\langle x_i:i\in J\rangle,\qquad
 F_{A_D(J),h-l}=T_D(J).                                      \tag{2}
\end{split}
\]
On that entire space the form at height \(h-l\) is the pullback by
\(\pi_D\) of
\[
             \sum_{B\subseteq D} C_{J^++\sum_{r\in B}a_r,h}
                            \big|_{\langle x_i:i\in J\rangle}.     \tag{3}
\]
All summands contain \(J\). In particular the trace kernel is in the
radical, independently of any choices of lifts.

### Local conditions and the first cut

Use [Shapiro with Kummer conditions, Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).
At every vertex in \(U_D\) the ramification index in \(K_D\) is two,
so the inducing twist has good reduction there. Outside \(U_D\) at
a vertex \(v\), residue degrees are one or two. In degree one the
transposition has its two transverse lines, good and ramified, the
latter independent of the unit. In degree two the residual action
becomes trivial and every ground-field unit becomes square. Good and
ramified Kummer conditions are transverse planes. Indeed at an odd
prime of good reduction the ramified quadratic norm has image in
twice the point group by reduction, since the norm reduces to doubling
and the kernel of reduction is uniquely two-divisible. See
[Mazur–Rubin, Lemmas 2.10–2.11](https://arxiv.org/pdf/0904.3709#page=7).
The two local choices thus each have total dimension \(2^l\) above
\(v\). The ramified one maps isomorphically to the possible inertia
values, by transversality and the local dimensions. At the old places
the conditions coincide for all even twists, by splitting at two,
431, infinity and split divisors of \(d\), the same unit argument at
transposition divisors and residual vanishing at three-cycles.
Elsewhere the good unramified conditions apply.

For \(D=\{r\}\) the two rational rows use \(J^+\) and \(J^++a_r\).
Their two-Selmer intersection is the coordinate space on \(J\).
The global space for the sum of local conditions is the coordinate
space on \(J\cup\{r,o\}\). Indeed one relaxes the conditions at \(r,o\)
and subtraction of the singleton ramification leaves a base class.
Activity puts every listed singleton in the required space. This sum
is already generated by the two rational spaces.

Here is the lifting step, also used at every subsequent cut. Suppose
the two parents have full survival to height \(b\ge2\), their
two-Selmer intersection is \(L\) and the global space for the sum
conditions is generated by their two spaces. Write \(\rho\) for the
new block sum. The diagonal and sum sequence gives the kernel of
\(\rho\) as the diagonal of that global sum space, injectively by
absence of invariants. Its image is contained in \(L\). The
[sum and difference isogeny](HECKE_SHARED_PLANES.md#lowering-the-pairing)
applied to paired height \(b\) lifts puts every element of \(L\)
in the image even from height \(b-1\). Each kernel generator comes
from one parent by the signed inclusion, so survives and pairs to
zero at \(b-1\) by adjunction to the parent, whose form there is zero.
Thus the whole new two-Selmer space survives to \(b-1\), and its
form is the pullback of the sum of the two height \(b\) forms on
\(L\). This proves the first cut including the dimension \(2|J|+2\).

### Further cuts and common lifts

Once the dimension formula holds for all \(J\) at a given \(D\),
relaxing at \(s\notin J\cup U_D\) adds at most \(2^l\) dimensions by
the local quotient. The relaxed space contains \(T_D(J\cup\{s\})\),
which attains the upper bound. Hence it equals that space and contains
\(T_D(J)\). In particular \(T_D(J)\) is locally zero at \(s\) by
transversality. Localization of \(T_D(J\cup\{s\})\) at \(s\) fills the
ramified condition since its kernel is exactly \(T_D(J)\).

For the next cut the parents are \(A_D(J)\) and its twist by \(a_s\),
identified with \(A_D(J\cup\{s\})\). Their intersection is the
smaller space and their local sum gives the larger one. Apply the
lifting step with \(b=h-l\) when \(l+1<h\). Adding the two dimensions
gives (2) at \(l+1\), and composing block sums gives (3).
At each fixed \(D\) the spaces and all their inclusions in (2) are
binary cohomology data. They require no choice of higher lifts.

## The exact degree and the correction

For \(D\) consisting of nonpivot extras let
\[
 c_{h,P,D}=\sum_{B\subseteq D}f_{h,P}\left(\sum_{r\in B}a_r\right).
                                                                    \tag{4}
\]
These are the squarefree monomial coefficients, by binary inversion.
For \(l<h\) read (4) from (3) at \(J=P\) on any lifts \(X,Y\)
through \(\pi_D\) of \(x_i,x_j\). For \(l=0\) read the rational
pair itself. For \(h=1\) the degree assertion follows from the
first-form theorem.

Now take \(h\ge2,\ |D|=h-1\). By (2) the same two lifts work
in \(T_D(P\cup B)\) for every \(B\) of remaining nonpivot extras.
The \(D\)-fold difference at the point with remaining bits \(B\)
is the first form there on \(X,Y\). This is affine in \(B\).
Here are the local details. Compare with \(B=\varnothing\) using
the same global four-torsion cochain lift of \(X\). The differential
changes by \(\chi\smile X\) for the relative character \(\chi\),
linear in the bits. In the pairing use \(\chi\smile\gamma\) for
the difference of the corrections, with
\(\partial\gamma=X\smile Y\) using the binary Weil pairing. This
primitive exists by local Kummer isotropy and Brauer injectivity.
It can be kept unramified outside the old places and the vertices
in \(P\cup U_D\) by removing extra odd inertia with quadratic
characters, as in [the primitive argument](HECKE_TWO_FRONTIER.md#local-tests-and-primitives).

* At every remaining vertex the two classes vanish locally. For
  \(X=\partial R\) use the local coboundary of a half of \(R\).
  The change of lift is \(\chi\smile R\).
* At the old places and at \(P\) the relative character is zero
  or varies through a single unramified bit. Use a fixed local
  lift for each choice. At other good places use unramified lifts.
* At \(v\in U_D\) choose a character \(\alpha\) of \(\operatorname{Gal}(K_D/\mathbb Q)\) ramified
  there. Locally write \(\chi=\delta+\epsilon\alpha\), with
  \(\delta\) unramified. Both bits are linear. In geometric
  coordinates the diagonal sign matrix with entries
  \((-1)^{\alpha(g)}\) indexed by \(g\in\operatorname{Gal}(K_D/\mathbb Q)\)
  intertwines the twists by \(\delta\) and \(\delta+\alpha\).
  It preserves the Kummer conditions by the local isomorphism
  and acts identically on two-torsion. Applying it to the lift
  for \(\delta\) adds on the negative coordinates the double of
  that lift, just the corresponding component of \(X\).
  This change is independent of \(\delta\).

Thus all second differences of this first form are zero. Since \(D\)
was arbitrary, every coefficient above degree \(h\) vanishes.

For \(q\) one more nonpivot extra, the coefficient of degree \(h\)
is exactly
\[
 c_{h,P,D\cup\{q\}}=
 \big(C_{A_D(P),1}+C_{A_D(P\cup\{q\}),1}\big)(X,Y).              \tag{5}
\]
For \(P=12,\ o=4,\ D=\{3\},\ q=5\) this gives \(\kappa\).
The two rows are \(12,1234\) and \(1245,1235\), with relative
twist \(45\). Equivalently, by (8.4) of Morgan–Smith this is the
obstruction pairing for the next quadratic extension, now with
both \(\sqrt{p_3p_4}\) and \(\sqrt{p_4p_5}\). A common base twist
cannot detect this coefficient by translating the same first form
on the two rows. We will vary the vertices.

## Coefficients below the top degree

We prove uniformity by Fourier inversion. At a fixed \(h\ge2\)
test a nonempty selection of coefficients (4) of degrees at most
\(h\) by the sign of their sum, with value zero off \(E_h\).
First suppose the selection includes a degree strictly below \(h\).

Use [the marked-base proof](HECKE_EVEN_SUBPRODUCTS.md#higher-pairings-over-growing-bases),
with the following changes to its list and its odd function. We give
the details since conditioning just a single curve at a time would
lose the assertion. For each pair choose the same pivot at all
levels. For every \(1\le s\le h\) represent a coefficient with
\(|D|=l<s\) by the single evaluation at **height** \(b=s-l\)
on \(A_D(P)\), using (3). For \(l=s\) represent it by (5) at
height one, removing one direction from \(D\) in that formula.
For \(s=l=1\) this just uses two rational curves. In each difference
use identical input classes for the two terms.

First require activity and the binary dimensions, inclusions and
trace images in (2) needed up to \(l=h-1\), setting the whole test
to zero on failure. These tests are necessary on \(E_h\). Choose
representatives above \(x_i,x_j\) by a single fixed ordering of each
ambient binary cohomology space, using only the two-Selmer spaces and
trace maps. In particular use the same choices for every marking of
the same base. Denote each represented sign by \(\epsilon\),
giving it value **zero** if the selected classes do not survive to
the required height. Multiply the selected signs at \(h\) by
\[
           \prod_{s<h,P,D:\ |D|\le s}(1+\epsilon_{s,P,D})/2 .     \tag{6}
\]
This is exact. At the first earlier level with a nonzero form,
(2)–(4) are valid for that level and some coefficient has sign
\(-1\). Later factors no longer matter. On full earlier survival
all required lifts exist. This justifies expansion even on formal
histories where the represented signs can vanish.

Expand (6). In each term take the largest height \(b\) among
**single** evaluations, then the largest \(l\) there. Such an
evaluation exists by our hypothesis. Choose one, with pair \(i,j\)
and set \(D\). The other factors have height at most \(b\).
Let \(u_0,v\) be products of two conjugates of inertia at \(i,j\)
respectively, fixing the residual action and all quadratic characters.
Choose the singleton values at their own primes to pair to one, as
in [the inertia construction](HECKE_EVEN_SUBPRODUCTS.md#a-translation-detected-by-inertia).
They vanish on every other singleton. Starting from \(u_0\),
commute successively with inertia at each \(r\in D\) switching
its quadratic root, and call the result \(u\). On each variety
translate the height \(b\) form by
\[
           e_W(X(u),Y(v))+e_W(X(v),Y(u)).                        \tag{7}
\]
On a cocycle each commutation applies the corresponding inertia
difference to its previous value because the previous group
element fixes the module.

On a restriction with \(l'\le l\) roots this product is zero for
\(l'<l\). For \(l'=l\) it is zero or the full group norm. Indeed
the product in the binary group algebra is the sum over all subset
products, with repetitions cancelling for dependent generators.
The norm sends a vector to the constant vector of its coordinate
sum. Thus a change can occur only for the same pair \(i,j\), by
the trace values. For this pair the pivot is fixed and only the
chosen \(D\) sees all \(l\) directions. This includes \(l=0\).
If \(b=1\), every difference of two first evaluations in the term
has identical translation on both members regardless of its number
of roots. Consequently the term changes sign. Unavailable inputs
stay unavailable because the lower forms are fixed. This proves
oddness on the entire formal domain.

For clarity, the following verifies the uniformity hypotheses for
applying the marked argument to each term.

* In the square use two disjoint copies and select the translation
  on the first. Its inertia evaluations on the projected classes in
  the second copy are zero. With \(b\) marked three-cycle divisors,
  the square labels at two, 431, infinity, the unmarked divisors and
  the vertices fix all binary data. At marks the local cohomology
  vanishes by the filtration by \(V\). Each variety is a common
  twist of a fixed one on the part. Thus the choices above can be
  made using just the fixed data.
* The initial dimensions are bounded by (2). The further quadratic
  comparisons in the marks split at the prescribed places and have
  zero local cohomology at the new primes. Each comparison therefore
  at most doubles the dimension by the diagonal and sum sequence.
  The number and degrees of the varieties are bounded in terms of
  \(k,h\). The comparison modules have the extra regular factors
  for the marks. Their inertia fixes the original \(W_D\)'s.
* Apply [the descent (8)–(11)](HECKE_TWO_SHA_GRAPH.md#keeping-one-edge-through-all-comparisons)
  with (7) pulled back by coordinate sum on the full comparison
  set only. The orthogonal reductions preserve oddness since the
  translation factors through the new sum. At the last mark commute
  \(u\) further with one inertia from each comparison and finally
  with \(v\). The primitive formula gives (7) on the full set,
  zero on proper ones. This includes \(b=1\) without comparisons.
  The final commutator belongs to both endpoint inertia normal
  closures. All fields are of bounded degree with ramified prime
  product bounded by \(X^2(4R)^{O_{k,h}(1)}\) up to a constant
  at dyadic scale \(R\) for the vertices. The same holds with one
  quadratic label character.

These are precisely the inputs to [the faithful character exclusion
and the two-copy average](HECKE_EVEN_SUBPRODUCTS.md#marked-primes-and-exceptions).
In particular with \(\mathcal L=\log X\) and
\(\lambda<\nu<(1-3A)/2\), the bound in the full marked boxes is
\(O(\exp(-c\mathcal L^\nu))\) per label outside the excluded vertices.
Use [the nonnegative average and rounding](HECKE_EVEN_SUBPRODUCTS.md#from-marked-sums-to-typical-bases)
separately for each expanded term, with at most \(h\) marks. This gives
\(o(1)\) for the desired signed mean with the exceptions and scales
of the theorem. Only finitely many terms occur.

## Coefficients of top degree

It remains to average a nonempty sum of degree \(h\) coefficients,
\(2\le h\le k-3\). Select one with pair \(i,j\), direction indices
\(D\cup\{q\}\) and pivot \(o\), where \(|D|=h-1\). Call
\(B=\{i,j\}\cup D\cup\{q\}\) the moving positions. Freeze the
others, including \(o\). In the selected coefficient the variable
at \(q\) supplies the last twist. For other coefficients it might
instead supply a pairing input.

In any top coefficient the pivot and its \(h\) direction indices
form an unordered set of \(h+1\) extra vertices. Indeed (4) sums over
all even subsets of that set. Thus if \(q\) is among the extras we
may always make it the last twist, using a pivot other than \(q\).
For the pair \(i,j\) retain its original pivot \(o\).

### The last prime as twist

Write \(q\) also for the prime at that position. In (5) fix all
other primes. Take \(X,Y\in T_D(P)\) with the required traces,
independently of \(q\). On \(E_h\) they are locally zero at \(q\)
by (2). Partition \(q\) by squareclasses at two, 431, infinity,
the divisors of \(d\) and all fixed vertices other than \(q\).
For any part meeting \(E_h\) use one such reference prime \(q_0\).
The sign of (5) on that event is a constant on the part times
\((-1)^{\psi(g)}\), where \(g=\operatorname{Fr}_q\) and
\[
  \psi(g)=\gamma(g)+e_{W_D}(R,Y(g)),\qquad
  (g-1)R=X(g),\qquad \partial\gamma=X\smile Y .                   \tag{8}
\]
Use the primitive unramified outside the old places and \(P\cup U_D\)
as above. This is [the local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
between \(q\) and \(q_0\). Their ratio splits at the prescribed
places. At the two new primes the coboundary lift gives exactly
(8), and elsewhere unramified lifts suffice. The reference value
enters only the constant. The same formula works at \(q=q_0\).
Set the sign to zero on empty parts or if either localization is
nonzero. This gives a bounded extension off the event. The expression
is a class function by the cocycle and primitive identities, including
when \(g-1\) has a kernel, since \(Y(g)\in(g-1)W_D\).

### The last prime as input

For a coefficient with pair \(i',q\), use \(D'\) of size \(h-1\)
and last direction \(s\), all avoiding the pair. Here \(o'\) denotes
its pivot. Abbreviate \(D'\) to \(L\) and put \(M=L\cup\{s\}\).
We need a Frobenius description with **no** \(q\)-dependent input
class in the field. Consider the diagonal and block sum sequence
\[
  0\longrightarrow W_L\xrightarrow{\iota}W_M
                 \xrightarrow{\rho}W_L\longrightarrow0            \tag{9}
\]
for the twist by \(p_sp_{o'}\). For \(J=\{i'\}\), the two parents
are \(A_L(J)\) and \(A_L(J\cup\{s\})\).
Their common space is \(T_L(J)\). Both first forms vanish on it,
by (3) since its full trace is a line. By Morgan–Smith (8.4)
and Theorem 8.4 we can choose
\[
 X\in T_L(J),\quad \pi_L X=x_{i'},\qquad
 Z\in T_M(J),\quad \rho Z=X .
\]
This step needs no survival assertion at \(l=h\).
Both choices are over fixed primes. If the required data do not
exist the event is empty.

Now replace \(J\) by \(J'=J\cup\{q\}\). The class \(X\) remains
in both parent spaces and vanishes locally at \(q\) by (2).
For \(Y\in T_L(J')\) with \(\pi_LY=x_q\), (5) is precisely the
pairing of (9) at \(X,Y\) for the new conditions. Use the actual
global cocycle \(Z\) lifting \(X\), hence zero correcting primitive.
At every place other than \(q\) this lift still meets the middle
condition. Indeed the change of twist is \(p_qp_{o'}\), absorbed
at \(o'\) by ramification in \(K_M\), and the other local checks
are those for (2). At \(q\) the old \(Z\) is unramified. Its local
class has zero block sum, so it is the diagonal of an unramified
class \(z\) on \(W_L\). For this use coinvariants under \(g\) in
(9), writing \(W_g=W/(g-1)W\). The sequence on coinvariants is
exact even on the left. The action of \(g\) on \(V\) is the
two-dimensional regular module of an involution, and tensoring
with any permutation action of that involution gives a free module.
The three dimensions of coinvariants are therefore in ratio \(1:2:1\).

Take a local coboundary lift of \(X\) there. The sole contribution is
\[
                e_{W_L}(z,m),\qquad
                m=Y(\text{tame inertia generator at }q)
                              \ \in W_L^g .                       \tag{10}
\]
This is the unramified versus inertia cup formula, for example
[Koymans–Smith, Lemma 3.9](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=19).
Indeed subtracting the coboundary gives the stated diagonal class.
One may use **any** \(m\in W_L^g\) with \(\pi_L m\ne0\).
Localization fills the ramified condition by (2), and the trace
of a class giving such an \(m\) is \(x_q\) up to \(x_{i'}\), by
the two separate inertia coordinates. Adding \(X\) corrects the
latter without changing \(m\). Formula (3) then makes the value
independent of all choices.

Consequently take the coinvariant of \(Z(g)\), invert the diagonal
on its image, and average the signs in (10) over these \(m\).
Use zero if the block sum does not vanish or there are no such \(m\).
This is a bounded class function because coinvariants of a cocycle
transform by conjugation and all maps commute with that operation.
In particular its field needs just the action and the cocycle \(Z\).
This transfers an input at the moving prime to a local obstruction
of a fixed class.

### Removing the earlier conditions

For the event \(E_h\) use the original curve evaluations in (4)
through level \(h-1\), requiring all coefficients through the degree
bound at each level to vanish. Give an unavailable entry any fixed
value. This tests the event exactly by the first-failure argument
of (6), together with activity. Use the frozen pivot \(o\) for each
earlier pair avoiding \(o\), and any legal pivot for pairs meeting
\(o\). Each earlier test at level \(t\) then involves at most \(t+2\)
moving positions, because its pivot or an endpoint is frozen.
Each graph and collision test involves at most two. Thus each of
these factors misses a member of \(B\).

Use independent draws in the cell with collisions forbidden by the
weights. Replace the selected top signs involving \(q\) by their
bounded extensions (8), (10) with their fixed factors. On \(E_h\)
nothing changes. All top signs without \(q\) can be taken from
their own rational curves, with arbitrary extensions if unavailable.
Collect the latter with the other weights missing \(q\). Let \(F\)
denote the product of the extended signs involving \(q\).

Apply Cauchy–Schwarz once for each position in \(B\setminus\{q\}\).
At each step square the mean in that position, dropping the bounded
weights missing it. After \(h+1\) steps the original absolute mean
to power \(2^{h+1}\) is bounded by
\[
  \mathbb E_{\text{alternatives}}
   \left|\mathbb E_q \prod_{\epsilon\in\{0,1\}^{h+1}}
                                      F(p^\epsilon,q)\right| .    \tag{11}
\]
Indeed the remaining weights miss \(q\) and can be dropped after
taking the inner absolute value. Here \(p^\epsilon\) chooses one
of two alternatives in each duplicated position. Repeated primes
among the alternatives or coincidences with frozen vertices cost
\(O_k(1/N)\) for cell size \(N\), on averaging the frozen positions
as well. Omit their coincidences with \(q\) at the same cost.
If a corner admits no completion on the event we can set its
extension to zero. For (8) use a common refinement of the square
labels on all the fixed primes of the corners.

### Detecting one coefficient

Choose \(u_0,v\) as in (7) at the first alternatives of \(i,j\).
Commute \(u_0\) successively with inertia at the first alternatives
of the \(h-1\) indices of \(D\), obtaining \(u\). Put \(z=[u,v]\).
The elements \(u,v\) act trivially on every binary module used here.
Thus \(z\) fixes all actions, quadratic labels and cocycle values,
including every \(Z\) in (10). For a primitive in (8) left
multiplication by \(z\) changes the bit by (7), by comparing
\(uv\) and \(vu\) in its differential equation. This calculation
uses only the values at \(u,v\), so it holds on every allowed
Frobenius class, including the zero extension when a test fails.

Every module in (8) has \(h-1\) roots. The group algebra calculation
for (7) therefore reduces each change to zero or to the pairing of
the **full traces**. These traces are the two endpoint singletons.
Only the pair at the chosen alternatives of \(i,j\) can contribute.
For this pair the pivot \(o\) is fixed. Each of the chosen inertias
must occur among the other \(h-1\) roots. Consequently exactly the
selected coefficient on exactly the all-first corner changes.
This proves oddness of the product in (11). The use of both
descriptions matters. A coefficient containing \(q\) as an endpoint
is fixed even if it uses every one of the moving positions.

The fields in a term have bounded degree in terms of \(k,h\).
Indeed the actions and cocycles take values in fixed finite groups,
and on their joint kernel each scalar primitive is a conjugation
invariant character by its differential equation. The product of
ramified primes is at most \(2\cdot431\,d(2Y)^{O_{k,h}(1)}\).
In particular no reference prime is needed in this bound. There are
\(2^{O_{k,h}(1+\omega(d))}\) parts. Expand their squareclass and
cell indicators in quadratic characters, at absolute coefficient
cost at most one per part, using reciprocity. Each term adds at
most one quadratic field with the same ramification bound. Include
the transposition condition and extend by zero off it.

For each resulting class function the sum on each coset of the
normal closure of inertia at the first \(i\) is zero since \(z\)
belongs to this closure. Each contributing irreducible therefore
gives a faithful character on a quotient ramified at that prime.
By \(Y\ge X^a\) and the bounded-degree different bound the
discriminants are at most \(Y^C\) for fixed \(C\).
Apply [Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
as in [the faithful character estimate](HECKE_TWO_SHA_GRAPH.md#faithful-character-sums).
With \(2C\epsilon<1/4\) exclude the \(O(Y^{1/4})\) primes in the
interval dividing discriminants of bad fields of these bounds.
The first \(i\) falls there with probability \(O(Y^{1/4}/N)\).
Otherwise both endpoints exceed the fixed power of \(C\log Y\)
in Definition 1.8, so the normalized full prime sum of each term
is \(O(\exp(-c\sqrt{\log Y}))\). The number of irreducibles and
their coefficients are bounded by the degree bound.

Use the same cell lower bound and
\(\omega(d)\le(\log\log X)^2\) as in the marked proof. The cost of
normalization by the cell and summation over parts is
\(2^{O_{k,h}(1+\omega(d))}\), absorbed by the saving. Equation (11)
now tends to zero uniformly. This last estimate uses no assertion
of uniformity in a trilinear theorem with changing coefficient fields.

Every nonconstant character has been treated. The case \(h=1\)
comes from the affine law. Induction using (1) gives positive mass
at each fixed conditioning step, so division by that mass and finite
Fourier inversion prove Theorem 1.

## Four entries with only the required survival

On five active vertices prescribe any full first history on which
\(x_1,x_2\) survive on \(12,1234,1235,1245\). For any proper nonempty
subsum of the four second entries, (4) of
[the higher translation theorem](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions)
is nonzero. An odd number is detected by the total, and two are
distinguished by a vertex. For the sum of all four we verify (5)
under this weaker hypothesis.

Use \(P=12,\ o=4,\ D=\{3\},\ q=5\). In each row the two-Selmer
kernel of block sum is the diagonal of the span of the union of
the row's vertices, by the first-cut argument. The image contains
\(x_1,x_2\) by the paired lifts. In the first row the intersection
is exactly their plane, so the dimension is six. In the second
the union has five vertices. The two middle Kummer structures
differ only at 5, with transverse conditions of dimension two.
Relaxing there on the first row adds at most two. To see the full
inclusion, take lifts \(X,X'\) above \(x_1\) in the two rows.
Their difference is diagonal on a global \(V\)-class, by exactness.
Away from 5 it meets the first sum conditions by (8.4). At 5 allow
the whole local space. The relaxed class is thus in the span of the
five singleton classes by base vanishing. Its diagonal belongs to
the second kernel. Hence \(X\) works in both rows and is locally
zero at 5. The same holds for \(Y\) above \(x_2\).

In either row every such lift pairs trivially with the kernel.
Each diagonal generator comes from one rational curve, so by
adjunction its pairing reads the first pairing of the projection
with that generator, zero by the survival hypothesis. Thus the
[orthogonal lift formula](HECKE_SHARED_PLANES.md#lowering-the-pairing)
still gives (5) with the same lifts. Apply (8) and (11) with
moving positions \(1,2,3,5\). Indicators of arbitrary prescribed
first forms use at most three moving positions apiece after affine
inversion with pivot 4 for pairs avoiding it. There is only one
top sign. The element \([ [g_3,u_0],v]\), with \(g_3\) the selected
inertia at 3, changes just its all-first corner. This proves the
remaining cancellation, hence joint uniformity. Summing over the
finitely many histories proves the assertion with only the four
first forms prescribed to be zero.

## A proposed law for arbitrary histories

The following is a **conjecture** outside the cases established here
and in the even-subproduct theorems, including
[height two on every active graph](HECKE_EVEN_SECOND.md#conditional-law).
It specifies a joint distribution
even after different subproducts have lost different subspaces.

Sample the graph as before. Independently for each \(i<j\) and
each \(S\subseteq[k]\setminus\{i,j\}\) sample independent Haar
\(z_{ij,S}\in\mathbb Z_2\). Use one skew matrix \(L_I\) on each
even set \(I\) with upper entries
\[
 (L_I)_{ij}=\Gamma_{ij}+
      \sum_{S\subseteq I\setminus\{i,j\}}
                     2^{\max(1,|S|)} z_{ij,S} .                   \tag{12}
\]
The same variables are used on **all** sets. For each \(h\) take
the reductions modulo two of the kernel modulo \(2^h\), and on
them use
\[
       2^{-h}\widetilde x^{\mathsf T}L_I\widetilde y\bmod2       \tag{13}
\]
for kernel lifts. The proposed arithmetic limit is this array through
every fixed height in the ranges of Theorem 1, jointly with the graph.
The model for the entire groups takes the positive valuations of
the elementary divisors as cyclic exponents, with rank zero.

Here are checks on the formulation.

* Changing a lift by an even vector does not affect (13) since the
  other vector is in the kernel modulo \(2^h\). Splitting off an
  entry of smallest valuation by simultaneous row and column
  operations gives orthogonal alternating blocks with off-diagonal
  \(2^e\) up to units, and possibly a zero space. In each block
  the residual space survives through \(e\), with nonzero form at
  \(e\) for \(e>0\). Thus the radical rule holds. Each \(L_I\)
  is almost surely nonsingular by the independent continuous
  constant terms and the nonzero Pfaffian polynomial. This also
  justifies passing from a conjectural fixed-height law to the
  entire groups by [truncation](HECKE_EVEN_SUBPRODUCTS.md#passing-to-the-full-groups).
* At height one use zero-one lifts. The negative lower triangle of
  the integral graph lift contributes the lower triangular sum
  in addition to \(x^{\mathsf T}\Gamma y/2\). On the kernel this
  equals the upper triangular correction, since their sum is zero
  modulo two. The remaining terms are precisely the random part
  of the first affine law. At every height the fresh bits of the
  constant and linear terms, independent of all lower digits, give
  exactly the translations dual to the old test (4).
* On the even slice for each pair, eliminate the pivot variable.
  The integer polynomial for its parity on bits \(t_r\) is
  \((1-\prod_r(1-2t_r))/2\). Substitution into (12), reducing
  \(t_r^2=t_r\), preserves the divisibility \(2^{\max(1,l)}\)
  for degree \(l\). Indeed a term containing the pivot and \(m\)
  other variables has a factor \(2^{m+1}\) and a parity monomial
  of degree \(b\ge1\) supplies \(2^{b-1}\) more. Conditional on
  all pivot terms, the other coefficients already have independent
  Haar laws on these ideals. On activity and full earlier survival
  all entries vanish modulo \(2^h\), equivalently all their
  coefficients do by integral subset inversion. The next digits
  give exactly Theorem 1.

The principal open issue is to justify the simultaneous integral
lifts in (12), or find a history where the law fails. Even when
each individual matrix can be reduced to blocks, the choices of
basis on different subproducts need not be compatible. Formula
(13) deliberately retains the lower digits and the kernel lifts.
The [finite induction](HECKE_EVEN_SECOND.md#induction-for-arbitrary-graphs-and-heights)
specifies the mixture over lower matrices that remains to be justified
on general graphs and at higher steps.

## Evidence and limits

The uniform polynomial law and the four-entry extension are internal
written arguments. They use the growing-base and fixed-depth limits.
The proof gives no absolute law for an arbitrary fixed base. The
density of a prescribed zero history in (1) can be very small, and
the estimates here do not allow the number of vertices or the height
to grow with the sample scale. Independent review is due for the
dimension induction, the zero extension in (6), the transfer (9)–(10)
and the marked and vertex averages.

### Finite checks

These checks enumerate functions in the five- and six-vertex examples
and test the coinvariant sequence in (9) for every permutation
Frobenius through six roots. They check the binary algebra only.
Run at the repository root with CPython 3.12.3.

~~~sh
sed -n '/^```python$/,/^```$/p' research/arithmetic/HECKE_EVEN_DEGREE.md | sed '1d;$d' | python3
~~~

```python
from itertools import product

def functions(n, degree):
    terms = [m for m in range(1 << n) if m.bit_count() <= degree]
    return {tuple(sum(b for m,b in zip(terms,c) if m & x == m) % 2
                  for x in range(1 << n))
            for c in product(range(2), repeat=len(terms))}

def even_words(n):
    return {w for w in product(range(2), repeat=n) if not sum(w) % 2}

assert functions(2,1) == even_words(4)
assert functions(2,2) == set(product(range(2), repeat=4))
assert functions(3,2) == even_words(8)
assert (0,0,0,1) not in functions(2,1)

def rank(columns):
    pivots = {}
    for c in columns:
        while c:
            j = c.bit_length()
            if j not in pivots:
                pivots[j] = c
                break
            c ^= pivots[j]
    return len(pivots)

# In a basis permuted by a transposition, Frobenius flips the low
# bit and translates the root indices. The new block bit is highest.
def relations(n, g):
    return [(1 << i) ^ (1 << (i ^ (2*g+1))) for i in range(n)]

cases = 0
for l in range(1,6):
    n = 2 << l
    diag = [(1 << i) ^ (1 << (i+n)) for i in range(n)]
    for g in range(n):
        old = relations(n,g % (n//2))
        new = relations(2*n,g)
        projected = [(x ^ (x >> n)) & ((1 << n)-1) for x in new]
        assert rank(old+projected) == rank(old) == n//2
        assert rank(new) == n
        assert rank(new+diag) == n+n//2
        # The old relations mapped along the diagonal die upstairs.
        assert rank(new+[x ^ (x << n) for x in old]) == n
        cases += 1
print(len(functions(2,1)), len(functions(2,2)), len(functions(3,2)), cases)
```

The internal run printed `8 16 128 124`.
