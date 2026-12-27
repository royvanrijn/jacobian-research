# What the two-Selmer dimensions of common quadratic twists determine

Let \(K\) be a number field and set
\(s_E(d)=\dim_{\mathbb F_2}\operatorname{Sel}_2(E^d/K)\)
for an elliptic curve and a squareclass \(d\) of \(K\).
Always use the **same** \(d\) on the curves being compared.

At a good odd prime where all the two-torsion is rational locally,
a ramified quadratic twist selects one of two local planes. Which
plane it selects depends on Frobenius on the **four**-torsion. We
first use many such primes to separate two curves. We then let the
unit parts of old twists switch the planes at fresh primes. This
gives the exact range of the dimensions on any finite list of twists
of one curve. Over any number field we combine this with finite averaging
to prescribe [exact two-primary groups](#exact-primary-groups-on-an-infinite-character-group)
on every nonempty finite product and all cyclic factors above the
field degree in one tower.
Finally we keep [specified global classes](#prescribing-classes-on-twists-with-fixed-ratios)
and use the resulting rational points to [test ratios of quartic values](#a-polynomial-test-at-431).
For overlapping spaces the [first pairing test](#the-obstruction-when-other-old-classes-must-stay)
lets us fix twist ratios before assigning the point classes.

## Bounded differences detect the fourth division module

**Theorem (Two-Selmer near-companionship).**
Suppose \(K(E[2])/K\) has group \(S_3\). For any elliptic curve \(A/K\),
\[
 \sup_d |s_E(d)-s_A(d)|<\infty
       \quad\Longleftrightarrow\quad E[4]\simeq A[4]\quad\text{as }G_K
       \text{-modules}.                                                     \tag{1}
\]
If the two-torsion modules agree and the four-torsion modules differ,
fix any finite set containing infinity, two and both bad sets.
For each \(m\ge1\) infinitely many \(d\), square throughout this set, give
\[
 s_E(d)=2m+O(1),\qquad s_A(d)=O(1).
\]
They ramify at exactly \(m\) good primes split in the two-division field
and one further good prime of three-cycle Frobenius. The constants are
independent of \(m\). The curves may be interchanged. The slope two is
sharp since a single change at a good odd prime costs at most two dimensions.

For binary vector spaces a uniform dimension gap bound is equivalent
to bounded kernels and cokernels of maps to common groups, by projecting
to the smaller dimension. This is the near-companion notion of
[Mazur and Rubin, Definition 7.11 and Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16).
They prove sufficiency of the extra digit. [Yu, Theorem 2](https://arxiv.org/pdf/1610.01195#page=2)
proves necessity of the two-torsion identification. The issue here is the
converse **within one two-torsion module**. We give a local proof, including
the other cases for clarity. It uses no ordinarity or reduction hypothesis
at two. The [size test for modular systems](HECKE_SELMER_INVERSE.md#removing-the-local-matching-assumptions)
gives more statistical information in its own setting over the rationals.

### The two local choices

For quadratic twists of a fixed elliptic curve write \(V=E[2]\), using
the canonical identification. The spaces \(H^1(K_v,V)\) have quadratic
forms with polar pairing given by local Tate duality and the Weil pairing.
The local Kummer images of all twists are maximal totally singular
subspaces, called Lagrangians here. At a good odd prime the unramified
twists give the unramified subspace. At Frobenius of order three the
whole local space vanishes. At a transposition there is a unique transverse
ramified line. At a split prime there are **two** Lagrangians transverse
to the unramified plane, realised bijectively by the ramified squareclasses.

We use [Klagsbrun, Mazur and Rubin](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9)
(KMR), Proposition 2.4, Lemma 3.7, Theorem 3.9 and its proof,
Lemmas 5.2 and 5.4 and Propositions 5.8–5.9, with coefficient prime
two. For a finite set \(S\) containing infinity, two and the bad places,
the localisation of classes unramified outside \(S\) is Lagrangian in
the sum of the spaces at \(S\). Its kernel is the strict group, imposing
zero throughout \(S\). Thus the dimension for local conditions \(Y\)
is the strict dimension plus the dimension of the intersection with \(Y\).
The distance \(d(L,L')=\operatorname{codim}_L(L\cap L')\) bounds the
absolute change and gives its parity. For three Lagrangians the three
distances sum to an even number. We use these quadratic facts for twists
of the **same** curve. In comparing different curves with the same \(V\)
we do not identify their quadratic refinements.

At a split good odd prime identify the two residual modules, lift the
identification to bases modulo four and fix a Frobenius lift \(\sigma\).
For a ramified twist with character \(\chi\), inertia acts by negation on
two-power torsion. Thus the local two-primary subgroup is exactly \(V\)
and maps bijectively to points modulo two. For \(2Q=P\in V\) the Kummer
cocycle is \(\chi(g)\rho_4(g)Q-Q\). Its values at a tame inertia generator
and at \(\sigma\) are
\[
            P,\qquad
       \left(\frac{\rho_4(\sigma)-1}{2}
                    +\frac{\chi(\sigma)-1}{2}I\right)P\pmod 2 .             \tag{2}
\]
These determine the class since \(V\) is locally trivial. Changing
the unit part toggles the second map by the identity. Comparing two
curves with the same twist cancels that term.

### Two ways to choose primes

We use [Chebotarev](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)
only in finite extensions, specifying a prime above the chosen prime
when a representative of Frobenius is needed.

* With full \(S_3\) image one may prescribe evaluations of a finite
  independent list of global classes in \(V/(\sigma-1)V\) while retaining
  the action of \(\sigma\) on the residual and abelian fields. This is
  [Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9).
* Given finitely many split good primes \(P\) outside \(S\), prescribe
  one of the ramified squareclasses at each, keeping the twist square
  at \(S\). One extra prime suffices. By weak approximation choose \(a\)
  with the required classes, of valuation one at \(P\) and zero at
  the finite places of \(S\). Write \((a)=I J\), \(I=\prod_{p\in P}p\).
  Take the ray modulus on \(S\cup P\) deep enough that elements congruent
  to one are local squares there, with positivity at the real places.
  Choose a fresh prime \(r\) in the ray class of \(J\). Then
  \(rJ^{-1}=(b)\) with \(b\) ray-trivial, and \(d=ab\) works since
  \((d)=Ir\). For full \(S_3\) one may insist \(r\) be a three-cycle.
  The ray field meets the residual field in at most its quadratic
  subfield. Enlarge the modulus to include its conductor. The Artin
  sign of \(J\) is trivial since \(I\) splits and \(a\) is locally
  square at the places supporting that conductor. The two Frobenius
  requirements agree on the intersection. This uses
  [Milne, Chapter V, Theorems 3.5–3.6 and Remark 3.8](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=167)
  and Chebotarev. Without a three-cycle requirement the ray argument
  works for arbitrary good primes. We can avoid any further finite set.

### Proof of (1)

If the four-torsion agrees then at every common good odd prime all
unramified local conditions match. For ramified twists the inertia
argument of (2) still identifies the two-primary points with the
local invariants of \(V\), even without splitting. The connecting map
on these points only uses the four-torsion. Imposing zero at the
remaining fixed places gives a common subgroup of bounded codimension.

Here is also a short reduction if the residual fields differ. Put
\(M=K(E[2])\), \(M'=K(A[2])\). Then \(M\cap M'\) has degree at most
two since \([M':K]\le6\). Start with the local conditions of \(A\).
At each step choose a good prime split in \(M'\) where all current
Selmer classes evaluate to zero and Frobenius on \(E[2]\) is a
three-cycle. The cocycle extension over \(M'\) is elementary abelian
of exponent two. Its Galois closure over \(K\) is still a two-extension
over \(M'\), so its intersection with \(M M'\) over \(M'\) has degree
prime to three. Chebotarev gives the choice. Relaxing at this prime
has local image a Lagrangian transverse to the unramified plane,
because the old Selmer group evaluates to zero. This follows by the
same duality with the other local conditions imposed, or by reducing
the global localisation Lagrangian along the product of those conditions.
Explicitly, for old condition \(Y\) and global image \(Z\) in
\(H_{\rm old}\oplus H_p\), project \(Z\cap(Y\oplus H_p)\) to \(H_p\).
Its orthogonal complement equals itself since
\((Z\cap(Y\oplus H_p))^\perp=Z+(Y\oplus0)\), and its quadratic form
vanishes. Its intersection with the unramified plane is precisely
the localisation of the old Selmer group, even with a strict kernel.
Choosing that ramified plane increases the dimension by two. After
\(m\) steps globalise with one additional prime as above. It costs
at most two dimensions on each side and \(E\) was unchanged at all
\(m\) primes. Equal residual fields give isomorphic modules since
every automorphism of \(S_3\) is inner.

Now fix the common \(V\) and suppose the four-torsion modules differ.
For compatible bases write
\[
          \rho_{A,4}(g)\rho_{E,4}(g)^{-1}=1+2c(g).
\]
The cocycle \(c\) takes values in trace-zero matrices by equality of
the cyclotomic determinants. It is not a coboundary in \(\operatorname{End}V\),
since a coboundary is removed by a basis change \(1+2B\). Moreover
\(H^1(S_3,\operatorname{End} V)=0\). Taking invariants by the normal
group of order three leaves the scalar field \(\mathbb F_4\) acting
on \(V\), and the quotient of order two acts on that field by
Frobenius. The additive norm and difference maps have the same image
and kernel line. Inflation–restriction therefore gives \(c(G_M)\ne0\).
This image is an additive conjugation-stable subspace. It contains
an invertible \(D\). Indeed the three nonzero singular trace-zero
matrices form one orbit of nilpotents, and the sum of any two
distinct ones is invertible.

Enlarge \(S\) so the strict group for \(V\) vanishes. This is possible
by adding finitely many good transposition primes detecting a basis of
the original Selmer group of \(E\), by the evaluation lemma. A strict
class for the enlarged set still belongs to that original group.
Let \(C\) be the Lagrangian of old global localisations at \(S\).
Fix a Lagrangian complement \(L\) of \(C\) for the quadratic structure
of \(E\). Such complements exist by completing a hyperbolic basis.
Use \(L\) as one combined condition, allowing coupling at the old places.

At a fresh split prime \(p\), impose \(L\) at \(S\) and relax at \(p\).
The resulting space has dimension two and maps bijectively by its
inertia coordinate to \(V\). In fact the global image for \(S\cup\{p\}\)
has dimension \(\dim C+2\) and zero strict kernel. Its projection to
the quotient by \(L\) at \(S\) is onto already on the old classes.
Inertia is injective on the remaining kernel by \(C\cap L=0\).
The resulting local plane is totally singular and transverse, so it
is a ramified Kummer plane for \(E\). Call the two resulting basis
classes the classes at \(p\).

Choose \(m\) such primes with \(c(\sigma_p)=D\) and with **all earlier
prime classes evaluating to zero** at each new prime. This last
independence needs proof since prescribing action on both four-division
fields goes beyond abelian labels. Start with any lift in \(G_M\)
giving \(D\). Earlier classes are homomorphisms on \(G_M\).
At any previous prime \(p\), the two classes there send a common
inertia element to a basis of \(V\), and all other prime classes
send it to zero. Both four-torsion representations are unramified
there. Conjugating this inertia element gives all ordered bases
in that pair of slots, leaving the other slots zero.
Their binary span is \(V^2\). Indeed the invertible two-by-two matrices
span all matrices, by adding the identity to elementary shears and
using row permutations. Products of these conjugates therefore correct
every evaluation without changing either four-torsion action. Apply
Chebotarev to the resulting finite data.

The classes at distinct primes now have zero cross evaluations in
both directions. For the reverse direction use reciprocity. The
contributions at \(S\) sum to zero by isotropy of \(L\), the known
direction is zero and the inertia coordinates at the other prime
span the dual of its unramified plane. In the combined relaxation with
condition \(L\), the \(2m\) classes are a basis by the same dimension
argument. Choose the twist matching their ramified planes for \(E\)
and use the extra three-cycle prime. For \(E\) all \(2m\) survive.
For \(A\) none survives by (2), since the difference in each block
is invertible. Replacing the artificial condition \(L\) by each actual
old condition costs at most \(\dim C\) dimensions on either side by
linear algebra. No compatibility between \(L\) and the quadratic forms
of \(A\) is needed. This proves (1).

In particular for \(A=E^t\) the only bounded cases are \(t=1,\Delta\),
where \(K(\sqrt\Delta)\) is the quadratic subfield of \(M\). Indeed
\(c\) is then the scalar twist bit. It vanishes on \(G_M\) exactly
in these two cases, and the vanishing of the group cohomology above
removes the remaining cocycle.

## The full range on one twist family

We now fix \(E\) with full \(S_3\) image and distinct squareclasses
\(t_1,\ldots,t_l\). We can describe exactly which lists
\((s_E(t_i d))_{i=1}^l\) occur. The only pairs that must stay close are
\(t_i t_j=\Delta\). The prescription below allows any linear relations
among the \(t_i\).

Let \(S\) contain infinity, two, the bad primes of \(E\), the ramification
of the \(t_i\) and any further fixed places. Specify the local squareclass
of the common twist \(d\) at \(S\). Choose any global \(d_0\) with these
values. In the sum of the local spaces at \(S\) let \(Y_i\) be the product
of Kummer images for \(E^{t_i d_0}\). Define
\[
             p_i=s_E(t_i d_0)\bmod 2,\qquad
             D_{ij}=d(Y_i,Y_j).
\]

**Theorem (Exact simultaneous dimensions).**
The possible lists are precisely the nonnegative integers \(n_i\) with
\[
 \boxed{\quad n_i\equiv p_i\pmod2,\qquad
 |n_i-n_j|\le D_{ij}\quad\text{if }t_i t_j=\Delta.\quad}                \tag{3}
\]
Every list occurs infinitely often. After fixing \(d_0\), the extra
twist can be taken square at the enlarged old set including its
ramification and ramified solely at good split primes and one three-cycle
prime. If there are no exceptional pairs and the \(p_i\) are even, we
can make the Selmer spaces a direct sum inside \(H^1(K,V)\), disjoint
in sum from any specified finite-dimensional subspace there.

For necessity, a change by a twist square at \(S\) changes parity by
the number of new ramified transpositions modulo two. This number is even
by reciprocity for its Hilbert symbols with \(\Delta\). Indeed outside
\(S\) the quadratic sign field is unramified and its character on a
uniformiser is precisely the Frobenius sign. This proves independence
of \(d_0\). For an exceptional pair, the two Kummer conditions agree
outside \(S\) for **every** \(d\). At split primes \(\Delta\) is locally
square, at three-cycles there is no cohomology and at transpositions
there is just one line for each ramification choice. The common strict
subgroup or the intersection bound gives the inequality. KMR parity
also gives \(p_i+p_j=D_{ij}\bmod 2\) for such a pair.

### Varying an alternating matrix with the old twist

Absorb \(d_0\) into the base curve. Enlarge \(S\) as in the proof of (1)
to include all its bad places, to kill the strict group and to include
ramification of any fixed subspace to avoid. This does not change the
exceptional distances. Write the old quadratic space as
\(U\oplus U^*\), with \(C=U\) the global image, \(L=U^*\) a singular
complement and quadratic form \((u,\xi)\mapsto\xi(u)\).
Let \(x_i\) be the image of \(t_i\) in the space of squareclasses
modulo \(\langle\Delta\rangle\), using coordinates on their span
\(\mathbb F_2^k\). Each \(x\) occurs on at most two curves.

At a fresh split prime choose a basis for inertia coordinates and use the
dual basis for unramified coordinates. Choose one ramified Kummer plane
as the zero of the unramified coordinate. The other is its graph with
matrix \(J=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\),
the only nonzero binary alternating matrix in size two.
For any finite number of such primes, the relaxed global space is a
graph with inputs \(u\) and the pairs of inertia coordinates. Indeed
zero inputs mean an old class lying in \(L\), hence zero. Dimensions
agree by duality. The outputs in \(U^*\) and the duals of the prime
coordinates are given by an alternating matrix, since the graph is
totally singular. The old corner is zero.

Adding one prime permits arbitrary entries linking its two coordinates
to **all** earlier inputs. The earlier basis classes stay fixed, with
zero inertia at the new prime. Their unramified evaluations can be
specified freely by Mazur–Rubin, and reciprocity supplies the transpose.
Simultaneously prescribe the values of the old quadratic characters at
the new prime. The possible functions on \(x_i\) are precisely the
linear forms on \(\mathbb F_2^k\), since the compositum of the old
quadratic fields meets \(M\) in at most its sign field. Fix that abelian
label before the evaluation lemma. The internal block of the graph is
some multiple of \(J\). By choosing the ramified squareclass of the
common twist at this prime we can therefore make the internal block
of the **equations** any
\[
                           (b+\ell(x_i))J.                             \tag{4}
\]
Here the constant absorbs the graph's unknown internal bit. There is
just one choice of \(b\) for all curves together. The old unit parts
give the linear term by (2). The ray argument realises all the chosen
constants at once without disturbing the old places.

We claim that on the old variables \(U\) and any additional even
number of new variables \(W\) we can implement an **arbitrary alternating
matrix \(H_x\) separately at each distinct \(x\)**. In the resulting
equations write
\[
         (\xi,\eta)=H_x(u,w),\qquad (u,\xi)\in Y_i,\quad\eta=0.            \tag{5}
\]
Every solution extends uniquely in the other new coordinates.

To see this, give \(W\) one split prime per pair of coordinates and
initially set all available entries to zero. It suffices to add an
elementary symmetric off-diagonal entry between any two coordinates
\(a,b\), including old ones, multiplied by an indicator
\[
                         [x=y]=\prod_{\nu=1}^k(1+x_\nu+y_\nu).
\]
Use \(k+1\) further split primes, with coordinates \(r_1,\ldots,r_{k+1}\)
and \(s_1,\ldots,s_{k+1}\). Give the \(r,s\) cross block the unit
upper bidiagonal matrix \(T\) with superdiagonal \(1+x_\nu+y_\nu\),
and both like blocks zero. The actual prime pairs are
\((r_\nu,s_{\nu+1})\) and \((r_{k+1},s_1)\), so (4) supplies all
variable entries. The auxiliary matrix is always invertible. Join
\(a\) to \(s_1\) and \(b\) to \(r_{k+1}\). Its Schur complement adds
\((T^{-1})_{1,k+1}=[x=y]\) in the two desired positions and nothing
else. For \(k=0\) use the single constant exchange pair. Disjoint
auxiliary blocks add. This proves (5) with no assumption that the
old characters form an independent list.

### Solving the old intersection conditions

For one \(x\) first choose a Lagrangian \(Z_x\) in the old local space
and a common nonnegative integer \(c_x\) so that
\[
                    n_i=c_x+\dim(Y_i\cap Z_x)\qquad(x_i=x).               \tag{6}
\]
For a singleton take a complement and \(c_x=n_i\). For a pair take
\(c_x=\min(n_i,n_j)\). Order it with \(n_i\ge n_j\), put \(D=D_{ij}\)
and \(t=n_i-n_j\). In hyperbolic coordinates for the pair, \(Y_i\)
uses all the \(e\)'s and \(Y_j\) replaces the first \(D\) by their
dual \(f\)'s. Such coordinates follow by pairing the two quotients
by the intersection and completing the common singular part. Take
\(e_1,\ldots,e_t\) in \(Z_x\), a graph transverse to both halves
on the remaining \(D-t\) pairs, and the \(f\)'s beyond \(D\).
The graph exists because \(D-t\) is even, by the parity relation,
so one can use a sum of exchange matrices. This gives (6).

Put \(P=\operatorname{pr}_U Z_x\), \(b=\operatorname{codim}_U P\).
The Lagrangian is exactly the set
\[
               u\in P,\qquad \xi|_P=B(u,-)
\]
for an alternating form on \(P\), since \(Z_x\cap U^*=P^\perp\)
where the latter denotes the annihilator. In particular
\(\dim(C\cap Z_x)\equiv\dim U-b\bmod2\). The old strict group is
zero, so \(\dim(C\cap Y_i)\equiv p_i\bmod2\).
KMR's three-Lagrangian parity with (6) gives \(b+c_x\) even.

Allocate \(b\) coordinates of \(W\) to multipliers \(\lambda\).
Take \(R:U\to\mathbb F_2^b\) onto with kernel \(P\), and extend \(B\)
alternatingly to \(U\). In (5) use the block
\[
                 \begin{pmatrix}\widetilde B&R^t\\R&0\end{pmatrix}.
\]
It imposes \(Ru=0\) and gives \(\xi=\widetilde B u+R^t\lambda\).
It parametrises \(Z_x\) without repetition. Leave \(c_x\) additional
coordinates entirely free and put perfect exchange pairs on the unused
coordinates. A single sufficiently large even \(W\) works at every
label. Now (6) gives exactly the desired dimensions. For singleton
labels of even parity allocate the free coordinates in disjoint sets
for the different labels. Projection to these inertia coordinates is
then injective on the sum, with each space mapping onto its own block.
This proves the disjointness assertion and finishes (3).

## Eight dimensions from six cubic classes

**Proposition (A common twist at 431).**
Let
\[
 E=[1,-1,1,-9,-8],\quad d=41\cdot479\cdot4787\cdot1493
 =140359756249,\qquad (t_1,t_2,t_3)=(1657,353,569).
\]
For every subset \(I\) of the three indices,
\[
  s_E\left(\prod_{i\in I}t_i\right)=0,\qquad
  s_E\left(d\prod_{i\in I}t_i\right)=6-2|I|.
\]
In particular two curves whose unshifted dimensions vanish can
differ by six under just one common twist.

Here is a direct certificate. As in the
[local calculation for the original curve](HECKE_PAIRED_PATHS.md#the-local-coordinates),
take \(y^3-y-8=0\) and \(\alpha=(3y^2+7y)/8\), a root of the
completed-square cubic. The norm-square classes in the cubic field
give \(H^1(\mathbb Q,V)\) by the splitting of the three-letter permutation
module into the constants and \(V\). For the twist \(D\) the Kummer map
away from the division points is \(D(x-\alpha)\), using the original
\(x\)-coordinate, since the roots on the monic twist scale by \(D\).
The field has class number one. At 431 both valuations must be even
and this suffices. The two residual factors have distinct roots, only
one valuation can be positive for integral \(x\), and the norm forces
even parity. Negative \(x\)-valuation is even by the monic equation.
The even-valuation norm-square space is a line, as is the Kummer image.
At two the norm-square classes qualifying are exactly those with even
valuations and second odd part \(1\bmod4\) in root order \(24,13,27\bmod32\).
Indeed the three points with \(x=0,2,6\) give independent odd parts
\((7,5,3),(1,5,5),(5,5,1)\), exhausting the image by the local index
formula. The only possible nontrivial unit class for \(E\), represented
by \(13-6y\), fails at two. Thus \(s_E(1)=0\).

All \(t_i\) and \(d\) are square at two and 431 and positive.
The \(t_i\) and 1493 are three-cycle primes. The remaining three
primes \(p_j\) in \(d\), in the order displayed, are split, with
\((t_i/p_j)=(-1)^{[i=j]}\). Relaxing at them gives dimension at most
six by the initial zero and the six inertia coordinates. For each
\(p_j\) take two distinct products of two of its three prime ideals.
Generate them with elements of norm \(p_j^2\), using the unit above
to correct the second dyadic component. The
[checker](hecke-slice-profiles/replay/check_selmer_spectrum.py)
verifies both generators are locally square at the other two split
primes. At their own prime the valuation vectors have zero at one
root \(\alpha_h\) and ones elsewhere. For each \(i\ne h\) the ratio
of component \(i\) to \(d(\alpha_h-\alpha_i)\) is a square.
This is the Kummer class of the point at \(\alpha_h\), with the
remaining component forced by the norm. These six classes are
independent by inertia and exhaust the relaxation. Each \(t_i\)
now toggles just one of the three planes to its transverse mate.
This proves the formula without a rank prediction or higher descent.

Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_spectrum.py`
from the repository root with PARI/GP available. The checker also
tests the matrix span in (1), every ordered pair
of labels through five bits and all 44,100 ordered intersection tests
for the 30 Lagrangians in split dimension six with both target
dimensions between zero and six. These finite checks illustrate
the proof. Neither general theorem needs the example.

## Exact primary groups on an infinite character group

Write \(X(A/K)=\Sha(A/K)[2^\infty]\). We first change the binary
Selmer dimension at split primes. We can then change all the higher
pairings at three-cycle primes while keeping the binary classes fixed.

**Theorem (Exact two-primary groups with restricted ramification).**

Let \(E/K\) be an elliptic curve over a number field with full \(S_3\)
image on \(V=E[2]\) and \(s_E(1)=2a\). Fix a finite set \(S\) containing
infinity, two and the bad places. For every finite abelian two-group
\(B\), including zero, infinitely many squareclasses \(d\), square on
\(S\), give
\[
  \operatorname{rank}E^d(K)=0,\qquad X(E^d/K)\simeq B\oplus B .
\]
Put \(b=\dim_{\mathbb F_2}B[2]\) and \(\exp B=2^h\), with \(h=0\)
for \(B=0\). One may take integral representatives with squarefree
principal ideals supported on exactly \(|b-a|\) primes split in
\(K(V)\) and at most \(h+1\) three-cycle primes. The supports can be
nonempty and pairwise disjoint. Within these two Frobenius types,
\(|b-a|\) is the minimum possible number of split primes.

### How the forms determine the group

Use the [lifting rule](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#lifts-and-pairings)
and the [simultaneous prescription of higher pairings](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#a-finite-averaging-argument-for-all-heights).
Suppose the binary dimension is \(2b\). Write
\(B=\bigoplus_{j=1}^b\mathbb Z/2^{e_j}\) with \(e_j\ge1\). Choose a
decomposition of the binary space into planes \(P_j\). At step \(i\)
on \(\bigoplus_{e_j\ge i}P_j\) put the exchange form on each plane
with \(e_j=i\) and zero on the others, with no cross terms. Thus
\[
      \dim F_i=2\#\{j:e_j\ge i\},\qquad F_{h+1}=0 .
\]
For \(B=\mathbb Z/2\oplus\mathbb Z/8\) the dimensions are
\(4,2,2,0\). The first form has rank two. On its radical the second
form vanishes and the third is perfect.

Here is why termination determines the **whole** primary group. For
the final twist write \(X\) for its two-primary group. There is no
\(K\)-rational two-torsion. Positive rank would give a nonzero Kummer
class modulo two lifting from points at every level. Thus the rank is
zero and \(D_i=\operatorname{Sel}_{2^i}=X[2^i]\) by Kummer. An element
of order \(2^{h+1}\) would survive in \(F_{h+1}\) after multiplication
by \(2^h\). Hence \(X\) has exponent dividing \(2^h\), so is finite
by finite descent. The number of factors of exact order \(2^i\) is
\(\dim F_i-\dim F_{i+1}\), giving the asserted double. This also works
when \(F_1=0\). No finiteness of any other part of \(\Sha\) is needed.

### Controlling the ramified primes

*Proof of the theorem.* Start with the local conditions of \(E\).
Change them one prime at a time, keeping the previous choices. At a
fresh split prime \(p\), write \(U_p\) for the unramified plane and
\(R_p\) for the local image after relaxing the condition at \(p\).
It is a Lagrangian by the [reduction in the proof of (1)](#proof-of-1).
The current Selmer space localises onto \(R_p\cap U_p\). With a new
condition \(L_p\) it localises onto \(R_p\cap L_p\), with the very
same strict kernel.

* To increase the dimension by two, choose \(p\) where every current
  class evaluates to zero. Then \(R_p\) is transverse to \(U_p\).
  Select the ramified squareclass giving \(L_p=R_p\).
* To decrease it by two, the current dimension is at least two.
  Choose two independent classes and prescribe their evaluations
  to be a basis of \(V\). Then \(R_p=U_p\), and either ramified choice works.

These evaluations are available by [Mazur–Rubin and Chebotarev](#two-ways-to-choose-primes)
also for the intermediate Selmer structures, since we only prescribe
a linear map on a finite subspace of \(H^1(K,V)\). After \(|b-a|\)
steps realise all the choices by the ray class construction there,
with one extra three-cycle prime. This gives a provisional twist
of dimension \(2b\), since that prime has zero local cohomology.
When \(h>0\), realise the forms above by a further twist at exactly
\(h\) three-cycle primes, protecting \(S\) and the entire provisional
support. For one curve the exterior-square map is always injective.
When \(h=0\) the provisional twist already works. The ray prime gives
nonempty support even if \(a=b=0\). Both constructions give generators
of the indicated squarefree ideals. Repeat with all used primes added
to \(S\). Finally any twist of the claimed rank and group has binary
dimension \(2b\). Each split change costs at most two dimensions and
each three-cycle change costs zero, proving minimality. \(\square\)

### Comparison with the distribution theorem

The unrestricted single-curve existence statement already follows
from [Smith II, Case 2.13, Theorem 2.14 and Example 3.3](https://arxiv.org/pdf/2207.05143v2#page=9).
Take the trivial local tuple on a sufficiently large starting set
containing \(S\). For \(E[2^\infty]\) all quadratic characters are
admissible and favoured. Indeed \(V\) has only the zero and full
submodules, and quotienting by the latter is multiplication by two,
so both Tamagawa ratios are one. The parity character is the sign
on \(S_3\), hence the tuple has the even parity of the trivial twist.
By [Smith I, Definition 4.3 and Example 4.4](https://arxiv.org/pdf/2207.05674#page=23)
the ranks here are exactly \(\dim F_i\), with no torsion correction.
The initial mass at \(2b\) is positive by the even alternating-matrix
limit. Use the definition by random matrices in Case 2.13, with
the [finite count and interpolation details for v2](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex).
Every prescribed transition above has positive probability because
we exhibited a form with that nullity, and zero is absorbing.
This gives positive limiting proportion in Smith's family. The
termination argument removes the possibility of a divisible part.

[Kim and Yu, Theorem 2, Corollary 4 and Remark 5](https://arxiv.org/pdf/2612.30264#page=3)
work for **every** elliptic curve over a number field. They raise the
two-Selmer dimension by \(2n+2\) and the first pairing rank by at least
\(2n\), giving an elementary direct summand and bounded ranks. Under
the extra image and parity assumptions the construction here controls
the support and every elementary divisor. The finite averages give
existence only. Neither quoted single-curve result supplies the common
multiplier in the following argument. The simultaneous construction
and its ramification bounds are internal proofs awaiting independent
review. This comparison makes no claim of priority.

### One multiplier for a finite list

**Theorem (Simultaneous exact two-primary groups).**

In (3) suppose the \(t_i\) are distinct modulo \(\langle\Delta\rangle\)
and every \(p_i\) is even. For arbitrary finite abelian two-groups
\(B_i\) there are infinitely many common \(d\) with the specified
local values such that
\[
 \operatorname{rank}E^{t_i d}(K)=0,\qquad
 X(E^{t_i d}/K)\simeq B_i\oplus B_i\quad\text{for all }i.
\]
The binary spaces can be made independent in \(H^1(K,V)\), with
their sum disjoint from any fixed finite-dimensional subspace there.

*Proof.* Apply (3) with \(n_i=2\dim B_i[2]\) and the indicated
avoidance condition. For the resulting twists the spaces \(S_i\)
are in direct sum, so \(\bigoplus_i\bigwedge^2 S_i\) injects into
the exterior square of their sum, by taking a basis adapted to the
summands. Prescribe the plane forms above simultaneously, using the
largest \(h\) among the targets and the zero form on zero spaces
after termination. Protect all the specified places, all bad places
of the list and the provisional supports. The common adjustment
preserves the marked \(S_i\). If all targets vanish, omit it and
use infinitude in (3). The termination argument applies separately
to every member of this one list. \(\square\)

### Independent prescription on all finite products

**Corollary (Independent prescription on all finite products).**

Let \(E/K,S\) be as in the restricted ramification theorem. For
**each** nonempty finite subset \(I\) of the positive integers assign
any finite abelian two-group \(B_I\), including zero. There are
independent squareclasses \(d_1,d_2,\ldots\), square on \(S\), with
integral representatives generating pairwise coprime squarefree ideals,
such that for every such \(I\)
\[
 \operatorname{rank} E^{d_I}(K)=0,\qquad
 X(E^{d_I}/K)\simeq B_I\oplus B_I,\qquad d_I=\prod_{i\in I}d_i .
\]
The binary Selmer spaces of these twists and the original one are in
direct sum in \(H^1(K,V)\). There is no uniform bound required on the
sizes or exponents of the \(B_I\).

*Proof.* At step \(j\) use all products \(t_J=d_J\) for
\(J\subseteq\{1,\ldots,j-1\}\), including \(d_\varnothing=1\).
Every nonempty product ramifies at a good odd prime used by just one
generator, where \(K(V)\) is unramified. Thus the labels are distinct
even modulo the sign squareclass. The old dimensions are even by
induction, including the original one by assumption.

Apply the finite-list theorem with \(d_0=1\) in (3), enlarging \(S\)
by every previous support. Avoid the sum of all earlier binary spaces
and request \(B_{J\cup\{j\}}\) at \(t_J\). Take the resulting common
multiplier as \(d_j\). The construction in (3) gives a squarefree
principal ideal with a fresh ray prime even when all targets vanish.
The pairing adjustment uses further fresh prime ideals only. Thus
\(d_j\) has nonempty support disjoint from all earlier supports. No
earlier product changes. Each finite subset is settled at its largest
index, and every linear relation would already occur at a finite
step. \(\square\)

In particular \(\operatorname{rank}E(F)=\operatorname{rank}E(K)\)
for every finite intermediate field in this multiquadratic tower,
by decomposing rationalised points into characters. For the curve of
conductor 431 above, the empty product has trivial two-Selmer, so
the rank is zero over every finite subfield of the resulting totally
real extension of \(\mathbb Q\).

## What survives multiplication by the field degree

For an elliptic curve \(B/K\) take a multiquadratic \(F/K\) of
degree \(n\), \(G=\operatorname{Gal}(F/K)\), and let
\(Y=\bigoplus_{\chi\in G^\vee} X(B^\chi/K)(\chi)\) be finite.
For the sum \(i\) of signed restrictions write \(D=\ker i\).

**Proposition (Character relations at arbitrary degree).**
The map \(i\) induces an isomorphism of \(\mathbb Z_2[G]\)-modules
\[
  D^\perp/(D\cap D^\perp)\ \simeq\ nX(B/F)
\]
compatible with the quotient pairing on the left and the pairing
\((nx,ny)\mapsto n\langle x,y\rangle\) on the right. For any power
\(a\) of two, let \(D_a=D\cap aY\), with alternating form
\(\beta_a(d,e)=\langle d/a,e\rangle_Y\). Then
\[
                 |anX(B/F)|=\frac{|aY|}{|D_a|\,|\operatorname{rad}\beta_a|}.
\]
See the [proof in V on integral change of field](../../results/hecke-algebras-and-arithmetic-at-2/volume-v/multiquadratic.tex).
The adjoints use [Morgan–Smith, Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=14)
with Kummer conditions, preserved by restriction and the local norm.
Finite descent first gives finiteness upstairs, without global finiteness
of the odd components. In degree two this gives the [quadratic recursion](HECKE_PAIRED_PATHS.md#elementary-divisors-at-a-quadratic-step).
The kernel need not be binary. Even for \(D=0\) the factors killed by
\(n\) require more data. [Successive quadratic cuts](HECKE_INTEGRAL_SELMER_TOWER.md) prescribe them in a refined tower.

**Theorem (Simultaneous prescription above the degree).**
Let \(E\) over a number field \(K\) have full residual \(S_3\)
image at two, rank zero and finite \(Y_0=X(E/K)\). Give each nonzero vector
\(w\) in \(W=\bigoplus_{j\ge1}\mathbb F_2\) a group
\(Y_w=B_w\oplus B_w\) for any finite abelian two-group \(B_w\).
One can embed \(W\) into the squareclasses of \(K\), with independent
generators of disjoint support, square at any fixed finite set
including all infinite places, so that \(X(E^{d_w}/K)\simeq
Y_w\) and for **every** finite subspace \(U\le W\),
\[
 F=K(\sqrt{d_w}:w\in U),\quad n=|U|,\quad
 \operatorname{rank} E(F)=0,\qquad
 n X(E/F)\simeq\bigoplus_{w\in U}Y_w(\chi_w).
\]
Here \(\chi_w\) is the corresponding sign. Inclusions of subspaces give
the natural inclusions on these groups by restriction. Trace kills
the new summands and multiplies the old ones by the relative degree.
No choice of coordinate basis for the subfield is needed.

Indeed Kummer and perfect alternating duality on \(Y_0\) give even
initial Selmer dimension. Apply the preceding corollary, including
its rank statement. Each nonempty product ramifies outside the
ramification of \(K(V)\), so the sign field cannot lie in the tower.
Since \(F/K\) is abelian, \(F\cap K(V)=K\), so \(E(F)[2]=0\).
Kummer now identifies the two-torsion of each primary group with
binary Selmer. Twist signs disappear on \(V\) and residual restriction
is injective by inflation–restriction. Thus \(D[2]\) is precisely the
space of relations among the binary spaces, zero by the corollary.
Hence \(D=0\) and the proposition applies. Use compatible twist
isomorphisms throughout the tower. Restriction is transitive, and
after restriction back up the trace assertion follows by summing
the signs. Restriction back up is injective on the primary group
by inflation–restriction at each torsion level and Kummer, since
all point groups are finite of odd order.

The [rational special case in V](../../results/hecke-algebras-and-arithmetic-at-2/volume-v/characters.tex)
uses [simultaneous retention in III](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex) with zero retained space
and [successive primes in V](../../results/hecke-algebras-and-arithmetic-at-2/volume-v/kummer.tex). It specialises to \(E=[1,-1,1,-9,-8]\) with \(Y_0=0\).

### Which part of the simultaneous pairing argument is needed?

The number-field results above use finite averages. We record here
the successive prime argument over \(\mathbb Q\) for the later
applications with retained classes and overlapping spaces. In particular
one can impose pairwise quadratic residuosity on the moving primes.
All are positive, \(1\bmod8\), individually square at the fixed
finite places of the batch and of three-cycle Frobenius. Conditional
on any earlier tuple the new residue tests are independent at its
fresh primes by the Chinese remainder theorem and Chebotarev.
The tuple event has limiting mass \(2^{-\binom{s}{2}}\) for \(s\)
prime slots among independent individually admissible choices.

For the comparison in [IV, Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
keep these restrictions as indicators. In each off-diagonal term for
first primes \(p,q\), the remaining primes must be squares at both,
with **no** square test between \(p\) and \(q\). This is the same
problem one step down with two more fixed places. At the final
prime the twisting character is consequently trivial at all previously
differenced places. The principal polarisation on the Weil restriction
comes from the sum of the origin divisors. Its residual module is
filtered by copies of \(V\), so there are no fixed vectors at a fresh
three-cycle. This gives exactly the local hypotheses of
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10).
The commutator producing the translation in (**) fixes all these
abelian labels. The comparison (*) uses
[Morgan–Smith, Theorem 1.3(ii) and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
on the sum and difference isogeny. Varying the lift by an element
of the orthogonal kernel does not change the result. These are
the algebraic inputs to the successive Cauchy–Schwarz argument.
No conductor-ordered error estimate, nontrivial local correction
at an excluded prime, BSD assertion or uniformity over unbounded
height is required. This argument does not audit those stronger claims.

## Prescribing classes on twists with fixed ratios

Dimension one alone does not specify a point modulo doubling. We
can keep the *same global class* while changing the other local
conditions. This also lets several curves use the same class.

**Theorem (Keeping the old Selmer classes).**
Use the hypotheses and old set \(S\) of (3), taking the common
multiplier locally square there. Put \(S_i=\operatorname{Sel}_2(E^{t_i}/K)\)
inside \(H^1(K,V)\). Choose subspaces \(L_i\subseteq S_i\) and put
\(D=\sum_i L_i\). Infinitely many common multipliers \(d\) give
\(\operatorname{Sel}_2(E^{dt_i}/K)=L_i\) for every \(i\) if and only if
\[
             D\cap S_i=L_i,\qquad
             \dim S_i\equiv\dim L_i\pmod 2\qquad\text{for all }i.       \tag{7}
\]
Under (7), if the labels \(t_i\bmod\langle\Delta\rangle\) are distinct, we may
instead obtain \(L_i\oplus N_i\) with **any prescribed even**
\(\dim N_i\), with \(D\oplus\bigoplus_i N_i\) direct. In both
constructions one can use only fresh split primes and a three-cycle
prime outside \(S\).

Indeed parity follows from (3). At a new ramified prime the retained
classes were unramified and now satisfy a transverse condition. They
localise to zero. This holds for their whole span, so every class of
\(D\cap S_i\) must survive on curve \(i\).

For sufficiency use the [coordinates of (5)](#varying-an-alternating-matrix-with-the-old-twist).
After killing the strict group identify \(D\) with its image in \(U\).
In the split quadratic space \(D^\perp/D\) put
\[
      \overline Y_i=((Y_i\cap D^\perp)+D)/D,\qquad \overline U=U/D .
\]
These are Lagrangians by dimension, and
\(\dim(\overline U\cap\overline Y_i)=\dim S_i-\dim L_i\) is even.
For each label choose a singular Lagrangian complementary to all
\(\overline Y_i\) with that label. For two, their mutual distance is
even by three-Lagrangian parity with \(\overline U\). In the pair
coordinates of (6), use the duals on the common part and the graph
of an invertible alternating form on the differing pairs. There are
at most two curves per label. The chosen complement lifts to a Lagrangian \(Z\) in \(D^\perp\) that
contains \(D\) and meets \(Y_i\) exactly in \(L_i\).

Implement \(Z\) as in (6). The multiplier count \(b\) is even by
(7). The map \(R\) kills \(D\), and \(B\) has \(D\) in its radical
because \((D,0)\subset Z\). Extend \(B\) retaining this radical
inclusion. In a basis starting with \(D\), every target matrix has
zero rows there. **Omit all auxiliary blocks incident to these
rows** in the indicator construction. Thus the original global
classes in \(D\) have zero evaluation at every new split prime,
even before elimination. For an intersection vector \((u,0)\) with
\(u\in L_i\), the multipliers are zero by injectivity of \(R^t\),
and all auxiliary coordinates are zero. With zero new inertia and
the same old inputs this is the original class, by strict injectivity.

For distinct labels leave the requested free coordinates in disjoint
blocks of \(W\), separate from the multipliers, pairing unused
coordinates invertibly at each label. Their solutions span \(N_i\).
Projection onto these inertia coordinates proves the claimed
independence. The final ray-class choice can vary the three-cycle
prime infinitely often.

### When a surviving line comes from points

**Corollary (Simultaneous rational Kummer images).**
Over \(\mathbb Q\) assume (7), with each \(L_i\) zero or a line.
There are infinitely many common positive \(d\), square at \(S\),
for which the Kummer images of \(E^{dt_i}(\mathbb Q)/2\) are
exactly \(L_i\). Both the algebraic and analytic ranks are
\(\dim L_i\) and the two-primary Tate–Shafarevich groups vanish.
For distinct labels we can also replace vanishing by
\[
          \Sha(E^{dt_i}/\mathbb Q)[2^\infty]\simeq B_i\oplus B_i
\]
for arbitrary finite abelian two-groups \(B_i\). In particular one
nonzero class common to any number of odd-dimensional \(S_i\) can
be made the generator modulo doubling on **all** the twists.

Here we use the project's external input
[OpenAI, Theorem 1.1](https://raw.githubusercontent.com/openai/math/301488868beec11bfd897168433b0a64f5258559/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026/main.pdf#page=3),
a preprint. The Selmer assertion (7) uses no converse. The case
\(B_i=0\) needs no simultaneous pairing theorem either.

Take \(\dim N_i=2\dim B_i[2]\), omitting the extra spaces for
the vanishing assertion. In the exterior square of the sum,
\[
 \bigwedge^2(L_i\oplus N_i)=(L_i\otimes N_i)\oplus\bigwedge^2 N_i
\]
uses a separate summand for each \(i\), even if the lines coincide.
Thus the exterior squares inject jointly at every subsequent stage.
Use [the successive-prime argument of G and H](#which-part-of-the-simultaneous-pairing-argument-is-needed)
on these finitely many twists, keeping all old places square. As for
[the tower](#exact-primary-groups-on-an-infinite-character-group),
use one plane per cyclic summand of \(B_i\) of order \(2^h\),
zero until the perfect pairing at step \(h\), with all cross terms
and all entries on \(L_i\) zero. The adjustment multiplies \(d\)
alone and preserves the marked binary spaces.

After the last plane disappears the radical stays \(L_i\) forever
by alternation. There is no rational two-torsion. Hence the image
of \(2^j\)-Selmer in binary Selmer is
\(2^{j-1}\operatorname{Sel}_{2^\infty}[2^j]\) by the multiplication
sequence. Its stable value is the two-torsion of the divisible part,
and each drop counts the cyclic factors of that exact length in the
finite quotient. Thus the full Selmer corank is \(\dim L_i\le1\).
The cited converse gives equality of ranks and finiteness of Sha.
Kummer now identifies the stable line, when present, with rational
points modulo doubling, and the finite quotient with primary Sha.
Infinite liftability alone would leave a possible divisible Sha class.

### A graph for any list of binary vectors

On \(E=[1,-1,1,-9,-8]\) at 431 start with \(b\) independent
vertices, meaning an edgeless graph. Fix any finite list of vectors
\(x_i\in\mathbb F_2^b\), repetitions allowed. We can prescribe these
as the rational point classes on the original vertex coordinates,
with zero meaning rank zero. For vector \(i\) attach its own new
vertices with incidence columns a basis of \(x_i^\perp\) for the
dot product. Use no edges within this new set. On the old vertices
and this set the adjacency kernel is exactly \(\langle(x_i,0)\rangle\),
since the columns are independent. Include a separate isolated edge
per set to ensure distinct supports. Choose all primes by
[the graph theorem](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/graphs.tex)
and take the signed products congruent to one modulo four. By
[the whole-space calculation](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
these are precisely the binary Selmer spaces on the same vertex
classes. Their labels are distinct even modulo \(-431\), so the
corollary applies with any \(B_i\). One may also attach the requisite
even numbers of private isolated vertices before applying G and H.
This prescribes arbitrary linear dependencies **across** curves.
It gives no prescription of two independent points on one curve.

## A polynomial test at 431

Fix the vertex at \(73\). Write \(K_3=\mathbb Q[y]/(y^3-y-8)\),
\(\alpha=(3y^2+7y)/8\), \(\xi=73(9-4y)\). This is the vertex
class in the [four-cycle calculation](HECKE_PRIME_DEPTH.md#the-cycle-at-431).
Its norm is \(73^4\), and the valuations over \(73\) are \(2,1\)
in residue degrees \(1,2\). The singleton calculation gives
\(\operatorname{Sel}_2(E^{73})=\langle\xi\rangle\).

Write \(V_\xi\) for the nonzero rational squareclasses \(t\) for
which \(\xi\) comes from a rational point on \(E^t\). Put
\[
 F(u,v)=-55u^4+106u^3v+1323u^2v^2+1262uv^3-1323v^4.
\]
Let \(H\subset\mathbb Q^\times/\mathbb Q^{\times2}\) consist of
the classes \(k\) for which every prime outside \(2,73,431\) of
odd valuation in \(k\) admits a projective zero of \(F\) modulo that
prime. Let \(C\) be the subgroup of classes represented by signed
squarefree integers \(k\) prime to \(2\cdot73\cdot431\), with
\(k\equiv1\bmod4\) and an even number of prime factors of
transposition type in \(K_3\). Both conditions are multiplicative
on these representatives modulo squares.

**Theorem (Common ratios of a binary quartic).**
The set \(V_\xi\) consists exactly of the squareclasses of the
nonzero values \(73F(u,v)\) over \(\mathbb Q\). For any finite list
\(1=k_0,k_1,\ldots,k_s\) in \(C\),
\[
 \exists t\quad tk_i\in V_\xi\ \ (0\le i\le s)
       \quad\Longleftrightarrow\quad k_i\in H\ \ (0\le i\le s).        \tag{8}
\]
In the reverse direction there are infinitely many such \(t\) with
\(t/73\in C\cap H\). We can impose rank one and assign any doubled
finite primary group to each distinct squareclass in the list.
The point assertion uses the low-corank converse above. The necessity
of the prime test holds without the restriction to \(C\).

Start on the monic twist \(Y^2=t^3g(X/t)\), where
\(g(X)=X^3-3X^2/4-17X/2-31/4\). By [cubic descent](#eight-dimensions-from-six-cubic-classes)
the required equation is \(X-t\alpha=\xi z^2\) in \(K_3\).
For \(z=a+by+cy^2\) write \(c_j=[y^j](\xi z^2)\) in the power basis.
We need just
\[
                 8c_1+7t=8c_2+3t=0.                                   \tag{9}
\]
Indeed \(X=c_0\) and \(Y=73^2 N(z)\) work by taking norms.
The same two equations work with any specified nonzero cohomology
class represented by a nonsquare of square norm, changing the
norm square root accordingly.

Eliminating \(t\) gives the conic \(3c_1=7c_2\). It is parametrised by
\[
 4(a,b,c)^t=
 \begin{pmatrix}44&48&-152\\21&3&-119\\9&-1&-59\end{pmatrix}
                    (u^2,uv,v^2)^t .
\]
Substitution gives \(t=73F(u,v)\). The determinant is \(2336\),
so this is a projective isomorphism from the standard conic onto
the displayed one. Scaling \(z\) accounts for all square multiples.
For example \(u=1,3,4\) with \(v=1\) give the following three
rational witnesses with the same Kummer class.

| \(t\) | \(X\) | \(2Y\) |
|---:|---:|---:|
| 95849 | 740074 | −1097917883 |
| 932721 | 4051354 | 8664309191 |
| 1284581 | 8704885 | 42335963392 |

The table checks points only. The rank prescription in (8) may
choose another common multiplier.

At \(t=0\) the four geometric points of (9) in projective \(z\)
are the choices of square roots of the three conjugates of \(\xi\),
up to simultaneous sign (one can use the reciprocals). Taking the
product of the roots equal to \(73^2\) chooses representatives.
This is the affine \(V\)-torsor of \(\xi\). It has full \(S_4\)
action. Indeed \(H^1(S_3,V)=0\) by the normal three-cycle group,
so restriction of the nonzero class to the splitting field of \(g\)
is nonzero. Its image is all translations by irreducibility. The
linear part is \(S_3\). Since \(\operatorname{disc} F=-2^8 73^6 431\),
at every prime under test Frobenius fixes a letter exactly when
\(F\) has a projective zero modulo that prime, equivalently when
\(\xi\) is locally zero. Here the Kummer class is unramified, so
a fixed point for Frobenius suffices. The allowed primes have
density \((1+6+8)/24=5/8\). For any primitive integral pair, a
prime of odd valuation in \(F(u,v)\) divides the value and hence
is allowed outside the three exceptions. Taking ratios proves
necessity in (8).

Conversely start on \(E^{73k_i}\). At the new support of \(k_i\)
the class \(\xi\) is locally zero. At \(73\) both twists have the
unique ramified line. At \(431\) the condition remains unramified
and at two an unramified twist preserves the finite flat group
scheme on two-torsion. The real cohomology is zero since complex
conjugation acts as a transposition. Thus \(\xi\) survives by
the same [local argument](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
as for the graph kernels. The change in Selmer parity is zero by
the transposition condition and KMR. After deleting repetitions
the labels are distinct modulo \(-431\) by valuation at \(431\).
Apply the corollary with every line equal to \(\langle\xi\rangle\).
The multiplier \(t/73\) is square at the old places and uses only
split and three-cycle primes. It lies in \(H\) by survival of the
class at its new ramification. This proves (8).

For a negative test, \(79\cdot239\) lies in \(C\) but fails at
\(79\), where \(F\) is irreducible. At \(239\) the factor degrees
are \(1,1,2\). Both primes are transpositions in the cubic field.

The construction even gives a single infinite list of independent
positive classes \(d_j\) such that **every** twist \(73d_I\), for
\(I\) finite and \(d_I=\prod_{j\in I}d_j\), has rational Kummer
image \(\langle\xi\rangle\) and rank one. At each step use (8)
on all previous products, taking \(d_j=t/73\) with fresh support.
One can prescribe arbitrary doubled primary groups on the new
products. The empty product is fixed, with trivial primary group.
Independence follows by avoiding the finite old span.

### An existential definition without a local promise

Equation (9) already tests common point witnesses. With variables
\(k_i\), take one triple per twist, put \(t_i=tk_i\) in (9) and
require \(t\ne0\) by an inverse. For nonzero inputs these are
quadratics, so summing their squares gives one integer polynomial
of degree four. Such a witness asserts membership of the marked
classes. It does not certify that they exhaust the Mordell–Weil
spaces, or impose a Sha group on a given witness.

For **all** \(k\in\mathbb Q\) the following polynomial defines the
inverse image of \(H\) in \(\mathbb Q^\times\). Take
\((r_1,\ldots,r_5)=(2,73,431,239,-1)\). Use the equations
\[
 e_j(e_j-1)=0,\quad h_0=tk,\quad
 h_j=h_{j-1}(1+(r_j-1)e_j),\qquad tU=h_5W=1
\]
and (9) for \(t,h_5\) with separate triples. The sum of the squares
of these 17 residuals has degree four and 20 existential rational
variables besides \(k\). Necessity follows from the unrestricted
direction of (8), as each \(r_j\) belongs to \(H\). Conversely adjust
the valuations at the first three primes to even, then correct the
transposition count with \(239\) and finally the sign for the residue
modulo four. The adjusted ratio is in \(H\cap C\), so (8) applies.
The same \(t\) works for any finite list with separate adjustments.

There is a useful independent check on the definability claim.
The support group alone has a smaller norm description, with
**no Selmer converse**. Let \(L\) be generated by a root of
\(X^4-X^3-28X^2+5X+171\), the reduced field of \(F(X,1)\). Then
\[
     k\in H\quad\Longleftrightarrow\quad
     k=2^e s^2 N_{L/\mathbb Q}(w),\quad e\in\{0,1\},\
             s\in\mathbb Q^\times,\ w\in L^\times .                    \tag{10}
\]
Indeed an odd norm valuation requires a prime of odd residue
degree, which in degree four implies a degree-one prime. Conversely
remove squares and the factor at two. Choose a degree-one prime over
each remaining factor, possible also at \(73,431\). The field has
class group of order two. The quotient of the two primes over \(73\)
has norm one and nontrivial class, so it corrects any ideal-class
obstruction. A unit of norm \(-1\) corrects the sign. This proves
(10), an existential equation on writing out the norm, imposing
nonvanishing and imposing \(e(e-1)=0\) with \(2^e=1+e\).
What (8) adds is simultaneous representation by a common translate
of a **binary** form, with control of rational points on the twists.

### Checks and comparison

Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py`
for the vertex and the four-cycle. This PARI/GP check reproduces the
polynomial identities and the number-field inputs of (10). The
class group uses `bnfcertify` without a GRH assumption.

```gp
test(b)=if(!b,error("431 Kummer check"))
f=y^3-y-8; a=Mod(y,f); t=(3*a^2+7*a)/8; u=73*(9-4*a);
test(t^3-3*t^2/4-17*t/2-31/4==0 && norm(u)==73^4)
F=-55*x^4+106*x^3+1323*x^2+1262*x-1323;
Z=(44*x^2+48*x-152)+(21*x^2+3*x-119)*a+(9*x^2-x-59)*a^2;
test(matdet([44,48,-152;21,3,-119;9,-1,-59])==2336)
D=73*F; X=lift(u*(Z/4)^2+D*t); Y=73^2*polresultant(f,liftall(Z/4),y);
test(X==11826*x^4+48326*x^3+80519*x^2+232286*x+367117)
test(Y^2==X^3-3*D*X^2/4-17*D^2*X/2-31*D^3/4)
for(i=1,3,print(subst([D,X,2*Y],x,[1,3,4][i])))
test(poldisc(F)==-2^8*73^6*431 && polisirreducible(Mod(1,79)*F))
test(kronecker(-431,79)==-1 && kronecker(-431,239)==-1)
test(Vec(apply(poldegree,factor(Mod(1,239)*F)[,1]))==[1,1,2])
R=polredabs(F); test(R==x^4-x^3-28*x^2+5*x+171)
b=bnfinit(R); test(bnfcertify(b) && b.cyc==[2] && b.disc==-431*73^2)
test(vecmin(apply(norm,b.fu))==-1)
P=idealprimedec(b,73); test(#P==2 && P[1].f==1 && P[2].f==1)
test(bnfisprincipal(b,P[1],0)!=bnfisprincipal(b,P[2],0))
test(vecmin(apply(z->z.f,idealprimedec(b,431)))==1)
```

[Bhargava and Burungale, Theorem 2.3](https://arxiv.org/pdf/2611.16130v2#page=5)
take coprime positive squarefree \(j,k\), respectively \(7,1\bmod8\),
each square at the primes of the other. On the split two-torsion
curves \(Y^2=X^3-D^2X\), for \(D=n,nk\), they prescribe
\(X\in j\mathbb Q^{\times2}\) with \(Y\ne0\), rank one and odd
Sha order for infinitely many positive squarefree \(n\equiv5\bmod8\)
divisible by \(j\) and prime to \(k\). They use a genus-point
criterion for positivity. The earlier
[OpenAI parity construction, Section 3](https://github.com/openai/math/blob/main/preprints/Hilberts-tenth-problem-over-the-rational-numbers-September-24-2026/build/sections/03-parity.tex)
uses two twists of \(Y^2=X(X-1)(X+3)\), simultaneous descent
matrices and a converse. Here the module is irreducible, the mark
is a full cubic squareclass and the number of ratios is arbitrary.
Neither calculation gives the other's local conditions.

The [comparator](https://github.com/elliotglazer/diophantine-z-q/tree/975b4ad3172a5ecda36576447bbfb19f696e8a47/comparator)
concerns the final logical statements. Its repository's
[version 23, Section 2](https://github.com/elliotglazer/diophantine-z-q/blob/975b4ad3172a5ecda36576447bbfb19f696e8a47/manuscripts/quartic_v23.tex)
explains the use of the two points in a pole restriction. Our
predicate only sees squareclasses. It ignores even changes of
valuation, so it cannot by itself distinguish \(1\) from \(1/p^2\).
A replacement for their denominator argument would require a
separate encoding. We do not obtain a definition of the integers
from this predicate alone.

## The obstruction when other old classes must stay

The condition \(D\cap S_i=L_i\) in (7) is necessary for the
**whole Selmer space** to be \(L_i\). For rational images we
can leave extra classes in Selmer and pair them off. The remaining
obstruction can be read on the original curves, before choosing
the common twist.

**Theorem (A first pairing test for rational lines).**
Let \(E/\mathbb Q\) have full \(S_3\) image at two. Fix \(S,t_i,S_i\)
as in (7), with the labels distinct modulo \(\langle\Delta\rangle\).
Fix lines or zero spaces \(L_i\subseteq S_i\), put \(D=\sum_i L_i\),
\(M_i=D\cap S_i\), and write \(\beta_i\) for the initial binary
Cassels–Tate form on \(S_i\). The following test is necessary and
sufficient for a common multiplier square at \(S\) to give exactly
these rational Kummer images with finite primary Sha.
\[
 \begin{split}
 \dim S_i&\equiv\dim L_i\pmod2\quad\text{for each }i,\\
 \sum_i\beta_i(w_i)&=0\quad\text{whenever }w_i\in L_i\wedge M_i,\
                         \sum_i w_i=0\text{ in }\bigwedge^2 D.        \tag{11}
 \end{split}
\]
When it passes there are infinitely many such multipliers. With
\(a_i=\dim M_i-\dim L_i\) we can arrange
\(\Sha[2^\infty]\simeq(\mathbb Z/2)^{2a_i}\) on twist \(i\).
These sizes are sufficient. We make no minimality claim.
Sufficiency uses Theorem G and the low-corank converse. It needs
no higher pairing distribution.

**Variation on the retained spaces.**
Let \(d\) be square at \(S\), and assume all \(L_i\) survive in
binary Selmer. At each new ramified prime the whole of \(D\)
localises to zero, as in (7), so \(M_i\) survives on curve \(i\).
We claim the changes on \(\bigwedge^2 M_i\) are restrictions of
one functional on \(\bigwedge^2 D\).

Here the new primes can even split completely.
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
assumes fixed-point-free Frobenius. Instead use
[Morgan–Smith, §8.2, (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35)
on the intersection of the two Selmer groups and compute the sum
of their pairings as in Morgan (3.5)–(3.6). Choose cocycles linearly
on \(D\). For \(a,b\in M_i\) take a primitive \(\gamma_{ab}\) of
their Weil cup product unramified outside \(S\), as in
[Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
At each new ramified \(p\), choose \(P_a\in V\) linearly in \(a\in D\)
with \(a(g)=(g-1)P_a\) on the decomposition group. Such a section
exists by local vanishing. In the induced-module sequence (8.4)
the local lift of \(a\) can be the coboundary of \(1\otimes P_a\),
which projects to \(a\) and belongs to the local condition. Thus
the summand in (3.6) is the local invariant of the twisting
character cupped with the unramified character
\[
           g\longmapsto\gamma_{ab}(g)+e(P_a,b(g)),
\]
where \(e\) is the additive Weil pairing. Indeed the difference
from the cochain \(1\otimes a\) in the kernel is the twisting
character cupped with \(P_a\). The local invariant is the displayed
character evaluated at Frobenius. It is independent of the choice
of \(P_a\) since \(b\) too is locally a coboundary. At \(S\) the
twist is trivial and at other unramified good primes the cochains
and local lifts are unramified, giving zero in either case.

For a zero sum of wedges, the sum of the corresponding tensors
is a sum of squares \(x\otimes x\) in \(D\otimes D\). For each
square use the primitive \(g\mapsto q(x(g))\), where \(q\) is
one off zero and zero at zero on \(V\). It polarises to \(e\)
and is invariant. Since \(x(g)=(g-1)P_x\) locally,
\(q(x(g))=e(P_x,x(g))\). Linearity of the chosen sections therefore
cancels the local corrections with the square primitives. The sum
of the original primitives differs from their replacements by a
global quadratic character unramified outside \(S\). Its sum on
the new Frobenius elements vanishes by reciprocity with \(d\).
This proves the claim without any assertion about the variation
on discarded classes.

**Necessity.**
Finite primary Sha has even binary dimension by perfect alternating
duality, so parity follows from (3). Rational classes are in the
radical. The variation claim then gives (11).

**Sufficiency.**
Repeat the construction of (7) with \(D\) retained and intersections
\(M_i\). For each label separately choose a complement in
\(D^\perp/D\). Now the multiplier count has parity
\(\dim S_i-\dim M_i\). Allocate \(a_i\) free inertia coordinates
for this label, disjoint from all other free blocks and multipliers.
Their number plus the multiplier count is even by (11), so unused
coordinates can still be paired. This gives
\(S_i'=M_i\oplus N_i\), with \(\dim N_i=a_i\) and
\(D\oplus\bigoplus_i N_i\) direct. In particular an odd number of
free coordinates causes no problem.

By the variation claim, (11) still holds with the new forms
\(\beta'_i\). Hence their values on \(L_i\wedge M_i\) define a
single functional on the sum of these subspaces. Extend it to
\(\bigwedge^2 D\). Adding it makes every \(L_i\) radical on \(M_i\).
The changes on \(M_i\otimes N_i\) and \(\bigwedge^2 N_i\) are
independently available because of the direct sum. Set the resulting
forms to pair \(M_i/L_i\) perfectly with \(N_i\), with zero entries
on \(L_i\otimes N_i\) and on \(\bigwedge^2 N_i\). This gives
radical exactly \(L_i\) whatever the form on \(M_i/L_i\). Testing
against \(N_i\) first forces the old component into \(L_i\), then
testing against \(M_i\) kills the new component. Theorem G realises
this single change by a common three-cycle prime. Include \(S\) and
the intermediate ramification among its square conditions as in the
[successive-prime argument](#which-part-of-the-simultaneous-pairing-argument-is-needed).
All subsequent forms on \(L_i\) vanish. The lifting and converse
argument above proves the assertion.

If desired add another private even-dimensional block to each
\(N_i\) before the first pairing. Use the extra planes exactly as in
the rational Kummer corollary, orthogonal to the construction above.
From the second stage onwards every surviving wedge has a private
coordinate. Thus H applies after fixing the compatible first forms
and appends any \(B_i\oplus B_i\) to the displayed primary groups.

### Fix the twist ratios before choosing the vectors

At 431 choose an odd number \(b\) of edgeless vertices, let \(T\)
be their signed product and \(U\) their common coordinate space.
There are independent positive squareclasses \(q_1,q_2,\ldots\)
such that all \(E^{Tq_I}\) for finite products, including \(I=\varnothing\),
have binary Selmer space \(U\) and **the same first pairing**.
Indeed at each step apply G to the old finite list with zero
change and choose a fresh admissible prime.

Now fix any finite number of these ratios. Only **afterwards**
assign each one any nonzero vector in \(U\). One common positive
multiplier makes every assigned vector the unique nonzero rational
class modulo doubling on its twist. To see this take \(D=U\)
throughout the sufficiency proof (it only has to contain the chosen
lines). The first forms agree, so (11) holds automatically. All
ranks are one and each primary group can be taken to be
\((\mathbb Z/2)^{2(b-1)}\). Thus every labelling of a finite cube
by \(2^b-1\) nonzero marks is possible with ratios fixed in advance.
The multiplier can depend on the labelling and on the finite cube.

There is also a sharp negative test on the same initial graph.
For \(b\ge3\), instead choose one admissible prime giving a change
of one on \(e_1\wedge e_2\), possible by G. Asking for \(e_1\)
on the original twist and \(e_2\) on this second twist fails (11)
on that very wedge. No common multiplier square at the old places
can even put both classes in the respective rational images.

### An exact point predicate under the parity hypothesis

Assume the first line of (11). The second line now tests even
the **existence of points representing the requested nonzero
classes**, without putting any rank or finiteness condition in
the query. Necessity above used only that these points pair
trivially with all of \(M_i\). Sufficiency produces witnesses
with the stronger rank and group conclusions.

At 431 use (9) for each nonzero mark with its own cubic
representative, omitting zero marks. For the graph vectors these
representatives are \(\prod_j \xi_j^{x_{ij}}\), using the vertex
classes \(\xi_j\). With \(l\) nonzero marks this takes \(2l+1\)
quadratics in \(3l+2\) rational unknowns, including the inverse
of \(d\), before imposing the local conditions. The twist parameters
are \(dt_i\) with \(t_i\) fixed.

For completeness the old square conditions are polynomial as well.
Take \(d\) a sum of four rational squares and for each finite \(p\in S\)
write
\[
        d=z_p^2(1+c_p u_p),\qquad u_p\in\mathbb Z_{(p)},\quad
        c_2=8,\quad c_p=p\quad(p\ne2).
\]
These are equivalent to the local conditions by Hensel's lemma and
approximating a local square root by \(z_p\in\mathbb Q\).
Use [Poonen, Lemma 2.4 and Remark 2.5](https://arxiv.org/pdf/math/0703907#page=3)
to encode \(\mathbb Z_{(p)}\). For two distinct positive primes
\(a\equiv1\bmod4\) nonsquare at \(p\) (take \(a\equiv5\bmod8\)
at two), the two quaternion algebras \((a,p)\) ramify at \(p,a\)
by reciprocity. Sum their two sets \(T_{a,p}\) to get
\(\mathbb Z_{(p)}\). Each \(T_{a,p}\) consists of two traces \(2x\)
added to an integer from \(0\) to \(2309\), where each trace has
its own witnesses for \(x^2-a y^2-p z^2+ap w^2=1\).
The finite choice is encoded by a vanishing product. Introducing
variables for intermediate products and summing squared residuals
again gives one quartic after clearing denominators. In particular
the negative example concerns a polynomial system with the local
constraints included.
