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
of one curve. We combine this with successive lifting to prescribe rational primary
groups and all cyclic factors above the field degree in one tower.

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

**Corollary (Independent prescription on all finite products).**
Let \(E/\mathbb Q\) have full \(S_3\) image and even \(s_E(1)\).
For **each** nonempty finite subset \(I\) of the positive integers
assign any finite abelian two-group \(B_I\), including zero.
There are independent positive squareclasses \(d_1,d_2,\ldots\)
with pairwise coprime squarefree representatives, square at two and all
original bad places, such that for every such \(I\)
\[
 \operatorname{rank} E^{d_I}(\mathbb Q)=0,\qquad
 \Sha(E^{d_I}/\mathbb Q)[2^\infty]\simeq B_I\oplus B_I,\qquad
                  d_I=\prod_{i\in I}d_i .
\]
There is no uniform bound required on the ranks or exponents of the
\(B_I\). The binary Selmer spaces of these twists and the original
one are in direct sum in \(H^1(\mathbb Q,V)\). For the curve of
conductor 431 above, the empty product has trivial two-Selmer and
the curve has rank zero over every finite subfield of the resulting
totally real multiquadratic extension.

This application uses the project's simultaneous lifting theorems
[G](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
and [H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Only their [successive prime-selection argument](#which-part-of-the-simultaneous-pairing-argument-is-needed) is needed. The dimension
results (1) and (3) are independent of these inputs. For comparison,
[Kim and Yu, Theorem 2](https://arxiv.org/pdf/2612.30264#page=3)
give growth of the first pairing rank for twists of a single elliptic
curve over an arbitrary number field. Here we prescribe entire groups
subject to multiplicative identities among the twists.

Suppose the first \(j-1\) squareclasses have been fixed. The old products,
including one, are distinct modulo the sign squareclass, because each
generator has a private good ramified prime unramified in the
sign field. Every old dimension is even. Apply (3) with \(d_0=1\)
to the old list, requiring local squareness at all previous supports
and avoiding the sum of all earlier Selmer spaces. For each \(I\)
with maximum \(j\) request dimension \(2\dim B_I[2]\) on the
corresponding new twist. We obtain a provisional common multiplier.
Its new ramification ensures independence even when every target is zero.

All curves in this finite new list have the same marked \(V\) and
Weil pairing. Their Selmer spaces \(S_I\) are in direct sum.
Thus \(\bigoplus_I\bigwedge^2 S_I\) embeds in the exterior square
of their sum, and this remains true on every list of subspaces.
For each cyclic summand of order \(2^h\) in \(B_I\), allocate
a plane in \(S_I\). Prescribe the successive alternating forms
to be zero on that plane until step \(h\) and perfect there at step
\(h\), with zero cross terms. The next space is the radical, so
the plane then disappears. G and H give these forms simultaneously
on a common further twist supported on three-cycle primes. Indeed
at each step every nonzero character of the prescribed entries has
nonzero total wedge, even after imposing the earlier forms. A finite
set of extra local square requirements is allowed by including it
in the fixed square labels in the proofs. One can take as many
individually admissible primes as the greatest height in this batch,
using distinct successive ranges. With no planes the adjustment can
be omitted. At the old places the adjustment is square, at its own
primes the local cohomology vanishes, and at the remaining good odd
primes the conditions are unramified. Hence the marked spaces are
unchanged.

By the [lifting rule](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex),
termination excludes positive rank and counts two factors of order
\(2^h\) for each plane removed at \(h\). Multiply only the provisional
generator by the adjustment to form \(d_j\). This finishes a finite
step with no change to earlier products. Every finite subset is
settled at one step. The rank assertion over subfields follows by
decomposing rationalised points under the finite character group.
No uniform density in \(j\) or assertion about the full primary group
over those subfields follows from this induction.

## What survives multiplication by the field degree

For an elliptic curve over a number field \(K\), let
\(X(B/K)=\Sha(B/K)[2^\infty]\). Take a multiquadratic \(F/K\) of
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
See the [proof in V, Chapter 4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-v/multiquadratic.tex).
The adjoints use [Morgan–Smith, Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=14)
with Kummer conditions, preserved by restriction and the local norm.
Finite descent first gives finiteness upstairs, without global finiteness
of the odd components. In degree two this gives the [quadratic recursion](HECKE_PAIRED_PATHS.md#elementary-divisors-at-a-quadratic-step).
In general \(D\) need not be a binary space. Even when it is zero
the formula does not recover the factors killed by \(n\).

**Theorem (Simultaneous prescription above the degree).**
Let \(E/\mathbb Q\) have full residual \(S_3\) image at two, rank
zero and finite \(Y_0=X(E/\mathbb Q)\). Give each nonzero vector
\(w\) in \(W=\bigoplus_{j\ge1}\mathbb F_2\) a group
\(Y_w=B_w\oplus B_w\) for any finite abelian two-group \(B_w\).
One can embed \(W\) into the positive squareclasses, with independent
generators of disjoint support, so that \(X(E^{d_w}/\mathbb Q)\simeq
Y_w\) and for **every** finite subspace \(U\le W\),
\[
 F=\mathbb Q(\sqrt{d_w}:w\in U),\quad n=|U|,\quad
 \operatorname{rank} E(F)=0,\qquad
 n X(E/F)\simeq\bigoplus_{w\in U}Y_w(\chi_w).
\]
Here \(\chi_w\) is the corresponding sign. Inclusions of subspaces give
the natural inclusions on these groups by restriction. Trace kills
the new summands and multiplies the old ones by the relative degree.
No choice of coordinate basis for the subfield is needed.

Indeed the hypotheses give even initial Selmer dimension. The private
inertia coordinates in the preceding prescription give independence
including the empty product. The negative of a twist isomorphism
acts identically on the residual module. Thus \(D[2]\) is precisely
the relation space on the common binary Selmer classes by Kummer
and inflation–restriction. The sign field cannot lie in the tower
by private ramification, so the latter restriction is injective.
Hence \(D=0\). The trace assertion follows by summing the signs.
The [full construction in V, Chapter 10](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-v/characters.tex)
includes a shorter argument for the even, distinct-label case of (3).
It specialises to \(E=[1,-1,1,-9,-8]\) with \(Y_0=0\).

### Which part of the simultaneous pairing argument is needed?

Use only successive prime limits for a finite batch. In particular
one can impose pairwise quadratic residuosity on the moving primes.
All are positive, \(1\bmod8\), individually square at the fixed
finite places of the batch and of three-cycle Frobenius. Conditional
on any earlier tuple the new residue tests are independent at its
fresh primes by the Chinese remainder theorem and Chebotarev.
The tuple event has limiting mass \(2^{-\binom{s}{2}}\) for \(s\)
prime slots among independent individually admissible choices.

For the comparison in [IV, Theorem H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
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
