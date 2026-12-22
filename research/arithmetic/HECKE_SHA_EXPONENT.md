# The largest exponent over a totally real multiquadratic field

Let \(E=[1,-1,1,-9,-8]\), \(A=E^{(-17447)}\),
\(T=A^{(19417)}\), \(V=T[2]\), and write
\(X(B/K)=\Sha(B/K)[2^\infty]\). The [19417 calculation](HECKE_PRIME_PAIRING.md#the-local-obstruction-at-19417)
and [the lifting rule](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability)
give rank zero and \(X(T/\mathbb Q)=(\mathbb Z/4)^2\).
The residual image is \(S_3\) with quadratic subfield
\(\mathbb Q(\sqrt{-431})\).

For a fixed curve, [the Brauer tower](HECKE_BRAUER_TOWER.md)
applies this trace calculation to the double of the 19417 torsor.
It also gives a different nested construction with trivial primary
groups on the nonidentity characters and minimum detecting Brauer
order four times the field degree.

**Theorem (Maximum over all totally real multiquadratic fields).**
Let \(n=2^r\), \(r\ge1\). Among totally real multiquadratic fields
\(F/\mathbb Q\) of degree \(n\) for which **every** rational
character twist \(T^\chi\) has rank zero and
\[
                       X(T^\chi/\mathbb Q)=(\mathbb Z/4)^2,
                                                                  \tag{1}
\]
the maximum exponent of \(X=X(T/F)\) is \(4n\).
Infinitely many such fields attain it, with \(T(F)\) of rank zero.
One can attain the maximum with
\[
             nX\simeq\bigoplus_{\chi}(\mathbb Z/4)(\chi)^2       \tag{2}
\]
over \(\Lambda=\mathbb Z_2[G]\), \(G=\operatorname{Gal}(F/\mathbb Q)\).
Here \(g\) acts by \(\chi(g)\) on the indicated summand.
In particular exactly \(2n\) cyclic factors have order \(4n\)
and every other factor is killed by \(n\).

The type of prime matters. Over biquadratic fields made solely
from the [admissible primes of the cube argument](HECKE_PAIRING_CUBES.md#the-family-and-the-meaning-of-probability),
the maximum is eight. Both integral modules there, and the sharp
bound in every degree in that family, are proved in
[the equal-four calculation](HECKE_EQUAL_FOUR.md). Here we first
introduce **transposition** primes. They move the rational Selmer
planes. Three-cycle primes then control the lifting pairings without
moving those planes. Below we give a biquadratic construction with
\(X=(\mathbb Z/16)^8\) and compute the two integral actions.

## The last doubling is a sum of exterior squares

The character isogeny gives rank zero and finite \(X\) under (1).
Indeed the map to the product has kernel killed by \(n\), finite
by finite descent. No intermediate field has rational two-torsion
on any twist, since \(F\) is disjoint from the residual field.
Let \(i_\chi,t_\chi\) be signed restriction and trace between the
rational primary group and \(X\), in that order. They are adjoint
for perfect alternating pairings by
[Morgan–Smith, Theorem 1.3(ii), Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
and [Shapiro compatibility](https://arxiv.org/pdf/2206.13403#page=13).
Character orthogonality gives
\[
 i_\chi t_\chi=\sum_{g\in G}\chi(g)g,\qquad
                   \sum_\chi i_\chi t_\chi=n .
\]
This proves the upper bound. No descent of invariant local
conditions has been assumed.

Put \(S_\chi=\operatorname{Sel}_2(T^\chi/\mathbb Q)\subset H^1(\mathbb Q,V)\).
These are planes. Restriction embeds their span in \(X[2]\) by
inflation–restriction and Kummer. Let \(\omega_\chi\) be the unique
nonzero element of \(\bigwedge^2 S_\chi\). Then
\[
 \exp X=4n\quad\Longleftrightarrow\quad
 \sum_\chi\omega_\chi\ne0
       \quad\text{in }\bigwedge^2\Big(\sum_\chi S_\chi\Big).     \tag{3}
\]
Indeed \(x\in X\) induces a binary functional \(l_x\) on this span
by pairing against restriction. Every functional occurs by
perfectness. For \(x,y\in X\),
\[
  \langle 2nx,y\rangle =
       \tfrac12\sum_\chi (l_x\wedge l_y)(\omega_\chi)
                      \quad\text{in }\mathbb Q_2/\mathbb Z_2 .
\]
On each rational \((\mathbb Z/4)^2\) take symplectic generators
with pairing \(1/4\). Pairing their doubles with a trace reads
its two coefficients modulo two in reversed order, proving the
identity. [Contraction gives the exact multiplicity](HECKE_SHA_MULTIPLICITY.md) and sharp prime budgets.

If the planes form a direct sum, the sum of the \(i_\chi\) is
injective on elements killed by two, hence injective. The joint
trace is then onto by duality. Their composite gives (2). In this
case the invariant rational subgroups need not exhaust all signed
invariants. Applying the principal presentation for the admissible
family here would lose classes.

## Constructing independently moving planes

We give the local argument because the graph here concerns Kummer
conditions of twists. The graph for raised newforms uses different
local lines.

### A matrix for switching the Kummer conditions

Fix the original bad places of \(T\), two and infinity as
\(\Sigma_0\). At a fresh good odd prime with transposition
Frobenius, \(H^1(\mathbb Q_p,V)\) is a hyperbolic plane for the
canonical quadratic form. Its two isotropic lines are the
unramified line \(L_p\) and a unique transverse line \(M_p\).
Every ramified quadratic twist selects \(M_p\), regardless of
the unit part. Every unramified twist selects \(L_p\).
These facts use [Klagsbrun–Mazur–Rubin, Lemma 3.7, Lemmas 5.2 and
5.4 and the proof of Proposition 5.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=17).
Here \(p\) denotes the **place**, their coefficient prime is two
and their local fixed dimension is one. The common quadratic form,
including at the unchanged places, permits arbitrary switches of
these lines as Selmer structures before any global twist is chosen.

Choose two auxiliary transposition primes \(R_1,R_2\) with
unramified evaluations dual to a basis \(a_1,a_2\) of
\(\operatorname{Sel}_2(T/\mathbb Q)\). We use
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
and Chebotarev throughout. For a finite independent list of
classes and a fixed transposition \(\sigma\), their evaluations in
\(V/(\sigma-1)V=\mathbb F_2\) can be assigned arbitrarily while
retaining the action of \(\sigma\) on any fixed finite abelian
extension. Only finitely many cocycle fields are needed at each
choice. We exclude previously used and ramified primes.

Switch both roots \(R_i\) to \(M_{R_i}\), leaving the old places
unchanged. This Selmer group is zero. Pairing with \(a_i\) by
global reciprocity kills the ramified coordinate at \(R_i\).
The remaining class belongs to the original plane and vanishes
at both roots. For any further transposition prime \(q\), switching
also at \(q\) now gives dimension one. It is at most one by
localisation modulo \(L_q\), and odd by
[Klagsbrun–Mazur–Rubin, Theorem 3.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9)
since one Lagrangian line changed transversely. Denote the
nonzero class by \(a_q\). It is ramified at \(q\).

Index the roots by \(1,2\). At each vertex take the local line
of the zero Selmer structure as the first coordinate and the other
isotropic line as the second. The classes \(a_v\) have second
coordinates the standard basis vectors. They form a basis after
relaxing precisely these places, since the kernel of all second
coordinates is zero. Their first coordinates form a symmetric
matrix \(M\) by reciprocity. Its diagonal and the entire root
corner vanish. Restoring both roots to \(L\) and switching the
other vertices in a set \(U\) to \(M_q\) therefore gives
\[
 \left\{\sum_{v\in J} z_v a_v : z\in\ker M[J]\right\},
                   \qquad J=\{1,2\}\cup U.                     \tag{4}
\]
Every prescribed adjacency matrix with these zero entries occurs.
At a new \(q\), evaluation of the existing independent classes
specifies all off-diagonal entries in its row. Reciprocity fills
the column.

Choose the nonroot primes to be \(1\bmod8\), nonsquares modulo
431 and squares at the other original odd primes, and pairwise
quadratic residues. The labels at 431 ensure transposition
Frobenius since the sign field is \(\mathbb Q(\sqrt{-431})\).
They are compatible with all the evaluations above. Indeed first
choose a residue class by the Chinese remainder theorem, lift its
cyclotomic automorphism to the compositum with the residual
field, and then use Lemma 3.5. The intersection with the abelian
field is exactly the sign field when that field is included.
Quadratic reciprocity gives both directions at earlier nonroots.
An even block product is thus locally square at \(\Sigma_0\)
and at all nonroots outside the block. The root primes themselves
are never twisting primes.

### Two trees and a Boolean incidence matrix

For each root \(j=1,2\) put \(v_{j,\varnothing}=j\).
For each nonempty \(D\subseteq[r]\) add two vertices
\(w_{j,D},v_{j,D}\) to block \(\max D\). Insert just the edges
\[
       v_{j,D\setminus\{\max D\}}\ \text{---}\ w_{j,D}\
                            \text{---}\ v_{j,D}.
\]
Block \(i\) has \(2^{i+1}\) primes. Let \(d_i\) be their product.
For the twist by \(d_I=\prod_{i\in I}d_i\), (4) retains the
roots and exactly the blocks in \(I\). Every \(w\)-coordinate
vanishes, by working backwards from the last generation.
The row at \(w_{j,D}\) copies its parent's \(v\)-coordinate to
\(v_{j,D}\), with an absent parent contributing zero. Thus
\[
  S_I=\langle y_{1,I},y_{2,I}\rangle,\qquad
               y_{j,I}=\sum_{D\subseteq I}a_{v_{j,D}} .         \tag{5}
\]
The subset incidence matrix is unitriangular. These \(2n\)
vectors are independent, including those of the original plane.

### Setting the orders without changing the planes

Process the directions \(i=1,\ldots,r\) once. When processing \(i\),
take the current list of \(2^{i-1}\) curves indexed by
\(\max I=i\), including all earlier adjustments. Multiply \(d_i\)
by a fresh product of two three-cycle primes individually locally
square at \(\Sigma_0\), all the graph primes and all earlier
adjustment primes. We can impose first bit zero and second bit
one on every curve in this list by the **same** product.

Indeed all curves are elliptic, their marked two-torsion is \(V\)
with its Weil pairing, and their Selmer planes are still (5).
The adjustment is locally square at the indicated places. At the
two new primes \(H^1(\mathbb Q_p,V)=0\), and everywhere else good
unramified conditions are unchanged. The planes are in direct sum,
so their exterior squares are independent. Apply
[Theorems G and H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
with [P14 at exactly two primes](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
One may include the whole current cube in the list so that all
graph and earlier adjustment primes are in the bad set, and impose
conditions only on the indicated sublist. The first forms are
uniform there and the second forms are uniform given the zero
first forms there. Equivalently apply the two-prime argument to
the sublist with the enlarged fixed set of square labels, as in
P14. Its first commutator fixes every such quadratic label.
The required proportion is \(4^{-2^{i-1}}\) among those products.

No later step changes a completed twist. The empty vertex already
has first failure two. The lifting rule now gives (1) at every
vertex. Take \(F\) generated by the square roots of the adjusted
\(d_i\). Disjoint support gives degree \(n\) and positivity gives
total reality. The direct sum in (5) proves (2). Fresh choices
at the last step give infinitely many fields since the new primes
ramify. This proves the theorem. \(\square\)

## A complete biquadratic action at the maximum

**Proposition (Eight cyclic factors of order sixteen).**
There are infinitely many biquadratic examples satisfying (1) with
the following integral module. On
\(X=\bigoplus_{\alpha,\beta\in\{0,1\}}(\mathbb Z/16)^2_{\alpha\beta}\)
let \(P,Q_0\) be multiplication by \(\alpha,\beta\) respectively,
and let \(J\) exchange each block with its complementary block
\((1-\alpha,1-\beta)\) by the identity on the two coordinates.
For the generators reversing the two square roots, in order,
\[
                     g_1=1-2P,\qquad g_2=1-2Q_0+8J.            \tag{6}
\]
Thus even when every cyclic factor has the largest possible order,
the integral action records more than four scalar character actions.

**Proof.**
Use a smaller graph in (4). For each root \(j\) use two pairs
\(w_{j,i},v_{j,i}\) in blocks \(i=1,2\). Join the root to each
\(w_{j,i}\), join each \(w_{j,i}\) to its \(v_{j,i}\), and join
\(v_{j,1}\) to \(v_{j,2}\). These are two disjoint pentagons.
With neither block, either block, or both, the kernel vectors per
component have supports respectively
\[
  \{j\},\quad \{j,v_{j,1}\},\quad \{j,v_{j,2}\},\quad
                    \{j,w_{j,1},v_{j,1},w_{j,2},v_{j,2}\}.
\]
They are independent. Make the same two-prime adjustments as above.
The graph primes of either block split in the other quadratic
field. Denote the two quadratic fields by \(K_1,K_2\), their
third companion by \(K_3\) and their compositum by \(F\).

**Traces at the ramified primes.**
At a graph prime the base curve has good reduction. In a ramified
quadratic local extension at odd residue characteristic the norm
of a point reduces to twice its reduction. The formal subgroup is
uniquely two-divisible. Thus trace on local Kummer images modulo
two is zero. On the other hand every local residual class becomes
unramified after restriction, since inertia acts trivially on \(V\)
and its quadratic tame quotient is killed. At an adjustment prime
the residual cohomology vanishes, also after residue degree two.

Consider \(X(T/K_i)\), \(i=1,2\), and also the version twisted by
the other direction. In both cases the rational plane evaluates
injectively at the four graph primes of block \(i\). For the
untwisted plane the two entries per pentagon at \(w_{j,i},v_{j,i}\)
are \((1,0)\) on its own basis vector. For the other twist they
are \((1,1)\), by the edge joining the two \(v\)'s. The other
component has zero entries. Thus the trace on primary two-torsion
to the corresponding rational group is zero. The quadratic
involution fixes all this two-torsion. Restriction identifies it
with the relaxed rational Selmer group allowing both coordinates
at the four graph primes, by the local observations and splitting
at the original places. For the other twist the primes of the
other block split in \(K_i\) as well.

This relaxed group has dimension four. In (4) keep both roots
and both blocks in the ambient space for the other twist, but
impose no equations at block \(i\). For each pentagon the rows
at the root and the other pair give the three independent equations
\(w_1+w_2=0,\ j+v_{3-i}=0,\ w_{3-i}+v_i=0\) in five coordinates,
using vertex names for coefficients. In the untwisted case only
the root and block \(i\) are present and the root row kills \(w_i\).
Thus the four independent restrictions from the two rational planes
exhaust the primary two-torsion in both cases. By the degree-two
case of the trace argument (2), each of the four intermediate
groups is \((\mathbb Z/8)^4\).

Over \(K_1\) the four rational vectors giving the two-torsion
of \(X(T/K_1)\) have independent evaluations at the places over
the graph primes of block two, by the two columns \((1,0),(1,1)\)
just computed and splitting. The same holds with the indices
reversed. Thus the trace on \(X[2]\) to either group vanishes and
\(G\) fixes \(X[2]\). Descending to \(\mathbb Q\) now relaxes
all eight graph primes. The root rows alone remain, independent
in ten coordinates. Thus \(\dim X[2]=8\), and (2) forces
\(X=(\mathbb Z/16)^8\).

We also need the third quadratic field. For either sign of
\(g_1g_2\), the corresponding curve over \(K_3\) has all eight
relaxed rational classes on its two-torsion Selmer space. Indeed
all graph primes ramify in \(K_3\). Locally the twist by the first
direction is square over \(K_3\) there, because the other direction
is already square at primes of the first and conversely.
At the original places both directions split and the adjustment
primes have zero local cohomology. The eight classes thus restrict
into either signed subgroup. As signed trace is onto by duality
with the injective restriction, we obtain
\[
                   X[2]\subseteq (1\pm g_1g_2)X.               \tag{7}
\]
This only uses injectivity on global classes and the indicated
inclusion of local conditions.

**Recovering the matrices.**
For \(i=1,2\) the two images \((1\pm g_i)X\) are the two
intermediate groups of order \(8^4\) for the corresponding fixed
field, by signed trace. They are disjoint by independence on
two-torsion. Together they equal \(2X\). Via
\(X/8X\simeq2X\), the matrices
\(P_i=(1-g_i)/2\bmod8\) are therefore complementary to
\(1-P_i\) as projections. Indeed the two summands of \(2x\)
are exactly \((1-g_i)x\) and \((1+g_i)x\).
Commutation of the involutions gives \([P_1,P_2]=0\bmod4\).

Choose a basis diagonalising \(P_1=P\) over \(\mathbb Z/8\).
The off-diagonal blocks of \(P_2\) between its two eigenspaces
are multiples of four, so the two diagonal blocks are idempotent.
Diagonalise these too and lift the basis modulo sixteen. We have
\(P_2=Q_0+4B\bmod8\), with \(B\) binary. Idempotence forces
\(B\) to join only opposite \(Q_0\)-values and hence only
complementary labels. Each common block has rank two. Indeed the
four operators \((1\pm g_1)(1\pm g_2)\) are four times the
respective common coordinate projections modulo sixteen, with
images \((\mathbb Z/4)^2\) by (2).

Now \(g_1g_2\) is the diagonal sign of \(\alpha+\beta\) plus
\(8B\). On the half where the diagonal term of \(1\pm g_1g_2\)
is zero, (7) requires \(B\) to be invertible. This applies to
both halves. Finally identify the perfect pairing with a unimodular
alternating matrix modulo sixteen. Each \(P_i\) is self-adjoint
modulo eight since \(g_i\) is its own inverse. The reduction of
the pairing is therefore orthogonal between the four blocks and
symplectic on each. In the off-diagonal equation for \(P_2\)
between opposite \(P\)-values the pairing matrix is block diagonal
for \(P\) modulo eight. Dividing by four shows that the two maps
of \(B\) between complementary blocks are adjoints modulo two.
In dimension two over \(\mathbb F_2\) every invertible map is
symplectic, so these maps are inverses. Change bases within blocks
to make both maps identities. This gives (6). \(\square\)

### A numerical pair of pentagons before the last adjustments

There is a concrete starting field for this construction. In cyclic
order the two pentagons are
\[
 (73,4649,24793,14427977,595097),\qquad
 (239,16033,90617,46439297,3278129).
\]
In each cycle the first vertex is the root, the next two belong
to block one and the last two to block two. The products are
\[
 d_1=167460775984153177,\qquad d_2=1307088154233503120719119697.
\]
Both split at \(2,73,239,431,19417\) and at the four graph
primes of the opposite block. Only splitting of each *product*
is needed. Here the two roots are already ramified on \(T\).
The zero structure is obtained by starting on \(E\) with both
roots unramified, then switching both to their transverse lines
to get the plane of \(T\).

For a direct certificate take \(\theta^3-\theta-8=0\) and the
division root \(\alpha=(3\theta^2+7\theta)/8\) of \(E\).
The [checker](hecke-slice-profiles/replay/check_equal_four.py)
gives the ten cubic classes \(Z_q\) in the power basis, each
of norm \(q^4\), valuations two and one above \(q\) in order of
residue degree, with all dyadic units \(1\bmod4\). These satisfy
the strict dyadic condition. The derivative
\(3\alpha^2-3\alpha/2-17/2\) is a square at the linear prime
modulo \(q\). Thus the split line is the transverse Kummer line
by the [431 twist argument](HECKE_PRIME_DEPTH.md#elliptic-route-and-comparison).
At the quadratic prime over \(q\), read the nonsquare bit of
\(Z_p/q^{[p=q]}\). The entire matrix is the indicated adjacency
matrix, including zero diagonals, by the
[local coordinate calculation](HECKE_PRIME_DEPTH.md#the-cycle-at-431).
At 431 use the unramified condition, and at 19417 local cohomology
vanishes. Thus each kernel supplies two independent Selmer classes
by ramification, with the same four supports per component as above.

For \(m=d_1,d_2,d_1d_2\), PARI/GP 2.15.4
[ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
on \(E^{(-17447\cdot19417m)}\) gives second and third entries
\(2,0\). There is no rational two-torsion. Hence each plane is
the entire two-Selmer group and all its classes lift to four-Selmer.
The bit at the next stage is **uncomputed** for these three curves.
If all three second bits are one, this field itself gives (6).
In all cases the two-prime adjustments prove existence, with the
same planes. The computation alone asserts neither rank zero nor
exponent sixteen for this starting field.

## The extra invariant classes and the order in every degree

**Proposition (Signed descent with transposition primes).**
Use the construction above, or any even graph blocks satisfying
the same local splitting conditions and (1). Write \(c_i\) for the
number of transposition primes in block \(i\), with the three-cycle
adjustments excluded. For \(H\subset G\), a sign \(\eta\) of \(H\)
and a choice of extension \(\chi\) to \(G\), let \(K=F^H\) and
give \(X\) the action twisted by \(\chi\), denoted by \(X(\chi)\).
There is an exact sequence of \(\mathbb Z_2[G/H]\)-modules
\[
 0\longrightarrow X(T^\chi/K)
  \longrightarrow X(\chi)^H
  \longrightarrow
     \bigoplus_{i:\,g_i\in H}\mathbb F_2[G/H]^{c_i}
  \longrightarrow0 .                                          \tag{8}
\]
Here \(g_i\) reverses just the \(i\)-th square root. In particular
\[
 \log_2 |X|=4n+\frac n2\sum_i c_i .                             \tag{9}
\]
For the two trees this is \(2n(n+1)\). After the \(2n\) largest
cyclic factors, the remaining group has binary length
\(2n(n-1-r)\) and exponent dividing \(n\). For the two pentagons
(9) gives \(32\), accounting for precisely the eight factors of
order sixteen found above.

The order comparison is a two-primary version of
[González-Avilés, Theorem 4.4 and Corollary 4.6](https://arxiv.org/pdf/math/9804163#page=8).
His hypotheses (A) and (B) hold here by odd torsion at rank zero
and negative discriminant. His paper also assumes full finiteness
of the Tate–Shafarevich groups. We prove the required primary
statement directly, retaining the permutation modules.

**Proof.**
Put \(B=T^\chi\) over \(K\). As \(B(F)\) is finite of odd order,
inflation–restriction identifies the primary part of \(H^1(K,B)\)
with the primary invariants over \(F\). Under this identification
\(X(\chi)^H\) allows exactly the local classes killed over \(F\).
All local conditions at the old bad places, infinity and two
descend because they split. At three-cycle primes the local
primary cohomology vanishes. At good odd unramified places use
the unramified Kummer condition, detected on unchanged inertia.

At a graph prime of block \(i\) the decomposition group in \(F\)
is exactly \(\langle g_i\rangle\) by pairwise splitting. If
\(g_i\notin H\), the local step above \(K\) is trivial. Otherwise
the prime splits completely in \(K\), and above each such place
the local extension is ramified quadratic. The kernel of restriction
on local Weil–Châtelet classes has order two. For the untwisted
good curve it is dual by local Tate duality to points modulo norms.
That quotient has order two since norms contain doubles and reduce
to doubles, and the reduction has precisely one rational nonzero
two-torsion point. Equivalently the kernel is the first cohomology
of the local quadratic group on local points upstairs. Its formal
subgroup has zero cohomology by unique two-divisibility. On the
finite reduction group the action is trivial, giving its two-torsion.
For the ramified twist identify the upstairs points with those of
the good curve and negate the action. The same calculation gives
the reduction group modulo doubles, again of order two. Thus
each contributing prime gives one regular binary summand on its
places in \(K\).

To see why **all** these local classes occur, lift a prescribed
finite tuple killed by two to local \(H^1(K_v,B[2])\), taking
zeros elsewhere. Include into \(B[2^j]\) for large \(j\).
The obstruction to a global lift modulo the local Kummer images
pairs against \(\operatorname{Sel}_{2^j}(B/K)\) by finite
Poitou–Tate duality, in
[Morgan–Smith, (3.7)](https://arxiv.org/pdf/2103.08530v3#page=13).
Here the Weil dual has the same Kummer conditions by local Tate
duality. By adjunction the pairing uses the image under
\([2^{j-1}]\) in \(\operatorname{Sel}_2(B/K)\). This is zero
for large \(j\), since \(B(K)\) has rank zero and the primary
group is finite by (1) and the intermediate character isogeny.
Thus a global class with precisely the given localisations exists.
It becomes everywhere locally trivial over \(F\). This proves (8)
without assuming finiteness of any odd primary group.

Finally over any one quadratic step let \(Y\) denote the primary
group at the top and \(Y_+,Y_-\) the two groups at the base.
The kernel of \(1-g_i\) is the unsigned invariant group and its
image is the restricted copy of \(Y_-\) by trace surjectivity.
Thus \(\log_2|Y|\) is the sum of the two lower logarithms plus
one for every graph place ramifying at this step. This applies
recursively with the other directions fixed to either sign.
Indeed the unused graph primes split in every direction retained,
so a twist at them causes no further local kernel. If the current
degree is \(2^j\), there are \(2^{j-1}c_i\) contributing places
per node and \(n/2^j\) nodes. The leaves each contribute four,
which proves (9). \(\square\)

## Determining the action at higher degree

There is a finite presentation for each field in the construction
that also records any smaller cyclic factors. It uses more input
than the rational planes. Let \(S\) contain infinity, two, the
bad and ramified primes. Put \(m=4n\), \(W=T[m]\), and use
\(U=\operatorname{Ind}_{G_F}^{G_{\mathbb Q}}W\), with the
commuting regular \(G\)-action. Compute the kernel on
\(H^1(G_{\mathbb Q,S},U)\) of the maps, for \(p\in S\), to
\[
 \bigoplus_{v\mid p} H^1(F_v,W)/
                   \operatorname{Kum}_v(T(F_v)/mT(F_v)).
\]
Keep the regular action in taking this kernel. Shapiro, good
unramified conditions outside \(S\), rank zero and the bound \(m\)
identify it with the whole integral module \(X\). This only
requires a finite Galois quotient. Each cocycle together with
the module action maps into \(U\rtimes\operatorname{Aut}(U)\).
Take the compositum of the resulting bounded-degree Galois
extensions unramified outside \(S\), finite by Hermite–Minkowski
and the local discriminant bounds. Equivalently one can work
with \(W\) over \(F\) and keep the conjugation action on cocycles.
For the two trees one can also read off the generator number
\(\dim X[2]^G=4(n-1)\) from the graph. Every graph prime ramifies
and the relaxed space has two independent root equations on
\(2+4(n-1)\) vertices. By perfectness this is the dimension of
the coinvariants modulo two.

One can also keep just a pairing matrix. Choose classes in this
finite kernel pairing dually with a basis of the relaxed invariant
space, of dimension \(d=4(n-1)\) for the trees. They generate by
Nakayama. For generators \(z_i\) take the alternating matrix
\[
  C_{ij}=\sum_{g\in G}\langle z_i,gz_j\rangle g
        \in m^{-1}\Lambda/\Lambda .
\]
Alternation follows from the trace to each involution's fixed
field as in the admissible case, without local descent. Then
\(X=\Lambda^d/\ker C\) as a module, where the matrix maps
\(\Lambda^d\) to \((m^{-1}\Lambda/\Lambda)^d\).
Indeed the kernel tests pairing against every translate of every
generator. This gives a presentation from finitely many readings
at a specified precision. It need not reduce to a single relation.

The finite presentation is a descent procedure. The top part (2),
order and generator number do not by themselves determine the lower
layers. We have no closed list of those layers for arbitrary trees.
For the fields using only three-cycle primes the
[one-relation description](HECKE_EQUAL_FOUR.md#one-relation-determines-the-integral-action)
provides a different answer, including a complete list at degree four.

## Checks and scope

Run the two checks in [the equal-four calculation](HECKE_EQUAL_FOUR.md#replay).
The second checks the tree kernels, both pentagons, the signed
maps and the alternating form on (6). The checker also
uses the ten cubic classes and three rational descents above. The
final field constructions are by Chebotarev and positive-density
twist selection at each fixed stage. No numerical field has been
certified here at the second pairing on every face. The resulting fields are totally real.
The quadratic twists over the rationals can have squared conductor factors.
