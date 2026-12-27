# Four faces distinguish infinite Tate–Shafarevich actions

The first obstruction already occurs in a three-dimensional character cube.
Inside its group of elements killed by two, two faces give complementary
spaces in their sum. Their opposite faces are graphs of maps in
opposite directions. The rank of the composite can be zero or two while
the entire diagram **through** the planes stays the same.

Use the notation of the [infinite tower](HECKE_INFINITE_SHA.md).
All groups here are two-primary. A marking identifies the abstract
character space \(W=\bigoplus_{j\ge1}\mathbb F_2 e_j\), with the
chosen generators, across constructions. It does not identify their
squareclasses in \(\mathbb Q^\times/\mathbb Q^{\times2}\).
An affine space \(A=v+U\) indexes
\[
 X_A=\Sha(E^{d(v)}/F_U)[2^\infty],\qquad
 F_U=\mathbb Q(\sqrt{d(u)}:u\in U).
\]
We use the compatible signed restrictions into \(M=X_W\). Write
\(C_n=\mathbb Z/n\). The binary group of \(X\) means \(X[2]\).
All dimensions without a specified field are over \(\mathbb F_2\).

**Theorem (Fixed finite groups and varying cube restrictions).**
For \(E=[1,-1,1,-9,-8]\) there are continuum many totally real
multiquadratic towers with the following common data.

* \(E(F_W)=0\), every vertex \(X_{\{v\}}\) is zero and
  \(M\simeq(\mathbb Q_2/\mathbb Z_2)^{(\mathbb N)}\) additively.
* The ground-field binary graph is identical, all unit labels at split
  block primes are zero, and the block sizes are
  \[
     m_1=0,\qquad m_2=1,\qquad m_j=2\sum_{i<j}m_i\quad(j\ge3).
  \]
  Each generator also uses one three-cycle prime. The first quadratic
  direction is genuine even though its split block is empty.
* For **every** finite affine space the abelian group \(X_A\) has the
  same isomorphism type. On the entire family of affine spaces of
  dimension at most two one can choose simultaneous isomorphisms
  respecting restrictions, actions and signed traces.

Yet even the \(G\)-modules \(M[4]\), for \(G=W^\vee\) acting by
conjugation, are pairwise nonisomorphic up to continuous relabelling
of \(G\). In the cubes \(\langle e_1,e_i,e_j\rangle\) for **all**
\(1<i<j\) one may prescribe independently any even rank
\(\rho_{ij}\) from zero to \(2m_i\).
Different ranks distinguish the simultaneous signed restrictions
into the cube. In the first cube the ambient group is always \(C_4^8\oplus C_2^8\). A continuum subfamily can
even be distinguished by ordinary restrictions on the original
curve through degree sixteen.

## The invariant in one cube

Write \(a=e_1,\ b=e_i,\ c=e_j\) and \(D=\langle a,b,c\rangle\).
In \(X_D[2]\) take the images of the binary groups of four coordinate
faces, in two opposite pairs,
\[
 \begin{array}{ll}
 P=X_{\langle a,b\rangle}[2], & P'=X_{c+\langle a,b\rangle}[2],\\
 Q=X_{\langle a,c\rangle}[2], & Q'=X_{b+\langle a,c\rangle}[2].
 \end{array}
\]
We will have \(P\cap Q=0\) and, inside \(P\oplus Q\),
\[
 P'=\{(x,hx):x\in P\},\qquad Q'=\{(fy,y):y\in Q\}.
\]
Project \(P'\) onto \(Q\) along \(P\), then apply the graph map of
\(Q'\). With \(L=(P+P')\cap Q=\operatorname{im} h\), the rank is
\[
 \rho_{ij}=\operatorname{rank}_{\mathbb F_2}(fh)
       =\dim L-\dim(L\cap Q').                                     \tag{1}
\]
Indeed \(L\cap Q'=\ker(f|_L)\) in \(Q\).
Any simultaneous isomorphism of the restrictions sends these four
images to their counterparts. This computation uses neither a pairing
nor named generators of the face groups. In fact the cut also gives
\(P+P'=2X_D\), so only \(Q,Q'\) and the doubles of the ambient
group are needed in (1).

### The matrix over the first quadratic field

Protect infinity and \(2,431,3,11\). Take \(d_1\) supported on one
fresh three-cycle prime, square at these places, by the
[ray class construction](HECKE_SELMER_SPECTRUM.md#two-ways-to-choose-primes).
Set \(k=\mathbb Q(\sqrt{d_1})\), with involution \(s\).
The [base calculation](HECKE_INFINITE_SHA.md#a-curve-with-no-new-points)
gives zero rational two-Selmer. The twist by \(d_1\) has identical
conditions, since the residual local cohomology at the new prime
vanishes. The [quadratic cut](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works)
therefore gives \(\operatorname{Sel}_2(E/k)=0\). The residual image
over \(k\) is still \(S_3\) since \(k\) ramifies outside the
two-division field.

Take good odd primes split in both \(k\) and the two-division field.
At each choose a ramified Kummer plane for the input coordinates and
the unramified plane for the dual output coordinates. Transport these
choices from the rational completion to both places over it. Relax at
all these places over \(k\), for the moment using any finite list.
The [localisation argument](HECKE_INTEGRAL_SELMER_TOWER.md#coordinates-over-the-ground-field)
identifies the resulting binary classes with all inputs, the outputs
being given by an alternating binary matrix. Indeed the kernel of input
projection is the zero Selmer group, and the image is Lagrangian
for the quadratic form pairing inputs with outputs. We use
[Klagsbrun–Mazur–Rubin, proof of Theorem 3.9 and Proposition 5.8](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9)
at coefficient prime two, with good odd places where the residual
module is trivial. Thus both ramified planes are singular complements
to the unramified plane.
Deleting primes amounts to taking the principal matrix, since zero
input is the usual unramified condition.

Order the two places over each prime and put
\[
 R=\mathbb F_2[\langle s\rangle]=\mathbb F_2[t]/(t^2),\qquad t=1+s.
\]
Represent a pair of entries by \(u+s v\). The matrix is \(R\)-linear
by conjugation and symmetric over \(R\), since transposition of the
two-place blocks uses \(s^{-1}=s\). Its reduction modulo \(t\) is the
rational graph. In fact restricting rational relaxed classes duplicates
their inputs and outputs, which multiplies each by \(t\), and rational
inputs range freely as well. Choose the ramified plane at each prime
so that its rational diagonal block is
\(J=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\).
The two choices differ by \(J\). The corresponding block over \(k\)
must have the form
\[
                        (1+t\epsilon)J,\qquad \epsilon\in\mathbb F_2 .
\]
Indeed write it as \(D_0+sD_1\) in the two-place basis. The same-place
block \(D_0\) is alternating as a principal block of the binary matrix,
and \(D_0+D_1=J\). Thus \(D_1\) too is alternating and is a multiple
of \(J\). We need no control of \(\epsilon\).

Use just the primes of blocks \(b,c\), with input lengths
\(r=2m_i,\ n=2m_j\) over \(R\). Write the matrix as
\[
                       \begin{pmatrix} A&C\\ C^t&B\end{pmatrix}.    \tag{2}
\]
Both \(A,B\) will be block diagonal with the preceding invertible
two-by-two blocks. Take the other generator square at each block,
and both square at the support of \(d_1\). The conditions outside
the two blocks coincide over \(k\), including at the extra three-cycle
primes, as in the quadratic cut.

Split each face at \(b\) or \(c\), leaving the direction \(a\).
The two lower vertices over \(k\) on each such cut have zero binary
Selmer. Indeed in our construction every rational vertex has zero
Selmer, and the step in direction \(a\) has no differing places.
Thus the binary group on the face consists precisely of restrictions
of classes over \(k\) relaxed at the varying block, with the common
condition at the other block. All four descriptions take place in the
same relaxed space over \(k\). Restriction is injective on
\(H^1(k,E[2])\) by absence of residual points upstairs, and signs
have no effect on these classes. Consequently \(P=R^r\oplus0\) and
\(Q=0\oplus R^n\). On \(P'\) the output at \(c\) must vanish, and
on \(Q'\) the output at \(b\) must vanish. This gives
\[
                  h=B^{-1}C^t,\qquad f=A^{-1}C.                     \tag{3}
\]

### Changing a rank without changing the rational matrix

Assign to each of the \(r\) rows a different prime of \(c\). Write
\(u_\ell,v_\ell\) for the first and second coordinate rows on its assigned
prime. Let \(U,V_0\) have rows \(u_\ell,v_\ell\) respectively. For a binary
\(r\)-by-\(r\) matrix \(T\) prescribe
\[
                  C=U+tT V_0 .
\]
Each diagonal block of \(B\) is its own inverse, with zero
diagonal, and different primes have zero cross entries. Thus
\[
 \begin{aligned}
 UB^{-1}U^t&=0,\qquad UB^{-1}V_0^t\equiv I\pmod t,\\
 CB^{-1}C^t&=t(T+T^t),\\
 \rho_{ij}&=\operatorname{rank}_{\mathbb F_2}(T+T^t).                  \tag{4}
 \end{aligned}
\]
For the last equality \(A\) is invertible, and multiplication by
\(t\) identifies the residue space with the subspace \(tR^r\).
Already at \(r=2,n=4\), the two choices for \(C\) are
\[
           \begin{pmatrix}1&0&0&0\\0&0&1&0\end{pmatrix},
 \qquad    \begin{pmatrix}1&0&0&t\\0&0&1&0\end{pmatrix}.
\]
They give ranks zero and two. In general every even rank from zero
to \(r\) occurs by taking disjoint entries above the diagonal. Only
the reduction \(U\) is visible over \(\mathbb Q\).

## Realising the graphs and all cuts

We specify the rational graph first. Within each block use separate
\(J\)'s. At every \(j\ge3\) match **each** earlier input coordinate
to the first coordinate of its own new prime, with entry one and no
other links between old and new coordinates. Fix the matching once.
The sizes in the theorem are exactly what this requires. All split
primes have unit label zero, so an active prime always imposes zero
output. In the cube above use the \(r\) primes matched to block \(b\)
for the rows of \(C\).

Here are two useful consequences of this graph.

1. Eliminating a last active block with its output equations adds zero
   to the earlier matrix. Its cross matrix uses only first coordinates
   and \(J^{-1}=J\) pairs these with second coordinates. The solution
   at that block is unique. Inactive blocks simply have zero input.
   Eliminating in reverse order proves that every vertex kernel is zero.
2. On any affine space let \(j\) be the largest varying bit. Use
   \(R_{A_0},R_{A_1}\) for the two ground-field relaxed spaces in
   [the separation test](HECKE_INTEGRAL_SELMER_TOWER.md#separating-every-cut).
   On their intersection eliminate all later constant blocks as above.
   Block \(j\) has zero input from the inactive half and zero output
   from the active half. Its matching forces all earlier inputs to be
   zero. For \(j=1,2\) there are no earlier inputs. This proves separation
   on every prescribed cut, including on translates.

It remains to justify the extra freedom over \(k\) in (2). When
introducing a new rational prime we can prescribe arbitrary \(R\)-entries
linking its two inputs to every earlier prime. To see this, take the
binary basis of the relaxed classes over \(k\) for the earlier list,
one vector for each input at **each** place. At one chosen place over
the new prime the two unramified output coordinates on all these
classes are arbitrary by
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
over \(k\). Apply it with initial element the identity, so the residual
action and the action on the abelian closure of \(k\) stay trivial.
In particular all previously built generator fields split there.
The prescribed values lie in \(V=E[2]\), which identifies with the
unramified output plane by Frobenius evaluation. Pass to a finite
Galois quotient containing the residual field, the old generator
fields and the fields of the cocycles, taking the normal closure over
\(\mathbb Q\). Use Chebotarev over \(\mathbb Q\) for the resulting
element, choosing a prolongation giving that representative. It fixes
\(k\), so the prime splits there and the chosen Frobenius also works
over \(k\). Its conjugate place gives the exchanged rows. Specifying
one place on both old places therefore fixes both coefficients of
each group-ring entry. Symmetry gives the transpose. The choice of
ramified plane toggling the rational diagonal does not change any
of these evaluations on zero new input.

Build blocks in increasing order. When adding block \(j\), do the
following for every old block \(i>1\). On the primes matched to the
inputs of \(i\), prescribe the links \(C\) of (4), with an independent
matrix \(T_{ij}\). Set all other links from \(i\) to \(j\) to zero.
The matching uses disjoint sets of new primes. Set the links between
different primes within \(j\) to zero over \(k\). All prescriptions
are imposed when the later prime is chosen. The unknown diagonal
bits at the new primes have no effect on (4).

Use the ray class construction over \(\mathbb Q\) to realise the
chosen ramified classes at \(j\), imposing squares at the protected
places and all earlier supports. One fresh three-cycle prime suffices
each time. This produces positive generators with disjoint squarefree
supports. The earlier generators are already square at the new split
primes by the Frobenius choice. This proves the zero unit labels.
Every stage has only finitely many requirements. Taking principal
matrices justifies ignoring other blocks in (2), even for nonconsecutive
\(i,j\).

The zero vertex kernels and separation now give the
[integral tower formulas](HECKE_INTEGRAL_SELMER_TOWER.md#the-full-group-at-every-finite-level)
on every finite affine space. No prescription of higher pairings
is needed. With zero unit labels the binary dimension for a positive
dimensional affine space of dimension \(d\) is \(2^d\) times the
number of split primes whose ramification bit is constant on each
half and differs between halves. Together with the two child groups
this determines all elementary divisors. For the first cube the
binary dimension is \(8m_3=16\), and its doubles consist of the two opposite faces
\(P,P'\), each elementary of dimension \(4m_2=4\), giving the stated
group. The protected reductions and the
[infinite comparison](HECKE_INFINITE_SHA.md#the-infinite-group)
give \(E(F_W)=0\) and the asserted divisible group.

## What every plane remembers

The [biquadratic presentation](HECKE_INTEGRAL_SELMER_TOWER.md#restriction-maps-on-every-biquadratic-diagram)
already gives the common signed restrictions. We verify the stronger
equivariance assertion. This argument works for zero labels and zero
vertices with the separation property above.

Write \(Z=X_A\) for any affine plane and \(N=Z[2]\). Use a vertex
on the zero half for the ordinary twist action. Let \(\tau\) flip the
last varying bit, meaning the involution whose character signs
distinguish the two halves, and choose a complementary involution
\(\sigma\). Each edge group is binary and fixed under the action,
by the cut at its two zero vertices. Its image is its rational relaxed
space. Thus all six edge groups are identified inside
\(S=N^{\langle\sigma,\tau\rangle}=R_A\) by the rational graph.
The cut gives
\[
  2Z=L_0\oplus L_1,\qquad
  (1+\tau)z=y_0,\quad (1-\tau)z=y_1
                 \quad\text{if }2z=y_0+y_1,\quad y_i\in L_i,
\]
where \(L_i\) are the two cut edges. In particular \(\tau\) fixes \(N\).

Let \(W_*\) be the intersection of the other four edge images, the
images of \(1\pm\sigma,1\pm\sigma\tau\) by signed trace surjectivity.
Then
\[
                            (1+\sigma)N=W_*.                       \tag{5}
\]
Containment follows since all four operators agree on \(N\). For the
reverse inclusion, eliminate primes of constant bit, deleting the
inactive ones and solving at the active ones. The active principal
matrix is invertible by the vertex argument and the resulting matrix
on varying primes is symmetric, by the Schur complement. Partition
its inputs into \(D_0\) for bits varying along a cut edge and \(D_1\)
for bits constant on each cut edge but varying across the cut. Denote
the respective numbers of **binary coordinates** by \(d_0,d_1\).
Thus \(\dim S=d_0+d_1\) and \(\dim N=2d_1\) by the local count.

For the two cut edges a common class has zero inputs and outputs on
\(D_1\), with \(D_0\) relaxed. Separation therefore says the matrix
from \(D_0\) to outputs on \(D_1\) is injective. For the four other
edges, each bit of \(D_0\) is constant on one opposite pair, taking
both values. It must have both input and output zero in the
intersection. Every bit of \(D_1\) varies on all four. Thus \(W_*\)
is the kernel of the transpose on \(D_1\) and has dimension
\(d_1-d_0=\dim N-\dim S\). This proves (5).

Identify the two copies of \(N\) by extending the graph identification
on \(S\) using preimages under \(1+\sigma\) of a basis of \(W_*\).
This intertwines both involutions. For a basis of \(2Z\) choose halves
\(z\) and corresponding halves in the other plane. The four values
\[
   (1+\sigma)z,\quad (1-\sigma)z,\quad
   (1+\sigma\tau)z,\quad (1-\sigma\tau)z
\]
are determined by the first value by adding, respectively,
\(0,2z,y_1,2z+y_1\), since \(\sigma\) fixes the edge groups.
The first value belongs to \(S\). Its discrepancy between the two
planes hence lies in all four edge images. By (5) one can correct
it by changing the second half by an element of \(N\).
The halves with \(N\) present \(Z\) subject only to their specified
doubles and the relations of \(N\), since doubling identifies \(Z/N\)
with \(2Z\). This extends the identification equivariantly. All
shared edges retain their fixed identifications, so this works on
every plane simultaneously. Traces follow from the signed norm
formula and injectivity of restrictions.

## Detection after relabelling

For any finite affine space \(A\) the
[signed invariant formula](HECKE_INFINITE_SHA.md#fixed-classes-and-exact-descent)
for \(A=v+U\) implies
\[
 X_A[2]=2\big(I_A\cap M[4]\big),\qquad
 I_A=\{x\in M:gx=\chi_v(g)x\ \text{for all }g\in U^\perp\}.
\]
Indeed a half of a binary element is killed by four. Thus the four
subspaces in (1) are intrinsic even in \(M[4]\). In the finite cube
itself the signed norm images also recover the faces from its action.

A continuous relabelling induces a linear change of characters.
For \(u\ne0\) it must preserve the weight
\[
       \tfrac12\dim X_{\langle u\rangle}[2]=\sum_{j:u_j=1}m_j .
\]
The only nonzero vector of weight zero is \(a\). Each positive
\(m_j\) exceeds the sum of all earlier weights, so distinct finite
subsets of the positive indices have distinct sums. Consequently
each \(e_j\) for \(j>1\) can only change by adding a multiple of
\(a\). This fixes the four affine faces in each test as sets, hence
preserves each \(\rho_{ij}\). Taking just ranks zero and two independently
along \(j=i+1\) already gives continuum many distinct actions.

## Detection without twisted faces

There is also a continuum subfamily distinguished by **ordinary
restrictions alone** on fields of degree at most sixteen. This time
use two cubes in a four-dimensional space. Fix
\(a=e_1,\ b=e_2,\ c=e_i,\ d=e_j\) with \(2<i<j\). Work in
\(X_{\langle a,b,c,d\rangle}[2]\). Write \(P_b,P_c,P_d\) for the
binary images of the ordinary planes spanned by \(a\) and the
indicated direction. They are the three independent input blocks
over \(k\), by the same descent as before. Let \(\pi_c\) be projection
to \(P_c\) in their direct sum. Compare
\[
  L=\pi_c(2X_{\langle a,b,c\rangle}),\qquad
  L'=\pi_c(2X_{\langle a,b,c+d\rangle}).                            \tag{6}
\]
These definitions use only untwisted fields. To compute them, the cut
in each cube writes its doubles as \(P_b\) plus the opposite face.
Both faces of each cut are binary since their edges in direction
\(a\) vanish. In the second cube the opposite face relaxes \(b\)
over \(k\) and requires zero output at **both** \(c,d\). In particular
the groups being projected do lie in the stated direct sum.

Use \(A_c,A_d\) for the internal matrices and \(C_{bc},C_{bd},C_{cd}\)
for the cross matrices of (2) indexed by their blocks. The first
space in (6) is the image of \(A_c^{-1}C_{bc}^t\). To find the second,
for arbitrary input \(x\) on \(b\) solve for \(y,z\) on \(c,d\),
\[
 A_c y+C_{cd}z=C_{bc}^t x,\qquad
 C_{cd}^t y+A_d z=C_{bd}^t x.
\]
We have \(C_{cd}A_d^{-1}C_{bd}^t=0\) because the two matchings
use disjoint primes of \(d\), also for their \(t\)-terms.
Eliminating \(z\) and using (4) gives
\[
 (A_c+tS)y=C_{bc}^t x,\qquad S=T_{ij}+T_{ij}^t,\qquad
 L'=(1+t A_c^{-1}S)L.                                               \tag{7}
\]
The coefficient matrix is invertible by reduction modulo \(t\).

At \(c\) take the two primes matched to the two inputs of \(b\).
Modulo \(t\), the image \(L\) spans exactly their two **second**
coordinate axes, since \(A_c^{-1}\) interchanges the axes modulo
\(t\). Also \(L\cap tP_c=tL\), since the two columns generating \(L\)
are independent modulo \(t\). For each \(2<i<j\) choose \(T_{ij}=0\)
or put a single one between these two second coordinates, in one
direction. In the first case \(L'=L\). In the second case \(S\)
exchanges these second axes, and \(t A_c^{-1}S\) maps \(L\) onto
the two **first** axes multiplied by \(t\), disjoint from \(L\).
Consequently
\[
                   \dim(L+L')-\dim L=0\quad\text{or}\quad 2
\]
according to the choice. This works independently for all these
pairs, for instance with all \(T_{2i}=0\). The weight argument above
also preserves all the linear spaces used here under relabelling.
This proves the ordinary restriction assertion. \(\square\)

## Comparison and scope

[Morgan–Paterson, Lemma 4.6 and Corollary 4.8](https://arxiv.org/pdf/2011.04374)
give quadratic descent over \(\mathbb Q\) with trivial action when
the corestriction condition vanishes.
[Paterson, Proposition 2.2](https://arxiv.org/pdf/2401.08828#page=5)
bounds multiquadratic binary dimensions using fixed classes and
corestriction. Here quadratic descent is applied over \(k\) and the
relative positions of the resulting relaxed spaces supply (1).
In the [proper-subfield examples](HECKE_PROPER_SUBFIELDS.md) the top
abelian groups already differ. Here the abelian groups agree at
every finite level.

The four-face test uses translated planes. The untwisted test uses
one further direction. No equality of Cassels–Tate pairings or of
odd-primary groups is asserted. The choice of primes is existential.

### Finite checks

Run the [binary checker](hecke-slice-profiles/replay/check_sha_cube_restrictions.py)
from the repository root with Python 3.12.3.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_sha_cube_restrictions.py

On the first four directions it checked all 307 affine spaces for
vertex vanishing or cut separation and all 140 plane intersections
in (5). Deleting the first matching link was rejected. It expanded
each prime into two places and solved the output equations directly.
For the first cube all eight diagonal choices and sixteen matrices
\(T_{23}\) gave 64 cases of each rank. In (6) with \(i=3,j=4\)
and \(T_{23}=T_{24}=0\), all 512 diagonal choices gave both
dimension changes for the two indicated \(T_{34}\)'s. These are
internal checks of binary linear algebra. They do not select primes,
compute number-field Selmer groups or provide independent review.
