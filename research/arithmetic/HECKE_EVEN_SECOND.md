# Second pairings on mixed Selmer radicals at 431

On **five active vertices**, condition on any admissible first
history. Fix a basis of each surviving radical using this history alone. Every
upper entry of every second pairing in these bases is an independent
fair bit in the limit. The number of bits is
\(\sum_I\binom{\dim\operatorname{rad} C_I}{2}\).

A mixed wedge can survive when neither coordinate wedge in its
expansion survives. Also, on larger vertex sets even the next random
entries have relations. We prove the second step of the
[integral model (12)–(13)](HECKE_EVEN_DEGREE.md#a-proposed-law-for-arbitrary-histories)
on **every fixed active set**. We first construct the integral
entries modulo eight. Then we detect the quadratic coefficients by
gluing eight twists at a time.

## Conditional law

Use [the 431 sampling and notation](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions).
In particular \(G_d=E^{(d)}\) for \(E=[1,-1,1,-9,-8]\),
\(d\in Z\) with \(\operatorname{Sel}_2(G_d)=0\), \(V=E[2]\), and
\(D_I\) is the twist of \(G_d\) by the product of the primes of the
even set \(I\). Take \(k\ge2\) distinct labelled primes in one cell.
Throughout the theorem \(\Gamma=0\). Thus the first spaces are the
coordinate spaces \(U_I\) on the singleton classes \(x_i\), and the
second spaces are \(R_I=\operatorname{rad} C_I\) for the first
forms \(C_I\). The empty set contributes nothing.

Fix an admissible first history, meaning that for each pair \(i<j\)
the entries \(C_I(i,j)\) on sets containing the pair are affine on
the even subsets of the extra vertices. These histories have positive
limiting conditional mass by the [first law](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions).
Use the pivot coordinates of the
[degree theorem](HECKE_EVEN_DEGREE.md#law-on-the-vanishing-history)
separately for each pair. With at most one extra vertex the domain
is a point. Lift the binary affine coefficients to integers, for
example zero and one, obtaining skew matrices \(B_I\) with those
affine upper entries. Use zero diagonal throughout.

**Theorem 1 (Mixed radicals).** For fixed \(k\), given this history
and activity, the joint law of the second forms tends in total
variation to
\[
  (b,c)\longmapsto
     \frac{\widetilde b^{\mathsf T}B_I\widetilde c}{2}
        + Q_I(b,c)\pmod 2,\qquad b,c\in R_I.                    \tag{1}
\]
For each pair independently, its entries in \(Q_I\) are one uniform
Boolean polynomial of degree at most two on the same coordinates.
Restrict the resulting alternating forms to \(R_I\). The tildes are
any integral lifts supported on \(I\). The quotient is integral and
unchanged modulo two by altering either lift, since both inputs are
in the radical. A change of affine coefficient lifts translates \(Q\)
by a fixed affine array. Pointwise the second forms belong to the
support in (1).

The ranges are exactly [those of the degree theorem](HECKE_EVEN_DEGREE.md#law-on-the-vanishing-history).
For \(a>0,\ 0<\lambda<1/2,\ 0<A<(1-2\lambda)/3\), exclude
\(O(X/(\log X)^A)\) bases up to \(X\). The limit is uniform in the
cell and \(X^a\le Y\le\exp\exp((\log X)^\lambda)\). For one common
scale one can use \(2\lambda\) in the upper bound with its own
exceptions.

Indeed in (12) the entries on activity are even. After pivot
elimination the first digits of \(L_I/2\) fix the affine
coefficients modulo two. The next digits give \(B_I+2Q_I\bmod4\)
for \(L_I/2\), with independent coefficients before evaluation.
Every lift of \(b\in R_I\) is already a kernel lift modulo four for
\(L_I\). This gives (1) including the carry. With five vertices
there are just two variables per pair. All four values are free,
so restriction to the separate radicals gives the asserted product
law, including zero-dimensional factors.

### A mixed test

Set \(C_{1234}(2,4)=C_{1234}(3,4)=1\) and its other upper entries
zero. Take zero on the four other four-sets and just the pair bits
\(24,34\) nonzero. The four values for each pair have even sum, as
required. On \(1234\) the radical is
\(\langle x_1,x_2+x_3\rangle\). Use the restriction of the bivector
\(x_1\wedge(x_2+x_3)\) to each coordinate set, by deleting missing
coordinates. Every resulting wedge survives. On \(1245\) and
\(1345\) these are the separate coordinate wedges. On \(1234\)
neither coordinate wedge is available separately.

Each of the edges \(12,13\) occurs on its pair and three four-sets.
Both its total and each one-vertex incidence sum vanish. The
two-vertex incidence at \(4,5\) in coordinate \(12\) is one.
The sum of these second evaluations is fair. In fact there are
\(8+1+4\cdot6=33\) independent entries in this history.

## Compatible lifts with local errors

We use [Morgan–Smith, Definition 3.2, (3.6)–(3.7) and Definition 3.8](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
for the Kummer sequences. Write \(K_v\) for the binary local
condition of **the base** \(G_d\). We will use the following
consequence twice. In an extension with kernel \(V\), suppose a
given global cocycle in the quotient has local cocycle lifts at all
places, unramified away from a finite set. There is a global cocycle
lift differing from those lifts by \(K_v\) at each place. Indeed
the obstruction is in \(\Sha^2(V)=0\) by (3.6), since the locally
trivial dual classes lie in the zero base Selmer group. Match the
quotient cocycle exactly by lifting coboundaries. The discrepancies
are now \(V\)-cocycles. By (3.7) their tuple can be corrected by one
global \(V\)-cocycle modulo the \(K_v\), since the dual Selmer group
is again the base group by self-duality. This comparison is made on
actual differences, before any possible kernel of local inclusion.

Fix representatives \(x_i\). For all even \(I\ni i\) choose local
eight-Kummer cocycles \(F_{i,v}^I\) with \(4F_{i,v}^I=x_i\) exactly.
At the old places \(2,431,\infty\) and the divisors of \(d\), the
twist is constant or varies through one unramified bit. At \(i\)
only the unit bit varies. Choose one lift per possibility. At every
other vertex the localization of \(x_i\) is zero by activity, so
write \(x_i=dP\) locally with \(P\in V\) and use the twisted coboundary
of a fixed \(R\) with \(4R=P\). At remaining good places
use unramified lifts, again depending on only one bit. In particular
\(2F_{i,v}^I\) is affine in the twist bits, with increments in \(V\).

There are global cocycles \(X_i^I\) in \(D_I[4]\) doubling to \(x_i\)
such that
\[
                 [X_i^I-2F_{i,v}^I]\in K_v
\]
and, in common geometric coordinates, they too are affine with
increments in \(V\). Indeed choose an origin and binary directions
on the slice of sets containing \(i\). Use the preceding duality
argument at the origin and its unit neighbours. Take the origin plus
the sum of the indicated differences. This remains a cocycle because
changing the sign action in the four-torsion differential adds the
relative character cupped with \(x_i\), and it does not change the
action on the differences. The local requirements follow by linearity.

Outside \(I\) the errors are Kummer for \(D_I\) as well, by the
[local switches](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions).
At \(v\in I\) they are on the unramified line. Its coefficient for
\(X_i^I\) is exactly \(C_I(i,v)\). Indeed use the global cocycle
lift in Definition 3.2, with zero primitive, and pair the discrepancies
with \(x_v\). Only \(v\) contributes by activity and isotropy, and
the two lines there pair perfectly. In particular
\[
      X_b=\sum_{i\in I}\widetilde b_i X_i^I
         \ \in\operatorname{Sel}_4(D_I)\quad (b\in R_I).           \tag{2}
\]
Thus we can lift a sum even when its summands fail the first test.

## A skew lift of the first matrices

Suppress \(I\) and use additive notation for scalar cochains. Write
\(\smile_n\) for the Weil cup on \(D_I[n]\). Choose global cochains
\(f_i\) in eight-torsion with \(2f_i=X_i\), so that \(df_i\)
takes values in \(V\). Choose scalar two-cochains \(\epsilon_{ij}\)
with \(d\epsilon_{ij}=x_j\smile_2 df_i\), possible by (3.5) of
Morgan–Smith. Define
\[
  A_{ij}=\sum_v\operatorname{inv}_v
     \left(F_{j,v}\smile_8 f_i-\epsilon_{ij}\right).              \tag{3}
\]
The displayed local expression is closed since the differential
of the cup is \(-x_j\smile_2 df_i\), of exponent two. All sums
have finite support by continuity and unramifiedness outside a
finite set. Changing the primitive adds a global Brauer class,
with zero total invariant. Changing \(f_i\) by a \(V\)-cochain
allows the corresponding change of primitive by the cup of \(x_j\)
with that cochain. Keep the chosen \(F_{j,v}\) fixed throughout.

Doubling kills the primitive in the sum by the same reciprocity.
The doubled cup is \(2F_{j,v}\smile_4 X_i\). Subtracting the
isotropic cup with \(2F_{i,v}\) leaves the first error pairing,
so \(2A_{ij}=C_I(i,j)/2\) in \(\mathbb Q/\mathbb Z\), with bits
written as integers. For \(b,c\in R_I\), take the integral linear
combinations in (3). By (2) we can subtract a local eight-Kummer
lift of \(X_b\) from \(f_b\) in the cup, again by isotropy.
The remaining difference is in \(V\), so the first input reduces
to \(x_c\). This is precisely the second pairing in the reverse
cochain rule [Definition 3.8 and Lemma 3.9](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=15),
for the sequence with middle eight-torsion, kernel four-torsion
and quotient two-torsion, using the dual lift of \(X_b\).
Signs on the final binary value are immaterial. Hence
\[
        \widetilde b^{\mathsf T} A\widetilde c=C_{I,2}(b,c)/2
                           \quad\text{in }\mathbb Q/\mathbb Z.     \tag{4}
\]

### The diagonal before restriction

We prove \(A(b,b)=0\) for **every** integral \(b\). This is
important because (4) alone says nothing about the diagonal
outside the radical. Use the theta group calculation of
[Morgan–Smith, Lemmas 5.12 and 5.14, Definition 5.19 and Example 5.20](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=31).
Here are the groups and the local check for the errors in (3).

For \(n=8,2\) take
\[
 H_n=(\overline{\mathbb Q}^{\,*}\times D_I[2n])/(1,V),\qquad
 (a,P)(b,Q)=(ab\,e_{2n}(P,Q),P+Q)
\]
where the operation is given before quotienting and \(e_{2n}\) is
the Weil pairing. The subgroup divided out is central since the
commutator is \(e_{2n}^2\), and the pairing is trivial on \(V\times V\).
The projection is \(2P\in D_I[n]\), with commutator \(e_n\).
In \(H_8\) there is an equivariant homomorphic section \(s\) on
\(V\), given by \([1,P]\) for \(2P=v\in V\), since \(e_{16}\)
is trivial on four-torsion squared.

Write \(f=f_b,\ F=F_{b,v},\ x=x_b\) using the same coefficients.
For a cochain lift \(\widehat f\) to \(H_8\) define the scalar
\(\theta_f\) by
\[
 \widehat f(g)\,g\widehat f(h)
      =\theta_f(g,h)\,s(df(g,h))\,\widehat f(gh).
\]
Associativity gives \(d\theta_f=x\smile_2 df\) by commuting the
section past the first lift. Thus we can use this primitive for the
diagonal. Locally put \(t=f-F\), a cochain in four-torsion with
\(2t=X_b-2F\) representing a class in \(K_v\). Lifting in the
order \(\widehat t\,\widehat F\) gives, modulo scalar coboundaries,
\[
           \theta_f=\theta_t+\theta_F+F\smile_8 t .
\]
Indeed \(dF=0\) and the extra commutation is precisely the last
cup. The local diagonal becomes
\(F\smile_8 F-\theta_F-\theta_t\).

The first term vanishes in local cohomology by Kummer isotropy.
For the second, lift \(F\) to a sixteen-Kummer cocycle and use it
in the presentation of \(H_8\). Its self-cup is zero for the same
reason. For the third, the preimage of four-torsion in \(H_8\)
modulo \(s(V)\) is \(H_2\) by \([a,P]\mapsto[a,2P]\), since on
eight-torsion \(e_{16}(P,Q)=e_4(2P,2Q)\). Thus \(\theta_t\) is
the connecting class for \(2t\) in \(H_2\). This group is unchanged
by quadratic twisting. Indeed \([a,-P]=[a,P]\) there since
\(2P\in V\) and \(e_4(P,2P)=1\). We can therefore use a four-Kummer
lift on **the base** of the \(K_v\)-class \(2t\). Its self-cup
is again zero. This proves the diagonal assertion and hence skew
symmetry by polarization.

### Degree and the carry

Identify \(A\) with a skew matrix \(M_I\bmod4\) by \(A=M_I/4\).
Fix a pair \(i,j\) and work on its slice. Choose \(f_i\) affine
over the integers in the binary coordinates by lifting the origin
and lifting the increments of \(X_i\) to four-torsion. Restriction
of the binary affine family to this slice is still affine.

In these coordinates every coefficient of degree \(l\) in a twist
sign is divisible by \(2^l\), by expanding the product of the
individual signs. This property holds also for \(f_i\) and for
\(F_{j,v}\) with divisibility in eight-torsion. For a coboundary
use the sign expansion directly. For a choice depending on one bit,
the two lifts differ in four-torsion and a parity polynomial has
degree-\(l\) coefficients divisible by \(2^{l-1}\) for \(l\ge1\).
Products and bilinear maps preserve the property after reducing
squares of variables to themselves. Thus both \(df_i\) and
\(F_{j,v}\smile_8 f_i\) have degree at most two, including the
twisted action in each expression. The differential is \(V\)-valued
so its subset differences are too. Choose primitives at inputs of
weight at most two and interpolate them by integral subset inversion
through degree two. Their scalar differential then agrees with
\(x_j\smile_2 df_i\) everywhere. This uses no linear choice of
primitives. Taking local invariants of the closed cochains in (3)
preserves every vanishing third difference.

Consequently \(M_I\) has degree at most two modulo four, with
reduction \(C_I\). In particular \(M_I=B_I+2Q_I\bmod4\) for
some quadratic array as in (1). Equation (4) proves the pointwise
support assertion. It remains to prove uniformity on that support.


## Detecting the quadratic coefficients

Test the sign of \(\sum_I C_{I,2}(t_I)\) on the prescribed graph
and first history, with zero elsewhere. Here
\(t_I\in\bigwedge^2R_I\) and wedges are extended by zero to the full
coordinate space. Write
\[
             m_D=\sum_{I\supseteq D}t_I .
\]
This sign is constant on (1) if \(m_D=0\) for all \(|D|\le2\).
Indeed the dual tests for the polynomial part are exactly the
coordinates \(m_D(ij)\) with \(D\) disjoint from \(i,j\).
One can use all extra variables since their restrictions span the
same polynomial space after binary pivot elimination. Indices \(i,j\)
in \(D\) are redundant for that coordinate.

When the total or a singleton sum is nonzero, the
[higher translation theorem](HECKE_EVEN_SUBPRODUCTS.md#sampling-and-conclusions)
already gives mean \(o(1)\). It suffices to treat
\[
                 m_{\{r,q\}}(ij)=1,\qquad i,j,r,q
                       \text{ all distinct}.                     \tag{5}
\]
On five vertices the reduction is particularly simple. Vanishing of
the earlier tests forces the four occurrences of each edge to have
equal coefficients, since the sums on each extra vertex equate two
of the three four-set coefficients and the total fixes the fourth
coefficient. Thus the array is the coordinate restriction of a
single bivector. Any nonzero edge is detected by (5).

### The first three differences

Freeze the positions outside \(i,j,r,q\). Use independent sampling
from the cell of size \(N\), retaining the indicators for
distinctness. Partition by all directed Legendre signs between
positions and the squareclasses of each prime at the old places
\(2,431,\infty\) and the divisors of \(d\). There are
\(2^{O_k(1+\omega(d))}\) parts. These labels use individual positions
or pairs. For each \(I\) write \(t_I\) as a sum of wedges \(b\wedge c\)
in \(R_I\), each with \(b_q=0\), by choosing a basis adapted to the
coordinate at \(q\).

Keep as the main function the product of signs for the sets
containing all four positions, **including all** history, graph,
label and collision indicators. Other second signs, extended by
any bounded values where unavailable, are weights each missing a
position. Use Cauchy–Schwarz successively in \(i,j,r\) as in
[the three differences](HECKE_EVEN_SUBPRODUCTS.md#applying-the-trilinear-estimate).
At each step drop weights missing that position and duplicate the
position, leaving \(q\) single. The eighth power of the absolute
mean is bounded by the mean over the three pairs of alternatives of
the absolute inner \(q\)-mean of the eight main functions. Any
remaining weights miss \(q\) and disappear under the absolute value.
Repeated primes among the six alternatives or collisions with the
frozen positions cost \(O_k(1/N)\) at this stage.

Call the resulting cube legal for \(q\) if its eight indicators
hold. For fixed alternatives we now represent the product of its
signs on legal \(q\)'s by a bounded Frobenius function extending
off that event. A cube admitting no legal \(q\) has extension zero.
The second round of differences will remove the indicators.

## One lift for eight twists

Fix one contributing set \(I\) and one wedge \(b\wedge c\).
Use the eight parent curves for \(I\) indexed by
\(\epsilon\in\mathbb F_2^3\), with product \(P(q)\). The fixed
vertices of this product are the six alternatives and the frozen
members of \(I\). A parent contains just one alternative per slot.
Let \(L\) be the length-eight binary code of affine functions on the
cube. It is self-dual since the product of two such functions has
degree at most two and hence even sum, and \(\dim L=4\).

Use [the polarised quotient and kernel calculation](HECKE_EVEN_SUBPRODUCTS.md#lowering-a-cancelling-test)
\[
 \phi:P(q)\longrightarrow A(q)=P(q)/(V\otimes L),\qquad
 \psi=\phi^\dagger,\quad \psi\phi=2 .
\]
All these products and quotients vary by the common twist \(q\).
In particular \(W=A(q)[2]\), with its Weil pairing, is independent
of \(q\). We have
\[
  0\longrightarrow J=V^8/(V\otimes L)\xrightarrow{\phi} W
           \xrightarrow{\psi} V\otimes L\longrightarrow0.         \tag{6}
\]
Write \(\boldsymbol b,\boldsymbol c\) for the tuples of input
classes. Their rows are affine functions of \(\epsilon\), so they
die under \(\phi\). By [orthogonal lowering](HECKE_SHARED_PLANES.md#lowering-the-pairing)
the sum of the eight second evaluations equals the first pairing
on \(A(q)\) of preimages of these tuples under \(\psi\), orthogonal
to its kernel on two-Selmer. Such lifts exist by applying \(\phi\)
to the parent four-Selmer lifts.

Here **every Selmer preimage works**. In fact the kernel is generated
by \(\phi(e_\epsilon x_v)\) for vertices \(v\) in parent \(\epsilon\),
where \(e_\epsilon\) denotes its unit vector. To see this, the
preimage in \(H^1(J)\) is unique by absence of global invariants
in \(V\otimes L\). Locally it is a projection of parent Kummer data
by the kernel calculation just cited. More explicitly, if the
image is Kummer on a point \(a\), write \(\psi a=2b'\) locally.
Then \(a-\phi b'\) lifts through the split projection \(V^8\to J\)
on local points. An ambiguity from an invariant of \(V\otimes L\)
also comes from parent Kummer data by taking its half in \(P(q)[4]\).
At each vertex the inertia of the projected class therefore comes
only from parents containing the vertex. Subtract the corresponding
generators to kill this ramification. They exist by activity in
each parent. The remainder satisfies the base conditions in every
coordinate of \(J\), hence is zero. This argument needs no adjacency
between alternatives in the same slot. By adjunction, pairing a
preimage with a generator reads a parent first pairing against a
surviving input and vanishes.

### Separating the moving input

There is a map \(s:V\to W\) with
\[
        s(v)=\phi((R)_\epsilon),\quad 2R=v,\qquad
        \psi s(v)=(v)_\epsilon .
\]
The constant word makes it well defined. It is equivariant since
the twist signs at any Galois element have **bits affine on the
cube**. They change the constant lift by a word in \(V\otimes L\).
Let \(p:W\to V\) be its adjoint for the binary Weil pairings. Thus
\[
                        p\phi((v_\epsilon))=\sum_\epsilon v_\epsilon
                            \quad (v_\epsilon\in V).              \tag{7}
\]
In particular \(p\) splits via any one parent.

On every legal \(q\), \(s x_q\) is a Selmer class. At the old places
and at \(q\) all eight parents have the same local twist by the
labels. In particular the directed Legendre signs of the two
alternatives against \(q\) agree in each slot. There \(s\) is induced
by the local homomorphism obtained
by dividing \(\phi\) composed with the diagonal by two, possible
since it kills two-torsion. Its adjoint induces \(p\), so \(p\)
also respects these Kummer conditions. The singleton has the
required local class there. At the fixed vertices \(x_q\) is locally
zero by activity, and elsewhere use unramifiedness.

We claim that the preimages for the pairing can be taken to be
\[
          X,\qquad Y_0+c_q s x_q,\qquad pX=0,                     \tag{8}
\]
with \(X,Y_0\) fixed across legal \(q\)'s and both locally zero at
each of them. First subtract the moving term from the second
preimage. The two projections are now fixed. Both have zero local
class at \(q\) since all fixed singletons do. The local kernel
calculation for (6) lets us make the preimages locally zero there
by subtracting images of parent copies of \(x_q\), since every
parent uses the same ramified line.

Compare two such normalized choices at \(q,q'\). Their difference
comes from \(H^1(J)\). At old places and fixed vertices the local
twists agree by the labels, so the preceding local kernel calculation
applies. Elsewhere the difference in \(W\) is unramified, including
at \(q,q'\) by normalization on one side and good reduction on the
other. Its \(J\)-preimage is unramified there since inertia acts
trivially on (6). Subtracting fixed-vertex generators as before
leaves base Selmer classes, all zero. Those generators work for
every legal \(q\) and are locally zero there. This proves that one
choice works throughout. Finally \(pX\) satisfies the base conditions
away from the fixed vertices by the local description of \(p\).
It is a sum of fixed singletons by base vanishing after removing
inertia. Kill it by (7), using a parent containing each such
vertex. This proves (8). Take a representative of \(X\) valued in
\(K=\ker p\) using the splitting. No survival of a component of
\(\boldsymbol c\) separately is used.


## Reading both terms at the last prime

For \(C_{A(q),1}(X,Y_0)\) use the
[local comparison](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
with one legal reference prime. The old and fixed labels agree,
and both classes are locally zero at the two primes. Thus up to
a constant its bit at \(g=\operatorname{Fr}_q\) is
\[
           \gamma(g)+e_W(P_0,Y_0(g)),\qquad
           (g-1)P_0=X(g),\qquad d\gamma=X\smile Y_0.             \tag{9}
\]
Local isotropy gives the primitive by Brauer injectivity. Remove
extraneous inertia by quadratic characters as in that comparison.
Use the class function there, extending the **sign** by zero if
either local class is nonzero. We use only unramified evaluations
outside the old places and fixed vertices.

For \(C_{A(q),1}(X,s x_q)\) project the obstruction to lifting \(X\).
Form
\[
    0\longrightarrow V \longrightarrow
       T=\{a\in A(q)[4]:2a\in K\}/K
                  \xrightarrow{2} K\longrightarrow0 ,            \tag{10}
\]
identifying \(W/K\) with \(V\) by \(p\). This module is killed by
two, so the common quadratic twist acts trivially on the construction.
In particular \(T\) is unramified outside the old places and fixed
vertices.

Take a legal reference prime. At the old places and fixed vertices
project local four-Kummer lifts of \(X\) to \(T\). The same choices
apply for every legal prime there. Everywhere else use unramified
cocycle lifts to \(T\), which exist by lifting the Frobenius value.
By the duality argument preceding (2) there is one global cocycle
\(Z\) in \(T\) lifting \(X\), matching these choices modulo \(K_v\)
in the kernel \(V\). In particular it is unramified outside the
old places and fixed vertices, **including at the reference prime**.

Lift \(Z\) as a cochain to \(A(q)[4]\). It doubles to \(X\), and
its differential lies in \(K\), so its cup with \(s x_q\) vanishes
identically. Use zero primitive in Definition 3.2. The discrepancies
pair via \(p\) against \(x_q\). At the old places they vanish in the
pairing by base isotropy, and at fixed vertices \(x_q\) is locally
zero. Away from these and \(q\) one may take unramified Kummer lifts,
giving zero. At \(q\), \(X\) is locally zero also in \(K\) by
the splitting in (7). Choose \(P_0\in K\) with
\((g-1)P_0=X(g)\), and a lift \(\widehat P_0\in T\). Use the
local coboundary of a representative of \(\widehat P_0\) in
four-torsion. The only bit is
\[
     e_V\big(Z(g)-(g-1)\widehat P_0,\ m_g\big),\qquad
                     0\ne m_g\in V^g .                           \tag{11}
\]
Indeed the difference is in \(V\), and \(m_g\) is the unique
nonzero invariant, the inertia value of \(x_q\) at a transposition.
This is the [unramified cup formula, Lemma 3.9](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=19).
Every choice computes the same pairing on the event. Extend by
averaging signs over the choices, with zero for no choices or off
transpositions. The result is a class function. Under conjugation
by \(a\), transport \(\widehat P_0\) to
\(a\widehat P_0+Z(a)\), and \(P_0\) to \(aP_0+X(a)\).
The cocycle identity transports the difference in (11) by \(a\).

The product of the extended signs (9) and, when needed, (11),
including the reference constants, now represents the whole
eight-corner sign on its event. This representation has no field
depending on the varying \(q\) or ramified at an extra reference
prime. The choices can depend on the fixed cube and its label.

## Removing the history and flipping one cube

After the first three differences, every indicator can be expressed
as a product of bounded factors each omitting a slot among
\(i,j,r,q\), now treating each pair of alternatives as one slot.
For the first history use the pointwise affine law on activity.
For each endpoint pair take a frozen extra vertex as pivot if
available. Require the entry on the pair and on each four-set
obtained by adding the pivot and one other vertex. If the endpoints
contain all frozen vertices and there is no frozen extra, the pair
already contains a frozen vertex when \(k\ge5\). Thus every test
uses at most three moving positions, and the prescribed admissible
history follows. The graph and label tests are on at most two
positions. For \(k\le4\) the earlier translation suffices by
injectivity, so here \(k\ge5\).

Use the Frobenius extensions just constructed with these indicators
still present. Remove the absolute value around the inner mean by
a bounded multiplier depending only on the three pairs, choosing its
sign. Apply Cauchy–Schwarz a **second** time in each of the three
paired slots. This drops all the indicated weights, with those
missing \(q\) dropped at the last inner absolute value. Thus we
need to bound the average absolute \(q\)-mean of a product of eight
extended cube functions. The twelve alternative primes are distinct
and avoid the frozen primes up to cost \(O_k(1/N)\). Omit coincidences
with \(q\) at the same cost. A zero extension for an empty event
makes the whole product zero.

Take the first pair of alternatives in each slot, and within each
of these take its first prime. Form \(u_0,v\) from products of two
conjugates of inertia at the selected \(i,j\), respectively, with
singleton values pairing to one, as in the
[inertia construction](HECKE_EVEN_SUBPRODUCTS.md#a-translation-detected-by-inertia).
They vanish on all other singletons and fix the actions, even on
parent eight-torsion, since the base has good reduction at the
vertices and twist signs cancel. This covers \(T\) as well, since
\(A(q)[4]\) is an image of a subgroup of parent eight-torsion.
For inertia \(g_r\) switching the selected \(r\), put
\[
                 u=[g_r,u_0],\qquad z=[u,v].
\]
Both \(u,v\) fix the actions, so \(z\) fixes all cocycle values,
including \(Z\), and all quadratic labels. In particular (11) is
unchanged. By the primitive equation, left multiplication by \(z\)
changes the bit (9) by
\[
             e_W(X(u),Y_0(v))+e_W(X(v),Y_0(u)).
\]
This follows by comparing \(uv\) and \(vu\) and holds on the extended
domain, with the zero cases preserved. On a cocycle, commuting with
\(g_r\) applies \(g_r-1\) to the value at \(u_0\). By the
[quotient action formula (3)](HECKE_SHARED_PLANES.md#proof-of-the-vertex-test),
\[
 e_W((g_r-1)D,D')=
       \sum_{\epsilon:\,\text{selected }r\text{ in parent}}
         e_V((\psi D)_\epsilon,(\psi D')_\epsilon).
\]
The two endpoint evaluations require the selected \(i,j\) as well.
Hence just one cube and one corner contribute. In that corner
the change for this wedge is \(b_i c_j+b_j c_i\), since the removed
\(x_q\) has zero value at both endpoint elements. Summing over
the contributing sets gives exactly (5). The product is odd.

Finally use the [faithful character estimate](HECKE_EVEN_DEGREE.md#detecting-one-coefficient).
The joint actions and cocycles cut out fields of bounded degree for
fixed \(k\). On their kernel each scalar primitive is an invariant
character by its differential equation. The product of ramified
primes is at most \(2\cdot431\,d(2Y)^{O_k(1)}\), also after adding
one quadratic character in the expansion of the cell and square
labels. Include the transposition test. Oddness makes the sum zero
on every coset of the normal closure of the selected \(i\)-inertia,
so every contributing irreducible has faithful quotient ramified
at that prime. With \(Y\ge X^a\) the discriminants are at most
\(Y^C\) for fixed \(C\). By [Lemke Oliver–Smith, Definition 1.8
and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3), choosing
\(2C\epsilon<1/4\), the exceptional prime cost is
\(O(Y^{1/4}/N)\) on averaging that position. Otherwise the two
endpoints exceed the required fixed power of \(C\log Y\), and
the normalized full prime sums are \(O(\exp(-c\sqrt{\log Y}))\).
The quadratic expansions have absolute coefficient cost at most one
per label. Cell normalization and summation over parts cost
\(2^{O_k(1+\omega(d))}\) by the same cell bounds as in the degree
theorem. With \(\omega(d)\le(\log\log X)^2\) after its exceptions,
these costs are absorbed even with the two eighth roots.

This proves cancellation for (5). All characters nonconstant on
(1) have now been treated. The remaining characters are fixed
pointwise by (3)–(4) and the degree calculation. Divide by the
positive limiting mass of the first history and apply finite
Fourier inversion to prove Theorem 1.


## Induction for arbitrary graphs and heights

Here is a finite recursion for the proposed law and an equivalent
inductive target for the arithmetic. The recursion is proved for
the model. Its general arithmetic assertion is **open**.

Fix \(\Gamma\), lift it by its skew zero-one upper triangle and
use the pivot coordinates of the [integral model (12)–(13)](HECKE_EVEN_DEGREE.md#a-proposed-law-for-arbitrary-histories). For a prescribed history
\(\mathcal H\) through \(h-1\), let \(\mathcal B_h(\mathcal H)\)
be the finite set of arrays modulo \(2^h\) obtained by adding to
this graph lift the digits
\[
                 \sum_{l=1}^{h-1}2^l P_l .
\]
Each \(P_l\) has independent choices of binary coefficients for
monomials of degree at most \(l\) per pair, evaluated as integer
multilinear polynomials with skew completion. Keep precisely the
arrays inducing \(\mathcal H\) by (13). Integral subset inversion
and the [pivot substitution](HECKE_EVEN_DEGREE.md#a-proposed-law-for-arbitrary-histories)
show that the model gives equal weights to these arrays. The digits
here are digits of **coefficients**. Evaluation at a vertex set can
create carries.

For each retained array \(D\) choose a legal next-precision lift
\(D^+\) by setting the new coefficient digits zero. The surviving
spaces \(F_{I,h}\) are already fixed by the history and graph.
On them compute \(a_h(D)\) by (13) with \(D^+\) and kernel lifts
modulo \(2^h\). Write \(V_h\) for the image of degree-at-most-\(h\)
binary polynomial arrays restricted to these spaces. The transition
is the equally weighted mixture
\[
       \frac1{|\mathcal B_h(\mathcal H)|}
          \sum_{D\in\mathcal B_h(\mathcal H)}
                  \operatorname{Unif}\big(a_h(D)+V_h\big).        \tag{R}
\]
Indeed adding \(2^h P_h\) preserves the kernel lifts and adds just
the binary restriction. A different legal section changes the
representative in the same coset. Retain all extensions producing
the observed form to obtain the next finite set. This includes
multiplicities of the same coset coming from different lower arrays.

Specifically, at each positive model history one must show the
following for \(t_I\in\bigwedge^2 F_{I,h}\).

1. If \(m_S\ne0\) for some \(|S|\le h\), the conditional sign
   mean tends to zero.
2. Otherwise its limit must equal the average of
   \((-1)^{a_h(D)(t)}\) over the retained lower arrays in (R).

The two tests are necessary and sufficient by duality
with the monomials and Fourier inversion. Starting with the graph
and first law, induction also controls histories of zero model mass
by the preceding joint convergence. For \(h\ge2\) the old
translation theorem supplies the cases \(|S|\le1\) of the first
test. At height two on activity the lower array modulo four is
unique, (3)–(4) give the second test, and (5)–(11) finish the first.
For \(k\le5\) and \(h\ge2\) the model has full \(V_h\) on any graph,
so only cancellation remains. Beyond this range one must in general
track the mixture. Fixed-height convergence for all \(h\) would give
the group law by [truncation](HECKE_EVEN_SUBPRODUCTS.md#passing-to-the-full-groups)
and almost sure nonsingularity in the integral model.

Two uses of activity delimit the proof. A singleton can have
nonzero localization at a different vertex on a general graph, so
the common local lifts in (2) need a replacement. Also the individual
parent generators used to normalize (8) need not lie in the parent
Selmer spaces. At higher steps, admissible corrections to lifts
must themselves satisfy earlier lifting constraints. The displayed
recursion specifies the required distribution in those cases without
assuming that arbitrary corrections are available.

## Evidence and limits

This is an internal written proof for fixed \(k\) and growing bases.
Independent review is due for the choice of local lifts in (2),
the theta calculation in (3), the common kernel and section in
(6)–(8), and the two uses of differencing around (9)–(11).
The following binary checks reproduce the mixed example, test
self-duality and the single-corner calculation, and check the
dimension of the affine and quadratic evaluation spaces on five
vertices. They do not test arithmetic equidistribution.

Run at the repository root with CPython 3.12.3.

~~~sh
sed -n '/^```python$/,/^```$/p' research/arithmetic/HECKE_EVEN_SECOND.md | sed '1d;$d' | python3
~~~

```python
from itertools import combinations, product

def rank(rows):
    pivots = {}
    for r in rows:
        while r:
            key = r.bit_length()
            if key not in pivots:
                pivots[key] = r
                break
            r ^= pivots[key]
    return len(pivots)

xs = tuple(product(range(2), repeat=3))
code = [sum(1 << n for n, x in enumerate(xs)
            if (a + sum(i*j for i, j in zip(b, x))) % 2)
        for a in range(2) for b in xs]
assert rank(code) == 4 and len(set(code)) == 16
assert all(not (a & b).bit_count() % 2 for a in code for b in code)
for n, signs in enumerate(xs):
    mask = 255
    for j in range(3):
        row = sum(1 << m for m, x in enumerate(xs) if x[j] == signs[j])
        assert row in code
        mask &= row
    assert mask == 1 << n

verts = range(1, 6)
pairs = list(combinations(verts, 2))
sets = pairs + list(combinations(verts, 4))
def bit(i):
    return 1 << (i-1)

def incidence(P, D):
    return sum(1 << n for n, I in enumerate(sets)
               if set(P + D) <= set(I))

for P in pairs:
    rows = [incidence(P, D) for size in range(3)
            for D in combinations(sorted(set(verts)-set(P)), size)]
    assert rank(rows[:4]) == 3 and rank(rows) == 4
    assert all(r.bit_count() % 2 == 0 for r in rows[:4])

def first(I, P):
    return (P in [(2,4), (3,4)] and (I == P or I == (1,2,3,4)))

for P in pairs:
    assert sum(first(I, P) for I in sets if set(P) <= set(I)) % 2 == 0

entries = 0
for I in sets:
    matrix = {i: sum(bit(j) for j in I if i != j
                     and first(I, tuple(sorted((i, j))))) for i in I}
    dim = len(I) - rank(matrix.values())
    entries += dim*(dim-1)//2
    if 1 in I and ({2,3} & set(I)):
        for v in (bit(1), sum(bit(i) for i in {2,3} & set(I))):
            assert all((v & row).bit_count() % 2 == 0 for row in matrix.values())
    if I == (1,2,3,4):
        assert dim == 2 and matrix[4] == bit(2) + bit(3)
assert entries == 33 and incidence((1,2), (4,5)).bit_count() == 1
print(len(code), len(xs), len(pairs), entries)
```

The internal run printed `16 8 10 33`.
