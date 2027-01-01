# Binary matroids on quadratic twists of the curve of conductor 431

One prime per element and one common prime suffice. Over \(\mathbb Q\),
the two parts of the image of four-Selmer give the two exponents in
the Tutte sum. Over **one real quadratic field** the second Cassels–Tate
forms on these twists add under symmetric difference. Their ranks
count exact order-four factors in the finite part of the two-primary
Tate–Shafarevich group. Half this count is matroid connectivity.

The arithmetic step is a simultaneous trace calculation. It also
gives a way to count flows without an alternating sum. On a loopless
graph, take two classes in a specified trace image. For each edge
change just its twist prime. A nowhere-zero four-flow means that
at least one of the classes **fails** to lift to eight-Selmer after
each change.

## The rational twists

Use a finite labelled binary matroid \(M\) on \(L=I\sqcup J\),
represented by \(G=[1_I\mid B]\) with identity block on the chosen
basis \(I\). Put \(m=|L|,\ r=|I|\), and denote subset rank by \(r(X)\).
Allow loops, coloops and parallel elements. All vector spaces and
matrix ranks below are binary. Write \(\bar X=L\setminus X\).

Take \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\), \(V=E[2]\), and a
pool of \(m\ge1\) fixed primes \(p_i\equiv1\bmod4\) with
\((p_i/431)=-1\) as in
[the arithmetic interlace theorem](ARITHMETIC_INTERLACE.md#one-matrix-for-the-whole-family).
The pool is edgeless in the original Selmer graph and the pairing
offsets vanish on **all** supports. The
[insertion lemma](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing)
allows this choice before specifying \(B\). For \(P_U=\prod_{i\in U}p_i\)
put \(A_U=E^{(-qP_U)}\). Take a prime \(q\nmid862\) congruent to
\(3\bmod4\) with \(x^3-x-8\) irreducible modulo \(q\). Prescribe
\[
             H=\begin{pmatrix}0&B\\ B^t&0\end{pmatrix}.
\]
Theorem 1 of the linked note gives this entire labelled first
Cassels–Tate matrix with relative prime density \(2^{-\binom m2}\)
among those \(q\), hence absolute density \(2^{-\binom m2}/6\).
This is the mass of the particular matrix with its fixed labels.
Throughout take any such \(q\). For every \(U\) the two-Selmer
space is \(W_U=\langle a_i:i\in U\rangle\subset H^1(\mathbb Q,V)\)
and the form is \(H[U]\) in that basis. The \(a_i\) are distinguished
by inertia. Only two-torsion is identified across twists in this way.

Use \(U_X=I\triangle X\) and
\[
 R_X=2\operatorname{Sel}_4(A_{U_X}/\mathbb Q),\qquad
 Z_X=R_X\cap W_J,\qquad C_X=R_X\cap W_I .
\]
Multiples of Selmer groups denote **images**, here under the map
to two-Selmer. Larger \(X\) will enlarge \(Z_X\) and shrink \(C_X\).

**Theorem 1 (The Tutte sum and all minors).**
Put \(S=I\setminus X,\ T=J\cap X,\ k=\operatorname{rank} B[S,T]\).
Then \(R_X=Z_X\oplus C_X\) and
\[
 \begin{aligned}
 z_X:=\dim Z_X&=|T|-k=|X|-r(X),\\
 c_X:=\dim C_X&=|S|-k=r-r(X),\\
 d_X:=\dim R_X&=|S|+|T|-2k,\\
 T_M(x,y)&=\sum_{X\subseteq L}(x-1)^{c_X}(y-1)^{z_X}.
 \end{aligned}                                                    \tag{1}
\]
In particular \(2r(X)=r+|X|-d_X\). Labelled dimensions suffice.
Forgetting both parts and summing \(t^{d_X}\) gives just
\(T_M(1+t,1+t)\). The bases correspond exactly to the twists with
rank zero and \(\mathrm{Sha}[2^\infty]\simeq(\mathbb Z/2)^{|U_X|}\).
They already force \(|S|=|T|\). For a connected graph these are the
spanning trees, and in general the spanning forests with one tree per
component. For \(m=0\) the polynomial is \(1\), the sole basis is
empty and the twist \(E^{(-q)}\) has zero two-Selmer by the empty
support formula. The quadratic field statements require \(m>0\).

**Proof.** The radical of \(H[U_X]\) is \(R_X\). Its two kernels
are \(\ker B[S,T]\) on \(T\) and \(\ker B[S,T]^t\) on \(S\).
Eliminating the identity columns retained in \(X\) gives
\(r(X)=r-|S|+k\). This proves (1) by the rank definition of the
Tutte polynomial. Vanishing of both defects is the basis condition.
The arithmetic equivalence is (1) of the interlace theorem, with
no finiteness hypothesis on the whole group.

There are fixed coordinate completions, writing vectors as columns,
\[
 W_J\longrightarrow\ker G,\quad v\longmapsto (Bv,v),\qquad
 W_I\longrightarrow\operatorname{im}G^t,\quad u\longmapsto(u,B^tu).
                                                                    \tag{2}
\]
All coordinates absent from the source support are zero. On \(Z_X\)
the first map gives exactly the cycles supported on \(X\). On \(C_X\)
the second gives exactly the cocycles supported on \(\bar X\).
This proves the inclusions, and interchanging the parts replaces
\(G\) by the dual representation \([B^t\mid 1_J]\). The latter has
row space \(\ker G\) and full row rank, so its bases are the complements
of the original bases by projection onto coordinates. The dual at
\(\bar X\) uses the **same twist** since \(J\triangle\bar X=U_X\).
The summands exchange, giving \(T_{M^*}(x,y)=T_M(y,x)\).

### Deletion, contraction and coefficient positivity

For disjoint contracted and deleted sets \(P,D\) put \(F=L\setminus(P\cup D)\).
On \(Y\subseteq F\) the two spaces for \((M/P)\setminus D\) are
\[
           Z_{P\cup Y}/Z_P,\qquad C_{P\cup Y}/C_{P\cup F}.         \tag{3}
\]
In (2) drop the coordinates outside \(F\). A relation after quotienting
the column space by the span of \(P\) lifts by adding coefficients
on \(P\), uniquely modulo relations on \(P\). Dually a functional
on that quotient vanishes on \(P\), and two such functionals give the
same surviving coordinates exactly when their difference also vanishes
on \(F\). This proves (3), including dependent \(P\) and rank-lowering
deletions. These are subquotients of actual images in common residual
cohomology. They require no homomorphism between unrelated four-torsion
modules.

For a remaining \(e\), test \(Z_{P\cup\{e\}}/Z_P\) for a loop and
\(C_{P\cup(F\setminus\{e\})}/C_{P\cup F}\) for a coloop.
Each is a line precisely in the indicated case by (2)–(3), and
zero otherwise. Split the sum according to membership of \(e\).
For an ordinary element the two sums are exactly deletion and
contraction by (3), since neither denominator changes dimension.
A loop adds one cycle dimension whenever included and leaves the
cocycle dimension unchanged, giving a factor \(1+(y-1)=y\) on
deletion. A coloop similarly gives \(x\) on contraction.
Starting at \(1\) on an empty ground set gives coefficient
nonnegativity. With any fixed processing order each leaf picks
one basis, the contracted elements. Indeed bases avoiding an ordinary
element are the deletion bases and those using it are obtained by
adjoining it to contraction bases. Loops are excluded and coloops
forced. Thus \([x^i y^j]T_M\) counts the qualifying twists whose
paths have \(i\) forced contractions and \(j\) forced deletions.
This is the usual combinatorial positivity argument expressed by
lifting tests. It does not imply strict positivity at a flow evaluation.

## Complementary twists over a single field

Set \(K=\mathbb Q(\sqrt{P_L})\), independent of \(X\) and \(q\).
For a given \(X\) put \(A_+=A_{U_X}\), \(A_-=A_{U_{\bar X}}\).
Their supports are complementary and \(A_-\) is the twist of \(A_+\)
by \(P_L\). Identify them over \(K\), and use the action \(\sigma_X\)
of the nonidentity automorphism on the \(A_+\) model. For \(j\ge1\)
write
\[
  D_j^\pm=\operatorname{Sel}_{2^j}(A_\pm/\mathbb Q),\qquad
  D_j(X)=\operatorname{Sel}_{2^j}(A_+/K).
\]
Use \(i_\pm,t_\pm\) for the corresponding restrictions and traces,
transporting the minus maps by the chosen isomorphism. Its sign
does not affect the images. On the upper group
\(i_\pm t_\pm=1\pm\sigma_X\). These identities follow by summing
the two conjugates, with the nontrivial conjugate negated on the
twisted model.

**Theorem 2 (Signed traces and the second pairing).**
For all \(X\), in the common \(H^1(K,V)\) one has
\(D_1(X)=W:=\operatorname{res} W_L\). For every \(j\ge1\),
\[
 \begin{split}
   2D_{j+1}(X)&=i_+D_j^+\oplus i_-D_j^-,\\
   0\longrightarrow W\longrightarrow D_{j+1}(X)
     &\xrightarrow{(t_+,t_-)}D_j^+\oplus D_j^-\longrightarrow0 .
 \end{split}                                                       \tag{4}
\]
In particular \(D_2(X)\simeq(\mathbb Z/4)^m\). Identify \(W_L\)
with \(W\) by restriction. On this fixed space let \(\Omega_X\)
be the second Cassels–Tate form, pairing a four-Selmer lift of one
class with the other class in two-Selmer, with \(1/2\) read as \(1\).
In the vertex basis, with \(\Delta_X\) the diagonal indicator of \(X\),
\[
 \begin{aligned}
 \Omega_X &= H[U_X]\oplus H[U_{\bar X}]
            =\Delta_X H+H\Delta_X,\\
 \Omega_{X\triangle Y}&=\Omega_X+\Omega_Y,\qquad
 \operatorname{rad}\Omega_X=4D_3(X)=R_X\oplus R_{\bar X}.
 \end{aligned}                                                     \tag{5}
\]
The two blocks keep their original labels. Define
\(\lambda(X)=r(X)+r(\bar X)-r\). Then
\[
 \boxed{\quad \operatorname{rank}\Omega_X
   =\operatorname{mult}_{\mathbb Z/4}
       \big(\mathrm{Sha}(A_+/K)[2^\infty]/\mathrm{div}\big)
   =2\lambda(X).\quad}                                             \tag{6}
\]
Here \(\mathrm{div}\) denotes the maximal divisible subgroup.
In particular
\(D_3(X)\simeq(\mathbb Z/4)^{2\lambda(X)}
 \oplus(\mathbb Z/8)^{m-2\lambda(X)}\),
and there are no exact order-two cyclic factors in the finite part.
Equivalently the subgroup of four-Selmer generated by the two
rational four-Selmer images has index \(4^{\lambda(X)}\). Neither
rank zero nor finiteness of the two-primary group is assumed.

### Proof of the trace sequence

The residual field has group \(S_3\) and imaginary sign field, so
the real quadratic \(K\) leaves the residual image unchanged. There
are no rational two-torsion points over either field. Thus inclusions
of torsion modules give injections on global cohomology, by the
vanishing of invariants of the quotient. Kummer membership means
vanishing locally in cohomology of the curve and is unchanged by
inclusion. Consequently we can view the Selmer groups at all levels
inside their direct limit, with level \(j\) exactly the subgroup
killed by \(2^j\). Restriction is injective by inflation–restriction.

On two-torsion the traces coincide and land in the intersection of
\(W_{U_X}\) and \(W_{U_{\bar X}}\), which is zero. Restriction and
trace preserve Kummer conditions by restriction and norm of points.
By the [quadratic restriction sequence of Morgan and Smith, §8.2,
(8.4) and the sequence immediately following it](https://arxiv.org/pdf/2206.13403#page=36),
the whole upper two-Selmer group therefore comes from the rational
Selmer structure with **sum** local conditions. At the pool primes
the two lines are transverse, so their sum is unrestricted. Outside
the pool they agree with the conditions for \(E^{(-q)}\), by the
[local comparison at 431](THETA_THREE_CYCLES.md#the-local-conditions).
A global class with these conditions is a sum of the \(a_i\).
Indeed the tame inertia coordinate at each transposition prime is
one bit, and subtracting the indicated \(a_i\) leaves a class in
the zero two-Selmer group of \(E^{(-q)}\). Conversely the two
rational spaces already supply all these generators. This proves
the claim about \(W\).

The joint restriction \(i_++i_-\) is injective in every degree,
since it is injective on the subgroup killed by two. For
\(w\in D_{j+1}(X)\) the two traces are killed by \(2^j\) since
\(2^j w\in W\) has zero traces. Adding the two trace identities gives
\(2w=i_+t_+w+i_-t_-w\).

For the reverse inclusion take \(u\in D_j^\pm\) and any \(v\in W\).
Use the sequence with kernel \(A_\pm[2]\), middle term
\(A_\pm[2^{j+1}]\) and quotient \(A_\pm[2^j]\) by multiplication
by two, with Kummer conditions. The elliptic principal polarization
identifies the dual kernel with two-torsion. By
[Morgan–Smith, Corollary 4.9(2)](https://arxiv.org/pdf/2206.13403#page=14),
\[
        \langle i_\pm u,v\rangle_K
          =\langle u,t_\pm v\rangle_{\mathbb Q}=0 .
\]
The local compatibility in that corollary follows from the same
point maps as above. By the left kernel assertion of
[Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
this says precisely \(i_\pm u\in 2D_{j+1}(X)\). Joint injectivity
now gives surjectivity of the trace pair and kernel \(W\). This
proves (4). It extends the
[disjoint restriction argument for finite groups at rank zero](../arithmetic/HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works)
to finite Selmer levels here by testing against *all* upper residual
classes.

### Proof of the pairing and multiplicity formulas

At \(j=1\), (4) gives \(2D_2(X)=W\). The first form upstairs is
zero and the second is independent of the chosen half. If
\(x=i_+x_++i_-x_-\) and \(2w=x\), then \(t_\pm w=x_\pm\)
by the uniqueness in (4). Pair \(w\) with
\(y=i_+y_++i_-y_-\) and apply trace adjunction in the other direction,
Corollary 4.9(1). The result is the sum of the two rational first
pairings on \((x_\pm,y_\pm)\).

In fact the whole sequence of forms shifts up one level. Write
\(F_j=2^{j-1}D_j\) on each curve, and pair a level-\(j\) lift of
the first argument against the second in \(F_j\). This is
well-defined because a change of lift is killed by \(2^{j-1}\)
and the second argument is a \(2^{j-1}\)-multiple. By (4),
\(F_{j+1}(X)=i_+F_j^+\oplus i_-F_j^-\). For any level-\((j+1)\)
lift \(w\) of \(x\) we have
\(x=2^jw=\sum_{\pm}i_\pm(2^{j-1}t_\pm w)\). Its traces are
therefore level-\(j\) lifts of the two components. The same
adjunction gives the orthogonal sum of their level-\(j\) forms.

Return to the second form. For each possible nonzero entry
\(ij\) of \(H\), exactly one endpoint is in \(I\). Thus the endpoints
are in the same block for \(U_X\) precisely when exactly one belongs
to \(X\). This proves the matrix and additivity statements. The
block radicals are \(R_X,R_{\bar X}\), also the image \(4D_3(X)\)
by doubling (4) at \(j=2\).

By (1) the radical has dimension \(d_X+d_{\bar X}=m-2\lambda(X)\).
In the direct limit, Kummer gives a divisible point subgroup with
quotient the two-primary Tate–Shafarevich group. The sequence splits
as abelian groups since the point subgroup is divisible. As in the
interlace theorem, finite two-rank gives a sum of Prüfer groups and
finite cyclic groups. The difference
\(\dim 2D_2(X)-\dim 4D_3(X)\) counts precisely the cyclic factors
of order four. A divisible factor contributes to both sides equally.
This proves (6) and the group descriptions. For the index assertion,
(4) identifies the subgroup with \(2D_3(X)\), and doubling identifies
the quotient with \(W/4D_3(X)\) since \(W\subseteq 2D_3(X)\).

## Recovering flows by failed lifts

**Theorem 3 (Single-element tests).**
In \(W\) form the spaces
\[
 \begin{aligned}
 Z&=(1-\sigma_\varnothing)D_2(\varnothing),&
 C&=(1+\sigma_\varnothing)D_2(\varnothing),\\
 K_e&=Z\cap 2(1-\sigma_{\{e\}})D_3(\{e\}),&
 L_e&=C\cap 2(1+\sigma_{\{e\}})D_3(\{e\}).
 \end{aligned}                                                     \tag{7}
\]
The right sides use just the empty set and singletons in the \(X\)
indexing. Only the resulting residual classes are compared. Then
\[
 \begin{aligned}
 Z=W_J,\quad C=W_I,\quad K_e=Z_{L\setminus\{e\}},\quad L_e=C_{\{e\}},\\
 Z_X=\bigcap_{e\notin X}K_e,\qquad
 C_X=\bigcap_{e\in X}L_e ,
 \end{aligned}                                                     \tag{8}
\]
with empty intersections in \(Z,C\) respectively. Hence these
\(m+1\) marked Selmer calculations recover all the minors in (3)
without requiring a marked vertex basis or any rational pairing
entries as input. They use the actual subspaces and Galois actions.
Orders of groups alone do not specify these intersections.

For \(t\ge1\) the number of ordered \(t\)-tuples in \(Z\) such that,
for every \(e\), at least one member lies outside \(K_e\) is
\[
        \sum_{X\subseteq L}(-1)^{m-|X|}2^{t z_X}
             =(-1)^{m-r}T_M(0,1-2^t).                              \tag{9}
\]
For a graphic matroid this counts nowhere-zero
\(\mathbb F_2^t\)-flows. If there are no loops one may replace
\(K_e\) in the exclusion test by \(4D_3(\{e\})\), dropping the sign
projection entirely at that step.

**Proof.** By (4), \(1\pm\sigma_X\) maps \(D_2(X)\) onto
\(W_{U_X},W_{U_{\bar X}}\) respectively. On \(D_3(X)\) the maps
\(2(1\pm\sigma_X)\) have images \(R_X,R_{\bar X}\) respectively.
Intersecting with the two coordinate spaces proves (7)–(8) by (2).
For the unsigned test (5) gives
\[
              Z\cap 4D_3(\{e\})=Z_{\{e\}}\oplus Z_{L\setminus\{e\}}.
\]
The first term vanishes precisely for a nonloop. On a loop the
unsigned test misses its free coordinate. At a coloop \(K_e=Z\),
correctly forbidding a nowhere-zero flow.

By (2) each member of \(Z\) gives a cycle, and (8) tests its zero
coordinates. Excluding simultaneous zero at every element gives
(9) by inclusion-exclusion and then (1). For graphs the kernel
of a binary incidence matrix consists of even edge sets, including
arbitrary loops. Taking \(t\) coordinates gives the flow condition
at each vertex. Equivalently the sum in (9) is the specialization
at \(2^t\) of the flow polynomial. Indeed over any finite abelian group
of order \(k\), values on nonforest edges of \(X\) are free, and
leaf elimination uniquely fills the forest edges for conservation
with oriented signs. The last equation of each component follows
by summing. Thus the number supported on \(X\) is \(k^{z_X}\).

Dually the count for \(C,L_e\) is \((-1)^rT_M(1-2^t,0)\).
In a graph with \(b\) components this is the number of proper
\(2^t\)-colourings divided by \(2^{tb}\), since cuts are differences
of vertex labels modulo componentwise translations. For a connected
plane graph these are the flows of the plane dual. Indeed taking
differences across the primal edges gives an even boundary sum
around each face, and the dimensions agree by Euler's formula.
This also proves the cycle–cut identification in the opposite
direction by orthogonality. At \(t=2\) it gives the four-colour
criterion on a bridgeless plane graph. The count is nonnegative
by construction. Strict positivity for every such graph would
require proving the simultaneous avoidance of the subspaces in
(7). No independent proof of the Four Colour Theorem follows here.

The same data recover the binary matroid Penrose polynomial in the
[cycle convention](CYCLE_COVERS.md#the-signed-evaluation).
Let \(\ell_e\) be the unique functional on \(Z\) with kernel \(K_e\),
zero for \(K_e=Z\). These are the individual coordinates of (2).
Thus for any \(Y\) the kernel of the form
\(\sum_{e\in Y}\ell_e\otimes\ell_e\) consists of the cycles whose
intersection with \(Y\) is orthogonal to every cycle. Summing
\((-1)^{|Y|}s^{\dim\ker(\sum_{e\in Y}\ell_e\otimes\ell_e)}\)
gives that polynomial. This symmetric form on \(Z\) can have
nonzero diagonal, unlike the alternating \(\Omega_Y\) on \(W\).

## A triangle and a check on the odd supports

**Proposition 4 (A three-prime certificate).**
Take the pool \(13,73,137\) in this order. All offsets vanish.
At \(q=647\) the basis \(I=\{13,137\}\), with \(J=\{73\}\),
gives the triangle, \(B=(1,1)^t\). Hence \(T_M=x^2+x+y\).
The three good supports are \(\varnothing,\{13,73\},\{73,137\}\).
At \(X=\{73\}\) the full product twist \(E^{(-84118411)}\)
has rank one and
\[
 \mathrm{Sha}[2^\infty]\simeq
 \begin{cases}
  (\mathbb Z/2)^2&\text{over }\mathbb Q,\\
  (\mathbb Z/4)^2&\text{over }\mathbb Q(\sqrt{130013}).
 \end{cases}
\]
Its rank stays one over that field.

**Certificate.** For the [level-1724 form](CODE_THETA.md#the-form-and-the-uniform-identity)
with \(c(3)=1\), the three coefficients \(c(qp_i p_j)\) in order
\(12,13,23\) are
\[
 \begin{array}{c|rrr}
 q&12&13&23\\\hline
 3&0&0&24\\
 23&-4&4&0\\
 647&-36&-24&4
 \end{array}
\]
The row at 23 proves edgelessness by the
[matching congruence](THETA_GRAPH.md#reading-the-full-graph).
The [signed comparison and pair formula](THETA_THREE_CYCLES.md#reading-one-form-on-many-supports)
give the entries as the row divided by four modulo two. The true
triple matrix differs from the pair matrix by a constant alternating
matrix \(D\) independent of \(q\). These coefficient readings use
the internal ordinary comparison. Theorems 1–3 do not require it.

Use the twist model
\(y^2=x^3-139d^2x-634d^3\), \(d=-qP_L\), obtained at \(d=1\)
by \(x=4x_0-1,\ y=4(2y_0+x_0+1)\) on \(E\). Here are points
\((a/h^2,b/h^3)\) on the full product twists.

| \(q\) | \(a\) | \(b\) | \(h\) | inertia bits |
|---:|---:|---:|---:|:---:|
| 3 | −4421537 | 6684079436 | 1 | 010 |
| 647 | 200674874753119 | 746268289293956606528 | 545 | 101 |

At each pool prime \(p\) the bit is \(1\) exactly when \(p\mid a\).
Indeed \(p\nmid h\). Over the ramified extension adjoining \(\sqrt d\)
the point on the good model has first coordinate \(x/d\). It is
anti-invariant, so its reduction is killed by two, and is nonzero
exactly when \(x/d\) is integral. The same anti-invariance holds
for a possible half defined on the twist over any unramified
extension, so its double would reduce to zero. Conversely when
the point reduces to zero the formal group has unique division by
two since \(p\) is odd. The unique formal half is anti-invariant
and descends to the twist. This proves the inertia test by Kummer.

Point classes lift through four-Selmer. On both rows the pair
matrix already kills the displayed vector. Thus \(D\) kills two
independent vectors. An alternating three-by-three matrix has rank
zero or two, forcing \(D=0\). At 647 the triple radical is a line.
The nonzero point class gives positive rank since rational torsion
has odd order, and (1) bounds it by one. The two remaining factors
are elementary by the interlace theorem. Over \(K\) the other
rational character is the empty twist of rank zero. The two ranks
add by the rational projectors \((1\pm\sigma)/2\) on points tensored
with \(\mathbb Q\). Now (6) gives two factors of order four, and
the rank exhausts the single residual direction lifting through
eight. The three singleton tests for flows all have zero kernel
in the one-dimensional \(Z\), giving three nowhere-zero four-flows.

**Why even offsets alone are insufficient.** In the
[certified four-prime pool](THETA_THREE_CYCLES.md#an-explicit-four-prime-pool)
all even offsets vanish. On its first three primes \(13,181,241\)
at \(q=23\), the pair row is \(4,24,28\), again bits \(101\).
But on the triple \(d=-13042679\) take
\[
             (a,b,h)=(72987732883,116039870681156864,51).
\]
Its inertia vector \(110\) is not killed by the pair matrix.
The triple offset must be nonzero. It persists at \(q=463\), where
the three coefficients are \(0,0,8\). The pair matrix now vanishes
but the true triple form has rank two, giving lifting dimension
**one instead of three**. Even data can still recover
the labelled graph and hence the polynomial by linear algebra.
They alone do not justify identifying its odd kernels with the
actual liftable classes.

### Verification and comparison

Run the [checker](replay/check_selmer_matroids.py) from the repository root.

~~~sh
sage -python research/combinatorics/replay/check_selmer_matroids.py
~~~

The internal run with Sage 10.9 and g++ 13.3.0 counted the fifteen
pair coefficients directly, checked all three point equations and
inertia vectors, tested all eight possible offsets and reproduced
the failure on the control triple. The points were found with PARI/GP
2.15.4. No rank estimate from that search enters the proof. A separate
binary check covered the 1,303 systematic matrices with \(0\le r\le m\le6\)
in fixed part order. It compared column spans, principal radicals,
the kernel in (5), the intersections (8) and direct two-bit flow
counts. These checks do not compute eight-Selmer over number fields
or establish the general descent.

For comparison, [Brijder and Hoogeboom, Theorem 24](https://arxiv.org/pdf/1010.4678#page=18)
derive weighted Tutte recovery from distance to bases for any matroid.
Their distance at \(X\) is \(c_X+z_X\). [Oum, Proposition 3.1](https://mathsci.kaist.ac.kr/~sangil/pdf/vertexminor.pdf#page=7)
identifies fundamental graph cut-rank with connectivity, using
\(\lambda+1\) for the latter. These account for the combinatorial
identities behind (1) and (6). [Ellis-Monaghan and Moffatt, Theorems
4.2 and 5.4](https://arxiv.org/pdf/1108.3321#page=11) treat medial
valuations of embedded graphs and a four-colour criterion using
the ribbon graph polynomial of the Petrie dual of a connected
loopless plane graph. Their topological Penrose convention is
separate from the binary one used here. The extra statements here
concern the signed Selmer maps, the simultaneous second pairings
and the arithmetic realizations. No priority claim is intended.
