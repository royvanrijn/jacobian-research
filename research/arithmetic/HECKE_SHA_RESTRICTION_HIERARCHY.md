# An unbounded hierarchy of marked Tate–Shafarevich restrictions

Two blocks of split primes suffice. Keep the two directions of the
[four-face test](HECKE_SHA_CUBE_RESTRICTIONS.md#the-invariant-in-one-cube)
and let the other directions split at both blocks. Over the auxiliary
field the composite of the two graph maps is now a **scalar in a
group ring**. Terms of degree \(d\) need \(d\) auxiliary directions
to survive. Reading the composite needs two more directions.

**Theorem (Restriction hierarchy).**
For every \(n\ge2\) there are continuum many distinct totally real
infinite multiquadratic extensions of \(\mathbb Q\), with markings, for
\(E=[1,-1,1,-9,-8]\) having the following properties. Use
\[
 W=D\oplus\langle b,c\rangle,\qquad
 D=\bigoplus_{i\ge1}\mathbb F_2 a_i,\qquad G=W^\vee .
\]
A marking sends \(w\) to a squareclass \(d(w)\). Put
\(F_U=\mathbb Q(\sqrt{d(u)}:u\in U)\) and, for \(A=v+U\), put
\(X_A=\Sha(E^{d(v)}/F_U)[2^\infty]\). Use compatible roots to take
signed restrictions and the common \(G\)-action as in the
[infinite comparison](HECKE_INFINITE_SHA.md#the-infinite-group).

* \(E(F_W)=0\), all vertex groups vanish, the rational binary graph
  and split-prime labels agree, and the abelian groups \(X_A\) agree
  in isomorphism type at **every finite affine space**.
* Through dimension \(n\) the entire marked diagrams are isomorphic,
  simultaneously for restrictions, actions and signed traces.
* Through dimension \(n+1\) even the diagrams of signed restrictions
  alone are pairwise nonisomorphic. The marked actions on \(X_W\)
  are pairwise nonisomorphic too. Two examples remain distinct even
  after continuous relabelling of \(G\).

An isomorphism through dimension \(n\) gives one isomorphism per affine
space of dimension at most \(n\), commuting with every inclusion in
that range. Thus different hyperplanes use the same maps on all their
shared subspaces. No common embedding into the omitted ambient group
is part of this datum.

The top group here is \(C_4^{(\mathbb N)}\oplus C_2^{(\mathbb N)}\),
where \(C_m=\mathbb Z/m\). The construction has just three split primes.
It leaves open the additional requirement of a divisible top group
at arbitrary depth, as well as continuum many types *up to relabelling*
at arbitrary depth. It concerns two-primary groups with signed faces.
No matching of pairings is required.

## The scalar and the degree of detection

First take \(D\) finite of dimension \(k\). Write
\[
 H=D^\vee,\quad R=\mathbb F_2[H],\quad I=\ker(R\to\mathbb F_2),
 \qquad G=H\times\langle\sigma,\tau\rangle ,
\]
where \(\sigma,\tau\) flip \(b,c\), respectively. For a basis \(h_i\)
dual to the \(a_i\), the \(t_i=1+h_i\) identify \(R\) with the
polynomial ring on \(k\) variables modulo \(t_i^2=0\). The ideal \(I^j\)
consists of terms of degree at least \(j\). For \(U\le D\) write
\(R_U=\mathbb F_2[U^\vee]\) and use the quotient \(R\to R_U\).

Here are the arithmetic conditions for the finite calculation.
Protect infinity and \(2,431,3,11\) by local squares. Use independent
generators of disjoint squarefree support. The auxiliary ones use only
good three-cycle primes, meaning good odd primes with Frobenius
of order three on \(E[2]\). The blocks at \(b,c\) have respectively one
and two good odd primes split in the two-division field, with only
three-cycle primes in the rest of the support. Every other generator
is square at each split prime. A change of basis within \(D\) is
harmless. In input coordinates of lengths \(2,4\), require the rational
relaxed graph to have matrix
\[
 \begin{pmatrix}J&C_0\\ C_0^t&J\oplus J\end{pmatrix},\qquad
 J=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
 C_0=\begin{pmatrix}1&0&0&0\\0&0&1&0\end{pmatrix}.                 \tag{1}
\]
At each split prime the input plane is the Kummer plane for the
ramifying generator and the dual output plane is unramified.

**Proposition (Classification with actions).**
In this family there is a scalar \(\lambda\in I\) compatible with
passing to every \(U\le D\). For \(m\ge2\) the marked diagrams through
dimension \(m\), including actions and traces, are isomorphic exactly
when
\[
                       \lambda-\lambda'\in I^{m-1}.                \tag{2}
\]
For \(1\le d\le k\) one can prescribe any class in \(I^d/I^{d+1}\)
with all lower terms zero. Two different such classes are distinguished
in dimension \(d+2\) by restrictions alone.

### Arithmetic of the two blocks

The [base certificate](HECKE_SELMER_SPECTRUM.md#eight-dimensions-from-six-cubic-classes)
gives zero initial two-Selmer and full \(S_3\) image. As in the
[quadratic cut](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works),
every nontrivial product of the generators ramifies away from the
two-division field's ramification. The tower therefore misses its
quadratic subfield, so the residual image stays full. The
two-Selmer group over \(F_D\) vanishes. Indeed a nonzero binary
group would have a nonzero \(H\)-fixed vector. It descends by
inflation–restriction and the local conditions descend unchanged.
At protected primes the extension splits, at three-cycles the local
cohomology is zero even after residue degree two, and elsewhere
unramified conditions descend on inertia. At rational vertices of
the full tower the same local cohomology calculation ignores the
three-cycle primes. The active principal matrices of (1) are
invertible, since \(C_0(J\oplus J)C_0^t=0\). Thus every vertex
has zero two-Selmer.

We recall the precise finite descent facts used below. Rank vanishes
by character decomposition, residual points vanish by full image,
and finite-layer point groups are trivial by the
[reductions of orders 1 and 11](HECKE_INFINITE_SHA.md#a-curve-with-no-new-points).
Signed restrictions inject by Kummer and inflation–restriction.
The signed vertex norms sum to multiplication by the field degree,
so the primary group at each finite layer has bounded exponent and
is finite by finite Selmer descent. By perfect Cassels–Tate duality and
[restriction–corestriction adjunction](https://arxiv.org/pdf/2206.13403#page=14)
(Corollary 4.9, with Kummer conditions preserved by restriction and
norm), each signed trace is onto. In the full group \(X=X_W\)
this gives
\[
 X_{v+U}=\operatorname{im}\sum_{g\in U^\perp}(-1)^{v(g)}g .         \tag{3}
\]
Here and below characters in exponents are written additively. The
same formula works inside any finite ambient space, using the
appropriate quotient. Only this finite part of the
[norm argument](HECKE_INFINITE_SHA.md#recovery-and-transfer) is needed.

Relax at all places over the three split primes in \(F_D\). Choose
one place above each prime, transport the rational coordinates and
index the places by \(H\). As in the
[quadratic-field graph](HECKE_SHA_CUBE_RESTRICTIONS.md#the-matrix-over-the-first-quadratic-field),
localisation gives a graph on all inputs. Its input kernel is the
zero Selmer group. The image is Lagrangian for the quadratic form
pairing inputs with outputs by
[Klagsbrun–Mazur–Rubin, proof of Theorem 3.9 and Propositions 5.8–5.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9)
at coefficient prime two with trivial residual action at these good
odd places. In applying the localisation argument, impose the
unchanged Kummer Lagrangians at the other exceptional places and
project away those factors. The image remains singular and equals
its orthogonal complement by taking the orthogonal of the intersection.
Thus the binary matrix is alternating. By equivariance
it gives an \(R\)-matrix
\[
                         \begin{pmatrix}A&C\\ C^t&B\end{pmatrix}.  \tag{4}
\]
Transposition uses \(h^{-1}=h\).

With compatible places, the matrix over \(F_U\), \(U\le D\), is
exactly its group-ring quotient. Restriction repeats the coordinates
over the cosets of \(U^\perp\) in \(H\), an injective map from
\(R_U\) to \(R\) intertwining multiplication by an entry with
multiplication by its quotient downstairs. Inputs downstairs are
free. In particular (4) reduces to (1).

In fact **all diagonal entries of (4) vanish in \(R\)**. In each
such entry the coefficient at the identity vanishes by binary
alternation. For \(h\ne1\) take the quotient by \(\langle h\rangle\).
The identity coefficient there is the sum of the old coefficients
at \(1,h\), and again vanishes. This deals with the possible
same-coordinate interactions between distinct places.

The matrices \(A,B\) are invertible since \(I\) is nilpotent. Define
\[
        h_*=B^{-1}C^t,\qquad f=A^{-1}C,\qquad
        f h_*=\lambda\,1_{2}.                                      \tag{5}
\]
Indeed \(A\) is a unit times \(J\), and \(CB^{-1}C^t\) is alternating
of size two since \(B^{-1}=(B^{-1})^t B B^{-1}\). Thus (5) defines
a scalar, with zero augmentation by (1). It passes to all quotients.
Changing the chosen places just changes the simultaneous bases.

### The full group and its six face images

For any finite affine space let \(e\) be the dimension of its projection
to \(\langle b,c\rangle\) and \(r\) the dimension of its direction
inside \(D\) (the kernel of projection). The complete group table is

| Projection | \(X_A\) |
|---|---|
| point | \(0\) |
| line varying only \(b\) | \(C_2^{2\cdot 2^r}\) |
| line varying only \(c\) | \(C_2^{4\cdot 2^r}\) |
| line varying both | \(C_2^{6\cdot 2^r}\) |
| plane | \(C_4^{4\cdot 2^r}\oplus C_2^{4\cdot 2^r}\) |

To see this, order the auxiliary bits first, then \(b,c\). Point
projections have vanishing binary group by the same fixed-vector
argument on the constant twist. For a line projection both children
are zero, so the group is binary. Descent relaxes exactly the varying
primes, each with \(2^r\) places and two inputs per place. Indeed the
constant block is solved by its invertible principal matrix if active,
or deleted if inactive. For a plane projection cut at \(c\).
The children have zero binary intersection. Over the field of the
kernel of projection their relaxed descriptions are \(y=0\) and
\(y=h_*x\), using the quotient of (4). Here \(x,y\) are the two
blocks of inputs and \(h_*\) is split injective by (1). This works
also with auxiliary components added to the varying directions,
since they are square at both blocks and signs disappear on binary
classes. The [cut formula](HECKE_INTEGRAL_SELMER_TOWER.md#why-the-cut-works)
therefore gives the two children in direct sum as the doubles.
Only the two primes at \(c\) contribute to binary dimension, each
with \(2^{r+1}\) places in the lower field. This gives the last row.

Now use the full space. The relaxed space \(S=R^2\oplus R^4\) embeds
in \(N=X[2]\) by restriction. At all three split primes the unramified plane
and the chosen ramified plane restrict into the upper condition.
Together they span the local cohomology. Equivalently \(S\) is the
sum of the two coordinate face images through zero. It is fixed
by \(\sigma,\tau\). In \(S\) the opposite pairs of faces over \(D\) are
\[
 \begin{array}{c|cc}
     &0&1\\ \hline
 c\text{ fixed}&P:\ y=0&P':\ y=h_*x\\
 b\text{ fixed}&Q:\ x=0&Q':\ x=fy\\
 b+c\text{ fixed}&S&S
 \end{array}                                                       \tag{6}
\]
where the last row fixes the sum of the two bits. These are precisely
the six line calculations above. In particular \(2X=P\oplus P'\).
The composite in (5) is intrinsic on \(P\) by projection along the
two axes of \(S\). Indeed \(P'\) gives the map from \(P\) to \(Q\)
and \(Q'\) gives the reverse map. Since \(2X\cap Q=\operatorname{im} h_*\)
and \(Q\cap Q'=\ker f\), the binary rank of the composite is
\[
       \dim(2X\cap Q)-\dim(2X\cap Q\cap Q')
                     =2\operatorname{rank}_{\mathbb F_2}(\lambda:R\to R).
                                                                     \tag{7}
\]
With the action, the scalar itself is intrinsic since \(P\) is free
and faithful over \(R\). This proves necessity in (2) by testing
\(U+\langle b,c\rangle\) for all coordinate \(U\) of dimension at
most \(m-2\). Their quotients retain precisely the monomials supported
on the selected coordinates.

## One presentation for comparing all subspaces

Choose an \(R\)-linear section \(j\) of \(f\), possible by (1),
and write \(y=ju+h_*v\). This is
a basis change since modulo \(I\) the image of \(h_*\) is the kernel
of \(f\). Then \(S\) has coordinates \((x,u,v)\) in three copies
of \(R^2\), with \(fy=u+\lambda v\). The only moving face in (6)
is \(Q'\).

On \(N\) the involution \(\tau\) acts trivially by the cut. The
kernel of \(1+\sigma\) there is exactly \(S\), by binary descent
to \(F_D\) with both blocks relaxed. By (3) and (6) the image is in
\(Q\cap Q'\). Its binary dimension is \((8-6)|H|\), the full
dimension of that intersection. Hence choose \(R\)-linear lifts
\(\ell:R^2\to N\) with
\[
 N=S\oplus\ell(R^2),\qquad
              (1+\sigma)\ell(v)=(0,\lambda v,v).
\]
Choose halves \(z_i(a)\) of \((a,0,i a)\) for \(i=0,1\) and the
two standard basis vectors \(a\) of \(R^2\). Use all their
\(H\)-translates as cyclic generators. We can arrange
\[
 \tau z_i(a)=(-1)^i z_i(a),\qquad
 (1+\sigma)z_i(a)=(0,(1+i\lambda)a,0).                             \tag{8}
\]
The first formula follows from the two components of the double.
For the second, the value must be in \(Q\), and adding the double
must give an element of \(Q'\), by the two signed norms. The displayed
choice satisfies both conditions. Any discrepancy lies in \(Q\cap Q'\)
and is corrected by adding an element of \(N\), preserving the first
formula. Prescribe this on the basis and translate.

These generators and \(N\) present \(X\) with only the binary relations
and specified doubles, since doubling identifies \(X/N\) with \(2X\).
In particular \(X\) is additively
\((\mathbb Z/4)[H]^4\oplus R^4\) as an \(H\)-module. One can identify
the underlying groups for two scalars, keeping \(S\), the extra binary
generators and all halves in the same coordinates. The two actions
agree on \(S\) and \(X/S\). The block involutions act trivially on
both of these binary modules. If \(\Delta=\lambda'-\lambda\), the
difference of the two actions of any \(g\in G\) factors as an
\(R\)-linear map
\[
                              X/S\longrightarrow\Delta S.          \tag{9}
\]
More precisely it is \(\Delta\) times a map into \(S\), directly
by (8) and the formula for \(\ell\).

### Why skew spaces and their overlaps agree

Suppose \(\Delta\in I^{m-1}\). For a space \(A\) of dimension at
most \(m\) let \(U\le D\) be the kernel of projection on its direction
space and put \(L=U^\perp\le H\). For a basis \(s_i\) of \(L\) set
\[
  p_i=1+s_i,\qquad p_L=\prod_i p_i=\sum_{s\in L}s .
\]
When \(\dim U\le m-2\), the image of \(\Delta\) in \(R_U\) is zero.
Thus
\[
             \Delta\in(p_i:i),\qquad \Delta p_L=0,                 \tag{10}
\]
since \(p_i^2=0\). The empty basis causes no exception.

If \(e=2\), the annihilator of the direction of \(A\) projects
isomorphically to \(L\). Lift \(s_i\) in it to \(g_i\), possibly
involving either or both block involutions. Its signed norm is the
product of \(T_i=1\pm g_i\) with signs given by the translate.
On \(S\) and on \(X/S\), \(T_i\) acts by \(p_i\). Telescoping the
difference between the two products using (9) gives image contained in
\[
           \sum_i \Delta\Big(\prod_{j\ne i}p_j\Big)S
                         \ \subseteq\ p_L S.                      \tag{11}
\]
Indeed in (10) every generator other than \(p_i\) repeats a factor.
Both products already map \(S\) onto \(p_L S\), so their images
are the **same subgroup** by (3). The actions on it agree by (9)–(10),
since its image modulo \(S\) is contained in \(p_L(X/S)\).
Use the identity there.

If \(e=1\), first take the signed norm to the corresponding full
line face \(F\) of (6), then the remaining norm. The remaining
generators project to a basis of \(L\), and on \(F\subset S\)
act in the norm by \(p_i\). Thus the group is \(p_L F\). Use the
identity except on \(Q'\), where the isomorphism is the shear
\[
                         (x,u,v)\mapsto(x+\Delta v,u,v).
\]
This works even for \(\dim U=m-1\). It respects all inclusions
with the same projected line. At a transition from a line to a
plane the smaller kernel has dimension at most \(m-2\), so the
shear is already the identity there by (10). Point projections
are zero. This proves simultaneous compatibility, including for
different translates and arbitrary intersections in the indexing
diagram. The trace maps follow by equivariance, the signed norm
identity and injectivity. This proves sufficiency in (2).

## Prescribing the first nonzero term

Choose the auxiliary generators first, each on one fresh three-cycle
prime, by the [ray class construction](HECKE_SELMER_SPECTRUM.md#two-ways-to-choose-primes).
For \(\eta\in I^d\), prescribe the links and within-block matrices
in (4) by
\[
 A=\alpha J,\qquad B=\beta_1 J\oplus\beta_2 J,\qquad
 C=\begin{pmatrix}1&0&0&\eta\\0&0&1&0\end{pmatrix}.                \tag{12}
\]
The three units are **unspecified**. To obtain these conditions,
choose the split primes successively. On the old relaxed basis
over \(F_D\), prescribe both unramified output coordinates at
one place over the new prime. This prescribes every group-ring
entry from old to new since the basis includes each old input at
each of its places. Use
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
over \(F_D\) with initial element the identity. The hypothesis is
full \(S_3\) image, the finite subgroup is the span of that basis,
and the target is \(E[2]\). The element fixes the residual and
abelian fields, including previous generator extensions over
\(F_D\). Take a finite quotient containing the cocycle fields and
those extensions, normal over \(\mathbb Q\). Chebotarev over
\(\mathbb Q\) with a chosen prolongation gives the required split
prime, exactly as in the
[two-place construction](HECKE_SHA_CUBE_RESTRICTIONS.md#realising-the-graphs-and-all-cuts).
Symmetry supplies the transpose. In particular set all links
between the two primes at \(c\) to zero over \(F_D\).

Toggle the ramified plane at each new prime to obtain rational
diagonal block \(J\). This leaves evaluations on zero new input
unchanged. The alternating diagonal argument for (4) gives exactly
the units in (12). Realise each block after selecting its primes
by the same ray class construction, with one extra three-cycle
prime and local squares at protected places and earlier supports.
This gives disjoint supports and zero unit labels at all split primes.

Computing (5) now gives
\[
                 \lambda=(\alpha\beta_2)^{-1}\eta
                              \equiv\eta\pmod{I^{d+1}}.            \tag{13}
\]
Thus all squarefree degree-\(d\) coefficients can be prescribed
independently. On a coordinate \(d\)-space the corresponding coefficient
is multiplied by the norm of its entire dual group, of binary rank one
when the coefficient is one. Equation (7) reads out twice that bit.
This finishes the proposition.

For the four-dimensional test take \(D=\langle a_1,a_2\rangle\)
and \(\eta=0\) or \((1+h_1)(1+h_2)\). The full group in both
cases is \(C_4^{16}\oplus C_2^{16}\). All thirty affine hyperplanes
with all their subspaces agree by the same comparison. The four-face
ranks are zero and two. In general take \(d=n-1\) and the product
of the \(d\) distinct \(t_i\) on a \(d\)-space. Its group-ring
expansion has coefficient one at every group element, so multiplying
by any unit of augmentation one fixes it.

## Passage to infinite towers

There is a quantifier issue here. Choosing the three split primes
over one finite auxiliary field does not prescribe their graph over
an infinite list of later fields. The following selection keeps
the **entire matrix** unchanged when extending scalars.

Start with a finite auxiliary space \(D_0\) and the two blocks
already constructed. We first keep the basis of \(D_0\) fixed.
At a finite stage \(D_1\supseteq D_0\), take
a space \(T\) of fresh independent auxiliary generators, each on
one three-cycle prime and square at all protected and old support
places. Choose compatible places over the three split primes.
Write the matrix over \(D_1\oplus T\) as a polynomial in the new
variables \(1+h_i\) for the dual basis of \(T\), with coefficients
over \(R_{D_1}\). Its constant matrix is the old one by quotient
compatibility. Restricting to \(D_1\oplus\langle w\rangle\) for
\(0\ne w\in T\) replaces the new variables by \(w_i t\) with \(t^2=0\).
The coefficient of \(t\) is therefore a **linear** function of \(w\)
into the space of six-by-six matrices over \(R_{D_1}\).

Take \(\dim T>36\cdot 2^{\dim D_1}\). Some nonzero \(w\) kills
that coefficient. Keep just this product of fresh generators.
Repeat with disjoint fresh supports. With the chosen bases the
matrices at every stage are scalar extensions from \(D_0\).
All finite affine spaces occur in such stages. Whenever two towers
admit the required diagram
isomorphisms at every finite stage, finite branching gives compatible
ones. At each stage there are finitely many diagram isomorphisms, and
each larger one restricts to a smaller one. Take an infinite branch.
This argument needs no extension assertion for a particular choice
of smaller isomorphism.

In particular the zero and nonzero finite tests both persist.
For continuum many **marked** examples take the nonzero test on
\(D_0=\langle a_1,\ldots,a_d\rangle\) and construct a common infinite
supply of the extra directions just obtained, in pairs \(w_{j,0},w_{j,1}\)
for \(j\ge1\). For a bit sequence \(\epsilon\), mark the first \(d\)
directions as before and send
\[
             a_{d+j}\longmapsto w_{j,\epsilon_j}+\epsilon_j a_1
\]
in additive squareclass notation, keeping \(b,c\) fixed. The fields
are different by disjoint support of the \(w\)'s. In a basis before
the indicated shear each field still has disjoint generators.
The shear only changes auxiliary characters, leaving (1) and the
local labels at the split primes unchanged. At any finite prefix
the scalar is the product of \(1+h\) over the \(d\) original dual
basis elements transported by the marking. This lies in \(I^d\).
On \(\langle a_2,\ldots,a_d,a_{d+j}\rangle\) its quotient is the
full norm times \(\epsilon_j\). Indeed the first dual element restricts
to the last dual generator or to the identity, and the others give
the first \(d-1\) generators. Thus (7) reads every bit in dimension
\(d+2\), while (2) gives common diagrams through \(d+1\).
Include also the tower constructed from the zero test, using fresh
split primes. Its rank on the original \(D_0+\langle b,c\rangle\)
is zero, whereas every sequence gives rank two there.

### The infinite actions

The [finite-to-infinite comparison](HECKE_INFINITE_SHA.md#completions-and-global-classes)
uses only finite local squareclass groups, finite descent of cocycles
and the point condition here. Thus \(M=X_W\) is the union of the
finite prefix groups. For finite \(U\le D\) put \(H_U=\{s\in D^\vee:s|_U=0\}\).
Then
\[
                M^{H_U}=X_{U+\langle b,c\rangle}.
                                                                     \tag{14}
\]
Indeed in a finite prefix containing \(U,b,c\) the module is a sum
of regular auxiliary modules over \(\mathbb Z/4\) and \(\mathbb F_2\)
by (8). For any auxiliary subgroup the invariants are the norm
image, by summing on cosets. Use (3) and exhaust by prefixes.
This also makes each inclusion between these prefix groups a
split injection of abelian groups. The constant vectors on each
coset split off by evaluating at one representative. Each extra
direction doubles both cyclic multiplicities. This proves the
asserted additive type. Equations (14) and (3) recover all the
tests from the marked action.

For the zero and nonzero tests even an unmarked action identifies
the block subgroup. It is
\[
                   \{g\in G:2(1+g)M=0\}=\langle\sigma,\tau\rangle .
\]
The forward exclusion for any nontrivial auxiliary component follows
by its regular action on the doubles at some finite prefix. In this
subgroup \(\sigma\) is the unique nonidentity element for which
\((1+g)M,(1-g)M\) are different and intersect nontrivially. Indeed
the three pairs are \(Q,Q'\), \(P,P'\) and \(S,S\) on taking unions
in (6). The two graphs \(Q,Q'\) remain
distinct because the inputs and the equation \(x=fy\) restrict
by injective repetition. A class of \(Q\) violating that equation
still violates it in every larger prefix. Their intersection
contains the common kernel of \(f\) on each prefix. Now
\[
                  2M\cap(1+\sigma)M\ \subseteq\ (1-\sigma)M
\]
holds for the zero test and fails for the nonzero test by (7) and
the same persistence. This separates these two actions under any
continuous relabelling. The continuum assertion uses the markings.
\(\square\)

## Comparison and checks

[Morgan–Paterson, Corollary 4.8](https://arxiv.org/pdf/2011.04374)
gives binary quadratic descent over \(\mathbb Q\) with trivial action
under vanishing of the corestriction Selmer group.
[Paterson, Proposition 2.2](https://arxiv.org/pdf/2401.08828#page=5)
bounds binary dimensions over multiquadratic fields. Neither comparison
specifies simultaneous embeddings. The earlier four-face theorem
uses a quadratic auxiliary field and infinitely many split blocks.
Here the group-ring diagonal argument, (8)–(11) and the selection of
auxiliary products allow arbitrary detection degree with two blocks.

Run from the repository root with Python 3.12.3, using PARI/GP 2.15.4
for the base certificate.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_spectrum.py
    python3 research/arithmetic/hecke-slice-profiles/replay/check_sha_restriction_hierarchy.py

The [hierarchy checker](hecke-slice-profiles/replay/check_sha_restriction_hierarchy.py)
uses the [binary and affine helpers](hecke-slice-profiles/replay/check_sha_cube_restrictions.py).
It forms signed norm images by addition in the group of exponent four.
For the two four-dimensional presentations it checks the comparison
and equivariance on all 306 proper affine spaces, including 30
hyperplanes, and all 1,500 cover inclusions between proper spaces.
The top ranks are 0 and 2. Replacing the quadratic term by \(1+h_1\)
gives rank 2 already on \(\langle a_1,b,c\rangle\), where both original
ranks are 0. These are internal checks of the presentations. The
auxiliary fields and split primes are obtained by existence arguments.
