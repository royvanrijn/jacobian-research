# Maximal exponent when every rational twist has zero 2-Selmer group

Let \(E/\mathbb Q\) be any elliptic curve with
\(\operatorname{Gal}(\mathbb Q(E[2])/\mathbb Q)=S_3\) and \(\operatorname{Sel}_2(E/\mathbb Q)=0\).
Put \(V=E[2]\), \(X(B/K)=\Sha(B/K)[2^\infty]\), \(X_F=X(E/F)\) and \(C_m=\mathbb Z/m\).
All explicit examples here use \(E=[1,-1,1,-9,-8]\)
of conductor 431.

**Theorem (A tower with all rational Selmer groups zero).**
There is an infinite totally real multiquadratic extension
\(F_\infty/\mathbb Q\) such that for every finite subfield \(F\)
of degree \(n=2^r\),
\[
 \operatorname{Sel}_2(E^\chi/\mathbb Q)=0
 \quad(\chi\in\operatorname{Gal}(F/\mathbb Q)^\vee),\qquad
 \operatorname{rank} E(F)=0,\qquad \exp X_F=n .
\]
This includes the trivial character. The exponent of the zero group
is one. In the construction, if \(s\) pairs of primes occur in the
characters of \(F\), then \(\log_2|X_F|=ns\).
At the successive stages obtained by adjoining the first \(r\)
square roots there are exactly two cyclic factors of order \(n\)
for \(r\ge1\).

A path already gives this conclusion along the successive stages.
For the stronger quantifier over **every** finite subfield we add
edges. The following path examples also show the limit of graph
reconstruction. In the table take square roots of all the indicated
radicands.

| Radicands | \(X_F\) |
|---|---|
| \(1919569\) | \(C_2^2\) |
| \(1919569,329\) | \(C_4^2\oplus C_2^4\) |
| \(1919569,329,6930809\) | \(C_8^2\oplus C_4^6\oplus C_2^6\) |
| \(1919569,329,7616641\) | \(C_8^2\oplus C_4^4\oplus C_2^{10}\) |

In the last two rows the labelled graphs agree. Even the primary
groups of all corresponding proper subfields agree as abelian
groups. With the extra edge \(b_1a_3\) the same two
answers occur on replacing the last radicands by \(185376137\)
and \(66849281\), respectively. Either replacement gives an explicit
start to the tower with the property at every finite subfield.
In each comparison the difference comes from a square class over
\(\mathbb Q(\sqrt{329})\).

## The local coordinates

For the example at 431 we recall the needed part of the [cubic calculation](HECKE_BRAUER_TOWER.md#the-biquadratic-certificate).
Let \(K=\mathbb Q[y]/(y^3-y-8)\), and let
\(\alpha=(3y^2+7y)/8\) be a root of the completed-square division
cubic \(g=x^3-3x^2/4-17x/2-31/4\). The permutation module on the
roots is \(\mathbb F_2\oplus V\), with norm giving the constant
coordinate. Thus classes in \(H^1(\mathbb Q,V)\) are norm-square
classes in \(K^\times/K^{\times2}\), and likewise over the real
multiquadratic fields here. The residual group is \(S_3\) and its
unique quadratic field is imaginary, of discriminant \(-431\).
Consequently there is no rational two-torsion over any of these
fields, and residual restriction is injective.

Here are the local tests specifically for \(E\). At two use the
three roots of \(y^3-y-8\) in order \(24,13,27\bmod32\).
The Kummer map \(x-\alpha\) at \(x=0,2,6\) gives the odd parts
\((7,5,3),(1,5,5),(5,5,1)\) modulo eight, all valuations even.
Their eight products exhaust the image by the local index formula
\(|E(\mathbb Q_2)/2|=2|E[2](\mathbb Q_2)|\). Thus among norm-square
classes exactly those of even valuations with second odd part
\(1\bmod4\) qualify. At 431 both valuations must be even. In fact
one has a linear and a ramified quadratic factor with distinct
residual roots between factors. For integral \(x\) only one factor
can have positive valuation and the norm forces even parity.
For negative valuation use the monic cubic, and extend by continuity.
Conversely the even-valuation norm-square subgroup is a line,
since the norm from the ramified factor is square on residual units.
The local image has dimension one by local torsion, so equality
holds. The real condition is vacuous. At good odd primes the
condition is unramified. Now \(K\) has class number one and
norm-one unit generator \(u=13-6y\) with readings \((5,7,3)\).
The unit fails the dyadic test, proving the initial zero.

Return to the general curve. The sign field of \(V\) is quadratic
and unramified outside two and the bad places. Take distinct good
odd transposition primes in pairs \((p_i,q_i)\), with \(d_i=p_iq_i\).
Require each \(d_i\) to be square at two, infinity, all the bad
places and every vertex outside its pair. The sign field cannot
occur in this tower since every nonempty product ramifies at a
fresh good place. Thus \(V\) retains full image over every subfield.
In particular residual restriction stays injective.
Write the two local Kummer lines, unramified and ramified respectively,
as \(L_v,M_v\). By [Klagsbrun–Mazur–Rubin, Lemmas 3.7, 5.2, 5.4 and
Proposition 5.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=17)
these are precisely the two isotropic lines of the common quadratic
plane. The ramified line is independent of the unit part of the twist.

Switching just one line gives a unique nonzero class \(c_v\).
Indeed the dimension increases by at most one by localisation and
changes parity by [their Theorem 3.9](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=9).
This is a Selmer structure, without requiring the single prime to
give the desired global twist. Relaxing at all vertices gives these
classes as a basis, since their ramified coordinates are the standard
vectors and the initial structure is zero. In this basis write
\[
           \operatorname{loc}_v(x)=((Mx)_v,x_v)
           \quad\text{in } L_v\oplus M_v .
\]
The matrix \(M\) has zero diagonal by construction and is symmetric
by global reciprocity. Switching at a union \(I\) of pairs gives
the kernel of \(M[I]\), the principal submatrix on those vertices.
Use henceforth graphs in which **every** such matrix is invertible,
including the empty matrix. This proves zero Selmer for every
rational character, hence zero rank and zero primary group there.

To prescribe the graph, set \(m=8\prod_{\ell\mid N_E,\ \ell\ne 2}\ell\)
where \(N_E\) is the conductor. The quadratic sign character factors
through this modulus. Fix a unit class \(u\bmod m\) on which it is
negative. Require each new prime to lie in this class and to be
a square modulo every earlier vertex. The Chinese remainder theorem
permits these conditions and the sign forces a transposition.
A pair product is a local square at the original places, even when
\(u\ne1\bmod8\). It is \(1\bmod4\), so reciprocity makes every
earlier pair product a square at the new vertices as well. At 431
we may take \(u=1\bmod8\) and a nonsquare modulo 431.
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9) permit us to prescribe the evaluations of the independent earlier classes in
\(V/(\sigma-1)V\) at a transposition \(\sigma\), keeping the
abelian and residual actions fixed. Chebotarev in the finite
compositum with their cocycle fields supplies infinitely many
choices. This works also after a finite seed satisfying the stated
product conditions.

## Signed descent and the last doubling

Identify characters with binary selections of the pairs. For a finite
character subspace \(W\) put \(F_W=\mathbb Q(\sqrt{d_I}:I\in W)\),
where \(d_I\) is the corresponding product. Identify selections with
their vertex sets and use symmetric difference for addition. Define
\[
   Q_I=\text{the inverse of }M[I]\text{ padded by zero},\quad
   Q_\varnothing=0,\qquad \Omega(W)=\sum_{I\in W}Q_I .
\]

**Theorem (Inverse matrices for the top layer).**
More generally take an affine space \(v+W\), \(\dim W=r\ge1\),
and \(X=X(E^{d_v}/F_W)\). Let \(s\) count the pairs on which
some element of \(W\) is nonzero. Then
\[
 2^rX=0,\qquad \log_2|X|=2^r s,\qquad
 2^{r-1} X=\operatorname{res}\operatorname{im}
                 \left(\sum_{I\in v+W}Q_I\right).                 \tag{1}
\]
The rightmost equality uses the classes \(c_v\) and residual
restriction into \(H^1(F_W,V)\), identifying \(X[2]\) by Kummer.
In particular the rank of this binary matrix counts exactly the
factors of order \(2^r\).

### The order and the two maps

The rational character decomposition gives rank zero at every node.
Multiplying signed trace by signed restriction and summing over all
characters gives \(2^r\) on \(X\). All targets are zero, so \(X\)
is killed by \(2^r\) and finite by finite descent. The Cassels–Tate
pairings on these finite primary groups are perfect alternating.
At a quadratic step with involution \(g\) write \(X_+,X_-\) for
the two lower groups (the second on the quadratic twist),
\(i_\pm\) for signed restrictions and \(t_\pm\) for signed traces.
They are adjoints, and
\[
        i_\pm t_\pm=1\pm g,\quad t_\pm i_\pm=2,\quad
        2=i_+t_+ + i_-t_- .                                    \tag{2}
\]
Use [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
and [Theorem 4.5 and Example 4.6 on change of field](https://arxiv.org/pdf/2206.13403#page=13).
Each restriction is injective on two-torsion by residual restriction
and the odd Mordell–Weil torsion, hence on the full primary group.
Each trace separately is surjective. Joint surjectivity would be
a much stronger assertion and is not used.

For the length, at each step
\[
     \ell(X)=\ell(X_+)+\ell(X_-)+t,\qquad \ell=\log_2|\cdot|,
                                                                    \tag{3}
\]
where \(t\) counts the graph places ramifying in this quadratic step.
Indeed \(X^g\) contains \(i_+X_+\) with one additional binary
coordinate per such place and \((1-g)X=i_-X_-\). Here is why the
[signed descent argument](HECKE_SHA_EXPONENT.md#the-extra-invariant-classes-and-the-order-in-every-degree)
still works with zero rational groups. The odd finite point group
permits inflation–restriction on primary Weil–Châtelet classes.
At a newly ramified vertex all previous directions split. The base
local curve is good or its ramified twist. Modulo the uniquely
two-divisible formal group the upstairs point group has trivial or
negative action on the finite reduction group. The resulting local
kernel is its two-torsion or its quotient by doubles, each of order
two. At previously ramified vertices the local step splits, as it
does at the original bad and dyadic places. A vertex constantly
twisted but never varying in this step or before it also splits.
At all other places good unramified conditions descend by inertia.

All the local kernel values occur. Lift them to local classes modulo
two and include into \(2^j\)-torsion for large \(j\). By finite
Poitou–Tate duality [equation (3.7)](https://arxiv.org/pdf/2103.08530v3#page=13),
the obstruction modulo the local Kummer images pairs against the
image of the lower \(2^j\)-Selmer group under \(2^{j-1}\), which
vanishes by rank zero and finiteness. This proves (3). A pair first
appearing at step \(k\) contributes \(2\cdot 2^{k-1}\) places
at each of \(2^{r-k}\) nodes, proving the length in (1).

### The quadratic calculation

Take two characters \(I,J\) differing by the chosen quadratic
direction. Write \(A=I\setminus J,\ B=J\setminus I,\ C=I\cap J\).
The group over the quadratic field is killed by two, of binary
dimension \(|A|+|B|\), counting vertices. Its class space in
rational coordinates is
\[
   R=\{x:\operatorname{supp}x\subseteq I\cup J,\ (Mx)_C=0\}.
\]
Indeed at the differing vertices both local coordinates become
allowed after ramified restriction. Over the local extension the
curve is good up to the removed twist, and restriction kills the
quadratic inertia character. At the common vertices the extension
splits. The displayed equations are independent by invertibility
on \(C\). Thus the injective residual restriction from \(R\)
already exhausts the group.

In units of \(1/2\), the actual Cassels–Tate form there is
\[
   B_{IJ}(x,y)=\sum_{a\in A}(Mx)_a y_a+
                   \sum_{b\in B}x_b(My)_b .                       \tag{4}
\]
For the identification let \(P=E^{d_I}\times E^{d_J}\) and
\(Z\) be the restriction of scalars of \(E^{d_I}\) from the
quadratic field. The geometric sum and difference matrix
\(P\to Z\) descends and the transpose \(Z\to P\) is its adjoint
for the product polarisations. Both composites are multiplication
by two. The kernel sequence for \(P\to Z\to P\) is
\[
             0\longrightarrow V\xrightarrow{\Delta}V\oplus V
                          \xrightarrow{+}V\longrightarrow0 .
\]
The quotient local condition is the sum of the two Kummer lines
and the kernel condition their intersection, by the isogeny Kummer
sequence. The identification of the right-hand \(V\) with the
diagonal of \(Z[2]\) sends classes to restriction. Its pairing
against the dual left-hand \(V\) uses the ordinary Weil pairing,
as follows by pairing a lift \((x,0)\) against \((y,y)\).
See [Morgan–Paterson, Lemma 4.17 and Remark 4.18](https://arxiv.org/pdf/2011.04374#page=13).
By [Morgan–Smith, §§6.1–6.3, especially (6.5)](https://arxiv.org/pdf/2103.08530v3#page=42)
the classical pairing on \(Z\) is therefore the local pairing of
the second component of \(x\) against the first of \(y\).
At \(A\) those lines are \(L,M\), at \(B\) they are \(M,L\).
Common lines contribute zero. This proves (4).

The inverse bivector on \(R\), viewed in the ambient coordinates,
is \(Q_I+Q_J\). To check this put \(z=Q_I l+Q_J l\) for a
functional \(l\) on the vertex space. Then \(z\in R\).
In the second sum in (4) replace \(z_b\) by \((Q_Jl)_b\)
and extend the sum to all of \(J\), using \((My)_C=0\).
By symmetry this contributes \((MQ_J l)^t y\). Together the sums
give \(l^t y\) since the two \(MQ_J l\) terms on \(A\) cancel.
This proves the inverse assertion, including non-coordinate
quadratic directions.

### Recursion and Schur complements

Split the affine family into two parallel halves, with inverse
sums \(\Omega_+,\Omega_-\). For \(r\ge2\) the two recursions are
\[
  2^{r-1}x=i_+(2^{r-2}t_+x)+i_-(2^{r-2}t_-x),\qquad
  \Omega=\Omega_++\Omega_- .
\]
The first follows from (2) and the second from partitioning the
characters. To identify their images we need to know how the two
traces are coupled.

For \(x,y\in X\) evaluate \(2^{r-1}\langle x,y\rangle\) by (2).
It is the sum of the two lower forms multiplied by \(2^{r-2}\)
on their respective traces. Repeat down to the quadratic steps.
Each resulting leaf is a pair \(I,J\) of the affine space, used
once. Equivalently fix a line in \(W\) and pair the characters
along it. Let \(R_*\) be the sum of all the resulting \(R\)'s.
Their restrictions land in \(X[2]\), with the same rational
identification for both signs since negation disappears on \(V\).
Write \(l_x(z)=\iota(\langle x,\operatorname{res}z\rangle)\) for the
binary functional on \(R_*\), where \(\iota\) sends zero to zero and \(1/2\bmod1\)
to one. Extend the functional linearly to all vertices.
Adjunction and (4) give
\[
  2^{r-1}\langle x,y\rangle
   =\tfrac12\,l_y^t\left(\sum_{I\in v+W}Q_I\right)l_x
                            \quad\text{in }\mathbb Q_2/\mathbb Z_2 .
\]
Each leaf bivector lives in its own \(R\), so choices of extension
do not matter. Every functional on \(R_*\) occurs by injectivity
of residual restriction and perfectness. Equivalently, for a
**single** functional \(l_x\) the two summands in the first
recursion restrict the vectors \(\Omega_+l_x,\Omega_-l_x\)
respectively. This follows by grouping the leaf pairings by half
and using perfectness against \(y\). It proves (1) without replacing
the image of a sum by a sum of images.

In particular for \(J=I\sqcup D\), with \(D\) one more pair,
the map of its relaxed coordinates into the common space and the
form on them are
\[
 U=\binom{M[I]^{-1}M[I,D]}{1_D},\qquad
 S=M[D]+M[D,I]M[I]^{-1}M[I,D],\qquad
 Q_I+Q_J=US^{-1}U^t
\]
on \(I\cup D\), padded elsewhere. Here \(1_D\) is the identity.
The two signed restrictions at an intermediate step act on the
last layers by including their images in the common residual
space, and the adjoint traces use the corresponding functionals.
Thus the Schur calculation describes the last doubling, even when
the two images overlap. It need not describe the maps on all
two-torsion. \(\square\)

## Paths and the stronger tower

Order the vertices as \(a_1,b_1,\ldots,a_r,b_r\), writing the
same letters for their rational classes. In the path use edges
\(b_i a_i\) and \(b_i a_{i+1}\). In the second graph use all
\(b_i a_j\) with \(i\le j\). In either case every selection of
whole pairs has invertible cross matrix, upper triangular with
diagonal one in row order \(b\), column order \(a\).

For the path the \(a_i,b_j\) entry of \(Q_I\), \(i\le j\),
is one exactly when the whole interval \([i,j]\) is selected.
This follows by inverting the unit bidiagonal matrix on each run.
For the second graph it is one for a selected diagonal position
and otherwise when \(i,j\) are consecutive in the selected list.
Indeed on that list the all-ones upper triangle has inverse
the unit bidiagonal matrix. All other entries follow by symmetry
or vanish. In either graph summing over **all** selections on a
prefix gives
\[
                   \Omega=a_1\wedge b_r .
\]
Here \(a\wedge b\) denotes \(ab^t+ba^t\). An index outside the
interval would cancel its entry. On the full interval exactly one
selection contributes. For example, on four path vertices the two
lower planes can be taken as \((a_1,b_1)\) and
\((a_1,b_1+b_2)\). On six, varying the last two signs gives
\(b_1,b_1+b_2,b_1,b_1+b_2+b_3\) as second vectors.
This explains the surviving endpoint without a disjointness
assumption.

For a nonzero finite subspace \(W\), write \(e_i\in W^*\) for
the coordinate readings. They span \(W^*\). In the second graph
take a shortest interval whose readings span. For dimension one
a nonzero diagonal entry suffices. Otherwise both endpoints are
indispensable, so their images are independent modulo the interior
span, which has codimension two. There is exactly one member of
\(W\) with both endpoint bits one and all interior bits zero.
Its entry in the sum proves \(\Omega(W)\ne0\). This need not
work for a path. Taking only pairs one and three on a six-vertex
path gives zero in (1).

Construct the second graph indefinitely by the successive prime
choice above. The supports are disjoint and every finite subfield
corresponds to a subspace supported on some finite prefix. Applying
(1) proves the tower theorem. There are infinitely many choices at
each step. This argument also allows either numerical path seed
below to be continued as a path, attaining the bound on each
successive prefix. \(\square\)

## Elementary divisors at a quadratic step

**Proposition (Recursion with the common classes retained).**
In (2) put \(Y=X_+\oplus X_-\), \(i=i_++i_-\), \(t=(t_+,t_-)\)
and \(D=\ker i\). The group \(D\) is the diagonal of the common
two-Selmer classes in residual cohomology over the lower field.
For \(j\ge1\) set
\[
 D_j=D\cap 2^{j-1}Y,\qquad
 \beta_j(d,e)=\langle\widetilde d,e\rangle_Y,\quad
          2^{j-1}\widetilde d=d,\qquad d,e\in D_j .
\]
Read values as bits. With \(L_j(X)=\log_2|2^j X|\), one has
\[
 \boxed{L_j(X)=L_{j-1}(Y)-2\dim D_j+\operatorname{rank}\beta_j.} \tag{5}
\]
Together with (3), this gives the multiplicity of \(C_{2^j}\)
as \(L_{j-1}-2L_j+L_{j+1}\).

**Proof.** The two signed images intersect only in two-torsion,
since \(g\) acts on them with opposite signs. Residual restriction
is injective and independent of the sign, proving the description
of \(D\). By adjunction \(tX=D^\perp\). Hence
\(2^j X=i(2^{j-1}D^\perp)\). The latter input has index
\(2^{\dim D_j}\) in \(2^{j-1}Y\), since the annihilator of
\(D^\perp+Y[2^{j-1}]\) is \(D_j\). Its intersection with \(D\)
is the radical of \(\beta_j\). Indeed the ambiguity in a division
is \(Y[2^{j-1}]\), orthogonal to \(D_j\). The lift can be adjusted
to lie in \(D^\perp\) precisely if it lies in
\(D^\perp+Y[2^{j-1}]\). The form is alternating by bilinearity
and alternation on \(Y\). This proves (5). \(\square\)

Thus the extra inputs for the full list are precisely specified
lower-field tests sufficient for the recursion. Compute \(D_j\)
by intersecting the two images of \(2^j\)-Selmer in residual
cohomology, and restrict the sum of the two height-\(j\) lifting
pairings to that intersection. Rank zero and odd torsion justify
these identifications. At degree \(2^r\) one only needs \(j\le r\),
and (1) already handles the last step. This reduces the computation to finitely many tests over lower
fields. The examples below show why extra tests are necessary.

## What changes in degree eight

For the remaining examples return to \(E=[1,-1,1,-9,-8]\) of conductor 431.

**Proposition (The first extra bit).**
Take the three-pair path, optionally with the extra edge \(b_1a_3\).
Put \(\lambda=1\) if that edge is present and zero otherwise.
Let \(K_i=\mathbb Q(\sqrt{d_i})\),
\(K_{12}=K_1K_2\). In \(X_{K_{12}}[2]\) choose \(z\) satisfying
\[
      (1-g_1)z=0,\qquad(1-g_2)z=a_1 ,
\]
where \(g_i\) reverses the \(i\)-th root. At a place above \(b_3\)
read its unramified bit \(\varepsilon\). The choice of \(z\) and
of the place is immaterial. Then
\[
 X_{K_{12}K_3}\simeq C_8^2\oplus C_4^{4+2\varepsilon}
                                  \oplus C_2^{10-4\varepsilon}.   \tag{6}
\]
Both values occur infinitely often even with the first two
radicands and the first prime of the third pair fixed as below.

**Proof.** By (1) the biquadratic group has length eight
and two factors of order four, hence two-rank six. Its simultaneous
invariant two-torsion is exactly the four-dimensional rational
relaxed space on the first four vertices. This follows by
inflation–restriction, with no global invariants on \(V\), and
the local restriction argument used in (4).

On this six-dimensional space \(1-g_1\) maps into
\(\langle a_2,b_2\rangle\) by (2). In fact it maps into
\(\langle b_2\rangle\). At the two vertices of pair one,
the local trace of a Kummer point reduces to twice its reduction
and the formal group is uniquely two-divisible. Thus the trace
class is zero locally. Only \(b_2\) of the two basis vectors
vanishes on pair one. Likewise \(1-g_2\) maps into
\(\langle a_1\rangle\). The joint kernel has dimension four, so
the two maps together are onto the sum of these lines. This proves
existence of \(z\) and uniqueness modulo the four invariants.
All four vanish at \(b_3\), and all conjugates of \(z\) differ
by invariants. This proves well-definedness.

At the last quadratic step \(D\) consists of the classes of
\(X_{K_{12}}[2]\) vanishing at every place over pair three.
Indeed the two Kummer conditions there are transverse and agree
everywhere else. Such a class is fixed by \(g_1\), since
\(b_2\) evaluates nontrivially at \(a_3\). The invariant part of
\(D\) has basis \(a_1,b_1+\lambda b_2,a_2\). Modulo it the only possible
additional generator is \(z\) adjusted by \(b_2\). All evaluations
of \(z\) at \(a_3\) agree since \(a_1\) vanishes there. Adding
\(b_2\) if necessary kills them, leaving exactly the bit
\(\varepsilon\) at \(b_3\). Consequently \(\dim D=4-\varepsilon\).

For (5) at \(j=1\) the sum pairing on \(D\) vanishes in
both graphs. To see the cancellation use the intermediate field
\(K'=\mathbb Q(\sqrt{d_1d_2})\). Every element of the invariant
part just listed comes from \(K'\) for **both** lower curves.
In the notation of (4) it belongs to \(R_{\varnothing,12}\) by
support and to \(R_{3,123}\) because it vanishes on pair three.
For any element of \(D\), its two traces to \(K'\) agree in
residual cohomology. Indeed both restrict to the same sum with
its \(g_1g_2\)-conjugate, and restriction is injective. On the
intersection of these two spaces (4) gives the same pairing in
both cases, namely \(\sum_{b\in 12}x_b(My)_b\). Thus by adjunction
the invariant part lies in the radical of the sum pairing on
\(D\). This leaves at most a one-dimensional quotient of \(D\),
and the pairing is alternating. The two lower groups each have
length eight.
Thus \(L_1=16-2(4-\varepsilon)\), while \(L_0=24,\ L_2=2,\ L_3=0\)
by (1). This gives (6).

### An explicit sextic certificate

Use vertices
\[
           (2027,947,\ 7,47,\ p,q),\qquad p=331,\ 883 .
\]
The three products are \(1919569,329,pq\). The
[checker](hecke-slice-profiles/replay/check_paired_paths.py)
checks the splitting requirements and computes the entire graph
matrix as follows. In \(K\) choose a norm \(p\) generator of the
degree-one prime over each vertex \(p\), multiply by \(p\),
and correct by \(u\) if necessary to meet the dyadic test.
This identifies \(c_p\) uniquely. The ramified parity is forced
at the degree-two prime and all other valuation parities are zero.
The only remaining possible unit is excluded by the dyadic condition.
Existence follows from the one-switch argument. At a different
vertex read the nonsquare bit at the degree-two prime, which detects
the unramified line since the norm fixes the linear component.
For the diagonal compare the class after stripping \(p\) with
\(\alpha_{\rm lin}-\alpha\) in the quadratic residue field, as
given by the Kummer class of the local ramified twist's rational
two-torsion point. The unit part of the twist is square in that
residue field.

To compute \(z\) put \(s=\sqrt{329}\), \(L=K(s)\) and take
\[
  w=12+5y-y^2,\qquad v=w+s,\qquad
  Z=u\,v\,N_{L/K_2}(v)\in L^\times .
\]
Its norm to \(K_2\) is a fourth power.
As \(N_{K/\mathbb Q}(w^2-329)=2027\), \(v\) generates one prime
of norm 2027. The support of \(Z\) at odd primes is therefore
confined to 2027. Above one of the two places of \(K_2\) there,
the parities are \((0,1)\), and above the other both are zero.
At the two dyadic places the three residues of \(v\) are
\((7,7,5)\) and \((1,1,7)\) modulo eight. Multiplication by
their product and by \(u\) gives the required second component
\(1\bmod4\) each time. At 431 both valuations are even and
the real condition is empty. The class thus restricts to
\(X_{K_{12}}[2]\), since ramification at 2027 kills the possible
local obstruction. It is fixed by \(g_1\). Its sum with its
\(g_2\)-conjugate is the restriction of the norm to \(K\). The
parities just computed, the dyadic test and the uniqueness argument
identify that norm with \(a_1\).

At the degree-two prime above \(q\), the \(K_2\)-norm factor
is a residual scalar and therefore square. Both choices of
\(s\bmod q\) give the following readings for \(u(w+s)\).

| \(p\) | \(q\) | \(pq\) | Nonsquare bit | \(\dim D\) | \((L_0,L_1,L_2,L_3)\) |
|---:|---:|---:|---:|---:|---|
| 331 | 20939 | 6930809 | 1 | 3 | \((24,10,2,0)\) |
| 331 | 23011 | 7616641 | 0 | 4 | \((24,8,2,0)\) |
| 883 | 209939 | 185376137 | 1 | 3 | \((24,10,2,0)\) |
| 883 | 75707 | 66849281 | 0 | 4 | \((24,8,2,0)\) |

With \(p=331\) the graph is a path. With \(p=883\) it has the
extra edge, so either field in the last two rows can be continued
by the triangular construction, keeping maximal exponent over
**every** finite subfield. Within each pair of examples even
\(\dim\ker(i_++i_-)\) differs at the last step. Thus the rational
Schur complements cannot specify the two full signed restriction
maps up to a common change of coordinates.

For infinitude one may keep the Frobenius class of any listed last
prime in a fixed finite normal extension. Include the cyclotomic
labels modulo eight, 431 and the first five vertices, the division
field, the normal closures for the square roots of the first five
cubic representatives and that for \(\sqrt Z\) over \(L\).
All are unramified at the indicated last prime. The splitting types
and quadratic residue readings at the degree-two places are read
from Frobenius squared, independent of the choice of place for
the displayed bits. Reciprocity supplies the reverse entries.
Chebotarev gives infinitely many distinct last primes for each
answer. \(\square\)

Identifying the three characters by their pairs identifies all
subspaces. In dimensions one and two, (1) determines the full
elementary divisors from the length and top rank. This proves
agreement at all corresponding proper subfields for each of the two
comparisons.
No assertion of compatible isomorphisms of all the proper maps
is required here.

## Comparison and checks

[Paterson, Proposition 2.2](https://arxiv.org/pdf/2401.08828#page=5)
bounds the two-Selmer dimension by fixed-space and corestriction
data. [González-Avilés, Theorem 4.4](https://arxiv.org/pdf/math/9804163#page=8)
counts invariant classes under his finiteness and cohomological
hypotheses. The additional information used here is the signed sum
of **inverse** forms, with the local quadratic form evaluated
before combining the characters. Unlike the
[exponent calculation with nonzero rational planes](HECKE_SHA_EXPONENT.md),
every individual rational trace target vanishes. No analytic rank
or leading-coefficient formula enters.

Run from the root with Python 3 and PARI/GP (tested with GP 2.15.4).

    python3 research/arithmetic/hecke-slice-profiles/replay/check_paired_paths.py

The checker certifies the cubic class number and unit, local
calculations, the four sextic readings, and finite matrix identities for
both graphs on up to six pairs, including non-coordinate subspaces.
It checks (4) on all these quadratic steps and tests (5) by direct
enumeration for all 2825 subspaces of the two-torsion of
\(C_2^2\oplus C_4^2\oplus C_8^2\) with the standard symplectic pairings.
The trace, pairing and infinite tower arguments are written proofs.
A closed description of the lower
pairings in (5) for arbitrary stages is still missing.
