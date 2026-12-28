# Two-Selmer ranks detect four-torsion with rational two-torsion

Let \(K\) be a number field and let \(s_B(d)=\dim_{\mathbf F_2}
\operatorname{Sel}_2(B^d/K)\) for \(d\in K^\times/K^{\times2}\).
All twists below are common quadratic twists. The key distinction is
between conjugating one matrix at a time and using one change of basis
for every Frobenius. A directed edge between two odd colours and a
third vertex of even colour detect this distinction.

**Theorem (Reducible four-torsion test).**

Suppose \(E[2]\simeq A[2]=V\) and \(V^{G_K}\ne0\). If the four-torsion
modules are nonisomorphic, then for every \(m\ge1\) there are infinitely
many \(d\), square on any prescribed finite set, with
\[
                        |s_E(d)-s_A(d)|\ge m-O(1).
\]
The bound is independent of \(m\). No relation between the two
\(j\)-invariants is required.

**Corollary (Mazur–Rubin at four).**

For arbitrary elliptic curves over a number field the following are
equivalent.

1. The absolute differences of the two-Selmer dimensions are bounded.
2. The curves are two-Selmer near-companions.
3. \(E[4]\simeq A[4]\) as \(G_K\)-modules.

Moreover, near-companionship at any even \(n\) implies (3). In
particular [Mazur–Rubin's Conjecture 7.14](https://arxiv.org/pdf/1203.0620#page=17)
holds at \(n=4\) without an image restriction.

*Deduction.* The first two conditions are equivalent by linear algebra
(project the larger vector space onto the smaller) and the order bound
in [Mazur–Rubin, Definition 7.11 and Theorem 7.12](https://arxiv.org/pdf/1203.0620#page=16).
Their theorem gives (3) implies (2). For necessity, [Yu, Theorem 2](https://arxiv.org/pdf/1610.01195#page=2)
first identifies the two-torsion. Use the theorem above for reducible
\(V\), and the [full-image](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md)
and [cyclic cubic](HECKE_CYCLIC_CUBIC_SELMER.md) theorems at height one
otherwise.

For the last assertion, a map between finite abelian groups with kernel and cokernel
of size at most \(C\) induces a map on subgroups
killed by two with kernel of size at most \(C\) and cokernel of size
at most \(C^2\). Factor through the image and use the connecting map
to the kernel modulo two. For \(B=E^d,A^d\), the map
\[
 \operatorname{Sel}_2(B/K)\longrightarrow \operatorname{Sel}_n(B/K)[2]
\]
has kernel and cokernel of size at most four. Indeed the Kummer sequences
have left terms \(B(K)/2\) and \(B(K)/n\) with map multiplication by
\(n/2\), and right terms \(\Sha(B/K)[2]\hookrightarrow\Sha(B/K)[n]\).
On the free summand the left map identifies the source with the subgroup
killed by two, and the torsion contributes at most four elements on each
side after taking two-torsion. Any element killed by two in the target
Selmer group can first be matched in \(\Sha[2]\), leaving only a
two-torsion element of \(B(K)/n\). This proves the bounds and hence (1).
No finiteness of \(\Sha\) is used. \(\square\)

## Realising the reciprocal arrays

We prove the theorem. Let \(M=K(V)\), so \([M:K]=1\) or \(2\). Put
\(G=G_M\) and, for \(g\in G\), write
\[
 B_E(g)=(\rho_{E,4}(g)-I)/2\bmod 2,\qquad
 B_A(g)=(\rho_{A,4}(g)-I)/2\bmod 2 .
\]
These are additive and equivariant for conjugation. Both traces are
\(t(g)\), the bit of the character of \(-1\), by the cyclotomic
determinant. We call a colour even or odd according as \(t=0\) or \(1\).
Over \(\mathbb Q\) this means primes \(1\) or \(3\bmod 4\), respectively.
All matrix calculations henceforth are binary unless a modulus is given.

Use any finite ordered list \(g_i\in G\), with repetitions allowed.
We can realise the readings at distinct good odd primes split in \(M\),
with chosen places above them. Put \(t_i=t(g_i)\), \(T=\operatorname{diag}(t_i)\).
We may use **any** matrix of scalar coefficients \(L=(L_{ij})\) satisfying
\[
                         L+L^{\mathsf t}=T+tt^{\mathsf t}.          \tag{1}
\]
Here \(t\) is the column of bits. In particular every diagonal bit is free.
The following operators have nullities \(s_E(d),s_A(d)\) up to bounded
errors uniform in the list and the matrices.

* For \(M=K\) they are
  \[
               L\otimes I+\operatorname{diag}_i B_B(g_i),
                        \qquad B=E,A.                              \tag{2}
  \]
* For \([M:K]=2\) choose a basis \(e_1,e_2\) in which the nonidentity
  action is \(U=I+N\), \(N=e_{12}\) the upper matrix unit. Write
  \[
   B_E=\begin{pmatrix}a&b\\ c&a+t\end{pmatrix},\qquad
   B_A=\begin{pmatrix}a+d&b+z\\ c'&a+d+t\end{pmatrix}.
  \]
  Here \(d\) in a matrix denotes a difference bit, distinct from the
  twist parameter. Write \(C,C',D,Z\) for the corresponding diagonal
  matrices of \(c,c',d,z\). In the order of all first coordinates, then
  all second coordinates, the operators are
  \[
    Q_E=\begin{pmatrix}L&H\\ C&L+T\end{pmatrix},\qquad
    Q_A=\begin{pmatrix}L+D&H+Z\\ C'&L+T+D\end{pmatrix},              \tag{3}
  \]
  where \(H\) is any alternating matrix.

### Proof of realisation

Use the [localisation construction for smaller images](HECKE_FREY_MAZUR_TWISTS.md#smaller-images-for-quadratic-twists).
Take \(S\) fixed, containing the prescribed set, infinity, dyadic and
bad places, enlarged there to detect the old classes (unramified
outside \(S\)). For a new split prime \(p\), take the class \(x_p\)
with inertia \(e_2\), unramified outside \(S,p\), and localisation at
\(S\) in a fixed totally singular complement for \(E\). In detail,
the old image is Lagrangian by [Klagsbrun–Mazur–Rubin, proof of
Theorem 3.9](https://arxiv.org/pdf/1111.2321#page=7).
The enlarged image gains two dimensions and maps onto the old local
space modulo the complement. On the remaining two dimensions inertia
is injective, since zero inertia gives an old class lying in the
complement, necessarily zero. This also proves uniqueness.

The \(S\)-tuple of \(x_p\) is determined by the Frobenius values of the
old classes at \(p\). Indeed its pairings with the old image are
the Weil pairings of \(e_2\) with these values by reciprocity, and
the complement pairs perfectly with the old image. Thus these tuples
can be fixed **before** choosing the mutual entries, by including the
old cocycles in the finite Frobenius data for each \(g_i\).

If \(M=K\), project \(x_p\) to its second scalar character \(u_p\)
and use \(u_pe_1,u_pe_2\) as columns. If \([M:K]=2\), use \(Nx_p,x_p\).
The endomorphism \(N\) commutes with the residual action. Let \(P_{ij}\)
be the two-column Frobenius evaluation at \(p_i\) of the pair at \(p_j\).
In the first case it is scalar, in the second it is \(l_{ij}I+h_{ij}N\).
Write \(l_{ij}\) for the scalar coefficient in either case. For \(i=j\)
use any fixed Frobenius lift. In the quadratic case
\[
                             h_{ii}=b(g_i).                         \tag{4}
\]
Indeed the plane at \(p_i\) coming from **both** inertia choices in the
singular complement construction is totally singular by reciprocity,
and transverse to the unramified plane. By [Klagsbrun–Mazur–Rubin,
Lemma 3.7 and Proposition 5.8](https://arxiv.org/pdf/1111.2321#page=14)
it is one of the two ramified Kummer graphs. Those graphs are
\(B_E(g_i)+\epsilon I\) by evaluating the Kummer cocycle on a half of
the inertia value. Their values at \(e_2\) have the same first coordinate.
This proves (4) for \(x_{p_i}\) without imposing a complement condition
on \(Nx_{p_i}\).

At distinct primes reciprocity between the second columns in the
quadratic case gives \(h_{ij}=h_{ji}\), since both old tuples lie in
the singular complement. In either case reciprocity between the first
and second columns gives
\[
             l_{ij}+l_{ji}=F_{ij}\quad(i\ne j),\qquad F_{ii}=t_i ,
\]
where \(F_{ij}\) pairs the first old tuple at \(i\) with the second
at \(j\) in the sum of local Tate pairings at \(S\). This is symmetric
by self-adjointness of \(N\) in the quadratic case and symmetry of the
Hilbert symbol in the trivial case. For the diagonal, the pairing at
\(p_i\) has cross terms \(l_{ii}+l_{ii}=0\) and inertia self-symbol
\(t_i\), since \((\pi,\pi)=(\pi,-1)\) for a uniformiser \(\pi\).
All other places outside \(S\) contribute zero. This proves the diagonal
identity by reciprocity.

The symmetric zero-diagonal matrix \(F+tt^{\mathsf t}\) has bounded
rank, as \(F\) factors through the fixed local space. Write it as
\(R+R^{\mathsf t}\) with \(R\) of bounded rank by pulling back the
strict upper triangle of a form on its quotient by the radical.
Replacing \(l\) by \(l+R\) now gives (1) at bounded cost in rank.

For \(i>j\) we can prescribe \(l_{ij}\) and, when present, \(h_{ij}\)
arbitrarily. Start at \(g_i\) and multiply by inertia at earlier \(p_j\)'s.
Each inertia element leaves both untwisted four-division actions, all
old cocycles and every other earlier pair unchanged. Its own second
column changes by \(e_2\), or by \(Ue_2\) on conjugating the inertia
element by a lift of the nonidentity of \(\operatorname{Gal}(M/K)\)
in the quadratic case. These two vectors span \(V\). For the trivial
case the single scalar bit suffices. Apply Chebotarev to the finite
quotient recording all these data, choosing the place above the prime
to realise the element. In particular the correction \(R\) can be
allowed for in advance. The reverse entries then follow from reciprocity.

Finally the local ramified condition on inertia is the graph of
\(B_B(g_i)+\epsilon_i I\), with the same free bit for both curves.
Absorb the scalar diagonal terms, including \(a\) in (3), into these
bits and use (4). As in the linked construction, weak approximation
and one extra prime in a specified ray class realise the bits with a
twist square on \(S\). The chosen columns are independent by inertia.
The equations on their span give the actual dimensions up to \(O(1)\).
Imposing the remaining conditions at \(S\) and the extra prime costs
bounded dimension. Conversely, after killing inertia at the extra prime
and subtracting columns matching the listed inertias, only the fixed
old space remains. The extra prime can always be taken fresh.

### How to repeat a block

Use \(m\) copies with entries of \(L\) zero above the block diagonal
and \(t_it_j\) below it between different copies, as required by (1).
Use zero cross entries of \(H\). Call a vector balanced if
\(\sum_i t_i v_i=0\) in \(V\) within its block. Balanced kernel
vectors in separate copies survive independently. On the other hand
the nullity of a block triangular matrix is at most the sum of the
diagonal nullities, by solving successively. Hence a balanced kernel
of dimension \(r\) on one side and total nullity at most \(r-1\) on the
other prove the theorem. This comparison takes place before the
bounded rank and local errors.

## Full rational two-torsion

Suppose no such separation is possible. For even \(g\), using one
vertex and both scalar shifts recovers the conjugacy class of \(B(g)\).
In fact the two nullities distinguish the two scalars, the nonzero
nilpotents and their translates by \(I\). On the even subgroup the two
maps can therefore be aligned by a single conjugation. Modulo scalars
the trace-zero space is a plane whose three nonzero classes have unique
nilpotent representatives. The two induced maps have equal kernels,
so their images are related by an isomorphism which extends to a
permutation of the three classes. Every permutation comes from
conjugation, since the nonzero nilpotents correspond to their three
kernel lines. The scalar corrections agree by the two nullities.

For odd \(g\) we also know the determinant. Take two copies of that
colour with diagonal shifts \(0,1\) and a single lower directed edge.
An irreducible characteristic polynomial makes both diagonal blocks
invertible. For a projection \(P\) the vector \((v,v)\), \(0\ne v\in
\ker P\), is balanced and killed by the operator. This separates the
only two possible determinant values.

If there is no odd element we are done. If every even reading is scalar,
align one odd matrix by conjugacy, which suffices by additivity.
Otherwise, after a common change of basis an even reading equals
\(N=e_{12}\) up to a scalar. Write an odd reading as
\[
                  \begin{pmatrix}a&b\\ c&a+1\end{pmatrix}.
\]
Its determinant is \(bc\), and adding the even reading toggles that
determinant by \(c\). Thus the two \(c\)'s agree. If the even image
modulo scalars has dimension two, use \(e_{21}\) as well to identify
\(b\), then choose the odd representative with \(b=c=0\).
If the dimension is one and \(c=1\), the determinant identifies \(b\)
and conjugation by \(I+N\) toggles \(a\) alone, fixing the even image.
If the dimension is one and \(c=0\), this conjugation toggles \(b\)
alone, so set it to zero separately on both sides.

The only outstanding discrepancy is therefore the following, up to
exchange and the same scalar shifts on both sides. One odd colour has
readings \(P=\operatorname{diag}(0,1)\) and \(P+I\), and one even
colour has reading \(N\) on both sides. Take the block
\[
 \begin{pmatrix}
 P+I&0&I\\
 I&P&I\\
 I&I&N
 \end{pmatrix}.                                                    \tag{5}
\]
The other operator interchanges \(P\) and \(P+I\). This has precisely
one directed edge between the odd vertices and symmetric edges to the
even vertex. On \((x,y,w)\) the equations reduce to
\[
        w=(P+I)x,\qquad x+y=Nw,\qquad PN(P+I)x=0 .
\]
Here \(N(P+I)=0\), so all \(x\) give balanced solutions. On interchange,
\((P+I)NP=N\) has rank one. Thus the nullities are two and one. The
ordered product distinguishes the two markings even though every
single characteristic polynomial agrees.

There is also a block using only odd primes. Take three readings \(P\)
and one \(P+N\), all shifted by \(I\) on the other curve. In (2) take
\[
                       L=\begin{pmatrix}
 1&0&0&1\\1&1&0&0\\1&1&0&0\\0&1&1&0
 \end{pmatrix}.
\]
In coordinate order the equations are \(Lu+e_{44}v=0,\ (L+I)v=0\).
Their solutions are \(u=(a,a,a,a)\), \(v=(0,b,b,0)\), all balanced.
Interchanging \(L,L+I\) gives \(u=(0,b,b,0),\ v=0\).

This proves the full rational case since conjugacy of the binary
readings lifts by any matrix lift to conjugacy modulo four.

## Quadratic two-division field

Use (3). On the even subgroup, first recover \(c\) by taking two
identical vertices with \(L=0\) and \(H\) the swap. If \(c=1\) the
first matrix is invertible, whereas \(c'=0\) makes the second singular
when \(d=0\). To account for the scalar shift, use also the one-vertex
test with \(L=0,H=0\). It forces \(d=0\) if \(c'=0\), since the first
matrix is singular. In the opposite direction \(c=0\) gives one-vertex
nullity two, forcing \(c'=d=z=0\). Thus \(c=c'\) on even elements
and the differences vanish there when \(c=0\). For \(c=c'=1\) the
one-vertex test forces \(d=z\) by the determinant.

Consequently on the even subgroup \(d=z=\eta c\) for a fixed bit
\(\eta\), by additivity. Conjugation of a reading by \(U\) adds
\(cI+(t+c)N\). Conjugate the second curve if needed to align all
even readings. This also leaves the residual marking unchanged as
a representation. For an odd \(g\), the sum of its reading and that
of its conjugate by a lift of \(U\) is \(cI+(1+c)N\), an even reading.
Hence \(c=c'\) everywhere. The remaining \(d,z\) are constant on the
odd coset.

Two blocks finish the comparison. Both use only odd colours and put
ones strictly below the diagonal of \(L\), zeros above.

* If an odd reading with \(c=0\) exists, repeat it four times, with
  diagonal \(0,1,0,1\). Put ones in \(H\) on the pairs \(24,34\) in
  both directions, zeros elsewhere. Then \(Q_E\) kills the balanced
  three-space
  \[
                  u=(a,a,b,b),\qquad v=(0,f,f,0).
  \]
  If \(d=1\), the bottom equations of \(Q_A\) give \(v=(a,a,b,b)\).
  The top ones require \((H+zI)v\) to have equal entries in positions
  \(1,2\) and in positions \(3,4\). The respective differences are
  \(b,a\). Thus \(v=0\) and \(u\) has only two free coordinates.
  This forces \(d=0\).
* If an odd reading with \(c=1\) exists, repeat it twice with diagonal
  \(0,1\) and \(H=0\). The first kernel contains \(u=v=(1,1)\).
  In the second, elimination of \(u\) gives
  \[
                 ((L+dI)(L+(1+d)I)+zI)v=0 .
  \]
  Since \(L^2=L\), this forces \(z=0\) to avoid separation.

If both kinds exist, the readings agree. If only \(c=0\) occurs on
the odd coset then \(c=0\) on the even subgroup too, and \(U\) toggles
just \(z\) on the odd coset. If only \(c=1\) occurs there then \(c=t\),
and \(U\) toggles just \(d\) there. Either adjustment fixes the even
readings. This includes all cases with odd elements.

Once aligned on \(G\), the two mod-four actions differ by a cocycle
with values in \(\operatorname{End}V\) for the quotient of order two,
by dividing their multiplicative difference from identity by two.
The kernel of \(X\mapsto UXU+X\) is the two-dimensional centraliser
of \(U\), and the image is contained in the kernel and has the same
dimension. Thus the cocycle is a coboundary. A final conjugation by
\(I+2X\) aligns the full actions. This completes the proof. \(\square\)

## The minus-one twist and Frengley's test

For \(E/\mathbb Q\) with all three roots rational, write a monic model
with ordered roots \(r_1<r_2<r_3\) and gaps \(u=r_2-r_1,\ v=r_3-r_2\).
Then
\[
 N_1(E,E^{-1})\quad\Longleftrightarrow\quad
 E[4]\simeq E^{-1}[4]\quad\Longleftrightarrow\quad
 uv\in\mathbb Q^{\times2}.                                        \tag{6}
\]
Here \(N_h\) denotes near-companionship at \(2^h\).
In the basis of outer points \(P_1,P_3\), the off-diagonal entries
of \(B_E\) are the bits for \(v(u+v)\) and \(u(u+v)\). Indeed the
tangent through \(P_i\) at a half of \(P_i\) gives
\((x-r_i)^2=(r_i-r_j)(r_i-r_k)\) by the double-root equation.
Two halves have the same abscissa precisely when they differ by zero
or \(P_i\), detecting the coordinate transverse to \(P_i\).
Complex conjugation has both bits zero and trace one. Intertwining it
with its shift by \(I\) forces the binary swap. This swap works for
all \(g\) exactly when those two characters agree, proving (6).
When they differ, their quotient is a nontrivial real quadratic
character, so there is an even reading with unequal off-diagonal bits.
Together with complex conjugation it gives exactly (5), after exchanging
the axes or curves if necessary. Both signs of the unbounded difference
occur by replacing the common twist by its negative.

More generally the matrix condition is [Frengley's Lemma 3.1](https://arxiv.org/pdf/2111.05813#page=6):
an invertible intertwiner commutes on the kernel of the twist character
and anticommutes on its other coset. For non-CM curves over \(\mathbb Q\)
[Proposition 3.7 and Table 3.1](https://arxiv.org/pdf/2111.05813#page=9)
classify these congruences, with the specified index-two intersection
required. At four the nontrivial \(-1\) row for full rational two-torsion
uses \(G_9\) or \(G_{11}\), since \(\Delta_E\) is square. The same
table separates levels four and eight, with \(-1\) or \(-\Delta_E\)
at eight in \(G_{97},G_{63},G_{90},G_{91}\). No nonidentity twist in
this full rational non-CM case occurs at sixteen or above. The root
argument proves (6) directly, including CM. With just one rational
point of order two, a swap \(U\) in the quadratic-field proof can
match the shift by \(tI\) on \(G_M\) exactly if \(c=t\) there.
If \(t=0\) on \(G_M\), the identity already works. Thus \(-1\)
works at height one precisely if \(t|_{G_M}=0\) or \(c=t\) there,
since the only residual changes of basis are \(I,U\). The discriminant
twist always works at that height by [Frengley's Proposition 3.6](https://arxiv.org/pdf/2111.05813#page=7),
so multiplying by that class leaves the test unchanged.

For example, the roots \(0,1,3\) fail (6), and \(0,1,5\) pass. The
latter do **not** give an eight-congruence with the minus-one twist.
Take \(g\) fixing \(i=\sqrt{-1}\) and \(\sqrt5\), acting by exponent
five on the eighth roots of unity. This is possible since the quadratic
subfields of \(\mathbb Q(\mu_8)\) have classes \(-1,2,-2\).
Then \(\rho_{E,4}(g)\) is scalar. If there were an eight-intertwiner,
its reduction would be the swap. Writing \(\rho_{E,8}(g)=aI+4X\)
with \(a\) odd, commutation forces \(X\bmod 2\) to centralise the
swap, so its trace is even. The determinant would be \(1\bmod8\),
contrary to five. Thus the two-Selmer agreement in this example
certifies exactly the first congruence in (6). The [higher separation argument](HECKE_REDUCIBLE_HIGHER_SELMER.md)
then rules out four-Selmer near-companionship for this pair.

## Checks and remaining scope

The [block checker](hecke-slice-profiles/replay/check_reducible_selmer.py)
enumerates vectors on the displayed blocks, tests reciprocity and counts
balanced solutions. It also checks the binary conjugation cases. Run
from the repository root with CPython 3.12.3, standard library only.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_reducible_selmer.py
~~~

The internal run passed all 16 binary colours, both minus-one blocks
and the quadratic-field tests. This is a written argument. The computations are
supplementary. Independent review should check the old local tuples,
the diagonal (4), amplification with the directed edges and the
passage to four-torsion. There is no claim of independent replay,
formal verification, priority or density.
