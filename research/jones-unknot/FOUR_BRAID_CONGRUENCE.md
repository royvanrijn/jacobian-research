# Finite congruences do not recognize the four-strand Burau image

Let \(\Lambda=\mathbb Z[t,t^{-1}]\). On \(\mathrm{GL}_3(\Lambda)\)
use the topology given by reductions modulo all ideals of finite
index. Write \(M\) for reduced Burau, with generators \(A,B,C\)
given by \(I-e_jG_{j,\bullet}\) for \(j=1,2,3\), where
\[
 G=\begin{pmatrix}1+t&-1&0\\-t&1+t&-1\\0&-t&1+t\end{pmatrix}.
\]
A star denotes transpose with \(t\mapsto t^{-1}\). Put
\(K=\ker(B_4\to B_3)\) for the fold \(C\mapsto A\).
As in the [fold calculation](FOUR_BRAID_UNKNOTTING_ONE.md#lifting-matrix-relations)
we write \(x=CA^{-1},\ y=BxB^{-1}\) for its generators, identifying
words with their matrices when taking images.

**Theorem.** Both \(M(K)\) and \(M(B_4)\) are nonclosed. The same
matrix
\[
 D_*=M_*L_0^{-1}=[W,L_0],\qquad L_0=AB^4CB^{-4},
 \qquad [g,h]=ghg^{-1}h^{-1}
\]
lies in the closure of \(M(K)\) and outside \(M(B_4)\). In particular
\(M_*\) itself is outside \(M(B_4)\) and is congruent to a braid
with fold equal to that of \(L_0\) in every finite quotient. One
braid works for any prescribed finite list, with no bound assumed
on the residue characteristics, nilpotence or ramification.
The conclusion also passes to [unreduced Burau](#passing-to-unreduced-burau).

For clarity, the conjugator from the
[image obstruction](FOUR_BRAID_BURAU_IMAGE.md) is
\[
\begin{gathered}
 c=t+t^{-1},\quad S=[e_2,(1,1,1)^t,(t,t-1,-1)^t],\quad
 \mathcal U(R)=S\operatorname{diag}(1,R)S^{-1},\\
 Y=\operatorname{diag}(-t,1),\quad E=\operatorname{diag}(1,-1),\quad
 Z=\begin{pmatrix}1-c&-c(t-1)\\1-t^{-1}&c-1\end{pmatrix},\\
 F=EZYZE,\qquad W=\mathcal U((-t)^{14}Y^{-35}F),\qquad
 M_*=WL_0W^{-1}.
\end{gathered}
\]
The cited obstruction proves nonmembership already by comparing the
fold at \(-1\) and at \(-\exp(2\pi i/10)\). Right multiplication by
\(L_0^{-1}\) preserves nonmembership. We prove the closure assertion.
The key is to retain the integral vanishing factors at exceptional
roots even when the roots coincide after reduction. At 2 a pair of
pure braid commutators then induces the same linear maps on every
successive pair of Taylor degrees. At the other primes the
necessary starting lattices follow from a single integral bracket
calculation and the fourth-root translations.

[Salter, Theorem A and Corollary B](https://nsalter.science.nd.edu/research/burauapprox.pdf)
give density for \(n\ge5\) in the corresponding unitary targets for
the \((t-1)\)-adic filtration. Those quotients retain integer
coefficients. Here we work at four strands, keep the fold fixed
and allow every finite commutative quotient ring. We do not deduce density
in a whole unitary group.

For [Salter’s four-strand question](FOUR_BRAID_SALTER.md), the
four conjugates \(B^{-48j}D_* B^{48j}\), \(0\le j\le3\), freely
generate and represent distinct braid cosets word by word even
modulo the centre. The approximation here also yields free braid
subgroups matching them on all words for any fixed finite list
and to any prescribed integral Taylor order at \(t=1\).

## A sufficient condition for congruence approximation

Put \(\rho=t^2-t+1,\ V=(t^2-1)\rho\). At \(i^2=-1\) call a
matrix a translation if it fixes the radical of \(G(i)\) pointwise
and induces the identity on the quotient. In a basis with the last
vector spanning the radical this means
\(Q(r)=\left(\begin{smallmatrix}I_2&0\\r&1\end{smallmatrix}\right)\).

We prove the following sufficient condition. Suppose \(D\) is a
determinant-one Laurent matrix with \(D^*GD=G\). Suppose a word
\(w\in K\) gives
\[
             H=Dw^{-1}\equiv I\pmod{V^2},
             \qquad H(i)\ \text{a translation}.                 \tag{1}
\]
Then \(D\in\overline{M(K)}\). In fact \(H\) is approximated by
\(N=[K,[K,K]]\). The [integral witnesses](FOUR_BRAID_FINITE_IMAGES.md#simultaneous-integral-witnesses-at-orders-one-through-three)
and the [fourth-root calculation](FOUR_BRAID_FINITE_IMAGES.md#the-fourth-roots)
give (1) for \(D_*\), with \(w\in N\), and for the entire family
\[
 D_R=\mathcal U(R)L_0\mathcal U(R)^{-1}
                 (B^bL_0B^{-b})^{-1},
\]
where \(R\) is a word in \(Y,F,(-t)I_2\) and \(b\) is the sum of
the respective weights \(1,49,-1\), negated on inverses.
Here the fourth-root assertion holds over \(\mathbb Q(i)\) by the
same block calculation. For \(D_*\), \(b=-35+49-14=0\).

Every finite quotient is a product of finite local rings.
Indeed its radical is nilpotent (the powers stabilize and Nakayama's
lemma applies), so the Chinese remainder theorem applies to high
powers of its maximal ideals. Thus it suffices to approximate
simultaneously modulo finitely many powers of maximal ideals of
\(\Lambda\). In a residue field write \(a\) for the image of \(t\)
and use the order of \(-a\).

The exceptional orders \(1,2,3,4\) come from
\(t+1,t-1,\rho,t^2+1\), respectively. At the first three the
value of \(N\) is trivial since \(u=[x,y]\) is scalar modulo \(V\)
and its conjugates generate \([K,K]\). At order four the quotient
action of \(x,y\) is quaternionic, so \(N\) acts by translations.
These facts are proved in the [finite-image argument](FOUR_BRAID_FINITE_IMAGES.md#one-word-for-all-parameters).
The image of \(N\) on any finite collection of exceptional tests
of residue characteristic \(p\) is consequently a \(p\)-group.
The kernels of successive reductions have additive matrix layers.
This separates different primes by coprimality. Within each prime
we must take care of collisions and of correlations between
different roots.

We work in compact inverse limits, taking the closure of the word
image in the indicated product. For a Laurent polynomial \(f\)
monic with unit constant term up to a Laurent unit, the completion
used at \(p,f\) is the limit modulo \((p^b,f^n)\). This covers
every local test in characteristic \(p\) on whose residue field
\(f\) vanishes. Division by the monic polynomial gives unique
successive coefficients of degree below its degree over
\(\mathbb Z_p\), so multiplication by \(f\) is injective.
A leading additive image of a closed subgroup at fixed depth is
compact and hence closed under \(\mathbb Z_p\)-multiples, by taking
limits of integer multiples. Successive corrections converging
to the target in this closure give actual words on each finite
projection. The basic calculation for positive depths is
\[
 [I+f^j X,I+f^k Y]\equiv I+f^{j+k}(XY-YX)
                         \pmod{f^{j+k+1}}.                     \tag{2}
\]

## The combined neighbourhood of minus one and order three

For odd \(p\) take the invariant parameter
\[
         P=(c+2)(c-1)=f/t^2,\qquad
         f=(t+1)^2\rho=t^4+t^3+t+1 .
\]
This choice keeps the collision at \(p=3\) inside a single
integral calculation. An isometry \(I+P^n X\) of determinant one
at \(n\ge1\) has
\[
              \operatorname{tr} X=0,\qquad X^*G+GX=0\bmod P,    \tag{3}
\]
with both equations read modulo \(P\).

The lattice of (3) has rank at most 16. For this dimension bound
alone extend to characteristic zero. Modulo \(\rho\) the two
geometric roots are exchanged, the form is invertible, and a
traceless matrix at one determines the other, giving eight.
At \(t=-1\) the form is alternating of rank two. In a basis
adapted to its radical, the value has zero upper right block, a
traceless \(2\times2\) block, a free lower row of length two
and last diagonal entry zero. This gives five. In the kernel of
that value, the coefficient of \(t+1\) obeys the opposite sign
in the form equation since inversion negates the parameter to
first order. The upper block is now self-adjoint for an alternating
plane, hence scalar. The row is free and the trace determines the
last entry, giving three more.

Take the 28 words
\[
 l[g^2,[h^2,u]]l^{-1},\qquad g,h\in\{x,y\},\quad
 l\in\{1,A,B,A^2,AB,BA,B^2\}.
\]
They belong to \(N\) by normality, are \(I\bmod P\), and are
\(I\bmod (t-1)^3\) since \(x^2,y^2,u\) are \(I\) at 1.
For the first congruence and the ranks below use the
[exact calculation](verify_four_braid_congruence.py) in
\(\mathbb Z[t]/f^2\). Write \(X_j\) for the corresponding
\((l[g^2,[h^2,u]]l^{-1}-I)/P\bmod f\). The nonzero Smith entries
in the ambient coefficient lattice of rank 36 are as follows.
Superscripts in parentheses give multiplicities.

| Columns | Smith entries |
|---|---|
| \(X_j\) | \(1^{(8)},4^{(2)},16^{(5)},32\) |
| \(X_jX_k-X_kX_j,\ j<k\) | \(1^{(8)},128^{(5)},512^{(2)},1024\) |

For example the coefficient is recovered by multiplying the
difference by \(t^2\) and solving for its preimage under
multiplication by \(f\) on representatives of degree below four.
The check multiplies back before taking brackets. Both rows
project modulo \(\rho\) to eight unit Smith entries.

Thus each row spans the whole lattice of (3) over every odd
\(\mathbb Z_p\). Indeed the span has full possible rank and is
saturated in the ambient module there. No splitting of the
integral lattice at 3 was used. By (2), iterated brackets of
length \(n\) supply this lattice at every depth \(P^n\), keeping
the simultaneous congruence modulo \((t-1)^{3n}\).

## The neighbourhood of one at odd primes

Write \(s=t-1\). In the basis
\[
       \begin{pmatrix}-1&1&1\\0&0&2\\1&1&1\end{pmatrix}
\]
the form at 1 is \(4I\). A leading coefficient at \(s^n\) is
traceless symmetric for odd \(n\), skew-symmetric for even \(n\).
The four words \([g,[h,u]]\), \(g,h\in\{x,y\}\), have first
coefficients spanning the symmetric off-diagonal matrices at
every odd prime. The Smith entries in the three upper positions
are \(8,8,8\). The same words are \(I\bmod P\). Indeed at
\(-1\), \(x,y\) are translations with radical vector
\((1,0,1)^t\), and the derivatives of \([x,u],[y,u]\) there are
\[
 6(1,0,1)^t(0,1,0),\qquad 6(1,0,1)^t(1,1,-1).
\]
These commute with the translations. Modulo \(\rho\), \(u\)
is scalar. The derivatives and Smith entries are checked in
`check_seeds`.

Writing \(S_{ij}=E_{ij}+E_{ji}\), brackets of two such matrices
with one shared index give the elementary skew matrices.
Bracketing these with \(S_{ij}\) gives the diagonal differences
times two for matching pairs and symmetric off-diagonal matrices
for pairs sharing one index. Thus every allowed layer at \(n\ge2\)
is obtained by length \(n\) brackets, trivial modulo \(P^n\).

By (1) the residual starts at \(s^2\) and \(P\). At stage \(n\ge1\)
assume it is trivial modulo \(s^{2n}\) and \(P^n\).
First correct the \(P^n\) coefficient, preserving \(s^{2n}\) since
\(3n\ge2n\). Then correct the \(s^{2n}\) and \(s^{2n+1}\) coefficients,
preserving \(P^{n+1}\) since \(2n\ge n+1\). This proves simultaneous
approximation at the first three orders for odd primes.

## The fourth roots at odd primes

Work with \(c=t+t^{-1}\) and coefficients in
\(\mathcal A=\mathbb Z_p[i]/(i^2+1)\), allowing the split case.
Here \(t^2-ct+1=0\) has a unique lift of \(i\) in
\(\mathcal A[[c]]\) by the unit derivative \(2i\). This gives
the completion at \(t^2+1\), by successive expansion in \(c\)
with residue basis \(1,i\). Inversion fixes \(c\) and conjugates
\(i\). In the varying basis \(S\) the form \(G/(1+t)\) becomes
\(\operatorname{diag}(1,1,c)\).

Fix any finite precision already required at the first three
orders. The values of \(x\) there have orders dividing \(6p^a\)
for some \(a\), since the respective residue orders divide
\(p,2,3\) (at \(-1\) the value is a translation). At \(i\),
\(x^{6p^a}\) induces \(-I_2\) on the quotient and fixes the
radical. The [translation calculation](FOUR_BRAID_FINITE_IMAGES.md#the-fourth-roots)
gives \(Q((-4,4i))\) in \(K''\subset N\). Conjugating by
\(B,T=x^{-1}Bx\) and taking differences spans every row over
\(\mathbb Z_p\) since \(4,1-i\) are units. Taking commutators
with \(x^{6p^a}\) multiplies the rows by \(-2\) while annihilating
the other tests. This gives every translation in the closure
with those tests held fixed.

For \(n\ge1\) a correction at \(c^n\) has leading matrix
\[
        \begin{pmatrix}D&0\\r&-\operatorname{tr}D\end{pmatrix},
             \qquad D^*=-D.
\]
Assume all pure rows are available at depth \(n-1\), interpreting
depth zero as translations. Commute a lift of such a row \(r\)
with a lift of \(Q(v)\). Orthogonality of the last column to
the others forces the respective top right columns to start
with \(-c^n r^*\) and \(-c v^*\). Subtracting the products in
opposite orders, the first possible difference is at \(c^n\),
with upper block \(v^*r-r^*v\) and zero top right. This follows
by block multiplication since the leading lower rows commute
and the other blocks of the first lift differ from the identity
only at depth \(n\). Multiplying by the inverse of the common
value leaves this upper block unchanged. Taking \(v=e_j^t\),
\(r=i e_j^t\) gives the imaginary diagonals times two. Distinct
positions with arbitrary coefficients give every off-diagonal
pair. Conjugating a correction by a translation lift and
subtracting changes just the row by \(v(D+\operatorname{tr}D\,I_2)\).
Use \(D=\operatorname{diag}(i,-i)\) to recover every pure row.
This completes the induction without changing the other tests.

## The collision in characteristic two

The roots \(1,-1,i,-i\) all reduce to 1. We work over
\(\mathbb Z_2[[s]]\), \(s=t-1\), retaining factors at these
roots before reducing anything modulo two. Put
\[
 v_0=1+t,\quad g_0=1+t+t^2,\quad d=v_0(1+t^2)/g_0,\quad
 \lambda=s^2/t,\qquad
 O=[e_1,e_2,(1,v_0,g_0)^t/g_0].
\]
In this basis \(O^*GO=\operatorname{diag}(J,d)\) where \(J\)
is the upper \(2\times2\) block of \(G\). Both \(g_0=\det J\)
and \(\det O=1\) are units. Group the Taylor terms in pairs,
using the invariant parameter \(\lambda\).

Consider the matrix lattice, in the \(O\) basis,
\[
 \mathcal L=\left\{
 v_0\begin{pmatrix}d U J&d Q\\ R J&d z\end{pmatrix}
 \right\},                                                     \tag{4}
\]
where the four variables are arbitrary integral series of the
indicated sizes. It is closed under products. It is also a
two-sided ideal in the algebra of integral block matrices with
upper right column divisible by \(d\), by block multiplication.
The braid matrices and their inverses belong to this algebra.
Indeed \(O^{-1}(I-M(\sigma_j))O\) is the conjugated rank-one
operator with row factor from \(\operatorname{diag}(J,d)\).
Also \(M(\sigma_j)^2-I=s e_jG_{j,\bullet}\) in the original
basis, so after dividing by \(s\) it still belongs to this
algebra in the new basis.

The residual \(H\) of (1) lies in \(I+\lambda\mathcal L\).
In fact \(H-I\) vanishes to order two at each of \(1,-1\).
At both fourth roots all blocks except the lower left vanish
because the last basis vector spans the radical. Thus these
three blocks contain \(s^2 v_0^2(1+t^2)\), and the lower left
contains \(s^2 v_0\). This division is integral. After clearing
Laurent units and powers of \(g_0\), divide by the monic product
over the integers, using the distinct characteristic-zero roots
for the multiplicities. There is no Chinese remainder assumption
at 2.

### Eight coordinates for two Taylor degrees

For \(n\ge1\), write a determinant-one isometry at this level
as \(I+\lambda^n X\), \(X\in\mathcal L\). Its image modulo
\(I+\lambda^{n+1}\mathcal L\) is additive. With the notation
of (4) it satisfies, modulo \(s^2\),
\[
 U+t^{-3}U^*=0,\qquad Q=-t^{-2}R^*,\qquad z=-\operatorname{tr}(UJ).
                                                               \tag{5}
\]
Indeed divide the upper left and upper right block equations
of the form identity by \(\lambda^n v_0d\), using
\(J^*=J/t,\ \bar d=d/t\) and \(\bar v_0=v_0/t\). The quadratic
terms remain integral multiples of \(\lambda^n\) after division.
The determinant gives the last equation by the same cancellation,
since every minor of size at least two of \(X\) contains \(v_0d\).
These cancellations are in the series ring. In particular
\(U_{jj}(1)=0\) follows from \(2U_{jj}(1)=0\) over \(\mathbb Z_2\).
Consequently the following eight entries determine the layer,
where subscripts in square brackets denote coefficients of \(s\).
\[
  U_{11}[1],\ U_{22}[1],\ U_{12}[0],\ U_{12}[1],\
  R_1[0],\ R_2[0],\ R_1[1],\ R_2[1].                            \tag{6}
\]
The remaining upper entry follows by inversion from \(U_{12}\).
In particular these formulas also reconstruct the entire
normalized layer modulo two from the eight reduced coordinates.

### A recurrence from pure braid commutators

For a squared generator \(L\) put
\(\Delta_L X=LXL^{-1}-X\). Then
\(\Delta_L(\mathcal L)\subset s\mathcal L\) by the algebra
property above. On the group the exact identity is
\[
 [L,I+Y]-I=(\Delta_L Y)(I+Y)^{-1}.
\]
Thus two successive commutators, first with \(L\) and then
with another squared generator \(L'\), carry level \(n\) to
\(n+1\). Their linear action on the normalized layer is
\[
     X\longmapsto \lambda^{-1}\Delta_{L'}\Delta_L X
                           \pmod{\lambda\mathcal L}.             \tag{7}
\]
Indeed the error after the first commutator lies in
\(s\lambda^{2n}\mathcal L\), and after the second in
\(s^2\lambda^{2n}\mathcal L\subset\lambda^{n+2}\mathcal L\).
The inverses here are integral by the convergent series for
positive depth. Formula (7) is independent of \(n\).

Here are the two starting ranks. In this table only, use
\(v=[x,u],\ w'=[y,u]\), printed as `v,w`. A capital prefix
means taking the commutator with the square of that generator
on the left. A prefix `x` or `y` takes the commutator with the
letter itself. Read from right to left.

| Level 1 | (6) mod 2 | Level 2 | (6) mod 2 |
|---|---|---|---|
| Av | 10010010 | AABv | 00000010 |
| Aw | 00111000 | ABAw | 00001000 |
| Bv | 00110101 | ACBv | 10010000 |
| Cw | 10011011 | BAAw | 00000001 |
| Ayw | 00000010 | BABv | 00000101 |
| Bxv | 00000001 | BCBv | 01010101 |
| Bxw | 01010000 | CBAv | 00010010 |
| Cxw | 10000010 | CBAw | 00101001 |

To justify the depths integrally, \(v,w'\) are \(I\) at 1 and
at \(-1\), with the derivatives at \(-1\) computed above.
In the \(O\) basis those derivatives have only a lower left row.
At the fourth roots both words are translations. The same
division as for (4) gives \(v,w'\in I+s\mathcal L\).
Taking commutators with \(x,y\) preserves this condition, and each
capital prefix gains a power of \(s\). All words stay in \(N\).
The [checker](verify_four_braid_congruence.py) now reads (6)
using \(\mathbb F_2[s]/s^{10}\). Indeed \(v_0=s,\ v_0d=s^4/g_0\)
in this characteristic. Recover \(U,R\) by right multiplying the
first two columns of the difference by \(J^{-1}\), multiplying
by \(t^n\), then taking the two coefficients starting at \(2n+4\)
in the top block after multiplication by \(g_0\), and at \(2n+1\)
in the lower row. The largest degree needed is nine.

Both binary matrices have determinant one. Each word in the
second column of words is obtained from a level-one word by two
capital prefixes. Hence the images of the maps (7) together
span the eight coordinates modulo two. Starting with the first
rank, the same maps give full rank at every later level.
An odd determinant is a unit in \(\mathbb Z_2\), so the closed
additive images give every integral coordinate vector there.
By (5) matching the coordinates improves the residual by one
whole level. This proves approximation at \((2,t-1)\).

### Separating order three at two

The remaining exceptional point in characteristic two is
\(\rho=0\). Here \(P\) differs from \(\rho\) by a unit. The
projected Smith calculations above supply all eight directions
over \(\mathbb Z_2\) in each \(P\)-layer by (2) and (3), now
read just modulo \(\rho\). To keep a fixed finite test at
\((2,t-1)\) unchanged, choose \(a\) large enough that
\(x^{2^a},y^{2^a}\) are trivial there, possible since their
residue values are involutions. Commute the layer words with
these powers. Modulo two at \(\rho\), the two adjoint actions
commute and have order dividing three since \(xy=t^2yx\)
and \(x^3=y^3=I\). Their joint fixed space on the traceless
matrices is zero. Indeed \(x\) has three distinct eigenvalues
in \(\mathbb F_4\), and \(y\) cycles the eigenlines, so a common
centralizer is scalar and a traceless scalar is zero. The same
holds for the powers. Averaging over the odd order adjoint
group shows that the differences span the whole layer modulo
two. More explicitly, the layer embeds on reduction into these
traceless matrices since (3) is a kernel of integral linear
equations and hence saturated. Averaging projects onto the
fixed space, and each group difference is a sum of translates
of generator differences. The full rank lifts over \(\mathbb Z_2\).
This gives every required correction while preserving the fixed
test. Together with coprimality across primes this finishes the
exceptional orders.

## All higher orders, including mixed characteristic

We prove a general deletion statement. For any determinant-one
Laurent isometry, in a simultaneous finite congruence test for
membership in \(M(K)\) one may discard all local factors with
\(\operatorname{ord}(-a)\ge5\). We need both the variable and
the prime directions. Testing only jets over fields misses the
second direction.

Use the [single-value theorem](FOUR_BRAID_FINITE_IMAGES.md#the-image-at-one-value)
and its notation
\[
 m=\operatorname{ord}(-a)\ge5,\quad k=\mathbb F_p(a),\quad
 \mathbb F_q=\mathbb F_p(a+a^{-1}).
\]
The residue image of \(K\) is \(S_0=\mathrm{SL}_3(k)\) for
\(k=\mathbb F_q\), or \(\mathrm{SU}_3(q)\) for
\(k=\mathbb F_{q^2}\) with \(\bar a=a^{-1}\). The form for the
latter is \(G/(1+t)\) at \(a\). Here \(q\ge4\), and in the split
case \(q-1\ge5\).

Use \(\mathcal O\) unramified over \(\mathbb Z_p\) with residue
field \(k\), and let \(\xi\) be the root of unity of order \(m\)
lifting \(-a\). The complete local coordinates are
\[
             \mathcal O[[z]],\qquad t=-\xi(1+z),\qquad
             \mathfrak m=(p,z).
\]
Indeed lift the minimal polynomial of \(-a\) to a monic polynomial
over \(\mathbb Z_p\) to construct \(\mathcal O\). In the completed
local ring of \(\Lambda\) there is a unique root of this lift
reducing to \(-a\), by successive correction with the invertible
derivative. This embeds the coefficient ring there, with \(\xi\)
likewise obtained from \(X^m-1\). Sending \(z\) to
\(-t/\xi-1\) gives the inverse of the displayed substitution by
uniqueness of the lifts. In the unitary case inversion on \(t\)
acts by the lifted involution on coefficients and
\(\bar z=(1+z)^{-1}-1\). The minus sign in \(t=-\xi(1+z)\)
also matters at \(p=2\).

At positive depth \(n\), a determinant-one correction from the
identity has leading coefficients at \(p^{n-j}z^j\) in
\[
 \mathfrak l_j=
 \begin{cases}
  \mathfrak{sl}_3(k)&\text{split},\\
  \{X\in\mathfrak{sl}_3(k):X^*H_0=(-1)^{j+1}H_0X\}&\text{unitary},
 \end{cases}
 \quad H_0=G(a)/(1+a).
\]
This follows by expansion in
\(\mathfrak m^n/\mathfrak m^{n+1}\) since \(\bar z=-z\bmod z^2\).
We show that the words supply the full direct sum.

### An additive conjugation calculation

Any additive \(S_0\)-stable subgroup of \(\mathfrak l_0\)
containing a nonscalar matrix is the entire space. Here are details
to account for nonprime fields and small characteristics.

In the split case a nonscalar \(X\) has a conjugate with \(X_{31}\ne0\)
by choosing a vector independent of its image and completing a
basis with determinant adjustment. In the unitary case use a Witt
basis with reverse identity form \(J_0\). Again one can arrange
\(X_{31}\ne0\). Indeed the only matrices \(D\) with
\(v^*Dv=0\) on every isotropic vector are multiples of \(J_0\).
The coordinate vectors give \(D_{11}=D_{33}=0\), and
\((s,0,1)^t\) for trace-zero \(s\) gives \(D_{13}=D_{31}\).
Subtract that multiple of \(J_0\). For \((s,r,1)^t\) with
\(s+\bar s=-r\bar r\), varying \(s\) now gives
\(-D_{12}r+D_{21}\bar r=0\) for every \(r\), killing both
entries. The remaining polynomial
\(D_{22}r^{q+1}+D_{23}r^q+D_{32}r\) has degree less than
\(q^2\), so vanishes identically. Apply this to \(D=J_0X\)
and use [transitivity on isotropic lines](FOUR_BRAID_FINITE_IMAGES.md#the-projective-groups-and-their-sylow-subgroups).

Take the difference of \(X\) under conjugation by \(I+bE_{13}\)
with \(b\in\mathbb F_q\) in the split case and \(b+\bar b=0\)
otherwise. Only the diagonal and positions \(12,23,13\) can
occur, with entry \(b(X_{33}-X_{11})-b^2X_{31}\) at \(13\),
nonzero for some \(b\). Average over
\(\operatorname{diag}(h,h^{-2},h)\) with \(h\) in the split
multiplicative group or the norm-one group, respectively.
The weights \(h^{\pm3}\) kill the \(12,23\) entries since the
group order is prime to \(p\) and exceeds three. Another diagonal
conjugation scales \(E_{13}\) by any element of
\(\mathbb F_q^\times\), using
\(\operatorname{diag}(h,\bar h/h,1/\bar h)\) in the unitary case.
Taking differences gives the full root line.

In the split case conjugation gives all elementary positions and
then the diagonal differences. In the unitary case we obtain
all \(\eta vv^*J_0\) for isotropic \(v\) and a fixed nonzero
trace-zero \(\eta\), including their \(\mathbb F_q\)-multiples.
Their \(k\)-span has dimension eight by the vanishing calculation
above and the trace pairing. Their \(\mathbb F_q\)-span therefore
fills \(\mathfrak l_0\), which has dimension eight over
\(\mathbb F_q\) by counting skew-Hermitian entries in an
orthonormal basis and imposing trace zero. This proves the claim.

### The two independent first directions

The [dual-number calculation](FOUR_BRAID_FINITE_IMAGES.md#the-first-derivative)
uses conjugation differences of \(x^m\) to span \(\mathfrak l_1\).
Here \(x^m\) at \(z=0\) is exactly the identity over \(\mathcal O\)
since its eigenvalues before powering are \(1,\xi,\xi^{-1}\)
with unit differences. These corrections thus have zero
\(p\)-component.

For the other direction evaluate at \(z=0\) modulo \(p^2\).
The image of the reduction kernel is an additive stable subspace
over \(\mathbb F_p\) in \(\mathfrak l_0\). Suppose it consists
only of scalars. Lift the subgroup \(I+bE_{13}\) used above
to the image, in any lift of the chosen basis. Each lift is
unique up to a scalar modulo \(p^2\). Normalize its middle
diagonal entry to 1, giving a matrix \(U_b\). These normalized
matrices satisfy \(U_b U_e=U_{b+e}\) exactly since the middle
entry of the product is 1 modulo \(p^2\). In particular
\(U_b^p=I\).

Write \(U_b=I+\tilde b E_{13}+p X_b\) for any lift \(\tilde b\).
For \(p\ge5\), its \(p\)-th power is \(I+p\tilde b E_{13}\),
a contradiction for \(b\ne0\). In the binomial expansion the
last power of \(\tilde b E_{13}+pX_b\) vanishes since terms
with at most one \(pX_b\) contain adjacent matrix units squaring
to zero. For \(p=3\) the last power contributes
\(p b^2(X_b)_{31} E_{13}\), forcing
\((X_b)_{31}=-1/b\) for \(b\ne0\). But that entry is additive
in \(b\) by the product law, whereas additivity of these
reciprocals at \(b,e,b+e\ne0\) forces \((b-e)^2=0\).
There are distinct nonopposite choices since \(q\ge4\).

For \(p=2\), the \(13\) entry of the square forces
\((X_b)_{11}+(X_b)_{33}=1\) for all nonzero \(b\).
Comparing the \(13\) entries of \(U_bU_e\) and \(U_eU_b\)
then gives \(b=e\) for all nonzero parameters, again impossible.
This proves the kernel contains a nonscalar. The preceding
calculation gives every \(p\)-coefficient. Subtracting pure
\(z\)-corrections makes the two directions independent.

### Higher layers and simultaneous images

The brackets of \(\mathfrak l_j,\mathfrak l_k\) span
\(\mathfrak l_{j+k}\) additively. In the unitary case each
space spans \(\mathfrak{sl}_3(k)\) after scalar extension
from \(\mathbb F_q\), as proved above for even parity, and
by multiplication by \(\eta\) for odd parity. This works also
in characteristic two. The bracket span is \(\mathbb F_q\)-linear
and becomes all of \(\mathfrak{sl}_3(k)\) since elementary
off-diagonal matrices and diagonal differences are brackets.
The split proof uses these same brackets directly. Applying (2)
with products of the two monomials in place of powers of \(f\)
now supplies the whole leading space at every depth, one
monomial at a time. This also handles the scalar direction
inside the traceless matrices in characteristic three.

It follows that the image at each finite precision contains
the reduction of every determinant-one Laurent isometry.
Indeed first match its residue, then apply the leading corrections
to the successive differences. The image is perfect. Its
residue group is perfect and each additive layer is spanned
by conjugation differences, by the additive calculation
(applied to a nonzero root vector and a diagonal scaling, and
multiplied by \(\eta\) for odd unitary parity). Thus the layers
die successively in the abelianization, starting with the
deepest. The only possible simple quotient is the projective
residue group, since the higher kernel is a \(p\)-group.

Group the large-order points by Frobenius and inversion.
Matching one representative to the greatest required precision
works throughout its orbit by the coefficient automorphisms
and the invertible form identity. Distinct orbits have full
product image. Indeed the [parameter recovery and product argument](FOUR_BRAID_FINITE_IMAGES.md#recovering-the-parameter-in-a-simultaneous-image)
uses only the simple quotient just identified and the action
of \(A\) there. A first failure of surjectivity would identify
two projective residue maps on all words, hence intertwine
conjugation by \(A\) since \(A\) normalizes \(K\). The action
on a stable Sylow subgroup recovers the orbit, a contradiction.
This proves the product assertion for \(K\), and therefore for
\(N\) on the large orders since that product is perfect.

Finally the entire exceptional image of \(K\) is solvable by
the residue descriptions and the additive congruence layers.
A subdirect product of this image with the perfect product
must be the full product, since a proper one would yield a
nontrivial common quotient. The same applies with \(N\) in
place of \(K\). This proves the deletion statement and combines
the exceptional approximations of \(H\) with the remaining
tests. Multiplying by \(w\) proves the sufficient condition
and the theorem.

## Passing to unreduced Burau

The two nonclosure assertions hold for the unreduced representation
as well. Use the generator block
\(\left(\begin{smallmatrix}1-t&t\\1&0\end{smallmatrix}\right)\).
Write \(b_j=t^{1-j}(t e_j-e_{j+1})\) for \(1\le j\le3\) and
let \(T_4\) have columns \(b_1,b_2,b_3,\mathbf 1\). Direct action
on the columns identifies the unreduced braid matrix with
\[
 \Phi(M)=T_4\operatorname{diag}(M,1)T_4^{-1}.
\]
The determinant of \(T_4\) is \(t^{-3}h\) with
\(h=1+t+t^2+t^3\). Although \(\Phi\) is written over the fraction
field, \(\Phi(D_*)\) is integral. Indeed \(h\Phi(D_*)\) is
Laurent integral and reduces to zero modulo \((p,h)\) for every
prime by matching a braid there before applying the numerator
formula. Its remainder modulo the monic \(h\) therefore vanishes
over \(\mathbb Z\).

Given a nonzero finite quotient of characteristic \(b\), let
\(l\) be the order of the image of \(t\). Approximate \(D_*\)
by a word of \(N\) modulo \((b,h(t^l-1))\), itself a finite
quotient since the polynomial is monic with unit constant term.
The two unreduced matrices then agree modulo \((b,t^l-1)\)
by cancelling \(h\) in the Laurent ring modulo \(b\), where
a monic polynomial is a non-zero-divisor. This implies agreement
in the prescribed quotient. Injectivity of \(\Phi\) over the
fraction field proves nonmembership.

## Scope and replay

The proof gives no single word valid in
all quotients, no classification of the full closure and no
resolution of Jones unknot detection.

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_image.py
.venv/bin/python research/jones-unknot/verify_four_braid_jets.py
.venv/bin/python research/jones-unknot/verify_four_braid_congruence.py
~~~

The first two check the earlier image and integral witness
identities. The third checks the derivatives, integral Smith
entries, projected lattices, the two binary rank tables and the
unreduced change of basis.
The passage to all depths and simultaneous quotients is a
written argument. These are internal checks. No independent
replay, formal verification or external review is claimed.
