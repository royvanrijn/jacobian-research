# Triangle quotients and finite separation in Salter’s four-strand targets

The answer to [Salter’s Question 1.1](https://nsalter.science.nd.edu/research/burauapprox.pdf)
is negative for both four-strand maps. The obstruction comes from two
ways to recover a projective three-braid matrix. On braids they agree.
On the exceptional commutator one is trivial and the other is a
product of rotations about different points of a disk. Their centres
are far enough apart to distinguish every word in four generators.
At order ten the comparisons give a quotient of the whole
ambient group. This separates the exceptional words from
braids in finite groups even though braids match them in every
finite Laurent reduction.

Let \(\Lambda=\mathbb Z[t,t^{-1}]\). Write \(M\) for reduced Burau
on \(B_4\), \(A,B,C\) for the consecutive generators or their
matrices, and \(K\) for the kernel of the fold \(B_4\to B_3\) that
identifies \(C\) with \(A\). Put \(N=[K,[K,K]]\). Use the matrices
\(M_*,D_*=M_*L_0^{-1}\) of the
[congruence theorem](FOUR_BRAID_CONGRUENCE.md), given explicitly
below. Write
\[
             D_j=B^{-48j}D_* B^{48j}\qquad(0\le j\le3).
\]

**Theorem 1.** In Salter’s reduced target \(\Gamma'\) and via the
unique lifts in his unreduced target \(\Gamma\), the four \(D_j\)
freely generate a group \(\mathcal F\) of rank four. It embeds in
the quotient by the centre, where its intersection with the
braid image is trivial. In particular that image has infinite index.
For each of \(D_*\) and \(M_*\) separately, the integral powers
represent distinct left cosets and distinct right cosets. Even the
nonnegative powers represent distinct double cosets.

**Theorem 2.** For any finite list of finite-index ideals of
\(\Lambda\) and any \(r\ge1\), there is an injective homomorphism
\(\mathcal F\to M(N)\) agreeing with the inclusion modulo every
listed ideal and modulo \((t-1)^r\). The same braid words work
in both representations. Thus a single free subgroup of braid
matrices matches **all words at once** for the prescribed tests.
The approximating subgroup may depend on the tests.

The key to finite separation is that a braid gives a diagonal
pair. The extra element \(W_0\) gives the identity in one
coordinate and the square of a standard generator in the other.
Conjugating it by braids produces a whole triangle group in
that second coordinate.

Write \(\mathcal G\) for either target, \(\mathcal B\) for its braid
image and \(F_m\) for a free group of rank \(m\). The group conclusions
below also hold after quotienting by the centre. Write
\(t_d=-\exp(2\pi i/d)\), so the order in the subscript refers to
\(-t_d\). For the reduced form \(G\) below put
\[
 \mathcal U_d=\{D\in\mathrm{GL}_3(\mathbb Z[t_d]):
                 D^*G(t_d)D=G(t_d)\},\qquad H_d=M(B_4)(t_d).
\]

**Theorem 3.** At order ten the braid image has index ten in
\(\mathcal U_{10}\) and index five after projectivizing both groups.
It is exactly the inverse image of the permutation subgroup \(S_4\)
under reduction modulo \(1-t_{10}\). In particular
\(\Gamma'(t_{10})=H_{10}\). At orders eight and eighteen the braid
image also has finite index in \(\mathcal U_d\).

**Theorem 4.** Both order-ten comparisons extend to \(\mathcal G\).
Their joint image is exactly
\[
 \mathcal T\times_{S_3}\mathcal T,\qquad
 \mathcal T=\Delta(2,3,10),\qquad
 \ker(\mathcal T\to S_3)=\Delta(5,5,5),
\]
of index six in the direct product. Here \(\Delta(p,q,r)\) denotes
the orientation-preserving triangle group. There is a subgroup of
index \(3750\) containing \(\mathcal F\) with an epimorphism onto
\(\mathcal F\times\mathcal F\) taking \(f\in\mathcal F\) to \((1,f)\)
and the braids in its domain onto the diagonal. In particular
\(\mathcal F\) is a virtual retract and \(\mathcal G\) virtually
surjects onto \(F_2\times F_2\).

**Theorem 5.** For every homomorphism \(\psi:\mathcal F\to E\) to
a finite group, one finite quotient of \(\mathcal G\) separates
**every** \(f\) with \(\psi(f)\ne1\) from **all** braids. In the
profinite completion the closure of \(\mathcal F\) is a copy of
\(\widehat F_4\) meeting the braid closure only at \(1\). In the
completion for finite Laurent congruences its image lies entirely
in the braid closure. The kernel from the first completion to the
second contains a closed copy of \(\widehat F_4\).

**Theorem 6.** A finite-index subgroup of \(\mathcal G\) surjects
onto the direct product of twelve copies of \(F_2\). This uses
strand deletion in addition to the fold. No maximality is asserted.

[Lee, Theorems 1.1 and 1.2](https://arxiv.org/pdf/2412.11853v2#page=3)
obtains counterexamples under generic faithfulness. The
[Main Theorem of Bharathram, Birman and Brendle, v2](https://arxiv.org/html/2607.05283v2#S1)
states that faithfulness, so nonsurjectivity alone also follows by
combining those results. Neither is used in the proofs here.
The only external theorem used in Theorem 1 is Dlugie’s
specialization kernel theorem. Theorem 2 also uses the all-depth
congruence theorem. Theorems 3–6 use the orbifold comparison and
the projective triangle presentation specified below. The
order-ten integral descent and the basic finite separation
argument are independent of that triangle presentation. We make
no priority claim.

## The two conventions and the integral lift

A bar sends \(t\) to \(t^{-1}\), and a star is conjugate transpose.
In [Salter, Definitions 2.1, 2.3 and 2.5](https://nsalter.science.nd.edu/research/burauapprox.pdf),
the generator block is
\(\left(\begin{smallmatrix}1-t&1\\t&0\end{smallmatrix}\right)\).
Write \(u=(1,t,t^2,t^3)^T\), \(v=tu\), \(\mathbf1=(1,1,1,1)^T\),
and let \(J\) have diagonal 1, lower entries \(-t\) and upper
entries \(-t^{-1}\). The target is
\[
 \Gamma=\{X\in\mathrm{GL}_4(\Lambda):
       Xv=v,\ X^*JX=J,\ X(1)\text{ is a permutation matrix}\}.
\]
The reduced target \(\Gamma'\) is its restriction image on
\(v^\perp\). Since \(Ju=-t(1+t)\mathbf1\), this lattice is
\(\ker\mathbf1^T\), and \(\mathbf1^TX=\mathbf1^T\) follows as well.

For [Lee, Definition 2.1 and Question 2.2](https://arxiv.org/pdf/2412.11853v2#page=4)
the block is transposed. Set \(H=\operatorname{diag}(1,t,t^2,t^3)\).
Then \(L=H^{-1}XH\) gives that block on the **same braid word**.
The conditions are
\[
 L\mathbf1=\mathbf1,\quad v^TL=v^T,\quad
 \bar L J L^T=J,\quad L(1)\text{ a permutation matrix}.
\]
Indeed \(H^*=H^{-1}\) and direct multiplication gives
\(J^T H^{-1}JH=(1+t)(1+t^{-1})I_4\). Inverting and transposing
\(L^*(H^{-1}JH)L=H^{-1}JH\) over \(\mathbb Q(t)\) gives exactly
the displayed form identity, reversibly. The conjugation itself
is integral. Transposing every matrix instead would reverse products.

Let \(R\) have columns \(e_j-e_{j+1}\) for \(1\le j\le3\).
These form a basis of \(v^\perp\). In Lee’s convention use
\(tH^{-1}R\), precisely the three columns in the
[unreduced change of basis](FOUR_BRAID_CONGRUENCE.md#passing-to-unreduced-burau)
in \(\ker v^T\). In either basis the three restrictions are
\[
       I-e_jG_{j,\bullet},\qquad
       G=\begin{pmatrix}1+t&-1&0\\-t&1+t&-1\\0&-t&1+t\end{pmatrix},
       \qquad R^*JR=(1+t^{-1})G .
\]
Restriction is injective since \([R,u]\) has determinant
\(h=1+t+t^2+t^3\ne0\). This only splits the space over the
fraction field. To see the integral condition, write
\[
      \eta=(1,1+t,1+t+t^2)^T,\qquad
      R\eta=u-he_4,\qquad G\eta=h e_3 .
\]
For \(D\in\mathrm{GL}_3(\Lambda)\) preserving \(G\), the unique
rational lift fixing \(u\) is
\[
       \widehat D=[R,u]\operatorname{diag}(D,1)[R,u]^{-1}.
\]
It preserves \(J\) by orthogonality. In the unimodular basis
\([R,e_4]\) the last column is determined by
\[
         \widehat D e_4=e_4+R(\eta-D\eta)/h.
\]
Thus integrality is equivalent to \(D\eta\equiv\eta\bmod h\).
The determinant is already a unit. The permutation condition
at 1 still has to be checked.

### The centres

A central element of \(\Gamma'\) commutes with \(A,B,C\), hence
preserves the three \((-t)\)-eigenlines \(\Lambda e_j\). The
adjacent nonzero entries force the three diagonal entries to
coincide. A scalar \(\lambda I_3\) has \(\lambda=\pm t^n\) and
its lift is integral only if \(h\mid 1-\lambda\) by the first
entry of \(\eta\). At \(i\) this forces \(n\) even, at \(-1\)
the sign must then be positive, and at \(i\) again \(4\mid n\).
Conversely \((ABC)^4=t^4 I_3\). Therefore
\[
       Z(\Gamma')=\langle t^4 I_3\rangle,\qquad
       Z(\Gamma)=\langle\widehat{t^4 I_3}\rangle .
\]
Both are contained in the respective braid images. In particular
passing to either central quotient changes none of the coset or
double-coset comparisons. A scalar isometry such as \(tI_3\) need not
belong to the restriction image specified by Definition 2.5.

## A reflection in the target

Use \([g,h]=ghg^{-1}h^{-1}\). The sign change has a short
integral formula. Write
\[
 \begin{gathered}
 c=t+t^{-1},\quad f=(1,1,1)^T,\quad g=(t,t-1,-1)^T,\quad
 p=(1-c)f+(t^{-1}-1)g,\qquad U=I-p p^*G,\\
 x=CA^{-1},\quad T=x^{-1}Bx,\quad W_0=B^{-14}T^{-35}U,\qquad
 L_0=AB^4 CB^{-4},\\
 M_*=W_0L_0W_0^{-1},\qquad D_*=[W_0,L_0]=M_*L_0^{-1}.
 \end{gathered}
\]
In fact \(S=[e_2,f,g]\) satisfies
\(S^*GS=(1+t)\operatorname{diag}(1,1,c)\), and
\((1-c)^2+c(t-1)(t^{-1}-1)=1\). Hence \(p^*Gp=1+t\),
\(U^*GU=G\) and \(\det U=-t\). The form calculation follows
also from \(G^*=t^{-1}G\). Since \(G\eta=h e_3\), we have
\(U\eta-\eta=-h p\bar p_3\). Moreover \(x f=e_2\), so
\(T=I-ff^*G\) and \(p(1)=-f\) gives \(U(1)=T(1)\).
The lifts thus agree at 1 since \(h(1)=4\ne0\). This proves
\(U\in\Gamma'\) and puts \(W_0,M_*,D_j\) in the target without
using approximation.

To identify the matrices and compute their specializations, set
\[
 Y=\operatorname{diag}(-t,1),\quad E=\operatorname{diag}(1,-1),\quad
 Z=\begin{pmatrix}1-c&-c(t-1)\\1-t^{-1}&c-1\end{pmatrix},
 \qquad \Delta=(ACB)^2.
\]
Multiplication gives
\[
 \begin{aligned}
 BS&=S\operatorname{diag}(-t,I_2),&
 TS&=S\operatorname{diag}(1,Y),\\
 \Delta S&=t^2 S\operatorname{diag}(-1,Z),&
 US&=S\operatorname{diag}(1,EZYZE).
 \end{aligned}
\]
In particular \(W_0\) commutes with \(B\), and the earlier
conjugator \(W\) is \((-t)^{14}W_0\). The scalar cancels in
both \(M_*\) and \(D_*\). It matters for target membership.
At \(t=i\) it equals \(-1\), so \(W\) itself fails the lift
condition there.

At 1 we have \(W_0(1)=I\) since \(B(1),T(1)\) are involutions.
At \(-1\) set \(a_0=(1,0,-1)\). Then \(B,T,U\) specialize to
\(I-e_2a_0,\ I-fa_0,\ I-7(5,7,5)^T a_0\), respectively.
All cross products of the subtracted terms vanish. Since
\(14e_2+35f=7(5,7,5)^T\), also \(W_0(-1)=I\). This avoids
inverting the singular \(S(-1)\).

## Two projective comparisons

Fix \(d=10\) or \(18\), \(q=\exp(2\pi i/d)\), \(t_d=-q\).
The folded two-dimensional generators at a variable \(t\) are
\[
 a=\begin{pmatrix}-t&1\\0&1\end{pmatrix},\qquad
 b=\begin{pmatrix}1&0\\t&-t\end{pmatrix}.
\]
On \(\mathcal E=\langle M(B_4), W_0\rangle\) we construct
homomorphisms \(\alpha_d,\beta_d\) to \(\mathrm{PGL}_2(\mathbb C)\)
agreeing on every braid matrix.

* At \(-1\), the projection \((z_1,z_2,z_3)\mapsto(z_1-z_3,z_2)\)
  intertwines \(A,B,C\) with \(a,b,a\). The induced projective
  action of \(\mathcal E\) is in the image of \(B_3\) because
  \(W_0(-1)=I\). Choose any three-braid giving that projective
  matrix and evaluate its projective Burau matrix at \(t_d\).
  This defines \(\alpha_d\). Indeed, modulo the central element
  \((ab)^3\), write \(s=aba,\ z=ab\) with \(s^2=z^3=1\).
  After cyclic reduction, any word left is a single letter or a
  product of \(z^{-1}s=a,\ zs=b^{-1}\), up to cyclic permutation.
  The letters are nonscalar at \(-1\), and a nonempty such product
  of nonnegative elementary unipotents has a positive off-diagonal
  entry. Thus only central powers give the identity projectively,
  and \((ab)^3=t^3I\) for all parameters.
* At \(t_d\), \(\det S=1+t_d\ne0\) and \(Y^{d/2}=-E\). Since
  \(Z^2=I\), the formula for \(US\) gives an **exact** lift
  \[
                 U(t_d)=(T^{d/2}\Delta T\Delta^{-1}T^{-d/2})(t_d).
  \]
  Thus every member of \(\mathcal E\) specializes to a braid
  matrix. Fold any realizing braid, then evaluate projectively
  at \(t_d\) to define \(\beta_d\).

For well-definedness in the second step use
[Dlugie, Theorem 1.3, Lemma 3.2 and §5.1](https://arxiv.org/pdf/2210.06561#page=2).
His reduced generators agree with ours. For \(n=4\) the rows
\((d,j,\ell)=(10,5,5),(18,3,9)\) put the **linear** kernel
in the normal closure of a generator to power \(d\), a
three-strand full twist to power \(j\) and the four-strand full
twist to power \(\ell\). The first folds to the identity since
\(a,b\) have distinct eigenvalues \(1,q\). The twists fold to
scalars by \((ab)^3=t^3 I\) and \((aba)^4=t^6 I\).
For the order-ten case [Remark 5.3](https://arxiv.org/pdf/2210.06561#page=13)
distinguishes the fifth point among five equal curvatures.
The mixed collision has full angle \(2\pi/5\). For order
eighteen the curvatures are \(2\pi(4,4,4,4,2)/9\) and the
mixed angle is \(2\pi/3\). Thus the kernel comparison applies
in both cases. No projective kernel formula is needed.

Both maps kill the centre computed above. With projective
notation at \(t_d\), put \(P=b^{-48}\) and \(L=ab^4ab^{-4}\).
The lift of \(U\) folds projectively to \(b\), since \(T\)
folds to \(b\) and \(\Delta\) to \((a^2b)^2=t^3I\).
Consequently
\[
\begin{array}{c|ccc}
 &W_0&M_*&D_*\\ \hline
 \alpha_d &1& L&1\\
 \beta_d  &P& PLP^{-1}&P Q^{-1}
\end{array}
\qquad Q=LPL^{-1}.
\]
As \(P\ne1\), \(W_0\) already gives a counterexample commuting
with a standard generator. Conjugation by a braid can change
that generator to \(C\).

## The rotations generate a free product

[Funar and Kohno, Definition 3.1 and Proposition 3.4](https://arxiv.org/pdf/0907.0568#page=11)
describe the projective group of the squared three-braid
generators for \(q=\exp(2\pi i/d)\), even \(d\ge8\), by rotations
in a triangle of angles \(2\pi/d\). Here the relevant rotations
are \(P\) and its **conjugate** \(Q\). We check their separation
directly. We do not use a presentation of the full linear image
(see [Dlugie, §5.2](https://arxiv.org/pdf/2210.06561#page=14)
for the correction at multiples of three).

Set \(X=q+q^{-1}\), so
\(3/2<(1+\sqrt5)/2\le X<2\). The upper \(2\times2\) block of
\(G/(1+t)\) is a Hermitian form preserved by \(a,b\).
The \(b\)-eigenvectors \(e_2\) and \((1,t/(1+t))^T\) are
orthogonal with norms squared \(1\) and \(-(X-1)/(2-X)\).
Normalize the latter to norm squared \(-1\). In this basis
positive lines \([1:z]\) give the unit disk, \(b\) acts by
\(z\mapsto q^{-1}z\), and \(P\) has order
\[
             k=d/\gcd(d,48)=5\ \text{or}\ 3
\]
respectively. The centre of \(Q\) is \(L(0)\). In the original
basis \(L_{12}=(t-1)/t^2\), so the squared modulus of the
negative coordinate of \(Le_2\) in the normalized basis is
\[
        m^2=|L_{12}|^2\frac{X-1}{2-X}
            =\frac{(2+X)(X-1)}{2-X}>\frac72 .
\]
The positive coordinate has squared modulus \(1+m^2\).
Rotating the disk we may take \(L(0)=\rho>0\), where
\[
     \rho^2=\frac{m^2}{1+m^2}>\frac79>\frac34,\qquad
     \rho>\cos(\pi/k).
\]

Here is the ping-pong argument. The disk involution
\(I_\rho(z)=(\rho-z)/(1-\rho z)\) exchanges \(0,\rho\).
The closed half of the open disk with \(|z|\ge|I_\rho(z)|\)
satisfies
\[
       2\operatorname{Re}z\ge\rho(1+|z|^2).
\]
Thus it lies in \(|\arg z|<\pi/k\). Every nontrivial power of
\(P\) sends this half into the strict opposite half. Conjugating
by \(I_\rho\) shows the reverse property for \(Q\), since a disk
automorphism fixing zero is a rotation. Start on the bisector
\(|z|=|I_\rho(z)|\), which meets the real interval \((0,\rho)\).
Every nonempty alternating product of nontrivial powers takes
this point off the bisector. Hence \(\langle P,Q\rangle=C_k*C_k\).

For \(0\le j\le k-2\), the images
\[
       \beta_d(D_j)=P^{j+1}Q^{-1}P^{-j}
\]
freely generate. Indeed in a freely reduced word on these letters
and their inverses, two consecutive \(Q\)-powers can merge only
when the intervening \(P\)-exponent vanishes modulo \(k\).
For opposite signs this would require equal indices, an immediate
cancellation. For two positive letters the index must decrease by
one, and for two inverse letters it must increase by one. The index
range disallows wraparound. Each merged run therefore has length
at most \(k-1\) and survives in the free product.

Order ten detects all four generators freely, and order eighteen
independently detects the first two. Since \(\alpha_d(D_j)=1\),
no nonempty reduced word can be a braid matrix even up to the
centre. Distinct elements of \(\mathcal F\) represent different
left and right cosets by taking their differences in the group.

## Powers and double cosets

For \(g\in\mathcal E\) the conjugacy class of
\(\beta_d(g)\alpha_d(g)^{-1}\) is constant on braid double cosets,
since right multiplication cancels and left multiplication
conjugates. The centre has already been absorbed into the braid
image. For \(D_*^n\) the comparison is \([P,L]^n\).
For \(M_*^n\) it is \([P,L^n]\). We show that both distinguish
all \(|n|\), at **either** order.

Use determinant-one lifts for \(L\) by setting \(L'=q^{-1}L\)
in matrix notation. Multiplication in the original basis gives
\[
     \operatorname{tr}L'=-X(X^3+X^2-2X-1)<-2 .
\]
Indeed the bracket increases from \(13/8\) at \(X=3/2\).
Write the two eigenvalues as \(-e^{\pm\tau}\), \(\tau>0\).
In the normalized basis \(L'\in\mathrm{SU}(1,1)\), so its two
off-diagonal entries have modulus \(m\). Diagonalization, or
Cayley–Hamilton, gives the common modulus for \((L')^n\) as
\(m|\sinh(n\tau)|/\sinh\tau\). For \(P=\operatorname{diag}(q^{-48},1)\)
direct multiplication now gives
\[
  \operatorname{tr}[P,(L')^n]
    =2+|1-q^{-48}|^2 m^2\,\frac{\sinh^2(n\tau)}{\sinh^2\tau}.
\]
In particular \([P,L']\) has determinant one and trace greater
than two, so the trace of its \(n\)-th power also increases
strictly with \(|n|\). Squared trace of a determinant-one lift
is invariant under projective conjugacy. Thus the nonnegative
powers give distinct double cosets. No nonzero power of either
matrix belongs to the braid image, giving distinct one-sided
cosets for all integer powers. This finishes Theorem 1.

## Simultaneous approximation with integral Taylor coefficients

We now prove Theorem 2. First we need a single approximant to \(D_*\).
The [finite congruence theorem](FOUR_BRAID_CONGRUENCE.md#a-sufficient-condition-for-congruence-approximation)
uses a witness in \(N\) for \(D_*\) and approximates its residual
by \(N\). Thus every finite list can be matched by one word of
\(N\), including in unreduced Burau by the
[denominator argument](FOUR_BRAID_CONGRUENCE.md#passing-to-unreduced-burau).
Conjugation by \(H\) and restriction in the basis \(R\) preserve
integral congruences. In particular restriction can be computed
by a left inverse of \(R\) over \(\Lambda\).

There is an extra point for Salter’s topology. Put \(s=t-1\).
The ring \(\mathbb Z[s]/s^r\) is infinite, so it cannot
simply be added to the finite list. We show that one may impose
this test too, with its integer coefficients unchanged.

Work in the unreduced convention. Retain the finite tests and
add \((n!,s^r)\) for \(n=2,3,\ldots\) in turn. This gives
matrices from \(N\) matching the finite components and converging
coefficientwise modulo every positive integer to the required
integral jet. The constant matrices are permutations and hence
eventually exact. Divide out by one word with those constant
and finite components. It suffices to realize the residual jet
by an element of the following subgroup \(H_1\). For \(1\le j\le r\)
let \(H_j\) consist of jets of words of \(N\) trivial on all the
finite tests and congruent to \(I\) modulo \(s^j\).

We prove by descending induction that any integral invertible jet
which is a coefficientwise profinite limit of elements of \(H_j\)
belongs to \(H_j\). The case \(H_r=\{I\}\) is immediate. For
\(j<r\) the degree \(j\) coefficient maps \(H_j\) additively
onto a lattice in \(\mathbb Z^{16}\) with kernel \(H_{j+1}\).
In Smith coordinates the lattice is given by zero coordinates
and divisibility by fixed positive integers. These conditions
pass to the limit. The corresponding basis coefficients also
converge profinitely to the integral basis coefficients of the
limit, since division by \(a\) on multiples of \(a\) only needs
precision \(ab\) to recover precision \(b\).

Choose lifts in \(H_j\) of the lattice basis. Remove their powers
in a fixed order using the basis coefficients of each term and
of the limit. This preserves convergence because every lift has
finite order after reduction modulo each positive integer.
The corrected sequence lies in \(H_{j+1}\), so induction realizes
the corrected limit. Restoring the removed factors proves the
claim. In particular there is a braid matrix \(D'\) from \(N\)
matching \(D_*\) in all the prescribed tests including \(s^r\).
We use the same symbol for its restriction.

## Making the approximating matrices free

It remains to arrange injectivity. We will replace \(D'\) by
\(Z_nD'Z_n\), where \(Z_n\) is invisible in all prescribed tests
but has a very simple limiting projective action at one auxiliary
real parameter. This step uses only the matrices.

Let \(y=BxB^{-1}\). In the abstract free group on \(X,Y\)
choose a nonempty reduced word \(w\) in the \(l\)-th lower central
subgroup, \(l=\max(3,r)\), beginning and ending with positive \(X\).
For instance start with \(Y\) and take \(l-1\) successive
commutators with \(X\) on the left. At each step the result still
involves \(Y\). Indeed, writing the preceding word as \(X^a u X^b\)
with \(u\) starting and ending in \(Y^{\pm1}\), its commutator
with \(X\) on the left reduces to \(X^{a+1}uX^{-1}u^{-1}X^{-a}\).
Conjugate by a sufficiently large positive power of \(X\) and
reduce to a word \(v_0\) beginning with \(X\).
Concatenate \(v_0\) with its letter reversal. There is no
cancellation at the join and reversal preserves each lower
central subgroup, being inversion composed with the automorphism
inverting both generators.

Set \(Z_n=w(x^{2n},y^{2n})\). These words lie in \(N\).
Let \(n\) tend to infinity through common multiples of the orders
of the unreduced matrices of \(x,y\) in all the finite tests.
Then \(Z_n\) is trivial in those tests. Both squares are the
identity at \(t=1\) since \(x(1)\) is a product of disjoint
transpositions in unreduced Burau. Commutators add congruence depths, so
\(Z_n\equiv I\bmod s^l\) as well. This works also after restriction.

For a real value \(t<-1\), put \(a=-t>1\) and write \(G_i\)
for row \(i\) of \(G\). The eigenvalues of \(x\) on \(e_3,e_1\)
are \(a,a^{-1}\) and its third eigenvalue is 1. The corresponding
left eigenrows are \(G_3,G_1\), respectively. Hence
\[
 a^{-2n}x^{2n}\longrightarrow e_3G_3/(1+t),\qquad
 a^{-2n}x^{-2n}\longrightarrow e_1G_1/(1+t).
\]
The two limits for \(y\) are the conjugates by \(B\).
Use the following nonvanishing facts to choose the real parameter.

* For \(i,k\in\{1,3\}\) and \(j=\pm1,\pm48,\pm96,\pm144\),
  \(G_i B^j e_k\) is nonzero as a Laurent polynomial. At
  \(-1\) the corresponding two-by-two array is
  \(\left(\begin{smallmatrix}j&-j\\-j&j\end{smallmatrix}\right)\).
* For \(i=1,3\) the polynomials \(G_i(D')^{\pm1}e_i\) take the
  value 2 at 1 since \(D'(1)=D_*(1)=I\).

Avoid the finitely many real zeros. After scaling by \(a^{-2n|w|}\),
\(Z_n\) tends to a **nonzero** multiple of \(e_3G_3\) and its
inverse with the same scaling tends to a nonzero multiple of
\(e_1G_1\). Indeed the rank-one products are nonzero at every
join. Repeated letters of the same generator have the same sign
by reduction, and changes of generator use \(j=\pm1\) above.
The end letters select the indicated column and row. The second
nonvanishing fact now gives the same limiting directions for
\(Z_nD'Z_n\) and its inverse with scaling \(a^{-4n|w|}\).

Consider the four matrices
\[
                 B^{-48j} Z_nD'Z_n B^{48j},\qquad 0\le j\le3.
\]
Their eight signed limits have attracting lines \(B^{-48j}e_i\)
and kernel planes with equations \(G_iB^{48j}=0\), \(i=3,1\)
for the positive and negative signs respectively. The lines
are distinct. Powers of \(B\) preserve the first and third
coordinates, and a nonzero power cannot fix \(e_1\) or \(e_3\)
here since \(B\) has eigenvalues \(1,a\) and fixes neither.
Each plane misses every listed line except the one for the
inverse letter, by the first nonvanishing fact and
\(G_i e_i=1+t\).

Choose disjoint small closed neighbourhoods of the eight lines
in the real projective plane avoiding every plane required by
these incidences. On each allowed neighbourhood the projective
actions converge uniformly to the corresponding attracting point,
since the limiting rank-one matrix has no kernel point there.
For all sufficiently large allowed \(n\), each letter therefore
takes every neighbourhood except that of its inverse into its
own. A nonempty reduced word moves a point chosen in a
neighbourhood different from those of its first letter and the
inverse of its last. This proves projective freeness and hence
freeness of the Laurent matrices, also after the central quotient.

Normality of \(N\) puts all four braid words in \(N\). They
match the four \(D_j\), which gives the required injective map
on the entire free group. This proves Theorem 2. It gives no
density assertion for the whole unitary target.

## Finite index from the other embeddings

We first prove finite index for all three specializations in
Theorem 3. The exact indices at ten will follow separately by
integral reduction. Write \(\mathfrak h_d=G(t_d)/(1+t_d)\)
for the Hermitian form. The basis \(S\) above takes it to
\(\operatorname{diag}(1,1,t_d+t_d^{-1})\). Here is the full list
of embeddings up to complex conjugation, writing
\(\zeta_m=\exp(2\pi i/m)\). The weights are curvatures divided by
\(2\pi\). The last two columns give denominators of the collision
angles as fractions of \(2\pi\).

| \(d\) | \(t_d\) | Other representatives | Weights | Half twist | Mixed full twist \(j\) |
|---|---|---|---|---|---|
| 8 | \(\zeta_8^5\) | \(\zeta_8\) | \((3,3,3,3,4)/8\) | 8 | 8 |
| 10 | \(\zeta_5^3\) | \(\zeta_5\) | \((2,2,2,2,2)/5\) | 10 | 5 |
| 18 | \(\zeta_9^5\) | \(\zeta_9,\zeta_9^2\) | \((4,4,4,4,2)/9\) | 18 | 3 |

In each row the displayed form has signature \((2,1)\) at the
chosen place and is positive definite at every other place in the
table. Hence the other images of an integral isometry are bounded.
If its projective image ranges over a compact set, the original
matrix is bounded too, since the quotient of the complex unitary
group by its compact scalar circle is proper. An element of
\(\mathbb Z[t_d]\) bounded at every embedding has only finitely
many possibilities for a fixed bound. Indeed the Vandermonde
matrix on all conjugates recovers its integral power-basis
coefficients. Thus the projective integral group is discrete and
the integral scalar kernel is finite.

For the other half of the argument, write \(\mu,\nu\) for the
first and last weight. They satisfy \(4\mu+\nu=2\) and
\(\exp(i(\pi-2\pi\mu))=-t_d\). By
[Dlugie, Corollary 1.2 and §§3–4](https://arxiv.org/pdf/2210.06561#page=2)
the projective representation is the monodromy pulled back by
capping the disk. Capping maps onto the mapping classes fixing
the fifth point, with kernel generated by the boundary twist.
The collision fractions are \(1/2-\mu\) and \(1-\mu-\nu\).
At ten the fifth point is distinguished even though all weights
coincide, as in [Remark 5.3](https://arxiv.org/pdf/2210.06561#page=13).
Interchanging it with a moving point is unavailable, so its
collision uses a full turn. Equivalently one can take the
index-five point stabilizer before applying monodromy.

By [Thurston, Theorem 0.2](https://arxiv.org/pdf/math/9801088#page=3)
the completed orbifolds have finite volume. At ten the cover
marking the fifth point inherits finite volume from the orbifold
of five interchangeable points. The maps onto the completed
orbifold groups and the identification with the holonomy groups
are [Dlugie, Lemmas 4.4–4.5](https://arxiv.org/pdf/2210.06561#page=10).
Thus \(PH_d\) is a lattice. To match the form, pull the area form
back to the Burau basis. Each generator preserves it up to a
positive scalar, necessarily one by absolute determinant. Its
ratio with \(\mathfrak h_d\) commutes with the three generators and hence
is scalar by the eigenline argument used for the centre. A small
ball about a point with trivial stabilizer in the larger discrete
projective group has disjoint translates. Its copies in the
lattice quotient, one per coset, have positive volume, so there
are only finitely many. The finite scalar kernel gives the linear
index assertion as well.

We will also use the projective kernel inclusion from this
argument. By the same Lemmas 4.4–4.5 and
[Dlugie, §5.1](https://arxiv.org/pdf/2210.06561#page=13),
it is contained in the normal closure in \(B_4\) of
\[
                   A^d,\qquad (AB)^{3j},\qquad (ABC)^4 .
\]
Indeed the two collision meridians lift to a half twist and
a twist surrounding the other three moving points, and the
last generator accounts for capping. At eight we use only
this inclusion. The linear table in Theorem 1.3 of v2 prints
\(\ell=4\) for \(n=4,d=8\), whereas the scalar \(t_8^4=-1\)
has order two. The projective argument kills the entire boundary
twist and needs no linear exponent.

## The exact integral image at ten

The arithmetic model for five equal weights is classical.
[Koike, Theorem 3.1 and §3](https://arxiv.org/pdf/math/0009200#page=7)
describes the ordered monodromy as a congruence group and the
permutation quotient as \(S_5\), citing Yamazaki and Yoshida.
We give a direct calculation in the Burau lattice. This will
also decide the scalar and the distinguished-point conditions
for the linear image.

In this section put \(t=t_{10}\), \(\mathcal O=\mathbb Z[t]\),
\(\phi=-t-t^{-1}=(1+\sqrt5)/2\) and \(F=G/(1+t)\).
To the three simple roots \(e_1,e_2,e_3\) adjoin a fourth vector
\[
  d_4=-\eta/h,\qquad h=1+t+t^2+t^3=-t^4,\qquad
  D=I-d_4d_4^*G .
\]
Both \(h\) and \(1+t\) are units, with
\((1+t)^{-1}=-t-t^3\). We have \(Fd_4=-e_3/(1+t)\) and
\(d_4^*Fd_4=1\). Thus the four roots have the same tridiagonal
Gram pattern as the original three, and \(D\) is an integral
unitary reflection with eigenvalue \(-t\). It commutes with
\(A,B\) and satisfies \(CDC=DCD\). Indeed on adjacent roots
the two reflections have the displayed two-dimensional Burau
matrices and fix the common orthogonal complement. Moreover
\[
                         D^2=t^2(AB)^3\in H_{10}.
\]
On the span of \(e_1,e_2\) the twist acts by \(t^3\), and on
its orthogonal line \(\mathbb C d_4\) by one. The scalar \(t^2\)
is a power of the full-twist scalar \(t^4\).

### Descent on the negative coordinate

We claim that \(\mathcal U_{10}=\langle A,B,C,D,-I\rangle\).
Set \(w=d_4+e_3/(1+t)\). In the basis \([e_1,e_3,w]\) of
determinant \((1+t)/h\) the form is
\(\operatorname{diag}(1,1,-\phi)\), since
\(|1+t|^{-2}=\phi^2\). The first two coordinates can be rotated
independently by tenth roots using \(A,C\). The braid \((ACB)^2\)
interchanges their lines by conjugating \(A,C\) to each other.

Here is a useful integral bound. If \(u=\sum_{i=0}^4 n_i t^i\)
has modulus at most one at both places, then it is zero or
\(\pm t^i\). With a prime denoting the other embedding,
\[
  2|u|^2+2|u'|^2=\sum_{i<j}(n_i-n_j)^2\le4
\]
by summing over the four nontrivial fifth roots. A nonconstant
integer tuple has at least four unequal pairs, with equality in
this bound only for one entry differing by one from four equal
entries. This proves the claim about \(u\). In particular the
stabilizer of the negative line consists of monomial matrices
on the first two coordinates and a phase on the last, all
nonzero entries tenth roots. Indeed each positive column has
norm one at both places, so only one entry can be nonzero.
The rotations, interchange and scalar tenth roots above
therefore generate this stabilizer.

For \(g\in\mathcal U_{10}\) write \(gw=(x,y,z)\) in this basis.
Then
\[
  R=|z|^2\ge1,\qquad |x|^2+|y|^2=\phi(R-1),\qquad 0<R'\le1 .
\]
The last bound uses definiteness and \(z\ne0\).
Write \(R=a+b\phi\) with \(a,b\in\mathbb Z\), possible by
expanding \(z\bar z\) in the sums \(t^i+t^{-i}\).
If \(R>1\), then \(R-R'=b\sqrt5>0\) and
\(a-b/\phi>0\), so \(R\ge1+\phi=\phi^2\).
Use the interchange to ensure \(|y|\ge |x|\). Thus
\[
                    1/\sqrt2\ \le r=|y/z|\le\sqrt\phi .
\]
The last coordinate after \(D\) is
\(t y+(1+\phi(1+t))z\), with coefficient moduli \(1,\phi\).
First rotate \(y\) so the two summands are within \(\pi/10\)
of opposite directions. The new squared modulus divided by
\(R\) is at most
\[
           \phi^2+r^2-2\phi r\cos(\pi/10)<1 .
\]
Indeed \(c_0^2=\cos^2(\pi/10)=(2+\phi)/4>1/\phi\), so the
quadratic decreases throughout this interval. At the left
endpoint the strict inequality follows from
\(2\phi^2c_0^2-(\phi+1/2)^2=1/4\).
The decreasing values of \(R\) belong to a finite set since
\(R,R'\) are bounded. At \(R=1\) the matrix stabilizes the
negative line. This proves generation.

### Counting the cosets

Let \(s_1,s_2,s_3,s_4=A,B,C,D\) in that order and
\(\mathcal L=\langle s_1,s_2,s_3,s_4\rangle\). There are at most
five right cosets of \(H_{10}\) in \(\mathcal L\), represented by
\(r_i=s_4\cdots s_i\) for \(1\le i\le4\) and \(r_5=1\).
Indeed \(r_i s_k\) equals \(s_k r_i\) for \(k<i-1\),
equals \(r_{i-1}\) for \(k=i-1\), and is \(s_{k-1}r_i\) for
\(k>i\) by the braid relation. For \(k=i\) use
\(r_i s_i=r_{i+1}s_i^2\). The element
\(c_i=r_{i+1}s_i^2 r_{i+1}^{-1}\) belongs to \(H_{10}\), since
\(c_4=D^2\) and \(c_i=s_i^{-1}c_{i+1}s_i\) for \(i<4\).
This suffices since the letters have finite order.

Modulo \(\mathfrak p=(1-t)\) the residue field is \(\mathbb F_5\).
The four roots become the successive differences of the five
coordinate vectors in
\[
 \{v\in\mathbb F_5^5:\textstyle\sum v_i=0\}/
                    \langle(1,1,1,1,1)\rangle .
\]
Indeed the relation has coefficients \(1,2,3,4\) and the form
is half the dot product. The reflections are the adjacent
transpositions. The permutation action is projectively faithful.
If a permutation acts as a scalar, each difference goes to a
multiple of itself up to a constant vector. A coordinate outside
both supports forces that constant to vanish, so every pair
is fixed setwise. Hence the reductions of \(\mathcal L,H_{10}\)
are \(S_5,S_4\), respectively, with \(-I\) outside \(S_5\).
The five cosets are distinct and adjoining \(-I\) doubles the
index. The scalar subgroup consists exactly of the tenth roots
and \(H_{10}\) contains precisely the fifth roots among them.
This gives the two asserted indices and
\[
      H_{10}=\{g\in\mathcal U_{10}:g\bmod\mathfrak p\in S_4\}.
\]
Every Salter restriction reduces to its \(t=1\) permutation
on the difference lattice modulo five. Conversely all braids
belong to Salter’s target. This proves Theorem 3.

## The image in the two triangle groups

At \(t=-1\) the matrix \(G\) is the pullback of
\(\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\)
by \(\pi(z)=(z_1-z_3,z_2)\). Any Salter restriction preserves
the radical and acts on the integral quotient by an element of
\(\mathrm{SL}_2(\mathbb Z)\). The elementary matrices \(a(-1)\)
and \(b(-1)\) generate it by the Euclidean algorithm. Thus the
construction of \(\alpha_{10}\) works on all of \(\mathcal G\).
So does \(\beta_{10}\) by Theorem 3 and the well-defined fold
on \(H_{10}\). Both kill the centre.

For \(d=8,10,18\) use \(\mathcal T_d=\langle a,b\rangle\)
projectively at \(t_d\), and set \(X=a^2,\ Y=b^2,\ k=d/2\)
locally in the group calculations. We use exactly the
**projective squared-generator** presentation of
[Funar and Kohno, Definition 3.1 and Proposition 3.4](https://arxiv.org/pdf/0907.0568#page=13).
Their \(m=1\), \(k=4,5,9\) give rotations through \(2\pi/k\)
at vertices of the triangle with angles \(\pi/k\), and
\[
  \mathcal K_d=\langle X,Y\rangle
     =\langle X,Y\mid X^k=Y^k=(XY)^k=1\rangle .
\]
This is the image of the pure three-braid group. Indeed
\[
        aYa^{-1}=Y^{-1}X^{-1},\qquad
        bXb^{-1}=X^{-1}Y^{-1}
\]
by the braid relation and \((ab)^3=1\). Hence the squares
generate a normal subgroup, and killing them gives at most
\(S_3\). To see the full presentation without any inference
from a linear kernel, take the abstract group
\[
  \langle a,b\mid aba=bab,\ (ab)^3=a^d=1\rangle
       =\langle s,z\mid s^2=z^3=(z^{-1}s)^d=1\rangle
       =\Delta(2,3,d),
\]
where \(s=aba,\ z=ab\), so \(a=z^{-1}s,\ b=sz^{-1}\).
In this abstract group let \(J=\langle a^2,b^2\rangle\).
The conjugation identities above imply normality and
\((a^2b^2)^k=1\), since \(a^2b^2\) is conjugate to \(b^{-2}\).
Thus the abstract triangle presentation for the two squares
maps onto \(J\), which maps onto \(\mathcal K_d\). The composite
is an isomorphism by Funar and Kohno, so \(J\to\mathcal K_d\)
is injective. The quotient by \(J\) is \(S_3\) by the usual
presentation with two transpositions.

If \(g\) maps to the identity matrix projectively, then
\([g,J]\) is contained in \(J\) and maps trivially, so \(g\)
centralizes \(J\). It therefore acts trivially on the
abelianization \((\mathbb Z/k)^2\) of \(J\). But \(a,b\)
act there as the two transpositions of the three distinct
vectors \([X],[Y],-[X]-[Y]\) fixing the first and second,
respectively. This action detects \(S_3\), so the kernel lies
in \(J\) and is trivial. Thus
\(\mathcal T_d=\Delta(2,3,d)\) and the permutation quotient
\(\epsilon_d:\mathcal T_d\to S_3\) has kernel \(\mathcal K_d\),
normally generated by \(b^2\). Pure braids map into the kernel
and their images include both squares.

Now take \(d=10\) and omit the subscript from \(\epsilon\).
On the first coordinate \(\epsilon\alpha_{10}\) is the reduction
of the integral quotient action modulo two. Indeed the two
elementary matrices act as distinct transpositions on the
three nonzero vectors, giving the same identification with
\(S_3\). For any element of the target choose a braid realizing
its order-ten specialization. By reduction modulo \(\mathfrak p\)
and faithfulness of the \(S_4\) action, their permutations at
one coincide. Hence their reduced matrices at \(-1\) agree
modulo two and so do the induced actions via \(\pi\).
Since the comparisons agree on that braid, this proves
\(\epsilon\alpha_{10}=\epsilon\beta_{10}\) everywhere.

Conversely braids supply the entire diagonal and
\[
             (\alpha_{10},\beta_{10})(W_0)=(1,b^{-48})=(1,Y).
\]
Conjugating by the diagonal gives \(1\times\mathcal K_{10}\).
Together these generate the whole fibre product, already on
\(\mathcal E\). This proves the image assertion of Theorem 4.

## A retraction retaining the exceptional generators

Still at ten, rewrite the word \(L\) in \(\mathcal K_{10}\). We get
\[
  L=(aYa^{-1})^2XY^{-2}=Y^{-1}X^{-1}Y^{-3}.
\]
In \(\mathcal K_{10}\) take the index-five kernel of
\(X\mapsto1,\ Y\mapsto0\) in \(\mathbb Z/5\). It has presentation
\[
  \mathcal R=\langle Y_i\ (i\bmod 5)\mid Y_i^5=1,\
              Y_0Y_1Y_2Y_3Y_4=1\rangle,\qquad Y_i=X^iYX^{-i}.
\]
Indeed adjoining \(X\) of order five acting by cyclic shift
gives back exactly the triangle presentation, since
\((XY)^5=Y_1Y_2Y_3Y_4Y_0\). The shift preserves the relation
by cyclic permutation, so this is a semidirect product.

Here \(P=Y_0\) and \(Q=Y_0^{-1}Y_4Y_0\). The free product
\(\mathcal V=\langle P,Q\rangle=\langle Y_0,Y_4\rangle\)
is a retract of \(\mathcal R\). Fix the two end generators
and send \(Y_1,Y_2,Y_3\) respectively to \(Y_0^{-1},1,Y_4^{-1}\).
This respects the product relation and the fifth powers.
The same formulas into the abstract free product on the end
generators prove there are no other relations there.

In \(\mathcal V\) take the index-five kernel of
\(P,Q\mapsto1\) in \(\mathbb Z/5\). Write
\(h_i=P^i Q P^{-i-1}\) for \(i\bmod 5\). It has presentation
\(\langle h_i\mid h_0h_1h_2h_3h_4=1\rangle\), by the same
cyclic shift argument with \(Q=h_0P\). Thus the first four
\(h_i^{-1}\) are a free basis. They are exactly
\(\beta_{10}(D_i)\), so the kernel is \(\beta_{10}(\mathcal F)\).

Let \(\mathcal H\) be its preimage under the retraction
\(\mathcal R\to\mathcal V\). We have
\([\mathcal K_{10}:\mathcal H]=25\) and
\([\mathcal T_{10}:\mathcal H]=150\).
Composing the restricted retraction with the inverse of
\(\beta_{10}|_{\mathcal F}\) gives \(r:\mathcal H\to\mathcal F\).
In particular \(\beta_{10}^{-1}(\mathcal H)\) already retracts
onto \(\mathcal F\) at index \(150\). To retain the braids on
the diagonal take
\[
 \mathcal J=(\alpha_{10},\beta_{10})^{-1}(\mathcal H\times\mathcal H),
 \qquad \Theta=(r\alpha_{10},r\beta_{10}):\mathcal J
                   \longrightarrow\mathcal F\times\mathcal F .
\]
The fibre product calculation gives index \(6\cdot25^2=3750\)
and surjectivity. The full braid diagonal gives
\(\Theta(\mathcal B\cap\mathcal J)=\operatorname{diag}\mathcal F\),
whereas \(\Theta(f)=(1,f)\) on \(\mathcal F\). Killing two
basis elements in each factor gives the requested rank-two
quotients. This finishes Theorem 4.

## Finite group quotients and the two closures

For the basic separation one can use just the two comparisons.
If \(1\ne f\in\mathcal F\), its second matrix is nonscalar by
Theorem 1. Reduce both comparisons modulo a rational prime
preserving a nonzero off-diagonal entry or diagonal difference
of a representative in \(\mathrm{GL}_2(\mathcal O)\).
Such primes exist by the integral power basis. Projective
reduction is well defined since two integral invertible lifts
differ by a scalar unit. In the finite product of matrix groups
modulo scalar units, \(f\) lands off the diagonal and every
braid lands on it.

For example, reduction modulo two suffices simultaneously for
\(D_0,\ldots,D_3\). The field is \(\mathbb F_{16}\) since
\(2\) has order four modulo five. The eigenvalues of \(P\)
remain distinct with ratio of order five, so a projective
centralizer must fix both eigenlines individually. But
\(L_{12}=(t-1)/t^2\ne0\) there, so \(L\) moves the \(e_2\)
line. This detects \([P,L]\) and its three conjugates.
The finite reduction is applied **after folding**. Reducing
the original Laurent entries alone would miss every one of
these exceptions by Theorem 2.

For the uniform assertion in Theorem 5 put
\[
  U_\psi=\ker((\psi\times\psi)\Theta),\qquad
  V_\psi=\bigcap_{g\in\mathcal G} gU_\psi g^{-1}.
\]
The latter is the kernel of the permutation action on the
finitely many cosets of \(U_\psi\). If \(f\in\mathcal F\) and
a braid \(b_0\) agree modulo \(V_\psi\), then \(b_0\) belongs
to \(\mathcal J\). Comparing \((1,\psi(f))\) with the diagonal
forces \(\psi(f)=1\). This handles all braids, including those
outside the subgroup on which \(\Theta\) was defined. The
quotient may depend on \(\psi\). No single finite quotient is
injective on the infinite group \(\mathcal F\).

Write \(\widehat{\mathcal G}\) for the profinite completion.
The preceding construction gives
\(\mathcal F\cap V_\psi\subseteq\ker\psi\) for every finite
quotient of \(\mathcal F\). Thus the induced profinite topology
is full and the map \(\widehat{\mathcal F}\to\widehat{\mathcal G}\)
is injective with image the closure of \(\mathcal F\).
Any nonidentity point of \(\widehat{\mathcal F}\) survives
some \(\psi\). In the finite quotient by \(V_\psi\) its image
is represented by an element of \(\mathcal F\) with the same
nontrivial \(\psi\)-value, so it misses the braid closure.

For the congruence completion use the inverse limit of the
images in all finite Laurent reductions, dividing those images
by the images of the centre when working modulo the centre.
Theorem 2 puts the entire image of \(\widehat{\mathcal F}\)
there in the closure of \(M(N)\), using the corresponding
lifts in the unreduced case. Let \(\mathcal C\) be the kernel
of the natural map from \(\widehat{\mathcal G}\) onto this
completion. For each \(D_j\) choose a point \(n_j\) in the
**profinite** closure of \(M(N)\) with the same congruence image.
This is possible by compactness, since the image of that
closure is closed and contains \(M(N)\) in the inverse limit.

Both comparisons kill \(M(N)\) because its braid fold is
trivial. Thus \(D_j n_j^{-1}\in\mathcal C\cap\overline{\mathcal J}\)
and the extended second coordinate of \(\Theta\) takes it to
\(D_j\). Here \(\overline{\mathcal J}=\widehat{\mathcal J}\)
inside \(\widehat{\mathcal G}\), since any finite-index subgroup
of \(\mathcal J\) has finite-index core in \(\mathcal G\).
Sending the four free generators to \(D_j n_j^{-1}\) extends
to a continuous map from \(\widehat{\mathcal F}\), by taking
the compatible maps into all finite quotients. The second
coordinate is a left inverse, so this gives the claimed closed
copy in the congruence kernel. Its generators are corrected
profinite elements. The original \(D_j\) remain nonidentity
in some Laurent reductions. Indeed a nonzero entry of \(D_j-I\)
survives modulo a suitable prime and \(t^m-1\) for \(m\) larger
than its exponent span. In the central quotient use a diagonal
difference or an off-diagonal entry since \(D_j\) is nonscalar.
This proves Theorem 5.

## More factors from deleting a strand

For Theorem 6 use the three orders \(8,10,18\) together.
The numbers \(k=d/2\) are pairwise coprime. Pass to the
intersection of the preimages of \(M(PB_4)(t_d)\) in
\(\mathcal G\), where \(PB_4\) denotes the pure braids.
This has finite index by Theorem 3 and contains all pure
braid matrices. It also contains \(W_0\). The formula for the
lift of \(U\) works at eight as well since \(Y^{d/2}=-E\)
in the earlier two-dimensional block notation. In \(S_4\),
\(T\) has permutation \((14)\), commuting with the permutation
\((14)(23)\) of \(\Delta\), so the realizing braid for \(W_0\)
is pure. At ten every member of this domain has trivial
permutation at one by reduction modulo \(\mathfrak p\), hence
\(\alpha_{10}\) lands in \(\mathcal K_{10}\).

For each specialization choose a realizing pure braid.
Folding it gives \(\beta_d\) into \(\mathcal K_d\). For eight
and ten we have four more maps into \(\mathcal K_d\), obtained
by deleting any specified strand of that pure braid and taking
the projective three-braid image at \(t_d\).

Here are the descent details. Deletion on pure braids respects
products by tracking the same label. In a conjugated pure twist
the conjugating paths cancel up to conjugation after deletion,
with the label at the twist determined by the first path.
A full twist on a disk of strands remains a full twist on
the surviving strands in that disk, as seen by rotating the
disk. Thus a conjugate of a \(d\)-th power of a half twist
deletes to the identity or to a conjugate of another such power.
A three-strand full twist to power \(j\) deletes either to
a central power or to a two-strand twist to power \(j\).
The latter is killed since \(d\mid 2j\) at eight and ten.
A boundary twist remains central. This proves well-definedness
by the projective kernel inclusion in the finite-index proof.
For the fold the same inclusion works since the two full twists
fold to scalars. All these maps kill the Laurent centre. At
eighteen the divisibility fails, so we use only the fold.

The resulting twelve coordinates comprise five at eight, five
at ten, \(\alpha_{10}\) and \(\beta_{18}\). Their image projects
onto every pair of factors.

* On pure braids each coordinate is onto. For a deletion lift
  the two generating squares on three strands by adjoining a
  stationary strand, moving the labels into place. For a fold
  use \(A^2,B^2\). For two different orders the same generating
  twists can be chosen as conjugates of squares of half twists.
  In the other coordinate their orders divide its \(k\), so
  raising to that \(k\)-th power kills the other coordinate and
  still generates the desired cyclic subgroup. This works in
  each direction.
* For a fold and a deletion at the same order, delete strand
  four. The pure braids \(C^2,BC^2B^{-1}\) disappear but fold
  to \(X,bXb^{-1}=X^{-1}Y^{-1}\), respectively.
  Thus we generate the fold while the deletion is trivial. For
  deletions of strands four and three, use \(B^2,A^{-1}B^2A\).
  They disappear when deleting three and give \(Y,a^{-1}Ya\)
  when deleting four. These generate because
  \(X(a^{-1}Ya)Y=(ab)^3=1\). Conjugating the inputs by a
  four-braid permutes the labels and changes each resulting
  map only by conjugacy in the three-braid image, by tracking
  the deleted strand through the conjugating paths. This
  covers every pair of these types, including \(\alpha_{10}\)
  in place of the fold since they agree on braids.
* For \(\alpha_{10},\beta_{10}\), pure braids supply the
  diagonal of \(\mathcal K_{10}\). Conjugates of \(W_0\)
  by arbitrary braids are in the domain since each specialized
  pure image is normal in its braid image. They supply
  \(1\times\mathcal K_{10}\) as before.

In each case containing one entire factor and projecting
onto the other gives surjectivity to the pair.

For clarity, the step from pairs to a finite-index image uses
the finite abelianizations. Fix one coordinate and prescribe
eleven arbitrary elements there. Lift each with a trivial
entry in a different one of the other eleven coordinates.
Their left-nested commutator is supported on the chosen
coordinate alone. Such commutators generate \(\gamma_{11}\)
of that factor, where \(\gamma_1=\mathcal K_d,\ \gamma_{i+1}=[\gamma_i,\mathcal K_d]\).
Indeed they are closed under simultaneous conjugation and
commutators of products expand into products of conjugates.
Each \(\gamma_{11}\) has finite index. Indeed the commutator
from \(\gamma_i\times\mathcal K_d\) to
\(\gamma_{i+1}/\gamma_{i+2}\) is additive in either entry,
since conjugation of the values disappears in that layer.
It therefore factors through \(\gamma_i/\gamma_{i+1}\) and
the abelianization of \(\mathcal K_d\), and its values
generate the next layer. Starting with the finite
abelianization \((\mathbb Z/k)^2\), induction gives finite
layers through degree ten. The joint image contains the
product of these twelve finite-index subgroups.

Finally the cyclic shift proof in the retraction argument
works for every \(k=4,5,9\). The index-\(k\) kernel has
generators \(Y_0,\ldots,Y_{k-1}\) of order \(k\) with ordered
product one. Map them onto \(C_k*C_k\) by sending them to
\(u,u^{-1},v,v^{-1},1,\ldots,1\) for the two standard
generators \(u,v\). The kernel of \(u,v\mapsto1\) modulo
\(k\) is free of rank \(k-1\) by the second cyclic shift
calculation. Hence each factor virtually surjects onto a
nonabelian free group, as does each of its finite-index
subgroups. Indeed the latter give finite-index images after
intersection, and an index-\(m\) subgroup of \(F_s\) has
rank \(1+m(s-1)\) by collapsing a spanning tree in its
\(m\)-vertex coset covering of the \(s\)-loop graph. Pulling
back the product of the twelve domains and mapping each
free group onto \(F_2\) proves Theorem 6.

## Evidence and scope

With Python 3.12.3 and SymPy 1.14.0, run from the repository root

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_salter.py
~~~

The [checker](verify_four_braid_salter.py) verifies the two block
conventions, form and lift identities, scalar test, reflection
formula, even-order lifts, folded disk and trace calculations,
and the eigenrows and cross terms for the approximants.
It also checks the fourth root vector, integral basis,
descent coefficients and strict endpoint bound modulo
\(\Phi_5\), the two permutation images of sizes 24 and 120,
the folded word for \(L\), the three orders of the relevant
twist tests and the example over \(\mathbb F_{16}\). The
[congruence replay](FOUR_BRAID_CONGRUENCE.md#scope-and-replay)
checks the earlier finite inputs. Both sets of checks passed
internally. The kernel, monodromy and triangle results cited
above are external inputs. The descent, coset count, retractions,
separation, limits and all-word arguments are written proofs.
The internal proof review checked the two scalar indices, the
distinguished point, the order-eight exponent discrepancy, the
cyclic presentations and descent of deletion through the
specialized kernels. No independent replay, formal verification
or external review is claimed.
