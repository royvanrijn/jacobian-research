# Infinite index in Salter’s four-strand targets

The answer to [Salter’s Question 1.1](https://nsalter.science.nd.edu/research/burauapprox.pdf)
is negative for both four-strand maps. The obstruction comes from two
ways to recover a projective three-braid matrix. On braids they agree.
On the exceptional commutator one is trivial and the other is a
product of rotations about different points of a disk. Their centres
are far enough apart to distinguish every word in four generators.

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

[Lee, Theorems 1.1 and 1.2](https://arxiv.org/pdf/2412.11853v2#page=3)
obtains counterexamples under generic faithfulness. The
[Main Theorem of Bharathram, Birman and Brendle, v2](https://arxiv.org/html/2607.05283v2#S1)
states that faithfulness, so nonsurjectivity alone also follows by
combining those results. Neither is used in the proofs here.
The only external theorem used in Theorem 1 is Dlugie’s
specialization kernel theorem. Theorem 2 also uses the all-depth
congruence theorem. We make no priority claim.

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

## Evidence and scope

With Python 3.12.3 and SymPy 1.14.0, run from the repository root

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_salter.py
~~~

The [checker](verify_four_braid_salter.py) verifies the two block
conventions, form and lift identities, scalar test, reflection
formula, even-order lifts, folded disk and trace calculations,
and the eigenrows and cross terms for the approximants. The
[congruence replay](FOUR_BRAID_CONGRUENCE.md#scope-and-replay)
checks the earlier finite inputs. Both sets of checks passed
internally. The kernel theorem is an external input. The group,
limit and all-word arguments are written proofs. No independent
replay, formal verification or external review is claimed.
