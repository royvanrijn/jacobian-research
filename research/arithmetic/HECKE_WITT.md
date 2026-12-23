# What regular Witt determinants remember about a Hecke order

The \(p\)-typical part of each marked determinant suffices to
recover the full determinant system if the tests include powers.
How much precision in those determinants recovers multiplication?
Above level 67, a mixed Hecke product is nonzero modulo two. Even if we know the characteristic
polynomial of **every polynomial in the marked operators** modulo
eight, adding this product to any operator leaves all the answers
unchanged. Modulo sixteen we can read even its cubic correction.

There are two different reconstruction questions. For a given order
we compute the ideal of elements invisible to all such tests. Across
orders we construct indistinguishable lists of marked determinants
with different special fibres. We give the least possible list size
for the latter failure among projections of a quadratic twist family
at 431. These are regular determinants, with each characteristic-zero
eigenpacket counted once. A determinant on a cohomology group with
other multiplicities is a different measurement.

## The eñe operation and the missing labels

Let \(O=W(k)\) for a finite field \(k\) of characteristic \(p\).
Let \(T\) be a commutative finite free \(O\)-algebra of rank \(d>0\)
with étale generic fibre. Use the big Witt convention
\[
 F_x(Z)=\det(1-Zm_x),\qquad -ZF'_x/F_x=\sum_{n\ge1}\operatorname{Tr}(x^n)Z^n
\]
for the regular action \(m_x\). Write \(\langle a\rangle=1-aZ\).
Witt addition multiplies series and the eñe product satisfies
\(\langle a\rangle\star\langle b\rangle=\langle ab\rangle\).
Thus over a splitting field
\[
 F_x\star F_y=\prod_{i,j}\langle x_i y_j\rangle,\qquad
 F_{xy}=\prod_i\langle x_i y_i\rangle .
\]
The former is a tensor product. Even taking \(y=1\) gives \(F_x^d\).
The latter requires the same eigenpacket on both sides. A Hecke
Euler factor for a two-dimensional Galois representation is yet
another determinant.

This distinction uses the operations in [Le Blanc, §§1.1 and 2](https://hexagonmath.org/pdf/2612.02867v1#page=2)
and [Pérez-Marco, Theorem 7.1](https://webusers.imj-prg.fr/~ricardo.perez-marco/publications/articles/eneproduct4.pdf#page=14).
No analytic assertion about zeta functions enters. Ghosts determine
series over \(O\) by logarithmic differentiation in characteristic
zero. Over \(O/p^h\), the series \((1-Z)^{p^h}\) has every ghost zero
and still reduces to \(1-Z^{p^h}\) modulo \(p\). This is one way
the integral coefficients can retain an extra digit.

Fix a surjection \(O[X_i]\to T\) marking algebra generators, including
the local operators if we want the full order. At precision \(h\ge1\)
the input is \(F_{f(X)}\bmod p^h\) for each common polynomial expression
\(f\). The ghost version gives every power trace at the same precision.
Neither provides a labelling by individual characteristic-zero points.
Matched integral eigenvalues at unlimited precision would give the
order directly by taking the subalgebra they generate.

## Exactly how much of the eñe series is needed?

Use the reciprocal Artin–Hasse exponential from
[Le Blanc, (2.2)](https://hexagonmath.org/pdf/2612.02867v1#page=6)
and write
\[
 P_p(Z)=\exp\left(-\sum_{r\ge0} Z^{p^r}/p^r\right)
       =\prod_{p\nmid j}(1-Z^j)^{\mu(j)/j},\qquad H_x=P_p\star F_x .
\]
The product proves integrality since binomial coefficients of
\(p\)-adic integers are integral. This is the \(p\)-typical
idempotent of the [classical Witt decomposition, Hesselholt,
Proposition 10](https://math.uchicago.edu/~drinfeld/Seminar-2019/Witt_vectors/Hesselholt%20on%20Witt%20vectors.pdf).
The key issue here is whether the marked tests supply its other
components.

**Proposition (Keeping just one idempotent on a marked system).**
At any precision \(h\) the entire marked determinant system is
equivalent to keeping, for each test \(x\), just
\([Z^{p^r}]H_x\bmod p^h\) for \(p^r\le d\). In fact
\[
 F_x(Z)=\prod_{\substack{1\le j\le d\\p\nmid j}}
                  H_{x^j}(Z^j)^{1/j}\pmod{Z^{d+1}} .
 \tag{*}
\]
A single projected series without access to the powers can lose
information even over \(O\).

**Proof.**
The ghosts of \(H_x\) are the power traces on powers of \(p\)
and zero elsewhere. In degree \(n=jp^r\), \(p\nmid j\), exactly
the \(j\)-factor on the right contributes to the ghost, giving
\(\operatorname{Tr}((x^j)^{p^r})\). Prove the identity integrally
by ghost injectivity and then reduce. The roots used here have
degrees prime to \(p\), so reduction is well defined.

To reconstruct the intervening coefficients of \(H_x\), factor it
as \(\prod_{r\ge0}P_p(a_r Z^{p^r})\). After removing the earlier
factors the logarithm is still supported on powers of \(p\).
Thus the next possible nonconstant coefficient occurs in degree
\(p^r\), and its negative is \(a_r\), since \(P_p(Z)=1-Z+\cdots\).
This induction uses integral operations on the indicated coefficients
and works after reduction. Conversely the eñe product defining
\(H_x\) is integral and respects truncation. For the loss on one
test take a generator \(g\) in \(O[C_\ell]\), \(\ell>1\) prime
to \(p\). Then \(F_g=1-Z^\ell\) but \(H_g=H_0=1\). The extra test
\(g^\ell=1\) separates the two.

Thus there are two distinct reductions. Projecting each marked
test loses nothing when powers are available. Reducing the projected
**ghosts** at the same precision can lose information even then.


## The exact test for an invisible relation

Write \(T^\#\) for the lattice dual under the regular trace and put
\[
 G_h=T\cap p^hT^\#,\qquad
 I_h=\{x\in T:F_{xy}=1\bmod p^h\ \text{for all }y\in T\}.
\]
Take \(G_i=T\) for \(i\le0\). Let \(c(T)\) be the largest elementary
divisor exponent of the trace matrix, equivalently the smallest
\(c\ge0\) with \(p^c T^\#\subset T\).

**Theorem (Precision of regular determinants).**
The relations undetectable by replacing \(z\) by \(z+xy\) for every
\(y,z\in T\) form exactly \(I_h\) for Witt determinants and \(G_h\)
for ghosts. Both are ideals. With
\(L_r=\operatorname{span}_O\{y^{p^r}:y\in T\}\),
\[
 I_h=\{x:\operatorname{Tr}(x^{p^r}L_r)\subset p^{h+r}O
                  \text{ for }0\le r,\ p^r\le d\}.
 \tag{1}
\]
The same criterion holds with all \(r\). Moreover
\[
 p^hT\subset I_h\subset G_h,\qquad I_1=\sqrt{pT},\qquad
 I_h\cap pT=G_h\cap pT=pG_{h-1}.
 \tag{2}
\]
The input recovers the marked quotient \(T/I_h\), respectively
\(T/G_h\). Precision \(m+c(T)\) recovers \(T/p^mT\) by reducing that
quotient modulo \(p^m\). It is the least precision with invisible
ideal contained in \(p^mT\) for ghosts for all \(m\ge1\), and for
determinants for all \(m\ge2\).

**Proof.**
The first ghost tests the trace against every \(y\). Conversely
each change of a power is in \(xT\). For determinants factor
\[
 \frac{F_{z+xy}}{F_z}
   =\det m_{1-Zxy/(1-Zz)}.
\]
Every series in \(1+ZxT[[Z]]\) factors into
\(\prod_{j\ge1}(1-a_jZ^j)\) with \(a_j\in xT\), by successively
cancelling the lowest term. Each factor has norm one modulo \(p^h\)
if \(x\in I_h\). Taking \(z=0\) proves the converse. Invariance
under successive translations proves additivity, and multiplication
is absorbed in \(y\). The argument even works after scalar extension.
First make the coordinates of \(y,z\) indeterminates. At each positive
\(Z\)-degree cancel each monomial separately with coefficient in \(xT\),
then specialise. This identifies the ideal modulo \(p^hT\) with the
kernel in [Chenevier, Lemma 1.19](https://arxiv.org/pdf/0809.0415#page=17).
On the marked polynomial source the translation tests give its
inverse image, hence exactly the asserted quotient. The determinant
law itself also descends. Equality of ideals alone need not specify
this law.

For any \(w\), the coefficient of \(Z^n\) in \(-\log F_w\) is
\(\operatorname{Tr}(w^n)/n\). Congruence of \(F_w\) to one through
degree \(d\) is equivalent to divisibility of these log coefficients
by \(p^h\) through degree \(d\). Indeed
\(hj-v_p(j),hj-v_p(j!)\ge h\) for \(j\ge1\), so both log and exp
respect this coefficient condition. The polynomial has degree at most
\(d\), hence the condition then holds in every degree. This is the
zero comparison in [Anni, Ghitza and Medvedovsky, Theorem 8](https://arxiv.org/pdf/2207.07108#page=8).
For \(n=p^r u\) with \(p\nmid u\) replace \(y\) by \(x^{u-1}y^u\)
in the \(p^r\) test. This proves (1). The test is finite even by
enumerating \(y\) modulo \(p^{h+r}\).

Cayley–Hamilton over \(k\) gives the radical assertion, since \(m_x\)
is nilpotent precisely when \(x\bmod pT\) is. If \(x\in pT\cap G_h\)
then \((xy)^n\in p^{n-1}xT\), so the deeper trace tests hold as
\(n-1\ge v_p(n)\). This proves (2). In Smith coordinates with
exponents \(c_i\), \(G_h\) has component ideals
\(p^{\max(0,h-c_i)}O\). This gives sufficiency. At precision
\(m+c(T)-1\), a primitive vector in a largest-exponent direction
times \(p^{m-1}\) is still invisible for ghosts. For \(m\ge2\)
it belongs to \(I_h\) by (2). This proves sharpness, with the
precision-zero endpoint understood as no data.

For \(m=1\) there can be a real gain. Take \(T=\mathbb Z_2[\pi]\),
\(\pi^2=2\). The trace matrix is \(\operatorname{diag}(2,4)\).
Modulo four the ghost kernel still contains \(\pi\), whereas
\(I_2=2T\). Indeed for \(x=a+b\pi\) the trace forces \(a\) even
and the norm \(a^2-2b^2\) then forces \(b\) even. The determinant
saves one digit. This example concerns an abstract order.

At a prime where the trace pairing is perfect there is no precision
loss. In a split order of finite index in \(O^d\) the sum of the
\(c_i\) is twice the valuation of that index. The **largest** \(c_i\)
controls uniform recovery. In a ramified algebra the maximal order
itself can already have a nontrivial different.


### A finite reconstruction procedure

Suppose \(d\) is known and the marks are a finite generating list.
Take all monomials of total degree at most \(d-1\). Their images
span \(T\) over \(O\). Indeed in \(T/pT\) the successive spans start
with dimension one and grow strictly until multiplication by every
generator preserves the span. Then apply Nakayama. Form the matrix
of first ghosts on pairs of these monomials. Its \(d\) nonzero
Smith factors over \(O\) have exactly the exponents \(c_i\), since
the surjection from the free module on the list splits over \(O\).
Equivalently one can change the list by invertible column operations
to a basis followed by zeroes.

If all \(d\) factors are visible modulo \(p^h\), this determines
\(c(T)\) directly. Write \(L\) for the matrix image modulo \(p^h\).
Choose \(d\) columns giving a basis of \(L/pL\), taking the quotient
**inside the image module**. Their monomials form a basis
of \(T\), since the trace map to the image at this precision has
kernel \(G_h\subset pT\). For each pair in this basis, solve the
Gram system with the first ghosts of its products against the basis
as right side. The solution is unique modulo \(p^{h-c(T)}\). This
returns the marked multiplication table to that precision using
only first ghosts of words of degree at most \(3(d-1)\) and the
pairings of each original mark with the basis. If the last factor
is still invisible, this procedure gives no certificate of sufficient
precision. Full special-fibre determinant tests can sometimes do better.


## Independent scalar twists

**Theorem (Precision after adding elementary abelian twists).**
Let \(A=B[G]\) with \(B\) an order as above and \(G=C_p^t,\ t\ge1\).
Write \(\epsilon:A\to B\) for augmentation. Then
\[
 G_h(A)=G_{h-t}(B)[G],\qquad
 I_h(A)=
 \begin{cases}
 \epsilon^{-1}(I_1(B)),&1\le h\le t,\\
 I_{h-t}(B)\cdot1\ \oplus\
 \displaystyle\bigoplus_{g\ne1}G_{h-t}(B)(g-1),&h>t.
 \end{cases}
 \tag{3}
\]
For **every** \(m\ge1\) the least precision with invisible ideal
contained in \(p^m A\) is \(m+t+c(B)\) for either test.

**Proof.**
The regular trace of \(w\) is \(p^t\) times the trace in \(B\) of
the identity coefficient of \(w\). Multiplying by \(b g^{-1}\)
tests each coefficient and proves the ghost formula. In the group
ring over the integral polynomial ring on the coefficients of \(w\),
\[
 w^{p^r}-(\epsilon w)^{p^r}\in p^r A
\]
after evaluation. Indeed the assertion modulo \(p\) for \(r=1\)
uses \(g^p=1\), and raising to \(p\) gains one digit. After division
by \(p^r\) the universal difference still has no constant term in
the coefficient variables. For \(x\in G_h(A)\), all coefficients of
\(w=xy\) belong to the ideal \(G_{h-t}(B)\). It follows that
\[
 \operatorname{Tr}_A(w^{p^r})\equiv
 p^t\operatorname{Tr}_B((\epsilon w)^{p^r})\pmod{p^{h+r}}.
\]
Use (1) with all \(r\). For \(h>t\), the additional condition is
precisely \(\epsilon x\in I_{h-t}(B)\), since \(\epsilon y\)
is arbitrary. For \(h\le t\), membership in \(I_1(A)\) requires
\(\epsilon x\in I_1(B)\) by nilpotence of the augmentation ideal
modulo \(p\). This already suffices by the displayed congruence.
Finally \(c(A)=t+c(B)\). At any smaller precision choose
\(b\in G_{h-t}(B)\setminus p^mB\) and \(g\ne1\). The element
\(b(g-1)\) lies in \(I_h(A)\setminus p^mA\).

The Witt gain in (3) is confined to the augmentation. In particular
a better trace test on the old algebra need not improve the precision
for a single new sign.

**Corollary (A cubic coefficient above 67).**
Apply [simultaneous changes of ramification](HECKE_DEFORMATION_COMPARISON.md#changing-ramification-at-several-primes)
to a full weight-two trivial-character block at odd prime level \(N\)
with absolutely irreducible residual representation. At new unramified
primes \(q\equiv3\bmod4\) of nonzero residual trace take level
\(N\prod q^2\) and residual \(U_q=0\). The full order has (3) with
\(p=2\), \(t\) the number of added primes and \(B\) the old block.
At 67 the minimum precision for the special fibre is \(t+2\) digits.
This loss grows without bound with the residual representation fixed.

**Proof.**
The order in the cited theorem is exactly \(B[C_2^t]\) via
\(g_q=1+v_q\). For the [level-67 square](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex)
take \(O=W(\mathbb F_4)\). The old rank-two order has opposite
\(g_0=U_{67}^0\) signs with \(g_0-1\ne0\bmod 2B\).
Thus \(1,g_0\) are a basis by reduction and Nakayama, so
\(B=O[C_2]\) and \(c(B)=1\). The residual \(A_5\) field is disjoint
from \(\mathbb Q(i)\) by simplicity. Chebotarev gives arbitrarily
many primes with order-three image and \(q\equiv3\bmod4\).
The trace is then one in characteristic two. This uses the Hecke
order statement. The Galois point comparison in the example concerns
the characteristic-zero point quotient.

Specifically take \(7,23\), so the upper level is \(1736707\).
Write \(u=g_0-1,\ v=g_7-1,\ w=g_{23}-1\), using the **diagonal old**
\(U_{67}^0\). The full order \(A=O[C_2^3]\) has
\[
 I_1=I_2=I_3=\mathfrak m_A,\qquad
 G_1=G_2=G_3=A,\qquad I_4=G_4=2A.
\]
Let \(\Delta T_5=T_5^{7,23}-T_5^7-T_5^{23}+T_5^\emptyset\)
after transport to the common order. The square calculation gives
\[
 a=T_5^\emptyset=(1+2r,-3),\quad r^2=r+1,\quad
 \Delta T_5=avw\equiv vw+\alpha uvw\bmod 2A,\quad \alpha=\bar r .
\]
In the regular determinant only the two lines with both new signs
negative contribute. Hence modulo sixteen
\[
 F_{\Delta T_5}=(1-4(1+2r)Z)(1+12Z)\equiv1-8(r-1)Z,\qquad
 F_{vw}=(1-4Z)^2\equiv1-8Z.
\]
The difference of linear coefficients divided by eight reduces to
\(\alpha\). Equivalently \(\operatorname{Tr}_A(g_0\Delta T_5)/8\)
reduces to \(\alpha\), since it extracts the \(g_0\)-coefficient.
The division must precede reduction. This is a regular trace over
eight lines, distinct from the alternating sum over four branches.


## When even the full determinant laws agree

An invisible relation in one order does not by itself give two
different orders with identical data. For that stronger failure
consider \(E=[1,-1,1,-9,-8]\) at 431. Fix distinct primes
\(q_i\equiv1\bmod8\) which are squares modulo 431. A point
\(v\in\mathbb F_2^s\) selects the twist by \(\prod q_i^{v_i}\).
For nonempty \(V\) take the projection onto these distinct eigenlines
of the algebra generated by all common good \(T_\ell\), away from
\(2\cdot431\prod q_i\). These projections may combine different
conductors. We do not conclude anything about a full local block
from this projection.

By [the twist-order argument at 431](HECKE_SELMER_INVERSE.md#explicit-losses-of-information),
\[
 T_V=\mathbb Z_2[\chi_1,\ldots,\chi_s]|_V,\qquad
 \chi_i(v)=(-1)^{v_i}.
\]
Indeed every good trace is a scalar times a character. The residual
\(S_3\) field has unique quadratic field \(\mathbb Q(\sqrt{-431})\)
and is disjoint from the positive multiquadratic field. A three-cycle
and one prescribed negative sign give a common good operator
with odd base trace isolating each \(\chi_i\). The rank of \(T_V\)
is \(|V|\), by character orthogonality in characteristic zero.
Write \(F_{f,V}\) for its regular determinant on a marked expression.

**Theorem (Exact spectral congruence for twist projections).**
For \(|V|=|W|\), the following three precisions agree, including
the case of equality at every precision.

* All \(F_{f,V}\) and \(F_{f,W}\) agree modulo \(2^h\).
* Every ghost for every \(f\) agrees modulo \(2^h\).
* For every \(u\in\mathbb F_2^s\),
  \[
    \widehat\delta(u)=\sum_v (1_V-1_W)(v)(-1)^{u\cdot v}
           \equiv0\bmod 2^h .
    \tag{4}
  \]

In this family it even suffices to compare the first regular trace
of each individual good operator. For each \(u\), take a common
good prime with a three-cycle and the prescribed vector \(u\)
of negative signs. Its regular trace difference is \(\widehat\delta(u)\)
times an odd base trace. The availability of **all** these sign
patterns is special to this comparison.

**Proof.**
Logarithmic differentiation gives the second condition from the first,
and the first ghosts of character products give (4). For the converse
view \(f\) in the common source \(\mathbb Z_2[C_2^s]\). Difference
of the two regular traces is a linear form \(D\) with image in
\(2^h\mathbb Z_2\) by (4) and \(D(1)=0\) by equal size. For
\(r=v_2(n)\),
\[
 f^n-\epsilon(f)^n\in2^r\mathbb Z_2[C_2^s]
 \quad\Longrightarrow\quad D(f^n)\in2^{h+r}\mathbb Z_2 .
\]
Use the powering argument of (3) and apply the logarithm test to
\(F_{f,V}/F_{f,W}\). This also works for polynomial indeterminates
in the coefficients, so the determinant laws agree under scalar
extension. Any further integral Witt operations on these series,
including eñe products, preserve the congruence. A division by two
using data from higher precision is a different operation.

**Theorem (Smallest indistinguishable twist packets).**
Vary the number of available prime squareclasses. Among equal-sized
sets satisfying (4), the least number \(d\) of eigenlines on each
side allowing the indicated distinction is
\[
\begin{array}{c|c}
\text{distinction}&d\\ \hline
\text{different marked integral orders}&2^{h-1}\\
\text{different marked special fibres}&2^{h-1}+1\\
\text{nonisomorphic abstract special fibres}
 &2^{h-1}+3.
\end{array}
\]
Here a marked isomorphism preserves all common good operators.
At each fixed \(h\) the embedding dimensions of indistinguishable
special fibres can differ by arbitrarily much.

**Proof.**
First, affine equivalence of point sets gives isomorphic abstract
orders. Affine coordinates pull characters back to signed products,
and an affine bijection of spans has an affine inverse there.
The embedding dimension modulo two is the affine dimension. In
coordinates of the span, translate a point to zero and generate the
maximal ideal modulo two by \(2v_i=1-\chi_i\). The special fibre
is local since these generators square to zero there. A binary
linear relation modulo the square would make the corresponding
sum of \(2v_i\) constant modulo four on the set. Indeed products
are divisible by four pointwise and elements of \(2T_V\) are
constant modulo four. This contradicts spanning. In arbitrary
coordinates the tangent relations are precisely the forms constant
on the point set, by expanding signed character products modulo
the square.

Put \(M=2^h\) and \(w=|V\triangle W|>0\). At least one character
sum is nonzero, so \(w\ge M\). In fact if \(w<3M/2\), the two
differences \(V\setminus W,W\setminus V\) are opposite halves of
an affine \(h\)-flat. To see this, multiply \(\delta\) by a signed
character so its sum is \(M\). There are \((w-M)/2\) negative
entries. If a character nonconstant on the support has nonzero
sum against this new function, the sum is \(\pm M\). On one
nonempty half the signed sum is then zero. That half contains
at most \(w-M<M/2\) support points, yet all character sums of
the restriction are divisible by \(M/2\) by the half-space
indicator formula. This contradicts Fourier inversion. Thus on
the affine span all nonconstant coefficients vanish. The modified
function is constant there, so \(w=M\). Undo the sign and character
and use the original zero sum to obtain the two halves.

At \(d=M/2\) these halves are translates. Translation preserves
all marks modulo two, since it only changes signs. The integral
marks already distinguish them by the sum of the separating
character. Adding one common point outside the flat changes the
two tangent kernels relative to one another. For example take
the halves \(v_h=0,1\) in the first \(h\) coordinates and add
\(e_{h+1}\) to each. In the first set \(v_h\) is constant.
This proves the first two minima. In these examples (4) follows
from the character sums on the flat.

With at most two common points outside this flat the sets remain
affinely equivalent. Translate on the flat and extend the affine
map fixing the common points. Two different nonzero cosets of
the direction space are independent over \(\mathbb F_2\), and
if the cosets coincide the difference of the points is already
fixed by the linear part. For \(h\ge4,\ d\le M/2+2\) we always
have \(w\le M+4<3M/2\). This proves the abstract lower bound
in that range.

For the small exceptions, up to three points always form a frame.
At \(h=2\), four points form a plane exactly when their sum is
zero, and (4) fixes this sum by taking first differences and
dividing by two. At \(h=3\) the preceding half-space argument
works through five points. For six points (4) fixes the binary matrix
\[
 \sum_{v\in V}(1,v)(1,v)^{\mathsf t}
\]
by taking first and second differences of characters and dividing
by two and four. Its rank is \(6,4,2\) in affine dimensions \(5,4,3\)
respectively. For a frame the columns are independent. In dimension
four their unique relation has even weight, so the rank of the
product drops from five to four. In dimension three the sum on
the whole flat is zero and the two omitted columns are independent.
The frame and the punctured flat with two omissions are each
unique up to affine maps. In dimension four the single relation
has weight four or six, which determines the configuration by
permuting columns. Weight six is exactly when the point sum is zero,
also recorded in the matrix.

Finally take the halves as above and adjoin to both
\(a=e_{h+1}, b=e_{h+2}, a+b\). These three points span a plane
containing zero. The resulting affine dimensions are \(h+1\)
and \(h+2\). Equality holds in (4) at precision \(h\) and fails
at \(h+1\) by the separating character. For \(h=1\) this gives
four points. Cartesian powers on disjoint prime sets preserve
(4) by multiplication of character sums and add the affine
dimensions. This proves sharpness and unbounded separation.

For instance modulo eight the smallest abstract failure has seven
eigenlines on each side and embedding dimensions four and five.
Use \(41,97,337,353,433\) in that order. The first three bits give
the two halves. At \(\ell=197\), the base trace \(-15\) isolates
the third sign, so the two first ghosts already differ by
\(-120\), visible modulo sixteen.

Distinguishing the two systems takes less information than recovering
both tables by the trace procedure. On the 32 sign words the nonzero
Smith factors have exponents
\[
 (0,2,2,2,2,4,4)\qquad\text{and}\qquad(0,2,2,2,2,3,3).
\]
The finite check recovers the first multiplication table modulo two
from traces modulo 32 and the second from traces modulo 16. The solver
receives only the regular traces indexed by sign words and the rank.
It checks associativity, the unit, stability through three more
digits and the two embedding dimensions. These precisions concern
the trace algorithm. We do not assert optimality for determinants
for these two special fibres.

There is also a way to keep the discrepancy in higher multiplication.
Taking the product with the full cube of \(t\) new signs adds \(t\)
digits to the precision of agreement in (4). The new order is
\(T_V[C_2^t]\), since the new coordinates are independent and the
tensor product embeds after rationalisation. In particular the
[marked cubic discrepancy on sixteen points](HECKE_SELMER_INVERSE.md#explicit-losses-of-information)
persists after this operation, by the augmentation retraction.
The equal quadratic truncations stay equal by tensoring and
truncating. This gives arbitrarily deep determinant agreement even
when the first discrepancy in the marked special fibres is cubic.


## Finite checks and scope

From the repository root with Python 3.12.3 run the
[determinant checker](hecke-slice-profiles/replay/check_hecke_witt.py).
The other two commands replay the arithmetic inputs with the existing
[67](hecke-slice-profiles/replay/check_sign_freeness.py) and
[431](hecke-slice-profiles/replay/check_selmer_inverse.py) routines.

~~~sh
r=research/arithmetic/hecke-slice-profiles/replay
python3 "$r/check_hecke_witt.py"
PYTHONPATH="$r" python3 -c 'from check_sign_freeness import level_67; level_67()'
python3 "$r/check_selmer_inverse.py" --pari
~~~

The determinant checker reconstructs from projected powers in 36 cases at the
primes two, three and five. It evaluates the eight signs in the quadratic
coefficient ring and enumerates all \(x,y\) up to repeated branch
images for \(\mathbb Z_2[\sqrt2][C_2]\) modulo \(2,4,8\).
The three invisible ideals have sizes \(8,128,512\) in the respective
reductions. It tests the small configuration arguments in four
binary coordinates, constructs the sharp examples through \(h=7\),
and checks all character determinants there. The 431 replay with
PARI/GP 2.15.4 checks 32 levels and 160 traces. The general
claims use the proofs above, independent of the range of these
controls. No identification of the regular determinant with an
unweighted trace on an arbitrary automorphic lattice is assumed.
