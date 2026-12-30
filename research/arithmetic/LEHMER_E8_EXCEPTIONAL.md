# Octic sums through the exceptional Gaussian lines

The balanced type-one lines of [J5](LEHMER_E8_SHARING.md#repeated-pairs-distinguish-the-two-branch-types)
contribute **positively**. Counting a nonproduct block just once, their
total is \(72p^2+O(p)\), as large to first order as the product total
and of the same sign. There is also a cancellation inside the two
determinant classes they occupy. In the full Gaussian family the
other blocks in those classes contribute \(-72p^2+O(p^{3/2})\)
unconditionally. The other \(p-1\) determinant classes all have
exactly the same sum. This last common value is where the
nonvanishing problem persists.

Throughout let \(p\equiv-1\bmod24\) be prime and \(n=p+1\).
Use the standard splitting and the integral quarter-turn \(I\) of
[J2–J5](LEHMER_E8_SHARING.md#how-often-do-entire-rows-agree).
Call a nonproduct **exceptional** if it contains one of the \(16n\)
Gaussian lines supporting repeated balanced pairs at \(+p\). We sum
over all 240 vectors of each selected block, including partners off
the line. With \(N(x)=|x|^2\) and \(t=N(x)/p-1\) on \((x,y)\in X_p\),
[P2–P3](LEHMER_E8_PAIRS.md#the-two-pure-shells) give
\[
 h(t)=(21t^4-14t^2+1)/8,\qquad
 S_W=\sum_{R_W}h(t)=\tfrac{21}8\sum_{R_W}t^4-54,\qquad
 -144/5\le S_W\le72.                                             \tag{1}
\]
Write \(E,R\) for the exceptional and remaining nonproduct **sums**
in the full \(I\)-stable family \(\mathcal U\), and \(E_0,R_0\) in
the adapted unshifted \(\mathcal F_0\) with \(C=J\).
The latter depends on the vertical. There are \(p(p-1)n^2\) and
\(p^2(p^2-1)\) nonproducts respectively. The product totals are
\(72n^2\) and \(72pn\). [Davidson, Propositions 8–9, (7.3)](https://hexagonmath.org/pdf/2612.10147v1#page=9)
counts a common function on vectors. Selecting blocks through a
given line needs additional information.

## An exact evaluation including intersections

Put \(F(q)=\sum_{j=0}^3 q_j^4\) for a quaternion in coordinates
\(1,i,j,k\), and define
\[
 a_m=\tfrac14\sum_{q\in\mathbb Z^4,\ N(q)=m}(F(q)-m^2/2).
\]
Use \(D_p\) of [E1](LEHMER_E8_INCIDENCES.md#four-traces-at-two),
the normalized \(D_4\) octic coefficient.

**Theorem K1 (Exceptional blocks).**
In \(\mathcal U\) exactly \(8(p-3)n\) nonproducts contain two
exceptional lines each, and \(12n\) contain four each. No other
positive multiplicity occurs. The union has size \((8p-12)n\), and
\[
 \boxed{\displaystyle
 E=72n^2-\frac{4176}5 n+
       \frac{504a_p^2}{p^4}-\frac{3024D_p}{5p^4}.}                \tag{2}
\]
Each single line has sum \(9p+O(\sqrt p)\) over its \(p\)
nonproducts. Both \(E\) and \(E_0\) are strictly positive and
\(72p^2+O(p)\), uniformly in the vertical. Formula (6) below
evaluates the exact correction for any vertical from at most
\(16p\) terms.

### From two opposite lines to a product

Use the Hermitian plane over \(K=\mathbb F_{p^2}\) in each
summand, with \(i\) acting on the left. Write \(R_b:x\mapsto xb\)
for right quaternion multiplication. In coordinates \(x=z+w j\),
\(b=c+d j\), it has matrix
\(\left(\begin{smallmatrix}c&-\bar d\\d&\bar c\end{smallmatrix}\right)\).
It has determinant and Hermitian multiplier \(N(b)\).
A nonproduct is the graph of a \(K\)-linear map \(T\) with
\(T^*T=-1\), since otherwise it meets a summand and is a product
by J2. The 16 maps of J5 are exactly
\[
          M=\pm I^s R_e,\qquad s=0,1,\quad e=1,i,j,k.
\]
Indeed these are the 16 distinct monomials with the stated parity.
Fix one sign for each opposite pair.

An exceptional line from \(M\) is in this block precisely when
\(M^{-1}T\) has eigenvalue one. Its eigenvector is isotropic by the
multiplier. Pairing it with an independent vector forces the other
eigenvalue to be minus one, so there is also a line from \(-M\).
Conversely, for **any** two distinct isotropic lines \(P,Q\) in the
first summand, the involution \(U_{PQ}\) acting by \(+1,-1\)
respectively has multiplier \(-1\), by the off-diagonal Gram matrix.
Thus \(T=M U_{PQ}\) gives all \(pn\) blocks for this opposite pair,
once each. Their determinants are \(-\det M\).

Every graph of determinant \(-1\) has \(T=R_b\) with \(N(b)=-1\).
This follows by completing the first column by orthogonality and
determinant in the displayed matrix. Multiplying by \(I\) gives
determinant \(+1\). For \(T=I^s R_b\) the eigenvalue criterion for
\(M=I^s R_e\) is that \(R_{b\bar e}\) have trace zero, since
its determinant is \(-1\). This is exactly \(b_e=0\). There can be
at most two zeros since \(-1\) is nonsquare. Each pair of zeros
allows \(n\) choices by the binary norm count. Thus among the eight
opposite pairs there are \(2\binom42=12\) intersections of size \(n\)
and no triple intersections. This proves the counts.

### The value of a block

For each isotropic line \(P\) choose an integral quaternion \(q_P\)
of norm \(p\) reducing into it. There are exactly eight choices.
Indeed multiplication by \(\psi=(1+i)/2\) carries the 24 pure
\(D_4\) vectors on \(P\) onto the three classes of norm \(p\) in
\(D_4^*\), eight in each by J3. The integral class consists of
the left multiples of \(q_P\) by \(\{\pm1,\pm i,\pm j,\pm k\}\).
Left multiplication by \(u=(1+i+j+k)/2\) cycles the classes and
preserves the reduction line as in J3.

In the block \(T=M U_{PQ}\) make the change of variables
\[
 (x,y)\longmapsto (v,w)=
       (\psi(x+M^{-1}y),\psi(x-M^{-1}y)).
\]
This is an orthogonal automorphism of \(E_8\). Indeed \(M\)
preserves every glue class by its even signed permutation action
(an even number of sign changes). Then \(x\pm M^{-1}y\in D_4\)
and their difference is in \(2D_4^*\), so the image has diagonal
glue by J3. Equality follows by covolume. It carries the block to
the product \(P\oplus Q\), and \(t=(v,w)/p\) using the real inner
product. The 48 pure vectors contribute zero to the fourth powers.
On the other 192, match the three classes just described. In each
class the common left factor \(u^j\) cancels. Among the 64 pairs
of the eight units each coordinate of \(q_P\bar q_Q\) occurs up
to sign 16 times, by taking the quotient of the two units. Hence
\[
             S(P,Q)=126F(q_P\bar q_Q/p)-54.                     \tag{3}
\]
The right side is independent of the choices. It extends to
\(S(P,P)=72\).

Write \(f(z)=F(z)-1/2\) on the unit sphere. For fixed unit \(z\)
and uniform \(w=q/\sqrt p\) on the integral shell, put
\(m=\mathbb E F(w)\). Sign and permutation symmetry give
\(\mathbb E w_1^4=m/4\) and
\(\mathbb E w_1^2w_2^2=(1-m)/12\), hence
\[
 \mathbb E(z,w)^4=1/8+(m-1/2)f(z)/2,\qquad
 m-1/2=a_p/(2np^2).
\]
Summing over the four signed permutations of \(z\) giving the
coordinates of \(z\bar w\), and deleting the diagonal, gives
\[
 \begin{aligned}
 \sum_{Q\ne P}S(P,Q)&=9n-72+126(a_p/p^2) f(q_P/\sqrt p),\\
 \sum_{P\ne Q}S(P,Q)&=9n^2-72n+63a_p^2/p^4.                   \tag{4}
 \end{aligned}
\]
The first formula is the full sum through one exceptional line.

### Subtracting the double intersections

Fix two different representatives \(M,M'\) of equal determinant.
Then \(M^{-1}M'=\pm R_d\) for \(d=i,j\) or \(k\). The second
trace condition says that the imaginary quaternion defining
\(U_{PQ}\) is perpendicular to \(d\), or equivalently that
\(U_{PQ}\) anticommutes with \(R_d\). This is exactly \(Q=P d\),
since \(R_d^2=-1\). These lines are always distinct. An eigenline
of \(R_d\) is nonsingular, as its two distinct norm-one
eigenvalues give orthogonal complementary lines. Use
\(q_Q=q_P d\) in (3).

For a quaternion \(x\) put \(Y=x d\bar x\), a purely imaginary
quaternion. The polynomial
\[
            G_d(x)=\sum_{j=1}^3 Y_j^4-\tfrac35 N(x)^4
\]
is harmonic. Each \(Y_j\) is a trace-zero quadratic form with
symmetric matrix \(-L_{e_j}R_d\), where \(L_{e_j}\) means left
multiplication by the imaginary basis unit. The trace is zero
by acting on the four basis vectors, and the matrix is orthogonal.
Thus \(|\nabla Y_j|^2=4N(x)\), so the first term has Laplacian
\(48N(x)^3\), the same as the second.
The polynomial is invariant under left multiplication by all 24
units since conjugation by the eight and by \(u\) permutes the
imaginary axes up to signs.

Now \(G_d(\psi x)\) on \(D_4\) gives a cusp form of weight ten
and level two by the weighted theta theorem of
[Hirao–Nozaki–Tasaka, §7](https://arxiv.org/pdf/2303.09000#page=13).
Its first coefficient is \(24\cdot2/5\) since the images are the
units. The one-dimensionality in E1 thus evaluates its prime
coefficient as \((48/5)D_p\). Dividing by the 24 representatives
per line gives
\[
       \sum_P S(P,P d)=\tfrac{108}5 n+\tfrac{252}5 D_p/p^4.       \tag{5}
\]
Eight times the second row of (4) less twelve times (5) is (2).

The polynomial \(F(x)-N(x)^2/2\) is harmonic since the two
Laplacians are \(12N(x)\). The same theta theorem on the lattice
of Gram matrix \(2I_4\), of level four, gives \(\sum a_m q^m\)
of weight six on \(\Gamma_1(4)\), hence on \(\Gamma_0(4)\) by
even weight. Its first coefficient is one. The index is six by the
six primitive bottom rows up to units modulo four. The cusps
\(\infty,0,1/2\) are inequivalent by denominator gcd with four.
Their orders sum to at most three by taking the product over
coset representatives and applying [Stein, Theorem 2.10](https://www.wstein.org/msri06/refs/stein-book-on-modular-forms.pdf#page=31).
Indeed the translates at each cusp run over its width, so their
orders at infinity sum to its local order. Vanishing twice at
infinity is therefore impossible for a nonzero cusp form. At
level two the budget is \(3/2\) for two cusps and at level one
it is \(1/2\). Thus this is a normalized newform.
By [Deligne, La conjecture de Weil I, Theorem 8.2](sources/deligne-weil-I.pdf#page=31)
at primes away from the respective levels,
\[
       |a_p|\le2p^{5/2},\qquad |D_p|\le2p^{9/2},\qquad
       |\tau(p)|\le2p^{11/2}.
\]
This proves the estimates for (2) and (4).

## The vertical correction

Let \(A\oplus B\) be the vertical in the original coordinates.
The unshifted cover includes precisely the nonproducts transverse
to it by J2. To evaluate the loss for a given \(M\), set \(C=M^{-1}B\)
and use the following list \(\mathcal L_M\) of ordered pairs.

* For \(C=A\) take all \(2p\) pairs containing \(A\).
* For \(C\ne A\) take \((P,U_{AC}P)\) for \(P\ne A,C\), giving
  \(p-1\) pairs.

Indeed \(T A=B\) means \(U_{PQ}A=C\). Choose vectors on \(A,C\)
in the second case with Hermitian cross pairing \(i\). Isotropic
lines have slopes in \(\mathbb P^1(\mathbb F_p)\) in this basis.
The involution interchanging the axes and having fixed slope
\(r\ne0,\infty\) has other fixed slope \(-r\), as seen from the
matrix with diagonal zero and off-diagonal entries \(1/r,r\).
The sign of this matrix orders the two eigenlines.

Let \(k(P,Q)=2\) if \(Q=P d\) for some \(d=i,j,k\), and one
otherwise. The intersection calculation shows that this counts
the opposite pairs giving the block, and transversality is
independent of how it was obtained. Thus the exact sum and count
in the adapted cover are
\[
 \boxed{\displaystyle
 (E_0,N_0)= (E,(8p-12)n)-
 \sum_{M}\ \sum_{(P,Q)\in\mathcal L_M}
             \frac{(S(P,Q),1)}{k(P,Q)}.}                        \tag{6}
\]
Here \(M\) runs over the eight representatives. In particular
\(N_0/(p^4-p^2)=8/p^2+O(p^{-3})\). A line in \(\mathcal F_0\)
can lose all its nonproducts when it lies in the vertical.

For positivity, use (4) and charge each of the \(12n\)
intersections and at most \(16p\) further deletions at most
72 apiece. Both sums are at least
\[
            72n(n-36)+1152+504a_p^2/p^4 .
\]
This is positive for \(p\ge47\). For \(p=23\) the norm-23
integral vectors are the signed permutations of \((3,3,2,1)\)
by inspection of the squares up to 23, giving \(a_{23}=-4104\)
and again strict positivity. This finishes K1.

## Cancellation on the remaining blocks

**Theorem K2 (Determinants and variation with the vertical).**
For \(\eta\) of norm one in \(K\), let \(R_\eta\) denote the sum
on remaining nonproducts in \(\mathcal U\) with determinant \(\eta\).
Then
\[
 \begin{aligned}
 T_p&=72\big(\tau(p)/p^4-n\big),\\
 R_\eta&=T_p-1_{\eta=\pm1}\,E/2,\qquad
 R=nT_p-E,\qquad R_0=pT_p-E_0.
 \end{aligned}                                                    \tag{7}
\]
In particular \(R_{\pm1}=-36p^2+O(p^{3/2})\) **each**.
In \(\mathcal F_0\) each corresponding sum is strictly negative
for **every** vertical when \(p\ge1024\), and its root mean square
deviation from \(-36p^2\) is \(O(p^{3/2})\) over verticals.
For a uniform vertical, writing \(\|\cdot\|_2\) for root mean square,
\[
 \mathbb E R_0=(p/n)R,\qquad
 \|R_0-(p/n)R\|_2=\|E_0-(p/n)E\|_2\le1152p/\sqrt n .            \tag{8}
\]

### An exact cancellation independent of the shell trace

Every determinant occurs on the same number \(p(p^2-1)\) of
nonproducts, since a unitary diagonal on the output can change
determinant arbitrarily. In every class sum use the last expression
for \(S_W\) in (1). Balanced vectors contribute nothing to the
fourth powers and pure vectors cannot occur. For all other vectors
both reductions have nonzero norm, since the two integral squared
lengths add to \(2p\). There is **exactly one** extension of
\(x\mapsto y\) with multiplier \(-1\) at each prescribed determinant.
On the orthogonal complements choose a scalar with the required
norm in orthogonal bases, then adjust by any norm-one scalar.
Hence all the class sums before deletion coincide, without evaluating
a modular coefficient. Multiplication by \(I\) on the output
preserves the glue, the vertical and \(S_W\), and interchanges
the exceptional sets at the two signs. In particular for every
function of determinant with \(\sum_\eta f(\eta)=0\),
\[
             \sum_\eta f(\eta)R_\eta
                =-\tfrac12 E\big(f(1)+f(-1)\big).                \tag{9}
\]
For the common sum use the \(n\) occurrences of each shell vector
in \(\mathcal U\), the \(p\) occurrences in \(\mathcal F_0\),
the [shell identity \(\sum H=72\tau(p)\)](LEHMER_E8_INCIDENCES.md#what-the-design-would-require)
and the product totals. This proves (7). K1 and Deligne now give
the signed estimate. In each special determinant class exactly
\(p(p-1)\) graphs are lost at a vertical before excluding exceptional
blocks. Indeed determinant-one unitary changes act transitively
on the isotropic lines. In a basis with cross pairing \(i\)
they include \(\mathrm{SL}_2(\mathbb F_p)\). Deleting any subset
of this many remaining terms increases the sum by at most
\((144/5)p(p-1)\) by (1). By the lower bound at the end of K1
and Deligne, each adapted remainder at the two signs is at most
\[
  144p^{3/2}-72n-36n(n-36)-576+\tfrac{144}5 p(p-1)
   =-\tfrac{36}5p^2+144p^{3/2}+\tfrac{5616}5p+612 .
\]
This is negative at 1024 and remains so after division by \(p^2\)
as \(p\) increases.

### How much the remaining sum can change

A fixed nonproduct is deleted for a fraction \(1/n\) of verticals.
By (7) the two centered quantities in (8) are negatives. To bound
them fix \(M\) and use coordinates of cross pairing \(i\).
The matrices \(U_{PQ}\) have entries in \(\mathbb F_p\) in these
coordinates, by conjugating the diagonal involution using
representatives of both slopes over that field. Each unordered pair gives a
distinct projective point
\[
                [x:y:z]\quad\text{from}\quad
                \begin{pmatrix}x&y\\z&-x\end{pmatrix}
\]
since the fixed lines recover the pair. Assign this point weight
\(w=2S(P,Q)/k(P,Q)\) and other points zero.
For \(A=[a:b], C=[c:d]\) the deletion test is the projective line
\[
                 (ad+bc)x+bd\,y-ac\,z=0.
\]
At most two ordered inputs give each line, by factoring
\((aX+bY)(cX+dY)\).

Write \(V=p^2+p+1\), \(W=\sum w\). For the line sums \(w_\ell\),
\[
       \sum_\ell(w_\ell-nW/V)^2
                  =p\big(\sum w^2-W^2/V\big)
\]
by the unique line on each distinct pair and \(n\) lines on a
point. Restricting to the verticals thus costs at most a factor
two in the sum of squares. Centering at their actual mean only
decreases it. There are \(pn/2\) weighted points with
\(|w|\le144\). Dividing by \(n^2\) and taking square roots gives
\(144p/\sqrt n\) for this \(M\). Summing eight bounds proves (8).
For a single special determinant use the same argument one
dimension higher. Take determinant \(-1\), as multiplying by \(I\)
handles the other sign. Use the same isotropic basis
with cross pairing \(i\) on both sides.
The matrix \(T\) has entries in \(\mathbb F_p\). Indeed for the
alternating Gram matrix \(J_*\), both \(T^*J_*T=-J_*\) and
\(T^tJ_*T=(\det T)J_*=-J_*\) hold. Each point of the projective
three-space of matrices represents at most two such \(T\), by
the determinant. Give it the sum of their remaining weights,
taking zero for exceptional graphs. The condition \(T A=B\)
on invertible matrices cuts out a plane by the linear equation
\(\det(Ta,b)=0\) for representatives \(a,b\). These \(n^2\) planes
are distinct since their rank-one coefficient matrices recover
both lines. Each projective point lies in \(p^2+p+1\) planes and
each distinct pair lies in \(p+1\). As above the sum of squared
deviations over all planes about their mean is at most
\(p^2\sum w^2\), where \(\sum w^2\le2\cdot72^2 p(p^2-1)\).
Restrict to the \(n^2\) planes and center at their actual mean.
The root mean square fluctuation is \(O(p^{3/2})\). The mean
remaining sum is \((p/n)R_{-1}\), proving the claim. Equation (8) bounds
the fluctuation after summing **all** determinants by
\(O(\sqrt p)\). Neither estimate bounds the common shell trace
independently of (7).

## A sum with five nonzero coordinates

**Proposition K3 (Residual test and its scale).**
Write \(Z_p=\{z\in\mathbb Z^5:\sum z_j^2=p^2,\ \prod z_j\ne0\}\).
The common remainder at either special determinant is
\[
 R_{-1}=R_1=24\sum_{z\in Z_p}h(z_1/p)
          =\frac35\sum_{z\in Z_p}
                       \left(21\sum_j z_j^4/p^4-9\right).        \tag{10}
\]
In particular a prime zero is equivalent to the right side being
\(-72n-E/2\), with \(E\) given entirely by lower-weight forms.
For either cover write \(\bar R\) for the mean on its remaining
nonproducts, with the appropriate remaining count. Then
\[
       \bar R=\frac{72\tau(p)}{p^7}-\frac{144}{p^2}
                      +O(p^{-3}),                              \tag{11}
\]
uniformly in the vertical. On every fixed reduced progression
contained in \(-1\bmod24\), \(p^{3/2}\bar R/144\) has limiting
density \((2/\pi)\sqrt{1-s^2}\) on \([-1,1]\) with respect to
primes. In particular neither sign admits a uniform one-sided
bound of order \(p^{-2}\).

### Counting the fibres

The quaternion product in the parametrization of integral
Pythagorean sextuples in [Frisch–Vaserstein, §2, proof of Proposition 2 and Theorem 2](https://arxiv.org/pdf/1106.3493#page=6)
suggests the following coordinates. We need the multiplicity with
diagonal glue and the effect of deleting exceptional graphs.
On \((x,y)\in X_p\) put
\[
       l=N(x)-p,\quad q=\bar x y,\qquad l^2+N(q)=p^2.
\]
Here \(q\) is integral since \(q=N(x)+\bar x(y-x)\) and
\(D_4^*D_4\subset D_4\). Indeed integral coordinate units and
\(u\) preserve \(D_4\) on either side and span \(D_4^*\)
additively. These facts also give closure of \(D_4^*\) under
multiplication, using \(u^2=u-1\) and the signed coordinate
permutations by the eight units.

In a graph \(T=R_b\) of determinant \(-1\), one has \(q\equiv l b\)
modulo \(p\). When \(l=0\) this forces \(q=\pm p e\) on a
coordinate axis, so \(y=\pm x e\) and the block is exceptional.
Pure vectors are excluded. For \(0<|l|<p\), \(x\) is invertible
on reduction and \(b=q/l\) is forced, of norm \(-1\). This graph
is unmarked exactly when all four coordinates of \(q\) are
nonzero, since their absolute values are less than \(p\).

For each such \(l\) every integral \(q\) of norm \(p^2-l^2\)
has exactly 24 preimages. First, two preimages differ by a common
left multiplier \(a=x'x^{-1}\) of norm one, since
\(y=xq/(p+l)\). Both \((p+l)a=x'\bar x\) and
\((p-l)a=y'\bar y\) belong to \(D_4^*\). As the gcd divides two,
\(2a\in D_4^*\). Norm four elements there must be integral
(half-integral elements have odd norm), hence have entries
\((\pm2,0,0,0)\) up to permutation or four entries \(\pm1\).
Thus \(a\) is one of the 24 units, all of which preserve
diagonal glue acting simultaneously and act freely here.

For surjectivity put \(r=p+l,s=p-l\). The [E3 shell counts](LEHMER_E8_INCIDENCES.md#the-two-residue-types)
give \(192\sigma_1(r)\sigma_1(s)\) inputs when both are odd,
and \(576\sigma_1(r_{\rm odd})\sigma_1(s_{\rm odd})\) otherwise.
The odd parts are coprime. Jacobi's count used there gives exactly
one twenty-fourth as many representations of \(rs\) by four
squares in either case, since in the even case \(4\mid rs\).
This proves (10), with the second equality by permutation symmetry.
In particular \(|Z_p|=10[p(p^2-1)-(4p-6)n]\) by counting the
240 vectors on each remaining graph of determinant \(-1\).

### The size of the mean and the unresolved equality

The remaining counts are \(p(p-1)n^2-(8p-12)n\) and
\(p^2(p^2-1)-N_0\). Before the deletion the two nonproduct means
are both \(T_p/[p(p^2-1)]\). The change in denominator costs
\(O(p^{-7/2})\) in this term by Deligne and K1. The exceptional
sum divided by the remaining count is \(72/p^2+O(p^{-3})\)
in both cases. This proves (11).

Apply [Mangerel, Lemma 2.3, pp. 547–548](https://doi.org/10.1017/S0305004123000294)
over \(\mathbb Q\) to the cyclotomic extension of the fixed modulus,
with Frobenius the prescribed residue. The normalized level-one
eigenform \(\Delta\) of weight twelve has no CM. Otherwise all
unramified inert primes of an imaginary quadratic field would have
zero trace. They have density \(1/2\) by the quadratic character
and the prime number theorem for progressions, whereas a prime
zero requires \(p\equiv-1\bmod691\) by [the congruence in L2](LEHMER_ELLIPTIC_CYCLES.md),
a set of density \(1/690\). The lemma gives the stated distribution
for \(\tau(p)/(2p^{11/2})\). By (11) the scaled mean differs by
\(O(p^{-1/2})\), which preserves every interval density by
continuity. In particular the liminf and limsup are \(-1,1\)
even if the vertical varies with the prime.

**Open question (the five-square equality).**
Exclude
\[
           24\sum_{z\in Z_p}h(z_1/p)=-72n-E/2 .
\]
Equivalently in the adapted cover exclude \(R_0=-72pn-E_0\).
The leading \(p^2\) terms on the two sides of the five-square
test already agree by K2. In fact (9) removes every nonconstant
determinant test and (8) bounds the effect of changing the
vertical. Neither separates the common term in (7) from \(-72n\).
The distribution statement permits equality on a density-zero
set. Lehmer nonvanishing remains open.

## Exact controls

Run from the repository root with CPython 3.12.3, standard library only.

~~~sh
python3 research/arithmetic/check_lehmer_e8_exceptional.py
~~~

The [checker](check_lehmer_e8_exceptional.py) uses the doubled
[vector enumerator](check_lehmer_e8_pairs.py) and the [Gaussian
line normalization and octic](check_lehmer_e8_sharing.py).
At 23 it enumerates all \(23^4\) possible \(b\) and keeps norm
\(-1\). It enumerates the shell on the two sides with matched
glue, dividing by the 24 left units on the first vector. It
tests every graph for balanced inputs and solves for the unique
graph otherwise. The total is checked against the defining product
for \(\Delta\). The per-block test compares (1) with (3) at
each zero coordinate. It tests all 576 verticals by direct
images, checks both entries of (6) by the involution lists and
averages the losses.
A separate enumeration of \(Z_{23}\) tests (10).

The internal run found \(10080,1920,144\) graphs at determinant
\(-1\) with zero, one and two vanishing coordinates, respectively.
The values of \(p^4 E\), \(\min p^4 E_0\), \(\max p^4 E_0\) were
\(14361304320,13488382944,13901558112\). The 100800 five-square
points gave \(p^4 R_{-1}=-6321901824\). These finite checks supply
examples. The proofs above do not use extrapolation from them.
