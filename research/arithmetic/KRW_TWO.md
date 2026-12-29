# Strong eigenforms at two in level one

**Theorem KR1 (Finiteness).**
For every integer \(m\ge1\) the normalized
cuspidal level-one eigenforms of all weights give only finitely many
\(q\)-expansions modulo \(2^m\overline{\mathbb Z}_2\). This proves
[Kiming–Rustom–Wiese, Conjecture 1](https://arxiv.org/pdf/1408.3249#page=3)
for \(N=1,\ p=2\). Their equivalence relation \(v(x-y)>m-1\) is
weaker than the literal congruence \(v(x-y)\ge m\) used here.
Throughout \(v=v_2,\ v(2)=1\), with a fixed embedding in
\(\overline{\mathbb Q}_2\). No other tame level is asserted.

**Theorem KR2 (First full digits).**
In the [QF3](BUZZARD_FIELDS.md#an-iterated-merger)
family put
\[
 r_1=1,\quad r_{n+1}=r_n+2^{2r_n},\quad r=r_n,\quad
 t=3r+2-2e,\quad p=2r,\quad K=t+2^p u,\quad k=4K+2e
\]
for \(n\ge1,\ e=0,1\) and any positive odd \(u\). Here and below \(p\)
in a weight formula denotes depth. Take the orbit distinguished by
the simple iterated factor \(\mathcal Q^n(X+1)\) of QF3, of slope
\(6r+3-3e\). Its field \(L\) is unramified of degree \(2^n\).
For the involution \(\tau\) of \(L/\mathbb Q_2\),
\[
 \boxed{v(a_3-\tau a_3)=2r+7,\qquad v(a_5-\tau a_5)=2r+9.}       \tag{1}
\]
In each case the normalized difference reduces to **one**. In the
expansion \(\sum_{j\ge0}2^j[c_j]\) with Teichmüller representatives,
the first digit of full degree is at the indicated zero-based position.
Indeed \(\tau\) acts digit by digit, and its fixed field contains every
proper subfield. Both eigenvalues individually generate \(L\).
The first moduli exhibiting full degree are \(2^{2r+8}\) and \(2^{2r+10}\).

| \(n\) | degree | first position for \(a_3\) | first position for \(a_5\) |
|---:|---:|---:|---:|
| 1 | 2 | 9 | 11 |
| 2 | 4 | 17 | 19 |
| 3 | 8 | 2065 | 2067 |

Writing \(c_\ell=1+\ell^{k-1}\), the same orbit satisfies
\[
 a_3\equiv c_3+256\pmod{512},\qquad
 a_5\equiv c_5+1024\pmod{2048}.                                 \tag{2}
\]
For **every** \(n\), the first digit outside \(\mathbb F_2\) has degree
two and occurs at position 9 for \(a_3\) and 11 for \(a_5\).
For instance precision 10 detects a quadratic in \(a_3\) all the way
up the tower. A delay just for the last doubling would not imply KR1.

**Theorem KR3 (Precision nine).**
There are exactly 128 prime-to-two
systems modulo 512 in level one. The least strong weight bounds away
from two are 158 and, allowing cyclotomic twists, 128. These are the
two predictions for \(2^9\) in
[Rustom, Table 2](https://arxiv.org/pdf/2609.16750#page=60).
Here literal and valuative counting agree.

### Method and inputs

We change \(K\) slightly in an unramified quadratic extension.
The even-coefficient operator then splits integrally into blocks of
size at most one plus half the depth. Every odd Hecke operator preserves
these blocks. A resolvent estimate applied at *successive* depths
turns the linear size bound into finiteness. A single determinant
estimate at an arbitrarily large depth would lose too much precision.
For the exact digit we compare two eigenlines at the same
weight via a third line at a displaced weight. This avoids dividing
by the zero pairing between distinct eigenlines.

The unrestricted input is the internal block proof
[BC1, (2)–(17)](BUZZARD_CALEGARI.md), including the exterior cuts
(14a)–(14b), and for KR2 also the translated corners in QF3.
KR1 needs no finite calculation. It has a direct argument for all odd
coefficients below. For KR3 we use
[Rustom, Definition 2.2 and (2.3)](https://arxiv.org/pdf/2609.16750#page=12).
The completed algebra on divided congruences away from two is
topologically generated over \(\mathbb Z_2\) by \(T_3,T_5,[5]\), with
\([5]\) acting by \(5^k\). The passage from the full algebra is to set
\(U=0\) in the power series description in
[Rustom, Proposition 3.8(i) and Theorem 7.2(i)](https://arxiv.org/pdf/1710.00928#page=18)
at the unique residual system. Thus at fixed weight these two coefficients
already give the field of the odd coefficients. To recover \(a_2\)
one can also use the elementary observation that a level-one cusp
form supported on even powers of \(q\) is zero. Indeed translation by
\(1/2\) and inversion fix it under slash. Their product is elliptic of
infinite order (trace \(1/2\) is not an algebraic integer), so its
powers accumulate at the identity. In a disk coordinate about its
fixed point the weight-\(k\) differential \(f(z)(dz)^{k/2}\) would
have a rotation-invariant Taylor expansion, impossible for \(k>0\)
unless zero. Injectivity passes from the rational space to any
characteristic-zero extension by a finite full-rank minor.
This explains the field-generation observation independently of (1).

[Rustom, Theorem 1.4 and (4.3)](https://arxiv.org/pdf/2609.16750#page=7)
classifies the odd systems modulo 256 in the valuative sense.
[Niedbala Giraudin, Lemma 13](https://hexagonmath.org/pdf/2611.00035v1)
gives \(a_5\equiv c_5\bmod512\) by a period-polynomial certificate.
We use neither classification nor certificate as a proof input.

## Odd Hecke matrices

Use the forms \(F=\Delta(q^2)/\Delta(q),\ G=64F,\ B=E_4/(1+4G)\)
and \(A=E_6/(B(1-8G))\) from BC1. For integral \(K\) and \(1\le j<K\)
put \(f_j=B^K A^e G^j\). These form a basis of the level-two cusp
space of weight \(4K+2e\). For completeness, \(F\) has just one
simple pole, so is a coordinate on \(X_0(2)\). The form \(B\) has its
only zero at cusp zero, of order one. For \(e=1\), \(A\) has a simple
zero upstairs at the elliptic point of order two and no other zero,
by \(A^2=B(1+G)\) and the weight-two transformation there (the point
\((1+i)/2\) is fixed by the matrix with rows \((1,-1),(2,-1)\)).
A weight \(4K+2\) form vanishes there too. Dividing a cusp form by
\(B^K A^e\) therefore gives a polynomial in \(G\) of degree at most
\(K-1\), vanishing at infinity.

Let \(D_h(K)\) denote the matrix of \(T_h\), for odd \(h\ge1\),
in these coordinates with \(e\) fixed. We also use the **infinite**
matrix defined on all \(i,j\ge1\) by formal expansion
\[
 (D_h(Z))_{ij}=64^{j-i}[F^i]\,B^{-Z}A^{-e}
              T_h^{(4Z+2e)}(B^Z A^e F^j),                       \tag{3}
\]
where the coefficient is taken after changing variable from \(q\)
to \(F\). The Fourier formula at index \(n\) sums
\(d^{4Z+2e-1}a_{hn/d^2}\) over \(d\mid(h,n)\). For \(Z\) in the
integers of a finite unramified extension use binomial powers for
\(B^Z,(d^4)^Z\), with \(B,d^4\equiv1\bmod16\). All coefficient
extractions involve finite Fourier prefixes. As functions of \(Z\)
they are restricted power series (coefficients tending to zero),
initially with denominators allowed. Indeed the binomial denominators
cost at most \(v(s!)\) at order \(s\). The change of variable is
integral since \(F=q+\cdots\).

Write the row as \(i=j+d\), and use coordinates \(a=j,\ b=K-j\).
For fixed offset \(d\), denote the entry by \(H_d(a,b)\).
For \(a\ge\max(1,1-d),\ b\ge\max(1,1+d)\) integral, (3) gives
\(v(H_d)\ge-6d\). Fricke sends \(f_j\) to \((-1)^e f_{K-j}\)
and commutes with the odd operators, so \(H_d(a,b)=H_{-d}(b,a)\).
Here one can use the determinant-\(h\) Hecke representatives with
lower left entry even and upper left entry odd. Conjugation by
Fricke sends \(\left(\begin{smallmatrix}x&y\\2z&w\end{smallmatrix}\right)\)
to \(\left(\begin{smallmatrix}w&-z\\-2y&x\end{smallmatrix}\right)\),
preserving the set and normalizing the group. In particular
\(v(H_d)\ge6|d|\).

Let \(\Delta_a,\Delta_b\) be forward differences. On this quadrant
\[
 v(\Delta_a^r\Delta_b^s H_d)
 \ \ge\ \max(6|d|,\ 4s-6d,\ 4r+6d).                             \tag{4}
\]
In (3) a \(b\)-step increments only \(K\). Before the coefficient
summations it multiplies the product by \(B(q)^{-1}B(q')d_0^4\)
where \(q'\) denotes the input variable and \(d_0\) the summation
divisor. The multiplier minus one is divisible by 16. Taking \(s\)
differences inserts \((B(q)^{-1}B(q')d_0^4-1)^s\).
Taking differences in the other variable preserves the bound.
Fricke gives the last bound. The same proof applies after subtracting
\(1+h^{4K+2e-1}\) on the diagonal for prime \(h\).

Expand by Newton differences about any integral pair well inside
this quadrant, for example \((1+|d|,1+|d|)\). With the falling product
\((x)_{\underline r}=x(x-1)\cdots(x-r+1)\), the coefficient of the
two falling products in the translated variables is the difference
in (4) divided by \(r!s!\). Since the maximum is at least \(2(r+s)\),
the coefficients have valuation at least \(r+s+1\) for \(r+s>0\).
The series converges on the entire integral bidisc. It agrees with
(3) for fixed positive \(j,\ j+d\ge1\) and every integral \(Z\)
in the enlarged coefficient ring. Indeed on the original integer
grid this is finite Newton interpolation, extending down to every
admissible \(a,b\) by starting the expansion at
\((\max(1,1-d),\max(1,1+d))\) and using uniqueness on overlapping
grids. For each such \(j\) use the one-variable identity theorem in
\(b\), since ordinary integers have an accumulation point. The same
argument in each variable identifies the expansions at different origins.

Consequently, uniformly in \(h\), on the Banach space \(c_0\) of
sequences tending to zero with the supremum norm, we have
\[
 v(D_h(Z))\ge0,\qquad
 v(D_h(Z)-D_h(Z'))\ge v(Z-Z')+2.                               \tag{5}
\]
Matrix valuation means the infimum of entry valuations. For the first
bound include the constant term of (4). For the second, each nonconstant
falling product has integral divided difference. The entries tend
uniformly to zero as \(|d|\to\infty\), by first discarding \(r+s\)
large and then using \(6|d|\) in (4). This also proves that the matrices
map \(c_0\) to itself. For any fixed precision only finitely many of the
**whole functions** \(D_h\) occur modulo that precision. There are
finitely many offsets and difference coefficients to retain, all in
\(\mathbb Z_2\), for each of the two values of \(e\).

The matrix \(C(Z)\) of BC1 (2) represents extraction of even
coefficients in the same coordinates. The formula extends from integers
by the same identity theorem. We use \(C\) only for
\(Z=K+2^s\omega,\ s\ge1\), \(K\) an ordinary integer, \(\omega\) integral.
Then the \(N\) factors in a binomial numerator contain at least
\(\lfloor N/2\rfloor\) even factors. For \(j\le2i\), using
\(0\le N\le2i-j\) in the nonzero terms of BC1 (2), we get
\[
 v(C_{ij})\ge 2i+2j-1-\lceil(2i-j)/2\rceil .
\]
This tends to infinity with \(i+j\). All further columns in row
\(i\) vanish. On this domain \(C(Z)\) commutes
with every \(D_h(Z)\), directly by the Fourier formulas. Rows have
finite support since the input index for row \(i\) is at most \(hi\)
or \(2i\), respectively.

## Integral splitting after moving the weight

Let \(s\ge1\) be an integer and \(Z=K+2^s\omega\) with
\(\bar\omega\notin\mathbb F_2\) in a finite residue extension.
In particular \(v(Z-z)=\min(s,v(K-z))\) for every rational integer
\(z\). Use the BC1 hull at Gauss depth \(s\) about \(K\) on **all**
positive indices. Every block \(I\) has
\[
                         |I|\le 1+\lfloor s/2\rfloor            \tag{6}
\]
by BC1 (14a). The block factorization from BC1 (12) gives
\[
 C(Z)=\mathcal L\,D\,\mathcal R,\qquad
 D=\operatorname{diag}(B_I(Z)),\qquad
 \mathcal L,\mathcal R\equiv 1\bmod2 .
\]
Indeed the denominators of the rational functions in the triangular
factors, their unit triangular inverses and block products have only
integral linear roots or roots outside the integral disc, by BC1
(4)–(5). Their valuations equal the Gauss valuations. Numerators
can only improve. For the block determinant, the product of the
pivots, equality holds also for the numerator. Thus the minimum
entry valuation on \(B_I\) is at least its mean \(\mu_I\), while
\(v(\det B_I)=|I|\mu_I\). The extension is unramified, so the means
are integers and \(2^{-\mu_I}B_I\) is integrally invertible. They
increase strictly and tend to infinity by BC1 (11). The lower
triangular factor has columns tending to zero. For a jump of length
\(r\) in BC1 (5), the rising denominator costs at most
\(\sum_{j=1}^s\lceil r/2^j\rceil\le r+s\). The factor \(2^r/r!\) is integral
and the \(2r\) consecutive factors contribute at least \(r\) to the
valuation. The remaining \(r-1\) consecutive factors contribute at least
\(\lfloor(r-1)/2\rfloor\). Multiplication by the fixed inverse
inside a column block preserves decay. The upper factor has finite
columns. These are bounded automorphisms of \(c_0\) by the geometric
series, so the factorization is an operator identity.

Here is the integral similarity needed below. Conjugate first to
\((1+E)D\), \(v(E)\ge1\). Suppose the off-diagonal blocks of \(E\)
have valuation at least \(b\ge1\). With zero diagonal blocks put
\[
 X_{ij}=\begin{cases}
 E_{ij}&\mu_i>\mu_j,\\
 -D_i^{-1}E_{ij}D_j&\mu_i<\mu_j.
 \end{cases}
\]
Here \(i,j\) label blocks. Define \(Y\) blockwise by \(DX=YD\).
Both have valuation at least \(b\) and preserve \(c_0\), by the
strict order of the means and column decay of \(E\). In
\((1+X)^{-1}(1+E)(1+Y)\) the off-diagonal terms of order \(b\)
cancel, since \(E-X+Y\) is block diagonal modulo \(2^{b+1}\).
This is conjugation by \(1+X\) with the rightmost \(D\) kept fixed.
Iteration converges in operator norm. We get a similarity congruent
to the identity modulo two to a block diagonal operator with blocks
\((1+E_i)D_i,\ v(E_i)\ge1\). Every commuting bounded operator is
block diagonal in the same coordinates. An intertwining block between
two different means must vanish since multiplication by the two
normalized blocks preserves valuation and the two powers of two differ.
Thus (6) applies simultaneously to the odd operators. Only the
normalized reductions of the \(C\)-blocks, not their higher digits,
can be read directly from \(B_I\).

## Resolvents at successive radii

Fix odd \(h\) and a classical weight. Write \(T=D_h(K)\) and
\(T_s=D_h(K+2^s\omega)\) with \(\omega\) fixed in the unramified
quadratic extension and \(\bar\omega\notin\mathbb F_2\).
By (5), \(v(T-T_s)\ge s+2\). The approximation \(T_s\) is integrally
similar to a sum of integral matrices over this **fixed** extension,
of sizes bounded by (6). The similarities need not agree across \(s\).

Take an integral algebraic \(x\) and use the Gauss valuation on the
variable \(X-x\) with \(v(X-x)=j\). Work over the completed valued
rational function field, adjoining the constants in use first.
For a finite integral block of size \(d\), the inverse of \(X-M\)
has valuation at least zero at \(j=0\) by the monic determinant and
the adjugate. On going from \(j-1\) to \(j\) its valuation drops by
at most \(d\). Polynomial numerators can only improve, and the degree
\(d\) denominator valuation increases by at most \(d\), by taking a
minimizing term at the previous radius. Uniformly bounded inverses of
the blocks give an inverse on \(c_0\). Integral similarities with
integral inverse preserve this estimate at every radius.

Set \(c_j^*=2^j-1\). We claim
\[
 v((X-T)^{-1})\ge-c_j^*\quad\text{at radius }2^{-j}.           \tag{7}
\]
At \(j=0\) transfer the estimate from \(T_1\) by a geometric series.
At step \(j\ge1\) choose \(s=2c_{j-1}^*+1=2^j-1\). At the preceding
radius transfer (7) to \(T_s\), since \(s+2>c_{j-1}^*\). Move one
step on this block decomposition. The new loss is at most
\(1+\lfloor s/2\rfloor=2^{j-1}\), giving \(c_j^*\) in total.
Since \(s+2>c_j^*\), transfer back. Each transfer uses the same
elementary fact: if an inverse has norm at most \(2^c\), a perturbation
of valuation strictly greater than \(c\) leaves that bound valid.
There is no assertion of a bounded eigenbasis within a block.

Now take \(x=a_h\) of a classical level-one form. It really is an
eigenvalue of \(T\), by the finite level-two inclusion. For \(j=m\)
some block of \(T_{2^m-1}\) has a root \(\xi\) with \(v(x-\xi)\ge m\).
Otherwise every block determinant evaluated at \(x\) would have
exactly its radius-\(2^{-m}\) Gauss valuation, by factoring over
a splitting field. The adjugate can only improve on evaluation.
The uniform bound just proved for the approximant would therefore
give an inverse at \(x\), and transfer to \(x-T\), a contradiction.

Thus \(a_h\) is within literal precision \(m\) of an integral root of
a monic polynomial of degree at most \(2^{m-1}\) over the unramified
quadratic field. This gives finitely many residues. Indeed keep one
monic lift of each coefficient tuple of degree \(d\) modulo \(2^{md}\).
At a root of the original polynomial the lift has valuation at least
\(md\), so one of its \(d\) roots is within precision \(m\).
In particular **every odd coefficient** at precision \(m\) is represented
by an algebraic integer of local degree at most \(2^m\) over
\(\mathbb Q_2\). This works without a ramification bound on \(a_h\).

There are only finitely many functions \(D_h\) at precision \(m\)
by (4)–(5). Choose one odd index per function, including both parities
of the weight parameter. On a common eigenvector with supremum norm
one, congruent matrices give congruent eigenvalues. The finite product
of the sets for the chosen indices controls the whole odd system.
Equivalently one could use \(3,5\) and \(5^k\) by (2.3) of Rustom.

For \(T_2\) use the row estimate of
[QF1, (2) and its general proof](BUZZARD_FIELDS.md#isolating-the-actual-slope-polynomial)
in the classical basis scaled by \(16^j\): row \(i\) costs at least
\(4i-1\). Hence the coefficient of order \(j\) of the reciprocal
characteristic polynomial has valuation at least \(2j^2+j\).
If \(j>0\) roots have valuations below \(m\), the vertex after them
has height less than \(mj\), forcing \(2j+1<m\). Every conjugate of
any such root is counted, so these roots have bounded degree and the
same monic-lift argument applies. The rest vanish at this precision.
Finally \(2^{k-1}\) takes only finitely many residues and
\[
 a_{2^{b+1}}=a_2a_{2^b}-2^{k-1}a_{2^{b-1}}\quad(b\ge1),\qquad
 a_{2^b h}=a_{2^b}a_h\quad(h\text{ odd}).
\]
This proves KR1 for full expansions.

## The two normalized odd operators

For \(\ell=3,5\) put \(b_3=7,\ b_5=9\), and
\[
 S_\ell(Z)=2^{-b_\ell}(D_\ell(Z)-(1+\ell^{4Z+2e-1})\,1).
\]
The following more precise version of (5) is the only computational
input to (1). In the falling products of \(x=a-4,\ y=b-4\), the
entries of \(S_\ell\) have integral coefficients, and modulo four the
complete list is
\[
\begin{array}{c|l}
 d & (S_\ell)_{j+d,j}\\ \hline
 0 & Cxy+2x(y)_{\underline2}+2(x)_{\underline2}y\\
 -1 & 2(x)_{\underline3}+2e(x)_{\underline2}\\
 1 & 2(y)_{\underline3}+2e(y)_{\underline2}
\end{array}                                                     \tag{8}
\]
with \(C=1\) for \((\ell,e)=(3,1)\) and \(C=-1\) otherwise.
The table is coefficientwise, including at nonrational arguments.

Here are full bounds and a reproducible extraction. For \(r+s\ge10\)
the divided difference coefficients before normalization have valuation
at least \(r+s+1\ge11\). For \(r+s<10,\ |d|\ge4\), use \(6|d|\)
minus \(v(r!s!)\). For the rest retain exactly those triples satisfying
\[
 \max(6|d|,4r+6d,4s-6d)-v(r!s!)<b_\ell+2.
\]
There are 23 for 3 and 43 for 5 per \(e\). At each
\(0\le i\le r,\ 0\le j'\le s\), set \(K=8+i+j'\) and column \(j=4+i\).
Form the first \(K-1\) coefficient rows of the basis
\(B^K A^e F^j\) and of its Hecke images using terms through
\(q^{5(K-1)}\). Solve the unit triangular system, take row \(j+d\)
and subtract \(c_\ell\) on the diagonal. Sum with weights
\((-1)^{r+s-i-j'}\binom ri\binom s{j'}\), multiply by
\(2^{-6d-b_\ell}/(r!s!)\), check integrality and reduce modulo four.
The [checker](check_krw_two.py) verifies the exact list (8).
For instance the diagonal \(xy\) coefficient uses just the four
entries at \((4,4),(4,5),(5,4),(5,5)\) with signs \(+,-,-,+\).

Two consequences will be used. At ordinary integer weights
\[
 S_\ell(K)\equiv\operatorname{diag}(Cj(K-j))\pmod4.              \tag{9}
\]
Every product of two consecutive integers is even. For any two
distinct integral parameters in an unramified extension,
\[
 \frac{S_\ell(Z)-S_\ell(Z')}{Z-Z'}
      \equiv P:=\operatorname{diag}(j\bmod2)\pmod2.              \tag{10}
\]
For (10) the division precedes reduction. All coefficients except
that of \(xy\) are even, and \(a=j\) stays fixed. The integral tails
converge also after divided differences by (4).

## Comparing the last two branches

Put \(a=r+1-e,\ b=a+r,\ I=[a,b]\), \(s_*=2t-1+e\).
Write \(\beta\) for a root of \(\mathcal Q^{n-1}(X+1)\), taking
\(\beta=1\) for \(n=1\). Choose \(x\) with \(x+x^{-1}=\beta\).
The involution in (1) interchanges \(x,x^{-1}\) by
[QF3, (10) and the trace induction](BUZZARD_FIELDS.md#doubling-a-simple-factor).
We use \(M_{n-1}\) and \(M_n\) as in QF3 (8), with \(M_0=(1)\).

For a parameter \(Z=t+2^p w\), \(\bar w=\eta\ne0,1\), the block
\(I\) in the integral splitting has mean \(s_*\) and normalized reduction
\[
 M(\eta)=J_{r+1}+
         \begin{pmatrix}\eta M_{n-1}&0\\0&0\end{pmatrix}.        \tag{11}
\]
Here is the extension of QF3 needed at this point. Through depth \(p\)
the hull depends just on the disc about \(t\), and its first pivot
has only one factor varying there, \(Z-t\), by QF3 (7) and the
valuation list following (8). Thus \(2^{-s_*}D_a(Z)\) reduces to
\(\eta\) by BC1 (10). For \(H_I=B_I/D_a\), subtract the simple
polar term at \(t\) as in QF3. The remainder outside the previous
corner has strictly positive Gauss valuation just below depth \(p\)
and is regular there, hence reduces to zero at \(Z\). The polar
term reduces to \(\eta^{-1}J\). Inside the previous corner the
reversal vanishes, and for \(n>1\) the offset from its center is
\(2^{2r_{n-1}}+2^p w\), with normalized residue one. Recursing
on the translated corner gives \(M_{n-1}\), starting with the
singleton 1. All estimates use only the specified valuations and
residues. Multiplying back by the first pivot gives (11).

At the classical weight \(K\) the two normalized \(T_2\) eigenvalues
in question reduce to \(x,x^{-1}\) and the block reduction is
\(M(1)\). More precisely the corresponding right eigenvectors, made
primitive in the scaled classical basis \(64^j\Delta^j E_4^{K-3j-e}E_6^e\),
reduce to vectors supported on \(I\) in the \(f_j\) coordinates.
To see this use the last factorization in BC1. In coordinates where
the matrix is \((1+E)D\), \(E\equiv0\bmod2\), move \(1+E\) to the
right by inversion in the eigenvector equation. On blocks of smaller
mean multiply by the block inverse, and on blocks of larger mean
divide by the eigenvalue. Both give zero reduction outside \(I\).
On \(I\) one gets exactly the normalized residue equation. The
conjugation and the padded classical basis change are identity inclusions
modulo two. These classical vectors are eigenvectors of \(S_\ell(K)\)
by commutation of the classical Hecke operators and simplicity.
No identification of \(T_2\) with \(U\) at classical weight is required.

Take a \(\beta\)-eigenvector \(v_0\) of \(M_{n-1}\) over the residue
field. Since the matrix is symmetric and the eigenvalue simple,
\(v_0^{\mathsf T}v_0\ne0\): otherwise the vector belongs to the image
of \(M_{n-1}-\beta\), giving a generalized eigenvector. Reverse the
last \(\dim M_{n-1}\) coordinates of \(I\). For
\(z+z^{-1}=\eta\beta\), \(z\ne0,1\), the eigenvector of (11) is
\[
                     u_z=(v_0,0,z^{-1}v_0).
\]
This eigenvalue is simple by the Schur complement of QF3 (10)
with \(M_{n-1}\) multiplied by \(\eta\). A nonempty middle reversal has
only eigenvalue one, and \(1+z^{-2}\ne0\) at the chosen \(z\). The formula also applies to \(u_x,u_{x^{-1}}\)
at \(\eta=1\).

Choose one auxiliary \(z\) in a finite residue extension outside
\(\{0,1,x,x^{-1}\}\) and lift \(w\) with residue
\(\eta=(z+z^{-1})/\beta\ne0,1\). Use a common unramified extension for
all these operations. At \(Z\), Hensel lift the simple root \(z\)
on the normalized block and take a primitive left eigenvector.
It is a left eigenvector for \(S_\ell(Z)\) as well, since these
operators preserve the block and commute there. Extend it by zero
and undo the integral similarity. The resulting bounded row
\(\lambda_z\) has reduction proportional to \(u_z^{\mathsf T}\)
in the original coordinates by symmetry of (11). Write \(s_z\)
for its \(S_\ell\)-eigenvalue. For \(q=x,x^{-1}\) use classical right
vectors \(v_q\) as above, with eigenvalues \(s_q\) for \(S_\ell(K)\).
Normalize the residue vectors to be exactly the displayed ones.

Let \(A_0\) be the ratio of \(v_0^{\mathsf T}P_{\rm left}v_0\)
to \(v_0^{\mathsf T}v_0\), using the parity matrix on the first corner.
On the reversed last corner the ratio is \(B_0=1+A_0\) since
\(t=a+b\) is odd. The pairing \(\lambda_z v_q\) is a unit since
\(1+(zq)^{-1}\ne0\). Subtracting the two eigenvalue equations gives
\[
 \frac{s_q-s_z}{K-Z}
  =\frac{\lambda_z((S_\ell(K)-S_\ell(Z))/(K-Z))v_q}
         {\lambda_z v_q}
  \equiv\frac{A_0+B_0/(zq)}{1+1/(zq)}\pmod2.                  \tag{12}
\]
Since \((K-Z)/2^p\) reduces to
\(1+\eta=(q+z)(1+1/(zq))/\beta\), we have
\[
 \overline{(s_q-s_z)/2^p}
       =\big(A_0(q+z)+B_0(q^{-1}+z^{-1})\big)/\beta.
\]
Subtract the formulas for \(x,x^{-1}\). The result is
\((A_0+B_0)(x+x^{-1})/\beta=1\). The two classical
lines are exchanged by \(\tau\) since their simple roots lift uniquely.
Their scalar shifts are equal, so restoring \(2^{b_\ell}\) proves (1).

Finally \(M_{n-1}\) has a nonzero first coordinate on this simple
line, by the same two-corner recursion from \(M_0\). Thus (9)
on row \(a\) gives (2), because \(r\equiv1\bmod4\) and
\(a(K-a)\equiv2\bmod4\) for both \(e\).
To see the first quadratic digit, use row \(a\) again. The ratio of
residue coordinates at \(a+1,a\) is \(\gamma^{-1}\), where \(\gamma\)
is the primitive cube root at the bottom of the recursion. Each
two-corner step retains the previous left vector, with starting
vector \((1,\gamma^{-1})\). The coordinate at \(a-1\), if present,
vanishes modulo two. For ordinary parameters the terms at distance
at least two in \(S_\ell\) vanish modulo eight by (4), since
\(12-b_\ell\ge3\). Both adjacent entries vanish modulo four by (9).
Thus the eigenvalue of \(S_\ell(K)\) modulo eight is the diagonal
entry at \(a\) plus the upper adjacent entry times a lift of
\(\gamma^{-1}\). At \(n=1,u=1\) this upper entry must be \(4\bmod8\)
by (1), since otherwise the eigenvalue would be rational modulo eight.
For fixed \(e\) it stays \(4\bmod8\): the pair
\((a+1,K-a-1)\) stays constant modulo four, and **every** falling
coefficient for \(d=-1\) is even by (8). Therefore the first
nonrational digit of \(a_\ell\) is at \(b_\ell+2\) and belongs to
\(\mathbb F_4\setminus\mathbb F_2\). This finishes KR2.

## All odd systems modulo 512

Put \(D=\lfloor(K-e)/3\rfloor\). For classical eigenforms of weight
\(k=4K+2e\) the exact set of signatures is
\[
 \left(k\bmod128,\
 c_3+128(2e-1)j(K-j)\bmod512,\ c_5\bmod512\right),
 \qquad 1\le j\le D.                                             \tag{13}
\]
Indeed the scaled classical inclusion in BC1 has columns
\(G^j(1+4G)^{K-3j-e}(1-8G)^e\), so its top square is the identity
modulo four and the rest zero modulo four. Thus (9) restricts to
the displayed diagonal on the classical lattice. A unit coordinate
of a primitive eigenvector gives a listed value. Conversely when
\(K\) is even the two possible residues of \(j(K-j)\) are \(0,K-1\)
modulo four and differ modulo two. Every value on the diagonal occurs
among the eigenvalues, by reducing the characteristic polynomial
modulo two. When \(K\) is odd first divide the integral matrix
\(S_3(K)\) on this lattice by two, since the two possibilities are
\(0,2\). The identical argument applies. The classical operators
have a simultaneous eigenbasis. For \(T_5\), (8) already suffices.

Agreement of signatures gives equality of all odd coefficients by
(2.3) of Rustom: \(5\) has order 128 modulo 512, and for comparing
two systems we can take a common finite coefficient ring modulo 512.
Necessity follows even without the weight operator, from
\(a_3^2-a_9=3^{k-1}\) and the order 128 of 3. All signatures consist
of rational integers modulo 512, so a change of signature is visible
also in the valuative sense. For large \(K\) there are two choices
per even weight class modulo 128, realized already with \(j\le3\).
This gives 128 in total.

### Twisting and sharpness

A twist by \(i\) multiplies the coefficient of odd index \(n\) by
\(n^i\). For use with the completed algebra we justify that the
twisted signature really defines a character with weight \(k+2i\)
at this precision. It suffices to take integers \(i\ge0\), since the
exponent is periodic modulo 128 on odd indices.

Here are elementary details of the weight approximation. Say that a
series has approximating weight \(w\) if for every \(b\) it agrees
modulo \(2^b\) with an integral classical level-one form of weight
\(w'\equiv w\bmod 2^b\). We may demand arbitrarily large weights
by multiplying by powers of \(E_4^{2^b}\equiv1\bmod2^b\). This
also aligns sums of the same weight for \(b\ge2\). Products add
weights and we can take limits at the same weight. In particular
\(E_4^{-1}\) has approximating weight \(-4\). Then \(F\) has weight
zero in this sense: iterate \(F=(\Delta/E_4^3)(1+256F)^3\)
starting at zero, using the identity in
[M3](MAEDA_PERIOD_ORDERS.md#the-odd-coefficient-matrix).
Consequently \(B,A\) have weights 4 and 2, using geometric series
for \(1/(1+4G),1/(1-8G)\) and \(1/B=(1+4G)/E_4\).

Write \(Vf=f(q^2)\). Fricke gives
\(VE_4=B(1+G/4),\ VE_6=BA(1-G/8)\), and \(V\Delta=\Delta F\).
Thus \(V\) preserves approximating weight: apply these identities
to the classical approximants, which are integral polynomials in
\(E_4,E_6,\Delta\) by the unit triangular basis including \(j=0\).
Here \(G/4=16F,\ G/8=8F\). Also
\(2VE_2-E_2=\theta F/F=A\), where \(\theta=q\,d/dq\).
The first identity follows from the product for \(\Delta\), and
the logarithmic derivative is holomorphic of weight two at level two
with constant term one. Its ratio to \(A\) is holomorphic also at
the elliptic point by the same forced zero as before, hence constant.
It follows that \(E_2=-\sum_{b\ge0}2^b V^b A\) has approximating
weight two. The classical Serre derivative
\(\theta f-(k/12)E_2 f\) is modular of weight \(k+2\), by logarithmic
differentiation of the transformation of \(\Delta\). Approximating
\(E_2\) two bits more accurately accounts for 12, and multiplying the
derivative by the requisite power of \(E_4\) aligns the two weights
also to this higher precision. Their sum has integral coefficients
since it approximates \(\theta f\). For cusp forms both summands are
cuspidal. Applying this to successive approximants proves the required
weight shift for \(\theta^i f\).

In such an approximating weight at precision 512 the Fourier formula
for every odd \(T_h\) gives the eigenvalue \(h^i a_h\): the weight
shift supplies the divisor factor \(d^{2i}\) cancelling \(d^{-2i}\)
from the coefficient index. The reduction is normalized, hence gives
a character of the prime-to-two algebra (restrict to that weight on
the integral lattice and then reduce). Thus comparing twists amounts
exactly to the operation
\[
            (k,a,b)\longmapsto (k+2i,3^i a,5^i b)               \tag{14}
\]
in the three residue rings of (13).

To check sharpness enumerate even \(12\le k\le158\) using (13)
and \(0\le i<128\) in (14). Without twists the union through 156
misses just \((30,404,86)\), and through 158 it has size 128.
With twists intersect the union with the 128 target systems.
The missing list through 126 is
\[
       (0,172,206),\ (0,300,206),\ (2,4,6),\ (2,388,6).
\]
Through 128 it is empty. The enumeration is in the same checker.
This proves KR3. The bounds concern only odd indices.

## Replay and scope

Run from the root with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python -B research/arithmetic/check_krw_two.py
~~~

The internal run passed (8), rejected a unit error on the diagonal,
and checked the two sharp bounds. As a separate control the last
routine starts over in the unscaled level-one Fourier basis. It gives

| \(k\) | \(a_3\bmod512\) | \(a_5\bmod512\) | involution valuations |
|---:|---:|---:|:---:|
| 30 | 148 | 86 | 9, 11 |
| 36 | 156 | 510 | 9, 11 |
| 4158 | 20 | 470 | 17, 19 |
| 4164 | 28 | 382 | 17, 19 |

For this control use \(A=T_2,\ H=T_{2\ell}=A T_\ell\) and
\[
 f(X,Y)=2^{-sm-y}\det(2^s X\,1-A-YH)
\]
on the leading square of size \(m=\min(D,20)\), with \(s=s_*\)
and \(y=0,-6,-80,-110\) in table order. For the full determinant use
\(D\) in place of \(m\). The first two squares are full. On the other
two, both \(A,H\) obey the \(4i-1\) row bound in the \(16^j\) basis.
Indeed \(T_\ell\) is integral there: in the \(64^j\) basis its entries
cost at least \(2|i-j|\), by the integer bound \(6|i-j|\) in (4)
and the scaled classical inclusion and inverse top square, whose
lower triangular entries cost at least \(2(i-j)\). Changing scale
loses at most \(2|i-j|\). Hence [QF1, (4)](BUZZARD_FIELDS.md#isolating-the-actual-slope-polynomial)
bounds even the terms linear in \(Y\) omitted from the full determinant
by at least 21 bits after normalization and padding by \(X^{D-m}\).

In the unramified ring defined by \(\Phi_3\) or \(\Phi_5\), lift the
simple root of \(f(X,0)\) reducing to the cyclotomic generator. At
this unit \(x\), the eigenvalue is
\(-f_Y(x,0)/(x f_X(x,0))\) modulo \(2^{21}\). This follows by
simultaneous diagonalization of the full matrices and differentiation
of the factor \(X-x(1+Ya_\ell)\). Padding cancels and the denominator
is a unit. The checker uses the adjugate expansion, so with
\(\det(1-ZA)=\sum c_j Z^j\) the numerator coefficient at order
\(i+1\) before scaling is \(\sum_{j=0}^i c_j\operatorname{tr}(A^{i-j}H)\).
The involution raises the cyclotomic generator to \(2^{[L:\mathbb Q_2]/2}\).
This tests (1) and the first quadratic digit by a second method
on the four inputs only. The three BC1 checks and the QF2 factor
checker linked from the respective notes also passed internally. No independent replay, formalization, external review
or novelty assessment is claimed. Review should check the uniform
difference bounds, the two inverse transfers in (7), the translated
corner for nonrational parameters and the paired comparisons (12).
