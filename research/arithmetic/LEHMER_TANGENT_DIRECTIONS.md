# Tangent directions and a smaller test for prime cancellation

In the [two supersingular families](LEHMER_SUPERSINGULAR_INTERSECTIONS.md)
each elliptic map picks out a line in a six-dimensional space over
\(\mathbb F_4\). Exact cancellation in S4 would force **perfectly equal
multiplicities in all 1365 directions on each family**. The first
result below shows why looking at more directions by itself does not
help. All deviations from the common value measure the same integer.

There is more information inside one direction. Count only the maps
in the split family with columns
\[
             (x,Fy,0\,;\,0,0,0),\qquad \partial x=\partial y=1 .
\]
Here \(F\) is Frobenius on the fixed supersingular elliptic curve
and the entries are endomorphisms. At an odd prime these maps are
embedded. Write \(K_p\) for the number of their branches. For
\(p\equiv-1\bmod 2^{14}\), cancellation requires
\[
           \frac{K_p}{128}+3\frac{p+1}{2^{14}}\equiv0\pmod8.      \tag{1}
\]
The two quotients are integers. The test only needs a positive sum
of products of ordinary divisor sums, reduced modulo 128.

The proof of (1) uses the geometry and an integral modular-form
congruence for positive counts. It requires no input about a cusp
coefficient. A separate distribution argument using the Galois image
of the discriminant form shows that (1) **fails for seven eighths**
of the primes left by the moduli 691 and \(2^{14}\), in relative
natural density. It holds on a positive-density set even if one
prescribes more digits of the prime. The uniform inequality remains open.

## Multiplicity in each direction

Use S1–S2, in particular their orbit convention for maps to a
level-marked target. In a family \(C\), let \(m_C(n,L)\) count the
unmarked branches of positive odd degree \(n\) with
\(\mathbb F_4\partial v=L\). Here "unmarked" drops the auxiliary
torsion subgroup of S1, keeping the target level. The branch over
the Grassmannian is the locus of Lagrangians containing \(L\).
Thus the multiplicity counts copies of the same closed subscheme.
Each copy has excess integral four. Write
\[
 T_n=\mathcal T(Z_n),\quad f=R_3(q)-R_3(q^2),\quad
 R_j(q)=\sum_{d\ge1}\sigma_j(d)q^d,\qquad M_n=512[q^n]f^3 .
\]
In particular \(135 T_n=L_n-480J_n\) in the notation of S4.

**Theorem D1 (Direction counts).**
For every positive odd \(n\),
\[
                   m_C(n,L)=M_n+e_C(L)T_n .                     \tag{2}
\]
The exceptional directions with \(e_C(L)\ne0\) are precisely those
present in degree one.

| Family | Exceptional lines in the coordinates of S1 | Number | \(e_C\) there |
|---|---|---:|---:|
| Split | Inside one of the three coordinate planes \((x_i,y_i)\) | 15 | 2 |
| Hexacode | In the \(y\)-space, the columns of \((\bar D_H\mid I_3)\) up to scalar | 6 | 1 |

Consequently \(T_n=0\) is equivalent to uniformity already on either
one of the families. At a prime the multiplicity of **embedded**
branches is \(M_p+e_C(L)(T_p-p-1)\). Indeed the \(p+1\)
precompositions of each degree-one branch have nonzero differential
and preserve its direction. Thus uniformity of the full counts
would leave a deficit of \(e_C(L)(p+1)\) among the embedded counts.

### Counting a fixed differential

For a fixed nonzero vector \((\xi,\eta)\) on \(L\), the number of
columns with this exact differential is eight times \(m_C(n,L)\).
The 24 automorphisms act freely on columns and their derivatives
run over the three nonzero scalars eight times each. There are
\((4^6-1)/3=1365\) lines.

Write \(A=A_0(q), B=B_1(q)\) as in S2, and
\[
 a=A_0(q^2),\quad b=B_1(q^2),\quad G=R_3(q^2),\quad H=R_3(q^4),
 \quad U=\sum_{d\ {\rm odd}>0}\sigma_3(d)q^d,\quad E=1+240G .
\]
Here \(E\) denotes a series. From S2, S3 and the odd part of
\(A^2=(a+3b)^2\) one has
\[
 A=a+3b,\quad B^2=64f,\quad ab=8U,\quad
 a^2+3b^2=E,\quad b^2=64(G-H),\quad A^2-B^2=E-16f .             \tag{3}
\]
The following identities use only the divisor identities of S3–S4.
A subscript \({\rm o}\) means taking odd powers.
\[
 \begin{split}
 f_{\rm o}=U,\qquad f-U=8(G-H),\qquad
 (f^2)_{\rm o}=16U(G-H),\\
 (f^3)_{\rm o}=U(G-H)E,\qquad (f^2(E-16f))_{\rm o}=0,\\
 W=f(E-16f)^2,\quad T_n=[q^n]W,\qquad
 W_{\rm o}=U E(a^2-b^2).                                      \tag{4}
 \end{split}
\]
Indeed \(U^2=(G-H)(1+48G+192H)\) by S4. Substitute in the cube
and then the square.

We need one digit beyond the derivative for each entry of the
column \(uv\) of S1. Given a fixed nonzero residue in \(O/FO\),
endomorphisms of each given norm are distributed equally over its
four lifts modulo \(2O=F^2O\). In fact the eight automorphisms of
derivative one give four distinct residues modulo \(2O\), with just
opposites identified. If two distinct automorphisms differ by
\(2z\), the norm of the difference is at least four, and
\[
     N(\alpha-\beta)+N(\alpha+\beta)=2N(\alpha)+2N(\beta)=4
\]
by expanding the adjoint products. Thus they are opposites.
Multiplication by those automorphisms permutes the four lifts
transitively, since an endomorphism of odd norm is invertible
modulo \(2O\) by its adjoint. The four lifts exist because
\(FO/F^2O\simeq O/FO\) additively.

Lift \(\xi\) to \(x_0\) coordinatewise, choosing zero at zero, and
write
\[
       uv=(x_0,\widetilde D x_0)+F(r,s).
\]
In these coordinates the fixed second differential is the constraint
\[
                       \partial s-\bar D\,\partial r=\eta .      \tag{5}
\]
This follows from \(F\widetilde D^{(2)}=\widetilde D F\).
Every coordinate where \((\xi,D\xi)\) is nonzero has series \(B/4\)
for **each** allowed correction residue. At zero coordinates the
series are \(a\) for zero correction and \(b\) for each other
correction, after a translation of the correction digit if the chosen
lift in that coordinate is nonzero. When \(\xi=0\) there is no
translation.

### The two distributions

For the split family, group into three coordinate pairs. At
\((\xi_i,\eta_i)=(0,0)\) a pair contributes \(a^2+3b^2=E\).
At \(\xi_i=0,\eta_i\ne0\) it gives \(2ab+2b^2=16f\), and at
\(\xi_i\ne0\) the four choices in (5) give \(B^2/4=16f\).
With \(h\) nonzero pairs the count is
\[
                  \tfrac18[q^n](16f)^h E^{3-h}.
\]
For \(h=2,3\) this is \(M_n\) by (4). For \(h=1\) subtract
\(512 f^3\) from \(2fE^2\) and take odd parts to get \(2W_{\rm o}\).
Each of the three planes has five lines.

For the hexacode, any three columns of \((\bar D_H\mid I_3)\)
are independent. Otherwise its kernel, the graph of \(\bar D_H\),
would have a nonzero word of weight at most three, excluded in S2.
If \(\xi\ne0\) the word \((\xi,D_H\xi)\) has weight \(w=4\) or
6. Its support therefore supplies all three constraints of (5)
uniformly, irrespective of the zero-coordinate digits. The series
for this vector, including division by eight, is
\[
                         B^w A^{6-w}/512 .
\]
For \(w=6\) this gives \(M_n\), and for \(w=4\) the difference
vanishes on odd powers by \(B^4(A^2-B^2)=4096 f^2(E-16f)\).

Suppose \(\xi=0,\eta\ne0\). The 64 correction words form a nonzero
coset of the Hermitian self-dual code \(C'=\ker(\bar D_H\mid I_3)\).
Only odd weights contribute to odd powers. There are 32 odd words.
Indeed on a coset \(z+C'\) the weight modulo two is
\[
             {\rm wt}(z)+\operatorname{Tr}_{4/2}\langle z,c\rangle
             \quad(c\in C')
\]
with a nonzero linear functional by self-duality. This functional
factors through one coordinate precisely when the coset contains
a word supported there. This uses the nondegenerate field trace
pairing, surjectivity of each coordinate, and the fact that the
annihilator of the code for the trace pairing is the code itself.
There is at most one such word by minimum distance four. Write
\(t=0,1\) for its absence or presence.

On the odd half each ordinary coordinate is nonzero 24 times by
uniform projection. In the exceptional coordinate use a representative
\(z\) of weight one. Its entry \(u\ne0\) is replaced by \(u+c_i\)
with \(\operatorname{Tr}_{4/2}(\bar u c_i)=0\), hence \(c_i=0,u\)
equally often. That coordinate is nonzero 16 times. The total weight
is \(144-8t\). Solving for the numbers of weights \(1,3,5\) gives
\((t,8+2t,24-3t)\). Thus the series divided by eight is
\[
 ab^3(a^2+3b^2)+\tfrac t8 ab(a^2-b^2)(a^2+3b^2).
\]
By (3)–(4) this contributes \(M_n+tT_n\). The six possible
single-coordinate supports give the six distinct column lines.
This proves D1.

The conclusion includes the entire unlabelled incidence over the
Grassmannian in S1. If \(T_n=0\), a symplectic identification over
\(\mathbb F_4\) matches the two multisets of closed loci, and each
locus has the same excess class. Indeed the pairings are defined
over \(\mathbb F_4\) by the chosen lifts, and the height-one coordinate
identifications can be chosen over the prime field. This comparison
forgets the maps on each copy. Keeping track of them is important
in the next step.

## A subset of one exceptional direction

Put
\[
 V(q)=\sum_{d\ {\rm odd}>0}\sigma_1(d)q^d,\qquad
 g_n=[q^n]V(q)V(q^4)
     =\sum_{\substack{a+4b=n\\a,b>0\ {\rm odd}}}\sigma_1(a)\sigma_1(b).
\]
In the split family the columns at the beginning of the note give
\(uv=(x,Fy,0,x,Fy,0)\), so their degree is \(N(x)+4N(y)\).
The displayed derivative conditions specify representatives within
a branch. Precomposition preserving both derivatives is precisely
the subgroup of eight automorphisms of derivative one, acting freely.
By S2 the number of such representatives at fixed norms \(a,b\)
is \(64\sigma_1(a)\sigma_1(b)\). Hence
\[
                              K_n=8g_n .                         \tag{6}
\]
Every such branch lies in the same split exceptional direction. At
degree one the two branches in that direction have zero second
\(x\)-coordinate, since the nonzero first coordinate already uses
at least two units of norm in \(uv\) (its two entries in the first
pair have nonzero residue). Precomposition preserves the zero
coordinate. Thus every branch counted by (6) at prime degree is
embedded by the prime decomposition in S2.

**Theorem D2 (Three further bits from embedded branches).**
For primes \(p\equiv-1\bmod512\), a zero of \(T_p\) requires
\(p\equiv-1\bmod2^{14}\). In this last progression \(128\mid K_p\)
and
\[
 \frac{T_p}{2^{14}}\equiv 3\frac{p+1}{2^{14}}
                      +\frac{K_p}{128}\pmod8 .                 \tag{7}
\]
In particular a failure of (1) excludes exact cancellation. It is
enough to count the two endomorphisms in (6). The result is sharp
as a test of \(T_p\) modulo \(2^{17}\), with no implication that
passing it gives an actual zero.

### Integral congruences for the common count

Write \(F_n=[q^n]f^3=M_n/512\), \(s_n=\sigma_{11}(n)\).
The needed identities are
\[
 T_n+176896 F_n=s_n \qquad(n>0\text{ odd}),                    \tag{8}
\]
and, for positive \(n\equiv7\bmod8\),
\[
 \begin{aligned}
 2g_n+s_n&\equiv0\pmod{32},\\
 4F_n-80g_n-191s_n&\equiv0\pmod{2048}.
 \end{aligned}                                                   \tag{9}
\]
The coefficient \(176896=256\cdot691\) also occurs in the classical
formula for 24 triangular numbers in [Ono–Robins–Wahl, Theorems 5, 8
and Corollary 4](https://uva.theopenscholar.com/files/ken-ono/files/006_8.pdf).
In their notation \(F_n=\delta_{24}(n-3)\) for \(n\ge3\), since
\(f=q(\sum_{i\ge0}q^{i(i+1)/2})^8\) by the eight-triangular-number
formula. Their connection to the Leech lattice concerns the total
number of representations. Here \(512F_n\) is the multiplicity at
each ordinary direction in D1. We prove (8)–(9) directly without
using any identity for Ramanujan coefficients.

Use [Stein, Definition 2.8, (5.3.1), Theorems 5.8 and 9.18](https://www.wstein.org/msri06/refs/stein-book-on-modular-forms.pdf).
Normalize the level-one Eisenstein series to constant one, so
\(E_4=1+240R_3\), \(E_8=1+480R_7\) and
\(E_{12}=1+(65520/691)R_{11}\). The two series
\[
 f=\frac{E_4(q)-E_4(q^2)}{240},\qquad
 E-16f=\frac{16E_4(q^2)-E_4(q)}{15}
\]
have weight four on \(\Gamma_0(2)\). Also
\(V=R_1(q)-3R_1(q^2)+2R_1(q^4)\) has weight two on
\(\Gamma_0(4)\), by subtracting the dilate by two of the holomorphic
weight-two combination at level two. Thus \(V(q)V(q^4)\) has
weight four at level 16. All characters are trivial.

Projection to odd powers of a level-two form gives level dividing four.
Projection to powers \(7\bmod8\) of a level dividing 16 gives level
dividing 64. Indeed use the finite translation average with shifts
\(r/h\) and additive character weights for \(h=2,8\), respectively.
Conjugating a matrix with entries \(a,b,c,d\) by translation changes
the upper right entry to \(b+(d-a)r/h-cr^2/h^2\), and leaves \(c\)
fixed. For \(h^2\mid c\) one has \(a\equiv d\bmod h\) since all
units square to one there. The diagonal entries remain integral.
Holomorphy at cusps is preserved since rational translations send
rational cusps to rational cusps and, in cusp coordinates, act by
an affine map of positive slope.

For (8) project
\[
 W+176896 f^3-\tfrac{691}{65520}E_{12}
\]
to odd powers. This gives an integral weight-twelve form at level
four. Its coefficients through six vanish, as seen from
\((T_n,F_n)=(1,0),(252,1),(4830,276)\) at \(n=1,3,5\).
For (9) replace \(s_n\) by the coefficients of
\((691/65520)E_{12}\) and \(g_n\) by those of
\(V(q)V(q^4)E_8(q^8)\) before projecting to \(7\bmod8\).
These give integral weight-twelve forms at level 64. The latter
replacement changes \(g_n\) on this progression by multiples of
128. In fact \(4\mid g_n\) there, since \(a\equiv3\bmod8\)
and the divisors of \(a\) pair to sums divisible by four. The
positive coefficients of the dilated Eisenstein series are multiples
of 32. The changes multiplied by 2 and 80 therefore disappear in
their respective congruences.

For \(\Gamma_0(2^r)\) the index is \(3\cdot2^{r-1}\), by counting
primitive pairs modulo \(2^r\) up to units. Hence the weight-twelve
Sturm bounds are 6 and 96. Use the prime-ideal theorem at 2, then
divide the entire integral form by two and repeat. This works to
arbitrary depth for the exact identity, and to depths five and eleven
for the congruences. The following is the complete nonautomatic
table through 96, computed by the defining divisor sums.

| \(n\) | \(F_n\bmod512\) | \(g_n\bmod128\) | \(s_n\bmod2048\) |
|---:|---:|---:|---:|
| 7 | 426 | 4 | 1176 |
| 15 | 142 | 28 | 1160 |
| 23 | 478 | 92 | 840 |
| 31 | 40 | 96 | 1376 |
| 39 | 486 | 92 | 808 |
| 47 | 476 | 72 | 784 |
| 55 | 410 | 36 | 1752 |
| 63 | 50 | 100 | 120 |
| 71 | 314 | 20 | 856 |
| 79 | 4 | 104 | 1136 |
| 87 | 342 | 44 | 1640 |
| 95 | 422 | 92 | 1064 |

For example \(g_7=\sigma_1(3)\sigma_1(1)=4\).
The partitions of 7 into three positive parts give
\(F_7=3\cdot126+6\cdot8\cdot64+3\cdot28^2+3\cdot8^2\cdot28
=11178\), congruent to 426 modulo 512. The table proves (9).

### Deduction and example

Combining (8) and (9) gives
\[
 T_n\equiv (1-64\cdot691\cdot191)s_n
             -2^{10}\cdot5\cdot691\,g_n\pmod{2^{17}}
                \qquad(n\equiv7\bmod8).                        \tag{10}
\]
If \(p\equiv-1\bmod512\), then \(v_2(s_p)=v_2(p+1)\) since 11
is odd. The first congruence of (9) gives \(16\mid g_p\). Thus the
second term on the right of (10) is divisible by \(2^{14}\), while
the multiplier in the first term is odd. This proves the first
assertion of D2. For \(p\equiv-1\bmod2^{14}\), divide (10) by
\(2^{14}\). Now \(1+p^{11}\equiv11(p+1)\bmod2^{17}\) and
\(-5\cdot691\equiv1\bmod8\). Equation (6) gives (7).

At \(p=22642687=2^{15}\cdot691-1\) from S5, the two-endomorphism
count gives \(g_p\equiv32\bmod128\). The right side of (7) is
\(3\cdot1382+2\equiv4\bmod8\). This detects valuation 16 without
any of the three sums of S4.

## How often does the smaller test decide?

**Theorem D3 (Exact density at each fixed precision).**
Fix \(b\ge14\),
an odd modulus \(m\ge1\) and a reduced residue class modulo \(2^b m\)
whose reduction modulo \(2^{14}\) is \(-1\). Among primes in this
class, for every fixed \(k\ge1\) the residues
\[
                        T_p/2^{14}\pmod{2^k}
\]
have relative natural density \(2^{-k}\) each. In particular (1)
rules out cancellation on a subset of relative density \(7/8\) in
the progression \(-1\bmod 2^{14}\cdot691\). Combined with the first
part of D2 this excludes a fraction \(255/256\) of the primes
in \(-1\bmod512\cdot691\). Indeed one of the 32 lifts to the
stronger progression remains after the first part, and then one
eighth of that lift passes (1).

This part uses cusp-form arithmetic. It measures the reach and the
limit of the test. It is not a premise of (2) or (7).
By [the genus-six comparison (5)](LEHMER_ELLIPTIC_CYCLES.md#the-exact-cancellation-to-exclude),
\(T_p=\tau(p)\). Use [Swinnerton-Dyer, (2), Theorems 5–6 and
Appendix (31)–(35)](https://gaetan.chenevier.perso.math.cnrs.fr/GT/swinnerton_dyer.pdf).
His Theorem 5 gives existence for compatible open sets in the
residue classes \(3,5,7\bmod8\). For the proportions we use the
full image in Theorem 6.

In detail, the image of the 2-adic representation of the discriminant
form is closed by compactness, with determinant the eleventh power
of the cyclotomic character by
[Deligne, Exp. 355, §4 and (5.7)](https://www.numdam.org/item/SB_1968-1969__11__139_0.pdf).
It is unramified outside two. The determinant is onto, since the
eleventh power is invertible on every group of units modulo a power
of two. The trace conditions (35) hold on Frobenius by (2) of
Swinnerton-Dyer and \(p^{11}\equiv p\bmod8\). They hold on the
image by Chebotarev on finite quotients. Thus both hypotheses of
Theorem 6 hold. In the basis given there the image is exactly the
group described by his (33)–(34) and the parity restrictions preceding
them. The needed feature is that at fixed determinant \(\delta\),
in the matrix
\[
  \begin{pmatrix}a&u\\v&d\end{pmatrix}
  =\begin{pmatrix}1+2^7 A&2^4 B\\2^5 C&1+2D\end{pmatrix}
\]
the restrictions on \(B,C\) depend only on \(\delta,B,C\), and
that on \(A\) only on \(A\bmod64,\delta,C\). In particular we may
keep \(\delta,u,v\) fixed and replace
\[
 a\longmapsto a'=a+2^{13}z,\qquad
 d\longmapsto d'=(\delta+uv)/a',\qquad z\in\mathbb Z_2 .
\]
This stays in the image. When \(\delta\equiv-1\bmod2^{14}\),
\(a'\equiv1\bmod4\) and \(d\equiv-1\bmod4\). The trace changes by
\[
          (a'+d')-(a+d)=2^{13}z(1-d/a')
\]
of exact valuation \(14+v_2(z)\) for \(z\ne0\).

Reduce the image modulo \(2^N\), \(N\ge\max(b,14+k)\).
For fixed \(\delta,u,v,a\bmod2^{13}\) (fixing the first three
quantities to full precision), every lift of \(a\) occurs with a
unique \(d\). Traces are multiples of \(2^{14}\) here by (35).
The valuation calculation applied to any two lifts shows that
the normalized trace modulo \(2^k\) runs through each residue equally
often. Prescribing the prime modulo \(2^b\) only selects determinant
fibres, since the eleventh power is bijective. The odd cyclotomic
condition is independent. The finite image field is unramified
outside two, while \(\mathbb Q(\zeta_m)\) is unramified at two, so
their intersection is unramified at every finite prime. The image
modulo two is trivial in the displayed basis, so the finite image is
a 2-group by the successive congruence kernels. Any nontrivial
intersection would therefore contain a quadratic field. This is
impossible since each quadratic field has a finite ramified prime
by the quadratic discriminant formula. The trace and
residue requirements are conjugacy invariant. Apply Chebotarev in
the compositum as in [Serre, §§1, 4.6–4.7](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf)
to obtain D3.

## Checks and the remaining question

Run the [integer checker](check_lehmer_directions.py) from the repository root.

~~~sh
python3 research/arithmetic/check_lehmer_directions.py
~~~

It enumerates the correction cosets over \(\mathbb F_4\), checks the
direction formulas at odd degrees through 11, reconstructs the complete
Sturm table by exact convolution and computes the two-endomorphism
residue for S5. For this last calculation it accumulates the low
seven bits of the divisor sum at each odd integer below \(p\) by
visiting exactly the odd multiples of each odd divisor. These are
internal checks. The geometry relies on the written S1 proof, and
the finite arithmetic checks do not verify the Galois image or
independently review specialization.

**Open question (uniformity at prime degree).**
Can the actual maps
over an exceptional line, including their endomorphism columns, prevent
the multiplicity \(M_p\) when (1) holds? By (2), comparing the numbers
on further lines gives no additional independent difference. By D3
every bounded precision of the normalized difference misses a
positive proportion even in finer fixed progressions. A proof for all
primes still needs an obstruction to exact uniformity, for example
through constraints inside a branch count that persist at unbounded
precision.
