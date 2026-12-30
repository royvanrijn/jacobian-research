# A dyadic comparison for twisted central values

Let \(f\) be a normalized level-one cusp eigenform of even weight
\(k=2w\ge12\). Use \(c_f(n)\) for the coefficients of any nonzero
corresponding Kohnen plus eigenform of weight \(w+1/2\). At every
dyadic place normalize \(v(2)=1\). Congruence modulo \(2^b\) means
valuation at least \(b\), including in a ramified field.

For every prime \(p\equiv15\bmod16\) with \(h(-8p)\equiv8\bmod16\),
[Theorem M76](#a-positive-density-family-beyond-the-unit-criterion)
gives complete nonvanishing for **all four** discriminants of odd
part \(p\). This includes 31 and half the primes in that progression.
[M77](#composite-odd-parts) gives a second family with odd part
\(33p\). An [independent congruence at three](MAEDA_TWIST_THREE.md)
settles discriminant 17 and gives a positive lower density among
positive fundamental discriminants.

**Theorem M71 (Discriminant −31).**
For every odd \(w\),
\[
 \frac{c_f(31)}{c_f(7)}\equiv42\pmod{128},\qquad
 v\left(\frac{c_f(31)}{c_f(7)}\right)=1,\qquad
 L(f\otimes\chi_{-31},w)\ne0.                                  \tag{136}
\]
In particular there are no exceptional orbits at any weight
\(12(2^m-1)+10\), \(m\ge1\). Neither primality of \(m\) nor a
transitivity hypothesis is needed. Below we give the first terms
in the odd Hecke order and distinguish the local pairs modulo 512.

The residual coefficient at 31 is **zero**. Compare instead with
the Cohen Eisenstein series in the same weight. Its normalized
coefficient has valuation one. The two odd Hecke eigenvalues
controlling the comparison agree to at least seven bits. For
discriminant 17 the Eisenstein valuation grows with \(v(k)\).
We give a separate test for cancellation in that case.

## An Eisenstein comparison inside the order

Write \(D=(-1)^w2^s t\) for an admissible fundamental discriminant,
\(s\in\{0,2,3\}\), \(t\) positive odd, \(r\in\{1,3,5,7\}\) congruent
to \(t\bmod8\), and \(D_0=(-1)^w2^sr\). Put
\[
 R_D(f)=c_f(2^st)/c_f(2^sr),\qquad
 E_D=\frac{L(1-w,\chi_D)}{L(1-w,\chi_{D_0})},\qquad
 c_p^0=1+p^{k-1},\quad z_p(f)=a_p(f)-c_p^0.
\]
Use \(\zeta\) for conductor one. By
[Xue v1, (1.4)–(1.6), Theorems 1.1–1.2 and Proposition 6.1](https://arxiv.org/pdf/2612.44072)
the denominator of \(R_D\) is nonzero, and \(R_D(f)=0\) exactly
when the twisted central value vanishes. The exceptional count is
at most \(9\sqrt{t(k+1)}/8\). The complete families in (1.10)
include 7 but neither 31 nor 17. We use the signed coefficient
ratio, independently of scaling.

**Proposition M72 (Comparison for every fundamental discriminant).**
The tuple \(R_D\) belongs to the odd order
\(H=\mathbb Z_2[T_n:n\ {\rm odd}]=\mathbb Z_2[T_3,T_5]\).
In fact the tuple including one extra Eisenstein coordinate \(E_D\)
belongs to the corresponding enlarged order \(H^+\), with the
usual eigenvalue \(\sigma_{k-1}(n)\) on that coordinate. Thus
\[
 R_D=E_D+XU+YV,\qquad X=T_3-c_3^0,\quad Y=T_5-c_5^0,
 \qquad U,V\in H^+,                                             \tag{137}
\]
where the left side also denotes the enlarged tuple. In particular
\[
 v(R_D(f)-E_D)\ \ge\ \min(v(z_3(f)),v(z_5(f)))\ \ge\ 7 .        \tag{138}
\]
For \(D=-31,17\) both \(U,V\) can be taken congruent to 1
modulo \(\mathfrak m=(2,X,Y)\). Equivalently, for these choices
\[
 R_D\equiv E_D+X+Y\pmod{(X,Y)\mathfrak m}.                        \tag{139}
\]

*Proof.* Add the Cohen series of weight \(w+1/2\) on \(\Gamma_0(4)\).
For \((-1)^w n=D' b^2\), \(D'\) fundamental, its coefficient is
\[
 L(1-w,\chi_{D'})\sum_{a\mid b}\mu(a)\chi_{D'}(a)a^{w-1}
                                           \sigma_{2w-1}(b/a).
\]
This is [Su, Theorem 9.1](sources/su-kohnen-plus-1403.7662v2.pdf#page=26)
with \(F=\mathbb Q,\ \kappa=w\ge2\) and trivial class character,
including the split case. The fundamental coefficients do not
vanish by parity and the functional equation at \(1-w\), with
\(w>1\) on the Euler product side.

Project each form \(g\) to
\(\sum_{n\equiv r\ (8)}c_g(2^sn)q^n\) and divide by its coefficient
at \(r\). Write \(P\) for the tuple of normalized series. For odd
primes the coefficient operator on this progression is
\[
 (\mathcal T_p P)_n=P_{p^2 n}
  +\left(\frac{(-1)^w2^s n}{p}\right)p^{w-1}P_n
  +p^{2w-1}P_{n/p^2}.                                         \tag{140}
\]
Missing indices mean zero. It has eigenvalues \(a_p(f)\) and
\(c_p^0\) respectively. For the latter the local generating
function in the exponent of \(p\) in \(b\) in the divisor sum is
\((1-\chi_{D'}(p)p^{w-1}Z)/((1-Z)(1-p^{2w-1}Z))\).
This gives (140) also when \(p\mid D'\).

Here are the lattice details, extending the argument of
[M2](MAEDA_PERIOD_ORDERS.md#what-is-generated-over-the-two-adic-integers).
By [Xue, Lemmas 3.3, 4.1 and 4.4](https://arxiv.org/pdf/2612.44072)
these projections have level 64 with character \((2^s/\cdot)\),
bounded denominators, and every combination with integral **series**
reduces into the span \(\mathcal F\) of odd powers of
\(\delta=\Delta\bmod2=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}\).
Indeed the level and reduction lemmas apply to holomorphic forms.
For bounded denominators the triangular theta expansion works
also without cuspidality, as in
[Jin v1, Lemma 4](https://arxiv.org/pdf/2612.28377).
The support selects only powers with exponent \(r\bmod8\).
Reduction of (140) is \(t_p^2\), where
\((t_p P)_n=P_{pn}+P_{n/p}\). By
[Nicolas–Serre, Theorem 6.1 and examples](https://arxiv.org/pdf/1204.1039)
\(t_3,t_5\) lower the two indices of their adapted basis, so their
squares are locally nilpotent with common kernel
\(\langle\delta,\delta^3,\delta^5,\delta^7\rangle\).
On this progression only \(\delta^r\) remains. Scaling first to
primitive integral coefficients therefore gives a unit at \(r\),
so every normalized series is integral and reduces to \(\delta^r\).
This recovers Xue's normalization also for the extra coordinate.

The normalized cusp series are Galois equivariant. A conjugate and
the target have the same eigenvalues and coefficient at \(r\).
A nonzero difference scaled to be primitive would give a nonzero
common-kernel vector vanishing at \(r\), impossible.
This is the uniqueness argument of Jin §6. Thus the series tuple
has coefficients in the rational product of Hecke fields with the
extra rational coordinate. Take its image under the linear dual
of this product over \(\mathbb Q_2\), and intersect with
\(\mathbb Z_2[[q]]\) to obtain the lattice \(L\). This is a full
lattice in the image by bounded denominators and a finite
full-rank set of coefficient rows. Saturation embeds \(L/2L\)
in \(\mathcal F\). The dual modulo two is generated by extraction
at \(r\) under the two operators. Indeed the quotient by their
images is dual to their common kernel, and their ideal acts
nilpotently. Evaluation at \(r\) is nonzero on that kernel.
Lifting by Nakayama gives \(L^\vee=\mathbb Z_2[T_3,T_5]\)
as tuples, since extraction at \(r\) gives 1. Every odd prime
preserves \(L\), and the Hecke recurrence gives all odd degrees.
This proves generation, locality with residue field \(\mathbb F_2\),
and membership for every coefficient. Evaluation on the extra
coordinate has kernel \(I=(X,Y)\), proving (137). The last
inequality of (138) uses
[KR3 (8)–(9), (13)](KRW_TWO.md#the-two-normalized-odd-operators),
in fact \(v(z_5)\ge9\).

To compute (139), write \(P_E\) for the normalized Eisenstein
series on the progression. Reduce \(P-P_E\) in \(I/\mathfrak m I\).
Applying any linear functional to this series gives \(Q\in\mathcal F\).
Indeed \(I\) splits off over \(\mathbb Z_2\) by evaluation at the
extra coordinate, and \(2I\subset\mathfrak m I\), so the functional
extends by zero on constants to \(H^+/2H^+\), dual to \(L/2L\).
For its values \(x,y\) on \(X,Y\), (140) gives
\[
   [q^r]Q=0,\qquad t_3^2 Q=x\delta^r,\qquad t_5^2 Q=y\delta^r .
\]
The unique solutions for \(r=7,1\) respectively are
\[
  x\delta^{15}+y\delta^{23},\qquad x\delta^9+y\delta^{17}.
\]
For the first, the squared operators preserve the residue and
do not increase degree in \(\delta\), by lifting \(\delta^a\)
to weight \(12a\) and using the level-one triangular basis.
For \(a=15,23\) check the coefficients at \(7,15,23\) by (140)
modulo two. The counts for \(\delta^a\) at \(63,175,135,375,207,575\)
before reduction, using one positive odd square scaled by each set bit, are
\((3,8,7,18,10,23)\) and \((2,5,2,5,5,16)\).
The second solution uses \(m(2,0),m(0,2)\) of Nicolas–Serre.
At 31 in the first case and 17 in the second, each of the two
powers contributes one. This proves the claimed congruence by
duality, without assuming independent tangent directions. \(\square\)

## The dyadic digits at 31

For a nontrivial character \(\chi_D\) of odd conductor \(d=|D|\)
with \(\chi_D(2)=1\) define
\[
 F_D(x)=\frac{\sum_{1\le a<2d,\ a\ {\rm odd}}\chi_D(a)x^a}
                   {1-x^{2d}},\quad
 \partial=x\,d/dx,\quad B=\partial^2-1 .
\]
Then \(F_D\in x\mathbb Z_2[[x^2-1]]\). The character sum is zero
and cancelling \(1-x^2\) leaves denominator a unit at 1.
The generalized Bernoulli formula gives
\[
 (\partial^{w-1}F_D)(1)=(1-2^{w-1})L(1-w,\chi_D).               \tag{141}
\]
Indeed substitute \(x=e^z\) in the full character generating
function and subtract its value at \(e^{2z}\) to remove even
indices. Equivalently Mellin integration of the full series at
\(e^{-u}\) gives \(\Gamma(s)L(s,\chi_D)\) for \(\Re s>1\).
Subtracting Taylor terms at zero continues it to \(s=1-w\),
where comparison of residues gives the same formula.
On \(x\) times a function of \(y=x^2\), \(\partial=1+2A\) with
\(A=y\,d/dy\). Thus \(B=4A(A+1)\) gains three bits, since
\(A(A+1)=y^2d^2/dy^2+2y\,d/dy\).

*Proof of M71.* Put \(w=2n+1\) and \(M_j(D)=(B^j F_D)(1)\).
The small derivatives needed are
\[
\begin{array}{c|r|r|c}
 j&M_j(-7)&M_j(-31)&v(M_j(-31)-42M_j(-7))\\\hline
 0&0&0&\infty\\
 1&48/7&288&\infty\\
 2&-3456/7&-389376&13\\
 3&525312/7&1169344512&12\\
 4&-146202624/7&-6414903558144&16
\end{array}
\]
These follow by ordinary polynomial division at \(x=1\) through
degree eight after cancellation. Expand (141) as
\(\sum_j\binom nj M_j(D)\). For \(j\ge1\),
\(v(\binom nj)\ge v(n)-v(j)\). The denominator at \(-7\)
therefore has valuation \(v(n)+4\), coming from \(j=1\).
In the difference from 42 times that denominator, terms \(j\ge5\)
have valuation at least \(v(n)+15\), and \(j=4\) at least
\(v(n)+14\). After division by \(16n\) the denominator is a unit.
The terms \(j=2,3\) in the difference give precisely
\[
 E_{-31}\equiv42+256\left(n-1+\binom{n-1}{2}\right)
                                            \pmod{512}.         \tag{142}
\]
Indeed \(\binom nj/n=\binom{n-1}{j-1}/j\), and the same factor
\(1-2^{w-1}\) cancels. Equation (138) proves (136). \(\square\)

For the nonvanishing alone there is a shorter precision check.
One needs only (137), \(M_1\) and \(M_2\) above, and \(z_3,z_5\)
divisible by four. Indeed \(3j-v(j)\ge9\) for \(j\ge3\).
For this weak Hecke congruence take \(e=1\) in
[KR1 (3)–(4)](KRW_TWO.md#odd-hecke-matrices). Off-diagonal entries
are divisible by 64 and each diagonal entry is constant modulo 16
as a function of \(j,K-j\) on the positive integer quadrant.
Thus every eigenvalue at 3 or 5 agrees modulo four
with the one at weight 18, using a unit coordinate of a primitive
eigenvector. There \(\Delta E_6\equiv\Delta\bmod4\) and the
coefficients of \(\Delta\) at 3 and 5 are \(252,4830\), as required.
This avoids the finite difference table for the higher digits.

Thus in the order \(R_{-31}\equiv T_3+T_5\bmod\mathfrak m^2\)
since \(c_3^0+c_5^0\equiv2\bmod4\). The residue of
\(\delta^7\) at 31 alone misses this information. On a character,
(139) and the extra divisibility at 5 give
\(R_{-31}(f)\equiv E_{-31}+z_3(f)\bmod256\), and modulo 512
when \(v(z_3)\ge8\). The distinction matters because divisibility
on every character need not be divisibility in the order.

## The singleton and the pairs

**Corollary M73 (Mersenne residues).**
For \(m\ge2,\ d=2^m-1\)
and \(k=12d+10\), order the \(d\) lines by increasing \(T_2\)
slope at a fixed dyadic place. The ratio \(R_{-31}\) is
\[
 \begin{array}{c|c}
 \text{ranks}& R_{-31}\bmod512\\ \hline
 2i-1,\ 2i,\quad 1\le i\le(d-1)/2&298+256i\\
 d&298
 \end{array}                                                     \tag{143}
\]
In particular the ramified pair has residue 298 for \(m\ge3\)
and 42 for \(m=2\).

*Proof.* Now \(K=(k-2)/4=3\cdot2^m-1\equiv3\bmod4\)
and \(n=(w-1)/2=K\). Thus (142) gives 298.
Use [EM3 and its specialization](EIGENCURVE_MONODROMY.md#the-classical-specialization)
and [BC1, the scaled classical basis](BUZZARD_CALEGARI.md#returning-to-the-classical-space).
The slopes occur in pairs, with the ramified one at
\(i=2^{m-2}\), followed in the full list by the final singleton
of slope \(4d+1\). Distinct blocks have distinct slopes.
In this basis \(T_2=\mathcal L\,\mathrm{diag}(B_J)\mathcal R\)
with exterior factors equal to the identity modulo two and
\(2^{-s_J}B_J\) integral invertible for each slope \(s_J\).

For a primitive integral right eigenvector \(u\) of slope \(s\),
the reduction of \(u\) has support in its own block. Indeed
\(B_J(\mathcal R u)_J=\lambda(\mathcal L^{-1}u)_J\) forces
\((\mathcal R u)_J\) to vanish in reduction if \(s_J<s\)
and \((\mathcal L^{-1}u)_J\) to vanish if \(s_J>s\).
In the **same basis** [KR3 (9), (13)](KRW_TWO.md#all-odd-systems-modulo-512)
gives \(2^{-7}(T_3-c_3^0)\) diagonal modulo four with entries
\(j(K-j)\). At a unit coordinate \(j\) in the pair this is
\(2i\bmod4\) for either choice, and at \(j=d\) it is zero.
Thus \(v(z_3)\ge8\) and (139) gives (143). \(\square\)

For odd prime \(m\), [M48–M50](MAEDA_MERSENNE.md#the-only-fixed-block)
and [M61](MAEDA_MERSENNE_RANK.md#one-rank-for-all-block-sizes)
distinguish the fixed block of an equal-block partition from an
arbitrary Galois-invariant subset. A vanishing orbit would have
size \(\epsilon+2b+2a\) with \(\epsilon,b\in\{0,1\}\) indicating
the singleton and the ramified pair, and \(a\) counting ordinary
pairs. It need not contain the singleton and the ramified pair
together. Even a single ordinary pair fits the numerical bound,
and the [M70 size obstruction](MAEDA_MERSENNE_SYSTEMS.md#what-the-orbit-counts-can-force)
does not exclude a quadratic component. Equation (143) excludes
every nonempty selection before any global trace test. It gives
no transitivity conclusion.

## The companion at 17

**Theorem M74 (A necessary weight class for vanishing).**
Let \(4\mid k\). If \(L(f\otimes\chi_{17},k/2)=0\), then
\[
                  k=2^{2h+5}\eta,\qquad
                  h\ge0,\quad\eta\equiv5\bmod8 .               \tag{144}
\]
There is a further restriction on the eigenform at every dyadic
embedding, given below. This leaves an infinite family undecided at two.
[M78](MAEDA_TWIST_THREE.md) excludes every such zero at three.
The set in (144) has relative natural density \(1/48\) among multiples of four,
since for each \(h\) its contribution is \(2^{-6-2h}\), and the
tail is contained in the multiples of an increasing power of two.
Thus the dyadic test alone gives complete nonvanishing on a set of relative
density \(47/48\) in the admissible weights.

### Two odd eigenvalues near weight zero

For \(k=4K\) put \(t=v_2(K)\), \(c_p^0=1+p^{k-1}\),
\(z_p=a_p-c_p^0\), \(b_3=7\) and \(b_5=9\).
All valuations use \(v_2(2)=1\).

**Lemma M74.1 (The common coordinate).**
For each level-one eigenform and each dyadic embedding
there is an index \(1\le j<K\), with \(h=v_2(j)\), such that for both
\(p=3,5\)
\[
 \begin{cases}
 v_2(z_p)=b_p+2h & (2h<t),\\
 v_2(z_p)\ge b_p+t & (2h\ge t).
 \end{cases}
\]
If \(t\ge 2h+3\), then
\[
                   z_3/2^{7+2h}\equiv5\pmod8 .
\]

*Proof.* Use the level-two basis \(B^K G^j\), \(1\le j<K\), from
[KR1, (3)–(5)](KRW_TWO.md#odd-hecke-matrices), with
\(F=\Delta(q^2)/\Delta(q)\), \(G=64F\), \(B=E_4/(1+4G)\).
Write \(D_p(K)\) for the matrix of \(T_p\) and
\(S_p(K)=2^{-b_p}(D_p(K)-c_p^0 I)\).
We will show that at \(K=0\) the entries of column \(j\) in the
interpolated matrix \(S_p(0)\) are divisible by \(j^2\), with
the quotient congruent to column \(j\) of the identity modulo two.
The double zero comes from a product over all \(p+1\) branches.

First allow all integers \(j,K\) and both positive and negative row
indices, including zero. For offset \(d\) let \(H_d(a,b)\) be the
entry of \(D_p(K)\) in row \(j+d\), column \(j\), where
\(a=j,\ b=K-j\). Formula (3) still applies using Laurent expansions.
Indeed \(B\) has zeros only at the cusp zero and \(G\) is a coordinate
with divisor supported on the two cusps. The slash sum preserves
holomorphy off the cusps, so dividing its result by \(B^K\) gives a
Laurent polynomial in \(G\). Fricke still exchanges \(j,K-j\) and
commutes with \(T_p\), giving \(H_d(a,b)=H_{-d}(b,a)\).
All bounds (4) therefore hold on the entire integer grid.
In detail, for fixed \(j\) each difference in \(K\) inserts
\(B(q')B(q)^{-1}u^4-1\) in a Fourier summand, with \(q'\) its input
variable and \(u=1,p\). This costs at least four bits since
\(B\equiv1\bmod16\). The change to \(F\) is integral also on Laurent
series, and the change to \(G\) costs \(6d\) bits. Interchanging
the two variables gives the other bound. Thus the Newton coefficient
on falling products of degrees \(r,s\) has valuation at least
\[
 \max(6|d|,4r+6d,4s-6d)-v_2(r!s!).
\]
The same estimate holds after subtracting \(c_p^0\) on the diagonal.
It tends to infinity jointly as \(r+s+|d|\to\infty\), since for
\(r+s>0\) it is at least \(r+s+1\). Newton interpolation from
any integer origin now works throughout the integral bidisc.
The series agree on overlaps by density of every positive integer
tail in \(\mathbb Z_2\). In particular
[the coefficientwise calculation (8)](KRW_TWO.md#the-two-normalized-odd-operators)
applies unchanged after division by \(2^{b_p}\), including for
\(b=-a\).

At \(K=0\) set
\[
 P(j)=p\sum_d H_d(j,-j)G^d .
\]
This is a restricted series in \(j\) with values in the algebra of
Laurent series in \(G\) whose coefficients tend to zero in both
directions, with the supremum norm. For integral \(j\) it equals
\(pG^{-j}T_p^{(0)}G^j\), the sum of the \(j\)-th powers of
\(G(q^p)/G(q)\) and \(G(\zeta_p^i q^{1/p})/G(q)\), \(0\le i<p\).
Their product is one, since \(F=q\prod_{n\ge1}(1+q^n)^{24}\) gives
\[
 F(q^p)\prod_{i=0}^{p-1} F(\zeta_p^i q^{1/p})=F(q)^{p+1}
\]
by separating \(p\mid n\) from \(p\nmid n\). Hence for \(m=p+1\)
Newton's identities give
\[
 [X^m]\exp\left(\sum_{r=1}^{m}(-1)^{r-1}P(rj)X^r/r\right)=1 .
\]
For integral \(j\) this is a Laurent polynomial identity, so it
holds in the indicated algebra. Only a finite polynomial in the
power sums is used. It extends by continuity in \(j\).
Differentiating at zero and using \(P(0)=m\) gives
\[
          0=[X^m](1+X)^m P'(0)X/(1+X)=P'(0).
\]
Thus every entry of column \(j\) of \(S_p(0)\) is \(j^2\) times
an integral restricted series in \(j\). Denote its value after
division by \(A_{p,d}(j)\). By (8) with \(e=0\) and
\(x=j-4,\ y=-j-4\), we have \(A_{p,0}\equiv1\bmod4\),
\(A_{p,\pm1}\equiv2(1+j)\bmod4\), and all other entries vanish
modulo four. These congruences follow by dividing the power series
coefficientwise.

We need one more bit on the diagonal for \(p=3\). The bound above
for \(d=0\) is at least 10 for \(r+s\ge5\), by checking totals
5 through 8 and using \(r+s+1\) thereafter. It is also at least
10 for \(|d|\ge3\), since \(v_2(r!s!)\le7\) for \(r+s\le8\).
Thus \(A_{3,d}\equiv0\bmod8\) for \(|d|\ge3\).
The diagonal at \(K=0\) is even as a function of \(j\) by Fricke,
so \(A_{3,0}\equiv u+w j^2\bmod8\). The unnormalized diagonal
entries of \(D_3(0)\) at \(j=1,2\) are
\[
 300,\qquad 252204-24\cdot48=251052,
\]
by \(F=q+24q^2+300q^3+2624q^4+18126q^5+\cdots\) and triangular
elimination in powers of \(F\). Subtracting \(4/3\) and dividing by
\(128j^2\) gives 5 modulo eight in each case. Thus \(w=0,\ u=5\)
modulo eight.

Return to positive \(K\). Choose a simultaneous left eigenvector
\(\lambda\) on the level-two cusp space for the given pair
\(a_3,a_5\), scaled to have integral coordinates and a unit
coordinate \(j\). This exists because the level-one form belongs
to that space and the two self-adjoint commuting operators are
simultaneously diagonalizable. The matrices are rational, so
the common left eigenspace can be taken over the coefficient
field and then embedded at two. For every column \(i\) integrality
of the interpolating series of \(S_p\) gives
\[
 (z_p/2^{b_p})\lambda_i
 \equiv i^2\sum_{d:\,1\le i+d<K} A_{p,d}(i)\lambda_{i+d}
                                           \pmod{2^t}.
\]
At \(i=j\) the sum is a unit. This proves both valuation assertions.

Suppose \(t\ge 2h+3\). By (9) of KR1–KR3 the matrix \(S_3(K)\)
is diagonal modulo four with diagonal \(-i(K-i)\). Adjacent
indices to \(j\) have opposite parity, hence their coordinates
vanish modulo four. At distance two, if \(j\) is odd, the raw
bound \(6|d|-7=5\) suffices for \(A_{3,d}(j)\). If \(j\) is even,
\(i=j\pm2\) has \(v_2(i)\ne h\). Move the diagonal term to the
left in the last display for this \(i\). The multiplier of
\(\lambda_i\) has valuation \(\min(2h,2v_2(i))\), while the other
terms have valuation at least \(\min(t,2v_2(i)+1)\). Hence
\(\lambda_i\equiv0\bmod2\). In either case all off-diagonal terms
in the sum for \(j\) vanish modulo eight. Since the odd part of
\(j\) squares to one modulo eight, the diagonal value 5 proves
the refinement. \(\square\)

### The Eisenstein term and the cancellation

*Proof of M74.* Here \(w=2K\), and we use \(t,h,j\) of the
preceding lemma. First
\[
 v(E_{17})=t+4,\qquad
 \frac{E_{17}}{8w}\equiv-1\pmod8\quad\text{if }8\mid K.         \tag{145}
\]
Indeed \(\partial F_{17}(1)=4,\ \partial^3 F_{17}(1)=-1148\)
by the same finite division as for (141). Hence
\((\partial(1+B)^{K-1}F_{17})(1)\equiv4\bmod32\), since the
first difference is divisible by 32 and \(B^2\) gains six bits.
Also \(\zeta(1-w)=-B_w/w\) for the Bernoulli number \(B_w\),
with \(2B_w\) odd and \(2B_w\equiv1\bmod8\) for \(4\mid w,\ w\ge 8\).
For a direct check, the means of the \(w\)-th powers of odd
integers in \([1,2^a)\) tend dyadically to \(2(1-2^{w-1})B_w\)
by the power sum formula. Pair \(u\) with \(u+2^a\) to pass
to the next mean. The difference is even for even \(w\), and
divisible by eight for \(4\mid w,\ a\ge2\). The linear term is
\(w\sum_{u\ {\rm odd}}u^{w-1}\), the quadratic term has factor
\(2^a\binom w2\), and higher terms have factor \(2^{2a}\).
The mean for \(a=2\) is \(1\bmod8\) for \(4\mid w\).
This proves (145) by (141).

For \(2h\ge t\), (138) and the lemma give \(v(R_{17})=t+4\).
For \(2h<t\), (139) gives \(v(R_{17}-E_{17})=7+2h\) since
\(v(z_5)=v(z_3)+2\). Unless \(t=2h+3\), the valuation of the
ratio is the smaller of \(t+4,7+2h\). In particular
\(v(R_{17})=v(k)+2\) for \(32\nmid k\).

Suppose now \(t=2h+3\) and put \(n=t+4\). We claim
\[
                  (R_{17}-E_{17})/2^n\equiv5\pmod8.             \tag{146}
\]
Here is a calibration that avoids choosing generators in a
cotangent space modulo eight. On the progression \(1\bmod8\)
compare the series \(Q_w=(P_f-P_E)/2^n\) to the same difference
\(Q_8\) at weight \(k'=16\) divided by \(2^7\). Both are integral
by the coefficientwise argument of (137). In (140),
\[
 (\mathcal T_p-a_p)Q_w=(z_p/2^n)P_E .
\]
The two scalars \(z_p/2^n\) are \(5,4\bmod8\) at \(p=3,5\),
respectively, by the lemma. For \(p=5\) the unit after division
by \(2^{9+2h}\) is \(1\bmod2\) by the unit-column equation there.
At weight 16 the eigenform is \(\Delta E_4\), giving
\(z_3/128=-112127\equiv1\bmod8\) and \(z_5/128\equiv4\bmod8\).
Thus the source scalars match after multiplying the reference
equation by 5.

We spell out the comparison across weights. By Jin's Lemma 4,
on this progression every series in question at parameter \(w\)
is in the span of
\[
 B_0 C^{2w-i}J^i,\quad 0\le i\le2w,\quad i\ {\rm even},
 \qquad B_0=\sum_{a>0,\ a\ {\rm odd}}q^{a^2},\
 C=\theta(q^{16}),\quad J=B_0(q^4),
\]
where \(\theta(q)=\sum_{a\in\mathbb Z}q^{a^2}\).
Raising the reference weight by multiplying by \(C^{2(w-8)}\)
does not change integral coefficients modulo eight. Both (140)
and the eigenvalues match modulo eight since \(w-8\) is even
and by the Hecke congruences used in (138). In the common span, an integral
series with coefficient at 1 zero and both homogeneous eigenrelations
holding modulo eight is zero modulo eight. Otherwise divide by a
coefficient of minimum valuation and reduce. Triangularity gives
a polynomial in \(\delta\), and the common kernel gives a contradiction
as in M72. First apply this to the difference of the two Eisenstein
series, then to \(Q_w-5C^{2(w-8)}Q_8\) using the matched sources.
The coefficient at 1 vanishes in both comparisons.

For the reference ratio use
\[
 \tfrac12\theta(q)\mathcal D E_6(q^4)-6E_6(q^4)\mathcal D\theta(q),
 \qquad \mathcal D=q\,d/dq .
\]
This bracket has the required theta multiplier by differentiation
(the two inhomogeneous terms cancel). At each cusp both differentiated
transformed series lose their constant terms, so the bracket is
cuspidal. The support gives the plus condition. The space has
dimension one and the coefficients at 1 and 17 are \(-12,-467712\)
by \(E_6=1-504\sum\sigma_5(m)q^m\) with positive indices.
Consequently \(R_{17}=38976\) there. The Bernoulli formula gives
\(E_{17}=28752861120/17\) at \(w=8\), so
\([q^{17}]Q_8=(38976-28752861120/17)/128\equiv1\bmod8\).
This proves (146).

Writing \(\eta=K/2^t\) we obtain \(R_{17}/2^n\equiv5-\eta\bmod8\).
Vanishing requires (144) and, at **every** dyadic embedding,
the unit-coordinate condition \(2v(j)=t-3\) of the lemma.
This proves M74. \(\square\)

## A finite test for a fixed discriminant

**Corollary M75 (Period in the weight).**
For any fixed fundamental \(D\), write \(E_D(w)\) for the rational
number in M72, now allowing \(w\ge2\) of the required parity.
For distinct such \(w,w'\),
\[
             v(E_D(w)-E_D(w'))\ge 2+v(w-w').                   \tag{147}
\]
Thus modulo 128 the period divides 32 in the half-weight. If
none of the sixteen values at \(2\le w\le33\) of the required
parity is zero modulo 128, the twisted central value is nonzero
for **every** normalized level-one cusp eigenform in every
admissible weight. A zero residue leaves that weight class undecided.

In particular complete nonvanishing holds for **every** fundamental
discriminant with odd part 31. For odd part 17 it holds for all
three even discriminants, and [M78](MAEDA_TWIST_THREE.md) covers \(+17\).

*Proof.* The Eisenstein projection and its integrality proof in
M72 only need \(w\ge2\), by Su's hypothesis and Xue's holomorphic
level and reduction lemmas. Suppose \(w>w'\), put \(a=2+v(w-w')\)
and multiply the lower normalized projection by
\(\theta(q^{16})^{2(w-w')}\). This raises the weight to \(w+1/2\)
at level 64 with the same character. The multiplier is 1 modulo
\(2^a\) by successive squaring and has no positive terms below
degree 16. Thus it preserves the progression and the normalization.
For \(p=3,5\), \(p^{w-w'}\equiv1\bmod 2^a\) by the same squaring
argument starting at \(p^2\equiv1\bmod8\). Both (140) and the
Eisenstein eigenvalues therefore agree modulo \(2^a\) between
the two weights. The difference in the common weight has coefficient
zero at \(r\) and satisfies both homogeneous equations modulo \(2^a\).
If any coefficient had valuation below \(a\), scaling to a primitive
series and using Xue's Lemma 4.4 would contradict the common kernel
as in M72. This proves (147). Apply (138) to the sixteen classes.

For the additional discriminants it suffices to use precision
three, except at \(-68\) where we use four. Here are all the
required inputs and the resulting valuations in all admissible
weights.
\[
\begin{array}{r|r|c|c|c}
 D&D_0&w'&E_D(w')&v(R_D(f))\\\hline
 124&28&2&10&1\\
 -248&-56&3&1346/33&1\\
 248&56&2&42/5&1\\
 -68&-4&3,5&1272,\ 1735176/5&3\\
 -136&-8&3&3388/3&2\\
 136&8&2&92&2
\end{array}
\]
Use \(L(1-w,\chi_D)=-d^{w-1}\sum_{a=1}^d\chi_D(a)B_w(a/d)/w\)
for \(d=|D|\), by the same generating function as (141) without
even-index removal. For \(-68\) choose \(w'\equiv w\bmod4\).
The valuations are strictly below the comparison precision in
each row. M71 and the fundamental-discriminant condition complete
the two lists. \(\square\)

## A positive-density family beyond the unit criterion

**Theorem M76 (Four twists of prime odd part).**
Let \(p\equiv15\bmod16\) be prime and put
\(H_p=h(-8p)=\#\operatorname{Cl}(\mathbb Q(\sqrt{-2p}))\).
Then \(8\mid H_p\), and for each \(D\in\{-p,4p,-8p,8p\}\)
and every normalized level-one cusp eigenform of admissible
weight \(k=2w\ge12\), at every dyadic place,
\[
                 R_D(f)\equiv H_p/4\pmod4.                     \tag{148}
\]
In particular, for \(H_p\equiv8\bmod16\) the ratio has valuation
one and \(L(f\otimes\chi_D,w)\ne0\) in **every** such weight.
These primes have relative natural density \(1/2\) in the progression
and \(1/16\) among all primes. None of their four discriminants
belongs to [Xue's Theorem 1.2, (1.10)](https://arxiv.org/pdf/2612.44072).
The prime odd parts there are \(3,5\bmod8\) or \(7\bmod16\).

With \(M_j=M_j(-p)\) as in the proof of M71 we have
\[
 M_1(-p)\equiv-4H_p\pmod{64},\qquad
 M_2(-p)\equiv-32H_p\pmod{512}.                                \tag{149}
\]
Thus \(v_2(M_1)=5\) is equivalent to \(16\nmid H_p\), and
\(v_2(M_2)\ge8\) throughout the progression, with equality
precisely on the same set. For the other half of the progression
(148) gives a zero residue, leaving nonvanishing undecided by this test.

*Proof.* The character \(\chi_8\) is constant on each of the
progressions needed to evaluate \(B\) to low precision. We keep
the four classes up to sign separately. Allow also \(p=7\) for the
denominators. Write \(\chi=\chi_{-p}\), the Legendre symbol modulo
\(p\). For \(a=1,3,\ldots,15\) set
\[
 F_{p,a}(x)=x^a G_a(x^{16}),\qquad
 G_a(y)=\frac{\sum_{b=0}^{p-1}\chi(a+16b)y^b}{1-y^p},\qquad
 \mu_a=G_a(1)=-\frac1p\sum_{b=0}^{p-1}b\chi(a+16b).
\]
The numerator vanishes at one, so after cancellation \(G_a\)
is integral in \(\mathbb Z_2[[y-1]]\). The sum of the \(F_{p,a}\)
is \(F_{-p}\). Oddness gives \(F_{p,16-a}(x)=F_{p,a}(1/x)\) by
reversing \(b\). In particular even derivatives in \(\partial\)
agree on a pair and odd ones have opposite signs at one. Use
representatives \(a=1+4i\), \(0\le i\le3\), and write \(u_i=\mu_{1+4i}\).
Then
\[
 \sum_i u_i=0,\qquad
 H_p=2\sum_i(-1)^i u_i=-4(u_1+u_3).                            \tag{150}
\]
The first identity is \(M_0(-p)=0\), since \(\chi(2)=1\).
For the second, weight each progression by \(\chi_8(a)\) and
evaluate at one. This gives \(L(0,\chi_{-8p})\) by the generating
function in (141). It equals \(H_p\) by the imaginary quadratic
class number formula. Indeed
[the residue formula, Theorem 19.12](sources/sutherland-analytic-class-number.pdf#page=9)
for signature \((0,1)\), regulator one and two roots of unity
gives \(L(1,\chi_{-8p})=\pi H_p/\sqrt{8p}\) on factoring the
Dedekind zeta function. The primitive odd quadratic functional
equation has sign \(+1\) and gives
\(L(0,\chi_{-8p})=\sqrt{8p}\,L(1,\chi_{-8p})/\pi\).

Now take \(p=16l-1\). Modulo two the character in \(\mu_a\)
is one except at \(b=(16-a)l-1\), where \(a+16b=(16-a)p\).
Consequently
\[
             \mu_a\equiv (p-1)/2+(16-a)l-1\equiv l\pmod2.       \tag{151}
\]
In particular \(8\mid H_p\). This equality of parities is the
extra information needed after the residual coefficient vanishes.

On the factor \(G_a\) of \(F_{p,a}\) the operator \(\partial\) acts through \(a+16A\)
with \(A=y\,d/dy\). Thus \(B\) acts through
\(a^2-1+32aA+256A^2\). The scalar here is divisible
by eight and the other terms by 32. Squaring changes
\((a^2-1)^2\) by an operator divisible by 512. After pairing,
\[
 \begin{aligned}
 M_1/16&\equiv 3u_1+2u_2+u_3\equiv u_1+u_3\pmod4,\\
 M_2/128&\equiv u_1+u_3\pmod4 .
 \end{aligned}
\]
Indeed \((a^2-1)/8=0,3,10,21\) in order, and
\(2(u_1+u_2)\equiv0\bmod4\) by (151). This proves (149).
In Bernoulli notation these moments are
\(B_{3,\chi}\) and \(3B_{5,\chi}-2B_{3,\chi}\), respectively,
using \(L(1-j,\chi)=-B_{j,\chi}/j\) and removing even indices.

For \(w=2n+1\) divide the expansion of (141) by \(16n\).
The \(j=2\) term is divisible by four for both \(-p\) and
\(-7\) by (149) and the table in M71. For \(j\ge3\) the
valuation is at least \(3j-v_2(j)-4\ge5\).
Hence \(E_{-p}\equiv(-H_p/4)/(3/7)\equiv H_p/4\bmod4\).
The Euler factors cancel and \(H_p/4\) is even.

For the other three discriminants put \(m=w-1\) and
\(S_D=L(1-w,\chi_D)\). Their characters have the form
\(\chi\psi\) for \(\psi=\chi_{-4},\chi_8,\chi_{-8}\),
respectively. Since \(\psi(-1)=(-1)^m\), pairing gives
\[
 S_D\equiv 2\sum_{i=0}^3 \psi(1+4i)(1+4i)^m u_i\pmod{32}
\]
by \(\partial=a+16A\) and the same generating function.
For \(4p\) the character factor is one and \(m\) is odd, so
\[
 S_{4p}\equiv8m(u_1+2u_2+3u_3)\equiv -2m H_p\pmod{32}
\]
by (150)–(151). For \(\pm8p\) the factor is \((-1)^i\).
The linear correction \(8m\sum_i(-1)^i i u_i\) is zero
modulo 16 by (151), giving \(S_{\pm8p}\equiv H_p\bmod16\).
For the reference prime 7 direct summation gives
\((u_0,u_1,u_2,u_3)=(0,0,1,-1)\), hence
\(S_{28}\equiv-8m\bmod32\) and \(S_{\pm56}\equiv4\bmod8\).
Dividing gives \(E_D\equiv H_p/4\bmod4\) in all three cases,
since an even residue modulo four is unchanged by an odd unit.
Equation (138) now gives (148).

Finally let \(\pi(X;16,15)\) count primes in the progression.
[Milović, Theorem 1](https://arxiv.org/pdf/1511.07127v2#page=2)
bounds the sum there of the signs \(+1\) for \(16\mid H_p\)
and \(-1\) otherwise by \(O(X^{199/200})\). By (150)–(151) the
number of primes selected here is therefore
\[
 \tfrac12\pi(X;16,15)+O(X^{199/200})\sim\frac{X}{16\log X}
\]
by the [prime number theorem in fixed progressions, Theorem 2.1](../foundations/extended-geometry/sources/soprounov_pnt_arithmetic_progressions.pdf).
This proves both densities. \(\square\)

For example, the four sums at \(p=31\) are \((2,-2,0,0)\), so
\(H_{31}=8\). At \(p=127\) they are \((6,-4,-2,0)\) and
\(H_{127}=16\). For \(-127\) all sixteen
residues in M75 are \(8\bmod16\), so that test still succeeds.

## Composite odd parts

**Corollary M77 (A class number test and a progression).**
For any squarefree \(d\equiv7\bmod8\) outside Xue's set (1.10),
(148)–(150) and \(8\mid H_d\) hold with \(d\) in place of \(p\),
where \(H_d=h(-8d)\). In particular all four discriminants of odd
part \(d=33p\), for every prime \(p\equiv287\bmod528\), give
complete nonvanishing. This second infinite family needs only a
fixed prime progression for infinitude.

*Proof.* The only primality input to the congruences was the
common parity in (151). For \(e\mid d\) let \(r_e(a)\) be the odd
representative in \([1,15]\) of \(a/e\bmod16\), and put
\(b_e(a)=(er_e(a)-a)/16\). This is the least nonnegative solution
of \(e\mid a+16b\), since \(0\le b_e(a)<e\). Modulo two the
character \(\chi_{-d}\) is the indicator of coprimality with \(d\).
Inclusion-exclusion, summing \(b=b_e(a)+je\) for \(0\le j<d/e\)
and subtracting the same sum for \(a=1\), gives
\[
             \mu_a-\mu_1\equiv\sum_{e\mid d}(b_e(a)-b_e(1))\pmod2.
\]
The summand depends only on the class \([e]\) in
\(G=(\mathbb Z/16)^\times/\{\pm1\}\). Adding 16 to \(e\)
changes the two \(b_e\)'s by odd numbers, and negating \(e\)
changes both by \(-e\) in the formula with \(r_{-e}=16-r_e\).

In \(\mathbb F_2[G]\) the sum of the classes of the divisors is
\(\prod_{q\mid d}(1+[q])\) over primes \(q\). Write \(z=1+[3]\),
so \(z^4=0\) since \(G\) is cyclic of order four with generator
\([3]\). A prime \(\pm1\bmod16\) makes the product zero, one
\(\pm7\bmod16\) contributes \(z^2\), and any other contributes
a multiple of \(z\). The number of the last kind is even since
\((2/d)=1\). Total degree below four would require either a
single prime \(7\bmod16\) or two primes \(3,5\bmod8\), using
\(d\equiv7\bmod8\). Both are excluded. Thus each divisor class
occurs evenly and the four parities agree, as required.

For the asserted progression \(p\equiv15\bmod16\),
\(p\equiv2\bmod3\), \(p\equiv1\bmod11\). Put \(N=2d=66p\).
We show that the 2-part of the class group of \(\mathbb Q(\sqrt{-N})\)
is elementary of order eight. Its two-torsion is generated by
the ramified prime ideals over \(2,3,11,p\). Indeed conjugation
inverts ideal classes, so for a class of order dividing two
one has \(I/\bar I=(\alpha)\) with \(\alpha\bar\alpha=1\).
Write \(\alpha=\beta/\bar\beta\) with \(\beta=1+\alpha\)
unless \(\alpha=-1\), when \(\beta=\sqrt{-N}\) works.
Then \(I/(\beta)\) is invariant under conjugation. Factoring it
and removing rational principal ideals leaves a product of distinct
ramified primes. Their full product is \((\sqrt{-N})\).

If the product of those over \(n\mid N\) is a square in
the class group, its norm \(n\) is the norm of a field element
times the square of a rational ideal norm. Clearing denominators gives
\(nz^2=x^2+Ny^2\) for primitive integers \(x,y,z\), \(z\ne0\).
For \(q=3,11,p\) with \(q\nmid n\), reduction gives \((n/q)=1\).
Indeed if both \(x,z\) were divisible by \(q\), squarefreeness
of \(N\) would force \(q\mid y\) too. For \(q\mid n\) one has
\(q\mid x\), and dividing by \(q\) and reducing gives
\(((N/n)/q)=1\), again by primitivity. In the order \(2,3,11,p\)
quadratic reciprocity gives the following rows annihilating the
exponent vector of \(n\) over \(\mathbb F_2\).
\[
                  (1,1,1,1),\quad (1,0,1,0),\quad (0,0,1,1).
\]
Here each off-diagonal entry records a nonsquare modulo \(q\)
and the diagonal entry is the sum of the others. The kernel
consists only of the empty and full products. Thus there are
exactly eight two-torsion classes, and no nonidentity one is a
square. This proves \(v_2(H_d)=3\), so (148) applies. Finally
\(\gcd(287,528)=1\), giving infinitude by the same prime number
theorem. \(\square\)

## Scope and checks

The comparison proves complete nonvanishing whenever the rational
number \(E_D\) has valuation below seven, with (138) allowing a
higher threshold if the two actual eigenvalue differences permit it.
For example for any fixed \(D=-d,\ d\equiv7\bmod8\) fundamental,
use \(M_j(D)\) above. If \(v(M_1(D))=a\le10\) and
\(v(M_j(D))>a+v(j)\) for \(2\le j\le4\), the first term dominates
uniformly in \(n\). Indeed \(M_0(D)=0\) by even-index removal,
and \(3j-v(j)>10\) for \(j\ge5\). Then \(v(E_D)=a-4<7\)
in all admissible weights. This is a finite sufficient test.
Eventual nonvanishing for every fixed fundamental discriminant
remains open.

The [exact arithmetic check](check_maeda_twist_nonvanishing.py)
replays the displayed small derivatives, representation counts,
reference calibration, extra diagonal digit and even-discriminant
table. To test any list of fundamental discriminants, run for example
from the repository root with CPython 3.12.3 and the standard library.

```sh
python3 research/arithmetic/check_maeda_twist_nonvanishing.py -31 17
```

The program uses the exact generalized Bernoulli sum for all sixteen
classes. It checks the fundamental-discriminant condition by factoring
the odd part, evaluates the quadratic character by its prime
discriminants and takes each rational ratio modulo 128. For 17 the
undecided half-weights in this test are 0 and 16 modulo 32.
M74 sharpens these using the actual Hecke eigenvalues, and M78
settles them independently. The same checker compares (148)–(150)
with reduced-form counts and Bernoulli sums at odd parts
\(31,47,119,127,223,231,271\), including both classes modulo 16
of the class number. At \(33\cdot1871\) it checks just the four
sums and class number 392. The common-parity test fails as expected
for 7 and 15 in Xue's list.

The separate [KRW check](check_krw_two.py) supplies the finite
differences in (8) of KR1–KR3. Both ran internally, the latter
with python-flint 0.9.0 and FLINT 3.6.0. The uniform claims use the
written arguments above. Independent review remains open.
