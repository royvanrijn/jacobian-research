# Denominators of rational components in level one

Fix \(k=4K\ge12\), \(d=\lfloor k/12\rfloor\) and
\(S=S_k(\mathrm{SL}_2(\mathbb Z))\). Use the Hecke algebra \(A\)
over \(\mathbb Q\) and the order \(\mathbb T\) of
[M1–M4](MAEDA_PERIOD_ORDERS.md). The order is the integral degree
span in the rational geometric quotient. Write
\(h_i=\Delta^i E_4^{K-3i}\), \(1\le i\le d\), for the unit triangular
cusp basis. The dual basis to the first \(d\) Fourier coefficient
functionals is obtained by triangular elimination.

A proper rational component, or any nonempty proper union of components,
gives an idempotent \(P\ne0,1\) in \(A\). Conversely every such \(P\)
gives a splitting. By M1 these are exactly the rational functions of
the two twist ratios taking both values in \(\{0,1\}\) and no others
on the eigenforms. Define
\[
 M(P)=\min\{M\in\mathbb Z_{>0}:MP\in\mathbb T\}.
\]
The following estimates are uniform.

* For \(k\ge4096\) any such splitting requires
  \(M(P)\ge(\lfloor\sqrt d\rfloor+1)^{(k-1)/2}\).
  A component of bounded degree requires
  \(\log M(P)\ge (k/2)\log k-O(k)\).
* Even over \(\mathbb Q_2\), the denominator of **every** nontrivial
  projector grows with the weight. Its valuation exceeds
  \(\tfrac12\log_{36}d\). For the slope-three line the exact valuation
  is \(3\lfloor\log_2 d\rfloor\).
* In particular, if \(k=2^a\), \(a\ge5\), and the slope-three line
  itself were rational, its denominator would have odd part at least
  \[
     \sqrt 2\,\exp(-0.35k)(k/16)^{(k-7)/2}.
  \]
  The exact local denominator of that line does not give an upper
  bound for arbitrary unions of lines.

The missing estimate for a general exclusion is global. We give an
upper test from integral elements and carry out the comparison at
weights 32 and 64 without factoring a Hecke polynomial. The finite
conclusions overlap [M9](MAEDA_PERIOD_FIBRES.md), which uses different
evidence and also computes the group.

## The global obstruction

The quotient of a lattice by the sum of its intersections with two
complementary spaces is the congruence module in the terminology of
[Iyengar–Khare–Manning, introduction](https://arxiv.org/pdf/2510.05418v2).
For the lattice \(\mathbb T\) and spaces \(PA,(1-P)A\), the exponent
of this quotient is \(M(P)\). Indeed \(M\) kills the quotient exactly
when \(MP\mathbb T\subseteq\mathbb T\), and it suffices to test 1.
The same exponent on the lattice of integral cusp forms follows by
duality, or from the fact that a rational Hecke element preserving
integral forms has integral coordinates by applying \(a_1\) and M1.

**Theorem M11 (Support and archimedean lower bounds).**
Let \(P\) be a proper nonzero rational idempotent. Put
\(r=\min(\operatorname{rank}P,d-\operatorname{rank}P)\), and let
\(m\) be the largest index occurring in \(P=\sum_{i=1}^d c_i T_i\).
Then
\[
 m\ \ge\ B_r:=1+\max\left(\lfloor\sqrt d\rfloor,
                       \left\lfloor\frac d{r+1}\right\rfloor\right).
                                                               \tag{16}
\]
Put \(G_j=(\operatorname{Tr}(T_uT_v))_{1\le u,v\le j}\) with
regular trace. Then
\[
 M(P)^2\ \ge\ \frac{d\det G_m}{r(d-r)\det G_{m-1}},
 \qquad
 M(P)\ \ge\ \sqrt 2\, e^{-0.35k}m^{(k-1)/2}.                   \tag{17}
\]
For \(B=1+\lfloor\sqrt d\rfloor\) and \(k\ge4096\),
\[
 M(P)\ \ge\ B^{(k-1)/2}.                                      \tag{18}
\]

*Proof.* The index \(m\) exceeds 1 and is unchanged by replacing \(P\)
by \(1-P\), so use \(\operatorname{rank}P=r\). If \(m^2\le d\),
the coefficient of \(T_{m^2}\) in \(P^2-P\) is \(c_m^2\ne0\) by the
Hecke product formula. Also the products \(T_jP\) with \(jm\le d\)
have distinct last indices \(jm\) with coefficient \(c_m\).
Thus \(\lfloor d/m\rfloor\le r\), proving (16).

In the positive trace metric, \(P-(r/d)1\) has squared length
\(r(d-r)/d\). Its last coefficient is \(c_m\). The squared dual
norm of this coordinate on the first \(m\) operators is
\((G_m^{-1})_{mm}=\det G_{m-1}/\det G_m\). Apply Cauchy–Schwarz and
\(|c_m|\ge 1/M(P)\) for the first bound of (17).

The analytic estimate uses the same coefficient in a different way.
Since \(h_m=q^m+\cdots\), we have \(a_1(P h_m)=c_m\).
Hecke self-adjointness makes \(2P-1\) an isometry for the Petersson
norm, and \(a_1((2P-1)h_m)=2c_m\). In the usual fundamental domain
the strip above height one gives, by Fourier orthogonality,
\[
 4|c_m|^2 I_1(1)\le\|h_m\|^2,\qquad
 I_b(z)=\int_z^\infty y^{k-2} e^{-4\pi b y}\,dy .
\]
Here \(I_b(0)=(k-2)!/(4\pi b)^{k-1}\), and
\(I_1(1)\ge(1-e^{4\pi}2^{1-k})I_1(0)\) by inserting
\(e^{4\pi(1-y)}\) in the omitted integral and extending to infinity.
The last factor in parentheses exceeds \(1/2\) since \(d\ge2\).

Throughout the domain \(x=e^{-2\pi y}\le e^{-\pi\sqrt3}<1/200\).
The product for \(\Delta\) and the series for \(E_4\) give
\[
 |\Delta/q|\le\exp(24x/(1-x)),\qquad
 |E_4|\le\exp\big(240x(1+4x+x^2)/(1-x)^5\big).
\]
For the latter bound sum \(n^3x^n/(1-x^n)\) and use \(1+z\le e^z\).
Since \(m\le k/12\) and \(K=k/4\), this gives
\[
 |h_m|^2\le e^{140kx}e^{-4\pi m y}.
\]
The domain has width at most one, so \(\|h_m\|^2\le e^{0.7k}I_m(0)\).
This proves (17), and (16) gives the asserted growth for bounded \(r\).

For (18) replace \(m\) by \(B\) in the exponential decay and split
at \(Y=(\log k)/\pi\). Above \(Y\) the contribution is bounded by
\(e^{140/k}I_B(0)\). Below \(Y\), discarding the decay and integrating
from zero bounds the contribution divided by \(I_B(0)\) by
\[
  e^{0.7k}\frac{(4 B\log k)^{k-1}}{(k-1)!}
  \le \left(e^{0.7k/(k-1)}
              \frac{4e B\log k}{k-1}\right)^{k-1}.
\]
Use \(n!\ge(n/e)^n\), obtained by integrating \(\log x\). For
\(k\ge4096\), \(B\le\sqrt k/3\), \((\log k)/\sqrt k\le8.4/64\)
by monotonicity, \(k/(k-1)<1.001\), \(4e<11\), and
\(e^{0.7k/(k-1)}<2.02\). The base is below \(0.98\), hence the sum
of the two contributions is below \(2I_B(0)\). This proves (18).
\(\square\)

**Proposition M12 (Upper test from integral elements).**
Take any full lattice \(\mathcal L\) of algebraic integers in \(A\)
containing \(\mathbb T\). Let \(E\) be the exponent of
\(\mathcal L/\mathbb T\), \(D_{\mathcal L}\) its lattice discriminant
for the regular trace and \(s(D)=\prod_p p^{\lfloor v_p(D)/2\rfloor}\).
Every rational projector satisfies
\[
                  M(P)\mid E\,s(D_{\mathcal L}).                \tag{19}
\]
Thus a strict upper bound below (18), or below the first lower bound
of (17) for every possible \(m,r\), proves one orbit.

*Proof.* The lattice \(\mathcal L+\mathbb ZP\) consists of integral
elements because \(P^2=P\). Its discriminant is integral, so the
square of its index over \(\mathcal L\) divides \(D_{\mathcal L}\).
Multiplication by this index puts \(P\) in \(\mathcal L\), proving (19).
No closure under multiplication of the chosen lattice is needed.
\(\square\)

At \(k=2^a\), (18)–(19) reduce the problem for \(a\ge12\) to seeking
lattices with
\(E\,s(D_{\mathcal L}) < (1+\lfloor\sqrt d\rfloor)^{(k-1)/2}\).
In particular any infinite sequence of split weights would have
\(\liminf \log E_{\max}/(k\log k)\ge1/4\), where \(E_{\max}\) is
the exponent for the full normalization. Here \(P\) itself is in the
normalization. More generally, if
\(E_{\max}\le k^{(\alpha+o(1))k}\) along a sequence with \(k\to\infty\),
then any splits on that sequence must satisfy
\[
             r+1\ge k^{1-2\alpha-o(1)} .
\]
This follows from (17) with \(m>d/(r+1)\) and \(d\sim k/12\).
Thus \(\alpha<1/2\) would already exclude bounded-degree components,
and \(\alpha<1/4\) would exclude all splits for sufficiently large
weights by (18). These upper estimates are **hypotheses**.
[Calegari–Emerton, Theorem 2.1](https://arxiv.org/pdf/math/0311367)
gives a lower bound for the valuation of the normalization **index**
at a fixed prime. That result does not supply the required estimate
for the exponent across all primes.

## A uniform local obstruction

Set \(T=\mathbb T\otimes\mathbb Z_2\), \(A_2=A\otimes\mathbb Q_2\).
A projector \(P\in A_2\) now need only be rational over \(\mathbb Q_2\).
Write \(c(P)=\min\{c\ge0:2^cP\in T\}\). For rational \(P\) this is
\(v_2(M(P))\). Since the signed and squared period orders lie in \(T\)
by M2, clearing denominators in either requires at least this much
at two.

**Theorem M13 (No bounded denominator splitting).**
For any nontrivial idempotent \(P\in A_2\),
\[
                  2c(P)\ \ge\ 1+\lfloor\log_{36}d\rfloor.       \tag{20}
\]
More precisely, under the surjection
\[
 \Phi:\mathbb Z_2[U,X,Y]\longrightarrow T,\quad
          (U,X,Y)\longmapsto(T_2,T_3,T_5),
\]
every nonzero coefficient of \(U^jX^uY^v\) in a kernel polynomial,
of valuation \(b\), satisfies
\[
             36^b 2^j (1+4s(u+v))>d,                          \tag{21}
\]
where \(s(i)\) spreads binary digits to even positions as in
[M7](MAEDA_PERIOD_FIBRES.md). Surjectivity follows from M2 and the
Hecke recurrences at two. The variables \(X,Y\) here denote operators,
distinct from the signed period roots.

### Transition costs in the integral cusp basis

Index matrix entries by destination \(i\) and source \(l\) in the basis
\(h_i\). Put \(w(0)=+\infty\), \(w(x)=v_2(x)\) otherwise.
We use
\[
 \begin{split}
 w((T_2)_{il})&\ge4(2i-l)-1,\\
 w((T_p)_{il})&\ge12(i-l),\qquad p=3,5.                        \tag{22}
 \end{split}
\]
The first follows from the power sums in M4. For input \(16^l h_l\),
the coefficient of \(F^i\) after removing \(E_4^K\) has valuation at
least \(8i-1\), where \(F=\Delta(q^2)/\Delta(q)\). The change from
\(F^j\) to \(h_j/E_4^K=F^j/(1+256F)^{3j}\) and its inverse have
valuation at least \(8(i-j)\) in row \(i\ge j\), by expansion and
unit triangular inversion. Removing the input scale gives (22).

For an odd prime write \(f|_a M\) for the slash action in weight \(a\)
with factor \(\det(M)^{a/2}\). For the \(p+1\) triangular representatives
of determinant \(p\) use \(T_p=p^{k/2-1}\sum_M |_k M\) and expand
\[
 E_4|_4 M=p^{-2}E_4+16B_M .
\]
For \(M=\operatorname{diag}(p,1)\) the left side is
\(p^2 E_4(p\tau)\), and for upper row \((1,b)\), lower row \((0,p)\),
it is \(p^{-2}E_4((\tau+b)/p)\).
This choice makes every \(B_M\) integral at two, since
\(16\mid p^4-1\) and \(16\mid240\). The weight-four family \(B_M\)
is permuted by right slash action of the modular group, as is the
family \(\Delta|_{12}M\) in its weight. Consequently
\(\sum_M (\Delta|_{12}M)^l B_M^h\) is a level-one cusp form of
weight \(12l+4h\), with coefficients integral at two. Indeed the
fractional exponents cancel in the translation sum, which is rational
by the same sum over all roots of unity. Holomorphy and cuspidality
follow from the expansions at infinity. Its triangular basis ends
at \(l+\lfloor h/3\rfloor\). Multiplying by the remaining power of
\(E_4\) preserves the index, and the term has a factor \(16^h\),
with all powers of \(p\) units. Thus reaching \(i>l\) costs at least
\(12(i-l)\) in valuation.

Modulo two \(T_2\) halves even indices and kills odd ones, since
\(h_l\) reduces to \(\delta^l\) with \(\delta=\Delta\bmod2\).
The two odd operators strictly lower degree by
[Nicolas–Serre, §2.3 (7)](https://arxiv.org/pdf/1204.1036).
On even powers one can also commute the odd operators past Frobenius.
It follows from (22) that in the basis \(2^i h_i\), the two odd
operators are divisible by 2, using strict lowering on the diagonal.
Thus on every geometric character their values have valuation at
least 1. This also holds for \(T_2\) by M4.

### How many input rows can see a monomial?

Write \(e(a,b)=1+2s(a)+4s(b)\), \(h(e(a,b))=a+b\) and
\(E(n)=1+4s(n)\). Carrying two binary digits increases their spread
sum, so \(s(a+b)\ge s(a)+s(b)\). In particular \(E(n)\) is the
largest odd exponent of height at most \(n\). Also
\[
       i^2/3\le s(i)\le i^2,\qquad h(e)^2\le9(e-1)/4.
\]
For the lower bound \(3s(i)\ge i(i+2)\) follows by induction on the
last bit. For the upper bound square the binary expansion. The
height estimate follows from
\((a+b)^2\le(1/2+1/4)(2a^2+4b^2)\).

We need two opposite assertions on the inputs \(h_1,\ldots,h_D\)
with \(1\le D\le d\).

1. If a polynomial kills these inputs modulo two, each monomial
   \(U^j X^u Y^v\) with odd coefficient has
   \(2^j E(u+v)>D\).
2. If a single such monomial is nonzero on the inputs modulo
   \(2^{t+1}\) for \(t\ge1\), then
   \[
                       2^j E(u+v)\le36^t D.                    \tag{23}
   \]

For the first assertion, fix \(j\) and test the first Fourier coefficient
on \(\delta^{2^j e}\) for odd \(e\le D/2^j\). Only the terms of
\(U\)-degree exactly \(j\) can contribute. A smaller power leaves
even support, a larger one kills the input after the odd power is
reached. For every \(n\) with \(2^jE(n)\le D\), the
\(\binom{n+2}{2}\) powers with \(h(e)\le n\) are independent and
are killed by all odd monomials of degree above \(n\) by
[Nicolas–Serre, Theorem 5.1](https://arxiv.org/pdf/1204.1036).
The first-coefficient functionals of the remaining odd monomials
span the dual on these powers. Indeed all odd Fourier coefficients
are obtained from the odd Hecke order by M2, and they separate odd
series. Any multiple of 2 in this order acts by zero on the integral
reduction. The square matrix is therefore invertible. This proves
the first assertion.

For (23) apply \(T_2^j\) first. Along any nonvanishing matrix path
modulo \(2^{t+1}\) the sum of the entry valuations is at most \(t\).
A step from \(l\) to \(i\) of cost \(w\) satisfies
\[
       i\le l/2+w/6,\qquad 3\log_2(2i/l)\le w.
\]
Indeed if \(z=2i-l>0\), then \(w\ge4z-1\ge3z\) and
\(1+z/l\le2^z\). Put \(R=D/2^j\). Since the output index is positive,
\(R\ge2^{-t/3}\). By iteration every possible output index is at
most \(R+t/6\). The same cap holds throughout the subsequent odd
steps since these add at most \(w/12\) per step and the total budget
is \(t\).

Put \(B'=\lfloor R+t/6\rfloor\). We may truncate the matrices of the
odd steps to this many rows and columns (or to \(d\) if smaller).
Any path discarded this way contributes zero modulo \(2^{t+1}\).
Let \(H\) be the largest height of an odd exponent \(\le B'\).
Every block of \(H+1\) odd operators in this truncation is divisible
by 2. Modulo two they strictly lower degree, and the nilpotence
bound applies also to \(\delta^{2^a e}\) by commutation with
Frobenius. Hence \(n=u+v\le(t+1)H+t\).

For \(t=1\),
\[
 E(n)\le5+16s(H)\le5+36(B'-1)\le36R .
\]
For \(t\ge2\), bounding \(n^2\) by
\(2(t+1)^2 H^2+2t^2\) gives
\[
 \frac{E(n)}R\le18(t+1)^2+
 (1+3t(t+1)^2+8t^2)2^{t/3}\le36^t .
\]
The last comparison holds at two, and each summand grows by a
factor below 6 per step, by degree at most three and
\((3/2)^3 2^{1/3}<6\). This proves (23).

### From the two estimates to a projector

Induct on the valuation \(b\) of the coefficient in (21).
Take \(D=\lfloor d/36^b\rfloor\), the case \(D=0\) being automatic.
For a term of valuation \(a<b\), induction gives
\(2^j E(u+v)>d/36^a\ge36^{b-a}D\). By (23) the monomial kills
the first \(D\) inputs modulo \(2^{b-a+1}\). Thus after discarding
all such terms and dividing the remaining relation by \(2^b\), it
kills those inputs modulo two. Assertion 1 proves (21), including
the base step.

Put \(\mathfrak m=(2,U,X,Y)\). Since \(E(n)\le 1+4n^2\le36^n\),
(21) implies
\[
                  \ker\Phi\subseteq\mathfrak m^{1+\lfloor\log_{36}d\rfloor}.
\]
Take a polynomial \(F\) representing \(2^cP\), \(c=c(P)\).
The two polynomials \(F\) and \(F-2^c\) each have \(\mathfrak m\)-order
at most \(c\), by evaluation on characters on opposite sides of the
split and the valuation bounds after (22). Their product is a nonzero
kernel polynomial. Orders add because the associated graded ring
is a polynomial ring over \(\mathbb F_2\) in the initial forms of the
four generators. This gives (20). \(\square\)

## The slope-three line

**Theorem M14 (Sharp local denominator and the odd obstruction).**
Let \(L=\lfloor\log_2 d\rfloor\), and let \(P_\lambda\in A_2\)
project to the slope-three line of M4. Then
\[
 c(P_\lambda)=3L,\qquad
 v_2\big(a_1(P_\lambda h_{2^L})\big)=-3L.                       \tag{24}
\]
If a projector \(P\) of rank \(s\) contains this line, then
\(c(P)\ge3(L-s+1)\). If \(k=2^a\), \(a\ge5\), and the line itself
is a rational component, then
\[
 M(P_\lambda)_{\rm odd}\ge
             \sqrt2\,e^{-0.35k}(k/16)^{(k-7)/2}.               \tag{25}
\]
In particular a rational slope-three line with only a power of two
as denominator is excluded throughout this family.

*Proof.* Write \(\ell(i)=\lfloor\log_2 i\rfloor\) and use the basis
\(e_i=2^{3\ell(i)}h_i\). Then \(V=T_2/8\) is integral by (22).
Indeed a step \(l\to i\) needs valuation at least
\(3(1+\ell(i)-\ell(l))\). This is automatic for \(2i\le l\).
Otherwise \(\ell(2i)-\ell(l)\le2i-l\), and \(4(2i-l)-1\)
suffices with strict inequality for \(2i-l>1\).
Thus the reduction is upper triangular, with diagonal zero except
for the first entry. This entry is one since the second coefficient
of \(h_1\) is \(240(K-3)-24\). For even \(l\), the only surviving
row is \(l/2\), with unit entry by ordinary halving modulo two.
For \(l=1\) only the first entry survives.

Consequently \(V^{2^n}\) tends to \(P_\lambda\). Over the scaled
lattice the simple unit factor and its complement split integrally
by Hensel and Bézout. The unit tends to one under these powers and
the complementary part reduces to a nilpotent matrix. The limit is
integral in this basis and sends \(e_{2^L}\) to \(e_1\) modulo two.
Undoing the scaling gives the bound \(3L\) on every denominator
and equality in the indicated coefficient, since only \(h_1\)
starts at \(q\). Preservation of the integral cusp lattice is
equivalent to membership in \(T\) by the same coefficient pairing
as for M11.

On the rank-\(s\) summand selected by \(P\), write the characteristic
polynomial of \(V\) as \((t-\alpha)g(t)\) with
\(\alpha=\lambda(T_2)/8\). It has coefficients in \(\mathbb Z_2\)
by integrality of all the roots. All roots of \(g\) reduce to zero,
so \(g(\alpha)\) is a unit. Therefore
\(P_\lambda=P g(V)/g(\alpha)\) and
\(3L\le c(P)+3(s-1)\).

In the dyadic weights \(2^L=k/16\). If \(P_\lambda\) is rational,
(24) forces \(m\ge2^L\), since a combination supported below this
index has zero first coefficient on \(h_{2^L}\). Apply (17) and
divide by \(2^{3L}\) to get (25). For \(k\ge64\) the right side is
greater than one, using \(\log(k/16)\ge\log4\). For \(k=32\) the
exclusion follows below. \(\square\)

## Exact comparison in two weights

**Proposition M15 (Discriminant and trace test).**
At \(k=32,64\) there is no nontrivial rational idempotent.

*Proof.* The rows in the [checker](check_maeda_projectors.py) divided
by \(E\) are the coordinates of a basis of \(\mathcal L\) on the first
\(d\) operators. The inverse coordinate matrix is integral. Each row
gives an element whose characteristic polynomial on the cusp space is
monic integral, hence an algebraic integer in \(A\). The trace
discriminant of each lattice is squarefree. The following table compares
the upper bound from (19) with the least floor of the square root in
the first bound of (17), even allowing the largest \(r(d-r)\) and
all \(m>\sqrt d\).

| Weight | Lattice exponent \(E\) | Lower bound on \(M(P)\) |
|---:|---:|---:|
| 32 | 24 | 102655 |
| 64 | 130427781120 | 2265794566985540 |

The inequalities are incompatible. The calculations use neither a
transitivity input nor a factorization of the \(T_2\) polynomial.
\(\square\)

### Replay and limits

Run from the root with CPython 3.12.3, python-flint 0.9.0 and
FLINT 3.6.0.

    .venv/bin/python research/arithmetic/check_maeda_projectors.py

The checker constructs the \(h_j\) from Jacobi's series for the
cube of the Euler product and the \(E_4\) series. For \(T_p\) the
first \(pd\) coefficients suffice, using
\(a_n(T_p h)=a_{pn}(h)+p^{k-1}a_{n/p}(h)\). It uses
\(T_4=T_2^2-2^{k-1}\), computes the regular trace by summing diagonal
entries, verifies the listed prime factors of each lattice discriminant
by exact primality tests and compares the squared bounds with integers.
The lattices were found by adjoining integral elements from kernels
of the reduced trace pairing. Only the displayed basis data in the
checker enter the proof. Corruptions of a basis entry, squarefreeness
and primality are rejected. The split control \(t^2=8t\) has projector
\(t/8\) attaining equality in the trace bound.

The internal run also checked (22), strict lowering, and (24) on
all weights divisible by four from 12 to 128 and on 256, 512 and
1024. It uses the different basis \(16^j h_j\) of M4 for this check.
There \(V\bmod2=\operatorname{diag}(1,0,\ldots,0)\), so a power of
exponent at least \(4d+8\) kills the complementary summand modulo
\(2^{4d+8}\). The unit factor is immaterial for valuations. Undoing
the change of basis costs at most \(4(d-1)\) digits, so entries
vanishing at that precision cannot contribute a denominator.
The binary estimate at \(t=1\) was checked for both indices below 80.
These controls supplement the proofs of M11–M14.

The [one-orbit question M6](MAEDA_PERIOD_ORDERS.md) remains open
even for the unrestricted dyadic sequence. Equations (17)–(21)
rule out small denominators. They allow a component with large
congruence exponent. In particular M14 cannot be applied to a
higher-degree rational orbit as if its projector were \(P_\lambda\).
The next issue is whether the exponent of the normalization, or
the part of it realized by rational idempotents, satisfies a global
upper bound strong enough for (17) or (18). No independent replay,
formal verification, priority or external review is claimed.
