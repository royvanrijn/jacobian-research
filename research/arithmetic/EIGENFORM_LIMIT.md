# A transcendental limit of classical eigenforms

The sequence below converges uniformly in all Fourier coefficients.
At each step a translated eigenvector meets the first corner of a
larger block. Translation changes the newly exposed digit by one.
Taking the other conjugate at the smaller weight cancels exactly this
change. Either root at each step of the recursion below works
simultaneously for \(T_3\) and \(T_5\).

## The sequence

Use \(v=v_2,\ v(2)=1\) and a fixed embedding in \(\overline{\mathbb Q}_2\).
Let \(L_n\) be the unramified extension of \(\mathbb Q_2\) of degree
\(2^n\) in this closure and \(E=\widehat{\bigcup_{n\ge0} L_n}\subset
\mathbb C_2\). Write \(\mathcal O\) for its valuation ring. The value
group is \(\mathbb Z\) and the residue field is the union of the finite
residue fields, since completion changes neither. Use zero-based
Teichmüller digits in this ring.

Fix \(e=1\) or \(0\). Starting at \(r_1=1,\ x_0=1\), set
\[
 p_n=2r_n,\qquad r_{n+1}=r_n+2^{p_n},\qquad
 t_n=3r_n+2-2e,\qquad K_n=t_{n+1},\qquad k_n=4K_n+2e .
\]
Choose either solution in \(\overline{\mathbb F}_2\) at each step of
\[
                 \boxed{x_n+x_n^{-1}=x_{n-1}^{-1}.}             \tag{1}
\]
Take \(f_n\) to be the unique normalized level-one cusp eigenform of
weight \(k_n\) with
\[
  v(a_2)=s_n=6r_n+3-3e,\qquad \overline{2^{-s_n}a_2}=x_n .
\]
For \(e=1\) the weights start at \(62,12350,12\cdot 2^{2058}+12350\).
This is [QF3](BUZZARD_FIELDS.md#an-iterated-merger) with \(u=3\).
Indeed \(K_n=t_n+3\cdot2^{p_n}\). The QF3 factor at each positive
stage is reciprocal, so induction in (1) gives a root of that simple
factor, of degree \(2^n\). The simple residue root lifts uniquely to a scaled
\(T_2\)-eigenvalue, and its eigenline has a unique normalized form.
The local coefficient field is \(L_n\).

**Theorem KR4 (Persistence and transcendence).**
For either \(e\) and every chain (1), \(f_n\) converges in the supremum
norm on coefficients to a normalized system \(f_\infty\in\mathcal O[[q]]\).
For \(b_3=7,\ b_5=9\),
\[
 \begin{aligned}
 \inf_{j\ge1}v(a_j(f_\infty)-a_j(f_n))&\ge p_n+2,\\
 v(a_\ell(f_\infty)-a_\ell(f_n))&\ge p_n+b_\ell+1
                                \quad(\ell=3,5).
 \end{aligned} \tag{2}
\]
For each \(\ell\), the digit at \(p_n+b_\ell\) in the limit has
degree exactly \(2^n\) over \(\mathbb F_2\), and all earlier digits
belong to the residue field of \(L_{n-1}\). In particular
\[
 a_3(f_\infty),\ a_5(f_\infty)\notin\overline{\mathbb Q}_2,
 \qquad
 \overline{\mathbb Q_2(a_3(f_\infty))}
 =\overline{\mathbb Q_2(a_5(f_\infty))}=E,
\]
where the last two bars mean topological closure. The series is
killed by \(U_2\) and is an eigenvector for every odd Hecke operator
at the limiting weight. It defines a continuous character of the
classical completed Hecke algebra specified below.

For comparison, [Coleman–Stein, Theorem 2.1](https://wstein.org/papers/padictwist/padictwist_v15.pdf#page=3)
approximates a Teichmüller twist of a fixed classical finite-slope
form at level \(Np^t,\ t\ge1\). This includes removing its coefficients
at multiples of \(p\). Such a target retains a finite local field.
Here the approximants have level one, and their fields grow.
[KR1](KRW_TWO.md) gives subsequential compactness, which alone
cannot give (2). For example \(2^n\) times a primitive Teichmüller
unit of \(L_n\) tends to zero.

## Translating a finite column

Use the matrices of [KR1–KR2, (3)–(12)](KRW_TWO.md#odd-hecke-matrices).
The argument uses the interpolation and splitting there, independently
of the resolvent bound. Coordinates at parameter \(K\) are the powers
\(B^K A^e G^j,\ j\ge1\). Write \(D_h\) for the operator at odd index
\(h\), and
\[
 c_\ell(Z)=1+\ell^{4Z+2e-1},\qquad
 S_\ell(Z)=2^{-b_\ell}(D_\ell(Z)-c_\ell(Z)1).
\]
For either matrix write \(H_d(a,b)\) for its offset \(d\) at column
\(a\), parameter \(a+b\). We need its analytic extension in **both**
variables, including where a row would have nonpositive index.

For \(1\le j<K\) put \(a=j,\ b=K-j\). Then
\[
                   H_d(a,b)=0\quad\text{if }j+d\le0.            \tag{3}
\]
In fact the analytic Fricke identity \(H_d(a,b)=H_{-d}(b,a)\)
holds on the integral bidisc by the product grid of sufficiently
large integers and the one-variable identity theorem twice. On the
right the column is \(K-j>0\) and the row is \(K-j-d\ge K\).
The interpolant there agrees with the Fourier formula by KR1 (3)–(5),
since both indices are positive. That column is a level-two cusp form
of weight \(4K+2e\), and its image lies in the span of columns
\(1,\ldots,K-1\). This proves (3). Rows above \(K-1\) in the original
column vanish for the same cusp-space reason.

Write \(p=p_n,\ P=p_{n+1},\ H=2^p,\ K=K_n,\ K'=K_{n+1}\).
We have \(K'-K=3\cdot2^P,\ P-p=2H\ge8\). Let \(R_H\) shift a column
vector forward \(H\) places, filling with zeros on the left. For any
\(Z\) in a finite unramified extension with \(v(Z-K')\ge P\), on
vectors supported in \([1,K-1]\) we have
\[
 \begin{aligned}
 D_h(Z)R_H-R_HD_h(K)&\equiv0\pmod{2^{p+2}},\\
 S_\ell(Z)R_H-R_HS_\ell(K)&\equiv 2^p R_H\pmod{2^{p+1}}.
 \end{aligned} \tag{4}
\]
Indeed the entry at output \(i\ge1\), input \(j\), is the difference
of \(H_d\) at
\[
  (a+H,b+Z-K-H),\quad (a,b),\qquad d=i-H-j .
\]
For \(i\le H\) this uses exactly (3). For \(D_h\), the nonconstant
falling-product coefficients have valuation at least two by KR1 (4).
Each product changes by a multiple of \(2^p\), uniformly in \(h,d\).
For \(S_\ell\), [KR2 (8)](KRW_TWO.md#the-two-normalized-odd-operators)
is a coefficientwise statement. After dividing the difference by
\(H\) all terms disappear modulo two except the diagonal
\(C(a-4)(b-4)\), \(C\) odd. Both increments divided by \(H\) reduce
to one, so this term gives \(a+b=K\equiv1\bmod2\). The tails still
converge after division by the same falling-product estimate. This
proves (4) on every row.

## One left eigenvector for two weights

Let \(g_n\) be the conjugate of \(f_n\) with residue \(x_n^{-1}\),
given by the involution of \(L_n/\mathbb Q_2\). The first corner
of the next block corresponds to \(g_n\) by (1). We first compare
\(f_{n+1}\) with \(g_n\).

Choose primitive integral coordinate vectors \(V,W\) for \(g_n,f_{n+1}\)
respectively, scaling the eigenlines independently of \(q\)-normalization.
By [KR2, comparison of the last branches](KRW_TWO.md#comparing-the-last-two-branches),
their reductions are supported on the intervals
\[
 I_i=[r_i+1-e,2r_i+1-e]\quad(i=n,n+1).
\]
In the coordinates of \(I_{n+1}\), reversing the last \(|I_n|\)
coordinates, we may write
\[
 \overline{R_H V}=(u,0,0),\qquad
 \bar W=(u,0,x_{n+1}^{-1}u).
\]
Indeed \(I_n+H\) is the initial interval of this length and \(u\)
is an \(x_n^{-1}\)-eigenvector of the symmetric matrix \(M_n\) of
QF3 (8). Its self-pairing \(u^{\mathsf T}u\) is nonzero by simplicity,
since otherwise it belongs to the image of \(M_n-x_n^{-1}\).

Choose \(z\notin\{0,1,x_{n+1},x_{n+1}^{-1}\}\) in a finite residue
extension and lift \((z+z^{-1})/x_n^{-1}\) to \(\omega\) in an
unramified extension. Put \(Z=t_{n+1}+2^P\omega\). Then
\(v(Z-K')=P\) and \(\bar\omega\ne0,1\). In KR2 (11) at stage \(n+1\)
the scaled block has the simple residue eigenvalue \(z\).
The integral similarity and Hensel lift there give a bounded integral
left eigenrow \(\lambda\) supported modulo two on \(I_{n+1}\), with
\[
                  \bar\lambda=(u^{\mathsf T},0,z^{-1}u^{\mathsf T}).
\]
It works simultaneously for every \(D_h(Z)\), since all preserve
the block and commute with its even operator, hence preserve its
simple left line. This gives the same assertion for \(S_\ell(Z)\).
The pairings with \(R_HV,W\) reduce respectively to
\(u^{\mathsf T}u\) and \((1+(zx_{n+1})^{-1})u^{\mathsf T}u\),
both units. No estimate on a basis of eigenvectors is needed.

For \(T=D_h\) or \(S_\ell\), write \(y_g,y_w,y_z\) for its eigenvalues
on these lines at \(K,K',Z\). Then
\[
 \begin{aligned}
 (y_z-y_g)\lambda R_HV&=\lambda(T(Z)R_H-R_HT(K))V,\\
 (y_z-y_w)\lambda W&=\lambda(T(Z)-T(K'))W .
 \end{aligned}
\]
The second right side has valuation at least \(P+2\) for \(D_h\)
and \(P\) for \(S_\ell\), by KR1 (5) and KR2 (10).
Thus (4) gives
\[
 \begin{aligned}
 a_h(f_{n+1})&\equiv a_h(g_n)\pmod{2^{p+2}}\quad(h\text{ odd}),\\
 a_\ell(f_{n+1})-a_\ell(g_n)&\equiv2^{p+b_\ell}
                                  \pmod{2^{p+b_\ell+1}}.
 \end{aligned} \tag{5}
\]
For the last line the scalar difference \(c_\ell(K')-c_\ell(K)\)
has valuation at least \(P+4\), since \(\ell^4\equiv1\bmod16\).

At stage \(n\) itself, KR2 (11)–(12) gives an auxiliary left row
pairing by units with **both** conjugates. Applying the unshifted
second identity above to each at displacement of valuation \(p\)
and using KR1 (5) gives
\(a_h(g_n)\equiv a_h(f_n)\bmod 2^{p+2}\) for all odd \(h\).
For \(\ell=3,5\) we have more. By KR2 (1),
\(a_\ell(g_n)-a_\ell(f_n)\) is also \(2^{p+b_\ell}\) modulo
\(2^{p+b_\ell+1}\). Adding to (5) cancels the leading difference.
This explains the inverse on the right in (1).

## The limit and its field

All even-index coefficients at stage \(n\) have valuation at least
\(s_n\ge p_n+2\). Indeed \(a_2\) has this valuation,
\(k_n-1>s_n\), and the Hecke recursion at two and multiplicativity
give the assertion. Consequently the successive differences satisfy
both bounds in (2), and completeness gives the limit with the same
bounds. One can even replace \(3\) in \(t_n+3\cdot2^{p_n}\) by
arbitrary positive odd \(u_n\) without changing the limit for fixed
labels (1). At each stage the two classical residue vectors are
identical after scaling, so the same auxiliary row at displacement
\(p_n\) pairs by units with both. KR1 (5) again gives uniform
agreement through modulus \(2^{p_n+2}\), including even indices by
the slope estimate. The sharper second bound of (2) is stated for
the displayed choice \(u_n=3\).

The weights converge in \(\mathbb Z_2\) to \(k_\infty\), given by
\(12(1+\sum_{n\ge1}2^{p_n})+8-6e\). At odd \(h\) the Fourier formula
for \(T_h\) passes to the limit, since each divisor power
\(d^{k_n-1}\) tends to \(d^{k_\infty-1}\) for the odd unit \(d\).
Use the continuous extension of integer powers on \(\mathbb Z_2^\times\),
with the sign determined by parity. The even coefficients vanish,
so \(U_2 f_\infty=0\), and \(a_1=1\).

By (2) the digits up to and including \(p_n+b_\ell\) agree with
those of \(f_n\). [KR2 (1)](KRW_TWO.md) fixes their fields, giving
the asserted degree jumps. For instance the degrees \(2,4,8\) first
occur at \(9,17,2065\) for \(a_3\) and \(11,19,2067\) for \(a_5\).
For either limiting coefficient \(a\), let \(F\) be the closure of
\(\mathbb Q_2(a)\) in \(E\). Each digit of \(a\) lies in the residue field of
\(F\). Indeed if an integral element of \(F\) has residue in
\(\mathbb F_{2^d}\), its powers with exponents \(2^{dj}\) tend to the
Teichmüller lift of that residue. Subtract the lift and divide by two,
then repeat. Thus \(F\) contains Teichmüller units of residue degree
\(2^n\) for every \(n\), each generating \(L_n\). This forces \(F=E\).
A finite extension of \(\mathbb Q_2\) would already be complete, proving
transcendence.

More precisely, take the closure of the \(\mathbb Z_2\)-algebra
generated by the \(T_h\) for odd \(h\) in the product of the local
integer rings over classical normalized level-one cusp eigensystems,
with product topology. Each element gives a value at \(f_\infty\)
by taking the limit of its values at \(f_n\). In fact for given
\(m\), choose \(N\) with \(p_N+2\ge m\). All evaluations at
\(f_n,\ n\ge N\), agree modulo \(2^m\) with evaluation at \(f_N\)
on the generators, hence on polynomials and by closedness on the
entire algebra. Thus the evaluations converge on the whole algebra, and each reduction
of the limit map is continuous because it equals a finite-stage
reduction. This proves the character assertion.
It also works with all classical \(T_h\) included. The closed field
generated by the image is already generated topologically by \(T_3\)
alone. This completes KR4.

## Crystalline trace fields

**Theorem KR5 (Buzzard's Question 4.5).**
At \((N,p)=(1,2)\) the answer to
[Buzzard, Question 4.5, p. 12](https://www.numdam.org/item/AST_2005__298__1_0.pdf#page=13)
is negative. Even with determinant fixed to the cyclotomic character
\(\chi\), for each \(n\ge1\) there is a continuous absolutely irreducible
representation over \(L_n\), crystalline at two, unramified at every
odd prime, whose trace at arithmetic Frobenius at 3 generates \(L_n\).
The same holds at 5 on the very same representation. This assertion
uses only the finite stages of KR2, independently of persistence.

We record the Galois input with conventions. For a normalized newform
of weight \(k\ge2\) and level one take the dual of the two-dimensional
representation in [Kato, §§8.3, 12.3 and (14.10.2)–(14.10.4), pp. 240–241
for the formulas](https://www.numdam.org/article/AST_2004__295__117_0.pdf).
Here the place of the coefficient field lies above 2, the nebentypus
is trivial, and a level-one cusp eigenform is new. The determinant
before dualizing is \(\chi^{1-k}\). The inverse arithmetic Frobenius
polynomial on inertia invariants at each odd prime \(\ell\) is
\(1-a_\ell X+\ell^{k-1}X^2\), so the invariant space has dimension two.
At 2 the crystalline Frobenius polynomial on \(D_{\rm cris}\) has
degree two as well, since the quadratic coefficient is \(2^{k-1}\).
Hence the crystalline period space has the full dimension two,
with no small-weight restriction. Dualizing
gives \(\rho_f\) over the local coefficient field with determinant
\(\chi^{k-1}\) and arithmetic traces \(a_\ell\). Duals and integral
Tate twists preserve crystallinity, by dualizing a crystalline period
basis and multiplying by powers of the cyclotomic period in
\(B_{\rm cris}^\times\).

Here is a short irreducibility test also useful at the limit. Write
\(G\) for the Galois group of the maximal extension of \(\mathbb Q\)
unramified at all odd finite primes, \(c\) for complex conjugation
and \(F_\ell\) for arithmetic Frobenius. Suppose a trace \(T\) on
\(G\) with determinant \(\chi^w\), \(w\in\mathbb Z_2\) odd, satisfies
\[
 v(T(F_3)-1-3^w)=8,\qquad v(T(F_5)-1-5^w)=10.                  \tag{6}
\]
It cannot be the sum of two continuous \(E^\times\)-valued characters
with that product. For otherwise take the character \(\alpha\) which
is \(+1\) on \(c\) and set \(x=\alpha(F_3), y=\alpha(F_5)\).
Compactness puts its image in the units. Since
\[
     T(F_3)-1-3^w=(x-1)(x-3^w)/x
\]
and similarly at 5, both \(x,y\) reduce to one. In the finite image
of \(\alpha\bmod 2^8\) (compact in a discrete group) they belong to the 2-primary subgroup, since
the successive principal unit quotients have exponent two. This
subgroup is cyclic, with both \(x,y\) generators modulo \(2^8\) if
it is nontrivial. Indeed every quadratic quotient is real and
unramified at odd primes. The only possible field is
\(\mathbb Q(\sqrt2)\) by the quadratic discriminant formula, and
3 and 5 are both inert. A nontrivial finite abelian 2-group with
just one quadratic quotient is cyclic, and each element mapping
nontrivially to that quotient generates it.

Now \(v(3^w-1)=1\) and \(v(5^w-1)=2\). The two factors at 3 have
valuations 1 and 7 in some order. Thus \(x\) is nontrivial modulo
\(2^8\) and \(y\) is an odd power of \(x\) there. If \(v(x-1)=7\)
then \(v(y-1)=7,\ v(y-5^w)=2\), giving 9 at 5. Otherwise
\(x\equiv3^w\equiv-1\bmod4\) and \(y\equiv-1\bmod4\), giving 2
at 5. Both contradict (6).

Apply this test with \(w=k-1\) using [KR2 (2)](KRW_TWO.md).
Any invariant line even after scalar extension is one of the
two eigenspaces of \(c\), which are defined over \(L_n\) since
\(\det\rho_f(c)=-1\). The two diagonal characters would violate
the test. Thus \(\rho_f\) is absolutely irreducible. Finally take
\[
           \rho'_f=\rho_f\otimes\chi^{\,1-k/2}.
\]
Its determinant is \(\chi^{k-1+2(1-k/2)}=\chi\). It retains crystallinity
and absolute irreducibility, and has prime-to-two conductor one. Its trace at
\(\ell=3,5\) is \(\ell^{1-k/2}a_\ell(f)\), a rational unit times
a generator of \(L_n\) by KR2. No finite extension of \(\mathbb Q_2\)
contains these traces for all \(n\). This proves KR5.

## A representation over the completed tower

**Theorem KR6 (Limit representation).**
After changes of basis over \(L_n\), the \(\rho_{f_n}\) converge
uniformly on \(G\) to a continuous absolutely irreducible
\(\rho_\infty:G\to\mathrm{GL}_2(E)\) with determinant
\(\chi^{k_\infty-1}\) and traces \(a_\ell(f_\infty)\) at all odd
Frobenii. The same holds for the fixed-determinant twists, with
determinant \(\chi\) and traces multiplied by \(\ell^{1-k_\infty/2}\).
Neither limit descends to \(\overline{\mathbb Q}_2\). No crystallinity
claim is made for the limits.

Indeed let \(T_n=\operatorname{tr}\rho_{f_n}\). By (2) and
[Chebotarev, Theorem 28.9 in the MIT notes](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf),
the \(T_n\) are uniformly Cauchy on \(G\). Every conjugacy class
in every finite quotient of \(G\) occurs at an odd unramified prime,
so the conjugates of the \(F_\ell\) are dense and each closed
precision bound carries over. Write \(T=\lim T_n\). The determinants
converge uniformly too, by uniform continuity of unit powers with
respect to the exponent. Equation (6) passes to \(T\) with
\(w=k_\infty-1\).

Diagonalize \(c\) with entries \(1,-1\) at each finite stage. Then
\[
 A_n(g)=\tfrac12(T_n(g)+T_n(cg)),\qquad
 D_n(g)=\tfrac12(T_n(g)-T_n(cg))
\]
are the diagonal entries. The product of upper and lower entries is
\[
 B_n(g)C_n(h)=A_n(gh)-A_n(g)A_n(h)=:Q_n(g,h).
\]
Thus \(A_n,D_n,Q_n\) converge uniformly, with limits \(A,D,Q\).
If \(Q\) vanished identically, \(A,D\) would both be multiplicative
by matrix multiplication, using \(Q_n(h,g)\) for the other diagonal.
They would have product \(\chi^w\) by the determinant formula and
sum \(T\), contrary to (6).

Fix \(g_0,h_0\) with \(Q(g_0,h_0)\ne0\). For all sufficiently large
\(n\), normalize by diagonal conjugation to \(B_n(g_0)=1\). Then
\[
 C_n(h)=Q_n(g_0,h),\qquad B_n(g)=Q_n(g,h_0)/Q_n(g_0,h_0).
\]
This gives uniform convergence of the matrices. Multiplication and
determinant pass to the limit. Neither coordinate axis is invariant
since \(Q(g_0,h_0)\ne0\), and these are the only lines preserved by
\(c\) over any extension. This proves absolute irreducibility.
The integral twist exponents tend to \(1-k_\infty/2\), giving the
twisted statement. The trace at 3 prevents algebraic descent in
both cases.

For context, [Khare–Larsen–Ramakrishna, Theorem 3.10 and Corollary
4.4](https://arxiv.org/pdf/math/0404254) construct a transcendental
representation at \(\ell\ge5\) with algebraic traces on a density-one
set of primes. Their descent criterion for finitely ramified
irreducible representations assumes algebraic traces on such a set.
KR6 has finite ramification and gives specific transcendental traces.

## Checks and review scope

The only finite calculation required for persistence is the coefficient
table of KR2 (8). Run the [checker](check_krw_two.py) from the root
with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python -B research/arithmetic/check_krw_two.py
~~~

The internal run passed the table and damaged-entry control and the
earlier four classical examples. For a check independent of the
translation calculation, the same classical adjugate method as in
[KR2, Replay and scope](KRW_TWO.md#replay-and-scope) gives the following
two comparisons at \(u=3\). Use the same slopes and normalizing
heights \(y\) as for \(u=1\), in the corresponding order. The first
squares now have size five and the second ones size twenty. For the
latter the same tail bound applies. The two values of \(y\) per
comparison are also checked by integral scaling and the simple unit
root of the scaled determinant.

| Weights | Slopes | \(y\) | Direct corner differences at 3 and 5 | Inverse corner differences |
|---|---|---|---|---|
| 62 to 12350 | 6, 30 | 0, −80 | \(512,2048\) | \(0,0\) |
| 68 to 12356 | 9, 33 | −6, −110 | \(512,2048\) | \(0,0\) |

Differences are reduced modulo \(1024,4096\) respectively. With
\(X\) a primitive fifth root at the larger weight, the direct
comparison sends the smaller cyclotomic generator to the Teichmüller
lift of \(\bar X+\bar X^{-1}\). Three iterations of the sixteenth
power suffice modulo \(4096\), since a principal unit gains at least
one bit per squaring. Its cube-root equation is checked. The inverse
comparison uses its square. The two choices give different answers,
so the comparison detects a swapped branch.

These are internal proofs using BC1, QF3 and KR2. The two small
comparisons test the sign and precision only. Independent review
should check (3) at the cut, the division in (4), the two unit
pairings, the cyclotomic convention, the quadratic quotient argument
and the passage from traces to matrices. No independent replay,
formal verification, external review or priority claim is recorded.
