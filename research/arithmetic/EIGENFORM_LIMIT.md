# A transcendental limit of classical eigenforms

The sequence below converges uniformly in all Fourier coefficients.
At each step a translated eigenvector meets the first corner of a
larger block. Translation changes the newly exposed digit by one.
Taking the other conjugate at the smaller weight cancels exactly this
change. Either root at each step of the recursion below works
simultaneously for \(T_3\) and \(T_5\).

The limit has an absolutely irreducible Galois representation.
[KR7](#a-single-frobenius-trace-generates-the-tower) shows that for
a density-one set of primes a single Frobenius trace generates the
entire completed coefficient field topologically.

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

## A single Frobenius trace generates the tower

**Theorem KR7 (Density-one generators).**
There is one set of odd primes of natural and Dirichlet density one
such that for **both** \(e\) and **every** chain (1), each prime
\(\ell\) in the set satisfies
\[
 \boxed{\quad a_\ell(f_\infty)\notin\overline{\mathbb Q}_2,\qquad
       \operatorname{cl}_E\mathbb Q_2(a_\ell(f_\infty))=E.\quad}       \tag{7}
\]
Both KR6 representations are strongly absolutely irreducible, meaning
that they remain absolutely irreducible on every open subgroup.
The same primes work for the fixed-determinant traces.

The point is to put **all** algebraic traces in a single finite
extension. Testing one finite extension at a time would give a
countable union of density-zero sets, which could contain every prime.
One coefficient automorphism then detects the entire exceptional set
by a comparison of two representations. We give the general argument
first, followed by an explicit choice of automorphism for (7).

### A trace dichotomy

**Proposition (Trace dichotomy).**
Let \(F\) be a number field, \(p\) any rational prime, and
\(\rho:G_F\to\mathrm{GL}_d(\mathbb C_p)\) a continuous representation
unramified outside finitely many places. Assume its restriction to
every open subgroup is irreducible. Exactly one of the following holds.

1. The representation has a model over a finite extension of \(\mathbb Q_p\).
2. The unramified places with trace transcendental over \(\mathbb Q_p\)
   have natural and Dirichlet density one.

In particular a single transcendental trace, even at a group element
not specified by a prime, forces the second case.

For ordinary irreducibility, [the general density theorem](FROBENIUS_TRACE_DENSITY.md)
shows that in the absence of descent, nonzero algebraic traces have
density zero. The transcendental density is then the proportion of
components supporting the trace, with sharp lower bound \(1/d^2\).

Write KLR for [Khare–Larsen–Ramakrishna, arXiv:math/0404254v1](https://arxiv.org/pdf/math/0404254).
Their Corollary 4.4 gives descent assuming algebraic traces on a
density-one set. Here positive upper natural density of algebraic
traces suffices under strong irreducibility. The comparison with a
finite twist is related to [Rajan's theorem as stated by Patankar–Rajan,
§2 and Theorem 3](https://arxiv.org/pdf/1609.09724), where the
coefficient field is local and one algebraic monodromy group is
connected. We prove the comparison needed over \(\mathbb C_p\)
directly.

**One field for algebraic traces.**
Conjugate the compact image \(\Gamma\) into
\(\mathrm{GL}_d(\mathcal O_{\mathbb C_p})\) by KLR Lemma 2.2.
Each reduction modulo \(p^j\), \(j\ge1\), has finite image by
compactness and discreteness. The kernel in \(\Gamma\) at \(j=1\)
is pro-\(p\), since successive congruence quotients embed in additive
matrix groups of characteristic \(p\). This kernel is the Galois
group of a pro-\(p\) extension of the number field cut out by the
first reduction, unramified outside a finite set.
It is topologically finitely generated by the Hermite–Minkowski
consequence used in the proof of KLR Corollary 4.4. Indeed there are
only finitely many cyclic degree-\(p\) subextensions. For each
nontrivial continuous homomorphism to \(\mathbb Z/p\), choose an element
outside its kernel. If the closed subgroup they generate
were proper, its image would be proper in some finite
\(p\)-group quotient, hence contained in a normal subgroup of
index \(p\), contradicting the choice.
Adjoining coset representatives gives finite topological generators
of \(\Gamma\).

Here is a direct construction of the Noetherian algebra needed for
KLR Lemma 4.3. List the entries \(b_i\) of those generators and their
inverses. Let \(k\) be the finite field generated by their residues,
and let \(W(k)\) be its unramified Witt ring in \(\mathbb C_p\).
Take the image \(S\) of
\[
 W(k)[[X_1,\ldots,X_s]]\longrightarrow\mathcal O_{\mathbb C_p},
 \qquad X_i\longmapsto b_i-[\bar b_i].
\]
Each variable maps to an element of positive valuation. Evaluation
is continuous for the maximal-ideal topology on the source, which is
compact as an inverse limit of finite rings. Thus \(S\) is closed.
As a quotient it is a complete Noetherian local domain with residue field
\(k\). It contains every matrix entry of \(\Gamma\) by density of
words, hence every trace. This avoids any assumption on residual
irreducibility.

Every algebraic trace is integral over \(W(k)\) since it has
nonnegative valuation. KLR Lemma 4.3 (Sen's argument) puts all such
elements of \(S\) in **one** finite extension \(L/\mathbb Q_p\).
Here is why the bound is uniform. The Cohen structure step in the
lemma makes \(S\) module-finite over a subring
\(S_0\simeq W(k)[[u_1,\dots,u_r]]\). Put \(K=\operatorname{Frac}W(k)\)
and \(K_0=\operatorname{Frac}S_0\). The only elements of \(K_0\)
algebraic over \(K\) are in \(K\). Indeed \(K_0\) embeds in an
iterated Laurent series field over \(K\). After extending the
constants to \(\bar K\), every root of a nonzero polynomial over
\(K\) is constant. For \(b\in\operatorname{Frac}S\) algebraic
over \(K\), its minimal polynomial over \(K_0\) divides the one
over \(K\). Its coefficients are therefore algebraic over \(K\),
so they lie in \(K\). Hence
\[
 [K(b):K]=[K_0(b):K_0]\le [\operatorname{Frac}S:K_0]<\infty .
\]
This bound applies also to primitive elements of finite composita
of such extensions inside \(\operatorname{Frac}S\). A compositum
of maximal degree thus contains them all.

**Choosing a conjugate.**
If the first case fails, KLR Corollary 4.4 supplies a transcendental
Frobenius trace \(t\) by contraposition. If a transcendental trace
is already given, we may take it as \(t\) directly.
Choose \(z\in\overline{\mathbb Q}_p\) with
\(v_p(t-z)>v_p(t)+1\), normalizing \(v_p(p)=1\).
By the [fixed-field theorem of Ax, p. 417 and §3](https://math.bu.edu/people/jsweinst/AWS/Files/AxZerosOfPolynomialsOverLocalFields.pdf),
\(\mathbb C_p^{G_{L(z)}}=L(z)\) since \(L(z)\) is a complete
characteristic-zero local field. Some \(\sigma\in G_{L(z)}\)
moves \(t\). Its isometric action gives
\[
                 1<v_p(\sigma(t)/t-1)<\infty .
\]
In this ball there is no nontrivial root of unity. Otherwise taking
a power gives a root of prime order \(q\) still in the ball, whereas
the product of \(1-\zeta\) over the primitive \(q\)-th roots is \(q\)
of valuation at most one. Hence \(\rho^\sigma=\sigma\circ\rho\)
cannot be isomorphic to \(\rho\otimes\eta\) for any finite-order
character \(\eta\). The trace ratio at the chosen element would be
a root of unity. Meanwhile \(\sigma\) fixes all algebraic traces.

**No component of trace equality.**
Use the block sum \(R=\rho\oplus\rho^\sigma\) over \(\mathbb C_p\).
Let \(H\) be its Zariski closure and
\(U=R^{-1}(H^\circ)\) the open normal subgroup over the identity
component. Indeed the components are finitely many closed cosets,
so their preimages are closed and open. On the block diagonal group
put \(D(A,B)=\operatorname{tr}A-\operatorname{tr}B\), a regular
function given by a difference of diagonal sums on the ambient
matrix space. Its zero locus in \(H\) is conjugation invariant.
Every component meets \(R(G_F)\) by Zariski density. Vanishing on
one component would therefore give some \(g\in G_F\) with
\[
  \operatorname{tr}(\rho(g)\rho(u))
    =\operatorname{tr}(\rho^\sigma(g)\rho^\sigma(u))
                      \qquad(u\in U).                              \tag{8}
\]

The two restrictions to \(U\) are irreducible, since applying
\(\sigma^{-1}\) transports invariant subspaces back. If inequivalent,
the span of the pairs \((\rho(u),\rho^\sigma(u))\) is
\(M_d(\mathbb C_p)\oplus M_d(\mathbb C_p)\). To see this, write
\(V,W\) for the two modules and take a tuple of their respective
basis vectors in \(V^d\oplus W^d\). Its orbit spans that whole
module. Otherwise the quotient by the span admits a simple quotient,
necessarily \(V\) or \(W\). By Schur's lemma the composite map is a
nonzero scalar combination of the projections onto copies of that
module, which cannot kill the tuple. Identifying a matrix with its
columns proves the span assertion. Taking the linear combination
giving \((\rho(g)^{-1},0)\) in (8) would give \(d=0\) in
characteristic zero.

After conjugating, the representations thus agree on \(U\).
For \(h\in G_F\), normality implies that
\(\rho(h)^{-1}\rho^\sigma(h)\) commutes with \(\rho(U)\).
It is scalar, and the scalars form a character trivial on \(U\),
hence of finite order. This contradicts the choice of conjugate.
So \(D=0\) has positive codimension in every component.

**Density.**
The continuous block sum is finitely ramified. KLR Theorem 2.4
gives Dirichlet density zero for trace equality, which includes
every algebraic trace. For natural density, KLR Proposition 2.3
on the compact image of \(R\) gives
\[
       \mu\{v_p(D)\ge j\}\longrightarrow0
\]
for normalized Haar measure \(\mu\). This is also the measure
argument in the published proof of Theorem 2.4
(*Math. Res. Lett.* **12** (2005), p. 689, with Lemma 4.3
renumbered 3.4 on p. 694). For each fixed \(j\ge1\) the displayed
condition comes from a union of classes in the finite image of
\(R\bmod p^j\). By [finite Chebotarev, Lenstra, Theorem 3.1,
p. 3](sources/lenstra-chebotarev-density-notes.pdf), its natural
density among primes of \(F\) equals that Haar measure. This bounds
the upper natural density of algebraic traces for every \(j\).
Letting \(j\) increase proves the second case. The cases exclude
each other since a model over a finite extension has algebraic
traces.

The argument from (8) through the density calculation works for
any two continuous finitely ramified representations of the same
dimension over \(\mathbb C_p\) irreducible on every open subgroup.
Unless they differ by a finite character twist, equality of their
Frobenius traces has natural and Dirichlet density zero. The choice
of conjugate was needed to capture every algebraic trace by that
one equality.

### Strong irreducibility at two

Apply the proposition to the pullback of KR6 to \(G_{\mathbb Q}\).
We check strong irreducibility on the quotient \(G\) used in (6),
since open subgroups map to open subgroups. Work over \(\mathbb C_2\).
If some open subgroup preserved a line, so would its open normal
core \(N\). All translates of the line would be \(N\)-stable,
and there are at least two by absolute irreducibility.

If there are at least three, \(N\) acts by scalars, giving finite
projective image. Then some positive power of \(\rho_\infty(F_3)\)
is scalar, so its eigenvalue ratio \(\zeta\) is a root of unity and
\[
       \frac{a_3(f_\infty)^2}{3^{k_\infty-1}}
                 =2+\zeta+\zeta^{-1}.
\]
Since the denominator is in \(\mathbb Q_2^\times\), this makes
\(a_3(f_\infty)\) algebraic over \(\mathbb Q_2\), contrary to KR4.

If there are exactly two translates, the action on the pair gives
a nontrivial continuous quadratic character of \(G\). Every element
interchanging the lines has trace zero. The only possible quadratic
fields are \(\mathbb Q(\sqrt d)\) for \(d=-1,2,-2\), by their
discriminants. The respective pairs of character values at \(3,5\)
are \((-,+),(-,-),(+,-)\). Each would force one of the two KR4
traces to vanish. This proves strong irreducibility, preserved by
scalar twists. Now KR4 rules out the finite model in the proposition.

### Closed fields and simultaneous choices

In fact every \(a\in E\) satisfies
\[
 a\notin\overline{\mathbb Q}_2
   \quad\Longleftrightarrow\quad
 \operatorname{cl}_E\mathbb Q_2(a)=E.                               \tag{9}
\]
Scale to an integral element by a power of two. Each Teichmüller
digit has residue degree a power of two. If the degrees are bounded
by \(2^m\), every lift lies in \(L_m\), which is complete, so
\(a\in L_m\). Otherwise the digit extraction in KR4 puts lifts
of unbounded degrees in the closed field generated by \(a\).
These generate a cofinal subsequence of the nested \(L_n\), forcing
that closed field to equal \(E\). An algebraic element generates
a complete finite extension, proving the converse.

This also gives the explicit conjugate for KR7 without the
fixed-field theorem of Ax. All algebraic traces belong to
\(L\cap E\), a finite extension of \(\mathbb Q_2\) contained
in some \(L_m\) by the digit argument applied to a finite basis.
Choose a lift \(\varphi\in G_{\mathbb Q_2}\) of residue Frobenius.
It acts on \(E\) by squaring the residues of the Teichmüller
digits. Thus within \(E\), \(\sigma=\varphi^{2^m}\) fixes exactly
\(L_m\) and \(\sigma^2\) fixes exactly \(L_{m+1}\). In particular
\(\sigma\) fixes a trace precisely when the trace is algebraic.
The determinant in KR6 is \(\mathbb Q_2\)-valued, so any twisting
character relating \(\rho_\infty^\sigma\) and \(\rho_\infty\)
would square to one. This would give \(\sigma^2(a_3)=a_3\),
impossible. The component and density arguments thus apply directly
to this pair after extending scalars to \(\mathbb C_2\).

Finally fix \(e\). At depth \(n\), any two labels \(x_n,x'_n\)
are conjugate under residue Frobenius by the irreducible factor
of degree \(2^n\) in QF3. The last label determines all earlier
ones by (1). Thus the unique exponents modulo \(2^n\) taking
\(x_n\) to \(x'_n\) are compatible and give one automorphism of
the tower, extending isometrically to \(E\). It takes each
\(f_n\) to the corresponding \(f'_n\) by uniqueness, hence takes
one limit to the other. The exceptional set is therefore the same
for every chain at fixed \(e\). Intersecting the two density-one
sets for \(e=0,1\) suffices. The twisting factors
\(\ell^{1-k_\infty/2}\in\mathbb Q_2^\times\) preserve both
conclusions of (7). This proves KR7.

## Tensor constructions and descent

Can a piece of a tensor product recover algebraic coefficients lost
in KR6? There is a test at a single Frobenius, even when the factors
come from different chains. Here algebraic means over \(\mathbf Q_2\).
Classical [Fontaine–Mazur, as formulated by Newton, §2.4](https://people.maths.ox.ac.uk/newton/iisc.pdf#page=5)
requires a model over \(\overline{\mathbf Q}_2\).
KLR Corollary 4.4 tests descent of a finitely ramified irreducible
representation using algebraic traces on a set of Dirichlet density
one. Here the question is which tensor constituents can descend.

For any KR6 limit with determinant \(\chi\), let \(\alpha,\beta\)
be the two eigenvalues at an arithmetic Frobenius \(F_3\). Then
\[
 r=\alpha/\beta,\qquad
 2+r+r^{-1}=(\alpha+\beta)^2/3.
\]
By KR4 and the \(\mathbf Q_2^\times\) twist in KR6, \(r\) is
transcendental. Every open subgroup of \(G_{\mathbf Q}\) contains
\(F_3^m\) for some \(m>0\). Its ratio \(r^m\) survives any scalar
twist and occurs between consecutive eigenvalues of every positive
symmetric power. Thus none of these operations yields a model, even
projectively. On the trace-zero adjoint representation the eigenvalues
are \(1,r^m,r^{-m}\).

**Proposition KR8 (Algebraic constituents of mixed tensors).**

On \(\Gamma=G_L\) for any number field \(L\subset\overline{\mathbf Q}\),
take any finite list \(V_1,\ldots,V_d\) of the KR6 limits with
determinant \(\chi\), restricted to \(\Gamma\) over \(\mathbf C_2\).
Repetitions are allowed. Let \(A\) be any finite-dimensional
representation with an \(\overline{\mathbf Q}_2\)-model and let
\(\xi\) be a continuous \(\mathbf C_2^\times\)-valued character.
Suppose an irreducible subquotient \(U\) of
\[
       \xi\otimes A\otimes V_1\otimes\cdots\otimes V_d
\]
has an \(\overline{\mathbf Q}_2\)-model. Then each choice
of \(e\) and chain in (1) occurs an even number of times, and
\[
                        U\simeq \xi\,\chi^{d/2}\otimes A'
\]
for a constituent \(A'\) of \(A\) over \(\mathbf C_2\). Conversely
such pairings realize these constituents by exterior squares.
This converse asserts occurrence only. For descent the values of
\(\xi\) must themselves be algebraic, by comparing eigenvalues on
\(U\) and \(A'\) at each element.

In particular, with \(A=\xi=1\) only Tate twists descend. Duals
cause no change since \(V_i^\vee\simeq V_i\otimes\chi^{-1}\).
The original untwisted limits can be included by absorbing their
scalar factors in \(\xi\).

*Proof.* Write \(g=F_3^m\in\Gamma\). For the tensor formula we
only use algebraicity of the eigenvalues of \(g\) on \(U\) and \(A\). Let \(\Lambda\) be the
multiplicative group generated by the eigenvalues on all the \(V_i\),
on \(A\) and on \(\xi\). Its quotient by the algebraic elements is
finitely generated and torsion free. Each ratio \(r_i^m\) has nonzero
image. Choose an additive homomorphism
\(f:\Lambda\to\mathbf Z\) vanishing on algebraic elements and nonzero
on all these ratios, by avoiding finitely many rational hyperplanes.

Act on each generalized \(\lambda\)-eigenspace of \(g\) by the scalar
\(f(\lambda)\). This operator preserves every \(g\)-stable subspace
by primary decomposition and passes to quotients. On tensor products
it acts by the sum of the factor operators, since the eigenvalues
multiply even on tensor products of generalized eigenspaces. It acts
by zero on \(A,U\). In eigenbases its operators \(D_i\) on the
\(V_i\) are nonzero traceless diagonals, as \(\det V_i(g)=3^m\).

Write \(U=B/C\) for invariant subspaces in the displayed tensor.
The tuple \(D=(D_i)_i\), acting by the sum on the \(V_i\) slots,
preserves \(B,C\) and acts on \(U\) by the scalar \(-f(\xi(g))\).
So do its simultaneous conjugates under \(\Gamma\). Let \(\mathfrak h\)
be the Lie algebra they generate inside \(\bigoplus_i\mathfrak{sl}(V_i)\).
Its commutator acts trivially on \(U\).

Each projection of \(\mathfrak h\) is full. Indeed it contains \(D_i\)
and is stable under its bracket, so it is the diagonal line together
with zero, one or both off-diagonal root spaces. In the first two
cases the common invariant lines of this projected algebra form a
set of size two or one, permuted by \(\Gamma\). This contradicts
strong irreducibility in KR7, since the stabilizer of a line in this
finite orbit is open.

Thus \(\mathfrak h\) is a sum of diagonal copies of
\(\mathfrak{sl}_2\) on disjoint blocks of indices. Indeed, induct on
the number of projections. The kernel of forgetting the last is an
ideal of the last simple algebra. A full kernel adds a separate block.
For zero kernel the last projection is a surjection from the earlier
sum, hence an isomorphism on one summand and zero on the others
since their images are commuting ideals. The isomorphisms are changes
of basis. To see this, the image of \(\operatorname{diag}(1,-1)\)
has adjoint eigenvalues \(0,\pm2\), so can be conjugated to that
diagonal. The two root vectors are then scaled reciprocally, removed
by diagonal conjugation. In particular \(\mathfrak h\) is perfect
and acts trivially on \(U\).

In these bases conjugation by each \(\gamma\in\Gamma\) preserves the
diagonal algebra on each block, since it preserves the support of
each tuple. Thus the \(V_i(\gamma)\) in a block induce the same
conjugation on traceless matrices and differ by scalars. Equal
determinants make these scalars quadratic characters relative to one
chosen factor. They are continuous since the scalar matrices vary
continuously.

**Which factors can agree.** Such a twist equivalence over \(\Gamma\)
extends to one over \(G_{\mathbf Q}\). Indeed take the open normal
core in \(G_{\mathbf Q}\) of the kernel of the quadratic character.
The two matrices agree there, and conjugation by any global element
therefore gives the same action on this common restriction. By KR7
and Schur's lemma the matrices differ globally by scalars, again
quadratic by determinants. The character is unramified at odd primes.

Write \(h=k_n/2=6r_{n+1}+4-3e\). Since \(r_{n+1}\equiv5\bmod1024\),
we have \(h\equiv31,34\bmod2048\) for \(e=1,0\) respectively.
By [KR2 (2)](KRW_TWO.md), at each stage and hence in the limit the
normalized trace at \(p=3,5\) modulo \(q=512,2048\), respectively,
is \(p^{1-h}+p^h+q/2\). The odd unit powers depend only on the indicated
residue of \(h\). For clarity the pairs of powers and the resulting
traces are
\[
\begin{array}{c|cc|cc}
h & (3^{1-h},3^h)&(5^{1-h},5^h)&t_3&t_5\\ \hline
31&(393,43)&(1177,1613)&180&1766\\
34&(299,137)&(845,921)&180&742 .
\end{array}
\]
Neither coordinate can be the negative of one in the table.
Each nontrivial quadratic character unramified away from two is
negative at 3 or 5 by the list in KR7. Hence the character is trivial
and \(t_5\) forces the same \(e\). Now the coefficient automorphism
relating the two chains at the end of KR7 fixes \(a_3(f_\infty)\).
By KR4 it fixes \(E\) pointwise, so all the labels agree.

The simultaneous \(\mathrm{SL}_2\) on each block preserves \(B,C\)
and acts trivially on \(U\). Indeed the two elementary unipotent
subgroups act by finite exponentials of the sums of the corresponding
nilpotents, and generate \(\mathrm{SL}_2\) by row reduction.
Taking \(-I\) on just one block shows its size is even. Pair within
each block. For each \(\gamma\), divide the common representative
matrix in each block by a square root of \(\chi(\gamma)\). The
resulting determinant-one matrices act trivially on \(U\), so the
remaining action is that of \(\gamma\) on \(A\) with the displayed
scalar twist. More precisely \(B,C\) are stable under this remaining
action, which on the ambient space is a direct sum of copies of the
twisted \(A\). Conversely each pair of
identical factors contains \(\chi\) by alternation. \(\square\)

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

KR4–KR6 are internal proofs using BC1, QF3 and KR2. The two small
comparisons test the sign and precision only. Independent review
should check (3) at the cut, the division in (4), the two unit
pairings, the cyclotomic convention, the quadratic quotient argument
and the passage from traces to matrices.

KR7 and the trace dichotomy are written proofs. Review should check
finite generation of the compact image, the common field for
algebraic traces, (8) on each component, the quadratic characters
at 3 and 5, and simultaneous passage to all chains. No
independent replay, formal verification, external review or priority
claim is recorded.

KR8 uses the strong irreducibility argument and the two trace
congruences. The table follows by modular powering in the two
indicated residue rings. Review the simultaneous eigenvalue weights,
the diagonal Lie algebras and extension of the quadratic characters.
No de Rham property of a limit or general Fontaine–Mazur assertion
is used or proved.
