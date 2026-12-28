# Two Gu–Li twists and a rank-sixteen Cassels–Tate pairing

Let
\[
 m=94574786321691514818630542453164741573=401\cdot1201\cdot q,
 \qquad q=196375809688292829164869970064773 .
\]
For \(E:y^2=x^3+16\) put \(A=E^{(-m)}\), \(B=E^{(-2m)}\).
Use the respective models
\[
 A:y^2=x^3-16m^3,\qquad B:y^2=x^3-2m^3
\]
after dividing the coordinates of the second twist by \(4,8\).
The rank-18 curve \(y^2=x^3-4m\) supplies descent data for these questions.

**Theorem (Ranks and lifting).**

The following groups and ranks are over
\(\mathbf Q\). Write \(C_n=\mathbf Z/n\mathbf Z\).

| Curve | Rank | \(\dim\mathrm{Sel}_2\) | \(\dim\mathrm{Sel}_3\) | \(\Sha[3]\) | \(\Sha[9]\) |
|---|---:|---:|---:|---|---|
| \(A\) | 0 | 0 | 18 | \(C_3^{18}\) | \(C_3^{16}\oplus C_9^2\) |
| \(B\) | 1 | 1 | 1 | 0 | 0 |

Both curves have trivial rational torsion and trivial 2-primary \(\Sha\).
Their analytic ranks equal their rational ranks and both full groups
\(\Sha\) are finite. In particular
\[
 \Sha(A)[3^\infty]\simeq C_3^{16}\oplus C_{3^e}^{\,2}
 \quad(e\ge2),\qquad \Sha(B)[3^\infty]=0 .
\]
The two-descent on \(A\), the entire pairing and the assertion about
\(\Sha(A)[9]\) do not require a Selmer converse or finiteness of \(\Sha\).
The rank-one conclusion for \(B\), the analytic ranks and full finiteness
use [the all-prime converse](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
as an accepted external input. The [scope of its proof audit](MORDELL_RAY_CASSELS_TATE_PAIRING.md#selected-all-prime-route-application-and-proof-audit)
is unchanged. There is no explicit generator of \(B(\mathbf Q)\) here.

The key to the pairing is a stable line of order nine. Its character
interpolates between two twists of the constant and cyclotomic characters.
Duality thus makes the mixed block a sum of two ordinary ideal evaluations,
one in each quadratic field. This block already determines the **rank**
of the full pairing. To find the actual **classes** lifting to nine-Selmer
we compute the remaining block by nine rational cubic norm certificates.

## Two-descent in one cubic field

Write \(\rho^3=2\), \(F=\mathbf Q(\rho)\). The root \(\theta\) of the
Weierstrass cubic is \(2m\rho\) or \(m\rho\), respectively.
Use [Stoll, §4, Lemmas 4.1 and 4.3, Proposition 4.2, Corollary 4.7 and Lemma 4.9](sources/stoll-two-descent-hyperelliptic-jacobians.pdf#page=9)
for a separable monic cubic. The descent map \(x-\theta\) embeds the
two-Selmer group via the local conditions in the squareclasses of \(F\)
of square norm. Valuations are even outside \(2,3,m\).

The order \(\mathbf Z[\rho]\) is maximal. Its discriminant is \(-108\)
and the polynomials of \(\rho,\rho+1\) are Eisenstein at 2 and 3
respectively. The Minkowski bound \(8\sqrt{108}/(9\pi)<3\) and
\((\rho)\) of norm two give class number one. At 2 and 3 total
ramification forces even valuation by the norm. At 1201 the cubic is
irreducible since \(2^{400}\equiv570\pmod{1201}\), again forcing even
valuation. Each \(p=401,q\) is \(2\bmod3\) with splitting type \(1+2\).
Only the degree-two valuation can be odd.

Thus the only possible factors modulo squares are
\[
 u=\rho-1,\qquad b_p=p\pi_p,\qquad
 \pi_{401}=1+6\rho+\rho^2,\quad
 \pi_q=4424621753-8574016828\rho+36172286525\rho^2.
\]
Indeed \(N\pi_p=p\), so \(b_p\) has valuations \(2,1\). The unit rank
is one, \(-1\) has negative norm, and \(u\) of norm one is nonsquare
by reduction modulo \(\rho^2\), where all unit squares are 1.

Over \(\mathbf Q_p\) at either such \(p\) the Kummer image has dimension
one. The index of doubling equals the order of the two-torsion by passing
to a finite quotient by a small pro-\(p\) subgroup. The point at the
rational root \(a\) has degree-one coordinate \(3a^2\) by the derivative
rule (or the limit of \(x-a=y^2/(x^2+ax+a^2)\)). Its degree-two
coordinate \(a-\theta\) has valuation one since the residual roots after
dividing by \(p\) are distinct. Hence the degree-one squareclass must be
\(3^\epsilon\) where \(\epsilon\) is the degree-two valuation modulo two.
The Legendre symbols of the degree-one units after removing even powers
of \(p\) and multiplying by \(3^\epsilon\) are

| \(p\) | \(u\) | \(b_{401}\) | \(b_q\) |
|---|---:|---:|---:|
| 401 | + | + | − |
| \(q\) | − | − | + |

For the diagonal entry evaluate \(\pi_p\) at the root lifted modulo
\(p^2\), divide by \(p\) and multiply by 3. Only \(ub_{401}\) survives
besides 1. This gives the upper bound one for both curves.

On \(A\), \(v_2(x)=1\) gives odd valuation of \(y^2\). For \(v_2(x)\ge2\)
(including \(x=0\)), \(y^2/16\) is 7 or 3 modulo 8 since \(m\equiv5\bmod8\).
Otherwise \(v_2(x)\le0\) is even. Removing \(2^{v_2(x)}\) from
\(x-2m\rho\) gives 1 modulo \(\rho^2\). But \(ub_{401}\) reduces to
\(1+\rho\). This proves \(\mathrm{Sel}_2(A)=0\), hence rank zero and
\(\Sha(A)[2^\infty]=0\).

## The two ranks and the role of finiteness

There is no rational two-torsion by irreducibility. The two characters
on three-torsion are the signs of \(t,-3t\) for \(t=-m,-2m\),
both nontrivial in either case. Reduction at 5 and 11 gives orders 6 and
12 by bijectivity of cubing, excluding all remaining torsion by
prime-to-residue-characteristic injection (use the other prime at 5 or 11).

Use the [record pair and local comparison](HECKE_THREE_SELMER_DOUBLING.md)
for the three-Selmer dimensions, with the original class-number certificates.
Thus \(\Sha(A)[3]=C_3^{18}\). On \(B\) the full \(3^\infty\)-Selmer group
has three-torsion of dimension one. In general with no rational
\(p\)-torsion the inclusion of coefficients identifies
\(\mathrm{Sel}_{p^j}\) with \(\mathrm{Sel}_{p^\infty}[p^j]\) by the
cohomology sequence and the identical condition of vanishing in
\(H^1(\mathbf Q_v,E)\) at each place.

By [Milne, Arithmetic Duality Theorems, I, Remarks 6.7 and 6.10(b),
Theorem 6.13(a)](sources/milne-arithmetic-duality-2006.pdf) the finite
reduced primary quotient of \(\Sha\) has a perfect alternating pairing
(use the identity divisor). Its cyclic factors occur in equal pairs.
Indeed a maximal-order element pairs to full order with some partner,
and their plane splits off by orthogonal projection. The primary Kummer
sequence splits abstractly since the rational-point tensor term is
divisible. Consequently the reduced three-primary part on \(B\) is zero
and its full Selmer corank is one even if a divisible \(\Sha\) direction
is allowed.

Apply OpenAI, *The Selmer converse for elliptic curves at every prime*,
7 October 2026, Theorem 1.1 at \((A,2,0)\) and \((B,3,1)\). These are
full Selmer coranks with the Kummer conditions everywhere. The theorem
imposes no reduction, CM or residual-image restriction. This gives both
analytic ranks, rational rank one on \(B\) and finiteness of both groups.
It follows that \(\Sha(B)[3^\infty]=0\). The rank fills the two-descent
bound on \(B\), so \(\Sha(B)[2^\infty]=0\) as well.

## Pairing conventions and the basis

We use [Morgan–Smith, arXiv:2103.08530v3](sources/morgan-smith-cassels-tate-2103.08530v3.pdf),
Theorem 1.3, Example 1.4, Definition 3.2 and Proposition 4.4. For an exact
sequence of finite modules equipped with compatible local conditions, the
pairing is natural, is transposed by duality and adds under Baer sums.
For \(A[3]\to A[9]\to A[3]\) with Kummer conditions it is Cassels–Tate
and its left kernel is the image of nine-Selmer. This is the kernel in
[Fisher–Newton, introduction, (1)–(2)](https://www.dpmms.cam.ac.uk/~taf1000/papers/ctp3.pdf).
Their general approach uses plane cubics. Here the exact-sequence
description exploits the two quadratic characters directly. Compare
[van Beek–Fisher, Definition 1.2 and Lemma 1.3](sources/van-beek-fisher-cubic-norm-pairing-1711.02432v1.pdf)
and the [cubic ray calculation](MORDELL_RAY_CASSELS_TATE_PAIRING.md#exact-full-matrix-evaluation-from-norm-certificates)
for isogeny pairings. We need the multiplication-by-three pairing itself.

Take
\[
 t=-m,\quad w^2=t,\quad d^2=-3,\quad s=dw,\quad
 \zeta=(d-1)/2,\quad K=\mathbf Q(w),\quad L=\mathbf Q(s),\quad H=KL.
\]
On \(A\) take the ordered lines \(I,J\) generated by
\(T=(0,-4tw)\), \(Q=(-4t,4ts)\) respectively. Write \(\chi,\omega\)
for the signs of \(t,-3\). Then \(I,J\) have characters \(\chi,\chi\omega\).
Use the Weil convention \(e_3(T,Q)=\zeta\). Indeed the tangent ratio
on the untwisted model, using \(y+4\) and \(y+2d(x+2)\) with the
same leading term at infinity, is \(-(d+1)/(d-1)=\zeta\). Pair a discrepancy
in the first argument with the second by \(e_3(-,-)\).

Use arithmetic Frobenius throughout. We report entries in units of
\(-1/3\) in \(\mathbf Q/\mathbf Z\), so a Kummer class of valuation \(v\)
in the first slot against an unramified character of Frobenius value \(b\)
in the second contributes \(vb\) when the evaluation identifies the first
line with \(\mu_3\). In fact the Kummer-first cup represents
\(-a\cup\partial(b/3)\) in the Brauer group, by taking the coboundary
of a cube root raised to an integer lift of the character. Apply
[Milne, Class Field Theory, III.3.6–7](sources/milne-cft403.pdf).
Restriction multiplies invariants by the local degree. Reversing the
Weil convention changes all entries together.

Write \((X_j,Y_j,Z_j)\) for the first nine triples in
[Gu, Table 2](sources/gu-quadratic-three-rank-2612.01297v1.pdf) in
the order of the [certificate](hecke-slice-profiles/data/gu_li_twist_norms.txt).
The second triple \((R_i,S_i,D_i)\) of each header is a point on
\(y^2=x^3+108m\) in numerator and denominator coordinates. Put
\[
 b_j=Y_j+2Z_j^3w,\qquad a_i=S_i+6D_i^3s,\qquad
 (b_j)=\mathfrak b_j^3,\qquad(a_i)=\mathfrak a_i^3.
\]
These ideal identities follow from Gu, Lemma 5, on checking the two
point equations and primitivity. In particular the ideal norms are
\(|X_j|,|R_i|\). On \(G_H\) define
\[
 x_i(g)=\log_\zeta\big(g\sqrt[3]{a_i}/\sqrt[3]{a_i}\big)T,\qquad
 y_j(g)=\log_\zeta\big(g\sqrt[3]{b_j}/\sqrt[3]{b_j}\big)Q .
\]
Here the logarithm only reads the exponent modulo three. The classes
descend uniquely since their rational norms are cubes and \([H:\mathbf Q]=4\).
The \(x_i\) are characters over \(K\), the \(y_j\) over \(L\), in the
indicated generators.

Away from 3 the conditions are unramified, with zero cohomology on
these lines at the ramified primes of \(K\) (the quadratic inertia
sign kills invariants both on the module and on its dual, so apply
local duality and the local Euler characteristic formula). At 3 the condition is zero
on \(I\) and full on \(J\), by the [inert calculation](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three)
and local duality. In fact the two lines are dual and the Kummer
condition is its own annihilator. The ideal cubes ensure unramifiedness
away from 3. For the \(x_i\), the local cube test below ensures local
triviality at 3. The matrix
\[
 C_{ij}=x_i(\mathfrak b_j)
\]
has rank nine by the checker. This proves independence on **both** sides,
since \(x_i\) are unramified class characters and a cube relation on the
\(b_j\) makes the corresponding product of ideals principal. The eighteen
classes therefore form a basis.

## The stable line and the mixed block

Let \(\nu\) be the cyclotomic character modulo nine and put
\(\alpha=(1+\nu/\omega)/2\bmod9\). It is the unique square root of
\(\nu/\omega\) congruent to 1 modulo three. On the untwisted curve
choose a third \(Q_9\) of \(Q_0=(-4,4d)\) on which complex conjugation
acts by \(-1\), by projection. For \(j=1+2[\zeta]\), where
\([\zeta](x,y)=(\zeta x,y)\), one has \(j^2=-3\) and
\(jQ_0=T_0=(0,-4)\) by addition. Put \(T_9=jQ_9\). Over \(\mathbf Q(d)\)
the action commutes with \(j\) and is trivial modulo three. Thus if
\(gQ_9=aQ_9+3bT_9\), then \(gT_9=aT_9\). The determinant gives
\(a=\alpha(g)\). Including conjugation and twisting, the action is
\[
 \chi(g)
 \begin{pmatrix}\alpha(g)&3k(g)\\0&\alpha(g)\end{pmatrix}
 \begin{pmatrix}1&0\\0&\omega(g)\end{pmatrix}.
 \tag{1}
\]
The crossed homomorphism \(k\) takes values in \(\mathbf F_3(\omega)\).
For the untwisted representation there is good reduction off 3, including
the model \(Y^2+Y=X^3\) at 2. Hence by Kummer theory \(k\) is a multiple
of the class of 3, since all other prime valuations must vanish modulo
three and \(-1\) is a cube.

To fix this multiple take \(\zeta=2\bmod7\), \(d=5\), and \(z^3=2\)
in \(\mathbf F_{343}\). The point \(R=(z+3,4z^2+z+1)\) satisfies
\(3R=Q_0\) and \(\mathrm{Fr}_7R-4R=-T_0\). Here \(\alpha(\mathrm{Fr}_7)=4\).
The difference is independent of the chosen third since Frobenius fixes
three-torsion. As \(3^{(7-1)/3}=2\bmod7\), on \(G_H\) we have exactly
\[
 k(g)=-\ell(g),\qquad \ell(g)=\log_\zeta(g\sqrt[3]3/\sqrt[3]3).
 \tag{2}
\]
Coboundaries vanish on this subgroup.

Equip each extension of \(I\) by \(I\) used below with unramified
conditions away from 3 and zero at 3. These conditions are exact.
At unramified primes use the right exact Frobenius coinvariants and
the inertia test for the inverse image. At a ramified prime away from
3 the cohomology vanishes by the preceding sign argument and the exact
sequence. At infinity there is no odd cohomological contribution.
The inclusion of the stable \(T_9\) line in \(A[9]\) respects the
conditions. Indeed off 3 we have good reduction or the ramified sign
case, and at 3 the line condition is zero. By naturality the \(x,x\)
block vanishes (the Weil pairing kills \(I\times I\)). The \(x,y\)
block is the pairing of the stable extension against its dual test line \(J\).

The extension of character \(\chi\alpha\) is the average of those
of characters \(\chi\) and \(\chi\nu/\omega\). Explicitly take pairs
of lifts with common reduction and map to their half-sum modulo nine.
The actions intertwine since the characters agree modulo three and
the lifts agree modulo three. On the two kernels this map is half the
sum, and on the common quotient it is the identity. Unramified
conditions and the zero conditions are respected. This proves the
averaging formula by naturality. The second character is \(\mu_9\)
twisted by the sign of \(L\). The **dual of the first** is \(\mu_9\)
twisted by the sign of \(K\), with full condition at 3. The duality
identity transposes its pairing with a **plus** sign, using the
evaluation double dual. In particular both Kummer evaluations below
have the Kummer class in the first slot.

For the \(L\) evaluation, put \(n_i=v_3(R_i)\). The last pair
\((u_i,v_i)\) of the header gives \(c_i=u_i+v_i s\) with
\[
 3\nmid u_i,\qquad a_i/s^{3n_i}\equiv c_i^3\bmod 27
 \quad\text{in }\mathcal O_{L,3}.
\]
Thus \(a_i/(s^{n_i}c_i)^3\) is a local ninth power, since the logarithm
identifies \(1+3\mathcal O_{L,3}\) with \(3\mathcal O_{L,3}\).
Use this corrected element for a global \(\mu_9\) lift over \(L\).
For the \(K\) evaluation use \(b_j\) directly. These lifts may be
projected to the minus parts by half the difference with the conjugate,
which keeps their reductions and the conditions at 3. Each test
character is already anti-invariant, so the projection leaves the
summed invariants unchanged. Restricting the global sum to either
quadratic field multiplies it by two.

At primes away from 3 the discrepancy from an unramified lift has
valuation the valuation of the element divided by three, modulo three.
Indeed the unit part gives an unramified ninth-root extension and the
valuation part is the inclusion of that cubic Kummer class. At 3 the
corrected lift is zero on the strict side, and the dual test \(x_i\)
is zero for the other calculation. Definition 3.2 therefore gives
\[
 D_{ij}=y_j\left((\mathfrak a_i/(s^{n_i}c_i))^{(3)}\right),\qquad
 M_{ij}=\langle x_i,y_j\rangle=(D_{ij}+C_{ij})/4=D_{ij}+C_{ij}
 \quad\text{in }\mathbf F_3.                                    \tag{3}
\]
The superscript removes the prime at 3. One factor of two is from
restriction, the other from averaging. Primes of \(s\) away from 3
are ramified sign primes and contribute zero. The correction by \(c_i\)
matters because \(y_j\) can ramify at 3.

For clarity, to evaluate at a split prime in the field of the ideal,
take the root of \(w\) or \(s\) killing its defining element, e.g.
\(w=-Y_j/(2Z_j^3)\) at \(\mathfrak b_j\). With \(f=1\) or 2 the order
of \(p\bmod3\), adjoin \(d\) in \(\mathbf F_{p^f}\) and use \(s=dw\).
For the other field's element \(b\) read \(k\) from
\(b^{(p^f-1)/3}=\zeta^{fk}\), since this evaluates the **\(f\)-th
power** of Frobenius. If \(b\) reduces to zero replace it by the
inverse conjugate, equivalent modulo cubes. The primitive equations
exclude simultaneous zeros at the primes used. Outside \(2,3,m\)
the norm factors select only one root per prime, including for the
\(c_i\) since their contents are powers of two. This explains the
ideal evaluation using just rational factorizations.

For example, \(X_1=11\cdot29453\cdot25195507\). At 11 the chosen
\(w\) is 7, so \(a_1\) reduces to \(6+9d\). In the quadratic residue
field its 40th power is \(\zeta^2\), giving Frobenius value 1.
The other two contributions are 0 and 1, giving \(C_{11}=2\).

## The second diagonal block by cubic norms

It suffices first to compute \(\langle y_i,y'\rangle\) for \(y'\)
trivial at 3. By taking eighth powers of the \(b_j\) modulo 9 we find
\(1+6h_j w\) with
\[
 h=(1,1,1,0,2,2,1,0,2).
\]
In the unramified quadratic field at 3 a unit is a cube exactly when
its eighth power is 1 modulo 9, by the logarithm on principal units.
So these tests are precisely \(y'=\sum z_j y_j\) with \(hz=0\).

Consider the subquotient \(P=[3]^{-1}J/J\) of \(A[9]\), an extension
of \(J\) by \(I\) with basis \(T,Q_9\bmod J\). Over \(H\) the upper
entry is \(-\ell\) by (2). A global cocycle lift in \(P\) suffices.
Indeed choose a cochain in \([3]^{-1}J\) inducing this lift and mapping
to the chosen cocycle for \(y_i\) (adjust by a coboundary if necessary).
Its differential lands in \(J\), hence cups to zero against \(y'\).
The primitive in Morgan–Smith Definition 3.2 can be zero. At a good
prime away from 3 use an unramified local lift, matching cocycles in
the quotient. Only the \(I\) discrepancy on inertia matters since
\(y'\) is unramified. The test is zero at 3 and the other bad primes.

For each \(i\) suppress the index and set
\[
 r^3=b_i,\quad X=X_i,\quad Y=Y_i,\quad Z=Z_i,\qquad
 t_j=\zeta^j r+\zeta^{-j}X/r,\qquad
 f(T)=T^3-3XT-2Y .
\]
These are the three roots of \(f\). The extension \(H(r)/H\) has
degree three by independence and \(\sigma r=\zeta r\) cycles the roots.
The two lists after each header specify \(+1,-1\) exponents \(e_a\).
They certify
\[
 \prod_a f(a)^{e_a}=3b^3,\quad b\in\mathbf Q^\times,\qquad
 \xi=b^{-1}\prod_a(a-t_0)^{e_a},\quad N_{H(r)/H}\xi=3.          \tag{4}
\]
Prime valuations suffice since the sign is a cube. The search used
small-prime sieving of \(f(a)\) and linear elimination on its valuation
vectors modulo three. This reverses the norm problem, representing
the fixed scalar 3 in each varying cubic field. Only the resulting
identities are needed.

Put \(u=(\sigma\xi)(\sigma^2\xi)^2\), so \(\sigma u/u=\xi^3/3\).
For \(g\in G_H\) write \(n(g)=\log_\zeta(g r/r)\) in \(\{0,1,2\}\).
Define \(H_g\) by
\[
 g\sqrt[3]u=\zeta^{H_g}\sqrt[3]u\,
       \frac{\prod_{j=0}^{n(g)-1}\sigma^j\xi}{(\sqrt[3]3)^{n(g)}}.
\]
A full cycle in the fraction is 1 by (4). Composition gives
\(H_{gg'}=H_g+H_{g'}-\ell(g)n(g')\). Thus \((H_g,n(g))\) is the
desired cocycle over \(H\). Averaging by corestriction divided by four
gives a global lift over \(\mathbf Q\), since the projected class
descends. On inertia away from 3 over \(H\), \(n=\ell=0\), so its
first coordinate before averaging is the Kummer class of \(u\).

Here are the exact local rules for that average. If \(p\nmid6m\)
is inert in \(L\), the unramified test in \(J\) vanishes. For \(p\)
split in \(L\) only divisors of the \(f(a)\) can contribute. The
rational denominator \(b\) in (4) contributes a cube to \(u\).
At such a divisor the cubic has a root and square nonzero discriminant
\(432mZ^6\) (here \(Z=1,2\)), hence splits completely. Order its roots
modulo \(p\) as \(t_0,t_1,t_2\) and take
\[
 s=\frac{(t_1-t_2)(t_0^2-X)}{4Z^3},\qquad
 v_j=\sum_{a\equiv t_j\bmod p}e_a v_p(f(a)).
\]
The first formula follows from \(r^3-(X/r)^3=4Z^3w\). Simple roots
give the stated valuations, so the multiplier for the test character
at this \(s\) is \(v_1-v_2\) modulo three. Cyclic reordering leaves
this unchanged since \(\sum v_j\equiv0\). Reversing the orientation
negates both the multiplier and the character. Changing the sign of
\(d\) at fixed \(s\) inverts \(\zeta\) and conjugates \(b_j\), preserving
the character. More explicitly, on restricting the averaged cocycle
back to \(H\) we sum four conjugates with weight \(1/4\). Conjugating
an inertia Kummer coefficient in the \(T\) coordinate multiplies its
valuation by \(\chi/\omega\), the sign of \(s\), exactly compensating
the change of orientation. Thus each conjugate gives the same answer.
The residue rule after (3) already divides out the local degree \(f\)
when computing the Frobenius test. This also accounts for nonsplit \(d\).

Let \(U_{ij}\) sum these contributions against \(y_j\), omitting 3.
For the desired alternating block \(N\) we have \(Nz=Uz\) for every
\(z\in\ker h\). Consequently \(N-U\) has rows proportional to \(h\).
Since \(h_1=1\), alternation forces
\[
 N_{ij}=U_{ij}-(U_{i1}+U_{1i}-U_{11}h_i)h_j .                  \tag{5}
\]
This determines the wild contribution without a local nine-division
search. The checker verifies alternation of the resulting matrix,
including all compatibility conditions on \(\ker h\).

## Matrix and consequences

In the order \(x_1,\ldots,x_9,y_1,\ldots,y_9\) the matrix is
\(\left(\begin{smallmatrix}0&M\\-M^{\mathsf T}&N\end{smallmatrix}\right)\).
The rows of (3) and (5) are printed side by side, one digit per entry.

~~~text
    M           N
000220102   010221202
201211021   200120201
200201010   000221010
122212011   121022000
120222002   111100112
021211101   202100211
210110202   110021002
022120021   002022001
112210012   120012120
~~~

The mixed rank is eight. The full rank is at least sixteen by the
mixed minor and at most sixteen by alternation and the nonzero left
kernel of \(M\). The image of \(\mathrm{Sel}_9(A)\to\mathrm{Sel}_3(A)\)
is spanned by the following two vectors, with the same digit convention.

~~~text
    x           y
120222011   000000000
121120200   102102201
~~~

Thus eight nonzero classes lift. No nonzero class supported entirely
on the nine original \(y_j\) lifts. On \(B\) the pairing on a line is
zero and the whole line lifts, also directly by the rational Kummer map
using rank one.

On \(A\) the Kummer sequences now identify the two finite Selmer
groups with \(\Sha[3]\) and \(\Sha[9]\). The latter has three-torsion
of dimension 18 and image under multiplication by three of dimension
two. This proves the claimed group killed by nine, of order
\(3^{20}=3486784401\). With full finiteness the paired cyclic factors
give the single remaining exponent \(e\).

**Open question (Higher exponent).**

Is \(e=2\)? Equivalently, is the
image of \(\mathrm{Sel}_{27}(A)\to\mathrm{Sel}_3(A)\) zero? It is the
whole displayed plane if \(e\ge3\). Choose a nondegenerate
sixteen-dimensional complement to the radical in \(\Sha[3]\). A next
test is to lift both vectors to \(\Sha[9]\) and subtract the orthogonal
projections of the lifts onto that complement. Their mutual pairing
after this adjustment is independent of the choices of lifts for the
fixed complement. The remaining ambiguity lies in the radical, which
pairs trivially with the lifts since each radical element is three
times an element killed by nine. In a paired basis of the orthogonal
complement the adjusted entry is nonzero precisely for \(e=2\).
The calculation here leaves the primary parts at \(\ell>3\) undetermined.

## Exact replay

From the repository root, first use the form and smooth-sum replays in
[the record calculation](HECKE_THREE_SELMER_DOUBLING.md#replay-and-scope).
Then run the [checker](hecke-slice-profiles/replay/gu_li_twist_pairing.gp)
with PARI/GP 2.15.4 on 64-bit Ubuntu.

~~~sh
gp -q -f -s 128M research/arithmetic/hecke-slice-profiles/replay/gu_li_twist_pairing.gp </dev/null
~~~

Check the terminal success line, the two sign rows, the blocks \(M,N\)
and the two radical vectors. Each of the nine three-line records in
[the input](hecke-slice-profiles/data/gu_li_twist_norms.txt) contains
the two point triples and local pair followed by the two lists in (4).
The second triples can be found by combining Li points with trivial
first descent and taking preimages under the dual three-isogeny.
Only the point equations, ideal conditions and rank test enter the proof.
All prime factors used are proved prime by the checker. A separate
internal calculation in Python 3.12.3 with SymPy 1.14.0, using the
basis of cube roots of unity for residue arithmetic and reversing the
ordering of the three roots, agreed on both blocks and the radical.
Single corruptions of a norm input, a local cube, the Frobenius sign
and a radical vector were rejected in four negative controls. These
are internal checks. Independent replay, mathematical review and formal
verification remain separate.
