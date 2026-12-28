# The three-primary groups of two Gu–Li twists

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
 \Sha(A)[3^\infty]\simeq C_3^{16}\oplus C_9^2,
 \qquad \Sha(B)[3^\infty]=0 .
\]
The entire three-primary result for \(A\) follows by descent without
assuming finiteness of \(\Sha\) or using a Selmer converse.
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

The next pairing on the two surviving directions rules out any further
lift. The stable line itself has no lift to 27. Instead an isogeny
comparison leaves a one-dimensional coefficient module at 27. Two
specializations suffice at level nine. At 27 we also need the
quadratic coefficient, recovered from two norms in a cyclic cubic
extension. This term decides the exponent.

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
\(3^{20}=3486784401\). It remains to exclude
elements of order 27.

## The next alternating entry

**Theorem (Isogeny comparison at 27).** Write the two rows above as
\(r=(a,0)\) and \(s_0=(b,c)\). For any nine-Selmer lifts \(X,Y\) of
\(r,s_0\) the next entry, in the conventions of (3), is
\[
  3\langle X,Y\rangle_A=\langle X,s_0\rangle_A
    =2\cdot(-1/3)\quad\text{in }\mathbf Q/\mathbf Z.            \tag{6}
\]
Thus no nonzero class lifts from level three to level 27 and
\(\Sha(A)[3^\infty]=C_3^{16}\oplus C_9^2\).
The proof uses only the finite-level descent results above.

The factor 3 is essential. On the radical the form
\((v,w)\mapsto\langle\widetilde v,w\rangle\), with
\(3\widetilde v=v\), is well defined since changing the lift adds a
class killed by three. It is alternating by bilinearity and alternation
on \(\Sha\). In particular subtracting projections of both lifts onto a
nondegenerate complement in \(\Sha[3]\) has no effect on (6).
The unscaled pairing of the adjusted lifts need not be well defined.
For example, replacing \(X\) by \(X+3X\) changes the unscaled entry by (6).
Even in a plane of exponent 27 the two order-nine lifts of a radical
basis can pair to order three.

An image from level 27 is \(9Z\) and pairs trivially with every lift
killed by nine. Thus a nonzero (6) makes this image zero by
nondegeneracy in dimension two. Every element of order 27 would give
a nonzero such image by rank zero. This also excludes higher orders
and divisible directions without a finiteness hypothesis.

### The two quotients and their local conditions

Use the chain
\[
 A\xrightarrow{\phi} A'=A^{(-3)}
   \xrightarrow{\lambda} A''=A/\langle T_9\rangle,
 \qquad \psi=\lambda\phi .
\]
Here \(\phi\) has kernel \(I\). For \(y^2=x^3+D_0\) the coordinates
\(((x^3+4D_0)/x^2,y(x^3-8D_0)/x^3)\) give the target with constant
\(-27D_0\), as substitution and the poles show. Write
\(I'=\langle\phi T_9\rangle\), \(J'=\langle\phi Q\rangle\).
These give the two summands of \(A'[3]\) by (1), with
\(\ker\lambda=I'\), \(\ker\widehat\phi=J'\) and
\(\widehat\phi(\phi T_9)=T\). For the cyclic quotient the dual kernel is
\(A[9]/\langle T_9\rangle\), with character \(\chi\omega\alpha\).
All curves have rank zero by isogeny, and all their three-torsion
composition factors are the two nontrivial signs. Thus isogeny Selmer
groups here identify with the corresponding kernels on \(\Sha\).

We use [Morgan–Smith, Theorem 1.3, Example 1.4 and §6.1](sources/morgan-smith-cassels-tate-2103.08530v3.pdf)
for the exact Kummer conditions, duality and adjointness. In particular
adjointness on the primary groups follows by mapping the multiplication
sequences by the isogeny and using the adjoint Weil pairing at each
finite level. Compare [Fisher, Theorems 2.1 and 3.1 and the even step of the proof](https://arxiv.org/pdf/1509.03234#page=6).
The filtration there works for prime degree over a number field.
The explicit two-isogeny algorithms there and the first three-isogeny
pairing in van Beek–Fisher do not evaluate the scalar in (6).

At 3, both signs have no fixed vectors, also on the dual side.
The image of the local three-Kummer condition under \(\phi\) fills
\(H^1(J')\), since \(J\to J'\) is an isomorphism. It exhausts the
condition on \(A'\) by dimension one (the local group has an open
\(\mathbf Z_3\) and no three-torsion). Hence the two forward kernels
\(I,I'\) have zero condition, their duals full. This follows by taking
inverse images inside three-torsion, with no invariant quotient.
Exactness for the composite gives **zero** on \(\ker\psi\) and **full**
on \(\ker\widehat\psi\). Away from 3 the same unramified and ramified
sign arguments as before apply to the subquotients. Equivalently, at
good primes use exactness with unramified Frobenius coinvariants.
We call the zero condition at 3 with these other conditions *strict*.

Consequently the degree-three kernels each have Selmer dimension nine.
On the order-nine line the obstruction to lifting \(I\) is precisely
\(M\) of (3), by naturality. On the dual it is the transpose up to the
choice of identifications. Thus
\[
 \mathrm{Sel}_\psi(A)\simeq\mathrm{Sel}_{\widehat\psi}(A'')
   \simeq C_3^8\oplus C_9 .
\]
Indeed each reduction has one-dimensional image, generated respectively
by \(a,c\), and the nine-dimensional kernel embeds by absence of
invariants. Choose \(X\) on this strict line above \(a\).
Its image in \(\Sha(A')\) is \(a\) in the \(I'\) coordinates.
The image of any \(Y\) under \(\psi\) on the dual kernel reduces to
\(c\). These observations identify the surviving directions.

### What replaces a line at 27

Choose compatible anti-real thirds \(Q_{27}\) before twisting and put
\(T_{27}=jQ_{27}\). As in (1), over \(\mathbf Q(d)\) before the twist
the matrix is
\[
 \begin{pmatrix}u_g&3v_g\\-9v_g&u_g\end{pmatrix}\pmod {27}.
\]
Here \(v_g\bmod3=k(g)\) and \(u_g^2=\nu(g)\bmod27\) by the determinant.
Include the sign factors as in (1), now using
\(\alpha_{27}=\sqrt{\nu/\omega}\equiv1\pmod3\).
Frobenius at 7 has \(v_g\ne0\bmod3\) by (2). Every lift of the line
would be generated by \(T_{27}+9hQ_{27}\). The lower discrepancy
\(-9v_g\) is independent of \(h\), excluding them all.

Instead pull the sequence \(A[3]\to A[27]\xrightarrow{3}A[9]\)
back to the stable line. The middle module is generated by
\(T_{27},Q\). Pushing out by \(A[3]\to I\), that is, killing \(J\),
gives the scalar sequence
\[
  I\longrightarrow \mathbf Z/27(\chi\alpha_{27})
     \longrightarrow \mathbf Z/9(\chi\alpha).                    \tag{7}
\]
At 3 the pullback condition is the image of the local condition
\(H^1(J)\) on the kernel, since the quotient condition is zero.
Its pushout is zero. Thus (7) is strict. The test \((0,c)\)
annihilates \(J\) under the Weil pairing, so its contribution to (6)
is exactly the pairing of (7) against \(c\). The other contribution is
\[
 \langle X,(b,0)\rangle_A
 =\langle \phi X,b\rangle_{A'}=aH'b^{\mathsf T},                \tag{8}
\]
in units of \(-1/3\), with \(H'\) the block on \(I'\).
This is the correction that a hypothetical stable lift would miss.

### The block on the intermediate curve

Adjointness gives the mixed block \(M\) on \(A'\) and zero on
\(J'\times J'\), since \(J'=\phi J\). For \(H'\), in the basis
\(\phi T_{27},\phi Q_9\) of \(A'[9]\) the lower entry over \(H\)
is \(-3k=3\ell\). The upper entry vanishes. The order-three generators
have pairing \(\zeta\) by adjointness on torsion, using
\(\widehat\phi(\phi T_9)=T\). Thus the subquotient for tests on \(I'\)
is the one used in (4) with the lines exchanged and cocycle sign reversed.
The latter minus sign cancels the Weil sign from exchanging the lines.

Use the nine new triples \((R,S,D)\) in the
[isogeny certificate](hecke-slice-profiles/data/gu_li_isogeny.txt).
For \(S+6D^3s\) the norm is \(R^3\), the ideal is a cube by
primitivity as before, and the local class is zero by the slope test
below. Write \(W\) for their row coordinates in the original \(x_i\)
basis. Evaluating on the original \(\mathfrak b_j\) gives \(WC\)
and determines \(W\) invertibly. In (4) take \(f=t^3-3Rt-2S\).
The same root identity now reads
\[
  (t_1-t_2)(t_0^2-R)=12D^3ds=-36D^3w .
\]
Thus on split primes of \(K\) the same \(v_1-v_2\) rule tests the
new characters over \(K\) using this \(w\). Here \(D=1,2\), so all
used roots away from \(6m\) are simple. Every test vanishes at 3.
The nine signed norm identities give \(WH'W^{\mathsf T}\), alternating
of rank eight. In original coordinates
\[
             aH'=(0,0,0,1,1,1,0,0,0),\qquad aH'b^{\mathsf T}=0 .
\]
The correction vanishes for this pair despite the nonzero row.

## Computing the scalar obstruction

The two characters averaged in (3) give only two values of a quadratic
polynomial at this precision. We recover the missing coefficient by
reciprocity in the **real cubic subfield of the ninth roots of unity**.
This requires two relative norms of degree three. All ramification
introduced to compute the scalar is at the following nine primes
\[
  \mathcal P=(593,647,809,863,1511,2699,2753,2861,2969).
\]
Each is \(-1\bmod27\), inert in \(K\) and split in \(L\).

### Interpolation with prescribed lifts

Put \(\kappa=\log_4(\nu/\omega)\bmod9\), meaning the unique exponent
of 4 modulo 27, and set
\[
 \mathcal R=(\mathbf Z/27)[U]/(9U,3U^2,U^3),\qquad
 \mathcal X=\mathcal R\big(\chi(1+U)^{-\kappa}\big).
\]
Here \((1+U)^9=1\). Use strict conditions except that ramification
is allowed at \(\mathcal P\). At these primes record the inertia
values \(V(U)\in\mathcal R^9\) of a lift of \(a\). Choose a root of
\(s^2=3m\) and put \(w=s/d\) locally. Measure tame inertia by its
action on a 27th root of a uniformizer with compatible roots of unity
\(\zeta_{27}^3=\zeta_9,\ \zeta_9^3=\zeta\). At such a prime an unramified
class on the first line is zero. On inertia every value is allowed
since Frobenius acts by \(-1=p\bmod27\), as required by the tame
relation. Thus taking the inertia value identifies local cohomology
with the coefficient group, compatibly with quotients.

The values \(U=0,6,12\) give respectively
\[
   \mathbf Z/27(\chi),\qquad \mu_{27}\otimes\chi\omega,\qquad
   \mathbf Z/27(\chi\alpha_{27}).
\]
Indeed \(7=4^{-1}\) and \(13=(-2)^{-1}\) modulo 27.
We can prescribe **any** two relaxed lifts of \(a\) at 0 and 6.
To see this, reduce \(\mathcal X\) modulo \((3,U)\).
The dual residual Selmer group for the relaxed problem consists of
classes in the span of the \(y_j\) vanishing at every auxiliary prime.
The matrix \(F\) of their Frobenius values there has rank nine, checked
below. Thus the dual group is zero. For any one-dimensional kernel in
a composition series of the coefficient ring the local conditions are
exact. This follows at the auxiliary primes from the inertia description,
at 3 from zero conditions and absence of residual local invariants,
and elsewhere as for (3). Morgan–Smith Theorem 1.3 now lifts classes
at each step. For precision, the map to the fibre product of the
two specializations over their common reduction is surjective, since
6 generates the ideal \((3)\) modulo 27. The two prescribed cohomology
classes glue there by the long exact sequence, also locally since the
residual invariants vanish at 3. At unramified places the fibre product
class can be taken unramified since inertia acts trivially and the
module injects into the direct sum. This proves the assertion.

In the same way the relaxed residual group on the first line equals
the original one. Indeed global reciprocity against all \(y_j\)
forces every auxiliary inertia value to vanish by invertibility of
\(F\). A lift at 0 can be normalized by prescribing its nine values
on the ideals \(\mathfrak b_j\) modulo nine lifting \(aC\).
To adjust a lift, add three times a relaxed lift of a residual class
and use invertibility of \(C\). Here and below these character
evaluations take place over \(K\).

At the target \(V(12)=2V(6)-V(0)\bmod9\), which is zero, so
reduction modulo nine gives the required strict \(X\).
Let \(Y_b\) be any fixed column modulo nine lifting \(Fc^{\mathsf T}\).
The scalar \(R(U)=V(U)Y_b\) is well defined since \(V\) has zero
residual value and \(9U=0\). For (7) the global cocycle at 12 lifts
\(X\) and is strict at 3. Definition 3.2 gives the pairing in units
of \(-1/3\) as
\[
 R(12)/9\bmod3,\qquad
 R(12)=2R(6)-R(0)+18[U^2]R\bmod27.                            \tag{9}
\]
Indeed the discrepancy is the inertia value divided by nine at
the auxiliary primes. Elsewhere the conditions already hold.
The coefficient 18 is \(12^2-2\cdot6^2\bmod27\).

### The two specializations

For \(p\in\mathcal P\) define \(F_9(p,j)\) by
\[
  b_j^{(p^2-1)/9}=\zeta_9^{\,2F_9(p,j)}
\]
in the quadratic residue field, using \(w=s/d\). Thus the first
nine columns reduce to \(F\). Include a tenth column from the tenth
Li triple in the certificate. The sum of columns 9 and 10 reduces
to \(Fc^{\mathsf T}\), so \(b_9 b_{10}\) represents exactly \(c\)
by the rank test. Use their sum modulo nine for \(Y_b\).

Write \(V_0=V(0),V_1=V(6)\). Normalize the character \(\xi_0\)
at zero to have values \(d_0=(1,1,0,0,2,0,1,0,0)\), the least
nonnegative representatives of \(aC\), on the nine ideals modulo
nine. By reciprocity over \(K\) against the 27th-power Kummer classes
of the \(b_j\),
\[
             2V_0 F_9^{(9)}=3d_0\bmod27.                  \tag{10}
\]
In fact away from the auxiliary primes the sum is the evaluation
on \((b_j)=\mathfrak b_j^3\), with zero term at 3. At each auxiliary
prime the slots reverse, with the opposite sign, and the residue
degree is two. Only ninth residues are needed since \(3\mid V_0\).
Here \(F_9^{(9)}\) denotes the first nine columns. This determines \(V_0\) uniquely.

To construct the value at 6, put \(D_L=3m\) and let \(a'_i\)
be the nine elements used for \(H'\). Form the product
\[
  G=\prod_i (a'_i)^{(a W^{-1})_i}
     \prod_{(j,e)}(\lfloor\sqrt{D_L}\rfloor+j+s)^{3e}.
\]
Take least nonnegative residues for the first exponents and the
729 supplied pairs for the second product. Use the minus projection
\((G/\bar G)^{1/2}\) in \(L^\times/L^{\times27}\), with exponent
\(1/2=14\bmod27\). It reduces to \(a\). Factoring the individual
norms checks the difference of valuations at every split prime.
Nonsplit primes have difference zero. At each auxiliary prime the
difference divided by two at the chosen \(s\) gives \(V_1\).
All other differences vanish modulo 27.

For the local check at 3 remove powers of \(s\) and rational factors
and write a unit up to scalar as \(1+z s\), \(z\in\mathbf Z_3\).
Powers of \(s\) have minus ratio \(\pm1\), a 27th power. The law
on slopes is \((z+z')/(1+D_Lzz')\). Cubing a nonzero slope gives
\[
              \frac{3z(1+m z^2)}{1+9m z^2}.
\]
It raises valuation by exactly one since \(m\equiv1\bmod3\).
Hence slope 1 generates the quotient modulo \(3^n\) for every \(n\),
and by passage to the inverse limit slopes divisible by 27 are
exactly the 27th powers. The checker adds the exponents of slope 1
modulo 27 and obtains zero. It also checks each \(a'_i\) modulo
cubes. This accounts for the strict condition without approximating
a local torsion point.

With the smaller positive root at each split quadratic prime and
the least root \(r_0\) of \(t^3-3t+1\) modulo \(p\), use
\(\zeta_9=(\zeta+r_0)/(r_0^2-1)\). It has cube \(\zeta\) and
\(\zeta_9+\zeta_9^{-1}=r_0\). The replay gives
\[
\begin{aligned}
 V_0&=(3,9,3,24,24,18,3,3,3),\\
 V_1&=(6,9,15,12,21,0,6,6,24),\\
 Y_b^{\mathsf T}&=(0,4,2,6,6,8,7,4,5),\\
 (R(0),R(6))&=(9,18)\pmod {27}.
\end{aligned}
\]
In particular \(2V_1-V_0=0\bmod9\), as required.
The linear interpolation alone gives zero in (9).

### The quadratic term by reciprocity over a cubic extension

Put \(F_+=\mathbf Q(r_0)\), \(r_0=\zeta_9+\zeta_9^{-1}\), with
\(\sigma\) induced by \(\zeta_9\mapsto\zeta_9^4\).
The three roots in order are \(r_0,2-r_0-r_0^2,r_0^2-2\).
The certificate gives two elements \(\beta_i\in KF_+\) in the basis
\((1,r_0,r_0^2,w,wr_0,wr_0^2)\), satisfying
\[
           N_{KF_+/K}\beta_i=b_i,\qquad i=9,10 .                \tag{11}
\]
The replay checks (11) exactly. Reduce the interpolating lift modulo
3 and restrict to \(KF_+\). It is now an ordinary additive character
\(\xi\) with values in \(\mathbf F_3[U]/U^3\), since both characters
\(\chi\) and \(\kappa\bmod3\) are trivial there. Use reciprocity
over this field against \(\beta_9\beta_{10}\), coefficient by coefficient.
No division by the cubic extension degree occurs.

At any prime split in \(F_+\), fix the prime above a given \(K\)-prime
by the chosen \(r_0\). At the prime obtained by applying \(\sigma^{-j}\),
the character on conjugated local elements is multiplied by
\((1+U)^j\). This follows by the cocycle identity, taking the lift
of \(\sigma\) to fix \(K\). For inertia we transport the tame generator
as well. The Kummer exponent modulo three uses the same \(\zeta\)
in all three embeddings. Thus the valuation or residue of
\(\sigma^j\beta_i\) at the chosen prime receives weight \((1+U)^j\).

At the auxiliary primes let \(Y_t\) be the column obtained by
the residue rule for \(F_9\) reduced modulo three, replacing \(b_j\)
by
\(\prod_{j=0}^2(\sigma^j(\beta_9\beta_{10}))^j\).
These elements are units there. The weighted residue column over
\(K\) through first order is \(2(Y_b+U Y_t)\bmod3\), by (11).
Write \(V_t=(V_1-V_0)/6\bmod3\), the linear coefficient of \(V\)
modulo three. As \(V(0)=0\bmod3\), the terms of degrees one and two
on the auxiliary side are
\[
           2 V_t Y_b,\qquad 2\big([U^2]R+V_t Y_t\big).          \tag{12}
\]

Here are the matching terms outside the auxiliary primes. The only
possible finite support is over the denominators of the \(\beta_i\)
and the two \(X_i\), by integrality elsewhere and (11).
The character is zero at 3 and the ramified sign primes. All remaining
rational primes in this support split in \(K\). Write \(\mathfrak p\)
for a prime of \(K\) there, and \(z=a(\mathfrak p)\).

* If \(\mathfrak p\) is inert in \(KF_+\), take the cube of Frobenius.
  The cocycle multiplier is
  \(1+(1+U)^{-\kappa}+(1+U)^{-2\kappa}=U^2\bmod(3,U^3)\).
  The valuation above \(\mathfrak p\) is
  \(v_{\mathfrak p}(b_i)/3\), so only the quadratic term contributes,
  with value \(z\,v_{\mathfrak p}(b_i)/3\).
* If it splits, put \(n_j=v_{\mathfrak P}(\sigma^j\beta_i)\)
  at the chosen prime and write \(z+U z'\) for the character through
  first order on Frobenius. As \(\sum n_j=0\bmod3\), the unknown
  second-order Frobenius value drops out. Multiplying by
  \(\sum n_j(1+U)^j\) gives the two coefficients
  \[
        (n_1+2n_2)z,\qquad (n_1+2n_2)z'+n_2z .                 \tag{13}
  \]
  The replay lifts roots modulo \(p^6\), clears the denominator and
  requires each resulting residue to be nonzero before reading the
  valuation.

For (13), write \(g,k\) for the Frobenius values at 0 and 6 modulo
nine. Then \(z'= (k-g)/6\bmod3\), since \(\kappa=0\bmod3\)
and the two specialized modules are trivial modulo nine on this
Frobenius. In the Kummer specialization compute \(k\) by the ninth
residue of the minus projection of \(G\) at \(s=dw\), removing
uniformizer powers term by term. For \(p\equiv-1\bmod9\) work over
the quadratic residue field and divide the exponent by two as above.
Use the same root \(r_0\) for \(\zeta_9\) and the valuations.

To compute \(g\), put \(h=2755289051405732304/3^9\), prime to 3,
and let \(l=C^{-1}(x_j(\mathfrak p))_j\) modulo three. Form
\(\mathfrak D=\mathfrak p\prod_j\mathfrak b_j^{-l_j}\).
The [class number](HECKE_THREE_SELMER_DOUBLING.md#certifying-both-class-numbers)
and the basis test show that \(\mathfrak D^h=(\gamma)\).
The checker also verifies this principalization directly by binary
powering, checking each ideal reduction with its multiplier and
ending at the unit ideal. Then
\[
             g=d_0l+h^{-1}\xi_0((\gamma))\pmod9 .
\]
The principal evaluation uses the same reciprocity as (10), summing
\(2V_0(p)\) times the ninth residue exponent divided by two at
\(p\in\mathcal P\) on the factors of \(\gamma\). Rational factors
can be removed since \(9\mid p+1\) and \(p\) is inert. This computes
all first-order values without building a ray class field.

For example, above \(37270244650774268629\) at the contributing
root of \(w\), the valuation triple for \(\beta_9\) is \((0,-1,1)\)
and \((z,g,k,z')=(2,5,8,2)\). Formula (13) gives \((2,1)\).
The complete sums outside the auxiliary primes, in degrees one and two,
are \((0,0)\) for \(\beta_9\) and \((0,2)\) for \(\beta_{10}\).
The order of the slots in the cup product reverses at the auxiliary
primes, so these sums **equal** (12) when added. With
\[
 V_t=(2,0,2,1,1,0,2,2,2),\qquad
 Y_t^{\mathsf T}=(2,1,2,1,2,0,0,1,1)
\]
the linear identity holds and \(V_t Y_t=0\bmod3\).
Thus \([U^2]R=1\) and
\[
          R(12)=2\cdot18-9+18=18\bmod27 .
\]
This gives (6) by (8) and (9). The quadratic coefficient supplies the entire
entry in these coordinates.

## Three-primary groups along the isogenies

For completeness the comparison gives all three groups. Put
\(S_D=\Sha(D)[3^\infty]\) for a curve \(D\) in the chain.
Then
\[
 S_A\simeq S_{A'}\simeq C_3^{16}\oplus C_9^2,\qquad
 S_{A''}\simeq C_3^2\oplus C_9^6\oplus C_{27}^2 .
\]
All are finite by the result for \(A\) and the finite kernels of
the dual maps. By adjointness and perfection the image of each
isogeny is the annihilator of the dual kernel. The equal kernel
sizes in both directions give order \(3^{20}\) throughout.

On \(A'\) the two summands give three-rank 18 and the matrix
\(\left(\begin{smallmatrix}H'&M\\-M^{\mathsf T}&0\end{smallmatrix}\right)\)
has rank 16. Thus the radical \(3S_{A'}\cap S_{A'}[3]\) has dimension
two. The order gives the claimed group. Moreover this radical meets
the \(I'\) summand trivially since \(\ker M^{\mathsf T}\) is spanned
by \(a^{\mathsf T}\) and \(aH'\ne0\).

On \(A''\) the map \(\widehat\lambda\) carries three-torsion onto
\(\ker\lambda\cap(\ker\lambda)^\perp\) in \(S_{A'}\).
Indeed the image condition is orthogonality and every preimage of
a class killed by \(\lambda\) is killed by three. This intersection
has dimension one by the rank of \(H'\), and the dual kernel has
dimension nine. Thus the three-rank is ten. Finally
\[
         9S_{A''}=\lambda\big(3(\ker\lambda)^\perp\big).
\]
Here \(3(\ker\lambda)^\perp=3S_{A'}\), since the annihilator of
the left side in \(S_{A'}\) consists of \(z\) with
\(3z\in\ker\lambda\), equivalently \(3z=0\) by the trivial intersection.
Also \(\lambda\) is injective on \(3S_{A'}\). Hence \(9S_{A''}\)
has order nine and is killed by three. The ranks and order force the
displayed elementary divisors. In particular order 27 on the quotient
does not entail a lift on the original curve.

## Exact replay

From the repository root, first use the form and smooth-sum replays in
[the record calculation](HECKE_THREE_SELMER_DOUBLING.md#replay-and-scope).
Then run the [checker](hecke-slice-profiles/replay/gu_li_twist_pairing.gp)
with PARI/GP 2.15.4 on 64-bit Ubuntu.

~~~sh
gp -q -f -s 256M research/arithmetic/hecke-slice-profiles/replay/gu_li_twist_pairing.gp </dev/null
~~~

Check both success lines, the two sign rows, the blocks \(M,N\)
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

The [second input](hecke-slice-profiles/data/gu_li_isogeny.txt) starts
with nine three-line records for (8), each a point and the two signed
lists of (4). The next lines hold the tenth Li point and the two
coefficient columns in (11). The remaining 81 rows each give nine
pairs \((j,e)\) for \(G\). For (9) check the row of \(H'\), the
zero correction, both inertia rows, the two sums in (13) including
the inert terms, the linear reciprocity check and the terminal
value 18. The proof uses the displayed identities and their exact
verification. The following details explain how to find small inputs.

* The real quadratic factors come from sieving the norms of
  \(\lfloor\sqrt{3m}\rfloor+j+s\). Force one split prime divisor
  (including those of the input ideals), and seek other prime
  factors up to 16000, allowing ramified factors. Use one row per
  split prime outside \(\mathcal P\) for the signed valuation and
  one row for the local slope. After dividing the target by three,
  solve modulo nine by elimination modulo three and one correction.
* For (11) one can reverse the norm as in
  [van Beek–Fisher, (22) and Theorem 3.1](sources/van-beek-fisher-cubic-norm-pairing-1711.02432v1.pdf#page=18).
  Over \(H\) first represent \(\zeta\) as a norm from
  \(H(\sqrt[3]{b_i})\). Sieve \(f(a)\) as in (4), now for Eisenstein
  integers \(a\), taking ratios with the conjugate coefficients to
  cancel rational factors. Eliminate split valuations modulo cubes
  and retain the root-of-unity factor. Write the solution as
  \((A+B\sqrt[3]{b_i})/(C+D\sqrt[3]{b_i})\) by cancelling the
  quadratic term. Then
  \((A-C\zeta_9)/(D\zeta_9-B)\) has relative norm \(b_i\) by
  the identity \(A^3+b_i B^3=\zeta(C^3+b_i D^3)\). Take its norm
  down to \(KF_+\) and divide \(b_i\) by that result to get norm
  \(b_i\). For smaller coefficients replace a solution \(\beta\)
  by \(\beta\sigma(v)/v\). A short \(v\) can be found by lattice
  reduction in the sum of the integer lattice and its first two
  images under \(\beta\sigma\), scaled by the corresponding inverse
  powers of \(\mathfrak b_i\).

As internal checks, changing the choice of the cubic root \(r_0\)
in all residue calculations to the second and third roots gives
\((R(0),R(6),[U^2]R)=(9,9,2),(9,0,0)\), respectively. Both give
18 again. Changing the character normalization and recomputing a
real quadratic lift also preserved the answer. Perturbing a norm
element or the exponent multiplier in the real correction was
rejected. Independent replay and review of the higher calculation
remain open.
