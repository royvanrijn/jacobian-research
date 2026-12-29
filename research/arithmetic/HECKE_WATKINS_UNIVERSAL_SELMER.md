# Cusp translations and the two-Selmer bound for the modular degree

Let \(m_E\) be the least degree of a nonconstant map \(X_0(N_E)\to E\)
over \(\mathbb Q\). Put \(v=v_2\) and use the usual Kummer conditions at
all places, including infinity. Write
\[
 u(E)=\dim_{\mathbb F_2}\operatorname{Sel}_2(E/\mathbb Q)
       -\dim_{\mathbb F_2} E(\mathbb Q)[2]
     =\operatorname{rank}E(\mathbb Q)+\dim_{\mathbb F_2}\mathrm{Ш}(E/\mathbb Q)[2].
\]
The last equality is the Kummer sequence and needs no finiteness assumption.

**Theorem (Rational two-torsion at every conductor).**
For \(E/\mathbb Q\) with \(E(\mathbb Q)[2]\ne0\),
\[
                         v(m_E)\ge u(E).
\]

This is an internal argument awaiting mathematical review. It uses
the [squarefree bound](HECKE_WATKINS_SEMISTABLE.md#rational-two-torsion)
and the [existing descent and twist argument](HECKE_WATKINS_ADDITIVE.md#rational-two-torsion-at-arbitrary-level).
The new argument below treats nonsquarefree \(N=N_E\), \(L(E,1)\ne0\)
and at most one odd additive prime. It uses neither a BSD leading-term
formula nor the transitive modularity argument. In particular it works
with the Selmer group of the specified target. Two-isogenous targets
can have different values of \(u\).

[Qiyue Tang, Theorem 1.1 and (1.2)](https://hexagonmath.org/pdf/2611.00285v1)
give rank divisibility with rational two-torsion and explain why positive
rank kills the Fricke translation. [Patrick Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf#page=2)
gives the Selmer dimension plus \(\omega(N)-1\) when \(2\parallel N\),
rational two-torsion vanishes and the minimal discriminant has odd depth
at every multiplicative prime. Neither statement gives the theorem above.

The obstruction at a single odd additive prime \(p\) has two different
solutions. Involutions away from \(p\) have a parity test on the quotient
because an endomorphism and its complex conjugate would have to act
by the same scalar on a marked line of order \(p\). When one extra twist
is needed and the level stays the same, summing the modular map over the
nonzero squares modulo \(p\) makes the original map a quadratic trace
up to sign. A two-torsion translation then has zero trace in a suitable
local identity component. When twisting lowers the level we use the
norm instead. If only two is additive, a translation of order four
constrains the two-isogeny equations directly.

## Inputs and reduction

Use [§§14.4–14.6 of the draft](../../unpublished/watkins/main.tex),
in particular Theorems 14.2 and 14.3 and the intermediate arguments
(Cpt), (Des), (H), (S), (Man) and (N). Here are the precise uses.
Normalize a minimal map \(\phi\) by \(\phi(\infty)=O\). For the
Atkin–Lehner group, enlarged by \(s:z\mapsto z+1/2\) when \(f=v(N)\ge3\),
write
\[
 \phi g=\epsilon(g)\phi+t(g),\qquad t(g)=\phi(g\infty),
 \qquad H=\ker\epsilon .
\]
The sign is the action on the differential. Write \(W_q=w_{q^{v_q(N)}}\)
for a prime-power involution and \(w_d\) for any exact divisor.
The cocycle law is \(t(gg')=t(g)+\epsilon(g)t(g')\).
Exact-divisor cusp images are torsion by the good Hecke operator
calculation in §14.5. We have \(t(s)=0\), \(\epsilon(s)=-1\) when
present. The restriction to \(H\) is a homomorphism, so
\[
                  v(m_E)\ \ge\ \log_2|H|-\log_2|t(H)|.            \tag{1}
\]
Indeed \(\phi\) factors through the quotient by its translation kernel
in \(H\). By (Cpt), for any normalized map over a number field the
image of \(w_d\infty\) lies in the local identity component at each
bad \(q\nmid d\), at every place above \(q\). See also
[Tang, Lemmas 2.1, 2.3 and 2.4](https://hexagonmath.org/pdf/2611.00285v1).
At an odd additive prime this component has no two-primary torsion.
At additive two over \(\mathbb Q_2\) it has at most two such points
including zero, since the formal group is torsion-free and the smooth
reduction has order two. At multiplicative reduction over a local
field of characteristic zero its subgroup killed by two has order
at most two by Tate uniformization over an unramified splitting field.

Let \(a,m\) count odd additive and odd multiplicative primes respectively.
For \(f=0,1,2,\ge3\) set \(j=0,1,0,2\), respectively. We may assume
\(L(E,1)\ne0\) by Theorem 14.3, so \(\epsilon(w_N)=-1\) by the functional
equation. The group sizes in (H) and the upper bound in (Des) give
\[
 B_0=a+m+j-1,\qquad
 \log_2|H|= B_0+\mathbf1_{f\ge2},\qquad
 u(E)\le B_0+h.                                                   \tag{2}
\]
For \(f\ge3\) the dyadic group is dihedral of order eight generated
by \(s,W_2\), commuting with the odd group. For smaller \(f\) use the
ordinary Atkin–Lehner group. The proof of (Des) precedes any use of
the vanishing translation in the quotient argument. More explicitly,
for any rational kernel of order two the two isogeny Selmer dimensions
sum to at least \(u+2\) by the kernel sequence. One real sign is free,
each multiplicative prime contributes at most one valuation, each odd
additive prime at most two and additive two at most \(j\). A good
prime contributes none. If \(a=0\) take \(h=0\). For \(a=1\) with
prime \(p\), \(h=1\) exactly when both local images at \(p\) are
ramified lines and
\[
 p\equiv1\pmod4,\qquad (p/q)=1\quad(q\text{ odd multiplicative}),
 \qquad p\equiv1\pmod8\quad\text{if }j>0 .                        \tag{3}
\]
Otherwise \(h=0\). Indeed if one image has only even valuations we
lose a coordinate. Otherwise each line imposes a unit equation and
the sum of the two equations on the free sign and the available
multiplicative and dyadic columns has entries \((-1/p),(q/p),(2/p)\)
in additive notation, omitting two if \(j=0\). The vanishing of this row gives (3) by
reciprocity. When \(u=B_0+1\) every available coordinate on both
sides after real positivity must be free, for **every** kernel.

For \(L(E,1)\ne0\), the integer \(u\) is even. We use this only
to conclude \(u=0\) from \(u\le1\). By [Dokchitser–Dokchitser, Theorem 4.19](sources/dokchitser-dokchitser-2008-parity-v3.pdf#page=26),
the two-primary Selmer corank is even. This is the rank plus the
corank of divisible two-primary \(\mathrm{Ш}\). The quotient of two-primary
\(\mathrm{Ш}\) by its divisible part is finite by cofiniteness, and its
two-torsion has square order by [Poonen–Stoll, §1 and Theorem 8](https://arxiv.org/pdf/math/9911267)
since the polarization comes from \([O]\). Divisibility gives
surjectivity on two-torsion to this quotient. Thus \(u\) has the
same parity as the corank.

## No odd additive prime

Here \(f\ge2\). For \(f=2\), both isogenous curves have odd component
group at two by the tame cubic argument in (Des). Hence
\(|E(\mathbb Q)[2]|\le2\) and (1) gives at least \(m-1\), as required.

Suppose \(f\ge3\). Translations for odd exact divisors are killed
by two by commutation with \(s\) and lie in \(E^0(\mathbb Q_2)\). Write \(C\) for their
span, of order at most two. Put \(P=t(W_2)\). If the sign of \(W_2\)
is positive then \(2P=0\), and otherwise \(4P=0\) since
\((sW_2)^4=1\). Thus \(t(H)\subset C+\langle P\rangle\), of order at
most eight. If the image has order at most two, (1) gives \(m+1\).
We must still account for images of orders four and eight.

Use a global minimal equation, complete the square integrally
(\(a_1,a_3\) are even at additive two), and translate a chosen
rational point of order two to \((0,0)\), giving
\[
 E:y^2=x(x^2+Ax+B),\qquad
 E':y^2=x(x^2-2Ax+D),\qquad D=A^2-4B.                             \tag{4}
\]
The point is integral by torsion-freeness of the formal group at two
and prime-to-residue-characteristic injection elsewhere. The two
Kummer maps use the square class of \(x\), with exceptional values
\(B,D\) at zero. If either coefficient \(B,D\) is odd, the Kummer classes on that
side have even valuation at two by comparing terms at \(v(x)\ne0\),
so \(u\le m\).

If \(C\ne0\), choose its generator in (4). It is nonsingular at
two, so \(B\) is odd. This settles image order four. Order eight
requires \(P\) of order four and \(2P\notin C\). At every odd bad
\(q\), \(2P\) lies in the identity component by (Cpt). Thus the
generator of \(C\) is outside it at every such \(q\). If
\(t(W_r)\ne0\) for an odd \(r\), (Cpt) puts it inside at every
other odd bad prime. Hence \(m\le1\), so \(u\le1\) and parity
finishes this case. One cannot uniformly replace (1) here by
\(v(m_E)\ge m\). For instance \(X_0(24)\) has genus one, a rational
cusp and no old elliptic factor, so its own degree is one with \(m=1\).
The genus formula gives index 48, eight cusps and no elliptic points,
and the proper divisor levels have genus zero. The eight positive
automorphisms act faithfully by rational translations on this elliptic
curve. In particular it has rational two-torsion, and the loss of
three powers in (1) actually occurs.

It remains that \(C=0\) and \(P\) has order four. Choose \(2P\) in
(4). The duplication formula gives \(B=b^2\), \(b=x(P)\), and
\(A+2b=(y(P)/b)^2=c^2\) for a nonzero integer \(c\). Both \(b,c\)
are integral because their squares are integral. No odd prime divides
\(B\), since that would make \(2P\) singular there, contrary to (Cpt).
We can assume \(B,D\) both even. Then \(b,A,c\) are even, \(4\mid A\),
and \(4\mid b\) would allow \(x=4X,y=8Y\), contradicting minimality.
Hence \(b=\pm2,\ B=4,\ A=4k\) with \(k\ge0\). The case \(k=0\)
has no odd bad prime and \(u\le1\), and \(k=1\) is singular.
For \(k\ge2\), \(D>0\) and \(A>0\), so on \(E'\) the quadratic
factor is positive for negative \(x\), and the free real sign is on
\(E\). But the class \(-1\) there would require
\[
                   w^2=-r^4+4kr^2s_0^2-4s_0^4
\]
over \(\mathbb Z_2\), with \(r,s_0\) primitive. If \(r\) is odd
the right side is \(3\bmod4\). Otherwise \(s_0\) is odd and after
division by four it is again \(3\bmod4\). This removes one
dimension, so \(u\le m\), exactly what (1) supplies.

## A single odd additive prime

Write \(p\) for this prime. Its conductor exponent is two. At all
other prime-power generators the translations have odd order by
(Cpt) at \(p\). Consequently \(t(H)\) has order at most two and is
zero on elements avoiding \(p\). Indeed on the subgroup avoiding \(p\)
the translations have odd order by composition and on \(H\) they have
two-power order. The kernel of the \(p\)-coordinate in \(H\) has index at most two.
In particular for \(f\ge2\) we already have \(v(m_E)\ge B_0\).

### Keeping the level at p in the fixed point argument

We prove \(v(m_E)\ge B_0=m+f\) for \(f\le1\), including when
\(h=0\). By (1) we may assume \(t(H)\ne0\). Put
\(J=H\cap\{g:p\text{ is absent}\}\), so \([H:J]=2\). There is a
negative involution \(w\) avoiding \(p\), obtained by multiplying
\(w_N\) by a positive element using \(p\). The map on \(X_0(N)/J\)
induced by \(\phi\) is equivariant for \(w\) and
\(R\mapsto t(w)-R\) on \(E\). The latter has a rational fixed point
since \(t(w)\) has odd order.

We claim that \(w\) has **no real fixed point** on this quotient.
Suppose one exists and lift it to a complex point of \(X_0(N)\). Some \(w_d\in wJ\) fixes
the lift and complex conjugation takes it to a translate by some
\(w_e\in J\). Here \(d>1\) is squarefree and \(p\nmid de\). The lift
is not a cusp since \(w_d\) toggles the denominator at each prime
of \(d\), all of exponent one. On the elliptic curve of the lift,
the degree-\(d\) isogeny followed by the identifying isomorphism
gives an endomorphism \(\alpha\) carrying the \(d\)-torsion onto
its own cyclic kernel and preserving the distinguished line of
order \(p\) inside the level subgroup. Thus \(d\mid b=\operatorname{tr}\alpha\)
by Cayley–Hamilton. The endomorphism cannot be scalar since \(d\)
is squarefree. Hence \(|b|<2\sqrt d\). For \(d\ge5\), \(b=0\).
For \(d=2,3\) the extra possibilities are \(b=\pm d\). In all
cases \(p\nmid b^2-4d\), including \(d=2,3\) since \(p\) is odd
and prime to \(d\).

The degree-\(e\) isogeny to the conjugate curve carries the marked
\(p\)-line to its conjugate. Transporting the conjugate endomorphism
back gives \(b-\alpha\), since isogeny transport preserves the
complex differential and conjugation conjugates its scalar. This
identification holds on \(p\)-torsion because \(e\) is prime to
\(p\). If \(\alpha\) acts by \(\lambda\) on the line, its conjugate
acts by the same integer modulo \(p\) on the conjugate line. Therefore
\(2\lambda=b\bmod p\) and \(\lambda^2-b\lambda+d=0\bmod p\),
contradicting the discriminant test.

Pull back the rational fixed point of the target. Geometric points
not fixed by \(w\) come in pairs, and the fixed ones in conjugate
pairs, with multiplicities preserved. Thus \(m_E/|J|\) is even.
This proves the asserted bound. Together with (1) for \(f\ge2\)
it settles \(u\le B_0\) in all cases.

### The remaining dimension

Assume henceforth \(u=B_0+1\), so (3) holds. We may assume \(E\)
optimal. Indeed the preceding bound \(B_0\) works on the optimal
curve at the same conductor, with the same central value and
nontrivial rational two-torsion. An even minimal isogeny to the
target adds at least one to the degree valuation. An odd isogeny
identifies the two-Selmer groups and rational two-torsion. See
[Tang, Lemma 1.2](https://hexagonmath.org/pdf/2611.00285v1#page=3)
for factorization and cyclicity. The argument does not transport
Selmer dimensions across an even isogeny.

If \(t(H)=0\), (1) suffices for \(f\ge2\). For \(f\le1\) use the
integral quotient argument of §14.6 with \(h=1\). The original form
and the sign-matched twist by \(p\), raised by the two degeneracy maps
if necessary, have integral half-sum by (S). The twist is orthogonal
to the original since an isogeny to a positive quadratic twist would
give a nonzero anti-invariant real endomorphism. The proof in §14.6
puts the half-sum in the Néron cotangent lattice on \(X_0(N)/H\)
using its expansions on the one or two principal components. Pullback
by the dual of the descended map gives
\((m_E/(2|H|c_E))\omega_E\) for the integral Manin constant \(c_E\).
This gives \(v(m_E)\ge B_0+1\). The only use of (AtZero) for this
step in the draft was to obtain the factorization now assumed.
We are left with \(t(H)\ne0\).

### A quadratic trace when twisting preserves the conductor

Suppose twisting by \(p\) leaves the exponent at \(p\) equal to two.
Let \(\chi\) be the quadratic character modulo \(p\) and
\(K=\mathbb Q(\sqrt p)\), real by (3). Write \(\sigma\) for its
nonidentity automorphism. Define a sum using the elliptic group law,
\[
                 Q(z)=\sum_{\chi(b)=1}\phi(z+b/p),                \tag{5}
\]
over nonzero residue classes. This is a map \(X_0(N)_K\to E_K\)
taking infinity to zero, and it satisfies
\[
                            Q+Q^\sigma=-\phi.                    \tag{6}
\]

Here are details of descent. For \(\tau_b:z\mapsto z+b/p\) and
\(\gamma=\left(\begin{smallmatrix}A&B\\ C&D\end{smallmatrix}\right)
\in\Gamma_0(N)\), take \(b'\equiv bD/A\bmod p\).
Then \(\tau_b\gamma\tau_{b'}^{-1}\in\Gamma_0(N)\), since \(p^2\mid C\).
The multiplier \(D/A\equiv D^2\bmod p\) preserves the set of squares.
This proves invariance of the sum. Each summand extends at cusps on
a common finite congruence cover, for example by taking principal
level \(Np^2\). Thus the descended complex map is algebraic. In the
formal parameter at infinity the summands substitute
\(\zeta_p^b q\) into the rational series of \(\phi\). The square
subgroup preserves the resulting series and a nonsquare exchanges
it with the complementary sum. This proves field descent and the
conjugation assertion, since the expansion determines the map on
the rational model. Equivalently, the pullbacks of rational coordinate
functions have invariant Laurent series, hence are invariant rational
functions. Summing over **all** residues including zero gives zero
differential since \(a_{pn}(E)=0\) for all \(n\), and value zero at
infinity. This proves (6).

In the differential of (5), the multiplier on the \(n\)-th coefficient
for \(p\nmid n\) is \((-1+\chi(n)G)/2\), with
\(G=\sum_b\chi(b)\zeta_p^b\). The twist also has zero coefficients
at multiples of \(p\), so the differential is a linear combination
of the original and the twisted newform. They have identical signs.
Away from \(p\) the multiplier is \(\chi(q)^{v_q(N)}\) by the
unramified twist rule and is one by (3) or even exponent. At \(p\)
the surviving case has tame inertia of order four. Since
\(p\equiv1\bmod4\), the determinant-one normalization splits into
inverse characters, and the product of their root numbers changes
by \(\chi(-1)=1\). At \(s\) both forms have zero even coefficients
when \(f\ge3\). These are the local calculations of §14.5 and
[Tang, §5.1](https://hexagonmath.org/pdf/2611.00285v1).

Consequently for any involution \(g\in H\), \(Q g=Q+U\) with
\(U=Q(g\infty)\in E(K)[2]\). Equation (6) gives
\[
                         -t(g)=U+U^\sigma.                       \tag{7}
\]
If \(g=w_d\) avoids a multiplicative prime, both terms on the right
belong to the same local identity component by (Cpt), using both
maps at one fixed place of \(K\). Its subgroup killed by two has
order at most two. The terms are both zero or both nonzero, hence
equal. This proves \(t(g)=0\). The same proof works at additive two
if two splits in \(K\), and for \(g=s w_d\) avoiding two because
\(Qs=-Q\).

For \(f\le1\), take a negative prime-power generator \(W_q\) outside
\(p\), which exists by the negative element avoiding \(p\) constructed
above. Then \(g=w_N W_q\) is positive, uses \(p\) and avoids the
multiplicative prime \(q\). Its translation must be nonzero since
\(t(H)\ne0\) and the kernel is exactly the subgroup avoiding \(p\).
This contradicts (7). For \(f\ge3\) use \(g=W_p\) or \(sW_p\),
whichever is positive. It avoids two, which splits by (3). For
\(f=2\) and \(m>0\), choose any odd multiplicative \(q\). If
\(W_q\) is negative take \(w_N W_q\). If positive, start with any
positive element using \(p\) and remove \(q\) by multiplication
by \(W_q\) if necessary. Again (7) contradicts nonvanishing.
For \(f=2,m=0\), (2) gives \(u\le1\) and parity suffices.

### When twisting lowers the conductor

Let \(F=E^{(p)}\), let \(F_0\) be its optimal curve, and put \(t=0\)
for good reduction of \(F\) at \(p\), \(t=1\) for multiplicative.
There are \(m+t\) odd multiplicative primes of \(F\), no odd additive
ones and the same conductor exponent at two. Write
\(V(F)=v(m_F/c_F^2)\). By [Tang, Proposition 5.4](https://hexagonmath.org/pdf/2611.00285v1#page=25)
or the unfolding in §14.2 and (N),
\[
 v(m_E)\ge V(E)=V(F)+G_p,\qquad
 G_p=\begin{cases}
 v\big((p-1)(p+1-a_p(F))(p+1+a_p(F))\big)&t=0,\\
 v(p^2-1)&t=1 .
 \end{cases}                                                     \tag{8}
\]
Indeed \(p\) is a positive fundamental discriminant supported at a
semistable prime of \(F\), and the area ratio is a dyadic unit by
unramified twisting at two. Good reduction gives even \(a_p(F)\)
by rational two-torsion. Hence \(G_p\ge4-t\) by (3), and
\(G_p\ge5-t\) if \(p\equiv1\bmod8\).

For \(f\ge2\), (Man) gives \(V(F)\ge v(m_{F_0})-1\).
The translation bounds in the first two paragraphs of the case
without odd additive primes give \(v(m_{F_0})\ge m+t-1\) for
both \(f=2\) and \(f\ge3\), independently of the central value of
\(F_0\). Indeed for \(f=2\) the sign kernel has size at least
\(2^{m+t}\) and loses at most one power, and for \(f\ge3\) it has
size \(2^{m+t+2}\) and loses at most three. Thus (8) gives at least
\(m+2\) if \(f=2\), and \(m+3\) if \(f\ge3\), enough in (2).

Now suppose \(f\le1\) and write \(n=m+f+t=\omega(N_F)\).
The squarefree bound gives \(v(m_{F_0})\ge n-2\). We need to
control the differential of the isogeny to \(F\). We spell out
the part of [Tang, proof of Proposition 3.7](https://hexagonmath.org/pdf/2611.00285v1)
needed for this semistable base. Use the cyclic minimal isogeny from
\(F_0\), taking the two-primary part first in \(k\) steps of degree
two. Each minimal differential multiplier is \(1\) or \(2\) up to
sign since the dual multipliers multiply to two. The nonunit steps
are an initial segment of length \(b\). Indeed in good ordinary
reduction there is only one possible connected kernel, and for
multiplicative reduction only the squaring Tate map is nonunit.
After a unit step its dual is that unique nonunit step and cyclicity
forbids backtracking. The odd part has unit multiplier at two.
Since \(c_{F_0}\) is odd ([Tang, Proposition 2.6](https://hexagonmath.org/pdf/2611.00285v1#page=10)),
\[
                     V(F)=v(m_{F_0})+k-2b\ge n-2-b.              \tag{9}
\]

The dual of the initial segment is an isogeny into \(F_0\) with
unit differential at all primes. By Tang, Proposition 2.5, its
kernel of order \(2^b\) consists of rational points in every bad
identity component of its source. This is the lifting and diamond
argument of (Cpt) applied to the composite. The unit differential
makes the formal kernel trivial at two by inversion. If \(f=1\)
reduction into the torus of odd order forces \(b=0\). If \(f=0\)
reduction into the group over \(\mathbb F_2\) of order at most five
forces \(b\le2\).

For \(b\le1\), (8) and (9) give \(v(m_E)\ge m+f+1\), as desired.
For \(b=2,t=0\), the intermediate curve with the rational kernel
has point count divisible by four at \(p\). Hence both \(p+1\pm a_p(F)\)
are divisible by four and \(G_p\ge6\), sufficient again.
Only \(f=0,b=2,t=1\) remains.

In this case **all primes of \(N_F\) are \(1\bmod4\)**. Indeed
choose the nonzero translation \(T\) on \(H\) for \(E\). It equals
the two-primary part of \(t(W_p)\) up to sign, since all other
translations have odd order. Thus \(T\) lies in every multiplicative
identity component by (Cpt). It is étale at good two. Otherwise the
dual of the quotient by \(T\) would have unit differential everywhere
and Tang, Proposition 2.5 would put its kernel in the identity
component at the odd additive prime \(p\), which is impossible.
With kernel \(T\), every odd multiplicative coordinate is therefore
on the \(E'\) side of (4) by Tate uniformization. That side at two is
unramified by the constant kernel, as in §14.4. By equality in (2)
each of these primes alone is an allowed positive square class,
so is \(1\bmod4\). The prime \(p\) itself satisfies (3).

For clarity, the squarefree proof in §14.4 gives
\[
           v(m_{F_0})\ge n-1\quad
           \text{if every prime of }N_F\text{ is }1\bmod4.         \tag{10}
\]
This particular implication does not require equality in Selmer
descent on \(F_0\). Here is the argument. By the component calculation
there the positive subgroup has translation image of dimension at
most one. Only nontrivial sign and a nonzero translation \(T_0\)
need consideration. At most one prime detects \(T_0\) in the component
group. For positive Fricke sign this follows from zero Fricke
translation and complementary divisors. For negative Fricke sign
the prime coordinates on the positive subgroup are pairwise distinct,
and each detecting prime must read the same nonzero translation
functional. Choose a negative involution omitting that prime if
present, possible because its prime coordinate is nonzero on the
positive subgroup. Let \(P_0\) be its cusp image. In descent with
kernel \(T_0\) the \(F_0\)-side class of \(P_0\) is unramified at
all odd primes. At the possible exception it belongs to the identity
component, where the dual map lifts it over the unramified splitting
field or a further unramified extension by taking a square root of a unit. At good two the valuation
is even. Thus the class is \(\pm1\).

Write \(\eta_0\) for the quotient by \(T_0\). Descend the composite
with \(\eta_0\) through the entire positive subgroup. On the target
the negative involution has a fixed point over \(\mathbb Q(i)\),
since a lift of \(P_0\) through the dual doubles to \(\eta_0(P_0)\).
The four-torsion test of [§14.4](../../unpublished/watkins/main.tex)
makes every fixed orbit on the source even over that field. In brief,
a lift fixed by \(w_d\) has an endomorphism squaring to \(-d\),
nonscalar modulo two since \(d\equiv1\bmod4\). Transport by an
isogeny of degree \(1\bmod4\) gives determinant one on four-torsion
over \(\mathbb Q(i)\), whereas an invertible anticommuting operator
in a cyclic basis has determinant \(-x^2-dy^2\equiv-1\bmod4\).
The stabilizer must therefore fix \(\sqrt{-d}\), quadratic over
\(\mathbb Q(i)\) since \(d>1\) is squarefree. The degree
\(2m_{F_0}/2^{n-1}\) is even, proving (10).

Using (10) in (9) gives \(V(F)\ge n-1-2=m-2\). Now \(G_p\ge3\)
in (8), giving \(m+1=B_0+1\). This finishes the rational two-torsion
argument. \(\square\)

## Universal consequence

**Corollary (Universal Selmer bound with the transitive inputs).**
Assume the support and base change, local correspondence, deformation
and adjoint vanishing inputs of [Theorem 1.1 in the draft](../../unpublished/watkins/main.tex)
for the curves with \(E(\mathbb Q)[2]=0\). Then for every elliptic
curve over \(\mathbb Q\),
\[
 \boxed{\displaystyle v_2(m_E)\ge
 \dim_{\mathbb F_2}\operatorname{Sel}_2(E/\mathbb Q)-
 \dim_{\mathbb F_2}E(\mathbb Q)[2].}
\]

Indeed the [transitive estimate](HECKE_WATKINS_STRICT.md) gives
exactly the needed lower bound or better for trivial rational
two-torsion. Apply the theorem above in every other case.
The conditional transitive proof and its inputs still need review.
This combination introduces no further hypothesis on \(\mathrm{Ш}\).

## Evidence and review

The [population comparison](../../unpublished/watkins/verification/nonsquarefree.py)
was rerun internally with Python 3.12.3 and PARI/GP 2.15.4 from the
repository root using the nine digest-checked ecdata files specified
in [verify.py](../../unpublished/watkins/verification/verify.py).

~~~sh
python3 -B unpublished/watkins/verification/nonsquarefree.py CACHE --jobs 4
~~~

The eight table rows matched, with 71,310 nonsquarefree rational
two-torsion models, 30,288 of recorded rank zero with \(a<2\), and
zero observed failures. This comparison uses the recorded modular
degrees and the descent output. It tests neither central nonvanishing
nor the cusp translations. No numerical comparison is used in the proof.

Independent review is open. Check the real orbit argument including
\(d=2,3\), the common character and field of definition in (5)–(7),
the order-eight case at two, the semistable isogeny loss and the use
of (10) without an equality hypothesis. Review of the inherited
arguments, including the integral quotient in §14.6, remains separate.
There is no independent replay, formal verification or external review
of this proof here.
