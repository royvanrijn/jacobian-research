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

The [paper](../../unpublished/watkins/watkins.pdf#page=109) now gives
the whole proof of Theorem 14.3 in §§14.5–14.7. For the argument
below use only Theorem 14.2, the part under (AtZero), and the
independently proved estimates (Cpt), (Des), (H), (Tr), (S), (Man)
and the local norm calculation before (N). Here are the precise uses.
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
\(t(w_N)\ne O\) and \(a\le1\) by the proof under (AtZero).
Then \(L(E,1)\ne0\) since central vanishing would kill the translation.
Hence \(\epsilon(w_N)=-1\) by the functional equation. The group
sizes in (H) and the upper bound in (Des) give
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
reciprocity. In particular \(u=B_0+1\) forces (3). We will need
only these congruences, with no equality assumption on a twist.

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
most eight. Here \(\phi sW_2=\phi-P\) for negative \(W_2\), and
the cocycle law gives the containment even for noncommuting words. If the image has order at most two, (1) gives \(m+1\).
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
generator of \(C\) is outside it at every such \(q\). By the
cocycle law some odd prime-power generator \(W_r\) must give this
nonzero value. By (Cpt) it lies inside at every other odd bad prime. Hence \(m\le1\), so \(u\le1\) and parity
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
division by four it is again \(3\bmod4\). The exceptional Kummer
values \(1,B\) also exclude \(-1\). This rules out the vector
with just the free sign and all valuation coordinates zero.
Excluding this single vector makes the joint subspace proper,
so \(u\le m\), exactly what (1) supplies.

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
For \(d=2,3\) the extra possibilities \(b=\pm d\) give
discriminants \(-4,-3\) respectively. Thus \(p\nmid b^2-4d\)
in all cases, since \(p\) is odd and prime to \(d\).

Let \(\beta:A\to\overline A\) be the degree-\(e\) isogeny
followed by the identifying isomorphism. It takes the marked
\(p\)-line isomorphically to its conjugate since \(p\nmid e\).
We have an equality of actual morphisms
\[
               \overline\alpha\,\beta=\beta([b]-\alpha).
\]
Indeed the two differentials agree since the conjugate of the
complex scalar of \(\alpha\) is its trace minus that scalar.
Differentiation is injective on homomorphisms in characteristic
zero. This works for any choices of the isomorphisms, including
at elliptic points, and requires no coprimality between \(d,e\).
If \(\alpha\) acts by \(\lambda\) on the line, its conjugate
acts by the same integer modulo \(p\) on the conjugate line. Therefore
\(2\lambda=b\bmod p\) and \(\lambda^2-b\lambda+d=0\bmod p\),
contradicting the discriminant test.

Pull back the rational fixed point of the target. Geometric points
not fixed by \(w\) come in pairs, and the fixed ones in conjugate
pairs, with multiplicities preserved. Thus \(m_E/|J|\) is even.
This proves the asserted bound. Together with (1) for \(f\ge2\)
it settles \(u\le B_0\) in all cases.

### The remaining dimension

Assume henceforth \(u=B_0+1\), so (3) holds. We keep the given
target \(E\). If twisting by \(p\) lowers the level, the norm
argument below works for every translation image. First suppose
the exponent at \(p\) remains two.

### A quadratic trace when twisting preserves the conductor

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
The upper right entry of \(\tau_b\gamma\tau_{b'}^{-1}\) is
\[
 B+(bD-Ab')/p-bb'C/p^2.
\]
It is integral since \(p^2\mid C\). The diagonal entries are
\(A+bC/p,D-Cb'/p\), and the lower left entry stays \(C\).
Thus the product lies in \(\Gamma_0(N)\).
The multiplier \(D/A\equiv D^2\bmod p\) preserves the set of squares.
This proves invariance of the sum. The individual translations
need not give maps at level \(N\). Each summand extends at cusps on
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
equal. This compares two points at one place even if \(\sigma\)
exchanges the places. It proves \(t(g)=0\). The same proof
works at additive two
if two splits in \(K\), and for \(g=s w_d\) avoiding two because
\(Qs=-Q\).

Suppose \(t(H)\ne0\). For \(f\le1\), take a negative prime-power generator \(W_q\) outside
\(p\), which exists by the negative element avoiding \(p\) constructed
above. Then \(g=w_N W_q\) is positive, uses \(p\) and avoids the
multiplicative prime \(q\). Its translation must be nonzero since
\(t(H)\ne0\) and the kernel is exactly the subgroup avoiding \(p\).
This contradicts (7). For \(f\ge3\) use \(g=W_p\) or \(sW_p\),
whichever is positive. These are involutions since \(s\) commutes
with \(W_p\). They avoid two, which splits by (3). For
\(f=2\) and \(m>0\), choose any odd multiplicative \(q\). If
\(W_q\) is negative take \(w_N W_q\). If positive, start with any
positive element using \(p\) and remove \(q\) by multiplication
by \(W_q\) if necessary. Again (7) contradicts nonvanishing.
For \(f=2,m=0\), (2) gives \(u\le1\) and parity suffices.

It remains in the unchanged-level case to consider \(t(H)=0\).
For \(f\ge2\) use (1). For \(f\le1\) the map factors through
\(Y=X_0(N)/H\), precisely the hypothesis needed in the first
part of §14.6. The half-sum of the two normalized forms is integral
at two by the coefficient rule \(a_n\mapsto\chi(n)a_n\) and
vanishing at multiples of \(p\). Both forms have the same signs, descend to \(Y\)
and are orthogonal by the positive-twist argument of §14.5.
The cusp tests on the one or two principal components in §14.6
therefore put the half-sum on \(Y\) in the Néron cotangent lattice.
Pullback by the dual of the descended map gives
\((m_E/(2|H|c_E))\omega_E\). Since \(c_E\) is integral at two,
\(v(m_E)\ge B_0+1\). This uses the factorization directly, without
assuming \(\phi(0)=0\).

### When twisting lowers the conductor

Now suppose the exponent drops. Let \(F=E^{(p)}\), let \(F_0\) be its
optimal curve, and put \(t=0\)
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
the part of [Tang, Lemma 1.2 and proof of Proposition 3.7](https://hexagonmath.org/pdf/2611.00285v1)
needed for this semistable base. Use the cyclic minimal isogeny from
\(F_0\), taking the two-primary part first in \(k\) steps of degree
two. Each minimal differential multiplier is \(1\) or \(2\) up to
sign since the dual multipliers multiply to two. The nonunit steps
are an initial segment of length \(b\). Good supersingular
reduction is excluded by rational two-torsion as in §14.4.
In good ordinary
reduction there is only one possible connected kernel, and for
multiplicative reduction only the squaring Tate map is nonunit.
After a unit step its dual is that unique nonunit step and cyclicity
forbids backtracking. The odd part has unit multiplier at two.
Since \(c_{F_0}\) is odd by the semistable comparison in §14.1
(compare [Tang, Proposition 2.6](https://hexagonmath.org/pdf/2611.00285v1#page=10)),
\[
                     V(F)=v(m_{F_0})+k-2b\ge n-2-b.              \tag{9}
\]

The dual of the initial segment is an isogeny into \(F_0\) with
unit differential at all primes. Each dual step has multiplier
\(\pm1\), as both multipliers are integers with product two.
By Tang, Proposition 2.5, its kernel of order \(2^b\) consists of rational points in every bad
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

In this last case let \(A\) be the source of the dual of the two
initial steps. Its kernel is cyclic of order four by cyclicity
of the original chain and duality. A generator \(P\) is rational
and has **exact order four on the smooth reduction at every prime**.
Indeed at two we just proved injectivity. At an odd prime \(\ell\) the
kernel of reduction in the identity component is pro-\(\ell\),
and at bad primes membership in that component is essential here.

For clarity we derive the integral form. On a global minimal
Weierstrass equation \(P\) is integral everywhere since it never
reduces to the origin. Translate to \(P=(0,0)\), so \(a_6=0\).
Then \(-P=(0,-a_3)\). The two reductions are distinct at every
prime, so \(a_3=\pm1\). An integral shear in \(y\) of slope
\(a_4/a_3\) makes the tangent \(y=0\). In the resulting equation
\[
             y^2+a_1xy+a_3y=x^3+a_2x^2
\]
the third tangent intersection \((-a_2,0)\) is \(-2P=2P\).
Negation therefore gives \(a_3=a_1a_2\), so both factors are
units. Reversing \(y\) if necessary gives
\[
 y^2+xy+dy=x^3+dx^2,\qquad d=\pm1,\qquad
 \Delta=1-16d,\quad c_4=17-16d.                                  \tag{10}
\]
Compare [Barrios, Lemma 2.6 and Table 1](https://arxiv.org/pdf/2001.01016v3#page=7)
for the field-valued Tate normal form. The unit calculation above
is what keeps these changes integral. Both discriminants are
squarefree, hence \(N_F=N_A\) is \(15\) or \(17\).

Since \(t=1\), \(p\mid N_F\). At conductor \(15\), \(p=3\) fails
\(p\equiv1\bmod4\), while \(p=5\) fails \((5/3)=1\) in (3).
At conductor \(17\) we have \(p=17\), \(m=f=0\), hence \(u\le1\)
and parity gives \(u=0\). Alternatively (8) gives \(G_{17}=5\)
against a loss of at most two from the nonnegative optimal degree
valuation. This finishes the rational two-torsion argument. \(\square\)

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

### Internal adversarial review

This was a second pass by the author of the argument. Four
potential shortcuts are material to the proof.

* At \(d=2,3\) one cannot infer trace zero. The marked line and
  the discriminant test handle the other traces as well.
* The individual translates in (5) need a common cover. The
  identity-component test in (7) uses the two conjugate maps
  at the same place and an involution in \(H\).
* At two the degree estimate \(v(m_E)\ge m\) can fail. The
  level \(24\) example tests the need for the separate case
  \(|t(H)|=8\). The quartic only needs to exclude one sign vector.
* The norm comparison keeps \(c_F\) for the actual twist and
  applies the unit differential argument to the **dual composite**.
  Formula (10) uses injective reduction of its entire kernel.
  This removes any need for a strengthened squarefree bound or
  for transporting Selmer dimensions across an even isogeny.

The following separate check uses the same pinned inputs. It tests
\(v(m_E)\ge m+j\) on the 38,994 models with exactly one odd additive
prime, finding nine equalities and no failures. Among these, 692
pass the congruence and symbol tests (3) after omitting \(f=2,m=0\).
The twist exponents at \(p\) are \(0,1,2\) on 50, 466, 176 models
respectively. All 692 have \(v(m_E)\ge m+j+1\). This last filter does
not test the local lines in (Des) or assert equality in descent.
As a negative control for the two-adic case, suppressing the
order-eight exception in \(v(m_E)\ge m\) fails on exactly \(24.a4\)
among 22,810 models with \(f\ge3,\ a=0\). These are counts of
models, with no computation of the action on the cusps.

From the repository root replace CACHE by the same input directory.

~~~sh
python3 -B - CACHE <<'PYTHON'
import sys, subprocess
from pathlib import Path
sys.path.append("unpublished/watkins/verification")
from verify import label, prime_powers, records, require

single, dyadic, tests = [], [], []
for x in records(Path(sys.argv[1])):
    if x["torsion"] % 2:
        continue
    powers = dict(prime_powers(x["conductor"]))
    f = min(powers.pop(2, 0), 3)
    j = (0, 1, 0, 2)[f]
    additive = [p for p, r in powers.items() if r > 1]
    mult = [p for p, r in powers.items() if r == 1]
    m, d = len(mult), x["degree"]
    v = (d & -d).bit_length() - 1
    if not additive and f == 3:
        dyadic.append((label(x), v - m, m))
    if len(additive) != 1:
        continue
    single.append(v - m - j)
    p = additive[0]
    if (p % 4 == 1 and (not j or p % 8 == 1) and (f != 2 or m)
            and all(pow(p, (q-1)//2, q) == 1 for q in mult)):
        tests.append((x["ainvs"], p, v - m - j))
require((len(single), min(single), single.count(0)) == (38994, 0, 9), "single")
require(len(dyadic) == 22810, "dyadic")
require([x for x in dyadic if x[1] < 0] == [("24.a4", -1, 1)], "control")
code = "".join(f"print(elllocalred(elltwist(ellinit({a}),{p}),{p})[1])\n"
               for a, p, _ in tests)
out = subprocess.run(["gp", "-fq"], input=code, text=True,
                     capture_output=True, check=True)
require(not out.stderr, out.stderr)
exponents = list(map(int, out.stdout.splitlines()))
require(len(exponents) == len(tests) == 692, "twist count")
require([exponents.count(i) for i in range(3)] == [50, 466, 176], "drops")
require(min(s for _, _, s in tests) >= 1, "extra power")
print("Degree comparisons and negative control passed")
PYTHON
~~~

Independent review is open. Check the real orbit argument including
\(d=2,3\), the common character and field of definition in (5)–(7),
the order-eight case at two, the semistable isogeny loss and the
integrality and specialization in (10). Review of the inherited
arguments, including the integral quotient in §14.6, remains separate.
There is no independent replay, formal verification or external review
of this proof here.
