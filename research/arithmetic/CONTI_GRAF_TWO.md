# Opposite-sign twins at two

**Theorem CG2 (Isolated and double valuations).**
Let \(f\) be a normalized newform on \(\Gamma_0(2)\) of even weight
\(k>2\), with trivial character. Fix an embedding into
\(\overline{\mathbb Q}_2\), put \(v=v_2,\ v(2)=1\), and use the
Fontaine–Mazur invariant with logarithm zero at two. Suppose
\[
 L=-v(\mathcal L_f)>C=\lfloor\log_2(k-2)\rfloor+5 .
\]
Count eigenlines of valuation \(-L\) **within the sign of \(f\)**.

For multiplicity one or two, without any field hypothesis,
there is a unique normalized newform \(g\) at this
weight and level satisfying all three conditions
\[
 \varepsilon_g=-\varepsilon_f,\qquad
 v(\mathcal L_f+\mathcal L_g)\ge-C,\qquad
 v(a_h(f)-a_h(g))\ge L+1\quad(h\text{ odd}).                 \tag{1}
\]
Here \(\varepsilon\) is the Fricke sign. Uniqueness is among all
geometric eigenlines. In particular this proves
[Conti–Gräf, arXiv:2602.15211v1, Conjecture 1 on p. 2 and
Conjecture 1.9](https://arxiv.org/pdf/2602.15211#page=2) in these cases.
The complete-splitting hypothesis concerns every place of the
coefficient field over two. We check it below at 50, at 398 and in two
infinite sequences of weights.

The range includes **every weight below 794** and all
\(4\cdot 2^R+2e\) for \(R\ge2,\ e=0,1\), by CG2.3.
At weight 50 the unique admissible pair has sum valuation \(-4\)
and exact Fourier congruence depth 20.

This is an internal proof. The result uses the dyadic operator and
block arguments of [BC1](BUZZARD_CALEGARI.md), [G2](GHOST_TWO.md),
[BP2](L_INVARIANTS_TWO.md) and [KR1–KR2](KRW_TWO.md), including
their review limitations. Conti–Gräf's Theorem 1.7 concerns
\(p\ge11\) with local genericity and gives a valuation match and a
residual representation match. Their §2.2 includes two but requires
a local conjecture for its global deduction. We use no such conjecture.
Arbitrary higher multiplicities at two remain open. The
[local comparison](CONTI_GRAF_LOCAL.md) disproves unrestricted
Conjecture 2 and treats the modular pairs at level 17 in weight 14.

## Why the derivative can identify a twin

Let \(k=4K+2e,\ e\in\{0,1\},\ c=2K+e-1,\ d=\lfloor(K-e)/3\rfloor\),
\(n=K-1-2d,\ R=\lfloor\log_2 K\rfloor\). Write
\(\sigma=-\varepsilon\), so \(a_2=\sigma2^c\), and let \(a_\sigma\)
be the two sign dimensions. Use the depths \(\tau_i\) of
[BP2 (1)](L_INVARIANTS_TWO.md#separation-depths), including repetitions.
The small weights below 12 have at most one new line. For 8 and 10
one may use the one-dimensional calculation below. Otherwise BP2.3
shows that \(P=L-2\) is a depth with \(P>R\) and its multiplicity
\(l\) is the same in either sign. Write
\[
 j_0=\#\{i:\tau_i>P\},\quad a=d+j_0+1,\quad I=[a,a+l-1],
 \quad A=[a,K-a],\qquad w=P-R .
\]
We have \(C=R+6\) or \(R+7\), hence \(w\ge5\).
For \(R<s<P\) the pivot hull has \(I\) as a block of mean
\(c+s-P\), by the proof of BP2.1. In particular \(P\) is integral.
Indeed take \(s\) just below \(P\). The excess of its first pivot
over the mean is \(P-E_{j_0+1}\) in BP2 (1). For a singleton this
vanishes. Otherwise [BC1 (14a)](BUZZARD_CALEGARI.md#the-geometry-of-one-step)
identifies the excess as \(v(K-\min I-\max I)-E_{\min I}(\min I+\max I)\),
an integer since \(2\max I<K\) and \(s>R\).

In the weight parameter \(t=(k'-k)/4\), the derivative of \(U_2^2\)
on the new families is diagonal with entries
\(-4\cdot2^{k-2}\mathcal L_f\) by [BP2 (10)](L_INVARIANTS_TWO.md#the-dyadic-derivative).
The derivative is intrinsic because the constant term is scalar.
Use the simultaneous sign and the reciprocal coordinate
\[
                         V_f=-\frac{\sigma}{2^{P+2}\mathcal L_f}.
                                                               \tag{2}
\]
It is a unit for each line in this group. Cancellation means that
opposite-sign coordinates are close. At multiplicity one there is
only one candidate. At multiplicity two we will distinguish the
two candidates by a further digit and, where needed, by \(T_3\).

The idea is to let the **spectral** coordinate \(X\) vary and solve
for the weight. The two specializations \(X=1,-1\) then belong to
one analytic family. A long annulus gives control of (2). For the
Hecke comparison we will instead use two independent generic points
on the unit circle, where projection onto an eigenline costs little.

## An annulus with the two signs removed

Let \(F(t,X)=\det(1-2^{-c}XU_2)\) on overconvergent cusp forms
at weight \(k+4t\). Write \(H\) for the height of its polygon at
\(d\) at \(t=0\) and \(h_0=H-\sum_i(\tau_i-P)_+\). Set
\[
 t=2^P(X^{-1}-X)V,\qquad
 G(X,V)=\frac{2^{-h_0}X^{-d} F(t,X)}
                  {(1-X)^{a_+}(1+X)^{a_-}} .                 \tag{3}
\]
On every closed subannulus \(|v(X)|\le z<w\), for \(v(V)\ge0\),
this is analytic. Indeed, in \([t^j]F\) one can divide out
\((1-X)^{(a_+-j)_+}(1+X)^{(a_--j)_+}\) by BP2.2 (7).
Each coefficient is entire in \(X\) by G2.1 (19), so the division
holds also on the enlarged disc, by polynomial division at the two
points. Substitution supplies the other factors. The resulting
series converges in Gauss norm at both boundaries. Before division
this follows from \(v(t)\ge P-z>R\) and the uniform principal-minor
bound in G2.1, and division changes the Gauss valuation by a fixed
amount, by multiplicativity.

Here and below the unit circle means the affinoid \(v(X)=0\),
with functions given by convergent Laurent series. We claim
\[
        G=\sum_{m\in\mathbb Z}G_m(V)X^m,\qquad
        v_G(G_m)\ge |m|w .                                    \tag{4}
\]
The norm valuation on the left is the least coefficient valuation.
At \(v(X)=z\ge0\) use the weight Gauss depth \(s=P-z\) in BP2.1.
At generic residues \(t\) has exactly this depth. The slopes
relative to \(c\) in the central group are
\(\pm(\tau_i-s)_+\) with a possible zero. After adding \(z\)
the negative ones sum to \(-\sum_i(\tau_i-P)_+\). The preceding
\(d\) slopes are strictly smaller than the first central one and
their shifted sum is \(H+dz\). All later slopes are positive after
this tilt. Hence the Gauss valuation of the substituted numerator
before \(2^{-h_0}X^{-d}\) is \(h_0+dz\). This is a joint Gauss
calculation since \(V\) is free, so its generic residue makes the
weight residue independent of that of \(X\). At \(v(X)=-z\) the
reflected list gives \(h_0-(d+n)z\) instead. The denominator in
(3) then costs \(-nz\). At both boundaries \(G\) has Gauss valuation
zero. Letting rational \(z\) tend up to \(w\) gives (4).

At \(X=\sigma\), writing \(X=\sigma(1-y)\), one has
\(t=2^{P+1}\sigma yV+O(y^2)\). The family factor
\(1-\sigma X u_f(t)\), with \(u_f(0)=1,\ u'_f(0)=-2\mathcal L_f\),
becomes \(y(1+\sigma2^{P+2}\mathcal L_f V)+O(y^2)\).
The simultaneous factorization in BP2.3 therefore gives
\[
 G(\sigma,V)=b_\sigma 2^{H-h_0}
     \prod_{a_2(f)=\sigma2^c}(1+\sigma2^{P+2}\mathcal L_f V),
 \qquad v(b_\sigma)=0 .                                      \tag{5}
\]
The constant uses \(v(Q_0(\sigma))=H\) in BP2.2.
Each signed polynomial has Gauss valuation zero by BP2.3. In
particular its reduction is a monomial of degree \(j_0\) times
a unit scalar times the product of the \(l\) unit-root factors.
The factors of deeper lines supply the monomial.

For completeness, in weights 8 and 10 use \(K=2,\ d=0,\ n=1\)
and \(R=1\). The pivot at index one has valuation \(c\) at each
Gauss depth \(s>1\) by BC1 (9), (11). The right tail estimate in
BP2.1 applies for \(\ell\ge2\), so (5) of BP2.2 holds with empty
list and \(H=0\). The same noncritical family argument applies.
Thus no valuation below \(-3\) occurs there.

## Lifting a branch and comparing every odd Hecke operator

**Lemma CG2.1 (Precision on a branch).**
For a line in (2) put
\[
 \delta=v(\partial_VG(\sigma,V_f))
       =\sum_{f'\ne f}v(V_f-V_{f'}),
\]
where the sum is within the same sign and valuation, counting lines.
Suppose \(2\delta<w\). There is a unique opposite-sign coordinate
with \(v(V_g-V_f)>\delta\). It satisfies
\[
 \begin{split}
 v(V_g-V_f)&\ge w+1-\delta,\qquad
 v(\mathcal L_f+\mathcal L_g)\ge -R-1-\delta,\\
 v(a_h(f)-a_h(g))&\ge P+5-\delta\qquad(h\text{ odd}).
 \end{split}                                                   \tag{6}
\]
In particular (1) follows if \(\delta\le2\) and \(L-C>\delta\).
This includes a simple residual root at **any** multiplicity.

**Proof.** The formula for \(\delta\) follows by factoring (5) with
Gauss norm one. In the Laurent algebra of the unit circle over a
complete coefficient field containing \(V_f\), (4) gives
\(v_G(G(X,V_f))\ge w\). The derivative there is a constant of
valuation \(\delta\) plus an error of valuation at least \(w\).
Newton iteration gives a root \(V(X)\) with
\(v_G(V(X)-V_f)\ge w-\delta>\delta\). Indeed the first correction
has that bound, the new error is at least twice the correction
valuation and the derivative keeps its initial valuation and
invertibility. The same difference quotient proves uniqueness
within valuation distance \(>\delta\), also pointwise. Thus
\(V(\sigma)=V_f,\ V(-\sigma)=V_g\) by (5), with each root simple.
Since every nonconstant Laurent coefficient costs at least
\(w-\delta\), the difference at the two signs gains another bit.
Inverting (2) proves the cancellation bound.

We detail the Hecke estimate. Write \(Z=K+t\). On sequences
tending to zero in the \(64F_0\) coordinates of BC1, where
\(F_0=\Delta(q^2)/\Delta(q)\), use \(C(Z)\) of BC1 (2) and
the odd matrices \(D_h(Z)\) of [KR1 (3)–(5)](KRW_TWO.md#odd-hecke-matrices).
The latter commute with \(C\). In fact
\[
             v(D_h(Z)-D_h(Z'))\ge v(Z-Z')+4                  \tag{7}
\]
for integral parameters, including Gauss variables. To see the
extra precision, fix the positive column \(j\) and row \(j+b\).
Interpolate only in \(Z-j\) in KR1 (4). The coefficient of the
falling product of degree \(r\ge1\) has valuation at least
\(\max(6|b|,4r-6b)-v(r!)\). For \(b\le0\) this is at least four.
For \(b>0,\ r\le3b\) it is at least \(6b-r+1\ge4\), and otherwise
at least \(3r+1-6b\ge4\). The bounds tend to infinity with
\(r+|b|\). Divided differences of the falling products are integral.
The interpolation agrees by the one-variable identity argument
of KR1. This proves (7) and bounded analyticity. For \(v(t)\ge1\)
the row and column decay estimate for \(C\) in KR1 holds in Gauss
norm as well, by counting even numerator factors. Its Fredholm
series agrees with \(F\) after scaling by \(2^{-c}\) by G2.1,
since the principal minors agree. We use this sequence space for
norm estimates only. It embeds injectively by rescaling coefficients
into the small-radius space in G2.1 (20), intertwining \(U_2\) by
the finite row formulas.

Put \(t(X)=2^P(X^{-1}-X)V(X)\). On the unit circle away from
\(X=\pm1\), the partial derivative \(F_t(t(X),X)\) is nonzero
by (3) and the invertibility of \(G_V\). For the operator
\(M=1-X2^{-c}C(K+t(X))\) this gives a one-dimensional kernel.
Here are details of the analytic assertions used in comparing
these lines. Cut after a fixed large row so the bottom right block
of \(M\) differs from the identity by norm less than one, uniformly
also in a neighborhood in \(t\). Elimination gives a finite Schur
complement. The determinant is its determinant times the invertible
tail determinant by finite truncation and norm convergence. The
Fredholm adjugate \(\mathcal A\), equal to \(F M^{-1}\) off the
zero locus before substitution, is analytic by the block inverse
formula using the ordinary adjugate of the Schur complement. It is
also the operator norm limit of the finite adjugates extended on
the complement by the corresponding determinant times identity.
Indeed the truncated matrices padded by the identity converge in
norm and the tail inverses converge by the geometric series.
A nonzero \(F_t\) forces corank one and nonzero rank-one adjugate.

For each odd \(h\) the action of \(D_h\) on this kernel has scalar
\(b_h(X)\) analytic on the entire unit circle. Explicitly take
\[
 b_h(X)=\frac{\operatorname{tr}(D_h\mathcal A M_t)}
                        {F_t(t(X),X)},\qquad M_t=-X2^{-c} C'(K+t(X)).
\]
Here \(M_t\) is the partial derivative before substitution.
Differentiating determinants gives \(\operatorname{tr}(\mathcal A M_t)=F_t\)
by finite approximation. Traces converge since the derivative
is a norm limit of finite square truncations, and a trace is
bounded by the matrix norm. At a sign \(\rho\) the denominator
has exact order \(a_\rho-1\) by (3). The kernel there contains
the \(a_\rho\) classical vectors, which have finite support.
Thus the finite Schur complement has corank at least \(a_\rho\)
and every adjugate entry vanishes to order at least \(a_\rho-1\)
by multilinearity. The block formula gives the same divisibility
for \(\mathcal A\). Dividing removes both singularities, leaving
only units in the denominator by (3).

To identify the two values, near each sign the simple root in
(5) selects exactly one Coleman germ in BP2.3. Indeed the factor
after division by \(1-\rho X\) has a simple zero in \(V\) and
all other divided factors are nonzero there. On a sufficiently
small punctured neighborhood its \(U_2\)-root is simple at fixed
weight too, since its first derivative distinguishes it from the
other germs. The sequence-space kernel embeds into that same
one-dimensional eigenspace by G2.1. The odd Fourier formula
therefore gives the Hecke scalar of the germ. Continuity gives
\(b_h(\sigma)=a_h(f),\ b_h(-\sigma)=a_h(g)\).

It remains to bound the nonconstant Laurent coefficients of
\(b_h\). Use the unit Gauss valuation of \(X\) on the branch.
Then \(v(t(X))=P\) and the residue of \(2^{-P}t(X)\) is
\((\bar X^{-1}-\bar X)\overline{V_f}\), transcendental. The
[integral splitting of KR1](KRW_TWO.md#integral-splitting-after-moving-the-weight)
applies over this Gauss field. Indeed the proof needs only the
Gauss distances to integers, the bounds BC1 (12) in integral
degrees and geometric series. The block means are integers, since
at integral depth the entry bounds and the exact determinant
valuation over the original discretely valued Gauss field force
integrality. After an integral similarity congruent to identity
modulo two, the blocks are \(2^\mu\) times integrally invertible
matrices. There is one central block of mean \(c\), on \(A\).
All blocks of \(M\) outside it are invertible with integral
inverse. Their total determinant has valuation
\(H-\sum(\tau_i-P)_+=h_0\), by BP2.1. Therefore
\[
                 v_G(\mathcal A)\ge h_0 .
\]
Indeed the central block is integral, and its ordinary adjugate
is multiplied by the exterior determinant. This computation
respects similarity, as follows also by first taking the inverse
with an independent spectral variable and then specializing.
For the determinant under bounded similarity one can approximate
the block diagonal by its finite block sums, use
\(\det(1-AB)=\det(1-BA)\) for finite-rank products and take limits.

At the same Gauss point the **partial** derivative \(F_X\) has
valuation \(h_0+\delta\). In fact \(F_X=-F_t t'(X)\) along the
branch, (3) gives \(v_G(F_t)=h_0-P+\delta\), and
\(v_G(t')=P\) since \(V\) reduces to a nonzero constant and
\(1+X^{-2}\) has Gauss valuation zero. Thus
\(\operatorname{tr}\mathcal A=-X F_X\) there, by the rank-one
adjugate identity and \(M\mathcal A=0\). The projector
\(Q(X)=\mathcal A/\operatorname{tr}\mathcal A\) has valuation
\(q\ge-\delta\), and \(Q^2=Q\).

Take a second independent unit Gauss variable \(Y\). Then
\(v_G(Q(X)Q(Y))\le q\), since setting \(Y=X\) gives \(Q(X)\).
Precisely, clear the two scalar trace denominators first. Their
product retains its Gauss valuation on the diagonal, and specializing
an analytic numerator can only raise its valuation. Commutation
gives
\[
 (b_h(X)-b_h(Y))Q(X)Q(Y)
    =Q(X)(D_h(K+t(X))-D_h(K+t(Y)))Q(Y).
\]
By (7) the right side costs at least \(2q+P+4\). Consequently
**every nonconstant Laurent coefficient** of \(b_h\) has valuation
at least \(P+4-\delta\), by independence of \(X,Y\). Evaluating
at opposite signs gains one more bit. This proves (6).
Finally cancellation in (1) forces the same valuation and
\(v(V_g-V_f)\ge L-C\), giving the asserted uniqueness criterion.
\(\square\)

For \(l=1\) we have \(\delta=0\), proving CG2 in this case.
The odd congruence in (1) also implies the full Fourier congruence
here. Indeed \(v(a_2(f)-a_2(g))=c+1\ge P+3\). To check the bound,
\(r_i\le K/3\) in BP2 (1) and the valuation sum over \(3r_i\)
consecutive integers costs at most \(v((3r_i-1)!)+R\).
Thus \(P\le\max E_i\le4K/3-2+R\le c-2\) for \(K\ge5\).
For \(K=3,4\) there is no admissible line. Use the \(U_2\)
recurrence at even indices.

## Resolving double valuations

For the rest of the double case let \(I=[a,a+1]\),
\(T=2a+1,\ p=v(K-T),\ E=1+\sum_{j=a-1+e}^{a+1+e}v(j)\).
Here \(p\) denotes a depth. By BC1 (14a), \(R\ge p\ge E\ge2\).
Use \(B_I\) from BC1 after eliminating earlier indices and put
\[
          H_I=B_I/D_a,\quad \eta=p-E,\qquad W=2^\eta H_I(K).
\]
Here \(D_a\) is the triangular pivot, distinct from the odd
Hecke notation with a subscript \(h\).

**Lemma CG2.2 (Two digits on the left block).**
Modulo four as a restricted series in \(V\), for each sign,
\[
 G(\sigma,V)\equiv U(V)\det(1-uVW)\pmod4,                     \tag{8}
\]
where \(u\) is an odd scalar and \(U\) is integral with monomial
reduction nonzero at units. For \(p=E\) the matrix reduces to
\(\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\).
For \(p>E\) it reduces to reversal \(J_2\), and \(\det W\equiv-1\bmod4\).

**Proof.** In fact the block computation in (8) works for any \(I\)
using its first-pivot excess \(\eta\). Take \(s=R+2,\ X_0=2^{P-s}\)
and \(t=2^s(1-X_0^2)V\). By (4), \(G(X_0,V)\equiv G(\sigma,V)\bmod4\).
The block \(I\) has mean \(\mu=c+s-P\). The matrix \(2^\eta H_I\)
is analytic on \(v(Z-K)>R\). Its possible integral poles are
between \(2a\) and \(2\max I<K\) by [QF3, block facts](BUZZARD_FIELDS.md#block-facts-used-from-bc1).
Its Gauss valuation is nonnegative at every depth just above \(R\)
by BC1 (12), since the excess is constant until the merger.
Thus its value at \(K+t\) agrees with \(W\) modulo four by the
Taylor bound at depth \(R\) obtained by a limit from above.
The pivot \(D_a(K+t)\) has just the simple zero at \(t=0\) on this
open disc. After removing \(t\), all the other factors agree with
their constant terms up to relative precision \(s-R=2\) by
BP2.1. Consequently \(2^{-\mu}B_I(K+t)\equiv uVW\bmod4\)
with \(u\) odd. The determinant of \(W\) is a unit by the block
determinant identity.

For clarity, work first on a finite square ending at a block end
after \(I\), over the Gauss field of \(V\). Conjugate \(C\) to
the block diagonal times the product of the upper and lower
unit block triangular factors of BC1 (12). The product is identity
modulo two and its diagonal blocks are identity modulo four,
since a return uses two off-diagonal entries. In \(1-2^{-\mu}C\)
divide rows of each earlier block of mean \(\nu\) by \(2^{\nu-\mu}\).
All entries are then integral with even off-diagonal blocks, so
the determinant modulo four is the product of diagonal determinants.
The earlier row powers sum to \(h_0+d(P-s)\) by the positive tilt
in (4). These powers cancel the normalization in (3).
All remaining diagonal factors except \(I\) are units at the
Gauss point. More explicitly, on an earlier block of size \(b\)
the determinant is the determinant of its normalized negative
operator times \(1\) modulo two, with the correction modulo four
given by adding \(2^{\mu-\nu}\mathrm{Id}_b\) to that operator
before taking the determinant. Later blocks use
\(1-2^{-\mu} B_J\) directly.

These computations imply (8) over the integral **Laurent** algebra
modulo four. To justify this passage, for earlier and later blocks
all rational entries at this Gauss point have denominators whose
normalized reductions are monomials in \(V\) in the range of
indices through \(d+n\). Indeed by BP2.1 and BC1 (4)–(5) the only
possible vanishing linear factor in that disc there is \(t\).
For blocks farther right a different denominator could occur.
They can be dropped if \(\nu-\mu\ge2\). This always holds there,
since their means exceed \(c\) and \(P-s\ge3\). On a block through
\(d+n\), all triangular integral pole offsets are at most
\(2(d+n)<2K\), and the pivot offsets obey BP2.1. Thus normalized
denominators are invertible on the unit circle in \(V\).
The earlier normalized determinants reduce to monomials by their
pivot products, and later factors reduce to one. The scalar
denominators in (3) at \(X_0\) are units. The finite-square limit
is legitimate by G2.1. This proves (8), allowing \(U\) in the
Laurent algebra, which suffices for evaluation and differentiation
at units. Equivalently modulo four its negative powers disappear
since \(\det(1-uVW)\) has constant term one and \(G(\sigma,V)\)
has no negative powers.

For the two-row assertions, \(I\) is a block at depth \(p\) by
BC1. Indeed any formation later would need its center \(T\)
congruent to \(K\) to greater depth. At depth \(E\) it forms by
reflection of the two singletons, since the three integers in
the definition of \(E\) have valuations at most \(E-1\).
The reduction asserted for \(W\) now follows from the
[QF5 reduction (14)–(16)](BUZZARD_FIELD_DENSITY.md#what-one-sees-at-the-first-residue).
For the additional digit,
\(\det H_I=D_{a+1}/D_a\) has a double pole at \(T\) with leading
coefficient \(-\gamma^2\), where \(v(\gamma)=E\) by BC1 (9)–(10).
In the quotient after removing the pole, the integral zeros in
BC1 (13) have distances to \(T\) of valuation at most \(E-1\)
by the two three-term lists there, and the other integral poles
have distance one in absolute value. Nonintegral factors present
no loss. If \(p>E\), all regular factors therefore agree with
their values at \(T\) to relative precision two. This gives
\(\det W\equiv-(2^\eta\gamma/(K-T))^2\equiv-1\bmod4\).
\(\square\)

If \(p=E\), (8) after removing the monomial modulo two gives
\(1+V+V^2\). Both geometric roots are simple, so CG2.1 gives
all three conclusions and uniqueness. Neither root can come
from a line defined over \(\mathbb Q_2\), by equivariance of
the family derivative. In particular at weight 62 the deepest
two lines in **each** sign fail complete splitting. Here
\(K=15,\ e=1,\ a=5,\ P=10,\ p=E=2\). This explains why
splitting cannot simply be presumed at the first repetition.

For \(p>E\), both signed polynomials have two unit roots reducing
to one. Put \(D(V)=\det(1-uVW)\) as in (8). Its quadratic
coefficient is \(-1\) modulo four and its linear coefficient
is even. There are two possibilities.

* If the linear coefficient vanishes modulo four, \(D'(V_f)\)
  has valuation one. As \(D(V_f)\) vanishes modulo four, (8)
  gives \(\delta=1\).
* Otherwise \(D(1)\equiv2\bmod4,\ D'(1)\equiv0\bmod4\).
  The condition \(v(D(V_f))\ge2\) forces \(v(V_f-1)=1/2\),
  by comparing the constant and quadratic terms at 1.
  Consequently \(v(D'(V_f))=3/2\), and (8) gives
  \(\delta=3/2\). In particular this case excludes splitting.

In both arguments \(U\) is a unit at the root and all coefficient
estimates modulo four survive differentiation. The same
\(\delta\) applies on both sides. By CG2.1 there are two branches,
each giving existence in (1). They stay distinct since their
starting coordinates differ by valuation \(\delta\), and each
varies by valuation at least \(w-\delta>\delta\). If \(L-C=1\)
the cancellation test alone need not separate them.

### Separating the two branches by the third Hecke operator

We prove that the two branches in the last case have \(a_3\)
differing by valuation exactly \(E+7+\delta<P+4-\delta\),
at either choice of specialization on each branch. This is
strictly below \(P+3\). Both inequalities follow from
\(K-2a\ge1+2^p\), \(P\ge2(K-2a)\) by BP2 (11), and \(p>E\).
This will exclude the other possible partner.

Choose an unramified extension and a unit \(u_0\) of residue
\(\theta\notin\mathbb F_2\). Enlarge it to contain a residue
\(z\) with \(z+z^{-1}=\theta\). Set \(Z_1=K+2^P u_0\).
On both branches solve
\[
                   (X^{-1}-X)V_i(X)=u_0
\]
with residue \(X=z^{-1}\). The \(V_i\) reduce to one and differ
from their constant starting values by valuation at least
\(w-\delta>\delta\). Work over a further coefficient extension
if necessary. Hensel applies since \(z\ne1\). The two solutions
differ by valuation \(\delta\), by evaluating the second equation at
the first solution and using its unit divided difference. The
corresponding eigenvalues of \(2^{-c}C(Z_1)\) are \(X^{-1}\).

We spell out the central matrix at this displacement, also useful
for identifying an isolated pair. Its normalized reduction on \(A\)
is
\[
                   J_{|A|}+\theta\operatorname{diag}(\overline W,0).
                                                               \tag{9}
\]
For \(l=1\) use \(W=(1)\). Indeed \(B_A\) is analytic for
\(v(Z-K)>R\) by the integral pole lists and BC1 (9), with constant
term signed \(2^c J\). At depth \(P-\epsilon>R\) just before
the merger, BC1 (12) gives
\(v_G(2^{-c}B_A)\ge-\epsilon\), strictly outside the leading
\(I\)-square. Only the first block has this least mean and all
off-block triangular entries have strictly positive valuation.
Thus at depth \(P\) the terms of degree \(b\ge2\) have valuation
at least \((b-1)\epsilon\). Only the leading square can retain
a linear term, and its residue is \(\theta\overline W\) by
the pivot argument of (8) with normalization at depth \(P\).
The integral similarity of KR1 retains this reduction. This is
the two-corner computation of [QF3 (8)–(10)](BUZZARD_FIELDS.md#which-entries-survive-the-merger)
with a free residue. For the general signed residual formula see
also [LF1](L_INVARIANT_FIELDS.md#the-signed-polynomial-at-a-merger).

Reverse the last two coordinates in (9). On the outer four it
is \(\left(\begin{smallmatrix}\theta J_2&1\\1&0\end{smallmatrix}\right)\)
in two-by-two blocks. The middle has only eigenvalue one.
The generalized \(z\)-space has dimension two, and projects
isomorphically to the first two coordinates. Indeed over the
ring \(B=\overline{\mathbb F}_2[J_2]\), with
\((J_2-1)^2=0\), the two roots of
\(x^2-\theta J_2 x+1\) lift from \(z,z^{-1}\) uniquely by the
unit derivative. The first pair of coordinates is the regular
module of \(B\), since \(J_2\) is cyclic. For the lift \(Z_*\)
of \(z\) the graph is \((v,Z_*^{-1}v)\). Its first-coordinate
action \(Z_*\) is a scalar plus a **nonzero** multiple of
\(J_2-1\), by the equation and \(\theta\ne0\).

Lift the coprime residual factors for \(z\) and the remaining
roots of the central block by Hensel and use their Bézout
projector. This gives an integral rank-two summand \(N_1\) in
the original sequence space, projecting isomorphically onto \(I\)
modulo two. It contains both lifted solutions just found.
Write \(M_1\) for the normalized even operator on it in these
coordinates. Its reduction has equal diagonal entries and equal
nonzero off-diagonal entries.

Compare with \(Z_0=K+2^E u_0\). Up to a scalar unit, the
normalized block on \(I\) has reduction
\(J_2+\theta\operatorname{diag}(1,0)\). Indeed the offset from
\(T\) divided by \(2^E\) reduces to \(\theta\), as \(p>E\).
In \(H_I\) subtract the simple polar term \(\gamma J_2/(Z-T)\).
Just before depth \(E\), the leading entry is one and all others
have positive valuation by BC1 (12) on the two singletons.
The subtracted term has positive valuation there and the remainder
is regular on this disc (other possible poles have offsets
\(\pm1\)). At \(Z_0\) restore the polar term, of reduction
\(\theta^{-1}J_2\). The normalized first pivot is a unit since
the two pivots have equal valuation at the merger. Scale the
normalized block by \(u_0\) divided by that unit, which gives
the claimed reduction without changing its commutant. Denote the
resulting operator by \(M_0\), and the KR1 summand by \(N_0\).
Projection along the other blocks at \(Z_0\) restricts to an
integral isomorphism \(B_0:N_1\longrightarrow N_0\) reducing to
identity in the chosen first coordinates, by KR1.

Use \(S_3(Z)=(D_3(Z)-(1+3^{4Z+2e-1})1)/2^7\). By
[KR2 (8)–(10)](KRW_TWO.md#the-two-normalized-odd-operators)
this is integral, and the divided difference reduces to the
diagonal of index parity. Write its restriction on \(N_i\) as
\(s_i1+b_iM_i\), with integral coefficients. Indeed each
\(M_i\) has a cyclic vector modulo two, hence an integral cyclic
basis, and the restriction commutes with it. Project the operator
difference from \(N_1\) onto \(N_0\) and multiply by \(B_0^{-1}\)
on the right. This gives
\[
 (s_1-s_0)1+b_1B_0M_1B_0^{-1}-b_0M_0
      \equiv 2^E u_0\operatorname{diag}(a,a+1)\pmod{2^{E+1}}.  \tag{10}
\]
In this calculation only the first two coordinates matter after
division by \(2^E\), since the projection reduces to coordinate
projection. The three matrices on the left are linearly independent
modulo two, by the off-diagonal entries and diagonal differences.
All three coefficients are therefore divisible by \(2^E\).
After division the unequal diagonal entries on the right force
\(b_0/2^E\) to be a unit, and the off-diagonal entries force
\(b_1/2^E\) to be a unit too. The two \(M_1\)-eigenvalues differ
by valuation \(\delta\), so the two \(D_3(Z_1)\)-eigenvalues differ by
valuation \(E+7+\delta\). The nonconstant coefficient estimate in CG2.1
transports each value to either sign to precision \(P+4-\delta\).
This proves the separation and finishes CG2. \(\square\)

## Weight ranges and complete splitting

**Corollary CG2.3 (A range and two infinite sequences).**
Conjecture 1 at two holds for every \(2<k<794\). It also holds
for every \(k=4\cdot2^R+2e,\ e=0,1,\ R\ge2\), and in those two
sequences two splits completely in **every** newform coefficient
field. The latter family has unbounded admissible depths.

**Proof.** Odd weights have no forms. For \(l\ge3\), put
\(b=l-1,\ T=2a+b,\ p=v(K-T)\). By BC1 (14a),
\[
 p\ge E_a(T)\ge2b+v(b),\qquad
 r=K-2a\ge b+2^p,\qquad k\ge12r+8-6e .
\]
The last inequality uses \(3a+e>K\). For \(k<794\) this leaves
only \(b=2,\ p=E_a(T)=5\). The three-row block formed at depth
five has one singleton on each side and a singleton in the
middle just before formation. Indeed it forms by reflection at
\(T\), at the instant the excess first vanishes there, and an
earlier two-row block would have odd center with \(K\) even.
The [QF5 recursion (16)](BUZZARD_FIELD_DENSITY.md#what-one-sees-at-the-first-residue)
gives \(W\bmod2=J_3+\operatorname{diag}(1,0,0)\).
By the general block computation in (8) the unit factor is
\((1+V)(1+V+V^2)\) modulo two. All three roots are simple, so
CG2.1 applies. Together with CG2 this proves the range.

Now let \(K=2^R\). Each \(r_i=K-2(d+i)>0\) in BP2 (1)
is even. Its interval of \(3r_i\) consecutive integers contains
\(K/2\), of valuation \(R-1\). Counting multiples as in BC1 (16)
gives
\[
 E_i\ge2r_i+v(r_i)+R-1-\lfloor\log_2(3r_i)\rfloor>R .
\]
Indeed each level through \(\lfloor\log_2(3r_i)\rfloor\) pays
the factorial bound and the higher levels through \(R-1\)
each pay at least one. The strict inequality follows already
from \(\lfloor\log_2(3r)\rfloor\le r\) for \(r\ge2\).
Thus all paired depths exceed \(R\).

If any depth repeats, take its left block with span \(b\ge1\)
and \(T,p\) as above. Then \(p\ge2b\), so \(T\) and \(b\) are
even and \(b\ge2\). Since \(0<T<K\) we have \(p=v(T)<R\).
The \(3b\) consecutive integers for \(E_a(T)\) now contain
\(T/2\). The identical count gives \(E_a(T)>p\), impossible.
All paired depths are distinct. Within either sign there is
at most one remaining line, and its valuation is at least
\(-R-2\). Hence local Galois fixes every eigenline by equivariance
of the signed derivatives. This also follows by conjugating the
operator on the new space in BP2 (10), defined over \(\mathbb Q_2\):
its linear coefficient is the restriction of the derivative
followed by projection onto the isolated \(U_2^2=2^{k-2}\)
space, as seen by differentiating each family vector. The
projection is rational over \(\mathbb Q_2\) by the separated
Fredholm factor, or by the resolvent residue. Thus every normalized
form has all coefficients in \(\mathbb Q_2\) locally. Every
embedding of its number field into \(\overline{\mathbb Q}_2\)
also gives a newform in the same list, so every completion at
two is trivial. Finally \(r_1=K/3+O(1)\), and BP2 (11) gives
\(P\ge2r_1\) at the deepest pair. \(\square\)

## Weight 50 and exact controls

Here \(K=12,\ e=1,\ c=24,\ d=3,\ n=5,\ R=3\). Directly in
BP2 (1), \(r_1=4,\ r_2=2\), with intervals \(1,\ldots,12\)
and \(4,\ldots,9\), giving \(P=10,7\). The signed valuations
are \((-12,-9,-3)\) and \((-12,-9)\) in \(U_2\) signs \(+,-\)
respectively. The last valuation comes from the check below.
The only admissible valuation is \(-12\) since \(C=10\).
By (6) the odd systems agree even modulo \(2^{15}\), in
particular modulo \(8192\).

Run the [checker](check_conti_graf_two.py) with CPython 3.12.3
and python-flint 0.9.0 from the repository root.

~~~sh
.venv/bin/python -B research/arithmetic/check_conti_graf_two.py
~~~

First it replays the two \(T_3\) rows of KR2 (8) by
[the finite-difference calculation](check_krw_two.py), 23
differences for each \(e\). This is the finite input used for
(10). The weight-50 checks are as follows.

For a direct splitting certificate, on \(B^{12}AF_0^j,\ 1\le j<12\),
form \(U_2\) by [G2.1](check_ghost_two.py) with the diagonal
rescaling from \(4F_0\) to \(F_0\), and \(T_3\) by the triangular
Fourier calculation in KR1. Compute exact bases \(V\) of the
two kernels of \(U_2-\sigma2^{24}\) over the rationals. These
are exactly the new spaces by [BC4](BUZZARD_SLOPES.md#the-full-level-two-spectrum).
Solve and check \(T_3 V=V A_\sigma\). For \(f_\sigma=\det(x-A_\sigma)\)
the certificate is

| \(\sigma\) | \(x\) modulo \(2^{25}\) | \(v(f_\sigma(x))\) | \(v(f_\sigma'(x))\) |
|---|---:|---:|---:|
| + | 20853060 | 42 | 16 |
| + | 18637636 | 41 | 16 |
| + | 30794436 | 40 | 14 |
| − | 11415876 | 32 | 7 |
| − | 21291716 | 33 | 7 |

In each row the first valuation exceeds twice the second and
their difference is at least 25. Hensel gives five distinct
roots, exhausting the dimensions. A repeated centre is tested
and rejected. Since each eigenspace is one-dimensional over
\(\mathbb Q_2\), every commuting Hecke operator acts on it over
that field. This accounts for every embedding as in CG2.3.

At \(P=10\) the left index is \(a=4\). To label the pair,
take the displaced \(Z_1\) and a solution at residue \(z^{-1}\)
as for (9), now with one simple corner. Its normalized even
eigenvector reduces into coordinates \(4,8\) by (9), since
the middle has only eigenvalue one. By KR2 (9)–(10) the scalar
of \(S_3(Z_1)\) is even there, since \(j(12-j)\) is even on
both positions. This gives \(a_3\equiv1+3^{49}\bmod256\) at
both signs by (7) and the nonconstant coefficient estimate in
CG2.1 (the scalar shift also agrees modulo 256 by \(v(3^4-1)=4\)).
Among the table rows of this parity the only opposite pair
agreeing modulo \(8192\) consists of the first and fourth.
Both have \(a_3\equiv4420\bmod8192\), with difference of
valuation exactly 20.

The exact congruence depth of the **entire Fourier series** is
20. The following finite check also verifies the congruence
without using the analytic Hecke estimate once the lines have
been labelled. For a root \(\alpha\) of \(f_\sigma\), form the
first column of
\[
 V \frac{f_\sigma(A_\sigma)-f_\sigma(\alpha)1}
              {A_\sigma-\alpha1}.
\]
The fraction denotes the polynomial divided difference in two
variables, evaluated without matrix inversion. The column is
annihilated by \(T_3-\alpha\) by Cayley–Hamilton. The checker
clears a common denominator of all its coefficient matrices.
For each of the two indicated roots, a refined integer centre
\(x\) in the same Hensel ball is supplied in the code. Put \(r\)
equal to the valuation of the first cleared entry at \(x\).
The code checks finiteness of \(r\), that all entries have
valuation at least \(r\), and the strict Hensel test with
\(v(f_\sigma(x))-v(f_\sigma'(x))\ge r+24\). Integral polynomial
evaluation preserves this last precision. Dividing by the
first entry therefore gives the normalized vector modulo
\(2^{24}\), since the first basis element starts with \(q\)
and the others start later.

In the basis \(B^{12}AF_0^j\) the resulting coordinates are
\[
 (1,144,z,5566464,12582912,0,0,0,0,0,0),\qquad
 z_+=4083200,\quad z_-=11423232 \pmod{2^{24}} .
\]
All basis series are integral. The only visible difference is
\(7\cdot2^{20}\) in the third position, which contributes at
\(q^3\). This proves congruence at every index and failure one
bit higher.

Finally the [signed trace procedure of BP2](L_INVARIANTS_TWO.md#finite-controls-and-review)
uses [the same determinant routine](check_l_invariants_two.py)
with square size 26, order three and 682 bits. After spectral
scaling the arithmetic precision is 35 and the omitted-minor
lower bound through order three is 2. Here \(H=-47\).
Write \(c_j=[t^j y^{a_\sigma-j}]F(t,\sigma(1-y))\). BP2.2 (8)
gives \(c_j=2^{a_{-\sigma}+j}Q_0(\sigma)e_j^\sigma\).
Thus
\[
 \sum_{j=0}^{a_\sigma}(-1)^j
 2^{-H-a_{-\sigma}+11j}c_j x^{a_\sigma-j}
 =2^{-H}Q_0(\sigma)\prod_{a_2(f)=\sigma2^c}(x-4096\mathcal L_f).
\]
The common scalar is a unit. The checker verifies the precision
bounds for every coefficient, reads the signed polygons and
lifts the simple unit root modulo \(2^{16}\). It finds
\(4096\mathcal L_+\equiv44401,\ 4096\mathcal L_-\equiv38287\).
Their sum has valuation eight, so
\(v(\mathcal L_++\mathcal L_-)=-4\).

## A double valuation with rational local lines but no complete splitting

At weight 398, \(K=99,\ e=1,\ d=32,\ n=34\), the first depths
are \(69,69,63\). Here \(a=33,\ T=67,\ p=5,\ E=2\).
The same checker tests the two branches by the actual \(T_3\)
operators. This uses no numerical eigenvalue approximation as
a proof of separation.

Form the two monic degree-17 polynomials \(f,g\) as at weight
50. Both are irreducible modulo 421. The code checks that this
integer is prime, that the seventeenth Frobenius power fixes
\(x\) modulo each polynomial and that the first power minus
\(x\) is coprime to it. Hence all irreducible factors have
degree 17. Over \(\mathbb Q_2\) each has exactly eleven rational
roots. Indeed every rational root is integral. At each binary
digit discard nonroots modulo two, count a simple root once by
Hensel, and at a multiple root \(b\) recurse on the polynomial
at \(b+2x\) after removing its common power of two. Both trees
finish before depth 32. Each global sign orbit therefore has
degree 17 with eleven degree-one completions. A simple \(T_3\)
root defines the full line over its root field as at weight 50,
so neither orbit satisfies complete splitting.

To count **all** deep differences across the signs put
\[
             D(y)=\operatorname{Res}_x(f(x),g(x+2^{72}y)).
\]
Its roots are the 289 scaled differences including multiplicity.
In the falling-product basis the coefficient of order \(j\) is
\(\Delta^jD(0)/j!\) and has valuation at least \(72j\). This
follows by expanding the integral polynomial before scaling in
monomials, then using the integral triangular change to falling
products. Thus 45 evaluations suffice. The first three valuations
are \(3177,3163,3163\), all later ones strictly greater. Since
the basis change is unit triangular, the greatest minimizing
index in monomials is also two. Exactly two cross differences
have valuation at least 72.

The checker lifts four given seeds by a Newton step and certifies
the resulting balls to at least 90 bits using the strict Hensel
test on the original polynomials. On these two lines per sign the
matrix of valuations of differences is
\[
                         \begin{pmatrix}79&10\\10&79\end{pmatrix}.
\]
Thus the two matches exhaust all differences of valuation at
least 72. By CG2 the two deepest pairs must be precisely these
matches. In particular these four local lines are rational and
the separation \(10=E+8\) in (10) is visible on the classical
space. This test checks a repeated valuation and the distinction
between a rational completion and complete splitting.

## Remaining scope

The unresolved case at two requires a group of at least three
lines with a multiple residual root. The first unresolved
block shape allowed by the size bound has \(b=2,\ p>5\) and
can reduce to \(J_3\). This does not certify complete splitting.
For larger blocks (4) still compares the entire signed polynomials,
and (8) supplies two digits, but the valuation loss in the
individual lifting and projection estimates depends on \(\delta\).
A uniform argument needs either further separation inside the
residual factors or a way to control the odd operators on
several lines at once. No global irreducibility of a sign
polynomial is assumed. The local checks and proofs are internal.
Independent replay, mathematical review of the analytic comparison
and its dependencies, formal verification and priority are open.
