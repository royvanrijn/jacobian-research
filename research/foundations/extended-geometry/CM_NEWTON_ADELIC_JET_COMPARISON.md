# Ordinary reduction from analytic size on a curve

Use the [split Hodge hypotheses](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
in dimension three, including the field and level enlargements there.
There are two different determinant problems. Keeping all jet orders as
one index gives no negative local contribution at almost every prime.
Allowing polynomial multipliers and taking a growing exterior power
instead gives a test [obstructed in all genera](CM_NEWTON_CUSP_OMISSION.md).

## An independent size criterion

Complete the smooth pointed curve to a smooth projective curve \(C/K\),
write \(x\) for the point and \(t\) for its rational parameter, and put
\(h=\deg(t:C\to\mathbf P^1)\). Take \(h\) rational functions \(g_a\)
independent over \(K(t)\), regular at \(x\). Multiplying a field basis by
a common power of \(t\) suffices. Use regular local algebraic frames
with \(Y_i=(u_i,w_i)^t\), \(Y_i(0)=(1,0)^t\). Put \(D=[K:\mathbf Q]\),
\(d_v=[K_v:\mathbf Q_v]\), using the rational place below \(v\) on
the right. Absolute values extend the standard rational ones.

Let \(B\) contain infinity and all exceptional finite places, including
bad models, ramification, nonprimitive data and bad expansions of the
\(g_a\). At each \(v\in B\) and for each \(i\), choose a convergent
substitution \(t=\phi(z)\), \(\phi(0)=0,\ |\phi'(0)|_v=r_{iv}>0\).
In the basic version require analytic continuation of the following
germs to a neighborhood of the closed unit disk (power series of
radius greater than one at finite places)
\[
 \phi,\qquad
 b(z)(g_a u_i)(\phi(z)),\qquad b(z)(g_a w_i)(\phi(z))\quad(1\le a\le h).
\]
Here \(b\) is any analytic germ with \(b(0)=1\), common to these columns.
Write \(M_{iv}\) for the supremum norm of \(\phi\) on the disk
(Gauss norm at finite places). Choices exist on small disks by
algebraic implicit functions and the horizontal recursion. Indeed
after shrinking and scaling the system its matrix coefficients are
integral at a finite place and \(n!\) clears the degree \(n\) solution
coefficient, giving a positive radius.

There is a stronger archimedean option. If \(\phi\) is injective
meromorphic on a neighborhood of the closed disk, with all the
weighted germs involving \(g_a\) still holomorphic there, **use
\(M_{iv}=r_{iv}\)** even when \(\phi\) has a pole. Limits from
smaller disks are allowed. For example \(\phi(z)=cz/(1-az)^2\)
with \(c\ne0\) and \(|a|<1\) is injective there, since equality at
distinct arguments would require \(a^2zw=1\). The crude cost uses
\(|c|/(1-|a|)^2\), whereas the sharper one uses \(|c|\). This
is a comparison of the parameter costs, conditional on continuation
of the weighted germs. Define
\[
 A_i=1-D+\sum_{v\in B}d_v\left(\log r_{iv}
                 -\frac{\log M_{iv}}{2h}\right),\qquad A=\sum_i A_i .
\]
Use one representative per complex pair. The sums are **unnormalized**.
These data involve just the fixed germs at finitely many places.

**Theorem (analytic size and the failed prime weight).**
Write \(E(X)=\Theta_S(X)-\Theta_{\rm ord}(X)\). Then
\[
 A_i\le1,\qquad
 \limsup_{X\to\infty}\frac{2}{X^2}\int_0^X E(s)\,ds\le 3-A,\qquad
 \limsup_{X\to\infty}\frac{E(X)}X\le\min(1,2(3-A)/(4-A)).
\]
In particular \(A>2\) gives positive lower natural density.
If choices give \(A\) arbitrarily close to three, density-one
ordinarity follows. The choices can vary with the desired accuracy,
with the arithmetic point and counting field fixed. The resulting
lower limit for the denominator constant is at least
\(11/6-\min(1,2(3-A)/(4-A))/3\).

**Nonvanishing.** Fix \(i\) and take all \(R=2hn\) columns
\[
                 t^j g_a u_i,\quad t^j g_a w_i,\qquad 0\le j<n.
\]
Write \(T=(t)_\infty\), choose a fixed effective divisor \(G\) away
from \(x\) covering the poles of the \(g_a\), and put \(P=(n-1)T+G\).
A nontrivial combination is \(sY_i\) for a nonzero row \(s\) with
poles bounded by \(P\). It cannot vanish identically. Otherwise
\(w_i/u_i\) is the expansion of a rational function regular at \(x\),
integral in every degree outside finitely many places by spreading out
the pointed étale chart. This contradicts the
[projective first denominator](CM_NEWTON_SPLIT_PROJECTIVE_P_CURVATURE.md)
at any sufficiently large good split place, even a nonordinary one.

Write \(Y_i'=-L Y_i\) with \(L\) algebraic on the curve, and
\(s^*=s'-sL\). The poles of \(s^*\) are bounded by \(P+G'\)
for fixed effective \(G'\), by differentiating in local parameters and
dividing by \(dt\). If the two-row determinant is nonzero it has pole
degree at most \(2\deg P+\deg G'\). An order \(k\) zero of \(sY_i\)
forces order at least \(k-1\) in that determinant, by multiplying by
a local horizontal matrix with first column \(Y_i\) and unit determinant
at zero. If the determinant vanishes identically, divide \(s\) by its
common order \(j_0\) at zero, i.e. by \(t^{j_0}\). The primitive row
has covariant derivative a regular scalar multiple of itself, since
one entry is a unit. Its pairing with \(Y_i\) solves a regular scalar
equation and is nonzero at zero by uniqueness. Thus \(k=j_0\le\deg P\).
In either case \(k<R+C_0\) for a fixed nonnegative integer \(C_0\).
The coefficient matrix in rows \(0,\ldots,R+C_0-1\) has rank \(R\).
Choose **one** nonzero maximal minor \(\Delta\) over \(K\).

**Cost at the selected places.** Substitution and multiplication by
\(b\) act on these rows by a triangular matrix of determinant
\(\phi'(0)^{(R+C_0)(R+C_0-1)/2}\). All entries have size
\(\exp(O(R))\) by Cauchy estimates on a fixed small disk, also for
a germ \(b\) of small radius. By complementary minors of the inverse,
every order \(R\) minor of the inverse has size at most
\(r_{iv}^{-R^2/2}\exp(O(R))\), since the complements have size \(C_0\).
The transformed columns have coefficients bounded by a fixed constant
times \(M_{iv}^j\). Expanding determinants and using Cauchy–Binet gives
\[
 \log|\Delta|_v\le-\tfrac12 R^2\log r_{iv}
             +h n(n-1)\log M_{iv}+O_v(R\log R).
\]
This handles the missing rows and both signs of \(\log M_{iv}\).

**Removing the size penalty for univalent maps.** Fix an
archimedean place with the stronger hypotheses. Put
\(c=\phi'(0),\ \psi=c/\phi,\ B(z)=z\psi(z)\), so \(B\) is
holomorphic with \(B(0)=1\) and \(\psi=z^{-1}+O(1)\). Multiply
by \(bB^{n-1}\) after substitution. The triangular determinant
is unchanged and its entries are still at most \(\exp(O(R))\)
by restriction to a small circle. Each group of \(n\) transformed
columns now has the form
\[
       c^j z^{n-1}\psi^{n-1-j} f(z),\qquad 0\le j<n,
\]
where \(f\) is a fixed holomorphic weighted germ. Extract the
constants \(c^j\). In each block of powers of
\(\psi\), change the monomials to the monic Faber polynomials
defined by the generating series
\[
      -\frac{s\psi'(s)}{\psi(s)-w}=\sum_{j\ge0}P_j(w)s^j .
\]
They are monic of degree \(j\) by expanding about the pole at zero.
This column operation has determinant one up to ordering. For
\(w=\psi(z), |z|=1\), subtract \(1/(1-s/z)\) from the generating
function. The pole at \(z\) cancels, and injectivity and the
nonzero derivative exclude every other singularity on some common
closed disk of radius \(1+\epsilon\). The remainder is uniformly
bounded on that outer circle by compactness. Cauchy's estimate gives
\(P_j(\psi(z))=z^{-j}+O((1+\epsilon)^{-j})\) uniformly on the unit
circle. Since \(j<n\), the functions \(z^{n-1}P_j(\psi(z))f(z)\)
are holomorphic across zero. Their coefficients are uniformly
bounded. The only quadratic column cost left is therefore
\(h n(n-1)\log |c|\), as asserted. This calculation is local,
so no arithmetic integrality is needed of the Faber polynomials.

**Other finite places.** At every good unramified prime the horizontal
matrix through degree \(R+C_0\) has denominator exponent at most
\(\lfloor\log_p(R+C_0)\rfloor\). For this bound use the whole
degree-one de Rham crystal, even when Frobenius permutes labels.
Iterate Frobenius that many times. Its inverse at zero costs at most
one \(p\) per step by Verschiebung, and the remaining horizontal
series at \(t^{p^k}\) needs only degrees below \(p\). This is the
[iterated Frobenius argument](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
before projection. At \(p>\sqrt{R+C_0}\) on \(S\) each row of index
\(j\) costs at most one \(p\) on the allowed range
\(j\ge p\) with label \(i\) ordinary, and costs nothing otherwise.
Indeed all multipliers have integral expansions. The small primes
therefore cost \(O_K(R^{3/2})\) in the weighted log sum, by the prime
counting bound. For all other large primes use the upper bound
one per row \(j\ge p\) at **every** place above \(p\). This baseline
costs
\[
 D\sum_{p<R+C_0}(R+C_0-p)\log p=DR^2/2+o(R^2).
\]
In particular higher residue degrees cannot simply be discarded.
Subtract at least \(\int_0^R E_i(s)\,ds-O_K(R^{3/2})\), where \(E_i\)
counts failures of label \(i\) on \(S\) with weight \(\log p\).
Summing \(\log|\Delta|_v\) with weights \(d_v\) gives zero. Dividing
by \(R^2/2\) proves
\[
      2R^{-2}\int_0^R E_i(s)\,ds\le 1-A_i+o(1).
\]
The bounded spacing of \(R\) extends this to all real endpoints.
Sum over the labels, since at most one fails. Now
\(XE(X)\le\int_0^{2X}E(s)\,ds\). Partial summation converts the weight
bound to the stated natural density bound, and the denominator identity
gives the last assertion. In fact for a deficit \(b=\limsup E(X)/X\)
one has \(b\le 2(3-A)/(1+3-A)\) when \(3-A<1\). Along the maximizing
sequence \(\Theta_S(s)=s+o(X)\) uniformly up to any fixed multiple of
\(X\). Thus \(E(s)\ge(bX-X+s)_++o(X)\) up to \(X\) and
\(E(s)\ge bX+o(X)\) thereafter. Integrate to \((2-b)X\) to obtain
\(3-A\ge b/(2-b)\). This gives the claimed threshold.

The height inequality is one-sided. For instance shrinking any one
disk can make the left side arbitrarily poor with no change in the
prime distribution. A simultaneous rescaling of \(t\) by an element
of \(K^\times\) gives no improvement when all affected places and
the corresponding substitutions are included, by the product formula.
The [comparison with primitives](CM_NEWTON_DISK_SCORE_OBSTRUCTION.md)
forces \(A\le0\) in positive genus. [Cusp omission](CM_NEWTON_CUSP_OMISSION.md)
excludes genus zero. This test uses the individual components of the
given tensor. It avoids assuming an ordinary label in advance or a
normal Padé table. Compare [Calegari–Dimitrov–Tang](https://arxiv.org/abs/2408.15403),
Theorems 6.0.2, 7.0.1 and 8.0.1. In 7.0.1 the bound on the number of
independent rational-coefficient germs has numerator twice the circle
average of \(\log|\phi(z)-\phi(w)|\) and denominator
\(\log|\phi'(0)|-\tau(b;e)>0\) for holonomic germs. The printed
types use powers of the index and fixed lcm cutoffs. The general
matrix in 8.0.1 still uses specified cutoffs. A subsequence deficit
in a set of primes does not decrease every cutoff.

## Why direct comparison of full jets stalls

The local calculation can be checked without any asymptotic tensor
axioms. In the [horizontal vector proof](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md),
the reduction of Frobenius kills the first line and its image is the
conjugate line. The crystalline comparison uses degeneration and local
freeness in degree one for the abelian scheme
([Lam–Litt, §3.2](https://arxiv.org/abs/2501.13175)).
For \(p\le N<p^2\), the iterate with \(k=1\) bounds the denominator
by one. In the ordinary case \(p\Phi(0)^{-1}e_1\) reduces to a nonzero
first-line vector, so the first surviving coefficient after applying
\(\bar\Phi(t)\) occurs at \(p\) by Kodaira–Spencer. Otherwise
\(\Phi(0)^{-1}e_1\) is already integral, by the image criterion and
elementary divisors \(1,p\). Thus the first coefficient at cost \(r\)
in the tensor occurs at \(rp\) if \(r\le f_v\). Its residue is a sum
over \(r\)-subsets of ordinary factors, inserting their nonzero
conjugate vectors and leaving the other initial vectors unchanged.
Independence in the two-element bases prevents cancellation.

Set \(J_N=\sum_{j=0}^N e_j\otimes[t^j]W\) and
\(m_p=\min(3,\lfloor N/p\rfloor)\) for \(p>\sqrt N\).
Take the rational multiplier \(Q_N\) with these exponents,
\(3\lfloor\log_p N\rfloor\) below or at the cutoff and zero beyond
\(N\). At the finitely many exceptional characteristics increase the
exponents if needed by \(\lceil C_p(N+1)\rceil\) for fixed \(C_p\)
from a local convergence bound. This clears the full jet, including
higher-degree places by the whole-crystal bound above. Before those
increases \(\log Q_N=11N/6+O(\sqrt N)+o(N)\) by summing the three
prime ranges, with the small-prime error \(O(\sqrt N)\).
At large good degree-one places its content has valuation precisely
\[
 m_p-e_v(N)={\bf1}_{p\le N/3,\ f_v=2}.
\]
Indeed \(p^2\mid N_F(a_v)\) for two failures, impossible for \(p>64\)
by the Weil bound and absolute trace \(6\bmod\ell\) for the rational
level \(\ell>3\). Since degree one forces splitting in \(F\), the prime
ideal theorem gives \(\Theta_S(X)\sim X\), with higher degrees costing
only \(O_K(\sqrt X\log X)\) **in this count by norm**. Hence
\[
 \log N\mathfrak D_N(W)=11N/6-E(N/3)+o(N).
\]
A failure of natural density one is equivalent by partial summation to
\(E(X)\ge\eta X\) along a sequence for some \(\eta>0\). Taking
\(N=3\lceil X\rceil\) gives at least \(\eta N/3-o(N)\) extra log
content on \(S\). The scalar cost at infinity alone is \(D\log Q_N\)
in unnormalized units. The remaining archimedean log norm of the raw
jet at \(v\) lies between zero and
\(N\log^+(1/\rho_v)+O_v(\log(N+2))\) for any smaller convergence
radius \(\rho_v\), by the constant coordinate and Cauchy. No small
linear constant is implicit here.

Use the axioms of [Adelic comparison, Theorem A.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf).
One can pass to a totally imaginary field for this comparison, summing
the weights of the lifts of each original place, without recounting
degree-one primes. With \(n_v=d_v/D\), natural logarithms, coefficient
Euclidean or finite sup norm \(F_v\), the rules include
\[
 P_v(T)\le H(T)+\lambda\log F_v(T),\qquad
 0\le\sum_v n_v(\mathbf E P_v(T)-H(T)).
\]
Scalar multiplication adds \(\lambda\log|c|_v\) locally, zero
geometrically. Local maps at a single point cost at most
\(\lambda\log\|L\|_v\) and cannot increase \(H\).
Consequently clearing cancels exactly, including the exceptional
increases. Bounding \(P_v\) by the norm at a failed place saves
\(\lambda\log p\) against the ordinary budget but still leaves
\(2\lambda\log p\) above \(H\) on the raw jet.

**Proposition (fixed projection and local saturation).**
For the full jets of *any* fixed nonzero finite array of series over
\(K\), with the coefficient index at one point and arbitrary placements
of the other legs, \(H(J_N)\) stabilizes for each placement, and
\[
 \sum_v n_v\mathbf E\,(H(J_N)-P_v(J_N))_+ \le \lambda C
\]
for all large \(N\), with \(C\) fixed independently of placement.
In suitable fixed algebraic
frames of the three factors, for \(p>\sqrt N\) on \(S\), outside
\(O(1)\) rational characteristics at each \(N\), one even has
\[
             P_v(J_N)=H(J_N)+\lambda e_v(N)\log p.
\]

For the first assertion take a fixed initial segment spanning all
coefficient vectors. Projection is contractive, and the jet can be
recovered by a linear map on the order leg, so the geometric values
agree. To bound the initial segment locally from below, one needs
more than the upper norm axiom. For that segment \(T\) use the
product inequality itself. The total expected negative part is at
most the total expected positive part, bounded by
\(\lambda\sum n_v\log^+ F_v(T)\). The pointwise upper bound controls
the positive part even before taking expectations. This proves the
claim, also for moving placements. It applies to fixed derivatives,
fixed Wronskians, and finite arrays of curve directions with one
common order leg. It also applies to a fixed exterior or symmetric
construction performed on the series before extracting coefficients.
For a tensor product of full jets the bounds add, so even \(k\)
copies have possible aggregate negative part only \(O(k\lambda)\)
against a target of order \(k\lambda N\). For any fixed sequence of
local restrictions applied **off** the order leg, one can also apply
the same spanning argument to the resulting fixed series. Arbitrary
restrictions depending on \(N\) need their own estimates.

Here is the stronger assertion. Write \(U=\bigotimes U_i\) for the
horizontal fundamental matrix. Arrange that \(U_0,\ldots,U_b\)
span all eight-by-eight matrices for fixed \(b\). This is available
without monodromy assumptions. Prescribe \(U_i\) to finite order to
be
\[
 I+t^{4^{i-1}}E_{11}+t^{2\cdot4^{i-1}}E_{12}
                      +t^{3\cdot4^{i-1}}E_{21}\pmod {t^{64}}
\]
in factors \(i=1,2,3\), by left multiplication by the Taylor
polynomial of the desired matrix times the old inverse. These are
rational frame changes invertible near zero with constant matrix
\(I\). Each factor supplies a matrix basis, and base four gives
\(b=63\). The frames need only be Hodge adapted at the point.
Spanning persists modulo all sufficiently large places.

Put \(r=e_v(N)\). Apart from \(0\le N-rp<b\) with \(1\le r\le3\)
and finitely many small characteristics, the rows \(rp,\ldots,rp+b\)
of \(p^rJ_N\) reduce to \(U_0 c,\ldots,U_b c\) for a nonzero vector
\(c\). Indeed the scaled coefficients below \(rp\) vanish on
reduction, and the horizontal recursion from there through \(b<p\)
divides by \(rp+j\equiv j\) for \(1\le j\le b\). For \(r=0\) use
the initial value. Thus the scaled matrix has a unit maximal minor.
Integral contractions on the order leg take it to and from
\(\sum_{\alpha\in\{1,2\}^3}e_\alpha\otimes e_{\alpha_1}
 \otimes e_{\alpha_2}\otimes e_{\alpha_3}\).
This is a product of three wires. At finite places each wire has
exactly its geometric price, distance times \(\log 2\), by the
direct sum rule. Undoing the scaling proves equality. The same
integral equivalence passes through functorial tensor, symmetric
and exterior powers of this matrix using their integral bases.
For instance the \(j\)-th nonzero exterior matrix has unit maximal
minor after scaling by \(p^{rj}\), and is equivalent to an identity
wire of dimension \(\binom8j\) between two sites. The archimedean
scalar cost scales by \(j\) as well.

This is genuine multipartite structure even though \(W(t)\) is
simple over the series ring. Its geometry is present before any
prime information enters. The proof also covers coincident factors
with independently chosen frames. For the triple of the same
Legendre germ at \(-1\), outside bad characteristics, \(f=0\) at
\(p\equiv3\bmod4\) and \(f=3\) at \(p\equiv1\bmod4\). Indeed the
Hasse coefficient of \(x^{p-1}\) in \((x^3-x)^{(p-1)/2}\) requires
binomial index \((p-1)/4\), and is nonzero when integral. The
large-prime law there gives \(11/12\) over the rational primes, with
the same wire geometry. This stress test drops the cubic field and
level conditions. It is not a counterexample to the target.

## Which tensor mechanisms would need more input

All four OpenAI sources here use revision
`0a7d702ba75db81ba09de7600adeefcd637588c1`.
[Euclidean geometry, Theorem 1.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf)
prices a shared label of size \(q\) at Gaussian mean width times
\(\log_2 q\), with width normalized to distance on segments.
Adelic comparison uses nats, with direct sums combined by log-sum-exp
at width \(w\) geometrically and finitely, \(w+\lambda/2\) at infinity.
[Arithmetic tensor geometry, Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)
give a lower price per copy for approximating a fixed product of
shared labels by a dyadic tensor plus a \(2^q\)-divisible integral
error and a Frobenius-norm error, with denominator bits \(o(q)\)
and relative norm error tending to zero. A common prime factor in
a cleared jet gives no such approximation to a prescribed target.
Adelic comparison G.12 bounds transport energy by \(o(r/k)\) times
hyperbolic area on a finite-type curve with a bounded-rank integral
polarized variation and fixed grid. H.1 compares limiting squared
displacements for prescribed tests on two embedding packets under
H1a–c, including \(1+\log k+h_b+A=o(\delta S)\) in its notation.
Neither statement bounds the radii and multiplier costs above.

In [ERH](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf)
Definition 3.2 and (3.4) need a fixed Galois element, a split digit
prime \(q\) with a principal place, \(m=q^u\asymp X^{1/2-\delta}\)
and regular bands. On every tested dilation the weighted sum with
\(d_p=(p-1)/p^2\) and specified inverse Frobenius must exceed
\(\log q/[K:\mathbf Q]\) by \(m^{-1+\xi}\).
A deficit subsequence gives only a positive mass in some dyadic
windows. Even as a statement about sets of primes it need not give
mass throughout a growing range of dilations (take dyadic windows
separated by superexponentially increasing gaps).
Theorem 9.2 lowers the local pressure by \(nd_p\log p\) per power
in coefficient units for a tag of order \(n\), with a strict
profile margin and the specified masks. This compares optimized
sectors. Definition 5.3 tests all momentum splittings, not just a
favorable coefficient. An order cutoff alone allows the entire
order to land on one factor and all other factors to use their
constant terms. Even the elementary product
\((1+t^p/p)^k\) has only one denominator at degree \(p\) for
\(p\nmid k\). Theorems 5.5–5.6 bound the same excess by \(o(1)\)
and below by \((\Delta\log q/100)\lfloor\sqrt{\log m}\rfloor-o(\sqrt{\log m})\)
using admissible digit families. The jet lacks those tag certificates.
See also [Eto, §§4–8](https://hexagonmath.org/pdf/2612.01637v1).
A different construction splitting the order leg, discarding the
fixed segment or comparing many sectors remains possible.
