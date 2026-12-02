# Pólya frequency and two exact deconvolutions

The ordinary two-monomial Gamma laws have Pólya-frequency densities of
infinite order (PF∞), and the forward and reverse order changes are
finite exponential convolutions. Both properties, even with a strictly
increasing quotient of the two deconvolution symbols, allow physical
consecutive collisions for positive joint moment laws. One construction
preserves an actual ordinary upper law and the signed canceled quotient
of its two Euler operators at every terminal \(N\ge3\). The common
affine factors carry information beyond that quotient.

## The exact Gamma links

Take integer exponent columns \(a,b\), put \(d_i=b_i-a_i\), and use
independent Gamma inputs of positive shapes \(\beta_i\), with unit rate.
The ordinary case is \(\beta_i=1\). Write \(U,V\) for the corresponding
monomials. Under tilt by \(U^j\), the log ratio \(Y_j=\log(V/U)\) is
\(\sum_i d_i\log G_{i,j}\), with independent shapes \(ja_i+\beta_i\).
Its moment transform and the normalized moment polynomial are
\[
 M_j(s)=\mathbb E e^{sY_j}
   =\prod_i\frac{\Gamma(ja_i+\beta_i+d_i s)}{\Gamma(ja_i+\beta_i)},
 \qquad
 F_j(z)=\frac{\mathbb E(U+zV)^j}{\mathbb E U^j}
       =\sum_{k=0}^j\binom jk M_j(k)z^k.
\]
The moment strip contains \([0,j]\), since all Gamma arguments there
are positive. If \(a\ne b\), the log ratio has a density. The reciprocal
Gamma product, expanded by
[DLMF 5.8.2](https://dlmf.nist.gov/5.8.E2), is an entire product of
real affine factors in the Laguerre–Pólya class. Its real inverse
rates have square-summable magnitudes. Schoenberg's reciprocal
bilateral-Laplace characterization therefore gives PF∞. The
characterization in both directions is stated in equations (2)–(3)
of his [variation-diminishing paper](https://acta.bibl.u-szeged.hu/13626/1/math_012_pars_b_097-106.pdf)
and proved in his [Laplace transforms paper](https://link.springer.com/article/10.1007/BF02790092).
The moment-transform sign convention reflects the real transform
variable.

Put \(n=N-1\), \(\lambda_i=na_i+\beta_i\), and \(D=z\,d/dz\).
The Gamma recurrence gives
\[
 A(s)=\prod_i\frac{(\lambda_i+d_i s)_{a_i}}{(\lambda_i)_{a_i}},
 \qquad
 B(s)=\prod_i\frac{(\lambda_i+d_i s)_{b_i}}{(\lambda_i)_{b_i}},
 \qquad c=M_N(1)>0
\]
and
\[
 M_N(s)=A(s)M_n(s),\qquad M_N(s+1)=c B(s)M_n(s).
 \tag{1}
\]
Coefficient comparison yields
\[
 (1-D/N)F_N=A(D)F_n,\qquad F_N'/N=c B(D)F_n.                \tag{2}
\]
These are the existing
[paired Euler relations](MULTIVARIATE_LINKED_GAMMA_ANGLE_COMPACTIFICATION.md#euler-operator-relations-for-integer-exponent-rows).
The inverse of each affine factor \(1+d_i s/(\lambda_i+r)\) is the
moment transform of \(-d_i E_{\lambda_i+r}\), with \(E_\mu\) an
exponential of rate \(\mu\). This proves the independent-sum
coupling in distribution, by uniqueness of the transform on an
interval about zero. The second identity uses the \(e^{Y_N}\)-tilted
upper law. Equivalently, swapping \(U,V\) gives the forward identity
for the reversed normalized polynomials.

For a complex ray, use \(z=e^{x+i\theta}\). A real projection of
\(F_j(z)\) is the convolution of the same projection of
\((1+e^{x+i\theta})^j\) with the reflected law of \(Y_j\). The
available convolution inequality concerns sign changes of a
real function. For example, Theorem 4.9 of
[Gröchenig, *Infinite totally positive matrices: some open problems*](https://link.springer.com/article/10.1007/s44146-026-00264-3)
(version of record 17 August 2026) states that variation-diminishing
inequality, and Corollary 4.10 applies it to finite shifts. Its
Theorem 4.11 concerns zero density for real shifts of specified
kernels, including Gaussian convolutions with finitely many
one-sided exponentials. A simultaneous nonreal zero of two
different degrees is a different condition.

## A collision with both finite exponential links

Fix \(N\ge4\), \(n=N-1\), and a positive parameter \(\ell\).
Take independent \(X,Y\sim\operatorname{Beta}(\ell,N+1)\), and let
\[
 U=\frac{Y}{(1-X)(1-Y)},\qquad V=\frac{X}{(1-X)(1-Y)} .
\]
This is one exchangeable positive joint law with finite mixed moments
of total order at most \(N\). Indeed, at order \(j\le N\) the
denominator cancels at most \(j\) powers from the original beta
density at each right endpoint. Both first beta shapes remain
positive. Tilting by \(U^j\) gives independent
\[
 X\sim\operatorname{Beta}(\ell,N+1-j),\qquad
 Y\sim\operatorname{Beta}(\ell+j,N+1-j).
\]
Set \(L=N+1-j\). The beta integral for \(X/Y\) gives
\[
 M_j(s)=\prod_{r=0}^{L-1}
       \frac{(\ell+r)(\ell+j+r)}{(\ell+r+s)(\ell+j+r-s)} .
 \tag{3}
\]
Thus both ratio laws are sums of independent one-sided exponentials
of opposite signs and have PF∞ densities. Tilt by \(e^{Y_j}\) and
reflection preserve that property. Formula (3) gives both identities
(1) with
\[
 A(s)=\left(1+\frac{s}{\ell+1}\right)
      \left(1-\frac{s}{\ell+n}\right),\qquad
 B(s)=\left(1+\frac{s}{\ell}\right)
      \left(1-\frac{s}{\ell+N}\right).
 \tag{4}
\]
Each factor and both products are positive on \([0,n]\). Both
inverses are transforms of independent two-sided sums of
exponentials. The quotient \(B/A\) is strictly increasing on
\([0,n]\), as up to a positive constant it equals
\((\ell+s)/(\ell+1+s)\) times \((\ell+N-s)/(\ell+n-s)\), and both
factors are strictly increasing. Formula (2) holds at the common
physical coefficient ratio without any degree-dependent rescaling.

**Terminal four.** Put \(X_0=\ell(\ell+3)\),
\(X_1=(\ell+1)(\ell+4)\), and \(W=\ell(\ell+4)\). The reciprocal
cubic divided by \(1+z\) gives the root coordinate
\[
 x_3=1-\frac{3X_0X_1}{(X_0+2)(X_1+2)},\qquad x=z+z^{-1}.
\]
The reciprocal quartic divided by \(z^2\) is
\(E(x)=x^2+4W x/(W+3)+6W/(W+4)-2\). Direct substitution gives
\[
 E(x_3)=\frac{24(\ell^2+4\ell-2)}
              {(\ell+1)(\ell+2)^4(\ell+3)} .
\]
At \(\ell=\sqrt 6-2\), the value is zero and \(-2<x_3<1\). This
gives a conjugate pair on the unit circle. It is simple in both
parents. The cubic's nonreal quadratic has distinct roots, and
\(E'(x_3)=8/5\), as seen by reducing in
\(\mathbb Q[\ell]/(\ell^2+4\ell-2)\).

**Every terminal \(N\ge5\).** At each order \(j=n,N\) the binomial-
stripped coefficient at \(k\) is the product over \(0\le r<L\) of
\((\ell+r)(\ell+j+r)/[(\ell+r)(\ell+j+r)+k(j-k)]\).
As \(\ell\downarrow0\) the polynomials tend to \(1+z^j\).
These binomial zeros are simple and the two lists strictly
alternate on the circle, cut at \(1\). Reciprocity and conjugation
keep each nearby simple branch on the circle, so strict alternation
persists for sufficiently small \(\ell>0\).

At the upper order, tilting instead by \((UV)^{N/2}\) gives the
log ratio a symmetric Laplace law of rate \(\ell+N/2\).
Consequently the upper polynomial is exactly the one-pole
polynomial at order \(N\) in the
[matched-Beta analysis](MULTIVARIATE_MATCHED_BETA_POLE_ADJACENT_COLLISIONS.md#finite-loss-of-the-circle-at-every-degree-jge5).
Its Cayley quartic-moment inequality fails once this rate is at
least \(N^3\), so the upper polynomial then has an off-circle root.
Consider the first \(\ell\) where either list fails to have all roots
simple and circular. Such a failure must include a collision
within one list, because isolated simple circular branches persist
inside the reciprocal family. If the two lists already met, the
assertion holds. Otherwise they have strictly alternated up to
this point, and the intervening root from the other list is
squeezed to the same point. The cut at \(1\) is unavailable by
coefficient positivity. The even moment is strictly positive on
the real axis, since the ratio \(X/Y\) has a continuous positive
law and the even integrand is nonnegative. Hence the common root
is nonreal. The resultant is rational in \(\ell\), with positive
denominators on this path and nonzero value for small positive
\(\ell\). Its vanishing proves an algebraic contact parameter.

## What survives after canceling the Gamma factors

For an actual Gamma pair in (1), first cancel all common factors
of \(A\) and \(B\). If \(d_i>0\), its longer block is in \(B\)
and every surviving factor has positive slope. If \(d_i<0\), its
longer block is in \(A\) and every surviving factor has negative
slope. Further cancellation across rows cannot reverse this signed
assignment. The positive-slope factor of \(A\) and the negative-slope
factor of \(B\) in (4) both survive, so this example fails the
Gamma assignment.

In fact the signed assignment forces a Gamma structure for the upper
law in the abstract model. Suppose the upper log-ratio law has
a PF∞ density with moment strip containing \([0,N]\), and (1)
holds on a common open real interval with \(A,B\) positive on
\([0,n]\) and products of normalized real affine factors.
If, after cancellation, every factor of \(B\) has positive
slope and every factor of \(A\) has negative slope, then the
upper log ratio is a translated sum of finitely many independent
variables of the form \(\log G\) and \(-\log G\), with \(G\)
a positive-shape unit-rate Gamma.

To see this write \(\Psi=1/M_N\). The entire reciprocal provided
by Schoenberg gives the meromorphic identity
\(\Psi(s+1)/\Psi(s)=A(s)/(c B(s))\).
If \(m(r)\) is the real zero multiplicity of \(\Psi\), the
multiplicity of this ratio at \(r\) is \(m(r+1)-m(r)\).
Each pole of the ratio is negative and each zero is greater than
\(n\), by the factor signs and positivity on \([0,n]\).
A pole at \(r<0\) contributes its order as copies of the ray
\(r,r-1,\ldots\). A zero at \(r>n\) contributes its multiplicity
as copies of \(r+1,r+2,\ldots\).
Indeed the multiplicities of these rays have the prescribed
first differences. Their difference from \(m\) is one-periodic,
and vanishes because each orbit meets \([0,1]\), inside the
zero-free interval \([0,N]\). These rays are the zeros of the
reciprocals of the moment transforms of \(\log G\) or
\(-\log G\), respectively.

Schoenberg's canonical product has a Gaussian factor
\(e^{-\sigma^2s^2/2}\). The logarithmic derivative of its
shift ratio at \(s=it\) equals
\[
 -\sigma^2-\sum_{r}\frac{m(r)}{(it-r)(it+1-r)} .
\]
The series tends to zero as \(|t|\to\infty\), by dominated
convergence using reciprocal-square summability and, for
\(|r|\ge2\), the bound \(2/r^2\) per zero.
The logarithmic derivative of a nonzero rational function also
tends to zero there, so \(\sigma^2=0\). The reciprocal Gamma
products for the same rays have the same canonical factors,
leaving at most a real exponential of a linear term. Its value
at zero is one, which implements the translation. This proves
the assertion. It characterizes the upper law under the stated
assignment, with the lower law and the precise Gamma row-block
matching still subject to the constraints of (1). Consecutive
coprimality with those constraints remains open.

## A collision with the ordinary upper law and signed quotient

The signed assignment alone also allows physical collisions when
the common factor of \(A\) and \(B\) is free. For every terminal
\(N\ge3\), there is a bounded positive joint law with both PF∞ links
whose upper ratio law and canceled \(B/A\) are exactly those of
a mirrored ordinary unit-gap profile. It shares a nonreal root
across \(n,N\). The extra factors occur in both links and change
the lower law while leaving their quotient unchanged.

Take the ordinary mirrored rows \((a,a+1),(a+1,a)\) for an
integer \(a\ge1\). Under \(U^j\) tilt the log-ratio density
for this ordinary profile is
\[
 f_j^0(x)=K_j\frac{\exp((ja+1)x)}
                 {(1+e^x)^{j(2a+1)+2}},
\]
where \(K_j\) is the positive normalizing constant. This is obtained
by taking the log of the ratio of independent Gamma variables of
shapes \(ja+1\) and \(j(a+1)+1\). Let \(A_0,B_0\) be the actual
Gamma blocks in (1). Fix a positive integer \(m\), and for
\(r>na+n+1\) put
\[
 C_r(s)=\bigl((1+s/r)(1-s/(r+n))\bigr)^m .
\]
Keep the upper density \(f_N=f_N^0\), and take \(f_n\) to be the
convolution of \(f_n^0\) with the law of \(m\) independent copies
of \(-E_r+E_{r+n}\), the two terms in each copy being independent.
This has moment transform \(M_n=M_n^0/C_r\), so both links
hold with \(A=A_0 C_r\) and \(B=B_0 C_r\) and with the original
scalar \(c=M_N(1)\). All operators are finite products of positive
affine factors on \([0,n]\). Both endpoint log laws and both
inverse transfer kernels are PF∞. The quotient \(B/A=B_0/A_0\)
is exactly the ordinary one, including its signed assignment.

**Joint law.** Put \(h=f_n/f_N>0\). The logarithmic derivative
of \(f_n^0\) has absolute value at most \(na+n+1\). If \(Z\)
is the added exponential sum and \(b=na+n+1\), this gives
\[
 \mathbb E e^{-b|Z|}\ \le\ \frac{f_n(x)}{f_n^0(x)}
                        \ \le\ \mathbb E e^{b|Z|}.
\]
The right expectation is finite because both rates exceed \(b\).
In particular \(h(x)\) is bounded above and below by positive
constant multiples of \(e^{-ax}(1+e^x)^{2a+1}\) on the real line.
Take the base law of \(x\) proportional to \(h(x)^N f_N(x)\),
and set \(U=h(x)^{-1}\), \(V=e^x h(x)^{-1}\). The base density
is integrable because it is comparable to \(e^x/(1+e^x)^2\).
Both \(U\) and \(V\) are bounded and strictly positive, and
\(\log(V/U)=x\). Multiplying the base density by \(U^N\) or
\(U^n\) recovers \(f_N\) or \(f_n\) after normalization.

**Collision.** With \(m\) fixed, \(r\to\infty\) recovers the
strictly alternating ordinary pair by the
[mirrored unit-gap theorem](MULTIVARIATE_MIRRORED_ROOT_CIRCLE.md#consecutive-interlacing-for-a-single-mirrored-unit-gap).
The new polynomials remain reciprocal because \(C_r(k)=C_r(n-k)\)
at the lower order. At any fixed \(r>na+n+1\), increasing \(m\)
makes every nonendpoint lower coefficient tend to zero:
the one-copy inverse multiplier is
\(r(r+n)/[r(r+n)+k(n-k)]<1\) for \(0<k<n\).
The lower endpoint coefficients are unchanged.
Take \(a\) large enough that the upper roots all lie in an
arbitrarily small neighborhood of \(-1\), which is possible
because its normalized coefficients converge to those of
\((1+z)^N\) as \(a\to\infty\). Then take \(m\) large enough that
at the fixed \(r\) there is a lower root near \(e^{i\pi/n}\),
outside the small arc about \(-1\). There is no strict
alternation at that endpoint. Along the path in \(r\) from
large to fixed, a simple circular root remains on the circle
locally. At the first failure of alternation, either a root
of one degree meets a root of the other, or a repeated
root of one degree squeezes a root of the other. The cut is
away from the roots by positivity at \(1\), and the even
moment has no real root. This gives a nonreal collision.
The polynomial coefficients are rational functions of \(r\)
over \(\mathbb Q\), so the strict alternation at one endpoint
also makes every collision parameter algebraic.

For an exact terminal-three example, take \(a=1\), \(m=20\).
The ordinary pair has lower coefficient \(3/2\) at \(z\) and
upper polynomial \((1+z)(1+z+z^2)\). The unique \(r>6\) with
\[
       \left(\frac{r(r+2)}{(r+1)^2}\right)^{20}=\frac23
\]
exists by strict monotonicity, the exact inequality
\((48/49)^{20}<2/3\), and the limit one. Its lower polynomial
is \(1+z+z^2\), giving a simple common pair. Here \(6>na+n+1\)
so the joint realization above applies.

Thus even an actual ordinary upper symbol and its signed quotient
leave too much freedom when the full common affine block varies.
A proof from the exact links must retain the placement and
multiplicities of the common factors or use additional information
about the paired lower law.

## Tests against the retained Gamma counterexamples

The exact integer-row PF question differs from positive Gamma
convolution on the original (positive) ratio scale.
If \(W>0\) has a PF∞ log density and \(m_k=\mathbb E W^k\),
a necessary inequality wherever the moment transform is finite is
\[
 m_k\,m_{k+2}^6 m_{k+4}\ \ge\ m_{k+1}^4m_{k+3}^4 .
 \tag{5}
\]
In fact the fourth derivative of \(K(s)=\log\mathbb E W^s\)
is \(6\sum_r m(r)/(s-r)^4\ge0\), from Schoenberg's product.
The fourth forward difference is its integral against the
nonnegative law of a sum of four independent uniforms on
\([0,1]\), by iterated integration. Exponentiating gives (5).
Both moment laws below have an open convergence strip containing
all tested indices.

- The exact two-Gamma witness with shapes \(125/9,1/3249\) and
  scales \(1/2,19/2\) in the
  [strict Hankel positivity obstruction](GAMMA_CONVOLUTION_APPELL_OBSTRUCTION.tex)
  has left-to-right quotient in (5) less than \(97/100\) at \(k=4\).
- The fixed sum of two Gamma variables in the
  [HCM comparison obstruction](MULTIVARIATE_HCM_DENSITY_COMPARISON_OBSTRUCTIONS.md#a-fixed-sum-of-two-gamma-variables)
  has the quotient less than \(86/100\) at \(k=6\). The separate
  HCM example in that note uses a discrete independent contraction,
  which fails the finite exponential convolution condition.

The
[existing fractional-exponent Gamma collisions](MULTIVARIATE_MATCHED_BETA_POLE_ADJACENT_COLLISIONS.md#passage-to-gamma-inputs-with-real-exponents)
have PF∞ log-ratio laws by the Gamma product argument above.
Their constructions permit arbitrarily small exponent scales, with
noninteger positive shape increments for both orientations. The
log-Beta transfer for a shape increment \(h\) has reciprocal
transform proportional to \(\Gamma(\alpha+h+d s)/\Gamma(\alpha+d s)\).
For \(h\notin\mathbb Z\) the numerator has uncanceled poles, so that
reciprocal is neither a polynomial nor a Laguerre–Pólya entire
function. For the reflected pair in the construction the two
pole families lie on opposite sides of the common moment strip,
so taking their product does not cancel those poles. The positive
Gamma collisions therefore leave the finite exponential assertion
to be tested separately, as it is in (3)–(4).

## Exact replay

Use the repository Python environment with SymPy 1.14.0:

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_polya_frequency_deconvolution.py
~~~

The checker verifies the exact terminal-four collision and simplicity,
the exact terminal-three collision with the fixed ordinary quotient,
both coefficient identities at terminals four and fifteen as
rational-function identities in \(\ell\), and the two fourth-log-
difference violations by exact rational arithmetic. The every-terminal
statements and the signed-assignment characterization use the written
proofs.
