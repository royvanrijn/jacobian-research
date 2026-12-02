# An integral resultant sieve for homogeneous trinomial axis profiles

Fix three nonnegative integer offsets \(u_i\le M\) with \(M=\max_i u_i\ge1\).
Assign each column to one of the two axes. Its exponents in degree \(D\) are
\((u_i,D-u_i)\) or \((D-u_i,u_i)\) according to its side. Assume that offsets
on the same side are distinct and consider integer degrees \(D\ge M\) whose
three ordinary columns are distinct.

The [fractional degree sieve](SFC_HOMOGENEOUS_TRINOMIAL_AXIS_DEGREE_SIEVE.md)
supplies a nonzero polynomial \(P(D)\) for the decoupled moment system at
orders \(1,2,3\). A choice with integer coefficients has degree at most
\(18M\). Any common nonzero direction of the ordinary moments over a
characteristic-zero field must have either
\[
 P(D)=0\qquad\text{or}\qquad
 D<128(M+1)\bigl(8+\lceil\log_2(M+1)\rceil\bigr).
 \tag{1}
\]
On a single side, only \(P(D)=0\) is possible. Thus the exhaustive exact
candidate list for each profile uses a consecutive range of quasi-linear
length in \(M\) and at most \(18M\) additional integer roots. This bound
counts degrees to test and does not bound the magnitudes of the additional
roots.

Liu and Sun's [Theorem 2.6](https://doi.org/10.1017/S0004972719000546)
excludes all positive moments vanishing for a nonzero homogeneous binary
polynomial. The argument here concerns only the first three moments and
uses the fractional specialization specific to a three-column profile.

## An integer polynomial with degree at most \(18M\)

Write \(F_m(D)\) for the ordinary forms divided by \((mD)!\). Let
\(G_m(D)\) be the decoupled forms with the mixed-side terms removed.
In particular \(F_1=G_1\). On a term of degree \(m\) with count vector
\(\alpha\) supported on one side, their common coefficient is
\[
 \binom m\alpha\frac{U!}{(mD)_{\underline U}},
 \qquad U=\sum_i\alpha_i u_i,
\]
where the underline denotes a falling factorial. Consequently
\(H_m(D)=(mD)_{\underline{mM}}G_m(D)\) is a homogeneous form whose
coefficients are integer polynomials in \(D\) of degree at most \(mM\).

For abstract forms \((aX+bY+cZ,G_2,G_3)\), let \(B_a\) be the binary
resultant of \(G_2,G_3\) on the first-zero plane parameterized by
\[
 (X,Y,Z)=(-bU-cV,\,aU,\,aV).
\]
If instead one uses \((X,Y,Z)=(bU,-aU-cV,bV)\), the new binary
resultant \(B_b\) satisfies \(a^6 B_b=b^6 B_a\).
Indeed the transition from the second parametrization to the first
has determinant \(-b/a\), and the quadratic-cubic binary resultant
transforms by the sixth power of the determinant. This transformation
follows by factoring each binary form into linear forms and taking
the product of the six pairwise linear determinants. Since \(a,b\)
are independent coefficient variables, \(a^6\) divides \(B_a\) over
the integer coefficient ring. Set \(\mathcal R=B_a/a^6\).
The three groups of coefficients have multidegrees \(6,3,2\) in
\(\mathcal R\). The binary determinant uses three quadratic rows
and two cubic rows, so before removing \(a^6\) the first group
had degree \(3\cdot2+2\cdot3=12\). At every ordinary degree
\(a>0\), hence \(\mathcal R=0\) is equivalent to a common
nonzero projective direction.

Put \(P(D)=\mathcal R(H_1(D),H_2(D),H_3(D))\). Its degree is at most
\(6M+3(2M)+2(3M)=18M\). The fractional degree
\(D=M-1/3\) [specialization](SFC_HOMOGENEOUS_TRINOMIAL_AXIS_DEGREE_SIEVE.md#1-isolating-the-highest-exponent-at-a-fractional-degree)
shows that the decoupled resultant is a nonzero rational function,
so \(P\ne0\). For any integer \(D\ge6M\) with \(P(D)\ne0\),
integrality and homogeneity give
\[
 |\mathcal R(G_1(D),G_2(D),G_3(D))|
 =\frac{|P(D)|}
  {\prod_{m=1}^3[(mD)_{\underline{mM}}]^{w_m}}
 \ge (3D)^{-18M},\qquad (w_1,w_2,w_3)=(6,3,2).
 \tag{2}
\]
The lower bound holds directly at the proposed integer degree,
without estimating the leading coefficient of \(P\).

## Uniform comparison with the mixed-side moments

Each pure or mixed coefficient of \(F_m(D)\), including its
multinomial, is bounded by \(m!\). At \(D\ge6M\) each mixed-side
term at order \(m=2,3\) has both factorial arguments at least
\(D-mM\ge D/2\). The beta-binomial identity and
\(\binom{2k}{k}\ge2^k\) give the entrywise bound
\[
 \|F_m(D)-G_m(D)\|_\infty\le m!2^{-\lfloor D/2\rfloor}.
\]
This is the same mixed-term estimate as in the
[fractional degree sieve](SFC_HOMOGENEOUS_TRINOMIAL_AXIS_DEGREE_SIEVE.md#2-returning-to-the-ordinary-mixed-axis-moments).

For an explicit error constant, the sum of absolute coefficients
of each quadratic entry of the restricted Sylvester matrix
before evaluating the form coefficients is at most \(6\cdot2^2=24\).
There are at most six monomials in \(G_2\), and each expands
with sum of absolute weights at most \(2^2\) under the plane
substitution. The cubic entry bound is \(10\cdot2^3=80\).
Therefore the sum of absolute coefficients of \(\mathcal R\)
is at most \(5!\,24^3 80^2<2^{36}\); removing the monomial \(a^6\)
does not change that sum. Each monomial in \(\mathcal R\) changes
by at most \(5\cdot 2^3 6^2\,2^{-\lfloor D/2\rfloor}\) under the
replacement of the decoupled rows by the full rows. This follows
by telescoping the five factors from orders two and three, while
the six factors of order one are unchanged and have absolute
value at most one. Altogether
\[
 \bigl|\mathcal R(F_1(D),F_2(D),F_3(D))
       -\mathcal R(G_1(D),G_2(D),G_3(D))\bigr|
 <2^{47-\lfloor D/2\rfloor}.
 \tag{3}
\]

Set \(b=8+\lceil\log_2(M+1)\rceil\) and \(D_0=128(M+1)b\).
At \(D_0\) and \(D_0+1\) one has
\(\log_2(3D)\le 2b+2\), from \(M+1\le 2^{b-8}\) and \(b\le2^b\).
Also \(64(M+1)b>47+18M(2b+2)\). Hence (3) is smaller than (2)
at both degrees. For \(D\ge72M\) the ratio of \(2^{-\lfloor D/2\rfloor}
(3D)^{18M}\) at \(D+2\) and \(D\) is at most
\(\tfrac12\exp(36M/D)<1\). This proves the sign of the comparison at
all \(D\ge D_0\), and therefore (1). When all columns have the
same side, \(F_m=G_m\) outright at every ordinary degree.

One can use a smaller cutoff than \(D_0\) in an exact computation.
It suffices to find an even \(D_*\ge72M\) with
\(2^{D_*/2}>2^{47}(3(D_*+1))^{18M}\).
The comparison then holds for both parities starting at \(D_*\).
The integer inequality is monotone in this range and can be found
by binary search.

## Exact replay

The [checker](verify_sfc_axis_integral_resultant_sieve.py) clears the
decoupled row denominators after stripping the
[common minimum-offset coefficient](SFC_HOMOGENEOUS_TRINOMIAL_FINITE_CERTIFICATE.md#assign-to-the-nearest-axis).
It calculates the resulting integer polynomial using the binary
[linear remainder](SFC_HOMOGENEOUS_TRINOMIAL_SHORT_SPANS.md#both-cubic-remainders-and-the-exact-common-zero-test), and isolates its integer roots. For degrees in
the consecutive range and the additional integer roots, it rejects
coinciding columns. It certifies nonzero ordinary resultant by a
modular evaluation when possible, and otherwise by the integer
Sylvester determinant. Reflection across the two variables and
permutation of the coefficients reduce the assignments to all
three on one side or a pair on one side and a singleton on the other.

Replay with Python 3.12.3, python-flint 0.9.0 and SymPy 1.14.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_axis_integral_resultant_sieve.py --max-offset 12
~~~

The replay excludes all degrees for the 1,300 profiles with offsets through
12 in these side assignments. It performs 4,798,409 exact ordinary tests.
No integral root of a decoupled polynomial enters a mixed profile's
candidate list at or above its cutoff. In particular every ordinary support
with all three smaller exponents at most 12 has a nonzero initial moment.

The proved integral sieve holds at unrestricted offsets. The replay
is limited to its offset box. The interior cutoff must still be
evaluated or replaced to turn this comparison into a complete
initial homogeneous trinomial proof.
