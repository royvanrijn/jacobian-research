# An explicit width cutoff for powerful blocks in Erdős #137

Let \(M\ge k\ge3\) be integers. A simple prime has exponent one in
the product of \(M-k+1,\ldots,M\). Write \(L=\log k\).

**Theorem (A simple prime in the polynomial range).**
If \(L\ge10^6\) and \(M\le k^{28.4}\), the product has a simple prime.

**Corollary (Conditional cutoff for all widths).**
Assume [OpenAI, Corollary 15.14, (15.21)](sources/openai-powerful-progressions-2026-12-14.pdf#page=172)
at step one. Every powerful block satisfies
\[
 \boxed{\log k<10^6,\qquad \log M<28\,400\,000.}
\]
The only additional hypothesis is the indicated progression estimate.
This replaces a [tower-sized cutoff](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#a-sharper-explicit-cutoff-in-every-width)
under a different input. The [finite exclusion](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth)
leaves \(M>10^{19}\) to test. No exclusion of that entire interval follows.

The idea in [Tao, Lemma 3.1](https://arxiv.org/html/2603.27990v3#S3)
is to look for primes just above \(k\) using two reciprocal phases.
We narrow the prime interval to relative length about \(1/(100L)\).
For a powerful block each prime in it must be bad for at least one of
the two phases. This makes it enough to count **integers** bad for each
phase separately. We give constants in a classical Vinogradov mean-value
argument to do this. The [rational checks](verify_erdos137_width.py)
bound the numerical margins below. Run
`python3 research/arithmetic/verify_erdos137_width.py` from the repository root.
After removing powers of two the checker bounds \(\log x\) for \(1\le x\le2\)
using \(u=(x-1)/(x+1)\), the odd terms of \(2\operatorname{arctanh}(u)\)
through degree 35 and the upper tail \(2u^{37}/(37(1-u^2))\).
It checks the constants only.

## From the progression estimate to the corollary

Let \(P(a)=\prod_{p\parallel a}p\). For any interior term \(t\), take
\(N=t,D=1\) in (15.21). Dropping the factor involving \(W_*(t)/t\ge1\)
gives
\[
 t^\chi < 1173\,P(t-1)P(t)^\mu P(t+1),\qquad
 \chi=5/3-\sqrt{5/2}>0.0855,\quad \mu=2-\sqrt{5/2}<0.419 .
\]
Indeed (15.1) gives \(2Y/R=2-\sqrt{5/2}\) at \(b=1+\sqrt{5/8}\),
and the factor \(P(t)^{1-2Y/R}\) on the left of (15.21) reduces the
middle exponent of the product on the right. If the block is powerful,
the [prime budget](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#erdős-137-with-growing-width)
gives \(\sum_m\log P(m)\le k\log(256k)\) over the block.
Sum over **all** \(k-2\) interior terms. Each \(\log P(m)\) receives
coefficient at most \(2+\mu\). Consequently
\[
 0.0855\log(M-k+2)<8+2.419\frac{k}{k-2}(L+6).
\]
For \(M\ge2k\) use \(\log M<1+\log(M-k+2)\). For \(k\ge10^5\)
the ratio is below \(1.0001\), so \(\log M<28.4\max(L,10^6)\).
For smaller \(k\) use \(L<12\) and the ratio at most 3. The same
conclusion holds immediately for \(M<2k\). The theorem now proves both
bounds.

## Prime counts and small heights

Use [Dusart, Theorem 6.9, (6.7)](sources/dusart-primes-1002.0442v1.pdf#page=9).
For \(x\ge10^{10}\), with \(v=\log x\), put
\(F(x)=x(v^{-1}+v^{-2}+2v^{-3})\). Then
\[
 F(x)\le\pi(x)\le F(x)+0.334x/v^3,\qquad F'(x)=(1-6/v^3)/v.
\]
For \(0<y\le x/100\) use \(F'(t)>0.99/v\) on \([x,x+y]\),
since \(v>23\) and \(\log t\le v+0.01\).
This gives more than 12,000 primes in \((x+1,1.01x]\), by subtracting
at most one and using \(x/v\ge10^{10}/24\). For \(x=k,\ L\ge10^6\)
put \(Y=\lfloor k/(100L)\rfloor\ge k/(101L)\). Then
\[
 \pi(k+Y)-\pi(k)>0.9Y/L. \tag{1}
\]

Suppose \(L\ge10^6\). If \(M\le2k\), a prime between \(M/2\) and \(M\)
occurs once by the same prime counts. If \(2k\le M\le k^2\), the ratio
\(\binom Mk/M^{\pi(k)}\) increases with \(M\) by factoring out \(M^k\).
At \(2k\) it exceeds one by
\(\binom{2k}k\ge4^k/(2k+1)\), \(\pi(k)<1.01k/L\) and
\(\log(2k+1)<0.01k\). Each prime power in the binomial coefficient is
at most \(M\), since each factorial floor difference is at most one.
Hence some prime exceeds \(k\), and its unique multiple is below its square.

If \(k^2<M\le k^3\), then \(\binom Mk\ge(M/k)^k>M^{k/2}\).
It has more than \(k/2\) prime factors counted without multiplicity.
At most \(\pi(3k)<4k/L\) are at most \(3k\). A larger nonsimple prime
requires \(bp^2\) in the block with \(b<k/9\). Each \(b\) works at
most once by the spacing of squares. This proves the theorem through
\(k^3\).

## A mean value with constants

Set \(d=29,\ D=d(d+1)/2=435,\ e(z)=\exp(2\pi i z)\). Let
\[
 J_s(X)=\int_{[0,1]^d}\left|\sum_{1\le n\le X}
 e\left(\sum_{i=1}^d \alpha_i n^i\right)\right|^{2s}d\alpha .
\]
By orthogonality this counts two ordered \(s\)-tuples with equal power
sums through order \(d\). We show for \(0\le r\le245,\ s=(r+1)d\)
and real \(X\ge1\) that
\[
 J_s(X)\le \exp(300000+650r)X^{2s-D+D(28/29)^r}. \tag{2}
\]
The initial case is trivial. So is every case with \(P=X^{1/d}<10^{10}\)
since \(D\log X<300000\).

For the step from \(s\) to \(s+d\), partition each tuple of length
\(s+d\) into classes. Put tuples with fewer than \(d\) distinct entries
in one class of size at most \(d^{s+d}X^d\), by listing \(d\) possible
values and assigning positions. Otherwise choose \(d\) distinct entries
and a prime \(P+1<p\le1.01P\) making them distinct modulo \(p\).
Among 12,000 fixed such primes at most \(d\binom d2=11774\) can
divide their nonzero product of differences, of size at most \(X^{\binom d2}\).
Fix a choice for each tuple. There are at most
\(G=12000\binom{s+d}d<e^{204}\) possible position and prime choices,
using \(s+d\le7200\) and \(\binom nd\le(3n/d)^d\).

By Cauchy applied to the counts in each power-sum fiber,
\(J_{s+d}\) is at most \(1+G\) times the sum of within-class counts.
In a good class relax to all tuples satisfying just the residue distinction
on the selected positions. Write their generating sum as \(F_p S^s\),
where \(F_p\) counts the \(d\) selected entries with their phases
and \(S\) is the original one-variable sum. Splitting \(S\) by residues,
\[
 |S|^{2s}\le p^{2s-1}\sum_{\xi\bmod p}|S_\xi|^{2s}.
\]
In the integral of \(|F_p|^2|S_\xi|^{2s}\), translate all entries by
\(-\xi\). The equations are preserved by the binomial theorem.
Fix the first selected tuple in at most \(X^d\) ways. The other selected
tuple must match its power sums of orders \(i=1,\ldots,d\) modulo \(p^i\).

There are at most \(d!p^{D-d}\) choices for this second tuple.
Indeed complete the prescribed sums to residues modulo \(p^d\) in
\(\prod_i p^{d-i}\) ways. Modulo \(p\) Newton's identities recover
the roots up to permutation since \(p>d\). Each ordered choice lifts
uniquely one digit at a time by the invertible Jacobian
\((i x_j^{i-1})\), a scaled Vandermonde. Each residue modulo \(p^d\)
occurs at most once in the translated interval.

The remaining entries are multiples of \(p\). After division, the
inhomogeneous power-sum count is bounded by the homogeneous one by
Cauchy on the two shifted count sequences. Their common interval has
length at most \(\lceil X/p\rceil\le X^{28/29}\) since \(p>P+1\).
Translation preserves the homogeneous count. Altogether
\[
 J_{s+d}(X)\le (1+G)\left[d^{2(s+d)}X^{2d}
 +G d!\,(1.01P)^{2s+D-d}X^d J_s(X^{28/29})\right].
\]
The second power of \(X\) after substitution is precisely the claimed
one. Its constant multiplier before induction is below \(e^{640}\).
The first multiplier is below \(e^{50000}\), and the claimed exponent
is at least \(2d\) since it starts at \(2d\) and increases. This proves
(2). In particular
\[
 J_{7134}(X)\le e^{460000}X^{14268-D+0.081}. \tag{3}
\]

## Two reciprocal phases

Now \(k^3<M\le k^{28.4}\). For \(j=1,2,\ 1\le h\le\lceil10L\rceil\)
integers put \(f(x)=hM/x^j\) and \(k^u=hM/k^j\).
Then \(1\le u\le27.5\) since \(11L\le k^{0.1}\).
We claim
\[
 \left|\sum_{k<n\le k+Y}e(f(n))\right|<Y/(100L). \tag{4}
\]
Put \(H=\lfloor k^{1-u/29}\rfloor,\ B=1000L\). Average translates
by \(1\le z\le H\), at a total endpoint cost at most \(2H\).
In \(f(n+z)\) use the Taylor polynomial through degree 29, with
\[
 \alpha_i(n)=(-1)^i\binom{j+i-1}i hM/n^{j+i}.
\]
The remainder is at most \(31 k^u(H/k)^{30}\le31k^{-1/29}\).
The phase error after applying \(e\), and \(2H/Y\), are each below
\(1/B\). It remains to control
\(S(\alpha)=\sum_{z=1}^H e(\sum_{i=1}^{29}\alpha_i z^i)\).

About each \(\alpha(n)\) take the torus box with coordinate radii
\(1/(16dBH^i)\). No point lies in more than \(2^{50} k^{0.07}\)
boxes. Indeed, take \(t=\lceil u\rceil\le28\).
The absolute derivative of \(\alpha_t\) is between
\(\tfrac12 k^{u-t-1}\) and \(900k^{u-t-1}\), using
\((1+Y/k)^{31}<2\). It is monotone in absolute value with fixed
sign before taking absolute values. The component varies by at most
900, so at most 903 integer translates of a coordinate interval matter.
Each accounts for at most \(1+4k^{1+t-u}/H^t\) integers by spacing.
Use \(H\ge k^{1-u/29}/2\) and
\(u(1-t/29)\ge27/29\), from \(u\ge1\) at \(t=1\) and
\((t-1)(29-t)\ge27\) for \(2\le t\le28\).

If \(|S(\alpha(n))|>H/B\), its modulus exceeds \(H/(2B)\)
throughout that box by \(|e(x)-1|\le2\pi|x|\).
Each box has volume \((8dB)^{-d}H^{-D}\).
Using (3) and the overlap bound, the number of such indices is at most
\[
 2^{50} k^{0.07}(8dB)^d(2B)^{14268}e^{460000}H^{0.081}
 < k^{0.94}<Y/B .
\]
For the middle inequality take logs at \(L=10^6\) and note that
the variable logarithmic terms after \(0.151L\) have derivative
\(14297/L<0.015\). The exceptional indices cost at most \(Y/B\)
after averaging over \(z\), and all other indices cost at most \(Y/B\).
Together with the two error terms this proves (4).

## Detecting a simple prime

If no prime \(k<p\le k+Y\) is simple, each has either no multiple in
the block or a multiple of \(p^2\). In the first case
\(\{M/p\}\ge k/p\ge1-1/(100L)\), and in the second
\(\{M/p^2\}<k/p^2<1/k\). Count all integers \(n\) in this interval
with distance \(\|M/n^j\|\le1/(100L)\) to the nearest integer for
either \(j=1\) or \(j=2\).

Let \(R=\lceil10L\rceil\). The Fejér kernel
\(R^{-1}|\sum_{a=0}^{R-1} e(ax)|^2\) is at least \(4R/\pi^2\)
for \(\|x\|\le1/(2R)\), by the sine quotient. This contains the
required neighborhood. The constant Fourier coefficient is 1 and
the sum of the other positive coefficients, counting both signs, is
\(R-1\). By (4), for each \(j\) the count is at most
\[
 \frac{\pi^2}{4R}\left(1+\frac{R-1}{100L}\right)Y<0.3Y/L .
\]
The union contains fewer integers than the primes guaranteed by (1).
This contradiction completes the proof.
