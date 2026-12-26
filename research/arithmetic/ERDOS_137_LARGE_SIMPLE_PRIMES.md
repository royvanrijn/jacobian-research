# Large simple primes in blocks and binomial coefficients

Let \(M\ge k\ge3\), \(a=M-k+1\), and \(B=a(a+1)\cdots M\). Call a
prime simple in an integer if its valuation is one. Write
\[
 s(M,k)=\#\{p>k:p\parallel B\}.
\]
These primes have the same valuation in \(\binom Mk\), since they miss
\(k!\). The strict inequality matters when \(k\) is prime.

[Granville, p. 2](sources/granville-powerful-binomial-coefficients-1999.pdf#page=2)
states the Erdős–Selfridge conjecture with \(p\ge k\), records a check
through \(10^6\), and states the powerful-binomial conjecture. His
Theorem 1 gives finiteness of exceptions under \(abc\). We study the
stronger test \(s(M,k)>0\) for \(3\le k\le M/2\). The expected exception
is \(B=48\cdot49\cdot50\), with \(\binom{50}{3}=140^2\).

| Range | Result | Inputs |
|---|---|---|
| \(2k\le M\le10^{19}\) | Only \((50,3)\) fails the test | Finite enumeration and prime counts |
| \(M\ge\max(2k,T_3(150)^{10})\) | No failure, and \(s>k/2000\) if \(M>k^2\) | Effective rational \(abc\) and the existing determinant estimate |
| \(M>10^{19},\ M\ge2k,\ 3\le k\le10\) | No failure | Restricted triples (T) or weighted inequality (W) |
| Same heights, \(k=11,12\) | No failure | (W) and the residue calculation |
| Same heights, \(k\ge13\) | No failure | Rational spectral comparison (R) |

The last three rows are conditional. The separate all-width claims for
Erdős #137 at the end do not give this large-prime conclusion.

## The finite range

**Theorem 1 (Large simple primes through \(10^{19}\)).**
For \(3\le k\le M/2,\ M\le10^{19}\), the only zero of \(s(M,k)\)
is \((M,k)=(50,3)\).

*Proof.* We use the [scaled interval enumeration and width budgets](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth).
Here are the changes needed to force \(p>k\).

For \(a<2^{26}\) and \(k\le511\), the [supplementary sieve](verify_erdos137_large_primes.cpp)
labels each integer up to \(2^{26}+511\) by its largest simple prime.
A negative sentinel distinguishes composites without a simple prime
from unseen primes. Start at \(k=3\) and keep the largest label \(p\)
seen so far, starting with zero. When \(p>k\), its single multiple in
the current block remains the only multiple through width \(p-1\).
Resume at \(p\), including that width. Otherwise record the block and
advance one step. The condition \(k<a\) is exactly \(2k\le M\). The
only record is \(a=48,\ k=3\).

For larger starts use the set \(\mathcal A\) of integers with no simple
prime above 13. If \(s=0\), every prime simple in an entry is at most
\(k\). For \(k\le16\) all entries belong to \(\mathcal A\). For
\(17\le k\le20\) discard the multiples of 17 and 19, at most four
positions. At least 13 entries remain in at most five runs, giving three
successive members of \(\mathcal A\), excluded by the enumeration.

At \(21\le k\le2\,000\,000,\ a>256k^2,\ a\ge2^{26}\), apply the incidence
proof of (SD) there with \(h_p=\lceil k/p\rceil\). Remove entries
containing a simple prime **above** \(k\). The remaining primes above
13 simple in one entry now range through \(k\) inclusive. The same
division of an entry by its unique such prime gives
\[
 2k\le2s+2C+\sum_{13<p\le k}\big(h_p+\min(C,h_p)\big).
\]
The recorded scaled interval bound permits \(C=12\). The earlier sieve
used \(C=16,\ p<k\) and found slack at least two at \(s=0\).
The new endpoint adds at most two and the smaller \(2C\) saves eight,
so \(s=0\) is impossible.

For \(k\ge512\) the [complementary argument](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#complementary-starts-and-widths)
already gives \(p>k\) throughout \(2k\le M\le k^2\) with no upper
height cutoff. For \(M>k^2\) it discards all primes through \(2k\)
or \(3k\) in the ranges it handles, leaving only the range covered by
(SD). For \(k\le511,\ a\ge2^{26}\) the condition \(a>256k^2\) holds
automatically. Finally the three entries at the exception have no
simple prime above three. \(\square\)

## An effective upper cutoff

**Theorem 2 (Many simple primes beyond the width).**
Let \(T_0(t)=t,\ T_{j+1}(t)=2^{T_j(t)}\) and \(K=T_3(150)\).
For \(M\ge K^{10}\) and \(3\le k\le M/2\) we have \(s(M,k)>0\).
For \(M>k^2\) in this range, \(s(M,k)>k/2000\).

*Proof.* Write \(H=\log M\), \(\alpha=2/9+10^{-7}\). Here \(H>10^{14}\).
The comparison for \(2k\le M\le k^2\) in Theorem 1 applies since then
\(k>512\). For \(M^\alpha\le k<\sqrt M\), the
[two-determinant proof](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#two-determinants-for-large-square-divisors)
counts more than \(k/4\) simple primes after discarding all primes
through \(2^{16}k\).

Take \(k<M^\alpha\). For \(k=3,4\), if \(s=0\), every simple prime of
any entry divides 6. The first triple gives the same contradiction as
in [the multiplier argument (F)](ALPOGE_ABC_RATIONAL_STATEMENT.md#an-all-width-cutoff-for-erdős-137).
Indeed its center \(t>M/2\) gives
\(\operatorname{rad}(t(t^2-1))<6^{3/2}t^{3/2}<t^{8/5}\), hence
\(t^2<Kt^{28/15}\) by (A) at parameter five.

For \(k\ge5\), let \(w(u)\) be the product of the simple primes of
\(u\). Divide the block into \(q=\lfloor k/5\rfloor\) disjoint windows
of length five and a remainder. Mark only windows hit by one of the
\(s\) primes. Each hits just one entry. Over the unmarked windows all
simple primes of entries are at most \(k\). Thus the
[window budget (2)](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#short-windows-inside-a-long-block)
still gives an upper bound \((256k)^k\) for the product of their \(w\)'s.
Indeed each prime \(p\le k\) contributes at most \(\lfloor k/p\rfloor+1\)
times. The log cost is at most \(\log(k!)+\vartheta(k)\), and
\(\vartheta(k)\le k\log4\) by the induction in Theorem 5.
If \(s\le k/2000\), some unmarked window with center \(t\) has
\[
 \log F\le\frac{k\log(256k)}{q-s},\qquad F=\prod_{i=-2}^2w(t+i).
\]
For \(k<10^5\) this is at most \(10\log(256k)\), since \(q\ge k/9\).
Otherwise \(q-s\ge0.19949k\), giving
\(\log F\le(\alpha H+\log256)/0.19949\).
But the [five-entry substitution](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target)
at \(u=(t^3-3t)/2\) gives \(u\ge t^3/4\) and radical at most
\(t^{9/2}\sqrt F\) for \(1+(u^2-1)=u^2\). By (A),
\[
 \log F\ge(9/7)\log t-(12/7)\log(16K)
 > (39/35)H-(57/7)\log2 .
\]
This contradicts both estimates since \(\alpha/0.19949<1.114\).
\(\square\)

In particular, at \(k\ge K^5\) and \(M>k^2\) there are more than
\(k/2000>D(k)=\pi(k)-\pi(k/2)\) simple primes. The
[complementary minimum argument](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-complementary-range-and-the-exact-minimum)
therefore gives the Ramanujan minimum in (F). A powerful block at
\(M\ge K^{10}\) is impossible by Theorem 2 for \(M\ge2k\) and by
Bertrand's postulate for \(M<2k\).

## Short blocks above the finite range

Assume \(M>10^{19},\ 2k\le M,\ s(M,k)=0\).
An interval of length \(k\) then has no entry with a simple prime
above \(k\). The two short-length inputs are related as follows.

* **(T)** In [Pham, Theorem 1.2(a)](https://hexagonmath.org/pdf/2612.04745v1#page=3),
  the triples \(N-1,N,N+1\) for \(N\ge2\) whose entries have no simple
  prime at least 5 have centers \(2,3,49\). Allowing \(5\parallel N\)
  with no simple prime above 5 in \(N\) and no simple prime at least 5
  in either neighbor adds only \(N=5\). One may assume the two lists
  directly. The preprint uses the single-embedding spectral inequality,
  local estimates and finite computations. Its binomial conclusion
  covers lower indices 3, 4 and 5.
* **(W)** Use the weighted part of [An, Lemma 3 and the preceding constants](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Erdos-137.tex).
  We assume this particular estimate, including its numerical margins.
  An uses it for the ordinary block problem. A prime occurring only
  once in a block can disappear upon division by \(k!\), so that
  problem alone does not give the present result.

Write \(w(u)=\prod_{p\parallel u}p\) and \(P_5(u)=\prod_{p\parallel u,\ p\ge5}p\). For
\(N\ge2^{44},\ \log w(N)\le0.3\log N\), (W) is
\[
 A\log N+(Z-Y)\sum_{p>3,\ v_p(N)\ge3}v_p(N)\log p
 \le K_0+L_2\log2+L_3\log3+
 Y\log P_5(N)+(D/2)\log P_5(N^2-1).
\]
Here \(A>0.0429,\ Z-Y>A/2,\ 0<Y<0.21,\ D=70/79,\ K_0<0.4066\).
For \(p=2,3\) put \(L_p=Y\) if \(p^2\mid N\) and \(L_p=Y+D/2\)
if \(p\parallel N\). For \(N\) odd use \(L_2=D\). For \(3\nmid N\)
use \(L_3=D\max(0,(3-v_3(N^2-1))/2)\).

The [finite exclusion and Corollary 2](ERDOS_137_WEIGHTED_TRIPLES.md#a-finite-bound-and-its-consequence)
derive both lists in (T) from (W). This deduction uses the bit ceilings
below and a separate search of 467 families. It does not need the
binomial result or the width-eleven residue calculation.

**Proposition 3 (Widths through ten).**
Under either (T) or (W), no such block exists for \(3\le k\le10\).

*Proof.* Let \(m\) be the product of the primes from 5 through \(k\).
Seek \(N=a+j,\ 1\le j\le k-2\), with
\[
 \gcd((N-1)(N+1),m)=1,\qquad \gcd(N,m)\le5.                 \tag{1}
\]
This forces one of the two cases of (T), including the first when
\(5^2\mid N\). All allowed centers are too small. The function
`covered` checks (1) on every residue modulo 385, a multiple of \(m\).
Every residue is covered for each of the eight widths. \(\square\)

**Proposition 4 (Widths eleven and twelve).**
Under (W) no such block exists for \(k=11,12\).

*Proof.* It suffices to handle width 11. The last eleven entries of a
width-twelve block have the same forbidden primes because 12 is composite.
For \(k=11\), use (T) from (W) or take the lists directly. Applying (1)
leaves ten residues modulo 385. Refine modulo
\(Q=4\cdot27\cdot385=41580\) to retain the local information at 2 and 3.
All nine interior centers satisfy the hypotheses of (W), since
\(N\ge10^{19}-11>2^{63}\) and \(w(N)\mid2310\).

For each center compute the following upper bound on the right of (W)
in units of \(A\log(2)/10\). Start at 137. Add the indicated costs.

| Local condition | Cost |
|---|---|
| \(v_2(N)=0,1,\ge2\) respectively | 207, 153, 49 |
| \(v_3(N)=1,\ge2\) respectively | 243, 78 |
| \(3\nmid N,\ v_3(N^2-1)=1,2,\ge3\) respectively | 329, 165, 0 |
| \(p\mid N\) for \(p=5,7,11\) respectively | 114, 138, 170 |
| \(p\mid N^2-1\) for \(p=5,7,11\) respectively | 242, 292, 360 |

These last two rows overcharge nonsimple divisors. No prime greater than
11 contributes there, since odd primes cannot divide both neighbors.
Divide the sum by ten and round up to \(B_0\). Select the first center
minimizing \(B_0\). The largest selected bound is 83. Of 1080 residues,
494 have \(B_0>63\). Only those need enumeration.

Write \(N=c b^3x^2\) with \(c=w(N)\), \(b\) squarefree, and \(\gcd(b,c)=1\).
This follows by assigning every odd exponent at least three to \(b\)
and removing three from that exponent. Put \(d=b/\gcd(b,6)\).
Each prime of \(d\) has valuation at least three, so the extra term
of (W) gives
\[
 10^{19}-11\le N\le 2^{B_0}/\lfloor\sqrt{d^3}\rfloor .       \tag{2}
\]
Enumerate \(c\) with its factors at 2 and 3 fixed by the residue,
allowing every divisor of \(\gcd(N,385)\) in the remaining part.
The code permits nonsquarefree \(b\) as extra candidates. At a multiple
\(b=6u\), all subsequent \(d\) are at least \(u\), so failure of the
upper bound in (2) to reach the lower endpoint ends the loop.
For \(h=c b^3\), divide \(h x^2\equiv N\bmod Q\) by \(g=\gcd(h,Q)\)
when \(g\mid N\). Invert \(h/g\) modulo \(Q/g\) and visit every square
root progression meeting (2). The bound \(B_0\le84\) already stops the
loop by \(6\cdot2^{15}\). Products \(h x^2\) use unsigned 128-bit
arithmetic. Square and cube root estimates are corrected by integer
comparisons in both directions.

For each resulting block, a prime \(p>11\) witnesses the conclusion
if \(j'=(-a\bmod p)\le10\) and \(p^2\nmid a+j'\). Try all such primes
through \(2^{17}\). For each remaining block divide these primes and the
smaller primes out of its entries. Every remainder is below \(2^{85}\)
and hence has at most four prime factors counted with multiplicity.
A powerful remainder must be a square or a cube. At least one remainder
fails both tests in each block. This proves the exclusion. \(\square\)

## The rational comparison for longer blocks

**Theorem 5 (Widths from thirteen).**
Assume (R) below. If \(k\ge13\) and \(M>10^{19},\ M\ge2k\), then
\(s(M,k)>0\).

*Proof.* Suppose \(s=0\). As in Theorem 1 we have \(M>k^2\).
Use \(H=\log M>43,\ L=\log k,\ m=k-1\).
We adapt the one-mark comparison in [An, §4](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Erdos-137.tex).
The changes are to allow inactive primes through \(k\), give different
weights to different indices, and keep the negative reflection term at
width 13.

For each prime of \(B\) put \(e_p=\max_{0\le i\le m}v_p(M-i)\) and
choose a maximizing index \(i_p\). Call \(p\) active when \(e_p\ge2\).
Set
\[
 A_i=\sum_{p\ \mathrm{active},\ i_p=i} e_p\log p,\qquad
 W=1+\log(m!)+\vartheta(k).
\]
Then \(0\le A_i\le H\) and \(kH-\sum A_i\le W\). Indeed, deleting
the maximal power of each prime leaves a divisor of \(m!\). At each
power \(p^j\), at most \(\lfloor m/p^j\rfloor\) multiples remain.
Every inactive prime is at most \(k\). Also
\(\sum_i\log(M/(M-i))\le km/(2(M-m))<1\).
Since \(\vartheta(k)\le k\log4\) and \(\log(m!)\le kL-k+1\),
\[
 W\le k(L+0.4)+2<0.51kH .                                     \tag{3}
\]
For the first prime estimate, induct on \(k\). At \(k=2h+1\) the
primes from \(h+2\) through \(2h+1\) divide \(\binom{2h+1}h\le4^h\),
and even \(k>2\) reduce to \(k-1\).

### The spectral input

**(R)** is [OpenAI, Theorem 2.1, the contact formula and Lemma 2.4](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex)
over \(\mathbb Q\) for the following single rational mark and order two.
We give the specialization to specify exactly which part is required.

Take the mark \([M:1]\) on frequencies \([1,1/q]\), with \(0<q<1\).
Its mass is \(R=2(1-q)\). Apply the real determinant-one map
\((u,v)\mapsto((u-mv/2)/\sqrt r,\sqrt r\,v)\), \(0<r\le m/4\).
The mark has height at most \(H-\tfrac12\log r\), since
\((M-m/2)^2+r^2\le M^2\). At active \(p\) choose the unimodular rows
\((i_p,1),(1,0)\), with weight \(w_{i_p}e_p\log p\), where
\(3q/2\le w_i\le1/2\). Use weight zero and an integral chart elsewhere.
Writing \(\ell=1-q\), the stability test is
\[
 T=\sum_i w_i A_i\ge R,\qquad 2\max_i w_i A_i\le T+R.
\]
Indeed the mark is distinct from all positive-weight flags. Their
heights are \(h_i=\tfrac12\log(r+(i-m/2)^2/r)\).

In the notation of Lemma 2.4 the active local coordinate is
\(M-i_p=p^{e_p}v\) with \(v\) a unit. In the first two layers, expand
\(p\) as its multiplicative bracket plus the local parameter. The first
coefficient is \(p^{e_p}\partial v+e_p p^{e_p-1}v\), where
\(\partial v\) is integral since the unit and its bracket agree modulo
the parameter. Its valuation is at least \((e_p-1)\log p\).
The isolated lower bound, divided by \(e_p\log p\), is thus
\(\min(w_i/t,1/2,2-w_i/t)\) at reciprocal frequency \(t\).
Earlier slots restrict the kernel, so each isolated bound still applies.
Zero-weight integral rows have nonnegative pivots. Integration in \(dt\)
on \([q,1]\), splitting at \(2w_i/3,2w_i\), gives after the flag cost
\[
 b_i=2w_i-2q+w_i\log(3q/(4w_i^2))-w_i h_i.
\]
This includes any negative contribution at the lower end.

Put \(f(u)=u\log u\). The spectral inequality now gives
\[
 \sum b_i A_i\le RH-\ell\log r+C+F,\qquad
 F=2\sum_{p^j<1/q,\ j\ge1}\log p\,(p^{-j}-q),                  \tag{4}
\]
\[
 C=-2.4\ell-f(q)-f(\ell)
    -\tfrac12\big(f(2)+f(2q)-2f(1+q)\big).
\]
The contact term uses all primes, with overlap \(p^{-j}-q\).
The same-mark cost uses \(\gamma+\log(2\pi)>2.4\), from
\(\gamma\ge\sum_{i=1}^{100}1/i-\log101\) and \(\pi>3.14\).
The rational reflection sign is negative. Its integral in the reciprocal
coordinates is \(-\tfrac12\int_q^1\int_q^1 (t+t')^{-1}dt\,dt'\),
giving the last term of \(C\).

### Width thirteen

Use \(q=0.088,\ r=12/5\). Starting at \(i=0\) the weights through
\(i=6\), in thousandths, are
\[
 132,\ 136,\ 148,\ 163,\ 181,\ 198,\ 206 .
\]
Reflect them about 6. These values approximate the stationary choice
\(w_i^2=(3q/4)\exp(-h_i)\) subject to the lower limit \(3q/2\).
By (3), \(T\ge0.132\cdot0.49kH\) suffices for both stability tests.
Here \(0.075<b_i<0.237\). With \(b_*=\max b_i\), bound the weighted loss by
\[
 H\sum b_i-\sum b_i A_i\le
 b_*(0.001+10\log2+5\log3)+
 \sum_{p=5,7,11,13}\log p\max_{j\bmod p}\sum_{i\equiv j\bmod p} b_i .
\]
The logarithmic replacement of the entries costs less than \(0.001\)
before weighting. The primes 2 and 3 are active and their losses use
\(v_p(12!)\). At the other four primes there is at most one multiple
of \(p^2\) in the interval, so each unassigned multiple costs at most
one copy of \(\log p\). The right side is below \(5.39\).
The [rational comparisons](verify_erdos137_spectral_costs.py) give
\(\sum b_i-R>0.108\) and \(C+F-\ell\log r<-1.10\).
This contradicts (4) since \(43\cdot0.108>5.39-1.10\).
Widths 14 through 16 contain a final block of length 13 and allow
no new prime, so are excluded too.

### Widths at least seventeen

Take \(q=1/(4\sqrt m),\ r=m/4,\ w_i=2q\). By (3),
\(T\ge2q\cdot0.49kH\), more than both \(R\) and \(4qH\). We have
\[
 b_i=q\left(2+\log\frac{9m^2}{4(m^2+4(2i-m)^2)}\right)
 \quad\text{and}\quad 0<b_i<2.82q.
\]
The inequalities \(p^{-j}-q\le q\lfloor1/(qp^j)\rfloor\)
give \(F\le2q\log(\lfloor1/q\rfloor!)\le2\log(1/q)\).
Dropping reflection still gives \(C<-2\) since \(q\le1/16\).
Thus \(C+F-\ell\log r\le\log64+q\log r-2<2.3\), using
\(q\log r\le1/(4e)\). By (4) we must have
\[
 H\left(\sum b_i-R\right)<2.82q W+2.3 .                        \tag{5}
\]
At \(k=17,19\) the logarithm of the product of the displayed fractions
in \(b_i\) exceeds \(0.67,0.86\), respectively. Hence \(\sum b_i-R\)
exceeds \(0.29,0.40\), respectively, and (3) contradicts (5) at \(H>43\).
This covers 18 and 20 through 22 by the same final-block argument.

For \(k\ge23\), concavity of log on the denominators gives
\[
 \frac{\sum b_i}{kq}\ge
 2+\log(9/4)-\log(7/3+8/(3m))>1.91.
\]
Indeed the mean of \((2i-m)^2\) is \(m(m+2)/3\).
For \(23\le k\le40\) and \(41\le k\le511\), respectively,
\(R/(kq)=(8\sqrt{k-1}-2)/k\) is decreasing and below \(1.55,1.25\),
while \(L<3.7,6.24\). Divide (5) by \(kq>1\) and use (3). In each
range \(43(1.91-R/(kq))>2.82(L+0.4+2/k)+2.3\), a contradiction.
For \(k\ge512\), \(kq>5.6\), and dividing by \(Hkq\) contradicts
\(1.91-2/5.6>2.82\cdot0.51+2.3/(43\cdot5.6)\). \(\square\)

## Consequences and the separate block claims

**Corollary 6 (Conditional binomial classification).**
Under (W) and (R), for \(3\le k\le M/2\) there is a simple prime
\(p>k\) in \(\binom Mk\) except at \((50,3)\). In particular the only
powerful values with \(2<k<M-2\) are \(\binom{50}{3}=\binom{50}{47}=140^2\).

*Proof.* Combine Theorem 1 with the (W) route in Propositions 3 and 4
and the (R) route in Theorem 5. In particular (T) need not be imported.
For the second assertion use symmetry. \(\square\)

The strict simple-prime conclusion implies the exclusion of every powerful block
of length at least three. In the exception, 3 is simple in the product.
If \(k>M/2\), a prime in \((M/2,M]\) occurs just once by Bertrand's
postulate (check \(M=3\) directly). For width three alone either (T)
or (W) suffices. Any powerful block has a center in
\(\{2,3,49\}\), and 3 is simple in all three products. This excludes
individually powerful triples in #364 and, by the
[square-successor equivalence](ERDOS_366_EVEN_POWERS.md#the-square-successor-equivalence),
excludes the square successors in #366. Nonsquare successors remain separate.

Two other external routes concern only existence in #137.

* [An, Theorem 1](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Erdos-137.tex)
  covers all \(a\ge1,\ k\ge3\). The [written-proof review](https://erdosproblems.ai/wiki/problems/diophantine_problems/E0137/claims/evidence/verify/whole_claim)
  and its [spectral follow-up](https://erdosproblems.ai/wiki/problems/diophantine_problems/E0137/claims/evidence/verify/spectral_estimates)
  retain external premises. Theorem 2 of that paper also supplies
  the first list in (T), sufficient for width three.
* At commit 440bfff66c97b0fa8dfd8b6299a359ba4e201a54 the
  [final Lean declarations](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Lean/src/UpFinalSolution.lean)
  and [explicit restatement](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Lean/Audit.lean)
  use the product over \(n<x\le n+k\) for natural \(n\), including zero.
  This matches \(a=n+1\). The
  [author's record](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Lean/AUDIT.md)
  reports only the three standard axioms and a kernel replay for the
  113 final modules against their imports. The build used cached
  dependencies. No local or independent rebuild is claimed here.

These routes share mathematical inputs. Neither the statement for
ordinary products nor the reported Lean build certifies the stronger
prime restriction used in Corollary 6.

## Exact calculations

From the repository root, using GCC 13.3.0 and Python 3, run

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra -Werror research/arithmetic/verify_erdos137_large_primes.cpp -o /tmp/large137
/tmp/large137
python3 research/arithmetic/verify_erdos137_spectral_costs.py
~~~

The C++ run gave the following counts, with multiplicity across
residues and representations.

~~~text
low_starts 4..67108863 exceptions (50,3)
modulus 41580 uncovered 1080 above_63 494 max_bits 83
candidates 9464739068 past_41 119556262 largest_direct_prime 130841 rough 1621
~~~

The Python code bounds logarithms by reducing to \(1\le t\le2\) and
using the odd series for \(2\operatorname{arctanh}((t-1)/(t+1))\)
through degree 23 with a geometric remainder. It checks the coefficient
ceilings, the strict margins and the endpoint comparisons. Neither
calculation verifies the external spectral results.
