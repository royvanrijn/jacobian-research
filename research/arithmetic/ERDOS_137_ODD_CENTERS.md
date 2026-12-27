# Powerful products in Erdős #137 and the odd center at width three

For \(n\ge0\), \(k\ge3\), put \(M=n+k\). We ask whether the product of
\(n+1,\ldots,M\) can be powerful. At width three put \(N=M-1\).
The distinction from #364 is confined to the prime 2. This gives a way to
search both odd residue classes using the **upper** neighbor, even when
that neighbor is not powerful.

The height estimates below use the December 14 manuscript
[OpenAI, *The Erdős–Mollin–Walsh conjecture and gaps in powerful progressions*](sources/openai-powerful-progressions-2026-12-14.pdf)
at [release d8a83e95](https://github.com/openai/math/commit/d8a83e95f2784780115951f4e26343f0de305676).
They are conditional here. The theorem statements and their specializations
were checked. The spectral estimates were not independently verified.
OpenAI's step-one and step-two search programs were rerun unmodified here
and reproduced every recorded output ([replay record](erdos366/openai-replay.txt));
no independent implementation of those searches exists here. The [Lean guide](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md)
does not cover the progression results. The lattice argument below is
elementary and works with any supplied finite bounds.

## What the progression estimates give

Put \(P(m)=\prod_{p\parallel m}p\), so powerfulness means \(P(m)=1\),
including \(m=1\). For \(N\ge2\), let \(\chi=5/3-\sqrt{5/2}>0\).
[Theorem 1.2(ii)](sources/openai-powerful-progressions-2026-12-14.pdf#page=1)
gives two different bounds
\[
 N^\chi < 1173 P(N-1)P(N)P(N+1),\qquad
 N^\chi < 2345 P(N)P(N^2-1).
\]
Since \(\gcd(N,N^2-1)=1\), the second product is \(P(N^3-N)\).
A powerful width-three product therefore requires
\[
 N<2345^{1/\chi}<2.54\cdot10^{39}.
\]

[Theorem 1.1](sources/openai-powerful-progressions-2026-12-14.pdf#page=1)
excludes three individually powerful terms \(N-d,N,N+d\) with \(N>d>0\)
and \(d=1,2\). This would settle #364 and exclude even centers in #137,
since for even \(N\) the terms of step one are pairwise coprime. This
exclusion uses the paper's finite computation. The two height inequalities
above do not require that computation.

For odd \(N\) the neighbors have gcd 2, one with valuation one and the other
divisible by four. Thus \(P(N^3-N)=1\) if and only if all three entries
in the relevant row are powerful.

| Center | Center test | Upper test | Lower test |
|---|---|---|---|
| \(N\equiv1\bmod4\) | \(N\) | \((N+1)/2\) | \(N-1\) |
| \(N\equiv3\bmod4\) | \(N\) | \(N+1\) | \((N-1)/2\) |

Indeed each odd prime occurs in at most one entry of the original block,
and the block has 2-adic valuation at least three. In either row the first
product of simple primes in Theorem 1.2(ii) equals 2 and the second equals 1.

### A separate Lean submission for step one

At revision d1344db5b7ea267daa381975388b9969ba17aa5e of dawncx0825's
JSP-000300-Lean, [the final declaration](https://github.com/dawncx0825/JSP-000300-Lean/blob/d1344db5b7ea267daa381975388b9969ba17aa5e/relative/Solution.lean)
excludes every natural start \(n\) for which \(n,n+1,n+2\) are
powerful. The [definitions](https://github.com/dawncx0825/JSP-000300-Lean/blob/d1344db5b7ea267daa381975388b9969ba17aa5e/JSP300/Basic.lean)
and [restatement](https://github.com/dawncx0825/JSP-000300-Lean/blob/d1344db5b7ea267daa381975388b9969ba17aa5e/tests/Statement.lean)
use divisibility by \(p^2\) at each prime of an entry. Zero causes no
extra case since the triple starting at zero contains 2. The author's
[axiom log](https://github.com/dawncx0825/JSP-000300-Lean/blob/d1344db5b7ea267daa381975388b9969ba17aa5e/logs/statement-live.log)
lists only propext, Classical.choice and Quot.sound for both declarations.
These files were read here. The full import graph was not rebuilt here.
The [submission](https://github.com/TheJustinSunPrize/awards/pull/5839)
credits OpenAI's mathematical argument. The two routes share that argument.

Assume the validity of this Lean submission. Set \(n=N-1\) for \(N\ge2\).
This gives exactly the individual step-one exclusion. For even \(N\)
the entries are pairwise coprime, so a powerful product would make each
entry powerful. Thus this hypothesis can replace the use of Theorem 1.1
at step one in the [square-successor argument](ERDOS_366_EVEN_POWERS.md#square-successors).
It supplies neither step two nor the separate estimates on odd centers.

Under either step-one exclusion, the [base-two order sweep and each
admissible Pell field's index sweep](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#prime-orders-for-the-pell-traces)
are unbounded. Stabilization of either product would yield an individually
powerful triple by its order criterion. A bounded nondecreasing product
of positive integers would stabilize. This implication gives no rate of
growth. The [unconditional comparison](ERDOS_366_NAM_BOUND.md#consequences-for-the-sweeps)
excludes base two and every nonfundamental Pell index. Existence at
fundamental traces remains open.

### The weighted restriction

Write \(N=r^2s^3\) with \(s\) squarefree, taking in \(s\) exactly the primes
of odd valuation. Each has valuation at least three. No coprimality
of \(r,s\) is required. In [Definition 15.2 and Theorem 15.3](sources/openai-powerful-progressions-2026-12-14.pdf#page=159)
take \(D=1\), \(b=\sqrt3\). Then \(N>D\), the pair is coprime, \(R=7/\sqrt3\),
and \(A=A_0=2-19/(6\sqrt3)>0\). The odd column gives \(C_2=15.625\).
Since \(P(N)=P(N^2-1)=1\), the entire right side is this constant. With
\(T(N)=\prod_{p^3\mid N}p\) and \(E_+(N)=\prod_{p^m\parallel N,\ m\ge4}p^{m-3}\),
we obtain
\[
 s^{6.09}\le Ns^{3.09}\le
 W_*(N)=N T(N)^{3.09}E_+(N)^{1.801}<\exp(15.625/A_0).
\]
Thus **\(s\le3{,}080{,}844\)**. This bounds a parameter. Even \(s=1\)
leaves many possible \(r\) under these size inequalities. The cutoff follows
from \(6.09 A_0\log(3080845)>15.625\).

### Arbitrary widths

For a powerful block every prime simple in an individual term is \(<k\).
The [disjoint triples estimate](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#erdős-137-with-growing-width)
uses only counting and gives \(\prod_{m=n+1}^M P(m)\le(256k)^k\).
Of the first \(j=\lfloor k/3\rfloor\) disjoint triples, one with center
\(t\ge M-k+2\) has
\[
 P(t-1)P(t)P(t+1)\le(256k)^{k/j}\le2^{45}k^3.
\]
Here \(k/j\le3+2/j\le5\) and \(k\le5^j\).
The **first** inequality of Theorem 1.2(ii) now yields
\[
 M< k-2+(1173\cdot2^{45}k^3)^{1/\chi}.
\]
This polynomial estimate alone gives no upper bound for \(k\).
One can intersect it with the [existing width-independent cutoff](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#a-sharper-explicit-cutoff-in-every-width)
and the [exclusion through \(M=10^{19}\)](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth).
Using (15.21) at all centers gives [a smaller conditional cutoff](ERDOS_137_EXPLICIT_WIDTH.md). The existence question remains open here.

## Two lattices for the upper test

**Proposition (Odd centers with a powerful upper odd part).**
Fix an odd squarefree \(s\) and an integer upper bound \(H\).
The following finite search recovers exactly the odd powerful centers
\(1<N\le H\) with squarefree parameter \(s\) and the upper test in the table,
allowing repetitions. The lower test is still required.

[Proposition 16.1 and Lemma 16.3](sources/openai-powerful-progressions-2026-12-14.pdf#page=174)
use \(4\mid N\) at step one. In particular their factorization starts with
an odd \(N+1\). For an odd center a direct parity change fails at 2 in
the coprimality argument for the ideals. We adapt the shortest-vector
construction of §16.1. Dividing by 2 inside the quadratic field when
\(s\equiv3\bmod4\) gives trace one. One additional ideal of index at
most two then handles the possible simple factor of 2 in the norm.

Write \(N=sh^2\), where \(h=rs\) is odd. Put \(\omega=\sqrt{-s}\),
\(\delta=1\) for \(s\equiv1\bmod4\) and \(\delta=2\) otherwise. Use
\[
 \theta=\begin{cases}\omega&\delta=1,\\(1+\omega)/2&\delta=2,\end{cases}
 \quad O=\mathbb Z+\mathbb Z\theta,\quad
 \alpha=(1+h\omega)/\delta,\quad m=\operatorname{Nm}(\alpha)=(N+1)/\delta^2.
\]
This is a ring since in the second case \(\theta^2=\theta-(s+1)/4\).
The functional \(\ell=\operatorname{Re}\) for \(\delta=1\) and
\(\ell=\operatorname{Tr}\) for \(\delta=2\) takes integral values on \(O\),
with \(\ell(\alpha)=1\). In the first case \(v_2(m)=1\). In the second,
division by 4 can leave any nonnegative valuation. Put
\(\rho=2\) if \(v_2(m)=1\), and \(\rho=1\) otherwise. In both cases the
upper test says exactly that \(C=m/\rho\) is powerful.

### The enumeration

Before knowing \(h\), try \(\rho=1,2\) and every ideal \(R\) of index
\(\rho\) with \(R\bar R=\rho O\). For index two it suffices to test
the three preimages of lines in \(O/2O\) for closure under \(\theta\)
and the indicated product equality. For index one take \(O\).
Try the ideals \(J=\mathbb Za+\mathbb Z(x+\theta)\) with
\[
 1\le a,\qquad 3\delta^2a^2\le4s,\qquad
 |x+\operatorname{Re}\theta|\le a/2,\qquad J\bar J=aO.
\]
Here \(a,x\) are integers. Test closure under \(\theta\) directly.
For each choice form the two integral lattices
\[
 U=\bar R J^3,\qquad V=R\bar J^2,\qquad
 q_U(u)=\frac{\operatorname{Nm}(u)}{\rho a^3},\quad
 q_V(v)=\frac{\operatorname{Nm}(v)}{\rho a^2}.
\]
The two forms are integral on their lattices by multiplication with
the conjugate ideal. Enumerate nonzero vectors \(u\in U,v\in V\) with
\[
 \rho\delta^2 q_U(u)^2 q_V(v)^3\le H+1,\qquad
 \ell(\gamma)=1,\qquad \gamma=\frac{u^2v^3}{\rho^2a^6}.
\]
These are finite norm ranges since both forms are positive definite
and their nonzero values are at least one. At least one normalized norm
is at most \(((H+1)/(\rho\delta^2))^{1/5}\), the short-vector test of §16.2.

Indeed \(U^2V^3=\rho^2 a^6 R\), so \(\gamma\in R\subset O\). The linear
condition recovers \(\gamma=(1+h\omega)/\delta\) with integral \(h\).
Keep only odd \(h\) divisible by \(s\), \(N=sh^2>1\), and the prescribed
choice of \(\rho\) from \(m=\operatorname{Nm}(\gamma)\). Then
\(m=\rho q_U(u)^2 q_V(v)^3\), so \(C\) is powerful and \(N\le H\).
The divisibility \(s\mid h\) makes \(N\) powerful with the right parameter.
This proves soundness.

### Why every eligible center occurs

Factor \(C=D^2 E^3\) with positive integers \(D,E\), and write
\(K_b=(b,\alpha)\) for \(b\mid m\). For \(b\mid C\) we have
\(\gcd(b,\operatorname{Tr}\alpha)=1\), since \(C\) is odd when
\(\delta=1\) and the trace is one otherwise. Consequently
\[
 K_b\bar K_b=bO,\qquad K_bK_c=K_{bc}\quad(bc\mid C).
\]
For the first identity the product lies in \(bO\) and contains \(b^2\)
and \(b\operatorname{Tr}\alpha\). For the second it lies in \(K_{bc}\)
and contains \(bc,b\alpha,\alpha^2\). Use
\(\alpha^2=(\operatorname{Tr}\alpha)\alpha-m\) to recover \(\alpha\).
Take \(R=K_\rho\). When \(\rho=2\), \(R\bar R\subset2O\) contains
\(4,m\) with gcd two. Also \(RK_C=\alpha O\) since
\(\rho C=m\), \(\gcd(\rho,C)=1\), and the product contains both
\(\rho\alpha\) and \(C\alpha\). For any ideal \(B\) with
\(B\bar B=bO\), its index is \(b\). In the basis \(1,\theta\) the
\(\theta\)-coefficients of \(u\bar v\) for \(u,v\in B\) are signed
determinants, generating precisely \([O:B]\mathbb Z\).

Let \(X=K_D,\ Y=K_E,\ L=XY,\ w=DE\), so
\(\alpha O=RX^2Y^3\), \(L\bar L=wO\). For a shortest nonzero \(z\in L\)
put \(J=z\bar L/w,\ a=\operatorname{Nm}(z)/w\).
Then \(J\subset O,\ LJ=zO,\ J\bar J=aO\). It cannot be contained
in \(bO\) for any integer \(b>1\), as this gives \(z/b\in L\).
Thus the \(\theta\)-coordinates in \(J\) generate \(\mathbb Z\).
A common divisor would also divide all constant coordinates by closure
under \(\theta\). The index gives the basis \(a,x+\theta\), after reducing
the real part modulo \(a\). Writing \(x+\theta=z\bar y/w\) for \(y\in L\)
gives \(\operatorname{Nm}(x+\theta)=a\operatorname{Nm}(y)/w\ge a^2\).
Comparison with \(a^2/4+s/\delta^2\) gives the claimed range of \(a\).

Finally take
\[
 u=\rho z^3/\alpha,\qquad v=\bar z^2\alpha/w^2 .
\]
Then \(uO=\bar R XJ^3\) and \(vO=RY\bar J^2\) by the displayed ideal
identities, using \(R^{-1}=\bar R/\rho\) and \(\bar J=\bar z L/w\).
These give the required lattice memberships. Direct multiplication
gives \(u^2v^3=\rho^2a^6\alpha\), including the unit, proving completeness.

### Checks and remaining computation

For example \(N=49,675,12167\) have \((s,h)=(1,7),(3,15),(23,23)\).
They give \((\delta,\rho,C)=(1,2,25),(2,1,169),(2,2,1521)\).
All three pass the upper test. Each fails the lower test since
\(48,337,6083\), respectively, have simple factors \(3,337,7\).
The last example illustrates why one must allow \(\rho=2\) even
in the trace-one ring. For a nontrivial cube in the norm, take
\(N=1431125=5\cdot535^2\). Then \(C=(N+1)/2=3^2\cdot43^3\)
and \(N-1=4\cdot357781\) has simple prime \(357781\).

For a finite search under the height inputs one may use
\(H=254\cdot10^{37}-1\) and the stated bound on \(s\). The full weight
restricts the enumeration further, to \(Ns^3<5\cdot2^{129}\). The
[odd nonsquare centers](ERDOS_366_EVEN_POWERS.md#odd-nonsquare-centers)
section gives an exhaustive implementation at that height with a
certified lower-neighbor witness for each survivor.
The [unconditional height](ERDOS_366_NAM_BOUND.md#width-three)
\(N<2^{228}\) leaves the range above this weighted search open.
The step-two tables test \(N+2\) and do not supply this list.

The [square and cube-full center exclusion](ERDOS_366_EVEN_POWERS.md#the-square-successor-equivalence)
now removes \(s=1\) and every cube-full \(N\) under Theorems 1.2(ii) and
15.3. The remaining odd centers require both a valuation exactly two
and an odd valuation at least three. They are exactly the remaining odd
centers in the square-successor case of #366.

Run `python3 research/arithmetic/verify_family385.py` at the repository root.
The exact rational log bounds described in the [#939 note](ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md#the-sharper-summand-estimate)
and integer square roots at scale \(10^{16}\) certify both numerical
cutoffs, using lower bounds on \(\chi,A_0\).

For a small forward test the checker uses \(H=2{,}000{,}000\). It tries
all positive odd squarefree \(s\) with \(s^3\le H\) and constructs the
lattices without using known centers. For a generating list, the gcd
of its two-row minors gives the lattice index by integer elimination.
Closure under \(\theta\) is equivalent to unchanged index on multiplying
by \(O\). For the vector loops the checker uses a triangular basis
\((l,0),(u,v)\) in coordinates on \(1,\theta\). The gcd \(v>0\) of
the second coordinates and a Bézout combination give the second vector.
The index divided by \(v\) gives \(l\). For each row \(y=jv\) we need
only \(x\equiv ju\bmod l\) in the interval given by
\[
 \delta^2\operatorname{Nm}(x+y\theta)
 =(\delta x+(\delta-1)y)^2+sy^2.
\]
The two normalized norm limits are the square and cube roots of
\((H+1)/(\rho\delta^2)\), respectively. The checker imposes the joint
product bound before reconstruction. This direct loop is for small tests.

Independently the checker generates every \(a^2b^3\le H+1\) and applies
the table. Both methods return exactly
\[
 49,\ 675,\ 1681,\ 12167,\ 57121,\ 1431125,\ 1940449
\]
for the center and upper tests. All seven fail the lower test.
This comparison checks the new search on a range already covered
by the all-width exclusion. It does not extend that exclusion.
