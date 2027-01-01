# Quantitative rank stability for almost every moving prime

For the curve \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\), fix the
auxiliary primes first. The moving prime \(q\) determines which of
them we keep. Write \(A=E^{(-q)}\) and sample uniformly from
\[
 \mathcal Q_-=\{q\nmid862:\ q\ \text{prime},\ q\equiv3\bmod4,\
                 x^3-x-8\ \text{irreducible modulo }q\}
\]
up to \(X\), or in \((X,2X]\). Each sample has size
\(N\sim X/(6\log X)\). Unmarked logarithms are natural.

In the ranges proved below, the largest fully qualifying
subpool among \(M\) primes has size
\[
                 2\log_2 M-2\log_2\log_2 M+O(1)
\]
outside a set of relative size \(o(1)\). We give two consecutive
possible sizes and a bound on the exceptions. Testing a pair of
candidate subpools costs only their required edges, even when
the whole graph has far more possible values than there are primes.

Here are three choices. Each row gives the degree of a field over
which \(A\) has rank zero, with the exact two-primary order in (1).
The first two use prefixes of fixed infinite sequences. In the last
row one can use consecutive blocks of a single sequence, with much
larger allowed primes.

| Choice | Upper bound on \(\max_i\log_2 p_i\) | Field degree up to constant factors |
|---|---:|---:|
| Dedekind GRH | \(O(M^2)\) | \(2^{\sqrt{(\log_2 X)/2}}\) |
| Unconditional prefix | \(2^{O(M^2)}\) | \(\log\log X/(\log\log\log X)^2\) |
| Unconditional block for the cutoff | \(2^{O(M^2)}\) | \(2^{\sqrt{\log_2 X}}\) |

The parameter \(X\) bounds the moving prime in the cumulative
sample. Twist conductors and field discriminants can be larger.
The last row is an existence result for specially
chosen pools. Mere prior choice with no size or distribution
condition would allow [counterexamples](#why-prior-choice-alone-is-insufficient).

## From subpools to fields

Use the [pool conditions of the arithmetic interlace law](ARITHMETIC_INTERLACE.md#one-matrix-for-the-whole-family).
The \(p_i\) are distinct primes \(1\bmod4\) with \((p_i/431)=-1\),
pairwise nonadjacent in the original Selmer graph. On every even
support the reference first Cassels–Tate form in the marked basis
restricts entrywise to the pair forms (zero offsets). Write
\(P_T=\prod_{i\in T}p_i\). A set \(S\) fully qualifies if for every
even \(T\subseteq S\), including the empty set,
\[
 \operatorname{rank}A^{(P_T)}(\mathbb Q)=0,\qquad
 \mathrm{Sha}(A^{(P_T)}/\mathbb Q)[2^\infty]
             \simeq(\mathbb Z/2)^{|T|}.
\]
In a **new** graph join \(i,j\) if their pair qualifies. By
Theorem 1 of the interlace law, full qualification is equivalent
to being a clique. Necessity uses the pairs. For sufficiency, a
complete graph on \(2a\) vertices has \((2a-1)!!\) perfect matchings,
an odd number, with one empty matching. No test on an odd support
is required.

For every such \(S\) of size \(s\ge2\) and \(i_0\in S\), put
\(K_S=\mathbb Q(\sqrt{p_{i_0}p_i}:i\in S\setminus\{i_0\})\).
[Theorem 5 of the interlace law](ARITHMETIC_INTERLACE.md#passing-to-the-field-of-even-products)
gives
\[
 \boxed{\quad [K_S:\mathbb Q]=2^{s-1},\qquad
 \operatorname{rank} A(K_S)=0,\qquad
 |\mathrm{Sha}(A/K_S)[2^\infty]|=2^{s\,2^{s-1}} .\quad}        \tag{1}
\]
Indeed the rational twists account for \(s2^{s-2}\) bits and the
local terms contribute as many again. This holds also down any
chain of qualifying subpools of sizes at least two. There is no
claim about the odd part or about the maximum degree with rank
zero alone. For comparison, [Mazur–Rubin, Theorem 1.13](https://arxiv.org/pdf/0904.3709)
gives a curve with equal ranks for a given cyclic extension of
prime degree. The [infinite tower at 431](../arithmetic/HECKE_RANK_DICHOTOMY.md#statements)
allows an individual list for all but at most one base in its
family for a fixed nonsquare residue. Here the pool precedes
the sampled twist and we select a subpool afterwards.

## A two-point window from local tests

Let \(L=\log_2 M\), \(b_r=\binom r2\), and define
\[
 \mu_r=\binom Mr2^{-b_r},\qquad
 k=\max\{1\le r\le M:\mu_r\ge\sqrt{M/L}\},\qquad B=2b_k.
\]
We work as \(M\to\infty\). Let \(W(q)\) be the largest qualifying
size. For a specified \(S\) let \(I_S\) indicate a clique.

**Theorem 1 (Two consecutive sizes).**
Suppose the following tests have relative errors at most
\(0\le\delta\le1/2\), uniformly in the chosen sets.
\[
 \begin{aligned}
 \mathbb E I_S&=2^{-b_r}(1+O_*(\delta))
                      &&(r=|S|\in\{k,k+2\}),\\
 \mathbb E I_S I_T&=2^{-B+b_j}(1+O_*(\delta))
                      &&(|S|=|T|=k,\ j=|S\cap T|).
 \end{aligned}                                                    \tag{2}
\]
Here \(O_*(\delta)\) has absolute value at most \(\delta\).
Then
\[
 \Pr(W\notin\{k,k+1\})\ll\sqrt{L/M}+\delta,\qquad
 k=2L-2\log_2 L+O(1).                                             \tag{3}
\]
Off this exceptional set (1) holds in particular with \(s=k\),
giving degree \(\asymp M^2/L^2\). For any fixed sequence of pools
one may take the prime limit first and then let \(M\) grow.

**Proof.** This uses the overlap calculation of
[Bollobás–Erdős, §2, (4)–(7)](https://combinatorica.hu/~p_erdos/1976-05.pdf#page=3)
for independent edges of probability \(1/2\). We give the estimates
because the prime sample need only satisfy (2).

The ratios \(\mu_{r+1}/\mu_r=(M-r)2^{-r}/(r+1)\) decrease.
For \(r=2L-2\log_2 L+c\) with \(c\) bounded, Stirling gives
\[
 r^{-1}\log_2\mu_r
 = L-\log_2 r+\log_2 e-(r-1)/2+o(1)
 = \log_2 e-(1+c)/2+o(1).
\]
The threshold has logarithm divided by \(r\) tending to \(1/4\),
so two fixed choices of bounds on \(c\) bracket \(k\). The ratio at
\(k+1\) is \(O(L/M)\), whence \(\mu_{k+2}\ll\sqrt{L/M}\).
The first moment excludes cliques of size at least \(k+2\) up to
this error.

Write \(Z=\sum_{|S|=k} I_S\) and
\(h_j=\binom kj\binom{M-k}{k-j}/\binom Mk\).
Summing (2) over **ordered** pairs and using the first moment gives
\[
 \frac{\operatorname{Var}Z}{(\mathbb EZ)^2}
 \le \frac{1+\delta}{(1-\delta)^2}
       \left(1+\sum_{j=2}^k h_j(2^{b_j}-1)\right)-1.              \tag{4}
\]
The terms for \(j=0,1\) need no independence assertion on primes.
For \(2\le j\le k/2\), the chance of containing a given \(j\)-set
is at most \((k/M)^j\), so
\(h_j2^{b_j}\le(k^2/M)^j2^{b_j}\). The \(j=2\) term is
\(O(k^4/M^2)\). On \(3\le j\le\lfloor k/2\rfloor\) the log of the
bound is convex, hence largest at an endpoint, where the bounds
are \(O(k^6/M^3)\) and \(2^{-L^2/2+O(L\log L)}\). For the other end
put \(d=k-j\). Then
\[
 h_{k-d}2^{b_{k-d}}
 =\mu_k^{-1}\binom kd\binom{M-k}d 2^{-kd+d(d+1)/2}
 \le\mu_k^{-1}\left(kM2^{-3k/4+1/2}\right)^d
 \quad(0\le d\le k/2).
\]
The base is \(M^{-1/2+o(1)}\). Thus (4) is
\(O(\delta+k^4/M^2+\mu_k^{-1})\), also bounding \(\Pr(Z=0)\).
This proves (3). The iterated assertion follows from the fixed-pool
law. In particular no rate uniform in unbounded heights is used there.

## Direct prime counts

For any given pool put
\[
 H=\max_i\log p_i,\quad n=24\cdot4^{2k},\quad
 R=\log(862n)+2kH,\quad U=n(R+\log n).
\]
In (2) we can take \(\delta=C2^B\epsilon\) when this is at most
\(1/2\), with absolute \(C,c>0\) and
\[
 \begin{array}{ll}
 \epsilon=\exp(-c\log X/U)+\exp(-c\sqrt{(\log X)/n})
       &(\log X\ge CU),\\[2mm]
 \epsilon=n\log(2X)(R+\log(2X))/\sqrt X
       &(\text{Dedekind GRH}).
 \end{array}                                                       \tag{5}
\]
Indeed use the [signed specialization](THETA_THREE_CYCLES.md#the-joint-distribution)
of [the finite counts (20)–(21)](THETA_INTERVALS.md#finite-counts-for-a-given-pool)
on **just** the vertices involved. On \(v\) vertices each nonempty
parity of edges has mean \(O(\epsilon)\) on the sample, using degree
\(24\cdot4^v\) and log root discriminant at most
\(\log(862\cdot4^v\cdot24)+vH\). The commutator changing its sign
preserves the abelian data, so a close exceptional term cancels.
The sample denominator comes from the fixed residual field with
\(\sqrt{-1}\) adjoined. Pool primes are never eligible.

An all-ones test on \(b\) distinct edges has constant Fourier term
\(2^{-b}\) and sum of absolute nonconstant coefficients \(1-2^{-b}\),
by expanding the product of the edge indicators. Thus the **absolute**
error is \(O(\epsilon)\). For a pair of cliques
\(v=2k-j,\ b=B-b_j\). The edges across the two differences are free.
For example, two four-sets meeting in a pair prescribe eleven edges
on six vertices, leaving four free. Their joint model mass is
\(2^{-11}\), twice the product of their individual masses.
A single \((k+2)\)-clique also has \(v\le2k,\ b\le B\) for \(k\ge6\).
This gives (5). Summation in (4) retains the relative error, with
no further factor for the number of placements. For example
\[
                \log X\ge C'(Uk^2+nk^4)                         \tag{6}
\]
suffices unconditionally for \(\delta\le2^{-k}\) for large \(C'\).
Neither \(4^M\) nor \(2^{\binom M2}\) occurs in this test.

## Prefix ranges

**Theorem 2 (Fixed sequences).**
There are nested zero-offset pools giving the following ranges.
In each case (3) holds with exceptional proportion \(O(\sqrt{L/M})\).

* On Dedekind GRH take \(H=O(M^2)\),
  \(t=\sqrt{(\log_2 X)/2}\) and
  \[
                   M=\lfloor t\,2^{t/2-20}\rfloor .              \tag{7}
  \]
  Then \(s=k=t+O(1)\) works in (1), with exceptional proportion
  \(O(2^{-t/4})\).
* Unconditionally one may take \(H\le 2^{O(M^2)}\) and any
  \(M\to\infty\) with \(M\le c_1\sqrt{\log\log X}\) for a sufficiently
  small absolute \(c_1>0\). At the upper end take the integer part,
  giving the second degree in the table.

**Proof.** The short primes on GRH are supplied by
[Theorem 4, height argument](ARITHMETIC_INTERLACE.md#growing-pools-in-one-prime-limit).
For (7), \(L=t/2+\log_2 t-20+o(1)\), so \(k=t+O(1)\).
In fact \(k<t-20\) for large \(t\). At \(r=\lceil t-20\rceil\),
\(\mu_r^{1/r}\le(eM/r)2^{-(r-1)/2}<1\) and the ratios decrease
below one. Thus by (5)
\[
 \log_2(C2^B\epsilon)
 \le k(k-1)+4k+t+O(\log t)-t^2\le-k,
\]
using \(\log_2(R+\log(2X))\le t+O(\log t)\).
In this range even the support of the prime sample, of size at most
\(2X\), has mass at most \(2X\,2^{-\binom M2}=o(1)\) under the
uniform labelled graph law.

For the unconditional height use Lemma 3 below without any test
primes, with fixed accuracy. Writing \(P_j=p_1\cdots p_j\),
it gives
\[
 \log(862P_{j+1})\le 2^{O(j+1)}\log(862P_j)
 \quad\Longrightarrow\quad \log(862P_M)\le2^{O(M^2)}.
\]
Now \(n=M^{8+o(1)}\) and the right side of (6) is at most
\(2^{O(M^2)}\). This proves the prefix assertion. For comparison,
the earlier \(2^{O(M^3)}\) bound for \(\log P_M\) alone would
give the same argument through \(c(\log\log X)^{1/3}\).

## Building a pool one prime at a time

We need two features of the construction. First, the height cost
of **one parity** of all the insertion tests is much smaller than
the cost of their joint field. Second, we can test the pairing
changes at a few specified moving primes while making the insertion.

For distinct pool labels write \(C_{i\ell}\) for the reference pair
entry (on \(E^{(p_ip_\ell)}\)) and \(D_{i\ell}(q)\) for its change
on twisting by \(-q\). Thus the graph bit is
\(C_{i\ell}+D_{i\ell}(q)\) over \(\mathbb F_2\). The reference bit
need not be known when choosing the primes.

**Lemma 3 (A simultaneous insertion).**
Start with \(j\) primes constructed as below, \(P_0=1\). Given
integers \(r\ge0,\ a\ge1\) and \(X\ge 3\), we can sample the next
prime \(v\) from a nonempty finite set with
\[
 \log v\le 2^{C(j+r+1)}(a+1)^2
            \big(\log(862P_j)+r\log(2X)\big) .                  \tag{8}
\]
Every choice continues a zero-offset pool on all supports. For
**any** list \(Q\) of at most \(r\) distinct members of
\(\mathcal Q_-\) up to \(2X\), the \(j|Q|\) bits
\((D_{iv}(q))_{i\le j,\,q\in Q}\) have total variation distance at
most \(2^{-a}\) from independent fair bits. The sampling rule is
the same for every such list. The assertion holds after every
history of the construction.

### The local tests

Require \(v\equiv1\bmod8,\ v\equiv13\bmod431\), quadratic splitting
at every old prime, and zero Selmer adjacency to every old vertex.
Call this preliminary condition \(\mathcal B\). It has a nonempty
Frobenius locus. The congruences give a residual transposition,
the old square roots can be fixed by reciprocity and the Chinese
remainder theorem, and the vertex evaluations over the residual
field \(F=\mathbb Q(E[2])\) are unrestricted after cyclotomic base
change by [simultaneous evaluation](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
Write \(V=E[2]\), \(e\) for its binary Weil pairing, \(x_i\) for
the marked vertex cocycles, \(\chi_d\) for the quadratic character
of \(d\) in additive notation, and \(\sigma\) for Frobenius at \(v\).

On \(\mathcal B\) use the
[third-vertex insertion proof](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing).
There are \(3\binom j2\) binary tests to set to zero.

* For each old pair \(i,\ell\), insertion of \(v\) changes the
  pairing by a constant plus
  \(\gamma_{i\ell}(\sigma)+e(w_i,x_\ell(\sigma))\), where
  \(d\gamma_{i\ell}=x_i\cup_e x_\ell\) and
  \((\sigma-1)w_i=x_i(\sigma)\). The latter equation is soluble by
  the zero row, and the ambiguity pairs to zero. This is the
  [row comparison, Lemma 8.2](../../unpublished/universal-binary-codes/main.tex)
  with a fixed comparison vertex. The ratio character splits at
  the old places because only local squareclasses matter there.
  Use primitives unramified outside \(2,431\) and the old primes.
* For every ordered old pair \(\ell,i\), the effect of inserting
  \(p_\ell\) on \(i,v\) is the class of \(b_{\ell,i}(\sigma)\)
  in the line \(V/(\sigma-1)V\), identified with \(\mathbb F_2\).
  The induced Selmer lift of \(x_i\) over the quadratic field of
  \(p_\ell\) gives \(db_{\ell,i}=\chi_{p_\ell}\cup x_i\).
  The local correction at \(v\) vanishes since \(p_\ell\) is
  square there.

These tests cover all three positions of the new vertex. The
insertion lemma makes each change independent of the other
vertices present, hence zero tests suffice inductively.

For each \(q\in Q\) there is the further test
\[
 D_{iv}(q)=
 [u_{q,i}(\sigma)+\chi_{-q}(\sigma)\sigma w_i]
            \ \text{in } V/(\sigma-1)V,\qquad
 du_{q,i}=\chi_{-q}\cup x_i .                                    \tag{9}
\]
Here is the signed version of
[the induced lift calculation (18)–(19)](THETA_INTERVALS.md#keeping-a-constant-density-of-moving-primes).
The singleton twist by \(p_i\) and its twist by \(-q\) have the
same Selmer line by the [signed local conditions](THETA_THREE_CYCLES.md#the-local-conditions).
Both alternating forms vanish on it. The [left kernel argument](ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing)
for the sum pairing therefore supplies a global induced Selmer lift
\((x_i,0)+\Delta u_{q,i}\), with \(\Delta\) the diagonal. When the
base is twisted further by \(v\), use this global cocycle against
\(x_v\). At two and at \(p_i\) the added factor is square. At 431
the quadratic extension of \(-q\) is unramified nonsplit and makes
this unit square. At infinity \(v>0\), and at \(q\) the local
cohomology on \(V\) vanishes. The other good odd places away from
\(v\) use unramified conditions. At \(v\) subtract the coboundary of
\((w_i,0)\), leaving the diagonal unramified class in (9). Its
pairing with the transverse generator \(x_v\) identifies the
quotient line with a bit. This works also for nonsplit \(v\) in
the field of \(-q\). All the lifts are unramified outside
\(2,431\), the old primes and the respective twisting primes.

### One parity and its prime count

Fix any nonempty mask on the \(h=3\binom j2+j|Q|\) tests including
(9). Retain \(F\), the cyclotomic field of modulus \(8\cdot431\),
the old square roots, the characters of the \(-q\)'s and the \(j\)
cocycles. In addition retain **one bit** (the masked sum of the
primitives) and **one vector** in \(V\) (the masked sum of all the
\(b\)'s and \(u\)'s). This suffices since the projection to the
quotient line at \(\sigma\) is common to all the vector tests.
The coboundary formulas express each sum on a product from the two
values and the retained data, giving a finite Galois quotient.
The test on \(\mathcal B\) is a class function by the local
calculations. In (9), changing \(w_i\) by a \(\sigma\)-fixed vector has no
effect because \(V^\sigma=(\sigma-1)V\) for a transposition. With \(m\) the degree and \(D\) the absolute
discriminant, the [different bound (15)](THETA_INTERVALS.md#governing-fields-for-simultaneous-first-pairings)
gives
\[
 m\ll 8^j2^r,\qquad
 U_0=\log(Dm^m)\le 2^{O(j+r+1)}
                  \big(\log(862P_j)+r\log(2X)\big).
\]
Primes excluded by ramification in any such field cannot satisfy
\(\mathcal B\). In particular all \(q\)'s are three-cycles.

The signed mask sums to zero over the elements of \(\mathcal B\)
in each abelian fibre. To see this, work first with all cochains.
For \(g,f\) fixing \(V\), commutation kills the cocycles and
quadratic labels. It translates a primitive by
\(e(x_i(g),x_\ell(f))+e(x_i(f),x_\ell(g))\), and any vector lift
with character \(\chi\) by
\(\chi(g)x_i(f)+\chi(f)x_i(g)\).

* If a vector test is selected, give \(g\) only its character
  among the old and moving quadratic labels, and zero cocycle
  values. Give \(f\) zero quadratic labels and only the selected
  \(x_i\) nonzero. Choose its value nonzero in the quotient
  line for the given residual transposition.
* For a mask of primitives alone take \(g,f\) supported on the two
  endpoints of one selected pair, with pairing one.

The character vectors are free over \(F\) by separate ramification,
and the cocycle evaluations are free even over these characters.
For each fixed residual action, left multiplication by the indicated
commutator permutes the locus and reverses the sign. This works
also in the smaller quotient, or by projection with equal fibres.

We need a **relative** estimate among primes satisfying
\(\mathcal B\), whose count might itself be depressed by a real
zero. Put
\[
 \eta=\exp(-c\log Y/U_0)+\exp(-c\sqrt{(\log Y)/m}).
\]
For \(\log Y\ge C U_0\) each conjugacy class of fraction \(\rho\)
has unramified count up to \(Y\) of the form
\[
 \rho\big(\operatorname{Li}(Y)-\xi(\sigma)
                  \operatorname{Li}(Y^\beta)\big)(1+O(\eta)),     \tag{10}
\]
omitting the secondary term unless \(1-\beta<1/(8U_0)\).
Here \(\xi\) is a common quadratic or trivial character within
this field. Indeed apply [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5)
to the cyclic subgroup generated by each representative. Its
logarithmic parameter is at most \(U_0\) by conductor–discriminant.
A more distant exceptional term is \(O(\eta\operatorname{Li}(Y))\)
and can be absorbed in the absence of a close one. For a close
zero use [Stark, Lemma 3 and Theorem 3](https://doi.org/10.1007/BF01405166)
as in [the common-character argument](../foundations/extended-geometry/CM_NEWTON_UNCONDITIONAL_COFACTOR_SIEVE.md#uniform-chebotarev-averaging).
The simple zero descends to a field of degree at most two. Over
the cyclic subgroup's fixed field the character is trivial if
that field contains the descent field and otherwise cuts out
their quadratic compositum, by zeta factorization. The zero is
in the exceptional range for every subgroup used. The error in
the cited theorem multiplies the **whole positive parenthesis**
in (10), even if small.

Sum (10) with and without the sign on \(\mathcal B\). Both main
terms cancel in the signed sum, whose absolute value is therefore
at most \(O(\eta)\) times the unsigned count, positive for small
\(\eta\). This comparison occurs separately in each mask field,
with the same actual denominator. No lower bound uniform in
\(\beta\) is needed.

Take \(\log Y\) equal to the right side of (8) with \(C\)
sufficiently large. The absolute conditional mean of every
nonempty sign is then at most \(2^{-h-a-3}\), since
\(h=O((j+r)^2)\). The unsigned count alone follows by the same
estimate on the preliminary field if there are no tests. Fourier
inversion gives relative error at most \(2^{-a-3}\) for every
specified test string. Sample uniformly up to \(Y\) subject to
\(\mathcal B\) and the insertion tests being zero. This condition
does not mention \(Q\). Dividing by its probability proves the
lemma, including nonemptiness.

## A pool for the cutoff

**Theorem 4 (Longer fixed primes).**
Unconditionally take \(t=\sqrt{\log_2 X}\) and \(M\) as in (7).
For every sufficiently large \(X\) there is one zero-offset pool
with \(H\le2^{O(M^2)}\) satisfying (2) with \(\delta=2^{-k}\)
in both samples. Thus \(s=k=t+O(1)\) works in (1) outside a
relative \(O(2^{-t/4})\) of each sample. Alternatively one can
round \(t\) down in the pool choice and use successive blocks of
one infinite zero-offset sequence.

**Proof.** Randomize only to prove the existence of the pool.
Use Lemma 3 successively with \(r=2k\) and
\(a=\lceil 10k\log_2(2X)\rceil\). Iterating (8) on
\(\log(862P_j)+2k\log(2X)\) adds at most
\(O(j+k+1+\log(a+1))\) to its binary logarithm per step.
This gives the asserted height, since \(k=O(\log M)\) and
\(\log X=O(k^2)\).

Fix one edge set from (2), of size \(b\le B\), and any
assignment on it. For up to \(2k\) distinct sample primes the joint
law, over the pool choices, of the change bits on **these edges**
is within \(M2^{-a}\) in total variation of independent fair bits.
Indeed, when inserting the later endpoint of an edge, project the
new row in Lemma 3 to the required entries. Its conditional error
is at most \(2^{-a}\) after every history. Couple each such row to
fresh bits, and sum the failure probabilities. Later insertions
leave the readings on the individual pairs unchanged.

Put \(p=2^{-b}\). Let \(Y_q\) indicate this
assignment in the change matrix, and \(Z=\sum_q Y_q\) in one
sample. Under independent fair entries the \(2k\)-th centered
moment is at most \(k(2k)^{2k}(Np)^k\) when \(Np\ge1\). In the
tuple expansion, any singleton kills the expectation. For \(d\le k\)
distinct indices with multiplicities at least two, each absolute
centered moment is at most \(p\) by the second moment and
boundedness. There are at most \(N^d d^{2k}\) such tuples.
Under the pool law each tuple costs at most \(2M2^{-a}\) more,
including repetitions. Hence
\[
 \Pr_{\rm pool}(|Z-Np|>2^{-k}Np)
 \le 2^{2k^2}\left(\frac{k(2k)^{2k}}{(Np)^k}
                         +2M2^{-a}p^{-2k}\right).               \tag{11}
\]
As in (7), \(k<t-20\) eventually, so
\(\log_2(Np)\ge t^2-k(k-1)-O(\log t)\ge 39k\).
The right side of (11) is at most \(2^{-30k^2}\) for large \(k\).
Even allowing both samples, the total number of tests is at most
\(2(2M^{2k}+M^{k+2})2^B\le2^{4k^2}\).
A single pool therefore passes all of them.

Now freeze the pool. The unknown reference entries \(C_{i\ell}\)
translate each all-ones event to one of the tested assignments.
No independence from these entries was used. This proves (2)
for actual qualification and completes the proof by Theorem 1.
The difference in heights between the two square-root exponents
matters. In particular (11) supplies no such selection with
\(O(M^2)\)-bit primes.

For the block version use one block for each sufficiently large
integer \(u\), with \(t=u\) in (7), for the entire range
\(2^{u^2}\le X<2^{(u+1)^2}\). Continue the same insertion process
after earlier blocks, using \(2^{(u+1)^2}\) in Lemma 3 and in
the choice of \(a\). Restrict the sampled new rows to the current
block. The conditional coupling bound still holds because it
is uniform in all past choices. Earlier blocks increase the total
number of inserted vertices only to \(O(M)\) by geometric growth,
so the height proof is unchanged. The lower bound on \(Np\)
uses the left endpoint. There are at most \(O(2^{(u+1)^2})\)
different samples since the endpoints cross only integers.
The extra union bound still tends to zero by (11), so we can
freeze a successful block at each stage. The whole prefix ending
there consequently has a qualifying set of size
\(2\log_2 M-2\log_2\log_2 M+O(1)\), also with its total length in
place of \(M\). The two-point assertion here concerns the block.

## Why prior choice alone is insufficient

**Proposition 5 (An obstruction without height control).**
For any finite sample of \(N\ge2\) eligible primes and any \(M\ge2\),
there exists a zero-offset pool of size \(M\) in which at least
\(\lfloor N/2\rfloor\) sample primes have no qualifying pair.

**Proof.** Split the sample as evenly as possible. On an auxiliary
pool of \(2^{2M}\) vertices prescribe all change bits zero on the
first half and all one on the second. This is possible successively
by the positive string counts in Lemma 3 with \(r=N\) and \(2X\)
covering the list. Colour each auxiliary pair by its reference bit.
There is a monochromatic \(M\)-set. Indeed, successively choose
a vertex and keep the larger colour class of its remaining
neighbours in the two-coloured complete graph. After \(d\) steps
at least \(\lfloor 2^{2M}/2^d\rfloor\) vertices remain.
Among the first \(2M-1\) choices at least \(M\) retained the same
colour, which colours every edge between them. Use this set as
the actual pool. On it one half of the sample has the empty
graph and the other the complete graph. The pool is fixed before
drawing \(q\), as claimed.
