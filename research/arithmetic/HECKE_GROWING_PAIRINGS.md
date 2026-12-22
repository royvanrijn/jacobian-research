# Selmer graphs and surviving cubes in growing dimension

In conductor order the largest set of primes on which all pair twists
lift to 8-Selmer has size \((2+o_{\Pr}(1))\log_2 k\). This holds
even for the typical number \(k\) of prime factors, where the full
labelled graph **does not** approach a uniform random graph. The key
is to keep the actual small prime data and randomise the other edges. For [uniformly permuted vertices](HECKE_SHUFFLED_GRAPH.md) the sharp obstruction is different.

Allowing a direction to use a product of primes changes the scale.
If the supports can be chosen freely but must be disjoint, the
largest number of directions on which **all** subproducts lift to
8-Selmer is asymptotic in probability to \(\sqrt{k\log_2 k}\).
The [higher law](#the-extremal-laws-in-conductor-order) uses
matchings to count how many tests two candidate cubes can share.

## Population and scales

Use the [first opposite pair](HECKE_PRIME_PAIRING.md#the-graph-of-two-prime-twists)
of the 431 cycle. On \(A=[1,-1,1,-9,-8]^{(-17447)}\) the common
two-Selmer space is a plane. In \(\mathcal U_0\) take primes congruent
to one modulo eight, nonzero squares at \(431,73,79,239,743\), with
\(x^3-x-8\) irreducible. In \(\mathcal P\) impose also \(B_1(p)=0\).
These are fixed Frobenius sets of densities \(1/192,1/384\).
The \(t\)-th alternating bit is defined while both classes lift
to \(2^t\)-Selmer. Vanishing means both lift one step further.
The empty product survives forever. We use the
[marked comparison](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
and [cube reciprocity](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
with these conventions.

Unless specified, sample uniformly
\[
 p_1<\cdots<p_k,\qquad p_i\in\mathcal P,\qquad n=\prod p_i\le X.
\]
The largest conductor is \(N(A)n^2\). Put \(L=\log\log X\), with
natural logs unless a base is indicated. The labels are **increasing
prime positions**. Write
\[
 t_i=B_2(p_i),\qquad e_{ij}=B_2(p_i p_j),\qquad
 (-1)^{l_{ij}}=(p_i/p_j).
\]
Thus a zero of \(e\) is a surviving pair. The labels \(t_i\) have
unknown distribution. At no point do we replace them by fair bits.

**Theorem (Growing graphs).** Fix \(C>0\). For \(2\le k\le CL\)
and \(1\le v\le\log L\), the joint law of \((t,e,l)\) is within
\[
 \boxed{\quad O_C\left(e^{-v}+
 \frac{k}{L}\big[1+\log(2+\log(k+1)+v)\big]\right) \quad}       \tag{1}
\]
in total variation of the actual vertex law times two independent
\(G(k,1/2)\) graphs. In particular at \(k=\lfloor L^{1/4}\rfloor\)
the discrepancy **for every event** is
\(O(L^{-3/4}(1+\log\log L))\). This is an absolute error,
with implied constants depending on the fixed family. It gives
no relative estimate for each exponentially rare graph.

For \(k\to\infty\), \(k\le CL\), let
\(h=\lceil H_C(1+\log\log(k+3))\rceil\) with \(H_C\) sufficiently
large. Keep the labels and **all edges touching the first \(h\)
vertices**. Replacing the two graphs on the remaining vertices by
independent uniform graphs, independent also of everything kept,
costs \(o(1)\) in total variation. Both assertions allow arbitrary
additional fixed finite-alphabet labels at individual primes, with
constants depending on alphabet size.

### Counting products

Here and below implied constants may depend on fixed block size and
height. For either prime set of density \(\delta\), put \(M=\delta L\).
For \(1\le k\le CL\) the number of tuples satisfies
\[
 N_k(X)\asymp_C \frac{X}{\log X}\frac{M^{k-1}}{(k-1)!}.       \tag{2}
\]
The fixed-field prime theorem gives reciprocal mass \(\delta L+O(1)\)
by partial summation, and positive density in dyadic intervals.
For the upper bound count \(n\le\sqrt X\) trivially. For the rest
weight by \(\log n=\sum_{p\mid n}\log p\), sum one distinguished
prime by \(\sum_{p\le Y}\log p\ll Y\), then sum the reciprocals of
the other \(k-1\) primes. This gives
\(O(X(M+O(1))^{k-1}/((k-1)!\log X))\) for the large products
even without the restriction on \(k\).

For the lower bound draw \(k-1\) primes independently with weights
\(1/p\) in \([P_0,X^\eta]\) in the set. Their mass is \(M+O_{C}(1)\)
for fixed choices. The union bound for collisions is at most
\(\binom{k-1}2\sum_{p>P_0-1}p^{-2}/(M+O_C(1))^2<1/4\)
for sufficiently large \(P_0\). The expected log product is
\(O_C(\eta\log X)\). Take \(\eta<1/4\) sufficiently small.
With probability at least a half we obtain distinct primes with
product \(d\le X^{1/4}\). Sort and append a prime in
\((X/(2d),X/d]\). This proves (2), even excluding any fixed finite
set.

If \(a\) specified primes have product \(d\le\sqrt X\), their
inclusion probability is at most
\[
 C_1(C)(k/M)^a/d.                                             \tag{3}
\]
Apply (2) at \(X/d\) and drop coprimality. For \(a=k\) use the
single possible product and (2). In particular if \(y^i\le\sqrt X\),
\[
 \Pr(p_i\le y)\le C_1
 \left(\frac{C_2 k(1+\log\log(3y))}{i L}\right)^i .           \tag{4}
\]
Here and later useless bounds above one can be truncated.

We will sum estimates with a fixed number \(b\) of active positions
in dyadic intervals. For fixed outside primes keep only boxes
meeting the ordered product region. The total trivial mass, using
\(P/\log(2P)\) for an active interval \([P,2P)\), divided by
\(N_k(X)\), is \(O_{C,b}(k^b)\). Indeed one can count arbitrary
primes there, at a constant cost. Allow the \(b\) distinguished
positions to repeat or cross other positions. The product is at
most \(2^b X\). The same log weight argument gives reciprocal
factorials \(1/(k-b)!\) if a distinguished prime pays the log,
and \(1/(k-b-1)!\) otherwise, with total harmonic degree \(k-1\).
The unrestricted prime harmonic sums cost only a fixed factor for
these \(b\) positions. Products \(\le\sqrt X\) have at most \(k^b\)
representations each. If instead all prime positions must occupy
distinct dyadic intervals, this bound is \(O_{C,b}(1)\) by (2)
at \(2^b X\), since order is then preserved and the active intervals
contain the expected order of eligible primes when sufficiently large.

### The saving in a box

The following argument replaces the separation of prime sizes in
[the fixed graph proof](HECKE_PRIME_PAIRING.md#the-two-prime-estimate).
It works when prime sizes are comparable. In particular it does
not require a growing-degree Chebotarev theorem for the whole graph.

For \(p\asymp P,\ q\asymp R,\ P\le R\) use either sign or their
product, written
\[
 S(p,q)=(-1)^{a B_2(pq)}(p/q)^b,\quad (a,b)\ne(0,0).
\]
Over the eligible primes in the two dyadic intervals, with arbitrary
separate weights of modulus at most one, the sum is
\[
 \ll \frac{P}{\log(2P)}\frac R{\log(2R)}
      \exp(-c\sqrt{\log(2P)}).                               \tag{5}
\]
An arbitrary interval in \(q\) depending on \(p\) is allowed.
Use Cauchy–Schwarz in \(q\), dropping its weight. The diagonal
fraction is \(O(\log(2P)/P)\). Off it, for two primes \(p,p'\)
the final \(q\)-sum has interval support. When \(a=1\) the
[comparison at two bases](HECKE_PRIME_PAIRING.md#the-two-prime-estimate)
expresses the signed product, including membership in \(\mathcal P\),
as a bounded class function on a Galois field of bounded degree,
ramified only at the fixed places and \(p,p'\). The central
commutator \(z=[[g_p,h],h']\) reverses the sign and fixes the
labels, including the Legendre factor. Here \(g_p\) is inertia at
\(p\). For \(a=0\) use the quadratic character of \(pp'\) and
the fixed prime set, with inertia at \(p\) as the reversing element.

Expand in irreducible characters. **Every constituent with nonzero
coefficient sees inertia at \(p\)**. Indeed translation by \(z\)
acts by minus one there, whereas killing \(g_p\) kills \(z\).
For the quadratic case the inertia image is central and the same
argument applies. Pass separately to the field fixed by each
character kernel. The character is faithful there and that field
is still ramified at \(p\). This passage is important because all
our original fields may share a bad subfield.

By bounded degree and the ramification support these fields have
discriminant \(\le (2P)^B\) for a fixed \(B\) (use tameness at the
large primes and bounded local differents at the others). Apply
[Lemke Oliver and Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
over \(\mathbb Q\) with a fixed \(\epsilon>0\) so small that
\(2B\epsilon<1/4\). At most \(O(P^{1/4})\) fields are exceptional.
Each accounts for \(O(1)\) possible \(p\)'s by ramification in
\([P,2P)\). Discard these \(p\)'s even if every \(p'\) were bad.
For each remaining character the error at either endpoint \(x\)
in \([R,2R]\) is
\[
 \ll (R/\log R)\exp(-c'\sqrt{\log R}).
\]
Indeed \(R\ge P\) exceeds the required fixed power of the log
discriminant for large \(P\). The number of terms and coefficients
are bounded, and omitting the fixed and comparison primes costs
\(O(1)\). Taking the square root proves (5).

### Revealing one row

Compare any test bounded by one before and after the replacements.
Replace rows in decreasing order of their larger endpoint \(j\),
integrating out independent coins already inserted. For a row
expand the test in Walsh characters on its edge pairs, treating
the retained edges of that row as variables too. Terms supported
only on retained entries cancel. Group the rest by the **largest**
smaller endpoint \(i\) used. There are at most \(4^i\) terms
and each coefficient is bounded by one.

Freeze everything except \(p_i,p_j\). For the tail assertion
\(i>h\), so retained edges to later vertices involve neither
free prime. Earlier rows can depend on \(p_i\) only. Split the
two individual labels into their finitely many values. The
coefficient is then a weight in \(p_i\), and other signs of this
row are a weight in \(p_j\). Ordering, product cutoff and
individual size restrictions leave an interval for \(p_j\).
This gives exactly (5).

In the first assertion keep only tuples with
\[
 \log p_i\ge D(i+\log(k+1)+v)^2 \quad(1\le i\le k).
\]
In the second impose this only for \(i>h\), with \(v=\log k\).
Use (5) with the box mass bound for \(b=2\). The error on the
restricted tuples is at most
\[
 O_C\left(k^2\sum_{i<j}4^i
 e^{-c_0\sqrt D(i+\log(k+1)+v)}\right)\ll_C e^{-v}
\]
for a sufficiently large fixed \(D\). The dyadic factor two
only changes the constants. By (4) the discarded mass is bounded
by a constant times the sum over the imposed positions of
\[
 \left(\frac{C_3 k[1+\log(i+\log(k+1)+v)]}{iL}\right)^i .
\]
For (1) sum geometrically when the first base is small and use
the trivial bound otherwise. For the tail choose \(H_C\) so that
the bases are at most \(1/2\) beyond \(h\). This proves the theorem.

## Where total variation must fail

**Theorem (Three thresholds).** Let \(k\to\infty\), along nonempty
populations. Write \(d_X\) for the distance of the actual graph
\(e\) from \(G(k,1/2)\).

* A necessary condition for \(d_X\to0\) is \(k=o(L)\).
  If \(k/L\to\infty\) the distance tends to one.
* Uniformly over switches \(e_{ij}\mapsto e_{ij}+c(p_i)+c(p_j)\)
  by arbitrary binary prime labels, the necessary and sufficient
  condition is \(k(1+\log\log(k+3))=o(L)\).
* For the graph **modulo switching**, represented by the free
  triangle coordinates \(e_{1i}+e_{1j}+e_{ij}\), \(1<i<j\),
  convergence to independent fair bits holds exactly for \(k=o(L)\).
  If the individual bit \(B_2(q)\) is a fixed finite Frobenius
  label up to finitely many exceptions, this same threshold holds
  for \(e\) itself.

For the actual graph without that hypothesis the exact reduction,
uniformly for \(k\le CL\), is
\[
 d_X=d_{\rm TV}\big(\mathcal L((e_{ij})_{i\le h,\,i<j}),
              \text{uniform on those entries}\big)+o(1).       \tag{6}
\]
This follows by projection and the tail theorem. The gap between
the two rates for the actual graph is open. The switches used for
the lower bound below are synthetic. They preserve all triangle coordinates. Equidistribution of
those coordinates alone cannot give a sharper uniform claim.

### A forced initial segment

Suppose \(c_0 L\le k\le CL\). Write \(a_1,\ldots,a_m\) for the
first \(m\) eligible primes, \(d=\prod a_i\). For fixed \(m\)
the probability they all occur is at least
\(\exp(-O_{c_0,C}(m\log(2m)))\) for sufficiently large \(X\).
Indeed \(a_m\ll m\log(2m)\). Use the lower construction of (2)
for the remaining factors above \(\max(P_0,a_m)\) at \(X/d\).
The mass loss is \(O_C(1+\log\log(3a_m))\), costing at most
\(\exp(O_C(1+\log\log(3a_m)))\) in the reciprocal probability
in addition to \(d\) and the factorial ratio
\(M^m/\big((k-1)\cdots(k-m)\big)\). The prescribed initial graph and its
triangle coordinates have uniform probabilities respectively
\(2^{-\binom m2}\) and \(2^{-\binom{m-1}2}\). Take \(m\) sufficiently
large and then fixed. The same obstruction applies after any switch.

If \(k/L\to\infty\), a fixed eligible \(p\) divides \(n\) with
probability tending to one. In a product missing \(p\) write
\(n=dq\ell\) with \(\ell\) largest and \(q>4p\) any other factor.
For fixed \(d,q\), put \(Y=X/(dq)\ge q\). There are
\(O(Y/\log Y)\) choices for \(\ell\). Replace \(q,\ell\) by
\(p,r\) with \(r\in(X/(2dp),X/(dp)]\). There are
\(\gg qY/(p\log Y)\) choices since \(q\le Y\), and \(r\) is
largest. For fixed \(q\) the output recovers \(d,r\). Summing
the comparison over \(q\) bounds the missing proportion by
\(O(pL/(k-1-\pi(4p)))\) when the denominator is positive.
Now force the first \(m\) vertices for every fixed \(m\).

### Sharpness for arbitrary individual labels

Sufficiency follows by keeping one more label in (1). For necessity
it remains to take \(k=o(L)\) with \(k\log\log k/L\) bounded
below along a subsequence. Let \(B=\lfloor k^{1/4}\rfloor\).
With probability bounded below the sample meets the first \(B\)
eligible primes. Indeed the expected count is
\(\asymp (k/L)\log\log k\) by (3) and its single-prime lower
counterpart, obtained from (2) at \(X/p\) excluding \(p\).
This exclusion costs \(o(1)\) relatively by (3). The second
factorial moment is \(O((k\log\log k/L)^2)\), so use
Cauchy–Schwarz.

Assign independent fair signs \(\epsilon_p\) to these \(B\)
primes. Leave them unswitched and switch each later prime \(q\)
independently conditional on these signs, with mean sign
\[
 \mathbb E((-1)^{c(q)}\mid\epsilon)
       =B^{-1}\sum_{p\le a_B,\ p\in\mathcal P}
                    \epsilon_p(-1)^{B_2(pq)} .
\]
For a tuple meeting the initial set choose its first such \(p\).
In the signed degree of \(p\) the conditional expectation has
coefficient at least \((k-B)/B\) on \(\epsilon_p\). With
probability at least a half over this sign its magnitude is at
least that large, whatever the other signs. The conditional
variance is at most \(k\). Hence some deterministic switch gives
a positive probability of an absolute signed degree above \(k/(3B)\).
For a uniform graph this probability is \(o(1)\) by a two-sided
binomial tail bound and a union bound. This proves sharpness
for the supremum over switches allowed to depend on \(X\).

### Removing the individual bits

We give details because this step needs uniformity for a growing
number of ordinary first-pairing fields. Take \(k=o(L)\). We may
require \(\log\log p_i\ge i\) for every \(i\) at cost \(o(1)\)
by (4). We may also require distinct dyadic intervals. For two
primes in the same interval below \(X^{1/5}\) use (3) and the
convergence of \(\sum_{P\ {\rm dyadic}}(\sum_{p\asymp P}1/p)^2\).
Above that scale, for a remaining product \(d\) the number of such
pairs is \(O(X/(d\log^2 X))\) by a geometric sum over intervals.
Summing reciprocals of \(d\) costs \(O_C(k/(L\log X))\) relatively.
Boundary intervals can be included in the latter estimate.

Use the row proof with the anchored triangles. A nonconstant
row character gives a product of an **even**, nonempty set of
\(S(p_i,q)=(-1)^{B_2(p_iq)}\), where \(q=p_j\), times a weight from earlier rows. Let \(i\) be the largest index in the set. For the ordinary
graph under the finite-label hypothesis allow odd sets too, excluding
the finitely many ramified or exceptional small primes at cost
\(o(1)\) by (3).

In bins with \(\log P_i\ge D(i+\log j)^2\), (5) with the
distinct-bin mass bound costs a summable
\(O(2^i\exp(-c\sqrt D(i+\log j)))\) for large \(D\).
For each fixed \(i,j\) the contribution tends to zero since
\(p_i\to\infty\) in probability by (3) (first split at a fixed
large bin). In the remaining bins \(i=O(1+\log j)\) and
\(\log p_i=O((1+\log j)^2)\) by the imposed lower bounds.

Freeze all primes except \(q\). Pair up the factors of the row.
Each pair gives a bounded degree field by the same comparison
as in (5). For an odd set pair the leftover prime with the base
1, using the comparison over its quadratic field and the assumed
fixed label \(B_2(q)\). The comparison with 1 is the
[one moving prime argument](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime).
The compositum has degree and log discriminant at most \(j^{O(1)}\).
Indeed there are \(O(1+\log j)\) bounded-degree fields with log
discriminants \(O((1+\log j)^2)\), and root discriminants are
submultiplicative under compositum. The reversing commutator
from inertia at \(p_i\) is trivial on every other paired field
and on the fixed labels. It is central in the compositum by
projection to the factors.

Apply [Thorner and Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)
as in [P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
For clarity, for a class representative \(g\) and its translate
\(zg\) use the same abelian subgroup \(\langle g,z\rangle\).
The log of its discriminant-conductor parameter is polynomial
in \(j\), whereas \(\log q\ge\exp(j)\). A real zero outside
the simple-zero region of Theorem 3.1 contributes at most
\(O(\exp(-\exp(j)/j^{O(1)}))\) relatively. For a zero inside,
write \(z=[b,h']\). In the abelian subgroup \(\langle b,z\rangle\)
the unique vanishing Hecke factor is fixed by conjugation by
\(h'\), hence its character kills \(z\). Thus the zero occurs
already in the zeta function of the fixed field of \(z\), and
factoring over the fixed field of \(\langle g,z\rangle\) shows
the exceptional terms agree there too. The paired class sizes
agree. The remaining relative-to-trivial errors after summing
classes are \(O(\exp(-\exp(j/4)))\) for large \(j\), also for
intervals by subtraction in the dyadic bin. These bounds are
summable even after counting characters. Each fixed small bin
range for \(p_i\) has vanishing probability. This finishes the
proof by truncating the summable tails. No field governing the
individual bit was used for the triangle coordinates.

### A prime sum that would close the gap

The last proof needs much less than a governing field. Set
\(u=\log\log R\) and
\(D_a(q)=B_2(aq)+B_2(q)\) for distinct eligible primes. For a
sufficient condition, suppose that for some \(\nu>0\) and every
fixed \(D'>0\), uniformly on subintervals \(J\subseteq[R,2R]\),
\[
 \left|\sum_{q\in J\cap\mathcal P}
 (-1)^{B_2(q)+\sum_{a\in T}D_a(q)}\right|
 \ll_{D'} \frac{R}{\log R}\,u^{-1-\nu}.                       \tag{S}
\]
Here \(T\) runs through **odd** sets of primes of \(\mathcal P\)
of size at most \(D'(1+\log\log u)\), with
\(\log a\le D'(1+\log u)^2\). This would give the exact threshold
\(k=o(L)\) for the original graph.

Indeed the small bins in the row proof satisfy
\(e^i\le D(i+\log j)^2+O(1)\), hence
\(i\le 2\log\log j+O_D(1)\) for large \(j\). There are only
\((1+\log j)^{O(1)}\) such row characters. The last scale has
\(u\ge j-O(1)\), and an odd row character is precisely the
summand of (S). The distinct-bin bound now leaves a summable
series in \(j\), with each fixed small-bin range negligible as
before. Even characters already have the unconditional argument.
The fields for the differences \(D_a\) explain the twists in
(S). They give no estimate of (S) by themselves. This is a
sufficient analytic condition, not an asserted cancellation bound.

## Higher pairings with many directions

Partition the positions in advance into \(b=\lfloor k/s\rfloor\)
disjoint blocks of fixed size \(s\), ignoring unused positions.
A coordinate cube on \(U\subseteq[b]\) consists of all products of
the corresponding block directions, including 1. Call it surviving
through \(j\) if **every** twist keeps the full plane in
\(2^{j+1}\)-Selmer. We also allow the population \(\mathcal U_0\)
in this section. Put \(t_0=2\) for \(\mathcal P\) and \(t_0=1\)
for \(\mathcal U_0\).

**Theorem (Growing survival complex).** Fix \(2\le j\le s\).
The model for all surviving coordinate cubes through height \(j\)
uses independent fair bits at
\[
  (I,t),\quad 1\le |I|\le j,\qquad
           \max(t_0,|I|)\le t\le j .
\]
Keep \(U\) if every bit indexed inside \(U\) vanishes. Equivalently
each \(d\)-subset passes an independent test of probability
\(2^{-(j+1-\max(d,t_0))}\), and a face needs every test inside it.
The same model gives the nested complexes by stopping at any earlier
height. A bit at \((I,t)\) is read only if every proper subface
survived through \(t-1\) and \(I\) itself has survived the earlier
tests. On that domain it gives the actual value at \(I\).

For \(k\to\infty\), \(k\le CL\), the total variation error is
\[
 O_{C,s,j}\big(k(1+\log k)/L+\exp(-k^{j+1})\big).              \tag{7}
\]
For the whole range \(k\le CL\) the error is \(o(1)\) after
dropping the blocks meeting the first \(H_{C,s,j}\log(k+1)\)
positions. If the partition ensures that each block has \(j\)
primes past those positions, no blocks need be dropped. This
includes a fixed interleaving into \(s>j\) bands, one prime per
band in each block. These estimates concern the observable tests,
including their availability. They do not assert independence
conditional on a rare history with probability smaller than the
error.

### Uniform estimate on a face

Use \(I\) of size \(d\) and \(\max(d,t_0)\le t\le j\). Among its
primes choose \(t\) active positions meeting every block,
in any order. Suppose they all have \(\log p\ge U\)
on the region being counted. Write \(f_{I,t}\) for the sign of
the actual bit times its availability on that twist, extended by
zero. Multiply by arbitrary bounded factors each omitting at least
one active prime, of modulus at most one. Restrictions on sizes
may be individual intervals. The resulting average with the
original denominator has absolute value at most
\[
                  O_{C,j}(k^t e^{-c_j\sqrt U}).         \tag{8}
\]
The constants in (8) are **independent of the number of inactive
primes**. Block sizes may vary, even with \(k\). At \(t=1\) this
uses the prime theorem for the two fixed first colours on \(\mathcal U_0\), with the inactive contribution a
constant by first-form additivity. Only \(d=1\) is possible then.
The usual fixed-field exponential error follows also from
Thorner–Zaman since any fixed exceptional zero is strictly below one.

For \(t\ge2\) freeze all other primes, take dyadic boxes on the
active positions and assign each weight to a coordinate it omits.
Take Cauchy–Schwarz as in
[the one-subset estimate](HECKE_PAIRING_CUBES.md#the-estimate-on-one-subset)
\(t-1\) times, duplicating in increasing order and leaving the
largest prime \(q\asymp R\) last. Each step drops the weight
missing the duplicated coordinate. Expanding the square leaves
the product and ordering cutoffs as intersections, still an
interval in \(q\) at the end. Use complete prime counts as
normalisers. Diagonals and collisions between duplicated positions
cost \(O_j((1+U)e^{-U})\) before taking roots, by counting
one position after fixing the other. We can work with intervals
that overlap. Comparison primes from different positions must
be distinct, and the original tuple restrictions are retained.

Here are two details about uniformity of the final field.

1. The orthogonal comparison of Theorem H, equation \((*)\)
   and translations \((**)\), replaces two signed height-\(t\)
   tests by a bounded expansion at height \(t-1\) on an enlarged
   list. Partition by earlier histories and extend by zero if
   a lift fails. Each character used is nontrivial on the full
   translation. The number of terms is bounded by the augmentation
   filtration argument in [P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
   Repetition gives first forms on the list of restrictions from
   products of the \(t-1\) comparison pairs, with twists by
   comparison primes. This is a pointwise expansion before the
   final prime sum. No cancellation on a subset of unknown
   relative density is required.
2. Keep the product \(a\) of inactive primes of \(I\) in the
   **common twisting variable** \(aq\) throughout these comparisons.
   It is coprime to every comparison pair. The two-Selmer spaces on
   the lists stay fixed by the local vanishing at three-cycles.
   In the first-form calculation take the excluded set \(D\) to
   consist only of the comparison primes. Each first form for
   \(aq\) equals that for \(q\) plus a constant depending on \(a\)
   and the list. Indeed the change from the untwisted member of
   the list is additive in individually admissible primes, including
   the extra quadratic characters at \(D\) in the first-forms
   proof of Theorem H. Thus no inactive prime is needed in the
   discriminant bound, even if it is close to \(q\). At the final
   prime a restriction to \(\mathcal P\) is the old first bit,
   invariant under the full translation because it omits an index.

Let \(P\) denote the largest dyadic scale among the duplicated
positions. The final fields have discriminant \(\le(2P)^{O_j(1)}\).
The reversing element is now the nested commutator of Theorem H
involving inertia at one prime in **each** pair. Killing the inertia
from the pair at scale \(P\) kills the commutator. Apply exactly the
faithful-quotient argument of (5). Even after freezing all other
copies the exceptional fields exclude \(O_j(P^{1/4})\)
choices at that position, because the exceptional list is global
at this discriminant bound. The saving survives the bounded number
of square roots. Summing by the \(t\)-position mass estimate
proves (8).

### From one test to the complex

On a face where all earlier tests inside it vanish, the
[degree bound](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
forces all earlier values, including those on sets larger than
the current polynomial degree. Thus a coordinate cube survives
exactly when the indicated tests vanish. To compute the law
record only the bits available under the reading rule above.
A consistent transcript imposes an initial run of zero tests
and possibly a final one at each read subset. The decision to
read each test is determined by the earlier transcript.

Process tested subsets in decreasing size. For one subset
remove its requested bits in decreasing height using
\[
 {\bf1}_{F_t(I)=S,\, B_t(I)=a}
    =\tfrac12{\bf1}_{F_t(I)=S}+\tfrac12(-1)^a f_{I,t}.
\]
All other remaining factors omit some block of this subset.
The sign term costs (8). The availability left after the last
removal is automatic from the proper faces by the same degree
bound. This proves the coin model for each transcript with additive
error \(O_{C,s,j}(k^{2j}e^{-c\sqrt U})\) on the restricted region,
with leading term multiplied by the probability of the region.
The argument also applies to specified simultaneous survival
events without summing over transcripts.

There are \(\exp(O_j(k^j))\) transcripts. Take \(U=k^{2j+4}\).
For (7) require all primes past this log threshold, losing
\(O_{C,j}(k(1+\log k)/L)\) by (4). For the trimmed law impose
it only past the stated initial positions, losing \(o(1)\)
again by (4). Choose active positions there whenever possible.
On this size-restricted population, whenever it has probability
bounded below, the error is small even relative to
\(2^{-O_j(k^j)}\). Thus **conditional on that size restriction**
the highest coefficients on full earlier survival are uniform
in total variation up to \(o(1)\), by the invertible triangular
change of variables in [the coefficient law](HECKE_PAIRING_CUBES.md#the-distribution-in-product-order).
For the untrimmed population one cannot simply divide (7) by a
vanishing survival probability.

## The extremal laws in conductor order

**Theorem (Largest surviving cubes).** Take \(k\to\infty\),
\(k\le CL\). The following equivalents hold in probability.
The first row uses \(\mathcal P\), and the rest work for either
population. Here \(j\ge2\) is fixed. Sizes are numbers of
directions, so a cube of dimension \(r\) has \(2^r\) twists.

| Allowed selection | Maximum, to first order |
|---|---:|
| Primes with every two-prime bit zero | \(2\log_2 k\) |
| Surviving through \(j\), choose from a prescribed partition of fixed size \(s\ge j\) | \((j!\log_2 k)^{1/(j-1)}\) |
| Surviving through \(j\), choose arbitrary disjoint blocks of size at most fixed \(s\ge j\) | \((s\,j!\log_2 k)^{1/(j-1)}\) |
| Surviving through \(j\), arbitrary disjoint nonempty blocks | \(\big((j-1)!\, k\log_2 k\big)^{1/j}\) |

In the last row the leading constant is attained using equal block
sizes, allowing unused primes. Disjoint supports are essential to
the question answered by that row. We discuss unrestricted linear
subspaces separately below.

### Independent sets and a prescribed partition

In a uniform labelled graph on \(n_0\) vertices the chance a specified
\(r\)-set is independent is \(2^{-\binom r2}\).
Two such events intersecting in \(a\) vertices have probability
ratio \(2^{\binom a2}\) relative to independence. For
\(r>(2+\epsilon)\log_2 n_0\) the first moment tends to zero.
For \(r=\lfloor(2-\epsilon)\log_2 n_0\rfloor\) the excess
second moment divided by the squared first moment is at most
\[
           \sum_{a=1}^r (r^2/n_0)^a 2^{a(r-1)/2}=o(1).
\]
Use the union bound on \(a\) prescribed common vertices. This is
the elementary first-order clique argument applied to the
complement. The tail theorem transfers it, since \(h=o(\log k)\)
deleted vertices affect the answer by at most \(h\).

For cubes put
\[
 g(r)=\sum_{t=t_0}^j\sum_{d=1}^t\binom rd
      =r^j/j!+O_j(r^{j-1}).
\]
A specified surviving \(r\)-set of blocks costs \(g(r)\) bits.
For two \(r\)-sets with \(a\) common blocks the cost is exactly
\(2g(r)-g(a)\) in the model. The same second moment argument
works with \(g(a)\le a g(r)/r\), since \(g(a)/a\) is increasing.
Use \(r\) a fixed factor below or above the indicated threshold.

To transfer moments at this scale delete only blocks meeting
the first \(O_{C,j}(\log\log(k+3))\) positions. Require later
primes to have log at least \(U=(1+\log k)^{10}\), a
probability \(1-o(1)\) event by (4). In its conditional population
the absolute errors from (8) for one or two cubes are
\(O_j(k^{O_j(1)}e^{-c_j\sqrt U})\), negligible even relative to
\(2^{-2g(r)}\). Indeed process the union of the two collections of
tested subsets in decreasing size, counting a shared test once.
The deleted count is \(o(r)\) for every fixed \(j\). This proves
the second row, without assuming that (7) holds on this longer tail.

### Allowing the blocks to move

For blocks of size at most \(s\) there are at most
\((O_s(k^s))^r\) choices. For the upper bound keep just the top
test on each \(j\)-subset, together with the lower-history
requirements. These tests cost at least \(\binom rj\) bits up to
the additive errors of (8), using one active prime per block.
In detail, in the survival event replace each top zero indicator
by half its availability plus half the sign. Availability on
this subset follows from lower-degree requirements on proper
subsets. No requirement involving the other \(j\)-sets contains
all the active primes. After the replacements bound the remaining
probability by one. This works even for singleton blocks, for
which an isolated higher bit need not have a known law.
The preceding short deletion and first moment prove the upper
bound in the third row.

For the lower bound choose \(r\) disjoint labelled blocks of
size \(s\) uniformly from the remaining \(n_0\sim k\) positions.
For a second choice let \(a\) be the number of its blocks lying
entirely in the union of the first choice. Retain all first
requirements. In the second choice process every face involving
a block with a private prime, in decreasing size. Use this prime
as one active coordinate, and meet every other block of the
face. Each factor from the first choice omits that prime, so
(8) applies. All proper-face requirements needed to drop the
availability remain. Drop the \(g(a)\) remaining tests on the
second side at the end of this stage, and process the first
choice. The joint probability is at most
\(2^{-2g(r)+g(a)}\) plus the same negligible error.
The probability of at least \(a\) wholly contained blocks is
at most \(\binom ra(sr/n_0)^{sa}\). Thus the second moment
ratio exceeds one by at most
\[
       o(1)+\sum_{a=1}^r
       \big[r(sr/n_0)^s\,2^{g(r)/r}\big]^a .
\]
This tends to zero a fixed factor below the third threshold.

### Arbitrary disjoint directions

Now take \(U=k^{2j+4}\) and drop \(O_{C,j}(\log k)\) positions
as in (7). Write \(n_0\sim k\) for the remaining size, and use
the conditional population satisfying the size cutoff. All errors
from polynomially many applications of (8) are negligible even
after multiplication by \(\exp(O_j(k\log k))\). In (8) the active
positions may be chosen at will. Inactive primes stay in the
common multiplier, so the use of (8) here is uniform even when
block size tends to infinity.

There are at most \((r+1)^{n_0}\) systems of \(r\) labelled
blocks. The upper argument with \(\binom rj\) bits gives the
threshold
\[
         r_*=\big((j-1)!\, n_0\log_2 n_0\big)^{1/j}
\]
since \(\log r_*\sim(\log n_0)/j\). Test just
\(r=\lceil(1+\epsilon)r_*\rceil\), as a larger cube contains
one of that size. Restoring the dropped primes adds at most
their number to the maximum, by disjointness.

For the lower bound take \(r=\lfloor(1-\epsilon)r_*\rfloor\)
and a fixed \(\eta>0\) with \((1-\epsilon)^j<1-\eta\).
Use \(r\) equal blocks of size \(s=\lfloor(1-\eta)n_0/r\rfloor\).
Two independently chosen labelled systems give a bipartite
multigraph, one vertex per block on either side. Each shared
prime gives an edge. A vertex with an unused prime on the other
side has degree below \(s\). Call a component closed if all its
degrees are \(s\). A closed component has equally many vertices
on both sides and equal prime unions. Write \(a\) for the total
number of vertices on **one** side of the closed components
and \(c\) for their number.

The required probability estimate, relative to \(2^{-2g(r)}\),
is at most \(1+o(1)\) if \(a=0\). Otherwise it is at most
\[
            2^{\binom{c+j-1}{j}+O_j(a^{j-1})}+o(1).           \tag{9}
\]
Bounding the loss by \(g(a)\) alone would be too expensive
when one large component is closed.

* Remove a vertex of degree below \(s\) by processing all its
  remaining faces in decreasing size on that side. A private
  prime relative to the remaining opposite side exists. Include
  it among the active primes exactly as above. Once those tests
  are removed, delete the vertex and its edges. This removes
  every nonclosed component, since a neighbour of a deleted
  vertex loses an edge. All these tests pay their full cost.
* For the remaining tests of size \(j\), form a new bipartite
  graph on the two lists of \(j\)-subsets. Join two subsets
  if they can be matched by shared primes. In each component
  drop the test at one root for an upper bound. Traverse a
  spanning tree outwards. For the current test choose the \(j\)
  matching primes to its already removed parent. No remaining
  test on the opposite side sees them all, since their endpoints
  are exactly that parent. No other test on the same side sees
  them all either. Apply (8) to obtain the factor \(1/2\).
  The lower tests are still present for availability. Finally
  drop all remaining smaller tests at cost \(O_j(a^{j-1})\)
  bits on the two sides together.
* Each closed component has a perfect matching by regularity
  and Hall's condition. Identify the two sides by these
  matchings. On \(j\)-subsets one may move a single occupied
  position across a contracted edge to an empty position, keeping
  every other match fixed. Both orientations are available by
  traversing the subset graph in either direction. On a connected
  graph these moves connect any configurations with equal counts.
  Indeed edge transpositions generate all permutations, and
  transpositions of two equal occupancy bits can be skipped.
  Thus the subset graph has at most \(\binom{c+j-1}j\) components,
  by distributing \(j\) tokens over \(c\) components. This proves
  (9), including the vacuous case \(a<j\).

We finish the second moment estimate explicitly. For closed
component sizes \(a_1+\cdots+a_c=a\), specifying the two sets of
labels in each part costs at most \(r^{O(a)}\) choices including
compositions. Conditional on the first system the probability of
the required union equalities is
\[
                 \frac{(n_0-sa)!\prod_i(sa_i)!}{n_0!}.
\]
By the log factorial estimate, the negative binary logarithm is
at least
\[
 s\big[a\log_2(1/(1-\eta))+(c-1)\log_2 r\big]
                       -O((c+1)\log n_0).
\]
Indeed discard the nonnegative complementary entropy term and
use \(\sum_i a_i\log_2(r/a_i)\ge(c-1)\log_2 r\), minimised
at \(a-c+1,1,\ldots,1\) for fixed \(a,c\). Now
\(r^{j-2}=o(s)\), so the lower-degree cost in (9) and the label
costs are \(o(sa)\) uniformly. Also for some fixed \(\gamma>0\)
\[
 \binom{c+j-1}j
 \le (c-1)r^{j-1}/j!+O_j(a^{j-1})
 \le (1-\gamma)(c-1)s\log_2 r+O_j(a^{j-1}).
\]
The last inequality is the choice of \(\eta\). The total
contribution with \(a>0\) is therefore bounded by a sum of
\(2^{-\Omega_\eta(sa)}\) over \(1\le c\le a\le r\), hence
is \(o(1)\). A single configuration passes with probability
\((1+o(1))2^{-g(r)}\). Applying the second moment to the fraction
passing proves the last row.

## Typical conductors and the meaning of a cube

In the unrestricted squarefree population supported on the chosen
prime set, \(k/L\to\delta\) in probability. Sum (2) in the
central range to get a lower bound of order
\(X e^M/\log X\). The log-weight upper bound outside
\(|k-M|\le\epsilon M\) is smaller by the Poisson tail estimate
with mean \(M+O(1)\), and products \(\le\sqrt X\) count just
once. Thus all the extremal equivalents apply with \(k\) replaced
by \(\delta L\). The graph on \(\mathcal P\) fails full labelled
total variation convergence even when compared to the uniform
graph with the same random size. Use the same forced prefix on
the central range. For \(\mathcal U_0\) one may instead retain only
the \(\mathcal P\) vertices for the graph. Their number is
\((1/384+o_{\Pr}(1))L\), by the same upper bound with the two
prime colours summed separately, giving two Poisson tails.
Condition on the product \(d\) of the other colour. The retained
product has cutoff \(X/d\) and its usual conditional law at its
size. With high probability \(\log\log(X/d)\sim L\). Indeed
retained products \(\le Y=\exp((\log X)^{1-\epsilon})\)
contribute at most
\(O(X(\log X)^{1/384-1}(\log Y)^{1/384})\) by counting the
other colour and summing the retained reciprocal Euler product.
This is negligible. Hence the same graph conclusions apply.

The [quadratic law](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
gives two further distinctions in the \(\mathcal P\) population.

* On an independent set every **even** subproduct survives the
  second test. For every subproduct to survive, the individual
  \(t_i\)'s there must also vanish. On the tail, if the number
  \(m\) of zero labels tends to infinity in probability, the
  largest such prime-coordinate set has size
  \((2+o_{\Pr}(1))\log_2 m\), by the joint tail theorem. This
  does not predict \(m\).
* If arbitrary independent square classes are allowed to share
  primes, the largest linear subspace surviving the second
  test has dimension \(k/2+O_{\Pr}(1+\log\log(k+3))\).
  In fact the polar matrix of the quadratic law has off-diagonal
  entries \(e_{ij}+t_i+t_j\). Its tail is asymptotically uniform
  alternating even given the labels, in averaged total variation.
  A uniform alternating matrix in size \(n\) kills each nonzero
  vector with probability \(2^{1-n}\), so its expected kernel
  size is below three. The full nullity is at most the tail
  nullity plus \(h\). For polar rank \(2a\) the maximum isotropic
  dimension is \(k-a\) by symplectic reduction. The quadratic
  function restricts to a linear function there, so one further
  equation suffices. The [exact fluctuations](HECKE_SELMER_ORIGIN.md#the-exact-size-of-a-largest-surviving-subspace) follow from a change of basis at height two.

These are asymptotic statements in maximum conductor, with no
individual-prime equidistribution assumption. For arbitrary overlapping
squareclasses see [the linear subspace law](HECKE_OVERLAPPING_CUBES.md).
The untrimmed conditional law on exponentially rare full histories
does not follow from these arguments.

## Context and checks

[Smith, Theorem 6.4](https://arxiv.org/pdf/1702.02325#page=59)
controls residue symbols on prime boxes subject to size and
separation hypotheses, with a permutation average. Here we retain
increasing labels, and treat the moving second pairing and the
residue symbols together. The classical comparison for the first
extremal row is the clique problem in the complement, discussed
by [Bollobás and Erdős](https://combinatorica.hu/~p_erdos/1976-05.pdf#page=1).
Only the elementary leading estimate is used and proved above.

Run [the finite checker](hecke-slice-profiles/replay/check_growing_pairings.py)
with Python 3. It enumerates all 32,768 graphs on six vertices,
checking the triangle fibres and the independence histogram. It
also fixes one partition up to relabelling and runs all 945, 2,800
and 15,400 second partitions for \((r,s,n_0)=(4,2,9),(3,3,10),
(4,3,12)\). It counts components using actual matchings and tests
the loss bound by binary ranks for independent homogeneous forms
at heights two, or two and three. These are finite checks of the
combinatorics. They neither compute new arithmetic pairings nor
certify the analytic estimates.
