# Pair traces and the arithmetic transposition

Let \(d=2^m,\ m\ge2,\ k=12d+4\). Write \(\lambda_i=a_2(f_i)\)
for the \(d\) normalized level-one cusp eigenforms of weight \(k\).
By [EM3](EIGENCURVE_MONODROMY.md#the-classical-specialization)
these numbers are distinct and inertia at two gives one transposition
\(\tau\). Let \(G\) be the Galois group of their splitting field over
\(\mathbb Q\), and \(\Gamma\) the graph whose edges are the supports
of \(g\tau g^{-1}\), \(g\in G\).

One scalar suffices to pose the connectivity problem. For a graph \(R\)
on the eigenforms, take
\[
             L(R)=\sum_{\{i,j\}\in R}\lambda_i\lambda_j .
\]
Connectivity is equivalent to irrationality of this number for **every**
nonempty proper edge set. For the sieve we can restrict to unions of
cliques, and at some places there are very few possibilities. In weight
388 we exclude all of them using just this scalar at \(2,751,1543\).
Every pair of these places admits every corresponding tuple at the
chosen precisions.

There is also a uniform obstruction. A disconnected graph forces the
odd denominator of a rational tensor of block projectors to be at least
\(\exp(k\log k-O(k))\). At the resulting odd precisions a single
column of traces determines the partition. We give an upper test from
the last Smith factors and the simultaneous traces. **An exclusion for
unbounded \(m\) remains open.** This is the first of the two
weight families in EM3.

[Ghitza–McAndrew, Theorem 1.5 and Lemma 3.4](https://arxiv.org/pdf/1207.3480)
cover \(T_2\) through weight 12000 and use three factorization types
to force transitivity, a swap and a long prime cycle. Their proof of
the group criterion also uses classes defined by transpositions.
[Klüners, Algorithms 3.13–3.15 and §4](https://jtnb.centre-mersenne.org/article/JTNB_1998__10_2_243_0.pdf)
enumerates potential block systems for a number field using cycles at
an auxiliary prime and lifts block invariants. Here we must allow
a product of fields. Our finite example lies in the known weight
range and uses two identical cycle patterns, each compatible with
every possible equal block size.

## From edges to integers

Fix an embedding into \(\overline{\mathbb Q}_2\) and order by slope
\(s_i=v_2(\lambda_i)\), with \(v_2(2)=1\). We use the following details
of [EM3.1–EM3.2 and (19)–(20)](EIGENCURVE_MONODROMY.md#the-cut-and-the-moving-slopes).
The two singletons are at slopes 3 and \(4d\), using also
[M4](MAEDA_PERIOD_ORDERS.md) for the first slope. Distinct slopes differ
by at least two. Every other slope occurs twice. At an ordinary pair
the scaled roots reduce to the two primitive cube roots in
\(\mathbb F_4\). At the exceptional pair in ranks \(d/2,d/2+1\)
their scaled sum has valuation one and their scaled difference
valuation \(3/2\). Indeed (18) gives these assertions for the low
roots, and passing to \(a_2\) adds a term of scaled valuation
\(k-1-2s_i>2\). Inertia swaps the exceptional pair and a lift of
Frobenius fixes it and swaps all ordinary pairs simultaneously.

**Theorem M32 (One pair trace and recovery of the relation).**
The graph \(\Gamma\) is connected if and only if \(L(R)\notin\mathbb Q\)
for every graph \(R\) other than the empty and complete graphs.
For the existence of a rational witness it suffices to test the
following partitions, taking all within-block edges.

* Two blocks, each fixed by \(G\), if the action is intransitive.
* \(q\) equal blocks of size \(b=d/q\), \(1<q<d\), permuted by \(G\),
  if the action is transitive.

Moreover, for **any** partition \(\pi\), writing \(C\) for its blocks,
put
\[
 x_j(\pi)=\sum_C\left(\sum_{i\in C}\lambda_i\right)
                    \left(\sum_{i\in C} a_j(f_i)\right),
                  \qquad 1\le j\le d .                         \tag{60}
\]
These coordinates are all rational exactly when the partition is
\(G\)-invariant. In that case they are integers determining the
partition over the splitting field. Given such a column, the number
of blocks is computable by rational linear algebra.

*Proof.* First, **all geometric subset sums** of the \(\lambda_i\)
are distinct, even modulo \(2^{4d+1}\) in the valuation ring.
At the first differing slope \(s\) the signed difference has valuation
\(s\) for a singleton or an ordinary pair, by linear independence of
the two ordinary residues over \(\mathbb F_2\). For the exceptional
pair the valuation is \(s,s+1\) or \(s+3/2\). Later slopes cannot
cancel this, and the exceptional slope is at most \(4d-2\).

If \(L(R)\) is rational, subtract its image under any edge swap
\((a\,b)\) of \(\Gamma\). The result is
\[
  0=(\lambda_a-\lambda_b)
        \sum_{u\ne a,b}(1_R(a,u)-1_R(b,u))\lambda_u .
\]
Subset separation shows that the swap preserves \(R\). Edge swaps
on a connected graph generate the symmetric group, by conjugating
along paths. Hence connectivity would force \(R\) empty or complete.
This implication uses the swaps alone. We do not need to infer
invariance under all of \(G\) from a rational scalar.

Conversely, if \(G\) is intransitive take an orbit and its complement.
One block contains both ends of \(\tau\). If \(G\) is transitive and
\(\Gamma\) disconnected, its components are permuted transitively
and have common size at least two. In either case the within-block
graph is nonempty, proper and invariant, so its trace is rational.
This also proves that connectivity is equivalent to \(G=S_d\).
In both choices every transposition in \(G\) acts within a block,
since moving an entire block in the second case moves at least four
vertices.

Use the rational Hecke algebra \(A\), order \(\mathbb T\) and basis
\(T_1,\ldots,T_d\) of [M1](MAEDA_PERIOD_ORDERS.md).
Let \(F=(\operatorname{Tr}(T_iT_j))\) be the regular trace matrix.
Over a splitting field the element
\[
             Y=\sum_j (F^{-1}x)_j T_j
\]
takes the value \(\sum_{u\in C}\lambda_u\) at every \(i\in C\),
by pairing with the basis. Subset separation gives different values
on different blocks. Thus a rational column gives a rational \(Y\)
whose fibres are exactly the blocks, so \(G\) permutes them.
The converse follows by summing algebraic integers in (60).
The rank of \(1,Y,\ldots,Y^{d-1}\) is the number of distinct
values by Vandermonde interpolation. In fact **any** rational \(Y\)
giving a rank strictly between 1 and \(d\) certifies disconnection,
whether or not its proposed column was genuine. \(\square\)

### A shorter list using only powers of the one operator

Here is a second way to separate relations. It applies even to
directed zero-one matrices \(R\), with loops allowed. Put
\[
 X_a(R)=\sum_{i,j}R_{ij}\lambda_i^a\lambda_j,\qquad
 r=\min\{n\ge1:3n(n-1)\ge4d\}.
\]
The \(2r\) traces for \(a=3j+1,3j+2,\ 0\le j<r\), taken respectively
modulo \(2^{4d(a+1)+2}\), distinguish all these matrices.
For symmetric relations the off-diagonal terms are symmetric
combinations on unordered pairs. For a partition including its
diagonal, \(X_1=\operatorname{Tr}(T_2^2)+2L\).

Indeed, for two different matrices let \(D_i\) be the difference
of their row sums weighted by the \(\lambda_j\). For every slope
with a nonzero row difference set
\(b_s=\min_{i:s_i=s}v_2(D_i)\). By M32, \(3\le b_s\le4d\).
Consider the lower envelope of the lines \(sa+b_s\).
If it has no breakpoint in \((3j,3j+3)\), one slope wins at both
test exponents there by a margin of at least two, by the slope gaps.
At one of these exponents the winning contribution has valuation
at most \(sa+b_s+3/2\). For a singleton this is immediate. For
a pair divide out \(2^{sa}\) at each exponent. The two successive
rows in the scaled roots have determinant of valuation at most
\(3/2\), so inversion gives the assertion. Thus one difference is
detected at the stated precision. Otherwise there is a breakpoint
in every such interval. As the minimizing slope drops at a positive
breakpoint \(\alpha\), the intercept increases by at least
\(2\alpha\). Its total increase would exceed
\(2\sum_{j<r}3j=3r(r-1)\), impossible.

In particular rationality of the shorter list also detects invariance:
apply each \(g\in G\) and compare the two exact lists. The saving
in the number of coordinates costs height. By [Deligne's bound as
in (52)](MAEDA_TRACE_SIEVE.md#what-is-read-at-two),
\(|X_a|\le d^2(2\cdot2^{(k-1)/2})^{a+1}\).

## A denominator forced by disconnection

For a partition chosen as in M32 let \(q\) count its blocks and write
\(P_C\) for the idempotent
of a block over the splitting field. Define
\[
 J=\sum_C P_C\otimes P_C\in A\otimes_{\mathbb Q}A,\quad
 M=\min\{n\ge1:nJ\in\mathbb T\otimes_{\mathbb Z}\mathbb T\}.
\]
The tensor is rational by invariance. Its values are the indicator
of the relation including the diagonal, so (60) is the trace against
\(T_2\otimes T_j\). Let \(t\) be the largest Hecke index occurring
among the \(P_C\). Put \(w=(k-1)/2\) and write \(t_i\) for the
positive Smith factors of \(F\) in divisibility order.

**Theorem M33 (Odd denominator of a block relation).**
If \(\Gamma\) is disconnected, either choice of witness in M32
when applicable satisfies \(t>d/1024\) and
\[
 \frac{e^{-0.7k}t^{k-1}}{2^{12(t-1)+3}}\ \le\ M_{\rm odd}
 \ \mid\ \left(\prod_{p>2}p^{\lfloor v_p(t_{d-1}t_d)/2\rfloor}\right)^2 .
                                                               \tag{61}
\]
In particular a limsup strictly below \(1/2\) for the logarithm
of the **unsquared** product divided by \(k\log k\) along an
unbounded sequence suffices for eventual \(S_d\) there.

*Proof.* We first control the loss in passing to individual eigenlines
at two, then compare the real and odd sizes of the tensor.

### The scaled eigenlines and support

In the basis \(64^i h_i,\ h_i=\Delta^i E_4^{k/4-3i}\),
[BC1, final classical factorization](BUZZARD_CALEGARI.md#returning-to-the-classical-space)
gives an integral change of basis over \(\mathbb Z_2\) after which
column \(j\) of \(T_2\) has valuation at least \(s_j\).
For a root of slope \(s\), every cofactor of \(\lambda I-T_2\)
therefore has valuation at least
\[
                    \sum_j\min(s,s_j)-s .
\]
By EM3 (20) and its proof, the valuation of the derivative of the
characteristic polynomial at this root equals this quantity, plus
\(3/2\) for an exceptional root. The adjugate formula for its
line projector \(P_\lambda\) now bounds all entries below by
valuation \(-3/2\), also after undoing the integral conjugation.
Returning to the unscaled basis gives
\[
           -v_2(a_1(P_\lambda h_i))\le 6(i-1)+3/2.              \tag{62}
\]
Since \(a_1(T_j h_i)=a_j(h_i)\) is unit triangular, the
coordinates of any sum of line projectors supported through
\(t\) have valuations at least \(-6(t-1)-3/2\). This proves
\(v_2(M)\le12(t-1)+3\).

This also gives a linear precision for (60). The coordinates of
\(P_\lambda\) pair with the column \(x\) to give its block sum.
At precision \(2^{10d-4}\) on \(x\) the resulting valuation precision
is at least \(10d-4-6(d-1)-3/2>4d\). Thus M32 recovers every row,
even for partitions defined only over the local splitting field.

We detail the extension of [M25](MAEDA_SQUARE_ZERO.md#linear-support-in-the-dyadic-weights)
because \(k\) here is **not** a power of two. Its preliminary
rank lemma M24 still holds. The proof uses the reductions
\(h_i=\Delta^i\bmod 2\), the odd Hecke generation of
[M2](MAEDA_PERIOD_ORDERS.md), and the height estimates of
[M13](MAEDA_PROJECTORS.md#transition-costs-in-the-integral-cusp-basis),
all valid for \(4\mid k\). The halving estimate (46) uses only
M13 (22). The weight-specific line estimate in (47) is replaced by
\[
       -v_2(a_1(P_\lambda h_i))\le js+6i/2^j\qquad(j\ge0).
\]
Indeed (62) is at most \(6i\), and for an entry of \(T_2^j\)
in row \(l\), column \(i\), of valuation \(u\), (46) gives
\(6l-u\le6i/2^j\). Apply the left eigenvector equation as in (47).

The block containing the slope-three singleton is fixed by the
dyadic decomposition group. Its projector \(P\) is defined over
\(\mathbb Q_2\). Suppose its last index \(l\le d/1024\).
In (45) write \(2^cP=\sum_j T_2^j A_j\), with \(c\) minimal,
\(b_j\) the minimum coefficient valuation of the odd-index \(A_j\).
Then \(c\le6l\) by triangularity. If \(b_0\le c\), the product
\(A_0(A_0-2^c)\) divided by \(2^{2b_0}\) has rank \(>0.53d\)
modulo two by M24 unless \(b_0=c\) and \(2^{-c}A_0\equiv1\).
Yet the product before division is \(T_2\) times an integral
operator by the projector equation. By (46) the rank after
division is at most \(d/2+b_0/3\le d/2+2l<0.53d\).
Complement in the exceptional case. We now have \(b_0>c\).

At the largest selected slope \(\beta\), evaluation gives
\(\beta\le c\). The rank of the projector is at most \(\beta\),
since slopes start at 3 with gaps at least two and multiplicity
at most two. Put \(N=\lceil\log_2(6l/\beta)\rceil\).
The new (47) applied to each selected line yields \(c\le(N+1)\beta\).
For \(D_j=\lfloor d/2^j\rfloor\ge16\beta\) the induction (49)
is unchanged. Indeed if \(b_j<D_j/2\), earlier terms vanish modulo
\(2^{b_j+1}\). Discard rows through \(d/2^{j+1}+b_j/6\) to remove
later terms, divide by \(2^{b_j}\) and reduce. The rank left is
\(>7D_j/60-1/2>\beta\) by M24 applied after halving, a contradiction.
Here \(\lfloor l/2^j\rfloor\le D_j/1024\) and only nonzero terms
are tested. Since \(2^N<12l/\beta\), we have
\(d/2^{N+1}>42\beta\). Thus \(b_j\ge D_j/2\ge(N+2-j)\beta\)
through \(j=N+1\) for terms present. Evaluating at \(\beta\)
forces \(c\ge(N+2)\beta\), impossible. This proves \(t>d/1024\).

### Real size and odd denominators

Write \(c_C=[T_t]P_C\). All columns of the eigenvalue matrix are
real in a real embedding. Hence \(u=[T_t\otimes T_t]J=\sum_C c_C^2\)
is positive and rational. Because \(t>1\), \(\sum_C c_C=0\).
Choose signs on the blocks so that \(V=\sum_C\pm P_C\) has last
coefficient \(\sum_C|c_C|\). This is a Petersson isometry and
\(a_1(Vh_t)=\sum_C|c_C|\). The strip and norm estimates in the
[proof of M11 (17)](MAEDA_PROJECTORS.md#the-global-obstruction)
give
\[
  \left(\sum_C|c_C|\right)^2\le2e^{0.7k}t^{1-k},\qquad
  0<u\le\tfrac12\left(\sum_C|c_C|\right)^2 .
\]
For the latter bound the two signs have equal total mass. Since
\(Mu\) is a positive integer, (62) now gives the lower bound in (61).

At an odd prime write \(a_i=v_p(t_i),\ A_0=a_d,\ a=a_{d-1}\).
We must allow **geometric** projectors with fractional coordinate
valuations. For any basis index \(j\), let \(y=T_j^\vee\) be
trace-dual to \(T_j\). Then
\[
           [T_j]P_C=\sum_{\sigma\in C}\sigma(y).
\]
In a local integral basis diagonalizing the trace form as in
[M20](MAEDA_DYADIC_EXPONENT.md#what-is-left-for-a-rational-splitting),
row \(i\) of multiplication by \(y\) has valuation at least
\(-a_i\), since \(\operatorname{Tr}(y\,\mathbb T_p)\subseteq\mathbb Z_p\)
and the order \(\mathbb T_p\) is closed under products.
Thus the coefficient of degree \(d-l\) of its characteristic
polynomial has valuation at least \(-\sum_{i>d-l}a_i\), by
principal minors. For \(l=1\) it is integral, and for \(l=2\)
the bound \(-A_0\) follows from
\[
       2e_2(y)=(\operatorname{Tr}y)^2-\operatorname{Tr}(y^2),
           \qquad \operatorname{Tr}(y^2)=(F^{-1})_{jj}.
\]
It follows that \(-v_p(\sigma(y))\le(A_0+a)/2\), strictly if
\(A_0>a>0\). Indeed the degree-\(d\) term would otherwise be
uniquely minimal at that root, using
\((A_0+(l-1)a)/l<(A_0+a)/2\) for \(l>2,\ A_0>a\)
and the improved quadratic bound for strictness when \(a>0\).
A zero value satisfies the bound automatically.

All entries of \(J\) are rational sums of products of two such
block coordinates. Hence the exponent is at most \(A_0+a\),
strictly less when \(A_0>a>0\). This gives the floor in (61)
unless \(a=0\) and \(A_0\) is odd. In that case
[M23](MAEDA_SQUARE_ZERO.md#odd-primes-of-trace-corank-one)
gives an étale part and a single quadratic \(x^2=u_p\) with
\(v_p(u_p)=A_0\). The étale part splits integrally over an
unramified extension by lifting the residue idempotents. Inertia
swaps exactly the two quadratic roots. They are in the same block
by M32, so every block projector is integral after the unramified
extension, even if other blocks move under Frobenius. Thus
\(v_p(M)=0\) here. This completes (61). \(\square\)

There is an additional bound when there are many blocks. In the
two-block case the two \(c_C\) are opposites, and for the transitive
component partition they are conjugate. In either case all are
nonzero. For \(n=\prod_C c_C\in\mathbb Q^\times\), put
\(S_q(p)=\sum_{i>d-q}a_i\). Then
\[
 \left(\frac{q\,t^w}{\sqrt2\,e^{0.35k}\,2^{6(t-1)+3/2}}\right)^q
       \le \operatorname{den}(n)_{\rm odd}
       \ \mid\ \prod_{p>2}^{*}p^{S_q(p)} .                     \tag{63}
\]
Here the star drops primes with \(a=0,\ A_0\) odd. Indeed the
left side follows from the same signed bound by AM–GM and (62).
For the right side take \(y=T_t^\vee\) above. All \(q\)-minors
of multiplication by \(y\) have valuation at least \(-S_q(p)\)
by the row bounds. Thus its \(q\)-th exterior power scaled by
\(p^{S_q(p)}\) has integral eigenvalues. Expanding \(n\) selects
one embedding from each of \(q\) disjoint blocks, so every product
is among the unscaled eigenvalues. At the dropped primes we already
proved integrality. In particular a prime with just one positive
Smith valuation contributes at most that valuation to this product
denominator, independently of \(q\).

## Keeping the same partition at each place

The local records below can use actual partitions over a local
splitting field. They need only be stable as partitions under the
decomposition group. In the intransitive case of M32 require the two
blocks individually stable. In the equal-block case the two dyadic
singleton roots lie together. Indeed their blocks are fixed by
Frobenius, the ramified pair stays together, and ordinary pairs
contribute an even number of vertices to a fixed block. Since
\(b\) is even the two singletons cannot be separated.

For either shape take the scalar \(L\) or any coordinates of (60).
Use the **same local partition** for every coordinate, including any
local denominator exponent of \(J\). Put
\[
  Q=\operatorname{Tr}(T_2^2),\quad T=\operatorname{Tr}(T_2).
\]
Then \(2L+Q=\sum_C(\sum_{i\in C}\lambda_i)^2\).
Apply Cauchy–Schwarz first across blocks and then within them.
With \(b_*\) the largest block size, this gives
\[
   \frac{T^2/q-Q}{2}\le L\le \frac{(b_*-1)Q}{2}.                \tag{64}
\]
For \(x_j\) use the integral bound
\[
              B_j=\lfloor 2d^2\tau(j)(2j)^w\rfloor,             \tag{65}
\]
where \(\tau(j)\) counts divisors. This follows by summing
[the bound in M27 (52)](MAEDA_TRACE_SIEVE.md#what-is-read-at-two).
At every tested place the invariant sums are local integers.
For a tuple of records modulo \(p^{h_p}\) put \(H=\prod p^{h_p}\).
If \(z\) is the Chinese remainder for one coordinate with integer
bounds \(l,u\), the test is
\[
                  l+((z-l)\bmod H)\le u.                      \tag{66}
\]
Use the least nonnegative remainder. Every global witness must
pass simultaneously. A single interval success need not descend.

**Corollary M34 (Reconstruction at the odd denominator).**
For all sufficiently large \(m\), a tuple of odd records for a
witness of M32 at all primes of \(M_{\rm odd}\), with \(h_p=v_p(M)\)
and the full column (60), determines at most one global partition.
No listing at two is required. The following finite test for
disconnection also works for small \(m\).

* Take all odd primes allowed by (61), and any additional test
  places. For each shape list the local choices and their exact
  denominator exponents \(e_p\) at the odd primes. Discard a tuple
  if \(\prod_{p>2} p^{e_p}\) is below the lower bound (61) for
  every integer \(d/1024<t\le d,\ t>1\). This comparison can be
  weakened or omitted.
* For retained tuples start with the odd precisions \(e_p\).
  If necessary use a fresh place or add digits until \(H>2\max_j B_j\).
  Compute each \(x_j\) by (66), rejecting any failure. Test whether
  the resulting \(Y\) in M32 has rank of powers strictly between
  1 and \(d\).
* Disconnection is equivalent to at least one such rank success.
  Further simultaneous tests, for instance (64), can be imposed
  as long as all global witnesses are retained.

*Proof.* For the actual partition, (61) gives
\(\log M_{\rm odd}\ge k\log k-O(k)\), whereas
\(\log(2\max B_j)\le(k/2)\log k+O(k)\). Hence the original
precisions already suffice eventually. Each bounded coordinate is
unique and M32 proves recovery. At any weight a true witness
produces a tuple and the required rank. Conversely a successful
rank supplies an invariant partition by the fibres of \(Y\).
This suffices even if those fibres do not realize the prescribed
local records. All lists are finite. For instance one can work
in the splitting field with a prime above each \(p\), enumerate
the finite set of partitions fixed by its stabilizer, and compute
coordinates by solving trace equations. Testing the exact
denominator needs only finite precision since the cap in (61)
applies to the global witnesses. Locally one may impose this cap
as a filter, rejecting choices not integral after scaling by it.
\(\square\)

As in [M28](MAEDA_TRACE_SIEVE.md#putting-the-local-upper-bounds-on-the-same-integers),
a less expensive sufficient test is to fix a shape and trace
precisions, and for each bounded integer vector take the **largest
matching exponent** at each odd prime allowed by (61), capped there.
Reject a missing list, including any mandatory dyadic test. Multiply
the corresponding prime powers and maximize over vectors and shapes,
using 1 for an empty maximum. Call this number \(U_k\) for the
specified coordinates, places and precisions. This bounds \(M_{\rm odd}\) from
above in the disconnected case. A limsup of \(\log U_k\) divided
by \(k\log k\) strictly below 1 would suffice. The missing step
is an estimate on this maximum for an unbounded sequence. Even a
large reduction in the number of tuples does not prove that estimate.

## A three-place exclusion in dimension 32

**Proposition M35 (Pair trace at weight 388).**
For \(k=388\) the trace test (64)–(66) excludes disconnection
using \(2^{22},751^{19},1543^{19}\). At one fewer binary digit two
tuples pass. With the stated precisions every pair of places allows
every tuple of its local traces of the same block size. Thus the
graph is connected and the \(T_2\) group is \(S_{32}\).

*Proof by exact calculation.* The [checker](check_maeda_pair_traces.py)
forms \(f=\det(X-T_2)\) using [the integral Fourier construction of
M15](check_maeda_projectors.py). At each odd prime the reduction
has two distinct irreducible factors of degree 16. Thus each local
orbit has length 16. If the action is globally intransitive, the
two orbits must both have size 16. This case is therefore included
by testing equal blocks of size \(b=2,4,8,16\).

More generally, on two cycles of length \(d/2\) there are exactly
\(q+1\) invariant partitions into \(q=d/b\) blocks of size \(b\)
for these powers of two. The blocks met by one cycle form a
single orbit. If the two block orbits are disjoint, each cycle
splits by positions modulo \(q/2\), uniquely. Otherwise each
cycle splits by positions modulo \(q\), and the relative shift of
the two lists is arbitrary modulo \(q\). This proves exhaustion.

For each odd \(p\) the checker verifies the factorization by
multiplication and the tests \(X^{p^{16}}=X\) and
\(\gcd(X^{p^8}-X,g)=1\) modulo each factor \(g\). These suffice
since every proper divisor of 16 divides 8. Lift one monic factor
to define the unramified ring modulo \(p^{19}\). In its residue
field generate the two orbits by \(p\)-th powers, then lift each
root of \(f\) by Newton iteration. The checker verifies the 32
distinct reductions and each equation at full precision. Simple
roots lift uniquely, so these labels give exactly the local
Frobenius action as in [Ghitza–McAndrew, Lemma 2.1](https://arxiv.org/pdf/1207.3480).
Summing within-block products gives \(q+1\)
distinct scalar residues in the base ring at each prime.

At two the first six slopes are \(3,9,9,17,17,27\), by EM3
with the first coefficient heights \(0,3,12,21,38,55,82\).
These indices precede the exceptional pair. Write \(e_i=(-1)^i[X^{32-i}]f\) and
\[
 U=\lambda_2\lambda_3,\quad W=\lambda_1(\lambda_2+\lambda_3),
 \quad Z=\lambda_1(\lambda_4+\lambda_5).
\]
Through precision \(2^{22}\) these are the only possible contributions.
The block of 1 contains 32, so it contains either both or neither
of each ordinary pair. To compute the three contributions use
\[
 U\equiv e_3/e_1,\qquad Z\equiv e_4/U,\qquad W\equiv e_2-U-Z
                                               \pmod{2^{22}} .
\]
Indeed \(e_3-\lambda_1 U\) has valuation at least 29 and
\(e_1-\lambda_1\) at least 9, so the first quotient is correct
even modulo \(2^{24}\). Also \(e_4-UZ\) has valuation at least
46 and \(v_2(U)=18\). Knowing \(U\) modulo \(2^{22}\) gives
four digits of its unit, sufficient since \(v_2(Z)=20\).

The dyadic list uses \(iU+jW+lZ\) with binary flags,
\(j\le i,\ 2+2(j+l)\le b\). For \(b=16\) both blocks are fixed
by Frobenius, so \(i=1\). These conditions suffice for the list:
if \(i=0\), use two exchanged blocks filled with one member each
from \(b\) ordinary pairs including the slope-nine pair, avoiding
the slope-17 pair. Otherwise use only fixed blocks. Fill remaining
fixed slots two at a time with intact pairs including the ramified
one, keeping the specified pairs outside the singleton block when
their flags require this. At most two intact pairs
need to stay outside that block. Even for \(b=8\)
with exchanged blocks eight outside fixed slots remain.

| \(b\) | Binary residues at either precision | Residues per odd place | Tuples | Hits at 21 bits | Hits at 22 bits |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 17 | 578 | 1 | 0 |
| 4 | 5 | 9 | 405 | 0 | 0 |
| 8 | 6 | 5 | 150 | 1 | 0 |
| 16 | 4 | 3 | 36 | 0 | 0 |

The two hits at 21 bits have residues \(0,659456\) respectively
at two. The checker tests (66) on all 1169 tuples at each precision.
In each row the number of integers in (64) lies between the largest
two-place modulus and the full modulus, strictly below the latter.
Thus removing any one place makes every remaining tuple feasible
for this scalar test. \(\square\)

### Replay and scope

From the repository root with CPython 3.12.3, python-flint 0.9.0
and FLINT 3.6.0 run

    .venv/bin/python research/arithmetic/check_maeda_pair_traces.py

The internal run gave the table and printed both surviving integers
at 21 bits. Controls compare with direct invariant partitions on
two four-cycles, test interval endpoints by exhaustive small CRT,
check the first two power sums against the matrix and reject a
corrupted lift. No independent replay, formal verification or
external review is recorded. Review should check the geometric
subset argument, the two distinct uses of rationality in M32,
the change of weights in the support proof, geometric denominators
at ramified primes, and the coverage and precision in M35.
