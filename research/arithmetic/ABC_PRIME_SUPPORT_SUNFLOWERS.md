# Exact sunflowers of primitive abc prime supports

Polynomial-size families of primitive triples admit exact support
sunflowers by the published sunflower bound. For fixed petal count,
the sunflower tuples retain the full product exponent. At the
small-budget endpoint the effective price bound also makes their
common core arbitrarily light in logarithmic radical weight.

## Extraction and counting at bounded support size

Let \(F\) be a finite family of distinct positive primitive triples
\(E=(a,b,c)\) with \(a+b=c\), and let \(P(E)\) be the set of primes
of \(abc\). Suppose \(|P(E)|\le k\), with \(k\ge 2\). For a finite
prime set \(S\), write \(R(S)=\prod_{p\in S}p\).

On any fixed support there are at most \(2^{16k+8}\) rows, even
without a height bound. Indeed \((a/c,b/c)\) is a solution of
\(x+y=1\) in the product of two copies of the positive rational
\(P(E)\)-unit group. This group has rank at most \(2k\) in
\((\mathbb C^\times)^2\). Theorem 1.1 of Beukers and Schlickewei
bounds the solutions in its \(\mathbb Q\)-closure by \(2^{16k+8}\). The two ratios recover the unique primitive positive triple.
[Beukers and Schlickewei, Theorem 1.1](sources/beukers-schlickewei-s-units.pdf)

Colour the primes independently by the three letter roles. A row
agrees with the colouring with probability \(3^{-|P(E)|}\), since
primitivity puts each prime on exactly one letter. Some colouring
retains at least \(3^{-k}|F|\) rows. Keep one row per support among
these. Distinct supports remain, numbering at least \(|F|/D_k\),
where \(D_k=3^k2^{16k+8}\). Every shared prime in the retained
family is on the same role across the rows.

Bell, Chueluecha and Warnke's Theorem 1 ensures an \((r+1)\)-petal
sunflower in a sufficiently large family of distinct \(k\)-sets.
It applies to sizes at most \(k\) by padding each set with its own
private symbols, which preserve the pairwise intersections. The
unpadded sunflower has at most one empty petal because the
supports were distinct. Thus, for an absolute constant \(A\),
every subfamily of size at least
\[
       M(k,r)=1+\bigl\lceil D_k(A(r+1)\log(k+1))^k\bigr\rceil
\]
contains \(r\ge2\) rows whose supports have the same pairwise
intersection \(C\), with nonempty disjoint petals \(P(E)\setminus C\)
and with the same letter role for each core prime. The preprint
*An exponential bound for sunflowers*, Theorem 1.1, would replace
\((A(r+1)\log(k+1))^k\) by \(B_{r+1}^k\). At fixed \(r\) this
gives a conditional threshold \(\exp(O_r(k))\) for the rows,
compared with the published \(\exp(O_r(k\log\log(k+2)))\) bound.
[Bell–Chueluecha–Warnke, Theorem 1](sources/bell-chueluecha-warnke-sunflowers-2009.09327v2.pdf)
· [OpenAI, Theorem 1.1, 24 November 2026](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/An-exponential-bound-for-sunflowers-November-24-2026/paper.pdf)

Put \(N=|F|\), and let \(M=M(k,r)\le N\). Every \(M\)-subset
contains one of the specified unordered sunflowers. Each
sunflower belongs to \(\binom{N-r}{M-r}\) such subsets, so there
are at least \((N)_r/(M)_r\) sunflowers, with falling factorials.
For height \(c\le X\) the product \(abc\le X^3\). A product of
\(j\) different primes is at least \((j+1)!\), so one may take
\(k=O(\log X/\log\log X)\) as a uniform support-size cap. At fixed
\(r\) the published \(M\) is
\(X^{o_X(1)}\). Therefore \(N\ge X^d\) for fixed \(d>0\)
guarantees at least \(N^r X^{-o_X(1)}\) ordered sunflower tuples.
Even for growing \(r=\lfloor(\log X)^b\rfloor\), the published
bound gives existence for sufficiently small \(b>0\) depending
on \(d\). For a family where every core is heavy, take prime \(X\)
and all \((a,X-a,X)\) with \(1\le a<X\). Every row is primitive
and puts \(X\) in its support, so every core has radical at
least \(X\).

## Light cores at the small-budget endpoint

Take \(n=X^L\) in the height-first convention. Let \(F\) satisfy
the global or fixed-letter hypotheses of the
[private packet bound](ABC_GROWING_PRIVATE_PRIME_PACKETS.md#growing-selections-and-uniform-pool-avoidance).
The support under consideration consists of all three roles in
the global case and only the free roles in the fixed-letter case.
For each fixed \(0<\xi<1/4\) and fixed \(r\ge2\), choose the
near-saturation deficit \(\delta\) and fixed budget \(L\)
sufficiently small. Then there are at least \(N^r X^{-o_X(1)}\)
ordered sunflower tuples with \(R(C)<n^\xi\) in the indicated
support. In the fixed-letter case the support of the fixed
letter can be adjoined to the core to recover the full supports.

For each anchor row, give price zero to its support primes and
leave the other prices at \(\log_X p\). The anchor pool has
polynomial height, so these prices satisfy (EB3) uniformly.
If the anchor shares radical at least \(n^\xi\) with a new row,
then the global priced cap drops to \((1-\xi)L\). The bound (EB5)
gives exponent \((1-\xi)/3+\eta+\varepsilon/L\) in base \(n\).
On a fixed-letter fibre at least one free role receives discount
\(\xi L/2\), so (GP4) gives exponent at most
\(1/6+\delta/2-\xi/4+\eta+\varepsilon/L\). These estimates are
uniform in the anchor. Take \(\delta,\eta,\varepsilon/L\le\xi/100\)
and \(\gamma=\xi/8\). The graph of heavy overlaps has maximum degree
\(O(N n^{-\gamma})\). This bounds the number of ordered \(r\)-tuples
with a heavy pair by \(O_r(N^r n^{-\gamma})\).
[Prescribed-pool count (EB5)](ABC_EFFECTIVE_RADICAL_BUDGET.md#fixed-supports-and-polynomial-prime-prices)
· [Fixed-letter price bound (GP4)](ABC_GROWING_PRIVATE_PRIME_PACKETS.md#high-recurrence-at-the-global-and-fixed-letter-exponents)

In a fixed-letter fibre the full support is the union of the free
support and one fixed disjoint prime set. The extraction and
counting argument still applies to the free sets, using the
subpower multiplicity bound for their corresponding full
supports. Now subtract the heavy-pair bound from the fixed-\(r\)
sunflower count. A fixed power saving in \(n\) dominates the
subpower density loss at fixed \(L\), which proves the assertion.
The same subtraction permits any additional forbidden event of
size \(O(N^r n^{-\kappa})\) for fixed \(\kappa>0\). For example,
this applies to a fresh-radical test on a balanced tuple when the
slot families and forms satisfy (TN1) and the near-saturation
deficit is sufficiently small relative to its power saving.
[Fresh radical bound (TN1)](ABC_TENSOR_NORM_FRESH_RADICALS.md#statement)

At late enough budgets every prescribed polylogarithmic petal
count \(r=\lfloor(\log X)^b\rfloor\) with fixed \(b>0\) is possible
with the same core cap. First discard rows with more than
\(u L\log X/\log\log X\) primes in the indicated support, for a
fixed \(u>0\) to be chosen. In the global case this is the
many-prime saving after (EB6). In the fixed-letter case that same
price choice saves \(uL+o_X(1)\) across the free supports, and
(GP4) uses the free role with at least half the discount. In both
cases only a power-smaller fraction is discarded by taking
\(\delta\) and the count allowances small compared with \(u\).
Then greedily take an independent set in the heavy-overlap graph.
Its maximum degree bound and the remaining \(N(1-o(1))\) rows give
\(\gg n^\gamma\) rows in the independent set, reducing \(\gamma\)
if needed so that \(N\ge n^\gamma\). The supports have size at
most \(u L\log X/\log\log X\), up to rounding. The logarithm of
the published threshold in this independent set is at most
\((u(b+2)+o_X(1))L\log X\). Choose \(u(b+2)<\gamma/2\) before the
deficit and allowances to obtain the desired sunflower.

## Use in tuple constructions

The full prime powers over the petals give pairwise coprime
moduli. For fixed \(r\) their product has polynomial height. Core
primes can occur to high powers, since the core bound concerns
their squarefree product. Each row is an original additive
relation. Overlapping rows of a
[shared-value box](ABC_SHARED_BOX_PRIVATE_PRIME_SUPPORT.md) obey
additional cross-incidence conditions that the tuple extraction
does not impose.

In the shared-scale decoding of (SS3), (SS6), and (SS7), take the
distinct physical rows to be an exact sunflower of full supports.
Use each physical row at most once per marked role. Its different
roles have disjoint support, so every prime in the decoder's shared
record \(J\) belongs to the core \(C\). With one known anchor,
\(J\) is among the \(2^{|P(E)|}=X^{o_X(1)}\) subproducts of its
support. The shared-prime factor \(n^\sigma\) in these lists can
then be replaced by \(X^{o_X(1)}\), with the other hypotheses and
costs of each decoder. With two known anchors their intersection
determines \(C\), and \(J\) still ranges over its subproducts.
Averaging the fixed-\(r\) count gives one anchor with at least
\(N^{r-1} X^{-o_X(1)}\) completions, paying one row in the tuple
exponent. This conditioned history count gives no positivity or
incidence lower bound for the signed comparison.
[Shared-scale decoding and marked roles](ABC_SHARED_SCALE_BILINEAR_TREE_HISTORIES.md#coordinating-the-three-original-roles)

A positive degree-two identity in the three products of the input
letters preserves the full original prime powers in their roles after
primitive normalization. In the fixed-parameter near-saturation regime
its three residual factors supply disjoint fresh radicals.
[Product transfer and fresh radical bound](ABC_SUNFLOWER_PRODUCT_TRANSFER.md)
