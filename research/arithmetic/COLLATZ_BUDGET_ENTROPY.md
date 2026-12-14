# A strict entropy constraint on integer Collatz paths

The elementary count by parity words has a limiting case. If
there are about \(b^d\) distinct inputs on scale \(b\), it asks
for at least \(d\) bits of parity entropy per step. We show that
**equality is impossible** for paths tight on this scale. This
also gives a strict gap from a variational bound for the loss
in the [minimum budget](COLLATZ_BUDGET_MINIMUM.md), even allowing
paths to spend time arbitrarily far above their minimum.

The main arithmetic point is that one can use longer words than
are needed to distinguish the starts. The extra digits impose an
additive constraint on four interior pieces of the parity word.
Saturating the elementary count would force these pieces to have
almost maximal additive energy. We show that this brings a fair
coin component into the limiting parity law, incompatible with
the drift at bounded relative heights.

## Results

Write \(x_{i+1}=(3^{w_i}x_i+w_i)/2,\ w_i=x_i\bmod 2\).
Use \(T\) consecutive distinct positive integer inputs, with
\(T\to\infty\), and a lower bound \(x_i\ge b\to\infty\) such that
\[
             \liminf \frac{\log T}{\log b}\ge d>0.            \tag{1}
\]
Take natural logs except where a base is specified. The empirical
parity law records the frequencies of all fixed binary blocks at
uniformly sampled dates, ignoring incomplete end blocks. Its limits
are stationary. For a stationary binary law \(\mu\), let
\(h(\mu)=\inf_m H_\mu(w_0,\ldots,w_{m-1})/m\) in **bits**, with
\(H\) Shannon entropy to base two. Subadditivity makes the infimum
the limit.

**Theorem (strict entropy).** If \(x_i/b\) is tight at a uniform
date, then every limiting parity law \(\mu\) satisfies
\[
                           h(\mu)>d.                         \tag{2}
\]
Tightness means that the upper limiting fraction above \(Kb\)
tends to zero as \(K\to\infty\). No ergodicity or rate of convergence
of the block frequencies is required. The theorem concerns the
entropy of the limiting law. A single finite word repeated
periodically always has entropy rate zero.

There is also a comparison without tightness. Put
\(\alpha=\log_3 2\). Consider stationary processes on
\((z_i,w_i)_{i\in\mathbb Z}\) satisfying
\[
        0\le z_i<\infty,\qquad w_i\in\{0,1\},\qquad
                  z_{i+1}=z_i+w_i-\alpha .                   \tag{3}
\]
Define
\[
 \mathcal B(d)=\sup\{\mathbb E 3^{-z_0}:\ (3)
                         \text{ holds and }h(w)\ge d\}.
\]
This is a symbolic problem, with no congruences or integer starts.
The logarithmic height of an integer path above \(b\) has an extra
term \(O(1/b)\) per step compared with (3).

**Theorem (gap from the symbolic optimum).** For \(0<d\le1/5\)
there is \(\delta(d)>0\) such that all sequences in (1) satisfy
\[
            \limsup \frac1T\sum_{i<T}\frac b{x_i}
                           \le\mathcal B(d)-\delta(d).         \tag{4}
\]
In particular even solving the entropy-constrained symbolic
optimization exactly would still overestimate how much can be
spent by distinct integers. No effective size of this gap is
claimed.

**Corollary (cycle minimum).** In a sequence of nontrivial
positive integer cycles of growing least shortcut period \(T\)
let \(n\) be the odd count, \(b\) the minimum,
\(D=T\log2-n\log3\), and \(b_{\rm bal}\) the minimum of the
balanced rational lap at the same \(T,n\), as defined in
[the minimum comparison](COLLATZ_BUDGET_MINIMUM.md).
Put \(d_0=1/5.054323765\). Then
\[
 \begin{split}
 \limsup bD/n
 &<\frac{\mathcal B(d_0)}{4\alpha}
 \le c_*:=\frac1{6\log2}
                   -\frac{d_0\log3-0.0541}{19.5}<0.232077,\\
 \limsup b/b_{\rm bal}&<6(\log2)c_*<0.965181 .                \tag{5}
 \end{split}
\]
The strict inequality before the symbolic bound is independent
of the numerical estimate of that bound. The latter uses the
earlier weighted run argument. This is an asymptotic restriction
and does not exclude all cycles.

## Sources and distinction from previous bounds

[Weaver, paper 181 v1, Theorem 2 and §§4.1–4.3](https://rstation.ai/problems/collatz/papers/181/v1)
obtains positive occupation above specified multiples of a
floor for cycles and certain near returns. We use its four-piece
Fourier argument and separation of signed numerators. There the
energy estimate uses small explicit component alphabets. Here the
four families can be arbitrary subsets of words of fixed count.
The proof below works with the equality case of an entropy bound
on their energy. [Weaver, paper 28 v3, Theorem A and §7](https://rstation.ai/problems/collatz/papers/28)
uses entropy growth and arithmetic separation for interval
compression at the critical Bernoulli exponent. Our comparison
is with the path's own limiting entropy, which can a priori be
much smaller. The energy here is that of affine numerators of
words, not of the visited integers.

## Rigidity of additive collisions

For a length \(l\) word with \(k\) ones in positions
\(0\le r_1<\cdots<r_k<l\), set
\[
        F=\sum_{j=1}^k 2^{r_j}3^{k-j}.
\]
Thus \(2^l x_l=3^k x_0+F\). At fixed \(k\), the map to
\(F\bmod 2^l\) is injective and triangular, reading from the
least significant bit. Indeed \(-3^{-k}F\bmod 2^l\) is the
unique start residue for the word. Each new bit of the source
changes the next parity by an odd multiple of that bit after
the previous halvings. Equivalently, two words first differing
at position \(j\) have numerators differing by \(2^j\) times
an odd number. The same prefix map extends to a binary tree
permutation, using the start residues for all words and the
same odd multiplier \(-3^k\).

**Lemma (a fair coin component).** Let \(A_l\) be nonempty
families of length \(l\) words, each family with a common odd
count. Suppose all words have empirical laws converging
uniformly to \(\nu\) on each fixed block, and
\(\log_2 |A_l|/l\to e\). If the number of ordered collisions
\[
    F_1+F_2=F_3+F_4\pmod{2^l},\qquad w^{(i)}\in A_l,
\]
is \(|A_l|^3 2^{-o(l)}\), then
\[
                   \nu([u])\ge e\,2^{-|u|}                  \tag{6}
\]
for every finite binary word \(u\). This holds along subsequences
and also if the hypothesis counts exact integer collisions.

Choose a uniform modular collision and write \(Y_i=F_i\bmod 2^l\).
Any triple determines the fourth. Every triple has entropy
\(3\log_2|A_l|-o(l)\), and each individual entropy is between
\(\log_2|A_l|-o(l)\) and \(\log_2|A_l|\).
Fix \(k'\ge1\) and slice these residues into consecutive chunks
of \(k'\) bits, low end first, ignoring fewer than \(k'\) final
bits. Condition each chunk on the four lower prefixes. For a
fixed triple the lower prefix of the omitted residue is already
determined by the other three. Consequently the sum, over chunks,
of the expected conditional triple entropies is at least
\(3\log_2|A_l|-o(l)-3k'\). The sum of the three conditional
individual entropies is at most \(3\log_2|A_l|\), by conditioning
on at least their own past. Thus at a uniform chunk, also
averaging over its past, the entropy defect from independence
tends to zero for every triple. The mean conditional entropy
of each coordinate tends to \(e k'\).

Take a limiting distribution of the conditional laws on
\((\mathbb Z/2^{k'}\mathbb Z)^4\), retaining the carry from
the lower prefixes. This is compact finite-dimensional
probability data. For almost every resulting law all triples
are independent, by continuity and nonnegativity of the
entropy defects. The signed sum is fixed modulo \(2^{k'}\)
by the carry. The four marginals must each be uniform on a
coset of the same subgroup. Indeed, fixing any two coordinates
in their supports leaves the other two marginals unchanged and
related by translation and possibly reflection. Varying one
fixed coordinate makes its support differences periods of
each other marginal. Thus the subgroups generated by the four
difference sets coincide, each acting transitively on its
marginal support.

A coset of size \(2^j\) fixes the low \(k'-j\) bits and makes
the last \(j\) bits uniform. By the tree permutation this holds
also for the corresponding chronological parity chunk given
its past. Formally one may retain the permutation of the chunk
in the compactness argument, as it takes only finitely many
values. The mean of \(j\) is \(ek'\). A word \(u\) of length
\(m\le k'\) therefore has expected count at least
\((ek'-m+1)2^{-m}\) inside a chunk, just using starts entirely
within the uniform suffix. Divide by \(k'\), use the common
empirical limit, then let \(k'\to\infty\). This proves (6).

## Four pieces of a longer parity word

Here is the arithmetic estimate in a form that permits arbitrary
empirical types. Use length \(N=6l\), split into six consecutive
pieces of length \(l\). Fix the two exterior words, and fix the
counts of all six words. For the interior four choose arbitrary
families \(A_j,\ 2\le j\le5\). Assume each allowed piece has
every prefix odd count within \(o(l)\) of \(\alpha\) times
its length, uniformly, also for the exterior words. Write
\(E(A_j)\) for its integer numerator collision count.

For any fixed \(0<\epsilon<1/4\), take
\(p=\lfloor(1+\epsilon)l\rfloor\). The number of concatenations
whose start residue divided by \(2^N\) lies in a fixed arc
of length at most \(2^{-p}\) is
\[
                        \ll\prod_{j=2}^5 E(A_j)^{1/4}.        \tag{7}
\]
This holds for all sufficiently large \(l\) and also by
diagonalization for \(\epsilon\downarrow0\) sufficiently slowly.
We give details to check the required independence and scale.

For an interior piece beginning at position \(u\) with \(H\)
preceding ones and \(k\) local ones, put \(m=N-u,\ v=H+k\).
Its additive contribution to the normalized residue modulo one
is \(V=Z/2^m\) where \(Z\) is the residue of \(-3^{-v}F\)
modulo \(2^m\), chosen in \([0,2^m)\). This follows by summing
\(-2^{u+r_j}3^{-(H+j)}\) in the source residue. Hence
\[
                2^m A-3^v Z=F
\]
for an integer \(A\). The prefix assumption gives
\(F\le2^{l+o(l)}\), since \(k-j=\alpha(l-r_j)+o(l)\).
Also \(m\ge2l,\ v\log_2 3\ge 2l-o(l)\), so \(A=O(3^v)\).

Quantize by \(\lfloor 2^p V\rfloor\) modulo \(2^p\). A signed
four-term collision of these quantizations gives signed sums
of \(Z,A\), adjusted by the same integral multiple of \(2^m,3^v\)
respectively, say \(Z',A'\), with
\[
 |Z'|\le4\cdot 2^{m-p},\quad |A'|=O(3^v),\qquad
                 2^m A'-3^v Z'=F_1+F_2-F_3-F_4 .
\]
If one coordinate vanishes, a nonzero right side is too large.
Otherwise use [Evertse, Theorem 2, p. 228](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf)
in [the rational form (7)](COLLATZ_BUDGET_MIXED.md) for the two
nonzero terms if their sum is nonzero. Their parts outside
\(2,3,29\) have product at most \(|A'Z'|\), and the largest
term is at least \(2^m|A'|\) and at most \(2^{O(l)}\).
Thus the absolute difference is at least
\(2^{m-o(l)}/|Z'|\ge 2^{p-o(l)}\), impossible.
This proves that quantized collisions give exact collisions.

Each quantized counting function has fourth Fourier moment
at most \(E(A_j)\) by orthogonality, with unnormalized Fourier
sums and uniform frequency average. The sum of the four
quantizations is restricted to at most six residues since
their discarded fractions total less than four grid units.
The exterior contribution is fixed. Fourier inversion and
Hölder prove (7) for the full Cartesian product. This only
enlarges the set of interest, so no independence of actual
subwords on an integer orbit has been assumed.

## Proof of the strict entropy theorem

We spell out the limiting argument since a global empirical
law can be a mixture, and a single long window need not have
the global frequencies.

Pass to a subsequence giving the law \(\mu\) and a limit
\(d'=\lim \log T/\log b\ge d\). Under tightness \(T=O(b)\)
by distinctness, so \(d'\le1\). The odd fraction in an \(m\)-block
under \(\mu\) tends in probability to \(\alpha\) as \(m\to\infty\).
Indeed, in an actual block the discrepancy of the odd count from
\(\alpha m\) is
\[
           \log_3(x_{i+m}/b)-\log_3(x_i/b)+O(m/b).
\]
Both heights are tight, first taking the row limit at fixed \(m\),
then \(m\to\infty\). The same comparison gives a uniform
\(o(l)\) prefix discrepancy with probability tending to one
for blocks of length \(l\asymp\log b\). First apply tightness
at finitely many equally spaced positions, then use bounded
one-step increments between them and refine the mesh.
We may impose a deterministic tolerance \(o(l)\) tending
to zero relatively as slowly as necessary. We may also require
the starting integer to be at most \(b\,2^{o(l)}\) while
retaining \(1-o(1)\) of the starts.

Take \(l=\lceil(\log_2 b)/(5-2\epsilon)\rceil\).
The starting integers just retained have normalized residues
in an arc of length at most \(2^{-p}\) for the choice in (7).
Use a sequence \(\epsilon\downarrow0\) slowly, taking a further
subsequence so the preceding estimates and (7) hold. More
explicitly one may fix \(\epsilon\) first, let the row tend
to infinity with the tolerances just described, and select
one sufficiently large row for each successive \(\epsilon\).
Thus \(\log_2 T/l\to5d'\) and \(6l=o(T)\).
Take a uniform starting date with a complete \(6l\)-word,
discarding the exceptional \(o(T)\) starts. Record the six
empirical laws of its pieces, using periodic continuation
within each piece. This changes any fixed block frequency by
\(O_m(1/l)\). Pass to a distributional limit of these six
random laws \((\nu_1,\ldots,\nu_6)\) by compactness.

For each \(j\) the barycentre of \(\nu_j\) is \(\mu\), since
shifting a uniform date by at most \(6l\) changes proportions
by \(o(1)\). Hence
\[
                  \mathbb E h(\nu_j)\le h(\mu)                \tag{8}
\]
by concavity of finite block entropies followed by passage
to the limit. No assumption that the six laws agree is needed.

For every tuple in the support of this distribution,
\[
      5d'\le h(\nu_1)+h(\nu_6)+\frac34\sum_{j=2}^5 h(\nu_j).
                                                               \tag{9}
\]
To see this, take successively smaller open neighbourhoods
of the tuple. On a further diagonal subsequence each has at
least \(T2^{-o(l)}\) retained starts, by positive limiting
lower probability for each fixed neighbourhood. Fix all six
counts by pigeonholing at polynomial cost. Let \(A_j\) consist
of the distinct words in position \(j\) on this sublist.
All empirical laws in \(A_j\) approach \(\nu_j\) uniformly
on each fixed block. We have
\[
               \limsup l^{-1}\log_2|A_j|\le h(\nu_j).
\]
Indeed take a uniform word in \(A_j\) and shift it cyclically
by an independent uniform position. This does not decrease
its entropy, by concavity. Every length \(m\) block now has
the averaged empirical distribution. Bound the total entropy
by summing over disjoint \(m\)-blocks and a final remainder,
pass to the limit for fixed \(m\), then take the infimum.

The starts are distinguished by their words since they are
less than \(2^{6l}\). Apply (7), paying \(|A_1||A_6|\) for
the exterior choices. The estimate \(E(A_j)\le|A_j|^3\)
follows from injectivity. This proves (9). Moreover at
equality each interior family must attain both the word
entropy upper bound in the limit and the cubic collision
bound up to \(2^{o(l)}\), since every term has positive
coefficient. The lemma then gives
\[
             \nu_j([u])\ge h(\nu_j)2^{-|u|}
                          \quad(2\le j\le5).                  \tag{10}
\]

Taking expectations in (9) gives \(h(\mu)\ge d'\).
If equality held, (9) would be equality almost surely and
all six expectations in (8) would equal \(d'\). Averaging
(10) implies that \(\mu\) dominates \(d'\) times the fair
coin law on every cylinder. Under the fair law the fraction
of ones in a long block tends to \(1/2\), while under \(\mu\)
it tends to \(\alpha>1/2\). Taking the union of the cylinders
where that fraction lies within \((\alpha-1/2)/3\) of \(1/2\)
gives a contradiction. This proves (2).

## Escape of mass and the optimization gap

On all paths in (1), take a weak limit of the empirical joint
laws of \(z_i=\log_3(x_i/b)\) and the parities on the two-sided
sequence space, compactifying the height interval by \(+\infty\).
One can periodically repeat each finite row for this step,
since only a vanishing fraction of any fixed windows meet
the seam. The limit is stationary and satisfies (3) with
infinity absorbing in both directions. This follows from the
uniform one-step error \(O(1/b)\). Write \(s\) for the mass
on finite paths, \(\mu\) for the full parity law and, when
\(s>0\), \(h_f,R_f\) for the parity entropy and mean reciprocal
\(3^{-z_0}\) on the normalized finite part. The limiting
reciprocal average is \(sR_f\), taking it as zero for \(s=0\).

For \(s>0\) we claim
\[
               sd\le h(\mu)\le s h_f+(1-s).                 \tag{11}
\]
For the lower bound choose \(K\) with \(Kb\) cutting out a
positive limiting fraction \(s_K\) of inputs, using a continuity
point of the limiting height law. Put \(m=\lceil\log_2(Kb+1)\rceil\).
Among uniform starts with complete \(m\)-words, condition on
\(x_i\le Kb\). These words distinguish the retained starts, so
the unconditional word entropy is at least
\((s_K+o(1))\log_2(s_K T+o(T))\). Here \(m=o(T)\) by (1).
Divide by \(m\). For any fixed \(r\), splitting into disjoint
\(r\)-blocks bounds the limsup by \(H_\mu(w_0,\ldots,w_{r-1})/r\)
since every shift of the start by at most \(m\) changes the
empirical frequencies by \(o(1)\). Take the infimum in \(r\)
and send \(K\to\infty\). The upper bound follows by revealing
the finite or infinite label at cost at most one bit per word.
In fact entropy rate is affine under any fixed two-law mixture,
by this same bound and concavity.

We need two comparison processes. For every stationary finite
process (3), the fractional part of \(z_i\) rotates by \(-\alpha\)
and is uniform, by the nonzero Fourier coefficients of its law
vanishing. Consequently \(R_f\le R_0=2/(3\log3)\), attained by
taking just the fractional part as the height. This process
has zero entropy since its length \(m\) words are determined
by an interval partition with \(O(m)\) endpoints.

For the other process take the same uniform rotation \(u_i\)
and independently add a unit of height with probability \(1/3\)
at each date with \(u_i\in[0,1-\alpha)\), never elsewhere.
Such dates are isolated. The original arriving step has bit
zero and the departing step bit one, so a lift changes them
to one and zero. These swaps are disjoint and give (3).
The new reciprocal and a lower bound for its entropy are
\[
 R_1=R_0\left(1-\tfrac13(1-\tfrac13)\frac{1-3^{-(1-\alpha)}}{1-1/3}\right)
     =\tfrac89 R_0,\qquad
 h_1\ge(1-\alpha)H_2(1/3)>0.338,
\]
where \(H_2\) is binary entropy in bits. Indeed conditional
on the phase the interior lifts are read from the changed bits.
In particular \(h_1-d>1/9\) for the stated range of \(d\).

Every limiting reciprocal average is **strictly** below
\(\mathcal B(d)\). This is clear for \(s=0\). For \(s=1\)
use (2), and mix a small positive amount of the zero-entropy
process into the given finite law. The entropy still exceeds
\(d\) and the reciprocal strictly increases, since equality
at \(R_0\) would force zero entropy. For \(0<s<1\), if
\(h_f\ge d\) the finite part alone improves the average.
Otherwise mix into it the lifted law in proportion
\(\lambda=(d-h_f)/(h_1-h_f)\). By (11),
\[
 \lambda\le\frac{1-s}{1-s+s(h_1-d)}.
\]
The mixed reciprocal is at least \(R_f(1-\lambda/9)>sR_f\),
and the entropy is \(d\). This handles even excursions
with no height control on the escaping part.

Finally if no uniform gap in (4) existed one could choose
one row at a time with \(T,b\to\infty,\ \log T/\log b\ge
d-o(1)\) and reciprocal average approaching or exceeding
\(\mathcal B(d)\). The compactness argument just given
contradicts this. This proves (4).

## Bounding the symbolic benchmark

We include the transfer of the earlier odd-input calculation
to (3), since the symbolic laws need not arise from integers.
For a stationary law (3) write \(R=\mathbb E3^{-z_0}\).
Then \(\mathbb E w_0=\alpha\), by taking expectations in the
bounded increment of \(z\) (truncate both heights first and
use dominated convergence). Stationarity of \(3^{-z_i}\)
gives \(\mathbb E[w_0 3^{-z_0}]=3R/4\), since the one-step
ratios are \(2/3\) and 2. Conditional on \(w_0=1\) the odd-date
heights \(y=3^z\) have the stationary return law and successive
ones satisfy \(y'=3y/2^v\), where \(v\ge1\) counts the steps
to the next one. Indeed consecutive zeros decrease \(z\) by
\(\alpha\) each time so every date has a future one. Almost
surely there are also past ones by stationarity. Partitioning
the event of a one according to the distance to the previous
one and shifting gives the return invariance.

Set \(e=\lfloor\log_2 y\rfloor,\ \phi=\{\log_2 y\}\).
The phase rotates by \(a=\log_2(3/2)\) so it is uniform in
this return law. The level update is
\(e'=e+j-v,\ j=1+\lfloor\phi+a\rfloor\).
Thus the expected loss per one is
\[
           \mathbb E[(1-2^{-e})2^{-\phi}\mid w_0=1]
                  =\frac1{2\log2}-\frac{3R}{4\alpha}.        \tag{12}
\]
With \(t=13/2\), the bound we need in bits per shortcut step is
\[
 h(w)\log2\le
 \alpha\left[0.0541+t\left(\frac1{2\log2}
                              -\frac{3R}{4\alpha}\right)\right].       \tag{13}
\]

Here is the weighted count proving (13). On \(k\) successive
ones with first level at most a fixed \(M\), the sum over possible
level and branch lists of \(\exp(-t\sum L_i)\), with
\(L_i=(1-2^{-e_i})2^{-\phi_i}\), is at most
\(\exp((0.0541+o(1))k)\). Use the largest weight over eligible
phases for each list. This is the product estimate
[(3)–(7) of the weighted run proof](COLLATZ_BUDGET_MINIMUM.md),
with zero phase error. In detail the \(k^2\) phase intervals
and \(o(k)\) marked positions there suffice, allowing both
branches at marked dates. A positive-level run following level
zero contributes at most \(W\) in (6) there, summed over lengths
and lists at its starting phase, up to the vanishing phase
approximation error. At marked starts use the full run sum
from (5) there. The logarithm of the product of one plus these
bounds is at most \(k(0.0541+o(1))\) by (7) there.
For a possible initial positive-level run the basic pairing
argument of that proof misses at most its first date. The
list starting at level \(j\le M\) can be prefixed by
\(1,\ldots,j-1\) to obtain an unrestricted run list starting
at one. With \(r=\exp(-5t/16), q=\exp(-t/8)\) this costs
at most a constant depending on \(M\) in the weight \(r^k q^d\)
of that argument, where here \(k,d\) count the run length
and its dates of level at least two. The convergent forest sum
therefore bounds the initial choices uniformly. No integer
lifting or endpoint hypothesis is used in this product bound.

In a shortcut word of length \(m\), record the number of ones
and the position of the first if present at cost \(O(\log m)\).
The above lists determine all successive gaps \(v\) and hence
the whole word. On the event of first level at most \(M\),
bound the entropy in natural units, conditional on the recorded
data and that event, by the logarithm of the weight sum plus
\(t\) times the conditional expected loss. This follows by
nonnegativity of relative entropy against normalized weights,
giving each word its largest possible weight. A word without ones
needs no list. If the first level exceeds \(M\) use the
trivial \(m\log2\) bound. The probability of that event goes
uniformly to zero as \(M\to\infty\), since the first future
one, including the current date, has finite height almost
surely. The event label costs at most one bit. Average, using
mean count \(\alpha m\) and nonnegativity of the losses to
include all dates in their expectation. Divide by \(m\), let
\(m\to\infty\) for fixed \(M\), then let \(M\to\infty\).
This gives (13) by (12), also when the first level has infinite
mean. Rearrangement at \(h(w)\ge d_0\) gives the upper bound
on \(\mathcal B(d_0)/(4\alpha)\) in (5).

## Returning to the cycle

Use [the logarithmic separation and balanced comparison](COLLATZ_BUDGET_MINIMUM.md)
with the imported [all-height Theorem 1.6](https://aixiv.online/pdf/2612.00003).
They give \(b\ll n^{5.054323765}\) and
\(b_{\rm bal}D/n\to1/(6\log2)\). The minimum tends to infinity
since each bounded starting integer has only one orbit.
Hence (1) holds at \(d_0\). Also
\(D=\sum_{w_i=1}\log(1+1/(3x_i))\le n/(3b)\),
so \(n/T\to\alpha\). On a full lap telescoping \(b/x_i\)
gives, with the odd ratio \(2x_i/(3x_i+1)=2/3+O(1/b)\),
\[
 \frac1T\sum_{w_i=1} b/x_i
     =\frac{3}{4T}\sum_{i<T}b/x_i+O(1/b),\qquad
 \frac{bD}n=\frac1{4\alpha T}\sum_{i<T}b/x_i+o(1).
\]
Apply (4) and the symbolic estimate to prove (5).
The strict gap uses a compactness argument and arithmetic
separation. We do not obtain a computable improved period
threshold, a contradiction for every entropy level or a
finite budget guaranteeing arrival at 1.
