# Compatible earlier shifts at depth seventeen

**Theorem (Uniform depth-seventeen lifting in twelve factorial layers at 257).**
Let \(p=257\), write \(J_p(n)=v_p(n!)\), let \(N>0\) be divisible by \(p^{17}\), and put
\(A=N-12p\). Binary sums of \(i!/A!\), \(A\le i<N\), cover
\(\mathbb Z/p^{28}\mathbb Z\). In fact every assignment on the
248 nonanchor positions of each of layers 5, 6, 9 and 10 extends
to every prescribed target.

This is an exact computational statement. The construction changes
the allocation in [the terminal support estimate](ERDOS_404_MATCHED_RESIDUALS.md#a-lattice-estimate-for-the-actual-terminal-masks-at-seventeen).
There the terminal law uses almost all sites in sixteen layers.
Here we reserve only two layers for the last four digits, apart
from nine anchor sites in each. Three pairs of earlier shift
sets successively pay four digits each. In the last pair
two different carries at every lower request steer around
the single missing terminal digit. This gives a direct
solution at the prescribed label without a density hypothesis
on shifts disjoint from the old sixteen-layer law.

## The physical sites and the lower payments

Number layers from the right, with layer \(j\) running from
\(N-jp\) through \(N-(j-1)p-1\). Its starting weight has
valuation \(12-j\) in \(A!\) units. Indeed \(v_p(N-d)=v_p(d)\)
for \(0<d\le12p\) and \(12p<p^2\). Use offsets
\[
             4,9,43,115,143,165,199,211,234
\]
as anchors in each layer. They cover one digit in local units
by the literal subset sums of the corresponding \(i!\bmod p\).
The twelve anchor sets thus cover modulo \(p^{12}\).
For the remaining sites write \(s\) for the number of digits
paid above valuation \(11\), the valuation of \((N-1)!/A!\).
Each of the first three payments \(s\to t\) covers the entire
subgroup of multiples of \(p^{11+s}\) modulo \(p^{11+t}\).
The last payment is made after choosing between two carries.

| Payment | Layers | Local powers of \(p\) factored from each list | List lengths used |
|---|---|---|---|
| \(1\to5\) | 11 and 12 | 11 and 12 | 1,100,000 and 140,000 |
| \(5\to9\) | 7 and 8 | 11 and 12 | 1,100,000 and 140,000 |
| \(9\to13\) | 3 and 4 | 11 and 12 | 1,100,000 and 140,000 |
| \(13\to17\) | 1 and 2 | 10 and 11, then match three more digits | 4,141,390,730 and 668,550,612 |

The lists count alternative masks with multiplicity.
The four payments occupy disjoint nonanchor sites. Subtract the
fixed free bits first, pay the anchor digits, then pay the actual
residual in each row of the table, including carries from all
previous choices.

Use \(s=1,5,9\) for the first three rows, respectively, and
let \(j\) be either layer in that row. Let \(E_j\) be the value at zero of the polynomial
\(\prod_{v=1}^{(12-j)p}(X-12p+v)\) embedding layer \(j\), and \(a_I\) the value at zero of the local mask
polynomial
\[
       P_{j,I}(X)=\sum_{i\in I}\prod_{v=1}^i(X-jp+v).
\]
The two shift sets consist of \(E_j a_I/p^{11+s}\bmod p^4\).
The local guard is \(s+j-1\), so the division is integral.
The local polynomial differs from its value at zero by a multiple
of \(p^{17}\), and the largest local precision for four digits is 16.
For the embedding multiplier, each factor in the product changes
by a relative multiple of \(p^{16}\) because no factor at zero
is divisible by \(p^2\). Thus the unit after division by
\(p^{12-j}\) is unchanged modulo \(p^4\). These same shifts
work at every allowed \(N\).

The [lower decoder](verify_erdos404_depth17_lower.py) verifies the
anchors, excludes them from each mask and recalculates both sets
from the actual factorial products at zero. In each of the three
sumsets all \(p^4=4\,362\,470\,401\) residues occur. The
[sumset verifier](verify_erdos404_depth16_lower.cu) fixes the
target modulo \(p^2\), joins complementary low limbs and marks
the sum of the upper limbs with the low carry. It checks the
entire bitmap, including the final partial word.

## Two terminal pools with a shared guard

Use \((N-p)!\) units for the combined high shifts. Put
\(u=N/p^{17}\) and
\[
   \omega=\frac{(N-p)!}{p(N-2p)!},\qquad
   \omega_0=-\prod_{i=1}^{p-1}(i-2p).
\]
The two units agree modulo \(p^{16}\). For layer one use the
constant \(a_I\) and guard \(p^{10}\). For layer two use the
constant \(a_J\), guard \(p^{11}\) and derivative
\(c_J=P'_{2,J}(0)\). The lists keep only masks passing their
respective guards. In units of \(p^{10}(N-p)!\), the combined
shift modulo \(p^7\) is
\[
     L+R+p^6 u B,\qquad
 L=a_I/p^{10},\quad R=\omega_0^{-1}a_J/p^{11},\quad
 B=\omega_0^{-1}c_J\bmod p.
\]
Indeed layer one is exact at zero modulo \(p^{17}\) and layer
two needs only the linear term modulo \(p^{18}\). The factor
\(p^{-1}\) in passing from layer two to terminal units is
accounted for in its guard. No slope is dropped at the final digit.

Set \(k=p^3\) and retain pairs for which \(L+R=0\bmod k\).
Write
\[
       (L+R)/k=x+ky\bmod p^4,\qquad 0\le x<k,\quad 0\le y<p .
\]
An ordered pair contributes \(x+k(y+uB)\bmod p^4\) after
the additional division. The [pair count](verify_erdos404_depth17_pair_count.cpp)
is \(163\,109\,912\,003\). The check of coverage uses the sets
of distinct \((y,B)\) in each row \(x\), without treating the
average multiplicity as a bound.

The two catalogues nearly cover this kernel. For the proof,
discard **all** pairs with \(L\equiv R\equiv0\bmod k\).
This leaves \(163\,109\,901\,671\) pairs. Over all \(p^5\)
combinations of \(v=u\bmod p\) and a four-digit request,
the retained pairs have exactly one hole in these units,
\[
                 (x,v,z)=(12\,766\,118,231,37),
                  \qquad z=y+vB\bmod p .
\]
In particular no row is lost at \(v=0\), the class containing
all boundaries of higher valuation.

### How the terminal result is checked

The [repacker](pack_erdos404_depth17_terminal.cpp) indexes by
\(c=L\bmod k\) on the left and \(-R\bmod k\) on the right.
The [bitmap verifier](verify_erdos404_depth17_terminal.cu)
adds the stored next limbs and includes the carry from that sum
into the last digit. The stored coordinates need a correction.
For \(c\ne0\) the repacker adds one to the **last digit** on
the right. The carry out of the guard belongs in the **first**
digit after the guard. Consequently the encoded value is
\[
  \widetilde x+k\widetilde y=
  \lfloor L/k\rfloor+\lfloor R/k\rfloor+k
  =(L+R)/k+k-1\pmod{p^4}.
\]
Thus all nonzero keys have the same translation. The true
output is the encoded output **plus \(1-k\)**, leaving the
slope unchanged. In particular the true row is
\(\widetilde x+1\bmod k\). At key zero neither increment
occurs. It would be invalid to translate a union including
this exceptional key without a separate check.

For each encoded row the verifier stores the points by
index \(pB+\widetilde y\). One thread per \(v\in[0,256]\)
checks whether the values \(\widetilde y+vB\bmod p\) fill
all 257 digits. The shared point cache is an optimization.
If it overflows and a digit remains unpaid the thread visits
the entire bitmap. Across the two intervals in the replay
the only incomplete encoded projection with all keys included
is \((\widetilde x,v)=(12\,766\,117,231)\), missing
\(\widetilde z=38\). The flag in the first interval
is set by any failure. The counter in the second counts
incomplete projections, with at most \(540000p<2^{32}\)
increments in any batch.

The [integer audit](verify_erdos404_depth17_exceptional.cpp)
handles **every** encoded row touched by key zero.
The key-zero bucket has \(252\cdot41\) pairs marking 7,707 different rows.
For each, audit the corresponding true row
\(\widetilde x+1\bmod k\). Also audit the one incomplete
row above. Stream all nonzero keys. If the stored limbs of
a pair are \((x_1,y_1),(x_2,y_2)\), reconstruct
\[
 L=c+k(x_1+ky_1),\qquad R=k-c+k(x_2+k(y_2-1)).
\]
Filter by \(x_1+x_2+1\bmod k\), check the reconstruction by
integer division, and evaluate all slopes in the affected
rows using the true high digit \(\lfloor(L+R)/k^2\rfloor\bmod p\).
The audit finds all 7,707 rows complete and reproduces exactly
the one hole in the additional row. All other encoded rows
have no key-zero contribution. This proves the claimed result
for the retained pairs.

### Steering around the missing digit

The third earlier pair, in layers 3 and 4, has a stronger
property than four-digit coverage. Over **every** one of its
\(p^4\) requests there are two choices differing at the next
digit. To compute it, decode the same masks through precision
25 in \(A!\) units. The required local precisions are 16 and
17, so both remain static. The embedding units are still
constant through the five required digits.

The [carry verifier](verify_erdos404_depth17_carries.cu)
writes each point in limbs of base \(m=p^2\). For the requested
low limb \(a\), match left limb \(l\) with \(a-l\bmod m\).
Add their upper parts and \([l>a]\) to get \(t\). Above the
four-digit request \(a+m(t\bmod m)\), mark the colour
\((\lfloor t/m\rfloor\bmod p)\bmod 5\). A word holds six
five-bit sets. Among \(4\,362\,470\,401\) requests the number
with fewer than two colours is **zero**. Distinct colours
certify distinct next digits.

The two earlier choices therefore differ by \(p^{24}\) times
a unit in \(A!\) units. The conversion of the terminal
four-digit request to the same units multiplies it by
\(p^{13}(N-p)!/A!\), also \(p^{24}\) times a unit. Thus
the two requested terminal rows differ already modulo \(p\).
At most one can be \(12\,766\,118\). Select a different
row and use its full terminal menu. This selection uses
only the target modulo \(p^{27}\), before the final digit
is specified. In general the same argument works if the number
of available carry residues modulo \(p\) exceeds the number of
residues modulo \(p\) of incomplete terminal rows at the
actual parameter. Here the two numbers are at least two
and at most one, respectively. This proves the theorem.

## Matching the prescribed digit

**Corollary (A complete matched final digit at seventeen and the anchored bound).**
In the sixteen-layer window of the
[terminal lattice estimate](ERDOS_404_MATCHED_RESIDUALS.md#a-lattice-estimate-for-the-actual-terminal-masks-at-seventeen),
at every \(p^{17}\)-divisible boundary and after prescribing
**all 31 lower digits**, one can select actual matched witnesses
with final digit collision \(1/257<1/256\). The choice can respect
every prescribed assignment of the \(8\cdot248=1984\) nonanchor
bits in layers \(5,6,9,10,13,14,15,16\).
Consequently
\[
 f(1,257)\ge J_p(p^{18})-1
 =93\,445\,040\,082\,713\,039\,252\,154\,341\,977\,716\,893\,456\,657 .
\]

Indeed, after the free bits are fixed, use the four extra anchor
sets in layers 16 through 13 to pay the low four digits. The
embedding multiplier into the larger window is \(p^4\) times a unit.
After factoring it out, use the theorem for each of the 257
extensions of the requested lower digits. Equivalently, choose the
earlier payments once in the twelve-layer window, steering
around the exceptional row. The three lower digits of the
remaining four-digit request fix the row \(x\) after rescaling
by a unit. The last digit runs
through a permutation of all 257 column targets. Select one
successful pair for each and give these choices equal probability.
This law uses alternatives selected after matching. No assertion
about uniform sampling from all masks is needed.

For the anchored bound, use the [base through sixteen](ERDOS_404_DEPTH16_UNIFORM.md#uniform-depth-sixteen-at-prime-257)
including its initial choice containing \(1!\). Induct on endpoints
\(Y\) divisible by \(p\) up to \(p^{18}\). At depth \(j\le16\)
use the old aligned covers, and at \(j=17\) use the twelve-layer
cover. At each step first use a prefix ending strictly before the
start of the chosen window, divisible through the valuation of
its starting factorial. Divide by the corresponding power of
\(p\), invert the unit of the starting factorial, and cancel the
remaining request with that window. The start is an earlier
multiple of \(p\) and for \(j=17\) it is at least \(p^{17}-12p\).
We need one prefix for each endpoint, with no simultaneous use
of overlapping windows. At \(Y=p^{18}\) pay the first seventeen
new digits by the same theorem. This reaches \(J_p(p^{18})-1\).
Legendre's sum gives \((p^{18}-1)/256-1\).

## Limits of the construction at growing depth

**Proposition (A count at eighteen and a necessary number of active layers).**
The same two terminal lists with the same three-digit matching rule
cannot on their own supply the last five digits at depth eighteen.
More generally, at arbitrarily large depths a final payment that
preserves the first \(s\) digits above \(J_p(N-1)\) with \(s\to\infty\)
must allow at least
\[
                 (1-o(1))\frac{\log s}{\log\log s}
\]
distinct changed **layers** on some \(p^r\)-divisible boundaries.
This is necessary even when the layers can be chosen far apart and
adaptively at the actual boundary.

For the first assertion the low match depends on exactly the same
specialized residues when \(p^{18}\mid N\). Re-evaluating the
literal masks at one more digit still leaves at most
\(163\,109\,912\,003<p^5\) pairs, hence too few shifts. This
does not exclude using alternative earlier payments or other lists.

For the second assertion take any cap \(W<p^r\) on the lookback,
a multiple of \(p\), and take \(N\) divisible by \(p^{r+J_p(W-1)}\).
Consider two masks agreeing modulo \(p^{J_p(N-1)+s}\) and
disagreeing modulo \(p^{J_p(N-1)+r}\), with \(0\le s<r\).
Let \(m=j_1>\cdots>j_b\) list the layers where the masks differ.
As in the [sparse prefix argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#limits-on-a-short-terminal-palette),
use signed differences, now grouping all sites of a layer before
measuring the next gap. In \((N-mp)!\) units specialization at zero
is valid through full precision \(r+J_p(mp-1)\). A site at distance
\(d\) from \(N\) specializes to
\[
                    (-1)^{mp-d}(mp-1)!/(d-1)!.
\]
Write \(S_a\) for the signed specialized sum in the first \(a\)
changed layers. A proper prefix is nonzero because its last
site has \(d>p\), so the largest magnitude exceeds all earlier
magnitudes combined. The full sum is nonzero by the assumed
disagreement. With \(l_a=m-j_a+1\), in all cases
\[
   0<|S_a|\le p l_a(mp)^{p l_a-1}\le(mp)^{p l_a}.
\]
For \(a<b\), the later terms and the full sum are divisible by
\(p^{m-j_{a+1}}\) since the next layer starts after crossing
at least \(m-j_{a+1}\) multiples of \(p\). Hence
\(l_{a+1}\le 1+p l_a\log_p(mp)\).
At the end \(v_p(S_b)\ge J_p(mp-1)+s\ge m-1+s\).
Since \(l_1=1\), this proves
\[
                 m-1+s\le (1+p\log_p(mp))^b .
\]
For \(s\ge2\) take logarithms, bounding \(m\) above by
\(T=m-1+s\) in the denominator. The resulting lower bound is
\((1-o(1))\log T/\log\log T\) uniformly for \(T\ge s\),
which proves the claim by eventual monotonicity.

Even allowing all masks, the last two layers alone fail to
give a nonzero such shift once \(s\ge485\) on these boundaries.
Their total absolute specialized weight is at most
\(513!\sum_{i=0}^{513}1/i!<3\cdot513!<257^{486}\),
whereas divisibility would require \(257^{s+1}\).
This conclusion concerns a separate final payment with its
lower contribution fixed. It leaves open jointly changing
earlier payments and using more layers.

**Proposition (Independent phase lattices need growing dimension).**
Consider any window of factorials before a \(p^r\)-divisible
boundary, normalized by the first factorial and evaluated at
precision \(F=J_p(N-1)-J_p(N-W)+r\). Split selected sites
into disjoint nonempty blocks \(I\) of at most \(b\) sites.
Let \(\Lambda_I\) be any lattice containing the integer lattice
and every actual phase vector in that block, as in
[the Gaussian bound (19)](ERDOS_404_MATCHED_RESIDUALS.md#a-sufficient-lattice-inequality-in-any-dimension).
For arbitrary positive \(\gamma_I\) summing to one and fixed
\(a>0\), consider the bound obtained by replacing the common
frequencies separately by all nonzero lattice points,
\[
   B=\prod_I\left(
     \sum_{0\ne x\in\Lambda_I}
       e^{-a\|x\|_2^2/\gamma_I}\right)^{\gamma_I}.
\]
For \(1\le t<r\) one has
\[
 B\ \ge\ (p^t-1)
   \exp\left(-\frac{4ap\,p^{-2(r-t)/b}}{1-p^{-2/b}}\right).
\]
In particular \(B\ge p^{r-o(r)}\) if \(b=o(r)\), independent
of the width. The actual character sum may be far smaller.

To see this let \(s_i=F-v_p(w_i)\) for the normalized site
weight \(w_i\), and put \(n=|I|\), \(d=\max_{i\in I}s_i\).
The block has \(p^d\) distinct phase vectors modulo one as the
frequency varies. Partition the unit cube in \(n\) dimensions
into \(L^n\) equal boxes with \(L=\lfloor p^{(d-t)/n}\rfloor\).
Some box contains at least \(p^t\) vectors. Subtract one of
them within the box. The remaining distinct differences are
nonzero lattice vectors of squared norm at most
\(n/L^2\le4\sum_{i\in I}p^{-2(s_i-t)/b}\).
Insert just these terms in the product. Each \(s_i\ge r\)
and at most \(p\) sites have any one \(s_i\) because valuations
increase at every multiple of \(p\). Summing the resulting
geometric series gives the bound. Taking
\(t=r-\lceil\sqrt{rb}\rceil\) proves the asymptotic assertion.

Thus enlarging the window while retaining fixed-dimensional
blocks and independent lattice summation cannot propagate (19).
A growing-depth argument using that estimate needs larger
blocks or information tying the frequencies of different blocks
together. Neither obstruction concerns all binary representations.

For linear widths there is a stronger version with **actual block
spectra**, without enlarging to auxiliary lattices. Let \(W=O(r)\),
\(b=o(r)\), let \(w_j\) be the actual normalized factorial weights
and take \(a=1\) or \(2\). For each block set
\[
 P_I(\alpha)=\max_{h\equiv\alpha\bmod p^r}
         \prod_{j\in I}\left|\cos(\pi h w_j/p^F)\right|.
\]
Even the exact product of separate Hölder norms satisfies
\[
 \prod_I\left(\sum_{0\ne\alpha\bmod p^r}
       P_I(\alpha)^{a/\gamma_I}\right)^{\gamma_I}
          \ \ge\ p^{r-o(r)}.
\]
Use the same \(t=r-\lceil\sqrt{rb}\rceil\), now partitioning the
phases of \(h=0,\ldots,p^r-1\) with the common
\(L=\lfloor p^{(r-t)/b}\rfloor\to\infty\). Subtract the smallest
frequency in a box of size at least \(p^t\) from all other
frequencies there. The differences are distinct integers strictly
between 0 and \(p^r\). Each gives a legal lift and all the phases
of that block are within \(1/L\) of integers. In fact using just
the least nonnegative lift would suffice. For \(L\ge4\),
\(-\log\cos(\pi x)\le\pi^2 x^2\) on \(|x|\le1/L\)
by the second derivative bound \(2\pi^2\). The product is
therefore at least
\((p^t-1)\exp(-a\pi^2 W/L^2)\), as claimed. The exceptional
frequencies may be different in every block. The estimate
leaves open exploiting this difference **before** separating the
norms.

## Two compatible earlier sets at growing depth

**Proposition (Disjoint earlier shifts with injective pair sums).**
Let \(p=257\), \(r\) be sufficiently large and \(p^r\mid N>0\).
Take the largest integer \(H\) with
\[
                   4H^2(H-1)!<p^r.
\]
Thus \(H\sim r/\log_p r\) by Stirling's formula. There is a
\(p\)-aligned window of width \(W\le H\), with \(D=J_p(W-1)\),
and two sets of earlier masks on disjoint sites before \(N-12p\).
In \((N-W)!\) units each set has its own common residue
modulo \(p^{D+17}\). Subtract a representative in each set and
divide by \(p^{D+17}\) to obtain \(U,V\) modulo \(p^{r-17}\).
Then
\[
    \min(|U|,|V|)>2^{0.44H},\qquad |U||V|>2^{0.91H}.
\]
All pair sums are distinct even modulo \(p^{r-D-17}\).

For the payment of **any prescribed** low label modulo
\(p^{D+17}\), assume local covers at the interior depths
\(18\le j\le\lfloor\log_p H\rfloor\) within the caps below
at aligned starts. Then one disjoint reserve mask pays the
low label after adding the two representatives, simultaneously
for every pair. The two sets and their injectivity do not
require those interior hypotheses.

Use the [marking argument](ERDOS_404_MATCHED_RESIDUALS.md#placing-the-groups-at-every-divisible-boundary)
with caps \(C_j=pj\) through seventeen and
\(C_j=p^2\,192^{j-17}\) thereafter. In the last
\(p\lfloor H/p\rfloor\) sites mark all layers of
\([Y-C_j,Y)\) for interior \(Y=N-d\) with \(j=v_p(d)\ge2\).
This is the actual depth at \(Y\), since \(H<p^r\).
The number of marked sites in the interval is at most
\[
 H\sum_{j\ge2} C_j/p^j
 \le H\left((2p-1)/(p-1)^2+p^{-15}/(1-192/p)\right)<0.008H .
\]
Start at the farthest unmarked layer. A marked interval
ending strictly inside the resulting window cannot cross
its start. The last twelve layers are unmarked.

Leave the last twelve layers intact. In every other unmarked
layer use the 248 nonanchor bits. Split these layers at reverse
distance \(p\lfloor H/(2p)\rfloor\), into far and near halves.
In each half retain a largest class of masks modulo \(p^{D+17}\)
using specialization at zero. This works unchanged since
\(D+17<r\). The far half loses at most \(D+17\le H/256+17\)
base-\(p\) digits to the guard. The near half loses at most
\(H/512+17\), by first dividing by the valuation of its
starting weight. Each half has at least
\((0.5-0.008)248H/p-O(1)\) free bits. Count the marked loss
only once for the product. Its logarithm to base two is at least
\[
       \left(0.992\frac{248}{257}
                    -\frac{3\log_2(257)}{512}\right)H-O(1),
\]
with coefficient greater than \(0.91\).

Here the counts of masks are counts of different sums.
At distance \(d\) the specialized weight is
\[
                   w_d^*=(-1)^{W-d}(W-1)!/(d-1)! .
\]
A signed difference on these sites is smaller than \(p^r\)
in absolute value. It is nonzero if any bit changes. Factor
out the weight of the first changed site, at distance \(d\).
Its coefficient is \(1\) or \(-1\), whereas all subsequent
ratios are multiples of \(d-1>1\). This proves injectivity
using only specialization modulo \(p^r\). The argument is a
two-set version of the [short interval calculation](ERDOS_404_FACTORIAL_SUMS.md#growing-families-with-a-common-low-residue).

Finally subtract the two guard representatives and use prefix
induction up to \(N-12p\). Ordinary steps have the nine
anchors or an intact layer. Deeper steps have their marked
windows, recomputing the prefix up to the actual window
start. The theorem on the last twelve layers completes the
payment through \(D+17\). All pair sums remain available at
the same input. The inequalities count earlier shifts working
together, without borrowing sites of the terminal cover.

### Higher moments allowing integer carries

**Lemma (Boolean energy with mixed integer radices).**
Let \(w_1,\ldots,w_n\) be nonzero integers with each later
weight an integer multiple of every earlier one. Choose
\(d_i\ge2\) dividing \(w_{i+1}/w_i\) for \(i<n\) and
any \(d_n\ge2\). For a nonempty \(B\subseteq\{0,1\}^n\)
let \(E_k^w(B)\) count ordered coincidences between two
\(k\)-fold sums of the integer values \(w\cdot x\),
\(x\in B\). Then for integer \(k\ge1\)
\[
 E_k^w(B)\ \le\ |B|^{\alpha_k}
             \prod_{i=1}^n\left(1+\frac{2\sqrt{\pi k}}{d_i}\right),
 \qquad \alpha_k=\log_2\binom{2k}{k}.
\]
Factors with \(d_i>k\) can be replaced by one.

For example with weights \(1,2\) and the whole two-bit
cube, the two-fold representation counts are \(1,2,3,4,3,2,1\).
Their squared sum is 44, whereas equality of the two bit counts
separately would give only \(6^2=36\).

Split at the first bit into \(B_0,B_1\) with that bit removed.
If the two sides have \(j,l\) ones in this bit, then
\(d_1\mid j-l\). With the positions of those ones fixed, the
remaining count is a Fourier coefficient of a product of
\(2k\) exponential sums on the circle, conjugating the negative
side. Hölder bounds its modulus by
\[
    E_k^{w'}(B_0)^{1-(j+l)/(2k)}
    E_k^{w'}(B_1)^{(j+l)/(2k)}
\]
for the remaining weights \(w'\). Start the induction with the
zero-dimensional cube. An empty side of the split can simply be
dropped. Applying induction leaves, apart from the later factors,
the sum of \(b_j b_l\) for \(d_1\mid j-l\), where
\[
 b_j=\binom kj |B_0|^{\alpha_k(k-j)/(2k)}
                    |B_1|^{\alpha_k j/(2k)} .
\]
[Kovač's Theorem 1, (1.1)–(1.2)](https://arxiv.org/pdf/2206.01591v5#page=1)
with \(a=|B_0|,\ b=|B_1|\) gives
\(\sum b_j^2\le |B|^{\alpha_k}\). The extra terms are
integer carries, which a count of coordinatewise equalities
alone would miss.

For \(a\ge2\) and \(0\le j\le k-a\),
\[
 \frac{b_j b_{j+a}}{b_{j+1}b_{j+a-1}}
 =\frac{(j+1)(k-j-a+1)}{(j+a)(k-j)}
 \le e^{-2(a-1)/k}.
\]
Iterating toward the midpoint gives a factor at most
\(\exp(-2\lfloor a^2/4\rfloor/k)\le\exp(-a^2/(4k))\).
The sum of the midpoint products over \(j\) is at most
\(\sum b_j^2\) by Cauchy–Schwarz. Sum over
\(a=d_1,2d_1,\ldots\) and both signs. The extra factor
is at most \(2\int_0^\infty e^{-d_1^2x^2/(4k)}\,dx
=2\sqrt{\pi k}/d_1\), proving the lemma.

**Corollary (A joint moment at the actual boundary).**
Let \(\omega\) be uniform on the pair sums \(U+V\) above.
With \(k=H^2\) and \(G=\mathbb Z/p^{r-17}\mathbb Z\),
\[
 \frac{1}{|G|}\sum_{\alpha\in G}|\widehat\omega(\alpha)|^{2k}
                  \le p^{-0.91r}
\]
for all sufficiently large \(r\). This also holds for the
average over any frequency class modulo \(p^j\), \(0\le j\le D\).
In particular at most \(p^{0.09r+o(r)}\) frequencies have
amplitude at least \(1-1/H\).

Indeed orthogonality in the indicated class requires equality of
the original mask sums at least modulo \(p^{D+r-j}\), hence
modulo \(p^r\). Take absolute values of any surviving phases.
The two representatives cancel. The specialized signed sum has
absolute value below \(3k(W-1)!<p^r\) by summing the
reciprocal factorials, so must be zero as an
integer. Apply the lemma to the Cartesian product of the mask
classes in physical order with \(d_i=d-1\) at distance \(d\).
They are distinct and in \([2,H]\), so the loss is at most
\((5H)^H/H!=\exp(O(H))\). Dividing by \(|B|^{2k}\) gives
\[
 \exp(O(H))\left(\binom{2k}{k}4^{-k}\right)^{\log_2|B|}.
\]
The central factor is \(O(1/H)\), and \(H\log H\sim r\log p\).
The strict margin above \(0.91\) in the product count proves
the estimate. Finally \((1-1/H)^{-2k}=\exp(O(H))\).
This calculation works in one prescribed guard class without
averaging over any boundary parameter.

### A stronger count after paying a prescribed label

**Proposition (Near-maximal Fourier coefficients at every prescribed low label).**
Keep the interior hypotheses of the disjoint-set proposition.
For each prescribed \(b\bmod p^{D+17}\) there is a law on
actual masks of value \(X\equiv b\bmod p^{D+17}\) with
\[
  \rho_b=\operatorname{Law}((X-b)/p^{D+17}\bmod p^{r-17}),\qquad
  \frac1{|G|}\sum_{\alpha\in G}|\widehat\rho_b(\alpha)|^{2H^2}
                   \le p^{-(1-6\cdot10^{-12})r}.
\]
Here one can choose a fresh width \(W\le H\) as below. The bound
holds for all sufficiently large \(r\), including at higher
valuations of \(N\). At most \(p^{6\cdot10^{-12}r+o(r)}\)
frequencies have amplitude at least \(1-1/H\).
For any fixed \(0<\beta\le1\), the proportion of frequencies with
amplitude at least \(\exp(-r^{1-\beta})\) is at most
\[
             p^{-\frac12(1-6\cdot10^{-12})\beta r}
\]
for sufficiently large \(r\). At \(\beta=1\) one can even
take the lower threshold \(r^{-A}\) for any fixed \(A>0\).
Each **proportion** bound also holds within every frequency
class modulo \(p^j\) for \(0\le j\le D\).
This is a different law from the two fixed earlier sets.
It allows each layer to respond to the digits already paid.

Mark only interior endpoints of depth at least **six** and
their windows, again starting at the farthest unmarked layer.
The marked fraction is at most
\[
        \sum_{j=6}^{17}j/p^{j-1}+p^{-15}/(1-192/p)
                            <5.38\cdot10^{-12}.
\]
Reserve the last twelve layers. Make the actual partition by
working backwards from \(N-12p\) to \(N-W\). At an endpoint
of depth \(g\le5\) use the single preceding layer. At a deeper
endpoint take its available covering window and resume at its
start. The latter windows fit by the marking rule and are
disjoint. The single layers thus use at least
\((1-5.38\cdot10^{-12})H-O(p)\) sites, including the loss at
the left cut in the marked count. Run this partition forward,
paying the requested digits with their actual carries. At
each single layer use the uniform law on **all** masks with the
required local value modulo \(p^g\). Use fixed selections for
the other payments, including the last twelve layers.

The single-layer fibres have full affine dimension over the
reals. Indeed the [two scalar packets](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#two-scalar-packets-on-separate-sites)
both cover modulo \(p^g\) and leave at least one unused site
of unit weight \(u\). Local weights agree with those at the
specialization \(-p\) modulo \(p^g\). If a real linear
functional is constant on a prescribed fibre, on either
packet it must depend only on the packet residue, since the
other packet can compensate it. Denote the two functions by
\(a(x),c(y)\). Holding the remaining bits at zero and then
toggling the unused site gives
\[
           a(x)+c(b'-x)=a(x)+c(b'-x-u)+\gamma
\]
for every \(x\), with \(b'\) the local request and \(\gamma\)
the site's coefficient. Summing over \(x\) gives \(\gamma=0\).
Thus \(c\), and then \(a\), are constant. All packet coefficients
vanish by evaluation at zero and on singletons. Any other
coefficient vanishes by toggling and compensating with a packet.

There are only finitely many of these local laws. For each,
the difference vectors of its support span a full-rank integer
lattice, hence contain in their integer span \(m e_i\) for all
standard basis vectors and some positive integer \(m\). Use a
common multiple for the laws. Their characteristic functions
on the real torus satisfy, for a common \(c_0>0\),
\[
         |\phi(\theta)|\le
           \exp\left(-c_0\sum_{i=0}^{p-1}\|m\theta_i\|^2\right),
\]
where \(\|\cdot\|\) is distance to the nearest integer.
Indeed \(1-|\phi|^2\) is the positive weighted sum of
\(2\sin^2(\pi\theta\cdot v)\) over support differences \(v\).
Use \( |\sin\pi x|\ge2\|x\|\) and the triangle inequality
in the fixed integer representations of \(m e_i\).

Expand the moment using \(H^2\) independent positive and
\(H^2\) independent negative masks. As above, coincidence
implies an exact signed integer equality at zero, since
\(H^2(W-1)!\sum_{d=1}^W1/(d-1)!<3H^2(W-1)!<p^r\). Reveal
the layers in forward order. At a single layer starting at
distance \(d\) from \(N\), condition on all earlier choices.
The signed sum in that layer, in its local integer units at
zero, must have one particular residue modulo
\[
       L=\prod_{i=1}^{p}(d-i).
\]
Otherwise equality is impossible since every later term is
a multiple of \(L\) in these units. The earlier sum must
also be divisible by the starting weight. The independent
masks can have different incoming requests. The preceding
characteristic function bound is uniform over all of them.

For \(h\bmod L\) put \(a_i=d-i\) and
\(\theta_i=(-1)^i h/(a_{i+1}\cdots a_p)\), \(0\le i<p\).
These are the actual local phases of the specialization.
By Fourier inversion the conditional probability of the
required residue is at most
\[
 \frac1L\sum_{h\bmod L}
       \prod_{i=0}^{p-1} \exp(-2c_0 H^2\|m\theta_i\|^2)
                 \ \le\ \frac{C_p^p}{L}.
\]
To see the last step, sum over the \(a_1\) lifts of a
fixed \(h\bmod a_2\cdots a_p\). Only the first phase
changes. After multiplication by \(m\) these points form
a translated grid with repetitions at most \(m\) and spacing
at least \(1/H\) between distinct points. The Gaussian sum
is bounded by a constant depending only on the fixed laws.
Repeat for \(a_2,\ldots,a_p\).

Multiplying these conditional bounds is legitimate because
the necessary congruence at each layer is measurable as soon
as that layer is exposed. Discard constraints at every
other payment. The factors \(d-i\) in the denominators are
distinct positive integers across all single layers. With
\(n\) their total number the moment is bounded by
\(C_p^n/n!\). Stirling's formula and the strict margin in
the marked fraction prove the first estimate. As for the
two-set law, restriction to any indicated frequency class
still forces equality modulo \(p^r\) and thus the same integer
equality. Taking absolute values in the restricted expansion
preserves the bound.

For the other thresholds repeat with
\(k=\lfloor H^\beta/\log H\rfloor\) masks per side. The
height test still holds. In the Gaussian sum replace \(H^2\)
by \(k\). Each grid now costs at most \(C_p H/\sqrt k\)
by direct comparison with the integral of a Gaussian on
spacing \(1/H\). The moment is bounded by
\[
   \frac{(C_p H/\sqrt k)^n}{n!}
      =\exp(O(H))\, k^{-n/2}
      \le p^{-(1-5.38\cdot10^{-12})\beta r/2+o(r)} .
\]
Markov's inequality at the stated thresholds costs
\(\exp(2k r^{1-\beta})=p^{o(r)}\), respectively
\(r^{2Ak}=p^{o(r)}\) at \(\beta=1\). This proves the claimed
bounds using the strict margin in the exponent.

### Why these shift estimates stop short

In both growing constructions the total number of masks
is at most \(2^H=p^{o(r)}\), much smaller than \(|G|\).
Moreover the nonzero frequency \(\alpha=p^D\) gives
\[
          |\widehat\rho_b(p^D)|\ge\cos(\pi/H^2)
\]
for **any** law at the prescribed guard in this short
window. Indeed the phase, up to translation, is \(X/p^r\).
The specialized sum has absolute value less than
\(2(W-1)!<p^r/(2H^2)\), since the two signs use separate
parities of the reciprocal factorial series and each parity
sums to less than two. The same obstruction applies to
\(\omega\) after removing the representatives. If
\(p^{D+r}\mid N\), specialization holds even at full precision.
Then the **primitive** frequency \(1\) also satisfies this
lower bound, since the phase up to translation is \(X/p^{D+r}\). Hence even
the sharper exceptional count cannot certify pointwise
contraction on these sites. The moment orders grow with the depth.
The count does not bound the absolute mass on the exceptional
frequencies by a quantity tending to zero. A growing proof still
needs complementary witnesses in a wider window at the same
boundary, or a different argument for the requested digit.

## Reproduction and arithmetic checks

This internal computation uses Python 3.12.3, GCC 13.3.0 and
CUDA 13.3 on little-endian x86-64 Linux, with an RTX 5080.
Allow about 50 GiB of host memory and 80 GiB of temporary storage.
The large lists are reproducible intermediates. Each binary file
is read in the order produced by the preceding command.

The searches use [Wagner's list tree](https://people.eecs.berkeley.edu/~daw/papers/genbday.html)
with deterministic filters. The success estimates for random lists
in [On Wagner's k-Tree Algorithm Over Integers, Theorem 1](https://arxiv.org/pdf/2410.06856#page=4)
do not certify these factorial inputs. Only the exact retained sums
enter the proof. A filter may lose valid choices.

### Earlier shifts

The following Bash commands specialize the [interval generator](generate_erdos404_prime257_width1285_depth14_palette_early.cpp)
and reuse the four-digit check from the sixteen-digit proof. The
raw counts for layers \(3,4,7,8,11,12\) in order are
\(2\,008\,871,145\,355,2\,011\,362,145\,352,2\,010\,233,145\,159\).

~~~bash
set -euo pipefail
export PATH=/usr/local/cuda/bin:$PATH
src=research/factorial
mkdir -p .scratch
d=$(mktemp -d .scratch/depth17.XXXXXX)
cc=(g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp)
base="$src/generate_erdos404_prime257_width1285_depth14_palette_early.cpp"
for j in 3 4 7 8 11 12; do
  if (( j%2 )); then
    sed -e "s/width=5\\*p/width=$j*p/" -e 's/j<12;/j<11;/' \
      -e 's|r1=guard>>6,r2=guard>>31,r3=(guard>>57)\*3/2|r1=guard>>7,r2=guard>>31,r3=guard>>56|' \
      "$base" > "$d/low$j.cpp"
  else
    sed -e "s/width=5\\*p/width=$j*p/" \
      -e 's|r1=guard>>6,r2=guard>>31,r3=(guard>>57)\*3/2|r1=(guard>>6)*118/100,r2=guard>>31,r3=(guard>>57)*6/5|' \
      -e 's/Word{1}<<29/Word{1}<<30/' "$base" > "$d/low$j.cpp"
  fi
  "${cc[@]}" "$d/low$j.cpp" -o "$d/low$j"
  "$d/low$j" > "$d/masks$j"
done
python3 "$src/verify_erdos404_depth17_lower.py" "$d"
sed -e 's/argc==2/argc>=3/' -e '/^    verify(load(prefix+"8"/,$d' \
  "$src/verify_erdos404_depth16_lower.cu" > "$d/low.cu"
cat >> "$d/low.cu" <<'EOF'
    for(int i=2;i<argc;++i)verify(load(prefix+argv[i],1100000),load(prefix+std::to_string(std::stoi(argv[i])+1),140000));
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
EOF
nvcc -arch=sm_120 -std=c++20 -O3 -I"$src" "$d/low.cu" -o "$d/lowcheck"
"$d/lowcheck" "$d" 3 7 11
nvcc -arch=sm_120 -std=c++20 -O3 \
  "$src/verify_erdos404_depth17_carries.cu" -o "$d/carries"
"$d/carries" "$d"
~~~

### Last two layers

The [upper generator](generate_erdos404_depth17_terminal.cpp) uses
the 248 nonanchors of each layer in increasing order. The 16
leaves have sizes 15 and 16 alternately. Write \(G=p^{9+j}\)
in layer \(j=1,2\). Maintain a centered residue \(l\) modulo
\(G\), the quotient modulo \(p^7\), and the derivative modulo
\(p\) for layer two. Thus \(l+G H\) is the local value at zero
modulo \(G p^7\). The derivative recurrence for the next site
uses \(l+i c\bmod p\) since the next factor is \(i-jp\).
On multiplying by \(i-jp\), take the centered quotient of
\(l(i-jp)\) and add it to \((i-jp)H\). On adding two
records recenter and carry into \(H\). After three joins,
retain pairs with opposite centered residues.

In the first join the two 16-bit indices point to disjoint
leaf blocks and the left index uses only 15 bits. The 31-bit
path is recovered to recompute the full record in the second
join. The second and third joins store \(pH+c<p^8<2^{65}\)
below the shifted residue. Packing checks both ranges. Each
child is used once per parent sum and either sign of circular
wrap is included in the first join. The input ranges give
\(G<2^{89}\), \(p^7<2^{57}\), all factorial multipliers of
absolute value at most 513 and all products for modular
inversion below \(2^{114}\). The centered divisions add
\(2pG\) before dividing to avoid truncation of negative
integers. All stored indices for an internal list are below
one billion. Search completeness is unnecessary.

In the two root files each block has up to \(2^{19}\) 64-bit
values. Layer two also has one byte per value following each
block, the low eight slope bits, with the ninth bit in bit 63
of the value. Layer one has no slope. The canonical repacking
stores a prefix array for the \(k\) keys, then sorted entries
\(2^{18}x'+2^9y'+B\), where \(x',y'\) are the next three
digits and encoded last digit of the individual summand.
On the right \(y'\) includes the nonzero-key increment and
may be 257. Use the translation and key-zero audit above.
The 32-bit prefix counts fit since each file has fewer than
\(2^{32}\) entries. All counts of pairs use 64 bits.

~~~bash
export OMP_NUM_THREADS=12 OMP_STACKSIZE=6M
"${cc[@]}" "$src/generate_erdos404_depth17_terminal.cpp" -o "$d/generate"
"${cc[@]}" "$src/verify_erdos404_depth17_pair_count.cpp" -o "$d/count"
"${cc[@]}" "$src/pack_erdos404_depth17_terminal.cpp" -o "$d/pack"
for j in 1 2; do "$d/generate" "$j" "$d/z$j"; done
sha256sum "$d/z1" "$d/z2"
"$d/count" "$d/z1" "$d/z2"
OMP_NUM_THREADS=10 "$d/pack" "$d"
nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp,-march=native \
  "$src/verify_erdos404_depth17_terminal.cu" -o "$d/solve"
ulimit -c 0
"$d/solve" "$d" 0 12420000 540000 14000
# Count incomplete projections in the remaining interval instead
# of stopping at the first one. Keep the same bitmap arithmetic.
sed -e 's/atomicOr(holes,1u)/atomicAdd(holes,1u)/' \
    -e '/if(!h)printf/c\
        if(h<10){\
            U z=0;\
            while(seen[z/32][v]\&(1u<<(z%32)))++z;\
            printf("row %u parameter %u missing %u first %u\\n",start+blockIdx.x,v,missing,z);\
        }' \
    -e '/^    for(U start=first/i\    W total=0;' \
    -e 's/hole flag /failed projections /' \
    -e 's/check(!holes);/total+=holes;/' \
    -e '/affine outputs/c\
    std::cout<<"checked "<<W(last-first)*r<<" affine outputs; failed projections "<<total<<std::endl;\
    return total>1?1:0;' \
    "$src/verify_erdos404_depth17_terminal.cu" > "$d/defect.cu"
nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp,-march=native \
  "$d/defect.cu" -o "$d/defect"
"$d/defect" "$d" 12420000 16974593 540000 14000
g++ -O3 -march=native -std=c++20 -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_depth17_exceptional.cpp" -o "$d/audit"
OMP_NUM_THREADS=6 "$d/audit" "$d"
~~~

The two raw upper streams have the following SHA-256 values in order.
~~~
69f45e6367761093012661fb5ef5e40d6a707563512b459d6d2feb2e16347bed
5d2821ccf3820f0937d412e8720082bc2f93015910bd9ec3b03ff16157d74258
~~~

For the bitmap verifier the last four arguments give the first row, exclusive end, batch
size and maximum device rows. The low-memory mode builds the
bitmap on the host. For a requested interval \([i,i+L)\) and right
limb \(t\), the left limbs used are exactly those in
\([i+ck-t,i+L+ck-t)\cap[0,k)\) for \(c=0,1\). On the device,
equal batch and device sizes use direct enumeration and reduction.
The internal replay used host joins. The first run completed the
first 23 batches with zero flags and then flagged the next batch.
The second run checks from that batch inclusive. Require exactly
one incomplete projection with one missing output, at the encoded
coordinates given above, and the matching audit result in true
coordinates. In total the scan covers all
\(p^5=1\,121\,154\,893\,057\) parameter and request pairs.

### Small positive and negative controls

For a test independent of the large lists use the following
synthetic raw streams. Only the two expected list lengths
change in the packing and coverage code. Both additions wrap.
The true row is 2 with outputs \(y+vB\). The encoded row
is 1 with outputs \(y+1+vB\).
Taking all \(y\ne B\) misses exactly \(v=256,z=0\). Replacing
a duplicate by \((256,256)\) fills that hole. The row exceeds
the shared cache limit and exercises the ninth slope bit.
The first run must check 66,049 outputs and the second must
report exactly the specified failing row, parameter and count.

~~~bash
ulimit -c 0
t=$(mktemp -d "$d/controls.XXXXXX")
sed 's/4141390730ull:668550612ull/1ull:65793ull/' \
  "$src/pack_erdos404_depth17_terminal.cpp" > "$t/pack.cpp"
sed 's/4141390730ull:668550612ull/1ull:65793ull/' \
  "$src/verify_erdos404_depth17_terminal.cu" > "$t/test.cu"
g++ -std=c++20 -O3 -fopenmp "$t/pack.cpp" -o "$t/pack"
nvcc -arch=sm_120 -std=c++20 -O3 -Xcompiler=-fopenmp \
  "$t/test.cu" -o "$t/test"
for mode in full hole; do
  python3 - "$t" "$mode" <<'PY'
from pathlib import Path
import struct, sys
t, mode = Path(sys.argv[1]), sys.argv[2]
p, k = 257, 257**3
(t/'z1').write_bytes(struct.pack('<Q', 1+k*(k-1)+256*k*k))
a = [(y,b) for y in range(p) for b in range(p) if y != b]
a.append((256,256) if mode=='full' else a[0])
(t/'z2').write_bytes(b''.join(struct.pack('<Q', k-1+2*k+k*k*y+((b>>8)<<63))
                            for y,b in a) + bytes(b&255 for y,b in a))
PY
  "$t/pack" "$t"
  if [[ $mode == full ]]; then
    "$t/test" "$t" 1 2 2 1
  else
    if stdbuf -o0 "$t/test" "$t" 1 2 2 1 > "$t/fail" 2>&1; then exit 1; fi
    grep 'row 1 parameter 256 missing 1' "$t/fail"
  fi
done
~~~
