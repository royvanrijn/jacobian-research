# Disjoint mask payments with a small number of broken factorial links

One can retain much more of the allocation than in the
[example with external payments](ERDOS_404_PAYMENT_CONCENTRATION.md#what-happens-if-a-few-recurrence-steps-are-left-unchecked).
Under the earlier cover hypothesis we use only the \(W\) positions in the window. We still change
the factorial weights, so this is a limitation of a proof strategy.
It concerns the full set of overlapping tests on a **single**
modified sequence.

## The modified window

Use \(p=257\) and a sufficiently large block of the
[polynomial schedule](ERDOS_404_RECIPROCAL_DEFICIT.md#a-legal-allocation-chosen-at-the-prescribed-boundary).
Take its last depth \(r=R^3-1\), put \(s=R-1\) and set
\[
 a=\lceil9\log_p R\rceil,\quad W=p^a,\quad
 F=J(W-1)+r,\quad Q=p^F,\quad q=p^{F-r+s},\quad M=Q/q,
 \qquad J(i)=v_p(i!).
\]
Choose any \(N>0\) divisible by \(Q\), write \(A=N-W\),
\(w_i=i!/A!\), \(e_i=v_p(w_i)\) and \(u_i=F-e_i\)
for \(A\le i<N\). Assume the original binary covers through
\(s\), at all divisible boundaries and within the caps specified
in the schedule. This is precisely an earlier-depth hypothesis.
The verified base only reaches eighteen.

**Theorem (Interior and terminal payments survive sparse recurrence errors).**
There are residues \(w'_i\bmod Q\) such that the following hold.

1. \(w'_A=1\). The step \(w'_{i+1}=(i+1)w'_i\bmod Q\)
   holds at all but \(O_p(\log^2 W)\) edges. Each weight agrees
   with \(w_i\) modulo
   \(p^{\max(F-H,e_i+\lceil u_i/2\rceil)}\) with
   \(H=\lceil2W/\log W\rceil\).
2. The binary sums of the modified weights miss
   \(\lfloor Q/2\rfloor\). There are disjoint payments
   \(T,P\) on the modified sites with \(T\) covering every
   label modulo \(q\) and \(P\) covering at least
   \(q\exp(-W^{0.63+o(1)})\) labels. All remaining shifts use
   individual unused sites. The positions in the payments,
   with genuine weights restored, give these same coverage
   bounds.
3. For one such allocation and one subset \(U\) of its remaining
   sites, the [reciprocal deficit spectrum](ERDOS_404_RECIPROCAL_DEFICIT.md#a-deficit-for-an-arbitrary-number-of-remaining-digits)
   of \(T+\sum_{i\in U}\{0,w'_i\}\) assigns probability at least
   \(1/2\) to fine characters \(b\) satisfying
   \[
                   \sum_i\|b w'_i/Q\|\le W^{0.63+o(1)} .         \tag{1}
   \]
   For every allowed separation and almost all pairs in the
   [overlapping runs theorem](ERDOS_404_OVERLAPPING_RUNS.md#consequence-for-one-legal-law-at-a-missed-target),
   the corresponding modified joint distance event has incoming
   fraction at most \(W^{-(0.74-o(1))m}\) on each order and
   prefix separately, yet has joint spectral probability
   at least \(1/2-o(1)\). Here \(m\) is the run length in that
   theorem. The same allocation and spectrum work throughout.

**Proof.** Write \(L=p^{\lceil a/3\rceil}\), \(X=N-L\).
Here \(L\asymp_p r\) and \(r-s\asymp r\). Use the genuine
[common digit charges and allocation proof](ERDOS_404_RECIPROCAL_DEFICIT.md#changing-the-templates-used-for-payment)
on \([A,X)\), with cells of length
\(S=p^{\lceil\log_p a\rceil+2}\). The charges are fixed
before choosing which templates pay. We arrange extra cuts
at which to change the unit of a block.

### Placement of the cuts

First partition \([A,X)\) into nominal intervals. At a start
\(n\), put \(h_n=\min(H,\lfloor u_n/2\rfloor)\) and take
length \(\lfloor h_n/(8\log_p W)\rfloor\), stopping at \(X\).
There are \(O_p(\log^2 W)\) intervals, by the
[dyadic count](ERDOS_404_PAYMENT_CONCENTRATION.md#what-happens-if-a-few-recurrence-steps-are-left-unchecked).
Indeed \(u_n=r+J(N-1-n)\gg_p N-n\). Until the remaining
distance to \(N\) is \(W/\log W\), the nonfinal lengths are
\(\gg_p W/\log^2 W\), and thereafter each dyadic range of
distances costs \(O_p(\log W)\) starts.

Force a mark on the cell ending at the next cell boundary
at or after each interior nominal cut. Include also all cells
marked by the charge rule. Extend marks backwards and retain
maximal intervals exactly as in the
[marked cell partition](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Their lengths are \(O_p(a^9)\), and they are disjoint by
alignment. Move each interior nominal cut to the right endpoint
of the maximal interval containing its forced cell. Merge
duplicate cuts, retaining \(A,X\). The remaining unmarked
runs use the original greedy blocks. Thus no payment block
straddles a moved cut. The extra marks cost only a polynomial
in \(a\) in the piece count and the common exceptional set.
In detail, in any unmarked run successive greedy blocks in
pairs still cost more than the prescribed tolerance. The only
extra term in counting such runs is the number of forced marks.

On \([X,N)\) start a fresh partition at \(X\), using
\(h_n=\min(H,\lfloor u_n/2\rfloor,r-s)\) and the same nominal
length rule, stopping at \(N\). This takes \(O_p(\log W)\)
intervals since \(h_n\gg_p r\) there. No adjustment is needed
on this piece.

In both partitions the actual length from a start \(n\)
is at most \(h_n/(2\log_p W)\), recomputing \(h_n\) at the
actual start. Indeed each movement is \(O_p(a^9)\) and
changes \(u_n\) by \(O_p(a^{10})\), since interior jumps are
at most \(a\). These errors are negligible relative to
\(r/\log_p W\). All nonfinal nominal intervals have length
\(\gg_p r/\log_p W\), so no two interior cuts coincide.
A cut moved to the endpoint simply absorbs the final short
remainder into the preceding piece.

### Modifying the weights

At each actual start \(n\) take the centered representative
of \(w_n\) modulo \(p^{F-h_n}\). Follow the genuine recurrence
for the rest of that interval. As in the external example the
difference at \(i\) is divisible by \(p^{F-h_n+e_i-e_n}\).
This proves part 1, and all weights on \([X,N)\) agree
modulo \(q\) since \(h_n\le r-s\) there. In any interval all
weights are the original ones times one common unit modulo
\(Q\), by their exact recurrence from a starting value of
unchanged valuation.

Because \(Q\mid N\), the successive multipliers modulo \(Q\)
have signed representatives of magnitude at most \(W\).
Throughout an interval starting at \(n\),
\(\|w'_i/Q\|\le p^{-h_n}W^{h_n/(2\log_p W)}=p^{-h_n/2}\).
All \(h_n\gg_p r\), so even the sum of these distances over
the window is \(o(1)\). This proves the claimed miss.

### Checking the physical payments

In \([A,X)\) every marked interval and every greedy block has
a common unit multiplier. Each payment through its own precision
is unchanged up to this unit. The common charges were used to
select the original blocks and give the original estimates
before scaling. Two designated words with the startup still
pay each greedy block. Use the entire marked intervals for
\(T\). The third word on the nonstartup parts still has
normalized collision at most \(p^{a+1}\) per piece.
Take \([X,N)\) for \(T\), paying through \(s\) by the earlier
cover with padding, unchanged modulo \(q\). Thus the original
[allocation argument](ERDOS_404_RECIPROCAL_DEFICIT.md#a-legal-allocation-chosen-at-the-prescribed-boundary)
pays all labels in physical order. Multiplication of the
collision bounds for the third words still applies, since
a unit preserves the diagonal collision and a prescribed
translated match is bounded by the diagonal. The common
exceptional sites and piece count are still
\(W^{0.63+o(1)}\) or smaller. This gives part 2, for either
choice of weights and every allowed word assignment.

### Checking the common spectrum

The proof of the [absolute distance theorem](ERDOS_404_RECIPROCAL_DEFICIT.md#moving-from-free-sites-to-all-sites)
uses one further estimate on the whole interval. For the fixed
template 7, its normalized collision through
\(J(X)-J(A)\) was at most \(p^{a+\sum b_t}\), with \(b_t\)
the common charges. For our modified interval split instead
at its \(B-1\) moved cuts. Each subinterval is layer-aligned
and its original estimate follows from the same charges
after its first \(a\) digits. Scalar unit multiplication preserves
it. Multiply the bounds at successive cuts to get
\(p^{Ba+\sum b_t}\). Since \(B=O_p(\log^2 W)\), the new
logarithmic cost is still \(W^{0.63+o(1)}\) or smaller.

For clarity, the rest of the selection uses only this cost
and the disjointness just proved. The reciprocal deficit bound
at the missed target gives at least half the spectral mass
with total distance at most \(2E\) on unused binary sites,
\(E=W^{0.63+o(1)}\) uniform over assignments and large enough
to pay for all common exceptions. These frequencies have sum
at most \(3E\) on template 7 including the exceptions in
\([A,X)\). Deleting layers with template sum above \(1/8\)
costs at most \(24E\) layers. Each deletion increases the
normalized collision bound by at most \(2^{29}\), and restoring
the full precision costs \(p^{J(L-1)+r}\). On the retained
layers the Fourier modulus at such a frequency is at least
\(\exp(-O(E))\) by the cosine bound. Summing squares and
allowing all deletion patterns gives a list of logarithmic
size at most \(W^{0.63+o(1)}\).

Choosing the three payment templates independently by chunk
as in the cited theorem now retains at least a quarter of
the full distance before deducting common exceptions, for
every listed frequency of sufficiently large distance.
Indeed for total distance \(D_b\ge4L\) the expected retained
sum is at least \(D_b/2\), the chunk contributions lie in
\([0,pa^2]\), and the lower tail below \(D_b/4\) is at most
\(\exp(-cD_b/(pa^2))\) for an absolute \(c>0\), by the same
exponential chord bound. A union bound at a threshold larger
than \(16E+4L\) and a sufficiently large multiple of \(pa^2\)
times the logarithm of (two plus the list size) gives (1) for the
half of the spectrum of that one assignment.

Finally exclude pairs crossing any of the moved cuts and
the single exceptional cluster of starts. For each separation
the cuts remove only \(O_p(\log^2 W(1+\sqrt{\log W}))\)
pairs, a vanishing fraction. The remaining hulls have unchanged
joint polynomials and a common unit multiplier. Thus the
uniform counting argument applies above each prefix. Averaging
the distance budget (1) over disjoint runs exactly as in the
[overlapping pair corollary](ERDOS_404_OVERLAPPING_RUNS.md#consequence-for-one-legal-law-at-a-missed-target)
gives the spectral assertion in part 3. \(\square\)

## The distinction that remains

The original and modified systems can use the same physical
positions for their payments. Within a block between cuts they
also have the same unit-normalized local factorial products.
Across a cut the modified system is free to change the unit
multiplying the next block. Neither the per-block collision
bounds nor the counts on almost all pairs detect this freedom.
In the genuine system these multipliers are fixed by the intervening
factorial products, even across a set of only \(O_p(\log^2 W)\)
cuts. The proof leaves their effect on a common path open.

## How many breaks are necessary for the very small phases

There is a converse at the scale of the individual phases used
to build the example. It holds without the earlier covers, for
**all** \(R\le r<R^3\) and \(p^r\mid N>0\), including arbitrary
higher valuations. The idea is to iterate the boundary elimination
in the [sparse phase lemma](ERDOS_404_SPARSE_PHASE.md#a-recurrence-with-no-unknown-boundary-parameter)
as many times as the denominator requires. Here we use consecutive
sites. A triangular matrix keeps the loss per elimination explicit.

Measure a site's distance by \(d=N-i\), starting at one.
For any fine character of order \(p^{D+t}\) with
\(D=J(W-1)\) and \(s<t\le r\), take centered phases \(y_d\)
in turns. Allow any weights with the correct valuations.
Then the exact denominator of \(y_d\) is \(p^{t+J(d-1)}\).
At an intact step
\[
                  y_{d-1}\equiv(N-d)y_d\pmod1 .
\]
This section does not require the cuts used above.

**Lemma (Phase escape at variable order).**
Let \(2\le B,\ 2B\le W\) with \(B\) an integer and set
\[
 E=t+J(2B-1),\qquad k=\lceil E/v_p(N)\rceil,\qquad
                  l=\lceil E/\log_p B\rceil .
\]
Every interval of \(k+l\) sites in \(B\le d<2B\) with all
internal steps intact satisfies
\[
                      \max_d |y_d|\ge (2B+1)^{-k}.              \tag{2}
\]
In particular, on \(r\le d<2r\) one may use the lower bound
\((2r+1)^{-2}\) in each of \(\gg_p\log r\) disjoint intervals
for genuine factorials, since \(E<2r\) there.

**Proof.** On real sequences use
\((Ly)_d=y_{d-1}+d y_d\). For any \(j\) with all the required
positions inside the interval,
\[
       (L^j y)_d\equiv N^j y_d\pmod1,\qquad
          |(L^j y)_d|\le (2B+1)^j\max |y|.
\]
Induct using the intact step and the integrality of \(d,N\).
If (2) fails, \(L^k y\) is integer-valued and strictly below
one in magnitude on its domain, hence zero there.

Put \(Y_d=((L^j y)_d)_{0\le j<k}\) wherever defined. With
\(S\) the shift sending \((z_0,\ldots,z_{k-1})\) to
\((z_1,\ldots,z_{k-1},0)\), two successive vectors obey
\[
                 Y_{d-1}=(S-d I)Y_d .
\]
The inverse has maximum row sum at most \(1/(d-1)\), by
the terminating geometric series in \(S/d\). There are
\(l+1\) vectors. The first, in increasing order of \(d\),
has maximum norm below one. Each step to the right costs
at most \(1/B\), since \(d\ge B+1\) at that step. The last
vector therefore has norm strictly below \(B^{-l}\le p^{-E}\).
Its first entry is a nonzero phase of denominator at most
\(p^E\), a contradiction. \(\square\)

**Corollary (Sharp order of the number of breaks at exponential accuracy).**
Fix \(c>0\). If a single fine character has
\(\max_d |y_d|\le p^{-cr}\) throughout the window, at least
\(\gg_p(\log W)^2\) recurrence edges must be broken for
sufficiently large \(R\) depending on \(c,p\).
The construction above attains this order for a fixed positive
\(c\) on the specified highly divisible boundaries. For this
upper bound on breaks alone the payment hypotheses are unnecessary.

**Proof.** Take disjoint dyadic shells with
\(B=2^j r\le r^{3/2}\), \(j\ge0\). These fit since \(W>r^3\).
In each, \(E=O_p(B)\), so
\[
 k=O_p(B/r),\quad l+k=O_p(B/\log r),\quad
             k\log_p(2B+1)=O_p(\sqrt r\log r)=o(r).
\]
Thus (2) would exceed \(p^{-cr}\) in every intact interval
of the stated length. Pack \(\gg_p\log r\) disjoint intervals
per shell. Each requires its own internal break and there
are \(\gg\log r\) shells. Use \(\log r\asymp_p\log W\).
For attainment take \(b=1\) and the upper bound
\(p^{-h_n/2}\) with \(h_n\gg_p r\) proved above. Without
payments just use the nominal cuts. \(\square\)

This excludes an everywhere exponentially small phase path for
the genuine weights. The wider obstruction at a missed target
allows a **sum** as large as \(W^{0.63+o(1)}\), with no such
pointwise restriction. The dyadic shells in the corollary
are near the terminal end. They do not force failures on the
first half, where \(k\) in (2) can be very large.
