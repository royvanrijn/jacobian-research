# A fixed binary predecessor and the prescribed final digit

At \(p=257\), merely requiring **one fixed binary system** to supply
all the predecessor witnesses still permits exact cancellation of
the earlier variations. This strengthens the [arbitrary transversal
example](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#why-the-exact-later-digits-matter).
We first prove a positive estimate on the actual factorial sites at
depth nineteen. The counterexample satisfies it too.

Write \(Q=pq\), where \(q\) is a power of \(p\). A label is a residue
modulo \(q\). A primitive frequency \(h\bmod Q\) has \(p\nmid h\).
Use \(e(t)=\exp(2\pi i t)\), the positive sign in Fourier transforms
and \(\|t\|\) for distance to the nearest integer.

## Removing selected frequencies with positive laws

For a set of sites \(I\) put \(L_I(h)=\sum_{j\in I}\|hw_j/Q\|\).
These sums also occur in the inverse theory of incomplete sequences.
[Nguyen and Vu, Theorem 2.5](https://people.math.osu.edu/nguyen.1261/cikk/classification.pdf)
work modulo a prime and allow a subsequence to be removed. That
theorem gives no converse applicable to these short sequences
modulo a large prime power.

**Lemma (Phase width and the matched digit law).**
Suppose \(I_1,\ldots,I_k\) are disjoint and each has
\(L_{I_i}(h)\ge1/2\) for every primitive \(h\). Given any \(k\)
primitive frequencies there is one probability law on legal binary
masks of these sites whose transform vanishes at all those frequencies
and their negatives.

In fact center the individual phases of one group in
\([-1/2,1/2]\). Start by selecting exactly the negative ones. Toggle
one bit at a time to its opposite. The real phase increases in steps
of size at most \(1/2\) and eventually travels at least \(1/2\).
The points at the start and just before and after the first crossing
of this distance have no circular gap larger than \(1/2\). Their
convex hull on the unit circle contains the origin, by separation
by a line through the origin. A law on these at most three masks
kills the frequency. Use independent laws on the different groups,
one per frequency. These laws may depend on the entire requested list.

Let \(\lambda\) be any law on further disjoint legal masks, uniform
on labels after projection. This includes choosing one predecessor
per label. Write \(\nu\) for the law just constructed, and \(\mu_b\)
for the digit law obtained by matching the independent choices at
the **prescribed** label \(b\). The match has probability \(1/q\).
For \(1\le t<p\), character orthogonality gives
\[
 \widehat\mu_b(t)=\sum_{h\equiv t\bmod p}
       e(-hb/Q)\widehat\lambda(h)\widehat\nu(h).                   \tag{1}
\]
Indeed insert the indicator of the label and divide by its probability.
If any digit is missing at \(b\), for every choice of deleted
frequencies the surviving sums in (1) satisfy
\[
 \sum_{t=1}^{p-1}|\widehat\mu_b(t)|^2
       =p\sum_z\mu_b(z)^2-1\ \ge\ 1/(p-1).
\]
In the singleton case **every** sum has modulus one. This restriction
is simultaneous for the different choices of laws. One cannot delete
the union of the frequency lists by using a different law in each term.

## The actual spare sites

**Theorem (Three primitive frequencies at depth nineteen).**
Let \(p^{19}\mid N>0\). Use twenty layers of \(p\) sites immediately
before \(N\), in \((N-20p)!\) units with \(Q=p^{38}\).
Take the [22 groups](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#the-factorial-calculation)
in the table order there, counting from one. The following lower
bounds hold for **every** primitive frequency.

| Groups | Sites | Lower bound for \(L_I\) |
|---|---:|---:|
| 1 through 6 | 496 | 0.644444 |
| 7 through 13 | 833 | 0.608108 |
| 14 through 22 | 1,071 | 0.541934 |
| All | 2,400 | 1.811692 |

The first six groups are the free sites in layers 9 and 10. The next
six are the two groups in each of layers 13 through 15, followed by
the first group in layer 16. The last nine are the remaining groups
through layer 20. Each extra layer splits 238 sites evenly.
A disjoint predecessor covers modulo \(p^{37}\) by the
[depth-eighteen cover](ERDOS_404_DEPTH18_UNIFORM.md#disjoint-payments)
and eight ordinary anchor sets. Thus (1) applies with \(k=3\).
Even after any one site deletion the joint width exceeds one.
For the original twelve-layer window the first line still holds,
since embedding into twenty layers just multiplies frequencies in
the smaller modulus by a unit.

Here is the certificate. For each integer word \(c\) in one group
the [input](erdos404_depth19_virtual.txt) gives
\(\sum c_jw_j=qv_c\bmod Q\), with direction converted to twenty-layer
units. For every multiset \(\mathcal C\) of such words and
\(a=h\bmod p\) we have
\[
 L_I(h)\ \ge\
 \frac{\sum_{c\in\mathcal C}\min([av_c]_p,[-av_c]_p)}
      {p\max_j \sum_{c\in\mathcal C}|c_j|}.                        \tag{2}
\]
Here brackets denote least residues. This follows by the triangle
inequality for circular distance. Only the inequality uses repetitions.
The legal masks come from the lemma.

The checker evaluates the full products
\(\prod_{s=1}^t(X-20p+s)\) at zero, retaining the constant modulo
\(p^{38}\) and the linear coefficient modulo \(p^{19}\). It checks
each word has the displayed constant and zero linear coefficient
at these precisions. Higher terms vanish since \(p^{38}\mid N^2\).
The local direction in layer \(j\) is multiplied by
\(\prod_{m=j}^{19}m\bmod p\), since each complete segment from
\(mp\) through \((m+1)p-1\) contributes \(m\) after removing one
factor \(p\) from the product of negatives. This check also covers
higher valuations of \(N\). For each \(a=1,\ldots,128\) the checker
adds the certified group bounds from (2) before minimizing over \(a\).

## A binary system with a singleton at zero

**Theorem (Exact cancellation with a fixed binary predecessor at all depths).**
Fix \(r\ge19\) and a positive \(N\) divisible by \(p^r\). At \(r=19\)
take \(W=20p\). Otherwise take the smallest power of \(p\) at least
\(p(r+100)\). In particular \(W=O(r)\) and \(W<p^r\). Put
\[
 A=N-W,\quad B=N-20p,\quad d=v_p(B!/A!),\quad
 P=p^{19},\quad M=p^{r-1},\quad q=p^d P M,\quad Q=pq .
\]
Thus \(q\) is the precision one digit short of crossing the jump
of depth \(r\), even at a more divisible boundary.

There are replacement weights, one per physical site in \([A,N)\),
with these properties.

1. In \(A!\) units all valuations are correct, the first weight is
   one, and all weights agree with \(n!/A!\) modulo \(P\).
   On \([B,N)\) the agreement holds modulo \(p^d P\).
2. On the same 22 groups in the last twenty layers, each \(d_i V_i\)
   has a **full** fibre, at the same costs \(d_i\) as in the
   [repeated sumset calculation](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#the-factorial-calculation).
   Here \(V_i\) is the binary support of group \(i\). The three
   phase-width bounds above also hold, in the new modulus.
3. On the complement of the 22 groups and the 80 spare second anchors,
   the binary masks cover **every** label. This works after **any**
   assignment on those 2,480 sites, by subtracting its value.
4. On the entire window the **only** sum over label zero is zero
   modulo \(Q\). In particular every law in (1) at \(b=0\) has
   collision one, even after deleting three chosen frequencies.

The weights are constructed, not the factorials. They need not
satisfy the exact recurrence in the later digits. Property 1
retains a fixed absolute precision in each stated normalization,
not nineteen unit digits after division at each individual site.
The theorem concerns a local lift and does not obstruct the actual
anchored sequence.

### Encoding the auxiliary choices

Work first in coordinates scaled by the inverse of
\(U=B!/(p^d A!)\), a unit. The weights on \([B,N)\) have the
common factor \(p^d\). In those local units start the 2,480
auxiliary sites at the least residues \(a_s\) of their true weights
modulo \(P\). They are given by specialization at zero.
Write \(C=2^{14}\).

In a group with \(d_i=2R\), pair the first six sites in order
if \(R<16\), or the first four otherwise. There are 59 pairs.
Give them consecutive numbers \(l=0,\ldots,58\) across groups.
Within each group use multipliers \(1,9,81\) in order for three
pairs or \(1,17\) for two. Multiply each by the layer unit
\(\prod_{m=j}^{19}m\bmod p\) to obtain \(\gamma_l\).
For a pair of sites with bits \(x_l,y_l\), add to their **weights**
in the scaled full coordinates
\[
           p^d P C4^l,\qquad -2p^d P C4^l+q\gamma_l .
\]
The remaining sites of this auxiliary part keep their initial values.

The [seed words](erdos404_depth19_tagged.txt) give bounded
coefficients \(c\), with \(\sum_s c_s a_s=0\) as an integer and
\(c_{x_l}=2c_{y_l}\) on each pair in the group. Hence their
directions are \(\sum_l\gamma_l c_{y_l}\bmod p\). The checker
constructs such words within radius \(R\) for all 257 directions.
Adding \(R\) to all coordinates puts them in \(2R V_i\) with one
common translation. Formula (2) on the seeds gives the following
lower bounds, using the same sets of groups.

| Groups | 1–6 | 7–13 | 14–22 | All |
|---|---:|---:|---:|---:|
| Replacement weights | 0.834238 | 0.974206 | 0.887990 | 3.348077 |

### The predecessor code

Put \(D=4^{59}=2^{118}\) and \(S=(D-1)/3\). We have \(M>4096CD\).
The auxiliary bits contribute the integer
\[
         V=\sum_l(x_l-2y_l)4^l \in[-2S,S]
\]
in units \(p^d P C\), apart from their low residues and their
terms in \(q\). These symbols are integers before reduction.

Use independent binary sites to select
\[
    H=H_0+D H_1,\qquad 0\le H_0<D,\quad 0\le H_1<m,
    \qquad m=\lceil M/(CD)\rceil+1 .
\]
Use the 118 ordinary binary places for \(H_0\). For \(H_1\) use
\(n=\lceil\log_2 m\rceil\) bits with weights \(1,2,\ldots,2^{n-2}\)
(powers of two) and \(m-2^{n-1}\). The last weight is in
\([1,2^{n-1}]\), so the two intervals join and give exactly
the indicated range. The full contribution is \(p^d P C H\).
For the bit \(h_{2l+1}\) in position \(2l+1\) of \(H_0\) also
subtract \(q\gamma_l\) from its weight. The site placement below
has additional low terms.

For each binary mask of the full system the resulting value has form
\[
 p^d P C(H+V)+L+q\sum_l\gamma_l(y_l-h_{2l+1}),                  \tag{3}
\]
where the low term satisfies
\[
                 -2p^d P<L<27024p^d P.                          \tag{4}
\]
In particular (3) is required for **all** masks, including ones
never used by the covering algorithm.

### Physical realization and low payment

On the last twenty layers, outside the auxiliary sites and layer 1,
use \(p^d a_s\) with the same least-residue convention. The nine
ordinary anchor offsets in layers 20 down to 2 pay the nineteen
low digits above \(d\). They are \(4,9,43,115,143,165,199,211,234\).
In layer 1 use fifteen sites with weights \(p^d P\) times
\[
              1,2,\ldots,2^{13}\quad\text{(powers of two)},\qquad 5500.
\]
These realize every integer from 0 to \(C-1+5500\) in these units.
All multipliers are units modulo \(p\). Give the remaining sites
of layer 1 weight \(p^d P\), except for the following selector rule.

* For \(r=19\) there is no prefix. Use \(118+n=131\) of those
  remaining sites for the selector. Use their specified code
  weights instead of \(P\), adding a padding of \(P\) only when
  necessary to obtain valuation 19. The padding per site is zero
  or \(P\).
* For \(r>19\) realize the selector in the prefix \([A,B)\) as
  follows. The use of a pair per bit allows an exact zero low
  contribution when setting any selector value.

There are \(u=W/p-20\ge r+80\) prefix layers when \(r>19\).
In layer \(t\) from the left, \(0\le t<u\), the valuation is
\(e_t=v_p((tp)!)\), and \(d=e_u\), since \(A\) is a multiple of
\(W\), a power of \(p\). Thus \(t\le e_t\le257t/256\).
For \(t<20\) take the least true scaled residues modulo \(p^{20}\),
paying the first twenty digits with the anchors. On layer 20 use
the same nine anchor offsets with weights \(p^{20}\) times the
least positive residues of their offset factorials modulo \(p\).
They pay digit 20.

For all other prefix sites use a base weight \(p^{e_t}\) with
two types of exceptions.

* For each \(21\le i<d\), take nine disjoint pairs in layer
  \(t=20+\lfloor(i-21)/10\rfloor\). For pair \(k=0,\ldots,8\)
  increase the second weight by \(2^k p^i\). We have \(t<u\)
  and \(e_t<i\) by the displayed bounds. Taking exactly one
  bit from each pair fixes a baseline and leaves all digits
  available at position \(i\). Subtract the entire baseline
  before making any lower payments.
* On other sites in layers \(t\ge20\), use one pair per selector
  bit. For its specified code weight \(Z\), including the correction
  in \(q\), use \(p^{e_t}\) and \(Z-p^{e_t}\). Selecting both
  or neither realizes the bit exactly. In an arbitrary assignment
  it is the second bit that determines the code contribution,
  with a low remainder between \(-p^{e_t}\) and \(p^{e_t}\).

There are at most 180 sites for the first type and nine anchors per
layer, leaving room for 30 selector pairs per layer. This suffices
since \(118+n\le 9(r-1)+1<30(u-20)\), using
\(m<2M/(CD)\). The valuations are preserved in both types.
The prefix therefore pays every residue modulo \(p^d\), for any
selected \(H\), by the anchors and successive paired choices.

For arbitrary masks the prefix contribution outside the selector
code is between \(-2p^d\) and \(6p^d\). Indeed the base magnitude
is at most \(257\sum_{e<d}p^e<2p^d\), the first twenty layers
and layer-20 anchors together cost less than \(p^d\), and the
pair increases total at most \(511\sum_{i<d}p^i<2p^d\).
The terminal low terms excluding the fifteen special sites
are between zero and \(5140p^d P\). With the fifteen sites,
\(5140+C-1+5500=27023\), proving (4).

Now set all auxiliary bits to zero. For any requested label,
write its least representative as \(b_0+p^d P b_1\) with
\(0\le b_0<p^d P\). If \(b_1<5500\), add \(M\) to \(b_1\).
Select \(H=\lfloor(b_1-5500)/C\rfloor\), which lies in range.
With this selector fixed pay \(b_0\) first in the prefix and
then with the nineteen terminal anchor sets. The low contribution
before the fifteen special sites is \(b_0+p^d P c\) for
\(0\le c\le 5500\). Nonnegativity uses both or neither for each
prefix selector pair. The fifteen sites can supply the remaining
\(b_1-CH-c\). This proves predecessor coverage.

### Forcing one lift

Set \(X=D\lfloor M/(2CD)\rfloor+S\) and
\[
                    b_* = p^d P(CX+13000).
\]
The term \(p^d P C(H+V)+L\) in (3) lies strictly between
\(b_*-q\) and \(b_*+q\). Indeed in units \(p^d P\) its range is
inside \((-3CD,M+4CD)\), while \(b_*/(p^d P)\) is within
\(2CD\) of \(M/2\). Hence for **every** representation of this
label that term equals \(b_*\) as an integer. By (4) the only
possibility is \(L=13000p^d P\), so \(H=X-V\).
Consequently
\[
      H_0=S-V=\sum_{l=0}^{58}(1-x_l+2y_l)4^l .
\]
There are no base-four carries. The odd binary places are exactly
\(h_{2l+1}=y_l\). All terms in \(q\) cancel in (3), proving
uniqueness of the lift.

To put the singleton at zero, represent \(b_*\) with all auxiliary
bits zero and \(H=X\). Select both or neither in each prefix
selector pair and use no other prefix sites. Layer 1 supplies
13000 minus the selector padding. The padding is between 0 and 131.
No other terminal sites are needed. Negate the weights selected
in this representation. Complementing just those bits shows
that the full support and the predecessor support each translate
by \(-b_*\) modulo \(Q\). The negated prefix weights are divisible
by \(P\), and the negated terminal weights by \(p^d P\). Thus
the agreements in property 1 survive. Multiply back by \(U\).
If necessary multiply everything by the inverse of the resulting
first weight, which is one modulo \(P\). This preserves the
stated agreements and permutes primitive frequencies. Weights can
be taken as positive representatives modulo \(Q\). This proves
all four properties.

## What the obstruction excludes

The model gives a single fixed set of binary site weights. It pays
the whole lower label after every free assignment and admits positive
laws suppressing three arbitrarily chosen primitive frequencies.
Nevertheless the matched digit above zero is identically zero.
This defeats an inference from those properties to the required
collision bound \(<1/256\). The cancellation uses exactly the same
linear contribution from an odd selector bit at every occurrence.
A proof for the factorials must rule out such coherent cancellation,
for instance by using the later recurrence digits on the actual
predecessor sites. No estimate here proves uniform lifting through
nineteen or an infinite sequence.

## Replay

Run from the root with CPython 3.12 and NumPy 1.26.4.

~~~bash
python3 research/factorial/verify_erdos404_binary_predecessor.py
~~~

The [checker](verify_erdos404_binary_predecessor.py) reads the
[actual words](erdos404_depth19_virtual.txt) and the twenty-layer
part of the [seed file](erdos404_depth19_tagged.txt) in the
[existing format](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#exact-replay).
It checks the actual word congruences in the full normalization,
the anchor residues, the pair count and the integer cancellations
of the model seeds. It grows the model word list from zero by adding
one seed per round and adjoining negatives within the original radius.
Only attained directions are counted. The selector and prefix
arguments are proved above for all \(r\).

For (2), start each column load at zero. At each of 32 steps price
a column of load \(l\) by \(2^{24-\min(24,\lfloor 2(l_{\max}-l)/R\rfloor)}\).
Take the first word minimizing the integer part of its priced
absolute coefficient sum divided by its nonzero centered direction
magnitude. Add its absolute coefficients to the loads. Retain the
largest certified ratio so far rounded down in millionths. The price
rule is only a way to choose the multiset. The largest matrix entry
after multiplication is bounded by \(257\cdot32\cdot2^{24}\),
the scaled numerator by \(10^6\cdot32\cdot128\), and all these
operations fit signed 64-bit integers.
