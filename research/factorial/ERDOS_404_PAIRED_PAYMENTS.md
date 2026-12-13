# Two simultaneous edits of the depth-eighteen witnesses

Take \(p=257\). Except for the separate three-layer calculation below,
the boundary in this note is
\[
             N=p^{18}(2+p^8v)>0,\qquad v\in\mathbb Z.
\]
Use zero-based digits and number layers from the right, with layer \(j\)
running from \(N-jp\) through \(N-(j-1)p-1\).
In each layer reserve the anchor offsets
\(4,9,43,115,143,165,199,211,234\).

Two edits suffice to gain a prescribed digit in both of the following
settings. The change of normalization matters when comparing them.

| Window and unit | Lower request | Additional free positions | Other middle positions | All final positions free |
|---|---|---|---|---|
| Twelve layers, \((N-12p)!\) | First 16 digits all zero or all 256 | 16, 17, 18, 21 | 19, 20, 22–24 | 25–28 |
| Fourteen layers, \((N-14p)!\) | Arbitrary first 18 digits | 18, 23 | 19–22, 24–26 | 27–30 |

For each allowed lower request and each choice of the additional
free digits, there is a payment of the other middle positions with
every indicated final extension. In twelve layers this gives
\(p^4=4\,362\,470\,401\) labels modulo \(p^{25}\) above either
fixed prefix. In fourteen layers it gives at least \(p^2=66\,049\)
labels modulo \(p^{27}\) above every 18-digit prefix.

The [previous joint payment](ERDOS_404_JOINT_PAYMENT.md) supplied
one unrestricted edit at a time from a smaller catalogue. Here all
pairs work, including two removals from the same layer. The enlarged
catalogue also has a sharp limitation on adding a third site.

## The compatibility condition

**Lemma (Editing a common payment and bounding its further splits).**
Suppose a finite family of binary masks agrees modulo \(p^k\).
At precision \(p^{k+1}\) record the last digit of each mask.
For an insertion require bit zero at the specified site and for a
removal require bit one. Filter by all prescribed bits simultaneously.
If the surviving masks have at least \(a\) distinct last digits,
the edited masks have the same diversity above their new common
payment. In particular an independent terminal set supplying
at least \(p+1-a\) last digits at the complementary lower request
suffices for all last digits.

For a fixed filter let \(n_y\) be the number of survivors with
original last digit \(y\). A necessary condition to allow every
orientation on another \(t\) fixed distinct sites with threshold
\(a\) is
\[
                 \sum_y\min(2^t,n_y)\ \ge\ 2^t a.
\]

**Proof.** The edit translates each surviving sum by the same
signed weight, including any carry. The resulting bits are binary.
To reach a prescribed digit intersect the edited digit set with the
reflected and translated terminal set. Their sizes sum to more than
\(p\). If a uniform digit law is wanted, take the uniform law on
the distinct surviving digits and apply the
[clipped mass lemma](ERDOS_404_JOINT_PAYMENT.md#transport-with-a-common-terminal-set).
Its clipped mass is the support size in this case.

The choices of the next \(t\) bits partition the survivors.
Before the new edits, digit \(y\) occurs in at most
\(\min(2^t,n_y)\) parts. Translation within each part preserves its
support size. Sum over digits and compare with the required total.
The argument holds at each individual request and at any precision.

## All pairs and the limit for triples

Use \(A=N-12p\) and \(A!\) units. The earlier masks occupy only
nonanchors of layers 3 through 10. Let
\[
 R_z=\sum_{i=16}^{27}d_i p^i,\qquad
 (d_{16},\ldots,d_{27})=(1,2,3,4,5,z,6,7,8,9,10,11),
 \qquad 0\le z<p .
\]
For a site \(i\) of the earlier interval, bit zero denoting \(N-10p\),
write \(w_i=(N-10p+i)!/A!\). A signed pair prescribes the translation
\(s=\pm w_i\pm w_j\) with \(i\ne j\). The signs denote the two actual
bit changes in the lemma.

**Theorem (Uniform simultaneous edits on all 1,984 earlier sites).**
For every \(z\), every allowed \(N\) and every signed pair,
the enlarged catalogue contains masks realizing both changes
simultaneously, with at least 116 distinct last digits above
\(R_z+s\bmod p^{28}\) after the edits. For any common external
payment \(c\) on anchors and layers 11 and 12, all extensions of
\[
                    c+s+R_z\bmod p^{25}
\]
through precision 29 are attainable.

**Proof.** The [original indices](erdos404_joint_payment_indices.bin.xz)
and [additional indices](erdos404_paired_extension.bin.xz) encode
115,322 and 207,060 masks respectively in the
[same six lists](ERDOS_404_JOINT_PAYMENT.md#search-and-replay).
The search extended the intermediate carry range to 0 through 13.
When that carry exceeds 5, the next payment uses \(5-h\bmod p\)
and carries the excess into the following digits. The proof uses
only the decoded masks and the checked congruences.

The [decoder](verify_erdos404_paired_masks.py) checks ranges, anchor
exclusions and distinctness. It recomputes each sum \(f\) and its
derivative at \(X_0=2p^{18}\) from the factorial products. It requires
\(f(X_0)=R_z\bmod p^{28}\) and \(p^2\mid f'(X_0)\).
The last digit is
\[
 y+v\beta\bmod p,\qquad
 y=\lfloor f(X_0)/p^{28}\rfloor\bmod p,\quad
 \beta=f'(X_0)/p^2\bmod p.
\]
Indeed \(N-X_0=p^{26}v\) and all higher terms vanish modulo \(p^{29}\).
The shift \(s\) itself must be evaluated at the actual boundary.
It need not have the same derivative guard.

For each of the \(257^2\) choices of \(z,v\bmod p\) the
[pair verifier](verify_erdos404_paired_support.cpp) groups masks
by this last digit. For a fixed left site it splits the masks by
their bit at that site. Within each digit and part, it takes the
union of the right-site sign indicators of just those masks.
A set bit therefore witnesses both requirements on the same mask.
Across the 257 digits it counts presence in each column by binary
addition, using nine bit planes. A count is at least 116 if bit 8
or 7 is set, or if bits 6, 5 and 4 and at least one of bits 3 and
2 are set. Intersect these tests over all requests.

| Type of sites | Layer choices | Signed pairs per choice | Failed |
|---|---:|---:|---:|
| Same layer | 8 | 122,512 | 0 |
| Different layers | 28 | 246,016 | 0 |

This tests \(4\binom{1984}{2}=7\,868\,544\) signed pairs. The
[terminal histogram bound](ERDOS_404_JOINT_PAYMENT.md#paying-fewer-digits-in-common)
supplies at least 142 digits at every complementary request through
precision 28 for parameter \(N/p^{18}=2\bmod p\). Its sites are
the nonanchors of layers 1 and 2. They are disjoint from all earlier
masks, both edits and \(c\). Apply the lemma with \(116+142=258\).

In particular, one can assign seven of the nine anchor bits freely
in each of any two different earlier layers, leaving offsets 4 and 9.
Indeed the local signed residues of one edit are \(\pm i!\bmod p\)
at the allowed offsets. The decoder finds 212 choices of residue
and full coverage after adding the two remaining anchor weights.
Two different edits in a single layer already give every local digit.
Choose the two shifts in increasing valuation order when they are
in different layers. Their legality for every \(z,v\) allows the
choice of witnesses to be deferred until after paying the lower digits.

**Proposition (No three sites pass the unrestricted 116-digit test).**
For every pair of distinct earlier nonanchor sites there are a choice
of signs and a request \(z,v\) for which the survivors cannot be split
into two parts both having at least 116 digits. Consequently no triple
of sites in this catalogue permits every orientation at every request
under this threshold.

**Proof.** For example at \(z=237\) just 219 masks permit removing
both bits 1213 and 1181. The [full test](verify_erdos404_paired_limit.cpp)
sorts rows by increasing mask count with ties by \(z\). For each pair
it looks for the smallest orientation class in the first 48 rows.
If the size alone is inconclusive, it evaluates that class at the
257 parameters, stopping once \(\sum_y\min(2,n_y)<232\).
It repeats on the next 48 rows if necessary. Only one failing request
is required. Of \(1\,967\,136\) unordered pairs, 1,920 were excluded
by size and 1,965,216 by the digit counts. The lemma gives the claim.

This obstruction concerns the simultaneous test on the stored masks.
It leaves open using a prescribed orientation, using a different row
for each target, or matching smaller surviving sets against the actual
terminal sets.

## An extra lower digit from two insertions

**Lemma (Four digits on three layers with two extra nonanchors).**
For every positive \(N\) divisible by \(257^4\), the anchors of
layers 1 through 3 together with exactly two distinct nonanchors of
layer 3 can realize every residue modulo \(p^4\) in
\((N-3p)!\) units. It is enough to allow the first 2,048 unordered
pairs in lexicographic order of increasing offsets.

**Proof.** Each normalized weight is an integer polynomial in \(N\),
so reduction to \(2p^{18}\) is valid modulo \(p^4\).
The [lower verifier](verify_erdos404_paired_lower.cpp) works at
that specialization, initially in \(A!\) units. Each of these
weights is divisible by \(p^9\). Removing this factor instead of
the full change of units multiplies all weights by the same unit
modulo \(p^4\), since \(v_p((N-3p)!/A!)=9\).
The \(2^{27}\) anchor selections have 132,406,678 distinct values.
Their sumset with the indicated pair shifts misses zero of
\(4\,362\,470\,401\) residues, by the bitmap check below.

In the joint construction the two extra nonanchors are inserted
into a compatible witness. Ordinary anchors in layers 12 down to 4
pay through precision 9 first, using their
[one-digit coverage](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments).
The lemma then pays through precision 13. The nonanchors in
layers 11 and 12 are still unused.

## The independent lower masks

Both remaining calculations use the same list of sums \(p^{13}x\)
on nonanchors of layers 11 and 12, in \(A!\) units modulo \(p^{19}\).
This precision is independent of \(v\), but setting \(N=0\) would
discard a possible contribution in digit 18. The lower verifier
uses \(2p^{18}\) throughout.

Here are the exact construction and the reason its outputs are
legal. Set \(g=p^{13}\), \(m=p^6\). A residue is represented by
\(l+gh\) with \(0\le l<g,\ 0\le h<m\). For multiplication by
\(2p^{18}-d\), where \(d\) decreases from \(12p-1\), put
\(c=\lfloor-dl/g\rfloor\) and use
\[
       l'=-dl-cg,\qquad h'= -dh+c+2p^5(l\bmod p)\pmod m .
\]
This follows by multiplication since \(g p^{18}\) vanishes at the
working precision. The products and the signed low carries fit in
128 bits. The largest factor used to multiply a low limb before
reduction is less than \(2^{12}\), and \(g<2^{105}\).

Interleave the two layers by increasing eligible offset, taking
layer 12 first. Split the 496 sites into 32 successive blocks of
alternating lengths 15 and 16. In each block enumerate all subset
sums and center the low limb, adjusting the high limb by the carry.
Join adjacent lists at levels \(i=1,\ldots,4\), retaining sums with
absolute centered low limb at most
\[
       \left\lfloor123\left\lfloor g/2^{7+25(i-1)}
                    \right\rfloor/100\right\rfloor .
\]
If the new low limb is \(l_1+l_2+kg\), use high limb
\(h_1+h_2-k\bmod m\). Only the first join can wrap. The root
matches opposite low limbs exactly. Each output combines disjoint
blocks, so discarding intermediate sums can never create a spurious
witness. There are 2,847,378,841 root outputs with multiplicity.
The support of \(x\bmod p^4\) has size 2,091,175,886.

For both four-digit sumset checks the verifier uses a bitmap of
length \(q=p^4\). For an output word starting at \(i\) it reads
64 consecutive source bits from \(i-s\bmod q\) for each shift \(s\).
It intersects the complements, stopping if no missing bit remains.
The last word has just one valid bit because \(q=1\bmod64\).
Source padding is zero, a read spanning the end continues at
position zero, and only valid output bits are counted.

## Paying four middle digits at the two fixed prefixes

**Theorem (Four free middle positions in twelve layers).**
For either first-16-digit request \(\ell=0,p^{16}-1\), positions
16, 17, 18 and 21 can be prescribed jointly, with every extension
from precision 25 through precision 29.

**Proof.** Fix a signed pair shift \(s\). Choose an anchor sum
\(c\) through precision 13 so that
\(\ell-c-s-R_0=0\bmod p^{13}\). Enumerate these choices by
paying the first ten digits successively and looking up the
last three digits in the joint table for the final two anchor sets.
Retain the actual request
\[
                t=(\ell-c-s-R_0)/p^{13}\bmod p^6 .
\]
Only positions 16, 17 and 18 of \(R_0\) matter in this calculation.
The following counts include multiplicity.

| Prefix | Edit layers | Requests |
|---|---|---:|
| 0 | 10 and 9 | 3,792,636 |
| \(p^{16}-1\) | 10 and 9 | 1,883,574 |
| \(p^{16}-1\) | 10 and 8 | 1,877,725 |

Match \(x=t\bmod p^3\) in the independent lower list. The total
through precision 19 is then
\[
          \ell+p^{16}\big((x-t)/p^3\bmod p^3\big).
\]
The verifier buckets requests by the low three digits and marks
the difference of the two high parts in the matched bucket.
For each prefix it finds all 16,974,593 triples. Once a triple
is fixed, evaluate the full payment at the actual boundary.
Choose \(z\) to supply the desired digit at 21 since \(R_z-R_0=zp^{21}\).
The signed pair works for this \(z\), so the theorem on simultaneous
edits gives every final extension. In particular these four positions
distinguish \(p^4\) different labels above each prefix.

## Arbitrary prefixes in fourteen layers

**Theorem (Arbitrary first nineteen digits and a free digit at position 23).**
In \(A'!=(N-14p)!\) units, any request through precision 19 and
any digit at position 23 admit an extension through precision 27
with all lifts through precision 31.

**Proof.** Put \(E=A!/A'!=p^2 U\), where \(U\) is a unit.
Pay the first two digits with anchors in layers 14 and 13.
After subtracting this payment, divide by \(p^2\) and multiply by
\(U^{-1}\). The remaining target through precision 19 now requires
17 digits in the twelve-layer units.

Pay the first 13 of these digits by the ordinary anchors and two
insertions in layer 3 as proved above. The initial contribution
of \(R_z\) comes later. For layers 14 and 13 the
[128 literal masks](erdos404_paired_shifts14.txt) are hexadecimal,
bit zero at \(N-14p\). The decoder checks their range and anchor
exclusions and computes each weight sum \(b\) in \(A'!\) units.
Each is divisible by \(p^{15}\). In twelve-layer units their
contributions are \(p^{13}s\), where
\[
                    s=(b/p^{15})U^{-1}\bmod p^4 .
\]
Both \(b\) and \(E\) are exact at \(2p^{18}\) through precision 19.
The second bitmap test verifies that \(x+s\) covers all \(p^4\)
values. Pay the remaining four digits including the position-16
contribution of \(R_0\).

Finally changing \(z\) adds \(p^{23}U z\) in the fourteen-layer
units through precision 27. The unit gives a unique \(z\) at the
prescribed digit. Use the two insertions on this witness.
The full four-digit terminal extension in the twelve-layer units
is carried bijectively to the last four digits here by multiplication
by \(E\). All external contributions common to a choice must be
evaluated at \(N\) when computing the intervening digits.

## Reproduction and scope

Rebuild the six raw lists as described in
[the joint replay](ERDOS_404_JOINT_PAYMENT.md#search-and-replay),
using the same shell and directory variables. Only lists 3, 4, 6,
7, 8 and 10 are needed here. The extension records use the original
15-byte little-endian index layout. The decoder writes an intermediate
file with three little-endian 16-bit integers \(z,y,\beta\) and a
257-byte little-endian mask per record. It also writes the 128
converted shifts. Run from the repository root on little-endian
Linux with Python 3.12 and GCC 13, using a processor with AVX-512
for the parallel column test. Allow approximately 40 GiB of RAM
for regenerating the input lists.

~~~bash
python3 "$src/verify_erdos404_paired_masks.py" "$d"
export OMP_NUM_THREADS=10
for test in support lower limit; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/verify_erdos404_paired_$test.cpp" -o "$d/paired_$test"
  "$d/paired_$test" "$d"
done
~~~

The terminal minimum is an input from the
[separate terminal calculation](ERDOS_404_DEPTH18_ROWS.md#how-to-reproduce-the-enumeration).
The proofs leave five uncontrolled middle digits at the two fixed
prefixes and seven at arbitrary prefixes in the wider window.
They are restricted to \(N/p^{18}=2\bmod p^8\). The general editing
lemma and the three-layer calculation do not establish the needed
supply of compatible witnesses at other boundaries or larger depths.
