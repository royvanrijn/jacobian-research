# Choosing the middle payment with the final digit at 257

The [earlier progressions](ERDOS_404_EARLIER_SWITCHES.md) paid zero
through precision 25 on layers 3 through 10. The five-digit lower
covers use those same sites. Here **one binary mask pays the middle
digits and supplies a final-digit alternative**. The first block can
send five different carries to the second block. At the prescribed
labels in this calculation any three suffice, even after eleven individual
masks are removed. A [second calculation](#two-fixed-lower-requests-with-three-free-middle-digits)
prescribes three middle digits jointly for two fixed lower requests.

## The prescribed requests

Set \(p=257\), \(N=p^{18}(2+p^8v)>0\), \(A=N-12p\), and use
\(A!\) units modulo \(p^{29}\). This includes \(N=2p^{18}\) and
is outside both classes of the earlier progressions. A layer \(j\)
is \([N-jp,N-(j-1)p)\). Exclude offsets
\(4,9,43,115,143,165,199,211,234\) in each layer.
Number digits starting at zero. Put
\[
 R_z=\sum_{i=16}^{27} d_i p^i,\qquad
 (d_{16},\ldots,d_{27})=(1,2,3,4,5,z,6,7,8,9,10,11).
\]
Here \(z\) runs through **all 257 digits**. Denote by \(B_z\)
the reduction of \(R_z\) modulo \(p^{25}\).

**Theorem (Joint middle payments and uniform matched lifts for 257 requests).**
At all these boundaries the nonanchors in layers 1 through 10 realize
every extension of each \(B_z\) through precision 29. Choose a common
payment \(c\) on the other sites. The conclusion translates to every
extension of \(c+B_z\bmod p^{25}\).

More precisely, the earlier masks comprise a first block \(E\) on
layers 7 through 10 and a second block \(L\) on layers 3 through 6.
For each \(z\) there are five groups indexed by \(0\le h<5\), with
\[
 E\equiv (R_z\bmod p^{20})+hp^{20}\pmod{p^{21}},
 \qquad L\equiv0\pmod{p^{20}},\qquad
 E+L\equiv R_z\pmod{p^{28}}.
\]
Thus \(L\) pays digit \(5-h\) at position 20 and the higher digits
include the actual carry. The following order of choices works.

1. Choose any three of the five groups. Discard up to eleven individual
   joint masks in total in the chosen triple.
2. Choose a group uniformly and then a surviving mask uniformly within
   that group. For fixed exclusions this law works without knowing
   \(v\bmod p\) or the remaining three lower digits of the terminal
   request.
3. At the actual boundary, for each prescribed extension through
   precision 28, one can choose a conditional law on the terminal
   masks making the last digit **exactly uniform**. Its collision
   probability is \(1/257<1/256\).

For a single desired final digit take a witness from the corresponding
positive-mass event. Conditioning on that event can change the earlier
law. The exclusions concern whole alternatives, not arbitrary physical
site deletions.

The [first lower payment at seventeen](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments)
allows any first 16 digits in \(c\) using only anchors and layers 11
and 12. For each such choice there are therefore at least 257 distinct
middle labels admitting all four final digits. The positions other
than 21 in the nine-digit residual after subtracting \(c\) are fixed
here. This is a slice of the lower requests. It does not pay all
\(p^9\) such residuals or cover all \(p^{18}\)-divisible boundaries.

## Transport with a common terminal set

**Lemma (Uniform transport from clipped mass on cyclic prime-power quotients).**
Let the earlier alternatives carry a prescribed probability law.
Their values in \(G=\mathbb Z/p^m\mathbb Z\) have law \(\nu\).
For each alternative one may add any element of a common nonempty
set \(T\subset G\). Write \(\nu_j,T_j\) for the projections modulo
\(p^j\), and set
\[
 C_j=\sum_x\min(1,p^j\nu_j(x)).
\]
By choosing the addition conditionally, the total variation distance
of the output from uniform can be made at most
\[
 \max_{1\le j\le m}
 \left(\frac{p^j+1-|T_j|-C_j}{p^j}\right)_+ .
\]
In particular \(C_j+|T_j|\ge p^j+1\) for all \(j\) suffices for
exact uniformity with the original input law.

**Proof.** Give each alternative its prescribed source capacity,
connect it to all its allowed outputs by edges of capacity 2, and
give each output sink capacity \(1/|G|\). The
[matched transport argument](ERDOS_404_MATCHED_RESIDUALS.md)
works for any finite output group. A cut with a set of alternatives
of mass \(w\) on the source side must either cut an internal edge
or put their whole neighborhood on that side. If their nonempty
value set is \(S\), the shortage is therefore bounded by the maximum
of \(w-|S+T|/|G|\) and zero over such sets. Complete unsent mass
along any permitted edges. This increases the distance from the
uniform target to at most the shortage, since the partial output law
is dominated by the uniform law.

For a proper sumset take its stabilizer \(H\). The quotient by \(H\)
is reduction modulo \(p^j\) for some \(1\le j\le m\). By
[DeVos, Theorem 1](https://arxiv.org/pdf/1303.3539) applied to
the finite nonempty subsets \(S,T\) of this abelian group,
\[
 |S+T|/|G|\ \ge\ (|S_j|+|T_j|-1)/p^j.
\]
On the other hand \(w\le\nu_j(S_j)\le |S_j|/p^j+1-C_j/p^j\)
because \(1-C_j/p^j\) is the total variation distance of
\(\nu_j\) from uniform. Subtracting proves the bound.

For \(m=1\) the bound is sharp if only the unordered input masses
on digits and the size of \(T\) are specified. Arrange the masses
in decreasing order on consecutive digits starting at zero, and
take \(T\) to be an interval starting at zero. The initial interval
of digits with mass strictly above \(1/p\) accounts for all the
positive excess over uniform. If the bound is positive, its sum
with \(T\) has size the sum of the two lengths minus one. The
corresponding cut realizes the bound.

## Paying fewer digits in common

**Proposition (Joint payment thresholds from the terminal histogram).**
Here allow **every** \(p^{18}\)-divisible boundary and write
\(u=N/p^{18}\bmod p\). Fix the target and any common external
payment. The earlier masks must match the residual target through
precision 25 and be compatible with the terminal nonanchors.
For \(1\le h\le4\), take a class of earlier masks agreeing through
precision \(29-h\). Subtract a representative and divide the
differences by \(p^{29-h}\). On this group of order \(p^h\), each
entry below suffices as a lower bound for \(C_h\) to give uniform
matched output. For mere coverage one may use the number of distinct
values by distributing mass uniformly on them.

| Parameter | Through 28 | Through 27 | Through 26 | Through 25 |
|---|---:|---:|---:|---:|
| Any nonzero \(u\) | 117 | 28,315 | 6,728,072 | 1,546,609,005 |
| Nonzero \(u\ne12\) | 116 | 28,308 | 6,728,056 | 1,546,608,978 |
| \(u=0\) | 112 | 26,170 | 6,018,253 | 1,178,760,261 |

There is also a sparse version. For nonzero \(u\), two distinct
28-digit rows of the earlier payment with at least 116 last digits
each suffice. Seven rows of at least 115 each also suffice. For
\(u=0\), two rows of at least 111 each suffice. Within each test
the rows agree modulo \(p^{25}\), as required above.

**Proof.** The [archived counts](erdos404_depth18_row_histogram.txt)
are the output with the SHA-256 digest specified by the
[terminal replay](ERDOS_404_DEPTH18_ROWS.md#how-to-reproduce-the-enumeration).
The first histogram counts all row and parameter combinations. The
second counts just the zero parameter. Subtraction bounds the supply
of rows of each size at any nonzero parameter. There is only one
141-element row overall and its parameter is 12, so this row can
also be removed for nonzero \(u\ne12\). Every row at the parameter
of the joint certificate therefore has size at least 142.

For the requested residual through \(29-h\), the compatible terminal
choices include \(p^{h-1}\) different 28-digit rows. Indeed every
row above the 25-digit guard occurs, and the change of units is a
bijection respecting the projections. These rows have disjoint
outputs and fill the projection onto the first \(h-1\) digits.
Bound the total number of outputs below by the sum \(s\) of the
\(p^{h-1}\) smallest sizes in the relevant histogram, with multiplicity.
This is valid at the prescribed parameter even if every one of the
smallest rows occurs there. The quotient lemma gives \(p^h+1-s\)
as the sufficient threshold since \(C_j\ge1\) in every smaller
quotient. The verifier computes the table with integer arithmetic.
For example at \(u=0\) all four digits can be left for matching
when the earlier support exceeds the actual terminal hole count
\(p^4-3\,183\,710\,141\).

For the sparse test, distinct earlier rows request distinct terminal
rows by subtraction from the same target. If a target is missing,
each earlier row with at least \(a\) last digits must request a
terminal row of size at most \(257-a\). Otherwise the digit sets
intersect after reflection and translation. At nonzero parameters
the histogram has one row of size at most 141 and six of size at
most 142. At zero only one row has size at most 146. This proves
all three assertions. The thresholds are sufficient tests on
earlier masks. The table itself asserts no existence of those masks.

## Exact calculation

For a fixed \(z\), group the joint masks by \(h\) as above. Write
\(f(X)\) for the sum of the normalized factorial products of one
mask, so at \(X=N\) it gives \(E+L\). The
[verifier](verify_erdos404_joint_payment.py) computes the constant
and derivative at \(X_0=2p^{18}\) by starting at \((1,0)\) and
updating \((a,b)\) to \((ca,a+cb)\) with \(c=X_0-12p+i\)
for \(1\le i<10p\). It checks the two block congruences, the joint
label through precision 28 and divisibility of each block derivative
by \(p^2\). The carry \(h\) is consequently unchanged as \(v\)
varies. The exact final digit is
\[
 y+v\beta\bmod p,\qquad
 y=\left\lfloor\frac{f(X_0)\bmod p^{29}}{p^{28}}\right\rfloor,
 \qquad \beta=f'(X_0)/p^2\bmod p .
\]
Indeed \(N-X_0=p^{26}v\), and every higher Taylor term is a multiple
of \(p^{52}\).

There are 115,322 distinct physical masks. Each \((z,h)\) group has
between 61 and 121 masks. At fixed \(z\), fixing the *entire*
first-block mask leaves at most two alternatives in this catalogue.
Testing all \((z,v\bmod p)\) gives the following extrema before any
deletion.

| Carries allowed | Minimum distinct last digits | Maximum |
|---|---:|---:|
| One specified \(h\) | 48 | 106 |
| Any specified triple | 127 | 203 |
| All five | 181 | 236 |

For each of the \(257^2\binom53=660\,490\) triple tests the verifier
also computes \(C_1\) under the two-stage uniform law. A digit hit
at least twice contributes one, since \(2/(3\cdot121)>1/257\).
If \(n_i\) is the size of a chosen group and \(s_i\) counts digits
occurring exactly once in the triple and in that group, then
\[
 C_1=|\text{union of digit sets}|
       -\sum_i s_i\frac{(3n_i-257)_+}{3n_i}.
\]
Multiplication by three times the product of the three sizes clears
the denominators. The exact minimum is **127**. After removal of
eleven masks, every retained mask has at least its original mass under
the new two-stage uniform law. Only digits of removed masks can lose
contribution and each loses at most one. Hence \(C_1\ge116\).

To finish the theorem, subtract \(c\) and \(R_z\) at the requested
precision 28. The remainder is divisible by \(p^{25}\). The
[guarded terminal pairs](ERDOS_404_DEPTH18_ROWS.md#the-last-two-layers)
on layers 1 and 2 have at least 142 possible last digits at this
remainder since the parameter is 2. The remainder is the same for
the entire triple because the full earlier payment agrees through
precision 28. Thus the terminal set is common. The choice of
representatives and the coarse carry only translate it. Apply the
lemma with \(m=1\) and \(116+142=258\). Every earlier mask is
disjoint from the terminal masks and from \(c\). Only a single earlier
alternative is used in each sum.

**Proposition (Limit of the eleven-deletion guarantee from the two terminal statistics).**
For this catalogue a twelfth deletion can defeat the conclusion
if a terminal set is constrained only to have at least 142 elements
and to meet every 26-term nonconstant progression.

At \(z=240,\ v=223\bmod p\), take the triple \(0,3,4\). The verifier
finds 216 masks, 127 last digits, 70 singleton digits and maximum
progression length 12 in the earlier support. It scans every step
from each occupied digit with unoccupied predecessor. Delete twelve
singleton witnesses, leaving a support \(S\) of size 115. The abstract
terminal set \(\mathbb F_p\setminus(-S)\) has size 142 and meets
every 26-term progression, yet the sum misses zero. This concerns
only those two statistics. No such omission has been shown for the
actual factorial pairs.

## Using one witness site to pay a lower digit

**Proposition (One insertion or removal with the middle payment).**
At the same boundaries \(N=p^{18}(2+p^8v)\) there is a menu of
**2,734** shifts \(s\), distinct already modulo \(p^{12}\).
The menu includes zero. Every other shift inserts one nonanchor
factorial on layers 3 through 10 into a witness that omits it, or
removes one from a witness that contains it. For each fixed external
payment \(c\), every extension of
\[
           c+s+B_z\bmod p^{25}
\]
is attainable through precision 29. This gives **702,638 distinct
labels** through precision 25 for that \(c\). Each shift is specified
by a site and sign independent of \(v,z\). Its numerical value is
the signed weight at the actual boundary.

In particular, choose **one** of layers 3 through 10. Assign arbitrary
bits to the seven anchor sites other than the two indicated in its row.
Every prescribed first 16 digits can still be paid, with all 257
choices of \(z\) and all four upper digits available after the
resulting payment. The table gives the number of local first digits
from the shift menu in that layer, including zero, before using
the indicated anchors.

| Layer | Shift digits | Two anchor offsets |
|---:|---:|:---|
| 10 | 189 | 9, 43 |
| 9 | 178 | 143, 234 |
| 8 | 192 | 4, 43 |
| 7 | 182 | 4, 43 |
| 6 | 185 | 4, 234 |
| 5 | 176 | 4, 43 |
| 4 | 183 | 4, 43 |
| 3 | 195 | 4, 43 |

**Proof.** Fix a site and a direction. For insertion restrict the
earlier catalogue to masks with bit zero there. For removal restrict
to bit one. For each \(z,v\bmod p\) count distinct final digits
before editing under the restriction, using all five carries.
Retain the direction only when the minimum over these requests is
at least 116. For every retained direction the edit is legal and
translates every earlier value by the same \(s\) at the actual
boundary. All earlier values still agree through precision 28.
After subtracting \(c+s+R_z\) the terminal set is common, so
\(116+142>257\) gives coverage. The quotient lemma also gives an
exactly uniform matched digit when one takes the uniform law on
the distinct earlier digits after restriction. This law can depend
on the boundary. The three-carry deletion guarantee is separate.

The [edit verifier](verify_erdos404_joint_edits.py) checks all
\(257^2\) requests. At each attainable final digit it takes the union
of the signed edits allowed by at least one of its witnesses. It adds
these indicators across distinct digits using binary column sums and
intersects the sets passing the threshold over all requests. Among
nonanchors, 1,350 sites allow insertion, 1,383 allow removal and
899 allow both. It checks distinctness of the resulting shifts,
including zero, modulo \(p^{12}\) by the factorial products at
\(2p^{18}\), valid since every boundary change is divisible by
\(p^{26}\). With the shift fixed, different \(z\) differ at digit 21.

For the lower payment first subtract the seven assigned bits.
Pay successive ordinary digits starting at layer 12. On the chosen
layer \(j\), the local residue of the weight at offset \(i\) is
\(i!\bmod p\) after removing the common starting weight. The
verifier checks that the signed local residues and zero, added to
the subset sums of the two indicated offsets, cover this digit.
Choose one shift and the two anchor bits now. Subtract their
full contribution before proceeding with the remaining anchors
and the payment through precision 16 on layers 11 and 12. The
chosen shift can be implemented later because it passed for every
\(z,v\). This avoids any reuse of a site. In particular a removal
is implemented by omitting the site from a containing mask.

The 702,638 labels for fixed \(c\) vary in their **first** twelve
digits. This count cannot be used as a multiplicity above a prescribed
16-digit label. Likewise two separately admissible edits may rely
on different witnesses. The calculation does not justify combining
them.

## Two fixed lower requests with three free middle digits

**Theorem (Three prescribed middle digits above each of two fixed lower labels).**
Let \(N=p^{18}(2+p^8v)>0\) as before. Prescribe the first 16 digits
to be either all zero or all \(p-1\). Above either fixed label,
the digits in positions **16, 17 and 21** can be prescribed jointly
and independently. For each such choice there is a payment through
precision 25 with **all** extensions through precision 29. Thus
each fixed lower request admits at least \(p^3=16\,974\,593\)
distinct labels modulo \(p^{25}\) with all their final lifts.
The six other middle digits can depend on the chosen payment.

**Proof.** Write \(\ell=0\) or \(p^{16}-1\), and take \(0\le t<p^2\).
The [lower table](erdos404_joint_lower_indices.bin.xz) supplies a
payment \(c\) on the anchors and the nonanchors of layers 11 and 12,
and one allowed shift \(s\) including the option zero, satisfying
\[
             c+s+R_0\equiv\ell+t p^{16}\pmod{p^{18}}.
\]
Only the sites at offsets 0, 1 and 2 of layer 10 are needed as possible
edits. The [verifier](verify_erdos404_joint_edits.py) checks all
132,098 entries by direct factorial products at zero. This computes
the required congruence at every boundary since \(p^{18}\mid N\).
It tests each edit against the signed menu certified for all \(z,v\).

Now compute \(c+s+R_0\) at the actual boundary. Adding \(zp^{21}\)
to this expression lets us set digit 21 to the requested value.
Use the joint witnesses for this \(z\) and the preselected edit.
They supply every extension of the resulting label modulo \(p^{25}\).
The digits already specified distinguish all \(p^3\) labels.
The terminal choice can still give an exactly uniform last digit.
The proof uses the freedom to choose \(c\) together with \(s\).
No assertion is made for an arbitrary \(\ell\).

To find the table, fix a signed edit, branch over the nine-bit anchor
choices paying each successive digit through precision 12, and subtract
the resulting anchor sum, the edit and \(R_0\) from \(\ell\).
The two nonanchor lists on layers 11 and 12 have guard \(p^{12}\).
Divide by this guard and join the lists on the four requested digits,
recording the next two with the carry. Stop when every \(t\) has a
witness. Search order and completeness of the individual lists play
no role in verification.

The table contains two blocks in the displayed order of \(\ell\),
each indexed by increasing \(t\). Each 20-byte little-endian record
has these fields starting at the least significant bit.

| Bits | Contents |
|---:|:---|
| 21 | Index in the integer-sorted list of 2,010,233 masks of layer 11 |
| 18 | Index in the integer-sorted list of 145,159 masks of layer 12 |
| 13 | Signed edit code plus \(8p\) |
| 108 | Twelve nine-bit anchor masks, starting at layer 12, then 11 down to 1 |

In each anchor mask the least significant bit is the first offset in
the original list. The edit code is zero for no change. On the earlier
eight-layer mask with bit zero at \(N-10p\), code \(i+1\) inserts
site \(i\) and code \(-(i+1)\) removes it.

## Search and replay

The proof uses the [stored indices](erdos404_joint_payment_indices.bin.xz)
and six lists of physical masks. The search did not superimpose a
previous correction on a frozen middle payment. On layers 7, 8 and
the pair 9–10 it first matched normalized sums divided by \(p^{16}\)
to \(1+2p+3p^2+4p^3\bmod p^4\), retaining five next digits \(h\).
It then joined layers 3 and 4 at digit \(5-h\) in \(p^{20}\) units.
Layers 5–6 contribute a multiple of \(p^{21}\). Once the digit at
position 20 is matched, the six digits at 22 through 27 are prescribed
and position 21 is free. Splitting the two contributions above
position 20 into a low digit and a six-digit key gives two possible
complementary keys, according to the low carry. Testing both and
checking the actual sum finds payments across all 257 values of
the free digit in the same join. Candidate pruning does not enter
the proof.

The four one-layer lists are generated as in
[Earlier shifts](ERDOS_404_DEPTH17_UNIFORM.md#earlier-shifts).
The [two-layer generator](generate_erdos404_joint_pairs.cpp)
interleaves the eligible offsets on consecutive layers, making
32 groups of alternating sizes 15 and 16. In local units at zero,
reduce modulo \(g=p^{15}\) for the pair starting at layer 6 and
modulo \(g=p^{15},p^{14}\) in separate runs for the pair starting
at layer 10. At level \(i=1,\ldots,4\), keep sums of adjacent
children with centered remainder of absolute value at most
\(\lfloor123\lfloor g/2^{7+25(i-1)}\rfloor/100\rfloor\).
Only the first join can wrap. Match opposite remainders at the root.
In the \(p^{14}\) run require the left remainder to be at most
\(-1\,235\,759\,751\). Concatenate both layer-10 lists.

Sort each input list by the **integer** represented by its hexadecimal
mask. Bit zero denotes \(N-jp\) in a list starting at layer \(j\).
The decompressed file contains 15-byte little-endian records. The
zero-based indices, least significant first, are as follows.

| Starting layer | 3 | 4 | 6 | 7 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| Bits | 21 | 18 | 16 | 21 | 18 | 20 |
| List size | 2,008,871 | 145,355 | 42,846 | 2,011,362 | 145,352 | 672,952 |

The remaining six bits are zero. The verifier checks physical ranges,
anchor exclusions, distinct joint masks, factorial values and all
reported extrema. The generation filters are only a way to reconstruct
the binary choices.

Run the Bash block under [Earlier shifts](ERDOS_404_DEPTH17_UNIFORM.md#earlier-shifts)
from the repository root through its first loop ending in the line
starting with “done”, using all six layers 3, 4, 7, 8, 11 and 12.
Keep the same shell and its variables. No GPU is required for these
earlier masks. Use Linux, GCC 13 with OpenMP, Python 3.12 and
approximately 40 GiB of RAM.

~~~bash
g++ -std=c++20 -O3 -march=native -fopenmp "$src/generate_erdos404_joint_pairs.cpp" -o "$d/pairs"
export OMP_NUM_THREADS=10
"$d/pairs" 6 15 > "$d/masks6"
"$d/pairs" 10 15 > "$d/masks10"
"$d/pairs" 10 14 >> "$d/masks10"
python3 "$src/verify_erdos404_joint_payment.py" "$d"
python3 "$src/verify_erdos404_joint_edits.py" "$d"
~~~

The terminal enumeration is a separate input to the proof. Its
[replay](ERDOS_404_DEPTH18_ROWS.md#how-to-reproduce-the-enumeration)
is unchanged. For a uniform lift the earlier construction still has
to provide sufficient matched mass for the remaining middle requests
at every boundary, or exploit additional structure of those actual
terminal sets. At growing depths the quotient lemma requires new
input estimates on compatible physical choices.
