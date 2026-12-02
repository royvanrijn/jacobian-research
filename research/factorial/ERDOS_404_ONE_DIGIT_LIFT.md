# One-digit induction for Erdős #404

The [reusable-reservoir construction](ERDOS_404_REUSABLE_RESERVOIRS.md)
uses shallow anchors and keeps small projected correction palettes
disjoint from the primary masks across depths.

Let \(p=41\) and \(J(n)=v_p(n!)\). A uniform depth-\(r\) local cover
uses the factorials on \([N-W_r,N)\), for every positive multiple \(N\)
of \(p^r\), and reaches precision \(J(N-1)+r\). In units of
\((N-W_r)!\) this means coverage modulo \(p^{D+r}\), where
\(D=J(N-1)-J(N-W_r)\). The requirement includes \(N\) with exact
valuation larger than \(r\). The [uniform nine-digit theorem](ERDOS_404_FACTORIAL_SUMS.md#prime-41-and-equal-low-residues)
gives the base cover with \(W_9=3p\).
The uniform certificates below extend this base to \(W_{10}=8p\) and
\(W_{11}=13p\).

## The one-digit induction

**Theorem (One-digit induction with disjoint reservoirs).**
Take widths \(W_j=p\) for \(2\le j\le6\), \(W_7=2p\),
\(W_8=W_9=3p\), \(W_{10}=8p\), \(W_{11}=13p\), and for \(r\ge12\) take
\(W_{2a}=p^a\), \(W_{2a+1}=2p^a\). At step \(r\ge10\) assume uniform
depth-\(j\) covers in these widths for every \(2\le j<r\).
Then a reserved set covers modulo \(L=p^{D+r-1}\), leaving a positive
fraction of the window free, uniformly in \(r\) and \(N\).
From disjoint reservoirs in the free set, take one nonempty lower
fibre of each reservoir's subset-sum support. Let \(S_i\subseteq\mathbb F_p\)
be their upper supports. A depth-\(r\) cover follows if
\[
                         \sum_i (|S_i|-1)\ge p-1.                 \tag{1}
\]
The fibres and reservoirs can depend on \(N\). With the uniform size-eleven
base, carrying out this step for every \(r\ge12\) gives \(f(1,41)=\infty\).

Put \(A=N-W_r\) and \(B=N-W_{r-1}\). Reserve \([B,N)\) for the
depth-\((r-1)\) cover. For every boundary \(C\in(A,B]\) of size
\(j=v_p(C)\ge2\), reserve \([C-W_j,C)\). These intervals fit in
\([A,B)\). Indeed, for \(r\ge12\), \(A\) is a multiple of \(p^a\).
Each such boundary has size at most \(a\), and therefore lies at
distance at least \(p^j\ge W_j\) from \(A\). At odd \(r=2a+1\) the
sole size-\(a\) boundary in the window is \(N-p^a\). At \(r=10,11\)
all interior boundaries have size one.

The interior reserved intervals are disjoint or nested. Endpoints
of sizes \(i\le j\) differ by at least \(p^i\). When the smaller
endpoint is later, its width at most \(p^i\) ensures disjointness.
When it is earlier, the later start is divisible by \(p^i\). This
uses \(W_j\equiv0\bmod p^i\) only when \(i\le v_p(W_j)\).
For \(i>v_p(W_j)\) use \(W_j<p^{v_p(W_j)+1}\le p^i\),
which gives disjointness from the endpoint distance. In the aligned
case an earlier endpoint inside the later window has at least
\(p^i\) room before that endpoint measured from the later start,
so its entire interval is contained. Use just the maximal intervals.

In each ordinary layer outside those intervals within \([A,B)\),
reserve the six offsets \(0,2,3,4,5,10\), whose subset sums cover one
digit in units of the layer's first factorial. Traverse the disjoint
intervals and layers in order. A cover ending at \(C\) fills all
digits up to \(J(C)\), after the preceding choices have filled the
digits up to \(J(C-W_j)\). This works also at \(C=B\). Thus the
prefix fills modulo \(p^{J(B)-J(A)}\). The terminal cover, multiplied
by \(B!/A!\), fills through \(D+r-1\).

For \(r\ge12\) the exposed prefix has length at least \(W_r/2\).
Since \(A\equiv0\)
modulo \(p^j\) for all interior sizes \(j\), the interior reserves
cost at most \(W_r\sum_{j\ge2}W_j/p^j<W_r/35\). For this estimate
the contribution from \(j=2,\ldots,6\) is below \(1/40\), the next
five terms are \(2p^{-6}+3p^{-7}+3p^{-8}+8p^{-9}+13p^{-10}\), and every term
from \(j\ge12\) is at most \(2p^{-\lceil j/2\rceil}\). All starts
and ends are multiples of \(p\). Hence at least
\((35/p)(1/2-1/35)W_r\) sites are free: 35 per ordinary layer left
after the interior and terminal reserves. At \(r=10,11\) the exact
count is 175.

Fix a representative modulo \(L\) for each lower fibre. The sum
of these representatives is fixed, so the reserved terms can
correct all remaining low digits for any prescribed target.
Once those terms are chosen, only an upper translation remains.
Repeated application of [Cauchy–Davenport](https://doi.org/10.1112/jlms/s1-10.37.30)
gives \(|\sum_iS_i|\ge\min(p,1+\sum_i(|S_i|-1))\), which proves
the step. Forty disjoint, individually nonzero binary switches
are one sufficient case. To pass from local covers to \(f(1,41)\),
use the depth corresponding to the exact valuation at each
boundary, the [all-boundary induction](ERDOS_404_FACTORIAL_SUMS.md#prime-41-and-equal-low-residues),
and [compactness](ERDOS_404_FACTORIAL_SUMS.md#uniform-lifting-obligation).

## Affine certificate at depth ten

**Proposition (Affine one-digit certificate).**
For the depth-ten layout let \(A=N-8p\) and
\(P_I(X)=\sum_{j\in I}\prod_{i=1}^{j}(X-8p+i)\), where \(I\) uses
only free sites. Here \(D=7\), so the lower and full precisions are
\(16\) and \(17\). Let \(I_0\) be a reference in a family of masks
with the same constant modulo \(p^{16}\) and derivative modulo
\(p^6\). For every \(N=p^{10}u\), their relative upper residues are
\[
 a_I+ub_I \pmod p,\qquad
 a_I=\frac{P_I(0)-P_{I_0}(0)}{p^{16}},\qquad
 b_I=\frac{P_I'(0)-P_{I_0}'(0)}{p^6}.                       \tag{2}
\]
A family realizing every value for each \(u\bmod p\) certifies the
depth-ten cover uniformly. Disjoint families can instead satisfy
(1) for each of the \(p\) parameter classes.

The Taylor identity follows by binomial expansion, since all terms
of degree at least two in \(N\) are multiples of \(p^{20}\). The
common lower residue of the family is allowed to depend on \(u\),
and (2) uses the difference from a reference to remove its carry.
For binary reservoirs, a pair with \((a_I,b_I)\ne(0,0)\) fails to
contribute one to (1) at at most one class, which is \(-a_I/b_I\)
if \(b_I\ne0\). Thus 41 disjoint pairs with distinct exceptional
classes also suffice. The class \(u=0\) is necessary for the strong
induction, as it includes all boundaries divisible by \(p^{11}\).

**Theorem (Depth ten at the first prime-41 boundary).**
At \(N=p^{10}\), the window of 328 factorials gives full coverage
modulo \(p^{17}\) in units of \((N-328)!\). Consequently
\[
                         f(1,41)\ge671\,132\,965\,507\,619.
\]

The [41 masks](erdos404_prime41_size10_first_boundary.txt) are subsets
of the 175 free positions. The [verifier](verify_erdos404_prime41_size10_first_boundary.py)
recomputes the actual weights at \(N=p^{10}\), checks the lower anchors,
and checks that the 41 sums have lower residue zero and distinct
upper digits. The six anchors in each of the five prefix layers
cover modulo \(p^5\). The last three layers supply eleven more
digits by the depth-nine theorem. The masks supply the last digit
while preserving the first 16. The same masks work for the whole
boundary class \(N\equiv p^{10}\pmod{p^{17}}\) by integral evaluation.

The search used eight lists of free-site subset sums and two
successive matches on four digits each. The final join matched the
remaining lower digits and retained one mask for each upper digit.
The checker uses only the retained masks and ordinary integer
arithmetic. Replay with Python 3.12 from the repository root.

~~~sh
python3 research/factorial/verify_erdos404_prime41_size10_first_boundary.py
~~~

The smaller covers from the [prime-41 induction](ERDOS_404_FACTORIAL_SUMS.md#prime-41-and-equal-low-residues)
then reach the boundary \(2p^{10}\), where the nine-digit theorem adds
nine digits. The resulting precision is
\(J(2p^{10})-1=2\sum_{j=0}^{9}p^j-1=671\,132\,965\,507\,619\).
Selecting residue \(-1\) and restoring \(1!\) gives the bound.

### Uniform size ten by reusing the nine-digit masks

**Theorem (Uniform ten-digit lift at prime 41).**
For every positive \(N\) divisible by \(p^{10}\), the window of 328
factorials gives full coverage modulo \(p^{17}\) in units of
\((N-328)!\). In particular all size-ten jumps lift and
\[
                         f(1,41)\ge13\,758\,225\,792\,906\,210.
\]

To make the finite certificate uniform, use the internal structure
of the nine-digit cover. Reserve six anchors in each of the first
seven layers and the whole final layer. They cover modulo \(p^{13}\)
by setting seven ordinary digits and six terminal digits. The
[nine-digit masks](erdos404_prime41_size9_witnesses.txt.xz) occupy
free sites in layers five and six, numbered from zero. The
[new masks](erdos404_prime41_size10_witnesses.txt) occupy free sites
in layers zero through four. The anchors and both mask families
therefore use disjoint sites.

Each mask has constant divisible by \(p^{13}\) and derivative divisible
by \(p^5\), in units of \((N-328)!\). The verifier checks the first
congruence by evaluating the mask polynomial at zero modulo \(p^{17}\),
and the second by checking that the increment at \(p^{10}\) vanishes
modulo \(p^{15}\). Taylor expansion shows that the normalized upper
residue after division by \(p^{13}\) is \(a+ub\pmod{p^4}\), with
\(b\) divisible by \(p^2\). It suffices to check \(p^2\) parameter
classes, including zero. For each of these classes
the [verifier](verify_erdos404_prime41_size10.cpp) forms the old upper
support and its translates by the new masks and the empty mask.
Their union is all of \(\mathbb Z/p^4\mathbb Z\). Changing the masks
preserves the first 13 digits previously set by the anchors.

The search used the nested constant–derivative lattices to match
subsets from the first five layers. It sorted the 175 free sites by
valuation and used the joint lattice after layers two and four for
the early joins. Those lattices have indices \(p^4\) and \(p^8\).
The last two partial lists were already zero at constant precision
seven and derivative precision five. The final join fixed six
further constant digits and produced 2,465 prefix masks. The first
120 sufficed in the exact coverage check.
The exact check reads those masks and the existing 550,455 nine-digit
masks directly. Replay from the repository root using GCC 13.3.0 and
`xz`.

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra research/factorial/verify_erdos404_prime41_size10.cpp \
  -o /tmp/verify_erdos404_size10
set -o pipefail
xz -dc research/factorial/erdos404_prime41_size9_witnesses.txt.xz \
  | /tmp/verify_erdos404_size10 research/factorial/erdos404_prime41_size10_witnesses.txt
~~~

At the first boundary of size eleven, \(N=p^{11}\), the ten-digit
cover is still available. The smaller-jump covers and this terminal
lift reach \(J(p^{11})-1=\sum_{j=1}^{10}p^j\). Taking the residue \(-1\)
and including \(1!\) gives the claimed bound. The next certificate
uses the same two reservoirs and expands one of their mask families.

## Extending the sumset across another digit

**Proposition (Sumset extension across one prime digit).**
Let \(q\) be a power of \(p\) and let \(S,T\subseteq\mathbb Z/(pq)\)
be nonempty supports on disjoint sites. Suppose \(S\) projects onto
\(\mathbb Z/q\). Write \(S_x,T_x\subseteq\mathbb F_p\) for their upper
fibres, using representatives \(0\le \bar x<q\) for the lower classes.
Then the upper fibre of \(S+T\) over \(t\) is
\[
 \bigcup_{s\bmod q}\left(S_{t-s}+T_s+
             \left\lfloor\frac{\overline{t-s}+\bar s}{q}\right\rfloor\right).
 \tag{6}
\]
A sufficient condition for full coverage is that for every \(t\) there
is an \(s\) with \(|S_{t-s}|+|T_s|\ge p+1\). The exact test in (6)
also permits several fibres to supply different upper digits.

For a fixed lower pair the floor in (6) is the carry from adding
their representatives. Taking all compatible lower pairs proves
the identity. The sufficient condition follows by Cauchy–Davenport
on the upper group. Thus \(T\) can change the previously covered
digits, with \(S\) realizing the corresponding lower target. If
\(H=(\mathbb Z/(pq))\setminus S\), another exact test is
\(\bigcap_{b\in T}(H+b)=\varnothing\). Once \(S\) has only a small
set of holes, this uses their intersection under the new shifts.

A lower bound using only cardinalities is also available. Every
nontrivial subgroup of the cyclic \(p\)-group contains the upper
kernel of order \(p\). A set that projects onto \(\mathbb Z/q\)
and is stabilized by this kernel is the full group. Since every
nonempty translate of \(S\) projects onto \(\mathbb Z/q\), any
proper \(S+T\) has trivial stabilizer. [Kneser's theorem](https://arxiv.org/pdf/1303.3539)
gives \(|S+T|\ge\min(pq,|S|+|T|-1)\). In particular, disjoint
reservoirs with \(\sum_i(|T_i|-1)\ge pq-|S|\) suffice even when all
of them vary the low class. For a binary switch the growth is
elementary: as long as \(S\) is proper, no nonzero translation
stabilizes it, so \(S\cup(S+b)\) gains at least one element.

### The quadratic size-eleven window

**Proposition (Quadratic reduction in the 533-term window).**
Take \(W=13p=533\) at \(N=p^{11}u\). The twelve ordinary anchor
layers and the last six-digit cover give precision 18. The two
size-ten mask families embed in the last eight layers, where their
sumset still projects onto the next four digits. The first five
layers leave 175 new free sites. For a mask on these sites write
\(a,b,c\) for the constant, linear and quadratic coefficients of
its normalized weight polynomial at zero. If \(p^{18}\mid a\)
and \(p^{10}\mid b\), its correction after division by \(p^{18}\) is
\[
                     a/p^{18}+p^3u(b/p^{10})+p^4u^2c\pmod{p^5}.   \tag{7}
\]
It suffices to check the sumset of the old support and these new
corrections modulo \(p^5\) for all \(p^2=1\,681\) classes of \(u\).
Masks in one common constant and derivative class also work, with
(7) applied to their differences from a reference mask.

The factors \(N-533+i\) for \(1\le i<533\) have exactly twelve
multiples of \(p\) and none of \(p^2\), giving \(D=12\). The six
reserved offsets in each ordinary layer correct one digit.
The final \(p\)-term cover corrects six more. Multiplying the old
normalized polynomials by the first five layers' factorial ratio
adds valuation five to their constants, giving divisibility by
\(p^{18}\). That multiplier's derivative is divisible by \(p^4\),
so the old linear coefficients are divisible by \(p^{10}\).
The multiplier has five factors divisible by \(p\) at zero, and
each coefficient of degree at most two retains at least three
of these factors. Thus the old quadratic coefficient vanishes
modulo \(p\). The multiplier after division by \(p^5\) is a unit,
so the old support still projects onto \(\mathbb Z/p^4\) by the
uniform size-ten theorem.

The target modulus is \(p^{23}\), so terms of degree at least
three vanish at \(N=p^{11}u\). Equation (7) follows by division,
and replacing \(u\) by \(u+p^2\) leaves (7) unchanged. In a common
nonzero class all masks have the same low contribution at the
actual boundary, which the anchors absorb. The reference mask
then contributes only a common upper translation. In particular
a ternary signed mask with the two requisite congruences gives
a pair of legal subset alternatives on its positive and negative
sites. There are \(28\log_2(41)\approx150.01146\) nominal bits in the
two congruences, leaving about \(24.98854\) out of 175 bits. This
guarantees some common class of at least
\(\lceil 2^{175}/41^{28}\rceil\) masks by pigeonhole. It gives no
lower bound on the number of distinct upper values in that class.

A projected missing-residue test can relax the derivative condition
on a pair of new masks. Suppose their difference still satisfies
\(p^{18}\mid a\), but only \(p^7\mid b\). Write
\(d(u)=a/p^{18}+u(b/p^7)+p^4u^2c\pmod{p^5}\) for the switch.
For each fixed \(u_0\bmod p^2\), the old support is fixed, with
missing set \(H_{u_0}\). The new shift is constant modulo
\(p^{\min(5,2+v_p(b/p^7))}\) on that class. If its projection avoids
the difference set of the projected holes, then the holes and their
translate are disjoint for every \(u\) in the class. Different
classes may use different switches. For \(p^{10}\mid b\) the test
uses the full group, including the quadratic term.

**Theorem (Disjoint quadratic switch at size eleven).**
In the 533-term window, one new binary reservoir on the first five
layers extends the old support from four upper digits to five,
uniformly at all positive boundaries divisible by \(p^{11}\).

Use the 4,201 selected masks from the enlarged prefix family in
the last eight layers, including the empty mask and the 120
size-ten prefix masks. Keep the 550,455 nine-digit masks. In
the first five layers use the two masks from the
[quadratic switch certificate](erdos404_prime41_size11_quadratic_switch.txt).
Its first line selects the middle masks by their index in the
enlarged file. The next two lines encode the positive and negative
alternatives, with the low bit at \(N-533\). The switch uses 136
sites. In each exposed layer the unused sites' subset sums cover
all 41 ordinary residues, so these sites can serve as the prefix
anchors. The two outer masks and all remaining reservoirs thus
use disjoint sites whenever a choice is made.

The signed difference of the outer alternatives preserves the
18 anchor digits. In units of \(p^{18}\) its upper shift is
\[
        92\,952\,511+51\,087\,363u+7p^4u^2\pmod{p^5}.         \tag{8}
\]
The verifier derives the three coefficients using the first
three coefficients of the product recurrence. The derivative
is divisible by \(p^7\). For each \(u_0\bmod p^2\), the old support
has at most three holes, so it already projects onto the full
group of four upper digits. There are 388 holes across 345 classes
before adding the outer choice.

To check the shift in the old support's coordinates, divide by the
unit \(F_{5p}(N)/p^5\), where \(F_{5p}\) is the product of the first
\(5p\) factors. This unit is constant modulo \(p^5\) as \(N\) ranges
over multiples of \(p^{11}\). In fact each of the five factors
divisible by \(p\) can first be divided by \(p\), and the resulting
factors vary by multiples of \(p^{10}\). In the old coordinates the
projection of (8) modulo \(p^2\) is \(480+743u_0\). For all 1,681
classes this shift separates the projected hole set from its
translate. Hence the original hole sets are disjoint under the
actual shift for every lift of every class. The anchors correct
the lower digits after subtracting the common contribution of
the two outer alternatives modulo \(p^{18}\).

The outer masks were found by matching ternary signed lists in
nested constant–derivative lattices, with a final join at constant
precision 18 and derivative precision seven. Using all sites in
the signed search allows ordinary anchors to be chosen from the
complement afterward. The replay checks those anchor alphabets
directly. The quadratic term in (8) is nonzero. Membership in
the projected difference set depends only on the two lowest
upper digits, which are fixed on each checked class.

Replay from the repository root using GCC 13.3.0 and `xz` 5.4.5.

~~~sh
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra \
  research/factorial/verify_erdos404_prime41_size11.cpp -o /tmp/verify_erdos404_size11
set -o pipefail
xz -dc research/factorial/erdos404_prime41_size9_witnesses.txt.xz \
  | OMP_NUM_THREADS=8 /tmp/verify_erdos404_size11 research/factorial/erdos404_prime41_size11_witnesses.txt \
      research/factorial/erdos404_prime41_size11_quadratic_switch.txt
~~~

### Uniform size eleven in the 328-term window

**Theorem (Uniform eleven-digit lift at prime 41).**
For every positive \(N\) divisible by \(p^{11}\), the window of 328
factorials gives full coverage modulo \(p^{18}\) in units of
\((N-328)!\). Thus all size-eleven jumps lift and
\[
                         f(1,41)\ge564\,087\,257\,509\,154\,651.
\]

Keep the seven ordinary anchor layers and the final six-digit
cover from the size-ten proof. Keep the 550,455 nine-digit masks
on the two late free layers. On the first five layers use the
[enlarged family of 7,269 prefix masks](erdos404_prime41_size11_witnesses.txt),
including the empty mask and all 120 masks used for size ten.
The two mask families and the anchors occupy disjoint sites.

In this window \(D=7\). The anchor precision is still 13 and the
desired full precision is 18. Since \(N=p^{11}u\), the terms of
degree at least two vanish modulo \(p^{18}\). Both mask families
have constant divisible by \(p^{13}\) and derivative divisible by
\(p^5\). In units of \(p^{13}\), their values are
\(a/p^{13}+p^3u(b/p^5)\pmod{p^5}\), of period \(p^2\).
The [verifier](verify_erdos404_prime41_size11.cpp) checks these
congruences by evaluating the mask polynomials at zero and at
\(p^{11}\). It forms the cyclic union of the translates of the
old support for each of the 1,681 parameter classes. This covers
all \(p^7=194\,754\,273\,881\) parameter and upper-residue pairs.
The extra prefix masks need only preserve the first 13 digits.
Their combined support with the nine-digit masks covers the
remaining five digits.

The enlarged prefix family was obtained from three seeds of the
nested constant–derivative search used for size ten. Use the same
executable for the affine replay.

~~~sh
set -o pipefail
xz -dc research/factorial/erdos404_prime41_size9_witnesses.txt.xz \
  | OMP_NUM_THREADS=8 /tmp/verify_erdos404_size11 research/factorial/erdos404_prime41_size11_witnesses.txt
~~~

Five ordinary anchor layers can be prepended to place this cover
in the prescribed 533-term window. They fill five extra low digits
and multiply the 328-term contribution by \(p^5\) times a unit.
This gives precision 23 in that window. At the first size-twelve
boundary \(N=p^{12}\), the eleven-digit cover is still available.
Together with all smaller covers, it reaches precision
\(J(p^{12})-1=\sum_{j=1}^{11}p^j\). Taking the residue \(-1\) and
including \(1!\) gives the stated bound.

### The first size-twelve boundary

**Theorem (Depth twelve at the first prime-41 boundary).**
At \(N=p^{12}\), the window of 533 factorials gives full coverage
modulo \(p^{24}\) in units of \((N-533)!\). Consequently
\[
                         f(1,41)\ge1\,128\,174\,515\,018\,309\,303.
\]

Reserve the six ordinary anchors in each of the first twelve
layers and the whole final layer. They cover modulo \(p^{18}\).
Use the 7,269 enlarged masks and the 550,455 nine-digit masks
on the same late sites as at depth eleven. Their exact sums
in the 533-term units still preserve 18 lower digits.
The [new outer family](erdos404_prime41_size12_first_boundary.txt)
uses different sites, in the first five layers away from the
ordinary anchors. It consists of 36 masks and the empty mask.
At this boundary the sums of all 37 masks vanish modulo
\(p^{18}\). With the old mask families, they cover every residue
of the six-digit upper group modulo \(p^6\).

The [verifier](verify_erdos404_prime41_size12_first_boundary.cpp)
recomputes the actual weights at \(p^{12}\) and checks the anchors,
the three disjoint mask supports and the upper sumset. The search
used nested lists with scalar weights at this boundary. Replay
from the repository root using GCC 13.3.0 and `xz` 5.4.5.

~~~sh
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra \
  research/factorial/verify_erdos404_prime41_size12_first_boundary.cpp \
  -o /tmp/verify_erdos404_size12_first_boundary
set -o pipefail
xz -dc research/factorial/erdos404_prime41_size9_witnesses.txt.xz \
  | OMP_NUM_THREADS=7 /tmp/verify_erdos404_size12_first_boundary \
      research/factorial/erdos404_prime41_size12_first_boundary.txt \
      research/factorial/erdos404_prime41_size11_witnesses.txt
~~~

The uniform covers through size eleven suffice before \(p^{12}\)
and strictly between \(p^{12}\) and \(2p^{12}\). At the latter
boundary the eleven-digit cover reaches precision
\(J(2p^{12})-1=2\sum_{j=0}^{11}p^j-1\). Choosing residue \(-1\)
and including \(1!\) proves the bound. A uniform depth-twelve
cover at every multiple of \(p^{12}\) remains open.

## Restrictions on switch constructions

**Proposition (Minimum support and promotion depth under a terminal reserve).**
Use the prescribed widths and reserve the whole previous terminal
interval. At \(N=p^r\), any nonzero switch on the exposed sites
preserving precision \(J(N-1)+r-1\) changes at least
\(((\log p)/2-o(1))r/\log r\) factorials as \(r\to\infty\).
Also, in any tree of disjoint signed factorial sums where every
internal merge strictly promotes valuation by at most \(K\) over its
minimum child valuation, a root of valuation at least \(J(N-1)+r-1\)
requires
\[
                    K\ge \frac{J(W_{r-1})+r-1}{\log_2 W_r}.       \tag{3}
\]
The tree claim holds at every boundary divisible by \(p^r\).

For the support estimate write \(T=J(N-1)\), and partition the signed
change into inclusion-minimal nonempty packets vanishing modulo
\(p^T\). For a packet of length \(m\le k\), with least index \(n\),
the signed prefix through offset \(d\) has quotient by \(n!\) of
magnitude at most \(kN^d\). This integer is nonzero, since every
factorial from \(2!\) onward dominates the sum of earlier ones.
Each proper prefix must have valuation at least that of the next
term, because the whole packet vanishes modulo \(p^T\). The full
packet has valuation at least \(T\). Counting multiples of \(p\)
gives the next offset plus one, or the terminal distance \(N-n\),
at most \(p(2+\log_p k+d\log_p N)\). Iterating from \(d=0\) gives
\(N-n\le [C_p(1+r+\log(k+1))]^k\). Every exposed index has
\(N-n>W_{r-1}=p^{r/2+O(1)}\). If \(k\le r\) the logarithms give
the claimed lower bound, which also holds for \(k>r\).

For (3) all free leaves are below \(B=N-W_{r-1}\), and
\(T-J(B-1)=J(W_{r-1})\) by termwise valuation. A strict promotion
requires at least two children attaining the minimum valuation.
Following two such children at each merge decreases valuation by
at most \(K\) per step and therefore yields at least
\(2^{\lceil(J(W_{r-1})+r-1)/K\rceil}\) disjoint leaves. There are
at most \(W_r\) leaves. In particular a bounded promotion per
internal merge cannot construct the switches for these widths.
The restriction allows direct longer rearrangements, merges with
large valuation gain, or an induction reserving only the actual
support of the previous certificate.

**Proposition (Width-growth lower bound for whole-terminal reservation).**
Let \(W_r\) be increasing widths, with \(W_9\ge p\), and write
\(\ell_r=W_r-W_{r-1}\), \(D_r=J(W_r-1)\). If the exposed prefix
supports a pair of different subsets agreeing through precision
\(D_r+r-1\) at every boundary divisible by \(p^r\), then necessarily
\[
                  2W_r^{\ell_r-1}>p^{D_r+r-1}.                   \tag{4}
\]
Consequently, a scheme of this kind that works at every sufficiently
large step must have
\[
 \log W_r\ge\left(\sqrt{\frac{2\log p}{p-1}}-o(1)\right)\sqrt r . \tag{5}
\]

For each fixed \(r\), take a positive boundary \(N\) with
\(N>W_r\) and \(p^{D_r+r}\mid N\). Every normalized weight agrees
with the integer specialization at \(N=0\) through the full precision.
Within the exposed prefix these specialized weights grow in absolute
value by a factor at least \(W_{r-1}+1\). Thus a nonempty signed
difference of exposed subsets has a nonzero specialized value, with
absolute value less than \(2W_r^{\ell_r-1}\). A lower collision at
this boundary requires that nonzero integer to be divisible by
\(p^{D_r+r-1}\). This uses the strengthened induction's quantifier
over boundaries with valuation larger than \(r\).

By Legendre's formula \(D_r=W_r/(p-1)-O(\log W_r)\). Inequality (4)
gives \(\ell_r\log W_r/W_r\ge c-o(1)\) with \(c=\log(p)/(p-1)\).
For \(x_r=\log W_r\) this implies
\(x_r-x_{r-1}\ge\ell_r/W_r\ge(c-o(1))/x_r\). The function
\(t(2x_r-t)\) is increasing for \(0\le t\le x_r\), so
\(x_r^2-x_{r-1}^2\ge2c-o(1)\). Summing proves (5). In particular,
a whole-terminal reservation with polynomially growing windows
cannot supply the required same-lower switches for the strong
induction.

**Proposition (Promotion bound using the whole factorial prefix).**
Let \(T=J(N-1)\). In a tree of disjoint signed factorial sums using
indices below \(N\), suppose every strict promotion raises the
minimum child valuation by at most \(K>0\). If the root has finite
valuation \(V\), then
\[
                  V-T\le K\log_2\frac{p}{1-2^{-1/K}}.           \tag{9}
\]
Consequently, a tree reaching \(T+r-1\) requires a promotion of
size at least \((1-o(1))r/\log_2 r\) at fixed \(p\).

Assign mass \(2^{v/K}\) to a node of finite valuation \(v\).
Drop zero children when bounding a nonzero parent. In a strict
promotion at least two children attain the minimum valuation.
Each of them has at least half the parent's mass. When there
is no promotion, a minimum child already supplies the parent's
mass. Thus root mass is bounded by the total mass of the leaves
used to bound it. At most \(p\) positive factorial indices have
any single valuation, since their indices lie between successive
multiples of \(p\). Hence the total leaf mass is bounded by
\(p,2^{T/K}\sum_{j\ge0}2^{-j/K}\), which gives (9). For the
asymptotic conclusion, if \(K\ge r\) it holds directly. Otherwise
\(\log_2(p/(1-2^{-1/K}))\le\log_2 r+O_p(1)\). This argument
allows all prefix sites, including the previous terminal window.

## Exact boundary congruences at arbitrary degree

**Proposition (Newton tests for uniform factorial boundary classes).**
Fix \(p,r,L\) with \(r,L\ge1\), and let \(P\) have integer
coefficients and degree less than \(W\). Use either all boundaries
divisible by \(p^r\) or those of exact valuation \(r\). In the first
case take \(u_k=k\), and in the second take \(u_k\) to be the
increasing sequence of positive integers prime to \(p\), starting
with \(u_0=1\). Put \(G_k(X)=\prod_{i<k}(X-p^r u_i)\) and write
\(P=\sum_{k<W}c_kG_k\) in this monic integral basis. The congruence
\(P(N)\equiv0\bmod p^L\) at every boundary of the chosen type is
equivalent to
\[
       c_k\equiv0\pmod{p^{(L-e_k)_+}},\qquad
       e_k=\begin{cases}
          rk+J_p(k),&\text{all boundaries},\\
          rk+m+J_p(m),\quad m=\lfloor k/(p-1)\rfloor,&\text{exact valuation}.
       \end{cases}                                             \tag{10}
\]
It suffices to evaluate at the first \(\#\{k<W:e_k<L\}\) sample
points. At \(p=41\) this is three samples for \((r,L)=(11,23)\)
and two for \((12,24)\). Equality of two masks is tested by applying (10) to their
difference. To check a proposed boundary period \(p^b\) for a
normalized mask difference above low cutoff \(L\), test
\(P(X+p^{r+b})-P(X)\) at the desired full or projected precision.
For exact valuations take \(b\ge1\) so the period preserves units.

These are explicit [\(p\)-ordering](https://arxiv.org/pdf/2310.12949)
computations. In the first case \(G_k(p^r u)=p^{rk}k!\binom{u}{k}\),
with equality of the valuations at \(u=k\). In the second case the
units run periodically through all \((p-1)p^{j-1}\) invertible
classes modulo \(p^j\). At \(u_k\) exactly \(\lfloor k/((p-1)p^{j-1})\rfloor\)
earlier samples agree modulo \(p^j\), and every unit class has at
least that many. Summing over \(j\ge1\) gives \(m+J_p(m)\). Thus
\(G_k\) has minimum valuation \(e_k\) on the chosen domain, attained
at the \(k\)-th sample. The coefficient test follows by induction
at the successive sample points: later basis terms vanish there,
and the earlier terms have passed the test. Conversely (10) makes
each summand vanish throughout the domain. Samples below \(W\)
can be shifted to positive boundaries by a multiple of \(p^{L+r}\),
which preserves their evaluations and the domain.

For all boundaries, the period condition alone at precision \(Q\)
has exact lattice index
\(p^{\sum_{k=1}^{W-1}(Q-b-rk-J_p(k))_+}\).
Indeed write \(d_k=p^{rk}k!c_k\). By Vandermonde's identity the
coefficient of \(\binom{u}{t}\) in the shift difference is
\(\sum_{j\ge1}\binom{p^b}{j}d_{t+j}\). Its first coefficient as
a linear form in the \(c_k\) is \(p^{b+r(t+1)}(t+1)!\).
Every other coefficient is divisible by this one in \(\mathbb Z_p\),
since \(v_p(\binom{p^b}{j})\ge b-v_p(j)\) and \(r(j-1)\ge v_p(j)\).
Dividing row by row gives an upper triangular change of variables
with diagonal one. Thus the period-only constraints have the
stated index. This index does not count the additional restrictions
from imposing a common lower class at the same time.

The quotient of the integer polynomial lattice by equality at
all boundaries has order \(p^{\sum_{k<W}(L-e_k)_+}\). Normalized
factorial weights have degrees \(0,\ldots,W-1\) and are monic, so
they give another integral basis of the same lattice. If available
sites are a subset \(I\), the image of their integer span has order
at least \(p^{\sum_{k\in I}(L-e_k)_+}\). To see this, vary the
coefficient of each degree \(k\in I\) through one interval of length
\(p^{(L-e_k)_+}\). At the greatest degree where two choices differ,
their Newton coefficient difference survives (10).

In particular when \(L\asymp W\), \(W/r\to\infty\), and a positive
fraction of the first \(\lfloor L/(2(r+C_p))\rfloor\) degrees is
available for a fixed sufficiently large \(C_p\), the image has
base-\(p\) logarithm \(\Omega(W^2/r)\). This follows because each
of those degrees has \(e_k\le L/2\). For the exponential window
schedule this is larger than the \(O(W)\) bits available to subset
masks. Counting therefore does not guarantee a repeat of the
entire boundary function, even with exact valuation samples and
Newton coordinates. This is a limitation of that counting argument.
Pointwise equal-low masks may still be plentiful.

The earlier depth cover alone also gives no small-hole projection.
For example, the section \(\{0,\ldots,q-1\}\subset\mathbb Z/(pq)\)
projects onto all of \(\mathbb Z/q\), and its holes project onto
all of \(\mathbb Z/q\) as well. The size-eleven certificate used
extra information about where holes lie. An unbounded version
needs a uniform statement about the actual carry supports or
an invariant for just the carry required by the anchored target.
