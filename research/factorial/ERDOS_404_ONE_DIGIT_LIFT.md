# One-digit induction for Erdős #404

Let \(p=41\) and \(J(n)=v_p(n!)\). A uniform depth-\(r\) local cover
uses the factorials on \([N-W_r,N)\), for every positive multiple \(N\)
of \(p^r\), and reaches precision \(J(N-1)+r\). In units of
\((N-W_r)!\) this means coverage modulo \(p^{D+r}\), where
\(D=J(N-1)-J(N-W_r)\). The requirement includes \(N\) with exact
valuation larger than \(r\). The [uniform nine-digit theorem](ERDOS_404_FACTORIAL_SUMS.md#prime-41-and-equal-low-residues)
gives the base cover with \(W_9=3p\).
The uniform size-ten certificate below extends this base to \(W_{10}=8p\).

## The one-digit induction

**Theorem (One-digit induction with disjoint reservoirs).**
Take widths \(W_j=p\) for \(2\le j\le6\), \(W_7=2p\),
\(W_8=W_9=3p\), \(W_{10}=8p\), and for \(r\ge11\) take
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
The fibres and reservoirs can depend on \(N\). With the uniform size-ten
base, carrying out this step for every \(r\ge11\) gives \(f(1,41)=\infty\).

Put \(A=N-W_r\) and \(B=N-W_{r-1}\). Reserve \([B,N)\) for the
depth-\((r-1)\) cover. For every boundary \(C\in(A,B]\) of size
\(j=v_p(C)\ge2\), reserve \([C-W_j,C)\). These intervals fit in
\([A,B)\). Indeed, for \(r\ge11\), \(A\) is a multiple of \(p^a\).
Each such boundary has size at most \(a\), and therefore lies at
distance at least \(p^j\ge W_j\) from \(A\). At odd \(r=2a+1\) the
sole size-\(a\) boundary in the window is \(N-p^a\). At \(r=10\)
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

The exposed prefix has length at least \(W_r/2\). Since \(A\equiv0\)
modulo \(p^j\) for all interior sizes \(j\), the interior reserves
cost at most \(W_r\sum_{j\ge2}W_j/p^j<W_r/35\). For this estimate
the contribution from \(j=2,\ldots,6\) is below \(1/40\), the next
four terms are \(2p^{-6}+3p^{-7}+3p^{-8}+8p^{-9}\), and every term
from \(j\ge11\) is at most \(2p^{-\lceil j/2\rceil}\). All starts
and ends are multiples of \(p\). Hence at least
\((35/p)(1/2-1/35)W_r\) sites are free: 35 per ordinary layer left
after the interior and terminal reserves. At \(r=10\) the exact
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
and including \(1!\) gives the claimed bound. The one-digit induction
may now start with \(r=11\).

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
