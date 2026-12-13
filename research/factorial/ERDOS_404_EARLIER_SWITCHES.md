# Earlier progressions and their boundary dependence at 257

Let \(p=257\), \(N=p^{18}u>0\), \(A=N-12p\), and use \(A!\) units.
Write \(j\) for the layer \([N-jp,N-(j-1)p)\). Reserve the nine
[ordinary anchor offsets](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments)
in each layer. The earlier masks below use only nonanchors of
layers 3 through 10. The terminal masks use only nonanchors of layers
1 and 2. Thus a common payment on the anchors and layers 11 and 12
is always allowed.

## Which requests can be repaired

**Theorem (Earlier progressions with a fixed 28-digit payment).**
Suppose \(u=\mu+p^8v\), where \(\mu\) is 0 or 1. In the following
table all masks in a row have value
\[
           p^{25}x+p^{28}z\pmod{p^{29}}.
\]
At \(v=0\bmod p\) the first \(L\) masks have \(z=a+jt\bmod p\)
in their listed order \(0\le j<L\). The minimum counts distinct
last digits using the full row as \(v\) varies.

| \(\mu\) | \(x\) | \(a\) | \(t\) | \(L\) | Masks | Minimum | Attained at \(v\bmod p\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 9,661,440 | 18 | 107 | 80 | 214 | 131 | 236 |
| 1 | 3,105,792 | 222 | 102 | 86 | 218 | 133 | 86 |

At the two central classes \(N=\mu p^{18}\bmod p^{27}\),
encode six bits by \(j=\sum_{i=0}^5 2^i e_i\) and select mask \(j\).
In particular all 32 settings of the first five bits work with changes
\(t,2t,4t,8t,16t\). This is a table of whole binary masks.
Its alternatives can overlap. It does not assert disjoint physical
switches.

For **every** \(v\), the union of the earlier and terminal sites
realizes the whole subgroup \(p^{25}\mathbb Z/p^{29}\mathbb Z\).
Consequently for any *fixed* payment \(c\) on the reserved sites,
every extension of \(c\bmod p^{25}\) through precision 29 is possible.
In particular for each prescribed first 16 digits there is a choice
of the next nine digits for which **all** four final digits are possible.
The case \(\mu=0\) includes every boundary divisible by \(p^{26}\).

**Proof.** The [literal file](erdos404_depth18_earlier_masks.txt)
contains \(\mu\) and a hexadecimal mask, with bit \(i\) at
\(N-10p+i\). For each mask write \(f(X)\) for its sum of products
\(\prod_{s=1}^{2p+i}(X-12p+s)\). The
[checker](verify_erdos404_depth18_earlier.py) rejects sites outside
the eight layers and anchor overlaps. It computes the value and
derivative at \(X=\mu p^{18}\) by starting at \((1,0)\) and replacing
\((a,b)\) by \((ca,a+cb)\) for every new factor of value \(c\).
It checks the constant through 29 digits, the stated progression,
and \(p^2\mid f'(\mu p^{18})\). Hence
\[
 f(N)= f(\mu p^{18})+
 p^{28}v\big(f'(\mu p^{18})/p^2\big)\pmod{p^{29}} .
\]
Terms of order at least two vanish since \(52\ge29\).
Testing all 257 digits of \(v\) gives the displayed minima.

For a requested multiple of \(p^{25}\), subtract the common
\(p^{25}x\) through precision 28. The
[terminal enumeration](ERDOS_404_DEPTH18_ROWS.md#the-last-two-layers)
gives at least 141 possible last digits with this residual fixed,
on the terminal sites alone. This is the guarded pair calculation
there, before adding any earlier payment. The two digit sets have
sizes summing to more than 257. Intersect the earlier set with the
required digit minus the terminal set, accounting for the fixed carry.
At \(v=0\bmod p\) one may instead use just the first 26 terms,
since the terminal set meets every nonconstant progression of that
length. Adding \(c\) translates the resulting subgroup.
The [first lower payment at seventeen](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments)
on layers 11 and 12, together with the anchors, pays through precision
16. This proves the claimed order of choices.

The nine intervening digits matter. The earlier
[five-digit payments](ERDOS_404_MATCHED_GUARDS.md#all-guards-in-the-twelve-layer-window)
can pay through precision 25, but they use layers 3 through 10 too.
Adding their masks to the table can repeat a factorial. The theorem
does not give a repair for an arbitrary 25-digit request.

### Finding and replaying the masks

The search used the layer 3, 4, 7 and 8 lists of the
[earlier construction](ERDOS_404_DEPTH17_UNIFORM.md#earlier-shifts)
and additional masks on pairs of layers 5 and 6, and 9 and 10.
For the latter two pairs interleave the nonanchor sites at each
offset. Join lists of binary sums on 32 consecutive groups of
alternating lengths 15 and 16, retaining small centered remainders
at intermediate joins. At the root require zero locally through
15 digits on layers 5 and 6, and through 14 digits on layers 9
and 10. These give multiples of \(p^{21}\) and \(p^{16}\)
respectively in the common units.

At the two base parameters join layers 7 through 10 to zero modulo
\(p^{20}\). Retain several possible digits at position 20, numbering
from zero. For each such digit join layers 3 and 4 to cancel it and
index those sums by the next four digits. Match the first block plus
the layers 5 and 6 contribution to the complementary index, including
the carry at position 20. The result vanishes modulo \(p^{25}\).
Group by the next three digits and scan last digits in cyclic orders
of steps 1 through 128. Backtrack to one whole mask per retained
digit. Search filters only discard alternatives. All evidence for
existence is in the literal masks, so reproducing the large joins is
unnecessary.

From the repository root run

~~~bash
python3 research/factorial/verify_erdos404_depth18_earlier.py
~~~

This checks the two tables and the limitations below. The assertion
about the terminal summand uses the separate
[terminal replay](ERDOS_404_DEPTH18_ROWS.md#how-to-reproduce-the-enumeration).

## Regrouping the same masks

**Proposition (Exact row limits for the 432 earlier masks).**
Allow any regrouping of the pooled masks into rows, with a common
extra payment held fixed. The following maxima are over the indicated
parameters and every row at the given precision.

| Condition on \(u=N/p^{18}\) | Equal digits required | Maximum masks in one row |
|---|---:|---:|
| \(u\ne 0,1\bmod p^8\) | 28 | 6 |
| \(p\mid u\) | 29 | 7 |
| \(p^9\mid u\) | 29 | 1 |

The masks are linearly independent over \(\mathbb F_2\) as incidence
vectors. Even two fixed disjoint binary switches would give four
distinct settings whose bitwise sum modulo two is zero. Thus the
lookup implementation cannot be read as such a switch construction
using the listed alternatives.

**Proof.** Binary Gaussian elimination on the physical masks gives
432 pivots. For each mask compute \(a=f(0)\) and
\(b=f(p^{18})-f(0)\bmod p^{29}\). Then \(f(N)=a+bu\bmod p^{29}\)
since \(36\ge29\). Every \(b\) vanishes modulo \(p^{20}\), and
the 432 constants are distinct modulo \(p^{29}\). This proves
the third line.

For each pivot mask \((x,y)\), including it in its own row, solve
\[
                 (b-y)u=x-a\bmod p^k
\]
for each mask \((a,b)\). With \(g=\gcd(b-y,p^k)\) this gives
no solution unless \(g\mid x-a\), and otherwise one class modulo
\(p^k/g\), including the possible modulus one. For each class
meeting the allowed parameter domain, add its multiplicity and those
of all classes containing it. These are simultaneous agreements.
Conversely at any allowed parameter choose a smallest class
containing it among the matches. All other matches contain that
class since the moduli are powers of the same prime. This proves
the maximum computed by the checker is exact. The maxima in the
first two lines occur, for example, at \(1+p^7\) and \(184p^8\)
respectively.

In particular at *every* depth \(r\ge19\) in these twelve layers,
a common predecessor row requires agreement through \(r+10\ge29\)
digits and \(p\mid u\). Seven masks cannot supply a 26-term
progression. A varying extra payment can change which masks coincide.
The bounds apply only with the extra payment fixed.

### Recognizing disjoint switches

**Lemma (When a progression of binary masks splits into switches).**
Suppose \(2^k\) distinct binary masks agree on the lower digits and
realize exactly a progression of \(2^k\) last digits of step \(t\ne0\)
in \(\mathbb F_p\), with \(2(2^k-1)<p\). They are all the settings
of \(k\) fixed changes on pairwise disjoint sets of sites, up to a
common fixed part, if and only if their affine dimension over
\(\mathbb Q\) is \(k\). In that event the changes can be oriented
and ordered to have last digits \(t,2t,\ldots,2^{k-1}t\).

Indeed disjoint changes are linearly independent, giving necessity.
In the reverse direction choose \(k\) coordinate projections that
are independent on the space of differences. The projection is
injective, so its image is the entire binary \(k\)-cube. Every other
coordinate is affine on this cube with values in \(\{0,1\}\).
Each nonzero coefficient is \(1\) or \(-1\), by restriction to an
edge. The sum of their absolute values is the range of that coordinate
and is at most one. Thus each site is constant, a bit, or its
complement. The sites controlled by different bits are disjoint.

Orient the bits away from the setting at the start of the progression.
Subtract its digit and divide by \(t\). Each one-bit change has an
integer representative between 1 and \(2^k-1\). Adding it to any
partial sum in that interval or at zero cannot wrap modulo \(p\),
so all subset sums as integers are precisely \(0,\ldots,2^k-1\),
without repetitions. In increasing order the first change must be 1
and every next change must be one more than the maximum already
covered, proving the assertion.

For the literal masks, independence over \(\mathbb F_2\) implies
independence over \(\mathbb Q\) by a nonzero minor. Any 32 of them
have affine dimension 31. This test concerns the form of the
implementation. The progression intersection proof itself works at
any rank.

## A necessary condition at growing depth

**Lemma (Boundary cost of a catalogue of alternative pairs).**
Let \(p\) be prime and \(F=r+D\) with \(r,D\ge1\). Consider any
finite family of integer mask polynomials evaluated at \(p^r u\).
One wants \(L\) distinct last digits in a common row modulo
\(p^{F-1}\) for each \(u\), allowing both the row and its members to
vary. For each unordered pair take its difference \(g\) and put
\(e=v_p(g'(0))\), allowing infinity. Give the pair weight
\[
 w(g)=
 \begin{cases}
 0 & e<\min(r,D),\quad p^{r+e}\nmid g(0),\\
 (p-1)/p^{D-e} & e<\min(r,D),\quad p^{r+e}\mid g(0),\\
 1 & e\ge\min(r,D).
 \end{cases}
\]
Then \(\sum_g w(g)\ge\binom L2\) is necessary. One may omit
pairs that are never eligible for the same row. The count is over
pairs of alternatives, retaining multiplicities of identical
difference polynomials.

**Proof.** A contributing pair requires \(v_p(g(p^ru))=F-1\).
In the low derivative case \(e<\min(r,D)\) its variation is
divisible by \(p^{r+e}\), giving the zero case above. When also
\(p^{r+e}\mid g(0)\), after division by \(p^{r+e}\) the polynomial in \(u\) has unit
linear coefficient and all higher coefficients divisible by \(p\).
It preserves valuations of differences, by factoring out the input
difference. Thus it permutes every residue ring modulo a power of
\(p\). The required output valuation is \(D-e-1\), which occupies
exactly \(p-1\) classes modulo \(p^{D-e}\). For the remaining pairs
use the trivial upper bound one. Count incidences over \(u\bmod p^D\).
Each parameter must receive at least \(\binom L2\) incidences.
No uniformity in the choice of witnesses is assumed.

In particular when \(D\le r\), any *single* list of \(L\) masks
giving \(L\) distinct last digits in one row for every \(u\)
must have all derivatives equal modulo \(p^D\). If all eligible
pairs have \(e\le E<\min(r,D)\), a pool of \(n\) alternatives
must satisfy
\[
          \binom n2 \ \ge\ \binom L2\,p^{D-E}/(p-1).
\]
The bound does not require the Taylor expansion to stop at the
linear term. For factorial windows with \(W<p^r\) take
\(D=v_p((W-1)!)\) when positive. The physical mask polynomial
is an integer polynomial, and \(v_p(N-d)=v_p(d)\) for
\(0<d<W\) even at higher valuations. A construction varying its
other payments must count the corresponding full alternatives.

This restricts attempts to reuse a small, low-derivative catalogue.
It does not produce the uniformly compatible rows needed either for
all targets at eighteen or for induction to infinity.
