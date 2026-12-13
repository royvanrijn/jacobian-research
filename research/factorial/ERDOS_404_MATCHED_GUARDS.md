# Matched guard choices at a prescribed factorial boundary

At \(p=257\) the [four disjoint projected covers](ERDOS_404_WIDE_CARRY_REPAIR.md)
force dispersion **after** matching a prescribed projection. In every
projected row more than \(4.16\%\) of the matched tuples escape any
two proposed next digits. This is a statement about one actual boundary.
The digit is the one immediately above the projection. It can be far
below the last digit of the lift.

There is also a limitation to a proof from the two ends of the window.
The earlier requests and a final factorial block force a large collection
of omissions on the intervening sites at a failed target. Even with both
ends fixed, an abstract middle support can realize exactly the required
omissions. We identify the particular conditional supports of the middle
factorials which would have to violate that example.

At eighteen the [calculation below](#all-guards-in-the-twelve-layer-window)
uses the four previously free layers of the twelve-layer construction.
The earlier payments can request **any** three-digit terminal guard
together with **any** following digit. The remaining four digits still
have to match.

## Four independently chosen representatives

**Lemma (Conditional escape from two digits for four transversals).**
Let \(p=257\), \(a\ge1\). Take four sets in \(\mathbb Z/p^{a+1}\),
each a transversal modulo \(p^a\). Choose independently and uniformly
from them and condition their sum to be \(v\bmod p^a\). Write \(Z\)
for its next digit. Uniformly in the transversals and \(v\),
\[
 \begin{split}
 \Pr(Z\notin L)&\ge 5\,658\,112/16\,974\,593 &&(|L|=1),\\
 \Pr(Z\notin L)&\ge   707\,264/16\,974\,593 &&(|L|=2).
 \end{split}
\]
The bounds allow a translation and multiplication by a unit of the
matched sum, with the corresponding change of the requested label.
They also hold if the representative over each label is randomly
chosen in advance, independently of the four uniform labels.

Fix the four residues modulo \(p^{a-1}\), consistently with the
conditioning. In each summand subtract its fixed residue and divide
by \(p^{a-1}\). The possible results form a set of size \(p\)
in \(\mathbb Z/p^2\), with all residues modulo \(p\) distinct.
The first three choices are still independent and uniform. The fourth
choice is forced by the sum modulo \(p\). The carries from the fixed
residues just change the requested sum.

The comparison follows from [Pollard's addition theorem as stated by Alon, Theorem 4.1](https://web.math.princeton.edu/~nalon/PDFS/carry1.pdf#page=4)
on the first three sets. A direct proof of the needed comparison follows below.
Its coprimality condition holds because every
difference of distinct members within each set is a unit. If \(n\)
counts the ordered triples giving each sum and \(n_0\) is the corresponding
count for three intervals \([0,p-1]\), the theorem gives
\[
             \sum_x\min(t,n(x))\ge\sum_x\min(t,n_0(x))
\]
for every positive integer \(t\). Hence the mass of \(n\) on any
\(k\) points is at most the sum of the \(k\) largest entries of \(n_0\).
Indeed subtract from \(p^3\) and add \(kt\), taking \(t\) to be the
\(k\)-th largest interval count.

For the matched digit to be in \(L\), the triple sum must be in
a union of \(|L|\) translates of the reflected fourth set. This uses
at most \(k=p|L|\) points. The interval triple counts are symmetric
and unimodal, by successive convolution with an interval. Explicitly
the first difference of a convolution by \([0,p-1]\) is the incoming
value minus the value \(p\) steps earlier, with sign given by distance
to the centre. There is no wrap since \(3p-3<p^2\).
Outside the largest \(k\) entries there are tails of lengths
\(l=\lfloor(3p-2-k)/2\rfloor\) and \(l'=3p-2-k-l\).
Both are at most \(p-1\). The counts there, starting at each end,
are \(\binom{i+2}{2}\), starting with \(i=0\). Thus the number of
escaping triples is at least
\[
        \binom{l+2}{3}+\binom{l'+2}{3}.
\]
The lengths are \(256,256\) or \(127,128\), respectively.
Divide by \(p^3\) and average the fixed low residues. The probability
of the conditioning event is \(p^{-a}\) for every fixed choice of
representatives, which also proves the randomized assertion.

Four transversals alone cannot force a fourth attainable digit at
every request. Taking all four to be \([0,p^a-1]\) and the request
to be \(p^a-1\) gives just digits \(0,1,2\). Thus a proof of all
257 digits needs additional information on the representatives or
on other legal choices.

### Direct verification of the extremal comparison used here

Here is a self-contained proof of the particular triple estimate.
For \(A,B\subset\mathbb Z/p^2\) of sizes \(u\ge b\),
\(u+b\le3p\), suppose the distinct elements of \(B\) have unit
differences. Let \(r_{A,B}\) be the representation counts of \(A+B\).
For \(1\le t\le b\),
\[
             \sum_x\min(t,r_{A,B}(x))\ge t(u+b-t).
\]
Induct on \(b\), the singleton case being equality. There is a
translate \(C\) of \(B\) meeting \(A\) in \(0<d<b\) points.
Otherwise for every \(a\in A\) the translate carrying a specified
element of \(B\) to \(a\) lies in \(A\). This makes \(A\)
invariant under a unit difference, impossible for a nonempty
proper subset. The identity
\[
 r_{A,C}=r_{A\cup C,A\cap C}+r_{A\setminus C,C\setminus A}
\]
follows by expanding the disjoint pieces. Both second summands
in the set pairs inherit the unit condition. If \(d\ge t\)
apply induction to the first pair. Otherwise its count is
pointwise at most \(d\), so retain it in full and truncate the
second count at \(t-d\). The lower bound becomes
\(d(u+b-d)+(t-d)(u+b-2d-(t-d))=t(u+b-t)\).

Intervals give equality by the triangular or trapezoidal counts.
Hence each pair's counts sorted in decreasing order have all
partial sums bounded by those for intervals, using the same
truncation argument as above (allow \(t=0\) for the full mass).
To count triples landing in a specified set \(D\) of size \(p\)
or \(2p\), take the dot product of the counts for the first two
sets and those for \(D\) plus the negative of the third set.
Both pairs meet the hypotheses. Sorting both count vectors in
the same order can only increase the dot product by pairwise
swaps. Replace each sorted vector in turn by the interval vector,
which only increases it by summation by parts against the other
nonincreasing vector. This last dot product is attained for
intervals. Centre the three intervals of length \(p\) at zero,
and centre \(D\) at zero or \(1/2\) according to its parity.
In the half-integer case the common descending order of the
two count vectors starts \(0,1,-1,2,-2,\ldots\).
This gives exactly the central \(k\) entries of the triple
interval counts used above.


## A consequence for all four factorial families together

Use the notation of the [simultaneous placement theorem](ERDOS_404_WIDE_CARRY_REPAIR.md#many-different-matched-requests-in-every-projected-class).
For clarity let \(r\ge18\), \(p^r\mid N>0\), \(J(n)=v_p(n!)\),
\(U=p^2\lfloor p^{r-2}/r^4\rfloor\), and
\[
 \begin{gathered}
 a=r-\lceil4\log_p r\rceil,\qquad
 b=\lceil0.51a\rceil+1
 \quad\text{(increase by one if } b\equiv-1\bmod p\text{)},\\
 B=pb,\quad m=p^2\left\lfloor p^{-2}\sqrt{U/(64pr)}\right\rfloor,\quad
 X=A-m,\quad A=N-W,\quad C=A+B,\\
 D=J(C)-J(A),\quad h=a-D,\quad F=J(N-1)-J(C)+r .
 \end{gathered}
\]
Assume the same earlier binary covers for **every** divisible endpoint,
with widths at most \(pj\) for \(j\le17\) and \(U_j\) given by
the formula for \(U\) at \(j\) thereafter, through depth \(r-1\).
At eighteen these are all [finite inputs](ERDOS_404_DEPTH17_UNIFORM.md).
Take any of the surviving placements on the middle half of the width
grid in that proof. In particular at least a fifth of the original
grid works. Two facts about the placements will be used.

* On \([A,C)\) four disjoint families each cover modulo \(p^a\)
  in units of \(A!\). They use eight templates of 29 sites per layer,
  leaving 25 other sites per layer.
* All binary sums on \([X,C)\) are distinct modulo \(p^g\) in
  units of \(X!\), where \(g=\lfloor U/(5p)\rfloor\), by the
  two-width resultant exclusion in the proof. There are also
  at least \(2^{0.91m}\) ways to pay any prescribed lower label
  on \([X,A)\) through \(J(A)-J(X)\).

**Theorem (Large sets of distinct matched requests outside any two children).**
Fix a whole target \(T\) in \(X!\) units and any \(x\bmod p^h\).
For \(V\) an earlier sum on \([X,C)\) in those units write
\[
                 y=(T-V)/(C!/X!)\pmod{p^F}
\]
whenever the division is possible. This removes the indicated power
of \(p\) and inverts the unit at the remaining precision. Among
requests \(y\equiv x\bmod p^h\) there is a family of at least
\[
                 L_0=2^{0.91m+25b}p^{3a}
\]
distinct predecessor labels. For any one or two chosen digits,
at least the respective fraction in the lemma of \(L_0\) labels
have their next digit outside the chosen set. Each request admits
a genuine predecessor witness. If the full target fails, every
one of the indicated labels is defective at its requested lift.

Indeed take one of the lower payments before \(A\). Set the \(25b\)
unused sites arbitrarily. In each family choose a fixed mask at each
of its \(p^a\) labels. After subtracting the first two payments and
passing to \(A!\) units, requiring \(y\equiv x\bmod p^h\) prescribes
exactly one sum of the four labels modulo \(p^a\), since \(D+h=a\).
There are \(p^{3a}\) tuples. Their sum at precision \(a+1\)
controls the next digit of \(y\) by a permutation of the digit
values. Apply the lemma to their actual lifts. This even permits
the forbidden two digits to depend on the earlier payment, the
unused sites and the four low residues modulo \(p^{a-1}\).

Different tuples or earlier choices differ as physical masks.
Agreement of requests modulo \(p^{F-1}\) would imply agreement
of the earlier sums modulo \(p^g\), since
\(J(C)-J(X)+F-1\ge g\). This proves the claimed distinctness.
The predecessor coverage on \([C,N)\) is precisely the one in
the placement theorem. The estimate conditions on \(h\) digits,
not on all \(F-1\) digits.

## What is needed from the intervening factorials

**Theorem (Separated translates in the middle and a sharp abstract obstruction).**
Use the same placement with the slightly strengthened resultant exclusion
proved below, still retaining at least a fifth of the grid.
There is a multiple \(E\) of \(p\) with
\(U/10\le N-E\le U/8\) such that, writing
\[
 e=J(E)-J(C),\quad s=F-e,\quad G=\mathbb Z/p^F,\quad
 H=p^e G ,
\]
the following hold. In \(C!\) units let \(R\) consist of **all**
compatible earlier requests \(y\) on \([X,C)\), let \(V_0\) be
the actual middle support on \([C,E)\) and let \(T_0\subseteq H\)
be the actual final support on \([E,N)\).

1. The requests in \(R\) are distinct already modulo \(p^e\).
   The middle support meets every label modulo \(p^e\), and \(T_0\)
   projects onto \(H\) modulo \(p^{F-1}\).
2. Failure is equivalent to \(V_0\cap(R-T_0)=\varnothing\).
   The translates in this union lie in separate \(H\)-cosets.
   Thus for every \(y\in R\) at least \(|T_0|\ge p^{s-1}\)
   values of the middle support must be absent in \(y+H\), touching
   **all** \(p^{s-1}\) predecessor labels in that coset.
   In particular the preceding two-digit escape counts each
   multiply by \(p^{s-1}\) for the corresponding count of distinct
   middle labels modulo \(p^{F-1}\) with an omitted lift.
3. For **any** proper \(T_0\subsetneq H\) with the stated projection,
   including the actual final support if it is proper, the abstract set
   \[
                   V_* = G\setminus(R-T_0)
   \]
   meets every label modulo \(p^e\) and satisfies
   \[
             V_*+T_0=G\setminus R,\qquad
             1-\frac{|V_*|}{|G|}
                =\frac{|R||T_0|}{p^F}\le 2^{m+B}p^{-e}.
   \]
   In particular \(V_*+T_0\) has at least 256 choices at **every**
   predecessor label, while every compatible earlier request fails.
   The same conclusion holds for any choice of one legal final
   representative per predecessor label in \(H\). In this last
   example even \(V_*\) itself has at least 256 choices at every
   predecessor label.

For placement use the marked intervals of the [site accounting](ERDOS_404_WIDE_CARRY_REPAIR.md#placement-and-site-accounting).
They occupy less than \(0.008U\) in total. Each marked interval
has endpoints on the \(p\)-grid, so the number of grid points strictly
inside the marks is at most \(0.008U/p\). The indicated interval for
\(E\) has at least \(U/(40p)-1\) grid points. Take a safe one.
The induction on interior endpoints from the safe start \(C\)
gives the middle payment through \(e\). Starting at \(E\) instead,
use the same induction up to the start of the previous terminal
cover and that cover once. It fits since \(U_{r-1}<U/100\).
This gives the projection of \(T_0\), including at higher valuations.
Also \(s-1\ge\lfloor(U/10-1)/p\rfloor\) by counting the multiples
after \(E\).

Although \(e\) alone need not reach \(g\), agreement of requests
modulo \(p^e\) implies agreement of earlier sums at precision
\(J(E)-J(X)\). To use the resultant here we need a slightly
smaller exponent than the one in the preceding theorem. In the
**same two-width exclusion** remove placements colliding at
\(g'=\lfloor U/(10p)\rfloor\) in place of \(g\). This is sufficient
since \(E-X\ge U/8\). The resultant upper exponent is
\[
     (m+B)+r(m+B)^2<2m+U/(16p)<g'
\]
by \(m>10^4pr\), \(B<m\) and the definition of \(m\).
Thus the very same bound of \(m+B+4\) on the length of the
interval of excluded placements holds. Remove just this one interval,
which includes the collisions at \(g\). All placement conclusions
above hold with the same lower fraction of a fifth on this refined
grid. In this theorem use that refined grid.

At a requested \(y\) a representation is exactly an intersection
of \(V_0\) with \(y-T_0\), since the three site intervals are
disjoint. The coset separation proves the count. The digit
immediately after the \(h\) fixed digits is unchanged in these
translates since \(e\ge\lfloor(U/8-B)/p\rfloor>h+1\).

For the last assertion only the cosets indexed by \(R\) lose any
elements and none loses all of them. A missing output \(w\)
of \(V_*+T_0\) requires \(w-T_0\subseteq R-T_0\). Its coset forces
a single \(y\in R\), so \(w-T_0=y-T_0\) by equal size.
The stabilizer of \(T_0\) is trivial. Otherwise it contains the
order-\(p\) subgroup, and the predecessor projection then gives
\(T_0=H\). Hence \(w=y\). The converse holds by construction.
Use \(|R|\le2^{m+B}\) for the density estimate.

This example keeps even the **entire** compatible earlier mask set.
Only the middle is replaced. It rules out a contradiction from
the two end supports, the indicated projections and high global
density alone. It does not show that the actual middle factorials
can behave this way. For example, a sufficient way to rule out
failure would be to find one of the specified \(y\) with
\[
            |V_0\cap(y+H)|>p^s-|T_0|.
\]
A differently shaped smaller set also suffices if it hits
\(y-T_0\). When \(T_0=H\) the middle projection by itself suffices.

## All guards in the twelve-layer window

**Theorem (Two uniform five-digit payments and all guard changes at eighteen).**
Let \(257^{18}\mid N>0\), \(A_0=N-12p\), and use \(A_0!\)
units. The starting valuation of layer \(j\), with sites
\([N-jp,N-(j-1)p)\), is \(12-j\). Use the same nine
[ordinary anchors](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments)
per layer. The following two payments are available on nonanchors.

| Layers | Every multiple of | Modulus | Digits above valuation 11 |
|---|---:|---:|---:|
| 7 through 10 | \(p^{16}\) | \(p^{21}\) | \(5\to10\) |
| 3 through 6 | \(p^{20}\) | \(p^{25}\) | \(9\to14\) |

In particular, at every target paid through \(p^{21}\) using the
first payment and the preceding lower payments, the second block
can preserve that payment and add any multiple of \(p^{21}\)
modulo \(p^{25}\). In the \(p^{10}(N-p)!\) units of the two terminal
lists this gives all \(p^3\) guards and **all 257 digits over
each guard**. Each joint choice can be reached by at least 257
different earlier masks. This last number counts masks, without
claiming distinctness of the remaining higher digits.

Indeed first use the twelve anchor sets and the existing payment
on layers 11 and 12 through \(p^{16}\). It stays valid by
[the constant calculation at seventeen](ERDOS_404_DEPTH17_UNIFORM.md#the-physical-sites-and-the-lower-payments).
Pay through \(p^{20}\) on layers 7 through 10 and choose the
next digit of that payment arbitrarily. Layers 3 through 6 can
correct this digit and the four digits above it. This proves
the multiplicity claim. The scale conversion from \(p^{21}\)
to the terminal units multiplies by a unit. The nonanchors in
layers 1 and 2 have not been touched.

### Constant and derivative arithmetic

Write \(j=3,7\), \(c=23-j\), and take the layer-\(j\) and
layer-\((j+1)\) masks from the **full** raw lists in the
[earlier replay](ERDOS_404_DEPTH17_UNIFORM.md#earlier-shifts).
Add one mask on layers \(j+2,j+3\) from the
[retained shifts](erdos404_guard_shifts.txt). These use the four
formerly free layers \(5,6,9,10\), with 248 nonanchor positions
available per layer. A record gives \(j+3\) followed by a hexadecimal
mask. Bit zero denotes \(N-(j+3)p\), with the sites in increasing order.

For every mask let \(a,b\) be the constant and linear coefficients
of its sum in the common normalization, computed by the recurrence
\((a,b)\mapsto(-ia,a-ib)\) for multiplication by \(X-i\),
starting from \((1,0)\) at \(A_0\). For the two old lists
\(p^c\mid a\) and \(p^{18} b\equiv0\bmod p^{c+5}\).
The second property also follows because each product on those
layers contains at least \(11-j\) multiples of \(p\) at zero,
and a linear term removes at most one. For the new list the
[decoder](verify_erdos404_guard_shifts.py) checks
\[
             p^{c+1}\mid a,\quad p^{c-14}\mid b,
       \quad b/p^{c-14}\equiv\beta_j\bmod p .
\]
There are 160 witnesses in each new list, distinct already in
\(a/p^{c+1}\bmod p^3\), with \(\beta_3=216,\ \beta_7=69\).
They were found by joining binary lists on the interleaved two
layers and retaining a common slope. Only the supplied masks
enter the proof.

Let \(L,R\) denote the two old constant lists divided by \(p^c\)
modulo \(p^5\), and \(S\) the new list divided by \(p^{c+1}\)
modulo \(p^4\). For \(N=p^{18}u\) the combined value divided by
\(p^c\) is exactly
\[
                 L+R+pS+p^4 u\beta_j\bmod p^5 .
\]
All quadratic terms vanish because \(36\ge c+5\).
The common last term is a translation, including for \(u=0\bmod p\).
The old list lengths and the exhaustive result for \(L+R+pS\) are

| \(j\) | Left | Right | Targets | Missed |
|---:|---:|---:|---:|---:|
| 3 | 2,008,871 | 145,355 | 1,121,154,893,057 | 0 |
| 7 | 2,011,362 | 145,352 | 1,121,154,893,057 | 0 |

The [bitmap verifier](verify_erdos404_guard_cover.cu) fixes the low
digit \(d\) and puts \(m_0=p^4\). For each \(l\) take each \(r'\)
with low digit \(d-l\bmod p\). Mark
\[
    \lfloor l/p\rfloor+\lfloor r'/p\rfloor+[l\bmod p>d]
                \pmod{m_0}.
\]
This is exactly \((l+r'-d)/p\). For every output word of 32 bits
intersect the missing bits after cyclically translating by each
\(s'\in S\). The source word at position \(z\) starts at
\(z-s'\bmod m_0\). The final partial word has one valid bit.
An unaligned read uses the next word if present and fills any
portion beyond the modulus from the start. Bits beyond the valid
last bit in the source are zero because they were never marked.
The cumulative missing count must be zero after all 257 digits.
The largest sum before reduction is \(2m_0-1\), so 64-bit arithmetic
is used for residues and counts.

### Exact replay

Use CPython 3.12 and CUDA 13.3 on little-endian Linux. First run
the [earlier list generation loop](ERDOS_404_DEPTH17_UNIFORM.md#earlier-shifts)
for \(j=3,4,7,8\), keeping the full `masks$j` files in `$d`.
The checker reads these four physical files and the two retained
lists. The replay here used an RTX 5080.

~~~bash
set -euo pipefail
src=research/factorial
python3 "$src/verify_erdos404_guard_shifts.py" "$d"
nvcc -arch=sm_120 -O3 -std=c++20 "$src/verify_erdos404_guard_cover.cu" -o "$d/guards"
"$d/guards" "$d"
~~~

The SHA-256 digests of the little-endian 64-bit decoded lists are

~~~text
3  b7d906e88031c76268ef451d9271d538782eea65d6063818ac2a5d204a7962b3
4  e9a522d36c3248e04236fbc23a5e459bc6274570162c0852ee5ca3aef723eb67
6  579d1a6921808a592f42925b4c42b520e68df00687ac2c4765b68faa5e42ae95
7  d9c487010b894a0ffb3892e63109cbded2b7643463564c269e1d9cb10b60108c
8  413ea1b7984bbd95013bab0625fada3d53a6f856cade811b0c1fc170d0551817
10 c82d08ea9f18cb2df2bea056294ac07f537f17b8fcd7717a028c3d8cbfb3bc58
~~~

### The outstanding match

Fix the request through \(p^{21}\) and write \(\mathcal E\)
for the remaining requests modulo \(p^8\) in the terminal units
after all allowed earlier choices. Write \(\mathcal L\) for the
two-list terminal sums, evaluated to **eight** digits at this \(N\).
The new computation gives \(\mathcal E\bmod p^4=\mathbb Z/p^4\).
The desired intersection \(\mathcal E\cap\mathcal L\ne\varnothing\)
needs the upper four digits in at least one of these same rows.

For the old two lists the [bucket bound](ERDOS_404_WIDE_CARRY_REPAIR.md#the-fixed-terminal-lists-have-every-first-row-exceptional)
leaves at least \(1\,565\,854\,320\) absent outputs in **each**
row. Therefore an arbitrary section of the low four digits could
still avoid \(\mathcal L\) completely. The test needed now concerns
the actual high outputs conditional on the chosen guard and digit.
This is the finite version of the middle-support issue. The
calculation does not prove a full depth-eighteen lift.
