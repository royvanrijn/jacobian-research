# Reusable reservoirs for prime-41 factorial subsums

This develops a shallow-anchor alternative to the whole-terminal
reservation in the [one-digit induction](ERDOS_404_ONE_DIGIT_LIFT.md).
The known valuation bound and the scope of the size-twelve
certificate are unchanged. The large reservoir is assigned the
coverage work. Small reservoirs are used only against its residual
holes, and their sites can be kept fixed relative to the boundary.

## Projected holes and disjoint correction menus

Work at a boundary \(N\) with target precision \(D+r\) in units of
the first factorial in the window. An independent anchor covers
modulo \(p^L\), where \(L=D+s\). A *menu* is a family of alternative
subsets on one reservoir. Its masks have one common lower class
modulo \(p^L\) at the actual boundary. Subtracting a reference mask
and dividing by \(p^L\) gives its upper support in
\(G=\mathbb Z/p^{r-s}\mathbb Z\). The anchor absorbs the sum of the
fixed lower classes. Choices from different menus can be added when
their reservoirs are disjoint. Choosing more alternatives within
one menu gives more translates, with only one alternative used.

**Proposition (Projected-hole recurrence for disjoint reservoirs).**
Let \(S\subseteq G\) be the primary support, and let \(E=\pi(G\setminus S)\)
for the reduction \(\pi:G\to Q=\mathbb Z/p^h\mathbb Z\). Adding a
disjoint correction menu with upper support \(C\) gives
\[
       \pi\bigl(G\setminus(S+C)\bigr)
       \subseteq\bigcap_{c\in\pi C}(E+c).                         \tag{1}
\]
In particular \(|\pi C|>|E|\) suffices for full coverage. At a fixed
boundary this bound can be iterated over disjoint corrections.
For \(Q=\mathbb F_p\) and \(E\ne Q\), one addition reduces the
projected hole count to at most \(\max(0,|E|-|\pi C|+1)\). The same
bound holds in \(\mathbb Z/p^h\mathbb Z\) if \(\pi C\) can be
translated to zero and units.

The exact missing set before projecting is
\(\bigcap_{c\in C}((G\setminus S)+c)\), which proves (1). A member of
the projected intersection would require \(x-\pi C\subseteq E\).
Its complement is \((Q\setminus E)+\pi C\). Cauchy–Davenport gives
the prime case. In the prime-power case translate the palette so
it contains zero and its remaining elements are units. If the
complementary sumset is proper, its stabilizer \(K\) is proper.
The unit shifts give \(|\pi C+K|\ge|K|+|\pi C|-1\), because they
are outside the coset containing zero. Kneser gives the claimed
lower bound for the complementary sumset. This only uses the
translation-invariant cardinalities and thus allows a nonzero
reference shift.

A bound for arbitrary prime-power palettes uses their images in
all coarser quotients. Put \(T=\pi C\). When \(E\) is proper,
the new projected hole count is at most
\[
 \max_{0\le e<h} p^e\left(\left\lfloor\frac{|E|}{p^e}\right\rfloor
                     -|T\bmod p^{h-e}|+1\right)_+ .               \tag{2}
\]
Indeed if \(F=\bigcap_{t\in T}(E+t)\) is nonempty then \(F-T\subseteq E\).
Its stabilizer has order \(p^e\) for some \(e<h\). The cardinality
of \(F-T\) is at most \(p^e\lfloor|E|/p^e\rfloor\), and Kneser gives
at least \(|F|+p^e(|T\bmod p^{h-e}|-1)\). This proves (2).

If the fibres of \(\pi\) have size \(d\), the primary support
has at least \(|Q|-b\) complete fibres exactly when \(|E|\le b\).
In particular \(|E|\ge |Q|-\lfloor |S|/d\rfloor\). This is a
necessary density budget for a correction based solely on
\(|T|>|E|\). It also explains why a small relative number of
unprojected holes can still require a large palette.

A refinement from projection modulo \(p^h\) to \(p^{h+1}\) at the
*same upper precision* multiplies the current hole bound by at most
\(p\). This is a genuine recursion over corrections and projections
of a fixed missing set. Passing to the next *upper precision* also
requires control of the new lifts. For instance, the intervals
\([0,p^m)\) and \([0,p^h)\) in \(\mathbb Z/p^{m+1}\mathbb Z\) can be
the lifts of a full old primary support modulo \(p^m\) and a
palette covering modulo \(p^h\). For \(m>h\) their sumset at the new
precision has holes projecting to every class modulo \(p^h\).
Even a full old primary support gives no projected deficit bound
from this information alone.

There is an exact refinement rule for the unrepaired primary.
Let \(\rho:G'\to G\) forget the final upper digit and let \(S'\) be
the new primary support. Put \(S=\rho(S')\), \(E=\pi(G\setminus S)\),
and
\[
       U=\{x\in S:|S'\cap\rho^{-1}(x)|<p\}.
\]
The new projected hole set is exactly \(E\cup\pi(U)\). An absent
coarse residue contributes its entire fibre of holes. A present
coarse residue contributes a hole precisely when it belongs to
\(U\). If the new menu merely contains the old coarse support on
projection, the old projected hole set still bounds the absent
coarse contribution. Thus an inductive bound can use
\(b_{r+1}\le b_r+|\pi(U)|\) at the same projection, after aligning
the normalization. The old primary is used here before applying
its separate correction palette, so a corrected zero deficit
cannot be substituted for \(b_r\) while keeping those sites reserved.

There is a second way to use (1) with a large catalogue of admissible
mask alternatives on one correction reservoir. At a finite set of
boundaries \(u\), let \(E_u\) be the holes projected after any fixed
baseline choices. For \(x\in E_u\) let \(\theta_u(x)\) be the fraction
of catalogue masks whose shift \(b_u\) satisfies \(x-b_u\in E_u\).
Include the baseline among the menu options and draw \(k\) further
masks from the catalogue. The expected number of survivors in the
projected intersections is
\(\sum_u\sum_{x\in E_u}\theta_u(x)^k\). When it is below one,
conditional expectation chooses a single successful menu of at
most \(k+1\) options. This is the restricted-catalogue version of
the averaging step in [Bollobás–Janson–Riordan, Theorem 3.1](https://www2.math.uu.se/~svantejs/papers/sj240.pdf).
It concerns the available mask shifts and can be verified using their
actual values at each boundary.

## A linear reusable layout

**Proposition (Shallow anchors with reusable primary masks).**
Set \(p=41\) and \(s=6\). Use the known local covering widths through
size eleven, padding the size-eleven width to \(13p\), and for
\(r\ge12\) put
\[
 a=\lfloor\log_p(24r)\rfloor,\qquad
 W_r=\max\{13p,\lfloor24r/p^a\rfloor p^a\}.
\]
Assume the smaller sizes have full local covers with these widths.
At a multiple \(N\) of \(p^r\), reserve only the smaller interior
windows, the ordinary digit anchors and the final \(p\)-term
six-digit cover. Their support covers modulo \(p^{D+6}\).
They leave a positive fraction of the window free and the free
sites in the two layers before the final layer are available for
a fixed terminal correction. The primary masks on the remaining
sites can be retained when moving to a larger jump.

The widths are monotone, are linear in \(r\) up to constants, and
are of the form \(b p^a\) with \(1\le b<p\), where the maximum
with \(13p\) can instead use \(a=1,b=13\). The cut \(A=N-W_r\)
aligns to all interior boundaries, since their sizes \(j\) are at
most \(a\). At a size-\(j\) interior boundary \(B\), its assumed
width \(W_j\le p^j\) fits because \(B-A\ge p^j\). At size one
use the ordinary six anchors. Choose the lower digits through
successive interior boundaries, restarting the preceding choice
at the start of the corresponding smaller window when necessary.
Every preceding choice then uses indices strictly before that
window. This works using the union of the reserved intervals.
They occupy a fraction at most \(\sum_{j\ge2}W_j/p^j<1/35\).
Away from these intervals there are 35 sites per ordinary layer
after choosing the six anchors. The final block lifts the low
cover from \(D\) to \(D+6\). No size-two or larger boundary occurs
within the last \(3p\) sites.

For reuse, let the old width be \(W'\le W_r\). Relative to the
boundary, the valuations of the old offsets stay the same because
\(v_p(N-d)=v_p(d)\) for \(0<d<W_r<p^r\). The newly exposed
interior reservations end at or before the old start. Use the same
correction sites in both windows. Embed the primary masks on
their old relative sites. Their weight polynomials are multiplied
by the ratio of the two normalization factorials, of valuation
\(D-D'\) where \(D'=J(W'-1)\). Thus an old common lower class
modulo \(p^{D'+6}\) embeds as a common lower class modulo
\(p^{D+6}\) at the actual boundary, whenever the old equality holds
there. For \(r\ge18\) the new lower cutoff has \(D+6\le r\), so
the lower-class equalities for that layout can be tested at zero.
The correction options remain independent of the embedded primary
menu. Each new depth can enlarge the primary menu within its sites.
For growing correction windows, permanently assign eight of the
35 free offsets in each ordinary layer to correction. The primary
uses the remaining 27. This preserves reuse when later corrections
extend farther back. The available primary bits are at least
\((27/p)(1-1/35)W_r-O(1)\). Since \(W_r\ge12r\) and \(D\le W_r/40\),
this exceeds \((D+r)\log_2 p\) by a positive linear margin. This
count places no condition on how the sums are distributed.

This gives an all-depth implication with an explicit remaining
input. Supply the finite smaller covers in these widths, and at
every larger boundary find primary masks in one common lower
class with \(|\pi H|<|\pi C|\) for the chosen terminal correction.
The anchors and (1) then give the full local lift. The boundary
induction and compactness give \(f(1,41)=\infty\). The implication
requires a bound on the actual primary holes at the new precision.

## Deterministic short correction reservoirs

**Proposition (Short terminal menus with growing projected support).**
In the shallow-anchor layout, for sufficiently large \(h\) with
\(h\le r/2\), a terminal reserve using \(O(h/\log h)\) sites has a
fixed menu whose projected support modulo \(p^h\) has cardinality
at least \(2^{c h/\log h}\) for some \(c>0\). It uses no sites in
the final anchor layer and leaves the other free sites for the
primary. The menu depends on \(h\) and the reserved site pattern.
For a fixed such pattern and \(h\), the menu is reusable at every
sufficiently large boundary.

Choose a multiple \(V\) of \(p\) just below
\((\log p)h/(2\log h)\), and use eight free sites per untouched
ordinary layer in the last \(V\) terms, excluding the final layer.
The same interior-reservation count costs at most
\(V\sum_{j\ge2}W_j/p^j<V/35\): a protected interval meeting this
piece must end within it, and there are at most \(V/p^j\) such
endpoints of size \(j\). Thus the number \(n\) of sites is at least
\((8/p)(1-1/35)V-O(1)\). Normalize by \((N-V)!\) and put
\(d=J(V-1)\). At zero the weights are signed descending products.
Their absolute values strictly more than double between successive
chosen offsets, so two masks have distinct integer sums there.
Any difference has magnitude less than \(2(V-1)!<p^h\) for all
sufficiently large \(h\). This proves injectivity modulo
\(p^{d+6+h}\) at zero. Since \(d+6+h\le r\), the same residues
are obtained at the actual boundary.

By pigeonhole a common lower class modulo \(p^{d+6}\) contains at
least \(2^n/p^{d+6}=2^{\Omega(h/\log h)}\) masks, using
\(d\le V/(p-1)\) and \((8/p)(1-1/35)>\log_2(p)/(p-1)\).
Their projected upper residues are distinct. Multiplying by the
normalization ratio carries the common lower class to precision
\(D+6\) and acts by a unit on the projected shifts modulo \(p^h\).
The menu can be constructed by grouping the exact mask sums at
zero. This gives correction supply against an upper bound on
projected holes that grows more slowly than the menu size.

### Fixed palettes on 50 or 57 sites

**Proposition (Exact fixed palettes for one and two projected digits).**
In the terminal \(3p\)-term window, 50 free sites supply all 41
projected shifts modulo \(p\), and a separate allocation of 57
free sites supplies all \(41^2\) projected shifts modulo \(p^2\).
Both allocations preserve the lower cutoff \(D+6\) after embedding.
They work at every boundary with \(p^9\mid N\) and \(p^{10}\mid N\),
respectively. They are alternative reserves for the primary family.
Three smaller alternatives have one, two or three independent
binary switches on 11, 26 or 41 sites and give respectively
2, 4 or 8 distinct projected shifts modulo \(p\).

In units of \((N-3p)!\), the cutoff is \(2+6=8\).
The masks only use free sites in the first two layers, omitting
the six ordinary anchors in each and leaving the last layer to
its six-digit cover. Their sums at zero vanish modulo \(p^8\).
After division by \(p^8\) the projected residues are exact, and
specialization transfers modulo \(p^{8+h}\) whenever \(r\ge8+h\).
The local-to-global ratio is \(p^{D-2}\) times a unit. Thus a
full projected palette stays full at every actual boundary.
The corresponding large-family condition is that at least one
complete projected fibre survives at the full upper precision.
The original nine-digit mask archive also gives all \(p^3\)
projected shifts on at most 70 sites by the same transfer at
\(r\ge11\).
For the binary cases each signed difference vanishes modulo
\(p^8\). Use the union of the negative alternatives as a
reference mask. The differences then compose additively and
the low class stays fixed because the switch sites are disjoint.
The three binary cases tolerate up to 1, 3 or 7 projected holes.
The [witness file](erdos404_reusable_palettes.txt) and
[replay](verify_erdos404_reusable_palettes.py) check the fixed
footprints, anchor disjointness and projected counts.

~~~sh
python3 research/factorial/verify_erdos404_reusable_palettes.py
~~~

**Proposition (A 142-option fixed terminal menu).**
An alternative 50-site allocation has 142 options sharing the
zero class modulo \(p^8\) in the same terminal units. Their
projected support sizes modulo \(p,p^2,p^3\) are \(40,135,142\),
respectively. These give sufficient projected hole bounds
\(39,134,141\) at the corresponding scales by (1).

The [142 masks](erdos404_reusable_terminal_masks.txt) use the first
25 non-anchor offsets of each of the two layers before the final
anchor. The [exact replay](verify_erdos404_reusable_terminal_masks.py)
computes the integer negative-boundary weights and checks each
projected size. As in the preceding proof this palette transfers
uniformly whenever \(r\ge8+h\).

~~~sh
python3 research/factorial/verify_erdos404_reusable_terminal_masks.py
~~~

## Asymmetric allocation at depth twelve

**Proposition (Projected repair in the first size-twelve window).**
At \(N=p^{12}\) retain the 533-term window and the disjoint anchor,
early, middle and late site assignments of the
[first size-twelve certificate](ERDOS_404_ONE_DIGIT_LIFT.md#the-first-size-twelve-boundary).
Enlarge the middle menu and keep the late menu unchanged. With
160,000 middle masks the primary support leaves 45 holes in
\(\mathbb Z/p^6\mathbb Z\). They project to 45 classes modulo \(p^2\).
The empty mask and a single nonzero option from the disjoint
early menu cover them, since that shift separates the projected
hole set from its translate. With 170,000 middle masks the projected
hole count is 19, below the 37 projected options in the full early
menu. These are exact checks at the same boundary and precision.

The middle generator preserves the 18 anchor digits after
transport to the 533-term units. It searches in the original
328-term normalization with constant divisible by \(p^{13}\)
and derivative divisible by \(p^4\). At \(N=p^{12}\) that is
enough to preserve the local lower class. No trailing anchor
or old late site is used in the enlarged middle masks. The
retained old and new primary masks can be combined with the early
menu because all three sets of sites are disjoint.

| Middle masks | Full holes | Holes projected modulo \(p^2\) |
|---:|---:|---:|
| 7,269 | 2,045,853,257 | 1,681 |
| 50,000 | 14,460,763 | 1,681 |
| 100,000 | 44,268 | 1,681 |
| 140,000 | 432 | 377 |
| 150,000 | 126 | 122 |
| 160,000 | 45 | 45 |
| 170,000 | 19 | 19 |
| 180,000 | 8 | 8 |

The early menu has 37 distinct projected shifts modulo \(p^2\).
The table counts distinct middle residues with one eligible mask
per residue. The replay keeps the old residues and ranks the new
ones in a fixed order.
At 160,000 the exact check uses the nonzero shift \(749499367\)
in the upper group. At 170,000 inequality (1) suffices by
cardinality alone. The low projection remains saturated across
the first three allocations even as the full hole count drops
from over two billion to 44,268.

The fixed terminal palettes above compete with the late menu
in this example. Filtering the old nine-digit mask file to
avoid the 11-site switch leaves 260 masks. Filtering for any
of the 26-, 41-, 50- or 57-site footprints in the fixed-palette
checker leaves only the empty mask. Even multiplying their
remaining counts by the original middle and early menu sizes
and the respective palette size gives fewer than \(p^6\) upper
choices with a fixed anchor fill. This exact compatibility test
shows that a primary menu for those fixed palettes has to be
built on the complementary sites.

The [middle-mask generator](generate_erdos404_prime41_size12_middle.cpp)
and the [size-twelve checker](verify_erdos404_prime41_size12_first_boundary.cpp)
replay the table without depositing a separate enlarged mask file.
The checker verifies the lower classes at the literal boundary.
The generator uses two levels of nested-lattice matching in each
half, followed by a final join. Replay from the repository root
with GCC 13.3.0 and `xz` 5.4.5.

~~~sh
mkdir -p .scratch
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime41_size12_middle.cpp -o .scratch/generate_size12_middle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra \
  research/factorial/verify_erdos404_prime41_size12_first_boundary.cpp -o .scratch/verify_size12
for seed in 40412401 40412402 40412403; do
  .scratch/generate_size12_middle "$seed" > ".scratch/size12_middle_${seed}.txt"
done
LC_ALL=C sort -u research/factorial/erdos404_prime41_size11_witnesses.txt \
  .scratch/size12_middle_4041240[123].txt > .scratch/size12_middle_enlarged.txt
set -o pipefail
xz -dc research/factorial/erdos404_prime41_size9_witnesses.txt.xz \
  | OMP_NUM_THREADS=7 .scratch/verify_size12 --projected-calibration \
      research/factorial/erdos404_prime41_size12_first_boundary.txt \
      research/factorial/erdos404_prime41_size11_witnesses.txt \
      .scratch/size12_middle_enlarged.txt
~~~
