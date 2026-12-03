# Carry buffers and complementary holes for Erdős #404

The depth-fourteen theorem covers a full three-digit primary
fibre by projected corrections. At depth fifteen the reused
primary is sparse, yet disjoint corrections still cover
the tested projected classes by moving between its rows.
A useful inductive target is a bound on the number of
remaining holes after these cross-row translations. A
short independent buffer can absorb an explicit number of
holes for the actual anchored target.

## A reservoir of compatible carries

**Proposition (Distinct carries from a short nonterminal buffer).**
Fix \(p=257\), write \(J(n)=v_p(n!)\), and let \(v_p(N)=r\).
Take \(A=N-W\ge2\) and \(C=A+B<N\), with
\[
  W\equiv0\pmod{p^s},\qquad B=p^s-p,\qquad
  s\ge2,\qquad W\le p^r,\qquad 2W^{B-1}<p^r.
\]
Assume that every smaller jump of size \(j=2,\ldots,s-1\)
has a complete local covering window of width
\(W_j\le p^j\), a multiple of \(p\).
For \(D=J(C)-J(A)\) and \(F_C=J(N)-J(C)\), put
\[
 R=(p-9)\left(\frac Bp-
              \sum_{j=2}^{s-1} n_j\frac{W_j}{p}\right),
\]
where \(n_j\) counts the boundaries of exact size \(j\) in
\((A,C]\). For each target \(X\bmod p^{D+F_C}\) in units of
\(A!\), the buffer \(A,\ldots,C-1\) supplies at least \(2^R\)
distinct compatible targets modulo \(p^{F_C}\) in units of \(C!\).
In particular, fewer than \(2^R\) omitted classes in the
normalized terminal support \(C,\ldots,N-1\) suffice for a
complete local lift. For the anchored target, any previously
attained anchored prefix through precision \(J(A)\) can be used.

Reserve the smaller windows in the buffer and the nine ordinary
anchor offsets in each valuation layer untouched by those windows.
Every smaller window fits since its boundary and \(A\) are
congruent modulo \(p^j\), and there is no interior boundary of
depth at least \(s\). The terminating boundary \(C\) is ordinary.
The reserved sites cover modulo \(p^D\).
To verify this, use the usual predecessor induction inside
the buffer. An ordinary digit uses its nine anchors, or the
entire layer if that layer is inside a reserved window.
At a higher jump, take the already covered prefix strictly
before its reserved window, then use that window for the
remaining digits. Overlap between reservations does not affect
the legality of this choice. Their union takes at most
\(\sum_j n_j W_j/p\) layers, leaving at least \(R\) free sites.
Each free binary mask can be completed using reserved sites to
reach \(X\) modulo \(p^D\).

All buffer sums are distinct modulo \(p^r\) in units of \(A!\).
In fact the weights at \(N\) specialize modulo \(p^r\) to
signed products of integers in \([W-B+1,W-1]\).
Successive magnitudes increase at least by a factor two,
so in any nonzero signed difference the last term dominates
all earlier ones. Its absolute value is strictly less than
\(2W^{B-1}\), which rules out modular cancellation.
This is the short factorial window argument applied away from
the terminal pair. If \(S\) is a completed buffer sum, its
required terminal target is
\[
    \left(\frac{C!}{p^D A!}\right)^{-1}
                  \frac{X-S}{p^D}\pmod{p^{F_C}}.
\]
Two different free masks give distinct targets, because equality
would make their completed sums agree modulo \(p^{D+F_C}\)
and \(D+F_C\ge r\). This proves the claimed supply of carries.
For the anchored target, subtract its already chosen prefix
before dividing by \(A!\) in the \(p\)-adic normalization.

If \(W_j\le pj\), the bound \(n_j\le B/p^j+1\) suffices for
\(R=\Omega_p(B)\). More explicitly,
\(n_j\le p^{s-j}\) by alignment, hence
\[
  R\ \ge\ (p-9)\left(
     \frac{p^s}{p}\left(1-\frac{2p-1}{(p-1)^2}\right)-1
                \right).
\]
Choose \(p^s\) as the largest power of \(p\) up to
\(r\log p/(2\log(pr))\), and choose \(W\) on this grid with
\(2p^s\le W\le pr\). Then \(R=\Omega_p(r/\log r)\).
For a uniform induction the terminal support may therefore
miss \(2^{\Omega_p(r/\log r)}\) classes, with the explicit
threshold \(2^R-1\), provided the smaller widths through
depth \(s-1\) are available. These are only logarithmic
depths, and the known depth-fourteen bridge supplies this
part when \(s\le15\). A proof would still need an all-depth
estimate on the combined terminal holes in compatible
widths. The buffer makes no distribution assumption on
where its own attainable carries lie.

The buffer can also be fixed independently of \(r\).
With \(s=2\), no higher interior cover is needed, and
\(B=p^2-p=65{,}792\) gives \(R=63{,}488\).
For \(r\ge2^{18}\) and \(2p^2\le W\le pr\) divisible by \(p^2\),
the height inequality holds. At \(r=2^{18}\) it follows
from \(p<2^9\), \(p>2^8\), and
\(1+27(B-1)<8\cdot2^{18}\).
It persists since \(\log(pr)/r\) decreases.
Thus the verified ordinary anchors already give an
unconditional fixed hole budget \(2^{63{,}488}-1\)
at these depths. This statement supplies the buffer,
with the required terminal hole bound left open.

An aligned width schedule satisfying this terminal hole bound
at every sufficiently large exact jump, together with a finite
bridge, closes the induction. In the growing-buffer version,
the smaller widths used inside a new buffer are precisely the
ones already supplied by induction. At the new boundary its
buffer and terminal support then give complete local coverage
in the chosen width \(W_r\le pr\). The anchored prefix induction
and compactness give \(f(1,257)=\infty\).

This separates a multiplicity problem for compatible
carries from the arithmetic problem in the terminal group.
Bado's carry criterion in §5 specifies the survival of a
single anchored path. The buffer supplies multiple
compatible continuations before a designated jump.
[A p-adic Reduction for Subsums of Factorials](https://www.researchgate.net/publication/408593445_A_p-adic_Reduction_for_Subsums_of_Factorials)

## Counting complementary holes as the boundary varies

**Proposition (Sparse incidence of translated slope holes).**
Fix a high group \(\mathbb Z/p^m\mathbb Z\) and
\(1\le h\le m\). Suppose the primary support is fixed
through a family of boundary parameters \(v\bmod p^h\).
For each chosen slope \(\beta_i\), suppose its base
correction shifts all translate by
\(p^{m-h}\beta_i v\) as the parameter changes.
For a lower label \(x\bmod p^{m-h}\), let
\(H_i(x)\subseteq\mathbb Z/p^h\mathbb Z\) be the fibre of
holes left by the slope-\(i\) menu at the base parameter.
If \(\beta_1-\beta_2\) is a unit, the number of surviving
parameter–target pairs after using these two menus is exactly
\[
                  \sum_x |H_1(x)|\,|H_2(x)|.
\]
For more slopes, first enumerate these pairs of base holes.
For \(z_i\in H_i(x)\), \(i=1,2\), the unique candidate is
\[
    v=(z_2-z_1)/(\beta_1-\beta_2),\qquad z=z_1+\beta_1v.
\]
It survives each additional menu \(j\) precisely if
\(z_1+(\beta_1-\beta_j)v\in H_j(x)\).

Indeed a missing pair \((v,z)\) in row \(x\) requires
\(z-\beta_i v\in H_i(x)\) for every \(i\). For the first two
slopes this map is invertible, giving the count and the
candidate enumeration. The test visits only holes with
matching lower labels, with no factor \(p^h\) multiplying
the first enumeration. The same count is an upper bound
if more slopes are available. Summing it across projected
target classes bounds the total omitted parameter–target
pairs. If that total is less than the carry supply in the
buffer proposition, then no parameter can exhaust the
available compatible carries. Here the carry test tolerates
exceptions in the terminal support. Neither a per-row full
fibre nor uniform absolute Fourier mixing is needed at
this step.

**Proposition (Cross-row repair with reused depth-fifteen reservoirs at 257).**
Reuse the three-layer primary and two outer correction site
allocations from the
[depth-fourteen construction](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes).
At \(N=p^{15}\), the primary in the zero projected class modulo
\(p^3\) has \(438{,}549{,}008\) residues in its high group
of order \(p^4=4{,}362{,}470{,}401\).
Every fibre modulo \(p^3\) in that group has between 5 and 55
top digits. For the three outer projected classes
\(0,1,p^3-1\), the compatible correction shifts have at most
two values in any one low \(p^3\) class. Thus any one fixed
complementary pair of low labels supplies at most
\(55\cdot2=110\) top digits, fewer than \(p\).
Using shifts across labels gives complete high coverage
in each of the three tested projected classes.

For outer projection zero, the same masks also give complete
high coverage for every \(N=p^{15}(1+p^3 v)\), \(v\bmod p\).
The \(771\)-term core modulo \(p^{17}\) is unchanged because
the boundary change is divisible by \(p^{18}\). In the
five-layer normalization, above the anchor cutoff \(p^{12}\),
the late correction changes by a multiple of \(p^7\)
because its embedded derivative is divisible by \(p\).
An early correction with derivative \(b\bmod p\) changes by
\(p^6vb\) in this upper normalization. Its projection modulo
\(p^3\) stays fixed. On dividing out the projection and
rescaling by the fixed embedding unit, its shift is
\(p^3 v\beta_b\), where \(\beta_b\) is \(b\) multiplied by
the inverse embedding unit modulo \(p\).
Consequently each slope class has a translated hole set
and distinct slopes remain distinct modulo \(p\).

The audit uses exact signed and unsigned integer operations.
The two-slope join groups the two smallest hole sets by their
low three digits and evaluates each compatible pair at its
unique parameter. It then tests the remaining slope classes
only at the surviving coordinates.

| Early slopes used | Omitted parameter–target pairs at projection zero |
|---|---:|
| \(57\) | \(1{,}029{,}849{,}115\) |
| \(57,88\) | \(1{,}446{,}886\) |
| \(57,88,227\) | \(2{,}811\) |
| \(57,88,227,222\) | \(6\) |
| \(57,88,227,222,78\) | \(0\) |

The two-slope count agrees with direct checking of all 257
parameter translations. The six remaining pairs after
four slopes provide a negative control.
The calibration covers only the specified outer projections
and parameter classes. It establishes the role of cross-row
mixing, while a bound on total holes over all projections at
growing depths remains open.

The [shared middle](generate_erdos404_prime257_width771_depth14_middle_projected.cpp)
and [early](generate_erdos404_prime257_width771_depth14_affine_rows.cpp)
generators have an extra-digit build for this test. Their
default builds reproduce all depth-fourteen rows byte for
byte. The extra-digit early generator stores the unchanged
three-digit projection and fills the four-digit support as
a \(545{,}308{,}808\)-byte bitset. It processes
462,190,388 compatible pairs before reducing duplicates.
The [sample audit](verify_erdos404_prime257_depth15_samples.py)
checks reconstructed physical masks and exact coefficient
arithmetic. The [palette decoder](verify_erdos404_prime257_depth15_palette_points.py)
checks the masks at the actual boundary.
The [projected replay](verify_erdos404_prime257_depth15_palette_targets.cpp)
uses all legal shifts in each of the three outer projected
classes. Prefixes of 225, 218 and 235 shifts already cover
the respective high groups. Using only slope \(219\)
leaves \(21{,}832{,}461\), \(19{,}634{,}552\) and
\(7{,}564{,}516\) holes in those three groups.
The [sparse slope replay](verify_erdos404_prime257_depth15_slope_incidence.cpp)
checks the incidence table using the two base-hole sets.

Use the generated raw palettes from the depth-fourteen
replay, GCC 13.3.0 with OpenMP and CPython 3.12.3.

~~~sh
src=research/factorial
work=.scratch/p257-depth15
outer=.scratch/p257-depth14
mkdir -p "$work"
for task in generate_erdos404_prime257_width771_depth14_middle_projected \
            generate_erdos404_prime257_width771_depth14_affine_rows; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    -DERDOS404_PROJECTED_EXTRA_DIGIT=1 "$src/$task.cpp" -o "$work/$task"
done
"$work/generate_erdos404_prime257_width771_depth14_middle_projected" \
  17000000 1 > "$work/middle.bin" 2> "$work/middle.log"
"$work/generate_erdos404_prime257_width771_depth14_affine_rows" \
  "$work/middle.bin" "$work/primary.bin" 1 2> "$work/early.log"
python3 "$src/verify_erdos404_prime257_depth15_samples.py" \
  "$work/early.log" "$work/middle.log" "$work/middle.bin"
python3 "$src/verify_erdos404_prime257_depth15_palette_points.py" \
  "$outer/palette_early.txt" "$outer/palette_late.txt" "$work/palette"
inverse=$(cat "$work/palette_unit.txt")
for task in verify_erdos404_prime257_depth15_palette_targets \
            verify_erdos404_prime257_depth15_slope_incidence; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/$task.cpp" -o "$work/$task"
done
"$work/verify_erdos404_prime257_depth15_palette_targets" "$work/primary.bin" \
  "$work/palette_low.bin" "$work/palette_late.bin" "$inverse" 0 1 16974592
"$work/verify_erdos404_prime257_depth15_slope_incidence" "$work/primary.bin" \
  "$work/palette_low.bin" "$work/palette_late.bin" "$inverse"
~~~

| Input | SHA-256 |
|---|---|
| Middle stream | b1f7245fba8243380385431781823c5199599285de010f2236fb44dd122ea94a |
| Primary bitset | 765858d9676878c79b9c171765d40cd195c83350c1c377d23618f81cb5462b2f |
| Early palette coefficients | c61bf3dd5b6b2bd1a719e6dadce363349c05909945d1e9b8139d06c79e691908 |
| Late palette coefficients | dbb40a8caa2b9fe3c6f67b6718b41a20ba1b759709de7fdee274879b4480a7a2 |

## Why the anchored target still needs exact high digits

**Proposition (A prescribed-target obstruction for truncated factorial units).**
Let \(p=257\), \(N=p^r\), \(T=J(N-1)\) and \(F=T+r\).
For sufficiently large \(r\), suppose an anchored witness
exists modulo \(p^{T-1}\).
There are positive surrogate weights on \(2,\ldots,N-1\)
that preserve their factorial valuations, their first \(r-1\)
unit digits, and their global residues modulo \(p^{T-1}\).
They obey the factorial recurrence at all those precisions.
They admit an anchored witness modulo \(p^{F-1}\) and
exclude the target modulo \(p^F\).

Take the least positive representatives modulo \(p^{c_i}\),
\(c_i=\max(J(i)+r-1,T-1)\). For each valuation below \(T\)
there are at most \(p\) terms, so their total is less than
\(p^F/(p-1)+Np^{T-1}\).
In the last layer, pair the final \(p-1\) terms by successive
distances \(2j,2j-1\) from \(N\).
After scaling by \(p^T\), the residues modulo \(p^{r-1}\)
in the pair are \(x,-(2j-1)x\). Their least positive
representatives sum to at most
\((2-1/(2j-1))p^{r-1}\). Indeed, for \(0<t<1\) with
\(dt\notin\mathbb Z\),
\(t+\{-dt\}\le2-1/d\).
With \(H=\sum_{j=1}^{(p-1)/2}(2j-1)^{-1}\), the complete
surrogate height is therefore strictly below
\[
        \bigl(p-H+p/(p-1)+1\bigr)p^{F-1}.
\]
Here \(H\ge 1+\tfrac12\log(257/3)>p/(p-1)+2\),
by integral comparison.

The genuine anchored witness modulo \(p^{T-1}\) uses a
term \(i\in[2,p-1]\). The same witness with surrogate
weights agrees at that precision. Add to its surrogate
weight the residue needed to cancel this witness modulo
\(p^{F-1}\), chosen in \([0,p^{F-1})\).
This adjustment is a multiple of \(p^{T-1}=p^{c_i}\)
for large \(r\). All the stated congruences persist.
In particular \(c_i+v_p(i+1)\ge c_{i+1}\) transfers
the recurrence to the surrogates. After the adjustment,
the height remains below \(p^F-1\) for large \(r\),
so no subset of the positive surrogate weights is
\(-1\bmod p^F\). This is an obstruction for those
truncated inputs even at the anchored target. It concerns
the surrogates and does not give a failed actual lift.
