# Dense primary fibres for Erdős #404

The [archived lift](#an-archived-lift-at-every-depth-twelve-boundary)
covers every prime-41 boundary divisible by \(41^{12}\).
The [final-shell split](#separating-the-final-conductor-shells)
reduces the remaining asymptotic problem to compatible
coarse coverage and high-digit completion.

At prime 257 a [single ordinary layer](#one-layer-tests-at-other-primes)
now gives uniform depth eight. The
[many-reservoir tests](#many-high-digit-reservoirs) use
the additional site capacity at 101 and 257.

The [permanent allocation](ERDOS_404_REUSABLE_RESERVOIRS.md#the-permanent-57-site-allocation-at-depth-twelve)
gives a complete primary fibre at \(N=41^{12}\). To use this
allocation at larger jumps, two independent primary supports
can share the work of filling a fibre.

## Density and complementary frequencies

**Proposition (Two dense primary fibres with permanent correction).**
Let \(p=41\), \(r\ge10\), and write \(D=J_p(W-1)\) in a window
of width \(3p\le W<p^r\) at a boundary \(p^r\mid N\). Assume the
anchors cover the first \(D+6\) digits and leave the permanent
57-site palette and two primary reservoirs \(A,B\) disjoint.
For each reservoir choose masks in one class modulo
\(K=p^{D+8}\). Subtract a representative and divide by \(K\)
to obtain supports \(S_A,S_B\) in
\(G_0=\mathbb Z/M\mathbb Z\), \(M=p^{r-8}\). The two lower
classes can be chosen independently. The entire window covers
modulo \(p^{D+r}\) if
\[
                         |S_A|+|S_B|>M.                              \tag{1}
\]
For any upper target \(x\), the sets \(S_A\) and \(x-S_B\)
intersect by cardinality. The sum of the two lower
representatives fixes a projected class modulo \(p^2\) above
the anchor cutoff. Their upper sums fill that fibre. The
terminal palette translates it to every projected class, and
the anchors supply any needed lower residue. Adding a fixed
anchor fill can change the upper translation, which is already
arbitrary after the palette is included.

For fair independent binary choices in family \(i\), let
\(C_i(k)\) be the actual scalar collision probability modulo
\(p^k\). Then (1) follows if
\[
 R_A^{-1}+R_B^{-1}>M,\qquad
 R_i=\frac{C_i(D+r)}{C_i(D+8)}.                                    \tag{2}
\]
Indeed, for lower class masses \(w_b\) and upper conditional
collision probabilities \(c_b\), the ratio is
\(\sum_b w_b^2c_b/\sum_b w_b^2\). Some class has \(c_b\le R_i\),
and Cauchy–Schwarz bounds its support below by \(1/c_b\).

Put \(Q=p^{D+r}\) and use the exact factorial weights \(F_j(N)\).
Define
\[
 \Phi_i(h)=\prod_{j\in i}\cos^2(\pi hF_j(N)/Q),\qquad
 E_i(t)=
 \frac{\sum_{h\equiv t\pmod M}\Phi_i(h)}
      {\sum_{h\equiv0\pmod M}\Phi_i(h)}.
\]
Finite Fourier inversion gives \(M R_i=1+\sum_{t\ne0}E_i(t)\).
As \(M R_i\ge1\), inequality (2) is equivalent to
\[
       \left(\sum_{t\ne0}E_A(t)\right)
       \left(\sum_{t\ne0}E_B(t)\right)<1.
\]
The [matched-frequency criterion](ERDOS_404_SCALAR_FOURIER_LIFT.md#complement-at-the-same-frequency)
at lower cutoff \(K\) needs only
\(\sum_{t\ne0}\sqrt{E_A(t)E_B(t)}<1\). This follows from
(2) by Cauchy–Schwarz and can succeed when (2) fails.
For each family, \(E_i(t)\) is the mean squared conditional
upper Fourier coefficient when lower classes are weighted
proportionally to \(w_b^2\). Choose the two classes
independently. By Cauchy–Schwarz their expected sum of
nonprincipal absolute products is at most the matched-frequency
test. When it is below one, some pair of classes has a
strictly positive convolution at every upper target, by
Fourier inversion on \(G_0\). The palette and anchors then
give the lift in the same way as for (1).
The multiscale transfer in that note applies with the original
valuation offsets and the final cut at \(D+8\).

## Random site partitions and signed supports

**Proposition (A signed-support test for a random disjoint split).**
Let \(I\) be the primary sites at an actual boundary, with
the anchors and palette already excluded. For \(T\subseteq I\),
let \(z_K(T)\) and \(z_Q(T)\) be the probabilities that the
sum of the weights on \(T\) with independent fair signs
vanishes modulo \(K\) and \(Q\), respectively. Give \(T\)
probability proportional to \(z_K(T)^2\) and put
\(x_T=z_Q(T)/z_K(T)\) on its support. A disjoint split
passing the two-family lifting test exists if either
\[
        \mathbb E_T x_T^2<4/M^2
        \qquad\text{or}\qquad
        \mathbb E_T x_T<1/(M-1),
        \quad M=Q/K .
\]
The first condition uses the asymmetric collision criterion,
and the second uses the matched-frequency criterion.

Assign each site independently to one of \(A,B\) with
probability one half. Write \(D_A,D_B\) for the differences
of two independent fair masks on each family. Conditional
on the split, let \(w=C_A(D+8)C_B(D+8)\), the probability
that both differences vanish modulo \(K\). Under the
probability measure on splits weighted proportionally to
\(w\), the exact means are
\[
       \mathbb E_w(R_A R_B)=\mathbb E_T x_T^2,\qquad
       \mathbb E_w\sum_t E_A(t)E_B(t)=M\,\mathbb E_T x_T .
\]
To see this, condition on the common set \(T\) of sites
whose elementary differences are nonzero. Its original
law is uniform over subsets of \(I\), since a difference
of two fair bits is nonzero with probability one half.
On \(T\), the signs in \(X=D_A+D_B\) and \(Y=D_A-D_B\)
are independent fair signs, jointly over the original
split and mask choices. Each sign of \(X\) is the
elementary difference and each sign of \(Y\) additionally
uses the independent assignment. Since \(p\) is odd,
the low conditions on \(D_A,D_B\) are equivalent to
the low conditions on \(X,Y\). The same holds for
the simultaneous full conditions. Thus the relevant
unconditional probabilities are the uniform-subset averages
of \(z_K^2,z_Q^2,z_Qz_K\), respectively.

At a fixed split, \(E_i(t)\) is the Fourier transform on
\(G_0\) of \(D_i/K\) conditional on its low condition.
Orthogonality gives
\(\sum_t E_A(t)E_B(t)=M\Pr(X\equiv0\bmod Q\mid
D_A\equiv D_B\equiv0\bmod K)\). Taking the weighted
mean proves the second identity. Taking the ratio of
the two joint-vanishing probabilities proves the first.
Under the first sufficient bound, some split satisfies
\(R_A R_B<4/M^2\), hence passes (2) by AM–GM. Under
the second, some split satisfies
\(\sum_{t\ne0}E_A(t)E_B(t)<1/(M-1)\), which gives
the matched-frequency test by Cauchy–Schwarz. This
removes the need to predict a particular split in
advance. The signed-support estimates for the actual
factorials remain open.

**Proposition (Averaged Fourier tests for paired splits).**
For either independent site assignment or independent
orientations of disjoint site pairs, define
\(H(t)=\mathbb E[S_A(t)S_B(t)]\), where \(S_A,S_B\) are
the unnormalized alias sums in the two-family test.
If \(\sum_{t\ne0}\sqrt{H(t)}<\sqrt{H(0)}\), there is a
successful split. Indeed, weighting splits proportionally
to \(S_A(0)S_B(0)\), Cauchy–Schwarz bounds the expected
normalized matched-frequency sum by
\(\sum_{t\ne0}\sqrt{H(t)/H(0)}\).

For \(h,q\equiv t\bmod M\), use the factor
\((\phi_j(h)+\phi_j(q))/2\) per independent site,
or the factor
\((\phi_i(h)\phi_j(q)+\phi_j(h)\phi_i(q))/2\)
per oriented pair. Multiplication and summation over
the aliases gives \(H(t)\). In both cases the diagonal
\(h=q\) contributes the Fourier product of the union
of sites. For independent assignments, an off-diagonal
site factor is
\[
 \frac{1+\cos(\pi(h+q)w_j/Q)\cos(\pi(h-q)w_j/Q)}2
 \le\frac{1+|\cos(\pi(h-q)w_j/Q)|}2.
\]
The difference frequency belongs to the lower dual group
because \(h-q\) is a multiple of \(M\).
In a pair, the expected factor is at most the smaller
of the two corresponding independent-site factors,
since all \(\phi_j\) lie in \([0,1]\). These bounds
control the contributions from phase differences.
To prove contraction at high upper conductors still
requires the phase sums or the factorial recurrence at
the full precision.

The conductor sums have an exact integer formulation.
Put \(X=D_A+D_B\), \(Y=D_A-D_B\) as above, now using
the selected distribution on splits. For \(s\ge0\), put
\[
 U_s=\frac{\Pr(X\equiv0\bmod Kp^s,\ Y\equiv0\bmod K)}
           {\Pr(X\equiv Y\equiv0\bmod K)} .
\]
Orthogonality on the subgroup of characters of order
dividing \(p^s\) gives the normalized shell mass
\[
    \sum_{\operatorname{ord}(t)=p^s}H(t)/H(0)
                   =p^s U_s-p^{s-1}U_{s-1}\qquad(s\ge1).
\]
The left side is nonnegative. One sufficient test is to
sum the square roots of these shell masses multiplied
by their character counts \(p^s-p^{s-1}\) and obtain less
than one. For a pair of sites the joint integer law of
\((X,Y)\) comes from averaging the two orientations
of its independent elementary mask differences, each
with relative masses \(1,2,1\) on \(-1,0,1\).
Products of these small laws give the axis probabilities
by exact modular convolution.

**Proposition (A balanced split certified by the averaged shell test).**
In the 533-term window at a boundary \(p^{12}\mid N\),
use the ordinary layer starting at \(N-5p\). Take all
35 non-anchor sites except offsets \(30,34,38\), giving
32 sites. In units of the first factorial of that layer,
take \(K=p\) and \(Q=p^3\). Pairing neighbors in index
order and averaging the orientations passes the
conductor-shell test. With the alternating fixed
orientation the shell test is inconclusive. The latter
statement concerns the shell bound and gives no
obstruction to that split's actual support.

The [exact replay](verify_erdos404_balanced_split.cpp)
uses integer joint difference counts at each cutoff.
The normalized square-root shell sums are bounded by
the following intervals.

| Pairing and orientation | Shell-sum interval |
|---|---:|
| Neighbors, averaged | [0.999458, 0.999460] |
| Neighbors, alternating fixed | [1.053126, 1.053128] |
| Neighbors, first fixed | [0.900087, 0.900089] |
| Separated unit residues, averaged | [1.042230, 1.042232] |
| Separated unit residues, alternating fixed | [0.883126, 0.883128] |

This compares the criterion on the same weights and
moduli. It uses a single ordinary layer and does not
give the shell bound for a growing factorial window.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_balanced_split.cpp -o .scratch/dense_balanced_split
.scratch/dense_balanced_split
~~~

## Aligned widths and capacity

**Proposition (Linear windows for two primary reservoirs).**
Retain the known widths through eleven, using the 328-term
cover at eleven. As finite bridge widths prescribe \(W_r=533\)
for \(12\le r\le21\), and \(W_{22}=574\). For \(r\ge23\), put
\[
 X=40(r-8),\quad a=\lfloor\log_p X\rfloor,\quad
 d=p^{\max(1,a-1)},\quad W_r=d\lfloor X/d\rfloor .
\]
Conditional on covers at the smaller sizes in these widths,
the shallow anchors and permanent palette fit for every
\(r\ge12\). The balanced split of the remaining sites has
strictly more than \((D+r)\log_2 p\) bits per family at every
\(r\ge12\). For \(r\ge20\) the cutoff \(D+8\) is at most \(r\).

For \(r\ge23\), \(W_r\le40(r-8)\) gives \(D\le r-8\).
In the bridge, the values \(D=12\) and \(D=13\) give the same
cutoff bound from \(r=20\). All bridge windows satisfy \(D\le r\),
so the exact affine boundary reduction remains available there.
The widths are monotone and smaller windows satisfy \(W_j\le50j\)
for \(j\ge2\). At an interior size-\(j\) boundary \(B\), if
\(j\le a-1\) the left cut and \(B\) align modulo \(p^j\), so
their positive difference is at least \(p^j\ge W_j\).
There is no interior size greater than \(a\). For \(j=a\ge2\),
both endpoints align modulo \(p^{a-1}\), which gives room for
\(W_a\). Indeed \(W_2=p\), and \(50a\le p^{a-1}\) for \(a\ge3\).
When \(a=1\) all internal boundaries are ordinary. This also
holds in the finite bridge, since its widths are below \(p^2\).

Reserve the smaller windows and the ordinary anchors by the
[shallow-anchor argument](ERDOS_404_REUSABLE_RESERVOIRS.md#a-linear-reusable-layout).
The interior intervals occupy at most
\(W\sum_{j\ge2}W_j/p^j<W/35\). In fact
\(W_j=p\) for \(2\le j\le6\), and the rest of the sum is bounded
using \(W_j\le50j\). There are no larger internal boundaries
in the last three layers. After reserving the 57 sites and
the final anchor layer, alternate the remaining sites in
index order between \(A\) and \(B\). Each family then has at least
\(\lfloor17W/41-46\rfloor\) sites. For \(a\ge2\)
the width satisfies \(W>(40/41)X\), so the lower bound on
the scalar bit surplus is
\[
 \left(\frac{17}{41}-\frac{134}{1000}\right)
               \frac{1600}{41}(r-8)-47-\frac{134}{25}r>0
 \qquad(r\ge51),
\]
using \(41^{25}<2^{134}\). At the finitely many earlier depths
the [capacity checker](verify_erdos404_dense_window.py) uses
the exact layer count and integer bit comparison. In the
same widths the joint constant–derivative capacity also
has a positive linear margin for sufficiently large \(r\):
replace \(134/1000\) by \(134/500\) in the display.
The exact failures of that joint bit comparison in the
finer schedule are \(12\)–\(116\) and \(136\)–\(141\).

For the proposed widths with only one nonzero leading digit,
\(W=b p^a\), the comparison \(W\ge20(r-8)\) gives scalar capacity
for \(r\ge364\) by the same calculation with \(1600/41\)
replaced by 20. The exact failures of the raw per-family
bit comparison for \(r\ge12\) are \(12\)–\(22\) and \(86\)–\(92\).
At depth twelve that width is only \(3p\) and leaves 13 primary
sites in total, so even an arbitrarily uneven split cannot
meet (1). The larger bridge width is needed for this
calibration. Capacity comparisons impose no mixing condition.

**Proposition (Slower linear widths leave parameter-independent prefixes).**
For \(c\in\{24,30,36\}\), use the same finer grid with
\(X=c(r-8)\). For sufficiently large \(r\), the width
satisfies
\[
        (40/41)c(r-8)<W\le c(r-8),\qquad D+8\le r.
\]
The interior-window argument is unchanged. At depth \(a\)
the room at the left cut is at least \(p^{a-1}\), which is
enough under the same smaller-width hypothesis. The bit
surplus proof uses \((40/41)c\) in place of \(1600/41\).
In particular it is positive for \(r\ge83,65,55\),
respectively, by the explicit rational comparison in the
[window checker](verify_erdos404_dense_window.py). Padding
the early widths by the existing bridge and a floor of
574 gives the following exact finite exceptions to the
raw scalar capacity comparison. These depths can use the
larger width rule if compatible covers are available.

| Slope \(c\) | Finite scalar capacity failures of the padded rule | Guaranteed parameter-independent fraction of \(r-8\) |
|---:|:---|---:|
| 24 | 25–57 and 59 | \(2/5\) |
| 30 | 25–32 | \(1/4\) |
| 36 | 25 | \(1/10\) |

For \(K=p^{D+8}\) and \(D+8\le r\), equality of constant
lower residues is already equality at every boundary
modulo \(K\). After subtracting a representative and dividing
by \(K\), the affine catalogue takes the form
\[
       A+p^g uB \pmod{p^{r-8}},\qquad g=r-D-8 .
\]
Indeed the quadratic and higher terms vanish at full
precision since \(D\le r\). Thus each of the first \(g\)
upper digits is independent of \(u\). The displayed fractions
follow from \(D\le W/40\). Each constant prefix of this
length can be certified separately and its support size
added at the same parameter. The estimates on width and
capacity do not give a lower bound for those support sizes.

## Separating the final conductor shells

**Proposition (Coarse coverage with disjoint high-digit completion).**
Let \(F=D+r\), \(Q=p^F\), \(h=\lceil\log_p(16W)\rceil\),
\(P=p^{F-h}\) and \(M=p^h\). Reserve the ordinary and final
anchors, smaller interior covers and the permanent palette.
Let \(A,B,C\) be disjoint sets of the remaining sites. Denote by
\(U_A\) the coarse support modulo \(P\) of \(A\) and the
reserved sites. For \(i=B,C\), choose a mask catalogue in one
class modulo \(P\), subtract one of its representatives and
divide by \(P\) to obtain the high support \(S_i\) modulo \(M\).
If \(U_A=\mathbb Z/P\mathbb Z\) and \(|S_B|+|S_C|>M\),
the window has full support modulo \(Q\).

Given a target, first subtract the two representatives.
Realize its lower residue with the \(A\) and reserved masks.
The remaining difference is a multiple of \(P\). The
intersection of \(S_B\) with any translate of \(-S_C\)
is nonempty by cardinality, so the two high masks remove
the remaining difference. The argument also allows a
single full high support in \(B\) and the empty mask in \(C\).
For fair binary masks in \(i\), let
\(R_i=C_i(F)/C_i(F-h)\). Exactly as for (2), a lower
class has inverse collision at least \(1/R_i\), and its
support has at least that size. Therefore
\[
                          R_B^{-1}+R_C^{-1}>p^h
\]
suffices for the high-digit condition. On linear windows
the symmetric target \(R_i<2/p^h\) is of order \(1/r\).
It is a relative estimate conditioned at precision \(P\).

The coarse requirement can be weakened when the high masks
have useful supports in several lower classes. For a fixed
\(0<\theta_i<1\), let \(G_i\) be the lower residues whose
high support exceeds \(\theta_i M\).
If \(\theta_B+\theta_C\ge1\) and
\[
                       U_A+G_B+G_C=\mathbb Z/P\mathbb Z,
\]
the same argument applies, choosing the two lower classes
to match each coarse target. This permits \(U_A\) to have
holes. In particular the elementary cardinality test
\(|U_A|+|G_B+G_C|>P\) suffices.

The same collisions give one quantitative bound on \(G_i\).
Let \(E_i=C_i(F-h)\) and let \(w_b\) be the lower class
probabilities. The total squared mass of classes outside
\(G_i\) satisfies
\[
       \sum_{b\notin G_i}w_b^2\le
          E_i\,\frac{M R_i-1}{\theta_i^{-1}-1}.
\]
Indeed a nonempty class with conditional collision \(c_b\)
has \(Mc_b\ge1\), and outside \(G_i\) it has \(Mc_b\ge1/\theta_i\).
Cauchy–Schwarz bounds the ordinary mass of the bad classes by
the square root of \(P\) times the squared mass bound. Applying
Cauchy–Schwarz to the good mass gives
\[
 |G_i|\ \ge\ \frac{1}{E_i}
    \left(1-\sqrt{P E_i\,\frac{M R_i-1}{\theta_i^{-1}-1}}\right)_+^2 .
\]
This bound needs control of the coarse energy as well as of the
relative high collision. The earlier uniform lifting statement
does not give a coarse cover on restricted \(A\) sites. The
support and energy estimates needed for that step remain open.

**Proposition (Scalar bit capacity for three reservoirs).**
In the finer aligned schedule above, the nominal bit budgets
can be computed using the protected interior windows, six
ordinary anchors per unprotected layer, the final 41 sites
and the permanent 57 sites. Put
\(\beta(k)=\lceil k\log_2 p\rceil\) for \(k\ge1\).
The following comparisons concern the number of available sites.

| Allocation and required binary choices | Exact failure depths for \(r\ge12\) |
|:---|:---|
| Three full budgets \(\beta(F)\) | 12–159 and 178–184 |
| Coarse budget \(\beta(F-h)\) and two full budgets \(\beta(F)\) | 12–127, 132–134 and 136–152 |
| One coarse and one full budget | None |
| Contiguous \(A,B,C\), coarse budget on \(A\), effective full budgets on \(B,C\) | 15–35 |

For the contiguous variant, if the first site in \(B\)
has valuation \(e_B\), all sums from \(B\) are in the ideal
\(p^{e_B}\). The effective full budget is
\(\beta(F-e_B)\) and the effective coarse cut is \(F-h-e_B\).
The same applies to \(C\). In the checked schedule each of these
coarse cuts is positive, since \(e_B,e_C\le D\) and \(r>h\).
The contiguous nominal capacity extends to depth twelve.
For example \(W=533\) leaves 363 sites. Taking the first 113
for \(A\) and the next 113 for \(B\) gives \(e_B=3\),
\(e_C=6\), and the last 137 sites exceed \(C\)'s 97-bit budget.

The scalar tail uses the same interior reservation count as the
two-family bound. A protected interval is a union of whole
41-site layers, so removing all protected intervals leaves
at least \((34/41)W-92\) primary sites after the anchor and
palette exclusions. For \(r\ge385\) one third, rounded down,
exceeds \((D+r)\log_2 p\). Indeed \(D\le W/40\),
\(W>(1600/41)(r-8)\) and \(\log_2 p<134/25\), so the
surplus has the lower bound
\[
 \left(\frac{34}{123}-\frac{134}{1000}\right)
      \frac{1600}{41}(r-8)-\frac{92}{3}-1-\frac{134}{25}r>0 .
\]
The coefficient of \(r\) is \(24958/126075>0\). For all
smaller depths in the table, only size-two interior windows
need removal. With \(T\) the available site count, the first
three comparisons are \(T\ge3\beta(F)\),
\(T\ge\beta(F-h)+2\beta(F)\), and \(T\ge\beta(F-h)+\beta(F)\).
Allowing the three equal allocations to differ by one site
does not change the first failure set. For contiguous cuts the
[exact replay](verify_erdos404_dense_window.py) counts the sites
at each valuation and tests the permissible first sites of
\(B\) and \(C\). Padding the widths at depths 15 through
44 by \(\min(r+1,36)p\) removes all nominal failures in
the contiguous allocation. These padded windows obey
\(D\le r\) and \(W_r\le50r\), lie below \(p^2\), and
preserve monotonicity. The bound \(W_j\le50j\) in the
later reservation proof still applies. These comparisons
give no support lower bound.

**Proposition (Coarse sections force a first high-digit change).**
Suppose a reservoir realizes every class modulo \(P\), and
choose one actual mask value \(f(x)\) for each lower class
\(x\). Let \(w\) be a disjoint additional factorial weight
with \(p\)-valuation \(e<v_p(P)\). For each \(x\) the
values \(f(x)+w\) and \(f(x+w)\) share a lower class.
Summing the high increments
\((f(x)+w-f(x+w))/P\) over an orbit of translation by \(w\)
gives \(w/p^e\). Hence some increment is a unit modulo \(p\).
In particular there is a switch that changes the first digit
above \(P\). This uses the coarse cover itself as part of
the switch.

If two disjoint reservoirs each cover all lower classes,
choose sections \(f,g\) and consider \(f(x)+g(c-x)\) as \(x\)
varies. At most one coarse target \(c\) can have a singleton
first high digit in this sumset. Indeed two such classes
\(c,c'\) would imply \(g(y+c'-c)-g(y)\) is a constant lift
of \(c'-c\) modulo \(pP\). Iterating by the order of
\(c'-c\) modulo \(P\) would make this lift zero modulo
\(pP\), which is impossible by its valuation. An additional
disjoint weight changing the coarse class removes even that
exception. These deductions obtain branching in the next
digit from coarse covers but give no density estimate in
the final \(h\) digits.

A coarse section also gives an exact Fourier normalization.
Give its \(P\) chosen witnesses the uniform law \(\mu_f\).
For each alias class \(t\bmod M\), Parseval on the coarse
group gives
\(\sum_{\xi\equiv t\bmod M}|\widehat\mu_f(\xi)|^2=1\).
Indeed at \(\xi=t+Mm\) these coefficients are the coarse
Fourier transform of \(x\mapsto e^{2\pi i t f(x)/Q}\),
which has modulus one at every \(x\). Adding a disjoint
law \(\nu\) leaves the coarse law uniform and gives
relative collision
\[
       \frac1M\sum_{\xi\bmod Q}
                     |\widehat\mu_f(\xi)|^2|\widehat\nu(\xi)|^2 .
\]
This reduces the relative collision estimate for the
combined reservoir to a weighted contraction of one
normalized spectrum in each of the \(M\) alias classes.

**Proposition (Late sites are fixed on each coarse boundary progression).**
Assume \(W\) is a multiple of \(p\), \(D\ge h\), and \(F\ge2h\).
At a base \(N_0=p^r u_0\), write \(u=u_0+p^{D-h}t\).
Then \(N=N_0+Pt\) and
\[
   F_j(N)\equiv F_j(N_0)+PtF_j'(N_0)\pmod Q .
\]
The terms of degree at least two vanish because \(P^2\)
is divisible by \(Q\). Among the first \(j\) factors
exactly \(\lfloor j/p\rfloor\) are multiples of \(p\).
Every derivative term omits just one factor. Consequently
\[
           v_p(F'_j(N_0))\ge \max(0,\lfloor j/p\rfloor-1).
\]
For \(j\ge p(h+1)\) the derivative term is zero modulo
\(Q\). Assigning the first \(p(h+1)\) sites to the coarse
construction or leaving them unused makes the high
reservoirs stationary throughout each progression. All
sites are fixed modulo \(P\) on the same progression, so
the coarse test is also stationary there. On a linear width
schedule this costs \(O(\log r)\) sites. The number of
different progression bases can still be exponential.

For reservoirs retaining early sites, a fixed coarse fibre
at the base has exact high values \(a+t b\bmod p^h\),
with \(b\) obtained from the full derivative modulo \(p^h\).
For a signed difference in the coarse kernel, put
\(e=\min(v_p(b),h)\). If \(e<h\), it contributes a collision
at exactly one class of \(t\bmod p^{h-e}\) when \(p^e\mid a\),
and none otherwise. If \(e=h\), the collision occurs for
all \(t\) exactly when \(p^h\mid a\). Thus the remaining
parameter average within a progression can use the
actual coarse-kernel differences and the \(p^h\) possible
values of \(t\). This requires finding those differences
at the base. The [exact replay](verify_erdos404_last_conductors.py)
checks the product and derivative relation sitewise through
depth 640. At the tested depths the last potentially
changing offset \(p(h+1)-1\) does change at the tested
parameter shift.

**Proposition (High-digit switches require dispersed and growing support).**
Suppose \(W<p^r\) is a multiple of \(p\) and \(r>h\).
Consider a nonempty signed difference on primary sites
that vanishes modulo \(P\), with changed offsets
\(j_1<\cdots<j_k\). Write \(e_j=v_p(F_j(N))\) and
\(d_i=j_i-j_1\). After factoring out \(F_{j_1}(N)\),
the signed sum is an integer polynomial \(S(N)\) and is
zero modulo \(p^{F-h-e_{j_1}}\). Evaluation at zero
preserves its residue modulo
\(p^{\min(r,F-h-e_{j_1})}\), whose exponent is at least \(r-h\).
The integer \(S(0)\) is nonzero and has magnitude less
than \(2W^{d_k}\). Before the final 41 sites the consecutive
product magnitudes grow by factors at least \(p+1\), so
the largest term dominates all preceding terms. It follows
that
\[
           d_k>\frac{(r-h)\log p-\log 2}{\log W}.                  \tag{4}
\]

For the support bound, use the prefix argument from
[sparse factorial switch localization](ERDOS_404_FACTORIAL_SUMS.md#localization-of-sparse-switches).
If \(D\le r\), apply the same domination to every proper
signed prefix of the changed terms. The prefix through
\(j_i\), still in units of \(F_{j_1}(N)\), is zero modulo
\(p^{e_{j_{i+1}}-e_{j_1}}\), because the remaining signed
terms and the entire difference are zero at that precision.
The exponent is at most \(r\), so the nonzero specialized
prefix is divisible by the same power. Since
\(e_{j_{i+1}}-e_{j_1}\ge\lfloor d_{i+1}/p\rfloor\), we have
\[
         d_{i+1}<p(1+\log_p 2+d_i\log_p W),\qquad
         d_k+1\le [p(\log_p W+2)]^{k-1}.
\]
Together with (4), this gives
\(k\ge(1-o(1))\log r/\log\log r\) on a linear schedule.
Even widely spaced switches therefore need an unbounded
number of changed sites.

If one reserves the entire previous terminal window
\(W_{r-h}\) for the coarse part, all high sites lie in
the fresh earlier interval of width \(W_r-W_{r-h}\).
For a monotone linear schedule this width can exceed
the lower bound in (4) at only \(O((\log R)^2)\) depths
in \([R,2R]\). To see this, bound each \(h\) by a common
\(H=O(\log R)\), and sum \(W_r-W_{r-H}\) over the interval.
The sum telescopes to \(O(RH)\), whereas each eligible
depth needs \(\Omega(R/\log R)\) new sites. The finer
aligned schedule has only \(O(p^2)\) width changes on
such an interval: the grid spacing is at least a constant
multiple of \(R/p^2\) and the grid scale changes at most
once for large \(R\). Each width change can affect at most
\(H\) depths. Thus only \(O(\log R)\) depths can use the
fresh interval for a switch in that schedule.

## Many high-digit reservoirs

**Proposition (Sharp density and quotient tests for many reservoirs).**
Let \(S_1,\ldots,S_m\) be nonempty subsets of the cyclic
group of order \(M=p^h\), with \(m\ge2\). Their sumset
is full if
\[
                    \sum_i |S_i|>M\bigl(1+(m-2)/p\bigr).
\]
Indeed, if the sumset is proper and \(H\) is its stabilizer,
it misses at least one full \(H\)-coset. In the quotient
by \(H\) the sumset is aperiodic, as are its partial sums.
Iterating [Kneser's addition theorem](https://arxiv.org/pdf/1303.3539)
in that quotient gives
\[
      \sum_i |S_i|\le \sum_i |S_i+H|
          \le |S_1+\cdots+S_m|+(m-1)|H|
          \le M+(m-2)|H|.
\]
Every proper \(H\) has order at most \(M/p\). The bound is
sharp from cardinalities alone: lift consecutive intervals
in \(\mathbb Z/p\mathbb Z\) with lengths summing to
\(p+m-2\). Their sum misses one quotient class.

A more precise test is
\[
             \sum_i\bigl(|\pi_j(S_i)|-1\bigr)\ge p^j-1
                         \qquad(1\le j\le h),
\]
where \(\pi_j\) is reduction modulo \(p^j\).
In a proper sumset the quotient by its actual stabilizer
contradicts the inequality for that \(j\). Likewise, if
the sumset is already known to fill modulo \(p^s\), with
\(s<h\), it suffices to exceed \(M(1+(m-2)/p^{s+1})\)
in the full cardinality sum. Properness would force
\(|H|\le M/p^{s+1}\).

For disjoint factorial reservoirs above the coarse cutoff
\(P=p^{F-h}\), select one common lower class in each
reservoir using conditional collisions as before.
It suffices that \(\sum_i 1/R_i>M(1+(m-2)/p)\).
The symmetric threshold for \(M R_i\) is therefore
3.922330 for four reservoirs at 101 and 9.698113
for ten at 257. The same choice of lower classes
can also use the quotients, since for each selected class
\(|\pi_j(S_i)|\ge\lceil p^{j-h}/R_i\rceil\).

**Proposition (Many-reservoir Fourier completion by conductor).**
For reservoir \(i\) let \(\nu_{i,b}\) be the conditional
high law at coarse label \(b\). Let \(E_i(t)\) average
\(|\widehat\nu_{i,b}(t)|^2\) over coarse labels with
weights proportional to their squared probabilities.
There is a tuple of lower classes whose high convolution
has full support if
\[
                       \sum_{t\ne0}\prod_i \sqrt{E_i(t)}<1 .
\]
Choose the labels independently under the indicated weights.
Cauchy–Schwarz bounds the expected absolute Fourier product
at \(t\) by \(\prod_i\sqrt{E_i(t)}\). Some tuple then has
total nonprincipal absolute Fourier mass below one. Fourier
inversion gives a positive probability at every high residue.
For \(M\) growing, bounds \(E_i(t)\ll M^{-\alpha_i}\)
uniformly over \(t\ne0\) suffice if \(\sum_i\alpha_i>2\).
In particular the symmetric exponent needs only to exceed
\(2/m\).

There is also a test using only the collision mass on
each conductor. Put
\[
 B_{i,k}=\frac{p^k C_i(n+k)-p^{k-1} C_i(n+k-1)}{C_i(n)}
                  =\sum_{\operatorname{ord}(t)=p^k}E_i(t),
 \qquad n=F-h.
\]
Orthogonality gives the equality. Hölder on the shell
bounds its sum of absolute products by
\(\prod_i \sqrt{B_{i,k}}\), using \(m\ge2\).
Hence \(\sum_{k=1}^h\prod_i\sqrt{B_{i,k}}<1\)
suffices. For example, a uniform shell bound
\(B_{i,k}=O(h^{-2/m-\epsilon})\) passes for large \(h\).

For joint coarse and high completion one may take as
good the coarse labels for which
\(Z_{i,b}=\sum_{t\ne0}|\widehat\nu_{i,b}(t)|^m<\delta_i\).
If \(\prod_i\delta_i\le1\), every tuple of good labels
has a positive high convolution by Hölder. The bad
squared mass is at most \(\delta_i^{-1}\sum_b w_b^2Z_{i,b}\),
where \(w_b\) is the original coarse probability. For
even \(m=2s\), Parseval expresses \(Z_{i,b}+1\) as
\(M\) times the collision of the \(s\)-fold convolution
of the conditional law with itself. This is a statistic
of independent samples within the class. The lifting
still uses one mask per physical reservoir. Bounds on
the actual growing-depth shell masses or conditional
higher moments remain open.

**Proposition (Collision control of the projected good classes).**
Write \(n=F-h\). For one reservoir let \(C(j)\) be its collision
probability modulo \(p^j\). A coarse label \(b\bmod p^n\)
is good if its conditional high support projects to more
than \(\theta_\ell p^\ell\) residues at each level
\(\ell\in J\subseteq\{1,\ldots,h\}\), where
\(0<\theta_\ell<1\). The squared probability mass of the
bad labels is at most
\[
    \Delta=\sum_{\ell\in J}
       \frac{p^\ell C(n+\ell)-C(n)}{\theta_\ell^{-1}-1}.
\]
At each \(\ell\) a failing nonempty class has normalized
conditional collision at least \(1/\theta_\ell\) by
Cauchy–Schwarz. Every class has normalized collision at
least one. Summing the excess with the squared coarse
masses bounds the failing mass. Taking the union over
\(\ell\) preserves the same good classes at all levels.

Let \(G\) be the good set and \(q=p^j\) for \(j\le n\).
The squared probability mass on the missing projection
\((\mathbb Z/q\mathbb Z)\setminus\pi_j G\) is at most
\(p^{n-j}\Delta\), by Cauchy–Schwarz over the finer labels
above each missing label. Define
\[
       a=(q C(j))^{-1/2},\qquad
       b=\min\bigl(1,p^{n-j}\Delta/C(j)\bigr).
\]
Then
\[
       \frac{|\pi_jG|}{q}\ \ge\
                 \bigl(a\sqrt{1-b}-\sqrt{(1-a^2)b}\bigr)_+^2 .
\]
In fact, if \(k\) labels are good in the projection and
\(t\) is the missing squared mass, Cauchy–Schwarz on the
two parts gives \(1\le\sqrt{k(C(j)-t)}+\sqrt{(q-k)t}\).
Divide by \(\sqrt{q C(j)}\), put
\(\sqrt{k/q}=\sin\alpha\) and
\(\sqrt{t/C(j)}=\sin\beta\) with angles in \([0,\pi/2]\).
The right side is \(\sin(\alpha+\beta)\), so
\(\alpha\ge(\arcsin a-\arcsin\sqrt b)_+\).
For a uniform projection law the bound simplifies to
\((1-p^n\Delta)_+\).

For \(m\) high reservoirs, choose the high thresholds so
that every combination of good labels passes the high
quotient test or the sharp full density test. It then
suffices that \(U+G_1+\cdots+G_m\) fill the coarse group,
where \(U\) is the support of the remaining reservoir and
reserved sites. The coarse quotient test applies with
\(U\) as one more summand and the projection bounds above
for the other summands. After choosing the coarse labels
and their witnesses, the appropriate high supports
complete the remaining difference. The coarse reservoir
can have holes or consist only of the empty mask.
At a fixed prime, if the same disjoint construction is
available at every sufficiently large carry boundary
and compatible smaller depths have their own covers, the
[local induction](ERDOS_404_FACTORIAL_SUMS.md#a-local-covering-criterion-at-every-carry-boundary)
and compactness give \(f(1,p)=\infty\).

**Proposition (Good labels within an anchor class).**
If disjoint anchors cover modulo \(p^a\), \(a\le n\),
one may choose one class modulo \(p^a\) separately in
each high reservoir and center its good labels there.
Those centered sets only need to fill the quotient of
order \(q=p^{n-a}\). The anchors absorb the fixed low
classes before the good-label choices. An additional
coarse set with a fixed class modulo \(p^a\) can be
included in the quotient sum.

Some class modulo \(p^a\) has good density at least
\[
   1-\left(\sqrt{q C(n)/C(a)-1}
                 +\sqrt{q\Delta/C(a)}\right)^2.
\]
For a class \(z\) of mass \(v_z\), write \(E_z\) and \(B_z\)
for the collision and bad squared mass of its conditional
coarse law. On its missing good labels \(H_z\), the
triangle inequality against the uniform vector gives
\(\sqrt{|H_z|/q}\le\sqrt{q E_z-1}+\sqrt{q B_z}\).
Average the square with weights \(v_z^2/C(a)\).
The expectations of \(E_z\) and \(B_z\) are
\(C(n)/C(a)\) and at most \(\Delta/C(a)\). Apply
Cauchy–Schwarz to the cross term. The resulting density
in one class also bounds all its projected densities.
This estimate uses coarse collision relative to the anchor
cut, so it accommodates reservoirs supported on different
valuation ideals. The outstanding uniform step is to bound
these collision excesses on an actual common disjoint
allocation at growing precision.

**Proposition (Nominal reservation allowances for many reservoirs).**
Take an aligned width above \((p-1)^2(r-O(1))/p\)
and at most \((p-1)r\), so \(D\le r\). Reserving \(k\)
ordinary sites per layer and an additional fraction
\(\phi\) of the width leaves the \(m+1\) full scalar
budgets with positive linear surplus when
\[
        \phi<1-\frac{k}{p}-
                     \frac{2(m+1)p\log_2 p}{(p-1)^2}.
\]
This follows by comparing \((1-k/p-\phi)W/(m+1)\)
with \((D+r)\log_2 p\). The start or end reservations
of bounded size do not affect the leading coefficient.

| Prime | Ordinary anchors | High reservoirs | Additional reservation allowance |
|---:|---:|---:|---:|
| 41 | 6 | 2 | 2.99% |
| 101 | 7 | 4 | 25.82% |
| 101 | 7 | 5 | 12.37% |
| 257 | 9 | 10 | 27.43% |
| 257 | 9 | 12 | 14.87% |

These are nominal budgets for one coarse reservoir and
the stated number of high reservoirs. The sustained
coverage estimate must use the actual weights.

Contiguous allocations can also account for their site
valuations. Suppose the finer alignment and reservation
envelope give at least \(\rho L-O(\log^2 r)\) available
sites in every interval of length \(L\), where
\(\rho=(1-k/p)(1-\sum_{j\ge2}W_j/p^j)\).
Protected windows meeting an interval contribute at most
\(O(\log^2 r)\) beyond this fraction when \(W_j\le pj\)
and \(j=O(\log r)\). The valuation at offset \(x\) is
\(x/(p-1)+O(\log r)\) by Legendre's formula. Successively
allocating the effective \(F-e\) digits per reservoir,
including the coarse one as a full budget, requires total
length at most
\[
        (p-1)F\bigl(1-(1-\eta)^{m+1}\bigr)+O_m(\log^2r),
        \qquad \eta=\frac{\log_2 p}{\rho(p-1)} .
\]
This follows by taking the next length to be
\(\log_2 p\,(F-x/(p-1))/\rho+O(\log^2r)\) at offset
\(x\) and solving the resulting affine recurrence.
With the worst-case aligned width above, the budgets fit
if \((1-\eta)^{m+1}>1/(2-1/p)\). Conditional on widths
\(W_j=p\) for \(2\le j\le5\) and \(W_j\le pj\) thereafter,
this allows eight high reservoirs at 101 and nineteen at
257, each alongside a coarse reservoir. The estimate
accounts for the valuation ideals in the nominal budget.

## One-layer tests at other primes

**Proposition (Exact coarse and high split tests at primes 41, 101 and 257).**
In a \(p\)-term window at a boundary divisible by \(p^3\)
the normalized weights are \(\prod_{i=1}^{j}(i-p)\bmod
p^3\), \(0\le j<p\). The previous depth-three comparison
used \(j!\), which has the same reduction modulo \(p\)
and gives different collision counts modulo \(p^3\).
In this test \(P=p\) and \(M=p^2\). Use ordinary anchors
to cover modulo \(p\). The [exact split replay](verify_erdos404_candidate_prime_splits.cpp)
then uses the first \(2m\) non-anchor sites for \(B,C\).
It takes \(m=17\) at 41 and \(m=29\) at each larger prime.
Alternating the sites and splitting them into two ranges
both pass the high-support and symmetric collision tests.
The exact collision numerators and denominators are
computed by cyclic convolution of binary choices modulo
\(p^3\) and aggregation modulo \(p\).

| Prime | Anchor offsets | High group size | Largest supports, alternating | \(p^2R_B,p^2R_C\), alternating |
|---:|:---|---:|:---|:---|
| 41 | 0, 2, 3, 4, 5, 10 | 1,681 | 1,430, 1,465 | 1.557944, 1.481787 |
| 101 | 6, 7, 27, 33, 55, 59, 63 | 10,201 | 10,201, 10,201 | 1.002074, 1.002158 |
| 257 | 4, 9, 43, 115, 143, 165, 199, 211, 234 | 66,049 | 66,049, 66,049 | 1.029119, 1.025502 |

At 101 and 257 all lower classes in both tested splits
have complete high supports. At 41 the zero-class
supports in the alternating split have sizes 1,400 and
1,451, and each reservoir has 41 distinct normalized
high supports. The seven and nine anchors at the larger
primes meet the lower bound \(\lceil\log_2 p\rceil\).

For comparison, take a linearly aligned width with
\(W>(p-1)^2(r-O(1))/p\) and \(D\le r\). With \(k\)
anchors per layer and an additional reserved fraction
\(\phi\) of the sites, the full scalar budgets for three
roughly equal reservoirs have positive linear margin
whenever
\[
            \phi < 1-\frac{k}{p}-
                       \frac{6p\log_2 p}{(p-1)^2}.
\]
The right sides are approximately \(0.527\) at 101
and \(0.777\) at 257. This comparison uses only widths
and binary capacity. The one-layer tests do not address
the restricted coarse cover in a growing window.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_candidate_prime_splits.cpp \
  -o .scratch/verify_erdos404_candidate_prime_splits
.scratch/verify_erdos404_candidate_prime_splits
~~~

**Proposition (Many-reservoir tests through two valuation layers).**
At depth three, use four reservoirs of 19 sites at 101
and ten of 21 at 257, drawn from the ordinary non-anchor
sites. In both the alternating and contiguous assignments,
the exact convolution passes the symmetric collision test
and the good-class formulation with \(U=\{0\}\).
At 101 each of the four reservoirs has all 101 coarse
labels good. At 257 the alternating split has nine full
good-label sets and one with 173 labels. All ten contiguous
families have full good-label sets. The largest observed
normalized collision is 3.191039 at 101 and 9.624340 at
257 across these splits. The minimum sizes required by
the high sumset are verified on the same good classes as the
coarse sumset. The test uses only the chosen high reservoirs.

At depths four and five take \(W=2p\), \(D=1\),
\(P=p^{r-1}\) and \(Q=p^{r+1}\). The
[two-layer replay](verify_erdos404_candidate_prime_two_layers.cpp)
first checks a disjoint prefix which covers modulo \(P\).
It then interleaves the remaining sites into four high
reservoirs at 101 and ten at 257.
Meet-in-the-middle joins enumerate the zero class modulo
\(P\). The exact weight polynomials at \(N=p^r u\) are
affine modulo \(p^{r+1}\). Thus the high support is evaluated
through all \(p\) boundary classes. The minimum of the
sum of \(|S_i|-1\) at full high precision and the sum of
support increments on projection modulo \(p\) are:

| Prime | Depth | Coarse prefix sites | Sites per high reservoir | Modulo \(p\) | Modulo \(p^2\), minimum over \(u\) | Largest \(p^2c_0\) |
|---:|---:|---:|---:|---:|---:|---:|
| 101 | 4 | 24 | 32 | 400 | 13,845 | 3.676185 |
| 101 | 5 | 32 | 39 | 400 | 16,641 | 3.012767 |
| 257 | 4 | 29 | 37 | 2,560 | 75,680 | 9.476728 |
| 257 | 5 | 37 | 45 | 2,560 | 75,681 | 9.432128 |

All meet the quotient criterion, and each prefix together
with its high reservoirs gives full coverage modulo \(Q\)
at these two-layer boundaries. Here \(c_0\) is the
collision probability conditional on the zero lower label,
computed using the original mask multiplicities of that label.
It differs from the weighted all-label ratio \(R_i\).
These two-layer tests exercise the final conductors at more
than one valuation layer. They concern fixed precisions.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_candidate_prime_two_layers.cpp \
  -o .scratch/verify_erdos404_candidate_prime_two_layers
.scratch/verify_erdos404_candidate_prime_two_layers
~~~

**Proposition (Uniform six-digit one-layer lifts at 101 and 257).**
For \(p=101,257\) the last \(p\) factorials before each
positive boundary divisible by \(p^6\) cover modulo \(p^6\)
in units of \((N-p)!\). The
[large-prime checker](verify_erdos404_large_prime_blocks.cpp)
works with the actual coefficients \(j!\) modulo the
tested power, which transfer to the boundary by evaluation
at \(N=0\). Reducing this cover gives the tests at jumps
of sizes one through five as well. At the first jump
\(N=p\), the checker independently verifies the residues
using offsets 2 through 11, so the global prefix induction
does not use \(0!\) or \(1!\) in the optional sums.

The ordinary prefix of 31 sites for 101 and 37 for 257
covers modulo \(p^4\) by exact cyclic subset sums.
At depth five, two disjoint lists on sites outside those
prefixes are matched at the same lower cutoff \(p^4\).
The 19-site lists at 101 give 2,663 matches and the
22-site lists at 257 give 3,995 matches. Their high
supports are the entire next digit at the respective primes.

At 101 the depth-six proof uses the \(p^4\) prefix and
four separate 15-site lists on offsets 31 through 90.
Joining pairs modulo \(p^2\) gives 105,247 and 105,172
entries. Joining at the \(p^4\) cutoff gives 1,086,220
matches, covering all \(p^2\) high residues. At 257 retain
the depth-five cover on offsets 0 through 80 and use four
new 17-site lists on offsets 81 through 148. Joins modulo
\(p^2\) give 259,757 and 260,052 entries. Their final
join modulo \(p^5\) gives 3,961 matches covering the next
digit. These covers yield
\[
        f(1,101)\ge1{,}072{,}135{,}352{,}106,\qquad
        f(1,257)\ge289{,}262{,}341{,}920{,}006,
\]
by the same prefix induction and the partial six-digit
cover at the first seventh-order jump. The point of
these tests is that wider ordinary layers accommodate
several disjoint lists at useful precisions. They do
not require a permanent palette for these two primes.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_large_prime_blocks.cpp \
  -o .scratch/verify_erdos404_large_prime_blocks
.scratch/verify_erdos404_large_prime_blocks
~~~

**Theorem (Uniform eight-digit one-layer lifts at 257).**
At \(p=257\) the \(p\)-term window covers all residues
modulo \(p^8\) at every positive boundary divisible by
\(p^8\). The six-digit cover uses offsets 0 through 148.
An independent high menu on offsets 149 through 236 has
one mask for every residue \(p^6z\bmod p^8\).
The corresponding seven-digit calibration uses offsets
149 through 224 and gives every \(p^6z\bmod p^7\).
These two menus are alternatives on the same six-digit base.

The [generator](generate_erdos404_prime257_high_catalogue.cpp)
uses four disjoint site lists. It joins them in pairs
modulo \(p^2\), then matches the parent quotients modulo
\(p^4\) to reach the common six-digit cutoff. At depth
seven, leaves of 19 sites give parent sizes 4,162,744
and 4,162,195. The first 1,853 root matches supply all
257 digits. At depth eight, leaves of 22 sites and parent
caps of 72,000,000 give all 66,049 high shifts after
724,099 root matches. Twenty sites of the original
257-term window remain unused by the complete construction.

The [independent arithmetic replay](verify_erdos404_prime257_high_catalogue.py)
reads the retained [seven-digit](erdos404_prime257_depth7_masks.txt.xz)
and [eight-digit](erdos404_prime257_depth8_masks.txt.xz) masks.
It evaluates the exact signed factorial quotients at zero
and verifies the required residue of every mask in order.
The evaluation transfers because \(p^r\mid N\) at precision
\(p^r\) in this window. The six-digit checker supplies
the other part. From the repository root, using GCC 13.3.0:

~~~sh
python3 research/factorial/verify_erdos404_prime257_high_catalogue.py
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime257_high_catalogue.cpp \
  -o .scratch/generate_erdos404_prime257_high_catalogue
.scratch/generate_erdos404_prime257_high_catalogue 7 19 5000000 > .scratch/p257-depth7.txt
.scratch/generate_erdos404_prime257_high_catalogue 8 22 72000000 > .scratch/p257-depth8.txt
~~~

The uniform covers through eight and the partial eight-digit
cover at the first size-nine boundary give
\[
                   f(1,257)\ge19{,}105{,}488{,}421{,}474{,}542{,}600.
\]
The terminal layer stays disjoint from any earlier prefix at
a carry restart. The finite induction through the first
size-nine boundary uses the initial ordinary cover with
offsets 0 and 1 excluded, verified in the six-digit checker.

## What the local recurrence must control

**Proposition (A split-independent obstruction for truncated factorial units).**
At an actual boundary, replace each positive primary weight
of valuation \(v\) by its least positive representative modulo
\(p^{v+r-1}\). This preserves the first \(r-1\) unit digits and
the adjacent factorial recurrence modulo the truncation
modulus at the next site. In fact multiplication by
\(N-W+j+1\) increases valuation by \(v_{j+1}-v_j\), so the old
weight error is negligible at the new truncation scale.

Each unreserved valuation layer contains at most 35 primary
sites. Thus the sum of all the surrogate primary weights is
less than \((35/40)p^{D+r}\). In a fixed class modulo \(K\),
positive sums of a family of height \(H_i\) yield at most
\(1+H_i/K\) distinct high residues. For every disjoint split
and choice of classes this gives
\[
               |S_A|+|S_B|<2+(35/40)M<M \qquad(r\ge9).
\]
The combined surrogate also misses some residue in every
single \(K\)-class, since \(1+(35/40)M<M\). Therefore even the
direct support conclusion cannot follow solely from these
truncated unit congruences. This argument concerns the
surrogate; the exact factorial weights have much larger
integer height.

The scalar terminal injectivity argument in the
[Fourier note](ERDOS_404_SCALAR_FOURIER_LIFT.md#convolution-through-nested-lattices)
provides a uniform subexponential upper bound on the ratio
with \(s=8\). The deletion of a further 57 terminal sites costs
only a constant in the short-terminal count. That proof uses
a terminal interval of order \(r/\log r\), because the
specialized products must have integer height less than the
precision. Inequality (2) still needs exponential decay in
\(r\). Theorem 1.1 in the
[factorial-unit distribution paper](https://hexagonmath.org/pdf/2611.00310v1)
fixes the unit modulus and does not give a growing-conductor
bound for these additive products.

**Proposition (Truncated recurrences do not control the final conductor shells).**
Put \(F=D+r\), \(h=\lceil\log_p(16W)\rceil\), and \(J=F-h\),
and assume \(1<W<p^r\) and \(J\ge D+8\). Write \(e_j=v_p(w_j)\)
for the valuation of the normalized factorial at site \(j\).
Replace \(w_j\) by its least signed representative
\(\widetilde w_j\) modulo \(p^{c_j}\), where
\[
                         c_j=\max(J,e_j+r-1).
\]
This preserves all weights modulo \(p^J\) and their first
\(r-1\) unit digits. If \(m_j=N-W+j+1\), the difference
\(\widetilde w_{j+1}-m_j\widetilde w_j\) vanishes modulo
\(p^{c_{j+1}}\). Indeed \(v_p(m_j)=e_{j+1}-e_j\), so
\(c_j+v_p(m_j)\ge c_{j+1}\) and the true recurrence
transfers at that precision.

Use the same binary choices and random partition on both
sets of weights. The corresponding \(X=D_A+D_B\) and
\(Y=D_A-D_B\) agree modulo \(p^J\). Conditioning on \(X,Y\)
both zero modulo \(K\) consequently gives the same
normalization and the same phase of \(X/K\) at every
character of order dividing \(p^{J-(D+8)}\). Thus every
normalized coefficient \(H(t)/H(0)\) up to this conductor
is preserved for every split law.

There are at most \(p\) sites of any valuation and at most
35 primary sites, after the anchors. Summing
\(|\widetilde w_j|<p^{c_j}/2\) gives the height bounds
\[
  \sum_{\text{all }j}|\widetilde w_j|
             <\left(\frac1{32}+\frac{p}{2(p-1)}\right)Q
             =\frac{87}{160}Q,\qquad
  \sum_{\text{primary }j}|\widetilde w_j|<\frac{15}{32}Q.
\]
Here \(Wp^J\le Q/16\) and
\(\sum_{e=0}^Dp^{e+r-1}<Q/(p-1)\).
All subset sums of the signed weights lie in an interval
whose length is at most their total absolute height, so
even with all sites their support misses some class modulo \(Q\).
For the primary alone let \(U\) denote its height and set
\(B_0=1+\lfloor U/K\rfloor\). For any split and pair of
lower classes the conditional sum is supported on at most
\(B_0\) residues of the upper group. Because \(M\ge p\),
\(B_0/M<15/32+1/M<1/2\). Parseval bounds the sum of the
squared Fourier coefficients of each such convolution
below by \(M/B_0>2\). Averaging over the squared class
weights and the permitted splits gives
\(\sum_t H(t)/H(0)>2\). The sufficient averaged spectral
test also fails for these representatives.

When \(D\le r\) and \(J\ge r\), the same example can
preserve the affine dependence simultaneously at all
boundaries. Write the actual weights as
\(a_j+p^r u b_j\bmod Q\). At one chosen \(u_0\) take the
signed representatives just described. Choose
\(b'_j\equiv b_j\bmod p^{c_j-r}\) and put
\(a'_j=\widetilde w_j(p^ru_0)-p^r u_0 b'_j\).
Then \(a'_j\equiv a_j\bmod p^{c_j}\), and the primed
affine weights agree with the actual weights modulo
\(p^{c_j}\) at every \(u\). For \(d_j=-W+j+1\), the
coefficient recurrences \(a_{j+1}=d_j a_j\) and
\(b_{j+1}=a_j+d_j b_j\) transfer to the primed coefficients
modulo \(p^{c_{j+1}}\) and \(p^{c_{j+1}-r}\), respectively.
This follows from \(c_j+v_p(d_j)\ge c_{j+1}\) and
\(v_p(d_j)<r\). The height obstruction holds at \(u_0\).
For linear windows the displayed hypotheses hold eventually
when \(D\le r\). This shows that the preserved low shell
data, even with the mixed-precision affine recurrence,
do not force the lifting inequality. The missing
conductors occupy the final \(O(\log r)\) shells.

The [exact replay](verify_erdos404_last_conductors.py)
checks these congruences at depths \(12,20,40,80,160,320\).
At \(N=p^{12}\) and \(W=451\) it also checks a legal
primary mask with residue \(2{,}013{,}758\,p^{18}\) outside
the entire signed representative interval modulo \(p^{22}\).
The replay uses a single packed mask for that comparison.

**Proposition (Parameter precision is local to the valuation layer).**
At actual boundaries \(p^ru,p^rv\) with \(u\equiv v\bmod p^t\),
let \(m_j=\max_{1\le i\le j}v_p(W-i)\) for \(j>0\). Ratios
of the factor products give
\[
 \frac{F_j(p^ru)}{F_j(p^rv)}\equiv1\pmod{p^{r+t-m_j}} .
\]
Each individual ratio has this property because its
denominator has valuation at most \(m_j<r\).
In a Fourier phase of absolute conductor \(p^k\), the
weight at valuation \(e_j\) therefore needs only
\(\max(0,k-e_j-r+m_j)\) digits of \(u\). At full conductor
the sites with \(D-e_j=O(1)\) need only \(O(\log r)\)
parameter digits in a linear window. In a layer of
valuation \(e\) with \(e+r+t\ge k\), the relative weights
from its first site agree modulo \(p^{k-e}\), because
all within-layer factors are units. Changing the boundary
therefore rescales the frequency by one common unit
for that layer. The unit may change across layers.

**Proposition (Layerwise collision attribution and nonmonotone relative energy).**
At any two fixed precisions, adding a block of independent
choices multiplies the fine-to-coarse collision ratio by
\[
           \frac{\mathbb E_{\nu_{\rm fine}}\Phi_{\rm block}}
                {\mathbb E_{\nu_{\rm coarse}}\Phi_{\rm block}},
\]
where each expectation weights characters proportionally to
the previous prefix energy on that quotient. The formula
follows by multiplication of Fourier transforms and
normalization. In particular the logarithms of these factors
add across the layers. They depend on the previously surviving
characters as well as the new block.

For one additional site of weight \(w\), the same multiplier
is \((1+T_{\rm fine}(w)/C_{\rm fine})/
(1+T_{\rm coarse}(w)/C_{\rm coarse})\), where \(T\) is the
shifted autocorrelation of the prefix law and \(C=T(0)\).
This follows by squaring the law averaged with its translate.
The multiplier can exceed one for actual factorial sites
added in order. In the 533-term window, take the layer
starting at \(N-5p\) and its offsets \(8,22,28\). All three
avoid the ordinary anchors and permanent palette. In units
of that layer's first factorial, their weights modulo
\(p^2\) are \(140,345,1196\), from the product recurrence
at \(N=0\bmod p^2\). The first two weights give unnormalized
collision counts 4 and 6 modulo \(p^2\) and \(p\),
respectively. The shift by the third weight gives
unnormalized autocorrelation 1 in both groups. The relative
collision thus rises from \(2/3\) to \(5/7\). Restoring the
layer valuation eight gives the same example at normalized
window precisions ten and nine. It demonstrates that nested
quotient contraction needs estimates on the retained
characters; independent contraction of both energies does
not imply contraction of their ratio.

## Uniform affine catalogues at depth twelve

**Proposition (Compatible boundary classes for the two collision ratios).**
Suppose \(D+8\le r\). In each family the lower collision
probability is independent of \(u\). For two independent
masks let \(\Delta a,\Delta b\) be their constant and
derivative differences. A full collision requires
\(p^r\mid\Delta a\). Put \(Y=\Delta a/p^r\) for those pairs
and \(Z=\Delta b\). If \(e=v_p(Z)<D\), a full collision
is feasible precisely when \(p^e\mid Y\), and then it
occurs in the one boundary class
\[
        u=-(Y/p^e)(Z/p^e)^{-1}\pmod{p^{D-e}}.
\]
If \(p^D\mid Z\), the pair collides either at all boundaries
or at none, according as \(p^D\mid Y\) or not. This follows
by evaluating the affine difference modulo \(p^{D+r}\).
Normalizing the mass at each class by the lower collision
probability expresses \(R_i(u)\) as the sum of the masses
along the chain of classes containing \(u\).

In particular \(R_A(u)R_B(u)\) sums products only over
compatible boundary classes. For two nonconstant classes
arising from \((Y_A,Z_A)\) and \((Y_B,Z_B)\), compatibility
is equivalent to
\[
   Y_A Z_B-Y_B Z_A\equiv0\pmod{p^{D+\min(v_p(Z_A),v_p(Z_B))}}.
\]
Indeed their residues for \(u\) must agree modulo the smaller
of the two defining powers. If they agree, intersecting
them gives the more restrictive class. The bound
\(R_A(u)R_B(u)<4/M^2\) for all \(u\) implies (2) by
the arithmetic–geometric mean inequality. This permits
complementarity between actual boundary parameters, in
addition to complementarity between Fourier frequencies.
The determinant condition is exact; it does not supply
an estimate on the mass of compatible pairs.

**Proposition (Contracting derivative selections in an affine catalogue).**
In the 533-term window put \(N=p^{12}u\). Choose any
catalogue of masks in one common constant class modulo
\(p^{20}\) and one common derivative class modulo \(p^8\).
After subtraction of a representative, their normalized
upper values are \(A+uB\bmod p^4\), with
\(A=(a-a_0)/p^{20}\) and \(B=(b-b_0)/p^8\). Let \(T\) be
a set of distinct constant upper values \(A\). One chosen
point \((A,B(A))\) for each \(A\in T\) gives \(|T|\) distinct
upper values at every parameter \(u\) if and only if
\[
        v_p(B(A)-B(A'))>v_p(A-A')\qquad(A\ne A'\text{ in }T),
\]
where valuations are truncated at four. Indeed the pair
collides precisely when the linear congruence
\(u(B(A)-B(A'))=A'-A\bmod p^4\) has a solution. This
equivalence tests all \(u\), including \(u=0\).

The largest such selection from a finite catalogue can be
computed by a tree of digit prefixes. At level \(\ell\), group
points by prefixes \(a,b\bmod p^\ell\) and write \(F_\ell(a,b)\)
for the maximum selection within that state. At level four,
give an observed point value one and an absent point value
zero. Two constant values with the same prefix at level
\(\ell\) must share the next derivative digit. After choosing
that digit, the new constant-prefix branches can be optimized
independently. The recurrence is
\[
 F_\ell(a,b)=\max_e\sum_{d=0}^{p-1}
     F_{\ell+1}(a+p^\ell d,b+p^\ell e).
\]
At the root, \(F_0(0,0)=p^4\) gives a complete uniform fibre.
In two independent reservoirs, the sum of their root values
need only exceed \(p^4\). Fixed derivative modulo \(p^{12}\)
is one special case. This tree certifies a sufficient
selection; a catalogue that passes through different
representatives at different parameters can have larger
pointwise support than the tree finds.

**Proposition (A parameter-dependent affine digit tree).**
Let \(P\subseteq(\mathbb Z/p^m\mathbb Z)^2\) and let
\(m=k_1+\cdots+k_h\) be a partition into consecutive digit
blocks, of radices \(q_i=p^{k_i}\). At a node fixing both
input prefixes through block \(i-1\), let \(d,e\) be the
next constant and derivative blocks of a child. For each
parameter class \(v\bmod p^{\max_i k_i}\), give witnessed
leaves value one and obtain the parent value from its
children by
\[
 F(\text{parent};v)=\sum_{t\bmod q_i}
       \max_{d+ve\equiv t\bmod q_i} F(\text{child};v).
\]
The root value bounds \(|\{A+uB:(A,B)\in P\}|\) for all
\(u\equiv v\bmod p^{\max_i k_i}\). To prove this, subtract
the node's common evaluated prefix. The \(d,e\) child
then lies in output class \(d+ue\bmod q_i\). Its higher
support has the inductive bound, since the incoming carry
only translates it. Distinct output classes are disjoint,
and in each class at least the largest child survives.
For two independent catalogues one can take the sum of
their root values separately at each \(v\), before
minimizing over parameters.

Coalescing consecutive blocks cannot weaken the bound
when the comparison uses the same fixed actual parameter.
For a fixed first output block, the finer tree commits
to one of its child nodes, then uses its later contributions.
After coalescing, for each longer output block one can
choose the same descendant or a different descendant with
a larger bound. Intermediate carries permute the longer
output labels within the fixed first output block. Thus
the old choices still contribute at least their old sum.
With a single full-size block the procedure gives the
exact pointwise support.

The tree also allows all input points to remain in play
until the parameter class is chosen. For example, in
\(\mathbb F_p^2\) take \((a,0)\), \((a,1)\) for every nonzero
\(a\), and \((0,2)\). The output support is full in every
direction \(A+uB\). For \(u=0\) the last point gives zero;
for \(u\ne0\) the pair \((-u,1)\) gives zero. At one digit,
a contracting selection requires a common derivative, so
it can select at most \(p-1\) points from this catalogue.

The [sparse checker](check_erdos404_affine_catalogue.py)
implements the recurrence using only observed child pairs.
Its tests compare a full coalesced block against direct
enumeration over small prime-power rings and check that
the smaller blocks give lower bounds at all parameter
classes. Run the tests with
`python3 research/factorial/check_erdos404_affine_catalogue.py --self-test`.

**Proposition (Digit-tree calibration of sampled W451 affine catalogues).**
At the zero base in the 451-term window, retain masks on
the 293 non-anchor and non-palette sites. The following
four finite catalogues have constant class zero modulo
\(p^{18}\) and the displayed derivative class zero.
The upper coordinates are the actual normalized
\((a/p^{18}, b/p^6)\bmod p^4\).

| Derivative guard | Verified points | Exact support at \(u=0\) | One-digit uniform lower bound |
|---:|---:|---:|---:|
| \(p^6\) | 386,811 | 361,394 | 2,469 |
| \(p^7\) | 14,708 | 14,685 | 2,671 |
| \(p^8\) | 375 | 375 | 371 |
| \(p^9\) | 7 | 7 | 7 |

Coalescing into two two-digit blocks for the \(p^7\) guard
raises the uniform lower bound to 2,684. Exact evaluation
in the 1,681 effective boundary classes for the \(p^8\)
guard gives a minimum of 373. The exact minimum over
the 41 effective classes for the \(p^9\) guard is seven.
For each sample,
the exact support at \(u=0\) is already below the full
fibre size. The much smaller one-digit lower bounds in
the larger samples separately measure losses in the tree.
The join caps in the search make each catalogue a sample
of legal masks. The counts do not bound the number of
other legal masks that could be found on those sites.

The [generator](generate_erdos404_prime41_size12_affine_catalogue.cpp)
matches both constant and derivative congruences using the
[four fixed join plans](erdos404_prime41_size12_affine_plans.txt).
The [coefficient checker](verify_erdos404_prime41_size12_affine_catalogue.py)
recomputes the legal site sums independently from the streamed
mask files. Files of masks and affine pairs are scratch
data. Replay with GCC 13.3.0 and Python 3.12.

~~~sh
mkdir -p .scratch
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime41_size12_affine_catalogue.cpp -o .scratch/generate_451_affine
for guard in 6 7 8 9; do
  awk -v guard="$guard" '$1=="guard" {take=($2==guard); next} take' \
    research/factorial/erdos404_prime41_size12_affine_plans.txt > ".scratch/affine451_$guard.plan"
  .scratch/generate_451_affine ".scratch/affine451_$guard.plan" 23 40412301 \
    ".scratch/affine451_$guard.masks" > ".scratch/affine451_$guard.pairs"
  python3 research/factorial/verify_erdos404_prime41_size12_affine_catalogue.py \
    ".scratch/affine451_$guard.pairs" ".scratch/affine451_$guard.masks" "$guard"
  python3 research/factorial/check_erdos404_affine_catalogue.py \
    --binary32 ".scratch/affine451_$guard.pairs"
done
python3 research/factorial/check_erdos404_affine_catalogue.py \
  --binary32 --blocks 2,2 ".scratch/affine451_7.pairs"
for guard in 8 9; do
  python3 research/factorial/check_erdos404_affine_catalogue.py \
    --binary32 --exact ".scratch/affine451_$guard.pairs"
done
~~~

### Narrow windows and exact missing outputs

**Proposition (A common guard confines boundary dependence to one digit).**
Let \(r\ge9\), \(1\le D\le r\), and \(N=p^r(v+p^s t)\)
with \(0\le s\le D-1\) and \(0\le v<p^s\).
In one catalogue require the mask values at \(p^r v\) to share
a class modulo \(p^{D+8}\), and their derivatives at zero to
share a class modulo \(p^{D-1-s}\). After removing the common
lower contribution, the evaluated upper values are
\[
       A+p^{r-9}tB\pmod{p^{r-8}}.                                \tag{3}
\]
All quadratic terms vanish modulo \(p^{D+r}\)
since \(2r\ge D+r\). The difference from the base evaluation
is \(p^{r+s}tP'_I(0)\). Subtracting a common derivative residue
makes this a multiple of \(p^{r+D-1}\), which affects only
the final digit after division by \(p^{D+8}\). The two class
representatives can be any residues, since they contribute
a common translate. Taking \(s=0\) treats all boundaries with
41 parameter classes. Fixing a progression of \(s\) digits
removes \(s\) derivative digits from the join.

Write \(A=x+p^{r-9}y\). Each \(x\) is fixed across the
progression and requires the same finite-field test on
\((y,B)\in\mathbb F_p^2\). An individual catalogue fills its
upper fibre at parameter \(t\) exactly when every row \(x\)
attains all \(p\) values of \(y+tB\). Alternative catalogues
may use different lower classes or overlapping sites. Take
the union of the parameter sets they certify. Pooling
normalized points in one catalogue requires common lower
classes in the same normalization.

**Proposition (Incidence and blocking bounds for a row).**
Let a row contain \(n>0\) distinct pairs, and let \(n_b\) count
the pairs with slope \(b\). Write \(c(t,z)\) for the number
of pairs giving output \(z\) at parameter \(t\). The total
incidence count is \(pn\). An ordered pair of distinct points
with different slopes agrees at exactly one parameter, and
one with equal slopes never agrees. Hence
\[
   \sum_{t,z}c(t,z)^2=pn+n^2-\sum_b n_b^2,\qquad
   \sum_{t,z}\big(c(t,z)-n/p\big)^2=pn-\sum_b n_b^2.
\]
If \(h_x\) counts the missing pairs \((t,z)\) in this row and
\(\sigma=\#\{b:n_b>0\}\), then
\[
 \max(0,p-1+\sigma-n)\ \le h_x\ \le
 \min\!\left(p^2,\left\lfloor
       \frac{p^2(pn-\sum_b n_b^2)}{n^2}\right\rfloor\right).
\]
The upper bound follows by charging \((n/p)^2\) per missing
pair. For the lower bound add one point on each missing
line \(y+tb=z\), and one in each missing column \(b=\text{constant}\).
The result meets every line in the affine plane, so it has at
least \(2p-1\) points by the plane case of the
[Brouwer–Schrijver theorem](https://ir.cwi.nl/pub/9858).
Its size is at most \(n+h_x+p-\sigma\).
In particular a row containing exactly \(p\) points can only
be complete when the points share one slope. At any depth,
one complete catalogue has at least \(p^{r-8}\) distinct
pairs, with additional pairs required in rows that use
multiple slopes.

**Proposition (Measured narrow-window affine searches).**
At depth twelve, write \(W=mp<p^2\). The normalized weights
have ordinary layers of valuations \(0,\ldots,D\), where
\(D=m-1\). There are \(35D-57\) free sites after removing
six anchors from each of the first \(D\) layers, the entire
final layer and the fixed palette. These anchor and palette
proofs transfer to this layout. Within each 41-site layer the
ordinary residues modulo \(p\) use the same offsets. At the
start of the last \(3p\) sites the normalization multiplier
has valuation \(D-2\). Relative to it, the three terminal
layers have the same polynomial weights as in the original
palette proof, because their factorial indices are unchanged.

The nominal surplus for the full joint target at \(s=0\) is
\(35D-57-(2D+12)\log_2 p\). It compares the count of candidate
masks with the joint modulus, before loss from requiring
particular cuts at intermediate nodes.

| \(W\) | \(D\) | Free sites | Constant guard | Derivative guard | Nominal surplus (bits) |
|---:|---:|---:|---:|---:|---:|
| 246 | 5 | 118 | 13 | 4 | 0.1 |
| 287 | 6 | 153 | 14 | 5 | 24.4 |
| 328 | 7 | 188 | 15 | 6 | 48.7 |
| 451 | 10 | 293 | 18 | 9 | 121.6 |

The derivative guard uses \(D-1\) digits and the slope uses
one. Counting the derivative modulus through the guard alone
would add \(\log_2 p\) to each surplus. That smaller modulus
is appropriate for a fixed evaluated target.

The [join planner](plan_erdos404_prime41_affine_catalogue.cpp)
compares contiguous trees with separate constant and derivative
cuts. It estimates the gain from shared lower cuts and the
loss from additional root digits after removing the valuation
offsets and their one-digit relation. The
[generalized generator](generate_erdos404_prime41_size12_affine_catalogue.cpp)
logs the observed matches and retained list sizes. The
[witness replay](verify_erdos404_prime41_size12_affine_catalogue.py)
constructs the factorial products at the base independently
and checks every output against the packed mask.
At width 328 and cap \(2^{24}\), the planner estimated
5.10 zero-class matches and the replay retained five.
One internal join had 134,217,728 matches and was capped
at 16,777,216. The final right child was retained in full
with 2,431,024 entries.

| Plan | \(W\) | \(s\), base \(v\) | Cap per internal list | Retained root children | Distinct points |
|:---|---:|:---:|---:|:---|---:|
| w246 | 246 | 0, 0 | \(2^{24}\) | 1, 10 | 1 |
| w287 | 287 | 0, 0 | \(2^{25}\) | 33,554,432, 33,554,432 | 2 |
| w287-large | 287 | 0, 0 | \(2^{27}\) | 134,217,728, 99,611,987 | 36 |
| w287-progress | 287 | 1, 1 | \(2^{25}\) | 33,554,432, 33,554,432 | 142 |
| w328 | 328 | 0, 0 | \(2^{24}\) | 16,777,216, 2,431,024 | 5 |
| w328-large | 328 | 0, 0 | \(2^{26}\) | 12,399,794, 36,388,275 | 59 |
| w328-progress | 328 | 1, 1 | \(2^{24}\) | 16,777,216, 2,430,068 | 224 |
| W451, guard 9 | 451 | 0, 0 | \(2^{23}\) | 8,388,608, 8,388,608 | 7 |

The width-246 planner found no tree with a nonnegative estimate
at this cap. The retained w246 input is a baseline that
emits the empty mask. At the other widths, larger caps and
progression guards increase output, but the measured zero-class
runs have one distinct row per point. Each point certifies
41 triples \((x,t,z)\) out of \(p^5=115{,}856{,}201\)
and neither a complete row nor a complete parameter.

Nonzero classes give a second way to reuse these lists.
In w328 at cap \(2^{24}\), the constant class
\(1254958767016066903639139\bmod p^{15}\) with derivative class
zero has 18 distinct points. For w287 with the progression
guard \(p^4\), weakening the right child's derivative cut to
\(p^3\) permits the two nonzero choices \(p^6\bmod p^{14}\)
and \(p^3\bmod p^4\). That run yields two points in distinct
rows.

The [row checker](check_erdos404_affine_rows.py) computes
41 bitsets per occupied row and exports exact targets
\((x,t,z)\) starting with the rows with fewest holes. A targeted
join includes \(x\) in the root constant key, adding three
digits only at that root. It tests \(z=y+tB\bmod p\) before
reconstructing a witness. In w287 on \(u=1+pt\) the target
\((931,1,6)\) yields the unique pair \((y,B)=(14,33)\) in
that row of the cap-\(2^{23}\) run. A 328-term target on the
two nonzero lower classes \(5054221827282025682144\bmod p^{15}\)
and \(3012261226\bmod p^6\) gives two pairs in row \(40562\):
\((14,9)\) and \((37,9)\). These certify two outputs for
every parameter in the row. The enlarged samples certify
no additional complete parameter classes.

The join method follows [Wagner's list tree](https://people.eecs.berkeley.edu/~daw/papers/genbday.html).
Its random-list complexity model does not give a lower bound
on the number of matches among these deterministic factorial
masks. The disparity between nominal surplus and measured
root counts comes after enforcing internal joins and retaining
bounded lists. It gives no bound on the unsearched masks
in the same widths.

Replay using GCC 13.3.0. The narrow inputs and options are in
[the test plans](erdos404_prime41_size12_narrow_affine_plans.txt).
The packed mask lengths depend on width. For example, to replay
the progression result in the 328-term window and produce
its first 20 missing triples, run:

~~~sh
mkdir -p .scratch
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime41_size12_affine_catalogue.cpp \
  -o .scratch/generate_narrow_affine
awk '$1=="plan" {take=($2=="w328-progress"); next} take && NF==6' \
  research/factorial/erdos404_prime41_size12_narrow_affine_plans.txt > .scratch/narrow.plan
.scratch/generate_narrow_affine .scratch/narrow.plan 24 40412802 .scratch/narrow.masks \
  --width 328 --parameter-digits 1 --parameter-origin 1 > .scratch/narrow.pairs
python3 research/factorial/verify_erdos404_prime41_size12_affine_catalogue.py \
  .scratch/narrow.pairs .scratch/narrow.masks 5 --width 328 --parameter-digits 1 --parameter-origin 1
python3 research/factorial/check_erdos404_affine_rows.py --self-test --catalogue .scratch/narrow.pairs \
  --targets .scratch/narrow_targets.csv --limit 20
~~~

## Uniform secondary switches

**Proposition (Uniform early projected switches in the 533-term window).**
At \(N=p^{12}u\), two masks among the first \(5p\) sites
avoid the ordinary anchors and differ by
\(404p^{18}\bmod p^{20}\) in 533-term units. Their disjoint
supports have 41 and 37 sites. The [binary switch input](erdos404_prime41_size12_early_switch.txt)
lists the two masks. The [exact early replay](verify_erdos404_prime41_size12_early_menus.py)
evaluates their difference at \(N=0,p^{12}\). These
two evaluations determine the affine polynomial modulo
\(p^{20}\), since \(p^{24}\) kills the higher terms.

The same checker verifies seven alternative early pairs.
Their differences preserve the 18 lower digits and offer
at least five distinct unit projected shifts up to sign at
every \(u\bmod p^2\). Each pair can be used as an alternative
with its own common lower class. For example, at most
three projected holes have at most three nonzero differences
up to sign, so some pair eliminates every projected hole
if all other projected fibres of the late catalogue are
complete. The archived size-eleven pair, with its own
complementary anchors, also works as a binary projected
switch at depth twelve. Its shift in 328-term units is
\(480+205u\bmod p^2\).

**Proposition (Fixed top-digit switches in the 287- and 328-term windows).**
For every positive \(N=p^{12}u\), two fixed masks on the
287-term primary sites give difference \(24p^{17}\bmod p^{18}\).
Two fixed masks on the 328-term primary sites give difference
\(23p^{18}\bmod p^{19}\). These are uniform switches of
valuation \(J_p(N-1)+11\) in factorial units. Removing the
common intersection of each pair leaves footprints of 81
and 104 sites, respectively.

The [exact replay](verify_erdos404_prime41_size12_narrow_switch.py)
evaluates each signed difference at \(0\) and \(p^{12}\).
The result is the same at both evaluations, and the difference
as a function of \(u\) is affine at these precisions. The
328-term pair comes from the targeted row above. The
287-term pair comes from a wider collection in the weak
guard \(p^2\) for the derivative. The cap-\(2^{27}\) join
retained 21,698,316 and 111,761,982 entries in the two
root lists and emitted 512,157 masks. Among these masks,
the pair agrees modulo
\(p^{17}\) in the constant and modulo \(p^6\) in the
derivative. Matching the derivative after collecting points
at a weak guard can recover such pairs. At general \(D\le r\),
this test uses equality modulo \(p^{D+r-1}\) and \(p^D\)
in the constant and derivative, respectively, and inequality
in the final constant digit.

**Proposition (A top-digit switch removes adjacent-hole pairs).**
Suppose one fixed lower-class primary catalogue is disjoint
from a binary switch whose difference in the upper group is
\(p^{r-9}\delta\) with \(\delta\ne0\bmod p\). For any
parameter, write \(H_x\subseteq\mathbb F_p\) for the missing
digits of row \(x\) of the primary catalogue. The sum of
the catalogue with the two switch options covers the entire
upper group exactly when
\[
                         H_x\cap(H_x+\delta)=\varnothing
              \quad\text{for every }x .
\]
After removing the common shift of the switch, the row
support is its original support united with its translate
by \(\delta\), so the missing set is the stated intersection.
It can be empty even when a row misses up to 20 digits,
since a set with no consecutive positions around the
41-cycle has size at most 20. Thus a primary complemented
by this switch still needs at least 21 outputs per row.
The criterion requires disjoint sites. The existing late
451-term catalogue overlaps the new terminal switches.

**Proposition (An adaptive top-digit switch in the 287-term window).**
For every positive \(N=p^{12}u\), two masks from a fixed
five-mask repertoire on the 287-term primary sites agree
modulo \(p^{17}\) and differ modulo \(p^{18}\). The pair and
its common residue may depend on \(u\). In factorial units
the difference has valuation \(J_p(N-1)+11\), since the
valuation span of the window is six.

The [five-mask replay](verify_erdos404_prime41_size12_narrow_switch.py)
evaluates the coefficient of \(u\) by differencing direct
factorial evaluations at \(0\) and \(p^{12}\). These coefficients
are multiples of \(p^{16}\) for all five masks, and the affine
evaluation is exact modulo \(p^{18}\). The first two masks
have difference \(p^{17}(2-11u)\bmod p^{18}\), giving the
switch except at \(u\equiv30\bmod p\). Write \(u=30+pt\) in
that progression. The last three masks agree through the
17-digit cutoff and have final digits
\[
                5+9t,\qquad 12+15t,\qquad 40+11t\pmod p.
\]
The pairwise crossing parameters are \(33,3,7\), so at
least two values differ at every \(t\). This includes
boundaries divisible by higher powers of \(p\) in the
first branch. The replay checks every class modulo \(p^2\)
and all five masks avoid the anchors and permanent palette.

Subtracting the common intersection of masks in each branch
preserves the differences. The resulting two- and three-mask
branches use 83 and 105 sites, respectively, and their union
uses 137. This produces a switch for the final digit, whose
placement must still be made disjoint from a sufficiently
dense primary catalogue for a lift. The existing late
catalogue occupies the same primary sites in this terminal
window.

**Proposition (A quadratic test for a uniform binary switch).**
In the 738-term window let \(N=p^{12}u\). Write the signed
difference of two masks as \(a+bN+cN^2+\cdots\) in
window units. The two masks share the class modulo \(p^{25}\)
at every \(u\) if and only if
\[
                 p^{25}\mid a,\quad p^{13}\mid b,\quad p\mid c.
\]
The terms of degree at least three vanish at this precision.
Necessity follows by evaluation at \(u=0,1,-1\), since two
is a unit. Under these three conditions, the masks give
two distinct upper residues for every \(u\) exactly when
\[
     a/p^{25} + (b/p^{13})u+(c/p)u^2
                    \not\equiv0\pmod{p^4}
            \qquad\text{for all }u.
\]
This condition can be checked without enumerating the
parameters. For a quadratic with coefficients \(A,B,C\),
first remove the largest common \(p\)-power, reducing the
modulus to \(p^j\). If all three coefficients vanish
modulo \(p^4\), the switch gives no new residue.
When \(C\) is a unit the remaining quadratic has a root
exactly when \(B^2-4AC\) is a square modulo \(p^j\), by
completing the square. When \(C\) is a nonunit and \(B\)
is a unit the unique root modulo \(p\) lifts, because
the derivative is a unit. If both are nonunits, the
remaining constant \(A\) is a unit and no root is possible.
For example a nonsquare discriminant modulo \(p\) suffices,
as does an odd discriminant valuation below \(j\). The
stronger target \(v_p(a)=25,\ v_p(b)\ge14,\ v_p(c)\ge2\)
is the case of a constant nonzero first upper digit.

If the changed sites are all at or after a common prefix
of valuation \(e\ge2\) in the early part of the window,
divide the signed polynomial by that prefix product.
Each numerical factor in the prefix has valuation zero
or one. The constant, linear and quadratic coefficients
of the factor then have valuations at least \(e,e-1,e-2\).
In particular the strong target follows from
\(v_p(a_{\rm rel})=25-e\) and \(v_p(b_{\rm rel})\ge14-e\)
in the relative polynomial. The quadratic condition is
automatic by multiplying the two Taylor expansions.
The switch remains a finite search obligation. It would
complete a disjoint primary support missing at most one
upper residue at every boundary.

**Proposition (A uniform early switch must change at least seven sites).**
Among all 287 sites in the first seven layers of the
738-term window, the 31,355,899 signed constant sums
of support at most three are pairwise distinct modulo
\(p^{16}\). The [exhaustive checker](verify_erdos404_size12_sparse_secondary_switch.cpp)
generates the exact specialized products at zero, enumerates
these signed sums, sorts them and checks for repeated
residues. A nonzero signed relation on at most six sites
can be written as a difference of two distinct such sums.
It therefore cannot vanish even modulo \(p^{16}\).
The lower-class condition modulo \(p^{25}\) at \(u=0\)
already rules out such a switch. This includes sites
that might later be selected as anchors.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_size12_sparse_secondary_switch.cpp -o .scratch/dense_sparse_switch
.scratch/dense_sparse_switch
~~~

## Two incomplete primary fibres at the first depth-twelve boundary

**Proposition (An asymmetric pair of dense primary fibres at depth twelve).**
At \(N=p^{12}\) use a window of width \(738=18p\). Reserve
the ordinary anchors, final 41-term anchor layer and permanent
57-site palette. On the first seven layers, family \(B\)
has two masks in a common class modulo \(p^{25}\)
whose relative upper residues are \(0\) and \(1908196\)
in the 738-term units. On the last eleven layers, select
one mask in the zero class modulo \(p^{25}\) for each of
\(p^4-1=2{,}825{,}760\) distinct upper residues for family \(A\). Thus
both upper supports are proper and their cardinalities sum
to \(p^4+1\). Inequality (1) gives a complete primary fibre
and the permanent allocation completes the lift.

The late family is constructed in the 451-term normalization.
Here the valuation span is ten, so the common lower cut
is \(p^{18}\) and the upper precision is \(p^{22}\).
The normalization ratio has valuation seven. Multiplication
by its unit part preserves the support sizes and the collision
probabilities at every upper precision. The early masks
have a common lower class independently of the late class.
All eighteen layers fit within one block of \(p^2\) adjacent
indices immediately before the boundary, so the ordinary
anchors cover the first seventeen digits and the last
41-term block gives the next six. The fixed palette supplies
the next two projected digits as before.

For the uniform laws on the selected masks, the conditional
collision probabilities at upper precision \(k=1,2,3,4\) are
\[
 R_{A,k}=\frac{M^2/p^k-2M/p^k+1}{(M-1)^2},
 \qquad R_{B,k}=\tfrac12,\qquad M=p^4 .
\]
The first formula follows by reducing a full support minus
one point, and the second uses \(1908196\not\equiv0\bmod p\).
In particular \(R_{A,4}^{-1}+R_{B,4}^{-1}=M+1\).
These probabilities use the selected repertoires. The
fair binary laws on all available sites in the two
reservoirs require a separate estimate.

The early switch has a narrow boundary dependence. The first
three Taylor coefficients \(a,b,c\) of its signed difference
satisfy \(v_p(a)=12\), \(v_p(b)=0\), and
\(a+p^{12}b+p^{24}c\equiv0\bmod p^{25}\), checked by
the prefix replay. With \(N=p^{12}u\), dividing by
\(p^{12}\) gives the function
\(g(u)=a/p^{12}+ub+p^{12}u^2c\bmod p^{13}\).
The difference \(g(u)-g(1)=(u-1)(b+p^{12}(u+1)c)\)
has a unit multiplier. The two masks share the required
lower class precisely for \(u\equiv1\bmod p^{13}\).

Deleting one ordinary layer from every selected late mask
and regrouping by the lower class gives the following exact
profile. The modified sums retain \(2{,}825{,}760\) distinct
full residues in each row. The displayed inverse collision
ratio divides the squared lower-class counts by the squared
full-class counts. These are counts on the modified
catalogue; other masks on the surviving sites can do more.

| Omitted layer in 451-term units | Largest lower-class support | Numerator of inverse ratio, denominator \(2{,}825{,}760\) |
|---:|---:|---:|
| 0 | 712 | 371,936,542 |
| 1 | 511 | 350,470,512 |
| 2 | 511 | 350,902,372 |
| 3 | 382 | 347,327,948 |
| 4 | 436 | 353,713,536 |
| 5 | 9 | 4,240,674 |
| 6 | 9 | 3,865,516 |
| 7 | 7 | 3,798,562 |
| 8 | 22,600 | 62,388,124,724 |
| 9 | 44,766 | 124,767,859,042 |

The [2-mask checker](verify_erdos404_prime41_size12_dense_switch.py)
verifies the prefix anchors and both early options. For the
late support, the shared generator and independent replay
use a narrower local layout when compiled with
`-DERDOS404_DENSE_FIBRES`. The first two seeds produce
2,803,837 and 21,922 distinct residues, respectively.
The third supplies the last selected residue. The generator
stops selecting at \(p^4-1\) and streams one mask per residue.
The checker verifies the late anchors, all exclusions and
the palette in the 451-term units. The final six-digit anchor
uses the [established block cover](verify_erdos404_prime41_packets.cpp).

~~~sh
mkdir -p .scratch
python3 research/factorial/verify_erdos404_prime41_size12_dense_switch.py
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DERDOS404_DENSE_FIBRES \
  research/factorial/generate_erdos404_prime41_size12_permanent_fibre.cpp -o .scratch/generate_size12_dense
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DERDOS404_DENSE_FIBRES \
  research/factorial/verify_erdos404_prime41_size12_permanent_fibre.cpp -o .scratch/verify_size12_dense
set -o pipefail
.scratch/generate_size12_dense research/factorial/erdos404_reusable_palettes.txt \
  40412190 40412191 40412192 \
  | .scratch/verify_size12_dense research/factorial/erdos404_reusable_palettes.txt --layers
~~~

**Proposition (Permanent depth-twelve lifts on two boundary progressions).**
In the 451-term window the permanent allocation lifts depth
twelve for every positive \(N=p^{12}u\) with
\(u\equiv0\) or \(1\bmod p^9\). In the 451-term units the
precision is \(p^{22}\) and the primary cutoff is \(p^{18}\).

Write \(u=u_0+p^9t\), with \(u_0=0\) or \(1\).
In this window \(D=10\) and \(2\cdot12\ge22\), so the exact
polynomial evaluation is
\[
 P_I(N)\equiv P_I(p^{12}u_0)+p^{21}tP'_I(0)\pmod{p^{22}}.
\]
The streamed masks all vanish modulo \(p^{18}\) at the base.
After dividing by \(p^{18}\), the lowest three digits stay
fixed and the final digit is an affine function of \(t\bmod p\).
The independent checker recomputes the base sum and slope of
each mask. In each of the \(p^3\) rows it checks every pair
of a parameter digit and an upper digit, in total
\(p^5=115{,}856{,}201\) pairs per base. The replays used
11,764,735 masks at base zero and 11,763,604 at base one.
At each actual boundary the fixed palette supplies the
projected shifts and the ordinary and final anchors give
the low cover.

Use the dense binaries built above. The same three seeds
are used at both base parameters.

~~~sh
set -o pipefail
for base in 0 1; do
  .scratch/generate_size12_dense --boundary-coset "$base" \
    research/factorial/erdos404_reusable_palettes.txt 40412190 40412191 40412192 \
    | .scratch/verify_size12_dense --boundary-coset "$base" \
        research/factorial/erdos404_reusable_palettes.txt
done
~~~

A common constant class modulo \(p^{18}\) and a common
derivative class modulo \(p^9\) in the same window would
reduce the full uniform test to 41 boundary classes. The
relative upper values would be \(A+p^3uB\bmod p^4\) at
every boundary, so the same top-digit coverage test would
apply to this new joint catalogue. The two progression
witnesses use base evaluations and do not provide such a
joint constant–derivative catalogue.

**Proposition (Two-digit permanent lifts in the 451-term window).**
The same permanent allocation lifts depth twelve for every
positive \(N=p^{12}u\) with \(u\equiv0\) or \(1\bmod p^8\).
In the 451-term units put \(u=u_0+p^8t\), and evaluate each
primary mask exactly at the base \(N_0=p^{12}u_0\).
All selected base values vanish modulo \(p^{18}\). At any
boundary in the class, its normalized upper value is
\[
        A+p^2tB \pmod{p^4},\qquad
        B=P'_I(0)\pmod{p^2},
\]
by exact Taylor evaluation modulo \(p^{22}\). This leaves
two fixed upper digits \(A\bmod p^2\), and two parameter
digits to test in each such row.

The [two-digit replay](verify_erdos404_prime41_size12_permanent_fibre.cpp)
checks the high two digits by a finite-field table.
Write \(t=t_0+pt_1\) and \(A=x+p^2a\). For each fixed
\(x,t_0\), decompose
\(a+t_0B=z_0+pz_1\bmod p^2\). The high target's low
digit is \(z_0\) and its high digit is
\(z_1+t_1(B\bmod p)\bmod p\). Tables of the available
\(z_1\) for each low target and slope can therefore be
combined by cyclic shifts to check every \(t_1\).
The table checks all \(p^6=4{,}750{,}104{,}241\) parameter
and residue pairs per base. The checker recomputes all
base sums and derivatives from the masks and excludes
the palette and anchors. It checks ordinary anchors and
the palette at the base. Their lower cover and projections
remain the same throughout the class because the change
in the boundary is divisible by \(p^{20}\). The final
six-digit anchor transfers as before.

Replay with the dense layout and OpenMP. Both bases
finish with the first three seeds.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp -DERDOS404_DENSE_FIBRES \
  research/factorial/generate_erdos404_prime41_size12_permanent_fibre.cpp -o .scratch/generate_451_two_digits
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp -DERDOS404_DENSE_FIBRES \
  research/factorial/verify_erdos404_prime41_size12_permanent_fibre.cpp -o .scratch/verify_451_two_digits
set -o pipefail
export OMP_NUM_THREADS=8
for base in 0 1; do
  .scratch/generate_451_two_digits --boundary-two-digits "$base" \
    research/factorial/erdos404_reusable_palettes.txt 40412190 40412191 40412192 \
    | .scratch/verify_451_two_digits --boundary-two-digits "$base" \
        research/factorial/erdos404_reusable_palettes.txt
done
~~~

## An archived lift at every depth-twelve boundary

**Theorem (Uniform twelve-digit lift at prime 41).**
For every positive boundary \(N\) divisible by \(41^{12}\),
the last 533 factorials before \(N\) cover modulo \(41^{24}\)
in units of \((N-533)!\).

Use the 328-term normalization for the late primary.
The middle reservoir occupies offsets 0 through 204 in
that normalization and the archived nine-digit reservoir
uses offsets 205 through 286. Both avoid the ordinary
anchors and the final 41 sites. The [archive checker](verify_erdos404_prime41_size12_archive_fibres.cpp)
independently recomputes both Taylor coefficients for every
mask. Their constants vanish modulo \(p^{13}\) and their
derivatives vanish modulo \(p^5\). Thus at \(N=p^{12}u\)
the normalized value above the cutoff \(p^{13}\) is
\[
        A+p^4uB\bmod p^6,\qquad
        A=P_I(0)/p^{13},\qquad B=P'_I(0)/p^5 .
\]
There are only \(p^2\) parameters. Split \(A\) into
its class \(q\bmod p^2\), the next two digits giving a row,
and the final two digits giving its intercept. For each
fixed \(q\), the combined middle and archive masks supply
two-digit affine points in \(p^2\) rows. The checker uses
bitsets of intercepts and slopes to verify that each row
attains all two-digit outputs at each parameter. It
includes the lower-coordinate carry when adding the two
reservoirs. A successful \(q\) therefore gives the entire
corresponding \(p^4\)-element fibre.

The normalization multiplier from 328 to 533 terms
is \(p^5 U(N)\) and \(U(N)\equiv1068\bmod p^2\).
In fact its residue modulo \(p^7\) is constant across
the boundaries, because the multiplier is an integer
polynomial and \(N\equiv0\bmod p^{12}\).
It takes the late cutoff to \(p^{18}\) and multiplies
the projected coordinate by \(U(N)\). The early switch
therefore translates the projected late classes by
\(1068^{-1}\cdot404=120\bmod p^2\) in late units.
The shift 120 is a unit. The selected classes are the
even positions on its cycle in \(\mathbb Z/p^2\mathbb Z\).
Those classes together with their translate by 120 cover
the whole cycle. Each selected class is checked at all
\(p^2\) parameters, including zero. The replay verifies all
841 fibres with no missing values. It examines
72,075,271,885 admissible affine sums and checks
3,994,837,666,681 parameter–residue pairs before the binary shift.

For a target, subtract one early representative and then
choose the ordinary anchors and final layer to supply the
lower residue modulo \(p^{18}\). The switch preserves it.
The early anchors avoid its two supports, and the final
anchor uses the [existing six-digit cover](verify_erdos404_prime41_packets.cpp).
Above that lower cutoff, the selected projected classes
and their translate provide every complete fibre. Thus
the remainder can be filled by the two late reservoirs
and the chosen early mask. All three are disjoint from
each other and the selected anchors.

For replay, compile with GCC 13.3.0 and OpenMP. The
middle pool has 261,719 distinct masks and the compressed
size-nine archive has 550,455. The first new seed uses a
list cap of 12,000,000 and the remaining twelve use
16,000,000. Each new generator run uses the five-digit
derivative guard. The original size-eleven witnesses also
pass that guard.

~~~sh
set -euo pipefail
mkdir -p .scratch/erdos404_depth_twelve
work=.scratch/erdos404_depth_twelve
src=research/factorial
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  "$src/generate_erdos404_prime41_size12_middle.cpp" -o "$work/generate"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_prime41_size12_archive_fibres.cpp" -o "$work/verify"
"$work/generate" 40412401 --derivative-five 12000000 > "$work/seed-40412401.txt"
for seed in $(seq 40412402 40412413); do
  "$work/generate" "$seed" --derivative-five 16000000 > "$work/seed-$seed.txt"
done
LC_ALL=C sort -u "$src/erdos404_prime41_size11_witnesses.txt" \
  "$work"/seed-404124*.txt > "$work/middle.txt"
xz -dc "$src/erdos404_prime41_size9_witnesses.txt.xz" |
  OMP_NUM_THREADS=16 "$work/verify" "$work/middle.txt" --binary-cover \
    "$src/erdos404_prime41_size12_early_switch.txt"
python3 "$src/verify_erdos404_prime41_size12_early_menus.py"
~~~

The SHA-256 digest of the sorted middle pool is
f2ec6fbcd62e501d603497c5d7bb92dd90258a007121f2ea202350ed558859bd.

**Proposition (Prime-41 precision at the first thirteen-digit jump).**
Uniform coverage through depth twelve gives
\[
                 f(1,41)\ \ge\ 23\,127\,577\,557\,875\,340\,732.
\]
All actual jumps before \(N=p^{13}\) have size at most
twelve. At that boundary the same uniform local
twelve-digit cover supplies \(J_p(N)-1\) digits.
The [prefix induction](ERDOS_404_FACTORIAL_SUMS.md#a-local-covering-criterion-at-every-carry-boundary)
therefore covers the residue \(-1\) at that precision
using factorial indices at least two. Adding \(1!\)
gives the bound, where \(J_p(p^{13})=(p^{13}-1)/(p-1)\).
The open all-depth problem starts with jumps of size
at least thirteen.

## Uniform projected fibres at depth thirteen

**Proposition (Regenerated late archives fill two projected fibres at depth thirteen).**
At every positive \(N=p^{13}u\), in the 574-term window
the middle and late reservoirs from the 328-term layout
give a complete \(p^5\)-element fibre in the seven digits
above the anchor cutoff \(p^{19}\). A disjoint early
switch gives a second complete fibre. In 328-term upper
coordinates their projected classes modulo \(p^2\) are
0 and 120.

Use the 123-term normalization for the late masks.
They have 70 free sites in the first two layers. Let
\(L(X)\) be a late sum in these units and \(G(X)\) the
205-factor normalization multiplier into the 328-term
window. Then \(v_p(G(0))=5\), and omitting at most one
\(p\)-factor gives \(v_p(G'(0))\ge4\). Thus
\[
       p^8\mid L(0)\quad\Longrightarrow\quad
       p^{13}\mid (GL)(0),\qquad p^5\mid(GL)'(0).
\]
There is a single local guard on the constant. The
[late generator](generate_erdos404_prime41_late_archive.cpp)
splits the 70 sites into 38 and 32. Child lists are
filtered in lower classes whose constant sums can join
modulo \(p^8\), then matched at the full guard. Nine
orders give 27,826,922 distinct masks after union with the
old archive. The 261,719 middle masks from depth twelve
are reused with their original derivative guard.

The cutoff in the 328-term units is \(p^{13}\) and the
full precision is \(p^{20}\). The normalized upper
values are \(A+p^5uB\bmod p^7\). Split the constant
into its class \(q\bmod p^3\), the next two digits giving
a row, and the final two digits giving the intercept.
The [affine replay](verify_erdos404_prime41_size12_archive_fibres.cpp)
checks each selected \(q\) using exactly the same \(p^4\)
within-fibre size and the same \(p^2\) boundary parameters
as at depth twelve. It verifies all 41 classes
\(q=1681j\), \(0\le j<41\), with zero holes. This examines
4,332,382,118 admissible affine sums and verifies
194,754,273,881 parameter–residue pairs. Together those
classes give the complete fibre modulo \(p^2\).
Classes \(1,240,68920\bmod p^3\) also pass independently.

Prepending 41 sites to the 533-term window transports
the fixed early switch by a factor of valuation one
whose derivative is integral. Its signed difference then
has constant divisible by \(p^{19}\), derivative divisible
by \(p^9\), and projected shift \(3482\bmod p^3\) after
the further unit conversion to 328-term coordinates.
The verifier checks these projected values and verifies
anchor coverage on the unused early sites. The switch
therefore translates the complete projected class 0 to
120 modulo \(p^2\). The complete class 0 also gives a
two-digit palette target for continuing this approach:
with common constants modulo \(p^{19}\) and common
derivatives modulo \(p^8\), the projected shifts would
be independent of \(u\). Including the two output digits
costs \(29\log_2(41)\) nominal bits in the joint modulus
on the 210 early sites. Covering the remaining projected
classes is open.

Reproduce the 27,826,922-mask experiment with the
sorted depth-twelve middle file generated above, GCC
13.3.0 and:

~~~sh
set -euo pipefail
src=research/factorial
work=.scratch/erdos404_depth_thirteen
mkdir -p "$work"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/generate_erdos404_prime41_late_archive.cpp" -o "$work/late_for_seed"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_prime41_size12_archive_fibres.cpp" -o "$work/verify"
xz -dc "$src/erdos404_prime41_size9_witnesses.txt.xz" > "$work/old.txt"
for seed in 0 $(seq 40413328 40413335); do
  OMP_NUM_THREADS=5 "$work/late_for_seed" "$seed" > "$work/late-$seed.txt"
done
LC_ALL=C sort -u "$work/old.txt" "$work"/late-*.txt > "$work/archive.txt"
OMP_NUM_THREADS=16 "$work/verify" .scratch/erdos404_depth_twelve/middle.txt \
  --depth-thirteen --check-switch "$src/erdos404_prime41_size12_early_switch.txt" \
  --require-fibres $(seq 0 1681 67240) 1 240 68920 < "$work/archive.txt"
~~~

The regenerated archive has SHA-256
cf85fae1229c5d226a84745fc1e31fecd82b087fdc75a7a63b1ecd42084c86ad.
A comparison allocation uses only late seeds 0 and
40413328 alongside the old archive, leaving 7,567,609
late masks, and adds middle seeds 40413401 through
40413442 using the depth-twelve generator with the
five-digit derivative guard and 16,000,000 cap. The
1,092,158 middle masks and this smaller late archive
pass classes \(0,1,240,3482,68920\) at all parameters.
The old late archive with the original middle pool
misses 2,267,163,908 pairs at \(q=0\) in the depth-thirteen
test. The certified projected fibres use the regenerated masks.
