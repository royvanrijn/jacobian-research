# Dense primary fibres for Erdős #404

The [archived lift](#an-archived-lift-at-every-depth-twelve-boundary)
covers every prime-41 boundary divisible by \(41^{12}\).
The [final-shell split](#separating-the-final-conductor-shells)
reduces the remaining asymptotic problem to compatible
coarse coverage and high-digit completion.

At prime 257 a [single ordinary layer](#one-layer-tests-at-other-primes)
gives uniform depth eight at 257, and a disjoint early menu
in a second layer extends the uniform lifts through depth ten.
A third layer supplies uniform lifts through depth twelve.
The [conditional-averaging tests](#conditional-averaging-at-the-required-coarse-target)
use the additional capacity at 101 and 257 and separate coarse
flattening from high-digit collisions.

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

## Conditional averaging at the required coarse target

**Proposition (Target-conditioned collision criterion).**
Let \(m\ge2\) disjoint reservoirs have mask laws modulo
\(Q=PM\), where \(P=p^n\) and \(M=p^h\), \(h\ge1\).
Write \(w_i(b)\) for the probability of label \(b\bmod P\),
\(c_i(b)\) for the conditional fine collision probability,
and \(d_i(b)=Mc_i(b)-1\ge0\) on the nonempty labels.
Define \(\lambda_i(b)=w_i(b)^2/C_i(n)\), where
\(C_i(n)=\sum_b w_i(b)^2\); set \(\lambda_i d_i=0\) on
empty labels. All convolutions below are modulo \(P\).
Put
\[
 W=\mathop{*}_i\lambda_i,\qquad
 L_i=\mathop{*}_{j\ne i}\lambda_j,\qquad
 D_i=(\lambda_i d_i)*L_i.
\]
Full coverage follows if \(W(x)>0\) and
\[
                  \sum_i\frac{W(x)}{W(x)+D_i(x)}
                     >1+\frac{m-2}{p}
                               \quad\text{for every }x .
\]
Indeed, choose the coarse labels by the indicated product
law and condition on their sum being \(x\).
The conditional mean of \(d_i\) is \(D_i(x)/W(x)\).
The support size divided by \(M\) is at least
\(1/(1+d_i)\) by Cauchy–Schwarz. This function is convex,
so Jensen bounds the expected sum of normalized support
sizes below by the score in the criterion. Some tuple
therefore passes the sharp density test. Its coarse carry
translates the fine target. Choosing one mask from each
disjoint reservoir realizes it.

For exact arithmetic let \(n_i(b,z)\) be the number of
masks with coarse label \(b\) and fine residue \(z\).
Replace \(\lambda_i\) with \(A_i(b)=(\sum_z n_i(b,z))^2\)
and \(\lambda_i d_i\) with
\(B_i(b)=M\sum_z n_i(b,z)^2-A_i(b)\). Every convolution
acquires the same factor \(\prod_i\sum_b A_i(b)\);
the score is unchanged.

Disjoint anchors can enter as one additional coarse
probability law \(\sigma\), by convolving \(W\) and all the
\(L_i,D_i\) with it. No support term is added to the fine
score. Choose one anchor witness for its selected coarse
label. Its fine contribution again translates the target.
When anchors cover modulo \(p^a\), a uniform law over one
witness per anchor label has zero Fourier coefficients on
all nonprincipal characters of order dividing \(p^a\).
Alternatively, fix a class modulo \(p^a\) in each
reservoir and normalize that class. After the anchor
choice, apply the proposition on the coarse group of
order \(p^{n-a}\), with \(M\) unchanged. All label and
fine energies must come from those same normalized
classes. This option also works when some reservoirs
are supported in a proper ideal before normalization.

**Proposition (Leave-one-out and final-shell bounds for conditional averaging).**
Write \(n=\log_p P\), \(F=\log_p Q\), and
\(\delta_i=\sum_b\lambda_i(b)d_i(b)=M C_i(F)/C_i(n)-1\).
If \(L_i\) has relative error at most \(\epsilon_i<1\)
from the uniform law, then
\(D_i(x)/W(x)\le(1+\epsilon_i)\delta_i/(1-\epsilon_i)\).
In fact one can use
\(\kappa_i=\max L_i/\min L_i\) in place of
\((1+\epsilon_i)/(1-\epsilon_i)\).
The numerator is at most \(\delta_i\max L_i\), and the
denominator is at least \(\min L_i\). Thus it is enough
that \(\sum_i(1+\kappa_i\delta_i)^{-1}>1+(m-2)/p\).

There is also a Fourier test which can use cancellation
between the coarse law and its fine collision excess.
Use the Fourier convention
\(\widehat v(t)=\sum_x v(x)e^{2\pi itx/|G|}\) on a
cyclic group \(G\). Set
\[
\begin{split}
 E&=\sum_{t\ne0}\prod_j|\widehat\lambda_j(t)|,\\
 T_i&=\sum_{t\ne0}
       |\widehat{\lambda_i d_i}(t)-\delta_i\widehat\lambda_i(t)|
              \prod_{j\ne i}|\widehat\lambda_j(t)|.
\end{split}
\]
If anchors are included as a coarse law, multiply each
summand by \(|\widehat\sigma(t)|\).
Inversion gives \(PW(x)\ge1-E\) and
\(P|D_i(x)-\delta_i W(x)|\le T_i\).
If \(E<1\), the criterion follows whenever
\[
                   \sum_i\frac{1}{1+\delta_i+T_i/(1-E)}
                          >1+\frac{m-2}{p}.
\]
This test can succeed with a large leave-one-out error when
the uncontracted frequencies carry little centered collision
excess.

The symbols in this test admit an exact split at the last
\(h\) conductors. Let \(q_i\) be the original mask law on
\(\mathbb Z/Q\mathbb Z\), with \(\widehat w_i(t)=\widehat q_i(Mt)\).
Then
\[
\begin{split}
 PC_i(n)\widehat\lambda_i(t)
     &=\sum_{s\in\mathbb Z/P\mathbb Z}
          \widehat w_i(s)\widehat w_i(t-s),\\
 PC_i(n)\widehat{\lambda_i d_i}(t)
     &=\sum_{\substack{s\in\mathbb Z/Q\mathbb Z\\M\nmid s}}
          \widehat q_i(s)\widehat q_i(Mt-s).
\end{split}
\]
The transforms of \(w_i^2\) and \(q_i^2\) are the
corresponding Fourier convolutions divided by group order.
Pushing \(M q_i^2\) down to the coarse group evaluates its
transform at \(Mt\) and cancels the factor \(M\) in the
full group order. Subtracting the \(w_i^2\) transform
removes exactly the indices divisible by \(M\). In the
last sum the two frequencies always have the same order,
greater than \(P\). The formula therefore separates
fine-conductor autocorrelations from the coarse term.
For independent fair mask bits the terms are computed
from the actual weights by
\(\widehat q_i(s)=\prod_j[(1+e^{2\pi isF_j(N)/Q})/2]\).
If \(t\) has order \(p^\ell\), every site of valuation
at least \(\ell\) contributes the factor
\(\cos^2(\pi sF_j(N)/Q)\) to the fine autocorrelation:
its two phases at \(s\) and \(Mt-s\) are negatives
of one another. Only the sites at lower valuations
have an additional \(t\)-dependence in the product.
The exact weight recurrence still governs every factor
at the finer order of \(s\).

At a coarse character \(t\) of order \(p^k\), at least
one of \(s,t-s\) has order at least \(p^k\). Splitting
the first sum accordingly and applying Cauchy–Schwarz gives
\[
 |\widehat\lambda_i(t)|
 \le \min\!\left(1,\,
       2\sqrt{1-\frac{p^{k-1}C_i(k-1)}{P C_i(n)}}\right).
\]
Here the Fourier energy up to order \(p^{k-1}\) equals
\(p^{k-1}C_i(k-1)\) by Parseval. The entire nonprincipal
second moment of \(\widehat\lambda_i\) is
\[
               P\frac{\sum_b w_i(b)^4}{C_i(n)^2}-1 .
\]
Thus one may combine the shell bound with
Cauchy–Schwarz on two factors in a leave-one-out product.
With at least four factors one can also use Hölder and
\(\sum_{t\ne0}|\widehat\lambda_i(t)|^4\).
The latter plus one equals
\(P\sum_x(\lambda_i*\lambda_i)(x)^2\), another exact
cyclic collision test.

A valuation restriction matters for this argument. In a
fixed normalized anchor class modulo \(p^a\), if all sites
of reservoir \(j\) have valuation at least \(e_j>a\),
its centered coarse law is supported on multiples of
\(p^{e_j-a}\). Its Fourier amplitudes are one on the
annihilator of that ideal. If this holds for every
reservoir remaining after deleting \(i\), that leave-one-out
law cannot be strictly positive on the whole coarse
quotient (unless the quotient is trivial). In a construction
using fixed anchor classes, at least two reservoirs must
escape a common proper-ideal constraint so that any one
may be deleted. In a construction including the actual
anchor law, its vanishing Fourier coefficients must be
included before testing for this obstruction. These shell
identities do not yet bound the two terms uniformly for
factorial windows at growing precision.

**Proposition (Sublinear number of individually boundary-independent coarse weights).**
Fix \(p\) and a window width \(W\ge2\) with
\(D=J_p(W-1)\le r\). At coarse cutoff \(p^{D+r-h}\),
the number of sites \(j\) for which \(F_j(p^r u)\) is
independent of \(u\) is
\[
                         O_p\bigl(\sqrt{W\log W}+h\bigr).
\]
Here \(h\ge0\), \(D+r-h\ge0\), and independence
includes the class \(u=0\). The same bound holds after
multiplying every site by an arbitrary common
boundary-dependent unit. In particular, if
\(W=\Theta(r)\) and \(h=O(\log r)\), these sites alone
have too few masks to fill a coarse quotient with
\(\Omega(r)\) digits.

Taylor gives independence exactly when
\(v_p(F'_j(0))\ge D-h\), since \(2r\ge D+r-h\).
Put \(e_j=v_p(F_j(0))\) and
\[
 H_j=\sum_{t=W-j}^{W-1}1/t,\qquad
                  F'_j(0)=-F_j(0)H_j.
\]
For an individually independent site with
\(e_j\le D-h-L\), this means \(v_p(H_j)\ge L\).
For two such sites \(j<k\),
\(v_p(H_k-H_j)\ge L\). The difference is a positive
sum of \(k-j\) reciprocals. Over the product of its
denominators it has a positive integer numerator
at most \(W^{k-j}\), so
\(v_p(H_k-H_j)\le(k-j)\log_p W\).
The spacing estimate also applies after a common unit
renormalization. Write \(n=D+r-h\). If sites \(j,k\)
are independent after multiplying by \(U(u)\), their
ratios \(F_j(p^r)/F_j(0)\) and \(F_k(p^r)/F_k(0)\)
are both congruent to \(U(0)/U(1)\) after losing,
respectively, \(e_j,e_k\) digits from precision \(n\).
Taylor after division expresses those ratios as
\(1-p^r H_j\) and \(1-p^r H_k\) at the reduced
precisions. For the two early sites this forces
\(v_p(H_k-H_j)\ge n-\max(e_j,e_k)-r\ge L\).
For \(u=0\) one can use any positive boundary
which specializes to zero modulo \(p^n\).
Thus there are at most \(1+W\log_p W/L\) such sites.
For every remaining site with \(e_j>D-h-L\),
\[
             J_p(W-j-1)=D-e_j<h+L .
\]
The lower bound \(J_p(s)\ge \lfloor s/p\rfloor\)
puts them in the last \(O_p(h+L+1)\) positions.
Take \(L=\lceil\sqrt{W\log_p W}\rceil\).
The resulting mask count is \(2^{o(r)}\) under the
stated asymptotic assumptions. Aggregate cancellations
between masks can still remove boundary dependence, and
the Fourier criteria can use actual boundary weights.

**Proposition (Joint choice of anchor classes by averaged Fourier errors).**
Suppose disjoint anchors cover modulo \(p^a\), \(a\le n\).
Independently choose an anchor class \(z_i\bmod p^a\)
for each reservoir from a law \(\eta_i\) supported on
nonempty classes. Write \(\lambda_{i|z_i}\) for the
normalized restriction of \(\lambda_i\) to \(z_i\),
centered on the quotient of order \(q=p^{n-a}\).
Write
\[
 \delta_i^*=\mathbb E_{z_i}\mathbb E_{\lambda_{i|z_i}} d_i,\qquad
 \mathcal E_I=\sum_{t\ne0}\prod_{j\in I}
        \left(\mathbb E_{z_j}|\widehat\lambda_{j|z_j}(t)|^2\right)^{1/2}.
\]
For \(I=\{1,\ldots,m\}\) put \(T=1+(m-2)/p\).
One compatible tuple of anchor classes works for all
coarse targets if
\[
       \sum_i\frac{(1-\mathcal E_{I\setminus\{i\}})_+}{1+\delta_i^*}
                                > T(1+\mathcal E_I).
\]
To see this, fix a tuple of anchor classes and put
\(u_i=\mathbb E_{\lambda_{i|z_i}}(1+d_i)^{-1}\).
Let \(e_J=\sum_{t\ne0}\prod_{j\in J}
|\widehat\lambda_{j|z_j}(t)|\).
For a given coarse target, the weighted surplus of
\(\sum_i(1+d_i)^{-1}\) over \(T\), summed over the
compatible label tuples, is at least
\[
             q^{-1}\left(\sum_i u_i(1-e_{I\setminus\{i\}})_+
                                      -T(1+e_I)\right).
\]
Each positive term uses the lower bound on the
leave-one-out convolution from inversion and its
nonnegativity. The negative term uses the upper bound
on the full convolution. The displayed lower bound is
the same at every coarse target in the normalized
quotient. The class \(z_i\) is independent of the
other terms in \(e_{I\setminus\{i\}}\).
Jensen gives \(\mathbb E u_i\ge(1+\delta_i^*)^{-1}\),
and independence followed by Cauchy–Schwarz gives
\(\mathbb E e_J\le\mathcal E_J\). The expected bracket
is positive under the stated condition. Some anchor tuple
therefore supplies positive surplus at every target.
For each target that surplus implies the existence of
a label tuple passing the sharp density test. The anchor
witness handles the lower digits and translates the target
in the normalized quotient.

Taking \(\eta_i(z)\) proportional to
\(a_i(z)=\sum_{b\equiv z\bmod p^a}w_i(b)^2\) gives
\(\delta_i^*=\delta_i\) exactly. Taking it proportional to
\(a_i(z)^2\) instead removes conditional denominators
from the second moments. In that case the numerator of
the moment at \(t\) is
\[
 \sum_z\left|
    \sum_{b\equiv z\bmod p^a}w_i(b)^2
            e^{2\pi it(b-z)/(p^a q)}
       \right|^2
\]
and the denominator is \(\sum_z a_i(z)^2\).
This is a four-mask test: each pair agrees modulo \(P\),
both pairs share an anchor class, and the Fourier phase
compares their centered coarse labels. The energy
\(\delta_i^*\) under this choice is also a four-mask
statistic: impose the same anchor and pairwise coarse
matches, then test one pair for an additional full match,
multiply the resulting ratio by \(M\), and subtract one.
The choice of \(\eta_i\) fixes both statistics. A uniform
bound for either choice on the actual factorial windows
remains open. [Howe, Huffman, Kohlmeyer and Kruer, Theorem 1.1](https://hexagonmath.org/pdf/2611.00310v1)
controls the distribution of individual factorial units on
translated intervals for fixed moduli. The needed estimates
concern mask sums at growing moduli, on one common allocation.

The weighted-surplus proof also works with the original
coarse mask laws \(\mu_{i|z_i}\) in place of
\(\lambda_{i|z_i}\). For a class with at most \(q_i\)
possible coarse labels, Cauchy–Schwarz gives
\[
 \mathbb E_{\mu_{i|z_i}}\frac1{1+d_i}
 \ \ge\
 \frac{(\sum_b\mu_{i|z_i}(b)^{3/2})^2}{M C_i(F\mid z_i)}
 \ \ge\ \frac{1}{q_i M C_i(F\mid z_i)} .
\]
Here \(C_i(F\mid z_i)\) is the full collision of two
masks conditioned to lie in the same indicated anchor
class. The first inequality applies Cauchy–Schwarz
to the terms with factors
\(\sqrt{\mu_{i|z_i}(b)/(Mc_i(b))}\) and
\(\sqrt{M\mu_{i|z_i}(b)^2 c_i(b)}\).
The second uses \(\sum_b\mu_{i|z_i}(b)^{3/2}\ge q_i^{-1/2}\).
If the smallest site valuation \(e_i\) exceeds \(a\),
one may use \(q_i=q/p^{\min(e_i,n)-a}\).
With fixed classes, use this lower bound directly in
the surplus inequality. With anchor weights proportional
to the squared original class probabilities, reciprocal
Jensen gives the averaged lower bound
\(C_i(a)/(q_i M C_i(F))\).
The mean squared Fourier coefficient in that case is
the transform of the difference of two original masks,
divided by \(p^a\) and conditioned on an anchor match.
This gives a second choice of compatible collision and
coarse statistics.

## Target-conditioned complementary Fourier mixing

The [virtual phase-energy bounds](ERDOS_404_VIRTUAL_PHASE_ENERGY.md)
control absolute primitive mass in finite factorial shells and give
a valuation limit on small integer relations. Conditional moments
across separated blocks give exponential bounds for the fraction of
very low-energy characters. Certified interior carries reduce their
absolute count. Two disjoint anchor menus give an exact non-increasing
absolute Fourier transfer over the covered interior digits. The
boundary term in the factorial recurrence gives a pointwise phase gap
even at the highest conductor of an exact jump. The remaining
estimate is for the absolute sum over the actual terminal prefixes.

**Proposition (Complementary high frequencies at a prescribed coarse target).**
Let \(Q=PM\), with \(P=p^n\) and \(M=p^h\).
In reservoir \(i\), choose a coarse label by a law
\(\lambda_i\) and then a valid mask by a conditional
high law \(\nu_{i,b}\) in that label. A separate set
of anchor sites can provide a coarse law \(\sigma\):
use one anchor witness for each chosen anchor label.
All physical sets are disjoint. Convolutions below
are on the coarse group. Put
\[
  g_{i,t}(b)=\lambda_i(b)|\widehat\nu_{i,b}(t)|^2,\quad
  E_i(t)=\sum_b g_{i,t}(b),\quad
  V_t=\sigma*g_{1,t}*\cdots*g_{m,t},\quad
  W=\sigma*\lambda_1*\cdots*\lambda_m .
\]
Full coverage follows if, for every coarse target \(x\),
\[
             W(x)>0,\qquad
             \sum_{t\ne0}\sqrt{V_t(x)/W(x)}<1.
\]
Condition the labels on attaining \(x\). The conditional
mean of the squared product of the high amplitudes is
\(V_t(x)/W(x)\). Cauchy–Schwarz bounds the mean absolute
product by its square root. Some tuple therefore has
total nonprincipal absolute Fourier mass below one.
Inversion gives positive mass at every high residue for
that tuple. The carry of its coarse sum and the anchor
witness simply translate the high target.

For a subset \(J\), put \(U_J=\sigma*{*}_{j\in J}\lambda_j\)
and \(\kappa_J=\max U_J/\min U_J\) when the minimum is
positive. Since \(0\le g_{i,t}\le\lambda_i\),
\[
       V_t(x)\le\max(U_J)\prod_{i\notin J}E_i(t),\qquad
       W(x)\ge\min(U_J).
\]
Thus it suffices to show
\[
             \sum_{t\ne0}\min_J
                         \sqrt{\kappa_J\prod_{i\notin J}E_i(t)}<1 .
\]
The minimizing subset may vary with \(t\), and the
condition selects one compatible mask tuple at the
actual target. The physical site allocation is fixed.
Fixed anchor classes can be centered and divided by
the anchor modulus first, as in the
[target-conditioned collision criterion](#conditional-averaging-at-the-required-coarse-target).

**Proposition (Exact shell moments for complementary Fourier mixing).**
Under squared-mass coarse weighting write \(n_i(b,z)\)
for the number of masks in a coarse and high residue.
Form
\[
 H_i(d)=\sum_{b,z}n_i(b,z)n_i(b,z+d),\qquad T_i=\sum_d H_i(d).
\]
Then \(E_i(t)=\widehat H_i(t)/T_i\). For instance,
\[
 \delta_i=\sum_{t\ne0}E_i(t)=\frac{M H_i(0)}{T_i}-1,\qquad
 \beta_i=\sum_{t\ne0}E_i(t)^2=\frac{M\sum_d H_i(d)^2}{T_i^2}-1 .
\]
These identities follow by expanding the absolute
square of the conditional high transform, then using
orthogonality. For an integer \(s\ge1\) and characters
of order dividing \(p^k\),
\[
      \sum_{\operatorname{ord}(t)\mid p^k}E_i(t)^s
      =\frac{p^k}{T_i^s}
                 \left[(\pi_k H_i)^{*s}\right](0),
\]
where \(\pi_k H_i\) sums counts over labels with the
same residue modulo \(p^k\). Subtract the same
expression at \(k-1\) for the exact order-\(p^k\) moment.

For a set of frequencies \(\mathcal T\), let
\(b_{i,s}=\sum_{t\in\mathcal T}E_i(t)^s\).
If \(d\ge2\) reservoirs are left outside \(J\),
Hölder bounds the contribution from \(\mathcal T\) by
\[
           \sqrt{\kappa_J}\prod_{i\notin J} b_{i,d/2}^{1/d}.
\]
When \(d\) is odd, use
\(b_{i,d/2}\le\sqrt{b_{i,(d-1)/2}b_{i,(d+1)/2}}\).
In particular, with three mixers and the full
nonprincipal set, the sixth power of the bound is
\(\kappa_J^3\prod_{i\notin J}\delta_i\beta_i\).
Using only first moments gives the simpler bound
\(\sqrt{\kappa_J}\prod_{i\notin J}\sqrt{b_{i,1}}\),
by Hölder and the counting-measure norm inequality.
Minimize the chosen bound separately on each shell.
For example, four mixers with \(\beta_i=o(1)\) and
a bounded smoothing ratio already suffice, even
with nonvanishing total collision excess.

For the other side of the estimate, two or more
smoothing reservoirs with nonprincipal squared
Fourier norms \(e_j\) give
\(\max_x|P U_J(x)-1|\le\prod_{j\in J}\sqrt{e_j}\)
by inversion and Hölder. An anchor Fourier factor
only decreases the bound. Here
\(e_j=P\sum_b\lambda_j(b)^2-1\), which is exact from
the coarse masses. A bound \(\epsilon<1\) on this error
gives \(\kappa_J\le(1+\epsilon)/(1-\epsilon)\).

One can also keep all \(m\ge2\) reservoirs as mixers.
Write \(K_i=P\sum_b\lambda_i(b)^2\) and suppose
\(PW(x)\ge\omega>0\). Counting-measure Young gives
\(\|V_t\|_\infty\le\prod_i\|g_{i,t}\|_{m/(m-1)}\).
Interpolate each factor between \(\ell^1\) and
\(\ell^2\), using \(\|g_{i,t}\|_1=E_i(t)\) and
\(\|g_{i,t}\|_2^2\le K_i/P\). This gives
\[
 P\|V_t\|_\infty
        \le\prod_i E_i(t)^{1-2/m}K_i^{1/m}.
\]
Thus for even \(m\ge4\), Hölder across the high
characters gives the sufficient bound
\[
  \omega^{-1/2}
      \prod_i K_i^{1/(2m)}
      \prod_i\left(\sum_{t\ne0}E_i(t)^{m/2-1}\right)^{1/m}<1 .
\]
This test uses the same marginal moments and a lower
bound on the full coarse convolution. It can be
evaluated alongside the bounds using smoothing subsets.

**Proposition (Mixed alias contraction at a matching valuation shell).**
Let \(q\) be a fair binary mask law on \(\mathbb Z/Q\mathbb Z\).
For its squared-mass coarse weighting,
\[
  \widehat g_t(k)=\frac1{P C(n)}
      \sum_{s\bmod P}\widehat q(t+M(s+k))
                        \overline{\widehat q(t+Ms)} .
\]
Indeed, for two independent masks \(X,X'\), summing
over \(s\) imposes \(X\equiv X'\pmod P\). The remaining
phase at that event is
\(e^{2\pi i(t(X-X')/Q+kX/P)}\).
At \(k=0\) this gives \(E(t)\).

There are two estimates on this mixed transform.
Write \(D_j=B_j-B'_j\) for the signed bits of the
two masks on the reservoir's sites. Given these bits,
the sites where \(D_j=0\) retain independent common fair
bits, while the other sites have fixed bits. Since
\(2X=\sum_j w_j+\sum_{j:D_j=0}(2B_j-1)w_j\) modulo
\(P\) on a coarse match, the high phase contributes
only a fixed unit conditional on the signed bits.
For an arbitrary subset \(I\) of sites, discard the
factors of modulus at most one on the complement.
Given the signed bits on \(I\), the complement's
difference law has its maximum at zero by Fourier
inversion, since all its Fourier coefficients are
nonnegative. Averaging over the signed bits on \(I\)
therefore proves
\[
 |\widehat g_t(k)|\le
 \min\!\left(E(t),\
   \frac{C_{\overline I}(n)}{C(n)}
        \prod_{j\in I}\frac{1+|\cos(\pi k w_j/P)|}{2}\right).
\]
The absolute cosine is unaffected by the choice of
\(2^{-1}\bmod P\), since \(p\) is odd. The first term
uses \(g_t\ge0\). This estimate targets coarse variation
in the fine numerator itself, without removing that
reservoir's high contribution from the product.

A relative bound without a collision-ratio loss holds
when exactly one site \(w\) has minimum valuation \(e\)
in the reservoir and \(k\) has order \(p^{e+1}\) in the
coarse group. Split \(s\bmod P\) into cycles of length
\(p\) generated by \(k\). All larger-valuation sites
annihilate \(k\), so their absolute factors are constant
on each cycle. For the remaining site let
\(f(a)=|\cos(\theta+\pi a u/p)|\), where
\(kw/P\equiv u/p\pmod1\), \(p\nmid u\). On the cycle,
\[
 \sum_a f(a)^2=p/2,\qquad
 \sum_a(f(a)^2-f(a+1)^2)^2=(p/2)\sin^2(\pi u/p).
\]
Use \(|f(a)^2-f(a+1)^2|\le2|f(a)-f(a+1)|\) to get
\[
 \sum_a f(a)f(a+1)\le
        \left(1-\tfrac18\sin^2(\pi u/p)\right)\sum_a f(a)^2.
\]
Taking absolute values in the alias sum and summing
the cycles gives this same factor between
\(|\widehat g_t(k)|\) and \(E(t)\), uniformly in \(t\)
and in the boundary. This contracts the first coarse
shell seen by that reservoir. At higher coarse
conductors the other factorial factors vary along the
cycle, and the bound no longer follows from a single
valuation layer.

**Proposition (Many common bits survive conditioning on a coarse collision).**
For a fair binary mask law on \(L\) sites in an odd
prime-power group, condition the pair of masks on
\(X\equiv X'\pmod P\). Write \(T\) for the set of sites
where their bits differ and \(C=C(n)\) for the original
coarse collision probability. Then every specified \(T\)
has conditional probability at most
\[
                        2^{-(L+|T|)/2}/\sqrt C
                              \ \le\ 2^{-|T|/2}.
\]
Unconditionally the support \(T\) has probability
\(2^{-L}\), and given \(T\) the signed bits on it are
independent fair signs. Let \(z_T\) be the probability
that their signed sum is zero modulo \(P\).
The probability that two independent sign sums agree
is the collision probability \(C_T\) of ordinary binary
masks on \(T\), since their sign sums are obtained by
doubling and translating those binary mask sums.
Thus \(z_T^2\le C_T\). Keeping equal bits off \(T\)
shows \(C\ge 2^{-(L-|T|)}C_T\), and keeping all bits
equal gives \(C\ge 2^{-L}\). Combining these inequalities
gives the claimed bound.

For \(0<\alpha<1/2\), the probability that at most
\(\alpha L\) sites agree is then at most
\[
 (L+1)2^{-\gamma_\alpha L},\qquad
             \gamma_\alpha=(1-\alpha)/2-H_2(\alpha),
\]
where \(H_2\) is the binary entropy. In particular
\(\gamma_\alpha>0\) at \(\alpha=0.08\).
More concretely, fix a coarse character \(k\) and
suppose only \(\theta L\) sites have
\(|\cos(\pi k w_j/P)|>\rho\), with
\(0\le\theta<\alpha\) and \(0<\rho<1\).
Conditional on the signed bits, the common bits give
the same cosine product as in the
[mixed alias estimate](#target-conditioned-complementary-fourier-mixing).
Splitting according to the number of agreement sites yields
\[
 |\widehat g_t(k)|\le (L+1)2^{-\gamma_\alpha L}
                                      +\rho^{(\alpha-\theta)L}.
\]
This holds uniformly in the high character \(t\), and
uses no bound on a ratio of coarse collision probabilities.
It gives contraction for those coarse characters with the
stated phase dispersion. Bounding the exceptional coarse
characters for the actual factorial products remains open.

A second consequence is useful when each site's phase
has a known moment. Put \(\rho_j=|\cos(\pi k w_j/P)|\)
and let \(u\ge1\). Jensen bounds the expected product
of \(\rho_j\) on agreement sites by the \(u\)-th root of
its \(u\)-th moment. The stated probability of a
particular difference support then gives
\[
 |\widehat g_t(k)|\le
 \left[\,\frac{2^{-L/2}}{\sqrt C}
            \prod_j(\rho_j^u+2^{-1/2})\,\right]^{1/u}.
\]
The prefactor inside the brackets is at most one by
the diagonal contribution to \(C\).
The product comes from summing over all subsets \(T\),
with \(\rho_j^u\) at a site outside \(T\) and
\(2^{-1/2}\) at a site inside \(T\).

The common-bit proof uses independent mask bits before
any fixed anchor-class restriction. For restriction to
\(b\equiv z\bmod K\), put \(q=P/K\) and
\(a_z=\sum_{b\equiv z\bmod K}\lambda(b)>0\).
The restricted coarse transform, after centering and
normalizing, is
\[
 \widehat g_{t\mid z}(k)=
     \frac{e^{-2\pi i k z/P}}{K a_z}
       \sum_{\xi\bmod K}e^{-2\pi i\xi z/K}
                                     \widehat g_t(k+\xi q).
\]
This follows by Fourier expansion of the anchor-class
indicator. It allows restriction after a bound on the
original mixed spectrum. Independence of the common
bits need not persist inside a fixed anchor class.

**Proposition (Phase dispersion on growing coarse conductor shells).**
Let a fair binary reservoir have \(L\) weights of
valuation at most \(D\), with at most \(L_0\) weights
of any one valuation. At coarse characters of order
\(p^\ell\), \(\ell>D\), choose the numerator \(a\)
uniformly among primitive residues modulo \(p^\ell\).
For \(0<\eta<1/2\) put
\[
 \mu=\frac{\lfloor 2\eta p\rfloor+1}{p-1},\qquad
 Y=\#\{j:\|a w_j/p^\ell\|\le\eta\}.
\]
For \(s>0\),
\[
 \Pr(Y\ge\theta L)
       \le \bigl(e^{-s\theta}(1-\mu+\mu e^s)\bigr)^{L/L_0}
                    \quad(\mu<\theta<1).
\]
Here \(\|x\|\) is distance to the nearest integer.

Expose the base-\(p\) digits of \(a\) from low to high.
At a site of valuation \(e\), its phase only uses
digits through \(\ell-e-1\). Given the earlier
digits, the newly exposed digit moves that phase
over a translated uniform \(p\)-point grid because
the normalized weight is a unit. The number of
points in the near-integer arc is at most
\(\lfloor2\eta p\rfloor+1\). At the first digit the
primitive restriction leaves \(p-1\) equally likely
choices, which explains the common bound \(\mu\).
For a layer with \(b\le L_0\) sites, its count \(Z\)
satisfies \(0\le Z\le b\) and conditional mean at most
\(\mu b\). Convexity on that interval bounds the
conditional exponential moment of \(Z/L_0\) by
\(1-\mu+\mu e^{sb/L_0}\). This is at most
\((1-\mu+\mu e^s)^{b/L_0}\) by concavity of
\(x\mapsto x^{b/L_0}\). Successive layers use distinct
new digits, so multiplication of the conditional
bounds and Markov's inequality give the result.
The argument also works after fixing any lower
primitive prefix short enough to precede every
valuation layer's newly exposed digit.

For the actual factorial windows \(W\le p^r\) at
\(p^r\mid N\), the valuations of the normalized
weights are at most \(D=J_p(W-1)\) and each
valuation occurs at most \(p\) times. Indeed the
valuations of the relative factors equal their
specialized values, and at least one of any \(p\)
successive factors is divisible by \(p\).
For \(p=257\), take
\(\eta=1/200\), \(\theta=7/100\), and \(s=\log 4\).
The fraction of exceptions on each coarse shell
\(\ell>D\) is at most \(e^{-L/(20L_0)}\):
use \(\mu=3/256\), \(\log(1+3\mu)\le3\mu\) and
\(\log 4>4/3\).
For every other character the common-bit estimate with
\(\alpha=2/25\) and \(\rho=\cos(\pi/200)\) gives,
for \(L\ge1024\),
\[
                      |\widehat g_t(k)|\le 2 e^{-10^{-6}L}
                           \qquad\text{for all high }t.
\]
For these constants \(H_2(2/25)<21/50\) by direct
comparison of the defining rational powers.
Thus \(\gamma_\alpha>1/25\) and the first term
is at most \(2^{-L/50}\) for \(L\ge1024\).
For the second, \(\cos x\le e^{-x^2/2}\).

The same digit argument gives a stronger bound on
shells \(\ell>D+1\) at 257. Every layer then uses a
noninitial digit, so each site's conditional mean of
\(\rho_j^{20}\) equals
\(\mu_{20}=\binom{20}{10}/2^{20}\) exactly. This is
the constant term of \(\cos^{20}\) on the \(257\)-point
grid. Its other Fourier degrees are smaller than 257.
Apply the same conditional moment argument to the
sum of \(\rho_j^{20}\) in each layer. With
\(s=\log(6/5)\), the fraction of characters with mean
above \(1/5\) is at most \(e^{-\gamma L/L_0}\), where
\(\gamma=\tfrac15\log(6/5)-\log(1+\mu_{20}/5)>0\);
the strict inequality follows by taking fifth powers.
For all other characters, the common-bit moment
bound and AM–GM give
\[
 |\widehat g_t(k)|\le
         (2^{-1/2}+1/5)^{L/20}< e^{-0.0048 L}
                               \qquad\text{for all high }t .
\]
This estimate has no minimum-size requirement on \(L\).
The exponent follows, for example, by using
\(\log(1-x)\le-x-x^2/2\) at
\(x=1-2^{-1/2}-1/5\).

This controls exponentially many actual growing-conductor
characters in relative measure uniformly at the boundary.
An individual shell can still contain exponentially many
exceptions in absolute count. At large \(\ell\) the
first \(\ell-D-1\) frequency digits are free in the proof.
For example, the surrogate \(w_j=p^{e_j}\) with the
same valuations has all phases in the near-integer arc
whenever the primitive numerator satisfies
\(0<a\le\eta p^{\ell-D}\). This gives
\(\Omega_{p,\eta}(p^{\ell-D})\) exceptions as
\(\ell-D\) grows. A sufficiently strong weighted estimate
must use information beyond these valuation offsets.
The subset-sum lower bound in [Griggs, Corollary 2](https://arxiv.org/pdf/math/9304211)
assumes at least \(q-1\) reduced-residue weights modulo
\(q\). In the growing shells here the modulus is exponential
in the window length.

**Proposition (Exact complementary Fourier calibrations at 101 and 257).**
The
[conditional checker](verify_erdos404_complementary_fourier.py)
bounds the Fourier error using rational moments and
rounds each positive root upwards on a \(10^{-12}\)
grid by integer comparison. At coarse order at most
257 it uses exact cyclic convolution of the squared
coarse masses. At larger orders it uses the squared
coarse Fourier norms to bound the smoothing ratios.
The checker searches the smoothing subset separately
on each high conductor. The whole-group bound uses
one smoothing subset at a given boundary.

The one-layer checks at 101 use the original alternating
allocations and \(w_j=\prod_{k=1}^j(k-p)\bmod p^3\).
The [counts exporter](verify_erdos404_conditional_averaging.cpp)
is shared with the collision replay. Its companion
[histogram checker](verify_erdos404_fourier_histograms.cpp)
uses direct pairs for sparse rows and exact packed
integer multiplication for dense rows. The packing
base \(2^{64}\) exceeds the square of the number of
masks in each row. Folding the product coefficients
gives cyclic autocorrelations.

For the full two-layer allocations at 257, the same
[affine partial-anchor checker](verify_erdos404_candidate_prime_two_layers.cpp)
enumerates all masks in the zero anchor classes.
At absolute coarse precision \(p^r\) there is one
affine high digit. Accumulating pairs within each
coarse label gives a table of high differences
\(d_0+u d_1\bmod p\), including multiplicities.
Each of the \(p\) evaluations gives the exact
histogram used for the moment bounds. A separate
literal parameter sample at \(r=5,u=1\) uses the
earlier coarse cutoff \(p^4\) and two high digits.
The sparse and dense truncated examples from the
conditional-averaging comparison use two valuation
layers at boundaries divisible by \(p^9\), evaluated
only modulo \(p^4\) including their anchor cut.

| Case | Coarse order after anchors | High order | Boundary scope | Whole-group error bound | Shell-adaptive error bound |
|:---|---:|---:|:---|---:|---:|
| 101, four \(19\)-site reservoirs | 101 | 10,201 | Depth three | 0.105326232447 | 0.104909366277 |
| 101, sites \(18,18,19,19\) | 101 | 10,201 | Depth three | 0.159561955773 | 0.159240812692 |
| 257, ten \(23\)-site reservoirs | 257 | 66,049 | Truncated | 0.152047235368 | 0.152014433597 |
| 257, ten \(30\)-site reservoirs | 257 | 66,049 | Truncated | 0.000002430799 | 0.000002418748 |
| 257, ten \(37\)-site reservoirs | 66,049 | 257 | All depth-four parameters | 0.000260615159 | 0.000260615159 |
| 257, ten \(45\)-site reservoirs | 66,049 | 257 | All depth-five parameters | 0.000264127349 | 0.000264127349 |
| 257, ten \(45\)-site reservoirs | 257 | 66,049 | Depth five at \(u=1\) | 0.000000135989 | 0.000000135985 |

The decimals round exact rational upper bounds for display.
The sparse truncated split passes even though the
sum of all ten maximum individual fibre sizes is only
1,582. The density criterion cannot certify that split.
Its largest normalized collision excess is over 910.
The direct frequency-adaptive sums at 101 are about
0.003079324 and 0.005712813, from an optional
floating-point diagnostic. The coverage certificates
use only the exact moment bounds. With all reservoirs
in the Young bound, the sparse 257 run gives an exact
upper bound below 0.013501. The same test does not
pass for the four-reservoir layouts at 101.

Use GCC 13.3.0, libgmp 6.3.0 and Python 3.12.3.
The optional FFT diagnostic uses NumPy 1.26.4.

~~~sh
src=research/factorial
g++ -std=c++20 -O3 -Wall -Wextra "$src/verify_erdos404_conditional_averaging.cpp" \
  -o .scratch/verify_erdos404_conditional_averaging
g++ -std=c++20 -O3 -Wall -Wextra "$src/verify_erdos404_fourier_histograms.cpp" \
  -lgmpxx -lgmp -o .scratch/verify_erdos404_fourier_histograms
g++ -std=c++20 -O3 -march=native -Wall -Wextra "$src/verify_erdos404_candidate_prime_two_layers.cpp" \
  -o .scratch/verify_erdos404_candidate_prime_two_layers
for case in 101-one 101-short 257-affine-4 257-affine-5; do
  python3 "$src/verify_erdos404_complementary_fourier.py" "$case" --require
done
for case in 257-two-sparse 257-two-anchor 257-affine-5-sample; do
  python3 "$src/verify_erdos404_complementary_fourier.py" "$case" --mixers 6 --require
done
~~~

**Proposition (Exact frequency-by-frequency lifting beyond the moment test).**
The
[certified cyclic transform](erdos404_certified_cyclic_fourier.py)
bounds every \(E_i(t)\) by exact integer arithmetic.
For odd \(M\), let \(c_v=\exp(2\pi i v^2 2^{-1}/M)\),
where \(2^{-1}\) is taken modulo \(M\).
Then
\[
  \widehat H(t)=c_t\sum_d H(d)c_d\overline{c_{t-d}} .
\]
This follows from \(t^2+d^2-(t-d)^2=2td\).
The convolution is cyclic and its real and imaginary
parts can be computed by three signed integer
convolutions. To pack a signed convolution, add
constants to make both arrays nonnegative and
subtract the resulting constant correction.

The routine encloses \(\pi\) using Machin's identity
and alternating rational series. It approximates the
primitive root using rational Taylor polynomials and
checks the error before rounding to the \(2^{-80}\)
grid. Its complex error on that grid is at most
\(3/2^{80}\). Successive powers are rounded to the
same grid. For at most \(2^{20}\) steps, their
errors are at most \(8M/2^{80}\): the error at
each step increases by a factor at most
\(1+3/2^{80}\) and an additive error at most
\(4/2^{80}\). Rounding the chirp to the coarser
grid of denominator \(L=2^{36}\) gives error at
most \(2/L\). Replacing all three chirp factors in
the formula has absolute error at most
\((7/L)\sum_d H(d)\), since \((1+2/L)^3-1<7/L\).
After dividing by the total mass, adding \(7/L\)
to the computed real part bounds the nonnegative
\(E_i(t)\) above.

At each conjugate frequency pair the checker tries
the smoothing subsets with the largest usable mixer
count and rounds the square-root bound upwards by
integer comparison. The exact frequency-adaptive
bounds at 101 are below 0.003079344 and 0.005712837.
At 257, a two-layer truncated split with only 20
sites per reservoir has shell-adaptive moment bound
above 1.55, and the sum of its individual maximum
fibre sizes is 332. The certified direct bound is
less than 0.088792196. The exact frequency test
therefore proves coverage for this allocation at
the checked precision \(p^4\), including the anchor
cut. These are bounds on the same squared-mass
mask laws as in the other calibrations.

~~~sh
python3 research/factorial/verify_erdos404_complementary_fourier.py \
  257-two-20 --certify-frequency --require
~~~

## Resource bounds and other calibrations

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

**Proposition (Exact conditional-averaging calibrations).**
The
[mask counts checker](verify_erdos404_conditional_averaging.cpp)
uses the actual factors \(N-W+j\). In one layer at depth
three the weights are \(\prod_{k=1}^j(k-p)\bmod p^3\).
It assigns alternate free slots to the specified reservoirs
after excluding the ordinary anchors. A shortened reservoir
drops its own final slot. In wider windows the numbered
slots are spread across the available layers by
\(s\mapsto\lfloor s(\#\text{free}-1)/(\#\text{slots}-1)\rfloor\).
The checker enumerates binary masks in Gray order. For the
zero anchor class it first enumerates masks on sites with
unit weights and then adds the divisible weights by exact
cyclic convolution on the normalized quotient.

The [integer convolution replay](verify_erdos404_conditional_averaging.py)
builds prefix and suffix products of the \(A_i\). It packs
coefficients in a power-of-two base larger than the total
linear convolution mass, multiplies the integers, and
folds the coefficients cyclically. It compares all
scores to the sharp threshold by cross-multiplication.
The decimals below are displays of the exact results.

| Prime | Layers | Sites per reservoir | Coarse order | High order | Minimum score | Maximum leave-one-out relative error |
|---:|---:|:---|---:|---:|---:|---:|
| 101 | 1 | \(4\times19\) | \(p\) | \(p^2\) | 1.37512924 | \(3.45421\times10^{-7}\) |
| 101 | 1 | \(18,18,19,19\) | \(p\) | \(p^2\) | 1.09900745 | \(4.20614\times10^{-7}\) |
| 257 | 1 | \(10\times21\) | \(p\) | \(p^2\) | 1.09639653 | \(3.27633\times10^{-39}\) |
| 257 | 1 | \(20,9\times21\) | \(p\) | \(p^2\) | 1.04341341 | \(3.30316\times10^{-39}\) |
| 101 | 2 | \(4\times26\) | \(p^2\) | \(p^2\) | 1.60175234 | \(2.17098\times10^{-4}\) |
| 41 | 3 | \(4\times23\) | \(p^2\) | \(p^2\) | 3.07688907 | \(1.25714\times10^{-3}\) |
| 41 | 3 | \(4\times26\) | \(p^2\) | \(p^3\) | 1.49451252 | \(1.34141\times10^{-4}\) |
| 257 | 2 | \(10\times21\) | \(p\) | \(p^2\) | 1.28706062 | \(1.40094\times10^{-14}\) |
| 257 | 2 | \(10\times23\), anchor cut \(p\) | \(p\) | \(p^2\) | 0.02025612 | \(1.77627\times10^{-23}\) |
| 257 | 2 | \(10\times30\), anchor cut \(p\) | \(p\) | \(p^2\) | 2.03959440 | \(7.07023\times10^{-38}\) |
| 257 | 2 | \(10\times30\), anchor cut \(p\) | \(p^2\) | \(p\) | 2.07179842 | \(1.92358\times10^{-30}\) |
| 257 | 2 | \(16\times30\), anchor cut \(p\) | \(p\) | \(p^2\) | 3.20757672 | \(3.31802\times10^{-65}\) |

The shortened allocations have largest \(M R_i\) equal
to approximately \(4.74798\) and \(16.99397\), above
their respective symmetric thresholds. The averaged
scores still pass at every target. With 23 sites per
reservoir at 257, the coarse law is extremely flat and
the fine score fails at all 257 targets. The sum of the
ten individual maximum fibre sizes is 1,582, so even
the direct density criterion cannot certify this split.
The 30-site allocations pass with the leave-one-out
relaxation. The sixteen-reservoir run uses 480 of the
496 nonanchor sites and passes the higher threshold
of \(271/257\). The two-layer row for 101 uses \(N=101^3\).
The three-layer rows use \(N=2\cdot41^3\).
The two-layer rows for 257 apply uniformly to boundaries
divisible by \(257^9\) at the displayed truncated
precisions. Their checks use at most absolute precision
\(257^4\), including the anchor cut.

Use GCC 13.3.0 and Python 3.12.3 from the repository root.

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra \
  research/factorial/verify_erdos404_conditional_averaging.cpp \
  -o .scratch/verify_erdos404_conditional_averaging
python3 research/factorial/verify_erdos404_conditional_averaging.py \
  .scratch/verify_erdos404_conditional_averaging all
~~~

**Proposition (Uniform two-layer calibration with a partial coarse prefix at 101).**
At \(p=101\) and every \(N=p^5u\), the 202-term window
covers modulo \(p^6\) using a 24-site prefix and four
39-site reservoirs. The prefix covers only the anchor
cut \(p^3\). Offsets 24 through 31 are unused. The
reservoirs start at offset 32 and use interleaved sites.
The zero anchor class in each contains respectively
534,225, 565,335, 535,621 and 538,114 masks. The lower
guard is independent of \(u\). Modulo \(p^6\) the
evaluation is exactly affine in \(u\bmod p\).

Within those anchor classes, for all \(p\) coarse labels
in the normalized quotient of order \(p\) and all \(p\)
boundary classes, the minimum high support sizes are
3,983, 4,108, 3,904 and 3,965. Their sum 15,960 exceeds
the sharp density threshold 10,504. Each coarse label
in each reservoir also passes \(p^2 c_b<404/103\).
The checker additionally computes the coarse spectra of
the original mask laws in the anchor classes. Their
nonprincipal second moments are all below \(1/100\),
and their nonprincipal fourth moments are all below
\(10^{-6}\). Thus this experiment has simultaneous
coarse and high coverage using the same fixed anchor
classes, with no reservoir assigned the whole coarse
target. The spectra here are for the unweighted coarse
laws; the exact squared-mass averaging results are in
the preceding table.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_candidate_prime_two_layers.cpp \
  -o .scratch/verify_erdos404_candidate_prime_two_layers
.scratch/verify_erdos404_candidate_prime_two_layers --anchor-good
~~~

**Proposition (Uniform target averaging above partial anchors at 257).**
In the \(2p\)-term window at \(p=257\), ten disjoint
reservoirs with fixed zero anchor classes cover above
a partial anchor prefix at every boundary of depth four
or five. The case \(r=4\) uses the first 20 sites for
anchors covering modulo \(p^2\) and ten interleaved
37-site reservoirs starting at offset 29. The case
\(r=5\) uses the first 29 sites for anchors covering
modulo \(p^3\) and ten 45-site reservoirs starting at
offset 37. The normalized full precision is \(p^{r+1}\).
There is no full coarse prefix.

The exact replay uses meet-in-the-middle to enumerate
the zero anchor class. Evaluation is affine in
\(u=N/p^r\bmod p\) at full precision. In a row
of fixed constant residue through precision \(p^r\),
each point contributes a line \(y+uB\) for the final
digit. Identical lines of combined multiplicity \(n\)
contribute \(n^2\) to the collision total at every \(u\).
Distinct parallel lines never meet. Two lines of
different slopes meet at exactly one \(u\), adding twice
the product of their multiplicities to that collision
count. This calculates every fine collision exactly
while keeping all coarse masses fixed.

For each reservoir the replay verifies \(M R_i<19/2\)
and a nonprincipal squared Fourier norm less than \(1/4\)
for its squared-mass coarse law in the selected anchor
class. The weighted-surplus proof therefore uses
\(u_i>2/19\). By Hölder the full and leave-one-out
Fourier scores are less than \(2^{-10}\) and \(2^{-9}\),
respectively. The exact inequality
\[
           \frac{20}{19}(1-2^{-9})
                  > \frac{265}{257}(1+2^{-10})
\]
gives full coverage simultaneously in every boundary
class and at every coarse target.

| Depth | Anchor cut | Absolute coarse cut | Largest \(M R_i\) | Largest squared coarse Fourier norm | Minimum individually good coarse labels |
|---:|:---:|:---:|---:|---:|---:|
| 4 | \(p^2\) | \(p^3\) | 9.34464685 | 0.001143887 | 256/257 |
| 5 | \(p^3\) | \(p^4\) | 9.29928951 | 0.000557115 | 257/257 |
| 5 | \(p^3\) | \(p^5\) | 9.00708453 | 0.128515129 | 38,674/66,049 |

The good label diagnostic uses the symmetric individual
cut \(M c_b<2570/265\). In the last row, the worst
counts over the parameter in the ten reservoirs range
from 38,674 to 40,671 out of 66,049 labels. The
averaged inequality succeeds with substantial sets
of labels outside the individual cut.

~~~sh
.scratch/verify_erdos404_candidate_prime_two_layers --anchor-surplus
~~~

**Proposition (Uniform six-digit one-layer lifts at 101 and 257).**
For \(p=101,257\) the last \(p\) factorials before each
positive boundary divisible by \(p^6\) cover modulo \(p^6\)
in units of \((N-p)!\). The
[large-prime checker](verify_erdos404_large_prime_blocks.cpp)
uses the actual negative-specialized coefficients
\(\prod_{k=1}^j(k-p)\) modulo the tested power, which
transfer to boundaries divisible by that power. Reducing this cover gives the tests at jumps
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

**Theorem (Uniform ten-digit lifts in two factorial layers at 257).**
For \(p=257\), \(r\in\{9,10\}\) and every positive
\(N\) divisible by \(p^r\), the 514-term window supplies
all residues modulo \(p^{r+1}\) in units of \((N-514)!\).
Write \(F_j(X)=\prod_{k=1}^j(X-514+k)\).
The first layer has nine disjoint ordinary anchors
covering modulo \(p\). The normalization multiplier into
the last layer is \(F_p(N)\), with \(v_p(F_p(N))=1\)
since its factors contain exactly one multiple of \(p\),
namely \(N-p\). The last 257 sites use the eight-digit
one-layer cover. After the anchors, any target modulo
\(p^9\) can be reached by that suffix, because
\(F_p(N)/p\) is a unit.

An early menu on the first 224 nonanchor sites of the
first layer contains a mask with normalized value
\(p^9 z\bmod p^{r+1}\) for each \(0\le z<p^{r-8}\).
It avoids the anchors and the entire suffix.
For each mask polynomial \(P_I(X)=\sum_{j\in I}F_j(X)\),
the [direct arithmetic checker](verify_erdos404_prime257_width514_catalogue.py)
evaluates both \(P_I(0)\) and \(P_I(p^r)\), using
integer factorial quotients and direct products,
respectively. Both values equal the specified residue.
Since \(2r\ge r+1\), the Taylor expansion is affine at
this precision and the equality at \(p^r\) means
\(p\mid P_I'(0)\). Hence the early shifts work at
every \(p^r u\), including multiples of higher powers.

The [catalogue generator](generate_erdos404_prime257_width514_catalogue.cpp)
uses sixteen 14-site lists with nested constant guards.
It finds all 257 depth-nine shifts after 1,920 root
matches. At depth ten it uses 14 complementary internal
classes modulo \(p^6\), selected from the same cached
parent lists. After 823,803 root matches it has all
66,049 high shifts. The masks in
[depth nine](erdos404_prime257_width514_depth9_masks.txt.xz)
and [depth ten](erdos404_prime257_width514_depth10_masks.txt.xz)
are alternative menus on the same early sites. The
depth-ten generation took about 52 seconds and
4.8 GiB with GCC 13.3.0. The direct checker needs
only the retained masks.

~~~sh
python3 research/factorial/verify_erdos404_prime257_width514_catalogue.py
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime257_width514_catalogue.cpp \
  -o .scratch/generate_erdos404_prime257_width514_catalogue
.scratch/generate_erdos404_prime257_width514_catalogue 9 7000000 1 > .scratch/p257-width514-r9.txt
.scratch/generate_erdos404_prime257_width514_catalogue 10 17000000 20 > .scratch/p257-width514-r10.txt
~~~

For actual jumps up to eight, use the one-layer covers.
The two-layer covers handle every jump of size nine or
ten. At the first jump of size eleven, \(N=p^{11}\),
the same depth-ten cover gives precision \(J_p(N)-1\).
The prefix induction starts with the verified residues
before \(N=p\) using only indices at least two. After
selecting the residue \(-1\) and adding \(1!\), it gives
\[
  f(1,257)\ge J_{257}(257^{11})-1
          =1{,}261{,}898{,}404{,}749{,}972{,}064{,}253{,}706.
\]

**Theorem (Uniform depth-eleven lifting in three factorial layers at 257).**
For \(p=257\) and every positive \(N\) divisible by
\(p^{11}\), the 771-term window covers modulo
\(p^{13}\) in units of \((N-771)!\).
The trailing 514 terms reuse the uniform
depth-nine cover modulo \(p^{10}\) in their own
normalization. The embedding multiplier \(F_p(N)\)
has valuation one since its only \(p\)-multiple
factor is \(N-2p\). One ordinary anchor set in the
first layer covers modulo \(p\). Together they
supply any residue modulo \(p^{11}\).

The remaining first-layer sites give masks whose
constants \(a_I=P_I(0)\) vanish modulo \(p^{11}\).
Since the evaluation at \(N=p^{11}u\) is affine
modulo \(p^{13}\), the high catalogue is
\[
           a_I/p^{11}+u P_I'(0)\pmod{p^2}.
\]
The [interval-join generator](generate_erdos404_prime257_width771_catalogue.cpp)
finds 2,008,871 masks. The
[direct arithmetic replay](verify_erdos404_prime257_width771_catalogue.cpp)
evaluates products at \(0\) and \(p^{11}\), checks
that the early masks avoid the anchors and that
their constants preserve the cut, and obtains
2,008,376 distinct affine points. For \(u=u_0+p u_1\)
it buckets by the constant low evaluated digit
and by the slope modulo \(p\). It rotates the
high-digit support in each bucket and verifies
all 4,362,470,401 parameter–target pairs, including
the class \(u=0\). The early masks and the suffix
occupy disjoint sites.

Use GCC 13.3.0 with OpenMP. The deterministic
generated file is about 127 MiB and has SHA-256
730a26cd6490275de21b17b6d8cff330f07b347ef79baa9768e48c53ac13be46.
Generation took about 3 minutes 17 seconds and
18 GiB of peak memory in the recorded run.

~~~sh
src=research/factorial
for action in generate verify; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/${action}_erdos404_prime257_width771_catalogue.cpp" \
    -o ".scratch/${action}_erdos404_prime257_width771_catalogue"
done
.scratch/generate_erdos404_prime257_width771_catalogue > .scratch/p257_width771_interval_masks.txt
.scratch/verify_erdos404_prime257_width771_catalogue < .scratch/p257_width771_interval_masks.txt
~~~

Together with the previous smaller jumps and the
partial depth-eleven cover at the first depth-twelve
boundary, this gives
\[
                    f(1,257)\ge J_{257}(257^{12})-1
                      =324{,}307{,}890{,}020{,}742{,}820{,}513{,}202{,}699 .
\]

**Proposition (Depth-twelve lifting at the first prime-257 boundaries).**
In the same 771-term window, the depth-eight suffix
and two ordinary anchor sets cover modulo \(p^{10}\).
The suffix multiplier \(F_{2p}(N)\) has valuation two
and the anchors cover modulo \(p^2\). Use the
depth-eleven early masks and the depth-ten upper menu
from the 514-term construction on disjoint sites.

At \(N=p^{12}u\), the early masks preserve the
cutoff \(p^{11}\) and have upper values
\(A+p u B\bmod p^3\), where \(A=a_I/p^{11}\).
The embedded middle masks preserve \(p^{10}\)
and their derivatives are zero modulo \(p^2\).
Their contributions are therefore static modulo
\(p^{14}\). The
[CPU checker](verify_erdos404_prime257_width771_depth12.cpp)
checks both guards by direct evaluations at \(0\)
and \(p^{12}\). It checks the anchor cover and
disjointness as well. If the required residue above
\(p^{10}\) has low digit \(z\), only middle shifts
with low digit \(z\) can be used. Their quotients
and the evaluated early values must sum to the
entire group of order \(p^3\). The replay unions
bitset shifts and checks the remaining holes.

The exact replay passes all parameter classes
\(0\le u\le257\) with 2,008,870 distinct early
points and 66,049 distinct middle points.
It includes every positive depth-twelve boundary
before \(N=p^{13}\). At \(N=p^{13}\) the same
verified parameter \(u=p\) gives the truncation
one digit below \(J_p(N)\). Hence
\[
  f(1,257)\ge J_{257}(257^{13})-1
               =83{,}347{,}127{,}735{,}330{,}904{,}871{,}893{,}093{,}900.
\]
The complete parameter replay below gives uniformity
at depth twelve.

The replay covers 1,125,517,363,458 parameter–target
pairs. Use the generated early input above and the
retained compressed middle masks.

~~~sh
src=research/factorial
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$src/verify_erdos404_prime257_width771_depth12.cpp" \
  -o .scratch/verify_erdos404_prime257_width771_depth12
xz -dc "$src/erdos404_prime257_width514_depth10_masks.txt.xz" \
  > .scratch/p257_width514_depth10_masks.txt
.scratch/verify_erdos404_prime257_width771_depth12 \
  .scratch/p257_width771_interval_masks.txt .scratch/p257_width514_depth10_masks.txt 0 258
~~~

The same [GPU replay](verify_erdos404_prime257_width771_depth12_gpu.py)
uses the verified affine point dump and an
[integer CUDA kernel](verify_erdos404_prime257_width771_depth12.cu).
On a 5080 with driver 617.42 and NVRTC 12.9 it
also passes the initial parameter range. As a
negative control, keeping only the first 32,896
middle masks makes both CPU and GPU find 1,158
holes at \(u=73\), and 1,154 at \(u=66048\).
The full point dump has SHA-256
b6e764030943c39c24240ea16fc19eda3f4e4ccb6e95aef8d0f638aa4ff7cfe1.

~~~sh
.scratch/verify_erdos404_prime257_width771_depth12 \
  .scratch/p257_width771_interval_masks.txt .scratch/p257_width514_depth10_masks.txt \
  --dump > .scratch/p257_width771_points.bin
python3 research/factorial/verify_erdos404_prime257_width771_depth12_gpu.py \
  .scratch/p257_width771_points.bin 0 258 \
  --nvrtc "$nvrtc_library" --architecture sm_120
~~~

**Theorem (Uniform depth-twelve lifting in three factorial layers at 257).**
Enlarging the middle menu by 20 masks gives
coverage modulo \(p^{14}\) in the 771-term window
at every positive boundary divisible by \(p^{12}\).
The complete integer GPU replay of the original
two menus checks all \(p^2=66{,}049\) effective
boundary classes and all \(p^4\) high targets per
class. It finds exactly 20 holes among
288,136,807,515,649 parameter–target pairs, one at
each of 20 distinct parameters.

The [retained middle additions](erdos404_prime257_width771_depth12_repairs.txt)
are legal masks on the same middle sites.
The CPU checker verifies their anchor exclusion,
constant guard and derivative guard together with
the old menu. It finds zero holes in the 20
exceptional parameters, checking all 87,249,408,020
pairs there. Adding masks preserves every
representation outside that list. This establishes
the uniform lift, including \(u=0\).

The [replay record](erdos404_prime257_width771_depth12_gpu_receipt.txt)
pins the original generated input and CUDA device
binary. The full scan used an equivalent host with
the same integer operations. Its compiled kernel
equals the retained kernel compiled with the stated
flags. The kernel duplicates the cyclic early
bitset, unions slices for each middle shift and
counts uncovered bits in a 64-bit counter.

For replay, run the GPU command above with limits
\(\texttt{0 66049}\) on the original point dump.
Then enlarge the original middle file and check the
exceptional parameters on the CPU.

~~~sh
cat .scratch/p257_width514_depth10_masks.txt \
  research/factorial/erdos404_prime257_width771_depth12_repairs.txt \
  > .scratch/p257_width771_middle_augmented.txt
for u in 1655 7029 7637 10281 14268 18535 19879 19996 20430 29672 29862 30247 35489 36489 39180 43585 46214 49491 54921 63944; do
  .scratch/verify_erdos404_prime257_width771_depth12 \
    .scratch/p257_width771_interval_masks.txt \
    .scratch/p257_width771_middle_augmented.txt "$u" "$((u+1))" || exit 1
done
~~~

The independently checked
[exact coordinates and repairs](erdos404_prime257_width771_depth12_holes.tsv)
give each original omitted pair \((u,z+p q)\), where
\(z+p q\) is the high residue after subtracting the
chosen lower representative and dividing by \(p^{10}\).
The [independent product replay](verify_erdos404_prime257_width771_depth12_repairs.py)
recomputes the factorial coefficients and slot exclusions, then
finds the unique omitted target in its projected row and checks
the listed new middle shift and early partner. It verifies all
2,008,871 early masks and the original and additional middle masks,
then reconstructs the exact augmented affine point dump.
The retained GPU checker replayed that augmented input over
all 66,049 parameters and found zero holes among
288,136,807,515,649 parameter–target pairs.

~~~sh
src=research/factorial
.scratch/verify_erdos404_prime257_width771_depth12 \
  .scratch/p257_width771_interval_masks.txt .scratch/p257_width771_middle_augmented.txt \
  --dump > .scratch/p257_width771_augmented_points.bin
python3 "$src/verify_erdos404_prime257_width771_depth12_repairs.py" \
  .scratch/p257_width771_interval_masks.txt --points .scratch/p257_width771_augmented_points.bin
python3 "$src/verify_erdos404_prime257_width771_depth12_gpu.py" \
  .scratch/p257_width771_augmented_points.bin 0 66049 \
  --nvrtc "$nvrtc_library" --architecture sm_120
~~~

**Theorem (Uniform depth-thirteen lifting in four factorial layers at 257).**
Put \(p=257\). For every positive \(N\) divisible by \(p^{13}\),
the 1028-term window covers modulo \(p^{16}\) in units of
\((N-1028)!\). The construction combines one complete projected
fibre in the trailing 771 terms with a disjoint two-digit palette.

In the 771-term normalization, the depth-eight terminal cover
and two ordinary anchor sets cover modulo \(p^{10}\), as in the
depth-twelve construction. Put \(N=p^{13}u\). For each early mask
let \(a_E=P_E(0)\) and \(b_E=P_E'(0)\), and let \(a_M,b_M\) have
the corresponding meaning for each middle mask, with the middle
sites already embedded in the 771-term window. The
[direct arithmetic checker](verify_erdos404_prime257_depth13_inputs.py)
evaluates the factorial products at \(0\) and \(p^{13}\)
modulo \(p^{15}\). It verifies all anchor exclusions,
\(p^{11}\mid a_E,a_M\), and \(p\mid b_M\).
Since \(2\cdot13\ge15\), evaluation is exactly affine.
After division by \(p^{11}\), the two contributions modulo
\(p^4\) have the forms
\[
           a_E/p^{11}+p^2 u b_E,\qquad
           a_M/p^{11}+p^3 u(b_M/p).
\]
The lower two digits of this sum are independent of \(u\). For
a row \(x\bmod p^2\), combine masks with compatible lower digits.
Carry into the upper two digits is included in the intercept.
The resulting row catalogue is affine modulo \(p^2\) in \(u\).

The [fibre replay](verify_erdos404_prime257_depth13_fibre.cpp)
checks every row \(x\equiv0\bmod p\) and all \(p^2=66{,}049\)
parameters, including \(u=0\). There are \(p^2\) target values in
each row for every parameter. The 2,008,871 archived early masks
and 59,228 new middle masks leave three holes at coordinates
\((x,u,\mathrm{target})\)
\[
       (7196,50837,28721),\quad (47802,52642,54182),
                       \quad (48830,64191,41840).
\]
The [three additional middle masks](erdos404_prime257_width771_depth13_middle_repairs.txt)
repair them. The augmented replay covers all
\(p^5=1{,}121{,}154{,}893{,}057\) pairs.
Thus, above the \(p^{10}\) cutoff, the primary contains the
entire zero class modulo \(p^2\) in the group of order \(p^5\).
The full trailing three-layer construction may realize any target
modulo \(p^{10}\) independently of the primary choice.

Embed the trailing 771 sites in the four-layer window. The
embedding multiplier \(F_p(N)\) has valuation one, and the nine
new ordinary anchors cover the remaining first digit. They and the
suffix anchors and terminal cover therefore account for every target
modulo \(p^{11}\) in the four-layer normalization. Above that
cutoff, the embedding multiplies the primary by a unit and
therefore preserves its complete zero fibre. The
[outer palette generator](generate_erdos404_prime257_width1028_depth13_palette.cpp)
finds 66,049 masks in the new first layer that avoid those anchors,
vanish modulo \(p^{11}\), and realize all projected shifts modulo
\(p^2\) after division by \(p^{11}\). The arithmetic checker
verifies this at zero modulo \(p^{13}\), which suffices because
\(p^{13}\mid N\). For a required upper residue, use the outer
palette to match its projected class and the primary fibre
to match the remaining three digits. This leaves all lower
digits unchanged and uses disjoint sites.

The [middle generator](generate_erdos404_prime257_width771_depth13_middle.cpp)
uses the width-514 join with the final derivative constraint
removed, emitting masks whose projected class is zero. Only the
first batch and the retained repairs are needed. Reuse the
generated depth-eleven early archive from above.

~~~sh
src=research/factorial
for task in generate_erdos404_prime257_width771_depth13_middle \
            generate_erdos404_prime257_width1028_depth13_palette \
            verify_erdos404_prime257_depth13_fibre; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/$task.cpp" -o ".scratch/$task"
done
.scratch/generate_erdos404_prime257_width771_depth13_middle \
  17000000 1 --witness > .scratch/p257_width771_r13_middle_base.txt
cat .scratch/p257_width771_r13_middle_base.txt \
  "$src/erdos404_prime257_width771_depth13_middle_repairs.txt" \
  > .scratch/p257_width771_r13_middle_final.txt
.scratch/generate_erdos404_prime257_width1028_depth13_palette \
  > .scratch/p257_width1028_r13_palette.txt
python3 "$src/verify_erdos404_prime257_depth13_inputs.py" early \
  .scratch/p257_width771_interval_masks.txt .scratch/p257_width771_r13_early.bin
python3 "$src/verify_erdos404_prime257_depth13_inputs.py" middle \
  .scratch/p257_width771_r13_middle_final.txt .scratch/p257_width771_r13_middle_final_points.bin
python3 "$src/verify_erdos404_prime257_depth13_inputs.py" palette \
  .scratch/p257_width1028_r13_palette.txt
.scratch/verify_erdos404_prime257_depth13_fibre \
  .scratch/p257_width771_r13_early.bin .scratch/p257_width771_r13_middle_final_points.bin
~~~

The replay uses GCC 13.3.0 with OpenMP and CPython 3.12.3.
The full replay from retained sources completed with zero holes.
The coverage stage took 4 minutes 22 seconds with about 94 MiB
resident memory in the recorded run.
The generated files and decoded inputs have the following SHA-256 digests.

| Input | SHA-256 |
|---|---|
| Early mask archive | 730a26cd6490275de21b17b6d8cff330f07b347ef79baa9768e48c53ac13be46 |
| First middle batch, 59,228 projected witnesses | 52e28e09fe786525de0f2f4cbf3645dfc97ef699625f5aadb970a97e1b9b84f9 |
| Augmented middle masks | f07ef0df77aa1fd1dff4effc32a180d51802d093ea06bc6689b7e4232a2fe2aa |
| Outer palette | 95d87393ad1ba614a120c2b5a5dc20c276052cfe8d15d8cdb8025563959dc32c |
| Decoded early affine points | 669ae1132e6ac6d2e5ee05f6bab94ba19e9328eeacd03f4316129b0391ee8693 |
| Decoded augmented middle affine points | 6a267414d8d0d647e56cd2be96ec1bdb0208b7f81283e886ae829915bcb6ea01 |

The original masks reproduced the three missing coordinates on the
affected rows. Direct evaluation of the decoded affine points gives
repair/early-witness index pairs (2, 1578306), (3, 1705229), and
(1, 1895176) in the order above. Repair indices start at one and
archive indices at zero. Injecting an anchor bit into an outer mask
causes the arithmetic verifier to reject it.

The prefix induction now crosses every jump through depth thirteen.
At \(N=p^{14}\), the same local cover supplies thirteen of the
fourteen missing digits. With \(1!\) fixed, this gives
\[
    f(1,257)\ge J_{257}(257^{14})-1
               =21{,}420{,}211{,}827{,}980{,}042{,}552{,}076{,}525{,}132{,}557.
\]
Unbounded carry sizes remain open.


**Proposition (A targeted uniform two-digit primary fibre at depth fourteen).**
At \(p=257\), in the \(771\)-term window put \(N=p^{14}u\).
Use the depth-eight terminal cover and two ordinary anchor
sets as before, covering modulo \(p^{10}\). On the disjoint
remaining sites in the first two layers, generate masks
whose embedded constants are zero modulo \(p^{10}\).
For an early constant \(a\) and derivative \(b\), the
normalized high value is
\[
           a/p^{10}+p^4u b\pmod{p^6}.
\]
The same formula applies to the embedded middle layer,
with \(p\mid b\). In both layers the low four digits of
the high value are independent of \(u\). Combining pairs
with complementary low four digits, and including their
carry, gives a catalogue evaluated affinely modulo \(p^2\).

The [targeted early join](generate_erdos404_prime257_width771_depth14_early_target.cpp)
uses a bitmap to keep only candidates whose projected low
four digits have a complementary middle label. It visits
515,856,277 exact root matches and reconstructs just
1,795,459 witnesses. The
[targeted middle join](generate_erdos404_prime257_width771_depth14_middle_target.cpp)
then reconstructs 1,696,629 middle witnesses.
The [direct arithmetic verifier](verify_erdos404_prime257_depth14_points.py)
checks the site exclusions, the lower guards and the affine
coefficients of every witness using products modulo \(p^{16}\).
The [exact two-digit replay](verify_erdos404_prime257_depth14_target.cpp)
joins the two audited sets, producing 1,798,222 distinct
affine points from 1,798,619 compatible pairs. It covers all
\(4,362,470,401\) parameter–target pairs, including \(u=0\).
Thus the standalone primary contains the whole ideal
\(p^{14}\mathbb Z/p^{16}\mathbb Z\).

Replay with GCC 13.3.0 and CPython 3.12.3. The masks have
SHA-256 digests
4d406d80d19d98f2e5d7cf0b03f6838e39b0153e8d82123c6f8e7b3bf9e1d6b6
and 8cde4e8ce8b887a39893404402b99c05472bc87b0b5c16018e5f8576d2d2494f.

~~~sh
src=research/factorial
for task in generate_erdos404_prime257_width771_depth13_middle \
            generate_erdos404_prime257_width771_depth14_early_target \
            generate_erdos404_prime257_width771_depth14_middle_target \
            verify_erdos404_prime257_depth14_target; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/$task.cpp" -o ".scratch/$task"
done
.scratch/generate_erdos404_prime257_width771_depth13_middle \
  17000000 1 > .scratch/p257_width771_r13_middle.bin
.scratch/generate_erdos404_prime257_width771_depth14_early_target \
  .scratch/p257_width771_r13_middle.bin > .scratch/p257_depth14_early_target_masks.txt
python3 "$src/verify_erdos404_prime257_depth14_points.py" \
  .scratch/p257_depth14_early_target_masks.txt .scratch/p257_depth14_early_target_points.bin
.scratch/generate_erdos404_prime257_width771_depth14_middle_target \
  17000000 1 .scratch/p257_depth14_early_target_points.bin \
  > .scratch/p257_depth14_middle_target_masks.txt
python3 "$src/verify_erdos404_prime257_depth14_points.py" --middle \
  .scratch/p257_depth14_middle_target_masks.txt .scratch/p257_depth14_middle_target_points.bin
.scratch/verify_erdos404_prime257_depth14_target \
  .scratch/p257_depth14_early_target_points.bin .scratch/p257_depth14_middle_target_points.bin
~~~

**Theorem (Uniform depth-fourteen lifting in five factorial layers at 257).**
For \(p=257\) and every positive boundary \(N\) divisible by \(p^{14}\),
the 1285-term window covers modulo \(p^{18}\) in units of
\((N-1285)!\).

First work in the \(771\)-term normalization with \(N=p^{14}u\).
Use the same disjoint primary allocations and the \(p^{10}\) guard as
in the targeted two-digit replay. With three projected digits, the
primary can keep every joined pair for which the sum of its normalized
constant residues is zero modulo \(p^3\).
The fourth digit chooses one of 257 rows. In each row the remaining
two digits have affine values modulo \(p^2\) in \(u\); they include the
carry from the constant addition. The upper values under consideration
therefore cover the complete zero fibre modulo \(p^3\) in the group of
order \(p^6\) as soon as every row fills all its affine outputs.

The [early](generate_erdos404_prime257_width771_depth14_affine_rows.cpp)
and [middle](generate_erdos404_prime257_width771_depth14_middle_projected.cpp)
packed primary generators keep the relevant constants and derivatives
during binary-mask joins. In the early layer a constant is stored as its
remainder modulo \(p^{10}\) and quotient modulo \(p^6\). At each merge
the lower carry is added to the quotient. In the middle layer the local
constant is stored modulo \(p^{15}\) and the local derivative modulo
\(p\). The embedding multiplier has valuation one, so this is enough
to compute both embedded coefficients at the required precision. Each
leaf contains binary masks on its own physical sites. Every join takes
one choice from each disjoint child, and discarding an entry in a guard
test only restricts the available catalogue.

The join at the three-digit projection produced 462,190,388 affine pairs
in the 257 fourth-digit rows. The
[row verifier](verify_erdos404_prime257_depth14_rows.cpp) checks all
\(1{,}121{,}154{,}893{,}057\) pairs of parameter and target.
Without repairs there are exactly two missing triples
\((\mathrm{row},u,\mathrm{target})\),
\[
                (38,62639,33611),\qquad (108,42160,56368).
\]
The two [retained mask pairs](erdos404_prime257_width771_depth14_repairs.tsv)
are evaluated by [direct factorial arithmetic](verify_erdos404_prime257_depth14_repairs.py).
They supply exactly those values in their projected rows.
The repaired primary contains the entire subgroup
\(p^{13}\mathbb Z/p^{16}\mathbb Z\).
The independent original anchors cover modulo \(p^{10}\).

The [coefficient audit](verify_erdos404_prime257_depth14_row_audit.py)
checks 310 early and 157 middle sampled masks using direct factorial
products. It also checks the entire row-zero multiset of 1,798,619
coefficient pairs against the separately audited two-digit replay.

Embed this three-layer core in the trailing \(771\) terms of the
five-layer window. The embedding multiplier has valuation two.
The two new ordinary anchor sets cover the first two digits independently
of both the core and the two new early palettes. Thus the anchor
precision is \(p^{12}\), and the primary contains the whole ideal
\(p^{15}\mathbb Z/p^{18}\mathbb Z\) in the enlarged normalization.

The early palettes occupy separate new \(p\)-term layers and their
constants vanish modulo \(p^{12}\). They only need to cover the
projected group modulo \(p^3\) after division by this cutoff.
The later of the two palettes is embedded from the full raw
width-1028 catalogue. The embedding gives its derivative valuation
at least one, so its projected values are static. The [first-layer join](generate_erdos404_prime257_width1285_depth14_palette_early.cpp)
generates a catalogue with projected values \(A+p^2u b\bmod p^3\).
Selecting just the slope class \(b=219\) makes its parameter term a
common translation. The [exact cyclic bitset replay](verify_erdos404_prime257_depth14_palette.py)
verifies that its
428 distinct intercepts plus the 1,895,838 distinct static shifts cover
all \(p^3=16{,}974{,}593\) residues. The arithmetic replay checks
the guards and the ordinary anchor exclusions using products
at zero and \(p^{14}\). Hence this same palette covers the projection
for every \(u\). Choose the anchor residues, then the projected shift,
then the primary residue in the resulting fibre to realize any target
modulo \(p^{18}\).

The same palette also repairs the two holes without any additional
masks in the primary. At each exceptional parameter, reduce the
full palette shifts modulo \(p^4\) above the anchor cutoff.
The [two-lift replay](verify_erdos404_prime257_depth14_palette_lifts.cpp)
checks that each of the \(p^3\) projected classes has at least two
distinct such lifts. It finishes after 176 and 196 early choices
from the slope class, respectively. The lift calculation takes place
modulo \(p^{16}\) before division by \(p^{12}\), so it depends only
on the same \(u\bmod p^2\) as the primary. The two shifts with
the required projection give distinct complementary targets in the
primary fibre. At most one is the omitted target. This gives another
way to assemble the uniform cover.

The replay uses GCC 13.3.0 with OpenMP and CPython 3.12.3.
Canonical regeneration reproduced all 257 affine row files byte
for byte. The complete repaired row replay took 2 minutes 40
seconds and about 65 MiB resident memory in the recorded run.
Run the two-digit replay above before the optional row-zero audit
so that the independently decoded points are available.

~~~sh
src=research/factorial
work=.scratch/p257-depth14
mkdir -p "$work/rows"
for task in generate_erdos404_prime257_width771_depth14_middle_projected \
            generate_erdos404_prime257_width771_depth14_affine_rows \
            generate_erdos404_prime257_width1285_depth14_palette_early \
            verify_erdos404_prime257_depth14_rows \
            verify_erdos404_prime257_depth14_palette_lifts; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/$task.cpp" -o ".scratch/$task"
done
.scratch/generate_erdos404_prime257_width771_depth14_middle_projected \
  17000000 1 > "$work/middle.bin" 2> "$work/middle.log"
.scratch/generate_erdos404_prime257_width771_depth14_affine_rows \
  "$work/middle.bin" "$work/rows/row_" 2> "$work/early.log"
python3 "$src/verify_erdos404_prime257_depth14_repairs.py" \
  "$src/erdos404_prime257_width771_depth14_repairs.tsv" "$work/repairs.txt"
.scratch/verify_erdos404_prime257_depth14_rows "$work/rows/row_" "$work/repairs.txt"
.scratch/verify_erdos404_prime257_depth14_target \
  .scratch/p257_depth14_early_target_points.bin .scratch/p257_depth14_middle_target_points.bin \
  "$work/independent_row_zero.bin"
python3 "$src/verify_erdos404_prime257_depth14_row_audit.py" \
  "$work/early.log" "$work/middle.log" "$work/middle.bin" \
  "$work/rows/row_0.bin" "$work/independent_row_zero.bin"

.scratch/generate_erdos404_prime257_width1285_depth14_palette_early \
  > "$work/palette_early.txt"
sed 's/3\*prime-j/4*prime-j/' "$src/generate_erdos404_prime257_width771_catalogue.cpp" \
  > "$work/palette_late.cpp"
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
  "$work/palette_late.cpp" -o "$work/palette_late"
"$work/palette_late" > "$work/palette_late.txt"
python3 "$src/verify_erdos404_prime257_depth14_palette.py" \
  "$work/palette_early.txt" "$work/palette_late.txt"
python3 "$src/verify_erdos404_prime257_depth14_palette.py" \
  "$work/palette_early.txt" "$work/palette_late.txt" --lift-directory "$work/lifts"
for u in 62639 42160; do
  .scratch/verify_erdos404_prime257_depth14_palette_lifts \
    "$work/lifts/early_$u.bin" "$work/lifts/late_$u.bin" || exit
done
~~~

| Replay input | SHA-256 |
|---|---|
| Packed middle points | 8f147c7c502bf7e66a99d5e8c5556a2ffca3ec7b8b13f44c3f863567ed4617ef |
| Sorted independent row-zero ranks | 592271825bf0b5aeef0a1046ae586bf42b64eb919779c0a2ec257208e5990894 |
| Early projected palette | c1746b4a7bbf95667cbbe8e96a95de9824f3561a33355d59ae28826f52f060e4 |
| Late projected palette | 86d580f75d197eaf1dc8e3c3e21c4f17fe8815a81f71fbe06378b7aa817616ac |
| Two primary mask-pair repairs | d2fd2117e4635473159d0d9ec69e5299f1c87027ef59e33c33c89d1a967b40a4 |

Together with the smaller-jump covers, the prefix induction crosses every
jump through depth fourteen. Applying the same fourteen-digit cover at
the first size-fifteen boundary \(N=p^{15}\) gives
\[
  f(1,257)\ge J_{257}(257^{15})-1
     =5{,}504{,}994{,}439{,}790{,}870{,}935{,}883{,}666{,}959{,}067{,}406.
\]
The [uniform depth-fifteen certificate](ERDOS_404_DEPTH15_UNIFORM.md)
uses a four-digit outer palette and the same two-digit affine row replay.
The [six-layer construction](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md) covers five boundary progressions. The [eight-layer certificate](ERDOS_404_DEPTH16_UNIFORM.md) gives uniform depth sixteen and a protected seed for the polynomial width schedule. Unbounded carry sizes remain open.

The [carry-buffer and projected-hole estimates](ERDOS_404_TARGET_BUFFERS.md)
give a route for extending this construction. The depth-fifteen
reuse calibration tests the sum across different coarse rows,
even when each compatible pair of individual fibres is too
small to complete the final digit.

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

**Proposition (Six complete projected fibres at prime-41 depth thirteen).**
With the same 261,719 middle masks and 27,826,922 late
masks, the 41 classes \(q=1+1681j\bmod p^3\)
also pass exactly at every boundary parameter. The checker
examines 4,332,482,906 admissible affine sums and verifies
194,754,273,881 parameter–residue pairs for these classes.
Use the reproduction command above with
`--require-fibres $(seq 1 1681 67241)` in place of
its existing class list. This adds a second complete
fibre modulo \(p^2\) before any early correction.

In the first six layers of the 574-term window the old
early switch and a new signed switch are sign-compatible:
no site has opposite signs across the two switches.
They both avoid all reserved anchors. Use the union of
their negative sites as a reference mask. From that
reference one can execute either switch to form a
three-mask catalogue in a common class modulo \(p^{19}\)
at every boundary. The [packed second switch](erdos404_prime41_size13_compatible_switch.txt)
and [direct checker](verify_erdos404_prime41_size13_early_menus.py)
give the projected shifts in 328-term upper units,
\[
                     0,\qquad 120,\qquad 1298+369u\bmod 1681.
\]
The two signed switches together use 161 sites.
The checker evaluates at \(0\) and \(p^{13}\) modulo
\(p^{21}\). The affine evaluation then follows from
\(2\cdot13\ge21\), and the normalization is a fixed
unit modulo \(p^2\) after removing its factor \(p^6\).
The three choices are alternatives, each disjoint from
the late primary families. Adding the palette to
the two complete primary fibres in classes \(0,1\)
gives six complete projected fibres. Their low digits
are \(0,1,38,39,27,28\) for every \(u\), so all six
are distinct.

The same checker replays a separate
[collection of alternative switches](erdos404_prime41_size13_early_alternatives.txt.xz).
Each pair maintains its own common lower class.
The 1,194 distinct affine switches give at least 606
distinct nonzero projected increments up to sign for
every \(u\bmod p^2\), including the constant increment
746 up to sign. If a primary projected support has hole
set \(H\), an increment \(\delta\) repairs it when
\(\delta\notin H-H\). A set of at most 35 holes has at most
\(\binom{35}{2}=595\) nonzero differences up to sign.
Thus at any boundary some checked switch would repair
such a primary. This conclusion is invariant under the
translation from the chosen switch's reference mask.
Only that one binary palette is used. A primary with
at most 35 projected holes has yet to be constructed.

~~~sh
python3 -O research/factorial/verify_erdos404_prime41_size13_early_menus.py \
  --alternatives research/factorial/erdos404_prime41_size13_early_alternatives.txt.xz
~~~

**Proposition (Eight uniform depth-thirteen fibres and a 533-class repair criterion).**
Write \(p=41\). The three-mask palette above has low
projected shifts \(T=\{0,38,27\}\) modulo \(p\).
The fixed row set
\[
 R=\{0,1,4,7,8,9,15,16,17,23,24,25,32,33,40\}
\]
satisfies \(R+T=\mathbb F_p\). Its full preimage in
\(\mathbb Z/p^2\mathbb Z\) gives 615 sufficient
projected primary classes. The variable part of the
third shift does not affect the sum with a full row.
For each such class the primary checker would require
all 41 finer classes modulo \(p^3\).

In fact 615 is optimal for a fixed projected primary
support with the original three moves. The
[checker](verify_erdos404_prime41_size13_early_menus.py)
uses an exact circular dynamic program to minimize
the size of a row cover. Multiplying \(T-27\) by 15
normalizes the three low offsets to \(0,1,5\).
For a bit string of row memberships, every output
needs a bit at its own position or one or five steps
back. Enumerate the initial five bits, append bits
subject to this constraint, and require the final
five-bit state to equal the initial state.
This gives minimum 15.

For an arbitrary fixed projected support let \(S_x\)
be its high-digit set in low row \(x\), and let \(F\)
be its full rows. For a uniform cover in output row
\(x\), either \(S_{x-27}\) is full or the shifts
0 and 120 alone fill the row. Otherwise a digit
missing after both fixed shifts can be made missing
from the third by varying its high translation
\(9u\). If \(F\) is empty, the inequalities
\(|S_x|+|S_{x-38}|\ge41\) give total size at least 841.
If \(F\) is nonempty, delete constraints already
satisfied by \(F\). The remaining edges
\(\{x,x-38\}\) form a proper subgraph of a 41-cycle
on nonfull rows, hence disjoint paths. A path on \(v\)
vertices has a matching and a vertex cover of size
\(\lfloor v/2\rfloor\). The matched edge constraints
give total size at least \(41\lfloor v/2\rfloor\).
Replacing its partial rows by the full vertex-cover
rows therefore costs no more and satisfies every
edge. This produces a full-row cover, which needs
at least 15 rows as checked above.

The [adaptive signed packet](erdos404_prime41_size13_adaptive_switches.txt)
has 237 alternatives on the same early sites. Each
selected pair is sign-compatible with both fixed
switches and avoids all anchors. At a given \(u\),
use the union of the three negative supports as
the common reference. Executing at most one switch
gives four legal mask alternatives in the same class
modulo \(p^{19}\) when the selected fourth pair
preserves the cut at that \(u\).
The checker evaluates the adaptive affine coefficients
modulo \(p^{20}\). Their differences are divisible by
\(p^{18}\) for all parameters, so divisibility by
\(p^{19}\) and the next digit depend only on the
1,681 classes modulo \(p^2\). There are
two conclusions.

- For the two certified late projected fibres 0 and 1,
  at every \(u\) there is a fourth move whose low
  shift gives eight distinct projected classes after
  adding the palette. Thus eight complete fibres
  occur uniformly in the 574-term window.
- For the fixed row set
  \(\{0,1,4,5,8,9,13,17,21,25,29,33,37\}\),
  there is a compatible fourth move at each \(u\)
  which fills the missing low rows. The complete
  preimage of this row set gives 533 sufficient
  projected classes for uniform depth thirteen.
  This is a conditional repair criterion. Of these
  533 classes the late archive has certified the
  individual projected classes 0 and 1, leaving 531
  in this allocation.

The move chosen for the two conclusions can differ.
The archive uses signed joins with constant guard 18
and derivative guard 5 from two deterministic seeds,
then retains pairs meeting the needed parameter
classes. The signed packet suffices for the exact
replay without the search.

~~~sh
src=research/factorial
python3 -O "$src/verify_erdos404_prime41_size13_early_menus.py" \
  --adaptive "$src/erdos404_prime41_size13_adaptive_switches.txt" \
  --alternatives "$src/erdos404_prime41_size13_early_alternatives.txt.xz"
~~~
