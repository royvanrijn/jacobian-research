# Dense primary fibres for Erdős #404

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

## Uniform secondary switches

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

The remaining induction obligation is a uniform dense-fibre
bound at the actual boundaries, along with covers for the
finite bridge. The all-boundary prefix induction then gives
\(f(1,41)=\infty\), and compactness supplies the infinite
selection starting at \(1!\).
