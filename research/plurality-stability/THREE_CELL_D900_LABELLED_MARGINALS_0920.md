# Mixed label projections of joint angular marginals

The pair kernel in (AL4) has a common categorical realization
when it comes from an ordinary partition. Projecting each of three
vertices onto its own label event gives additional linear inequalities.
These differ from projecting a pair onto the event that the two labels
agree. The inequalities retain the same angular rotation and the same
radial state at every occurrence of a vertex.

[Definition of the labelled radial and angular blocks](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-radial-covariance-budget-shared-by-the-labelled-angular-blocks)
· [Sontag and Jaakkola, projected cycle inequalities, (5)–(7)](https://proceedings.neurips.cc/paper_files/paper/2007/file/2b323d6eb28422cef49b266557dd31ad-Paper.pdf)

## The mixed triangle inequalities

Let \(P_v\in\Delta_3\) denote the label vector for a radial state
and an angular angle bin at vertex \(v\), averaged over its radial
state density and independent angular jitter. Use one uniform rotation
of the angular bins, as in (AL4). Write \(Y_{uv;ij}\) for the rotation
average of \(P_{u,i}P_{v,j}\), and \(p_{u,i}\) for the rotation average
of \(P_{u,i}\). At three vertices \(u,v,w\), choose labels \(i,j,k\)
independently. Put \(x=Y_{uv;ij}\), \(y=Y_{uw;ik}\),
\(z=Y_{vw;jk}\), and \(a=p_{u,i},b=p_{v,j},c=p_{w,k}\). Then
\[
  x+y-z\le a,\qquad x-y+z\le b,\qquad -x+y+z\le c,\qquad
                  x+y+z\ge a+b+c-1.                            \tag{AL19}
\]
Indeed, condition on the common angular rotation, and independently
draw the three labels in the three radial and angular bins. If the
chosen labels occur with indicators \(A,B,C\), then
\(AB+AC-BC\le A\), and its permutations give the other bounds of this
type. Also \(A+B+C-AB-AC-BC\) is at most one for every
\((A,B,C)\in\{0,1\}^3\). Take expectations. This proof includes
independent draws at coinciding vertices and applies after reflection
averaging. Summing the first bound over the three choices \(i=j=k\)
recovers the same-label triangle. The full mixed system uses each
label's marginal, so it remains applicable to unequal widths.

For any finite vertex set the same argument gives the complete
marginal compatibility condition. Its pair matrices are marginals
of the common probability table
\(\mathbb E[\bigotimes_v P_v]\). A proposed linear inequality can
therefore be checked on the \(3^{|V|}\) deterministic joint labelings
of its vertex set. In particular all mixed triangle inequalities
need no trigonometric quadrature for their verification as valid
constraints. The Fourier change of coordinates only appears in the
calculation of the coefficients to which they are applied.
The related [five-point agreement test](THREE_CELL_PAIR_KERNEL_ONE_HOT_OBSTRUCTION.md) uses the same-label scalar kernel and a different finite projection.

## Separation from the same-label and covariance conditions

Take four disjoint radial panels of ordinary masses \(1/6,1/6,1/6,1/2\).
Use \(p=(1/2,1/4,1/4)\) as the widths on the first three panels and
\(p'=(1/6,5/12,5/12)\) on the last, and hence ordinary balance.
Put \(v=(1,-1/2,-1/2)\). Let \(G=(4/5)(e_a\cdot e_b)\), where the first
three \(e_a\) are the unit vectors of a regular triangle and \(e_4=0\).
Use \(J=16\) angular bins, \(d=\operatorname{sinc}(\pi/J)\), and let
\[
 Y_{ab,h}=p_a p_b^{\mathsf T}
              +\tfrac14 d^2 G_{ab}\cos(2\pi h/J)vv^{\mathsf T}.
                                                               \tag{AL20}
\]
All pair entries are nonnegative, since for the nonzero correction
\(|G_{ab}|/4\le1/5\) and \(p_i p_j\ge |v_i v_j|/4\).
The row and column sums are exact. The nonconstant Fourier
blocks occur only at \(\pm1\), with de-aliased matrix
\(G\otimes vv^{\mathsf T}/8\), which is positive semidefinite
of rank two. It has a real two-column Gram factor with zero
alias debit in (AL18). The individual true complex coefficients
can be represented by \(\sqrt{1/10}\,e^{2\pi ia/3}v\) on the first
three states. They obey the (AL13) individual circle caps at the
actual widths, since \(1/10<1/\pi^2\) and
\(1/40<1/(2\pi^2)\). They close across labels. Accordingly the
pairing cap used in (AL14) applies to these vectors.
For arbitrary signed state density with coefficients \(s_a\),
the nonconstant traced Fourier entry is at most
\((3/20)(\sum_a |s_a|)^2\); the \(L^1\) mass of the signed density
is \(\sum_a|s_a|\) by disjointness. This proves (AL13).

The full nonconstant de-aliased covariance on a diagonal state
is \(vv^{\mathsf T}/5\) or zero. It is below
\(\Gamma(p)=\tfrac14 vv^{\mathsf T}
+\tfrac18(e_2^{\rm lab}-e_3^{\rm lab})(e_2^{\rm lab}-e_3^{\rm lab})^{\mathsf T}\)
on each of the first three states, where \(e_i^{\rm lab}\) denotes a
coordinate label vector, and below \(\Gamma(p')\) on the last state.
For disjoint panels, the optimized right side of (AL15) in a
test with state vectors \(u_a\) is
\((\sum_a\sqrt{u_a^{\mathsf T}\Gamma(p_a)u_a})^2\).
The block covariance is positive semidefinite, so Cauchy–Schwarz
and its diagonal bounds verify this for every test.

The same-label matrix of (AL20) is a constant \(1/3\) plus the
Gram of two direct-sum components. Their diagonal squared norms
are at most \(1/24\) and \(3/10\), respectively. Indeed the
first components are \(p_a-\mathbf1/3\), and the second ones
come from the equilateral directions tensored with the unit
angular bin directions, scaled by \(d\sqrt{3/10}\).
For any vectors \(u_i\) of squared norms at most \(c_0\),
\[
 \langle u_1,u_2\rangle+\langle u_1,u_3\rangle-
                \langle u_2,u_3\rangle\le 3c_0/2.
\]
Use the nonnegativity of \(\|u_1-u_2-u_3\|^2\).
Similarly the sum of all six inner products of four vectors
is at least \(-2c_0\), and the star sum minus the other
three pairs is at most \(2c_0\). These follow by expanding
\(\|u_1+u_2+u_3+u_4\|^2\) and \(\|u_1-u_2-u_3-u_4\|^2\).
Taking \(c_0=1/24+3/10\) proves the same-label triangle and both
four-vertex inequalities. The same-label diagonal is at least \(1/3\)
and ordinary integrated balance holds in each row.

Take the first label at the first three radial states and use the same
angular bin. Each marginal is \(1/2\), and each of the three joint
probabilities is \(1/4-d^2/10\). The fourth inequality of (AL19) then
fails by \(3d^2/10-1/4>.044\). The last comparison follows from
\(\sin x\ge x-x^3/6\) for \(0\le x\le\pi/16\) and \(\pi<22/7\).
Thus the same-label tests and the Fourier rank and covariance
conditions tested here can hold while the three categorical
marginals are incompatible. This example concerns the finite
moment realizability of the pair table.

## The .920 numerical comparison

Use the fitted 107-panel balanced width law outside AL17, the
fourteen grouped radial states, sixteen angle bins, and the seven
additional radial polynomial directions. The positive degree-eight
signed head has target \(2.771155137\ldots\) at \(.920\).
In the previous matrix the largest projected triangle violation
exceeded \(0.02915\). With 300 selected mixed-label rows its
numerical upper was about \(2.77368\); adding 1450 rows brought
the upper to \(2.76682\). A matched calculation with the older
scalar radial total-variation and AL14 bank removed gave
\(2.766818\) to the same precision. Local nonnegativity,
ordinary circle caps, residual signed overlaps, and full
and panel covariance constraints were retained. This comparison
fixes one width law and applies to a necessary condition at a right contact.

[Previous covariance and interpolation tests](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#numerical-test-outside-the-certified-neighborhood)


## A directed signed spectral comparison for the fitted law

Let \(q\) denote the fitted law named fit208 in the
[width-hull input](three_cell_d900_width_hulls_0920.json), with exact
piecewise constant widths in survival. For an ordinary balanced
partition \(A\), let
\[
 H_r(A)=\sum_{m=1}^7 (8-m)r^m W_m(A),
\]
where \(W_m\) is the sum of the three degree-\(m\) Hermite energies.
For this fitted width law the directed replay gives
\[
              H_{.920}(A)<2.76832
                             \quad (p(A)=q).                 \tag{AL21}
\]
Every nonsimplex right-contact maximizer satisfies
\[
   H_r(A)\ \ge\ 8(S_r(T)-1/3)-rS_r'(T)=C_8(r).
\]
Indeed the full signed energy at the tie is at least the displayed
quantity by the slope bound. Degrees above eight have nonpositive
coefficients and degree eight has coefficient zero. Thus (AL21)
excludes all right contacts with the stipulated law at \(.920\).

The comparison also excludes every right contact throughout
\([.91999,.92001]\) for any ordinary width law \(p\) satisfying
\[
                  \tfrac12\int \sum_i|p_i-q_i|\,d\nu
                                \le 10^{-8}.                  \tag{AL22}
\]
To see this, select donors by the width excess at each radius and
reassign the measured portions to the deficient labels. The subsets
can be selected using the distribution of angle in a fixed angular
ordering, so the resulting ordinary assignment is measurable.
The candidate and the transplanted partition differ on Gaussian
mass at most \(10^{-8}\) and both have exactly balanced labels.
Their vector indicator difference has squared norm at most
\(2\cdot10^{-8}\). The positive operator defining \(H_r\) has norm
at most seven. By its seminorm triangle inequality, the upper
bound for \(\sqrt{H_r(A)}\) is
\[
 \sqrt{2.76832\,(\max\{.92001/.920,1\})^7}
                               +\sqrt{14\cdot10^{-8}} .
\]
Here the finite head at the larger rate is bounded termwise by
the head at \(.920\) times the seventh power of the rate ratio.
The checker bounds \(C_8\) on the entire rate band and verifies
a gap greater than \(0.0012\). The [ordinary width hulls](THREE_CELL_D900_WIDTH_HULLS_0920.md)
supply an independent wider direct comparison around this law.

### Replay of the dual bound

Use the fourteen nonnegative grouped Bernstein radial state
functions divided by their exact masses, as in (AL4). Append seven
polynomials by taking \(x,x^2,\ldots,x^7\), \(x=\sqrt t\), subtracting
the proposed radial state projection, and multiplying by a fixed
rational square matrix from the input. The checker inverts that
matrix in directed arithmetic. This represents every normalized
radial Hermite probe of total degree through seven exactly.
The semidefinite variables are the eight real Fourier blocks \(X_\ell\)
on the 42 state and centered-label coordinates. The head's zero-mode
term is determined by the exact given widths. Each nonzero term
uses its exact radial probe and the alias-safe de-aliased diagonal.

The linear inequalities in the replay are pair entry nonnegativity,
ordinary sine caps, alias-corrected individual caps, two-harmonic grid
caps, signed radial overlap and covariance caps, and marginal
inequalities. For the grid caps, take a fixed contrast with label coefficients
in \([0,1]\). Its sixteen angular means at each rotation have
sum \(16\mu\) and lie in \([0,1]\). The maximum positive weighted
sum of squared Fourier coefficients occurs at a vertex of this
capped simplex, with at most one fractional entry. Rotating that
entry to bin zero allows exact enumeration of the occupied subsets.
A dyadic approximation to each phase coordinate at scale \(2^{24}\)
has coordinate error at most two in the integer normalization.
This gives a squared-amplitude error at most \(12/2^{24}\) per mode
after dividing by the number of bins. The bound also covers the
rounding of the fractional entry. The mean is kept in the same
integer strip throughout its directed enclosure.

The matrix inequalities are positivity of each block, the exact
local label covariance, the full radial covariance (AL15), and its
panel compressions with \(g\) uniform on the respective panel
relative to \(\nu\). The latter carry the actual ordinary mass of the
panel. All covariance entries come from weighted Gaussian moments
of polynomials of degree at most fourteen on the radial intervals
of the step law. Signed overlap rows apply (AL13) to the exact
polynomial remainders. The sum over all residues uses the optimized
(AL15) bound, summed over labels by Minkowski in the direct sum of
the angular \(L^2\) spaces. In a scalar radial direction \(h\) its
upper is \((\int |h|\sqrt{1-\|p\|^2}\,d\nu)^2\).
The checker isolates signs on compact radial subintervals and
uses Gaussian moment integrals for the residual tails.

The input contains nonnegative dyadic multiples of the scalar
inequalities and dyadic factors \(L_j\) for the matrix multipliers
\(L_jL_j^{\mathsf T}\). The verifier applies the scalar and matrix
inequalities directly and collects the residual coefficient \(e\)
in the symmetric entries of the Fourier blocks. If \(S\) is the
exact covariance upper in (AL15), then
\[
    |(X_\ell)_{ij}|\ \le\ \sqrt{S_{ii}S_{jj}}/b_\ell,
    \qquad
    b_\ell=\frac{2-\mathbf1_{\{\ell=8\}}}
                   {\operatorname{sinc}^2(\pi\ell/16)}.
\]
Use that bound entrywise for the residual. It follows from
\(b_\ell X_\ell\preceq S\) and positive semidefiniteness.
The total directed constant term is less than \(2.766839\),
and the residual contribution is less than \(0.001473\).
This gives (AL21) by one calculation with the exact operands
and dyadic multipliers.

[Directed replay](check_three_cell_d900_labelled_dual_0920.py)
· [Radial arithmetic](three_cell_d900_labelled_radial.py)
· [Exact rational dual proposal](three_cell_d900_labelled_dual_0920.json.xz).
