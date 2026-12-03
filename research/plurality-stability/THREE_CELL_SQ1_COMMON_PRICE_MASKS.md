# Common balance prices in the stationary quantile cover

Consider an actual balanced planar Gaussian stationary winner at
\(r\in[a,b]\subset(0,1)\). Use its three indicator functions \(f_i\)
and prices \(\beta_i\), with winner scores \(T_rf_i-\beta_i\).
Every label has positive mass and \(0\le T_rf_i\le1\), so
\(|\beta_i-\beta_j|\le1\). On a finite compact set of panels
\(C\), assume the joint Hermite head of \(f\) through degree
\(N\) lies in a fixed directed box \(\mathcal B\). The panels
have known Gaussian masses \(p_C\), and each lies within radius
\(\eta_C\) of an exact probe \(x_C\). The desired application
takes as the rounded core the partition \(Q\) of (SQ1), with
positive support of its panel label assignments contained in
the positive support of the same original winner \(f\).

## Uniform contrasts and a finite price decomposition

For each directed pair of labels define
\[
\begin{split}
 \ell_{ij}&\le \inf_{c\in\mathcal B}
               \sum_{|\alpha|\le N}(c_{\alpha j}-c_{\alpha i})^2,\\
 W_{C,ij}&\le\inf_{\substack{c\in\mathcal B\\r\in[a,b]}}
        \sum_{|\alpha|\le N}r^{|\alpha|}
                   (c_{\alpha j}-c_{\alpha i})H_\alpha(x_C),\\
 E_C^2&=M_{b^2}(x_C,x_C)
       -\sum_{|\alpha|\le N}b^{2|\alpha|}H_\alpha(x_C)^2 ,
\end{split}
\]
where \(H_\alpha\) are the orthonormal Gaussian Hermites.
The first two quantities are lower bounds and \(E_C\) can be
replaced by any verified upper enclosure. All coefficient and
probe-rate variation is included in \(W_{C,ij}\). If a lower
bound \(\ell_{ij}>2/3\), the head box is impossible. Otherwise
take
\[
 c_{C,ij}\le W_{C,ij}
          -\sqrt{2/3-\max(0,\ell_{ij})}\,E_C
          -\frac{b}{\sqrt{1-b^2}}\sqrt{\frac2\pi}\,\eta_C .
\]
This is a lower bound for the exact contrast \(T_r(f_j-f_i)\)
on all of \(C\), uniform over the rate interval and every actual
candidate in the box. Indeed \(\|f_j-f_i\|_2^2=2/3\).
The norm squared of the projected-out Mehler evaluation vector
at the probe is a positive Hermite sum, increasing in \(r\),
so its upper bound uses the rate \(b\). Cauchy–Schwarz bounds the
joint residual contrast at the probe. Finally the exact contrast
is \(b\sqrt{2/\pi}/\sqrt{1-b^2}\)-Lipschitz by differentiating
the conditional Gaussian density. The last term transports the
probe inequality over its entire panel. This method uses no
assumption concerning eventual labels on the individual panels.

If the actual winner assigns label \(i\) on positive mass inside
\(C\), then necessarily \(\beta_j-\beta_i\ge c_{C,ij}\) for all
\(j\ne i\). The same implication holds when the rounded core
assigns label \(i\) positive weight on that panel, by the
positive-support property of SQ1. Write prices in the plane
\((u,v)=(\beta_2-\beta_1,\beta_3-\beta_2)\). The bounded price
polygon has \(|u|,|v|,|u+v|\le1\). Each lower bound is an affine
halfspace in one of these three difference directions. Splitting
the polygon by all panel boundaries gives at most \(O(P^2)\)
faces in all dimensions for \(P\) panels. Include edges and
vertices, since the price inequalities are non-strict. The set
of eligible labels \(I_C\) for each panel is constant on the
relative interior of each such face. Dedicated exact rational
arithmetic is possible with outward-rounded \(c_{C,ij}\).
Thus the full common-price and positive-support condition for
these lower bounds is exactly the union of the masked assignment
polytopes below. This step does not recognize actual winners
from an eligible label mask.

For a fixed mask, let \(q_{Ci}\ge0\), \(\sum_i q_{Ci}=1\) and
\(q_{Ci}=0\) for \(i\notin I_C\). Discard a mask with any empty
panel label set. Its core mass vector is \(s_i=\sum_Cp_Cq_{Ci}\)
with \(\sum_i s_i=p_K:=\sum_Cp_C\). Suppose the exterior or other
linear data give interval bounds \(\underline s_i\le s_i\le
\overline s_i\). For balance alone one can use
\([\max(0,1/3-\gamma(K^c)),\,1/3]\) in each coordinate.

## Exact partial-column projection and linear support

For any label subset \(J\), put
\(u(J)=\sum_{C:I_C\cap J\ne\varnothing}p_C\). A specific vector
\(s_i\ge0\) with sum \(p_K\) occurs if and only if
\(s(J)\le u(J)\) for all \(J\). This is the capacitated
transportation max-flow/min-cut condition: the panels are the
supplies, collection of labels \(J\) demands \(s(J)\), and only
neighboring panels can supply that collection. Conversely every
finite cut is bounded by these subset inequalities. In the
three-label case the singleton and complementary pair conditions
reduce to individual intervals,
\[
 \underline s_i^*=\max(\underline s_i,\,0,\,
          p_K-u(\{1,2,3\}\setminus\{i\})),\qquad
 \overline s_i^*=\min(\overline s_i,\,u(\{i\})).
\]
The mask is feasible precisely when all interval endpoints are
ordered and \(\sum_i\underline s_i^*\le p_K\le
\sum_i\overline s_i^*\). These statements concern the mask and
core columns. Additional moment constraints, when required, can
only shrink its feasible set.

The exact maximum of any linear core probe with panel-label
payoff \(w_{Ci}\) is
\[
  \inf_{\lambda\in\mathbb R^3}
    \left[
       \max_{\substack{\sum_i s_i=p_K\\
                 \underline s_i^*\le s_i\le\overline s_i^*}}
               \lambda\cdot s+
       \sum_Cp_C\max_{i\in I_C}(w_{Ci}-\lambda_i)
    \right].
\]
This is finite linear-programming duality, introducing \(s\) and
dualizing the three equations \(s_i=\sum_Cp_Cq_{Ci}\).
Every trial \(\lambda\) independently supplies an upper bound.
The first maximum sorts the three \(\lambda_i\). Thus a linear
support bound needs no enumeration of the grid colorings
compatible with the mask. Lower bounds use the negative payoff.

## A label-dependent diagonal bound and one transport comparison

Let \(q^0\) be any one feasible baseline in a mask, and let \(U\)
be the union of panels with at least two eligible labels. If \(q\)
is any other assignment in the same \(\mathcal Q\), then
\(d_C=q_C-q_C^0\) vanishes outside \(U\) and belongs to
\[
  H_C=\{x\in\mathbb R^3:\mathbf 1\cdot x=0,\
                        x_i=0\text{ for }i\notin I_C\}.
\]
Write \(\kappa_{CD}=\|\Pi_{H_C}\Pi_{H_D}\|_{\rm op}\).
For distinct two-element label masks this is \(1/2\), because the
unit pair contrasts have scalar product of absolute value \(1/2\).
It is one for equal binary masks or when at least one of the
two masks permits all three labels.

At the slab's upper rate put
\(K_{CD}(b)=\langle1_C,T_b1_D\rangle\ge0\). For any positive
weights \(w_C\) on ambiguous panels, define
\[
 t_C=\frac1{p_C w_C}\sum_{D\subset U}
                         \kappa_{CD}K_{CD}(b)w_D .
\]
For the positive-degree B17 core feature vector \(v_r\),
\[
 \|v_r(q)-v_r(q^0)\|^2
     \le\sum_{C\subset U}p_C t_C\|d_C\|^2 .                   \tag{PM1}
\]
Indeed Hermite monotonicity bounds the squared norm by
\(\sum_{C,D}K_{CD}(b)\langle d_C,d_D\rangle\). Use
\(\langle d_C,d_D\rangle\le\kappa_{CD}\|d_C\|\|d_D\|\), apply
weighted Schwarz with weights \(w_D/w_C\) and \(w_C/w_D\),
then sum the symmetric matrix. One may instead use a directed
upper bound on the integrated entries or on the resulting \(t_C\).

Let \(a_0 L(q)-\|v_r(q)\|^2\) be the B17 core expression,
with \(a_0>0\). Expanding the quadratic term at \(q^0\)
and using \(\|q_C\|^2\le1\) gives the single linear-program
lower bound
\[
\begin{split}
 a_0L(q)-\|v_r(q)\|^2\ \ge {}&
  \|v_r(q^0)\|^2-\sum_{C\subset U}p_Ct_C(1+\|q_C^0\|^2)\\
 &+\inf_{\widetilde q\in\mathcal Q}
 \left[a_0L(\widetilde q)
    -2\langle v_r(q^0),v_r(\widetilde q)\rangle
    +2\sum_{C\subset U}p_Ct_C\langle\widetilde q_C,q_C^0\rangle
 \right].                                                     \tag{PM2}
\end{split}
\]
This retains the same balance and assignments in the loss and both
linear terms. A slab can use a uniform directed enclosure of these
coefficients. Further linear moment cuts can stay in the same
linear program. With bare mask and column constraints, replacing
\(\|\widetilde q_C\|^2\) by one loses at most
\((4/3)\max_{C\subset U}p_Ct_C\) in the infimum of the diagonal
comparison. Choose a minimizer of the affine program and fix its
exact core columns. Within those columns choose a minimizing
transportation vertex. A vertex has at most two fractional rows
by the positive-support forest count of (SQ1), and each of their
norm-squared losses is at most \(2/3\).
If the lower bound is greater than the core error in (SQ1), with
B17's relative exterior coefficient nonnegative, the whole mask
on the given head box and slab is excluded.

## Directed comparison for two polar mask families

Take the twelve panels of the robust winner experiment, with
two annuli of Gaussian mass \(1/2\) and six angular sectors of
width \(\pi/3\). The numbering is zero-based, first the inner
annulus and then the outer annulus. Each panel has mass \(1/12\).
The baseline \(q^0\) is the alternating conical coloring
\((0,1,2,0,1,2)\) on both annuli. The simplex comparison uses
\((0,0,1,1,2,2)\) on both annuli.

On a set \(U\) of ambiguous panels, allow either the baseline
label \(i_C=C\bmod3\) or the cyclic target \(i_C+1\bmod3\).
Other panels keep their baseline labels. Let \(x_C\in[0,1]\)
be the fraction sent to the cyclic target, with \(x_C=0\) off \(U\).
The three sums of the \(x_C\) with each source label must coincide.
These equalities exactly express ordinary balance. The following
lower gaps hold for **every** such fractional coloring throughout
the connected interval \([44999/50000,19/20]\).

| Ambiguous panels | Dimension | Certified stability gap \(S_r(T)-S_r(q)\) | Gaussian label distance excluded |
|---|---:|---:|---:|
| \(2,3,5,6,7,8,9,11\) | 6 | \(>0.0160305\) | \(1/125\) |
| \(0,2,3,5,6,8,9,10,11\) | 7 | \(>0.00324175\) | \(3/2000\) |

For this full-plane calculation, expand \(S_r(q)\) about \(q^0\)
and use the diagonal proof of (PM1) on the full positive
operator including constants. It applies with equal \(w_C=1\),
and at the current rate define
\[
 \begin{split}
 C_C(r)&=2\sum_{D=0}^{11}K_{CD}(r)
                  \big(1_{i_D=i_C+1\pmod3}-1_{i_D=i_C}\big),\\
 W_C(r)&=\sum_{D\subset U}\kappa_{CD}K_{CD}(r).
 \end{split}
\]
Since \(\|q_C-q_C^0\|^2=2x_C^2\le2x_C\),
the stability increase is at most
\(\sum_C x_C[C_C(r)+2W_C(r)]\). For a fixed value of the common
label-transfer sum, each label group fills the largest
coefficients first. The resulting maximum as a function of the
common sum is piecewise affine, with breakpoints at integers.
Sorting and testing those integer totals gives the exact maximum
of the enclosed affine form. No grid vertex enumeration is needed.

The checker computes the integrated panel Hermite coefficients
through degree 140 by the exact radial incomplete Gamma moments
and angular trigonometric integrals of the joint winner checker.
For panels \(C,D\), the omitted absolute kernel contribution at
a rate in a slab with upper endpoint \(b\) is bounded by
\[
 b^{141}
       \sqrt{(p_C-\|P_{\le140}1_C\|^2)
             (p_D-\|P_{\le140}1_D\|^2)}.
\]
This is Cauchy–Schwarz in the omitted Hermite degrees. Linear forms
combine coefficients with the same panel pair before charging
the remainder. Arb encloses the polynomials uniformly on rational
slabs. The LP coefficient enclosures are rounded outward to
rationals before sorting. The checker bisects on insufficient
margins and verifies a complete 30-slab cover. A matched
comparison using \(\kappa_{CD}=1\) instead has negative lower
bound margins across the whole cover for both masks. The directed
upper bounds on those margins are \(-0.0209660\) and \(-0.0319152\).
This concerns the stated diagonal comparison with equal \(w_C\).

For an ordinary competitor \(A\), define its label distance to
a fractional coloring by
\(d(A,q)=\int(1-q_{A(x)}(x))\,d\gamma_2(x)\).
Conditionally drawing labels from \(q\) at the two Gaussian
endpoints gives
\[
                |S_r(A)-S_r(q)|\le 2d(A,q).
\]
The agreement indicators coincide whenever both endpoint labels
are unchanged. This proves the continuous distance exclusions
in the table, uniformly across all fractional colorings in
each mask. The proof does not identify a mask for an arbitrary
actual winner, and the two families are not a cover of all
distant heads.

## The remaining geometric gap

The alternating base coloring is itself an exact stationary
winner at every positive rate, with all prices zero. Fold each
opposite angular pair onto the circle of length \(\pi\).
The fixed-radius angular kernel there is proportional to
\(\cosh(\kappa\cos\theta)\) with \(\kappa>0\), strictly decreasing
in circular distance on \((0,\pi/2)\).
Integrating this kernel over each of the three centered equal
arcs gives a strictly decreasing function of distance from its
arc center. In fact its derivative is the kernel difference
at the two translated arc endpoints, with the farther endpoint
giving the smaller value. The radial weights preserve the
ordering. The actual winners are therefore exactly the original
alternating labels, up to their boundaries. Common-price cuts
alone cannot exclude this nonsimplex stationary branch. The
stability comparison does.

The table's gap and the two-endpoint distance bound also imply
that the excluded tubes remain respectively at distance at least
\(1.5\cdot10^{-5}\) and \(1.2\cdot10^{-4}\) from the simplex
orbit. The previous robust coarse-grid neighborhoods have a
separate separation from that orbit. Overlap of a twelve-panel
coloring with a rotated simplex is piecewise affine in angle,
with breakpoints at sector alignments of multiples of \(\pi/3\).
Hence there is a best grid alignment. A nonsimplex balanced
coloring differs from any aligned simplex in at least two panels,
of total mass \(1/6\). The old radius \(1/10000\) still leaves
positive separation. In particular these conditional families
and the earlier grid neighborhoods do not bridge the local
basin of radius \(10^{-108}\) at \(r=19/20\) to the distance
\(1.5\cdot10^{-5}\). This is a coverage gap, not an example of a
maximizer in that annulus. More generally the full high-rate
test still needs a cover of joint score heads with sufficiently
restrictive common-price masks or another strict comparator,
using the same candidate in the winner, local and relative
exterior bounds. None of the mask conclusions implies shape
or localization for arbitrary stationary winners.

### Geometric restriction in the uncovered inner annulus

Let \(D=\gamma_2(A\ne T)\le1/1000\) in the chosen alignment
and let \(A\) be an actual balanced stationary winner at
\(r\in[9/10,19/20]\). Each price difference satisfies
\[
                        |\beta_i-\beta_j|<94D                 \tag{SQ2}
\]
when \(D>0\). To see this, use both sides of the appropriate
reference ray with tangent coordinate \(z\in[1/2,1]\)
and inward depth \(0<t<24D\). The Gaussian mass on each
side exceeds \((3/25)(39/100)24D>D\), so the corresponding
original label persists on a set of positive measure for
the candidate. Both labels obey the winner rule there.
The reference score difference has norm at most
\((5/2)24D\), by the Gaussian convolution Lipschitz bound
and the exact vanishing of the pair score on the line.
The score contrast perturbation on either patch is at most
\[
          2D\,\frac{\exp((1+(24/1000)^2)/2)}{1-(19/20)^2}<34D .
\]
This follows from the exact Mehler maximum in (RN1)
and the two-label contrast error of absolute value at
most two on the mismatch set. The persistent labels on
both sides give (SQ2).

If \(0<D\le1.5\cdot10^{-5}\), every misassigned point
in \(B_2\), outside null sets, has inward depth at most
\(352D\) from its reference transfer plane for that pair.
The exact reflected score floor (DT1) with \(H=1/10\)
is at least \((7/10)\min(t,1/10)\). By (SQ2) and the
same Mehler maximum at \(|x|\le2\), the actual winner
requires this quantity to be less than
\([94+2e^2/(1-(19/20)^2)]D<246D\). The resulting
depth cap controls the compact core of the uncovered
near-simplex annulus. At these distances the proof
still needs a relative energy estimate that handles
the unclassified exterior of \(B_2\).

[Exact reflected score floor](THREE_CELL_LAYERED_TRANSFER_BASIN.md)
· [Mehler estimates for score contrasts](THREE_CELL_ROBUST_WINNER_NEIGHBORHOODS.md)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_sq1_common_price_masks.py
~~~

[Directed mask comparison](check_three_cell_sq1_common_price_masks.py)
· [Stationary rounding and SQ1](THREE_CELL_STATIONARY_QUANTILE_COVER.md)
· [Compact-core comparison, B17](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band)
· [Previous robust polar-grid comparisons](THREE_CELL_ROBUST_WINNER_NEIGHBORHOODS.md)
· [Local basin](THREE_CELL_LAYERED_TRANSFER_BASIN.md)
