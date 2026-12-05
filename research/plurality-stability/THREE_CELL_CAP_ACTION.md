# Sharp cap agreement from a circular score path

The circular cap comparison below gives an explicit angular penalty for
nearby width vectors, including unequal widths far from \(1/3\).
It applies to fragmented slices. The proof uses the three cap scores
as a single path in the label simplex.

## An explicit two-circle comparison

Use turns on the circle. Let \(P,Q\) be ordinary three-label
partitions of widths \(p,q\). Write \(S_c(P,Q)\) for their
agreement pairing with the unnormalized cap kernel
\(1_{\{|x|_{\mathbb T}\le c\}}\), where \(0<c<1/2\).
Put \(C=2c\), \(d=p-q\), and choose parameters
\[
 0<b<1/2,\qquad 0<\theta\le (1-b)/2,\qquad
 K=\max\left\{\frac2{1-b},\frac{1-b}{1/2-b}\right\},
 \qquad
 L=\frac{3(1-\theta)}{4\theta(1-b)}+(2+K)\theta.
\]
If \(\operatorname{osc}d\le3bc\) and \(\min_i q_i\ge LC\), then
\[
 S_c(P,Q)\le 2c-3c^2-\frac13|p-q|^2.                         \tag{CA1}
\]
The independently centered-arc value is \(2c-3c^2-|p-q|^2/4\),
so the angular compatibility loss is at least \(|p-q|^2/12\).
A pair of consecutive triples attains (CA1).
Either slice can supply the width floor. For instance
\(b=\theta=1/3\) permits \(\operatorname{osc}d\le c\) and
\(\min q_i\ge(17/2)c\).

To compute the independent value, use
\(L\ge 3/(4\theta)-3/4+4\theta>2\).
Since \(d\) has sum zero, \(|d_i|\le2bc<c\). Both widths and
their complements exceed \(c\), and
\(2c<p_i+q_i<2-2c\). At shifts \(|x|\le c\) the centered overlap
of a label is \((p_i+q_i)/2-\max\{|d_i|/2,|x|\}\).
Its integral gives the stated independently centered value.

## The score-path estimate

For the fixed partition \(Q\), let \(u_i=k_c*1_{Q_i}\).
The sliding cap integrals are 1-Lipschitz because their derivative
is the difference of the indicator at the two moving endpoints.
They satisfy \(0\le u_i\le C\), \(\sum_i u_i=C\), and
\(\int u_i=Cq_i\). Take the centered prices
\(\beta_i=-2d_i/3\), so \(\operatorname{osc}\beta\le bC\), and put
\[
 \alpha_{ij}=1+\frac{\beta_i-\beta_j}{C},\qquad
 G_i(u)=\sum_{j\ne i}\alpha_{ij}u_j,\qquad G(u)=\min_iG_i(u).
\]
Since \(G=C-\sum_i\beta_i u_i/C-\max_i(u_i-\beta_i)\), the
price bound on the choice of \(P\) gives
\[
           S_c(P,Q)\le C+\beta\cdot(p-q)-\int G(u).             \tag{CA2}
\]
For \(i,j\) define
\[
 e_{ij}(v)=\min\{\alpha_{ij}(C-v),\alpha_{ji}v\},\qquad
 E_{ij}=\int_0^C e_{ij}(v)\,dv
       =c^2-\frac{(\beta_i-\beta_j)^2}{4}.
\]
Pointwise on the score simplex,
\[
 G(u)\ge \tfrac12\bigl(e_{ij}(u_i)+e_{ji}(u_j)\bigr).           \tag{CA3}
\]
If \(i\) wins, the right side is at most
\(\alpha_{ij}u_j+\alpha_{ij}u_k/2\), with \(k\) the third label.
Its gap to \(G_i\) is at least \((1/2-3\beta_k/(2C))u_k\).
The winner \(j\) is symmetric. If \(k\) wins, bound the right
side by \((\alpha_{ji}u_i+\alpha_{ij}u_j)/2\).
The gap to \(G_k\) is then at least
\((1/2+3\beta_k/(2C))(u_i+u_j)\).
Both coefficients are nonnegative because \(|\beta_k|\le2bC/3\).

We claim \(\int G(u)\ge E_{12}+E_{23}+E_{31}\).
Otherwise \(\int G<3C^2/4\). On the complement of
\(H_i=\{u_i\ge(1-\theta)C\}\) one has
\(u_i\le (1-\theta)G/[\theta(1-b)]\).
If \(i\) wins, use \(G_i\ge(1-b)(C-u_i)\). If another
label wins, its cost includes \((1-b)u_i\).
Integration and the width floor give
\[
       |H_i|\ge q_i-\frac{3(1-\theta)}{4\theta(1-b)}C
                         \ge(2+K)\theta C .                  \tag{CA4}
\]
Choose a maximum point \(\tau_i\) for each \(u_i\), with
\(u_i(\tau_i)=C-\delta_i\), \(0\le\delta_i\le\theta C\).
The three points are distinct and split the circle into
three cyclically oriented segments.

From \(\tau_i\) to \(\tau_j\), use the signed calibration
\(J_{ij}=(-e_{ij}(u_i)u_i'+e_{ji}(u_j)u_j')/2\).
It is at most \(G\) by (CA3) and \(|u_i'|,|u_j'|\le1\).
Its integral is at least
\(E_{ij}-(\alpha_{ij}\delta_i^2+\alpha_{ji}\delta_j^2)/2\).
Indeed \(u_j(\tau_i)\le\delta_i\), \(u_i(\tau_j)\le\delta_j\),
and the omitted endpoint portions of the integrals of the
tent functions are bounded by their linear endpoint branches.
In the sum, label \(i\) costs at most \(A_i\delta_i^2\),
where \(A_i=(\alpha_{ij}+\alpha_{ik})/2=1+3\beta_i/(2C)\).

On \(H_i\), label \(i\) is a priced winner, since
\(u_i-u_j\ge(1-2\theta)C\ge bC\).
On its outgoing segment, \(G-J_{ij}\) is at least
\(\alpha_{ij}\delta_i(1+u_i')/2\), using the high branch of
\(e_{ij}\) and \(C-u_i\ge\delta_i\).
On the incoming segment the bound is
\(\alpha_{ik}\delta_i(1-u_i')/2\).
On the opposite segment the winner-\(i\) gap in (CA3)
gives \((A_i-1/2)\delta_i\).
Put \(\gamma_i=\min\{\alpha_{ij}/2,\alpha_{ik}/2,A_i-1/2\}\).
The derivative terms on the two adjacent segments telescope
after clipping \(u_i\) at \((1-\theta)C\), each costing at
most \(\theta C\). Thus the integrated residual on \(H_i\)
pays
\[
 \gamma_i\delta_i(|H_i|-2\theta C)
       \ge A_i\delta_i^2.
\]
Here (CA4) and \(\delta_i\le\theta C\) suffice because
\(A_i/\gamma_i\le K\). For the adjacent ratios use
\(2A_i/\alpha_{ij}=1+\alpha_{ik}/\alpha_{ij}\le2/(1-b)\).
For the opposite ratio use
\(A_i/(A_i-1/2)\le(1-b)/(1/2-b)\).
The high sets are disjoint, so the residuals pay all the
omitted endpoint costs. This contradicts the strict inequality
assumed for \(\int G\). In (CA2), use
\(\sum_{\rm cyclic}(\beta_i-\beta_j)^2=3\sum_i\beta_i^2\),
which proves (CA1).

For equality let \(Q\) be three consecutive arcs. Its cap
scores travel the three full edges of their simplex at speed
one in each transferring coordinate, with pure plateaus
because \(q_i\ge2c\). The priced winner switches at displacement
\((\beta_j-\beta_i)/2\) from a reference \(i,j\) boundary.
The third score cannot win on that transition because
\(\operatorname{osc}\beta<C/2\).
With these winners the width changes are \(-3\beta_i/2=d_i\).
The transitions attain the action bound and the winner
integral attains (CA2).

## Full angular kernel and the .95 comparison

For each width pair, select any union of compatible cap
intervals \([c_-,c_+]\) on which (CA1) applies.
For \(k(z)=e^{az}\), \(z=\cos(2\pi x)\), the angular deficit
is at least
\[
 \frac{|d|^2}{12}\sum_{[c_-,c_+]}
              \big(e^{a z_-}-e^{a z_+}\big),\qquad
              z_\pm=\cos(2\pi c_\pm).
\]
Use the cap layer cake and nonnegative deficits on the
other caps. The same proof applies to any nondecreasing
remainder after extracting an angular polynomial.

Extracting \(a e^{-a}z\) leaves such a remainder.
With the (DG34) sharp first-moment bound
\(\Gamma_{\rm sharp}(p,q)\), the additional deduction beyond
the cap-only deduction is at least
\[
 a e^{-a}\left(
   \Gamma_{\rm sharp}(p,q)-\frac{|d|^2}{12}\sum(z_--z_+)
          \right)_+ .
\]
When the bracket is nonpositive the cap-only comparison
applies. The displayed deduction pays for the extracted
derivative on all selected caps before adding the first-mode
gain. The positive coefficient uses the
[separable first-mode kernel (GAC3)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md).

On the existing 48-annulus
[balanced profile](three_cell_shifted_midpoint_trial.json), use
\(b=j/100\) for \(1\le j\le49\) and
\(\theta=\min(2/5,(1-b)/2)\), merging overlapping intervals.
At \(r=.95\) the directed cap deduction is greater than
\(3.5758\cdot10^{-5}\), and the additional first-mode deduction
is greater than \(2.7525\cdot10^{-5}\).
The cap calculation keeps 260 positive polar degrees.
The first-mode calculation uses the gamma panel masses and
the two-dimensional Gram witness (DG34).
The linked replay applies both deductions to the order-two
[midpoint comparison](THREE_CELL_SHIFTED_MIDPOINT.md) and
gives an upper bound less than \(-6.42\cdot 10^{-6}\) for
every actual partition with these widths.

## Limit of the explicit cap range

The score-path theorem cannot use a cap beyond
\[
 c_*=\frac{1}{6(2\sqrt3-3/4)} .
\]
Indeed \(L\ge 3/(4\theta)-3/4+4\theta\ge2\sqrt3-3/4\)
and the smallest width is at most \(1/3\).
Even paying the full interval \([0,c_*]\) on every radius pair
does not handle the singular trial from
[the infinitesimal aligned-arc obstruction](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)
at \(r=.98\).

To quantify this limit, let \(h(t)=t^{-1/2}-\sqrt\pi\) and
\(\xi=r\cos(2\pi c_*)\). The maximal deduction available from
these caps at quadratic order on this direction is bounded by
\[
 \frac1{12}\iint W\bigl(e^a-e^{a\cos(2\pi c_*)}\bigr)
   (h(t)-h(s))^2\,d\nu(t)d\nu(s)
   =
 \frac23\bigl((r-1)Z(r)-(\xi-1)Z(\xi)\bigr),
\]
with \(Z\) and \(W\) as in (LO1)–(LO2). The equality follows
by expanding the squared difference. Its diagonal integral
uses \(I_{-2,0}(r)-I_{-2,0}(\xi)\), and its off-diagonal
integral uses \(I_{-1,-1}(r)-I_{-1,-1}(\xi)\).
The same bound for bounded truncations tends to this value
by dominated convergence in the difference kernel.
The checker gives a deduction below \(.100\), whereas
the aligned coefficient is above \(.142\).
Thus the comparison that charges only the (CA1) caps is
insufficient on some balanced bounded perturbations near
the constant widths at this rate. Larger caps from (AC1) are
available in its near-balanced regime.

[Directed checker](check_three_cell_cap_action.py)
· [First-moment witness (DG34)](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#proposition-dg8-sharp-first-moment-penalty-near-balanced-profiles)

    .venv/bin/python -B research/plurality-stability/check_three_cell_cap_action.py --linked
