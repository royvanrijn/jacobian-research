# Joining several Gaussian correlation slabs from one strict estimate

**MS4.** For \(d\ge2\) and \(0<r\le11283/12500=.90264\),
the regular tripod \(T\) uniquely maximizes Gaussian noise stability
among measurable three-partitions of equal Gaussian masses. Equality
allows orthogonal transformations, label permutations and null sets.
The balanced low-influence voting consequence holds at each fixed rate.

There are two arguments. The first stops at a negative knot and proves
the proposed endpoint \(22563/25000=.90252\) from previously checked
continuum estimates alone. The second keeps the negative width term
in a Gram bound at .9165. This gives a four-slab inequality for every
fixed profile, even one that loses at every knot. A separate rotation
estimate uses an absolute deficit when the relative one is too small.
Neither argument settles the whole interval through .920.

## The same profile at every rate

Write \(G(r)=S_r(P)-S_r(T)\) for an ordinary balanced planar partition.
On the circle of radius \(\sqrt{2q}\), let \(p_i(q)\) be its proportions,
\(f=p-\mathbf1/3\), \(d\nu=e^{-q}dq\). Center the three arcs of these
widths independently on a common ray. Their summed stability minus
\(S_r(T)\) is \(X_r\), with \(G(r)\le X_r\) by circular rearrangement.
Keep these three indicators fixed throughout. Their Hermite series and
the first two differentiated series converge uniformly on this compact
band since the undifferentiated coefficients are summable and the band
lies strictly below one.

Take the [physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
\(\beta_j=\int\phi_j f\,d\nu\) with one labeling in which
\(\beta_1=(x,y-x,-y)\) decreases. Write \(\beta_2=(u,v-u,-v)\),
\(B=|\beta_1|\). By [GP1](THREE_CELL_D900_GLOBAL_PRICES.md)
and [SP92](THREE_CELL_D900_SIGNED_BAND_0920.md) it suffices to treat
\[
  x<.138,\quad y<.115,\quad x/2\le y\le 2x,\qquad
  x\le.115\Rightarrow y<.105,\qquad x\ge.124\Rightarrow y<.0862.
\]
We also have \(\max(|u|,|v|,|u-v|)\le.405\) by SP92. For \(B=0\),
[IB92](THREE_CELL_D900_INNER_0920.md) excludes nonconstant widths.
For constant widths use [equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).

## One left endpoint with two kinds of reserve

**MS1.** Put \(a=.9025\). On the remaining domain
\[
 X_a\le-.0015B^2.                                                   \tag{1}
\]
For \(B>.016\) the same test gives, in addition,
\[
 X_a\le-.0063 B^2\quad\text{or}\quad X_a\le-.00000872.              \tag{2}
\]
For \(B\le.01675\), (1) follows from [CT1](THREE_CELL_D900_CONTACT_9025.md).
For the rest use the 19 single prices at the right endpoint of
[WC1](THREE_CELL_D900_WEIGHTED.md) and all six simultaneous permutations
of the 29 joint prices at the right endpoint of CT1. For a single
price, sort its coefficients increasingly against decreasing
\(\beta_1\). For a joint price keep the second vector in the same
labeling as the first, including on ties.

Start on \([0,1/4]^2\times[-1/2,1/2]^2\). Discard boxes separated
from the domain above or with maximum corner \(B^2\le.016^2\).
The latter suffices by convexity. Each price has a positive
semidefinite quadratic part, retained on adding any of the three
penalties in (1) and (2). For each remaining leaf check one price and
**one choice in (2) for the entire leaf**, along with (1), at its
four or sixteen vertices. Convexity now interpolates both bounds.
In the joint quadratic the mixed coefficient multiplies
\(2\beta_1\cdot\beta_2=(4x-2y)u+(4y-2x)v\).
The checker clears denominators and uses Python integers. Floating
point only nominates a price. Failed boxes are quartered in one pair
of variables. This subdivision gave 16 inner, 778 outside, 353 single
and 11,634 joint leaves. It also checks the overlap below .01675.

## Stopping at a negative knot

**MS2.** Bound (1) suffices for unrestricted uniqueness through .90252.

Let
\[
 (r_0,\ldots,r_4)=(.9025,.906,.9095,.913,.9165),\quad
 s(r)=\sqrt{1-r^2}/r,\quad s_i=s(r_i),\quad L_i=s_0-s_i,
 \qquad Y(s_0-s(r))=s(r)X_r .
\]
On each retained slab suppose \(Y''\ge-2h_i\), \(h_i\ge0\). Integrate
the piecewise constant \(2h_i\) twice with zero initial data to get
\(D\). The derivative of \(Y+D\) is continuous at the knots and
nondecreasing between them. For \(0\le t\le L_j\), convexity gives
\[
 Y(t)\le (1-t/L_j)Y(0)+(t/L_j)\left[Y(L_j)+
 \sum_{i<j} h_i\big((L_j-L_i)^2-(L_j-L_{i+1})^2\big)\right].        \tag{3}
\]
Here we dropped \(-D(t)\le0\). Write
\[
 W_{ij}=\kappa_i\left(1+2\frac{s_{i+1}-s_j}{s_i-s_{i+1}}\right),
 \quad (\kappa_0,\ldots,\kappa_3)=(.00173,.00187,.00203,.00222).
\]
Thus \(h_i=\kappa_i H_i/(s_i-s_{i+1})^2\) contributes \(W_{ij}H_i\).

Suppose \(B>0\) and \(X_r\ge0\) somewhere through .90252 starting
at \(a\). Stop at the first negative \(Y(L_j)\) for \(j=1,2\), or
at \(j=3\) if neither is negative. The first slab contains the
hypothetical competitive rate. Every further retained slab has a
nonnegative left endpoint for this very profile. The conditional
bounds in [TP1–TP2](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md)
and [SC92](THREE_CELL_D900_SIGNED_BAND_0920.md) therefore apply.
Indeed TP1 uses a weak comparison anywhere on the closed slab, and
the TP2 second derivative estimate then holds throughout it. Put
\(z=|\beta_2|^2/B^2\). By SB92, \(0\le z\le32/3\). Take
\[
 H_i=B^2\min\{14,(.8+.5z)/(1-c_i)\},\qquad (c_0,c_1,c_2)=(.740,.755,.791).
\]
In (3) divide by \(B^2\), use (1) at zero and use either zero at the
early stop or \(s_3(.64-.06z)\) at the last knot by SB92. The resulting
upper is increasing in \(t\), and piecewise affine in \(z\). At
\(t=s_0-s(.90252)\) it suffices to check \(0,32/3\) and
\(2(14(1-c_i)-.8)\) for \(i=0,1,2\). The respective upper bounds
for stops 1, 2 and 3 are
\[
 -.000574,\qquad -.000432,\qquad -.0000239 .
\]
All are negative. The planar conclusion transfers as described below.

## Paying for four slabs with one terminal energy

**MS3.** For every balanced profile, throughout \([a,.9165]\), set
\(\lambda=(s_0-s(r))/L_4\). Let \(E=\int w_{r_4}|f|^2\,d\nu\) use the
[AP7 weight](THREE_CELL_SHARP_ALIGNED_PAIR.md) with refinement one.
Then
\[
 s(r)X_r\le(1-\lambda)s_0 X_a+
             \lambda\big(.302B^2-.00029 E\big).                    \tag{4}
\]
In particular no sign hypothesis at an intermediate rate is needed.

At the single rate \(r_4\) use the centered AP7 Gram \(M\), finite
energy matrix \(H\), degree 68, angular cutoff 64 and reciprocal tail.
Let \(v\) be the column of the first physical probe in the radial
coordinates, padded by zeros as in SB92. Directed positive pivots give
\[
 .93 M-MHM+.68(Mv)(Mv)^{\mathsf T}\succ0 .
\]
Congruence by \(M^{-1}\) and Bessel projection bound the finite
contribution by \(.93 E+.68B^2\). The omitted positive tail is
at most \(.0002E\). Subtracting the diagonal energy gives
\[
 X_{r_4}\le .68B^2-.0698 E.                                        \tag{5}
\]
For each of the four TP2 rows \(D_i\) at \(r_i\) the checker compares
\(D_i\le w_{r_4}\) on every common refinement interval. The pieces are
constant or proportional to \(\sqrt q\), so the ratio needs only one
endpoint. Thus \(J_i=\int D_i|f|^2\,d\nu\le E\).

The radial estimates in [SB92](THREE_CELL_D900_SIGNED_BAND_0920.md)
give \(Q_r\le c'_i J_i+\tau'_i B^2\), with \(c'_i<1\) and
\(\tau'_i\le1.077\) on these four slabs. Before imposing competitiveness,
the TP2 curvature calculation charges the nonradial and spectator
parts against \(J_i\) and the radial part against \(Q_r\). In units of
half the squared slab length the sum of coefficients is at most
\(\kappa_i\), of which the radial coefficient is at most
\(.13\kappa_i\) by SC92. Hence (3) applies unconditionally with
\(H_i=E+.13(1.077)B^2\). Now
\[
 C=\sum_{i<4} W_{i4}<.03017,\qquad
 C-.0698s_4<-.00029,\qquad .68s_4+.13(1.077)C<.302 .
\]
Substitute (5) in (3) to prove (4). More generally this argument
works whenever the coefficient of a common energy in the terminal
deficit, after multiplication by the terminal noise scale, exceeds
the integrated curvature charge on that energy.

## Completing the comparison

For the first two CT1 ranges \(0<B\le.012\) the relative reserves at
\(a\) are .0277 and .0327. On the next range reuse the final CT1
annular witness, including its radial schedule, width grid 780 and
density 2000. Re-evaluating the directed inner comparison with the
two indicated norm ranges gives the following uppers on \(X_a/B^2\).

| Closed norm range | Upper |
| --- | ---: |
| \([.012,.0145]\) | \(-.00634\) |
| \([.0145,.016]\) | \(-.00653\) |

Thus (2) holds everywhere under consideration. Put \(b=.90264\).
In the relative case, for \(a\le r\le b\), (4) gives
\[
 s(r)X_r/B^2\le -(1-\lambda).0063s_0+.302\lambda<-.000017 ,
\]
where the increasing upper was checked at \(b\).

In the absolute case return to the **ordinary partition**. Let
\(F=S_r(P)-1/3\) and \(T_0=S_r(T)-1/3\) denote functions of correlation,
so \(G=F-T_0\). Take
\[
 v=.9476,\quad w=2v^2-1,\quad u=.42,\quad
 (h,k,\ell)=(6.17998,.43200,5.81900).
\]
For every integer \(n\ge1\),
\[
 (n/b+h)b^n\le k u^n+\ell(2v^n-w^n).
\]
Check through 49 by rationals. From 50 on,
\((n/b+h)(b/v)^n\) decreases from below \(\ell\), and \(0<w<v\).
Sum against the nonnegative Hermite weights. By the
[two-step rotation inequality](THREE_CELL_ROTATION_SLOPE.md),
\(2F(v)-F(w)\le2/3\), and by [WC2](THREE_CELL_D900_WEIGHTED.md),
\(F(u)\le T_0(u)\). Since \(F(b)\ge F(a)\), the
[tripod formula](THREE_CELL_SCALED_HERMITE_CHORD.md) gives
\[
 F'(b)-T_0'(a)\le k T_0(u)+2\ell/3-h T_0(a)-T_0'(a)-hG(a)
 <.062-hG(a).
\]
By convexity of both centered stabilities and \(1-h(b-a)>0\),
\[
 G(r)\le(1-h(r-a))G(a)+.062(r-a)
 \le -(1-h(b-a)).00000872+.062(b-a)<-3.2\cdot10^{-8}.
\]

This proves the strict planar comparison for all nontripods.
Use [dimension reduction for maximizers, equality and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
and WC2 on the earlier interval. This proves MS4, and the same
transfer proves MS2 without the new terminal matrix or annular tests.
By [CR6](THREE_CELL_CROSS_ROTATION.md) and [IS92](THREE_CELL_D900_INNER_0920.md),
a finite cross-rotation level succeeds on \([a,b]\) with first-weight
cutoff \(9/(8\pi)-1.68\cdot10^{-7}\). Its size remains unspecified.

## Replay

From this directory use Python with NumPy and python-flint, assertions enabled.

~~~sh
python3 check_three_cell_d900_stopping.py --stopping-only
python3 check_three_cell_d900_stopping.py
~~~

The [checker](check_three_cell_d900_stopping.py) pins the three price
files at revision 5a82dcde by SHA-256. The short run checks the price
cover and scalar chord arithmetic. The full run also checks the rotation
inequality, terminal Gram, row comparisons and two restricted annuli.
Both rely on the previous continuum intercept proofs, TP2 and SB92
estimates, outer comparisons, reduction and earlier interval. This is
an internal computer-assisted proof.
