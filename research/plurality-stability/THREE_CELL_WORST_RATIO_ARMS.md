# Finite arms at a minimum of the disagreement ratio

Use the [single worst witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
to either a strict or an equality failure. Write \(r=\cos\theta\),
\(\sigma=\sin\theta\), \(e=\sqrt{2(1-r)}\) and
\(\alpha=N_A(\theta)/N_T(\theta)\). The conclusions below
are necessary conditions on **this witness**. They do not
assume connected cells, local graphs or a junction.

* For \(\theta\le10^{-24}\) set
  \[
        a=4000\theta^{1/3},\qquad
        M=\sqrt{2\log(10^{-22}/\theta)},\qquad L=M-|p|.
  \]
  In \(B_M\) there is exactly one adjusted triple tie \(p\),
  with \(|p|<2a\). It is regular, and three simple arms with
  distinct fixed tags continue from it to the circle of radius
  \(M\). Each has length at least \(L\).
* For \(\theta\le10^{-30}\), the first \(L\) units of these
  three arms contain **the entire essential interface** in
  \(B_{M/2}\). For example \(M/2>3\) at \(10^{-30}\).
  Backtracking of the selected arms remains possible.

Here \(10^{-165}<\theta\) by [the unrestricted near-one interval](THREE_CELL_COVERAGE.md#unrestricted-intervals),
since \(e\le\theta\). Thus \(3<M<26\) in the first assertion.
A single comparison bounds the arclength excess, all additional
surface interactions, and the shortfall of \(\alpha\) from one.
The bound still allows a positive shortfall.

## Relative repair for arbitrary replacements

The following estimate has a larger scope. Take a balanced
planar maximizer \(A\) at \(0<\theta\le.001\). Let \(B\) be
**any** ordinary planar three-partition with mass vector \(b\),
and \(D=\|b-(1/3,1/3,1/3)\|_1/2\le.003\). Then
\[
 N_A(\theta)\le \exp(200D)N_B(\theta),\qquad
 S_r(B)-S_r(A)\le 200D N_A(\theta)\le100eD.                  \tag{FA1}
\]
There is no
closeness assumption on the assignments. This matters when
recolorings cancel each other's volume errors.

We can assume \(N_B<N_A\le N_T\). For \(q=\cos(.25)\), the
rotation chain at steps of angle at most \(\theta\) gives
\(N_B(.25)\le3(.25+\theta)/(2\pi)<.120\). Thus the volume
directions of [RR5](THREE_CELL_RANK_ROUNDING.md#uniform-repair-by-changing-the-density)
still work. Indeed for any centered unit label vector the
variance under \(b\) is at least \(1/3-D-2D^2\), and subtracting
the Dirichlet form costs at most \(N_B(.25)\). This gives
\(H_B\succeq .2 I\). With \(c=(1/3,1/3,1/3)\) we have
\(v=H_B^{-1}(c-b)\), \(b_0=|v|\le5\sqrt2 D\le8D\).
Use \(h,V\) from RR5, so
\[
 \int 1_B h\,d\gamma=c-b,\qquad
 \operatorname{div}_\gamma V=-h,\qquad
 \|h\|_\infty\le b_0,\quad\|\nabla h\|_\infty\le4b_0,\quad
 \|V\|_\infty,\|DV\|_\infty\le2b_0.
\]
Use the flow in reverse time, from density \(1+h\) to 1:
\[
      W_t=-V/(1+(1-t)h),\qquad 0\le t\le1 .
\]
The continuity equation shows that the image \(B_t\) of
the original sets has mass vector \(c\) at time one. Since
\(b_0\le.024\), the quotient rule gives
\[
 \|DW_t\|_\infty\le2.4 b_0,\quad
 |\operatorname{div}_\gamma W_t|\le1.24 b_0,\quad
 |x\cdot W_t(x)|\le 5.13 b_0 .
\]
For the last bound use \(x\cdot V=\operatorname{div} V+h\).

Pull the joint probability of unequal labels back by this
flow in both variables. At the current pair \(x,y\), the
logarithmic derivative is the sum of the two Gaussian divergences
plus
\[
 \frac r{1+r}\big[x\cdot W_t(x)+y\cdot W_t(y)\big]
 -\frac r{\sigma^2}(x-y)\cdot(W_t(x)-W_t(y)).
\]
Its absolute value is at most
\(b_0(7.61+2.4|U|^2)\), \(U=(x-y)/e\).
The bounded smooth velocities and bounded derivatives permit
differentiation by domination at each fixed \(r\), even for
measurable labels. In particular no perimeter is needed.

Write \(N=N_{B_t}(\theta)\). The transported masses differ from
\(b\) in total variation by at most \(1.24b_0/2\), integrating
the absolute mass derivatives and summing. Therefore
\(N\ge(1-r)(1-\sum_i\gamma(B_{t,i})^2)\ge.65(1-r)\) by the
Hermite series. On the disagreement event the integral of
\(|U|^2\) is at most \(7N\). Indeed the fixed-set identity
in [RR6](THREE_CELL_RANK_ROUNDING.md#selection-and-the-weighted-disagreement-of-a-maximizer)
gives \(2N+2(1-r)S'_r(B_t)+(1-r)(J-2N)/(1+r)\), with
\(J\le2\) and \((1-r)S'_r(B_t)\le N\).
Hence \(|\partial_t N|\le25b_0 N\).
Integrate and apply optimality to the balanced endpoint.
The second inequality of (FA1) uses \(1-\exp(-200D)\le200D\)
and \(N_T\le3\theta/(2\pi)<e/2\).

## A density estimate with physical radius

Let \(x_0\) be any winning point of label \(i\), including
a tie, for a maximizer satisfying (R) of RR1. Assume
\(e(1+|x_0|)\le10^{-6}\). Put \(V(R)=|\{z\in B_R:
 x_0+ez\in A_i\}|\) in ordinary area. Then
\[
        V(R)\ge R^2/400,\qquad
        4e\le eR\le 10^{-4}/(1+|x_0|).                       \tag{FA2}
\]
This adapts [the disk comparison DP1](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md#dp1-a-weighted-cut-lower-bound-at-every-volume)
and [the radial integration in WD1](THREE_CELL_LARGE_WINDOW_PHASE_DENSITY.md).
The improvement in physical radius comes from (FA1).

Let \(b_*^2=1-e^2/4\) and let \(\phi_b\) denote the planar normal
density with coordinate deviation \(b\). Divide the joint density
in noise coordinates by \(e^2\phi_{b_*}(x_0)\), including the
Jacobian of the change of variables. It becomes
\[
 K(x,x+z)=\phi_1(z)
  \frac{\phi_{b_*}(x_0+e(x+z/2))}{\phi_{b_*}(x_0)} .
\]
For \(|x|\le R\) the ratio is below \(1.01\exp(|z|/100)\)
and above .99 when \(|z|\le5\). Expand the exponent as
\(-[x_0\cdot w+|w|^2/2]/b_*^2\) with \(w=e(x+z/2)\).
Also \(\phi_1(x_0+ex)/\phi_{b_*}(x_0)<1.01\), since the extra
positive exponent is at most \(e^2|x_0|^2/(8b_*^2)\).

For \(s\le R\) write \(E_s\) for the subset defining \(V(s)\)
and \(L(s)=\int_{E_s\times(A_i^{(e)}\setminus B_s)}K\), where
\(A_i^{(e)}\) denotes the label in noise coordinates. The
physical changed mass of \(E_s\) is at most \((eR)^2/2<.003\).
Average recoloring \(E_s\) to each rival. By counting both
orders of crossing pairs, the average gain after normalization
is \(\int_{E_s\times E_s^c}K-3L(s)\).
The same disk comparison as DP1, using just the .99 lower
bound on \(|z|\le5\), and (FA1) give
\[
 .83\min(V(s),\sqrt{V(s)})\le 3L(s)+101eV(s).
\]
Since \(e\sqrt{V(s)}\le\sqrt\pi\,10^{-4}\), the last term
costs at most \(.02\min(V(s),\sqrt{V(s)})\).
A pair crosses for a set of radii of length at most \(|z|\),
so \(\int_{R/2}^R L(s)\,ds\le1.3 V(R)\) by WD1's Gaussian
first-moment bound. This proves
\[
 V(R)\ge (R/10)\min(V(R/2),\sqrt{V(R/2)})\qquad(R\ge8).
\]
At the center the winning score exceeds \(1/4\) by RR17.
In noise coordinates the conditional mean has norm at most
\(e|x_0|/2\), the deviation is \(b_*\), and the mass outside
\(B_4\) is less than \(\exp(-9/2)\). The conditional density
bound gives \(V(4)>1\). On \([4,8]\) this implies (FA2),
and the recurrence propagates it by doubling.

## Automatic entry on a growing disk

Return to RR8 with \(\theta\le10^{-24}\), in the simplex frame
of RR7. Let \(\Delta_i(x)\) be the difference of the largest
reference linear score and score \(i\). This function is
1-Lipschitz. For a winning label \(i\) at \(x\) put \(d=\Delta_i(x)\).
For \(4e\le b\le\min(d/2,10^{-4}/(1+|x|))\), (FA2) implies
\[
 421000\theta\ge L_1(A)
   \ge d b^2 \exp(-|x|^2/2)/5600 ,\qquad |x|\le M.              \tag{FA3}
\]
Indeed the score gap on the ball is at least \(d/2\), and
its Gaussian density is at least \(\exp(-|x|^2/2)/7\).
Two consequences are
\[
 \begin{array}{ll}
 d<a & (|x|\le1),\\
 d<.002|x| & (1\le |x|\le M).
 \end{array}                                                    \tag{FA4}
\]
For the first violation take \(b=a/2\), which is at most
\(2\cdot10^{-5}\). For the second take
\(b=10^{-4}/(1+|x|)\), and use
\(t/(1+t)^2\ge26/729\) for \(1\le t\le26\) and
\(\exp(-M^2/2)=10^{22}\theta\).
Both choices make the lower bound in (FA3) exceed the upper.

The least reference label has gap at least
\(\sqrt3|x|/2\). Thus a triple tie must have \(|x|<2a\).
On \(|x|=.05\), the least reference label at \(x\) has gap
above .03 throughout \(B_{.01}(rx)\). By (FA4) it is absent
there, and its probability throughout the width homotopy is
below .05. Hence [the PM8 degree argument](THREE_CELL_PREDICTOR_MASSES.md#one-actual-junction-and-three-finite-tagged-arms)
applies with this new boundary proof. RR17 gives
\(|\beta|\le195N_T<10^{-4}\), so there is exactly one adjusted
triple in \(B_M\). The derivative there is invertible. The
[finite tagged-arm continuation](THREE_CELL_FINITE_TAGGED_ARM_ENTRY.md#a-circle-degree-test-supplies-all-three-finite-tagged-arcs)
now supplies the three paths up to their first hits of \(\partial B_M\).
A pair germ cannot return to its only junction, and it cannot
end at a singular binary point by G20. This proves the first assertion.

## Keep the tail and the common shift in the surface comparison

Write the three selected arcs as \(x_i(s)=p+u_i(s)\),
\(0\le s\le L\), at unit speed, indexed by **tags** in this
section. Use
\[
  D_i(s)=s^2-|u_i(s)|^2,\quad D(s)=\sum_iD_i(s),\quad
  S(s)=\sum_i u_i(s),\quad
  G=\int_0^L\phi(s)D(s)\,ds ,
\]
where \(\phi\) is the standard scalar normal density. Let
\(E_{\rm rest}\) be the contribution in (OA2) of ordered pairs
with at least one endpoint off these selected pieces. All its
coefficients are positive. We claim the **joint** bound
\[
 (1-\alpha)\sigma S'_r(T)+\sigma E_{\rm rest}+.025 G
            \le 10^{11}\theta^{2/3}+2\cdot10^{22}\theta .       \tag{FA5}
\]
The two powers come from the displacement and the finite
cutoff, respectively. All constants here are uniform down to
the lower noise length in the statement.

Use the finite-square version of [OA9–OA11](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#quadratic-loss-at-a-common-displaced-junction).
Its marginal \(w(s)=\int_0^L(2J_d+J_o)(s,t)\,dt\) satisfies
\[
               .1\phi(s)\le \sigma w(s)\le .5\phi(s).
\]
Indeed \(0\le J_o\le J_d\) and \(2\pi\sigma J_d\) is the
bivariate normal density of correlation \(r\).
The conditional mean \(rs\) belongs to \([0,L]\), so the
conditional mass there is at least \(\Phi(L/\sigma)-1/2>.49\).
The loss from omitting the complement of the reference square,
after multiplication by \(\sigma\), is at most
\(3\int_L^\infty\phi(s)\,ds\le 2\cdot10^{22}\theta\).
Use both orders of the tail, \(L>2\) and \(M|p|<.003\).

The pointwise exponent comparison OA10 on this square gives
a gain of \(\int_0^L wD/(1+r)\) before translation.
Translation adds the linearized contribution
\(-\int_0^L w(3|p|^2+2p\cdot S)/(1+r)\). This uses
\(\exp(z)\ge1+z\) on the **combined** exponent. Since
\(S'_r(A)=\alpha S'_r(T)\) by RR8 and
\(S'_r(A)\ge\mathcal J_r(A)\) by OA2, we obtain
\[
 (1-\alpha)\sigma S'_r(T)+\sigma E_{\rm rest}+.05G
 \le 2\cdot10^{22}\theta+\tfrac34 |p|^2
                         +|p|\int_0^L\phi|S|.                 \tag{FA6}
\]

To bound the last integral we need the angular positions
only at **one** common arclength. Choose \(u\in[.5,.9]\)
with \(D(u)\le10G\), since \(\phi>.25\) there. Write
\(\omega_i\) for the corresponding outward reference ray.
Both labels of tag \(i\) are winners at \(x_i(u)\in B_1\).
By (FA4) their normal reference coordinate has magnitude
at most \(a\), and their distance to the positive ray is
at most \(2a\). Indeed for negative tangential coordinate
\(s'\) the third reference label exceeds the lesser incident
score by at least \(\sqrt3|s'|/2\).
Consequently
\[
   |u_i(u)-u\omega_i|\le 2(2a+|p|)+\sqrt{D_i(u)},\qquad
   |S(u)|\le24a+\sqrt{30G}.
\]
The first inequality compares to the closest point on the
reference ray and uses \(u-|u_i(u)|\le\sqrt{D_i(u)}\).
Since the three reference directions sum to zero, the
arclength estimate of OA4 yields, for every \(0\le s\le L\),
\[
 |S(s)|\le 2s(24a+\sqrt{30G})+\sqrt{30G}+\sqrt{6sD(s)}.
\]
Use the estimate forward when \(s\ge u\), and reversed,
multiplied by \(s/u\), when \(s<u\).
Integrating against \(\phi\) and using Cauchy–Schwarz
gives at most \(20a+12\sqrt G\).
Insert this in (FA6), use \(|p|\le2a\) and
\(24a\sqrt G\le.025G+5760a^2\), and obtain (FA5).
In particular the arm directions satisfy
\[
 \sum_i\int_0^{1/2}|x_i'(s)-\omega_i|^2\,ds
                 \le 60 G+768a^2.                             \tag{FA7}
\]
Integrate to \(u\) instead. Each integral becomes
\((D_i(u)+|u_i(u)-u\omega_i|^2)/u\).
This controls total squared misalignment, allowing short
subarcs with substantial turning.

## No unselected interface in the inner half

First, every closed regular binary loop contained in \(B_M\)
has length greater than .02. We spell out the dependence on
the enclosing radius since \(M\) can be larger than the
fixed disk of [KC6](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk).
Let \(l\) be its length, \(x=r l^2/(4\pi^2\sigma^2)\),
\(\beta_*=(1-r)/(2(1+r))\). By KC7,
\[
 F(x)=\sqrt{2\pi x}\exp(-x) I_0(x)
            \le \sqrt r\exp(\beta_* M^2)\le1+400\sigma^2 .
\]
For \(x<.26\), KC1 and the enclosing radius \(l/4\)
would give \(1\le 2r\phi(1)\exp(\beta_*M^2+\pi^2 x/4)<1\).
For \(.26\le x\le1\), KC7's logarithmic derivative test
bounds \(F\) below by its smaller endpoint value, above
\(1.001\) by \(I_0(x)\ge1+x^2/4\).
For \(x\ge1\), put \(t=2\sqrt{x}\sin(\psi/2)\) in the angular
integral. For \(Z\) a scalar standard normal,
\[
 F(x)=\sqrt{2/\pi}\int_0^{2\sqrt{x}}
          \frac{\exp(-t^2/2)}{\sqrt{1-t^2/(4x)}}\,dt
 \ge 1-\Pr\{|Z|>2\sqrt{x}\}
       +\frac{\mathbb E[Z^2\,1_{\{|Z|\le2\}}]}{8x}
 >1+\frac{.03}{x}.
\]
Indeed the tail is at most \(\phi(2\sqrt{x})/\sqrt{x}<.054/x\).
The truncated second moment exceeds .73 by integration by
parts and \(\Pr(Z>2)\le\phi(2)/2\).
Thus \(x>.03/(400\sigma^2)\), implying \(l>.02\).

If an unselected regular edge meets \(B_{M/2}\), it supplies
a single-tag segment of length .02 in \(B_{M/2+.02}\)
disjoint from the selected pieces except possibly at endpoints.
Indeed the only junction in \(B_M\) has all its germs selected,
so the rest continues either to the boundary, to one of the
three truncation points, or around a closed loop. For a piece
following a truncation point, continue **forward** to its first
exit from \(B_M\). All endpoints on the outer circle are at
distance at least \(M/2\) from the starting point. The closed
loop case was just checked.

Integrate the self-interaction of the first .01 units of
this segment against the following \(\sigma\) units at each
point. In the Euclidean arclength kernel the joint density
is
\[
 \frac1{4\pi^2\sigma^2}
 \exp\left(-\frac{|x|^2+|y|^2}{2(1+r)}
           -\frac{r|x-y|^2}{2\sigma^2}\right).
\]
The exponent is at least \(-M^2/8-1\) by \(M<26\).
With the same-tag coefficient two this forces
\[
      \sigma E_{\rm rest}>10^{-4}\exp(-M^2/8)
                     =10^{-4}(10^{22}\theta)^{1/4}.
\]
This exceeds the right side of (FA5) for every
\(\theta\le10^{-30}\), as seen by division by \(\theta^{1/4}\)
and checking the upper endpoint. Essential boundary points are
limits of regular edges, which proves the second assertion on
the open disk.

The result gives long finite arms and bounds the energy of
everything else. It does not show that the junction is centered
or that these arms are radial graphs. A proof still needs to pay
the common-shift and tail terms of (FA6) relative to the actual
deformation, or to obtain a sharp comparison by a different
argument. For larger angles the entry to the degree test
remains a separate issue.

## Verification

The [scalar checker](check_three_cell_worst_ratio_arms.py) verifies
the constants at their bounding endpoints using Arb, including the
two Bessel regimes and the cutoff comparison. The flow, covering
and surface arguments are analytic. The rank input has its own
[directed replay](check_three_cell_posterior_rank.py).

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_worst_ratio_arms.py
```
