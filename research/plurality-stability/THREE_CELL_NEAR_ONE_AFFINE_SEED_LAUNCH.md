# Affine calibration inside a rough binary collar

The bounds below compose with the through-crossing shell and
earlier exterior cutoff to show unrestricted balanced three-cell
Gaussian optimality and uniqueness in every dimension at least
two for
\[
                        1-\tfrac12\,10^{-1300}\le\rho<1 .
\]
They reduce the microscopic launch and observation radii by 58
decimal exponents relative to the composition at noise length
\(10^{-673}\). The final chart tolerances and the exterior
comparison are unchanged.

## Calibrating one short cut with a coarse long graph

Consider an actual binary tie in a window to which (SC1) and
the smaller support factor in (AA1) apply. Use the actual tie
normal for the coordinates. Take coarse slope \(\Lambda_b=10^{-3}\)
and graph half-width \(4R_b\) with \(R_b=10^{61}\).
The support required by (SC1) is at most
\[
 U_b=10^{137}\bigl(100(4R_b+1)\bigr)^4\Lambda_b^{-4}
                                                 <3\cdot10^{403}.
\]
The graph \(f\) is anchored at the tie with \(f(0)=f'(0)=0\).
Extend it by constant heights past its tangential endpoints.
At every graph point with \(|s|\le2R_b\) the ball of radius
\(R_b\) remains within the graph representation from (SC1).
Indeed the graph height there is at most \(2\Lambda_bR_b\),
and the representation holds in \(B_{4R_b}\).
Thus the price-free slope comparison (AF5) can use agreement
depth \(R_b\), actual center \(|x_0|\le100\), and height
\(2\Lambda_b R_b\) on the comparison interval.
For \(e\le10^{-650}\), its forcing is less than \(10^{-646}\).
This follows from
\[
 2\left[50e+e^2(R_b+\Lambda_b R_b+3/4)
              +(R_b+1)\exp(-R_b^2/2)\right]<10^{-646},
\]
where the factor two bounds \(\sqrt{1+\Lambda_b^2}\).
The checker uses \(\exp(-x)\le 720/x^6\) for the tail.
Apply (AF2) to this coarse graph at half-radius \(R_b\).
The resulting energy satisfies
\[
 E_{R_b}\le \frac{(4/5)\Lambda_b^2}{R_b}
    +8\Lambda_b R_b 10^{-646}<(4\cdot10^{-34})^2.
\]

Let \(a\) be the mean of \(f'\) on \([-1,1]\), the slope
used for the affine frame in (BW1). For comparison, let
\(a_{101}\) be the mean on the cell union for \(M=101\)
in (AF3). The variance there is at most
\(21(101)^2 E_{R_b}/k_*\), with \(k_*>1/8\).
Thus the norm of the slope difference from \(a_{101}\) on
\([-101,101]\) is below \(1310\sqrt{E_{R_b}}\).
Use (AF4) at zero with \(M=1,b=100\) and this same fitted
mean. Since \(\|\phi\|_2<1\), \(\phi(0)>.39\) and
\(\overline\Phi(100)<10^{-100}\), it gives
\[
 |a_{101}-f'(0)|<
       2\bigl(3\cdot10^{-646}+1310\sqrt{E_{R_b}}
                                +4\Lambda_b\,10^{-100}\bigr).
\]
The estimate applies pointwise by continuity of the
actual graph slope. Also
\(|a-a_{101}|\le1310\sqrt{E_{R_b}}\) by averaging on
\([-1,1]\). The actual-frame slope has \(f'(0)=0\), so
\(|a|<3\cdot10^{-30}\).

Take the short calibration cut \(H=10^4\) as in (AA1).
At original tangent coordinate \(|s|\le3H\), the coordinate
\(t=(s+af(s))/\sqrt{1+a^2}\) in the fitted affine frame
has \(|t|\le4H\), still well within \(R_b/4\).
The normal coordinate of the graph in that frame is
\(g(t)=(f(s)-as)/\sqrt{1+a^2}\).
Consequently (BW1) and the slope comparison give, in
the original actual-tie normal frame,
\[
 |f(s)|\le
        (1+|a|^2)\,20(1+16H^2)\sqrt{E_{R_b}}+3H|a|
                        <1.3\cdot10^{-23}.
\]
Both frames are centered at the same actual tie. The
ordinary mismatch with the *actual-tie halfplane* on
\(B_{3H}\) is below \(10^{-18}\), by integration over
length \(6H\). This is stronger than both of the
short-cut mismatch bounds \(18\cdot10^{-27}H^2\) and
\(18(2\cdot10^{-27})H^2\) used in the original launch
and chart force calibrations. Thus (JD5) and (RF2) can
retain their original calibrated normal direction
and first-cut error allowances.

For the longer nested cuts the rough frame itself is
sufficient. At all scales \(t<S_b=10^{52}\), the
coarse graph has two-sided error at most \(2\Lambda_b t\)
from the same actual-tie halfplane in \(B_{2t}\).
This is below the binary mesoscopic error allowance
\(\alpha_b t\) with \(\alpha_b=1/100\).
The first join at \(10H\) keeps depth at least
\(H-6\Lambda_b H-10\alpha_bH>H/2\), using
the rough height on \(B_{3H}\) and the endpoint
error in the second fit. For the later nested cuts
the bounds \(t/10-(2t+t')\alpha_b\ge t/20\)
for \(t'\le2t\) are the same as in (CB4).
All their neighborhoods lie within the coarse graph window
until the first mesoscopic binary fit is available.
The AF2 argument is used solely to calibrate the first
short cut and does not change any joining labels,
calibration frames, or later comparison scales.

Use this construction in both the launch collar and the
bounded-chart binary starts. The chart support can now be
\(S_{\rm ch}=10^{405}\), with arm scale \(10^{410}\) and
observation radius \(10^{411}\). In the far bounded chart,
the physical graph collars still extend well past the
needed binary supports, since
\(\ell_f/(16e)>4S_{\rm ch}\). In the central outgoing-arm
construction a sufficiently distant tie has binary
\(B_{s/16}\), containing \(B_{4S_{\rm ch}}\) for
\(s\ge10^{410}\). The relations to the ternary fit scale
\(10^{203}\) used in this transfer are preserved.
The close case is covered by the same uniform microscopic
fit on the observation disks.

## Physical fit inputs with the actual prices

The preliminary \(d<10^{-8}\) coarse entrance follows by
the same ordinary rounding (UR4) and quadratic Gaussian
perimeter stability (PSR3), using \(M=24\),
\(\xi=10^{-62}\), mesh \(10^{-177}\), and smoothing length
\(10^{-31}\) times the mesh. The normalizing fit input is
\((\xi/256)^2/(2\cdot10^{20})\). The original area and
perimeter deficit inequalities of the entrance test hold
with these parameters at \(e=10^{-650}\), using
\(10^{-29}\) as an upper bound on the square root of the
changed-mass error in (UR4). This stage uses the original
uniform, unpriced (UR3) transfer.

Next apply the weighted packing and rounding (ST0)--(ST1)
with the existing scales and the sharpened clock bound of the
narrow-annulus proof. Keep the two terms in its Young bound
before the last inequality in (ST1). They give
\[
 d\le 2\cdot10^{133}\sqrt e+10^{464}e
           <1.1\cdot10^{-186},\qquad \sqrt d<2\cdot10^{-93}
\]
at the largest noise length \(10^{-650}\).
The underlying inequality is
\(d\le10^{133}\sqrt e\sqrt{1+10^{198}d}\).
Bounding the second square root by \(1+10^{99}\sqrt d\)
and applying Young's inequality to the \(\sqrt d\) term
proves the displayed two-term estimate. The two-term
bound avoids requiring \(10^{331}\sqrt e<1\).

For the final physical chart use (MF8) only after this
coarse estimate. Its stationary price is strictly below
\(10^{-20}e\) by (CF2), since \(d<10^{-119}\).
In the no-flattening part of the proof of (MF8), the
linear replacement cost is therefore at most
\(6\cdot10^{-20}\ell \pi K^2\).
The quadratic replacement cost keeps its coefficient
\(1.5\cdot10^{23}\pi^2 K^4\ell^3\), where
\(\ell K(M+2)\le10^{-12}\).
The sum, divided by \(K^2\ell\), is at most
\[
       6\cdot10^{-20}\pi+
           \frac{.15\pi^2}{(M+2)^2}<1
\]
for the bound \(M=100\) used in the final chart.
The remaining flattening and constant-fill arguments of
(MF8) are unchanged. Thus its tolerance coefficient there
is \(1+67(M+1)\) instead of \(4.56\cdot10^{10}+67(M+1)\).
This replacement is made in the *final* chart physical
fit guards only, not in the initial coarse entrance or
the preliminary weighted packing.

Take near patch \(\ell_c=10^{-81}\) and far patch
\(\ell_f=3\cdot10^{-58}\), retaining the switch at
physical radius \(1/2\) and the densities of the
through-crossing proof. The same depth and angle test
inequalities hold at the new \(d\) ceiling. For the
near ternary windows use \(\xi=10^{-22}\) and
\(\alpha=2\cdot10^{-5}\), which satisfy
\(\xi<9\cdot10^{-13}\alpha^2\).
The larger near physical scale fits its (MF8)
size restriction with the improved price coefficient.
The ternary-to-binary comparison uses the same scale
\(s/1024\), retaining depth
\[
     s[1/10240-(2+1/1024)\alpha]>s/20000 .
\]
The other deep-join and triple-separation conditions in
(BC1) are unchanged at this \(\alpha\), including
\(4\alpha<1\) and \(\alpha S_0\ge4\).
The bound \(|p|\le2d_c\) uses the enlarged near depth
\(d_c=4\cdot10^{-6}\ell_c\), and the signed-strip and
annular continuation geometry is still contained in the
physical chart of the through-crossing proof.

## Composition with the existing exterior comparison

Keep the shell step \(10^8\), shell half-width \(10^7\),
taper length \(10^6\), and interaction cutoff \(D=1000\).
Reduce the common launch to \(R=(401/100)10^{411}\).
The coarse graph calibration above meets the shorter
binary support inclusions for both force calibrations,
and the physical launch scale still satisfies the
original fine ternary fit conditions. In particular
\(R/4>10^{411}+10^8\) so the smaller launch covers every
observation disk of the shorter bounded chart.

Apply the same through-crossing tripod, localized shell
energy, quadratic tangential pinning and exact
price-adjusted repair. The normalized price still uses
(CF4), with the sharper \(\sqrt d\) obtained from the
two-term bound. The changed set lies in \(B_Q\),
\(Q=21R/80\). By (QJ6) the mass factor is now bounded by
\(0.97\cdot10^{620}\sqrt J\).
The quadratic repair as before consumes less than \(J/4\).
The resulting linear coefficient costs less than
\(10^{-27}\) of the target \(51\cdot10^{-54}\), and
the squared annular budget divided by the target
squared is below \(10^{-450}\).
Thus the pinned cut supplies the same common microscopic
model tolerance on the smaller observation domain.
The exterior and core coefficients of the through-crossing
relative comparison, above \(0.00191650\) and \(0.00201255\),
respectively, are independent of this launch change.

The through-crossing result supplies the interval
\(e\le10^{-673}\). For the intervening decades through
\(10^{-650}\), all updated bounds either hold with fixed
physical scales or improve as \(e\) decreases.
Dimension reduction, uniqueness up to rotations,
relabeling and null sets, and the balanced voting
transfer retain the same scope as in the previous result.

The comparison uses directed arithmetic for the exterior and core
coefficients and exact rational arithmetic for the shortened launch and
coarse entrance.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_affine_seed_launch.py
~~~

[Exact and directed checker](check_three_cell_near_one_affine_seed_launch.py)
· [Through-crossing shell and exterior comparison](THREE_CELL_NEAR_ONE_THROUGH_CROSSINGS.md)
· [Area alignment and rounding](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Binary collar construction](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md)
· [Price-free slope equation and affine calibration](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Mesoscopic fitting and Gaussian transfer](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Sharp weighted packing](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
