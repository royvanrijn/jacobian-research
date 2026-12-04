# Through-crossing shell fit and an earlier exterior cutoff

The estimates below compose with the existing near-one comparison
to show unrestricted balanced three-cell Gaussian optimality and
uniqueness in every dimension at least two for
\[
                     1-\tfrac12\,10^{-1346}\le \rho<1.
\]
The shell fit retains the previous noise-coordinate launch and
bounded observation radii. The exterior comparison starts at
physical tangential coordinate five, with the same length-nine
transition.

## A sharper interval bound for the exterior comparison

For a one-dimensional standard Gaussian pair \(X,Y\) with
correlation \(\rho=1-e^2/2\), \(e\le10^{-6}\), put
\(\sigma=\sqrt{1-\rho^2}\le e\). For any interval \(I\) of
Gaussian measure \(d\),
\[
   \Pr(X,Y\in I)\ \ge\ .48\min(d^2/e,d).                     \tag{CFI1}
\]
If its length is at most \(\sigma\), the joint density
relative to the product of Gaussian marginals is at least
\(\exp(-1/2)/\sigma\) on \(I^2\), by the explicit Mehler formula
in (CT1). For length \(w\ge\sigma\), set \(t=w/\sigma\) and
\(C=\min(.4t,1)\). The density bound \(\phi(0)<.4\) gives
\(\min(d/e,1)\le C\). If the conditional mean lies in the interval,
the conditional probability is at least \(\Phi(t)-1/2\).
Indeed the interval probability is minimized when the mean is an
endpoint. Concavity on the positive half-line and the check at
\(t=2.5\) give \(\Phi(t)-1/2\ge .49 C\).
This handles all intervals containing zero.

Reflect a one-sided interval to \([a,b]\), \(a\ge0\).
If \(a\sigma\le .01\), keep the portion of the first marginal
inside \([a,a+10]\). This retains relative mass at least
\(1-e^{-50}>.999\), by integrating
\(\phi(x+10)\le e^{-50}\phi(x)\) for \(x\ge0\).
For \(x\) in the retained portion the conditional
mean \(\rho x\) can be less than \(a\) by at most
\(.0051\sigma\), since \((1-\rho)x/\sigma\le(.01+10e)/(1+\rho)\).
It cannot exceed \(b\). If it is outside on the left,
comparison to the interval probability with mean \(a\)
costs at most \(.0051\phi(0)\), by differentiating the shifted
interval probability. Since \(C\ge.4\), this costs at most
\(.0051 C\). The joint probability is therefore at least
\(.999(.49-.0051)d C>.48d\min(d/e,1)\).

In the remaining case \(a\sigma>.01\), restrict both endpoints
to the first block \([a,a+\sigma]\). It retains relative
Gaussian mass at least \(1-e^{-a\sigma}>.009\), using
the same normal tail-shift bound as in (CT1).
On its square the joint density relative to the product is at
least \(\exp(-1/2+\rho a^2/(1+\rho))/\sigma\).
Since \(a>10\), the coefficient after squaring the retained
mass fraction exceeds \(.48/\sigma\).
This proves (CFI1), including infinite intervals by limits.

## An asymmetric cutoff with the same transition length

Set \(A=5\), \(W=9\), and use the cosine-sine transition on
\([A,A+W]=[5,14]\), with the same angle derivative bound
\(8/(5W)\). Take the annular graph window
\(I=[A/2,A+W+1/100]=[2.5,14.01]\) and its normal
rectangle half-width \(W/16=9/16\). The exterior change
is supported in the tubes with tangent coordinate \(s\ge A\).
The old unbounded tube confinement beyond physical radius
\(9/2\) therefore suffices for every exterior change, and the
bounded chart supplies the rest of the graph description.

Use the same exterior energy, with the regret reserve
\(e^2 A^2L_O\) and the sorting cutoff \(q_A\). For \(e\le10^{-18}\),
the conditional sign expectation in (CT3) on \(s\ge A\) is
at least \(.39e A\). Keep the near and far terms in that
estimate as in (R17). With \(z=\mathcal B/(eV)\) its
upper envelope is \(\sqrt z\) for \(z<1\) and \((z+1)/2\)
for \(z\ge1\). Hence \(z\ge2\cdot .39 A-1=2.9\).
The diagonal cost is at most \(1.28e V\).
By (CFI1), reserving \(.005\mathcal B\) leaves squared-profile
coefficient at least \((.48-.005)2.9-1.28=.0975\)
for a binary profile. Averaging the two merges as in
(CT5)--(CT6) gives half that coefficient on \(e(V_0+V_1)\)
and half the reserved coefficient on
\(\mathcal B_0+\mathcal B_1\).
The sorting and third-label terms have coefficient one.

The compression in (CT10) at \(A=5\) has
\(1-\lambda_1(A)\ge e^2 A^2/9\). The logarithm bound used in
(R17) gives this since
\(1/8-1/(4\rho A^2)>1/9\) with room for \(1-u/2\),
where \(u=-\log\lambda_1(A)\).
Keep the same weight \(1/50\) on compression and its
penalty \(.64e(V_0+V_1)\).
The mixed and reference errors use the same absorption,
now with \(18000\exp(-A^2/(12\sigma^2))\le e\sigma/10000\).
Thus the profile energy, squared merge profiles,
sorting and third-label terms, and exterior regret reserve
have coefficients at least
\[
       .002449,\qquad .03472,\qquad .97989,\qquad 1/450,
\]
respectively. For example the squared merge coefficient exceeds
\(.98(.0975)/2-.02(.64)-1/4000=.034725\).
All products refer to the same clipped ordinary partition.

The leading IMS cost keeps its constants \(1.03/W^2\) and
\(2.6/W^2\), since it depends on the derivative of the angle
cutoff, the length-nine transition, and the same conditional
increment bound. The annular core near-diagonal estimate
continues to use at most
\(2(12\pi+46/A^2)<80\), now with the lower tangential
end \(A/2\); the IMS contributions in the two combined
near-energy bounds still use the denominator \(W^2\).
The annular density and fourth-order diagonal rows are
unchanged. The upper support bounds used by the core
Taylor estimate remain valid with the same radius parameter
nine, because the cutoff now ends at \(14\), and the inner
height is constant outside the cutoff region in the vertex
frame. The rotation gauge still has \(\chi=1\) on its fixed
inner interval and uses the same derivative and slope bounds.

The off-window and separated-pair estimates in the
narrow-annulus proof have exactly the same \(1/100\) minimum
separation. The positive tangential buffer at the left of the
transition is \(A/2\). The normal rectangle has its previous
width, and the different pure parts have at least the separation
between \(\sqrt{1+1/16^2} A\) and \(A+W\).
The two exponential rows \(80000\) and \(50000\) in the
narrow-annulus scalar ledger therefore remain valid.
The bounding window \(I\) begins farther from the vertex
than one, so the complete signed-strip chart through tangent
radius one is retained. The exterior-to-core balance
absorption is \(840\overline\Phi(A)E_O\), since only support
to the right of \(A\) contributes. The error in (R12) and
its displacement bound use \(A\) in the exterior regret
conversion \(L_O\le E_O/(eA)^2\).

In (R21)--(R22) the pressure tail uses
\(\tau_A\le\phi(A)(A+2+2/A)/A^2<4.5\cdot10^{-7}\),
since the exterior support starts at \(A\). The core
translation calculation and the triple score probe still use
the same signed strip and estimates. Substitution in the
scalar rows gives
\[
 G+Z\le700900E_C+600E_O,\qquad
 G\le31001E_C+10^{-14}E_O .
\]
For the latter bound use \(e\le10^{-18}\) in its pressure
coefficient. The Taylor estimate (R24) uses these rows and
the invariant core radius-nine bounds. With the old post-gauge
threshold \(6.4\cdot10^{-9}\) and annular tolerance \(10^{-4}\),
the directed checker gives a core coefficient above \(0.00201255\)
and an exterior coefficient above \(0.00191650\), even after
the stated balance and tail losses. Both are positive.
Thus the shortened cutoff comparison has the same strict
equality conclusion as (R23).

## A regular tripod through the three actual crossings

Use the good-shell selection of (GS1) and the same flux
geometry, but only at one regular central radius \(r_*\) in
the selected range \([R/4,13R/50]\).
The inequalities in (AF16), with the explicit bounds (WP4),
supply an old regular tripod of apex \(v_0\) and directions
\(\tau_j\), with offset bound \(H_0=10^{12}Z_*\) at the cut.
This bound need not be small in absolute noise-coordinate
units. The tested rank, apex, and angle bounds are the
explicit ones of (NC1), (AF16), and (WP4). The old reference
orientation is fixed by the first force and differs from each
normalized force by at most \(3\omega\), as in (AF11).

Let \(x_j^*\) be the actual crossing points at \(r_*\) and
write \(x_j^*-v_0=s_j\tau_j+h_j n_j\), with \(n_j=J\tau_j\).
The original offsets satisfy \(|h_j|\le H_0\), while
\(R/5<s_j<R/3\), by the selected radial range, the outgoing
order and \(|v_0-p|<R/1000\). The checker uses
\(H_0<R/100000\). Define a common rotation angle by
\[
                  \tan\theta=\frac{\sum_j h_j}{\sum_j s_j}.
\]
It satisfies \(|\theta|\le5H_0/R\). With the rotated
normals \(n_j^\theta\), put \(r_j=n_j^\theta\cdot(x_j^*-v_0)\).
Then \(\sum_j r_j=0\) by the choice of \(\theta\).
The vector \(p'=(2/3)\sum_j r_j n_j^\theta\) obeys
\(n_j^\theta\cdot p'=r_j\), by the centered regular Gram matrix.
The bound \(|r_j|\le H_0+(R/3)|\theta|\) gives \(|p'|\le6H_0\).
Set \(v=v_0+p'\). The regular rays from \(v\) in the rotated
directions pass through all the \(x_j^*\).
They pass in the outgoing direction since \(s_j>R/5\)
and both the angle and apex corrections are small compared
with that radial distance. The ledger checks
\(|v-p|<R/1000\) with the added \(6H_0\) term.

At this same central circle let \(\tau_j^{\rm loc}\) be the
fitted affine tangent of (BW1). By the first row of (BW3)
the unnormalized force differs from the scalar
\(a_0 W_j\tau_j^{\rm loc}\) by at most
\[
 10^5\sqrt{E_{\rm loc}}+10^4\epsilon_*R+10^3 R^3q .
\]
Indeed use \(\nu_{\rm arc}\ge1/2\), the local gradient bound
\(16\epsilon_*\), and the same depth and arc tail estimates
as in (WP4). In particular this comparison with the
*locally fitted* direction does not include the launch
slope as an additive error. Normalize using
\(|F_j|\ge A_{\rm flux}/2\) with \(A_{\rm flux}>1/200\).
After adding \(3\omega\), bounded by
\(600(3\Delta+\delta_F)\), and the angle correction to the
new rays, the direction difference is at most
\[
 D_{\rm ang}=10^{10}(\sqrt{E_{\rm loc}}+E_{\rm loc}
                   +\epsilon_*R+R^3q)+5H_0/R.                  \tag{TCF1}
\]
The numerical factors follow from the fourth row of (WP4)
and the stated normalization.

Let \(S\) be the shell selection step and \(W_s=S/10\) the
shell half-width about \(r_*\). The selected energy square
contains the tangential interval of half-length \(S\)
centered at the crossing for each arm. The radial graph
derivative on the selected range is in \([.99,1.01]\),
so the tangential coordinate in the locally fitted affine
frame changes by at most \(2W_s\) across the shell, also
after the near-identity change of slope coordinates in (BW1).
Choose the regular flux radius within one unit of the middle of
the radial selection interval of length (4S). The radial
derivative bound puts the whole tangent interval of half-length
(S) plus the force-neighborhood margin (B=2\cdot10^4)
inside that interval, because (1+1.01(S+B)<2S).
Thus \(2W_s\le S/4\) is enough to use (BW1) with
half-length \(S\) and energy \(E_{\rm loc}\).
Relative to the new regular line through the exact crossing,
the shell height is at most
\[
        H=20(1+4W_s^2)\sqrt{E_{\rm loc}}+2W_s D_{\rm ang}.
                                                                  \tag{TCF2}
\]
Project the local affine term onto the new normal and use
(BW1) for the residual to get this bound. This controls the
height by an angular error times the shell width, rather than
by the full annular offset \(H_0\). The new directions
remain within \(1/10\) radians of the launch directions.
Thus the same normal graph projections, pure labels in
cyclic order, and taper geometry used in (TG3) apply.
Their taper centers now equal the actual central crossings.
Both changed sets remain in \(B_Q(v)\), \(Q=21R/80\),
by the inner selected radial range and the new apex bound.

## Composition at noise length \(10^{-673}\)

The committed narrow-annulus result covers \(e\le10^{-687}\).
For the added decades the same coarse entrance and weighted
rounding, with the sharpened clock bound of that proof, give
\(d\le3\cdot10^{133}\sqrt e<10^{-203}\) and
\(\sqrt d<4\cdot10^{-102}\).
Take the near physical patch \(\ell_c=2.4\cdot10^{-90}\)
and far patch \(\ell_f=3\cdot10^{-58}\).
Use the near patch for \(|x|\le1/2\), and the far patch
for \(|x|>1/2\). The near depth and angle tests stay inside
\(B_{0.51}\), where the Gaussian density exceeds \(.13\).
This bound follows from \(2\pi<44/7\) and
\(\exp(u)\le1/(1-u)\) for \(u=(.51)^2/2\).
The near ternary length still meets the explicit (MF8)
physical-size test. Every triple in the bounded chart lies
in \(B_{2d_f}\), and then the near test gives \(|p|\le2d_c\)
with \(d_j=4\cdot10^{-6}\ell_j\). The far binary branch
still has \(|x-p|>\ell_f/2\).

Use normal alignment in \(B_{14.026}\), the outer depth
test within \(B_{14.027}\), and density \(10^{-44}\) in
\(B_{14.028}\). The same elementary exponential test as
in the narrow-annulus proof verifies the latter density.
The depth-test and fitting-ball margins are included in
these radii. In the graph continuation take the far segment
at \(s=14.025\). It lies in \(B_{14.026}\) by the small
near apex bound and the normal extent \(4(d_f+|p|)\).
The annular rectangles through \(s=14.01\), including the
normal half-width \(9/16\) and the same small shifts, fit in
\(B_{14.022}\). The uniqueness of the far crossing therefore
identifies every active tie needed in the chart. The bulk
phase label test can be taken at radius \(14\) instead of
18, and lies in the same depth region. Exterior confinement
still follows from (CF2) and (CF5) with their original scopes.

Keep the launch \(R=(401/100)10^{469}\). Use selection step
\(S=10^8\), shell half-width \(W_s=10^7\), taper length
\(L=10^6\), and the same distance cutoff \(D=1000\).
The localized AF5 bound from the narrow-annulus proof
continues to give the smaller shell energy.
Use the old offset bound in (TCF1) and the new one (TCF2) in
(QT1). The checker gives \(H<6\cdot10^{-272}\).
Combine (QW2), (QT1), and the exact pressure-adjusted repair
(PR1). Apply (QJ6) at the actual defect radius \(Q\).
As in the previous composition, the quadratic repair absorbs
less than \(J/4\). The remaining linear coefficient for
\(\sqrt J\) is less than \(31/100\) of \(51\cdot10^{-54}\).
The squared annular budget divided by the target squared is
less than \(10^{-430}\). Thus the same microscopic fit tolerance
\(\sqrt J<51\cdot10^{-54}\) holds. The existing bounded observation
and chart transfer apply to the pinned cluster, since the
selected radius and cut still contain every observation
disk. The shortened exterior comparison then yields the
stated unrestricted uniqueness and transfers to voting
under the same balanced low-influence hypotheses.

The scalar budgets improve at smaller noise lengths on the
added decade range. The directed earlier-cutoff comparison
is checked uniformly for noise length at most \(10^{-18}\).
Replay from the canonical checkout.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_through_crossings.py
~~~

[Directed and exact-arithmetic replay](check_three_cell_near_one_through_crossings.py)
· [Narrow annular comparison, midpoint weights and local shell forcing](THREE_CELL_NEAR_ONE_NARROW_ANNULUS.md)
· [Explicit core and annular comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Binary tube energy and compression](THREE_CELL_EXTERIOR_TUBES.md)
· [Tapered-shell selection and repair comparison](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
· [Slope estimates and force and moment calibration](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Area alignment and rounding](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
