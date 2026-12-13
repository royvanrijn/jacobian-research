# Recovering perimeter from interactions across a Gaussian network

Let \(A\) be a balanced planar Gaussian three-cell maximizer at
\(r=\cos\theta>0\), \(0<\theta<\pi/2\), and \(T\) the centered
regular simplex. Put \(h=\sin\theta,\ e=2\sin(\theta/2)\),
\(f=\phi(0)\), \(P_*=3f/2\), and use the standard normal densities
\(\phi,\phi_2\) in one and two dimensions. Write
\[
 N_A(t)=1-S_{\cos t}(A),\qquad W_A=2N_A(\theta)-N_A(2\theta).
\]
The two comparisons used below are
\[
               W_A\le W_T,\qquad S'_r(A)\le S'_r(T),             \tag{C}
\]
where differentiation holds each partition fixed.

**NI1.** At \(h\le.008\) the [surface interaction OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability)
recovers the perimeter of an arbitrary network up to the loss
in (1) below. This only uses maximality. It includes the cost
of short edges for which both endpoints are nearby.

**NI2.** Under (C) and \(10^{-13}\le\theta\le10^{-8}\),
the original partition has first Hermite deficit below \(2100h\)
and linear regret below \(2562h\) in some simplex frame. In this
frame the comparison partition obtained by filling short binary
loops and cutting off the exterior has both regret and integrated
orientation error below \(2.7\cdot10^{-5}\).

**NI3.** Under (C) for \(0<\theta\le10^{-8}\), the maximizer
is the simplex up to symmetries and null sets. In particular
there is no assumption on the existence, valence, separation
or location of junctions, the number of cycles, or the topology
of the exterior. By the [minimum-ratio principle RR8–RR9](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests),
a failure of three-cell optimality or uniqueness forces a
nonsimplex minimum-ratio witness with
\[
                       10^{-8}<\theta<\arccos(.90264).
\]
As in [MR1–MR5](THREE_CELL_RATIO_REGRET.md#results), for any
\(0<t\le10^{-8}\) a failure at \(0<u\le t\) would force a
strict value failure at some \(t<u\le2t\). Indeed maximize the
gain up to \(t\), choosing a nonsimplex maximizer at a tie.
The left derivative supplies the derivative sign, so NI3 forces
the two-step test to fail. The gain then more than doubles.
The unrestricted correlation intervals remain as in the
[coverage table](THREE_CELL_COVERAGE.md).

The key to (1) is to condition on the **first** interface point.
This puts every interaction with nearby interfaces into one
integral. Two Gaussian perimeter inequalities estimate this
integral even when many short edges end in the same disk.
A second use of perimeter, now the flux of constant vectors
inside a ball, turns the integrated bounds into a test at every
winning point. This avoids requiring a complete account of
each individual junction's missing length.

## A row estimate using both incident cells

Use the graph and notation of
[MR4](THREE_CELL_RATIO_REGRET.md#a-necessary-sum-over-trivalent-junctions-at-larger-angles).
Continue through four-valent contacts by pair tag, and cut
at a generic radius in \((11.5,12)\). Let \(P_0\) count once
the Gaussian length in \(B_{11}\) of all open paths and the
cycles of length at least \(20h\). Write
\[
 Z=\frac13\sum_{p\ {\rm trivalent},\ |p|\le11.1}
 e^{-|p|^2/2}\sum_{i=1}^3\min(1,\ell_{pi}/(2fh))
\]
with \(\ell_{pi}\) the full length to the next trivalent vertex
along the incident tag, possibly infinite. Let \(J=h\mathcal
J_r(A)/(2f)\) as in MR (2). We prove
\[
 J\ge e^{-1900h^2}\left[(1-10^{-20})P_0-3f^3 k hZ\right],
 \qquad
 k=\begin{cases}.71& h\le10^{-8},\\ .88&10^{-8}<h\le.008 .
 \end{cases}                                                    \tag{1}
\]
Here and below exponentials use the natural base.

For the first point \(x\) on a retained arc of tag \(ij\) let
\(H_{ab}\) be the Gaussian length of the actual interface of
tag \(ab\) inside \(B_{10h}(x)\), in coordinates \((y-x)/h\)
with density \(\phi_2\). Use all arcs for this second point,
including those on short loops. Put \(H_i=\sum_{a\ne i}H_{ia}\).
Then the local row, with the ratio of distinct-tag to equal-tag
coefficients equal to \(1/4\), is
\[
 R(x)=\frac{H_{ij}+(H_{ik}+H_{jk})/4}{f}
     =\frac{H_{ij}}{2f}+\frac{H_i+H_j}{4f},                      \tag{2}
\]
where \(k\) in a label subscript denotes the third label.

Indeed, keep all ordered pairs at Euclidean distance at most
\(10h\) with at least one endpoint in \(B_{11}\). The equal-tag
density of \(J\) per pair of arclengths is
\[
 \frac f h\sqrt{\phi_2(x)\phi_2(y)}
 \exp\left(-\frac{r|x-y|^2}{2h^2}
 -\frac{(1-r)^2(|x|^2+|y|^2)}{4h^2}\right).
\]
The arithmetic-to-geometric mean ratio for the two densities
is a hyperbolic cosine with argument of modulus at most \(60h\),
since both points are in \(B_{12}\). Use
\(\cosh u\le\exp(u^2/2)\) and \(1-r\le h^2\).
The resulting lower bound uses the arithmetic mean, replaces
\(r\) by one in the distance term, and loses a factor at most
\(\exp(1900h^2)\). By symmetry use only the first density
instead of the arithmetic mean, then restrict the first point
to the arcs of \(P_0\). Thus \(J\ge\exp(-1900h^2)\int R\,dP_0\).
Every ordered pair is counted at most once. In particular we
will use short-loop interactions only to estimate the change
of mass when filling, with no second perimeter credit.

Write \(\bar\Phi\) for the upper standard normal tail.
At an adjusted tie of \(i,j\), each of the two posterior masses
at center \(rx\) lies in \([1/3-.20h,1/2+.30h]\) by
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
and the centered price span below \(.30h\).
Changing the center to \(x\) changes a probability by at most
\(11fh/(1+r)\), by projecting onto the direction of translation.
Thus for both cells the masses with center \(x\) belong to
\([\bar\Phi(z),1-\bar\Phi(z)]\), where
\[
 (z,c)=(.431,.046)\quad(h\le10^{-8}),\qquad
 (z,c)=(.54,.07)\quad(10^{-8}<h\le.008).
\]
By the [Gaussian isoperimetric inequality, Milman–Neeman, Theorem 1.1 with two cells](https://arxiv.org/abs/1805.10961)
each perimeter is at least \(\phi(z)\) in the centered
coordinates. To use the truncated interface alone, intersect
the cell with the radius-ten disk. Its mass drops by at most
\(\exp(-50)\), and the additional boundary costs at most
\(10\exp(-50)\). The profile \(I(m)=\phi(\Phi^{-1}(m))\)
has derivative of modulus less than one on the enlarged mass
interval. Consequently \(H_i,H_j\ge\phi(z)-11\exp(-50)\)
and \((H_i+H_j)/(4f)\ge1/2-c\).

Let \(T_x\) be the sum of \(\bar\Phi(s)\) for the ends reached
within \(10h\) along the current path, at arclength \(hs\).
No artificial end is in reach. For a retained cycle set
\(T_x=0\). Keeping up to \(10h\) in both directions on the
path gives \(H_{ij}/f\ge1-2\bar\Phi(10)-T_x\), by the chord
bound. Hence by (2) and \(R\ge H_{ij}/f\),
\[
 1-R(x)\le 10^{-20}+g_c(T_x),\qquad
             g_c(t)=\min(t,t/2+c).
\]
This concave function vanishes at zero and is subadditive.
For each end \(p\) we therefore pay at most
\[
 hf^2\exp(-|p|^2/2)
 \int_0^{\min(10,\ell_{pi}/h)}
       g_c(\bar\Phi(s))\exp(11.1hs)\,ds .
\]
The integral is at most \(kf\min(1,\ell_{pi}/(2fh))\).
For a short length \(\ell_{pi}\le 2fh\) use \(g_c\le.25+c\)
on this range of probabilities. Otherwise use the chord
\(1+qs,\ q=(\exp(111h)-1)/10\) for the exponential.
The tilted part costs at most \(q/4\) by the first moment of
the normal tail on the positive half-line. For the constant
part use \(\bar\Phi/2+c\) through \(a=1.35\), then the whole
tail, giving the bound
\[
 f-\tfrac12(a\bar\Phi(a)+f-\phi(a))+ac .
\]
Summing yields (1). The argument includes paths shorter than
\(h\) and needs no packing of the endpoint disks.

## Regret and orientation error

Take \(10^{-13}\le\theta\le10^{-8}\) under (C).
[MR5](THREE_CELL_RATIO_REGRET.md#bounding-the-junction-sum-without-separation)
gives \(Z<25.35\). By MR (2), \(J\le P_*-.075h\).
Since \(3f^3(.71)<.136\) and
\(1900h^2+10^{-20}<.000021h\), (1) gives
\(P_0<P_*+3.38h\).

Fill the short cycles and use one label outside \(B_{11}\)
as in [MR3–MR4](THREE_CELL_RATIO_REGRET.md#small-loops-and-the-improved-regret).
The exterior trace of each filled cycle is constant along its
open arcs after continuation by tag. Write \(B\) for the result.
As \(J_s\le J<.6\), those estimates give
\[
 P(B)\le P_*+3.39h,\quad
 D=\gamma_2(A\ne B)<4h,\quad D_1=\int_{A\ne B}|x|\,d\gamma_2<37h.
\]
By [MR (1)](THREE_CELL_RATIO_REGRET.md#a-perimeter-comparison-without-mass-repair),
\(\delta_A=P_*^2-W_1(A)\le600(P(B)-P_*)+20000D^2+1.7D_1
<2100h\).

Use [the balanced polar estimate](THREE_CELL_RATIO_REGRET.md#a-balanced-estimate-for-the-polar-factor)
in its notation. At this larger deficit,
\(4y\le4\sqrt{2P_*\cdot14\delta_A}<.076\).
In the bound for \(Q''\) use .076 in place of .031,
.924 in place of .969, and vertex bound \(.076(2f)/.924\).
The result is below .16, giving \(L(A)\ge2.72y^2\) and
\(L(A)\le1.22\delta_A<2562h\).

Fix this frame of vectors \(c_i\) of pair distance one and write
\(d_i(x)=\max_j(c_j-c_i)\cdot x\). Orient each jump of \(B\)
from \(i\) to \(j\) with unit normal \(n\). By Gaussian
divergence the orientation error is
\[
 \mathcal E(B)=\int_{\rm jumps}[1-n\cdot(c_j-c_i)]\,dP(B)
       =P(B)-P_*+L(B),\qquad L(B)=\int d_{B(x)}(x)\,d\gamma_2 .
\]
Since \(L(B)\le L(A)+D_1\), both \(L(B)\) and \(\mathcal E(B)\)
are below \(\epsilon=2.7\cdot10^{-5}\). This proves NI2.

## Local growth from the flux through a circle

Fix an adjusted winner \(x_0\) of \(A\), including ties.
Select either its one label or a set of two labels containing it.
Let \(U\) consist of the **comparison** points of \(B\) with
one of the selected labels. Suppose every selected label has
depth at least \(d\) at \(x_0\). Put \(R\ge|x_0|\),
\(\rho(t)=\exp(-t^2/2)/(2\pi)\), \(V(t)=|U\cap B_t(x_0)|\)
in ordinary area, and \(v=\sqrt V\). We claim
\[
 v'(t)\ \ge\
 \begin{cases}
 \displaystyle\frac{\sqrt\pi-\epsilon/(\rho(R+t)v(t))}{1+\sqrt3}
         &\text{one label},\\[2mm]
 \displaystyle\frac{\sqrt\pi-\epsilon/(2\rho(R+t)v(t))}{2}
         &\text{two labels}
 \end{cases}                                                    \tag{3}
\]
for almost every radius where \(v>0\).

Indeed the unweighted orientation error in the ball is at
most \(\epsilon/\rho(R+t)\) by nonnegativity. Change the
calibrating vectors in the ball as follows. In the first case
move the selected vector to the midpoint of the other two.
In the second case move both selected vectors to the unselected
vector. The altered orientation error is at least half the
internal perimeter of \(U\) in the first case, and at least
the full internal perimeter in the second. The change in flux
is at most \((\sqrt3/2)V'(t)\) or \(V'(t)\), respectively.
To see this apply ordinary divergence to the changes in the
vectors, constant on each phase, inside the ball. Only the
selected phases have a nonzero change, of norm \(\sqrt3/2\)
or one. Their total trace length on the circle equals \(V'(t)\)
at almost every radius. By the Euclidean isoperimetric inequality
the internal perimeter is at least \(2\sqrt\pi\,v(t)-V'(t)\).
Substitute \(V'=2vv'\) to obtain (3). These fluxes can also be
computed piecewise at transverse circles, ignoring finitely
many contact points.

### A positive starting area

For \(R\le3.29\) and \(.004\le b\le.08\), use the
[radial mass proof of MR2](THREE_CELL_RATIO_REGRET.md#from-the-first-regret-bound-to-three-proper-arms)
at the actual winning label of \(A\). With \(q=1.5(R+b/2)b\)
put
\[
 M=\frac{1.36b(1-\exp(-q))/q-.000070
           -.3\sqrt\pi b^2\exp(q/3)}{6(.411)} .
\]
Then the winning label has Gaussian mass at least
\(\rho(|x_0|)M^2\) in the ball of radius \(b\) for the tests
below. Although the table in MR2 starts at \(b=.06\), its
integral proof applies here verbatim. Indeed the initialization
at \(5000e\) uses the SE1 ball of radius \(10^5e\le.001\).
The remaining integral has positive bracket for
\((R+b/2)b\le.68\), and the .000070 loss is absolute.
Subtract \(D\) and bound the maximum density on the ball by
\(\rho(|x_0|)\exp(Rb)\). Thus we can start (3) at
\[
       v(b)\ge v_0=\sqrt{(M^2-4\cdot10^{-8}/\rho(R))\exp(-Rb)} .
\]
Each displayed test has \(M>0,\ v_0>0\).

### The depth tests

The rows give \(R,d,b\) and a stopping radius \(a\),
**in units of .001**. For one selected label use
\[
\begin{array}{rrrr}
200&118&4&118\\350&168&5&160\\800&290&8&250\\
1500&650&20&400\\2200&1260&40&500
\end{array}
\]
and for two selected labels use
\[
\begin{array}{rrrr}
1300&150&5&150\\1500&200&5&200\\1700&260&10&250\\
2000&310&10&300\\2400&510&10&400\\2700&850&20&500\\
3000&1250&40&650\\3150&1650&60&650\\3260&2100&70&650\\
3290&2350&80&650 .
\end{array}
\]

Here is the finite test excluding every such winner.
Use 40 equal panels \(b=t_0<\cdots<t_{40}=a\). On a panel
bound the speed in (3) from below by inserting \(v_j\) at the
left and density \(\rho(R+t_{j+1})\) at the right. Replace
negative speeds by zero, since area is nondecreasing. Add
that speed times the panel width to get \(v_{j+1}\).
This is a lower bound throughout the recursion by monotonicity.
The regret on \(U\) has pointwise depth at least
\((d-|x-x_0|)_+\), since each depth is 1-Lipschitz. Thus
with \(F(t)=(d-t)\rho(R+t)\),
\[
 L(B)\ge \sum_{j=0}^{39}v_j^2(F(t_j)-F(t_{j+1}))
                 +v_{40}^2F(t_{40}) .
\]
This follows by summing nested-ball lower bounds for the
decreasing integrand, so no difference of two estimated areas
is used. The [directed checker](check_three_cell_network_interactions.py)
gives more than \(3.30\cdot10^{-5}\) for every one-label row
and more than \(4.98\cdot10^{-5}\) for every two-label row.
Both contradict NI2.

## Excluding all extra junctions

Between successive sector bisectors the opposite label has
depth at least \(\sqrt3|x|/2\). Even enlarging each angular
interval by .01 radians at both ends leaves depth at least
\((\sqrt3/2-.01)|x|\). From radius .139 through 2.2 that
exceeds the one-label thresholds, using the left radial
endpoint of each shell. Hence the opposite label cannot win.

Apply the two-label test to the two rivals of an axial label
inside the balls used in MR2. These balls have radius 1.43,
centers at distances \(1.85\le t\le1.85/r\), and directions
within .01 radians of the sector bisector. Enlarge to radius
1.4301 with center distance 1.85. Through radius 1.3 the
depth of both rivals exceeds .15 by projection. From 1.3 on
use the increasing wall-distance bound of MR2, evaluated at
each preceding radius in the two-label table. The checker
verifies the strict margins. Thus these balls are pure and
propagate along the three directions to infinity by MR2.

For precision, in the exterior exclusion of MR2 we have so far
excluded the opposite label only through radius 2.2. Take all
of it in the wedge past radius 2. Its mass \(m\le e^{-2}<1/6\).
At almost every such point the contracted center is at distance
at least .19 from the remaining material of the same label.
For the radial cut use \(2.2r-2>.19\). For a bounding ray use
the pure balls when the projection is at least 1.85, and the
radial bound otherwise. If \(m>0\), [ILC1](THREE_CELL_INTERNAL_CUT.md)
would imply
\[
 m\exp(-.19^2/(2h^2))>(1-r)m(1-m)/54 ,
\]
which is impossible by \(\exp(-x)\le2/x^2\).
Consequently the omission holds up to null sets to infinity,
and the axial strips remain pure.

These are precisely the omissions used in MR2 for the
[three receiver tests RT2](THREE_CELL_RECEIVER_TRANSFER.md#results).
The ball of radius \(3h\) about \(rx\) at \(|x|\ge.14\)
stays above radius .139 with angular deviation below .01.
The two missing probabilities are at most \(\exp(-9/2)\)
and \(\exp(-45/16)\). For the common omitted coordinate on
the distant shell take radius \(1000(1.6h/(1-r))\) as in MR2.
RT2 gives one regular tie in \(B_{.14}\), three proper arms
of distinct tags and only possible additional binary components.
The [single-junction cancellation of MR4](THREE_CELL_RATIO_REGRET.md#cancellation-at-a-single-junction)
now applies to the actual partition under (C), including those
binary components. It forces the simplex. Below \(10^{-13}\)
use [AA1](THREE_CELL_ARM_ALIGNMENT.md). This proves NI3.

For larger angles (1) remains available through \(h=.008\).
The flux tests need more control of orientation and regret
there, and the final signed comparison also uses small noise.
The global conjecture and the value comparison on the next
doubled band remain open.

Run the scalar checker from the repository root with assertions
enabled, using python-flint 0.9.0 with 176-bit Arb arithmetic.
The linked MR checker supplies the unchanged radial and
single-junction constants.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_network_interactions.py
.venv/bin/python -B research/plurality-stability/check_three_cell_ratio_regret.py
~~~
