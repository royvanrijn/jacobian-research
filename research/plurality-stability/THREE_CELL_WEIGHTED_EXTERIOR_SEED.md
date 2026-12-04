# Weighted exterior seeds for Gaussian near-one confinement

Let \(A\) be an actual balanced planar Gaussian noise
stability maximizer. Assume \(e=\sqrt{2(1-r)}\le10^{-35}\)
and \(d(A,T)\le10^{-85}\) for an aligned centered
regular simplex \(T\). Then \(A\) agrees with \(T\)
outside \(B_{9/2}\) off the three ray tubes of aperture
\(1/17\). The conclusion at aperture \(1/16\) after
rotation by at most \(10^{-3}\) is the same as in (CF5).
The larger input distance follows by keeping the
local Gaussian density in the volume repair near
the remote compact seeds.

## Price control and ordinary volume corrections

The argument for (CF2) still gives
\(\|\beta\|_2<10^{-20}e\). Its directional cut estimate
uses coarse alignment only to construct the two
volume directions and to bound the calibration parameter
\(\lambda=\sqrt d+e\) by \(2\cdot10^{-35}\).
Both conditions hold with the stated larger \(d\).
In particular, (CF4) at \(P=4\cdot10^5\),
\(K=2\cdot10^7\), and the unchanged wide-tail correction
still bounds the difference of normalized first
variations by \(10^{-26}\).
The same inverse volume matrix gives the claimed prices.

We extend the phase density conclusion of (DP2) at
exterior centers \(12\le |x_0|\le19\), to physical
radii \(s\le q=5\cdot10^{-4}\).
Work in noise coordinates centered at \(x_0\).
Use \(a^2=1-e^2/4\) and the weighted kernel \(K\)
and marginal ratio \(\Gamma\) from (SL4).
On the comparison disk of physical radius \(s\)
we have \(\Gamma\le2\). This follows by the
exact Gaussian density ratio, using
\(|x_0|\le19\) and \(19q<.01\).
Also \(\phi_a^{(2)}(x_0)<10^{-30}\), since
\(|x_0|\ge12\).

For an ordinary compact replacement of changed
area \(m\) in noise coordinates, use the same
two correcting fields as in (VN7), supported
in \(B_4\) in physical coordinates. Their supports
are disjoint from the replacement disk by distance
greater than \(0.8\). The Gaussian mass change
has norm at most \(2\sqrt2 e^2\phi_a^{(2)}(x_0)m\),
by \(\Gamma\le2\). The inverse mass bound therefore
gives correcting parameter norm at most
\[
 1.2\cdot10^6 e^2\phi_a^{(2)}(x_0)m
 \le 1.2\cdot10^6\pi q^2\,10^{-30}<10^{-12}.
\]
Thus the same inverse box and the same flow derivative
bounds apply. In the interaction of a changed point
with either distant support, the widened conditional
drift is at most \(2e^2(M+1)\), \(M=19\),
as in (VN7). Its Gaussian tail cost is unchanged.
These are the relevant hypotheses for the weighted
part of (VN7); the Euclidean midpoint flattening
after that argument is not used.
After division by \(e^2\phi_a^{(2)}(x_0)\), its weighted
price-adjusted gain bound is
\(1.5\cdot10^{23}e^3\phi_a^{(2)}(x_0)m^2\).
Here the actual local density factor has been retained.

## Phase density on the larger exterior test balls

For a winning label \(i\) at \(x_0\), let
\(E=A_i^{(e)}\cap B_R\), \(V(R)=|E|\), and
\(L(R)=\int_{E\times (A_i^{(e)}\setminus B_R)}K\),
where \(4\le R\le q/e\).
Recolor \(E\) into each of the other two labels
and use the weighted comparison just proved.
The calculation of (JD1), retaining the actual
price size and midpoint density, gives
\[
  \int_{E\times E^c}K
  \le 3L(R)+
   \left(4\sqrt2\|\beta\|_2+
       1.5\cdot10^{23} e^3\phi_a^{(2)}(x_0)V(R)\right)V(R).
\]
Since \(e^2V(R)\le\pi q^2\), the additional term
is at most \(2\cdot10^{-13}eV(R)\).
It costs less than \(\min(V,\sqrt V)/3600\):
when \(V\le1\) use \(e\le10^{-35}\), and when
\(V\ge1\) use \(e\sqrt V\le\sqrt\pi q\).

On pairs with one endpoint in \(B_R\) and normalized
displacement \(|z|\le5\), the midpoint displacement
in physical coordinates is at most \(q+2.5e\).
The exact exponent bound with \(M=19\) gives
\(W\ge .99\). For all \(z\) it gives
\(W\le2\exp(|z|/10)\) by dropping the nonpositive
quadratic term in the exponent.
Thus the disk estimate (DP1) still holds with
the old coefficient \(.83\), and the integrated
edge-cut estimate used in (DP2) still holds with
coefficient four. The raw winner score exceeds
\(1/4\); its conditional Gaussian law has mass
less than \(1/8\) off the noise-coordinate \(B_4\)
and density bounded by one. This gives
\(V(4)\ge1/8\), as before.
The recurrence (DP2), with no other change, proves
\[
           |A_i\cap B_s(x_0)|\ge s^2/16384
                    \qquad(4e\le s\le q).
\]

## Compact seeds and propagation

For centers \(|x_0|\le12\), use the original (DP2)
at the fixed physical test radius \(10^{-16}\).
Its Gaussian density floor on the test ball is
\(10^{-33}\). Any wrong winner with this test ball
contained in its reference phase complement would
therefore cost global mismatch at least
\(10^{-33}(10^{-16})^2/16384>10^{-85}\).

For centers \(12\le |x_0|\le18.31\), use the
larger exterior radius \(q=5\cdot10^{-4}\).
The disk lies inside \(B_{18.32}\), where the
Gaussian density exceeds \(2\cdot10^{-74}\).
A wrong winner with its test disk inside the
reference region of another label would cost
mismatch at least \(2\cdot10^{-74}q^2/16384>10^{-85}\).
Thus the original compact outside-tube rays are pure
from radius \(9/2\) up to \(69/4\), since their depth
is at least \(s/\sqrt{290}\) at radial coordinate \(s\).

For the ball seeds, the centers \(sv\) at
\(69/4\le s\le173/10\) have their closed
radius-\(1.01\) balls inside \(B_{18.31}\).
The entire ball is in the reference phase at depth
at least \((69/4)/\sqrt{290}-1.01>q\).
All their points have physical radius greater than
12. Hence each seed ball is pure by the exterior
test just proved.
Using \(|\beta_i-\beta_j|<e/200\), the Gaussian
ball retention inequality (CF5) propagates the
entire balls by the same dilation \(1/r\).
The starting radius intervals overlap their
successive dilations, and the same angular aperture
argument gives the unbounded conclusion.

The arguments also allow certification from local
mismatch bounds on the displayed test balls in
place of a global \(d\)-bound, provided the centered
prices and the coarse-aligned volume directions
have already been controlled.

[Phase density (JD1)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)
· [Disk comparison and propagation (DP1)–(DP2)](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Weighted part of price-adjusted repair (VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md)
· [Price and rolling-ball estimates (CF2), (CF5)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Directed exterior checks](check_three_cell_weighted_exterior_seed.py)
