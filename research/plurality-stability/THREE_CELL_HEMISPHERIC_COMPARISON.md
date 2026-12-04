# Gaussian comparison for hemispheric label supports

Let the reference three-cell simplex \(T\) in the plane have
unit sector bisectors \(c_0,c_1,c_2\). Suppose a balanced
measurable partition satisfies
\[
                 A_j\subset\{x:c_j\cdot x\ge0\}
                 \quad\text{up to null sets for every }j.       \tag{HC1}
\]
On \(9/10\le r\le91/100\), its noise stability is at most that of
\(T\), with equality only on the simplex orbit. The support
condition permits disconnected or fragmented cells. An unrestricted
maximizer on the band either is a simplex or violates (HC1) for
every aligned regular triple of hemispheres.

## Polarization inside the allowed supports

First maximize over the balanced fractional assignments with the
stated support restrictions. They form a weakly compact subset
of \(L^2(\gamma_2)^3\), and the quadratic objective is weakly
continuous by compactness of \(T_r\). A maximum is ordinary
because otherwise two label functions take positive values on a
common nonnull set. Restrict to a subset where both are bounded
below by the same positive constant and split it into two
equal-mass parts. Transferring a small equal mass between the labels
with opposite signs on the two parts gives an admissible two-sided
variation. It preserves supports and balance. Strict positivity of
the OU spectrum gives strict convexity in this variation, which
contradicts maximality of the fractional midpoint.

Fix an incident pair \(i,j\), and measure angles from its forward
reference ray with \(j\) in the counterclockwise direction. The
allowed angular supports of \(i,j,k\), the last being the
spectator, are
\[
 [-5\pi/6,\pi/6],\qquad [-\pi/6,5\pi/6],\qquad
 [\pi/2,3\pi/2],
\]
read modulo \(2\pi\). For any reflection \(R_\theta\) about
angle \(-\pi/6<\theta<\pi/6\), take a reflected pair
\(x,R_\theta x\) at angles \(\theta+\psi,\theta-\psi\), where
\(0<\psi<\pi\). Put \(h=1_{A_j}-1_{A_i}\).
If the second point has label \(j\), then
\(\theta-\psi\ge-\pi/6\) and
\(\theta+\psi\le2\theta+\pi/6<\pi/2\), so the first point cannot
be a spectator. Likewise, if the first point has label \(i\),
then \(\theta+\psi\le\pi/6\) and
\(\theta-\psi\ge2\theta-\pi/6>-\pi/2\), so the second cannot
be a spectator. The angle ranges exclude any additional
periodic copy except on null boundaries. Thus a reversal
\(h(x)<h(R_\theta x)\) always consists of label \(i\) at \(x\)
and label \(j\) at \(R_\theta x\). Swapping them is admissible
for the hemispheres. It also preserves both labels' masses.

Swap all reversed orbits for this reflection simultaneously.
With \(v=\mathbf e_j-\mathbf e_i\), the label difference
\(1_A(x)-1_A(R_\theta x)\) is \(-v\) on the reversed set.
After swapping it is \(+v\) there. The even label sums and the
odd interactions between two swapped orbits are unchanged.
The change of each remaining odd interaction pairs \(2v\)
with a difference whose dot product with \(v\) is nonnegative.
The coefficient of this interaction is the positive reflected
Mehler difference \(M_r(x,y)-M_r(x,R_\theta y)\) inside the
positive halfplane. On the fixed relative sector
\(7\pi/18<\psi<5\pi/12\), the two reflected contrasts are
ordered and differ by at least one. Indeed the positive angle
lies strictly between \(40^\circ\) and \(105^\circ\),
where label \(i\) is forbidden, and the negative angle lies
strictly between \(-105^\circ\) and \(-40^\circ\), where
label \(j\) is forbidden. At least one of the two also avoids
the spectator's hemisphere. This gives strict gain whenever
a positive mass of reversed orbits is swapped. Therefore
\(h(x)\ge h(R_\theta x)\) almost everywhere at a maximizer.
[The folded Mehler identity](THREE_CELL_GLOBAL_POLAR_CHART.md#balanced-polarization-outside-the-compact-disk)

Integrate this conclusion over \(\theta\).
The coordinates \(\theta=(\alpha+\beta)/2,\ \psi=(\beta-\alpha)/2\)
cover all pairs \(-\pi/6<\alpha<\beta<\pi/6\). Fubini gives
\(h(R,\alpha)\le h(R,\beta)\) for almost every angular pair
on almost every radius \(R\). Within this angular interval
the values are binary. A binary function satisfying this ordering
is a single step up to null sets, by comparing its lower-valued
points with its earlier higher-valued points. Outside the three
pair intervals each angular position is forced to use its reference
label by the support restriction. Hence on almost every circle
the restricted maximizer consists of exactly three cyclic arcs,
whose boundary angles have displacements in
\([-\pi/6,\pi/6]\). The total spread is at most \(\pi/3\).
No regularity of the initial cells was used.

## A spread of \(\pi/3\) in the angular energy comparison

Use the exact balanced polar interpolation of (PH1) and the
arbitrary central assignment of (WP2), with standardized radius
\(q_0=3/250\). For any balanced three-arc partition off this disk
with a common range of angle displacements of length
\(W=\pi/3\), these identities apply after the common rotation
gauge. Transferred angular intervals have disjoint interiors
since \(2W=2\pi/3\). Angular differences in the same-ray term
are at most \(W\tau\), and angles in the different-ray term
are at least \(2\pi/3-W\tau\) in circular distance. Put
\(a=.90,\ b=.91,\ k=axy\) in standardized radii. Use
\[
 A(x,y)=\int_0^1(1-\tau)e^{k(1-W^2\tau^2/2)}\,d\tau .
\]
For \(B(x,y)\) use the positive time-integrated upper kernel with
exponent \(a x y\cos(2\pi/3-W\tau)\) when the cosine is
negative, and \(bxy\cos(2\pi/3-W\tau)\) when it is positive.
This applies both to two exterior radii and to the interactions
with the central reference assignment, which has displacement
zero during the interpolation.
Weighted Jensen gives \(A\ge \tfrac12\exp(k(1-W^2/12))\).
Also \(B\le\tfrac12\exp(kb/(2a))\), since the cosine is at most
\(1/2\). Thus \(A-B\) is positive for positive radii.

On a product panel with endpoint products \(k_-=a x_-y_-\) and
\(k_+=b x_+y_+\), use \(A(k_-)\) and the following upper bound
for \(B\). Divide \([0,1]\) into four intervals of length
\(1/4\). On each let \(u\) be the chord of the cosine function.
On the first two intervals this is an upper bound by convexity.
On the last two add \(W^2/(8\cdot 4^2)\), the interpolation error
bound from the uniform second derivative. With \(u_1\) the
upper endpoint of the resulting affine function,
\[
   \rho xy\cos(2\pi/3-W\tau)
       \le k_-u(\tau)+(k_+-k_-)(u_1)_+
       \quad(a\le\rho\le b)
\]
throughout that product panel. The checker uses the exact
integral of \((1-\tau)\) times the exponential of this affine
function. Thus the finite kernels provide a lower estimate for
the same-ray term and an upper estimate for the different-ray
term before applying the angular Hessian.

## Directed tail and mass probes

The row denominator on \(x\le70\) is computed by summing
these directed step differences over the finite panels and eleven
central panels. The difference on each such product is strictly
positive by the replay. On the omitted source pieces one can use
the continuous \(A-B\), already positive. The resulting finite
row \(D(x)\) satisfies
\(D(x)\ge e^{a^2x^2/2}\min(x,1)/12500\) by the checked panel
guards. For \(x>70\), keep the continuous \(A,B\).
On \(y\in[ax-1,ax+1]\), the bounds
\[
 A\ge (3/8)e^{k(1-W^2/8)},\qquad
 B\le \tfrac12e^{kb/(2a)}
\]
give \(B/A\le e^{-3k/10}\). This uses the checked
scalar guard at \(k\ge a70(a70-1)\). Factoring out \(e^k\),
the lower same-ray factor is \(F(kW^2/2)\) with
\(F(g)=\int_0^1(1-\tau)e^{-g\tau^2}\,d\tau
\ge9/(32(1+\sqrt g))\). Since \(\sqrt{kW^2/2}\le .71x\)
on the selected \(y\)-interval, integration gives
\(D(x)\ge e^{a^2x^2/2}/2\) by the same row calculation
as the wide comparison. The continuous and mixed finite-tail
quadratic kernels are bounded by \((3/4)e^{axy}\).
Completing the Gaussian square in the Hilbert–Schmidt integral
gives the exponent \((1-a^2)^2/(2(1+a^2))>.0099\).
With the indicated denominator \(12500\), the directed tail
bound is still \(10^{-6}\) in operator norm. The omitted
mass-probe and mixed-error norms are below \(10^{-30}\).

Use the two radial operators \(C_0,C_1\) from the wide
comparison, with the full signed ordinary-mass correction.
The finite replay completes the negative square in the
signed term before charging the small interval variation in
the mass probes. The remaining one orthogonal mass direction
is checked at both endpoints as in the
[high polar comparison](THREE_CELL_HIGH_POLAR_COMPARISON.md#a-sharper-interval-bound-for-the-mass-correction).
The finite matrix upper is \(0.9988\) on the entire band.
The mixed central-error probe square is at most \(0.0012\).
With the combined tail allowance \(2\cdot10^{-6}\), the upper
coefficient is therefore less than one:
\[
         .9988+(3/4)(.0012)+.000002=.999702<1 .
\]
The remaining central regret supplies the strict \(m^2/100\)
term of (WP2). Hence equality in the full comparison requires
zero exterior shifts in the centered rotation gauge and no
actual change in the central disk. This proves the claimed
strict comparison for the enlarged arc class, and the preceding
polarization then proves (HC1) for arbitrary ordinary partitions
in its scope.

## A uniform allowance for departures from the hemispheres

For an actual balanced maximizer on the band it suffices to have
\[
           \delta=\sum_i\gamma_2(A_i\cap\{c_i\cdot x<0\})
                     \le10^{-220}.                            \tag{HC2}
\]
This very small explicit tolerance gives one way to combine the
hemispheric comparison with the directed winner basin.

First change each forbidden label to its reference label. This
changes mass \(\delta\). The three uniquely allowed angular
regions and the three pairwise overlaps have Gaussian mass
\(1/6\) each. On the cyclically oriented overlap \(e\), let
\(b_e\in[-1/12,1/12]\) be the mass assigned to its receiving
label minus \(1/12\). Every label's imbalance is the difference
of its two incident \(b_e\). The absolute imbalances after the
initial change are at most \(\delta\). Replace the \(b_e\) by their
median, assigning exactly those new masses inside the overlaps.
The total mass changed by this correction is
\(\max b_e-\min b_e\le\delta\). This gives an ordinary balanced
hemispheric \(B\) with \(d(A,B)\le2\delta\), where \(d\) between
partitions denotes their Gaussian label mismatch. Put
\(\varepsilon=S_r(T)-S_r(B)\). The stability change between
two partitions is at most twice their mismatch by the union
bound at the two Gaussian endpoints, so
\(0\le\varepsilon\le4\delta\).

For each reflection in the first part, let \(E_\theta\) be
its reversed positive-halfplane set for \(B\). The whole swap
is a balanced hemispheric competitor, with gain at most
\(\varepsilon\). Keep only its interaction with the forced
ordering witness at radii between \(1\) and \(2\) in the relative
angle interval \((7\pi/18,5\pi/12)\). That witness has Gaussian
mass greater than \(1/200\). Restrict the swapped endpoint to
radius in \([10^{-8},9]\) and relative angle
\(\psi\ge\eta=10^{-32}\).
On these pairs \(M_r(x,y)>10^{-140}\), from the lower exponent
\[
 -\frac{.91(9)(2)+.91^2(9^2+2^2)/2}{1-.91^2}>-301
\]
and the prefactor \(1/(1-r^2)>1\). The reflected factor
\(1-\exp[-2r(x\cdot n)(y\cdot n)/(1-r^2)]\) is at least
\(10^{-40}\). Indeed \(x\cdot n\ge10^{-8}\eta/2\) and
\(y\cdot n>1/2\). The ordered interaction formula thus gives
\[
      \gamma_2(E_\theta\cap\{10^{-8}\le |x|\le9,\ \psi\ge\eta\})
                         \le10^{182}\varepsilon .             \tag{HC3}
\]

Sort each of the three angular overlap intervals on each radius
to a single switch, retaining each label's angular mass. This
produces a balanced arc partition \(B_{\rm arc}\).
If the angular Lebesgue mass of mistakes on either side of
one sorted switch is \(b\), the two sets of mistakes give
at least \(b^2\) of inverted angular pairs. Pairs with angular
separation below \(2\eta\) have area at most \(4\eta\).
For the rest, the change of variables
\((\alpha,\beta)=(\theta-\psi,\theta+\psi)\) has Jacobian two.
By (HC3), after averaging over radii in \([10^{-8},9]\), the
inverted angular pair area is at most
\(4\eta+32\cdot10^{182}\varepsilon\) per overlap. Cauchy–Schwarz
bounds its angular label mismatch contribution by the square
root of this expression divided by \(\pi\).
The remaining radial mass is less than \(10^{-16}\), so
\[
 d(B,B_{\rm arc}) <
   10^{-16}+\sqrt{4\eta+32\cdot10^{182}\varepsilon}
   < 3.1\cdot10^{-16}.
\]
It follows that \(S_r(T)-S_r(B_{\rm arc})<6.3\cdot10^{-16}\).

To turn this into distance, use the proved arc comparison in
its common rotation gauge. Put \(Q=\sum_e\|\sqrt{(1-r^2)D}\,w_e
\|_{L^2(\nu)}^2\) and let \(m\) be the central mismatch.
The directed margin gives a deficit at least
\(.001192Q+m^2/100\). The mass probe satisfies
\[
 \|\mathfrak a\|_2^2 \le .19\,(12500)\int_0^\infty
        \frac{x}{\min(x,1)}e^{-.076 x^2}\,dx
   \le .19\,(12500)\left(1+\frac{1}{.152}\right)<20000
\]
by the pointwise row bounds. The arc mismatch to the rotated
reference is at most \(m+\sqrt3\,\|\mathfrak a\|_2\sqrt Q\).
Thus the deficit is at least \(9\cdot10^{-9}\) times the squared
mismatch to the orbit, using
\((m+\sqrt3\|\mathfrak a\|_2\sqrt Q)^2\le2m^2+120000Q\).
In particular \(A\) lies within \(3\cdot10^{-4}\) of the
centered simplex orbit. The
[directed maximizer basin](THREE_CELL_LARGER_WINNER_BASIN.md)
on \([.90,.91]\) therefore identifies \(A\) with a simplex.

[Wide comparison and central remainder](THREE_CELL_WIDE_POLAR_COMPARISON.md)
· [Directed checker](check_three_cell_hemispheric_comparison.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_hemispheric_comparison.py
~~~
