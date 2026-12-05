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

## The angular comparison at the widened spread

Use the exact balanced polar interpolation of (PH1) and the
arbitrary central assignment of (WP2), with standardized radius
\(q_0=3/250\). For any balanced three-arc partition off this disk
with a common range of angle displacements of length at most
\(W=\pi/3+46/10^6\), these identities apply after the common rotation
gauge. Transferred angular intervals have disjoint interiors.
Indeed each shift has magnitude at most \(W<2\pi/3\), and two
neighboring shifts pointing toward each other have total length
at most \(W\) by the common spread bound. Angular differences in
the same-ray term are at most \(W\tau\), and angles in the
different-ray term are at least \(2\pi/3-W\tau\) in circular
distance. Put \(a=.90,\ b=.91,\ k=axy\) in standardized radii. Use
\[
 A(x,y)=\int_0^1(1-\tau)e^{k(1-W^2\tau^2/2)}\,d\tau .
\]
For \(B(x,y)\) use the positive time-integrated upper kernel with
exponent \(a x y\cos(2\pi/3-W\tau)\) when the cosine is
negative, and \(bxy\cos(2\pi/3-W\tau)\) when it is positive.
This applies both to two exterior radii and to the interactions
with the central reference assignment, which has displacement
zero during the interpolation.
Weighted Jensen gives \(A\ge\tfrac12\exp(k(1-W^2/12))\).
Also \(B\le\tfrac12\exp(k(b/a)\cos(2\pi/3-W))\).
The checker verifies \(1-W^2/12>(b/a)\cos(2\pi/3-W)\),
so \(A-B\) is positive for positive radii.

On a product panel with endpoint products \(k_-=a x_-y_-\) and
\(k_+=b x_+y_+\), use \(A(k_-)\) and the following upper bound
for \(B\). Divide each side of the inflection at
\(\tau=\pi/(6W)\) into two equal parts. On each interval let \(u\)
be the chord of the cosine function. On the first two intervals
this is an upper bound by convexity. On each of the last two
intervals of length \(\Delta\tau\), add \(W^2(\Delta\tau)^2/8\),
the interpolation error bound from the uniform second derivative.
With \(u_1\) the upper endpoint of the resulting affine function,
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
 B\le \tfrac12e^{k(b/a)\cos(2\pi/3-W)}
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
This tolerance combines the hemispheric comparison with the
directed winner basin. A weighted reflection estimate and
overlap-preserving sorting below the same basin improve the
admissible spill to \(7\cdot10^{-25}\).
[Weighted sorting estimate](THREE_CELL_WEIGHTED_HEMISPHERIC_SORT.md)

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

## Widen the allowed label supports for actual maximizers

On the same correlation band, an actual balanced maximizer
is a simplex if each label stays within angle
\(\pi/2+\varepsilon\) of its reference bisector, for
\(0\le\varepsilon\le23/10^6\) in radians. This permits an
ordinary assignment to depart from the reference hemispheres.
The proof sorts only the short intervals containing inversions
and uses the widened angular comparison to keep the sorting
balanced without moving the new switches.

Put \(w_0=\pi/6\) and \(w=w_0+\varepsilon\). In angular
coordinates about a reference ray with label \(i\) clockwise
and \(j\) counterclockwise, the allowed supports of \(i,j,k\)
are
\[
 [-5\pi/6-\varepsilon,w],\quad
 [-w,5\pi/6+\varepsilon],\quad
 [\pi/2-\varepsilon,3\pi/2+\varepsilon],
\]
read modulo \(2\pi\). Thus the overlap for \(i,j\) is
\([-w,w]\). Outside the three disjoint overlaps, the
reference label is forced.

Use reflections about angles \(|\theta|<w_0-\varepsilon\).
For a reflected orbit write its angles as
\(\theta+\psi,\theta-\psi\), \(0<\psi<\pi\). If its
second point has label \(j\), then the unwrapped angle
\(\theta-\psi\ge-w\), and \(\theta+\psi\le2\theta+w<
\pi/2-\varepsilon\), so the first cannot be spectator.
Likewise if the first point has label \(i\), then its angle
is at most \(w\), and the second angle is greater than
\(-\pi/2+\varepsilon\), so the second cannot be spectator.
The chosen range of \(\theta\) also excludes the other
periodic copy of the active label in each argument.
Consequently every reversed reflected orbit for
\(h=1_{A_j}-1_{A_i}\) is an exchange of \(i,j\) and both
endpoints lie in \([-w,w]\). The simultaneous swap of all
reversed orbits is allowed and preserves the masses.

The strict positivity argument of HC1 applies. As an
explicit retained witness, take \(70^\circ<\psi<75^\circ\).
The positive endpoint excludes \(i\), the negative excludes
\(j\), and at least one excludes \(k\) because
\(\min(\theta+\psi,\psi-\theta)\le75^\circ<90^\circ-\varepsilon\).
Their contrast difference is at least one. All other
unswapped contrast differences are nonnegative, and the
reflected Mehler kernel difference is strictly positive.
Thus an actual maximizer has no reversed orbit for these
mirror angles.

After Fubini, on almost every radius any inverted pair
\(-w<\alpha<\beta<w\) must have midpoint outside
\((-w_0+\varepsilon,w_0-\varepsilon)\), apart from a null
set of angular pairs. Its two angles are therefore in one
common endpoint interval
\[
    J_-=[-w,-w_0+3\varepsilon],\qquad
    J_+=[w_0-3\varepsilon,w]
\]
of width \(4\varepsilon\).

## Control the sorting by the adjusted score

For every overlap on each radius, replace the binary labels
by their increasing single switch with the same angular masses.
The mistakes on the two sides of the switch have equal angular
measure, and their product consists of inverted pairs. Thus if
there are any mistakes, both sets lie in the same one of the
endpoint intervals of width \(4\varepsilon\).
The sorted partition is exactly balanced. Its shifts lie in
\([-w,w]\), so their spread is at most \(2w=\pi/3+2\varepsilon\).
This is covered by the enlarged angular energy comparison.

For almost every radius \(R\), if a binary angular fiber has a
nontrivial mistake set relative to its own-mass sort, it contains
a strict inversion inside its one endpoint interval \(J\) of width
\(4\varepsilon\). The adjusted score difference of the two incident
labels is continuous, and cannot vanish on an angular interval
unless it vanishes on the whole circle. In the latter case its
score gap is already zero. Otherwise the ordinary winner labels
at positive-measure positions give strict opposite signs at
some inverted pair. Beyond the upper endpoint of the overlap
the counterclockwise label is forced in a pure angular interval,
and before the lower endpoint the clockwise label is forced.
Thus the actual adjusted score contrast has at least two zeros
in the closure of \(J\). Rolle's theorem gives a zero of the
angular derivative between them.

The directional Hessian norm of the pair score in physical
coordinates is at most \(4\phi(1)r^2/(1-r^2)<4.67\), by the
one-dimensional second Gaussian derivative. Its gradient is
bounded by \(1.76\). The angular Hessian on radius \(R\) is
therefore at most \(M(R)=4.67R^2+1.76R\). With a zero of
the score and its derivative both in \(J\), the absolute score
gap throughout \(J\) is at most
\[
                            16\varepsilon^2 M(R).
\]
The three mass-preserving sort motions change at most
\(12\varepsilon/(2\pi)\) label mass fraction on any radius,
and preserve the exact ordinary balance. The energy-expansion
and price cancellation give
\[
 S_r(A)-S_r(B_{\mathrm{sort}})
 \le \frac{32\cdot12}{2\pi}(4.67\cdot 2+1.76\sqrt{\pi/2})
             \varepsilon^3
 <750\varepsilon^3 .
\]
## Sharpening the arc distance estimate without a new matrix replay

The hemispheric arc comparison in its common rotation
gauge supplies
\[
 S_r(T)-S_r(B)\ge .001192\,Q + m^2/100,\qquad
 d(B,\operatorname{Orb}T)\le m+\sqrt3\|\mathfrak a\|_2\sqrt Q.
\]
Here \(Q\), \(m\), and the ordinary-mass probe
\(\mathfrak a\) are the arc energy, central mismatch, and
normalized probe in HC3. The same probe is controlled
within its existing directed matrix replay.

In the finite probe decomposition in
\(\texttt{check_three_cell_high_polar_comparison.compare}\)
used by the hemispheric checker, let \(A_0\) be the Euclidean
norm of the centered finite mass-probe coefficients, let
\(e_a\) be their interval radius, and let \(t_{\max}\) be the
orthogonal within-panel residual. The replay has
\(A_0<2\), \(t_{\max}<.08\). The common-mode matrix error
contains \(e_2=38e_a^2\), from its literal
\(\eta=1/20\). Its final diagonal is set to zero.
Thus in its factorization check the scalar
\(\texttt{level}+n\,\texttt{residual}+\texttt{rounding}\)
is nonnegative: the last diagonal of the positive
factorized matrix is nonnegative and this sum bounds it
above by the checked residual allowance. In particular
the verified upper level \(<.9988\) implies \(38e_a^2<1\).
This gives, with the negligible existing tail probe
enclosure,
\[
   \|\mathfrak a\|_2^2
       \le (2+1/\sqrt{38})^2+.08^2+10^{-30}<5.
\]
The finite denominator and the mass probe here are precisely
the step row denominator and projection in the original
distance formula. Orthogonality gives the squared-norm
addition of the panel complement. This check uses the
proved numerical replay guard, not a numerically guessed
distance constant.

Cauchy–Schwarz now gives the sharper distance comparison
\[
 d(B,\operatorname{Orb}T)^2
 \le (100+15/.001192)(S_r(T)-S_r(B))
 <13000 (S_r(T)-S_r(B)).
\]

Applying the sharper distance to the sorted partition and adding
the sorting mismatch gives
\[
 d(A,\operatorname{Orb}T)
   \le \frac{12}{2\pi}\varepsilon+
             \sqrt{13000\cdot750}\,\varepsilon^{3/2}
   <\frac1{2500}
       \qquad(0<\varepsilon\le23/10^6).
\]
The directed maximizer basin therefore proves the enlarged
support assertion. For \(\varepsilon=0\) the original
hemispheric comparison already applies.

[Wide comparison and central remainder](THREE_CELL_WIDE_POLAR_COMPARISON.md)
· [Directed checker](check_three_cell_hemispheric_comparison.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_hemispheric_comparison.py
~~~
