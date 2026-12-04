# Density-assisted near-one cutoff

The improved density and weighted-packing bounds give
\[
 d\le 2\cdot10^{101}\sqrt e+10^{359}e
\]
after the same preliminary coarse entrance. With that input,
the shortened affine seed, ordinary taper, and prior exact
comparison compose to give unrestricted balanced three-cell
Gaussian optimality and uniqueness for
\[
                       1-\tfrac12\,10^{-1180}\le\rho<1 .
\]
This note records the downstream scalar comparison and the
smaller displacement cutoff used in its stationary price
estimate. The packing certificate is a separate dependency.

## Rebalanced truncation in the CF4 price estimate

Use the same unit force fields as in (CF4), supported in
\(B_4\), with the same volume inverse. Their derivative norms
through order two are at most \(1,60,3000\).
For \(x=w-ez/2,\ y=w+ez/2\), the exact first pullback
derivative multiplier in (CF4) is
\[
 D_e=\operatorname{div}V(x)+\operatorname{div}V(y)
 -\frac{w\cdot(V(x)+V(y))}{2a^2}
 -\frac{z\cdot(V(y)-V(x))}{e},\qquad a^2=1-e^2/4.
\]
Use the cutoff \(|z|\le46\).
The divergence, midpoint, and difference terms give
\[
 P<4\cdot60+5+60\cdot46^2<130000 .
\]
For the spatial Lipschitz bound in \(w\), use the same
two divergence derivatives and midpoint derivative as in
(CF4), and subtract the two derivatives of \(V\) in the
difference term. The resulting bound is
\[
             K\le12000+402+3000\cdot46^2.
\]
The sharp cutoff indicator only depends on \(z\), so does
not increase this Lipschitz constant in the test variable
of (CF4).

The tail argument works at this smaller displacement
cutoff with the same prefactor. On the support of \(D_e\)
the pair density ratio at noise lengths \(e,2e\) is at most
\(16\exp(-|z|^2/4)\). The multiplier is bounded by
\(400(1+|z|^2)\). Since
\(\sup_{q\ge0}(1+q)e^{-q/8}<8\), the pointwise tail
factor is bounded by \(51200\exp(-46^2/8)\) times the
widened density. The sum of the unsigned difference masses
divided by \(e\), for the reference and the candidate,
is at most \(16\) by \(N_{2e}\le4N_e\le4e\) and the two
different label indicators on each discordant pair.
Consequently the discarded normalized integral is at most
\[
 819200\exp(-46^2/8)\le819200\cdot10^{-113}.
\]
The inequality follows from \(46^2/8>(7/3)113\) and the
positive Taylor lower bound \(e^{7/3}>10\).

In (CF4) take \(\lambda=\sqrt d+e\). If the two unsigned
cut comparisons give common variation upper bound
\[
 V_e=4K\sqrt d\,\lambda+1100P\lambda+
                            819200\cdot10^{-113},
\]
then the two first derivatives of Gaussian disagreement
have norm at most \(\sqrt2(e/2)V_e\).
Stationarity contributes a factor \(1/2\) in recovering
the centered prices. The inverse volume matrix has norm
at most \(2\cdot10^5\), so
\(\|\beta\|_2\le(3/2)10^5(e/2)V_e\).
Thus the price normalization is the same as in the
previous composed comparison. Only \(P,K\), and the
discarded tail change.

## Closing the pinning budget

At \(e=10^{-590}\) the improved packing estimate gives
\[
       d<2.01\cdot10^{-194},\qquad
                   \sqrt d<1.42\cdot10^{-97}.
\]
All older downstream depth, orientation and chart
estimates can retain density \(9\cdot10^{-13}\).
The stronger density constant enters the proof through
the improved weighted packing.
Keep the same near and far patch lengths, launch radius
\(R=(401/100)10^{411}\), observation radius \(10^{411}\),
and scalar tolerances of the affine-seed launch.

In the affine seed proof the upper forcing bound in
(AF5) is now \(10^{-586}\). The other seed parameters
remain unchanged. This follows by the same direct
mean, variance and tail estimate at the larger
noise length. The resulting energy bound still has
\(\sqrt E<4\cdot10^{-34}\), so all force calibration and
nested-join hypotheses apply as before.
The ordinary preliminary coarse entrance with
\(\xi=10^{-62}\) and mesh \(10^{-177}\) also holds at
this larger noise length.

Use the same \(10^8\) selected step, \(10^7\) shell
half-width, \(10^6\) taper length and displacement
cutoff \(1000\). The exact relative exterior comparison
starts at five with transition of length nine,
independently of these launch parameters.
Once the quadratic part of the price-adjusted repair
has been absorbed, the checker bounds the remaining
linear coefficient for \(\sqrt J\) by \(35/100\) of
the target \(51\cdot10^{-54}\).
The annular squared charge is less than \(10^{-380}\)
times that target squared.
This gives the same microscopic fit tolerance,
and the existing unrestricted chart, exterior
confinement, and strict equality comparisons apply.
All updated downstream scalar bounds improve as \(e\)
decreases. The affine-seed theorem covers \(e\le10^{-650}\).
Dimension reduction gives the Gaussian conclusion for every
\(d\ge2\), with equality only on the simplex orbit up to
relabeling and null sets. The balanced low-influence voting
transfer applies throughout the resulting interval.

The density-packing replay covers the added decades
and is the input to the downstream check. From the
canonical checkout, use:

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_density_cutoff.py
~~~

For a conditional replay of the downstream comparison
alone under the stated mismatch upper bound, supply
`--pinning-only`. That option skips verification of
the weighted-packing input.

[Density and weighted packing](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Shorter affine-seed launch](THREE_CELL_NEAR_ONE_AFFINE_SEED_LAUNCH.md)
· [Stationary price and exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Through-crossing shell and relative comparison](THREE_CELL_NEAR_ONE_THROUGH_CROSSINGS.md)
· [Composed checker](check_three_cell_near_one_density_cutoff.py)
