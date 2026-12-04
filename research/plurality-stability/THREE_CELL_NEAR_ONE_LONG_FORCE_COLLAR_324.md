# Far orientation from longer force comparisons

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-648}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-324}\), where
\(e=\sqrt{2(1-r)}\). Use the same microscopic launch, binary fitting
scale, and final relative comparisons as in the wider binary-cut
theorem. The change is to recover far chart orientation over a
larger distance than the physical binary fitting scale.

## Long comparisons of short cuts

Keep the far physical binary fitting length
\(\ell_f=3.1\cdot10^{-26}\), its noise-coordinate top scale
\(t=\ell_f/(4096e)\), and \(c=57/100,\alpha_b=.129\) for the binary
cuts. Increase the coarse winner-set depth to \(d_f=1.2\cdot10^{-30}\).
This depth requires only
\[
        d< (2.9\cdot10^{-44})\,d_f^2/16384 ,
\]
where \(d=\gamma_2(A\ne T)\) after alignment. The right side
exceeds \(2.54\cdot10^{-108}\), using the density in \(B_{14.028}\)
and (DP2).

Let \(x\) be an active far tie with \(|x|>1\) and
\(|x|\le14.026\) in physical coordinates. Put \(L=10^{-24}\).
Every tie \(y\) within \(\sqrt 2L\) of \(x\) has the same pair.
The reference arm coordinate at \(x\) is above \(0.99\), since
\(|x|>1\) and \(d_f\) is the upper bound on its signed normal
distance. Hence the spectator is absent in all the short
binary comparison windows about \(x,y\) and in the region
joining their cuts. All the windows, joins, and the depth
balls stay inside \(B_{14.027}\); their phase density tests
stay inside \(B_{14.028}\).

At each of \(x,y\), use the original binary chains to the
cut of half-length \(ct\) through the foot on its fitted binary
line. The endpoints have depth at least \((c-\alpha_b)t\)
in their actual phases. The coarse two-sided comparison
puts them at depth at least \((c-\alpha_b)t-d_f/e\) in the
corresponding convex reference sectors. Join endpoints of
each phase by a straight segment in that sector, then
transfer back to the actual phases. The actual depth along
both joins is at least
\[
        [(c-\alpha_b)-2\cdot4096d_f/\ell_f]t>t/20.
\]
Use (RF1) for this single long join with scale \(R_f=2L/e\).
The endpoints and their depth neighborhoods are already
in \(B_{R_f}\) about \(x\). The two joining lengths sum to
at most \(2[(3/2)L/e+2(c+\alpha_b)t]<32R_f\), and
\(e(8R_f+1)(15+2)<10^{-14}\).

The Gaussian tail in this comparison retains the depth of
the **short** cuts. Since \(R_f/t<10^6\) and \(t\ge S_b=10^{52}\),
\[
 R_f\exp[-(t/20)^2/16]
      \le10^6 S_b\exp[-S_b^2/(16\cdot20000^2)] .
\]
This follows from monotonicity of the weakened function
\(t\exp[-t^2/(16\cdot20000^2)]\) on \(t\ge S_b\).
The added relative force margin is bounded by
\[
 2\cdot10^6\left[
 16(2L+4L^2\,10^{-20})+2L\,10^{-20}
 +10^6 S_b e^{-S_b^2/(16\cdot20000^2)}
 \right].
\]
The factor two allows for the ratio of the two local
midpoint weights, as in the bounded chart. The paired
short calibrations, short chains, and extra long join
still yield oriented-normal difference \(<10^{-14}\)
by the numerical budget of (RF1)–(RF2).

This comparison concerns the ties throughout the square
of half-width \(L\) in the frame of the normal at \(x\).
The score graph argument in (AA2) gives mismatch from a
centered halfplane of at most \(4\cdot10^{-14}L^2\)
inside the inscribed disk. The coarse simplex reference
there is a binary halfplane, possibly shifted. If the
orientation error is at least one tenth of the target
\(6\cdot10^{-12}\), formula (AA2) gives Gaussian
mismatch at least
\[
           (2.9\cdot10^{-44})(6\cdot10^{-13}-4\cdot10^{-14})L^2.
\]
This exceeds \(1.62\cdot10^{-104}\). Thus the depth test,
rather than the angle test at radius \(\ell_f/20000\),
limits the far input. The reference orientations throughout
the chart have their old tolerance. None of these
comparisons requires a binary fit over the longer distance.

## Coarse rounding, the near patch, and pinning

Retain the first unpriced entrance. In the second packing
increase \(\ell_0\) to \(8\cdot10^{-50}\). At the greatest
physical length \(16\ell_0\), its (MF8) tolerance remains
below \((\xi/256)^2/(2\cdot10^{13})\) for \(\xi=6\cdot10^{-7}\),
with all packing and witness guards preserved. Its count
coefficient \(10^9/\ell_0^2\) is below \(1.6\cdot10^{107}\).
Use \(W(4\sqrt{n+1})\le10^{n/77}\), verified at \(n=324\)
and extended by the same derivative estimate. This stays
below \(10^6\) on the required \(324\le n\le367\).
The common clocks and exact translation repair give
\[
 d\le 5\cdot10^{13}e+
           \sqrt{1.44\cdot10^{101}e(1+1.6\cdot10^{107}d)}.
\]
The pre-Young monotonicity gives \(d<4\cdot10^{-112}\) and
\(\sqrt d<2.01\cdot10^{-56}\) throughout the added range.
The same centered-price estimate gives
\(\|\beta\|_2/e<4\cdot10^{-52}\), with pivot \(<5\cdot10^{-53}\).

For the centered patch use \(\ell_c=10^{-42}\),
\(d_c=4\cdot10^{-6}\ell_c\). Its area and phase tests use
their old physical buffers. In (CT1), use
\[
 6\pi(7\cdot10^{-50})+\tfrac32\,10^{23}\pi^2h^2+
             67(|x_0|+h+e)<10^{-24}
\]
for the transfer multiplier, with \(h=2053\cdot16\ell_c\)
and \(|x_0|\le2d_c\). The same multiplier bound holds at
the launch, where \(h=2053\cdot16eR\) and the center is
within the pivot estimate. Both transfer tolerances
and their density guards follow with the old model
parameters. This amended (CT1) estimate only uses the
width and price bounds already obtained by rounding.

With the weighted exterior confinement theorem, all
remaining chart and exterior assumptions of the
wider binary-cut theorem hold. Use its \(R=4.01\cdot10^{210}\),
and the same support, taper, and annular construction.
The replay bounds the pinning linear coefficient divided
by its target by \(10^{-3}\) and retains the original
quadratic allocation. The annular energy divided by the
squared target is below \(10^{-180}\). The strict core and
exterior coefficients stay positive. This proves the
claimed optimality and uniqueness within the stated range,
with the same dimension reduction and voting consequence.

[Wider binary-cut theorem](THREE_CELL_NEAR_ONE_ACROSS_BINARY_CUT.md)
· [Area test (AA2)](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Relative flux (RF1)–(RF2)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#relative-force-comparison-at-bounded-physical-centers)
· [Weighted exterior confinement](THREE_CELL_WEIGHTED_EXTERIOR_SEED.md)
· [Directed checker](check_three_cell_near_one_long_force_collar_324.py)
