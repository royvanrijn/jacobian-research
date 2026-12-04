# Centered Gaussian transfer for the near-one chart

Balanced three-cell Gaussian simplex optimality and uniqueness hold
in each admissible dimension for
\[
                        1-\tfrac12\,10^{-890}\le\rho<1 .
\]
This adds \(10^{-470}<e\le10^{-445}\) to the quadratic-support
interval. The collar proof, the shorter common launch, and the final
relative comparison of that result are retained. The change is in
the transfer from physical Gaussian maximizers to Euclidean
mesoscopic models in the bounded chart.

## Center-sensitive midpoint transfer

Use the notation of (MF8), with normalized scale \(\ell\)
and comparison radius \(K\). Put \(h=K\ell\) and
\(|x_0|\le M\). In addition to its noise and size guards,
assume \(\|\beta\|_2/e\le10^{-20}\).
There is a minimality tolerance
\[
 \eta\le K^2\ell\left(
 6\pi\|\beta\|_2/e
  +1.5\cdot10^{23}\pi^2h^2
  +67(M+h+e)
 \right) .
\tag{CT1}
\]
Here the coefficient \(\lambda\) in (MF1) bounds the displayed
tolerance in all applications below.

To derive (CT1), retain the weighted (SL4) argument
of (MF8) before its final coarse upper estimate.
The price contribution there is at most
\(4\sqrt2\|\beta\|_2m/\delta\), with \(\delta=e/\ell\),
and the repair contribution is at most
\(1.5\cdot10^{23}\ell^3m^2\), for changed area
\(m\le\pi K^2\). Thus the first two terms of (CT1)
bound the weighted near-minimality error.

For the density comparison put
\(W(X)=\phi_a^{(2)}(x_0+\ell X)/\phi_a^{(2)}(x_0)\),
\(a^2=1-e^2/4\). For \(X\in B_K\), the absolute log
of \(W(X)\) is at most \(a^{-2}(Mh+h^2/2)\).
The size guards of (MF8) give \(W(X)\le2\) and
\[
              |W(X)-1|\le \chi=2h(M+h+e).
\]
With \(y=X+\delta Z\), write
\(W((X+y)/2)=W(X)e^{-A-B}\). The exact Gaussian exponents
give \(|A|\le (2/3)e(M+h)|Z|\) and
\(0\le B\le e^2|Z|^2/6\).
The \(e\)- and size guards give \(|A|\le |Z|/10\).
Using \(|e^{-A-B}-1|\le(|A|+B)e^{|A|}\)
and the two Gaussian moments from (MF8), the
normalized ordered cut error from this displacement is at most
\[
 E_0 \le
 \frac{4\pi K^2}{\delta}
          \left(\tfrac43e(M+h)+\tfrac23e^2\right)
 \le 8\pi K^2\ell(M+h+e).
\]
The factor \(4\pi K^2\) includes both endpoint orders
and \(W(X)\le2\). The weight error for the whole cut
touching \(B_K\) is at most \(\chi J_\delta+E_0\).
The constant fill of (MF8) gives \(J_\delta<4K\)
with these refined bounds. This follows by the
same inequality as there, since both the weighted
and flattening errors are bounded by their (MF8)
bounds on the stated scales. Any replacement with
smaller Euclidean cut then incurs joint flattening
error at most \(8K\chi+2E_0\).
Since \(16+16\pi<67\), this proves (CT1).

## New physical chart inputs

Use the same packing as in the quadratic-support theorem
for \(445\le n\le470\) and maintain the original definition
\(10^{-(n+1)}<e\le10^{-n}\). Each first- and
second-packing scalar guard passes on this range.
In the clock weight test \(4\sqrt{446}<85\), so the
value of \(W(4\sqrt{446})\) is below \(26000\),
and \(26000^{100}<10^{445}\).
The derivative bound for later \(n\) remains below \(1/100\).
Thus the same two-stage ordinary balanced rounding gives
\[
             d\le 10^{89}\sqrt e+25\cdot10^{299}e
                   <3.17\cdot10^{-134},
             \qquad \sqrt d<1.79\cdot10^{-67}.
\]
Take \(\ell_c=2\cdot10^{-56}\) and
\(\ell_f=6\cdot10^{-35}\) for the two physical chart patches.
Use the same \(d_j=4\cdot10^{-6}\ell_j\), switch at \(1/2\),
Gaussian density floors \(.13,10^{-44}\), and physical
buffers as in the inherited early-cutoff chart.
Both physical depth and (AA2) orientation-area inequalities
hold with the new \(d\). In particular the far depth test
puts all chart triples within \(2d_f\) of the physical
Gaussian center, hence all are in the near patch. The
near depth test then puts each within \(2d_c\). These
depth conclusions precede either ternary fit and use the
coarse mismatch and phase-density lemma (DP2).

The centered ternary fits of (BC1) and (OL1) are
taken about the designated triple \(p\) at each radius,
including the model that compares to a competing triple.
Thus (CT1) can use \(M=2d_c\) in those fits.
In a scale comparison at radius \(s\) about \(p\),
the outgoing pair-tie auxiliary fits at radius \(s/1024\)
are binary by the spectator-depth argument, so they
do not enter this ternary normalization bound.
Retain \(\alpha_c=2.3\cdot10^{-5}\),
\(\xi_c=3.2\cdot10^{-14}\), \(K=2053\) and
\(S_0=10^{203}\) for the centered chart.
With \(\ell\le16\ell_c\) and the original price
bound \(\|\beta\|_2/e\le10^{-20}\), the parenthesis
in (CT1) is below \(10^{-17}\).
In particular \(\eta<\lambda=(\xi_c/256)^2/(2\cdot10^{20})\).
The length guard of (MF1), \(\xi_c<\alpha_c^2/16384\),
and the co-centered and mixed depth losses are
unchanged. This supplies every needed centered ternary
window without requiring an artificial \(M+1\) multiplier.

For binary mesoscopic fits use \(\xi_b=6\cdot10^{-9}\)
and keep \(\alpha_b=.01\), \(S_b=10^{52}\).
Thus \(\xi_b<\alpha_b^2/16384\), and the (FB1)
size and tail guards over the same \(S_b\) hold with
its larger \(\lambda_b=(\xi_b/16)^2/10^{12}\).
The physical centers of all binary mesoscopic windows
are in \(B_{15}\). In the bounded chart the maximal
chart radius and physical patch and buffer enlargements
are within this radius, and in the annular launch they
lie in \(B_2\). In the small-price version of (MF8)
used for these binary fits take \(M=15\).
At the enlarged top scale, the normalized physical
size \(4et\) is at most the maximum of
\(4eR/10^4,4\ell_f/4096,4\ell_c/1024\).
The error multiplier \(40^2[1+67(1+15)]\)
at this size is strictly below \(\lambda_b\).
Consequently all binary directional and pure-join
estimates retain precisely their prior depth margins.

## Pinning and conclusion

Use the same support \(U<2\cdot10^{149}\),
chart and observation scales, and \(R=4.01\cdot10^{235}\)
for the common launch. Their noise, tail and physical
size tests hold at \(e=10^{-445}\) with the same
short-cut and sharp-smoothing bounds. The anchored
binary slope residual is less than \(10^{-441}\),
still giving the calibrated short-cut mismatch
below \(1.6\cdot10^{-18}\).
Coarse exterior confinement uses \(d<10^{-119}\).
The (CF4) clipped translation-price bound is checked
with the new \(d\), still on the same permitted
upper range for its clipping error.

In the through-crossing shell and quadratic
tangential pinning replay use the original step,
width, taper, radius \(Q=21R/80\), and area
coercivity prefactor \(0.97\cdot10^{357}\).
The squared slope energy, integrated force and
moment, and total annular error fit their previous
allowances. The positive quadratic repair term
uses less than \(1/4\) of the pinning energy and
the normalized linear pinning coefficient remains
less than \(1/500\) of the cut target \(51\cdot10^{-54}\).
The same microscopic and exterior comparisons now
give the strict bounded-chart conclusion and uniqueness
at the new endpoint. Dimension reduction and the
balanced discrete voting transfer preserve their prior
scope with this enlarged interval.

The checks evaluate new nonnegative noise errors
at the stated largest \(e\), use the fixed tail bounds
valid over the added range, and bound the physical
elongations independently of \(e\) after rescaling.

[Quadratic binary support and short launch](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md)
· [Gaussian mesoscopic transfer (MF8)](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Bounded chart (BC1)](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md)
· [Oriented chart (OL1)](THREE_CELL_NEAR_ONE_ORIENTED_LOCAL_CHART.md)
· [Orientation in area (AA2)](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Composed checker](check_three_cell_near_one_centered_chart_transfer.py)
