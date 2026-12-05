# Cross-label angular Gram bounds on three inner rings

At correlation \(r=19/20\), three representative width triples from
the moderate projected region have strict angular losses. The comparison
applies to arbitrary measurable angular assignments, including fractional
ones. For planar partitions the radius convention is \(x=\sqrt{t}\)
where \(t=|z|^2/2\), with radial law \(d\nu(t)=e^{-t}dt\).

Use reference radii \(x=(.23128,.34885,.52334)\) and the reference width
triples stored as integer rows in the input. The three records refer to
different fitted label directions at projected amplitude approximately
\(.08\). The fitted parametrization only selects the test points. The
directed comparisons use the exact rational widths in the input.

Let \(P_a\) be three angular assignments with width vectors \(p^a\).
For a rate \(r\) and radius pair \(x_a,x_b\) use the unnormalized
Gaussian angular kernel
\[
 K_{ab}(\theta)=(1-r^2)^{-1}
  \exp\left(-\frac{r^2(x_a^2+x_b^2)}{1-r^2}
                   +\frac{2rx_ax_b}{1-r^2}\cos\theta\right).
\]
Write \(\mathcal A_{ab}(p^a,p^b)\) for its independently centered-arc
pairing and \(\mathcal S_{ab}(P_a,P_b)\) for its actual pairing. The
reported loss is for the sum over all nine ordered pairs, including
the three diagonal pairs. The directed point and regional lower bounds
for that loss are as follows.

| Input direction | Anchor lower bound | Regional lower bound, width error .001 | Regional lower bound, width error .01 |
| --- | ---: | ---: | ---: |
| 0 degrees | .0549 | .0085 | .018 |
| 30 degrees | .0824 | .020 | .029 |
| 60 degrees | .1141 | .033 | .020 |

The regional comparison holds for \(r\in[.9488,.95032]\), each
\(x_a\) within \(1/50\) of its reference, and each
\(\|p^a-p^{a,*}\|_1\) bounded by the stated width error. There is no shape assumption on the
partitions. A grouping of the annuli described below permits these
conditions to be imposed on the mean widths of three radial regions.

## Monotone extraction

Let \(h=2\pi/N\), \(N=24\), and \(\theta_j=jh\).
For each pair \(a,b\), define an even piecewise-linear kernel \(k_{ab}\)
that vanishes at \(\pi\) and has a drop on each grid interval equal to
\[
 h\min\bigl(-K_{ab}'(\theta_j),-K_{ab}'(\theta_{j+1})\bigr).
\]
Here \(K_{ab}\) is fixed at the reference rate and radii. Its derivative
magnitude on \([0,\pi]\) is proportional to
\(\sin\theta\,e^{A\cos\theta}\), where \(A=2rx_ax_b/(1-r^2)>0\).
The sign of its derivative on that interval is the sign of
\(\cos\theta-A\sin^2\theta\), which changes from positive to negative
exactly once. The endpoint minimum therefore bounds the derivative
magnitude below on each interval. Both \(k_{ab}\) and \(K_{ab}-k_{ab}\)
are nonnegative and nonincreasing in angular distance. By separate
circular rearrangement, the full Gaussian loss is at least the loss
for \(k_{ab}\). For a fractional label of a fixed width,
the fixed-partner maximizer occupies a top-score set of that width.
Maximizing each label separately in this way before rearrangement
gives the same bound for fractional assignments.
[Christ and Iliopoulou, Theorem 1.1](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-christ-iliop.pdf#page=2)

## A common angular covariance

Write \(\sigma\) for uniform angular probability measure. Let \(u_{ai}\)
be the centered moving average of the angular assignment \(P_{ai}\) over
a window of length \(h\). Put
\[
 F_{ab,ij}(\ell)=\mathbb E_\Theta
                 [u_{ai}(\Theta)u_{bj}(\Theta+\ell h)] .
\]
Average \(F(\ell)\) with \(F(-\ell)\). This reflection average leaves
the even angular objectives unchanged. The two moving averages convolve
the angular overlap with the triangular density
\((1-|\theta|/h)_+/h\). Consequently
\(N^{-1}\sum_\ell g(\ell h)F_{ab,ii}(\ell)\) is precisely the
original agreement paired against the linear interpolant of \(g\)
on the grid. This follows by exchanging the sum and the integral
and using \(Nh=2\pi\).

For each \(\Theta\) the \(N\) averaging windows tile the circle, so
the discrete mean of \(u_{ai}\) at their centers is exactly \(p_i^a\).
Its discrete Fourier coefficients at nonzero frequencies sum to zero
over the three labels in each ring. The reflection-averaged \(F\) has
the expansion
\[
 F(j)=pp^{\mathsf T}+
  \sum_{m=1}^{N/2}c_{jm}B H_m B^{\mathsf T},
 \qquad
 c_{jm}=(2-1_{\{m=N/2\}})\cos(2\pi jm/N),
\]
where \(p\) concatenates the three width vectors and
\(B\) is block diagonal with three copies of
\(\begin{pmatrix}1&0\\0&1\\-1&-1\end{pmatrix}\).
The \(6\times6\) matrix \(H_m\) is the real part of the mean Gram
matrix of the two retained label coefficients on each of the three
rings. Thus \(H_m\succeq0\). Since the modulus of each coefficient is
at most its width by the triangle inequality for the discrete mean,
\(\left|(H_m)_{ab}\right|\le p_a^{(2)}p_b^{(2)}\) for the corresponding
two-label concatenation \(p^{(2)}\).

All entries of \(F(j)\) are nonnegative. At lag zero the diagonal ring
block satisfies \(\operatorname{diag}(p^a)-F_{aa}(0)\succeq0\), by
averaging \(\operatorname{diag}(u_a)-u_a u_a^{\mathsf T}\).
For each label and pair of rings also impose every prefix
\[
 \frac1N\sum_{|\ell|\le j}F_{ab,ii}(\ell)
 \le \frac1N\sum_{|\ell|\le j}F_{ab,ii}^{\rm arc}(\ell),
 \qquad 0\le j<N/2 .
\]
It is valid because the interpolant of an angular-excursion prefix
is even and nonincreasing, so the centered arcs maximize this
functional. At rational widths the arc samples are exact rational
integrals of the piecewise-linear arc overlap multiplied by a
piecewise-linear triangular weight.

## Directed dual and regional transport

The [input](three_cell_inner_angular_gram.json) gives nonnegative
rational multipliers for entrywise positivity and the prefix bounds.
It gives positive semidefinite multipliers for the local lag-zero
and frequency Gram constraints as sums of rational rank-one squares.
Add each multiplier paired with its nonnegative slack to the extracted
energy. The resulting affine function of \(H_m\) gives an upper bound
after taking the absolute entrywise remainder bound from
\(\left|(H_m)_{ab}\right|\le p_a^{(2)}p_b^{(2)}\).
The [checker](check_three_cell_inner_angular_gram.py) evaluates this
bound and the independent arc energy in directed Arb arithmetic.
No numerical optimizer is needed for replay.

For a new rate and radii, the ratio of the derivative magnitudes at
angle \(\theta\) has the uniform lower bound
\[
 \frac{A d_0}{A_0 d}
 \exp\left[
 \frac{r_0^2((x_a^*)^2+(x_b^*)^2)}{d_0}
 -\frac{r^2(x_a^2+x_b^2)}d-|A-A_0|
 \right],
 \qquad d=1-r^2 ,
\]
where a subscript zero indicates the reference parameters. For fixed
\(r,\theta\) its logarithm before minimizing over \(\theta\) is concave
in each radius separately, because its pure second derivative is
\(-1/x_a^2-2r^2/d\) in the first radius and the analogous expression in
the other. The minimum over their rectangle is at a corner. The checker
encloses the lower bound at these corners and takes the minimum over
all pairs, obtaining a common positive coefficient \(\eta\). Thus
\(K_{ab}-\eta k_{ab}\) remains nonincreasing in angular distance.

For widths near the reference, an arbitrary fractional angular assignment
may be changed to one with the exact reference widths using total label
\(L^1\) change \(\|p^a-p^{a,*}\|_1\). Remove the surplus of each surplus
label proportionally to its density and distribute the removed density
among deficit labels in proportion to their deficits. For a nonnegative
kernel of angular mass \(M\), the effect on a pair energy is at most \(M/2\)
times the sum of the endpoint changes. Each single-endpoint change has
equal positive and negative signed mass after summing labels, and its test
scores lie in \([0,M]\). The same bound applies to the change in centered
arc energy using nested centered arcs. This proves that the loss varies
by at most \(M\) times the sum of the endpoint width deviations. The
checker subtracts this allowance before scaling by \(\eta\).

For the wider width neighborhoods, retain the signed kernel obtained
by subtracting all prefix prices from the objective kernel, separately
on each pair and label. The scalar lower bound on the loss is the sum
of its arc pairings minus the linear and quadratic functions of the
widths left by the Gram dual. All quadratic coefficients, including the
absolute frequency remainder, are fixed for the reference extraction.

For a signed even kernel \(k\) in turns and
\(F''(s)=k(s/2)\), the arc pairing is
\([F(p+q)-F(p-q)]/2\). The exact first derivatives use \(F'(p+q)\)
and \(F'(p-q)\), which are piecewise-quadratic integrals
of the piecewise-linear kernel. The second-order remainder is bounded
in absolute value by
\(\|k\|_\infty(\delta p^2+\delta q^2)/2\).
Use the absolute bound after subtracting the prefix prices.
For a width deviation with zero sum and \(L^1\) norm at most
\(\epsilon\), the adverse linear contribution is at most \(\epsilon/2\)
times the span of the three exact gradients. Also
\(\sum_i\delta p_i^2\le\epsilon^2/2\).
For the quadratic width term, center each pair of labels in both
indices, then bound its contribution by the largest absolute centered
entry times \(\epsilon^2\). This gives a second verified width allowance.
The checker takes the smaller of the two allowances.

## Radial regions with arbitrary variation

Take three radial regions \(I_a\) of a common \(\nu\)-mass \(\omega>0\),
each lying in its indicated radius window. On \(I_a\times I_b\),
subtract the fixed component \(\eta k_{ab}(\theta)\) from the exact
Gaussian kernel. The remaining kernel has a valid independent-arc
comparison for each pair of radii. For the extracted component,
integrating over radii first gives the three actual fractional
angular assignments \(\omega^{-1}\int_{I_a}P(t)\,d\nu(t)\).
Their widths are the conditional means \(\overline p^{\,a}\).
The directed loss applies if these means lie in the stated width
neighborhood. Thus the extracted term in the upper bound is at most
\(\omega^2\) times the independently aligned extracted energy at the
mean widths minus the regional reserve times \(\omega^2\). This
comparison requires no within-region width concentration.
It supplies a regional angular term for a radial cover whose aligned
residual must also be bounded.

Replay from the repository root.

    .venv/bin/python -B research/plurality-stability/check_three_cell_inner_angular_gram.py
    .venv/bin/python -B research/plurality-stability/check_three_cell_inner_angular_gram.py --region
    .venv/bin/python -B research/plurality-stability/check_three_cell_inner_angular_gram.py --wide
