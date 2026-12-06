# A uniform angular penalty for two continuous width ranges

Work in turns on the angular circle. Let \(b=1/3\), \(0<L\le1/6\),
and let \(K\) be any probability mixture of uniform box blurs of
lengths in \([L,(1+\varepsilon)L]\). Put \(D=(1+\varepsilon)L\).
The receiving radial law has two groups of probability \(1/2\).
At radius \(R\) the widths are
\[
  p(R)=(b+x(R),b-x(R),b).
\]
In each group the essential width range of \(x\) has diameter at
most \(\tau L\). Assume \(\varepsilon+\tau\le1/100\),
the two ranges of \(x\) are ordered and separated by at least
\(2D\), and every width is in \([D,1-D]\).
No within-group width is required to be constant. The group mean
of each label is determined by the actual width function in the
group and need not equal its mean in the other group.

Let \(U\) be the average of the two blurred label-score vectors
and \(V_i\) the corresponding scalar independently centered-arc
score. Then
\[
                    \sum_{i=1}^3\int (V_i^2-U_i^2)
                                  > 10^{-5} L .                  \tag{GWS1}
\]
The bound holds even if the blurred scores in each group are
only required to be simplex-valued functions with their exact
group means and coordinate Lipschitz bounds \(1/L\), and the
averaged scores satisfy the three scalar convex-order bounds
\(U_i\preceq_{\rm cx}V_i\).
Ordinary assignments meet these hypotheses by the derivative
formula for a sliding box and circular rearrangement.
[Averaged angular score laws](THREE_CELL_LATENT_MARGINAL_MIXABILITY.md)
· [Two-type score comparison](THREE_CELL_TWO_TYPE_GROUPED_ANGULAR_PENALTY.md)

## Centered score distributions

For a fixed label and one group, consider a single side of the
centered score transition. It averages halfline convolution
ramps, each with length \(\ell\in[L,D]\).
Their centers vary by at most \(\tau L/2\) since the centers
are the arc half-widths. The union of the ramps therefore has
length at most \(D+\tau L/2\).
There is a common core of length at least \(L-\tau L/2\)
on which all ramps are linear. Its slope magnitude lies
between \(1/D\) and \(1/L\). The portion outside this core has
length at most \((\varepsilon+\tau)L\). Its score values are
within \(\varepsilon+\tau\) of zero or one since each side
of a complete ramp has derivative bounded by \(1/L\).
The width restrictions keep the left and right ramps disjoint
and prevent interference from the antipodal cut.

For labels 1 and 2, the group of smaller widths for that label
has its blurred support inside the larger group score plateau
at one. This follows from the uniform half-width separation
\(D\). The averaged centered score \(V_i\) therefore transitions
on each side from zero to \(1/2\), from \(1/2\) to one, with a
possible plateau at \(1/2\). The core of each half-height ramp
has density at most \(2D\) in score coordinates. For the two
sides together, the measure of interior scores away from the
atom at \(1/2\) is bounded by the sum of a density at most
\(4D\) and a positive measure of total mass at most
\(4(\varepsilon+\tau)L\). On any score interval in
\[
 ((\varepsilon+\tau)/2,\,1/2-(\varepsilon+\tau)/2)
\]
only the core contributes, and the density bound \(4D\) holds
there without error. Also the law dominates \(4L\,ds\) on
\((0,1)\), since each half-height ramp crosses its full score
range with Lipschitz constant at most \(1/(2L)\), twice for
each value. This measure lower bound follows by the length
inequality for the inverse image of a set under a Lipschitz
map and does not require the ramps to be strictly monotone.
For label 3 the same argument gives at most \(2D\) in density
and exceptional mass at most \(2\varepsilon L\) in interior
scores, as well as an atom of mass at least \(b-D\) at one
and an atom at least \(1-b-D\) at zero.

For a moving label write \(u^{\rm lo},u^{\rm hi}\) for the
actual scores in the lower- and higher-width groups, so
\(U_i=(u^{\rm lo}+u^{\rm hi})/2\).
The centered support separation gives
\[
       \int(2V_i-1)_+=\text{mean width of the lower group}.
\]
Indeed wherever its centered score is positive the other
centered group score is one, and wherever it is zero the
average cannot exceed \(1/2\). Thus the split error
\[
       a_i=u^{\rm lo}-(2U_i-1)_+\ge0
\]
obeys
\[
 \int a_i=2F_i(1/2),\qquad
 F_i(t)=\int\big[(V_i-t)_+-(U_i-t)_+\big]\ge0 .                   \tag{GWS2}
\]
The functions \(a_i\) are \(3/L\)-Lipschitz. Each convex-order
second-moment gap \(\Delta_i=\int(V_i^2-U_i^2)\) is
\(2\int_0^1 F_i(t)\,dt\). All \(\Delta_i\) are nonnegative.
Write \(\Delta=\sum_i\Delta_i\).

## The split error is uniformly small when the gap is small

Suppose \(\Delta\le10^{-5}L\). On score levels immediately
below \(1/2\) the distributional second derivative of \(F_i\)
is bounded above by \(C\,dt+\zeta\), with
\(C=4(1+\varepsilon)L\) and \(\zeta\) a positive measure of
mass at most \(M=4(\varepsilon+\tau)L\). This follows by
subtracting the nonnegative \(U_i\) law from the \(V_i\) law,
and discarding the atom at \(1/2\) from the open interval.
Consequently, for a differentiability point \(t<1/2\) and
\(y\le1/2\) in this interior interval,
\[
 F_i(y)\le F_i(t)+F_i^{\prime}(t)(y-t)
                      +\tfrac12 C(y-t)^2+M|y-t|.
\]
This follows by integrating the second derivative bound
on the segment, including for \(y<t\). A possible atom at the
endpoint \(y=1/2\) has zero integration weight.
Choose \(h=7/500=0.014\).
Some differentiability point \(t\in[1/2-h,1/2-h/2]\)
has \(F_i(t)\le\Delta/h\), by the integral identity above.
Use \(y=t-h\) and \(F_i(y)\ge0\) to bound
\(F_i^{\prime}(t)\le F_i(t)/h+Ch/2+M\).
Then take \(y=1/2\) in the upper bound. This yields
\[
 \frac{\int a_i}{L}
    \le \frac{4\cdot10^{-5}}h+8(1+\varepsilon)h^2
                            +16(\varepsilon+\tau)h
    <0.00669.
\]
A nonnegative \(3/L\)-Lipschitz function with peak \(e\le1\)
has integral at least \(Le^2/3\), by its tent lower bound.
It follows that \(\|a_i\|_\infty<0.142\), as
\(3(0.00669)<(0.142)^2\).

Since \(u^{\rm hi}=\min(2U_i,1)-a_i\), any two points on
the same side of score \(1/2\) obey
\[
 |U_i(\theta)-U_i(\theta^{\prime})|\le
           \frac{\mathrm{dist}(\theta,\theta^{\prime})}{2L}
                                  +0.142/2 .
\]
Use \(u^{\rm hi}\) below the threshold and \(u^{\rm lo}\) above.
Across the threshold the bound holds with \(0.142\) in place
of \(0.142/2\), by inserting a crossing point.

## A four-traversal contradiction

For a score interval \([a,b_0]\) and collar width \(\gamma\),
take a \(C^1\) cutoff \(\chi\) equal to one on the interval
and zero outside \([a-\gamma,b_0+\gamma]\), with
\(\|\chi^{\prime\prime}\|_\infty\le4/\gamma^2\).
Such shoulders are made of two equal quadratic pieces with
opposite second derivatives. Integration against the call
function gives
\[
 \big|\int\chi(U_i)-\int\chi(V_i)\big|
                  \le 2\Delta/\gamma^2.
\]
Thus the occupation of the interval by \(U_i\) is at most
the reference mass of the enlarged interval plus this error.

For label 3 use \([a,b_0]=[0.024,0.976]\) and
\(\gamma=0.022\). Both levels are attained by \(U_3\):
otherwise the corresponding reference atom at zero or one
gives \(\Delta_3\ge(b-D)(0.024)^2>10^{-5}L\) by the
call identity or its reflected version. In this calculation
\(b-D\ge0.99L\), since \(b\ge2L\).
The reference occupation of \([0.002,0.998]\) is at most
\(2(1.01)L(0.996)+0.02L=2.03192L\).
There is a descending traversal and a disjoint ascending
one. The latter takes at least \(0.952L\), so the former
takes at most
\[
       [2.03192+2\cdot10^{-5}/(0.022)^2-0.952]L
       <1.122L .
\]
At the beginning of that descent each moving label is at
most \(0.024\). The half-slope and split bounds show that
throughout the descent each is less than
\(0.024+1.122/2+0.142=0.727\). At the end their sum is
\(0.976\), so each exceeds \(0.249\).

Both moving labels attain a value greater than \(0.975\).
Otherwise their reference density lower bound \(4L\,ds\)
on \((0,1)\) would give
\(\Delta_i\ge(4/3)L(0.025)^3>10^{-5}L\), by integrating
the call deficit for \(t\ge0.975\).
Proceed in the direction of the label-3 descent until the
first moving label attains \(0.975\). At that time the
other label is at most \(0.025\). The other label must
then attain \(0.975\) before the return to the start of
the descent. Both high values occur outside the descent
by the preceding bound there. The other label has therefore
made at least four traversals of \([0.03,0.245]\): from
low to high during the label-3 descent, then down before
the first high event, up to its own high event, and down
before returning to the start.
This entire interval is below \(1/2\). The same-side slope
bound gives a combined traversal time of at least
\[
                       4[2(0.245-0.03)-0.142]L=1.152L .
\]
On the other hand, the occupation bound with
\(\gamma=0.018\) uses only the reference core density by
the endpoints \([0.012,0.263]\). It gives an upper bound
\[
             [4(1.01)(0.251)+2\cdot10^{-5}/(0.018)^2]L
                   <1.076L .
\]
This proves (GWS1).

## Finite Gaussian extraction

For positive latent radius \(s\) and positive receiving
radii \(R\), use the common Gaussian latent representation.
The normalized angular shift kernel is von Mises at
\(a=\sqrt\rho\,sR/(1-\rho)\). On a compact receiving range
away from zero, its positive layer-cake coefficients on
\([L,D]\) have a common positive subdensity. Subtract this
subdensity from each kernel to retain a nonnegative
monotone remainder. One can further restrict the receiving
radii in the two ordered width groups, or use a scalar
retention probability, so that they have the same total
weight. The candidate width ranges and their exact
individual group means are then computed using this
restricted law at that latent radius. The contribution
of (GWS1) is multiplied by the square of the common
extraction-and-receiving mass before integrating over \(s\).
No single box atom is extracted.
[Common interval of layer-cake components](THREE_CELL_ANGULAR_TRANSLATION_AGGREGATE_OBSTRUCTION.md#a-positive-width-layer-cake-extraction)

The width conditions can hold on just the selected receiving
group, and the two group means can vary with the latent radius.
The loss in (GWS1) is normalized to this group and blur. Its
multipliers and the amount of independently aligned excess
need to be carried through any proposed application to a
Gaussian comparison.

## Test on two high-rate profiles

With the recorded step profiles at .97 and .98, a floating-point
search over single annulus pairs and three allowed blur lengths
gave evaluated debits about \(4.4\,10^{-27}\) and \(1.0\,10^{-26}\).
For this test the usable layer-cake mass is tiny where the pair
of width ranges satisfies the separation condition. The result
concerns this extraction and these profiles. In particular it
leaves both aligned obstructions to be addressed by a stronger
angular comparison or a wider assignment constraint.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_grouped_width_penalty.py

[Floating-point diagnostic](experiment_three_cell_grouped_width_penalty.py)
· [Stored profiles](three_cell_compatible_polar_inputs.json)
