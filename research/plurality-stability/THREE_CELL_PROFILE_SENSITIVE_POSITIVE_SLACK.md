# Stronger positive slack for central mass pairs

For the positive slack \(H\) of PT5--PT7, let
\(S=(p+q)/2\in\Delta_3\) and \(c(v)=\cos(\pi v)\).
Then uniformly in \(a\ge0\),
\[
 \max_i |S_i-1/3|\le1/5
 \quad\Longrightarrow\quad
 H(e^{ac})\ge(23/25)aH(c). \tag{CP5}
\]
The support restriction concerns the pair sum and does not
require that either radial width vector be fixed.

The directed checker uses PT7 with the same shifted polynomial
basis as the global PT5 proof. It verifies
\(H((1+c)^j)\ge b_jH(c)\) through degree 13 with
\[
 (b_1,\dots,b_{13})=
 (1,1.67,2.73,4.49,7.53,12.89,22.46,39.74,71.2,128.9,
   235.4,433.1,801.8).
\]
These decimal constants are exact rationals. Sorting the
coordinates writes \(S=(t,(1-t)/2+y,(1-t)/2-y)\), with
\(2/15\le t\le1/3\), \(y\ge0\), \(3t+2y\le1\) and
\(y\le1/5-1/6+t/2\). The interval proof keeps the central
Hessian argument of PT7 on a \(1/512\) neighborhood and
uses its Taylor boxes on the remaining rational domain.
The old equality vertex with \(t=0\) lies outside the
restricted domain.

For \(0\le a\le11\), the same 2200-panel directed
power-series evaluation of PT5 verifies
\(e^{-a}\sum_{j=1}^{13}b_ja^{j-1}/j!\ge23/25\).
The higher shifted powers retain nonnegative slack.
For \(a\ge11\) its hinge proof now gives the lower
coefficient \(11(801.8/156-2)>23/25\) with the unchanged
moment bound \(H(c^2)\le2H(c)\).

Combining CP5 with PT5 retains an additional positive
contribution \((43/200)\mathbb E[\pi^2H(c)1_{\mathrm{central}}]\)
at the first radial tilt. The factor \(43/200\) is the
difference between \(23/25\) and \(141/200\). Using this
contribution in a uniform radial comparison requires control
of the actual central pair mass and score. For example, take a
profile law placing equal weight at \(p_*\pm (1/4,-1/8,-1/8)\).
Its raw first-tilt moment is \(3/32\) and its tilted mean is zero.
In same-sign pairs the central condition fails, and in
opposite-sign pairs \(S=p_*\) where \(H(c)=0\).
Thus the first two aggregate tilt bounds alone do not generally
force positive central-pair gain in this range. The example is a
law of widths, not a noise-stability maximizer.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_positive_slack_central_fraction.py --workers 2
~~~

[The global two-harmonic extraction](THREE_CELL_TWO_HARMONIC_EXTRACTION.md)
