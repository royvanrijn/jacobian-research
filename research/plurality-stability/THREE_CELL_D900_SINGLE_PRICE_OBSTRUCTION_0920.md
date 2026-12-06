# A single fixed-quadratic price cannot close the remaining ray region

Use the two physical Laguerre probes of the [.920 joint comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md).
Let \(b=(\beta_1,\beta_2)\) denote the two centered label moments, with
\(\beta_a=(x_a,y_a-x_a,-y_a)\). Set
\[
 q(b)=\sum_{a,c=1}^2\Theta_{ac}\,\beta_a\cdot\beta_c
\]
for the fixed positive definite two-probe penalty \(\Theta\) of
that comparison. At \(r=.920\), consider all balanced measurable
width profiles satisfying
\[
 (x_1,y_1)\in[.208,.229]\times[.106,.125],\qquad
 y_2-\tfrac59x_2\ge-.230.
\]
The remaining ray region uses the opposite side of the verified cut
in the [recentered comparison](THREE_CELL_D900_RECENTER_0920.md).

Every single upper price of the form \(C+\ell\cdot b+q(b)\) for
the independently aligned-arc gain throughout this region has an
upper value greater than \(.00163\) somewhere among feasible heads.
The restriction to one common affine term with this fixed
\(\Theta\) matters.

## Jensen loss at an exactly matched head

Let \(p^0,p^1,\ldots,p^5\) be balanced profiles in the region. Suppose
their heads satisfy \(b^0=\sum_{j=1}^5\lambda_j b^j\) with
\(\lambda_j>0\) and \(\sum_j\lambda_j=1\). If the upper price is
valid at the base profile, then
\[
\begin{aligned}
 \sup_j(C+\ell\cdot b^j+q(b^j))
 &\ge C+\ell\cdot b^0+q(b^0)
             +\sum_j\lambda_jq(b^j)-q(b^0)\\
 &\ge S_{.920}^{\rm arc}(p^0)-S_{.920}(T)
             +\sum_j\lambda_jq(b^j)-q(b^0).
\end{aligned}
\]
Thus every fixed-quadratic price pays the same Jensen loss,
irrespective of its radial or angular templates. The five atoms
are heads of individually feasible balanced profiles. Replacing
an enclosing moment polygon by the exact attainable head body
does not remove this obstruction.

## Directed witness

The six width profiles use rational step values on 77 radial
annuli. The checker verifies ordinary balance exactly and computes
the physical first and second heads using Laguerre antiderivatives.
All six heads lie strictly within the specified ray region. The
five augmented atom-head vectors \((1,x_1,y_1,x_2,y_2)\) form the
columns of a real \(5\times5\) matrix. Its determinant is bounded
away from zero in Arb, and solving the exact system for the base
head gives five strictly positive solution intervals. No tolerance
in the resulting head equality is needed.

Using these exact weights, the verified lower bound on the Jensen
loss is \(.02088\). The aligned gain of the base profile is greater
than \(-.01925\), checked from the positive polar expansion through
degree \(180\) and the closed simplex value. The omitted polar
degrees contribute positively to the aligned stability. Their
removal gives the required lower bound. The sum exceeds \(.00163\).

The obstruction concerns upper prices for the independently aligned objective. It uses its stated fixed positive head quadratic.

## Competing quadratic penalties

A larger radial diagonal allowance reduces the necessary probe penalty.
For \(c=.92,.95,.96\) the replay also verifies alternative penalties in
\[
  (c-e)G^{-1}-I+B\Theta_c B^{\mathsf T}\succ0,\qquad \Theta_c\succ0 ,
\]
where \(G,B,e\) are the same balanced Gram, probe matrix and directed
tail as in the [.920 comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md).
The sampled Schur calculation splits the matrix into the span of \(B\)
and its orthogonal complement. It chooses the new \(2\times2\) penalty
to fill the resulting Schur complement. Directed pivots verify the
rounded matrices on the continuum space.

For the three alternative matrices the five-head variance of the displayed witness is below \(.005607,.002102,.001346\), respectively. Adding it to an upper enclosure of the
base gain, using the positive polar tail
\((1+.920)(.920)^{181}\), remains strictly negative.
This verifies that the obstruction from these six particular profiles
depends on the penalty. The whole-box refits with the alternative
directed penalties gave sampled upper prices of approximately
\(+.01450\) to \(+.01670\) in the ray box and \(+.00924\) to
\(+.00979\) in the second box. That search used 100 iterations at
each of five prescribed temperatures.

## Interpolating a finite family of prices

Fix one common radial and angular comparison, including the same
quadratic \(q\), and use a family of moment prices that varies with
the head. Let \(b=\sum_j\lambda_j b^j\) in a moment polytope, with
nonnegative \(\lambda_j\) summing to one. Write \(a_j\) for the radial
and angular tests used at vertex \(j\), \(\ell_j\) for the linear head
price, and \(C_j\) for the remainder of the price. Include all the
balance multipliers in the data averaged between vertices.
Let \(\|a\|_{\mathcal H}^2\) be the sum of the common positive residual
quadratics on the tests. The rest of the price is the integral of a
pointwise support function, convex in all these data. Hence,
with the tests and prices averaged at \(b\),
\[
 \operatorname{Gain}(b)
 \le \sum_j\lambda_j U_j
       -\sum_{i<j}\lambda_i\lambda_j D_{ij},
 \qquad U_j=C_j+\ell_j\cdot b^j+q(b^j),
\]
\[
 D_{ij}=\|a_i-a_j\|_{\mathcal H}^2
       +(\ell_i-\ell_j)\cdot(b^i-b^j)
       +q(b^i-b^j).                                             \tag{IP1}
\]
Indeed the support terms satisfy Jensen's inequality, and expanding
the residual norm, the linear price paired with the head, and the head
quadratic gives the three displayed discounts. The argument applies
to pointwise support over the full width simplex. It permits different
tests at all vertices.

If \(U_i\le -B_i<0\), the sufficient pair test is
\(D_{ij}\ge -B_i-B_j\). This gives a deficit of at least
\(\sum_i\lambda_i^2 B_i\) by expanding the diagonal and off-diagonal
terms. For the slope choice \(\ell_i=\ell_0-(\Theta\otimes I)b^i\),
all pair tests hold before spending any vertex reserve.
The proof also permits steeper slopes by charging the actual pair
discounts and endpoint reserves.

A sampled test at the four highest-price vertices of each box used
the common slope \(-2.5(\Theta\otimes I)\). Every one of those vertex
prices became negative. The largest sampled off-diagonal quantity
\((U_i+U_j-D_{ij})/2\) was still positive, about \(.0420\) in the
ray box and \(.0278\) in the second box. In these tests the squared
residual differences paid only about \(.0106\) and \(.0103\) for the
pairs with the largest excess. A successful interpolated price needs
to control both vertex and cross terms on the complete polytope.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_single_price_obstruction_0920.py

The replay reads the adjacent
[rational witness](three_cell_d900_single_price_obstruction_0920.json).
