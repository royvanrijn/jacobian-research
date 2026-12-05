# Near-pure radial profiles and almost-radial maximizing cells

## Improved near-pure comparison through .950

For a balanced circular width profile let \(M=1-\int\sum_i p_i^2d\nu\). The independently aligned envelope, and hence actual Gaussian stability at the same profile, is strictly below the simplex on each of the following bands when \(M\) is at most the listed cap.

| Rate band | Mixing cap | Directed stability gap lower bound |
| --- | ---: | ---: |
| [.892,.900] | .1218 | .00003228 |
| [.900,.910] | .1083 | .00003833 |
| [.910,.920] | .0926 | .00002925 |
| [.920,.930] | .0738 | .00002685 |
| [.930,.940] | .0505 | .00002868 |
| [.940,.945] | .0365 | .00001262 |
| [.945,.950] | .0202 | .00002364 |

Let \(R_{2j}\) denote the radial Hermite energy of degree \(2j\). To the established caps \(R_4<.152889,R_6<.123865\) add \(R_8<.107268\). For the latter, let \(A_s\) be the largest integral of \(L_4\) on an exponential-measure set of mass \(s\). For any threshold \(\lambda\), \(A_s\le s\lambda+\int(L_4-\lambda)_+d\nu\). The two rational threshold witnesses for \(s=1/3,2/3\) each enclose four distinct positive roots by opposite endpoint signs. Degree four ensures there are no other roots. Integrate the positive pieces using the primitive \(e^{-t}(L_3-L_4+\lambda)\). For the largest and smallest label integrals \(\mu_{\max}\) and \(\mu_{\min}\), put \(x=\mu_{\max}\), \(y=-\mu_{\min}\). They satisfy \(x\le A_{1/3}\), \(y\le A_{2/3}\), \(x\le2y\), \(y\le2x\). The rounded upper bounds for \(A_{1/3},A_{2/3}\) also lie in this cone. The sum of squares \(x^2+y^2+(x-y)^2\) is coordinatewise nondecreasing along a segment increasing both coordinates within the cone. This gives the asserted directed cap.

Retain the existing joint head comparison \(A^2 R_2+B^2 R_4\le H\), with \(A=.531\), \(B=.355\), \(H=.071\), from (JRH1) in the [joint radial head comparison](THREE_CELL_JOINT_RADIAL_HEAD_COMPARISON.md). The ratio \((r^4-r^{10})/(r^2-r^{10})\) exceeds \(B^2/A^2\) throughout these bands. Thus in the weighted stability objective the radial degree-two/four contribution is bounded by taking \(R_4=.152889\) and an effective degree-two coefficient \((H-B^2\cdot .152889)/A^2\). This substitution is an objective bound.

The radial tail beyond degree eight is priced by \(r^{10}\). The angular energy is bounded by \(r^2M+(r-r^2)W_1\). Apply the first harmonic cutoff from (EA5),
\[
 W_1\le \frac{64}{9\pi^2}\Gamma\!\left(\frac32,\log\frac{2}{3M}\right)^2 .
\]
This bound and the angular-radial transfer coefficient \(r^2-r^{10}\) are nonnegative on the stated ranges, so the declared upper cap on \(M\) can be used. The four effective radial head coefficients sum to less than \(2/3\). Consequently their combined polynomial with the centered radial tail before deducting the \(M\) term increases in \(r\). Evaluate it at the upper rate on each directed slab. The \(M\)-transfer coefficient is bounded above by \(r_+^2-r_-^{10}\) and \(r-r^2\) by its left endpoint. Compare to the exact simplex value at the lower rate. The replay uses width \(.00005\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_near_pure_through_095.py

## Quantitative exclusion of every almost-radial cell in a planar maximizer

For a balanced planar maximizer at \(r\in[.892,.90]\), each label satisfies
\[
 \inf_{B\text{ radial}}\gamma_2(A_i\triangle B)>.0075.
\]
On \(r\in[.90,.92]\) the corresponding lower bound is \(.005\). The radial comparison set need not be balanced.

Let \(C_i=\int x1_{A_i}\,d\gamma_2\), and let \(C\) be the matrix with these three rows. Fix \(i\), choose a unit vector perpendicular to \(C_j-C_k\) for the other two labels, and use \(C_i+C_j+C_k=0\). Then
\[
 \lambda_{\min}(C^{\mathsf T}C)
   \le \frac32|C_i\cdot v|^2\le\frac32|C_i|^2.
\]
For \(e_i=\int\min(p_i(t),1-p_i(t))d\nu(t)\), one has \(\gamma_2(A_i\setminus(-A_i))\le e_i\) by applying the elementary overlap bound at each radius. The antipodally paired part has zero centroid. In the direction of the remaining centroid, Gaussian halfspace rearrangement bounds its norm by \(I(m)=\phi(\Phi^{-1}(m))\) for \(m=\gamma_2(A_i\setminus(-A_i))\). As \(m\le e_i\le1/3\), this is at most \(I(e_i)\). Finally \(e_i\) equals the infimum of radial mismatch, by filling a whole circle when \(p_i(t)>1/2\) and leaving it empty when \(p_i(t)<1/2\).

Use the two corresponding directed one-dimensional gaps \(.02517,.01771\) and the minimum-eigenvalue comparison in the [one-dimensional comparison](THREE_CELL_ONE_DIMENSIONAL_BAND.md). The new scalar replay verifies \(\lambda_{\min}>.00067376,.00032631\), respectively. The resulting cell centroid lower bounds are \(.0211937,.0147493\), each greater than the Gaussian density at \(2.426,2.575\), respectively. Their upper Gaussian tails exceed the stated radial mismatch cutoffs.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_cell_radial_distance.py
