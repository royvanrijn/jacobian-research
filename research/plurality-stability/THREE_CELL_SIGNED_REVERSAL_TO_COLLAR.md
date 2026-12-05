# Signed reversal losses give a conditional halfplane fit

The signed disagreement test can be converted directly to the
conditional halfplane accuracy used in
[(SX6)](THREE_CELL_EXTERIOR_FINITE_ANNULUS.md#a-local-translated-halfplane-test-for-annular-entry).
A reversal on a pair of conditionally independent points forces one
on a pair ending at their midpoint. The latter pair has a shorter
Gaussian chord and is pointwise controlled by the original Mehler
pair density.

## A pointwise collar test

Fix \(22/25\le r<1\), \(h=\sqrt{1-r^2}\), a reference normal \(n\)
pointing from label \(i\) to \(j\), and the spectator label \(k\).
For \(y,z\) in the plane define the nonnegative signed loss
\[
 \Xi(y,z)=1_{\{A(y)\ne A(z)\}}
 -\frac{\operatorname{sgn}(n\cdot(z-y))}{2}
     \big[(1_{A_i}-1_{A_j})(y)-(1_{A_i}-1_{A_j})(z)\big].
\]
For a convex set \(D\) put \(J_D=\iint_{D^2}\Xi(y,z)\pi_r(y,z)\,dy\,dz\),
where \(\pi_r\) is the original Gaussian pair density.
Let \(x\) be an observation point, let
\(\epsilon_x=\mathbb P(N(rx,h^2I)\notin D)\), and let \(p_k(x)\)
be the conditional probability of the spectator there.
If \(p_k(x)\le1/2\), there is a binary halfplane \(P\) using the
reference normal \(n\) whose conditional discrepancy obeys
\[
 \mathbb P\{A(Y)\ne P(Y)\mid X=x\}\le 2\sqrt{B_x}+B_x,
 \qquad
 B_x=16e^{.501|x|^2}h^{-2}J_D+2\epsilon_x .                  \tag{SC1}
\]
Its intercept is chosen to match the conditional upper-label mass.
In particular, if \(D\supset B_{5h}(rx)\) and
\[
                  J_D\le\frac{h^2e^{-.501|x|^2}}{200\,000},
                                                               \tag{SC2}
\]
then the conditional discrepancy is strictly below \(1/50\).
At an actual \(i/j\) tie of a balanced maximizer
\(p_k(x)\le1/2\) follows from the quota-price bounds.
Thus (SC2) gives the full normal cone and the positive
directional derivative in (SX6) without an incoming graph.

### Comparing the pair densities

Let \(Y,Z\) be independent with law \(N(rx,h^2I)\) and put
\(W=(Y+Z)/2\). The adjacent pair \((Y,W)\) has common mean \(rx\)
and covariance
\[
 h^2\begin{pmatrix}1&1/2\\1/2&1/2\end{pmatrix}
\]
on each coordinate pair. The original covariance on each
coordinate pair is \(\begin{pmatrix}1&r\\r&1\end{pmatrix}\).
Their difference \(\Delta\) is positive definite, with determinant
\[
             \det\Delta=\frac{(1-r)(-r^3+3r^2+3r-1)}4>0 .
\]
Indeed its first diagonal element is \(r^2\) and the cubic factor
is increasing and exceeds three on this rate range.
Completing the square in the density ratio gives the exact
uniform domination
\[
 \operatorname{dens}(Y,W)\le 4h^{-2}e^{c_r|x|^2}\pi_r,\qquad
 c_r=\frac{r^2(3-r)}{-r^3+3r^2+3r-1}
       =\frac12+\frac{(1-r)^3}{2(-r^3+3r^2+3r-1)}<.501 .
                                                               \tag{SC3}
\]
Indeed for covariances \(C_0-C_1=\Delta\succ0\), the maximum
ratio of the density with covariance \(C_1\) and mean \(\mu\)
to the centered density with covariance \(C_0\) has exponential
factor \(\exp(\mu^{\mathsf T}\Delta^{-1}\mu/2)\).
The maximizing point is \(C_0\Delta^{-1}\mu\).
Here
\(\mathbf1^{\mathsf T}\Delta^{-1}\mathbf1
=2(3-r)/(-r^3+3r^2+3r-1)\) per coordinate, and the planar
normalizing ratio is \(4/h^2\).
The same domination holds for \((W,Z)\) by pair reversal.

### Turning reversals into an assignment error

Let \(R_x\) be the conditional probability of an ordered pair
with \(Y\in A_j,\ Z\notin A_j,\ n\cdot Y<n\cdot Z\).
If \(Y,Z\in D\), then \(W\in D\), and either \((Y,W)\) or
\((W,Z)\) reverses the upper indicator. On every reversed
upper-indicator pair in \(D^2\) the function \(\Xi\) is at
least \(1/2\). On any spectator-cut pair it is also at least
\(1/2\). Midpoint subadditivity applies to the spectator
indicator as well. Using (SC3) on the two adjacent pairs
and charging endpoint tails gives
\[
             R_x\le B_x,\qquad 2p_k(x)(1-p_k(x))\le B_x .
\]
Thus \(p_k(x)\le B_x\) if \(p_k(x)\le1/2\).
At an actual \(i/j\) tie the adjusted score common to
those two labels is at least \(1/3\). Consequently
\(p_k(x)\le1/3+\beta_k\), and the strict lower bounds
\(\beta_i,\beta_j>-1/12\) from
[(PE2) and (PE6)](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)
give \(\beta_k<1/6\).

Now take the upper halfspace with conditional mass
\(\mathbb P(Y\in A_j)\) and normal \(n\). Its two portions
misclassified by the upper indicator have equal probability,
say \(d/2\) each. A point in its lower excess part of \(A_j\)
paired with a point in its upper missing part is always a
reversal. Independence gives \(d^2/4\le R_x\).
Comparing the full three-label assignment to the two-label
halfplane costs at most \(d+p_k(x)\). This proves (SC1).
In (SC2), \(\epsilon_x\le e^{-25/2}\), so
\(B_x\le .00008+2e^{-25/2}<.000088\), giving the stated
strict discrepancy threshold.

If \(A\) is already binary on \(D\), then there the signed loss
equals two on each reversed ordered pair and vanishes on correct
pairs. In this case the sharper version is
\[
 \mathbb P\{A(Y)\ne P(Y)\mid X=x\}
 \le 2\sqrt{4e^{.501|x|^2}h^{-2}J_D+2\epsilon_x}
                                          +\epsilon_x .    \tag{SC4}
\]
No assumption on the actual graph occurs in this derivation.
The threshold in (SC2) can then be multiplied by four.

The same arguments apply with \(J_D\) replaced by the restriction
to \(D^2\) of the nonnegative residual in
[(NCW2)](THREE_CELL_LOCAL_PHASE_CLEARING.md#a-signed-midpoint-comparison-localizes-the-raw-cut),
provided the other two tag cutoffs vanish on \(D\). Indeed
all the event indicators used for (SC1) are still at most twice
that residual, regardless of the value of the matching cutoff.
If \(A\) is already binary on \(D\), no condition on the other
cutoffs is needed for this factor-two statement, because a
different-tag test has magnitude at most \(1/2\) on an \(i/j\)
pair. The sharper factor in (SC4) uses the displayed
uncut loss \(\Xi\) itself.

## An averaged version without inverse powers of \(h\)

Let observations be distributed as the centered planar Gaussian
with covariance \(cI\), where \(c=1-(1-r)^2/(2r^2)\).
The adjacent pair covariances after this averaging become
\[
              \begin{pmatrix}r+h^2/2&r\\r&r\end{pmatrix}
\]
on each coordinate pair. This centered covariance lies below
the original one as a matrix, since their difference is
diagonal with positive entries. Their joint density ratio is
therefore at most \(2/r\). In particular for any measurable
set \(C\) of observations,
\[
 \int_C R_x\,d\gamma_c(x)
       \le \frac8r J_D+2\int_C\epsilon_x\,d\gamma_c(x).
                                                               \tag{SC5}
\]
The same bound holds for the integral of
\(2p_k(x)(1-p_k(x))\), or of \(p_k(x)\) on a set where
\(p_k(x)\le1/2\). The proof is the same midpoint step followed
by this unconditional density domination.
For example on such a set \(C\), the Gaussian observation
measure of failures of the \(1/50\) halfplane discrepancy
threshold is at most
\[
       10^4(1.03)
          \left[\frac{16}{r}J_D+4\int_C\epsilon_x\,d\gamma_c(x)\right].
\]
Indeed if \(R_x+p_k(x)\le .000098\), then
\(2\sqrt{R_x}+p_k(x)<.02\).

The pointwise criterion needs a signed loss relative to the
Gaussian density at the observation. The averaged criterion
controls its exceptional observation mass. Neither estimate
alone supplies sufficiently small loss uniformly through an
unbounded or far-out collar from a coarse global bound.

## A larger threshold for oriented ties

For the fit with matching upper-label mass, a stronger use of the
price estimates and of the Gaussian derivative gives the normal
condition directly. Suppose \(x\) is a winning \(i/j\) tie and
\(B_x\le 1/2700\). Then its upper-minus-lower conditional score
has strictly positive derivatives in both directions
\[
                    v_\pm=\frac{n/4\pm u}{\sqrt{1+1/16}},
\]
where \(u\) is perpendicular to \(n\). The same conclusion holds
in the binary case with
\(B_x=4e^{.501|x|^2}h^{-2}J_D+2\epsilon_x\).
In particular \(D\supset B_{5h}(rx)\) allows
\[
                  J_D\le\frac{h^2e^{-.501|x|^2}}{45000}
                                                            \tag{SC6}
\]
in general, or the right side multiplied by four if \(D\) is
binary. This improves the loss threshold for orientation by a
factor \(40/9\).

To prove the assertion, the two bounds in (PE2) and the simplex
lower estimate (PE6) give
\[
 \operatorname{osc}\beta\le
        \frac{5}{4\pi}\arccos r-\frac{1-r}{2}<.14
                                 \qquad(22/25\le r<1).
\]
The right expression decreases on this rate interval, and
\(\arccos(22/25)<4\pi/25\).
The matching upper-label mass makes the halfplane contrast
\(2U_j(x)-1=U_j(x)-U_i(x)-p_k(x)\). Hence its absolute
value at the tie is at most \(.14+1/2700\). The halfplane's
standardized mean depth \(z\) satisfies \(|z|<.18\), since
\[
 2\Phi(.18)-1\ge 2\phi(0)\bigl(.18-(.18)^3/6\bigr)>.14+1/2700.
\]
By (SC1) the full conditional disagreement is at most
\(2/\sqrt{2700}+1/2700<.039\). In the binary case use (SC4)
and \(p_k(x)\le\epsilon_x\). Thus the loss in either directional
derivative, in units \(2r/h\), is at most
\[
 \mathbb E[|G|1_{\{A\ne P\}}]
 \le 2.1(.039)+\mathbb E(|G|-2.1)_+
 < .0819+.013=.0949,
\]
where \(G\) is the corresponding standard Gaussian coordinate.
The reference derivative in the same units is
\(\phi(z)/\sqrt{17}>\phi(.18)/\sqrt{17}>.0951\).
The tail bound follows by writing
\[
 \mathbb E(|G|-b)_+=
 2\phi(0)\left(e^{-b^2/2}+b\int_0^b e^{-t^2/2}\,dt\right)-b
\]
and using the order-20 upper Taylor polynomial for the two
exponentials at \(b=21/10\) with \(\phi(0)<.398943\).
All constants also follow from elementary Gaussian integration.
Finally \(\epsilon_x\le e^{-25/2}<1/250000\), so (SC6) and
its binary version give \(B_x<1/2700\).

Even with (SC6), on the outer circle \(|x|=6R\) of the orientation
seed with \(R=2h/[3(1-r)]\), the absolute loss threshold is below
\(4\cdot10^{-72}\) at \(r=.90\) and below \(6\cdot10^{-80}\)
at \(r=.91\). The corresponding normalized loss \(J_D
e^{.501|x|^2}/h^2\) must be controlled locally. An absolute
Gaussian-volume estimate on exceptional observations from (SC5)
also does not directly bound the traces on the interfaces.
