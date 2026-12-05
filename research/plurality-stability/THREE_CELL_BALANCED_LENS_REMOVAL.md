# Balanced removal of a two-junction lens

Let \(A\) be an actual balanced planar maximizing partition, in
particular a candidate with \(S_r(A)=S_r(T)\) and
\(S'_r(A)\le S'_r(T)\). Put \(h=\sqrt{1-r^2}\) and
\(e=\sqrt{2(1-r)}\). A lens of label \(k\) is a bounded component
between two pair arcs, one bordering each of its two rival labels
\(i,j\), which meet at the two endpoints. The comparison below
can be applied to the smallest such lens in a connected component
meeting the three exterior tags.

Write \(V_k=T_r1_{A_k}-\beta_k\) for the adjusted scores and let
\(S\subset A_k\) be the lens, of Gaussian mass \(m>0\). Suppose
\(\gamma_2(A\ne T)\le10^{-8}\), \(S\subset B_{eR}(x_0)\),
\(|x_0|\le M\), \(R\ge1\), and \(e(1+M)R^2\le10^{-12}\).
For sets \(E,F\), write \(C(E,F)=\langle1_E,T_r1_F\rangle\).
Set
\[
 P(S)=\int_S [V_k-\max(V_i,V_j)]\,d\gamma_2.
\]
Balanced removal yields the necessary inequality
\[
           2P(S)+3\cdot10^{24}e\,m^2
                                    \ \ge\ \tfrac32 C(S,S).    \tag{BL1}
\]
This test keeps the actual price-adjusted local score loss.

## Gain of the balanced replacement

Split \(S=S_i\cup S_j\) according to its higher adjusted rival
score, breaking ties measurably. Recolor each piece to its selected
rival. Let \(d\) be the vector indicator change and \(B\) the
resulting ordinary partition. The unbalanced gain is
\(2\langle d,T_rf_A\rangle+\langle d,T_rd\rangle\).
The price-adjusted linear term is exactly \(-2P(S)\).
The quadratic term is
\[
 C(S,S)+C(S_i,S_i)+C(S_j,S_j)\ge\tfrac32 C(S,S),
\]
since \(T_r\) is positive semidefinite and
\(C(S_i,S_i)+C(S_j,S_j)-2C(S_i,S_j)\ge0\).
The difference between the two transfer vectors has not been
discarded when selecting the rival.

Apply the exact Gaussian mass repair in the proof of
[(VN7)](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#price-adjusted-second-order-repair-of-a-microscopic-replacement)
before flattening the midpoint density. Its physical quadratic cost
is bounded by \(1.5\cdot10^{23}e^5\phi_a^{(2)}(x_0)^2 m_0^2\),
where \(m_0=e^{-2}|S|\) and \(a^2=1-e^2/4\). The selected repair
adds the opposite of the linear price term exactly, with this
error. Throughout the changed ball
\(\phi_2(x)\ge\phi_2(x_0)/2\) and
\(\phi_a^{(2)}(x_0)\le2\phi_2(x_0)\), by the stated radius
and noise assumptions. Thus the repair remainder is at most
\(3\cdot10^{24} e m^2\). The repaired partition is balanced,
so its gain is nonpositive. This proves (BL1).

## Balance repair by translation at an arbitrary interior rate

There is also a version of (BL1) with a different explicit
quadratic cost that applies without a coarse simplex fit.
Let \(S\subset B_M\) and let \(\sigma>0\) be the smallest singular
value of the actual first-moment matrix
\[
        J_A=-\int f_A(x)x^{\mathsf T}\,d\gamma_2(x)
                      :\mathbb R^2\longrightarrow\mathbf1^\perp .
\]
This is positive by full moment rank at an actual planar maximizer.
If
\[
 m\le\min\left\{\frac{\sigma}{4},
                    \frac{\sigma}{2(\sqrt2 M+8/\sigma)}\right\},
\]
then
\[
       2P(S)+\left[\frac{8(2M+1)}{\sigma}
                    +\frac{64}{\sigma^2}\right]m^2
                         \ \ge\ \tfrac32 C(S,S).            \tag{BL4}
\]

To prove it, use the same unbalanced recoloring \(B\). For a
translation \(q\), denote its mass vector by \(b_B(q)\).
The derivative of the mass map at zero is \(J_B\), with
\(\|J_B-J_A\|\le\sqrt2 M m\). The derivative is
\(2\)-Lipschitz in \(q\). In fact a pair of unit directions
tests its second derivative against \((Z\cdot v)(Z\cdot w)-v\cdot w\),
whose mean absolute value is at most two for standard Gaussian
\(Z\). These estimates and the volume condition make
\(q\mapsto q-J_A^{-1}(b_B(q)-(1,1,1)/3)\) a contraction
of the radius-\(4m/\sigma\) ball into itself. Its value at
zero has norm at most \(\sqrt2 m/\sigma\). Thus a translate
\(B+q\) repairs the masses exactly.

Let \(\mathscr F(C)=S_r(C)-2\beta\cdot\boldsymbol\gamma(C)\).
The translation derivative vanishes at \(A\) by stationarity,
using cutoff translations and Gaussian domination if needed.
At \(B\) its norm is at most \(2(2M+1)m\). For the stability
term the difference of the two agreement integrands is
supported on pairs with at least one endpoint in \(S\).
With one such endpoint \(x\), the conditional mean of
\(|v\cdot(x+Y)|/(1+r)\) for any unit \(v\) is at most
\(M+1\), by the conditional Gaussian formula. This bounds
the pair derivative difference by \(2(M+1)m\).
The price term costs at most \(2Mm\) because
\(\operatorname{osc}\beta<1\), as follows by comparing
the two scores on their positive-mass winning cells.

The translation Hessian of \(\mathscr F(B+q)\) has operator
norm at most eight. Indeed the pair midpoint has variance
\((1+r)/2\), so differentiating its density twice in a unit
direction costs at most \(2/((1+r)/2)\le4\) in absolute
integral. The price term costs at most four by the same
one-endpoint calculation and \(\|\beta\|_\infty\le1\).
Thus the reduction in \(\mathscr F\) under this repair
is at most \(2(2M+1)m|q|+4|q|^2\). Insert the parameter
bound and use global maximality of \(A\) against the now
balanced partition. This proves (BL4) for all \(0<r<1\).
Its quadratic cost can be compared directly to the self
pairing using the measured moment matrix of a candidate.

## A strict exclusion for a long thin lens

Suppose in orthonormal Gaussian coordinates the lens is
\[
       S=\{(t,z):t\in I,\ l(t)<z<u(t)\}.
\]
Each boundary is an actual tie of \(k\) with its corresponding
rival. Extend the width \(w=u-l\) by zero outside \(I\). Let \(J\)
be any interval containing all its transverse coordinates,
\(b_J=\sup_{z\in J}\phi(z)\), and let \(p_J\) be the infimum
on \(J^2\) of the scalar bivariate Gaussian density \(K_r(z,z')\)
at rate \(r\). Set
\[
 W=\int w^2\,d\gamma_1,\qquad B_w=\langle w,T_r^{(1)}w\rangle_{\gamma_1}.
\]
The conditional Gaussian score derivative bound gives
\[
 |\partial_z(V_k-V_i)|,\ |\partial_z(V_k-V_j)|
                                   \le2r\phi(0)/h .
\]
Thus at each point of the lens the best rival gap is bounded by
\(2r\phi(0)/h\) times the vertical distance to the closer wall.
Integrating this tent function across each fiber gives
\(2P(S)\le (r\phi(0)b_J/h)W\).
Independence of the two coordinate pairs gives \(C(S,S)\ge p_J B_w\).
Consequently (BL1) excludes the lens whenever
\[
   \frac32 p_J B_w
            >\frac{r\phi(0)b_J}{h}W+3\cdot10^{24}e m^2.      \tag{BL2}
\]

Here is one explicit class with reserve. Suppose \(r\ge9/10\),
\(J\subset[-h/10,h/10]\), \(I\subset[-1/2,1/2]\), and the
width satisfies
\[
             \frac{\int |w'|^2\,d\gamma_1}{W}
                                  \le\frac{12e^{1/8}}{L^2},
             \qquad L=|I|\ge10h .
\]
This includes a parabolic cap, whose unweighted ratio is
\(10/L^2\), and a midpoint tent, whose unweighted ratio is
\(12/L^2\). The restriction on \(I\) bounds the Gaussian density
ratio there by \(e^{1/8}\).
Then \(p_J\ge e^{-1/50}\phi(0)^2/h\).
The scalar OU expansion and \(r^n\ge1+n\log r\) give
\[
 \frac{B_w}{W}\ge
  1-(-\log r)\frac{\int |w'|^2\,d\gamma_1}{W}
  \ge 1-\frac{.6h^2\cdot12 e^{1/8}}{L^2}>.91 .
\]
Here \(-\log r\le(1-r)/r<.6h^2\).
The difference between the self term and the score term in
(BL2) exceeds \(.33\phi(0)^2 W/h\). Also
\(m^2\le\phi(0)^2 W\) by Cauchy–Schwarz. The repair cost fits
in the reserve if \(eh\le10^{-25}\), yielding a strict
exclusion under the stated local repair hypotheses.

## The unpaid score term for a short lens

For any width supported on an interval of length \(L\),
\[
                       B_w/W\le \phi(0)L/h.                 \tag{BL3}
\]
Use \(2w(t)w(s)\le w(t)^2+w(s)^2\) on the support product
and bound the conditional probability of an interval of
length \(L\) by \(\phi(0)L/h\).
Even with \(J\) centered in the narrow slab and the repair
error omitted, the two-lateral-gradient estimate in (BL2)
requires \(B_w/W\ge 2r/3\), since \(p_J\le\phi(0)^2/h\)
and \(b_J=\phi(0)\) if the slab contains zero. That test
cannot exclude arbitrary \(L\ll h\).

What remains unpaid is \(2P(S)\), the integral of the winning
price-adjusted score over the lens above its higher rival.
For a truncated-arm surface proof, the corresponding unsigned
loss is the interaction of the missing original pair tag with
its unchanged arm. It cannot be bounded by positivity of the
two new tags alone. The
[thin spectator lens example](THREE_CELL_THIN_SPECTATOR_SURFACE_OBSTRUCTION.md)
decreases both the unsigned surface comparison and the fixed
correlation derivative. Its lenses are strictly suboptimal.
The right-contact identity or another consequence of actual
maximality is needed to control the short-lens score regret.
Even at the level of graph topology, removing all two-junction
lenses does not remove all cycles. Take the spherical cube graph
and color its faces by coordinate directions, with opposite
faces sharing one of three labels. Delete one vertex and extend
the three incident edges to infinity through that puncture.
The punctured sphere is the plane. The three faces incident to
the deleted vertex become the three exterior labels, and the
remaining bounded faces are quadrilaterals. All interior vertices
are trivalent with three distinct incident labels. This is an
embedded labeled network with one connected component meeting all
three ends and no two-edge face. The graph example imposes no
stationary score equation. To deduce acyclicity from two-junction
lens exclusion requires an additional property of actual
maximizers that also controls larger faces.
