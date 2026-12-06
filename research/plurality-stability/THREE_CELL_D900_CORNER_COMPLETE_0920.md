# A complete far-corner comparison through .920

Use the fixed physical D900 and second .920 Laguerre probes of the
[two-probe comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md). For a balanced
measurable width profile write its two centered label moments as
\(\beta_a=(x_a,y_a-x_a,-y_a)\), using a common label order. Define
\[
 T=\operatorname{conv}\{(.27280625,.205665625),(.28241875,.2123),(.2761234375,.2123)\}.
\]
The independently aligned-arc value is strictly below the simplex value
throughout \(r\in[.892,.920]\) for every balanced width profile with
\((x_1,y_1)\in T\), with uniform deficit greater than .00117. This
covers the entire conditional second-moment region over the first
triangle.

## The full conditional moment rectangle

For \(y_1\ge .21175\) the [binary contrast cap](THREE_CELL_D900_BINARY_CAP.md)
applies throughout this rate interval with deficit greater than .00117.
The [conditional head support](THREE_CELL_D900_CORNER_WINGS_0920.md)
checks that on \(T_0=T\cap\{y_1\le .21175\}\) every feasible second
moment satisfies
\[
 (x_2,y_2)\in[-.002136,.156596]\times[.164082,.311215].
\]
The new right-endpoint comparison covers that full product with a fixed
pair of exact moment prices and a single balanced radial residual
template. It uses no subdivisions of the conditional head box or
assumptions on realizability of the widths by particular angular shapes.

The joint inverse-Gram bound uses the row \(c=.8\), the same positive
definite probe penalty \(\Theta\) and the tail \(e=1559657/5000000000\)
as in the [two-probe comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md).
Let \(D_*\) be the checked sharp radial row and \(Q_{\rm head}\) the
64-degree radial kernel in the Laguerre basis. On the balanced space the
operator
\[
 H=(.8-e)D_*-Q_{\rm head}+\Phi\Theta\Phi^{\mathsf T}
\]
is positive semidefinite. For an exactly balanced step template \(g\)
the directed checker applies this inequality to \(z-g\), where
\(z=p-(1,1,1)/3\) is the corresponding radial displacement. This supplies
the signed linear term \(-2\langle Hg,z\rangle\) and the fixed cost
\(\langle g,Hg\rangle\). The checked formula for the angular variance
uses the positive angular radial Laplacians \(A_m\) and the companion
step templates \(v_m\). The exact term \(-\langle A_m h_m,h_m\rangle\)
is bounded above by \(-2\langle A_m v_m,h_m\rangle+
\langle A_m v_m,v_m\rangle\). Here \(h_{m,i}(t)=\sin(m\pi p_i(t))\).
The replay keeps all three widths in the joint pointwise price and
uses the same signed secant integration as the earlier comparison.

The result is a fixed intercept \(U\) and the bound
\[
 S_{.920}^{\rm arc}(p)-S_{.920}(T_{\rm simplex})
 \le U+\sum_{a=1}^2\eta_a\cdot\beta_a+
       \sum_{a,b=1}^2\Theta_{ab}\,\beta_a\cdot\beta_b .
\]
The right hand side is convex jointly in the two probe moments.
Evaluating it at all twelve vertices of the full product proves a
strict right-endpoint deficit of at least .018.

## Same-profile join

The existing .892 price has reserve greater than .00278 on all of
the original first-moment triangle. For fixed widths the aligned-arc
value is convex in the correlation. The simplex curvature is at
most 7.5 on this band, so the intermediate deficit for \(T_0\) is
bounded below by
\[
 .00278(1-v)+Bv-.00294v(1-v)\qquad(0\le v\le1),
\]
where \(B\) is the verified right-endpoint reserve. This is at least
\(\min(.00278,B-.00294)\), which is at least .00278. The binary cap
supplies the stated uniform reserve on the rest of \(T\).

## Choosing the price

The numeric fit optimized the positive balanced radial completion
and the angular prices jointly. On a radial grid use the columns of \(U_{\rm fit}\)
as an orthonormal basis for the balanced displacement space for the sampled
\(H\) metric. In those coordinates the radial template cost is just the
squared norm of its coordinates, while its effect on the priced support
is affine. The two leading angular blocks were retained in all sampled
nonconstant radial directions. The fit used a gradual decrease of the
log-sum-exp temperature in the pointwise three-label support and in
the maximum over the twelve moment corners. None of the sampled
integrals or optimization stopping rules enters the proof replay.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_corner_complete_0920.py

The checker reads [the rational price input](three_cell_d900_corner_complete_0920.json).
It recomputes the signed angular intercept and conditional head support.
To recompute the inherited left intercept from its original price add
the option \(\texttt{--full-left}\). The [binary contrast cap](THREE_CELL_D900_BINARY_CAP.md)
has its own directed replay.

The [price fitter](fit_three_cell_joint_radial_angular_price.py) accepts
the existing packet as a warm start and a list of joint moment
vertices. With no vertex file it uses the twelve checked vertices
above. Fit and replay can be run separately.

    .venv/bin/python -B research/plurality-stability/fit_three_cell_joint_radial_angular_price.py --warm research/plurality-stability/three_cell_d900_corner_complete_0920.json --output /dev/shm/d900-candidate.json
    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_corner_complete_0920.py --input /dev/shm/d900-candidate.json --verified-output /dev/shm/d900-verified.json

The second command tests a new packet on the canonical corner and
writes its directed intercept only after checking the required
reserve. A different vertex domain requires its own support and
interval verification.

## Tests away from the closed triangle

Two bounded .920 refits on the first-moment boxes
\([.208,.229]\times[.106,.125]\) and
\([.172,.201]\times[.166,.196]\) still gave positive sampled
prices of approximately \(+.0285\) and \(+.0173\). Optimizing
each fitted price over a feasible 321-ring joint width moment
body decreased these values by only \(.00070\) and \(.000014\).
The positive values concern the fitted upper functional. They
identify slack beyond the bounding hull of the probe moments.

At .950, two bounded fixed-moment runs using the same two
physical probes and full first-two angular blocks gave sampled
price uppers \(+.03162,+.02447\), with feasible aligned gains
\(-.01549,-.03068\) respectively. Both runs ended at their
iteration limits. These results leave the strength of the
optimized price open at .950.
