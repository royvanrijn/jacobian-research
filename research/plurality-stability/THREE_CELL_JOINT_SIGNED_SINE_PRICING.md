# Joint pricing in the signed radial residual metric

The supplied stage-51 comparison for \(r=98/125\), with relative
reserve \(10^{-5}\), admits the first sine gain \(F\ge(59/20)V\)
throughout its entire amplitude domain. The full cover has
765 ordinary priced boxes, 165 boxes with a signed field, and
four analytic boxes. Its largest directed priced upper bound
is below \(2.249694787<9/4\). The independent low-amplitude test
covers \(A\le173/1000\) at resolvent price \(393/100\).
The result supplies one fixed stage of the bootstrap.

[Signed spectral sine support](THREE_CELL_SIGNED_SPECTRAL_SINE_SUPPORT.md)
· [Full-cover checker](check_three_cell_signed_sine_gain_784.py)
· [Full-cover receipt](three_cell_signed_sine_gain_784_verification.json.xz)

## A common metric for the signed fields

Use the balanced feature map \(B\), projection \(P\) off the unit modal trial \(\varphi\), and \(\beta=B\varphi\) from SRF1–SRF2. Put \(G=BPB^\top\) and \(S=\tau I-G\). A directed diagonal scaling verifies \(S\succeq 3I/4\). Let \(Q\) have the first \(m\) coordinate probes and \(\beta\) as its columns and set \(C=Q^\top GS^{-1}Q\).

For field columns \(\alpha_i\in\mathbb R^m\) with \(\sum_i\alpha_i=0\), extend each column by zero to the other feature coordinates. Applying SRF1 to \(B^\top\alpha_i\) gives the upper field bound \(A(v\cdot c+\sigma)\) at modal amplitude \(A\) and centered label direction \(v\), where
\[
 c_i=(\beta_{[m]}+C_{[m],m+1})^\top\alpha_i,\qquad
 \sigma^2=\left(|\beta|^2-\tau+C_{m+1,m+1}\right)
                 \sum_i\alpha_i^\top C_{[m],[m]}\alpha_i.
\]
For a family of candidate fields \(\alpha(\lambda)=\sum_a\lambda_a\alpha^a\), this radius has the form \(\sqrt{\lambda^\top K\lambda}\), with \(K_{ab}=U\sum_i(\alpha_i^a)^\top C_{[m],[m]}\alpha_i^b\) and \(U=|\beta|^2-\tau+C_{m+1,m+1}\). The common metric preserves cross terms between field directions. The priced objective includes the field bound in the same angular maximum as the modal price.

For each batch the verifier uses one fixed dyadic trial \(X\) for \(SX=GQ\). The residual \(R=GQ-SX\) gives
\[
 C=\tau^{-1}\left(Q^\top GQ+(GQ)^\top X+
                   X^\top (GQ)-X^\top SX+R^\top S^{-1}R\right).
\]
The remaining entry \((R^\top S^{-1}R)_{ij}/\tau\) has absolute value at most \(\|R_i\|\|R_j\|/(\tau(3/4))\). Each box retains a different coefficient vector, rounded at denominator \(2^{28}\). The shared inverse enclosure provides its center and radius, and the existing signed sine oracle verifies the actual box support by directed Gaussian quadrature. The low-amplitude branch independently verifies the same gain through \(A=173/1000\) at resolvent price \(393/100\).

## Accounting for metric uncertainty in the price search

Entrywise metric enclosures can substantially enlarge the radius of a field whose nominal quadratic form is small by cancellation. In one twelve-feature trial, the midpoint radius was about \(0.09884\) and the directed radius was about \(0.31766\). This difference added more than \(0.048\) to its outer bound. The midpoint modal center contributed about \(0.0022\) by comparison.

If \(C_0\) is a symmetric midpoint matrix and the symmetric nonnegative matrix \(D\) bounds entry errors, then
\[
 C\preceq C_0+\operatorname{diag}(D\mathbf1).
\]
The inequality follows from \(2|\alpha_i\alpha_j|\le\alpha_i^2+\alpha_j^2\). The twelve-feature price proposals use this upper matrix to account for the enclosure margin during optimization. The verifier applies the original directed matrix identity to the resulting exact field. All twelve of these boxes had failed the directed check when the price proposals used the midpoint metric. The robust proposals passed without subdividing a box or refining the quadrature.

## Complete support and replay

The proposal search retained the common upper metric to price each
box jointly in its amplitude and angle, with adaptive refinement
where a price could not be reused. For the proof the resulting
ordinary, signed, and analytic boxes are verified to form the
entire rational outer root. The directed oracle checks every box
with its fixed dyadic price. The ordinary branch uses the same
score, balance and residual constraints with a zero signed field.
The analytic boxes use the already certified sine curvature
bound. The separate low-amplitude proof uses the full resolvent.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_sine_gain_784.py --workers 4
~~~

The live dispatch checks that the current state exactly matches
the receipt before using this gain. The terminal comparison at
\(98/125\) remains open.

The earlier matched pilots had twelve boxes each. Their upper
bounds were below \(1.115455054\) and \(2.232217998\) with five
and twelve radial feature coordinates. Their separately replayable
receipt retains the same stage for both:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_joint_signed_sine_pricing.py
~~~

[Matched-pilot checker](check_three_cell_joint_signed_sine_pricing.py)
· [Matched-pilot receipt](three_cell_joint_signed_sine_pricing_verification.json.xz)
