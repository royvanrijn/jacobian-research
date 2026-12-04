# Joint pricing in the signed radial residual metric

At the supplied stage-51 comparison for \(r=98/125\), two batches of twelve outer boxes satisfy the first sine gain \(F\ge(59/20)V\). The checks use its centered adverse-profile ellipsoid with relative reserve \(10^{-5}\). The two batches use five and twelve radial feature coordinates, respectively. Their upper bounds for the sine support objective are below \(1.115455054\) and \(2.232217998\), where the required bound is \(9/4\). Neither batch covers the full outer root.

[Signed spectral sine support](THREE_CELL_SIGNED_SPECTRAL_SINE_SUPPORT.md)
· [Directed checker](check_three_cell_joint_signed_sine_pricing.py)
· [Fixed-stage receipt](three_cell_joint_signed_sine_pricing_verification.json.xz)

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

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_joint_signed_sine_pricing.py
~~~

The receipt retains the exact stage and the two partial collections of signed prices. The verification proves these conditional box inequalities and the low-amplitude inequality. A full cover at this stage and a terminal global comparison at \(98/125\) remain separate obligations.
