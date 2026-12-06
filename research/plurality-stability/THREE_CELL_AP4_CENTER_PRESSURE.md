# An unrestricted-width comparison from the origin score

Let \(p(t)\in\Delta_3\) be balanced under \(d\nu(t)=e^{-t}dt\), and set \(z=p-(1,1,1)/3\). Use
\[
 \psi_s(t)=\frac{\exp[-s^2t/(1-s^2)]}{\sqrt{1-s^2}},
 \qquad B_s=\int \psi_s z\,d\nu .
\]
Throughout \([.892,.928]\), every nonconstant profile with independently aligned-arc gain \(X_r(p)\ge0\) satisfies
\[
                 |B_r|> c_r\sqrt{E_{r_-}(p)}.                 \tag{OP1}
\]
Use \(c_r=.045\) through .920 and \(c_r=.043\) on the remaining slabs. Here \(r_-\) is the left endpoint of the width-\(.004\) slab containing \(r\), and \(E_{r_-}=\int D_{r_-}^{-}(t)|z(t)|^2\,d\nu(t)\) uses the directed lower AP4 radial row specified below. In particular every balanced ordinary planar partition of at least simplex stability whose three unadjusted scores agree at the origin has equal widths and is the regular simplex, up to rotation and relabelling. This covers pressure-free centered junctions without a pointwise width hypothesis.

## From the AP4 quadratic to one measured tilt

Apply the global AP4 paired-arc inequality from the [sharp aligned-pair comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md), keeping the ordinary balance projection. Let \(D_{r_-}^{-}\) be the lower step row in the corresponding verifier with refinement four. This row bounds the true AP4 row from below at every rate in the slab. The \(N\)-mode Gram uses the upper-rate Laguerres and the exact centered reciprocal-row measure.

At each slab use its midpoint \(s\) as the frozen tilt. The directed spectral comparison is
\[
         X_r(p)\le 4|B_s|^2-.017 E_{r_-}(p).                    \tag{OP2}
\]
To verify it, take the signed AP4 energy matrix \(P\) on the first \(N=56\) Laguerre modes of both radial polynomial families, with angular frequencies through \(M=62\). Its construction freezes negative angular squares at the lower rate and positive squares at the upper rate. Compute the prescribed AP4 upper tail. Enclose the rectangular cross Gram of the retained Laguerres with \(2\psi_s\) and its scalar self Gram in the same reciprocal measure. The mean is projected out from all three blocks, including the tilt; its independent coordinate is the exact balanced mean \(B_s\).

Let \(G\) be the balanced ordinary Laguerre Gram, let \(b\) be the cross column of \(2\psi_s\), and let \(h\) be its squared norm after projection. Directed block Cholesky gives \(P=LL^{\mathsf T}\), where positivity here is verified for each specific finite matrix, rather than assumed for a general signed kernel. If \(k=.983-\text{tail}\), verify
\[
       k+h>0,\qquad
       kI-L^{\mathsf T}GL+\frac{L^{\mathsf T}bb^{\mathsf T}L}{k+h}\succ0 .
\]
This is the Schur comparison for the positive feature energy minus the single signed square of \(2B_s\), in the \(E_{r_-}\) norm. It follows directly from the rank-one Woodbury identity, or by comparing the positive feature map with \(kI\) plus the negative feature's positive Gram. The AP4 row subtracts at least \(E_{r_-}\), completing (OP2). The proof retains the negative even angular energy in \(P\). The complete run has a minimum final pivot greater than \(.06820\) and largest omitted tail below \(.002790\).

## Move the frozen tilt to the actual origin scale

For \(d_s=1-s^2\), the derivative of this probe is
\[
 \partial_s\psi_s(t)=\frac{s}{d_s^{3/2}}
                    e^{-s^2 t/d_s}(1-2t/d_s).
\]
On a slab \([\ell,h]\), use \(s/d_s^{3/2}\le h/d_h^{3/2}\), the lower exponential coefficient \(\ell^2/d_\ell\), and
\[
 |1-2t/d_s|\le |1-2t/d_\ell|+2t(1/d_h-1/d_\ell).
\]
The two resulting reciprocal-row norm integrals are exact incomplete Gamma moments of a squared affine function and of \(t^2\). Multiplying by the half slab width and using Cauchy--Schwarz gives
\[
       |B_s-B_r|\le .021726\,\sqrt{E_{r_-}(p)} ,
\]
where the displayed constant is rounded up from the largest directed bound. When \(X_r(p)\ge0\), (OP2) implies \(|B_s|\ge\sqrt{.017/4}\sqrt{E_{r_-}}\). Subtract the transport error to obtain (OP1). The largest drift through .920 is below \(.019499\). The directed pressure coefficient exceeds \(.04569\) there and \(.04346\) on the full band.

## Implications for actual score geometry

For an ordinary planar partition, \(U_i(0)=T_r1_{A_i}(0)\) evaluates its radial masses under the centered Gaussian with covariance \((1-r^2)I_2\). Thus
\[
            B_r=\sqrt{1-r^2}\,[\,U(0)-(1,1,1)/3\,] .
\]
If \(B_r=0\) and the actual stability is at least the simplex value, (OP1) forces \(z=0\). Equality in the equal-width circular rearrangement then gives the regular simplex as in the [direct global comparison](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md). At an actual maximizing partition with an adjusted triple tie \(U_i(x_0)-\beta_i=1/3\), where the prices are centered, total variation between the Gaussian conditional laws at \(x_0,0\) gives
\[
 \sqrt{1-r^2}\,\|\beta\|_2+\frac r{\sqrt\pi}|x_0|
                         > c_r\sqrt{E_{r_-}(p)}
\]
unless the partition is the simplex. Indeed \(\|U(x_0)-U(0)\|_2\le\sqrt2\,\mathrm{TV}(N(rx_0,dI_2),N(0,dI_2))\le r|x_0|/\sqrt{\pi d}\). This gives an explicit pressure-or-displacement requirement on every nonsimplex maximizer with such a junction. The inequality applies to measurable maximizers with arbitrary cell connectivity.

An exact profile consequence of \(B_r=0\) was already the two radial balances and the associated sign-change condition in the [angular saturation result](THREE_CELL_EXACT_ANGULAR_SATURATION_RIGIDITY.md). The new comparison uses those balances to control arbitrary measurable widths on a finite band.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_ap4_center_pressure.py --workers 2

Nine slabs start at .892 with size .004. The checker uses the same step row for the spectral and tilt transport bounds in each slab.
