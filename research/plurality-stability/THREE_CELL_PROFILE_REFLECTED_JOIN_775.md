# Reflected comparison through \(39/50\)

The regular three-cell simplex uniquely maximizes balanced Gaussian
noise stability in every \(d\ge 2\) for \(0<\rho\le39/50\), up to
rotations, relabelling and null sets. The sharp asymptotic balanced
low-influence voting inequality holds throughout the same interval.

The fixed reserve at \(1531/2000\) is \(1/780\). The fixed
reserve at \(31/40\) is \(1/500\). The comparisons verify these
relative reserves on their respective singleton lower rows, for
every measurable balanced circular width profile.
[Left endpoint and contiguous lower interval](THREE_CELL_PROFILE_REFLECTED_JOIN_7655.md)
· [Right endpoint](THREE_CELL_PROFILE_SINE_LARGER_RESERVE.md)

For a fixed balanced profile \(p\), write \(X_\rho(p)\) for its
independently aligned-arc gain over the constant simplex widths.
Use \(u=\rho/\sqrt{1-\rho^2}\) and write \(B_-,B_+\) for the same
profile's weighted squared width difference in the two endpoint
rows. Use the reflected curvature formula of (SC1)–(SC7) on
\([1531/2000,31/40]\). Each of the two reflected Hermite heads has
directed radial bounds
\[
                        (1.83,1.46,1.32,1.01,0.63,0.24).
\]
The shared angular-width comparison gives \(5.91\) for the head.
The reflected score loss is below \(3.175427\) by evaluating
sixteen directed subintervals of \(u\). For all degrees \(m\ge6\)
the curvature contribution is nonnegative, since
\(3u_+^2<5\). Thus the same physical profile obeys both
\(\partial_u^2X_\rho\ge-CB_-\) and
\(\partial_u^2X_\rho\ge-CB_+\), with \(C<9.085427\).
The full chord charge \(C(u_+-u_-)^2/2\) is below \(0.006096661\).
The straight-line comparison is strict for \(p\ne p_*\), since
\[
  \left(\sqrt{1/780}+\sqrt{1/500}\right)^2
    - C(u_+-u_-)^2/2 > 0.000387953.
\]
Indeed, using \(B_*=\min(B_-,B_+)\) and
\(\theta=(u-u_-)/(u_+-u_-)\), the gain is bounded above by
\(B_*[-(1-\theta)/780-\theta/500
+\theta(1-\theta)C(u_+-u_-)^2/2]\). In the interior divide by
\(\theta(1-\theta)\) and minimize
\(1/(780\theta)+1/(500(1-\theta))\).
[Reflected spectral and score comparison](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

Circular rearrangement passes the strict width comparison to
actual partitions. Constant widths with equality give only the
simplex by the fixed-width angular equality case. Together with
planar dimension reduction, the adjoining lower interval and
the separately proved band \([31/40,39/50]\), this gives the
stated contiguous result.
[Balanced Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)

The checker checks the two fixed endpoint receipt scopes and
verifies the curvature and interpolation.
Replay the endpoint commands in their respective proof notes to
check the reserves themselves.

~~~sh
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_reflected_join_775.py
~~~

[Directed long-chord replay](check_three_cell_profile_reflected_join_775.py)
