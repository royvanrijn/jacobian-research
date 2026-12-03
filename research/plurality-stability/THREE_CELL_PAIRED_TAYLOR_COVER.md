# A stronger all-direction comparison near 0.78

Using the same frozen mode and scaling as the profile-sensitive comparison at \(r_0=39/50\), suppose that the circular widths of a balanced partition have first modal vector \(a\), amplitude \(A=|a|\), and residual \(h=p-\mathbf1/3-a\varphi\). For every label direction, if
\[
 \frac{23}{200}\le A\le\frac{29}{200},
 \qquad
 \|h\|_{L^2(W\,dn)}\le \frac{89}{200}A ,
\]
then the exact aligned-arc stability is below the simplex value by more than \(1.25\cdot10^{-5}\) for
\[
 \frac{155987}{200000}\le r\le\frac{156013}{200000}.
\]
The bound also applies to the actual balanced partition by independent circular rearrangement. The width and residual conditions are hypotheses. The comparison does not imply unrestricted optimality on this correlation band.
[Exact frozen mode and scaling](THREE_CELL_PROFILE_SENSITIVE_COVER.md)

For a reference \(q\) and a destination profile \(p\), write \(g=p-q\). On the segment between them let \(k_+\) and \(k_-\) be the two angular kernels in the scalar second derivative. With the profile-sensitive bounds \(k_+\le U\) and \(k_-\ge L\), one has \(k_-\ge k_+\). Hence the paired second derivative satisfies
\[
 \tfrac12 k_+(g+g')^2-\tfrac12 k_-(g-g')^2
 \le 2U\,|gg'|-\tfrac12 (L-U)_+(|g|-|g'|)^2 .
\]
This follows by expanding the left side as \(2k_+gg'-\tfrac12(k_--k_+)(g-g')^2\). The right side leaves the lower diagonal row in (PH2) intact and replaces the previous upper mixed coefficient by \(2U+(L-U)_+\) before integration with weight \(u\,du\). The large upper bound on the difference kernel drops out of the comparison. The signed version of the same pair estimate retains more information when the modal vector is fixed.
[Signed adverse modal comparison](THREE_CELL_ADVERSE_MODAL_SLICE.md)

As in (PH2)–(PH3), take an upper step value of \(U\) and a lower step value of \(L\) on each radial and interpolation cell pair. Apply the inequality itself with those two constants. Cauchy–Schwarz and weighted positive row sums direct the resulting mixed kernel minus the lower diagonal. The absolute Gaussian kernel still dominates the exterior terms. The replay's 15 reference caps are below \(3.275\). Using the common cap \(17/5\) and strong penalty \(3/10\) gives the priced tangent parameter \(37/10\). The directed triangle support verifies a 25-leaf cover of the complete amplitude and angle rectangle, with center-rate deficit exceeding \(9.51\cdot10^{-5}\).
[Priced tangents and angular coverage](THREE_CELL_PRICED_MODAL_COVER.md)

For a fixed balanced profile the sum of its nonconstant Hermite weights is \(2/3\), as for the simplex. At \(r\le781/1000\), the maximum of \(m r^{m-1}\) is at most \(4(781/1000)^3\), as follows from the consecutive ratios at \(781/1000\). The absolute difference of the two slopes is therefore at most \((8/3)(781/1000)^3\). The replay subtracts this rate error using the stated endpoints and retains the displayed strict deficit throughout the band.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_paired_taylor_cover.py --verify
~~~

[Checker](check_three_cell_paired_taylor_cover.py)
· [Directed receipt](three_cell_paired_taylor_cover_verification.json.xz)
