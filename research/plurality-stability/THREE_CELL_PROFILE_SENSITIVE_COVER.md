# Profile-sensitive modal comparison near 0.78

Freeze the radial coordinate \(y=\sqrt{t/(1-r_0^2)}\) at \(r_0=39/50\) and use the exact finite radial row at that rate with the initial first gain \(12/25\). Write \(W=yQ(y)e^{-r_0^2y^2}/4\) for \(y<10\) and \(W=11/25\) for \(y\ge10\). The rescaled measure is \(dn=2y e^{-(1-r_0^2)y^2}dy\). The normalized trial \(\varphi\) uses the 225-feature dyadic direction at \(r_0\) retained in the receipt. Its normalization and projection of ordinary balance use the same moment formula as in the clipped-reference comparison. All these quantities are fixed throughout the rate interval below.
[Normalization and projection convention](THREE_CELL_CLIPPED_REFERENCE_COMPARISON.md#directed-sector-at-three-quarters)

Let \(p(y)\in\Delta_3\) represent a balanced radial profile, with \(b=\mathbf1/3\), \(H=L^2(W\,dn)\), \(a=\langle p-b,\varphi\rangle_H\), and \(A=|a|\). For every direction of \(a\), if
\[
  \frac{23}{200}\le A\le\frac{29}{200},
 \qquad
  \|p-b-a\varphi\|_H\le \frac25 A ,
 \tag{PH1}
\]
then the exact aligned-arc stability is below the simplex value by more than \(5\cdot 10^{-6}\) throughout
\[
  \frac{77999}{10^5}\le r\le\frac{78001}{10^5}.
\]
It follows from independent circular rearrangement that the same strict upper bound holds for every balanced partition with circular widths in this domain. The modal hypotheses are conditional restrictions on those widths.

## An upper Taylor bound with the negative diagonal retained

Use \(r=r_0\), \(d=1-r^2\), \(k=r^2\), and write
\[
 \mathfrak K_\alpha(y,t)
    =d\exp[-k(y^2+t^2)+2r\alpha yt].
\]
This is the kernel relative to \(dn(y)dn(t)\) of the radial pairing with angular factor \(\exp(2r\alpha yt)\). Fix a simplex-valued reference \(q\). In the second derivatives of the scalar arc pairing, use the reference-to-profile segment
\[
 x_u(y)=u q_i(y)+(1-u)p_i(y),\qquad 0\le u\le1 .
\]
For \(m_i(y,t)=\min(q_i(y)+q_i(t),2-q_i(y)-q_i(t))\) and \(b_i(y,t)=|q_i(y)-q_i(t)|\), set
\[
 \alpha_+(u)=\cos(\pi u m_i(y,t)),\qquad
 \alpha_-(u)=\cos(\pi(1-u+u b_i(y,t))).
\]
Indeed \(u m_i\le x_u(y)+x_u(t)\le 2-u m_i\) and
\(|x_u(y)-x_u(t)|\le 1-u+u b_i\). It follows from (C3) that the mixed derivative is bounded above by the half-sum of the kernels with parameters \(1\) and \(\alpha_+(u)\). Its nonnegative sign allows both endpoint variations to be replaced by their absolute values. The negative diagonal derivative has magnitude bounded below by
\(\frac12(\mathfrak K_{\alpha_-(u)}-\mathfrak K_{\alpha_+(u)})_+\) in the radial pairing. Under the Taylor integral the upper mixed kernel and lower nonnegative diagonal row are therefore
\[
 \mathfrak L_i(y,t)=\tfrac12\mathfrak K_1(y,t)
       +\int_0^1 u\,\mathfrak K_{\alpha_+(u)}(y,t)\,du ,
 \qquad
 D_i(y)=\int\int_0^1 u\,(\mathfrak K_{\alpha_-(u)}
                           -\mathfrak K_{\alpha_+(u)})_+\,du\,dn(t).
 \tag{PH2}
\]
The two pure second derivatives contribute the same diagonal integral by symmetry. For \(h=p-q\) the resulting Taylor error is at most
\[
 \sum_i\left[\iint\mathfrak L_i(y,t)|h_i(y)h_i(t)|\,dn(y)dn(t)
                      -\int D_i(y)|h_i(y)|^2\,dn(y)\right].
 \tag{PH3}
\]
Only the expansion at this reference is used. It holds for every destination profile in the simplex without any pointwise closeness assumption.

## Verifying the reference cap

For each retained reference, split \(0\le y\le12\) into cells of length \(1/16\) aligned with the reference panels. Bound the reference widths in each cell by their dyadic enclosure with denominator \(128\). For pairs of cells, take a lower bound on \(m_i\) and an upper bound on \(b_i\) from these enclosures. Subdivide \(0\le u\le1\) into 24 equal intervals and use left endpoints for an upper \(\alpha_+\) and lower \(\alpha_-\). This follows by cosine monotonicity on \([0,\pi]\). The integral of \(u\) is kept exactly on each interval. Use interval extrema of
\[
 -k(y-t)^2+2(r\alpha-k)yt
\]
to bound the kernel on a cell pair. Taking the positive part after subtracting the upper and lower exponentials bounds the lower diagonal row in (PH2).

For cells \(C,D\), multiply the resulting upper mixed-kernel coefficient by
\(\sqrt{\int_C dn/W\int_D dn/W}\), as justified by Cauchy–Schwarz. This gives a symmetric nonnegative matrix \(M_i\). The diagonal contribution on \(C\) is bounded below using \(\inf_C D_i/\sup_C W\). Calling this lower bound \(\delta_{i,C}\), the Rayleigh quotient on the interior is bounded above by that of \(M_i-\operatorname{diag}(\delta_i)\) on the vector with entries \(\|\mathbf1_C h_i\|_H\). For a positive test vector \(v\), a valid upper bound on the largest eigenvalue of this matrix is
\[
 \max_C\left(\frac{(M_iv)_C}{v_C}-\delta_{i,C}\right).
\]
This is the weighted row sum bound after adding a scalar diagonal to make the matrix nonnegative. Every test vector in the replay is an exact positive integer vector.

On \(y\ge12\) the trace of the positive semidefinite absolute kernel \(\mathfrak K_1\) is less than \(0.017286\). The entire absolute kernel has directed norm below 8, shown by an uncentered 225-feature Gram bound and the remaining positive trace. Positivity of this kernel bounds the cross term between interior and exterior by Cauchy–Schwarz in its quadratic form, with block norm at most \(\sqrt{8\operatorname{tr}_{[12,\infty)}\mathfrak K_1}\). Entrywise domination transfers this bound to the mixed term in (PH3). The exterior diagonal contribution may be dropped. The resulting two-by-two upper comparison gives an upper Taylor coefficient below \(43/10\) for all eight retained references.

## Priced cover and correlation interval

Use the priced tangent (PM3)–(PM4) with reference Taylor cap \(C=43/10\) and slack \(\epsilon=1/2\), giving \(\lambda=24/5\). For the omitted polar derivative use the absolute cap 8. The checker verifies a complete 49-leaf cover of (PH1) with center-rate deficit exceeding \(3.84\cdot10^{-5}\).
[Priced tangents and implementation of the angular cover](THREE_CELL_PRICED_MODAL_COVER.md)

For a fixed balanced radial profile the three aligned arcs define ordinary indicator functions, one per label. They can overlap, but each has mass \(1/3\), and the sum of their squared norms is one. Hence their aggregate nonconstant Hermite mass is \(2/3\), just as for the simplex. For \(0<r\le4/5\) and \(m\ge1\),
\[
 m r^{m-1}\le\sum_{j=0}^{m-1}r^j\le5.
\]
Both stability slopes therefore lie between \(0\) and \(10/3\), so their difference in absolute value is at most \(10/3\). Keeping the profile and trial fixed extends the strict center-rate comparison to the stated correlation interval with loss at most \((10/3)10^{-5}\). This extends the conditional comparison on the same modal domain. It does not impose (PH1) on an arbitrary maximizer.

## Explicit overlap with the radial spectral tests

A correction of the first retained reference gives an exactly balanced example inside (PH1). On its zero-indexed panel 128, subtract the three ordinary balance errors divided by the measure of that panel and leave all other widths unchanged. The errors sum to zero. The corrected widths stay in the simplex and the ordinary masses equal \(1/3\) exactly. The replay gives \(A\) between \(0.12502\) and \(0.12504\), and residual ratio below \(0.337\).

For this profile the positive part of the full-row quadratic comparison through order 63 exceeds twice its lower-row squared norm by more than \(0.0077\). The orders beyond 63 have nonnegative coefficients. Thus the profile passes the necessary adverse quadratic test used before the priced comparison. The conditional band excludes profiles missed by that test.
[Full-row adverse spectral test](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#centering-in-the-full-row-norm)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sensitive_cover.py --verify
~~~

[Checker](check_three_cell_profile_sensitive_cover.py)
· [Directed receipt](three_cell_profile_sensitive_cover_verification.json.xz)
