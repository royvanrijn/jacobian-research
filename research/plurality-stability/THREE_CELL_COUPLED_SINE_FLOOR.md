# Coupled sine remainder for late radial comparisons

Let \(p\) be any random point of the label simplex \(\Delta_3\). Write \(z=p-(1,1,1)/3\), \(\mu=\mathbb Ez\), \(R=\mathbb E|z|^2\), \(V=R-|\mu|^2\), and \(s_i=\mathbb E\sin(\pi p_i)\). The combined first sine coefficient is
\[
 F=\frac94-|s|^2-\frac{11}{4}R+\frac54|\mu|^2.
\]
The following bounds hold without a separate restriction on the tilted mean.

| Raw moment upper bound | Lower bound on \(F/V\) |
|---:|---:|
| \(83/1000\) | \(27/10\) |
| \(81/1000\) | \(11/4\) |
| \(79/1000\) | \(14/5\) |
| \(77/1000\) | \(57/20\) |
| \(73/1000\) | \(29/10\) |
| \(3/50\) | \(3\) |
| \(47/1000\) | \(31/10\) |

[The exact first coefficient and the PT8 mixture](THREE_CELL_PROFILE_SINE_COMPARISON.md)

## Pointwise sine remainder

Put \(s_0=\sqrt3/2\), \(b_0=\pi/2\), and \(r_i=\sin(\pi p_i)-s_0-b_0z_i\). For \(z\ne0\) set
\[
 C(p)=-\frac{\sum_i r_i}{|z|^2},\qquad
 K(p)=\frac{|\operatorname{proj}_{\mathbf1^\perp}r|}{|z|^2}.
\]
The directed triangle calculation gives
\[
 \frac{179}{50}\le C(p)\le\frac{443}{100},\qquad
 K(p)\le\min\left(\frac{207}{100},\frac52C(p)-\frac{39}{5}\right).
\]
In the centered box \(\max_i|z_i|\le1/40\), Taylor expansion gives
\[
 r_i=-\frac{\pi^2s_0}{2}z_i^2+e_i,\qquad
 |e_i|\le\frac{\pi^3}{240}z_i^2 .
\]
The exact identity \(\|\operatorname{proj}_{\mathbf1^\perp}(z_i^2)\|=|z|^2/\sqrt6\) then proves both pointwise bounds there. For the remaining full triangle it suffices to check the chamber \(p=(t,(1-t)/2-y,(1-t)/2+y)\) with \(t,y\ge0\), \(3t+2y\le1\). The checker uses the degree-18 Taylor polynomial for \(-r_i/z_i^2\) in its regularized form, with the explicit sine remainder through order 19. It multiplies each comparison by the appropriate power of \(|z|^2\). The two projected norm bounds are squared after using the positive lower bound on \(C\). Intervals for the residual derivatives supply centered comparisons where direct interval evaluation is insufficient. The splitting covers the whole chamber, including the boundary. The checker visits 2,303 boxes, with 1,134 strict noncentral leaves and 18 leaves in the Taylor neighborhood.

[Directed simplex checker](prove_coupled_sine_floor.py)

## Averaged coefficient

When \(R>0\), average \(C(p)\) against the probability measure with Radon–Nikodym derivative \(|z|^2/R\) and denote the result by \(C\). Then
\[
 \sum_i s_i=3s_0-CR,\qquad
 \big|\operatorname{proj}_{\mathbf1^\perp}s-b_0\mu\big|\le R\,K_C,\qquad
 K_C=\min\left(\frac{207}{100},\frac52 C-\frac{39}{5}\right).
\]
Each of the two bounds for the projected remainder follows by averaging its pointwise counterpart, retaining the same \(C\). For a required gain \(q\), put \(\ell=11/4+q\) and \(b=5/4+q>b_0^2\). Completing the square in \(m=|\mu|\) gives
\[
 \begin{aligned}
 F-qV
 &\ge (2s_0C-\ell)R-\frac{C^2R^2}{3}
     -(b_0m+K_CR)^2+b m^2\\
 &\ge R\left[2s_0C-\ell
       -R\left(\frac{C^2}{3}
             +\left(1+\frac{b_0^2}{b-b_0^2}\right)K_C^2\right)\right].
 \end{aligned}
\]
With the table's upper bound on \(R\), the bracket is concave in \(C\) on each linear piece of \(K_C\). The directed checker tests the two endpoints \(179/50\), \(443/100\) and the breakpoint where the two bounds on \(K_C\) coincide. The case \(R=0\) follows directly from \(p=p_*\) almost surely.

These gains enter the maximum of valid bounds for the existing PT8 coefficient. They use the same positive extraction allocation, and an activated \(q\) remains valid for the hypothetical adverse profile at each later stage. The profile interval checker, the older support tapes, and their source pins can therefore be retained.


## Archived correlation comparison through \(77/100\)

The full comparison on this section's interval awaits corrected
replay under the [finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md).
The pointwise and averaged inequalities above have their own directed
check and apply without that interval theorem.

Four ordinary priced-sine comparisons extend the previously covered interval from \(3069/4000\) to \(3073/4000\). Their final norm bounds, including the omitted-mode trace, are \(1.965125671\), \(1.967226848\), \(1.988787208\), and \(1.991957458\), respectively. Their adjacent endpoints are \(3069/4000,\ 307/400,\ 3071/4000,\ 96/125,\ 3073/4000\).

[Exact preceding priced-sine receipt](three_cell_profile_sine_interval_to76825_verification.json.xz)

The coupled sine floor supplies seven more closed comparison slabs.

| Interval | First coupled gain stage | Gain updates | Final norm plus tail |
|---|---:|---:|---:|
| \([3073/4000,1537/2000]\) | 25 | 30 | 1.983410919 |
| \([1537/2000,123/160]\) | 26 | 31 | 1.973187480 |
| \([123/160,769/1000]\) | 26 | 31 | 1.987365413 |
| \([769/1000,3077/4000]\) | 27 | 32 | 1.992091818 |
| \([3077/4000,1539/2000]\) | 28 | 34 | 1.967047153 |
| \([1539/2000,3079/4000]\) | 29 | 35 | 1.987011690 |
| \([3079/4000,77/100]\) | 34 | 40 | 1.990607621 |

All seven use the existing priced gains \(9/5,12/5,53/20\) at stages \(6,13,22\), except that the last slab uses stage 14 for the second priced gain. After the last priced gain, the coupled floor supplies the remaining increases on every slab. The fixed replay checks the complete interval modal comparison, the exact floor activation stages, and all priced and analytic leaves. No unresolved leaves remain. Each final norm bound is strictly below \(2-10^{-5}\); the strict deficit for nonconstant widths and the constant-width angular equality case give unrestricted simplex optimality and uniqueness for every \(0<\rho\le77/100\) in every admissible dimension.

[Coupled interval checker](check_three_cell_profile_sine_coupled_interval.py) · [Exact coupled interval receipt](three_cell_profile_sine_coupled_interval_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_interval.py --receipt research/plurality-stability/three_cell_profile_sine_interval_to76825_verification.json.xz --workers 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_coupled_interval.py --workers 7
~~~
