# Pricing the joint tilted ellipse in the high-amplitude support

TRF2 establishes
\[
 R+|\mu-\chi a|^2/\nu\le M|a|^2
\]
on the actual adverse cone. Here \(R\) is the same raw moment
and \(a\) is the same label modal vector as in the priced sine
envelope. In the normalized signed objective, write
\(-b|\mu|^2\) for the original tilted mean term.
For any fixed \(h\ge0\), its valid upper replacement after
adding the ellipse slack is
\[
\begin{split}
 -b|\mu|^2+h\left(M|a|^2-R-\frac{|\mu-\chi a|^2}{\nu}\right)
 ={}& -(b+w)|\mu-\omega a|^2\\
    &+(hM-bw\chi^2/(b+w))|a|^2-hR ,
\end{split}
\]
where \(w=h/\nu\) and \(\omega=w\chi/(b+w)\).
For a fixed label mean price \(v\), a supporting hyperplane
bounds the new mean square above by
\[
 (b+w)|v|^2-2(b+w)v\cdot\mu+2w\chi v\cdot a .
\]
Thus the same signed oracle accepts an updated mean coefficient,
an adjusted raw coefficient and one extra linear modal price.
The added amplitude cost is quadratic. The existing tangent
rule applies if the total coefficient of \(|a|^2\) is negative.

The calculation requires \(b+w>0\), \(\nu>0\), \(h\ge0\),
and a nonnegative raw integrand coefficient if the original
angular mesh curvature bound is used without modification.
The price does not consume any residual energy that has already
been subtracted. It adds a nonnegative consequence of the
same adverse state. The proof therefore retains the common
label assignment, balance, raw moment and modal amplitude.

## Stage 100 at \(\rho=393/500\)

At relative reserve \(1/4000\), the actual stage-100 comparison
establishes gain \(17/5\). The full tilted low branch covers
\(A\le13/200\) with raw moment below \(7118/10^6\).
The high cover consists of 87 inherited ordinary prices and
207 signed directional leaves. Every directional leaf uses
the conditioned amplitude bounds. Fourteen also use nonzero
TRF2 ellipse prices. The exact rational boxes cover the whole
normalized high-amplitude domain.

The checker verifies the exact state scope, TRF2 quantities
at price 3 with 1400 panels, the 128 low raw bins, each
fixed ellipse and residual price, and all high cells.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage100_directional_786.py --workers 3
~~~

This gain advances the radial bootstrap at the preserved reserve.
A strict terminal centered norm and the reflected correlation join
are required to extend the unconditional interval.
