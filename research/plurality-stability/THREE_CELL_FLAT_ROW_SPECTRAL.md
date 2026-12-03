# Flat exterior row and the centered radial spectrum

The sharp aligned-arc row has limit \(1/2\) at large radius.
An explicit lower bound by a positive constant yields a sharper
exterior Gram and a smaller bound on the omitted positive features.
Use the notation of (GH3), (SP4), and (FR1), with
\(b=\sqrt\kappa\,\sqrt t=\rho y\).
[Sharp positive arc estimate](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)
· [Full-row normalization](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#centering-in-the-full-row-norm)

## Exact folded row

After folding the angular densities on \([0,1/2]\), write
\[
 f_{\mathrm e}(v)=
 \begin{cases}2-9v&v\le1/3,\\-1&v\ge1/3,\end{cases}
 \qquad
 f_{\mathrm o}(v)=
 \begin{cases}2-v&v\le1/3,\\5(1-2v)&v\ge1/3.\end{cases}
\]
The two radial generating functions of even and odd powers are
\[
\begin{split}
 \int_0^\infty2s e^{-s^2}\cosh(2cs)\,ds
       &=1+\sqrt\pi\,c e^{c^2}\operatorname{erf}(c),\\
 \int_0^\infty2s e^{-s^2}\sinh(2cs)\,ds
       &=\sqrt\pi\,c e^{c^2}.
\end{split}
\]
Integrate by parts and complete the square. In the first integral
the boundary term is one, and in the second it is zero.
The integral of \(f_{\mathrm e}\) is zero, so the first constant term
cancels from the even row. Changing variables to \(w=b\sin(\pi v)\)
gives the exact row
\[
 J(t)=\frac1{4\sqrt\pi}\int_0^b e^{-w^2}
 \left[f_{\mathrm o}\!\left(\frac{\arcsin(w/b)}\pi\right)
   +f_{\mathrm e}\!\left(\frac{\arcsin(w/b)}\pi\right)
          \operatorname{erf}\!\left(\sqrt{b^2-w^2}\right)\right]dw .
 \tag{FS1}
\]
Both functions are bounded, and both tend to two at zero. Dominated
convergence in (FS1) gives \(J(t)\to1/2\) as \(b\to\infty\).

## Uniform exterior floors

Fix \(B>0\) and suppose \(b\ge B\). The odd density is nonnegative
and is at least \(2-4v\). The chord bound
\(\arcsin x\le\pi x/2\) on \([0,1]\) gives the odd lower bound obtained
by integrating \(2-2w/B\) on \([0,B]\).
For the even part put \(A=B\sin(2\pi/9)\) and
\(E=\operatorname{erf}(B\cos(2\pi/9))\).
On \(0\le w\le A\), convexity of \(\arcsin x\) and the chord up to
\(\sin(2\pi/9)\) give \(f_{\mathrm e}\ge 2-2w/A\ge0\), and the
error function factor in (FS1) is at least \(E\).
On the remaining interval the product is at least \(-1\).
Integrating these three estimates gives
\[
 J(t)\ge
 \frac{\operatorname{erf}(B)}4
  -\frac{1-e^{-B^2}}{4\sqrt\pi B}
  +\frac{ E[\sqrt\pi\,\operatorname{erf}(A)-(1-e^{-A^2})/A]
              -(\sqrt\pi/2)\operatorname{erfc}(A)}{4\sqrt\pi}.
 \tag{FS2}
\]
The directed checker verifies usable constant floors \(3/10,2/5,21/50,
43/100,11/25\) at \(B=2,4,5,6,7\), respectively.
The Gram checker uses the last of these floors for \(y\ge10\) and
\(\rho\ge7/10\). The interior polynomial row is unchanged.
With a constant exterior row \(c\), the exterior contribution to
\(I_{m,j}\) in the centered Gram is
\[
 \frac{\Gamma((m+2)/2,[1+(j-1)\rho^2]R^2)}
             {c[1+(j-1)\rho^2]^{(m+2)/2}} .
\]

## A sharper trace bound on the omitted features

For \(\rho\in[l,u]\subset(0,1)\) let \(q_0\) be the lower
coefficient of \(y e^{-\rho^2 y^2}/4\) supplied by the initial
linear row. For each floor \(J\ge c\) on \(b\ge B\), split the
feature trace integral at \(X=B/l\). In the inner integral use the
linear row. For \(2n+1>2X^2\), differentiating
\(y^{2n+1}e^{-y^2}\) gives
\[
 \int_0^X y^{2n}e^{-y^2}\,dy
 \le \frac{X^{2n+1}e^{-X^2}}{2n+1-2X^2}.
\]
In the exterior use the constant floor and extend the comparison
integral to all \(y\ge0\). Since the folded density for \(M_n+P_n\)
is bounded above by \(2+9v\), and \(\cos^n(\pi v)\le
\exp(-n\pi^2v^2/2)\) for \(0\le v\le1/2\),
\[
 M_n+P_n\le \sqrt{\frac{2}{\pi n}}+\frac{9}{\pi^2 n}.
\]
Thus the full omitted trace starting at degree \(N\ge1\)
is at most
\[
 \frac{8X(2uX^2)^N e^{-X^2}}
      {q_0 N!(2N+1-2X^2)[1-2uX^2/(N+1)]}
 +\frac{[\sqrt{2/(\pi N)}+9/(\pi^2 N)]\,r^N}
       {2c(1+l^2)(1-r)},\qquad r=\frac{2u}{1+u^2},
 \tag{FS3}
\]
when the displayed denominators are positive.
The inner estimate uses \(M_n+P_n\le2\). For the outer estimate
the factor \(n!\) from the exact gamma integral cancels the
feature denominator. The positive tail coefficient therefore has
a geometric bound with ratio \(2\rho/(1+\rho^2)\), increased to
\(r\) on the slab. The checker minimizes (FS3) over the applicable
values of \(B\). The tail bound is relative to the full corrected
row, which dominates the original row throughout.


## A single adverse direction at larger correlations

Take the initial first gain \(12/25\), scaled radius \(10\),
96 polynomial row terms and 225 kernel features, including degree
zero. Compress the centered Gram away from one physical trial
using the rank-one case of the formula in the earlier two-mode test.
The directed checker verifies that the retained section has Rayleigh
quotient greater than two and verifies positive pivots for the
complementary spectral bound. The omitted trace from (FS3) is
strictly below the values in the last column.

| Correlations | Finite complementary norm bound | Omitted trace bound |
| --- | ---: | ---: |
| \([749/1000,751/1000]\) | \(1.65\) | \(0.000120\) |
| \([799/1000,801/1000]\) | \(1.75\) | \(0.006923\) |
| \(41/50\) | \(1.973\) | \(0.025179\) |

In each case the infinite complementary block is subcritical.
The two-mode obstruction at three quarters applies to the earlier
row truncated at radius 17. The stronger exterior floor avoids
that extra adverse direction. Controlling the remaining trial
amplitude at these rates is a separate global problem.
[Earlier two-mode comparison](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#two-mode-projection-at-three-quarters)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_flat_row_spectral.py --verify
~~~

[Checker](check_three_cell_flat_row_spectral.py)
· [Directed receipt](three_cell_flat_row_spectral_verification.json)
