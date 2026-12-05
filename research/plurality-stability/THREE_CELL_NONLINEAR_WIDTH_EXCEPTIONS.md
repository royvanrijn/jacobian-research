# Width-floor exceptions in the nonlinear exterior comparison

Let \(9/10\le r<1\), put \(d=1-r^2\), and write
\(x=|X|/\sqrt{2d}\) for the radial noise coordinate. Denote the
three circular width deviations from one-third by \(z(x)\).
This note extends the
[nonlinear exterior comparison](THREE_CELL_NONLINEAR_EXTERIOR_WIDTH_COMPARISON.md)
in two ways: the innermost noise-scale disk may have arbitrary
labels, or the width floor may fail on an explicitly charged
set of radii anywhere. Both comparisons allow arbitrary
angular fragmentation.

For \(I_j=[j/2,(j+1)/2)\), define
\[
 E_k=\sum_{j\ge k} e^{-(1-r)(j+2)^2/2}
 \int_{I_j\times I_{j+1}} \min(j^2D_{xy}^2,jD_{xy})\,dx\,dy,
 \qquad D_{xy}=|z(x)-z(y)|.
\]
For every profile in the simplex of widths, the exact negative
Taylor debit divided by \(d\) is at least \(E_k/70\).
This is the exact saturated lower bound in (NW1), whose
negative-term proof uses no width floor.

## Arbitrary center

Suppose only that the widths are at least \(1/4\) for
almost every \(x>1\), with no floor at \(x\le1\). Then
\[
 \boxed{
 S_r(A)-S_r(T)\le
 d\left[16\int_0^8 x e^{-(x-1)_+^2}|z(x)|^2\,dx
                  - \frac{E_{15}}{100}\right].}            \tag{WX1}
\]
Thus a core integral at most \(E_{15}/2000\) suffices for
simplex optimality, with equality only at regular simplexes.
No bound on the size or slope of exterior width deviations
is used beyond the stated floor.

To bound the positive Taylor term, use factor one when
\(x,y>1\) and factor \(e^{2rxy}\) otherwise. With the radial
factor \(xy e^{-x^2-y^2}\) in the excess divided by \(d\), the
first contribution is at most \(2\int x e^{-x^2}|z|^2\,dx\).
Charge the exceptional pairs by twice the integral over
\(x\le1\) and use
\(e^{-x^2-y^2+2rxy}\le e^{-(x-y)^2}\).
Bounding \(|z(x)+z(y)|^2\) by twice the sum of the squares
gives the two charges
\[
 \begin{split}
 &4\int_0^1 x|z(x)|^2\int_0^\infty y e^{-(x-y)^2}\,dy\,dx
                          \le 10\int_0^1 x|z(x)|^2\,dx,\\
 &4\int_0^\infty y|z(y)|^2\int_0^1 x e^{-(x-y)^2}\,dx\,dy
                          \le2\int_0^\infty y e^{-(y-1)_+^2}
                                                   |z(y)|^2\,dy .
 \end{split}
\]
The inner row bounds are \(1/2+x\sqrt\pi\le5/2\) in
the first line and \(\frac12 e^{-(y-1)_+^2}\) in the second.
Consequently the positive term is at most the core integral
with coefficient 14 and the outer integral with coefficient
4, both with weight \(x e^{-(x-1)_+^2}\).

Use the neighboring-cell chain in (NW1) from \(I_{15}\).
Every vertex meets the width floor, so the end difference
between independent uniform samples in \(I_{15}\) and \(I_j\),
\(j\ge16\), has squared mean at most
\[
                \frac47 e^{(1-r)(j+1)^2/2} E_{15}.
\]
In fact the small edge increments have total square bounded
by \(1/14\) times their edge energy, and the large ones have
total at most \(1/15\) times theirs. The diameter bound \(1/2\)
then gives \(1/7\) times the edge energy pointwise, and
cell-pair averaging multiplies by four. On \(x\ge8\), bound
\(|z(x)|^2\) by twice the anchor second moment plus twice the
mean squared difference from the anchor. The anchor charge
to the outer integral is at most
\((16/7)e^{-49}\int_{I_{15}} |z|^2\), since
\(\int_8^\infty x e^{-(x-1)^2}dx\le(4/7)e^{-49}\).
On \(I_{15}\) the core weight is at least
\((15/2)e^{-49}\). Thus the anchor, after multiplying by
four, consumes at most \(128/105\) times the core integral.
Its sum with the coefficient 14 is less than 16.

For the other charge, on \(I_j\) the maximum of
\(x e^{-(x-1)^2}\) is \((j/2)e^{-(j/2-1)^2}\).
Since the cell length is \(1/2\), the chain contribution
including the outer coefficient four is at most
\[
 \frac{16}{7} E_{15}\sum_{j\ge16} (j/2)
  e^{-(j/2-1)^2+(1-r)(j+1)^2/2}
 \le \frac{32}{7}e^{-225/8} E_{15}.
\]
For the last bound,
\(-(j/2-1)^2+(j+1)^2/20\le-j^2/8\) for \(j\ge16\).
Compare the decreasing sum to its integral from 15.
This charge is less than \((1/70-1/100)E_{15}\).
Subtract the saturated debit to get (WX1).

## Exceptions at arbitrary radii

For any width profile, let \(B\) be the measurable set of
radii where some width is below \(1/4\). Set
\[
 \begin{split}
 J_0&=\int_0^4 x e^{-x^2}|z(x)|^2\,dx,\\
 P_{\rm mix}
   &=\frac{25}{12}\int_B x
                   \left(\frac12+\sqrt{\pi/2}\,x\right)e^{-x^2/2}\,dx,\\
 P_{\rm pair}
   &=\frac83 \iint_{B\times B}
                 xy e^{-(x-y)^2-2(1-r)xy}\,dx\,dy .
 \end{split}
\]
Then
\[
 \boxed{
 S_r(A)-S_r(T)\le
 d\left[\frac{22}{7}J_0 +P_{\rm mix}+P_{\rm pair}
                                  -\frac{E_7}{100}\right].} \tag{WX2}
\]
A sufficient strict comparison is
\((22/7)J_0+P_{\rm mix}+P_{\rm pair}\le E_7/110\).
The mixed pressure from distant exceptions carries Gaussian
decay in the noise radius. The exception–exception pressure
depends on both defective endpoints at the noise scale.

For two good widths use the original factor one in the
positive Taylor term. If one radius is bad and the other
good, all three label sums and \(2/3\) lie in
\([1/4,3/2]\), so the factor is at most
\(e^{2rxy/\sqrt2}\). Moreover
\(|z(x)+z(y)|^2\le (\frac54\sqrt{2/3})^2=25/24\):
the maximal width deviation in the full simplex is
\(\sqrt{2/3}\), and in the floor-\(1/4\) simplex it is
one fourth of that. Completing the square in the good
coordinate gives
\[
 \int_0^\infty y e^{-x^2-y^2+2rxy/\sqrt2}\,dy
 \le e^{-x^2/2}\left(\frac12+\sqrt{\pi/2}\,x\right).
\]
Charge both orders of the mixed pairs by \(P_{\rm mix}\).
For two bad radii use \(e^{2rxy}\) and
\(|z(x)+z(y)|^2\le8/3\), giving \(P_{\rm pair}\).
These are additions to the factor-one pressure for all
pairs, which bounds the good-good term.

The factor-one pressure is bounded as in (NW1),
except that the width diameter is now at most \(\sqrt2\).
If \(G\) and \(L\) are the small and large edge sums,
the squared end-to-end difference is at most
\(2G^2+2\sqrt2 L\). Indeed this follows by squaring
when \(L\le\sqrt2\), and by the diameter bound otherwise.
For the chain from \(I_7\) this gives at most \(3/7\)
times the sum of the edge energies, using
\(G^2\le\sum_{\rm small}\Psi_j/6\) and
\(L\le\sum_{\rm large}\Psi_j/7\).
The expectation after sampling multiplies by four.
Thus the factor-one pressure divided by \(d\) is at most
\((22/7)J_0 + (40/7)e^{-147/20}E_7\).
The last coefficient is less than \(1/70-1/100\),
for example using \(e^{147/20}>(27/10)^7(1+7/20)\).
This proves (WX2).

A purely local-occupancy estimate on the last charge is
\[
    P_{\rm pair}\le\frac{56}{3}\sum_{j\ge0} m_j^2,\qquad
    m_j=\int_{B\cap I_j} x e^{-(1-r)x^2}\,dx .               \tag{WX3}
\]
To see this, write the exponent in \(P_{\rm pair}\) as
\(-r(x-y)^2-(1-r)(x^2+y^2)\).
For \(x\in I_j,y\in I_l\), their separation is at least
\((|j-l|-1)_+/2\). The symmetric matrix of resulting
coefficients has every row sum bounded by
\(3+2\sum_{n\ge1}e^{-(9/40)n^2}
 \le3+\sqrt{40\pi}/3<7\).
Apply \(2m_jm_l\le m_j^2+m_l^2\), giving (WX3).

In either sufficient condition, if the specified edge
energy vanishes then the core integral vanishes too.
Each neighboring pair has constant common widths almost
everywhere, with one anchor cell inside the core. Thus all
widths are one-third. The ordinary equal-width equality
case is the regular simplex with a shared angular pose.
