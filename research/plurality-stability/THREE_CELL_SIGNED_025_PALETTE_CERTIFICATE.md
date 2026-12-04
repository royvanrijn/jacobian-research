# Directed signed palette at amplitude one quarter

Let \(r\in[0.89995,0.90005]\). Consider an ordinary balanced planar
partition whose three circular masses are
\[
  \left(\frac13+\frac z4,\frac13-\frac z4,\frac13\right),
       \qquad z(R)\in\{-1,0,1\}
\]
on almost every radius \(R\).
The three radial supports and the angular slices are arbitrary.
Then the simplex has greater stability unless the partition is
a regular simplex up to its usual symmetries.

Use the notation of (SL1) with \(I=z^2\), the radial probability
\(\nu\), the positive row \(D_r\), and the kernels \(K_H,K_G\).
Balance is exactly \(\int z\,d\nu=0\). Dropping just the
nonnegative \(K_G\) support penalty gives
\[
    S_r(A)-S_r(T)
       \le \langle z,K_Hz\rangle_\nu-\int D_r I\,d\nu.
\]
This holds for the independently aligned arc envelope and therefore
for every actual partition with these widths.

## Common pointwise lower row and fixed scalar proxy

In (SL1), \(D(\kappa)\) is a positive Bessel series.
For \(m>0\), its cosine moment is
\[
 \frac{3}{2\pi^2m^2}\sin^2(m\pi/4)
\]
when \(3\) does not divide \(m\), and zero otherwise.
This is half the coefficient of \(I_m(\kappa)\) in the Bessel
series, by the normalized Fourier convention.
The zeroth moment is zero. Expand powers of cosine by the
binomial formula to obtain the nonnegative Taylor coefficients.
The sine squares above are exactly \(0,1/2,1,1/2\) by residue
class modulo four.

Use the first 160 Taylor terms to lower-bound \(D_r(R)/R\)
on consecutive radial cells of width \(1/200\) in \(0\le R\le4\).
The rate parameter occurs in the combination
\(sR\), \(s=r/\sqrt{1-r^2}\), after integrating the second radial
variable. Just as in the mixed-width modal certificate, use
the endpoint minimum of \((sR)^{m-1}e^{-(sR)^2/2}\)
and the lower value of the remaining factor \(s\).
All terms have nonnegative coefficients.

For \(R\ge4\), use a constant lower bound by the usual axial
projection estimate with angular bound \(1/4-\mathbb E_\kappa[t]\),
where \(t=|\theta|/\pi\) under the normalized angular kernel.
To see this angular bound, the overlap density for two equal
arcs of width \(1/3\) is at least \(1/3-t/2\).
Every other pair of centered arc indicators in the expansion
of \(D\) has overlap at most its width minimum, attained at
zero separation. Hence the density of \(D\) is at least
\(1/4-t\). Also \(D_\kappa\ge0\) by its positive Bessel series.
This allows the same monotone mean and Gaussian axial projection
enclosure as used in the original mixed-width checker.
Together these constructions define one common lower row
\(D_*\le D_r\), strictly positive off the origin.

For the fixed scalar function
\[
 \psi(R)=-\frac{3437}{5000}
         +\frac{5711}{5000}e^{-(3057/5000)R^2},
\]
the directed comparisons give
\[
 \langle z,K_Hz\rangle_\nu
   \le \frac{97}{125}\int D_*z^2\,d\nu
       +\frac{69}{200}\langle z,\psi\rangle_\nu^2,
                    \qquad \int z\,d\nu=0,                 \tag{SQ1}
\]
and, for the actual ternary field,
\[
 \langle z,\psi\rangle_\nu^2
     \le \frac{16}{25}\int D_*I\,d\nu .                      \tag{SQ2}
\]
The two comparisons use the same \(D_*\) and fixed \(\psi\).
The proxy need not be an eigenfunction.

## Signed support and operator enclosures

For (SQ2), let \(F=\psi+3437/5000\). By polarization in a
scalar amplitude \(s\), it suffices to show
\[
 \int\big[\,2s|F-p|-(16/25)D_*\,\big]_+\,d\nu\le s^2
 \qquad (s>0)
\]
for a chosen price \(p\) at each scale.
Indeed \(z\) can be \(0\), \(1\), or \(-1\) at each point, and
its ordinary mean zero kills the added price.
For small \(s\le3/100\), choose \(p=F(0)\) and verify that
the positive part vanishes using the linear lower row near zero.
For \(s\ge7/10\), the median price gives
\(2\int |F-F(\sqrt{2\log 2})|\,d\nu<7/10\), which suffices.
For the remaining scales, choose one dyadic price per rational
interval and use the exact radial panel masses and monotone
bounds on \(F\) and \(D_*\). At both endpoints of each scale
interval the integrated upper bound is below the tangent
line to \(s^2\) at the midpoint. The integrated upper bound
is convex for a fixed price, which proves all interior values.
The 67 intervals pass on the stated correlation slab.

For (SQ1), the unnormalized angular density of \(H\), folded
to \(0\le t\le1/2\), has positive and negative exponential
branch weights respectively
\[
 \begin{array}{c|cc}
     t & w_+(t)&w_-(t)\\ \hline
  [0,1/6] & 1/4-t/2 & 1/12\\
  [1/6,1/3] & 5/24-t/4 & 1/24+t/4\\
  [1/3,1/2] & 5/24-t/4 & 5/24-t/4 .
 \end{array}
\]
Indeed \(h\) is one half of the two opposite intervals with
angular centers \(\pm\pi/3\) and lengths \(\pi/2\).
Its autocorrelation after multiplying by the two label
contributions has density
\((2L(t)+L(t-2/3)+L(t+2/3))/4\), with
\(L(t)=(1/2-\operatorname{dist}(t,2\mathbb Z))_+\).
Folding that expression gives the table. Both the even and the
odd folded weights are nonnegative.
As in (MP1), take convex chords of the powers of
\(\cos\pi t\) on a nonuniform partition of this half interval,
including the two interior breaks. Integrate their exact
linear barycentric weights against each branch.
The resulting finite positive exponential mixture has mass
\(1/8\) and dominates \(K_H\) in Loewner order.
The kernel Hilbert–Schmidt tail uses prefactor
\(1/(8(1-u^2))\) for the upper correlation endpoint \(u\).
The compact interpolation constant uses the same derivative
bounds as (MP1), scaled by this mixture mass.
The density checks, transformed nodal Gram matrices, centered
balance gauge, and finite directed rank test are otherwise
the same as in (MP1).
The reported upper residual is below .775506, with the
declared comparison at \(97/125\).

Using \(I=z^2\) and \(D_*\le D_r\), (SQ1)–(SQ2) now give
\[
       S_r(T)-S_r(A)
          \ge \left(1-\frac{97}{125}
                      -\frac{69}{200}\frac{16}{25}\right)
                 \int D_* I\,d\nu
          =\frac{2}{625}\int D_* I\,d\nu.
\]
If \(I=0\) almost everywhere, use the existing equal-width
angular comparison and its simplex equality case.

## A neighborhood in circular width variation

Let \(\delta\) be the integrated width total variation from
a ternary template with the same fixed neutral label. The
template's signed width has mean of magnitude at most \(\delta\).
Flip the prevailing sign on a set of radii of measure equal to
that mean magnitude divided by \(2b\), with \(b=1/4\).
This exactly balances the template while fixing its support \(B\).
The repair costs at most another \(\delta\) in width variation.
Recolor on each circle to the repaired profile using total
Gaussian changed mass at most \(2\delta\). The stability cost
is at most \(4\delta\) by coupling the two observations.
Strict comparison follows for \(4\delta<(2/625)\int_B D_*d\nu\).

## A relative width neighborhood

The same certificate controls perturbations concentrated at
small radii, where its lower row can vanish linearly.
For a balanced width profile \(p\), write \(F_i\) for the
concentric centered arc indicators with widths \(p_i(R)\).
The arc envelope is \(\mathcal S_r(p)=\sum_i\langle F_i,T_rF_i\rangle\).
Let \(\Pi\) be radial projection and
\(\|p\|_*^2=\int D_*|p|^2\,d\nu\).
For arbitrary balanced widths \(p,q\) one has
\[
 \left|\mathcal S_r(p)-\mathcal S_r(q)\right|
 \le 26\|p-q\|_*\|p+q-2p_*\|_*
                  +48\int D_*\sum_i|p_i-q_i|\,d\nu.        \tag{SQ3}
\]
To see the radial bound, \(K_H\succeq 2(1/4)^2T_r^{\rm rad}\)
by the nonnegative Bessel power coefficients in (SL1).
The certificate checks \(D_*(R)\ge R/[6(1+R)]\) for \(R<4\)
and \(D_*\ge1/6\) for \(R\ge4\). Thus
\(\int D_*^{-1}d\nu\le6(1+\sqrt{\pi/2})<14\).
With \(|\psi|\le7/10\), (SQ1) implies
\[
 \langle h,T_r^{\rm rad}h\rangle_\nu
 \le 8\left(\frac{97}{125}+\frac{69}{200}
                  \frac{49}{100}14\right)\|h\|_*^2
 <26\|h\|_*^2\qquad\left(\int h\,d\nu=0\right).
\]
The two radial differences \(p-q\) and \(p+q-2p_*\) have
ordinary mean zero in each label. Use Cauchy–Schwarz in the
positive energy form, then sum over labels.

For the angular difference write \(F_i'\) for the arcs of
\(q_i\). Since \(\Pi\) commutes with the self-adjoint
\(T_r\), the difference is
\(\sum_i\langle F_i-F_i',T_r(I-\Pi)(F_i+F_i')\rangle\).
The angular-mean-zero function in the last factor lies in
\([-2,2]\) and integrates to zero against the centered
Gaussian with covariance \((1-r^2)I\). The displaced
Gaussian has total variation at most
\(rR/\sqrt{2\pi(1-r^2)}\le R\) from that Gaussian, by the
halfspace likelihood ratio and the bound \(\phi\le1/\sqrt{2\pi}\).
Consequently its score is bounded by \(4\min(1,R)\).
The width difference equals the angular measure of the arc
difference, and \(\min(1,R)\le12D_*(R)\).
This proves the second term of (SQ3).

For the certified quarter-width template \(q\) and
\(E_B=\int_B D_*\,d\nu>0\), it follows that any balanced
widths \(p\) satisfying both
\[
 \|p-q\|_*\le\frac{\sqrt{E_B}}{25000},\qquad
 \int D_*\sum_i|p_i-q_i|\,d\nu\le\frac{E_B}{25000}
\]
have strict simplex advantage. In fact
\(\|q-p_*\|_*=\sqrt{E_B/8}\), and the right side of
(SQ3) divided by \(E_B\) is at most
\([26(1/\sqrt2+1/25000)+48]/25000<2/625\).

If \(z\) and its support are fixed and \(\int z\,d\nu=0\),
varying the magnitude \(b\) has a sharper radial cost.
Relative to \(b_0=1/4\) the radial change is
\(2(b^2-b_0^2)\langle z,T_r^{\rm rad}z\rangle\).
The spectral bound
\(2b_0^2\langle z,T_r^{\rm rad}z\rangle\le
\langle z,K_Hz\rangle\le E_B\) and (SQ3)'s angular bound
give an absolute total cost at most
\[
 |b-b_0|\left((b+b_0)/b_0^2+96\right)E_B
 \le 106 |b-b_0|E_B\qquad(0<b\le1/3).
\]
Thus every ternary palette with
\(|b-1/4|\le1/40000\) has strict comparison over the
same full correlation band.

## Replay

From the canonical checkout

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_signed_025_axis.py --low 0.89995 --high 0.90005
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_signed_025_rank.py --low 0.89995 --high 0.90005

The only imported auxiliary integration is the Gaussian and
angular mean enclosure from the existing mixed-width palette
checker. This certificate applies to the single amplitude
\(b=1/4\) on the stated rate slab.
