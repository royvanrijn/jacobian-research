# A core winner chart from the weighted first angular loss

Let \(f=1_A\) be an actual ordinary balanced planar three-cell maximizer at \(r\in[.90,.91]\) that ties the simplex. Fix either cyclic chirality and let \(P\) denote its cyclic projection. If
\[
                            B=S_r(f-Pf)\le10^{-7},
\]
then a rotation of the reference of this same chirality gives the following local description. The actual adjusted score map
\[
      \mathcal F(x)=(U_1-U_3-\beta_1+\beta_3,
                     U_2-U_3-\beta_2+\beta_3),\qquad U_i=T_r f_i,
\]
is injective on the physical disk \(B_{.12}\), has a nonzero Jacobian there, and its image contains the score disk \(B_{.012}\). The inverse image of that disk contains exactly one genuine triple junction and its three initial active analytic arcs. This conclusion requires no a priori global mismatch estimate or interface chart.

## Exact circular loss against a single labeled rotation

Use complex label encoding \(u=\sum_{i=1}^3\omega^{i-1}f_i\) for the chosen chirality, where \(\omega=e^{2\pi i/3}\). Let \(a_1(t)\) be its first circular coefficient, \(t=|x|^2/2\), and \(c_1=3\sqrt3/(2\pi)\). The coefficient \(a_1(t)\) is unchanged by projecting \(f\) with \(P\). The equal widths of the cyclic projection let us use the optimized two-mode extraction of (PA4) directly on \(Pf\). Write
\[
 d\mu_r^*(t)=\frac{\sqrt t\,e^{-t/\sigma_r}}{\Gamma(3/2)\sigma_r^{3/2}}dt,\quad
 \sigma_r=\frac{1-r^2}{1+3r/16},\qquad
 k_r=\frac{\pi r(1-r^2)}{6(1+3r/16)^3}.
\]
The bound and the orthogonal contact identity give
\[
       B=S_r(T)-S_r(Pf)
           \ \ge\ k_r\left(c_1^2-\left|\int a_1\,d\mu_r^*\right|^2\right).
\]
Choose the pose \(\alpha\) that aligns the integrated coefficient with the positive real axis. On each circle let \(m(t)\) be the fraction of labels of \(f\) differing from that rotated simplex. The angular score loss is
\(c_1-\Re(e^{-i\varphi}a_1(t))\), where \(\varphi\) is the corresponding coefficient phase. At angle distance \(u\in[0,\pi/3]\) from the nearest reference ray, the smallest score loss of assigning a different label is \(\sqrt3\sin u\). The fraction of angles at distance at most \(u\) is \(3u/\pi\). Filling the lowest loss region at fixed \(m\) therefore gives the exact circular bound
\[
  c_1-\Re(e^{-i\varphi}a_1(t))
     \ \ge\ \frac{3\sqrt3}{\pi}\big(1-\cos(\pi m(t)/3)\big)
     \ \ge\ c_1 m(t)^2.
\]
The final inequality uses the decrease of \((1-\cos x)/x^2\) up to \(\pi/3\), and the quadratic coefficient \(c_1\) is attained at \(m=1\) in the circular bound. There were no width assumptions on \(f\) in the mismatch argument. Since \(\left|\int a_1\,d\mu_r^*\right|\ge\sqrt{c_1^2-B/k_r}\), the directed estimates on this band give
\[
                            \int m(t)^2\,d\mu_r^*(t)\le16 B.       \tag{ACQ1}
\]
If \(B=0\), this already gives the simplex, so assume \(B>0\) below. [Optimized angular extraction](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md#pa4-optimized-two-mode-extraction-with-the-same-chirality-merges)

## Compact score and price control from the same weighted mismatch

Write \(d=1-r^2\). At physical observation radius at most \(R\), the Gaussian-relative Mehler kernel and its spatial gradient are bounded by
\[
 d^{-1}e^{-r^2s^2/(2d)+rRs/d},
 \qquad
 d^{-1}e^{-r^2s^2/(2d)+rRs/d}\frac{rs+r^2R}d
\]
on the circle of physical source radius \(s\). The integral of \(|f_i-1_{T_i}|\) on that circle is at most \(m(s^2/2)\). Cauchy–Schwarz against (ACQ1) then gives
\[
  |U_i-U_i^T|\le4K_0(R)\sqrt B,\qquad
        |\nabla U_i-\nabla U_i^T|\le4K_1(R)\sqrt B
\]
uniformly on the observation disk. To see the scalar formulas in the checker, the squared kernel divided by \(d\mu_r^*/d\nu\), integrated against \(d\nu=s e^{-s^2/2}ds\), leaves the constant factor \(\sqrt2\Gamma(3/2)\sigma_r^{3/2}/d^2\) and exponential \(e^{-\beta_0s^2+\ell s}\), where
\[
     \beta_0=\frac{1-3r/16}{2d},\qquad \ell=2rR/d .
\]
For \(K_0^2\) integrate this exponential. For \(K_1^2\) insert the square of \((rs+r^2R)/d\). Use uniform endpoints for the prefactors, \(\beta_0\) and \(\ell\). The replay gives \(K_0(.25)<2.59\), \(K_0(.12)<1.72\) and \(K_1(.12)<6.42\).

For each reference pair ray, take strips on its two sides with physical radius in \([1/8,1/4]\) and relative angle width \(\eta=120\sqrt B\). The labels of \(T\) on their respective sides are the two incident labels. Each strip has a positive measure set where the reference label survives in \(A\). Otherwise \(m(s^2/2)\ge\eta/(2\pi)\) at almost every radius in this interval, contradicting (ACQ1), since
\[
             \mu_r^*\{1/8\le s\le1/4\}>.04484,\qquad
             (120/(2\pi))^2\,.04484>16 .
\]
The reference pair contrast vanishes on the reference support line and has Lipschitz constant \(r\sqrt{2/\pi}/\sqrt d<1.76\). At a persistent point its magnitude is bounded by \(1.76\,\eta/4\). Apply the actual winner inequalities at persistent points on opposite sides and use the score approximation at \(R=.25\). This gives
\[
                   |\beta_i-\beta_j|<74\sqrt B.
\]
The pressure and score bounds use compact strips, rather than a global label-distance estimate.

## Directed adaptive chart

Let \(J_0=D\mathcal F_T(0)\) for the reference score contrast map. Direct Gaussian first moments of the three cones give
\(\sigma_{\min}(J_0)=3r/(4\sqrt{\pi d})>.87\). The Hessian operator norm of the vector contrast map is at most \(\sqrt2\,r^2/d<6.82\). For each scalar contrast and unit directions \(u,v\), the Gaussian derivative formula has input bounded in absolute value by one and centered quadratic probe \((u\cdot Z)(v\cdot Z)-u\cdot v\). The symmetric matrix of the probe has eigenvalues \(a\) and \(-b\), where \(a,b\ge0\) and \(a+b=1\). After diagonalizing, its absolute mean is at most \((a+b)\mathbb E|Z_1^2-1|=4\phi(1)<1\). Combining the two scalar output bounds costs the displayed factor \(\sqrt2\). In \(B_{.12}\) the actual derivative differs from the reference derivative by at most
\(\varepsilon_1=\sqrt2\,8K_1(.12)\sqrt B\).
At the origin the adjusted actual contrast norm is at most \(\sqrt2(74+8K_0(.12))\sqrt B\). The checker verifies
\[
 \sqrt2\,\frac{r^2}{d}(.12)+\varepsilon_1<\sigma_{\min}(J_0)
\]
throughout the band, giving injectivity by integrating derivatives on line segments. On the boundary \(|x|=.12\), the same constants give
\[
 |\mathcal F(0)|+\varepsilon_1(.12)
        +\frac{\sqrt2\,r^2}{2d}(.12)^2+.012
                     < \sigma_{\min}(J_0)(.12).
\]
For any target in the score disk, straight homotopy to \(J_0 x\) preserves the boundary degree by this strict margin. This proves inclusion of the disk in the image. Analyticity and the derivative bound give an analytic inverse on the image. The three adjusted scores, after subtracting their third coordinate, are exactly the two score coordinates and zero. Thus their winner partition on the target disk is precisely the three-sector linear winner partition. Pulling it back gives the asserted local chart. The same zero-target degree test on the circle \(|x|=.065\) is
strict, so the common apex has \(|p|<.065\). By injectivity and
regularity on \(B_{.12}\), the boundary winding is one and no
other triple ties occur there. The three embedded tagged arms
therefore reach the boundary and each has length greater than
\(.055\), by the
[finite tagged-arm criterion](THREE_CELL_FINITE_TAGGED_ARM_ENTRY.md#a-circle-degree-test-supplies-all-three-finite-tagged-arcs).
To apply the right-contact exclusion we still need arms long
enough or an independent bound paying the loss in the finite-arm
surface comparison.


## Uniform circular traces on the outer core annulus

The same estimates force actual consecutive circular arcs, even though
the inverse score chart does not make that automatic. For every physical
radius \(s\in[.07,.12]\), use the three angular tubes of half-width
\(\pi/6\) about the labeled reference interface rays. The norm of the
reference pair-score gradient at zero is
\[
  |\nabla(U_i^T-U_j^T)(0)|=\frac{3r}{2\sqrt{2\pi d}}>1.23.
\]
At either tube endpoint the wanted sign for the incident pair has linear
margin at least \(1.23s/2\). Throughout that tube the spectator is below
both incident labels with at least the same linear margin. On the
remaining angular sectors the reference label has that margin against
both other labels. These geometric bounds follow from the three gradient
difference directions of angles \(120^\circ\) and their projections onto
the radial unit vectors. Accounting for the reference scalar Hessian
bound \(r^2/d<4.82\) leaves margin at least
\[
  \min_{s=.07,.12}(.615s-2.41s^2)>.031
\]
by concavity. The actual adjusted pair score differs from the reference
by at most \((74+8K_0(.12))\sqrt {10^{-7}}<.02776\).
In a pair's own tube, its angular derivative, with the sign chosen
towards the positive side and divided by \(s\), is at least
\[
  1.23\cos(\pi/6)-4.82(.12)-8K_1(.12)\sqrt {10^{-7}}>.46.
\]
Thus each tube contains exactly one interface crossing. There is no
crossing on the complementary arcs, and the same three consecutive
labels occur at every radius in this annulus.

Write \(b_j(s)\in(-\pi/6,\pi/6)\) for the signed deviations of the three
crossings from their corresponding reference angles. In the rotation
quotient every orbit at an edge offset between \(\min_j b_j(s)\) and
\(\max_j b_j(s)\) has exactly two equal labels: its three sites are
each in the original cyclic arrangement or its one-step shift, with
both shifts represented. Outside those offsets all orbits have the
favorable cyclic type. In particular with \(M(s)\) the squared label
norm on the circle removed by \(P\), and \(p(s)\) the vector of circular
width fractions, we have
\[
  M(s)=\frac49\frac{\max b_j(s)-\min b_j(s)}{2\pi/3}
      =\frac23\|p(s)-(1/3,1/3,1/3)\|_1 .
\]
The last equality uses \(2\pi(p_i-1/3)=b_i-b_{i-1}\) and that the sum of
these absolute differences equals \(2(\max b-\min b)\).

For the incoming regret in (CPQ11), a misassigned point at angular
distance \(z\) from its reference edge pays
\(1-\cos z+\sqrt3\sin z\ge \sqrt3 z\) for \(0\le z\le\pi/3\). The difference from \(\sqrt3 z\)
has derivative \(\sin z-\sqrt3(1-\cos z)\ge0\) there.
Consequently its exact circular contribution and a quadratic bound are
\[
\begin{aligned}
 C(s)
   &=\sum_j \frac{|b_j|-\sin|b_j|+\sqrt3(1-\cos b_j)}{2\pi}\\
   &\ge\frac{3\sqrt3}{4\pi}\bar b(s)^2
            +\frac{\sqrt3\pi}{3}\|p(s)-(1/3,1/3,1/3)\|_2^2.
\end{aligned}
\]
Here \(\sum b_j^2=3\bar b^2+\frac13\sum (b_i-b_{i-1})^2\).
This links the actual angular regret to both the pose and label width
on the same annulus. These trace descriptions are proved on \(.07\le s\le.12\).


    .venv/bin/python -B research/plurality-stability/check_three_cell_angular_first_loss_core.py
