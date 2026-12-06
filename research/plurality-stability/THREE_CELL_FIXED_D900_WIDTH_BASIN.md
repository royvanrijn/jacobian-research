# A fixed D900 comparison with arbitrary widths through .920

For \(t=|x|^2/2\), let \(d\nu(t)=e^{-t}dt\) and \(p(t)\in\Delta_3\)
be the width law of a balanced planar Gaussian partition. Put
\(p_*=(1,1,1)/3\), \(z=p-p_*\), and write \(X_r(p)\) for its
independent aligned-arc gain relative to the simplex. Circular
rearrangement bounds the gain of every actual angular realization
by \(X_r(p)\).

Let \(\beta=\int\varphi_{\rm D900}(t)z(t)\,d\nu(t)\) be the original
fixed degree-48 physical probe, with no change of probe as \(r\)
varies. Use the three consecutive rate slabs with endpoints
\(.892,.905,.913,.920\). On each slab let \(w_\ell\) be the lower
row of [AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md#directed-reduction-to-one-radial-probe)
at its left endpoint, with refinement four. Set
\(E_\ell=\int w_\ell(t)|z(t)|^2\,d\nu(t)\). For every balanced
width law on the whole band,
\[
 X_r(p)\le 2|\beta|^2-.039 E_\ell.                              \tag{FB1}
\]
In particular every nonconstant profile with
\(|\beta|^2\le E_\ell/54\) has strict loss at least \(E_\ell/1000\).
This gives a relative comparison allowing arbitrary pointwise
widths, including an exact zero first head. The comparison also
holds strictly for every nonconstant law with
\(|\beta|\le10^{-360}\), with no lower bound on \(E_\ell\).
Equal widths are handled by strict circular rearrangement.

More generally, on the varying one-probe slabs of (AP7) throughout
\([.88,.95]\), strict comparison holds for every nonconstant
width law for which the probe on its slab has magnitude at most
\(10^{-362}\). These absolute radii are conservative. The relative
region in (FB1) is much larger when \(E_\ell\) is substantial.

## The physical-probe absorption

Use the signed finite operator of (AP4) and its proof in (AP7).
At degree \(N=68\), retain angles through \(M=64\). In the
right-endpoint Laguerre coordinates, the physical probe is the
original dyadic direction multiplied degreewise by
\((.9/r_+)^j\), with zero odd part. Keep the two label components
of that one probe.

For the centered reciprocal-row Gram \(G\), signed finite
operator \(H\), and fixed probe coordinate \(v\), the replay
verifies
\[
  .96G-GHG+2(Gv)(Gv)^{\mathsf T}\succ0
\]
on every slab. The omitted positive norm is below .001.
Subtracting the full angular row proves (FB1). No fitted
head-dependent pressure or positivity of \(H\) is used.
The lower step rows (refinements one and four) also satisfy
\[
                w_\ell(t)\ge\frac1{50}\min(1,\sqrt t).
                                                                    \tag{FB2}
\]
For non-origin steps the lower values are the same in the scaled
variable for every rate. At the origin the coefficient of
\(\sqrt t\) increases with rate. The checker verifies these constants
and the three common-probe matrices.

## Local comparison with arbitrary width excursions

Put \(\omega(t)=\min(1,\sqrt t)\) and
\(\|z\|_\omega^2=\int\omega(t)|z(t)|^2\,d\nu(t)\).
The following effective form of the local comparison holds
throughout \([.88,.95]\):
\[
 0<\|z\|_\omega^2\le10^{-715}
       \quad\Longrightarrow\quad
 X_r(p)\le-\|z\|_\omega^2/5000.                                  \tag{FB3}
\]
The proof treats large width excursions on small sets explicitly.

Let \(G_z\) denote the three indicator differences of the centered
arcs from the centered reference arcs. This definition permits
overlap between labels. In the exact expansion
\[
  X_r(p)=\langle G_z,T_rG_z\rangle-\int L_r(t,z(t))\,d\nu(t)
\]
the first term is the usual Gaussian inner product summed over
labels. The pointwise score loss \(L_r\) is obtained by subtracting
the common boundary value, since \(\sum_i z_i(t)=0\). This formula
applies also to an unbalanced width law taking values in the
label simplex.

### A uniform lower score loss

Use \(B=r\sqrt{2t}/\sqrt{1-r^2}\). The angular density of
\(B e_1+Z\), relative to normalized angular measure, is
\[
 C_B(\theta)=\int_0^\infty y
     e^{-(y^2+B^2)/2+By\cos\theta}\,dy .
\]
The simplex cone score at relative angle \(\theta\) is the
average of this density on the length-\(2\pi/3\) arc centered
at \(\theta\). Its derivative is
\((C_B(\theta+\pi/3)-C_B(\theta-\pi/3))/(2\pi)\).
It is nonpositive on \([0,\pi]\).

For \(|\theta-\pi/3|\le h_B=1/[4(1+B)]\), the cosine of the
near angle is greater than \(1/2\) and that of the far angle
is negative. For \(B\le1\), restrict the density integral to
\([1/2,1]\). The difference of the two exponential terms
is at least \(By/(2e)\); the remaining Gaussian factor is
at least \(e^{-1}\). For \(B\ge1\), restrict instead to
\([B,B+1/2]\). Completion of the square gives an exponent at
least \(-5/32\) for the near term, and the difference takes at
least a fraction \(1-e^{-1/2}\) of it. These two bounds show
that the slope magnitude is at least \(B/400\) in the window.

The contribution of a single changed width of magnitude \(v\)
is twice the integral, over \(s\in[0,v]\), of the cone score
difference from the boundary value at angular distance \(\pi s\).
Up to \(s=h_B/\pi\) the difference is at least \(B\pi s/400\).
Beyond that it is at least \(B h_B/400\).
For \(v\le h_B/\pi\), the contribution is at least
\(\pi B v^2/400\). For \(v\ge h_B/\pi\), it is at least
\(B h_B v/400\). Use \(v\le2/3\),
\(B h_B\ge\min(B,1)/8\), and \(B\ge\sqrt t\) to obtain
\[
                     L_r(t,z)\ge \omega(t)|z|^2/2500 .          \tag{FB4}
\]

### Cut off the exceptional widths and repair balance

Use \(T=1500\), \(\delta=1/4000\), and set
\(B_{\rm bad}=\{t>T\}\cup\{|z(t)|_\infty>\delta\}\).
Write \(z=g+b\), with \(b=z1_{B_{\rm bad}}\).
The angular-maximum Mehler kernel \(\mathcal K\) acts for this
estimate with norm weighted by \(\omega\). Its squared conjugated
kernel against \(dt\,ds\) is at most
\[
 121\frac{e^{-(t+s)/39}}{\omega(t)\omega(s)} .
\]
Indeed \(1/(1-r^2)<11\) and \(2\sqrt{ts}\le t+s\).
Write
\[
 e_0^2=\int_{B_{\rm bad}}\frac{e^{-t/39}}{\omega(t)}dt .
\]
The full scalar norm is at most \(451\) and the norm with either
input restricted to \(B_{\rm bad}\) is at most \(71e_0\).
These follow by integrating the squared kernel and using
\(\int_0^\infty e^{-t/39}/\omega(t)\,dt\le41\).

Under the energy hypothesis in (FB3), \(e_0<10^{-7}\).
To see this split the bad integral at \(a=10^{-30}\) and \(T\).
Below \(a\) it costs at most \(2\sqrt a\), and above \(T\) it
costs \(39e^{-T/39}\). On the intervening part
\(\omega^2\ge a\), and the width test on the bad set pays
\(\delta^2\) in \( |z|^2\). The remaining cost is at most
\(e^T\|z\|_\omega^2/(a\delta^2)\).

Let \(m=\int b\,d\nu\) and
\(\chi=1_{[1,2]}/\nu([1,2])\). Then
\(|m|\le e_0\|b\|_\omega\),
\(\|\chi\|_\omega<3\), and \(\|\chi\|_\infty<5\).
The balanced displacement \(u=g+\chi m\) has each coordinate
bounded by \(1/2000\) in magnitude and is supported in \([0,T]\).
The existing [signed Hermite comparison](THREE_CELL_HIGH_ALIGNED_HERMITE.md#signed-hermite-comparison-near-equal-widths)
therefore gives \(X_r(p_*+u)\le-\|u\|_\omega^2/1000\).
Here its modified row is at least \(\omega\) on \([0,T]\).
Indeed its explicit row expression is at least
\[
 \frac{\sqrt\pi\,r c}{2\sqrt{1-r^2}}\,
  e^{-\kappa(1-c^2)T}\sqrt t,\qquad
  c=.999995,\quad \kappa=r^2/(1-r^2),
\]
and the prefactor is greater than one on the band.

For the positive quadratic pairings, the angular \(L^1\) mass of
the difference of two centered arcs is the absolute difference
of their widths. Thus replacing \(z\) first by \(g\) and then
\(g\) by \(u\) costs at most
\[
 71e_0(2\|g\|_\omega\|b\|_\omega+\|b\|_\omega^2)
 +451(2\|g\|_\omega\|\chi m\|_\omega+\|\chi m\|_\omega^2).
\]
Dropping \(b\) removes the score loss on the bad set, which (FB4)
bounds below by \(\|b\|_\omega^2/2500\). The additional score
change of the correction, supported in \([1,2]\), is bounded above
in absolute value by
\(20(\|g\|_\omega\|\chi m\|_\omega+\|\chi m\|_\omega^2/2)\).
For this, the scalar score loss has zero derivative at zero
displacement and second derivative bounded by the angular-maximum
radial row. On \([1,2]\) that row is at most
\(1+2r\sqrt{\pi t/(1-r^2)}<20\), by completing the Gaussian square.

Finally use \(\|u\|_\omega^2\ge\|g\|_\omega^2/2-\|\chi m\|_\omega^2\).
The preceding charges total at most \(2908e_0\|g\|_\omega\|b\|_\omega\)
plus \((71e_0+9(451+10+1/1000)e_0^2)\|b\|_\omega^2\).
The product term costs at most \(1454e_0\) times each squared norm.
With \(e_0<10^{-7}\) the two negative coefficients both retain at
least \(1/5000\). This proves (FB3).

If \(X_r(p)\ge0\), (FB1) and (FB2) imply
\(\|z\|_\omega^2\le 2|\beta|^2/(.039/50)\).
This is within (FB3) at the stated fixed-probe radius.
For the varying probes use the existing (AP7) cover, whose
penalty is below two and whose gap is greater than \(1/20000\).
This proves the second absolute radius by the same argument.
The whole remainder at a nonnegative gain must now have
both \(|\beta|>10^{-360}\) and
\(|\beta|^2>E_\ell/54\) on the first checkpoint band.

[Directed fixed-probe and scalar replay](check_three_cell_fixed_d900_width_basin.py)
· [Signed pair operator (AP4) and its directed method](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Exact aligned gain and local comparison](THREE_CELL_EXACT_ALIGNED_HESSIAN.md).
