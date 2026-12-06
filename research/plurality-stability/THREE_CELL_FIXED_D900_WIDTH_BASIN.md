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
\(|\beta|\le10^{-98}\), with no lower bound on \(E_\ell\). See the [one-sided Mehler comparison](#a-larger-relative-inner-comparison).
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
This is within (FB3) for \(|\beta|\le10^{-360}\).
For the varying probes use the existing (AP7) cover, whose
penalty is below two and whose gap is greater than \(1/20000\).
This proves the second absolute radius by the same argument.


[Directed fixed-probe and scalar replay](check_three_cell_fixed_d900_width_basin.py)
· [Signed pair operator (AP4) and its directed method](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Exact aligned gain and local comparison](THREE_CELL_EXACT_ALIGNED_HESSIAN.md).

## A larger relative inner comparison

Put \(\omega(t)=\min(1,\sqrt t)\), \(E=\|z\|_\omega^2\), and \(\delta=1/4000\). For \(B=\{t>T\}\cup\{|z(t)|_\infty>\delta\}\), let \(N_B\) denote the norm of the angular-maximum Mehler kernel with either input restricted to \(B\), in the \(\omega\)-weighted radial space.

The squared conjugated kernel against \(dt\,ds\) is exactly
\[
  d^{-2}\frac{\exp[-a(t+s)+b\sqrt{ts}]}{\omega(t)\omega(s)},\quad
  d=1-r^2,\quad a=(1+r^2)/d,\quad b=4r/d.
\]
Writing \(v=\sqrt s\), the exponent becomes
\[
 -a(v-\zeta\sqrt t)^2-t/a,\qquad \zeta=b/(2a)=2r/(1+r^2)<1.
\]
Since \(ds/\omega(s)=2\max(1,v)dv\), extend the Gaussian integrals to the whole line to bound the normal integral by
\[
 2[(1+\sqrt t)\sqrt{\pi/a}+1/a]\le 1.7(1+\sqrt t).
\]
Here \(a>7\), \(\sqrt{\pi/7}<.7\), and \(1/7<.15\). As \(d^{-1}<11\) and \(a<20\) on \([.88,.95]\), the one-sided Hilbert–Schmidt estimate is
\[
 N_B^2\le210\int_B(1+\sqrt t)e^{-t/20}\frac{dt}{\omega(t)} .
\]
On \([.88,.920]\) use instead \(d^{-1}<7\) and \(a<13\), giving
\[
 N_B^2\le84\int_B(1+\sqrt t)e^{-t/13}\frac{dt}{\omega(t)} .
\]

Use \((C,L,T,E)=(210,20,650,10^{-292})\) on the first band and \((84,13,420,10^{-191})\) on the second, with \(E\) an upper bound. The part of the last integral below \(\alpha=10^{-30}\) is at most \(2\sqrt\alpha+\alpha<3\cdot10^{-15}\). On \([\alpha,1]\), compare its integrand to \(\omega(t)e^{-t}|z|^2\). The ratio on the bad set is at most \(6/(\alpha\delta^2)\). On \([1,T]\) the ratio is at most \((1+\sqrt T)\exp((1-1/L)T)/\delta^2\). For the first tuple \((1-1/L)T=617.5\) and the exponential is below \(10^{269}\). For the second it is \(5040/13<388\), yielding a bound \(10^{169}\). Use \(2.3<\log10<2.31\), which follow by elementary exponential series with geometric tails.

For the remaining tail, concavity gives the bound
\[
  \left[L(1+\sqrt T)+\frac{L^2}{2\sqrt T}\right]e^{-T/L}.
\]
It is below \(548\cdot10^{-14}\) for the first tuple. It is below \(291\cdot2\cdot10^{-14}\) for the second because \(420/13>32.3>14(2.31)-1/2\) and \(e^{1/2}<2\). Adding the three interior parts and multiplying by \(C\) gives \(N_B<4\cdot10^{-5}\) in both cases.

The balance repair uses the direct estimate
\[
 \left(\frac{|\int z1_Bd\nu|}{\|z1_B\|_\omega}\right)^2
 \le \int_B \omega^{-1}e^{-t}dt
 \le 2\cdot10^{-17}+\frac{E}{10^{-34}\delta^2}+e^{-T}<10^{-16}.
\]
The three pieces are \([0,10^{-34}]\), \([10^{-34},T]\) and its tail. Thus the repair \(\chi\int z1_Bd\nu\) used in FB3 has \(\omega\)-norm at most \(3\cdot10^{-8}\|z1_B\|_\omega\).

Write \(G=\|z1_{B^c}\|_\omega\), \(B_0=\|z1_B\|_\omega\). Substituting these independent bounds into the last three displayed estimates in the FB3 proof, the total charge above the two negative terms \(0.0005G^2+0.0004B_0^2\) is bounded by
\[
 (8\cdot10^{-5}+922(3\cdot10^{-8}))GB_0
 +[4\cdot10^{-5}+461.001(3\cdot10^{-8})^2]B_0^2.
\]
The positive gap is at least \(1/5000\) on each squared norm after \(2GB_0\le G^2+B_0^2\). The signed Hermite comparison remains applicable since the new \(T\) is smaller than the original 1500 and all its other guards are unchanged. This establishes effective FB3 with radius \(E\le10^{-292}\) on \([.88,.95]\), and \(E\le10^{-191}\) through .920. For the fixed D900 head, \(|\beta|\le10^{-98}\) yields
\[
                        X_r(p)\le -E/5000
                    \qquad(.892\le r\le.920).
\]
For \(E\le10^{-191}\) use the improved relative comparison.
Above that energy, (FB1)–(FB2) give
\(X_r(p)\le 2\cdot10^{-196}-(.039/50)E\le-E/5000\).
Thus the width-energy reserve holds on the entire head ball.


FB1 alone contains no pointwise excursion estimate. Around any fixed \(t_0>0\), take two adjacent intervals with the same \(\nu\)-measure \(\epsilon\), and set \(z\) to \(h(1,-1,0)\), respectively \(-h(1,-1,0)\), for a fixed \(h\in(0,1/3)\), and zero elsewhere. These are balanced and realizable as actual widths by consecutive circular arcs. The height never shrinks, while \(E\) is of order \(\epsilon\) and the D900 head is \(O(\epsilon^2)\) by smoothness of that polynomial. A practical jump of the basin now needs either realizability and winner information giving spatial scale to an excursion, an angular estimate stronger than the peak-kernel bound on that set, or a method that retains the signed compensations in its pairing.

[Exact one-sided constants and inner–exterior overlap](THREE_CELL_D900_RESIDUAL_FRONTIER_0920.md).
