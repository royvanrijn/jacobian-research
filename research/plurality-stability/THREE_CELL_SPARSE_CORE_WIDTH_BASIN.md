# A finite width basin with arbitrary exterior slices at correlation \(0.95\)

Let \(p(t)\) be the radial widths of a balanced planar three-cell
partition, with \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\) and
\(b=(1/3,1/3,1/3)\). At \(r=19/20\), write
\[
 B=\{t\le4:\max_i|p_i(t)-b_i|>1/50\}.
\]
If \(\nu(B)\le10^{-9}\), the independently aligned-arc gain over
the simplex is strictly negative unless \(p=b\) almost everywhere.
There is no width restriction on \(t>4\). In particular, the
comparison applies if
\(\int |p-b|^2\,d\nu\le4\cdot10^{-13}\).
Circular rearrangement and the equal-width equality argument
give the same optimality conclusion among the actual partitions
in this basin.

[Sharp paired-arc comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Width Taylor estimate](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
· [Equal-width equality](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

## A mixed comparison with an unrestricted exterior

Use \(d=1-r^2\), \(W=d^{-1}e^{-r^2(t+s)/d}\),
\(a=2r\sqrt{ts}/d\), \(z=p-b\), and \(C=[0,4]\).
Write \(S_b^u,S_h^u\) for the diagonal angular pairings of
widths \(b\) and \(h=(0,1/2,1/2)\) with the unnormalized kernel
\(e^{a\cos\theta}\). The globally valid paired-arc estimate (AP1)
bounds the gain by
\[
 \langle z,K_{\rm AP} z\rangle_\nu-\int D_{\rm AP}|z|^2\,d\nu,
 \qquad
 K_{\rm AP}=W(4S_h^u-3S_b^u),\qquad
 D_{\rm AP}(t)=\int W(3S_b^u-2S_h^u)\,d\nu(s).
\]
Use that bound on every pair except two radii in \(G=C\setminus B\).
On \(G^2\), use the width Taylor estimate (EA3). If \(x=2\pi/50\),
Jensen gives the lower Taylor exponential with cosine
\(c_*=2(1-\cos x)/x^2\). The upper Taylor exponentials form the
mixture with weights
\[
 (m_0,m_1,m_2)=(2/3,2/9,1/9)
\]
and cosines
\((-1/2,\cos(2\pi/3-x),\cos(2\pi/3+x/2))\).
Indeed the Taylor density is \(2(1-u)\,du\) on \([0,1]\), with
mean \(1/3\). On each of the two reflected angle segments the
cosine is convex, so the upper secants of the exponentials integrate
to this mixture. Round \(c_*\) down to \(c\), and round the
negatives of the reflected cosines down to \(b_j\).
This gives the two pair coefficients
\[
 k_T(a)=\tfrac12\left(e^{ac}+\sum_j m_j e^{-a b_j}\right),
 \qquad
 d_T(a)=\tfrac12\left(e^{ac}-\sum_j m_j e^{-a b_j}\right).
\]
Define \(k_{\rm AP}(a)=4S_h^u-3S_b^u\) and
\(d_{\rm AP}(a)=3S_b^u-2S_h^u\). The mixed comparison is
\[
 \begin{split}
 X_r(p)&\le \langle z,K_G z\rangle_\nu-\int D_G|z|^2\,d\nu,\\
 K_G(t,s)&=K_{\rm AP}(t,s)
     +1_G(t)1_G(s)W\big(k_T(a)-k_{\rm AP}(a)\big),\\
 D_G(t)&=D_{\rm AP}(t)
      +1_G(t)\int_G W\big(d_T(a)-d_{\rm AP}(a)\big)\,d\nu(s).
 \end{split}                                                     \tag{SCB1}
\]
The two functions in each quadratic arise from the same
pair estimate. Neither diagonal term is charged twice.

## A directed finite comparison with the full core

First take \(G=C\). Both Taylor and AP diagonal functions
have strictly positive polar Taylor coefficients in every
degree \(n\ge1\). For \(d_T\) this follows from \(c>\max_j b_j\).
For \(d_{\rm AP}\) use the positive coefficients in the
[sharp pair checker](check_three_cell_sharp_aligned_pair.py).
Thus a lower row \(d_C\le D_C\) comes from keeping all degrees
through \(128\) on the core, using \(d_T\) for the integral
over \(C\) and \(d_{\rm AP}\) for the integral over \(C^c\).
The \(n\)-th term after integrating over the second radius
is a positive multiple of \(e^{-r^2t/d}t^{n/2}\).
Its coefficient uses the lower and upper
\(\operatorname{Gamma}(1+n/2,d)\) probabilities at \(4\).
Outside the core, use the existing lower AP row.

On each panel in \(u=\sqrt t\), lower-bound the truncated row
by its secant minus \(h^2/8\) times an upper bound on its
positive second derivative. Here \(h\) is the panel length.
For panels below \(u=1\) apply this to the row divided by \(u\).
For an individual factor \(f(u)=e^{-\kappa u^2}u^m\) with
\(\kappa=r^2/d\), one has on \(u>0\)
\[
 f''(u)\le f(u)(m/u-2\kappa u)^2.
\]
Use the two endpoint bounds for the second factor and
\(e^{-\kappa u_{\rm left}^2}u_{\rm right}^m\) for the first.
On the panel beginning at zero, expand \(f''\) and retain only
its nonnegative terms. This supplies a directed lower step row
without separately minimizing each positive polar term.

In the polar expansion of \(K_{\rm AP}\), the degree-\(n\)
coefficient at odd degrees is positive since each odd harmonic
has coefficient \(w_m>0\) in (AP4). At an even degree the constant
angular term is \(q_{n,0}=2^{-n}\binom{n}{n/2}\). The total
negative harmonic coefficient is at most \((9/16)q_{n,0}\):
the doubled binomial ratios at nonzero harmonics are at most
\(2q_{n,0}\), and \(\sum_{m\ge2,\ m\text{ even}}m^{-2}=\pi^2/24\).
Hence \(K_{\rm AP}\) has a positive feature representation.
The checker also verifies that all the first \(128\) nonconstant
polar coefficients of \(k_T-k_{\rm AP}\) are positive. Denote the
feature map for \(K_{\rm AP}\) by \(U(t)\), and that for the finite
local correction by \(1_C(t)V(t)\). Put \(F=(U,1_C V)\).

For the directed spectral comparison, use the exact finite
signed Laguerre matrix for the AP kernel, retaining Gaussian
degrees through \(184\) and angular frequencies through \(100\).
The local correction contributes a diagonal block for the
functions proportional to \(1_C(t)t^{n/2}e^{-\kappa t}\).
All Gram entries therefore reduce to half-integer moments
on step intervals, at exponents \(1,1+\kappa,1+2\kappa\)
in the variable \(t\). Center their rows in the reciprocal
measure \(d\nu/d_C\). This preserves the moments of a balanced
profile. For the finite signed metric \(P\) and centered Gram
matrix \(Q\), directed positive pivots on
\(\lambda Q-QPQ\) bound the finite operator by \(\lambda\).
The existing AP tail bound pays for every omitted positive
Laguerre contribution. The local Taylor tail is handled below.
With these charges the replay bounds the normalized operator
by \(1997/2000\). In particular, the same bound applies to \(F\),
which omits the local Taylor tail altogether.

## Uniform control of the exceptional core set

Put \(I=\int d\nu/d_C\) and
\(\bar F=I^{-1}\int F\,d\nu/d_C\).
For the uncentered mean energy restore the AP radial constant
coefficient and drop the whole negative even angular correction.
Its truncation in the balanced pairing omits the constant coordinate
inside a squared term, so it is used only on the balanced subspace.
The remaining nonnegative matrix is an upper bound on the mean
energy after adding the AP tail bound divided by \(I\).
The replay gives \(\|\bar F\|^2<3.231\).

On \(G\) lower-bound \(D_G\) by \((1-\eta)d_C\).
Indeed both raw diagonal factors vanish at \(a=0\) and have
derivatives bounded by \(2e^a\). As the factors are nonnegative,
\(|d_T-d_{\rm AP}|\le2a e^a\).
For \(t,s\le4\) use \(a\le 4r\sqrt t/d\) and
\(W e^a\le d^{-1}e^{8r/(1+r)}\).
Dividing by the certified lower bound on \(d_C/\sqrt t\)
on the core and multiplying by \(\nu(B)\) gives
\(\eta<1.204\cdot10^{-5}\).
The same multiplicative lower bound holds outside \(C\)
without any row loss. On \(B\) use the lower AP row directly.

The positive feature map for the AP kernel plus the masked
local correction is \((U,1_G V)\). In the balanced pairing
subtract \(\bar F\) before squaring its integrated value.
Outside \(B\), its covariance is at most the full centered
reference covariance divided by \(1-\eta\).
On \(B\), bound the new covariance by its trace. In this set
the feature vector is \((U,0)\), and its squared distance to
\(\bar F\) is at most \(K_{\rm AP}(t,t)+\|\bar F\|^2\), since
all coordinates of \(U\) and its mean in the polar representation
are nonnegative. It remains to charge
\[
 \int_B \frac{K_{\rm AP}(t,t)+\|\bar F\|^2}{D_{\rm AP}(t)}\,d\nu(t).
 \tag{SCB2}
\]
The angular overlap profile of \(4S_h-3S_b\) is
\(1+u\) for \(0\le u\le1/3\), and \(4-8u\) for
\(1/3\le u\le1/2\), in turns. Thus
\(K_{\rm AP}(t,t)\le \frac43 W I_0(a)\).
Use \(e^{-a}I_0(a)\le1\) for \(t\le1/100\), and
\(e^{-a}I_0(a)\le\sqrt{\pi/(8a)}\) farther out.
The latter bound follows by \(1-\cos\theta\ge
2\theta^2/\pi^2\) on \([0,\pi]\) and the Gaussian integral.
On the interval \([1/100,4]\), the maximum of
\(t^{-1/2}e^{2rt/(1+r)}\) occurs at an endpoint.
Use the AP lower step row on both pieces and
\(\int_B t^{-1/2}d\nu\le2\sqrt{\nu(B)}\), which follows by
\(u=1-e^{-t}\) and \(t\ge u\).
The replay bounds (SCB2) by \(0.000790454\).

For the remaining local Taylor tail, the angular coefficient
difference in any degree has modulus at most two. If
\(a_*=8r/d\) and \(j=129\), the omitted normalized positive
series is bounded by
\[
 q_*=\frac{e^{-a_*}a_*^j}{j!(1-a_* /(j+1))}.
\]
The normalized Poisson tail increases with \(a\), and the
last denominator bounds successive ratios. The unnormalized
kernel error on the core is at most
\(2d^{-1}e^{8r/(1+r)}q_*\).
On the actual row in (SCB1) the checker bounds
\(\int D_G^{-1}d\nu\) using an explicit global lower multiple
of \(\min(\sqrt t,1)\). Cauchy–Schwarz then gives a relative
tail charge below \(0.000256950\).

Together, the spectral bound divided by \(1-\eta\),
the sparse charge in (SCB2), and this tail charge sum to less
than \(0.99956\). With the remaining negative diagonal
in (SCB1) this proves strict negativity for every nonzero
balanced \(z\) in the stated basin. The numerical comparison is at the
single stated rate.

## Continuity in the correlation

The same occupancy bound holds on a nonquantitative open
interval containing \(19/20\). In fact (SCB1) applies to the
same mask \(G\) when the rate varies, and its quadratic form
is continuous uniformly over such masks in the norm relative
to \(\int w|z|^2\,d\nu\), where \(w(t)=\min(\sqrt t,1)\).

For the pairing kernels, apply dominated convergence in
Hilbert–Schmidt norm after division by \(\sqrt{w(t)w(s)}\).
On any sufficiently small compact rate interval, the absolute
kernels are bounded by \(C\exp[\gamma(t+s)]\) with
\(\gamma=r_{\max}/(1+r_{\max})<1/2\).
The resulting square is integrable against
\(d\nu(t)d\nu(s)/(w(t)w(s))\), and masks only decrease the
dominating norm. For the AP diagonal, use the angular-shift
formula in (AP4). It is a Gaussian convolution of a bounded
angular profile evaluated at shift
\(\sqrt{2t}\,r/\sqrt{1-r^2}\).
The convolution has bounded first derivative, giving the
continuity after division by \(w\) at small \(t\). At large \(t\)
its convolved values converge uniformly to the profile value \(1\)
at zero, since the shifts diverge uniformly in the chosen rate
interval. The local diagonal terms vanish at \(a=0\) and are
smooth functions of \(r,\sqrt t,\sqrt s\) on the compact core.
After division by \(w\), they give uniform continuity over
all selections \(G\).

At the verified rate, the strict coefficient reserve and the
global lower row bound give a negative multiple of
\(\int w|z|^2\,d\nu\), uniformly over every mask with the
stated occupancy. Continuity preserves strictness on some
open rate interval with the same occupancy bound.

[Directed checker](check_three_cell_sparse_core_width_basin.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_sparse_core_width_basin.py
