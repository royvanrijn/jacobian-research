# Arbitrary mixtures of equal widths and a dominant width

Let \(r\in[22/25,9/10]\). In a balanced planar Gaussian
partition, suppose the circular widths are either equal thirds
or a permutation of \((3/5,1/5,1/5)\) on almost every radius.
Let \(B\) be the radial set using the second option.
The simplex gains at least
\[
           \frac{37}{625}\int_B D_*\,d\nu,                   \tag{DP1}
\]
where \(D_*>0\) is the explicit lower row below and
\(d\nu(R)=R e^{-R^2/2}\,dR\).
The assignment of one large label on \(B\), the choice of \(B\)
and the actual angular geometry are arbitrary.
If \(B\) is null, the equal-width equality comparison applies.

The conclusion includes an open neighborhood of these templates.
If the template is not initially balanced, let \(\varepsilon\) be
its integrated circular width \(L^1\) difference from a balanced
partition. The simplex gain for the partition is at least
\[
                \frac{37}{625}\int_B D_*\,d\nu-2\varepsilon.
                                                               \tag{DP2}
\]
For fixed \(m\in[997/5000,1003/5000]\), the comparison
also holds with \((1-2m,m,m)\) in place of
\((3/5,1/5,1/5)\), with relative reserve \(37/6250\)
in (DP1).

## Exact reduction

Use \(\Phi_a(p,q)\) for the normalized angular Gaussian pairing
of two centered arcs of widths \(p,q\), with density proportional
to \(e^{a\cos\theta}\). Write \(C_T=3\Phi_a(1/3,1/3)\).
For \(p=3/5,q=1/5\), set
\[
 \begin{split}
 K(a)&=\Phi_a(p,p)+\Phi_a(q,q)-2\Phi_a(p,q),\\
 D(a)&= C_T-\tfrac13[\Phi_a(p,p)+4\Phi_a(p,q)+4\Phi_a(q,q)],\\
 L(a)&= C_T-\Phi_a(p,1/3)-2\Phi_a(q,1/3).
 \end{split}
\]
The two possible pairings on \(B\times B\) depend on whether
the large labels agree. Their difference is \(K(a)\).
If \(h_i=1_B(1_{\{J=i\}}-1/3)\), where \(J\) is the large
label, the gain over the reference pairing on this block is
\(K(a)h(R)\cdot h(S)-D(a)\).
The gain on each mixed block is \(-L(a)\).
The angular convolution is positive semidefinite.
Apply Cauchy--Schwarz to \(\sqrt3\) times the one-third arc
indicator and to \(1/\sqrt3\) times the large arc indicator
plus twice the small arc indicator. This gives \(2L(a)\ge D(a)\).

Write \(a=rRS/(1-r^2)\), and let \(W_r\) be the joint radial
density relative to \(\nu\otimes\nu\). Define the pair kernel
\(K_r=W_r K(a)\) and the row
\(D_r(R)=\int W_r(R,S)D(a)\,d\nu(S)\).
Symmetry of the mixed blocks and circular rearrangement then give
\[
 I_r(p_{\mathrm{profile}})-S_r(T)
 \le \sum_i\langle h_i,K_rh_i\rangle_\nu
            -\tfrac32\int D_r\sum_i h_i^2\,d\nu.              \tag{DP3}
\]
Here \(I_r\) is the independently aligned-arc upper bound.
Ordinary balance gives \(\int h_i\,d\nu=0\), since the width
profile is \(p_*+(2/5)h\). Also
\(\sum_i h_i^2=(2/3)1_B\).

## Exact angular densities and a slab-wide radial row

On normalized angular distance \(x\in[0,1]\), the overlap of
centered arcs of widths \(a_1,a_2\) at displacement \(\pi x\) is
\[
 \min\{a_1,a_2,((a_1+a_2-x)/2)_+\}
                   +((a_1+a_2+x-2)/2)_+ .
\]
Thus the unnormalized densities for \(K(a)I_0(a)\) and
\(D(a)I_0(a)\) are
\[
 k(x)=
 \begin{cases}
  2/5-x,&0\le x\le2/5,\\
  -1/5+x/2,&2/5\le x\le4/5,\\
  1/5,&4/5\le x\le1,
 \end{cases}
 \quad
 j(x)=
 \begin{cases}
  4/15-2x/3,&0\le x\le2/3,\\
  -11/15+5x/6,&2/3\le x\le4/5,\\
  -1/15,&4/5\le x\le1.
 \end{cases}
\]
Indeed each expression is integrated against \(e^{a\cos(\pi x)}\)
on \([0,1]\).

The even fold \(j(x)+j(1-x)\) has mean zero on \([0,1/2]\)
and one sign change. It is \(1/5-2x/3\) on \([0,1/5]\),
\(11/30-3x/2\) on \([1/5,1/3]\), and \(-2/15\) afterward.
The odd fold \(j(x)-j(1-x)\) is nonnegative, by the three
same affine pieces. Thus all cosine-power moments \(\gamma_n\)
of \(j\) are nonnegative and \(\gamma_0=0\).
For an even power, subtract its value at the fold's sign change
and use that the power is decreasing on the half interval.
For an odd power use the positive sign of the odd fold
and of the cosine there.

It follows that \(D(a)\ge0\), and \(D(a)\) is increasing.
Indeed \(j(x)-D(a)\) is positive only on an initial interval
because \(j\) is decreasing throughout its positive region.
The likelihood ratio of the normalized densities at \(a'>a\)
is decreasing in \(x\). Subtract its value at that initial
interval's last point before multiplying by \(j-D(a)\)
and integrating at \(a\). This proves \(D(a')\ge D(a)\).
The case of a zero-length positive interval follows by the equal
means, or by continuity. In fact for finite \(a\) one has
\(0\le D(a)<j(0)\).

In physical variables \(D_r(R)\) averages \(D(\eta|Z+\eta e|)\),
where \(\eta=rR/\sqrt{1-r^2}\), \(Z\) is standard planar
Gaussian and \(e\) is a unit vector.
The noncentral Gaussian norm is stochastically increasing in
\(\eta\ge0\). Condition on the transverse coordinate and
differentiate the Gaussian probability of a symmetric interval
in the remaining coordinate to see this.
Consequently \(D_r(R)\ge D_{.88}(R)\) throughout the band, and
the latter row is increasing in \(R\).
The pair operator \(K_r\) is Loewner-increasing. Indeed
\(K(a)\) is the angular self-pairing of the difference
of the large and small arc indicators. The pair operator is
therefore a sum of the radial OU angular blocks with weights
the squared Fourier coefficients of that fixed difference.
Every block has the fixed Gaussian Hermite decomposition with
nonnegative spectral powers of \(r\). Thus the comparison needs
the row only at .88 and the pair kernel only at .90.

For \(0\le R\le4\), the verifier keeps 130 terms in
\[
  D_{.88}(R)=e^{-\eta^2/2}
         \sum_{n\ge1}\frac{\gamma_n(\sqrt2\eta)^n}{n!}
                              \Gamma(1+n/2).
\]
Each term after division by \(R\) has its minimum on a radial
panel at an endpoint, by unimodality.
The moments \(\gamma_n\) are computed by expanding
\(\cos^n(\pi x)\) into cosines. The cosine integral at integer
frequency \(m\ge1\) is
\[
  [3\sin^2(\pi m/3)
       -(\sin(3\pi m/5)+2\sin(\pi m/5))^2/3]/(\pi m)^2 .
\]
This gives a directed row \(D_*(R)=R\,d_j\) on radial panels of
length \(1/100\). On \(R\ge4\) use the lower row at \(R=4\).
The verifier takes an axial Gaussian projection to lower-bound
\(\eta|Z+\eta e|\) on each of its fixed Gaussian bins,
and uses \(j(x)\ge4/15-(2/3)x\) with the directed angular mean
bound in the existing palette checker. Monotonicity propagates
this lower row to all \(R\ge4\).
The replay also verifies \(D_*(R)\ge R/[6(1+R)]\) on the core
and \(D_*(R)\ge1/6\) in the exterior.

## Weighted operator and palette constraint

Let \(\psi(R)=e^{-R^2/2}\). The directed checker proves
\[
 \frac23\langle h,K_{.90}h\rangle_\nu
      \le \frac{4}{5}\int D_*h^2\,d\nu
                  +\frac{11}{25}\langle h,\psi\rangle_\nu^2    \tag{DP4}
\]
for each ordinarily centered scalar field \(h\).
The verifier adapts the nodal-hat Hilbert--Schmidt enclosure
of the [mixed palette comparison](THREE_CELL_MIXED_WIDTH_MODAL_CERTIFICATE.md).
Here the folded \(k\) has even density \(k(x)+k(1-x)\)
and signed odd density \(k(x)-k(1-x)\).
Split the half interval at \(1/5\) and \(2/5\), then each
piece into 12 cells. The odd density has a fixed sign on
each cell. For the even density and the positive odd density,
apply the two-endpoint secant in \(c=\cos(\pi x)\).
On the negative odd density, apply Jensen with its actual
weighted mean of \(c\), taking the sign into account.
This majorizes every Taylor power separately, yielding
Loewner dominance from its rank-one expansion.
The resulting exponential mixture can have negative coefficients.
Their absolute sum is below \(321/1000\), and that total
variation controls all approximation and tail errors.
In particular, the value does not rely on pointwise kernel
ordering for sign-changing \(h\).

The remaining replay uses \(R\le20\) and hat spacing \(1/50\).
It includes the Gaussian-envelope bound on second derivatives,
the tail beyond 20, and rank and balance column interpolation.
These follow from the same formulas as the linked mixed palette
comparison, with the new mixture total variation and the
rank column \(e^{-\tau R^2/2}\psi\).
The directed upper bound on the weighted operator after
subtracting the rank term is below \(0.799323\).

For the shared label assignment we also have
\[
               \sum_i\langle h_i,\psi\rangle_\nu^2
                      \le \frac8{25}\sum_i\int D_*h_i^2\,d\nu .
                                                               \tag{DP5}
\]
Use the six standard centered label axes from (MP2).
For the projection toward any one of these, set
\(\chi=1_A-\tfrac12 1_E\), where \(A\) carries that label
and \(E=B\setminus A\), and \(\nu(E)=2\nu(A)\).
It suffices to prove
\[
       \left(\int\chi\psi\,d\nu\right)^2
                  \le \tfrac6{25}\int_B D_*\,d\nu .
\]
Then the factor \(4/3\) from the six axes gives (DP5).
For a sign \(s\) and amplitude \(\lambda\), subtract a
constant price from \(\psi\) using ordinary balance.
Pointwise maximize the three values
\(0,2s\lambda(\psi-\mathrm{price})-(6/25)D_*\), and
\(-s\lambda(\psi-\mathrm{price})-(6/25)D_*\).
Showing that this integral is at most \(\lambda^2\)
for both signs and all amplitudes gives the result.
For \(\lambda\le1/100\) use price one and the row.
For \(\lambda\ge1/2\) use price \(1/2\), since \(\psi\) is
uniform on \([0,1]\) under \(\nu\), and
\(\int|\psi-1/2|\,d\nu=1/4\).
The retained prices in between pass both interval endpoints
against the tangent to \(\lambda^2\).
The directed worst ratio is below \(0.928330\).

Sum (DP4), use (DP5), and substitute into (DP3).
The combined radial coefficient is
\(4/5+(11/25)(8/25)=588/625\).
This gives the reserve \(37/625\) in (DP1).

## Robust extensions

If a palette template is initially unbalanced, the imbalance
of its label quotas has \(L^1\) norm at most \(\varepsilon\).
Within \(B\), transfer excess radii to deficient large labels.
The radial measure is nonatomic. A transition costs twice
\(2/5\) in width \(L^1\) and transfers a quota of \(2/5\).
Hence the integrated width cost is at most \(\varepsilon\).
The balanced template \(q\) so obtained has unchanged \(B\)
and is within \(2\varepsilon\) of the actual width profile.

For any two width profiles, compare their concentric arc
indicators \(f,g\) separately for each label.
The energy difference is
\(\sum_i\langle f_i-g_i,T_r(f_i+g_i)-1\rangle\):
their total masses agree, and the score after subtracting one
lies in \([-1,1]\). This proves the \(L^1\) Lipschitz bound
needed for (DP2).

If both profiles are balanced, each label integral difference
is zero. Instead subtract its own centered score
\(T_r(f_i+g_i)(0)\).
The Gaussian translation estimate gives
\[
 |T_r(f_i+g_i)(X)-T_r(f_i+g_i)(0)|
       \le \min(2, 2r|X|/\sqrt{2\pi(1-r^2)})
       \le \min(2,(17/10)|X|).
\]
Indeed the total variation of two equal-covariance Gaussian
laws is \(2\Phi(d/2)-1\), where \(d\) is the scaled
mean displacement. The row estimate in the core and exterior
then bounds the score difference by \((111/5)D_*(|X|)\).
For palette parameter \(m\), keep the same large labels
and change the template to \((3/5,1/5,1/5)\).
Balance implies equal large-label radial measures on \(B\)
for any such \(m\), so both templates are balanced.
The width \(L^1\) change is \(4|m-1/5|1_B\).
The reserve \(37/625-(111/5)(12/5000)=37/6250\) proves
the stated interval of palette parameters.


A variable palette parameter \(m(R)\) is also allowed on the
smaller interval \(|m(R)-1/5|\le3/20000\), with the same reserve
\(37/6250\). Put \(d(R)=1-3m(R)\), \(d_0=2/5\) and
\(\epsilon=3/20000\). Balance gives
\(\int_{B_i}d(R)\,d\nu=\frac13\int_B d(R)\,d\nu\).
If \(b_i=\nu(B_i)\) is in excess of \(\nu(B)/3\), this gives
\[
 b_i-\nu(B)/3\le
    \frac{6\epsilon}{d_0+3\epsilon}b_i .
\]
When repairing the fixed palette's quotas, take from each excess
type a set of the required measure with the smallest available
\(D_*\). Its weighted mass is at most that fraction of
\(\int_{B_i}D_*\,d\nu\). Each transfer changes the width vector
by \(2d_0\) in \(L^1\).
The weighted change due to repair is at most
\(12\epsilon\int_B D_*\,d\nu\), and replacing the variable palette
by the fixed one costs another
\(4\epsilon\int_B D_*\,d\nu\).
Both the repaired fixed palette and the original profile are
balanced, so the weighted Lipschitz bound applies. Since
\((111/5)16\epsilon=0.05328\), the strict reserve remains
\(37/6250\).

## Replay

From the repository root, run

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dominant_width_palette.py

The operator and modal enclosures use Arb arithmetic. The checker
reconstructs the slab, row, angular mixture and modal prices
without a stored floating-point witness.
