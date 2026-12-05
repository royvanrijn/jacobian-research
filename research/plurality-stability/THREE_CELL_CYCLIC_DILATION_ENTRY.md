# Dilation entry from the cyclic score deficit

Fix \(r\in[.90,.91]\) and let \(A\) be an actual ordinary
balanced planar three-cell maximizer. Let \(P\) average the
combined rotation by \(120^\circ\) and its matching cyclic
permutation of the labels. If \(f=1_A\), put
\[
 b=\|(I-P)T_{\sqrt r} f\|_2.
\]
Then every maximizer with \(b\le 1.6\cdot10^{-7}\) is the
regular simplex. Thus a nonsimplex maximizer anywhere on
this band has a positive and explicit lower bound on
the noncyclic part of its smoothed labels. The criterion allows arbitrary radial mass flux, one-sided slope, and cyclic component.

The proof bounds the dilation energy by a constant times
\(b^2\log^2(1/b)\). It uses the equal-width angular deficit
for the cyclic part, and the smoothed spectral norm for
the orthogonal part. Both parts are taken from the same
assignment.
[Cyclic projection and equal widths](THREE_CELL_CYCLIC_LATENT_ANCHOR_OVERLAP.md) ·
[Chart-free dilation entry](THREE_CELL_DILATION_CONICAL_ENTRY.md)

## The radial polynomial in the dilation test

Write \(d=1-r^2\), \(R=|X|\), \(S=|Y|\), \(c=\cos\angle(X,Y)\),
\(w=R^2+S^2\), \(v=RS\,c\), and \(\delta=R^2-S^2\)
for an \(r\)-correlated Gaussian pair \(X,Y\). For any
Gaussian label-vector field \(F\), denote by
\(\mathscr D_r(F)\) the quadratic pairing in the dilation
volume identity (DC6), using \(F(X)\cdot F(Y)\) in place
of the agreement indicator. Its real scalar weight is
\[
 D_r(w,v,\delta)=
 \frac{2r^2w-3rv}{d}
 +\frac{\frac12 r(1+r^2)wv-r^2v^2-\frac14r^2(w^2+\delta^2)}
             {d^2}.                                             \tag{CDE1}
\]
Indeed the midpoint and difference squared norms in (DC6)
are \((w+2v)/(2(1+r))\) and \((w-2v)/(2(1-r))\), and their
mixed inner product is \(\delta/(2\sqrt d)\).
These give (CDE1) by substitution. The pairing is
well defined and bounded on Gaussian \(L^2\) by smoothing,
or by its finite-band Hermite expansion below. It is
zero for a conical indicator, because its distributional
radial derivative vanishes in the volume identity.
For the actual \(f\), it equals \(\mathcal A_b\) in (DC6).

Both Gaussian pair density and \(D_r\) are invariant under joint
rotation of \(X,Y\). The label dot product is invariant under
permuting the labels. Thus the bilinear pairing of \(P f\)
with \((I-P) f\) vanishes by averaging. Since \(P\) commutes with
\(T_{\sqrt r}\), if \(F=Pf,\ H=(I-P)f\), then
\[
 \mathcal A_b=\mathscr D_r(F)+\mathscr D_r(H),
 \qquad
 b^2=\|T_{\sqrt r}H\|_2^2=S_r(f)-S_r(F).
                                                               \tag{CDE2}
\]
Each circular slice of \(F\) is simplex-valued and has widths
\(1/3\), because the cyclic average averages all three widths.

## The cyclic part is bounded by its angular deficit

For almost every \(R,S>0\), let \(\mu_T,\mu_F\) be the finite
measures on \([-1,1]\) of \(c=\cos(\theta-\phi)\) with two
independent uniform angles weighted by the label overlap
\(\sum_i T_i(R,\theta)T_i(S,\phi)\) or
\(\sum_i F_i(R,\theta)F_i(S,\phi)\), respectively.
Here \(T\) is the regular simplex, with its labels denoting
indicators. Both measures have mass \(1/3\).
For \(u\in[-1,1]\) their cumulative difference satisfies
\[
              \Delta_{R,S}(u)=(\mu_T-\mu_F)([u,1])\ge0.
\]
This follows by applying circular rearrangement to the
nonincreasing circular-distance kernel \(1_{\{c\ge u\}}\),
label by label. The fractional version follows from the
indicator version. For a fixed radius pair and fixed width,
the space of \([0,1]\)-valued functions of that integral
is weakly compact and extreme at indicators. Convolution
by the bounded step kernel is compact on the circle. An
extremizing bilinear pair exists; fixing one function and
then the other permits indicator maximizers by the linear
bathtub comparison. The circular Riesz inequality applies
to the resulting pair of sets.
[Circle rearrangement, Heilman, Lemma 6.1](https://www.stevenheilman.org/~heilman/papers/corthreev3.pdf#page=30)

Set \(\alpha=rRS/d\) and use the exact joint radial law
\(\pi_r\). Its conditional angular density relative to uniform
is \(e^{\alpha c}/I_0(\alpha)\), with \(I_0(\alpha)\) the
modified Bessel function (the circular mean of \(e^{\alpha c}\)).
Define the nonnegative conditional loss
\[
 g(R,S)=\frac{1}{I_0(\alpha)}
                  \int_{[-1,1]}e^{\alpha c}\,d(\mu_T-\mu_F)(c).
\]
Since the two conditional agreement probabilities lie in \([0,1]\),
we have \(g\le1\). Since both measures have the same total mass,
the integral against any smooth weight \(k(c)\) is
\(\int_{-1}^1 k'(u)\Delta_{R,S}(u)\,du\). This follows by integrating
\(k'\) from \(-1\) and applying Fubini.
The same representation can be applied to the dilation
polynomial in (CDE1), even though it changes sign.

The derivative ratio of its weighted angular kernel to
the unmodified one is
\[
 \frac{\partial_c(e^{\alpha c}D_r)}{\alpha e^{\alpha c}}
   =D_r+\frac d r\,\partial_v D_r
   =-3+\frac{(1+5r^2)w/2-5rv}{d}
      +\frac{\frac12 r(1+r^2)wv-r^2v^2-\frac14r^2(w^2+\delta^2)}
                  {d^2}.                                      \tag{CDE3}
\]
Here \(v=RS\,c\) and \(R,S\) are fixed. The coefficient of
the linear term is nonnegative: \(|v|\le w/2\) and
\(1+5r^2-5r>0\) for \(r\ge .90\).
Also \(\delta^2+4v^2\le w^2\).
Consequently (CDE3) is bounded below by
\[
                     -3-\frac{r}{4(1-r)^2}w^2 .
\]
The sign of this lower bound is the one needed when subtracting
the two profile energies. Using the cumulative representation
and \(\mathscr D_r(T)=0\) gives
\[
 \mathscr D_r(F)
   \le 3\,\mathbb E_{\pi_r}g
          +\frac r{4(1-r)^2}\mathbb E_{\pi_r}[w^2g].
                                                               \tag{CDE4}
\]
In particular, \(S_r(T)-S_r(F)=\mathbb E_{\pi_r}g\le b^2\)
by (CDE2) and maximality of \(A\). This inequality holds
whether \(A\) ties \(T\) or has larger stability.

For the radial moment in (CDE4), the independent midpoint
and difference vectors \(Z=(X+Y)/\sqrt{2(1+r)}\) and
\(W=(X-Y)/\sqrt{2(1-r)}\) are standard planar Gaussians.
Thus
\(\xi=(|Z|^2+|W|^2)/2\) has Gamma law of shape two and
scale one, and \(w\le2(1+r)\xi\). For any cutoff \(L>0\),
\[
 \mathbb E_{\pi_r}[w^2g]\le
  4(1+r)^2\{L^2 b^2+e^{-L}(2L^2+6L+6)\}.                      \tag{CDE5}
\]
To see this, bound \(\xi^2g\) by
\(L^2g+(\xi^2-L^2)_+\) and integrate the Gamma tail exactly.

## The noncyclic part is bounded by its score norm

Let \(H_n\) denote the homogeneous Hermite projection of \(H\)
and \(W_n=\|H_n\|_2^2\), summed over the three labels.
Since \(A\) is balanced, \(\sum_n W_n\le2/3\).
For \(Y_r=\sum_n n^2 r^n W_n\), the polarized volume formula
for \(\mathscr D_r(H)\) gives
\[
 \mathscr D_r(H)
 =\sum_{n\ge1}r^n
    \big[n^2 W_n+n(1+r^2)\langle H_n,\Delta H_{n+2}\rangle
                         +r^2\|\Delta H_{n+2}\|_2^2\big]
       +r^2\|\Delta H_2\|_2^2 .
\]
Here \(\Delta\) is the Euclidean Laplacian. This follows by
writing \(x\cdot\nabla\) on degree \(n\) as \(n+\Delta\)
and using the two smoothing factors in (AH1).
In the circular creation basis of planar degree \(m\),
\(\Delta=2a_+a_-\) lowers the two indices, with coefficient
\(2\sqrt{jk}\le j+k=m\). The images are orthogonal,
so \(\|\Delta H_m\|_2\le m\|H_m\|_2\).
The full squared lowering sum is at most \(Y_r\).
Cauchy–Schwarz bounds the middle sum before its factor
\(1+r^2\) by \(Y_r/r\). Therefore
\[
       \mathscr D_r(H)\le (2+r+r^{-1})\,Y_r .
\]
For \(0<b^2\le(2/3)e^{-2}\), this yields the explicit bound
\[
 \mathscr D_r(H)
      \le \frac{(2+r+r^{-1})b^2}{(\log r)^2}
                     \log^2\!\left(\frac{2/3}{b^2}\right).
                                                               \tag{CDE6}
\]
Indeed \(z\log^2 z\) on \(0\le z\le e^{-2}\), extended by
the constant \(4e^{-2}\) on \(z\ge e^{-2}\), is a concave
majorant on \([0,1]\), with value zero at \(z=0\).
Apply Jensen to the weights \(W_n/(2/3)\) at \(z=r^n\),
adding the missing probability at \(z=0\).
Their mean is \(b^2/(2/3)\).
At \(b=0\) this bound is understood by continuity and also
follows directly by injectivity of \(T_{\sqrt r}\).
[Affine score Hermite identity (AH1)](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md)

Combine (CDE4)–(CDE6) with (CDE2). The bound is uniform
for \(b\le b_0=1.6\cdot10^{-7}\) by taking \(L=35\).
The factor \(b^2\log^2((2/3)/b^2)\) is increasing in
\(b^2\) below \((2/3)e^{-2}\).
Bounding \(r\) on \([.90,.91]\) and evaluating at \(b_0\)
gives an upper bound less than \(2.456\cdot10^{-8}\)
for \(\mathcal A_b\). It lies strictly below the
\(2.5\cdot10^{-8}\) energy cap in (DC7).
Hence the actual maximizer is the simplex.

More generally, choosing \(L\) of order \(\log(1/b^2)\)
in (CDE5) gives the claimed \(O(b^2\log^2(1/b))\) bound
as \(b\) tends to zero, uniformly on the band.
The criterion excludes a full neighborhood of cyclic
score fields among actual maximizers. It leaves maximizers
above that symmetry-breaking norm to other comparisons.

## The remaining branch for right contacts

Let an actual maximizer tie the simplex and have
\(D'_r=S'_r(T)-S'_r(A)\ge0\). The common angular loss satisfies
\(\mathbb E_{\pi_r}g=b^2\) by the value equality. The
[angular-matched slope identity](THREE_CELL_ANGULAR_MATCH_CONTACT_EXIT.md#exact-signed-contact-condition)
gives the following necessary signed first-moment condition when \(b>0\):
\[
 \mathbb E_{\pi_r}[wg]\ \ge\
 4b^2-\frac{2(1-r)^2}{r}\sum_{n\ge1}n r^nW_n
 +\frac{1+r^2}{r}\int(|z|^2-2)|T_{\sqrt r}H(z)|^2\,d\gamma_2
 +2(1+r^2)\beta\cdot d_{\rm flux}.
\]
Here \(d_{{\rm flux},i}=\int(2-|x|^2)1_{A_i}\,d\gamma_2\).
A nonsimplex contact must pass this test and also satisfy
\[
 3b^2+\frac{r}{4(1-r)^2}\mathbb E_{\pi_r}[w^2g]
            +(2+r+r^{-1})\sum_{n\ge1}n^2r^nW_n
          >\frac1{40000000}.
\]
The latter inequality follows from (DC7) and the upper bounds
(CDE4) and (CDE6), using the explicit \(Y_r\) bound before Jensen.
All the quantities on the two lines come from the same
balanced assignment. The low-mixing exclusion additionally gives
\(M>.140\) throughout \([.90,.91]\).
[Radial agreement exclusion](THREE_CELL_RADIAL_AGREEMENT_ROTATION.md)

The slope bounds the signed first radial moment in the lower
direction. The unresolved comparison needs an upper bound on the
*combined* fourth radial and second spectral moments in the
dilation test, or a contradiction with the stationarity and
finite balanced competitor inequalities on the same assignment.
The small-\(b\) estimate supplies the former inside its basin, and
larger \(b\) remains open. The unconditional coverage still has an
intermediate gap containing \([.90,.91]\).

[Directed constant check](check_three_cell_cyclic_dilation_entry.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_cyclic_dilation_entry.py

The [pair-displacement estimate](THREE_CELL_DILATION_PAIR_DISPLACEMENT.md)
retains the Gaussian angular-loss measure and uses balanced half-transfers
to give larger sufficient entry thresholds on this band.
