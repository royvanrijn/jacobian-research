# Complete D900 exterior comparison through .892

For every balanced measurable width profile with fixed physical D900 probe
moment \(\beta\) and \(|\beta|\ge259/10000\), the aligned-arc gain relative
to the simplex is strictly negative for every \(r\in[111/125,223/250]\).
The ordered moment domain is the full polygon with \(x\le769/2500\),
\(y\le2123/10000\), \(x\le2y\), \(y\le2x\), and
\(\beta=(x,y-x,-y)\). The continuous inner proof reaches the same moment radius
on \([.890,.892]\).

The certificate extends the prior selected .892 atlas with warm
residual prices and mixtures of two oriented packets. Equality and
dimension reduction are the same as in the repository's .888 proof.
The exterior comparison applies to arbitrary balanced width profiles.

## Oriented mixtures with different probe penalties

Write \(K_a=Q_0-\tau_a P\) and \(K_b=Q_0-\tau_b P\) for the radial
head completions, where \(P=\phi\otimes\phi\) uses the same fixed
physical D900 probe. Let \(g_a,g_b\) be the radial tests and
\(b_a,b_b\) their probe moments. Each original price can first be
applied after any label permutation, since the width-simplex response
is permutation invariant. In the stored recipes, order a packet by
its three ordinary moment prices and then apply the specified
adjacent transposition or identity to its radial tests, angular
tests, and moment prices together.

For weight \(0<\lambda<1\), put \(\gamma=\lambda(1-\lambda)\),
\(\delta=\tau_a-\tau_b\), and use a bar for the \(\lambda,1-\lambda\)
weighted average. The weighted average of each packet's radial and
angular responses majorizes the blended pointwise response. Relative
to the equal-penalty formula, there are two corrections:
\[
 \eta_{\rm mix}
 =\overline\eta+2\gamma\delta(b_a-b_b),
 \qquad
 D_{\rm const}
 =D_{\rm equal\ at\ }\overline\tau
   +\delta(|b_a|^2-|b_b|^2).
\]
Here \(D\) is the Jensen discount before multiplication by \(\gamma\).
Indeed,
\[
 \lambda K_ag_a+(1-\lambda)K_bg_b
   = K_{\rm mix}\overline g-\gamma\delta P(g_a-g_b),
\]
and
\[
 \lambda\langle g_a,K_ag_a\rangle
 +(1-\lambda)\langle g_b,K_bg_b\rangle
 -\langle\overline g,K_{\rm mix}\overline g\rangle
 =\gamma\left[
 \langle g_a-g_b,K_{\rm mix}(g_a-g_b)\rangle
 -\delta(|b_a|^2-|b_b|^2)
 \right].
\]
The remaining terms are the angular variance discount and radial
perspective discount from the .888 comparison. This uses one width
vector throughout the response. The directed replay checks the mixed
row Gram at \(\overline\tau\) with the averaged reciprocal rows and
tail. It rounds \(\eta_{\rm mix}\) dyadically, paying at most
\(.31\) times the sum of its certified component errors using the
quantile caps. Only after these operations may the resulting linear
price be sorted, which decreases its dot product with the descending
label moment.

## Same-profile endpoint chords

All leaves outside the inner disk use the exact clipping test from the
existing directed exterior proof. Each exterior leaf uses exact reserves
at .888 and .892 and the normalized squared-rate deficit chord, except
one inherited low-moment leaf where we apply the jointly weighted
three-degree logarithmic chord. The profile and physical D900 probe
are fixed across both endpoint evaluations and every join.

The logarithmic branch verifies the radial row at .892 with
\(c=.9036537\) and \(\tau=.64\), using the .888 sharp diagonal row
throughout the band. If the gain is nonnegative anywhere, the same
profile has
\(\int d_*|p-b|^2\,d\nu\le \tau|\beta|^2/(1-c)\).
The proof in the .888 inner comparison gives the combined angular
Hermite deficit cost
\[
 G_r(t)=9r\sqrt{3\pi/8}\sqrt{2t}
       +4r^2(\sqrt3/2)t
       +r^3(\sqrt{3\pi/2}/16)\sqrt{2t}(4-2t)_+ .
\]
The three factors in the normalized curvature computation are kept
jointly. At moment norm at most \(B\), each nonnegative multiplier
\(\lambda\) gives the upper envelope
\[
 \int G_r(t)|p(t)-b|^2\,d\nu
 \le \lambda\frac{\tau B^2}{1-c}
       +\frac23\int(G_r(t)-\lambda d_*(t))_+\,d\nu.
\]
Use the rational multiplier bank
\((B,\lambda)=(.026,46.617),(.029,45.356),(.032,44.210),
(.036,42.841),(.04,41.587)\).
On the lower tail \(t<2\), the integrand is zero by checking the
pointwise ratio on each row panel. On \(t\ge2\) it is the positive part
of a nonnegative linear combination of \(\sqrt t,t\) minus a constant
on each row panel. The cutoff is the unique positive quadratic root
in \(\sqrt t\), and the upper integral is computed from elementary
and incomplete Gamma expressions with directed endpoint choices.

## Unrestricted optimality through \(.892\)

The inner comparison proves strict loss for every nonconstant
width profile with \(|\beta|\le.0259\) throughout \([.890,.892]\).
The exterior tree proves strict loss for the full complement.
Equal circular widths give the equal-arc equality case with a
common orientation. The planar dimension reduction for maximizers
then gives unrestricted balanced simplex optimality and uniqueness
up to orthogonal transformations, label permutations and null sets
in every \(d\ge2\) at each \(0<r\le223/250\).
The fixed-rate balanced low-influence voting consequence follows
on the same interval.
[Inner comparison](THREE_CELL_D900_PARTIAL_INNER_0892.md)
· [Previous full interval](THREE_CELL_D900_EXTERIOR_0890.md#unrestricted-coverage-through-89100)
· [Dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)

## Replay

The input contains 50 raw \(.892\) prices and 134 exact recipes,
with a complete root tree of 1,652 priced leaves and 78 inside the
inner radius. The checker recomputes the radial and angular price
integrals, verifies the mixed Gram and the response discounts, and
reconstructs both root triangles and every chord. The selected
raw prices have directed endpoint enclosures. An arithmetic
replay using these enclosures gave minimum directed slack above
\(4.48\cdot10^{-7}\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_exterior_0892.py --workers 7

[Exterior checker](check_three_cell_d900_exterior_0892.py)
· [Compact exact receipt](three_cell_d900_exterior_0892.json.xz)
· [Previous logarithmic comparison](THREE_CELL_D900_INNER_0888.md#a-joint-three-degree-curvature-estimate-for-exterior-joins)
