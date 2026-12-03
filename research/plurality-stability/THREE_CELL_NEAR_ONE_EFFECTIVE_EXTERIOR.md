# Effective exterior confinement after coarse localization

The directional cut comparison controls the stationary prices from
coarse label distance. A rolling-ball comparison then propagates
compact pure seeds along rays to all exterior radii.
The same price control also follows from a bounded binary collar.

## Price control from a binary graph collar

In ray coordinates \((s,t)\), suppose the candidate labels in
\[
       [5,6]\times[-1/16,1/16]
\]
are the upper and lower sides of a single binary graph \(t=g(s)\).
Suppose \(\|g\|_\infty,\operatorname{Lip}(g)\le10^{-14}\) on \([5,6]\).
For an adjusted-score winner partition with this collar and \(e\le10^{-8}\),
\[
                     |\beta_i-\beta_j|<e/200 .                  \tag{CF1}
\]
The ray coordinates are centered at the Gaussian origin. Applying (CF1)
in three such collars controls all pair differences. The collars may use
the rotated alignment in the final chart, since the prices do not depend
on the reference used to estimate them.

Extend \(g\) by its endpoint values. Let \(\sigma^2=1-\rho^2\),
\(\psi(z)=2\Phi(z)-1\), and \(\chi(s)=(1-4|s-11/2|)_+\).
At a point on the graph with \(s\in[21/4,23/4]\), the score
contrast equals \(\beta_i-\beta_j\), by the winner equations
and continuity across the graph. The score for the full
extended binary graph instead is
\[
 \mathbb E\psi((\rho g(s)-g(T))/\sigma),\qquad
                   T\sim N(\rho s,\sigma^2).
\]
Replacing the true contrast by this expression costs at most
\(2\exp(-1/(2048\sigma^2))\). The profiles agree inside the
rectangle, and the conditional center is at distance at least
\(1/32\) from its boundary. Removing the normal contraction
term \((\rho-1)g(s)\) costs at most
\(\phi(0)e^2 \|g\|_\infty/\sigma\).
For the remaining term use exchangeability under the correlated
standard Gaussian law of \((S,T)\) to obtain
\[
 \int \chi(s)\mathbb E \psi((g(s)-g(T))/\sigma)\,d\gamma_1(s)
    =\frac12\mathbb E\big[(\chi(S)-\chi(T))
                  \psi((g(S)-g(T))/\sigma)\big].
\]
The last absolute value is at most
\(\phi(0)\operatorname{Lip}(\chi)\operatorname{Lip}(g)e^2/\sigma\),
since \(\mathbb E(S-T)^2=e^2\) and \(\psi\) has Lipschitz
constant \(2\phi(0)\). Divide by
\(\int\chi\,d\gamma_1\ge\phi(23/4)/4>1/(2\cdot10^9)\),
and use \(\phi(0)e/\sigma<0.41\). The resulting bound is
\(3.29\cdot10^{-5}e+2\exp(-1/(2048\sigma^2))<e/200\),
where the exponential term is at most \(4096e^2\).
Averaging the equation makes the signed slope term of order
\(e\operatorname{Lip}(g)\).

## Price control from coarse distance alone

Let \(A\) be an actual balanced planar Gaussian maximizer, with a centered
simplex \(T\) satisfying \(d=\gamma_2\{A\ne T\}\le10^{-119}\).
If \(e\le10^{-35}\), its centered prices satisfy
\[
                            \|\beta\|_2<10^{-20}e .             \tag{CF2}
\]
This bound uses the directional cut comparison from
[effective localization](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#quantitative-directional-cut-convergence-and-prices),
with explicit constants. We compare directly to the simplex at the
same noise length, so the exact pullback derivative is usable as a test.

Use midpoint \(w\) and normalized difference \(z\), with endpoints
\(w\pm ez/2\), and set \(a^2=1-e^2/4\). For any partition \(B\), let
\(\nu_i^B\) denote the signed measure with density
\[
 \frac{1_{B_i}(w+ez/2)-1_{B_i}(w-ez/2)}{e}\,
                 \phi_a^{(2)}(w)\,dw\,d\gamma_2(z),
 \qquad \mu_i^B=|\nu_i^B| .
\]
Write \(\lambda=\sqrt d+e\).
For a bounded test \(H_i\) of common supremum \(P\) and spatial
Lipschitz constant \(K\), uniformly in \(z\), shifting the endpoints gives
\[
 \sum_i\left|\int H_i\,d(\nu_i^A-\nu_i^T)\right|
             \le 4K\sqrt d\,\lambda+40P\sqrt d.                \tag{CF3}
\]
Indeed the difference quotient of \(H_i(\cdot,z)\phi_a^{(2)}\) is
bounded by the integral of
\[
 |z|\bigl(K+P|u+tez|/a^2\bigr)\phi_a^{(2)}(u+tez),
                   \qquad -1/2\le t\le1/2,
\]
where \(u\) is the shifted integration point in the defect.
Multiplying by the \(z\) density gives a marginal for \(u\) at most
\((4/3)\phi_1^{(2)}(u)\). The conditional Gaussian of \(z\) at \(u\) has
covariance at most \(I\) and mean of magnitude at most \(e|u|\).
Consequently its \(|z|\) moment is at most \(\sqrt2+e|u|\), and
\(\mathbb E[|z|\,|u+tez|\mid u]\le3(1+|u|^2)\).
Use \(\sum_i|1_{A_i}-1_{T_i}|=2\mathbf1_{\{A\ne T\}}\),
\(1/a^2\le4/3\), and the bounds
\(\int_{\{A\ne T\}}|u|\,d\gamma_2\le\sqrt{2d}\) and
\(\int_{\{A\ne T\}}(1+|u|^2)\,d\gamma_2\le\sqrt{13d}\).
This proves (CF3).

For each outward unit ray direction \(\tau\), use a ray cutoff
\[
 C_\tau(w)=\theta(|w|/\lambda)\,\zeta(|w/|w|-\tau|).
\]
Here \(\theta\) increases linearly from 0 to 1 on \([1,2]\) and
is constant off that interval. The function \(\zeta\) decreases
linearly from 1 to 0 on \([1/8,1/4]\) and is constant elsewhere.
Set \(C_\tau(0)=0\).
The three supports are disjoint, and each cutoff is
\(17/\lambda\)-Lipschitz. This follows by the radial Lipschitz
bound and the estimate
\(\big|w/|w|-v/|v|\big|\le2|w-v|/\min(|w|,|v|)\)
when both radii exceed \(\lambda\).
Let \(\psi_i(w,z)\) sum the two incident ray cutoffs for \(T_i\),
each multiplied by \(\operatorname{sgn}(z\cdot n)\), with \(n\)
its inward normal. Thus \(|\psi_i|\le1\) and its spatial
Lipschitz constant is at most \(34/\lambda\).

For the simplex define \(D_T=\sum_i\int(d\mu_i^T-\psi_i\,d\nu_i^T)\).
The integrand is zero for \(|w|\ge8(\lambda+e|z|)\).
In fact if a segment crosses an incident ray there, its midpoint
direction is at distance at most \(e|z|/|w|\le1/8\) from that ray.
There is just one such crossing since the ray cutoff
supports are disjoint. The cap in \(|w|\) contains all remaining
pairs, up to null sets. For each of the six incident label rays,
a crossing segment there sweeps a midpoint area at most
\(e|z|\bigl(8\lambda+8.5e|z|\bigr)\). Parameterize
the midpoints by the ray crossing and its displacement along \(z\).
The cutoff can lose at most twice the full unsigned cut on these
pairs. Using \(\phi_a^{(2)}\le1\), \(\mathbb E|z|<3/2\), and
\(\mathbb E|z|^2=2\), gives \(D_T\le350\lambda\).

The analogous \(D_A\) is nonnegative, and \(D_A\le D_T+176\sqrt d\)
by (CF3) with tests \(\psi_i\) and by
\(\sum_i\mu_i^A(\mathbb R^4)\le\sum_i\mu_i^T(\mathbb R^4)\).
For tests \(F_i\) of common bound \(P\) and spatial Lipschitz constant
\(K\), apply (CF3) to \(F_i\psi_i\) and charge
\(P(D_A+D_T)\) for the residual unsigned measures. This gives
\[
 \left|\sum_i\int F_i\,d(\mu_i^A-\mu_i^T)\right|
       \le 4K\sqrt d\,\lambda+1100P\lambda .                  \tag{CF4}
\]

Use the two fixed unit fields \(V\) in
[the priced repair](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#price-adjusted-second-order-repair-of-a-microscopic-replacement).
Their supports lie in \(B_4\), the derivative norms through order two
are at most \(1,60,3000\), and their volume derivative matrix at \(A\)
has inverse norm at most \(2\cdot10^5\) on the centered mass plane.
For each such field write \(x=w-ez/2,\ y=w+ez/2\).
The exact first pullback derivative multiplier is
\[
 D_e(V;w,z)=\operatorname{div} V(x)+\operatorname{div} V(y)
 -\frac{w\cdot(V(x)+V(y))}{2a^2}
 -\frac{z\cdot(V(y)-V(x))}{e}.
\]
It satisfies \(|D_e|\le400(1+|z|^2)\) because at least one
endpoint is in \(B_4\) where it is nonzero.
For \(|z|\le80\), the supremum is at most \(4\cdot10^5\)
and the spatial Lipschitz constant at most \(2\cdot10^7\).
For the latter bound, the divergence terms cost at most 12000,
the midpoint term at most 402, and the difference term at most
\(3000|z|^2\). In the difference term one first subtracts the
two derivatives of \(V\).

On \(|z|>80\), the ratio of the pair density at noise length \(e\)
to the pair density at noise length \(2e\) is at most
\(16\exp(-|z|^2/4)\) where \(D_e\) is supported. This follows from
their midpoint variances \(a^2,1-e^2\) and
\(|w|\le4+e|z|/2\). Multiplying by the bound on \(D_e\)
and using \((1+|z|^2)e^{-|z|^2/8}<8\) bounds the tail weight by
\(51200 e^{-800}\) times the widened density. For either partition
\(N_{2e}\le4N_e\le4e\), where the noise parameters denote their
lengths. The first inequality follows from the nonnegative
Hermite weights, and the second from the simplex ray crossing
bound and maximality of \(A\). Thus the sum of the two discarded
tail integrals against the unsigned normalized cut measures is
at most \(819200\exp(-800)\).

For \(F_i=D_e 1_{\{|z|\le80\}}\), (CF4) now bounds the difference
of the normalized first variations by less than \(10^{-26}\).
Here \(\lambda\le2\cdot10^{-35}\), and the first variation of
\(N_\rho(B)\) divided by \(e\) is
\(\frac12\sum_i\int D_e\,d\mu_i^B\). The first variation at \(T\)
vanishes by symmetry and its equal prices. Invert the two volume
columns in the stationary equations for \(A\) to obtain (CF2).
In particular no geometric chart is needed for this price estimate.

## A compact seed gives confinement at all exterior radii

Let \(A\) be an actual balanced planar Gaussian maximizer with
\(e\le10^{-35}\) and \(\gamma_2\{A\ne T\}\le10^{-119}\) for a
centered simplex \(T\). Then \(A\) agrees with \(T\) outside \(B_{9/2}\)
off the three reference ray tubes of aperture \(1/17\), up to null sets.
By (CF2) the pair price differences are below \(e/200\).
They could also be controlled by (CF1) if three annular binary collars
were available. The confinement holds at aperture \(1/16\) after rotating
the reference by at most \(10^{-3}\), because
\[
 \arctan(1/16)-\arctan(1/17)=\arctan(1/273)>10^{-3}.
\]
Indeed each original tube lies in the corresponding rotated larger
tube, and the region where the two references assign different labels
lies in the rotated tubes. Hence this also establishes the exterior
input at radius nine for
[(R17)](THREE_CELL_NEAR_ONE_WIDE_CHART.md) after the rotation gauge.

Use the ball radius \(b=101/100\). For \(0<\sigma\le10^{-3}\),
\[
   \inf_{|u|\le b}\Pr(|\rho u+\sigma Z|\le b)
                         \ge \tfrac12+\sigma/300 ,
   \qquad Z\sim N(0,I_2).                                       \tag{CF5}
\]
The probability decreases radially in \(u\). This follows by
rotation and the fact that the Gaussian mass of a symmetric
interval decreases as its center is shifted away from zero.
At \(|u|=b\), condition on the second normal component \(w\)
and use only \(|w|\le b/(2\sigma)\).
The upper threshold for the first component is
\[
 X=\sigma\left(\frac b{1+\rho}
       -\frac{w^2}{b+\sqrt{b^2-\sigma^2w^2}}\right)
   \ge\sigma\left(\frac b2-\frac{w^2}{2b}
                            -\frac{\sigma^2w^4}{2b^3}\right)
\]
and \(|X|\le\sigma(b+w^2/b)\). This uses
\[
 \frac1{b+\sqrt{b^2-\sigma^2w^2}}-\frac1{2b}
   =\frac{\sigma^2w^2}{2b(b+\sqrt{b^2-\sigma^2w^2})^2}.
\]
The lower threshold is at most \(-b/(2\sigma)\).
Each omitted marginal probability is bounded by
\(48\sigma^4/b^4\) using the fourth moment of a standard
normal. Since \(|\Phi(X)-1/2-\phi(0)X|\le\phi(0)|X|^3/6\)
and \(\mathbb E(b+w^2/b)^3=b^3+3b+9/b+15/b^3<28\),
the resulting bound is at least
\[
  \frac12+\phi(0)\sigma(b-b^{-1})/2-3\sigma^3-80\sigma^4
     \ \ge\ \frac12+\sigma/300 .
\]
For the last inequality use \(\phi(0)>0.39\) and
\(\sigma\le10^{-3}\).

If \(\overline B_b(c)\) has label \(i\) almost everywhere,
then \(i\) is a strict winner on the entire
\(\overline B_b(c/\rho)\). At \(x=c/\rho+u\) its raw score is
at least \(\Pr(|\rho u+\sigma Z|\le b)\). Every competing
raw score is at most one minus that bound. The resulting raw
pair margin is at least \(\sigma/150>e/200\). This implication
can be iterated at any radius.

For the compact seeds, put \(q=10^{-14}/21\).
Consider \(x\in T_i\) at distance at least \(q\) from \(T_i^c\)
with \(|x|+q\le37/2\). Any other winner \(j\) would yield,
by the explicit phase density
[(JD1)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md),
defect area at least \(9\cdot10^{-13}q^2\) in \(B_q(x)\).
Its Gaussian mass would be at least
\[
 9\cdot10^{-13}\phi_1^{(2)}(37/2)\,q^2>10^{-119}.
\]
Here \(\phi_1^{(2)}(37/2)>(1/7)10^{-75}\).
Thus \(i\) is the strict winner at every such point.
For a unit direction \(v\) in the target portion of \(T_i\),
outside the adjacent ray tubes, the distance from \(s v\)
to the complement of \(T_i\) is at least \(s/\sqrt{290}\).
This proves agreement directly for \(9/2\le s\le69/4\).
The closed balls \(\overline B_b(sv)\) with
\(69/4\le s\le173/10\) lie in \(B_{37/2-q}\) and their distance
to \(T_i^c\) is at least \((69/4)/\sqrt{290}-101/100>q\).
They therefore supply the pure compact seeds. As
\(\rho>(69/4)/(173/10)\), the intervals \([69/4,173/10]\rho^{-n}\)
cover \([69/4,\infty)\). Apply the ball implication on each interval.
It proves exact exterior confinement, including at arbitrarily large
physical radius. Strict winners describe the original labels up to null sets.

For \(0<e\le10^{-7350}\), the explicit example in
[(UR5)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#explicit-input-and-example-for-gaussian-maximizers)
supplies the needed coarse distance for every actual balanced planar
maximizer. Thus this noise bound alone supplies the unbounded-domain part
of (R17) for a reference chosen by coarse alignment, with the angular
margin for a further gauge rotation. The bounded chart and its Taylor
inputs are still needed in the relative comparison.
