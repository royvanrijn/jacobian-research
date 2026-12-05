# A directed repair of the local covariance obstruction

Pairwise quantile covariance constraints and ordinary covariance
row balance remove a strengthened version of the
[local phase covariance obstruction](THREE_CELL_LOCAL_PHASE_COVARIANCE_OBSTRUCTION.md).
At \(r=.95\) the strengthened fake completion has AP7 spectator
probe \(b>.13139\). Each expected angular mixing statistic
exceeds \(.008\), so it passes the previously known individual
\(.0072\) bounds as well as the total radial mixing lower bound.
It also passes all three exact individual stability floors.
The repair is robust over an integrated Wasserstein neighborhood
of its radiuswise spectator width laws.

## A strengthened local covariance witness

Use the same construction as the local covariance obstruction
with new rational balanced reference widths \(q(t)\) and
fake radial fluctuation \(w(t)\). Their values are fixed
on 48 equal Gaussian radial mass panels.
Thus
\(\int q\,d\nu=1/3\), \(\int w\,d\nu=0\),
\(0<q<1\), and \(w^2\le q(1-q)\) exactly.
Set \(\theta=w^2/[q(1-q)]\). The three local width states are
\[
 P_0=(1/2,1/2,0),\qquad P_1=(0,0,1),\qquad
 Q=((1-q)/2,(1-q)/2,q).
\]
Their local probabilities are
\(\theta(1-q),\theta q,1-\theta\), respectively.
The expected spectator angular norm squared is
\[
 \delta_*=\int (q(1-q)-w^2)\,d\nu
          >.0080096 .
\]
The two other labels each have expected angular norm squared
\(\int [(1-q)(1+q)-w^2]/4\,d\nu\) by their affine
dependence on the spectator width. In particular all three pass
the current individual impurity floor at \(.95\).
Applying the local covariance completion of the previous result
gives the three pseudo-label excess floors above
\(.1727512,.1727512,.1660007\), all exceeding the required threshold
\(d(.95)<.1657156\). The completed total still falls more
than \(.00658\) short of the simplex. Thus admitting this fake
does not by itself show that the full global stability test fails.

The remainder of this result repairs this construction and a
neighborhood of its local spectator width laws. Those laws have
atoms \(0,q(t),1\) and the displayed probabilities.
They have mean \(q\) and variance \(w^2\).

## Exact pairwise covariance bounds and the continuum dual

For a measurable common random width profile \(P(t)\in[0,1]\)
that is balanced almost surely, write \(m(t)=\mathbb E P(t)\) and
\(C(t,s)=\operatorname{Cov}(P(t),P(s))\).
Fubini and exact ordinary balance give
\(\int C(t,s)\,d\nu(s)=0\) for almost every \(t\).
Let \(F_t^{-1}(z)\) denote the generalized quantile of the local
law of \(P(t)\). For \(0<z<1\), the two rearranged covariance
bounds are
\[
 U(t,s)=\int_0^1 F_t^{-1}(z)F_s^{-1}(z)\,dz-m(t)m(s),\qquad
 L(t,s)=\int_0^1 F_t^{-1}(z)F_s^{-1}(1-z)\,dz-m(t)m(s).
 \tag{FC1}
\]
Every coupling obeys \(L\le C\le U\).
For bounded nonnegative variables this follows by writing
\(\mathbb E XY=\int_0^1\int_0^1
 \Pr(X>a,Y>b)\,da\,db\) and using the upper and lower
Fréchet bounds for the intersection. The increasing and decreasing
quantile couplings attain the respective bounds simultaneously
at all thresholds. For the reference law the quantities in
(FC1) are exactly computable rational numbers on every pair
of panels. The coherent rank-one completion \(w(t)w(s)\) violates
both sides of these intervals on specified panel pairs by more
than .1146.

Let \(K_r(t,s)\) be the radial Mehler density in \(d\nu(t)d\nu(s)\).
For any bounded real row price \(A(t)\), put
\[
 B_r(t,s)=K_r(t,s)-A(t)-A(s).
\]
Covariance row balance implies the pressure leaves its radial
energy unchanged. Thus
\[
 \iint K_r C\,d\nu d\nu
 \le \iint \max\{ B_r L, B_r U\}\,d\nu d\nu .             \tag{FC2}
\]
This test does not assume that the true covariance is constant
within a pair of panels. The rational step row prices used in
the replay were suggested by a finite panel linear program,
but no accuracy of that numerical optimizer is needed for
(FC2).

To integrate the exact dual bound, write
\(d=1-r^2,\ k=r^2/d\),
\[
 K_r(t,s)=d^{-1}e^{-k(t+s)} I_0(2r\sqrt{ts}/d).
\]
On a box in \(t,s\), positive monotonicity of \(I_0\) and the
exponential factors give a directed range \([\ell,u]\) for
\(K_r\). There \(L,U\) and \(a=A(t)+A(s)\) are constant.
The quantity to integrate is
\[
 L(K_r-a)+(U-L)(K_r-a)_+.
\]
If the range straddles \(a\), the convex function
\(x\mapsto(x-a)_+\) is bounded above by its secant
\((u-a)(x-\ell)/(u-\ell)\) on that range. On boxes where
the sign is fixed, it is exactly affine. Refinement is therefore
needed only at the clipping boundary. The checker integrates
the resulting affine function of \(K_r\) on each box.
For any radial intervals \(E,F\), the kernel integral is
\[
 \iint_{E\times F}K_r\,d\nu d\nu
   =d\sum_{n\ge0} r^{2n}\,
            \operatorname{Gamma}(n+1,d)(E)\,
            \operatorname{Gamma}(n+1,d)(F).
\]
The integrated kernel comes from this positive series truncated
at 250. Since every coefficient of \(K_r\) in the affine
upper bound lies in \([-1/4,1/4]\), the global high-degree
tail costs at most \(r^{502}/4\). The region where at least
one of \(t,s\) exceeds 10 has both product and kernel mass
at most \(2e^{-10}\), by the Markov row identity.
Its contribution to (FC2) is bounded correspondingly.

At \(r=.95\), the directed coherent radial covariance cap is
\[
 \iint K_rC\,d\nu d\nu < .08177336,
\]
while the original fake \(ww^{\mathsf T}\) contributes more than
.10994850. Thus imposing scalar pairwise coherence with radial
row balance forces a radial covariance loss greater than
.02817514 for this local law.

## Stability of the repair under changes in the laws

Let \(\mu_t^*\) be the reference local spectator law and let
\(\mu_t\) be any candidate local laws realized by a common
almost surely balanced random profile. Write
\[
 \varepsilon=\int W_1(\mu_t,\mu_t^*)\,d\nu(t).
\]
Allow any angular covariance compatible with these widths.
The change of either centered quantile covariance endpoint in
(FC1) is at most \(W_1(\mu_t,\mu_t^*)+W_1(\mu_s,\mu_s^*)\).
To see this, vary the first marginal with the second fixed.
Because the centered second quantile has mean zero and absolute
value at most one, the change in covariance is bounded by the
\(L^1(0,1)\) distance of the first quantiles. Then vary the
second marginal and apply the same bound. The decreasing coupling
uses the same estimate after reversing its quantile argument.
Thus relative to the reference right side of (FC2), nearby
laws cost at most
\[
 2(1+\|A\|_\infty+\|A\|_1)\varepsilon .
\]
Here the kernel has row one and
\(\int|A(t)+A(s)|\,d\nu(s)\le \|A\|_\infty+\|A\|_1\).
This permits the whole coherent covariance to change, not just
the radial covariance of one fixed completion.

The radial mean stability also changes by at most
\(\varepsilon\), since the mean profiles have the same ordinary
mass and their two Markov-smoothed scores sum to a number
in \([0,2]\). Finally the nonradial contribution is at most
\(r\int\mathbb E[P(t)(1-P(t))]\,d\nu(t)\) by the angular
Parseval identity and the nonconstant OU spectral bound.
The function \(p(1-p)\) is 1-Lipschitz. Thus all label excess
bounds are stable under the law perturbation with total coefficient
\[
 1+r+2(1+\|A\|_\infty+\|A\|_1).
\]
The directed cap for the reference law itself is below .14266323
at \(.95\), and the cap for every coherent law in the
\(\varepsilon\le.003\) neighborhood is below .16443964.
This is strictly below the required label floor \(d(.95)>.16563\).
No assumption on the other two labels is made.

The same reference law and row prices give a uniform aperture
\(\varepsilon\le.0015\) for \(r\in[.88,.9725]\).
For each slab, the checker bounds the coherent single-label
stability at its right endpoint using (FC2). Stability of
any fixed width profile's aligned arc is nondecreasing in
\(r>0\), and the same holds after averaging over a coherent
random profile. The required threshold \(d(r)\) is increasing.
Thus an upper bound at the right endpoint and a lower bound
on \(d\) at the left endpoint certify the full slab. The
fixed row prices are reused throughout. The seven adjoining
slabs end at
\(.92,.94,.95,.96,.965,.97,.9725\), and they retain
strict margins in every case.

The exclusion is a neighborhood of local width laws.
It applies to common balanced random width profiles and to
positive semidefinite covariance completions with the same
Fréchet and radial row constraints. Monotonicity on a slab
for such a completion follows by the nonnegative radial
Hermite weights for its covariance. The neighborhood is
only part of the AP7 projection fiber through the reference law.

## A concave cap depending only on the radial means

The same row prices can discard dependence on the detailed local laws.
For arbitrary \([0,1]\)-valued widths \(X,Y\) with means \(x,y\),
one has
\[
  (x+y-1)_+\le \mathbb E[XY]\le \min(x,y).
\]
The lower bound follows from \((1-X)(1-Y)\ge0\), and the
upper bound follows from \(XY\le X,Y\). These are the exact
bounds if both marginals are Bernoulli.

As before let \(m(t)\) be the mean spectator width of a coherent
almost surely balanced random profile. Write \(B=K_r-A(t)-A(s)\)
and \(B_-=\max(0,-B)\). Combining the radial mean energy and
the covariance energy, the mean-product terms cancel, leaving
\[
 \mathbb E\langle P,K_r P\rangle
 \le \mathcal L_A(m):=
 \frac23\int A m\,d\nu
 +\iint \left[
       B_+\min(m(t),m(s))
       -B_-(m(t)+m(s)-1)_+
       \right]d\nu(t)d\nu(s).                               \tag{FC3}
\]
Indeed the cancellation leaves
\(\iint(A(t)+A(s))m(t)m(s)\,d\nu(t)d\nu(s)=\frac23\int A m\,d\nu\).
At fixed row prices, (FC3) is a globally concave functional of the
mean width. It is exact enough here even with no other data on
the local marginals. Adding \(r\delta\), where
\(\delta=\int \mathbb E[P(1-P)]\,d\nu\), bounds the full
one-label aligned stability from above.

The same range clipping checker can evaluate
\(\mathcal L_A(q)-1/9\) at the reference mean \(q\) using the
Bernoulli Fréchet endpoints in place of (FC1).
Both \(\min(x,y)\) and \((x+y-1)_+\) are 1-Lipschitz in
each coordinate. Thus for \(\varepsilon=\|m-q\|_1\) the
radial bound can increase by at most
\[
 \left(\frac23\|A\|_\infty+
             2(1+\|A\|_\infty+\|A\|_1)\right)\varepsilon .
\]
This follows by integrating the pointwise Lipschitz bound against
\(|B|\), then using the row identity. No Wasserstein constraint
on the local laws remains.

At \(.95\), the directed cap on the full aligned spectator excess is
below \(.16466674\) whenever \(\|m-q\|_1\le.002\) and
\(\delta\le.018\). It therefore contradicts the required
\(.16563\) label floor. For the larger rate interval
\([.88,.97]\), the aperture \(\|m-q\|_1\le.001\) and
\(\delta\le.012\) suffice. The same row prices and the
first six adjoining slabs used for the law bounds give the
directed continuum replay.

There is also a linear pricing form for any reference mean \(q\).
For each pair \(t,s\), choose \(\omega(t,s)\) in \([0,1]\)
with \(\omega(t,s)+\omega(s,t)=1\) so that
\(\min(q(t),q(s))=\omega(t,s)q(t)+\omega(s,t)q(s)\).
Choose symmetric \(\eta(t,s)\in[0,1]\) equal to one for
\(q(t)+q(s)>1\) and zero for \(q(t)+q(s)<1\).
Then
\[
 \min(m(t),m(s))\le\omega(t,s)m(t)+\omega(s,t)m(s),\qquad
 (m(t)+m(s)-1)_+\ge\eta(t,s)(m(t)+m(s)-1).
\]
Substitution in (FC3) gives an affine upper bound of
\(\mathcal L_A\), exact at \(q\). In particular its radial
linear coefficient is
\[
 \frac23 A(t)
  +2\int \left[
          B_+(t,s)\omega(t,s)-B_-(t,s)\eta(t,s)
          \right]\,d\nu(s),
\]
and its constant term is
\(\iint B_-(t,s)\eta(t,s)\,d\nu(t)d\nu(s)\).
This gives a direct one-label radial pressure from actual
pairwise width constraints. It can be added as a
label price in a shared triangle comparison without
optimizing unknown pairwise covariance parameters.

[Coherence checker](check_three_cell_frechet_width_coherence.py)
· [Local covariance checker](check_three_cell_frechet_mixing_obstruction.py)
· [Local laws](three_cell_frechet_local_width_laws.json)
· [Row prices](three_cell_frechet_row_prices.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_frechet_mixing_obstruction.py
    .venv/bin/python -B research/plurality-stability/check_three_cell_frechet_width_coherence.py --band
    .venv/bin/python -B research/plurality-stability/check_three_cell_frechet_width_coherence.py --mean --band
