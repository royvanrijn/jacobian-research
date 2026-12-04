# Exact diagonal and radial variance for the aligned-arc comparison

The independently aligned-arc objective admits an exact diagonal
representation. One may discard angular variances at high polar degrees
while keeping the entire diagonal and the radial variance. This gives
a finite-dimensional priced comparison with no additive kernel tail.
The first numerical tests cover \(0.80,0.82,0.85\). The global sign of
the bound on this range remains open.

[Exact polar expansion](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac6-positive-polar-features-with-an-explicit-compatibility-hierarchy)
· [Earlier aligned-arc search and certified high-rate obstruction](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)

## Exact diagonal representation

Use \(t=|x|^2/2\), \(d=1-r^2\), \(d\nu(t)=e^{-t}dt\), and
\(\mu_n=\operatorname{Gamma}(1+n/2,d)\) with the second argument a scale.
Let \(b=(1,1,1)/3\) and \(p(t)\in\Delta_3\) with \(\int p\,d\nu=b\).
The centered-arc Fourier coefficients are \(a_{i,0}=p_i\) and
\(a_{i,m}=\sin(m\pi p_i)/(m\pi)\) for \(m\ne0\).
For \(n\ge0\), let \(m\) run over the integers \(|m|\le n\) of
the same parity as \(n\), and put
\[
 q_{n,m}=2^{-n}\binom{n}{(n-m)/2},\qquad
 b_n=\frac{d(2r)^n\Gamma(1+n/2)^2}{n!},\qquad
 \Phi_n(p)_{i,m}=\sqrt{q_{n,m}}a_{i,m}.
\]
The independently aligned stability is
\(\sum_n b_n|\mathbb E_{\mu_n}\Phi_n(p)|^2\).
Separate each square into its diagonal and its variance.
With \(x=r^2t/d\) the diagonal kernel at radius \(t\) is
\[
 \begin{split}
 K_x(c)&=e^{-x}\sum_{n\ge0}\frac{(2\sqrt{x})^n\Gamma(1+n/2)}{n!}c^n\\
       &=e^{-x}\int_0^\infty e^{-u+2\sqrt{xu}\,c}\,du\\
       &=e^{-x}+\sqrt{\pi x}\,c\,e^{-x(1-c^2)}
                            (1+\operatorname{erf}(\sqrt{x}c)).
 \end{split}                                                     \tag{DV1}
\]
Indeed \(\sum_m q_{n,m}e^{im\theta}=\cos^n\theta\), and
\(b_n\,d\mu_n/d\nu=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\).
The radial integral follows by expanding the exponential and completing
the square. The final kernel is the density relative to uniform of the
angular coordinate of \(N((\sqrt{2x},0),I_2)\). The pointwise series is
absolutely integrable in the angular coordinate for fixed \(x\).
Integration over \(t\) can be taken termwise on the Fourier squares,
which are nonnegative. Put
\[
 j_x(p)=2\int_0^p (p-u)K_x(\cos(2\pi u))\,du,\qquad
 g_x(p)=\sum_i j_x(p_i)-3j_x(1/3).
\]
Thus the gain \(X_r\) over the constant widths satisfies
\[
       X_r(p)=\int g_x(p(t))\,d\nu(t)-
                   \sum_{n\ge0}b_n\operatorname{Var}_{\mu_n}(\Phi_n(p)).
                                                                    \tag{DV2}
\]
Here the variance of a vector is its expected squared distance to its
mean, and the constant simplex profile has zero variance.

## Why the radial variance must stay

Discarding all variances past \(n=N\) in (DV2) gives a positive upper
bound on some balanced width profiles for every finite \(N\) and every
fixed \(0<r<1\). For \(T>\log 3\), put \(a=e^{-T}\) and let \(p\) be
\((1,0,0)\) on \(t\ge T\) and
\(b-a((1,0,0)-b)/(1-a)\) below \(T\). The widths are exactly balanced.
Since \(j_x''\ge0\), the diagonal gain below \(T\) is nonnegative.
On the tail \(g_x=3\mathbb E\min(D,1/3)\), where \(D\) is circular
distance to angle zero in turns under \(K_x\). This follows by computing
the self-overlap of one arc after an angular shift. On a Gaussian event
of fixed positive probability, with \(|Z_1|\le1\) and
\(1\le |Z_2|\le2\), the circular distance of
\((\sqrt{2x},0)+Z\) is bounded below by \(c/\sqrt x\) for \(x\)
large enough. The diagonal gain on \(T\le t\le T+1\) alone
is at least \(c_r e^{-T}/\sqrt{T+1}\) for all sufficiently large \(T\).
For each fixed \(n\), the feature is constant on each of the two regions,
so its variance is bounded by a constant times \(\mu_n([T,\infty))\).
This is \(O_{r,n}(T^{n/2}e^{-T/d})\). Thus the finite variance bound
has positive gain for all sufficiently large \(T\).

Keep the entire zero harmonic instead. For \(z=p-b\), denote its
contribution to the variance sum by \(V_0\). Since the degree \(2j\)
coefficient at harmonic zero equals \(d r^{2j}\), its diagonal sums
to \(\|z\|_{L^2(\nu)}^2\). Its pairing sums to the radial
Ornstein–Uhlenbeck pairing, by angular integration of the Mehler kernel.
Equivalently, on the orthonormal Laguerre basis \(L_j(t)\) it is
\[
 V_0=\|z\|_{L^2(\nu)}^2-\sum_{j\ge1}r^{2j}
                         \left|\int L_jz\,d\nu\right|^2 .
                                                                    \tag{DV3}
\]
The \(j=0\) mode is removed by balance, and \(L_j(|x|^2/2)\) is a radial
Gaussian Hermite polynomial of degree \(2j\). In particular
\(V_0\ge(1-r^2)\|z\|_{L^2(\nu)}^2\).

The retained variance controls the exact diagonal uniformly in the
far tail. For \(x\ge100\),
\[
                         g_x(p)\le\tfrac14|p-b|^2.                  \tag{DV4}
\]
To see this, fix a single width \(u\). If \(1/20\le u\le19/20\),
the Taylor remainder of \(j_x\) at \(1/3\) is at most
\(K_x(\cos(\pi/10))(u-1/3)^2\).
For \(x\ge100\), (DV1) bounds that coefficient by
\(e^{-x}+2\sqrt{\pi x}\,e^{-9x/100}<1/4\), using
\(\sin^2(\pi/10)>9/100\) and monotonicity of the displayed bound.
Otherwise \(|u-1/3|\ge17/60\). Use
\(u-\mathbb E D\le j_x(u)\le u\) and
\(j'_x(1/3)=1-\Pr(D>1/3)\) to bound the same remainder by
\(\mathbb E D+|u-1/3|\Pr(D>1/3)\).
For \(Z_1\ge-\sqrt{2x}/2\) one has \(D\le |Z_2|/(\pi\sqrt{2x})\)
and \(D\le1/4\), since the first coordinate of the displaced vector is
positive. On its complement \(D\le1/2\). Thus
\(\mathbb E D\le1/(\pi\sqrt{\pi x})+\tfrac12e^{-x/4}<0.019\) and
\(\Pr(D>1/3)\le e^{-x/4}\). The second Taylor coefficient is at most
\((60/17)^2(0.019)+(60/17)e^{-25}<1/4\). Sum over the three
widths, whose linear terms cancel, to obtain (DV4).
For \(r\le17/20\) this diagonal is strictly below the radial gap
\(1-r^2\). In particular every nonzero balanced width perturbation
supported entirely on \(r^2t/d\ge100\) has strictly negative \(X_r\).
For general profiles (DV4) still bounds the integrand in that region.

## Finite priced comparison with an origin-sensitive remainder

Let \(w(t)=\min(\sqrt t,1)\). For \(J\ge0\),
\[
 \sum_{j>J}r^{2j}\left|\int L_j z\,d\nu\right|^2
       \le \epsilon_J(r)\int w|z|^2\,d\nu,\qquad
 \epsilon_J(r)=r^{2J+2}\left(1+\frac1{1-r^2}\right).                 \tag{DV5}
\]
In fact the radial tail operator \(K\) has eigenvalues \(r^{2j}\) for
\(j>J\) and zero otherwise. Split \(K^{1/2}w^{-1}K^{1/2}\) as
\(K+K^{1/2}(w^{-1}-1)K^{1/2}\) as quadratic forms.
The nonnegative second term has trace at most
\(\sum_{j>J}r^{2j}\), since
\[
 \int (w^{-1}-1)L_j(t)^2\,d\nu(t)\le
                            \int_0^1(t^{-1/2}-1)\,dt=1.
\]
Use \(|e^{-t/2}L_j(t)|\le1\), which follows by extracting equal
Hermite coefficients from the Gaussian exponential generating function.
More explicitly, for \(Z\sim N(0,1)\), the generating function with
factors \(e^{uZ-u^2/2}\), \(e^{vZ-v^2/2}\), and \(e^{i\sqrt t\,Z}\)
equals \(e^{-t/2}e^{uv+i\sqrt t(u+v)}\). Its \(u^jv^j\) coefficient
times \(j!\) is both \(e^{-t/2}L_j(t)\) and the characteristic function
integral of \(H_j(Z)^2/j!\), of modulus at most one.
The bound on \(K^{1/2}w^{-1}K^{1/2}\) extends to the indicated
weighted operator by density, proving (DV5).

Write \(\Phi_n^+(p)\) for \(\Phi_n(p)\) with harmonic zero omitted
and let \(\Psi_n=\Phi_n^+(p)-\Phi_n^+(b)\).
Combining (DV2), (DV3) and (DV5) gives, for any \(J,N\),
\[
 \begin{split}
 X_r(p)\ \le\ &
 \int\left[g_x(p)-(1-\epsilon_J(r)w)|z|^2
                 -\sum_{n=1}^{N}b_n\frac{d\mu_n}{d\nu}|\Psi_n|^2\right]d\nu\\
 &+\sum_{j=1}^J r^{2j}\left|\int L_j z\,d\nu\right|^2
                 +\sum_{n=1}^{N}b_n\left|\int\Psi_n\,d\mu_n\right|^2 .
 \end{split}                                                       \tag{DV6}
\]
All positive terms are squares of finitely many means of the same
profile. The local term retains the exact diagonal and the negative
feature terms. Fixed prices for those means or directed secants reduce
their envelope to a pointwise optimization on the mass triangle.
Keeping \(w(t)\) in the radial tail is important: a constant
coefficient here creates a false positive curvature near \(t=0\).
For a proposed rate band one may bound \(\epsilon_J\) at its upper
endpoint, retaining directed enclosures of the remaining entries on
the band.

In particular let \(H_r(t,p)\) be the integrand in (DV6), and let
\(F_r(t,p)\) concatenate \(r^jL_j z\) and
\(\sqrt{b_n}(d\mu_n/d\nu)\Psi_n\) in the two finite lists.
For a target distant region \(\int w|z|^2\,d\nu\ge\eta\), a sufficient
strict comparison is to establish, for every \(v\) in a bounded ball
containing all feasible \(\int F_r\,d\nu\), a negative upper bound
\[
 -|v|^2-\lambda\eta+
 \int\max_{p\in\Delta_3}
       [H_r(t,p)+2v\cdot F_r(t,p)-\xi\cdot z+\lambda w|z|^2]\,d\nu
 <0
 \qquad(\lambda\ge0).                                             \tag{DV8}
\]
The trial prices \((\xi,\lambda)\) can depend on the neighborhood of
\(v\). The ball is finite since the widths and each angular feature
are bounded and the probes are integrable. For the actual moments
\(v=\int F_r\,d\nu\), the first two feature terms recover the square
in (DV6). The balance price integrates to zero and the distance
price adds a nonnegative amount. Thus (DV8) needs no multiplier
existence hypothesis. The previously proved small-profile comparison
handles the local region qualitatively. In fact if
\(\int w|z|^2\,d\nu\le\eta\le1\), splitting at \(t=\eta^{2/3}\)
and using \(|z|^2\le2/3\) gives
\(\int |z|^2\,d\nu\le(5/3)\eta^{2/3}\).
A directed proof still needs an explicit size and a cover of the
distant moment region. Neither follows from negative mesh curvature.


## Every angular diagonal degree favors equal widths

For \(n\ge1\), subtract the constant Fourier mode from \(\cos^n(2\pi u)\).
Let \(J_n(p)\) be its arc self-pairing as a function of width \(p\),
so \(J_n''(p)=2(\cos^n(2\pi p)-q_{n,0})\), with \(q_{n,0}=0\) for
odd \(n\) and \(J_n(0)=J'_n(0)=0\).
Then
\[
             \sum_i J_n(p_i)\le3J_n(1/3).                         \tag{DV7}
\]
For odd \(n\) equality requires equal widths. For even positive \(n\)
equality also allows permutations of \((2/3,1/6,1/6)\).

For odd \(n\), \(J_n\) is strictly concave on \([1/4,3/4]\).
Its derivative is positive on \((0,1/2)\), negative on \((1/2,1)\),
and \(J'_n(p)=J'_n(1/2-p)\) on \([0,1/2]\), by antisymmetry of
\(\cos^n(2\pi p)\) about \(p=1/4\). If two widths are below \(1/4\),
transfer from the width above \(1/2\) until one small width reaches
\(1/4\), which strictly improves the sum. If exactly one width
\(p\) is below \(1/4\), equalize the other two by concavity.
Increasing \(p\) toward \(1/4\) and maintaining the equal pair
gives rate \(J'_n(p)-J'_n((1-p)/2)>0\) for \(0<p<1/4\),
by reflection and strict decrease on \([1/4,1/2]\).
With no width below \(1/4\), strict concavity gives equal widths.

For \(n=2j>0\), rescale the width argument by two. The rescaled kernel
before subtracting its mean is \(K(v)=\cos^{2j}(\pi v)\), periodic of
period one. The new centered self primitive \(J\), normalized by
\(J(0)=J'(0)=0\), is periodic and satisfies \(J(1-p)=J(p)\).
Indeed the centered kernel is symmetric about \(1/2\) and has integral
zero, so its double integral and first derivative close over the period.
The kernel decreases on \([0,1/2]\) and its value at \(1/4\) is at
most its mean, by Jensen applied to \(\cos^2(\pi v)\). Thus \(J\) has
the same derivative signs and strict concavity on \([1/4,3/4]\)
as in the odd case. Also \(K(v)+K(1/2-v)\) is nonincreasing on
\([0,1/4]\): it is the sum of the \(j\)th powers of
\(\cos^2(\pi v)\) and \(1-\cos^2(\pi v)\), and the first decreases
from one to \(1/2\). Its mean on \([0,1/4]\) is twice the mean of \(K\).
Therefore the integral of the centered sum on \([0,p]\) is nonnegative,
so \(J'(p)\ge J'(1/2-p)\) for \(0\le p\le1/4\).
The three-width argument for the odd case also applies to \(J\).
For the original widths, apply it to the fractional parts of \(2p_i\)
if their sum is one and to their complements if their sum is two.
If the sum is zero then all three terms vanish. These cases prove
(DV7), including the equality lists.

In particular \(g_x(p)\le |p-b|^2\) by summing (DV7) against the
nonnegative diagonal radial coefficients in (DV1).
One may drop any set of angular diagonal degrees along with their
angular variances and still give an upper bound once the full zero
harmonic is separated. Keeping the exact diagonal in (DV6) is
stronger. In the 35-annulus pilot, dropping the angular diagonal
beyond degree eight made the balanced quadratic test positive at
all three target rates.

## Numerical controls for the direct comparison

On a common finite survival-coordinate mesh, the full radial variance
with just the first eight positive polar degrees of nonzero angular
variance removed the positive trial values of the finite-variance
model. The diagonal in this pilot was evaluated by the same
positive expansion with a rigorous absolute truncation formula and
floating-point kernel integrals.

| \(r\) | Best tested gain with only \(n\le8\) variances | Best tested gain with full radial variance and \(n\le8\) angular variances |
|---:|---:|---:|
| 0.80 | \(+4.31\cdot10^{-4}\) | \(0\) |
| 0.82 | \(+5.46\cdot10^{-4}\) | \(0\) |
| 0.85 | \(+5.71\cdot10^{-4}\) | \(0\) |

The comparison includes the constant profile in both columns.
It used a Hessian-direction start and two pure-tail starts optimized
over all mesh widths with the ordinary balance constraints. Four
additional fixed pure-tail controls were evaluated. Several solves
reached the iteration limit. The second column reports an upper-envelope
value at a trial, and the third records the best upper-envelope value
found in the matched finite search. These runs do not bound the
supremum in either model.

A separate balance-exact 35-annulus pilot found negative balanced
quadratic curvature for the weighted model with \(J=12,N=8\) at
each of these rates. The corresponding unweighted Laguerre truncation
gave positive curvature at \(0.80\). The weighted decrease is not
a global certificate. For the next directed test, a single set of
moments in (DV6) should bound all remaining widths at \(0.80\),
followed by a connected band replay with verified correlation
dependence. The aligned-arc obstruction at \(0.9613\) still requires
actual angular compatibility to reach the near-one theorem.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/scan_three_cell_diagonal_variance.py --receipt /dev/shm/pis-diagonal-variance.json

[Floating-point pilot](scan_three_cell_diagonal_variance.py)
· [Retained numerical trials](three_cell_diagonal_variance_trials.json.xz)
