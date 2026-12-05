# Sharp difference cost for two aligned triples of arcs

Let \(p,q\in\Delta_3\) be widths of two triples of centered arcs.
For a positive von Mises parameter \(a\), let \(L_a(p_i,q_i)\)
denote the pairing of the two arcs under the angular kernel
\(e^{a\cos\theta}/I_0(a)\). Write \(b=(1/3,1/3,1/3)\) and
\(h=(0,1/2,1/2)\). Define
\[
 S_a(w)=\sum_i L_a(w_i,w_i),\qquad
 d_a=6\big(S_a(h)-S_a(b)\big),\qquad
 \xi_a=4S_a(h)-3S_a(b)-1 .
\]
Then \(\xi_a>0\), and
\[
 \sum_i L_a(p_i,q_i)-S_a(b)
 \le \frac{d_a}{2}\big(|p-b|^2+|q-b|^2\big)
           -\frac{1+\xi_a}{2}|p-q|^2 .                         \tag{AP1}
\]
The coefficient \(\xi_a\) is sharp for this diagonal coefficient,
by taking two distinct pure widths. The estimate applies to all
widths, including pure radial profiles.

[Sharp diagonal comparison](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
· [Heilman, aligned-arc formula and a different joint bound, Appendix A](https://arxiv.org/html/2608.00333v1#A1)

## Separate the midpoint and the difference

Set \(r_a(u)=e^{a\cos(\pi u)}/I_0(a)\) and
\(F_a(v)=\int_0^{|v|}(|v|-u)r_a(u)\,du\). The exact arc kernel
has the representation
\[
 L_a(p_i,q_i)=\frac{F_a(p_i+q_i)-F_a(p_i-q_i)}2 .
\]
Indeed the mixed derivative is
\((r_a(p_i+q_i)+r_a(p_i-q_i))/2\), and the pairing vanishes
if either width is zero. Set \(s=(p+q)/2\) and \(\delta=p-q\).
Then
\[
 \sum_i L_a(p_i,q_i)=S_a(s)-\frac12\sum_i F_a(\delta_i).
\]
The sharp diagonal inequality (SD1) for the kernel \(e^{a\cos\theta}\)
gives \(S_a(s)-S_a(b)\le d_a|s-b|^2\).
On \(0<v\le1\), the ratio
\(F_a(v)/v^2=\int_0^1(1-u)r_a(uv)\,du\)
is decreasing. Since \(F_a(1)=S_a(h)\),
\(\sum_i F_a(\delta_i)\ge S_a(h)|\delta|^2\).
Using
\(|s-b|^2=(|p-b|^2+|q-b|^2)/2-|\delta|^2/4\)
gives (AP1). At two distinct pure widths, the midpoint is a
permutation of \(h\) and each difference is zero or has modulus
one. Both underlying comparisons attain equality.

For the sign, the normalization gives \(\int_0^1 r_a(u)\,du=1\).
Thus
\[
 \xi_a
  =\int_0^{2/3}\frac{u}{2}r_a(u)\,du
      +\int_{2/3}^1(3-4u)r_a(u)\,du .
\]
The piecewise coefficient has mean zero and changes sign from
positive to negative at \(3/4\). Strict decrease of \(r_a\)
gives the claimed sign.

## Exact reserves and the first quartic term

The losses discarded in (AP1) are exactly
\[
 d_a|s-b|^2-S_a(s)+S_a(b)
  +\frac12\sum_i\big(F_a(\delta_i)-F_a(1)\delta_i^2\big).
 \tag{AP2}
\]
Both parts are nonnegative. For \(a>0\) simultaneous equality
in (AP2) occurs at \(p=q=b\), at \(p=q\) equal to a permutation
of \(h\), or at two distinct pure widths. This follows from
the strict sharp diagonal comparison and strict decrease of
\(F_a(v)/v^2\).

Let \(g_a(x)=F_a(\sqrt{x})/x\), extended at \(x=0\).
The function \(g_a\) is convex and decreasing on \([0,1]\).
One proof differentiates \(\cos(\pi\sqrt{x})\) twice.
Its second derivative is positive by
\(\sin u-u\cos u=\int_0^u v\sin v\,dv\) for \(0<u\le\pi\).
Apply convexity of the exponential and integrate against
\(1-u\) in the formula for \(F_a(v)/v^2\).
Since \(F_a'(1)=1\), the supporting tangent at \(x=1\) gives
\[
 F_a(v)\ge v^2\left[S_a(h)+\sigma_a(1-v^2)\right],
 \qquad \sigma_a=S_a(h)-1/2>0 .                               \tag{AP3}
\]
In the label plane \(\sum_i\delta_i=0\) implies
\(\sum_i\delta_i^4=|\delta|^4/2\). Consequently the second part
of (AP2) is at least
\[
 \frac{\sigma_a}{2}|\delta|^2(1-|\delta|^2/2).
\]
The coefficient \(\sigma_a\) is exact in the limit \(|v|\uparrow1\)
in (AP3). It tends to \(1/2\) as \(a\to\infty\), since the
angular displacement concentrates at zero. In particular
this nonlinear reserve retains angular information at large \(a\).

Further terms are available with nonnegative coefficients.
For every \(j\ge1\),
\[
 (-1)^j\frac{d^j}{dx^j}\cos(\pi\sqrt{x})
   =\frac{\pi^{2j}}{2^{2j-1}(j-1)!}
       \int_0^1(1-u^2)^{j-1}\cos(\pi\sqrt{x}\,u)\,du \ \ge0
       \qquad (0\le x\le1).
\]
The formula follows by differentiating the \(j=1\) identity
and reversing the order of the two integrations. For positivity,
integrate the decreasing weight against the cosine using its
nonnegative sine primitive. Composing with \(e^{a\,\cdot}\)
preserves the alternating derivative signs, and positive averaging
gives the same signs for \(g_a\).
Taylor's formula at \(1\) thus gives a lower polynomial in
\(1-x\) at every degree. For example, the next coefficient of
\(F_a(v)/v^2\) is \(g_a''(1)/2=S_a(h)-5/8+r_a(1)/8\).
These terms replace part of the exact paired reserve.
They do not give independent deductions from the same angular loss.

## Radial kernels

Write \(d=1-r^2\), \(W=d^{-1}e^{-r^2(t+s)/d}\),
\(a=2r\sqrt{ts}/d\), and \(d\nu(t)=e^{-t}dt\).
The original radial kernel is \(K_0=W I_0(a)\).
Integrating (AP1) gives a new homogeneous comparison
\[
 X_r(p)\le \sum_i\langle z_i,(K_0+K_\xi)z_i\rangle_\nu
                  -\int (D_*+R_\xi)|z|^2\,d\nu,\qquad
 K_\xi=W I_0(a)\xi_a,\quad
 R_\xi(t)=\int K_\xi(t,s)\,d\nu(s).
 \tag{AP4}
\]
Here \(D_*(t)\) denotes the original sharp row at correlation \(r\),
and \(z=p-b\). The first term on the right includes \(K_0\)
in full. In a polar-power expansion its \(n=0\) term averages
against \(\operatorname{Gamma}(1,d)\), so ordinary balance
alone cannot remove that term. In an ordinary Laguerre
expansion of \(K_0\), the constant mode does vanish by balance.

The exact extra row for (AP3) has nonnegative angular coefficients
\[
 I_0(a)\sigma_a=\frac4{\pi^2}\sum_{\substack{m\ge1\\m\ {\rm odd}}}
                       \frac{I_m(a)}{m^2}.
\]
It gives a positive mixture of the same gamma pair measures as the
original polar expansion, with the quartic profile loss retained
under those measures. On profiles satisfying \(p_i(t)\le M<1\)
everywhere, it also dominates an additional radial Dirichlet form
with kernel \((1-M^2)WI_0(a)\sigma_a\). The exact reserves in
(AP2) are available even when no pointwise cap is known.


## A midpoint reserve from an angular tangent

Fix \(0<\mu\le1/4\) and \(c_0=\cos(2\pi\mu)\).
For a nondecreasing convex angular kernel \(k(c)\), use the
kernel \(k\) on \(c\le c_0\) and its tangent at \(c_0\) on
\(c\ge c_0\), denoted by \(k_{\mathrm{tr}}\).
It is nondecreasing and convex. The remainder is
\[
 R(c)=
 \begin{cases}
 0,&c<c_0,\\
 k(c)-k(c_0)-k'(c_0)(c-c_0),&c\ge c_0 .
 \end{cases}
\]
It too is nondecreasing and convex. Hence (SD1) applies to both
pieces. In particular the midpoint reserve in (AP2) dominates
the reserve for \(R\) alone.

In the notation of (SD1), put \(c(u)=\cos(2\pi u)\).
The reserve for \(R\) equals
\[
 B(s)\,12\int_0^\mu u R(c(u))\,du
 -
 2\sum_i\int_0^\mu\big((u-s_i)_++(s_i+u-1)_+\big)R(c(u))\,du .
 \tag{AP5}
\]
Indeed \(G_\dagger(u)=u\) there, and for \(u\le \mu\le1/3\)
the displayed hinge sum is \(G_s(u)\).
When \(\min_i s_i\ge\mu\), both hinges vanish for every label.
Thus the midpoint reserve pays \(B(s)\) times the first coefficient
on every such pair, with zero as a lower bound on the other pairs.
The hinge cost itself is convex in \(s\). Replacing it by the
mean of its costs at \(p\) and \(q\) gives a separable width cost
for a priced comparison.

For \(k(c)=e^{ac}\) and \(c_0\ge0\), the first coefficient in
(AP5) has a power series in \(a\) whose coefficients are
\[
 \kappa_{n,\mu}=12\int_0^\mu u
 \big[c(u)^n-c_0^n-nc_0^{n-1}(c(u)-c_0)\big]\,du .
\]
They vanish for \(n=0,1\) and are positive for \(n\ge2\),
by convexity of \(c^n\) on \([0,1]\).
Thus the paired midpoint reserve on the indicated region
can be retained under the same positive gamma pair measures
used for the angular power expansion. When using the normalized
angular kernel in (AP2), divide the reserve by \(I_0(a)\).

The separate width costs admit an exact correction using
only threshold masses under each tilted law. For \(g_u(w)=(u-w)_+\)
and any two widths, its Jensen gap is
\[
 \frac{g_u(v)+g_u(w)}{2}-g_u((v+w)/2)
  =\frac12\min\{|v-u|,|w-u|\}\,1_{(v-u)(w-u)<0}.
\]
Thus for independent \(P,Q\) with the same tilted width law,
the expected gap equals
\(\int_0^\infty \Pr(P\le u-v)\Pr(P\ge u+v)\,dv\).
The upper hinge uses the complementary threshold \(1-u\).
Since each tangent remainder coefficient is pointwise
nonnegative, retaining selected threshold intervals gives
a directed lower correction to the separable cost in (AP5).
This can retain some radial width compatibility with only
one-label threshold masses.

## A balanced example requires the midpoint reserve

At \(r=.90\), take the rational width profile in the companion
input. It has exactly balanced quotas on 48 equal-mass panels.
In the exact midpoint–difference formula, bound the midpoint
by (SD1) and keep the **entire** difference \(F_a(\delta_i)\).
The resulting comparison upper bound is greater than \(.0015\)
for this profile. Its true aligned-arc gain is less than
\(-.012\). The certified midpoint deduction from (AP5) with
\(\mu=.13\), keeping only the pairs with \(\min s_i\ge\mu\), is
greater than \(.0024\). It makes the comparison strictly negative
for the supplied profile. The example establishes an obstruction
to the comparison that discards the midpoint reserve.

For the replay, let \(\mu_n=\operatorname{Gamma}(1+n/2,1-r^2)\).
The \(n\)th polar coefficient has weight
\(b_n=(1-r^2)(2r)^n\Gamma(1+n/2)^2/n!\), and the two radial
values are independent under \(\mu_n\otimes\mu_n\).
Write \(q_{n,m}^+\) for the cosine expansion of \(\cos^n\theta\),
including both signs for \(m>0\), and set
\[
 D_n=q_{n,0}^+
    +6\sum_{m\ge1}\frac{q_{n,m}^+}{(m\pi)^2}
       \left(2\,1_{m\ {\rm odd}}-\frac94\,1_{3\nmid m}\right).
\]
With \(Z=p-b\), the comparison using sharp midpoint and exact
difference has, before multiplication by \(b_n\), the summand
\[
 \frac{D_n}{2}(\mathbb E|Z|^2+|\mathbb E Z|^2)
  -\frac{q_{n,0}^+}{2}\operatorname{Var}(Z)
  -\frac12\sum_{m\ge1}\frac{q_{n,m}^+}{(m\pi)^2}
        \left(3-\sum_i|\mathbb E e^{im\pi p_i}|^2\right),
 \tag{AP6}
\]
where the expectations are under \(\mu_n\).
Thus the entire difference is expressible using nonnegative
variances, including the cosine together with the sine in each
angular mode. A finite comparison can retain those joint phases
and use (AP5) to add a negative midpoint term in the same bound.

The directed checker's tail for these signed series follows from
\(b_n\le(1-r^2)r^n(n+1)\) and an absolute bound of four on each
summand. For (AP6), \(|D_n|\le 1+6(9/4)/\pi^2\), the mean
midpoint norm is at most \(2/3\), and the absolute difference
contribution is at most \(1/2\) by integrating
\(|\cos^n|\le1\) twice. For actual gain use the nonnegative
cosine weights and \(|\sin|\le1\).
The tangent midpoint deduction can be truncated below without
a tail charge. Its coefficients are evaluated by integrating
the cosine polynomial against \(u\,du\) on \([0,\mu]\).
The positive gamma panel masses are evaluated with directed
half-integer survival values.

[Exact balanced widths](three_cell_aligned_pair_midpoint_obstruction.json)
· [Directed midpoint checker](check_three_cell_aligned_pair_midpoint.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_aligned_pair_midpoint.py


## Directed reduction to one radial probe

Set \(\mathscr W_r(t)=D_*(t)+R_\xi(t)\) in (AP4).
For each verified rate slab \([\ell,u]\), the right side of (AP4)
has an upper comparison of the form
\[
 X_r(p)\le
    \tau\left|\int \varphi(t)z(t)\,d\nu(t)\right|^2
       -(1-c)\int w_\ell(t)|z(t)|^2\,d\nu(t),
 \qquad c<1.                                                   \tag{AP7}
\]
Here \(w_\ell(t)>0\) for \(t>0\) and
\(\varphi\) is a single fixed function of the physical radial variable
throughout each slab. A different function is allowed on the next slab.
The moment is a vector in the two-dimensional centered label plane.
When it is zero, (AP7) excludes every nonconstant balanced width
profile without a pointwise width hypothesis.


The stored slabs form an adjoining cover of \([.88,.95]\).
The largest \(c\) in the cover is \(.999943341\).
The specific lower-rate receipts give more reserve.

| Rate range | Number of probes | Upper bound on \(c\) |
| --- | ---: | ---: |
| \([.88,.90]\) | 1 | .941426390 |
| \([.89,.90]\) | 1 | .913640987 |
| \(r=.90\) | 1 | .885783010 |

The moment term in (AP7) remains for profiles with nonzero
projection. The certificates reduce this sign problem to a single
radial probe with two label coordinates throughout the cover.

### The row and angular coefficients

The kernel in (AP4) has Fourier-mode expansion
\[
 K_0+K_\xi
 = K_0+\sum_{m\ge1}\frac{2w_m}{(m\pi)^2}W I_m(a),
 \qquad
 w_m=8\,1_{m\ {\rm odd}}-\frac{27}{4}1_{3\nmid m}.
\]
The odd coefficients are positive and the even coefficients are
nonpositive. This is obtained by expanding \(4S_a(h)-3S_a(b)-1\)
in arc Fourier coefficients.

For the row, the coefficient of \(|z|^2\) in the angular difference
estimate is \(1-d_a+\xi_a=3S_a(b)-2S_a(h)\). With angular distance
\(v\in[0,1/2]\) in turns, the corresponding fixed angular profile is
\[
 f(v)=
 \begin{cases}
 1-5v,& 0\le v\le1/3,\\
 -2+4v,& 1/3\le v\le1/2 .
 \end{cases}
\]
Indeed \(f(v)=3\sum_i |I_{b_i}\cap(I_{b_i}+v)|
-2\sum_i|I_{h_i}\cap(I_{h_i}+v)|\) for centered arcs.
As in (SD2), the Gaussian row is
\(\mathscr W_r(t)=\mathbb E f(|\arg(Z+\sqrt{2x}e_1)|/(2\pi))\), where
\(x=r^2t/(1-r^2)\). It increases with \(x\).
Differentiating the angle with respect to the displacement, then
integrating in polar coordinates, reduces the derivative sign on each
circle of radius \(R\) to the sign of
\[
 5\int_0^{2\pi/3}\sin\theta\,e^{R\sqrt{2x}\cos\theta}\,d\theta
 -
 4\int_{2\pi/3}^{\pi}\sin\theta\,e^{R\sqrt{2x}\cos\theta}\,d\theta .
\]
This is positive. Bound each exponential at the common split angle,
from below on the first interval and from above on the second.
The unweighted difference is \(11/2\).
Consequently the radius and rate in the denominator of (AP7)
may both be taken at their lower endpoints on each step.

In a polar power of degree \(n\), the row coefficient, before the
factor \(\pi^{-2}\), is
\[
 A_n=\sum_{\substack{1\le m\le n\\m\equiv n\bmod 2}}
     \frac{2^{1-n}\binom{n}{(n-m)/2}}{m^2}
       \left(\frac{27}{4}1_{3\nmid m}-4\,1_{m\ {\rm odd}}\right).
\]
There is no constant coefficient. All \(A_n\), \(n\ge1\), are positive.
This is immediate for even \(n\). For odd \(n\), keep the term
\(m=1\) and compare every negative binomial coefficient to the one
at \(m=1\). The negative contribution, relative to that binomial
coefficient, is at most
\(4\sum_{m\ {\rm odd},\,3\mid m}m^{-2}=\pi^2/18<11/4\).
The positive polar series thus permits omission of all high degrees
in each step lower bound. Near \(x=0\) the first term alone gives
\((11/(4\pi^{3/2}))e^{-x}\sqrt{x}\).
The replay uses a \(\sqrt t\) weight near zero and a rationally
partitioned step lower bound afterward.

### Shared finite basis and a signed Gram bound

The \(m\)-th radial angular block \(W I_m(a)\) has normalized
Laguerre eigenfunctions
\[
 U_{m,j}(t)=t^{m/2}\sqrt{\frac{j!}{(j+m)!}}\,L_j^m(t),
 \qquad \text{eigenvalue } r^{m+2j}.
\]
This follows by decomposing the planar Ornstein–Uhlenbeck operator
into its Gaussian Hermite degrees and angular Fourier modes.
For a cutoff \(m+2j\le 2N\) and angular cutoff \(m\le M\), all the
even modes are polynomials of degree at most \(N\) and all the odd
modes are \(\sqrt t\) times a polynomial of degree at most \(N-1\).
Use the physical basis
\[
 \Phi(t)=
 (u^k L_k(t))_{k=1}^N
 \ \oplus\
 (u^{k+1/2}\sqrt t L_k^1(t))_{k=0}^{N-1}.
\]
The ordinary \(L_0\) term vanishes by balance. The change of basis is
exact by multiplying out the Laguerre polynomials. Positive angular
coefficients take the eigenvalue at rate \(u\); negative ones take it
at rate \(\ell\). Discarding the other negative coefficients gives an
upper comparison. If \(y=\int \Phi(t)z_i(t)\,d\nu(t)\) for one
label, the finite quadratic has an explicit signed matrix \(H\),
with bound \(y^{\mathsf T}H y\).

Let \(G\) be the Gram matrix of \(\Phi\) centered in the reciprocal
measure \(d\nu/w_\ell\). The centering preserves the moment by ordinary
balance. All matrix entries reduce to half-integer moments of \(t\)
against \(d\nu\) on the step intervals. The centered basis functions
are independent, as a mixed polynomial and \(\sqrt t\) times a
polynomial cannot sum to a constant except when the odd part vanishes.
Bessel projection therefore gives
\[
 y^{\mathsf T}G^{-1}y\le \int w_\ell(t)z_i(t)^2\,d\nu(t).
\]
The replay verifies the positive definiteness of
\[
 k G-GHG+\tau G v v^{\mathsf T}G
\]
for a stored rational vector \(v\) and positive \(k,\tau\).
This gives a finite bound by
\(k\int w_\ell z_i^2\,d\nu+\tau |v^{\mathsf T}y|^2\).
In particular no positivity assumption on \(H\) is needed.
The probe in (AP7) is \(\varphi=v^{\mathsf T}\Phi\).

### Positive tails

For each \(m,j\), the normalized basis satisfies
\(|U_{m,j}(t)|\le e^{t/2}\). In the Gaussian generating formula
\[
 \int e^{ux-u^2/2}e^{vx-v^2/2}e^{i\sqrt t\,x}\,d\gamma(x)
    =e^{-t/2}e^{uv+i\sqrt t(u+v)},
\]
extract degrees \(j,j+m\). Up to a unit complex phase the result
is \(e^{-t/2}U_{m,j}(t)\). Cauchy–Schwarz bounds the same
characteristic integral by one using the normalized Hermite
polynomials of degrees \(j,j+m\).

For a fixed \(m\), let \(T\) denote any discarded upper-rate
positive tail with a maximal eigenvalue \(q\). Its spectral trace
is at most \(q/(1-u^2)\), since the eigenvalues form a geometric
progression in \(j\). To upper-bound its weighted norm, write
\(1/w_\ell\le\eta+(1/w_\ell-\eta)_+\) with \(\eta=2\), and bound the
positive weighted trace using \(|U_{m,j}(t)|\le e^{t/2}\).
This gives the factor
\[
 \eta +\frac{\int_0^\infty(1/w_\ell(t)-\eta)_+\,dt}{1-u^2}
\]
times \(q\) in the \(L^2(w_\ell\,d\nu)\) comparison. The integral is
finite because the final step lower bound exceeds \(1/\eta\).
It is computed directly on the reciprocal step row, with the
\(\sqrt t\) interval integrated using its reciprocal alone.
The older receipts instead use
\((1+1/(1-u^2))\sup_t[\min(1,\sqrt t)/w_\ell(t)]\), by the same
trace argument as in (DV5).

The radial head has spectral tail \(q=u^{2N+2}\). The positive
angular tails with \(m+2j>2N\) have \(q\le u^{2N+1}\) and
\(\sum_{m\ {\rm odd}} 2w_m/(m\pi)^2\le2\). The omitted odd angular
modes \(m>M\) that could still lie in the total-degree head
are included using \(q\le u^m\) and the upper geometric sum
\[
 \sum_{\substack{m\ge h\\ m\ {\rm odd}}}\frac{16 u^m}{(m\pi)^2}
 \le \frac{16 u^h}{(h\pi)^2(1-u^2)},
\]
where \(h\) is the first odd integer exceeding \(M\).
Adding the finite and tail bounds gives (AP7) after
summing over the labels. The computed \(c<1\) is a directed
upper bound on this sum.

[Directed checker](check_three_cell_sharp_aligned_pair.py)
· [Fixed witnesses and exact slab cover](three_cell_sharp_aligned_pair.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_sharp_aligned_pair.py --workers 4


### Retaining the finite radial slack

The same certificate can retain a signed linear price on the
other radial coordinates. With \(G,H,k,\tau,v\) from the finite
Gram proof, let \(P=kG^{-1}-H+\tau vv^{\mathsf T}\), so \(P\succ0\).
For \(y_i=\int\Phi(t)z_i(t)\,d\nu(t)\), which can have many
coordinates, the right side of (AP7) can be decreased by
\(\sum_i y_i^{\mathsf T}P y_i\).
This follows by writing the exact finite quadratic as
\(k y_i^{\mathsf T}G^{-1}y_i+\tau|v^{\mathsf T}y_i|^2-
 y_i^{\mathsf T}P y_i\) and applying the same tail bound.
All the angular reserves in (AP2) are still available.

For any fixed reference vectors \(y_{0i}\), the term
\(-y_i^{\mathsf T}P y_i\) has the affine upper bound
\(-2y_{0i}^{\mathsf T}P y_i+y_{0i}^{\mathsf T}P y_{0i}\).
This can be integrated in the pointwise width support while
keeping just one positive quadratic probe moment.
Choosing \(y_{0i}=G a_i\) makes the coefficient
\(P y_{0i}=k a_i-H G a_i+\tau v(v^{\mathsf T}G a_i)\), so a verifier
can use the Gram directly. The affine term restores the exact
finite slack at the reference moments.

### The fixed D900 direction at \(r=19/20\)

The signed quadratic upper comparison (AP4) has a positive
direction in the kernel of the physical D900 moment. The direction
is a bounded scalar step function \(f\) on the stored intervals.
Two heights are defined by the exact linear equations
\[
  \int f\,d\nu=0,\qquad \int \varphi_{\rm D900}f\,d\nu=0 .
\]
The replay encloses the unique solution and verifies \(|f|\le2\).
The panel integrals of the probe use the primitive
\(\int_0^t L_j(s)e^{-s}ds=e^{-t}(L_{j-1}(t)-L_j(t))\), \(j\ge1\).
Thus balance and probe cancellation hold exactly.

For the signed quadratic evaluate the first 565 terms
of its polar power expansion, using the incomplete Gamma
recurrence on each step. The sum of the absolute row and
pairing coefficients at each power is below \(4\):
the absolute angular coefficients before division by \(\pi^2\)
are bounded by \(8\) in the pairing and by \(27/4\) in the row,
with total folded binomial weight at most one. The radial
coefficient is bounded by \((1-r^2)r^n(n+1)\). This yields an
absolute tail cap by multiplying its geometric sum by
\(4\|f\|_\infty^2\). The directed lower bound for
\[
  \langle f,(K_0+K_\xi)f\rangle-\int (D_*+R_\xi)f^2\,d\nu
\]
is greater than \(1.45\cdot10^{-7}\). Taking
\(p=p_*+\varepsilon(f,-f,0)\), \(0<\varepsilon\le1/6\),
gives balanced width profiles in the simplex and makes the
quadratic positive after scaling. This rules out absorption of
(AP4) by any penalty in just the fixed D900 moment. The exact
aligned-arc objective still contains the angular reserves
that were discarded in this quadratic comparison.

[Directed checker](check_three_cell_ap4_d900_null_095.py)
· [Step-function parameters](three_cell_ap4_d900_null_095.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_ap4_d900_null_095.py

### Retaining the quartic reserve by maximal label

Put \(P=|p|^2\), \(Q=|q|^2\), and \(D=|p-q|^2\) for two
widths \(p,q\) in the simplex. Here \(P,Q\le1\)
and \(D\le2\). For \(0<\alpha\le2/3\), pick one maximal
label \(i(p)\) of \(p\) by a fixed measurable tie rule, and set
\[
 v_i(p)= (P-1+2\alpha)_+\,1_{i(p)=i}.
\]
Define \(K_\sigma=WI_0(a)\sigma_a\) as in AP3 and let
\(R_\sigma(t)=\int K_\sigma(t,s)d\nu(s)\).
The exact aligned excess satisfies
\[
\begin{aligned}
X_r(p)\le {}&
 \langle z,(K_0+K_\xi+\alpha K_\sigma)z\rangle_\nu
 -\int(D_*+R_\xi+\alpha R_\sigma)|z|^2\,d\nu\\
 &+\frac{1}{4\alpha}
    \sum_{i\ne j}\langle v_i(p),K_\sigma v_j(p)\rangle_\nu .
\end{aligned}
\tag{AP8}
\]
It is valid over the full width simplex with no cap on individual
widths. The correction vanishes when only one label is maximal
on the entire set \(|p|^2>1-2\alpha\), including profiles with pure
shells of that label. It retains the radial separation of pure
regions with different labels.

The proof uses the quartic reserve of (AP3).

Since \(p\cdot q\ge0\), \(D\le P+Q\). Write
\(x=(P-1+2\alpha)_+\) and \(y=(Q-1+2\alpha)_+\). Both belong
to \([0,2\alpha]\). If \(P+Q>2-2\alpha\), then both \(x,y>0\),
and
\[
 2(\alpha-1+D/2)_+
 \le (x+y-2\alpha)_+
 \le \frac{xy}{2\alpha}.
\]
The bound also holds when \(P+Q\le2-2\alpha\), because the
left side is then zero. The last inequality follows from
\((2\alpha-x)(2\alpha-y)\ge0\). The chamber in which a fixed
label is maximal has vertices consisting of its pure vector,
the two adjacent half-half edge points, and the balanced
point. Its squared diameter is \(2/3\). Consequently
\((\alpha-1+D/2)_+=0\) when the chosen maximal labels coincide.
Altogether
\[
 (\alpha-1+D/2)_+
 \le \frac{1}{4\alpha}\sum_{i\ne j} v_i(p)v_j(q).
\]
The AP3 reserve for this pair is
\(\sigma_a D(1-D/2)/2\).
Use \(D/2\le1\) to retain
\(\alpha\sigma_a D/2-\sigma_a(\alpha-1+D/2)_+\).
Integrating this lower reserve and modifying AP4 proves (AP8).
The other AP2 reserve can still be retained separately. The
discarded part of the AP3 reserve cannot be charged again.

The penalty in (AP8) has the same positive Gamma-tilt kernel
as the original AP3 term. In particular it can be bounded using
a bank of shared tilted pure-label means. The signed version
\[
 \sum_{i\ne j}\langle v_i,K_\sigma v_j\rangle
 =\Big\langle\sum_i v_i,K_\sigma\sum_i v_i\Big\rangle
   -\sum_i\langle v_i,K_\sigma v_i\rangle
\]
preserves the benefit of having mostly one nearly-pure label at
the relevant radii.

At \(r=19/20\), \(\alpha=3/10\), the sign-adjusted first two
terms of (AP8) obey
\[
 \langle z,(K_0+K_\xi+\alpha K_\sigma)z\rangle_\nu
 -\int(D_*+R_\xi+\alpha R_\sigma)|z|^2\,d\nu
 \le 8|\beta_{\mathrm{D900}}|^2-\frac1{1000}\int d_{\rm low}|z|^2\,d\nu,
\]
where \(d_{\rm low}\) is the explicit lower row used by the
checker. This is a continuum proof for every balanced width
displacement. Its combination with (AP8), in particular, gives
strict comparison for every nonconstant exactly D900-null
profile with at most one maximally labeled phase on its
shells \(\{|p|^2>2/5\}\).

The canonical signed AP7 Gram machinery applies with
\(2\alpha\,1_{m\,{\rm odd}}\) added to each angular coefficient
in both the quadratic operator and its row. The additional
row is the expectation of \(1/2-2v\) under the displaced-Gaussian
angle law at distance \(v\in[0,1/2]\), so it increases with the
outward displacement. The original origin bound and
positive-series finite lower row remain valid. For the upper tail
multiply the angular part of the AP7 tail bound by
\(1+\alpha/4\), since each omitted positive odd mode has
coefficient at most \(8+2\alpha\). Omitted negative angular
terms are discarded in the upper bound. The physical D900
coefficients in the .95 basis are the original dyadic coefficients
times \((.9/.95)^j\), with exact zero padding.

Use \(N=108\), \(M=96\), refinement 4, and 2,600-bit Arb.
The reciprocal tail is less than .000201952, and the shifted
finite Gram with coefficient .998 and penalty 8 has positive
minimum pivot greater than \(2.47\cdot10^{-138}\).
The comparison states the conservative combined coefficient .999.
This removes the operator-level obstruction for this class, and
does not price the remaining D900 moment term or the cross-label
pure pressure for arbitrary profiles.

    .venv/bin/python -B research/plurality-stability/check_three_cell_sharp_aligned_pair.py --purity-repair
