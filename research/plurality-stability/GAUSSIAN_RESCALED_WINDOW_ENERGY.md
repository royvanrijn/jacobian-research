# Gaussian energy along rescaled windows

The stationary winner rule gives an exact comparison between two
Gaussian windows at a new correlation. Along widening windows the
adjusted energies telescope, with a separate nonnegative term for
the changing correlation. For an actual planar three-cell maximizer,
both windows cannot be exactly balanced at nontrivial widths
accumulating at unit variance unless the partition is the simplex.
An analytic branch with *equal* window masses always exists near
unit variance, and its common quota generally moves. The remaining
global comparison must control this mass motion and the change in
correlation.

## The exact step and its strictness

Let \(f=(1_{A_i})_i\) satisfy the stationary winner rule at
\(r\in(0,1)\) with prices \(\beta\). Write
\[
 g_{q,s}(x)=f(q+sx),\qquad
 s'=\sqrt{1-r^2+r^2s^2},\qquad c=\frac{rs}{s'},\qquad
 F_c(g)=\langle g,T_cg\rangle-2\beta\cdot\int g\,d\gamma .
\]
The conditional Gaussian mean and variance give
\(T_cg_{rq,s'}(x)=T_rf(q+sx)\). In particular the new
label \(g=g_{q,s}\) wins for \(T_ch-\beta\), with
\(h=g_{rq,s'}\). By self-adjointness,
\[
 F_c(g)-F_c(h)=\|g-h\|_c^2+
              2\langle g-h,T_ch-\beta\rangle,\qquad
 \|u\|_c^2=\langle u,T_cu\rangle .                              \tag{RW1}
\]
Both terms on the right are nonnegative. This step uses no
mass constraint on either standardized window.
[Stationary winner prices](MAXIMIZER_PERTURBATIVE_RIGIDITY.md#assignment-and-the-exact-information-supplied-by-global-maximality) ·
[Fixed-width case, TG1](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#monotonicity-on-physical-size-gaussian-windows)

For an actual balanced planar three-cell maximizer outside the
simplex orbit, \(\|g-h\|_c>0\) at every \((q,s)\ne(0,1)\).
Indeed, \(T_c\) is strictly positive on nonzero \(L^2\)
functions by its Hermite eigenvalues. If the windows agree and
\(s\ne1\), the partition is invariant under the affine homothety
of ratio \(a=s'/s\ne1\) about \(p=(r-a)q/(1-a)\).
Use its inverse if necessary to obtain a contraction. Every
adjusted pair contrast is analytic and nonidentically zero,
by injectivity of Gaussian smoothing and positive label
masses. Its first nonzero homogeneous Taylor polynomial at
\(p\) vanishes in only a null set of ray directions. Along
each remaining ray, the winning label is constant sufficiently
close to \(p\). Exact affine invariance propagates that label
along the full ray, by iteration and Fubini, giving a
conical partition about \(p\). The arbitrary-center
conical classification for actual balanced maximizers gives
the regular simplex. When \(s=1,\ q\ne0\), equality would
give a nonzero translation period \((1-r)q\), contradicting
the strict translation energy floor (TD2).
[Cones about an arbitrary center](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#cones-centered-at-an-arbitrary-point) ·
[Strict translation energy floor, TD2](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-unique-balancing-translation)

There is consequently a uniform positive lower bound on
the squared norm in (RW1) on compact \(r\)-bands and compact
\((q,s)\) sets avoiding \((0,1)\), for planar balanced
nonsimplex maximizers. Strong compactness of maximizers
and uniform local simplex separation on the correlation
band keep every limit in this class. Pullbacks depend
continuously in Gaussian \(L^2\) on the parameters and
on the partition in strong label distance. To check this,
on bounded physical sets use uniformly bounded Gaussian
densities for all windows in a compact parameter set,
then discard a uniform Gaussian tail. For the limiting
partition, approximate its indicators by bounded continuous
functions to pass to the limit in the affine parameters.
Continuity of \(T_c\) in operator norm for interior \(c\)
then gives the claimed lower bound.
[Maximizer compactness and local separation](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-uniform-gap-from-conical-geometry)

If the two windows have equal masses and the source \(h\) is
globally optimal at \(c\) for those masses, then
\(F_c(g)\le F_c(h)\). Equation (RW1) forces equality of the
windows. Thus optimality of the source at the new
correlation is enough for the above rigidity argument.
An upper bound on the stabilities of both windows does
not supply this ordering.

## A telescope with an explicit correlation term

Put \(z=s^2-1\). Take an outward orbit
\(q_n=r^{-n}q,\ s_n^2=1+r^{-2n}z\) and
\(h_n=g_{q_n,s_n}\). Write \(c_n=r s_n/s_{n-1}\).
Then the source window in (RW1) for \(h_n\) is \(h_{n-1}\).
If \(z>0\) the orbit is defined for all integer \(n\),
and \(c_n\) increases from \(r\) to \(1\). With
\[
 \begin{split}
 \mathcal W_n&=2\langle h_n-h_{n-1},T_{c_n}h_{n-1}-\beta\rangle,\\
 \mathcal N_n&=\|h_n-h_{n-1}\|_{c_n}^2,\\
 \mathcal D_n&=S_{c_n}(h_{n-1})-S_{c_{n-1}}(h_{n-1}),
 \end{split}
\]
the exact normalized telescope is
\[
 F_{c_n}(h_n)-F_{c_{n-1}}(h_{n-1})
                  =\mathcal W_n+\mathcal N_n+\mathcal D_n .     \tag{RW2}
\]
All three terms are nonnegative for \(z>0\), since
\(\mathcal D_n=\sum_{m\ge1}(c_n^m-c_{n-1}^m)W_m(h_{n-1})\).
They are summable because the adjusted energy is bounded.
For \(-1<z<0\), use \(n\le0\) so the orbit is defined.
The correlation term has the opposite sign. Its absolute
sum is bounded by the total variation of \(c_n\) times
\(\sup_{m\ge1} m r^{m-1}<\infty\), and (RW2) still gives
summability of the nonnegative winner and shape terms.

For a centered balanced simplex \(T\), subtracting its
increments from (RW2) shows the exact relative change is
\[
 \mathcal W_n+\mathcal N_n+
          \int_{c_{n-1}}^{c_n}
          \big[S'_u(h_{n-1})-S'_u(T)\big]\,du .
\]
Within-window shape improvement and the change in correlation
therefore enter separately. In particular a strict improvement
at a fixed \(c_n\) is compatible with a relative loss to \(T\)
along the orbit.

An actual balanced planar maximizer has an ordinary discrete
blow-down \(m\), with \(f(r^{-n}\cdot)\to m\) in local label
distance. Hence for \(z>0\), \(h_n\) converges strongly in
Gaussian \(L^2\) to \(h_\infty(x)=m(q+\sqrt z\,x)\).
Indeed \(h_n(x)=f(r^{-n}(q+\sqrt{r^{2n}+z}\,x))\), so use
local convergence followed by continuity of pullback for \(m\).
Let \(p_\infty=\int h_\infty d\gamma\) and \(v=\int f\,d\gamma\).
The two ends of the telescope are \(S_r(f)-2\beta\cdot v\)
and \(1-2\beta\cdot p_\infty\). Thus at a simplex tie
\[
 \sum_n\left[
       S_{c_n}(T)-S_{c_{n-1}}(T)-\mathcal D_n\right]
    =\sum_n(\mathcal W_n+\mathcal N_n)+2\beta\cdot(p_\infty-v).
                                                               \tag{RW3}
\]
In particular, at zero prices the correlation term must
strictly favor the simplex in total at any nonsimplex tie.
There must be an intervening correlation where the
simplex slope exceeds the slope of that step's source window.
Equation (RW3) isolates the required comparison and allows
a terminal mass change when prices are nonzero.
[Ordinary outward limits of actual balanced maximizers](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md)

## Balanced centers and equal window masses

In the active plane write
\(M(q,z)=\int f(q+\sqrt{1+z}\,x)\,d\gamma_2(x)\).
The map is real analytic in \(q,z\) for \(z>-1\).
Its derivative in \(q\) at \((0,0)\) is the invertible
centroid map \(B\) from the active plane to the zero-sum label
plane. For sufficiently small \(|z|\), there is a unique
balanced center \(Q(z)\) near zero, with \(M(Q(z),z)=v\).
It is the only balanced center at that width: the
strict translated mass separation (TD4) excludes all
\(q\) outside any fixed neighborhood of zero when \(|z|\)
is small, since the total variation distance between
\(N(q,(1+z)I)\) and \(N(q,I)\) is uniformly \(O(|z|)\).
[Full centroid rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible) ·
[Translation mass separation](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-unique-balancing-translation)

If \(M(0,z)\equiv v\) near zero, Laplace uniqueness implies
that all three circular masses equal their prescribed masses
at almost every radius. For an actual balanced maximizer, the
circular comparison and equality rigidity force the simplex. Otherwise
let \(b_\ell z^\ell\) be the first nonzero term of
\(M(0,z)-v\). In the plane the coefficients are explicitly
\[
 b_{\ell,i}=(-1)^\ell\int f_i(x)\,L_\ell(|x|^2/2)\,d\gamma_2(x),
\]
where \(L_\ell\) is the normalized ordinary Laguerre
polynomial. This follows by expanding the variance density
ratio \((1+z)^{-1}\exp(z |x|^2/[2(1+z)])\).
In particular \(2 b_{1,i}=\int (|x|^2-2)f_i\,d\gamma_2\).
The balancing center and its source mass satisfy
\[
 \begin{split}
 Q(z)
     &=-B^{-1}b_\ell z^\ell+O(z^{\ell+1}),\\
 M(rQ(z),r^2z)-v
     &=(r^{2\ell}-r)b_\ell z^\ell+O(z^{\ell+1}).                \tag{RW4}
 \end{split}
\]
Since \(r^{2\ell}\ne r\), **a nonsimplex actual maximizer
has no doubly balanced paired windows in a punctured
neighborhood of unit variance**.
[Circular-mass equality rigidity](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#the-comparison-under-equal-circular-masses)

More generally suppose an inward orbit has balanced windows
at infinitely many indices, with parameters
\((r^n q,r^{2n}z)\). The leading term of the mass error is
\(r^n B q+O(r^{2n})\), so \(q=0\).
If \(z\ne0\), the infinitely many zeros at positive
variances accumulating at one force all centered masses
to be constant, again giving the simplex. This argument
uses accumulation at an interior width.

There is a uniform finite bound on the number of doubly
balanced widths near one on each compact interior correlation
band. To see this, use strong compactness and local simplex
separation for the class of nonsimplex maximizers. Centered
mass derivatives of every fixed order vary continuously
with the partition by the Gaussian density formula. The
centroid inverses are uniformly bounded, so the balancing
centers exist on a common neighborhood with continuous
derivatives of each fixed order. The uniform version of
(TD4) ensures every balanced center at these widths is
on this branch. At each maximizer some coordinate of
the source residual in (RW4) has a nonzero derivative
of finite order \(\ell\) at zero. By continuity that derivative
stays nonzero for nearby maximizers and widths near one.
A finite subcover gives a common width neighborhood and
a uniform bound on the derivative orders. Repeated Rolle's
theorem then bounds the number of distinct zero widths
uniformly, including the identity width.

To cancel the prices exactly one can instead ask for equal,
possibly nonuniform, quotas. The equation
\(M(Q_{\rm eq}(z),z)=M(rQ_{\rm eq}(z),r^2z)\) has
derivative \((1-r)B\) in the center at zero. Thus it has
a unique analytic branch near zero. In the nonsimplex case,
\[
 \begin{split}
 Q_{\rm eq}(z)&=-\frac{1-r^{2\ell}}{1-r} B^{-1} b_\ell z^\ell
                         +O(z^{\ell+1}),\\
 M(Q_{\rm eq}(z),z)-v&=\frac{r^{2\ell}-r}{1-r}b_\ell z^\ell
                         +O(z^{\ell+1}).
 \end{split}                                                     \tag{RW5}
\]
The common quota is therefore unbalanced at every sufficiently
small nonzero \(z\), with its leading drift known.

## A local gain at the shifted correlation

For an actual planar maximizer let \(b=x\cdot N\) be its
outward dilation speed, \(a\) its interface score-gradient
magnitude, and \(K_a\) the self-adjoint interaction in
\(L^2(a\,d\nu)\). Use \(Q_0=I-K_a\).
The translation space is the \(1/r\) eigenspace and
\(0\preceq K_a\preceq I/r\) on the full speed space.
For the correlation derivative \(g_e=\partial_r
[T_r(f_i-f_j)]\) on interface \(e=(i,j)\), the dilation
identity reads
\((I-r^2K_a)b=-r(1-r^2)g/a\).
[Exact dilation identity and spectral bounds, MR1](THREE_CELL_MIXED_DILATION_RESOLVENT.md#the-mixed-variation-and-the-mass-flux)

Put
\(\mathscr F(c,q,z)=F_c(g_{q,\sqrt{1+z}})\) and
\(c(z)=r\sqrt{(1+z)/(1+r^2z)}\).
This is analytic near \((r,0,0)\) by the nonsingular joint
Gaussian densities. Its spatial first derivatives at the
base vanish, by stationarity with prices. This also follows
directly from (RW1), by applying its nonnegative increment
in both directions \(t(q,z)\) as \(t\to0\): the linear part
is the spatial differential applied to
\(((1-r)q,(1-r^2)z)\), which is onto.

For any smooth center path \(q(z)=z q_1+O(z^2)\), the
speed of the pulled-back cells is \(h=w-b/2\) with
\(w=-q_1\cdot N\) a translation speed. Its priced second
shape variation at \(r\) is \(-2\langle h,Q_0h\rangle_a\).
The mixed derivative is \(2\int g h\,d\nu\).
The interface formulas extend to this affine path by
compact cutoff and the polynomial-weighted integrability
in the dilation identity. Using
\(c'(0)=r(1-r^2)/2\), the exact expansion is
\[
 \begin{split}
 &\mathscr F(c(z),q(z),z)-\mathscr F(c(z),0,0)\\
 &\quad =
 z^2\left[
 \langle h,(I+(1-2r^2)K_a)h\rangle_a
             -2(1-r)\langle w,h\rangle_a
 \right]+o(z^2).                                               \tag{RW6}
 \end{split}
\]
Indeed the coefficient is initially
\(-\langle h,Q_0h\rangle_a+r(1-r^2)\int g h\,d\nu\).
Use the dilation identity, \(b=2w-2h\), and \(K_a w=w/r\).

For centered scaling \(w=0\), the coefficient in (RW6)
is at least
\[
 \min\{1,\,1+1/r-2r\}\,\|b/2\|_a^2>0
\]
for a nonsimplex actual maximizer. The inequality uses the
full upper bound \(K_a\preceq I/r\), and vanishing dilation
speed would give a cone. Thus small centered scalings strictly
improve the *priced* stability of the fixed original
partition at the shifted correlation. If \(b_1=0\), the
exact balanced path \(Q(z)\) has \(q_1=0\). In that case
(RW6) also gives an actual balanced improving deformation
relative to the fixed partition at \(c(z)\). This also holds
for sufficiently small nonzero radial flux, uniformly in
the flux threshold on compact interior correlation bands.
Indeed put \(\kappa_r=\min\{1,1+1/r-2r\}\). The coefficient
on the balanced path is at least
\[
 \|h\|_a\bigl(\kappa_r\|h\|_a-2(1-r)\|w\|_a\bigr),
 \qquad \|h\|_a\ge \tfrac12\|b-P_V b\|_a .
\]
Here \(P_V\) is the projection onto translations. The second
bound follows by projecting \(h=w-b/2\) orthogonally to
translations. By (G24)–(G25), the dilation residual on the
right is uniformly bounded below for nonsimplex maximizers,
and \(\|w\|_a\le C|b_1|\) by bounded centroid inverses and
translation Gram matrices. This gives a uniform positive
quadratic coefficient for small enough \(|b_1|\). For larger
flux the translation pairing still needs to be controlled.
[Uniform nonconical dilation residual and translation Gram bounds, G24–G25](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-uniform-gap-from-conical-geometry)

There is an alternative bound for repairing the source
center in a single step. Start at the balanced center
\(Q(z)\) and replace \(rQ(z)\) by \(Q(r^2z)\) in the
source of (RW1). The shift is \(O(|z|^\ell)\) by (RW4).
The spatial gradient of the priced functional along
this replacement is \(O(|z|)\) by joint analyticity
and vanishing at the base. Thus this replacement changes
the priced source energy by \(O(|z|^{\ell+1})\).
In particular, when \(b_1=0\), the exact mass repair
cost here is of higher order than a quadratic step cost.

## What Gaussian averaging gives

For \(s<1\) let \(q=\sqrt{1-s^2}\,Z\) with \(Z\sim\gamma_d\).
Observation and source windows now have the correct masses
in expectation. Their two self-energies average to \(S_\alpha(f)\)
and \(S_\zeta(f)\) with
\[
 \alpha=1-s^2+c s^2,\qquad
 \zeta=1-s'^2+c s'^2 .
\]
The averaged cross-energy is exactly \(S_r(f)\), since its
cross-covariance is \(r(1-s^2)+c s s'=r\).
Both prices average to the same constant. Hence the
averaged inequality (RW1) is just \(S_r(f)\ge S_\zeta(f)\).
For \(s<1\), one has \(\zeta<r\), as follows by squaring
\(1-r+r s^2\ge s s'\), with squared difference
\((1-r)^2(1-s^2)>0\). The averaged statement therefore
holds by Hermite monotonicity for every partition.
The unaveraged winner inequality retains additional
information.

More precisely the two mass vectors are
\(T_{\sqrt{1-s^2}}f(Z)\) and
\(T_{r\sqrt{1-s^2}}f(Z)\). The expected squared mass
difference is exactly
\[
 \sum_{m\ge1}(1-s^2)^m(1-r^m)^2 W_m(f)>0
\]
for a nonconstant partition. The center law above is
forced if an independent random center is used to
recover the standard Gaussian at fixed \(s<1\), by the
characteristic function. At that width the smoothed
mass map has a nonconstant analytic coordinate, by
Gaussian injectivity. Its exactly balanced centers
have Lebesgue measure zero, and hence Gaussian center
probability zero.

There is also no nontrivial positive mixture of
individually balanced windows with variances all
sufficiently close to one that has standard Gaussian
marginal. If such a mixture put positive mass on
\(s^2>1\), then on a subset of positive mixture mass
one would have \(s^2\ge1+\varepsilon\) and bounded
centers. Its moment generating function in a unit
direction would eventually exceed that of the standard
Gaussian. Thus the variances are at most one. For each
of them the balancing center is \(Q(z)=O(|z|)\) above,
so \(d(1+z)+|Q(z)|^2<d\) at any sufficiently small
negative \(z\). The only mixture that recovers the
standard second moment is concentrated on \((0,1)\).

## A conditional anisotropic way to balance both windows

The Gaussian identity also holds for symmetric positive
definite covariance \(C\), with observation
\(f(q+C^{1/2}x)\), source covariance \(C'=r^2C+(1-r^2)I\)
and source center \(rq\). The new correlation is the
matrix \(R=r C^{1/2}(C')^{-1/2}\).
These matrices commute, so in a common eigenbasis the
operator is a product of positive OU operators and (RW1)
still holds.

There is a local simultaneous-balance criterion in the
active plane. Define the covariance derivative
\[
 D_C M(0,I)[H]_i=\mathcal B(H)_i
  =\tfrac12\int f_i(x)(x^{\mathsf T}Hx-\operatorname{tr}H)\,d\gamma_2
\]
for symmetric \(H\). If \(\mathcal B\) has rank two,
the observation and source mass constraints have
surjective joint linearization
\[
 (q,H)\longmapsto
           (Bq+\mathcal B(H),\, rBq+r^2\mathcal B(H)).
\]
There are five scalar variables and four constraints,
so the exactly doubly balanced windows form a local
analytic curve through \((0,I)\). Its tangent consists
of \(q=0,\ H\in\ker\mathcal B\). If this line contains
a definite \(H\), one side of the curve moves all the
eigenvalues of \(R\) above \(r\), and the other below.
This anisotropic route requires determining the covariance
rank and proving a stability comparison at the resulting
correlation matrices. For scalar windows (RW3) leaves open
the comparison of relative correlation drift and shape gain
with the final price term.
