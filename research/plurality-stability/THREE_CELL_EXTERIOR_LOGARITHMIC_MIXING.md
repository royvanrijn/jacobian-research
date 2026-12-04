# Summable fixed-width mixing for stationary profiles

Fix \(339/500\le r<1\). Let \(A\) be an actual balanced
planar Gaussian noise-stability maximizer at \(r\), with
centered stationary prices \(\beta\) and value \(s_*=S_r(A)\).
Let \(B:\mathbb R^D\to\Delta_3\) be stationary
for these prices in the following sense, with \(D\) a positive integer.
\[
 B_i(x)>0\quad\Longrightarrow\quad
 (T_rB)_i(x)-\beta_i=\max_j\{(T_rB)_j(x)-\beta_j\}
 \quad\text{a.e.}
\]
Assume its fixed-width translates satisfy the strict exterior
floor for some \(Q\ge0\) and \(c>0\)
\[
  \mathscr F_r(B(q+\cdot))\ge s_*+c,\qquad
  \mathscr F_u(f)=\langle f,T_u f\rangle
                       -2\beta\cdot\int f\,d\gamma_D,
  \qquad  |q|\ge Q                                   \tag{LM1}
\]
The original partition \(A\) satisfies (LM1) for \(D=2\)
and \(Q=1\) by (TD2). A stationary one-dimensional escaping
chart satisfies it for \(D=1\) and \(Q=0\) by applying
(TD2) to each fixed translation before taking the limit.
[Translated and escaping-window energy floors (TD2) and (TD8)](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md)

Write \(P_v f\) for Euclidean Gaussian convolution of
variance \(v\), and set \(p(q)=P_1 B(q)\). For every
\(\varepsilon>0\) the set of mixed unit windows
\[
       M_\varepsilon=\{q:\ 1-\max_i p_i(q)\ge\varepsilon\}
\]
has finite logarithmic measure at infinity.
\[
               \int_{|q|\ge1}\frac{1_{M_\varepsilon}(q)}{|q|^D}
                                  \,dq<\infty .           \tag{LM2}
\]
For \(D=1\), a fixed positive amount of two-label mixing
cannot recur in every interval of some bounded length on
either tail. This excludes every chart whose
\(M_\varepsilon\) is relatively dense on a tail for some
\(\varepsilon>0\). An ordinary stationary chart with
switch points \(a_j\) whose two adjacent intervals have
length at least \(\ell>0\) satisfies
\[
    \sum_{\text{such }a_j}(1+|a_j|)^{-1}<\infty.             \tag{LM3}
\]
This covers arbitrarily many switches, but it does not
exclude configurations with finitely many switches or with
sufficiently sparse unbounded switches.

## Dilation drift equals an averaged local variance

Choose \(L_0>1\) and define
\[
 L_n^2=1+r^{-2n}(L_0^2-1),\qquad B_n(x)=B(L_nx),
 \qquad c_n=\frac{rL_n}{L_{n-1}}\quad(n\ge1).
\]
Since \(L_{n-1}^2=1-r^2+r^2 L_n^2\),
\(T_{c_n} B_{n-1}(x)=T_rB(L_nx)\). Thus \(B_n\)
maximizes the pointwise linear score \(T_{c_n}B_{n-1}-\beta\).
The positive quadratic expansion gives
\[
 \mathscr F_{c_n}(B_n)-\mathscr F_{c_n}(B_{n-1})
                      \ge\|B_n-B_{n-1}\|_{c_n}^2,
 \quad \|g\|_u^2=\langle g,T_u g\rangle .
\]
Moreover \(c_n^2=1-(1-r^2)/L_{n-1}^2\) is increasing.
It follows that \(\mathscr F_{c_n}(B_n)\) is bounded
and increasing and that
\[
 \sum_{n\ge2}\left[S_{c_n}(B_{n-1})
                          -S_{c_{n-1}}(B_{n-1})\right]<\infty .
                                                               \tag{LM4}
\]
The two partition energies here are quadratic for
simplex-valued profiles as well. The price terms cancel.

For the \(n\)-th difference in (LM4), put
\[
 v_n^+=(1-c_n)L_{n-1}^2,\quad
 v_n^-=(1-c_{n-1})L_{n-1}^2,\quad d_n=v_n^- -v_n^+.
\]
Write \(V_n(q)=\operatorname{Var}_{Z\sim N(0,d_n I_D)}
[P_{v_n^+} B(q+Z)]\), where vector variance is the
expected squared Euclidean distance from the mean.
The independent Gaussian reveal representation gives
the exact difference
\[
 S_{c_n}(B_{n-1})-S_{c_{n-1}}(B_{n-1})
       =\mathbb E_{Q\sim N(0,c_{n-1}L_{n-1}^2 I_D)} V_n(Q).
                                                               \tag{LM5}
\]
Indeed the finer observation shares \(Q+Z\), after
which its two independent endpoint increments have
variance \(v_n^+\). The coarser one shares only \(Q\)
and has independent increments of variance \(v_n^-\).
The conditional mean obtained by averaging over \(Z\)
is \(P_{v_n^-}B(Q)\). Subtracting the squared means
gives (LM5).

With \(\sigma^2=1-r^2\), the variance limits are
\[
          v_n^+\to v_+=\sigma^2/2,\qquad
          v_n^-\to v_-=\sigma^2/(2r^2),\qquad d_*=v_--v_+>0.
\]
Their errors are \(O(r^{2n})\) for fixed \(r,L_0\).
For example \(v_n^+=\sigma^2/(1+c_n)\), and
\(v_n^-=(\sigma^2/(1+c_{n-1}))(L_{n-1}^2/L_{n-2}^2)\).
Define \(V(q)=\operatorname{Var}_{Z\sim N(0,d_* I_D)}
[P_{v_+}B(q+Z)]\).
On any compact positive variance interval the centered
Gaussian densities are Lipschitz in variance in \(L^1\),
by differentiating the density and integrating its
absolute derivative. Hence
\(\sup_q|V_n(q)-V(q)|=O(r^{2n})\).
Also the center law in (LM5) is within \(O(r^{2n})\)
in total variation of \(N(0,L_{n-1}^2 I_D)\), as is seen
by reducing both variances by \(L_{n-1}^2\).
Consequently (LM4) proves
\[
               \sum_{n\ge0}\mathbb E_{Q_n\sim N(0,L_n^2 I_D)}
                                               V(Q_n)<\infty.
                                                               \tag{LM6}
\]

## Finite-chain obstruction to locally mixed constants

There are a finite \(K\) and a number \(\delta>0\) such that
every sufficiently large \(|q|\) with \(q\in M_\varepsilon\) satisfies
\[
                         \max_{0\le j\le K} V(r^j q)\ge\delta .
                                                               \tag{LM7}
\]
To prove this, first consider chains of constants
\(p_0,\dots,p_K\) with \(\mathscr F_r(p_j)\ge s_*+c\) and
\[
 i\in\operatorname{supp}p_j\quad\Longrightarrow\quad
        p_{j+1,i}-\beta_i=\max_l(p_{j+1,l}-\beta_l).
                                                               \tag{LM8}
\]
If \(\max_i p_{0,i}\le1-\varepsilon\), such chains have
bounded length. Otherwise diagonal compactness in the
probability simplex yields an infinite chain with the
same properties. A fixed pair of labels present in
\(p_0\) remains present at all later steps with masses
at least \(\theta_i=1/3+\beta_i>0\), since the mean of
the adjusted scores is \(1/3\).
[Positive threshold at a maximizer (PP1)](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set)
The energy expansion on constants gives
\[
       \mathscr F_r(p_j)-\mathscr F_r(p_{j+1})
                          \ge |p_j-p_{j+1}|^2 .
\]
Thus a subsequential limit of consecutive pairs is
\((p_*,p_*)\). It satisfies (LM8) with itself, the
strict floor and the two positive label mass bounds.
A fully supported fractional equilibrium has
\(\mathscr F_r(p_*)=1/3-|\beta|^2\), too small.
A two-label fractional equilibrium has priced
energy at most \(1-s_*/2-(1-r)/3\le s_*\) by
(PE4)–(PE5) and the simplex lower bound at this
correlation. This also violates the floor.
[Fractional equilibrium bounds (PE4)–(PE5)](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#exclusion-of-fractional-exterior-phases)

Fix a chain length \(K\) for which the preceding
constant chain is impossible. If (LM7) fails, there
are \(q_m\in M_\varepsilon\) with \(|q_m|\to\infty\) and each \(V(r^j q_m)\)
tending to zero. Pass to simultaneous local weak-*
limits of the translates \(B(r^j q_m+\cdot)\).
Convergence of the
Gaussian convolutions at each point and dominated
convergence in the variance imply
\(P_{v_+}\) of the limit is constant on a full Gaussian
measure set. The convolution is continuous, hence
constant everywhere. Gaussian convolution is injective on
bounded functions, so the profile limit is itself constant. Call it
\(p_j\). The translated mass condition passes to
\(p_0\) since \(P_1\) is a Gaussian average. The
energy floor passes to each limit by Gaussian tails,
weak Gaussian \(L^2\) convergence and compactness
of \(T_{\sqrt r}\). The stationary implication
passes to (LM8). The score at \(r^j q_m+x\) is
\((T_r B(r^{j+1}q_m+\cdot))(x)-\beta\).
Its components converge locally uniformly by
Gaussian smoothing. If a limiting component is
strictly below the maximum, that label is zero in
every sufficiently late translate on each fixed
compact set. This yields the forbidden constant
chain, proving (LM7).

## Logarithmic measure and scope

For \(Q_n\sim N(0,L_n^2 I_D)\) and fixed \(j\le K\),
the law of \(r^j Q_n\) is within \(O(r^{2(n-j)})\)
in total variation of \(Q_{n-j}\) when \(n\ge j\),
because \(r^{2j}L_n^2=L_{n-j}^2-(1-r^{2j})\).
The probabilities of any fixed bounded set are summable,
since \(L_n\) grows geometrically. Combining (LM6) and (LM7) gives
\[
                   \sum_{n\ge0}\mathbb P(Q_n\in M_\varepsilon)
                                  <\infty .
\]
For \(|q|\ge L_0\), choose the first \(n\) with
\(L_n\ge |q|\). This gives \(L_n\le |q|/r\).
The Gaussian density at \(q\) for this \(Q_n\) is
at least \(r^D e^{-1/2}/((2\pi)^{D/2}|q|^D)\).
Summing the nonnegative integrals proves (LM2).

The drift estimate (LM6) alone excludes nonconstant periodic
stationary scalar profiles, even without the price and floor
assumptions of (LM1). Smoothing injectivity makes \(V\) strictly
positive everywhere if \(B\) is nonconstant. By continuity and
periodicity it would have a positive minimum, violating (LM6).

For \(D=1\), the function \(q\mapsto1-\max_i P_1B_i(q)\) is
uniformly Lipschitz, by the Gaussian derivative bound.
If \(M_\varepsilon\) meets every interval of a fixed
length on one tail, \(M_{\varepsilon/2}\) contains
fixed-size subintervals at uniformly bounded gaps
on that tail. Its logarithmic measure would be
infinite. In an ordinary chart, at a switch with both
adjacent intervals of length at least \(\ell\), each
of their labels has unit-window mass at least
\(\Phi(\ell)-1/2\). The same holds with half that
bound on a fixed neighborhood. Take these neighborhoods
small enough to be disjoint for such switches. Applying
(LM2) gives (LM3).

[Longitudinal weighted dissipation (LT1–LT7)](GAUSSIAN_LONGITUDINAL_TAIL_BUDGET.md)

## The joint smoothed derivative charge

The trace variance in (LM6) has a common label covariance.
Set \(U=P_{v_-}B\) and use multiindices \(\alpha\) in
\(\mathbb R^D\). Gaussian integration by parts gives
\[
 \operatorname{Cov}_{Z\sim N(0,d_*I_D)}[P_{v_+}B(q+Z)]
   =\sum_{|\alpha|\ge1}
      \frac{d_*^{|\alpha|}}{\alpha!}
      (\partial^\alpha U(q))(\partial^\alpha U(q))^{\mathsf T}.
                                                               \tag{LM9}
\]
Indeed the vector coefficient on the normalized Hermite
polynomial of index \(\alpha\) in \(Z/\sqrt{d_*}\) is
\((d_*^{|\alpha|}/\alpha!)^{1/2}\partial^\alpha U(q)\).
Centering removes only the degree-zero coefficient.
The equality follows by Parseval for each linear combination
of the labels. Every term is positive semidefinite and
acts on the centered label plane.

As in the density comparison following (LM7), the summed
center densities of (LM6) dominate a positive multiple of
\(|q|^{-D}\) on \(|q|\ge L_0\). Thus the trace of the
entire series in (LM9) is integrable against \(dq/|q|^D\)
outside the unit ball. In particular
\[
 \int_{|q|\ge1}\sum_i|\nabla U_i(q)|^2\,\frac{dq}{|q|^D}<\infty .
\]
This derivative-charge conclusion uses stationarity alone.
The prices of an actual maximizer and the strict floor enter
when converting the variance charge into the mixed-window
statement (LM2).

## Weighted interface tubes for actual maximizers

Let \(\Sigma\) be the set where two or more adjusted scores of
\(A\) tie for the maximum. Set \(\sigma=\sqrt{1-r^2}\) and
\(\theta_{\min}=\min_i(1/3+\beta_i)>0\).
At \(x\in\Sigma\), each of the tied labels \(i\) satisfies
\(P_{\sigma^2}1_{A_i}(rx)=(T_r1_{A_i})(x)\ge\theta_{\min}\).
The pointwise density comparison for the two Gaussian variances
gives \(P_1 1_{A_i}(rx)\ge\sigma^D\theta_{\min}\)
for \(D=2\). Thus \(rx\in M_{\sigma^2\theta_{\min}}\).
Every \(P_1 1_{A_i}\) is Lipschitz with constant at most one by the
\(L^1\) directional derivative of the Gaussian kernel. Consequently
the open tube of radius \(h=\sigma^2\theta_{\min}/2\)
about \(r\Sigma\) lies in \(M_{\sigma^2\theta_{\min}/2}\).

It follows that the \(h\)-tube of \(r\Sigma\) has finite
logarithmically weighted area outside the unit disk.
\[
    \int_{\substack{|q|\ge1\\ \operatorname{dist}(q,r\Sigma)<h}}
                        \frac{dq}{|q|^2}<\infty .                \tag{LM10}
\]
Equivalently, on geometric shells the sum of the tube's area
fractions is finite. Arbitrary dense families of exterior
interfaces occupying a definite area fraction on infinitely many
such shells are ruled out. A finite family of rays or sparse
families of separated interfaces can satisfy this necessary
condition. It gives no finite component or end count.


The estimate and a positive tube width can be chosen uniformly
over actual maximizers on any compact band in \([339/500,1)\).
The gap in (TD2) and the threshold in (PP1) are uniform on the
band. The telescoped energy and the Gaussian variance errors
in (LM4)–(LM6) are uniformly bounded there with \(L_0=2\).
In (LM7) the argument by contradiction passes to a convergent
subsequence of correlations, prices and maximal values. The
positive floor gap and the two positive support masses persist
at the limiting parameters, giving a common \(K,\delta\)
and a common radius beyond which (LM7) holds. The Gaussian
center density bound is also uniform. This proves the claimed
uniformity for the full weighted area.

For \(0<r<339/500\), the known simplex classification gives
(LM10) directly. Each of its three straight rays has a tube
of area \(O(R)\) on the radius-\(R\) dyadic shell for any fixed
width, so the weighted areas sum as \(O(\sum_{j\ge0}2^{-j})\).
Thus the interface-tube conclusion holds at every positive
correlation, with uniformity on compact bands.
[Simplex classification through \(393/500\)](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)

## Uniform local wall count for scalar charts

Throughout \(3/4\le r\le947/1000\), the stationary scalar
escaping charts of balanced planar actual maximizers with all
three labels present have a common finite wall count bound in
any fixed bounded interval.

First, the three labels in these charts have uniformly
positive Lebesgue mass in a common compact interval. To see
this, let \(x\) be a supported point of label \(i\) at which
the winner condition holds. The conditional Gaussian at \(x\)
gives label \(i\) mass at least \(\theta_{\min}\).
Choose \(R\) so that its mass outside \([rx-R,rx+R]\)
is at most \(\theta_{\min}/2\). Boundedness of the density
then supplies a positive lower bound on
\(\int_{rx-R}^{rx+R} B_i\,dy\). Choose another supported
point from this interval where the winner condition holds.
Iteration obeys
\[
 |x_n|\le r^n|x|+R/(1-r).
\]
After finitely many steps the same mass bound applies
inside a single interval depending only on the band.
The constants used here are uniform by (PP1).

Now pass to a local weak-* limit \(B_\infty\) of any
sequence of such charts. It retains all three labels,
stationarity and the common floor (LM1) with \(Q=0\).
For a sequence of different maximizers, also pass to limits
of the correlations and centered prices. Strong maximizer
compactness ensures the limiting data are of an actual
maximizer, and the short-scale argument of (TD2) supplies
a uniform positive gap in the floor.
No pair of adjusted scores of \(B_\infty\) is identically
equal. Indeed, if the pair \(i,j\) has equal scores,
injectivity of Gaussian convolution gives
\(B_{\infty,i}-B_{\infty,j}=\beta_i-\beta_j\) almost everywhere.
If the third adjusted score agrees identically as well, the
partition is a constant fractional equilibrium, contradicting
the floor as in (LM8). Otherwise equality with the third score
occurs on a real analytic zero set of measure zero. Where
the third score is larger, \(B_\infty\) is the pure third
label. Its positive mass forces \(\beta_i-\beta_j=0\).
Where the pair wins, \(B_{\infty,i}=B_{\infty,j}=1/2\).
This is precisely the excluded uniformly shared pair.
[Grouped-chart exclusion (OS4–OS7)](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md)

Each score difference extends holomorphically to complex
source points by the Gaussian integral. Local weak-*
convergence of the profiles implies locally uniform
convergence of the holomorphic scores. For bounded complex
source points the integrands and their derivatives have a
common integrable Gaussian tail, and truncated integrals
converge by weak-* convergence and equicontinuity.
For a fixed compact real interval, choose a disk containing
it whose boundary avoids all zeros of the three limiting
differences. Each difference is nonzero holomorphic, so
Rouché's theorem bounds the number of its zeros in the
disk along the sequence. Every wall is one of these zeros.
A sequence with unbounded wall count on the given compact
interval is therefore impossible.

The bound is local in the scalar coordinate. It can coexist
with a countably infinite set of walls escaping to infinity.
