# Nonconvergent directions for balanced binary exterior winners

Fix \(0<r<1\) and \(0<\epsilon<1/10\). There is a globally
\(\epsilon\)-Lipschitz graph \(y=h(x)\) dividing the plane into
two sets of equal Gaussian mass, and a constant pair pressure
\(\beta\), so that the graph partition satisfies both adjusted
score winner inequalities at every \(x>0\). Nevertheless,
\(h(x)/x\) has no limit as \(x\to+\infty\).

In particular, one-switch sections, arbitrary small slope,
balance and the exact binary winner equation on a full exterior
half-plane do not give an asymptotic direction on their own.
The construction prescribes nonconstant slope data on the
other half-plane and concerns binary exterior stationarity.

## A fixed point for the slope equation

Write \(\sigma=\sqrt{1-r^2}\), let \(p_\sigma\) be the Gaussian
density of variance \(\sigma^2\), and set
\(\psi(t)=2\Phi(t/\sigma)-1\). Fix a nonconstant
\(b\colon(-\infty,0]\to[0,\epsilon]\), such as
\(b(x)=\epsilon\,1_{[-1,-1/2]}(x)\).
Use the nonempty weak-* compact convex subset
\[
  \mathcal K=\{q\in L^\infty(\mathbb R):\
       0\le q\le\epsilon,\quad q=b\text{ a.e. on }(-\infty,0]\}.
\]
For \(q\in\mathcal K\) define \(H_q(x)=\int_0^xq(s)\,ds\).
Choose the unique intercept \(p(q)\) making
\[
    \int_{\mathbb R}\Phi\bigl(p(q)+H_q(x)\bigr)\,d\gamma_1(x)
                     =\tfrac12.
\]
The left side is continuous, strictly increasing in \(p\),
and tends to zero and one as \(p\) tends to the corresponding
infinity. The intercepts are uniformly bounded on \(\mathcal K\)
because \(|H_q(x)|\le\epsilon|x|\) gives uniform upper and
lower brackets for the integral. The intercept is weak-* continuous.
Indeed for weak-* convergent \(q_n\), \(H_{q_n}\) converges locally
uniformly by equicontinuity and the convergence of its integral
at each \(x\). Dominated convergence along any converging
subsequence of the bounded intercepts identifies its limit
with the unique root for \(q\).

Write \(h_q=p(q)+H_q\), and for \(x>0\) put
\[
  K_q(x,s)=p_\sigma(s-rx)\,\psi'(h_q(s)-r h_q(x)).
\]
Define \(\mathcal M(q)=b\) on the negative half-line and
\[
  \mathcal M(q)(x)
  =\frac{\int_{\mathbb R}K_q(x,s)q(s)\,ds}
         {\int_{\mathbb R}K_q(x,s)\,ds}\quad (x>0).
\]
The denominator is positive and \(\mathcal M(q)\in\mathcal K\).
For weak-* convergent \(q_n\to q\), the kernels converge in
\(L^1(ds)\) for every fixed \(x>0\), by their uniform Gaussian
domination and pointwise convergence. This gives convergence
of the denominators and of the numerators: use weak-*
convergence against \(K_q(x,\cdot)\) and the uniform
\(L^\infty\) bound against \(K_{q_n}-K_q\).
The resulting pointwise convergence of \(\mathcal M(q_n)\)
implies weak-* convergence by dominated convergence. This
proves continuity on \(\mathcal K\), whose weak-* topology is
metrizable since \(L^1(\mathbb R)\) is separable.
Schauder–Tychonoff gives a fixed point \(q\).
[A. Tychonoff, *Ein Fixpunktsatz*, Mathematische Annalen (1935)](https://doi.org/10.1007/BF01472256)

For the resulting graph \(h=h_q\), the raw score contrast of the
lower against the upper label is exactly
\[
 U(x,y)=\int_{\mathbb R}p_\sigma(s-rx)\psi(h(s)-ry)\,ds.
\]
Differentiation and integration by parts in \(s\) give
\[
 \partial_x U(x,y)=r\int p_\sigma(s-rx)\psi'(h(s)-ry)q(s)\,ds,\qquad
 \partial_y U(x,y)=-r\int p_\sigma(s-rx)\psi'(h(s)-ry)\,ds<0.
\]
Integration by parts is valid for the Lipschitz \(h\) and has
no boundary term against the decaying Gaussian.
The fixed point implies \((d/dx)U(x,h(x))=0\) almost everywhere
on the positive half-line. The composition is locally absolutely
continuous, so \(U(x,h(x))=\beta\) there. The strict normal
inequality supplies exactly the two winner signs on every
exterior vertical section, and also the exterior analytic
graph by the implicit function theorem. Its Gaussian balance
holds by the chosen intercept.

One may instead prescribe zero pair price in this construction.
For each \(q\) choose the intercept by
\[
 \int p_\sigma(s)\psi\bigl((1-r)p(q)+H_q(s)\bigr)\,ds=0.
\]
The same strict monotonicity, compact brackets and continuity
apply, giving \(\beta=0\) by continuity at \(x=0\).
The mass-matching conclusion uses the original intercept.

## Failure of an asymptotic direction

If \(h(x)/x\to a\) as \(x\to+\infty\), then \(|a|\le\epsilon\).
Rotate coordinates about the Gaussian origin by angle
\(\arctan a\) so the proposed limiting direction is horizontal.
The new longitudinal projection of the old graph is
\((x+a h(x))/\sqrt{1+a^2}\); its derivative is at least
\((1-\epsilon^2)/\sqrt{1+\epsilon^2}>0\) almost everywhere.
It is a bi-Lipschitz increasing surjection, so the rotated
partition is still a binary graph on the whole plane. Its
height is sublinear at positive infinity. By rotational
invariance the same pair score is equal to \(\beta\) along the
rotated graph for all sufficiently large longitudinal
coordinates.

The proofs of (IE6) and (TF1)–(TF14) use the fixed-pressure
graph equation, the full exterior binary graph, and eventual
sublinearity. The graph regularity and straightness parts do
not use maximality, volume constraints or a third label. Thus
they apply here and give an exactly straight horizontal ray
\(y=B\) on a tail. This use is restricted to their graph
conclusions.
[Sublinear isolated graphs become bounded](THREE_CELL_ISOLATED_END_RIGIDITY.md#every-sublinear-isolated-graph-is-bounded)
[Exact straightness of bounded isolated ends](THREE_CELL_TAIL_FLATNESS.md)

The rotated pair score on the entire horizontal line \(y=B\)
is then the constant \(\beta\) by real analyticity in the
remaining coordinate. Since the shifted graph is represented
globally, Gaussian convolution of
\(s\mapsto\psi(\widetilde h(s)-r B)\) is that constant.
Gaussian convolution is injective on bounded tempered
distributions, and \(\psi\) is strictly increasing.
Consequently \(\widetilde h\) is constant everywhere.
The original \(h\) would be affine, contradicting the prescribed
nonconstant derivative on the negative half-line.
