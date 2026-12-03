# Exact-kernel polar pilot and the scale of a distant-comparison margin

This pilot keeps the integrated Gaussian pair kernel and one
shared three-label assignment. Its finite surrogate allows only
constant labels on the polar panels. Two analytical comparisons
quantify the gap between its spatial resolution and a full
distant-competitor test.

[Compact-core comparison (B17)](POSITIVE_CORRELATION_CONTINUATION.md) ·
[Local score-winner rigidity](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md)

## Integrated-kernel finite assignments

Split the radial Gaussian measure into two equal annuli, and
split each angle into twelve equal intervals, with the three
reference rays among the divisions. This gives 24 panels of
equal Gaussian mass. Let \(K_{CD}=\langle1_C,T_r1_D\rangle\).
The pilot integrates these entries by using \(x=\sqrt t,y=\sqrt s\)
in the exact Gaussian radial density. The double angular
integral reduces to the integral of the angle kernel against
the triangular overlap of two equal intervals.

Assign exactly one label to each panel and exactly eight panels
to each label. Linearize the joint same-label indicators in
the objective \(\sum_{C,D}K_{CD}1_{\{\ell(C)=\ell(D)\}}\).
All pair decisions use the same label variables. The closest
simplex orientation on this grid can be taken on the angle mesh.
Indeed the overlap with a rotated reference is piecewise linear
between successive angle alignments, and the same holds after
each label permutation. Require disagreement of at least two
panels with every reference on this finite orbit, which is an
exact orbit distance threshold of \(1/12\) on this grid.

The floating-point pilot obtained the following numerical
optima, using the same balanced three-label model at both
correlations.
\[
 \begin{array}{c|c|c|c}
 r & S_r(T)&\text{best distant grid value}&
       \text{numerical gap}\\ \hline
 9/10 &0.790818245&0.769428935&0.021389309\\
 19/20&0.851419667&0.832903007&0.018516660
 \end{array}
\]
The mixed integer solver reported zero optimality gap on the
integrated numerical kernel. The aligned simplex numerical
values agreed with its exact stability within \(1.3\cdot10^{-12}\)
at both correlations. These tests are neither directed
integral enclosures nor bounds on arbitrary measurable
partitions. A positive mismatch on this grid is at least
\(1/12\), because the nearest reference may be chosen
on the grid and two distinct balanced labelings differ on
at least two panels.

[Polar-grid pilot and directed projection calculation](three_cell_exact_kernel_core_pilot.py)

## An exact obstruction to a generic projection charge

Let \(P\) be panel averaging on the two-annulus, twelve-sector
grid. For the normalized linear Hermite \(H(x)=x_1\) set
\(g=(I-P)H\). Since \(Pg=0\),
\[
 \langle g,(T_r-PT_rP)g\rangle
   =\langle g,T_rg\rangle
   \ge r\langle g,H\rangle^2
   =r\|g\|_2^4 .
\]
Thus \(\|T_r-PT_rP\|_{\rm op}\ge r\|g\|_2^2\).
The linear projection loss is explicit. Write
\(J(q)=\int_{\{R\ge\sqrt{-2\log q}\}}R\,d\gamma_2\), with
\(R=|x|\). The conditional radial means in the two annuli
are \(m_-=2[J(1)-J(1/2)]\) and \(m_+=2J(1/2)\). The
average squared cosine of their twelve sector centers is
\(1/2\), and their angular mean factor is
\(\sin(\pi/12)/(\pi/12)\). Consequently
\[
  \|g\|_2^2=1-\frac{m_-^2+m_+^2}{4}
                         \left(\frac{\sin(\pi/12)}{\pi/12}\right)^2
            =0.098580830767\ldots .
\]
For balanced label vectors, multiplying the operator-norm
error by \(2/3\) gives the standard generic projection charge.
The directed lower bounds on that charge are \(0.05914\)
at \(9/10\) and \(0.06243\) at \(19/20\).
Both exceed the observed grid comparison margin. This
obstruction concerns that generic error bound, independently
of how accurately the grid optimization is solved.
A relative transfer estimate such as (B17), or a richer
projection that retains within-panel linear Hermite data,
can avoid this specific linear-mode error.

## An exact upper bound on the margin near the local basin

An absolute strict margin for all balanced partitions outside
an orbit-distance cutoff \(\delta\) is at most \(2\delta^2\)
for sufficiently small \(\delta\), uniformly in \(0<r<1\).
To prove this, rotate the reference simplex by \(+\varepsilon\)
inside the median Gaussian disk and by
\(-\varepsilon\) outside it. Each slice remains exactly
balanced. The nearest simplex orbit distance is
\(\delta=3\varepsilon/(2\pi)\) for \(0<\varepsilon<\pi/3\).
Indeed the two rotated simplexes are separated by \(2\delta\)
in label distance and have equal radial weights. The triangle
inequality gives \(\delta\) as a lower bound for any fixed
reference, and the unrotated reference attains it.

Only mixed-radius pairs lose agreement. Write
\(a=2\pi/3\) and
\[
 A_\kappa(\alpha)
   =\int_{-\pi}^{\pi} e^{\kappa\cos\theta}
           \left(1-\frac{|\theta-\alpha|_{\rm circ}}{a}\right)_+
                   \frac{d\theta}{2\pi}.
\]
The distributional second derivative of the angular
tent gives
\[
 A_\kappa''(\alpha)
  =\frac{e^{\kappa\cos(\alpha+a)}+
         e^{\kappa\cos(\alpha-a)}-2e^{\kappa\cos\alpha}}{2\pi a}.
\]
In particular \(-A_\kappa''(\alpha)\le e^\kappa/(\pi a)\).
Evenness makes the first derivative vanish at zero.
Taylor's formula at the relative rotation \(2\varepsilon\),
followed by integration over the two ordered mixed-radius
regions, gives
\[
 S_r(T)-S_r(A^\varepsilon)
     \le\frac83\,\delta^2 I_r,\qquad
 I_r=\frac1d\int_{t<\log2<s}
             \exp\!\left(-\frac{t+s-2r\sqrt{ts}}d\right)\,dt\,ds,
        \quad d=1-r^2 .
\]
To bound \(I_r\), set \(x=\sqrt t,y=\sqrt s\) and \(v=y-x\) on
the mixed-radius region. For fixed positive \(v\), the interval
of possible \(x\) has length at most \(v\).
The exponential splits as \(e^{-v^2/d}e^{-2xy/(1+r)}\).
Using \(xy e^{-2xy/(1+r)}\le(1+r)/(2e)\) and the radial
Jacobian \(4xy\) gives \(I_r\le(1+r)/e\).
Therefore the deficit is at most \(16\delta^2/(3e)<2\delta^2\).

The mixed-radius integral also gives the exact second-order
coefficient by replacing \(e^\kappa\) by
\(e^\kappa-e^{-\kappa/2}\) in the upper-bound calculation.
Floating-point integration yields \(1.6694\) at \(9/10\)
and \(1.7612\) at \(19/20\), in units of \(\delta^2\).

The exact-kernel winner basin (LW3) excludes non-simplex
winners at aligned label distance at most \(10^{-1157}\)
on \([0.9,0.95]\). Its compact-core companion (LW5)
retains a relative error against the exact score cost.
The separate explicit \(3/4\) signed result
gives an aligned first-regret cutoff \(1/6400000000\) at
its stated rate. It does not transfer a radius to \(9/10\)
or \(19/20\).

The twist bound shows that an absolute test of all distant
competitors down to, for example, \(\delta=10^{-8}\)
can have margin at most \(2\cdot10^{-16}\), even with
the exact Gaussian kernel. The width restriction and finite
projection of the pilot cannot provide this margin.
A test restricted to actual score winners may avoid this
particular family of nonstationary transfers.

[Effective local comparison (B15)](POSITIVE_CORRELATION_CONTINUATION.md#an-effective-local-radius-from-truncated-normal-flux) ·
[Explicit local signed radius at three quarters](THREE_CELL_SIGNED_CONTACT_NORMALIZED_LOCAL.md)


## Effective bounded score-winner geometry at the two rates

Let \(A\) be an adjusted-score winner at \(r\) and align a reference
simplex \(T\). Write \(\delta=\gamma_2(A\ne T)\), \(d=1-r^2\),
and \(e_i=1_{A_i}-1_{T_i}\). The exact planar Mehler kernel
completed as a square in its source variable gives
\[
  \sup_y M_r(x,y)=d^{-1}e^{|x|^2/2},\qquad
  \sup_y |\partial_v M_r(x,y)|
       \le d^{-1}e^{|x|^2/2}
                (|x|+(ed)^{-1/2})\quad (|v|=1).
\]
Here \(e\) inside \((ed)^{-1/2}\) is the exponential constant.
For the derivative, write \(y=x/r+w\).
The derivative factor is \(v\cdot x+(r/d)v\cdot w\), and the
source Gaussian decays as \(e^{-r^2|w|^2/(2d)}\).
Its maximum weighted linear factor is \((ed)^{-1/2}\).
Since the signed pair transfer has total absolute mass at most
\(2\delta\), these estimates control the pair score deviations
and all their directional derivatives on each fixed ball.

On a forward reference facet use tangent coordinate \(s\in[1,2]\)
and normal coordinate \(0\le t\le1/10\) into the \(i\) side.
The reference score gap is at most \(k_r t\), where
\(k_r=\sqrt{2/\pi}\,r/\sqrt d\). This follows by omitting the
spectator restriction in the one-dimensional pair score
integral. If the centered price difference \(\beta_i-\beta_j\)
is larger than the score perturbation plus \(k_r\ell\), then
\(A_i\) loses on the whole strip of width \(\ell\le1/10\).
Its mass is at least \(c\ell\), where
\(c=e^{-401/200}/(2\pi)\).
For \(\delta<c/10\), applying the same argument on either
side gives
\[
  |\beta_i-\beta_j|\le C_\beta(r)\delta,\qquad
  C_\beta(r)=2e^{401/200}/d+k_r/c .                              \tag{ECP1}
\]
Indeed a width above \(1/10\) would force a mismatch exceeding
\(\delta\). For any smaller width the strip estimate bounds
the price excess by \(k_r\delta/c\).

For a reference winner \(T_i\), the pair score difference
toward \(j\) is at least
\[
        g_r(a)=\tfrac12\big[\Phi(2r a/\sqrt d)-1/2\big],
\]
where \(a\) is the signed distance to their reference plane.
In the exact pair score integral (CT2), restrict the integrating
normal variable to \(v\ge (r/\sqrt d)a\) and use that the
conditional spectator factor is then at least \(1/2\).
Consequently every actual transfer in \(B_R\) is within the
strip in which
\[
            g_r(a)\le \delta(2e^{R^2/2}/d+C_\beta(r)).           \tag{ECP2}
\]
This uses the actual adjusted winner equation, not an unrestricted
partition regularity assumption.

Take \(\delta\le10^{-6}\) and \(R=3\). The directed checker bounds
the strip widths by \(H=3/2000\) at \(r=9/10\) and \(H=1/500\)
at \(r=19/20\). On each forward ray collar
\(1/125\le s\le299/100\), \(|t|\le H\), the third label cannot
be a winner. In fact the reference winner there has distance at
least \((\sqrt3/2)s-H/2\) to its plane against the third label,
and the checker applies the same \(g_r\) bound to that
distance. At \(t=\pm H\) the winning pair has the two
opposite labels by (ECP2). Its reference normal derivative
is at least \((r/\sqrt d)\phi(rH/\sqrt d)\), by the derivative
formula in (CT3) with nonnegative tangent coordinate.
The reference tangent derivative has absolute value at most
\((r^2/d)H/\pi\): differentiate the spectator factor in the
pair score integral, bound its derivative by \(\phi(0)\),
and bound the remaining integral by
\(2\Phi(r|t|/\sqrt d)-1\).
The directed pair derivative perturbation bounds are
\(0.00417\) and \(0.00913\), respectively.
The nonzero normal derivative then gives a unique pair tie
graph along each collar, with the slopes bounded in the checker.

There is also a unique transverse triple point in \(B_3\) at
each of these two rates under the same label-distance condition.
Use the pair-score map with two contrasts \(i,3\) for \(i=1,2\).
Its reference Jacobian at zero has smallest singular value
\((r/\sqrt d)3/(4\sqrt\pi)\), by the simplex centroids.
The operator norm of the reference pair-map Hessian is bounded
by \(2r^2/d\), since for unit \(a,b\),
\(\mathbb E[(Z\cdot a)(Z\cdot b)-a\cdot b]^2\le2\).
The checker uses this and the score gradient error to show
that subtracting the actual pair map times the inverse reference
Jacobian from the identity is a contraction of the closed
ball of radius \(1/100\) into itself. Its center displacement
is bounded using (ECP1). The fixed point is rank two.
Outside that ball, a reference winner in \(B_3\) has at least
one pair-plane distance at least \(1/200\).
Equation (ECP2) therefore excludes a triple tie there.
These are bounded chart estimates conditional on label proximity.
A global exterior comparison and a local coercivity step are
still required to conclude winner isolation.

[Exact three-cell pair scores (CT2)–(CT3)](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth)
