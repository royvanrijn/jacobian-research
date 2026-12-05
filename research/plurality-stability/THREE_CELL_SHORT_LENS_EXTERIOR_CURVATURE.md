# Exterior curvature required by short lenses

The balanced removal test can charge the exact exterior score of a
short spectator lens. The Gaussian self contribution has a relative
factor of the squared longitudinal length. A separate cyclic
replacement handles any aggregate collection with equal chosen
label masses.

## A signed curvature term from the same label outside a lens

Use the notation of
[(BL4)](THREE_CELL_BALANCED_LENS_REMOVAL.md#balance-repair-by-translation-at-an-arbitrary-interior-rate).
Let \(A\) be an actual balanced planar maximizing partition at
\(0<r<1\). Let \(S\) be a lens of label \(k\) between its rivals
\(i,j\), and \(m=\gamma_2(S)>0\).
Use \(h=\sqrt{1-r^2}\) and write its coordinates as
\(x=x_0+h(tu+nv)\) for orthonormal \(u,v\), with
\(|x_0|\le M_0\). Suppose the full lens and its two junctions
lie in \(\Omega=\overline B_{Rh}(x_0)\), and let
\(I=[a,b]\) be its interval of longitudinal coordinates, of
length \(\ell=b-a\).

Assume that the equality curve of the two adjusted rival scores
is a \(C^2\) graph \(x(t)=x_0+h(tu+n(t)v)\) in the lens, with
\(|n'|\le s\) and \(|n''|\le k_0\). It passes through both
junctions. Assume that \(V_k-V_i\) is nondecreasing and
\(V_k-V_j\) is nonincreasing in the normal coordinate on the
lens fibers. Swapping the rival names or reversing the normal
is allowed. These conditions guarantee that the maximum of the
regret against the better rival on a fiber is attained on
\(x(t)\). In particular they hold in the nearly collinear
short-junction chart when those two ordered normal
derivatives have their stated signs.

Define the exterior field
\[
       B(t)=(T_r1_{A_k\setminus S})(x(t)),\qquad
       \Gamma=\sup_{t\in I}[-B''(t)]_+ .
\]
The derivatives here use the noise-coordinate \(t\), and no
derivative of a lens indicator is needed. The rival equality
curve itself depends only on the sources outside \(S\), since
both rival indicators vanish inside \(S\).
Write
\[
 K=2R+\frac{h M_0}{1+r},\qquad
 A_0=r^2(1+s^2)+rKk_0,\qquad
 M_-=\inf_{\Omega^2} M_r(x,y),\quad M_+=\sup_{\Omega^2} M_r(x,y),
\]
where \(M_r\) is the relative Mehler kernel against Gaussian
measure. Suppose the mass condition of (BL4) holds for a
bound \(M\) with \(S\subset B_M\) and least singular value
\(\sigma\) of the actual first-moment matrix. Put
\(C_{\mathrm{tr}}=8(2M+1)/\sigma+64/\sigma^2\).
Then
\[
  \Gamma\ \ge\
   \frac{8m}{3\ell^2}
       \left[\frac32M_--C_{\mathrm{tr}}
                  -\frac38 \ell^2 A_0 M_+\right].         \tag{LX1}
\]
The estimate allows the exact physical quadratic repair coefficient
of (BL1) in place of \(C_{\mathrm{tr}}\) when its hypotheses hold.

To prove this, let \(P(t)=(T_r1_S)(x(t))\).
For \(x(t),y\in\Omega\), put \(z=(y-rx(t))/h\) and
\(\chi=tu+n(t)v\). The conditional Gaussian formula gives
\[
 \frac{\partial_t^2 M_r(x(t),y)}{M_r(x(t),y)}
       =r^2(z\cdot\chi')^2-r^2|\chi'|^2+r z\cdot\chi'' .
\]
Since \(|z|\le K\), it follows that \(-P''\le A_0 M_+m\).
On the rival equality curve the spectator gap satisfies
\[
 F(t)=V_k(x(t))-\tfrac12(V_i(x(t))+V_j(x(t)))
    =\tfrac32(B(t)+P(t))-\tfrac12-\beta_k
                           +\tfrac12(\beta_i+\beta_j).
\]
In particular \(F(a)=F(b)=0\), and
\(-F''\le\tfrac32(\Gamma+A_0M_+m)\).
Convex comparison against a quadratic with these endpoints
gives \(F(t)\le (3/4)(\Gamma+A_0M_+m)(t-a)(b-t)\).
On a lens fiber, to one side of the rival equality the gap
to one rival decreases, and to the other side the gap to the
other rival decreases. Hence the best-rival gap everywhere
in \(S\) is at most \(\sup_I F\). The integrated regret
therefore satisfies
\[
      2P(S)\le \frac38\ell^2m(\Gamma+A_0M_+m).
\]
As \(C(S,S)\ge M_-m^2\), substitution into (BL4) proves (LX1).

For example, assume \(r\ge9999/10000\), \(M_0\le1\),
\(R\le1/10\), \(\sigma\ge3/8\), \(s\le1/5\) and \(k_0\le1\).
Use \(M=2\). The mass condition of (BL4) holds because
\(m\le R^2h^2/2<10^{-6}\) and its permitted threshold is
greater than \(1/200\) for these \(M,\sigma\).
Here \(K<.23\), \(A_0<1.28\), \(C_{\mathrm{tr}}<563\),
and \(\ell\le2R\le1/5\).
Also \(M_->.97h^{-2}\) and \(M_+/M_-<1.1\).
Indeed \(M_r(x,y)=h^{-2}\exp((|y|^2-|y-rx|^2/h^2)/2)\),
with \(|y-rx|/h\le K\) throughout \(\Omega^2\).
The variation in \(|y|^2/2\) is at most
\(2M_0hR+h^2R^2/2\).
Thus the bracket in (LX1) exceeds \(1.35M_-\), giving
\[
                    \Gamma\ \ge\ \frac{3m}{h^2\ell^2}.    \tag{LX2}
\]
In particular a convex exterior spectator field along the
rival equality arc excludes these lenses even as \(\ell\to0\).
All terms of the lens's own Gaussian score have already been
paid in this test. If the equality arc is straight with
unit noise-coordinate tangent, its negative curvature has the
formula
\[
 -B''(t)=r^2\int_{A_k\setminus S}
                  [1-((y-rx(t))\cdot u/h)^2]\,
                         M_r(x(t),y)\,d\gamma_2(y).
\]
In that case (LX2) requires a same-label exterior source
within one noise standard deviation in the tangential
projection about some conditional center. Sources farther
away in that projection give the favorable sign.

## A balanced cyclic cluster comparison

For any \(0<r<1\) and any ordinary balanced three-cell
partition, choose \(S_k\subset A_k\) with a common Gaussian
mass and let \(S=\bigcup_k S_k\). Apply either of the two
nontrivial cyclic permutations of labels to every point
of \(S\), leaving the exterior unchanged. Each competitor
is exactly balanced. Inside \(S\) the two endpoint labels
are permuted jointly, so all agreements remain unchanged.
Across \(S,S^c\) the average of the two new agreements
uses the two rival labels with weights \(1/2\).
Consequently the mean of the two stability gains is exactly
\[
                   C(S,S^c)-3\sum_k C(S_k,A_k\setminus S).
                                                               \tag{LX3}
\]
This identity retains all interactions between the chosen
pieces, including pieces separated by a distance much smaller
than \(h\). At an actual maximizing partition the expression
in (LX3) is nonpositive.

For instance if \(S\) is contained in the union of three strips
of widths \(h/5\), with arbitrary directions and locations,
a conditional Gaussian lies in \(S\) with probability at most
\(3\phi(0)/5<.24\). If its external same-label pairings sum to
at most \(\gamma_2(S)/4\), one of the cyclic competitors gains
more than \(.01\gamma_2(S)\). The chosen subsets may be unions
of lens pieces of their respective labels, and this test has
no balance-repair cost. It requires capturing a sufficiently
large share of the same-label recurrence inside the common
cluster. The
[fixed-window lens obstruction](THREE_CELL_BALANCED_SHORT_LENS_CLUSTER_OBSTRUCTION.md)
shows why optimizing only over the separate small junction
windows cannot supply this capture.

## Sharper translation repair for a short-lens removal

There is a smaller translation repair cost for this specific
whole-lens transfer. Keep the hypotheses for the repair in
(BL4), let \(Q=2\sqrt2\,m/\sigma\), and set
\[
  \Theta=\exp[-M Q-(2M Q+Q^2)/(1+r)] .
\]
Then the short-lens inequality strengthens to
\[
 \Gamma\ \ge\ \frac{8m}{3\ell^2}
 \left[
   \frac32\Theta M_-
   -\frac{4\phi(0)h}{1+r}\,\frac Qm
   -\frac{10}{3}e^{-MQ}\frac{Q^3}{m^2}
   -\frac38\ell^2 A_0 M_+
 \right].                                                   \tag{LX4}
\]

Let \(B\) result from sending \(S\) to its better rivals, as in
(BL4), and let \(d=1_B-1_A\). The repair translation \(q\) in
that proof satisfies \(|q|\le Q\): its fixed-point map has
Lipschitz constant at most \(1/2\) and its value at zero has
norm at most \(\sqrt2\,m/\sigma\).
For a partition \(C\) put
\(\mathscr F(C)=S_r(C)-2\beta\cdot\boldsymbol\gamma(C)\).
The translation derivative at \(A\) is zero. Its price-adjusted
translation Hessian is nonnegative by the translation equation
\(rK(v\cdot N)=a(v\cdot N)\) in the exact second variation.
In fact the price-adjusted stability second derivative is
\(-2Q_0(v\cdot N)=2(1-r)\|v\cdot N\|_a^2/r\).
[Translation equations (G1)–(G3)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)
The third derivative of \(\mathscr F(A+tv)\) for any unit
direction \(v\) has absolute value less than \(20\), uniformly
in \(t\). For the stability term the translated pair midpoint
has variance \((1+r)/2\ge1/2\), and the difference variable
is unchanged. The integrated absolute third derivative is
bounded by \(2\sqrt2\,\mathbb E|Z^3-3Z|<12\) for scalar
standard Gaussian \(Z\), using \(\mathbb E|Z^3-3Z|<4\).
The mass term costs less than \(8\) because
\(\|\beta\|_\infty\le1\). Taylor's theorem gives
\[
          \mathscr F(A+q)-\mathscr F(A)\ge-\tfrac{10}{3}|q|^3 .
\]

Compare \(A+q\) to \(B+q\) using the same change \(d(x)\) in
untranslated coordinates. The moved score is exactly
\[
              T_r 1_{A+q}(x+q)
                   = T_r1_A(x-(1-r)q/r).
\]
Every pair contrast has Lipschitz constant at most
\(2r\phi(0)/h\). The pointwise price-adjusted linear regret of
the original transfer was nonnegative, and
\(\phi_2(x+q)/\phi_2(x)\le e^{M|q|}\) on \(S\).
Thus the moved linear term in the gain is bounded below by
\[
             -2e^{M|q|}P(S)
                  -\frac{4\phi(0)h}{1+r}e^{M|q|}m|q| .
\]
All pairwise transfer dot products \(d(x)\cdot d(y)\) on
\(S^2\) are one or two, since all changed points start in
the same spectator label. The joint Gaussian density ratio
under the common shift is
\(\exp[-((x+y)\cdot q+|q|^2)/(1+r)]\). Its lower bound on
\(S^2\) is \(e^{-(2M|q|+|q|^2)/(1+r)}\).
The moved quadratic gain is therefore at least
\((3/2)e^{-(2M|q|+|q|^2)/(1+r)}M_-m^2\).
Use maximality against the balanced \(B+q\), replace
\(|q|\) by \(Q\), and apply the same bound on \(P(S)\)
in terms of \(\Gamma\) used in (LX1). This proves (LX4).

In particular, keep the geometric and moment assumptions of
(LX2) and lower its rate hypothesis to \(r\ge22/25\).
Then \(h<.475\), \(m<.001129\), \(Q/m<7.55\) and \(Q<.009\).
The (BL4) mass condition holds as before with \(M=2\).
The kernel bounds give \(K<.453\), \(A_0<1.5\),
\(M_->.89h^{-2}\) and \(M_+/M_-<1.25\).
The bound \(Q<.009\) gives \(\Theta>.96\).
The second and third terms in the bracket of (LX4) cost
less than \(3.06\) and \(1.62\), respectively.
The final term costs less than \(.029M_-\).
Since \(h^2\le .2256\), the bracket is greater than
\[
             (1.44-.029)M_- -4.68 > .22 M_-.
\]
It follows that
\[
                        \Gamma\ \ge\ \frac{m}{2h^2\ell^2}.  \tag{LX5}
\]
Thus a convex exterior spectator score along the rival wall
excludes the stated short lenses throughout \([.88,1)\).
This is a conditional topology exclusion on actual balanced
maximizers and does not assume a coarse simplex fit.

The contraction step permits a tighter choice of \(Q\) in
(LX4). In fact its Lipschitz bound in the radius-\(4m/\sigma\)
repair ball is at most \(\eta=(\sqrt2 M+8/\sigma)m/\sigma\).
For \(\eta\le1/2\), the same fixed point satisfies
\[
                        |q|\le Q=\frac{\sqrt2m}{\sigma(1-\eta)}.
\]
Every subsequent estimate in (LX4) remains valid with this
choice. In the geometry of (LX2), take \(r\ge4/5\) and
use the improved physical support bound \(M=11/10\).
Then \(h\le .6\), \(m\le .0018\), \(\eta<.11\),
\(Q/m<4.24\), \(Q<.008\) and \(\Theta>.98\).
The remaining bounds are
\[
 K<.534,\quad A_0<1.58,\quad M_->.85h^{-2},
                 \qquad M_+/M_-<1.35.
\]
These follow by the same kernel ratio estimate as in (LX2).
The second and third terms of (LX4) cost less than
\(2.27\) and \(.46\), and the last costs less than
\(.033M_-\). Thus its bracket exceeds
\[
 (1.47-.033)M_- - 2.73 > .28M_- ,
\]
using \(h^2\le .36\). This yields the stronger explicit
\(\Gamma\ge .6m/(h^2\ell^2)\) for \(r\ge4/5\).

A narrower noise-coordinate core extends the test further.
For \(r\ge7/10\) and \(R\le1/100\), keep the rest of the
hypotheses of (LX2) and \(M=11/10\).
Now \(h<.715\), \(m<.000026\), \(\eta<.0016\),
\(Q/m<3.78\), \(Q<.0001\), \(\Theta>.999\).
Also \(K<.441\), \(A_0<1.49\), \(M_->.90h^{-2}\) and
\(M_+/M_-<1.13\).
The two repair terms cost less than \(2.55\) and \(.005\),
and the final term costs less than \(.0003M_-\).
With \(h^2\le .51\), the bracket exceeds
\((1.4985-.0003)M_- -2.555>.05M_-\).
In particular \(\Gamma\ge m/(10h^2\ell^2)\) in this narrower
class. These bounds require the signed exterior curvature
hypothesis to exclude an actual lens.

## Aggregate interaction of many short lenses

Consider a finite or countable disjoint family of lenses
\((S_j)\) of the same label \(k\), each satisfying the
\(r\ge4/5,\ R\le1/10\) hypotheses above. Use the same
notation \(m_j,\ell_j\) on each chart and put
\[
 m_{\mathrm{tot}}=\sum_jm_j,\qquad
 B_{\mathrm{bg}}=T_r1_{A_k\setminus\bigcup_j S_j}.
\]
Define \(\Gamma_{j,\mathrm{bg}}\) as the supremum of the
negative part of the second derivative of \(B_{\mathrm{bg}}\)
along the \(j\)-th rival equality graph, in its noise
coordinates. Then
\[
 .6\,\frac{m_j}{\ell_j^2}
 \ \le\ h^2\Gamma_{j,\mathrm{bg}}
                +4.1(m_{\mathrm{tot}}-m_j).               \tag{LX6}
\]
Consequently
\[
 \left(.6-4.1\sum_j\ell_j^2\right)m_{\mathrm{tot}}
 \ \le\ h^2\sum_j\ell_j^2\Gamma_{j,\mathrm{bg}} .            \tag{LX7}
\]
If the remaining spectator field is convex on these graphs,
any nonempty family must satisfy
\(\sum_j\ell_j^2\ge6/41\). In particular the sum of its
physical tangential spans is at least \(h\sqrt{6/41}\).
This conclusion allows interactions among the lenses and
does not impose a separation or a bound on their number.
The spans need to be related to a chosen artificial arm
before using this as a bound on its missing arclength.

Indeed for any \(y\in\mathbb R^2\), with \(z=(y-rx)/h\),
the Mehler density has the exact square completion
\[
 M_r(x,y)=h^{-2}\exp(|x|^2/2)
                         \exp(-|rz-hx|^2/2).
\]
On each chart \(|x|\le1.06\), \(h|x|\le.636\),
\(|\chi'|^2\le1.04\) and \(|\chi''|\le1\).
The differentiated kernel formula above gives
\[
 [-\partial_t^2 M_r(x(t),y)]_+
   \le h^{-2} e^{1.06^2/2}(1.04+e^{-1/2}+.636)
   <4.1h^{-2}.
\]
Here \(r|z|\le|rz-hx|+h|x|\), and
\(\sup_{b\ge0}b e^{-b^2/2}=e^{-1/2}\).
Hence the maximum negative exterior curvature on the
\(j\)-th chart is at most \(\Gamma_{j,\mathrm{bg}}\)
plus \(4.1h^{-2}\sum_{a\ne j}m_a\).
The proved bound \(\Gamma_j\ge.6 m_j/(h^2\ell_j^2)\)
gives (LX6). Sum after multiplying by \(\ell_j^2\)
and discard the nonnegative term \(4.1\sum_j\ell_j^2m_j\)
to get (LX7). In a countable family the kernel derivatives
are dominated by a bounded polynomial times the same
Gaussian in \(rz-hx\), so the source decompositions are
valid by dominated convergence. The conclusion when
\(\sum_j\ell_j^2\) is infinite is immediate.

## A geometric sufficient condition for convex background

Use physical coordinates \((x_t,x_n)\) along and normal to
the positive reference pair ray. Suppose the remaining
spectator source in (LX7) is supported in the backward
reference sector
\[
                      y_t\le-|y_n|/\sqrt3 .
\]
This need only be a subset of the sector. Suppose each
rival equality arc has longitudinal direction given by
that reference ray, satisfies \(|x_n|\le \zeta x_t\), and
has \(x_t>0\). For a source in the sector put
\(a=(r x_t-y_t)/h\) and \(z=(y-rx)/h\). Then
\[
 |z_n|\le(\sqrt3+\zeta)a,\qquad |z|\le(2+\zeta)a .
\]
The bound on \(|z|\) follows by decomposing its normal
component into the backward cone contribution and the
shift \(r|x_n|/h\le\zeta a\).
With \(c=1-s(\sqrt3+\zeta)>0\) the second derivative of
the relative kernel on the arc is therefore at least
\[
 M_r(x(t),y)\,
 \left\{r^2\big[c^2a^2-(1+s^2)\big]
                       -r k_0(2+\zeta)a\right\}.
\]
Thus background convexity follows whenever \(r x_t/h\)
is at least the positive root of
\[
       c^2a^2-\frac{k_0(2+\zeta)}{r}a-(1+s^2)=0
\]
throughout the arc. For example, \(s\le1/5\), \(k_0\le1\),
\(\zeta\le1/20\) and \(r\ge4/5\) allow the simple cutoff
\(r x_t/h\ge8\). Indeed \(c>.64\), and the quadratic
\(.64^2a^2-(2.05/.8)a-1.04\) is positive and increasing
on \([8,\infty)\).

For a straight arc in that direction one may use
\(s=k_0=0\) and \(r x_t/h\ge1\). More generally for a
straight arc, any remaining source with tangential distance
at least \(h\) from the conditional center contributes a
convex kernel term, regardless of its transverse location.
The required containment of the remaining same-label sources
is a geometric entry condition, separate from the
short-lens comparison.
