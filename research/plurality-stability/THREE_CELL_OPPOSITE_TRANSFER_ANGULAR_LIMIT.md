# Opposite transfers in the full angular comparison

Consider circular mass profiles of the form
\(p(u)=(1/3+x(u),1/3-x(u),1/3)\), where \(u>0\) is physical
radius and angles in this note are in radians. Compatibility removes
a positive quadratic discrepancy from independent arc alignment.
At the noise scale the leading gap caused by using a single shared
partition, beyond optimization over each full pair, has order six
at small slopes.

## One pair at the noise length

Let \(\epsilon=\kappa^{-1/2}\) and write the width change as
\(q-p=\epsilon(H,-H,0)/(2\pi)+o(\epsilon)\).
Use the interior base mass and the full two-circle optimum of (AK1).
Write \(Z\sim N(0,1)\), \(g(v)=\mathbb E|v+Z|\),
\[
 \psi(a)=\phi\!\left(\Phi^{-1}((1+a)/2)\right),\qquad -1<a<1,
\]
and extend \(\psi\) by zero at the two endpoints.
The leading disagreement, with normalizing factor \(\epsilon/(2\pi)\),
is \(Q(H)=Q_{\{12,23,31\}}(H,-H,0)\), and is given by
\[
 Q(H)=\max_{0\le a\le1/2}\left[
    2a|H|+2\psi(2a)+
    \begin{cases}
       4\psi(a),& 0\le a\le1/3,\\
       2\psi(4a-1)+2\psi(1-2a),&1/3\le a\le1/2.
    \end{cases}\right].                                      \tag{OT1}
\]
To see this, take \(H\ge0\). The dual in (AK1) is concave in the
prices \(\lambda\), since each \(B_e\) is a negative convex conjugate.
The dual objective is invariant under negating the prices and
interchanging labels 1 and 2. Average these two configurations to
obtain prices \((-a,a,0)\). Symmetry under exchange then allows
\(a\ge0\). The oscillation constraint is \(2a\le1\).
The multiplier interval in (AK1) becomes \([2a-1,1-2a]\). By
evenness and concavity of \(\psi\), the edge \(12\) uses \(t=0\),
giving \(2\psi(2a)\). For edge \(13\) the unconstrained midpoint is
\(t=-a\). It is feasible for \(a\le1/3\), giving \(2\psi(a)\).
Otherwise the maximizing point is the lower endpoint \(2a-1\).
This gives \(\psi(4a-1)+\psi(1-2a)\). The edge \(23\) has the
same optimum by symmetry. [Full noise-scale pair limit (AK1)](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md#the-full-angular-optimum-at-the-noise-scale)

For consecutive arcs the limiting cost is
\[
 C(H)=\min_c \left[g(H-c)+2g(c)\right]
     =\max_{0\le a\le1/2}
        \left[2aH+2\psi(2a)+4\psi(a)\right] \qquad(H\ge0).     \tag{OT2}
\]
Indeed two endpoint displacements coincide and the third differs
from them by \(H\). As in (AK1), any consecutive pair with bounded
scaled disagreement has \(O(\epsilon)\) zero-shift discrepancy.
The positive base widths force its endpoints to match in cyclic
order, with differences \(O(\epsilon)\). Each shifted endpoint
then contributes \(g\) at its normalized displacement, by the
halfline limit. Conversely the three displacements realizing the
minimum may be imposed on any consecutive base partition of width
\(p\), giving the desired width changes. An \(o(\epsilon)\) change
of the endpoint displacements handles the residual changes in \(q\).

The minimizing \(c\) satisfies \(g^{\prime}(H-c)=2g^{\prime}(c)\).
The dual variable \(a=g^{\prime}(c)\) thus solves
\[
 H=\Phi^{-1}((1+2a)/2)+\Phi^{-1}((1+a)/2).
\]
Using \(g(v)=vg^{\prime}(v)+2\phi(v)\) at this critical point gives (OT2).
The function of \(a\) defining \(H\) is strictly increasing from
zero to infinity. Its \(a=1/3\) value is
\[
 H_*=\Phi^{-1}(5/6)+\Phi^{-1}(2/3).
\]
Strict concavity of \(\psi\) makes the optimizer in (OT2) unique.
In (OT1) the penalized objective is strictly less than the one in
(OT2) on \(a>1/3\), since the constrained third-label multiplier
excludes the strict unconstrained optimizer. Consequently \(Q(H)=C(H)\)
exactly for \(0\le H\le H_*\), and \(Q(H)<C(H)\) for \(H>H_*\).
These statements also hold with \(H\) replaced by \(|H|\).

The independently aligned three labels have limiting disagreement
\(I(H)=g(0)+2g(H/2)\). Each proper matched arc pair has two endpoints
with opposite width displacement in centered coordinates. The
halfline calculation gives \(g(H/2)\) for each of the first two
labels, counting the two endpoints with the factor \(1/2\), and
\(g(0)\) for the unchanged third label. In particular (OT1) gives
\[
 Q(H)-I(H)=\frac{\phi(0)}6 H^2+O(H^4)\quad(H\to0).             \tag{OT3}
\]
Here \(c=H/3+O(H^3)\) in (OT2) and
\(g(v)=g(0)+\phi(0)v^2+O(v^4)\).
The arc calculation and rearrangement give \(Q(H)\ge I(H)\) for
all \(H\).

## Exact shared perimeter and alignment loss

Assume \(x\) is locally absolutely continuous,
\(|x|<1/3\) almost everywhere, and write \(B(u)=2\pi u x^{\prime}(u)\).
The case with a zero label on a set of radii also has the binary
density in (PF2) there. We give the loss formulas for the
three-positive case. Set
\[
 \begin{split}
 w(u)&=\frac{e^{-u^2/2}}{2\pi},\\
 F(B)&=\min_c\left[\sqrt{1+(B-c)^2}+2\sqrt{1+c^2}\right],\\
 L(B)&=1+2\sqrt{1+B^2/4}.
 \end{split}
\]
For \(b=(B,-B,0)\), the cheapest doubled path in (PF1) costs
\(2+\sqrt{4+B^2}\), while \(F(B)\le2+\sqrt{1+B^2}\). Thus the
three-arc construction in (PF2) gives the exact infimal Gaussian
perimeter \(\int wF(B)\) for every such profile with finite
\(\int wF(B)\). There is no restriction on the size of \(B\).
Three independent centered arcs at the same profile have summed
cell perimeter divided by two equal to \(\int wL(B)\).
Their individual endpoint velocities have magnitudes
\(|B|/2,|B|/2,0\), respectively, counting both boundaries of
each arc before dividing by two. [Polar slicing, flux and
construction (PF1)–(PF2)](THREE_CELL_POLAR_PERIMETER_FLOW.md#polar-flux-and-a-perimeter-lower-bound)

Let \(D(B)=F(B)-L(B)\). It is even and strictly increasing for
\(B>0\). Indeed, with \(v(a)=a/\sqrt{1-a^2}\), the optimality
equation is \(B=v(a)+v(a/2)\) and \(F^{\prime}(B)=a\).
Since \(B<2v(a)\), \(a>L^{\prime}(B)=B/\sqrt{4+B^2}\).
As \(B\to\infty\), \(a\to1\), the minimizing \(c=v(a/2)\) tends
to \(1/\sqrt3\), and
\[
  D(B)=\frac{B^2}{12}+O(B^4)\quad(B\to0),\qquad
  D(B)\longrightarrow\sqrt3-1\quad(|B|\to\infty).
\]
For the small-\(B\) expansion use \(c=B/3+O(B^3)\).
An explicit lower bound is
\[
              D(B)\ge \frac{\min(B^2,1)}{24\sqrt2}.             \tag{OT4}
\]
For \(|B|\le1\), write the endpoint velocities
\(z=(B-c,-c,-c)\) and \(f(t)=\sqrt{1+t^2}\).
The aligned cost is \(\sum_j f((z_j-z_{j-1})/2)\).
The difference from \(\sum_j f(z_j)\) is a sum of midpoint
convexity gaps with factor \(1/2\), using \(f(-z_j)=f(z_j)\).
Each gap contributes at least
\((1+B^2)^{-3/2}(z_j+z_{j-1})^2/8\) after this factor, since
\(0\le c\le B\) for \(B\ge0\). The sum of those squares is at
least \(\sum_j(z_j-z_{j-1})^2/3=2B^2/3\), as is seen by
separating the common mean. This gives
\(D(B)\ge (1+B^2)^{-3/2}B^2/12\).
Monotonicity then supplies the bound when \(|B|\ge1\).

Write \(S^*_\rho(p)\) for the supremum among ordinary planar
realizations with profile \(p\), and \(I_\rho(p)\) for the
independently aligned arc envelope. The sharp moving-partition and
fixed-set perimeter limits give
\[
 \lim_{\rho\uparrow1}
 \frac{I_\rho(p)-S^*_\rho(p)}{\sqrt{1-\rho^2}}
       =\sqrt{\frac2\pi}\int_0^\infty w(u)D(B(u))\,du .           \tag{OT5}
\]
The independently aligned sets may overlap. The fixed-set limit
still applies to each of their three indicator self-energies,
whose masses sum to one. If \(B\) has finite \(\int wB^2\), the
coefficient in (OT5) is quadratic to leading order when the
profile varies as \(x\mapsto t x\) and \(t\to0\) after the
high-correlation limit. Use \(D(B)\le B^2/3\), which follows
by trying \(c=B/3\), and dominated convergence.
This limit does not give a uniform threshold for varying profiles.
[Moving-partition limit (PF3)](THREE_CELL_POLAR_PERIMETER_FLOW.md#exact-leading-stability-over-all-realizations-of-a-profile)

## Loss beyond the full two-circle optimum

For this comparison assume also that \(x\) is globally Lipschitz
and stays a fixed distance from \(\pm1/3\). A Lipschitz \(x\) is
differentiable almost everywhere. Let \({\cal U}_\rho(p)\) denote
the envelope optimizing each pair of circles for its own full
angular kernel. In the notation above,
\[
 \lim_{\rho\uparrow1}
 \frac{{\cal U}_\rho(p)-S^*_\rho(p)}{\sqrt{1-\rho^2}}
       =\int_0^\infty w(u)W(B(u))\,du,\qquad
 W(B)=\sqrt{\frac2\pi}F(B)-\mathbb E Q(BZ).                       \tag{OT6}
\]
To justify the extra limit in (OT6), write \(d=1-\rho^2\)
and condition on first radius \(u\). A second radius has the
law \(s=|\rho u e_1+\sqrt d\,{\bf Z}|\) for a standard planar
Gaussian \({\bf Z}\). Almost surely at a differentiability point
\(u>0\),
\[
  (s-u)/\sqrt d\to {\bf Z}_1,\qquad
  \epsilon/\sqrt d=(\rho u s)^{-1/2}\to 1/u.
\]
Thus (AK1) gives pointwise convergence
\((1-U_\kappa(p(u),p(s)))/\sqrt d\to Q(B(u){\bf Z}_1)/(2\pi u)\).
For domination use common consecutive arcs of the prescribed
widths, whose raw disagreement is at most
\(C(\|p(s)-p(u)\|_1+\min(1,\kappa^{-1/2}))\).
The first term follows by fixing one endpoint and paying both
other endpoint shifts. The second follows by shifting the
resulting arcs against the circular kernel, whose first absolute
moment is \(O(\min(1,\kappa^{-1/2}))\) by its Gaussian bound.
On \(|{\bf Z}|\le u/(4\sqrt d)\) and \(\rho\ge3/4\), \(s\ge u/2\)
and the scaled bound is \(C(u+|{\bf Z}|+u^{-1})\), integrable
against Gaussian radial measure. Off this event, use \(1-U\le1\)
and integrate \(e^{-u^2/(32d)}u e^{-u^2/2}/\sqrt d\), which is
\(O(\sqrt d)\). Consequently the limit of
\((1-{\cal U}_\rho(p))/\sqrt d\) is \(\int w\,\mathbb E Q(BZ)\).
Subtract from the exact constrained partition limit (PF3).

The function \(W\) is strictly positive for \(B\ne0\).
Indeed \(\mathbb E g(vZ)=\sqrt{2/\pi}\sqrt{1+v^2}\), so
\(\sqrt{2/\pi}F(B)\) is the cost of choosing one linear shift
\(c_B Z\) at all normalized radial displacements. The pointwise
optimum \(C(BZ)\) can only improve this. It improves strictly
in the further comparison with \(Q(BZ)\), by (OT1)–(OT2) on
the event \(|BZ|>H_*\).

In fact
\[
 W(B)=\frac{2\phi(0)}{729}B^6+O(B^8)\quad(B\to0),
 \qquad
 W(B)\longrightarrow\sqrt{\frac2\pi}(\sqrt3-1)
                    \quad(|B|\to\infty).                     \tag{OT7}
\]
For the small-\(B\) formula the optimizers of \(F(B)\) and \(C(H)\)
respectively satisfy
\[
 c_B=B/3-B^3/27+O(B^5),\qquad
 c_*(H)=H/3-H^3/81+O(H^5).
\]
These follow by expanding their first derivative equations at zero.
Their difference \(c_B Z-c_*(BZ)\) equals
\(B^3(Z^3-3Z)/81+O(B^5(|Z|+|Z|^5))\).
For \(|Z|\le |B|^{-1/4}\) use \(Q(BZ)=C(BZ)\) and Taylor expand
the cost at the minimizing \(c_*(BZ)\). Its half-second derivative
there is \(3\phi(0)+O(B^2(1+Z^2))\), also valid along the
segment to \(c_B Z\). The contribution outside the event is
smaller than any power of \(|B|\), since all objectives grow
at most linearly in \(|BZ|\). Since
\(\mathbb E(Z^3-3Z)^2=6\), the coefficient is \(2\phi(0)/729\).
For the large-\(B\) formula, (OT1) gives
\(Q(H)-|H|\to g(0)\). The choice \(a=1/2\) gives the
limiting lower bound, while any sequence of maximizing \(a\)
must tend to \(1/2\) by the term \(2a|H|\). The difference
is uniformly bounded, for example by \(3g(0)\) using (OT2).
Apply dominated convergence to \(Q(BZ)-|BZ|\) and use
\(F(B)-|B|\to\sqrt3\).

Thus the exact pair comparison already captures the quadratic
loss from independent arcs in this opposite-transfer class.
The additional cost of using a shared partition persists at
large slopes, while at small slopes it starts only at sixth
order in the leading high-correlation coefficient.

## Fast radial variations rule out a Lipschitz-uniform remainder

Use Gaussian radial probability \(d\mu(u)=u e^{-u^2/2}\,du\)
and \(p=(1/3+x,1/3-x,1/3)\). Fix a smooth cutoff \(\zeta\)
supported in \((1,2)\) and equal to one on a subinterval
\(J\) of positive length. Choose a smooth \(\chi\) supported
in \((1,2)\setminus J\) with \(\int\chi\,d\mu=1\). For any
fixed \(a>0\), define
\[
  x_n(u)=\frac{a}{n}\zeta(u)\sin(nu)-m_n\chi(u),\qquad
  m_n=\frac{a}{n}\int\zeta(u)\sin(nu)\,d\mu(u).
\]
Integration by parts gives \(m_n=O(a/n^2)\).
The profiles have exact balance, stay uniformly inside the
width triangle for sufficiently large \(n\), and have uniformly
bounded Lipschitz constants. They differ from \(1/3\) only in
the fixed annulus. On \(J\), the flux is
\(B_n(u)=2\pi u a\cos(nu)\), so (OT4) gives
\[
 \liminf_n\int w(u)D(B_n(u))\,du>0.
\]
Indeed the set \(|\cos(nu)|\ge1/2\) occupies a uniform positive
fraction of \(J\) for all sufficiently large \(n\). Continuity
and strict positivity of \(W\) away from zero give the same
positive lower bound with \(W\) in place of \(D\).

At the same time, for every \(\rho\in(0,1)\),
\[
 0\le {\cal U}_\rho(p_n)-S^*_\rho(p_n)
 \le I_\rho(p_n)-S^*_\rho(p_n)
 \le 8\int |x_n|\,d\mu.                                    \tag{OT8}
\]
To see the last estimate, begin with the three equal sectors.
For the aligned envelope, center each label separately and
change its width. The sum of the three indicator \(L^1\)
differences is \(2\int |x_n|\,d\mu\). For an ordinary realization,
keep both endpoints of label 3 and move the common endpoint
of labels 1 and 2, which has the same indicator distance from
the equal sectors. For each of these comparisons, Markov
contraction gives
\(|\langle f,T_\rho f\rangle-\langle g,T_\rho g\rangle|
 \le2\|f-g\|_1\) for the corresponding indicators. This proves
(OT8) by comparing the envelope and the ordinary realization
to the equal sectors.

Take \(d_n=1-\rho_n^2=1/n\). Both gaps in (OT8)
divided by \(\sqrt{d_n}\) are \(O(n^{-1/2})\).
Their proposed limits in (OT5) and (OT6) have a fixed
positive lower bound. Thus no remainder tending to zero
uniformly can depend only on a Lipschitz bound, an interior
width margin and the fixed annulus. An estimate through the
radial difference quotient needs quantitative control of
variations of the derivative at the noise length. For example
on an interval where \(x\) is \(C^{1,\alpha}\), its difference
quotient over an increment \(h\) differs from its derivative
by at most \([x^{\prime}]_{C^\alpha}|h|^\alpha/(1+\alpha)\).
Controlling the angular pair optimum in (AK1) would require an additional estimate.

## Finite step profiles

Let \(x\) be piecewise constant on finitely many shells with
genuine jumps at \(0<u_1<\cdots<u_J<\infty\), and assume
all widths are positive on every shell. Use the ordinary
realization \(A^0\) which fixes both boundaries of label 3
and moves only the shared boundary of labels 1 and 2.

This realization attains the infimal constrained Gaussian
perimeter, and the sum of the independently aligned cell
perimeters divided by two gives exactly the same value,
\[
 P_{\min}(p)=\int_0^\infty 3w(u)\,du+
 \sum_{j=1}^J u_j e^{-u_j^2/2}|\Delta x_j|.                  \tag{OT9}
\]
Indeed inside each shell the circular slicing bound (PF1)
charges at least three radial-sheet crossings per radius.
At a jump circle the inner and outer traces of the label
indicators have the limiting prescribed widths of the two
shells. The trace mismatch is at least half the sum of
their absolute width differences, namely \(|\Delta x_j|\).
This follows from the one-sided \(L^1\) traces for finite-perimeter
sets at a smooth boundary, by taking the slices defining the
constant widths on each side. The Gaussian weight of the
unit-length circle in turn coordinates is
\(u_j e^{-u_j^2/2}\). The construction \(A^0\) attains each
of these lower bounds, since only labels 1 and 2 change
at the jump and the change is nested in those labels.
The independently centered arcs have nested traces within
each label and attain the same total after dividing by two.
[Polar slicing (PF1)](THREE_CELL_POLAR_PERIMETER_FLOW.md#polar-flux-and-a-perimeter-lower-bound)


By (PF3) and the fixed-region perimeter limit, these step profiles
satisfy
\[
  \lim_{\rho\uparrow1}
    \frac{I_\rho(p)-S_\rho^*(p)}{\sqrt{1-\rho^2}}=0.
\]
The two stored opposite-transfer examples at .97 and .98 are of this
type. Their finite-rate comparisons therefore use the existing
[angular bounds](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md).
