# Paired midpoint reserves with linked radial powers

The midpoint term in [the sharp pair bound](THREE_CELL_SHARP_ALIGNED_PAIR.md)
can retain the entire angular cap, including cosines below zero. The
expansion below keeps every term nonnegative before integrating it
against the original radial pair measure. A separate finite expansion
handles the two width hinges. At \(r=.95\) the resulting comparison
removes a positive trial value of the coarser comparison on a balanced
48-annulus profile, as verified in directed arithmetic.

## Angular caps at negative cosine

For a nondecreasing convex \(k\), subtract its convex truncation that
equals \(k\) up to \(c_0\) and its tangent afterward. With \(k(c)=e^{ac}\),
the remainder has the positive expansion
\[
 R(c)=e^{ac_0}\sum_{n\ge2}\frac{a^n}{n!}(c-c_0)_+^n ,
 \qquad -1\le c_0\le 0 .
\]
Each kernel \((c-c_0)_+^n\) is nondecreasing and convex. By (SD1)
each contributes a nonnegative midpoint reserve. For \(p,q\in\Delta_3\)
and \(s=(p+q)/2\), write \(B(s)=|s-(1,1,1)/3|^2\) and
\(\mu=\arccos(c_0)/(2\pi)\). The contribution of a kernel
\(R_0(c)\) supported on \(c\ge c_0\) is exactly
\[
 2\int_0^\mu R_0(\cos(2\pi u))
 \left[6 G_\dagger(u) B(s)+3(u-1/3)_+
             -\sum_i \bigl((u-s_i)_++(s_i+u-1)_+\bigr)\right]du .
 \tag{MP1}
\]
Here \(G_\dagger(u)=\min(u,1-2u)\) for \(0\le u\le1/2\).
To get (MP1), use
\((s_i-u)_+=s_i-u+(u-s_i)_+\) in the angular overlap formula
and use \(\sum_i s_i=1\). On \(u\le1/3\), this reduces to (AP5).
The extra constant term for \(u>1/3\) is needed even at equal widths.

## Linked radial powers

Write \(d=1-r^2\), \(W=d^{-1}e^{-r^2(t+t')/d}\),
\(a=2r\sqrt{tt'}/d\), and \(\nu(dt)=e^{-t}dt\). For \(c_0\le0\),
\[
 We^{ac_0}
 =d^{-1}e^{-(r^2-c_0r)(t+t')/d}
       \sum_{j\ge0}\frac{(|c_0|r/d)^j}{j!}
                      (\sqrt t-\sqrt{t'})^{2j}.
 \tag{MP2}
\]
Every factor in this sum is nonnegative. One may truncate in both
indices \(n\) and \(j\) for a lower bound on the total midpoint
reserve, using the nonnegativity of the **integrated angular reserve**
for each \(n\). The signed integrand in (MP1) need not be nonnegative
at every angle.

For \(j=0\) the new gamma law has shape \(1+n/2\) and scale
\(d_0=d/(1-c_0r)\). The coefficient multiplying its product law is
\[
 \frac{d_0^2}{d}\frac{(2r d_0/d)^n\Gamma(1+n/2)^2}{n!}.
\]
For \(j>0\) retain the change in radial pairing by expanding
\((\sqrt t-\sqrt{t'})^{2j}\). Every monomial still uses only
half-integer gamma moments of the two radii. The signed monomials
at a fixed \(j\) must be combined before using the lower bound.
This expansion recovers the original cap by increasing both
truncation orders. At \(c_0=-1\) the scale is \(1-r\), and the
normalized cap polynomial is \(\cos^{2n}(\pi u)\) after moving \(2^n\)
into the coefficient.

## Finite products for the width hinges

For \(g_u(w)=(u-w)_+\), the two-width Jensen gap is zero if both
widths are on the same side of \(u\). If \(v\le u\le w\), it is
\(\tfrac12\min(u-v,w-u)\). The upper hinge is the same formula
with complementary widths. Put \(A=(u-v)_+\) and \(C=(w-u)_+\).
Since \(A\le u\), clipping \(C\) to \(u\) preserves the minimum.
Divide \([0,u]\) into intervals \(I_j=[l_j,l_j+h_j]\), and use
\(f_j(y)=\min((y-l_j)_+,h_j)\). Then
\[
 0\le \min(A,C)-\sum_j \frac{f_j(A)f_j(C)}{h_j}
          \le \frac{\max_j h_j}{4}.                         \tag{MP3}
\]
Indeed the minimum is the sum of the minima of the two clipped
lengths on each interval. Replacing a minimum by the product
divided by the interval length is exact unless both lengths
are interior. At most one interval can have both interior, where
the error is at most \(h_j/4\). Apply this also with \(v,w\)
switched, and use it in both width hinges in (MP1).
This supplies a lower bound on the midpoint reserve even when
the resulting lower bound itself is negative. The extra terms are
finite products of one-width probes integrated against the same
radial law as the other terms.

For \(J\) equal intervals, the integrand error in (MP3) can occur
only if \(|2u-v-w|\le u/J\). Thus its integral over
\(0\le u\le\mu\) is at most \(\mu^2/(4J^2)\).
This estimate is for the single, unweighted minimum in (MP3).
An angular kernel weight can be included by multiplying by its
supremum on the same interval. Keeping the narrow angular range
also allows a relative estimate for each proposed profile.

Alternatively fix the width breakpoints across all \(u\), using a
partition of \([0,1/2]\), and clip \(C\) to \(1/2\) wherever needed.
Since \(A\le u\le1/2\), the same estimate holds.
The clipping factors are then piecewise affine in \(u\), with fixed
positive denominators in (MP3). For fixed widths the bracket in (MP1),
after applying the finite product bound, is piecewise quadratic in
\(u\). At \(c_0=-1\) its integral against the cap polynomial can be
enclosed using finite recurrences. Put
\(I_{n,k}(u)=\int_0^u v^k\cos^{2n}(\pi v)\,dv\).
Then \(I_{0,k}(u)=u^{k+1}/(k+1)\), and for \(n\ge1\),
\[
 I_{n,k}(u)=
 \frac{u^k\sin(\pi u)\cos^{2n-1}(\pi u)}{2n\pi}
 +\frac{2n-1}{2n} I_{n-1,k}(u)
 +\frac{k}{(2n\pi)^2}
 \begin{cases}
 0,& k=0,\\
 \cos^{2n}(\pi u)-1,& k=1,\\
 u\cos^{2n}(\pi u)-I_{n,0}(u),& k=2 .
 \end{cases}
\]
Differentiate \(\sin(\pi u)\cos^{2n-1}(\pi u)\) and integrate by
parts to obtain the recurrence. This removes angular quadrature
from a directed fixed-profile replay with absolute clip thresholds.

## Directed and numerical tests at \(0.95\)

The retained profile has 48 equal-mass annuli and exactly balanced
rational widths. Keeping ten fixed hinge intervals, the directed
checker gives the following bounds at \(r=19/20\).

| Quantity | Certified bound |
| --- | ---: |
| Independently aligned gain | \(<-0.0013\) |
| Midpoint comparison through radial-link order two | \(>0.000049\) |
| Midpoint comparison through radial-link order six | \(<-0.000068\) |

Both midpoint comparisons use cap degrees through 180. The
checker expands each clipped product as four quadratic pieces,
then applies the \(I_{n,k}\) recurrence at their exact endpoints.
It evaluates the nonnegative-kernel radial polynomial by its
finite gamma moment matrices. It combines all signed monomials
at each radial order. The common difference cost uses (AP6) through
degree 440 with an absolute two-sided tail. The midpoint reserve
beyond the retained indices can be discarded because each exact
cap reserve before hinge approximation is nonnegative.

For comparison, the floating-point test using relative intervals
gives \(+8.52\cdot10^{-5}\) at order two with one width interval
and \(-7.22\cdot10^{-5}\) at order six with three intervals.
The finite search uses four starts in the refined comparison.
Three terminated with a solver failure code and negative trial
values. These tests are evidence about the specified width
profile and the reported finite search.

[Balanced input](three_cell_shifted_midpoint_trial.json)
· [Directed checker](check_three_cell_shifted_midpoint.py)
· [Numerical test](scan_three_cell_shifted_midpoint.py)
· [Sharp diagonal bound (SD1)](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_shifted_midpoint.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/scan_three_cell_shifted_midpoint.py
