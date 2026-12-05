# Local curvature and radial turning at a maximizing interface

Let \(A\) be an actual ordinary balanced planar three-cell maximizing
partition at \(0<r<1\). On a regular interface with tag \(e=(i,j)\),
put \(g_e=T_r(1_{A_i}-1_{A_j})\),
\(a_e=|\nabla g_e|\), and \(d\nu_e=\phi_2\,d\mathcal H^1\).
Write
\[
 h^2=1-r^2,\qquad
 \kappa=\frac{1-r}{2(1+r)},\qquad
 H=\frac{r^2}{h^2},\qquad
 {\cal A}_b(B)=\sum_e\int_{\Sigma_e\cap B}a_e(x\cdot N_e)^2\,d\nu_e .
\]
This section uses the interface equations and the first extra-coordinate
stability form. The conclusions do not require a simplex tie or a slope
restriction at the correlation.
[Maximizer variation identities (G1)–(G3)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)

## A reciprocal-mass bound using the variance within the ball

On a single tag in a ball \(B=B_\ell(x_0)\), with \(R=|x_0|\),
let
\[
 d\lambda=e^{r|x|^2/(1+r)}\,a_e^{-1}d\nu_e
           =(2\pi)^{-1}e^{-\kappa|x|^2}a_e^{-1}\,d\mathcal H^1 .
\]
Then
\[
                  \lambda(B)\le\frac{h^2}{2r}\exp(r\ell^2/h^2).
                                                               \tag{TU1}
\]
Indeed use the speed
\(1_Ba_e^{-1}\exp(r|x|^2/(2(1+r)))\) on this tag, with zero speed
on all other tags. Its weighted local norm squared is \(\lambda(B)\).
The integral kernel after conjugation is
\(2h^{-2}\exp(-r|x-y|^2/(2h^2))\) against the two copies of
\(\lambda\). If its mass is positive, normalize those measures to
probabilities. The expected squared separation of their independent
samples is twice their variance about their own mean. It is at most
\(2\ell^2\), since their second moment about \(x_0\) is at most
\(\ell^2\). Jensen's inequality for the exponential supplies the
interaction lower bound
\(2h^{-2}\exp(-r\ell^2/h^2)\lambda(B)^2\).
The first extra-coordinate form bounds \(r\) times this interaction by
\(\lambda(B)\). Approximation by regular compact speeds is valid by
the local reciprocal-mass bound (G20) and weighted kernel boundedness.
[Conjugated kernel factorization (EI2)–(EI3)](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md)

The second conditional derivative formula gives
\(\|\nabla^2g_e\|_{\rm op}\le H\), since the input has absolute
value at most one and \(\mathbb E|Z^2-1|=4\phi(1)<1\).
The absolute geometric curvature \(|k_e|\) of a regular level
curve is at most \(H/a_e\), by differentiating twice along arclength.
Consequently
\[
 \int_{\Sigma_e\cap B_\ell(x_0)} |k_e|\,d\mathcal H^1
 \le \pi r\exp\!\left[\frac{r\ell^2}{h^2}
                              +\kappa(R+\ell)^2\right].        \tag{TU2}
\]
Indeed the density of \(\lambda\) relative to \(a_e^{-1}d\mathcal H^1\)
is at least \((2\pi)^{-1}\exp[-\kappa(R+\ell)^2]\) on the ball.
For \(\ell=h/3,\ r\ge .90,\ R\le3.4\), the bound in (TU2) is
strictly below \(2\pi\). Every regular closed planar curve has
total absolute curvature at least \(2\pi\). Thus a smooth closed
same-tag interface cannot be contained in any such ball.

## A local energy cost for radial inclination

Suppose a regular tagged arc has an arclength parametrization
\(x_s\), \(-\ell\le s\le\ell\), with \(x_s=x_0\) at \(s=0\). Denote \(R=|x_0|>0\) and
\(\delta=|x_0\cdot N_e(x_0)|/R\). Put
\[
 z=\frac{\pi r}{2}\exp\!\left[\frac{r\ell^2}{h^2}
                                     +\kappa(R+\ell)^2\right],
 \qquad A=\exp(z)-1.
\]
Assume \(A\ge1\). Then
\[
 {\cal A}_b(B_\ell(x_0))\ge
  2(4\log 2-5/2)\,\phi_2(R+\ell)
  \frac{R^3H\ell^2}{A((R+\ell)A+\ell)}\,\delta^3 .              \tag{TU3}
\]
Here \(\phi_2(R+\ell)\) denotes the planar Gaussian density at
that radius. To prove the bound, write \(a_0=a_e(x_0)\).
The arclength Lipschitz bound gives \(a_e(x_s)\le a_0+H|s|\).
Using the two halves of the arc in (TU1) yields
\[
 \lambda(B_\ell(x_0))\ge
   \frac{2\exp[-\kappa(R+\ell)^2]}{2\pi H}
       \log(1+H\ell/a_0),\qquad
                           a_0\ge a_*:=H\ell/A .
\]
For \(u=|s|\le\ell\) the gradient Lipschitz bound also gives
\[
 |x_s\cdot\nabla g_e(x_s)|
   \ge R\delta a_0-(a_0+(R+\ell)H)u .
\]
For \(u\le u_*:=R\delta a_* /(a_*+(R+\ell)H)\) the right
side is nonnegative, and \(u_*\le\ell\) follows from \(A\ge1\).
At such \(u\) the quotient
\(\big[(R\delta-u)a_0-(R+\ell)Hu\big]^2/(a_0+Hu)\)
increases in \(a_0\ge a_*\). To see this, write the numerator
before squaring as \(ka_0-b\) with \(k=R\delta-u\ge0\), \(b\ge0\).
The derivative of the quotient has the sign of
\((ka_0-b)[ka_0+2kHu+b]\), which is nonnegative.
We may therefore use \(a_*\) throughout the quotient. With
\(t=u/u_*\), the quotient is bounded below by
\[
                R^2\delta^2 a_*\frac{(1-t)^2}{1+t},
\]
because \(Hu_*\le a_*\). The integrand of the dilation energy
is \((x_s\cdot\nabla g_e(x_s))^2/a_e(x_s)\) against \(d\nu_e\).
Integrating on both halves gives (TU3), since
\(\int_0^1(1-t)^2/(1+t)\,dt=4\log 2-5/2\).
The case \(\delta=0\) follows directly from nonnegativity.

## Uniform geometric consequences

For \(r\in[.90,1)\) take \(\ell=h/3\).
The factor \(H\ell^2=r^2/9\) remains bounded below as \(r\)
approaches one. The following constant \(C\) is valid uniformly
in (TU3), with no dependence on \(h\) in the energy bound.

| Physical radius \(R\) | Lower bound in (TU3) |
|---|---:|
| \([.50,2]\) | \(4\cdot10^{-5}\delta^3\) |
| \([.50,3.40]\) | \(1.3\cdot10^{-6}\delta^3\) |

In fact the two-sided arclength hypothesis follows if the ball
\(B_{h/3}(x_0)\) contains no genuine triple junction.
The local analytic stratification and (G20) give an active
regular same-tag arc until a genuine triple, a closed return,
or escape from the ball. A singular end where this pair's
gradient vanishes contradicts (G20). A regular arc escaping
from the ball has arclength at least \(h/3\). A closed return
before supplying both required arclength halves would have a
closed component of length at most \(2h/3\), lying in
\(\overline B_{h/3}(x_0)\). This contradicts (TU2).
One may use a smaller arclength bound and pass to the endpoint
when the ball boundary meets an interface endpoint.
[Regular arcs and isolated genuine triples](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

In particular, suppose the closed radial interval
\([R_0,R_1]\) lies in one table row, and its enlarged annulus of
half-width \(h/3\) has no genuine triples. If \({\cal A}_b<C\)
for that row, every regular active interface in the annulus
has nonsingular radial projection. The number and cyclic order
of labeled arcs in the circular traces are then constant
throughout \([R_0,R_1]\). Indeed the analytic network has locally
finitely many sheets, and the radial derivative along each sheet
has absolute value bounded below by
\(\sqrt{1-({\cal A}_b/C)^{2/3}}>0\), so continuation reaches
both ends. With \(\eta=({\cal A}_b/C)^{1/3}\), the angular
displacement of each corresponding interface sheet satisfies
\[
 |\theta(R)-\theta(R')|
       \le \frac{\eta}{\sqrt{1-\eta^2}}\,|\log(R/R')| .
                                                               \tag{TU4}
\]
This follows from the polar tangent formula
\(|d\theta/dR|=\delta/(R\sqrt{1-\delta^2})\).
Thus an identified consecutive three-arc trace controls
all circular widths on the same clean radial interval.
Equivalently, if \({\cal A}_b<C\) on a radius band as
above, every radial tangency in that band is within distance
\(h/3\) of a genuine triple. This localization holds on the
full band \(r\in[.90,1)\). It gives an interface slope and
rules out new sheets across the collar. The conical copy
estimate (DC1) gives a Gaussian label distance without those
local conclusions. The estimate leaves open entry into a
triple-free collar for arbitrary right-contact maximizers.
[Conical copy bound (DC1)](THREE_CELL_DILATION_CONICAL_ENTRY.md)

## Separation between same-tag crossings

On the same regular arc, the proof of (TU3) gives
\(a_e(x_0)/H\ge\ell/A\). Set \(\ell=h/3,\ r\in[.90,1)\).
The same exponential bounds give
\[
  \frac{a_e(x_0)}{H}>\frac h{19}\quad (R\le2),\qquad
  \frac{a_e(x_0)}{H}>\frac h{32}\quad (R\le3.4).
                                                               \tag{TU5}
\]
As before, a ball \(B_{h/3}(x_0)\) free of genuine triples
ensures the needed two-sided arclength. These gradient estimates
have no lower constraint on \(R\).

Suppose \(y\ne x_0\) is another point on the same pair-score
level, and let \(v=(y-x_0)/|y-x_0|\). Taylor's theorem on the
chord gives
\[
              |y-x_0|\ge 2|v\cdot N_e(x_0)|a_e(x_0)/H ,
\]
since the endpoint score values coincide and the remainder is
at most \(H|y-x_0|^2/2\). Thus a normal chord has length greater
than \(h/10\) for \(R\le2\) and \(h/16\) for \(R\le3.4\).
The estimate also applies between distinct regular local sheets
at a pair realizing an interior distance minimum.

On the clean radial collar of (TU4), suppose
\(\eta\le1/3\). For two same-tag crossings on one circle whose
smaller angular separation is at most \(\pi/6\), the absolute
normal projection of the chord direction is at least
\[
 \sqrt{8/9}\cos(\pi/12)-\tfrac13\sin(\pi/12)>\tfrac45.
\]
Indeed the chord direction differs from the angular unit vector
at its first endpoint by half the central angle.
Thus two such crossings cannot have chord distance at most
\(h/20\) for \(R\le3.4\). The conclusion concerns same-tag
sheets or score-level crossings whose chord has the stated
normal projection.

## Projected multiplicity of a thin layer

Fix a label \(i\) and select regular portions of its boundary
inside \(B_R(0)\) and inside a strip of physical half-width \(wh\).
In orthonormal coordinates along and across the strip, write the
locations as \(x=x_*+h(su+tn)\) with \(|s|\le L,\ |t|\le w\).
Suppose the number of selected crossings is at least \(m\) for
almost every \(s\) in a measurable set \(E\subset[-L,L]\) of
length at least \((1-\varepsilon)2L\), \(0\le\varepsilon<1\).
A necessary condition is
\[
 1\ge \frac{3m}{4\sqrt r}\,e^{-\kappa R^2-2rw^2}
                   \frac{J_r(L)-2\varepsilon}{1-\varepsilon},
 \qquad
 J_r(L)=\mathbb E\left(1-\frac{|Z|}{2L\sqrt r}\right)_+,\quad
 Z\sim N(0,1).
                                                               \tag{TU6}
\]
The interface portions may have either tag of the chosen label
and the tag may vary along the strip. Two disjoint fixed-tag
graphs with the same interval are a special case, since the
two tags of any such pair among three labels share a label.
The test requires no graph or slope hypothesis in general.

To prove (TU6), orient the selected portions out of label \(i\).
The marks are \(d_{ij}=e_i-e_j\) or \(d_{ik}=e_i-e_k\), both
having nonnegative dot products with one another. Their common
part \(m_0=(d_{ij}+d_{ik})/2\) has squared norm \(3/2\).
The remaining parts are plus or minus \(v_0=(d_{ij}-d_{ik})/2\),
perpendicular to \(m_0\). A reversal in a fixed orientation can
be absorbed into the sign of the trial speed.

The conditional Gaussian first derivative of the score
contrast gives \(a_e\le\sqrt{2/\pi}\,r/h\) by
\(\mathbb E|Z|=\sqrt{2/\pi}\). Thus the critical measure
\(d\lambda\) of (TU1) projected to \(s\) dominates
\(m\lambda_0\,1_E(s)\,ds\) by one-dimensional coarea, where
\[
       \lambda_0=\frac{h^2 e^{-\kappa R^2}}{2\sqrt{2\pi}\,r}.
\]
Indeed the tangential gradient of the projection has norm at
most \(1/h\), and the area formula counts the specified number
of crossings. Take \(k(s)\) to be the Radon–Nikodym derivative
of \(m\lambda_0\,1_E(s)\,ds\) with respect to the projected
critical measure. It satisfies \(0\le k\le1\). Test the first
extra-coordinate form with the speed
\(a_e^{-1}e^{r|x|^2/(2(1+r))}k(s(x))\) on the selected portions
and zero elsewhere. The local squared norm is at most
\(m\lambda_0 |E|\). The local reciprocal-mass bound and weighted
kernel boundedness justify the trial by approximation.

The conjugated interaction kernel is
\(h^{-2}(d_e\cdot d_f)e^{-r|x-y|^2/(2h^2)}\).
All the mark dot products are nonnegative, so replacing
the transverse factor by \(e^{-2rw^2}\) gives a lower
bound. The remaining one-dimensional Gaussian kernel is
positive semidefinite on finite signed measures. With the
orthogonal mark decomposition, the \(v_0\) part therefore
contributes a nonnegative interaction, while the \(m_0\) part
gives the lower bound
\[
 \frac{3(m\lambda_0)^2}{2h^2}\,e^{-2rw^2}
         \int_{E^2}e^{-r(s-s')^2/2}\,ds\,ds' .
\]
On the full interval the last integral equals
\(2L\sqrt{2\pi/r}\,J_r(L)\) by the overlap length formula.
If the missing fraction is \(\varepsilon'\le\varepsilon\),
removing the complement in either endpoint costs at most
\(2L\varepsilon'\sqrt{2\pi/r}\) per endpoint. Divide the
remaining interaction by the local norm bound
\(2L(1-\varepsilon')m\lambda_0\). The first extra-coordinate
inequality requires that \(r\) times this ratio be at most
one. The ratio \((J_r(L)-2u)/(1-u)\) decreases in \(u\)
because \(J_r(L)\le1\), which proves (TU6).

For \(r\in[.90,1)\) the following configurations with \(m\ge2\)
are excluded by the directed check. Radius, physical tube
half-width, projected length and missing fiber fraction are
enclosed throughout each full range.

| Radius at most | Half-width at most | Projected length at least | Missing fraction at most |
|---:|---:|---:|---:|
| \(2\) | \(.10h\) | \(3h\) | \(0\) |
| \(3.40\) | \(.10h\) | \(7h\) | \(0\) |
| \(2\) | \(.17h\) | \(4h\) | \(0\) |
| \(7/3\) | \(.10h\) | \(4h\) | \(0\) |
| \(2\) | \(.10h\) | \(4h\) | \(1/20\) |

For a label confined between the sides of the strip, existence
of regular entry and exit crossings on the indicated fibers
would give the forbidden multiplicity. For the check, if
\(a=2L\sqrt r\) then
\[
  J_r(L)=1-2(1-\Phi(a))-
                  \frac{\sqrt{2/\pi}(1-e^{-a^2/2})}{a}.
\]
It increases in both \(L\) and \(r\) by its expectation formula.
The replay bounds the right side of (TU6) from below over 100
rate slabs. It uses the adverse endpoint for each factor,
the table's width and radius caps, and \(m=2\). The full
strip assumption remains a geometric input.

The directed scalar replay uses
\(\ell<.146\), \(\kappa\le1/38\), \(r^2\ge .81\), and radius
bins of width \(.01\). It bounds \(R^3\) at the left endpoint
and the density and denominator by their adverse values using
the right endpoint throughout each bin. The angular logarithm
and each exponential are enclosed using Arb. It also checks
the strict \(2\pi\) comparison uniformly on the two bands.
[Directed turn constants](check_three_cell_dilation_turning_budget.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_dilation_turning_budget.py
