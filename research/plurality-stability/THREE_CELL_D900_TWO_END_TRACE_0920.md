# Two-end width prices and radial covariance on the .920 ray

Let \(p(t)\) be a balanced three-label width law,
\(d\nu(t)=e^{-t}dt\), and use the physical D900 head
\(h(p)=(x_1,y_1,x_2,y_2)\) in one common label frame.
The trace is \(\mathcal R(p)=\int\sum_i(p_i-1/3)^2\,d\nu\),
in ordinary centered width units. The input specifies three
exact prices. For case \(j\) use the reference law \(q_j\),
trace cap \(R_j\), head target \(h_j\), and multipliers
\(\lambda_j,\eta_j\) in the input, and define
\[
 G_j(p)=\lambda_j(\mathcal R(p)-R_j)+\eta_j\cdot(h(p)-h_j).
\]
Their references are the exact step means on 24 equal survival
subpanels of the stated WH1 affine anchor. The central reference
is the same law as in (TT1).

At \(r=.920\) every balanced width law satisfies
\[
 U_r(p)-S_r(T)<G_j(p)-N_j(p)-m_j .                 \tag{TE1}
\]
Here \(U_r\) is the independent aligned-arc upper comparison,
and \(N_j\ge0\) is a quadratic covariance of the actual width
differences from \(q_j\), defined below. The constants are directed.

| Case | Physical head target | Trace cap at that target | \(m_j\) |
| --- | --- | ---: | ---: |
| Central | \((.2135,.1212,.0768,.1033)\) | \(.142\) | \(.0043085\) |
| Larger \(y_2\) | \((.227,.1065,.030,.130)\) | \(.2455\) | \(.0055085\) |
| Larger \(x_2\) | \((.209,.1065,.160,.030)\) | \(.1672\) | \(.0044909\) |

If at least one test has \(G_j(p)-N_j(p)\le.0009\), the law
is strictly suboptimal throughout \([.892,.920]\).
On the ordered first rectangle
\([.208,.229]\times[.106,.125]\) the simplex deficit is
greater than \(.000126\) on this whole band. This applies to
every angular realization. Neither a score-winner assumption
nor a contact slope constraint is required. The same candidate
width law enters its trace, both physical heads, and covariance.

The input includes a continuous balanced family outside (TT1),
(TT2), (AL17), and the earlier WH1 neighborhoods. Take the
mixture with weight \(\alpha\in[.228,.230]\) on the high-trace
law of (TT2) and the remaining weight on the attained highy
law in the tilted gate input. The first head is ordered and
the second is on the low positive ray. Throughout this family
the old TT1 gate exceeds \(.0249\) and the central new
positive-only gate \(G_j\) exceeds \(.00254\).
The directed covariance reduction gives
\(G_j-N_j<.00079\) throughout the family. Its \(L^1\) width
distance from the TT2 center is greater than \(.13\). Its exact
signed separation from every WH1 hull exceeds \(.1035\).
These estimates also exclude the old weighted winner tubes
and the AL17 radius by Cauchy–Schwarz.

## A two-end positive Taylor row

Fix one case and write \(q=q_j\), \(e=p-q\), \(d=1-r^2\),
and \(b_i(t)=\min(q_i(t),1-q_i(t))\).
At the width \(u q+(1-u)p\) the sum of widths at \(t,s\),
and also two minus that sum, is at least
\(u(b_i(t)+b_i(s))\). In the positive part of (TA2) the
angular cosine is at most \(\cos(\pi u[b_i(t)+b_i(s)])\).
Apply \((e_i(t)+e_i(s))^2\le2e_i(t)^2+2e_i(s)^2\)
and use symmetry. In Taylor's integral remainder \(u\) is one
minus the segment parameter, so the positive term is bounded by
\[
 \int\sum_i C_i(t)e_i(t)^2\,d\nu(t),\qquad
 C_i(t)=2\int_0^1 u\int
 \frac{\exp[-r^2(t+s)/d+
    (2r\sqrt{ts}/d)\cos(\pi u[b_i(t)+b_i(s)])]}{d}
       \,d\nu(s)\,du.
\]
Use a certified lower width floor for \(b_i(s)\) on each of
24 equal survival panels. For fixed \(t,s\) the integrand
apart from \(2u\) decreases with \(u\), so use
left endpoints and weights \(u_{\rm right}^2-u_{\rm left}^2\).
The exact Gaussian-shell row on \(s\in[s_0,s_1]\) for a
fixed cosine \(c\) is
\[
 e^{-r^2t/d+v^2}
 \left[e^{-(a-v)^2}-e^{-(b-v)^2}
     +v\sqrt\pi\,(\operatorname{erfc}(a-v)-\operatorname{erfc}(b-v))\right],
 \qquad
 a=\sqrt{s_0/d},\ b=\sqrt{s_1/d},\ v=rc\sqrt{t/d}.
\]
Infinite endpoints use the corresponding limiting terms.
Derive this by setting \(x=\sqrt{s/d}\) and completing the
square in \(\int 2x e^{-x^2+2vx}\,dx\).
On a directed \(t\)-panel the factor \(e^{-r^2t/d}\) is
upper bounded at its left endpoint. In the remaining
integral use the upper endpoint of \(v\), since that integral
increases in \(v\). In particular a negative \(c\) uses the
left radial endpoint. On the outer tail one may use
\(C_i\le1+2r\sqrt{\pi t/d}\).

The first price derivative and balanced triangle support are
as in TT1, now with the upper coefficients \(C_i\) above.
The support incorporates the probe prices and the trace
debit together on the same triangle. The reference energy,
the support integral, ordinary balance, and the measured
head and trace corrections give the listed \(m_j\) before
the following negative curvature term.

## Keeping the negative curvature as a covariance debit

The negative term in (TA2) applies to \(e_i(t)-e_i(s)\).
The width difference along the segment is at most
\(1-u(1-|q_i(t)-q_i(s)|)\). Since the argument is in
\([0,1]\), a lower cosine is
\(\cos(\pi[1-u(1-|q_i(t)-q_i(s)|)])\). On each pair
\(I,J\) of 64 survival panels use a directed upper \(D\)
for \(|q_i(t)-q_i(s)|\) taken from all intersecting reference
step values. As a function of \(u\), the lower cosine
\(\cos(\pi[1-u(1-D)])\) increases. For the lower kernel
use left endpoints in \(u\) and exact weights
\((u_{\rm right}^2-u_{\rm left}^2)/4\).
The factor \(1/4\) is from the negative half in (TA2)
and integrating the Taylor weight \(u\).

The kernel lower also uses the larger endpoints of \(t,s\)
in the radial density exponent and the smaller product
\(\sqrt{ts}\) for nonnegative cosine, the larger for
negative cosine. The unbounded outer panel is omitted, which
only discards a nonnegative debit. Write the resulting
nonnegative pair coefficient as \(\ell_{i,IJ}\). Then take
\[
 N_j(p)=\sum_{i,I,J}\ell_{i,IJ}
   \bigl(\nu(J)V_{i,I}+\nu(I)V_{i,J}
                  -2 B_{i,I}B_{i,J}\bigr),\quad
 B_{i,I}=\int_I e_i\,d\nu,\qquad V_{i,I}=\int_I e_i^2\,d\nu .
\]
The sum uses ordered pairs. The parentheses equal
\(\iint_{I\times J}(e_i(t)-e_i(s))^2\,d\nu(t)d\nu(s)\)
and are nonnegative. Evaluating the lower coefficients
gives a rigorous debit. The two moments for every pair
refer to the same width law and the same label. The bracket
is quadratic under mixtures of width laws.

## Interval join and the attained complement

The fixed-profile aligned energy is convex in correlation.
The curvature bound in (TT1), evaluated at \(.920\), gives
\(C(.028)^2/2<.003280\) for the full endpoint chord.
On each of the three gates the directed quantity
\(m_j^{\rm verified}-.0009-C(.028)^2/2\) exceeds
\(.000126126\). The left reserve in the ordered first
rectangle is \(.000126126\), so the join gives the uniform
margin stated above. For an admitted profile outside the
rectangle use the unrestricted \(.892\) aligned endpoint
and the positive chord surplus.

For the attained mixture, the old gate, central new gate,
and covariance-reduced gate are quadratic functions of
\(\alpha\). The checker evaluates their exact Bernstein
enclosures on the supplied rational \(\alpha\) interval.
The WH1 separations use bounded rational step tests at the
midpoint of that interval, paying the absolute \(L^1\)
change to its endpoints. This also excludes the weighted WT1
tubes by
\[
 \left(\int\sum_i|p_i-q'_i|\,d\nu\right)^2
 \le 3\sqrt{\pi/2}\int\sqrt{2t}|p-q'|^2\,d\nu .
\]
The same-law distance to the TT2 high-trace center scales
exactly by \(1-\alpha\) along the mixture.

The low-ray complement still requires all three inequalities
\(G_j(p)-N_j(p)>.0009\), as well as being outside the earlier
width regions, price regions and the other inherited tests
on the same candidate. No implication from belonging to a
physical head projection alone is asserted.

[Directed checker](check_three_cell_d900_two_end_trace_0920.py)
· [Rational gates and separation tests](three_cell_d900_two_end_trace_0920.json)
· [Original tilted and high-trace comparisons](THREE_CELL_D900_TILTED_TRACE_0920.md)
· [Width curvature (TA2)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#the-quadratic-cost-of-breaking-the-spectator-symmetry)
· [Width hulls](THREE_CELL_D900_WIDTH_HULLS_0920.md).
