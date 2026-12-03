# Additive positive slack at the second radial tilt

Let \(H\) be the positive Taylor slack for circular masses in the
sharp aligned-arc comparison. Write \(c\) for the cosine argument,
\(H_1=H(c)\), \(H_2=H(c^2)\), and set \(T=H_2+4H_1/5\).
The following pointwise extraction preserves the first reserve:
\[
 T\ge0,qquad
 H(e^{ac})\ge\frac{141}{200}aH_1+\frac3{10}a^2T
 \quad(a\ge0).                                                   \tag{AP1}
\]
It supplies an additional positive term with the weight of the
second radial tilt while preserving each negative Taylor reserve.
[Positive slack functional and first extraction, PT5–PT8](THREE_CELL_PRICED_PHASE_COMPARISON.md#a-valid-fraction-of-the-undamped-first-coefficient)

## Directed angular calculation

The shape test (PT7) for \(c^2+4c/5\) proves \(T\ge0\).
Its equality points on the mass-sum simplex are the balanced
center and the three edge midpoints. The checker uses strict
center curvature, a strict inward derivative and strict
tangential curvature at the edge midpoint, and strict
Taylor lower bounds on the remaining rational boxes.

For an angular-parameter panel \([l,u]\subset[0,11]\), use the
nonnegative slacks of the shifted powers to obtain
\[
 \frac{H(e^{ac})}{a}
 \ge e^{-u}\sum_{j=1}^{13}\frac{l^{j-1}}{j!}H((1+c)^j)
 \qquad(0<a\in[l,u]).
\]
The power with exponent zero at \(l=0\) is one. Since both
\(H_1\) and \(T\) are nonnegative, the desired bound follows by
subtracting \(141H_1/200+3u T/10\) from the right-hand side.
The checker applies (PT7) to the resulting cosine polynomial.
When the lower bound (PT6) already exceeds
\(141H_1/200+3u(4/5+6/5)H_1/10\), the shape checks on that
panel can be skipped. This uses \(H_2\le(6/5)H_1\), proved
in the signed extraction.
[Signed extraction and upper bound on the second power, PT9–PT10](THREE_CELL_PRICED_PHASE_COMPARISON.md#simultaneous-signed-extraction-of-the-first-two-powers)

The curvature tail from (PT6) gives
\(H(e^{ac})\ge(59/78)a^2H_1\) for \(a\ge11\).
Here \(T\le2H_1\) and
\(11(59/78-3/5)>141/200\), so this bound also implies (AP1).
At \(a=0\), both sides vanish.

The directed replay covers all parameters in \([0,11]\) with
187 rational panels and 143,188 shape boxes beyond the test
for \(T\ge0\). It uses the exact Fourier coefficients of the
finite polynomial and directed Arb enclosures.

[Checker](check_three_cell_additive_positive_extraction.py)
· [Directed receipt](three_cell_additive_positive_extraction_verification.json)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_additive_positive_extraction.py --verify
~~~

## Radial gain and its limitation

Let \(d=1-\rho^2\), and put \(a=2\rho\sqrt{ts}/d\) for the
two radial coordinates. In the exact polar expansion,
\((3/10)a^2T\) integrates to
\[
 \frac65\rho^2d\,\mathbb E_{\mu_2\otimes\mu_2}T.               \tag{AP2}
\]
Here \(\mu_2=\operatorname{Gamma}(2,d)\) with scale \(d\).
A lower bound \(\pi^2\mathbb E T\ge bV_2\) would therefore
add \(6b\rho^2d/(5\pi^2)\) times the second tilted variance
to the comparison using (PT8). The two negative reserves at
these powers still belong to separate terms. The older
alternative first comparison, which already uses the whole
positive slack, cannot also charge (AP2).

A constant lower bound on \(\mathbb E T/V_2\) over all width
laws is impossible. Take mass \(1-\epsilon\) at
\(m=(0,1/2,1/2)\) and mass \(\epsilon\) at
\(2p_*-m=(2/3,1/6,1/6)\). For two independent widths, the
dominant self-pair gives the edge midpoint and either mixed
pair gives the balanced center. Both have zero \(T\).
Only the rare self-pair contributes to \(\mathbb E T\), so
this expectation is \(O(\epsilon^2)\) while
\(V_2=(2/3)\epsilon(1-\epsilon)\).

## Conditional variance bound

Take independent \(P,Q\) of a width law on the simplex. Write
\(S=(P+Q)/2\), \(R=\mathbb E|P-p_*|^2\), and
\(V=\mathbb E|P-\mathbb EP|^2\). For a minimum coordinate
\(0<\eta<1/6\), suppose
\[
 \pi^2T(S)\ge k_\eta |S-p_*|^2
 \qquad(\min_i S_i\ge\eta).
\]
Set \(R_c=(3/2)(1/3-2\eta)^2\). On the event
\(|P-p_*|^2\le R_c\), each coordinate of \(P\) is at least
\(1/3-\sqrt{2R_c/3}=2\eta\), by projecting the coordinate
vector onto the centered label plane. Thus \(S\) belongs to
the interior comparison domain for every \(Q\).
With \(P\) fixed, independence gives
\[
 \mathbb E_Q|S-p_*|^2
 =\tfrac14(V+|P+\mathbb EP-2p_*|^2)\ge V/4.
\]
The event has probability at least \((1-R/R_c)_+\) by
Markov's inequality. Using the nonnegativity in (AP1) on its
complement proves
\[
 \pi^2\mathbb E T\ge\frac{k_\eta}{4}(1-R/R_c)_+V.
                                                                  \tag{AP3}
\]

The directed interior checks subtract \(k_\eta|S-p_*|^2\)
in (PT7) and cover the sorted domain whose smallest coordinate
is at least \(\eta\). They give the following constants.

| Minimum coordinate \(\eta\) | Raw cutoff \(R_c\) | \(k_\eta\) |
| --- | --- | --- |
| \(3/1000\) | \(241081/1500000\) | \(51/1000\) |
| \(1/100\) | \(2209/15000\) | \(17/100\) |
| \(1/40\) | \(289/2400\) | \(21/50\) |
| \(1/20\) | \(49/600\) | \(41/50\) |
| \(2/25\) | \(169/3750\) | \(5/4\) |

For a bound \(R_2\le R_2^+\) use the largest value of the
right-hand coefficient in (AP3) with \(R=R_2^+\). This
gives a directed term for the right side of (AP2).

A uniform positive coefficient also exists under a fixed mean
cap \(|\mathbb EP-p_*|\le m_0<1/\sqrt6\). Choose
\(m_0^2<R_1<R_c<1/6\). When \(V\le R_1-m_0^2\), we have
\(R\le R_1\), and (AP3) is uniformly positive. For this
argument, any fixed \(0<\eta<1/6\) with the chosen \(R_c\)
admits \(k_\eta>0\) by compactness, strict positivity off
the balanced center, and the strict quadratic bound near
the center. Over the remaining laws with
\(V\ge R_1-m_0^2\), compactness and continuity give a
uniform positive minimum of \(\mathbb ET/V\). A zero
expectation would force the midpoints of all pairs of support
points to belong to the zero set of \(T\). Self-pairs force
each support point to be the balanced center or an edge
midpoint, and the midpoint of distinct such points belongs
to neither class. Thus the support would consist of one
point, contradicting the lower bound on \(V\).
The proof of this wider bound is qualitative. The explicit
floors in (AP3) have not yet been used to certify a new rate
interval.
