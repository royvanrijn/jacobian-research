# First-tilt slack from sine moments

Let \(p\) have any probability law on
\(\Delta_3=\{p\in[0,1]^3:\sum_i p_i=1\}\). Put
\(p_*=\mathbf1/3\), \(\mu=\mathbb E p-p_*\),
\(R=\mathbb E|p-p_*|^2\), and \(V=R-|\mu|^2\).
The exact first scalar gain in the aligned-arc comparison is
\[
  F=\frac94-\sum_i(\mathbb E\sin(\pi p_i))^2
       -\frac{11}{4}R+\frac54|\mu|^2 .
  \tag{FM1}
\]
A lower bound \(F\ge qV\) supplies the first tilted variance
coefficient \(q\) in the normalization of
[the shifted phase comparison](THREE_CELL_JOINT_SHIFTED_PHASE_TILTS.md).
It uses the first positive and negative remainders together.
All retained angular powers of order at least two and the actual
angular rearrangement loss remain available.

Indeed let \(p'\) be an independent copy. In units \(1/(2\pi^2)\),
the linear cosine positive slack in (SV1) has bracket
\(\sum_i\cos(\pi(p_i+p'_i))+3/2-(3/4)|p+p'-2p_*|^2\).
The first negative slack has bracket
\(\sum_i[1-\cos(\pi(p_i-p'_i))]-2|p-p'|^2\).
Adding, dividing by two, and using the cosine difference identity
gives (FM1) after averaging. The Gaussian first radial factor
multiplies \(F/\pi^2\) by \(\rho\pi(1-\rho^2)/2\).
[Positive and negative slack](THREE_CELL_SHARP_VARIANCE_ABSORPTION.md)

## Two scalar upper bounds

For label \(i\), let \(m_i=\mathbb E p_i\), \(v_i=\operatorname{Var}(p_i)\),
\(s_i=\sin(\pi m_i)\), and \(c_i=4m_i(1-m_i)\). Then
\[
 0\le \mathbb E\sin(\pi p_i)
 \le \min(s_i-b_i v_i,\ c_i-4v_i),
 \qquad
 b_i=\min\{B(m_i),B(1-m_i)\},
 \quad B(x)=\frac{\sin(\pi x)-\pi x\cos(\pi x)}{x^2}.
 \tag{FM2}
\]
Take endpoint values by continuity. The Taylor curvature quotient
for the tangent to sine at \(m_i\), divided by \((x-m_i)^2\),
is \(\pi^2\int_0^1(1-u)\sin(\pi(m_i+u(x-m_i)))\,du\).
It is concave in \(x\in[0,1]\), so its minimum occurs at
0 or 1. This gives the first bound of (FM2). In an interval of
possible \(m_i\), the lower bound on \(b_i\) also comes from
its endpoints. In fact \(B(x)=\pi^2\int_0^1 u\sin(\pi ux)\,du\)
is concave. The second bound follows from
\(\sin(\pi x)\le 4x(1-x)\). To see this, set \(u=|2x-1|\)
and apply concavity of sine to
\(1-\cos(\pi u/2)=2\sin^2(\pi u/4)\ge u^2\).

Let \(d_i=\mathbb E[p_i(1-p_i)]\). Each \(d_i\) is the
sum of the two incident products \(\mathbb E[p_ip_j]\).
Thus if \(P=\sum_i d_i=2/3-R\), one has \(d_i\le P/2\),
and (FM2) gives
\[
 \sum_i(\mathbb E\sin(\pi p_i))^2\le 16\sum_i d_i^2\le8P^2.
 \tag{FM3}
\]
In particular \(F\ge(5/8)V\) for \(R\ge47/192\).
The uniform law on the three vertices has \(R=2/3\), \(\mu=0\),
and \(F=(5/8)V\).

A complementary cheap bound comes from taking the tangent at
\(p_*\) rather than the coordinate means. Set
\(s=\sqrt3/2\), \(b=\pi/2\), \(c=9(s-\pi/6)\), and write
\(R_i=\mathbb E(p_i-1/3)^2\). The minimum of the two endpoint
curvature quotients at \(1/3\) is \(c\), by their explicit
formulas. Thus \(\mathbb E\sin(\pi p_i)\le s+b\mu_i-cR_i\),
with a nonnegative right side. The identity
\(\sum_i z_i^4=|z|^4/2\) for \(z\perp\mathbf1\) gives
\(\sum_i R_i^2\le R^2/2\), by averaging the diagonal of normalized
rank-one matrices with weights proportional to \(|p-p_*|^2\).
It also gives \(|(R_i)-R\mathbf1/3|\le R/\sqrt6\).
Squaring the sine cap and using \(\sum_i\mu_i=0\) gives
\[
 F\ge (2sc-11/4)R-\frac{c^2}2R^2
           -\frac{2bc}{\sqrt6}|\mu|R+(5/4-b^2)|\mu|^2 .
 \tag{FM4}
\]

## Cover of the conditional moments

For \(V>0\) set \(e_i=v_i/V\). The identities and bounds
\[
 \sum_i e_i=1,\quad 0\le e_i\le2/3,\quad
 \sum_i(e_i-1/3)^2\le1/6,\quad Ve_i\le m_i(1-m_i)
 \tag{FM5}
\]
use only the three-label simplex. The bound \(e_i\le2/3\)
is the squared norm of the coordinate functional restricted to
\(\mathbf1^\perp\). The same fourth-power identity as in (FM4),
now applied to \(p-\mathbb E p\), proves the squared-sum bound.
The verifier sorts the means \(m_0\ge m_1\ge m_2\), retaining both
independent variance fractions without imposing any ordering on
them. It reconstructs \(m_2\) and \(e_2\) from the sum constraints.
The sorted mean root is complete because
\(\max_i|\mu_i|\le\sqrt{2/3}|\mu|\). When \(V=0\), \(F\ge0\)
by the positive scalar comparison at the deterministic width law.

For \(V>0\) write
\[
 F/V=\frac{D}{V}-\frac{11}{4}
        +\sum_i \frac{s_i^2-(\mathbb E\sin(\pi p_i))^2}{V},
 \quad
 D=\frac94-\sum_i s_i^2-\frac32|\mu|^2\ge0.
\]
The bound \(D\ge0\) is the positive cosine slack at
\(p=p'=\mathbb E p\) in (SV1). Throughout a box, the first
formula in (FM2) gives a lower bound
\(2s_i^- b_i^- e_i-(b_i^-)^2 V^+ e_i^2\).
It uses \(b_i^-\) in both terms because the resulting sine
majorant is still nonnegative. When \(V^->0\), the second formula
gives the lower bound
\(-[(c_i^+)^2-(s_i^-)^2]/V^-+8c_i^-e_i-16V^+e_i^2\),
using the nonnegative upper bound on the bracket.
Take the larger of the two lower bounds label by label.
Replace the concave quadratics by their affine chords on
each coordinate interval. A common scalar price for
\(\sum_i e_i=1\) can be taken from any of the chord slopes.
Each label minimizes its residual chord separately, with the
option of mixing two chords to match the price exactly.
Use \(D^-/V^+\), with the lower bound \(D^-\) clipped at zero.

The checker can also resolve a box using (FM3) or (FM4).
After the mean bounds and the proposed gain \(q\) are
substituted, the resulting lower bounds on \(F-qV\) are
concave quadratics in \(R\). Their endpoint tests apply
throughout each radial-moment interval. Every remaining
box is bisected with exact rational endpoints, and every
terminal comparison uses directed Arb arithmetic.
The procedure prices all three means and variances from the
same tilted law and needs no assumption on a radial profile's
shape.

The receipt gives the rational raw-moment cap, mean-norm cap,
proven gain, and number of boxes replayed for each inequality.
Each statement concerns the first tilted coefficient under
its stated moment caps. The inequalities can replace an
existing first coefficient; they cannot be added to first
phase or first positive remainder gains.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_first_sine_moments.py --verify --workers 3
~~~

[Checker](check_three_cell_first_sine_moments.py)
· [Directed receipt](three_cell_first_sine_moments_verification.json)
