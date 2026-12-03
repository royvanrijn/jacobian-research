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
This is the exact sum of the **linear** positive and negative
Taylor coefficients. The directed moment inequalities below
are valid for this scalar functional. Using its full value
as a gain in the exponential comparison requires a separate
bound on the signed remainder. The unrestricted extraction
used in some of the subsequent interval certificates fails.

Indeed let \(p'\) be an independent copy. In units \(1/(2\pi^2)\),
the linear cosine positive slack in (SV1) has bracket
\(\sum_i\cos(\pi(p_i+p'_i))+3/2-(3/4)|p+p'-2p_*|^2\).
The first negative slack has bracket
\(\sum_i[1-\cos(\pi(p_i-p'_i))]-2|p-p'|^2\).
Adding, dividing by two, and using the cosine difference identity
gives (FM1) after averaging. The Gaussian first radial factor
multiplies \(F/\pi^2\) by \(\rho\pi(1-\rho^2)/2\).
[Positive and negative slack](THREE_CELL_SHARP_VARIANCE_ABSORPTION.md)

## An obstruction to extracting the full linear coefficient

Let \(\mathscr P_n(s)\) be the positive Taylor slack for
\(k(v)=\cos^n(\pi v)\), using the linear definition (SP1) of
the sharp comparison coefficient:
\[
 \mathscr P_n(s)=\frac14 P_n |s-2p_*|^2
       -\frac12\sum_i [G_n(s_i)-G_n(2/3)],
 \qquad G_n''(v)=\cos^n(\pi v),\quad G_n(0)=G_n'(0)=0 .
\]
This definition extends to any signed kernel by linearity.
It does not assert \(\mathscr P_n\ge0\). For \(s=(2,0,0)\)
direct integration gives
\[
 \mathscr P_1(s)=\frac5{4\pi^2},\qquad
 \mathscr P_2(s)=-\frac{27}{32\pi^2}.                              \tag{FM6}
\]
For \(n=1\) use \(G_1(v)=(1-\cos(\pi v))/\pi^2\) and
\(P_1=-3/(2\pi^2)\). For \(n=2\) the constant part of
\(\cos^2(\pi v)\) has zero slack. The remaining half of
\(\cos(2\pi v)\) has
\(P_2-1/2=-27/(16\pi^2)\), by (SP4).
For \(s=(1,1,0)\) the defining identity (SP1) gives
\(\mathscr P_n=0\) for each \(n\). The negative Taylor slack
vanishes on pairs of pure widths for every coefficient since
each difference coordinate is \(0,1,\) or \(-1\), and the
coefficient \(M_n\) is \(2G_n(1)\).
[Sharp positive envelope and cosine moments](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)

In particular, at two identical pure widths the remaining
full exponential slack after using the undamped linear term
is \(-27a^2/(64\pi^2)+O(a^3)\) as \(a\downarrow0\).
The sign also fails **after integration for balanced profiles**.
Use any radial pure partition into three equal Gaussian masses,
for example the three intervals of \(t=|x|^2/2\) cut at
\(\log(3/2)\) and \(\log 3\). Only pairs of the same label
contribute to the remainder. Write \(d=1-r^2\) and let
\(\mu_n=\operatorname{Gamma}(1+n/2,d)\), with \(d\) the scale.
Integrating the \(n\)-th term against the polar Gaussian
density gives
\[
 d r^n\frac{2^n\Gamma(1+n/2)^2}{n!}
       \mathscr P_n(2,0,0)\sum_i\mu_n(A_i^{\mathrm{rad}})^2 .
\]
The term for \(n=2\) is at most \(-9dr^2/(16\pi^2)\) by
\(\sum_i\mu_2(A_i^{\mathrm{rad}})^2\ge1/3\).
For \(n\ge1\), the gamma duplication identity followed by
Jensen for the square root gives
\[
 \frac{2^n\Gamma(1+n/2)^2}{n!}
 =\sqrt{\pi}\,\frac{\Gamma(1+n/2)}{\Gamma((n+1)/2)}
 \le \sqrt{\pi(n+1)/2}\le n+1 .
\]
Also \(|P_n|\le1\) and \(|G_n(v)|\le v^2/2\) give
\(|\mathscr P_n(2,0,0)|\le2\). The full remainder after
using \(n=1\) is therefore at most
\[
          -\frac{9dr^2}{16\pi^2}
                   +2r^3\frac{4-3r}{(1-r)^2}<0
                       \qquad (r=1/1000).                         \tag{FM7}
\]
For the last inequality use \(d>9/10\) and \(\pi^2<10\).
This counterexample concerns the extraction inequality.
The radial pure partitions here lie within the previously
proved simplex-optimality range.

The same failure occurs at \(r=37/50\), inside the earlier
proposed parabolic continuation. Use the ordinary radial
quantile \(v=1-e^{-t}\), put cuts at
\[
  \frac1{120}(0,20,38,73,91,110,114,119,120),
\]
and assign successive intervals to labels
\((1,0,2,0,1,0,2,1)\). Each label has mass \(1/3\).
For a single harmonic \(\cos(m\pi u)\) the positive slack
at \((2,0,0)\), by (SP4), is
\[
 \frac{(9/2)\cos(2m\pi/3)-1/2-4(-1)^m}{(m\pi)^2}.
\]
The usual binomial cosine expansion gives \(\mathscr P_n\)
from these harmonics. Integrate \(2\le n\le80\) using
regularized incomplete gamma functions. The absolute tail
is bounded by \(2\sum_{n\ge81}(n+1)r^n\) as in (FM7).
The resulting directed upper bound on the remainder is
less than \(-0.00011853\). This exhibits failure of the
integrated extraction at a correlation to which it was applied.
[Directed counterexample](check_three_cell_undamped_first_positive_counterexample.py)

A safe unconditional estimate for the positive Taylor slack is
\(a e^{-a}\mathscr P_1\) from (SV1). The undamped rank-one
same-label bound (SV3)–(SV4) is another valid option. The latter
uses the full positive slack once, while the verified odd and
even **negative** reserves use a separate part of the expansion.
A certificate using (FM1) as the undamped combined gain must
control the omitted positive slack or replace it with a
valid lower bound. Numerical replay of the moment and norm
inequalities cannot establish that implication.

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
Each statement concerns the scalar expression (FM1) under
the stated moment caps. Applying it to the exponential kernel
requires a valid joint accounting of the Taylor slacks,
as in the obstruction above.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_first_sine_moments.py --verify --workers 3
~~~

[Checker](check_three_cell_first_sine_moments.py)
· [Directed receipt](three_cell_first_sine_moments_verification.json)
