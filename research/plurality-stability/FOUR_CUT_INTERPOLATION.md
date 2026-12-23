# A global four-cell bound by revealing opposite Gaussians

Write \(I(p)=\phi(\Phi^{-1}p)\) for the normal density at a quantile,
\(J_c(p,p')\) for the corresponding bivariate lower-tail probability at
correlation \(c\), and \(h(p)=J_{-1/3}(p,p)\). Use continuous endpoint
values. Let \(u=(1/4,\ldots,1/4)\).

**Theorem.** For every measurable \(f:\mathbb R^d\to\Delta_4\), in every
finite dimension, with \(p=\int f\,d\gamma_d\),
\[
 S_{-1/3}(f) \ \ge\ 4h(1/4)+0.000755+0.194\|p-u\|^2
 \ >\ 0.126231+0.194\|p-u\|^2.                         \tag{FC1}
\]
Thus the [MAX-4-CUT threshold](MAX_K_CUT_THRESHOLD.md) is below
\(0.873769\). The scalar four-halfspace bound alone gives about
\(0.8745231\). A [separate moment argument](FOUR_CUT_PARITY.md) gives the stronger ceiling \(0.868564\).

## A pointwise bound on four posterior moments

If \(a_i=\int g_i\,d\gamma_d\) and \(b_i=\int xg_i(x)\,d\gamma_d(x)\)
for any four-label fractional assignment, then
\[
 |b_i|\le I(a_i),\qquad \sum_i |b_i|^2\le P=\frac9{8\pi}<0.3581 .
\]
The first bound follows by filling the upper tail in the centroid
direction. For the second, the span of the \(b_i\) has dimension at
most three because they sum to zero. Condition onto this span,
padding with independent coordinates to dimension three. This preserves
the moments. Resolve fractional labels by a common uniform variable
using cumulative label probabilities. For each value of that variable
apply [Heilman–Jagannath–Naor, Theorem 1.1](https://www.stevenheilman.org/~heilman/papers/PropR3.pdf)
in dimension three, then use convexity of the squared norm. There is
no mass constraint in this application of the propeller theorem.

Since \((I^2)''(p)=2((\Phi^{-1}p)^2-1)\ge-2\), the nonnegative
cell deficits \(D_i=I(a_i)^2-|b_i|^2\) obey
\[
 \sum_i D_i \ \ge\ (\Delta-\|a-u\|^2)_+,\qquad
 \Delta=0.0457 ,
 \tag{FC2}
\]
using \(4I(1/4)^2>0.4039\). The slack in the sum of the four individual
halfspace bounds survives conditioning, even with unequal cell masses.

## Opposite observations

The method is related to [Eldan's posterior martingales](https://arxiv.org/abs/1307.2781)
and the [two-correlation interpolation](THREE_CELL_BORELL_REVEAL_INTERPOLATION.md).
Here the observed increments are opposite and the residual correlation
increases from \(-1/3\) to zero. First replace \(f\) by a small convex
mixture with the constant \(u\) so all quantiles are bounded. At the end
use bounded convergence.

For \(0\le t\le 1/3\), let \(B_t\) be standard Brownian motion in
\(\mathbb R^d\). Use \(a_i,b_i\) above for the random assignment
\(g(x)=f(B_t+\sqrt{1-t}\,x)\), and \(a_i',b_i'\) for the assignment
with \(-B_t\). Put
\[
 s=-\log(1-t),\quad c=(t-1/3)/(1-t),\quad
 H(s)=\mathbb E\sum_i J_c(a_i,a_i').
\]
Then \(H(0)=\sum_i h(p_i)\) and \(H(\log(3/2))=S_{-1/3}(f)\).
At the last time the two residual Gaussians are independent, with
covariance \(-I_d/3\) between the full inputs.

The heat equation and Gaussian integration by parts give
\(da_i=b_i\cdot dB_t/\sqrt{1-t}\) and
\(da_i'=-b_i'\cdot dB_t/\sqrt{1-t}\). In particular
\[
 \mathbb E\|a-u\|^2=\mathbb E\|a'-u\|^2
 \le \|p-u\|^2+Ps .                                      \tag{FC3}
\]
Set \(A=b_i/I(a_i)\), \(A'=b_i'/I(a_i')\), \(v=\Phi^{-1}(a_i)\),
\(w=\Phi^{-1}(a_i')\), and let \(K=\phi_c(v,w)\) be the bivariate
density. Write these quantities separately in each summand. Itô's
formula yields
\[
 H'(s)=\mathbb E\sum_i K
 \left[(1-c)\left(1-\frac{|A|^2+|A'|^2}{2}\right)
                 +\frac{|A-A'|^2}{2}\right]\ge0.           \tag{FC4}
\]
Indeed \(dc/ds=1-c\), \(\partial_c J_c=K\) by integrating the
mixed spatial derivative of the bivariate density, and
\((J_c)_{11}=-cK/I(a_i)^2,\ (J_c)_{12}=K/(I(a_i)I(a_i'))\)
with the analogous second diagonal entry. The mixed variation is
negative because the observations are opposite. The heat convolutions
are smooth on this time interval and the initial mixture justifies
taking expectations of all derivatives.

## Charging the four deficits

For \(q=-c\in[0,1/3]\), completing the square in \(v\) gives
\[
 \frac{K}{I(a_i)^2}\ge\frac1{\sqrt{1-q^2}}
       \exp\left(-\frac{w^2}{2(1-2q^2)}\right)
 \ge \frac{(0.61-9\|a'-u\|^2)_+}{\sqrt{1-q^2}} .
 \tag{FC5}
\]
For the last inequality use \(1/(2(1-2q^2))\le9/14\),
\(\|a'-u\|^2\ge(4/3)(a_i'-1/4)^2\) and the scalar bound
\[
 e^{-9x^2/14}+12\big(1/4-\Phi(-x)\big)_+^2\ge0.61
 \quad(x\ge0).
\]
Here \(x=|w|\), so either quantile tail is covered. The rational
verification is given below.

Set \(X=\|a-u\|^2,\ Y=\|a'-u\|^2\). Apply (FC5) to the unprimed
deficits in (FC4) and its reverse to the primed ones. Use (FC2) and
\[
 (\Delta-X)_+(0.61-9Y)_+
 \ge 0.61\Delta-0.61 X-9\Delta Y.
\]
For \(0\le s\le S=0.075\), \(q=1-(2/3)e^s\ge0.28\), so
\(1/\sqrt{1-q^2}\ge1.04\) and \(1-c\ge(2/3)(1+s)\).
By nonnegativity before these replacements and (FC3),
\[
 H'(s)\ge \frac{2(1.04)}{3}(1+s)
 \left[0.61\Delta-(0.61+9\Delta)(\|p-u\|^2+0.3581s)\right].
\]
The integral up to \(S\) is at least \(0.000755-0.056\|p-u\|^2\).
Drop the remaining nonnegative integral. Finally
\(h''(p)=2\sqrt2\exp(-(\Phi^{-1}p)^2/2)\ge1\) on \([1/8,7/8]\).
The first half of each Taylor segment from \(1/4\) lies there, giving
\(\sum h(p_i)\ge4h(1/4)+\|p-u\|^2/4\). This proves (FC1).

## Rational bounds and replay

Run `python3 research/plurality-stability/check_four_cut_interpolation.py`
from the repository root. The [checker](check_four_cut_interpolation.py)
uses alternating Taylor bounds for the exponential at negative arguments
and their integrals, Machin's identity for \(\pi\), and integer square
roots. For (FC5) use the decreasing exponential at each right endpoint
and the increasing squared positive part at each left endpoint on the
2000 intervals of width \(1/1000\) in \([0,2]\). Beyond 2 the squared
term suffices.

The quantile magnitude \(z=-\Phi^{-1}(1/4)\) lies between
\(0.674489\) and \(0.674490\). For the last scalar bound use
\[
 4h(1/4)=1/4-4\int_0^{1/3}
          \frac{\exp(-z^2/(1-q))}{2\pi\sqrt{1-q^2}}\,dq >0.125476 .
\]
Replace \(z\) by its lower bound for an upper integrand. The first
two derivatives of its logarithm have moduli below 2 and 5, respectively,
by differentiating on \([0,1/3]\). Thus the absolute second derivative
of the integrand is below 10. The composite midpoint error for 512
intervals is at most \(10/(27\cdot24\cdot512^2)\) before the factor four.
The computation checks scalar estimates only. The interpolation and
the application of the imported propeller theorem are written arguments.
