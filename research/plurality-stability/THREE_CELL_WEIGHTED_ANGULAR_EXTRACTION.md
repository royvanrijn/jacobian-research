# Label-dependent angular extraction

Let \(p,q\in\Delta_3\) be two circular width vectors, with arbitrary
ordinary realizations. Write \(A_i=\sin(\pi p_i)/\pi\),
\(B_i=\sin(\pi q_i)/\pi\), and let \(u_i,v_i\) be their first
complex moments. For harmonic \(m\), let \(\Delta_{m,i}\)
denote the aligned-arc pairing minus the actual pairing for label \(i\),
with the signed arc second moments when \(m=2\). Thus
\(\Delta_{1,i}=A_iB_i-\operatorname{Re}(u_i\bar v_i)\ge0\).

Choose a valid tradeoff \(0\le K_i\le4\) for each label,
\(\Delta_{2,i}\ge-K_i\Delta_{1,i}\). The same-side comparison
(GAC29) and crossing comparison (GAC30) supply such coefficients when
they are below four. The fallback four always applies: the derivative
of \(z+(2z^2-1)/4\) is nonnegative on \([-1,1]\), so circular
rearrangement gives \(\Delta_{1,i}+\Delta_{2,i}/4\ge0\).
If either width is zero or one, both nonconstant pair deficits for
that label vanish.
[The same-side and crossing tradeoffs](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#a-two-mode-comparison-at-the-half-width-boundary)

For \(a>0\), apply the monotone derivative-minorant construction
**separately to each label**. At \(z_i=-K_i/4\), the tangent to
\(a e^{az}\) has the form \(\lambda_i+4\mu_i z\), with
\[
  \lambda_i=a e^{-aK_i/4}(1+aK_i/4),
  \qquad
  \mu_i=\frac14 a^2 e^{-aK_i/4}.
\]
It follows from convexity that
\(e^{az}-\lambda_i z-\mu_i(2z^2-1)\) is nondecreasing.
Its rearrangement deficit for the selected label is nonnegative,
by circular rearrangement after adding a constant. Therefore the full
three-label von Mises loss is at least
\[
   \sum_i(\lambda_i\Delta_{1,i}+\mu_i\Delta_{2,i})
   \ge \sum_i a e^{-aK_i/4}\Delta_{1,i}.                 \tag{WE1}
\]
This construction does not use a common polynomial for all labels.
The original objective is a sum of scalar label pairings. Their
different remainders can be bounded separately, while the
three first moments in (WE1) still come from one assignment in
each circle and sum to zero. A crossing label with \(K_i=4\)
does not reduce the other two coefficients.

## Weighted first-moment closure

For any positive weights \(w_i\) and positive caps at both endpoints,
put
\[
 \Delta_w=\sum_i w_i\Delta_{1,i},\qquad
 r_i=B_i/A_i,\qquad c_i=(r_i-r_j)(r_i-r_k)
       \quad(\{i,j,k\}=\{1,2,3\}).
\]
Then
\[
 \Delta_w\ge
  \frac{\sum_i c_i A_i^2}{
            2\max\{\sum_i r_i/w_i,\ \max_i c_i/(w_i r_i)\}} .
                                                               \tag{WE2}
\]
Taking the maximum with zero and with the swapped bound is valid.
For caps on the boundary one may use zero in (WE2), or use the
weighted matrix comparison below. No lower bound is assumed on
outer widths in (WE1).

To prove (WE2), write \(e_i=A_i^2-|u_i|^2\),
\(f_i=B_i^2-|v_i|^2\), and
\[
  2\Delta_w=\sum_i w_i
     \left\{|\sqrt{r_i}u_i-v_i/\sqrt{r_i}|^2+r_i e_i+f_i/r_i\right\}.
\]
Using \(\sum_i v_i=0\) and weighted Cauchy--Schwarz gives
\[
  \left|\sum_i r_i u_i\right|^2
  \le \left(\sum_i r_i/w_i\right)
      \left(2\Delta_w-\sum_i w_i(r_i e_i+f_i/r_i)\right).
\]
The closing triple identity for the other slice gives
\(|\sum_i r_i u_i|^2=\sum_i c_i|u_i|^2\).
Consequently \(\sum_i c_i A_i^2\) is at most the right hand side of
the last inequality plus \(\sum_i c_i e_i\).
Writing \(L=\sum_i r_i/w_i\), replace its latter coefficient by
\(M=\max(0,\max_i c_i/(w_i r_i))\) times \(\sum_i w_i r_i e_i\).
Both this term and the squared difference spend the same budget
\(2\Delta_w\). Their coefficients are at most \(\max(L,M)\).
This proves (WE2). With unit weights (WE2) replaces the denominator
\(2(L+M)\) in [(DG26)](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#an-explicit-correction-for-angular-moment-closure)
by \(2\max(L,M)\).

For a second bound, work on \(H=\mathbf1^\perp\),
put \(V=P_H\operatorname{diag}(w)P_H|_H\) and let \(C_A,C_B\) be
the cap Grams from (DG33) restricted to \(H\).
For interior caps, write
\[
 h=\det(V)\sqrt{\det C_A\det C_B},\qquad
 F=\sqrt{\operatorname{tr}(C_A V C_B V)+2h},\qquad
 D=(V C_B V+h C_A^{-1})/F,\quad E=V D^{-1} V.
\]
The positive block form
\(\left(\begin{smallmatrix}D&-V\\-V&E\end{smallmatrix}\right)\)
bounds the actual weighted pairing by half the two diagonal forms.
Extend \(D,E\) by zero on the constant label direction, and write
\(\ell_i(D)=2D_{ii}+D_{jk}\) for the other two indices \(j,k\).
Since each actual closing triple has Gram determined by its three
squared lengths,
\[
 \Delta_w\ge \sum_i w_i A_iB_i
       -\tfrac12\sum_i\big(\ell_i(D)_+A_i^2+\ell_i(E)_+B_i^2\big).
                                                               \tag{WE3}
\]
The same proof works with \(C_A+\epsilon I_H,C_B+\epsilon I_H\)
in the choice of \(D,E\) and the original true caps in the resulting
bound. This defines a valid bound at boundary widths without
evaluating a reciprocal zero cap.

## Directed comparison on .920 annuli

At \(\rho=.920\), take the following three patches in the radial
survival variable \(e^{-t}\), with widths in units \(1/48\).

| Patch | Survival endpoints | Width numerators |
| --- | --- | --- |
| First | \(47/56,29/35\) | \(38,5,5\) |
| Second | \(45/56,223/280\) | \(15,24,9\) |
| Third | \(223/280,11/14\) | \(14,24,10\) |

All other widths may be arbitrary under ordinary balance. The
class is nonempty by assigning a constant width vector on the
complement after reserving the displayed masses.
Use \(K_{\max}=4\) on each first-to-second or first-to-third product,
with the fallback four for the crossing label. Put
\(a(t,s)=2\rho\sqrt{ts}/(1-\rho^2)\).
Factor the weights in (WE1) as
\(a e^{-a}\exp((4-K_i)a/4)\).
Since each \(\Delta_{1,i}\ge0\), the second factor can be frozen at
the minimum \(a\) on the product. The directed checker uses (WE2)
with these weights. The previous bounds in the table are the
maximum of (DG26) and (DG34), with unit weights, in the same
common \(K_{\max}\) extraction.

| Product | Previous normalized bound, above-rounded | New normalized bound, below-rounded |
| --- | ---: | ---: |
| First × second | .003540465 | .008843962 |
| First × third | .003900523 | .011527758 |

With \(d=1-\rho^2\), the common factored weight times the radial
Mehler prefactor is bounded below by
\[
  d^{-1}e^{-\rho^2(t+s)/d} a e^{-a}
    \ge (2\rho/d^2)\sqrt{ts}e^{-\rho(t+s)/(1-\rho)} .
\]
Under ordinary Gaussian radial measure on each endpoint,
this last product integrates via two \(\operatorname{Gamma}(3/2,1-\rho)\)
panel masses. Including both ordered products, the certified loss
added to the previous bound exceeds \(3.5\cdot10^{-7}\).
Every step uses the same width profile and leaves the aligned
signed Gamma comparison available. The improvement works for
all ordinary realizations of the declared widths.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_weighted_angular_extraction.py

[Directed checker](check_three_cell_weighted_angular_extraction.py)
· [Signed Gamma split](THREE_CELL_SIGNED_ANGULAR_GAMMA_SPLIT.md)

## Finite-profile experiment and the remaining debit

On the exact balanced .920 middle-law reference,
consider the limit of ordinary oscillating panel widths that
realize that finite law while maintaining exact Gaussian balance.
An order-four floating radial quadrature gives correction
\(2.08736\cdot10^{-5}\) using the common worst-label tangent and
\(3.62323\cdot10^{-5}\) after (WE1)--(WE3).
No correlation interval or unconditioned head region is certified
by those sampled numbers.

There is also a bound on the possible strength of two-mode
monotone extraction on a chosen actual trial. Denote the trial's
per-label deficits by \(d_1,d_2\), and for \(d_1>0\) put
\(u=d_2/(4d_1)\). Rearrangement for \(z\pm(2z^2-1)/4\)
implies \(|u|\le1\), and \(d_1=0\) forces \(d_2=0\).
For all \(\lambda,\mu\ge0\) satisfying
\(\lambda+4\mu z\le a e^{az}\) on \([-1,1]\),
\[
 \lambda d_1+\mu d_2
 \le
 \begin{cases}
     a d_1 e^{a u},& au\le1,\\
     a^2 e\,d_2/4,& au>1 .
 \end{cases}
\]
In the first case evaluate the derivative condition at \(u\).
In the second case evaluate it at \(1/a\) and use
\(1<au\) and \(\lambda\ge0\). The tangent at the evaluated point
attains the corresponding bound. Both optimizations use the same
actual trial for all radial pairs. Integrating their maxima on one
fixed trial bounds the best effect of extracting any such polynomial
even if the actual assignment is optimized jointly across all radii.

On the same middle law, a trial with consecutive arcs and one
numerically optimized rotation per panel atom gives
an estimated two-mode extraction ceiling of \(0.00121792\)
with label-dependent coefficients. The full Mehler loss of that
trial from independent alignment is approximately \(0.0137845\).
These estimates compare two calculations using the same trial.
They leave a substantial role for the full angular kernel in this
region, as in the
[near-diagonal angular comparison](THREE_CELL_NEAR_DIAGONAL_FULL_ANGULAR.md).
