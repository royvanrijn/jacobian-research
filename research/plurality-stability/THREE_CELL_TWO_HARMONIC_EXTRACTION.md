# A shaped positive-slack extraction

Use \(H\) from PT5 and let
\(H_m=H(\cos(m\pi v))\). In addition to PT5, the positive
slack satisfies
\[
 H(e^{a\cos(\pi v)})
 \ge a\left(\frac45 H_1+\frac9{125}H_2\right),
 \qquad a\ge0. \tag{SPT1}
\]
The bound holds for every mass pair \(S=(p+q)/2\in\Delta_3\).
Its right-hand side is nonnegative, because the polynomial
\(c+(9/100)(2c^2-1)\) is increasing and convex on \([-1,1]\).

The directed check applies PT7 to each of the 13 shifted
powers after subtracting \(b_j(H_1+(9/100)H_2)\). It uses
the two old equality charts and directed rational boxes on the
remaining \(t,y\) domain. The exact coefficients are in the
checker. There are 1100 intervals \([l,u]\) of width \(1/100\)
covering \(0\le a\le11\). On 897 intervals the retained scalar
power sum verifies \(e^{-u}\sum_{j=1}^{13}b_jl^{j-1}/j!\ge4/5\).
For the other 203 intervals, directly apply PT7 to
\[
 e^{-u}\sum_{j=1}^{13}\frac{l^{j-1}}{j!}(1+c)^j
     -\frac45\left(c+\frac9{100}(2c^2-1)\right).
\]
Its positive slack is nonnegative throughout the mass
triangle. Each retained shifted power has nonnegative
slack, so the coefficient lower envelopes hold for the
entire interval. For \(a\ge11\), the global PT5 hinge
argument gives \(H(e^{ac})\ge(59/78)a^2H_1\).
Since \(H_2\le4H_1\) by PT6, the large-\(a\) estimate
implies SPT1 on the remaining range.

The additional harmonic can be retained using moments of
one radial profile. Write \(z=p-p_*\), \(R=\mathbb E|z|^2\),
\(\mu=\mathbb E z\), with expectations under the first tilt.
For an independent copy \(q\), PT7 and the cosine addition
identity give
\[
\begin{split}
 \mathbb E[\pi^2H_2((p+q)/2)]
 ={}&-\frac{27}{16}(R+|\mu|^2)\\
 &+\frac18\left(
  \sum_i(\mathbb E\cos(2\pi p_i))^2
  -\sum_i(\mathbb E\sin(2\pi p_i))^2+\frac32\right).
\end{split}
\tag{SPT2}
\]
Indeed \(P_2=-27/8\) in the normalization of PT7,
and \(\mathbb E|S-p_*|^2=(R+|\mu|^2)/2\).

Let \(F\) and \(N\) be the linear combined and negative
first-tilt gains. The available first contribution from
SPT1 is
\[
 \frac45F+\frac15N
    +\frac9{125}\mathbb E[\pi^2H_2].
\]
This inference uses the alternative positive extraction
once. It leaves the negative angular orders separate.
The old PT5 gain is still available, and one can also
take the pointwise maximum of the two lower bounds for the
positive slack before integration. The second harmonic can
have either sign, so an improved radial gain needs a joint
moment or shape argument. This is a new valid extraction
inequality, not a certified shift of the correlation frontier.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_two_harmonic_extraction.py --workers 2
~~~

## Incorporation into the same signed support

For \(\theta=4/5\) and \(\chi=9/125\), write
\(\gamma=\lambda\theta+t\), \(b=\lambda\chi/\gamma\),
\(q_{\rm eff}=[\lambda(f_1-(1-\theta)N_0)+tq]/\gamma\).
Here \(N_0 V\) is the independent directed lower bound on
the first negative slack. After including the first moment
comparison, the signed angular part in the normalized
support is
\[
\begin{split}
 \|s_1\|^2
 &+(11/4+q_{\rm eff}+27b/16)R\\
 &-(5/4+q_{\rm eff}-27b/16)|\mu|^2\\
 &+\frac b8(\|s_2\|^2-\|c_2\|^2)-\frac94-\frac{3b}{16},
\end{split}
\]
where \(s_\ell=\mathbb E\sin(\ell\pi p)\) and
\(c_\ell=\mathbb E\cos(\ell\pi p)\) componentwise.
The elementary inequality
\(\sum_i\cos(4\pi S_i)\ge-3/2\) follows by expanding a sum of
three unit complex numbers in squared modulus. The angles add
to \(4\pi\), so this gives
\(\mathbb E[\pi^2H_2]\ge-(27/16)(R+|\mu|^2)\).
Discarding the difference of the second-harmonic squares and
its constant therefore yields a two-harmonic consequence
with no new outer coordinates. To retain that difference
itself, the negative \(c_2\) quadratic admits an unrestricted
tangent upper price. The positive \(s_2\) square uses a box
secant as for \(s_1\). These add pointwise trigonometric probes
to the existing support, and all probes concern one width law.
The \(s_2\) and \(c_2\) probes require their own angular-grid
curvature charges, bounded by \(4\pi^2\) per unit coefficient.
This construction remains a proposed integration. The
directed stage results use the original PT8 fraction.
