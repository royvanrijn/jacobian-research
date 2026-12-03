# Conditional pose matching and the nonlocal first variation

Fix \(s,q\in(0,1)\), put \(h=\sqrt{1-s^2}\), and use a common
observation \(X\) for the Gaussian pair
\[
  Y=sX+hZ,\qquad Y'=sX+hZ',
\]
where \(X\) is independent of the standard planar residuals
\(Z,Z'\) of correlation \(q\). The unconditional correlation
is \(r=s^2+h^2q\). At a fixed observation the conditional masses
can be matched by a translated regular tripod. The exact conditional
affine regret controls the mismatch of centroids and the variation
of the fitted translation, as in (CP3) and (CP6). The conditional nonlocal first variation can be linear even
when that joint matching penalty is fourth order.
An exact identity below places the missing contribution in a term
that retains two centers and vanishes for a fixed fitted pose.

## Balanced competitors with unchanged conditional poses to first order

Let \(T\) be the centered, equally labeled regular tripod in the
plane. Fix any nonzero observation \(x_0\) and any integer \(M\ge1\).
There are ordinary balanced planar partitions \(A_\varepsilon\) tending
to \(T\) as \(\varepsilon\downarrow0\) with the following properties.

- Their conditional masses at \(x_0\) and all their original
  Gaussian masses agree exactly with those of \(T\).
- Every spatial derivative of \(T_s1_{A_\varepsilon}\) at \(x_0\)
  through order \(M\) differs from its value for \(T\) by
  \(O(\varepsilon^2)\).
- Their conditional agreement at \(x_0\) for the residual
  correlation \(q\) increases by \(c\varepsilon+O(\varepsilon^2)\)
  for some \(c>0\).

In particular, at this observation the fitted translation equals the
reference translation exactly, its derivative and the raw conditional
centroids differ by \(O(\varepsilon^2)\), and the quadratic correction in
(CP3) is \(O(\varepsilon^4)\). A conditional upper bound that is locally
Lipschitz in the posterior jets and sharp at the regular tripod would
contradict these perturbations. The same applies to a conditional relative
bound that charges only a linear error in the matched centroid difference.

To prove this, use conditional coordinates \(z=(Y-sx_0)/h\).
The reference in these coordinates is \(Y_p=T+p\) at
\(p=-s x_0/h\ne0\). Choose its ray \(p+t\tau\), \(t>0\),
between labels \(i,j\), with unit normal \(n\) into \(i\) and
\(n\cdot p\ne0\). Such a ray exists because the normals span the
plane. The \(q\)-score contrast of the two labels evaluated on
the supporting line is
\[
 U(t)=T_q(1_{Y_{p,i}}-1_{Y_{p,j}})(p+t\tau).
\]
It is real analytic in \(t\), by Gaussian convolution.
In the positive ray direction the spectator probability tends
to zero and
\[
 \lim_{t\to+\infty} U(t)
       =2\Phi\!\left(-\frac{(1-q)(p\cdot n)}{\sqrt{1-q^2}}\right)-1
       \ne0.
\]
In the opposite direction both indicated labels have probability
tending to zero, since that direction is strictly inside the
spectator sector. These are the shifted-plate limits used by
Heilman–Mossel–Neeman. Hence \(U\) cannot be a polynomial on
any open subinterval of the ray.

Write \(\phi(t)=\phi_2(p+t\tau)\) for the conditional Gaussian
line density here and
\(\psi(t)=h^2\phi_2(sx_0+h(p+t\tau))=h^2\phi_2(ht\tau)\)
for the global Gaussian density written in these local coordinates.
When restricted to this ray, all derivatives of the posterior
mass test through order \(M\) are of the form
\(\phi(t)\) times a polynomial of degree at most \(M\).
The line functional \(U\phi\) is outside the span of
\(\psi,\phi,t\phi,\ldots,t^M\phi\) on every nonempty
open interval of the ray. Indeed an identity extends to the full
line by analyticity. The ratio \(\psi/\phi\) has growth
\(\exp((1-h^2)t^2/2+O(|t|))\) as \(t\to+\infty\),
so boundedness of \(U\) forces the coefficient of \(\psi\)
to vanish. The finite polynomial then contradicts the two limits.

Choose a compactly supported smooth ray speed in the common kernel
of these finite line functionals that gives a positive integral
against \(U\phi\). Such a speed exists by the nonspan conclusion.
Use small normal graphs supported strictly on the relative
interior of the ray, so the spectator set is unchanged.
The two first-variation rows for global and conditional volume
are independent, since \(\psi/\phi\) is nonconstant. Two fixed
additional speeds with invertible volume derivative matrix
therefore correct both masses exactly by the implicit function
theorem. Their coefficients are \(O(\varepsilon^2)\), because
the initial speed is in the first-order kernel. The other
label's volume follows by preserving their union. The higher
conditional jets have vanishing first variation by construction.
The score contrast gives the first variation of conditional
agreement, with factor two for the two endpoints. The two
changed-endpoint term is \(O(\varepsilon^2)\) on these compact
strips, because the joint Gaussian density at fixed \(q<1\)
is bounded there. This yields all conclusions.

The centered simplex first variation for the unconditional
problem is zero. Indeed averaging the conditional first variation
over \(X\) integrates each conditional agreement kernel against
the true joint law of \(Y,Y'\), which yields the ordinary
\(r\)-score contrast, zero on the fixed centered ray. The improvement concerns the fixed observation.

## A two-center identity for the linear term

Allow a measurable family \(W_x=1_{T+a(x)}\) of fitted translations
in physical coordinates, with the same labels and orientation.
Set \(b_x=f-W_x\) and
\[
 U_x(y)=\mathbb E[1_T(Y')\mid X=x,Y=y],\qquad
 \overline W(y)=\mathbb E[W_X(y)\mid Y=y].
\]
Let \(X'\) be an independent copy of \(X\) conditionally on \(Y\).
Conditional covariance gives the exact identity
\[
\begin{split}
 \mathbb E[b_X(Y)\cdot U_X(Y)]
   ={}&\mathbb E[(f(Y)-\overline W(Y))\cdot T_r1_T(Y)]\\
     &-\tfrac12\mathbb E[(W_X(Y)-W_{X'}(Y))
                                   \cdot(U_X(Y)-U_{X'}(Y))].
                                                               \tag{PC1}
\end{split}
\]
To see this, condition on \(Y\). The conditional mean of \(U_X\)
is \(T_r1_T(Y)\), and the difference of the two \(b\)-values is
minus the difference of the two \(W\)-values. The last term
vanishes identically for any fixed pose. In particular it retains
the Euclidean translation symmetry needed in the high-rate local
comparison.

There is an absolute upper bound retaining actual fitted pose
increments:
\[
 \left|\tfrac12\mathbb E[(W_X-W_{X'})(Y)
                                   \cdot(U_X-U_{X'})(Y)]\right|
 \le \frac{2s}{h^2}\sqrt{\frac{1-q}{1+q}}\,
                    \mathbb E[|X-X'|\,|a(X)-a(X')|].             \tag{PC2}
\]
Indeed the law defining \(U_x(y)\) has mean
\(qy+s(1-q)x\) and standard deviation \(h\sqrt{1-q^2}\).
The Gaussian derivative formula bounds its label-vector
Lipschitz constant in \(x\) by
\(\sqrt{2/3}\,(s/h)\sqrt{(1-q)/(1+q)}\).
For a unit directional innovation, center each label indicator
and sum the Cauchy–Schwarz bounds, using that the sum of their
variances is \(\le2/3\).
Also \(Y\) conditionally on \(X,X'\) has covariance
\(h^2 I/(1+s^2)\), since one can generate \(X\) and \(X'\) as
\(sY\) plus independent \(h\)-Gaussian innovations.
If two translated tripod labels differ, at least one pair
normal coordinate lies between the two corresponding thresholds.
The sum of the three conditional Gaussian strip probabilities is
at most \(3\phi_0\sqrt{1+s^2}\,|a(X)-a(X')|/h\).
Two distinct label indicators have Euclidean difference
\(\sqrt2\). Multiplying these bounds and retaining the factor
one-half gives (PC2) with the stated conservative constant.

If \(a\in W^{1,2}(\gamma_2;\mathbb R^2)\), then
\(\mathbb E|X-X'|^2=4h^2\) and
\(\mathbb E|a(X)-a(X')|^2\le2h^2 \int\|Da\|_F^2\,d\gamma_2\),
by the Hermite energy formula at correlation \(s^2\).
Consequently (PC2) is bounded by
\[
            6s\sqrt{\frac{1-q}{1+q}}\,
                             \|Da\|_{L^2(\gamma_2)} .
\]
The bound is linear in pose variation, and (CP6) supplies a
quadratic contribution. A relative comparison requires the sign
or cancellation of the covariance in (PC1).

The affine part of the local CP3 residual has an exact weighted
trace form. Put \(\xi=\Pi^{-1}(p(x))\), \(C=(c_i)\) and let
\(L(\xi)\) be the three-edge conditional Gaussian wall Laplacian.
For \(a(x)=sx-h\xi\),
\[
 I(p(x))-\sum_i c_i\cdot m_i(x)
    =\frac1s\operatorname{tr}\!\left(C^{\mathsf T}L(\xi)C\,Da(x)\right)
    \ge\frac{\|L(\xi)C\,Da(x)\|_F^2}{10\phi_0s^2}.
\]
It follows from \(D\Pi=L C\), the Gaussian boundary expression
\(\sum_i c_i\cdot m_i^{p}=I(p)\), and (CP1) at matching prices.
This weighted trace uses the same three edges and the same
conditional assignment. Its relation to the signed covariance
in (PC1) remains open.

## Sources

[Heilman–Mossel–Neeman, Theorem 2.6 and Lemma 4.1](https://arxiv.org/abs/1403.0885)
give shifted-tripod nonoptimality and the analytic line limits.
The extra constraints used above preserve exact global and
conditional masses and retain arbitrary posterior jets to first
order at one shared observation.

[Conditional centroid support and pose variation (CP1)–(CP6)](THREE_CELL_CONDITIONAL_CENTROID_PENALTY.md)

[Local-state obstruction with two observations](GAUSSIAN_BELLMAN_LOCAL_STATE_RIGIDITY.md)
