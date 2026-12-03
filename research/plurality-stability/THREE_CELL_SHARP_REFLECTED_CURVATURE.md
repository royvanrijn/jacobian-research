# Reflected Hermite curvature for the join to \(39/50\)

**Replay status.** The radial endpoint reserves and interval claims using the projected clipping or higher-tilt mean bank are pending corrected replay. [Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)


Balanced three-cell simplex optimality and uniqueness hold
for all \(0<\rho\le39/50\). The join from \(31/40\) uses the
proved endpoint reserves \(1/500\) and \(10^{-5}\).
The curvature estimate retains the sign of the ray flux,
reflection of the aligned arcs, and a single joint angular
estimate across the first five Hermite degrees.
[Two-anchor comparison and notation](THREE_CELL_PROFILE_SINE_COMPARISON.md#interpolation-between-two-relative-anchors)

Fix a balanced width profile \(p(t)\), put \(z=p-p_*\), and take \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\). For each label, let \(e_i\) be the aligned-arc indicator minus the reference simplex sector indicator. Write \(X_\rho=-2L_\rho+Q_\rho\) for the corresponding aligned-arc gain and set \(u=\rho/\sqrt{1-\rho^2}\). For an endpoint \(s\), use the same initial physical radial row \(B_s(p)=\int W_{0,s}(\sqrt{t/(1-s^2)})|z(t)|^2\,d\nu(t)\) as the prior comparison.

## Signed score curvature

Use \(\theta_0=\pi/3\), \(a=u|x|\), and
\[
 F_a(\theta)=\sin\theta\,\phi(a\sin\theta)\Phi(a\cos\theta).
\]
The derivative in \(a\) of angular mass on \([\alpha,\beta]\) is \(F_a(\beta)-F_a(\alpha)\). For an endpoint shift of size \(v\), the corresponding positive score gap is the mass of \([0,v]\) minus the mass of an interval \(I\) of length \(v\). An inward shift has \(0\le v\le\theta_0\) and \(I=[2\theta_0-v,2\theta_0]\). An outward shift has \(0\le v\le2\theta_0\) and \(I=[2\theta_0,2\theta_0+v]\). Its second \(a\)-derivative is therefore
\[
 \partial_a F_a(v)-\int_I\partial_\theta\partial_a F_a(\theta)\,d\theta.       \tag{SC1}
\]
Here \(I\subset[\theta_0,4\theta_0]\), so \(c=\cos\theta\le1/2\) there. With \(b=\sin\theta\) and \(H(t)=e^{t^2/2}\Phi(t)\), the derivative in the integral is
\[
 \partial_\theta\partial_aF_a(\theta)=\phi(0)e^{-a^2/2}
 \left[-3a b^2c H(ac)+a^2b^4H'(ac)+\phi(0)(c^2-b^2)\right].
\]
The integral representation of \(H\) gives \(H'\ge0\). Its term can be dropped from the upper bound in (SC1) because of the minus sign. When \(c>0\), use \(3(1-c^2)c\le9/8\) on \(c\in[0,1/2]\) and \(H(ac)\le e^{a^2/8}\). When \(c\le0\), the signed term \(3ab^2cH(ac)\) is nonpositive. Also \(\partial_a F_a(v)\le\phi(0)^2e^{-a^2/2}v\) since \(0\le v\le2\pi/3\). Integrating the score gap from \(v=0\) to \(v=\pi|z_i|\) gives
\[
 2\partial_u^2 L_\rho
 \le \pi\int |x|^2\left[
           \tfrac98\phi(0)a e^{-3a^2/8}
           +2\phi(0)^2e^{-a^2/2}\right]|z(t)|^2\,d\nu(t).
                                                                          \tag{SC2}
\]
The argument uses the signed second derivative of the angular flux. Differentiation under the radial integral follows from the uniform Gaussian \(L^1\) derivative bounds for the translated angular masses.

## Reflected Hermite head

For angular harmonic \(k\ge1\) define the transfer coefficient
\[
 a_{i,k}(p)=\frac{\sin(k\pi p_i)-\sin(k\pi/3)}{k\pi}.
\]
It is the cosine coefficient in the bisector frame of label \(i\). Reflection about that bisector makes the sine coefficient zero. Throughout the simplex the following joint bounds hold:
\[
      \sum_i a_{i,k}(p)^2\le\beta_k |p-p_*|^2,
 \qquad
 (\beta_1,\beta_2,\beta_3,\beta_4,\beta_5)
  =\left(\tfrac12,\tfrac{13}{25},1,\tfrac{13}{25},\tfrac{13}{25}\right).
                                                                          \tag{SC3}
\]
The case \(k=3\) follows from the sine difference quotient. For the other harmonics the directed check covers the ordered chamber \(p=(t_0,(1-t_0)/2-y,(1-t_0)/2+y)\) with \(t_0,y\ge0\), \(3t_0+2y\le1\). On \(\max_i|p_i-1/3|\le1/100\), each difference quotient is at most \(|\cos(k\pi/3)|+k\pi/100\) in absolute value. Its square is strictly below the displayed \(\beta_k\). The remaining boxes use the difference between the sides of (SC3) and its full-box first derivatives. The checker visits 157, 255, 267 and 295 boxes for \(k=1,2,4,5\), respectively. Permutation symmetry covers the full simplex.

For Hermite degree \(m=2j+k\), the radial factor of an orthonormal polar probe is
\[
 b_{jk}(t)=\sqrt{\frac{j!}{(j+k)!}}\,t^{k/2}L_j^k(t),
\]
with \(L_j^k\) the associated Laguerre polynomial. Its angular factor is \(1\) for \(k=0\) and one of \(\sqrt2\cos(k\theta),\sqrt2\sin(k\theta)\) for \(k>0\). Orthogonality follows from the \(t^ke^{-t}\) Laguerre weight and the angular harmonics. The functions with \(2j+k=m\) have polynomial degree \(m\), are orthogonal to lower-degree polynomials, and give the \(m+1\) basis vectors in this Hermite eigenspace. The basis can be rotated to each label's bisector when computing that label's squared projection norm.

For \(k=0\), replace \(L_{m/2}^0\) by \(L_{m/2}^0-c_{m/2}\) in the transfer integral using \(\int z_i\,d\nu=0\). Take \(c_1=393/1000\) and \(c_2=161/500\). Weighted Cauchy–Schwarz and (SC3) give
\[
 \begin{split}
 W_m(e)&\le B_s(p)\int
 \frac{K^{\rm ref}_m(t)}{W_{0,s}(\sqrt{t/(1-s^2)})}\,d\nu(t),\\
 K^{\rm ref}_m(t)&=
 {\bf1}_{m\ {\rm even}}\big(L_{m/2}^0(t)-c_{m/2}\big)^2
 +2\sum_{\substack{2j+k=m\\k>0}}\beta_k b_{jk}(t)^2.
 \end{split}                                                               \tag{SC4}
\]
Indeed the \(k>0\) part for all labels is \(2\sum_i(\int b_{jk}a_{i,k}\,d\nu)^2\), bounded by the common radial probe norm times \(2\beta_k B_s(p)\). The \(k=0\) part uses the analogous estimate on the centered probe and \(z_i\).

## Directed chord and endpoint requirement

All \(m\ge6\) give nonnegative second \(u\)-derivative of their \(\rho^m\) coefficients throughout this interval, since \(3u^2<5\). For \(m\le5\), apply (SC4) to the adverse coefficients \(m u^{m-2}(1+u^2)^{-m/2-2}(3u^2+1-m)\). The directed calculation uses each singleton endpoint row separately. It encloses the radial polynomial integrals from (SC4) with the earlier initial-row check and bounds (SC2) pointwise on the same row. Four equal \(u\)-subintervals control the curvature rate. In the exterior, the Gaussian weight times each polynomial in (SC2) is decreasing after the checked cutoff. Thus, for both endpoint rows,
\[
 \partial_u^2X_\rho\ge-C B_s(p),\qquad C<17.289,\qquad
 C(u_+-u_-)^2/8<0.000874.                                                  \tag{SC5}
\]
The directed upper bounds are \(17.288288400350\) and \(0.000873458881\).

Let \(B_*=\min(B_{31/40},B_{39/50})\). If the endpoint deficits have relative reserves \(\epsilon_-=1/500\) and \(\epsilon_+=1/4000\), the chord estimate is strict because
\[
       C(u_+-u_-)^2/2<(\sqrt{\epsilon_-}+\sqrt{\epsilon_+})^2.
\]
It follows from dividing the weighted endpoint reserves by the product of the two interpolation weights and minimizing over that weight. A verified \(1/4000\) reserve at \(39/50\), together with the [existing left reserve](THREE_CELL_PROFILE_SINE_LARGER_RESERVE.md), would therefore close \([31/40,39/50]\). The current [singleton comparison](THREE_CELL_PROFILE_SINE_78.md) uses reserve \(10^{-5}\).

## Joint curvature with the proved reserves

The positive term \(3ab^2cH(ac)\) in (SC1) can occur only
during an inward shift larger than \(\pi/6\). Its contributing
angular interval has length \((v-\pi/6)_+\). For the total
inward endpoint shift \(V=\pi(1/3-p_i)\le\pi/3\), one has
\[
  \int_0^V(v-\pi/6)_+\,dv
     =\tfrac12(V-\pi/6)_+^2\le V^2/8 .
\]
Thus (SC2) holds with \(9/32\) in place of \(9/8\).
The estimate is pointwise across the entire label simplex.

For each endpoint row let \(\omega(t)=W_{0,s}(\sqrt{t/(1-s^2)})\).
The remaining adverse spectral curvature uses
\[
 d_m(u)=\left[m u^{m-2}(1+u^2)^{-m/2-2}(3u^2+1-m)\right]_+,
 \qquad 1\le m\le5.
\]
At a fixed \(k\), keep the radial probes \(b_{jk}\) for all
degrees \(2j+k\in[1,5]\) together. In \(L^2(\omega\,d\nu)\)
their representers are \(b_{jk}/\omega\). For \(k=0\) project off
the balance representer \(1/\omega\). For any matrix \(D\) with
diagonal entries \(d_{2j+k}\), the squared norm of the
weighted feature map is the largest eigenvalue of
\(D^{1/2}G_k D^{1/2}\), where \(G_k\) is the Gram matrix of
those representers. Increasing \(D\) gives an upper bound
by the corresponding inequality of quadratic forms in the
original Hilbert space.

The directed check gives upper bounds for these six squared
operator norms
\[
 (\lambda_0,\ldots,\lambda_5)
       =(1.78,\ 1.41,\ 1.28,\ 1.01,\ 0.65,\ 0.26).
\]
The two endpoint rows are verified separately and the interval in
\(u\) is split into eight parts. On each part, upper diagonal
bounds for \(D\) and positive Schur pivots of
\(\lambda_k I-D^{1/2}G_kD^{1/2}\) verify the operator norm bound.
To enclose the Gram entries put \(t=(1-s^2)y^2\). The factor
\(y\) in \(W_{0,s}\) cancels the radial Jacobian, giving the
weight \(8d e^{(\kappa-d)y^2}/Q(y)\) on \(0\le y<10\), where
\(d=1-s^2\) and \(W_{0,s}=yQ(y)e^{-\kappa y^2}/4\).
The checker integrates the signed polynomial entries by interval
enclosures on the core and incomplete Gamma integrals in the
exterior. Their powers are integer since probes of the same
harmonic are multiplied. The \(k=0\) Gram is then projected
using the scalar Schur complement for \(1/\omega\).

The same label width produces every angular harmonic. A direct
check over the ordered width chamber gives the joint inequality
\[
 \lambda_0|z|^2+2\sum_{k=1}^5\lambda_k\sum_i a_{i,k}(p)^2
                  \le 5.83\,|z|^2.                             \tag{SC6}
\]
It uses the same derivative enclosure as (SC3) and visits 1155
boxes. The central box estimate uses
\(\max_i|z_i|\le1/1000\). Combining (SC6) with the operator
norm bounds on \(a_{i,k}\) and \(z_i\) gives
\(\sum_{m=1}^5d_m(u) W_m(e)\le5.83B_s(p)\).
This keeps the across-degree interaction within each angular
mode and the shared widths across different modes.

Combining this spectral bound with the smaller signed score
bound gives, for both endpoint rows,
\[
 \partial_u^2 X_\rho\ge -8.82 B_s(p),\qquad
 C(u_+-u_-)^2/8<0.000446,                                      \tag{SC7}
\]
where the actual directed curvature bound used for the chord
is \(C<8.819094\).
The chord coefficient \(4\cdot0.000446\) is strictly
less than \((\sqrt{1/500}+\sqrt{10^{-5}})^2\).
Consequently the endpoint archives give strict deficit throughout
\([31/40,39/50]\) for every nonconstant balanced width profile.
The constant-width angular equality case, planar dimension reduction
and the adjoining lower interval yield unrestricted simplex
optimality and uniqueness up to rotations, relabelling and null sets
for every \(0<\rho\le39/50\) in every \(d\ge2\).
Gaussian-to-discrete transfer gives the sharp asymptotic
balanced low-influence voting bound throughout the joined range.

[Directed reflected-curvature checker](check_three_cell_sharp_reflected_curvature.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_sharp_reflected_curvature.py
~~~
