# Radial curvature pays a full projected chord to \(0.90\)

Use the physical D900 first probe of the
[directed D900 comparison](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md#eliminating-a-projected-d900-box-at-090).
Let an ordinary balanced planar partition \(A\) have width profile
\(p\), and write its first probe vector as
\(\beta_1=(x_1,y_1-x_1,-y_1)\). If
\[
  |x_1-.239|\le .0086,\qquad |y_1-.206|\le .0086,
\]
then the regular simplex strictly improves \(A\) throughout
\([22/25,9/10]\).
The second probe and all angular slices are arbitrary. The left endpoint uses the
proved unrestricted comparison through \(22/25\). The right endpoint
uses the D900 price witness with its \(1/1000\) reserve on this same
rectangle.

A lower bound for candidate curvature from the radial Hermite sector
pays for the continuous comparison on this moment rectangle.

## Radial Laguerre curvature

Put \(t=|X|^2/2\), \(z=p-(1,1,1)/3\), \(d\nu(t)=e^{-t}dt\) and
\[
         a_j=\int L_j(t)z(t)\,d\nu(t),
\]
where the standard Laguerre polynomials are orthonormal for \(\nu\).
Projection onto radial functions commutes with the OU operator.
The planar OU generator \(\Delta-X\cdot\nabla\) sends a radial
function \(g(t)\) to \(2t g''(t)+2(1-t)g'(t)\).
The Laguerre equation then places \(L_j(t)\) in Hermite degree \(2j\).
Consequently the radial part of \(S_r(A)-1/3\) is
\(\sum_{j\ge1}r^{2j}|a_j|^2\). The remaining part has a nonnegative
Hermite spectrum, so its second derivative is nonnegative for \(r>0\).

More generally, if
\(\beta=\sum_{j=1}^J c_j a_j\) is a fixed physical probe, then
\[
 S_r''(A)\ge \sum_{j=1}^J (2j)(2j-1)r^{2j-2}|a_j|^2
       \ge
       \frac{|\beta|^2}
       {\displaystyle\sum_{j=1}^J
               \frac{c_j^2}{(2j)(2j-1)\ell^{2j-2}}}
       \qquad(r\ge\ell>0).                                    \tag{RCC1}
\]
Apply Cauchy--Schwarz in each label and sum, then use monotonicity
of \(r^{2j-2}\).
The probe is physical, so \(c_j\) does not change while
differentiating in \(r\).

Several probes give the joint form. With coefficient rows
\(c_{\alpha j}\), define
\(G_{\alpha\beta}=\sum_j c_{\alpha j}c_{\beta j}/
[(2j)(2j-1)\ell^{2j-2}]\). If \(G\) is invertible and
\(B_{\alpha i}=(\beta_\alpha)_i\), orthogonal projection in
the weighted Laguerre coefficient space gives
\(S_r''(A)\ge\operatorname{tr}(B^{\mathsf T}G^{-1}B)\).
A directed lower bound on this convex quadratic over a
projected moment cell can be used in the same chord charge.


For D900 the exact coefficients are
\(c_j=(9/10)^j d_j/2^{24}\), \(1\le j\le48\), where \(d_j\) is the
stored integer direction. The denominator in (RCC1) at \(\ell=22/25\)
is below \(143719/10^6\).
Throughout the stipulated box,
\[
 |\beta_1|^2\ge (.239-.0086)^2+(.206-.0086)^2
                  > (16/25)\,(143719/10^6).
\]
Thus the candidate curvature is uniformly greater than \(16/25\).

## The chord

Let \(X(r)=S_r(A)-S_r(T)\). The simplex curvature throughout
\([22/25,9/10]\) is below \(21/4\), by the same differentiation
and bound as in the
[directed D900 chord](check_three_cell_radial_angular_probe_transition.py).
It follows that \(X''(r)>-461/100\).
Write \(\lambda=(r-22/25)/(9/10-22/25)\).
The ordinary chord bound with this lower curvature gives
\[
 \begin{split}
 X(r)
 &\le(1-\lambda)X(22/25)+\lambda X(9/10)
             +\frac{461}{500000}\lambda(1-\lambda)\\
 &\le-\frac{39}{500000}\lambda .
 \end{split}                                                  \tag{RCC2}
\]
We used \(X(22/25)\le0\) and \(X(9/10)<-1/1000\) from the two
endpoint theorems. At the left endpoint uniqueness follows from
the unrestricted theorem, since the nonzero first probe excludes
an aligned simplex. The curvature correction makes the maximum
reflected chord charge \(0.000922\), below the right reserve.
Charging only the simplex curvature would give \(0.00105\).

One can keep the exact finite radial chord instead of a uniform
second-derivative cap. For any endpoints \(a<b\), a point
\(r=(1-\lambda)a+\lambda b\), and \(\lambda\in(0,1)\), put
\[
  \omega_j=(1-\lambda)a^{2j}+\lambda b^{2j}-r^{2j}.
\]
Convexity of the **nonradial** stability sector gives
\[
 \begin{split}
 X(r)\le{}&(1-\lambda)X(a)+\lambda X(b)\\
 &+(1-\lambda)S_a(T)+\lambda S_b(T)-S_r(T)
                                  -\sum_{j\ge1}\omega_j|a_j|^2 .
 \end{split}
\]
For a probe \(\beta=\sum_j c_j a_j\) the last sum is at least
\(|\beta|^2/\sum_j c_j^2/\omega_j\), since \(\omega_j>0\) in
the open chord. The corresponding joint Gram estimate uses the
same radial profile for every probe. Both bounds concern ordinary
partitions with the requisite endpoint estimates.

## Radially resolved extrapolation at a first contact

Suppose instead that \(A\) is tied with \(T\) at \(r\) and
\(S'_r(A)\ge S'_r(T)\). Let \(s\ge r\), \(q=s/r\), and \(k\ge1\)
be an integer. In the notation of (LMC2) define
\[
 \omega_n(r,s;k)
     =s^n-r^n[q^k+(n-k)(q^{k+1}-q^k)].
\]
Every \(\omega_n\) is nonnegative by the integer secant inequality.
Removing the known radial sector before applying that inequality to
the remaining nonnegative spectrum gives the stricter floor
\[
 S_s(A)-1/3\ \ge\
 J_r^k(s)+\sum_{j\ge1}\omega_{2j}(r,s;k)|a_j|^2.                \tag{RCC3}
\]
For \(r\) in a band \([\ell,u]\subset(0,s]\), a uniform lower
enclosure may use \(J_\ell^k(s)\) and \(\omega_{2j}(u,s;k)\).
Indeed the latter is nonincreasing in \(r\), since the subtracted
monomial tangent is the tangent of \(r^{n-k}\) evaluated at \(s\),
times \(s^k\).

This correction needs only existing probe coordinates if their
linear combination \(b=\sum c_j a_j\) annihilates each zero weight.
Weighted Cauchy--Schwarz gives
\[
 \sum_j\omega_{2j}|a_j|^2
        \ge \frac{|b|^2}{\sum_{j:c_j\ne0} c_j^2/\omega_{2j}}.
\]
For \(k=1\), cancel just \(j=1\) by using
\(\beta_2-\alpha\beta_1\) for the D900 probes, with \(\alpha\)
their ratio of first Laguerre coefficients.
At the previously tested four-coordinate D900 center,
the checker gives an additional radial floor greater than
\(0.000785\) from \(.90\) to \(.95\) and \(0.001844\)
from \(.90\) to \(.975\).
Inequality (RCC3) applies at a left contact.
It can be compared with any rigorous angular-compatible upper
bound at \(s\), without assuming simplex optimality at \(s\).

## Directed replay

Run from the repository root.

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_sector_chord.py

The checker uses the stored dyadic D900 probes, exact rational
Laguerre arithmetic, and Arb for the simplex curvature cap.
The right endpoint uses the separately verified D900 price witness.
