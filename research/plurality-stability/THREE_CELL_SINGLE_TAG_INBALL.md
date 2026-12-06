# A centered inball bound by exact radial and Borell comparisons

For every \(r\in[.892,.920]\), a balanced planar partition
with stability at least that of the regular simplex must
give more than \(1/4000\) Gaussian mass inside the centered
ball \(B_{21/25}\) to labels other than any one prescribed
label. The proof does not assume stationarity.

Let \(C=B_{21/25}\) and let \(D\) be the concentric
Gaussian ball of mass \(1/3\), so \(C\subset D\).
First suppose that \(A_i\) contains \(C\) almost everywhere.
Put \(B=A_i\setminus C\), with mass
\(m=1/3-\gamma(C)\). The score \(T_r1_C\) is radial
and decreasing with radius. Condition on the perpendicular
component of a Gaussian of fixed variance and translated mean.
The probability of a centered interval in the remaining
coordinate decreases with the nonnegative mean shift.
Thus for the fixed volume and support \(B\subset C^c\),
its cross pairing against \(C\) is maximized by the adjacent
annulus \(D\setminus C\). Borell halfspace comparison bounds
the self-pairings of \(B\) and of both other labels separately.
Hence
\[
 S_r(A)\le
    2\langle1_C,T_r1_D\rangle-\langle1_C,T_r1_C\rangle
         +J_r(m)+2J_r(1/3),                                  \tag{IB1}
\]
where \(J_r(v)\) is the joint probability of two standard
Gaussians of correlation \(r\) both lying below
\(\Phi^{-1}(v)\). The replay verifies that this upper bound
is strictly below \(S_r(T)-1/1000\) on the specified band.

For the radial pair term put \(d=1-r^2\), \(t=|x|^2/2\),
\(t_0=(21/25)^2/2,\ t_1=-\log(2/3)\), and let \(c_k,b_k\)
be the shape-\((k+1)\), unit-scale Gamma CDFs at
\(t_0/d,t_1/d\), respectively. The positive Bessel expansion
of the radial kernel against \(e^{-t}dt\) gives the exact
series
\[
  2\langle1_C,T_r1_D\rangle-\langle1_C,T_r1_C\rangle
     = d\sum_{k\ge0} r^{2k} c_k(2b_k-c_k).
\]
Since \(0\le c_k\le b_k\le1\), every summand coefficient
\(c_k(2b_k-c_k)\) is between zero and one. The omitted
tail after degree \(N\) is at most \(r^{2N+2}\).
Gamma CDFs are evaluated at the two directed correlation
endpoints by monotonicity of the argument. Finite survival
values use \(e^{-x}\sum_{h=0}^k x^h/h!\).
For a halfspace, the bivariate Gaussian derivative identity
at threshold \(z=\Phi^{-1}(v)\) and the substitution
\(s=\sin\theta\) give
\[
 J_r(v)=v^2+
   \frac1{2\pi}\int_0^{\arcsin r}
            \exp\left(-\frac{z^2}{1+\sin\theta}\right)d\theta .
\]
This is increasing in \(r\). At the upper endpoint of each
rate slab evaluate a directed upper Riemann sum on 4096
equal angular intervals using the increasing integrand.
Compare with the exact simplex value at the lower rate
endpoint by monotonicity. The checker uses \(N=155\)
and 112 slabs.

For an arbitrary balanced ordinary partition put
\(\delta=\gamma(C\setminus A_i)\). Relabel all of
\(C\setminus A_i\) as \(i\), recording how much mass was
removed from each other label. In \(A_i\setminus C\) choose
disjoint measurable pieces of exactly those masses and
relabel them with the corresponding labels. This is possible
by Gaussian nonatomicity because
\(\gamma(A_i\setminus C)=1/3-\gamma(C)+\delta\ge\delta\).
The resulting ordinary partition has the original Gaussian
masses and contains \(C\) in its \(i\)-cell. Exactly
\(2\delta\) Gaussian mass changes label, so the two-noisy-endpoint
union bound gives a stability difference of at most
\(4\delta\). Equation (IB1) then contradicts \(S_r(A)\ge S_r(T)\)
when \(\delta\le1/4000\).

This applies to arbitrary angular arrangements. The radius
does not reach the smaller purely centered cores exhibited
by the fitted width profiles.

[Directed replay](check_three_cell_single_tag_inball.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_single_tag_inball.py
~~~
