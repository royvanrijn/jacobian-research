# Rigidity for shallow transfers at intermediate correlations

Let \(9/10\le r\le91/100\), and let \(A\) be an ordinary balanced
planar partition. Align the simplex \(T\) by its centroid matrix as
in (B12), and write \(D=\gamma_2(A\ne T)>0\).
Set \(R=19\) and \(h=21/10000\).
If all transfers in \(B_R\) have inward depth at most \(h\) in
their reference pair planes, the simplex has strictly greater
noise stability. For \(D\ge10^{-53}\) the deficit is at least
\(L_c/1000+0.55L_o\) throughout the stated distance range.
For \(10^{-53}\le D\le1.5\cdot10^{-5}\) the proof gives
\[
           S_r(T)-S_r(A)
               \ge \tfrac3{1000}L_c+\tfrac{55}{100}L_o ,
               \tag{STP1}
\]
where \(L_c,L_o\) are the exact score regrets in the core and its
exterior. The smaller distances are covered by (DT3).
An actual balanced score winner with \(D\le1.5\cdot10^{-5}\) that
ties or exceeds the simplex must therefore have transfers of
depth greater than \(21/10000\) with positive measure in
\(B_{19}\setminus B_2\). The restriction to that annulus uses the
independent bound \(75D\) in \(B_2\).
[Layered basin](THREE_CELL_LAYERED_TRANSFER_BASIN.md)
· [Core winner depth](THREE_CELL_BALANCED_WINNER_DEPTH.md)

## A projection of the entire shallow core onto the rays

For one direction of an ordered transfer, take coordinates
\((z,t)\) with \(t\ge0\), \(z\ge-t/\sqrt3\). Project every point
to ray coordinate \(s=z+t/\sqrt3\), including points with negative
\(z\). The shift puts the entire transfer on the positive ray
and preserves its label mass. Use the same rule
with reflected normal coordinate for the reverse transfer.
Define
\[
  \zeta=(R+h/\sqrt3)h/\sqrt3,\qquad
  a_0=1.23,\qquad b=0.91,\qquad \sigma_b=\sqrt{1-b^2}.
\]
Relative to Gaussian surface measure
\(d\nu(s)=\phi(0)\,d\gamma_1(s)\), the normal fiber density is
\(\exp(st/\sqrt3-2t^2/3)\,dt\). Its upper bound is \(e^\zeta\,dt\),
since \(s\le R+h/\sqrt3\).

Let \(a_r(s)\) be the normal derivative of the simplex pair
contrast at \((s,0)\). The pair reflection formula gives
\[
 a_r(s)=\frac{2r}{\sigma^2}\int_0^\infty
      u\phi_\sigma(u)\Phi((rs+u/\sqrt3)/\sigma)\,du .
\]
This is increasing in \(s\) and has derivative at most
\(r^2/(\pi\sigma^2)\). At zero the integral, after scaling
\(u=\sigma w\), uses
\(\int_0^\infty w\phi(w)\Phi(w/\sqrt3)\,dw=3\phi(0)/4\),
by integration by parts. Thus \(a_r(s)\ge a_0\) on the ray at
all rates considered. On the true fiber point the reflected
normal density difference satisfies
\[
 \phi_\sigma(u-rt)-\phi_\sigma(u+rt)
 \ge \frac{2ru t}{\sigma^2}\phi_\sigma(u)
                      \exp(-r^2t^2/(2\sigma^2)).
\]
Use the derivative bound on \(a_r\) to replace \(z=s-t/\sqrt3\) by
\(s\). The exact regret is at least \(c\,a_r(s)t\), where
\[
 c=\exp(-b^2h^2/(2\sigma_b^2))
       \left(1-\frac{b^2 h}{\pi\sigma_b^2\sqrt3\,a_0}\right).
\]
In particular \(c a_0>1.2\).

Let \(v\) be the signed projected density on the three rays, and
let \(A(v)=\sum_e\int a_r(s)v_e(s)^2\,d\nu(s)\).
The squared mass of a positive normal fiber of density bounded
by \(e^\zeta\) is at most \(2e^\zeta\) times its first moment.
Apply this on each side and bound the squared difference of
the positive and negative densities by the sum of their squares.
It follows that
\[
                              A(v)\le (2e^\zeta/c)L_c.           \tag{STP2}
\]

## Transfer error in the Mehler feature norm

Write \(F_r(x)=M_{\sqrt r}(x,\cdot)\) as an \(L^2(\gamma_2)\)
feature. The one-dimensional feature, evaluated at depth
\(|t|\le h\), has norm at most
\[
 U=\left[\frac{\exp(bh^2/(1+b))}{\sigma_b}\right]^{1/2}.
\]
Its normal derivative has norm at most
\(C_n=U\sqrt{b/\sigma_b^2+(bh/(1+b))^2}\), by the mixed derivative
of the Mehler kernel on the diagonal. In the tangent variable, the
map \(g\mapsto\int \partial_z F_r^1(z)g(z)\,d\gamma_1(z)\) has
operator norm at most \(C_t=(\exp(1)(-\log b))^{-1/2}\).
Indeed its squared singular values are \(m r^m\) for \(m\ge1\),
by differentiation of the normalized Hermites. The same norm
bound holds for Hilbert space-valued \(g\) by expansion in an
orthonormal basis.

Compare the fiber point with its projection along
\((s-\theta t/\sqrt3,\theta t)\) for \(0\le\theta\le1\).
In coordinates \(w=s-\theta t/\sqrt3,t\) the original
Gaussian density divided by \(d\gamma_1(w)d\gamma_1(t)\) is
\(\exp((1-\theta)wt/\sqrt3-(1-\theta)^2t^2/6)\), at most
\(e^\zeta\). Let \(p_\theta(w,t)\) be that density factor times
the transferred indicator. The normal derivative term after
integration in \(t\) has norm at most
\(C_n\|\int t p_\theta(w,t)d\gamma_1(t)\|_{L^2(\gamma_1(w))}\),
using tangential Mehler contraction on
normal-feature-valued functions. The tangential derivative term
uses instead \(U C_t/\sqrt3\) by the derivative operator bound.
Since \(0\le p_\theta\le e^\zeta\),
\[
 \left(\int t p_\theta\,d\gamma_1(t)\right)^2
 \le (e^\zeta\phi(0)h^2/2)\int t p_\theta\,d\gamma_1(t).
\]
Integrating in \(w\) bounds the last first moment by the actual
ordered transfer's regret divided by \(c a_0\).
Integrate the feature derivative estimate in \(\theta\).
For summation over the label directions use the squared incidence
norm three and the squared difference bound of two times the sum
of two squares for the two vector errors on one edge.
Hence the centered feature distance from the full core transfer to
\(v\) is at most \(E\sqrt{L_c}\), with
\[
                  E=(C_n+UC_t/\sqrt3)h
                               \sqrt{3e^\zeta\phi(0)/(c a_0)} .   \tag{STP3}
\]

## Interface gap and relative exterior bound

Put \(m_0=e^{-R^2/2}\). The volume errors of \(v\) are at most \(m_0\)
per label, since projection preserves the core volumes. Correct
them on two cyclic edges with the unit-integral density
\(1_{[1,2]}/\nu([1,2])\), as in (LW4), forming a balanced \(v_b\).
The correction norm costs at most \(100m_0\) in each of \(A^{1/2}\)
and the centered Mehler feature norm. For \(A^{1/2}\) use
\(a_r(s)<1.8\) and the bump's \(L^2(\nu)\) norm below eight.
For the feature cost of each single edge, the product kernel
gives squared norm at most \(2\phi(0)/\sigma_b\) times the squared
\(L^2(\nu)\) norm, by tangential contraction.
[Mass and rotation convention in LW4](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md#a-balanced-competitor-with-a-smaller-strip-displacement)

The \(L^2(\nu)\) rotation coordinate of \(v_b\) is represented by
the common cyclic speed \(s\) on all three edges. Its squared norm
is \(3\phi(0)/2>1/2\). The exact moment gauge pairs each transfer
with its signed tangent coordinate. The change in this coordinate
is \(t/\sqrt3\) in absolute value. The moving error is bounded by
\(L_c/(\sqrt3 c a_0)< L_c/2\). The omitted
rotation moment is at most \((R+1/R)m_0\), by the planar radial
tail integral. The volume bump correction costs at most \(4m_0\)
in the rotation moment. Thus its absolute value on \(v_b\) is
bounded by \(L_c/2+25m_0\).

In the unscaled convention \(A\) above and \(B\) for the squared
Mehler interaction of the projected ray measure, (S37) bounds
\(A-B\) below by \(r\kappa_3(r)\) times the squared \(L^2(\nu)\)
distance from rotations. Dividing \(r\kappa_3(r)\) by the upper
normal derivative \(2r\phi(0)/\sigma\) gives
\((1-r)(3r-1)/(4r)\), which exceeds \(0.0427\).
Also \(r\kappa_3(r)<1\). This yields
\[
 B(v_b)\le(1-0.0427)A(v_b)+2(L_c/2+25m_0)^2 .
\]
This use of the distance bound avoids changing the projected
shape to impose an exact rotation coordinate.
[Full three-cell interface gap, S37](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)

For each of the six ordered core transfer masses \(m\), the first
normal moment is at least \(m^2/(2\phi(0))\), since the normal
density is bounded by \(\phi(0)\). The score floor \(c a_0 t\) and
Cauchy–Schwarz imply
\(L_c\ge(D-m_0)^2/4\) when \(D\ge10^{-53}\).
Also \(L_c\le D\le6\phi(0)h+m_0<0.0051\) by covering
all core transfers with the three full strips of half-width \(h\).
Insert these bounds, (STP2), (STP3), and the
two volume correction estimates into the core interaction.
Use the relative exterior comparison (ECP4) with
\(\epsilon=1/800\) at \(R=19\). Directed replay bounds
\((1+\epsilon)\widetilde Q_r(f_c)/L_c\) by \(1.997\) for
\(D\le1.5\cdot10^{-5}\) and by \(1.999\) for \(D\le0.0051\).
It bounds the exterior coefficient from below by \(0.55\), proving (STP1).
[Relative exterior comparison](THREE_CELL_EXACT_KERNEL_CORE_PILOT.md#relative-tail-compression-for-the-joint-core-comparison)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_exterior_core_compression.py
~~~

[Directed scalar replay](check_three_cell_exterior_core_compression.py)


## Remaining cases on the same core

Suppose \(S_r(A)\ge S_r(T)\) for an actual balanced planar
maximizer \(A\ne T\) on this band. The local basin requires
\(D>10^{-53}\). By (STP1) the candidate has positive transfer
mass of depth greater than \(21/10000\) in \(B_{19}\).
With the radius-\(22.5\) core of (ECP5), the same assignment
necessarily satisfies
\[
  \mathcal Q_{V_r}(f_c)\ \ge\
   1.9998 L_{c,s}+1.8999 L_{c,d}
           +\frac{0.82}{1+1/20000}L_o .
\]
This test retains the relative cost of the exterior and all three
labels in the core. For \(D\le1.5\cdot10^{-5}\), the thick
transfers must occur outside \(B_2\), and at least one of the
three adjusted reference traces is nonzero. Any deep transfer
covered by (ES2) also has its stated signed source restriction on
that assignment. The unresolved comparison consists of this
thick-transfer branch at small mismatch and the remaining core
assignments at \(D>1.5\cdot10^{-5}\).
[Signed trace and source restrictions](THREE_CELL_SIGNED_EXTERIOR_SUPPORT_TRACE.md)
