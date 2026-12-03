# Rigidity for shallow transfers at intermediate correlations

Let \(A\) be an ordinary balanced planar partition, and align the
simplex \(T\) by its centroid matrix as in (B12). Write
\(D=\gamma_2(A\ne T)>0\). For a core ball \(B_R\) write \(L_c\) for the
exact simplex score regret inside the ball, \(L_o\) for the exterior
regret and \(L_{c,d}\) for the core regret at inward transfer depth
greater than \(h\) in the reference pair planes. With the parameters
below, simplex stability is strictly higher in either of the
following cases. All core transfers have depth at most \(h\), or
\(D\le1.5\cdot10^{-5}\) and \(L_{c,d}\le\tau L_c\).
Exterior transfers are unrestricted.

| Correlations | \(R\) | \(h\) | \(\tau\) | Shallow core margin | Sparse thick core margin | Exterior margin |
|---|---:|---:|---:|---:|---:|---:|
| \([0.90,0.91]\) | \(19\) | \(1/200\) | \(3\cdot10^{-8}\) | \(0.008\) | \(0.003\) | \(0.55\) |
| \([0.90,0.95]\) | \(31\) | \(21/10000\) | \(5\cdot10^{-10}\) | \(0.001\) | \(0.001\) | \(1.06\) |

If \(D\) is at least the local entrance from (DT3), the comparison
gives
\[
                     S_r(T)-S_r(A)\ge c_c L_c+c_o L_o,         \tag{STP1}
\]
with the applicable margins \(c_c,c_o\) in the table. The smaller
distances are covered by (DT3) itself.
In particular, an actual score winner with \(D\le1.5\cdot10^{-5}\)
and stability at least that of the simplex must have
\(L_{c,d}>\tau L_c\). Its contributing transfers lie in
\(B_R\setminus B_2\) by the independent winner depth bounds in \(B_2\).
[Layered basin](THREE_CELL_LAYERED_TRANSFER_BASIN.md)
· [Core winner depth](THREE_CELL_BALANCED_WINNER_DEPTH.md)

## A projection of the entire shallow core onto the rays

For one direction of an ordered transfer, take coordinates
\((z,t)\) with \(t\ge0\), \(z\ge-t/\sqrt3\). On the shallow part,
project to \(s=z+t\chi(z)/\sqrt3\), where
\[
             \chi(z)=
             \begin{cases}
                1,&z\le0,\\
                1-z/2,&0\le z\le2,\\
                0,&z\ge2.
             \end{cases}
\]
This covers the whole shallow core, including \(z<0\), and is a
vertical projection for \(z\ge2\). The reverse direction uses the
same rule with reflected normal coordinate. For any fixed depth
\(t\le h\), the map \(z\mapsto w=z+(1-\theta)t\chi(z)/\sqrt3\)
has derivative at least \(1-h/(2\sqrt3)\) almost everywhere for
\(0\le\theta\le1\). Also \(z\chi(z)\le1/2\), so
\(\phi(z)/\phi(w)\le\exp(h/(2\sqrt3)+h^2/6)\). In particular,
with
\[
                  K_h=\frac{\exp(h/(2\sqrt3)+h^2/6)}
                                   {1-h/(2\sqrt3)},
\]
the projected fiber density relative to the ray measure
\(d\nu(s)=\phi(0)\,d\gamma_1(s)\) is at most \(K_h\,dt\).

Let \(b\) be the upper rate of the band, \(\sigma_b=\sqrt{1-b^2}\),
and \(a_0=1.23\). Write \(a_r(s)\) for the normal derivative of
the simplex pair contrast at \((s,0)\). The pair reflection formula
gives
\[
 a_r(s)=\frac{2r}{\sigma^2}\int_0^\infty
      u\phi_\sigma(u)\Phi((rs+u/\sqrt3)/\sigma)\,du ,
                  \qquad \sigma=\sqrt{1-r^2}.
\]
It is increasing, with derivative at most \(r^2/(\pi\sigma^2)\).
Integration by parts gives
\(\int_0^\infty w\phi(w)\Phi(w/\sqrt3)\,dw=3\phi(0)/4\).
Thus \(a_r(s)\ge a_0\) for \(s\ge0\) at all rates under consideration.
The reflected normal density difference satisfies
\[
 \phi_\sigma(u-rt)-\phi_\sigma(u+rt)
 \ge \frac{2ru t}{\sigma^2}\phi_\sigma(u)
                      \exp(-r^2t^2/(2\sigma^2)) .
\]
Using \(s-z\le h/\sqrt3\) and the derivative bound on \(a_r\) gives
exact regret at least \(c\,a_r(s)t\) for each shallow transfer, with
\[
 c=\exp(-b^2h^2/(2\sigma_b^2))
       \left(1-\frac{b^2 h}{\pi\sigma_b^2\sqrt3\,a_0}\right).
\]
In particular \(\sqrt3 c a_0>2\).

Let \(v\) be the signed projected density on the three rays, and
let \(A(v)=\sum_e\int a_r(s)v_e(s)^2\,d\nu(s)\).
The squared mass of a positive normal fiber of density bounded
by \(K_h\) is at most \(2K_h\) times its first moment. Apply this
on each side and bound the squared difference of the two density
contributions by the sum of their squares. The shallow core
therefore satisfies
\[
                       A(v)\le (2K_h/c)(L_c-L_{c,d}).            \tag{STP2}
\]

## Even and odd normal components of the Mehler feature

Write \(F_r(x)=M_{\sqrt r}(x,\cdot)\) as an \(L^2(\gamma_2)\)
feature. The one-dimensional feature and its first two derivatives
on \(|t|\le h\) have norms bounded respectively by
\[
 \begin{split}
 U&=\left[\frac{\exp(bh^2/(1+b))}{\sigma_b}\right]^{1/2},
       &P&=b/\sigma_b^2,\qquad m=bh/(1+b),\\
 C_n&=U\sqrt{P+m^2},&
 C_{nn}&=U\sqrt{m^4+6P m^2+3P^2}.
 \end{split}
\]
Indeed the feature norm squared is the diagonal kernel \(M_r^1(t,t)\).
The squared derivative norms come from the mixed kernel derivatives.
For the second derivative, if \(a=\partial_t\log M_r^1(t,u)\),
\(p=\partial_t\partial_u\log M_r^1(t,u)\) and
\(q=\partial_t^2\log M_r^1(t,u)\), the multiplier of \(M_r^1\)
on the diagonal in \(\partial_t^2\partial_u^2 M_r^1\) is
\((a^2+q)^2+4p a^2+2p^2\). Use \(|a|\le m\), \(0\le p\le P\)
and \(|q|\le P\).
In the tangent variable, the operator
\(g\mapsto\int \partial_z F_r^1(z)g(z)\,d\gamma_1(z)\) has
squared singular values \(j r^j\) for \(j\ge1\), by differentiation
of the normalized Hermites. Thus its norm is at most \(\sqrt3\,C_t\),
where \(C_t=(3\exp(1)(-\log b))^{-1/2}\).
These operator bounds apply to Hilbert space-valued densities by
expansion in an orthonormal basis.

Compare the fiber point with its projection along
\((w,\theta t)=(z+(1-\theta)t\chi(z)/\sqrt3,\theta t)\),
\(0\le\theta\le1\). In coordinates \(w,t\) the transferred
density relative to \(d\gamma_1(w)d\gamma_1(t)\), denoted by
\(p_\theta(w,t)\), satisfies \(0\le p_\theta\le K_h\).
Set \(q_\theta(w)=\int_0^h t p_\theta(w,t)d\gamma_1(t)\).
The even and odd projections in the normal output variable
are orthogonal. At zero, its feature is even and its first
derivative is odd. The opposite parity components at \(\theta t\)
have norms at most \(h C_n\) and \(h C_{nn}\), respectively,
by the first and second derivative bounds.

For the normal derivative term use tangent Mehler contraction
on normal-feature-valued densities. For the tangential derivative
term use the tangent derivative operator and \(\chi(z)\le1\).
Thus the odd and even parts per ordered transfer, before
integrating in \(\theta\), have norms bounded by
\[
           C_n(1+h C_t)\|q_\theta\|_2,\qquad
           (h C_{nn}+U C_t)\|q_\theta\|_2 .
\]
This estimate uses parity separately in each ordered transfer's
tangent-normal coordinates. Since \(p_\theta\le K_h\),
\[
 q_\theta(w)^2
 \le (K_h\phi(0)h^2/2)\int_0^h t p_\theta(w,t)\,d\gamma_1(t).
\]
Its integral in \(w\) is bounded by the ordered transfer's regret
times \(K_h\phi(0)h^2/(2c a_0)\).
Combine the parity components in squared norm and integrate in
\(\theta\). Summing directions uses the squared incidence
norm three and the squared difference bound of two times the sum
of two squares for the two ordered vector errors on one edge.
Consequently the centered feature distance from the shallow core
transfer to \(v\) is at most \(E\sqrt{L_c}\), with
\[
 E=h\sqrt{\frac{3K_h\phi(0)}{c a_0}}\,
            \sqrt{C_n^2(1+h C_t)^2+(h C_{nn}+U C_t)^2}.           \tag{STP3}
\]

## Interface gap and relative exterior bound

Put \(m_0=e^{-R^2/2}\), and let \(m_d\) be the Gaussian measure of
thick core transfers. Their pointwise regret is at least \(0.8h\):
the lower bound from (DT1) is at least \(0.8\min(t,h)\) on all
transfers at these rates. Thus \(m_d\le L_{c,d}/(0.8h)\).
OU contraction bounds the centered feature norm of the thick
core contribution by \(\sqrt{2m_d}\).

The volume errors of \(v\) are at most \(m_0+m_d\) per label,
since projection preserves the shallow core volumes. Correct
them on two cyclic edges with the unit-integral density
\(1_{[1,2]}/\nu([1,2])\), as in (LW4), forming a balanced \(v_b\).
The correction norm costs at most \(100(m_0+m_d)\) in each of
\(A^{1/2}\) and the centered Mehler feature norm. For \(A^{1/2}\),
use \(a_r(s)<2.5\) and the bump's \(L^2(\nu)\) norm below eight.
For the feature cost of each single edge, the product kernel
gives squared norm at most \(2\phi(0)/\sigma_b\) times the squared
\(L^2(\nu)\) norm, by tangential contraction.
[Mass and rotation convention in LW4](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md#a-balanced-competitor-with-a-smaller-strip-displacement)

The \(L^2(\nu)\) rotation coordinate of \(v_b\) is represented by
the common cyclic speed \(s\) on all three edges. Its squared norm
is \(3\phi(0)/2>1/2\). The exact moment gauge pairs each transfer
with its signed tangent coordinate. Its movement under the
projection is at most \(t/\sqrt3\), so the total moving error
is at most \(L_c/(\sqrt3 c a_0)< L_c/2\). The omitted rotation
moments cost at most \((R+1/R)m_0\) outside the core and \(R m_d\)
on the thick core. The first bound follows from the planar
Gaussian radial tail. The volume bump correction costs at most
\(4(m_0+m_d)\). Thus the absolute rotation coordinate on \(v_b\)
is bounded by
\[
                     M=L_c/2+(R+1/R+4)m_0+(R+4)m_d .
\]

In the unscaled convention \(A\) above and \(B\) for the squared
Mehler interaction of the projected ray measure, (S37) bounds
\(A-B\) below by \(r\kappa_3(r)\) times the squared \(L^2(\nu)\)
distance from rotations. Dividing \(r\kappa_3(r)\) by the upper
normal derivative \(2r\phi(0)/\sigma\) gives
\((1-r)(3r-1)/(4r)\). This decreases on the two bands and
exceeds \(\eta=0.0427\) on the first and \(\eta=0.02426\) on the second. Also \(r\kappa_3(r)<1\).
Consequently
\[
                          B(v_b)\le(1-\eta)A(v_b)+2M^2 .
\]
[Full three-cell interface gap, S37](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)

Let \(m\) be the mass of one ordered core transfer.
If all core depths are shallow, its first normal moment is at
least \(m^2/(2\phi(0))\), since the normal density is bounded by
\(\phi(0)\). For \(D\le1.5\cdot10^{-5}\) the same lower bound holds
for the integral of \(\min(t,h)\), even for thick transfers:
the cheapest density of mass \(m\) fills from zero at height
\(\phi(0)\) up to \(m/\phi(0)<h\). Using the score floor
\(0.8\min(t,h)\) and summing the six ordered masses gives
\(L_c\ge (D-m_0)^2/6\) in both cases whenever \(D\) exceeds the
local entrance. Also \(L_c\le D\). In the shallow case the
three strips of half-width \(h\) give \(D\le6\phi(0)h+m_0\).
In the sparse case \(m_d/\sqrt{L_c}\le \tau\sqrt{D}/(0.8h)\).
Together with (STP2) and (STP3), these bounds give a directed
upper bound on the core interaction by the triangle inequality
in feature space, using the balance correction and
\(\sqrt{2m_d}\) for the thick part.

Use (ECP4) with \(\epsilon=1/800\) at \(R=19\) and
\(\epsilon=1/20000\) at \(R=31\). Directed replay bounds
\((1+\epsilon)\widetilde Q_r(f_c)/L_c\) by \(2-c_c\) in
each case and the exterior coefficient from below by \(c_o\).
This proves (STP1).
[Relative exterior comparison](THREE_CELL_EXACT_KERNEL_CORE_PILOT.md#relative-tail-compression-for-the-joint-core-comparison)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_exterior_core_compression.py
~~~

[Directed scalar replay](check_three_cell_exterior_core_compression.py)

## Remaining cases on the same core

Suppose \(S_r(A)\ge S_r(T)\) for an actual balanced planar
maximizer \(A\ne T\) on one of the two bands. The local basin requires
\(D\) to exceed the corresponding entrance. The candidate must
have thick core transfers. For \(D\le1.5\cdot10^{-5}\), their
regret fraction exceeds the positive threshold in the table.
On the first band at least one of the three adjusted reference
line traces must also be nonzero. Any deep transfer covered
by (ES2) must satisfy its signed source restrictions on the
same assignment. On both bands the compact comparison in
(ECP5) retains the exterior regret of this candidate. What
remains is the strict comparison on those core assignments
that have substantial thick transfers or larger total mismatch.
[Signed trace and source restrictions](THREE_CELL_SIGNED_EXTERIOR_SUPPORT_TRACE.md)
