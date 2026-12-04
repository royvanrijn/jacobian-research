# Arbitrary angular shapes on equal-mass exterior circles

Let \(0<r<1\), \(h=\sqrt{1-r^2}\), and \(0<q_0\le9/200\).
Suppose an ordinary balanced planar Gaussian partition has angular
mass \(1/3\) for each label on almost every circle of radius at least
\(q_0h\). Its angular sets on those circles can be arbitrary, as can
its assignment in \(B_{q_0h}\). The regular simplex has strictly
greater Gaussian noise stability unless the partition is a simplex
up to a rotation, relabeling, and null sets.

## One angular mode and an anchor simplex

Write \(x=R/h\), use normalized angular measure \(d\sigma\), and define
\[
 a_i(x)=\int e^{i\theta}1_{A_i(hx)}(\theta)\,d\sigma,\qquad
 b=\frac{\sqrt3}{2\pi},\quad
 D_x=\sum_i(b^2-|a_i(x)|^2).
\]
The bound \(|a_i(x)|\le b\) follows by maximizing a projection on
an arc of mass \(1/3\). The three coefficients sum to zero. Set
\[
 G(x,y)=\sum_i(b^2-\operatorname{Re}(a_i(x)\overline{a_i(y)}))
        =\tfrac12\left[D_x+D_y+\sum_i|a_i(x)-a_i(y)|^2\right].
\]
For \(\kappa=rxy\), the remainder
\(e^{\kappa z}-\kappa e^{-\kappa}z\) is nondecreasing on \([-1,1]\).
The circular rearrangement inequality applies to that remainder
after adding a constant.
[Baernstein–Taylor, Theorem 2](https://doi.org/10.1215/S0012-7094-76-04322-2)
· [Circle statement, Theorem 4.1](https://diposit.ub.edu/server/api/core/bitstreams/fa0ea67a-b70f-4f37-a66a-56b057fcb41b/content#page=22) For the extracted cosine term, the
difference between aligned arcs and the actual pair is exactly \(G\).
Consequently the exterior–exterior loss is at least \(h^2 E\), where
\[
 V(x,y)=r x^2y^2 e^{-(x^2+y^2)/2-rxy},
 \qquad E=\iint_{[q_0,\infty)^2} V(x,y)G(x,y)\,dx\,dy.
\]
The aligned arcs here are those of any centered regular simplex.

For a fixed anchor radius \(y\), view its three complex coefficients
as columns of the real \(2\times3\) matrix \(B_y\).
Let \(Q=I-{\bf1}{\bf1}^{\mathsf T}/3\) and
\(s_i=|a_i(y)|^2-b^2\). The three pairwise squared distances differ
from \(3b^2\) by \(2s_i+2s_j-s_k\). The norm of these errors is
\(3\|s\|_2\), since the coefficient matrix after an edge permutation
is \(2{\bf1}{\bf1}^{\mathsf T}-3I\).
Double centering gives
\[
 \left\|B_y^{\mathsf T}B_y-\frac{3b^2}{2}Q\right\|_F
                         \le \frac{3}{\sqrt2}\|s\|_2 .
\]
Choose an isometric polar factor on the centered label plane,
extending it orthonormally in case of rank deficiency. Applying
it to \(\sqrt{3/2}\,bQ\) gives a regular vector triple
\(b\zeta_i\). Comparing square roots on the centered plane gives
\[
 \sum_i|a_i(y)-b\zeta_i|^2
       \le \frac{3}{b^2}\sum_i s_i^2 \le 3D_y.
\]
The square-root bound uses
\(|\sqrt\lambda-\sqrt{3/2}\,b|\le
|\lambda-3b^2/2|/(\sqrt{3/2}\,b)\) for each eigenvalue.
The last inequality uses \(-b^2\le s_i\le0\).
Let \(Y_y\) be the simplex whose label bisectors are \(\zeta_i\).
This construction allows both orders of the bisectors.

For a cap \(I_\zeta\) of angular mass \(1/3\), centered at
\(\zeta\), and a set \(C\) of that mass, let
\(D=\sigma(C\triangle I_\zeta)=2\delta\). The loss in projection
onto \(\zeta\) is smallest when one removes the two outside
strips of the cap and adds the two neighboring strips from
its complement. Each strip has angular length \(\pi\delta\);
this follows from monotonicity of the cosine away from the
center. Integrating cosine on these strips gives
\[
 b-\operatorname{Re}\!\left(\overline\zeta
                   \int_C e^{i\theta}d\sigma\right)
   \ge2b(1-\cos(\pi\delta))\ge9b\delta^2
   =\frac{9b}{4}D^2.                                       \tag{ER1}
\]
For the last bound use concavity of \(\sin\) on
\([0,\pi/6]\) and \(0\le\delta\le1/3\).

Write \(M(x,Y_y)\) for the angular label mismatch with \(Y_y\).
It is half the sum of the three symmetric differences.
Applying (ER1), and using
\(b-\operatorname{Re}(\overline\zeta a)
=(|a-b\zeta|^2+b^2-|a|^2)/(2b)\), gives
\[
 \begin{split}
 M(x,Y_y)^2
 &\le \frac{1}{6b^2}\left(D_x+\sum_i|a_i(x)-b\zeta_i|^2\right)\\
 &\le \frac{1}{6b^2}\left(D_x+4\sum_i|a_i(x)-a_i(y)|^2+4D_y\right)
 \le 18 G(x,y).                                           \tag{ER2}
 \end{split}
\]
For the middle inequality use
\(|v+w|^2\le4|v|^2+(4/3)|w|^2\) and the anchor fit
\(\sum_i|a_i(y)-b\zeta_i|^2\le3D_y\).
For the last use \(4/(3b^2)=16\pi^2/9<18\).

## Control the mixed interaction by one noise-scale column

For \(y\in J=[3/8,131/100]\), set
\[
 H(x)=e^{r q_0x}-1+\tfrac12r^2q_0^2,\qquad
 X_y=\int_{q_0}^\infty H(x)x e^{-x^2/2}M(x,Y_y)\,dx .
\]
Cauchy–Schwarz with the same \(V(x,y)\) gives a uniform
bound on the probe weight:
\[
 \begin{split}
 \int_{q_0}^\infty
        \frac{[H(x)x e^{-x^2/2}]^2}{V(x,y)}\,dx
 &\le r q_0^2\,\frac{e^{y^2/2}}{y^2}
       \int_0^\infty (x+q_0/2)^2
                      e^{-x^2/2+(r y+2q_0)x}\,dx\\
 &<29\,r q_0^2.
 \end{split}                                               \tag{ER3}
\]
Here \(H(x)\le r q_0(x+q_0/2)e^{q_0x}\). To bound the integral,
complete the square and extend it to the whole real line.
The resulting constant, without \(r q_0^2\), is at most
\[
 \frac{\sqrt{2\pi}}{y^2}e^{y^2/2+(y+2q_0)^2/2}
                  (1+(y+5q_0/2)^2).
\]
Its logarithm is convex in \(y\) on \(J\).
The second derivative of the logarithm of the last factor
is at least \(-2\), and the quadratic and inverse-square
factors supply \(2+2/y^2\). The maximum lies at an endpoint,
where it is less than \(29\) at \(q_0=9/200\).
Choose an anchor \(y\in J\) with
\(\int V(x,y)G(x,y)dx\le E/|J|\) by averaging.
Since \(18\cdot29/|J|<24^2\), (ER2)–(ER3) give
\(X_y\le24\sqrt r\,q_0\sqrt E\). Write \(Y=Y_y\), \(X=X_y\).

## Compare the arbitrary center

Write \(q=(1_A-1_Y)1_{B_{q_0h}}\) and
\(m=\gamma_2((A\ne Y)\cap B_{q_0h})\).
Equal exterior angular masses and global balance give
\(\int q\,d\gamma_2=0\). The outer interaction with the
reference inner part is no greater than the reference–reference
interaction, by circular rearrangement on each pair of
radii. This requires neither angular order nor derivative
control on the actual exterior.

The linear center score regret satisfies
\(2L_{\rm in}>r m^2/(4q_0h^2)\) for \(m>0\).
The supporting-line normal derivative is at least
\(r/(2h)\): the value at zero is
\(3r/(2\sqrt{2\pi}h)\), and the reference pair Hessian norm
is at most \(r^2/h^2\). Apply the strip calculation of (PH3)
at radius \(q_0h\).
In \(\langle q,T_r q\rangle\) subtract the constant kernel \(1/h^2\).
The resulting upper bound is \(6r q_0^2m^2/h^2\), from the
kernel deviation \((e^{(r+r^2)q_0^2}-1)/h^2<3r q_0^2/h^2\)
and the product bound 2 on indicator-difference norms.

Lastly freeze the central argument of the mixed kernel
at zero, as in (PH4). The frozen term vanishes by
\(\int q\,d\gamma_2=0\), and the error is bounded by
\(4mX\le96\sqrt r\,q_0m\sqrt E\). Young's inequality bounds it
by \(9h^2E/10+2560\,r q_0^2m^2/h^2\).
Since \(2566q_0^3<1/4\) for \(q_0\le9/200\), the resulting
deficit is strictly positive unless \(m=E=0\).
When \(E=0\), (ER2) at the chosen anchor gives
\(M(x,Y)=0\) almost everywhere. The center agrees since
\(m=0\).

## A bound for variable exterior masses

For \(0<q_0\le9/1000\), the same construction gives a bound
with variable exterior widths. The first angular mode then
contributes a nonnegative compatibility deficit and a separate
cost for the changes in circular masses.
Write \(p_i(x)=\sigma(A_i(hx))\), \(z_i(x)=p_i(x)-1/3\), and
\(b_i(x)=\sin(\pi p_i(x))/\pi\). Replace the earlier definitions by
\[
 \begin{split}
 D_x&=\sum_i(b_i(x)^2-|a_i(x)|^2),\\
 G(x,y)&=\sum_i(b_i(x)b_i(y)
                     -\operatorname{Re}(a_i(x)\overline{a_i(y)})),\\
 E_G&=\iint V G,\qquad
 E_z=\iint V(\|z(x)\|^2+\|z(y)\|^2).
 \end{split}
\]
Here \(D_x,G\ge0\), and the subtracted first-mode estimate
for the aligned-arc exterior envelope is still \(h^2E_G\).
Writing \(\Delta_{xy}=\sum_i|a_i(x)-a_i(y)|^2\), one has
\[
 D_x+D_y+\Delta_{xy}
   =2G(x,y)+\sum_i(b_i(x)-b_i(y))^2
   \le2G(x,y)+2(\|z(x)\|^2+\|z(y)\|^2).
\]
The centered Gram calculation now gives
\(\sum_i|a_i(y)-b\zeta_i|^2\le32(D_y+\|z(y)\|^2)\).
Indeed \(|a_i(y)|+b<(9/4)b\),
\((b_i(y)-|a_i(y)|)^2\le b_i(y)^2-|a_i(y)|^2\), and
\(|b_i(y)-b|\le|z_i(y)|\).
For the cap bound at unequal masses, use the layer-cake constant 4 in
place of \(4/(9b)\). Add \(z_i(x)/2\) to its
right-hand regret bracket. The result is the integral of
\(|\cos t-1/2|\) over the symmetric difference. This function
is at least the circular distance to the two endpoints
divided by \(\pi\), by the cosine difference product and
the sine chord bound. Its sublevel set at \(v\) has normalized
measure at most \(2v\), and layer cake gives \(D^2/4\) as
a lower bound on the integral. The extra linear terms cancel
when the three labels are summed. Also
\(\sum_i (b^2-b_i(x)^2)\le\|z(x)\|^2\), by the tangency
of \(\sin^2(\pi p)/\pi^2\) at \(p=1/3\) and its second
derivative bound 2. Thus the anchor projection bound is
\[
         M(x,Y_y)^2
            \le1100\bigl(G(x,y)+\|z(x)\|^2+\|z(y)\|^2\bigr).
\]
This follows from \(M^2\le (3/(2b))(D_x+\sum_i|a_i(x)-b\zeta_i|^2)\) with
\(D_x+\|z(x)\|^2\) in place of \(D_x\), and the two
preceding centered Gram estimates. In particular (ER3)
gives an anchor with \(X_y\le185\sqrt r\,q_0\sqrt{E_G+E_z}\).

For this anchor let \(\mathscr R_r[p]\) denote the
aligned-arc envelope excess over \(S_r(Y)\), with the
reference simplex inside \(B_{q_0h}\) and independently
centered arcs of masses \(p_i(x)\) about the three bisectors
outside. Those exterior arcs are evaluated as their three
indicators, allowing overlap. Define
\[
 a=\int_{q_0}^\infty z(x)h^2x e^{-h^2x^2/2}\,dx,\qquad
 b_\nu=\int_{q_0}^\infty z(x)x e^{-x^2/2}\,dx .
\]
Balance gives \(\int q\,d\gamma_2=-a\).
The constant central quadratic term and the frozen mixed
term are now \(h^{-2}\|a\|^2\) and \(-2a\cdot b_\nu\),
respectively. The reference center against the actual exterior
is bounded by the same part of the envelope, by rearrangement
at the prescribed masses. Thus the comparison yields
\[
 \begin{split}
 S_r(A)-S_r(Y)\le{}
 &\mathscr R_r[p]+\tfrac12h^2 E_z-\tfrac12 h^2 E_G
       +h^{-2}\|a\|^2-2a\cdot b_\nu\\
 &-\left(\frac{r}{4q_0}-(273800+6)r q_0^2\right)\frac{m^2}{h^2}.
 \end{split}
\tag{ER4}\]
## Width variation concentrated beyond two noise lengths

Let \(9/10\le r<1\) and \(0<q_0\le9/1000\). Suppose
\[
  p_i(x)\ge1/4\qquad (i=1,2,3,\ x\ge q_0\text{ almost everywhere}).
\]
Extend \(z(x)\) by zero for \(x<q_0\), as in the envelope, and set
\[
  d\nu(x)=x e^{-x^2/2}\,dx,\qquad
  Z_-=\int_0^2\|z(x)\|^2\,d\nu(x),\qquad
  Z_+=\int_2^\infty\|z(x)\|^2\,d\nu(x).
\]
If \(Z_-\le Z_+/20\), then the regular simplex has strictly greater
stability unless the partition is a simplex up to rotations,
relabeling, and null sets. The angular sets and the assignment in
the core \(B_{q_0h}\) are unrestricted.

To prove this, take the even function \(F_\kappa\) with
\(F_\kappa''(u)=e^{\kappa\cos u}\) and \(F_\kappa(0)=F_\kappa'(0)=0\).
Integrating the angular kernel over two aligned arcs of masses
\(p_i(x),p_i(y)\) gives exactly
\[
 \frac{F_\kappa(\pi(p_i(x)+p_i(y)))-
       F_\kappa(\pi(p_i(x)-p_i(y)))}{2\pi^2},
 \qquad \kappa=rxy.
\]
Use \(p_i=1/3\) in the core for this formula. Since the three masses
sum to one and \(1/4\le p_i\le1/2\), the curvature of \(F_\kappa\)
on the interval from \(2\pi/3\) to \(\pi(p_i(x)+p_i(y))\) is at
most one. Taylor expansion around \(2\pi/3\) bounds the
excess from the sum arguments by
\(\frac14\|z(x)+z(y)\|^2\), after the linear terms cancel.
The difference arguments always give a nonnegative debit.
In the region \(x\ge2,\ 1/4\le y<2\), put \(v=\pi|z_i(x)-z_i(y)|\le\pi/4\).
Integration over \(0\le u\le v/2\) gives
\[
 F_\kappa(v)
 \ge \tfrac38 v^2 e^{\kappa\cos(\pi/8)}
 \ge \tfrac38 v^2 e^{(207/125)y}.
\]
The last step uses \(\cos(\pi/8)>23/25\) and \(rx\ge9/5\).
Retaining this debit on both orders of the pair and integrating
with the exact radial factor \(h^2\,d\nu(x)d\nu(y)\) gives
\[
 \frac{\mathscr R_r[p]}{h^2}\le Z_-+Z_+
    -\int_{[2,\infty)\times[1/4,2)}
                  |z(x)-z(y)|^2\,d\nu(x)\,d\eta(y),
 \qquad d\eta(y)=\tfrac38 e^{(207/125)y}\,d\nu(y).
 \tag{ER5}
\]
The anchor mass \(\eta([1/4,2))\) exceeds \(5/2\).
For a rational verification put \(a_0=207/125\), split
\([1/4,2]\) into 16 intervals \([l_j,u_j]\) of length \(7/64\),
and set \(d_j=\min(a_0l_j-l_j^2/2,a_0u_j-u_j^2/2)\).
Concavity bounds the exponent below by \(d_j\) on each
interval. All \(d_j\) are positive. The degree-five positive
Taylor polynomial of the exponential gives the following
exact rational comparison.
\[
 \frac{3}{16}\sum_{j=0}^{15}(u_j^2-l_j^2)
      \sum_{n=0}^5\frac{d_j^n}{n!}>\frac52 .
\]
It can be replayed with

    from fractions import Fraction as Q
    from math import factorial

    a = Q(207, 125)
    bound = Q(0)
    for j in range(16):
        l = Q(1, 4) + j * Q(7, 64)
        u = l + Q(7, 64)
        d = min(a*l - l*l/2, a*u - u*u/2)
        assert d > 0
        bound += Q(3, 16) * (u*u - l*l) * sum(d**n / factorial(n) for n in range(6))
    assert bound > Q(5, 2)

The other marginal satisfies
\[
 \nu([2,\infty))\sup_{[1/4,2)}d\eta/d\nu
 =\tfrac38e^{2a_0-2}<\tfrac32 .
\]
Here \(2a_0-2<4/3<\log 4\), where the second inequality follows
from the positive series for \(\log 2\) in powers of \(1/3\).
The reverse triangle inequality on the product measure in
(ER5) now bounds the debit below by
\[
 \left(\sqrt{\tfrac52 Z_+}-\sqrt{\tfrac32 Z_-}\right)_+^2
 \ \ge\ \frac{68121}{40000} Z_+ .
\]
For the last bound, \(Z_-\le Z_+/20\), \(\sqrt{5/2}>79/50\),
and \(\sqrt{3/40}<11/40\).

The remaining terms in (ER4) fit within this debit. The kernel
\(V\) relative to \(d\nu(x)d\nu(y)\) is \(rxy e^{-rxy}\le1/e<3/8\),
so \(E_z/2\le(3/8)(Z_-+Z_+)\). Here the \(e\) in \(1/e\)
denotes the base of natural logarithms. By Cauchy–Schwarz on the
two radial regions,
\[
 \|b_\nu\|\le\sqrt{Z_-}+\sqrt{Z_+/7}
         \le \tfrac{61}{100}\sqrt{Z_+},
 \qquad \nu([2,\infty))=e^{-2}<1/7 .
\]
For the last bound one can use \(1/\sqrt{20}<9/40\) and
\(1/\sqrt7<19/50\). The identity \(-a=\int q\,d\gamma_2\)
implies \(\|a\|\le\sqrt2\,m\). Consequently
\[
 h^{-2}\|a\|^2-2a\cdot b_\nu
 \le 5m^2/h^2+\tfrac23h^2\|b_\nu\|^2 .
\]
For the stated ranges of \(r,q_0\), the central coefficient in
(ER4) is at least \(5+1/30\), by evaluation at \(r=9/10\)
and \(q_0=9/1000\). Finally
\[
 \frac{68121}{40000}
   -\frac{11}{8}\frac{21}{20}
   -\frac23\left(\frac{61}{100}\right)^2>\frac1{100}.
\]
Combining (ER4) and (ER5) proves the relative estimate
\[
 S_r(A)-S_r(Y)
 \le -\frac{h^2}{100}Z_+-\frac{h^2}{2}E_G-\frac{m^2}{30h^2}.
 \tag{ER6}
\]
When all three terms vanish, \(Z_-=Z_+=0\). The equal-mass
anchor comparison then identifies \(A=Y\) almost everywhere.
This excludes profiles with nonzero width variation
concentrated sufficiently far from the vertex. It leaves open
whether actual maximizers satisfy the lower mass bound and
the inner-to-outer estimate, or can be excluded directly
when either hypothesis fails.

[Exact angular kernel and center interaction](THREE_CELL_POLAR_INTERFACE_COMPARISON.md)
· [Fixed-envelope obstruction and nonlinear Hardy comparison](THREE_CELL_NEAR_ONE_COMMON_POLAR_HARDY.md)
