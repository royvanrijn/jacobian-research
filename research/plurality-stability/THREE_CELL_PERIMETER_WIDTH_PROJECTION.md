# Gaussian perimeter controls circular widths and obstructs exact-width sorting

Let \(A\) be a planar Gaussian three-cell partition of finite perimeter.
Write \(p_i(R)\) for its label fractions on a circle of radius \(R\).
At almost every \(R>0\), let \(N(R)\) be the total number of angular
switches. The Gaussian cluster perimeter, with each interface counted
once, has the bound
\[
\begin{split}
 P_\gamma(A)\ge{}&
 \frac1{2\pi}\int_0^\infty e^{-R^2/2}
             \sqrt{N(R)^2+2\pi^2R^2|p'(R)|^2}\,dR\\
 &+\frac1{\sqrt2}\int_0^\infty R e^{-R^2/2}\,d|D^s p|(R).
                                                               \tag{PW1}
\end{split}
\]
The width vector is locally BV on \(0<R<\infty\),
\(p'(R)\) is its absolutely continuous derivative, and \(D^s p\)
is its singular derivative. This comparison allows arbitrary angular
sets and does not choose a polar chart.

If all three angular masses are positive almost everywhere and
the partition is balanced, then for almost every \(0<R\le1\),
\[
 R\left|p(R)-(1/3,1/3,1/3)\right|^2
       \le 168\pi\,[P_\gamma(A)-P_\gamma(T)].                  \tag{PW2}
\]
In contrast, constraining a replacement to one arc per label
on every circle at the exact same widths can increase total
Gaussian perimeter. This happens for balanced examples arbitrarily
close in mismatch, perimeter, and uniform widths to the simplex.

## Polar flux and a perimeter bound for the actual widths

Put \(t=\log R\). Away from the origin, the conformal
coordinates \((t,\theta)\) give Gaussian perimeter weight
\(e^t e^{-e^{2t}/2}/(2\pi)\) multiplying unweighted
interface length on the cylinder. Work on a bounded open
\(t\)-interval, where finite Gaussian perimeter implies
finite ordinary cylinder perimeter.

For each of the three unordered pairs \(e\), orient its
interface normal and its label vector \(v_e={\bf e}_j-{\bf e}_i\)
consistently, so that the distributional derivative of the
indicator vector there is \(v_e\otimes\nu_e\,d\mathcal H^1\).
Here \(\mathcal H^1\) is ordinary length in the cylinder and
\(\nu_e=(\nu_{e,t},\nu_{e,\theta})\) is its unit normal.
Push this interface length and the normal components to the
\(t\)-axis. The angular slicing formula gives
\[
 \pi_{t*}(|\nu_{e,\theta}|\,d\mathcal H^1)=N_e(t)\,dt,
 \qquad
 F_e=\pi_{t*}(\nu_{e,t}\,d\mathcal H^1),
\]
where \(N_e(t)\) is the number of switches of the pair on that
circle. The first formula is coarea for projection to \(t\):
the absolute tangent derivative of \(t\) on the interface is
\(|\nu_{e,\theta}|\). Write \(F_e=f_e\,dt+F_e^s\).
The pushforward of length dominates the total variation
of the vector measure \((N_e\,dt,F_e)\), by the triangle
inequality for vector integration. Thus its absolutely continuous
density is at least \(\sqrt{N_e^2+f_e^2}\), and its singular
part dominates \(|F_e^s|\).

Integrating the distributional label derivative over the angle
gives \(2\pi D_t p=\sum_e v_e F_e\). In particular
\(2\pi|\dot p|\le\sqrt2\sum_e |f_e|\).
Minkowski's inequality in \(\mathbb R^2\) shows
\[
       \sum_e\sqrt{N_e^2+f_e^2}
         \ge \sqrt{(\sum_e N_e)^2+(\sum_e|f_e|)^2}
         \ge \sqrt{N^2+2\pi^2|\dot p|^2}.
\]
The same measure bound on the singular part gives
\(2\pi|D_t^s p|\le\sqrt2\sum_e |F_e^s|\).
Multiplying by the Gaussian weight, using \(\dot p=R p'\)
almost everywhere, and exhausting the annuli gives (PW1).
The change of variable preserves the singular variation measure
under pushforward because \(t\mapsto e^t\) is an increasing
smooth bijection on each annulus.

In the positive-width case, \(N\ge3\) almost everywhere.
Put \(E=P_\gamma(A)-P_\gamma(T)\) and
\[
 E_w=\int_0^\infty e^{-R^2/2}
             \min(R^2|p'|^2,R|p'|)\,dR
             +\int_0^\infty R e^{-R^2/2}\,d|D^s p|.
\]
A consequence of (PW1) is \(E_w\le28\pi E\).
Indeed \(\sqrt{N^2+u^2}-3\) dominates both \(N-3\) and
\(\sqrt{9+u^2}-3\), hence their half-sum.
Also \(\sqrt{9+u^2}-3\ge\min(u^2,|u|)/7\).
Use \(u=\sqrt2\pi R|p'|\) and compare the singular
coefficient to \(1/(28\pi)\).

Let \(z=p-(1/3,1/3,1/3)\). Balance gives
\(\int_0^\infty z(s)s e^{-s^2/2}\,ds=0\).
At almost every \(R\) integration by parts gives
\[
 z(R)=\int_0^R (1-e^{-s^2/2})\,dz(s)
                    -\int_R^\infty e^{-s^2/2}\,dz(s).
\]
The endpoint terms vanish by boundedness of \(z\).
The integrals converge by the estimates that follow.
Split the absolutely continuous derivative at \(s|z'|=1\).
For its small part the squared Cauchy weight for the two
integrals combined is at most \(2/R\) if \(R\le1\). In fact
\[
 \int_0^R \frac{(1-e^{-s^2/2})^2}{s^2e^{-s^2/2}}\,ds
                 \le R^3/6,
 \qquad
 \int_R^\infty \frac{e^{-s^2/2}}{s^2}\,ds \le 1/R .
\]
For its large part and the whole singular derivative, each
weight divided by \(s e^{-s^2/2}\) is at most \(1/R\) on
the relevant integration range. Therefore
\[
                         |z(R)|\le\sqrt{2E_w/R}+E_w/R.
\]
Together with \(|z|\le\sqrt{2/3}<1\), this gives
\(R|z(R)|^2\le6E_w\), proving (PW2).
The bound is strongest when the available perimeter deficit is
small relative to \(R\).

## Control with a charge for missing labels

The same argument allows circles on which one or more labels
are absent. Put
\[
  \mathcal M=\int_0^\infty (3-N(R))_+e^{-R^2/2}\,dR.
\]
At every \(u\ge0\), the map \(N\mapsto\sqrt{N^2+u^2}\)
is \(1\)-Lipschitz. Thus
\(\sqrt{N^2+u^2}-3\ge\sqrt{9+u^2}-3-(3-N)_+\).
Using the full lower bound on \(\sqrt{9+u^2}-3\) in (PW1)
yields \(E_w\le14\pi E+7\mathcal M\). The integration-by-parts
estimate for the radial widths gives
\[
 R\|p(R)-p_*\|^2
       \le 84\pi E+42\mathcal M\qquad (0<R\le1\text{ almost everywhere}).
 \tag{PW3}
\]
In particular each mass is at least \(1/4\) on this radial
range once \(R\ge8064\pi E+4032\mathcal M\). Indeed a
violation requires \(\|p-p_*\|^2>1/96\), by the label sum.
This also gives the stronger constant \(84\pi\) in (PW2)
when all widths are positive. At the noise scale the result
requires a perimeter deficit and a missing-label cost small
compared with the target radius. Qualitative perimeter
convergence alone leaves this quantitative comparison open.

## Exact-width circular sorting can increase perimeter

Fix a small \(\epsilon>0\), put \(\ell=\epsilon/10\), and let
\(\varphi(R)\) be a nonnegative tent on \([1,1+2\ell]\)
of height \(\epsilon\), with tip at \(1+\ell\).
It vanishes off this annulus. Define
\[
 b_0=\tfrac13+\int_0^\infty\varphi(R)R e^{-R^2/2}\,dR,\qquad
 p_2(R)=p_3(R)=b_0-\varphi(R),\qquad p_1=1-p_2-p_3.
\]
These prescribed widths have exact ordinary Gaussian balance.
Use fixed angular centers for the arcs of labels 2 and 3,
separated in positive angular direction by \(2\pi b_0\).
Give each arc its prescribed width \(2\pi(b_0-\varphi)\).
Neither arc intersects the other. At \(\varphi=0\) they touch,
and their complement of label 1 is one arc. On the open
annulus \(\varphi>0\), in angular order the phases are
\(1,2,1,3\): the small gap opened between labels 2 and 3
belongs to label 1. Its angular width is \(2\pi\varphi\).
Both ends of this additional slit close to a single point
and contribute no separate length. The other boundary
curves are continuous piecewise smooth.

At almost every radius in this annulus let
\(t_*=2\pi R|p_2'(R)|=2\pi R|p_3'(R)|\).
Each of the four interfaces has displacement derivative
\(|R\theta_e'(R)|=t_*/2\), since the centers of labels 2 and 3
are fixed. The perimeter density before the common factor
\(e^{-R^2/2}/(2\pi)\) is exactly
\[
                              2\sqrt{4+t_*^2}.
\]
Any replacement with one arc per label on almost every
circle, with these same widths, has at least
\[
                       2\sqrt{1+t_*^2}+1
\]
for its corresponding absolutely continuous density.
Indeed each pair has one angular switch. The radial width
derivative has equal signed transfers of size \(t_*\) from
label 1 to labels 2 and 3. Orient the three pairs consistently
for this description. The allowable radial interface fluxes
are then \((t_*+c,t_*-c,c)\), up to a common sign.
The sum of their three \(\sqrt{1+f_e^2}\) costs is convex and
even in \(c\), so its minimum is attained at zero.
This lower bound uses the same polar measure inequality as
in (PW1), and therefore applies to finite-perimeter replacements
without continuity of the angles. Any singular length is
nonnegative.

Here \(t_*\ge20\pi>3\), and
\[
       2\sqrt{1+t_*^2}+1-2\sqrt{4+t_*^2}
       =1-\frac{6}{\sqrt{4+t_*^2}+\sqrt{1+t_*^2}}>0 .
\]
Outside the annulus the original density is exactly 3,
and the replacement density is at least 3. Hence every
such width-preserving one-arc replacement has strictly
larger total Gaussian perimeter. As \(\epsilon\) tends to
zero, the widths converge uniformly to the third masses,
the perimeter tends to \(P_\gamma(T)\), and a fixed rotation
of the assignments converges in Gaussian mismatch to \(T\).

This obstruction concerns exact widths, especially when small
width changes occur at high radial speed. It does not preclude
a projection that regularizes those widths and pays for its
signed mass and stability change. Equations (PW1)–(PW2) give an
available budget for such a projection; converting the perimeter
budget into a relative noise-stability comparison remains
necessary.

[General comparison at variable exterior widths](THREE_CELL_NEAR_ONE_EQUAL_MASS_RADII.md)
