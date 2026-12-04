# Retaining the discarded negative-sine shape term

Let \(p\) be simplex valued under the first radial tilt. Set
\(Z=p-p_*\), \(p_*=(1/3,1/3,1/3)\), \(\mu=\mathbb E Z\),
\(R=\mathbb E|Z|^2\), \(C=\mathbb E[(Z-\mu)(Z-\mu)^\top]\),
\(V=\operatorname{tr}C\), and \(a=\sqrt{2/3}\). Let \(Z'\)
be independent with the same law, and \(D=|Z-Z'|^2\).

Expansion of the fourth moment gives
\[
 \frac12\mathbb E D^2
 =\mathbb E[(|Z|^2-2\mu\cdot Z)|Z-\mu|^2]
    +RV+2\operatorname{tr}(C^2).
\]
Using \(C\succeq0\), \(\operatorname{tr}(C^2)\le V^2\),
and \(|Z|\le a\), retain the pointwise radial remainder:
\[
 \mathbb E[D(1-D/2)]
 \ge (4/3-2a|\mu|+2|\mu|^2-3R)V
       +\mathbb E[(2/3-|Z|^2)|Z-\mu|^2].
\]
In a priced cell with \(R\le R_+\) and
\(|\mu|\le m_+\le a/2\), let
\[
 q_0=4/3-2a m_++2m_+^2-3R_+,\quad
 K(Z)=(2/3-|Z|^2)(|Z|-m_+)_+^2 .
\]
Then \(\mathbb E[D(1-D/2)]\ge q_0V+\mathbb E K\).
The SR23 weighted Jensen step has argument at most
\(1-q_0/2-\mathbb E K/(2V)\). On \([0,1]\) the function
\(F_{\pi/2}(u)=\sin^2(\pi\sqrt u/2)/u\) is convex and
\(F'_{\pi/2}(1)=-1\). Whenever \(q_0\ge0\), its exact
expression therefore gives
\[
 N\ge 2[ F_{\pi/2}(1-q_0/2)-1]\,V+\mathbb E K .
 \tag{PN1}
\]
The case \(V=0\) has \(K(Z)=0\) by the mean cap and \(N=0\).
An upward enclosure of \(1-q_0/2\) inside \([0,1]\)
and a downward rounding of the first coefficient preserve (PN1).

The signed angular blend can therefore add the pointwise
first-tilt penalty \(\lambda(1-\theta) K/\gamma\) on the same
two-dimensional simplex grid. To obtain an upper support bound
from its grid values, let \(x=|Z|^2\), \(P=2/3-x\), and
\(A(x)=(\sqrt x-m_+)^2\) for \(x>m_+^2\). The radial
Hessian eigenvalue of \(K\) is
\[
 2(-A+PA')+4x(-2A'+PA'')
 =-2A-8x A'+2P,
\]
because \(A'+2xA''=1\). Its tangential eigenvalue is
\(2(-A+PA')\le2P\). Thus \(\nabla^2 K\preceq (4/3)I\)
inside the simplex. The zero region \(|Z|\le m_+\) joins
with matching first derivatives. This supplies lower curvature
bound \(-4/3\) for the penalized field \(-K\), including across
the join. The normal equilateral mesh interpolation charge
increases by at most
\(\lambda(1-\theta)(4/3)/(3\gamma\,n^2)\)
for simplex mesh size \(n\), since the first-tilt mass is 1.
More sharply, replace the unit multiplier of \(\mathbb EK\) by a
directed lower bound for \(-F_{\pi/2}'(u_0)\), where \(u_0\) is
the upward enclosure of \(1-q_0/2\). Convexity ensures the same
linear gain throughout \(0\le u\le u_0\). For \(u_0>0\) evaluate
\[
 -F_{\pi/2}'(u_0)=
 \frac{\sin^2 t-(t/2)\sin(2t)}{u_0^2},
 \qquad t=\frac{\pi\sqrt{u_0}}2 .
\]
Multiply the pointwise field and its interpolation curvature by the
same verified multiplier.
The radial quadrature uses the new pointwise coefficient,
and the Gaussian tail may drop the nonnegative penalty.

## Directed stage 72 at \(\rho=393/500\)

At reserve \(1/4000\), the exact stage-72 ellipsoid certifies
first-sine gain \(33/10\). The full tilted low branch with
price 3, 1400 panels and 128 bins gives \(R<.020349\) for
\(A\le13/125\). The directed checker verifies an exact cover of
the high branch with 104 inherited price cells and 73 signed
cells. The signed cells combine PN1 with the directional
residual prices DRS1. The calibration uses \(\delta=221/250\)
and first angular coefficient upper \(253981/100000\).
The live radial chain activates the gain at this state.
The terminal \(393/500\) comparison remains open.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage72_directional_786.py --workers 3
~~~

To check the exact match with the preceding live states, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 72
~~~

## Directed stage 80 at \(\rho=393/500\)

At the same reserve \(1/4000\), the exact stage-80 state
certifies first-sine gain \(67/20\). The full tilted price-3
low branch gives \(R<.014085\) through \(A=89/1000\).
The directed high branch covers all amplitudes above that
cutoff with 79 inherited prices and 136 signed cells.
The signed cells use DRS1 and PN1. The inherited upper is
below \(2.249927\) and the signed upper is below
\(-.0000890759\). The live bootstrap matched this state,
activated the gain and reached stage 88. The terminal
\(393/500\) comparison is still open.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_stage80_directional_786.py --workers 3
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_live_directional_786.py --workers 3 --through 80
~~~
