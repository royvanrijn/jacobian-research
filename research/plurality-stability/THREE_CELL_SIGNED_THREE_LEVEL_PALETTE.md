# Signed three-level circular palette

Fix \(A=1/3\), \(0<b\le1/3\). On almost every radius \(R\),
suppose the width vector is \((A+bz(R),A-bz(R),A)\) with
\(z\in\{-1,0,1\}\). The labels have their ordinary balanced
Gaussian masses, so \(\int z\,d\nu=0\) for the radial Gaussian
probability \(\nu\). Write \(I=z^2=|z|\) and \(B=\{I=1\}\).
All upper comparisons below are for the independently aligned
arc envelope, and therefore are also upper comparisons for
the actual angular partition. No statement below assumes the
aligned arcs themselves are disjoint.

## Exact decomposition

At angular parameter \(\kappa=rRS/(1-r^2)\), let \(C_\kappa\)
denote convolution with the circular Gaussian factor
\(e^{\kappa\cos\theta}\), using normalized angular measure.
Let \(f_p\) be the centered arc indicator of width \(p\),
\(P=A+b,\ M=A-b\), and define
\[
  U_0=(f_A,f_A,f_A),\quad G=(g,g,0),\quad H=(h,-h,0),
  \qquad
  g=\tfrac12(f_P+f_M)-f_A,\quad h=\tfrac12(f_P-f_M).
\]
The three vector profiles are \(U_0+I G+z H\).
The label reflection kills \(\langle H,C_\kappa U_0\rangle\)
and \(\langle H,C_\kappa G\rangle\) exactly on every pair of
radii. Use scalar angular kernels
\[
 \mathsf G=\langle G,C_\kappa G\rangle,\quad
 \mathsf H=\langle H,C_\kappa H\rangle,\quad
 \mathsf D=-2\langle U_0,C_\kappa G\rangle-\mathsf G .
\]
Equivalently, if \(\Phi_\kappa(p,q)=\langle f_p,C_\kappa f_q\rangle\),
\[
 \mathsf D=2\Phi_\kappa(A,A)
               -\tfrac12[\Phi_\kappa(P,P)+\Phi_\kappa(M,M)
                                             +2\Phi_\kappa(P,M)],
 \quad
 \mathsf H=\tfrac12[\Phi_\kappa(P,P)+\Phi_\kappa(M,M)
                                             -2\Phi_\kappa(P,M)].
\]
Write \(K_D,K_H,K_G\) for the corresponding kernels after
multiplying by the radial Gaussian factor
\(e^{-r^2(R^2+S^2)/(2(1-r^2))}/(1-r^2)\).
Let \(D_r(R)=\int K_D(R,S)\,d\nu(S)\).
The exact aligned envelope excess is
\[
   \mathcal E
    =\langle z,K_H z\rangle_\nu-\int D_r I\,d\nu
       -\tfrac12\iint K_G(R,S)(I(R)-I(S))^2\,d\nu(R)d\nu(S).
                                                               \tag{SL1}
\]
Indeed expanding the two profiles gives a linear \(I\) term
of row \(-(\mathsf D+\mathsf G)\), the \(I,I'\) term
\(\mathsf G\), and the \(z,z'\) term \(\mathsf H\).
This combines the same signed assignment and support in one
objective. There is no inequality in (SL1) for the envelope.

## Positive Fourier and power coefficients

With \(a_m=\sin(m\pi/3)/(m\pi)\) for \(m\ge1\),
the nonconstant Fourier coefficients of \(g,h\) are
\[
 g_m=a_m(\cos(m\pi b)-1),\qquad
 h_m=\frac{\cos(m\pi/3)\sin(m\pi b)}{m\pi}.
\]
The means are \(g_0=0,\ h_0=b\).
Consequently, using the modified Bessel coefficients \(I_m\),
\[
 \mathsf D=4\sum_{m\ge1}a_m^2\sin^2(m\pi b) I_m,\quad
 \mathsf G=4\sum_{m\ge1}a_m^2(1-\cos(m\pi b))^2 I_m,
\]
\[
 \mathsf H=2b^2 I_0+\tfrac13\mathsf D
    +4\sum_{m\ge1,\,3\mid m}
                \frac{\sin^2(m\pi b)}{(m\pi)^2} I_m .
\]
All Taylor coefficients in \(\kappa\) of the three kernels are
nonnegative, by the Bessel power series.
This allows directed lower rows and upper positive-exponential
or power-series enclosures without needing to bound
cancellation of separate physical score integrals.
For matched nonzero coefficients the ratio of
\(\mathsf G\) to \(\mathsf D\) in angular degree \(m\)
is \(\tan^2(m\pi b/2)\).

## The extremal amplitude \(b=1/3\)

Here the multiple-of-three term vanishes. The ratios in the
remaining \(m\) sectors are \(1/3\) for odd \(m\) and \(3\) for
even \(m\). Thus
\[
   K_H=\tfrac29 T_r^{\rm rad}+\tfrac13 K_D,\qquad K_G\ge\tfrac13 K_D
       \quad\text{pointwise}.
\]
Since \((z-z')^2+(I-I')^2=2|z-z'|\) for ternary values, (SL1)
gives the joint signed-cut upper bound
\[
 \mathcal E\le
 \tfrac29\langle z,T_r^{\rm rad}z\rangle
  -\tfrac23\int D_r I\,d\nu
  -\tfrac13\iint K_D(R,S)|z(R)-z(S)|\,d\nu(R)d\nu(S).
                                                               \tag{SL2}
\]
This retains both the sign changes and the changes of support.

For a separate simple lower bound on the support term of (SL1),
retain the first angular harmonic of \(K_G\) and use
\(I_1(\kappa)\ge\kappa/2\):
\[
 K_G(R,S)\ge\gamma\,u(R)u(S),\qquad
 u(R)=R e^{-r^2R^2/(2(1-r^2))},\quad
 \gamma=\frac{3r}{8\pi^2(1-r^2)^2}.
\]
Writing \(U=\int u\,d\nu\), the penalty in (SL1) is at least
\(\gamma u_B(U-u_B)\), where \(u_B=\int_Bu\,d\nu\).
The second harmonic gives another separable term by
\(I_2(\kappa)\ge\kappa^2/8\), and higher harmonics are
nonnegative.

## Shared comparison for a continuum of opposite amplitudes

The first label pair can have arbitrary \(v(R)\in[-1/3,1/3]\)
with ordinary mean zero. Use \(\kappa=rRS/(1-r^2)\) and let
\(k_m(R,S)\) be the radial Gaussian factor times \(I_m(\kappa)\).
Define \(L_m(R)=\int k_m(R,S)\,d\nu(S)\),
\(C_m(R)=\cos(m\pi v(R))\), and \(S_m(R)=\sin(m\pi v(R))\).
The full aligned excess is exactly
\[
\begin{split}
 \mathcal E(v)={}&2\langle v,T_r^{\rm rad}v\rangle_\nu
   -\frac83\sum_{\substack{m\ge1\\3\nmid m}}
             a_m^2\int L_m S_m^2\,d\nu\\
 &-2\sum_{\substack{m\ge1\\3\nmid m}}
             a_m^2\iint k_m
                 \left[(C_m-C_m')^2+\tfrac13(S_m-S_m')^2\right]
                      d\nu\,d\nu'\\
 &+4\sum_{\substack{m\ge1\\3\mid m}}
          \frac{\langle S_m,k_m S_m\rangle_\nu}{(m\pi)^2}.
\end{split}                                                     \tag{SL4}
\]
Indeed the two coefficients for each nonzero angular degree
are \(a_m C_m\pm \cos(m\pi/3)S_m/(m\pi)\).
For \(3\nmid m\), the squared ratio of the sine coefficient
to \(a_m\) is \(1/3\), and \(C_m^2+S_m^2=1\).
Apply \(\langle w,k_m w\rangle=\int L_m w^2\,d\nu
-\tfrac12\iint k_m(w-w')^2d\nu d\nu'\)
to each sine and cosine pairing. Degree zero gives the
first term, and the remaining degrees \(3\mid m\)
have \(a_m=0\). Since \(0\le I_m(\kappa)\le I_0(\kappa)\),
the nonzero degree terms converge absolutely by
\(\sum m^{-2}<\infty\) and \(\iint k_0\,d\nu d\nu'=1\).

For actual angular partitions with this width profile, the
gain is at most \(\mathcal E(v)\) minus the integrated
first-harmonic closure loss
\[
 \iint \frac{e^{-r^2(R^2+S^2)/(2(1-r^2))}}{1-r^2}
       \kappa e^{-\kappa}\Gamma(p(R),p(S))\,d\nu(R)d\nu(S).
\]
Here \(\Gamma\) is (DG26) for the same pair of widths.
The monotone remainder after extracting
\(\kappa e^{-\kappa}\cos\theta\) justifies the subtraction
from the full envelope. This term may be replaced by a
stronger compatible angular budget. A strict sign for the
general shared comparison remains open.

## Numerical screening at \(r=.90\)

The following commands use Gaussian quadrature, floating-point
eigensolvers, and numerical price proposals:

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_signed_palette.py
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_signed_opt.py
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_two_mode.py
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_two_mode_g.py

For \(b=.18,.25,1/3\), the centered weighted \(K_H\) top
two eigenvalues are approximately \((.99833,.72620)\),
\((1.07970,.73231)\), and \((1.28102,.79372)\),
respectively. The observed one-mode projection fractions
were approximately .639, .601, and .565 in one scan of
balanced ternary supports. These values measure sampled profiles. The projected one-mode certificate looks
viable at the first two amplitudes but is too weak at
\(b=1/3\).

An exact shared-objective search on the discretization,
using (SL1) with the full \(K_G\) penalty, found no positive
candidate excess in the tested starts. Among recovered
nonzero candidates in that run, the largest normalized excess
was approximately \(-.25206\) at \(b=1/3\)
and smaller at the other two amplitudes.
This search gives lower bounds on the maximum attainable excess.

At \(b=1/3\), a two-mode spectral surrogate with residual
\(c=.634\) numerically leaves a worst dual violation of about
\(.00168\) in unnormalized stability.
At that dual incumbent, the first separable minorant gives
support penalty about \(.002166\), while the full \(K_G\)
penalty is about \(.03118\).
The joint two-mode plus first-separable-penalty dual grid
has maximum evaluated ratio about \(.99311\) and no
violated grid point. This is a feasibility pilot only.

### Variable amplitudes and actual phase assignments

A separate numerical run varies \(v(R)\) continuously on the
same radial nodes, with a finite linear balance constraint and
\(\sum \nu_jv_j^2\) constrained below by a prescribed floor.
For the actual partition pilot, each radius uses three
consecutive arcs with centers
\(\alpha,\alpha+2\pi/3,\alpha+4\pi/3-\pi v\), and the
optimization chooses a phase \(\alpha\) on every radius.
It evaluates the same polar Mehler kernel and common label
moments. The independent arc run instead aligns each label
across radii to evaluate the envelope.

| Rate | Finite radial energy floor | Largest recovered aligned excess | Largest recovered actual arc excess |
| --- | --- | --- | --- |
| .90 | .02 | \(-.0080271\) | \(-.0129767\) |
| .90 | .04 | \(-.0204363\) | \(-.0292657\) |
| .95 | .02 | \(-.0061460\) | \(-.0105444\) |
| .95 | .04 | \(-.0155786\) | \(-.0227697\) |

These are feasible floating-point iterates on an 80-node
radial mesh and 36 angular harmonics. Some runs stopped at
the iteration limit. The recovered values provide numerical
lower estimates on the respective finite maxima.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_signed_continuum.py

## Exact remaining certification obligation

Choose fixed, explicitly evaluable proxy modes \(\psi_1,\psi_2\)
and verify on each rate slab a weighted operator inequality
\[
 \langle z,K_Hz\rangle_\nu
   \le c\int D_*z^2\,d\nu
       +\sum_{i=1}^2\lambda_i\langle z,\psi_i\rangle_\nu^2 ,
 \qquad \int z\,d\nu=0,
\]
with \(\lambda_i>0\) and the same lower row \(D_*\le D_r\)
used in the nonlinear dual. This is an actual
two-rank operator enclosure; the computed eigenpairs alone
are not such an enclosure. Since \(c<1\), replacing the
residual part of the row by \(D_*\) is conservative.

Let \(F_\theta=\sqrt{\lambda_1}\psi_1\cos\theta
+\sqrt{\lambda_2}\psi_2\sin\theta\).
For a scalar projection amplitude \(s\ge0\) and the support
amplitude \(0\le t\le1\), a sufficient condition is the
existence of a price \(p\) such that
\[
 \int \left[
       2s|F_\theta-p|-(1-c)D_*
                    -\gamma(1-2t)Uu\right]_+ d\nu
       \le s^2+\gamma t^2 U^2 .                             \tag{SL3}
\]
Here \(p\) charges the exact signed balance. For fixed \(z\),
taking \(s\) and \(\theta\) from its two projections represents
their squared norm by \(2s\int F_\theta z\,d\nu-s^2\).
The convex term \(-\gamma u_B(U-u_B)\) is the supremum of
\(\gamma(2t-1)Uu_B-\gamma t^2U^2\) on \(0\le t\le1\),
attained at \(t=u_B/U\).
Taking the pointwise maximum over \(z=0,\pm1\), after charging
the balance price, yields (SL3) as a sufficient test for
\(\mathcal E\le0\). A strict profile comparison requires
positive slack for every nonzero admissible profile.
The parameter \(\theta\) covers all two-dimensional modal
orientations. Certifying (SL3) requires the full continuous
three-parameter cover, including the small projection scale,
an analytic large-scale bound, and directed correlation
slabs. The second harmonic minorant can enlarge a tight
margin, at the price of retaining its additional support
functional. The numerical grid does not certify these
obligations.
