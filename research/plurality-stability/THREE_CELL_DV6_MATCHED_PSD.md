# Matched PSD support for a three-dimensional DV6 projection

For the three-cell independently aligned-arc comparison, define
\(F_r,C_r\) by (DV6) with \(J=14,N=12\) and \(C_r=-H_r\).
Write \(z=p-b\), \(m=\int F_r\,d\nu\), and \(s=\sqrt t\). On
\(0\le s\le7\), let \(C_r^{144}\) be the cost that retains diagonal
polar degrees through 144 and retains every variance of (DV6).
The mixed lower cost used here is
\[
 \widehat C_r(t,p)=
 \begin{cases}
  C_r^{144}(t,p), & t\le49,\\
  (641/1000-\epsilon_{14}(r))|z|^2, & t>49 .
 \end{cases}
\]
It is bounded above by \(C_r\) on the PN1 rate slab. For the first range use
(DV7). For the second use (HD3), since \(r^2t/(1-r^2)>6\),
and retain the nonnegative angular variances.

Use the exact matrix \(P\) of the
[directed projection net](THREE_CELL_DV6_PROJECTED_NET.md).
Set \(a_0=3/10\), \(\kappa=7/10\), and \(h=251/250\).
The checker proves that for every width profile and every unit moment
direction \(\theta\),
\[
 \int \left\{\frac2{a_0}\theta\cdot(F_{4/5}-Bz)
                  -\frac{\widehat C_{4/5}}{a_0^2}\right\}\,d\nu
 \ \le\ \frac{39}{40}\,
       \theta^{\mathsf T}\!\left[\kappa I+
                         (1-\kappa)h^2PP^{\mathsf T}\right]\theta .
 \tag{MP1}
\]
Here \(Bz\) is the same fixed balance shift in every radius row.
Its coefficient in each feature slot is an exact dyadic scalar
multiplying the three label coordinates. Its integral vanishes for
balanced profiles. The shift enters both the moment bound and its
radial interpolation. All constants are fixed by the retained input
and the checker.

The positive diagonal/variance comparison and the projection result
then exclude every adverse balanced profile at \(r=4/5\) with
\(27/100\le |m|\le33/100\). Indeed, write \(a=|m|\) and
\(\theta=m/a\). Adversity gives \(\int\widehat C_{4/5}\,d\nu\le a^2\).
The left side of (MP1) is at least \(2a/a_0-(a/a_0)^2\ge99/100\).
The projection net bounds \(\|P^{\mathsf T}m\|/a\) below
\(0.995703547514<1/h\), so the right side is at most \(39/40\).
This is an amplitude exclusion at one rate and does not settle
the other amplitudes at that rate.

## Nodal matrix bound

Write \(w=F_{4/5}-Bz\) and \(c=C_{4/5}^{144}(t,p)>0\) at a
noncenter width mesh point. Define \(x=c/(a_0\|w\|)\) when \(w\ne0\)
and \(f(x)=1-\min(1,(x-1)_+^2)\). For \(u=\theta\cdot w/\|w\|\),
\[
                 2xu-x^2\le f(x)u^2 .
\]
For \(x\le1\) this is the square \((u-x)^2\ge0\). For \(x>1\), the left side
is nonpositive for \(u\le0\), and the ratio
\((2xu-x^2)/u^2\) is increasing on \(0<u\le1\).
Thus the support at the node is bounded by the quadratic form
of \(f(x)ww^{\mathsf T}/c\). At \(w=0\) the support is
nonpositive. The exact centered width node has zero cost and score.

The input contains one pair of inverse factors \(L_0,L_1\) in each
radius row. For each fixed \(t\), the score factors \(T_0,T_1\) send
the common and standard label contrast coordinates of the radial
deviation and angular increments into their polar feature slots.
The common label coordinate has no radial deviation. The standard
factor includes it. If \(H=\sum_{\mathrm{blocks}}|L_i v_i|^2\) is the
inverse shape norm of the width coordinates \(v_i\), then the
Cauchy–Schwarz inequality gives
\[
       ww^{\mathsf T}\preceq
      H\,\bigoplus_{\mathrm{blocks}}
                   T_i(L_i^{\mathsf T}L_i)^{-1}T_i^{\mathsf T}.
\]
The two standard blocks are identical. Invariance allows checking
one width representative per label permutation orbit. The runtime
scales this matrix by an outward maximum of \(f(x)H/c\) over the
width nodes. It checks every factor is invertible. No approximate
inverse factor or eigenvalue is assumed correct.

## Width, radius, and exterior charges

The support \(2\theta\cdot w/a_0-c/a_0^2\) is separable in the
three widths. Round an arbitrary width triple to adjacent width
nodes with the same sum and coordinate means. The rounding
distribution exists because the fractional parts of three scaled
widths sum to an integer and the vertices of that fixed-sum cube
slice are the 0/1 triples. Each coordinate has variance at most
\(1/(4M^2)\) for mesh order \(M=144\). A lower bound \(-L\) on its
width second derivative yields the scalar upper error
\(3L/(8M^2)\). The score uses the norm of the angular
second derivatives. The cost uses the term
\(-2a_m(b)[a_m(p_i)-a_m(b)]\) in the retained variance head and
\(a_m(b)^2-a_m(p_i)^2\) in the rest of the diagonal.
Their absolute second derivatives are at most two.
The tail correction has favorable curvature in the upper
support.

For each fixed width profile value \(p\) and direction \(\theta\),
interpolate the support times the radius density \(2s e^{-s^2}\)
between adjacent knots. The resulting pointwise bound allows
varying widths \(p(t)\), since neither nodal matrix depends on \(p\).
On an interval of length \(h_s\), a uniform bound \(L_s\) on the
absolute second derivative adds \(L_s h_s^3/(12a_0^2)\) to the
integrated normalized support. A knot at \(s=1\) handles the
sole corner of the correction weight. The \(s=0\) bound is exactly
zero since the radius density vanishes there. For radial Laguerre
terms the checker uses \(|L_j(t)|\le e^{t/2}\),
\(|L_j'(t)|\le je^{t/2}\) and
\(|L_j''(t)|\le\binom j2e^{t/2}\), using
\(L_j'=-\sum_{k<j}L_k\). For angular terms it differentiates
the basis \(s^{n+1}e^{-s^2/(1-r^2)}\) explicitly.
The derivatives are taken before applying the angular and label
norm bounds.

For \(s>7\), the upper support is at most
\(\|w\|^2/\widehat C_{4/5}\) by completing the square.
Bound \(\|w\|^2\le2\|F\|^2+2\|Bz\|^2\), use the width
Lipschitz bound one for \(a_m\), and integrate the entire
radial and angular feature-square tails by incomplete Gamma
identities. The radial Gamma polynomial uses exact coefficients
of \(L_j^2\).

## Exact evidence

The checker integrates the two symmetric blocks by trapezoidal
weights and adds the isotropic charges before interval LDL.
The 697 positive knots are rational and their two shape factors
are dyadic. The computation uses \(r=4/5,a_0=3/10\), cutoff
\(s=7\), width order 144, and diagonal order 144.
The directed width charge is below \(0.003252347\),
the radial charge below \(0.007959980\), and the exterior
charge below \(0.004650986\). The minimum directed LDL pivot
exceeds \(0.0352524\) on the common block and \(0.0641801\)
on the standard block. A fit or truncation selected to propose
the factors never enters the verification.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_matched_psd.py --workers 8
~~~

[Exact diagonal and variance comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Exterior cost bound HD3](THREE_CELL_HOMOGENEOUS_DILATION.md#explicit-radial-endpoint-bounds-for-amplitude-sensitive-tests)
· [Matching PSD checker](check_three_cell_dv6_matched_psd.py)
· [Nodal factors](three_cell_dv6_matched_psd_rows.json.xz)

## Transport across correlation

The same centered witness excludes every balanced nonconstant profile
with \(27/100\le\|m\|\le33/100\) throughout
\[
             \frac{7999}{10000}\le r\le\frac{20003}{25000}.
                                                               \tag{MP2}
\]
Here the adverse test is \(\|m\|^2-\int C_r\,d\nu\ge0\), so
this also excludes nonnegative exact aligned-arc gain in the box.

Fix the width profile and a unit direction \(\theta\), and set
\[
 H_r=\frac{2\theta\cdot\int F_r\,d\nu}{a_0}
                       -\frac{\int\widehat C_r\,d\nu}{a_0^2},
 \qquad r_0=4/5.
\]
At an adverse profile of amplitude \(a\), take
\(\theta=m/a\) at the actual rate \(r\), and keep this direction fixed
during transport. Then
\[
 H_r\ge 1-\left(\frac{a-a_0}{a_0}\right)^2\ge99/100 .
\]
This square loss is the only amplitude transport term.

For the rate transport write \(d=1-r^2\),
\(k_n=1+n/2\), and \(w_n=d\mu_n/d\nu\).
Differentiating a normalized angular probe
\(\sqrt{b_n}\,w_n\) multiplies it by
\[
 \frac{n}{2r}+\frac{(n+1)r}{d}-\frac{2rt}{d^2}.
\]
Under \(\mu_n\), this scalar has mean \(n/(2r)-r/d\)
and variance \((2r/d)^2k_n\). The squared sum of the angular
increments weighted by \(2q_{n,m}\) is at most \(|z|^2\le2/3\).
Cauchy–Schwarz under \(\mu_n\) therefore bounds the squared
norm of the derivative of the angular moment head by
\[
 \frac23\sum_{n=1}^{12} b_n
     \left[\left(\frac{n}{2r}-\frac r d\right)^2+
                                \left(\frac{2r}{d}\right)^2 k_n\right].
\]
For the radial head apply Bessel on the orthonormal Laguerre
basis. Its contribution is at most
\((2/3)\max_{1\le j\le14}j^2r^{2j-2}\).

On \(t\le49\), the cost apart from the weighted radial tail
allowance is \(\sum_{n=1}^{144}b_n w_n B_n(p)\), where \(B_n\)
combines the degree-\(n\) diagonal loss and any retained angular
variance cost. By (DV7), \(B_n\ge0\). The sum of the linear
terms about \(b\) vanishes, and each scalar second derivative
in the degree costs is at most two in absolute value after
summing the \(2q_{n,m}\) coefficients. Thus \(B_n\le |z|^2\).
A second cap sums the positive harmonic weights \(2q_{n,m}\)
against the following bounds, with \(u_m=|a_m(1/3)|\):
\[
 \begin{cases}
 6u_1^2,& n\le12,\ m=1,\\
 6u_m[u_m+1/(\pi m)],&n\le12,\ m>1,\\
 3u_m^2,&n>12.
 \end{cases}
\]
The first case uses \(a_1(p_i)\ge0\). The next uses the range
of \(a_m\), and the last drops the candidate's squared arc
coefficients from the diagonal difference. Take the smaller
of this cap and \(2/3\).

The derivative of the coefficient \(b_n w_n\) divides by that
coefficient to give
\[
 \frac{2r}{d}\left(\frac{n}{2r^2}-\frac{t}{d}\right).
\]
Since \(t/d\) has shape \(k_n\) and unit scale under \(\mu_n\),
the bracket has mean \(u=n/(2r^2)-k_n\) and variance \(k_n\).
Its positive and negative parts have expected values at most
\((\sqrt{u^2+k_n}+u)/2\) and
\((\sqrt{u^2+k_n}-u)/2\), respectively.
The positive cap can be integrated over the whole half-line
to bound the corresponding part on \(t\le49\).
On \(t>49\), the constant \(641/1000\) has zero derivative.
The derivative of \(-\epsilon_{14}w|z|^2\) is nonpositive
everywhere, so it only charges the negative cost derivative,
by at most \((2/3)\epsilon_{14}'\).
All rate derivatives can be integrated on the closed slab
because the finite Gamma and Laguerre lists admit integrable
dominating functions there.

The directed calculation, with \(\theta\) fixed, gives
\(H_r-H_{r_0}\le138(r_0-r)\) on the left and
\(H_r-H_{r_0}\le124(r-r_0)\) on the right.
The original adverse profile at \(r\) still satisfies (PN1),
so \(\|P^{\mathsf T}\theta\|<0.995703547514\) in (MP1),
which is evaluated at \(r_0\). The resulting lower bound on
\(H_{r_0}\) on the entire rate and amplitude rectangle exceeds
the matrix upper bound by more than \(3/10000\).
This contradiction proves (MP2).

The transport also certifies a larger region described by one explicit
inequality. Put \(q_*=0.995703547514\) and
\[
 q(a)=q_*\max\!\left(1,\frac{27}{100a},\frac{100a}{33}\right),
 \qquad D(r)=138(r_0-r)_+ +124(r-r_0)_+.
\]
On the PN1 rate slab, its support proof gives
\(\|P^{\mathsf T}m\|/a\le q(a)\) at any amplitude \(a>0\)
when \(\int C_r\le a^2\).
Indeed each net bound is \(\lambda a/a_0+I a_0/a\) with both
\(\lambda,I\ge0\). For \(a\) below the proved interval, its bound at
\(27/100\) may be multiplied by \(27/(100a)\). For \(a\) above the
interval, multiply the bound at \(33/100\) by \(100a/33\).
Hence the sufficient condition is
\[
 1-\left(\frac{a-a_0}{a_0}\right)^2-D(r)
    >\frac{39}{40}\left[\kappa+(1-\kappa)h^2 q(a)^2\right].
                                                                  \tag{MP3}
\]
For example, at \(r_0\) this condition excludes every amplitude
in \([53/200,67/200]\). Away from the clipped interval
\([27/100,33/100]\), the right side is convex in \(a\), so the
directed test needs just the two additional boundary amplitudes.
This leaves amplitudes outside the region (MP3) for further comparison.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_dv6_matrix_transport.py
~~~

[Directed rate and amplitude transport](check_three_cell_dv6_matrix_transport.py)
