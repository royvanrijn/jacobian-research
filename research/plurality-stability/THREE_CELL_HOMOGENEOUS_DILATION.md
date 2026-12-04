# The amplitude constraint in the exact polar comparison

The full diagonal–variance comparison has a balanced homogeneous
relaxation with strictly positive gain throughout
\([197/250,17/20]\). The same radial widths, evaluated with their actual
angular Fourier coefficients, have strictly negative gain throughout
the band. Thus balance pricing and homogeneous Cauchy bounds cannot
by themselves close the wide comparison. The nonlinear dependence of
each angular coefficient on the width is an essential constraint.
[Exact diagonal–variance comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)

## A balanced obstruction to homogeneous Cauchy bounds

Let \(t=|x|^2/2\), \(b_i=1/3\), and use the exact polar weights
\(b_n,q_{n,m},\mu_n\) in (DV1)–(DV3). Write \(a_{i,m}(p)\) for
the Fourier coefficient of the centered arc of width \(p_i\),
and \(\Delta_{i,m}(p)=a_{i,m}(p)-a_{i,m}(b)\).
Given a width field \(p\) and a scalar field \(0\le\alpha\le1\),
impose only \(\int\alpha(p-b)\,d\nu=0\). Consider
\[
 Q_r=\sum_{n\ge0}b_n\sum_m q_{n,m}
 \left(\sum_i\left|\mathbb E_{\mu_n}\alpha\Delta_{i,m}\right|^2+
       2 a^b_m
          \mathbb E_{\mu_n}\alpha^2\sum_i\Delta_{i,m}\right).
                                                                  \tag{HD1}
\]
The three reference coefficients equal \(a^b_m\). Formula (HD1)
is obtained by multiplying the moment probes in the exact
diagonal–variance comparison by \(\alpha\) and the local cost by
\(\alpha^2\). The radial feature follows this scaling exactly,
while the angular departure of an actual width \(b_i+\alpha(p_i-b_i)\)
is \(\Delta_{i,m}(b+\alpha(p-b))\).

In the notation \(F,C=-H\) of (DV6), write \(F_\infty,C_\infty\)
for the untruncated moment probes and cost, with no radial remainder
allowance. Then
\[
  Q_r=\|M\|^2-\int \alpha^2 C_\infty(t,p)\,d\nu,\qquad
  M=\int\alpha F_\infty(t,p)\,d\nu.
\]
At points \(p\ne b\), the strict first-harmonic diagonal loss in
(DV7) ensures \(C_\infty>0\). If a unit direction \(\theta\) satisfied
\[
 \int\sup_{p\ne b}
   \frac{(\theta\cdot F_\infty(t,p)-\xi\cdot(p-b))^2}
        {C_\infty(t,p)}\,d\nu \le1
                                                                  \tag{HD2}
\]
for a constant balance price \(\xi\), Cauchy would give
\((\theta\cdot M)^2\le\int\alpha^2 C_\infty\,d\nu\).
The price integrates to zero against \(\alpha(p-b)\).
Choosing \(\theta=M/\|M\|\) contradicts \(Q_r>0\).
Thus the full homogeneous test fails even with prices specific to
the direction. The finite bound (DV6) increases the same homogeneously
scaled gain, since it discards nonnegative angular variances and
upper bounds the radial tail. A positive homogeneous witness
also obstructs its direction-priced test whenever its quotient cost
is positive.

## Directed replay throughout the band

The checker uses 24 annuli in the survival coordinate \(e^{-t}\).
The inner widths are \((0,1/2,1/2)\) down to survival \(121/200\),
and the outer widths are \((1,0,0)\). The checker gives the list of
24 rational amplitudes and scales the outer amplitudes by a single
rational factor so that \(\int\alpha(p-b)\,d\nu=0\) exactly.
It also checks the true widths \(\tilde p=b+\alpha(p-b)\) for exact
balance and feasibility.

The two finite polar series run through degree 120 in Arb at 128 bits.
For a fixed degree the coefficient \(b_n q_{n,m}/((1-r^2)r^n)\)
is at most one by log-convexity of the gamma function. Parseval bounds
the summed squared departures by
\(\sum_i|p_i-b_i|\le4/3\), since the individual centered arcs are nested
with their references. The reference squared norm is one. Jensen and
Cauchy therefore bound the absolute degree contribution to (HD1) by
\((1-r^2)r^n(4/3+2\sqrt{4/3})<4(1-r^2)r^n\).
The homogeneous omitted tail costs at most \(4(1+r)r^{121}\).
For the ordinary width profile the sharper polar difference
tail \((1+r)r^{121}\) applies.

To verify the signs between tested correlations, regard the independently
centered arc indicators as vectors \(f_p(x)\) and \(f_b(x)\) of Gaussian
functions. Put \(A=\alpha(f_p-f_b)\) and \(B=\alpha^2(f_p-f_b)\).
Equation (HD1) is
\(\langle A,T_r A\rangle+2\langle f_b,T_r B\rangle\), by the polar
expansion of the two pairings. For the actual gain, both \(A\) and \(B\)
are replaced by \(f_{\tilde p}-f_b\). For any such pair,
the absolute second rate derivative is at most
\[
   33\bigl(\|A\|_2^2+2\|B\|_2\bigr)
              \qquad(0<r\le17/20).
\]
Indeed \(\|f_b\|_2=1\) and each Hermite multiplier derivative is
\(n(n-1)r^{n-2}<33\) for \(n\ge2\). For the latter bound maximize
\(n^2 e^{-3(n-2)/20}\), using \(\log r\le-3/20\).
The squared norms are rational sums because
\(\|1_{\mathrm{arc}(u)}-1_{\mathrm{arc}(b_i)}\|_{L^2(\mathbb S^1)}^2
=|u-b_i|\). The checker obtains absolute derivative bounds \(4/5\)
for (HD1) and \(11\) for the actual gain.

On each interval of length \(h\) the endpoint chord differs
from the actual value by at most \(Mh^2/8\) when the absolute second
derivative is bounded by \(M\). Dyadic subdivision verifies a lower
bound \(6.07\cdot10^{-8}\) for the homogeneous gain on 20 intervals,
and an upper bound \(-1.93\cdot10^{-5}\) for the true gain on 16
intervals. Each cover tiles the entire band \([197/250,17/20]\).
These are statements about the specified witness and proof relaxation.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_homogeneous_dilation.py

[Directed checker and exact witness](check_three_cell_homogeneous_dilation.py)

## Explicit radial endpoint bounds for amplitude-sensitive tests

For \(x=r^2t/(1-r^2)\ge6\), the exact diagonal gain satisfies
\[
                           g_x(p)\le \tfrac{359}{1000}|p-b|^2 .
                                                                  \tag{HD3}
\]
To prove this, split the displaced-Gaussian angle kernel at circular
distance \(d_0=1/6\) in turns. For a fixed shift of distance
\(D\le d_0\), the gain is
\(\sum_i[(D-p_i)_++(p_i-1+D)_+]\).
If exactly one small width \(u\le D\) contributes and the other
widths do not contribute, the squared deviation is at least
\((3/2)(1/3-u)^2\). The quotient
\((D-u)/((3/2)(1/3-u)^2)\) is nonincreasing on \([0,D]\) since
\(2D\le1/3\). It is bounded by \(6D\).
For two small widths \(u,v\le D\), with sum \(s\), the squared
deviation is at least \((3/2)(2/3-s)^2\).
The numerator is \(3D-2s\) on \(s\le D\) and \(2D-s\) on
\(D\le s\le2D\). Each quotient is nonincreasing on its range and
the two agree at \(D\). This gives a bound \(9D/2\).
A width larger than \(1-D\) forces both remaining widths below
\(D\). These cases include every positive gain for a short shift.

The residual kernel is supported at distances at least \(1/6\),
where its density is bounded by \(K_x(1/2)\). The Taylor formula
\(j_x''(u)=2K_x(\cos(2\pi u))\) for that residual kernel yields a
gain at most \(K_x(1/2)|p-b|^2\), with its linear term cancelling
by the width sum constraint. It remains to bound
\(6\mathbb E D1_{\{D\le1/6\}}+K_x(1/2)\).
Let \(a=\sqrt{2x}\). For \(Z_1\ge-a/2\),
\(D\le |Z_2|/(2\pi(a+Z_1))\) with independent standard normals.
Use
\((a+Z_1)^{-1}\le a^{-1}(1-Z_1/a+2Z_1^2/a^2)\)
and the nonnegative mean of the truncated \(Z_1\).
On \(Z_1<-a/2\) the truncated distance is at most \(1/6\).
The resulting bound on the coefficient is
\[
 \frac{3(1+1/x)}{\pi\sqrt{\pi x}}+\Phi(-\sqrt{x/2})
                       +e^{-x}+\sqrt{\pi x}e^{-3x/4}.
\]
It decreases on \(x\ge6\). The first term, the Mills upper bound for
the second, and the sum of the final two at \(6\) are less than
\(2567/10000\), \(514/10000\), and \(508/10000\), respectively.
This proves (HD3). For \(r\le4/5\), any balanced nonconstant profile
supported only where \(x\ge6\) is strictly excluded by the full radial
variance. This uses the radial gap \(1-r^2\ge9/25\).

The finite cost \(C=-H\) of (DV6) is positive for \(t>0,\ p
e b\) when \(197/250\le r\le4/5\), \(J\ge14\), \(N\ge1\).
Writing \(w=\min(\sqrt t,1)\), one has
\[
                              C(t,p)\ge \frac{w}{1000}|p-b|^2 .
                                                                  \tag{HD4}
\]
On \(x\le6\), retain the diagonal loss and variance diagonal from
polar degree one. Their sum is bounded below by
\[
 e^{-x}\sqrt{\pi x}\,
 \frac{\sqrt3(9\sqrt3-3\pi)}{2\pi^2}|p-b|^2 .
\]
Indeed the two terms combine to
\((\sqrt3/\pi^2)\sum_i(\sin(\pi/3)-\sin(\pi p_i))\) times
\(e^{-x}\sqrt{\pi x}\). The second-derivative remainder of the
sine at \(1/3\) is most weakly negative at width zero.
For an interpolation parameter \(s\in[0,1]\), the minimum of
\(\sin(\pi[(1-s)/3+s p_i])\) over \(p_i\in[0,1]\) occurs at \(p_i=0\).
Integrating this bound gives the exact one-width lower coefficient
\(9\sqrt3/2-3\pi/2\) before the factor \(\sqrt3/\pi^2\).
The other degrees have nonnegative total loss by (DV7).
When \(t\le1\), use \(r/\sqrt{1-r^2}>1\) and \(x\le16/9\).
When \(t\ge1,\ x\le6\), use that \(x>1\) and
\(\sqrt{x}e^{-x}\) is decreasing there.
Both bounds give a first-degree cost larger than \(0.0058w|p-b|^2\).
Since \(\epsilon_J(r)<0.00468\), (HD4) follows on \(x\le6\).
For \(x\ge6\) use (HD3) directly in (DV6).

## Bounds that retain the amplitude

At fixed \(r,J,N\), let \(m=\int F_r(t,p(t))\,d\nu\) be the actual
moment vector. For \(a=\|m\|>0\), put \(\theta=m/a\).
A fixed linear balance shift gives \(G=F_r-B(p-b)\) with
\(\int G=m\). The comparison needed in direction \(\theta\) is
\[
 \int\max_{p\in\Delta_3}
            \{2a\theta\cdot G(t,p)-C(t,p)\}\,d\nu < a^2.         \tag{HD5}
\]
The zero moment case follows directly from (HD4).
A bound at one unit direction can exclude a whole cone of moments.
If the left side in direction \(\theta_0\) is at most
\((1-\eta)a^2\) for all \(a\ge0\), for some \(0<\eta<1\), then
\(\int C\ge ((\theta_0\cdot m)_+)^2/(1-\eta)\) for every balanced
profile. This follows by testing \(a=(\theta_0\cdot m)_+/(1-\eta)\);
the price shift may depend on \(a\) because it cancels by balance.
Thus an adverse nonzero moment must satisfy
\(\theta_0\cdot m/\|m\|\le\sqrt{1-\eta}\).

One quadratic bound can retain part of the amplitude dependence
without optimizing (HD5) for every direction. For \(G\ne0\) and
\(C>0\), write \(x_0=C/(a\|G\|)\). Then for any unit \(\theta\),
\[
 \frac{2\theta\cdot G}{a}-\frac{C}{a^2}
 \le h(x_0)\frac{(\theta\cdot G)^2}{C},\qquad
 h(x_0)=
 \begin{cases}
 1 & 0\le x_0\le1,\\
 \max(0,2x_0-x_0^2)& x_0>1 .
 \end{cases}                                                     \tag{HD6}
\]
For \(u=\theta\cdot G/\|G\|\in[-1,1]\), the required scalar inequality
is \(2x_0u-x_0^2\le h(x_0)u^2\).
For \(x_0\le1\) this is a square. For \(1<x_0\le2\) the ratio on
\(0<u\le1\) is increasing and maximized at \(u=1\).
The left side is nonpositive when \(x_0\ge2\) or \(u\le0\).
The zero feature case needs only \(C\ge0\).
Thus at a specified amplitude, pointwise positive-semidefinite
upper bounds on the clipped rank-one forms
\(h(x_0) GG^{\mathsf T}/C\) can be integrated to bound (HD5).
The cutoff suppresses profiles whose cost is too large relative to
the stated moment amplitude. A directed cover of all remaining
amplitudes and directions is open.

Suppose a common clipped matrix bound \(M_a\) is available at amplitude
\(a\). Choose its top eigenspace \(P\) of some dimension \(k\)
so that \(M_a\) has norm at most \(\kappa<1\) on \(P^\perp\).
For a possible adverse \(\theta=m/a\), set \(q=\|P\theta\|\) and
\(v=P\theta/q\). Then \(q>0\) and
\[
 q^2\ge\frac{1-\kappa}{v^{\mathsf T}M_a v-\kappa}.
\]
Indeed \(1\le\theta^{\mathsf T}M_a\theta
\le q^2 v^{\mathsf T}M_a v+(1-q^2)\kappa\).
On the other hand, let \(S(\beta v)\) be a priced upper bound
on the support in (HD5) with direction \(v\), amplitude \(\beta>0\),
and no subtracted amplitude square. The actual moment must satisfy
\[
 2\beta a q-\int C\,d\nu\le S(\beta v),\qquad
 q\le\frac{a^2+S(\beta v)}{2\beta a},
                                                                  \tag{HD7}
\]
where the second bound uses \(\int C\,d\nu\le a^2\) for an adverse
profile. If these projection bounds conflict for every unit \(v\in P\),
the amplitude is excluded. Equivalently, on \(P\) define
\(L=((M_a|_P-\kappa I)/(1-\kappa))^{1/2}\).
Any adverse profile obeys \(\|L Pm/a\|\ge1\).
For \(u\in P\) of unit norm, an upper support bound in this
projected body is
\[
  \lambda+\int\max_{p\in\Delta_3}
     \left\{\frac{u^{\mathsf T}LPF}{a}
                 -\lambda \frac{C}{a^2}-\xi\cdot(p-b)\right\}d\nu,
                 \qquad \lambda\ge0.                            \tag{HD8}
\]
Here the energy constraint on adverse profiles is
\(\int C/a^2\le1\), and the balance price again cancels.
If a spherical net in \(P\) has covering angle \(\varphi\),
requiring all its support bounds to be less than \(\cos\varphi\)
excludes the projected norm of one. This confines the exact
directional support to the subspace above the spectral threshold of
the common outer bound. The matrix bound, complementary norm
and net support comparisons need directed verification.

A separate reduction uses a unit vector \(e\) and its actual scalar
moment \(s=e\cdot m\), with response \(f=e\cdot F\).
Choose an integrable function \(k_s(t)\) with integral \(s^2\)
so that \(D_s(t,p)=C(t,p)-2sf(t,p)+k_s(t)\) is positive.
For the profile with the specified scalar moment,
\[
 X_r(p)\le \|m-se\|^2-\int D_s(t,p)\,d\nu .
\]
This follows from \(\int D_s=\int C-s^2\).
A perpendicular directional price may subtract both \(\xi\cdot(p-b)\)
and \(q(f-f_s(t))\), where \(f_s\) has integral \(s\).
Both prices have zero integral on the scalar slice.
In a fixed perpendicular unit direction, Cauchy with denominator \(D_s\)
then gives the corresponding bound on \(m-se\).
This only requires a homogeneous test after one actual nonlinear
moment has been fixed. Existence of a suitable \(k_s\) and contraction
of the priced test remain to be verified across all scalar slices.
