# Width-lattice rigidity from the sine and angular deficits

A circular partition with one pure label or two complementary semicircles has radial antipodal average. For an arbitrary planar three-cell partition, the slack in the sine chord bounds the distance of its circular widths from these six mass vectors. The actual angular rearrangement loss then controls the error in replacing its binary slices by complementary semicircles. Together the two scalar slacks control the even nonradial Hermite mass, which has a positive lower bound at hypothetical right contacts in a range above the certified lower interval.

## Sharp one-coordinate sine envelope

For a random variable \(X\in[0,1]\) with mean \(m\) and variance \(v\), put \(a=\min(m,1-m)\). If \(a=0\) the sine expectation is zero. Otherwise set \(b=a+v/a\). The exact largest possible sine expectation under these two moment constraints is
\[
  \sup \mathbb E\sin(\pi X)
 =\begin{cases}
     a\,\sin(\pi b)/b,& b\le1/2,\\
     4[a(1-a)-v],& b\ge1/2.
   \end{cases}                                                       \tag{WL1}
\]
Reflect \(X\) first if needed so its mean is \(a\). Write \(g(x)=\sin(\pi x)/x\), extended by continuity at zero. The formula \(g(x)=\pi\int_0^1\cos(\pi u x)\,du\) shows that \(g\) is concave on \([0,1/2]\). A tangent at \(b\le1/2\) is above \(g\) on this interval. On \([1/2,1]\) it is above the tangent at \(1/2\), which is \(4(1-x)\). This latter line bounds \(g\) globally by the chord inequality \(\sin(\pi x)\le4x(1-x)\) in (FM2). Multiplying the tangent at \(b\) by \(x\) and averaging gives \(a g(b)\) because \(\mathbb E X^2=ab\). The law supported at \(0,b\), with weight \(a/b\) at \(b\), attains it.

For \(b\ge1/2\), the chord gives the stated upper bound. With \(s=\mathbb E X^2=a^2+v\), the weights \(1-3a+2s,\ 4(a-s),\ 2s-a\) at \(0,1/2,1\) are nonnegative and have the correct moments. These values also attain the chord bound.
[Earlier first-tilt sine bounds, FM2](THREE_CELL_FIRST_SINE_MOMENTS.md#two-scalar-upper-bounds)

## Quantitative chord deficit on the triangle

Let \(\Lambda=\{p\in\Delta_3:2p_i\in\mathbb Z\}\). It consists of the three vertices and the three edge midpoints. With \(d_\Lambda\) denoting Euclidean distance, one has
\[
 \sum_i\bigl[4p_i(1-p_i)-\sin(\pi p_i)\bigr]
       \ge c_\Lambda\,d_\Lambda(p)^2,\qquad
       c_\Lambda=\frac{3(4-\pi)}8.                                   \tag{WL2}
\]
For \(x\in[0,1]\), put \(s=(1-2x)^2\) and \(k(s)=\cos((\pi/2)\sqrt{s})\). Its second derivative is
\[
 k''(s)=\frac{(\pi/2)^4}{4}\int_0^1 u^2
       \frac{\sin((\pi/2)u\sqrt{s})}{(\pi/2)u\sqrt{s}}\,du .
\]
This decreases on \([0,1]\), since \(\sin z/z\) decreases on \([0,\pi/2]\). The quadratic interpolant matching \(k\) at \(0,1\) and \(k'\) at \(1\) is \(1-s-(1-\pi/4)s(1-s)\). The interpolation remainder has the sign of \(k'''(\xi)s(s-1)^2\), hence is nonpositive. This proves
\[
 4x(1-x)-\sin(\pi x)\ge (16-4\pi)x(1-x)(x-1/2)^2.
\]
The ratio of the polynomial product on the right to \(d_{\{0,1/2,1\}}(x)^2\) is at least \(3/16\). By reflection it suffices to check \(x\le1/2\). For \(x\le1/4\) the ratio is \((1-x)(1/2-x)^2/x\), a decreasing product of positive factors. For \(1/4\le x\le1/2\) the ratio is \(x(1-x)\).

To compare coordinate and simplex rounding, round \(2p_i\) to its nearest integer \(n_i\in\{0,1,2\}\). If \(\sum_i n_i=2\), this gives a point in \(2\Lambda\). Otherwise the sum is \(1\) or \(3\). If it is \(3\), some error \(n_i-2p_i\) is at least \(1/3\), and lowering that \(n_i\) by one is feasible and costs at most \(1/3\) in additional squared error. The original squared error was at least \(1/3\) by Cauchy–Schwarz. If the sum is \(1\), apply the same reasoning to a negative error and raise that integer by one. Hence \(d_\Lambda(p)^2\le2\sum_i d_{\{0,1/2,1\}}(p_i)^2\), which gives (WL2).

## Recovering the even angular mass

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\) and the normalized angle measure \(d\sigma\). Let \(p(t)\) be the actual circular widths of an ordinary partition \(f\). Write
\[
 \epsilon(t)=\frac12\min_{\ell\in\Lambda}|p(t)-\ell|_1,\qquad
 \delta_{\rm even}=\|(I-P_{\rm rad})f^+\|_2^2.
\]
Here \(f^+(x)=(f(x)+f(-x))/2\) and \(P_{\rm rad}\) is radial averaging. Let \(L_\rho(f)\ge0\) be the difference between the noise pairing of the independently centered arcs of widths \(p(t)\) and the actual stability of \(f\). Arc centers are fixed separately for each label, so that each label always uses its centered arc in the comparison. The polar integration and first-mode extraction below use the same normalization as (GAC1)–(GAC3).
[Polar angular comparison](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)

For \(B=[l,u]\subset(0,\infty)\) and \(0<\rho<1\), set \(d=1-\rho^2\) and
\[
 k_B(\rho)=\frac{2\rho l}{d^2}
                   \exp\!\left(-\frac{2\rho u}{1-\rho}\right).
\]
Then
\[
 \boxed{\quad
 \delta_{\rm even}\le
  2\nu(B^c)+8\int_B\epsilon(t)\,d\nu(t)
       +2\pi\sqrt{3L_\rho(f)/k_B(\rho)}.
 \quad}                                                               \tag{WL3}
\]
The estimate allows arbitrary angular shapes. In particular it applies when the widths approximate the lattice but their actual halves are far from semicircles.

To prove it, write \(u_i(t)=\int e^{i\theta}f_i(t,\theta)\,d\sigma\), \(a_i(t)=\sin(\pi p_i(t))/\pi\) and \(h_i(t)=a_i(t)-|u_i(t)|\). For each \(i\) the first-mode loss on a pair of radii is at least \(a_i(s)h_i(t)\) by the cap \(|u_i(s)|\le a_i(s)\). If the angular parameter is \(z=2\rho\sqrt{ts}/d\), subtract \(ze^{-z}\cos\theta\) from \(e^{z\cos\theta}\). The remainder is nondecreasing as a function of the cosine, so circular rearrangement bounds its pairing by the aligned-arc value. A constant can be added to make the remainder nonnegative. The radial coefficient of the retained first mode is bounded below on \(B^2\) by
\[
 d^{-1}ze^{-\rho^2(t+s)/d-z}\ \ge\ k_B(\rho).
\]
This proves the required lower bound on \(L_\rho(f)\) after integration of the nonnegative labelwise deficits.

At each radius choose a nearest lattice mass in the definition of \(\epsilon(t)\), using a fixed order for ties. For a vertex choose the corresponding pure circular slice. It disagrees with \(f\) on a set of angle measure \(\epsilon(t)\). For arbitrary slices with \(\epsilon(t)>1/4\), the disagreement with a fixed pure slice is at most \(1\le4\epsilon(t)\). Outside \(B\) use the same fixed pure slice.

On the remaining radii the chosen lattice mass is binary and \(\epsilon\le1/4\). Choose the smaller of the two active label indices \(i\), and denote its set of such radii by \(E_i\). Then \(1/4\le p_i(t)\le3/4\). Center an arc \(I_i(t)\) of the actual width \(p_i(t)\) at the argument of \(u_i(t)\), using direction zero if \(u_i(t)=0\). Put \(b_i(t)=\sigma(\{f_i=1\}\mathbin{\triangle} I_i(t))\). Upper-level-set selection for the cosine implies
\[
 h_i(t)\ge
 \frac{2\sin(\pi p_i(t))}{\pi}
          (1-\cos(\pi b_i(t)/2))
 \ge \frac{\sqrt2}{\pi}\,b_i(t)^2 .
\]
Indeed the smallest loss for disagreement \(b_i(t)\) is obtained by moving \(b_i(t)/2\) of the arc mass across its two endpoints to the immediately adjacent outside strips. The last inequality uses \(1-\cos(\pi x/2)\ge x^2\) for \(0\le x\le1\). On these same radii, \(a_i\ge\sqrt2/(2\pi)\). Integrating the first-mode bound on \(E_i^2\) and summing gives
\[
 L_\rho(f)\ge \frac{k_B(\rho)}{\pi^2}
        \sum_i \nu(E_i)\int_{E_i} b_i(t)^2\,d\nu(t).
\]
By Cauchy–Schwarz, \(\sum_i\int_{E_i} b_i\le\pi\sqrt{3L_\rho(f)/k_B(\rho)}\).

Make the replacement binary slice by giving the label \(i\) the semicircle concentric with \(I_i\) and the other active label its complement. Its disagreement with the actual slice is at most \(b_i+|p_i-1/2|+p_{\rm spectator}\le b_i+2\epsilon\). The chosen replacements define a measurable ordinary partition \(g\), and \(g^+\) is radial because every slice is pure or an antipodal split. Hence \(\delta_{\rm even}\le\|f-g\|_2^2=2\gamma_2(f\ne g)\) by contraction of the two orthogonal projections. Combining the disagreement bounds proves (WL3).

## A joint necessary slack at higher right contacts

Let
\[
 D_{\rm chord}=\mathbb E_{\mu_1}\sum_i
                 [4p_i(1-p_i)-\sin(\pi p_i)],\qquad
 \frac{d\mu_1}{d\nu}(t)=
 \frac{\sqrt t\exp(-\rho^2 t/d)}{\Gamma(3/2)d^{3/2}}.
\]
If \(m_B\) is a positive lower bound on this density on \(B\), then by (WL2) and Cauchy–Schwarz
\[
 8\int_B\epsilon\,d\nu
       \le 4\sqrt{3D_{\rm chord}/(c_\Lambda m_B)}.                     \tag{WL4}
\]
Thus a positive even-mass lower bound forces a strictly positive joint slack in the radial sine chord or the actual angular rearrangement. The two slacks arise in different steps of the upper comparison. This implication does not require the exact sharp marginals in (WL1).

For example, apply the joint antipodal-head bounds to the
following bands. The values in the last two columns cannot
both bound the candidate's slacks from above.

| Hypothetical right-contact band | Lower bound on \(\delta_{\rm even}\) | \(D_{\rm chord}\) | \(L_\rho(f)\) |
| --- | ---: | ---: | ---: |
| \([7601/10000,83/100]\) | \(1/128000\) | \(10^{-33}\) | \(10^{-89}\) |
| \([7601/10000,7/8]\) | \(1/30000\) | \(10^{-36}\) | \(10^{-107}\) |

For a band \([a,b]\), the verification uses
\[
 k_B(\rho)\ge 2al\exp[-2bu/(1-b)],\qquad
 m_B\ge \sqrt l \exp[-b^2 u/(1-b^2)] .
\]
Here \(\Gamma(3/2)d^{3/2}<1\). Take
\((l,u)=(2^{-22},16)\) for the first band and
\((2^{-21},14)\) for the second. The three terms of
(WL3)–(WL4) are then bounded above by \(\eta/8,\eta/4,\eta/4\)
respectively, where \(\eta\) is the corresponding lower bound.
This isolates a joint obstruction to saturation.

The same estimates give a single reserve when a proof retains
a weighted sum of the two slacks. Define
\(\alpha=4\sqrt{3/(c_\Lambda m_B)}\),
\(\beta=2\pi\sqrt{3/k_B(\rho)}\), and
\(\eta_0=\eta-2\nu(B^c)>0\).
At a contact in the indicated scope, for every \(\lambda>0\),
\[
 \lambda D_{\rm chord}+L_\rho(f)
 >\frac{\eta_0^2}{\alpha^2/\lambda+\beta^2}.                         \tag{WL5}
\]
Indeed \(\eta_0<\alpha\sqrt{D_{\rm chord}}+
\beta\sqrt{L_\rho(f)}\) and weighted Cauchy–Schwarz gives (WL5).
The reserve may only be credited against the part of the
comparison that still retains these slacks. For instance, if
\(B_i=4\mathbb E_{\mu_1}[p_i(1-p_i)]\) and
\(s_i=\mathbb E_{\mu_1}\sin(\pi p_i)\), the excess of the squared
chord cap is
\(\sum_i(B_i^2-s_i^2)\ge\sum_i(B_i-s_i)^2\ge D_{\rm chord}^2/3\).
A first gain already tightened by (WL1) can use only the residual
after that tightening.

### A width-only chord reserve through seven eighths

The directed compatible degree-two support cover (WLA5)
gives \(E=\int_0^\infty\epsilon\,d\nu>1/20000\) at any
hypothetical right contact through \(7/8\), without an assumption
on the angular loss or even part. To convert this into a
chord reserve, use weighted Cauchy–Schwarz with
\(m(t)=d\mu_1/d\nu(t)\). Since \(\epsilon\le1\) and
\(\epsilon^2\le3d_\Lambda(p)^2/4\), (WL2) gives
\[
 E\le e^{-u}+
    \sqrt{\frac{3D_{\rm chord}}{4c_\Lambda}
                \int_0^u m(t)^{-1}e^{-t}\,dt}.
\]
Let \(\chi=(7/8)^2/(1-(7/8)^2)-1=34/15\).
For \(r\le7/8\) and \(u\ge1\),
\[
 \int_0^u m(t)^{-1}e^{-t}\,dt
 \le 2e^\chi+\frac{e^{\chi u}}{\chi}.
\]
Here \(\Gamma(3/2)(1-r^2)^{3/2}<1\), and the displayed
bound integrates \(t^{-1/2}e^{\chi t}\) on \([0,1]\) and
uses \(t^{-1/2}\le1\) on \([1,u]\).
With \(u=11\), the directed lower bound is
\[
                 D_{\rm chord}>10^{-20}.                         \tag{WL6}
\]
The bound uses the widths of actual assignments via (WLA5).
It applies only to candidates with the right-contact
slope and value.
[Compatible degree-two width reserve](THREE_CELL_WIDTH_LATTICE_LOCAL_ANGULAR.md)

## Direct ellipsoid price for the chord slack

A chord bound can also use the current modal data without first
separating their conditional raw moments. Suppose \(p^0=p_*+A\varphi v\)
and \(\int W|p-p^0|^2dn\le A^2H^2\).
Use \(w=d\mu_1/dn\). Completing the square gives, for any
\(\lambda\ge0\),
\[
\begin{split}
 \frac{D_{\rm chord}}{c_\Lambda}
 \ \ge\ &-\lambda A^2H^2\\
 &+\int \min_{\ell\in\Lambda}
 \left[\frac{\lambda Ww}{w+\lambda W}|p^0-\ell|^2
 +(w+\lambda W)\operatorname{dist}\left(
             \frac{w\ell+\lambda Wp^0}{w+\lambda W},\Delta_3\right)^2
 \right]dn .
\end{split}                                                        \tag{WL7}
\]
Terms with \(w+\lambda W=0\) are zero. At each radius, (WL2) bounds
the chord by \(c_\Lambda \min_\ell |p-\ell|^2\). Add the
nonpositive residual-budget term to the resulting lower bound,
then minimize \(w|p-\ell|^2+\lambda W|p-p^0|^2\) over the
same label triangle for each of the six lattice points. This
proves (WL6). It uses the spherical residual budget when only that
budget is available. If retaining the signed full ellipsoid in
(SE1), the analogous local upper support for a negative lattice
distance term uses the same six triangle projections with the
finite positive ellipsoid terms kept in the common feature vector.
Neither support test alone covers the surviving modal regions.

[Joint antipodal head bound](THREE_CELL_ANTIPODAL_JOINT_HEAD.md)
· [Directed scalar check](check_three_cell_width_lattice_parity.py)
· [Signed compatible ellipsoid](THREE_CELL_SIGNED_COMPATIBLE_ELLIPSOID.md)
