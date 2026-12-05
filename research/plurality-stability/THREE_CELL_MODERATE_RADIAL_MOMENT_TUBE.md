# A moderate radial-moment neighborhood at correlation .95

Use the physical AP7 probe \(\varphi\) at \(r=19/20\).
Let \(p^*\) be the fixed balanced symmetric profile in the input,
with \(p_1^*=p_2^*\), and let \(D_i(t)\) be its fixed rational
step weights. The 48 panels have equal \(d\nu(t)=e^{-t}dt\) mass.
For an arbitrary balanced width profile put
\[
 \beta_3=\int\varphi(t)(p_3(t)-1/3)\,d\nu(t),\qquad
 V=\sum_i\int D_i(t)|p_i(t)-p_i^*(t)|^2\,d\nu(t).
\]
Throughout the correlation interval \([.94998,.95002]\),
the following bounds hold for any actual partition with those
widths, and for the independently centered-arc envelope itself.

| Spectator probe bound | Quadratic radial moment bound | Stability deficit greater than |
| ---: | ---: | ---: |
| \(\beta_3\le-.094\) | \(V\le.006\) | .00049 |
| \(\beta_3\le-.096\) | \(V\le.007\) | .00012 |

The same conclusions hold with a simultaneous relabeling of
the widths and reference. The probe is fixed at \(19/20\) even
when the correlation varies. The width profile can oscillate
arbitrarily on all panels. The two conditions impose no
pointwise width constraints or additional probe windows.
The reference has \(\beta_3\) between \(-.0981\) and \(-.0979\).

## A global quadratic remainder at a reference pair

For the unnormalized angular kernel \(k(\theta)\) at two
fixed radii, use the primitive \(F''(s)=k(\pi s)\).
The arc pairing is \([F(p+q)-F(p-q)]/2\).
At a fixed \(s_0\in[0,2]\) put \(m_0=\min(s_0,2-s_0)\).
The full convex remainder obeys
\[
 F(s)-F(s_0)-F'(s_0)(s-s_0)
 \le (s-s_0)^2 C_k(m_0),\qquad
 C_k(m)=\int_0^1 v k(\pi m v)\,dv,\quad 0\le s\le2 .
 \tag{MT1}
\]
Indeed the distance of \((1-u)s_0+u s\) to \(2\mathbb Z\)
is at least \((1-u)m_0\). Since the kernel decreases with
distance, the Taylor integral is bounded by the remainder
for the endpoint \(0\) or \(2\) nearer \(s_0\). Those endpoints
give equality in (MT1).

The \(-F(p-q)\) term is concave, so its tangent gives an
upper bound without a positive remainder. For
\(e_i=p_i-p_i^*\), the \(F(p+q)\) term contributes
at most \(C_k(m_0)(e_i(t)+e_i(s))^2/2\) on the radial pair.
Using \((e_i(t)+e_i(s))^2\le2e_i(t)^2+2e_i(s)^2\),
it suffices to bound the row \(2\int C_k(m_0)\,d\nu(s)\)
by \(D_i(t)\).

For this row bound put \(x=\sqrt t,\ y=\sqrt s\),
\(d=1-r^2,\ q=2r/d,\ a=qxy\), and
\(W=d^{-1}e^{-r^2(t+s)/d}\). In this proof the kernel is
\(k(\theta)=We^{a\cos\theta}\). Define
\[
 m_i(t)=\min\left(p_i^*(t)+\inf_s p_i^*(s),
                 2-p_i^*(t)-\sup_s p_i^*(s)\right)
       \le m_0 .
\]
First \(2C_k\le We^a\), whose radial row is at most \(1+Bx\)
with \(B=2r\sqrt{\pi/d}\). Indeed
\(We^a\,d\nu(s)=(2y/d)e^{-(y-rx)^2/d}\,dy\).
If \(m_i>0\), the inequality
\(1-\cos(\pi m_i v)\ge(1-\cos(\pi m_i))v^2\)
follows from concavity of sine on \([0,\pi/2]\).
It gives \(2C_k\le We^a/[a(1-\cos(\pi m_i))]\).
Integrating in \(y\) then bounds the row by \(A_i/x\), where
\(A_i=2\sqrt\pi/[q\sqrt d(1-\cos(\pi m_i))]\).
The verifier bounds the maximum of
\(\min(1+Bx,A_i/x)\) over each cell by its left or right
endpoint bound and its global peak. When \(m_i=0\), the
first bound suffices. This proves that the stored \(D_i(t)\)
are valid for all radii.

## The spectator pressure

Let \(g_i(t)\) be the exact width derivative of the
centered-arc stability at \(p^*\). From (MT1) and the row
bounds,
\[
 S_r^{\rm arc}(p)-S_r^{\rm arc}(p^*)\le V+\sum_i\int g_i e_i\,d\nu
\]
at the anchor rate. Since \(g_1=g_2\) and \(\sum_i e_i=0\),
only the pressure \(g_3-g_1\) acts. Set
\[
 R=g_3-g_1-\xi-\lambda\varphi,\qquad
  \xi=-1/400,\quad \lambda=21/50 .
\]
On panels with \(p_3^*=0\), replace \(R\) by \(R_+\);
there \(e_3\ge0\). Leave \(R\) unchanged elsewhere.
Call the resulting function \(\widetilde R\).
The volume price cancels by balance. Also
\(D_1=D_2\) and
\(\sum_i D_i e_i^2\ge(D_3+D_1/2)e_3^2\).
Hence
\[
 S_r^{\rm arc}(p)-S_r(T)
 \le X_r(p^*)+\lambda(\beta_3-\beta_3^*)+V
      +\sqrt V\,\left(\int\frac{|\widetilde R|^2}{D_3+D_1/2}
                                              \,d\nu\right)^{1/2}.
 \tag{MT2}
\]

The verifier bounds the pressure norm by \(.033\).
For its exact head, use degree \(n\) radial gamma masses,
angular cosine coefficients of \(\cos^n\theta\), and the
derivative \(\cos(m\pi p_i^*)\) of each arc coefficient
\(\sin(m\pi p_i^*)/(m\pi)\). The degree-zero angular
coefficient is the width itself. At each panel the resulting
pressure head is \(e^{-\kappa t}\) times a polynomial in
\(\sqrt t\), minus the volume and probe prices, where
\(\kappa=r^2/d\).
Its squared integral off the saturated core uses the three
exact polynomial moments with exponents
\(1+2\kappa,1+\kappa,1\). The positive part on the saturated
core is evaluated by directed interval integration.

For the score tail, write \(h_n(t)\) for the nonnegative
radial row weight of \(\cos^n\theta\) in the polar power series,
so that \(\sum_n h_n(t)\) is the zero-angle row and
\(\int h_n\,d\nu=b_n=d(2r)^n\Gamma(1+n/2)^2/n!\).
The full derivative difference has absolute value at most
two: each \(g_i\) is twice the smoothed indicator of the
reference arc evaluated at its boundary. The head difference
has absolute value at most \(4(1+B\sqrt t)\), since the
cosine coefficients in each positive power sum to one.
The tail difference is bounded pointwise by
\(4\sum_{n>N}h_n(t)\). Combining the last three bounds and
taking the gamma mean of \(\sqrt t\) gives the squared
\(L^2\) tail upper
\[
 4\sum_{n>N} b_n
     \left(6+4B\sqrt{d(1+n/2)}\right).
\]
The replay uses \(N=460\), then the two geometric parity
tails with common ratio
\(r^2(1+1/(N+2))^2\).
The pressure weights in (MT2) are at least one, and clipping
is \(1\)-Lipschitz, so this tail bound also applies to the
clipped weighted pressure norm. The reference gain is
less than \(-.01097\) by the directed polar comparison.

For a fixed balanced width profile, each of the aligned
and simplex stabilities has a nonnegative Hermite series
of mass \(2/3\) beyond its constant term. On \(r\le u<1\)
their derivative difference in magnitude is at most
\(2/[3(1-u)]\), since \(n u^{n-1}\le\sum_{j=0}^{n-1}u^j\).
Applying this transport estimate to (MT2) proves the stated
closed band. This gives a continuum exclusion of the
specified radial-moment neighborhoods. A global cover of
the remaining projected profiles requires further constraints.

[Directed checker](check_three_cell_moderate_radial_moment_tube.py)
· [Finite input](three_cell_moderate_radial_moment_tube.json)
· [Physical probe (AP7)](THREE_CELL_SHARP_ALIGNED_PAIR.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_moderate_radial_moment_tube.py
