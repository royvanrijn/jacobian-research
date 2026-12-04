# Energy and price obstructions for binary exterior strips

Fix \(3/4\le r<1\). Suppose a stationary scalar escaping
chart of an actual balanced planar three-cell maximizer
assigns label \(i\) to a bounded interval and label \(j\)
to its complement. Let \(k\) be the
omitted label and \(\beta\) the centered actual prices.
Then
\[
 \beta_k>S_r(T)-S_r(C_*)>0,                               \tag{BWX1}
\]
where \(T\) is the simplex and \(C_*\) is the binary
partition of the Gaussian line into its centered half-mass
interval and its complement. This excludes every such
two-wall chart omitting a nonpositive-price label,
without requiring any bound on the difference of the
other two prices. In particular the three pair types
cannot all have stationary two-wall exterior charts at
one maximizer.

## Exact centered interval and priced value

Write the bounded interval as \([m-a,m+a]\) with \(a>0\),
and \(U=T_r1_{[m-a,m+a]}\), \(\sigma=\sqrt{1-r^2}\).
Ties at both endpoints give
\(2U(m-a)-1=2U(m+a)-1=\beta_i-\beta_j\).
As a function of its conditional mean \(rx\), \(U(x)\)
is strictly decreasing with the distance to \(m\).
Thus the two tie locations have equal distances in
conditional-mean coordinates, which gives
\[
             |(r-1)m-ra|=|(r-1)m+ra|,\qquad m=0.
\]
Write \(C_a\) for the centered interval partition and put
\[
 p(a)=2\Phi(a)-1,\qquad
 \delta(a)=2\left[\Phi((1-r)a/\sigma)
                  +\Phi((1+r)a/\sigma)-1\right]-1 .
\]
Then \(\beta_i-\beta_j=\delta(a)\).
The centered price condition gives the exact priced value
\[
     \mathscr F_r(C_a)
        =\beta_k+S_r(C_a)-\delta(a)(2p(a)-1).
\]
Here the final two terms form a scalar function of
\(a\), with the price difference evaluated as the
stationary tie value for that \(a\). Differentiating
the energy along the two endpoints gives
\(\partial_a S_r(C_a)=2\delta(a)p'(a)\):
the increment in interval mass is \(p'(a)\), and
at each endpoint the smooth contrast equals \(\delta(a)\).
Therefore the derivative of the last two terms is
\(-\delta'(a)(2p(a)-1)\). Because \(\delta'(a)>0\),
it changes sign only at \(p(a)=1/2\), from positive to
negative. The maximum over all positive widths is
\(S_r(C_*)\), attained at the half-mass interval
\(a_*=\Phi^{-1}(3/4)\). The strict escaping floor gives
\(\mathscr F_r(C_a)>S_r(A)\ge S_r(T)\), proving the first
inequality of (BWX1).
[Strict translated energy floor (TD8)](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

## Directed comparison of the two fixed profiles

The stability of \(C_*\) has derivative
\[
 S'_r(C_*)=
 4[\varphi_{2,r}(a_*,a_*)-\varphi_{2,r}(a_*,-a_*)]
 =\frac{2}{\pi\sqrt{1-r^2}}\left[
     e^{-a_*^2/(1+r)}-e^{-a_*^2/(1-r)}\right].
\]
This follows by integrating the Gaussian correlation
derivative over the signed jumps. The diagonal terms are positive
and the cross terms are negative. The value at zero is \(1/2\). Thus
\[
 S_r(C_*)=\frac12+\frac2\pi\int_0^{\arcsin r}
 \left[e^{-a_*^2/(1+\sin t)}-
       e^{-a_*^2/(1-\sin t)}\right]\,dt.
\]
The integrand is increasing, so its upper sums are
directed. The [directed checker](check_three_cell_binary_two_wall_exterior.py)
bounds \(a_*\) in \([.67448,.67450]\) by directed
normal CDF comparisons, uses 256-panel upper sums and
512 correlation intervals on \([.75,.83]\), and
verifies \(S_r(T)-S_r(C_*)>1/100\) on this band.

On \([.83,.99]\) the checker verifies the strictly
positive angle derivative of \(S_r(T)-S_r(C_*)\),
where the angle is \(\arccos r\), using 2048 intervals
and the analytic simplex derivative. For \(r\ge.99\)
the binary noise sensitivity's angle derivative has
the lower bound
\[
 \frac2\pi\left[
 e^{-(.67450)^2/1.99}-e^{-100(.67448)^2}\right],
\]
whereas the simplex's angle derivative is at most
\[
           \frac3{2\pi}+
               \frac{3\sqrt{1-.99^2}}{4\pi\sqrt3}.
\]
The former is strictly larger by the directed elementary
check. Both stabilities tend to one at \(r=1\), so the
angle derivative comparison implies positive gap on
\([.83,1)\). The two tests prove the second inequality
of (BWX1) over \([.75,1)\).
[Exact simplex value and derivative (D0)–(D3)](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

## A guarded local interval

The inequality also supplies a quantitative version for
charts with a centered interval and other structure far
outside. Suppose an ordinary stationary scalar chart \(B\)
agrees on \([-R,R]\) with \(C_a\), where \(0<a<R\). The exterior can be arbitrary. Its stationary
tie at \(a\) gives
\[
 |\beta_i-\beta_j-\delta(a)|
       \le 4\overline\Phi((R-ra)/\sigma)
       \le 4\overline\Phi((1-r)R/\sigma).
\]
Indeed the source contrast changes by at most two on
the omitted tails, and the conditional normal with mean
\(ra\) leaves \([-R,R]\) with probability at most twice
the nearer tail. For the energy, the Gaussian label
difference from the binary template has mass at most
\(2\overline\Phi(R)\). By comparing labels at the two
observations and at the price term,
\[
 \mathscr F_r(B)
    \le \beta_k+S_r(C_*)+
     4(1+\operatorname{osc}\beta)\overline\Phi(R)
      +4\overline\Phi((1-r)R/\sigma).
\]
The \(\delta\) error is multiplied by \(|2p(a)-1|\le1\)
in the exact template formula. Hence on a compact
correlation band, a sufficiently wide centered binary
guard with a nonpositive omitted price violates the
escaping energy floor. Other intervals or a third label
may occur beyond the guard. Centering here refers to
the stationary chart's center. An arbitrary translate
need not retain the same winner equation, so this claim
does not apply just by centering any remote interval.

A positive omitted price must exceed the explicit gap in (BWX1).
The proof uses the stationary ties and exterior energy floor.

    .venv/bin/python -B research/plurality-stability/check_three_cell_binary_two_wall_exterior.py


## Excluding the odd three-wall fixture at all allowed prices

For \(39/50\le r<1\), no actual balanced maximizer can have
a stationary scalar escaping chart of the reflection-odd
binary type with walls \(-a,0,a\), \(a>0\). Up to
relabelling its plus label is on \((-a,0)\cup(a,\infty)\),
its minus label elsewhere, and the third label is omitted.
This rules out the explicit stationary fixture of (IE)
as an exterior chart with the actual energy floor.
It makes no assertion about asymmetric three-wall charts.
[Odd three-wall stationary fixture](THREE_CELL_ISOLATED_END_RIGIDITY.md#a-binary-stationary-strip-with-three-walls)

For such a chart the tie at zero, together with the
reflected complement symmetry, gives equal prices for
its two present labels. Thus its priced stability is
\(S_r(O_a)+\beta_k\), with \(O_a\) the odd binary strip
and \(k\) the omitted label. With \(u=a/\sigma\),
the smoothed probability of the plus phase at \(x=a\)
is
\[
 P_r(u)=\overline\Phi((1-r)u)+\overline\Phi(ru)
                          -\overline\Phi((1+r)u).
\]
Since \(P_r(0)=1/2\), \(P_r\to0\) at infinity, and
\[
 \frac{P'_r(u)}{\phi((1+r)u)}
  =(1+r)-(1-r)e^{2ru^2}-r e^{(1+2r)u^2/2},
\]
the function first strictly increases and then strictly
decreases, with just one positive root of \(P_r(u)=1/2\).
Every stationary odd chart must use that root by the
tie at \(a\). On the ordinary trial family, moving
\(\pm a\) gives
\[
                 \frac{\partial}{\partial a}S_r(O_a)
                     =-4\phi(a)(2P_r(a/\sigma)-1).
\]
In fact the plus mass decreases at the right boundary
and increases at the left, while their score contrasts
are opposites. Hence the stationary width is the
global minimum of stability in this family. Let \(O_*\)
be the fixed trial width \(a_*=\Phi^{-1}(3/4)\) from
the two-wall comparison. The stationary chart value is
at most \(S_r(O_*)+\beta_k\).

The pure-label quota estimate (VV8), together with
\(S_r(A)\ge S_r(T)\), gives
\[
             \beta_k\le B(r):=
             \frac12[1-S_r(T)-2(1-r)/3].
\]
The remaining strict gap can be checked on fixed
profiles. Put \(\theta=\arccos r\) and
\(N_O(\theta)=1-S_{\cos\theta}(O_*)\).
Price differentiation at the three walls gives
\[
 N'_O(\theta)=\frac1\pi\left[
  1+2e^{-a_*^2/(1+r)}+2e^{-a_*^2/(1-r)}
                       -4e^{-a_*^2/(2(1-r^2))}\right].
\]
Indeed the two same outer wall signs give positive
cross terms and both mixed pairs with the central
wall have opposite signs. The value at \(\rho=0\)
is \(1/2\), since the profile is balanced, so the
same displayed function integrates in \(\arcsin r\)
to give \(S_r(O_*)-1/2\).
The relevant margin is
\[
 G(r)= S_r(T)-S_r(O_*)-B(r)
    =N_O(\theta)-\frac32 N_T(\theta)+(1-r)/3 .
\]
On \([.78,.93]\), the directed checker
\(research/plurality-stability/check_three_cell_odd_binary_three_wall_exterior.py\)
encloses the fixed-profile integral with 512 panels
and verifies \(G(r)>1/1000\) on 512 correlation slabs.
Here the upper endpoint of a slab is used for
\(S_r(O_*)\) by nonnegative Hermite weights, and
the lower endpoint is used for \(S_r(T)\).
On \([.93,.99]\) the checker verifies
\(N'_O-\tfrac32 N'_T+\sin\theta/3>0\) with 1024
directed intervals. For \(r\ge.99\), use the analytic
lower bound
\[
 N'_O\ge\frac1\pi\left[
       1+2e^{-(.67450)^2/1.99}
               -4e^{-(.67448)^2/(2(1-.99^2))}\right]
\]
and the simplex upper bound from the two-wall
comparison. Their directed elementary comparison is
strict even after multiplying the simplex upper
bound by \(3/2\). Since \(G(1)=0\), this proves
\(G(r)>0\) on \([.93,1)\) as well.
Hence every such stationary odd chart has priced value
below \(S_r(T)\), contradicting the escaping floor.
This excludes the odd case even at an allowed positive
omitted price.

    .venv/bin/python -B research/plurality-stability/check_three_cell_odd_binary_three_wall_exterior.py
