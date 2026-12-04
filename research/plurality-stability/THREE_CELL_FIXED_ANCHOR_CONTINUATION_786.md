# One-sided continuation from the relative reserve at \(393/500\)

Let \(r_0=393/500\). The \(1/4000\) relative endpoint
reserve at \(r_0\) implies strict comparison for every
nonconstant balanced width profile throughout
\[
             r_0\le r\le r_0+1/700000.
\]
It leaves a relative reserve \(1/700000\) against the original
flat row throughout that interval. The equal-width angular
equality case and planar dimension reduction give Gaussian
optimality and uniqueness throughout the interval, and
Gaussian-to-discrete transfer gives the corresponding
asymptotic balanced low-influence voting bound.
[Endpoint reserve and dimension reduction](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)

Write \(t=|x|^2/2\), \(d_0=1-r_0^2\), and
\(\omega(t)=W_{0,r_0}(\sqrt{t/d_0})\) for the initial
singleton row. Let \(d\nu(t)=e^{-t}dt\) and
\[
     B(p)=\int\omega(t)|p(t)-(1/3,1/3,1/3)|^2\,d\nu(t).
\]
Every balanced width profile satisfies
\[
       X'_r(p)\le174\, B(p)
       \qquad(r_0\le r\le197/250).                           \tag{ASL1}
\]
The derivative keeps the physical profile \(p\) fixed.

## The quadratic transfer

Use \(X_r=-2L_r+Q_r\), where \(Q_r=\langle e,T_r e\rangle\)
and \(e_i\) is the aligned-arc indicator minus the
reference simplex sector. For \(q=169/200\), \(r\le r_1=197/250\), and \(m\ge1\),
\[
 \frac{m r^{m-1}}{q^m}
 \le \frac{1}{\exp(1) r\log(q/r)}
 \le \frac{1}{\exp(1) r_0\log(q/r_1)}.
\]
The first inequality maximizes \(x e^{-x}\) over positive \(x\).
The Hermite expansion bounds \(Q'_r\) by this constant times \(Q_q\).

The angular \(L^1\) mass of \(|e_i|\) on the circle at
radius \(\sqrt{2t}\) is \(|p_i(t)-1/3|\).
The Mehler kernel between radii \(\sqrt{2t},\sqrt{2s}\)
is at most
\[
  \frac{\exp[(2q\sqrt{ts}-q^2(t+s))/(1-q^2)]}{1-q^2}.
\]
Conjugate the resulting weighted radial operator to
Lebesgue measure in \(x=\sqrt t\), \(y=\sqrt s\).
With \(a=(1-q)/(1+q)\), \(b=q/(1-q^2)\), and
\(h(x)^2=2x e^{-a x^2}/\omega(x^2)\), its kernel is at most
\[
               \frac{h(x)h(y)}{1-q^2}\,e^{-b(x-y)^2}.
\]
The positive weight \(h\) in the symmetric Schur test gives
\[
    \frac{Q_q}{B(p)}
    \le\frac{1}{1-q^2}\sup_{x\ge0}
                 \int_0^\infty h(y)^2e^{-b(x-y)^2}\,dy .
                                                                  \tag{ASL2}
\]
Apply the same bound to each label, then sum.

On \(0\le y\le R=10\sqrt{d_0}\), the substitution
\(y=\sqrt{d_0}\,v\) cancels the leading factor \(v\) in the
core row. The checker bounds the remaining positive polynomial
from below at each left endpoint and retains the Gaussian
distance between the source and observation intervals.
On \(y\ge R\), use \(c=11/25\le\omega(y^2)\). Completing the
square gives the exterior upper bound
\[
 \frac{e^{-abx^2/(a+b)}}c
 \left[
       \frac{e^{-(a+b)(R-\mu)^2}}{a+b}
       +\mu\sqrt{\frac{\pi}{a+b}}\,
              \operatorname{erfc}(\sqrt{a+b}(R-\mu))
 \right],
 \qquad \mu=\frac{bx}{a+b}.
\]
For \(x\ge14\sqrt{d_0}\), the core is separated by at least
\(4\sqrt{d_0}\). The exterior density \(2y e^{-ay^2}/c\)
is decreasing there as a function of its integration variable
\(y\ge R\), since \(2aR^2>1\). Its value at \(R\) times
\(\sqrt{\pi/b}\) bounds the remaining exterior integral.
The resulting bound on \(Q'_r/B(p)\) is less than \(174\).

## Monotonicity of the score regret

In the angular flux notation of (SC1), set
\(A=r|x|/\sqrt{1-r^2}\). The \(A\)-derivative of the score gap
for a shift by \(v\) is
\[
           F_A(v)-\int_I\partial_\theta F_A(\theta)\,d\theta,
 \qquad F_A(\theta)=\sin\theta\,\phi(A\sin\theta)\Phi(A\cos\theta).
\]
Here \(I=[2\pi/3,2\pi/3+v]\) for outward shifts and
\(I=[2\pi/3-v,2\pi/3]\) for inward shifts.
With \(c_\theta=\cos\theta\) and \(H(w)=e^{w^2/2}\Phi(w)\),
\[
 \partial_\theta F_A(\theta)=\phi(0)e^{-A^2/2}
 \left[c_\theta H(Ac_\theta)-A\sin^2\theta\,H'(Ac_\theta)\right].
\]
Since \(H'\ge0\), this derivative is nonpositive when
\(c_\theta\le0\), which covers the entire outward interval.
Also \(F_A(v)\ge0\) on the outward range \(v\le2\pi/3\).
For inward shifts, only a subinterval of length
\((v-\pi/6)_+\) can contribute positively. On it
\(c_\theta\le1/2\), so the integrand is at most
\(\tfrac12\phi(0)e^{-3A^2/8}\).
On \(0\le v\le\pi/3\), one has \(\cos v\ge1/2\) and
\(\sin^2 v\le3/4\). Thus
\[
    F_A(v)\ge\tfrac12\phi(0)e^{-3A^2/8}\sin v
             \ge\tfrac12\phi(0)e^{-3A^2/8}(v-\pi/6)_+.
\]
The gap is therefore nondecreasing for both kinds of shift.
Integrating the gaps over the shifts shows that \(L_r\)
is nondecreasing at fixed physical profile. The derivative
exists by the Gaussian \(L^1\) translation derivative bound
on compact correlation intervals.
[Angular flux and reflected score regret (SC1–SC2)](THREE_CELL_SHARP_REFLECTED_CURVATURE.md#signed-score-curvature)

Consequently \(X'_r=Q'_r-2L'_r\le174 B(p)\). Integrating from
\(r_0\) gives \(X_r\le-(1/4000-174/700000)B=-B/700000\)
through the stated right endpoint.

[Directed slope checker](check_three_cell_anchor_slope_786.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_anchor_slope_786.py

## Conditional chord to \(197/250\)

Let \(u=\rho/\sqrt{1-\rho^2}\), \(a=u|x|\), and take the
initial physical radial row \(B_{393/500}\) at the left anchor.
The signed score curvature on \([393/500,197/250]\) satisfies
\[
  2\partial_u^2 L_\rho \le \frac{19}{25}B_{393/500}.
\]
The unchanged joint Hermite curvature bound is \(61/10\)
against the same row. The total reflected lower curvature
bound for \(X_\rho=Q_\rho-2L_\rho\) is therefore
\(-6.86 B_{393/500}\). Its full chord charge is below
\(0.000248800969190\), strictly below \(1/4000\), with surplus
above \(1.19903081014\cdot10^{-6}\).

This uses only the left anchor row, because the right
assumption is \(X_{197/250}\le0\) for the width profile.
To see the strict comparison, write the physical correlation
as a function of \(u\) and put
\(\lambda=(u-u_1)/(u_2-u_1)\). The lower curvature bound
compares \(X(u)\) to its endpoint chord with an upward error
\(6.86\,(u_2-u_1)^2\lambda(1-\lambda)B_{393/500}/2\).
The \(1/4000\) left reserve multiplied by \(1-\lambda\)
dominates this error. Thus the comparison is strict for
nonconstant profiles in the open interval. Strictness at
\(197/250\) itself requires separate endpoint evidence.

### Signed score integral

Let \(w=\pi|p_i-1/3|\). Take the inward sign \(\sigma=-1\)
if \(p_i<1/3\), and the outward sign \(\sigma=+1\) if
\(p_i>1/3\). Recall the score gap's second \(a\)-derivative
in (SC1) is
\[
 \partial_a F_a(v)-
   \int_{I_{\sigma,v}}\partial_\theta\partial_aF_a(\theta)\,d\theta.
\]
Let \(P(a)=\phi(0)^2e^{-a^2/2}\) and
\(M(a,\theta)=\phi(a\sin\theta)\Phi(a\cos\theta)\). Then
\[
\begin{aligned}
 \partial_a F_a(v)
 &=\sin v\,[P(a)\cos v-a\sin^2 v\,M(a,v)],\\
 K(a,\theta):=\partial_\theta\partial_aF_a(\theta)
 &=a\sin^2\theta\cos\theta
       (a^2\sin^2\theta-3)M(a,\theta)\\
 &\quad+P(a)(a^2\sin^4\theta+\cos^2\theta-\sin^2\theta).
\end{aligned}
\]
The first formula follows by differentiating
\(F_a(v)=\sin v\,M(a,v)\). The second follows by
differentiating the first formula with respect to the angle.
With \(v=ws\), the integrated score curvature divided by \(w^2\)
is
\[
\begin{aligned}
 J_\sigma(a,w)
 &=\int_0^1 s\,\operatorname{sinc}(ws)
   [P(a)\cos(ws)-a\sin^2(ws)M(a,ws)]\,ds\\
 &\quad-\int_0^1(1-s)\,
   K(a,2\pi/3+\sigma ws)\,ds.
\end{aligned}
\]
The second term comes from interchanging the width integration
and the spectator interval integration. The formula extends
continuously to \(w=0\). For inward widths \(w\le\pi/3\), and
for outward widths \(w\le2\pi/3\). The radial integrand for
\(2\partial_u^2 L_\rho\) for this label is
\(2\pi |x|^2 |p_i-1/3|^2J_\sigma(a,w)\).

### Directed comparison

Both signs individually satisfy
\(2\pi |x|^2J_\sigma\le(19/25)W_{0,393/500}\). The checker
preserves the whole observation interval in \(a\), uses
the original directed score bound on the core, exterior and
radial cells where it already suffices, and uses the signed
formula on the remaining cells. The signed proof covers each
width interval with exact rational subdivisions. On every
integration bin it bounds the bracketed expressions by Arb
interval evaluation, using the exact integrals of \(s\) and
\(1-s\) as positive weights. Sinc is enclosed from the
endpoints where it decreases, taking \(\operatorname{sinc}(0)=1\).
The sign of the spectator term is retained before the interval
upper bound is taken.

The replay checks 995 contiguous scaled radius cells
covering \([1/20,10]\), the core and exterior, and the same
reflected Hermite and joint angular checks as the original chord.
In 245 radius cells it uses the signed integral comparison.
Unlike a separate optimization over unsigned terms, it retains
all terms to evaluate the net signed curvature.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_reflected_chord_to_788.py

The [complete endpoint comparison](THREE_CELL_PROFILE_REFLECTED_JOIN_788.md)
verifies the right premise in its band-wide angular form.

[Reflected curvature and Hermite estimates (SC1–SC5)](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)

[Directed signed chord checker](check_three_cell_reflected_chord_to_788.py)


A second endpoint criterion compares \(X_r(p)-D(p)\) with one
fixed angular loss \(D(p)\) valid throughout the chord. The
curvature constant stays the same. The stage-66 comparison
uses this criterion on the stated small-amplitude branch.
[Band-wide angular deficit](THREE_CELL_STAGE66_CARRIED_ANGULAR_TERMINAL.md)
