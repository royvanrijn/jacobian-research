# Signed binary contrast on the entire D900 corner triangle

Write \(\phi\) for the fixed physical D900 probe. For a balanced measurable radial width profile \(p\), use the same label order in
\[
  \int\phi p\,d\nu=(x,y-x,-y),\qquad d\nu(t)=e^{-t}dt.
\]
At \(r=.920\), the independently aligned-arc gain is strictly less than \(-.00283\) for every profile with
\[
  y\ge .205665625,\qquad 2x-y\ge .339946875.
\]
In particular every vertex of the [D900 far-corner triangle](THREE_CELL_D900_JOINT_MOMENT_0920.md) satisfies both conditions. On this entire triangle, the deficit is greater than \(.002045\) throughout \([.892,.920]\). This covers the full range of the second probe in that triangle and allows arbitrary measurable widths. Retaining the exact Fourier coefficients of the fragmented complement and the signed kernel residuals gives a deficit greater than \(.00038\) on the same triangle throughout \([.892,.970]\).

## The exact binary first harmonic

Use the binary contrast construction with aligned width-\(p_3\) arcs \(f_3\) and fixed antipodal centers for the arcs \(f_1,f_2\). The latter two arcs are disjoint at every radius. For \(H=f_1-f_2\) it gives
\[
 S_r^{\rm arc}(p)\le \frac16+\frac32 S_r(f_3)+\frac12 S_r(H).
\]
Choose a balanced annulus \(E=\{a\le t<b\}\) with \(e^{-b}=1/2000\) and \(e^{-a}=1/3+1/2000\). Put \(g=f_3-1_E\), \(s=1-2\,1_E\), \(e=|p_3-1_E|\), \(w=1-p_3\), and \(v=p_1-p_2\). Then \(w=1_{E^c}-se\) and \(|v|\le w\). The spectral costs of \(g,H\) use the row notation of the [binary cap](THREE_CELL_D900_BINARY_CAP.md). For \(H\), keep the actual contrast \(v\) in its first-frequency mass, counting both signs:
\[
\begin{aligned}
 \frac{2}{\pi^2}[\sin(\pi p_1)+\sin(\pi p_2)]^2
   &=\frac8{\pi^2}\sin^2(\pi w/2)\cos^2(\pi v/2),\\
 {\cal H}(t,w,v)&=V_{H,2}w+
       \frac8{\pi^2}(V_{H,1}-V_{H,2})\sin^2(\pi w/2)\cos^2(\pi v/2).
\end{aligned}
\]
The cost \({\cal G}(t,e)\) of the spectator defect is unchanged. The Gram bounds are taken in angular frequencies \(1\), \(0,2\), \(0\), \(1\), \(2\) for the five rows respectively. Frequency \(2\) dominates all greater frequencies by the positive angular Mehler kernel comparison in the binary cap proof. Both scalar zero-frequency inputs have ordinary mean zero. The omitted radial spectral tails of \(H\) and \(g\) are bounded by \(r^{2N+1}\) times their squared norms, with \(N=58\).

Set \(U=T_r1_E\), \(y_E=-\int\phi 1_E\,d\nu\), \(L=.205665625\), and \(V=.339946875\). Ordinary balance gives \(\int se\,d\nu=\int v\,d\nu=0\). For any \(\lambda,\xi\ge0\), \(\mu,\eta\in\mathbb R\), use the moment constraints \(\int s\phi e=y_E-y\) and \(\int\phi v=2x-y\) to obtain the upper bound
\[
\begin{split}
 \frac16+\frac32 S_r(1_E)-S_r(T)+\frac12\int {\cal H}(t,1_{E^c},0)d\nu
     +r^{2N+1}/3+\lambda(y_E-L)-\xi V\\
 +\int \max_{\substack{0\le e\le1,\ |v|\le w\\w=1_{E^c}-se}}
 \left\{s[3(U-U(a))-\lambda(\phi-\phi(a))+\mu]e
       +[\xi(\phi-\phi(a))+\eta]v
       +\frac32[{\cal G}(t,e)+r^{2N+1}e]
       +\frac12[{\cal H}(t,w,v)-{\cal H}(t,1_{E^c},0)]\right\}d\nu .
\end{split}
\]
The reference annulus changes the radial score and moment reference. The contrast price enforces the other two labels' first probe moment on the same triangle of widths. No second radial probe enters this bound.

## Directed support and interval join

For fixed \(t,e\) the inner maximization in \(v\) reduces to \(\max_{0\le v\le w} c v-B\sin^2(\pi v/2)\) with \(c,B\ge0\). The endpoints and the smaller stationary point \(\pi^{-1}\arcsin(2c/(\pi B))\) when admissible exhaust the maximum. To enclose the subsequent width maximum, put \(v=\alpha w\) with \(|\alpha|\le1\) and interpolate in \(e\) for each fixed \(\alpha\). In the product of \(\sin^2(\pi w/2)\) and \(\cos^2(\pi\alpha w/2)\), the absolute second derivative in \(e\) is at most \(3\pi^2/2\), by the product rule and \(|w'|=1\). This allows directed linear secants on the whole scalar width interval.

On each radial interval the widths use the same constraints and step weights. The only varying functions in the pressure are \(U,\phi\). A convex upper bound in the price coefficients is integrated along their linear interpolants, with the secant errors of these two functions added. For the survival score of a single radial threshold \(a\), write \(K=r^2/(1-r^2)\), \(q=a/(1-r^2)\), and let \(P\) be a Poisson variable of mean \(Kt\). The score is \(\mathbb E[\Pr(\operatorname{Pois}(q)\le P)]\), with second derivative \(K^2\mathbb E[\pi_{P+2}(q)-\pi_{P+1}(q)]\) for Poisson masses \(\pi_j\). The annular score is the difference of two survival scores. We bound each second derivative by the directly enclosed largest Poisson mass difference, with a decreasing Poisson tail after the checked degree. The polynomial price uses its exact derivative. The exterior \(t\ge36\) is bounded by the step-weight maxima, bounded scores and Cauchy–Schwarz for the polynomial in \(L^2(\nu)\). The integrated price tail is below \(6.08\cdot10^{-8}\).

The directed upper bound at .920 is below \(-.00283921\). At .892 the existing packet gives a deficit of at least \(.00278\) on the same triangle. On fixed profiles the aligned-arc stability is convex in \(r\), and the [simplex curvature bound](THREE_CELL_D900_JOINT_MOMENT_0920.md#the-same-profile-interval-join) gives \(S_r''(T)<7.5\). The deficit is therefore bounded below by the chord of its two endpoint bounds minus \(7.5(.920-.892)^2/8\), giving the stated uniform reserve.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_annulus.py --full-left

[Directed replay](check_three_cell_d900_binary_annulus.py) · [Exact input](three_cell_d900_binary_annulus.json)

## Bounded look-ahead

At .920, sampled refits for this method with the spectator width alone gave positive upper prices. Retaining \(v\) lowered the sampled upper price below zero in the full triangle with the small exterior complement \(e^{-b}=1/2000\). The enclosure above verifies that the improvement survives continuous width and radial support, directed Gram tests and the infinite tails.

At .950, three bounded sampled refits with 82 Laguerre degrees and 170 iterations ended with positive prices from \(+.00567\) to \(+.01781\). The whole triangle had the highest of these prices. These runs stopped at their iteration limit. They supply neither a directed exclusion nor a positive trial for the actual aligned objective. Their spectral truncation scale is below \(.00022\), smaller than the sampled failures. The full aligned relaxation has a separate verified positive witness at .9613. [Aligned objective and angular repairs](THREE_CELL_HIGH_ALIGNED_HERMITE.md#d900-exterior-comparison-at-920)


## The exact fragmented complement through .950

The union of the two antipodal arcs is an ordinary binary subset
on every circle. Write \(B=1-f_1-f_2\) for its complement and
\(g_B=B-1_E\). Ordinary balance gives \(\int B\,d\gamma=1/3\).
The separate label pairings give the exact identity
\[
 S_r^{\rm arc}(p)
 =\tfrac16+\tfrac32 S_r(1_E)
   +3\int se\,U\,d\nu+S_r(g)+\tfrac12 S_r(g_B)+\tfrac12 S_r(H).
 \tag{BA1}
\]
Indeed \(S_r(f_1)+S_r(f_2)=
\tfrac12[S_r(H)+S_r(1-B)]\) and \(S_r(1-B)=\tfrac13+S_r(B)\).
The two defect functions \(g\) and \(g_B\) have the same radial
projection \(se\) and the same conditional squared norm \(e\).
The contrast \(H\) has radial projection \(v=p_1-p_2\) and
conditional squared norm \(w=1-p_3\). All three functions have
ordinary Gaussian mean zero.

Let \(a_i=\sin(m\pi p_i)/(m\pi)\) at a nonzero frequency \(m\).
The combined contributions of the two signs to the squared norm
of \(H\) are \(2(a_1-(-1)^m a_2)^2\). The corresponding
contributions of \(g\) and \(g_B\) are \(2a_3^2\) and
\(2(a_1+(-1)^m a_2)^2\). These identities follow from the
antipodal centers and hold at each radius for the same three
widths. Choose \(M=7\). For the contrast, the piecewise constant
rows \(h_m\) majorize the energy in mode \(m\), with \(h_M\)
used for every \(m\ge M\). For both defects use the same second
family \(g_m\) of rows. The [binary spectral check](THREE_CELL_D900_BINARY_CAP.md#directed-spectral-and-price-checks)
verifies the mode \(m\) reciprocal-weight Gram at each
\(0\le m\le M\) and adds the common omitted radial tail
\(q=r^{2N+1}\) to each row. Here \(N=82\).
Pointwise domination of \(I_m\) by \(I_M\) handles
\(m\ge M\) by applying the mode \(M\) estimate to the absolute
value of the radial input.

By Parseval the total quadratic cost in (BA1) is bounded by the
integral of
\[
\begin{aligned}
 P_E(p)={}&\tfrac12(h_M+q)w+\tfrac32(g_M+q)e\\
 &+\tfrac12(h_0-h_M)v^2+\tfrac32(g_0-g_M)e^2\\
 &+\sum_{m=1}^{M-1}
 \left[(h_m-h_M)(a_1-(-1)^m a_2)^2+
 (g_m-g_M)\bigl(2a_3^2+(a_1+(-1)^m a_2)^2\bigr)\right].
\end{aligned}
\tag{BA2}
\]
The cost uses the exact low Fourier masses of the split
complement and retains the signs of both row differences.

For the price multipliers \(\lambda,\xi\ge0\), \(\mu,\eta\in\mathbb R\),
the resulting upper price on the old moment rectangle
\(y\ge L=.205665625,\ 2x-y\ge V=.339946875\) is
\[
\begin{aligned}
 &\tfrac16+\tfrac32 S_r(1_E)-S_r(T)
    +\lambda(y_E-L)-\xi V\\
 &\quad+\int\max_{p\in\Delta_3}
    \left\{P_E(p)+[3(U-U(a))-\lambda\phi+\mu]se
                      +(\xi\phi+\eta)v\right\}\,d\nu .
\end{aligned}
\tag{BA3}
\]
The same price for an arbitrary moment subtracts
\(\lambda(y-L)+\xi((2x-y)-V)\) from this upper bound. The
reference mass and both balance identities are exact.

The checker evaluates the full sum-preserving triangular
width grid. The cost apart from its affine terms has Hessian
norm bounded by
\[
  2|h_0-h_M|+3|g_0-g_M|
  +\sum_{m=1}^{M-1}\bigl(8|h_m-h_M|+12|g_m-g_M|\bigr).
\]
For \(A=a_1\pm a_2\) one has \(|A|\le2/(m\pi)\),
\(|\nabla A|^2\le2\) and \(\|D^2 A\|\le m\pi\).
The second derivative of \(2a_3^2\) has absolute value at
most four. These estimates give the stated bound. Every point
of the width triangle is a mean of mesh points with sum one and
each coordinate taking its two adjacent grid values. The sum of
the three coordinate variances is at most \(3/(4J^2)\), where
\(J=140\). Taylor expansion at the mean gives the width error.
The radial secants, score derivative bounds and explicit tail
use the construction above. All inversions and supports are
verified in directed arithmetic.

The .950 upper price in (BA3) is below \(-.00275368\).
For \(r\in[.920,.950]\), the derivative of the simplex formula
gives \(S_r''(T)<16\). With \(A=\arccos(-r)\) and
\(B=\arccos(r/2)\), bound \(A\le\pi-\sqrt{2(1-r)}\) and
\(B\le\pi/2\), and discard the nonpositive term \(-B'^2\).
The exact rational calculation uses lower bounds .312 for
\(\sqrt{1-r^2}\), .316 for \(\sqrt{2(1-r)}\) and .879 for
\(\sqrt{1-r^2/4}\). Thus the same-profile chord pays at most
\(16(.950-.920)^2/8=.0018\).
The verified endpoint reserves .00283 and .00275 give the
deficit greater than .00095 throughout \([.920,.950]\).
Combining with the .892–.920 join proves this lower bound on
the entire far triangle for \([.892,.950]\), with the second
radial probe unrestricted.

The two endpoint certificates also apply to any width profile
satisfying both affine inequalities
\[
  \lambda_j(y-L)+\xi_j((2x-y)-V)\ \ge\ -.0008,
    \qquad j\in\{.920,.950\},
\]
using the stored endpoint prices. On this intersection the
deficit exceeds .00015 throughout \([.920,.950]\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_annulus_0950.py --full-left

[Directed comparison and chord](check_three_cell_d900_binary_annulus_0950.py)
· [Exact .950 input](three_cell_d900_binary_annulus_0950.json)

The floating-point comparison with the same three width variables
and the split complement yielded upper prices \(+.01297\),
\(+.00628\), \(-.00161\), and \(-.00448\) when the tail starts
at \(M=2,3,5,7\), respectively. The directed margin uses \(M=7\).
The analogous bounded fits at .970 and .975 gave positive
sampled upper prices \(+.01515\) and \(+.02055\), respectively.
The fits stopped at their iteration limits. The positive values
leave the price bound unresolved and do not supply a positive
aligned objective.


## Signed residuals on the same three binary functions

Let \(K_m^{(N)}\) be the finite radial Hermite operator in angular
mode \(m\). Write \(V_m\) for the corresponding stored step weight
from (BA2), with no tail addition. On mean-zero inputs at \(m=0\),
and all inputs at \(m\ge1\), the directed Gram test gives
\[
  C_m=V_m-K_m^{(N)}\succeq 0 .
\]
At \(m=0\), this denotes the compression of the operator to the
mean-zero subspace. Let \(\psi\) be any fixed real test function
in the relevant space. Retaining the square at \(\psi\) gives
\[
 S_{r,m}(f)
 \le \int(V_m+q)|f|^2\,d\nu
       +\langle\psi,C_m\psi\rangle-2\langle C_m\psi,f\rangle .
 \tag{BA4}
\]
The term \(q\) covers the entire omitted radial energy. The signed
correction uses the finite operator and incurs no further
spectral tail. Each test applies to a coefficient of one of
\(H,g,g_B\) in (BA1). Their linear corrections are evaluated on a
single width triangle. At mode zero the tests have their ordinary
Gaussian means subtracted, and the output \(V_0\psi\) also has its
ordinary mean subtracted in the linear price. The latter is
permitted by balance and keeps the pointwise price in the
centering used to fit its two free multipliers.

At .970 use \(N=125\) and a separate dyadic test for each of the
two mode-zero coefficients and the fifteen nonzero coefficients
through mode five. For each of the latter modes use the three
real responses \(a_1-(-1)^m a_2,\ a_3,\ -a_1-(-1)^m a_2\).
Their energy multiplicities in (BA1) are \(1,2,1\).
The contrast and common defect at mode zero have multiplicities
\(1/2,3/2\). The replay evaluates the fixed costs and the
normalized Laguerre coefficients by incomplete Gamma primitives
on the stored radial steps.

In the coordinate \(u=\sqrt t\), every retained Laguerre score
is a polynomial. The radial interpolation uses interval
enclosures of its second derivative and exact masses and
first moments of \(2u e^{-u^2}\,du\). The derivative bound for
\(U(t)\) follows from the same Poisson formula as its second
derivative. For \(U(u^2)\), use
\[
 |(U(u^2))''|\le 4u^2\sup|U''(t)|+2\sup|U'(t)|.
\]
The width grid has denominator 200. Its quadratic error uses
the Hessian bound for (BA2) and the upper bounds \(m\pi\) for
the norms of the Hessians of the sine responses
\(\sin(m\pi p_i)/(m\pi)\) and their separated two-label sums.
The lattice pressure is evaluated using dyadic coefficients
and a directed error for their products. The explicit radial
tail uses Cauchy–Schwarz and the \(L^2(\nu)\) contraction of
each finite Hermite operator.

The .970 price on the original halfspace intersection is below
\(-.00075981\). The simplex second derivative is less than
34 on \([.950,.970]\) by the same elementary arccosine bound.
For the interval proof evaluate
\[
 S_r(T)-(1-v)[S_{.950}(T)-.00275]
          -v[S_{.970}(T)-.00075],
 \qquad v=\frac{r-.950}{.020}.
\]
It lower bounds the deficit by convexity of the aligned
stability for each fixed profile. The checker uses 32
adjacent chords for this explicit scalar expression and deducts
\(34(.020/32)^2/8\) in each interval. Its minimum is greater
than .00038. This joins the complete triangle proof through
.970 while retaining the same physical radial probe and every
profile throughout.

A matched numerical comparison at .970 gave \(+.01515\) for
the unsigned weight fit and \(-.00458\) after fitting the
signed residuals. The directed price pays for the actual
radial steps and continuum width and radial support. At .975,
a higher-mode signed fit gave a positive sampled upper near
\(+.00017\), so that test leaves the bound unresolved. These
computations do not address the other radial moment regions.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_annulus_0970.py --full-left

[Directed signed comparison and all three joins](check_three_cell_d900_binary_annulus_0970.py)
· [Exact .970 input](three_cell_d900_binary_annulus_0970.json.xz)


## A larger shared moment region through .970

Write \(L=.205665625\), \(V=.339946875\), and \(v=2x-y\) for
the ordinary first D900 head. The price bound (BA3) and its signed
version at rate \(q\) bound the aligned-arc gain for an arbitrary
balanced width law by
\[
  -d_q-\lambda_q(y-L)-\xi_q(v-V),
\]
where \(d_q\) is the replayed reserve at the old thresholds. In
particular, the two moment terms may offset each other. The new
comparison retains all width laws satisfying the following three
inequalities on one common \((y,v)\):
\[
        \lambda_q(y-L)+\xi_q(v-V)\ge-\delta_q,
                 \qquad q\in\{.920,.950,.970\}.
\]
The replay uses the exact rational prices in the input. The table
gives rounded prices and exact reserves.

| \(q\) | \(\lambda_q\) | \(\xi_q\) | \(d_q\) | \(\delta_q\) |
| --- | ---: | ---: | ---: | ---: |
| .920 | 4.556112 | .336708 | .0225 | .017 |
| .950 | 4.489939 | .302088 | .0194 | .0158 |
| .970 | 3.505400 | .252719 | .0040 | .0032 |

With the residual test \(\psi\) fixed, the row-dependent part
of (BA4), apart from the tail, is
\[
  \langle V_m(f-\psi),f-\psi\rangle+
                   2\langle K_m^{(N)}\psi,f\rangle
                    -\langle K_m^{(N)}\psi,\psi\rangle .
\]
Thus the same width law can be used to refit the step rows against
the signed residual. For fixed tests the price with pointwise
width supports is convex in the row values and the ordinary
moment multipliers. The exact feasibility condition on a row
is affine in operator order. In the numerical fit, scaling each
row by its largest reciprocal Gram eigenvalue proposes a feasible
shape. The replay verifies the final rounded rows directly.

The same formulation also has a jointly convex version with the
linear correction as the variable. For \(C\succeq0\) and a fixed
candidate linear correction \(s\), use the offset
\[
 \sup_z \{2\langle s,z\rangle-\langle z,Cz\rangle\}.
\]
This is jointly convex in \(s,C\), including where it is infinite.
For \(s=C\psi\) it equals \(\langle\psi,C\psi\rangle\).
The current certificates store \(\psi\) and use (BA4).

For width interpolation, only a lower Hessian bound is needed.
If \(A=a_1\pm a_2\), the two terms in \(D^2(A^2)\) give
\(-4I\preceq D^2(A^2)\preceq8I\). The lower and upper scalar
bounds for \(D^2(2a_3^2)\) are \(-4,4\). Apply the appropriate
side to each signed difference in (BA2). Under dependent rounding
with denominator \(J\), the three fractional parts of \(Jp_i\)
sum to an integer \(k\in\{0,1,2\}\). Their variance sum is at most
\(k-k^2/3\le2/3\), so the interpolation error uses the sharper
factor \(1/(3J^2)\) times the lower-curvature allowance.

The three endpoint deficits after the guard charges are .0055,
.0036 and .0008. At .892, the unrestricted
[inner](THREE_CELL_D900_PARTIAL_INNER_0892.md) and
[exterior](THREE_CELL_D900_EXTERIOR_0892.md) comparisons supply
a zero lower bound for the deficit over all widths. The first
chord gives a deficit of at least
\[
 .0025\frac{r-.892}{.920-.892}
\]
on \([.892,.920]\) in the shared region. At the left endpoint
the existing comparison is strict since constant widths fail the
guards. The same-profile simplex-value chords on the next two
intervals give deficits greater than .0005 throughout
\([.920,.970]\). The second radial probe remains unrestricted.

The extension is attained by an ordinary balanced radial
partition. In the uniform survival coordinate \(u=e^{-t}\), use
label 1 on \([2/3,1]\), label 3 on \([17/200,17/200+1/3]\), and
label 2 elsewhere. The exact Laguerre integrals give
\(x\in(.30739,.30740)\), \(y\in(.19964,.19965)\), and strict
slack in all three price guards. Its \(y\) lies below the old
threshold \(L\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_annulus_wider_band.py

[Directed endpoints and joins](check_three_cell_d900_binary_annulus_wider_band.py)
· [Exact width-price inputs](three_cell_d900_binary_annulus_wider_band.json.xz)


### A fourth price through .975

Add the .975 inequality with \(\lambda_{.975}\approx3.303761\),
\(\xi_{.975}\approx .225252\), and \(\delta_{.975}=.00010\).
Refitting the step rows against the actual signed residual gives
a gain upper below \(-.00031236\) at the unrelaxed
moment thresholds. The replay verifies every finite Hermite
Gram used in the debit, including modes nine and ten. These two
modes use the same local weight as the tail group, but the
directed Gram tests use their own finite operators. This permits
the signed corrections without charging the spectral tail twice.

The fourth guard leaves a reserve of .00020 at .975. Together
with the .0008 reserve at .970 and the same-profile chord, it gives
a deficit greater than .00019 throughout \([.970,.975]\) on the
four-guard region. Joining the preceding three intervals covers
the same profiles continuously from .892 through .975. The
wider three-guard statement through .970 also holds on profiles
outside the fourth guard.

The exact balanced radial partition constructed above with
\(2/25\) as the lower endpoint of the third interval has
\(y\in(.20069,.20070)\) and satisfies all four guards strictly.
The earlier .975 bound with the original rows stays positive
at sampled widths. Refitting the rows and checking the tighter
one-sided width interpolation gives the directed comparison here.

A bounded .980 look-ahead transported the same annular reference,
refitted the rows at Laguerre degree 175, and refitted the signed
tests through harmonic ten. Its sampled upper remained positive
at about \(+.00357\). That computation leaves the price search
unresolved and supplies no positive trial for the actual aligned
objective.
