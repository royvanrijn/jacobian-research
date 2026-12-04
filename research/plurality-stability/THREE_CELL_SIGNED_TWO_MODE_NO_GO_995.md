# Optimal signed angular extraction and a two-mode obstruction at 0.995

At \(\rho=199/200\), the retained exactly balanced annular profile
has independently aligned-arc gain exceeding
\(7.52277205616\cdot10^{-5}\). Every comparison that extracts
a signed polynomial of angular degree at most two with a
nondecreasing remainder, jointly optimizes all its extracted
interactions over partitions of those widths, and independently
aligns the remainder still has positive gain exceeding
\(1.37854037460\cdot10^{-5}\) on this profile. Polynomial
coefficients can depend on both radii and on the widths.
This gives a finite-correlation obstruction to the extraction
method. The witness is a profile for an upper relaxation.

## The exact extraction problem for prescribed slices

Fix two sets of circular widths and an ordinary realization of
both labeled slices. Let \(D(K)\) be the aligned-arc pairing
minus this realization's pairing against the kernel
\(K(\cos(\theta-\varphi))\), summed over the three labels.
Set
\[
  w(z)=D(1_{\{\cos(\theta-\varphi)\ge z\}}).
\]
Circular rearrangement for the nonincreasing box kernels gives
\(w(z)\ge0\). Layer cake and the fundamental theorem of calculus
give \(D(P)=\int_{-1}^1 P'(z)w(z)\,dz\) for any polynomial \(P\).
The constant term cancels because the widths are prescribed.

For \(a>0\), let \(f(z)=ae^{az}\) and \(d\omega(z)=w(z)\,dz\).
The exact maximum of \(D(P)\) over signed polynomials of degree
at most \(D\) with \(P'\le f\) is the Gaussian quadrature sum
of \(f\) for \(\omega\) when \(D=2r\). It is the left endpoint
Gauss–Radau sum when \(D=2r+1\). This holds for arbitrary ordinary
slices and arbitrary widths. When \(\omega=0\) the value is zero.

In the even case use the \(r\) Gaussian nodes and positive
weights for \(\omega\), exact through degree \(2r-1\).
In the odd case use \(-1\) and the \(r\) Gaussian nodes for
\((z+1)\omega\). Dividing a polynomial of degree at most \(2r\)
by the monic node polynomial gives a quotient of degree at
most \(r-1\). The orthogonality for \((z+1)\omega\) makes that
term integrate to zero, proving exactness of the interpolatory
weights through degree \(2r\). The square of each Lagrange
polynomial proves its weight positive. The case \(r=0\) uses
only the left endpoint and the total mass of \(\omega\).

Positive weights and exactness bound \(\int P'\,d\omega\)
by the sum of \(f\) at the quadrature nodes. The Hermite
interpolating polynomial for \(f\), double at interior nodes
and single at the left endpoint when present, attains the
bound. Its remainder has the sign of a product of squares
in the even case and of \(z+1\) times that product in the
odd case. Every relevant derivative of \(f\) is positive.
Thus this polynomial lies below \(f\) on the entire
interval and is an admissible derivative.

The moments of \(\omega\) are triangular linear functions of
the angular deficits \(D(T_m)\), since \(T_m'=mU_{m-1}\).
In particular, for degree two and \(\Delta_m=D(T_m)\), the
maximum is \(\Delta_1 a\exp(a\Delta_2/(4\Delta_1))\) when
\(\Delta_1>0\).
[Circular rearrangement used in GAC1](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac1-the-first-mode-comparison-before-pairwise-relaxation)
· [Gaussian quadrature and its exactness, NIST DLMF §3.5(v)](https://dlmf.nist.gov/3.5#v)

## The retained balanced profile

The profile has widths \((x,(1-x)/2,(1-x)/2)\) on each of
158 annuli. Test the ordinary consecutive realization with the
first label centered at angle zero and the other labels at
angles \(\pi\pm(\pi/2-\vartheta)\), where \(\vartheta=\pi x/2\).
Use the same convention at every radius. For two width values
\(\vartheta_i,\vartheta_j\), write
\(\delta=\vartheta_i-\vartheta_j\) and
\(\beta_i=\cos\vartheta_i/\pi\). This realization has
\[
 \Delta_1=4\beta_i\beta_j\sin^2(\delta/2),\qquad
 \frac{\Delta_2}{4\Delta_1}
     =\sin\vartheta_i\sin\vartheta_j\cos^2(\delta/2)
     =z_{ij}\in[0,1].
\]
The two spectator centers move by \(\pm\delta\). Their
second-to-first moment ratios are \(\sin\vartheta_i\) and
\(\sin\vartheta_j\). The first label's center is unchanged.
If \(\Delta_1=0\), nonnegativity of \(w\) gives zero loss.

Use \(d=1-\rho^2\), radial variables \(t,s\), and
\(a=2\rho\sqrt{ts}/d\). Bounding \(2\sqrt{ts}\le t+s\)
in the exact optimized derivative expression gives an upper
bound on the extracted loss for this realization. On two
annuli \(I_i,I_j\) it is
\[
 \Delta_1 \frac{\pi\rho d}{2(1-\rho z_{ij})^3}\,
 \mu_{ij}(I_i)\mu_{ij}(I_j),\qquad
 \mu_{ij}=\operatorname{Gamma}\left(3/2,\frac d{1-\rho z_{ij}}\right).
\]
The bound includes the factor \(d^{-1}e^{-\rho^2(t+s)/d}\)
from the angular Mehler kernel and the ordinary radial measure
\(e^{-t-s}dt\,ds\). Summing all ordered pairs gives a
directed extracted loss upper of
\(6.14423168156\cdot10^{-5}\).

The aligned gain lower uses a positive partial sum through
polar degree 2800 and angular frequency 112, subtracting
the exact simplex value. There is no truncation approximation
in the stated lower bound because all omitted terms are
nonnegative. The check computes the tilted shell masses
using the recurrence of the regularized upper incomplete
Gamma function and verifies exact ordinary balance.

For any admissible extracted polynomial field, the best
shared extracted agreement is at least the extracted
agreement of the tested consecutive realization. The claimed
lower bound on the relaxed gain follows by subtracting the
uniform upper bound on this realization's extracted loss
from the aligned gain lower. Thus even allowing the fields
of extracted polynomials and the shared angular optimization
to adapt to this profile leaves a positive relaxed gain.
[Positive polar expansion](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Earlier asymptotic fixed-degree obstruction](THREE_CELL_HIGH_RATE_ANGULAR_MODE_OBSTRUCTION.md)

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_signed_two_mode_no_go_995.py
~~~

[Checker](check_three_cell_signed_two_mode_no_go_995.py)
· [Exact profile](three_cell_signed_two_mode_no_go_995.json)
