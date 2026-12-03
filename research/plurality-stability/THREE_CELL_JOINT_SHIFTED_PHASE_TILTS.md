# Joint shifted clipping and phase variance

The following full-row comparison retains the even negative Taylor
coefficients as well as a verified lower bound on each selected odd
coefficient. The actual angular rearrangement loss remains available
as a separate terminal comparison.

### Full-row modal clipping

Use the notation of (FR2) and (FR5). For any centered label vector \(z\)
in the label triangle, any center \(Y\), and any vector \(n\),
\[
 \operatorname{dist}(Y,\Delta_3-p_*)^2
 \ge 2n\cdot Y-2h(n)-|n|^2,\qquad
 h(n)=\max_i n_i-\frac13\sum_i n_i .
\]
This follows from \(|Y-z-n|^2\ge0\), followed by maximization of
\(n\cdot z\) over the triangle. Take \(n\) to be a bounded piecewise
constant function on a radial panel grid and zero outside that grid.
This lower bounds the integral in (FR5). A numerical optimizer
proposes the modal shift \(\sigma\), the two independent balance
prices \(\xi\), and the panel normals. The checker rounds them to
dyadics and verifies each support inequality with Arb.

On a panel let \(W_D=\int_D W\,dn\), \(M_D=\int_D dn\), and
\(U_D=\int_D W\varphi\,dn\). The weighted inequality depends only on
these integrals, since the center is
\(A((1+\sigma)\varphi v+\xi/W)\).
The polynomial terms in \(W_D,U_D\) integrate by incomplete gamma
recurrences. Monotonicity in the Gaussian exponent gives directed
panel-mass range bounds for \(M_D\). For any angular bin the one
remaining expression is a constant plus \(a\cos\theta+b\sin\theta\).
When the latter is positive throughout the bin it is concave. If
its multiplier \(1+\sigma\) is nonnegative, the smaller endpoint
value supplies the lower bound. The checker uses direct interval
enclosure otherwise.

If the resulting lower bound on the right of (FR5) at a rational
test amplitude \(A_0\) exceeds the available \(H^2\), monotone
nesting of \(A^{-1}(\Delta_3-p_*)\) excludes every amplitude
\(A\ge A_0\). The exact triangle raw-moment prices then use the
new amplitude caps. No feasibility condition is imposed on the
sign or orientation of a numerical eigendirection.

### An even phase reserve from the quartic estimate

For any of the tilted laws write \(D=|p-q|^2\),
\(R=\mathbb E|p-p_*|^2\), and \(V=\operatorname{Var}(p)\).
The two quartic bounds of (CC7), with the conditional terms dropped
and the mean term minimized, give
\[
  \mathbb{E}[D(1-D/2)]\ge qV,\qquad
  q=\max(2/3-R,1-3R,0).
\]
Here \(q\) can be decreased using any directed upper bound on \(R\).
For \(V>0\), weight a sample \((p,q,i)\) proportionally to
\(u_i^2=(p_i-q_i)^2\). The total weight is \(2V\). The identity
\(\sum_i u_i^4=D^2/2\) gives \(\mathbb E_w u_i^2\le1-q/2\).

Let \(F(s)=\sin^2(\pi\sqrt{s})/s\), with the value at zero given
by continuity. The Euler sine product gives
\(F(s)=\pi^2\prod_{n\ge1}(1-s/n^2)^2\).
Every finite product is nonnegative, decreasing, and convex
on \([0,1]\), because the factors are nonnegative linear
functions counted twice. The pointwise limit preserves all three
properties. Jensen gives
\[
 \sum_i\mathbb E[1-\cos(2\pi u_i)]
 \ge 4V F(1-q/2).
\]
When \(V=0\) there is no variance to reserve.
[Euler sine product](https://dlmf.nist.gov/4.22.E1)

For even \(j\ge2\) the frequency-two coefficient in the cosine
power expansion contributes, relative to \(C=\rho d/(2\pi)\),
\[
 \frac{\rho^{j-1}\Gamma(1+j/2)^2}{2\pi j!}
    \binom j{(j-2)/2}
    \sum_i\mathbb E_{\mu_j^2}[1-\cos(2\pi u_i)] .
\]
It is the frequency-two contribution to the negative Taylor
slack and \(\rho/(4\pi)\) at \(j=2\), as in (JR1).
All omitted even frequencies have nonnegative slack. The even
raw moments require no additional pointwise optimization.
Under the scaled coordinate \(y\), the \(\mu_j\) densities
are proportional to \(y^{j+1}e^{-y^2}\), so Cauchy–Schwarz gives
\[
 R_j \le
 \frac{\sqrt{\Gamma(1+(j-1)/2)\Gamma(1+(j+1)/2)}}
      {\Gamma(1+j/2)}\sqrt{R_{j-1}R_{j+1}}.
\]
Use the first and higher odd raw-moment enclosures to evaluate
this bound for \(j=2,4,6,8\).

### Separate odd-degree factors

Only the full exponential kernel has the general tangent
inequality (SR2). For an odd degree \(j\), let
\(b_m=\binom j{(j-m)/2}/m^2\) over positive odd \(m\le j\)
and \(B=\sum_m b_m\). The checker verifies
\[
 \sum_m b_m[1-\cos(m\pi u)-2u^2]
 \ge 2B c_j u^2(1-u^2)\qquad(0\le u\le1),
\]
with \(c_3=c_5=1\), \(c_7=963/1000\), \(c_9=187/200\).
For \(u\le1/20\) use the fourth-order lower Taylor bound on
\(1-\cos(m\pi u)\).
For \(u\ge99/100\) use the odd sign at one and
\(1+\cos(m\pi(1-u))\ge2-m^2\pi^2(1-u)^2/2\).
The remaining bracket is bounded below using
\[
 \left[2B(1+u)^2-\frac{\pi^2}{2}\sum_m b_m m^2\right](1-u)^2
 +2B(1-c_j)u^2(1+u)(1-u).
\]
On the compact middle interval verify the normalized quotient
on 32,000 directed panels, using \(2\sin^2(m\pi u/2)\) near
zero and the complementary expression at \(1-u\) near one.
The displayed factors apply without using any even slack.
Multiply the \(j\)-th odd variance gain from (FR2) by \(c_j\)
and by the stronger quartic lower bound above.

The calculated even and odd gains spend separate powers of the
angular parameter. The actual-versus-aligned angular rearrangement
loss is also unspent. The same centered finite spectral comparison
absorbs all retained tilted gains as row and rank-one updates.

## Directed comparison at \(143/200\)

The shifted phase checker reaches a centered norm upper bound
\(1.965947888864813<1.999\) after 29 gain updates at
\(\rho=143/200\). The odd factors are verified independently
within the checker. The even orders \(2,4,6,8\) do not charge
the angular rearrangement loss. The terminal spectral comparison
is strict by itself at this rate.

Together with dimension reduction and the equality analysis for
constant circular masses, this gives unrestricted balanced
three-cell simplex optimality and uniqueness at \(143/200\).
It does not fill the intervals separating this point from
other certified rates.

[Full-row comparison and equality](THREE_CELL_FULL_ROW_TILT_COMPARISON.md)
· [Checker](check_three_cell_joint_shifted_phase_tilts.py)
· [Retained receipt](three_cell_joint_shifted_phase_tilts_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_joint_shifted_phase_tilts.py --verify
~~~

## A further first-tilt reserve

The quartic lower bound leaves a positive term in the exact first
negative Taylor coefficient. Put
\(F_1(s)=\sin^2(\pi\sqrt{s}/2)/s\).
Its sine product gives alternating derivative signs on \([0,1]\).
The Taylor polynomial at \(1\) thus gives the lower bound
\[
 F_1(s)\ge 1+(1-s)+(1-\pi^2/16)(1-s)^2.
\]
With the weighted-pair law used above, the last term adds
\((1-\pi^2/16)q^2V/2\) to the quartic estimate. Add this to
the larger of the central-shift gain and the alternative using
the same-label reserve, whose coefficient is
\(\max(q,12/25+q/25)\). The positive Taylor slack is spent once.
The even phase coefficients and actual angular compatibility
remain untouched.

[Sharp remainders](THREE_CELL_SHARP_SCALAR_REMAINDERS.md)
· [Same-label alternative](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md)


## Directed correlation cover

The exact first-phase checker certifies the complete interval
\([7087/10000,18/25]\) in 70 adjoining slabs. Their widths range
from \(1/20000\) to \(1/2000\). The successful runs use between
seven and 73 gain updates, and the largest centered comparison
upper bound is \(1.994026664<1.999\).
Two slabs use the terminal optimized angular loss,
\([7123/10000,57/80]\) and \([1799/2500,14393/20000]\).
The lower bounds used on the normalized angular contributions are
greater than \(0.04377054\) and \(0.04502673\), respectively.
The other slabs terminate on the radial spectral comparison.

Combining this interval with the earlier direct bounds establishes
balanced three-cell Gaussian simplex optimality and uniqueness for
every \(0<\rho\le18/25\) in all dimensions where the three sectors
exist. The comparison handles arbitrary measurable balanced
partitions by dimension reduction and uses no right-contact or
stationarity hypothesis. In the equal circular-mass case, angular
equality forces one common rotation of the simplex.

[Exact first-phase checker](check_three_cell_exact_first_phase_tilts.py)
· [Retained receipt](three_cell_exact_first_phase_tilts_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_exact_first_phase_tilts.py --verify --workers 3
~~~

## Obstruction in the next point tests

At \(0.725\) the shifted phase bootstrap with the additional first
reserve stalls at a first-tilt coefficient near \(0.529\).
Pricing the first raw moment on the exact label triangle reduces
its upper bound from about \(0.2524\) to \(0.2405\) in a stronger
trial. The retained first-tilt coefficient then stalls near
\(0.5376\). The joint loss involving the tilted mean and quartic
shape still needs a stronger bound. At \(0.73\) the even reserves
are too small to advance the initial first-coefficient gain.
These are failures of sufficient comparison tests.
