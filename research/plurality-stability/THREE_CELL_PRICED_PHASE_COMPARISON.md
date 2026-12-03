# Priced phase moments in the residual ellipsoid

The corrected replay covers \([1819/2500,1513/2000]\) and the isolated rate \(19/25\). Comparison records on the later extension slabs still require corrected replay. [Finite arithmetic audit](THREE_CELL_RADIAL_INTERVAL_ARITHMETIC_AUDIT.md)


The radial quadratic comparison gives both a modal amplitude
bound and a residual ellipsoid. Price the raw moments of all
used tilts against the same simplex-valued profile. Bound the
tilted means with the current ellipsoid before computing the
odd and even phase reserves. For the first coefficient, the
exact scalar sine envelope and cross-label moment constraints
give a joint lower bound.
[Residual ellipsoid](THREE_CELL_ELLIPSOIDAL_PHASE_COVER.md)
· [Phase reserves](THREE_CELL_COUPLED_PHASE_GAINS.md)

## Sharp sine envelope at fixed scalar moments

Let \(X\) take values in \([0,1]\), with mean \(m\) and variance
\(v\). Put \(a=\min(m,1-m)\). If \(a=0\), the sine mean is zero.
Otherwise put \(y=a+v/a\). Then
\[
 \mathbb E\sin(\pi X)\le a\,G(y),\qquad
 G(x)=
 \begin{cases}
  \sin(\pi x)/x,&0<x\le1/2,\\
  4(1-x),&1/2\le x\le1,
 \end{cases}
 \quad G(0)=\pi .
 \tag{PT1}
\]
To see this, reflect \(X\) when necessary so that its mean is
\(a\). On \([0,1/2]\), \(\sin(\pi x)/x=\pi\int_0^1\cos(\pi xt)\,dt\)
is concave. Its tangent at \(1/2\) is \(4(1-x)\). The elementary
bound \(\sin(\pi x)\le 4x(1-x)\) ensures that \(G\) majorizes
the sine ratio everywhere. Jensen under the probability law
weighted by \(X/a\) proves (PT1).

For \(y\le1/2\), the two-point distribution on \(0,y\) with mean
\(a\) attains equality. For \(y\ge1/2\), a distribution on
\(0,1/2,1\) attains equality. Its masses at \(1/2,1\) are
\(4a(1-y)\) and \(a(2y-1)\), respectively. Their sum is at most
one because \(a\le1/2\).

Let \(s=\sin(\pi m)\). For \(y>a\) the bound in (PT1) equals
\(s-bv\), where \(b=(G(a)-G(y))/(y-a)\). At \(y=a\) use the
right derivative, with sign reversed. Concavity makes this
secant coefficient nondecreasing in both arguments. On a
moment box with \(a\in[a_-,a_+]\), \(V\ge V_-\), and normalized
coordinate variance \(e_i\ge e_i^-\), the checker uses the
directed secant at \(a_-\) and \(a_-+V_-e_i^-/a_+\).
A lower bound \(b_-\) on the coefficient gives
\(s^2-(\mathbb E\sin(\pi X))^2\ge 2s b_-v-b_-^2v^2\).
Here \(s-b_-v\) is nonnegative by (PT1).
This supplies a concave quadratic for each coordinate in the
normalized moment cover of (FM1).
[Exact first sine moment](THREE_CELL_FIRST_SINE_MOMENTS.md)

## Cross-label moment contraction

For label means \(m_i\) and \(V=\sum_i\operatorname{Var}(p_i)>0\),
write \(e_i=\operatorname{Var}(p_i)/V\). On the triangle the
three centered coordinates sum to zero. Consequently
\[
 0\le \mathbb E[p_jp_k]
   =m_jm_k+V(e_i-1/2),\qquad \{i,j,k\}=\{1,2,3\}.
 \tag{PT2}
\]
Let \(K_i\) be an upper bound on \(2m_jm_k\) across a moment box.
When \(V_->0\), raise the lower bound on \(e_i\) to at least
\((1-K_i/V_-)/2\). When \(e_i^+<1/2\), lower the upper bound on
\(V\) to at most \(K_i/(1-2e_i^+)\). Both contractions follow
from \(V(1-2e_i)\le K_i\). All endpoints and sine secants are
enclosed with directed arithmetic. The cover retains the
earlier normalized moment identities and uses the same
common price for \(\sum_i e_i=1\).

The resulting conditional inequalities include
\(F\ge(107/100)V\) at \(R\le2/5,\ |\mu|\le1/5\), and
\(F\ge(223/200)V\) at \(R\le143/500,\ |\mu|\le163/1000\).
These are lower bounds on the exact formal first coefficient
\(F\). The extraction below determines its available fraction
in the full exponential comparison.

## A valid fraction of the undamped first coefficient

For a fixed mass sum \(s=p+q\), let \(H(g)\) be the positive
Taylor slack for the angular kernel \(g(\cos(\pi v))\) in
the sharp arc comparison (SP2). The map \(H\) is linear,
vanishes on constants, and is nonnegative on increasing
convex \(g\). Write \(c\) for the cosine argument. For every
\(a\ge0\), the directed calculation below proves
\[
             H(e^{ac})\ge\frac{141}{200}aH(c).                    \tag{PT5}
\]
The full undamped factor \(a\) can be too large. See the pure
pair and balanced examples in
[the first sine coefficient audit](THREE_CELL_FIRST_SINE_MOMENTS.md).

To verify (PT5), the checker first establishes
\[
 H((1+c)^j)\ge b_jH(c)\quad (1\le j\le13),\qquad H(c^2)\le2H(c).
 \tag{PT6}
\]
The coefficients \(b_j\) are the exact rationals in the receipt,
with \(b_{13}=430\). Write \(S=s/2\), so \(S\in\Delta_3\), and
take a kernel polynomial with Fourier coefficients \(w_m\) of
\(\cos(m\pi v)\), \(m\ge1\). In units of \(\pi^{-2}\) its
positive slack is
\[
 \pi^2 H(g)=P\sum_i(S_i-1/3)^2+
     \sum_{m\ge1}\frac{w_m}{2m^2}
       \left[\sum_i\cos(2m\pi S_i)-3\cos(2m\pi/3)\right],
 \qquad
 P=\sum_{m\ge1}\frac{w_m}{m^2}
     [9\cos(2m\pi/3)-3-6(-1)^m].
 \tag{PT7}
\]
This follows from the second primitive and (SP4). The
constant Fourier coefficient cancels.

After permuting labels put
\(S=(t,(1-t)/2+y,(1-t)/2-y)\), with \(t,y\ge0\) and
\(3t+2y\le1\). There are two types of equality points.
At \(t=1/3,y=0\) the slack and its gradient vanish.
On a neighborhood of this point, the checker proves
\(P-\pi^2g_0(\cos(2\pi S_i))>0\), where \(g_0\) is the
kernel polynomial with its constant Fourier mode removed.
The Taylor expression is therefore nonnegative there.
At \(t=y=0\) the checker bounds the \(t\)-derivative
below by zero on a small rectangle and the second
\(y\)-derivative below by zero along \(t=0\).
The slack and its \(y\)-derivative vanish at the vertex,
so these bounds prove nonnegativity on the rectangle.
For the remaining boxes it applies (PT7) at the midpoint,
with the two first derivatives and global bounds on the
three second derivatives enclosing the error.
The cover uses exact rational subdivisions.

The functions \((1+c)^j\) are increasing and convex on
\([-1,1]\), so omitted terms of the shifted exponential
series have nonnegative slack. For \(a\in[0,11]\), the
retained terms give the lower coefficient
\(e^{-a}\sum_{j=1}^{13}b_j a^{j-1}/j!\) relative to \(aH(c)\).
The checker lower-bounds the polynomial at the left
endpoint and the exponential at the right endpoint of
each of 2,200 rational panels.

For \(a\ge11\), put \(\Psi(x)=H((c-x)_+)\ge0\), where
the sign follows by smoothing the increasing convex
positive part in (SP2).
The hinge representation of an increasing convex kernel and
(PT6) yield
\[
 \int_{-1}^1\Psi(x)\,dx
   =H(c)+\tfrac12H(c^2)\le2H(c),\qquad
 \int_{-1}^1(1+x)^{11}\Psi(x)\,dx\ge \frac{430}{156}H(c).
\]
Since \((1+x)^{11}\le1\) for \(x\le0\), the latter integral
over \(x\ge0\) is at least \((59/78)H(c)\).
On that interval \(e^{ax}\ge(1+x)^{11}\).
Consequently
\[
 H(e^{ac})/a=e^{-a}H(c)+a\int_{-1}^1e^{ax}\Psi(x)\,dx
       \ge\frac{59}{78}aH(c).
\]
This finishes the full angular-parameter range.

The first negative slack can be retained once, at its full
coefficient. If \(Q\) bounds \(F/V\) below and \(N\) bounds
the first negative slack per unit variance below, then
the first gain in the radial comparison is at least
\[
                    \frac{141}{200}Q+\frac{59}{200}N .          \tag{PT8}
\]
Here \(N\) comes only from the first inequality in (SR23).
It contains no positive same-label or central gain.
The whole previous safe first bound is also available
as an alternative. Taking its maximum with (PT8) uses the
first coefficient once. The proofs of the higher phase
reserves apply with their coefficients unchanged.

[Positive slack checker](check_three_cell_positive_slack_extraction.py)
· [Directed receipt](three_cell_positive_slack_extraction_verification.json)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_positive_slack_extraction.py --verify --workers 5
~~~

## Pricing the even and first raw moments

The same priced triangle support that bounds an odd tilted
raw moment \(R_j=\int|p-p_*|^2\,d\mu_j\) applies to \(j=1\)
and to the even tilts. Its pointwise integrand is a scalar
quadratic plus a linear functional on the label triangle.
The prices use exact ordinary balance and the modal projection.
The radius-ten exterior, Gaussian moments and directed support
enclosures are unchanged from the stage-updated ellipsoid.
For \(j=1\), keep the smaller of this raw-moment cap and the
previous cap before computing the sine gain. At each even
order, keep the smaller of the priced moment and the
interpolation bound from the neighboring odd orders.
[Triangle support](THREE_CELL_FULL_ROW_TILT_COMPARISON.md#direction-dependent-support-on-the-triangle)

## Tilted means in the current comparison

Write \(H=L^2(W,dn)\) and \(g_j=d\mu_j/(W\,dn)\).
Let \(P\) project off the normalized trial \(\varphi\) and
the ordinary balance vector, and let \(C_j\) be the \(j\)-th
feature of the centered finite radial comparison. Its radial
factor is \(y^j e^{-r^2y^2}\), so
\[
 Pg_j=PC_j/\sigma_j,\qquad
 \sigma_j=\Gamma(1+j/2)\sqrt{k_j},
\]
where \(k_j\) is its coefficient in that comparison.
Use the same finite resolvent as for the first tilted mean.
If \(A\) is the adverse modal amplitude, the center of the
residual ellipsoid and Cauchy–Schwarz in its metric give
\[
 |\mu_j|\le A\left[
 |\langle\varphi,g_j\rangle_H|
 +\frac{b_*}{\delta}\|Pg_j\|_H
 +\sqrt{(e+b_*^2/\delta)\langle Pg_j,B^{-1}Pg_j\rangle_H}
 \right].
 \tag{PT3}
\]
All tilted probes share the current row and projected
resolvent. The numerical inverse only proposes dyadic
coefficients. The residual bound for the inverse quadratic
form is the same as for the panel probes.

If \(|\mu_j|\le M_j\le\sqrt{2/3}/2\), the centered quartic
identity gives the valid phase coefficient
\[
 \frac43-2\sqrt{\frac23}M_j+2M_j^2-3R_j^+.
 \tag{PT4}
\]
Indeed the bound before imposing caps is decreasing in
\(|\mu_j|\) on this interval. Use the maximum of (PT4) and
the previous quartic coefficient. The phase minorants still
apply separately at each order. The first coefficient is
updated by (PT1)–(PT2) and (PT8), and the compatible angular
rearrangement loss remains available for the terminal test.

[Moment checker](check_three_cell_mixed_sine_moments.py)
· [Moment receipt](three_cell_mixed_sine_moments_verification.json)
· [Correlation checker](check_three_cell_ellipsoidal_priced_phase.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_mixed_sine_moments.py --verify --workers 6
~~~

## Directed adjoining range

The corrected comparison covers
\([1819/2500,151/200]=[0.7276,0.755]\) in 35 adjoining
rational slabs. The largest enclosed comparison norm is
\(1.995700521<1.999\). A separate fixed-field replay verifies
each slab and checks the exact endpoint cover. Together with
the preceding valid direct comparison and dimension reduction,
this establishes unrestricted three-cell optimality and
unique simplex equality for every \(0<\rho\le151/200\).

[Adjoining rate receipt](three_cell_ellipsoidal_priced_phase_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify --workers 4
~~~


## Corrected additional comparison

Six adjoining slabs extend the verified interval from
\(151/200\) to \(1513/2000\). Their largest enclosed comparison
norm is below \(1.988632104<1.999\). The fixed-field replay
also verifies the isolated rate \(\rho=19/25=0.76\) in 22
gain updates with comparison norm below \(1.938902043<1.999\).
Both use the same direct comparison and give the same
uniqueness conclusion.

[Supplementary rate receipt](three_cell_ellipsoidal_priced_phase_extra_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_extra_verification.json.xz
~~~

## Adjoining extension through \(3043/4000\)

Twenty additional rational slabs cover
\([1513/2000,3043/4000]=[0.7565,0.76075]\).
Their separate fixed-field replay verifies an upper comparison
norm of \(1.997710793<1.999\) and checks exact endpoint adjacency.
The direct comparison, equality case and dimension reduction
therefore apply for every \(0<\rho\le3043/4000\).

[Extension rate receipt](three_cell_ellipsoidal_priced_phase_extension_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_extension_verification.json.xz --workers 3
~~~

## Adjoining extension through \(381/500\)

Twelve further rational slabs cover
\([3043/4000,381/500]=[0.76075,0.762]\) with largest comparison norm
at most \(1.997327575<1.999\). The two fixed-field replay batches check
all retained directed inequalities and the exact adjoining endpoints.
This extends the direct simplex comparison and uniqueness to
\(0<\rho\le381/500\), by dimension reduction.

[Further rate receipt](three_cell_ellipsoidal_priced_phase_adjoining_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_adjoining_verification.json.xz --workers 4
~~~

## Adjoining extension through \(12201/16000\)

Nine further rational slabs cover
\([381/500,12201/16000]=[0.762,0.7625625]\).
A separate fixed-field replay verifies their exact endpoint cover
and largest comparison norm at most \(1.981038637<1.999\).
The adjoining direct comparisons give unrestricted three-cell
simplex optimality and uniqueness for every
\(0<\rho\le12201/16000\).

[Further adjoining rate receipt](three_cell_ellipsoidal_priced_phase_further_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_further_verification.json.xz --workers 4
~~~

## Adjoining extension through \(763/1000\)

Thirteen rational slabs cover
\([12201/16000,763/1000]=[0.7625625,0.763]\).
Their fixed-field replay verifies the exact adjoining endpoints
and bounds the largest comparison norm by \(1.991016316<1.999\).
The adjoining direct comparisons give unrestricted three-cell
simplex optimality and uniqueness for every
\(0<\rho\le763/1000\).

[Adjoining rate receipt through 0.763](three_cell_ellipsoidal_priced_phase_to_763_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_priced_phase.py --verify research/plurality-stability/three_cell_ellipsoidal_priced_phase_to_763_verification.json.xz --workers 7
~~~

## Gaussian-to-discrete consequence of the current direct interval

For every fixed positive correlation in the proved range, the
Gaussian-to-discrete transfer bounds the asymptotic stability of
balanced three-candidate rules whose maximum voter influence tends
to zero. Exactly balanced plurality with the neutral tie-breaking
rule attains the limiting value.
[Balanced voting transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)

## Simultaneous signed extraction of the first two powers

Write \(H_1=H(c)\), \(H_2=H(c^2)\) and use the same positive
Taylor functional as in (PT5). For every angular parameter \(a\ge0\)
and every pair of width vectors,
\[
 H(e^{ac})\ge aH_1+\frac{a^2}{2}H_2.                             \tag{PT9}
\]
Here \(H_2\) is signed. In particular (PT9) is consistent with the
obstruction to extracting the first term alone.

Put \(q=1+c\). Multiplying the difference in (PT9) by \(e^a\)
and matching coefficients in \(a\) gives
\[
 e^a\left[H(e^{ac})-aH_1-\frac{a^2}{2}H_2\right]
 =\sum_{j\ge3}\frac{a^j}{j!}
   \left[H(q^j)-jH_1-\binom j2H_2\right].                       \tag{PT10}
\]
The terms below degree three vanish by linearity and \(H(1)=0\).
For \(3\le j\le9\), apply (PT7) to the polynomial
\(\sum_{k=3}^j\binom jk c^k\). The directed checker uses its exact
Fourier coefficients and the same center, edge and rational box
tests as (PT6). The checker also proves \(H_2\le(6/5)H_1\).
Together with (PT6), this proves nonnegativity in (PT10) for
\(10\le j\le13\), since \(b_j\ge j+(6/5)\binom j2\) there.

For \(j\ge14\), the hinge representation with the nonnegative
\(\Psi\) from (PT6) yields
\[
 \frac{H(q^j)}{j(j-1)}
 =\int_{-1}^1(1+x)^{j-2}\Psi(x)\,dx
 \ge\int_0^1(1+x)^{11}\Psi(x)\,dx
 \ge\frac{59}{78}H_1 .
\]
The last coefficient exceeds \(1/(j-1)+3/5\), giving the
remaining terms of (PT10). Uniform convergence on the compact
cosine domain justifies applying the bounded linear functional
to the shifted exponential series.

Under the second radial tilt, pair (PT9) with the exact negative
Taylor slack \(N_2\) for \(c^2\). For independent widths with
\(R_2=\mathbb E|p-p_*|^2\) and \(\mu_2=\mathbb E p-p_*\), this gives
\[
 \pi^2\,\mathbb E(H_2+N_2)
 =\frac9{32}-\frac18\sum_i(\mathbb E\sin(2\pi p_i))^2
       -\frac{27}{32}(R_2+|\mu_2|^2).                           \tag{PT11}
\]
Indeed the nonconstant Fourier term in \(c^2\) is
\(\cos(2\pi v)/2\). The positive Taylor slack contributes
\(\frac1{16}(\sum_i\cos(2\pi(p_i+p'_i))+3/2)\) and
\(-\frac{27}{64}|p+p'-2p_*|^2\) in units of \(\pi^{-2}\).
The negative slack contributes
\(\frac1{16}\sum_i[1-\cos(2\pi(p_i-p'_i))]\).
Combining the two cosine terms gives (PT11).
For the uniform law on the three vertices, its value is
\(-9/32\). A comparison using the full first power through (PT9)
must include the signed second contribution. This uses the
second negative slack, which would otherwise be available as an
independent even reserve. The ledgers (PT8) and (PT9) can be used
as alternatives.

[Signed extraction checker](check_three_cell_signed_positive_extraction.py)
· [Directed shape receipt](three_cell_signed_positive_extraction_verification.json)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_signed_positive_extraction.py --verify
~~~
