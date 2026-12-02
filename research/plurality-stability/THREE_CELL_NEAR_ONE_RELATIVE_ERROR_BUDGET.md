# An explicit relative comparison for a fitted near-one chart

Fix \(R=500\), \(0<e\le10^{-20}\), and \(\rho=1-e^2/2\).
Use the geometry and cutoffs of [(R1)–(R14)](THREE_CELL_NEAR_ONE_EXACT.md)
for a balanced planar maximizer \(A\) with
\(\gamma_2\{A\ne T\}\le10^{-8}\).
Use these additional chart inputs.

- The post-gauge junction displacement and \(\operatorname{Lip}(h_C)\)
  are at most \(\delta=10^{-43}\). The exact signed-strip representation
  for \(A\) about \(p\) holds through radius one in tangential coordinates.
  The clipped inner heights are constant beyond \(7R\).
- On \(I=[R/2,6R]\) the absolute graph heights are at most
  \(H=10^{-38}\). The slopes of the three original or clipped
  profiles are at most \(\Lambda=10^{-38}\).
- Outside \(B_{R/2}\) all changes are in the incident ray tubes
  of aperture \(1/16\). The bounded annular binary graph and
  winner hypotheses are those of the clipped construction.

Then
\[
             N_\rho(A)-N_\rho(T)\ \ge\ (E_C+E_O)/512 .        \tag{R16}
\]
In particular equality under these hypotheses forces \(A=T\)
almost everywhere. The noise requirement is
\(\rho\ge1-5\cdot10^{-41}\). Establishing the chart and confinement
inputs for every maximizer at a numerical correlation remains open.

Write \(a=\sqrt{(1+\rho)/2}\), \(\sigma=ea\), and
\(\nu(dr)=\phi(0)\phi(r)\,dr\) on the positive half-line.
Use \(Z=e^{-1}\sum_k\int_0^\infty
\exp(-r^2/(50000e^2))h_{C,k}(r)^2\,dr\) and
\(G=e(|p|^2+\|h_C\|_\nu^2)\).
The gap coefficients before subtracting errors are \(\rho/32\)
and \(1/256\) from [(QJ4)–(QJ5)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md).

| Input or error | Bound |
| --- | --- |
| Rotation gauge | At most twice the initial chart tolerance in angle, under the chart continuation below |
| Linearized volume due to outer clipping | \(840\,\gamma_1([R,\infty))E_O\) |
| Nonlinear volume remainder | \(1250\delta^2 G\) |
| Relative core Taylor remainder | \(10^{15}\delta R^4(G+e^{-1}\sum_k\mathcal D_\rho(h_{C,k}^0)+Z)\) |
| Anchored displacement and heights | \(G+Z\le4\cdot10^{14}E_C+10^{27}\exp(-1/(100000e^2))E_O\) |
| Sector conversion | \(e^{-1}\sum_k\mathcal D_\rho(h_{C,k}^0)\le5(E(f_C)+e\|h_C\|_\nu^2+Z)\) |
| Quadratic partition of unity | \(15(E_C+E_O)/R^2\) |
| Annular normal density replacement | \(2400(H^2+\Lambda^2)(E_C+E_O)\) |
| Annular diagonal normal remainder | \(0.9H^2(E_C+E_O)\) |
| Binary off-window interaction | \(15e^{-2}\exp(-R^2/(12e^2))(E_C+E_O)\) |
| Separated pairs and reference score | \(50000\exp(-R^2/(2000e^2))(L_A+L_C+L_O)\) |
| Exterior confinement | Input for geometry and the \(1/256\) comparison. A numerical uniform confinement and chart test is still needed. |
| Microscopic model accuracy | Fitted templates give local gradient bounds as in the junction note. The model-to-common-chart tolerance at \(10^{-43}\) is still an input. |

The separated-pair row uses \(L_C\le5G/e^2\),
\(L_O\le E_O/(e^2R^2)\) and \(L_A\le4(L_C+L_O)\).
Use \(\exp(-x)\le6/x^3\) for the tail terms with inverse
powers of \(e\). At the stated parameters the core Taylor
term in the \(E_C\) coefficient is below \(1/64\).
The partition-of-unity cost is \(6\cdot10^{-5}\).
After allocating \(1/64\) to the core Taylor term, the other
errors cost less than \(1/1024\) in each energy coefficient.
This gives (R16) and leaves room to verify the geometric inputs
separately. The most restrictive explicit chart allowance
comes from the product of the Taylor and anchored displacement
constants.

[The wide-tube comparison](THREE_CELL_NEAR_ONE_WIDE_CHART.md)
reduces the cutoff radius to nine and improves the conditional
chart allowance. It reuses the unchanged relative bounds below.

## Local model error and tangent accuracy

Suppose each adjusted score and each scaled score gradient at a
winning pair tie is within \(\eta\le10^{-6}\) of the corresponding
unit-kernel Euclidean tripod quantity. If an incident label wins in
the tripod, the score margin \(\min(t,1)/200\) gives distance at
most \(400\eta\) from its pair line. In that sector a point at
negative tangential coordinate \(s\) has \(|s|\le |t|/\sqrt3\).
If the spectator wins in the tripod, its two gaps are at most
\(2\eta\), and one of its two inward distances is at least
\(\sqrt3/2\) times the distance to the vertex. In both cases the
tie lies within \(500\eta\) of the corresponding outward ray.

The tripod contrast gradient is normal on that ray by reflection.
Its inward normal derivative is at least \(\phi(0)\): the
two incident labels each contribute the integral on the common
ray, with sum \(2\phi(0)\Phi(s)\) for \(s\ge0\), and the other
two facets have nonnegative projections on this normal. The
contrast Hessian has norm below one. Thus the candidate's normal
gradient component is at least \(\phi(0)-502\eta>0.39\) and its
tangential one has magnitude at most \(502\eta\). The normal tilt
relative to the fitted pose is at most \(1300\eta\) radians.

For a Gaussian maximizer, model mismatch area \(m\) in its
radius-\(L\) noise-coordinate ball, \(L\ge1\), gives the jet error upper bound
\[
 \eta_{\rm jet}\le\frac{m}{2\pi}+(L+1)\exp(-L^2/2)+|\beta|+2e(1+M)
\]
for \(x_0\in B_M\) and \(e(1+M)\le10^{-6}\). The score and gradient contributions of the inner mismatch
use the uniform density and gradient bounds \(1/(2\pi)\).
The exterior terms are bounded by the Gaussian radial tail and
its first moment. The last term follows from the
[direct Gaussian fit transfer](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#direct-transversality-at-a-fitted-halfplane).
For instance \(L=16\), \(m\le10^{-48}\),
\(|\beta|\le10^{-48}\), and \(e(1+M)\le10^{-48}\)
give \(\eta\le4\cdot10^{-48}\).
These are one-window requirements with a freely fitted pose.
The stress comparison must still align the poses at the chart
tolerance in (R16), and the confinement hypothesis remains
part of that comparison.

## Rotation and balance

At initial |p|≤δ, Lip(h)≤δ, the initial moment is bounded by
3δ(φ(0)/2+1/(2π))<1.076δ. Throughout |θ|≤2δ, the graph slope
is at most tan(arctan δ+2δ)≤4δ. Use the implicit chart height
derivative -r-h h', with absolute error bounded by 16δ² r.
The derivative of the angular moment term from p·n is bounded by
3δ/(2π). The cutoff derivative contributes at most
(6δ²/R)(2φ(0)+1/(2π)). Since χ=1 on [0,4], the main derivative
is at most -3(1-16δ²)∫_0^4 r²dν<-.593 for δ≤10^-3 by Mills'
bound (∫_0^4 r²dν>.198). Their combination is < -.59.
This yields the exact moment zero at |θ|≤2δ.

On the transition, the pointwise normal Gaussian measure of the
A-C signed strip divided by that of O-T is at most
exp(H²/2)(1-χ)/ψ<8/7 when ψ>0. When ψ=0 both vanish.
Outside the transition the signed changes coincide. In one fiber
the two incident mass changes have squared norm after restoring
the third coordinate at most three times the sum of their squares.
Cauchy–Schwarz over the three rays and s≥R gives
e|γ(C)-(1/3)1|²≤9(8/7)² γ1([R,∞)) E_O <12 γ1([R,∞))E_O.

For (R5), the total vector Gaussian translation mass error beyond
linear order has norm at most |p|² from the L1 Hessian bound
E|Z²-1|≤2 for Gaussian density. For each ray in the signed strips,
replace tangential φ(r+pτ) by φ(r): the shifted ratio minus 1
has L²(γ1) norm sqrt(exp(|pτ|²)-1)≤1.5|p|.
The normal integral weight is ≤φ(0)|h|, and changing its density
to φ(0) gives error at most (|p|+|h|)|h|/4 because sup|φ'|<1/4.
Integrate with |h|≤δr and ∫_0^∞ r²φ(r)dr=1/2.
Per ray the total difference is at most
[(1.5φ(0)+1/(4√2))|p|+δ/(4√2)]||h_k||γ1.
The incidence operator has norm √3, so the vector error from all
strips is at most 3δ||h||ν. The constant projection thus obeys
||b||ν≤(|Δm_C|+|p|²+3δ||h||ν)/sqrt(3φ(0)/2)
≤(4/3)(|Δm_C|+|p|²+3δ||h||ν).
The inequality (u+v+w)²≤2u²+4v²+4w² and (QJ4) yield
19 e||b||ν²≤70e |Δm_C|²+1250δ² G.

## Annular errors

Let pρ(s,t)=φ_a((s+t)/2)φ_e(t-s) denote the tangential joint
density. Work under eR≤1/100, |p|≤1/(20R),
a²≥7/8, H≤1/2, Λ≤1. For G one of the three heights denote
J_near=∫_(I²,|s−t|≤e) pρ(s,t)(G(s)−G(t))²/e.
For displacement x=|s−t|/e∈(2^j,2^(j+1)], divide into m=2^(j+1)
equal steps. The midpoint between any step endpoints differs from
the original midpoint by at most |s−t|/2, giving density ratio
to the step at most exp(-x²/2+x/25+1/2). Cauchy–Schwarz and the
linear map from (s,t) to each step give combined factor m³.
Thus the full integral over I² with multiplier 1+x² is ≤110 J_near.
The near part has coefficient 2. At j=0 the bound is 16exp(.08),
where (1+x²)exp((1-x²)/2)≤2. For j≥1 the multiplier decreases
in x and the two leading terms are at most
320 exp(-1.42) and 8704 exp(-7.34). The tail from j≥3 is below 1
by consecutive ratio ≤1/2.

For the inner height, shifting by pτ changes the tangential pair
density by a factor at most 2. On r,t≥R/3 one has K_+≥2M1 and
K_-≥M1, where M1 dνdν = pρ drdt/(2πσ). On |r−t|≤e,
the scalar sign coordinate v satisfies
(Δv)²≤3rt(v(r)/r-v(t)/t)²+2(r-t)² v(t)²/t².
Consequently J_near for C is at most
2(12π+46/R²)E_C<80E_C. The standard part uses the stronger K_+.
On the outer graph |Φ(u)-Φ(v)|≥|ΔG|/3, and since slope≤1 and
|s−t|≤e this lies in the quadratic piece of (CT2). Its J_near is ≤9E_O.
Use the cosine-sine identity for J_near of the original profile:
its bound is the sum of the two clipped J_near plus
(8e/R²)∑∫ g_k²dγ1≤(48 E_C+72 E_O)/R². Thus the sum of all
three near energies is at most 161 E_C+19 E_O.

For the normal pair density of (P12) on its integration square,
the difference of the ratio to its origin value from one is
≤(4/7)(H²+Λ²)(1+x²), by the midpoint and difference exponents.
Since its origin value ≤1/(5e), the above estimates yield the
2400 coefficient in the table. For the diagonal, let k=(1−ρ)/σ.
Integrate D'(u)=2φ(u)(1−2Φ(ku)). The derivative error after its
linear term is ≤φ(0)²(2k+(2/3)k³)|u|³. Thus
|Dρ(u)+2φ(0)²ku²|≤e u^4/20. The quadratic pieces cancel
and the three fourth powers sum to at most 2H²g², giving .9H².
Binary terms on I×I^c can remain only at the transition.
Conditionally |S'-S|≥R/2 then has probability
≤2exp(-R²/(12e²)), and the sum of the three edge integrals of
P12 in this case is bounded in absolute value by 2pρ(0,0)g².
Use both orders and e∑∫g²≤6E_C+9E_O.

## Separated pairs and regret

The score margin for a simplex-to-other-label transfer with
inward distance t to the pair line is ≥min(t/e,1)/200.
In the usual reflection integral, retain the radius-1/4 ball
about a unit sector bisector. Its Gaussian area is at least
exp(-25/32)/32 and its inward coordinate is ≥1/2. The remaining
reflection factor is at least (1-exp(-3/4))min(t/σ,1).
A pair score has gradient norm at most 1/e since its absolute
directional derivative is at most (ρ/σ)E|Z| and ρ/a≤1.

For the separated comparison use the kernel conjugate pρ(x,y)/sqrt(γ(x)γ(y)) directly. Its upper
bound is (2πa²e²)^−1 exp(-a²|x−y|²/(2e²)).
For |x−y|≥Δ retain exp(-Δ²/(5e²)); the remaining Gaussian
has convolution norm ≤3, dropping the normal exponent leaves
tangential convolution norm ≤1/e. Thin halfline sections obey
(∫_0^e v(s,t)√φ(t)dt)²≤3 ∫_0^e t v(s,t)φ(t)dt,
from the first moment bound for a subset of a halfline.
Split each of six transfer types into thin and deep. The
positive Gaussian-kernel Cauchy–Schwarz inequality bounds its
scalar absolute-defect form by ≤12·3·200 L_A=7200 L_A.
In (R12) choose the rectangle half-width R/16. An uncancelled pair
with a transition point outside the rectangle of its mate
has distance ≥R/20 since H≤1/2. A pure inner defect has radius
at most √(1+1/16²)R and a pure outer one radius at least 2R,
by confinement. The sum of the vector integrands is bounded
in absolute value by 6; multiply by the separated bound.
The linear halfspace discrepancy is relative ≤2q0(s) to the
true regret, with q0(s)≤.5exp(-R²/(4e²)) in transition.
Together these yield the 50000 bound.

The translation T→T_p creates a change only inside the union
of 3 strips of width 2|p| about the original pair lines.
Its regret is ≤3p²/e. The subsequent T_p→C signs occur
between incident labels and cost ≤(|p|+|h|)/e per point
even where the original T winner is some other label. The
tangential density ratio is at most 2 for r≤7R under
|p|≤1/(20R). For r≥7R the integrated shifted tail ratio is
≤2 by Mills and h is constant. Thus
L_C≤3p²/e+2e^-1∑∫(|p|+|h|)|h|dν≤5G/e².
In transition at least one clip retains width ≥1/√2 of the
original. The binary regret density Bρ(t) is concave in
t≥0 with Bρ(0)=0, and multiplying by φ(t) preserves the
lower scaled integral factor λ² for width multiplier λ≤1.
The actual regret is ≥(1-q0) of binary regret and q0≤1/2,
giving L_A≤4(L_C+L_O).
For the squared mismatch from T, the same thin sections give
(∫_0^e v φ)²≤∫_0^e t v φ when e≤.1; the 12-part split,
Cauchy–Schwarz and the explicit margin give total squared
area ≤2400 L_A. Adding the translation area ≤3|p| proves
d(A,T_p)²≤4800 L_A+18p².

## Core Taylor bound with polynomial R dependence

Fix angular cutoff pure width 1/16, outer width 1/8, |ζ'|≤32.
Use eR≤.01, δ≤1/(100R²), and h constant beyond 7R.
The derivatives satisfy |j|≤32δ, Lip V≤34δ,
|ξ|≤34δ|z| and |m|≤8Rδ. Let U=1+|w|+|z| and
D=|m|+|ξ|. In G_lambda from (R2), put
A=m·(w+λm)/a²+ξ·(z+λξ), B=|m|²/a²+|ξ|².
The first three Gaussian derivatives are -A, A²−B,
-A³+3AB times G_lambda, with |A|≤2UD, B≤2D².
Combining with the area factors in (R2), the full third derivative
has absolute prefactor ≤10^4δ U³(R+|z|)
 (|m|²+|ξ|²+|j(x)j(y)|) times G_lambda/e².

For t≥0, (1+t)^3 exp(-t²/100)≤4000 and
(1+t)^4 exp(-t²/10)≤500. Use
U³(R+|z|)≤R^4(1+|w|/R)^3(1+|z|)^4.
The midpoint linear density perturbation is at most
(.1/R)|w|≤|w|²/(100R²)+1/4 in its exponent. The
difference argument has length ≥.99|z|. After absorbing
the two polynomials and the density prefactors, the third
derivative is bounded by
10^11 δ R^4/e² exp(-A0|w|²-.35|z|²)
 (|m|²+|ξ|²+|j(x)j(y)|), A0=1/(2a²)-.02/R².

Here are explicit integral bounds for that kernel on q_T pairs.
For the p² part of |m|², there are three crossing strips in w
with total weighted area at most 9e|z|; integrate in z to
obtain ≤150e. For the two V parts, at x in the corresponding
angular support its exact distance to a different label is |t|.
Writing w=x+ez/2 preserves the exponent
(1/2-.03/R²)|x|²+.34|z|² by the elementary weighted square
inequality with cross term coefficient .01/R² and eR≤.01.
After integrating restricted |z|≥|t|/e and then t, the
coefficient is at most 90e exp[-(1/2-.03/R²)r²].
Converting this weight to ν costs ≤5(2π), pointwise up to 7R
and on integrated constant tails by Mills. Thus the |m|²
piece, including 2p² and both V pieces, is bounded by 6000G.

For differing labels in a common pure tube, the normal
coordinates have opposite sign. The normal integral is at
most 3e², since it is bounded by twice the integral of
v exp(-.35v²/e²) for v≥0. The remaining expression is
3e^-2∫ exp[-A0(r+s)^2/4-.35(r-s)^2/e²](h(r)-h(s))².
Compare it to the tangential pair kernel at noise length 2e.
When the difference of heights is nonzero, at least one
parameter is ≤7R, so the midpoint square is ≤98R²+(r-s)²/2.
The cost of shifting the midpoint exponent is ≤.02/R²+e²
times that square, with constant part ≤2 and difference part
absorbed by .35-1/8. The prefactor reciprocal is <13e.
Extend by zero, and apply 1-(1-2e²)^m≤4(1-rho^m).
The result is at most 2500 e^-1∑Dρ(h^0).

For other difference pairs with a nonzero endpoint V(x),
the displacement |x−y|≥r/64: either phase depth is at
least r/32, or the other endpoint is outside the pure tube.
After integrating z and the normal support of length r/4,
the upper bound is 19e^-2∑∫r exp(-r²/(25000e²))h² ≤3000 Z.
For the product of two j terms, both endpoints in gluing
regions have phase depth ≥r/16 or s/16, so the difference
exponent is at least (r²+s²)/(2000e²). Normal integration
per endpoint cancels 1/r against support length r/4, giving
64e^-2(∑∫ exp(-r²/(2000e²))|h|)^2 ≤6000 Z.
Combine with Taylor (using its factor at most one) for the
claimed 10^15 R^4 coefficient. The identities of (R4) give
e^-1∑Dρ(h^0)≤5(E+e||h||²+Z): use K_+≥1.5N, K_-≥1.5D,
the row cρΦ(-ρr/σ) of M_-1 bounded by (.086)Z in its
integral, and (1−ρ)cρ≤.214e, with σ/(eφ(0)^2)≤2π.

## Anchored control on a fixed physical core

Here \(T_p=p+T\) and \(d=\gamma_2\{A\ne T_p\}\), as in (MJ0).
Write Z_0 for Z restricted to [0,1] and u=P_st h_C,
v=P_sg h_C there. Use D_+, D_- from the moving-junction
note, on [0,1]^2 and |r−s|≤2e. The exact Gaussian density
lower bound gives D_+≤600 E_+, D_-≤1000 E_-:
M1 dνdν≥exp(-4/7-2)/(4π²e²) drds, and the sign kernel
ratio K_-/(2 M1) is ≥(1-exp(-1))min(rs/e²,1).

Partition [0,1] into n=ceil(1/e) intervals of length ℓ∈[e/2,e].
Their zero-indexed means μ_j of u obey
∑(Var_j+|μ_(j+1)-μ_j|²)≤2D_+, by counting both orders of the
successive rectangles and each square. Thus
Z_0(u−μ_0)≤9·10^5 D_+ from gaussian weights
exp(-j²/200000). For the narrow mean a_h of (MJ1) the
same proof with weight exp(-j²/8) gives
|a_h−μ_0|²≤40D_+; its Gaussian conditional normalized
density is bounded by e^-1 exp(-r²/(2e²)).
Using ∫_0^∞ exp(-x²/50000) dx<200 gives
Z_0(u)≤2·10^6 D_++800 |a_h|².

For j≥1 let ν_j,Var_j be mean and variance of κ=v/r.
The local coefficients for same or successive cells are ≥e² j²/16.
Thus ∑ j²(Var_j+|ν_(j+1)-ν_j|²)≤32 D_-/e².
Consequently |ν_j−ν_1|²≤64D_-/e²; Cauchy–Schwarz uses
∑ j^-2≤2. The cell 0-to-1 rectangle has coefficient
≥r²/8 for r∈I_0 and controls e^-1∫_I0|v−rν_1|² by 16D_-.
For j≥1 sum the deviations with Gaussian weights, using
∑(j+1)^2 exp(-j²/200000)<10^8 and r≤(j+1)e,
to get Z_0(v−rν_1)≤1.3·10^10D_-.
Average ν_j on cells wholly in [1/2,1], which have lengths
summing to ≥.4. This yields
|ν_1|²≤128D_-/e²+20||v||²_(L²[0,1]).
Since Z_0(r)<5·10^6 e²,
Z_0(v)≤3·10^10D_-+2·10^8 e²||v||²_(L²[0,1]).
The gaussian weight conversion costs at most 11, and
combining with the standard estimate gives
Z_0≤3.1·10^13 E_C+800|a_h|².

For q_k=p·n_k, the standard core mean of f_C is a_h+q;
its zero cell mean differs from its [0,1] mean by at most
sqrt(4D_+/e). Combine with the above narrow mean bound.
This gives e|a_h+q|²≤44e||f_C||ν²+24D_+.
Since |q|²=3|p|²/2, the triangle bound for q yields
G≤10^5 E_C+4e|a_h|².

The score at p of T_p differs from the uniform score by
at most e|p|, using the Gaussian mean shift -(1-rho)p/σ
and the L1 derivative of Gaussian density. The inverse
of the factor multiplying B a_h in MJ1 has norm ≤4e:
zσ≥.49, φσ(0)≥φ(0)/e, and B has singular value √3 on
the standard plane. The conditional score integrand
along a strip has its tangential-and-normal density
ratio differ from the unshifted main density product
by at most 4(|p|r+δ²(r/e)^2+e²p²). Integrate by
Cauchy–Schwarz with Z_0 and φσ(r)φσ(0)≤
(1/(5e²))exp(-r²/(2e²)); the integral of
(1+x+x²)^2 exp(-(1-1/50000)x²) over x≥0 is below 10.
The strip error in the label vector is at most
5e^-1 (δ²+e|p|)sqrt(Z_0).
For omitted points |x-p|≥1 their conditional density
relative to γ_2 is at most 2e^-2 exp(-1/(3e²)).
The score contribution of the omitted changes is at most
3e^-2 exp(-1/(3e²))d. Square the four resulting contributions
by Cauchy–Schwarz to obtain
|a_h|²≤100e²|β|²+100e⁴p²+
  3200(δ⁴+e²p²)Z_0+600e^-2 exp(-2/(3e²))d².

For the price, choose one vector bump at radius 1/4 in
each of two distinct reference rays, with radius 1/20
support and amplitude (1-400|x-x_*|²)_+³ in the normal
direction. Each slope ≤120. Each reference volume
column is its incidence vector times >.003, by keeping
the central half of the segment. Actual column perturbation
in operator norm is at most 121√6 d(A,T) by Gaussian
divergence, so the inverse norm is ≤400. At least one
endpoint is in B_.3 in the pulled-back derivative kernel.
Its logarithmic multiplier is ≤300(1+|z|²) by the area,
midpoint and difference terms differentiated in (R2).
Conditional on a changed endpoint x∈B_1(p), averaging
the multiplier costs ≤1000, since z=−ex/2+aZ.
If |x-p|≥1 and the other endpoint y lies in a bump,
then |Z|≥(.65/e)|x| and |z|²≤3|Z|². The two-dimensional
radial normal tail expectation of 1+3|Z|² above k is
(7+3k²)exp(-k²/2)≤20exp(-k²/4), so conditional cost
≤6000 exp(-.09/e²). Subtract the simplex first variation.
The close mismatch w.r.t. T costs ≤3|p|+2||h||ν and the
distant mismatch costs ≤d+3|p|. Including the two endpoint
orders and label-plane inverse yields
|β|≤10^7(|p|+||h||ν)+10^7 exp(-.09/e²)d.

Then the displayed mean estimate gives
|a_h|²≤(4·10^16e+100e³)G+
    3200(δ⁴+e²δ²)Z_0 +3·10^16 exp(-.1/e²)d².
Insert this into Z_0+G≤4·10^13 E_C+804|a_h|² and absorb
for e≤10^-20 and δ≤10^-5. The coefficient to absorb is below
0.322, giving
Z_0+G≤10^14 E_C+10^20 exp(-.1/e²)d².
The preceding regret bounds give
d²≤10^5 e^-2 G+2·10^4 e^-2R^-2 E_O.
Absorb the first term, and extend Z_0 to Z.
The extra tail is ≤7e^-2 exp(-1/(100000e²))G≤G
by direct Gaussian weight comparison on r≥1.
This gives the anchored row in the table.

[Directed checks of the scalar budget](check_three_cell_quantitative_junction.py)
