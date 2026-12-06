# Weighted microscopic tripod pinning

Let \(Y\) be the centered Euclidean unit-kernel regular tripod
and \(U\) an ordinary perturbation supported in \(B_Q\), \(Q\ge1\).
Write \(d=1_U-1_Y\), \(m=|\{U\ne Y\}|\) and
\[
 L=\int \bigl[(G*1_{Y(y)})(y)-(G*1_{U(y)})(y)\bigr]\,dy,
 \qquad J=2L-\iint G(y-x)d(x)\cdot d(y)\,dx\,dy .
\]
Here \(G*1_i\) means the convolution of the \(i\)-th reference
indicator. Thus \(J\) is the Euclidean ordered relative cut.
The following relative loss bound uses the slack decomposition
from QJ10 without a prior graph hypothesis:
\[
                             L\le 5\cdot10^6Q^2J.             \tag{WP1}
\]

## Comparison of score regret to cut slack

Use the tangential and normal coordinates of (J11), with
mass-matching thresholds \(a_s,b_s\), center \(c_s\),
\(q_s=(b_s-a_s)/2\), and centered reference width
\(q_Y(s)=\sqrt3(-s)_+\). Denote by \(V\) the sorted cluster
with thresholds \(a_s,b_s\), and by \(V_0\) the cluster
with thresholds \(-q_s,q_s\). Separate the regret of \(U\)
into the signed changes \(U\to V\to V_0\to Y\).

For the first change the outer-label normal fiber differences
from their matching half-lines have zero integral. Thus the
score contrasts against the third label may be replaced by
their difference from their value at the fixed threshold.
The contrast is 1-Lipschitz in the normal coordinate and
bounded by one. For each of the two outer labels the resulting
term in absolute value is at most \(20L_i(s)\), where
\[
 L_i(s)=\int |f_s-H_s|
        [\Phi(|x-a_s|/\sigma)-1/2]\,dx,\qquad \sigma=1/\sqrt2
\]
and the distance is to \(b_s\) for the right half-line.
In fact the contrast difference is bounded by
\(2\min(|x-a_s|,1)\) and the displayed scalar weight is at
least \(\min(|x-a_s|,1)/10\).

Let \(E_i(s)\) be the relative ordered one-dimensional
binary cut of the normalized mass-matching comparison.
With \(z_s=f_s-H_s\) and \(\delta_s=\|z_s\|_1\), one has
\(E_i=4L_i-2\langle z_s,\phi_\sigma*z_s\rangle\). If
\(\delta_s\le1\), the absolute sorting estimate gives
\(\delta_s^2\le45E_i\); the pairing is bounded by
\(\delta_s^2\) by the density maximum. Consequently
\(L_i\le23E_i\). If the mismatch exceeds one, the same
estimate gives \(E_i\ge1/45\), and \(L_i\le2Q\) since
\(\delta_s\le4Q\). Thus \(L_i\le90Q E_i\) in both cases.
For a neighboring edge of threshold jump at most two,
the Gaussian density ratio in the absolute sorting proof
gives \(E_i(s)+E_i(t)\le500 S_i(s,t)\), before applying
its truncation estimate. For a larger jump the proof of
(QJ12) gives \(\alpha\le300(C+W)\), where \(\alpha>2\)
is that jump. Since \(L_i(s)+L_i(t)\le4Q\), it follows
that this sum is at most \(600Q(C+W)\). Integrating on
the same-cell half-squares of side \(1/4\) and summing the
two labels yields
\[
                      \int \sum_i L_i\le 180000 Q J.
\]
Thus the regret of the first change is at most \(3.6\cdot10^6 QJ\).

For the two threshold changes use the increasing convex
function \(H(t)=t^2/(1+t)\), \(t\ge0\), with
\(\Psi/2\le H\le\Psi\) and \(H(kt)\le k^2H(t)\) for
\(k\ge1\). The left-pinned chain of (QJ7), using Jensen
on each chain instead of squaring, gives
\[
 \int \Psi(f(s))\,ds\le 360Q^2\int_{\mathcal E}
                                   \Psi((f(s)-f(t))_+)dsdt
\]
for a nonnegative function \(f\) pinned at the left.
Apply this to \(|c_s|\) and \(|D_s-\min(0,-s)|\), using
(QJ9) and (QJ11), and \(\Psi(\sqrt3 u)\le3\Psi(u)\).
The results are
\[
  \int\Psi(|c_s|)\le32400Q^2 J,\qquad
  \int\Psi(|q_s-q_Y(s)|)\le11880Q^2 J .
\]
At fixed \(s\) and width, the derivative of the score
regret with respect to the center is zero at center
zero by the pair reflection. Each of its two threshold
terms is 1-Lipschitz and bounded by one, so the center
change costs at most \(4\Psi(|c_s|)\) per fiber.
For the width change on \(s<0\), both reference boundary
contrasts vanish. On \(s>0\) the outer against middle
reference contrasts at normal coordinate zero are nonnegative,
since each outer label there is a reference score winner.
In both cases the remaining upward contrast difference is
bounded by the lesser of the normal displacement and one.
The width cost apart from the positive-ray linear term is
at most \(2\Psi(|q_s-q_Y(s)|)\) per fiber. For \(s>0\) the
additional linear term is at most \(2\min(s,1)q_s\): the contrast
at \(x=0\) vanishes at the origin and is 1-Lipschitz
and bounded by one along the positive ray.

To control this last term, let \(s>0\), \(u=\min(s,1/4)\)
and \(t\in[s-1/2,s-1/4]\). In the scalar calibration
of (J10) use \(g(s,x)=-s-x/\sqrt3\) for \(x>0\).
If \(q_s\le1\) and \(q_t-q_Y(t)\le u/2\), take
\(0<x<q_s\) and \(q_t<y<q_t+u/2\).
Then \(g(t,y)>g(s,x)\), since
\(\sqrt3(s-t)-q_Y(t)\ge\sqrt3u\). Label \(M\)
occurs at the lower score and is absent at the higher
score, so the calibration slack is two. On these pairs
the difference of the tangential coordinates is at
most \(1/2\), and the normal coordinates satisfy
\(0<x<1\), \(0<y<\sqrt3/2+1/4\).
The full kernel \(K_*\) from (J10) is therefore at
least \(1/20\). Integrating in \(x,y\) charges
\(q_s u/20\). If \(q_s>1\) this expression is already
controlled by \(\Psi(q_s)\). If \(q_s\le1\) and the
width condition fails, then
\(q_su\le \Psi(q_s)+\Psi(|q_t-q_Y(t)|)\) by Young
if the threshold difference is at most one, and by
its linear piece if it exceeds one. Averaging over
these \(t\) and \(\min(s,1)\le4u\) give
\[
 \int_{s>0}q_s\min(s,1)
  \le 4\left[80J+5\int\Psi(|q_s-q_Y(s)|)\,ds\right] .
\]
The scalar calibration is part of \(J(V_0)\le J\).
Summing these bounds proves (WP1).

## Exact weighted comparison

Write the actual midpoint factor relative to the reference
apex in noise coordinates as
\[
 W(z)=w(z)=\exp(-\nu\cdot z-\eta |z|^2),\qquad \eta>0,
\]
and use \(G(y-x)W((x+y)/2)\) in the relative cut \(J_W\).
Suppose \(|\nu|Q+\eta Q^2\le1/4\) and
\((|\nu|+\eta Q)Q^2\le10^{-13}\). Then
\[
                              J_W\ge J/4-4|\nu|m .           \tag{WP2}
\]
Indeed the kernel with weight \(\min(w(x),w(y))\) in the
quadratic term and weight \(w(x)\) in the linear term
gives exactly \(\int_0^\infty J(U_t)\,dt\), where \(U_t\)
uses \(U\) on \(\{w\ge t\}\) and \(Y\) otherwise. Every
\(U_t\) is ordinary and compactly perturbed, hence has
nonnegative Euclidean relative cut. For \(t\le\inf_{B_Q}w\)
it is \(U\); the integral is at least \(J/2\).

For \(x,y\) in the support ball, the actual pair
weight differs from \(\min(w(x),w(y))\) by a nonnegative
amount at most \((|\nu|+2\eta Q)|x-y|\). This uses
convexity of the negative log weight and
\(\sup_{B_Q}|\nabla w|\le2(|\nu|+2\eta Q)\).
The discarded interaction is bounded by
\[
  \iint |x-y|G(y-x)|d(x)||d(y)|\,dx\,dy \le 20000 L .
\]
For this estimate \(|z|G(z)\le2G_{\sqrt2}(z)\)
and \(|d|=\sqrt2\,1_{\{U\ne Y\}}\).
Split each of the six transfer types at signed inward
distance one from the relevant reference pair line.
The reference score margin is at least
\(\min(t,1)/200\): in the pair reflection formula at
\(x\in Y_i\) keep the radius-quarter ball centered at \(x\) plus
its unit sector bisector. There \(y\cdot n_{ij}\ge1/2\), the
Gaussian has lower mass \(e^{-25/32}/32\), and the reflection
factor is at least \((1-e^{-1})\min(t,1)\). On a thin section of length \(a\),
\(a^2\le2\int_{\rm section}t\,dt\) and the one-dimensional
Gaussian kernel in the normal coordinate is bounded by one.
Tangential contraction therefore bounds the self interaction
by \(400\) times the regret on that piece. On a deep
piece direct Gaussian contraction costs at most \(200\)
times its regret. Gaussian quadratic Cauchy–Schwarz
over the twelve pieces and \(|d|=\sqrt2\,1_D\) give the
displayed bound. Thus the quadratic error costs at most
\(20000(|\nu|+2\eta Q)L\).

For the linear term, set \(\sigma^2=(1+\eta/2)^{-1}\).
Completing the square in the displacement \(z=y-x\) gives
for the cone scores a common factor
\[
                  w(x) C(x),\qquad
 C(x)=\sigma^2\exp(\sigma^2|\nu/2+\eta x|^2/2)
\]
times the unit-Gaussian cone scores evaluated at
\(\vartheta x-\sigma\nu/2\), where
\(\vartheta=(1-\eta/2)/\sqrt{1+\eta/2}\in[1-\eta,1]\).
Here scale invariance of \(Y\) rescales the conditional
covariance \(\sigma^2 I\) to \(I\). By reflection across
the pair line the nonnegative reference margin obeys
\(\ell_{ij}(\vartheta x)\ge\vartheta^4\ell_{ij}(x)\)
for \(x\in Y_i\): substitute \(y=\vartheta z\) in the
reflected Gaussian integral and use
\(1-e^{-\vartheta^2u}\ge\vartheta^2(1-e^{-u})\) for \(u\ge0\).
Each margin is 1-Lipschitz. Since \(w,C\le2\) on the support,
and \(C\ge1-\eta/2\), the weighted linear term is bounded
below by \(2\int wL(x)\,dx-20\eta L-4|\nu|m\).
Combining with the layer-cake comparison, (WP1), and the
assumed smallness gives (WP2).

## Application to a good shell

Use the gluing ball chosen in (GS3), with pivot \(p\),
fitted apex \(v\), and launch radius \(R\).
Use noise coordinates at \(v\) and put \(Q=3R\).
The physical position \(v_{\rm phys}\) gives
\(\nu=e v_{\rm phys}/a^2,\ \eta=e^2/(2a^2)\),
with \(a^2=1-e^2/4\). If the usual smallness bounds
in (GS4) and those of (WP2) hold and
\(|v_{\rm phys}|\le1/2\), the full weight is at most
2. The exact weighted counterpart of (AG1) and the
volume repair (UR1) therefore give
\[
                  J_W\le8I(s_*)+2\cdot10^{19}e\,m .
\]
The marginal-to-midpoint density ratio is below two
on the changed set as in (AG17). There is no separate
pointwise density-flattening estimate. Applying (WP2),
(QJ6) and (GS3) gives
\[
 \sqrt{J}\le16h+21R\exp(-W_{\rm shell}^2/4)
         +15000(8\cdot10^{19}e+16|\nu|)R^{3/2}.          \tag{WP3}
\]
As before, (LC1) turns this relative cut bound into
one common tripod model throughout the fit window.


## Local Gaussian force scale on the shell

The arc and straight-cut geometry in (GS1)–(GS2) is unchanged.
Let \(p_0\) be the physical pivot at the actual triple and put
\[
           \epsilon_* = e(|p_0|+ eR)+\|\beta\|_2 .
\]
Keep the original bound \(E_{\rm loc}\) on the localized slope
excess from (GS1). For \(R\ge10^9,\ eR\le10^{-20}\),
use the selected-shell tail \(q=\exp(-500000)\).
The arc calibration and flux estimates in (NC3) on the good
shell can be taken to be
\[
\begin{array}{ll}
 \delta_F,\eta_F &\le10^4(\epsilon_*R+R^3q),\\
 \delta_M,\eta_M &\le10^4(\epsilon_*R^2+R^4q),\\
 a_M &\le10^6\sqrt{E_{\rm loc}}+10^5\epsilon_*+10^3R^4q,\\
 \Delta &\le26000E_{\rm loc}+10^5(\epsilon_*R+R^3q),\\
 V_* &\le10^5\sqrt{E_{\rm loc}}+10^4\epsilon_*R
                                     +10^3R^3q+\Lambda .
\end{array}                                                     \tag{WP4}
\]
Here \(|p_0|\le1/4\) and \(|\beta|\le e\) as in the
applications of (CB3).

Indeed \(|\nabla W|,|\nabla\gamma|\le16\epsilon_*\) on
\(B_{7R}\), by the exact Gaussian derivative and the
bounds \(a^2\ge 7/8\), \(W,\gamma\le1\) for the unnormalized
physical densities used in the flux. A cutoff \(|z|\le R\)
in their convolution evaluations anywhere on \(B_{5R}\)
keeps all midpoint arguments in \(B_{7R}\).
The discarded source for the force is at most
\(25\pi e R^2 \exp(-R^2/2)\) using the global bound
\(\sup|\nabla W|\le e\).
The near force source is at most
\(16\epsilon_*\Xi_{5R}+800\pi\epsilon_*|\beta|R^2\);
here \(\Xi_{5R}\le200R\) and \(|\beta|R\le10^{-20}\).
In particular its sum with the tail is below
\(4000\epsilon_*R+100R^2q\).
For torque, (AF8) uses the exact factor \(e|p_0|\)
and bounds its source on \(B_{5R}\) by
\(3000\epsilon_*R^2\), using \(\Xi_{5R}\le200R\).
The pressure-force term of (AF10) and the pressure
transport terms are bounded with \(|\beta|\le\epsilon_*\).
These budgets, the \(16R\) join length, and the same
positive depths as in (NC3) give the first two rows.

For the intrinsic calibration in (BW3), retain its
original Gaussian-tail terms and use \(16\epsilon_*\)
in the near weight-variation terms. The latter only
evaluate displacements of length at most \(1000\) or
the difference of the center weights. The \(V\)-term
in (BW3) is handled in the same way, using the global
bound \(\sup|\nabla W|\le e\) in its already discarded
tail. Thus \(530\alpha/\nu_{\rm arc}^3+4\alpha/\nu_{\rm arc}\) at
\(\nu_{\rm arc}\ge1/2\) costs at most \(10^5\epsilon_*\), giving
the third row. The same gradient bound gives
\(|W(x_i)-W(0)|\le64R\epsilon_*\).
For the force magnitude use the same local (BW2)
bound \(26000E_{\rm loc}\), and use \(16\epsilon_*\)
in the freezing term \(66\alpha\) of (AF14), where
the displacement is truncated at the agreement depth
and the rest is already a Gaussian tail.
The move to the circular arc costs at most
five times the force-source integral, the boundary
pressure at \(\beta\), and the previous join tails.
Together these give the fourth row. For the direction
use the first line of (BW3) with the same gradient
bound, the weight difference \(64R\epsilon_*\) and
the launch slope \(\Lambda\). This gives the last row.

Put \(Z_*=\sqrt{E_{\rm loc}}+R E_{\rm loc}
                     +\epsilon_*R^2+R^4q\).
Under \(\Lambda+Z_*\le10^{-10}\), the same
least singular value, concurrency, and outgoing-order
tests from (NC1) and (AF16) apply. The sphere in the
middle of the good shell can therefore be used with
a fitted regular tripod whose strip width is at most
\[
                  H_{\rm shell}\le 10^{12} Z_* .               \tag{WP5}
\]
For explicit coefficients, insert (WP4) in the upper
bound
\(400(a_M+4R\eta_F+\eta_M+\delta_M+R\delta_F/8)
 +2600R(3\Delta+\delta_F)\)
from the proof of (NC1). The coefficient of each
separate component of \(Z_*\) is below \(10^{12}\).
The rank and apex tests use the last row of (WP4)
and \(|\beta|R\ll1\). The angle budget uses
\(\omega\le200(3\Delta+\delta_F)\), again as in (NC1).
Thus the geometry does not require the older
\(eR^2\) budget when the actual pivot and prices are
small.

## Small prices from the actual coarse distance

At \(e\le10^{-2540}\), (PSR4) gives mismatch
\(d\le10^{-977}\). The physical junction satisfies
\(|p_0|\le10^{-481}\), by the phase-density estimate
in (GS5) or the small case \(|p_0|<16e\).
Use (CF4) with \(\lambda=\sqrt d+e\) and change the
first-variation cutoff from \(|z|\le80\) to \(|z|\le4000\).
The multiplier \(D_e\) then has supremum at most
\(10^{10}\) and spatial Lipschitz constant at most
\(10^{11}\) by the same differentiation bounds used
there. The widened-density tail estimate is at most
\(819200\exp(-2000000)\).
Hence the difference of the two normalized first
variations has absolute value below \(2\cdot 10^{-475}\)
per field. The volume inverse norm in (CF4) is at
most \(2\cdot10^5\). Taking the Euclidean norm of the
two columns and the stationarity factor of two
gives
\[
                              \|\beta\|_2\le 10^{-469}e .
\]
Keep all the shortened chart and launch scales
of (SP2), in particular \(R=10^{1174}\),
\(b=10^{1152}\), \(h=10^{-626}\), and use
\(e\le10^{-2540}\).
The new shell ledger (WP5), weighted gluing (WP3),
and local fit (LC1) give (LC2).
All the smaller physical chart and exterior
conditions follow from (SP1), (CF2) and (CF5).
Applying (R23) and dimension reduction yields
unrestricted optimality and uniqueness for every admissible dimension at
\[
                      1-\tfrac12\,10^{-5080}\le\rho<1.
\]


[Euclidean pinning and neighboring-fiber slack](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Calibration and Gaussian flux](THREE_CELL_NEAR_ONE_TRIPOD_FIT_FROM_ARMS.md)
· [Good-shell replacement](THREE_CELL_NEAR_ONE_GOOD_SHELL.md)
· [Exact first variation and exterior confinement](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Short physical chart](THREE_CELL_NEAR_ONE_SHORT_PHYSICAL_CHART.md)
· [Final relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Scalar replay](check_three_cell_near_one_weighted_tripod_pinning.py)


## Sharp scale of the layer-cake interaction term

Even for a centered Gaussian weight, thin binary graphs with exact
Gaussian balance can charge an interaction of order \(\eta R^3 J\)
when the midpoint kernel is replaced by the layer-cake kernel of
(WP2). The example concerns that intermediate error. The exact
binary comparison below retains a smaller relative scale.

Let \(\mathcal R\ge 10^4\), \(h\in(0,1/100]\), and
\[
 e^{-\mathcal R^2/4}\le\eta\le\frac{1}{100\mathcal R^2},\qquad
 e^2=\frac{2\eta}{1+\eta/2},\qquad r=1-e^2/2 .
\]
Then \(\eta=e^2/(1+r)\) is the true Gaussian midpoint coefficient
in noise coordinates with centered physical apex. Put
\(w(x)=e^{-\eta|x|^2}\). There exists an exactly Gaussian-balanced
ordinary partition \(U\) supported relative to the centered
regular tripod \(Y\) in \(B_{5\mathcal R}\), with just two
opposite binary graph bumps on one outgoing arm, such that
\[
 \begin{split}
 J(U)&\le17h^2/\mathcal R,\\
 E_{\min}(U)
 :=\iint G(x-y)\left[w((x+y)/2)-\min(w(x),w(y))\right]
                 d(x)\cdot d(y)\,dx\,dy
 &\ge\eta\mathcal R^2h^2/500,\qquad d=1_U-1_Y .
 \end{split}                                                   \tag{LO1}
\]
In particular \(E_{\min}/J\ge\eta\mathcal R^3/8500\).
For \(\eta=\mathcal R^{-5/2}\) this ratio diverges while
\(\eta\mathcal R^2\to0\).

### A balanced pair of graph bumps

Let \(\psi\) be the piecewise-linear bump supported on \([1,2]\)
which rises to one on \([1,5/4]\), stays one on
\([5/4,7/4]\), and falls to zero on \([7/4,2]\). Use tangent
and normal coordinates \(s,u\) on one tripod ray.
Set
\[
            g(s)=h\psi(s/\mathcal R)-a h\psi(s/\mathcal R-2).
\]
Move the boundary between the two incident labels from \(u=0\)
to \(u=g(s)\). All changed points have \(s>0\), where the reference is
binary. The third label is unchanged. Choose \(a\in[1/2,2]\)
to match the positive and negative signed Gaussian volumes.
Indeed, in noise coordinates the Gaussian area factors equal
\(e^{-e^2(s^2+u^2)/2}\) up to a common factor. On both strips this
factor is in \([4/5,1]\), since \(s\le4\mathcal R\),
\(|u|\le2h\) and \(e^2\le2\eta\).
The unweighted positive change is \(h\mathcal R\int\psi\);
the two trial negative changes have respectively one half
and twice this area. Continuity and monotonicity in \(a\)
give exact Gaussian balance.

### Relative cut and discarded interaction

Let \(J_{\rm bin}\) be the Euclidean ordered relative binary cut of
the same normal graph against binary halfplanes. The exact binary
graph energy formula gives
\[
 J_{\rm bin}\le\phi(0)\int |g'|^2
       \le 16h^2/\mathcal R
\]
since \(\int|\psi'|^2=8\) and \(1+a^2\le5\).
For the tripod comparison the correction is in the linear
score regret only, since the transfer vector is the same in
the two problems. Both pair score contrasts vanish on \(u=0\)
by reflection. Their difference in the normal derivative is
bounded by \(2e^{-\mathcal R^2/2}\) on \(s\ge\mathcal R\):
the unsmoothed contrast difference is bounded by two and
supported in \(s\le0\), and the differentiated normal Gaussian
has \(L^1\) norm \(\sqrt{2/\pi}<1\).
Thus the absolute cut correction is at most
\(4e^{-\mathcal R^2/2}\int_{\text{changed set}}|u|\,ds\,du
\le10 h^2\mathcal R e^{-\mathcal R^2/2}\).
This gives the first line of (LO1).

For the second, restrict pairs to the first positive plateau
with \(s\in[13\mathcal R/10,8\mathcal R/5]\),
\(x=(s,u)\), \(y=(s+\lambda,v)\), \(\lambda\in[1/2,1]\) and
\(u,v\in[0,h]\). These are both changed points and have
\(d(x)\cdot d(y)=2\). Also
\(|y|^2-|x|^2\ge\mathcal R\),
\(w(y)\ge1/2\), and
\[
 w((x+y)/2)-w(y)
 \ge w(y)\eta(|y|^2-|x|^2)/2\ge\eta\mathcal R/4 .
\]
The Gaussian density on this pair set exceeds \(1/16\).
Integration therefore gives a positive contribution of at least
\(3\eta\mathcal R^2h^2/640\). All same-sign pair contributions
are nonnegative. Pairs of opposite sign have tangent separation
at least \(\mathcal R\), and the two areas are at most
\(h\mathcal R\) and \(2h\mathcal R\). In both endpoint orders their
absolute contribution is less than
\(2h^2\mathcal R^2e^{-\mathcal R^2/2}
 \le\eta\mathcal R^2h^2/1000\).
This gives the second line of (LO1).

### Exact diagonal and difference terms for a binary graph

For a fixed tangential pair, define
\[
 K(u,v)=\phi(u-v)e^{-\eta((u+v)/2)^2},\qquad
 N(p,q)=\iint K(u,v)
          |1_{\{u>p\}}-1_{\{v>q\}}|\,du\,dv.
\]
For \(\eta>0\) the integrals are finite. The mixed derivative of
\(N\) equals \(-2K(p,q)\), so
\[
 N(p,q)-\tfrac12(N(p,p)+N(q,q)) =
           \iint_{[\min(p,q),\max(p,q)]^2}K(u,v)\,du\,dv .
\]
For a diagonal normal threshold the derivative is
\(2\int K(p,v)(1_{\{v>p\}}-1_{\{v<p\}})\,dv\). At this fixed \(p\),
the completed-square mean in \(v\) is
\((1-\eta/2)p/(1+\eta/2)\), and its standard deviation is
\((1+\eta/2)^{-1/2}\). Hence the diagonal shift costs no more
than zero relative to threshold zero and has absolute cost
at most \(2\eta p^2\) for \(0<\eta\le1\), by the normal density
bound and \(\int K(p,v)\,dv\le1\).
For the small normal heights in the construction the positive
square integral is at least \(\frac14(p-q)^2\).
Consequently the weighted binary comparison has a
positive kinetic term at scale \(\int\phi(s-t)(g(s)-g(t))^2dsdt\)
with the tangential midpoint weight retained. The curvature
correction is bounded by \(2\eta\int g(s)^2ds\). For the two
bumps this is \(O(\eta\mathcal R h^2)\), against kinetic scale
\(h^2/\mathcal R\). Its relative size is \(\eta\mathcal R^2\),
not \(\eta\mathcal R^3\).
A proof for unrestricted compact three-label cores must derive an
appropriate exact cancellation before charging the weight error.

For the centered Gaussian midpoint remainder, use reflection and the
weighted tangential calibration in [EP1–EP3](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md).
This gives a relative pinning bound at larger launch scales.
