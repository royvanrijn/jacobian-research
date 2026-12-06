# Metric and Gram constraints for a shared three-label kernel

At \(\rho=199/200\), the retained balanced \(158\)-annulus profile
gives a rotationally invariant kernel with Gaussian agreement above
the simplex by more than \(7.52277205616\cdot10^{-5}\).
The kernel has exact row balance, a unit diagonal and values in
\([0,1]\). It is positive semidefinite. Its disagreement on every
finite collection of points belongs to the cut cone. It also satisfies
every finite three-color clique count inequality, and its three
individual label kernels each come from a consistent Bernoulli
process. A five-point inequality for a shared three-label process
fails with margin \(1/8\).

## The rotationally averaged kernel

Let \(p_i(R)\) be three prescribed circular widths at physical radius
\(R>0\), with sum one pointwise and ordinary Gaussian radial integrals
\(1/3\). On each circle place the arc of width \(p_i(R)\) at a
fixed center for label \(i\), separately for the three labels.
Write \(b_i(x)\) for these indicator functions. The arcs can overlap.
For nonzero \(x,y\), define
\[
  F_i(x,y)=\int_{\mathbb T} b_i(R_\alpha x)b_i(R_\alpha y)\,d\alpha,
  \qquad F=\sum_i F_i,
  \tag{OH1}
\]
where \(R_\alpha\) is rotation by \(\alpha\) turns and \(\mathbb T\)
has probability Haar measure. The origin may be omitted as a
Gaussian null set. All finite configurations below have positive radii.

On any circle pair, \(F_i\) is the intersection size of centered arcs
with the two prescribed widths and relative shift equal to the difference
of the angular coordinates. In particular,
\[
 0\le F(x,y)\le\sum_i\min(p_i(|x|),p_i(|y|))\le1,\qquad
 F(x,x)=\sum_i p_i(|x|)=1.
\]
Gaussian invariance under the same rotation and the balance of each
\(b_i\) give
\[
 \int F_i(x,y)\,d\gamma_2(y)=p_i(|x|)/3,\qquad
 \int F(x,y)\,d\gamma_2(y)=1/3.
\]
Each label kernel is positive semidefinite, since its quadratic
on any finite real coefficient array is
\(\int_{\mathbb T}(\sum_j a_j b_i(R_\alpha x_j))^2d\alpha\).
The same construction proves positive semidefiniteness as a Gaussian
integral operator. It also makes every individual \(F_i\) a genuine
binary process with the prescribed one-point laws: the random process
is \(x\mapsto b_i(R_\alpha x)\), with one common random rotation.

The distance \(d(x,y)=1-F(x,y)\) has the identity
\[
 d(x,y)=\tfrac12\sum_i\int_{\mathbb T}
                |b_i(R_\alpha x)-b_i(R_\alpha y)|\,d\alpha .
 \tag{OH2}
\]
Indeed each bit is binary, and the sums of its three mean occupancies
at both endpoints are one. On any finite vertex set the integrand
for each common value of \(i,\alpha\) is a cut metric
\(\delta_S(x,y)=|1_S(x)-1_S(y)|\), for the subset \(S\) of points
whose \(i\)-th bit is one. Grouping by the finitely many possible
subsets expresses \(d\) as a nonnegative linear combination of
these cut metrics. Thus all homogeneous linear inequalities valid
on the finite cut cone apply, including every triangle inequality.
This proof uses no pointwise one-hot assumption on the three bits.

For a finite clique of \(n=3k+r\) vertices, \(0\le r<3\), write
\(N_i(\alpha)\) for the number of set \(i\) bits at the vertices.
Then \(\sum_i\mathbb E_\alpha N_i=n\), although the total before
averaging can vary. Since \(N_i\) is integer,
\(\binom{N_i}{2}\ge kN_i-k(k+1)/2\).
Consequently
\[
 \sum_{u<v} F(x_u,x_v)
   =\sum_i \mathbb E_\alpha\binom{N_i}{2}
   \ge (3-r)\binom{k}{2}+r\binom{k+1}{2}.
 \tag{OH3}
\]
This is the sharp lower clique count for a three-label partition
of \(n\) vertices. The same label counts prove the usual two-subset
partition inequalities on disjoint vertex groups \(S,T\):
write the count difference for label \(i\) as \(N_{S,i}-N_{T,i}\).
The cross sum minus the two internal sums equals
\[
 \tfrac12\Bigl(|S|+|T|-
              \sum_i\mathbb E(N_{S,i}-N_{T,i})^2\Bigr)
 \le\min(|S|,|T|),
\]
using the integer inequality \(h^2\ge |h|\) and the difference
of the means. Thus these inhomogeneous partition inequalities
also do not enforce a single color at each point.

The governing finite set is the convex hull of agreement vectors of
complete-graph partitions into at most three parts, the three-label
case of the k-partition polytope. The pointwise proof below verifies
the particular inequality used here.
[Chopra and Rao, Facets of the k-partition polytope](https://doi.org/10.1016/0166-218X(93)E0175-X)

## A five-point one-hot inequality

Write \(F_{UV}\) for the agreement probability of two vertices in
one joint random coloring by at most three labels.
For any five vertices \(X,Y,W,Z,T\),
\[
 F_{WX}+2F_{WY}+F_{ZW}-F_{ZX}
       -F_{ZT}-F_{TW}-F_{TX}-2F_{ZY}-2F_{XY}\le1 .
 \tag{OH4}
\]
It suffices to check deterministic equality indicators. If \(X=Y\)
and \(W=X\), the first two terms total three and the last term is
minus two, while \(F_{ZW}-F_{ZX}=0\). If \(X=Y\) and \(W\ne X\),
the only positive term is at most one. For \(X\ne Y\),
if \(W=X\) then \(F_{ZW}-F_{ZX}=0\) and the first two terms
sum to one. If \(W\notin\{X,Y\}\) then the only positive term is at
most one. In the remaining case \(W=Y\), the positive constant two
is reduced by \(F_{ZY}+F_{ZX}\). If \(Z\notin\{X,Y\}\), then
\(T\) agrees with one of \(X,Y,Z\) since there are at most three
labels, so the three terms \(F_{ZT}+F_{TW}+F_{TX}\) still reduce
the value by one. Averaging proves (OH4).

To test (OH4) on the exact \(158\)-annulus fixture, take
\(X,Y,W\) in the interior of a core annulus of widths
\((0,1/2,1/2)\). Use angles \(0,1/2,h\) turns, respectively,
with \(h=1/16\). Take \(Z,T\) in the same interior outer
annulus with widths \((x,(1-x)/2,(1-x)/2)\), at angles \(0,1/2\).
For instance, zero-based annulus 80 has
\(x=287821974649/1099511627776\in(1/4,1/2)\).
The arc overlap formula gives
\[
\begin{gathered}
 F_{WX}=1-2h,\quad F_{WY}=2h,\quad
 F_{ZX}=F_{ZW}=1-x,\\
 F_{ZT}=F_{TW}=F_{TX}=F_{ZY}=F_{XY}=0 .
\end{gathered}
\]
For the mixed pairs, the arcs of widths \(1/2,(1-x)/2\)
are nested at shifts in \([-x/4,x/4]\) and disjoint at shifts
within \(x/4\) of a half turn. The two target points are
antipodal and all three widths are at most \(1/2\).
The left side of (OH4) is \(1+2h=9/8\).
The violation persists in open angular neighborhoods and
in the interiors of the two indicated annuli.

The inner width need not vanish. Give \(X,Y,W\) the widths
\((p,(1-p)/2,(1-p)/2)\) and \(Z,T\) the widths
\((q,(1-q)/2,(1-q)/2)\) at the same five angles as the exact
test. If \(0\le p\le q\le1/2\),
\(3p/2<h<(q-p)/4\), and \(p+q<1-2h\), the inner terms now satisfy
\[
  F_{WX}=1-p-2h,\qquad F_{WY}=2h-p,\qquad F_{XY}=0 .
\]
The mixed near terms are both \(1-q+p\), the mixed far terms
are zero, and \(F_{ZT}=0\). The left side of (OH4) is therefore
\(1+2h-3p>1\). In particular when \(q>7p\) an admissible
choice of \(h\) exists sufficiently close above \(3p/2\).
This permits positive inner widths in the finite obstruction.

## Exact Gaussian objective

For a correlated Gaussian pair \(X_\rho,Y_\rho\), rotational invariance
and Fubini give
\[
 \mathbb E F(X_\rho,Y_\rho)
 =\sum_i \mathbb E b_i(X_\rho)b_i(Y_\rho).
 \tag{OH5}
\]
The right hand side is the independently aligned-arc objective.
The stated finite excess uses the exact ordinary balance and directed
positive polar head of the \(199/200\) fixture. The checker subtracts
the exact simplex value, retaining nonnegative omitted terms for the
lower bound. It verifies an excess above
\(7.52277205616\cdot10^{-5}\) using polar degree \(2800\)
and angular frequency \(112\).
[Exact profile and existing directed proof](THREE_CELL_SIGNED_TWO_MODE_NO_GO_995.md#the-retained-balanced-profile)
· [Checker](check_three_cell_signed_two_mode_no_go_995.py)
· [Exact annular widths](three_cell_signed_two_mode_no_go_995.json)

This obstruction concerns the relaxation defined by the listed conditions.
The Gaussian value of an ordinary three-cell partition with these widths
requires the same one-hot labeling in each finite configuration,
including (OH4).


## Integrating the cut against angular box deficits

For any ordinary partition \(A\) with the fixture's radial widths,
write \(F^A_{tu}(\theta)\) for its rotation- and reflection-averaged
agreement at radial coordinates \(t=|X|^2/2,\ u=|Y|^2/2\) and angle
difference \(\theta\) turns. Use \(F^*_{tu}\) for (OH1).
The reflection makes \(F^A_{tu}\) even in \(\theta\), as is \(F^*_{tu}\).
Both kernels have the same angular mean \(\sum_i p_i(t)p_i(u)\).
Circular rearrangement for a box kernel, applied separately to each
label, yields the nonnegative cumulative box deficits
\[
  G_{tu}(s)=\int_0^s
            (F^*_{tu}(\theta)-F^A_{tu}(\theta))\,d\theta\ge0
             \qquad(0\le s\le1/2).
\]
The two boundary values of \(G_{tu}\) vanish. At the angular
concentration \(a=2\rho\sqrt{tu}/(1-\rho^2)\), the angular gain
deficit and derivative weight are consequently
\[
  L_{tu}=2\int_0^{1/2} w_a(\theta)G_{tu}(\theta)\,d\theta,\qquad
  w_a(\theta)=2\pi a\sin(2\pi\theta)e^{a\cos(2\pi\theta)} .
 \tag{OH6}
\]
[Circular rearrangement, Christ and Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368)

Take the all-zero-first-width core pool \(C\) consisting of zero-based
fixture annuli 24 through 30, and the outer pool \(O\) consisting of
annulus 80. The three inner vertices \(X,Y,W\) have radii sampled
from \(C\), and the two outer vertices \(Z,T\) from \(O\).
Radii are drawn independently inside the indicated pools. If
\(x\) is the first width on annulus 80, put \(h=x/6\),
\(\epsilon=h/8\) and \(v=\epsilon/4\). Choose nominal angles
\[
  \theta_X=0,\quad\theta_Y=\tfrac12-\epsilon,\quad
  \theta_W=h,\quad\theta_Z=2\epsilon,\quad
  \theta_T=\tfrac12-3\epsilon
\]
and perturb each vertex angle independently by a uniform variable
on \([-v,v]\). A simultaneous uniform rotation and independent
common reflection implement the angular kernel \(F^A\).

The altered angles keep the absolute relative shifts of all nine
pairs in (OH4) strictly between zero and \(1/2\).
For \(F^*\) the two nonzero mixed terms \(F^*_{ZW}\) and \(F^*_{ZX}\)
remain identically \(1-x\); the other mixed terms and \(F^*_{ZT}\)
stay zero. This uses the same plateaus as the exact five-point test.
The three inner terms stay in linear pieces and the angular
perturbations have mean zero. Consequently the expected left side of
(OH4) on \(F^*\) is exactly \(1+2h\), independent of the sampled
radii. For the genuine kernel \(F^A\) its expected value is at most
one.

For a pair \(e\) of vertices in the cut, its angle density
\(\phi_e\) is triangular on an interval \(J_e\) of half-width \(2v\).
With \(w_e^-\) a positive lower bound for \(w_a\) over that support
and the two radial pools, integration by parts gives
\[
 \left|\int_{J_e}\phi_e(\theta)
                  (F^*_{tu}(\theta)-F^A_{tu}(\theta))\,d\theta\right|
   =\left|\int_{J_e}\phi_e'(\theta)G_{tu}(\theta)\,d\theta\right|
   \le \frac{L_{tu}}{8v^2w_e^-}.
 \tag{OH7}
\]
The last step uses \(|\phi'_e|\le1/(4v^2)\), nonnegative \(G_{tu}\)
and (OH6). In particular the five-point condition gives a homogeneous
linear inequality in the box deficits, with nonzero right side \(2h\).

Let \(A_{CC}, A_{CO}, A_{OO}\) sum \(|c_e|/(8v^2w_e^-)\)
over the cut's pairs of the indicated type, with \(c_e\) the
coefficient in (OH4). For the radial sampling use independent
normalized restrictions of \(e^{-\rho^2t/d}e^{-t}dt\)
to the pools, where \(d=1-\rho^2\); write \(\bar L_{CC}\),
\(\bar L_{CO}\), \(\bar L_{OO}\) for the corresponding means
of \(L_{tu}\). The five-point comparison and (OH7) give
\[
 A_{CC}\bar L_{CC}+A_{CO}\bar L_{CO}+A_{OO}\bar L_{OO}\ge2h .
\]
If \(W_C,W_O\) are the two unnormalized sampling masses, then
the full Gaussian alignment deficit is at least
\[
 \frac1d\big(W_C^2\bar L_{CC}+2W_CW_O\bar L_{CO}
                     +W_O^2\bar L_{OO}\big)
 \ge \frac{2h}{d}
        \min\!\left\{\frac{W_C^2}{A_{CC}},
                      \frac{2W_CW_O}{A_{CO}},
                      \frac{W_O^2}{A_{OO}}\right\}.
 \tag{OH8}
\]
The first inequality keeps the four ordered pool products and
uses the nonnegative angular deficits on every other pair.

The replay checks (OH8) by enclosing the sine at both endpoints
of each angular support and the cosine at its right endpoint,
with the concentration range for the two pools.
The sampling mass of a pool with survival-coordinate endpoints
\(s_{\rm hi},s_{\rm lo}\) is
\(d(s_{\rm hi}^{1/d}-s_{\rm lo}^{1/d})\).
The resulting directed lower bound on
\(U_\rho(p)-S_\rho(A)\) exceeds \(4.6\cdot10^{-15}\)
for every ordinary realization of the retained profile.
The certified angular debit is positive but several orders of
magnitude below the aligned gain in (OH5).

    .venv/bin/python -B research/plurality-stability/check_three_cell_one_hot_box_penalty_995.py

[Directed box penalty checker](check_three_cell_one_hot_box_penalty_995.py)
