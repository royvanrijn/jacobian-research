# Angular compatibility shared across radii

A single circular slice participates in every radial pairing. Optimizing
each pairing separately discards this constraint. This note retains it in
two ways: an exact rank-one first-moment optimization at arbitrary masses,
and a global finite-angular-order envelope with an explicit uniform error.
Neither result closes the all-positive-correlation simplex inequality.

The rank-one bound detects a finite-amplitude obstruction invisible to
every separately optimized pair envelope. For slices that split the circle
equally between two labels, with all three label pairs present, pairwise
alignment is possible for each pair but impossible simultaneously. The
weighted loss has a closed formula, and is stable under integrated mass
errors. The higher-order envelope converges uniformly over **all** mass
profiles, rather than only quadratically near balanced masses. Its global
moment optimization still has to be bounded to finish the direct proof.

These are written analytic results with internal checking only. There is
no claim of independent replay, formal verification or external review.

## GAC1. The first-mode comparison before pairwise relaxation

Use \(d\nu(t)=e^{-t}dt\), \(r=\sqrt{2t}\),
\(d\sigma=d\theta/(2\pi)\), and the definitions of DG15/DG26 in
the [direct comparison](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md).
For an ordinary planar partition write \(p_i(t)\) for its circular
masses and

\[
 u_i(t)=\int_{A_i(t)}(\cos\theta,\sin\theta)d\sigma,
 \qquad a_i(t)=\frac{\sin(\pi p_i(t))}{\pi}.
\]

Then \(\sum_i u_i=0\), \(|u_i|\le a_i\), and

\[
 \Delta(t,s)=\sum_i a_i(t)a_i(s)-\sum_i u_i(t)\cdot u_i(s)\ge0.
 \tag{GAC1}
\]

The proof of DG6, before replacing the actual moment deficit by
\(\Gamma\), gives

\[
 S_\rho(A)-S_\rho(T)\le U_\rho(p)-\iint V_\rho(t,s)\Delta(t,s)d\nu(t)d\nu(s),
 \tag{GAC2}
\]

where \(U_\rho(p)=\sum_i q_\rho(p_i-1/3)\), and, with
\(d=1-\rho^2\), \(\kappa=\rho^2/d\), \(v=2\rho\sqrt{ts}/d\),

\[
 V_\rho(t,s)=d^{-1}v e^{-\kappa(t+s)-v}.
\]

This uses the inspected Corollary A.3 of
[Heilman, arXiv:2608.00333v1](https://arxiv.org/html/2608.00333v1)
and the nonnegative monotone remainder in the circular rearrangement
argument of DG6. The latter imports
[Friedberg--Luttinger, Theorem I, printed pp. 1--2, (2)--(5)](https://digital.library.unt.edu/ark:/67531/metadc1025197/m2/1/high_res_d/4446751.pdf).
No arc assumption on the actual slices is imposed.

There is a global rank-one minorant, without a radial cutoff:

\[
 V_\rho(t,s)\ge c_\rho h_\rho(t)h_\rho(s),\qquad
 c_\rho=\frac{2\rho}{d^2},\qquad
 h_\rho(t)=\sqrt t\,e^{-\rho t/(1-\rho)}.
 \tag{GAC3}
\]

Indeed \(2\sqrt{ts}\le t+s\), and
\(\kappa+\rho/d=\rho/(1-\rho)\). The nonnegativity of
\(\Delta\), not an operator-order assertion about this minorant, is
what permits its use. The weight is integrable, with
\(\int h_\rho d\nu=\sqrt\pi(1-\rho)^{3/2}/2\).

## GAC2. Exact global rank-one moment loss

Let \(w\ge0\) be any integrable radial weight, and put
\(W=\int w\,d\nu\), \(A_i=\int w a_i\,d\nu\). Define

\[
 \mathfrak D_w(p)=\sum_i A_i^2-
 \sup_{F:\,\sigma(F_i(t))=p_i(t)}
            \sum_i\left|\int w(t)u_{F,i}(t)d\nu(t)\right|^2.
 \tag{GAC4}
\]

The supremum ranges over ordinary measurable circular partitions at all
radii with the prescribed masses. It uses the **same** slice in every
pairing. It is finite and nonnegative by (GAC1). It admits the following
two-dimensional compact optimization, at arbitrary measurable masses.

Let \(H=\mathbf1^\perp\subset\mathbb R^3\), with orthonormal basis
\((1,-1,0)/\sqrt2,(1,1,-2)/\sqrt6\). For a positive semidefinite
\(2\times2\) matrix \(B\) of trace one, choose vectors
\(v_1,v_2,v_3\in\mathbb R^2\) whose Gram matrix is the extension of
\(B\) to \(H\). Thus \(\sum_i v_i=0\) and \(\sum_i|v_i|^2=1\).
Set

\[
 s_p(B)=\min_{\lambda\in\mathbb R^2}
                    \sum_i a_i(p)|v_i-\lambda|.
\]

The value is independent of the orthogonal factor chosen for the vectors.
Then

\[
 \boxed{\quad
 \mathfrak D_w(p)=\sum_i A_i^2-
 \left[\max_{B\succeq0,\,\operatorname{tr}B=1}
                    \int w(t)s_{p(t)}(B)d\nu(t)\right]^2.
 \quad}                                                        \tag{GAC5}
\]

The matrix region is the closed disk, using
\(B=\tfrac12\left(\begin{smallmatrix}1+x&y\\y&1-x\end{smallmatrix}\right)\),
\(x^2+y^2\le1\). The inner minimization is the convex weighted
geometric-median problem for three points. It may be restricted to their
convex hull. Boundary masses and singular matrices are included; if all
caps vanish, the support value is zero.

Here is a proof, including realizability of the support. For fixed masses
let

\[
 \mathcal K_p=\{(u_1,u_2,u_3):\sum_i u_i=0,\ |u_i|\le a_i(p)\}.
\]

The support of this compact convex body is attained by actual circular
partitions. If all masses are positive, every extreme point of
\(\mathcal K_p\) has at least two saturated caps: otherwise keep the
single saturated vector fixed and perturb the other two by opposite
small vectors, or perturb any two when no cap is saturated. For two
saturated caps, say \(i,j\), closure and the third cap imply that their
smaller angular separation is at least \(\pi(p_i+p_j)\). This follows
from the cosine law
\((a_k^2-a_i^2-a_j^2)/(2a_i a_j)=-\cos(\pi p_k)\).
Two arcs of masses \(p_i,p_j\) centered in these directions are therefore
disjoint. Their complement has the prescribed third mass and exactly
the required third moment. If one mass is zero, the body is a disk of
opposite vectors and its extreme points are complementary arcs. If one
mass is one, every cap is zero. Thus all support maxima are physically
realizable. This argument needs only the extreme points, not an assertion
that the entire norm-cap body is an ordinary moment set.

For fixed vectors \(v_i\), its support equals
\(\min_\lambda\sum_i a_i|v_i-\lambda|\). The upper bound follows
by subtracting \(\lambda\cdot\sum_i u_i=0\). At a minimizing
\(\lambda\), the subgradient condition gives vectors
\(u_i=a_i(v_i-\lambda)/|v_i-\lambda|\) for nonzero differences,
and \(|u_i|\le a_i\) for zero differences, whose sum is zero.
They attain the upper bound. This also proves the formula at vanishing
caps and coincident points.

Dualize the Frobenius norm of the integrated moment matrix. The dual
matrix can be centered on \(H\), have unit norm, and be factored through
the Gram matrix \(B\) above. Since the radial slices can be chosen
independently for this linear support problem, its supremum is
\(\int w s_{p(t)}(B)d\nu\). The measurable step can be checked without
a selection theorem: two arcs and their complement are described by a
finite choice of the complementary label and orientation, one rotation,
and a separation in \([\pi(p_i+p_j),\pi]\). Their moments depend
continuously on these parameters and on \(p\). Enumerate rational
rotations and normalized separations and select the first whose support
value is within \(\epsilon\) of the maximum. The resulting endpoints
are measurable in \(t\), preserve the masses exactly, and lose at most
\(\epsilon W\). Let \(\epsilon\downarrow0\).
The support value is continuous in \(p,B\) by this compact arc
parametrization, and bounded uniformly. Dominated convergence therefore
gives the maximum on the compact matrix disk. Squaring the resulting
norm supremum proves (GAC5).

The unsquared objective on the matrix disk is concave, so this is a convex
optimization problem. In fact, with \(\mathcal G_a\) the positive
semidefinite Gram matrices on \(H\) whose extended diagonal is bounded
by \(a_i^2\),
\(s_p(B)=\max_{C\in\mathcal G_a}
 \operatorname{tr}[(C^{1/2}BC^{1/2})^{1/2}]\).
The function in this maximum is jointly concave: it equals
\(\tfrac12\inf_{X\succ0}[\operatorname{tr}(XC)
                         +\operatorname{tr}(X^{-1}B)]\),
an infimum of linear functions of \((C,B)\).
The identity follows by completing the matrix square for positive definite
matrices and then by approximation for singular matrices. Maximizing a
jointly concave function over the fixed convex region \(\mathcal G_a\)
preserves concavity in \(B\), by testing convex combinations of its
maximizers. Integration against \(w\ge0\) preserves it as well.

There is also a direct certificate requiring no optimization over actual
angular sets. For any measurable positive definite matrix field \(X(t)\)
on \(H\), extend it by zero on \(\mathbf1\) and put
\(\lambda_i(X)=2X_{ii}+X_{jk}\), with distinct \(i,j,k\). Define

\[
 C_X=\int w\sum_i\lambda_i(X(t))_+a_i(t)^2d\nu(t),\qquad
 D_X=\int wX(t)^{-1}d\nu(t).
\]

If these integrals are finite, then

\[
 \mathfrak D_w(p)\ge
              [\sum_i A_i^2-C_X\lambda_{\max}(D_X)]_+.
 \tag{GAC5a}
\]

Indeed the squared matrix norm inequality gives, for every unit dual
matrix with Gram \(B\),
\(2\langle V,u(t)\rangle
 \le\operatorname{tr}(X(t)G_u(t))+
                             \operatorname{tr}(X(t)^{-1}B)\).
For a closing triple the first trace is
\(\sum_i\lambda_i(X)|u_i|^2
 \le\sum_i\lambda_i(X)_+a_i^2\), as in DG32--DG34.
Integrating and maximizing over \(\operatorname{tr}B=1\) bounds the
norm supremum by \((C_X+\lambda_{\max}(D_X))/2\).
Replace \(X\) by \(zX\) and minimize over \(z>0\) to get its
square at most \(C_X\lambda_{\max}(D_X)\). The zero case follows by
letting \(z\) tend to the appropriate endpoint. Exact cap-Gram supports,
when available, can replace the positive-part upper support in \(C_X\).
Piecewise constant positive matrices therefore give finite explicit
certificates for a shared-radius loss, including at arbitrary amplitudes.

One such certificate has a closed formula involving only radial integrals.
Choose a measurable label \(k(t)\), and let \(E_e\) be the three
sets where its complementary label pair is \(e\). Write
\(m_e=\int_{E_e}w\,d\nu\), \(W=\sum m_e\), and define

\[
 H_w=\int w\sum_i a_i^2d\nu,\quad
 E_w=\frac32\int w a_{k(t)}^2d\nu,\quad
 \Omega=\sum_e m_e^2-\sum_{e<f}m_em_f,\quad
 d_\pm=(W\pm\sqrt\Omega)/2.
\]

Then

\[
 \mathfrak D_w(p)\ge
 \left[\sum_i A_i^2-
       \inf_{q\ge1}(H_w-E_w+qE_w)(d_++d_-/q)\right]_+.
 \tag{GAC5b}
\]

For the proof, let \(P_e\) project onto
\((e_i-e_j)/\sqrt2\) in \(H\), and choose
\(X(t)=P_e+q(I_H-P_e)\) on \(E_e\). Its three trace coefficients
are \(1,1,(3q-1)/2\), the last at label \(k\); all are positive.
Consequently \(C_X=H_w+(q-1)E_w\), and
\(D_X=(1-1/q)\sum m_eP_e+(W/q)I_H\).
The two eigenvalues of \(\sum m_eP_e\) are \(d_+,d_-\): the
three doubled projector angles are separated by \(2\pi/3\), whose
cosine is \(-1/2\). Thus \(\lambda_{\max}(D_X)=d_++d_-/q\),
and (GAC5a) proves the claim.

Choosing \(k(t)\) to minimize its cap gives
\(0\le E_w\le H_w/2\). With \(H_0=H_w-E_w\), the infimum is

\[
 \begin{cases}
 (\sqrt{H_0d_+}+\sqrt{E_wd_-})^2,
                           &H_0d_-\ge E_wd_+,\\
 H_wW,                     &H_0d_-<E_wd_+ .
 \end{cases}
 \tag{GAC5c}
\]

This is the minimum of \(H_0d_++E_wd_-+E_wd_+q+H_0d_-/q\)
on \(q\ge1\), including its endpoint limits when a factor is zero.
On the half-mass family below, equal weighted type masses make (GAC5b)
sharp. In general
it is an explicit common-slice correction at every amplitude, without
solving the disk optimization. Its positivity or size relative to the
radial scalar form must still be checked on the profile being bounded.

The [two-slice moment analysis](THREE_CELL_EXACT_ANGULAR_MOMENT_ENVELOPE.md)
also identifies the norm-cap supports and an interior three-radius
transport obstruction. Formula (GAC5) keeps all radii in one optimization
and includes boundary masses, rather than optimizing their pairings
independently.

For any nonnegative valid pair penalty \(\gamma(p,q)\le\Delta\),
including DG26, one has

\[
 \mathfrak D_w(p)\ge\iint w(t)w(s)\gamma(p(t),p(s))d\nu(t)d\nu(s).
 \tag{GAC6}
\]

This follows by integrating the actual deficit and then taking the infimum
over the common slices. Combining (GAC2)--(GAC6), with \(w=h_\rho\), gives
the globally valid improvement

\[
\begin{split}
 S_\rho(A)-S_\rho(T)\le U_\rho(p)
 &-\iint(V_\rho-c_\rho h_\rho\otimes h_\rho)(t,s)
                         \gamma(p(t),p(s))d\nu(t)d\nu(s)\\
 &-c_\rho\mathfrak D_{h_\rho}(p).
\end{split}
 \tag{GAC7}
\]

It is at least as strong as subtracting \(\iint V_\rho\gamma\),
at every feasible amplitude. For a localized version, replace
\(h_\rho\) by its restriction to any measurable radial set in
(GAC3)--(GAC7). There is no stationarity or angular-shape hypothesis.

### Exact block prices for the shared first harmonic

For a width profile constant on finitely many radial panels with
positive weights \(\mu_j=\int_{E_j}w\,d\nu\), put \(a^j=a(p|_{E_j})\).
Use the exact cap supports \(s_{a^j}\) in
[(AM1)](THREE_CELL_EXACT_ANGULAR_MOMENT_ENVELOPE.md#exact-support-functions-for-closing-triples).
For matrices \(X_j\succ0\) on the centered label plane set
\[
  C(X)=\sum_j\mu_j s_{a^j}(X_j),\qquad
  d(X)=\lambda_{\max}\!\left(\sum_j\mu_j X_j^{-1}\right).
\]
The shared harmonic loss in (GAC5) satisfies
\[
  \mathfrak D_w(p)
  =\sum_i A_i^2-\inf_{X_j\succ0} C(X)d(X).
  \tag{GAC5d}
\]
The cap support formula also holds with zero widths.

To prove this, use the fidelity form of (GAC5). Its unsquared
maximum \(M\) is over one common \(B\succeq0\) with
\(\operatorname{tr}B=1\) and one \(C_j\in\mathcal G_{a^j}\) per panel.
The matrix variational identity gives
\[
  2M=\sup_{B,(C_j)}\inf_{(X_j\succ0)}
      \sum_j\mu_j\left[\operatorname{tr}(X_j C_j)
                       +\operatorname{tr}(X_j^{-1}B)\right].
\]
The supremum side is compact and convex and the expression is
continuous and affine in those variables. It is continuous and
convex on the product of positive definite cones. For the inverse
term, the identity
\(v^{\mathsf T}X^{-1}v=\sup_z(2v\cdot z-z^{\mathsf T}Xz)\)
gives convexity and the trace with \(B\succeq0\) is a nonnegative
sum of such terms.
[Sion's one-compact-set minimax corollary](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf)
interchanges the two optimizations. The supremum over the \(C_j\)
now gives \(C(X)\) and the supremum over the common \(B\) gives
\(d(X)\). Replacing all \(X_j\) by \(zX_j\), \(z>0\), minimizes
\(zC(X)+d(X)/z\) to \(2\sqrt{C(X)d(X)}\), with a limiting
interpretation when the product vanishes. This yields (GAC5d).

A fixed block matrix field \(X\) from this optimization gives a
pointwise price valid for **every** measurable width profile. Let
\(b\in\mathbb R^3\) and extend \(X_j\) as a constant on \(E_j\).
The tangent inequality \(\sum A_i^2\ge 2b\cdot A-|b|^2\)
and (GAC5a) with the exact cap support give
\[
 \mathfrak D_w(p)\ \ge\
 -|b|^2+\int w(t)
       \big[2b\cdot a(p(t))-d(X)s_{a(p(t))}(X(t))\big]\,d\nu(t).
 \tag{GAC5e}
\]
At a finite-panel reference choose \(b=A\). The supremum of
these prices over \(X\) then recovers the exact shared first-harmonic
loss at that profile. For other widths the same fixed price stays
valid, including on the boundary of the width triangle. This allows
the angular charge to enter a priced radial comparison inside
the same pointwise width maximum, when its kernel share has been
allocated to the first harmonic. A strict upper bound on the resulting
combined radial and angular price for a complete head region still
needs to be verified.

## First angular loss from radial block moments

The full rank-one optimization in (GAC5) can be bounded using
only integrals of the three sine caps on a finite radial partition.
This gives a direct compatibility term for a comparison already
tracking angular moments.

Use \(d\mu=w\,d\nu\), \(A_i=\int a_i\,d\mu\) and a finite
measurable partition \(\{E_j\}\) of the radial domain. Assume
first that \(A_i>0\) for each label. Put
\[
 b_{ji}=\int_{E_j}a_i\,d\mu,\qquad
 s_{ji}=\frac{b_{ji}}{A_i},\qquad S_j=\sum_i s_{ji},
 \qquad M=\sum_{j:S_j>0}\frac{s_js_j^{\mathsf T}}{S_j}.
\]
Define \(K(A^2)\) to be the centered Gram matrix with diagonal
\(A_i^2\). Its off-diagonal entry \(ij\) equals
\((A_k^2-A_i^2-A_j^2)/2\) for the third label \(k\).
The \(a_i\) satisfy the triangle inequalities at each radius, so
the \(A_i\) do too and \(K(A^2)\) is positive semidefinite.

For \(i,j,k\) distinct set
\(\lambda_i=M_{ii}-M_{ij}-M_{ik}+M_{jk}\). Then the full
compatibility loss satisfies
\[
 \boxed{
 \mathfrak D_w(p)\ \ge\
 \frac{\operatorname{tr}(M K(A^2))}{1+\max_i\lambda_i}
 \ \ge\ \frac25\operatorname{tr}(M K(A^2)).
 }
 \tag{GAC26}
\]
If one averaged cap vanishes the loss is zero. Indeed only
two labels can have nonzero caps and these agree pointwise.
Opposite first-moment directions for these labels realize
the independently centered first-mode value.

To prove (GAC26), write \(v_{ji}=\int_{E_j}u_i\,d\mu\),
\(v_i=\sum_j v_{ji}\), and \(d_i=A_i^2-|v_i|^2\ge0\).
The circular norm caps imply \(|v_{ji}|\le b_{ji}\), and
\(\sum_i v_{ji}=0\) holds on every block. Expanding the centered
squares gives
\[
 \sum_{j:s_{ji}>0}\frac{|v_{ji}-s_{ji}v_i|^2}{s_{ji}}
     =\sum_{j:s_{ji}>0}\frac{|v_{ji}|^2}{s_{ji}}-|v_i|^2
     \le d_i .
\]
Weighted Cauchy–Schwarz on each block therefore gives
\[
 \sum_i d_i\ \ge\ \sum_{j:S_j>0}
     \frac{\left|\sum_i s_{ji}v_i\right|^2}{S_j}
     =\operatorname{tr}\big(M K((|v_i|^2)_i)\big).
\]
For a centered Gram matrix with diagonal \(h\) the trace
against \(M\) is \(\sum_i\lambda_i h_i\), by the same
off-diagonal formula. It follows that
\(\sum_i(1+\lambda_i)d_i\ge\operatorname{tr}(M K(A^2))\).
Also \(0\preceq M\preceq I_3\) and \(M\mathbf1=\mathbf1\),
by \(\sum_j s_{ji}=1\) and weighted Cauchy–Schwarz.
Thus \(\max_i\lambda_i\ge0\), since their sum is
\(\tfrac32(\operatorname{tr}M-1)\).
The expression \(\lambda_i=(e_i-e_j)^{\mathsf T}M(e_i-e_k)\)
is at most \(3/2\) by polarization and \(0\preceq M\preceq I_3\).
These facts give both bounds uniformly over the actual first
moments and hence over the supremum in (GAC4).

The matrix \(M\) increases in the positive semidefinite order
under block refinement, again by Cauchy–Schwarz. The version
with the fixed factor \(2/5\) therefore strengthens monotonically.
For any proposed vectors \(z_j\in\mathbb R^3\) a useful
linear minorant of its numerator is
\[
 \operatorname{tr}(M K(A^2))
     \ \ge\ \sum_{j,i}\frac{b_{ji}}{A_i}
          \bigl(2[K(A^2)z_j]_i-z_j^{\mathsf T}K(A^2)z_j\bigr).
 \tag{GAC27}
\]
This follows by completing the square with \(s_j/S_j-z_j\)
in the positive semidefinite matrix \(K(A^2)\). Once the
three \(A_i\) are fixed or enclosed away from zero, the right
side gives a linear price on the block sine moments. A single
set of block moments must be used for every coefficient.
[GAC4–GAC5](#gac2-exact-global-rank-one-moment-loss)

For a Gaussian application take the rank-one minorant (GAC3)
and normalize \(d\mu\) to \(\operatorname{Gamma}(3/2,1-\rho)\).
The resulting factor multiplying (GAC26) is
\(\pi\rho(1-\rho)^3/[2(1-\rho^2)^2]\).
The first angular term can be separated from the full
independently aligned-arc objective, because
\(e^{a\cos\theta}-a e^{-a}\cos\theta\) is nonincreasing with
angular distance on \([0,\pi]\).
The circular rearrangement bound applies to this remainder.
It follows that the displayed multiple of (GAC26) can be
subtracted directly from the independently aligned value.
[Monotone remainder in Corollary A.3](https://arxiv.org/html/2608.00333v1)

A common version holds on every \(0<\alpha\le\rho\le\beta<1\).
Use the same probability law
\(\mu_\beta=\operatorname{Gamma}(3/2,1-\beta)\) and the same
blocks at all rates. The factor may be replaced by
\[
             \frac{\pi\alpha(1-\beta)^3}{2(1-\alpha^2)^2}.
\]
Indeed \(2\rho/(1-\rho^2)^2\) is increasing and
\(\sqrt t\,e^{-\rho t/(1-\rho)}\) is decreasing in \(\rho\)
for \(t>0\). This allows the same block penalty to be
charged throughout an interval comparison.

The cut \(e^{-t}=\rho\) gives two radial blocks.
With only these two block moments, a directed check excludes
the two known aligned-arc obstructions at \(.9613\) and
\(.963\). The respective ordinary stability deficits exceed
\(3.43\cdot10^{-7}\) and \(5.27\cdot10^{-7}\).
The replay uses the same fixed profiles, the exact polar tail,
and incomplete gamma block masses including the unbounded block.
These conclusions apply to all angular realizations of the two
width profiles.
[Exact profiles and comparison](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)
· [Two-block checker](check_three_cell_block_angular_caps.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_block_angular_caps.py

## GAC3. A sharp loss invisible to every pair envelope

Suppose each circular mass vector is one of
\((1/2,1/2,0),(0,1/2,1/2),(1/2,0,1/2)\).
Let \(E_{12},E_{23},E_{31}\) denote these three types, and put
\(m_e=\int_{E_e}w\,d\nu\), \(M=\sum_e m_e\),
\(m_{\max}=\max_e m_e\). Then

\[
 \boxed{\quad
 \pi^2\mathfrak D_w(p)
    =M^2-2\sum_e m_e^2+(2m_{\max}-M)_+^2
    \ge3\min_e m_e^2.
 \quad}                                                       \tag{GAC8}
\]

To prove it, orient the three type vectors cyclically as
\(b_{12}=e_1-e_2,b_{23}=e_2-e_3,b_{31}=e_3-e_1\).
Every slice moment matrix has form \(b_e\otimes z(t)\),
\(|z(t)|\le1/\pi\). Its integrated type vectors \(Z_e\) satisfy
\(|Z_e|\le m_e/\pi\), and its squared norm is
\(3\sum_e|Z_e|^2-|\sum_e Z_e|^2\).
This convex quadratic has a maximizer with each norm saturated: with
the other two vectors fixed, maximize over the closed disk and choose
a boundary point. For fixed lengths the smallest resultant in a plane
is \((2m_{\max}-M)_+/\pi\). The maximizing value is consequently
\([3\sum m_e^2-(2m_{\max}-M)_+^2]/\pi^2\).
It is attained by constant halfplane slices of each type with the
corresponding moment directions. The independent cap norm is
\((M^2+\sum m_e^2)/\pi^2\), giving equality in (GAC8).

For the lower bound, order \(m_1\ge m_2\ge m_3=s\).
If \(m_1\ge m_2+s\), the expression is \(4m_2s\ge4s^2\).
Otherwise write \(m_2=s+x,m_1=s+y\), with
\(0\le y-x\le s\). The expression becomes
\(3s^2+2s(x+y)-(x-y)^2\ge3s^2\).

In contrast, every pair of these profiles attains the independently
aligned arc envelope for any nonnegative symmetric decreasing circle
kernel. Identical types use identical complementary halfcircles.
Different types have exactly one common nonempty label; align that
halfcell and all other matched terms vanish. Thus every separately
optimized pair deficit is zero, including the higher polynomial pair
deficits of RMA6. Nevertheless the common-slice deficit in (GAC8) is
positive whenever all three weighted types occur. For
\(m_e=M/3\), it is \(M^2/(3\pi^2)\), one quarter of the
independent integrated cap envelope. This is a limitation of pairwise
optimization, not a counterexample to simplex optimality.

The bound is robust at arbitrary amplitudes. For any mass profile \(p\)
and any three-type reference \(p^0\), let
\(\epsilon=\int w|p-p^0|_1d\nu\), and compute \(m_e\) from the
reference. Then

\[
 \mathfrak D_w(p)\ge
 \left[\frac{M^2-2\sum m_e^2+(2m_{\max}-M)_+^2}{\pi^2}
                         -\frac{6W}{\pi}\epsilon\right]_+ .
 \tag{GAC9}
\]

For a proof, transfer excess angular mass directly to deficient labels
at each radius. This changes the total indicator \(L^1\) norm by exactly
\(|p-p^0|_1\), hence the Frobenius norm of the moment change by at most
that number. Measurable transfers follow by angular cumulative
quantiles, also when labels vanish. The cap vector has the same
Lipschitz bound, since \(|(\sin\pi p)'/\pi|\le1\).
The per-circle cap norm is at most \(3/(2\pi)\), by JA7, and the
actual moment norm is no larger. Each of the four integrated cap or
moment norms is therefore at most \(3W/(2\pi)\).
The difference of the two squared-cap terms and of the two squared
actual-moment terms is at most \(6W\epsilon/\pi\).
Apply (GAC8) to the transferred reference slices and then take the
infimum over the original actual slices. Nonnegativity gives (GAC9).

For a balanced three-type profile, each \(\nu(E_e)=1/3\).
Since \(h_\rho>0\) almost everywhere, all its weighted type masses
are positive. A uniform explicit bound is available: take
\(a=\log(12/11)\), \(b=\log12\), and
\(h_* =\min(h_\rho(a),h_\rho(b))>0\).
The radial measure outside \([a,b]\) is \(1/6\), and
\(\log h_\rho\) is concave, so \(m_e\ge h_*/6\).
Equations (GAC3) and (GAC8) give a strictly positive actual angular
loss at least \(\rho h_*^2/[6\pi^2(1-\rho^2)^2]\), independently
of the radial arrangement. No comparison with the entire scalar
contribution is inferred from positivity alone.

## GAC4. Global polynomial envelopes at all amplitudes

The pair hierarchy RMA6 optimizes a fresh pair for each \((t,s)\).
Instead define the angular polynomial

\[
 P_{n,v}(z)=e^{-v}\sum_{k=0}^{n}\frac{v^k(1+z)^k}{k!},\qquad n\ge0.
 \tag{GAC10}
\]

Both this polynomial and the remainder \(e^{vz}-P_{n,v}(z)\) are
nonnegative and nondecreasing on \([-1,1]\). Its angular Fourier
degree is at most \(n\), and its Fourier coefficients are nonnegative.
Indeed
\((1+\cos\theta)^k=2^{-k}\binom{2k}{k}
 +2^{1-k}\sum_{m=1}^k\binom{2k}{k-m}\cos(m\theta)\),
by the binomial expansion in \(e^{i\theta/2}\).
Here \(Q_\rho(t,s)=d^{-1}e^{-\kappa(t+s)}\).
Let \(\mathcal C_n(p)\) be the integral of the three independently
aligned-arc pairings for the kernel \(Q_\rho P_{n,v}(\cos\theta)\),
and let

\[
 \mathcal M_n(p)=\sup_{F,G:\,\sigma(F_i(t))=\sigma(G_i(t))=p_i(t)}
       \sum_i\iint Q_\rho P_{n,v}(\cos(\theta-\varphi))
       1_{F_i(t)}(\theta)1_{G_i(s)}(\varphi)
                    d\sigma(\theta)d\sigma(\varphi)d\nu(t)d\nu(s).
 \tag{GAC11}
\]

The same two radial fields \(F,G\) are used throughout the integral.
Both are ordinary; allowing soft partitions has the same supremum.
Circular rearrangement implies \(\mathcal M_n\le\mathcal C_n\).
Writing \(\mathcal C_\infty\) for the full exponential arc bound,
one obtains the global upper bound

\[
 S_\rho(A)-S_\rho(T)\le
 \mathcal E_n(p):=\mathcal C_\infty(p)-\mathcal C_n(p)
                         +\mathcal M_n(p)-S_\rho(T).
 \tag{GAC12}
\]

Only the remainder is rearranged independently. The polynomial part
keeps all angular compatibility across radii.

There is an explicit uniform approximation theorem. Let
\(\mathcal S_\rho(p)\) be the supremum of the actual full Gaussian
stability over ordinary partitions with circular masses \(p\), without
assuming balance. For every \(0<b<1\), put
\(R_b=(1+3b)/(4b)>1\). Then, simultaneously for all measurable
\(p:(0,\infty)\to\Delta_3\) and all \(0<\rho\le b\),

\[
 0\le\mathcal E_n(p)-[\mathcal S_\rho(p)-S_\rho(T)]
          \le\frac4{(1-b)^2}R_b^{-(n+1)}.
 \tag{GAC13}
\]

This is an all-amplitude **error bound**, not a sign theorem for
\(\mathcal E_n\). In particular its upper endpoint can still be
positive, and its global optimization is a genuine remaining problem.

To prove (GAC13), the full positive-correlation Gaussian operator is
positive semidefinite. Its bilinear maximum over two ordinary fields
with the same profile equals \(\mathcal S_\rho(p)\): use
\(2\langle F,T_\rho G\rangle\le S_\rho(F)+S_\rho(G)\),
and test \(F=G\). As \(0\le P_{n,v}\le e^{vz}\), the polynomial
bilinear maximum is no larger than this full maximum.
Conversely the remainder rearrangement in (GAC12) bounds every actual
competitor, so its right side is at least
\(\mathcal S_\rho(p)-S_\rho(T)\).

For the quantitative upper error, the aligned remainder sum is at most
its maximum kernel value times \(\sum_i p_i(t)p_i(s)\le1\).
At \(z=1\), the exponential tail satisfies

\[
 e^{-v}\sum_{k>n}\frac{(2v)^k}{k!}
       \le R_b^{-(n+1)}e^{(2R_b-1)v}.
\]

Put \(c=2R_b-1=(1+b)/(2b)\), so \(c\rho\le(1+b)/2<1\).
Using \(2\sqrt{ts}\le t+s\) again,

\[
 \iint Q_\rho(t,s)e^{cv}d\nu(t)d\nu(s)
 \le\frac{d}{(1-c\rho)^2}\le\frac4{(1-b)^2}.
\]

This proves the stated uniform error, including the whole radial axis
and all angular shapes. No Taylor interchange is used outside a
nonnegative dominated sum.

For completeness these optimization values are well defined. The
prescribed-profile soft feasible sets are weak-star compact; the
conditional mass constraints are closed when tested against arbitrary
bounded radial functions. Both the full Gaussian kernel and the
polynomial kernel are Hilbert--Schmidt at fixed \(\rho<1\): the
latter is pointwise bounded by the nonnegative Mehler kernel, whose
squared Hilbert--Schmidt norm in dimension two is
\((1-\rho^2)^{-2}\). Compactness gives joint weak continuity of
the bilinear form on bounded sets. Fixing one argument, choose an
extreme point of its linear maximizing face and then do the same for
the other. Such extreme points are ordinary. Indeed a fractional
pair of labels on a positive-measure set admits a bounded opposite
transfer with zero angular integral at each radius, by splitting
each atomless angular section into equal halves using its cumulative
measure. This contradicts extremality. The same argument identifies
the full soft self supremum with the ordinary one, or one may use
bilinear maximization and positivity as above.

## GAC5. Finite angular complexity and the unresolved sign

The supremum in (GAC11) can be approached by ordinary pairs whose
slice at almost every radius has at most \(6(n+1)\) switching points.
Add \(\epsilon\sum_i i\int\cos((n+1)\theta)1_{F_i}\) and the same
term for \(G\), integrating over the radial measure. At a maximizing
pair, each slice separately solves its prescribed-mass linear
assignment. The scores before this perturbation are trigonometric
polynomials of degree at most \(n\). Mass prices exist for the active
labels, as in JA2: use a supergradient of the finite concave assignment
value at the relative interior of its mass simplex. Every active pair
contrast after the perturbation has a nonzero harmonic of degree
\(n+1\), hence at most \(2(n+1)\) zeros. Three pairs give the stated
count. The linear perturbation is uniformly bounded by a constant
times \(\epsilon\); letting \(\epsilon\downarrow0\) proves the
approximation assertion. No compactness of the radial endpoint
functions or attainment of this complexity bound in the unperturbed
problem is assumed.

Thus the global comparison has an angular hierarchy with finite
slice complexity and a uniform all-amplitude error, retaining
compatibility lost by pairwise envelopes. The radial optimization
and the sign of (GAC12) remain unresolved. In the finite adverse-mode
decomposition of RMA4, (GAC7) or a higher-order global envelope can
replace the pairwise loss before comparing it with the positive
finite-mode contribution. Positivity of an angular correction,
quadratic directional domination, and uniform approximation error
do not by themselves establish that comparison. The direct global
inequality for all \(0<\rho<1\) remains open.

The [sharp two-mode comparison](THREE_CELL_SHARP_TWO_MODE_ENERGY.md)
now supplies an explicit second-order shared loss. Its one-set energy
formula is exact at every mass, and (TME4) gives a matrix-field certificate
for common first and second moments. The separate quadratic Taylor term
\((1+\cos\theta)^2\) provides the extra nonnegative loss in (TME7),
which can be added to (GAC7) without double counting. On the certified
mass cube the two mode penalties pay for the bounded radial obstruction
at \(3/5\) throughout an explicit amplitude interval. They do not yet
dominate the complete adverse radial space at every feasible amplitude.


## GAC6. Positive polar features with an explicit compatibility hierarchy

Let \(f_i(t,\theta)=1_{A_i(t)}(\theta)\) and
\[
 a_{i,m}(t)=\int e^{-im\theta}f_i(t,\theta)\,d\sigma(\theta),
 \qquad d\mu_n(t)=
 \frac{t^{n/2}e^{-(\kappa+1)t}\,dt}{\Gamma(1+n/2)d^{1+n/2}} .
\]
The following features use the same label functions at every
degree and keep their complex phases:
\[
 S_\rho(A)=d\sum_{n\ge0}\rho^n
 \sum_{\substack{|m|\le n\\m\equiv n\ (2)}}
 \frac{\Gamma(1+n/2)^2}{((n-m)/2)!((n+m)/2)!}
              \sum_i|\mathbb E_{\mu_n}a_{i,m}|^2 .             \tag{GAC14}
\]
To derive the identity, expand the product of the two scalar
exponentials in
\[
 e^{2\rho\sqrt{ts}\cos(\theta-\varphi)/d}
   =\exp(\rho\sqrt{ts}\,e^{i(\theta-\varphi)}/d)
      \exp(\rho\sqrt{ts}\,e^{-i(\theta-\varphi)}/d).
\]
With exponents \(j,k\), take \(n=j+k\) and \(m=k-j\).
The jointly integrated majorant is the same kernel at
zero angle difference, with radial exponential
\(e^{-(t+s)/d}\). It is integrable since
\(2\rho\sqrt{ts}\le\rho(t+s)\) and \(\rho<1\).
Integrating each term gives (GAC14), including the same
positive expansion for any real simplex-valued assignment.
Independently centered arc indicators also satisfy the
identity, with separate fixed phases per label.

Write \(b_{n,m}\) for the factorial ratio in (GAC14).
Log-convexity of the gamma function gives \(b_{n,m}\le1\).
For an actual partition, angular Parseval gives
\(\sum_{i,m}|a_{i,m}(t)|^2=1\). For a fractional partition
the same sum is at most one. For independent arcs with
widths summing to one it is again one, since each
indicator squares to itself. Jensen's inequality under
each \(\mu_n\) therefore bounds the positive tail beyond
\(N\) by
\[
                 \mathcal T_N=(1+\rho)\rho^{N+1}.              \tag{GAC15}
\]
If both remainders lie in \([0,\mathcal T_N]\), their
difference has absolute value at most \(\mathcal T_N\).

There is also a matrix version for ordinary partitions.
For \(a_m=(a_{1,m},a_{2,m},a_{3,m})^{\mathsf T}\), disjointness
and Parseval give
\[
 \operatorname{diag}(p)=pp^{\mathsf T}
            +2\operatorname{Re}\sum_{m\ge1}a_ma_m^*,\qquad
 \mathbf1^{\mathsf T}a_m=0\quad(m\ne0).
\]
For fractional partitions the matrix identity is replaced by
positive semidefinite domination because
\(\operatorname{diag}(f)-ff^{\mathsf T}\succeq0\) pointwise.
Both give a valid upper cap on the matrix of a truncated list.

A further necessary condition uses the trigonometric
moment matrices. Retain coefficients up to \(L\ge N\), with
\(a_{i,-m}=\overline{a_{i,m}}\). At almost every \(t\), impose
\[
          M_i(t)=(a_{i,j-k}(t))_{0\le j,k\le L}\succeq0,
          \qquad \sum_i M_i(t)=I_{L+1}.                        \tag{GAC16}
\]
The conditions follow by integrating each squared
trigonometric test polynomial against \(f_i\).
Retain ordinary radial balance of \(a_{i,0}\) and the matrix
Parseval upper cap for the first \(N\) harmonics. The
latter is a convex quadratic constraint in the retained
coefficients.

The relaxation (GAC16) has a uniform finite realization
error, including for arbitrary prescribed circular masses.
For \(0\le j\le L\) put
\[
 q_j=\sqrt{\frac2{L+2}}\sin\frac{(j+1)\pi}{L+2},\qquad
 q(\theta)=(q_j e^{-ij\theta})_{j=0}^L .
\]
The densities \(q(\theta)^* M_i(t) q(\theta)\) are nonnegative
and sum to one. They preserve
\(a_{i,0}\), and their \(m\)-th coefficients are
\(\alpha_{|m|}a_{i,m}\) with
\(\alpha_m=\sum_{j=0}^{L-m}q_jq_{j+m}\).
Indeed \(\sum_j q_j^2=1\).
Extend the vector \(q_j\) by zero to the integers. With
\(U\) the unit shift, \(2(1-\alpha_m)=\|q-U^mq\|_2^2\).
The triangle inequality gives
\(1-\alpha_m\le m^2(1-\alpha_1)\).
The sine recurrence for \(q\) gives
\(\alpha_1=\cos(\pi/(L+2))\). In particular
\[
 0\le1-\alpha_m^2\le \frac{\pi^2m^2}{(L+2)^2}.
\]
Approximate these fractional densities by ordinary circular
assignments with the same \(p(t)\). In each angular panel
allocate consecutive subintervals of lengths equal to
the three integrated densities. These lengths are measurable
in \(t\), and the approximation error for each coefficient
tends uniformly to zero with the panel diameter. Thus the
attenuated head value is approached by ordinary assignments
with the same radial profile, and is at most their full
stability supremum.

For a sharper estimate of the resulting error, for even
\(n=2s\), \(m=2j\ge0\), use
\[
 \log b_{n,m}
 =\sum_{i=1}^j\log\frac{s-i+1}{s+i}
 \le-\frac{j^2}{s+j}.
\]
For odd \(n=2s+1\), \(m=2j+1\ge1\), the same comparison
to \(b_{n,1}\le1\) bounds the logarithm by
\(-j(j+1)/(s+j+1)\). Hence uniformly
\(b_{n,m}\le \exp(-(m^2-1)/(4(n+1)))\), with \(m=0\)
using the bound one. Maximizing \(m^2\) times this
Gaussian gives \(m^2b_{n,m}\le2(n+1)\).
The matrix Parseval cap has trace at most one after
including the zero mode. Jensen and summation of the
geometric derivative series now show that, for each
prescribed profile, the supremum of the relaxed positive
head plus \(\mathcal T_N\) is a valid upper bound on the
actual supremum with error at most
\[
     \mathcal T_N+
     \frac{2\pi^2(1+\rho)}{(L+2)^2(1-\rho)}.                    \tag{GAC17}
\]
This construction gives an explicit error from angular
compatibility as well as truncation. Maximizing the
resulting positive quadratic head over the convex
moment constraints is still a nonconvex optimization.

### Priced support on a distant moment body

Let \(\Phi\) be the finite weighted complex feature map of
(GAC14), with Euclidean norm interpreted on real and
imaginary parts. For an arbitrary real linear functional
of \(\Phi\), its coefficient scores \(G_i(t,\theta)\)
are finite trigonometric polynomials with explicit radial
coefficients. The exact support of its balanced moment
body is
\[
 \inf_{\beta\in\mathbb R^3}
 \left[\frac13\sum_i\beta_i+
            \iint\max_i(G_i-\beta_i)\,d\sigma\,d\nu\right].
                                                                  \tag{GAC18}
\]
The support of the fixed-profile body instead uses
a separate finite linear price problem at each radius.
Both formulations follow from the finite-dimensional
supporting-hyperplane theorem for the linear assignment value as
a function of its prescribed masses. The balanced vector is interior.
For a fixed profile, at each radius use the relative interior
among the active labels. The integral of the slice support is
measurably attainable up to an arbitrarily small error. Approximate
the scores by angular panel constants, solve the finite transportation
problem with the given slice masses, and choose a lexicographic
optimizer among its finitely many basis solutions. Assign angular
subintervals to attain those panel masses and pass to the limit
in the integral of the scores.

For a distant proof, one may impose finitely many inequalities
\(\int\langle f,T^\ell\rangle\,d\gamma_2\le1-\delta\) from a net of
simplex rotations and label permutations. The constant fractional
assignment is a strictly feasible point for \(\delta<2/3\).
Thus the same exact dual adds nonnegative prices for these bounds,
subtracts the corresponding simplex scores, and adds \(1-\delta\)
times the sum of the prices. The angular support can be integrated
by splitting at the simplex sector boundaries and at pairwise
score crossings on each resulting interval. For any proposed
prices, an upper enclosure of the integral gives a valid bound.

Allowing fractional assignments does not enlarge the finite
moment body, even when imposing these overlap tests. To see
this, fix all the finite moments including masses and overlap
values of a fractional profile. Take an extreme point of
the weak-star compact fiber. If two label densities are
positive on a set of positive measure, they are bounded below
by a common positive number on a smaller set. Divide this
set into more disjoint positive-measure pieces than there are
real linear constraints. A nonzero opposite transfer between
the two labels on those pieces can be chosen to annihilate
all constraints by linear algebra. Both sufficiently small
signs remain feasible, contradicting extremality.

For a rotational net with angular covering radius \(h\) and all
relabelings, the mismatch between adjacent reference tripods is
at most \(3h/(2\pi)\). Hence if the net test distance is at least
\(\delta\), the actual orbit distance is at least
\(\delta-3h/(2\pi)\), using mismatch mass as distance. In particular
one can apply an absolute polar tail only on this separated class,
while the strict local inequality treats the smaller orbit tube.
On a compact interior band, if simplex uniqueness holds, compactness
of maximizing sequences gives a uniform strict stability margin
on every such separated class. For example, take a weak limit
of a hypothetical near-maximizing sequence, allowing a fractional
assignment. The Mehler operator is compact uniformly on such a
band. The limit therefore maximizes. Positivity on nonzero
transfers makes an interior fractional perturbation strictly
improvable in one sign, so a maximizer is ordinary. Uniqueness
makes the limit a simplex. Its indicator norm equals that of the
approximants, hence the convergence is strong and contradicts
the distance bound. The finite support comparison and
(GAC15) can then detect this margin with sufficiently fine features,
angular nets and moment directions. This is a completeness property
of the comparison architecture. The sign of the distant bound
still requires a certificate on each specified band.


## GAC7. First- and second-harmonic bounds on aligned-arc obstructions

Two exactly balanced step profiles give a positive value of the
full independently aligned-arc objective at \(0.97\) and \(0.98\).
The following angular losses prove that every ordinary partition
with either specified profile has stability strictly below the
simplex at its corresponding rate. The profiles are
\(p=(1/3+v,1/3-v,1/3)\) on the rational survival-coordinate
annuli in the retained input.

To obtain a shared first-mode loss, normalize \(h_\rho\,d\nu\)
from (GAC3) to a probability measure. Let \(u_i\) be the actual
first moment, \(a_i=\sin(\pi p_i)/\pi\), \(A_i=\mathbb E a_i\),
and \(U_i=\mathbb E u_i\) in that measure. Choose unit
directions \(v_i\) parallel to \(U_i\) when nonzero and put
\(D=\sum_i(A_i^2-|U_i|^2)\).
Take \(K=\min_i A_i^2/100\). If \(D<K\), then
\(|U_i|\ge\sqrt{A_i^2-K}\). Also
\[
 |a_i v_i-u_i|^2\le2a_i(a_i-v_i\cdot u_i),
 \qquad \sum_i u_i=0.
\]
Use weighted Cauchy--Schwarz on the sum of these errors. It
gives
\[
 D\ge \min\!\left\{K,\,
 \frac{\inf_{|v_i|=1}\mathbb E|\sum_i a_i v_i|^2}
   {2\sum_i \|a_i\|_\infty/(A_i+\sqrt{A_i^2-K})}\right\}.       \tag{GAC19}
\]
Indeed \(D=\mathbb E\sum_i(A_i+|U_i|)(a_i-v_i\cdot u_i)\);
the factor above bounds the Cauchy--Schwarz denominator at
every radius when \(D<K\).

For the retained profiles, \(a_3=a_*\) is constant. Put
\(a=(a_1+a_2)/2\), \(b=(a_1-a_2)/2\), and
\(x=|v_1-v_2|^2\in[0,4]\). Orthogonality of \(v_1+v_2\) and
\(v_1-v_2\) lets us take the best direction of \(v_3\) exactly.
The expectation in (GAC19) minimized over \(v_3\) is
\[
 (4-x)\mathbb E a^2+x\mathbb E b^2+a_*^2
       -2a_*\sqrt{(4-x)(\mathbb E a)^2+x(\mathbb E b)^2}.
\]
An upper tangent \(\sqrt y\le(q+y/q)/2\), \(q>0\), gives a
lower affine function whose minimum uses \(x=0\) or \(4\).
The checker takes \(q\) to cancel the affine slope and
verifies its positivity. The normalization from (GAC3)
multiplies (GAC19) by \(\pi\rho(1-\rho)/(2(1+\rho)^2)\).
For the remaining part of the linear Taylor loss use
\[
 V_\rho=c_\rho h_\rho(t)h_\rho(s)
                 e^{(\rho/d)(\sqrt t-\sqrt s)^2}.
\]
A positive separation between two nonadjacent panels bounds
the excess factor \(e^{(\rho/d)(\sqrt t-\sqrt s)^2}-1\) from
below. Multiply it by the sharp first-moment pair penalty
(DG34), and integrate both panel masses against the same
normalized weight. This does not reuse the rank-one term.
[The exact first-mode caps and sharp pair penalty](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#an-explicit-correction-for-angular-moment-closure)

The quadratic term of the shifted Taylor series gives a separate
loss. For a pair of interior mass vectors \(p,q\) with all
entries below \(1/2\), write \(c_i=\cos(\pi p_i)>0\) and
\(d_i=\cos(\pi q_i)>0\). Let \(E_i,F_i\) be the two
first-moment squared cap deficits. For the cap ratio
\(r_i=\sin(\pi q_i)/\sin(\pi p_i)\), (DG27) gives
\(2\Delta_1\ge\sum_i(r_iE_i+F_i/r_i)\).
The arc second moments have magnitudes equal to their
first caps times \(c_i,d_i\). By (TME2), their squared
second-moment deficits can be negative, but their excesses
are at most \((1-c_i^2)E_i,(1-d_i^2)F_i\).
The weighted AM--GM inequality for the product of the
two actual second-moment magnitudes therefore gives a bound
on their pairing excess above the arc pairing by
\[
 \frac12\sum_i\left[
    r_i(d_i/c_i)(1-c_i^2)E_i+
    r_i^{-1}(c_i/d_i)(1-d_i^2)F_i\right].
\]
The two nonconstant coefficients of \((1+\cos\theta)^2\)
are \(2\) and \(1/2\). Thus its aligned-arc deficit is at least
\[
 \left[2-\frac12\max_i\{(d_i/c_i)(1-c_i^2),
                          (c_i/d_i)(1-d_i^2)\}\right]_+
                \Gamma_{\rm sharp}(p,q).                       \tag{GAC20}
\]
If the coefficient before the positive part is negative,
the rearrangement inequality gives zero. We likewise use zero
outside the checked mass domain. Integrate (GAC20) with the
rank-one lower kernel from (TME6). Its normalized probability
weight is \(\operatorname{Gamma}(2,1-\rho)\) in \(t\), and the
coefficient is \(2\rho^2(1-\rho)/(1+\rho)^3\). The first and
second losses are extracted from different nonnegative
monotone terms of the shifted Taylor series.
[Two-mode moment tradeoff and Taylor extraction](THREE_CELL_SHARP_TWO_MODE_ENERGY.md)

The directed positive polar head and (GAC15) give the following
scoped comparisons. Each first- or two-mode bound applies to
all ordinary partitions with the listed profile. The columns
give upper bounds on their excess stability over the simplex.

| Correlation | Enclosed aligned-arc excess | First mode | Two modes |
| --- | ---: | ---: | ---: |
| \(0.97\) | \([1.3578,1.3622]10^{-8}\) | \(-3.7474\,10^{-8}\) | \(-4.9351\,10^{-8}\) |
| \(0.98\) | \([1.046305,1.046495]10^{-7}\) | \(7.9200\,10^{-9}\) | \(-1.6519\,10^{-8}\) |

The receipt also measures the accumulated harmonic loss for
one ordinary consecutive-arc assignment at each profile.
The slice rotations subtract the average center change
so the three angular phase shifts are
\((\pi v/3,\pi v/3,-2\pi v/3)\).
At \(0.98\), the losses from retaining harmonics through
\(1,2,4,8,16\) are respectively about
\(4.001,5.191,5.440,5.661,5.697\) times \(10^{-7}\).
These losses pertain to this specific assignment, while
(GAC19)--(GAC20) give the uniform comparisons.
On the earlier 28-annulus first-tilt obstruction, the full
independent-arc objective is below the simplex at
\(0.72,0.75,0.80,0.85,0.90,0.95\), with excess between
\(-0.01977\) and \(-0.00953\) in these tests. The earlier
positive bound concerned a Taylor majorant. The new
positive examples locate failures of the full aligned
relaxation at two exact points, leaving the first such
correlation unresolved.
[Earlier first-tilt obstruction](THREE_CELL_JOINT_RADIAL_DUAL.md#the-first-tilt-obstruction)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_compatible_polar.py --verify
~~~

[Directed checker](check_three_cell_compatible_polar.py)
· [Exact annular inputs](three_cell_compatible_polar_inputs.json)
· [Directed receipt](three_cell_compatible_polar_verification.json)

## GAC8. Optimized monotone angular remainder

Use unnormalized angular kernels. Let \(\Delta_m\) be the aligned-arc
pairing minus the actual pairing for \(\cos(m\theta)\). On the mass
domain of (GAC20), its proof gives \(\Delta_2\ge-K\Delta_1\) for the
displayed maximum \(K=K(p,q)\). The full angular rearrangement loss
for \(e^{a\cos\theta}\), \(a>0\), is at least
\[
 a\exp[-a\min(K,4)/4]\ \Gamma_{\rm sharp}(p,q).
 \tag{GAC21}
\]
Outside that mass domain use \(K=4\), which is the ordinary
first-mode comparison.

Subtract \(P(z)=\lambda z+\mu(2z^2-1)\) with \(\lambda,\mu\ge0\).
If \(\lambda+4\mu z\le ae^{az}\) on \([-1,1]\), the remainder
is nondecreasing. Adding a constant makes it nonnegative and
changes neither deficit. Circular rearrangement bounds the
remainder by its aligned-arc pairing. For \(K\le4\), evaluate the
derivative constraint at \(z=-K/4\) to bound \(\lambda-K\mu\)
from above. The supporting tangent there attains the bound with
\[
 \mu=\tfrac14 a^2e^{-aK/4},\qquad
 \lambda=ae^{-aK/4}(1+aK/4).
\]
For \(K>4\), evaluating at \(-1\) bounds
\(\lambda-K\mu\le\lambda-4\mu\le ae^{-a}\), attained at \(\mu=0\).
The estimate is optimal for the stated monotone quadratic extraction
using the scalar tradeoff. For \(K\le4\) it replaces the previous
combined coefficient \(ae^{-a}[1+a(1-K/4)]\). The exponential
inequality \(e^x\ge1+x\) compares these coefficients directly.
One may take the maximum with the measure-dependent secant loss
(DG38) for each pair.
[Measure-dependent first-mode comparison](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#an-explicit-correction-for-angular-moment-closure)


The tradeoff also applies when some masses exceed \(1/2\), provided
each matched pair of cosines has the same sign and no cosine is zero.
In that case use their absolute values in \(K\). In general, if
none is zero, the same argument gives
\[
 \Delta_2\ \ge\ -K\Delta_1
    -2\sum_i a_i b_i\,(-\cos(\pi p_i)\cos(\pi q_i))_+ .
\]
Weighted AM--GM compares the actual pairing with the product of
the absolute arc caps. The last term accounts for the difference
between that product and the signed aligned arc product. This
provides a separate admissible estimate for pairs outside the
interior mass cube, after charging the extra term times \(\mu\).

### A wider radial weight and the two retained shell profiles

On any block of radii where \(K(p,q)\le K_0\le4\), put
\(d=1-\rho^2\), \(\kappa=\rho^2/d\), \(a=2\rho\sqrt{ts}/d\), and
\(\zeta=1+K_0\rho/4\). The coefficient of \(\Gamma_{\rm sharp}\) in
the polar integral has the lower bound
\[
 \frac1d e^{-\kappa(t+s)}a e^{-K_0a/4}
 =
 \frac{2\rho}{d^2}\sqrt{ts}\,
 e^{-(\kappa+K_0\rho/(4d))(t+s)}
 e^{(K_0\rho/(4d))(\sqrt t-\sqrt s)^2}.
 \tag{GAC22}
\]
Dropping the last factor gives a product of two normalized
\(\operatorname{Gamma}(3/2,d/\zeta)\) measures in the two radii with
coefficient \(\pi\rho d/(2\zeta^3)\), restricted to the same block.
This scale is at least \(1-\rho\). The corresponding unnormalized
separable kernel with \(K_0=4\) is a pointwise minorant on the
whole radial domain. One may allocate it to the shared-radius
deficit (GAC19) and apply (GAC21) to the remaining coefficient of
\(\Delta_1\). This subtracts the old rank-one kernel before using
the pair penalty.

On the centered mass cube of coordinate half-width \(\epsilon<1/6\)
set \(c_-=\cos(\pi(1/3+\epsilon))\) and
\(c_+=\cos(\pi(1/3-\epsilon))\). Then
\(K\le c_+(1-c_-^2)/c_-\).
Directed upper bounds at half-widths \(1/50,1/30,1/20\)
are respectively \(0.998540,1.206052,1.530546\). The certified
first-mode coercivity in (TME8) is \(1/10\) on the largest cube
when \(F_1\) is used. It is also valid for \(\Gamma_{\rm sharp}\) there:
positivity of the coefficients of both first-mode calibrating
matrices is part of the proof of (TME9).
[Certified first- and second-mode coercivities](THREE_CELL_SHARP_TWO_MODE_ENERGY.md#tme4-a-certified-cube-retaining-both-penalties)

A wider cube can use (DG27) directly. Write \(a_-,a_+\) for
the minimum and maximum first-mode caps on the cube, \(R=a_+/a_-\),
and \(B=Rc_+/c_-\). The Gram of the three closing arc vectors has
determinant on the centered plane equal to \(3\pi^2\prod_i a_i^2\).
Indeed each principal two-by-two minor is
\(a_i^2a_j^2\sin^2(\pi p_k)=\pi^2\prod_i a_i^2\).
Its trace is at most \(3a_+^2\), so its smallest centered eigenvalue
is at least \(\pi^2a_-^6/a_+^2\).

Let \(r_i=b_i/a_i\) be the cap ratios, \(P\) the centered projection,
and write \(q_i-p_i=w_i(r_i-1)\) with
\(w_i\in[a_-/c_+,a_+/c_-]\) by the mean value theorem.
Balance of the three coordinates gives
\[
 |p-q|^2
 \le (a_+/c_-)^2 |Pr|^2
       \left(1+3\,\frac{|Pw|^2}{(\sum_i w_i)^2}\right)
 \le (a_+/c_-)^2 |Pr|^2\bigl(1+(B-1)^2/4\bigr).
\]
The first inequality separates the constant and centered parts of
\(r-\mathbf1\) and uses \(w\cdot(r-\mathbf1)=0\).
The second uses the variance bound by one quarter of squared range.
The denominator in (DG27) is at most
\(2[3R+R(R-1/R)^2]\). These bounds give a positive coefficient
of \(|p-q|^2\) for the radial reserve. In particular both this
coercivity and \(K_0<4\) are certified on the wider cube of
half-width \(1/10\). The receipt reports the constants at
each of the retained half-widths.


For the two exact profiles of GAC7, use the actual pairwise \(K\)
for each pair of distinct annuli. Keep the final factor in (GAC22)
using a lower bound on the separation of the two \(\sqrt t\)-intervals.
The directed comparison gives the following upper bounds on
\(S_\rho(A)-S_\rho(T)\) for every ordinary partition with the
respective profile.

| Correlation | Earlier two-mode bound | Optimized pair bound | Optimized with shared reserve |
| --- | ---: | ---: | ---: |
| \(0.97\) | \(-4.9351\,10^{-8}\) | \(-1.0828\,10^{-7}\) | \(-8.8995\,10^{-8}\) |
| \(0.98\) | \(-1.6519\,10^{-8}\) | \(-1.3430\,10^{-7}\) | \(-9.7017\,10^{-8}\) |

### Retaining two positive mode deficits near equal widths

One can also extract a weighted sum of the two matrix penalties from
(TME8). For a pair of interior mass vectors whose two Grams are
positive definite, let \(X_m,X_m^{-1}\) and \(\lambda_i\) be as in
(TME9). Suppose all these \(\lambda_i\) are positive. Choose \(b\ge0\)
at least the maximum, over the three labels, of
\[
 \frac{\sin^2(\pi p_i)\lambda_i(X_2)}{\lambda_i(X_1)},\qquad
 \frac{\sin^2(\pi q_i)\lambda_i(X_2^{-1})}{\lambda_i(X_1^{-1})}.
\]
The proof of (TME9) gives
\(\lambda\Delta_1+\mu\Delta_2\ge\lambda\Gamma_1+\mu\Gamma_2\)
for \(\lambda\ge b\mu\ge0\).
In particular \(b=4\) works on the certified cube. The pair-dependent
maximum tends to \(3/4\) when both widths tend to \(p_*\).

For bounds \(\Gamma_j\ge\gamma_j|p-q|^2\), \(\gamma_1>0\) and
\(0\le v=\gamma_2/(4\gamma_1)\le1\), one can maximize
\(\lambda\gamma_1+\mu\gamma_2\) under this extra ratio constraint.
If \(a(v+b/4)\le1\), use the tangent at \(v\). Its value on the
objective is \(\gamma_1ae^{av}\), the upper bound obtained by
evaluating the derivative at \(v\). If \(a(v+b/4)>1\) and
\(z_b=1/a-b/4>-1\), use the tangent at \(z_b\), which has
\(\lambda=b\mu\). For any feasible coefficients,
\[
 \lambda+4v\mu
 \le\frac{b+4v}{b+4z_b}(\lambda+4z_b\mu)
 \le\frac{b+4v}{b+4z_b}ae^{az_b}.
\]
The difference in the first inequality reduces to a nonnegative
multiple of \(\lambda-b\mu\). The tangent attains both bounds.
In the second branch the resulting coefficient is
\(\gamma_1(v+b/4)a^2 e^{1-ab/4}\).
The branch hypotheses hold for all \(a>0\) when \(b\le4\).

For the bounded equal-pair profiles of (TME6), on taking the small
amplitude limit we may use the tangent at \(1/a-b/4\) for every
\(a>0\). Supporting tangents to the exponential remain minorants
even when the point of tangency lies outside \([-1,1]\). The ratio
constraint still holds with equality. By the first and folded
second Gram formulas, both \(\Gamma_j/|p-q|^2\) tend uniformly
to \(1/8\) on the shrinking mass cubes, with the quotient taken
only for \(p\ne q\). For the first mode this follows from the
exact identity
\((\sum_i w_i)^2-F_1^2=2\sum_{i<j} w_iw_j
(1-\cos(\pi(p_k-q_k)))\) in (TME10), divided by
\(\sum_i w_i+F_1\). The second-mode fold multiplies the squared
width difference by four and the Gram scale by \(1/4\).
The limiting loss per squared width difference is therefore
\[
 \frac{7}{128}a^2 e^{1-3a/16}.
 \tag{GAC23}
\]
Dominated convergence applies at fixed \(\rho<1\):
the polar kernel times any fixed polynomial in \(a\) is integrable,
and the amplitude-normalized squared width differences are bounded.

This loss rules out the six-exponential profile of (DG40) and
(TME6) at \(0.99\), for all sufficiently small nonzero amplitudes.
In the normalization of (DG40), the aligned-arc quadratic
coefficient is less than \(6.66257\,10^{-5}\), the old secant
comparison is positive, and (GAC23) subtracts more than
\(9.77239\,10^{-5}\). The new coefficient is less than
\(-3.10982\,10^{-5}\). The same comparison holds for the
balanced label direction of (DG40) and for the unit equal-pair
direction of (TME6), after normalizing by their squared lengths.
The checker integrates the added loss by differentiating the closed
quadrant expression in (DG40) twice in its angular exponent.
All scope here concerns specified profiles.
[Exact arcs and the six-exponential control](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#an-explicit-correction-for-angular-moment-closure)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_optimized_angular.py --verify
~~~

[Optimized-loss checker](check_three_cell_optimized_angular.py)
· [Directed receipt](three_cell_optimized_angular_verification.json)

### A third-mode extraction on a small mass cube

For two slices with mass vectors near \(p_*\), a third mode can
strictly improve the scalar two-mode extraction. First obtain a
one-set moment bound. For one cell of mass \(x\),
write \(c=\cos(\pi x)\), \(A=\sin(\pi x)/\pi\),
\(B=\sin(3\pi x)/(3\pi)\), and let \(u_m\) be its Fourier moments.
Rotate the first moment to be real and nonnegative. The centered arc
with matching mass has first moment \(A\), third moment \(B\), and
comparison cost \(h=A-|u_1|\). The integral of
\(|\cos\theta-c|\) over the symmetric difference is \(h\).
The constant and sine first moment of the signed difference vanish.
After removing \(T_3(c)+i(4c^2-1)\sin\theta\) from \(e^{3i\theta}\),
the remaining factor divided by \(\cos\theta-c\) has real
and imaginary parts \(4(z^2+zc+c^2)-3\) and \(4(z+c)\sin\theta\),
where \(z=\cos\theta\). At \(c=1/2\) its norm is at most four
by the triple-angle identity for \(\cos(\theta/2)\).
The change of the quotient as \(c\) varies is bounded by
\(4|c-1/2|(1+|c+1/2|)\).
It follows that \(|u_3-B|\le Mh\), where
\(M=4+4|c-1/2|(1+|c+1/2|)\).
The elementary cap \(|u_3|\le A\) follows by upper-level-set
selection for \(\cos(3\theta)\). Comparing both bounds gives
\[
 |u_3|^2-B^2
 \le K_3(x)(A^2-|u_1|^2),\qquad
 K_3(x)=\frac{M(A+|B|)}{2A-(A-|B|)/M}.
\]
The ratio bound increases up to \(h=(A-|B|)/M\) when using
\(|B|+Mh\), and decreases thereafter with the constant cap \(A\).
At balanced widths \(K_3(1/3)=16/7\).

For two equal-width slices use AM--GM on the third moment product
and on the first moment product. With
\(K_3=\max_i K_3(p_i)\) and \(K_2=\max_i\sin^2(\pi p_i)\)
this gives \(\Delta_3\ge-K_3\Delta_1\) as well as
\(\Delta_2\ge-K_2\Delta_1\). Take the optimal scalar two-mode
coefficients \(\lambda_0,\mu_0\) for \(K_2\), set \(z_0=-K_2/4\),
and add \(\eta T_3(z)\) with \(\eta=a^3e^{-a}/24\).
Modify the other coefficients to
\(\lambda=\lambda_0+(12z_0^2+3)\eta\) and
\(\mu=\mu_0-6z_0\eta\).
The derivative of the new polynomial is the original tangent
plus \(12\eta(z-z_0)^2\), still a minorant by the uniform second
derivative bound for \(ae^{az}\). For this fixed tangent the largest
permitted \(\eta\) is
\[
 \eta_{\max}
 =\frac{ae^{az_0}}{12(1+z_0)^2}
       \bigl(e^{-a(1+z_0)}-1+a(1+z_0)\bigr),
\]
with its continuous limit at \(z_0=-1\).
Indeed \((e^x-1-x)/x^2=\int_0^1(1-u)e^{ux}\,du\)
is increasing, so the sharp tangent-error quotient is attained
at \(z=-1\). This choice avoids charging the smallest second
derivative over the entire interval.
The gain in front of \(\Delta_1\)
is \(\eta[3-3K_2^2/4-K_3]\). At \(p=p_*\) the bracket is \(131/448\),
so it remains positive on some neighborhood.

For unequal widths, let \(\tau\) bound \(|B|/A\) and \(M\) bound
the quotient constant above throughout the cube. Normalize the
two first moments of one label by their respective caps, and write
their moduli as \(1-x,1-y\) and their phase difference as \(\theta\).
The first pairing deficit in cap product units is
\[
 D=d+(1-d)(1-\cos\theta),\qquad d=x+y-xy.
\]
The normalized third moments have moduli bounded by
\(f(x)=\min(1,\tau+Mx)\) and \(f(y)\). If \(d\ge1/8\), compare
with \(f_0(x)=\min(1,4x)\).
For fixed \(y\) the function \(f_0(x)f_0(y)/d\) increases
up to \(x=1/4\) and decreases thereafter. Optimizing \(y\)
in the same way gives the bound \(16/7\) for the quotient.
Also \(f-f_0\le\tau+(M-4)x\) and \(x+y\le2d\).
The aligned third pairing can be negative, with absolute value
at most \(\tau^2\) in the same cap product units. Thus the
actual third pairing minus the aligned pairing is bounded by
\[
 \left(\tfrac{16}{7}+16\tau+2(M-4)+8\tau^2\right)D .
\]
If \(d<1/8\), the difference from the phase-aligned arc third
moment is at most \(Mx\) and \(My\) respectively in individual
cap units. The phase contribution to the pairing excess is at
most \(9\tau^2(1-\cos\theta)\) since
\(1-\cos(3\theta)\le9(1-\cos\theta)\).
The three error products are bounded by \(M\tau(x+y)+M^2xy\).
Use \(xy\le d^2\), \(x+y\le(9/8)d\), and \(1-d\ge7/8\).
The coefficient of \(D\) in this case is at most
\(\max\{(72/7)\tau^2,(9M\tau+M^2)/8\}\).

Taking the larger coefficient of the two cases gives
\(\Delta_3\ge-K_3\Delta_1\) on the cube after summing labels.
Use the same tangent and third polynomial with the scalar
two-mode constant \(K_2=K(p,q)\).
On the cube of half-width \(1/1000\) the checker bounds
\(3-3K_2^2/4-K_3\) from below by \(0.1714\).
This yields a directed improvement for unequal mass vectors
as well. The third term uses the shared derivative budget and
does not add to a separately optimized two-positive-mode loss.


## Exact first-mode pairing on a wider mass cube

Let \(a=1/3-\epsilon\), \(b=1/3+\epsilon\), where
\(0<\epsilon<1/6\) and
\[
           4-5\cos(\pi a)+3\sin(\pi a)\cot(\pi b)>0.
                                                               \tag{GAC24}
\]
If both width vectors are in \([a,b]^3\), the maximum first-mode
pairing is the cap-Gram fidelity \(F_1\) of the two consecutive
arc triples. In particular the first-mode deficit is at least
\[
 \frac{\sin^2(\pi a)\,[1-\cos(2\pi\epsilon)]}
                   {12\pi^2\epsilon^2}\,|p-q|^2.            \tag{GAC25}
\]
Condition (GAC24) holds throughout \(0<\epsilon\le7/50\).
The estimate requires only the first harmonic and holds at every
positive correlation when used with its monotone angular remainder.

To prove the pairing statement, write \(a_i=\sin(\pi p_i)/\pi\),
\(b_i=\sin(\pi q_i)/\pi\), and \(K_p,K_q\) for the corresponding
cap Grams on the centered label plane \(H\).
Use the positive definite operator
\[
 X=\frac{K_q+\sqrt{\det_H K_q\,\det_H K_p}\,K_p^{-1}}{F_1},
      \qquad XK_pX=K_q.
\]
Let \(\lambda_i(Y)=2Y_{ii}+Y_{jk}\) for the complementary
indices \(j,k\), with matrices extended by zero on the constant
label vector. The off-diagonal entries of \(K_p\) are
\((a_k^2-a_i^2-a_j^2)/2\), and
\(\det_H K_p=3\pi^2(a_1a_2a_3)^2\).
The inverse on \(H\) is
\((\operatorname{tr}(K_p)P_H-K_p)/\det_H K_p\).
Substituting these identities gives
\[
 \frac{F_1\lambda_i(X)}{b_j b_k}
   =\frac{2b_i^2}{b_j b_k}-\cos(\pi q_i)
                       +3\sin(\pi q_i)\cot(\pi p_i).
\]
Since \(b_j b_k\le\cos^2(\pi q_i/2)/\pi^2\) by sine log-concavity,
the right side is at least
\(4-5\cos(\pi q_i)+3\sin(\pi q_i)\cot(\pi p_i)\).
The cube bounds this below by (GAC24). Swapping the two mass
vectors proves positivity of the coefficients of \(X^{-1}\).
The trace comparison in (TME3), with the first mode alone,
therefore bounds the actual pairing by \(F_1\). Two consecutive
arc triples of the same cyclic order attain this value after
optimizing their common relative rotation.

For \(w_i=a_i b_i\), the cosine identity (TME10) gives
\[
 \sum_i w_i-F_1\ge
  \sum_k\frac{w_iw_j}{\sum_\ell w_\ell}
                      [1-\cos(\pi(p_k-q_k))].
\]
The two coordinates \(p_i,p_j\) have sum at least
\(1-b=a+1/3\). On the mass cube, sine increases with the
coordinate. At a fixed sum the product of the two sines
is minimized by taking one coordinate as small as possible,
by sine log-concavity. Thus
\(\sin(\pi p_i)\sin(\pi p_j)\ge\sin(\pi a)\sqrt3/2\),
and the same holds for \(q\).
Also \(\sum_\ell w_\ell\le9/(4\pi^2)\) by Cauchy–Schwarz
and \(\sum_i\sin^2(\pi p_i)=2+2\prod_i\cos(\pi p_i)\le9/4\).
The product bound follows by cosine log-concavity here.
Finally \((1-\cos \pi z)/z^2\) decreases for \(0<z\le 2\epsilon\).
These estimates yield (GAC25).

The left side of (GAC24) decreases as \(\epsilon\) increases
on this range. At \(\epsilon=7/50\), the angles \(\pi a,\pi b\)
are \(29\pi/150,71\pi/150\).
The elementary bounds
\(\cos(29\pi/150)<823/1000\),
\(\sin(29\pi/150)>569/1000\), and
\(\cot(71\pi/150)>2/25\) give a positive lower bound.
For the first two, use \(29\pi/150>607/1000\), the quartic
upper Taylor bound for cosine and cubic lower Taylor bound
for sine at \(607/1000\). For the third, use
\(\cot(71\pi/150)=\tan(2\pi/75)>2\pi/75\).

At the intermediate width \(\epsilon=7/100\), the scalar
two-mode extraction in (GAC21) can use \(K_0=21/10\)
together with (GAC25).
Indeed \(\cos(79\pi/300)<68/100\) and
\(\cos(121\pi/300)>298/1000\), from the fourth-order upper
and sixth-order lower cosine bounds evaluated with
\(157/50<\pi<22/7\). Substituting these rational bounds in
\(c_+(1-c_-^2)/c_-\) gives a number less than \(21/10\).

[Pair Gram and arc cosine identities (TME3, TME10)](THREE_CELL_SHARP_TWO_MODE_ENERGY.md)

## A two-mode comparison at the half-width boundary

For one label of width \(p\), put \(A=\sin(\pi p)/\pi\), \(c=\cos(\pi p)\), and write its first two Fourier moments as \(u_1,u_2\). Rotate its first moment to be real and nonnegative. If \(A>0\), set \(x=1-|u_1|/A\). Then
\[
        |u_2-cA|\le 2(1+|c|)Ax.                              \tag{GAC28}
\]
To prove this, compare the set to the centered interval of width \(p\). Their signed difference has zero mean and zero first sine moment. In the integral of \(e^{2i\theta}\), subtract its boundary cosine value \(2c^2-1\) and the function \(2ic\sin\theta\). The remaining factor divided by \(\cos\theta-c\) is \(2[(\cos\theta+c)+i\sin\theta]\), of modulus at most \(2(1+|c|)\). The weighted integral of the absolute difference against \(|\cos\theta-c|\) is exactly \(A-|u_1|\), by the sign of the interval comparison. This proves (GAC28) for any phase choice when \(u_1=0\) as well.

For \(C=|c|<1\) define
\[
 \alpha_C=\min\{2(1+C),(1-C^2)/C\},\qquad
 s_C=\max\left\{\frac{1-C}{2(1+C)},\frac C{1+C}\right\},
\]
with the second entry in the minimum omitted at zero. Then \(s_C=(1-C)/\alpha_C\). Combining (GAC28) with (TME2) gives
\[
 |u_2|/A\le f_C(x):=\min\{1,C+\alpha_Cx\}.
\]
Indeed (TME2) bounds the square of this ratio by \(C^2+(1-C^2)(2x-x^2)\), whose square root is at most \(C+((1-C^2)/C)x\) when \(C>0\).

Consider one label across two slices with widths \(p,q\) and cosine parameters \(c,d\). Let \(C=|c|\), \(D=|d|\). If the cap at either endpoint vanishes, both deficits are zero for that label. Otherwise suppose \(cd\ge0\), so the aligned second pairing is \(A_p A_q CD\). If the second slice has normalized first moment loss \(y\), then its pair of deficits satisfies \(\Delta_2\ge-K_*(C,D)\Delta_1\), where
\[
 K_*(C,D)=\max\left\{\alpha_CD,\alpha_DC,
                   \frac{1-CD}{s_C+s_D-s_Cs_D}\right\}
                \le\frac83 .                                  \tag{GAC29}
\]
For the ratio proof, the first pairing deficit divided by its cap product is at least \(x+y-xy\), and the second pairing excess divided by that same product is at most \(f_C(x)f_D(y)-CD\). Their ratio is separately linear-fractional on each linear or constant segment of the numerator. In the saturated segment increasing either loss only increases the denominator. The maximum is therefore at \((0,s_D),(s_C,0),(s_C,s_D)\), or the corresponding limits approaching \((0,0)\). Their ratios are bounded by the displayed maximum. Here \(\alpha_C\le8/3\) and \(s_C\ge1/4\), by splitting at \(C=1/3\), so the third term is at most \(16/7\). This includes width exactly \(1/2\) and arbitrarily small positive widths. The estimate applies simultaneously to all labels whenever each pair of widths lies on the same side of one half, including the boundary. In particular it applies when all six widths are at most one half. In the interior one can use the minimum of the bounds of (GAC20) and (GAC29) label by label before taking their maximum.

For a label crossing one half, an explicit bound retaining the relative first-moment phase is also available. Set \(D_0=x+y-xy\), \(t=1-\cos\vartheta\), with \(\vartheta\) the angle between the first moments. The normalized first pairing deficit equals \(D_0+(1-D_0)t\). Writing \(L_C=2(1+C)\) and \(L_D=2(1+D)\), (GAC28) bounds the normalized second pairing excess by
\[
 4CDt+\max(L_CD,L_DC)(x+y)+L_CL_Dxy .
\]
The phase term uses \(1-\cos(2\vartheta)\le4(1-\cos\vartheta)\). The same excess is also at most \(f_C(x)f_D(y)+CD\). Put \(k(s)=(1-\sqrt{1-s})/(1+\sqrt{1-s})\). For \(D_0\le s\), one has \(xy\le k(s)D_0\) by maximizing the product at equal \(x,y\) with \((1-x)(1-y)\) fixed, and \(x+y=D_0+xy\). Splitting into \(D_0\le1/4\), \(1/4\le D_0\le1/2\), and \(D_0\ge1/2\) gives the valid crossing-label coefficient
\[
\max\left\{
 \tfrac{16}{3}CD,
 \max(L_CD,L_DC)(1+k(1/4))+L_CL_D k(1/4),
 8CD+\max(\alpha_CD,\alpha_DC)(1+k(1/2))+\alpha_C\alpha_D k(1/2),
 2(1+CD)\right\}.                                            \tag{GAC30}
\]
For the first range use the signed phase estimate and its two denominator terms. For the middle range expand the modulus bound using \(f_C(x)\le C+\alpha_Cx\) and retain \(2CD/D_0\le8CD\). For the last range use the cap one for each normalized moment. If the bound exceeds four, use the pure first-mode extraction on that pair.

For every pair with a joint coefficient \(K\le4\) supplied by these estimates, (GAC21) gives a full von Mises loss at least \(a e^{-Ka/4}\Delta_1\). This replaces the earlier two-mode extraction. Its derivative budget can be split with a shared first-mode witness such as (GAC26) only by assigning disjoint portions of the same coefficient. The estimates concern arbitrary ordinary angular realizations of the widths.

### A common radial block budget on all widths at most one half

On this width class the uniform constant \(K=8/3\) in (GAC29) gives the pointwise separable lower kernel
\[
 \frac{2\rho}{d^2}\sqrt{ts}\,
       \exp\!\left[-\frac{\rho^2+2\rho/3}{d}(t+s)\right],
 \qquad d=1-\rho^2 .
\]
Indeed \(2\sqrt{ts}\le t+s\) in the negative angular exponential. Normalize its radial weights to \(\operatorname{Gamma}(3/2,\sigma)\), where \(\sigma=d/(1+2\rho/3)\). Its total factor for either the block comparison (GAC26) or the exact rank-one comparison (GAC5) is \(\pi\rho\sigma^3/(2d^2)\). On a closed band \([l,u]\), use \(\sigma=(1-u^2)/(1+2u/3)\) and replace the total factor by \(\pi l\sigma^3/(2(1-l^2)^2)\). The reciprocal-kernel prefactor is increasing and the exponential coefficient is increasing, which makes the mixed endpoint comparison valid. Thus the same radial block moments apply at every rate in the band.

One may allocate this kernel to the common-radius comparison first. For the remaining first-mode budget, use the pairwise lower bound on \(\Delta_1\). On each annulus product subtract the allocated separable kernel from the stronger pointwise angular kernel before integrating the pair bound. The difference is nonnegative. It is also legitimate to subtract the exact allocated product integral from a lower enclosure of the stronger product integral and replace a negative answer by zero. No angular mode is charged twice.

On the two matched finite-amplitude witnesses, (GAC26) with the same two radial blocks as before now charges more than \(5.75\cdot10^{-7}\) at \(.9613\) and \(1.10\cdot10^{-6}\) at \(.963\). The previous block charges were \(3.5873\cdot10^{-7}\) and \(6.8860\cdot10^{-7}\). The equal-pair replay uses the stronger joint rank-one support (EP5) on the allocated kernel and the exact pair bound (EP2) on the remainder. These comparisons concern the specified balanced width profiles and all their ordinary angular realizations.

    .venv/bin/python -B research/plurality-stability/check_three_cell_block_angular_caps.py --boundary-safe
    .venv/bin/python -B research/plurality-stability/check_three_cell_equal_pair_aligned.py --boundary-safe --refined
    .venv/bin/python -B research/plurality-stability/check_three_cell_equal_pair_aligned.py --boundary-safe

## A continuous comparison of the two stored adverse width profiles

Fix either balanced width profile in the directed equal-pair comparison at \(.9613\) and \(.963\). Use that same physical profile at every rate. The directed replay compares all ordinary angular realizations over the closed interval \([.95,.97]\). The following chord argument retains the actual angular calibration and uses no rate-specific refitted price.

Let \(f_i\) be the independent centered arcs at the prescribed widths and \(T\) the reference simplex with the same centers. Set \(D_r=S_r(T)-S_r(f)\) and \(u=\sqrt{1-r^2}/r\). For a real width deviation vector \(z(t)=p(t)-p_*\), use the exact identity
\[
 uD_r=2u\langle 1_T-f,T_r1_T\rangle
               -\sum_{n\ge1}u r^n\|\Pi_n(f-1_T)\|_2^2 .
\]
All constituents are ordinary label indicators. Their possible overlaps do not change this algebra. The \(n\)-th spectral term can contribute positively to the second derivative in \(u\) only through the coefficient
\[
 w_n(u)=n u(1+u^2)^{-n/2-2}[3-(n-1)u^2]_+ .
\]
The sum of its unweighted squared errors is \(\int\sum_i|z_i|\,d\nu\), because each witness arc shares the center of the corresponding reference arc. Hence a directed upper bound on the largest positive \(w_n\) times this integral bounds the full spectral contribution. The cutoff is justified by \(60u(.97)^2>3\). The checker evaluates the finite weights on subintervals of \(u\).

For the score regret at a physical radius \(R\), use polar angle \(\theta\in[0,\pi]\) from the sector bisector and put \(A=R/u\). The near halfspace has same frozen upper boundary angle \(\pi/3\). Its regret integrand is \(u[\Phi(|s|/u)-1/2]\), where \(|s|=R|\sin(\theta-\pi/3)|\). Its second derivative is \(-|s|^3\phi(|s|/u)/u^4\le0\). At each radius one subtracts the common reference boundary score from the three label scores, using \(\sum_i z_i=0\). For the spectator correction to the negative angular derivative of the score multiplied by \(u\), the two terms are
\[
 -R c\,\phi(A\sqrt{1-c^2})\Phi(y),
 \qquad c=\cos(\theta\pm\pi/3),\quad
 y=\pm A c,
\]
with the plus sign on the lower ray \(c=\cos(\theta+\pi/3)\) and the minus sign on the upper ray. This follows by differentiating the Gaussian wedge probability along its two rays. For \(x_0^2=A^2(1-c^2)\), the \(u\) second derivative of the positive product \(\phi(x_0)\Phi(y)\), times \(u^2\), is
\[
 \phi(x_0)\left[(x_0^4-3x_0^2)\Phi(y)
                       +(2-2x_0^2-y^2)y\phi(y)\right].
\]
Here \(A\partial_A\) is the scale derivative and the second derivative in \(u\) is \(u^{-2}[(A\partial_A)^2+A\partial_A]\). If \(y\ge0\), the allowed angular interval forces \(x_0^2\ge3A^2/4\). If \(y<0\), use \(\Phi(y)\le e^{-y^2/2}\) and \(x_0^2+y^2=A^2\). Also the sum of the two absolute cosines is at most \(\sqrt3\). The bound on the absolute second derivative of the two spectator contributions is therefore
\[
 \frac{\sqrt3 A}{u}\left[\phi(0)(A^4+3A^2)e^{-3A^2/8}
                  +\phi(0)^2 A(2+2A^2)e^{-A^2/2}\right].
\]
Each monomial has an explicit maximum on the entire half-axis. The weight when integrating the angular derivative in the doubled regret is \(\pi z_i(t)^2\): the two triangular integrations have prefactor \(2/\pi\) and length \(\pi |z_i(t)|\). Thus the spectator bound times \(\pi\int |z|^2\,d\nu\) bounds the remaining second derivative. There is no radial truncation.

Fix any rate band \([l,v]\) in the cover. The whole boundary-safe first-mode kernel is, up to its factor \(2r\sqrt{ts}/(1-r^2)^2\), an exponential with exponent
\[
 -\frac{r^2}{1-r^2}(t+s)-\frac{Kr\sqrt{ts}}{2(1-r^2)}.
\]
The fixed width pairs determine \(K\ge0\) by (GAC29) and the interior refinement. The two exponent coefficients increase with rate. The positive prefactor is increasing. Consequently the verified shared EP5 plus pair EP2 loss at \(v\), multiplied by \((l/v)((1-v^2)/(1-l^2))^2\), is a uniform lower angular loss \(\Gamma\) on this band. This transports the full joint kernel comparison with no new allocation.

For an upper bound \(M\) on the second derivative of \(uD_r\), the function \(u(D_r+\Gamma)\) has the same upper curvature. On any subinterval with endpoint values bounded below by \(m_a,m_b\), it is at least their linear interpolation minus \(M(\Delta u)^2/8\). The directed checker uses exact endpoint polar sums with their uniform absolute tails, then verifies positivity on each adjoining closed tile. The smallest directed lower value of \(u(S_r(T)-S_r(A))\) exceeds \(2.0065\cdot10^{-7}\). Dividing by \(u(.95)\), the largest value of \(u\) on the band, gives a uniform ordinary deficit above \(6.1\cdot10^{-7}\).

For any actual partition with circular widths \(q(t)\), the widths can be repaired to the anchor \(p(t)\) at changed Gaussian mass exactly \(\frac12\int\sum_i|q_i-p_i|\,d\nu\). At each radius choose the requisite portions of the original donor labels by angular quantiles, then assign to the receiving labels in order of their label indices. The cumulative angular masses and their quantile functions make this assignment measurable. Agreement can change only if an endpoint was relabeled, so stability changes by at most twice the changed mass. Consequently the entire radial L1 neighborhood of radius \(6\cdot10^{-7}\) about either anchor is strictly excluded throughout the same closed correlation band.

[Exact stored width profiles](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)
· [Directed interval checker](check_three_cell_boundary_angular_fixed_bands.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_boundary_angular_fixed_bands.py
