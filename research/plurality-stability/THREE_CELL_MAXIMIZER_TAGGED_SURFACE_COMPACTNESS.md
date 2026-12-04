# Tagged Gaussian interfaces under convergence of maximizers

Let \(I\Subset(0,1)\). Suppose that \(A^{(n)}\) are ordinary balanced
planar three-cell global noise-stability maximizers at \(r_n\in I\),
\(r_n\to r\), and their indicators converge strongly in Gaussian label
distance to \(A\). Let \(\nu_e^{(n)}\) be the Gaussian measure of the
reduced interface tagged by \(e=(i,j)\), and let \(N_e^{(n)}\) point
from \(i\) into \(j\). Interface measures count each interface once.
Then \(A\) is a global maximizer at \(r\).

For every weak limit \((\eta_e)_e\) of the tagged measures, excess
interface mass can occur only in the following form. On a true
interface \(i,j\) of \(A\), the third label \(k\) must tie its
adjusted score and its score gradient must be strictly between the
two active gradients on their joining line. Only there can a measure
\(\xi\), with \(0\le \xi\le \nu_{ij}^A\), replace direct \(i,j\) tag
mass by equal \(i,k\) and \(k,j\) tag mass. All limit measures are
absolutely continuous with respect to the sum of the actual pair
interface measures of \(A\). In particular there can be no surface
mass lost on a set disjoint from the actual interfaces and no lost
mass by cancellation of opposite normals within one tag.

The tie condition holds for any selected convergent subsequence of
centered stationary prices. Along each regular analytic pair arc,
the inactive adjusted score either ties identically or ties only on
an arclength-null set. Thus the tagged surfaces converge on every
open set where the limit partition has no dormant interface arc.
For \(r\ge 339/500\) this applies to \(B_3\) by the existing central
dormant-wall exclusion.

## Compactness and weighted normals

Put \(s_n=\sqrt{r_n}\), \(s=\sqrt r\), and \(d_e=\mathbf e_i-\mathbf
e_j\). Write \(T_s m\) for the action of the Mehler kernel against a
signed finite tensor measure \(m\). The uniform perimeter and tail
bounds (FR2) give weak compactness of the positive finite measures
\(\nu_e^{(n)}\) and their vector counterparts
\(N_e^{(n)}\nu_e^{(n)}\). On a further subsequence write
\[
  \nu_e^{(n)}\rightharpoonup\eta_e,\qquad
  N_e^{(n)}\nu_e^{(n)}\rightharpoonup v_e\eta_e,\qquad |v_e|\le1 .
\]
The bound and density follow by testing the domination of the vector
measure by its positive total variation bound on continuous compactly
supported vector fields. By Gaussian integration by parts and the
strong convergence of the indicators,
\[
  m_\eta^v:=\sum_e d_e\otimes v_e\,\eta_e
       =m_A^N:=\sum_e d_e\otimes N_e^A\,\nu_e^A.                 \tag{TS1}
\]
Indeed, the pairing against a smooth compact test with row fields
\(X_i\) is \(\sum_i\int_{A_i}\operatorname{div}_\gamma X_i\,d\gamma\).
In particular no separate regularity of the support of \(\eta_e\)
is presumed.

For any fixed balanced partition \(B\), continuity on the compact
correlation band and the inequalities
\(S_{r_n}(A^{(n)})\ge S_{r_n}(B)\) give
\(S_r(A)\ge S_r(B)\). The same continuity in the correlation
derivative gives
\[
 S'_{r_n}(A^{(n)})\longrightarrow S'_r(A).                     \tag{TS2}
\]
Indeed, the indicators converge in \(L^2(\gamma)\) and the multiplier
\(m q^{m-1}\) for the correlation derivative of \(T_q\) varies
continuously in operator norm on a compact interior band. The
multipliers for large \(m\) tend uniformly to zero.

## An exact calibration of every weak limit

For any positive finite family \(\eta=(\eta_e)_e\) define
\[
 \mathcal F_r(\eta)=\sup_{|u_e|\le1}
       \left\|T_s\sum_e d_e\otimes u_e\,\eta_e\right\|_2 .
\]
Formula (AS1) holds for these arbitrary positive measures, with the
same proof. Test with smooth compact \(G\) in the \(L^2\) unit ball,
take the Mehler adjoint, then maximize each vector direction where
\(T_s(G_i-G_j)\) is nonzero. The formula allows an infinite norm by
duality against compact tests. For such a fixed \(G\), the integrands
for \(r_n\) are uniformly bounded and converge locally uniformly.
Together with the measure tail bound this gives
\[
   \mathcal F_r(\eta)
       \le \liminf_n\mathcal F_{r_n}(\nu^{(n)})
       =\sqrt{S'_r(A)}.                                      \tag{TS3}
\]
The equality uses (WC1) and (TS2). By (TS1) and (WC1) the direction
field \(v\) attains the upper bound in (TS3).

Let \(B^A=T_r m_A^N\) and \(F_e=B_i^A-B_j^A\).
These are continuous and \(B_i^A=-r^{-1}\nabla T_r1_{A_i}\).
For every admissible \(u\),
\[
 \left\langle T_s m_\eta^u,T_s m_A^N\right\rangle
       =\sum_e\int u_e\cdot F_e\,d\eta_e.
                                                               \tag{TS4}
\]
To justify the kernel pairing for signed measures, for each tag
choose a constant unit direction on that tag alone. By (TS3) its
energy is finite, so \(T_s\eta_e\in L^2\). The analogous assertion
for every \(\nu^A_e\) comes from (WC1). The positive mixed Gaussian
integral of each pair of these measures is the \(L^2\) pairing of
their smoothed scalar measures by Tonelli and the Mehler semigroup
identity, and is finite by Cauchy–Schwarz. This dominates the
absolute values in (TS4) tag by tag and justifies Fubini.

Choose \(u_e^*=F_e/|F_e|\) wherever \(F_e\ne0\) and any measurable
unit vector on its zero set. With \(\mathcal E=S'_r(A)\), (TS1),
(TS3), and (TS4) give
\[
 \mathcal E=\sum_e\int v_e\cdot F_e\,d\eta_e
 \le \sum_e\int |F_e|\,d\eta_e
 =\langle T_s m_\eta^{u^*},T_s m_A^N\rangle
 \le \mathcal E.                                              \tag{TS5}
\]
The last step is Cauchy–Schwarz and the bounds on both norms.
Consequently \(v_e=F_e/|F_e|\) \(\eta_e\)-almost everywhere on the
nonzero set, since all the scalar integral slacks in the first
inequality are nonnegative. Also
\(T_s m_\eta^{u^*}=T_s m_A^N\), by the norm and inner product
equalities. This holds for every choice on the zero sets. If some
\(\eta_e\) gives positive mass to the zero set \(Z_e\), use opposite
constant unit vectors on that set for that one tag, leaving every
other choice fixed. The difference of the two smoothed tensors is
\[
            2d_e\otimes w\;T_s(\eta_e|_{Z_e}),
\]
which cannot vanish. The kernel is strictly positive and the
scalar measure is nonzero and positive. This proves that
\(\eta_e(Z_e)=0\) for every edge, and supplies strictness without
assuming compact support for the directions. More generally, if
needed, Mehler smoothing is injective on finite signed vector
measures, component by component. After multiplying the source
by its strictly positive Gaussian factor it is a Laplace
transform of a measure with Gaussian exponential moments.
Analytic continuation to the imaginary axes and Fourier
uniqueness prove injectivity.

Now contract (TS1) against the smooth tensor \(B^A(x)\), locally
as measures. The left scalar measure is
\(\sum_e |F_e(x)|\,\eta_e(dx)\), by the direction conclusion.
The right scalar measure is
\(\sum_e |F_e(x)|\,\nu_e^A(dx)\), since the normal score derivative
on each true pair interface is positive in the corresponding
outward orientation for \(F_e\). Therefore
\[
       \sum_e |F_e|\,\eta_e=\sum_e |F_e|\,\nu_e^A
             \quad\text{as positive measures}.               \tag{TS6}
\]
There are no signed coefficients in (TS6). For every Borel
\(\nu^A_{\rm sum}\)-null set \(E\), (TS6) gives
\(\int_E |F_e|\,d\eta_e=0\) for each tag. Using
\(E\cap\{|F_e|\ge 1/k\}\) and \(\eta_e(Z_e)=0\) gives
\(\eta_e(E)=0\). This establishes the claimed support assertion
in the measure sense, including the absence of atoms where the
real interface measures have none.

## Pointwise classification of allowed splitting

At a point on one true interface, differentiate the scores via
\(B^A\) and regard \(D\mapsto D^{\mathsf T}B^A\) as a map from
the centered two-dimensional label plane into the physical plane.
If its rank is two, the three calibrated edge tensors
\(d_e\otimes F_e/|F_e|\) are independent. In fact, applying the
inverse map in the second factor and multiplying each edge
coefficient by \(|F_e|^{-1}\) reduces independence to that of
\(d_e\otimes d_e\) for the three planar equiangular edge lines.
These form a basis for the symmetric two-by-two matrices.
Consequently (TS1) forces the actual tag measures there.

In rank one choose a unit vector \(n\) spanning the physical
image and write \(B_i^A=\theta_i n\), using \(\sum_i B_i^A=0\).
A tag with equal \(\theta_i,\theta_j\) has zero measure by (TS5).
Each other calibrated edge is the nonnegative flow from larger
to smaller \(\theta\), tensored with \(n\). Along the real
interface \(i,j\) this flow has prescribed divergence only at \(i,j\)
by (TS1). If \(k\) has no strictly intermediate value, the only
possibility is the direct flow. If it is strictly intermediate,
the sole freedom is to replace a portion of the direct edge by
equal flow on the two edges through \(k\). This proves the
displayed splitting description by Radon–Nikodym derivatives
with respect to the summed real interface measure. Rank zero
cannot occur on its positive-measure support because the real
pair normal derivative is positive.

Centered stationary prices have bounded differences, since the
smoothed indicator values are between zero and one and the three
cells have positive measure. Extract convergent prices.
The smoothed indicators converge locally uniformly, by strong
indicator convergence, compact interior correlations, and Mehler
bounds. Their adjusted score winners determine \(A^{(n)}\) up
to Gaussian-null sets. If a third adjusted score is strictly below
the two active scores at a point of the real pair interface, it
stays strictly below some score on a neighborhood for all large
\(n\). That neighborhood has zero measure for label \(k\) in
\(A^{(n)}\) and therefore no \(k\)-tag interfaces there. The weak
limit has the same absence. The limiting prices make \(A\) a
winner partition by the same convergence. Thus the possible
hidden tag split lies only where the third adjusted score ties.
The regular pair level curves and the scores are real analytic,
so isolated third ties on true pair arcs contribute no mass.
Only dormant triple-score arcs can carry the hidden split.

## Consequence for unweighted length stress

If \(A\) has no dormant walls, the tagged Gaussian measures
converge globally along the original sequence. In fact every
subsequence admits further subsequences as above, and all their
limits agree with the corresponding true tag measure. The same
holds locally on any open dormant-wall-free region.

One also obtains continuity there for cutoffs of the pair Mehler
energies. For global continuity when there are no dormant walls,
apply the scalar extra-coordinate stability bound (G1) to the
indicator of the portion of a single tag outside \(B_R\), all
other components zero. The gradient upper bound gives uniformly
\[
   2\left\|T_{\sqrt{r_n}}
       \big(\nu_e^{(n)}|_{B_R^c}\big)\right\|_2^2
       \le r_n^{-1}\int_{B_R^c} a_e^{(n)}\,d\nu_e^{(n)}
       \le C_I\nu_e^{(n)}(B_R^c)\longrightarrow0
                                                               \tag{TS7}
\]
as \(R\to\infty\), by (FR2). The bound extends from smooth compact
tests to indicators by approximation or monotone truncation in
the positive same-tag pairing. Thus energy contributions with an
endpoint in the tail vanish by Cauchy–Schwarz. For compact
cutoffs the Mehler kernel is uniformly continuous jointly in both
source points and the correlation, so the pair energy convergence
follows from weak measure convergence. All entries of the
tagged length stress then converge.

## Quantitative transfer of calibrated interface measures

Use the notation of (WC1). At any interior positive \(r\), let \(A\)
be a balanced ordinary maximizer and let \(B\) be an ordinary
partition of finite Gaussian perimeter. Write \(f^A_i=1_{A_i}\),
\(f_i^B=1_{B_i}\), and
\[
  B_i^\natural=-r^{-1}\nabla T_r f_i^B,\qquad
  F_{(i,j)}^B=B_i^\natural-B_j^\natural,\qquad
  Q_r(h)=\sum_i\langle h_i,T_rh_i\rangle .
\]
Then the total angle penalty of the normals of \(A\) relative to
the score gradients of \(B\) satisfies
\[
 \sum_e\int\left[|F_e^B|-F_e^B\cdot N_e^A\right]\,d\nu_e^A
 \le \frac12Q'_r(f^A-f^B).                                    \tag{TQ1}
\]
The comparison \(B\) need not be stationary. In particular its
tagged measures may include genuine thin layers. The quantity
on the right uses the same labelled indicator differences as the
boundary expression. It vanishes faster than Gaussian label
distance as that distance tends to zero on a compact interior
correlation band.

### Proof

Write \(s=\sqrt r\) and \(M_A=T_s m_A^N\), \(M_B=T_s m_B^N\).
Gaussian integration by parts gives
\[
 T_s m_B^N=-s^{-1}\nabla T_s f^B,\qquad
 \|M_B\|_2^2=S'_r(B).
\]
The first formula follows by using the Gauss divergence of the
Mehler kernel as the derivative test. Gaussian cutoffs justify
the formula since \(B\) has finite Gaussian perimeter, while for
fixed observation the Mehler kernel and its derivatives have
Gaussian decay in the source variable. The second follows by
Hermite decomposition. In particular \(M_B\) is bounded by the
uniform Gaussian convolution derivative estimate. The same
formulas apply to \(A\), as well as by linearity to the difference
of the two normal tensors.

Take \(u_e=F_e^B/|F_e^B|\) on its nonzero set, assigning zero
where \(F_e^B=0\). The left side of (TQ1) is
\(\langle T_s m_A^u-M_A,M_B\rangle\). Indeed
\(T_sM_B=-r^{-1}\nabla T_rf^B\), by commutation of Gaussian
derivatives and smoothing, and Fubini in the cross term is
justified by bounded \(M_B\) and finite mass of each \(\nu^A_e\).
By (WC1) and Cauchy–Schwarz,
\[
 \langle T_s m_A^u-M_A,M_B\rangle
 \le \|M_A\|_2\|M_B\|_2-\langle M_A,M_B\rangle
 \le \tfrac12\|M_A-M_B\|_2^2 .
\]
The norm on the right is \(Q_r'(f^A-f^B)\), proving the claim.

Let \(\epsilon=\gamma\{A\ne B\}\). For \(r<q<1\), the Gaussian
hypercontractive inequality and the multiplier comparison
\(m r^{m-1}\le q^m/[er\log(q/r)]\) give
\[
   Q'_r(f^A-f^B)\le
      \frac{(2\epsilon)^{2/(1+q)}}{er\log(q/r)}.                \tag{TQ2}
\]
Indeed \(T_{\sqrt q}\) contracts \(L^{1+q}\) into \(L^2\),
and \(\sum_i\gamma(A_i\triangle B_i)=2\epsilon\).
Choosing \(q-r=(1-r)/\log(1/\epsilon)\) for
\(0<\epsilon<e^{-2}\) gives the bound
\(C_I\epsilon^{2/(1+r)}\log(1/\epsilon)\) for \(r\in I\Subset(0,1)\).
If the mismatch is contained in a fixed compact set, the derivative
Mehler kernel is uniformly bounded there for \(r\in I\); hence
\(Q'_r(f^A-f^B)\le C_{I,R}\epsilon^2\).

### Tagged measure tests on a full-rank region

Assume in addition that the normals of \(B\) are calibrated by
its own pair gradients wherever its reduced interfaces carry
measure, as holds for a stationary regular partition and the
regular simplex. Let \(U\) be an open set where the centered label
map \(d\mapsto\sum_i d_i B_i^\natural\) has rank two. Write
\(u_e^B=F_e^B/|F_e^B|\) on \(U\).
For a smooth compact test function \(\chi\) supported in \(U\)
and a tag \(e\), there is a smooth compact tensor field \(C\)
supported in \(U\) with
\[
      (C_i-C_j)\cdot u^B_f
          =\chi\,1_{\{f=e\}},\qquad f=(i,j).
\]
To see this, the three smooth tensors \(d_f\otimes u_f^B\) are
independent by the inverse of the rank-two label map and
independence of the three symmetric matrices \(d_f d_f^{\mathsf T}\).
Invert their pointwise Gram matrix on \(U\) and multiply by \(\chi\).

The normal measure pairing against \(C\) and (TQ1) give
\[
 \begin{split}
 \left|\int\chi\,d(\nu^A_e-\nu^B_e)\right|
 &\le \left|\sum_i\int(f_i^A-f_i^B)\,
                        \operatorname{div}_\gamma C_i\,d\gamma\right|\\
 &\quad+\sqrt{Q'_r(f^A-f^B)}
      \left(\sum_{f=(i,j)}\int_{\operatorname{supp}C}
              \frac{|C_i-C_j|^2}{|F_f^B|}\,d\nu_f^A\right)^{1/2}.
                                                               \tag{TQ3}
 \end{split}
\]
The remaining mismatch in the boundary pairing is
\((u_f^B-N_f^A)\cdot(C_i-C_j)\) on tag \(f\), and
\(|u_f^B-N_f^A|^2=2(1-u_f^B\cdot N_f^A)\). Thus weighted
Cauchy–Schwarz gives (TQ3). By the uniform perimeter bound (FR2),
the test constants are bounded in terms of the correlation band,
the gradients and local rank margin of \(B\), and the fixed
support and first derivatives of \(\chi\).

For the regular simplex \(T\) the rank-two condition holds at
every finite point. Its three constant pair normals are the
images of their label directions under one invertible linear
map, up to a common positive scale. The matrix of its smoothed
score gradients is consequently a positive weighted sum of the
three outer products of label directions, composed with that map.
All Gaussian smoothed ray weights are strictly positive. Formula
(TQ3) therefore yields a quantitative weak bound on each tag
throughout any fixed compact window. This uses actual second
variation at \(A\), with no topological or graph assumption.

## Exact energy of a compatible dormant split

Let \(A\) be an ordinary balanced planar three-cell noise-stability
maximizer at \(0<r<1\). Suppose there is a measurable part \(\Gamma\)
of one true \(i,j\) interface where the third label \(k\) has
strictly intermediate normal score gradient, and all differences
of the three label gradients are parallel to the true normal
\(n=N_{ij}\). For every \(\Gamma\)-point use oriented label vectors
\[
 d_e=\mathbf e_i-\mathbf e_j,\quad
 d_f=\mathbf e_i-\mathbf e_k,\quad
 d_g=\mathbf e_k-\mathbf e_j,\quad d_e=d_f+d_g.
\]
They can be converted to any convention by reversing the
corresponding directions. Let \(B=T_r m_A^N\), and write
\[
 d_e^{\mathsf T}B=(a/r)n,\qquad
 d_f^{\mathsf T}B=(b_f/r)n,\qquad
 d_g^{\mathsf T}B=(b_g/r)n,\qquad b_f+b_g=a.
\]
Here \(a,b_f,b_g\) are positive. Choose a measurable
\[
             0\le \alpha
                    \le (1-r)\frac{b_f b_g}{a^2}.             \tag{TW1}
\]
Form an artificial positive tagged measure tuple \(\eta\)
by subtracting \(\alpha\nu_e^A|_\Gamma\) from tag \(e\) and
adding the same measure to each of \(f,g\). The added measures
are supported on the original \(i,j\) interface. These are
abstract surface measures and need not be realized by an
ordinary maximizing partition. Then the adaptive directional
energy on the artificial tuple stays exactly at the original
maximum:
\[
 \sup_{|u_h|\le1}\left\|T_{\sqrt r}
                 \sum_h d_h\otimes u_h\,\eta_h\right\|_2^2
             = S'_r(A).                                    \tag{TW2}
\]
Thus the adaptive energy by itself cannot detect a sufficiently
small artificial split along a gradient-compatible dormant
wall. The strict compatibility requirement in the compactness
classification is substantive even after retaining the exact
variational value.

### Proof

Write \(s=\sqrt r\) and take any admissible vector directions
on \(\eta\). Outside \(\Gamma\), keep the corresponding original
direction fields \(w_h=u_h\). On tag \(e\) over \(\Gamma\), set
\[
 w=(1-\alpha)u_e+\alpha(b_fu_f+b_gu_g)/a,\qquad
 q=(b_gd_f-b_fd_g)/a,\qquad \delta=u_f-u_g.
\]
Pointwise on \(\Gamma\) the split tensor is exactly
\[
 (1-\alpha)d_e\otimes u_e+\alpha d_f\otimes u_f+
               \alpha d_g\otimes u_g
     =d_e\otimes w+\alpha q\otimes\delta.
\]
Thus the full tensor is \(m_A^w+R\), where
\(R=\alpha q\otimes\delta\,\nu_e^A|_\Gamma\). Directions are
assigned arbitrary values on zero measure parts.

Let \(\|\cdot\|_a^2\) be the original weighted interface norm
summing vector coordinates, and let \(P_V\) project each
coordinate onto the original translation modes. The weighted
Jensen identity on \(\Gamma\) gives
\[
  \|w\|_a^2+
       \int_\Gamma \alpha\,\frac{b_fb_g}{a}|\delta|^2\,d\nu_e^A
             \ \le\ \sum_h\int a_h\,d\nu_h^A =rS'_r(A).
                                                               \tag{TW3}
\]
Indeed, first perform the weighted average of \(u_f,u_g\), whose
Jensen remainder has precisely the coefficient in (TW3), and
then average that vector with \(u_e\). Since all directions have
norm at most one, the terms before averaging use at most the
original weight \(a\).

The same-tag estimate (G1), on the original tag \(e\) alone,
bounds the residual:
\[
 r\|T_s R\|_2^2
       \le \int_\Gamma a\alpha^2|\delta|^2\,d\nu_e^A.           \tag{TW4}
\]
For this, use \(|q|^2=2[(b_g/a)^2+(b_f/a)^2+b_fb_g/a^2]\le2\)
since \(d_f\cdot d_g=-1\). By pointwise Gaussian kernel positivity,
the residual norm squared is at most twice the scalar squared
norm of \(T_s(\alpha|\delta|\nu_e^A|_\Gamma)\). The scalar estimate
with factor two is exactly (G1) for one tag. It extends by
approximation in the original weighted interface space.

The residual is orthogonal after smoothing to the original
translation modes. Indeed, the smoothed scalar tensor for
\(s_v=N\cdot v\) has kernel pairing with \(R\) given by
\(q^{\mathsf T}Bv=0\) on \(\Gamma\). This last identity follows
from the definition of \(q,b_f,b_g\). The argument is applied
separately to each vector coordinate of \(w\). The pairings
follow by Cauchy–Schwarz and the single-tag integrability from
(G1), or by initial bounded compact truncation.

Put \(t=\|w-P_Vw\|_a\) and \(b=\sqrt r\,\|T_sR\|_2\). The
first-block gap (G17) gives
\[
 r\|T_s m_A^w\|_2^2\le\|w\|_a^2-(1-r)t^2,\qquad
 \|T_s m_A^{w-P_Vw}\|_2\le t .
\]
The cross term with \(R\) involves only \(w-P_Vw\), by the
orthogonality. Consequently
\[
 \begin{split}
 r\|T_s(m_A^w+R)\|_2^2
 &\le \|w\|_a^2-(1-r)t^2+2\sqrt r\,tb+b^2\\
 &\le \|w\|_a^2+\frac{b^2}{1-r}.
 \end{split}
\]
By (TW1) and (TW4), the last term is bounded by the Jensen
remainder in (TW3). This proves the upper bound in (TW2).
For the lower bound select the original normals, with the
common direction \(n\) on both added oriented tags. The two
signed pieces add to the original tensor at each split point,
so the resulting energy is precisely \(S'_r(A)\).
