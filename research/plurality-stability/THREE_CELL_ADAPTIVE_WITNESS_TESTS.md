# Matched mass in the adaptive surface comparison

Let \(A\) be a balanced planar Gaussian three-cell global maximizer at
\(.9335\le r<1\). Put \(h=\sqrt{1-r^2}\), \(s=\sqrt r\) and
\(\epsilon=1-r\). Write \(T\) for the centered regular tripod.
All derivatives keep the cells fixed.

We give two tests for the shortfall of the unoriented interaction
\(\mathcal E\) below \(S'_r(T)\) at a right contact. The first
retains a metric perimeter gain **and** the cost of the three affine
witnesses. The second recovers the full residual by testing with
matched measures on just one pair. Their supports may be confined
to arbitrarily small disks. The tests act on the whole interface
after smoothing. They do not change the colors in those disks, where
[finite-site edits](THREE_CELL_FINITE_SITE_EDITS.md) would lose.

## The metric gain and the residual

Use cyclic tags \(e=ij\), \(d_e=e_i-e_j\), \(q_e=d_e/\sqrt2\) in
the Euclidean label plane, \(N_e\) from \(i\) to \(j\), and Gaussian
arclength \(\nu\) on the tagged union. Set
\[
 \lambda_e=r^{-1}|\nabla T_r(1_{A_i}-1_{A_j})|,\qquad
 Zu=T_s\sum_e d_e\otimes u_e\,\nu_e,\qquad
 C_e=d_e^{\mathsf T}T_s Zq,\qquad b_e=q_e\cdot C_e .
\]
Here \(T_t\) uses the relative Mehler kernel and the two direction
coordinates may be identified with the label plane. Define
\[
 \mathcal E=\|Zq\|_2^2=\int b\,d\nu,\quad
 R=\int(|C|-b)\,d\nu,\qquad
 M=\int\frac{(\lambda-|C|)^2}{\lambda}\,d\nu,\qquad
 \Delta=S'_r(A)-\mathcal E .
\]
This is the [JT4 interaction](THREE_CELL_COUPLED_TRANSLATION_TEST.md#a-lower-bound-using-unoriented-interface-measures).
In the squared dual formula
\[
 S'_r(A)=\sup_G\left(2\int |d_e^{\mathsf T}T_sG|\,d\nu-\|G\|_2^2\right)
                                                               \tag{1}
\]
the choice \(G=Zq\) gives \(\mathcal E+2R\). Each integrand norm
is a distance between two rows of the same matrix field, so the
triangle inequality holds even across a change of tag.
Formula (1) follows by scaling the
[metric dual AS1](THREE_CELL_ADAPTIVE_SURFACE_VARIATIONAL_PROBLEM.md#a-dual-formula-with-metric-surface-weights)
and using [normal saturation WC1](THREE_CELL_WEIGHTED_PERIMETER_CONTACT.md#a-direction-supremum-for-the-correlation-derivative).
The scalar discrepancy \(M\) compares these distances with the
actual score gradients, as in the
[diagonal bound UR3](THREE_CELL_ADAPTIVE_SURFACE_UNRESTRICTED_DIRECTIONS.md#the-unique-scalar-diagonal-and-quantitative-weight-rigidity).

Let \(\tau_e\) be the largest mass of equal-mass, equal-first-moment
submeasures of \(\gamma|_{A_i}\) and \(\gamma|_{A_j}\), as in
[AW3](THREE_CELL_AFFINE_WITNESS_COST.md#from-four-points-to-maximal-matched-mass).
Write \(D=\min_B\int|N-Bq|^2\,d\nu\) over linear maps between the
two planes. If \(S'_r(A)\le S'_r(T)\), then
\[
 \boxed{\quad
 (2-r)\Delta\ \ge\ 2R+\tfrac35 M+
       \frac{1-r}{3000h}\min(90D,1/3)
 \ \ge\ 2R+\tfrac35 M+\frac{1-r}{3000h}\sum_e\tau_e^2 .
 \quad}                                                       \tag{MW1}
\]
The estimate retains the metric gain while charging for the witnesses.
For the witness term alone the geometric part of the proof gives the
stronger bound
\[
 \sum_e\tau_e^2\le90D,\qquad
       \Delta\ge \frac{1-r}{1800h}\sum_e\tau_e^2 .              \tag{MW1a}
\]
Indeed the second inequality follows from the first by
[AW4](THREE_CELL_AFFINE_WITNESS_COST.md#removing-the-score-gradient-weight).
This doubles the coefficient in AW1 without a slope hypothesis.

### A positive remainder after the metric test

Give the interface space the norm
\(\|u\|_\lambda^2=\int\lambda |u|^2\,d\nu\). Put
\(S=Z^*Z\), \(B_0=I-ZZ^*\) in their respective Hilbert spaces.
By [G1–G3 and G17](THREE_CELL_GLOBAL_OBSTRUCTIONS.md), \(Z\) is a
contraction, \(SN=N\), \(\int\lambda\,d\nu=S'_r(A)\), and \(S\)
is at most \(rI\) on the orthogonal complement of translations
\(v\cdot N\), coordinate by coordinate. Indeed
\(\lambda S=K\) is the scalar tagged kernel of JT4. In particular
\(Sq=C/\lambda\). More generally \(Z^*G=d_e^{\mathsf T}T_sG/\lambda\)
on the surface, first on bounded tests and then by density and the
boundedness of point evaluation after smoothing. Thus (1) applies
to all \(L^2\) tests, and \(M\) is finite since \(\lambda>0\)
almost everywhere and \(\|Sq\|_\lambda<\infty\).

Let \(g=q-\Pi q\), with \(\Pi\) the orthogonal projection onto
translations. Then
\[
 \begin{split}
 \Delta&=\langle q,(I-S)q\rangle_\lambda
       =2R+M+\langle Zq,B_0Zq\rangle_2 ,\\
 \langle Zq,B_0Zq\rangle_2
       &=\langle g,S(I-S)g\rangle_\lambda
         \ \ge\ (1-r)\|Zg\|_2^2.                              \tag{MW2}
 \end{split}
\]
Indeed \(\|(I-S)q\|_\lambda^2=2R+M\) by expanding the square.
Subtracting this from the first pairing gives the second line,
where the bound follows by the spectral theorem. In particular,
since \(\|Zg\|_2^2=\|g\|_\lambda^2-\Delta\),
\[
                (2-r)\Delta\ge2R+M+(1-r)\|g\|_\lambda^2 .      \tag{2}
\]
This keeps both costs in one inequality. Adding separate lower
bounds for the same \(\Delta\) would not justify (2).

### Passing to the unweighted fit

We use \(h\int\lambda\,d\nu\le hS'_r(T)\le3\phi(0)^2<.48\).
The second bound follows from the simplex perimeter \(3\phi(0)/2\)
and the conditional derivative bound \(2\phi(0)/h\) for \(\lambda\).
Write \(x=h\|g\|_\lambda^2,\ y=hM\).
If \(y\ge .00002\), then
\(\epsilon/(3\cdot3000)\le .4y\), enough in (2). Otherwise we show
\[
                             D\le33x+150y.                     \tag{3}
\]

First \(H=\int qq^{\mathsf T}d\nu\succeq .18I\).
Any two tag lengths sum to a cell perimeter, at least
\(\phi(\Phi^{-1}(1/3))>.36\).
If the shortest length is \(t<.18\), the others are at least
\(.36-t\). Interpolate these three lower lengths between
\((0,.36,.36)\) and \((.18,.18,.18)\). The smallest eigenvalues
at the endpoints are \(.18,.27\), using \(q_e\cdot q_f=-1/2\)
for distinct tags. If \(t\ge .18\) use the second endpoint.

By the [conditional row estimate in AW4](THREE_CELL_AFFINE_WITNESS_COST.md#removing-the-score-gradient-weight),
\(h|C|\ge hb\ge .30\). For any unit \(u\), put
\(v=h\int\lambda(q\cdot u)^2d\nu\).
Cauchy–Schwarz gives
\[
 .054\le h\int |C|(q\cdot u)^2d\nu\le v+\sqrt{yv}.
\]
It follows that \(v>.052\). Write \(Q=\int qq^{\mathsf T}h\lambda\,d\nu\),
\(W=\int NN^{\mathsf T}h\lambda\,d\nu\), and
\(J=W^{-1/2}(\int Nq^{\mathsf T}h\lambda\,d\nu)Q^{-1/2}\).
Both matrices being inverted are positive definite by the preceding
bound and full active rank. The two least squares residuals satisfy
\[
 \begin{split}
 x&=\operatorname{tr}\big[Q(I-J^{\mathsf T}J)\big],\\
 z&=\min_B h\int\lambda |N-Bq|^2\,d\nu
     =\operatorname{tr}\big[W(I-JJ^{\mathsf T})\big]\le (.48/.052)x .
 \end{split}
\]
These identities follow by completing squares. The two factors
subtracted from identity are contractions by Cauchy–Schwarz and
the two differences have equal trace.

The minimizing \(B\) for \(z\) has norm at most two by the two-tag
interpolation in AW4, now using lengths and conditional means for
\(h\lambda\,d\nu\). Thus \(|N-Bq|\le3\) and
\[
 .30D\le h\int |C|\,|N-Bq|^2d\nu
       \le z+3\sqrt{yz}\le 1.05 z+45y .
\]
This gives (3). Since \(90\cdot33<3000\) and
\(90\cdot150\epsilon/3000<.30\), (2) proves the first part of MW1.

### Summing the affine witnesses

Here we sharpen [AW5–AW6](THREE_CELL_AFFINE_WITNESS_COST.md#the-ordinary-normal-error-controls-all-three-matched-masses)
to \(\sum_e\tau_e^2\le90D\) without the slope hypothesis.
Use \(\tau_e\le1/3\) if \(D\ge1/270\). Otherwise let \(B\) minimize
the unweighted error and put \(v=\max_e\big||Bq_e|-1\big|\).

If \(v>.24\), a tag attaining it has length at most \(D/.24^2\).
As in AW5, each of its incident cells loses at most
\(2(1+.24^{-2})D\) in centroid projection relative to the upper
halfspace of mass \(1/3\) in the fitted inward direction on its
other tag. Indeed normalization costs at most twice the squared
normal error in projection, and a short-tag point costs at most
two. If that fitted vector vanishes, any unit direction obeys the
same estimate. The two cells cover all three pairs. Applying AW6
with the appropriate signed halfspace distance gives
\(\sum_e\tau_e^2\le12\phi(0)(1+.24^{-2})D<90D\).

If \(v\le .24\), each eigenvalue of \(B^{\mathsf T}B\) lies in
\([1+v^2-10v/3,1+v^2+10v/3]\). Indeed the three sampled squared
lengths lie in \(1+v^2+[-2v,2v]\) and the double-angle interpolation
coefficients of AW5 sum to one with absolute sum at most \(5/3\).
For the orthogonal polar factor \(O\) this gives
\(\|B-O\|\le2.06v\), by squaring the bounds \(1\pm2.06v\)
on the singular values. With \(P=\int d\nu\), the unit-difference
linear regret \(L_0\) of AW5 in this frame satisfies
\[
 P-3\phi(0)/2+L_0\le D/2+(2.06)^2 Pv^2/2 .
\]
Thus \(P<.686\), each tag has length above \(.72-P>.034\)
and \(v^2\le D/.034\). Since \(P\ge3\phi(0)/2\) by the balanced
Gaussian perimeter minimum used in AW5, \(L_0<44D\) for \(D>0\),
with \(L_0=0\) at zero. Sum AW6 for the three score differences.
On each cell each of the two wrong-side losses is bounded by the
pointwise regret, and both witness restrictions are dominated by
the cell measure. Hence \(\sum_e\tau_e^2\le4\phi(0)L_0\le90D\).
This permits overlapping witnesses and completes MW1.

## Recovering the full residual from one inseparable pair

Fix one tag \(a=ij\) with \(\tau_a>0\). Choose **any** nonzero
matched witness \(\mu_i^0,\mu_j^0\) on this pair. Let
\(\mathcal W\) consist of differences \(\eta=\mu_i-\mu_j\)
of matched witnesses supported on the same two measurable sets
as the original witness, with each mass fixed at half its original
value. All measures must still be dominated by their cell measures.
For instance one can use the union of the at most four disks
in [AW3](THREE_CELL_AFFINE_WITNESS_COST.md#from-four-points-to-maximal-matched-mass),
with radii as small as desired. Another choice is to use the
maximal witness and fix any fraction strictly between zero and one
instead of half.

Use only the following vector space of dual tests, with finite
linear combinations and arbitrary real coefficients:
\[
 \mathcal V_a=\operatorname{span}\left\{
       ZZ^*\big((d_a\otimes c)\,T_s\eta\big):
            \eta\in\mathcal W,\ c\in\mathbb R^2\right\}.
\]
Thus one first smooths a signed witness, takes its weighted trace
on the interfaces, then smooths the resulting surface field.
The supremum in (1) is unchanged on restriction to \(\mathcal V_a\).
There is also a quadratic formula with the two gains of MW2 removed:
\[
 \boxed{\quad
 \Delta-2R-M=
   \sup_{G\in\mathcal V_a}
   \big(2\langle Zq,B_0G\rangle_2-\langle G,B_0G\rangle_2\big)>0 .
 \quad}                                                       \tag{MW3}
\]
Neither assertion needs the derivative comparison. In particular
at least one individual witness gives a positive improvement after
optimizing the scalar multiple of its test. There is no uniform
bound here on the coefficients needed to approach the supremum.

### Why the weighted traces are dense

The map \(Z\) is injective. For \(u\) of finite weighted norm,
\(m^u=\sum d_e\otimes u_e\,\nu_e\) is a finite measure by
[IB1](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux)
and Cauchy–Schwarz. If \(Zu=0\), injectivity of Gaussian smoothing
gives \(m^u=0\). Mutual singularity of the tagged arclengths gives
\(u=0\). For any finite signed measure \(\sigma\), \(T_t\sigma\)
at \(0<t<1\) is real analytic. Indeed, after a nonvanishing Gaussian
factor it is the Laplace transform of \(\sigma\) multiplied by a
strictly decaying Gaussian, at a nonsingular linear change of
argument. This transform is entire by Gaussian domination on
compact sets. Evaluation on imaginary arguments gives injectivity
by Fourier uniqueness.

Suppose \(u\) is orthogonal to all
\(Z^*((d_a\otimes c)T_s\eta)\) in the weighted space. For each
fixed \(c\), the real analytic function
\[
             F(x)=(d_a\otimes c):T_r m^u(x)
\]
then integrates to zero against every \(\eta\in\mathcal W\).
The colon denotes the matrix inner product. This uses Mehler
factorization and Fubini, justified also for absolute values by
finiteness of \(m^u\) and \(|\eta|\le\gamma\).

Write \(\mu_i^0=w\,d\gamma\). Some set \(E=\{w\ge b\}\) for
\(b>0\) has positive measure. We can restrict \(E\) to a bounded
disk. Perturb the chosen fraction of \(\mu_i^0\) by a small signed
multiple of \(f\,d\gamma\) on \(E\), for any bounded \(f\) there
orthogonal to \(1,x_1,x_2\). The density stays between zero and one,
and the other measure stays fixed. Subtracting the old test shows
\(\int_E F f\,d\gamma=0\). Take \(f\) to be the difference of \(F\)
from its affine projection on \(E\). It is bounded there, so \(F\)
agrees with an affine function on a positive-measure set and hence
everywhere. The last implication follows also by applying analytic
uniqueness first on lines with positive-measure sections and then
in the transverse variable.

An affine function is the Mehler smoothing of an affine density
against \(\gamma\), dividing its linear part by \(r\). Injectivity
would therefore make \((d_a\otimes c):m^u\) absolutely continuous,
whereas it is supported on the interfaces. Thus it vanishes. Since
**every** \(d_a\cdot d_e\) is nonzero for three labels, varying \(c\)
gives \(u=0\). This proves the claimed density. The last argument
would miss tags disjoint from \(a\) with more labels.

It follows that \(\mathcal V_a\) is dense in the closure of the range
of \(Z\). This contains the optimal test \(ZN\) of (1). The
integral of the norm in (1) is continuous in \(G\), since the
difference is bounded in absolute value by
\(\sqrt{\int\lambda\,d\nu}\,\|Z^*(G-G')\|_\lambda\).
This proves the assertion about (1). Completing the square in the
positive semidefinite form \(B_0\) and approximating \(Zq\) proves
the equality in MW3. If its value were zero, MW2 and injectivity
would give \(g=0\) and \(\Delta=0\), impossible by AW1. A nonzero
linear pairing in MW3 must already occur on one generator, proving
the last assertion.

## What a right contact still requires

A nonsimplex maximizer has all three \(\tau_e>0\) by the
[one-pair theorem](THREE_CELL_SEPARATED_COMMON_LEVEL.md).
At a right contact define
\[
               L=S'_r(T)-\mathcal E-2R-M .
\]
Then \(L>0\) by MW3. For any finite list of the preceding tests
\(G_j\) on any one pair, put \(b_j'=\langle Zq,B_0G_j\rangle_2\)
and \(H'_{jk}=\langle G_j,B_0G_k\rangle_2\). Necessarily
\[
                 \begin{pmatrix}L&(b')^{\mathsf T}\\ b'&H'\end{pmatrix}
                    \succeq 0 .                               \tag{MW4}
\]
This follows from MW3 by homogenizing the quadratic inequality.
Conversely all these inequalities imply the contact slope bound.
Thus to rule out such a contact it suffices to find a finite list
violating MW4. The mass fit in MW1 bounds the shortfall from below
at a contact. Neither density nor positivity compares it from above
with the actual residual. Establishing that comparison for arbitrary
maximizing networks remains open.
