# Hermite constraints from Gaussian measure-preserving rotations

Compact Gaussian measure-preserving transports give finite
moment constraints for actual noise-stability maximizers.
The first-variation equations couple adjacent Hermite degrees.
The second variation couples degrees two apart and excludes any
continuous orthogonal stabilizer in the minimal active dimension.
These constraints apply without a smoothness assumption on the cells.

## A compact transport and its polynomial limit

Let \(f_i=1_{A_i}\) and \(f_{i,m}=\Pi_m f_i\) be its Hermite
projections. Fix \(0<r<1\), a real skew matrix \(J\), and a vector
\(w\). For a real function \(h\) define the field
\(X_h=J(\nabla h-hx)\).
Because \(e^{-|x|^2/2} X_h=J\nabla(e^{-|x|^2/2}h)\), one has
\(\operatorname{div}_\gamma X_h=0\). For \(h(x)=w\cdot x\)
use compact smooth cutoffs \(h\chi_R\), where \(\chi_R\) is one
on the ball of radius \(R\) and vanishes outside radius \(2R\).
Their smooth flows preserve Gaussian measure exactly, and
therefore preserve every cell mass. The limiting differential
operator is
\[
 D=X_h\cdot\nabla=(Jw)\cdot\nabla-(w\cdot x)L_J,\qquad
 L_J=(Jx)\cdot\nabla .
\]
Gaussian integration by parts makes both operators skew on
polynomials. Write \([U,V]=UV-VU\).

For compact flows the first and second derivatives of stability
are the pairings with \([D,T_r]\) and \([D,[D,T_r]]\) respectively,
where \(D\) in these expressions first denotes the cutoff
operator. This follows by simultaneously moving the two
variables in the Mehler kernel and differentiating at zero.
It can first be checked against polynomial functions by
integration by parts. The resulting kernel expressions also
hold for bounded measurable \(f_i\), because the flow only
acts on the kernel. As \(R\to\infty\), the derivative kernels
converge in \(L^2(\gamma\otimes\gamma)\). Each is bounded by a
fixed polynomial in \((x,y)\) times the Mehler kernel, since
the cutoff fields and their derivatives have uniform polynomial
bounds. The square of the Mehler kernel times the Gaussian
densities has strictly negative quadratic exponent at
\(r<1\). This proves the claimed convergence and gives the
polynomial limit without differentiating indicators. At an
actual maximizer the first limit is zero and the second is
nonpositive.

## Finite adjacent-degree equations and second variation

The operator \(L_J\) preserves chaos and has norm at most
\(m\|J\|_{\rm op}\) on chaos \(m\). Indeed, noise commuting
with rotations identifies the chaos action with the symmetric
tensor power of the underlying orthogonal representation;
its derivative is the sum of \(m\) copies of the generator.
Multiplication by \(w\cdot x\) shifts degree by one and has
raising part \(a_w^*=w\cdot(x-\nabla)\), of norm at most
\(|w|\sqrt{m+1}\) from chaos \(m\). This follows from
\(a_w a_w^*=a_w^*a_w+|w|^2\) and
\(\sum_j\|\partial_j g_m\|_2^2=m\|g_m\|_2^2\).
Consequently the only blocks of \(D\) are
\[
 D_{m+1,m}=A_m=-a_w^*L_J,\qquad D_{m,m+1}=-A_m^*,\qquad
 \|A_m\|\le b_m=|w|\|J\|_{\rm op}m\sqrt{m+1}.
\]
In particular \(A_0=0\). Put \(c_m=(1-r)r^m\) and
\(W_m=\sum_i\|f_{i,m}\|^2\).
The exact first variation reads
\[
     \sum_{m\ge1} c_m\sum_i
              \langle f_{i,m+1},A_m f_{i,m}\rangle=0 .        \tag{MP1}
\]
The two off-diagonal blocks of \([D,T_r]\) are
\(c_m A_m\) and its adjoint, so (MP1) is the derivative
equation divided by two.

For a head through degree \(N\ge2\) let
\(E_N=1-\sum_{m=0}^N W_m\), the exact remaining Parseval mass
of the ordinary labels. Cauchy–Schwarz bounds the error after
keeping the pairs \(m=1,\ldots,N-1\) in (MP1) by
\[
       \sup_{m\ge N}(c_m b_m)\sqrt{E_N(E_N+W_N)}.              \tag{MP2}
\]
This test uses the actual candidate's Hermite coefficients
and does not require stationary label prices. The ratios
\(r\sqrt{(m+1)(m+2)}/m\) of successive \(c_m b_m\) decrease
to \(r<1\), so the scalar supremum is a finite comparison.

The second variation operator \(B=[D,[D,T_r]]\) has blocks
\[
 \begin{split}
 B_{m,m}
   &=2c_{m-1}A_{m-1}A_{m-1}^*-2c_m A_m^* A_m,\\
 B_{m+2,m}
   &=(c_m-c_{m+1})A_{m+1}A_m,\qquad
 B_{m,m+2}=B_{m+2,m}^* .                                     \tag{MP3}
 \end{split}
\]
At \(m=0\) the first term is zero. These formulas follow by
multiplying the adjacent blocks of \(D\) and \([D,T_r]\).
The polynomial growth of the block norms is dominated by
the exponential factors, so the pairings converge absolutely.
For example, the error when retaining only both indices
at most \(N\) is bounded by
\[
 \begin{split}
 & E_N \sup_{m>N}\big(2c_{m-1}b_{m-1}^2+2c_m b_m^2\big)\\
 &\quad +2\sqrt{E_N(E_N+W_N+W_{N-1})}
       \sup_{m\ge N-1}\big((c_m-c_{m+1})b_m b_{m+1}\big).
 \end{split}                                                    \tag{MP4}
\]
The finite head is therefore at most this error at an actual
maximizer. Polarization in \(w\) gives matrix second-variation
constraints, with only a two-by-two matrix in the plane.

## No continuous active rotational symmetry

Suppose an actual maximizing partition is invariant cellwise
under \(\exp(tJ)\). Then \(L_J f_{i,m}=0\) for each chaos,
so \(A_m f_{i,m}=0\). By (MP3) all two-up terms and all the
negative diagonal terms vanish on this partition. Its limiting
transport second variation is therefore
\[
   2\sum_{m\ge1} c_{m-1}\sum_i
                \|(Jw)\cdot\nabla f_{i,m}\|_2^2.              \tag{MP5}
\]
Here \(D f_{i,m}\) on these invariant polynomials is just
\((Jw)\cdot\nabla f_{i,m}\), the lowering block
\(-A_{m-1}^*f_{i,m}\). Since (MP5) is nonnegative and must
be nonpositive, every directional derivative in
\(\operatorname{im}J\) vanishes. The Hermite expansion then
makes every cell indicator independent of those directions.
The orthogonal space where the partition actually depends on
its coordinates therefore has a finite cellwise orthogonal
stabilizer. To see the finiteness, an infinite closed subgroup
of the orthogonal group has distinct elements tending to
the identity. Their real skew logarithms, normalized by
their norms, have a subsequential unit limit \(J\).
Integer powers of those elements converge to \(\exp(tJ)\)
for each fixed \(t\), and closedness gives a nontrivial
one-parameter subgroup. This would contradict minimality of
the active space.

In particular, for a radial nonconstant partition in dimension
\(d\ge2\), isotropy makes (MP5) equal to
\[
          \frac{2(1-r)|Jw|^2}{d}\,S'_r(A)>0
                       \quad \text{if }Jw\ne0.
\]
At least one compact cutoff transport has strictly positive
second variation. Radial ordinary partitions with positive
balanced cell masses are thus excluded at every positive
correlation.

## A quantitative planar angular requirement

In the plane use \(J\) for the unit rotation by \(90^\circ\)
as a skew operator, and sum the two limiting Hessians for
\(w=e_1,e_2\). Put
\(g_i=\sum_m r^{m/2} L_J f_{i,m}\).
The series and its Gaussian first derivatives converge in \(L^2\).
The sum of these two Hessians, denoted by \(H_{\rm tr}\), satisfies
\[
 \frac{H_{\rm tr}}{2(1-r)}
   =S'_r(A)-\frac{3+r}{r}\sum_i\|g_i\|_2^2
       +\frac{1-r}{2r}\sum_i\|(x-2\nabla)g_i\|_2^2 .          \tag{MP6}
\]
To derive it let \(a_j=\partial_j\), \(a_j^*=x_j-\partial_j\),
\(N=\sum_j a_j^*a_j\), and \(R^*=\sum_j(a_j^*)^2\).
The three sums of products of the two raising blocks are
\(- (m+2)L_J^2\), \(m-(m-2)L_J^2\), and \(R^*L_J^2\),
for \(A_m^*A_m\), \(A_{m-1}A_{m-1}^*\), and \(A_{m+1}A_m\),
respectively. These identities follow from the commutators
of \(L_J\) with the two creation and annihilation operators.
Substitution into (MP3) yields the form
\(S'_r(A)+\frac{1-r}{r}\sum_i\langle g_i,
(N-(R+R^*)/2)g_i\rangle-\frac{2(1+r)}r\sum_i\|g_i\|^2\).
The identity
\(N-(R+R^*)/2=\tfrac12\sum_j(a_j^*-a_j)^*(a_j^*-a_j)-1\)
gives (MP6). Hence an actual planar maximizer satisfies
\[
             (3+r)\sum_i\|g_i\|_2^2\ \ge\ r S'_r(A)
\]
and the stronger lower bound on the left given by the last
nonnegative term of (MP6). This constrains the actual
smoothed angular variation, independently of any interface
normal saturation assumptions.
