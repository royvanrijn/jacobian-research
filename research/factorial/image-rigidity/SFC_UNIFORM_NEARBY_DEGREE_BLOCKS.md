# A uniform Gaussian test for nearby factorial columns

Let \(F=\sum_{j=1}^s c_j X^{\alpha_j}\ne0\) have distinct ordinary
exponent columns, \(s\ge2\), and \(\Lambda(X^\alpha)=\prod\alpha_\nu!\).
Fix \(s\) and a positive start \(n\). Write \(I=[n,n+s-1]\cap\mathbb Z\).
Measure the distances by
\[
           S_{ij}=\sum_\nu\frac{(\alpha_{\nu i}-\alpha_{\nu j})^2}
                                    {\max(\alpha_{\nu i},\alpha_{\nu j})}
\]
with joint zeros omitted. Group the columns by increasing total
degree, with group sizes \(r_1,\ldots,r_b\). For each varying
coordinate put \(a_\nu=\min_j\alpha_{\nu j}\). Suppress constant
coordinates, which only multiply each moment by a nonzero factor.
For \(\max S_{ij}<1/2\), all remaining \(a_\nu>0\). Use the metric
\(\langle u,v\rangle_a=\sum_\nu u_\nu v_\nu/a_\nu\).

**Theorem 1 (single and doubled degrees).** Suppose every \(r_g\le2\).
There is a computable \(\delta(s,n)>0\) such that some
\(\Lambda(F^m)\ne0\) on \(I\) if \(\max S_{ij}\le\delta(s,n)\)
and one of the following holds for unit directions \(u_g\)
along the paired differences in this metric.

1. After orientations, \(\langle u_g,u_h\rangle_a\ge1-\delta(s,n)\)
   for every pair of directions.
2. We have \(|\langle u_g,u_h\rangle_a|\le\delta(s,n)\) for distinct
   directions indexed by \(g\ne h\), and \(n\ge10,\ n>2^b\).
3. We have \(n=1,\ s\le4\), with no angle condition.

In two variables the first condition is automatic, as it is in
every dimension with at most one pair. This is a support-size
window in characteristic zero, uniform in dimension, degrees,
degree gaps and coefficients. One can take \(s\) to be the
actual term count. A single term always works.

The [independent-height theorem for paired degrees](SFC_MULTIPLE_DOUBLED_DEGREE_INDEPENDENT_HEIGHTS.md)
fixes the offsets and assumes exact collinearity. The
[degree-cluster theorem](SFC_SEPARATED_DEGREE_CLUSTER_WINDOWS.md)
allows different directions in sufficiently separated clusters.
Here a finite recursion over **all** degree gaps is coupled to an
estimate uniform even for extremely unequal spacings within a
degree. The second case uses a smaller resultant after eliminating
the squared contrast coefficients of orthogonal pairs. For example
with three paired classes and no other columns it applies already
at start ten for nearly orthogonal directions.

## 1. A test allowing larger groups

Assume the columns **within each** nonsingleton group lie on a
line. Different groups can use different lines. Choose unit
directions \(u_g\) as above, and let \(R\) denote their Gram
matrix. Let \(\mathcal K\) be a nonempty compact semialgebraic
family over the rationals of real positive semidefinite correlation
matrices indexed by the nonsingletons. With no such group take the
unique empty matrix.

Assign the first \(r_1\) orders to the first group, the next
\(r_2\) to the second, and so on. For every nonempty contiguous
sublist \(J\) of groups let \(I_J\) be the union of its assigned
orders. Use arbitrary strictly increasing integer degrees \(d_g\)
on \(J\), taken to start at zero by translation. For each
\(R_0\in\mathcal K\), use centered real Gaussian coordinates
\(Z_g\) at order \(m\) with covariance given by the corresponding
principal submatrix of \(R_0/m\). The test requires that
\[
        \mathbb E\left(\sum_{g\in J}m^{d_g}P_g(Z_g)\right)^m=0
                   \quad(m\in I_J),\qquad \deg P_g<r_g          \tag{1}
\]
have only the all-zero tuple of complex polynomials. For
singletons use constants. Degenerate Gaussian laws are allowed.

**Theorem 2 (uniform transfer).** For fixed sizes, start and
\(\mathcal K\), the stated test over every sublist and every
integer degree choice is decidable by finitely many real
algebraic tests. If it passes, a computable \(\delta>0\)
gives a nonzero factorial moment in \(I\) whenever
\(\max S_{ij}\le\delta\) and \(R\) is within \(\delta\) of
\(\mathcal K\) in maximum entry norm. There is no lower bound on
the spacings of the columns along their lines.

The test is sufficient. Failure of a Gaussian system alone gives
no factorial counterexample. We prove Theorem 2 first.

## 2. A positive margin over unbounded integer degrees

For any nonzero tuple in (1), let \(w_g(m)=m^{d_g}\|P_g\|_\infty\)
using the maximum modulus of the coefficients, and
\(w_J(m)=\max_{g\in J}w_g(m)\). Divide the moment at each row by
\(w_J(m)^m\). We either find a failed test or construct a
rational lower bound \(\eta_J>0\) on the maximum absolute
normalized moment on \(I_J\), uniform over the allowed data.

For finitely many degree patterns this is effective. Normalize
the maximum coefficient over the tuple to one. All denominators
are positive on this compact set. Gaussian moments are rational
polynomials in the entries of \(R_0\) for each row, by expanding
the exponential of the covariance quadratic divided by two.
Real quantifier elimination on the real and imaginary parts
decides failure and, in its absence, certifies a positive
rational lower bound by a decreasing search. See Perrucci and
Roy, [Theorem 1](https://arxiv.org/pdf/1609.02879).
This handles single-group lists.

Induct on the list length, treating proper sublists first.
For a split into an initial part \(A\) and final part \(B\)
choose \(Q>1\) so large that dropping terms of normalized
coefficient modulus at most \(1/Q\) changes the normalized
row moment by less than \(\min(\eta_A,\eta_B)/2\). Here and
below we drop entire indicated groups. Indeed after expansion
at most \(s^m\) ordered products are removed, each with a small
factor. Every Gaussian mixed moment in them is bounded by
\((ms)!\), by pairing the at most \(m(s-1)\) factors of
covariance entries bounded by one in absolute value, or
directly by the Gaussian generating function.

Let \(l=\max I_A,\ t=\min I_B=l+1\), and let \(G\) be the degree
gap at this split. If both subtuples are nonzero then
\[
             \frac{w_B(t)}{w_A(t)}
                 \ge (t/l)^G \frac{w_B(l)}{w_A(l)}.
\]
The ratio is nondecreasing on all orders by the same comparison.
When \((t/l)^G\ge Q^2\), either \(w_B/w_A\le1/Q\) throughout
\(I_A\), or \(w_A/w_B\le1/Q\) throughout \(I_B\).
If a subtuple is zero use the other side. On the chosen side
its own normalizer equals the full one, so its margin survives
with at least half its size. This gives bounds for every split
whose gap exceeds its computable cutoff. When no such split
exists, only finitely many patterns remain. Apply the finite
test and take the minimum of the bounds. This proves termination.

Write \(\eta\) for the full-list margin. It persists with value
at least \(\eta/2\) for \(R\) sufficiently close to \(\mathcal K\).
Indeed each normalized coefficient has modulus at most one.
In every Gaussian pairing a product changes by at most \(ms\)
times the maximum entry discrepancy, by telescoping. Thus
\(s^m(ms)!\,ms\) suffices as a Lipschitz bound, independently of
degrees.

## 3. Exact bases and a dimension-free estimate

Put \(b_j=\alpha_j-a,\ D_\nu=\max_j b_{\nu j}\), and
\(\epsilon^2=\sum_\nu D_\nu^2/a_\nu\). By
[the row-extremes bound (11)](SFC_FACTORIAL_INTERACTION_WINDOWS.md#4-relation-to-distance)
we have \(\epsilon^2\le s(s-1)\max S_{ij}\) for \(\max S_{ij}<1/2\).
Since \(D_\nu\ge1\),
\[
            \sum_\nu 1/a_\nu\le\epsilon^2,\qquad
            \|b_j\|_a\le\epsilon .
\]
At order \(m\), let \(Y_\nu\) be independent unit-rate Gamma
variables of shape \(ma_\nu+1\) divided by \(ma_\nu\).
Integration or the rising factorial formula gives
\[
 \frac{\Lambda(F^m)}{\prod_\nu(ma_\nu)!}=
    \mathbb E\left(\sum_j c_j a^{b_j}m^{|b_j|}Y^{b_j}\right)^m .
                                                                    \tag{2}
\]
Here \(a^{b_j}\) is the corresponding monomial. Use group
degrees \(d_g=|b_j|\), allowing the common degree shift since
it cancels in row normalization.

Write the offsets in group \(g\) as
\(b_{g,0}+t_{g,j}u_g\), with distinct real \(t_{g,j}\), the
first zero and all of modulus at most \(\epsilon\). Indeed
component differences have modulus at most \(D_\nu\). Set
\(L_g=\sum_\nu u_{g,\nu}\log Y_\nu\). In (2) replace the
monomials of this group by the basis
\[
   \Phi_{g,k}=k!\,Y^{b_{g,0}}
       [t_{g,0},\ldots,t_{g,k}]\, e^{tL_g},
                  \qquad 0\le k<r_g ,                            \tag{3}
\]
using ordinary divided differences in \(t\). This triangular
change has nonzero diagonal and is independent of \(m\) in
coefficient space. The common factor \(m^{d_g}\) stays outside.
Use only \(\Phi_{g,0}=Y^{b_{g,0}}\) for singletons. Write
\(P_g\) for the polynomial whose coefficients are the new
coefficients of the basis, in order of \(k\).

We claim that if \(\epsilon\le1/(128m)\), every ordered
product of \(m\) basis elements satisfies
\[
 \left|\mathbb E\prod_{i=1}^m\Phi_{g_i,k_i}
             -\mathbb E\prod_{i=1}^m Z_{g_i}^{k_i}\right|
          \le C_{m,s}\epsilon,\qquad
 C_{m,s}=256m\,3^m(s!\,2^s)^m .                                \tag{4}
\]
Here the Gaussian covariance is the actual \(R/m\), and a
zeroth power is one even for a missing Gaussian coordinate.

To prove this, set \(B=\sum_i b_{g_i,0}\), take \(u_g=0\) for
singletons, and on the unit polydisk in \(z_1,\ldots,z_m\) put
\(v=\sum_i z_i u_{g_i},\ h=B+v\). Consider
\[
 f(z)=\mathbb E\,Y^{B+v}
   =\prod_\nu\frac{\Gamma(1+x_\nu+h_\nu)}
                   {\Gamma(1+x_\nu)x_\nu^{h_\nu}},
 \quad x_\nu=ma_\nu,\qquad
 f_0(z)=\exp\left(\frac1{2m}\sum_\nu v_\nu^2/a_\nu\right).
\]
The second expression is the corresponding Gaussian generating
function. With the norm using absolute squares we have
\(\|B\|_a\le m\epsilon,\ \|v\|_a\le m,\ \|h\|_a\le2m\),
\(\max|h_\nu|/x_\nu\le2\epsilon\) and
\(\sum_\nu|h_\nu|/x_\nu\le2\epsilon\) by Cauchy–Schwarz.
These functions are holomorphic on a neighborhood of the
closed polydisk.

For \(x>0\) the digamma function satisfies
\[
 |\psi(1+x)-\log x|\le1/x,\qquad
 |\psi'(1+x)-1/x|\le1/x^2,\qquad
 |\psi''(1+z)|\le1/(\Re z)^2\quad(\Re z>0).
\]
Indeed [the reciprocal Gamma product, DLMF 5.8.2](https://dlmf.nist.gov/5.8.E2)
gives \(\psi(1+x)=\lim_{N\to\infty}
(\log N-\sum_{k=1}^N(x+k)^{-1})\) and the differentiated
series. Compare each decreasing positive sum with the integral
from zero, taking absolute values first for the last bound.

Use logs agreeing with real logs at zero. Taylor expansion in
\(h_\nu\) through degree two has total error relative to
\(\sum h_\nu^2/(2x_\nu)\) bounded by
\[
    \sum_\nu\left(\frac{|h_\nu|}{x_\nu}
        +\frac{|h_\nu|^2}{2x_\nu^2}
        +\frac{|h_\nu|^3}{x_\nu^2}\right)
      \le 2\epsilon+2\epsilon^2+8m\epsilon .
\]
The cubic bound uses \(\Re(x_\nu+t h_\nu)\ge x_\nu/2\) for
\(0\le t\le1\). Replacing \(h\) by \(v\) in the main quadratic
costs at most \(2m\epsilon\). Thus
\(|\log f-\log f_0|\le16m\epsilon\), while \(|f_0|\le e^{m/2}\).
In particular \(\sup|f-f_0|\le32m\,3^m\epsilon\).

Apply in each variable the functional \(k_i!\) times the
divided difference from (3). By Cauchy's coefficient bound
the resulting error is at most the last supremum times
\(\prod_i k_i! (1-\epsilon)^{-k_i-1}\).
Indeed the divided difference of \(t^l\) is zero for \(l<k\),
one for \(l=k\), and bounded by \(\binom lk\epsilon^{l-k}\)
otherwise. This follows by taking the divided difference of
\((1-yt)^{-1}\), which gives \(y^k/\prod_{j=0}^k(1-yt_j)\).
For \(f_0\) we want just the derivative at zero in each
variable. Terms of higher degree cost in total at most
\[
       3^m \prod_i k_i!\left((1-\epsilon)^{-\sum_i(k_i+1)}-1\right)
       \le 3^m (s!)^m\, ms\,2^{ms+1}\epsilon .
\]
For the constant in (4), use the sharper factorial bound
\(\prod_i k_i!\le ((s-1)!)^m\) in this last estimate, so
\(s\) is absorbed by the factorial ratio. This proves (4)
with room to spare, without a lower bound on any node gap.

Divide (2) by \(w_{\{1,\ldots,b\}}(m)^m\) after the change
of basis. Each normalized coefficient has modulus at most
one, so (4) changes the normalized Gaussian moment by at most
\(s^m C_{m,s}\epsilon\). Choose the distance cutoff small
enough that this is at most \(\eta/4\) and
\(\epsilon\le1/(128m)\) for every \(m\in I\). Together with
the Gram cutoff of Section 2 this proves Theorem 2 over
\(\mathbb C\), and embedding the coefficient field gives the
characteristic-zero conclusion.

## 4. Evaluating the test for pairs

Fix any sublist in (1). In this section let \(b'\) count
its groups and \(h\) its pairs, so there are \(b'+h\)
consecutive orders including at least \(h\) even orders.
Write
\[
           P_m=\sum_g A_g m^{d_g},\qquad
           V_m=\sum_{g,k\ {\rm paired}}
                    (R_0)_{gk} B_g B_k m^{d_g+d_k},
\]
where \(A_g\) are the constant coefficients and \(B_g\)
the linear coefficients. With no pairs the moment is \(P_m^m\)
and ordinary power interpolation suffices, as in
[Section 2 of the interpolation proof](SFC_FACTORIAL_INTERACTION_WINDOWS.md#2-interpolation-relative-to-absolute-term-size).
Otherwise a zero moment implies
\[
               P_m^2+x_m^2 V_m=0,\qquad
                  \operatorname{He}_m(\sqrt m\,x_m)=0 ,        \tag{5}
\]
by comparing the generating function
\(\exp(z P_m+z^2 V_m/(2m))\) with the probabilists' Hermite
generating function \(\exp(zt-z^2/2)\). If \(V_m=0\) the
moment forces \(P_m=0\) and any node works. The variance
uses the bilinear square, without complex conjugation.

For \(R_0\) the all-ones matrix, (5) gives
\(P_m=\mathrm i x_m\sum_{g\ {\rm paired}}B_g m^{d_g}\)
after signs are absorbed into the chosen Hermite nodes.
The determinant of these equations is homogeneous multiaffine
in the nodes, of degree \(h\). At any \(h\) even indices
the corresponding squarefree coefficient is nonzero, being up
to a nonzero common scalar the product of two invertible power
evaluation determinants on complementary rows. After removing
the common scalar the polynomial is rational. The
[even-monomial isolation theorem](SFC_MULTIPLE_DOUBLED_DEGREE_INDEPENDENT_HEIGHTS.md#1-a-squarefree-even-index-coefficient-cannot-cancel)
excludes its vanishing. This proves the test for case 1.

Now take \(R_0\) the identity. We refine the
[resultant argument for doubled classes](SFC_COMMON_TRANSLATION_DOUBLED_DEGREE_BLOCKS.md#several-doubled-blocks-and-a-polynomial-isolation-argument)
by exploiting linearity in \(B_g^2\). Choose \(h\) even orders
\(E\), let \(D=I_J\setminus E\), and set
\(U_e=1/x_e^2\) for \(e\in E\). These nodes are nonzero.
Let \(W\) have rows \((m^{2d_g})_{g\ {\rm paired}}\).
The square matrix \(W_E\) is invertible. With
\(H=W_D W_E^{-1}\), eliminating \(B_g^2\) gives just \(b'\)
quadrics in the \(b'\) variables \(A_g\),
\[
         P_l^2-x_l^2\sum_{e\in E}H_{le}U_e P_e^2=0
                                      \qquad(l\in D).          \tag{6}
\]
If \(A=0\), the equations on \(E\) also force \(B=0\).

Treat \(U_e\) as indeterminates. The homogeneous resultant of
(6) is nonzero at \(U=0\) by power interpolation. Its separate
degree in each \(U_e\) is at most \(2^{b'-1}\). Indeed the
coefficient vector of \(U_e\) is a constant vector times the
single quadric \(P_e^2\). A fixed invertible linear change of
equations puts this dependence in at most one equation.
Such a change multiplies the universal resultant by a nonzero
constant, since the irreducible resultant hypersurface is
preserved by this linear automorphism. Now use the resultant
multidegree in one equation. These facts follow from
[Sturmfels, Theorem 4.4 and its incidence proof](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Sturmfels/cbms.pdf)
for equal degrees two, including the zero set over complex
coefficients. In one variable the resultant is the sole
coefficient.

At each \(e\in E\), the [scaled Hermite isolation theorem](SFC_SCALED_HERMITE_ROOT_ISOLATION.md)
gives \(U_e\) degree \(e/2>2^{b'-1}\) over the compositum of
the other node fields, as \(e\ge n\ge10\) and \(n>2^b\).
The resultant coefficients lie in the field of the nodes on
\(D\). Successively viewing the polynomial in one \(U_e\)
over all the remaining fields shows its evaluation cannot
vanish. Otherwise all coefficients in that variable would
evaluate to zero, and iteration contradicts the nonzero
constant term. This excludes (6) projectively and proves
the test for case 2.

Apply Theorem 2 to each singleton family of Gram matrices just
used. Taking the minimum of the applicable cutoffs over the
finitely many size lists of sum \(s\) proves cases 1 and 2.
The same minimum can include the following extra case.

## 5. Two pairs at orders one through four

For case 3 only two paired classes remain, since a single
pair needs no angle restriction in case 1. Use **all** real
correlation matrices,
so \(-1\le\rho\le1\) for the off-diagonal entry. The separate
one-group tests follow from case 1. In the full test write
\(t_m=m^d\), where \(d\ge1\) is the degree gap. The first
moment forces \(P_m=A(t_m-1)\) with a single complex \(A\).
Here \(V_m\) is quadratic in \(t_m\). If \(A=0\), (5) at
2 and 4 forces \(V_2=V_4=0\). A nontrivial quadratic of the
form \(B^2+2\rho BCt+C^2t^2\) cannot vanish at two different
positive arguments. Indeed for \(BC\ne0\) the roots divided
by \(B/C\) have modulus one, and for \(BC=0\) the assertion
is immediate unless both coefficients vanish. Thus assume
\(A\ne0\). All three nodes at \(m=2,3,4\) must then be nonzero.

Divide the two contrast coefficients by \(\mathrm i A\),
calling the results \(u,v\). Equation (5) now says
\[
   Q(t)=u^2+2\rho uvt+v^2t^2,\qquad
   Q(t_m)=(t_m-1)^2/\lambda_m,\qquad
   (\lambda_2,\lambda_3,\lambda_4)=
            (1/2,1,(3\pm\sqrt6)/4).                            \tag{7}
\]
The three values are real, so \(Q\) has real coefficients.
In fact \(u,v\) are real. When \(\rho\ne0\) and \(uv\ne0\),
their squares and product are real. They are either both real
or both purely imaginary, and the latter gives \(Q\le0\) on
the real line. If one vanishes the other is real by positivity.
When \(\rho=0\), we have \(Q(t_3)>Q(t_2)\) because
\((3^d-1)/(2^d-1)>3/2\). Also
\(Q(t_3)/t_3^2<Q(t_2)/t_2^2\) because
\(1-3^{-d}<\sqrt2(1-2^{-d})\), directly for \(d=1\)
and by \(\sqrt2(1-2^{-d})>1\) thereafter. These inequalities
give \(v^2>0\) and \(u^2>0\) respectively.

Thus \(Q(t)=\|U+tV\|^2\) for real vectors \(U,V\), by taking
unit vectors with inner product \(\rho\) and scaling by
\(u,v\). At \(y_m=1/(t_m-1)\), the affine vector
\(W(y)=V+y(U+V)\) has length \(1/\sqrt{\lambda_m}\).
Writing \(y_3=\theta y_2+(1-\theta)y_4\), we have
\[
         0<\theta=\frac{2^d-(3/2)^d}{3^d-1}\le\frac14 .
\]
This follows by substitution for \(1\le d\le3\), and
\(4\cdot2^d\le3^d-1\) for \(d\ge4\). For the plus sign in
(7), the triangle inequality gives
\[
       1=\|W(y_3)\|\le\theta\sqrt2+
          (1-\theta)2/\sqrt{3+\sqrt6}
          \le(\sqrt2+6/\sqrt{3+\sqrt6})/4<1 .
\]
For the minus sign the reverse triangle inequality gives
\[
       1\ge (1-\theta)2/\sqrt{3-\sqrt6}-\theta\sqrt2
              \ge(6/\sqrt{3-\sqrt6}-\sqrt2)/4>1 .
\]
For instance \(\sqrt2<1.416,\ \sqrt6>2.449\) certify both
strict comparisons by squaring. This proves case 3 of
Theorem 1 by the same uniform transfer.

The threshold can depend on the start. The general factorial
window, including arbitrary directions at repeated degrees
and columns outside the small-distance region, remains open.
