# Finite Hermite separation from the three-cell simplex

The local comparison and the global moment comparison can use the same
first-moment cutoff. On \(I=[69/100,18/25]\), aligned first-moment regret
at most \(2^{-770}\) gives a strict local comparison. At the other end,
a degree-two certificate excludes every balanced planar partition with
\(W_1\le3/50\), with a uniform deficit greater than \(1/2500\). The
remaining far class and the full comparison beyond the existing lower
interval are open. The estimates here have received internal checks only.

Heilman–Tarter, Lemma 2.3 and Theorem 1.9, give existence and reduce
actual maximizers of positive-correlation stability at fixed positive
volumes to at most two active coordinates in the three-cell case. Thus
excluding nonsimplex maximizers in the plane settles the comparison and
equality in every ambient dimension \(d\ge2\). The closest external
global result inspected is Heilman's Theorem A.1, which proves the balanced comparison
through \(2/5\). The [continuation argument](POSITIVE_CORRELATION_CONTINUATION.md#an-effective-local-radius-from-truncated-normal-flux)
already gives a constructive planar local neighborhood and a compact-core
Hermite test (B15–B17). The [finite angular test](THREE_CELL_SIMULTANEOUS_FIRST_MOMENT_ENVELOPE.md#a-finite-strict-comparison-outside-the-local-simplex-neighborhood)
uses simultaneous circular moments and approximate overlap cuts. The
full-plane formulation below uses exact first-moment alignment and
gives a relative truncation with an explicit constant.
[Heilman–Tarter, Forum of Mathematics, Sigma 9 (2021), e65](https://doi.org/10.1017/fms.2021.56)
[Heilman, arXiv:2608.00333v1, Theorem A.1](https://arxiv.org/html/2608.00333v1)

## A common cutoff for the local and global tests

Let \(T\) be the labeled planar simplex, \(B_*\) its \(3\times2\) matrix
of row centroids \(b_i^*=\int_{T_i}x\,d\gamma_2\), and
\(F=\|B_*\|_F^2=9/(8\pi)\). Direct integration on a sector gives centroid
length \(\sqrt3/(2\sqrt{2\pi})\). Thus
\(B_*^{\mathsf T}B_*=FI_2/2\) and
\(\ell=|b_i^*-b_j^*|=\sqrt F\) for distinct labels. For a balanced
assignment \(f\), let \(B\) be the row matrix with rows \(\int xf_i\,d\gamma_2\).
Rotate or reflect \(f\) so \(B_*^{\mathsf T}B\succeq 0\), using a
singular-value decomposition also when the matrix is singular. This
maximizes the first-moment inner product with \(B_*\). The aligned
linear regret is
\[
 R=F-\operatorname{tr}(B_*^{\mathsf T}B)
   =\sum_{i\ne j}\int_{T_i} (b_i^*-b_j^*)\cdot x\, f_j(x)\,d\gamma_2 .
 \tag{1}
\]
It is nonnegative, vanishing only for \(1_T\) in the aligned gauge,
since the simplex assigns a unique linear winner almost everywhere.
The same coordinate \(R\) controls the local flux proof in (B15–B16).
For any separation \(R_*>0\) inside the local comparison radius,
the far constraint \(R\ge R_*\) is affine in the retained moments.

Write \(p_{i,\alpha}=\int H_\alpha f_i\,d\gamma_2\) for normalized
product Hermites through total degree \(N\ge1\) and
\(W_m(p)=\sum_{i,|\alpha|=m}p_{i,\alpha}^2\).
The compact convex joint moment body is the linear image of
the weakly compact set of measurable probability-simplex assignments.
Include the three mass coordinates before taking the balanced slice.
Every finite moment tuple, including those masses, has an ordinary
partition realizer. Indeed, take an extreme point of its weakly compact
convex fibre. If two labels are bounded below by the same positive
number on a set of positive measure, split the set into more
positive-measure pieces than the number of moment constraints. A
nonzero linear dependence of the vectors of piece integrals provides
an opposite signed transfer between the two labels with every moment
zero. A small transfer of either sign stays in the fibre, contradicting
extremality. This is the finite purification principle of
[Dvoretzky–Wald–Wolfowitz, Theorem 4](https://msp.org/pjm/1951/1-1/pjm-v1-n1-p06-s.pdf).

On the joint body, with the balance, alignment and separation
constraints imposed, the direct Parseval test has objective
\[
 U_N(\rho,p)=\frac13+\frac23\rho^{N+1}
             +\sum_{m=1}^N(\rho^m-\rho^{N+1})W_m(p).
 \tag{2}
\]
Every ordinary partition has \(0\le U_N-S_\rho\le(2/3)b^{N+1}\) on a
compact band with upper endpoint \(b<1\). If the simplex is the only
global maximizer up to its orbit throughout a band, then the aligned far
class has a uniform positive deficit. Otherwise a sequence approaching
the simplex value has a subsequence of weakly convergent assignments
and convergent correlations. Compactness of the planar OU operator
and its operator-norm continuity pass the value to the limit. A balanced
fractional optimizer must be ordinary by the two-label splitting
argument and strict positive definiteness of the OU operator.
Its moment gauge and \(R\ge R_*\) then contradict simplex uniqueness.
Finite purification and (2) give a strict upper test at some finite
degree under this uniqueness hypothesis.

## The cost of the additive Parseval bound

For any \(N\ge1\) and \(0<R_*<F\), let
\(f=(1-z)1_T+z(1/3,1/3,1/3)\), where \(z=R_*/F\).
Purify its moments through degree \(N\), retaining balance. The resulting
ordinary partition has aligned regret \(R_*\) and all its retained
weights are \((1-z)^2W_m(T)\). Write
\(E_N(\rho)=U_N(\rho,T)-S_\rho(T)\). Its upper bound (2) exceeds
the simplex value whenever
\[
 E_N(\rho)>(2z-z^2)
                  \sum_{m=1}^N(\rho^m-\rho^{N+1})W_m(T).
\]
The right side is at most \((4/3)R_*/F\). This limitation applies even
with the exact moment body and exact alignment.

For \(R_*=2^{-770}\), at \(\rho=18/25\) this obstruction already rules
out the additive test for every \(1\le N\le1500\). For the lower bound,
use normal and tangential coordinates on a pair line. At each
nonnegative tangential coordinate along the shared ray, the fiber of
one simplex cell is the positive half-line in the normal coordinate.
Thus the squared first-coordinate Hermite coefficient, summed over
all tangential degrees, is at least half the squared coefficient of
the half-line. For normal degree \(2j+1\), the latter is
\(\binom{2j}{j}/[2\pi\,4^j(2j+1)]\), by integrating the Hermite
polynomial by parts. All \(j\ge751\) give total degree above \(N+1\).
The central-binomial bound \(\binom{2j}{j}/4^j\ge1/(2\sqrt j)\)
follows by induction. With \(2j+1\le3j\), summing and comparing with
an integral gives
\(\sum_{m>N+1}W_m(T)\ge1/(12\pi\sqrt{751})>2^{-11}\).
Consequently
\[
 E_N(\rho)\ge (1-\rho)\rho^{N+1}\sum_{m>N+1}W_m(T)>2^{-764}
 \qquad(\rho=18/25,\ N\le1500),
\]
using \(1-\rho>1/4\) and \(\rho^2>1/2\). Meanwhile \(F>1/3\)
gives \((4/3)R_*/F<2^{-768}\).
The obstruction concerns the upper bound for the class defined by this
conservative cutoff.

## Relative truncation on the full plane

Set \(e=f-1_T\),
\(L_\rho=-\sum_i\langle e_i,T_\rho 1_{T_i}\rangle\), and
\(Q_\rho(e)=\sum_i\langle e_i,T_\rho e_i\rangle\). Both the balance and
the exact identity \(S_\rho(T)-S_\rho(f)=2L_\rho-Q_\rho(e)\)
apply to fractional assignments as well. Choose \(b<\sigma<1\) and
put
\[
 \alpha=\frac{\sigma}{2(1+\sigma)},\qquad
 \beta=\frac{2\phi(0)e^{2\alpha}}{\sqrt{1-4\alpha}}
               +\frac1{1-4\alpha},\qquad c=\frac{\ell^2}{\ell+2}.
\]
Here \(\phi\) is the standard normal density. For \(0<\rho\le b\),
\[
 S_\rho(T)-S_\rho(f)\ge
 (2-\tau_N)L_\rho-\sum_{m=1}^N\rho^m W_m(e),
 \qquad
 \tau_N=\frac{24\beta}{c\,\sigma(1-\sigma^2)}(b/\sigma)^N .
 \tag{3}
\]

To prove the relative error, put \(h_{ij}=1_{T_i}f_j\) on the
half-plane \(t=(b_i^*-b_j^*)\cdot x/\ell\ge0\), and
\(H=\sum_{i\ne j}\int\min(t,1)h_{ij}\,d\gamma_2\).
The [explicit reflection margin following (B5)](POSITIVE_CORRELATION_CONTINUATION.md#relative-exterior-control-below-every-fixed-correlation-bound)
gives \(L_\rho\ge c\rho H\). With \(w=e^{\alpha|x|^2}\), on \(t<1\)
the normal mass in each fiber has square at most \(2\phi(0)\) times its
first normal moment. This follows by filling the smallest \(t\) first
at the maximum density \(\phi(0)\). Cauchy–Schwarz in the tangential
coordinate gives
\((\int_{t<1}wh_{ij})^2\le
2\phi(0)e^{2\alpha}(1-4\alpha)^{-1/2}\int_{t<1}t h_{ij}\),
with Gaussian integrals throughout. On \(t\ge1\),
Cauchy–Schwarz gives
\((\int_{t\ge1}wh_{ij})^2\le(1-4\alpha)^{-1}\int_{t\ge1}h_{ij}\).
Combining the two terms and then the six transfers yields
\((\sum_i\int w|e_i|)^2\le24\beta H\), because a relabeling counts twice.
The planar Mehler kernel satisfies
\(M_\sigma(x,y)\le w(x)w(y)/(1-\sigma^2)\).
Consequently \(Q_\sigma(e)\le24\beta L_\rho/[c\rho(1-\sigma^2)]\).
Since \(e\) is balanced, the interaction omitted beyond degree \(N\)
is at most \((\rho/\sigma)^{N+1}Q_\sigma(e)\). This proves (3).

For \(b=18/25,\ \sigma=31/32,\ N=64\), one has
\(1-4\alpha=1/63\), \(\beta<79\), \(c>1/8\), and
\(24\beta/[c\sigma(1-\sigma^2)]<2^{18}\).
Thus \(\tau_{64}<2^{18}(3/4)^{64}<1/100\).
A sufficient head bound on the remaining far class is
\(\sum_{m=1}^{64}\rho^m W_m(e)\le(199/100)L_\rho\).

## An explicit planar local radius

For every \(\rho\in I\), the aligned cutoff \(R\le2^{-770}\) implies
\[
 S_\rho(T)-S_\rho(f)\ \ge\ L_\rho(f;T)/10 .
 \tag{7}
\]
The right side is strictly positive unless \(f=1_T\) almost everywhere.
The cutoff is conservative. The proof quantifies the normal-flux
argument using a single Gaussian weight on the full plane.

Use the [interface forms \(A_\rho,B_\rho\) and their normalization (B6)–(B7)](POSITIVE_CORRELATION_CONTINUATION.md#the-full-interface-form-at-a-fixed-positive-correlation).
Orient the three rays by the cyclic pairs \(12,23,31\), and write
\(z=u p_{ij}\) for the point at distance \(u\ge0\) on the shared ray
of \(i,j\), where \(p_{ij}\) is its unit tangent. The facet measure on
each ray is \(d\nu=\phi(0)\,d\gamma_1|_{[0,\infty)}\), with total mass
\(\nu_0=\phi(0)/2\). The rotation speed \(v\) has all three components
\(v_{ij}(u)=u\), up to a common sign. For the moment matrix
\(\mathcal Dg\) of the signed label measures of a speed \(g\) and a
unit planar rotation generator \(J\),
\[
 \langle\mathcal Dg,B_*J\rangle_F
   =\sum_{ij\in\{12,23,31\}} ((b_i^*-b_j^*)J)\cdot p_{ij}
                             \int_0^\infty u g_{ij}(u)\,d\nu
   =\pm\ell\langle g,v\rangle.
\]
The sign is common by rotation through \(120^\circ\). Thus the planar
moment gauge agrees exactly with orthogonality to the rotation speed.
For balanced speeds \(g\) in this gauge, the
[three-cell gap (S37)](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)
and the upper bound in (B7) give \(B_\rho(g)\le(9/10)A_\rho(g)\).
Indeed, on \(I\) the gap divided by \(2\phi(0)/\sqrt{1-\rho^2}\)
is \(\frac34(1-\rho)(3\rho-1)/(3\rho)>1/10\).

Write \(L=L_\rho(f;T)\) and \(s^2=L/\rho\). The margin used in (3)
gives \(H\le s^2/c\), with \(c>1/8\). The
[upper reflection margin](RELATIVE_HERMITE_TAIL_OBSTRUCTION.md#a-compact-core-test-with-saturated-transfer-cost)
gives \(U_{\rho,ij}\le 2\Phi(\rho t/\sqrt{1-\rho^2})-1\).
Hence \(s^2\le2\phi(0)R/(\ell\sqrt{1-b^2})<3R\) if \(R>0\).
For \(L=0\) the lower margin forces all transfers to vanish.
Otherwise the stated cutoff implies \(0<s\le2^{-384}\).

Take \(\alpha=7/32\) and \(w=e^{\alpha|x|^2}\). The weighted
half-plane bound in the proof of (3) applies with
\(\beta<16\). Twice the sum of the weighted transfer masses,
divided by \(s\), is at most \(V=2\sqrt{6\beta/c}<64\).
This bounds the total weighted variation summed over the three
normalized signed label measures, including after discards and
normal projections. Put \(K_\rho=M_\rho/\rho\), the uncentered
kernel. On \(I\),
\[
 K_\rho(x,y)\le4w(x)w(y),\qquad
 \max(|\nabla_x K_\rho|,|\nabla_y K_\rho|)\le128w(x)w(y).
\]
For the first bound use \(\rho(1-\rho^2)\ge a(1-b^2)\) in the
prefactor and \(b/[2(1+b)]=9/43<\alpha\) in the exponential.
For the gradient use
\(\nabla_x K_\rho=(y-\rho x)M_\rho/(1-\rho^2)\),
\(1-\rho^2>4/9\), and
\(\sup_{q\ge0}q e^{-(\alpha-9/43)q^2}\le(\alpha-9/43)^{-1/2}<11\).

Set \(h=2^{-44}\). Retain transfers for which \(t\le h\) and the
normal projection lies on the shared ray. The total weighted
discard, divided by \(s\) and counted once per transfer, is at most
\[
 D=8s^{1/8}h^{-9/16}+16\sqrt h\le2^{-20}+2^{-18}.
 \tag{8}
\]
The total transfer density for \(t>h\) is at most one with Gaussian
mass at most \(s^2/(ch)\). The largest integral of \(w\) for any
density bounded by one of mass \(m\) is \(m^{1-2\alpha}/(1-2\alpha)\),
by using the radial exterior of that mass. This gives the first
term of (8), as
\((1-2\alpha)^{-1}c^{-(1-2\alpha)}<8\).
For thin transfers the normalized projected densities
\(\theta_{ij}\) on the full pair lines obey
\(\sum_{i\ne j}\|\theta_{ij}\|_2^2\le2/c<16\). In fact their
densities relative to \(\phi(0)\,d\gamma_1\) are
\((s\phi(0))^{-1}\int_0^h h_{ij}(z+tn_{ij})\phi(t)dt\), and the
one-sided mass inequality gives the bound from \(H\).
A projection outside the ray lies in \([-h/\sqrt3,0]\) along
the line, by the \(120^\circ\) opening of the source sector.
The sum of the six strip integrals of \(w(z)^2\) is at most \(3h\)
since their line densities are at most \(\phi(0)^2<1/4\) and
\(e^{2\alpha h^2/3}<2\). On these strips
\(w(z+tn_{ij})\le e^{\alpha h^2}w(z)<2w(z)\).
Cauchy–Schwarz bounds the second discard by \(16\sqrt h\).

Let \(f_{ij}^{\rm pr}=\theta_{ji}-\theta_{ij}\) on the rays for
the retained projections. The original interaction
\(Q_\rho(e)/L\) uses \(K_\rho\) acting on \(e_i\,d\gamma_2/s\).
The removal error is at most \(4(2D)(2V)\le2^{10}D\), by the
kernel bound and bilinearity. Moving the two arguments to their
projections costs at most \(2\cdot128hV^2\le2^{20}h\).
The weight decreases along each projection segment. The result is a
bound by the uncentered \(B_\rho(f^{\rm pr})\) plus these errors.

The normal second derivative of \(U_{\rho,ij}/\rho\) has
absolute value at most
\(\rho\,\mathbb E|Z^2-1|/(1-\rho^2)\le2b/(1-b^2)<4\),
by differentiating the Gaussian convolution along the normal.
Here \(Z\) is standard one-dimensional normal. The score vanishes
on the line and its normalized derivative on the ray is at least
\(\ell>1/2\) by (B7). Thus the normalized score on retained
transfers is at least \((1-4h)(a_{\rho,ij}/\rho)t\).
The density inequality and
\((\theta_{ij}-\theta_{ji})^2\le\theta_{ij}^2+\theta_{ji}^2\)
give \(A_\rho(f^{\rm pr})\le2/(1-4h)\), and \(\|f^{\rm pr}\|<3\).

The projected label mass defect has Euclidean norm at most \(2D\).
The moment defect relative to the original normalized measures has
Frobenius norm at most \(4D+64h\), using \(|x|\le2w(x)\) for
discards and the displacement bound for projections.
For a zero-sum defect \(d\), the constant speeds
\(E^{\mathsf T}d/(3\nu_0)\), with \(E\) the cyclic incidence matrix,
correct that defect. This uses \(EE^{\mathsf T}d=3d\) and costs
\(\|d\|/\sqrt{3\nu_0}\le4D\) in speed norm. The sum of the edge
constants vanishes, so this correction is orthogonal to \(v\).
The speed \(v\) is balanced, with \(\|v\|^2=3\nu_0>1/4\),
and \(\|B_*J\|_F=\ell\). By the gauge identity and the exact
alignment of the original moments, the rotation correction costs
at most \(2(4D+64h)\). Thus the repaired balanced speed \(g\)
satisfies
\(\|g-f^{\rm pr}\|\le12D+128h<1\) and \(\|g\|+\|f^{\rm pr}\|<7\).

The operator norm of \(A_\rho\) is less than 2 by (B7).
The uncentered interaction has bilinear norm less than 64.
Indeed the weighted label variation of a speed \(q\) is at most
\(2\sqrt{3\nu_0/\sqrt{1-4\alpha}}\|q\|\), by Cauchy–Schwarz on the
rays. Use this at both arguments of the kernel bound. Replacing
the projected speed by \(g\) for the interaction, and returning
to \(f^{\rm pr}\) to bound the normal cost, therefore costs at most
\(2^{10}(12D+128h)\). The interface gap then gives
\[
 \frac{Q_\rho(e)}{L}
 \le\frac{9/5}{1-4h}+2^{14}D+2^{21}h
 \le\frac{9/5}{1-4h}+\frac5{64}+2^{-23}<\frac{19}{10}.
\]
The exact deficit identity proves (7).

## Finite upper bounds for the common moment body

The unrestricted joint support function at score direction \(u\) is
\(\int\max_i \sum_\alpha u_{i,\alpha}H_\alpha(x)\,d\gamma_2(x)\).
Choose a pointwise maximizing label for the equality. Add
\(-T_\rho1_{T_i}\) as one linear feature per label to carry \(L_\rho\)
in (3), together with its known additive constant. In either
formulation, balance, the symmetric positive semidefinite alignment
constraint and \(R\ge R_*\) are imposed on the same body. A finite
set of directed upper bounds on support values yields an outer
polytope. The support values can be enclosed on boxes, with a bound
outside radius \(D\) of
\(e^{-D^2/4}(\sum_i\|\mathrm{score}_i\|_2^2)^{1/2}\) by
Cauchy–Schwarz. This applies also to the bounded score feature in (3).

For the polynomial-only body in (2) an alternative outer bound uses
moments through degree \(2d\), \(2d\ge N\). For each label use a
linear functional \(J_i\) on those polynomials and require
\[
 (J_i(H_\alpha H_\beta))_{|\alpha|,|\beta|\le d}\succeq0,\qquad
 \sum_i J_i=\mathbb E_{\gamma_2},\qquad J_i(1)=1/3 .
 \tag{4}
\]
The projected outer bodies are compact because the matrices in (4) are
bounded by the Gaussian Gram matrix and products of degree-\(d\) polynomials
span all polynomials through degree \(2d\). They are nested and converge
to the exact body as \(d\to\infty\). For each coefficient \(J_i(H_\alpha)\) the
Cauchy–Schwarz bound from (4) is uniform once \(d\ge|\alpha|\).
In taking a sequence with \(d\to\infty\) this gives a diagonal
subsequence of all fixed coefficients, with limit functionals obeying
\(0\le J_i(p^2)\le\|p\|_2^2\) on all polynomials and preserving their
sum. Cauchy–Schwarz and Riesz representation give \(L^2\) densities.
Polynomials are dense in \(L^4(\gamma_2)\). Indeed an annihilator in
\(L^{4/3}\) has a Gaussian Laplace transform whose derivatives all vanish
at zero. Hölder gives entire analyticity and uniqueness of the Fourier
transform implies that the annihilator is zero. Approximating square
roots of indicators in \(L^4\) now shows that the densities lie in
\([0,1]\) and sum to one. The finite moment fibre argument gives an
ordinary realizer. This proves convergence of the outer bounds.

Only the objective coefficients need branching. On a coefficient
interval \([l,u]\), replacing its square by \((l+u)p-lu\) leaves a
linear objective with error at most \((u-l)^2/4\). On each box use
the support cuts with the two-by-two alignment cone, or use (4)
in a semidefinite program. Further linear support cuts can also
enclose the alignment cone.
Unnormalized probabilists' Hermites give rational product constants and
Gaussian norms \(\alpha!\), so rational dual bounds can be replayed
at rational correlations. Finite strict margins survive a sufficiently
fine correlation mesh. For example, each derivative of ordinary
balanced stability on \([a,b]\) is nonnegative and at most
\(2/[3(1-b)]\), since \(m b^{m-1}\le\sum_{j=0}^{m-1}b^j\).
For (3) the \(L_\rho\) and head multipliers have the same kind of
uniform Lipschitz bound by Cauchy–Schwarz and the OU spectral formula.
These are convergent finite bounds. Their practical size on the
remaining far class has not been evaluated.

## A degree-two certificate on a separated class

Write \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), \(p_i(t)\) for the circular
masses, and \(z_i=\int t p_i(t)\,d\nu(t)\). The orthonormal degree-two
basis is \(t-1,t\cos(2\theta),t\sin(2\theta)\). The angular moment
of label \(i\) at radius \(t\) has norm at most
\(\sin(\pi p_i(t))/\pi\), by taking the top values of
\(\cos(2\theta-\varphi)\) in its maximizing direction. The same
bound holds for a fractional circular assignment. Jensen under
the probability measure \(t\,d\nu(t)\) for the concave sine on
\([0,\pi]\) gives the joint bound
\[
 W_2\le\sum_i g(z_i),\qquad
 g(z)=(z-1/3)^2+\pi^{-2}\sin^2(\pi z).
 \tag{5}
\]
This keeps the same tilted masses in the radial and angular terms.
The function \(g\) is convex, with \(g''=4\cos^2(\pi z)\).
The feasible \(z\) lie in the convex hull of permutations of
\[
 \left(\frac{1-2\log(3/2)}3,\
       \frac{1+2\log(3/2)-\log3}3,\
       \frac{1+\log3}3\right).
 \tag{6}
\]
For any linear score on the \(z_i\), order its three coefficients
and express its value by their successive differences times the
tilted masses of the upper label groups, plus a constant. Each upper
group has prescribed \(\nu\)-mass and is maximized by the upper
quantile of \(t\). The nested quantiles attain both bounds at once
and give (6). Thus the support of the feasible set is bounded by the
support of this convex hull. Convexity now bounds (5) by evaluation
at (6), and gives \(W_2<167/500\). The
[circular purity estimates (PH1)–(PH4)](THREE_CELL_PURITY_OF_HIGH_STABILITY.md#hermite-weights-in-terms-of-circular-mixing)
are the separate angular and radial precursors to (5).

With \(W_1\le3/50\), (2) at \(N=2\) is bounded by
\[
 V(\rho)=\tfrac13+\tfrac23\rho^3+
                 \tfrac3{50}(\rho-\rho^3)+\tfrac{167}{500}(\rho^2-\rho^3).
\]
On \(I\) its derivative exceeds \(55/72\), by taking the positive
term \(2\rho^2\) at the left endpoint and the other terms at the
right endpoint. In the
[exact simplex value and derivative (D0)–(D2)](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
\(\sqrt{1-\rho^2}>2/3\), \(\sqrt{1-\rho^2/4}>9/10\),
\(\arcsin\rho<\pi/3\), and \(\pi>3\) give \(S_\rho'(T)<55/72\)
on \(I\).
Thus \(S_\rho(T)-V(\rho)\) is bounded below by its value at \(18/25\).
The cosine formula (D0) comes from the original single-sector formula
of de Klerk, Pasechnik and Warners, Appendix 1 after (36), by
summing the three equal contributions.
[de Klerk–Pasechnik–Warners, Appendix 1, p. 288](https://repository.tilburguniversity.edu/bitstreams/66666d4a-dfaa-4d38-852a-03cbd8bb034a/download)

The [rational checker](check_three_cell_hermite_separation.py)
uses exponential-quantile log series, a Machin enclosure of \(\pi\),
directed sine polynomials, and a positive arcsine-series head in (D0).
It verifies (5)–(6)'s numerical bound and the endpoint
\(S_{18/25}(T)-V(18/25)>1/2500\) with exact rational arithmetic,
along with the rational estimates of the tail and local bounds.
Run it from the repository root with
\(\texttt{python3 research/plurality-stability/check_three_cell_hermite_separation.py}\).

The low-first-moment screen covers a separated subset of the
planar competitors. The open certificate must also bound the
common moment body with \(W_1>3/50\) and \(R\) above the local cutoff.
