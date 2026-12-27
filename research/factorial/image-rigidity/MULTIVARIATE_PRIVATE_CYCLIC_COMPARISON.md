# Comparing factorial moments by moving factors in a positive matrix

For nonnegative integer columns \(a,b\) of any finite length write
\[
 P_m(z)=\sum_{k=0}^m {m\choose k}\prod_i((m-k)a_i+kb_i)!\,z^k .
\]
Delete equal rows, which contribute only a positive scalar. A
private row has just one nonzero entry.

**Theorem 1 (consecutive orders).** Suppose the only private row
is \((1,0)\). For every \(n\ge1\) the polynomials \(P_n,P_{n+1}\)
are coprime over every characteristic-zero field in each of the
following cases. All conditions in the table concern the remaining
shared rows.

| Direction | Sufficient condition |
| --- | --- |
| All increasing | \(b_i\ge2a_i\) for every row |
| All increasing | \(\sum_i a_i\le2\) |
| All decreasing | \(\sum_i b_i\le2\) |

For instance the proof applies to any list of \((a_i,2a_i)\)
and to \((3,1),(4,1)\) together. The largest exponent and the
order are unrestricted. The two increasing conditions are alternatives.

The key is to take the **difference** of the moments after normalizing
their constant terms. A telescoping expansion of the coefficient
difference allows us to move factors of a totally nonnegative matrix
from one side of a shift to the other. The resulting scalar functions
have positive measures on a common spectrum. Their ratios also have
an imaginary part of known sign. In contrast the direct projection for
the preceding moment can lose positivity even for \((1,2)\), as in
[the derivative formula, test (6)](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#a-two-moment-criterion-with-the-same-matrix).
[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=11)
treat two specific bivariate families by recurrences.

**Theorem 2 (Gaussian motion).** Suppose there is at least one private
variable on either side. Allow any private degrees and any shared
rows. Fix \(m\ge2\) and multiply the coefficient at \(k\) by
\[
                   e^{-t k(m-k)/2},\qquad 0\le t<\infty .
\]
All roots remain simple. At each finite time a single real rational
function \(J_t\), analytic off the positive real axis and mapping the
upper half-plane strictly into itself, satisfies
\[
            \xi P''(\xi)/P'(\xi)=J_t(\xi)
                 \quad\text{at every root of the deformed } P.
                                                               \tag{1}
\]
Every upper root has strictly decreasing argument. The limiting
angles are the odd multiples of \(\pi/m\) in \((0,\pi)\), one
branch for each. The pairwise inequality (11) below controls both
log radii and angles. Branches with limiting angles in
\([\pi/2,\pi)\) have strictly ordered angles at every time.

We orient a private row toward the first column. For the other
orientation, reversal gives \(J_t^{\rm rev}(z)=2(m-1)-J_t(1/z)\)
at the reversed roots, by direct differentiation. It preserves
the conclusions on motion by reflection and inversion.

## The common matrix and its factors

Use a polynomial \(P=\sum_{k=0}^m p_k z^k\) with \(p_k>0\).
Suppose
\[
             (k+1)p_{k+1}=G(k)p_k,\qquad 0\le k<m,
\]
where \(G\) is a positive constant times a product of the factors
\[
       u+w,\quad (v-w)^{-1},\quad e^{t w},
       \qquad u>0,\quad v>m-1,\quad t\ge0 .                     \tag{2}
\]
For \(P_m\) this follows by canceling \(m-k\) with one factor of
a private row, exactly as in the
[private derivative proof](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#truncate-before-the-last-index).
Gaussian deformation multiplies \(G(w)\) by \(e^{t w-t(m-1)/2}\).
The squarefreeness proof there applies unchanged, since
\(e^{tW}\) is the limit of \((I+tW/r)^r\), totally nonnegative
by the bidiagonal form below.

On the coordinates \(0,\ldots,m-1\), let \(S\) have ones immediately
below the diagonal and zeros elsewhere. Write \(e=e_0\) and set
\[
 W=\operatorname{diag}(0,\ldots,m-1)+S^T,\quad
 A=G(W),\quad f(x)=\sum_{k=0}^m p_k x^{m-k}.
\]
Split \(G=C D\) in any way among the factors (2), allowing empty
products. We use \(C,D\) also for the matrices \(C(W),D(W)\).
These matrices are invertible, upper triangular and totally
nonnegative, using the positive bidiagonal factorization of the
inverse in the derivative proof. Define
\[
 B_C=C S D,\qquad
 Q_C(z)=\sum_{k=0}^{m-1}p_k C(k)z^k,\qquad
 R_C(z)=C(0)e^T(I-zB_C)^{-1} f(B_C)e .
\]
When \(C=G\) abbreviate \(B_G=B,\ R_G=R\), so \(Q_G=P'\).
For the empty product \(Q_1=P-p_m z^m\) and \(R_1=p_m\).

Here are the identities needed later:
\[
 Q_C(z)=C(0)P(z)e^T(I-zB_C)^{-1}e-z^m R_C(z),\qquad
 Q_C(\xi)=-\xi^m R_C(\xi).                                    \tag{3}
\]
Indeed put \(v(k)_j=k_{\underline j}\) with the falling factorial
of order zero equal to one, and \(Y=\sum_{k<m}p_k v(k)z^k\).
Then \(Wv(k)=kv(k)\) on this grid, and
\(v(k+1)=e+(k+1)S v(k)\) even for \(k=m-1\).
Consequently
\[
              (I-zSA)Y=eP-p_m v(m)z^m.
\]
Multiply by \(C\) and solve for \(CY\). Its coefficient at degree
\(m\) is zero, giving \(p_m C v(m)=C(0) f(B_C)e\).
The first component now gives (3). In particular \(R_1=p_m\)
also follows from the zero first row of \(SA\).

By the [corner measure lemma](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#the-scalar-spectral-measure),
\[
 R_C(z)=C(0)\int\frac{f(\lambda)}{1-\lambda z}\,d\mu_C(\lambda)
                                                               \tag{4}
\]
for a probability measure on finitely many nonnegative points.
This follows by expanding the polynomial \(f\) inside the moment
formula. Each \(R_C\) is nonzero off the positive axis, has
nonnegative imaginary part in the upper half-plane and is positive
on the negative axis. The full matrices have nonnegative spectrum
by the approximation below, so all of (3) is valid there as well.

## Ordering the first two coordinates

We show for \(m\ge2\) that
\[
 J(z)=\frac{e_1^T(I-zB)^{-1}f(B)e}{e^T(I-zB)^{-1}f(B)e},
 \qquad
 \Im J(z)>0,\qquad \Im\frac{R_C(z)}{R(z)}\le0
                    \quad(\Im z>0).                            \tag{5}
\]
The ratio assertion holds in dimension one by constancy. The
first two components of \(AY\) are \(P'\) and \(zP''\) by the
coefficient recurrence. The vector version of (3) therefore
proves (1) with this \(J\).

Replace \(S\) in all the \(B_C\) by
\[
             S_\epsilon=(S+\epsilon I)(I+\epsilon S^T),
             \qquad \epsilon>0 .
\]
Keep \(f\) fixed. The resulting matrices are similar to each
other by cyclic permutation, since the factors commute with one
another. Each has a strictly totally positive power. Indeed all
minors are nonnegative, and for each size the matrix of minors
has positive diagonal and positive entries for a move of one
index up or down by one into an unoccupied position. Use diagonal
minors of the triangular factors and the appropriate bidiagonal
minor in \(S_\epsilon\) in Cauchy–Binet. The graphs of these
moves are connected. Thus all matrices of minors have positive
entries after a common sufficiently high power.

We spell out the spectral step. For each size, Perron–Frobenius
gives a positive simple dominant eigenvalue of the matrix of
minors. Its eigenvalues are products of the corresponding number
of eigenvalues of the original matrix, by triangularization on
exterior powers. Taking successive ratios shows that the original
eigenvalues are positive and distinct, ordered
\(\lambda_1>\cdots>\lambda_m>0\). For right eigenvectors \(y_i\)
every maximal minor of \([y_1,\ldots,y_j]\) has the same strict
sign, since their vector is the Perron eigenvector on that
exterior power. The same applies to the transpose.

The next argument uses the sign variation principle of
[Gantmacher and Krein, as stated by Kushel, Theorem 5](https://files.ele-math.com/articles/oam-09-56.pdf#page=11)
for a strictly totally positive matrix, here available on the
positive power. We give the details to include runs of zero
coordinates. A nonzero vector in the first \(j\) columns' span
has at most \(j-1\) sign changes even assigning signs to zeros.
Otherwise restrict to \(j+1\) alternating positions. The alternating
cofactor dependence of these rows, with every unsigned cofactor
of the same strict sign, is impossible. At least one selected
entry is nonzero since any \(j\) rows are independent. Applying
this argument to the inverse conjugated by
\(\operatorname{diag}((-1)^k)\) gives at least \(i-1\) changes
after deleting zeros in the span of \(y_i,\ldots,y_m\). Indeed
complementary minors give a strictly totally positive power of
that conjugated inverse, with eigenvalue order reversed. The
maximum variation after alternating the coordinates is \(m-1\)
minus the minimum variation before alternation, and the minimum
equals variation after deleting zeros.

Thus every eigenvector has nonzero first coordinate. A nonzero
combination of two consecutive eigenvectors cannot have its
first two coordinates zero, since its maximum and minimum
variations differ by at most one. It follows that
\[
                 r_i=(y_i)_1/(y_i)_0
\]
are distinct for adjacent indices. In fact \(r_1>\cdots>r_m\).
Move the triangular factors continuously to the identity by
straight interpolation for the bidiagonals, interpolation before
inversion for the inverse bidiagonals, and reducing the exponential
parameter to zero. Along this path the same positive-power proof
applies. The ratios are continuous by simplicity and their order
cannot change. At \(S_\epsilon\) the first row gives \(r_i\) as
a strictly increasing affine function of \(\lambda_i\).

For each regularized matrix the weights of its first resolvent
entry are positive. They are nonnegative by the corner measure
lemma, and nonzero by the first coordinates of left and right
eigenvectors. The second entry of the resolvent column has
weights \(r_i\) times those of the first. Both are further
multiplied by \(f(\lambda_i)>0\) when the source becomes
\(f(B_C)e\). For positive weights \(w_i\), the sign of
\[
 \Im\frac{\sum s_i w_i/(1-\lambda_i z)}
          {\sum w_i/(1-\lambda_i z)}
\]
is the sign of the sum over \(i<j\) of
\[
 \frac{w_i w_j(s_i-s_j)(\lambda_i-\lambda_j)\Im z}
 {|1-\lambda_i z|^2|1-\lambda_j z|^2}.
\]
This proves the asserted sign for the regularized \(J\).

To compare two splits, move one factor \(L\) from the right
of the shift to the left. The matrix changes from \(M\) to
\(L M L^{-1}\). If \(L=uI+W\), the weights for the first entry
are multiplied by \((u+r_i)/u\), using \(L^{-1}e=e/u\)
and the old right eigenvectors. If \(L=(vI-W)^{-1}\), compute
the reverse move instead. Its multipliers are \((v-r_i)/v\)
using the new eigenvectors. All these multipliers are positive
by the positivity of both sets of weights. Hence in either case
the forward multiplier increases with \(\lambda_i\). Products
preserve this ordering. The extra scalar \(C(0)\) is positive
and the factor \(f(\lambda_i)\) is common to both weights.
This proves the second sign in (5) for bidiagonal factors
and their indicated inverses. Approximation by powers of
bidiagonals includes exponentials.

Now let \(\epsilon\) tend to zero. The spectra have nonnegative
limits and (4) keeps the denominators nonzero. The signs persist
weakly. To see the first is strict, \(f(B)\) is invertible by
positivity of \(f\) on the spectrum. The vectors
\(e,Be,\ldots,B^{m-1}e\) span by the strictly positive first
subdiagonal and zeros below it. Their images under \(f(B)\)
still span. Constancy of \(J\) would make two different
coordinate functionals proportional on this basis by expansion
at zero. The open mapping theorem now gives strict positivity.

## Comparing the two orders

For Theorem 1 normalize both constant terms to one. The private
factor cancels the factorial of the first monomial count, giving
\[
             p_{m,k}=\frac1{k!}
             \prod_i\frac{(ma_i+k d_i)!}{(ma_i)!},
                  \qquad d_i=b_i-a_i ,
\]
where the product uses only shared rows. The normalized polynomial
is denoted by \(H_m\). It suffices to exclude a common upper
nonreal zero. Positive coefficients exclude the nonnegative axis,
and the even moment on the real axis is the integral of a
nonzero even power against the strictly positive product
exponential density. The latter identity follows by integrating
monomials. Rational Bézout identities then give the field assertion.

### Increasing rows with \(b_i\ge2a_i\)

Use the matrix for \(H_m\) with \(m=n+1\). Extend the formula
for \(p_{n,k}\) by one index to \(k=m\), calling this additional
positive number \(h_m\). For \(0\le k\le m\),
\[
 \frac{p_{n,k}}{p_{m,k}}=\prod_{j=1}^s\frac{c_j}{c_j+k},\qquad
 c_j=\frac{ma_i-l}{d_i},\quad 0\le l<a_i .
\]
Each listed factor \(c_j+k\) occurs up to a positive constant
in \(G(k-1)=\prod_i\prod_{0\le l<d_i}(ma_i+d_i k-l)\), since
\(a_i\le d_i\). Thus
\[
 K(k-1)=\frac{G(k-1)}k\left(1-\prod_j\frac{c_j}{c_j+k}\right)
   =\sum_{j=1}^s
       \frac{G(k-1)}{c_j+k}\prod_{l<j}\frac{c_l}{c_l+k}          \tag{6}
\]
is a positive sum of subproducts, or zero for an empty list.
Use \(Q_K,R_K\) by linearity in this decomposition. Coefficient
comparison, including the last term, gives
\(H_m-H_n=z Q_K+h_m z^m\). At an upper zero \(\xi\) of \(H_m\),
\[
               H_n(\xi)/\xi^m=\xi R_K(\xi)-h_m .
\]
For a nonempty sum the imaginary part is strictly positive by
(4), since \(\Im(z/(1-\lambda z))=\Im z/|1-\lambda z|^2\).
The empty sum leaves a nonzero constant.

### Increasing rows with \(\sum a_i\le2\)

Use \(H_n\) as the base polynomial. The ratio \(p_{n+1,k}/p_{n,k}\)
on \(0\le k\le n\) is
\(\prod_i\prod_{l=1}^{a_i}(1+d_i k/(na_i+l))\), hence of the
form \(1+\alpha k+\gamma k(k-1)\) with \(\alpha,\gamma\ge0\).
At an upper zero \(\eta\) of \(H_n\), write \(p=p_{n+1,n+1}\).
By (1) and (3),
\[
          \frac{H_{n+1}(\eta)}{\eta^{n+1}R(\eta)}
                 =\frac{p}{R(\eta)}-\alpha-\gamma J(\eta).      \tag{7}
\]
There are no such zeros for \(n=1\). For \(\gamma>0\) the
imaginary part is strictly negative. For a nonempty list and
\(\gamma=0\) there is one increasing row with \(a_i=1\), already
covered by (6).

### Decreasing rows with \(\sum b_i\le2\)

Again use \(H_n\), with \(h=p_{n,n}\) and \(p=p_{n+1,n+1}\).
Write \(D_i=a_i-b_i\). The coefficient ratio now has the form
\[
 \frac{p_{n+1,k}}{p_{n,k}}=C_*(k)U(k),\qquad
 C_*(k)=\prod_j(1-k/c_j),\qquad
 c_j=(na_i+l)/D_i,\quad 1\le l\le D_i .
\]
The remaining factors, \(D_i<l\le a_i\), give
\(U(k)=(1-rk)(1-sk)\), taking missing reciprocals as zero.
Here \(0\le r,s<1/(n+1)\). Crucially
\[
 G(k-1)=\prod_i\prod_{l=1}^{D_i}(na_i+l-D_i k)^{-1},
 \qquad G(k-1)C_*(k)=g
\]
for a positive constant \(g\). On \(1\le k\le n\) this gives
\[
 \frac{G(k-1)}k(1-C_*(k)U(k))
   = K(k-1)+g(r+s-rsk),\quad
 K(k-1)=\sum_j\frac{G(k-1)}{c_j}\prod_{l<j}(1-k/c_l).           \tag{8}
\]
Each term of \(K\) cancels some of the inverse factors, hence
is a positive multiple of a subproduct. At an upper root
\(\eta\) of \(H_n\),
\[
 \sum_{j<n}(j+1)p_{n,j}\eta^j
          =\eta H_n'(\eta)-(n+1)h\eta^n
          =-\eta^n\big(\eta R(\eta)+(n+1)h\big).
\]
Using (8) in \(H_n-H_{n+1}\) and restoring the last term gives
\[
 \frac{H_{n+1}(\eta)}{\eta^{n+1}R(\eta)}
   =\frac{p+gh(r+s-(n+1)rs)}{R(\eta)}
            +\frac{R_K(\eta)}{R(\eta)}-grs\eta .               \tag{9}
\]
The constant numerator is positive. Both fractions have
nonpositive imaginary part by (4) and (5). For \(rs>0\) the
last term makes the sum strictly nonreal. For \(rs=0\), before
division by \(R\) we have a positive constant plus a sum of
transforms (4). This cannot vanish, since any positive atom away
from zero gives strictly positive imaginary part, and otherwise
the result is positive real. This finishes Theorem 1.

## Consequences of the velocity sign

Use the deformation of Theorem 2. At a root, differentiating
the polynomial and using (1) gives
\[
       \frac{d}{dt}\log\xi=\tfrac12(m-1-J_t(\xi)).              \tag{10}
\]
The general multiplicative heat equation for roots is given in
[Hall and Ho, Proposition 6.7](https://arxiv.org/pdf/2202.09660#page=41),
up to time direction and scalar and radial normalizations.
Here (5) supplies the angular sign specific to (2).
Simple roots continue for every finite time, and conjugate roots
cannot cross the real line by simplicity. As \(t\to\infty\)
the polynomial tends to \(p_0+p_m z^m\) with distinct roots
of radius \((p_0/p_m)^{1/m}\). Thus the limiting angles label
all roots uniquely.

### Pairwise bound

Take arguments in \((0,2\pi)\), write the roots as
\(\exp(x_i+i\theta_i)\), and let \(\alpha_i\) be their limiting
angles. For distinct roots at every finite time,
\[
 \frac{\cosh((x_i-x_j)/2)-\cos((\theta_i-\theta_j)/2)}
      {\sin(\theta_i/2)\sin(\theta_j/2)}
 <
 \frac{1-\cos((\alpha_i-\alpha_j)/2)}
      {\sin(\alpha_i/2)\sin(\alpha_j/2)} .                     \tag{11}
\]

Indeed a real rational function \(J\) as in (5) has the form
\[
             J(z)=a+\sum_{\lambda\ge0}
                              b_\lambda z/(1-\lambda z)
\]
with finitely many \(b_\lambda>0\) and \(a\) real. The poles
can only be positive, are simple and have negative residues.
These assertions follow by approaching a pole at all angles
in the upper half-plane and using positivity of the imaginary
part. The same test at infinity gives at most a linear part
with nonnegative slope. Nonconstancy ensures at least one term.

Run (10) backwards for a finite interval, with speed doubled.
In the upper square-root coordinate \(w=\sqrt{\xi}\), the
velocity is a real multiple of \(w\) plus the terms
\(b_\lambda w^3/(2(1-\lambda w^2))\). For two points \(w,v\)
differentiate the logarithm of \(|w-v|^2/(\Im w\Im v)\).
A real dilation contributes zero. The vector field
\(w/(1-cw)\) with real \(c\) contributes
\[
             -|(1-cw)^{-1}-(1-c\bar v)^{-1}|^2 ,
\]
by subtracting the two velocities and taking real parts.
For \(\lambda>0\) use the fields with \(c=\pm\sqrt\lambda\),
each with multiplier \(b_\lambda/(4\lambda)\), plus a real
dilation. At \(\lambda=0\) the contribution is
\(-b_0|w-\bar v|^2/2\) by the limit. The logarithm thus
decreases strictly backwards. Its argument is twice the
left side of (11). Passing to the limiting circle proves (11).

### Ordering on the left

Suppose \(\pi/2\le\alpha_i<\alpha_j<\pi\). Fix the time of
interest and start the same backwards flow at a large finite
time \(T\). Interpolate **linearly in the logarithms** between
these two roots at \(T\), with parameter \(u\in[0,1]\). The
initial tangent tends to \(i(\alpha_j-\alpha_i)\). The initial
angles are all at least \(\alpha_i\), by the strict angular
motion already proved.

Each interpolated point stays in the upper left quadrant for
the whole backwards interval. In log coordinates \(L=\log z\)
the equation is \(\dot L=J_t(e^L)-(m-1)\) with the dot
denoting doubled backwards time. The angle increases and
cannot reach the invariant negative ray by uniqueness. There
is no escape since \(\Re J_t(z)\le J_t(0)\) on the left,
and the rational matrix formula is continuous on compact
subsets there including \(z=0\), uniformly on finite time
intervals. Thus first the modulus is bounded above and then
the log velocity is bounded.

The tangent \(V=\partial_u L\) satisfies \(\dot V=zJ_t'(z)V\).
For \(\theta=\Im L\ge\pi/2\) one has
\[
   |zJ_t'(z)|\le\frac{\Im J_t(z)}{\sin\theta},\qquad
   |\Im(zJ_t'(z))|\le\Im J_t(z)=\dot\theta .
\]
For the second bound the ratio to the imaginary part of each
summand of \(J_t\) is \((1-\lambda^2|z|^2)/|1-\lambda z|^2\),
of absolute value at most one on the left. If \(\theta_0\)
denotes the initial angle at \(T\), integration gives
\[
   |V|\ge |V_0|\frac{\tan(\theta_0/2)}{\tan(\theta/2)},
   \qquad |\arg V-\arg V_0|\le\theta-\theta_0 .
\]
The final angles stay uniformly below \(\pi\) even if
\(\alpha_i=\pi/2\). Indeed in the original upper half-plane
the expression \(|z-z_j|^2/(\Im z\Im z_j)\) for an interpolated
point and the endpoint \(z_j\) is nonincreasing backwards.
For \(\lambda>0\) the field \(z^2/(1-\lambda z)\) contributes
\(-|(1-\lambda z)^{-1}-(1-\lambda\bar z_j)^{-1}|^2/\lambda\)
to its logarithmic derivative, and at \(\lambda=0\) the
contribution is zero. This follows from the same calculation
as for (11). The initial expression stays bounded since the
starting segments converge to a compact arc in the upper
half-plane. At the final time \(z_j\) is fixed, so the bound
keeps \(z\) in a compact subset of that half-plane, as is seen
by completing the square.

Thus throughout the segment \(\theta-\theta_0\) is uniformly
less than \(\pi/2\), and the tangent points strictly upwards
in imaginary component for sufficiently large \(T\). Integration
in \(u\) gives the claimed strict ordering.

## Scope of the comparison

The two-order identities concern physical roots with the original
coefficient scaling. Gaussian motion controls a single order
at a time. Even though every upper branch turns in the same
direction, the two orders can have different speeds. For mixed
rows the telescoping expansion (6) may use increasing and
decreasing factors with opposite signs. In (8) larger remaining
degree also introduces higher coordinates beyond (5). The
[intermediate ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
therefore still require a cross-order comparison.
