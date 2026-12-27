# Three Gaussian translates at orders two through four

For real \(x\) let \(\phi_x(z)=\exp(xz-x^2/2)\). Take three
real nodes \(x_0\le x_1\le x_2\), allowing repetitions, and the
Newton basis
\[
           \phi_{x_0},\quad [x_0,x_1]\phi,\quad [x_0,x_1,x_2]\phi .
\]
The brackets are divided differences in the node variable, extended
at equal nodes by differentiation. Use the same linear combination
\(F\) of this basis at every order, with complex coefficients.
Let \(Z_m\) have law \(\mathcal N(0,1/m)\).

**Theorem.** The three equations
\[
                    \mathbb E F(Z_m)^m=0,\qquad m=2,3,4
\]
have no nonzero coefficient solution, for any such nodes.

For two translates the ordinary coefficient chart gives the
unitary Hermite polynomials of
[Kabluchko, Lemma 2.1](https://arxiv.org/pdf/2203.05533v3)
up to a sign change and scaling. Their individual circle property
does not by itself decide the simultaneous three-variable system.
At orders one through three the
[initial Gaussian calculation](SFC_UNIFORM_HOMOGENEOUS_TRINOMIAL_INITIAL_CORNER.md)
uses the linear equation to factor the cubic. Here the first
equation is a conic. We compute its resultant with the other
two forms after dividing out the forced zeros where nodes meet.

The proof uses the [interval and integer certificate](verify_sfc_gaussian_triple_234.py)
on the entire parameter range. Section 2 bounds the error between
sample nodes. Section 3 controls the unbounded region separately.

## 1. Removing the singularities

The order-\(m\) symmetric multilinear entry on a list of translates
is
\[
       K_m(t_1,\ldots,t_m)
        =\exp\left(-\frac{1}{2m}\sum_{i<j}(t_i-t_j)^2\right).      \tag{1}
\]
This follows from the Gaussian moment generating function.
The identity and its divided differences are invariant under
simultaneous translation. Write the nodes as \(-a,0,b\), where
\(a,b\ge0\). For the moment take positive gaps and work in the
original translate basis. Let \(P_m\) be the resulting ternary
form, \(Q\) the symmetric matrix of \(P_2\), and set
\[
        S=2^{24}\operatorname{Res}_{2,3,4}(P_2,P_3,P_4).
\]
We use [Staglianò, Theorem 1.1 and Proposition 1.5](https://msp.org/jsag/2018/8-1/jsag-v8-n1-p03-s.pdf)
for the common-root criterion, multidegrees \(12,8,6\),
multiplicativity and the transformation law. A basis change
\(V\) on the coefficient vector multiplies \(S\) by
\(\det(V)^{24}\). In the Newton basis the determinant of
the basis change is \((ab(a+b))^{-1}\). Thus
\[
           S_N=S/(ab(a+b))^{24}                                 \tag{2}
\]
is the scaled resultant in that basis, entire on \(\mathbb C^2\).
Indeed the entries of the transformed multilinear tensors are
divided differences of the entire kernels in their individual
arguments. They extend holomorphically since a divided difference of
order \(j\) is the simplex integral of the \(j\)-th derivative
at convex combinations of the nodes, by iterated integration. This also proves (2) at repeated
nodes by continuation. We will certify positivity on \([0,8]^2\)
of the entire function
\[
 D(a,b)=S_N\prod_{h\in\{a,b,a+b\}}(1+h^2)^{12}
       =S\prod_{h\in\{a,b,a+b\}}(1+h^{-2})^{12}.                \tag{3}
\]
Products here and below count all three positions. Reflection
of the nodes exchanges \(a,b\), so \(D\) is symmetric.

### Evaluation using the conic

When \(Q=I\) the scaled resultant \(S\) equals the binary
resultant of \(P_3,P_4\) restricted to
\((1-t^2,i(1+t^2),2t)\), homogenized to degrees six and eight.
To see the constant as well as the zero set, restriction to this
parametrized conic maps forms of degree \(m\) onto binary forms
of degree \(2m\), since the three coordinates span all binary
quadratics. The binary resultant is therefore irreducible in the
coefficients of the two ternary forms, by extending the restriction
coordinates to linear coordinates. The two resultant polynomials
have the same zeros and the same multidegrees \(8,6\). They are
proportional. At \(P_3=X^3,\ P_4=Z^4\) the ternary resultant
is one, while the binary resultant is \((-4)^{12}\) by
multiplicativity. This proves the formula.

At positive distinct gaps set
\[
 x=e^{-a^2/24},\quad y=e^{-b^2/24},\quad z=e^{-(a+b)^2/24},
 \quad X=x^6,\quad Y=y^6,\quad Z=z^6.
\]
Then \(Q\) has diagonal one and off-diagonal entries \(X,Y,Z\)
in positions \(12,23,13\). It is positive definite as a Gram
matrix of three independent exponentials. With
\(d=1-X^2,\ r=Z-XY,\ h=d(1-Y^2)-r^2=\det Q\), use
\[
 w=2t\sqrt{d/h},\quad u=(1-t^2)/\sqrt d-rw/d,\quad
                       v=i(1+t^2)-Xu-Yw .                        \tag{4}
\]
Completing the square gives \(P_2=(v+Xu+Yw)^2+
d(u+rw/d)^2+(h/d)w^2\). The change from the unit conic
therefore has determinant of modulus \(h^{-1/2}\) and is real
before the parametrization. The Sylvester determinant of
\(P_3(u,v,w),P_4(u,v,w)\), multiplied by \(h^{12}\), gives
\(S\). In the code, a term at counts \(k,l,j\) has the
multinomial coefficient times
\((x^{kl} y^{lj} z^{kj})^{12/m}\), by (1).

## 2. Certificate on the square

### A complex bound

For real \(b\in[0,8]\) and \(|\Im a|\le2\) we claim
\[
                              |D(a,b)|\le 2^{284}.               \tag{5}
\]
First bound \(S\) for \(|\Im a|\le2,\ |\Im b|\le1\).
The imaginary parts of the three nodes lie in an interval
of length at most three. By (1) each tensor entry has modulus
at most \(E_m=\exp(9m/8)\), using variance at most \(9/4\)
for numbers in such an interval.

For any complex symmetric matrix \(Q\) in this bound a unitary
congruence makes it diagonal with entries of modulus at most
\(3E_2\). For completeness maximize \(|v^tQv|\) on the unit
sphere and rotate a maximizer to make its value real and
nonnegative. If it is zero, polarization gives \(Q=0\).
Otherwise variations along \(w\) and \(iw\) for \(w\) Hermitian
orthogonal to \(v\) give \(w^tQv=0\). Finish by induction.
The bound follows from the operator norm. Rotate the higher
forms by the same unitary map, which preserves the absolute
resultant. By the maximum modulus principle applied successively
to the three diagonal entries it suffices to bound the resultant
when all three have modulus \(3E_2\). Further unitary phases
make them equal. Extract \((3E_2)^{12}\) by homogeneity.

In the resulting unit conic calculation, at \(|t|=1\) the
parameter vector has squared norm eight. Its image under the
unitary maps has sum of absolute coordinates at most \(\sqrt{24}\).
The restricted form of degree \(m\) therefore has modulus at most
\(24^{m/2}E_m\), which bounds its coefficient Euclidean norm
by integration on the circle. Hadamard's inequality on the
eight shifted cubic rows and six shifted quartic rows gives
\[
                      |S|\le3^{12}24^{24}e^{81}<2^{247}.
\]

To pass to (3), if \(|b|<1\) first take the maximum on
\(|b|=1\), holding \(a\) fixed. We now have \(|b|\ge1\)
and \(|\Im b|\le1\). If \(|a+b|<1\), maximize on
\(|a+b|=1\) in \(a\). This preserves \(|\Im a|\le2\).
The factors for \(b,a+b\) now each cost at most \(2^{12}\).
For the remaining entire function \(S(1+a^{-2})^{12}\),
if \(|a|<1\) take the maximum on \(|a|=1\). This costs
another \(2^{12}\) relative to the bound on \(S\). These
steps prove (5). By symmetry the same estimate holds in
the other variable with the first real.

### Interpolation with a uniform remainder

Use \(a=4(1+\xi), b=4(1+\zeta)\). In each scaled variable
use degree \(<N=512\) interpolation at
\(\cos((2i+1)\pi/(2N)),\ 0\le i<N\). The Chebyshev coefficients
at indices \(0\le k<N\) are the nodal sums with weights
\[
             \frac{2-\mathbf1_{k=0}}N
                           \cos\frac{(2i+1)k\pi}{2N}.
\]
This is discrete cosine orthogonality by the geometric series.
The one-variable interpolation operator has sup norm at most
\(2N\) on the real interval because \(|T_k|\le1\) there.

For one variable at a time let \(\xi=(w+w^{-1})/2\) and take
\(\rho=8/5\). On \(|w|=\rho\) the original variable has
imaginary part of modulus at most \(2(\rho-\rho^{-1})<2\).
Cauchy's bound from (5) for the Laurent coefficients gives
Chebyshev coefficient bounds \(2\cdot2^{284}\rho^{-k}\)
for \(k>0\), since the positive and negative Laurent terms
pair. Thus truncating before \(N\) costs at most
\(2\cdot2^{284}\rho^{-N}/(1-\rho^{-1})\). Interpolation is
exact on this truncation. For operators \(I_1,I_2\) on the
two variables use \(1-I_1I_2=(1-I_1)+I_1(1-I_2)\).
The error on the real square is at most
\[
            (1+2N)^2\,2\cdot 2^{284}(5/8)^N\,\frac83
                              <2^{-38}.                          \tag{6}
\]
No simultaneous complex bound on the two ellipses is used.

### The integer positivity check

The checker evaluates (4) and (3) at the tensor nodes using
352-bit midpoints, applying the cosine matrices at 192 bits.
It uses real and complex balls with outward error propagation
as in [Johansson, Section 5](https://arxiv.org/abs/1611.02831).
Keep indices through \(d=128\) in each variable and approximate
their coefficients by integers divided by \(2^{100}\).
The sum of absolute errors, including **all** discarded
coefficients of the interpolant, is certified below \(2^{-48}\).
This bounds the sup error by the real Chebyshev bound.

Subtract \(2^{70}\) from the constant of the integer matrix,
equivalently subtracting \(2^{-30}\) from the approximation.
For \(j=0,1,2,3\) set
\[
        \xi=2(j+t/(1+t))/4-1,\qquad t\ge0,\quad l=4(1+t).
\]
Compute the integer polynomials \(l^d T_k(\xi)\) by the
Chebyshev recurrence, starting with \(1,l\xi\) for
\(l^k T_k(\xi)\) and multiplying by \(l^{d-k}\) afterwards.
Stack the four coefficient matrices, columns indexed by \(k\),
into \(A\). With \(V\) the adjusted integer matrix,
all \(516^2=266256\) entries of \(A V A^t\) are strictly
positive. Hence on every one of the sixteen rectangles the
adjusted polynomial is positive, including endpoints at
infinity by its leading coefficients. This gives
\(D>2^{-30}-2^{-38}-2^{-48}>0\) throughout the square.

## 3. Certificate when one gap is at least eight

By reflection suppose \(b\ge8\). Write \(p=e^{-a^2/24}\)
and \(x=p^6\). Take the first two basis functions to be
\[
        U=\frac{\phi_{-a}+\phi_0}{\sqrt{2+2x}},\qquad
        V=\frac{\phi_{-a}-\phi_0}{\sqrt{2-2x}},
\]
and the last to be \(\phi_b\). At \(a=0\) the limit is
\(U=\phi_0,\ V=-\sqrt2\,\phi'_0\), with derivative in the
node. This is an invertible change from the Newton basis
also at coincidence, as \(b>0\). Denote the new coefficients by
\(X,Y,Z\). The pure pair forms, from (1), are
\[
 \begin{split}
 X^2+Y^2,\qquad A X^3+B XY^2,\qquad
 C X^4+3X^2Y^2+E Y^4,\\
 A=\frac{2(1+3p^8)}{(2+2x)^{3/2}},\qquad
 B=\frac{3}{\sqrt{2+2x}}\frac{\sum_{j=0}^7 p^j}{\sum_{j=0}^5 p^j},
 \\
 C=\frac{1+4p^9+3p^{12}}{2(1+x)^2},\qquad
 E=\frac{1+2p^3+3p^6}{2(1+p^3)^2}.
 \end{split}                                                     \tag{7}
\]
For \(E\) use \(1-4v^3+3v^4=(1-v)^2(1+2v+3v^2)\)
at \(v=p^3\). The pure singleton gives \(Z^m\).

Every mixed multilinear entry involving the singleton and at
least one pair factor has absolute value below \(2^{-18}\).
To verify this let \(J=\sum (t_i-\bar t)^2\) in (1). As the
pair arguments are nonpositive and the singleton is at \(b\),
\(J\ge J_0=64(m-1)/m\). If \(a\ge1\) each pair factor has
sum of absolute translate coefficients at most four, giving
the bound \(4^{m-1}e^{-J_0/2}\). For \(0\le a\le1\) each
\(V\) acts by an averaged first derivative with multiplier
of modulus at most two, since \(2(1-e^{-a^2/4})\ge a^2/4\).
The coefficient sum of \(U\) is at most two. At any intermediate
arguments the same lower bound \(J_0\) holds. The derivative
in \(h\le m-1\le3\) distinct arguments of (1) is bounded by
\((1+\sqrt J)^h e^{-J/2}\). Indeed each log first derivative
has size at most \(\sqrt J\), distinct log second derivatives
are \(1/m\), and higher log derivatives vanish. Expand for
\(h=0,1,2,3\). This bound decreases for \(J\ge J_0\). In
both cases the entry is bounded by
\[
              16^{m-1}e^{-32(m-1)/m}<2^{-18}
                      \qquad(m=2,3,4).
\]

Form the degree-seven coefficient matrix \(T\) with columns
the three forms multiplied by monomials of complementary
degree. Use all 21 columns for the quadratic. For the other
two forms take multipliers of \(Z\)-degree at most one, giving
nine cubic and seven quartic columns. Omit the quartic column
with multiplier \(X^2 Z\). Thus \(T\) is \(36\) by \(36\).
Invertibility suffices since the ideal then contains all
degree-seven monomials.

The checker partitions \(p\in[0,1]\) into 1024 equal closed
intervals. On each it uses (7) for the pair and allows every
mixed coefficient of monomial \(X^i Y^j Z^l\) to range over
the centered interval of radius \(2^{-18}m!/(i!j!l!)\).
At 100 bits it encloses a right inverse \(R\) of the midpoint
matrix and verifies
\[
                         \|TR-I\|_\infty<3/4
\]
by upper bounds on all absolute row sums. Every permitted
matrix is therefore invertible. This proves the theorem.

## Replay

From the repository root with CPython 3.12.3 and python-flint
0.9.0, using assertions, run

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_gaussian_triple_234.py
~~~

The internal run passed the 1024 residual tests, the interpolation
and rounding bounds, and the 266256 integer comparisons. All inputs
are defined in the checker. The certificate concerns the limiting
Gaussian system. The [ordinary trinomial argument](SFC_HOMOGENEOUS_TRINOMIAL_234.md)
also needs control of separated clusters, the axis limits, and
the way the widths distribute the orders among the clusters.
