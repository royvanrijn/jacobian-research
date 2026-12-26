# A positive resolvent for factorial moments with a private variable

Let \(a,b\) be nonnegative integer exponent columns in any finite
dimension. Suppose a variable occurs in only one monomial. Interchange
the columns if necessary so that \(a_i>0=b_i\) for some \(i\).
For \(m\ge1\) set
\[
 P_m(z)=\sum_{k=0}^m p_k z^k,\qquad
 p_k={m\choose k}\prod_i (ma_i+k(b_i-a_i))!,\qquad
 F(z)=z^{-m}P_m(z),\qquad c=p_1/p_0 .
\]

**Theorem.** Every \(P_m\) is squarefree. At each zero
\(\xi=|\xi|e^{i\theta}\) in the closed upper half-plane,
\[
 0\le \arg(-F'(\xi))\le\pi-\theta,\qquad
 |F'(\xi)|\ \ge\ c p_m\min\left(\sin(\theta/2),
                                  \frac1{2\sin(\theta/2)}\right)
              \ \ge\ \frac{c p_m}{2m}.                          \tag{1}
\]
There are no nonnegative real zeros. Interchanging columns reverses
the polynomial, hence preserves squarefreeness. Squarefreeness
extends to every characteristic-zero field by rational Bézout
identities. The argument and derivative estimates use the stated
orientation over the complex numbers.

The key is an identity valid at all the zeros with the same
positive measure. There is a probability measure \(\mu\) on at
most \(m\) points of \([0,\infty)\) such that
\[
       -F'(\xi)=c\int\frac{F(1/\lambda)}{1-\lambda\xi}\,d\mu(\lambda),
       \qquad F(1/0)=p_m .                                      \tag{2}
\]
It allows arbitrary shared rows and arbitrary private degrees on
either side. For example, with just the private unit \(a=(1)\),
\(b=(0)\), one has \(P_m=m!\sum_{k=0}^m z^k/k!\), \(c=1\),
and \(\mu\) is concentrated at zero. Then (2) reads
\(-F'(\xi)=1\) directly by differentiation.

We use the falling products of the
[finite velocity comparison](MULTIVARIATE_PRIVATE_ONE_FINITE_VELOCITY.md),
here in the integer index. A private row cancels the sole decreasing
numerator in the coefficient ratio. This makes a finite matrix
totally nonnegative. The passage from that matrix to a positive
Hankel matrix is the finite case of
[Sokal, Theorem 2.14](https://discovery.ucl.ac.uk/id/eprint/10144793/1/Sokal2022_Article_TotalPositivityOfSomePolynomia.pdf#page=19).
That result concerns the first entry of the powers. The source
vector in our recurrence is different. Taking the pole coefficients
in a rational identity gives the additional positive factor
\(F(1/\lambda)\) in (2). We include the full matrix argument.

## Truncate before the last index

Put \(d_i=b_i-a_i\) and define
\[
 G(w)=(m-w)
    \prod_{d_i>0}\prod_{l=1}^{d_i}(ma_i+d_iw+l)
    \prod_{d_i<0}\prod_{l=0}^{-d_i-1}(ma_i+d_iw-l)^{-1}.
\]
Cancel the factor \(m-w\) against the \(l=0\) denominator
\(a_i(m-w)\) of one private row. Then \(G(0)=c\),
\((k+1)p_{k+1}=G(k)p_k\) for \(0\le k<m\), and every remaining
denominator is positive at \(0,\ldots,m-1\). This last restriction
matters when there are more private rows.

Use \(m\) indices \(0,\ldots,m-1\). Let \(e\) be the first coordinate
vector, \(S\) the matrix with ones immediately below the diagonal
and zeros elsewhere, and put
\[
 W=\operatorname{diag}(0,1,\ldots,m-1)+S^T,\quad
 A=G(W),\quad B=AS .
\]
All minors of \(A\) and \(B\) are nonnegative. Each increasing
factor gives a nonnegative upper bidiagonal matrix. A decreasing
denominator gives an upper bidiagonal with positive diagonal
and nonpositive superdiagonal. Its inverse is a positive diagonal
times the inverse of a unit upper bidiagonal with superdiagonal
\(-q_j\le0\), by factoring the diagonal on the right. This latter
inverse is the product of \(I+q_j E_{j,j+1}\) in increasing
order of \(j\). Nonnegative bidiagonals have nonnegative minors
by expansion, and Cauchy–Binet gives the assertion for products.

For \(T_j(k)=k(k-1)\cdots(k-j+1)\), \(T_0=1\), put
\[
 L(f)=\sum_{k=0}^m p_k z^{k-m} f(k),\qquad
 x_j=L(T_{j+1}),\qquad \beta_j=T_j(m).
\]
On the truncated grid \(k<m\) the vector \((T_j(k))_{j=0}^{m-1}\)
is an eigenvector of \(W\) with eigenvalue \(k\), since
\(T_m(k)=0\). This gives the identity
\[
 x=zA(eF+Sx-p_m\beta),\qquad x_0=mF+zF'.                        \tag{3}
\]
Indeed \(T_{j+1}(k+1)=(k+1)T_j(k)\), so shifting the sum for
\(x_j\) leaves \(zG(k)T_j(k)\) on that grid. Before applying
\(A\) the full vector of functionals is \(eF+Sx\), from which
one subtracts the contribution at \(m\). In particular (3)
never evaluates \(G(m)\).

## The scalar spectral measure

Define
\[
 V(z)=e^T(I-zB)^{-1}e,\qquad R(z)=p_m e^T(I-zB)^{-1}A\beta.
\]
We first show \(V(z)=\int(1-z\lambda)^{-1}d\mu(\lambda)\)
with the measure specified above.

For any \(r\), the matrix \(C_r=[e,Be,\ldots,B^r e]\)
has nonnegative minors. Induct using \(C_r=[e,BC_{r-1}]\),
expanding along the first column whenever selected. The
analogous \(D_r\) for \(B^T\) also has nonnegative minors.
Writing \(s_j=e^TB^j e\), both Hankel matrices
\[
   (s_{i+j})_{0\le i,j\le r}=D_r^TC_r,\qquad
   (s_{i+j+1})_{0\le i,j\le r}=D_r^TBC_r
\]
are positive semidefinite by their principal minors.
On real polynomials use the semidefinite form
\(\langle t^i,t^j\rangle=s_{i+j}\). A null vector pairs to
zero with every polynomial, and multiplication by \(t\)
preserves this null space by symmetry. The quotient has
dimension at most \(m\) by the displayed factorization.
Multiplication by \(t\) there is selfadjoint and nonnegative
by the second Hankel matrix. Its spectral measure at the
class of 1 has total mass \(s_0=1\) and moments \(s_j\).
This gives the representation of \(V\) by its series at zero
and rational continuation.

Since \(Ae=ce\), equation (3) gives the rational identity
\[
                R=cVF-mF/z-F'.                                \tag{4}
\]
There is no pole at zero by the definition of \(R\).
At a positive atom \(\lambda\) the coefficient of
\((1-\lambda z)^{-1}\) is \(c\mu(\{\lambda\})F(1/\lambda)\).
At infinity the limit is \(c p_m\mu(\{0\})\).
These are the only possible pole terms and the whole constant
part, so
\[
              R(z)=c\int\frac{F(1/\lambda)}{1-z\lambda}\,
                                                       d\mu(\lambda).
\]
This derivation covers singular matrices and repeated eigenvalues.
It needs no diagonalization of \(B\). Since zeros of \(F\) are
nonzero and off the positive ray, (4) gives (2) there.

## A uniform slope

By conjugation we can take \(0<\theta\le\pi\). Each reciprocal
in (2) has argument between zero and \(\pi-\theta\).
Write \(s=\sin(\theta/2)\) and \(y=\lambda|\xi|\). The projection
of this reciprocal onto the central direction of the sector is
\[
                       \frac{s(1+y)}{1-2y\cos\theta+y^2}.
\]
For \(0\le y\le1\) the denominator divided by \(1+y\)
is convex, with endpoint values 1 and \(2s^2\).
Also \(F(1/\lambda)\ge p_m\).
For \(y\ge1\) use the zero equation to obtain
\[
 F(1/\lambda)=p_m+\sum_{j=1}^m p_{m-j}|\xi|^{-j} y^j
        \ge p_m(1+y),
\]
since the sum of the absolute values at \(y=1\) after the
constant is at least \(p_m\). The projected integrand is now
at least \(p_m s\). This proves the first lower bound in (1).
The positive coefficients give \(\theta\ge\pi/m\), since a
shorter arc would place all terms in an open half-plane.
Hence \(s\ge1/m\), proving the last bound. In particular at
each zero \(P'_m(\xi)=\xi^mF'(\xi)\ne0\).

## A two-moment criterion with the same matrix

For \(m\ge2\) take the extra rational factor
\[
 f(k)=\prod_i\frac{1}{(ma_i+kd_i)_{\underline{b_i}}},
                       \qquad 1\le k\le m ,
\]
where the subscript denotes a falling product. All denominators
are positive on this grid, including at the first point, since
\(ma_i+kd_i=(m-k)a_i+kb_i\). Put
\[
 l^T=e^T f(W+I),\quad V_l=l^T(I-zB)^{-1}e,\quad
 R_l=p_m l^T(I-zB)^{-1}A\beta .
\]
Then
\[
           m z^{-m}P_{m-1}(z)=c F(z) V_l(z)-R_l(z).             \tag{5}
\]
Indeed \(T_{j+1}(k)=kT_j(k-1)\) for \(k\ge1\). Applying
\(l^T\) to \(x\) therefore gives \(L(k f(k))\) with zero
contribution at \(k=0\). The coefficient at \(k-1\) of
\(P_{m-1}\) equals \(k p_k f(k)/m\). Now (3) gives (5)
as an identity of rational functions.

A sufficient condition for coprimality is that both real matrices
\[
 \left(l^TB^{i+j}e\right)_{0\le i,j<m},\qquad
 \left(l^TB^{i+j+1}e\right)_{0\le i,j<m}                        \tag{6}
\]
are positive semidefinite. Indeed the characteristic polynomial
of \(B\) reduces every test polynomial to degree below \(m\)
without changing the moment form or its shift. The previous
quotient proof gives a positive measure for \(V_l\) of total mass
\(l^Te=f(1)>0\). By (5) its corresponding \(R_l\) again has
exactly that measure weighted by \(cF(1/\lambda)\), using
\(z^{-m}P_{m-1}(z)\to0\) at infinity. Thus (5) at any zero of
\(P_m\) gives a nonzero value by the sector argument. The
identity is used after rational cancellation, even at any
removable singularities of the two scalar functions.

For \(b=0\) the test recovers consecutive coprimality for a
constant and a monomial since \(f=1\). The test has limits
even with a single shared row. At \(m=2\), for the private
row \((1,0)\) and shared row \((1,2)\), \(G(w)=3+w\)
and \(f(k)=1/((2+k)(1+k))\). Thus
\[
 B=\begin{pmatrix}1&0\\4&0\end{pmatrix},\qquad
 l^T=(1/6,-1/12),\qquad l^TBe=-1/6 .
\]
The shifted matrix in (6) fails the test, although the positive
quadratic moment has no real zero and the linear moment has a
real zero. Hence the remaining issue for a private unit and
general shared rows is to control the linked expression (5)
at the upper roots without assuming (6). The scalar measure
in (2) proves simplicity. Consecutive separation in this generality
requires another argument.
With fully shared profiles the decreasing numerator in \(G\)
also remains, so the matrix proof does not apply directly.
