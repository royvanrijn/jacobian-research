# A logarithmic derivative at zeros of mixed Gamma moments

For positive real \(a,b,c_1,\ldots,c_q\), put
\[
 P_m(z)=\sum_{k=0}^m\binom mk(a)_k(b)_k
                   \prod_{i=1}^q(c_i)_{m-k}\,z^k
\]
with rising factorials. Take \(q=0,1,2\). For \(q=2\) assume
\(\max(c_1,c_2)\ge1\). There is no lower bound beyond positivity
on \(a,b\).

**Theorem.** For \(n\ge2\), \(P_n\) is squarefree. There exists
a real rational function \(h\) taking the upper half-plane
strictly into the lower half-plane, with only simple positive
finite poles, such that at every nonreal zero \(\xi\) of \(P_n\)
\[
                 1+a+b+\xi P_n''(\xi)/P_n'(\xi)=h(1/\xi).
                                                                    \tag{1}
\]
When coefficient \(k\) is multiplied by \(\exp(-t k(n-k)/2)\),
every zero in the upper half-plane has strictly negative
angular velocity at \(t=0\).

**Corollary.** For \(n\ge1\), \(P_n\) and \(P_{n+1}\) are
coprime. This still holds if any **one** shape is increased
by one in the upper polynomial. For \(q=0,1\) one may instead
increase both \(a,b\) by one with the other shapes fixed.

For ordinary binomials this gives simplicity and the initial
velocity comparison whenever, in the chosen orientation, the
positive gaps sum to two and the absolute negative gaps sum
to at most two. Indeed a row \((H,H+d)\) contributes
\(d\) factors with shapes \((nH+j)/d\), \(1\le j\le d\),
and a multiplier \(d^{dk}\) after removing endpoint factorials.
For a decreasing row the same calculation uses \(n-k\).
This gives a positive dilation of the variable, and in the
two-factor decreasing case at least one shape is at least one.
The statement allows private rows. The comparison of orders
in the corollary has a specific restriction on shape increments.
For example three fully shared unit rows usually require all
three shapes to change. The sign of velocity at the initial
time alone does not settle those comparisons.

With one decreasing factor the polynomial divided by \((c_1)_n\)
is a terminating \({}_3F_1(-n,a,b;1-n-c_1;z)\).
[Martínez-Finkelshtein, Morales and Perales, Corollary 4.14](https://arxiv.org/pdf/2309.10970v3#page=31)
gives real-rooted parameter ranges, including cases with a
numerator parameter below \(1-n\). Here both freely chosen
numerator parameters are positive. We obtain interlacing for
an auxiliary sequence and an interpolation at the nonreal
zeros of the actual polynomial.

## An adjacent collision would force alternating signs

Use \(n\) fixed, \(d_i=c_i+n-1,\ G(u)=(a+u)(b+u)\),
\(B(u)=\prod_i(d_i-u)\). In \(x=1-y\) write
\(E=y\partial_y=(x-1)\partial_x\). Consider
\[
              \mathcal T=G(E)+\lambda y B(E).
\]
At \(x=0\) the formal solution of \(\mathcal TF=0\) with
coefficients \(F=\sum_{j\ge0}f_j x^j/j!\), \(f_0=0,f_1=1\),
is unique over the field of rational functions in \(\lambda\).
Indeed the coefficient in the equation at \(x^j/j!\) begins
\[
        D f_{j+2}-(A_j-\lambda C_j) f_{j+1}
                   +\text{terms through }f_j,                 \tag{2}
\]
where
\[
 \begin{split}
 D&=1+\mathbf1_{q=2}\lambda,\quad A_j=a+b+2j+1,\\
 C_j&=\begin{cases}
 0&q=0,\\
 1&q=1,\\
 d_1+d_2-1-3j&q=2 .
 \end{cases}
 \end{split}
\]
This follows from \(E x^k=kx^k-kx^{k-1}\).
In particular all \(f_j\) are regular for \(\lambda\ge0\).

For \(1\le m\le n\), \(f_m,f_{m+1}\) cannot vanish together
at any positive \(\lambda\). This is immediate at \(m=1\).
Otherwise take the Taylor polynomial \(F_*\) through degree
\(m-1\). Then \(\mathcal TF_*\) vanishes through degree \(m-1\)
in \(x\), and has degree at most \(m\). Consequently
\[
                 \mathcal TF_*=L(1-y)^m .
\]
In powers of \(y\) the operator is lower bidiagonal. It sends
\(y^j\) to \(G(j)y^j+\lambda B(j)y^{j+1}\), with both entries
positive for \(0\le j<m\). In particular it is injective there,
so \(L\ne0\). Starting at the constant term, the coefficients
of \(F_*/L\) must alternate strictly from a positive constant
through index \(m-1\), by subtraction of the previous entry.
The last coefficient of its image then has sign \((-1)^{m-1}\),
contradicting the prescribed \((-1)^m\).

## Continuing the interlacing

Write \(U_j=D^{j-1}f_j\) for \(j\ge1\). These are polynomials
by (2). Their constants are
\(((a)_j-(b)_j)/(a-b)>0\) with the derivative at equality.
This follows from the solution \((y^{-a}-y^{-b})/(a-b)\)
at \(\lambda=0\).

For \(q=1\), \(U_j\) has degree \(j-1\) with leading coefficient
\((-1)^{j-1}\) by (2). For \(q=2\) the degree is at most \(j-1\)
by (2). To compute its coefficient at that degree divide the
equation by \(\lambda\) and let \(\lambda\to\infty\). The limiting
formal solution is
\((y^{d_2}-y^{d_1})/(d_1-d_2)\), with the derivative limit
at equality, since \(yB(E)F=0\) near \(y=1\).
Thus the leading coefficient is
\[
              (-1)^{j-1}
       \frac{d_1^{\underline j}-d_2^{\underline j}}{d_1-d_2}.
\]
The divided difference is strictly positive through \(j=n+1\).
Both arguments exceed \(n-1\), and at least one is at least
\(n\). For \(j=n+1\) use the negative sign on \((n-1,n)\)
and strict increase on \([n,\infty)\), including a positive
derivative at \(n\).

For \(q=0\) the recurrence is
\[
 f_{j+2}=A_j f_{j+1}-(G(j)+\lambda)f_j+\lambda j f_{j-1},
\]
omitting the last term at \(j=0\). The degree of \(U_j=f_j\)
is \(\lfloor(j-1)/2\rfloor\) with leading sign minus one to
that power. Indeed the leading terms of \(f_{2k+1},f_{2k+2}\)
are \((-\lambda)^k,\ b_k(-\lambda)^k\) where
\(b_0=A_0,\ b_k=A_{2k}+b_{k-1}-2k>0\).

For a starting parameter point let \(a=b=r,\ d_i=r\) and
let \(r\) be large. Substitute \(\lambda=r^{2-q}z\).
The polynomials \(r^{1-j}U_j\) converge coefficientwise to
\(V_j\) with \(V_1=1\) and the recursions
\[
 \begin{array}{c|c|c}
 q&V_2&V_{j+2}\ (j\ge1)\\ \hline
 0&2&2V_{j+1}-(1+z)V_j\\
 1&2-z&(2-z)V_{j+1}-(1+z)V_j\\
 2&2(1-z)&2(1-z)V_{j+1}-(1+z)^2 V_j .
 \end{array}                                                   \tag{3}
\]
Indeed in (2) the coefficient on \(f_j\) is
\(G(j)+\lambda(B(j)+O(r^{q-1}))\) for \(q\ge1\), and that
on \(f_{j-1}\) is \(-\lambda jB(j-1)\). Multiply through by
\(D^j/r^{j+1}\) to obtain the displayed limits, using the
explicit recurrence when \(q=0\).

The limits have the same degrees and leading signs by (3),
with positive constant terms. Their positive roots strictly
interlace, the newer polynomial having the first root whenever
both have roots. In fact at a positive zero of \(V_{j+1}\)
the sign of \(V_{j+2}\) is opposite to that of \(V_j\).
This gives a root before the first and one between each
successive pair. A last root follows from the leading sign
when the degree rises. These account for the entire degree,
starting with the first linear polynomial.

This ordering holds at all sufficiently large finite \(r\).
The parameter domain is path connected, since for \(q=2\)
one may first increase both \(c_i\) to at least one.
Throughout a path no root crosses zero or infinity by the
constant and leading coefficients. Strict interlacing cannot
first fail by a collision of adjacent polynomials, by the
bidiagonal argument. Two roots of one polynomial cannot meet
without an intervening adjacent root meeting them as well.
Hence the simple positive roots strictly interlace throughout.

## Interpolation

Put
\[
           h(\lambda)=\frac{f_{n+1}}{f_n}
                 +A_{n-1}-\frac{A_{n-1}-\lambda C_{n-1}}{D}.
                                                                    \tag{4}
\]
The ratio \(U_{n+1}/U_n\) has strictly positive residues at
all its poles by the interlacing order and positivity at zero.
For \(q=0\) the polynomial part is constant or linear, with
negative slope in the linear case. For \(q=1\) the leading
slope is \(-1\), cancelled by the added \(\lambda\).
For \(q=2\) divide the ratio by \(1+\lambda\), preserving
positive residues at positive poles. The possible pole at
\(-1\) cancels in (4). In fact (2) gives
\(U_{n+1}(-1)=(A_{n-1}+C_{n-1})U_n(-1)\), since terms with
\(f_j\) or earlier at \(j=n-1\) acquire at least one factor
\(D\). The polynomial part is then constant. In every case for
\(n\ge2\) there is a pole or a strictly negative linear slope.
Partial fractions give the strict half-plane assertion.

Define \(\mathcal L(y^k)=(-z)^k(a)_k(b)_k\prod_i(c_i)_{n-k}\)
through degree \(n\). With \(\lambda=1/z\) we have
\(\mathcal L(\mathcal T R)=0\) for every polynomial \(R\)
of degree at most \(n-1\), by the bidiagonal formula.
Also \(\mathcal L(x^n)=P_n\). At a nonreal root \(z=\xi\),
\[
 \mathcal L(x^{n-1})=-\xi P'_n/n,\qquad
 \mathcal L(x^{n-2})=-2\xi P'_n/n+\xi^2P_n''/(n(n-1))
\]
by binomial expansion. Apply the functional to \(\mathcal T\)
of the truncation of \(F\) through degree \(n-1\).
In the factorial basis only the terms at \(n-2,n-1,n\)
can remain, and the degree \(n\) term drops out.
The first two coefficients are \(-Df_n\) and
\((A_{n-1}-\lambda C_{n-1})f_n-D f_{n+1}\) by (2).
As \(D f_n\ne0\), this gives
\[
        \xi P_n''=\big(h(1/\xi)-1-a-b\big)P_n'.
\]
A multiple nonreal root would therefore have multiplicity
at least three. But with \(\mathcal D=z\partial_z\),
\[
       \mathcal D\prod_i(c_i+n-\mathcal D)P_n
             =z(n-\mathcal D)G(\mathcal D)P_n
\]
by comparing coefficients. The coefficient on the third
derivative after subtraction is \(z^3(z+\mathbf1_{q=2})\),
nonzero at every nonreal root. This excludes multiplicity at
least three by the lowest Taylor term.

For real roots use \(P_n(z)=\mathbb E(Y+zX)^n\), with
\(X\) a product of two independent unit-rate Gamma variables
of shapes \(a,b\) and \(Y\) the independent product with
shapes \(c_i\), taking \(Y=1\) for an empty list.
Even moments are positive on the real axis, and odd moments
have strictly positive derivative. This finishes simplicity.
Implicit differentiation under the stated deformation gives
angular velocity \(-\Im h(1/\xi)/2<0\) for upper roots.

## Comparing the moments

A common root must be nonreal by even positivity, so \(n\ge2\).
Use \(z=\xi\) in the upper half-plane and abbreviate \(h=h(1/z)\).
We have \(\Im h>0\). Put \(N=n+1,\ \theta=N-\mathcal D\).
Write \(p=P_N/(\mathcal D P_n)\) for the unchanged shapes,
evaluated at this root. The binomial identities give
\[
 \begin{split}
 P_N&=\left(\prod_i(c_i+n-\mathcal D)+zG(\mathcal D)\right)P_n,
 \qquad \mathcal D P_N=NzG(\mathcal D)P_n,\\
 p&=\begin{cases}
 zh&q=0,\\
 zh-1&q=1,\\
 (1+z)h-T&q=2,\qquad T=a+b+c_1+c_2+2n .
 \end{cases}
 \end{split}
\]
Also \(\mathcal D P_N/(\mathcal D P_n)=Nz h\).
Increasing \(a\) by one acts up to scale by \(a+\mathcal D\).
Increasing \(c_i\) by one acts by \(c_i+\theta\).
For unchanged shapes or an increase of \(a\) or \(b\),
vanishing thus requires \(p+u z h=0\) with \(u\ge0\).
For an increase of \(c_i\) it requires
\(p-Nzh/(c_i+N)=0\). In each case solving for \(h\)
gives zero, a positive multiple of \(1/z\), or
\(T/(1+v z)\) with \(v>0\). None has positive imaginary part.

Finally for \(q\le1\) put \(A=a+N,\ B_*=b+N\).
Increasing both first shapes acts by
\((A-\theta)(B_*-\theta)\). For \(q=0\) we have
\(\theta P_N=NP_n,\ \theta^2P_N/(\mathcal D P_n)=-N\)
at the root. Thus vanishing would require
\(h=N/(A B_* z)\). For \(q=1\) put \(c=c_1\).
Here \(\theta P_N=N(c+n-\mathcal D)P_n\), giving
\[
 \frac{\theta^2 P_N}{\mathcal D P_n}
             =N(h-A-B_*-c+1).
\]
Vanishing now requires
\[
                    h=\frac{A B_*+N(c-1)}{A B_* z+N}.
\]
The numerator is strictly positive. Both expressions again
have strictly negative imaginary part, proving the corollary.
