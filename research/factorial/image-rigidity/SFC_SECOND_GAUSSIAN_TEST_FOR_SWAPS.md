# A second Gaussian test for two kinds of paired terms

The [persistent variance obstruction](SFC_HIGH_ORDER_VARIANCE_TEST.md#5-a-persistent-obstruction-with-rational-directions)
has a Gaussian zero at every start. We prove that for that whole
family, at every sufficiently high prescribed start, the Gaussian
zeros **cannot lift** to factorial zeros at arbitrarily large
translation heights. The proof uses the odd equations to force
an exact difference of variables. In the even equations a
normal mixture then gives a new Gaussian test at half the order.

Use two disjoint pairs of variables \(X_{\ell,+},X_{\ell,-}\)
for \(\ell=0,1\), and additional variables \(U_1,\ldots,U_q\).
Let \(h\ge2\), \(s=2h\), and take offsets \(b_j\) on the
\(U\) variables with distinct total degrees \(d_j\). Write
\(\ell_j\in\{0,1\}\) for the type of group \(j\). Consider
\[
  F_T=X^{Ta} U^{T\beta}
         \sum_{j=1}^h U^{b_j}
          (c_{j,+}X_{\ell_j,+}+c_{j,-}X_{\ell_j,-}).             \tag{1}
\]
The common direction is positive integral with
\(a_{\ell,+}=a_{\ell,-}=\alpha_\ell\). Use ordinary nonnegative
integral offsets. Put \(K=(3s)^s\),
\(I=\{n,\ldots,n+s-1\}\), and assume
\[
                              n\ge2K+2.                         \tag{2}
\]
This deliberately coarse threshold allows a direct algebraic
dependence argument. A good window means no nonzero vector of
the \(2h\) coefficients in (1) makes
\(\Lambda(F_T^m)=0\) on \(I\), with
\(\Lambda(X^u U^v)=\prod_i u_i!\prod_j v_j!\).

**Theorem 1 (one missing degree).** Index the \(h\) groups by
\(j\in\{0,\ldots,h\}\setminus\{r\}\) for any \(0\le r\le h\).
Take \(d_j=d_0'+p j\) with \(d_0'\ge0,\ p\ge1\) integers, and
\(\ell_j=j\bmod 2\). For each start (2), all sufficiently large
integral translations \(T\) give a good window in characteristic
zero. In particular \(p=1,\ d_0'=0,\ r=h-1\) includes all
the persistent examples with \(4\mid h\). The threshold in \(T\)
can depend on the start and the offsets.

Here is a more general finite criterion. For a contrast vector
\(B\in\mathbb C^h\) write
\[
          L_\ell(t;B)=\sum_{j:\ell_j=\ell} B_j t^{d_j},
          \qquad W_t(B)=L_0(t;B)^2-L_1(t;B)^2 .
\]
Let \(E,O\) denote the even and odd orders in \(I\).
For each choice of signs \(\sigma_e\) at \(e\in E\), form
the square rational matrix with rows
\[
                D_e B=L_0(e;B)+\sigma_e L_1(e;B).
\]
Ignore invertible matrices. Require the following for each
remaining matrix.

1. Its rank is \(h-1\). Take a rational generator \(B^*\)
   of its kernel.
2. At every even order the opposite factor
   \(H_e=L_0(e;B^*)-\sigma_e L_1(e;B^*)\) is nonzero.
   At every odd order \(W_m(B^*)\ne0\).
3. A left null vector has a nonzero entry at some \(e\)
   divisible by four.

**Theorem 2 (signed evaluation criterion).** Under these three
conditions the conclusion of Theorem 1 holds for (1) with
arbitrary distinct degrees and types. For a fixed start the
criterion uses only finite rational linear algebra. Whenever
it applies, a translation threshold is computable.

## 1. Excluding a nonzero Gaussian mean even at a singular variance

**Lemma (centering).** For any rational data as in the
[high-order variance argument](SFC_HIGH_ORDER_VARIANCE_TEST.md#1-removing-the-mean),
every Gaussian
solution at (2) has all mean coefficients zero. This statement
does not assume that the common zeros of the even variance
forms are isolated or absent.

Indeed the equations have the form
\(P_m^2+\lambda_m V_m=0\), where \(P_m\) is evaluation of the
mean polynomial, \(V_m\) a rational quadratic in the contrasts
and \(\lambda_m\) a squared node of
\(\operatorname{He}_m(\sqrt m\,x)\). We need only the case
of rational forms, which permits the sign change in \(W_m\).
Use the monic probabilists' Hermite polynomials. Let \(J\)
be all orders with \(P_m=0\), and put \(l=s-|J|\).
If the mean coefficients are not all zero, the equations
on \(J\) give \(|J|\) independent rational linear constraints
on them, by [power interpolation](SFC_FACTORIAL_INTERACTION_WINDOWS.md#2-interpolation-relative-to-absolute-term-size).
Taking one nonzero mean coefficient equal to one, there are
\(l-1\) free variables in the mean and contrasts together.
All remaining \(l\) nodes are nonzero and satisfy
\[
                          \lambda_m=-P_m^2/V_m .
\]
Consider all products of these rational functions with
exponents from zero through \(K\). Clear denominators by
\(\prod_{m\notin J} V_m^K\). There are \((K+1)^l\) polynomials
of degree at most \(2lK\) in \(l-1\) variables. The dimension
of their span is at most \((2lK+1)^{l-1}<(K+1)^l\), since
\((3s)^{l-1}<K\). Thus the nodes satisfy a nonzero rational
polynomial of separate degrees at most \(K\). This contradicts
[scaled Hermite field isolation](SFC_SCALED_HERMITE_ROOT_ISOLATION.md),
since each node square has degree at least \(K+1\) over all
the other node fields. Successive elimination in one variable
at a time gives the contradiction. In particular no argument
by a nonvanishing full resultant is needed here.

## 2. Odd orders force exact differences

Suppose the moment equations for (1) have nonzero solutions
along a sequence \(T\to\infty\). We may embed the coefficient
fields in \(\mathbb C\). At order \(m\), after removing the
nonzero common factorials, take independent variables
\[
      Y_{\ell,\pm}\sim\Gamma(1+mT\alpha_\ell,1)/(mT\alpha_\ell),
      \qquad R_i\sim\Gamma(1+mT\beta_i,1)/(mT\beta_i)
\]
using unit rate before division. By the rising factorial
formula the remaining moment, up to a nonzero row scalar,
is the \(m\)-th moment of
\[
 \sum_j m^{d_j} R^{b_j}
       \left(A_j\frac{Y_{\ell_j,+}+Y_{\ell_j,-}}2+
             \mathrm i^{\ell_j} B_j \sqrt{T\alpha_{\ell_j}/2}
                          (Y_{\ell_j,+}-Y_{\ell_j,-})\right).   \tag{3}
\]
Indeed the common factor \(m\) of each extra linear term
has been removed, and the factors
\(T\alpha_{\ell_j}(T\beta)^{b_j}\) are absorbed into the
original coefficients before the invertible sum and
difference change. This change is independent of \(m\).

Normalize \(A,B\) to maximum modulus one and pass to a limit.
All the scaled differences in (3) converge jointly in moments
to independent centered normals of variance \(1/m\), one per
type. The averages and \(R_i\) converge to one in every fixed
moment norm. These facts follow directly by expanding the log
moment generating function of each Gamma of shape \(1+x\)
divided by \(x\), namely \(-(1+x)\log(1-z/x)\). In particular
the centered variables multiplied by \(\sqrt T\) converge
jointly in moments with variances \(1/(m\alpha_\ell)\) and
\(1/(m\beta_i)\). The moment equations converge coefficientwise
to Gaussian equations with mean \(\sum A_jm^{d_j}\) and
bilinear variance \(W_m(B)/m\). By Section 1 the limit has
\(A=0\), and every \(W_e(B)=0\) at the limit. Each such zero
selects a sign. After rescaling in a nonzero coordinate we
have \(B\to B^*\), with \(B^*\) rational as in condition 1.

At **every finite height** the odd moments vanish at \(A=0\)
for arbitrary \(B\), by interchanging the two members of
each pair simultaneously. Factor the vector of odd moments
as \(J_T(A,B)A\), for example by integrating the derivative
along the segment from zero to \(A\). Its limiting matrix at
\((0,B^*)\) is the power matrix \((m^{d_j})_{m\in O,j}\)
with each row multiplied by
\[
                m(m-2)!!\, (W_m(B^*)/m)^{(m-1)/2}.
\]
This follows by differentiating the odd Gaussian moment.
By condition 2 the row factors are nonzero. Power
interpolation makes the matrix invertible, so eventually
\(A=0\) exactly on the sequence.

## 3. Variance mixing and a second Hermite equation

At \(e=2k\in E\) abbreviate
\[
          L_\ell(R;B)=\sum_{j:\ell_j=\ell}
                          B_j e^{d_j} R^{b_j}.
\]
Thus evaluation at \(R=\mathbf1\) gives \(L_\ell(e;B)\)
of the criterion. Introduce independent
\(Z_\ell\sim\Gamma(1+eT\alpha_\ell,1)/(eT\alpha_\ell)\),
also independent of \(R\). In joint moments we can replace
\[
       \sqrt{T\alpha_\ell/2}(Y_{\ell,+}-Y_{\ell,-})
            \quad\text{by}\quad \sqrt{Z_\ell/e}\,N_\ell ,
\]
where the \(N_\ell\) are independent standard real normals
independent of \(Z,R\). Both moment generating functions at
\(z\) equal
\((1-z^2/(2e^2T\alpha_\ell))^{-(1+eT\alpha_\ell)}\),
by the Gamma generating function and conditioning on \(Z_\ell\).
This is the symmetric case of the representations reviewed by
[Fischer, Gaunt and Sarantsev, (2.18) and (2.20)](https://arxiv.org/pdf/2303.05615).

At \(A=0\) the conditional normal moment in (3) is therefore
\((2k-1)!!\,e^{-k}\) times the \(k\)-th power of
\[
             F_e(R,Z;B)=Z_0 L_0(R;B)^2-Z_1 L_1(R;B)^2 .
\]
This is an exact calculation of complex polynomial moments by
independence. Hence
\[
           \mathbb E F_e(R,Z;B)^k=0,\qquad
           F_e(\mathbf1,\mathbf1;B)=W_e(B).                   \tag{4}
\]

At \(B^*\) differentiate \(F_e\) at the point of all ones
in \(R,Z\). Put
\[
       \tau_e=\sum_i\frac{(\partial_{R_i}F_e)^2}{\beta_i}
                      +\sum_{\ell=0}^1
                                \frac{(\partial_{Z_\ell}F_e)^2}{\alpha_\ell}.
\]
This number is **positive rational**. All derivatives are real
rational, and the last two are the signed squares of nonzero
values, since exactly one of the two factors vanishes at \(e\).
For \(B\to B^*\), the centered difference
\[
              \sqrt T\left(F_e(R,Z;B)-W_e(B)\right)
\]
converges in moments to a real centered Gaussian of variance
\(\tau_e/e\). Indeed the first derivative terms give this
limit by the same Gamma expansion as in Section 2. Terms of
degree at least two in the deviations tend to zero in every
fixed moment norm after multiplication by \(\sqrt T\), by
bounded moments of the scaled deviations and bounded \(B\).

Now \(\sqrt T\,W_e(B)\) stays bounded. Otherwise along an
unbounded subsequence tending in modulus to infinity, division
in (4) by \(W_e(B)^k\) gives a limit of one. Pass to limits
\(w_e\) of these scalars for all \(e\). At each order the
\(k\)-th moment of the new Gaussian plus \(w_e\) vanishes.
The Hermite generating function gives
\[
               w_e=\mathrm i\sqrt{\tau_e/2}\,x_k,\qquad
               \operatorname{He}_k(\sqrt k\,x_k)=0,
                                      \qquad k=e/2 .           \tag{5}
\]
In particular these indices are now **consecutive** even
though the original rows used here were the even ones only.

Let \(u\) be a rational left null vector in condition 3.
Since \(W_e(B)\) is the linear form \(D_e B\) times a
factor tending to \(H_e\ne0\), the identity
\(\sum_e u_e D_e B=0\) gives
\[
                    \sum_{e\in E}
                       \frac{u_e}{H_e}\sqrt{\tau_e}\,x_{e/2}=0. \tag{6}
\]
Choose an index with \(u_e\ne0\) and \(4\mid e\).
Then \(k=e/2\) is even and its node is nonzero.
Over the compositum of the other signed node fields,
\(x_k^2\) has degree \(\lfloor k/2\rfloor\) by the same
field isolation theorem, since \(k\ge10\).
Adjoining all the \(\sqrt{\tau_e}\) has degree at most \(2^h\),
strictly less than \(\lfloor k/2\rfloor\) by (2). But (6)
would put \(x_k\) itself in that extension. This contradiction
proves Theorem 2 over \(\mathbb C\), hence in characteristic zero
by embedding the coefficient field.

For effectiveness divide the original moment of each order by
the common factorials. Every remaining coefficient is a
polynomial in \(T\) by the rising factorial formula. The
homogeneous resultant of these \(s\) equations in the \(s\)
original coefficients is a polynomial in \(T\), nonzero by
the proved eventual conclusion. An integer bound above all
its roots suffices, using the
[homogeneous resultant criterion, Sturmfels, Theorem 4.4](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Sturmfels/cbms.pdf).

## 4. A missing power in the signed evaluation matrix

Under Theorem 1 put \(L(X)=\sum_{j\ne r} B_j X^j\) using
the indicated labels. The signed rows evaluate
\(e^{d_0'} L(y_e)\) at \(y_e=\sigma_e e^p\). These \(h\)
points are distinct and nonzero. A nonzero kernel therefore
requires \(L\) to be a scalar multiple of
\(L_*(X)=\prod_{e\in E}(X-y_e)\), and is one-dimensional.
It can occur only for \(1\le r<h\), with
\([X^r]L_*=0\). The opposite signed points and both signed
points at every odd order lie outside this root set, proving condition 2.

For condition 3 the left relation is given, up to the
nonzero row scalars, by extracting coefficient \(r\) in
the degree-\((h-1)\) interpolation polynomial at the \(y_e\).
Indeed the missing coefficient is zero for this interpolant
since it differs from \(L\) by a multiple of \(L_*\).
For \(L_*(X)=\sum_j a_j X^j\), a zero entry of this relation
would require
\[
    0=[X^r]\frac{L_*(X)}{X-y_e}
       =\sum_{j=r+1}^h a_j y_e^{j-r-1}.
\]
The right side is a nonzero polynomial in \(y_e\) of degree
\(h-r-1\). Also \(L_*(y_e)=a_r=0\), so that such a point
must be a root of \(\sum_{j=0}^{r-1}a_j X^j\), nonzero since
\(a_0\ne0\). Hence at most \(\min(h-r-1,r-1)<\lfloor h/2\rfloor\)
entries can vanish. At least \(\lfloor h/2\rfloor\) of the
orders in \(E\) are divisible by four. This proves condition
3 and completes Theorem 1.

The proof gives the window of length \(2h\) on the displayed
support. Deletions that leave singletons need their own
shorter-window argument. Low starts, translation heights
below the eventual cutoff, and general repeated-degree
supports remain outside this conclusion.
