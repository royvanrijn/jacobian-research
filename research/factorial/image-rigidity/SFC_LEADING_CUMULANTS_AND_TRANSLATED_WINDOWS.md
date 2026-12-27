# Growing factorial windows from the first cumulants

Let \(\Lambda(X^\alpha)=\prod_i\alpha_i!\). Fix distinct columns
\(b_1,\ldots,b_s\in\mathbb Z_{\ge0}^r\) and translate them by
one vector \(L\) of positive integers. A good window at \(n\)
means that the \(s\) forms
\[
   \Lambda\left(\left(\sum_{j=1}^s c_j X^{L+b_j}\right)^m\right),
       \qquad n\le m\le M=n+s-1,
\]
have no common nonzero vector over \(\mathbb C\), hence over any
characteristic-zero field by embedding the finitely generated
coefficient field. A good window on every sublist, using its own
size, gives the assertion with the actual term count. A single
column always works. We take \(s\ge2\).

Here is a test of degree at most \(s\) for **all starts** on a
homogeneous list, with a height requirement depending on the
start. It comes from the leading cumulants of the Gamma variables
after removing the common factorials. We first specify the test
by a formal recursion, so that no probability calculation is
needed to apply it.

## 1. Statements

Put \(Q(Y)=\sum_j C_jY^{b_j}\) and fix positive weights \(w_i\).
Compute \(x_i(0)=1\) recursively by
\[
 x_i=1+w_i z\sum_j b_{ij}C_j x^{b_j},\qquad
 K_h=(h-1)![z^{h-1}]Q(x),\quad 1\le h\le s.                 \tag{1}
\]
Each \(K_h\) is homogeneous of degree \(h\) in \(C\).
Call the test regular when the \(K_h\) have no nonzero common
complex zero. In applying it, write \(w_i=T/L_i\) for a scale
\(T\ge1\). On the ray \(L=Ta\) these weights are \(1/a_i\).

**Theorem 1 (arbitrary support size).** Suppose all \(|b_j|\)
are equal. On any compact set of positive weights on which the
test is regular, every window satisfying
\[
                     \log T \ge D M^s\log(2M)                 \tag{2}
\]
is good. The constant \(D>0\) depends only on the list and the
compact set. It is effective for compact semialgebraic sets
specified over the rationals. For the actual term count use the
test on each sublist with its own size.

**Theorem 2 (successive separation by rows).** Suppose the
homogeneous list can be ordered so that for each \(j<s\) some
row \(i_j\) has a common entry on columns \(j+1,\ldots,s\)
and a different entry on column \(j\). There is no restriction
on entries before \(j\). Then the test is regular simultaneously
on all sublists outside the zero set of a nonzero polynomial in
the weights. In particular every positive integral ray outside
this algebraic exception has (2) for the actual term count.
For \(L_i\) independently ranging from \(T\) to \(2T\), a
proportion tending to one of the integer vectors works
simultaneously on every sublist for all windows with
\(M^s\log(2M)=o(\log T)\), in the sense of any prescribed upper
bound of this growth.

For example, the nested products
\(X_1\cdots X_j X_s^{s-1-j}\), \(0\le j<s\), satisfy the
condition by removing the longest product first, then using
successively shorter ones. Arbitrary common monomial factors
are allowed. At large heights every row is shared. The
condition in Theorem 2 is sufficient. Even three noncollinear
columns need not have such a row.

**Theorem 3 (all triples).** For every fixed list of at most
three columns in any dimension, with arbitrary total degrees,
(2) holds on each fixed positive integral ray, including every
sublist with its own length. The constant can be taken effective.
For three homogeneous columns and \(T\le L_i\le 2T\), one
constant works throughout the box. In particular these conclusions
give all starts from one through
\(c(\log T/\log\log T)^{1/s}\) simultaneously for large \(T\)
with a suitable \(c>0\).

For collinear homogeneous triples a stronger assertion is
available. Put
\[
 S_{jk}=\sum_i\frac{(\alpha_{ij}-\alpha_{ik})^2}
                       {\max(\alpha_{ij},\alpha_{ik})},
\]
omitting joint zeros. For any three distinct collinear columns
\(\alpha_j\) of the same degree, the window is good if
\[
            \max S_{jk}\le \exp(-D M^3\log(2M)),               \tag{3}
\]
with an effective absolute \(D\). This allows varying dimension,
offsets and spacings. In particular for every fixed bivariate
homogeneous triple and every prescribed start, it is decidable
by a finite computation whether **any** nonnegative integer
translation admits a common zero.

## 2. A lower bound on a system of forms

We give details of the quantitative input. Let \(s\) rational
forms \(F_i\) in \(s\) variables have positive degrees \(d_i\le M\)
and no common projective zero. Suppose row multipliers of absolute
value at most \(B\ge2\) turn them into integral forms of coefficient
modulus at most \(B\). For \(\|X\|_\infty=1\),
\[
       \max_i |F_i(X)|\ \ge\ (N!B^N)^{-1},\quad
 N=\binom{D_0+s-1}{s-1},\quad D_0=1+\sum_i(d_i-1).            \tag{4}
\]

Here is a proof of the Macaulay degree bound used in (4).
Write \(A=\mathbb C[X_1,\ldots,X_s]\) and take the complex of
exterior powers with basis \(e_i\) of degree \(d_i\) and
differential \(\partial\) given by contraction with
\((F_1,\ldots,F_s)\). Work in total degree \(D_0\).
On inverting any nonempty set of variables this complex is
exact. Indeed the forms generate the unit ideal there by the
Nullstellensatz, and exterior multiplication by a homogeneous
\(\sum u_i e_i\) with \(\sum u_i F_i=1\) gives a contracting
homotopy.

In each exterior degree also form the augmented alternating
restriction complex, starting with the unlocalized space at
level zero, followed at level \(j\) by the direct sum over all
sets of \(j\) inverted variables. Its differential \(\delta\)
adds an inverted variable with the exterior sign. It commutes
with \(\partial\). This complex is exact, since every Laurent
monomial involved has degree at least \(D_0-\sum d_i=1-s\).
Its negative exponents therefore omit some index \(k\).
The summands containing that monomial correspond exactly to
sets containing all its negative indices. Deleting \(k\) with
the exterior sign, giving zero when absent, contracts this
complex on the monomial.

Explicitly, given \(v_0\in A_{D_0}\), lift successively
\(\delta v_{j-1}=\partial v_j\) at level \(j\) and exterior
degree \(j\) for \(1\le j\le s\). Each right-hand target is a
cycle since the differentials commute. At the top write
\(v_s=\delta u_{s-1}\), then replace \(v_{s-1}\) by
\(v_{s-1}-\partial u_{s-1}\) to make it \(\delta\)-closed.
Descending in this manner gives \(v_0=\partial u_0\), by
injectivity of \(\delta\) at level zero. Thus the monomial
multiples of the forms span degree \(D_0\).

Choose \(N\) independent such multiples after clearing the rows.
The determinant is a nonzero integer, and inverse entries have
modulus at most \((N-1)!B^{N-1}\) by cofactors. Express the
\(D_0\)-th power of a largest coordinate using these multiples
and evaluate at \(X\) to obtain (4). In particular when
\(\log B=O(M\log(2M))\), (4) gives a lower bound
\(\exp(-O_s(M^s\log(2M)))\), with the constant also depending
on that in the coefficient bound.

## 3. From Gamma cumulants to a polynomial exponential

Let \(t=1/T,\ u=t/m\). Absorb \(L^{b_j}\) into the coefficients
\(C_j\), strip \(\prod_i(mL_i)!\) from row \(m\), and divide by
\(m^{m|b_1|}\) using homogeneity. The resulting row is
\(\mathbb E Q(Y)^m\), where the independent \(Y_i\) have moments
\[
       \mathbb E Y_i^k=\prod_{\ell=1}^k(1+\ell u w_i)
\]
by the factorial formula. Use these polynomials also for formal
\(u\). For cumulants defined by the formal log moment generating
function we claim
\[
                  \kappa_h(Q)=u^{h-1}K_h+O(u^h),               \tag{5}
\]
with (1) extended to all \(h\).

To verify exactly the leading coefficient, set
\(\langle U\rangle=\mathbb E(U e^{zQ/u})/\mathbb E e^{zQ/u}\)
for a polynomial \(U\), as a series in \(z\) with Laurent
coefficients in \(u\). The moment recursion gives
\[
 \langle(Y_i-1)U\rangle
 =uw_i\langle U+Y_i\partial_i U\rangle
        +zw_i\langle UY_i\partial_i Q\rangle .                \tag{6}
\]
Each coefficient of \(\langle U\rangle\) is regular at \(u=0\).
Induct first on the power of \(z\), then on the degree of a
monomial in \(Y\), starting with \(\langle1\rangle=1\).
To compute the coefficient for \(Y_i U\) use (6), where the
same-order terms have lower degree and the last term uses the
previous order. At \(u=0\) the unique solution is evaluation
\(U(x)\), since (1) satisfies the recursion. Taking \(U=Q\)
and using \(\langle Q\rangle=u\,\partial_z\log\mathbb E e^{zQ/u}\)
proves (5).

For \(\|C\|_\infty=1\), the sum of absolute coefficients in \(u\)
of \(\kappa_h(Q)\) is at most \((C_0 h)^{C_0 h}\), uniformly
in the fixed compact set. In fact, for moments of order \(j\)
one can take \(s^j(1+j d W)^{jd}\) with \(d=|b_1|\) and
\(W=\max(1,\max_i w_i)\), by the product formula. In the
logarithm expansion the cumulant sums products of such moments
over partitions of \(h\) positions with factors at most \(h!\)
and at most \(h^h\) partitions. These bounds also justify all
error constants below without convergence of the generating
function.

By compactness and regularity, \(\max_{h\le s}|K_h|\ge c_0>0\)
uniformly. For rational semialgebraic data a positive rational
lower bound can be found by [real quantifier elimination](https://arxiv.org/pdf/1609.02879)
(Perrucci and Roy, Theorem 1) on the
real and imaginary parts. Put
\[
 R=\max_{h\le s}(t^{h-1}|K_h|)^{1/h}
       \ge \min(1,c_0)t^{1-1/s},\qquad
 A_h=t^{h-1}K_h/R^h\quad(1\le h\le s).
\]
Thus \(\max |A_h|=1\). Put \(A_h=0\) for \(h>s\). For
\(1\le h\le m\) the cumulants of \(Q/R\) differ from
\(A_h/m^{h-1}\) by at most
\(t^{1/s}(C_1h)^{C_1h}\). For \(h\le s\) use \(t^h/R^h\)
in the error in (5), and for \(h>s\) use \(t^{h-1}/R^h\)
on the entire cumulant. In the moment partition formula
telescope each product over its blocks. Products of the bounds
cost at most \((C_2m)^{C_2m}\) since block sizes sum to \(m\),
even after including the number of partitions and choices of
changed block. We obtain
\[
 \left|\mathbb E(Q/R)^m-
    m!m^{-m}[z^m]\exp\left(m\sum_{h=1}^s A_h z^h/h!\right)\right|
           \le t^{1/s}\exp(C_3 M\log(2M)).                    \tag{7}
\]

Choose \(X_h\) with \(X_h^h=A_h\). The displayed exponential
coefficients including their prefactors are homogeneous forms of
degree \(m\) in \(X\) with no common projective zero by
[logarithmic inverse rigidity, Theorem 2](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md#2-rational-phases).
Indeed a smaller polynomial degree only shortens the required
window. Multiplication by \(m^m\) makes the forms integral by
the partition formula, with coefficients bounded by \(m^{2m}\).
Use (4) and \(\|X\|_\infty=1\). With \(D\) sufficiently large
in (2), (7) is strictly smaller than the resulting lower bound
at some row. This proves Theorem 1.

## 4. A specialization proving regularity

We prove Theorem 2. A common shift of the offsets does not change
the common zero set of (1). Indeed regular formal series \(x_i\)
with constant one allow arbitrary integral exponents. If (1)
vanishes through \(s\), then \(Q(x)=O(z^s)\). For the shifted
columns \(b_j-v\) change parameter to \(\zeta=z x^v\).
The right sides of the equations for \(x_i\) change by
\(-w_i z v_i Q(x)=O(z^{s+1})\). By recursive uniqueness the
shifted solution agrees through degree \(s\) in the new parameter,
and the shifted sum is \(x^{-v}Q(x)=O(\zeta^s)\). Reverse the
shift for the converse.

Subtract \(b_s\). Set weights outside the chosen \(s-1\) rows
to zero, and relabel the chosen rows \(1,\ldots,s-1\) in removal
order. They are distinct since each used row becomes constant.
Now \(b_{ij}=0\) for \(i<j\), and \(p_j=b_{jj}\ne0\) for \(j<s\).
The last column is zero, so \(K_1=0\) determines \(C_s\) and
the higher forms do not use it. Specialize \(w_j=\epsilon^j\)
for \(0<\epsilon<1\). For each \(2\le h\le s\) set
\[
             D_h=\max_{j<s}|C_j|^h w_j^{h-1}.
\]
Uniformly in \(C\) we have
\[
 \frac{K_h}{(h-1)!}
  =\sum_{j<s}\gamma_{h,j} C_j^h w_j^{h-1}
      +O(\epsilon^{1/h}D_h),\qquad \gamma_{h,j}\ne0.            \tag{8}
\]

To see this, expand \(Q(x)\) using (1) recursively. Each term
of degree \(h-1\) in \(z\) has a rooted tree of \(h\) vertices,
each labeled by a column \(j\) and carrying \(C_j\). The root
comes from \(Q\). A child is produced by a factor \(x_i-1\)
in the binomial expansion of its parent's monomial, followed
by substitution of the equation for \(x_i-1\). The edge carries
\(w_i\), and both incident labels are at most \(i\) because
both corresponding entries in row \(i\) must be nonzero.
There are only finitely many terms at fixed \(h\), also for
negative powers. For a cut after row \(k\) let \(v_k\) be the
number of vertices with label at most \(k\) and \(e_k\) the
number of edges with row at most \(k\). Then
\[
           e_k\le\max(0,v_k-1)\le (h-1)v_k/h
\]
by the forest bound, with slack at least \(1/h\) in the last
bound when \(0<v_k<h\). Summing over cuts gives
\[
 \sum_{\rm edges} i-\frac{h-1}{h}\sum_{\rm vertices} j
      =\sum_{k=1}^{s-2}((h-1)v_k/h-e_k)\ge0 .
\]
This is at least \(1/h\) unless all labels are one \(j\) and all
edges have row \(j\). The coefficient product times the weights
is therefore \(O(\epsilon^{1/h}D_h)\) outside those exceptions.

The surviving coefficient is that of \(y^{h-1}\) in \(x^{p_j}\)
for \(x=1+y p_j x^{p_j}\). By one-variable Lagrange inversion
it is
\[
     \gamma_{h,j}=\frac{p_j^h}{h-1}
                     \binom{h p_j-1}{h-2},
\]
nonzero for every nonzero integer \(p_j\). Equivalently, set
\(v=x-1\), differentiate \(x^{p_j}\) before extracting its
coefficient, then substitute \(y=v/(p_j(1+v)^{p_j})\)
in the residue. This proves (8).

Suppose projective zeros occur for \(\epsilon\downarrow0\).
Normalize \(\max_{j<s}|C_j|=1\) and pass to limits
\(\lambda_j=\lim\log|C_j|/\log\epsilon\) in \([0,\infty]\),
with zeros assigned infinity. At least one limit is zero.
For each \(h=2,\ldots,s\), the minimum of
\[
                         h\lambda_j+(h-1)j
\]
must be attained at least twice. Otherwise division by \(D_h\)
in (8) leaves a single term of nonvanishing modulus. But these
are at most \(s-1\) affine functions of \(h\), with distinct
intercepts after discarding infinite limits. Their lower
envelope has at most \(s-2\) changes of slope, since every
active line occupies an interval and tied minima require a
change of slope. There are \(s-1\) required ties, a contradiction.

We have exhibited regularity at some specialization, allowing
zero weights. Apply the full-rank criterion proved in Section 2
at degrees \(1,\ldots,s\). A maximal minor is a nonzero polynomial
in the weights, and its nonvanishing suffices everywhere.
The row condition passes to each ordered sublist. Multiply the
corresponding nonzero minors to obtain a single polynomial.
On the reciprocal box \(w_i=T/L_i\) its zero set pulls back,
after clearing denominators, to a polynomial null set in
\(L/T\in[1,2]^r\). Remove a finite union of open boxes of
arbitrarily small total volume covering this compact null set.
On the remaining compact set Theorem 1 works with one constant
for all sublists. The fraction of grid points in the removed
boxes has limsup at most their total volume. This proves the
density assertion.

The criterion in Theorem 1 has a real limitation. If the columns
are affinely dependent, some \(C\ne0\) has
\(\sum C_j=\sum C_j b_j=0\), so \(x=1\) solves (1) identically
and **all** the leading cumulants vanish. The collinear part of
Theorem 3 uses a different normalization for precisely this reason.

## 5. All triples and independent heights

For two columns the test at equal degrees always works. On
\(C_1+C_2=0\), the second form is \(C_1^2\sum_i w_i(b_{i1}-b_{i2})^2\).
For a noncollinear triple the first three forms are
\[
  \sum C_j,\qquad \sum_i w_i l_i^2,\qquad
  3\sum_j C_j\left(\sum_i b_{ij} w_i l_i\right)^2
            -\sum_i w_i^2 l_i^3,\quad l_i=\sum_j C_j b_{ij}.
\]
These follow by expanding (1) twice. The
[circumradius bound](SFC_TERNARY_COMMON_TRANSLATION_CUBIC_OBSTRUCTION.md#independent-offsets-and-the-cubic-obstruction)
excludes a common projective zero for every positive weight.
Indeed with vertices \((\sqrt{w_i}b_{ij})_i\), on the first
two equations write \((\sqrt{w_i} l_i)_i=\ell(e+if)\) for
orthonormal real \(e,f\) and \(\ell>0\). In the third equation
the two terms have respective moduli \(6\ell^3 R_*\) and at
most \(4\ell^3 R_*\), where \(R_*\) is the circumradius.
The argument uses integrality of **offsets**, with no integrality
needed for the positive weights. Theorem 1 applies.

For a collinear homogeneous triple use the
[divided difference estimate (4)](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md#3-exact-bases-and-a-dimension-free-estimate)
with a single degree group. In its notation
\(\epsilon^2\le6\max S_{jk}\) if \(\max S_{jk}<1/2\).
After invertible changes of coefficients and nonzero row
scalings, normalize the three new coefficients to maximum
modulus one. For \(\epsilon\le1/(128M)\), each row differs
from \(\mathbb E(A+B Z_m+C Z_m^2)^m\), \(Z_m\sim N(0,1/m)\),
by at most \(3^m C_{m,3}\epsilon\), where
\(C_{m,3}=256m\,3^m(3!\,2^3)^m\). By
[the quadratic Gaussian theorem](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md#3-quadratic-gaussian-moments)
these rational forms have no common projective zero.
Multiplication by \(m^m\) clears denominators and coefficient
moduli are at most \(3^m m^m(2m)^m\) by Gaussian pairings.
Apply (4) and enlarge the absolute constant in (3) to make the
error strictly smaller than the lower bound. This proves (3).
At fixed offsets \(\max S_{jk}=O(1/\min L_i)\), so (2) follows
on a fixed ray and throughout the box. In two variables, after
excluding this corner, the
[finite fiber argument](SFC_INDEPENDENT_COMMON_HEIGHT_DECISION.md#4-effective-search-in-two-independent-heights)
applies. On each of finitely many fibers with one bounded height,
the stripped forms are polynomial in the other height. Their
maximal minors from Section 2 either vanish identically or have
only finitely many common integer zeros, all decidable.

Finally, at unequal degrees with at most three terms there is
at most one repeated pair. On a fixed ray use the
[Gaussian comparison for degree pairs](SFC_HIGH_ORDER_VARIANCE_TEST.md#4-comparison-with-the-exact-translated-phase).
Its test passes at every start for at most one pair. Its row
error (10) is at most \(T^{-1/2}\exp(O(M\log(2M)))\). The
Gaussian forms there have rational covariance \(G/m\) with
fixed \(G\). A fixed common denominator of \(G\) raised to
\(m\), times \(m^m\), clears their denominators. Their remaining
coefficients are bounded by \(\exp(O(M\log(2M)))\) by pairings
and the fixed powers of \(m\). Thus (4) gives (2) here too.
This last argument improves the exponent of \(M\) to \(s\)
at **any** passing start of that single and doubled degree test.
Taking maxima over the finitely many sublists proves Theorem 3.

The translation requirements depend on the terminal order.
These bounds leave unrestricted Strong Factorial open, including
unbounded starts at one fixed translation.
