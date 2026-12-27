# Growing factorial windows with a collinear triple

For a fixed list of homogeneous offsets, the
[leading cumulant test](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md)
fails identically in the presence of an affine dependence. We treat
lists of arbitrary size with one such dependence. The first example
beyond triples is a line of three columns with a fourth column
separated from the line by one coordinate.

Write \(\Lambda(X^\alpha)=\prod_i\alpha_i!\). Let the distinct
offsets \(b_j\in\mathbb Z_{\ge0}^d\) have a common total degree.
For common nonnegative integer heights \(L_i\) the terms are
\(X^{L+b_j}\). A window is good on a list of size \(s\) if the forms
\[
  \Lambda\left(\left(\sum_j c_j X^{L+b_j}\right)^m\right),
                  \qquad n\le m\le M=n+s-1
\]
have no nonzero common complex vector. This implies the same over
every characteristic-zero field by embedding the finitely generated
coefficient field.

## 1. Statements

**Theorem 1 (successive removal down to a triple).** Suppose that
three offsets are collinear and that the other \(r\ge1\) offsets
can be removed one by one as follows. At each removal some row has
a common entry on all the surviving columns and a different entry
on the column removed. Entries on earlier removals are arbitrary.
There is a nonzero polynomial in the reciprocal directions such
that outside its zero set the following holds.

* On every fixed positive integral ray \(L=Ta\) with reciprocal
  direction \((1/a_i)_i\), all the windows with
  \[
                          \log T\ge D M^2                     \tag{1}
  \]
  are good. The constant may depend on the offsets and direction.
  The assertion holds simultaneously on all sublists using their
  own lengths. Thus the length is the actual term count.
* More generally one constant works for \(T/L_i\) ranging together
  over any compact subset of the positive orthant avoiding the
  exceptional set. For independent integers \(L_i\in[T,2T]\) the
  proportion working simultaneously on all sublists up to any
  prescribed terminal bound \(o(\sqrt{\log T})\) tends to one.

For example, take \(X^2,XY,Y^2\) and arbitrarily many \(X Z_j\)
with distinct new variables \(Z_j\), then multiply by a large
common monomial. The added terms can overlap with the original
triple and with one another. The
[integer grid bound](SFC_TRANSLATION_GRID_WINDOWS.md) gives a
larger range on a proportion tending to one of translations. The theorem does not require the
offsets to have the same unordered exponent profile.

There is also a test for individual directions without the row
condition. To state it, take the base of the triple as origin,
absorbing its offset \(b_0\) into the heights \(H=L+b_0\).
The resulting signed offsets have the form
\[
                  0,\ p v,\ q v,\ d_1,\ldots,d_r ,
\]
where \(v\) is a nonzero integer vector, \(p,q\) are distinct
nonzero integers, and \(d_j\) are integer vectors. Put \(k=r+1\),
so \(s=k+2\). Use positive weights \(w_i=T/H_i\). Write
\[
 \sigma^2=\sum_i w_i v_i^2,\quad X=v\cdot y/\sigma,\quad
 Q(y)=S+B\,b(X)+C\,c(X)+\sum_{j=1}^r V_j(e^{d_j\cdot y}-1).
                                                               \tag{2}
\]
Here \(b,c\) are the unique linear combinations of
\(e^{p\sigma X}-1,e^{q\sigma X}-1\) with
\(b(X)=X+O(X^3)\), \(c(X)=X^2/2+O(X^3)\). This is an invertible
coefficient change. All pairings below are bilinear.

Put \(I(y)=\sum_i(e^{y_i}-1-y_i)/w_i\). Let \(F(z)=\sum F_h z^h\)
be the value of \(zQ(y)-I(y)\) at its critical point in \(y\)
near \(0\), as a series in \(z\). The Hessian at \(z=0\) is
invertible, so the series is defined by a recursion. Its coefficients
are homogeneous of degree \(h\) in the phase coefficients.
We have \(F_1=S\) and the higher \(F_h\) are independent of \(S\).
Define \(P_h(V)\) similarly as the coefficients of the stationary
value on the **constraint** \(X=0\), with \(S=B=C=0\). The restricted
quadratic form from \(I\) is positive definite on the real constraint
space. This test uses just two finite systems.

1. The common zeros of \(F_2,\ldots,F_s\) have \(B=V=0\).
   The coefficient \(C\) is free there.
2. The common zeros of \(P_2,\ldots,P_k\) have \(V=0\).

**Theorem 2 (fixed weights).** For the full list in (2), (1)
suffices uniformly on compact sets of positive weights passing
both tests. No successive removal condition is needed for this
implication. The two tests persist in a neighborhood of each
passing weight. For deletions apply the appropriate test to the
smaller list.

The proof has two parts. At the affine dependence the vanishing
of every \(F_h\) hides a quadratic Gaussian. A change of one
coefficient makes the first surviving terms of the other directions
exactly the constrained stationary values. This leads to a rational
phase with one pole. We then prove the two tests for generic weights
by scaling the separating rows. The separation argument has to
exclude cancellation with a geometric sequence in addition to
testing the ordinary cumulants.

## 2. A coefficient estimate with one pole

**Lemma 1 (polynomial and one pole).** Fix \(k\ge1\), put \(s=k+2\),
and let
\[
   D(z)=1-\lambda z,\qquad
   A(z)=\sum_{h=1}^k A_h z^h+\frac{W z^{k+1}}{D(z)}.
\]
If the maximum modulus among \(\lambda,W,A_1,\ldots,A_k\)
lies between fixed positive constants, then at each \(n\ge1\)
\[
 \max_{n\le m<n+s}
 \left|m!m^{-m}[z^m]D(z)^{-1/2}\exp(mA(z))\right|
                       \ge \exp(-D_0 n^2) .                   \tag{3}
\]
Here \(D_0\) depends only on the indicated bounds and \(k\).

*Proof.* Use the [logarithmic inverse construction](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md)
with \(R(t)=t/(1+\lambda t/4)^2\) and
\(f(t)=R(t)e^{-A(R(t))}\). Indeed
\(tR'(t)/R(t)=\sqrt{1-\lambda R(t)}\) at zero. For
\(\lambda W\ne0\), the map \(z(1-A(z)/N)^N\) has at most
\(k+2\) critical values outside zero and infinity, by the
derivative count for a simple pole and growth at infinity at
most \(k\). Both critical values of \(R\) go to infinity for
large \(N\). When \(\lambda\ne0,W=0\), at most \(k\) values
come from the polynomial phase and at most one more from \(R\).
For \(\lambda=0\) the polynomial has degree at most \(k+1\).
In every case the rational approximations preserve
\(\{0,\infty\}\) as a forward invariant set.

We check the uniform analytic input of the
[quantitative inverse proof](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#2-a-lower-bound-on-a-disk).
There is a uniform disk at zero for
\(H_*(t)=\log(t/R(t))+A(R(t))\) and the normalized inverse,
by the same derivative bounds. For a truncation \(Q_*\) of the
logarithmic inverse before order \(n\), the function
\(J=Q_*(f)-H_*\) is bounded by \(\exp(O(n))\) on every fixed
larger disk or chain of disks below, by the Taylor coefficient
bounds on the uniform disk.

Near \(\lambda=0\), at the limiting parameters
\(1-tA'(t)\) is a nonconstant polynomial with a nonzero root.
Choose a disk centered at zero with this root in its interior
and no zeros of \(f'\) on its boundary. In a parameter neighborhood
\(f'\) still has a zero \(t_0\) there by Rouché, and the functions
are regular and bounded on twice that disk. At the zero,
\(J'(t_0)=-1/t_0\), giving the same obstruction by Cauchy's
estimate on an intermediate disk. Finitely many neighborhoods
suffice by compactness, leaving \(|\lambda|\) bounded below.
In that case \(u=\lambda t/4=\pm i\) gives the same \(R\)-value
at both ends, whereas \(2\log(1+u)\) differs by \(i\pi\).
The closed \(1/4\)-neighborhood of the imaginary segment in
\(u\) avoids \(1,-1\), so propagation on a fixed chain applies.

Thus the disk lower bound (4) of that proof holds uniformly.
Its [circle selection and fixed point argument](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#3-selecting-one-order-and-producing-attracting-points)
uses just this lower bound, uniform analyticity on the small disk
and the critical value count. It gives (3), absorbing the factorial
prefactor as there. This includes \(A=0,\lambda\ne0\).

## 3. Removing the singularity at the affine dependence

We prove the local estimate needed for Theorem 2. Use \(C=1\)
and write \(\|V\|=\max |V_j|\). Eliminate the variables other
than \(X\) by stationarity at fixed \(X\). The reduced expression
is
\[
      zS+zB b(X)+z c(X)+\Gamma(X,zV),                         \tag{4}
\]
where \(\Gamma(X,U)\) is the stationary value of
\(\sum U_j(e^{d_j\cdot y}-1)-I(y)\) with \(v\cdot y=\sigma X\).
This is analytic near zero. We have
\(\Gamma(0,zV)=\sum_{h\ge2}P_h(V)z^h\) and
\(\Gamma(X,0)=-X^2/2+O(X^3)\), by minimizing the positive
quadratic form subject to the linear constraint.

**Lemma 2 (local coefficient change).** There is a polynomial
\(B_*(V)\) with zero constant term such that, writing
\(\Delta=B-B_*(V)\), for every fixed \(h\ge2\) we have
\[
 \begin{split}
 F_h={}&{\bf1}_{h\le k}P_h(V)+O(\|V\|^{\min(h,k)+1})\\
       &+\Delta\,O(\|V\|^{\min(h,k)})
         +\Delta^2\left(\tfrac12+O(|\Delta|+\|V\|)\right).
 \end{split}                                                   \tag{5}
\]
The bounds hold locally uniformly in the positive weights,
with constants at most \(D_1^h\) on a fixed compact set.

*Proof.* Choose \(B_*\) successively in degrees \(1,\ldots,k\)
in \(V\). We require the degree \(j\) part of the stationary
\(X_*(z,V)\) at \(B=B_*\) to be a polynomial in \(z\) of
degree at most \(j-1\) for \(j\le k\). The constant part in
\(V\) is zero. In degree \(j\) the stationarity equation is
\[
                 (1-z)X_j=z B_j+N_j(z,V),
\]
where \(B_j\) is the new part of \(B_*\). The known polynomial
\(N_j\) has degree at most \(j\) in \(z\). Indeed the nonlinear
terms in \(z c'\) contain at least two factors of \(X\),
those in \(z B_*b'\) also use positive degree in \(B_*\),
and each explicit \(V\) in \(\Gamma_X\) comes with exactly
one \(z\). The term linear in \(X\) at \(V=0\) has already
been moved to the left. Hence \(B_j=-N_j(1,V)\) gives the
desired polynomial after division by \(1-z\). Evaluation at
one is applied to a polynomial, with no assertion of convergence
of a stationary branch there.

Substitute \(X_*\) in (4). Through degree \(j\le k\) in \(V\)
its degree in \(z\) is at most \(j\), apart from \(zS\), and
the term of degree \(j\) in \(z\) at that homogeneous degree
comes solely from \(\Gamma(0,zV)\). In fact each \(X\) lowers
the degree bound by one, \(z c(X)\) uses at least two such
factors, and \(z B_* b(X)\) uses at least one together with
positive degree in \(B_*\). The derivative in \(B\) at \(B_*\)
equals \(z b(X_*)\) by stationarity, of degree at most \(j\)
in \(z\) at degree \(j\) in \(V\). Finally at \(V=B=0\) the
second derivative is \(z^2/(1-z)\), since the first derivative
of the stationary \(X\) in \(B\) is \(z/(1-z)\). Taylor
expansion in \(\Delta\) gives (5). For all \(h>k\) the
vanishing orders use only the same finite Taylor calculation.
Cauchy estimates on a uniform small polydisk in \(z,V,\Delta\)
give the asserted exponential bounds by analyticity and compactness.

Under the second test, for \(\|V\|\le1\),
\(\max_{2\le h\le k}|P_h(V)|\ge c_0\|V\|^k\) by compactness
on the unit sphere. Consequently locally
\[
           \max_{2\le h\le k+1}|F_h|
                     \ge c_1(\|V\|^k+|\Delta|^2).              \tag{6}
\]
Indeed the row \(k+1\) gives control of \(|\Delta|^2\) up to
\(o(\|V\|^k+|\Delta|^2)\). For rows \(h\le k\) one must
account for their different degrees. Set \(l=\|V\|>0\) and
choose a row with \(|P_h(V)|\ge c_0 l^h\). Its first two
errors are \(o(l^h)\), so a failure of (6), which would force
\(|\Delta|^2=o(l^k)\), is impossible. The case \(l=0\) follows
directly. These estimates are uniform near any passing weight.
Together with compactness away from the affine dependence they
prove openness of the two tests.

## 4. Transfer at all relative scales

We prove Theorem 2. Write \(t=1/T,\ u=t/m\).
After stripping \(\prod_i(mH_i)!\), multiplying each coefficient
by \(H^{d_j}\) for its signed offset (likewise on the triple),
and using that every offset now sums to zero, the exact row is
\(\mathbb E Q(y)^m\). Here \(e^{y_i}\) are independent Gamma
variables of shape \(1+mH_i\) and rate \(mH_i\).
The sign of an offset creates no problem at large \(T\).
For an integer exponent \(l\) the individual moment is
\[
  \prod_{\nu=1}^l(1+\nu u w_i)\quad(l\ge0),\qquad
  \prod_{\nu=0}^{-l-1}(1-\nu u w_i)^{-1}\quad(l<0).
\]
These are rational functions regular at zero.

Normalize the maximum modulus in \((S,B,C,V)\) to one. For
\(h\le m\) write the cumulants of \(Q\) in the form
\[
  \frac{\kappa_h(Q)}{h!}
      = u^{h-1} F_h + u^h E_h + O(D_h u^{h+1}),\qquad
                  D_h=(D_* h)^{D_* h}.                         \tag{7}
\]
Here and below constants can be enlarged on the fixed compact
set. We justify the expansion for signed offsets. Define the formal
tilted functional
\(\langle U\rangle=\mathbb E(Ue^{zQ/u})/\mathbb E e^{zQ/u}\)
on Laurent polynomials in \(e^y\), using the rational moment
formula coefficientwise. The product recursion gives
\[
 \langle (e^{y_i}-1)U\rangle
   =u w_i\langle U+\partial_{y_i}U\rangle
           +z w_i\langle U\partial_{y_i} Q\rangle.
\]
At a fixed \(z\)-degree compute successively along a path from
exponent zero to any integer exponent vector, moving one unit at
a time. For a backwards step from \(a+e_i\) to \(a\), solve
for the coefficient at \(a\) by division by \(1+u w_i(1+a_i)\),
a unit at zero. The term multiplied by \(z\) uses only lower
degrees. Thus all coefficients are regular at \(u=0\), and
there they are evaluation at the unique stationary point
\(e^{y_i}=1+z w_i\partial_{y_i}Q\). Applying this to
\(\langle Q\rangle=u\partial_z\log\mathbb E e^{zQ/u}\)
gives \(F'(z)\) at \(u=0\), proving the leading assertion.
This is the [tilted recursion](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#3-from-gamma-cumulants-to-a-polynomial-exponential)
in logarithmic coordinates.

For products of at most \(h\) terms, all exponents are
\(O(h)\), so on \(|u|\le1/(D_3 h)\) all factors and inverse
factors in the individual moments have modulus at most two,
for a sufficiently large \(D_3\). Their count is \(O(h)\).
Expanding the cumulants by partitions costs at most \(h^h h!\)
times an exponential in \(h\), including coefficient norms.
Cauchy's estimate gives (7) on half that disk, as well as bounds
\(D_h\) on \(E_h\) and its first coefficient derivatives.
Since \(h\le m\), this requires only a fixed small upper bound
on \(t\). No analytic moment generating function is assumed.

At \(B=V=0,\ C=1\) we have
\[
                         E_h=1/(2h).                           \tag{8}
\]
Indeed after removing \(S\), \(Q=c(X)=X^2/2+O(X^3)\).
For a direct moment justification expand the Laurent polynomial
in \(e^y-1\). Its quadratic term is
\((\sum_i v_i(e^{y_i}-1)/\sigma)^2/2\). The coordinates
\((e^{y_i}-1)/\sqrt u\) converge in moments to independent
centered normals of variances \(w_i\), by their Gamma cumulants.
The higher Taylor terms are negligible after division by \(u\)
in every fixed moment. In detail the remainder is a finite sum
of products of at least three differences times Laurent monomials,
by clearing monomial denominators. Apply Hölder, using bounded
fixed negative moments from the product formula. Thus the
limiting law in moments is half the square of a standard normal,
whose log generating series is \(-\log(1-z)/2\). This proves
(8), also in degree one after removing \(S\).

Set
\[
  R=\max\left(t,\max_{1\le h\le s}
               (t^{h-1}|F_h|)^{1/h}\right),\qquad
  a=t/R,\qquad A_h=a^h F_h/t.
\]
Then \(0<a\le1,\ |A_h|\le1\) through \(s\). In the series
\(\log\mathbb E\exp(m z Q/R)\), the coefficient at \(z^h\),
\(h\le m\), is
\[
                  m A_h + a^h E_h + O(D_h t a^h).              \tag{9}
\]
The following two alternatives are uniform. Take
\(\eta=1/(10s^2)\).

**Small \(a\).** Suppose \(a\le t^\eta\). Then
\(\max_{h\le s}|A_h|=1\). For all \(h>s\),
\[
             |F_h|\le D_4^h\max_{j\le s}|F_j|.
\]
Away from the affine dependence this follows by the first
test and compactness, with analyticity of the stationary value.
Near it we may rotate the normalized coefficients to \(C=1\),
since that coordinate uniquely attains modulus one there.
Use (5) and (6). Hence \(|A_h|\le D_4^h a^{h-s}\) for \(h>s\).
The log series (9) is approximated by
\(m\sum_{h=1}^s A_h z^h\) with coefficient errors at most
\(m D_h O(t^\eta)\).

**Larger \(a\).** Suppose \(a>t^\eta\). Then
\(\max_{h\le s}|F_h|\le t^{1-s\eta}\).
By the first test and compactness we are near \(B=V=S=0\)
and take \(C=1\). From (6),
\[
                  |\Delta|^2+\|V\|^k=O(t^{1-s\eta}).
\]
For \(h\ge k+1\), (5) now gives
\[
                F_h=\Delta^2/2+O(D_4^h t^{1+\eta}).
\]
Indeed the error costs at most a constant times
\((|\Delta|^2+\|V\|^k)(|\Delta|+\|V\|)\), and
\((1-s\eta)(1+1/k)>1+\eta\) for \(k\ge2\).
Consequently (9) is approximated by
\[
   -\tfrac12\log(1-a z)
        +m\left(\sum_{h=1}^k A_h z^h+
                     \frac{W z^{k+1}}{1-a z}\right),\qquad
                W=\frac{a^{k+1}\Delta^2}{2t},                 \tag{10}
\]
again with errors at most \(m D_h O(t^\eta)\), by (8) and the
derivative bounds. Here \(W=A_{k+1}+O(t^\eta)\), and
\(aW=A_{k+2}+O(t^\eta)\). Thus \(a,W,A_1,\ldots,A_k\)
are bounded and their maximum modulus is at least \(1/2\) for
small \(t\). Either \(a=1\) or some \(|A_h|=1\) through \(s\).

Exponentiating either approximation and taking coefficient \(m\),
then multiplying by \(m!m^{-m}\), makes an error at most
\[
                        t^\eta\exp(O(M\log(2M))).
\]
Indeed in the exponential expansion each product has indices
summing to \(m\), with at most \(2^m\) ordered compositions and
at most \(m\) choices of a changed factor upon telescoping.
Products of the \(D_h\) are at most \((D_*m)^{D_*m}\).
The exact result is \(\mathbb E(Q/R)^m\).
In the first case apply the
[polynomial exponential lower bound](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#1-statements),
rescaling the variable if necessary. Explicitly take
\(b_*=\max_h(h!|A_h|)^{1/h}\ge1\) and replace \(z\) by
\(z/b_*\), which divides the target coefficient by \(b_*^m\).
In the second case use Lemma 1. In both cases the lower bound
at some row exceeds the error under (1) with a large enough
constant. This proves Theorem 2.

## 5. Choosing the separating weights

Relabel the separating rows as \(1,\ldots,r\) in order of removal.
They are distinct and \(v_i=0\) on them. After subtracting the base
of the triple, the array \(d_{ij}\) in these rows has
\(d_{ij}=0\) for \(i<j\), with \(d_{jj}=p_j\ne0\).
Use only these rows for the moment. For weights \(w_i^0>0\)
let \(U_h(Y)\) denote the coefficient at \(z^h\) of the stationary
value for the phase
\(\sum_j Y_j(e^{\sum_{i\le r}d_{ij}y_i}-1)\) on these \(r\)
rows with rate function \(I\) as in Section 1.

**Lemma 3 (separating rows).** There are positive weights \(w^0\)
for which both of the following properties hold.

* Any \(r\) forms among \(U_2,\ldots,U_{r+3}\) have no nonzero
  common complex zero.
* The equations \(U_h(Y)=Z\) for every \(2\le h\le r+3\)
  imply \(Y=0,\ Z=0\).

*Proof.* Take \(w_i^0=\epsilon^i\), with \(\epsilon>0\) small.
The [tree estimate for triangular rows](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#4-a-specialization-proving-regularity)
gives, for each of the finitely many indicated orders,
\[
 U_h(Y)=\sum_{j=1}^r \gamma_{h,j}Y_j^h\epsilon^{(h-1)j}
             +O(\epsilon^{1/h}D_h^*),\qquad
 D_h^*=\max_j |Y_j|^h\epsilon^{(h-1)j},                         \tag{11}
\]
\[
             \gamma_{h,j}=\frac{p_j^h}{h(h-1)}
                               \binom{p_jh-1}{h-2}.
\]
Indeed \(U_h\) is \(1/h\) times the order \(h-1\) coefficient
of the phase at the stationary point. For clarity, recursive
substitution of \(e^{y_i}=1+w_i^0 z\sum_j d_{ij}Y_j e^{d_j\cdot y}\)
gives trees with \(h\) column vertices and \(h-1\) row edges.
Each edge has row index at least both endpoint labels. The edges
with index at most \(i\) form a forest on the vertices of label
at most \(i\). With \(l\) such vertices they number at most
\((h-1)l/h\), with slack at least \(1/h\) for \(0<l<h\).
Summing over cuts gives the error in (11) unless all vertices
and edges have one label \(j\). The single row recursion
\(x=1+p_j w_j^0 zY_j x^{p_j}\) gives the displayed main
coefficient by Lagrange inversion.

For each nonzero integer \(p=p_j\), the \(\gamma_{h,j}\)
are positive and strictly log convex in \(h\ge2\). For \(p>0\)
they are
\[
           p^h\frac{(ph-1)!}{h!\,((p-1)h+1)!}.
\]
In the ratio of successive terms, apart from a positive constant,
the numerator has linear factors \(h+i/p\) for \(0\le i<p\).
For \(p>1\) match the first \(p-1\) with denominator factors
\(h+(i+2)/(p-1)\) and the last with \(h+1\). Each quotient
strictly increases, including the lone quotient for \(p=1\).
For \(p=-q<0\) the expression is
\[
           q^h\frac{((q+1)h-2)!}{h!\,(qh)!}.
\]
Match the numerator offsets \(i/(q+1)\), \(-1\le i\le q-2\),
with \((i+2)/q\), and the last offset \((q-1)/(q+1)\) with
one. Again every quotient increases.

Suppose the first property fails along \(\epsilon\downarrow0\).
Take the same \(r\) orders on a subsequence, normalize
\(\max_j |Y_j|=1\) and pass to limits
\(\lambda_j=\lim\log|Y_j|/\log\epsilon\) allowing positive
infinity for vanishing entries. Some limit is zero. At each
chosen order the lower envelope of the finite lines
\[
                       h\lambda_j+(h-1)j
\]
must have a tie by (11), since a unique leading term cannot
cancel. The intercepts are distinct. At most \(r-1\) changes
of slope are possible, a contradiction.

For the second property consider a sequence of nonzero solutions.
We can assume \(Z\ne0\) by the first property. Here normalization
of \(Y\) would change \(Z\) differently at each order. Instead,
put \(l_j=\log|Y_j|/\log\epsilon\), \(l_0=\log|Z|/\log\epsilon\).
These exponents are bounded as needed for taking limits. In
detail let \(l=\min_j l_j\). If \(l\) tends to either infinity
in absolute value along a subsequence, pass to limits of
\(l_j-l\in[0,\infty]\). At all but at most \(r-1\) orders a
unique term wins after this subtraction. At each such order
(11) forces \(l_0=h l+O(1)\). Two distinct such orders are
impossible. Thus \(l\) is bounded. The same unique term argument
then bounds \(l_0\) on a subsequence, and we take limits of
all exponents, discarding \(+\infty\).

Now the constant line for \(Z\) joins the envelope. If all
lines are different there are at most \(r\) ties, whereas all
\(r+2\) orders require ties. Therefore one column line coincides
with the constant line. After merging this pair there are at
most \(r-1\) corners, and at least three orders where the merged
line alone wins. At such orders
\[
            \gamma_{h,j}(Y_j\epsilon^j)^h
                        = Z\epsilon^j(1+o(1))
\]
for the same \(j\). Taking log moduli at those three indices
would place the corresponding three values of
\(\log\gamma_{h,j}\) on an affine line in the limit. Strict
log convexity excludes this. Both properties follow for all
sufficiently small \(\epsilon\).

## 6. Reinstating every other row

Keep a choice from Lemma 3. Give the separating rows weights
\(w_i^0/u\) with \(u>0\) small, and all other rows fixed positive
weights. In this section \(u\) is a weight parameter independent
of a moment order. The normalization \(\sigma\) in (2) is fixed.
Set \(V=uY\) in (2). The key point is that we can treat
overlap with the triple without treating the added monomials
as independent random variables.

Eliminate the separating coordinates first. If \(y'\) denotes
all other coordinates, the expression being made stationary,
apart from \(zS+zB b(X)+zC c(X)-I_{\rm other}(y')\), is
\[
     u\left(\sum_j zY_j
       (e^{d'_j\cdot y'} e^{\sum_{i\le r}d_{ij} y_i}-1)
                   -I_{\rm sep}(y_1,\ldots,y_r)\right),       \tag{12}
\]
where \(I_{\rm sep}\) uses \(w^0\) and \(d'_j\) is the
restriction to the other rows. The stationary value of the
parenthesis is analytic near \(zY=0,y'=0\). Its restriction
to \(y'=0\) has homogeneous parts \(U_h(Y) z^h\).
This gives a regular expression also at \(u=0\). The remaining
stationarity calculations are nonsingular at \(z=0\), including
the one with \(X\) fixed. The constrained coefficients for
\(V=uY\) therefore satisfy
\[
            P_h(uY)=u\,U_h(Y)+O(u^2\|Y\|^h),                 \tag{13}
\]
since their derivative in \(u\) at zero is just (12) without
the prefactor, evaluated at \(y'=0\). The notation suppresses
the dependence of \(P_h\) on the weights. By Lemma 3 the
second test holds for all sufficiently small \(u\).

Suppose the first test fails for \(u\downarrow0\), with
\(\max(|B|,|C|,\|V\|)=1\) and \((B,V)\ne0\).
Write \(l=\|Y\|\). For \(2\le h\le s\) let \(J_h(B,C)\)
denote the coefficient with \(V=0\). It is divisible by
\(B^2\), with
\[
                J_h(B,C)=B^2(C^{h-2}/2+O(|B|))
\]
for bounded \(C\), by the second derivative in Section 3 with
\(1-z\) replaced by \(1-Cz\). In particular \(J_2=B^2/2\).
By (12) the coefficients are analytic in \(u\) at zero and
polynomial in \(B,C,Y\), homogeneous of degree \(h\).
At order one in \(u\), the terms of degree \(h\) in \(Y\)
are exactly \(U_h(Y)\) by setting \(B=C=0\). Thus
\[
        F_h=J_h(B,C)+uU_h(Y)
             +O\big(u(1+l)^{h-1}+u^2(1+l)^h\big).              \tag{14}
\]

If \(l\to\infty\), the order two equation gives
\(|B|^2=O(u l^2)\). Divide (14) by \(u l^h\) at orders
\(3,\ldots,s\). A limit of \(Y/l\) annihilates all these
\(U_h\), impossible by Lemma 3.

If \(l\) tends to a finite positive limit, then \(B=O(\sqrt u)\)
and after rotating coefficients \(C=1\). The order one term
in \(u\) at \(B=0\) is exactly \(U_h(Y)\) even for \(C=1\),
because the other coordinates have stationary point zero for
every small \(z\) when only the quadratic contrast is present.
Divide by \(u\) and take a subsequence with \(B^2/u\) convergent.
The limiting \(U_h(Y)\) are all the same constant, contradicting
the second property of Lemma 3.

Finally let \(l\to0\). Again \(B\to0,\ C=1\) after rotation.
Apply Lemma 2 in \(Y\) to (12) after the first elimination,
so that \(\Delta=B-B_*(Y,u)\). At \(u=0\) the reduced expression
is independent of \(Y\), hence \(B_*(Y,0)=0\), and the terms
of orders zero and one in \(\Delta\) vanish there in every
\(F_h\), \(h\ge2\). Analyticity therefore gives an extra factor
\(u\) in **both** errors of these orders in (5). In detail,
the coefficient of each power of \(Y\) through degree \(k\)
obeys the polynomial cancellation of Lemma 2 for all small
\(u\), and each remaining Taylor coefficient vanishes at \(u=0\).
For \(h\le k\) the main term is (13), and for \(h=k+1\)
there is none. It follows at \(h=k+1\) that
\[
            |\Delta|^2=O(u l^{k+1}+u|\Delta|l^k)=o(u l^k)
\]
when \(l>0\). If \(l=0\), the second row already gives
\(B=0\). Choose \(2\le h\le k\) with
\(|U_h(Y)|\ge c l^h\) by Lemma 3. In this row the errors
\(O(u^2l^h+u l^{h+1}+u|\Delta|l^h+|\Delta|^2)\) are
\(o(u l^h)\), contradicting (13) and \(F_h=0\).
This exhausts the possibilities. Both tests thus hold on a
nonempty open set of positive weights by Section 3.

## 7. Directions and deletions

We explain why finding an open set here gives the algebraic
exception in Theorem 1. Both tests are polynomial tests after
clearing denominators. For the first use the original two
monomial coefficients on the line, so that \(B=0\) means their
linear combination with multipliers \(p,q\) is zero.
For the second use the linear constraint \(v\cdot y=0\).
The stationary recursions use rational functions of the weights,
with denominators nonzero on the positive orthant. Test failure
in finitely many affine charts, setting one of the forbidden
nonzero coordinates to one by homogeneity.

In each chart the equations have no solution over the algebraic
closure of the rational function field in the weights. Otherwise
the finitely many coordinates of a solution lie in a finite
extension. By a primitive element, express them as polynomials
in one algebraic generator over that field. Outside the zero
sets of finitely many denominators, specialize its monic
minimal polynomial and choose any complex root. The chart
equations persist because their reductions modulo the monic
polynomial vanish identically. This would give solutions in
the positive open set just constructed. The Nullstellensatz
now expresses one in the chart ideal over the rational function
field (the finite linear combination descends by linear
algebra). Clearing denominators supplies a nonzero polynomial
in the weights whose nonvanishing excludes that chart.
Multiplying over charts gives the claimed exception.

Every sublist retaining the triple inherits the removal
condition, or is the triple itself. With at most two of those
three columns the sublist admits successive removal down to
one column, using any distinguishing row for the final pair.
Apply [successive row separation](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#4-a-specialization-proving-regularity)
and the [quantitative height theorem](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#1-statements)
to these sublists and to the triple as appropriate. Multiply
the finitely many exceptional polynomials and take common
constants. Replacing \(T/L_i\) by \(T/(L_i+b_{0i})\) changes
the weights by \(O(1/T)\) on any compact positive set, so a
small compact enlargement still avoids the exceptions for
large \(T\). The density statement follows by covering the
polynomial zero set in the box of scaled heights by open boxes
of arbitrarily small total volume and applying the uniform
bound on the compact remainder.

This proves Theorem 1. The proof leaves open directions where
the two tests fail, higher affine dependencies in general,
and arbitrary starts at a fixed height.
