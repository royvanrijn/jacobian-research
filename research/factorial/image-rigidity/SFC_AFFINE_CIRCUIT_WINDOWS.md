# Translated factorial windows from a single affine circuit

Let \(\Lambda(X^\alpha)=\prod_i\alpha_i!\), and fix distinct
nonnegative integral offsets \(b_j\) of the same total degree.
At common heights \(L\in\mathbb Z_{\ge0}^d\), use the columns
\(L+b_j\). A good window on \(s\) columns means that the forms
\[
     \Lambda\left(\left(\sum_j c_j X^{L+b_j}\right)^m\right),
                     \qquad n\le m<n+s
\]
have no nonzero common complex vector. The conclusion extends to
every characteristic-zero field by embedding the finitely generated
coefficient field. When the length differs from \(s\) we specify it.

An affine circuit of dimension \(q\) is a minimally affinely
dependent set of \(q+2\) points spanning an affine \(q\)-plane.
We consider a circuit with \(q\ge2\), together with \(r\ge0\)
further columns, so \(s=q+r+2\). The circuit contributes \(q\)
quadratic directions, all of which must be considered together
at the affine dependence. We give a finite sufficient test for the
circuit itself that extends to arbitrarily many additional columns.
The [four-column calculation](SFC_FOUR_COLUMN_PROJECTIONS.md)
verifies the test unconditionally for planar circuits.

## 1. Statements

Subtract a circuit column from all offsets, absorbing it into the
common heights \(H=L+b_0\). Denote the signed offsets by \(d_j\),
including zero. Write \(w_i=T/H_i\) for positive weights. For
coefficient parameters \(a_j\) put
\[
 Q(y)=\sum_j a_j e^{d_j\cdot y},\qquad
 I(y)=\sum_i(e^{y_i}-1-y_i)/w_i .
\]
Let \(F(z)=\sum_{h\ge1}F_h z^h\) be the value of \(zQ-I\)
at its stationary point near \(y=0\). This is a power series
defined by the recursion
\(e^{y_i}=1+w_i z\partial_i Q\). The \(F_h\) are the
[leading cumulants](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md)
divided by \(h!\). Each is homogeneous of degree \(h\) in \(a\).
In particular \(F_1=\sum a_j\). Higher forms ignore the constant
term in the phase.

Choose real nonzero coefficients \(\rho\) of the affine relation
on the circuit, extended by zeros on the other columns. Put
\[
   J=\sum_j\rho_j d_j d_j^{\mathsf T},\quad
   W=\operatorname{diag}(w_i),\quad
   E=\operatorname{span}_{\mathbb R}
      \{W^{1/2}d_j:j\text{ on the circuit}\}.
\]
The restriction of \(W^{1/2}JW^{1/2}\) to \(E\) has \(q\)
nonzero eigenvalues \(\lambda_i\). Indeed in affine coordinates
the circuit is \(0,e_1,\ldots,e_q,p\). Scaling the relation
gives \(pp^{\mathsf T}-\operatorname{diag}(p)\), nonsingular
because every \(p_i\ne0\) and \(\sum p_i\ne1\). Passing to the
weighted span is an invertible congruence. We call the trace
polynomial \(\sum_i w_i J_{ii}\) nontrivial if some \(J_{ii}\ne0\).

The **circuit test** asks for one positive choice of weights with
distinct eigenvalues such that on the circuit alone
\[
      F_1=\cdots=F_{q+2}=0\quad\Longrightarrow\quad
                                     a\in\mathbb C\rho .        \tag{1}
\]
It involves no starting order. The simultaneous vanishing test is independent of the chosen base
by the [formal shift calculation](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#4-a-specialization-proving-regularity).

**Theorem 1 (adjoining columns to a circuit).** Assume (1),
distinct eigenvalues at the witness, and a nontrivial trace
polynomial. Suppose that the \(r\) additional columns can be
removed successively, each time using a row constant on all
survivors and different on the removed column. For every fixed
positive start \(n\), outside a proper algebraic set in the
reciprocal direction \(1/a_i\), the length \(s\) window is
good on \(L=Ta\) for all sufficiently large integers \(T\),
where \(a\) is a positive integral vector. For the full list,
the same holds uniformly on compact sets of positive \(T/L_i\)
avoiding the exceptional set. The exceptional set can depend
on \(n\).

If every proper circuit sublist passes the ordinary leading
cumulant test at some positive weights, every sublist has the
same conclusion with its actual length. In particular for
independently chosen heights in arbitrary \(N\)-element sets
of nonnegative integers a proportion tending to one works
simultaneously through any terminal bound \(o(N^{1/(s+1)})\).
The full-list grid assertion alone needs no sublist hypothesis.

**Theorem 2 (one extra order for a planar circuit).** For \(q=2\)
assume the circuit test with distinct eigenvalues and the same
successive removal condition. The trace polynomial may vanish
identically. Outside one proper algebraic set independent of
the start, length \(s+1\) works whenever
\[
                     \log T\ge D M^2,\qquad M=n+s .            \tag{2}
\]
The constant may depend on the fixed positive ray and the offsets,
or on a compact set of reciprocal directions avoiding the exception.
All sublists may be included with their own sizes plus one.

An order-dependent exception in Theorem 1 means that the result
does not by itself give a fixed integral ray passing all of these
tests. The extra order in Theorem 2 is a genuine loss relative to
Strong Factorial. Neither result removes the large-height hypothesis.

## 2. Conditions at fixed weights

Use coordinates \(y=W^{1/2}x\), so the rate function has
quadratic part \(x\cdot x/2\). Write \(X\) for the \(q\)
orthonormal coordinates on \(E\) diagonalizing the circuit
Hessian. Circuit terms depend only on \(X\). Make an invertible
coefficient change to write
\[
 Q=S+B\cdot b(X)+C c(X)
          +\sum_{j=1}^r V_j(e^{d_j\cdot y}-1),                 \tag{3}
\]
where the last sum uses the additional columns, \(b(X)=X+O(|X|^2)\),
and \(c\) is the relation phase with expansion
\(\sum_i\lambda_i X_i^2/2+O(|X|^3)\).
This is possible since the circuit gradients span \(E\)
and their only dependence after removing the constant is the
one defining \(c\). All pairings are bilinear. Use maximum norms
for coefficient bounds.

Put \(k=r+1\). Define \(P_h(V)\) by the same stationary calculation
on the constraint \(X=0\), with just the last sum in (3).
The following conditions will be used at positive weights.

* The eigenvalues are distinct.
* For the full list the common zeros of \(F_2,\ldots,F_s\)
  satisfy \(B=V=0\).
* \(P_2=\cdots=P_k=0\) implies \(V=0\). This is empty for \(r=0\).

A further test at start \(n\) uses the coefficients
\[
 \begin{split}
 D(z)&=\prod_{i=1}^q(1-\lambda_i u z),\\
 A(z)&=\sum_{h=1}^k A_h z^h+
                   \frac{z^{k+1}\sum_{j=0}^{q-1}N_j z^j}{D(z)},\\
 G_m&=m!m^{-m}[z^m]D(z)^{-1/2}\exp(mA(z)).                    \tag{4}
 \end{split}
\]
The square root equals one at the origin. Require the \(s\)
forms \(G_n,\ldots,G_{n+s-1}\) to have no common nonzero vector
in \(u,(A_h),(N_j)\). The variables have respective weights
\(1,h,k+1+j\), so \(G_m\) is weighted homogeneous of degree \(m\).

**Proposition 3 (transfer at fixed weights).** The three stationary
conditions and the test (4) suffice at a prescribed start for all
sufficiently large heights. These conditions persist locally and
the conclusion is uniform on compact sets passing them. When
\(q=2\), the three stationary conditions alone suffice for the
longer windows (2).

## 3. Simultaneous cancellation at the eigenvalues

Eliminate the remaining coordinates at fixed \(X\) by stationarity,
leaving
\[
          zS+zB\cdot b(X)+zC c(X)+\Gamma(X,zV).                \tag{5}
\]
Here \(\Gamma(X,0)=-X\cdot X/2+O(|X|^3)\) and
\(\Gamma(0,zV)=\sum_{h\ge2}P_h(V)z^h\).
These reductions are analytic near zero by the invertible
restricted quadratic form. All estimates below are locally uniform
for distinct nonzero eigenvalues, using local orthonormal frames.

Near the relation take \(C=1\). There is a polynomial
\(B_*(V)\) of degree at most \(k\) with zero constant term such
that for \(\Delta=B-B_*(V)\), \(l=\|V\|,\ d=\|\Delta\|\),
\[
 \begin{split}
 F_h={}&{\bf1}_{h\le k}P_h(V)+O(l^{\min(h,k)+1})
          +O(d\,l^{\min(h,k)})\\
       &+\tfrac12\sum_i\lambda_i^{h-2}\Delta_i^2
                                    +O(d^2(l+d)),\quad h\ge2. \tag{6}
 \end{split}
\]
Constants can be bounded by \(K^h\) for fixed \(K\).
To prove this choose the homogeneous parts \(B_j\) of \(B_*\)
inductively. The degree \(j\) part of each stationary coordinate
has equation
\[
          (1-\lambda_i z)X_{i,j}=zB_{i,j}+R_{i,j}(z,V).
\]
If all lower coordinate parts of degree \(a\) in \(V\)
have degree at most \(a-1\) in \(z\), the known numerator
\(R_{i,j}\) has degree at most \(j\) in \(z\). Terms from
\(\Gamma_X\) use \(zV\), nonlinear terms from \(zc'\) have
at least two coordinate factors, and those from the derivative
of \(zB_*\cdot b\) other than \(zB_j\) contain lower parts of
\(B_*\) and at least one coordinate. Take
\(B_{i,j}=-\lambda_i R_{i,j}(1/\lambda_i,V)\). This gives
the inductive bound by polynomial division. Each coordinate has
its own free numerator, so the choices are simultaneous.

Substitution into (5) now leaves at degree \(j\) in \(V\),
through \(j=k\), only \(\Gamma(0,zV)\) contributing to degree
\(j\) in \(z\), and no higher powers of \(z\). This follows
since every \(X\) loses one degree, \(c\) starts in degree two
and \(B_*\) has no constant. The derivative in \(B\) at \(B_*\)
equals \(z b(X)\), with \(z\)-degree at most \(j\) at degree
\(j\) in \(V\). At \(V=B=0\) its derivative in \(B\) is diagonal
with entries \(z^2/(1-\lambda_i z)\). Taylor expansion proves
(6), with the exponential bound by Cauchy estimates on a fixed
small polydisk. This is the several-coordinate version of the
[line calculation](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#3-removing-the-singularity-at-the-affine-dependence).

Under the third stationary condition, locally
\[
            \max_{2\le h\le k+q}|F_h|\ge c_0(l^k+d^2).          \tag{7}
\]
Indeed a sequence violating this bound would give
\(d^2=o(l^k+d^2)\) using \(h=k+1,\ldots,k+q\) in (6).
The matrix \((\lambda_i^{h-2})\) in these rows is invertible
by the Vandermonde determinant. If \(l>0\), some \(h\) from
2 to \(k\) has \(|P_h(V)|\ge c_1 l^h\) by compactness, which
contradicts (6). When \(l=0\) the first conclusion suffices.
This proves (7), also for \(r=0\). It proves openness of the
second condition near the relation. Away from the relation
openness follows from compactness, as for the other tests.

## 4. Exact factorial comparison

Use the [signed Gamma expansion (7)](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#4-transfer-at-all-relative-scales)
with \(t=1/T\). Only the Laurent monomial representation and the
normalized rate function enter its proof. Explicitly one strips
the factorials at \(mH\) and absorbs \(H^{d_j}\) into the
coefficients. The powers of \(m\) cancel by equal total degrees.
For independent \(e^{y_i}\) of shape \(1+mH_i\) and rate \(mH_i\)
the resulting row is \(\mathbb E Q(y)^m\). Uniformly for \(h\le m\),
\[
   \frac{\kappa_h(Q)}{h!}
       =(t/m)^{h-1} F_h+(t/m)^h E_h+
            O\left((K h)^{K h}(t/m)^{h+1}\right).
\]
Indeed the tilted recursion only uses the stationary equations
\(e^{y_i}=1+w_i z\partial_i Q\), and its coefficient bounds apply
to the fixed list of signed offsets. The \(E_h\) and their first
coefficient derivatives are bounded by \((Kh)^{Kh}\).
At \(B=V=0,C=1\),
\[
                      E_h=\frac{\sum_i\lambda_i^h}{2h}.         \tag{8}
\]
Subtract the constant and divide the phase by \(t/m\).
The quadratic part converges in moments to
\(\sum_i\lambda_i Z_i^2/2\) with independent standard normals.
Higher terms vanish in each fixed moment by the signed moment
bounds in the cited expansion. The log generating function
of the limit is \(-\sum_i\log(1-\lambda_i z)/2\), giving (8).

Normalize \(\max(|S|,\|B\|,|C|,\|V\|)=1\) and put
\[
 R=\max(t,\max_{h\le s}(t^{h-1}|F_h|)^{1/h}),\quad
 u=t/R,\qquad A_h=u^h F_h/t.
\]
Then \(|A_h|\le1\) for \(h\le s\). In the formal logarithm
of \(\mathbb E\exp(mzQ/R)\) the coefficient at degree \(h\le m\)
is
\[
                      mA_h+u^h E_h+O((Kh)^{Kh}t).              \tag{9}
\]
Let \(\eta=1/(10s^2)\). If \(u\le t^\eta\), some \(|A_h|=1\)
through \(s\). For \(h>s\) we have
\(|F_h|\le K^h\max_{j\le s}|F_j|\), by (6)–(7) near the
relation and compactness elsewhere. Near it \(C\) has modulus
one and we may rotate the coefficients to \(C=1\).
Thus the log series is approximated by
\(m\sum_{h=1}^s A_h z^h\), with errors per coefficient bounded
by \(m(Kh)^{Kh}t^\eta\), enlarging \(K\).

If \(u>t^\eta\), all the first \(s\) forms \(F_h\) are
\(O(t^{1-s\eta})\). By compactness we are near the relation,
take \(C=1\) and have \(l^k+d^2=O(t^{1-s\eta})\) by (7).
For \(h\ge k+1\) equation (6) gives
\[
 A_h=\frac{u^h}{2t}\sum_i\lambda_i^{h-2}\Delta_i^2
                           +O(K^h t^\eta),
\]
since \((1-s\eta)(1+1/\max(2,k))>1+\eta\).
The first term obeys the order \(q\) recurrence with denominator
\(D(z)\) from (4). To avoid separate bounds on its amplitudes,
choose the numerator \(\sum N_j z^j\) as the truncation before
degree \(q\) of
\[
                   D(z)\sum_{j=0}^{q-1}A_{k+1+j}z^j .
\]
This matches the first \(q\) tail coefficients exactly. Every
later coefficient of \(A(z)\) in (4) differs from \(A_h\)
by \(O(K^h t^\eta)\), by the geometric series of \(1/D(z)\).
The parameters of (4) are bounded and their maximum modulus
is bounded away from zero. Indeed either \(u=1\) or some
\(|A_h|=1\) through \(s=k+q+1\), and the approximation holds
also at this last index. By (8)–(9) the log series now differs
from \(mA(z)-\log D(z)/2\) within the same error bound
\(m(Kh)^{Kh}t^\eta\).

Exponentiation and extraction of degree \(m\), including the
factor \(m!m^{-m}\), cost a total error at most
\(t^\eta\exp(O(M\log(2M)))\), where \(M\) is the last order.
Indeed products of the bounds over an ordered composition of
\(m\) cost at most \(m^m(Km)^{Km}\), with at most \(2^m\)
compositions and \(m\) choices for a changed factor.
The exact coefficient is \(\mathbb E(Q/R)^m\). In the small
\(u\) case the [polynomial exponential estimate](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#1-statements)
gives a lower bound \(\exp(-O(M^2))\) somewhere in the first
\(s\) rows. To use its normalization divide \(z\) by
\(\max_{h\le s}(h!|A_h|)^{1/h}\ge1\). In the other case
use the strictly positive minimum of the maximum modulus in
(4) on the compact parameter annulus at the fixed window.
This proves the first assertion of Proposition 3.

## 5. The spectral equations

For fixed \(n\), condition (4) is algebraic nonvanishing in the
coefficients of the characteristic polynomial. Replace each
weighted variable by an independent variable raised to its
weight. The forms then become ordinary homogeneous polynomials
of degrees \(m\). Every input has such roots over \(\mathbb C\).
The full-rank criterion in the
[Macaulay degree proof](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#2-a-lower-bound-on-a-system-of-forms)
detects absence of a common projective zero by a nonzero minor.
The coefficients of \(D\) are polynomial in the weights since
\(W^{1/2}JW^{1/2}\) has the same characteristic polynomial
as \(WJ\).

When some \(J_{ii}\ne0\), specialize all weights except \(w_i\)
to zero and set \(w_i=1\). This substitution is just in the
polynomial test. Now \(D=1-J_{ii}u z\), and (4) has no common
nonzero zero by the
[one-pole estimate](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#2-a-coefficient-estimate-with-one-pole)
with polynomial degree parameter \(k+q-1\). Indeed the numerator
of \(A\) over \(D\) has degree at most \(k+q\) and vanishes at
the origin. It can be written uniquely in the cited form by
matching Taylor coefficients through \(k+q-1\) and using one
last numerator coefficient. If this representation and \(J_{ii}u\)
are all zero then every original parameter is zero as well.
The required length is \((k+q-1)+2=s\). Thus (4) passes for
generic positive weights at this start.

For \(q=2\) take instead distinct nonzero real \(\lambda_1,\lambda_2\)
and use \(s+1=k+4\) orders. We claim the lower bound
\(\exp(-O(M^2))\) for the maximum in (4), uniformly when
the maximum parameter modulus is bounded above and separated
from zero and the eigenvalues range over a compact set of
distinct nonzero pairs. Write \(\alpha=u\lambda_1,\ \beta=u\lambda_2\).
Use the rational function
\[
 R(t)=\frac{t}{1+(\alpha+\beta)t/2+(\alpha-\beta)^2t^2/16},
       \qquad f(t)=R(t)e^{-A(R(t))}.
\]
It satisfies \(tR'/R=\sqrt{D(R)}\) at zero, so the residue
in [logarithmic inverse rigidity](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md#1-contact-from-a-gap)
gives the coefficient in (4) before scaling. For \(u\ne0\)
the map \(R\) has critical values \(1/\alpha,1/\beta\) and
sends infinity to zero. The rational phase \(A\) has at most
simple poles there and growth of degree at most \(k\) at
infinity. If \(j\) poles remain, the external approximants
\(z(1-A(z)/N)^N\) have at most \(k+2j\) critical values outside
zero and infinity by the
[rational derivative count](SFC_LOGARITHMIC_INVERSE_RIGIDITY.md#2-rational-phases).
At most \(2-j\) more come from \(R\), since each pole maps
to infinity. The sum is at most \(k+4\). For \(u=0\) the
phase is a nonzero polynomial of degree at most \(k+2\).
All approximants preserve the exceptional pair as a set in
the forward direction for large \(N\).

Here are the additional details for uniformity in the
[quantitative inverse argument](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#2-a-lower-bound-on-a-disk).
The inverse germs are uniform on a small disk by compactness
and \(f'(0)=1\). Write \(H_*(t)=\log(t/R(t))+A(R(t))\).
For \(u=0\), a nonzero root of \(1-tA'(t)\) gives a critical
point of \(f\) persisting inside a fixed larger disk for nearby
parameters, by Rouché. Choose the disk with no boundary zeros
and shrink the parameter neighborhood to keep \(H_*,f\) regular
on twice the disk. At the critical point the derivative of
\(Q(f)-H_*\) equals \(-1/t\) for every polynomial \(Q\).
For each \(u\ne0\) choose a nonzero finite regular value of \(R\)
away from the two possible poles of \(A\). Its two distinct
finite preimages are nonzero and persist locally. Connect zero
to them by fixed paths avoiding the poles of \(R\) and the
preimages of the possible poles of \(A\). Along the paths
continue the logarithm from zero. The two values of \(H_*\)
differ since the exponential of their difference is the ratio
of the preimages, which differs from one. The two values of
\(f\) agree. Small chains of disks along the paths still work
on a neighborhood of the parameters, with the two values of
\(H_*\) separated uniformly. These obstructions give the disk
lower bound of the cited argument by three-circle propagation,
using finitely many neighborhoods. Its circle selection then
applies with the critical value count just proved. The prefactor
\(m!m^{-m}\) is absorbed into the bound. Comparing with the
error in Section 4 proves the second assertion of Proposition 3.

## 6. Choosing the weights on the additional rows

It remains to pass from the circuit test to the three stationary
conditions. We may suppose \(r>0\). The \(r\) separating rows
are distinct, all circuit offsets vanish on them, and on the
other columns their matrix in removal order is lower triangular
with nonzero integral diagonal. Use these rows alone with
weights \(w_i^0=\epsilon^i\) for \(1\le i\le r\). Let \(U_h(Y)\)
be their degree \(h\) stationary form on the additional columns
with coefficient vector \(Y\), ignoring the constant term.

We need the following two properties of \(w^0\) and the circuit
eigenvalues.

1. Any \(r\) forms among \(U_2,\ldots,U_s\) have no nonzero
   common zero.
2. There is no \(Y\ne0\) such that the sequence of values
   \(U_h(Y)\), \(2\le h\le s\), satisfies the order \(q\)
   linear recurrence with characteristic polynomial
   \(\prod_i(x-\lambda_i)\).

For the first property the [triangular tree estimate](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#5-choosing-the-separating-weights)
applies to any fixed finite range of \(h\). In the notation
of that estimate
\[
   U_h(Y)=\sum_{j=1}^r\gamma_{h,j}Y_j^h\epsilon^{(h-1)j}
         +O(\epsilon^{1/h}\max_j |Y_j|^h\epsilon^{(h-1)j}),     \tag{10}
\]
where the \(\gamma_{h,j}>0\) are strictly log convex in \(h\).
For normalized \(Y\) on a sequence \(\epsilon\downarrow0\)
pass to limiting exponents
\(l_j=\lim\log|Y_j|/\log\epsilon\), allowing infinity.
At all but at most \(r-1\) of the orders a unique finite line
\(h l_j+(h-1)j\) is least. There (10) has a single dominant
term. This proves property 1 for small \(\epsilon\).

Before choosing \(\epsilon\), choose the weights outside the
separating rows. Write \(P(x)=\prod_i(x-\lambda_i)=\sum_{b=0}^q p_b x^b\).
For each column \(j\) and each pair of successive possible
starting indices \(h,h+1\) for the recurrence in property 2,
require that
\[
           \sum_{b=0}^q p_b\gamma_{h+b,j} x^b,\qquad
           \sum_{b=0}^q p_b\gamma_{h+1+b,j} x^b                \tag{11}
\]
have no common root. This is a finite collection of polynomial
nonvanishing conditions on the circuit weights. We show that
each holds generically, including for identically zero trace.

Restrict to \(q\) coordinate rows giving an invertible projection
of the circuit span, setting the other weights to zero. The
corresponding principal block of \(J\) is real symmetric and
nonsingular, since it is an invertible congruence of the circuit
matrix. We prove (11) for some positive diagonal scaling of any
such matrix by induction on its size, keeping the same positive
strictly log convex sequence \(\gamma_{h,j}\). A nonzero
diagonal entry gives a leading block \(A\) of size \(b_0=1\).
Otherwise take a nonzero off-diagonal entry and the corresponding
two by two block \(A\) with zero diagonal, \(b_0=2\). Permute
coordinates accordingly. If there are no other coordinates,
the characteristic polynomial of \(A\) has just its leading
and constant terms. A common root in (11) would equate
\(\gamma_{h,j}/\gamma_{h+b_0,j}\) and
\(\gamma_{h+1,j}/\gamma_{h+1+b_0,j}\), impossible.

Otherwise the Schur complement of \(A\) is nonsingular.
Choose the diagonal scaling on its coordinates by induction
so its scaled characteristic polynomial satisfies (11).
Use unit weights on \(A\) and multiply the chosen remaining
weights by \(\delta>0\). The scaled matrix has blocks
\(A,\sqrt\delta B,\sqrt\delta B^{\mathsf T},\delta C\),
and the scaled Schur complement before the last multiplication
is \(S=C-B^{\mathsf T}A^{-1}B\).
Its full characteristic polynomial \(P_\delta\) satisfies
coefficientwise
\[
 \begin{split}
 P_\delta(x)&\longrightarrow x^{q-b_0}\det(xI-A),\\
 \delta^{-(q-b_0)}P_\delta(\delta x)
       &\longrightarrow \det(-A)\det(xI-S).
 \end{split}
\]
The second limit follows by block elimination at fixed \(x\)
and polynomial interpolation. Any common roots of (11) as
\(\delta\downarrow0\) are bounded by the fixed leading
coefficient and bounded other coefficients. A nonzero limit
is excluded by the leading block argument with the sequence
shifted by \(q-b_0\). A limit zero with \(x/\delta\) bounded
is excluded by the Schur complement limit. For \(x\to0\)
and \(|x|/\delta\to\infty\), divide by \(x^{q-b_0}\).
All lower terms tend to zero by the second coefficient limit,
all higher ones by the first, and the term of degree \(q-b_0\)
has a nonzero limit. This proves the claim without requiring
uniformity as an eigenvalue approaches zero.

Thus each resultant in (11) is a nonzero polynomial. The
circuit test with distinct eigenvalues holds on a nonempty
open set by (7) for \(r=0\) and compactness away from the
relation. Choose fixed positive weights there avoiding all
these resultant zero sets. We now prove property 2 of the
separating weights. Suppose to the contrary that there are
nonzero witnesses along \(\epsilon\downarrow0\).
The largest modulus of the \(U_h\) is nonzero by property 1.
Normalize the sequence by that modulus and pass to a limit.
The nonzero limit satisfies the same recurrence, so it
cannot have \(q\) consecutive zeros, since \(p_0p_q\ne0\).

For detail on the size of \(Y\), write \(l_j=\log|Y_j|/\log\epsilon\)
and \(l=\min_j l_j\). After passing to limits of \(l_j-l\)
there are at least \(q+2\) indices with a unique dominant
column in (10). If \(l\to+\infty\), use one such index among
the first \(r\) orders, which exists by the bound on ties.
At this index the exponent of \(|U_h|\) is \(hl+O(1)\),
whereas at all later indices the modulus is bounded above by
a constant times \(\epsilon^{h' l}\), \(h'>h\). This forces
\(q\) final zeros in the normalized limit. For \(l\to-\infty\)
use a unique index among the last \(r\) orders and obtain \(q\)
initial zeros. Thus \(l\) is bounded.

Now take limits of the original exponents and of the exponent
\(e\) of the largest sequence modulus, finite by the unique
indices and (10). Let \(\phi\) be the lower envelope of the
finite lines \(h l_j+(h-1)j\) using limiting exponents. Each
unique index has \(\phi(h)\ge e\). The indices where
\(\phi(h)>e\) form an interval by concavity, all zero in the
normalized limit, so there are at most \(q-1\) of them.
At least three unique indices therefore have \(\phi(h)=e\).
A concave function taking one value at three points is constant
between the outer two and cannot be larger anywhere. Consequently
all the unique indices have level \(e\), and a single column
line wins throughout the interval from the first to the last.
Indeed the intercepts are distinct and a different line cannot
touch the interior of a constant segment from above.
This gives at least \(q+2\) consecutive unique orders.

Apply the recurrence at two successive starting indices in
this segment and divide out the respective first monomial
\(Y_j^h\epsilon^{(h-1)j}\) and its successor. Equation (10)
gives the two polynomials (11) at \(x=Y_j\epsilon^j\), with
relative errors \(o(1)\) on each nonzero coefficient. The
nonzero leading and constant coefficients keep \(x\) bounded
and away from zero. A limiting common root contradicts (11).
This proves both properties for a sufficiently small fixed
\(\epsilon\).

## 7. Restoring the additional columns

Give the separating rows weights \(w_i^0/\delta\) for small
\(\delta>0\), keeping the circuit weights just chosen. The
eigenvalues and the circuit coordinates in (3) are unchanged.
Put \(V=\delta Y\). As in
[the one-direction rescaling](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#6-reinstating-every-other-row),
eliminate the separating coordinates first. In the action they
occur only in
\[
 \delta\left(\sum_j zY_j
   (e^{d'_j\cdot y'}e^{\sum_{i\le r}d_{ij}y_i}-1)
                            -I_{\rm sep}(y_1,\ldots,y_r)\right).
\]
Here primes refer to other rows and \(I_{\rm sep}\) uses
the weights \(w^0\). The stationary value of the parenthesis
is analytic near \(y'=0,zY=0\), with homogeneous parts
\(U_h(Y)z^h\) at \(y'=0\). All further stationary calculations
are regular at \(\delta=0\), as are the polynomial choices
in Section 3 with variable \(Y\). The constrained values have
\[
        P_h(\delta Y)=\delta U_h(Y)+O(\delta^2\|Y\|^h)          \tag{12}
\]
by differentiation in \(\delta\) at the stationary point
\(y'=0\). This proves the third condition by property 1.

Suppose the second condition fails for \(\delta\downarrow0\),
normalizing \(\max(\|B\|,|C|,\|V\|)=1\) with \((B,V)\ne0\).
Write \(l=\|Y\|\) in this section and let \(J_h^0(B,C)\)
denote the stationary forms of the circuit alone. By (6)
on the circuit and homogeneity for \(h\ge2\),
\[
 J_h^0=\tfrac12\sum_i(C\lambda_i)^{h-2}B_i^2+O(\|B\|^3),
 \qquad
 \max_{2\le h\le q+2}|J_h^0|\ge c\|B\|^2
       \quad\text{if }\max(\|B\|,|C|)=1.
\]
The lower bound uses the circuit test off the axis and (7)
near it. The full coefficients satisfy
\[
 F_h=J_h^0+\delta U_h(Y)
         +O(\delta(1+l)^{h-1}+\delta^2(1+l)^h).                \tag{13}
\]
Indeed they are polynomial of degree \(h\) in \(B,C,Y\)
with analytic dependence on \(\delta\). At first order in
\(\delta\) the pure \(Y\) part follows by setting \(B=C=0\).

If \(l\to\infty\), divide (13) at \(h=s\) by \(\delta l^s\)
and similarly at the preceding orders as needed. More explicitly,
if \(\delta l^{q+2}\) stays bounded below, the bounded \(J_h^0\)
are negligible after division by \(\delta l^h\) for all
\(h\ge q+3\). If \(\delta l^{q+2}\to0\), then \(V\to0\)
and (13) gives \(\|B\|^2=O(\delta l^{q+2})\) by the lower
bound just proved. Again \(J_h^0=O(\|B\|^2)\) is negligible
in those higher rows. Either subsequence forces a limit of
\(Y/l\) annihilating the last \(r\) forms \(U_h\), impossible.

If \(l\) tends to a finite positive limit, (13) gives
\(\|B\|^2=O(\delta)\) and we can rotate to \(C=1\).
The first derivative in \(\delta\) at \(B=0\) gives exactly
\(U_h(Y)\), even for \(C=1\), because the unperturbed
stationary point is then zero for all small \(z\).
Divide by \(\delta\) and take limits of \(B_i^2/\delta\)
on a subsequence. The limiting \(U_h\) are a combination
of \(\lambda_i^{h-2}\), contrary to property 2.

Finally if \(l\to0\), again \(B\to0,C=1\) after rotation.
In (6) with variable \(Y\), the two errors of orders zero
and one in \(\Delta\) acquire an extra factor \(\delta\).
Indeed the reduced expression is independent of \(Y\) at
\(\delta=0\), the adjustment polynomial there is zero, and
the Taylor cancellations giving those errors hold analytically
for all small \(\delta\). At \(h=k+1,\ldots,k+q\) the
Vandermonde inversion gives
\[
              d^2=O(\delta l^{k+1}+\delta d l^k)
                        =o(\delta l^k)
\]
for \(l>0\), absorbing the \(O(d^2(l+d))\) errors.
At \(l=0\) the original circuit test suffices. Choose
\(2\le h\le k\) with \(|U_h(Y)|\ge c l^h\) by property 1.
At this row (12) and (6) leave errors of size at most
\(O(\delta^2 l^h+\delta l^{h+1}+\delta d l^h+d^2)\),
too small to cancel. This proves all three stationary conditions.

## 8. From open sets to the asserted windows

The three stationary conditions hold off a proper algebraic set.
For clarity, the conditions on the \(F_h\) use the original
coefficient coordinates and require the solution to lie on the
given relation line after imposing \(F_1=0\). Test failure in
charts setting one of the linear coordinates vanishing on that
line to one. The constraint for \(P_h\) is \(d_j\cdot y=0\)
for all circuit offsets. All equations are rational in the
weights in these descriptions, with denominators nonzero on
the positive orthant. The [chart specialization argument](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#7-directions-and-deletions)
applies. A solution over the algebraic closure of the function
field would specialize on a Zariski open set by a primitive
element, contradicting the nonempty ordinary open set established
above. Clearing the denominators of a Nullstellensatz certificate
in each chart gives the claimed polynomial exception. The
discriminant and, for Theorem 1, the appropriate nonzero minor
from Section 5 supply the other exclusions. The \(O(1/T)\)
shift in weights from absorbing the base is harmless on compact
sets avoiding these exceptions.

For completeness, adjoining columns by the same removal rule
also preserves generic regularity of the **ordinary** leading
cumulant test on an affinely independent base passing it at
one choice of weights. It suffices to add one column to a base
of size \(b\). Give the separating row weight \(1/\delta\)
and set the added coefficient to \(\delta Y\) as in (13).
Normalize the maximum of the base contrast coefficients and
\(|\delta Y|\) to one, with the constant term determined by
\(F_1=0\). The added pure form at each \(h\) is
\(\delta\gamma_{h,1}Y^h\) to first order, with
\(\gamma_{h,1}\ne0\). If \(|Y|\) is bounded the base forms
through \(b\) force the base contrasts to tend to zero, a
contradiction. If \(|Y|\to\infty\), row \(b+1\) gives
\(\delta |Y|^{b+1}=O(1)\) by (13), so again all rows through
\(b\) reduce to the base forms. A singleton base starts the
induction directly with two columns. Nonvanishing of a maximal
minor gives generic regularity.

For sublists retaining the circuit, apply the same proof with
the inherited removal order. If a nonempty proper subset of
the circuit remains, use the preceding ordinary argument.
If no circuit column remains, use the inherited removal order
down to a singleton. For \(q=2\) every proper circuit sublist
passes the ordinary test by the [circumradius calculation](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#5-all-triples-and-independent-heights),
and the [ordinary quantitative bound](SFC_QUANTITATIVE_LOGARITHMIC_INVERSE.md#1-statements)
gives (2) for the shorter lengths as well. Finitely many
exceptions can be combined by multiplying polynomials.
Finally the [translation grid bound](SFC_TRANSLATION_GRID_WINDOWS.md)
applies at every prescribed start of Theorem 1 since at least
one positive rational direction avoids each proper algebraic
exception. This proves both theorems.


## 9. Increasing rank by one

**Proposition 4 (restoring a lost affine dimension).** Suppose
\(q+2\) affinely independent integral points project onto a circuit
on a subset of the coordinate rows and that the projected circuit
passes (1) with distinct eigenvalues. Then the original points
pass the ordinary leading cumulant test at generic positive weights.
There is no trace assumption. The projection need not preserve
equal total degrees.

*Proof.* Take the projected weights from the hypothesis. Keep
one further row raising the affine rank, with weight \(\epsilon\),
and give the other rows weight zero. If there are projective
common zeros for \(\epsilon\downarrow0\), normalize coefficients
to maximum modulus one and pass to a limit. The limit is a
nonzero multiple of \(\rho\) by (1). In the normalized spatial
coordinates of Section 2, the gradient at zero is
\((l,\sqrt\epsilon\,Z)\) with \(l\) in the complexified
projected span, \(l\to0\) and \(Z\) tending to a nonzero
limit by rank gain. The second form gives
\(l\cdot l=-\epsilon Z^2\), so \(\epsilon=O(\|l\|^2)\).

For each fixed \(h\ge3\), writing \(G\) for the full gradient
and \(H_*\) for the full phase Hessian,
\[
               F_h=\tfrac12 G^{\mathsf T} H_*^{h-2} G
                                      +O(\|G\|^3).
\]
To see this retain the phase through its quadratic part and the
rate through its quadratic part. The stationary point is then
\(z(I-zH_*)^{-1}G\), and the quadratic stationary value beyond
the constant term of the phase is
\(z^2 G^{\mathsf T}(I-zH_*)^{-1}G/2\).
Every discarded term has at least three powers of the displacement,
which is \(O(\|G\|)\) on a fixed small disk in \(z\). The change
in the displacement is \(O(\|G\|^2)\) and the quadratic expression
is stationary before this change. The bounds are uniform at
\(\epsilon=0\) because the normalized rate in the last coordinate
has Taylor coefficients \(\epsilon^{(j-2)/2}/j!\) for \(j\ge2\).

Now divide by \(\|l\|^2\) for \(h=3,\ldots,q+2\) and take a
subsequence with \(l/\|l\|\to v\). The last row and column of
the Hessian tend to zero. The limiting conditions on \(v\)
are \(\sum_i\lambda_i^j v_i^2=0\) for \(1\le j\le q\)
in the projected eigenbasis, after cancelling powers of the
nonzero relation multiplier. The Vandermonde determinant is
nonzero, contradicting \(\|v\|=1\). Nonvanishing of a maximal
minor now gives generic weights.
