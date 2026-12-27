# Simultaneous sharp factorial windows on integer grids

Let \(b_1,\ldots,b_s\in\mathbb Z_{\ge0}^d\) be distinct and set
\(D=\max_j |b_j|\), using total degree. Let
\(\Lambda(X^\alpha)=\prod_i\alpha_i!\).
Translate every column by the same nonnegative integer vector
\(L\). A list of \(h\) columns has a good window at \(n\)
if the \(h\) forms of orders \(n,\ldots,n+h-1\) for that list
have no common nonzero complex coefficient vector. This implies
nonvanishing over every field of characteristic zero.

**Theorem 1 (integer grid bound).** Suppose for each sublist of size
\(h\ge2\) and each positive start of interest that the stripped
forms (1) below have no common projective zero at **some**
complex height vector. The witness may depend on the sublist and
start. Choose \(L_i\) independently, each uniformly on any set of
\(N\) distinct nonnegative integers. The probability of a bad window
among the prescribed starts with terminal order at most \(M\),
on any sublist with its own length, is at most
\[
        \frac{D}{N}\sum_{h=2}^s \binom{s}{h}
                     M^2 \binom{hM}{h-1}
            \ \le\ \frac{D\,2^s s^{s-1} M^{s+1}}{N}.
\]
Thus for fixed offsets, almost all such translations work
simultaneously through any \(M=o(N^{1/(s+1)})\).
The estimate also applies to only the full list if that is the
only list tested, using just its summand.

The hypothesis holds at **all** starts for the following families.

* Any list through three terms, with arbitrary degrees, by
  [translated triples](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#5-all-triples-and-independent-heights).
* Any equal-degree list for which the leading cumulant test
  passes at some positive weights on every sublist, by the
  [leading cumulant theorem](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#1-statements).
  This includes successive removal by rows down to a single
  term. By continuity there is an open neighborhood of passing
  weights. Pick rational weights in it and take a sufficiently
  large common multiple of their numerators for the scale.
* Any homogeneous list admitting successive removal by rows
  down to a collinear triple, by the
  [collinear triple theorem](SFC_TRANSLATED_SUPPORTS_WITH_A_COLLINEAR_TRIPLE.md#1-statements).
  Indeed a nonzero polynomial cannot vanish on a positive open
  set, and one can choose rational weights and scale the height
  parameter accordingly.
* Lists with distinct degrees or at most one doubled degree
  and all other degrees single, by the
  [independent-height theorem](SFC_INDEPENDENT_COMMON_HEIGHT_DECISION.md).
  Every consecutive window for a list with a pair includes an
  even order.

For example, for arbitrary fixed triples this gives all starts
through \(o(N^{1/4})\) for a proportion tending to one of
translations, including the box \([0,N-1]^d\). There is no
lower bound on the height entries and no comparability requirement
on the grid. The conclusion concerns the proportion of failing
vectors. It does not bound the largest exception on a particular
ray.

## 1. A polynomial detecting failure

For a fixed sublist \(J\) and order \(m\), strip the common factor
\(\prod_i (mL_i)!\). The remaining form is
\[
 B_m(c,L)=
 \sum_{\substack{\alpha\ge0\\\sum_{j\in J}\alpha_j=m}}
 \binom m\alpha c^\alpha
 \prod_i \prod_{\nu=1}^{\sum_{j\in J} b_{ij}\alpha_j}
                                      (mL_i+\nu).              \tag{1}
\]
It has coefficient degree at most \(mD\) in the heights. Formula
(1) defines the extension to complex \(L\) and requires no
factorial evaluation there.

For a window of \(h\) forms put \(a=1+\sum_m(m-1)\) over its
orders. The matrix of monomial multiples in coefficient degree
\(a\) has \(\binom{a+h-1}{h-1}\) target monomials. By the
[Macaulay degree argument](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#2-a-lower-bound-on-a-system-of-forms)
it has full rank at the witness, hence some maximal minor is a
nonzero polynomial in \(L\). At every bad height this minor
vanishes, since evaluation at a common projective zero kills the
entire image but not every monomial of degree \(a\).
Now \(a+h-1=\sum_m m\le hM\), so the total degree of the minor
is at most \(MD\binom{hM}{h-1}\).

The grid estimate is the equal-size case of
[Schwartz, Lemma 1](https://doi.org/10.1145/322217.322225).
For completeness a nonzero polynomial of total degree \(q\)
has probability at most \(q/N\) of vanishing. If its degree in
the last variable is \(p\), the leading coefficient vanishes
with probability at most \((q-p)/N\) by induction. Otherwise
there are at most \(p\) possible roots in that coordinate. The
univariate case starts the induction. Summing over at most
\(M\) starts for each sublist proves Theorem 1.

## 2. A specialization using rows with a strict minimum

**Theorem 2 (distinct rows with successive minima).** Suppose
one can successively remove all but one column, using a distinct
row at each step in which the removed column has strictly smaller
entry than every surviving column. No equality among those
surviving entries is required. Then the hypothesis of Theorem 1
holds on every sublist of size \(h\ge2\) at every start
\(n\ge\max(1,h-2)\). This allows unequal degrees, arbitrary overlaps and
affine dependencies. On each particular sublist it also suffices
to assign the orders as in the proof below.

*Proof.* The condition descends to sublists by retaining their
removal order and stopping with one column. Relabel the \(h\)
columns accordingly and let \(i_j\) be the chosen row for removal
\(j<h\). Assign distinct window orders \(m_j\) to the columns,
with the property that none of \(m_1,\ldots,m_{h-1}\) divides
any other assigned order. This is possible for \(n\ge\max(1,h-2)\)
by assigning \(n\) to the last column. Indeed
\(2(n+1)>n+h-1\). In (1) specialize
\[
              L_{i_j}=-b_{i_j j}-1/m_j\qquad(j<h),
\]
and take all other heights zero.

If the preceding coefficients vanish, then at order \(m_j\)
every monomial involving a later column has exponent sum in
row \(i_j\) at least \(m_j b_{i_j j}+1\). Its factor at that
index is zero. The pure term \(c_j^{m_j}\) has no zero factor
in that row. In every other specialized row the number
\(m_j L_{i_\ell}\) is nonintegral by the divisibility condition,
so all its factors are nonzero. Thus the equation forces
\(c_j=0\). The last order then has just the last pure term,
again with nonzero coefficient. Induction excludes every common
projective zero, proving the theorem.

The omitted starts \(n<h-2\) are a finite set for a fixed list.
The generic hypothesis there can be decided exactly by testing
maximal minors of (1) for polynomial identity. The specialization
alone makes no assertion at those starts. Whenever a minor is
nonzero, Theorem 1 bounds the exceptions, without claiming their
absence.

As an example the columns of the three monomials
\(XY,XZ,YZ\) and a fourth \(X^2Y^2Z^2\) admit the removal
using \(Z,Y,X\) in order. The first chosen row takes three
different values on the original list. The argument works with
arbitrarily many columns, for instance with the products of all
but one of \(r\) distinct variables together with a monomial
having exponent at least two on each of them.
