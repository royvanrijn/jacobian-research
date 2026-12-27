# A uniform window for generic translations of arbitrary supports

Let \(b_1,\ldots,b_s\in\mathbb Z_{\ge0}^d\) be distinct and
\(\Lambda(X^\alpha)=\prod_i\alpha_i!\). For nonnegative integral
\(L\), the order \(m\) moment of \(\sum_j c_j X^{L+b_j}\),
divided by \(\prod_i (mL_i)!\), is the polynomial
\[
 P_m(c,L)=\sum_{|k|=m}\binom mk c^k
              \prod_i\prod_{\nu=1}^{\beta_i(k)}(mL_i+\nu),
 \qquad \beta_i(k)=\sum_j b_{ij}k_j .                           \tag{1}
\]
At other heights only this polynomial is used. A witness for
a set of orders is a complex height vector at which these forms
have no common nonzero complex coefficient vector.

**Theorem 1 (a bound in terms of the number of terms).** For
\(s\ge2\) put
\[
             W(s)=2^{\,2(s-1)^2+1}.
\]
For every list as above and every positive start \(n\), the
\(W(s)\) consecutive orders beginning at \(n\) have a witness.
There is no restriction on dimension, individual degrees or
degree differences. If all degrees agree one may replace the
exponent by \((s-1)^2+1\).

More precisely, let \(t\) be the number of rows in any nonempty
set \(S\) of coordinates on which the projected columns are
pairwise distinct. One may use
\[
 \begin{array}{c|c|c}
    &\text{window length}&\text{orders needed inside it}\\\hline
 \text{arbitrary}&2^{2t(s-1)+1}&2s-1\\
 \text{equal total degrees or constant total outside }S
       &2^{t(s-1)+1}&s .
 \end{array}                                                    \tag{2}
\]
In each line, for \(t=1\) one may halve the length.
Taking all rows gives the second line even for unequal degrees.
A set \(S\) of size at most \(s-1\) always exists. In fact one
may take the row rank of the matrix of differences \(b_j-b_1\),
by choosing a basis of its rows.

The consequences for **ordinary factorial moments** in
characteristic zero are as follows.

* At each fixed start these windows work for all sufficiently
  large integral translations \(L=Tu\) along every positive
  integral direction outside a proper algebraic set, possibly
  depending on the start.
* Choose each \(L_i\) independently and uniformly on any set of
  \(N\) nonnegative integers of cardinality \(N\). With probability
  tending to one these windows work simultaneously up through
  terminal order \(M=o(N^{1/(s+1)})\).
* Both assertions include all sublists at their own bounds.
  One term needs one order.

In particular, \(2^{s-1}\) orders suffice for the generic
translation conclusion on homogeneous collinear supports in
any dimension. The [binary degree-independent bound](SFC_HOMOGENEOUS_BINARY_SUPPORT_WINDOW.md)
applies even to untranslated homogeneous binary polynomials,
with a bound allowed to depend on the start. The
[integer grid theorem](SFC_TRANSLATION_GRID_WINDOWS.md) gives
sharp length for several families. The point here is a length
independent of the start, dimension and degrees for all lists
at generic heights. The sharp length \(s\) at every height
is still required for the Strong Factorial Conjecture. For
comparison, [Edo and van den Essen, Theorem 2.25](https://arxiv.org/pdf/1304.3956v2)
relates that conjecture on the specific family given by a
common product times a linear form to rigidity.

## 1. Recovering a linear weight on each column

Fix a prime \(p\). Use a valuation over \(p\) on the algebraic
numbers, normalized by \(v(p)=1\), and set \(v(0)=+\infty\).
Let \(Q\ge1\) and \(K\ge(t-1)Q\) be integers. For each
\(0\le q\le Q\) take any positive order \(m\) with
\[
                             v(m)=K+q .                       \tag{3}
\]
We can take all such orders simultaneously in the argument.
Choose rational \(0<\delta_i<1\) for \(i\in S\), and an integer
\(H>K+Q\). Use the same algebraic heights throughout:
\[
      L_i=p^{-K-\delta_i}\quad(i\in S),\qquad
      L_i=p^{-H}\quad(i\notin S).
\]
Write
\[
 d_j=\sum_{i\in S} b_{ij},\qquad e_j=\sum_{i\notin S} b_{ij},
 \qquad C_j=\sum_{i\in S}(1/(p-1)+\delta_i)b_{ij}.
\]

**Lemma 2 (coefficient valuation).** At an order (3), put
\[
 w_j(q)= (K+q-H)e_j + d_j/(p-1) - p^{-q} C_j.                 \tag{4}
\]
The coefficient of \(c^k\) in (1) has valuation at least
\(\sum_j k_j w_j(q)\), with equality for each pure power.
Consequently if \(P_m(c,L)=0\) at a nonzero algebraic vector,
the minimum of \(v(c_j)+w_j(q)\) on its nonzero coordinates
is attained at least twice.

*Proof.* Outside \(S\), each factor has valuation \(K+q-H<0\).
For \(i\in S\), the valuation of \(mL_i+\nu\) is
\(\min(q-\delta_i,v(\nu))\), since the two valuations differ.
At \(q=0\) the contribution is exactly \(-\delta_i\beta_i\).
At \(q\ge1\) it is
\[
 \sum_{\ell=1}^{q-1}\left\lfloor\frac{\beta_i}{p^\ell}\right\rfloor
          +(1-\delta_i)\left\lfloor\frac{\beta_i}{p^q}\right\rfloor .
                                                                    \tag{5}
\]
Removing the floors gives
\(\beta_i(1/(p-1)-p^{-q}(1/(p-1)+\delta_i))\),
also correct at \(q=0\). This gives exactly (4) after summing.
For a pure power \(k=m\mathbf e_j\) every floor is exact.

Here the common power \(p^K\) in the orders is important.
Put \(h=\min_{k_j>0}v(k_j)\). If \(h\ge q\), all the floors
are exact. Otherwise, each row loses strictly less than \(q-h\)
upon restoring the floors, as \(p^h\mid\beta_i\). For any
\(j\) realizing \(h\), the identity
\[
 \binom mk=\frac{m}{k_j}\binom{m-1}{k-\mathbf e_j}
\]
gives valuation at least \(K+q-h\), which is at least
\(t(q-h)\) by the choice of \(K\). Thus the multinomial
coefficient covers the combined loss, uniformly in the
exponents and the unit part of \(m\). If a single index
minimized the indicated weights, its pure term would be the
unique term of lowest valuation, proving the last assertion.

## 2. Counting ties over the orders

Choose the \(\delta_i\) so that the numbers \(C_j\) are
distinct. This excludes only finitely many proper hyperplanes
because the columns on \(S\) are distinct. We may also impose
any sufficiently small positive upper bound on the \(\delta_i\).

**Lemma 3 (number of ties).** For arbitrary finite real \(x_j\)
on \(l\) of the columns, the minimum of the functions
\(x_j+w_j(q)\) is attained at least twice at no more than
\(2l-2\) distinct real \(q\ge0\). If the \(e_j\) are constant,
or if the \(d_j+e_j\) are constant and the \(\delta_i\) are
sufficiently small, the bound is \(l-1\).

*Proof.* Insert the functions in decreasing order of \(C_j\).
The difference of a new function and any earlier one is
strictly convex, being affine plus a positive multiple of
\(p^{-q}\). Its difference from the previous minimum is the
maximum of those strictly convex differences and hence is
strictly convex. This function can have at most two zeros.
All ties after insertion are old ties or such zeros.
Starting with one column gives \(2l-2\).

When \(e_j\) is constant every pairwise difference is strictly
monotone. The same holds for equal total degrees. Indeed when
\(d_j>d_k\) the derivative of the difference in that order is
\[
        -(d_j-d_k)+(\log p)p^{-q}(C_j-C_k)<0
\]
for sufficiently small positive \(\delta_i\), uniformly for
\(q\ge0\), since \(\log p<p-1\). If \(d_j=d_k\), the
difference is a constant plus a nonzero multiple of \(p^{-q}\).
In both cases the functions can be ordered so that each new
function minus every previous one is strictly increasing:
order by increasing value of the derivative at zero.
Their difference from the previous minimum is then strictly
increasing, giving at most one new tie per insertion.

**Proposition 4 (prescribed valuations).** Choose \(R=2s-1\)
in general, or \(R=s\) in the two cases with improved tie bound.
For any \(Q\ge R-1\) and \(K\ge(t-1)Q\), it suffices to take
one order at each of any \(R\) distinct valuations among
\(K,\ldots,K+Q\). The algebraic heights above are witnesses
simultaneously for all these choices.

*Proof.* If complex coefficients gave a projective zero,
normalizing a nonzero coordinate to one and using the weak
Nullstellensatz over the algebraic numbers gives an algebraic
one. Apply Lemma 2 at every selected order. With \(l\le s\)
nonzero coordinates and \(x_j=v(c_j)\), the resulting \(R\)
ties contradict Lemma 3.

For (2) use \(p=2,\ Q=R-1,\ K=(t-1)Q\).
In every interval of \(2^{K+Q+1}\) consecutive integers one
finds all the required valuations, by taking a number
congruent to \(2^{K+q}\) modulo \(2^{K+q+1}\) for each \(q\).
If \(t=1\), then \(K=0\) works for every \(Q\). An interval
of length \(2^{R-1}\) contains orders of exact valuations
\(0,\ldots,R-2\) and one multiple of \(2^{R-1}\). Increase
\(Q\) to its valuation and apply Proposition 4. This proves
the witness assertions of Theorem 1.

## 3. Exactly as many equations as terms

There is another way to keep \(s\) orders, without requiring
equal degrees or using all rows. It may cost a larger prime.

**Theorem 5 (exclusion of cycles).** Let \(Q=s-1\) and
\(K=(t-1)Q\). Outside a computable set of at most
\[
        B_s=(s-1)\sum_{h=2}^s
                        \left(\frac{s!}{(s-h)!}\right)^2
\]
primes, there are common algebraic heights with the following
property. For each \(1\le l\le s\), select any \(l\) of the
columns and any \(l\) orders with distinct valuations in
\(K,\ldots,K+Q\) at this prime. The restricted forms have no
nonzero common zero.

Thus one prime among the first \(B_s+1\) suffices for the
given list. In every window of length \(p^{t(s-1)+1}\) one
can select \(s\) such orders. This is a second bound independent
of dimension and degrees when \(t\le s-1\) and \(p\) is
bounded by the \((B_s+1)\)-st prime.

*Proof.* Label the orders by their distinct \(q\) in (3).
Under a proposed common zero each label supplies an edge
between two minimizing columns by Lemma 2. At least as many
edges as vertices force a cycle, allowing a pair of parallel
edges as a cycle of length two. Orient the cycle, with
vertices \(j_1,\ldots,j_h,j_{h+1}=j_1\) and distinct labels
\(q_1,\ldots,q_h\). The sum of the differences of weights
around the cycle must be zero, since the \(v(c_j)\) telescope:
\[
       \sum_{\nu=1}^h
          (w_{j_\nu}(q_\nu)-w_{j_{\nu+1}}(q_\nu))=0.            \tag{6}
\]
As an affine equation in the \(\delta_i\), its coefficient
vector after multiplication by \(-p^Q\) is \(V(p)\) for
\[
 V(X)=\sum_{\nu=1}^h X^{Q-q_\nu}
          (b_{S,j_\nu}-b_{S,j_{\nu+1}}),
\]
where \(b_{S,j}\) denotes projection to \(S\).
This is a nonzero vector polynomial by distinct labels and
separation. A nonzero component has at most \(s-1\) roots.
The indicated bound counts all ordered choices of distinct
vertices and distinct labels, even with repetitions of the
same cycle under reordering. Exclude the primes where any such
vector vanishes. At every remaining prime choose the rational
\(\delta_i\) off the finitely many proper hyperplanes (6).
There is now no possible cycle, proving the theorem. The
window assertion follows by taking a representative of
\(p^{K+q}\) modulo \(p^{K+q+1}\) for each label.

**Proposition 6 (finite multiplication algebra).** For fixed
\(s\) selected orders \(m_1,\ldots,m_s\) in Theorem 5, use
its heights, or heights in a nonempty Zariski open set. On
the chart \(c_j=1\) for any column, the first \(s-1\) forms
give a finite-dimensional algebra. Every coefficient coordinate
and the last form act invertibly there. A spanning set consists
of the monomials in the \(s-1\) chart variables of degrees
strictly below \(1+\sum_{i<s}(m_i-1)\).

*Proof.* On \(c_j=0\) the first \(s-1\) equations have no
projective zero by Theorem 5. This is true on all the
coordinate hyperplanes at once, and the full set of equations
has no projective zero either. These finitely many square
conditions persist on a nonempty Zariski open set by the
[monomial matrix argument](SFC_TRANSLATION_GRID_WINDOWS.md#1-a-polynomial-detecting-failure).
In the chart the top homogeneous components are the forms on
\(c_j=0\). Their monomial multiples span the indicated cutoff
degree by the same argument. Subtracting the corresponding
multiples of the chart equations lowers degree, giving the
spanning set. Adding any one coefficient coordinate or the
last form to the chart equations gives the unit ideal by the
Nullstellensatz, proving invertibility. This conclusion concerns
the selected orders. It does not show that the quotient is
finite at arbitrary consecutive orders and arbitrary heights.

## 4. From witnesses to integer heights

We give details for an overdetermined list of orders since the
first line of (2) uses more than \(s\) forms. Fix a witness
and a terminal bound \(M\) on the orders. Form the list of
all coefficient monomial multiples of the selected forms up
to exactly degree \(M\), that is, multiply each \(P_m\) by
every monomial of degree \(M-m\). The resulting forms have
no common projective zero, since some coordinate is nonzero
at any projective point.

Take \(s\) linear combinations with all scalar coefficients
algebraically independent over the field of the witness,
which here is a number field. These combinations also have
no common projective zero. Indeed if their total number of
scalar coefficients is \(b\), a putative point normalized
by setting one coordinate to one would give at most \(s-1\)
additional generators. A nonzero value of one monomial
multiple there expresses one scalar from each of the \(s\)
combinations in terms of the other \(b-s\) scalars and these
coordinates. This bounds transcendence degree by \(b-1\),
a contradiction.

Hold the scalars fixed and vary the heights in (1). By the
[Macaulay degree argument](SFC_LEADING_CUMULANTS_AND_TRANSLATED_WINDOWS.md#2-a-lower-bound-on-a-system-of-forms)
at the witness, the matrix of monomial multiples of the
combinations in degree \(1+s(M-1)\) has full target rank.
With \(D=\max_j|b_j|\) a nonzero maximal minor has total
height degree at most
\[
                        MD\binom{sM}{s-1}.
\]
It vanishes at every failed height for the selected orders.
As in the [grid proof](SFC_TRANSLATION_GRID_WINDOWS.md#1-a-polynomial-detecting-failure),
a nonzero polynomial of degree \(b'\) vanishes with probability
at most \(b'/N\) on the independent grids. For one prescription
of orders at each start, the sum of the failure bounds through
\(M\), including sublists, is at most
\[
                  \frac{D}{N}\sum_{l=2}^s
                          \binom sl M^2\binom{lM}{l-1}.
\]
At a fixed start use a large enough terminal bound for all
the sublists. The product of the minors has a nonzero leading
homogeneous part. On any ray with direction outside its zero
set only finitely many heights can be exceptional. The same
arguments allow any fixed finite number of prescriptions per
start with the corresponding sum of bounds. Embedding the
field generated by the coefficients into the complex numbers
gives the assertions over characteristic-zero fields.

This proves Theorem 1. The proof allows the order range to
grow with the grid size. It does not assert that a single
integer translation works at every start.
