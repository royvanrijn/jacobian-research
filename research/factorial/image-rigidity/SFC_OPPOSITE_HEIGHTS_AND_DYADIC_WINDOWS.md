# Opposite heights and four factorial moments across a dyadic boundary

Let \(\Lambda(X^\alpha)=\prod_i\alpha_i!\).
For a list of \(s\) distinct nonnegative integral exponent columns \(b_j\),
add the same vector \(L\) to each column. At nonnegative integral heights
divide the moment of order \(m\) of \(\sum_j c_j X^{L+b_j}\) by
\(\prod_i (mL_i)!\). Its polynomial extension in the heights is
\[
 B_m(c,L)=\sum_{|k|=m}\binom mk c^k
     \prod_i (1+mL_i)_{\sum_j k_j b_{ij}},                     \tag{1}
\]
where \((z)_h=\prod_{j=0}^{h-1}(z+j)\).
A **witness** at \(n\) is a complex height vector at which
\(B_n,\ldots,B_{n+s-1}\) have no nonzero common complex vector.
Witnesses imply generic results for actual factorial moments by the
[polynomial minor argument](SFC_TRANSLATION_GRID_WINDOWS.md#1-a-polynomial-detecting-failure).

**Theorem 1 (all homogeneous quadruples at selected orders).**
Fix four distinct offsets of equal total degree in any dimension.
There is a witness at every positive start \(n\) whose four orders
include a power of two. More generally, write \(M=2^t u\), \(u\)
odd and positive. Suppose
\[
                   t\ge3,\qquad 4M<2^{2t}.
\]
There are witnesses for the following starts.

* \(n=M-1,M\) for every such \(u\).
* \(n=M-3,M-2\) if the binary expansion of \(u\) has no two
  adjacent ones.

For each of these starts the sharp window holds on all sufficiently
large integral translations \(L=Ta\) along positive integral directions
outside a proper algebraic set, which may depend on the start.
This includes each sublist with its own length.

Choose the coordinates of \(L\) independently, each uniformly on
any set of \(N\) nonnegative integers of cardinality \(N\).
With probability tending to one the sharp windows hold simultaneously
through any terminal bound \(o(N^{1/4})\) for the windows containing
a power of two, or \(o(N^{2/9})\) for the entire indicated family.
In both assertions one can also include **all** starts for all
proper sublists up to the same bound. The conclusions for actual
moments hold over every characteristic-zero field.

The [noncollinear theorem](SFC_MARKED_ROWS_AND_FOUR_COLUMNS.md)
already gives witnesses at all starts when the offsets span at
least a plane. The essential case here is a binary homogeneous
polynomial with four arbitrary exponents. The method first eliminates
all dependence on the gaps and then compares three equations by
valuations at two. It gives no assertion at every individual height.

For context, [Edo and van den Essen, Theorem 2.25](https://arxiv.org/pdf/1304.3956v2)
relates rigidity to a common product times a linear form. The binary
supports considered here need not have that form. The
[dyadic Gaussian argument](SFC_COLLINEAR_TERNARY_EVEN_START_AND_DYADIC_REDUCTION.md#even-orders-and-distinct-valuations)
compares orders using the parity of the pure Gaussian moments.
Here the moments of odd powers need not vanish. We use the freedom
to choose the order at which to eliminate one coefficient.

## 1. A reduction for arbitrary support size

Write \(z^{\underline h}=\prod_{i=0}^{h-1}(z-i)\). Empty products
are one.

**Theorem 2 (opposite heights).** Suppose that on two selected
coordinates the columns are \((D-e_j,e_j)\) for distinct integers
\(0\le e_j\le D\), and their remaining coordinates have a common
total degree. Fix \(s\ge2\) distinct positive orders \(I\) and a
mark \(r\in I\) which divides no other member of \(I\). Put
\[
       \lambda=1+1/r,\qquad
       W_m(h)=m^{-h}(m\lambda-1)_h.
\]
A sufficient condition for a witness on these orders is that the
following \(s-1\) equations in the coefficients of a polynomial
\(R\) of degree at most \(s-2\) imply \(R=0\):
\[
       \sum_{h=0}^{(s-2)m} W_m(h)[z^h]R(z)^m=0,
                            \qquad m\in I\setminus\{r\}.       \tag{2}
\]
For \(s=2\) take the constant weight \(W_m(0)=1\) even if the
shape vanishes. The test only depends on the orders and the size.

*Proof.* First work in two variables. Specialize the two heights
to \(T,U-D-T\) and let \(T\) tend to positive infinity.
We use (1) at signed heights throughout this argument.
Divide each row by \((mT+1)_{mD}\). On the homogeneous basis
\(X^{mD-k}(X+Y)^k\) the resulting functional is exactly
\[
  \frac{(mU+2-k)_k}{(m(T+D))^{\underline k}}
   =\frac{(mU+1)^{\underline k}}{(m(T+D))^{\underline k}} .    \tag{3}
\]
Indeed factor \((mT+1)_{mD-k}\) out of the binomial expansion.
The remaining convolution of rising factorials has starting
arguments \(mT+1+mD-k\) and \(1+m(U-D-T)\). Their sum
is \(mU+2-k\). The convolution follows by multiplying the two
binomial series for powers of \(1-z\). In particular the numerator
at \(k=2\) is \((mU+1)mU\).

In the original degree \(D\) space use \(w=(X+Y)/X\). The
columns after removing \(X^D\) are \((w-1)^{e_j}\).
Their coefficients through degree \(s-1\) form an invertible
matrix by the Vandermonde determinant on the \(e_j\), since the
binomial polynomials have successive degrees and nonzero leading
coefficients. Choose a basis \(p_j(w)=w^j+O(w^s)\) for
\(0\le j<s\) in this span. With new independent coefficients
\(a_j\) take \(\sum_j a_j T^j p_j(w)\). This is an invertible
change common to all orders. After \(w=z/T\) it converges
coefficientwise to \(Q(z)=\sum_{j=0}^{s-1}a_j z^j\).
Consequently (3) gives the limiting forms
\[
       \sum_{k=0}^{(s-1)m} [z^k] Q(z)^m
                              m^{-k}(mU+1)^{\underline k}.     \tag{4}
\]
Indeed the unknown higher coefficients in the rescaled polynomial
tend to zero and the rescaled multipliers in (3) stay bounded
for each \(k\le mD\).

Set \(U=-1/r\). The marked equation becomes \(Q(0)^r=0\).
Write \(Q(z)=zR(-z)\). For \(m\ne r\) the factor
\(m^{-m}(1-m/r)^{\underline m}\) is nonzero. After dividing it
out we obtain (2), since the next falling product starts at
\(1-m/r-m\) and the sign is reversed by \(R(-z)\).
Compactness of the complex coefficient unit sphere now gives
regularity at sufficiently large finite \(T\).

If there are remaining coordinates, fix such a binary witness and
take all remaining heights \(H\) tending to infinity. After dividing
the order \(m\) form by \((mH)^{mD'}\), where \(D'\) is the
remaining common degree, every extra factor together tends to one
in each coefficient by (1). Another application of compactness
finishes the proof.

## 2. A valuation test for the last three equations

For four consecutive orders let \(M\) be the one divisible by four,
\(q\) the other even order, \(r\) a marked odd order dividing
no other, and \(o\) the other odd order. Take \(r\ge3\).
For \(m=M,q,o\) write
\[
   \alpha_m=m\lambda-1,\qquad
   F_m(A,B,C)=\sum_{i+b+c=m}
       \binom m{i,b,c} A^i B^b C^c W_m(b+2c).
\]
Use \(v=v_2,\ v(2)=1\), extended to algebraic numbers, with
\(v(0)=+\infty\). A projective complex zero of rational forms
would give an algebraic one by applying the weak Nullstellensatz
on a nonzero coordinate chart. All the indicated moments have
positive shape.

**Proposition 3 (separating the high even order).** Put
\(t=v(M)\), \(\ell=v(\lambda)\ge1\). Suppose
\[
 v\left(\prod_{j=2}^{d+1}(2M+M\lambda-j)\right)<(t-1)d
                          \quad(1\le d\le 2M).                 \tag{5}
\]
At a simultaneous zero one must have \(B\ne0\). Normalize \(B=1\).
Then \(v(C)>1\), and either
\[
          v(A)=0,\quad v(A-1)\ge\ell,
       \qquad\text{or}\qquad v(A)\ge1/2 .                     \tag{6}
\]
For \(m=q,o\) set
\[
       T_{m,h}=\binom mh W_m(h),\qquad 0\le h\le m .
\]
When \(A\ne0\), the minimum valuation in each of these two forms
must be attained at least twice among the numbers
\(v(T_{m,h})+(m-h)v(A)\). At a unit \(A\), the number of minimum
indices must be even. In particular these conditions are a
one-variable necessary test for any window satisfying (5).

*Proof.* Normalize the smaller of \(v(A),v(B)\) to zero. If both
coefficients vanish the pure \(C\) term cannot vanish. If
\(v(C)\le1\), compare any competitor in \(F_M\) to the pure
\(C\) term. It loses \(d=2i+b\) factors in the rising product.
Its relative valuation is at least \(td\) minus the left side
of (5) minus \(i+b\), hence positive. This proves \(v(C)>1\).

In each lower row, a term containing \(c>0\) copies of the
quadratic part has strictly larger valuation than the term
obtained by changing those copies to linear ones when \(B\)
is a unit. Indeed the multinomial ratio is \(\binom{b+c}{c}\),
the extra rising factors are integral at two and the cost of
the denominator is \(c v(m)\le c\). This comparison applies
to nonzero terms, including at \(A=0\).

In the odd row \(W_o(1)\) is a unit and
\[
             v(W_o(h))\ge\ell+v((h-2)!)
                         \ge (h-1)/2,\qquad h\ge2.             \tag{7}
\]
After the factors \(\alpha_o\) and \(o\lambda\) each block
of \(h-2\) consecutive two-adic integers has at least the
factorial valuation, by counting multiples of each power
of two. The last inequality uses even factors alone.
If \(B\) is a nonunit the constant power is the unique
lowest term in the odd equation. Thus \(B\) is a unit and we
can set \(B=1\). At a unit \(A\) the first two terms are
\(A^{o-1}(A+o\lambda-1)\), and the rest have valuation at
least \(\ell\). At \(0<v(A)<1/2\) the single-linear term
is strictly lowest by (7). This proves (6).
The comparison on the two lower rows proves the minimum test,
including the parity assertion because a unit \(A\) reduces to
one and all the normalized rational units reduce to one.
When \(A=0\) the term with \(h=m\) alone is lowest after the
same comparison, which also excludes this case.

## 3. Verifying the high-order bound

**Lemma 4 (large dyadic divisor).** Let \(t\ge3,\ M=2^t u\),
\(u\) odd and \(4M<2^{2t}\). Condition (5) holds for
\(r=M+1\) and \(r=M-1\).

*Proof.* For the plus choice,
\(2M+M\lambda=4M-M^2/(M+1)\), and for the minus choice
it is \(2M+M^2/(M-1)\). Both corrections have valuation
\(2t\). If \(d<2^t-1\), the product valuation in (5) is
\(v((d+1)!)\le d\). For larger \(d\), each factor has
valuation at most \(2t\). Indeed in the integer comparison
the nonzero differences have modulus less than \(2^{2t}\)
and the possible zero difference has the correction valuation.
Among \(d\) successive factors the number divisible by \(2^j\)
is at most \(d/2^j+1\). Summing through \(2t\) bounds the
valuation by \(d+2t<(t-1)d\), since
\((t-2)(2^t-1)>2t\) for \(t\ge3\).

## 4. Windows with the other even order above the boundary

**Lemma 5 (upper side).** With \(M,t,u\) as in Lemma 4, for
\(n=M-1,M\) choose \(r=M+1\). Equations (2) have no nonzero
solution of degree at most two.

*Proof.* Now \(q=M+2\) and \(q\lambda=4+M^2/(M+1)\).
Let \(s(x)\) denote the number of ones in the binary expansion
of a nonnegative integer \(x\) in this section and the next.
We use \(v(x!)=x-s(x)\) by summing the counts of multiples of
powers of two. Through \(h=q\) the valuations in the rising
product agree with those starting at three, since \(q+2<2^{2t}\).
Thus
\[
 v(T_{q,h})=1-s(h+2)+s(h)+s(q-h)-s(q).
\]
Here \(s(q)=s(u)+1\). For \(h<q\), use \(s(h+2)\le s(h)+1\)
and \(s(q-h)\ge1\). The minimum possible value is \(-s(u)\).
Equality requires that \(q-h\) be a power of two and that
adding two to \(h\) have no carry. These happen together
exactly at \(h=q-1,q-2\), since subtracting a multiple of
four from \(q\) leaves its bit of value two set.
At \(h=q\) the valuation is also \(-s(u)\), since
\(s(M+4)=s(u)+1\). Thus at a unit \(A\) there are three
minimum terms, and at a nonunit just one. Both contradict
Proposition 3.

## 5. Windows with the other even order below the boundary

**Lemma 6 (lower side).** With \(M,t,u\) as in Lemma 4 and
\(u\) having no adjacent ones in binary, choose \(r=M-1\)
for \(n=M-3,M-2\). Equations (2) have no nonzero solution
of degree at most two.

*Proof.* We have \(q=M-2,\ \ell=t\), and
\[
                   q\lambda=2M+M^2/(M-1).
\]
For \(0\le h\le2q\), comparing the numerator with the
consecutive integers from \(2M-1\) through \(2M+h-2\) is
exact for valuations because \(4M<2^{2t}\). Consequently
\[
        v(W_q(h))=s(2M-2)-s(2M+h-2).
\]
As \(s(2M-2)-s(q)=1\), the valuation of the coefficient of
\(A^i C^c\) in \(F_q(A,1,C)\), with \(b=q-i-c,\ h=b+2c\),
is
\[
                  1+s(i)+s(b)+s(c)-s(2M+h-2).                \tag{8}
\]
Put \(E=2-s(u)\). At \(i=c=0\) the valuation is exactly \(E\).
Indeed \(2M+q-2=2M+(M-4)\) adds without a carry since
the high bits of \(M-4\) are \(u-1\) above the bottom \(t\)
positions, and \(2u\) and \(u-1\) have disjoint ones.
Also \(s(q)-s(q-2)=1\).

Any term with \(c\ge1\) has valuation strictly greater than
\(E\) after evaluation. To see this use
\(s(2M+h-2)\le s(u)+s(b)+s(c-1)\) in (8) and
\(s(c)-s(c-1)=1-v(c)\). The resulting lower bound is
\(E+s(i)-v(c)+c v(C)>E\).
It remains to check that all terms with \(c=0,\ h<q\)
together have valuation greater than \(E\). Their individual
valuations can be smaller, so we add adjacent terms first.

Pair the terms indexed by \(h,h+1\) for even \(0\le h\le q-2\).
The first pair is \(A^{q-1}(A+q\lambda-1)\), of valuation
at least \(\min(t,(q-1)/2)>E\) by (6).
For \(h\ge2\) even put \(d=q-h\) and \(j=v(h)\). By (8),
\[
                  v(T_{q,h})\ge E+1+s(d)-j,                   \tag{9}
\]
using \(s(h)-s(h-2)=2-j\). The sum of the pair is
\[
 T_{q,h} A^{d-1}(A-1+R_h),\qquad
 R_h=1+\frac{(q-h)(q\lambda+h-1)}{q(h+1)} .
\]
The numerator of \(R_h\) over the displayed denominator is
\(2qh-h(h-1)+(q-h)q\lambda\), so
\(v(R_h)\ge\min(j-1,t)\).

For unit \(A\), (6) gives \(v(A-1)\ge t\). If \(j\le t\),
the pair has valuation at least \(E+s(d)>E\).
If \(j>t\), then \(d\equiv-2\bmod 2^t\) and \(s(d)\ge t-1\).
Since \(j\le 2t-3\) by \(h<2^{2t-2}\), (9) plus \(t\)
is still strictly greater than \(E\).

For nonunit \(A\), the last parenthesis is integral and
the pair has valuation at least
\[
                    E+1+s(d)-j+(d-1)/2 .
\]
When \(j\le t\), \(d\equiv-2\bmod 2^j\) gives
\(s(d)\ge j-1\). When \(j>t\) use \(s(d)\ge t-1\),
\(d\ge2^t-2\) and \(j\le2t-3\). In either case the
valuation exceeds \(E\). This leaves the pure linear term
alone at valuation \(E\), a contradiction.

## 6. The four small starts

For \(n=1,2,3,4\) take \(M=4\), and respectively
\(r=3,5,5,5\). For these two choices of \(r\), (5) at \(d=2\)
need not be used. Direct comparison in \(F_4\) gives the same
conclusion \(v(C)>1\). Here are the minima at fixed \(c\)
of the coefficient valuations plus \(c\), corresponding to
\(v(C)=1\) and \(A,B\) integral:
\[
\begin{array}{c|rrrrr}
 r\backslash c&0&1&2&3&4\\\hline
 3&-3&-2&-2&-2&-4\\
 5&-4&-3&-3&-3&-5
\end{array}
\]
The pure \(C\) term is strictly lowest, and decreasing \(v(C)\)
only increases the separation. Thus the remainder of Proposition 3
applies. For clarity all short tables here can be obtained from
\[
 w_0=0,\quad w_{h+1}=w_h+v(m(r+1)+(h-1)r)-v(mr),
 \qquad
 v([A^iB^bC^c]F_m)=w_{b+2c}+s(i)+s(b)+s(c)-s(m),             \tag{10}
\]
with \(s\) still denoting binary digit sum.

At \(n=1\) the odd equation has \(o=1\), forcing a unit
\(A\) with \(v(A-1)\ge2\). In \(F_2\) with \(r=3\)
the terms \(h=0,1\) together have valuation at least two,
and \(h=2\) has valuation one. The \(C\)-terms here have
valuation greater than one: their coefficient valuations
at \((b,c)=(0,1),(1,1),(0,2)\) are respectively
\(2,1,0\). Thus this case is impossible.
At \(n=2,\ r=5\), all three \(T_{2,h}\) have valuation zero.
At a unit \(A\) their number is odd, and at a nonunit
the last one is uniquely lowest.

For \(n=3,4\) the lower rows have \(r=5,\ q=6\) and
\(o=3,7\) respectively. The valuations of \(T_{m,h}\)
in order of increasing \(h\) are
\[
\begin{array}{c|rrrrrrrr}
3&0&0&1&1\\
6&0&0&0&1&-1&-1&0\\
7&0&0&1&1&3&3&4&4 .
\end{array}
\]
If \(A\) is a nonunit, row six requires \(v(A)=1\) to tie
\(h=5,6\). At that valuation row three has a unique minimum
at \(h=3\), and row seven at \(h=7\).

Suppose \(A\) is a unit. The table for \(F_4\) now forces
\(v(C)=5/4\). Indeed at \(c=0\) the minimum \(-4\) is attained
only at \(b=4\), and the terms with \(1\le c\le3\) are higher.
The pure fourth power of \(C\) has valuation \(4v(C)-9\).
Set \(\delta=A-3\), of positive valuation by (6).
In the following computation derivatives are evaluated at
\((3,1,0)\), and a remainder of valuation greater than \(k\)
is denoted by \(O_{>k}\). Direct summation gives
\[
\begin{array}{c|c|c}
 m& F_m(3,1,0)&v(F_m(3,1,0))\\\hline
 3&23008/375&5\\
 6&2149822532/421875&2\\
 7&204255464658624/9191328125&6 .
\end{array}
\]
For \(o=3,7\) the \(A\) derivative is a unit by the two leading
terms \(A^{o-1}(A+o\lambda-1)\) and (7). All coefficients
involving \(C\) have valuation at least one by (7).
Thus the odd equation first gives \(v(\delta)\ge9/4\), since
\(\delta\) would otherwise give the unique least term.
Taylor expansion now gives
\[
       \delta=-D C+O_{>3},\qquad
       D=\partial_C F_o/\partial_A F_o\in\mathbb Q,\quad v(D)\ge1.
\]
Indeed higher terms have valuation at least
\(\min(2v(\delta),1+v(\delta)+v(C),1+2v(C))>3\).

For row six the minimal coefficient valuations in (10) at
\(c=1,\ldots,6\) are \(0,-1,0,-1,-1,-2\). At \(c=2\) the
indices \(b=0,4\) alone attain \(-1\), so their evaluation
together at the unit \(A\) has valuation strictly above
\(-1\), and in fact at least zero since \(v(A-1)\ge1\).
All terms of degree at least two in \(C\) consequently cost
more than two. The pure Taylor coefficients in \(\delta\)
have valuation at least \(-1\), and the mixed term in
\(\delta C\) costs more than two as well. Hence
\[
  0=F_6(3,1,0)+(\partial_C F_6-D\partial_A F_6)C+O_{>2}.
\]
The coefficient multiplying \(C\) is rational. Its product
with \(C\) cannot have valuation two since \(5/4\) is
nonintegral. This is the final contradiction.

## 7. From binary projections to the theorem

For noncollinear offsets use
[Theorem 1 on marked rows and four columns](SFC_MARKED_ROWS_AND_FOUR_COLUMNS.md#sharp-translated-windows-from-marked-rows-and-a-final-pair).
On a line, every varying row orders all four points strictly,
up to reversal. With at least three varying rows, choose
two with the same orientation. Remove their successive minima
at orders \(n+3,n+1\), using one row each, and a minimum on
a third varying row at \(n+2\). Leave \(n\) for the survivor.
The only possible divisibility between assigned orders is
\(2\mid4\) at \(n=1\), and the first removed entry on the
second row is strictly smaller than the second. Thus the
[marked row criterion](SFC_MARKED_ROWS_AND_FOUR_COLUMNS.md#1-specializing-several-rows-together)
gives a witness at every start.

Equal total degrees and distinctness require at least two
varying rows. When there are just two, the sums on them are
constant and each has four distinct entries. Theorem 2 applies.
For \(M\ge8\) in the asserted range the marks \(M\pm1\)
do not divide any other window order, since the mark exceeds
three. The two sides of the boundary are covered by Lemmas
5 and 6. Section 6 handles starts one through four, and
taking \(u=1\) now includes all windows containing a power
of two. Every shorter sublist has witnesses at every start by
[the integer grid theorem](SFC_TRANSLATION_GRID_WINDOWS.md).
For a prescribed start take the product of nonzero maximal
minors, one from each list. The highest homogeneous part
excludes a proper algebraic set of directions, and along any
remaining ray the product has finitely many zeros.

Finally the [degree bound for one window](SFC_TRANSLATION_GRID_WINDOWS.md#1-a-polynomial-detecting-failure)
at terminal \(m\) and length \(h\) is
\(mD_0\binom{hm}{h-1}=O(m^h)\) with \(D_0\) the common
degree. All shorter lists through terminal \(K\) cost
\(O(K^4)\) in summed degrees. Four-term windows meeting
a power of two have the same bound by geometric summation.
For the wider family, \(M<2^{2t-2}\) requires
\(2^t>2\sqrt M\). In each dyadic interval \([J,2J)\)
all eligible \(M\) are divisible by the least power of two
greater than \(2\sqrt J\). Thus there are \(O(\sqrt J)\)
eligible boundaries, contributing \(O(J^{9/2})\) in degree.
Summing gives \(O(K^{9/2})\). By the same polynomial grid
bound, divide each sum by \(N\) to bound the failure
probability. Embedding the finitely generated coefficient
field into the complex numbers proves the characteristic-zero
assertions.
