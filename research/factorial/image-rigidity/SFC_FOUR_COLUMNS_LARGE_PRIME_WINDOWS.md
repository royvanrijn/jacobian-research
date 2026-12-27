# Four translated factorial moments at orders with a large prime factor

Write \(\Lambda(X^\alpha)=\prod_i\alpha_i!\).
For a fixed list of \(s\) distinct nonnegative integral exponent
columns \(b_j\), translate all of them by \(L\). After removing
\(\prod_i (mL_i)!\), the moment of order \(m\) of
\(\sum_j a_j X^{L+b_j}\) is
\[
 B_m(a,L)=\sum_{|k|=m}\binom mk a^k\prod_i
                  (mL_i+1)_{\sum_j k_j b_{ij}},                \tag{1}
\]
where \((x)_h=x(x+1)\cdots(x+h-1)\) and \((x)_0=1\).
A witness at \(n\) is a complex height vector \(L\) at which
(1) for \(n\le m<n+s\) have no nonzero common complex vector.
Only polynomials are evaluated at such auxiliary heights.

**Theorem 1 (large prime windows).** Let four distinct offsets
of equal total degree be given in any dimension. Suppose one
of \(n,n+1,n+2,n+3\), in **any** of the four positions, is
\[
             M=kp,\qquad p\text{ prime},\quad
                    p\ge11,\qquad 1\le k<p/4.                 \tag{2}
\]
Then there is a witness at \(n\). The set of starts satisfying
(2) has lower natural density at least \(\log 2\).
In particular the following hold in characteristic zero.

* For each such start the sharp four-order window holds on all
  sufficiently large integral translations \(L=Ta\) on each
  positive integral ray outside a proper algebraic set of
  directions. The exception can depend on the start.
* Choose the heights independently and uniformly on arbitrary
  sets of \(N\) distinct nonnegative integers. With probability
  tending to one every indicated window ending through any
  \(o(N^{1/5})\) holds simultaneously. One can include all
  windows for every shorter sublist up to that terminal bound,
  at the length of the sublist.

The [noncollinear theorem](SFC_MARKED_ROWS_AND_FOUR_COLUMNS.md)
already gives witnesses at all starts in affine dimension at
least two. The case requiring work here is four collinear
offsets. In particular the assertion applies to every binary
homogeneous quadrinomial, independently of all three exponent
gaps. Neither the density statement about orders nor the
one about heights removes the other restriction.

The [opposite height reduction](SFC_OPPOSITE_HEIGHTS_AND_DYADIC_WINDOWS.md#1-a-reduction-for-arbitrary-support-size)
replaces the exponent gaps by three quadratic Gamma equations.
At a prime as in (2), one equation fixes a fractional valuation.
The two others can initially have the same residual root.
For a nonunit constant coefficient, two different error orders
at a simple residual root give the contradiction. For a unit
constant coefficient, the two roots can follow each other
through several derivatives. We compare their series through
degree four.

For background on the residual polynomials, compare
[Hajir](https://doi.org/10.4153/CJM-2009-031-6), Lemma 5.3 in
the preprint (arXiv math/0406307).
That lemma gives a Newton slope for a negative integral parameter
Laguerre family in a specified prime interval. Here the required
property is simplicity away from zero in the residue field and
then separation of two different lifts. We give both arguments
directly. The use of a second comparison after a shared leading
root is related to the
[odd Gaussian calculation](SFC_ODD_GAUSSIAN_SHARED_EDGE_LIFTING.md).

## 1. Three equations and the high order

Mark \(r=M-1\) if this order is in the window, and otherwise
mark \(r=M+1\). Thus the possibilities for the two remaining
offsets \(j\), in addition to the high order \(M\), are
\[
\begin{array}{c|c|c}
 n&r&j\\\hline
 M-3&M-1&-3,-2\\
 M-2&M-1&-2,1\\
 M-1&M-1&1,2\\
 M&M+1&2,3
\end{array}                                                     \tag{3}
\]
Put \(\lambda=1+1/r\) and define
\[
 \begin{split}
 W_m(h)&=m^{-h}(m\lambda-1)_h,\\
 F_m(A,B,C)&=\sum_{i+b+c=m}\binom m{i,b,c}
                        A^i B^b C^c W_m(b+2c),\\
 T_{m,h}&=\binom mh W_m(h)\qquad(0\le h\le m).
 \end{split}                                                    \tag{4}
\]
We prove the following statement separately from its application.

**Theorem 2 (three Gamma equations).** Under (2) and (3),
the three forms \(F_M,F_{M+j_1},F_{M+j_2}\) have no nonzero
common complex vector.

We can assume a proposed solution algebraic, by applying the
weak Nullstellensatz on a nonzero coordinate chart. Use a
valuation \(v\) over \(p\) normalized by \(v(p)=1\) and
\(v(0)=+\infty\). Reductions are in the algebraic closure of
the residue field. In valuation estimates \(O_{\ge b}\)
means valuation at least \(b\).

**Lemma 3 (forced quadratic valuation).** At a proposed solution
we can take \(B=1\), and then
\[
                   v(A)\ge0,\qquad v(C)=1-1/p.                \tag{5}
\]

*Proof.* First normalize \(\min(v(A),v(B))=0\). The pure
quadratic term excludes \(A=B=0\). Write \(\epsilon=1\)
for \(r=M-1\), and zero for \(r=M+1\).
For \(2\le h\le2M\) the exact valuation is
\[
            v(W_M(h))=-h+1+\epsilon+
                                   \lfloor(h-2)/p\rfloor.      \tag{6}
\]
Indeed the numerator consists of \(M\lambda+s\) from \(s=-1\)
through \(h-2\). For the minus mark \(M\lambda=M^2/(M-1)\)
has valuation two, and each positive multiple of \(p\)
in the index range gives valuation one. For the plus mark
\(M\lambda/p\equiv2k\bmod p\) and the multiples
\(s=lp\) have \(2k+l\ne0\bmod p\) by (2).
Also \(v(W_M(1))=-1\) and \(W_M(0)=1\).

At \(v(C)=1-1/p\), the benchmark is
\(E=k+\epsilon-M\), attained by the pure quadratic term and,
if \(B\) is a unit, by the pure linear term.
For \(h=b+2c=M+c-i\ge2\), subtracting this benchmark from
the term valuation gives the lower bound
\[
  v\binom M{i,b,c}+i(1-1/p)
                 +1-2/p-\{(c-i-2)/p\},                       \tag{7}
\]
where braces denote fractional part. For \(i>0\) this is
positive. For \(i=0\) and \(p\nmid c\), the binomial valuation
is at least one, since \((1+x)^M=(1+x^p)^k\bmod p\).
For \(i=0,\ p\mid c\) the bound is zero. The terms with
\(h=0,1\) are strictly above \(E\).
Thus lowering \(v(C)\) gives a unique minimum at the pure
quadratic term. We must have \(v(C)\ge1-1/p\).

In the two other rows all the \(W_m(h)\) are integral at
\(p\), so a nonunit \(B\) would make \(A^m\) uniquely lowest.
Scale to \(B=1\). Raising \(v(C)\) strictly above \(1-1/p\)
now makes the pure linear term alone lowest in the high row.
This proves (5).

Throughout the two lower rows a term with \(c>0\) has higher
valuation than the term obtained by replacing the \(c\)
quadratic factors by linear ones. The quotient contains
\(\binom{b+c}{c}C^c\) and the \(c\) extra rising factors
divided by \(m^c\). Thus the increase is at least \(c(1-1/p)\).
The comparison is only needed for nonzero terms. In particular
\(A=0\) is impossible because the pure linear term would be
alone lowest.

## 2. Two elementary separation principles

**Lemma 4 (simple roots and different precisions).** For \(0\le L<p\)
and \(j\) a unit at \(p\), the monic polynomial
\[
 R(x)=\sum_{l=0}^L \binom Ll\, a^{\underline l}j^{-l}x^{L-l},
 \qquad a^{\underline l}=\prod_{s=0}^{l-1}(a-s),              \tag{8}
\]
with \(a\) integral at \(p\), has only simple nonzero roots
after reduction. If \(P,Q\in\mathbb Z_p[x]\), a unit \(X\)
reduces to a simple root of \(P\) and a root of \(Q\), and
\(v(P(X))\ge b\) with \(0<b\le1\), then \(v(Q(X))\ge b\).

*Proof.* The coefficient ratio in (8), in cross-multiplied form,
gives
\[
              xR''+(1+a-L+jx)R'-jL R=0 .
\]
At a nonzero repeated root of multiplicity \(d\) between two
and \(L\), the first term alone would have order \(d-2\),
since \(d(d-1)\) is a unit. For the second assertion, lift the
irreducible polynomial of the residual root over \(\mathbb F_p\)
to a monic polynomial \(H\) over \(\mathbb Z_p\).
Division gives \(P=HP_1+pP_2\), \(Q=HQ_1+pQ_2\),
with \(P_1(X)\) a unit by simplicity. Thus \(v(H(X))\ge b\),
as required.

For the other case we use the following observation. A polynomial
\(G(A,C)\in\mathbb Z_p[A,C]\) with a specified simple root
of \(G(A,0)\) modulo \(p\) in \(\mathbb F_p\) has a unique
root \(A(C)\in\mathbb Z_p[[C]]\) lifting it. Indeed first lift
the constant term digit by digit using the unit derivative,
then solve for each higher coefficient by the same derivative.
For \(v(C)>0\) the series converges and gives the only solution
in this residue class, as the divided difference of two such
values is a unit. If two such series differ modulo \(p\)
through degree four they cannot agree at \(v(C)=1-1/p\).
Among terms of degrees zero through four the finite valuations
have distinct fractional parts, and some such valuation is
at most \(4(1-1/p)\). The remaining terms are strictly higher.
The same reasoning applies to the difference after dividing
out a common scalar if the resulting coefficients are integral.

## 3. Nonunit constant coefficient with the minus mark

**Lemma 5 (minus mark, nonunits).** For \(r=M-1\) no common
zero as in (5) has \(v(A)>0\).

*Proof.* Write \(m=kp+j=Lp+d_0\) with \(0<d_0<p\).
Here \(L=k\) for \(j=1,2\), and \(L=k-1\) for \(j=-2,-3\).
For \(h=lp+d,\ 0\le d<p,\ h\le m\),
\[
             v(T_{m,h})=l+{\bf1}_{d\ge2}+{\bf1}_{d>d_0}.       \tag{9}
\]
Indeed \(m\lambda/p\equiv-jk\bmod p\). The multiples
\(s=ap\) in \(-1\le s\le h-2\) give factors \(m\lambda+s\)
of valuation exactly one: for \(j=1\) one has \(a\le k-1\),
for \(j=2\) one has \(a\le k\), and for negative \(j\) use
\(|j|k+a<4k<p\). The last indicator follows by counting
multiples of \(p\) in the factorials of the binomial coefficient,
since \(m<p^2\).

Let \(z=v(A)>0\). Minimizing \(v(T_{m,h})-hz\) must give
a tie. The lower polygon in (9) through positive slopes runs
from \(1\) to \(Lp+1\) with slope \(1/p\) if \(L>0\),
then to \(m\) with slope \(1/(d_0-1)\) if \(d_0>1\).
Indeed the indices \(lp+1\) have values \(l\), and at
slope \(1/p\) every other index is strictly above their line.
Beyond \(Lp+1\) all the remaining values are \(L+1\).
The index zero cannot improve the minimum for \(z>0\).
The possible last slopes for the two rows in each pair (3)
are different and strictly greater than \(1/p\). Therefore
only \(z=1/p\) can be common, and we can suppose both
\(L\)'s positive.

Put \(X=A^p/p\), a unit. Divide \(F_m(A,1,C)\) by
\(-p^L A^{d_0-1}\). At \(h=lp+1\), the linear-part terms
become \(c_l X^{L-l}\) where
\[
 c_l=-T_{m,lp+1}/p^l
          \equiv \binom Ll(jk)^{\underline l}j^{-l}\pmod p.  \tag{10}
\]
To see this, reduce the binomial by
\((1+x)^m\equiv(1+x^p)^L(1+x)^{d_0}\).
The first numerator factor is \(-1\bmod p\). In the
remaining \(l\) complete blocks of \(p\) factors, the
nonmultiples contribute \(-1\) per block by pairing inverses,
and the divided multiples give \(a-jk\), \(0\le a<l\).
The denominator reduces to \(j^{l+1}\).
Write \(R_j\) for (8) with \(a=jk\) and this value of \(L\).

The excess valuations at residues \(d=0,1,\ldots,p-1\)
are
\[
                {\bf1}_{d\ge2}+{\bf1}_{d>d_0}+(1-d)/p.        \tag{11}
\]
The entire \(d=0\) part agrees with \(-A R_j(X)\) up to
\(O_{\ge1}\), since \(T_{m,lp}/T_{m,lp+1}\equiv-1\bmod p\).
Terms with a quadratic factor cost at least one in excess.
Indeed the comparison after Lemma 3 suffices unless the
folded linear index has residue one. In that case the first
extra rising factor is divisible by \(p\).

It follows that \(\overline X\) is a root of each residual
\(R_j\). For \(j=1\), all other residues have excess at least
one, so \(v(R_1(X))\ge1\). For each of the other rows the
unique least excess beyond \(d=0,1\) occurs at \(d=d_0\),
with value
\[
            \beta_2=1-1/p,\qquad
            \beta_{-2}=3/p,\qquad \beta_{-3}=4/p.              \tag{12}
\]
We show that its coefficient after summation is a unit.
For each \(l\), the ratio to the \(d=1\) term is
\[
        p A^{1-d_0}\frac{T_{m,lp+d_0}}{pT_{m,lp+1}} .
\]
The fraction reduces to a fixed nonzero constant times
\(l-jk\). Indeed in the product of successive ratios from
\(h=lp+1\) through \(lp+d_0-1\), each ratio is
\((m-h)(m\lambda-1+h)/(m(h+1))\).
Only the first rising factor is divisible by \(p\), and
after division its reduction is \(l-jk\).
The summed coefficient of \(p A^{1-d_0}\) thus reduces,
up to a unit, to
\[
                (L-jk)R_j(\overline X)-\overline X R_j'(\overline X)
                       \ne0
\]
by Lemma 4. In the normalized equation the first two residues
together are \((1-A)R_j(X)+O_{\ge1}\).
We conclude \(v(R_j(X))=\beta_j\) for \(j\ne1\).
In each pair the two bounds therefore give unequal precisions, contradicting
the second assertion of Lemma 4 applied from the higher
precision to the lower.

## 4. Nonunit constant coefficient with the plus mark

**Lemma 6 (plus mark, nonunits).** For \(r=M+1\) no common
zero as in (5) has \(v(A)>0\).

*Proof.* The offsets are \(j=2,3\) and
\[
             m\lambda=2j+(2-j)M+(j-1)M^2/(M+1).
\]
For \(h=lp+d,\ 0\le d<p,\ h\le m\), counting multiples gives
\[
 v(T_{m,h})\ \ge\
        l+{\bf1}_{d\ge p-2j+2}+{\bf1}_{d>j}.                  \tag{13}
\]
The numerator factors start at \(2j-1\) plus the correction
in the display. For \(j=2\) every multiple associated with
an integer \(ap\) in the interval has valuation one, since
\(1\le a\le k<p\). Thus (13) is exact in this row. For
\(j=3\) the divided multiples reduce to \(a-k\), and we
keep the lower bound even at a zero reduction.

For \(j=2\), the lower polygon
at positive slopes consists just of the segment through
\(h=lp+2,\ 0\le l\le k\), with slope \(1/p\).
All other indices are strictly above it by (13), including
the indices preceding two, which cannot improve a minimum
at positive slope. Hence \(v(A)=1/p\). Set \(X=A^p/p\)
as before. Divide the equation at \(j\) by \(T_{m,j}p^k\),
with \(T_{m,j}\) a unit. The \(d=j\) part agrees modulo
valuation at least one with (8) at \(L=k,\ a=(j-2)k-1\),
evaluated at \(X\). Denote this polynomial by \(R_j\).
Indeed the binomial quotient reduces to \(\binom kl\).
The additional \(l\) complete blocks in the rising products
give divided multiples \(a'+(2-j)k,\ 1\le a'\le l\),
and a sign per block from the other factors. Thus the
falling parameter in (8) is
\[
                         a=(j-2)k-1,                          \tag{14}
\]
as the first divided multiple uses \(a'=1\).
The same block calculation for \(0\le d<j\) gives the
same polynomial times \(A^{j-d}T_{m,d}/T_{m,j}\), up to
\(O_{\ge1}\). Thus the residues through \(j\) contribute
a unit times \(R_j(X)\) up to \(O_{\ge1}\). In particular
both residual polynomials vanish at \(\overline X\)
because all the other terms have positive excess.

For \(d>j\), (13) gives excess at least
\[
                1+{\bf1}_{d\ge p-2j+2}+(j-d)/p.
\]
The minimum bound is \((3j-1)/p\), attained only at
\(d=p-2j+1\). Quadratic terms have excess at least
\(1-1/p>8/p\) since \(p\ge11\). Hence \(v(R_3(X))\ge8/p\).
In the \(j=2\) equation the residue \(p-3\) contributes
exactly at \(5/p\). Indeed for \(0\le l<k\),
\[
             \frac{T_{m,lp+p-3}}{pT_{m,lp+2}}
                   \equiv \text{unit constant}\cdot(k-l)\pmod p .
\]
In the successive ratios now the first binomial numerator
\(m-lp-2=(k-l)p\) is the only factor divisible by \(p\).
All rising factors introduced have residues from \(5\)
through \(p-1\). The common multiplier outside the sum
is \(p A^{5-p}\), and its coefficient reduces up to a unit
to \(\overline X R_2'(\overline X)\), nonzero by Lemma 4.
Thus \(v(R_2(X))=5/p\), again impossible.

## 5. Unit constant coefficient with the minus mark

**Lemma 7 (the unit root through degree four).** For \(r=M-1\)
no common zero as in (5) has \(A\) a unit.

*Proof.* The parameter \(\lambda=M/(M-1)\) has valuation
one. Treat it temporarily as a variable. At \(\lambda=0\)
the equations at \(m=M+j\), \(B=1\), are \(A^{m-1}(A-1)=0\).
The unit root is simple. Write \(A_m(C)\) for its integral
power series lift after substituting the actual \(\lambda\).
Coefficientwise,
\[
   A_m(C)=1-\lambda\,L_m(C)+O_{\ge2},\qquad
   L_m(C)=\left.\partial_\lambda F_m(1,1,C)\right|_{\lambda=0}. \tag{15}
\]
Indeed the derivative in \(A\) at the initial root is one,
independently of \(C\). Expansion of the polynomial verifies
(15) modulo \(p^2\), and the unit derivative gives uniqueness
to this precision.

Here are explicit coefficients of \(L_m(C)\), with
\(v_h=(m-1)^{\underline h}/m^h\) for \(0\le h<m\),
\(v_m=0\), and \(L=\sum_{h=0}^{m-1}v_h\):
\[
\begin{array}{c|l}
 c &[C^c]L_m(C)\\\hline
0&L\\
1&-L\\
2&(1-L)/2\\
3&(7-3L)/6-(L+1)/(3m)\\
4&(59-15L)/24-(40L+28)/(24m)+(12L+12)/(24m^2).
\end{array}                                                     \tag{16}
\]
For verification the derivative of \(W_m(h)\) at zero is
one for \(h=1\) and \(-m^{1-h}(h-2)!\) for \(h\ge2\).
Consequently the constant in (16) is
\[
       m-m\sum_{h=1}^{m-1}\frac{v_h}{h(h+1)}=L
\]
by telescoping with \((h+1)v_h=m(v_h-v_{h+1})\).
For \(c\ge1\) summing over the number of linear factors and
setting \(h=b+c-1\) gives
\[
 -\frac{1}{c!m^{c-1}}\sum_{h=0}^{m-1}v_h
              h^{\underline{c-1}}(h+c-1)^{\underline{c-1}} .
\]
The terms added below \(h=c-1\) vanish. To evaluate the sum
write \(S(P)=\sum v_h P(h)\) and divide \(P(h)\) by \(h+1\)
as \((h+1)Q(h)+P(-1)\). The same telescoping gives
\[
 S(P)=P(-1)L+mQ(-1)+mS(Q(h)-Q(h-1)).
\]
Starting with \(S(1)=L\) gives the four displayed rows.

If the two constants \(L\) differ modulo \(p\), (15) separates
the series after dividing their difference by \(\lambda\).
If they agree, the cubic entries differ modulo \(p\) unless
the common residue is \(-1\), since the two orders are distinct
modulo \(p\). At \(L=-1\) the last entry becomes
\(37/12+1/(2m)\), again separating them.
All divisions in (16) are by units. The power series
observation after Lemma 4 now excludes a common value at (5).

## 6. Unit constant coefficient with the plus mark

**Lemma 8 (exceptional residue at 67).** For \(r=M+1\)
no common zero as in (5) has \(A\) a unit.

*Proof.* At \(C=0\), reduction of \(F_m(A,1,0)\) is
\(A^{kp}\) times
\[
            G_j(A,0)=\sum_{h=0}^j\binom jh A^{j-h}
                                      (2j-1)_h/j^h .
\]
All indices above \(j\) are killed either by a binomial
factor or by the first multiple of \(p\) in the rising
product. More generally modulo \(p\), through degree three
in \(C\), we have \(F_m(A,1,C)=A^{kp}G_j(A,C)\), where
\[
 G_j(A,C)=\sum_{b+c\le j}\binom j{b,c,j-b-c}
                A^{j-b-c} C^c (2j-1)_{b+2c}/j^{b+2c}.
\]
Indeed when \(b+c<p\) the multinomial vanishes modulo \(p\)
unless \(b+c\le j\), and when \(b+c\ge p\) the rising
product is zero modulo \(p\).

The two polynomials at \(C=0\) are
\[
        A^2+3A+3,\qquad A^3+5A^2+10A+70/9.
\]
Reducing the second by the first gives \(A+16/9\).
At \(-16/9\) the first has value \(67/81\).
Thus the only possible prime is 67, and the common root there
is 28. Both derivatives are units. Explicitly, with
\(Z=28+48C+63C^2\), substitution in the finite sums gives
\[
\begin{array}{c|cc}
 j&\partial_A G_j(28,0)&G_j(Z,C)\bmod C^4\\\hline
 2&59&61 C^3\\
 3&29&46 C^3
\end{array}
                  \qquad\text{over }\mathbb F_{67}.
\]
Hence the two simple roots have cubic coefficients
\(-61/59=16\) and \(-46/29=40\) there.
The power series observation excludes equality.
This proves Lemma 8, completing Theorem 2 by (3) and Lemmas 3–7.

## 7. Transfer and frequency

For any list covered by Theorem 1 which spans at least a
plane, use the [noncollinear theorem](SFC_MARKED_ROWS_AND_FOUR_COLUMNS.md).
For a collinear list with at least three varying rows, two of
those rows order the points the same way up to choosing their
common orientation. The [three-row argument](SFC_OPPOSITE_HEIGHTS_AND_DYADIC_WINDOWS.md#7-from-binary-projections-to-the-theorem)
uses those two minima and a third row to give witnesses at
every start. The only other possibility has two varying rows
of constant sum with distinct entries. Now (3) uses a mark
which divides none of the other orders, since \(r>3\).
The [opposite height reduction](SFC_OPPOSITE_HEIGHTS_AND_DYADIC_WINDOWS.md#1-a-reduction-for-arbitrary-support-size)
and Theorem 2 give a witness. Every proper sublist has
witnesses at all starts by the
[grid theorem](SFC_TRANSLATION_GRID_WINDOWS.md).
That theorem gives the stated simultaneous range. For a fixed
start the product of nonzero maximal minors on all sublists
has a nonzero leading homogeneous part in the heights.
Outside its zero set on directions, the product has at most
finitely many zeros on each ray. Embedding the finitely
generated coefficient field proves the characteristic-zero
assertions.

Finally, every integer up to \(Y\) with a prime divisor
\(p>2\sqrt Y\) satisfies (2) for sufficiently large \(Y\).
It suffices to take this integer as the start itself.
Such a prime is unique, so the count is
\[
              \sum_{2\sqrt Y<p\le Y}\lfloor Y/p\rfloor
                         =Y(\log 2+o(1)).
\]
Here is an elementary justification. The product of primes
between \(h\) and \(2h\) divides \(\binom{2h}h\le4^h\).
Summing on dyadic intervals gives \(\sum_{p\le x}\log p=O(x)\),
and splitting below and above \(\sqrt x\) gives
\(\pi(x)=O(x/\log x)\). In the prime factorization of
\(\lfloor x\rfloor!\), replacing the exponents by \(x/p\)
costs \(O(x)\) in logarithm by the first bound and convergence
of \(\sum_{p}\log p/(p(p-1))\).
Comparison of \(\log(\lfloor x\rfloor!)\) with the integral
of \(\log t\) gives
\(\sum_{p\le x}(\log p)/p=\log x+O(1)\).
Partial summation on \((2\sqrt Y,Y]\) with weight \(1/\log x\)
gives the claimed reciprocal sum, and the floor errors total
\(o(Y)\). This proves Theorem 1.
