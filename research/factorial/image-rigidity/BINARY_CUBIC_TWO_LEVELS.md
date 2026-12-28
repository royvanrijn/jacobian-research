# Two valuation levels in the three binary cubic rows

Use the notation of [the flat-top note](FLAT_TOP_LINEAR_FORMS.md).
For \(f=(x+y)^3+(x+y)(ax+by)\) put \(N=m+1\), \(m\ge1\).
Three zero factorial moments starting at \(m\) mean
\[
 [a,b]Z_i=0\quad(i=N,N+1,N+2),\qquad
 Z_i(w)=\sum_{e=0}^i\binom ie(2i)_{i-e}w^e .
\]
Brackets include the derivative at coincident nodes. The nodes are algebraic
integers by Theorems 2 and 9 there.

**Theorem 19 (Cube-root obstruction).**
Let \(p\ge173\) be prime and \(p\mid j\) for one of the three degrees,
with \(3j<p^3\). There is no triple with both nodes nonunits at a
place over \(p\). Consequently

* for \(j=N,N+1\) there is no triple,
* for \(j=N+2\) a triple requires \([\mathbb Q(a,b):\mathbb Q]\le8\)
  and the resultant divisibility (R) of Theorem 14.

Thus for all sufficiently large surviving starts **each** degree \(j\)
has largest prime divisor at most \((3j)^{1/3}\). One can use (37) of
[Theorem 15](FLAT_TOP_LINEAR_FORMS.md#effective-degree-bounds-from-three-consecutive-degrees)
as a threshold. Only this last deduction uses the global degree bound.
The two consequences of the local assertion follow from the
[unit calculation](FLAT_TOP_LINEAR_FORMS.md#the-unit-calculation), valid
for arbitrary multipliers.

## Why two variables enter the polygon calculation

For comparison, [Hajir, Lemmas 2.6 and 2.9](https://arxiv.org/pdf/math/0406307#page=7)
identify the polygon of a single Coleman-integral row with that of
a truncated exponential. For \(Z_j/j!\) the parameter there is \(2j-1\)
and the criterion at \(p\mid j\) is that adding \(j,2j-1\) has no
base-\(p\) carry. Here the constant is deleted, carries are allowed
and even on a face we need three simultaneous divided differences.
We use factorial floors directly.

Write \(j=kp,\ k=Ap+t,\ 0\le t<p\). Use \(v(p)=1\) and
\(s=v(a)\le v(b)\), with \(s>0\). Put \(R=b/a,\ w=az\) and use
\(\Delta=[1,R]\) in \(z\). Initially measure weights by \(\nu=v/s\),
so \(a\) has weight one. Put
\[
 L=\nu(p),\quad T=-w^p/(p(p-1)!),\quad V=-T^p/p,\quad
 x=\nu T(a)=p-L,\qquad y=\nu V(a)=px-L .
\]
The Wilson unit in \(T\) keeps the second digit accurate. At the second
tie \(y=0\) we will change the weight unit. Write \(O_h\) for weight
at least \(h\) and use a bar for residue. By
[Lemma 16](FLAT_TOP_LINEAR_FORMS.md#the-same-jump-in-adjacent-rows)
we may take \(x<38\), since \(\log_p(3(N+2))\le 3+1/p\)
and \(1/(u+v)\ge 1/u-v/u^2\) for positive \(u,v\).
In particular \(L>135\).

Here is a uniform specification of the three lower polygons, including
all endpoints. For shift \(l\) in the placement \(0,1,2\), \(-1,0,1\)
or \(-2,-1,0\), set \(n=j+l\). For each \(Q=p,p^2\) put
\[
 d_Q(e)=\left\lfloor{3n-1-e\over Q}\right\rfloor
 -\left\lfloor{2n-1\over Q}\right\rfloor
 +{\bf1}_{e\bmod Q>n\bmod Q}.
\]
Take the lower hull of \((e-1,d_p(e)+d_{p^2}(e))\), \(1\le e\le n\).
It suffices for positive \(s\) to retain 1 and the positive indices
\(e\equiv0,3l\bmod p\) in range. Indeed each level can decrease only
at a multiple of \(Q\) or at \(3n\bmod Q\). The formula follows by
subtracting factorial floors, since \(3j\le p^3-p\). The weight is
the ordinate plus \((e-1)s\). This gives even the degenerate faces.
We next compress the comparison, retaining coefficients on and above
those faces. The important extra comparison is between a term starting
at digit zero and one starting at \(3t\bmod p\).

The following is the case division. The two ties in the table
refer to the two block sizes. Further equalities of weights within
a block are treated inside each case.

| Range of \(s\) | Signs | Main comparison |
|---|---|---|
| \(0<s<1/p\) | \(x<0\) | The top power and its first correction |
| \(s=1/p\) | \(x=0\) | A rotated difference of the first polynomial |
| \(1/p<s<(p+1)/p^2\) | \(x>0,\ y<0\) | The highest power of \(V\) in each column |
| \(s>(p+1)/p^2\) | \(y>0\) | The constant columns, with a resonance at \(s=1/(p-1)\) |
| \(s=(p+1)/p^2\) | \(y=0\) | Two polynomials in a unit \(V\), including their simple roots |

The shifted rows give independent constraints on the same two
polynomial values. At the second tie either column can lose its
leading term. Tracking the other column and the first variation in
\(T\) then distinguishes the nodes, even when their residues agree.

### The first blocks

Use the polynomials of (31) of the flat-top note, now for arbitrary \(k\)
in our range,
\[
 F=(-1)^k Z_k(-T),\quad B=TF'/k,\quad C=(3F-B)/2,\quad
 B'=3F'+F-B,\quad C'=(B-F)/2 .
\]
The coefficients \(f_i,b_i\) of \(F,B\) are
\((-1)^{k-i}(2k)_{k-i}\) times \(\binom ki,\binom{k-1}{i-1}\),
respectively, including \(b_0=0\). Put \(P_l=Z_{j+l}(az)/p^k\).
Up to a common unit \((-(p-1)!)^k\) the expansion is
\[
\begin{aligned}
 P_0&=F,\\
 P_1&=(2+w)C+w^3(B-F)(1+w/2+O_2)/12,\\
 P_2&=(20+8w+w^2)C+w^6(B-F)(1+4w/7+O_2)/720,\\
 w^{3l}P_{-l}&=B H_l(w)+w^{3l}d_l(F-B)g_l(w)\qquad(l=1,2).       \tag{44}
\end{aligned}
\]
Here \(H_l,d_l,g_l\) are as in (25), in particular
\(H_l'(0)/H_l(0)\) gives \(1,4/5\) respectively,
and \(g_l=1+lw/(3l+1)+O_2\). The two positive-row tails in
parentheses are integral polynomials in \(w\) through the end of
the block. All formulas are modulo errors as specified next.

For \(x\ge0\), let \(g_*\) be the least weight of any monomial
of \(F,B\) at \(z=1\). Errors in (44) are sums of
\(p\) times integral polynomials in \(T,w\) times \(F,B\), and
polynomial errors of coefficient weights at least \(g_*+2L\) in \(z\).
The estimate on the latter also holds after \(\Delta\).
For \(x<0\) we only use the coefficient estimate \(g_*+L\).

Here are details ensuring this precision even after a second carry.
In each factorial split off multiples of \(p\), retaining their factorials
**exactly**. For a full block of nonmultiples the product is
\((p-1)!\bmod p^2\) by pairing reciprocal residues. At \(ip\) in
row zero this gives \(f_i T^i\) with the stated common unit, up to
relative error divisible by \(p^2\). For clarity the following table
gives the factors after taking out \(T^i\) and the displayed power
of \(w\), up to a unit from short products. A factor containing \(p\)
is retained to show its order. Empty positions contribute zero.

| row | exponent \(ip+h\) | factor |
|---|---|---|
| 0 | \(1\le h<p\) | \(p(k-i)f_i\) |
| \(l=1,2\) | \(0\le h\le l\) | \([T^i]C\) |
| \(l=1,2\) | \(l<h<3l\) | \(p(k-i)[T^i]C\) |
| \(l=1,2\) | \(3l\le h<p\) | \(f_i-b_i\) |
| \(-l\) | \(-3l\le h\le-l\) | \(b_i\) |
| \(-l\) | \(-l<h<0\) | \(p(k-i)b_i\) |
| \(-l\) | \(0\le h<p-3l\) | \(f_i-b_i\) |

Indeed relative to \(ip\) in row zero the factorials are
\(n!,e!,(n-e)!,(3n-1-e)!,(2n-1)!\) with signs \(+,-,-,+,-\).
Moving their endpoints across a multiple contributes the corresponding
factor among \(pk,pi,p(k-i),p(3k-i),2pk\) or its reciprocal.
For instance in the positive row the initial factor is
\((3k-i)/(2k)\), and at \(3l\) the further ratio
\((k-i)/(3k-i)\) cancels the possibly nonunit denominator.
In the negative row the initial ratio is \(i/k\), replaced at zero
by \((k-i)/k\) up to sign. This also handles \(i=0,k\) by the
binomial formulas above. All other factors are short products
of units \(u+p(\alpha k+\beta i)\), with \(p\nmid u\), or their
inverses. Their reductions give exactly the coefficients computed
in (25), (31), by the same short products. Modulo \(p^2\) their
corrections are \(p\) times affine functions of \(i,k\). Summing
the \(i\) terms applies \(T\,d/dT\), which preserves the integral
span of \(F,B\) over integral polynomials by the displayed differential
identities. This proves the error assertion. Multiplying the negative
rows by \(w^{3l}\) avoids any division by the second node.

### Consequences of the three rows

In this paragraph weights can also be rescaled so that \(a\) has
weight \(\omega\) between 1 and \(1+1/p\), with all other weights
rescaled accordingly. Normalize \(F,B,C\) together so that the lesser
weight of \(F,B\) at 1 is zero. In the applications below the loss
from \(g_*\) is at most \(\nu(p)\), as the block calculations will show.
For \(x<0\) there is no loss. Both values and divided differences of
the normalized \(F,B\) are integral. More explicitly the following
deductions can be made ignoring errors of weight at least 20.
To justify this even before knowing integrality at the second node,
let \(m_0\le0\) be the minimum of zero and the weights of
\(\Delta F,\Delta B\). The error bound after differencing is at
least \(\nu(p)+m_0\). Row zero bounds \(\Delta F\) to this precision.
A positive row then bounds \(\Delta B\) by at least
\(\min(\omega,\nu(p)+m_0)\), using \(\Delta C=(3\Delta F-\Delta B)/2\).
With only negative neighbours use the row at \(-2\) after multiplication,
subtracting the common \(P_{-2}\) value times \(\Delta w^6\).
It bounds \(\Delta B\) by at least \(\min(0,\nu(p)+m_0)\).
Thus \(m_0=0\).

Write subscripts \(a,b\) for evaluation. In all placements
\(\Delta F=O_{20}\). The following rules record the additional
information we need.

* **First.** Eliminating \(\Delta C\) from the two positive rows
  gives \(C_a,C_b=O_{2\omega}\) and
  \(\Delta C=O_{3\omega}\). Thus \(F_a\) is a unit.
  More precisely, with \(J=1+R+R^2\),
  \[
   C_a/F_a=-5a^2 J/6+O_{3\omega},\qquad
   \Delta C/F_a=a^3 J/3+O_{4\omega}.                              \tag{45}
  \]
  Indeed the two leading equations are
  \(2\Delta C+a C_a+a^3 F_a J/6=0\) and
  \(20\Delta C+8a C_a=0\) to the indicated precision.
* **Middle.** \(\Delta B=O_\omega\) and
  \(B_a J=O_\omega\) from the two neighbours. If \(B_a\) has
  positive weight then
  \(\Delta B/F_a=3a/2+O_{\omega+\min(\omega,\nu B_a)}\).
  When \(J\) is a unit this gives
  \[
    B_a/F_a=3a/(2J)+O_{2\omega},\qquad
    B_b/B_a=R^3(1+O_\omega).                                      \tag{46}
  \]
* **Last.** With \(\lambda=\nu B_a\ge0\), one has \(\lambda\le4\omega\)
  and
  \[
   \Delta B=O_{\min(\lambda+\omega,4\omega)},\qquad
   \nu J\ge\min(\omega,4\omega-\lambda).
  \]
  If \(J\) is a unit, \(\lambda=4\omega\). In particular when
  \(\bar R=1\), \(\nu\Delta B=4\omega\).

For detail, in either negative row put
\(E_l=d_l(F-B)g_l\). The exact common-value condition gives
\[
 B_b H_l(b)=R^{3l}\{B_a H_l(a)-a^{3l}(R-1)\Delta E_l\}
\]
up to the errors of (44), which after differencing cost at least
20. The sign here uses \(\Delta E_l=(E_l(b)-E_l(a))/(R-1)\).
In the last placement eliminate \(\Delta B\) as in (33), giving
\[
 {B_a H_2(a)}\,\Delta(z^3 H_1/H_2)
       =-a^3\Delta E_1+a^6 (H_1/H_2)(b)R^3\Delta E_2
\]
when \(R\) is a unit. Equivalently one may first divide the
common-value equation at \(-2\) by \(R^3\). For nonunit \(R\)
the divided expression \(B_b/R^3\) is interpreted using the
original rows as explained below. These estimates yield the stated
bounds since \(\nu\Delta E_i\ge\min(\omega,\nu\Delta B)\)
and \(\nu\Delta E_1=\omega\) if \(\nu\Delta B>\omega,\lambda>0\).
More explicitly, with \(u=\nu\Delta B\), the elimination and
\(\Delta(z^3H_1/H_2)=H_1(0)J/H_2(0)+O_\omega\) give
\(\lambda+\nu J\ge\min(\lambda+\omega,3\omega+\min(u,\omega))\).
The \(-2\) equation and \(\Delta z^6=(1+R^3)J\) give the
same lower bound for \(u\). Substituting once again gives the
two inequalities in the last placement.
If \(\lambda>4\omega\), the \(-2\) row first gives
\(\nu\Delta B>4\omega\), contradicting the elimination.
At \(\bar R=1\), \(\Delta z^6\) is a unit.

For accuracy when \(R\) is not a unit one can avoid division altogether.
In the **unmultiplied** negative row, the terms with \(h<0\)
in the table are \(T^i w^h,\ i\ge1\), so at \(b\) their weights
gain at least \((p-6)\nu R\) over their weights at \(a\).
In using a divided error after removing \(R^{3l}\), terms with
\(i\ge1\) and coefficient errors of order \(p^2\) therefore still
have weight at least 20. For the first-order corrections to \(B\)
the differentiated expression is a combination of \(B\) and
\(T(F-B)\), both divisible by \(T\) as polynomials. Thus in
(44) at \(b\) one may absorb a relative \(O_{20}\) into the
coefficient of \(B_b/R^{3l}\), and the other error is \(O_{20}\)
since \(T_b/R^{3l}=T_a R^{p-3l}\) for \(x\ge0\).
For \(x<0\) use the coefficient estimate directly. This proves
the divided version, including the factor \(R^3\) in (46).
If \(R=0\), the unmultiplied negative principal terms at zero
vanish exactly. The same equations apply with these terms zero.

## Before the second tie

If \(x<0\), the common leading power of \(F,B,C\) is \(T^k\).
The first placement is impossible and the others force \(R=\zeta+O_1\)
for a primitive cube root \(\zeta\). In the middle this follows from
\(J=O_1\), in the last from the same bound. Equality of \(F\) forces
\(3\mid k\). If \(t\ne0\), the next coefficient of \(F\) is
\(-2k^2\), a unit. For \(-x\le1\) its difference cannot cancel,
as \(R^{pk}=1+O_p\) and \(\bar R^{p(k-1)}\ne1\).
Otherwise \(\Delta B\) has weight greater than one. This also holds
for \(t=0\) since all coefficients of \(F-B\) contain \(2k\).
But then the middle positive row requires weight one since \(C_a\)
is a unit. In the last placement the elimination gives
\(R^3=1-(b-a)/5+O_2\), and row \(-1\) gives
\(B_b/B_a=1-6(b-a)/5+O_2\), also impossible.

If \(x=0\), we may assume \(A>0\), or else use Theorem 14
when \(3k<p\). For \(A=0,\ 3k>p\) use the argument here with
the qualification at zero below. Reduction gives
\[
 \bar F=T^{Ap}(-1)^t Z_t(-T),\qquad \bar B=T\bar F'/t\quad(t>0)
\]
by the last \(p\) factors in the rising product and the binomial
digits. When \(t=0\), \(\bar F=\bar B=T^k\) and the preceding
argument using \(F-B\) applies. For \(t>0\) the nonzero roots of
\(\bar F\) are simple by (21) applied to the factor of degree \(t<p\).
At nonzero roots of \(B\) or \(C\) the derivative is \(F\), a unit.
Thus there is no normalization loss. At a second node reducing to
zero we have \(B_b=0\) in the residue field and the row rules would
require \(F_b\ne0\) there. This is impossible for \(A>0\) or if the interval
\([2t,3t-1]\) contains a multiple of \(p\). In the remaining
case \(A=0\) with \(p<2t<3t<2p\), the constant of \(F\)
is a unit and so is \(F'(0)\) by the coefficient ratio.
This is exactly the simple zero of \(B\) treated in (35).

For explicit justification of the use of
[the tie proof of Theorem 14](FLAT_TOP_LINEAR_FORMS.md#expansions-at-the-tie),
the only further degree-dependent step there is (32).
At a nonzero common value with \(D=D'=0\),
\(D(T)=F(\gamma T)-F(T)\), \(\gamma=\zeta^p\), we have equality
of both \(F,B\) in the residue field. If \(B\ne F\), differentiating
\(2C'=B-F\) gives a nonzero first derivative of the rotated
difference of \(C\), so \(D''\ne0\). If \(B=F\), then
\((B-F)'=2F'\ne0\) there and \(\gamma^2 F'(\gamma T)-F'(T)
=(\gamma-1)F'(T)\ne0\). Thus \(D'''\ne0\) in this case.
The multiplicity is at most three and is two at a \(C\)-root.
This proves (32) with more than the needed precision. Now (44)
is (31) after a unit change of scale \(w=\rho z\),
\(\rho^p=-p(p-1)!\), and normalization at the first node.
The first-placement proof following (32) uses only simple \(C\)-roots,
the double rotation and precision through weight seven. In the
middle and last placements the unit \(B\) proof uses (33) and
the same rotation. The positive-weight \(B\) proof (34)–(35)
uses simple \(B\)-roots, the expansions at them through weight
\(2\lambda\le8\), and \(k\) a unit. These checks cover all its
hypotheses, including the zero node. Hence those arguments exclude
this tie too.

### The second digit and its two starting columns

Suppose \(x>0\). First let \(t>0\). Define
\[
 c=\lfloor3t/p\rfloor,\quad r=3t-cp,\quad b_0=\lceil2t/p\rceil,
 \quad \epsilon=c+1-b_0,\qquad D=r-p\epsilon .
\]
Here \(\epsilon=1\) exactly when \(r<t\).
For \(i=Ip+h,\ 0\le h<p\), in range,
\[
 v(f_i)= A-I+\epsilon+[h>t]-[h\ge r],\qquad
 v(b_i)=v(f_i)+[h=0]\quad(i>0).                                 \tag{47}
\]
Indeed the binomial costs \([h>t]\) and the rising product counts
multiples from \((2A+b_0)p\) through \((3A+c-[h\ge r])p\)
with the upper endpoint decreased by \(Ip\). For \(t=0\) instead
\(v(f_i)=A-I+[h>0]\), \(v(b_i)=A-I\) for \(i>0\).
These counts include all second-level contributions since \(3k<p^2\).

For \(t>0\) use coordinates
\[
 U=F-B/3=2C/3,\quad M=B/3,\qquad
 T U'=T(-U+2M)/3,\quad T M'=3kM+T(U-2M)/3 .
\]
Divide both by \(p^{A+\epsilon}\) here and below, suppressing the
common factor. Group powers by their residue modulo \(p\).
The part of \(U\) at residue zero and of \(M\) at residue \(r\)
are exactly
\[
                G(V),\qquad Q=T^r p^{-\epsilon} H(V).           \tag{48}
\]
These define integral polynomials \(G,H\) by (47).
The weight of \(Q\) before evaluation of \(H\) is
\(d_*=rx-\epsilon L\). When \(\epsilon=0\), \(r\ge3\);
when \(\epsilon=1\), \(p-r\ge3\). To see this, the two ranges
without carry are \(t<p/3,\ p/2<t<2p/3\), and the other two
are \(p/3<t<p/2,\ 2p/3<t<p\).

We record the reductions up to separate nonzero constant factors.
Put \(J_{a,b}(V)=(-1)^a H_{a,2a+b}(-V)\), where
\(H_{a,s}(w)=\sum_i\binom ai(s)_{a-i}w^i\).
Then
\[
\begin{array}{c|cc}
 &G&H\\ \hline
 \epsilon=0 &J_{A,b_0}&J_{A,b_0}'\\
 \epsilon=1 &(3A+c)J_{A,b_0}-V J_{A,b_0}'&J_{A,b_0}.
\end{array}                                                       \tag{49}
\]
For \(A=0\) in the first line \(H=0\).
Indeed removing the multiples of \(p\) from \(f_{Ip}\) gives,
apart from a constant independent of \(I\),
\((-1)^{A-I}\binom AI(2A+b_0)_{A-I+\epsilon}\).
Here the full blocks of nonmultiples contribute a sign
\((-1)^{A-I}\) up to a constant, cancelling the alternating
sign of \(f_{Ip}\) up to a constant. The sign in the displayed
coefficient comes from \(T^p=-pV\). At \(Ip+r\) the rising part loses its last multiple, and
the binomial contributes a constant times \(A-I\) after removing
a borrow when \(r>t\), by the three factorials. When \(r<t\)
there is no borrow. The factor \(i/(3k)\) at \(r\) reduces to one.
These are (49). The nonzero polynomials have unit constants
and leading coefficients, degrees \(A,A-1\) or \(A,A\), respectively.
Their roots are simple and disjoint. In fact (21) gives
\(VJ''=(3A+b_0-1-V)J'+A J\), with degree below \(p\).
For the second line \(c=b_0\) and the derivative of
\((3A+c)J-VJ'\) at a root equals \((2A+c)J\), a unit.
This also gives the following useful rule near a root of \(G\).
Its logarithmic-variable derivative \(VG'\) is a nonzero constant
times \(VH\) in the first line, and times \(VH\) in the second
as well, at that root. Only the first line will need this rule.

For \(t=0\) divide by \(p^A\). The residue-zero columns of \(F,B\)
are \(G(V),H(V)\), with reductions proportional by a **common**
unit to
\[
               J_{A,0}(V),\qquad VJ_{A,0}'(V)/A .                \tag{50}
\]
This follows from the same factorial count. Here \(A>0,\ 3A<p\).
The other columns of \(F\) cost an extra \(p\) as a factor.
The first nonzero digit of \(B\) contributes \(T(G-H)\) modulo
that factor, by \(B'=3F'+F-B\).

For example, take \(p=173,\ k=247\), so \(j=42731\).
Then \(A=1,\ t=74,\ r=49,\ \epsilon=1\). The two columns
are \(G(V)\) and \(T^{49}H(V)/p\), with \(G,H\) proportional
modulo 173 to \(3V-12,V-3\) respectively. At the second tie
the second column has a weight advantage of 124 in units of
\(1/p\) unless its polynomial loses weight. At residue \(V=3\)
the first polynomial stays a unit. Treating the second column
as always dominant would miss precisely such a possibility.

If \(y<0\), the last \(V\)-column in each group dominates. For
\(t>0,\epsilon=0\) we have \(F\) led by \(G\) and
\(B/F\) led by \(-T/(3t-1)\) of weight \(x<1\). If
\(\epsilon=1\), \(F\) is led by \(Q\), with
\(U/F\) led by \(2T/(3(r+1))\), since \(L-rx>x\).
These statements follow from (47) or the first coefficient step
in the two differential identities. The leading monomial forces
\(R\) to be a unit by equality of \(F\). In either case the
first placement is impossible, and the other two require a primitive
cube ratio in residue and \(\Delta B=O_1\). The indicated term
of weight \(x\) then has nonzero difference since
\(\bar R^p\ne1\), a contradiction. When \(t=0\), \(B,F\)
are led by the same \(V^A\) and \(F-B\) by a unit times \(V^{A-1}\).
The first placement is excluded and \(R=\zeta+O_1\) in the others.
Then \(3\mid A\). If \(-y\le1\), the term of degree \(A-1\)
in (50) contradicts equality of \(F\) as before. Otherwise
\(\Delta B\) has weight greater than one, again impossible.
All these comparisons have zero normalization loss.

## Beyond the second tie

Take \(y>0\). Throughout this section the loss is zero. In (48)
the constant dominates in each nonempty column. We give the cases
in order of the relative weight \(d_*\).

### A dominant carried column

Suppose \(t>0,\epsilon=1,\ d_*\le0\).
If \(d_*=0\), \(U\) and \(M\) are units, even if \(F\) cancels.
The first placement fails and the others force a primitive cube
ratio and equality of \(M\) in residue. This would give
\(\bar R^{pr}=1\), whereas \(3\nmid r=3t-cp,\ c=1,2\).
For \(d_*<0\), \(F\) and \(B/3\) are led by \(Q\).
The same argument excludes the middle and last placements.

For the first, normalize by weight \(d_*\). Put \(S=R^p\),
\(X=T(a)\). Necessarily \(\bar S^r=1\). If \(\bar R=1\),
the divided difference of \(F\) with respect to \(z^p\)
is a unit after normalization by the leading monomial
(the leading exponent in \(z^p\) is \(r\)). Hence
\(\Delta z^p=O_{20}\), also giving \(\Delta C=O_{20}\),
contrary to (45). Thus \(\bar R\ne1\) and \(J\) is a unit.
In \(U\) the constant has relative weight \(-d_*\) and the next
contribution from \(Q\) is \(2TQ/(3(r+1))\).
The difference of that contribution has exact weight \(x\).
All other nonconstant terms have higher weight, since
\(y-d_*=(p-r)x>x\) and \(x-d_*>x\). Formula (45) therefore
requires \(x=3,\ d_*=-2,\ 3r=p-5\).

Here the variation of the ratio itself matters. Lift \(\bar S\)
to the root \(\gamma\) of order dividing \(r\). Then
\(\nu(S-\gamma)=3\): in \(F\) the first correction to \(Q\)
from its own column is \(-2tTQ/(r+1)\), with unit coefficient,
and the constant term cancels in the difference. Thus \(R\)
differs from its unramified root-of-unity lift by weight \(3/p\).
Put \(K=X/a^3\). From (45) and the two terms just computed,
\[
 K=u(R^3-1)+O_1,\qquad K^{-r-1}=v_0 J+O_1
\]
for unramified units \(u,v_0\). Indeed \(\Delta C/F_a\) is led
by \(X(\gamma-1)/((r+1)(R-1))\), while \(C_a/F_a\) is led by
a constant times \(p/X^r\) and \(p/(X^r a^2)\) is a fixed unit
times \(K^{-r-1}\). But \((R^3-1)^{r+1}J\) cannot be constant
to weight one. Its logarithmic derivative has numerator
\(3(r+1)R^2+(2R+1)(R-1)\) over \(R^3-1\), a nonzero quadratic
or lower polynomial in residue. The first nonconstant Taylor
coefficient which is a unit thus has index at most three,
giving weight at most \(9/p\). This excludes the first placement.

### The column at zero dominates

Now \(t=0\) or \(d_*>0\) (use \(+\infty\) for an absent column).
\(F\) is a unit and \(B\) has positive weight. Only the middle
and last placements remain. For \(t>0\) the candidates for \(B\)
are \(3Q\) and \(-TG(0)/(3t-1)\), the latter when \(r\ne1\).
If \(r=1\) the carry has \(d_*=x-L<0\) in our range.
For \(t=0\) the candidates are \(H'(0)V,TG(0)\).
Here and below candidates are read at their first nonzero order,
so a tie permits cancellation. When the smaller weight is below
one, the row rules require a primitive cube ratio. For \(x<1\)
and \(t>0\) in this case there is no carry and \(B\) is led
by the \(T\) term. For \(t=0,\ x<1\) it is led by the \(V\)
term since \(y<x\). Either contradicts \(\Delta B=O_1\).
For \(x>1\) the following comparisons suffice.

* If \(0<d_*<x\), then \(y>x\) and \(F-F(0),B\) are led
  by \(Q,3Q\). Thus \(\bar S^r=1\), precluding a primitive
  cube ratio. With \(J\) a unit the middle requires
  \(\lambda=1,\nu\Delta B=1\) and the last requires
  \(\lambda=4\). In the latter, the \(-2\) equation gives
  \(B_b/B_a\equiv R^6\) in residue. Since \(B_b/B_a\equiv1\),
  only \(\bar R=1,-1\) remain. The first requires
  \(\nu\Delta B=4\), impossible since the leading difference
  cancels by \(F\). We handle the opposite ratio below.
* If \(d_*>x\) or \(t=0\), \(B\) is led by the \(T\) term.
  The middle is impossible. In the last, \(x<4\) would require
  a primitive cube ratio with \(\nu\Delta B>x\), impossible.
  Thus \(x=4\). Now \(F-F(0)\) is led by a unit times \(T\)
  for \(t>0\), or a unit times \(pT\) for \(t=0\), by the
  coefficient ratio and \(y>L+x\). In the latter case the
  error in the row zero equation needs care, as detailed below.
* If \(d_*=x\), then \(x=p/r\ne4\), \(y>x\). Only the last
  placement with \(x<4\) is possible. Here \(\Delta B\) has
  weight greater than \(x\) and the two leading columns in
  \(F-F(0),B\) are independent. Indeed the coefficient of
  \(T G(0)\) in \(U\) is \(-1/3\). Hence \(\bar R=1\),
  \(\lambda=4,\ \nu\Delta B=4\).

We give the details for the possible exceptions in this list.
At \(0<d_*=4<x,\ \bar R=-1\), \(r\) is even.
Here \(F\) gives \(\nu(S^r-1)=x-4\), since the next
nonconstant term of \(F\) is the \(T\) term with nonzero
difference. With no normalization loss (44) gives precision
\(L\) in row zero. Thus \(\nu(R+1)=(x-4)/p\).
But \(B_b/B_a=1+O_{x-4}\) and row \(-2\) gives
\(R^6=1+O_{\min(1,x-4)}\), impossible.

For \(t=0,\ y>0\) the row zero error has weight at least \(2L\).
Indeed the noninitial digits contain \(p(k-i)f_i=pk(f_i-b_i)\).
The initial digit already has that precision. Thus for \(x=4\)
in the second case the leading difference really forces
\(\bar R=1\) for either \(t\), and \(\nu\Delta B>4\)
contradicts the last row rule.

At \(x=1,\ t=0\) we have \(y=1\), so \(F-F(0)\) led by
the \(V\) term forces \(\bar R=1\). The middle is impossible
and the last again requires \(\lambda=\nu\Delta B=4\).
This and the third case above have the same diagonal check.
Write \(e=\nu(R-1)\) and \(h=\nu(S-1)\). A coincident pair
would have \(\nu\Delta B\ge L\) by differentiation in \(z\).
Otherwise \(B\), as a polynomial in \(z^p\), has first derivative
of weight \(x\) at 1. This follows for \(t=0\) from its \(T\)
term and for \(d_*=x\) by cancellation of the two terms in its
value, with exponents \(1,r\) distinct modulo \(p\).
All higher Taylor coefficients have weight at least \(x\).
Thus \(h-e=4-x,\ h=pe\) by the binomial theorem.
The first derivative of \(F\) in that variable is \(kB_a\).
All Taylor coefficients of positive degree below \(p\) have weight
at least \(\nu k+x\) by \(TF'=kB\), and those of higher degree
at least \(x\) by the floors. Hence the linear increment wins:
\(x+h>4\), and for \(t=0\) also \(x+(p-1)h>L+4\).
The resulting \(\nu\Delta F=\nu k+4+h-e\) contradicts row zero
with its indicated precision.

### The resonance \(x=y=1,\ t>0\)

Only the no-carry case occurs here with \(d_*>0\).
\(B\) has weight one. The last placement would require a primitive
cube ratio and \(\nu\Delta B>1\), contrary to its \(T\) term.
In the middle \(\nu\Delta B=1\), so \(\bar R\ne1\),
and \(J\) is a unit. Also \(R\) is a unit, since the nonzero
principal term in the unmultiplied \(-1\) row at \(a\) has
weight \(1-3\) and for nonunit \(R\) every such term gains at
least \((p-3)\nu R\) at \(b\). Put \(\xi\) equal to the
unramified root-of-unity lift of \(\bar R\), \(\gamma=\xi^p\).
From (46) and \(B/F\) led by \(-T/(3t-1)\),
\[
 \xi^p=\xi^3,\quad R=\xi+O_1,\quad
 X/a=-h_0/(1+\xi+\xi^2)+O_1,\qquad h_0=3(3t-1)/2.
\]
Indeed \(R^{p-3}=1+O_1\) by that ratio. Thus \(S=\gamma+O_p\)
and \(V(a)/X=-X^{p-1}/p=(X/a)^p (p-1)!\) is unramified
to weight \(p-1\), with residue \(K=h_0/(1+\gamma+\gamma^2)\).
Here \(A>0\), since otherwise the \(T\) term of \(F\) alone
would contradict \(\bar S\ne1\).

Write
\[
 f_{u,b}(W)=\sum_{i=0}^5 {(-W)^i\over i!}
               \prod_{h=0}^{i-1}{u-h\over 3u+b-1-h}.
\]
Use through degree three for \(A=1\). Through degree one the
leading \(F\) equation is equality of
\(f_{t,0}(W)f_{A,b_0}(KW)\) and
\(f_{t,0}(\gamma W)f_{A,b_0}(\gamma^3 KW)\) in residue.
It requires
\[
                2t(3A+b_0-1)=-3A(3t-1)^2 .                       \tag{51}
\]
In particular \(t\ne1\) (then \(b_0=1\)). Thus \(r\ge6\)
and the same equality holds through degree five, or three
for \(A=1\). Indeed before column \(r\) the coefficient ratios
give precisely \(f_{t,0}\) times (49), since the digit ratios
through degree five are independent of \(I\) modulo \(p\).
All denominators used are units by \(r\ge6,\ 3A+c<p\) and
the indicated truncation. Successive powers of \(X\) have distinct
weights and all scalar comparisons are unramified to the requisite
precision. This proves coefficientwise equality.

Take formal logarithms. If \(\gamma\ne-1\), the second coefficient
shows \(\gamma+\gamma^{-1}\in\mathbb F_p\): after cancelling
\(1-\gamma^2\), the multiplier of the second log coefficient
of \(f_{A,b_0}\) is
\[
 h_0^2{1+\gamma^2+\gamma^4\over(1+\gamma+\gamma^2)^2}
 =h_0^2{\gamma+\gamma^{-1}-1\over\gamma+\gamma^{-1}+1}.
\]
That log coefficient is nonzero by subtraction of the square
of the linear coefficient divided by two (\(2A+b_0-1\ne0\)).
Since \(\gamma^p=\gamma^3\), its order must then be four.
For either order two or four the odd log coefficients give
zero odd coefficients of \(f_{t,0}(W) f_{A,b_0}(h_0 W)\)
through the truncation: for odd \(i\) the factor
\((1+\gamma^i+\gamma^{2i})/(1+\gamma+\gamma^2)^i\) is one.

Here is the small integer elimination for that impossible condition.
Put \(P_i\) equal to the reduced numerator over the integers of
coefficient \(i\) in this last product with \(t,A\) indeterminate,
including the indicated \(h_0\). Write \([P,Q]_u\) for the resultant
in \(u\). Signs and factors supported at \(2,3,5\) can be discarded
in the following integer outputs.

* For \(A=1\) the resultants in \(t\) of \(P_1,P_3\) specialized
  at 1 have remaining factors \(43,419\) for \(b_0=1,2\).
  The roots of \(P_1(t,1)\) modulo 419 in the second case are
  \(12,97\), both below \(p/2\).
* For \(b_0=1\) use \([P_1,[P_3,P_5]_A]_t\), since \(P_1\)
  is independent of \(A\). The remaining product is \(29\cdot5783\cdot18749\).
  The roots of \(P_1\) modulo the latter two primes are
  \(809,5617\) and \(171,14412\) respectively. Only the first
  root of each pair is below \(p/3\), and at that root
  \(\gcd_A(P_3,P_5)\) has no root in the prime field.
* For \(b_0=2\) put \(E_i=[P_1,P_i]_A/(3t-1)\) for \(i=3,5\).
  The divided factor is a unit on our domain. The remaining product
  in \([E_3,E_5]_t\) is \(7^3\cdot11\cdot631\cdot10897993\cdot217777489\).
  Modulo the last three primes the common roots of the undivided
  resultants are respectively \(282,421\), \(236103,7265329\)
  and \(24252479,145184993\). None lies between \(p/2\)
  and \(2p/3\).

For reproducibility this is the full rational calculation in PARI/GP 2.15.4
(run with `gp -q`, no inputs). The constant factors can also be
checked by Sylvester determinants. Root lists use the gcd with
\(t^p-t\) in the indicated prime field.

```gp
z=3*x-1; h=3*z/2;
f(a,b)=sum(i=0,5,(-'w)^i*prod(j=0,i-1,(a-j)/(3*a+b-1-j))/i!);
res(a,b)=polresultant(a,b,x);
{
for(b=1,2,
  L=f(x,0)*subst(f(y,b),'w,h*'w);
  P=vector(3,i,numerator(polcoef(L,2*i-1,'w)));
  if(b==2,print("419 ",polrootsmod(subst(P[1],y,1),419)));
  print(factor(res(subst(P[1],y,1),subst(P[2],y,1))));
  if(b==1,
    print(factor(res(P[1],polresultant(P[2],P[3],y))));
    for(i=1,2,p=[5783,18749][i];print(p," ",polrootsmod(P[1],p))),
    E=vector(2,i,polresultant(P[1],P[i+1],y));
    print(factor(res(E[1]/z,E[2]/z)));
    for(i=1,3,p=[631,10897993,217777489][i];
      print(p," ",polrootsmod(gcd(Mod(1,p)*E[1],Mod(1,p)*E[2]),p)))))
}
L=f(x,0)*subst(f(y,1),'w,h*'w);P=vector(3,i,numerator(polcoef(L,2*i-1,'w)));for(i=1,2,p=[5783,18749][i];t=[809,171][i];print(polrootsmod(gcd(subst(P[2],x,Mod(t,p)),subst(P[3],x,Mod(t,p))),p)))
```

## The second tie

Here \(x=p/(p+1)\) in the old weights. For this section change
weights to \(\nu(p)=p\). Thus
\[
  \nu X=1,\quad \nu a=\omega=1+1/p,\quad X=T(a),\quad
  V_a=-X^p/p,\quad T_b=SX,\quad V_b=S^p V_a,\quad S=R^p .
\]
Keep the conventions of (44)–(46). For unit \(R\) let
\(\xi,\gamma=\xi^p\) be the root-of-unity lifts of \(\bar R,\bar S\).
For \(h=\nu(S-\gamma)<p/(p-1)\) we have
\(\nu(R-\xi)=h/p\), and \(\nu(S^p-\gamma^p)=ph\).
This follows by the binomial theorem. In particular at \(h\ge1\)
the latter weight is at least \(p\). All unramified scalars agreeing
in residue agree through weights strictly below \(p\).

### Reading the two columns at a unit

First take \(t>0\). Use (48) and put \(g=\min(\nu G_a,\nu Q_a)\).
Here \(d_*=D\). By (49),
\[
 \min(0,D)\le g\le\max(0,D).
\]
Up to the common scaling already removed, \(g_*=\min(0,D)\)
when both columns occur (zero if the second is absent).
The values of \(U,M\) have minimum weight \(g\). Through relative
weight one they are
\[
 \begin{split}
 U&=G+T(-G/3+2Q/(3(r+1))),\\
 M&=Q+T(G/(3(1-r))-2Q/3).                                      \tag{52}
 \end{split}
\]
Omit the \(TQ\) term of \(U\) if \(r=p-1\), and the \(TG\)
term of \(M\) if \(r=1\). These columns are already in \(G,Q\),
respectively. The expressions use residues for unit constants.

To check the expansion and its precision, group the equations for
\(U,M\) by digits \(h\). At each digit other than the respective
starting digit \(0,r\), multiply the preceding pair by \(T\),
take the indicated linear combination on the right, and divide
coefficientwise by \(i\) or \(i-3k\) at exponent \(i\).
The denominators are units. In residue they are \(h,h-r\).
The error in each such replacement has weight at least
\(p+1+g_*\ge g+2\), including at the wrap from \(p-1\) to zero.
Iteration through two steps gives (52), and iterating further
cannot lower the bound. More precisely, for any fixed digit cutoff
in weight, iterate until the remaining coefficient bound exceeds
that weight. This expresses the two values as sums of terms
\[
       T^i p^j P(V),\quad T^{i+r}p^{j-\epsilon} P(V)
       \quad(i,j\ge0),                                          \tag{53}
\]
with integral polynomials \(P\). The terms with \(j=0\) are
constant multiples of \(T^iG,T^i Q\), by taking the denominators
at their residue representatives. For \(j>0\) one has \(i\ge1\).
Indeed the reciprocal of each unit denominator differs from its
representative by a multiple of \(p\) coefficientwise. The iteration
can be done with the unreduced exponent \(i\) of each step, keeping
\(T^p=-pV\) only for the initial grouping. Negative starting indices
have zero coefficient. This proves (53) with coefficientwise errors
of arbitrarily high weight. At the second node the formulas have
the same bounds when \(G_b,Q_b\) have weights at least \(g\).
This follows in turn from (52) by inversion, since \(U_b,M_b\)
have that bound by the row rules. The same inversion works for
nonunit \(R\), since the extra powers then only improve errors.

In what follows, comparisons through relative weight one refer to
division by a scalar of weight \(g\). In particular (44) is valid
with ample precision, since the loss \(g-g_*\le p-1\).
We use \(\lambda=\nu B_a-g\) before normalization. If \(H=0\)
in (49), \(G\) is constant and the formulas remain valid with \(Q=0\).

### Middle and last placements for \(t>0\)

Suppose first \(\lambda=0\). Then \(R=\zeta+O_\omega\) for a
primitive cube root and the two pairs \(U,M\) agree through relative
weight one (meaning the differences have strictly greater weight).
In particular \(S=\gamma+O_{p+1}\) and \(V_b=\gamma^p V_a+O_{2p}\).
For a simple root the displacement from its unramified lift has
the same weight as the polynomial value. Under the indicated rotation,
two displacements of weight \(u<p\) thus differ by the multiplier
\(\gamma^p\) up to absolute weight \(p\). The polynomial values
are related by the corresponding derivative ratio times \(\gamma^p\)
up to relative weight \(\min(u,p-u)\). We use this comparison in (52).

* For \(D>0\), \(g=D\), \(G\) is near zero at both arguments
  and \(H\) is a unit. Thus \(Q\) agrees through relative weight
  one since it agrees in residue after normalization and both \(H\)
  values are unramified up to weight \(D\ge3\).
  For \(G\), lift the simple residue roots
  to unramified roots \(v_a,v_b\) of \(G\). Their difference
  \(v_b-\gamma^p v_a\) has weight at least \(p\).
  More precisely this could affect a relative comparison at weight
  one if \(D=p-1\). In that case equality of the leading \(Q\)
  still gives \(H_b/H_a\equiv\gamma^{-D}\); the derivative ratio
  \(\gamma^p G'(v_b)/G'(v_a)\) reduces to \(\gamma^{p-D}=\gamma\)
  by (49). Thus \(G\) cannot be leading at both nodes with equal
  residues when \(D=p-1\). With \(G\) then of higher weight, the
  \(M\) equation alone contradicts equality through weight one.
  For \(D\le p-2\), the Taylor expansion of \(G\) at the two
  roots gives \(G_b=\alpha G_a+O_{D+2}\) with \(\alpha\)
  unramified. If \(\nu G_a=D\), its residue multiplier must
  be one. If \(\nu G_a>D\), the \(M\) equation alone again suffices.
* For \(D<0\), if \(g<-1\) the \(U\) equation alone is impossible
  since \(G\) is integral. For \(-1\le g<0\), \(H\) is at
  a simple root to weight \(g-D\ge2\) at both nodes, so \(G\)
  is unramified to that precision. If \(g=-1\), differences of
  \(G\) at relative weight one could enter. But the \(M\) equation
  already suffices: expanding \(H\) at its two roots gives
  \(Q_b=\alpha Q_a+O_{g+2}\) for an unramified \(\alpha\) of
  residue one, since \(p-(g-D)\ge2\) when \(g=-1\).
  For \(-1<g<0\) equality of \(U\) forces agreement of the two
  \(G\) residues and hence agreement through relative weight one.
  For \(g=0\), \(G\) agrees through weight one. If \(D=1-p\)
  the \(M\) equation has no \(TG\) term. Here
  \(\gamma^p H'(v_b)/H'(v_a)\) at the lifted \(H\)-roots reduces
  to \(G_b/G_a=1\) by (49). Thus equality of leading \(Q\)
  requires \(\gamma^D=1\). For \(D>1-p\) the same expansion
  gives agreement of \(Q\) through weight one.

Whenever both columns agree through weight one, (52) would require
the first-order matrix to kill a nonzero vector, whereas its
determinant is nonzero for \(r\ne1,p-1\).

In the outstanding case \(D=1-p,\ g=0\), equality in \(U\)
requires \(\bar G_a=\bar Q_a\ne0\). Thus \(C_a\) is a unit.
Both placements require \(\nu\Delta B=\omega\), by the positive
row or by the calculation with \(-6/5\) before (47).
But \(Q_b-Q_a\) is an unramified multiple of \(X\) modulo
\(O_2\). Indeed \(Q=T H/p\), and the linear terms in the two
root displacements cancel up to their unramified constant mismatch
of weight at least \(p\) before multiplication by \(T/p\).
Quadratic terms cost at least \(2(p-1)\) before multiplication.
Hence by (52) the difference of \(M\) is also an unramified
multiple of \(X\) modulo \(O_2\), precluding weight \(\omega\).

Now \(\lambda>0\), so \(G\) leads. In the case \(D<0\), \(g=0\)
and \(H_a,H_b\) have weight at least \(-D\) if \(R\) is a unit.
Consequently \(G_a,G_b\) are units equal through weight one.
This still holds if \(R\) is not a unit. Indeed \(H(0)\) is a
unit and \(Q_b\) must be integral, giving \(\nu V_b\ge -pD/r>1\).
Thus the \(U\) equation in (52) forces \(\bar R=1\).

For \(D>0\) suppose \(0<\lambda\le1\). The last placement
forces \(R=\zeta+O_\omega\) and the middle \(R=\zeta+O_{\omega-\lambda}\).
Thus \(S=\gamma+O_1\) and \(V_b=\gamma^p V_a+O_p\).
For \(\lambda<1\) we have \(g\ge D-1\) by (52), since \(Q\)
must supply weight \(g+\lambda\). For \(\lambda=1\) the
\(TG\) term can itself supply that weight, so in that case we
must also consider \(g<D-1\). Then \(B/F\) is led by
\(-T/(3t-1)\) and its difference has weight one, impossible.
For \(g\ge D-1\) the unit \(H_a\) and \(\lambda>0\) give
\(g<D\). Taylor expansion at the two \(G\)-roots as above gives
agreement of \(G\) through relative weight one
(\(p-g>1,\ g\ge2\)). This contradicts the \(U\) equation.

It remains for \(D>0\) to consider \(\lambda>1\).
Then \(H\ne0,\ g=D-1=:n\ge2\), since \(Q\) must cancel
the \(TG\) term. Here \(R\) is a unit by \(G(0)\ne0\).
At both nodes \(G\) is near a simple root to weight \(n\),
and \(H\) agrees with a nonzero unramified value to that precision.
In particular \(h=\nu(S-\gamma)\ge n/p\), since
\(V_b/V_a\) is within that root ratio to weight \(n\).
Suppose \(\gamma\ne1\). Compare \(M_b-\gamma M_a\) in (52).
After division by \(F_a\), the leading \(Q\) and \(TG\)
contributions each agree with multiplier \(\gamma\) in residue
after removing weight one, since they cancel at both nodes.
Thus the difference has weight at least \(1+\min(h,1)\).
If \(h<1\) the weight is exact: the change in \(S^r\) versus
\(S\) has unit derivative difference after normalizing the leading
terms, since \(r-1\) is a unit. The ratio \(G_b/G_a=1+O_1\)
here follows from (52) and equality of \(U\) through relative
weight one. In the last placement \(\Delta B\) has relative
weight at least \(\min(\lambda+\omega,4\omega)>2\), but
\(M_b-\gamma M_a\) may still see \(M_a\). If \(\lambda<4\omega\)
the last row rule gives \(h\ge\min(p\omega,p(4\omega-\lambda),p)\)
when \(J\) reduces to zero. In particular for \(\lambda<2\)
it already gives \(h\ge1\). For \(\lambda\ge2\) the exact weight
above likewise rules out \(h<1\).

In the middle, if \(\lambda<\omega\) the ratio \(B_b/B_a\)
reduces to one, contradicting the lower bound \(1+\min(h,1)\)
since \(n\ge2\). Thus \(\lambda=\omega\) and (46) requires
\(\xi^3=\gamma\). If \(h<1\), the relative weight of
\(M_b-\gamma M_a\) is then \(\omega+h/p\) by (46).
Equality with \(1+h\) would give \(h=1/(p-1)<n/p\).
So in all cases \(h\ge1\). As \(p-n\ge2\), the two \(G\)
values must agree through relative weight one by the same root
expansion. The \(U\) equation now contradicts \(\gamma\ne1\).

### First placement for \(t>0\)

Here \(M\) leads and \(U\) has relative weight at least \(2\omega\).
For \(D>0\), \(g=D\), \(H\) is a unit and \(\nu G\ge D+1\)
at both nodes. In particular \(R\) is a unit. For \(D<0\),
\(g=-1\): the unit \(G\) must cancel the \(TQ\) contribution to
\(U\). Indeed if \(H_a\) were a unit then \(g=D\le-3\) and the
\(TQ\) term alone would lead in \(U\). The same cancellation
at \(b\) requires a unit \(R\), since for nonunit \(R\),
\(G_b\) is a unit while \(T_b Q_b\) has positive weight.
Thus \(\nu H\ge -1-D\ge2\) in this case.

Suppose \(\gamma\ne1\). We show that the small value \(U_a\)
has an impossible fractional weight. In both signs \(H_b/H_a\)
is an unramified unit up to weight two in the following sense.
For \(D>0\) this follows from the \(G\)-roots. For \(D<0\)
it requires a rotation estimate, which we give first.
Set \(n=-1-D\ge2\). Then \(G_b/G_a\) is unramified to
weight \(n\). The leading cancellation in \(U\) yields
\[
  G_b/G_a=S+O_1
\]
since \(Q_b/Q_a=1+O_1\). Hence \(S=\gamma+O_1\) and
\(V_b=\gamma^p V_a+O_p\). Expanding \(H\) at its two simple
roots now proves the assertion, since \(p-n\ge2\).

Since \(Q_b/Q_a=S^r H_b/H_a\), (52) and equality of \(M\)
through relative weight two give in both signs
\[
 S/\gamma=1+{2\over3r}(\gamma-1)X+O_2 .                          \tag{54}
\]
Indeed \(G\) has relative weight at least one, and the term
\(-2TQ/3\) gives the displayed correction. It follows that
\(\nu(R-\xi)=1/p\), and (45) gives
\[
             \nu U_a-g=2\omega+{\bf1}_{\xi^3=1}/p .              \tag{55}
\]
We spell out the precision in comparing this with the analytic
terms in \(U\). Work modulo relative weight \(5/2\).
A sum of unramified multiples of \(X^i\), with distinct integral
weights below \(5/2\) after normalization, cannot have the weight
in (55). The following comparison produces such a sum.

* For \(D<0\), let \(\alpha\) be the unramified ratio of the two
  \(G\)-values at the lifted \(H\)-roots. It reduces to
  \(\bar\gamma\ne1\). In \(U_b-\alpha U_a\) the \(G\) terms
  cancel to relative weight at least three. In the other terms
  one can divide by \(Q_a\), use \(Q_b/Q_a=1+2(\gamma-1)X/3+O_2\)
  and \(G_a/Q_a=-2X/(3(r+1))+O_2\) from cancellation.
  The result is a sum of unramified multiples of \(X,X^2\)
  modulo \(O_{5/2}\). In (53) all errors from denominator
  replacements have relative weight at least \(p+1+D+1\ge3\).
* For \(D>0\) take \(\alpha=\gamma^p G'(v_b)/G'(v_a)\)
  at the unramified lifts of the two \(G\)-roots.
  Its residue is \(\bar\gamma^{p-r}\) by (49).
  The difference \(G_b-\alpha G_a\) has absolute weight
  at least \(p\) or \(2(D+1)\), whichever is smaller.
  If \(r<p-1\), comparison in \(U\) through relative weight
  one therefore forces \(\bar\alpha=\bar\gamma\) from cancellation
  with \(TQ\). If \(r=p-1\) this equality already holds.
  To compute the difference through absolute weight \(D+5/2\),
  Taylor expansion leaves only the unramified constant mismatch
  and an unramified multiple of \(S^p-\gamma^p\). In the latter
  replace \(V_a\) by its lift. By (54), writing
  \(c_1=2(\gamma-1)/(3r)\), we have
  \[
    S^p-\gamma^p=\gamma^p(-c_1^p p V_a+p c_1 X)+O_{p+2}.
  \]
  Thus after division by \(X^D\) the extra terms are unramified
  multiples of \(p/X^D,pX/X^D\). Replace \(p=-X^p/V_a\)
  and \(V_a\) by its lift in those coefficients. These are
  integral powers of \(X\), of weights \(p-D,p+1-D\).
  The other terms of \(U_b-\alpha U_a\) divided by \(X^D\)
  are again unramified multiples of \(X,X^2\) to the required
  precision: use (54), the lifted \(H\)-values, and the leading
  cancellation for \(G_a/X^D,G_b/X^D\) from (52). In (53) the
  only possible further correction has \(i=j=1\) in the first
  family when \(D=p-1\). This too is an unramified multiple
  of \(pX/X^D\) to the indicated precision.

In both comparisons \(\Delta U\) has relative weight at least
\(3\omega\), so the left side has the weight (55) since
\(1-\alpha\) is a unit. The integer weights on the right, grouped
by like powers before reduction, exclude it.

### Coincident residues for \(t>0\)

In all three placements at \(\bar R=1\) the relative weight of
both \(\Delta M,\Delta U\) is
\[
             l=3\omega,\ \omega,\ 4\omega
\]
respectively. This follows from (45), (46) and the last row rule.
Write \(\mu=\nu\Delta z^p,\ \sigma=\nu\Delta z^{p^2}\).
If \(\mu\le6\), the binomial theorem gives
\(\nu(R-1)=\mu/(p-1)\) and
\(\sigma-\mu=\min(p\mu,p)\) except for possible increase at
equality of the two arguments. For larger \(\mu\) the gain is
at least \(p\). These conventions include \(R=1\) via derivatives.

Here are the divided versions of (52). In the first placement
\(g=D\) for \(D>0\) or \(-1\) for \(D<0\). In the others \(g=D-1\)
for \(D>0\) (the \(TG\) term must cancel), or zero for \(D<0\).
Thus the smaller column in absolute size is near a simple root
when measured before its factor \(T^r/p^\epsilon\) is applied:
\(G\) for \(D>0\), \(H\) for \(D<0\).
Put \(a_0=g-g_*\), so \(2\le a_0\le p-1\).
Let \(m\) be the smaller relative weight of \(\Delta G,\Delta Q\).
Then
\[
 m\ge\min(l,1+\mu),\qquad \sigma\ge a_0+\min(m,\mu).             \tag{56}
\]
For the second bound, if \(D>0\) use the unit divided difference
of \(G\) in \(V\). If \(D<0\) use that of \(H\), after removing
the factor in \(Q\), whose own relative variation costs at least
\(\mu\). For the first bound, the terms with \(j=0,i\ge1\)
in (53) cost at least \(1+\min(m,\mu)\) upon differencing.
The terms with \(j>0\) cost at least
\(p+1-a_0+\min(\mu,\sigma)\ge2+\mu\).
This gives (56) by moving the higher-weight corrections to the
other side.

For \(D>0\), \(\Delta Q\) has relative weight
\(D-g+\mu\) whenever \(\mu\le l\), since \(H\) is a unit
and \(\sigma>\mu\). For \(\mu>l\) its weight is greater than
\(l\). In the \(M\) equation the additional first-order \(TG\)
term matters only if \(g=D-1\). There \(Q\) cancels
\(TG/(3(1-r))\) in value, so differencing their explicit \(T\)
powers gives a unit factor \(r-1\) times the leading contribution
of \(Q\). The \(\Delta G\) correction costs at least \(1+m\).
Consequently \(\mu=l\) in the first placement and \(\mu=l-1\)
in the others. For \(D<0\), \(\Delta G\) has relative weight
at least \(\sigma-g\). In the \(U\) equation the first explicit
\(T\) correction is a unit times \(T\) relative to weight \(g\)
(it comes from \(Q\) in the first placement, \(G\) in the others).
Thus \(\mu=l-1\) by (56). In particular \(\mu>l\) cannot work:
both the anchor variation and all corrections would cost more than \(l\).

In the middle this gives \(\mu=1/p,\ \sigma-\mu=1\), contrary
to (56). Otherwise \(\mu>2\), and \(R=1\) is already excluded.
Set \(h=\nu(S-1)>\mu\). In \(F(SX)-F(X)\) the linear Taylor
term has relative weight \(h+\nu B_a-g\), since \(k\) is a unit.
In the first placement the second summand of that weight is zero,
in the last it is \(4\omega\). For positive indices below \(p\)
the Taylor coefficients in \(S-1\) are relatively integral:
iterate \(T\,d/dT\) on \(F,B\) and divide by unit factorials.
In the last placement every positive coefficient in this range
even has relative weight at least one, since \(B_a\) does and
\(TB'=3kB+T(F-B)\). Higher indices lose at most \(a_0\)
by the coefficient bound. Thus the linear term wins strictly
(\(1+h>4\omega\) in the last placement). After division by
\(R-1\) this contradicts \(\Delta F=O_{20}\) in normalized units.

### Zero middle digit at the second tie

It remains to consider \(t=0\). There is no normalization loss
by (50). Modulo \(O_{20}\) we may use the unramified polynomials
\(G=J_{A,0}\), \(H=VG'/A\), after removal of a common unit.
Here
\[
 F=G(V),\qquad B=H(V)+(G(V)-H(V))(T+O_2).
                                                                    \tag{57}
\]
In fact the parentheses are \(1-\exp(-T)\) through degree 19,
by the coefficient recurrence of \(B'=3F'+F-B\) in nonzero
digits. All errors are coefficientwise, also for divided differences.

If \(B_a\) is a unit in the middle or last placement, the cube
rotation \(R=\zeta+O_\omega\) again applies. The two values of
\(V\) are related by this rotation raised to \(p^2\), to weight
at least \(p\). The proof of (32) above applied to \(G,H\) shows
that the \(H\)-values agree through weight two. Here (57) can be
used to weight \(p\) for \(F\) since all its other digits have the
extra factor \(p\), and (44) also gives that precision.
The \(B\) difference in (57) then has weight one if \(G-H\)
is a unit and weight at least two otherwise: in the latter case
\(V_a\) is within weight at least \(p/3\) of an unramified lift
by the rotation argument. The former contradicts \(\Delta B=O_\omega\).
In the latter \(C\) is a unit and both placements require weight
exactly \(\omega\), also impossible.

In the first placement lift the two residue values of \(V\)
to roots \(v_a,v_b\) of \(3G-H\). These are nonzero and simple,
with \(G\) a unit. Put \(\delta_i=V_i-v_i\).
Since \(H=3G,\ H'-3G'=G-H=-2G\) at the roots, (45) and
(57) give
\[
 \delta_a=-X+O_2,\qquad \delta_b=-SX+O_2 .
\]
Equality of \(F\) gives \(\delta_a/v_a=\delta_b/v_b+O_2\)
since \(G'=3AG/V\) at the roots and their \(G\)-values agree
modulo \(p\). If \(\bar R\ne1\), then \(S=v_b/v_a+O_1\).
Hence \(V_b=\gamma^p V_a+O_p\) with \(\gamma^p=\gamma\).
The double rotation for \(G\) gives \(\nu\delta_a\ge p/2\),
impossible. At \(\bar R=1\) the unit divided difference of
\(G\) forces \(\sigma\ge20\). Thus (57) and (45) require
\(\mu+1=3\omega\), consistent with large \(\sigma\) but not
with the actual derivative of \(F\). We give the higher precision
check below.

For the other two placements let \(\lambda=\nu B_a>0\).
Lift the residues of \(V_a,V_b\) to roots \(v_a,v_b\) of \(H\).
Here \(v_a\ne0\), and \(G(v_a),G(v_b)\) agree modulo \(p\)
and are units. At either nonzero root,
\[
 G(V_i)=G(v_i)+{A H(V_i)^2\over 2v_i G(v_i)}
                    +O_{3\nu H(V_i)},\qquad H'(v_i)=G(v_i).     \tag{58}
\]
If \(\lambda<1\), the \(H\)-values have weight \(\lambda\)
and the same leading residue by the row rules and (57).
Then (58) gives \(\bar R=1\), contrary to \(\lambda<1\).
For \(\lambda=1\), the row rules give a primitive cube ratio
and \(S=\gamma+O_1\). The two displacements are related by
\(\delta_b=\gamma^p\delta_a+O_p\). At least one has weight
one since (57) requires the \(T\) difference to cancel.
Then (58) gives \(\gamma^p=1\), impossible.

Thus \(\lambda>1\), with \(H(V_a)/G(V_a)\) led by \(-X\).
If \(R\) is a nonunit, (58) and \(G'(0)\) a unit give
\(\nu V_b=2,\ \nu T_b=1+2/p\). By (57) this is also
\(\nu B_b\), contrary to (46), which would give
\(\omega+6/p^2\), or to the \(-2\) equation giving weight
at least \(4\omega\) in the last placement.
Suppose next \(\bar R\ne0,1\). Both \(B\)-values have weight
greater than one, and (58) gives \(\gamma^2=\gamma^p\).
Also \(\delta_a,\delta_b\) have weight one with leading ratio
\(\gamma\). Thus \(\nu(S^p-\gamma^p)=1\) and
\(\nu(S-\gamma)=1/p,\ \nu(R-\xi)=1/p^2\).
By (58) the \(H\)-values agree with multiplier \(\gamma\)
through weights below two. Hence
\[
                (B_b-\gamma B_a)/F_a=(S-\gamma)X+O_2 .
\]
In the last placement \(\lambda\ge2\) is impossible by this
identity and the bound on \(\Delta B\). For \(\lambda<2\)
the required cube rotation gives much higher precision for \(S\).
In the middle, \(\lambda<\omega\) is impossible by
\(\Delta B=O_\omega\). Thus (46) gives
\[
 S-\gamma={3a\over 2X}\,{R^3-\gamma\over 1+R+R^2}+O_1 .         \tag{59}
\]
The right hand side forces \(\xi^3\ne\gamma\).
Multiplying (59) by \(X/a\) and taking \(p\)-th powers
already contradicts the residues. On the left this gives
\[
  -(S^p-\gamma^p)V_a/X\equiv\gamma-\gamma^2
\]
since \(X^p/a^p=V_a/(p-1)!\) and
\(\delta_b,\delta_a\) are led by \(-\gamma X,-X\).
The right gives \(3(\gamma^3-\gamma^2)/(2(1+\gamma+\gamma^2))\).
Thus \(2\gamma^2+5\gamma+2=0\) in residue. The roots are reciprocal,
so \(\gamma^p=\gamma^2\) would force order one or three,
both excluded.

Finally let \(\bar R=1\) and \(\lambda>1\) in the middle or last
placement. We have \(\lambda=\omega,4\omega\) respectively,
and \(\nu\Delta B=\lambda\). If \(\sigma\le1\), (57) gives
\(\nu\Delta B=\sigma\) since the explicit \(T\) variation costs
\(1+\mu>1\). Otherwise the \(G\) divided difference in \(V\)
has weight one since \(G'=AH/V\) and \(V_b-V_a\) has weight
greater than one. Thus \(\sigma\ge19\) by (57).
This forces \(1+\mu=\lambda\), impossible in the middle
since \(\mu=1/p\) gives \(\sigma=1+1/p\).

For both outstanding diagonal cases (first and last),
\(\mu=3\omega-1\) or \(4\omega-1\). Now use the exact \(F\)
of (44). The error in \(P_0\) has weight at least \(2p\)
by the factor \(pk\) as in the case \(y>0\). The derivative
in \(S\) has weight \(p+\lambda\), with \(\lambda=0\) in the
first placement. As in the preceding diagonal check the higher
Taylor coefficients of indices below \(p\) have weight at least
\(p\), improved to \(p+1\) in the last placement, by \(TF'=kB\)
and \(TB'=3kB+T(F-B)\). Higher indices are integral.
Since \(h=\nu(S-1)>\mu\), the linear term wins strictly, giving
\(\nu\Delta F=p+\lambda+\mu<2p\). This is the final contradiction.

## Scope and finite checks

As a check on the two block decompositions, run
`python3 research/factorial/image-rigidity/binary_cubic_two_levels.py`
from the repository root. The [checker](binary_cubic_two_levels.py)
uses only integer arithmetic and inverses of units. For every prime
from 13 through 43 and \(1\le k<p^2/3\), it forms the five factorials
directly, checks the first normalization at \(ip\) modulo \(p^2\)
after removing all powers of \(p\), and compares (47) and the two
residue polynomials in (49) or (50) up to scalars. For the primes
through 23 it also checks both floors and the first block residues
of every nonconstant coefficient of the five shifts. The internal
run under CPython 3.12.3 passed for 2680 digit pairs and 2980440
row coefficients. These primes exercise the column formulas at
small sizes. No lifting assertion depends on this finite sample.
The exact elimination at (51) is separate and was run with the
displayed PARI/GP code.

The argument proves the local assertion of Theorem 19. It leaves
open triples all of whose prime divisors satisfy the three cube-root
bounds, and the bounded-degree unit alternative in the last placement
below the global threshold. The proof and arithmetic checks are internal.
