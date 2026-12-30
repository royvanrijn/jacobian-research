# Plane isometries through span six

Use the [trace minus fourteen normalization](FOUR_BRAID_ARC_RIGIDITY.md#an-integral-orbit-test-at-trace-minus-fourteen).
Put \(\Lambda=\mathbb Z[t^{\pm1}]\), \(\bar t=t^{-1}\), \(c=t+t^{-1}\), and
\[
 Y=\operatorname{diag}(-t,1),\qquad
 Z=\begin{pmatrix}1-c&-c(t-1)\\1-t^{-1}&c-1\end{pmatrix},\qquad
 E=\operatorname{diag}(1,-1),\qquad F_s=E ZY^s Z E .
\]
Let \(R\in\mathrm{GL}_2(\Lambda)\) preserve \(\operatorname{diag}(1,c)\)
and satisfy \(R(-1)(1,1)^t=(1,1)^t\). Write \((f,g)^t\) for its
first column. We classify \(R\) up to a scalar \((-t)^a\) and
left and right powers of \(Y\).

**Proposition.** If the Laurent span of \(g\) is five or six, the
following lists suffice, with \(\epsilon=\pm1\).

| Span | Representatives |
| --- | --- |
| 5 | \(ZY^{2\epsilon}Z,\ F_{2\epsilon}\) |
| 6 | \(ZY^{3\epsilon}Z,\ F_{3\epsilon},\ -Z F_{\epsilon},\ -F_{\epsilon} Z\) |

In particular, at \(u=2,\rho=2,n(L)=-14\) under the two unit Jones
hypotheses, the closures are unknots whenever \(g=0\) or its span
is at most six. Indeed the [lower spans](FOUR_BRAID_ARC_RIGIDITY.md#the-first-possible-failure)
add only words and the alternatives \(F_{\pm1}\).
The [even order fold comparison](FOUR_BRAID_BURAU_IMAGE.md#comparing-the-fold-at-even-orders)
excludes all the indicated alternatives involving \(F_s\) for
actual braids, since their total exponent of \(F_1\) is one of
\(\pm1,\pm2,\pm3\). The other representatives pass the
[orbit criterion](FOUR_BRAID_ARC_RIGIDITY.md#an-integral-orbit-test-at-trace-minus-fourteen).

## A finite bound for the lower entry

At \(-1\) the isometry fixes a nonisotropic vector, so it is \(I\)
or \(-Z(-1)\). Thus \(g(-1)=0,-2\), respectively. The equation
\[
                        f\bar f+c g\bar g=1
\]
gives \(g(1)=0\) by integrality. Write \(g=\pm t^m(t-1)H\)
where \(H\in\mathbb Z[t]\) has nonzero constant term, positive
leading coefficient and degree four or five. Then
\[
 |H(-1)|\le 1,\qquad c(2-c)|H(t)|^2\le 1
                      \quad (|t|=1,\ 0<c<2).
\]
At a primitive sixth root the norm \(a^2+ab+b^2\) of \(a+bt\)
shows that \(H\) is congruent modulo \(\Phi=t^2-t+1\) to one
of \(r=0,\pm1,\pm t,\pm t^2\). Since \(\Phi(-1)=3\) we have
\(H(-1)=r(-1)\). Hence
\[
 H=r+(t^3+1)K,\qquad K=k_0+k_1t+k_2t^2\in\mathbb Z[t].
\]
The two bounds at \(c=1/2,3/2\) give
\[
 |K|\le\frac{1+2/\sqrt3}{\sqrt{2+c^3-3c}}
 <\begin{cases}11/4&c=1/2,\\7/3&c=3/2.\end{cases}
\]
Indeed the squared denominator is \(5/8,7/8\), respectively. Now
\[
 |K|^2=\left(k_1+(k_0+k_2)c/2\right)^2+(k_0-k_2)^2(1-c^2/4).
\]
The last summand at \(1/2\) gives \(|k_0-k_2|\le2\). Subtracting
the two bounded linear expressions gives
\(|k_0+k_2|<2(11/4+7/3)\), hence \(|k_0+k_2|\le10\).
Consequently \(|k_0|,|k_2|\le6\) and \(|k_1|\le5\).

For these integer ranges and the seven remainders, impose the
degree and endpoint conditions and the seven inequalities at
\(c=j/4,\ 1\le j\le7\). The survivors are
\[
 \begin{aligned}
 H_2&=(t-1)(t^3+1),& H_3&=\Phi(t^3+1),\\
 P&=2t^5-2t^4+t^3+2t^2-2t+2,& Q&=t^5-t^4+t^2-t+1
 \end{aligned}
\]
and \(P^\#,Q^\#\), where \(p^\#=t^{\deg p}\bar p\).
For an exact enumeration write \(H=\sum_{i=0}^5 h_i t^i\).
Starting with \(p_0=2,p_1=j\), use \(p_{n+1}=jp_n-16p_{n-1}\),
so \(p_n=4^n(t^n+t^{-n})\). Test
\[
 j(8-j)\left(4^5\sum_i h_i^2+
       \sum_{i>k}4^{5-i+k}p_{i-k}h_i h_k\right)\le16\cdot4^5 .
\]
The [checker](verify_four_braid_span.py) enumerates this whole box.
These tests are necessary conditions. To finish the classification
we use the Laurent identity for the norm.

## Factoring the upper entry

Put \(N_H=1-c(2-c)H\bar H=f\bar f\).
For \(Q,Q^\#\), the reduction of \(t^7 N_H\) modulo two has
valuation three at \(t^2+t+1\). This prime is self-reciprocal
and therefore has even valuation in a nonzero norm. This excludes both.

For the other four polynomials use
\[
 \begin{aligned}
 A_2&=t^6-2t^5+2t^4-t^2+2t-1,\\
 A_3&=t^7-2t^6+3t^5-t^4-t^3+2t^2-2t+1,\\
 D&=2t^5-2t^4+t^2-2t+2 .
 \end{aligned}
\]
Multiplication gives \(N_{H_i}=A_i\bar A_i\) and
\(N_P=N_{P^\#}=(\Phi D)\overline{(\Phi D)}\).
Each of \(A_2,A_3,D\) is primitive, irreducible modulo three
without degree loss, and nonassociate to its reciprocal. As
\(\Phi\) is self-reciprocal and irreducible, unique factorization
in \(\Lambda\) gives exactly the following possibilities up to
units in the entries. The last column follows by multiplication.

| \(H\) | \(f\) | Representatives |
| --- | --- | --- |
| \(H_i\) | \(A_i\) | \(ZY^i Z,\ F_i\) |
| \(H_i\) | \(A_i^\#\) | \(ZY^{-i} Z,\ F_{-i}\) |
| \(P\) | \(\Phi D\) | \(-Z F_{-1}\) |
| \(P^\#\) | \(\Phi D\) | \(-F_{-1} Z\) |
| \(P\) | \(\Phi D^\#\) | \(-F_1 Z\) |
| \(P^\#\) | \(\Phi D^\#\) | \(-Z F_1\) |

Here \(i=2,3\). In the first two rows \(g(-1)=0\) and
\(f(-1)=1\). Conjugating by \(E\) changes the sign of \(g\)
while keeping \(f\), so the two representatives realize both signs.
In the last four rows \(g(-1)=-2,\ f(-1)=-3\), fixing both
unit factors at \(-1\). The signs in front of \(Z\) ensure that
the representatives specialize to \(-Z(-1)\).

In every case choose a representative so that the two remaining
entrywise unit factors equal 1 at \(-1\), hence are powers of
\(-t\). A scalar and left power of \(Y\) match the first columns.
The remaining right factor fixes the first basis vector, so by
orthogonality it is diagonal. It fixes \((1,1)^t\) at \(-1\),
hence is a scalar times a power of \(Y\). This proves the proposition.

## Exact checks

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_span.py
~~~

Internal replay passed for the six sieve outputs, the two
characteristic-two exclusions, the norm and irreducibility checks,
and the twelve first columns and specializations. The bound,
unit adjustments and deduction from the braid image are written
arguments. There is no independent replay, formal verification
or external review.
