# Two paired degrees at every prescribed start

Take four ordinary exponent columns in any dimension, with two
of one total degree and two of a second total degree. Let
\(S\) be the maximum pair distance (sum of squared coordinate
differences divided by the larger entry in each coordinate,
omitting joint zeros). For \(S<1/2\) take the angle between
the two within-pair differences in the metric with weights
\(1/a_\nu\), where \(a_\nu\) is the row minimum on each
varying coordinate. Write \(c\) for the squared cosine.
For integral columns \(c\) is rational even when its square
root is irrational.

**Theorem 1 (rational squared angles).** Fix \(n\ge1\). There is
a computable finite set \(E_n\) of **irrational** real algebraic
numbers in \((0,1)\) with the following properties.

* For any compact subset of \([0,1]\setminus E_n\), all
  sufficiently small \(S\) with \(c\) in that subset give a
  nonzero factorial moment at one of \(n,n+1,n+2,n+3\), uniformly
  over dimension, degree gap and nonzero coefficient vector.
* Write \(H\) for the reduced denominator of \(c\), \(M=n+3\) and
  \(N=\prod_{m=n}^{n+3}\max(1,\lfloor m/2\rfloor)\).
  A sufficient condition is
  \[
                       S\le C_n H^{-8NM}                        \tag{1}
  \]
  with a computable \(C_n>0\).
* For any fixed such offsets, addition of a common exponent
  vector \(Ta\) for any fixed positive integral \(a\) gives the
  window for all sufficiently large integers \(T\). The same
  eventual conclusion holds for the actual term counts on
  deleting terms.

The assertions hold over characteristic zero. In the last part
the row minima can differ from \(Ta\) by bounded offsets. Their
weighted squared cosine converges to the rational value computed
with weights \(1/a_\nu\). The first part then applies, and the
smaller supports have at most one pair, covered by the
[uniform single-pair theorem](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md).
For a fixed ray and start, effective search for the eventual
cutoff also follows by taking the univariate resultant after
stripping common factorials, as in the
[common-ray theorem](SFC_COMMON_TRANSLATION_DOUBLED_DEGREE_BLOCKS.md).
That theorem gives the two-pair case for sufficiently large
starts using high even indices. Here even the first few orders
are included. The threshold may depend on the start.

We define \(E_n\) by exact Gaussian failure below. Although
\(E_1\) is empty, Section 5 shows \(E_2\ne\varnothing\).
Consequently one cannot deduce a uniform bound independent of
the angle just by excluding zeros of these Gaussian systems.

## 1. Four interpolation equations

Let \(I=\{n,\ldots,n+3\}\), \(d\ge1\) the gap and \(t_m=m^d\).
For each \(m\) take a squared node \(\lambda_m\) of
\(\operatorname{He}_m(\sqrt m\,x)\), allowing zero for odd \(m\).
Use the probabilists' Hermite polynomials. By
[the Gaussian factorization (3)–(4)](SFC_DEGREE_GAPS_AND_PAIR_DIRECTIONS.md#1-scaling-the-columns-and-rows),
after undoing row and column scalings, a common Gaussian zero is
equivalent to some such choice and a nonzero vector solving
\[
  P(t_m)^2=\lambda_m Q(t_m),\qquad
  P(t)=A+Bt,\qquad
  Q(t)=q_0+q_1t+q_2t^2=U^2+2\rho UVt+V^2t^2,\quad \rho^2=c.   \tag{2}
\]
The two contrasts have absorbed a factor of \(\mathrm i\).
The condition on the quadratic is exactly
\[
                          q_1^2=4c q_0 q_2.                    \tag{3}
\]
Indeed one can take square roots and adjust a sign, including
the cases of zero coefficients. \(P\) cannot be identically
zero. A nonzero \(Q\) of this form cannot vanish at the two
distinct positive even-index arguments, since when \(UV\ne0\)
both roots divided by \(U/V\) have modulus one. If \(UV=0\),
vanishing at even one positive argument gives \(U=V=0\).
In particular at most one selected node is zero.

Let \(E_n\) consist of all \(c\in[0,1]\) occurring in (2) over
the positive integer gaps. For \(n=1\) the
[triangle inequalities for the initial window](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md#5-two-pairs-at-orders-one-through-four)
exclude (2) for every \(c\). For all starts \(c=1\) is excluded
by the [rank-one determinant](SFC_DEGREE_GAPS_AND_PAIR_DIRECTIONS.md#2-uniform-nonvanishing-at-rank-one).

For later use the nonzero \(\lambda_m\) in any four consecutive
orders have **independent conjugate choices**. More precisely
the joint field degree is the product of \(\lfloor m/2\rfloor\)
over the nonzero choices. At \(m\ge10\) this follows by adjoining
these values last from the [Hermite isolation theorem](SFC_SCALED_HERMITE_ROOT_ISOLATION.md).
For the lower indices let
\(f_m(X^2)=X^{-(m\bmod 2)}\operatorname{He}_m(X)\), so
\(f_m(m\lambda_m)=0\) for nonzero nodes. The first two relevant
polynomials, at 2 and 3, are linear. The table gives primes
at which \(f_j\) for \(\max(4,m-3)\le j<m\) all split simply,
and the listed factor degrees for \(f_m\), also squarefree.

| \(m\) | prime | degrees |
|---:|---:|---|
| 4 | 11 | 2 |
| 5 | 19 | 2 |
| 6 | 191 | 3 |
| 7 | 71 | 3 |
| 8 | 1031 | 4 |
| 9 | 44383 | 1, 3 |
| 9 | 95873 | 2, 2 |

Indeed at such a prime the earlier splitting field embeds in
\(\mathbb Q_p\) by lifting distinct linear factors. Any monic
factor over that field gives, by integrality and reduction,
a factor of the same degree modulo \(p\). For \(m=9\) the
two rows leave no common proper positive factor degree. Thus
adjoining the low indices in increasing order gives the full
product. In particular with any zero pattern fixed, all
combinations of conjugates of the nonzero choices occur. The
table is checked in Section 4.

## 2. A quartic bound for large orders

Suppose \(n\ge7\), \(c\in\mathbb Q\cap[0,1)\) and (2) holds.
Fix the largest even order \(e\in I\), so \(e\ge10\). Hold
the three other nodes fixed. The value \(\lambda_e\) must
have at least five conjugates over their field. All those
values must allow (2), since the equations are algebraic
with rational \(c\) in (3). For example take a solution in
a projective chart over the algebraic closure and extend each
embedding to its coordinates.

If one of the three fixed nodes is zero, it fixes \(P\) up
to scale. After fixing the scale, the two nonzero rows determine
\(Q\) up to addition of a multiple of \((t-x)(t-y)\), with
\(x,y\) their distinct positive arguments. Condition (3) is
quadratic in that multiple with leading coefficient
\((x+y)^2-4cxy>0\). Since \(P(t_e)\ne0\), there are at most
two possible values of \(\lambda_e\).

Now suppose the three fixed nodes are nonzero. Interpolate
\(Q\) from \(P(t_m)^2/\lambda_m\) at those three arguments.
Its coefficients are binary quadrics in \(A,B\). Condition
(3) is a **nonzero** homogeneous quartic in \(A,B\).
To see this, the map from the three coefficients of \(P^2\)
to those of \(Q\) is invertible by interpolation. The squares
of linear forms span the quadratics, so \(q_1\) cannot vanish
identically, settling \(c=0\). If \(0<c<1\), let \(x\) be
one fixed argument and take \(P=t-x\). The coefficient vectors
of \(Q\) and its derivative under \(P\mapsto P+z\) at \(z=0\)
are independent, as are \((t-x)^2,2(t-x)\). Both are in the
plane \(Q(x)=0\). If the quartic vanished identically, the
gradient
\[
                       (-4c q_2,2q_1,-4c q_0)
\]
would annihilate that plane, by homogeneity and differentiation.
It is nonzero and hence proportional to \((1,x,x^2)\).
This gives \(q_0=x^2 q_2,\ q_1=-2cxq_2,\ q_2\ne0\), contradicting
\(Q(x)=0\).

There are therefore at most four projective choices for \(P\).
Each determines at most one \(\lambda_e\) unless
\(P(t_e)=Q(t_e)=0\). In this last case take \(P=t-t_e\) and
divide \(Q\) by \(t-t_e\). The three values \(1/\lambda_m\)
for \(m\ne e\) must be affine in \(1/(t_m-t_e)\), by (2).
That gives a rational linear relation with each coefficient
nonzero, impossible by independent conjugate choices since
each of these indices is at least seven. This contradicts
the five conjugates and proves the exclusion.

## 3. Small starts and arbitrary gaps

For \(2\le n\le6\), suppose again that \(c\) is rational.
By independent conjugacy, at each nonzero node we may choose
any conjugate. For \(m=2,3\) use the unique nonzero values
\(1/2,1\) respectively when required. For \(m=4,\ldots,9\)
use roots in the following intervals, in hundredths,
\[
   (135,137),\ (36,38),\ (183,185),\
   (18,20),\ (214,216),\ (11,13).
\]
The signs of \(f_m\) at the scaled endpoints are opposite.
Thus consecutive selected values of \(\lambda_m\) differ
by at least \(1/4\), including either possible odd zero,
and all have modulus at most four.

Write \(t_1<t_2<t_3<t_4\) locally for the four arguments,
\(L=\max(|A|,|U|)\), \(R=\max(|B|,|V|)\).
For \(d\ge144\) we have
\(t_3/t_2\ge(8/7)^{144}>10^8\).
If \(L\ge\sqrt{t_2t_3}R\), on the first two rows we have
\(t_i R\le10^{-4} L\). Expanding (2) then gives
\[
              |A^2-\lambda_m U^2|
                 \le 5(2\cdot10^{-4}+10^{-8}) L^2<L^2/500 .
\]
Subtracting the two estimates gives \(|U|^2<8L^2/500\),
then \(|A|^2<33 L^2/500\), impossible. In the opposite
case divide by \(t_i^2\) on the last two rows. The same
argument interchanges \(L,R\), \(A,B\) and \(U,V\).
This leaves \(1\le d\le143\).

## 4. Finite rational exclusion

Write \(c=N_0/D_0\) in lowest terms. Choose three rows with
nonzero nodes. The coefficients \(q_0,q_1,q_2\) of their
quadratic interpolant are binary forms of degree two in
\(A,B\). For the remaining row \(l\) set
\[
  L=P(t_l)^2-\lambda_l Q(t_l),\qquad
  H=D_0 q_1^2-4N_0 q_0 q_2.
\]
At a solution these forms of degrees two and four have a
common nonzero vector. The six coefficient rows of their
monomial multiples of degree five therefore have determinant
zero by evaluation at that vector. This uses only necessity
and includes a root at infinity. The determinant is homogeneous
quadratic in \(N_0,D_0\), since exactly two rows use \(H\).

For a prime \(p\) with distinct \(t_i\bmod p\), use all
tuples of nonzero roots \(\lambda_m\) of \(f_m(mX)\) in
\(\mathbb F_p\) at the designated nonzero positions. Retain
the prescribed zero, if any. **All** these tuples must give
vanishing at the same projective \(N_0:D_0\bmod p\).
Indeed after clearing the Vandermonde and nonzero-node
denominators the determinant vanishes on the full product of
conjugates. Reduce in each nonzero variable by its monic
polynomial \(m^{-\lfloor m/2\rfloor} f_m(mX)\). The remainder
vanishes on that product and has degrees strictly below the
individual root counts, so it is zero by repeated interpolation.
All divisions are valid modulo the test primes, which exceed
nine. This proves the claimed simultaneous necessity even if
\(p\mid D_0\).

The [exact replay](verify_sfc_two_pair_angles.py) uses the
standard library. Run from the repository root with Python
3.12.3.

~~~sh
python3 research/factorial/image-rigidity/verify_sfc_two_pair_angles.py
~~~

It checks the table in Section 1 by counting roots in finite
extensions via \(\deg\gcd(f_m,X^{p^k}-X)\). The counts through
the displayed splitting degrees account for the full polynomial
degree and hence also check simplicity. It verifies the interval
sign changes and growth comparison of Section 3. For each
of the five starts, each of 143 gaps and each of three zero
patterns it forms the interpolation coefficients by the
Lagrange formula. The determinant at \(0:1,1:0,1:1\) gives
its three coefficients, and the checker intersects the
projective root sets over tuples, stopping once empty. Every
case had an empty intersection for one prime in this table.

| start | test prime and number excluded |
|---:|---|
| 2 | 1319 (428), 1439 (1) |
| 3 | 1123 (429) |
| 4 | 1013 (429) |
| 5 | 1013 (429) |
| 6 | 1433 (429) |

This excludes all \(2145\) cases. The double-zero pattern
was excluded in Section 1. Together with Section 2 this proves
\(E_n\cap\mathbb Q=\varnothing\) at every start.

## 5. Effectivity, denominators and a genuine exceptional angle

Use the normalized quadrics and resultant of
[Sections 1–3 of the degree-gap argument](SFC_DEGREE_GAPS_AND_PAIR_DIRECTIONS.md).
At an infinite gap each block is a single pair with an even
order. It forces both of its coefficients to vanish, for
every correlation. In fact the resultant there is independent
of \(\rho\). Since the weights converge exponentially, all
sufficiently large gaps have resultant bounded away from zero
uniformly on \([-1,1]\), for all node choices. This step uses
no rationality and is effective by the coefficient bounds
in that argument. Only finitely many gaps remain. For each
tuple the resultant polynomial in \(\rho\) has degree at most
\(2\cdot2^3=16\), is even by the contrast sign change, and
is nonzero at \(\rho=1\). Hence it is a nonzero polynomial
in \(c\) of degree at most eight. Its coefficients are in
the field of the chosen squared nodes, of degree at most \(N\),
because the weight scalings are rational. Taking roots in
\([0,1]\) gives exactly the finite computable set \(E_n\)
on taking the union. The compact-subset conclusion follows
from the same degree-gap argument.

For the rational bound, multiply each of the finitely many
polynomials by a fixed positive integer to make its coefficients
algebraic integers. At a reduced fraction of denominator \(H\),
multiplying this value by \(H^8\) gives a nonzero algebraic
integer. Its norm has absolute value at least one, and all
other conjugates are bounded by a fixed constant times \(H^8\).
Thus the absolute resultant is bounded below by \(c_n H^{-8N}\)
for some effective \(c_n>0\), reducing \(c_n\) to include
the large gaps. At a factorial failure the upper estimate
(6) of the degree-gap argument is \(O_n(S^{1/M})\), proving
(1) on choosing \(C_n\) sufficiently small.

**Proposition (a limiting obstruction).** The set \(E_2\)
contains a point already at \(d=1\).
Take \(P(t)=t-3\) and select the nodes at orders 2 through 5
with squares \(1/2,0,(3+\sqrt6)/4,1+\sqrt{10}/5\).
Interpolate \(Q\) at \(2,4,5\) with respective values
\(2,4/(3+\sqrt6),20/(5+\sqrt{10})\). Its coefficients are
\[
   q_0=(40+60\sqrt6-32\sqrt{10})/9,\quad
   q_1=(-7-14\sqrt6+8\sqrt{10})/3,\quad
   q_2=(5+6\sqrt6-4\sqrt{10})/9.
\]
They satisfy \(q_0>9.52,\ -5.34<q_1<-5.32,\ q_2>0.78\) by
\(2.4494<\sqrt6<2.4495\) and \(3.1622<\sqrt{10}<3.1623\).
Hence \(0<c_*=q_1^2/(4q_0q_2)<1\), and (2) holds there.
The rational exclusion proves \(c_*\) irrational.

This correlation is approached by ordinary columns. Use offsets
\(e_1,e_2,2e_1,e_1+e_3\) in three variables and row minima
\((T,\lfloor kT\rfloor,\lfloor kT\rfloor)\) with
\(k=\sqrt{c_*}/(1-\sqrt{c_*})\). The squared cosine tends to
\((1+1/k)^{-2}=c_*\) while \(S\to0\). This exhibits an actual
limiting obstruction to an angle-independent Gaussian margin.
The existence of a factorial zero along such approximations
is a separate question.
