# Heights of complete Taylor blocks at four

The [quarter-degree density calculation](CM_NEWTON_QUARTER_DENSITY.md)
found a loss at orders \(5^r\). Could choosing the starting order
between those powers help? At \(u=4\) the loss persists on **every**
block used in the test. A second cusp gives another large contribution.
Keeping the signs of the other local norms still gives a positive
linear lower bound for the projective height, even with no information
about how often either label survives Cartier.

Use the [quotient equations and cusp notation](CM_NEWTON_PADE_TERMINATION.md#the-two-quintics-and-their-equations)
over \(K=\mathbf Q(\sigma)\), \(\sigma^2=D=13\) or \(17\).
Fix either \(j=1,2\), let \(b=4,\ z=u-b,\ \ell=j+2\), and write
\[
 \mathcal L=A\partial^2+B\partial+C=\mathcal L_j,\quad
 A=UV^{j-1},\quad W=V^{j-1}/U,\qquad
 Z=\sum_{m\ge0} z_m z^m,\quad \mathcal L Z=0,\quad z_0=0,\ z_1=1.
\]
Use the block \(B_n=(z_n,\ldots,z_{n+\ell-1})\), \(n\ge2\).
Use \(v(p)=1\) and \(|p|_v=p^{-1}\) at finite places,
the maximum norm \(R_{v,n}\) of the block, and local weights
\(\nu_v=[K_v:\mathbf Q_v]/2\) (weight \(1/2\) at each real place).
The height is \(h(B_n)=\sum_v\nu_v\log R_{v,n}\).

**Theorem (uniform block height).** Put
\[
 F_{13}=\tfrac12\log(25\cdot5119/27),\qquad
 F_{17}=\tfrac12\log(16\cdot9\cdot15241).
\]
Then
\[
 \liminf_{n\to\infty}\frac{h(B_n)}{n}\ \ge\ F_D-\frac{23}{6}
 \ >\
 \begin{cases}
 0.398 & (D=13),\\
 3.467 & (D=17).
 \end{cases}
\]
The same conclusion holds on any subsequence and after a fixed
invertible linear change of the block over \(K\). In particular
\(c_m=4^{m-1}z_m\) gives the same bounds. A common scalar disappears
from the height and a fixed invertible matrix changes it by \(O(1)\),
by the matrix norm bounds in both directions.

The fixed-place contribution alone is at least \((F_D-o(1))n\).
All remaining negative terms together cost at most
\((23/6+o(1))n\) **even if one charges every possible failure**
in the range above \(n\). Thus the inequality \(h(B_n)\ge0\) used
with this block and these divisibility tests has slack for every
large \(n\). This result does not rule out a more discriminating
height inequality, a shorter projection or other centers. The
density-one theorem at four uses Frobenius separately.

## The residual and the close cusps

Here we need lower bounds on local norms, including at primes where
the coefficients could all be small. For comparison,
[Fischler–Rivoal, Theorem 1](https://arxiv.org/pdf/1606.00706v1)
gives an upper denominator bound for a G-function annihilated by
an order-\(\mu\) G-operator with generic radius one outside finitely
many places. It uses a power \(\mu-1\) of a least common multiple
and a fixed exponential factor. [Bogo, Theorem 1](https://arxiv.org/pdf/2512.09188v1)
gives integrality outside a finite set for the normalized holomorphic
solution at a cusp with exponents \((0,0)\) under the integral model
hypotheses there. We use the explicit cusp residues of these quintics
to test how small a polynomial residual can be.

Let \(P=\sum_{m<n}z_m z^m\) and \(R=\mathcal L P\). It is supported
from \(n-2\) through \(n+\ell-3\). On this interval it is the negative
of the residual of the block since the omitted tail starts too late
to contribute. In particular its coefficients in \(z\) are bounded by
a fixed multiple of \(R_{v,n}\) at a finite place, with multiplier one
if \(A,B,C\) are integral. The multiplier is \(O(n^2)\) at a real
place. The block cannot be zero since \(P'(b)=1\) and there is no
nonzero polynomial solution in characteristic zero by the
[leading term calculation](CM_NEWTON_PADE_TERMINATION.md#divisibility-away-from-the-singularities).

For any homogeneous solution \(Y\) there is the identity
\[
 \left(\frac{YP'-Y'P}{W}\right)'=\frac{Y R}{V^{2(j-1)}} .       \tag{1}
\]
Indeed \(W'/W=-B/A\). This gives two ways to recover information
about the omitted coefficients.

**Lemma (every block at a close cusp).** Use the places in the table.
Each row with a large prime selects only the place at which \(4-1/L\)
has positive valuation.

| \(D\) | rational prime \(p\) | cusp \(a\) | sum of weights |
|---|---:|---|---:|
| 13, 17 | 5 | \(1/4\) | 1 |
| 13 | 5119 | \(1/L\) | \(1/2\) |
| 17 | 3 | \(1/4\) | 1 |
| 17 | 15241 | \(1/L\) | \(1/2\) |

For \(m=n+\ell-1\) and \(d_{v,n}=\min_{n\le r\le m}v(z_r)\),
\[
 1-m-\lfloor\log_p m\rfloor\ \le d_{v,n}
       \le 2-n+\lfloor\log_p(n-1)\rfloor .                     \tag{2}
\]
In particular \(\log R_{v,n}=n\log p+O(\log n)\).

**Proof.** The norms of \(1-4L\) are \(-3\cdot5119/2^{10}\)
and \(15241/2^3\), respectively.
The [exact calculations](verify_cm_newton_quarter_block_height.py)
in `local_data` check \(v(b-a)=v(U(b))=1\), the integrality of
the operators, and that \(U'(a),V(a),V(b)\) are units. In
\(f(x,a)=(x-r)^2(x-s)^2(x-w)\) the roots are integral and
\(r,s,r-s,r-w,s-w\) are units. Thus there is an integral homogeneous
series \(Y\) at \(a\) with \(Y(a)=1\). As in the
[cusp construction](CM_NEWTON_PADE_TERMINATION.md#reconstructing-the-failure-loci),
take the normalized coefficientwise residue at \(x=r\) of
\(x^{j-1}f^{-1/2}dx\). The odd prime and the units suffice for the
binomial expansion, also at 3. The exact derivative identity in
characteristic zero proves the equation. In particular \(Y(b)\) is
a unit.

For the lower bound on valuations, reduction of order expresses \(Z\)
as \(Y(b)Y/W(b)\) times the primitive of \(W/Y^2\) vanishing at
\(b\). At \(a\) that integrand is a unit times \(1/(u-a)\) plus
an integral regular series. After recentering at \(b\) the primitive
has valuation \(-r-v_p(r)\) in degree \(r\ge1\). Multiplication by
the integral \(Y\) and the scalar of valuation one gives the bound.

For the opposite inequality integrate (1) from \(b\) to \(a\).
The left primitive is zero at \(a\) and has valuation one at \(b\).
The integrand at \(b\) has order at least \(n-2\), and all its
coefficients have valuation at least \(d_{v,n}\). Its primitive
converges at \(a\) because \(v(b-a)=1\). Thus
\[
 1\ge d_{v,n}+\min_{k\ge n-1}(k-v_p(k))
   \ge d_{v,n}+n-1-\lfloor\log_p(n-1)\rfloor .
\]
This proves (2) without any assumption about cancellation among
the coefficients. \(\square\)

## Testing a small residual at the origin

**Lemma (two integrations).** Suppose \(U,V\) and a homogeneous
solution \(Y(0)=1\) are integral at a finite place. Assume the
coefficients of \(R\) in \(u\) have valuations at least \(s\).
If \(m\ge n\) and \(v([u^m]Y)=e<\infty\), then
\[
                    s\le 2\lfloor\log_p m\rfloor+e .             \tag{3}
\]

**Proof.** Integrate (1) formally from zero. The initial value on the
left vanishes since \(1/W\) has a zero there. Therefore
\[
 P=P(0)Y+
   Y\int_0^u\frac{W}{Y^2}\int_0^v
                  \frac{Y R}{V^{2(j-1)}}\,dw\,dv ,
\]
where the inner functions are evaluated at \(w\) and the outer
integrand uses \(v\). The inner primitive starts in positive degree.
The only negative power in \(W/Y^2\) is a simple pole. Hence through
degree \(m\) neither integration uses a denominator larger than \(m\),
and the error has valuation at least \(s-2\lfloor\log_p m\rfloor\)
coefficientwise. If (3) fails, \(P_m=0\) forces \(v(P(0))>0\).
Then every coefficient of \(P\) has positive valuation, impossible
since \(P'(4)=1\). \(\square\)

**Lemma (odd primes away from the table).** At places over \(p\ge7\)
apart from the close-cusp places in (2), one has
\(d_{v,n}\le 2\lceil\log_p n\rceil+O(1)\) with an absolute constant.
For all sufficiently large \(n\), the bound is 2 if
\(3\sqrt n<p\le n+\ell\).

**Proof.** Translation by \(4\) preserves the Gauss norm of a
polynomial at finite places and \(R\) has coefficient valuations at
least \(d_{v,n}\). First take \(p\ne D\) and omit 7 for \(D=13\).
At the origin the normalized cusp solutions satisfy
\[
                 \overline{Y_j}=H_j(\overline{Y_i})^p,\qquad
 i=j\text{ at split places},\quad i=3-j\text{ at inert places}.  \tag{4}
\]
To see the precise unit series in the
[Padé calculation](CM_NEWTON_PADE_TERMINATION.md#reconstructing-the-failure-loci),
write \(R_1,R_2\) for the unnormalized residues at \(x=r\)
of \(f^{-1/2}dx,x f^{-1/2}dx\). In the coordinate \(x-r\),
factoring \(f^{-1/2}=f^{(p-1)/2}(f^{-1/2})^p\) after reduction
gives
\[
 \bar R_j=(h_{1j}+r^p h_{2j})\bar R_1^p+
           h_{2j}(\bar R_2-r\bar R_1)^p .
\]
Here \(h_{ij}=[x^{ip-j}]f^{(p-1)/2}\) in the residue field. Only row
\(i\) survives and the constant terms of the two residues are units,
which proves (4).

The [degree table](CM_NEWTON_PADE_TERMINATION.md) has
\(1\le k_j=\deg H_j<p\) for these primes. Iteration of (4)
gives a unit coefficient with index in
\([p^{r-1},p^r)\) for each \(r\ge1\). Take the leading degree of
the product of the first \(r\) factors, with successive powers of
\(p\) as digit weights. The remaining factor starts at one and has
no further terms below \(p^r\). Use \(r=1+\lceil\log_p n\rceil\)
in (3). When \(p>3\sqrt n\) is sufficiently large, two digits already
suffice since \(k_j+p k_i\ge p(p-7)/4>n\).

The remaining primes need care because a degree or cusp unit can
degenerate. For \(p=D\) put \(\delta=\sigma\) and for \(D=13,p=7\)
put \(\delta=1\). With the double root \(r\) at zero set
\[
       G(X,u)=\delta^{-5} f(r+\delta X,u).
\]
The check in `local_data` gives integral coefficients,
\(G(X,0)=X^2(X-t)^2(X-w_0)\) with \(t,w_0,t-w_0\) units,
and \(r\) a unit. The normalized \(Y_j\) is also the normalized
residue of \((r+\delta X)^{j-1}G^{-1/2}dX\) at \(X=0\), since the
constant scaling cancels. It is integral by the same expansion as
before, after adjoining a unit square root.

For the two raw residues of \(G^{-1/2}dX,XG^{-1/2}dX\), their
reduced column \(F\) satisfies \(F=M(u)F^{[p]}\), with entry
\(M_{ji}=[X^{ip-j}]G^{(p-1)/2}\), and componentwise \(p\)-th
powers. The weight inequality \(2\deg_u[X^h]G\le5-h\) persists
under translation, so all entries have degree below \(p\).
The matrix at zero is invertible. Indeed after transposing, the
row combinations given by \((1,0)\) and \((1,t^p)\) evaluate
the translated coefficient of degree \(p-1\) at the two double
roots, yielding unit multiples of \((1,0)\) and \((1,t)\).
Thus \(F_{pm}=M(0)F_m^{[p]}\) on coefficient columns. This is a
permutation of a finite vector space over the residue extension.
In particular \(F_1\) returns periodically along \(m=p^a\).
The coefficient \([u]Y_j=-C_j(0)\) is a unit in these cases, as
verified in `local_data`. Its residue therefore recurs at the same
indices, with bounded gaps in the exponent \(a\). Applying (3)
completes the proof. \(\square\)

## Fixed places left in the signed sum

**Lemma (dyadic, ternary and real estimates).** For both labels the
weighted contributions divided by \(n\) have the following lower
limits, stated as lower bounds. The ternary row for 17 is already
included in (2).

| Places | \(D=13\) | \(D=17\) |
|---|---:|---:|
| above 2 | \(2\log 2\) | \(2\log 2\) |
| above 3 | \(-\tfrac32\log 3\) | \(\log 3\) |
| real | \(-\log 4\) | \(-\log 5\) |

**Proof.** Use coefficients of \(A,B,C\) in \(z=u-4\), with missing
indices zero. The backward recurrence for each \(q\ge1\) is
\[
 \sum_{r=0}^{\ell} D_{q,r}z_{q+r}=0,\qquad
 D_{q,r}=A_{\ell-r}(q+r)(q+r-1)+B_{\ell-1-r}(q+r)+C_{\ell-2-r}.
\]
Thus \(D_{q,0}=A_\ell I_j(q)\), where
\(I_1(q)=(q+3/4)(q+5/4)\) and
\(I_2(q)=(q+1/4)(q+3/4)\). These are always nonzero.

At the dyadic place of 13 and the place of 17 with \(v(4L)<0\),
each of the three coefficient multipliers at offset \(r>0\)
has valuation at least \(v(A_\ell)-4+2r\). This is a finite
comparison in `recurrence_data`. Since \(v(I_j(q))=-4\),
propagation back to \(z_1=1\) gives
\(0\ge d_{v,n}+2(n-1)\).

At the other dyadic place for 17, use the equation in \(X=u/4\)
with coefficients \(A(4X)/4,B(4X),4C(4X)\).
In the original coordinate \(u\), \(C(0)\) is a unit and all
coefficients of \(A-u,B-1,C-C(0)\) are even at this place.
The normalized cusp solution satisfies
\[
             v([u^m]Y)=-2v_2(m!).
\]
In fact the pivot at order \(m\) is \(m^2\), the multiplier on the
preceding term is odd and all earlier multipliers are even. Induction
using the nonincreasing valuations proves the formula. Thus \(Y(4X)\)
is integral with valuation two at every positive power-of-two index
by the factorial valuation formula. The residual \(4R(4X)\) has
valuation at least \(d_{v,n}+2(n-1)\) since \(z=4(X-1)\).
Apply (3) in \(X\) with the next power of two at least \(n\).
The derivative of \(P(4X)\) at 1 now has valuation two, so the
right side of (3) increases by two (divide the polynomial and
residual by 4 first). We obtain
\(d_{v,n}\le-2n+O(\log n)\).

For the two places over 3 at \(D=13\) the minimum valuation of
all coefficients of the three polynomials is
\(v(A_\ell)-\epsilon_v\), with \(\epsilon_v=0,1\) in some order.
The backward recurrence therefore gives
\[
 d_{v,n}\le (n-1)\epsilon_v+\sum_{q=1}^{n-1}v(I_j(q))
          \le (1+\epsilon_v)n+O(\log n).
\]
For each linear factor, multiples of each \(3^a\) select one
residue class, and the sum of the main terms is \(n/2\).
Averaging proves the asserted lower bound.

At a real place divide the backward recurrence by \(D_{q,0}\).
The matrices mapping the consecutive block starting at \(q+1\)
to the block starting at \(q\) converge to a companion matrix with
characteristic polynomial \(A(4+X)/A_\ell\), where here \(A\)
is in the original coordinate. If the largest root modulus is
\(\rho\), the product of the first \(n-1\) matrices has norm at
most \(O_\epsilon((\rho+\epsilon)^n)\). Indeed one can scale the
Jordan blocks of the limit to get an operator norm below
\(\rho+\epsilon\), then use convergence and absorb finitely many
factors. Since \(z_1=1\) this gives lower rate \(-\log\rho\).
The roots of \(A\) in \(u\) are \(0,1/4,1/L\) and for \(j=2\)
also \(1/M\). The distance bound is 5 for 17 and 4 for the
embedding with \(L>1\) for 13.

At the remaining real embedding \(1/L\) is very large. Instead use
(1) from \(a=1/4\) to \(4\). The regular solution \(Y(a)=1\)
exists by the regular singular recurrence, and extends along this
interval. Here \(0<4L<1/1000\), \(-21/100<M<0\), and
\(-K_j<C(u)<0\) with \(K_1=11/10,\ K_2=1/2\), verified by
`real_data`. Until a first zero, \((Y'/W)'=-CY/V^{2(j-1)}\)
implies \(Y\) is decreasing since \(W<0\) on the open interval
and \(Y'/W\) starts at zero. Thus
\[
 |Y'(u)|\le \frac{K_j(1-4M)^{j-1}}{4u(1-4L)} .
\]
The integral of this bound is less than one by \(\log16<3\)
and the checked inequalities. Hence \(Y(4)>0\).
Integrating (1) gives a fixed nonzero left side and bounds its
absolute value by \(O(n^2 R_{v,n}(15/4)^{n-2})\).
This gives even the lower rate \(-\log(15/4)\). \(\square\)

## Proof of the height theorem

Take \(S\) to consist of the real places, the places above 2 and
3 and the close-cusp places in (2). Summing those estimates once
each gives
\[
             \liminf_n\frac1n\sum_{v\in S}\nu_v\log R_{v,n}
                             \ge F_D .
\]
For \(v\notin S\) the possible negative contribution is
\(\nu_v\max(0,d_{v,n})\log p\).
Through \(3\sqrt n\) its sum is \(O(\sqrt n\log n)\) by the odd
prime lemma. Up to \(n+\ell\) the rest costs at most \(2n+o(n)\)
by the same lemma and the prime number theorem.

It remains to charge the primes \(p>n+\ell\). For large \(n\)
these are good for the [fixed-center tests](CM_NEWTON_PADE_TERMINATION.md#divisibility-away-from-the-singularities).
If the block vanishes modulo a place, \(P\) is a polynomial
solution modulo that place, since \(R\) vanishes. It has degree
below \(n<p\), with slope one at \(b\). Uniqueness up to scale
below degree \(p\) forces \(P\bmod\mathfrak p\) to have exactly
the Hasse degree \(k_j\), so \(k_j<n\).
Descending from the block to index \(k_j\) in the backward
recurrence gives
\[
          d_{v,n}\le \sum_{q=k_j}^{n-1}v(I_j(q)).
\]
Indeed \(A_\ell\) is a unit, all multipliers are integral and
\(z_{k_j}\) is a unit. Each of the two linear factors contributes
at most once since \(4q+5<p^2\) for large \(n\).
The two roots in \([0,p-1]\) are the two possible Hasse degrees
for the label, as is seen by reducing \(4q+1,4q+3,4q+5\)
for \(p\equiv\pm1\bmod4\). Thus at the larger degree the cost
is at most one. At the smaller degree it is at most one plus
one more if the larger degree is also below \(n\).

Each splitting type has prime weight \(x/2+o(x)\). The short
type is split for \(j=2\), inert for \(j=1\). Its first charge
runs from \(n+O(1)\) to \(4n+O(1)\). Both its possible second
charge and the first charge for the other type end by
\(4n/3+O(1)\). Hence the total for \(p>n+\ell\) is bounded by
\[
               (3/2+1/6+1/6)n+o(n)=11n/6+o(n).
\]
Together the possible losses are at most \(23n/6+o(n)\).
This argument does not use any bound on the density of failures.
The numerical comparisons follow by scaling the arguments of the
logarithms by powers of two and truncating
\(2\operatorname{arctanh}((x-1)/(x+1))\) from below for
\(1\le x\le2\). \(\square\)

## Checks and scope

Run `sage -python verify_cm_newton_quarter_block_height.py` here under
SageMath 10.9. The [checker](verify_cm_newton_quarter_block_height.py)
uses the [quintics and operators](verify_cm_newton_pade_termination.py)
and the [fixed-center recurrence](verify_cm_newton_quarter_density.py).
Besides the exact inputs to the proof it checks (2) at every indicated
place for both labels and \(2\le n\le512\), a total of 5,110 tests.

**Example (inert Frobenius checks).** Separately, for each allowed
inert prime through 31 and one choice of \(\sqrt D\) in
\(\mathbf F_{p^2}\), the checker enumerates all finite rational
zeros there of the two raw Cartier entries, counting common zeros
once. It tests smoothness and the Frobenius polynomial of each
specialized curve. The nonzero counts \((p,\#)\) are
\((11,2),(19,1),(31,3)\) for 13 and
\((7,1),(11,1),(29,1),(31,1)\) for 17. Conjugation preserves the
counts. All ten polynomials have middle coefficient divisible by
\(p^2\), including examples with just one killed differential and
with both killed. The finite check illustrates the
[inert-prime argument](CM_NEWTON_QUARTER_DENSITY.md#proof-of-the-density-statement).
It is not a density estimate.
