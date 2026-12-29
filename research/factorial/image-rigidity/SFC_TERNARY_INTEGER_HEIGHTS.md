# An integer obstruction for two families of ternary factorial moments

Write \(\Lambda(X^\nu)=\prod_i\nu_i!\) and extend linearly over
\(\mathbb C\). Take the three columns of the following exponent
matrix as monomials \(U,V,W\). Start with \((10,10,8)\). In **case A**
append a pair
\[
           (h+g,h-g,h),\qquad (h-g,h+g,h).
\]
In **case B** insert the fixed pair \((10,8,9),(8,10,9)\) before
that pair. In both cases \(h\ge g\ge1\) are integers.

**Theorem.** For either matrix, every solution of
\[
 \Lambda((xU+yV+wW)^m)=0,\qquad m=2,3,4
\]
has \(x=y=w=0\). This includes all complex phases.

The [near-zero construction](SFC_TERNARY_NEAR_ZEROS.md) gives
a real-exponent crossing just below \(h=9\) at \(g=1\) in A.
Rounding up to 9 and trying again gives B. The theorem excludes
both ways of finishing with one free pair, including arbitrarily
large gaps. The earlier note gives the comparison with the
original Strong Factorial Conjecture and existing special cases.
Here we resolve only the indicated moment window on these supports.
The other windows, two independently varying pairs, and later
extensions of the construction are outside this conclusion.

We prove the theorem by trapping every possible positive real
crossing, then using different arithmetic tests below and above
an explicit gap cutoff. In particular there is no assumption
that a numerically located crossing is unique.

## The common-root test

Put \(m=i+j+k,\ r=|i-j|\), and
\[
 A_{m,r}=\prod_{\ell=1}^{gr}\frac{mh+\ell}{mh-\ell+1},
 \qquad
 s_{m,r,k}=380^k\frac{(10m-2k)!}{(10m)!}
 \begin{cases}
  1&\text{in A},\\
  A_{m,r}|_{h=9,g=1}&\text{in B}.
 \end{cases}
\]
After scaling \(W\) by 380 and dividing each order by the moment
of its central factorials, the entry for \(U^i V^j W^k\) is
\(s_{m,r,k}A_{m,r}\). All denominators are positive. Denote the
normalized evaluation by \(E\). With \(R=a(U+V)+tW,\ B=U-V\),
\(v=E[B^2]>0,\ S=E[R^2]\), symmetry kills odd powers of \(B\).
For \(R+bB\), the quadratic requires \(b^2=-S/v\). The cubic and
quartic become
\[
 C=vE[R^3]-3S E[RB^2],\qquad
 D=v^2E[R^4]-6vS E[R^2B^2]+E[B^4]S^2.
\]
Thus a nontrivial solution requires the fixed-degree Sylvester
determinant \(P=\operatorname{Res}_{3,4}(C,D)\) to vanish.
This tests the same projective point of the two binary forms,
including \(a=0\). If \(a=t=0\), the quadratic already forces
\(b=0\).

For each \(1\le g\le16\) use the exact polynomial test
[described here](SFC_TERNARY_NEAR_ZEROS.md#a-test-on-integer-heights)
on each initial table. It drops the harmless factor \(380^k\).
After clearing positive denominators the determinant in \(h-g\)
has positive constant, negative leading coefficient and exactly
one sign change. Strict opposite signs at consecutive integers
bracket its unique positive zero in every case.

## Locating all possible heights for larger gaps

For \(g\ge17\) set \(\tau=g^2/h,\ z=1/g^2\le1/289\).
We prove the following necessary bounds for \(P=0\).

| Case | Interval \(I\) for \(\tau\) | Coarser range for \(h/g^2\) | Cutoff \(G\) |
|---|---|---|---:|
| A | \([0.115,0.119]\) | \((8,9)\) | 10,000,000 |
| B | \([6.6,6.7]\cdot10^{-7}\) | \((1400000,1600000)\) | 500,000,000 |

### Large and intermediate parameters

For \(\tau\ge1/2\) replace \(A_{m,r}\) by
\(A_{m,r} A_{2,2}^{k/2}/A_{m,m}\). These are invertible order
and column scalings. We have
\[
 \log A_{m,r}\le(r/m)^2\log A_{m,m},\qquad
 \log A_{m,m}\ge (mg)^2/(mh+1/2)\ge (34/35)m\tau .
\]
Indeed the log of the \(\ell\)-th factor is
\(2\operatorname{arctanh}((\ell-1/2)/(mh+1/2))\), whose ratio
to \(\ell-1/2\) increases. Sum with these weights.
Also \(A_{2,2}^{m/2}\le A_{m,m}\). The quantity
\(\log A_{m,m}/m\) is the left sum of mesh \(1/m\) on \([0,g]\)
for \(f(u)=\log(1+g/(h-u))\), increasing and convex on \([0,g)\).
The mesh \(1/4\) refines \(1/2\). For thirds use
\(f(j+1/3)+f(j+2/3)\ge2f(j+1/2)\) on each unit interval
and \(f(j+1/2)\ge f(j)\).

For \(\tau\ge10\) the new factors are 1 for \(r=m\) and for
\(k=m=2\), in \([0,1]\) for \(k=m>2\), and otherwise in
\[
 \left[0,\exp\left(\tfrac{34}{35}10m((r/m)^2+k/m-1)\right)\right].
\]
The exponent is negative since \(r\le m-k\) with \(r<m\).
The checker excludes zero directly on this entire box in each case.

For \(\tau\le10\), expand \(\log A_{m,r}\) in \(\tau\).
The coefficient of degree \(n\ge1\) is
\[
 L_n(z)=
 \begin{cases}
 -(r/m)^n z^{n/2}/n & n\text{ even},\\[2pt]
 \displaystyle\sum_{j=0,2,\ldots,n-1}
 \frac{2\binom{n+1}{j}r^{n+1-j}B_j}{n(n+1)m^n}
 z^{(n-1+j)/2} & n\text{ odd}.
 \end{cases}
\]
In fact the numerator before summation is
\((-1)^{n+1}\ell^n+(\ell-1)^n\), with divisor \(n(mg^2)^n\).
Even degrees telescope. For odd degrees the exponential generating
function of the summed positive powers through \(d=gr\) is
\((e^{du}-1)(e^u+1)/(e^u-1)\). Expanding the second factor as
\(2\sum_{j\ {\rm even}}B_j u^{j-1}/j!\) gives the formula.
The tail after degree \(l\) is bounded in absolute value by
\[
 r\,e_l(\tau),\qquad e_l(\tau)=
 \frac{2\tau(\tau/17)^l}{(l+1)(1-\tau/17)} .
\]
There are \(2gr\) log terms, with arguments differing from 1
by at most \(\tau/g\).

For the scaled entries the combined log error is at most
\((r+m+k)e_l\). On the five successive intervals cut out by
\(1/2,1,2,4,8,10\) the checker takes \(l=10,12,16,32,50\)
respectively. It covers each interval times \([0,1/289]\)
by recursive bisection. Each accepted box has determinant
excluding zero, either directly or after left multiplication
by an enclosure of the inverse midpoint matrix. Success on
the latter product also implies nonsingularity of the original.
The subdivisions use closed intervals and no discarded region.

### Small parameters and cancellation at zero

For \(0<\tau\le1/2\) return to the original entries
\(s_{m,r,k}A_{m,r}\). Replace the log by its first 44 degrees
and take the exponential, giving determinant \(\widetilde P\).
In A put \(d=10\), in B put \(d=0\). In A both determinants
vanish to order at least 10 in \(\tau\). At zero the entries
are independent of \(r\), and their linear terms depend
quadratically on \(i-j\). Hence \(v\) and both mixed moments
with \(B^2\) vanish at zero, while \(E[B^4]\) also loses its
linear term by the fourth difference. Thus \(C=O(\tau)\),
\(D=O(\tau^2)\), and \(P=O(\tau^{4+6})\). This argument
applies identically in \(z\) to the truncated log model.

Compute \(\widetilde P\) modulo \((\tau^{200},z^{36})\),
then divide by \(\tau^d\), calling the resulting polynomial
\(T=\sum_{j<36}t_j(\tau)z^j\). The checker uses
\(\tau f'=f\,\tau(\log f)'\) for the exponential and minor
expansion for the determinant. Multiplication encodes
\(\tau^i z^j\) in degree \(71i+j\). Since \(2\cdot35<71\)
no product carries into the next row. High terms in each axis
are removed after every multiplication.

Here are the error bounds for \(|P/\tau^d-T|\) on
\(0<\tau\le s,\ z=1/g^2\). Each row uses radii \(R,Z\)
for the truncated log model and a bound \(K\) on each entry.

| Case | \(s\) | \(R\) | \(Z\) | \(K\) | Error below |
|---|---:|---:|---:|---:|---:|
| A | \(1/2\) | 1 | \(1/4\) | 100 | 1 |
| B | \(1/2\) | 1 | \(1/4\) | 120 | 1 |
| A | \(1/8\) | \(1/3\) | \(1/4\) | 4 | \(10^{-28}\) |
| B | \(1/8\) | \(1/3\) | \(1/4\) | 7 | \(10^{-28}\) |
| B | \(10^{-6}\) | \(1/64\) | 4 | 2 | \(10^{-60}\) |

To check \(K\), sum absolute log coefficients at the radii, add
\(\delta(s)=4e_{44}(s)\), exponentiate and multiply by the fixed
entry \(s_{m,r,k}\). This also bounds the interpolation in the
logs between truncated and true entries on the real range.
With absolute expansion throughout, the coefficient sums of
\(C,D\) are bounded by \(432K^2,10368K^3\). Indeed the sum
for \(E[R^a B^b]\) is bounded by \(3^a2^bK\).
The determinant expansion is bounded by
\(M=(432K^2)^4(10368K^3)^3\), using products of row sums.
Its terms contain 17 entries counted with multiplicity.
Varying the logs on the straight segment therefore costs at
most \(17M\delta(\tau)\) by differentiation.

Cauchy's coefficient bound on \(|\tau|\le R, |z|\le Z\)
and two geometric sums give the following total upper bound
after division. Both ratios in the geometric sums are at most
\(1/2\), and \(\delta(\tau)/\tau^d\) increases.
\[
 \frac{4M}{R^d}
 \left((s/R)^{200}+(1/(289Z))^{36}\right)
 +\frac{17M\delta(s)}{s^d}.
\]
The checker evaluates this expression and proves strict
negative sign below \(I\) and positive sign above \(I\)
through \(1/2\), by enclosing \(T\) on subintervals with
the error margins in the table. This proves the claimed
localization for every \(g\ge17\).

## The finite integer check

Assume \(17\le g<G\) and \(P=0\). Write
\[
 0=t_0(\tau)+zt_1(\tau)+z^2E_2(\tau,z)+\epsilon,
 \qquad E_2=\sum_{j=2}^{35}t_j(\tau)z^{j-2}.
\]
On \(I\) use \(|\epsilon|\le\eta\) with
\(\eta=10^{-28}\) in A and \(10^{-60}\) in B.
The derivative \(t_0'\) is positive throughout \(I\) and
the endpoint signs are opposite. Enclose the unique root \(u\)
of \(t_0\) in \(I\) by 152 bisections. Define
\[
 b=(\tau-u)/z,\quad b_0=-t_1(u)/t_0'(u),\quad c=(b-b_0)/z.
\]
Using interval expressions on the right, the mean value theorem
and then Taylor's formula give
\[
 b\in-\frac{t_1(I)+z E_2(I,z)+[-\eta G^2,\eta G^2]}{t_0'(I)},
\quad
 c\in-\frac{b^2t_0''(I)/2+b t_1'(I)+E_2(I,z)+[-\eta G^4,\eta G^4]}
 {t_0'(u)} .
\]
Here \(z^{-1}<G^2\). Put \(\alpha=1/u,\ \beta=-b_0/u^2\).
Exactly
\[
 h-\alpha g^2-\beta=\frac{z}{u^2}(-c+b^2/\tau).
\]
The following coefficients are rounded for display. They are
computed from the finite polynomial, with the truncation error
already included in the bound on the right.

| Case | \(\alpha\) | \(\beta\) | Bound on \(g^2\lvert h-\alpha g^2-\beta\rvert\) |
|---|---:|---:|---:|
| A | 8.557230542323371 | 0.438125236886164 | 0.054 |
| B | 1495521.786565696527 | 0.546318760507739 | \(10^{-6}\) |

The checker verifies integer \(A,B,Q\) with
\(|Q\alpha-A|,|Q\beta-B|<1\), taking \(Q=2^{112},2^{128}\)
respectively. Since \(0.054+(G^2+1)G^2/Q<1\), an integer
height would require
\[
 g^2\min_{n\in\mathbb Z}|nQ-Ag^2-B|\le Q .
\]
The nearest integer test uses only integer operations. No gap
in either range passes it.

## A prime obstruction with no upper bound on the gap

Suppose a prime \(p>\max(8g,40)\) divides \(2h-r_0\) for some
\[
                  \lceil3g/2\rceil\le r_0\le 2g-1.
\]
Write \(e=v_p(2h-r_0)>0\). Use the normalized entries with
the original factor \(A_{m,r}\). All fixed factors are units
at \(p\). At order two only the two pure terms \(x^2,y^2\)
have poles, both of order \(e\) with identical coefficients.
Indeed the only vanishing denominator factor modulo \(p\) is
\(2h-r_0\). At order four the same holds for \(x^4,y^4\) by
the factor \(4h-2r_0\), since \(2r_0\ge3g\). No numerator
factor cancels either pole, by \(p>8g\).

At order three a denominator \(3h-\ell\), \(0\le\ell<3g\),
can vanish modulo \(p\) only if \(3r_0=2\ell\), by the same
size bound on the difference. For odd \(r_0\) the entire form
is integral at \(p\). For even \(r_0\), \(\ell=3r_0/2>2g\)
gives identical poles of order \(e\) only in \(x^3,y^3\).
Here \(3h\equiv3r_0/2\bmod p\) excludes a numerator zero.

Use a scalar \(T\) satisfying \(T^4=p^e\). Substitute \(Tx,Ty,w\)
and multiply order two by \(T^2\), and order three by \(T\)
only in the even case. All coefficients now belong to
\(\mathbb Z_{(p)}[T]/(T^4-p^e)\), with \(p\) and \(T\)
simultaneously reducible to zero. Up to nonzero factors the
reduced forms are
\[
 x^2+y^2,\qquad
 \begin{cases}
 w^3 & r_0\text{ odd},\\
 x^3+y^3 & r_0\text{ even},
 \end{cases}
 \qquad x^4+y^4+\lambda w^4,\qquad\lambda\ne0.
\]
In the odd case \(w\) is nilpotent modulo these forms, then
\(2x^4=0\) by the quadratic. In the even case \(x^6=-y^6\)
by the quadratic and \(x^6=y^6\) by the cubic, then the
quartic makes \(w\) nilpotent too. Thus every monomial of
sufficiently high degree lies in the reduced ideal. At such
a degree the coefficient matrix of all monomial multiples
has a full row rank minor (monomials indexing rows). Its lift
is nonzero in the quotient ring, and hence at some complex
root of \(T^4-p^e\), by the unique representative of degree
below four and the four distinct complex roots. There can be
no common projective zero there. The substitution was invertible
at that root, proving the obstruction over \(\mathbb C\).

This argument also works with any extra rows whose joint
moment factors through order four are units at \(p\) with
equal pure factors for the first two columns. For example,
arbitrarily many swap pairs with entries at most \(2g\)
satisfy this condition. The real localization above is specific
to the two stated tables.

### Finding a prime throughout the remaining ranges

We include the estimates to make the cutoffs explicit. Write
\(\theta(x)=\sum_{p\le x}\log p\). For \(x\ge8\cdot10^7\),
\(\theta(x)\le1.11x\). To see this take
\(F(x)=\sum_d a_d\log(\lfloor x/d\rfloor!)\) for
\(d=1,2,3,5,30\) with \(a_d=1,-1,-1,-1,1\).
Each prime power \(p^j\) contributes \(\log p\) times
\(\sum_d a_d\lfloor(x/p^j)/d\rfloor\). This last function
of \(x/p^j\) has period 30, is nonnegative, and equals one
on \([1,6)\), as the 30 unit intervals verify.
Thus \(\theta(x)\le\sum_{6^i\le x,\ i\ge0}F(x/6^i)\).
Integral comparison for \(\log\) gives
\[
 |\log(\lfloor y\rfloor!)-(y\log y-y)|\le1+\log\max(1,y)
 \quad(y>0).
\]
Indeed at integral \(n\ge1\) the difference lies from 1 to
\(1+\log n\), and replacing \(n\) by \(y\in[n,n+1)\) in
the smooth term changes it by at most \(\log y\).
For \(y<1\) use \(0!=1\).
Since \(\sum a_d/d=0\), with \(c=-\sum a_d\log(d)/d\)
we have
\[
 \theta(x)/x\le 6c/5+5(1+\log x)(1+\log x/\log 6)/x<1.11.
\]
The second term decreases in this range. The lower endpoint
suffices for the numerical test.

Take \(k=\lfloor g/2\rfloor,\ N=2h-\lceil3g/2\rceil\).
The numerator of \(\binom Nk\) consists of the \(k\)
consecutive integers from \(N-k+1\) through \(N\) required
by the obstruction. Suppose they have no prime factor above
\(8g\). At each power \(p^j\) the difference of the three
floors in the valuation of the binomial is zero or one.
A contribution requires a multiple in this interval.
For the lower bound use
\[
 \log\binom Nk\ge k\big(\log((N-k+1)/k)+1\big)-1-\log k .
\]
Throughout the two ranges \(k\ge0.499g\) and
\((1+\log g)/g<0.01\).

**A, \(g\ge10^7\).** Each numerator term is between \(15g^2\)
and \(18g^2\). Thus the lower bound divided by \(g\) exceeds
\(0.499\cdot20-0.01\), using \(\log(30g)>19\).
The first prime powers contribute at most \(1.11\cdot8g\).
For higher powers with \(p\le3g^{2/3}\) use at most
\(\log(18g^2)\) per prime. A larger prime contributing
through a higher power requires a term \(bp^2\) with
\(b\le2g^{2/3}\). For each \(b\) there is at most one
such \(p\), since consecutive multiples \(bj^2,b(j+1)^2\)
starting in the interval differ by more than \(k\), from
\(bj^2>15g^2\). Thus the total divided by \(g\) is at most
\[
 8.88+5g^{-1/3}\log(18g^2)<8.88+5\cdot36/210,
\]
contradicting the lower bound. The variable term decreases
from the stated cutoff.

**B, \(g\ge5\cdot10^8\).** Each term exceeds \(2750000g^2\)
and is below \(H=3200000g^2\). The lower bound divided by
\(g\) exceeds \(0.499\cdot36.5-0.01\) since
\(\log(5500000g)>35.5\). For the first two powers use
\(2\theta(8g)\), for cubes \(\theta(H^{1/3})\), and for
all higher powers at most \(H^{1/4}\log H\). Here
\(8\cdot10^7<H^{1/3}<0.19g\) and
\(H^{1/4}\log H<0.11g\), by the endpoint estimates and
decrease of the ratios to \(g\). The total divided by
\(g\) is at most \(1.11(16+0.19)+0.11\), again too small.

This supplies a prime in every remaining case and proves
the theorem.

## Replay

Run the [checker](verify_sfc_ternary_integer_heights.py) from
the repository root. It imports the
[earlier checker](verify_sfc_ternary_near_zeros.py) for the
moment expansion, pair factors and small polynomial tests.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_ternary_integer_heights.py
~~~

The internal run used Python 3.12.3, python-flint 0.9.0,
FLINT 3.6.0 and 220-bit Arb enclosures. Controls compare
the log coefficients through degree 50 with direct sums,
test intermediate entries against exact factorial ratios at
both ends, include a singular Sylvester matrix and test
integer acceptance and rejection. There is no independent
replay or formal verification claimed.

The replay passed all 32 small brackets. The five intermediate
intervals required respectively 25486, 543, 47, 11, 1 accepted
boxes in A and 6400, 274, 40, 11, 1 in B. For the small parameter
the three sign regions used 3, 1, 11 intervals in A and 1, 24, 19
in B. The exact nearest-integer tests rejected all 9,999,983 and
499,999,983 gaps respectively. The argument for the unbounded
ranges uses the prime estimates above.
