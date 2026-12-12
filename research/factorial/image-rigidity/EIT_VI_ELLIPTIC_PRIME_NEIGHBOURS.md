# A nearby-prime test and two local obstructions for elliptic factorial moments

**Nearby-prime reductions for Long–Le Blanc VI**

The [dyadic resultant proof](../../../unpublished/elliptic-factorial-moments/main.tex) now establishes coprimality at every index. The nearby-prime argument and its finite checks below have a separate verification scope.

## Statements

The recurrence problem in the [research catalogue](EIT_KONTSEVICH_ZAGIER_AUDIT.md#elliptic-recurrence-coprimality-in-eit-vi) concerns the two coordinates of the recurrence in [Long and Le Blanc, *Exponential Periods and Factorial Moments*, Proposition 7.1](https://hexagonmath.org/pdf/2612.00058v3#page=8). Their Theorem 5.1 excludes scales $\xi$ with $v(\xi)\le0$ at some place over five. Their Proposition 7.2 treats $0\le k\le100$ at every nonzero algebraic scale.

For a nonzero algebraic $\xi$ define
$$
 \mathcal B(\xi)=\{p\text{ rational prime}\ge5:\ v(\xi)>0
                     \text{ at every place over }p\}.
$$
This set is finite and independent of enlarging the number field. Normalize each local valuation by $v(p)=1$.

Here are three proposed all-order extensions. Each concerns the algebraic remainder itself.

1. If at **any** place over two the local ramification index is odd, the remainder is nonzero for every $k$. In particular this covers every odd-degree algebraic scale. More precisely an exceptional scale requires $v(2/(3\xi)-1)=1/2$ at **every** dyadic place. It also requires $v(\xi)=1$ there.
2. If at most **three** primes larger than 29 belong to $\mathcal B(\xi)$, the remainder is nonzero for every $k$. There is no bound on the exponents of these primes, on the number of smaller primes, on the algebraic degree, or on denominators. This conclusion uses the exact check below. For instance $\xi=10i$ fails the cited sufficient condition at five and is covered here.
3. For **any fixed finite** set $S$ of rational primes, one can compute a finite list of possible exceptional indices for all scales with $\mathcal B(\xi)\subseteq S$ simultaneously. The same list works for arbitrary degrees and heights. This part has a short proof independent of the larger finite check.

**The strongest scale-uniform conclusion is in Section 6.** A separate nearby-prime argument covers all $k\le1{,}000{,}000$ (through dimension 1,000,003) and every index $k=p+j$ for prime $p$ and $0\le j\le10$. The nearby-prime results alone cover the displayed domains. Novelty and the proofs require independent checking.

## 1. Recurrence, normalization and the meaning of the result

Put $t=1/(3\xi)$. In the basis $W_0=(1,0)$ and $W_1=(1,-2)$ write $W_j=f_jW_0+g_jW_1$. Thus $V_j=(f_j,g_j)$ starts at $(1,0),(0,1)$ and
$$
 V_{j+2}=2V_{j+1}+[3-6(2j+1)t]V_j
             +4jtV_{j-1}-36j(j-1)t^2V_{j-2} .                         \tag{1}
$$
A zero coefficient suppresses an out-of-range term. The basis change is invertible in characteristic zero and modulo every odd prime. Both coordinates have degree at most $\lfloor j/2\rfloor$ at index $j$.

The original remainder is the image of $\ell^k$ in the additive quotient by the two twisted derivatives
$$
 \ell=(1-2X-2Y)/4,\qquad
 D_X=h\partial_X+3(1-X^2),\quad D_Y=h\partial_Y+2Y,\quad h=1/\xi .
$$
There $W_k=4^k(a_k(3t),b_k(3t))$ in the basis $1,X$. See [the retained authors' source, Sections 5–7](sources/long-eit-vi-current.tex). In any characteristic $p\ge5$ the elementary reductions in $X$ and $Y$ remain valid. Indeed the images of one-variable monomials under the respective operators have unit leading coefficient and degrees raised by two and one. The quotient is a tensor product and is free on $1,X$.

## 2. A dyadic obstruction at every index

Set $w=2t-1$. The recurrence becomes
$$
 V_{j+2}=2V_{j+1}-[6j+3(2j+1)w]V_j
          +2j(1+w)V_{j-1}-9j(j-1)(1+w)^2 V_{j-2}.                     \tag{2}
$$
Consider the expansions of the two coordinates as sums over increasing paths from index 0 or 1. There is no step from 0 to 1, since both are initial values. A step into index $j+2$ of length 1, 2, 3 or 4 has the corresponding coefficient in (2). Write $v=v_2$ in any finite extension.

If $v(w)<1/2$, take the coordinate starting at index 0 for even $k$ and index 1 for odd $k$. The unique all-length-two path has valuation $\lfloor k/2\rfloor v(w)$, since each length-two coefficient has valuation $v(w)$. Every other step of length $l$ costs strictly more than $l v(w)/2$. For lengths three and four use $1+\min(0,v(w))$ and $1+2\min(0,v(w))$ as lower bounds. Thus this coordinate cannot vanish.

Suppose $v(w)>1/2$, including $w=0$. Each step costs at least a quarter of its length. Equality is possible only for a length-four step ending at an index congruent to 0 or 1 modulo four. A length-one step costs an excess $3/4$, a length-two step a strictly positive excess, and a length-three step at least $1/4$ excess. A length-three step starting at an odd index has excess at least $5/4$ because then $j$ is even.

| End $k$ | Coordinate | Unique cheapest path | Valuation |
|---|---|---|---|
| $4r$ | $f_k$ | $r$ steps of length four | $r$ |
| $4r+1$ | $g_k$ | $r$ steps of length four | $r$ |
| $4r+2$ | $g_k$ | $r$ fours, then a one | $r+1$ |
| $4r+3$ | $f_k$ | $r$ fours, then a three | $r+1$ |

For the third row the path starts at 1. Its first odd step must start at an odd index and hence costs at least $3/4$ excess. Equality forces a one and all remaining steps to be zero-excess fours. A four after that one would end in the wrong residue class. For the last row a single three contributes exactly the necessary $1/4$ excess and again must be last. This proves uniqueness in all four cases.

A common zero therefore requires $v(w)=1/2$. In fact $w^2/2\equiv1$ in the residue field whenever there is a common zero. To see the refinement, take the coordinate starting at the same parity as $k$, put $w=\pi x$ with $\pi^2=2$ in an extension, and divide it by $\pi^{\lfloor k/2\rfloor}$. At weight equality only twos and zero-excess fours survive reduction. For $r=\lfloor k/2\rfloor$ the normalized residue $Q_r$ satisfies $Q_0=1$, $Q_1=x$ and
$$
 Q_r=xQ_{r-1}+1_{\{r\ {\rm even}\}}Q_{r-2}.
$$
Thus $Q_{2a}=(x^2+1)^a$ and $Q_{2a+1}=x(x^2+1)^a$. At a unit $x$ vanishing requires $x^2=1$ in characteristic two.

Since $w$ belongs to the field of the scale, the local value group must contain $1/2$. All dyadic ramification indices would have to be even. In an odd-degree field this contradicts $\sum_{v\mid2}e_v f_v=[K:\mathbb Q]$. This proves assertion 1. The conclusion about $v(\xi)$ follows from $2t=1+w$.

## 3. Multiplication by the pth power of the linear form

The following replaces the special matrix computation at five by an invertibility statement valid for every $p\ge5$. Work over a residue field at a place with $v(\xi)\le0$, so $h$ is integral. Multiplication by a $p$th power commutes with the twisted derivatives and descends to the additive quotient. Ordinary multiplication need not descend.

In characteristic $p$ the operator $D=h\partial+F$ on polynomials satisfies
$$
 D^p=F^p+h^{p-1}\partial^{p-1}F
$$
as a multiplication operator. Indeed $D^p$ commutes with the coordinate because $[D,X]=h$, and so is determined by $D^p1$. Expanding $D^n1$ gives a sum over set partitions of $n$ labels, each block of size $j$ contributing $h^{j-1}\partial^{j-1}F$. This follows by adding the last label in a singleton or differentiating an existing block. Cyclic rotation at prime $n=p$ cancels all orbits except the all-singleton and single-block partitions. The two displayed terms follow. The proof works with other variables fixed.

Here both higher derivatives vanish. Since the operator's image contains the image of its $p$th power, multiplication by $1-X^{2p}$ and by $Y^p$ vanishes on the quotient. In particular $U=X^p$ acts as an involution, and $\ell^p$ acts as $(1-2U)/4$. Its product with $(1+2U)/4$ is $-3/16$, a unit. Consequently for every $k=ap+j$, $0\le j<p$, the vector at index $k$ vanishes after specialization and reduction exactly when the vector at index $j$ does.

For $j=0,1,2$ the two coordinates are $(1,0),(0,1),(3-6t,2)$, respectively. All are everywhere nonzero as pairs. Therefore any exception with $k\ge3$ satisfies
$$
 \{\text{prime divisors of }k(k-1)(k-2)\}\subseteq\{2,3\}\cup\mathcal B(\xi).      \tag{3}
$$
More generally for $0\le j<k$ and $p>j$, $p\ge5$, a prime divisor of $k-j$ must lie in $\mathcal B(\xi)$ or divide the integer resultant $R_j=|\mathrm{Res}(f_j,g_j)|$, with $R_0=R_1=1$. The resultant test is needed only in the necessary direction.

As a side observation $3\xi=1/t$ must be an algebraic integer. At $t=0$ the two coordinates in (1) differ by $(-1)^k$ up to sign, so a coordinate is a unit at every prime and $v(t)>0$ is impossible. At three one can also rule out $v(t)=0$. Modulo 3 the recurrence is periodic in $j$, the rows $V_3=(t,1)$ and $V_4=(-t,-1-t)$ form a matrix of determinant $-t^2$, and the terms crossing a block boundary have zero coefficients. Thus $V_{3a+j}=V_j M^a$ for this matrix $M$ and $j=0,1,2$. Every row in the initial block is nonzero when $t$ is a unit. Consequently $v_3(3\xi)>0$ at every place over three for an exception.

## 4. A finite list for every prescribed support

In (3), take any fixed superset of permitted primes including 2 and 3. Then $k$ and $k-1$ are consecutive positive smooth integers. There are effectively only finitely many by [Størmer's theorem and Lehmer's method](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-8/issue-1/On-a-problem-of-St%C3%B8rmer/10.1215/ijm/1256067456.pdf), or by the effective unit equation applied to $k-(k-1)=1$. This proves assertion 3 and explains the usefulness of the all-prime reduction. Here is a self-contained cutoff for the smooth-pair computation used next.

For a finite set $P$ of primes containing 2, enumerate positive $P$-smooth pairs of difference 1 and 2. In difference one, with top $l$, take $x=2l-1$ so $x^2-1=4l(l-1)$. In difference two take $x=l-1$ so $x^2-1=l(l-2)$. In either case $x^2-dy^2=1$ with $d>1$ squarefree supported in $P$ and $y$ smooth. Conversely these equations recover the two types, requiring odd $x$ in difference one. The missing case $d=1$ has no nontrivial positive Pell solution.

For the fundamental positive Pell solution $(a,b)$ write $x_n+y_n\sqrt d=(a+b\sqrt d)^n$. All positive solutions occur this way, by dividing by powers of the least unit greater than one. The continued-fraction algorithm finds it, since every Pell solution gives a convergent by the error bound $|x/y-\sqrt d|<1/(2y^2)$. We have $y_n=b U_n$ where $U_0=0,U_1=1,U_{n+2}=2aU_{n+1}-U_n$. If $b$ is not smooth there is no solution to retain.

For each $q\in P$ let $r_q$ be the first positive index with $q\mid U_{r_q}$. It exists by invertibility and periodicity modulo $q$. The companion matrix has power $U_n M-U_{n-1}I$ at exponent $n$, hence scalar reduction precisely when $q\mid U_n$. These indices are the multiples of $r_q$. At such indices,
$$
 v_q(U_n)=v_q(U_{r_q})+v_q(n/r_q).
$$
For odd $q$ expand $(x_{r_q}+y_{r_q}\sqrt d)^j$. The linear term of the radical coefficient has valuation $v_q(j)+v_q(y_{r_q})$, and every higher odd term has strictly larger valuation since $i-1>v_q(i)$ for $i\ge3$. Divide by $b$ to conclude. At two, $r_2=2$, $y_2$ is even, $x_2$ odd, and the same odd-term expansion works. Thus for smooth $y_n$,
$$
 y_n\le b n\prod_{q\in P} q^{v_q(U_{r_q})}.
$$
Stop on first exceeding this bound since $y_{n+1}>a y_n\ge2y_n$. This gives a finite exact procedure without a floating-point cutoff.

## 5. Allowing three arbitrarily large prime divisors

Suppose there are at most three primes greater than 29 in $\mathcal B(\xi)$. Use
$$
 P_0=\{2,3,5,7,11,13,17,19,23,29\},\qquad P=P_0\cup\{97,557\}.
$$
The integer resultants at offsets 2 through 5 are $2,52,12416,4277760$. Their prime divisors all belong to $P$. Assume $k\ge10$. Among $k,k-1,\ldots,k-5$ at most three can contain primes outside $P$, since each such prime must be one of the exceptional primes and cannot divide two of the six numbers. Hence three of the six are $P$-smooth. Two of these lie at distance one or two, since three points separated by at least three cannot fit in a six-term interval.

Enumerate smooth pairs by Section 4. If their upper member is $l$, allow $k=l+j$ for $0\le j\le4$. For each offset $j=0,\ldots,9$ strip from $k-j$ all factors with prime divisors in $P_0$ or dividing $R_j$. Each residual larger than one requires one of the three exceptional primes. These cannot occur at two offsets. Reject a candidate if more than three offsets retain a residual. This is safe even if a single residual contains several such primes.

| Exact step | Count | Maximum |
|---|---:|---:|
| Difference-one smooth pairs | 436 | 177,182,721 |
| Difference-two smooth pairs | 533 | 354,365,442 |
| Possible indices after offsets 0 through 5 | 582 | 50,692 |
| Through 6 | 276 | 2,436 |
| Through 7 | 169 | 2,030 |
| Through 8 | 120 | 580 |
| Through 9 | 92 | 198 |

The initial shifted superset has 3,652 members. The screening leaves indices below 10 alone. The code then checks **every** index 0 through 198 by reduction modulo the prime 1,000,003. In each pair a coordinate of maximum possible degree retains that degree and the two reductions are coprime. A nonconstant common primitive factor over the integers would have to retain its degree in the full-degree coordinate, which is impossible. The calculation proves assertion 2 subject to review of the argument and exact replay.

## 6. A uniform test from a nearby prime

**Proposed theorem.** Let $p\ge5$ be prime, $k=p+j$ and $0\le j<p$. Suppose that the two entries of $V_j$ are coprime over $\mathbf F_p[t]$ and that
$
 \begin{cases}
 2j+7\not\equiv0\pmod p & (p\equiv1\pmod3),\\
 j(j+7)+27\not\equiv0\pmod p & (p\equiv2\pmod3).
 \end{cases}                                                            \tag{4}
$
Then $V_k$ has no common complex zero. In particular this test depends on the small offset $j$, even though it proves the assertion at the full index $k$. The finite checks below yield the conclusion at **every index from 0 to 1,000,000**, and at **every $p+j$ with $p$ prime and $0\le j\le10$**, without a restriction on the scale.

**Proof.** Write $W_n=A_n+B_nX$ in the quotient basis $1,X$, so $A_n=f_n+g_n$, $B_n=-2g_n$. Here $W_n$ denotes the reduced class of $(1-2X-2Y)^n$. A common complex zero would be algebraic since at least one polynomial is nonzero. Fix a place above $p$. At $v(t)\ge0$ the invertible multiplication from Section 3 and the coprimality at $j$ already exclude it.

For $v(t)<0$, the key is to compare two coefficient vectors, one in the top degree over the integers and one in the top degree after reduction modulo $p$. We will sometimes use $(A_k,tB_k)$ instead of $(A_k,B_k)$. This preserves any common zero at $t\ne0$.

Here is the elementary criterion. Suppose a vector polynomial of degree $n$ has leading coefficient $pU$ and its reduction has degree $d<n$ with coefficient $V$ there. If $\bar U,V$ are independent over $\mathbf F_p$, there is no common zero of negative valuation. Indeed the smallest valuation of a vector term, using the minimum of the two coordinate valuations, can occur only at $n$ or $d$. For cancellation they must tie. Divide by $t^d$ and reduce. The coefficient $pt^{n-d}$ would be a unit giving a linear dependence, a contradiction.

### Leading terms over the integers

Put $R_u(X)=[X^u]$ in the quotient, where brackets here mean reduction of the indicated monomial. These $R_u(X)$ are unrelated to the scalar resultants above. We have
$
 R_0=1,\quad R_1=X,\quad R_2=1,\qquad
 R_u=R_{u-2}+(u-2)tR_{u-3}\quad(u\ge3).
$
Thus the scalar and linear coefficients have degrees bounded by $\lfloor u/3\rfloor$ and $\lfloor(u-1)/3\rfloor$ respectively. Reducing the $Y$-powers separately gives
$
 W_n=\sum_{u+2v\le n}\frac{n!(-2)^u(-3t)^v}{u!v!(n-u-2v)!}\,R_u(X).
$
Write $c_n=n!(-3)^{\lfloor n/2\rfloor}/\lfloor n/2\rfloor!$. For even $n=2r$ the coefficient of $t^r$ in $A_n$ is $c_n$ and $\deg B_n\le r-1$. The coefficient of $t^{r-1}$ in $B_n$, for $r\ge1$, is
$
 c_n\left(\frac{2r}{3}+\frac{4r(r-1)}{27}\right)=c_n\,\frac{n(n+7)}{27}.
$
Only $u=1,4$ contribute to that coefficient. For odd $n=2r+1$ the coefficient of $t^r$ in $W_n$ is $c_n((2n+7)/9-2X)$, from $u=0,1,3$. Both entries have degree at most $r$. Since $p\le k<2p$, $v_p(c_k)=1$ and $c_j$ is a unit.

### Leading terms over the residue field

In the quotient modulo $p$, the reduction of $(1-2X-2Y)^p$ acts as $1-2X^p$. It acts on a linear form $A+BX$ by
$
 A+BX-2A R_p(X)-2B R_{p+1}(X).
$
This uses only multiplication by $p$th powers before reduction. Take $b=\lfloor p/3\rfloor$.

If $p=3b+1$, $R_p$ has leading term $cXt^b$ with $c=\prod_{i=1}^{b}(3i-1)$ nonzero modulo $p$, and $R_{p+1}$ has only a scalar term at degree $b$. If $p=3b+2$, put $C=\prod_{i=1}^b(3i+1)$, a unit. The leading scalar of $R_p$ at degree $b$ and that of $R_{p+1}$ at degree $b+1$ both equal $C$. The coefficient of $Xt^b$ in $R_{p+1}$ is $-C$ modulo $p$.

For verification, the terms with only length-three reductions give the products for $R_{3b+1}$ and $R_{3b+3}$. Write $C_i=\prod_{a=1}^i(3a+1)$, $D_i=\prod_{a=1}^i(3a-1)$, with empty products one. The scalar coefficient at $t^b$ in $R_{3b+2}$ obeys $S_b=C_{b-1}+3bS_{b-1}$ with $S_0=1$, hence equals $C_b$. The linear coefficient at $t^b$ in $R_{3b+3}$ satisfies $L_b=D_b+(3b+1)L_{b-1}$ with $L_0=1$. Induction gives $L_b=(3b+2)D_b-C_b$. These identities prove the assertions without any division modulo $p$.

### Applying the criterion

Put $r=\lfloor j/2\rfloor$. For $p=3b+1$ the reduced degree of $(A_k,B_k)$ is $b+r$. If $j$ is even its leading direction is $X$. The integral leading direction after division by $p$ has nonzero scalar part modulo $p$ by (4), since $k$ is odd. If $j$ is odd the reduced vector has a nonzero $X$ part from $A_j R_p$ by (4), whereas the divided integral leading direction is scalar.

For $p=3b+2$ and $j$ even, the reduced leading coefficient at degree $b+r$ is scalar, equal to
$
 -2 C c_j\left(1+\frac{j(j+7)}{27}\right).
$
It is nonzero by (4). The divided integral leading vector has nonzero $X$ component. For $p=3b+2$ and $j$ odd use the vector $(A_k,tB_k)$. Its reduction has top degree $b+1+r$ and direction $(1,-1)$ from $B_j R_{p+1}$. The divided integral leading direction is $(1,j(j+7)/27)$ modulo $p$. These are independent by (4).

In all four cases the integral degree is $\lfloor k/2\rfloor$ and the reduced degree is strictly smaller. This proves the theorem.

### Exact consequences

For offsets 0 through 10 form the integer $R_j(2j+7)(j(j+7)+27)$ with the resultants of Section 3. Outside its prime divisors the test works for every $p>\max(3,j)$. Use the appropriate factor from (4) to discard irrelevant primes. Cases $p\le\max(3,j)$ are already covered by Section 5. For $k>198$ the only indices still needing a replacement prime are below. The third column is the new offset. Each replacement passes (4) and the short modular gcd test directly.

| $k$ | Replacement prime | $j$ |
|---:|---:|---:|
|207|199|8|
|243|241|2|
|562|547|15|
|608|607|1|
|16010|16007|3|
|18869|18869|0|
|94570|94559|11|
|243637|243623|14|
|2021789|2021783|6|
|2609406488|2609406487|1|
|1168046524191|1168046524147|44|
|51232928683605|51232928683579|26|

The companion script verifies every prime factor by trial division and checks the factorization by multiplication. For the separate interval claim it sieves primes through one million. At each index from 199 onward it tries primes downwards, taking $p>k/2$. For $j\le40$ a nonzero integer resultant modulo $p$ suffices. For larger offsets it computes the two short rows and their modular gcd directly. Every index passes. The largest offset is 113. This is a finite certificate algorithm, with no numerical approximation. It is not a proof of arbitrarily long coverage.

**Limits of the nearby-prime method.** A first exceptional $k$ would require *every* prime $k/2<p\le k$ to fail (4) or give a common root modulo $p$ at the shorter index $j=k-p$. In particular, away from the explicit factors in (4), $p$ must divide the nonzero integer resultant $R_j$. A prime gap bound alone gives no such nondivisibility. This is the cleanest new sufficient route I found to the unrestricted theorem.

## 7. Consequences and limits

For the elliptic triangle and $q=Y^2-X^3+3X$, the paper's linear comparison and Stokes decomposition turn nonzero remainder into nonvanishing of $J_k(\xi)=\int_T\ell^k e^{\xi q}$. Under those external results, the [degree-four family in Theorem 6.1](https://hexagonmath.org/pdf/2612.00058v3#page=8) therefore has eventual factorial nonvanishing in every dimension $n\ge3$ for the scales above, with $k=n-3$. Real scales already give a positive integral directly. The new algebraic certificate is most useful for complex scales. It does not imply a support-length window, and the analytic comparison in the external paper is not independently verified here.

Under these local tests alone, a failure would require a common root of both coordinates beyond 1,000,000, the dyadic constraint at every place, the original obstruction at five and at least four more primes greater than 29 where the scale vanishes at every place. The number of forced distinct primes becomes an effective obstruction for any prescribed support. Unrestricted scales can introduce new primes with $k$, so this does not establish uniform coprimality.

From this directory, run [check_elliptic_recurrence.py](check_elliptic_recurrence.py) and then [check_prime_neighbours.py](check_prime_neighbours.py) with Python 3 and SymPy and assertions enabled. The [local checks](eit_vi_elliptic_local_checks.txt) and [nearby-prime checks](eit_vi_elliptic_prime_neighbour_checks.txt) preserve the original chat-run output. The first script verifies the initial 198 and the supporting smooth-number computation. It also tests the weighted coefficient bounds in Section 2 through index 68. Those finite tests are separate from the path proof at all indices. The highest priority checks are the reduction of multiplication by $\ell^p$ on the additive quotient, the weighted paths with changing parity, completeness of the Pell enumeration and the leading vectors for the four cases of Section 6.
