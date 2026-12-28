# Arbitrary digit depth in the binary cubic rows

Use \(N=m+1\) and \(d=[\mathbb Q(a,b):\mathbb Q]\) for a triple of
zero moments of \((x+y)^3+(x+y)(ax+by)\) starting at \(m\ge1\).
Thus the three divided differences of \(Z_N,Z_{N+1},Z_{N+2}\) vanish.
See [the exact rows and integrality](FLAT_TOP_LINEAR_FORMS.md#cubic-triples-at-specified-starts-with-unrestricted-coefficients).
Use \(v(p)=1\) and \(s=\min(v(a),v(b))>0\) at a nonunit place.

**Theorem 20 (Below the fixed point).**
If \(p\ge173\) divides any of the three degrees and \(0<s<1/(p-1)\),
then necessarily
\[
 s=s_h=\sum_{i=1}^h p^{-i},\qquad h\ge2,\qquad p^h\mid e
\]
where \(e\) is the local ramification index. There is no size condition
on the degree. This includes coincident scaled residues and zero digits.
At a tie \(s_h\) the degree divisible by \(p\) must have valuation at
most \(h\).

The weight recursion has fixed point \(1/(p-1)\). Below it every
positive digit weight is smaller than the preceding one. This makes
one of two possible starting digits strictly preferable. At the
fixed point [an explicit family](#simultaneous-ties-at-the-fixed-point)
shows that the same carry and equality flags can give arbitrarily
different normalization losses. A second result below uses nearby
degrees to narrow the remaining problem.

## The scalar comparison

For \(n\ge0,\ b_0\in\{0,1,2\}\) put
\[
 J_{n,b_0}(W)=\sum_{i=0}^n(-1)^{n-i}\binom ni(2n+b_0)_{n-i} W^i .
\]
Compare individual term valuations, before addition. Put
\(n=Ap+t,\ 0\le t<p,\ b'=\lceil(2t+b_0)/p\rceil\).
Write \(3t+b_0=cp+r\) with **\(1\le r\le p\)**, and
\(\epsilon=c+1-b'\), which equals \([r\le t]\).
Put \(V=-W^p/p\). Apart from a common scalar of valuation
\(A+\epsilon\), the weights at \(i=Ip+h\), \(0\le h<p\), are
those of the following expressions. Here \(J_I\) denotes the
coefficient of \(V^I\) in \(J_{A,b'}\).

| Digit | Expression giving the weight |
|---|---|
| \(h<r\) | \(W^h J_I V^I(3A+b'-I)^\epsilon\), with extra factor \(p(A-I)\) if \(h>t\) |
| \(r\le h\le t\) | \(W^h J_I V^I/p\) |
| \(h\ge r,\ h>t,\ \epsilon=1\) | \(W^h (A-I)J_I V^I\) |
| \(h\ge r,\ \epsilon=0\) | \(W^h (I+1)J_{I+1} V^I\) |

Take only indices in range, with a zeroth power interpreted as one.
Indeed the binomial contributes \(\binom AI\) and the extra borrow
\(p(A-I)\) if \(h>t\), up to units. Removing multiples of \(p\)
from the rising product leaves the multiples indexed by
\(2A+b',\ldots,3A+c-I-[h\ge r]\). In the last line the lost
factor \(3A+b'-1-I\) combines with \(A-I\) by the adjacent
coefficient ratio. This derivation keeps the valuations of the
higher factorials exactly. The comparison with a truncated exponential
in [Hajir, Lemmas 2.6 and 2.9](https://arxiv.org/pdf/math/0406307#page=7)
uses the Coleman condition for the single row. Here the no-carry
hypothesis on adding \(n,2n+b_0-1\) is unnecessary.

For \(0<v(W)<1/(p-1)\), the only possible winning digit is
\[
                  h=0\quad(\epsilon=0),\qquad h=r\quad(\epsilon=1).
\]
In the first case compare the last line with digit zero at \(I+1\),
using \(v(V)<v(W)\). In the second compare within \(I\), using
\(r v(W)<1\). The winning sublist is the complete next polynomial
up to a common weight. A negative argument valuation selects the
top power strictly, since the polynomial is monic integral.
Consequently off the ties the winner is unique by iteration.
This also holds for \(n=0\) with just the constant. At a positive
step a winning index is divisible by \(p\) precisely in the
zero-digit branch.

## The first nonzero digit

Write \(j=kp\) for the divisible degree. Use the
[first block and row rules (44)–(46)](BINARY_CUBIC_TWO_LEVELS.md#the-first-blocks)
with \(T=-w^p/(p(p-1)!)\), \(F=J_{k,0}(T)\), \(B=TF'/k\),
\(C=(3F-B)/2\), \(w=az\), \(v(a)=s\), \(R=b/a\),
\(\Delta=[1,R]\) and \(\nu=v/s\). We use these rules only with
zero loss from the minimum coefficient weight of the pair.
The first block proof takes out the higher factorials exactly and
uses no bound on \(k\). In particular all errors after normalization
have weight at least \(\nu(p)>p-1\) when the loss is zero.
The [cases \(s\le1/p\)](BINARY_CUBIC_TWO_LEVELS.md#before-the-second-tie)
apply unchanged. For the tie, reduction of \(F\) is \(T^{p\lfloor k/p\rfloor}\)
times \(J_{k\bmod p,0}\) by the last \(p\) rising factors.
The nonzero-root and rotation arguments there use the low digit
and the differential equation, even for an arbitrary upper quotient.

For larger \(s\) below the fixed point set \(W_1=T\),
\(W_{i+1}=-W_i^p/p,\ x_i=\nu W_i(a)\).
Then \(1>x_1>x_2>\cdots\) and \(x_i=0\) exactly at \(s_i\).
At step \(i\) with degree \(n=\lfloor j/p^i\rfloor>0\)
and parameter zero write \(F_i=J_{n,0}(W_i)\),
\(B_i=W_i F_i'/n\) (prime in its argument).

When \(p\mid n,\ x_i>0\), the digit-zero terms of \(F_i,B_i\)
are the corresponding terms of \(F_{i+1},B_{i+1}\) up to
the same scaling and units congruent to a common unit modulo \(p\).
This follows by taking out the multiples as above, with the full
blocks of nonmultiples contributing \((p-1)!\equiv-1\) and the sign
from \(W_i^p=-pW_{i+1}\). The other digits of \(F_i\) cost at least
\(\nu(p)\) extra. For \(B_i\) the first correction is
\(W_i(F_{i+1}-B_{i+1})\) in the same scaling, with subsequent
digits costing at least another \(x_i\) relative to this correction.
Indeed at \(Ip\) use the ratio
\[
 [W_i^{Ip+1}]B_i=\frac{n-Ip}{n(3n-Ip-1)}(-1)[W_i^{Ip}]F_i ,
\]
and the higher ratios up to digit \(p-1\) have unit denominators.
In particular all corrections of \(B_i\) from positive digits
are bounded below by \(x_i\) plus the minimum for the next pair.
If the next difference \(F_{i+1}-B_{i+1}\) is coefficientwise
small the same improvement applies to all these corrections.

Descend through these zeros until the first nonzero digit or a
nonpositive weight. For a nonzero digit \(t\) at positive weight
\(x=x_i\), assume for now that no later weight is zero. The scalar
comparison gives a unique leader for \(F_i\), and \(B_i\) costs
at least as much. Relative to that minimum the following leading
terms hold, with strictly higher errors:
\[
 \begin{array}{ll}
 \epsilon=0:& B_i/F_i\ \sim -W_i/(3t-1),\\
 \epsilon=1:& (F_i-B_i/3)/F_i\ \sim 2W_i/(3(r+1)).
 \end{array}
\]
Indeed in the first case \(r\ge3\), so digit \(r\) costs at least
\(rx-x_{i+1}>x\). Digit zero in \(B_i\) costs a factor \(p\).
In the second \(r\le p-3\), so the zero column costs at least
\(\nu(p)-rx>x\), and \(1-(Ip+r)/(3n)\) contains \(p\).
The next digit in either case gives the displayed coefficient by
the adjacent ratio (also valid at the last block). In the carried
case \(t>r\) since \(p\nmid 2t\). All earlier zero steps preserve
these leading comparisons because their positive weights are larger.
At the second node the same estimates apply to the polynomials
before division, with \(W_i(b)=R^{p^i}W_i(a)\).

Normalize the original pair to minimum zero. The first placement
requires \(C_a=O_2\), impossible in both cases. In the others the
row rules give \(\Delta B=O_1\) and a primitive cube ratio in
residue since \(\nu B_a<1\). But \(\Delta F=O_{20}\), and
\(\bar R^{p^i}\ne1\), so the indicated correction has difference
of weight exactly \(x<1\), impossible. In particular equal residues
were excluded before taking this difference.

If the descent reaches \(x_i<0\), the top monomial leads in both
members. For \(p\mid n\) all coefficients of \(F_i-B_i\)
contain \(2n\) by the binomial formulas. For \(p\nmid n\) the
next term of \(F_i\) has unit coefficient \(-2n^2\).
In either case \(C_a\) is a unit and the last two placements require
\(R=\zeta+O_1\) for a primitive cube root \(\zeta\).
The top power has exponent \(j\) in \(z\), so \(3\mid j\).
If \(p\nmid n\) and \(-x_i\le1\), the next term has nonzero
difference at weight \(-x_i\), while the top difference costs at
least \(p-1\) by the binomial theorem. The earlier zero steps
do not affect \(F\) at this precision. Otherwise \(F-B\)
has coefficient weight greater than one throughout the ascent.
This contradicts the required weight one of \(\Delta B\) from
the positive neighbour or the two negative neighbours as in the
\(x<0\) argument of (44). The same latter proof applies at
\(x_i=0,\ p\mid n\), where reduction gives \(F_i=B_i=W_i^n\).
This proves the assertion about \(v_p(j)\) at a tie. Finally
\(s_h\) has reduced denominator \(p^h\).

## Simultaneous ties at the fixed point

Let \(p\equiv2\bmod3,\ p\ge173,\ t=(p+1)/3\) and
\[
 k=t(1+p^2+\cdots+p^{2m_0}),\qquad j=pk,\qquad
 1\le m_0,\quad 2m_0+3\le p/12 .
\]
Then \(\log_p(3j)<2m_0+3\). For instance \(p=173,m_0=5\) gives 32 minimizers.
Arbitrarily large \(m_0\) are
possible since any finite list of primes \(2\bmod3\) misses such a
prime dividing three times their product minus one.

Let \(\pi^{p-1}=-p,\ T(a)=\pi u\) for a unit \(u\) and use
\(\nu(\pi)=1\), so \(s=1/(p-1)\) and \(W_i(a)=\pi u^{p^{i-1}}\).
The minimum for \(F\) occurs at exactly \(2^{m_0}\) powers.
The leading reduction after scaling by a minimum term, up to a
nonzero monomial and scalar, is
\[
                 \prod_{i=1}^{m_0}
           (1+2\bar u^{(1-p)p^{2i-1}}).
\]
The same is true for \(B\). For unramified \(u\) with \(\bar u^{p-1}=-2\) **both**
values lose at least \(m_0\) in weight. For \(\bar u=1\)
neither loses anything.

Here are details of the precision of this product. In the first
digit \(t\) the winning digit is 1, with next parameter 1.
At each subsequent \(t\) the incoming and outgoing parameter is 1
and the winning digit is 2. At either such step write \(r=1,2\)
respectively. Through relative weights strictly below \(p-3\)
one may keep only \(r\le h\le t\). The discarded digits cost
at least \(p-1-r\) or \(p-1\) by the table. For each retained
\(h\), removal of the multiples gives a fixed nonzero scalar
times \(W^h J_{A,1}(V)\) after common scaling, with termwise
unit errors divisible by \(p\). Indeed the binomial has digit
factor \(\binom th\), the nonmultiple rising factors have fixed
end pieces and full blocks contributing \((-1)^{A-I}\) up
to a fixed sign, and the substitution for \(W^p\) restores the
alternating sign of \(J_I\). Inserting the Euler derivative
\(\theta=W\,d/dW\) simply multiplies the digit by \(h\) to this
precision, also giving the claim for \(B\) at the bottom digit.

At an intervening digit \(t_{\rm low}=0,\ b_0=1\), the zero part
is \(J_{A,1}(V)\) after common scaling. The positive part is
\[
            W(1+c_1 W+\cdots+c_{p-2}W^{p-2})J_{A,1}'(V)
\]
to the same precision with integral constants. Indeed the exact
ratio at \(Ip+1\) to \(Ip\) is \(-(A-I)/(3A-I)\), equal to
\((I+1)J_{I+1}/J_I\) where applicable. The remaining digit
ratios have unit denominators independent of \(I\) modulo \(p\).
Thus the pair of steps consisting of this zero and the next \(t\)
multiplies the remaining polynomial by a scalar polynomial whose
leading factor, after removing a monomial, is \(1+2W/V\).
The two choices use digits \((0,2)\) and \((1,1)\) in increasing
order of significance. They do not overlap. The factors multiply
also through all relative weights below \(p-3\), because \(W/V\)
has weight zero and the Euler multiplier never lowers a term weight.
At the specified cancelling residue each factor gains at least
one if \(u\) is an unramified lift. For general lifts the residue
condition alone gives a positive gain, so for the quantitative
bound take \(u\) unramified. Since \(m_0<p-3\) the discarded terms
cannot affect that bound.

This is a test of the normalization of the two columns at one node.
One may keep \(R=2\) fixed, so the example does not require coincident
residues. It does not construct a triple. It rules out deciding
normalization loss from shifts, digit ties, zero digits and coincidence
flags alone. It leaves open a method carrying extra residue information,
or a direct comparison that cancels the shared factors.

## Moving the prime away from the three degrees

**Theorem 21 (Degree bounds and a nearby simple prime).**
Use the logarithmic radical input of
[Theorem 15](FLAT_TOP_LINEAR_FORMS.md#effective-degree-bounds-from-three-consecutive-degrees)
with the [same import status](../../arithmetic/EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum).
Along any sequence of triples with \(U=\log N\to\infty\),
\[
        (1/4-o(1))U^2\le d\le (96+o(1))N/U^2 .
\]
There are integers \(L\asymp\sqrt d\) and primes \(p\gg U\sqrt d\)
with \(p\Vert N+L=kp\) and a place over \(p\) with both nodes
nonunits. At any such place for the selected prime, necessarily
\[
  1/(p-1)\le s\le(1+o(1))/p .
\]
At strict inequality on the left put \(x=p-1/s,\ y=px-1/s\).
Then \(y\gg U^2\). The proof below also reduces this strict case
to a tie of two explicitly specified types.

### Prime supply

For integers \(H\to\infty,\ H\le\sqrt N\), the interval
\(N+1,\ldots,N+H\) supplies primes larger than \(H\) occurring
to exponent one with total logarithm at least
\[
                         H(U-\log H-o(U)).                       \tag{60}
\]
To see this first sum the logarithms of the radicals of the
**individual** integers. The result is at least \((1-o(1))HU\).
Here is the polynomial \(abc\) argument so that only the same
integer input is needed. Fix any block size \(q\ge2\).
A rational polynomial \(P\) of some fixed degree \(D\) maps
\(0,-1,\ldots,1-q\) to \(0,1\) and has all its finite critical
values in \(\{0,1\}\). First map the endpoints affinely to 0 and 1.
For any remaining interior image \(u/(u+v)\) with positive integers
\(u,v\), compose with
\[
                z^u(1-z)^v (u+v)^{u+v}/(u^u v^v).
\]
Its maximum on \([0,1]\) is 1 at that image, both endpoints
go to zero, and its finite critical values belong to \(\{0,1\}\).
The number of interior images strictly decreases.

The squarefree part of \(P(P-1)\) has degree \(D+1\), since the
total excess multiplicity is \(\deg P'=D-1\). It contains all
\(q\) linear factors. For a block beginning at \(n\), clear a fixed
denominator in \(P(n)-(P(n)-1)=1\), take the positive sum among
the three absolute values and divide out the gcd, bounded by the
denominator. The log height is \(DU+O_q(1)\). Outside fixed primes
its radical divides the product of the \(q\) entries times an
integer polynomial value of degree \(D+1-q\), by factorization
over the rationals. Applying the input with arbitrarily small
fixed saving gives a block log radical at least
\((q-1-o(1))U\), uniformly in \(n\) here. Partition into disjoint
blocks, discard the incomplete block, then let \(q\) grow.
Thus the total repeated-power excess over individual radicals is
\(o(HU)\), which also bounds the cost of dropping primes of exponent
at least two from those radicals. Primes at most \(H\) contribute
at most \(H\log H+O(H)\) since their occurrence counts are at
most \(\lfloor H/p\rfloor+1\) and the floor sum weighted by
\(\log p\) is at most \(\log H!\). Larger primes occur only once.
This proves (60) using \(\vartheta(H)=O(H)\).

One may discard the prime divisors of \(9(N+1)(N+2)-2\), costing
\(O(U)\) in (60). This removes **every** exception to (45) of
[Proposition 18](FLAT_TOP_LINEAR_FORMS.md#short-offsets-without-the-two-resultant-tests)
because \(L\equiv-N\bmod p\). One may also drop \(L<3\).
By the same Dusart estimate as in Theorem 15, one remaining prime
is at least \(H(U-\log H-o(U))\).

Take \(H=\lfloor C\sqrt N/U\rfloor\) with \(C>2\sqrt6\).
Then \(p>6(L+k)\), and Proposition 18 gives
\(d\le2H(2H+1)\). Letting \(C\downarrow2\sqrt6\) gives the upper
bound. For the other applications use only the unit part of
Proposition 18. Whenever \(p>6L+7\) and (45) holds, a mixed
reduction is impossible and if all places are units then
\(d\le2L(2L+1)\). Indeed the reductions on units use only the
first \(2l+1\) coefficients in the row at \(-l\), for
\(l=L,L-1,L-2\). The calculation ruling out a common root of all
three \(H_l\) and the intersection length use only these reductions,
the nonzero small denominators and (45), independently of \(k\).

### The upper bound on the nonunit valuation

We give details for \(L/p=o(1)\), \(b_*=\log_p(3(N+L))=o(p)\).
Then at a nonunit place
\[
 s\le 1/(p-3L-1)+10b_*/p^2 .                                    \tag{61}
\]
Indeed suppose this fails and use (39) of
[Lemma 16](FLAT_TOP_LINEAR_FORMS.md#the-same-jump-in-adjacent-rows)
in the rows \(n=kp-l,\ l=L,L-1,L-2\). Here \(p\nmid n\).
At \(e'\ge p^2/4\) the denominator sum is at most
\((e'-1)/(p-1)+b_*\), so the linear term wins over these indices.
Below that cutoff the lower bound is
\[
 (e'-1)s-\lfloor(e'+3l)/p\rfloor
          -(T-1)[e'\ge i-3l]
\]
with at most one extra jump \(i=rp>0,\ i<p^2/4+3L\),
\(T=v(3kp-i)\ge2\), where \(i\le kp+2L\) if used.
For \(3\mid i\) the extra cost cancels against the binomial
borrows at levels 2 through \(T\), since the residue of \(n\)
is then \(i/3-l\). Without this cost all indices \(e'>1\)
are strictly positive. Otherwise \(kp\bmod p^2\ge p^2/3\).
At \(i-3l\) the binomial is a unit, by both the low digit
\(p-3l\) and the higher residues. This is the unique possible
nonpositive minimum apart from 1, since every further block costs
\(ps-1>0\). Each row must use this jump below the cutoff.
The weights \((i-3l-1)s-r-T+1\) increase strictly in row order,
so the first two are negative. The exponents \(i-3L,i-3L+3\)
are coprime and both prime to \(p\), impossible for divided
differences at scaled residues. This proves (61).

To force a nonunit place choose the interval using the actual degree.
For fixed \(0<c<1/2\) take \(H=\lfloor c\sqrt d\rfloor\), which tends to
infinity by Theorem 17 and is at most \(\sqrt N\) by the upper bound.
The unit length is now strictly below \(d\), so
\[
          d\ge(1-o(1))p\ge(c-o(1))\sqrt d\,(U-\log H).
\]
If \(d/U^2\) is bounded then \(\log H=o(U)\), giving the asserted
lower bound on letting \(c\uparrow1/2\). The other subsequences
already satisfy it. Finally choose \(c=1/3\) and retain only the
last half of this interval, using (60) with the initial point shifted.
This supplies the claimed \(L,p\), with \(b_*=o(L)\) and \(d/p^2\ll U^{-2}\).

### Why the nearby prime leaves only the fixed point and short comparisons

Here \(\nu=v/s,\ P=\nu(p),\ x=p-P,\ y=px-P\), and the three
shifts are \(-L,-L+1,-L+2\). For \(s<1/p\) use the leading
power argument of Proposition 18. Indeed after dividing by
\(p^k\) and scaling by the top monomial of \(B\), equation
(25) holds to weight \(P\) with \(B\) and \(F-B\) in the
notation of (44), up to a common unit. This follows for every
\(k\) by the negative-row block table of (44), with \(l\) now
up to \(L\). The short factors still have length less than \(p\),
and after multiplication by \(w^{3l}\) all powers are nonnegative.
Only reduction modulo \(p\) of each unit part is needed.
In particular its leading coefficient at \(w^{kp-3l}\) is
a unit and the least weight is unique there. Both scaled residues
are units. The following comparison also covers this case directly.

Normalize by the minimum term weight of the pair \(F,B\) at
\(a\), regardless of cancellation. With \(w=az\)
write \(W=B z^{-3L}H_L(w)\) and use (26) of the
[short-row argument](FLAT_TOP_LINEAR_FORMS.md#the-tie-at-s1p)
with \(u=1,\ v=R,\ \rho=a,\ V_l=(F-B)g_l(w)\).
More explicitly the three multiplied rows are
\[
  W F_i^* + a^{3(L-i)}d_{L-i}V_{L-i}+O_P,\qquad
  F_i^*=z^{3i}H_{L-i}(w)/H_L(w),\quad i=0,1,2.
\]
Here the multiplier is \(a^{3(L-i)}\) after common scaling.
Errors are coefficientwise integral to this precision even after
\(\Delta\), since a negative digit comes with \(T^j,\ j\ge1\)
and \(p>3L\). The denominators are units.
In particular \(\Delta W=O_{3L}\) and
\[
 W(1)\Delta F_i^*+a^{3(L-i)}d_{L-i}\Delta V_{L-i}=O_{3L}
                    \quad (i=1,2).                               \tag{62}
\]
At least one \(\Delta F_i^*\) has weight at most one by the
\(U_2-U_1^2\) calculation following (26), valid since \(p>6L+7\).
Thus \(\nu B(a)\ge3L-7\). This contradicts the top monomial
when \(x<0\), and the first nonzero digit comparison when
\(0<x<1\) off the ties, since \(p\nmid k\). All ties \(s_h\)
with \(h\ge2\) are impossible by \(e\le d<p^2\).

At \(s=1/p\) there is no normalization loss at the first node.
The proof of Proposition 18 at the tie applies with the following
checks. The reduction of \(B\) at nonzero arguments has simple
zeros with \(F-B\) a unit by the low digit calculation in
Theorem 20. If \(\bar R=0\) then \(\Delta F_1^*\) is a unit.
Equations (62) give \(\Delta V_{L-2}=O_3\), forcing \(F-B\)
to be a unit at zero too, impossible for \(k\ge p\).
For \(k<p\) this requires the constant of \(F\) to be a unit,
in which case \(B\) has a simple zero there by the coefficient
ratio. For equal residues the simple-root argument following
(27) applies, including derivatives. For distinct residues the
unramified lifts and the cube rotation in Proposition 18 need
only these simple roots, \(F-B\) nonzero there, and \(P=p>6L+7\).
A unit rescaling of \(z^p\) in (25) leaves the argument unchanged.
Thus this tie is excluded too.

Suppose now \(x>1\). Since \(s=u/e\) with integral \(u\)
and \(u\le(1+o(1))d/p\), we have \(x-1\ge1/u\), giving
\(y=1+(p+1)(x-1)\gg U^2\). Also \(x=O(L)\) by (61).

First we exclude \(x>10b_*\). Compare \(F,B\) with the constant
of \(F\). At \(i\ge p\) all weights exceed \(2x\) by the bound
\(i x-P(i/(p-1)+b_*)\) from the rising denominator.
For \(i<p\) there is just the jump \(r=3k\bmod p\) (nonzero),
if \(r\le k\). Before it the binomial can only increase the cost.
At and after it the valuation saving is
\[
       D=v(3k-r)-[r>t]v(k-t),\qquad t=k\bmod p,
\]
where an inactive term is omitted, with a possible further binomial cost when crossing \(t\) after
\(r\). Thus the minimum of the pair occurs at the constant
or \(r\), and \(B\) sees the latter with a unit multiplier.
If \(rx-DP\le0\), (62) is already impossible.
Otherwise \(F\) is led by its constant. For \(r=1\) the saving
is positive and \(x=o(P)\), impossible, so the first digit of
\(B\) has weight \(x\). When the jump is absent just omit it.

The contenders for \(B\) now have weights \(x,rx-DP\).
If the latter is at most \(x\), then \(D>0\), \(3\nmid r\)
(since \(r=3t\) would cancel the saving), and \(r\to\infty\)
since \(x=o(P)\). Either the two weights tie or the unique
winner must cost at least \(3L-7\) by (62).
In both cases \(F-F(0),B\) have coefficient weight greater
than one. Hence both \(\Delta V_l\) in (62) have weight one.
As in Proposition 18 this forces a primitive cube ratio,
\(\nu\Delta F_1^*=4,\ \nu\Delta F_2^*=1\), and
\[
 \nu B(a)=\lambda=3L-6,\qquad B(b)/B(a)\equiv1,\qquad
 R=\zeta+O_1 .
\]
Indeed the two \(\Delta F_i^*\) weights differ by three and
the normalized second difference has weight one at the cube
ratio. The ratio of \(B\) follows from \(\Delta W=O_{3L}\).
A single winner is impossible since its exponent in \(T\) is
prime to three.

On a tie \(x=Dp/(r-1+D)\). Neither \(x\) nor \(2x\) can be
\(\lambda\), since \(p\nmid\lambda\) and \(r-1+D\) is strictly
between 0 and \(p\) (use \(D\le b_*=o(x)\)).
Thus \(x<\lambda\), and cancellation at both nodes gives
\(r\equiv1\bmod3\). Put \(\gamma=\zeta^p\), so
\(R^p=\gamma+O_P\). In \(B(b)-\gamma B(a)\) the two winning
terms therefore disappear through weight \(2x\). Their next
terms at weight \(2x\) have multipliers \(\gamma^2-\gamma\)
and successive coefficient ratios reducing respectively to
\(-(t-1)/(3t-2)\) and \(-2/3\).
Indeed \(r\ne t\), and if \(r>t\) the next digit still exists
since \(k\ge p\). Their difference is \((r-1)/(3(r-2))\ne0\).
Thus the difference has weight \(2x\), whereas its ratio to
\(B(a)\) is a unit. This excludes the tie.

### The two remaining comparisons above the fixed point

For \(1<x\le10b_*\), \(B\) must have a tied minimum.
Compare **termwise** at any minimizing
index \(i\) of \(F\). If \(p\nmid i\) the matching term of \(B\)
has equal weight. Otherwise
\[
         b_{i+1}/f_i=-(k-i)/(k(3k-i-1))
\]
has valuation at most zero since \(p\nmid k\), so the minimum
of \(B\) is at most \(x\) above the pair minimum. Equations
(62) apply with normalization by the **coefficient minimum**
even in the presence of loss, since only integrality is needed
for the bound on \(W(1)\). This proves the assertion as
\(x\le10b_*=o(L)\).

Write \(B\) as a scalar times \(T J_{k-1,2}(T)\).
Set \(q_0=(3k-1)\bmod p,\ M=(3k-1)\bmod p^2\) in least
nonnegative residues. In the index of this last \(J\) the only
possible minima are
\[
          0,\quad q_0,\quad M,\quad M'=p\lceil M/p\rceil .        \tag{63}
\]
Keep only indices in range, merging repeats. Indeed relative to
the constant the weight at \(i\) is
\[
 ix+P\left(v\binom{k-1}i-\sum_{h=1}^i v(3k-1-h)\right).
\]
At \(i\ge p^2/4\) this is positive by
\(x-P/(p-1)=(y-x)/(p-1)\gg U^2/p\) and \(b_*=O(U)\).
Below that cutoff the level-one sum counts \(h\equiv q_0\bmod p\)
and all higher levels jump only at \(M\), if positive.
On each side of the jump and within either low-digit range
\(h<q_0,\ h\ge q_0\) for \(i=Ip+h\), the earliest index wins.
Indeed the binomial borrow count is nondecreasing there as a
function of each digit separately with the other fixed, and a
block step costs \(px-P=y>0\). The possible first index in
the low range after the jump is \(M'\). This proves (63).

For a tie at distance \(D'>0\) let \(a'>0\) be the integral
coefficient valuation drop. Then
\[
     x=a'P/D',\qquad s=(D'+a')/(pD').
\]
If \(D'<p\), its denominator is at least \(pD'/a'=pP/x\)
unless \(p\mid D'+a'\). This lower bound exceeds \(d\).
In the exceptional case \(D'+a'=p\) since \(a'/D'=o(1)\),
so \(x=a'\) is integral and at least two. Here \(y\ge p\),
but the distance alone does not exclude this case.
If \(D'\) is a multiple of \(p\), write \(D'=Ip\).
Then \(a'\le I+2b_*+2<p\) by the floors and the cutoff,
so the denominator is divisible by \(p^2\), impossible.
For \(D'>p\) not divisible by \(p\), the same denominator
bound requires \(p\mid D'+a'\). Thus the only possible long
pairs are \(0,M\) and \(q_0,M'\). Short pairs must have
\(D'=p-a'\). These are necessary tests only.

## What remains

For the proposed direct test at \(p\mid j\) and
\(\log_p(3j)\le p/12\), Theorem 20 leaves exact ties \(s_h\)
with \(h\ge2\) below the fixed point, the fixed point, and the
region above it. Theorem 19 handles all of these for \(3j<p^3\).
A uniform exclusion of two nonunits would suffice for eventual
closure, by the prime and degree bounds of Theorems 15 and 17
and the unit calculation of Theorem 14.

For the alternative using Theorem 21 it suffices to exclude
the fixed point and the short and long ties in (63) under (62)
at the selected offsets. The coefficient version of (62) is
necessary even if evaluation loses weight. At the fixed point
the same adjacent coefficient comparison bounds the difference
between the minimum for \(B\) and the pair minimum by one,
so a tie for \(B\) is necessary there too. A further step
would have to control the common factors of the two evaluated
columns together with their divided differences. Neither the
individual term comparison nor the simultaneous-tie example
settles those equations. All arguments here are internal.

## Finite controls

Run from the root with CPython 3.12.3 and assertions enabled.

```sh
python3 research/factorial/image-rigidity/binary_cubic_uniform_carries.py
```

The [checker](binary_cubic_uniform_carries.py) streams valuations and
unit parts from the monic end by the exact adjacent ratio. For
\(p=5,7,11,13,17\) and \(1\le n\le2p^2\) it checks every digit
table entry for all three parameters. For \(p\nmid n\) it also
tests the list (63) with \(k=n\) restricted to \(4i<p^2\)
at \(v(T)=1/(p-1),2/(p-1),1/2,1\).
It compares all leading coefficients of the product example for
\((p,m_0)=(11,1),(11,2),(17,2),(173,1)\). The small primes
test identities outside the theorem's size conditions. The internal
run passed 3918 rows, 1200 offset polynomials and four products.
No proof step depends on the sample.
