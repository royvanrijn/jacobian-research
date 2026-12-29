# Two successive gains from moving a cubic branch fibre

A cubic change of parameter branched at \(0,\infty\), followed by
one branched at \(1,\infty\), gives the following tower over \(\mathbb Q\).
Write \(m=\dim_{\mathbb F_3}J(\mathbb Q)[3]\) and let \(\lambda\)
be the [minimum rank of the local valuation rows, (2)](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point).

| Level | Parameter in \(y^2=G(t)\) | Genus | \(m\) | \(\lambda\) for \(c=3\) | \(m-\lambda\) |
|---|---|---:|---:|---:|---:|
| \(C_0\) | \(t\) | 3 | 0 | 0 | 0 |
| \(C_1\) | \(t=u^3\) | 11 | 1 | 0 | 1 |
| \(C_2(c)\) | \(u=1+cv^3\) | 35 | 2 | 1 | 1 |

The gains in \(m\) hold for **every** \(c\in\mathbb Q^\times\).
Infinitely many rational cube classes of \(c\) give the displayed loss,
including \(3\ell\) for every prime \(\ell>3\). Other scales can lose both directions. Thus the second new
torsion class fails to increase the dimension available for
specialization. The construction does not iterate by choosing any
single new split fibre. Below we also restrict the possible
configurations of branch values in an infinite tower.

## Detecting new classes and testing the next branch

For a double cover \(C\to\mathbb P^1\) call a fibre split if it
consists of two distinct rational points \(P_a^\pm\). Put
\(\delta_a=[P_a^+-P_a^-]\) in the Jacobian \(J\). Change the line
coordinate to send two distinct rational values to zero and infinity.
Use \(x=d z^3\) in this coordinate for \(d\ne0\) rational. Denote the
normalized cover by \(\pi:C'\to C\) and its Jacobian by \(J'\).
When both fibres are split write
\[
 \partial:\mathbb F_3^2\to J(\mathbb Q)/3J(\mathbb Q),\qquad
 (i,j)\longmapsto i\delta_0+j\delta_\infty .
\]

**Proposition VF1 (evaluation test).**

With two split fibres, the
gain in the deck-fixed rational three-torsion over the pullbacks is
\(\dim\ker\partial\). Suppose in addition that

1. \(J[3]\) contains no line of character \(\chi\) of
   \(\mathbb Q(\zeta_3)/\mathbb Q\), and
2. evaluation of \(J(\mathbb Q)[3]\) on the two differences is
   injective into \((\mathbb Q^\times/\mathbb Q^{\times3})^2\).

Then this is the **full** gain. If the rational three-torsion
upstairs evaluates injectively on the two ramified differences
upstairs, \(J'[3]\) also has no \(\chi\)-line.

*Proof.* For a three-torsion divisor class \(T\) use a function \(h\)
with \(\operatorname{div}h=3D\), \([D]=T\). Evaluation on a degree-zero
divisor is the product of values with multiplicities, modulo cubes.
At zeros and poles use leading coefficients in local parameters.
Their orders are multiples of three, so the choices disappear.
Changing \(D\) changes \(h\) by a constant times a cube. To see that
evaluation kills principal divisors, move \(D\) away from their support
by weak approximation and use Weil reciprocity
\(h(\operatorname{div}g)=g(3D)\). Thus evaluation factors through
\(J/3J\) in the second argument. These operations are over the
field of definition when the curve has a point, by the divisor
descent in [R2](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point).
For a norm-one \(h\), evaluation on \(\delta_a\) squares the
leading coefficient at the plus point in the line parameter, which
retains exactly the same information modulo cubes. Compare
[Poonen–Schaefer, §§5–7](sources/poonen-schaefer-explicit-descent.pdf#page=8)
on evaluation and ramification for cyclic covers of the projective line.

By the [invariant-divisor calculation in T1](HYPERELLIPTIC_THREE_POWER_COVERS.md#a-test-on-the-first-cubic-cover)
applied over \(\mathbb Q\) in degree three, pullback is injective and
the two signed differences give the basis of the boundary quotient.
Its part lifting to rational three-torsion is \(\ker\partial\).
This calculation only uses the rational boundary, independently of
the cyclotomic filtration in T1.

Over \(K=\mathbb Q(\zeta_3)\) let \(\tau\) generate the deck group and
\(\kappa=\tau-\tau^2\). On three-torsion
\[
             \kappa^2=1+\tau+\tau^2=\pi^*\pi_* .
\]
Evaluation of \(\kappa w\) on a ramified difference upstairs is
trivial for any \(w\in J'(K)[3]\), by functoriality and pointwise
fixity. Pullback classes evaluated there give the downstairs values
by pushforward of divisors. Rational cube classes inject into those
over \(K\) by the norm. Hence condition 2 forces \(\pi_*w=0\) for
every *rational* \(w\), by applying this argument to \(\kappa^2 w\).
Now [CK1](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md#a-ramification-divisor-criterion-for-the-cubic-prym)
and condition 1 put all such \(w\) in the fixed group.

For a \(\chi\)-eigenpoint \(w\) upstairs, \(\kappa w\) is rational.
The last evaluation hypothesis forces \(\kappa w=0\), hence \(\tau w=w\).
The boundary quotient has trivial Galois action, so \(w\) is a pullback.
Injectivity and condition 1 give \(w=0\). \(\square\)

More generally, with at least one split fibre and the other nonsplit
or a rational Weierstrass fibre, the only possible deck-fixed gain
requires \(\delta_a\in3J(\mathbb Q)\) for the split fibre. Indeed for
a conjugate pair the other difference is anti-invariant. At a
Weierstrass point the order of the line coordinate is \(\pm2\),
still prime to three. The eigenfunction proof of the quotient in
T1 applies with this residue replacing the two equal entries.
In the three-point boundary the sum-zero space modulo the order
vector is generated by the one signed difference. If neither
fibre splits, the invariant part vanishes by the same calculation
(average over the group of order dividing four). Two Weierstrass
fibres give a zero-dimensional quotient.

## The two identities

**Theorem VF2 (successive gains).**

The first four columns of the
table hold for every nonzero rational scale. Neither \(J_1[3]\) nor
\(J_2(c)[3]\) contains a \(\chi\)-line.

Take
\[
\begin{aligned}
 G(t)&=t^8-24t^6+168t^5-272t^4-48t^2+192t+64,\\
 H(t)&=t^4-12t^2+84t-136,\\
 L(u)&=t^4+8-12t+6(4t-2t^2)u,\qquad t=u^3.
\end{aligned}
\]
The two identities are
\[
\begin{aligned}
 H(t)^2-G(t)&=144(t-4)^3(t-2),\\
 L(u)^2-G(u^3)&=-24u^3(u-1)(u^3-2)(u^4+2)^3 .
\end{aligned}                                                    \tag{1}
\]
The second was obtained first. To reconstruct it, expand
\[
 (t+6r(r-1)u+r^2(r-3))^2-12r(r-1)(u-1)(u+r)^3 .
\]
The result is
\(t^2+(-34r^3+42r^2-12r)t+r^4(r^2+6r-3)\).
Taking \(r=2/t\) and multiplying by \(t^6\) gives \(G(t)\).
The extra zero at \(r=1\) is then a branch value of the double
cover. In seeking the first identity one can match the top
coefficients of \(G\) by a monic quartic and impose \(H(2)=0\).

*Proof.* \(G\) is squarefree, \(G(0)=64,\ G(1)=81\).
The two substitutions preserve squarefreeness, and the even degrees
\(8,24,72\) give the genera. All boundary points at the two steps
are rational. At either infinity take the positive branch to mean
\(y/t^4\to1\), and at \(u=1\) take \(y=9\).

Use \(h=(H+y)/(H-y)\) and \(l=(L+y)/(L-y)\). In (1) the common
zeros of the two factors in each norm occur only over \(t=2\).
There the numerator and denominator of the ratio both have order one
since \(y\) has order one and \(H\) or \(L\) vanishes to order at
least two. All other finite orders of \(h\) are multiples of three.
At positive infinity \(h\sim t^4/36\), with the opposite order at
negative infinity. Thus \(h\) acquires a divided divisor on \(C_1\).
Its class is outside the pullbacks, since the divided divisor has
coefficients \(-4,4\) at infinity, unequal modulo three in the
boundary quotient. Here and below a divided divisor means one third
of the divisor of the indicated function, and the divisor is deck
invariant because the function comes from downstairs.

For \(l\) the only exceptional finite fibre on \(C_1\) is \(u=1\).
At the two positive branches its expansions are
\[
            l\sim\frac{1}{2(u-1)},\qquad l\sim-\frac{u^5}{6}
                 \quad(u\to\infty).
\]
The factor \(u^4+2\) is coprime to \(u(u-1)(u^3-2)\) and to
\(G(u^3)\). Thus \(l\) similarly acquires a divided divisor on \(C_2\)
whose coefficients at \(v=0\) are \(-1,1\). This gives a second
independent rational class.

For the upper bounds, the Frobenius polynomial at the good prime 5
on \(J_0\) has value 352 at 1 and value prime to three at \(-1\).
This excludes both rational and \(\chi\)-lines by specialization of
prime-to-five torsion and \(5\equiv-1\bmod3\). At 7, in the odd
model \(x=1/(t-2),\ z=x^4y\), the Jacobian has order 702. The
difference over \(t=0\) is twice the class of
\((-1/2,8(-1/2)^4)\) relative to infinity. Multiplication of this
difference by \(702/3\) is nonzero, excluding divisibility by three.
VF1 now gives exactly one direction on \(C_1\). Its value at
positive infinity is \(1/36\) modulo cubes in the parameter \(1/u\).
This is a noncube, so VF1 excludes a \(\chi\)-line there and gives
condition 2 for the next pair. It also excludes divisibility of
\(\delta_\infty\) on \(C_1\). Thus the second kernel has dimension
exactly one and VF1 gives rank two on \(C_2\).

The leading coefficients upstairs at the last two branch values are
\[
\begin{array}{c|cc}
     & v=0 & v=\infty\\ \hline
 h   & 3/4 & c^{12}/36\\
 l   & 1/(2c)& -c^5/6 .
\end{array}                                                       \tag{2}
\]
The first row has equal nonzero cube classes. The ratio of the two
entries in the second row is \(-3/c^6\), a noncube. Both evaluations
together are injective on the two-dimensional space. This proves the
last assertion by VF1. \(\square\)

## The local loss at every scale

**Theorem VF3 (scale classification).**

On \(C_0,C_1\) the loss is
zero. For \(C_2(c)\) put \(i=v_2(c), j=v_3(c)\) modulo three.
If any \(p>3\) has \(3\nmid v_p(c)\), the loss is one for
\((i,j)=(0,1)\) and two otherwise. If there is no such prime,
\(c=2^i3^j\) modulo rational cubes, and the loss is

| \(i\) modulo three | \(j=0\) | \(j=1\) | \(j=2\) |
|---|---:|---:|---:|
| 0 | 1 | 1 | 2 |
| 1 | 2 | 1 | 1 |
| 2 | 1 | 1 | 1 |

*Proof.* Use the rows of [R2](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point)
for \(h,l\). Write \(s\) for the line of \((1,s)\), and \(\infty\)
for the vertical line. Either choice of sign of \(y\) gives the same
line. A nonsplit local fibre gives a zero row.

At two, \(G(u^3)\) always splits away from the exceptional values.
For negative valuation of \(u\), divide by \(u^{24}\) to get a unit
congruent to 1 modulo eight. Direct reduction gives \(G\equiv1\bmod8\)
for odd \(u\) and \(G/64\equiv1\bmod8\) for even integral \(u\).
The possible rows are exactly
\[
           2-i,\qquad\text{also }\infty\text{ if }i=0.            \tag{3}
\]
Indeed, when \(v_2(u)<0\) the valuations of the ratios on the
positive branch are \(12v_2(u)-2,\ 5v_2(u)-1\), by (1)
and the leading units after division by \(u^{12}\).
For odd units take \(y\equiv1\bmod4\). Both \(H,L\) are
\(1\bmod4\), so using the squared numerators divided by the norms
gives \(-2,-1-v_2(u-1)\). For even integral \(u\ne0\) the two values
\(H/8,L/8\) are \(-1,1\bmod4\) respectively. Taking \(y/8\equiv1\bmod4\)
gives valuations \(3,1-3v_2(u)\). This last case requires \(i=0\)
and is attained then since every two-adic unit is a cube
(by Hensel at 1). The negative-valuation case is always available.
In particular **no zero row is possible at two**.

At \(p>3\), if \(3\mid v_p(c)\) the large-\(v\) limit in (2)
gives a zero row. Otherwise \(v_p(u-1)\ne0\), so either \(u\)
is large or \(u\) is close to 1. Both regions split by the leading
square or \(G(1)=81\). The first valuation is zero modulo three
and the second is \(5v_p(c)\) or \(-v_p(c)\) modulo three, up to
a common sign, by (1). In the latter calculation \(H(1)\pm9\)
have no prime factors above three. Thus the vertical line is forced.
If \(i=0\), the vertical line at two **can** agree with this line,
so one must still check the prime three.

At three, \(j=1\) allows a nonsplit fibre. Choose \(u=1+3d\) with
\(d\equiv1\bmod3\) by choosing the valuation and sign of \(v\).
Then \(G(u^3)/81\equiv1+4d+4d^2-3d^4\equiv6\bmod9\).
If \(j=0,2\), the possible lines are respectively
\[
                        \{0,2\},\qquad \{0,1\}.                 \tag{4}
\]
For \(v_3(u)<0\) the leading calculation gives \((1,2j-1)\)
modulo three. If \(v_3(u-1)>0\) it is at least two. Here
\(G/81\equiv1\bmod3,\ H/9\equiv-1,\ L/9\equiv1\bmod3\).
Choosing \(y/9\equiv1\bmod3\), the valuations of the two norms
are \(5,4+v_3(u-1)\), giving row \((1,-j)\).
These two cases are always attained. The remaining case requires
\(j=0\). When \(3\mid u\) the two ratios have valuations
\(-2,-1-3v_3(u)\) with \(y\equiv8\bmod3\). When \(u\equiv-1\bmod3\)
one has \(G/9\equiv1,\ H/3\equiv L/3\equiv1\bmod3\). The norm
valuations are \(3,2+3v_3(u^4+2)\), giving slope zero. This proves
(4). On \(C_1\) the first coordinate alone can vanish at two by
taking even \(u\), at three by taking \(u=4\), and elsewhere near
infinity.

By (3) the minimum rank is at least one. With an additional forced
vertical row it is one exactly when two allows that line and three
allows a zero row. With no additional forced row, intersection of
(3) with (4), or the zero choice at three, gives the table.
For \(c=3\ell\), \(\ell>3\) prime, one can retain precisely the
first direction by using vertical rows at two and \(\ell\), and
zero rows elsewhere. For \(c=3\) one may instead take the line
of \((1,2)\) at two and zero elsewhere, retaining the product \(hl\).
The old class and this product cannot both survive on the same
quadratic fibre. \(\square\)

## Why the construction stops

**Corollary VF4 (third-step obstruction).**

At every scale no single
split fibre on \(C_2(c)\) has difference divisible by three. The two
fibres over \(v=0,\infty\) together have injective boundary map.
Outside finitely many \(c\) modulo rational cubes, no next cubic step
branched at two rational values gives a new deck-fixed rational
direction. If both fibres split, there is then no gain in the full
rational three-rank either.

*Proof.* The nonzero row at two applies to every rational split fibre,
including exceptional parameter values by continuity. Indeed the
functions have orders divisible by three, so after dividing by a local
parameter to the corresponding order, the unit values are continuous
and nonzero near the point. Thus some evaluation on the difference
is a noncube, excluding divisibility by VF1. On \(0,\infty\)
the **columns** of (2) are independent under evaluation. A relation
with coefficients \(a,b\) first requires \(a+b=0\bmod3\) from \(h\),
then \(a=0\bmod3\) from \(l\).

By [Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf#page=17),
the fixed genus-eleven curve \(C_1\) has finitely many rational points.
Each finite rational \(u\ne1\) among them can lift rationally for just
one class \(c=(u-1)\bmod\mathbb Q^{\times3}\). Away from these classes
the only split fibres upstairs are at zero and infinity. Apply VF1
and its one-fibre observation. For the split pair (2) and the absence
of a \(\chi\)-line give the stronger full-rank assertion. \(\square\)

The exceptional set here is ineffective. The point \(u=0\) itself
can only lift at the cube class of \(-1\). Even then its difference
cannot combine with either retained endpoint to give a relation,
by pushforward to \(C_0\). There the difference over zero is nondivisible
by the test at 7, and both differences at \(1,\infty\) are divisible,
by (1) for infinity and by pushing the second relation from \(C_1\)
downstairs. No assertion about all rational points on \(C_1\) is used.

## A restriction on longer towers

**Theorem VF5 (persistent rational fibres).**

Start with a smooth
hyperelliptic double cover of genus at least two over \(\mathbb Q\).
At each step branch the cubic map of parameter lines at two distinct
rational values, each carrying a rational point of the double cover.
Allow split and rational Weierstrass fibres and arbitrary rational
nonzero scales. In an infinite such tower, eventually at most four
parameter values carry rational points. If four persist, they are
eventually projectively equivalent over \(\mathbb Q\) to
\(\{0,\infty,1,-1\}\), and every further branch pair separates the
other two harmonically (cross ratio \(-1\)).

*Proof.* Rational points inject into the preceding level. Cubing
is injective on the rational line and normalization gives a
unique point with unchanged residue field over each ramified point
(the orders are prime to three). Off the ramification the base
change is étale. Split and Weierstrass types persist for values
which lift. Finiteness at level zero by Faltings shows that after
some level we have a fixed number of labelled values in bijection
at every step. Both chosen endpoints then belong to these labels.

For four distinct labels write their cross ratio as \(r\). Set
\[
           d_3(r)=\max\{|v_3(r)|,|v_3(1-r)|\}.
\]
It is unchanged by permuting the labels by the ultrametric inequality
(or check \(r\mapsto1-r,1/r\)). Under any step it is nondecreasing
from upstairs to downstairs. Here is a verification for arbitrary
quadruples, including those omitting one or both endpoints.
Use coordinates in which the map is cubing. For each of the three
matchings of four points take the valuation of the product of its
two determinants in homogeneous coordinates. The range of the three
sums is \(d_3(r)\), since the minimum occurs at least twice and
the cross ratios are ratios of these products up to sign.

Normalize each rational point to primitive coordinates at three.
The determinant valuation for a pair is the number of positive
integers \(k\) for which the two points agree modulo \(3^k\).
Each congruence partition contributes to the range only when it
separates two labels from the other two (one pair and two singletons,
or two pairs). It then contributes one or two to the same distinguished
matching, since the partitions refine. Equivalently, each proper
congruence class containing exactly two labels contributes one.
For cubing, every such class persists at some depth, with its
multiplicity. To see this directly, work on the integral chart
or, for the residue class of infinity, the reciprocal chart.
For two integral points with valuations \(a,b\), where \(v_3(0)=+\infty\),
\[
 v_3(x^3-y^3)=
 \begin{cases}
  3\min(a,b),&a\ne b,\\
  3a,&a=b,\ v_3(x-y)=a,\\
  v_3(x-y)+2a+1,&a=b,\ v_3(x-y)>a .
 \end{cases}
\]
The last formula follows by expanding the difference of the cubes
of two congruent units. For fixed \(x\) this is a strictly increasing
integer function of \(v_3(x-y)\), with jumps at least one. Opposite
unit residues stay distinct and infinity stays in its own chart.
Thus each depth at which precisely one other label agrees with \(x\)
gives at least as many depths after cubing. Counting over labels
and dividing by two proves monotonicity.

The finitely many nonnegative integers \(d_3\) therefore stabilize
as one goes up. For any quartet containing the two endpoints, normalize
them to \(0,\infty\), and let \(r\) be the ratio of the two remaining
upstairs values. The corresponding downstairs ratio is \(r^3\).
If \(v_3(r)\ne0\) the range triples, and if \(r\equiv1\bmod3\)
it increases by one. Thus \(r\equiv-1\bmod3\) is necessary.
There cannot be three other values, since their pairwise ratios
cannot all be \(-1\bmod3\).

For four labels put \(B(r)=\max(|a|,|b|,|a-b|)\) for \(r=a/b\)
in lowest terms. This also ignores ordering. If \(B\ge3\), then
\(B(r^3)\ge(B/2)^3>B\). The minimum \(B=2\) occurs only for
\(-1,2,1/2\), and only \(-1\) retains this height under cubing.
The positive integer heights must stabilize, proving the assertion.
\(\square\)

For comparison, [Xarles, Theorem 3.3](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.845.pdf#page=8)
identifies persistent bounded-degree points for iteration of a fixed
rational map. Here the branch choices and maps may vary. VF5 concerns
rational fibres, and gives no bound by itself on the Jacobian rank.

## Next construction and evidence

Keeping a rational Weierstrass point forces zero loss by R3. In the
simplest moving case retain this point and two split fibres, normalized
to \(\infty,0,1\). With infinity fixed as one branch, the two steps
preserving these labels have maps \(z^3\) and \(1-(1-z)^3\) after
normalization. A split label used infinitely often for a deck-fixed
gain with the Weierstrass point must have difference divisible by
three at **every** earlier level where it persists, by pushforward.
All earlier evaluations on it must therefore be cubes. These necessary
conditions give a smaller search problem. Neither VF4 nor VF5 settles
whether such a tower can gain at every step. More general rational
maps, nonsplit endpoints and non-fixed torsion permit other mechanisms.

Run from the root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_varying_cubic_fibres.py
~~~

The [checker](verify_varying_cubic_fibres.py) verifies the polynomial
identities, the small reductions at 5 and 7, local residue calculations
and the line intersections. The unrestricted arguments, including
the use of the evaluations and the varying-branch restriction, are
written proofs. Independent review remains open.
