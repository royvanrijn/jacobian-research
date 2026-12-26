# Five cubic classes on the Levin–Yan–Wiljanen degree-ten curve

The four ratios in [LY2](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md#a-uniform-local-slice)
are independent and locally cubic at three. A fifth direction is already
available on a **fixed-denominator progression**. Keep the valuation of
the common leading term divisible by three at every pole of the parameter,
make its unit part a cube at three and a noncube at seven. The last
condition separates the fifth class from all four ratios.

LY10–LY11 give the fixed-denominator bound \(\gg X^{1/10}/\log X\).
With [variable cube denominators](#variable-cube-denominators), the
bound becomes \(\gg X^{2/15}\). The [joint radical estimate](#joint-radicals-of-a-fixed-binary-form)
bounds the multiplicity on the fixed twists and puts collisions on a
proper closed subset. This also gives a [box asymptotic](#collisions-in-the-parameter-box).
At unrestricted height, [the upper bound (8)](#an-obstruction-at-all-heights)
limits what virtuality of the fifth function alone can achieve.

The model and functions are those of
[Levin–Yan–Wiljanen, Theorem 9, pp. 12–14](sources/levin-yan-wiljanen-large-three-rank.pdf).
Their degree-ten Jacobian has the four ratio markings. The fifth
function below is used only after arithmetic specialization. The
argument gives no fifth rational three-torsion point on that Jacobian.

## The progression and the fifth direction

**Theorem LY9.** On a fixed arithmetic progression of degree-ten LY2
parameters, every quadratic fibre has real ordinary class three-rank at
least four and imaginary mirror class three-rank at least five. The
mirror admits an everywhere unramified elementary abelian extension of
degree \(3^5\) split above three.

Use \(y^2=f(t)\), \(a=11285328049647162\), and the five polynomials
\(y_i\) of [LY1](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md).
Write \(\gamma_i=y-y_i(t)\) and \(\alpha_i=\gamma_i/\gamma_5\)
for \(1\le i\le4\), with \(\gamma_5=y-y_5(t)\). The precise inputs
are the squarefree positive decic \(f\) with leading coefficient
\(a^2\), the common leading term \(at^5\) of the \(y_i\), and the
identities \(y_i^2-f=x_i^3\) in LY1. Each norm is a nonzero cube on
a quadratic fibre.

Let \(S\), \(k_p\), and \(q,t_q\) be as in LY2 (3)–(5). Set
\[
 c=-2a,\qquad B=S\cup\{7\},\qquad
 b=\prod_{p\in B}p^{v_p(c)+1},\qquad t=c n/b^3.
\]
Choose positive integers \(n\) satisfying
\[
 \begin{split}
 n&\equiv 1\pmod 9,\qquad n\equiv2\pmod 7,\\
 n&\equiv 1\pmod p\quad(p\in B\setminus\{3,7\}),\\
 n&\equiv t_q b^3/c\pmod q\quad(q=73,79,97,103).
 \end{split}
 \tag{1}
\]
The four primes \(q\) are outside \(B\) by LY2, so (1) is one nonempty
progression by the Chinese remainder theorem. In particular \(n\) is
a unit throughout \(B\). For \(p\in B\) put \(e=v_p(c)\). Then
\[
 v_p(t)=-2e-3,\qquad c t^5=(c^2/b^5)^3 n^5 .
 \tag{2}
\]
Thus all the actual LY2 conditions (5) hold. They are conditions on
\(t\) itself. The sufficient coordinate representatives (8) used to
count a different subset in LY3 are unnecessary.

By LY2 the four ratios are independent virtual units. For every
\(p\in B\) the field splits and each ratio is a cube on both branches.
Here is the local calculation including the extra prime seven.
At \(z=1/t\) let \(y^*=z^5y\) and \(y_i^*=z^5y_i(1/z)\).
Use the branch \(y^*=-av\) with \(v\) near one. As in LY2 (7),
\(v_p(v-1)\ge v_p(z)-2v_p(a)-v_p(2)\), also at two since there
\(v_p(z)-2v_p(a)\ge5\). Hence for each \(i\)
\[
 \frac{\gamma_i}{c t^5}
   =\frac{y^*-y_i^*}{c}
   =1+\frac{a(1-v)-(y_i^*-a)}{c}
   \in 1+p^3\mathbb Z_p .
 \tag{3}
\]
Indeed the error has valuation at least \(v_p(z)-2e=3\). It follows
that the quotient in (3) is a cube, and all ratios are cubes.
The norm identities give the inverse classes on the other branch.

Equations (2)–(3) give \(\gamma_5\) valuations divisible by three on
both branches over \(B\). At every other prime \(t\) is integral.
If \(f(t)\) is a unit, at least one of \(y-y_5,y+y_5\) is a unit
above that prime, and the product is \(-x_5^3\). Otherwise \(y_5(t)\)
is a unit, since simultaneous vanishing of \(y_5\) and \(f\) modulo
the prime forces \(x_5=0\) and then \(f'=0\) there, contradicting
good discriminant. This is the integral case of LY2 and proves
virtuality everywhere.

At three, \(n^5\equiv1\bmod9\), so \(\gamma_5\) is a cube in both
completions. At seven, its class on the chosen branch is that of
\(2^5\equiv4\bmod7\), a noncube since the nonzero cubes are \(1,-1\).
Here one first removes the rational cube in (2). In any relation
among the four ratios and \(\gamma_5\), localization at seven thus
kills the exponent of \(\gamma_5\) modulo three. LY2 kills the
remaining four exponents. This gives five independent virtual classes,
all cubes above three. Also \(t/c=n/b^3\) is not a rational cube, so
these parameters are outside the cubic parametrization of LY4.

The virtual-unit exact sequence in [MO7](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#the-real-unit-line-is-the-remaining-arithmetic-loss)
loses at most one dimension to real units. This gives real rank at
least four without deciding whether the original ratio space meets
the unit line. For clarity, write \(K=\mathbb Q(\sqrt D)\) for the real
field of fundamental discriminant \(D\), \(k=\mathbb Q(\sqrt{-3D})\).
The five classes stay independent over \(M=K(\zeta_3)\) by the norm
of the quadratic extension. Adjoining their cube roots gives a
\(C_3^5\)-extension of \(M\), unramified away from three by virtuality
and split above three by (3). As in LY2, the involution of \(M/k\)
inverts both the marked classes and the roots of unity, so acts
trivially on the radical group. The resulting central extension
has an involutory lift, since squaring is bijective on the kernel.
Its fixed field is a \(C_3^5\)-extension of \(k\). Ramification
indices, and local degrees above three, divide both two and \(3^5\).
Unramified class field theory proves the mirror assertion.

## Counting distinct fields and cutting the towers

**Corollary LY10.** There are \(\gg X^{1/10}/\log X\) distinct LY9
pairs with \(D\le X\) and \(|\operatorname{disc} k|\le3X\).

Write the progression as \(n=n_0+Lj\), \(L>0\). Then
\[
              P(j)=b^{30} f\big(c(n_0+Lj)/b^3\big)
\]
is an integral squarefree polynomial of degree ten. Here squarefree
means without repeated polynomial factors over \(\mathbb Q\). Its
values are positive and represent the required squareclasses.
By [Chebotarev, Fact 2.1 and Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf)
applied to the identity class in the splitting field, together with
the prime number theorem, \(\gg H/\log H\) primes in \([H,2H]\)
give simple roots modulo the prime. Exclude the finitely many bad
primes, including those dividing the leading coefficient or discriminant.

For each such prime \(p\), take a root \(0\le j_0<p\). At least one of
\(j_0,j_0+p\) gives \(v_p(P(j))=1\), by the first-order Taylor
identity modulo \(p^2\). Thus the field is quadratic and \(p\mid D\).
We have \(j<4H\) and \(D\le4P(j)\ll H^{10}\). The same discriminant
can occur for at most ten primes so chosen once \(H\) is large,
since eleven distinct primes at least \(H\) would give \(D\ge H^{11}\).
Take \(H\) a sufficiently small fixed multiple of \(X^{1/10}\).
Two and three split in \(K\), so \(D\equiv1\bmod8\), \(3\nmid D\),
and \(\operatorname{disc} k=-3D\). This proves the count for the pairs
and for either projection, after constant rescaling.

**Corollary LY11.** On the same pairs the imaginary field admits
an infinite everywhere unramified pro-\(3\) extension, Galois over
\(\mathbb Q\), with full three-primary class group as abelianization
and complete splitting above \(2,3,5,11\). In particular the count
of such imaginary fields of absolute discriminant at most \(X\) is
\(\gg X^{1/10}/\log X\).

Indeed \(2,3,5,11\) all lie in \(S\) as in LY4. In the mirror the
primes \(2,5,11\) are inert and three ramifies. As in LY6 the four
prime classes have trivial three-primary part. Apply
[MP6](MIXED_THREE_POWER_CLASS_GROUPS_FROM_TWO_PRIME_FIBRES.md#infinite-towers-with-prescribed-moving-prime-decomposition)
to these conjugation-stable cuts. With \(d\ge5\) the mirror three-rank,
\(1-ds+ds^3+4s^2=(205-42d)/125<0\) at \(s=2/5\). Rescale LY10 by three.

## What remains open

[Levin–Yan–Wiljanen, Theorem 1](sources/levin-yan-wiljanen-large-three-rank.pdf)
and [Kulkarni–Levin, Theorem 1.5](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf)
give separate real rank-four and imaginary rank-five counts with
exponents \(1/30\) and \(1/15\), respectively. LY10 improves on those
displayed bounds for these ranks. This comparison carries no claim
of priority or independent review.

The degree-ten LY2 infinitude question is answered. Does real rank
at least four with mirror rank at least four hold on
\(\gg X^{1/5}/(\log X)^2\) distinct LY2 fields, the scale of LY3?
Requiring cube valuations at moving denominator primes restricts
the present method.

**Proposition LY12.** At most \(O(H^{4/3})\) reduced fractions
of height at most \(H\) can give a quadratic LY2 field with
\(\gamma_5\) virtual. Indeed, at any prime outside \(S\) dividing
the reduced denominator, \(v_p(t)<0\) and \(2a\) is a unit. The
reciprocal equation splits and \(y^*-y_5^*\equiv-2a\bmod p\)
on the negative branch. Hence \(3\mid5v_p(t)\). The reduced
denominator is therefore a cube times a cube-free number supported
on \(S\), with at most \(3^{|S|}\) choices of the latter. There are
\(O(H^{1/3})\) possible denominators and \(O(H)\) numerators.
This bounds the size of the usual parameter box only. It gives no
upper bound on the number of fields of discriminant below \(X\)
represented using parameters of unrestricted height.

## Variable cube denominators

Let \(M\) be the product of the pairwise coprime moduli in (1),
using \(9\) at three. Write \(n_0\) for the least positive solution.
For \(H\ge 2\), \(V=\lfloor H^{1/3}\rfloor\), take the box
\[
 1\le n\le H,\quad 1\le v\le V,\quad n\equiv n_0\pmod M,\quad
 v\equiv1\pmod M,\quad (n,v)=1,\qquad t=\frac{cn}{(bv)^3}.
 \tag{4}
\]

**Proposition LY13.** Every pair in (4) gives a real quadratic field
with the ranks and extensions of LY9 and LY11. The number of distinct
parameters is
\[
 N(H)=\kappa H^{4/3}+O_M(H\log H),\qquad
 \kappa=M^{-2}\prod_{p\nmid M}(1-p^{-2})>0.                 \tag{5}
\]
Their real fundamental discriminants satisfy \(D\ll H^{10}\).

Indeed \(v\) is a unit at every \(p\in B\) and the four LY2 character
tests are unchanged. Now
\[
 v_p(t)=-2v_p(c)-3\quad(p\in B),\qquad
 ct^5=\left(\frac{c^2}{(bv)^5}\right)^3 n^5 .
\]
Thus (3) still applies. At every \(p\in B\) the negative branch
gives \(v_p(\gamma_i)=v_p(ct^5)=-9v_p(c)-15\) for each \(i\).
The functions are cubes at three and have the nontrivial class of
\(2^5\equiv4\bmod 7\) at seven. The cube norms
give the inverse classes on the opposite branches whenever nonzero.

For a new \(p\mid v\), we have \(p\nmid 6a\operatorname{disc}(f)\)
and \(v_p(t)=-3v_p(v)\). In the reciprocal equation the roots
\(\pm a\bmod p\) are simple. On the negative branch
\(t^{-5}\gamma_i\equiv-2a\bmod p\), a unit, so
\(v_p(\gamma_i)=5v_p(t)\in3\mathbb Z\). Again use the cube norms
on the other branch. Elsewhere \(t\) is integral and the good-prime
argument of LY9 applies.

In fact the square case is impossible. By (4), \(t\equiv4\bmod73\)
and
\[
 x_5(4)\equiv22(23+68\cdot4+56\cdot4^2+29\cdot4^3)\equiv20\bmod73.
\]
Thus neither value of \(\gamma_5\) vanishes. If \(f(t)\) were a rational
square, choose the sign of \(y\) on the negative branch at seven. The local
argument applies to the two rational values separately, since their
product is \(x_5(t)^3\). All finite valuations of the chosen value
are multiples of three, making it a rational cube, a contradiction
at seven.

We can now apply LY2. The test at seven separates \(\gamma_5\) from
the four ratios. LY9's unit and Kummer arguments give ranks at least
four and five. Splitting at \(2,3,5,11\) in the real field gives
mirror discriminant \(-3D\), inert primes \(2,5,11\) and ramified
three. The inert prime ideals are principal and the ramified class
has order dividing two. Thus the same four cuts as in LY11 work
(the polynomial at \(2/5\) is at most \(-1/25\)). The infinite
unramified pro-\(3\) extension is Galois over \(\mathbb Q\), retains
the full three-primary class group as abelianization and splits all
four primes completely.

The fractions \(n/v^3\) are reduced with positive denominator.
Hence the pairs give distinct \(t\). Möbius inversion counts them as
\[
 \sum_{\substack{e\le V\\(e,M)=1}}\mu(e)
 \left(\frac H{Me}+O(1)\right)\left(\frac V{Me}+O(1)\right).
\]
Only such \(e\) can divide \(v\), and each imposes one residue
modulo \(Me\) on each coordinate. The errors total \(O_M(H\log H)\).
Extending the main sum and removing the floor each cost \(O_M(H)\).
Finally for \(f(T)=\sum f_iT^i\),
\[
 0<W=(bv)^{30} f(t)=\sum_{i=0}^{10} f_i(cn)^i(bv)^{3(10-i)}
 \ll_{f,b,c} H^{10}.                                      \tag{6}
\]
This is a positive integer in the desired squareclass, since \(30\)
is even. Each term satisfies the bound by \(v^3\le H\), and \(D\le4W\).

## Joint radicals of a fixed binary form

Let \(F\in\mathbb Z[X,Y]\) be a fixed squarefree binary form of degree
\(r\ge 3\). Use \(t=x/y\in\mathbb Q\) in lowest terms with \(y>0\),
\(H(t)=\max(|x|,y)\), and \(F_t=F(x,y)\ne0\).

**Joint estimate.** For fixed \(m\ge1\) and \(\epsilon>0\), off the
zero set of a fixed nonzero polynomial in \(t_1,\ldots,t_m\),
\[
 \left(\prod_i H(t_i)\right)^{r-2-\epsilon}
     \ll_{F,m,\epsilon} \operatorname{rad}\left|\prod_i F_{t_i}\right|.
 \tag{7}
\]
For \(m=1\) the finite exceptional set can be absorbed in the constant.
This case is [Granville, Proposition 1](sources/granville-quadratic-twists-hyperelliptic.pdf#page=6)
under ordinary rational \(abc\). We give the joint argument since the
same prime must be counted only once across coordinates.

Use the [joint radical estimate](ERDOS_943_RADICAL_AMPLIFICATION.md#a-grid-with-a-shared-prime-support)
for \(m\) rational coordinates away from \(0,1,\infty\), as in
[OpenAI, JointRadicalBound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/JointRadical.lean)
and its [proof](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean).
Over \(\mathbb Q\) the field cost is constant. Exponentiating gives
a lower bound with exponent \(1-\rho\) on the product of heights for
the product of the distinct primes of contact with the three marks.
For \(m=1\), ordinary \(abc\) alone gives this by sorting the absolute
values of numerator, denominator and difference into a primitive sum,
with \(\rho\) arbitrarily small.

Following the fixed-map idea in [Granville, p. 2](sources/granville-quadratic-twists-hyperelliptic.pdf#page=2),
choose a nonconstant polynomial \(\beta\in\mathbb Q[T]\) sending the
zeros of \(F\) and all its own critical points into the three marks.
Here is a construction. Track the finite roots together with the finite
critical values of the composition so far, starting with the identity.
If a nonrational orbit has size \(k\), postcompose with its minimal
polynomial. The orbit maps to zero, rational entries stay rational
and at most \(k-1\) new critical values enter. Thus the number of
nonrational entries strictly decreases. Once all are rational, map
the set affinely into \([0,1]\) and include the endpoints. For an
interior entry \(a=p/(p+q)\) with \(p,q>0\) integral, postcompose with
\[
           \frac{T^p(1-T)^q}{a^p(1-a)^q}.
\]
It maps the interval into itself, sends the endpoints to zero and
\(a\) to one, and has no finite critical values outside the endpoints
by differentiation. The interior count decreases. The chain rule
justifies tracking critical values at each step. Infinity stays fixed.

Put \(e=\deg\beta\). The reduced inverse image of the marks has
\(e+2\) geometric points. Indeed \(\beta(\beta-1)\) has degree \(2e\)
and total excess multiplicity \(e-1\) by the derivative, and infinity
adds one. Hence its reduced homogeneous support including infinity
is cut out by \(FG\) with \(G\) integral of degree \(e+2-r\), up to a
constant. For \(\beta(x/y)=A(x,y)/(c_0 y^e)\) in integral homogeneous
coordinates, each factor of \(A Y(A-c_0Y^e)\) as a binary form
divides \(FG\) over \(\mathbb Q\) when taken without multiplicity.
Thus, outside fixed primes, contact implies divisibility of \(F_tG(x,y)\)
even if the coordinates originally had a common divisor.

Also \(H(\beta(t))\asymp_\beta H(t)^e\). Before cancellation this
follows by compactness on \(\max(|x|,|y|)=1\) since \(A(1,0)\ne0\).
At \(p\mid y\), if \(v_p(y)>v_p(A(1,0))\) then \(v_p(A(x,y))=v_p(A(1,0))\).
Otherwise the denominator valuation is bounded by
\(v_p(c_0)+e v_p(A(1,0))\). Primes outside \(y\) cost at most \(v_p(c_0)\),
so the cancelled factor is bounded. Apply the joint estimate for
the three marks to the \(\beta(t_i)\), with \(0<e\rho<\epsilon\).
The factors \(G\) cost at most a constant times
\((\prod_i H(t_i))^{e+2-r}\), proving (7). Substitution into the
exceptional polynomial preserves nonvanishing because the coordinate
maps are dominant. Include the finitely many marked fibres in each
coordinate by multiplying by their equations.

### Collisions and multiplicity

For \(r\ge5\) **one nonzero polynomial** \(P_F(T,U)\) vanishes on
every pair \((t,u)\) for which \(|F_t F_u|\) is square-full, including
the diagonal. Indeed its radical is then at most
\[
        |F_t F_u|^{1/2}\ll_F (H(t)H(u))^{r/2}.
\]
In (7) take \(m=2\) and \(0<\epsilon<r/2-2\). Off the exceptional
set the product of heights is bounded. Add the finitely many remaining
pairs to that zero set by multiplying by linear factors. Degree four
gives no positive gap.

In particular for **any** \(k\ge2\) and any fixed class in
\(\mathbb Q^\times/\mathbb Q^{\times k}\), there are \(O_F(1)\)
such \(t\) with \(F_t\) in the class. In any pair of representatives
the valuations agree modulo \(k\), so their sum cannot equal one.
For any finite subset \(E\) of representatives, \(P_F\) vanishes on
\(E^2\). If \(|E|\) exceeded both partial degrees, interpolation first
in \(T\) and then in \(U\) would give \(P_F=0\). This argument bounds
the full set and needs neither a height cap nor a constant depending
on \(k\).

For a fixed squarefree polynomial \(h\in\mathbb Q[T]\) of degree
at least five, take the least even \(r\ge\deg h\) and use
\(F(X,Y)=Y^r h(X/Y)\) after clearing coefficients by a square.
The possible extra factor \(Y\) is simple. Thus \(F_t\) and \(h(t)\)
have the same squareclass. Each twist \(dZ^2=h(T)\), \(d\ne0\) rational,
has \(O_h(1)\) rational points on its smooth projective model, allowing
two points over each parameter and the fixed branch and infinity
fibres. The constant may depend on the entire polynomial.

### An obstruction at all heights

For the decic, the number of reduced LY2 parameters with \(\gamma_5\)
virtual and real quadratic discriminant \(D\le X\) is
\[
                         O_\epsilon(X^{2/11+\epsilon}).
 \tag{8}
\]
Write \(H=H(t)\) and \(W=y^{10}f(x/y)\). LY12 gives
\(\operatorname{rad}(y)\ll H^{1/3}\). Since \(W\) has squarefree
part at most \(D\), \(\operatorname{rad}(W)\le\sqrt{DW}\).
Apply the one-coordinate bound (7) to the **degree-eleven** form
\(Y^{11}f(X/Y)\), squarefree since \(f\) has degree ten and is separable.
For any small \(\eta>0\),
\[
 H^{9-\eta}\ll_\eta\operatorname{rad}(yW)
       \ll H^{1/3} X^{1/2} H^5 .
\]
Thus \(H\ll_\eta X^{1/(22/3-2\eta)}\). LY12 counts \(O(H^{4/3})\)
fractions up to this height, proving (8) by choosing \(\eta\) small.
Since \(2/11<1/5\), even allowing parameters of arbitrary height
cannot recover the LY3 scale from virtuality of this fifth function.
Real rank four itself does not require that virtuality.

## Counting fields under uniformity

**Alternative input U.** For smooth proper geometrically integral curves of genus
\(g\ge2\) over number fields \(L\), [project 08](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#source-and-verification-scope) bounds the number of
\(L\)-points by a function of \(g+[L:\mathbb Q]\) alone. This is the
mathematical reading of [UniformMordellCount.Statement](sources/alpoge-statements/UniformMordellCount.lean).
Its points are sections over \(L\), and its genus counts differentials
regular in every local ring. On a smooth curve the sheaf of differentials
is locally free, so this intersection in rational differentials is
the space of global regular forms.

**Corollary LY14.** The box (4) gives \(\gg X^{2/15}\)
distinct pairs of LY13 with \(D\le X\) for \(H=\delta X^{1/10}\)
and a sufficiently small fixed \(\delta>0\). Only a uniform bound
over \(\mathbb Q\) for the following genus-four twists is needed.

For a positive squarefree integer \(d\), every parameter of squareclass
\(d\) yields a rational point on the smooth projective model of
\(dY^2=f(T)\). The ten simple roots are precisely the branch points
over the algebraic closure, so the double cover is geometrically
integral of genus four. Distinct \(t\)'s give distinct points.
The [multiplicity bound](#collisions-and-multiplicity) gives \(O(1)\)
occurrences per field. Independently (U) gives the bound with argument five. By (6), choosing
\(\delta\) sufficiently small forces \(D\le X\) throughout the box.
Now (5) gives \(\gg H^{4/3} \gg X^{2/15}\) fields and the mirror
map \(D\mapsto-3D\) is injective. Rescaling \(X\) by three
gives the same order of lower bound with mirror discriminant bounded
in absolute value by \(X\). This removes both logarithms in the
variable-denominator target. The larger real rank-four target after
LY11 remains open.

### The two marked-octic counts

**Corollary MO-U.** In [MO2a and MO4](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md)
the field bounds become \(\gg X^{1/4}\) and \(\gg X^{1/12}\),
respectively. The first counts imaginary fields of class three-rank
at least three with absolute discriminant at most \(X\). The second
counts real fields with \(D\le X\) and distinct mirrors of discriminant
\(-3D\), with ranks at least three and four, respectively, and the
three positive-rank twists of MO3.

Use \(F(t)\) and \(F(3u^3/7)\), clearing constants by squares.
Both polynomials are squarefree by MO1 and \(F(0)\ne0\). For each
local condition of MO2 or MO3 choose a sufficiently close pair of
numerator and denominator residues with at least one a unit, using
the \(u\)-coordinate for MO3. Combine them by CRT modulo a fixed \(m\).
Both slices force odd valuation at five, excluding squares.
Both polynomials are positive near zero, so a fixed rectangle of
positive area inside \((0,1)^2\) can be chosen with its ratios in
that real interval, avoiding the finite exceptional parameters.
In its dilation by \(H\), the same inversion as in (5) gives
\(\asymp H^2\) primitive pairs (the leading constant is the area
times \(m^{-2}\prod_{p\nmid m}(1-p^{-2})\)). The homogeneous values
have size \(O(H^r)\) for \(r=8,24\). The fixed-polynomial bound above
(or U) bounds multiplicity on twists of genus \(3,11\), respectively.
Taking \(H\) a small fixed multiple
of \(X^{1/r}\), allowing for the factor three in MO2a, proves both
claims. This changes only the counting step.

## Collisions in the parameter box

**Theorem LY15.** The number of distinct real quadratic fields
represented by (4), equivalently the number of pairs of LY13, is
\[
             \kappa H^{4/3}+O_{f,M,b,c}(H\log H).
\]
This counts the image of the specified box. It implies the lower
bound of LY14 without U, but gives no asymptotic for all discriminants
through \(X\).

We adapt [Granville, Theorem 3 and the proof of Theorem 4(ii), pp. 11–12](sources/granville-quadratic-twists-hyperelliptic.pdf#page=11).
Theorem 3 concerns twists with multiple automorphism orbits.
Theorem 4(ii) additionally assumes Conjecture 1(ii) to count such
twists by size. Here we count ordered pairs directly, since both
projection heights are already \(O(H)\) by (4).

**The surface.** Distinct \(t,u\) with the same squareclass give
a rational point on the displayed surface, away from branch and
infinity. The double cover of \(\mathbb P^1\times\mathbb P^1\)
defined using \(\mathcal O(5,5)\) is geometrically integral (the
branch has simple components). Its branch comprises ten vertical
and ten horizontal lines. Blowing up their crossings and taking the
double cover branched on the disjoint strict transforms resolves
the ordinary double points. The canonical divisor of the blown-up
base gains each exceptional divisor once, while half the branch
divisor loses it once. By the double-cover canonical formula the
resolution has canonical bundle pulled back from
\(\mathcal O(-2,-2)\otimes\mathcal O(5,5)=\mathcal O(3,3)\).
This is big, with at least \((3m+1)^2\) sections in degree \(m\).

The rational points of this resolution lie in a proper closed subset
(BL). Indeed on the finite chart off the branch divisor their
projections satisfy \(P_F(t,u)=0\) by [the collision estimate](#collisions-and-multiplicity)
with \(F=Y^{10}f(X/Y)\). The projection is dominant, so this cuts out
a proper closed subset there. Take its closure and add the complement
of the chart. The resolution is irreducible, so this union remains proper.

An independent proof uses [project 05](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#source-and-verification-scope) on this surface over \(\mathbb Q\).
In the first conjunct of [BombieriLangConjecture.BombieriLangBound](sources/alpoge-statements/BombieriLangConjecture.lean)
take a projective embedding, dimension two and both fields \(\mathbb Q\).
The sections from \(1,t,u\) on the standard chart give regular top
forms with algebraically independent ratios \(t,u\). Regularity
persists in every indicated valuation ring since it has a centre
by properness and contains the corresponding local ring. This gives
the required divisorial condition. The conclusion supplies a homogeneous
equation outside the defining ideal vanishing on all rational points.
Alternatively [OpenAI, Theorem C(i)](sources/openai-vojta-2026-12-11.pdf#page=4)
with empty boundary and both fields \(\mathbb Q\) would give finiteness
off a proper closed subset. The argument below needs only BL.

**The exceptional curves.** The closure in BL has finitely many
components. Restrict to finite coordinates with \(z\ne0\) and \(t\ne u\).
A geometric component not defined over \(\mathbb Q\) contributes only
points in its intersection with a distinct conjugate. Discard these
and the finitely many isolated and singular points, then normalize
the remaining curves over \(\mathbb Q\). A constant projection with
rational points fixes, say, \(t=t_0\in\mathbb Q\), leaving the genus-four
twist \(z^2=f(t_0)f(u)\). This and all components of genus at least
two contribute finitely many points by
[Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf#page=17).

For a genus-one component with a rational point, fix an elliptic
model of rank \(r\). Its Weierstrass abscissa is algebraic over
\(\mathbb Q(t)\) for a nonconstant projection \(t\). Clear denominators
in a fixed polynomial relation and specialize at height \(O(H)\).
Outside finitely many fibres the resulting nonzero polynomial has
integer coefficients \(H^{O(1)}\), so any rational root has height
\(H^{O(1)}\). The canonical height is therefore \(O(\log H)\).
The Mordell–Weil lattice gives \(O((1+\log H)^{r/2})\) points, including
the finite torsion factor. See [Milne, Chapter IV, §§4 and 6](sources/milne-elliptic-curves-2006.pdf),
in particular Theorems 4.7 and 6.1.

A genus-zero component with rational points has parameter \(s\)
over \(\mathbb Q\). If a projection has degree \(e\ge2\), its
logarithmic height is \(e h(s)+O(1)\) by Milne, IV, Proposition 4.1.
Counting primitive representatives of height \(O(H^{1/e})\) gives
\(O(H^{2/e})=O(H)\) points. If both degrees are one then \(u=A(t)\)
for \(A\in\mathrm{PGL}_2(\mathbb Q)\). Since \(f(t)f(A(t))\) is a square
in \(\mathbb Q(t)\), the two factors have identical odd-order support.
The pole at infinity has even order ten, so \(A\) permutes the ten
roots. We show next that this forces the discarded diagonal.

**Branch symmetry certificate.** At 73 the leading coefficient and
discriminant of \(f\) reduce to \(67,55\). In ascending order the
coefficients are
\[
 (44,62,56,39,32,61,62,39,21,13,67).
\]
The only root in \(\mathbb F_{73}\) is \(26\). Over a local splitting
field all ten roots are integral and have distinct reductions.
Scale a matrix for \(A\) to be integral over \(\mathbb Z_{73}\)
with at least one unit entry. Rank one on reduction would send
at least nine roots (all except a possible kernel point) to the
same point, contradicting distinctness. Reduction therefore gives
an element of \(\mathrm{PGL}_2(\mathbb F_{73})\). It determines the
original root permutation, hence \(A\) since three images suffice.

Set \(t=26+1/x\). Divide \(x^{10}f(26+1/x)\) by its leading coefficient
\(f'(26)\) and put \(x=w+41\). The result modulo 73 is
\[
 w^9+23w^7+64w^6+69w^5+11w^4+59w^3+5w^2+20w+67.
\]
The rational branch point is now infinity, so a reduced symmetry
is affine. It fixes the mean of the nine finite roots, namely zero.
For the displayed monic polynomial \(G\), a scaling must satisfy
\(G(\lambda w)=\lambda^9G(w)\). Comparing degrees seven and six
gives \(\lambda^2=\lambda^3=1\), hence \(\lambda=1\).

Consequently there are \(O(H)\) off-diagonal ordered pairs even
among all finite parameters of height \(\le H\) with the same nonzero
squareclass within each pair. The parameters of (4) have height \(O(H)\).
A class represented \(j\) times costs \(j-1\le j(j-1)\) repetitions.
LY13 excludes squares, so subtracting the repetitions from (5)
proves LY15.

## Other discriminant and tower counts

For the original [LY3 and LY5](LEVIN_YAN_WILJANEN_DEGREE_TEN_MIRROR_SLICE.md#the-degree-ten-count)
slices, the counts of distinct pairs with \(D\le X\) are respectively
\(\gg X^{1/5}\) and \(\gg X^{1/15}\), with the original rank thresholds
\((3,4)\) and \((4,5)\). Indeed the same primitive rectangle count as
in MO-U gives \(\asymp H^2\) parameters in the fixed congruences, since
each local parameter can be represented with one coordinate a unit.
Both \(f(t)\) and \(f(cu^3)\) are positive and separable, the latter
because \(f(0)\ne0\). The squareclass of one costs only \(O(1)\)
parameters by the same uniform bound. Alternatively, apply (U) in genera \(4,14\), since the respective degrees are \(10,30\) and their roots are simple. Take \(H\) a small multiple of
\(X^{1/10}\) and \(X^{1/30}\), respectively. LY6 then gives the same
two lower bounds for the corresponding imaginary towers split above
\(2,3\) and \(2,3,5,11\), rescaling \(X\) by three. LY14 already gives
the larger count of four-prime towers on the variable-denominator slice.

Likewise MO4 gives \(\gg Z^{1/24}\) conductor triples with largest
entry at most \(Z\), by taking \(D\le\sqrt{Z/252}\) in MO-U. Each
triple determines \(D\). By [MO4a](QUADRATIC_MIRROR_CLASS_RANK_FOUR_FROM_MARKED_OCTIC.md#infinite-mirror-towers-split-above-three-and-five)
the mirrors on this same MO3 slice carry the stated infinite towers
split above three and five, so there are \(\gg X^{1/12}\) such fields
of absolute discriminant at most \(X\). The tower arguments use
the same class ranks and prime classes as before.

## Exact inputs and limits

Run from the repository root with Python 3.12 and SymPy 1.14.0, and
SageMath 10.9 for the marked octic.

~~~sh
.venv/bin/python research/arithmetic/verify_lyw_degree_ten_mirror_slice.py
.venv/bin/python research/arithmetic/verify_lyw_cube_denominators.py
sage -python research/arithmetic/verify_marked_octic_mirror_class_rank_four.py
~~~

Internal replay with Python 3.12.3 passed. The [box checker](verify_lyw_cube_denominators.py)
uses the LY1 arrays, checks the fifth residue and \(x_5(4)\), tests
all residues at 73 and verifies the transformed polynomial by equality
at 73 points in degree at most ten. The modulus has 83 digits.
For \(n=n_0+iM,\ v=1+jM\), \(0\le i<12,\ 1\le j\le8\), all 96 pairs
were coprime and satisfied the valuations and congruences. No cleared
value or product of two distinct examples was square. These examples
play no role in the counts.

The linked Lean files are the statement templates. [Sutherland's report](https://math.mit.edu/~drew/alpoge-anon-claude/)
distinguishes the checks of separate solutions (projects 08 and 05)
from the interpretation of their statements. U and BL remain
alternative inputs. The deductions from the pinned joint radical
theorem are written proofs. The finite checks do not verify them
and no formalization of these applications, independent review or
priority claim is implied.
