# Approximate roots on several branches and the degree-180 boundary

**Theorem PlanarDegree185Reduction.**
If a noninvertible plane Keller pair in characteristic zero
has maximum component total degree at most 185, a minimal
representative over \(\mathbb C\) has maximum degree 180.
Only the following three rows need be considered. Here
\(2\le m<n\) are the coprime degree quotients. The supports
are rectangular with upper vertices \(u(a,b)\), present
for \(u=m,n\). After centering, the highest forms in each
indicated direction are proportional to the powers \(u\)
of the listed base. Write \(t_d=xy^d\), use weight
\((d,-1)\), and let \(C,D\) denote nonzero constants.

| \(m,n\) | \(a,b\) | Bases in order |
|---|---|---|
| \(2,3\) | \(10,50\) | \(y^{-10}t_6^5(t_6-C)^5\), then \(y^{-5}t_5 H(t_5)\) |
| \(2,3\) | \(15,45\) | \(y^{-15}t_4^4(t_4-C)^{11}\) |
| \(3,4\) | \(12,33\) | \(y^{-3}t_3(t_3-D)^{11}\) |

In the first row \(H\) is a quartic with \(H(0)\ne0\)
and nonzero root partition \((2,1,1),(2,2)\) or \((3,1)\).
The earlier fifth-corner exclusions assume total degrees
\(25u\). Here the degrees are \(60u\), so applying those
exclusions directly would leave a gap. In all three rows
existence is open in this reduction. The unconditional
[bound through 179](PLANAR_TOTAL_DEGREE_179.md) is unchanged.

Two of the exclusions below use the following principle.
Take an approximate root of the first polynomial. On a
general level of this root the values of **both** outputs
remain bounded on several branches. Polynomial division
then puts lower bounds on the powers of a reciprocal
variable. At the other end a scalar leading equation puts
upper bounds on those powers. For three branches this
already contradicts the leading equation. For two branches
it reduces the problem to polynomials of degrees four and
five with a specified nonconstant Jacobian.

We work over \(\mathbb C\) by embedding a finitely generated
field of definition and using faithful flatness for descent
of generation. The [exact calculations](verify_total_degree_180.py)
are part of the proof.

## Census with earlier faces retained

**Proposition PlanarDegree180Paths.**
There are at most the fourteen paths in the table below,
counting the first row three times. All have maximum
degree 180.

Use the [normalization and all-root recursion](PLANAR_TOTAL_DEGREE_134.md#coverage-by-total-degree)
and the bound through 179. Thus \(0<a<b,\ na\ge30\),
\(180\le n(a+b)\le185\), with the degree convention of
the theorem. There are \(282,0,126,80,102,109\) states
in order. All 751 initial options occur at 180, in
thirteen rows. We give the additional tests because the
divisibility conditions on earlier faces are important.

At slope zero in the large \(x\) recursion factor the
normalized \(x\)-leading coefficient in \(y\). Write
\(G\) for the partition of \(b\) into its multiplicities,
using \((b)\) for one root. The checker verifies a unique
height \(l>a\) with all others smaller than \(a\).
Translate that root to zero. Follow the zero root from
\((A,B)=(a,l)\) through the positive splits. At slope
\(s\), put \(h=\operatorname{num}(s)\), \(\lambda=1/s\),
\(L=A/s-B,\ g=\lambda-1\). If the zero height is \(j\)
and the nonzero orbit partition is \(P_0\), the base is
\[
  y^{-L}f(t),\qquad t=xy^\lambda,\qquad
  f=t^k H(t^h),\quad k=A-s(B-j)>0,\quad H(0)\ne0 .
\]
The multiplicities of \(H\) are \(P_0\). Continue at
\((k,j)\) if \(j>k\). The recursion tests all the other
large roots as well. On these paths no scalar tie occurs
in the integral lattice before reaching a terminal zero
height \(j<k\), as checked by the enumeration. Pure shifts
of positive slope less than one are impossible here.

* When \(\gcd(k,P_0,hL)=1\), apply the
  [scalar test](PLANAR_PARTIAL_DEGREE_TWENTY_NINE.md#a-scalar-test-for-general-quotient-degrees).
  Indeed a commuting coefficient \(f^{w/L}\) requires
  the denominator of \(w/L\) to divide all the root
  multiplicities and \(hL\), since \(hw\) is integral.
  This suffices in the subtraction proof. For each
  \(r\in P_0\) with \(rg>L\), the denominator of
  \(h((m+n)L-g)/((m+n)r-1)\) must divide \(mr\) or \(nr\).
* Put \(q=\operatorname{den}(g/L)\). It must divide
  \(a\), every entry of \(G\), and every multiplicity
  on **each earlier positive face**, including the zero
  height. Indeed flip to \(X=y,Y=x\) in
  [GGV, Corollary 7.4](https://arxiv.org/pdf/1401.1784v3).
  The normalized start is \((B,A)\) with \(B>A\).
  The homogeneous bracket mate is proportional to
  \(X^{-g}D(t)\) with \(LD'-g(f'/f)D\) a nonzero constant.
  There is no rational ambiguity. If all multiplicities
  of \(f\) were divisible by \(q\), then all entries
  of \(P_0\) would be, and so would \(j\) since
  \(q\mid B\) by the recursion. This violates its
  nonintegrality test. The differential equation excludes
  poles and forces zeros at every root, hence
  \(\deg D=Ag/L\) by comparison at infinity.
  The mate start is therefore in ratio \(g/L\).
  The ordinary and \(Y\)-degree ratios are \(m:n\).
  Positivity through the preceding directions follows
  from the start up to \((0,1)\), then from the original
  rectangle vertex. Thus the earlier first tops are
  \(qm\)-th powers, giving the stated divisibilities.
  This is the power propagation used on F18–F21 in
  [GGHV, pp. 25–26](https://arxiv.org/pdf/1708.07936v1).
* For a smaller height \(e<a\) of \(G\), translate that
  root to zero separately. On the centered line the
  outputs cannot both be constant. Starting from anchor
  \((a,e)\), a tie changing the restriction must therefore
  occur before slope \(a/e\). For any current anchor
  \((d,e)\) of ratio at most two and greater than one,
  the [opposite tests](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#a-test-on-the-other-side)
  exclude a split before one and any tie at one. Indeed
  \(e(1-r)/(d-er)<1\) before one, and a slope-one tie
  gives a nonzero residue of the exact relative form
  \(Y\,dX\). The tops commute by
  \((m+n)(d-er)>1-r\). A pure shift needs an integral
  slope, so the first split must have \(1<r<d/e\)
  with some multiplicity \(p\) giving
  \(p(r-1)/(d-er)\) a positive integer by the rational
  primitive test. Enumerate these slopes by
  \(r=\Delta/(e-j)\) with zero height \(j\) and
  \(0<\Delta<d\), using orbits of size \(\operatorname{den}(r)\).
  If \(j>0\) continue at \((d-\Delta,j)\) along the
  same line. We allow all ratios above two and even
  allow the slope search to restart above one on each
  step. Thus this test only discards necessary failures.

In the table \(d[P_0]\) denotes a face of slope \(1/d\).
Its zero height is \(B-d\sum_{p\in P_0}p\). Exponents on
ones in partitions count repetitions.

| Row | \(m,n\) | \(a\) | \(G\) | Positive faces |
|---|---|---:|---|---|
| A | \(2,3\) | 10 | \(50\) | \(6[5]\), \(5[2,1,1]\) or \(5[2,2]\) or \(5[3,1]\) |
| B | \(2,3\) | 12 | \(33,6,6,3\) | \(3[8,1^3]\) |
| C | \(2,3\) | 12 | \(36,4,4,4\) | \(4[9]\) |
| D | \(2,3\) | 12 | \(42,6\) | \(6[3]\), \(3[8]\) |
| E | \(2,3\) | 12 | \(44,4\) | \(4[7,1^4]\) |
| F | \(2,3\) | 15 | \(45\) | \(4[11]\) |
| G | \(2,3\) | 15 | \(45\) | \(4[3]\), \(3[8,1^3]\) |
| H | \(2,3\) | 15 | \(42,3\) | \(3[8,1^6]\) |
| I | \(3,4\) | 12 | \(33\) | \(3[11]\) |
| J | \(3,5\) | 9 | \(24,3\) | \(3[7,1]\) |
| K | \(4,5\) | 6 | \(30\) | \(6[4,1]\) |
| L | \(4,5\) | 8 | \(28\) | \(4[5,1,1]\) |

## The ratio two to three

**Proposition PlanarDegree180ShortExclusions.**
Rows B, C, D, E, G and H are impossible.

**The common trace.** In B, D, G and H take the trace
of \(Q^2\) over the roots in \(x\) on a general level
\(P=A_0\). Its only possible finite pole is zero.
Indeed the other roots of the leading coefficient have
height less than \(a\). Over each, the sheets with
unbounded \(x\) are regular by the
[regular group lemma](PLANAR_TOTAL_DEGREE_164.md#a-regular-group-at-infinity)
and the bounded sheets cause no pole.

At zero the last face is \(y^{-3}f(xy^3)\) with one
eightfold root and all others simple, including zero.
The simple roots give bounded sheets. In D and G there
is also an earlier triple root, contributing six bounded
sheets. In fact for the first face \(L=30,15\) and
\(g=5,3\) respectively, with \(L/3>g\). These groups
and the last face account for all \(2a\) sheets. At
the eightfold root the scalar slope in \(xy^3\) is
\(1/3\), with remaining exponent \(1/3\).
The [sixteen-sheet moment](PLANAR_TOTAL_DEGREE_164.md#the-two-positive-splits-at-degree-162)
therefore gives an exact double pole. It uses only the
scalar equation and exponent congruences, which are the
same in all four cases.

At infinity all regular groups have final exponents
\(R\ge b/a\), so the trace is constant up to terms
of order at least \(b/a-1\) in \(1/y\).
This excludes B and D since \(b/a=4\).
In G and H we have \(b/a=3\). Any genuine split before
three would increase every final ratio strictly, again
impossible for a rational function with just a double pole.
Thus after removing pure integral shifts there is a chart
\[
           y=1/v,\qquad x=v^3(z+C)+g_0(v),\quad\deg g_0\le2
\]
with polynomial outputs, \(C\) the eightfold root. Their
Jacobian is proportional to \(v\), the highest \(v\)-rows
are proportional to \((z^8 H(z))^u\) at \(v^{3u}\)
and \(3j-i\le u\) for terms \(z^i v^j\), since the
translation of \(xy^3\) has order at least one.
Here \(H(0)=1\) and \(H\) is squarefree of degree
four in G and seven in H.

Use the [square condition](PLANAR_TOTAL_DEGREE_174.md#the-square-condition)
in this chart. To clarify the scope, the argument after
obtaining polynomiality only uses the two highest rows,
the support inequality, the bracket and regularity at
the simple roots. In both cases the mate is proportional
to \(zH G_0\) with
\[
           3zHG_0'+(zH'-13H)G_0=-13.
\]
The centered Laurent identities give
\(C_1^3\mid z^{169}H^{22}G_0\) and
\(\operatorname{ord}_0 C_1=52\). Regularity at each
simple root of \(H\) forces order at least seven, hence
exactly seven, and \(G_0\) is squarefree and disjoint
from \(zH\). Thus \(C_1\) is proportional to
\(z^{52}H^7\). The last identity forces \(H+\nu z^4\)
to be a square. This is impossible in degree seven.
In degree four the [quartic restriction](PLANAR_TOTAL_DEGREE_139.md#the-quartic-restriction)
normalizes \(H=1+z+b_2 z^2+b_3 z^3+b_4 z^4\)
with \(2b_3\ne b_2-1/4\), excluding the square.
In particular we did not bound the full \(z\)-degree
by \(12u\) in row G.

**A transported degree in C.** After centering the root
of height 36 the \((4,-1)\)-base is
\(y^{-12}t_4^3(t_4-C)^9\). The
[second-face calculation](PLANAR_TOTAL_DEGREE_149.md#the-second-faces)
applies locally. Its state after centering a fourth root
of \(C\) is \((21,4,9;1/4)\). The recursion there and
the scalar test after Laurent translation use only this
face and the bracket. In particular these steps allow
the higher terms in \(y\) on the \(x\)-leading row.
In \(v=1/y,\ z=x/v^3-Cv-\mu\) the ordinary base top
is \(z^9(z+Cv)^3\). In the two surviving cases the
[transport calculation](PLANAR_TOTAL_DEGREE_149.md#transporting-the-subtraction)
provides a polynomial \(W\) in the original outputs,
obtained by subtracting lower monomials from \(Q^2-P^3\)
after scaling, with
\[
 J(P,W)=\kappa(2Q+\alpha P+\beta).
\]
Its ordinary degree in \(z,v\) allowing Laurent powers
is \(d=20\) or \(40\), and its top contains \(z^d\).
Indeed the second-face term is \(z^{15}v^5\) or
\(z^{30}v^{10}\), and commutation makes the ordinary
top a power of \(z^3(z+Cv)\). The second weight, \(j\)
or \(4j-i\) respectively, fixes that power to \(d/4\).
Thus the original primitive weight of \(W\) is \(d\)
and \(e=\deg_x W\ge d\).

Write the \(x\)-leading coefficient of \(P\) as \(F(y)^2\),
with root multiplicities \(36,4,4,4\) in \(F\).
Since \(24+e-1>36\), the top bracket in \(x\) vanishes,
so the \(x\)-leading coefficient of \(W\) is proportional
to \(F^{e/12}\). Its order at zero is \(3e\). Hence the
primitive weight of \(W\) is at least \(4e-3e=e\),
forcing \(e=d\). But at any other root the required order
\(d/3\) is nonintegral. This excludes C.

**The octic in E.** Here the same opposite power argument
as in the census gives powers \(4u\) from the primitive
direction \((-1,4)\) in flipped coordinates, with
start \((44,12)\) and mate start \((33,9)\).
Up to the opposite slope four the anchor is now
\((12,3)\) after division. The function `splits`
gives no genuine split before four. The power argument
continues after each earlier pure integral shift, since
these preserve the primitive face and both degree ratios.
More explicitly, after a shift the old anchor covers the
interval to the shift and the surviving upper monomial
gives positivity until the endpoint. The two tops
commute at every tie of positive weight after one,
and before one by the same strict bracket inequality
as in the census.

Consequently the polynomial chart of the
[octic argument](PLANAR_TOTAL_DEGREE_170.md#the-octic-chart)
exists with \(x=v^4(z+C)+g_0(v)\), \(\deg g_0\le3\).
Its \(v\)-degrees are eight and twelve. The highest
coefficients are powers of \(z^7H\) with \(H\)
squarefree of degree five. The scalar slope \(1/2\)
gives \(2j-i\le u\). These data, the mate equation (7)
there and the bracket proportional to \(v^2\) are
precisely the hypotheses used for the
[octic square obstruction](PLANAR_TOTAL_DEGREE_170.md#from-a-square-root-to-a-cubic-divisor)
and its exclusion. This proves the proposition.

## A Laurent coefficient at two ends

**Proposition PlanarDegree180ShiftedLayers.**
Row J is impossible.

The height 24 face has the same base as in the
[degree-165 analysis](PLANAR_TOTAL_DEGREE_167.md#opposite-charts-at-degrees-99-and-165),
namely \(y^{-3}t_3(t_3-C)^7(t_3-D)\) with \(0,C,D\)
distinct. At \(C\) the scalar slope in \(t_3\) is \(2/5\)
and the remaining exponent is \(1/5\). The scalar
polynomials are \(\xi A(\xi^5), B(\xi^5)\) of degrees
21 and 35. Normalize their coefficients as in the
[nine leading possibilities](PLANAR_TOTAL_DEGREE_167.md#nine-leading-possibilities-and-two-boundary-choices).
That computation uses only the primitive mate and the
scalar bracket. In particular all choices of the scalar
and quadratic data form one orbit with the stated reduction
modulo 191. Writing \(A=\sum a_i t^i\), two nonzero
quantities in this field are
\[
  1+5\operatorname{Tr}_{k[t]/(A)}(B^2),\qquad 3a_2a_4-a_3^2 .
\]
They reduce respectively to 176 and 167 at that prime.
Here \(k\) denotes the leading coefficient field.
The first expression sums the squared values of the
second scalar polynomial on all first roots.

Thus the trace of \(Q^2\) on a general first level has
an exact double pole at zero. The other six sheets near
zero are regular at the two simple roots. At the second
finite root of the \(x\)-leading coefficient the small
height three gives only bounded values. As in G and H,
the ratio \(27/9=3\) forces no split before three on the
large \(y\) side. We get a polynomial chart
\(x=v^3(z+C)+g_0(v),\ y=1/v,\ \deg g_0\le2\).
The polynomials \(U,V\) satisfy
\[
      i\le9u,\quad j\le3u,\quad 5j-2i\le u,
           \qquad [v^{3u}]\ \text{proportional to }(z^7 H(z))^u,
                                                               \tag{1}
\]
for \(u=3,5\), with \(H\) the normalized quadratic.
The top \(z^{9u}\) coefficient is proportional to
\((v-c)^{3u}\) for some \(c\ne0\), the reciprocal of
the other leading root.

We must control the split at that other root. At large
\(x\) it has anchor \((9,3)\). The regular split test
leaves just \(5/2\) with a simple zero and two opposite
simple roots, after a possible shift at two. Each
continuation would have final exponent four by the
regular group lemma, since \(9-3(5/2)=3/2\) and the
new heights are one. We exclude this using
\[
                C_1(z)=[v^{-1}](U-A_0)^{1/3}
\]
for a general constant \(A_0\). This is rational in \(z\)
after fixing a cube root of the leading scalar.

At a simple root of \(H\) it is regular. Here is the
cube-root version of the
[local square-root argument](PLANAR_TOTAL_DEGREE_174.md#a-local-coefficient-before-centering).
With \(w=1/v\) center at the regular displacement \(\phi(w)\)
of the root, of width \(w^3\), and write \(Z=z-\phi(w)\).
Then \(w^9(U-A_0)=Z^3 E(Z,w)+\sum_{i<3}d_i(w)Z^i\),
where \(E\) is a unit and \(w^{9-3i}\mid d_i\) by boundedness.
Through order four the cube root is
\(ZE^{1/3}+d_2/(3E^{2/3})\). Indeed all remaining terms
have order at least six over the Laurent field in \(Z\).
Both displayed terms are regular and translating back
preserves this conclusion since \(\phi(w)-\phi(0)=O(w)\).
The coefficient at order four is \(C_1\).
There are no other possible finite poles except zero.
At zero (1) gives order at least \(7-(5/2)4=-3\)
by cube-root recursion. The coefficient at order \(-3\)
comes from the scalar terms alone. Up to nonzero scaling
it is the second coefficient after the leading one in
the cube root of \(a_4+a_3 t+a_2 t^2+\cdots\), nonzero
by \(3a_2a_4-a_3^2\ne0\).

On the proposed split take \(z\) large. The three
groups are centered near \(v=c\) with width \(z^{-4}\)
and have three roots each of \(U=A_0\). Indeed at fixed
\(z\) solve the center equation in \(1/v\) with
\(x=v^3(z+C)+g_0(v)\). The derivative of the center in
\(x\) is \(O(x^{-3})\), while \(x_v=O(z)\) and \(v\)
is near a nonzero constant. Thus the residual variable
changes by a nonzero factor at leading order. These
groups exhaust degree nine in \(v\).

Integrate the cube root against \(dv/(2\pi i)\)
around a large circle in \(v\), giving \(C_1(z)\).
Shrink to the three discs of radius \(\Lambda |z|^{-4}\)
for large positive \(z\) and sufficiently large fixed
\(\Lambda\). Each count is divisible by three, so the
root is single-valued outside. It is bounded on each
boundary by the regular charts. This gives
\(C_1=O(z^{-4})\), impossible for a rational function
with its only pole of order three at zero.

Without a split the only possible shift before three
is at two. Thus in \(w=1/z\) both outputs are regular
under \(v=c+\tau w^2+t w^3\) for some \(\tau\).
Indeed \(x=c^3/w+O(1)\) there, and choosing \(\tau\)
to match the shift in \(y\) leaves a bounded residual
variable at width \(x^{-3}\). Now replace \(v\) by
\(v+c\) in the outputs. The bounds and leading rows
(1) persist. Scaling as in the leading calculation and
renaming constants gives bracket \(v+c\), with the
regularity condition now at \(v=\tau w^2+t w^3\).

Apply the [homogeneous layer calculation](PLANAR_TOTAL_DEGREE_167.md#polynomiality-and-homogeneous-compatibility)
with two changes. In its formula (7) set \(\rho=0\),
so a coefficient with \(i>3j\) is forced to be
\[
  p^{(u)}_{ij}=-\sum_{d\ge1}\binom{j+d}{j}\tau^d
                         p^{(u)}_{i+2d,j+d}.
\]
This follows by equating the coefficient at \(t^j w^{3j-i}\).
Add \(c\) of weight five to the bracket right side at
deficit five. As there, remove constants, kill
\([z^{21}v^9]V\) with \(U\), give each unknown weight
\(k=u-5j+2i\), and homogenize the prescribed top row
by \(h^k\) with \(h\) of weight one. The original system
has \(h=1\).

Through layer twelve the modular row reductions leave
four free coefficients at weights \(1,3,4,5\), besides
\(\tau,c,h\) of weights \(1,5,1\). The 26 nonzero
compatibility equations give a quotient of dimension
1562 as a vector space over \(\mathbb F_{191}\).
The homogeneous specialization lemma there applies
to the whole system before row reduction. Indeed full
rank of the monomial multiples in each sufficiently
large weight lifts by a nonzero minor. This excludes
any solution with \(h=1\) over any embedding, as claimed.

## Division on a general approximate-root level

**Lemma PlanarDegree180BranchBounds.**
For rows K and L one can choose charts \(z,v\) with
outputs \(U,V\), an approximate root \(H\), and constants
as below. In coordinates \(r,w\) each output of index
\(u=4,5\) has a unique expansion in terms
\[
                  r^i w^j H^l,\quad 0\le j<d,\quad l\ge0 .
\]
The following bounds hold on every term.

| Row | \(r,w\) | \(d\) | Lower bound | Upper bound |
|---|---|---:|---|---|
| K | \(1/z,z^2v\) | 2 | \(i\ge3j\) | \(2i+j+2l\le2u\) |
| L | \(1/(z(zv+\Delta)),zv\) | 3 | \(i\ge j\) | \(2i+j+l\le u\) |

**Charts.** In K the primitive base is
\(y^{-6}t_6(t_6-C)^4(t_6-D)\).
In L it is \(y^{-4}t_4(t_4-C)^5(t_4-D)(t_4-E)\).
In each, the displayed distinct root labels are pairwise
different. In the first case the scalar slope at \(C\)
is \(7/5\) with exponent \(2/5\). In the second it is
\(3/4\) with exponent \(1/4\). These follow from
\((9L-g)/(9p-1)\) with multiplicity \(p=4,5\)
respectively, using \(L\) here for the primitive exponent.
There can be a prior integral translation \(\beta y\)
only in K.

Put \(v=1/y\). The opposite power argument of the census
gives divided anchors \((5,1)\) and \((7,2)\) with
denominators six and four. In K only integral shifts
occur before five. Thus
\[
       x=v^5(z+Cv+\beta)+g_0(v),\qquad \deg g_0\le4
\]
gives polynomial outputs with bracket proportional to
\(v^3\). Take \(U\) monic in \(z\). The ordinary tops are
powers of \(z^4(z+Cv)(z+(C-D)v)\) up to scalars.
The scalar bound gives \(5j-2i\le2u\) on \(z^i v^j\).
Indeed \(t_6=C+(z+\beta)/v+O(v^{-2})\).

In L the only genuine opposite split before \(7/2\)
is at three with two simple roots. Use the
[two-sided polynomiality argument](PLANAR_TOTAL_DEGREE_149.md#admission-to-the-degree-147-systems)
following [Niedbala Giraudin](sources/niedbala-giraudin-2611.00896v1.pdf).
After earlier shifts write
\[
       x=v^4(z+C)+\alpha v^3+g_0(v),\qquad \deg g_0\le2 .
\]
Here \(\alpha,\beta\) are the two opposite roots at
three, allowing a repeated root or the monomial case.
Put \(w=zv,\ \Delta=\alpha-\beta\). When the roots
are distinct, centering at either gives divided anchor
\((4,1)\). There is no intervening integral shift before
four. The power argument continues as in E, since all
shifts have slope below four. Thus both functions are
bounded in each chart \(w=O(v)\), \(w+\Delta=O(v)\)
at \(v=0\). With a double root the chart instead has
\(w=O(v^{1/2})\), since after centering no half-integral
slope lies strictly between three and \(7/2\).

In both cases the coefficient of \(v^{-j}\) for \(j>0\)
in the Laurent expression polynomial in \(w\) is
divisible by \((w(w+\Delta))^j\). This follows by
substitution with a free residual variable at each center,
so different powers cannot cancel. Consequently
\[
    U,V\in\mathbb C[v,w,S],\qquad S=w(w+\Delta)/v=z(zv+\Delta).
\]
The bracket in \(z,v\) is proportional to \(v^2\).
A basis is \(S^{\lfloor i/2\rfloor}w^{i\bmod 2}v^{j-\lceil i/2\rceil}\)
with leading indices \(z^iv^j,\ 0\le i\le2j\).
All other terms decrease both indices by the same
positive integer. The primitive and scalar bounds are
\(j\le4u,\ 4j-3i\le u\) on these basis indices, since
\(t_4=C+z+O(v^{-1})\) and lower terms strictly decrease
both weights. At \(j=4u\) the coefficient in the ordinary
\(z,v\) expansion is proportional to
\((z^5(z+C)(z+C-D)(z+C-E))^u\).

**An approximate fourth root.** Fix a general constant
\(A_0\), and take
\(H=[(U-A_0)^{1/4}]_+\) in \(z\) at infinity.
In K this polynomial has polynomial coefficients in \(v\)
and total degree six by monic recursion. In L the leading
coefficient of \(U\) in \(z\) is proportional to \(v^{16}\)
by the basis and the primitive top. Thus \(H\) has Laurent
coefficients in \(v\), and taking the polynomial part in
\(w=zv\) gives the same function.

We justify the bounds on this root by the
[contour argument of Jaswal, Proposition 6.2](../monodromy-theory/sources/jaswal-hexagon-2612.01596v1.pdf).
For large positive \(v\), center at every simple root
of the primitive base, removing earlier integral shifts
in the primitive argument. In K there are two such
centers \(z\sim\lambda_i v\) at distinct nonzero slopes,
of width \(v^{-5}\). In L there are three centers
\(z\sim\lambda_i\) at distinct nonzero constants, of
width \(v^{-4}\). These widths come from regularity in
the primitive argument at \(v^{-6},v^{-4}\) respectively.
The simple-root proof uses commuting linear bases up to
these widths since the primitive exponent exceeds \(g\).
Both outputs are bounded there, and each group contains
four lifts of the first level. The remaining group is
at zero, of width \(v^{-2/5}\) in K or \(v^{-3/4}\)
in L, with 16 or 20 lifts by the simple scalar roots.
These counts exhaust the degree in \(z\).

Take disjoint discs of a large fixed multiple of each
width, with roots inside their half discs. The fourth
root is single-valued outside them since all counts are
multiples of four. Integrate against
\(d\zeta/(2\pi i(\zeta-z))\) on a large circle and shrink
to the boundaries. The root is bounded on regular
boundaries and grows at most as \(v^{2/5}\) or \(v^{1/4}\)
on the remaining one. Each contribution at a point in
a half disc is bounded by the own boundary estimate
or by a constant times the other boundary estimate times
its radius divided by the separation. Thus \(H\) is
bounded on the regular half discs and satisfies the
scalar bound for \(u=1\) on the last one. Taking the
highest coefficient polynomial in the residual variable
gives the corresponding support inequalities.
In L we also have \(j\le4\) by evaluating at generic
fixed \(z\) outside the discs, using a fixed large circle
containing them where \(U=O(v^{16})\).

In L use the integral once more at \(v\to0\) in \(w\).
At distinct centers the two regular reductions have
degree 16 each by the divided anchor \((4,1)\).
At a double center there is one reduction of degree 32.
Thus the same contour argument gives bounded \(H\) in
the corresponding half discs and hence membership in
\(\mathbb C[v,w,S]\) by the divisibility test. This step
accounts for both centers even when \(\Delta\ne0\).

**Division and bounds.** In K use \(r=1/z,\ w=z^2v\).
After scaling and subtracting a constant we have
\[
       H=w^2+2p(z)w+h(z),\qquad
       \deg p\le3,\quad\deg h=6,\quad h(0)=0 .                  \tag{2}
\]
Indeed \(5j-2i\le2,\ i+j\le6\) allow \(j\le2\),
with \(i=4\) when \(j=2\) and \(i\ge2\) at \(j=1\).
The ordinary top is proportional to the primitive top
base, so \(h-p^2\) has degree six by the two distinct
slopes.

In L use \(r=1/S\), hence \(v=r w(w+\Delta)\).
The basis element with indices \((i,j)\) becomes
\[
        r^{j-i}w^{j-\lfloor i/2\rfloor}
                    (w+\Delta)^{j-\lceil i/2\rceil}.
\]
It has \(w\)-degree \(2j-i\) and weight \(4j-3i\)
for weights \(2,1\) of \(r,w\). For \(H\) this gives
degree at most three in \(w\), with the cubic term
coming only from \(i=5,j=4\), with nonzero coefficient.
Both here and in K the primitive top of \(H\) follows
also by taking the highest terms in the fourth-root
recursion at infinity. In L this uses the fixed
\(z\)-degree 32 of the primitive top of \(U\). Thus
in L the weight-one part of \(H\) is
\[
                 H_*=w(\alpha_0 w^2/r+\beta_0),
                      \qquad \alpha_0\ne0.                    \tag{3}
\]

In each case \(H\) has invertible leading coefficient in
\(\mathbb C[r,r^{-1}]\) as a polynomial in \(w\).
Division gives the asserted unique expansion over this
ring. The upper weight bound follows by replacing \(w^d\)
using \(H\) repeatedly. The leading \(w\)-term has full
weight, 2 in K and 1 in L, so no weight increases.

Finally take \(H=T\) for an indeterminate \(T\).
For \(r\to0\) the \(d\) solutions in \(w\) have distinct
nonzero leading coefficients times \(r^{-3}\) in K
or \(r^{-1}\) in L. Both outputs are bounded there.
Indeed at each regular center the derivative \(H_z\)
has exact growth \(v^5\) in K or \(v^4\) in L by the
simple primitive roots. Taylor expansion at the final
width reduces \(H-T\) to an affine polynomial with
nonzero slope. Lift it, then invert \(r\), which is
asymptotic to a nonzero constant times \(1/v\) in
each case. The leading coefficients of \(w\) after
rescaling are \(1/\lambda_i\) in K for \(r^3 w=v/z\)
and \(1/\lambda_i\) in L for \(rw=v/(zv+\Delta)\).
Evaluating the degree-\((d-1)\) remainder on these
branches gives a Vandermonde system in the rescaled
variable with invertible reduction. Every coefficient
in that variable is bounded. Since \(T\) is indeterminate,
this gives the stated lower bounds separately at every
power of \(H\).

## Three branches

**Proposition PlanarDegree180ThreeBranches.**
Row L is impossible.

In \(z,v\) the top forms of weights \((-3,4)\) are
\[
                v A(z^4v^3),\qquad z v^2 B(z^4v^3),
          \qquad \deg A=5,\quad \deg B=6 .
\]
The Jacobian is proportional to \(v^2\). Hence normalize
\(a_0=b_0=1\) in the ascending coefficient lists of
\(A,B\). The remaining equations are
\[
       \sum_{i+j=k}(9i-4k-1)a_i b_j=0,\qquad 1\le k\le10.
\]
The last highest term at \(k=11\) cancels automatically.

With \(X=w^2/r\), the first weight-four form in the
division coordinates is \(r w^2 A(X)\). By the lemma
the only terms of full weight are
\(H^4,\ rH^2,\ rwH,\ r^2\). The last one is absent
because every term in the actual top is divisible by
\(w^2\), as are the other three after (3). Therefore
\[
   A(X)=c_0 X(\alpha_0 X+\beta_0)^4+
         c_1(\alpha_0 X+\beta_0)^2+c_2(\alpha_0 X+\beta_0).
\]
In particular \(8a_3a_5=3a_4^2\).
The checker solves successively for \(b_1,\ldots,b_6\)
using the factors \(4k+1\). With the remaining four
equations, this extra relation and \(a_5\) inverted,
the rational Gröbner basis is the unit ideal both at
\(a_1=0\) and at \(a_1=1\). Rescaling \(X\) covers all
nonzero \(a_1\) and preserves the relation.

## Two branches and a quartic against a quintic

**Proposition PlanarDegree180TwoBranches.**
Row K is impossible.

In the lemma's coordinates the bracket is
\[
                   J_{r,w}(U,V)=\kappa r^6w^3,\quad\kappa\ne0,
\]
since \(z=1/r,\ v=r^2w\). Use (2). The division bounds give
\[
 U=A(r,H)+\lambda r^3w,\qquad
 V=B(r,H)+r^3w(\mu H+\nu r+\xi)
                                                               \tag{4}
\]
with polynomials \(A,B\) of total degrees at most four
and five. Indeed \(w^j\) with \(j=1\) requires \(i\ge3\).
A term \(r^i w^j\) in the original polynomials after
substitution must have \(i\le2j\) since the exponent of
\(z\) before substitution is \(2j-i\). In particular
\(r^4\) alone in \(A\) and \(r^5\) alone in \(B\)
are impossible. The full-weight parts, after scaling
the outputs, are
\[
 \begin{split}
 F&=w^8+a r w^6+b r^2 w^4+c r^3 w^2,\\
 G&=w^{10}+d r w^8+e r^2 w^6+f r^3 w^4+g r^4 w^2 .
 \end{split}
\]
The two pure \(w\) powers come from the primitive terms
\(z^{4u}v^{2u}\). The leading equation is
\(J(F,G)=-2cg r^6w^3\) with \(cg\ne0\).
At the next weight the absence of \(r^3w,r^4w\)
in \(U,V\) respectively forces
\(\lambda=-2p(0)c,\ \nu=-2p(0)g\).

Here are the exact leading calculations in `two_branches`.
Adjoin \(tcg=1\). At \(a=0\) the six vanishing
coefficients of the leading bracket give the unit ideal.
Scale \(r\) to set \(a=1\), which preserves (2) and (4)
with rescaled coefficients. If \(p(0)\ne0\), divide
the next-weight equation by \(p(0)\). For some \(k\)
it reads
\[
     J(F,G_w+kr^3w^3-2g r^4w)
          +J(F_w-2c r^3w,G)=0 .
\]
This follows by taking the terms of weights seven and
nine from (4). The leading and next equations together
give the unit ideal over \(\mathbb Q\). Thus \(p(0)=0\).
Now the only possible correction at this weight is
\(\mu r^3w^3\) in \(V\), and the \(r^2w^{10}\)
coefficient forces \(\mu=0\).

At \(w=-p(1/r)\) one has \(U_w=0,\ V_w=\xi r^3\).
There \(U_r\) is the derivative along this substitution,
and has exact order \(-25\) at \(r=0\).
Indeed \(h-p^2\) has degree six and \(A\) is monic of
degree four in its second variable, with all other terms
of lower growth. The bracket right side has at worst
a pole of order three. Hence \(\xi=0\), then the same
substitution gives \(p=0\). Thus both outputs are even
in \(w\).

**Lower equations.** Using \(T=H=w^2+h(1/r)\) gives
\[
              J_{r,T}(A,B)=-cg r^6(T-h(1/r)).                 \tag{5}
\]
We have \(h(0)=0,\ \deg h=6\) and \(A(r,h(1/r))\)
bounded at \(r=\infty\), since this is \(U(z,0)\).
The leading forms in \(r,T\) are the quartic and quintic
above with \(w^2\) replaced by \(T\). The leading ideal
at \(a=1\) gives the irreducible equation
\[
 1638400 b^5-2764800 b^4+1894400 b^3-658560 b^2
                         +115920 b-8239=0.
\]
The other leading coefficients are polynomials in \(b\)
with denominators prime to 137, computed by reduction
in the rational lexicographic basis. The leading coefficient
of the quintic equation is a unit at 137, and \(b=52\)
is a root there. This defines a specialization of the
coefficient ring as in the shifted calculation.

Remove constants and a multiple of \(A\) from \(B\)
to remove the pure \(T^4\) term of \(B\). Give the
coefficient of \(r^i T^{u-k-i}\) weight \(k\) for the
output of degree \(u\). Write \(h(z)=\sum_{j=1}^6 h_j z^j\)
and give \(h_j\) weight \(j+1\). The lower equations
are homogeneous. The checker `even_reduction` takes
successive layers \(k=1,\ldots,7\) of (5), solving
the pure \(r^{7-k}\) equation for \(h_{k-1}\) when
\(k\ge2\). Write \(A_{i,k}\) for the above coefficients.
The two positive powers of \(r\) in \(A(r,h(1/r))\)
give the additional equations
\[
              A_{2,2}+ch_1=0,\qquad
              A_{1,3}+ch_2+A_{2,1}h_1=0 .
\]
After modular linear elimination there are five variables
of weights \(1,1,2,2,3\) and seven equations including
the pure \(T^4\) normalization. Their quotient has vector
space dimension eight. The same
[homogeneous specialization lemma](PLANAR_TOTAL_DEGREE_167.md#polynomiality-and-homogeneous-compatibility)
excludes all nonzero lower coefficients in characteristic
zero, whereas \(h_6\ne0\). This finishes the proof.

## Verification and remaining scope

The exclusions leave exactly rows A, F and I as necessary
alternatives, proving the reduction. They need separate
arguments. In particular the smaller positive face in A
does not determine the full opposite chart of the
fifth-corner theorem.

Run `python3 verify_total_degree_180.py` in this directory
with SymPy and Singular on the search path. The internal
calculation used Python 3.12.3, SymPy 1.14.0 and Singular
4.3.2. It imports the [all-root recursion](verify_total_degree_134.py)
and the [leading field calculation](verify_total_degree_167.py).
The checker covers the finite arithmetic in the census
and the three final exclusions. It does not check the
written arguments or replay the earlier exclusions.
