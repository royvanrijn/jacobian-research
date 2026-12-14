# Counting incomplete fibres at a prescribed boundary

A label is the lower part of a residue. Its lifts are the different
values of the remaining digit. If very few lifts occur, there are many
ways to enclose all of them in a proper subset of the digit group.
Each such enclosure pulls back under **every** legal last choice.
Counting these enclosures gives a bound
on the entire lower tail of the number of lifts.

Fix the boundary before forming any of the sets. Write \(G=\mathbb Z/(pq)\)
for a prime \(p\) and a positive integer \(q\), with label map
\(\pi:G\to\mathbb Z/q\). Let \(T\) cover modulo \(q\), and set
\[
 S_0=T,\quad S_i=S_{i-1}+V_i,\quad
 n_x=|S_m\cap\pi^{-1}(x)|.
\]
All combinations of one witness from each set must be legal. For
factorial masks, disjoint supports suffice. Suppose **some** fibre of
\(d_i V_i\) contains \(K_i\) points, where \(d_i\ge1\) is an integer
and \(1\le K_i\le p\). Only this hypothesis permits repeated masks.
Put \(L=\prod_i K_i^{1/d_i}\). The [earlier singleton estimate](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#several-disjoint-groups-and-a-prescribed-target)
bounds the fraction with \(n_x=1\) by \(1/L\).

## Growth with a charge at each label

**Lemma (Growth for a direct sum of spaces).**
Let a finite abelian group act on a finite index set and act
linearly on a direct sum of finite-dimensional spaces, taking each
summand isomorphically to the summand at the translated index.
Call a subspace graded if it is the direct sum of its parts at
the indices. Write \(R_D X=\sum_{v\in D}vX\) for the span of
translates of \(X\) by shifts in \(D\).

Let \(X=\bigoplus_x X_x\) be graded, \(V\) nonempty, \(d\ge1\)
an integer and \(C\subseteq dV\). Suppose numbers \(w_x\ge0\)
satisfy, for every graded \(Y\subseteq X\),
\[
                  \sum_x w_x^d\dim Y_x\le\dim R_C Y .
\]
Then \(\dim R_V X\ge\sum_x w_x\dim X_x\). In particular this
holds for ordinary sets and cardinalities by taking one coordinate
line per point and letting translations permute the coordinates.

The argument builds on [Petridis, Proposition 2.1 and Theorem 3.1](https://arxiv.org/pdf/1101.3507v3)
and the [relative fibre moment proof](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#growth-under-one-use-of-a-set).
For the linear setting compare [Lecouvey, Theorem 5.2](https://arxiv.org/pdf/1109.0134v2),
which gives a small-growth subset for products by units in a
commutative algebra. Here we need a weighted estimate for the entire
space. We give the proof for the graded action.

Starting at \(P_0=0\), choose graded \(P_i\) strictly containing
\(P=P_{i-1}\) and contained in \(X\), minimizing
\[
 \alpha_i=\frac{\dim R_V P_i-\dim R_V P}{\dim P_i-\dim P}.
\]
The possible dimensions form a finite set. Continue to exhaustion.
For nonzero \(X\) we have \(1\le\alpha_1\le\alpha_2\le\cdots\),
since a translate preserves dimension and merging two successive
steps gives their weighted mean ratio.

For any finite set \(D\) of shifts, order its elements. Before
adding \(cP_i\), let \(U\) be the sum of \(R_D P\) and the earlier
translates of \(P_i\). Then \(Y=P_i\cap c^{-1}U\) is graded and
contains \(P\). The dimension increment is \(\dim P_i-\dim Y\).
After applying \(R_V\) the increment is at most
\(\dim R_VP_i-\dim R_VY\), since \(cR_VY\subseteq R_VU\) by
commutativity. By minimality this is at most
\(\alpha_i(\dim P_i-\dim Y)\), including when \(Y=P\).
Summing and then iterating with \(D=jV\) from \(0V=\{0\}\) gives
\[
 \dim R_{dV}P_i-\dim R_{dV}P
 \le\alpha_i^d(\dim P_i-\dim P).
\]
Write \(e_{ix}=\dim(P_i)_x-\dim(P_{i-1})_x\). The hypothesis at
each \(P_i\) therefore gives
\[
       \sum_{j\le i,x} e_{jx}(w_x^d-\alpha_j^d)\le0 .
\]
By concavity of the root,
\(w_x-\alpha_i\le(w_x^d-\alpha_i^d)/(d\alpha_i^{d-1})\).
The positive multipliers are nonincreasing, so summation by parts
over the prefix bounds proves
\(\sum_x w_x\dim X_x\le\sum_{i,x}\alpha_i e_{ix}=\dim R_V X\).

## Pulling back sets of allowed digits

**Theorem (Lower tail of the number of distinct lifts).**
For \(0<u<1\),
\[
 \frac1q\sum_x \frac{u^{n_x}-u^p}{u-u^p}
 \le \prod_i \left(\frac{1+(K_i-1)u}{K_i}\right)^{1/d_i}.       \tag{1}
\]
In particular, for \(1\le t<p\) the fraction with \(n_x\le t\) is
bounded above by
\[
 B_t(u)=
 \frac{u-u^p}{u^t-u^p}
 \prod_i \left(\frac{1+(K_i-1)u}{K_i}\right)^{1/d_i}.            \tag{2}
\]
For \(t=1\) let \(u\downarrow0\) to recover the singleton estimate.
For \(t=p-1\) this counts all labels with any missing lift.

For one addition write \(A=S_{i-1}\), \(B=A+V\), \(V=V_i\),
\(d=d_i\), \(K=K_i\). Both sets meet every fibre. Write \(B_y\)
for the part above \(y\) and \(b_y=|B_y|\), and likewise for \(A\).
Consider the set
\[
 X(B)=\{(y,F): B_y\subseteq F\subsetneq\pi^{-1}(y)\}.
\]
The action of \(v\in G\) sends \((y,F)\) to \((y+\pi v,F+v)\).
Since \(A_{y-\pi v}+v\subseteq B_y\) for each \(v\in V\),
\[
                        X(B)-V\subseteq X(A).                   \tag{3}
\]
Give each point of this space mass \(u^{|F|}(1-u)^{p-|F|}\).
The total above \(y\) in \(X(B)\) is \(u^{b_y}-u^p\).

Take \(C\subseteq -dV\) of size \(K\) with common label. For
\(X=X(B)\) define
\[
 r(z)=|\{c\in C:z-c\in X\}|,\qquad
 w(x)^d=\sum_{c\in C}\frac{1}{r(x+c)} \quad (x\in X).
\]
Each output is charged at most one by any subset of the inputs,
even if translations coincide. Apply the lemma with shifts \(-V\)
separately at each fixed \(|F|\), which translations preserve.
Multiply by the mass of one point of that size and sum. By (3),
\[
  \sum_y(u^{a_y}-u^p)
  \ \ge\sum_{(y,F)\in X} u^{|F|}(1-u)^{p-|F|}w(y,F).             \tag{4}
\]

Fix \(y\) with \(b_y<p\). Under these relative masses, \(F\)
contains \(B_y\), and the other points are included independently
with probability \(u\), conditioned on \(F\) being proper. For
\(c'\ne c\) in \(C\), the event \(x+c-c'\in X\) for \(x=(y,F)\)
requires \(B_y+c'-c\subseteq F\). The shift \(c'-c\) generates the
kernel of order \(p\). The nonempty proper set \(B_y\) cannot be
invariant under it. If the translate requires \(s\ge1\) new points,
the conditional probability is
\[
       \frac{u^s-u^{p-b_y}}{1-u^{p-b_y}}\le u .
\]
Consequently \(\mathbb E r(x+c)\le1+(K-1)u\) for each \(c\).
With \(\bar r=K^{-1}\sum_c r(x+c)\), the harmonic mean inequality
and convexity of \(z^{-1/d}\) give
\[
 \mathbb E w(x)\ \ge\ \mathbb E(K/\bar r)^{1/d}
              \ \ge\ \left(\frac K{1+(K-1)u}\right)^{1/d}.
\]
Substituting this bound into (4) proves the one-step contraction.
Iterate, using \(a_y\ge1\) at the start, to obtain (1). Every term
with \(n_x\le t\) contributes at least \((u^t-u^p)/(u-u^p)\),
giving (2). Restricting the initial cover to a coset of a subgroup
containing the projected shifts gives the same result within that
coset. Fixed translations of individual groups merely change which
cosets to match.

## A prescribed payment

**Corollary (Trading repeated sums for an earlier payment).**
Let \(Z\) be an additional disjoint payment set. If \(Z\) has at
least \(p-t\) distinct lifts at **more** than \(qB_t(u)\) different
labels, then \(S_m+Z=G\). For \(t=p-1\) even one witness at each of
those labels suffices, with arbitrary final digit. A simpler upper
bound on the exceptional fraction is
\[
             \frac{2e\,[p(1+\log L)]^{t-1}}{L}.                 \tag{5}
\]

Indeed for any prescribed target of label \(b\), the reflected
payment labels \(b-y\) cannot all have \(n_{b-y}\le t\). At a
remaining label, the two sets of lifts have sizes adding to more
than \(p\), so they intersect after reflecting one about the target.
This uses the actual sums including all carries. The same argument
works within a coset when (2) holds there and the reflected labels
are counted there, replacing \(q\) by the coset size.

Use natural logarithms. Since \(K-1\le K\log K\le p\log K\), the
product in (2) is at most \(L^{-1}\exp(pu\log L)\). Set
\(u=1/[p(1+\log L)]\le1/2\) and use
\((u-u^p)/(u^t-u^p)\le2u^{1-t}\) to get (5).

For example, at a jump of depth \(r\), a window starting \(D\)
valuations below \((N-1)!\) uses \(q=p^{D+r-1}\) for its last step.
If \(\log_p L\ge(\alpha+\eta)r\) and the separate payment reaches
a fraction at least \(p^{-\alpha r}\) of the labels, for constants
\(\alpha\ge0,\ \eta>0\), then (5) with \(t=p-1\) suffices for
all large \(r\). Indeed the bound is decreasing once
\(1+\log L>p-2\), and the ratio to the payment fraction is then
\(O_{p,\alpha,\eta}(r^{p-2}p^{-\eta r})\).
More generally a payment of inverse polynomial density needs only
a sufficiently large polynomial \(L\). The precise comparison
uses the density in the **same** label group. A projection of the
payment onto fewer digits cannot be substituted here.

## A bound for short lists of relations

**Proposition (A fraction above a fixed threshold).**
Choose integers \(2\le h<s\le p\). Put
\[
 f_i(x)=x\left(\frac{\min(s,x+K_i-1)}{x}\right)^{1/d_i},
                     \qquad 1\le x\le s .
\]
Let \(\ell_i\) interpolate \(f_i\) affinely at \(1,h\), and put
\(F=\ell_m\circ\cdots\circ\ell_1\). If \(F(1)>h\), then
\[
                  \Pr_x(n_x>h)\ \ge\ \frac{F(1)-h}{F(s)-h}.    \tag{6}
\]
The probability is uniform in the label at the chosen boundary.
Capping the count at \(s\) limits how much a few very rich labels
can contribute to a mean.

For a subset \(A\) write \(a_y\) for its sizes over labels. We claim
that if \(A\) meets every label and \(B=A+V_i\), then
\[
       \sum_y \min(s,b_y)\ge\sum_y f_i(\min(s,a_y)).             \tag{7}
\]
Identify each fibre with \(\mathbb F_p\) by choosing an origin and
using \(q\) as unit. In a separate copy of
\(\mathbb F_p[X]/(X^s)\) for each label, represent a digit \(z\)
by the column of coefficients of \((1+X)^z\). Multiplication by
\((1+X)^c\) translates the digit by \(c\), since \((1+X)^p=1\)
in this ring. Thus the group acts linearly on the direct sum.
The digit shifts include the carries from the chosen origins.
They compose correctly because they do so on each digit.
The first \(k\) coefficients of any \(k\le s\) different columns
are independent by Vandermonde, since the functions
\(\binom zj\) have degrees \(j<k\) and nonzero leading coefficients.

Let \(U\) be the graded span of the columns of \(A\). Its dimensions
are \(a'_y=\min(s,a_y)\), and \(R_{V_i}U\) is the corresponding
span for \(B\). Take the \(K_i\) shifts \(C\subseteq d_iV_i\) with
one label. Consider a subspace of \(U_y\) of dimension \(l>0\).
The first \(a'_y\) coefficients determine each of its vectors.
Choose a basis with distinct orders of vanishing at zero. The
largest order \(r\) is at most \(a'_y-1\). Translating this basis
by one shift preserves its orders. Moreover, the multipliers for
all \(K_i\) shifts span polynomials of every order from zero to
\(\min(K_i,s)-1\), again by Vandermonde. Multiply the last basis
vector by these polynomials. This supplies additional distinct
orders \(r+1,\ldots,\min(s-1,r+K_i-1)\) in the translated span.
Its dimension is at least
\[
  l+\min(s-a'_y,K_i-1)
   \ \ge\ l\,\frac{\min(s,a'_y+K_i-1)}{a'_y}.
\]
Different input labels remain distinct under the common label
shift. Thus the lemma with \(w_y=f_i(a'_y)/a'_y\) proves (7).
Taking \(s=p\) gives the uncapped version.

Each \(f_i\) is nondecreasing and concave, being the weighted
geometric mean of the positive concave functions
\(x,\min(s,x+K_i-1)\). Also \(f_i(s)=s\). Hence \(\ell_i\) has
nonnegative slope, with \(f_i\ge\ell_i\) on \([1,h]\) and
\[
  0\le\ell_i(x)-f_i(x)\le\ell_i(s)-s\qquad (h\le x\le s)
\]
by concavity. Let \(z=\Pr_x(n_x>h)\). At every preceding stage at
most a fraction \(z\) exceeds \(h\), since a fixed translate of
that entire stage lies in the final set. For the successive means
\(m_i=q^{-1}\sum_x\min(s,|S_i\cap\pi^{-1}(x)|)\), (7) gives
\[
 m_i\ge \ell_i(m_{i-1})-z(\ell_i(s)-s).
\]
Starting at \(m_0\ge1\) and composing the affine maps gives
\(m_m\ge F(1)-z(F(s)-s)\). The upper bound
\(m_m\le h+z(s-h)\) now gives (6).

## Factorial witnesses at depth nineteen

**Theorem (Fractions of labels with four, eleven or fifteen lifts).**
Take \(p=257\) and any positive \(N\) divisible by \(p^{19}\).
In the \(Jp\) positions just before \(N\), use \((N-Jp)!\) units.
A label has \(J+17\) digits, and we count distinct lifts to precision
\(J+18\). Each fraction below holds within **every** class of the
fixed low digits, at this same boundary.

| Layers \(J\) | Fixed low digits | Cap \(s\) | Distinct lifts at least | Fraction strictly greater than |
|---:|---:|---:|---:|---:|
| 12 | 2 | 132 | 4 | \(1/520\) |
| 20 | 8 | 139 | 11 | \(1/200\) |
| 20 | 8 | 208 | 15 | \(1/1720\) |

Use the [factorial allocation and coefficient guards](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#the-factorial-calculation).
In the twelve-layer window the [depth-eighteen cover](ERDOS_404_DEPTH18_UNIFORM.md#disjoint-payments)
pays through precision 29. Its 496 unused sites in layers 9 and 10
give six groups, all preserving the low two digits. In the twenty-layer
window the first anchor lists in layers 13 through 20 precede that
cover, so it pays through precision 37. The extra layers add sixteen
groups disjoint from both anchor lists. Take the groups in table order
in the linked calculation. In each group the literal vectors have
radius \(R\), vanish through local precision \(j+17\) and have
derivative divisible by \(p^{j-1}\) in layer \(j\). Since \(j\le20\),
the local modulus \(p^{j+18}\) divides \(p^{38}\). The distinct final
digits from the vectors, their negatives and zero therefore survive
at every such boundary, including those of higher valuation. Translating
the coefficients by \(R\) realizes these digits in a single fibre
of \(2R V_i\).

Apply (6) at \(h=3\) in each two-digit class in the first case.
Apply (6) globally at \(h=10,14\) in the second. For each of the
latter bounds choose an eight-digit class reaching the global fraction.
The unused second anchor lists pay the difference to any requested
eight-digit class. Fixing **one** such payment translates the entire
chosen class bijectively and preserves the witnessed counts.

The [checker](verify_erdos404_fibre_defects.py) imports the
[coefficient and anchor checks](verify_erdos404_depth19_virtual.py)
and rereads the [integer vectors](erdos404_depth19_virtual.txt).
It encloses the two endpoint roots of each chord in rational intervals
of width \(10^{-9}\). For current arguments at least one, the formula
\(\ell_i(x)=f_i(1)+(x-1)(f_i(h)-f_i(1))/(h-1)\) lets it propagate a
lower bound on \(F(1)\) and an upper bound on \(F(s)\), using
nonnegative enclosed slopes. It checks each strict comparison in (6)
by integer arithmetic.

As a separate regression test, the checker verifies the one-step
inequalities (1) and (7) at \(d=1,2,3\), with
\(u=1/(p+1),1/2,(p-1)/p\) and all integer caps from 2 to \(p\),
for all input covers and nonempty shift sets up to translating
each to contain zero. This tests 50,176 set pairs for
\((p,q)=(3,3)\) and 253,952 for \((5,2)\).
For (7) it rounds the right-hand roots upwards to multiples
of \(10^{-9}\), using exact powers to detect equality.
Run from the repository root with Python 3.10+
and the standard library.

~~~sh
python3 research/factorial/verify_erdos404_fibre_defects.py
~~~

### Limit of the result

The distinction between (2) and (6) matters here. In the 22 groups,
\(\sum_i1/d_i<17/20\). Each base in the product in (2) is at least
\(u\), and the ratio preceding the product is at least \(u^{1-t}\).
Hence (2) alone gives no saving for any \(t\ge2\) in this allocation.
The cap in (7) lets (6) work with the available short lists.

The last row supplies fifteen choices of the **one** new digit at
many labels. A prescribed label can still be exceptional. The
[example with modified weights](ERDOS_404_VIRTUAL_SUMSET_GROWTH.md#why-the-exact-later-digits-matter)
explains why the virtual fibres in this finite allocation alone cannot
exclude a singleton there.

For the induction, \(\log_p L\le\sum_i1/d_i\). A single repeated
cover at large cost contributes very little. We still need actual
disjoint groups with sufficient aggregate gain and a compatible
payment at the same precision, or a stronger argument at the
requested labels. This must work for every divisible boundary,
with all inherited site exclusions and a finite bridge from the
[verified base through depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md).
Neither uniform depth nineteen nor \(f(1,257)=\infty\) follows.

## How much gain can disjoint factorial sites supply?

**Theorem (Uniform packing bound for repeated factorial fibres).**
Fix \(p\) and \(0<\eta<1/2\). Let \(p^r\mid N>0\), \(1\le W<N\)
and \(D=J(N-1)-J(N-W)\), where \(J(n)=v_p(n!)\).
Use \((N-W)!\) units with \(q=p^{D+r-1}\).
Let the \(V_i\) be supported on pairwise disjoint sets of sites
in \([N-W,N)\), with the repeated fibres specified at the start.
Uniformly in \(N,W\) and the site sets, as \(r\to\infty\),
\[
 \log_p L \ \le\ \frac{W}{H}+O_p(W/r+\log(H+1)),
 \qquad H=\left\lfloor\frac{\eta\log r}{\log\log r}\right\rfloor . \tag{8}
\]
In particular \(\log_p L=o(W)\) whenever \(W\ge r\).
The result allows interlaced groups, arbitrary mask subcatalogues
and any repetition costs. A fixed translation of a catalogue has
no effect on the bound.

The starting point is [localization of sparse factorial switches](ERDOS_404_FACTORIAL_SUMS.md#localization-of-sparse-switches).
Here the integer coefficients can grow, a specialized polynomial
can vanish, and the interval can exceed every polynomial in \(r\).
For a long interval we count exceptional **sites in that interval**
by interpolation. We never discard a boundary.

Discard \(K_i=1\). Two distinct lifts of a common label in
\(d_iV_i\) give by subtraction an integer relation on \(k\) sites
of that group with nonzero coefficients bounded by \(d=d_i\)
in absolute value. Its unnormalized factorial sum has valuation
\(J(N-1)+r-1\). The groups with \(kd>H\) contribute at most
\(\sum_i 1/d_i\le W/H\) over those groups, by disjointness.
Consider the remaining ones, with \(kd\le H\).

Write the indices of a relation as \(n+t_j\) with
\(0=t_1<\cdots<t_k\), put \(w=N-n\), and define
\[
 P_i(X)=\sum_{j\le i} c_j\prod_{a=1}^{t_j}(X+a).
\]
After dividing by \(n!\), the full sum is divisible by \(p^{r-1}\).
For \(i<k\) all later terms have valuation at least
\(\lfloor t_{i+1}/p\rfloor\) in these units. Thus
\[
 v_p(P_i(n))\ge
 \min(r-1,\lfloor t_{i+1}/p\rfloor),\qquad
 v_p(P_k(n))\ge r-1.                                            \tag{9}
\]

Put \(a=\lceil(\log r)^2\rceil\), \(B=2pa\). Then
\(B^H=r^{2\eta+o(1)}=o(r)\).
Some prefix must satisfy
\[
     t_i+1\le B^{i-1},\qquad v_p(P_i(n))\ge a(t_i+1).           \tag{10}
\]
Indeed, starting with \(t_1=0\), at a prefix within the stated
size bound the right side is at most \(a B^{H-1}<r-1\) for large
\(r\). Failure of the valuation test there implies by (9) that
\(t_{i+1}+1\le B(t_i+1)\), or gives a contradiction at the last
prefix.

If \(W\le p^a\) and \(w>d+1\), every prefix at \(-w\) is nonzero.
It equals \(c_1\) modulo \(w-1>|c_1|\). Also
\[
      |P_i(-w)|\le kd\,w^{t_i}<p^{a(t_i+1)} .
\]
But \(P_i(n)\equiv P_i(-w)\bmod p^r\), contradicting (10).
The remaining groups start at distinct distances \(w\le d+1\le H+1\).
Their total contribution is at most
\(\sum_{w=1}^{H+1}1/\max(1,w-1)=O(\log(H+1))\).

If \(W>p^a\), consider every possible prefix in (10). For a
polynomial of degree \(t=t_i>0\) the leading coefficient is
\(c_i\), nonzero of absolute value at most \(H<p^a\).
The integers \(n\) with \(p^{a(t+1)}\mid P_i(n)\) occupy at most
\(t\) residue classes modulo \(p^a\). Otherwise take \(t+1\) such
integers in distinct classes. Lagrange interpolation expresses
the leading coefficient as a sum of the values divided by products
of \(t\) differences, each difference of valuation at most \(a-1\).
Every summand has valuation at least \(a(t+1)-t(a-1)\ge a\), a
contradiction. The degree zero case is impossible directly.

All offsets in (10) are below \(r\). There are at most
\(H(2Hr)^H=\exp(o((\log r)^2))\) prefix polynomials, by listing
their offsets and coefficients. For each polynomial at most
\(r(W/p^a+1)\le 2rW/p^a\) starting sites are possible in this
particular interval. Even their union has size at most \(W/r\)
for sufficiently large \(r\). Since the groups have different
starting sites and each contributes at most one, this proves (8).

**Corollary (A gap at the wide carry cut).**
The guaranteed counts in the [wide carry construction](ERDOS_404_WIDE_CARRY_REPAIR.md#many-different-matched-requests-in-every-projected-class)
alone cannot pass (2) at the full predecessor precision, regardless
of the choice of disjoint factorial groups in the suffix.

Indeed let \(W\) now denote the suffix length \(N-C\) there. On
the indicated cuts \(W=\Theta(U_r)\), \(U_r\asymp p^r/r^4\).
The predecessor label group has order \(q=p^{D+r-1}\), with
\(D=J(W-1)=W/(p-1)+O_p(\log W)\) since \(W<p^r\).
The guaranteed number \(p^h 2^{0.91m}\) of distinct requests
has logarithm \(O_p(r+\sqrt{U_r/r})=o(W)\), even counting all
\(p^h\) projections. Rounding the per-class count up makes no
difference to this estimate. The guaranteed fraction is therefore
\(p^{-W/(p-1)+o(W)}\). But every \(B_t(u)\) in (2) is at least
\(1/L\ge p^{-o(W)}\) by (8). Restriction to one of the indicated
projected classes, when the groups preserve it, cancels \(p^h\)
from both counts and leaves the same comparison.

This separates a limitation of the estimate from a limitation of
the masks. The request theorem gives a lower bound, so the actual
requests might be much more numerous. Also, even a small set of
requests can escape the defects if their locations are controlled.
The comparison leaves open an argument using their translated
sumset structure, a different cut, or information on the actual
predecessor witnesses.
