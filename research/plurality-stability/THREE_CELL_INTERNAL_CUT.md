# Every piece of a maximizing cell must communicate with the rest

Let \(0<r<1\) and let \(A\) be any balanced three-cell Gaussian
noise-stability maximizer in any finite dimension \(d\ge2\).
Use standard Gaussian observations \(X,Y\) with correlation \(r\).
Write
\[
 P_r(U,V)=\Pr(X\in U,Y\in V),\qquad L_r(U)=P_r(U,U^c).
\]
Choose any cell \(A_i\), any measurable \(S\subset A_i\) of Gaussian
mass \(0<m\le1/6\), and put \(B=A_i\setminus S\).
For the other two labels write \(C_j=P_r(S,A_j)\) and
\(C_k=P_r(S,A_k)\). Then
\[
 \boxed{\quad P_r(S,B)>
            \frac{L_r(S)}{54}+\frac{|C_j-C_k|}{3} .\quad}        \tag{ILC1}
\]
Thus every split of a cell into two parts of positive mass sends
a definite fraction of the escape probability of its smaller
part to its larger part. Even an arbitrarily fine split is
allowed. A piece mainly exposed to one rival has to send more.

This concerns actual maximizers. It uses no slope inequality,
closeness to a simplex, bounds on the location of \(S\), or
interface assumptions. The geometric consequence below is
connectivity after an explicit enlargement in the active plane.
The enlargement still allows small gaps.

## Use the two binary endpoints to price finite changes

Write \(N(A)=1-S_r(A)\), \(T\) for the regular simplex, and
\(F(z)\) for the two-label disagreement of a halfspace of mass
\(z\), counting both orders. For either rival \(j\), recolor
all of \(S\) with \(j\). The exact gain in agreement is
\(2(C_j-P_r(S,B))\). In place of a mass correction, bound the
gain by interpolating the *optimal value* in the masses.

Indeed, let \(a=(1/3,1/3,1/3)\), \(b=a+(e_j-e_i)/3\).
The new mass vector is \((1-3m)a+3m b\). By the
[strong convexity of the volume value](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#strong-convexity-across-positive-masses),
\(\mathcal V_r(q)-(1-r)|q|^2\) is convex. The value at \(a\)
is \(1-N(A)\), and at \(b\) it is \(1-F(1/3)\) by
[Borell's inequality, Mossel–Neeman Theorem 1.1](https://arxiv.org/pdf/1210.4126).
The chord extends to the boundary. Relabeling sets of total
mass at most \(\|q-q'\|_1/2\) changes the quotas from \(q\)
to \(q'\) and changes agreement by at most \(\|q-q'\|_1\).
Since \(|b-a|^2=2/9\), this gives
\[
 2(C_j-P_r(S,B))\le
  3m[N(A)-F(1/3)]-2(1-r)m(1/3-m).
\]
Use the larger of the two gains. Since
\(C_j+C_k=L_r(S)-P_r(S,B)\), this proves
\[
 L_r(S)+|C_j-C_k|-3P_r(S,B)
   \le 3m[N(A)-F(1/3)]-2(1-r)m(1/3-m).                          \tag{ILC2}
\]
This exact constraint applies up to \(m=1/3\).
The lower supporting price bound (VV8) alone would give the
wrong direction. Here strong convexity bounds every intervening
value from **above** by the corrected endpoint chord.

This uses the [finite island deletion](THREE_CELL_FINITE_LABEL_ISLAND.md#exact-gain-repair-and-averaging-over-the-rivals)
on the original assignment. Both alternative labels are retained.
The [auxiliary exchange comparison](THREE_CELL_BALANCED_AUXILIARY_ISLAND_EXCLUSION.md#an-exactly-balanced-two-state-competitor)
uses the same physical pair probabilities and pays for a Gaussian
gate. Neither local repair nor a gate occurs in (ILC2).

## A uniform margin from two scalar endpoints

We prove, with \(r=\cos\theta\),
\[
 N(T)<F(1/3)+\tfrac{17}{18}F(1/6)+(1-r)/9.                    \tag{ILC3}
\]
The three rays give \(N(T)\le3\theta/(2\pi)\).
In the simplex plane each ray lies in the shorter angular arc
between the observations with probability \(\theta/(2\pi)\).
Indeed the two rays of a fixed line together count exactly the
sign disagreement of its normal projections, of probability
\(\theta/\pi\) by planar rotation of two independent Gaussians.
Any label change crosses a ray.

The halfspace formula is
\[
 F(z)=\frac1\pi\int_0^\theta
       \exp\left(-\frac{\Phi^{-1}(z)^2}{1+\cos t}\right)dt .
\]
For the formula, integrate the bivariate Gaussian probability
derivative as in [SW12](THREE_CELL_MOVING_BINARY_COMPARISON.md#paying-for-the-unbalanced-binary-masses).
For concavity, \(F'(z)=2(2\Phi(k\Phi^{-1}(1-z))-1)\) with
\(k=\sqrt{(1-r)/(1+r)}\). Use
\(|\Phi^{-1}(1/3)|<.431,\ |\Phi^{-1}(1/6)|<.968\).
For \(0\le x\le1\) put
\[
 H(x)=e^{-.431^2/(1+x)}
       +\tfrac{17}{18}e^{-.968^2/(1+x)}
       +\tfrac\pi9\sqrt{1-x^2}.
\]
Each exponential is concave, since the second derivative of
\(e^{-b/(1+x)}\) has the sign of \(b-2(1+x)\) for \(b>0\).
The last term is concave too. Both \(H(0)\) and \(H(1)\)
exceed \(1.502\). Integrate \(H(\cos t)>1.5\) from \(0\) to
\(\theta\) and divide by \(\pi\) to get (ILC3).

Finally, Borell and the chord from zero to \(1/6\) give
\(L_r(S)\ge F(m)/2\ge3mF(1/6)\). Since \(N(A)\le N(T)\)
and \(2(1/3-m)\ge1/3\), the right side of (ILC2) is strictly
less than \((17/18)L_r(S)\). This proves (ILC1).

## Connecting the support at the noise scale

Use the planar representative supplied by
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Here \(h=\sqrt{1-r^2}\). For every split as above we have
\[
 P_r\left(X\in S,\ Y\in B,\
       |X-Y|< 5h+h^2(|X|+|Y|)\right)> L_r(S)/60 .              \tag{ILC4}
\]
Here and below probability with an event as argument uses
the joint law, as opposed to \(P_r(U,V)\) for a pair of sets.

First suppose \(r<.899\). Then \(L_r(S)\ge(1-r)m(1-m)\)
by the Hermite expansion of \(1_S-m\). On the complementary
distance event, \(|Y-rX|\ge5h\), since \(1-r\le h^2\).
The probability with \(X\in S\) is at most \(me^{-25/2}\)
by the planar Gaussian tail. This is less than \(L_r(S)/540\).

When \(r\ge.899\), absolute tail bounds can lose a factor of
order \(1/h\). Compare instead with \(z=2r^2-1\).
The ratio of the two planar joint Lebesgue densities is
\[
 4r^2\exp\left(
   -\frac{1+2r}{8h^2}|x-y|^2
   +\frac{(1+2r)h^2}{2r^2(1+r)^2}
                     \left|\frac{x+y}{2}\right|^2\right).
\]
This follows in midpoint and difference coordinates.
The positive coefficient after dividing by \(h^2\) is below
\(.52\). On the complementary distance event,
\(|x-y|^2\ge25h^2+4h^4|(x+y)/2|^2\). The ratio is at most
\(4e^{-25(1+2\cdot.899)/8}\). Also \(L_z(S)\le2L_r(S)\)
by the union bound along a Gaussian rotation through angles
\(0,\theta,2\theta\). Thus the far contribution to \(P_r(S,B)\)
is again less than \(L_r(S)/540\). This proves (ILC4).
This use of the doubled angle follows the
[relative gap argument FI3](THREE_CELL_FINITE_LABEL_ISLAND.md#relative-interaction-across-a-gap).

Let \(K_i\) be the closed support of \(1_{A_i}\gamma_2\).
The open set
\[
            \bigcup_{x\in K_i} B_{(5/2)h+h^2|x|}(x)             \tag{ILC5}
\]
is connected. Otherwise divide the centers by one component
and its complement. Both groups have positive label mass,
because the components are open and every neighborhood of
a center has positive label mass. Choose the smaller group
for \(S\), ignoring the null set off the support. A pair
in (ILC4) has intersecting open balls, a contradiction.
For a bounded interior piece inside \(B_R(0)\), for instance,
an empty annulus separating that label into two positive
pieces cannot have width at least \((5h+2h^2R)/(1-h^2)\).
Indeed the larger of the two radii is at most \(R+|x-y|\)
for endpoints on opposite sides. The split in this argument
may take the smaller mass on either side of the annulus.

## A sharper statement in a single projection

Let \(s(x)=v\cdot x\) for any unit vector. Suppose, up to null
sets, the smaller piece \(S\) lies in \(s\ge b\). Take
\(a<b\) such that
\[
                   b-a\ge3h,\qquad rb-a\ge3h.
\]
Then
\[
            P_r(S,B\cap\{s>a\})> L_r(S)/150 .                  \tag{ILC6}
\]
Indeed for \(x\in S\) translate every \(y\) with \(s(y)\le a\)
by \(3hv\). The image stays outside \(S\) up to null sets,
and the conditional density increases by at least
\(\exp(3^2/2)\). Thus \(P_r(S,\{s\le a\})\le e^{-9/2}L_r(S)\).
Apply (ILC1). The argument works in any dimension. In particular
if \(S=A_i\cap\{s\ge b\}\), it forces strictly positive
label mass in the intervening slab. Reflection treats the
other orientation. There is no bound on transverse coordinates.

For a concrete consequence, take \(r\ge.899\). In the notation
of [SW11](THREE_CELL_MOVING_BINARY_COMPARISON.md#agreement-gain-and-the-distant-interaction)
let \(C_i\) be the material of the third label in the outer
cone, \(P_i=L_r(C_i)\) and \(Z_i\) its outgoing interaction
with exceptional changes of its own label. If \(P_i>0\), then
\[
                        Z_i>P_i/400 .                          \tag{ILC7}
\]
Indeed \(m_i\le.184\) as in (SW12). For \(m_i\le1/6\) use
(ILC1) directly. Otherwise \(B=A_{c_i}\setminus C_i\) has
mass between .149 and \(1/6\). Write \(C=P_r(C_i,B)\).
By (ILC1) on \(B\), Borell and \(\Phi(-1.1)<.149\),
\[
 C>L_r(B)/54\ge \frac{\theta}{108\pi} e^{-1.1^2/1.899}.
\]
On the other hand
\(P_i\le L_r(A_{c_i})+2C\le 3\theta/(2\pi)+2C<350C\).
In both cases \(C\le Z_i+10^{-8}P_i\) by the shift in
(SW11), proving (ILC7). Thus at an actual maximizing partition
with no exceptional changes, the third label is automatically
absent from each outer cone. The argument uses only the geometric
definitions and \(|p|\le.1\), without imposing (SW1).

## The sharp relative cost of arbitrary mass errors

There is a general form of the same argument. Let \(G\) be
**any** ordinary three-cell assignment of masses \(q\), including
zero masses. Put \(D=\|q-a\|_1/2\). At every \(0<r<1\) we have
\[
           N(G)\ \ge\ (1-3D/2)N(A).                            \tag{ILC8}
\]
The coefficient \(3/2\) is optimal uniformly in \(D\) since
a constant assignment has \(D=2/3\). The inequality is strict
for \(0<D<2/3\). In particular there is no restriction on
correlation, volume error, or agreement between the two
assignments as in a local [relative repair estimate](THREE_CELL_WORST_RATIO_ARMS.md#relative-repair-for-arbitrary-replacements).

To see this, write \(n(q)=1-\mathcal V_r(q)\).
Any binary quota with both nonzero masses at least \(1/3\)
has \(n(q)\ge F(1/3)\ge e^{-.431^2}\theta/\pi>N(A)/2\).
Use the halfspace formula and the ray bound above.
If only one coordinate drops from balance, write \(q\) as
the mixture of \(a\) and a binary quota of this type with
respective weights \(1-3D,3D\). If two coordinates drop by
\(u\ge v>0\), use the mixture
\[
 q=(1-3u)a+3(u-v)(0,1/3,2/3)+3v(0,0,1)
\]
in the corresponding order. Concavity of \(n\) gives (ILC8)
since \(D=u+v\) in the second case. For any mixture with
weights \(w_l\) and quotas \(q_l\), strong convexity adds
\((1-r)\sum_l w_l|q_l-q|^2\) to the lower bound. This proves
strictness also on the segment toward a pure label.

In particular, at a [minimum disagreement ratio](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
\(\alpha\), every unbalanced competitor at **any** angle obeys
\(N(G)\ge(1-3D/2)\alpha N(T)\), using the maximizer and the
simplex at that angle in (ILC8). Equivalently the infimum of
\(N(G)/[(1-3D/2)N(T)]\) over all nonconstant assignments and
all positive correlations equals the balanced infimum. Any
attainment must be balanced. The argument gives no lower bound
of one on that infimum.

The [scalar checker](check_three_cell_internal_cut.py)
verifies the constants at the endpoints and in the geometric
comparisons. The cut inequalities are analytic. The still
missing step is to control the geometry **inside** the connected
enlargements, including nearly touching components. Neither
ordinary connectedness nor the remaining global comparison
follows from (ILC1)–(ILC8) alone.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_internal_cut.py
```
