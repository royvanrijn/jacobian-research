# Expansion after one matched factorial payment

At \(p=257\) fix the boundary, the lower target and any set of
compatible earlier carries. Under the earlier binary covers, one
terminal mask expands that set whenever its logarithmic deficit
exceeds \(r^{0.63+o(1)}\) digits. For instance the estimate still
gives a strict gain at deficit \(r^{2/3}\). The
[critical box estimate](ERDOS_404_ADAPTIVE_PREFIX.md#a-collision-gain-with-the-earlier-probabilities-fixed)
requires a deficit on the scale of \(r/\log r\) for its guaranteed
gain. The box estimate is stronger for many sparser inputs.

The key is to prove expansion **before** continuing to the next
factorial block. Within one block three groups can pass a running
residue between them. This realizes a long signed sum using
differences of masks at exactly the same request. The sumset
inequality is applied within that block. Later blocks may receive
different requests from all the different masks. A count in
successive quotients retains the expansion without requiring
two histories ever to agree again.

## Statement at one boundary

Use the [matched high moment hypotheses and allocation](ERDOS_404_MATCHED_HIGH_MOMENTS.md#statement).
Write \(R_0=19,\ R_{i+1}=R_i^3,\ R=R_i,\ R\le r<R^3\).
Assume all-label binary coverage through \(R-1\) at all divisible
boundaries in the [polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Let \(r\) be sufficiently large and \(p^r\mid N>0\). Use either
the displayed power width or the shorter aligned width below.
In the notation
\[
 \begin{split}
 W_0&=p^{1+\lceil\log_p(4r/\log_p r)\rceil},\qquad A=N-W,\qquad
 D=v_p((W-1)!),\\
 0&\le s\le r^{0.07},\qquad
 q=p^{D+s},\qquad M=p^{r-s},\qquad Q=qM .
 \end{split}
\]
take \(s\) integral. One can use \(W=W_0\) or an aligned
\(W\sim r/\log_p r\) chosen from the same partition. Both have
\((W-1)!\ge Q\). Use all sites in \([A,N)\) with weights
\(i!/A!\). For \(0\le b<q\), write \(S_b\subseteq\mathbb Z/M\)
for the high parts \(z\) of binary sums \(b+qz\bmod Q\).
Use \(e=1/(20W)\).

**Theorem (Expansion of every input set at one matched label).**
There is \(E=E(r)\le r^{0.63+o(1)}\), independent of \(N,b,s\)
and the input, such that every nonempty \(X\subseteq\mathbb Z/M\)
satisfies
\[
 |X+S_b|\ \ge\ |X|^{1-e}(M p^{-E})^e .                         \tag{1}
\]
This includes higher divisibility of \(N\). The choice from \(S_b\)
uses each factorial site at most once. We give the proof below.
Taking the maximum with \(|X|\) is always permitted.

Two consequences are useful for distinguishing a one-mask
payment from a sum of analytical copies.

**Corollary (A contraction for prescribed earlier probabilities).**
Take any law on compatible earlier choices, disjoint from the
terminal sites. After paying the digits below \(A!\) and dividing
by the actual multiplier into \(A!\) units, write its carry as
\(y+qx\bmod Q\) with \(0\le y<q\). Put
\[
 w_y=\Pr(y),\qquad \eta_y=\operatorname{law}(x\mid y),\qquad
 D_*=\left(\sum_{y:w_y>0} w_y\sqrt{C(\eta_y)}\right)^2,\qquad
 C(\eta)=\sum_x\eta(x)^2 .
\]
For every prescribed \(b_*\bmod q\), a conditional choice of
one legal terminal mask preserves the entire earlier law, pays
\(b_*\) and gives an output high law \(\mu\) with
\[
        \log_p(M C(\mu))\le
        \min\{\Delta,(1-e)\Delta+e E\},
      \qquad \Delta=\log_p(M D_*).                               \tag{2}
\]

Indeed the [minimum collision proof](ERDOS_404_ADAPTIVE_PREFIX.md#from-sums-with-repetition-to-a-single-legal-continuation)
uses just \(|X+S|\ge |X|^{1-1/k}L^{1/k}\) from its equation (3)
onwards. Apply it with \(k=20W\), \(L=M p^{-E}\) and
\(S=S_{(b_*-y)\bmod q}\) on each row. This gives
\(C_{\rm out,y}\le C(\eta_y)^{1-e}L^{-e}\). A fixed choice
also permits \(C_{\rm out,y}=C(\eta_y)\).
Use the better bound in each row. The carry of the two lower
representatives only translates that row. The triangle inequality
in \(\ell^2\), then concavity of \(t^{1-e}\), bound
\(\sqrt{C(\mu)}\) by both \(\sqrt{D_*}\) and
\(D_*^{(1-e)/2}L^{-e/2}\). These choices use no reassignment of
probability between rows.

**Corollary (Almost full logarithmic size with linearly many sections).**
At the same boundary, for any sequence of \(k\) lower labels
including repetitions,
\[
 \log_p\frac{M}{|S_{b_1}+\cdots+S_{b_k}|}
                \le E+(r-s)(1-e)^k.                             \tag{3}
\]
For \(k=\lceil20W\log r\rceil=O_p(r)\) the right side is at
most \(E+1\), with natural logarithm in \(k\). Start at the
singleton zero and iterate (1). The columns in (3) are copies
for counting only. For comparison, the
[Fourier moment estimate](ERDOS_404_MATCHED_HIGH_MOMENTS.md#statement)
gives the same order of logarithmic loss by collision at the power width with
\(K=\lceil W^2(\log W)^8\rceil\) copies for a single repeated
label at \(s=0\). Counting site uses gives at most \((k+1)^W\)
sums in (3), so \(k\ge r^{1-o(1)}\) is necessary for loss
\(o(r)\) if the width is chosen asymptotic to \(r/\log_p r\).
For the power width \(W\) this count only gives
\(k+1\ge p^{(r-s-o(r))/W}\).

## A signed sum at a fixed request

In an unmarked block of the
[four-group construction](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request)
use full sites. Let \(g\) be the block precision and \(a\) the
startup precision. The first \(z=O_p(\log W)\) physical sites
are the startup. The remaining sites are called active. All
active sites have values divisible by \(p^a\). The following
are the local facts needed, for **each** block request
\(b'\bmod p^g\).

* Split the four groups' startup labels as \(c_1,\ldots,c_4\)
  modulo \(p^a\) adding to \(b'\) there. Each label has a
  startup witness using just its group's sites.
* On each of groups 1, 2 and 3 there is a binary mask of
  **every** value modulo \(p^g\) above the chosen \(c_j\).
  The groups are the template pairs \((0,1),(2,3),(6,7)\)
  in that proof. The remaining sites form group 4.

These are precisely the heavy startup split and positivity on
every lift in the cited proof. In particular no second copy of
a cover at a marked jump is assumed.

**Lemma (Passing a residue through the groups).**
Give the sites values in any abelian group with a homomorphism
to \(\mathbb Z/p^g\) yielding their block labels. Let \(S\) be
the set of values of masks at \(b'\). Suppose
\(\sum_i n_i v_i\) is supported on the active sites with values
\(v_i\), has zero block label, and \(|n_i|\le l\) for integers
\(l\ge1\). Then
\[
                  \sum_i n_i v_i\ \in\ (4l+3)(S-S).             \tag{4}
\]
The right hand side is the sum of \(4l+3\) copies of the
difference set.

**Proof.** Write the sum as at most \(l\) differences of active
masks in each group, ordered in four runs by group. This just
deals positive and negative copies of each site into distinct
slots of their respective signs. Write a step as \(P^+-P^-\).
In a run probing group \(i\) choose a carrier \(j\ne i\)
among the first three groups. For each
\(u\in p^a\mathbb Z/p^g\) choose once a mask \(W_j(u)\)
in group \(j\) with label \(c_j+u\), using a fixed lift of \(c_j\).
Write
\[
                     R_j(u)=W_j(u)-W_j(0)
\]
for the difference of the two **values**. Let \(u\) be the
running label before the step and \(u'\) the label afterwards.
The expression
\[
                 P^+-P^-+R_j(u)-R_j(u')                         \tag{5}
\]
belongs to \(S-S\). Use \(W_j(u)\) and \(W_j(u')\) on the two
sides and the same startup witness in the probe group. The two
labels are equal. A third group among the first three, different
from \(i,j\), can pay the common remaining lift to \(b'\) with
the same mask on both sides. Use the fixed startup witness on
the remaining group. All choices are disjoint within each mask.

When changing carrier from \(j\) to \(j'\), insert
\(R_j(u)-R_{j'}(u)\). This is in \(S-S\) by using
\(W_j(u)+W_{j'}(0)\) against \(W_j(0)+W_{j'}(u)\).
The unused one of the first three groups pays the common lift,
with group 4 fixed at its startup. There are at most three such
changes. The extra terms telescope, since the path begins and
ends at label zero and \(R_j(0)=0\). Padding with zero
differences proves (4).

## The factorial contribution of an unmarked block

At successive sites in the block let the distances used by
the next multiplication be \(d_1,\ldots,d_m\). These are
consecutive positive integers in decreasing order, each at most
\(W\). In block units put
\[
 P_0(T)=1,\quad P_i(T)=\prod_{\ell=1}^i(T-d_\ell),\qquad
 L=P_m(0),\quad L'=P_m'(0),\quad g=v_p(L).
\]
The physical sites are \(i=0,\ldots,m-1\). Index \(m\) is the
next block start. Take the quotient
\[
 \Gamma=\mathbb Z^2/\langle(L,L'),(0,p^g)\rangle .
\]
Its order is \(|L|p^g\). Use each polynomial's constant and
derivative at zero as its vector. The block label is the first
coordinate modulo \(p^g\), since \(g\le D<r\).
The second coordinate will keep track of the derivative of
the change of units, as in the
[two-coordinate count](ERDOS_404_MATCHED_HIGH_MOMENTS.md#counting-a-block-with-its-derivative).

**Lemma (Many differences in the block quotient).**
For the set \(S\) of block values in \(\Gamma\) at any one
required label, with \(z\) startup sites, set \(d=10W\).
Then
\[
                 |dS-dS|\ \ge\ |L|/(2W)^z .                     \tag{6}
\]

**Proof.** Write \(v=P_z(0)\). Choose
\[
             U=\sum_{i=z}^{m-1} u_i P_i,\qquad
             0\le (-1)^{i-z}u_i<d_{i+1}
\]
with integral digits. Then \(U(0)/v\) runs through
\(0,\ldots,|L/v|-1\) by successive mixed radices. Keep only
\(p^g\mid U(0)\). Since \(p^g\mid L\), at least
\(|L/v|/p^g\) distinct first coordinates modulo \(L\) remain.
Independently choose \(Z\) a binary sum of the active \(P_i\).
There are at least \(p^g/2^z\) distinct \(Z(0)\bmod p^g\),
since adjoining the startup bits gives all labels modulo \(p^g\).

For each fixed \(U\), the vectors of \(U+TZ\) in \(\Gamma\)
have the same constant and different derivatives for these
choices. Distinct retained constants remain distinct. The exact
factorial identity
\[
                    TP_i=d_{i+1}P_i+P_{i+1}
\]
expresses the vector on active sites with coefficients of
absolute value at most \(2W+1\), dropping \(P_m\) only because
its **pair** \((L,L')\) vanishes in \(\Gamma\). The block label
is zero. Apply (4) with \(l=2W+1\), using
\(4l+3\le10W\) for large \(W\). Multiplying the two counts and
using \(|v|\le W^z\) proves (6).

## Expansion along a tree of different requests

Here is the form of the sumset argument that lets us pay as we
go. For a finite nonempty local set \(S\) in an abelian group,
the [Plünnecke–Ruzsa inequality, Petridis, Theorem 1.2 and its proof](https://arxiv.org/pdf/1101.3507v3)
gives for any nonempty finite \(Y\)
\[
      |Y+S|\ge |Y|^{1-e}|dS-dS|^e,\qquad e=1/(2d).               \tag{7}
\]
Indeed if \(\alpha=|Y+S|/|Y|\), Theorem 3.1 gives a nonempty
\(Y'\subseteq Y\) with \(|Y'+dS|\le\alpha^d|Y'|\).
For each difference fix its representing pair. Translating
that pair by each \(y'\in Y'\) gives distinct ordered pairs
in \((Y'+dS)^2\), so \(|Y'||dS-dS|\le |Y'+dS|^2\).

**Lemma (Multiplication of expansion bounds with dependent choices).**
Let \(G=H_0\supseteq H_1\supseteq\cdots\supseteq H_n\) be
abelian groups. At step \(i\) of a finite tree add one element
of \(H_i\), with a nonempty finite menu depending on all previous
choices. Suppose its image \(S\) in \(H_i/H_{i+1}\) always
satisfies
\[
                    |Y+S|\ge |Y|^{1-e} L_i^e
\]
for all nonempty finite \(Y\) there, with \(0<e<1\) fixed
and \(L_i>0\) independent of the history. Let \(\mathcal S\)
be the set of whole path sums. Every nonempty finite \(X\subseteq G\)
satisfies
\[
               |X+\mathcal S|\ge |X|^{1-e}\prod_{i<n}L_i^e .     \tag{8}
\]

**Proof.** With no steps use \(|X|\ge |X|^{1-e}\).
For the first quotient let \(a_x\) be the number of inputs in
coset \(x\). For any pair \(x,s\) with \(a_x>0,\ s\in S\),
choose one representative step of image \(s\). In output coset
\(y=x+s\) the induction hypothesis gives at least
\(a_x^{1-e}\prod_{i>0}L_i^e\) points from this choice, after
identifying the coset with the subgroup by translation. The
subtree can depend on that representative. Take the largest
bound per output coset. For \(h_x=a_x^{1-e}\), with empty
entries zero, the required sum satisfies
\[
 \begin{split}
 \sum_y\max_{x\in y-S}h_x
 &=\int_0^\infty |\{x:h_x>t\}+S|\,dt\\
 &\ge L_0^e\int_0^\infty|\{x:h_x>t\}|^{1-e}\,dt
 \ \ge\ L_0^e\left(\sum_x a_x\right)^{1-e}.
 \end{split}
\]
The last step is the triangle inequality in
\(\ell^{1/(1-e)}\) applied to the indicator functions whose
integral is \(h\). This proves (8).

## Returning to the prescribed boundary

**Proof of (1).** Use the partition for the
[four-group construction](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request)
on consecutive shells \([N-pL,N-L)\) with power endpoints
from \(W_0\) down to distance
\(H=p^{\lceil0.63\log_p r\rceil+2}\). At the end keep all
\(H\) sites for a single payment. This adjustment of the terminal
length permits \(s\le r^{0.07}\). Indeed
\(s+1<R\) and its cap is at most \(p(s+1)^9\). This fits for large \(r\)
and costs \(O_p(r^{0.63})\) sites.
Use the earlier cap for depth \(s+1\) and truncate to \(s\).
As in the [terminal placement](ERDOS_404_MATCHED_INTERPOLATION.md#physical-allocation-and-changes-of-scale),
padding is legal since at an interior depth \(j\) the distance
to the aligned start is at least \(p^j\), and the earlier cap
fits. Use the actual residual request on each piece.

The number of unmarked blocks and the total length of marked
pieces and startups are each at most \(r^{0.63+o(1)}\) by
summing the shell estimates. Marked pieces have earlier binary
payments. For the shorter width first take the least \(w\)
with \((w-1)!/p^{J(w-1)}\ge p^r\), where \(J(n)=v_p(n!)\).
It is asymptotic to \(r/\log_p r\) by Stirling's formula and
\(J(n)\le n/256\). Move \(N-w\) towards earlier sites to a
cell boundary and, if inside a marked piece, to its start.
This costs \(O_p((\log r)^9)\) sites by the
[aligned cut argument](ERDOS_404_CRITICAL_MOMENTS.md#integer-carries-at-every-moment-order).
Unmarked blocks can be split at cell boundaries because the
cost bound holds on subintervals and the startup applies to
any nonempty run of cells. The unit factorial is nondecreasing,
so either width has \(L_*=(W-1)!\ge Q\). Also
\(D=O_p(W)=o(r)\) and \(Q\mid p^{2r}\) eventually.

Use the additive group
\[
                       G=\mathbb Z\oplus\mathbb Z/p^D .
\]
At a piece start let \((V,V')\) be the constant and derivative
of the factorial multiplier from \(A!\) in the boundary
variable. Initially this is \((1,0)\). The subgroup for (8) is
\[
         H(V,V')=\{(Vc,V'c+Vt): c,t\in\mathbb Z\}\subseteq G .
\]
The endpoint for the last piece is \(N-1\), without multiplying
by \(N\). The site \(N-1\) itself is included in the terminal
menu. Multiplication by a block pair \((L,L')\) changes the
starting pair to \((VL,V'L+VL')\). The quotient of the two
subgroups is exactly \(\Gamma\) in the block units. Indeed
the kernel of \((c,t)\mapsto(Vc,V'c+Vt)\) is generated by
\((0,p^{D-v_p(V)})\), already contained in
\(\langle(L,L'),(0,p^g)\rangle\) since \(v_p(V)+g\le D\).
In particular no derivative of a preceding multiplier is
discarded.

At each unmarked block use all masks at the current block request.
Their images satisfy (7) with \(d=10W\) and lower bound (6).
All choices continue by subtracting the actual sum, dividing
by the next multiplier with its unit and paying the next
request. The evaluation of each weight in block units through
precision \(g\) is its constant, including for higher divisibility
of \(N\). Use \(L_i=1\) in (8) on the marked and final pieces.
On every unmarked block take \(L_i=|L|/(2W)^z\).
The product of all absolute ratios is \(L_*\).
Discarded sites cost at most \(\log_p W\) per ratio, so
\[
                 \prod_i L_i\ \ge\ L_* p^{-E_0},
                 \qquad E_0\le r^{0.63+o(1)}.                    \tag{9}
\]

It remains to pass from the group \(G\) to actual values. The map
\[
                    \psi(c,t)=c+Nt\bmod Q
\]
is well-defined since \(p^r\mid N\). It evaluates every mask
exactly by \(Q\mid N^2\). For the given \(X\subseteq\mathbb Z/M\)
lift the set \(qX\) to **all** its preimages with
\(0\le c<T\), where \(T=Q\lceil W^2 L_*/Q\rceil\).
There are precisely \(T p^D/Q=T/p^r\) lifts per element,
by counting the constants separately for each \(t\).

The projection of the output is contained in
\(b+q(X+S_b)\). Each path changes the integer coordinate by
at most \(3L_*\) in absolute value, by summing the reciprocal
factorials. Hence each projected point has at most
\[
            (T+6L_*+Q)/p^r\le (1+7/W^2)T/p^r
\]
output lifts. Using (8) and (9) gives
\[
 |X+S_b|\ge
   \frac{|X|^{1-e}}{1+7/W^2}
   \left(\frac{L_*p^r}{T}p^{-E_0}\right)^e .
\]
Since \(T\le(W^2+1)L_*\) and \(M\le p^r\), (1) follows
with \(E=E_0+\log_p(W^2+1)+20W\log_p(1+7/W^2)\),
increasing to a common bound for the widths and partitions.
Using an interval of many periods here matters. A fixed factor
lost **outside** the power \(e\) could cost order \(W\) digits
in (1).

## A test below the loss in the global estimate

There is a way to test an earlier law even if \(\Delta\le E\).
It uses the actual variation within a block quotient. It does
not subtract a worst-case loss for all the other pieces.

Inside an unmarked block move the start of the active range
forward from \(z\) to the next physical index divisible by
\(p^{\lceil10\log_p a\rceil+2}\), keeping an aligned index.
Call the new offset \(z'\) and omit the test if it reaches or
exceeds the block end. This move costs \(O_p(a^{10})\) sites.
Write \(v=P_{z'}(0),\ v'=P_{z'}'(0)\) and \(f=v_p(v)\).
In \(\Gamma\) let \(K\) be the image of
\[
             (vc,v'c+vt),\qquad c,t\in\mathbb Z,\qquad
                                      p^{g-f}\mid c .
\]
This subgroup has order \(|L/v|\). In fact the image without
the divisibility condition has order \(|L/v|p^{g-f}\) by
the same quotient calculation as in (9), and its first
coordinate modulo \(p^g\) has order \(p^{g-f}\).

In the proof of (6) use \(z'\) in place of \(z\).
Now \(Z(0)\) hits **all** multiples of \(p^f\bmod p^g\).
For a jump of depth \(j\le a\) in the shortened interval,
its distance from the newly aligned start is at least
\(\min(p^j,p^{\lceil10\log_p a\rceil+2})\), at least
the earlier width cap \(U_j\). Here \(U_1=p\) and for \(j\ge2\)
use \(U_j\le\min(p^j,pj^9)\). Select the covers backwards
from the block end, and pay forwards. Actual block
constants give the same residues since \(g<r\).
There are precisely \(|L/v|/p^{g-f}\) retained constants
and \(p^{g-f}\) derivative choices per constant. All the
pairs lie in \(K\), by their common factor \(P_{z'}\)
and zero block label. Thus \(dS-dS\) contains all of \(K\).

Fix a legal prefix of this block in the payment tree at \(b\).
For each \(k\in K\) take the corresponding \(d\) local
differences and complete the two sides of each difference
separately to full masks at \(b\), with the same prefix.
Let \(h_k\) be the sum of those full differences in \(G\).
It belongs to the subgroup \(H_i\) at this block and has
image \(k\) modulo the next subgroup \(H_{i+1}\) because
all later changes lie in \(H_{i+1}\). Its integer coordinate
has absolute value at most \(6dL_*\). There is no assumption
on the later labels on opposite sides.

Given a law \(\xi\) on the high group and a positive multiple
\(T\) of \(Q\), lift \(qx\) for \(x\sim\xi\) uniformly as in
the proof of (1) with \(0\le c<T\). Reduce this law modulo
\(H_{i+1}\), obtaining \(\lambda\). Write \(U_K\) for uniform
measure on \(K\) inside \(G/H_{i+1}\), using the block
identification. Define
\[
       B_i(\xi,T)=\|\lambda-\lambda*U_K\|_{\rm TV},\qquad
       \|\alpha-\beta\|_{\rm TV}=\tfrac12\sum_x|\alpha(x)-\beta(x)|.
\]
This statistic depends only on the input, the block and the
boundary. It averages the failure of uniformity within the
\(K\)-cosets with their own probabilities.

**Proposition (A necessary local invariance for small expansion).**
For any tested block, if \(\xi\) is uniform on \(X\) then
\[
   \frac{|X+S_b|}{|X|}-1
       \ \ge\ \left(\frac{B_i(\xi,T)}d-\frac{6L_*+Q}{T}\right)_+ . \tag{10}
\]
For a probability law \(\eta\) put \(\xi(x)=\eta(x)^2/C(\eta)\).
Let \(C_*\) be the minimum collision after adding one element
of \(S_b\) conditionally on the input \(x\sim\eta\). Then
\[
  1-\frac{C_*}{C(\eta)}
    \ \ge\ \frac14\left(\frac{B_i(\xi,T)}d-
                              \frac{6L_*+Q}{T}\right)_+^2 .       \tag{11}
\]

**Proof.** For \(s_1,s_2\in S_b\), the two translates of \(X\)
lie in \(X+S_b\). For uniform \(\xi\) their total variation
distance is at most \(|X+S_b|/|X|-1\). In the second case the
equal mixture of the two translates of \(\eta\) is feasible.
Its collision is \(C(\eta)-\|\eta_1-\eta_2\|_2^2/4\), where
the subscripts denote translates. Factoring the difference
of squares and using Cauchy–Schwarz bounds the total variation
of the corresponding translates of \(\xi\) by
\(2\sqrt{1-C_*/C(\eta)}\).

Each full difference in \(h_k\) projects under \(\psi\) to
\(q(s_1-s_2)\). Translation of the lifted law by one such
difference agrees with lifting the translated input, except
for the ends of the interval of constants. The total variation
cost is at most \((6L_*+Q)/T\). Indeed for each derivative
coordinate at most \(6L_*/Q+1\) of the \(T/Q\) constants
in one progression leave the interval. Use the triangle
inequality for the \(d\) differences, then project and average
over \(k\). This proves both inequalities. In particular any
excess in (11) gives a gain on a row of the prescribed earlier
law without a matching loss at any other block. There is no
uniform positive lower bound for this excess proved here.

## How far this reaches

For \(\Delta=r^{2/3}\), (2) saves at least a constant times
\(r^{-1/3}\log r\) digits in logarithmic collision. This
positive saving tends to zero. At \(\Delta\) of order \(r\)
it saves order \(\log r\), where the earlier box estimate can
save more. The power \(0.63\) in the loss here comes from
omitting all marked pieces and paying for all startups in (9).
The local alternative (11) asks whether some accessible block
detects the actual earlier concentration even at smaller deficits.

Neither (2) nor (3) rules out a missing requested digit.
Even a uniform law on \(M-1\) residues has logarithmic
deficit only \(\log_p(M/(M-1))\). In (3) there is no permission
to add the same physical set repeatedly in an actual factorial
sum. The [verified base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
still needs a finite bridge and a uniform binary induction.
