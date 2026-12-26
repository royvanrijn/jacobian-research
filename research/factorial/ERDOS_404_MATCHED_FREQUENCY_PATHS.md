# How many frequency paths must survive a missing factorial sum?

Fix the boundary and the target. For the binary induction at \(257\),
a failure forces **many different low frequency prefixes**, each with
one extension that has small phase energy on **every long suffix**
of the actual window. For example, with width \(W\) large, there
must be more than \(W^{49/256}\) such prefixes when we test all
suffix lengths from \(W^{3/4}\) through \(W\). The extension in
each case must also have appreciable signed mass after matching the
requested digits, at every tested cut. The result is conditional on
the earlier covers. It does not exclude this simultaneous obstruction.

Two features are important. Matching the earlier witnesses before
estimating an entire subtree removes the cost of the earlier window.
Also, we can set aside a pool for annihilating selected prefixes
**outside** the entire inherited terminal cover. No deletion
hypothesis on that cover is needed.

## A tree at one target

Use \(Q=p^F,\ q=p^{F-h}\) with \(1\le h<F\), and put
\(e(x)=\exp(2\pi i x)\). A frequency is fine if it is not
divisible by \(p^h\). Write \(Z\) for the value of a random
legal mask of law \(\lambda\), and
\(\widehat\lambda(k)=\mathbb E e(kZ/Q)\). Fix \(y\bmod Q\).
For \(h\le b\le l\le F\) write \(H_l=p^{F-l}\). We assume

* \(U=q\Pr(Z=y\bmod q)>0\).
* Every subset of a spare pool is legal together with every mask of
  \(\lambda\). Each site value \(w\) in the pool is divisible by
  \(H_b\) and has additive order at least \(p^h\) modulo \(Q\).
* Replacing \(y\) by \(y-x\) for any pool subset sum \(x\) leaves
  \(U\) unchanged.

At level \(l\) a node is a fine \(v\bmod p^l\), with parent given
by reduction to the preceding tested level. Use any increasing list
of levels starting at \(b\) and ending at \(F\). Define
\[
 \Phi_l(v)=\frac{1}{U}\sum_{k\equiv v\bmod p^l}
                 e(-ky/Q)\widehat\lambda(k)
 =\frac{H_l}{U}\mathbb E\left[
      1_{Z\equiv y\bmod H_l}\, e(v(Z-y)/Q)\right].                    \tag{1}
\]
The sum uses \(k\bmod Q\). The second formula follows by summing
the geometric progression. The complex values at the children add
exactly to the value at their parent. Thus one can stop at different
levels on different branches, keeping all cancellation inside each
stopped node.

**Lemma (Matched mass across every cut after deleting prefixes).**
If \(y\) is missed, erase any \(K\) or fewer roots at level \(b\),
where \(K\) is at most the pool size. In the remaining forest take
any cut meeting each path exactly once. Then
\[
                \sum_{(l,v)\text{ in cut}}|\Phi_l(v)|
                         \ \ge\ 1/V,\qquad V=p^{bK}.                \tag{2}
\]
In fact one can replace \(V\) by the minimum, over assignments of
distinct pool sites \(w_c\) to the erased roots \(c\), of
\(\prod_c 2/|1-e(cw_c/Q)|\).

Indeed inversion at \(y-x\), grouping the fine frequencies by root,
gives for every pool subset sum
\[
             0=1+\sum_{c\text{ fine mod }p^b}\Phi_b(c)e(cx/Q).
\]
The coarse frequencies together give \(U\) before division. Apply
the [signed filter](ERDOS_404_SPARSE_PHASE.md#from-phases-to-a-list-of-frequency-classes)
in complex form. For each assigned site put \(z_c=e(cw_c/Q)\)
and convolve the factors
\[
                      (\delta_{w_c}-z_c\delta_0)/(1-z_c).
\]
Here \(z_c\) is a nontrivial \(p^b\)-th root by the order
assumptions, so \(2/|1-z_c|\le p^b\). The product measure has
mass one and is supported on legal pool sums. Its transform
vanishes on the selected roots and is constant through every
root's descendants. Averaging the displayed equality against this
measure, expanding surviving roots to the cut and taking absolute
values proves (2). The erased list can be chosen after studying the
full tree of this **same** law.

For comparison, [Kunis and Nagel, Theorem 4.1](https://www.mathematik-cms.uni-osnabrueck.de/fileadmin/mathematik/documents/AG_Analysis/kunis/KuNa19.pdf)
bounds a smallest singular value for clustered nodes with a separation
condition and an order requirement \(N>2\beta^2\lambda\) in their
notation. The binary samples here have degree only one per site.
The argument above uses one distinct site per zero and requires no
cluster separation.

**Corollary (A probability on simultaneous surviving paths).**
Prune nodes with their entire subtrees by any rule for which the
first discarded nodes on paths have total absolute mass at most
\(1/(2V)\). Under failure there is a probability law on surviving
leaves assigning to every surviving node at most
\[
                 \min\{1/(K+1),\ 2V|\Phi_l(v)|\}                   \tag{3}
\]
in its subtree. In particular at least \(K+1\) different roots
have surviving extensions.

To see this, keep only nodes leading to surviving leaves. Give them
the capacities in (3). Any cut containing at least \(K+1\) nodes
at the first cap has capacity at least one. Otherwise erase the
roots of all those capped nodes. On the other roots complete the
cut using the first pruned nodes on uncovered paths. By (2) the
remaining unpruned cut nodes have absolute mass at least \(1/(2V)\).
Their capacities again sum to at least one. The least cut capacity
below a node is the smaller of its capacity and the sum of its
children's least cut capacities, with the given capacity at a leaf.
The root totals therefore accommodate one unit, which can be split
recursively down the tree. This also supplies a sufficient coverage
test if that total is ever strictly less than one.

## A pool and a single law for every suffix

Use the [all-divisible schedule and sliding-level estimates](ERDOS_404_SLIDING_LEVELS.md#a-binary-test-at-a-first-failed-depth).
Here \(p=257,\ J(n)=v_p(n!),\ R=19\cdot2^i,\ i\ge0\),
\(R\le r<2R,\ s=R-1,\ a=\lfloor R/2\rfloor,\ W=p^a\).
At **any** positive multiple \(N\) of \(p^r\) set
\[
 A=N-W,\quad w_n=n!/A!\ (A\le n<N),\quad
 D=J(N-1)-J(A)=J(W-1),\quad F=D+r,\quad h=r-s.
\]
Thus \(q=p^{D+s}\). Assume binary covers at all divisible boundaries
through \(s\) with width caps \(U_j=pj\) for \(j\le18\), and
\(U_j=p^{\lfloor R'/2\rfloor}\) in each earlier block
\(R'\le j<2R'\). As usual a cover of width \(d\) at \(Z\)
means every residue through \(J(Z-1)-J(Z-d)+j\) digits in
\((Z-d)!\) units. The [verified base](ERDOS_404_DEPTH18_UNIFORM.md)
reaches eighteen. Only the hypotheses through \(s\) are used.

Put
\[
 c=\lceil a/2\rceil,\quad P=p^c,\quad X=N-2P,\quad Y=N-P,\quad
 b=r+J(2P-1),\quad l_j=r+J(p^j-1)\quad(c<j\le a).
\]
The tested levels are \(b,l_{c+1},\ldots,l_a=F\).
In particular \(H_b=p^{J(X)-J(A)}\). These identities follow from
\(v_p(N-d)=v_p(d)\) for \(0<d\le W\), also for larger valuations
of \(N\).

**Proposition (A spare pool and suffix estimates without inherited deletions).**
There are \(\gg_p P\) pool sites in \([X,Y)\) and a disjoint
binary law satisfying the hypotheses of (1) for every \(y\).
Write
\[
   E_j(v)=\sum_{n=N-p^j}^{N-1}\sin^2(\pi v w_n/Q),\qquad \gamma=59/64 .
\]
This is well-defined modulo \(p^{l_j}\). There are nonnegative
\(L_j,B_j=O_p(P+j^2p^{\gamma j})\), independent of \(y\),
such that for every \(t\ge0\)
\[
 \begin{split}
 \sum_{v:\ E_j(v)>L_j+\delta^{-2}(B_j+t)}|\Phi_{l_j}(v)|
                       &\le e^{-t},\\
 \sum_{v:\ |\Phi_{l_j}(v)|\le \exp(-4(B_j+t)/3)}
                            |\Phi_{l_j}(v)|&\le e^{-t},
             \qquad \delta=1/(30p^3).                              \tag{4}
 \end{split}
\]
Both sums are on fine nodes. The constants in the asymptotic
estimates need not be small at the first block.

**Placement.** The cuts \(A,N-p^j,X,Y\) are safe for the earlier
caps, with \(U_s\) at \(N\). Indeed \(U_s\le P\), and for a cut
\(N-p^j\) every later interior endpoint has valuation \(d<j\)
and is at least \(p^d\) beyond the cut. For \(X\) the same argument
uses \(d\le c\), since \(2P<p^{c+1}\). At a safe left endpoint
one can pay the interval's digits up to any aligned end. Work back
from the last jump, setting aside its actual earlier cover, and
recurse up to that cover's initial site. The forward payment
subtracts each chosen mask at its actual value.

In \([X,Y)\) protect every cap ending in \((X,Y]\) at a
jump of depth \(d\ge2\). The protected length is at most
\[
 P\sum_{d=2}^{c}U_d/p^d < P/100
\]
by alignment and \(U_d\le p^{d/2}\) for \(d>18\).
The caps are whole layers. Keep the nine ordinary anchors in every
other layer and take one nonanchor there for the pool. The backward
payment still works, using only the anchors for a single ordinary
digit. The whole interval \([Y,N)\) remains available, including
the earlier terminal cover. Each pool site has order
\(p^{r+J(N-1-n)}\) between \(p^r\) and \(p^b\).

On \([X,N)\) select one legal, pool-free witness per lower label
in \(X!\) units through \(b-h\) digits. Use these uniformly and
independently of the earlier sites. Thus for **any** earlier law
giving a positive match modulo \(H_b\),
\[
                U=H_b\Pr(Z_{\rm earlier}=y\bmod H_b).
\]
The right hand side is invariant under every pool shift. At the
root, (1) is precisely a conditional expectation at this earlier
match, averaging also the independent terminal section.

**A common partition.** The intervals between successive cuts
\(N-p^a,\ldots,N-p^{c+1},X\) are partitioned separately by the
[sliding construction](ERDOS_404_SLIDING_LEVELS.md#a-binary-test-at-a-first-failed-depth).
For clarity, in a piece starting at \(N-p^j\) the scale is \(j\),
its length is at most \(p^j\), and all jumps including the right
endpoint have depth at most \(j\). There is no terminal truncation
in that piece. The total bad length, bad digits and number of good
intervals there are \(O_p(j^2p^{\gamma j})\). Here are the details
of applying the construction with the new forced endpoints.

* The piece consists of whole chunks of length \(S=p^{\lfloor j/4\rfloor}\).
  Take the safe \(p^2\)-grid cuts in first half chunks with start
  test (7) of that proof up to \(j\). The same small-cap count
  and short-test average apply in each complete chunk. With
  \(d=\lfloor j/4\rfloor\), discarding for caps of depth at least
  \(2d-1\) costs \(O_p(p^{j-d})\) in length by counting endpoints
  through the right end. Later caps cannot cross that safe end.
* For the long tests through \(j\), the nonnegative sum on this
  piece is bounded by the sum over the full aligned \(p^j\) period.
  Thus chunks without a successful cut cost
  \(O_p(jp^j p^{-21d/64})\) more in length. Force the two ends,
  charging touching intervals and intervals crossing discards as
  bad as in the sliding argument.
* The remaining intervals of cost above \(1/8\) cost
  \(O_p(Sj^2p^{43j/64})\) in length by (2) there, which applies
  to an arbitrary aligned piece of this length. Counting jumps
  adds \(O_p(j)\) per interval to a constant times length, and
  there are \(O(p^j/S+1)\) intervals. These bounds give the
  claimed exponent. For bounded small \(j\) one may mark a
  whole piece bad.

On a bad interval choose a uniform section through its own digits
using safety. On a good one take the eight independent 29-site
template laws in every layer, choosing the empty and singleton
witnesses as in the sliding proof, with fair bits on all other
sites. Make all interval choices independent. This defines a single
\(\lambda\). In the suffix starting at \(N-p^j\), let \(u_j\)
count good intervals and \(g_j\) count bad digits **before** \(X\).
Take \(L_j\) equal to the bad length there plus \(2P\), and put
\[
                         B_j=(b+g_j)\log p+u_j\log 3 .
\]
The asserted sizes follow by summing the geometric estimates and
using \(b=O_p(P)\). All logarithms are natural.

**The cost at a cut.** Each good interval of \(d\) digits has
probability at least \(1/(2p^d)\) at each label by the two-template
bound of the sliding proof. Bad sections have probability \(p^{-d}\).
This gives a positive earlier match. More precisely, writing
\(l=l_j\), pay only after the cut, conditionally on the entire
earlier choice. This gives
\[
 U\ge 2^{-u_j}H_l\Pr(Z_{\rm earlier}=y\bmod H_l),\qquad
 |\Phi_l(v)|\le 2^{u_j}|\widehat\lambda_{\rm suffix}(v)|.            \tag{5}
\]
The second inequality follows by factoring the independent suffix
out of (1). Its weights are divisible by \(H_l\). There is **no**
factor from the number of earlier intervals.

Let \(f_i(v)\) be the absolute amplitude of template \(i\) on
the good intervals in this suffix, using the full weights.
The [shifted orthogonality estimate](ERDOS_404_FREQUENCY_TREE.md)
gives
\[
 \sum_{v\bmod p^l}\prod_{i=1}^8 f_i(v)^{1/4}
                       \le p^{b+g_j}(3/2)^{u_j}.
\]
Indeed start with \(p^b\) possibilities, charging \(p^d\) for
each bad interval of \(d\) digits. For every fixed suffix
frequency a good interval contributes at most \(3/2\) by Hölder.
For each of its templates with local value \(T\), the sum of squares
over shifted lifts is at most \(p^d\Pr(T=T'\bmod p^d)\le3/2\).
The shift gives a unit phase in the collision sum and the
normalizing unit permutes the lifts.

The suffix amplitude to the power \(1/4\) is at most the product
in this sum. The amplitude itself is bounded by the same product
times \(\exp(-\delta^2(E_j(v)-L_j))\) by the empty and singleton
argument of (8) in the sliding proof. The entire terminal section
and all bad sites cost at most \(L_j\) in energy. Applying (5)
gives the first bound of (4), and also
\(\sum_v|\Phi_l(v)|^{1/4}\le\exp(B_j)\). Multiplying the latter
bound by the cutoff to the power \(3/4\) proves the second one.

## The simultaneous obstruction

**Theorem (Many matched prefixes with simultaneous small suffix energies).**
Assume the earlier all-divisible covers as above and let \(y\bmod Q\)
be missed. Choose any integer \(K\) from zero through the pool size
and put
\[
             t=bK\log p+\log(4(a+1)).
\]
There are at least \(K+1\) fine \(k\bmod Q\), **distinct modulo
\(p^b\)**, each satisfying at every \(c<j\le a\)
\[
 \begin{split}
 E_j(k)&\le L_j+\delta^{-2}(B_j+t),\\
 |\Phi_{l_j}(k\bmod p^{l_j})|&>\exp(-4(B_j+t)/3).
 \end{split}                                                       \tag{6}
\]
In fact the surviving tree supports the probability in (3).

Prune at the first violation of either inequality. By (4) the
discarded absolute mass at first violations is at most
\(2a e^{-t}\le1/(2V)\). Apply (3). In particular the path in
(6) cannot change when the length is changed.

For every fixed \(0<\kappa<1/2\) take \(K=\lfloor W^\kappa\rfloor\)
for sufficiently large \(a\). For each resulting frequency, on
every integer suffix length \(1\le T\le W\),
\[
 \sum_{n=N-T}^{N-1}\sin^2(\pi k w_n/Q)
       =O_p\left(W^{1/2+\kappa}+
                          T^{59/64}\log^2(2T)\right).
\]
Round \(T>P\) up to the next tested power of \(p\) and use
nonnegativity. For \(T\le P\) use the length itself. At
\(\kappa=49/256\) the first exponent is \((3/4)(59/64)\),
giving the opening assertion with energy
\(O_p(T^{59/64}\log^2(2T))\) throughout \(W^{3/4}\le T\le W\).
For a test just at full length one can take \(\kappa=27/64\)
at the same energy order in \(W\).

The open step is to bound the capacity or rule out these paths
for the actual factorial products. A single exceptional frequency
cannot by itself explain failure. Counting prefixes without
checking that they extend along the same paths loses information.
Even an asymptotic exclusion would require a bridge from depth
eighteen through the remaining finite blocks.

## Exact small-window checks

The [checker](verify_erdos404_matched_frequency_paths.py) uses the
[factorial mask and enclosed-root routines](verify_erdos404_frequency_tree.py).
Run from the root with
`python3 research/factorial/verify_erdos404_matched_frequency_paths.py`.
At \(p=5,\ r=3,\ s=1,\ W=15\), reserve the first two sites of
the terminal layer and use a uniform one-digit section on the other
three. All earlier bits are fair, with nonuniform earlier label
counts. Here \(Q=3125,\ q=125,\ H_b=25\). At the first missing
target when one exists, and at \(134\) otherwise, the checker verifies
inversion for each of the four physical shifts on a cut using all
three levels. It checks equality by reduction modulo the cyclotomic
polynomial. The independent all-mask counts are

| Boundary | Missing targets | Target tested | Roots certified to have a surviving leaf |
|---:|---:|---:|---:|
| 125 | 4 | 134 | 120 |
| 625 | 0 | 134 | — |
| 1375 | 6 | 659 | 120 |
| 3125 | 0 | 134 | — |

For the two failures the checker uses \(K=2\), dropping nodes
with magnitude at most \(1/(2VQ)\). First discarded subtrees are
disjoint so this threshold fits the budget in (3). It rounds down
magnitudes by integer enclosures and checks total capacity at least
one even if numerically undecided nodes are also ignored. These are
regression tests of the matched tree, independent of the asymptotic
partition and of the depth-eighteen certificate at \(257\).
