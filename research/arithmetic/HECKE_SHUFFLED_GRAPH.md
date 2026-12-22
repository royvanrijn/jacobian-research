# Can a hidden small prime be found in the Selmer graph?

Randomly labelling the graph removes the obstruction from any prescribed
initial subgraph. It does not automatically remove atypical rows. There is
an observable test which attains the full total variation distance up to
\(o(1)\). It needs no knowledge of the underlying primes.

* The distance is a Gaussian crossing probability with shifts given by
  **odd** harmonic prime sums. This reduction and the law of the test
  are unconditional. For a graph on \(k\) vertices it suffices to
  estimate the sums for odd sets of primes of product at most \(k\).
  The reduction does not evaluate these sums.
* Absolute pairwise row correlations have the usual extreme-value law.
  The maximum absolute degree deviation has a possibly defective
  extreme-value law, involving only the singleton shifts.
* Independent fair vertex switches in addition to the permutation give
  unconditional convergence, with all vertices kept. For the graph
  itself we obtain convergence under the short character sum hypothesis
  (C) of the [prime spin calculation](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem).
  The proof keeps the spin field fixed as the set of small primes grows.
  The unconditional yes-or-no question for the actual graph remains open. See [changing the origin](HECKE_SELMER_ORIGIN.md) for unconditional laws of the polar matrix and the subproducts containing a marked prime.

The comparison in [Elimelech and Huleihel, Theorem 1](https://arxiv.org/pdf/2503.19069#page=9)
plants a fixed subgraph by changing independent edge probabilities in
the dense regime. Here the hidden set, the graph inside it and the
joint law of its incident edges are all random. In particular a bias
in a product of three rows may have no effect on a single degree.

## The population and a test using only the graph

Use [the 431 opposite plane](HECKE_GROWING_PAIRINGS.md#population-and-scales)
on \(A=[1,-1,1,-9,-8]^{(-17447)}\). The prime set \(\mathcal P\) has
density \(\delta=1/384\). We require \(p\equiv1\bmod8\), a nonzero
square at \(431,73,79,239,743\), irreducibility of \(x^3-x-8\bmod p\)
and zero first pairing. Sample uniformly the squarefree products of
\(k\) of these primes up to \(X\) and permute the vertices uniformly
and independently. The conductor bound is \(N(A)X^2\). Write \(P\)
for this graph law, \(Q=G(k,1/2)\), and \(s_{ij}=(-1)^{B_2(p_i p_j)}\)
for its edge signs. The vertices in the observed graph are all present.
Total variation after permutation is precisely total variation on
isomorphism classes, since both laws are uniform within each class.

Set \(L=\log\log X\), \(\lambda=\log k\), \(h=\lceil(\log\lambda)/8\rceil\),
\(w=\lambda^{1/3}\), with natural logs. For the sharp test take
\[
                  k\longrightarrow\infty,\qquad k\le L/20.
\]
This covers the whole typical range \(k=(\delta+o(1))L\) and more.
The constant \(1/20\) is a convenient choice for the estimates.

For each nonempty set \(I\) of \(s\le h\) vertices compute
\[
 R(I)=\frac{1}{2(k-s)}
    \sum_{\varnothing\ne J\subset I}
       \left(\sum_{v\notin I}\prod_{i\in J}s_{iv}\right)^2 .
\]
Throughout, subsets may be equal to the containing set.
This is half the Pearson statistic of the \(2^s\) column counts
against uniform. For one vertex the inner sum is \(k-1-2\deg(i)\).
**Reject** when some \(R(I)>s\lambda+w\). This is an existence
test, with no claim of efficient implementation at large \(k\).

### The arithmetic parameter

Let \(Y=\exp(D\lambda^2)\), for a sufficiently large fixed \(D\)
as in the [row estimate](HECKE_GROWING_PAIRINGS.md#revealing-one-row),
and \(H=\sum_{q\le X,\,q\in\mathcal P}1/q=\delta L+O(1)\).
Make an auxiliary set \(C\) by including each eligible \(p\le Y\)
independently with probability
\[
               \frac{\rho}{p+\rho},\qquad \rho=(k-1)/H.
\]
Take the crossing event below to be false if \(|C|>h\), a case of
probability \(o(1)\). For \(\varnothing\ne J\subset C\) of odd size set
\[
 b_J=\frac{\sum_{Y<q\le X,\,q\in\mathcal P} q^{-1}
                      \prod_{p\in J}(-1)^{B_2(pq)}}
                 {\sum_{Y<q\le X,\,q\in\mathcal P} q^{-1}}.
\]
Use **one** independent standard normal \(Z_J\) for each such subset,
reusing it wherever the subset occurs. Put
\[
 F_I=\frac{k}{2}\sum_{\substack{J\subset I\\ |J|\ {\rm odd}}} b_J^2
       +\sqrt{k}\sum_{\substack{J\subset I\\ |J|\ {\rm odd}}} b_J Z_J,
 \qquad
 p_X=\Pr\{\exists\,\varnothing\ne I\subset C:\ F_I>|I|\lambda\}.
 \tag{1}
\]
Write \(p_X^{(1)}\) for the corresponding probability scanning only
singletons. These are functions of \(k\) as well as \(X\).

**Theorem (Optimal hidden-row test).**
Uniformly in the above range,
\[
 Q(\mathrm{reject})=o(1),\qquad
 P(\mathrm{reject})=p_X+o(1),\qquad
 \boxed{d_{\rm TV}(P,Q)=p_X+o(1).}                         \tag{2}
\]
For \(Z=dP/dQ\), the permutation-averaged likelihood ratio,
\[
              \mathbb E_Q|Z\,{\bf1}_{\rm accept}-(1-p_X)|=o(1).
 \tag{3}
\]
Both \(p_X\) and \(p_X^{(1)}\) are unchanged up to \(o(1)\) if we
replace \(Y\) by \(k\) in the arithmetic parameter and set \(b_J=0\)
for \(\prod_{p\in J}p>k\). By unique factorisation this leaves at most
\(k\) distinct prime averages. The [orthogonality argument](#only-products-at-most-the-graph-size-matter)
below proves this cutoff.

In particular the test is asymptotically optimal among all graph tests.
Along any subsequence with \(p_X\to p\) the test under \(P\) thus
converges to a Bernoulli variable of parameter \(p\). Under \(Q\)
the likelihood ratio tends in probability to \(1-p\). Under \(P\)
its limiting law on the extended half-line has mass \(1-p\) at
\(1-p\) and mass \(p\) at infinity.

Consequently any failure of convergence is witnessed on a subsequence
by this single permutation-invariant statistic. The criterion for
convergence is \(p_X\to0\). For example it suffices that with probability
\(1-o(1)\) over \(C\), simultaneously for every nonempty \(I\subset C\),
the deterministic part of \(F_I\) be at most
\((1-\epsilon)|I|\lambda\) for some fixed \(\epsilon>0\). The opposite
inequality with \(1+\epsilon\) for some \(I\), on a positive proportion
of sets, prevents convergence. These assertions follow from Gaussian
tails, since \(\operatorname{Var}F_I=2\mathbb E F_I\) conditional on
\(C\), and \(2^h=O(\lambda^{0.087})\).
A fixed odd set of primes with harmonic mean bounded away from zero
on a subsequence suffices for failure there when \(k/L\) stays positive.
It occurs with probability bounded below. Conversely, convergence
there forces the harmonic mean of each fixed odd set to be at most
\((1+o(1))\sqrt{2|I|\log k/k}\) in absolute value.
No nonzero limiting shift for the arithmetic graph is presumed.

## What permutation does to the conductor sample

We give details of the probability model because replacing all prime
factors by independent primes without correcting the product cutoff
can lead to an incorrect test. In this section the core consists of
the **actual** sampled primes \(\le Y\). Write \(m\) for its size.

### Random edges away from the core

Replacing all edges with both primes \(>Y\) by fresh fair coins,
independent of the entire retained graph and the core identities,
costs \(o(1)\) in total variation. To check this, use the decreasing
row proof of [the growing graph theorem](HECKE_GROWING_PAIRINGS.md#revealing-one-row)
with the cut \(p_i>Y\) instead of \(i>h\). For indices \(i\le\lambda\)
the cut implies the required lower bound on \(\log p_i\) after
increasing \(D\). For \(i>\lambda\) impose
\(\log p_i\ge D_0(i+\log(k+1)+\lambda)^2\) at cost \(o(1)\)
by (4) there, for any fixed \(k\le C_0 L\). A term using a fresh
edge has its largest smaller endpoint outside the core, so the two
free primes in (5) there do not change any retained identities.
All earlier permitted weights and intervals are unchanged.
This assertion concerns observable edges, and does not condition
on the numerical values of the large primes.

### A distinguished prime

Up to \(o(1)\) in total variation on the sampled primes, the following
procedure is exact. Draw \(k-1\) independent primes with masses
\(1/(pH)\) up to \(X\). Require distinctness and
\(v=\sum\log p/\log X<1\). Given their product \(d\), add a prime
\(q\le X/d\) with weights \(\log q\) on the eligible primes.
The last prime can be required to exceed \(Y\) and avoid collisions.

Indeed bias the original sample by \(\log n/\log X\), where \(n\)
is its product. This costs \(o(1)\) by the counting estimate (2)
of [the growing graph theorem](HECKE_GROWING_PAIRINGS.md#counting-products)
applied at \(X^{1-\epsilon}\) and \(X\), then letting \(\epsilon\)
decrease. Distinguish a prime with weights \(\log q\) and order
the others uniformly. Against the independent draws this gives
weight proportional to
\[
 {\bf1}_{\rm distinct}\frac{d}{X}
       \sum_{\substack{q\le X/d,\ q\in\mathcal P\\q\nmid d}}\log q.
\]
It is bounded, and converges uniformly to \(\delta\) on distinct
draws with \(v\le1-\epsilon\) by the fixed-field prime theorem.
The zone \(|v-1|\le\epsilon\) has mass \(O_{C_0}(\epsilon+1/L)\):
weight by \(v\), single out one summand and use
\(\sum_{a<p\le b}(\log p)/p\ll1+\log(b/a)\). The normalisation
stays bounded below by the lower construction of (2) there.
These arguments also justify the restrictions on the last prime.

Two consequences will be useful. For the first keep the **exact**
log-biased law, discarding the negligible event that the last
prime is small. Given a proposed core \(C\), the subprobability
of that core and any restrictions on the remaining columns is
dominated by a constant times
\[
  \pi(C)\ \times\ \text{the law of } k-1-m
      \text{ independent harmonic draws above }Y
\]
followed by **one arbitrary column** and a uniform permutation.
Here \(\pi(C)\) is the independent inclusion law in (1). In fact
the coefficient before the large draws is at most a constant times
\[
 (k-1)_m \prod_{p\in C}(pH)^{-1}
                 (1-H_Y/H)^{k-1-m},\qquad
 H_Y=\sum_{p\le Y,\,p\in\mathcal P}1/p .
\]
Divide by \(\pi(C)\) and use
\(\prod_{p\le Y,\,p\in\mathcal P}(1+\rho/p)\le\exp(\rho H_Y)\)
and \(mH_Y/H=o(1)\) for \(m\le h\).
The arbitrary column can depend on all the other draws.


For the second consequence put \(Z_0=X^{1/k^4}\). Separate the
\(k-1\) draws into core, middle and large (\(>Z_0\)). The core and
large counts at individual primes before conditioning can be replaced
jointly by independent Poisson counts of means \(\rho/p\).
Indeed the probability of falling in their union on each draw is
\(O(\lambda/L)\). Coupling a Bernoulli to a Poisson with this mean,
then allocating the marks, costs \(O(k\lambda^2/L^2)=o(1)\).
Off the core collisions cost \(O_{C_0}(\sum_{p>Y}p^{-2})\).
Conditioning the core counts to be at most one gives exactly \(\pi\).
The constraint \(v<1\) can be tested using just the large draws,
since the others contribute at most \(k^{-3}\) and the boundary
estimate applies. All conditioning together has probability bounded
below. The large count is \(O_{C_0}(\lambda)\) with high probability,
and the core mean before conditioning is at most
\((2k/L)\log\lambda+O_{C_0}(1)\). Hence \(m\le h\) with high
probability for \(k\le L/20\). For general fixed \(C_0\) one may
take \(h=\lceil(2C_0+1)\log\lambda\rceil\) in the model.

Thus for the purposes of column sums we can take \(C\sim\pi\)
and use \(k\) independent draws above \(Y\), allowing changes to
\(O_{C_0}(\lambda)\) columns with probability \(1-o(1)\).
Indeed conditional on the counts the middle primes are independent
harmonic draws on \((Y,Z_0]\). Coupling to the extended range
changes \(O_{C_0}(\lambda)\) further columns with high probability by
the binomial tail bound. These changes are **only a coupling for
sums**. We use the one-column domination, not a deletion of these
vertices, for likelihoods.

## Proof of the optimal test

### Even moments of a column

For a fixed core let \(b_J\) initially be the true harmonic means
for all \(J\), including \(b_\varnothing=1\). Uniformly over
nonempty even \(J\),
\[
                     |b_J|\ll_{C_0,D} (1+\lambda^2)/L.         \tag{4}
\]
To see this discard \(q\) up to \(W=\exp(\exp(\lambda^2))\)
only in this harmonic sum. Its contribution has the displayed
bound. Above \(W\) pair the endpoints of \(J\) and use the even
character argument of [the switching proof](HECKE_GROWING_PAIRINGS.md#removing-the-individual-bits).
There are \(O_{C_0}(\log\lambda)\) bounded-degree fields with
log discriminants \(O(1+\lambda^2)\). Their compositum has degree
and log discriminant at most a fixed power of \(\lambda\).
The reversing central commutator at one chosen endpoint fixes
the other factors. In particular its two Chebotarev terms have
the same exceptional-zero contribution, as checked there.
The relative-to-trivial interval errors at height \(R\ge W\)
are \(O(\exp(-(\log R)^{1/4}))\) after summing classes, by the
same proof since \(\log R\ge\exp(\lambda^2)\). Partial summation
gives (4). This does not treat an odd set, even a singleton.

### The two sides of the scan threshold

Under \(Q\), for each \(I\) the vector of all nonconstant column
characters has mean zero and covariance the identity by orthogonality.
Its norm is at most \(2^{h/2}\). For the normalised sum over
\(k-s\) columns, take a \(1/\lambda\)-net of the unit sphere of
size at most \((1+2\lambda)^{2^s}\) by packing balls. The exponential
moment of any unit projection at parameter \(t=O(\sqrt{h\lambda})\)
is at most
\(\exp(t^2/2+O(|t|^3 2^{3h/2}/\sqrt{k-s}))\) by Taylor expansion.
Thus
\[
  Q(R(I)>s\lambda+w)
    \le \exp(-s\lambda-w+O(h+2^h\log\lambda)+o(1)).
\]
Sum over at most \(k^s\) choices at each size. This proves the
null bound.

Under \(P\), for the moment scan only subsets of the true core.
Their statistics differ negligibly near the threshold from those
computed with \(k\) independent harmonic columns. For the latter
write \(b\) for the full nonconstant mean vector, \(d=2^m-1\),
and \(U\) for the centred sum divided by \(\sqrt k\).
The coupling changes each normalised sum by \(O(\lambda/\sqrt k)\),
including columns at other core vertices and the change of
normalisation. Also \(\mathbb E\|U\|^2\le d\), so
\(\|U\|^2\le w/8\) with probability \(1-o(1)\). If
\(\sqrt k\|b\|>4\sqrt{h\lambda}\), the full core already crosses
the upper threshold with probability \(1-o(1)\), as does (1)
by (4). The empty core is interpreted as no crossing.

In the other case put \(a=\sqrt k b\) and use subscripts \(I\)
for restriction to nonempty subsets of \(I\). Simultaneously
\[
 R(I)=\tfrac12\|a_I\|^2+a_I\cdot U_I+\tfrac12\|U_I\|^2+o(1)
\]
on the indicated high-probability event. The even coordinates in
the first two terms contribute \(o(1)\) by (4).
We give the Gaussian comparison explicitly. To test that all
linearised scores are below their barriers, sandwich the indicators
using products of smooth one-variable cutoffs transitioning over
an interval \(w\), with derivatives of orders \(j\le3\) bounded
by \(O(w^{-j})\). The third derivative in operator norm of the
product is \(O((d\sqrt{h\lambda}/w)^3)\) by the product rule.
Replace the \(k\) centred summands successively by Gaussians of
the same covariance. Taylor terms through order two cancel, and
the sum of the third moment errors is
\(O((d\sqrt{h\lambda}/w)^3 d^{3/2}/\sqrt k)=o(1)\).
The covariance entries are \(b_{J\triangle K}-b_J b_K\), so the
operator distance to the identity is
\(O(d\sqrt{h\lambda/k})\). Coupling by its positive square root
changes all scores by \(o_{\Pr}(1)\).

In (1) the probability that **any** linearised score lies within
\(4w\) of its barrier is \(o(1)\). For variance at least
\(\lambda/4\) use the normal density bound \(O(w/\sqrt\lambda)\),
otherwise the mean is at most \(\lambda/8\) and the upper tail
exponentially small in \(\lambda\). Sum over at most \(d\) tests.
This proves that either barrier \(s\lambda\pm w\) gives crossing
probability \(p_X+o(1)\) on the true core. It does not assert
that the columns at a large prime are independent bits.

### Averaging the likelihood

Use the graph with fresh outside edges, the log bias, and the
restriction to \(m\le h\) and a distinguished prime outside the
core. All substitutions to this point cost \(o(1)\) in total
variation. Keep the subprobability \(P_-\) on which every true
core score is at most \(s\lambda-w\). It has mass
\(m_-=1-p_X+o(1)\). We show
\[
        \mathbb E_Q\left(\frac{dP_-}{dQ}-m_-\right)^2=o(1).     \tag{5}
\]
This truncation matters. Rare large likelihoods can prevent an
untruncated second moment argument.

Fix prime identities \(C\) and an injection of them into the
observed vertices. Give the injection uniform weight when averaging,
and include the probability of \(C\) in its sublikelihood. It
depends only on edges touching the image. For two injections the
expectation of the product under \(Q\) is the inner product of
their projections onto the shared edges, by independence elsewhere.

Suppose their images meet in \(s\ge1\) vertices. For the first
projection retain initially just the \(s\) rows to the outside of
its own core. By one-column domination its density is bounded by
\[
 \mathrm{const}\cdot\pi(C)\,2^s\,
       \exp\bigl(N\,D_{\rm KL}(\widehat\nu\Vert{\rm unif})\bigr),
 \qquad N=k-m-1 ,
\]
taking the worst deletion of one column for the empirical law
\(\widehat\nu\). Indeed, average the possible positions of the
exceptional column and maximise the iid likelihood on the remaining
columns over their common law. Truncation permits only arrays
extendible to the low scores. Restoring or deleting \(O(h+1)\)
columns changes the square root of the Pearson statistic by
\(O((h+1)2^{h/2}/\sqrt k)\) at this scale. The largest relative
cell deviation is \(O(\sqrt{2^h h\lambda/k})\). Taylor expansion
of the entropy thus gives
\[
                N D_{\rm KL}\le s\lambda-w+o(1).
\]
There are only \(O(h^2)\) further shared bits, increasing the
upper bound by at most \(2^{O(h^2)}\). Integrate the other
projection at its mass. Two independent uniform injections meet
in at least \(s\) places with probability at most
\((2h^2/k)^s\). Summing over the prime sets using \(\sum\pi=1\),
the total overlap contribution is \(o(1)\).

For disjoint injections the shared entries are the rectangular
array between the two cores. Under either sublaw conditional on
its full column histogram, the columns to the other core are
a sample without replacement by permutation symmetry. The full
core score bound gives relative cell errors at most
\(O(\sqrt{2^h h\lambda/k})\). Each rectangle therefore has
probability \(1+o(1)\) times its uniform probability, uniformly
in its entries, also after mixing the histograms. Indeed multiply
at most \(h\) successive ratios with additional relative errors
\(O(h2^h/k)\). This yields the disjoint contribution
\(m_-^2+o(1)\), proving (5).

The low measure assigns \(o(1)\) mass to rejection by (5).
All except \(o(1)\) of the complementary measure rejects by the
true-core calculation. Undoing total variation approximations
gives (2) and (3). Since the null rejection probability vanishes,
the likelihood on rejection escapes every fixed bound in
alternative probability, in the sense that
\(P(Z\le B,\mathrm{reject})\le B Q(\mathrm{reject})\).
Together with (3) this gives the stated laws.


### Only products at most the graph size matter

There is a shorter, asymptotically equivalent version of (1). Use
only the primes \(p\le k\) in the random set. Use the same inclusion
probabilities and set \(b_J=0\) whenever \(\prod_{p\in J}p>k\).
In the remaining averages the lower cutoff on \(q\) can be \(k\)
instead of \(Y\). The error is \(o(1)\) in both crossing
probabilities. The reduction concerns the **parameter** in (1).
The observed graph and the scan still use all vertices.

First move the lower cutoff in all the means to \(W\) from (4).
This changes each mean by \(O((1+\lambda^2)/L)\). Such changes
cost \(o(1)\) in crossing probability. Indeed, writing the scores
as half a squared shift length plus its inner product with the
Gaussian vector, the whole shift changes in norm by
\(O(2^{h/2}\sqrt{k}(1+\lambda^2)/L)\). For shift norm at most
\(4\sqrt{h\lambda}\) the scores change by \(o_{\Pr}(1)\) and the
normal density estimate applies. Above it the full set crosses
with high probability for either choice. For the singleton
probability use just the singleton coordinates in this argument.

For **all** odd sets \(J\) of at most \(h\) eligible primes
\(\le Y\), let \(f_J(q)\) be the row product in the mean, on
the probability space of harmonic primes \(W<q\le X\). The
functions have norm one. Two different ones have inner product
the mean for their nonempty even symmetric difference of size
at most \(2h\). The above-\(W\) estimate in (4), also valid for
this doubled size, bounds this by
\(O(\exp(-\tfrac12\exp(\lambda^2/4)))\). There are at most
\(\exp(O_D(\lambda^2\log\lambda))\) functions. The absolute
off-diagonal row sums of their Gram matrix are therefore \(o(1)\).
Taking inner products with the constant function gives
\[
      \sum_J |\mathbb E f_J|^2\le 1+o(1).
\]
In fact the synthesis map sending the coordinate vectors to
\(f_J\) has squared norm equal to the Gram norm, and its adjoint
on the constant function gives these means.

Now average over the independent core. Put \(d_J=\prod_{p\in J}p\).
For \(d_J>k\) the inclusion probability is at most \(20^h/k\),
since \(\rho\le20\) eventually. Hence
\[
 \mathbb E_C\!\left[k\!\sum_{\substack{J\subset C\\ d_J>k}}
                    |\mathbb E f_J|^2\right]
       \le (1+o(1))20^h=O(\lambda^{0.375}),
\]
where the sum still ranges only over the odd sets above.
With probability \(1-o(1)\) the deleted squared shift length
is at most \(\lambda^{0.39}\). The change in **each** score
is bounded in absolute value by half this quantity plus
\(\lambda^{0.195}\|Z\|\), with \(\mathbb E\|Z\|^2\le 2^h\) on
the retained cores. Thus all changes are \(O_{\Pr}(\lambda^{0.39})\).
The normal density bound still works since
\(0.39+0.087<1/2\). No independence of overlapping tests was used.
A vertex \(p>k\) now contributes zero to every shift. Removing
it from a proposed crossing only lowers the barrier. A set of
only such vertices cannot cross. The discarded event \(|C|>h\)
still costs \(o(1)\). Moving the lower cutoff back down to \(k\)
on the remaining sets has the same negligible cost as before.
This proves the reduction.


## Degrees and row correlations

**Corollary (Two different extreme-value laws).**
Use the sharp test range. Write \(D_i=\sum_{v\ne i}s_{iv}\),
\(C_{ij}=\sum_{v\notin\{i,j\}}s_{iv}s_{jv}\),
\(N=\binom k2\), and set
\[
 b(n,x)=2\log n-\log\log n+x,\qquad
 G(x)=\exp(-e^{-x/2}/\sqrt\pi).
\]
For each fixed real \(x\),
\[
 \begin{split}
 P\bigl(\max_i D_i^2/(k-1)\le b(k,x)\bigr)
    &=(1-p_X^{(1)})G(x)+o(1),\\
 P\bigl(\max_{i<j} C_{ij}^2/(k-2)\le b(N,x)\bigr)
    &=G(x)+o(1).
 \end{split}                                                   \tag{6}
\]
Under \(Q\) both right sides are \(G(x)+o(1)\). Moreover the
maximum-degree-deviation test at \(D_i^2/(k-1)>2\lambda+2w\)
has rejection probability \(p_X^{(1)}+o(1)\) under \(P\) and
\(o(1)\) under \(Q\). In particular degree tests can miss a
signal on a larger set.

To verify the reference laws, a sum of \(m\sim k\) independent
fair signs standardised by \(\sqrt m\) has absolute tail at
\(\sqrt{b(n,x)}\), for \(n=k\) or \(N\), asymptotic to
\(e^{-x/2}/(n\sqrt\pi)\). Indeed Stirling's formula on the
lattice of mesh \(2/\sqrt m\) gives the normal density times
the mesh with relative error \(o(1)\) through \(\log k\)
standard deviations, and the rest is negligible by the
exponential moment bound. Shifts of \(O(h+1)\) in the unscaled
sum and omission of \(O(h+1)\) terms preserve this equivalent.

For fixed factorial moments of exceedance counts, disjoint endpoint
sets give independent sums on omitting their endpoints from the
summation, so their contribution tends to the corresponding power
of \(e^{-x/2}/\sqrt\pi\). For \(t\) distinct pairs sharing any
endpoint, the \(t\) products in a fresh column have identity
covariance by character orthogonality. For any choice of tail signs,
the normalised sum in their signed direction divided by \(\sqrt t\)
must exceed \(\sqrt{t b(N,x)}-O_t((h+1)/\sqrt k)\). The same
Taylor exponential bound as for the net gives joint probability
\(k^{-2t+o(1)}\). There are \(O_t(k^{2t-1})\) such lists. This
proves the no-exceedance formulas by the alternating finite
inclusion-exclusion bounds, then letting their order grow.

Apply this calculation to the fresh outside graph, omitting the
\(m\le h\) possible core contributions per sum. It is independent
of the retained data. The true-core calculation for singletons has
the same crossing probability at the thresholds in (6) and at
\(2\lambda+2w\), since their half-thresholds are within \(2w\)
of \(\lambda\). For this assertion apply the Gaussian comparison
to the singleton coordinates alone. If some \(\sqrt{k}|b_{\{p\}}|\)
exceeds \(4\sqrt{h\lambda}\) the crossing is certain up to \(o(1)\).
Otherwise the off-diagonal covariances are small by (4), regardless
of the higher odd shifts. For two core endpoints use (4) and the
harmonic coupling. An iid sign sum of mean \(O(\lambda^2/L)\)
per term crosses the pair barrier with probability
\(k^{-2+o(1)}\), with an overall coupling error \(o(1)\).
For one core endpoint, condition on the retained rows and use
the fresh independent signs to get the same bound. The \(O(hk)\)
affected pairs are therefore negligible.

## Hiding the entire core in a wider range

**Proposition (Small bias and switching).**
For any fixed \(C_0\) take \(k\to\infty\), \(k\le C_0 L\), with
\(h=\lceil(2C_0+1)\log\lambda\rceil\).
If all nonconstant harmonic column means on cores of size at most
\(h\) are \(O((1+\lambda)^B/L)\) for some fixed \(B\), then
\(d_{\rm TV}(P,Q)=o(1)\). The same conclusion holds
**unconditionally** after applying independent fair vertex switches
\(s_{ij}\mapsto\epsilon_i s_{ij}\epsilon_j\) as well as permuting.
Equivalently the two graphs approach one another in total variation
on switching classes up to isomorphism.

Here the number of cells may be a large power of \(\lambda\),
so we give a separate proof. For switched observations condition
on the core switches and randomise every outside switch. The fresh
outside graph stays independent and uniform. A column is multiplied
by a fair common sign, killing every odd coefficient, while (4)
bounds the even coefficients. Thus in either case the iid harmonic
column law has all probabilities \(2^{-m}(1+O(\lambda^{B'}/L))\)
by Fourier inversion. Its first \(k-m-1\) independent columns
can be replaced in the dominating measure by fair ones at cost
\(o(1)\) since the product chi-square distance is bounded by
\(\exp(O(k\lambda^{2B'}/L^2))-1=o(1)\).
More explicitly, on the joint space before forgetting the
distinguished column, retain the bounded density against the
dominating law and the same conditional rule for that column,
and replace the independent part of the dominating law.
The bounded density ensures the same \(o(1)\) error. Average
over outside positions. Truncate to relative histogram errors
at most \(k^{-1/4}\) at negligible cost by the binomial variance
bound and a union bound, also allowing the exceptional column.
For disjoint injections the rectangle proof of (5) now applies.
For any nonempty overlap even the whole incident array has
density at most \(\mathrm{const}\cdot\pi(C)\,2^{m+\binom m2}\),
paying for the exceptional column and internal edges. This is
\(\pi(C)k^{o(1)}\), while the overlap probability is \(O(h^2/k)\).
The proof of (5) therefore applies with mass \(1-o(1)\).

In particular, independent of any hypothesis on individual prime
twists, no statistic invariant under permutation **and** switching,
including the full array of triangle parities up to relabelling,
has asymptotic distinguishing power in this range. The earlier
[forced prefix](HECKE_GROWING_PAIRINGS.md#a-forced-initial-segment)
is an obstruction when the labels are known.


## Odd rows on a fixed field

**Theorem (Conditional convergence for the actual graph).**
Assume [the short real character sum hypothesis (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem),
in the form of [Koymans–Milovic, §2.5](https://arxiv.org/pdf/1809.09597#page=7).
For any fixed \(C_0\) the permuted arithmetic graph approaches
\(G(k,1/2)\) in total variation whenever \(k\to\infty\),
\(k\le C_0 L\). No vertex switches are needed. In particular
the same conclusion holds when sampling without fixing the size and comparing
with the uniform graph at its observed size, **still assuming (C)**.

The quantifier over the small primes is important. Qualitative
equidistribution on each fixed Frobenius stratum would not give
this theorem. We prove that the *varying* odd tests twist the
fixed spin estimate by ray characters of small conductor.

### The variable characters

For \(a\in\mathcal P\) the [sum and diagonal calculation](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
writes \(D_a(q)=B_2(aq)+B_2(q)\) as the first pairing on
the restriction of scalars from \(\mathbb Q(\sqrt a)\).
Write \(V=A[2]\), and \(W_a\) for the binary module of that
restriction. The lifts \(X_a,Y_a\) on \(W_a\) can be taken to
project under coordinate sum to fixed basis cocycles \(x,y\)
on \(V\), by modifying by coboundaries. Its diagonal \(V\) is
isotropic and is the kernel of coordinate sum. For the twisting
prime \(q\), [Morgan, Proposition 3.3 and (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=10)
give the moving term
\[
  \gamma_a(\sigma)+
    e_{W_a}((\sigma-1)^{-1}X_a(\sigma),Y_a(\sigma)),\qquad
           d\gamma_a=X_a\smile Y_a .
\]
Here \(\sigma\) is Frobenius at \(q\). In addition there is a
constant and possibly a multiple of the bit of \((q/a)\).
The displayed proposition assumes local triviality at all fixed
bad places. At \(a\) one must use the extra coboundary calculation
in the linked sum and diagonal proof, which gives just this local
term. The primitive can be taken unramified outside \(a\) and
the original fixed places. In particular there is no growing
set of other exceptional primes depending on \(a\).

Use the fixed Galois field \(M\), representatives \(g\) and
fields \(J=M^{\langle g\rangle}\) of
[the spin proof](HECKE_PRIME_SPIN.md#the-relation-on-embeddings)
with **no varying Frobenius refinements**. For a fixed admissible
representative, normalise \(x,y\) to vanish on \(g\) as in that proof.
Their action and cocycles factor through \(M\), so they vanish on
\(G_J\). Use these normalisations in the choice of lifts for
every \(a\). On \(G_J\) the two lifted cocycles consequently take
values in the diagonal. Their cup is identically zero there as a
cochain. Thus \(\gamma_a|_{G_J}\) is a quadratic character.
The inverse in the displayed term preserves the diagonal because
\(g-1\) is invertible there, and the term involving the pairing
vanishes. The Legendre term is itself a rational quadratic
character pulled back by norm. We have proved on the selected
degree-one primes of \(J\) a formula
\[
             (-1)^{D_a(q)}=c_{a,g}\,\xi_{a,g}(\mathfrak q)
\]
for a constant sign and a quadratic ray character. Its conductor
divides a fixed modulus times the product of primes above \(a\)
by local reciprocity, since the new odd ramification is tame and local
quadratic conductors at the fixed places are bounded. This argument
does not require a fixed field governing \(B_2(q)\).

### Uniformity of the spin estimate

For odd \(I\) the product of the row signs at \(q\) is
\((-1)^{B_2(q)}\prod_{a\in I}(-1)^{D_a(q)}\).
The product of the new characters on \(J\) has finite conductor
norm at most \(O_M(\prod_{a\in I}a^{[J:\mathbb Q]})\). Its logarithm
is \(O_{C_0,D,M}(\lambda^2\log\lambda)\). For \(R\ge W\) as in
(4), this norm is \(R^{o(1)}\) uniformly. Crucially, the field
degree in the spin argument has not changed.

Here are the changes to the estimates for the fixed sequence
of ideals in that proof. Extend a ray character by zero off the
ideals coprime to its finite conductor \(\mathfrak f\).

* In [the linear estimate (7)](HECKE_PRIME_SPIN.md#linear-sums),
  put \(B_0=R^{1/[J:\mathbb Q]}\). Include \(N\mathfrak f\)
  in the line progression modulus. This determines the character
  of the ideal from its generator and signs, with the fixed
  inverse-class ideal removed. At primes dividing that fixed
  ideal take the residues to the extra fixed precision needed for
  division, including those places in the fixed set throughout.
  This costs \(B_0^{o(1)}\) progressions. In the good odd-exponent
  prime test there, exclude divisors of \(N\mathfrak f\) along
  with those of the Type I modulus. The exceptional squarefree
  multiplier bound becomes \(B_0^{\tau+\kappa+o(1)}\). Thus the
  same square sieve works with strict inequalities on the
  parameters. The remaining nonprincipal character on each
  progression is coprime to its step. The short sum hypothesis
  is used at the same fixed exponent, and one retains a power
  saving with room for summing the Type I moduli.
* In [the bilinear estimate (8)](HECKE_PRIME_SPIN.md#bilinear-sums-and-prime-isolation)
  split the ray character multiplicatively into the two arbitrary
  coefficients. The bound is unchanged. Prime isolation and
  passage from degree-one primes to rational primes have the
  same fixed constants as before.

This gives \(O(R^{1-\epsilon})\) on subintervals of \([R,2R]\)
for some fixed \(\epsilon>0\). As in (4), the omitted harmonic
range below \(W\) costs \(O((1+\lambda^2)/L)\). Hence the
small-bias proposition applies to all odd sets as well.
For random size now use [the typical conductor count](HECKE_GROWING_PAIRINGS.md#typical-conductors-and-the-meaning-of-a-cube)
and average total variation at the same observed size. Without
(C), (2) likewise gives the distance at random size by averaging
\(p_X\) over that size, with \(o(1)\) error.

## What information is missing?

The independent-difference argument alone cannot decide (2).
For example fix one eligible \(a\), put \(c(a)=0\) and set
\(c(q)=B_2(aq)\) at every other eligible prime. Adding
\(c(p)+c(q)\) to the edge bits makes \(a\) isolated whenever
sampled, while leaving every triangle unchanged. At \(k/L\to c>0\)
the limiting probability of including \(a\) is
\(c/(\delta a+c)\). The chance of **any** isolated vertex in
this modified graph tends to precisely that value. Conditional
on missing \(a\) all its nonempty column characters have the
even-moment estimate by adjoining \(a\) for odd tests. The
small-bias proof works with that fixed exclusion, and outside
edges can still be replaced by (5) of the growing graph proof
using the two separate sign weights. A uniform graph has no
isolated vertex with probability tending to one.
This is a synthetic switch, not a computed arithmetic bias.

For the actual graph the outstanding question is whether the odd
harmonic shifts in (1) cross the scan threshold with nonvanishing
probability. The reduction requires neither a density for
\(B_2(q)\) nor an independent prime limit in each row. It needs
quantitative bounds at a moving scale. Determining only a fixed
row's limiting density, even if it is one half, would leave the
critical window unresolved.


### A detectable triple with ordinary degrees

**Proposition (Triple test for a synthetic switch).**
Take **three** distinct fixed eligible primes
\(T\). Set the switch to zero on \(T\) and to
\(\sum_{a\in T}B_2(aq)\) at each other prime \(q\).
If all three are present, their signed row product is identically
one on every outside vertex. The event that *some* triple has this
property has null probability at most \(\binom k3 2^{-(k-3)}\).
For \(k/L\to c\in(0,1/20]\) the switched event converges in law
to Bernoulli with parameter
\[
                       \prod_{a\in T} \frac{c}{\delta a+c}.
\]
Indeed conditional on any proper intersection with \(T\), every
nonempty odd core test becomes, up to sign, an even test on the
symmetric difference with \(T\), necessarily nonempty. Even
tests stay even. The proof of the small-bias proposition applies
on that part, with the switched sign weights in the tail bound.
The independent inclusion model gives the parameter, which
therefore also equals the limiting total variation distance.
Even when all three occur, no singleton test has a nonzero main
shift, so both extreme-value laws in (6) are the null laws.
This gives a concrete obstruction to inferring the answer from
pairwise orthogonality or the degree law. Like the singleton
switch, it is a control for the reduction, not a result of
evaluating the original odd sums.

### Finite checks

Run [the likelihood checker](hecke-slice-profiles/replay/check_shuffled_graph.py)
with Python 3. It enumerates graphs on four through six vertices
for a uniform hidden triple conditioned to have positive column
products. It compares the Walsh and histogram expressions, checks
the single-row and two-row marginals across the cut, and computes
the second moment both by likelihood averaging and by the rank of
the combined parity constraints. At six vertices the distance is
\(1011/4096\) and the second moment \(7/5\). Two disjoint triples
there give factor **two** in the overlap calculation, since their
shared rectangle imposes a redundant equation. Disjoint hidden sets
need not give independent likelihoods at finite size. These checks
concern finite graph identities only.
