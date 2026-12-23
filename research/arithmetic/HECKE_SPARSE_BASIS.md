# The critical window for a sparse squareclass basis

There are two ways to recognise the second pairing after a change of
basis. A bias in the individual prime bits changes the number of zeros
in the blocks. A bias correlated with a small prime can be detected by
counting zeros after adding a linear form from the polar matrix. The
first statistic has a Gaussian transition. The second faces a search
over both the location of the small prime and the vector representing
it in its block.

## The two transitions

Use the [original quadratic table](HECKE_SELMER_ORIGIN.md#one-quadratic-polynomial)
on the first opposite plane at 431. Thus for
\(A=[1,-1,1,-9,-8]^{(-17447)}\) the primes \(\mathcal P\) are
one modulo eight, nonzero squares at \(431,73,79,239,743\), with
\(x^3-x-8\) irreducible and first pairing zero on that plane.
Sample uniformly a squarefree product up to \(X\) of \(k\) such primes,
then permute its factors uniformly. Write
\[
  Q(x)=\sum_i t(p_i)x_i+\sum_{i<j} M(p_i,p_j)x_ix_j,\qquad
  M(p,q)=B_2(pq)+B_2(p)+B_2(q).
\]
Here \(B_2\) is the binary second lifting pairing. Ordinarily
\(t(q)=B_2(q)\). We also allow arbitrary deterministic bits \(t(q)\),
possibly depending on \(X,k\), keeping the arithmetic polar matrix
\(M\) unchanged. This distinction matters for the lower bounds.

Partition the coordinates into \(n=\lfloor k/\ell\rfloor\) consecutive
blocks as equal as possible, with integer \(\ell\asymp\log k\).
Apply independent uniform invertible binary changes of basis in
the blocks. Observe the polynomial and the partition. Neither the
matrices nor the prime positions are given. Let \(\Delta\) be the
total variation distance from the zero-constant quadratic polynomial
with all coefficients independent and fair, denoted by \(U\).
For block sizes \(d_i\) put
\[
 N_i=2^{d_i}-1,\qquad V_i=d_i^2/N_i,\qquad
 V=\sum_i V_i\sim k\ell/2^\ell,\qquad H=\log(n(2^\ell-1)).
\]
For large \(k\) all but fewer than \(\ell\) blocks have size \(\ell\)
and the rest have size \(\ell+1\). Use natural logarithms except
where marked. Let \(L=\log\log X,\ \lambda=\log k\) and
\(Y=\exp(D\lambda^2)\) with \(D\) sufficiently large and fixed.
Let \(\mu\) be the mean of \(\tau(q)=(-1)^{t(q)}\) on
\(\mathcal P\cap(Y,X]\) with weights \(1/q\). Write \(\Phi,\phi\)
for the standard normal distribution function and density.

**Theorem (Critical sparse basis).**
Take \(k\to\infty\), \(k\le C_0 L\) for any fixed \(C_0>0\).
For any fixed \(\epsilon>0\), uniformly in the labels when
\(V\le(4-\epsilon)\log k\),
\[
 \boxed{\displaystyle \Delta=2\Phi(|\mu|\sqrt V/2)-1+o(1).}       \tag{1}
\]
In particular if \(2^\ell/(k\ell)\to c\in(0,\infty)\), the largest
distance over all labels tends to
\(2\Phi(1/(2\sqrt c))-1\), attained by zero singleton bits.
The distance at the arithmetic labels tends to zero in this
window **exactly when** their signed harmonic bias tends to zero.
One may include all primes up to \(X\) in this particular bias
test since the omitted harmonic fraction is \(O(\log\lambda/L)\).
The test concerns harmonic averages, not the existence of natural
density.

Thus for
\(\ell-\log_2 k-\log_2\log_2 k\to x\) the worst distance tends to
\(2\Phi(2^{-x/2}/2)-1\). Use subsequences for integer widths.
At \(x=0\) the answer is about \(0.382925\). The extreme limits
are zero for \(2^\ell/(k\ell)\to\infty\) and one in the zero-bit
control for \(2^\ell/(k\ell)\to0\). This fills the gap between the
[earlier bounds](HECKE_SELMER_ORIGIN.md#at-the-original-origin-a-sparse-change-of-basis-suffices).
The statistic attaining (1) is the weighted sum of the signed
imbalances of the individual blocks, given in (5) below.

**Corollary (A second window for balanced labels).**
Suppose \(|\mu|\sqrt V=o(1)\). At
\(V=4\lambda+x\sqrt\lambda+o(\sqrt\lambda)\) for fixed real \(x\),
\[
 \boxed{\displaystyle
 \Delta\le \frac{\rho}{2393+\rho}\Phi(x/4)+o(1),\qquad
 \rho=\frac{k-1}{\sum_{p\in\mathcal P,\,p\le X}1/p}.}             \tag{2}
\]
Equality up to \(o(1)\) holds for the control
\(t(q)=M(2393,q)\) off 2393, with either bit there. The prime 2393
is the first member of \(\mathcal P\). For \(k\sim L/384\) the
prefactor tends to \(1/2394\). For this control and
\(V/\lambda\to v>4\) finite the distance is
\(\rho/(2393+\rho)+o(1)\). In particular the loss in (2) can be
small even when the signal is very strong, because the small
prime must first be sampled. This is a sharp bound over balanced
labels. It does not assert an exceptional arithmetic row.

## The general test

We prove both assertions by describing what remains visible in
the complete polynomial. This also handles narrower logarithmic
blocks throughout the typical conductor range.

Generate a random set \(C\) of primes \(p\in\mathcal P,\ p\le Y\)
by independent inclusion with probabilities \(\rho/(p+\rho)\).
Take \(h=\lceil(\log\lambda)/8\rceil\) when \(k\le L/20\)
and \(h=\lceil(4C_0+3)\log\lambda\rceil\) otherwise. For
\(J\subseteq C\), including the empty set, put
\[
 b_J=\mathbb E_q\,\tau(q)(-1)^{\sum_{p\in J}M(p,q)},\qquad
 a_J=\sqrt V b_J,\qquad \theta=a_\varnothing=\sqrt V\mu ,
\]
using the same harmonic measure. Conditional on \(C\), use one
independent standard normal \(G_J\) per nonempty subset. Use that
same variable in every test containing \(J\). Put
\[
 p_*=\Pr\left\{|C|\le h,\quad
    \exists\ \varnothing\ne I\subseteq C:\quad
    \sum_{\varnothing\ne J\subseteq I}(a_J^2/2+a_J G_J)>|I|H
                      \right\}.                                \tag{3}
\]

**Theorem (Distance for logarithmic blocks).**
For \(k\le L/20\), \(\ell\asymp\log k\), the distance satisfies
\[
 \Delta=1-\int_{\mathbb R}
       \min\{\phi(t),(1-p_*)\phi(t-\theta)\}\,dt+o(1).           \tag{4}
\]
This holds also for \(k\le C_0 L\) whenever \(V=O(\log k)\).
In particular convergence to uniformity is equivalent to
\(\theta\to0\) and \(p_*\to0\). The conclusion still holds for
joint observation of the unordered set of small prime identities
**if one uses the conditional crossing probability given that set
inside the integral and then averages the resulting distances**.
The observer in this version can adapt the test to the known set.

For a vector \(u\) supported outside block \(i\), define
\[
  X_i(u)=\frac{d_i}{N_i\sqrt V}
          \sum_{0\ne v\in\mathbb F_2^{d_i}}
             (-1)^{Q(v)+M(u,v)},\qquad T=\sum_i X_i(0).          \tag{5}
\]
Here the notation \(Q,M\) now refers to the observed form and
its polar form. A candidate \(I\) is a set of \(s\) nonzero
vectors in distinct single blocks. Write \(u_J\) for the sum of
the vectors in \(J\) and \(D(I)\) for the occupied blocks.
Reject the uniform law if
\[
 \mathcal S(I)=\frac12\sum_{\varnothing\ne J\subseteq I}
       \left(\sum_{i\notin D(I)} X_i(u_J)\right)^2
            >sH+\lambda^{1/3}                                  \tag{6}
\]
for any \(1\le s\le h\). In the wider range \(k>L/20\) with
\(V\le K\lambda\) take just \(s\le\min(h,\lceil 4K+10\rceil)\).
Off this rejection event use the likelihood threshold
\((1-p_*)\exp(\theta T-\theta^2/2)>1\) for bounded \(\theta\).
For \(|\theta|\to\infty\) the count \(T\) alone separates the laws.
These prescriptions attain (4) up to \(o(1)\).

## Reduction to a block experiment

**Proof of (4).** Write \(m=|C|\), and take all limits along the
ranges of the theorem. Throughout the proof a power of \(\lambda\)
can depend on the fixed constants. We first list precisely the
arithmetic inputs.

* The [distinguished-prime model](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime)
  and its estimates for the counts give the stated law for \(C\)
  up to \(o(1)\) in total variation, including the restriction
  \(m\le h\). Include each small prime at a uniformly random
  coordinate without replacement. With probability \(1-o(1)\) their
  blocks are distinct, since the collision probability is
  \(O(h^2/n)\). Call the other blocks clean.
* The [outside replacement](HECKE_SELMER_ORIGIN.md#revealing-the-mark-without-revealing-its-incident-edges)
  replaces the polar entries between outside primes by independent
  fair bits, keeping all individual labels, small prime identities,
  positions and polar entries touching small primes. This is the
  finite-alphabet replacement used in the
  [sparse basis argument](HECKE_SELMER_ORIGIN.md#applying-the-estimate-without-conditioning-on-unknown-spin).
  It does not keep the outside prime identities.
* Write \(B(q)=(M(p,q))_{p\in C}\). Forgetting the individual bits,
  the matrix of all outside columns \(B(q)\) is iid uniform up to
  \(o(1)\) in total variation, jointly with the core and its injection
  by the [product cutoff argument](HECKE_SELMER_ORIGIN.md#the-product-cutoff).
  The [harmonic estimate](HECKE_SELMER_ORIGIN.md#why-the-core-does-not-select-a-polar-graph)
  bounds each nontrivial character mean of one such column by
  \(\gamma=O((1+\lambda^2)/L)\). In particular
  \[
      \sum_{J\subseteq C} b_J^2\le 1+O(2^h\gamma)                \tag{7}
  \]
  by the Gram matrix bound, since the products of different
  characters are nontrivial. The same estimate applies to the
  signed functions since \(\tau^2=1\).

One more useful consequence is concentration of the **joint**
histogram of columns and signs. Up to \(o(1)\) in integrated
probability its counts differ from \(k\) times the harmonic joint
law by at most \(k^{2/3}\) in sum norm. Indeed in the
distinguished-prime model the middle draws are independent given
the core, upper draws and counts after testing the budget on
primes above \(X^{1/k^4}\) alone. There are \(O(\lambda)\) upper
draws with high probability. The change in the harmonic range
costs \(O(k\lambda/L)\) in expected counts and the completion
can change the histogram by just one. The independent counts
have expected sum error \(O(\sqrt{k2^{h+1}})\). This argument
does not give iid signs conditional on the columns.

### Removing small numbers of prescriptions

One can nevertheless replace signs at a small cost after averaging
over bases. In an outside part of size \(d\) first average over
the stabiliser of the \(m\times d\) cross matrix \(B\), keeping
the small coordinates fixed. By the
[constrained orbit estimate (8)–(9)](HECKE_SELMER_ORIGIN.md#how-to-erase-prescribed-linear-coefficients),
for **any** prescribed singleton signs the internal distribution
now has chi-square distance at most
\[
            O(d^2 2^{m-d}+d^5 2^{2m-2d})                        \tag{8}
\]
from uniform. This bound holds conditionally on the retained
columns and signs. The preliminary operation can be inserted
before a fresh independent basis change even if the stabiliser
depends on this information. The other interblock matrices
between outside coordinates remain independently uniform.

In each occupied block use (8) just on its \(d_i-1\) outside
directions. The total cost tends to zero since \(2^h\) is at
most a power of \(\lambda\). Thus these internal outside forms
may always be taken uniform. Pairings of these coordinates with
the core are still recorded in the columns \(B(q)\).

We can generate the clean blocks as follows, at \(o(1)\) total
variation cost in the regular cases specified below. Use iid uniform
cross columns in **all** blocks on their outside coordinates. In
each clean block take signs conditionally independent given the
columns, with conditional mean \(\beta(B(q))\), where
\[
 \beta(y)=\sum_{J\subseteq C}\widehat\beta_J(-1)^{\sum_{p\in J}y_p},
 \quad |\beta|\le1,\qquad
 \max_J\sqrt V|\widehat\beta_J-b_J|\le k^{-1+o(1)}
                                                                    \tag{9}
\]
We justify this step in two ranges.

1. For \(V\le\lambda^8\) every core is regular. Couple a harmonic
   column to a uniform one at cost \(O(2^h\gamma)\), carrying
   its sign along. The new conditional mean defines \(\beta\).
   The coefficient error in (9) is at most \(O(\sqrt V 2^h\gamma)\).
   Use the iid approximation to the **marginal** column array
   above first. Conditional on the original columns, replace the
   signs on that array by the new conditionally independent draws.
   To see the cost, couple the arrays of columns to agree with
   probability \(1-o(1)\). On agreement both joint histograms
   are within \(O(k^{2/3})\) of each other with high probability,
   by concentration and the one-column coupling. Conditional on
   the two histograms and the common column array, assign the
   signs in each column type in the same random order, matching
   as many as possible. This is valid by exchangeability on
   outside positions before the preliminary operation. One can
   sample the two histograms independently conditional on the
   coupled arrays, so this coupling preserves both marginals.
   At most \(O(k^{2/3})\) clean blocks change. On each, the two
   preliminary laws have squared Hellinger distance at most
   \(O(k^{-1+o(1)})\) by (8) and the triangle inequality through
   the uniform law, since \(2^{-d_i}\ll\lambda^8/k\).
   Squared Hellinger distances add as upper bounds for products,
   giving \(o(1)\). The final changes cannot increase the error.
2. Suppose \(V>\lambda^8\). Here \(k\le L/20\). Call a core regular
   if \(\|(a_J)_{J\subseteq C}\|_2\le\lambda^2\).
   On it take \(\widehat\beta_J=b_J\), so
   \(\|\beta\|_\infty\le 2^{h/2}\lambda^2/\sqrt V=o(1)\).
   By Walsh inversion the harmonic cell masses of the combined
   column and sign are \((1+o(1))2^{-m-1}\), using also the bound
   \(\gamma\). Apply the [completion estimate](HECKE_FIXED_MARKS.md#why-the-product-constraint-does-not-introduce-another-test)
   to this alphabet. It gives iid harmonic letters in random
   order on the outside positions, in integrated total variation.
   This step rules out a hidden constraint from the final prime.
   Removing just the nonconstant unsigned column coefficients
   costs \(O(k2^h\gamma^2)=o(1)\) in the exponent of the product
   chi-square bound. This gives (9).

In both ranges \(\sqrt V\|\beta\|_\infty\)
is bounded by a fixed power of \(\lambda\).

### Large shifts are already observable

Before making the substitutions on clean blocks, fix the actual
hidden vectors representing the core primes. For a sum \(u_J\)
of them and a clean block the numerator sum in (5) is invariant
under its basis change. In the original coordinates the singleton
terms are \(\tau(q)(-1)^{\sum_{p\in J}M(p,q)}\). Every other term
has mean zero over the independent internal polar entries. Two
different supports of size at least two use distinct nonempty
sets of edges and have covariance zero. Thus their contribution
to a sum of the \(X_i\)'s over clean blocks has variance at most
one. The remaining singleton terms have mean \(a_J+o(1)\) up to
\(o_{\Pr}(1)\) fluctuations after summing. Here are details for
all logarithmic widths. Apart from \(O(\ell^2+h\ell)\) positions
the weight is \(\ell/((2^\ell-1)\sqrt V)=O(\sqrt V/k)\).
The exceptions have negligible total weight and the weights with
all blocks included sum to \(\sqrt V\). The distinguished-prime
coupling for sums changes \(O(\lambda+h)\) terms relative to
independent harmonic draws with high probability. The resulting
independent weighted sum has variance \(O(V/k)\). Both errors tend
to zero even after summing their bounds over \(2^h\) coordinates,
since \(V/k\ll \ell 2^{-\ell}\). Equivalently one can use the
common weight on all the coupled draws and then correct the few
exceptional positions.

In (5) and (6) set \(X_i(u)=0\) whenever the radical dimension
of the block polar form exceeds
\(r_0=\lceil\sqrt\lambda\log\lambda\rceil\).
This convention has probability \(o(1)\) of changing anything.
Indeed the probability of containing a given \(r\)-plane in the
radical of a fair alternating matrix of size \(d\) is
\(2^{-r(d-r)-\binom r2}\). There are \(O(2^{r(d-r)})\) such
planes by counting bases. The resulting bound is smaller than
every inverse power of \(k\) at \(r=r_0-1\). On occupied blocks
the one extra row and column can increase the outside nullity
by at most one. For every linear translate the complete sum of
quadratic signs has modulus either zero or \(2^{(d+r)/2}\)
at nullity \(r\), by squaring and summing over differences.
Consequently
\[
                        \max_{i,u}|X_i(u)|\le k^{-1/2+o(1)}.     \tag{10}
\]
Terms from all occupied blocks together are now negligible
uniformly.

It follows that \(T=\theta+O_{\Pr}(1)\). This proves separation
if \(|\theta|\to\infty\), since the null has bounded second
moment. Pass to bounded \(\theta\) by subsequences. For an
irregular core the nonempty shift norm is at least
\(\lambda^2-O(1)\). The centred vector in the preceding calculation
has size \(O_{\Pr}(2^{h/2})+o_{\Pr}(1)\) in integrated probability,
using the variance bounds. Thus (6) rejects on the entire true core
except at cost \(o(1)\), and the corresponding Gaussian test in
(3) crosses with probability \(1-o(1)\). Only regular cores are
needed to study what remains.

## The likelihood in a block

For a fixed core keep its random embedding. For each of the \(m\)
primes choose a distinct block with probability proportional to
the product of the selected sizes, as for a uniform injection
conditioned on distinct blocks. Its vector \(u_p\) is uniform
nonzero there by the final basis change. These vectors are
independent given the blocks. Against \(U\) the constraints on
the core have density
\[
 D_{\boldsymbol u}
   =2^{m(m+1)/2}\mathbf1_{\{Q(u_p)=t(p),\
                   M(u_p,u_{p'})=M(p,p')\ (p\ne p')\}} .        \tag{11}
\]
Indeed the vectors are independent, so these conditions specify
one quadratic on their span. All coefficients not involving
the clean internal forms are otherwise uniform. This last assertion
uses the replacement of the outside forms in occupied blocks and
of the full cross array. One can complete the \(u_p\) to bases in
their blocks in any way. The conditional biases in a clean block
use only the pairings with the \(u_p\).

Fix a clean block of size \(d=d_i\). For \(v\) in the block put
\(Bv=(M(u_p,v))_{p\in C}\). Its conditional likelihood is exactly
\[
 f_i=\mathbb E_{g\in{\rm GL}_d(2)}
     \prod_{j=1}^d\big(1+\beta(Bg e_j)(-1)^{Q(g e_j)}\big).
\]
In fact the independent cross entries are still uniform given
the change of basis, and a uniform internal quadratic remains
uniform under that change. The expansion term of size one is
\[
 \frac{d}{2^d-1}\sum_{v\ne0}\beta(Bv)(-1)^{Q(v)}
   =\sum_{J\subseteq C}\sqrt V\widehat\beta_J X_i(u_J)
\]
before the cutoff in (10). The rank here is the rank of the
**symmetric matrix indexing a character**. Evaluation at \(v\)
has matrix \(vv^t\) by the quadratic and symmetric form duality
of [Schmidt, Proposition 2.1](https://arxiv.org/pdf/1803.04274#page=4).
For \(s\) independent columns the sum of these matrices has rank
\(s\). The [orbit bound (8)](HECKE_SELMER_ORIGIN.md#how-to-erase-prescribed-linear-coefficients)
with no restrictions on \(g\) therefore bounds the squared \(L^2(U)\)
norm of the terms of size two and higher by
\(O(d^5 2^{-2d}\|\beta\|_\infty^4)\), even at a fixed \(B\).
Indeed only equal-rank coincidences survive and each weight
product is at most \(\|\beta\|_\infty^{2s}\). This is
\(k^{-2+o(1)}\) since \(V\asymp kd2^{-d}\) and
\(\sqrt V\|\beta\|_\infty\) is polylogarithmic. Cutting off the
linear term costs less than any inverse power in squared norm.
Replacing its coefficients by \(a_J\) also costs \(k^{-2+o(1)}\)
or less by (9)–(10).

For clarity we record the probability estimates for this expansion.
For any list of distinct vectors \(u\) supported outside block
\(i\), including possibly zero, the uncut variables \(X_i(u)\)
under \(U\) have mean zero and covariance
\((V_i/V)\operatorname{Id}\). Indeed two different block vectors
\(v,v'\) cancel by the linear coefficients. If \(v=v'\ne0\) but
the outside vectors differ, a fresh polar entry gives cancellation.
The cutoff changes these moments by less than any inverse power.
Use only lists of polylogarithmic size. For coefficients of
polylogarithmic norm, Taylor expansion and (10) give
\[
 \log\mathbb E_U\exp\left(\sum_u c_u X_i(u)\right)
       =\frac{V_i}{2V}\sum_u c_u^2+O(k^{-3/2+o(1)}).             \tag{12}
\]
This holds when conditioning on the restriction to any set of
blocks containing the supports and omitting \(i\). Distinct blocks
outside that set use disjoint entries. Deleting any \(O(h)\)
blocks costs \(k^{-1+o(1)}\) in the summed quadratic terms.

Replace \(f_i\) by the exponential of
\(\sum_J a_J X_i(u_J)\), normalised over the internal and cross
entries of the block. The normaliser is \(1+O(k^{-1+o(1)})\).
The exponential density is bounded below by \(1/2\) for large
\(k\), and its difference from the constant and linear terms is
\(O(k^{-1+o(1)})\) uniformly. Thus the squared Hellinger cost is
\(k^{-2+o(1)}\) per block by the squared norm estimate. Summing
costs \(o(1)\). After (11) and this approximation we have a
product of normalised exponential densities on clean blocks.

## Averaging the hidden vectors

Write \(U_\theta\) for the probability law with density proportional
to \(\exp(\theta T)\) against \(U\). Its log normaliser is
\(\theta^2/2+o(1)\). Under \(U\), \(T\) tends to a standard normal
by (10)–(12) and independence. For a fixed injection write
\(Z_J=\sum_{i\text{ clean}} X_i(u_J)\). Apart from a uniform
factor \(1+o(1)\), the new likelihood against \(U_\theta\) is
\[
  D_{\boldsymbol u}\exp\left(
       \sum_{\varnothing\ne J\subseteq C}(a_J Z_J-a_J^2/2)
                         \right).                              \tag{13}
\]
The empty term cancels, including the negligible contribution of
the occupied blocks. All likelihood calculations below concern
the exponential approximation, after the total variation errors
already justified.

### Discarding detectable embeddings

Under \(U\) the rejection test (6) costs \(o(1)\). For fixed
\(I\), use a \(1/\lambda\)-net of the unit sphere in dimension
\(2^s-1\), of size at most \((1+2\lambda)^{2^s}\) by packing balls.
The exponential bound (12) in a net direction at the threshold
gives
\[
 \Pr_U\{\mathcal S(I)>sH+w\}
     \le\exp(-sH-w+O(s+2^s\log\lambda)+o(1)),
 \qquad w=\lambda^{1/3}.
\]
The net loses \(O(1/\lambda)\) relatively in the threshold.
In the test range \(2^s\le O(\lambda^{0.087})\), with a constant
allowed to depend on \(K\). There are at most \((3e^H)^s\) choices.
Summation proves the assertion. It remains true under \(U_\theta\)
by a bounded second moment for its density.

For a proposed true embedding keep its mass in (13) only when
\[
 F_I=\sum_{\varnothing\ne J\subseteq I}(a_J Z_J-a_J^2/2)
               \le |I|H-w\qquad(\varnothing\ne I\subseteq C).    \tag{14}
\]
The condition is imposed for **all** sizes, also when the observed
scan is shorter. Given \(C\), let \(p(C)\) be the Gaussian
crossing probability in (3). The retained fraction is
\(1-p(C)+o(1)\), uniformly on regular cores. The same holds for
\(+w\). Here and below a true embedding uses \(I\) both for
the primes and their images.

We give details of the Gaussian approximation, also needed with
two embeddings. Under the block tilt from (12), the vector of sums
over distinct outside shifts has mean equal to its tilt coefficients
up to \(k^{-1/2+o(1)}\), and covariance within \(k^{-1/2+o(1)}\)
of identity in operator norm. This follows by expanding the first
and second moments against the exponential using (10), summing
the \(k^{-3/2+o(1)}\) remainders and allowing \(O(h)\) missing
blocks. The sum of third absolute moments of the centred block
vectors is \(k^{-1/2+o(1)}\). These estimates also hold for two
lists with no common nonzero vector, on the blocks outside both
supports, with the empty shift included only once.

Sandwich the simultaneous inequalities by products of smooth
cutoffs with transition width \(w\). Their first three derivative
norms are bounded by powers of \(\lambda\), since the number of
inequalities and the norms of the coefficients are. Replacing
independent centred blocks one at a time by Gaussians of their
own covariance costs \(k^{-1/2+o(1)}\) by Taylor expansion through
degree two. The Gaussian third moments obey the same bound since
each covariance trace is \(k^{-1+o(1)}\). The mean and covariance
errors then cost \(o(1)\) by coupling with the positive square root.
A Gaussian score for \(I\) has variance
\(A_I=\sum_{\varnothing\ne J\subseteq I}a_J^2\) and mean \(A_I/2\).
When \(A_I\ge\lambda/4\) its boundary probability in a strip of
width \(O(w)\) is \(O(w/\sqrt\lambda)\). For smaller variance the
upper tail is exponentially small in \(\lambda\), since \(H\ge
(1-o(1))\lambda\). This proves the claim by summation when
\(k\le L/20\). Otherwise (7) gives \(A_I\le (K+o(1))\lambda\),
so sizes above \(4K+10\) have exponentially small crossing
probability even summed over \(2^h\) possibilities. The remaining
number of inequalities is \(O((1+h)^{\lceil4K+10\rceil})\), also
small enough. The proof covers shifts of the barriers by any
bounded multiple of \(w\).

For tested sizes, \(\frac12\sum_{J\subseteq I,\ J\ne\varnothing}
Z_J^2\ge F_I\) by completing squares. Using the blocks omitted
from \(Z_J\) but present in (6) changes the vector by
\(k^{-1/2+o(1)}\) in norm by (10), negligible at this threshold.
Apply the upper-barrier assertion with \(2w\). Up to \(o(1)\)
all discarded mass is detected by (6). Together with the irregular
cores its total mass is \(p_*+o(1)\).

### Why no information is lost on acceptance

We prove that the average of (13) trimmed by (14) converges in
\(L^2(U_\theta)\) to the constant \(1-p_*\), in the sense that the
squared difference tends to zero. Its first moment was computed
above. For its second moment take two independent cores and
embeddings. Delete the union of their occupied blocks in both
lists of scores. This costs \(o(1)\) in the exponents and changes
the trimming thresholds by at most \(o(1)\) by (10). The two
prescription factors in (11) use only the restriction to this
union. The remaining scores use the other blocks and their pairings
to the union. Under \(U_\theta\) they are independent of that
restriction.

A common nonzero sum of the two vector lists is precisely a sum
of shared vectors. Indeed each embedding uses only one vector
per occupied block, and two different nonzero vectors in one
block are linearly independent over \(\mathbb F_2\). Suppose
there are \(s\ge1\) identical vectors. In the first exponential
bound the contribution of **all** its shared nonempty sums by
\(\exp(sH-w+o(1))\) using (14) on these \(s\) vectors. Drop
the other trimming indicators. All remaining vectors, keeping
the second list intact, are distinct. Their normalised exponentials
integrate to \(1+o(1)\) by (12) with the reference tilt included.
The two prescription factors together cost at most \(2^{O(h^2)}\).
The probability of at least \(s\) matches is bounded by
\((O(h^2)e^{-H})^s\), by revealing matched blocks and then their
vectors. Thus the sum of all these contributions is bounded by
\[
       2^{O(h^2)}e^{-w+o(1)}
                \sum_{s=1}^h O(h^2)^s=o(1).
\]
Counting only the locations would miss a factor \(2^\ell-1\)
per match. This is the source of the second threshold.

If there is no identical vector, the union of the two lists of
individual vectors is independent, even when some blocks are
shared. Thus the prescriptions in (11) have joint expectation
one under \(U\), and \(1+o(1)\) under \(U_\theta\) since the
reference tilt on the occupied blocks is uniformly \(1+o(1)\).
Apply (12) and the two-list Gaussian comparison above. The
nonempty scores now converge in the stated test to two independent
Gaussian lists with their respective shifts. The contribution for
these cores is at most \((1-p(C))(1-p(C'))+o(1)\). Average to
obtain the required second moment bound. The same proof with both
copies assigned the same fixed regular core gives concentration
about \(1-p(C)\). This proves the version with identities supplied,
in averaged total variation.

Consequently the retained measure is \((1-p_*)U_\theta+o(1)\)
in total mass norm. The remaining measure lies, up to \(o(1)\),
on an event of negligible mass under \(U\). Integrate the smaller
of the two densities on the complement, then use the null normal
limit of \(T\) and (12) for the bounded overlap function.
This gives (4) and the asserted test. For nonconvergent parameters
use subsequences. The overlap is at most \(1-p_*\) and at most
the overlap of the two unscaled normals. This proves the
equivalence as well. \(\square\)

## Reading the transition curves

**Proof of (1).** If \(V\le(4-\epsilon)\lambda\) then
\(V\le(2-\epsilon')H\) for some fixed \(\epsilon'>0\).
Indeed \(H\ge(1-o(1))\lambda\), and whenever \(V\) is of order
\(\lambda\), \(\ell=\log_2 k+O(1)\) and
\(H=2\lambda+O(\log\lambda)\). By (7) the Gaussian means in
(3) are then separated from all barriers by at least a constant
times \(\lambda\), with variances \(O(\lambda)\). Summing the
tails gives \(p_*=o(1)\). Equation (4) now gives (1) by splitting
the two normal densities at \(\theta/2\). The extreme lower-width
conclusion for the control follows also from the count argument
for \(|\theta|\to\infty\), which did not need the smaller core cap.
\(\square\)

**Proof of (2).** Now \(H=2\lambda+O(\log\lambda)\). All tests
of size at least two have negligible crossing probability by (7).
So do all singletons with \(|b_{\{p\}}|\le0.8\). At most one
prime up to \(Y\) has larger absolute bias, because any two polar
characters have inner product \(O(\gamma)\) and
\(2(0.8)^2>1\). If such a prime exists write \(b=|b_{\{p\}}|\).
Its crossing probability, including the cost of sampling it, is
\[
             \frac{\rho}{p+\rho}
       \Phi\left(\frac{\sqrt V b}{2}-\frac{H}{\sqrt V b}\right)
                 +o(1).
\]
The argument increases in \(b\). At one it is
\((V-2H)/(2\sqrt V)=x/4+o(1)\). Maximise the sampling probability
at the [first eligible prime](HECKE_FIXED_MARKS.md#arithmetic-and-replay).
For its polar row the bias at that prime is one and all other
coefficients including \(\mu\) are \(O(\gamma)\), by the
nontrivial column character estimate applied also with that prime
adjoined. Thus (4) gives equality. When \(V/\lambda\to v>4\)
finite, inclusion of this prime alone suffices for crossing with
high probability, while all shifts are negligible if it is absent.
\(\square\)

**Corollary (Arithmetic labels under short character sums).**
Under [hypothesis (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem),
for the actual \(t(q)=B_2(q)\) the distance tends to zero for
every \(\ell\asymp\log k\) when \(k\le L/20\).

**Proof.** Each \(b_J\) contains one individual spin multiplied
by the polar characters of \(J\). Apply the
[uniform spin estimate](HECKE_SHUFFLED_GRAPH.md#uniformity-of-the-spin-estimate)
as in the [fixed-mark argument](HECKE_FIXED_MARKS.md#how-many-candidates-can-the-singleton-test-leave),
here with no extra mark. The empty set uses just the original spin
bound. Every mean is \(O((1+\lambda^2)/L)\). Since \(V=O(k)\),
both the full squared shift and the expected squared Gaussian
linear contribution for the whole core tend to zero uniformly,
even after multiplying by \(2^h\). Apply (4). \(\square\)

## Checking the window without simulating primes

The [replay](hecke-slice-profiles/replay/check_sparse_basis.py)
computes exact finite distances for the zero-singleton control
**with uniform polar matrix**. This isolates the algebraic
transition. The [polar theorem](HECKE_SELMER_ORIGIN.md#one-quadratic-polynomial)
is asymptotic and gives no error certificate at these finite sizes.

Use the state \((s,W)\) in dimension \(i\), with \(s\) the polar
rank and \(W=\sum_x(-1)^{Q(x)}\) including zero. This labels the
orbits under basis change by
[Schmidt, Proposition 2.2](https://arxiv.org/pdf/1803.04274#page=5)
over \(\mathbb F_2\). Indeed \(W=0\) means a nonzero restriction
to the polar radical, giving quadratic rank \(s+1\). Otherwise
the sign separates the two even types for \(s>0\). After uniform
basis changes both laws are uniform within each orbit. Cross
blocks are independently fair matrices, so all information is in
the list of internal states.

To add a coordinate with singleton sign \(\sigma\), run through
the linear functions \(a\) representing its new polar entries.
The new sum is \(W+\sigma\widehat Q(a)\), where the hat is the
unnormalised Walsh transform of \((-1)^Q\). The polar rank
increases by two exactly off the polar image, by eliminating the
new row and column. The transform is supported on the coset of
the image specified by restriction to the radical, and its nonzero
values have size \(2^{i-s/2}\), by the same squaring calculation
as in (10). Their positive and negative counts are
\((2^s\pm 2^{s/2})/2\) by summing the transform. Thus the state
recursion is exact for any fixed sequence of signs, and summing
both choices at every step gives the uniform law. For width two
the zero-bit model gives equal mass to the zero form and the split
orbit, with uniform masses \(1/8,3/8\) respectively. The distance
is \(1/2\).

For equal widths \(d\), use \(n\) nearest to \((2^d-1)/d^2\).
The finite calculation sums the positive part of the difference
of the two product laws, splitting at the middle block and
sorting exact likelihood ratios in one half. Values are rounded.

| Width | Blocks | \(V\) | Exact TV | Formula (1) |
|---:|---:|---:|---:|---:|
| 4 | 1 | 1.066667 | 0.451172 | 0.394423 |
| 6 | 2 | 1.142857 | 0.408870 | 0.407020 |
| 8 | 4 | 1.003922 | 0.386805 | 0.383614 |
| 9 | 6 | 0.951076 | 0.368207 | 0.374178 |
| 10 | 10 | 0.977517 | 0.378988 | 0.378939 |

For larger widths the checker instead encloses the Hellinger
affinity by integer square roots and repeated squaring with outward
rounding. The Gaussian prediction is \(\exp(-V/8)\), by integrating
the geometric mean of the two normal densities. For widths 16,
32 and 64 the product affinities round to \(0.882480909\),
\(0.882496902\) and \(0.882496903\). Affinity is a different
statistic from total variation.

Run with Python 3.10+ and assertions enabled.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_sparse_basis.py
~~~

The checker also enumerates the forms directly through dimension
five for every singleton assignment, checks the product calculation
against direct products at three sizes, and tests the hidden shifts
from an external plane to a three-dimensional block. In particular
two distinct nonzero shifts from the same external block have zero
covariance. The finite checks do not prove the limiting laws or
decide the harmonic bias of the actual prime labels.
