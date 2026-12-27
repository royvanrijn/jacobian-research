# Detecting exceptional fixed twisting primes at 431

Fix the translating prime **before** drawing a conductor. One can
detect every failure of the uniform quadratic law with just two
statistics. The first counts the singleton values on the translated
face. The second looks for correlations between those values and
small sets of rows of the polar matrix. It can matter even if the
first count has the usual binomial law.

The [previous bound](HECKE_SELMER_ORIGIN.md#how-small-can-the-list-of-marks-be)
allowed \(O_\epsilon(k)\) exceptional marks. We give the leading
upper bound in the typical range, isolate which marks it can come
from, and give a finite [arithmetic screen](#screening-the-first-ten-marks).
We do not know a fixed prime with positive limiting discrepancy.
There **are** perfectly biased initial rows of arbitrary length,
without any conjecture. The [prescription theorem](#forcing-a-perfectly-exceptional-initial-segment)
explains why. The most striking example in the screen is the pair
28537 and 51473. It gives ten identical mixed signs, then breaks at
56569, conditionally on the leading-term input. The short-sum
hypothesis would rule out any persistent exceptional mark.

## The fixed-prime experiment

Use the [431 plane and prime set](HECKE_SELMER_ORIGIN.md#one-quadratic-polynomial)
for \(A=[1,-1,1,-9,-8]^{(-17447)}\). Thus \(\mathcal P\) consists of
primes one modulo eight, nonzero squares at \(431,73,79,239,743\),
making \(x^3-x-8\) irreducible, with zero first pairing on the plane.
Let \(L=\log\log X,\ \lambda=\log k,\ h=\lceil(\log\lambda)/8\rceil\)
and \(Y=\exp(D\lambda^2)\) for sufficiently large fixed \(D\). Take
\(k\to\infty,\ k\le L/20\). This includes \(k\sim L/384\).

Take any \(a\in\mathcal P,\ a\le Y\). Draw a uniform squarefree
product of \(k\) primes of \(\mathcal P\) other than \(a\) up to
\(X\) and label its primes by a uniform permutation. A common
conductor bound for these translated twists is \(N(A)a^2X^2\).
There is no extra splitting condition at \(a\). Put
\[
 t_p=B_2(p),\quad z(q)=(-1)^{B_2(aq)+t_a},\quad
 m(p,q)=(-1)^{B_2(pq)+t_p+t_q}.
\]
The observed data are the \(k\) signs \(z_i=z(p_i)\) and
\(\binom k2\) signs \(m_{ij}=m(p_i,p_j)\). By quadratic reciprocity
on the cube these are exactly the nonconstant coefficients, in sign
notation, of the second pairing on the face containing \(a\).
Let \(d_a\) be the total variation distance to independent fair signs.
This asks about the **whole table** and includes the singleton tests
that would be lost by keeping just a graph.

For \(J\subseteq\mathcal P\cap[2,Y]\) omitting \(a\), set
\[
 b_J=\mathbb E_q z(q)\prod_{p\in J}m(p,q),\qquad
 \theta=\sqrt{k}\, b_\varnothing ,
\]
where \(q\) has weights \(1/q\) on \(\mathcal P\cap(Y,X]\).
Generate \(C\) by including each eligible \(p\le Y,\ p\ne a\)
independently with probability \(\rho/(p+\rho)\), where
\(\rho=(k-1)/\sum_{p\in\mathcal P,\,p\le X}p^{-1}\).
One may remove \(a\) in the denominator at \(o(1)\) total cost
by summing the differences in the probabilities.
Use independent standard normals \(G_J\), one per nonempty
subset of \(C\), shared across the following tests. Define
\[
 p_a=\Pr\left\{
 |C|\le h,\quad
 \exists\ \varnothing\ne I\subseteq C:\quad
 \sum_{\varnothing\ne J\subseteq I}
 \left(\tfrac{k}{2} b_J^2+\sqrt{k}\,b_J G_J\right)
 >|I|\lambda
 \right\}.                                                     \tag{1}
\]
Both even and odd sizes of \(J\) occur.

**Theorem (Exact criterion for an exceptional mark).**
Uniformly in the stated range, with \(\phi,\Phi\) the standard
normal density and distribution function,
\[
 \boxed{\displaystyle
 d_a=1-\int_{\mathbb R}
      \min\{\phi(u),(1-p_a)\phi(u-\theta)\}\,du+o(1).}           \tag{2}
\]
In particular \(d_a\to0\) exactly when \(\theta\to0\) and
\(p_a\to0\). For \(k/L\) bounded below, a necessary condition is
that the signed harmonic sum of \(B_2(aq)\) over \(Y<q\le X\)
be \(o(\sqrt L)\). A merely qualitative half-density need not
supply this rate.

To implement the two tests put \(T=k^{-1/2}\sum_i z_i\). For a
nonempty set \(I\) of at most \(h\) vertices use
\[
 R(I)=\frac{1}{2(k-|I|)}
  \sum_{\varnothing\ne J\subseteq I}\sum_{e=0}^1
   \left(\sum_{v\notin I}z_v^e\prod_{i\in J}m_{iv}\right)^2 .
\]
Reject uniformity if any \(R(I)>|I|\lambda+\lambda^{1/3}\).
On the remaining data use the likelihood ratio
\((1-p_a)\exp(\theta T-\theta^2/2)\) for bounded \(\theta\).
For \(|\theta|\to\infty\) the singleton count alone separates
the laws. No prime identities are used by these statistics.

## Forcing a perfectly exceptional initial segment

Write \(z_a(q)=z(q)\) to display the dependence on the mark.
There is an important reversal of variables. To test a **given**
mark one needs an individual second bit. To **choose** a mark
one can use differences alone.

**Theorem (Prescribing the initial row).**
Given any distinct \(q_1,\ldots,q_s\in\mathcal P\) and signs
\(\epsilon_i\), the marks \(a\in\mathcal P\) outside that list
satisfying
\[
                        z_a(q_i)=\epsilon_i\quad(1\le i\le s)
\]
have relative density \(2^{-s}\) within \(\mathcal P\).
This also holds within each prescription of the \(s\) symbols
\((a/q_i)\). No rank-zero leading term or short-sum assumption
is needed.

There is an absolute \(c>0\) for this family with the following
uniform version. For \(a\in(R,2R]\), \(s\le c\log\log R\) and
the first \(s\) primes of \(\mathcal P\), the relative frequency
of **each** word is
\[
           2^{-s}\left(1+O\left(e^{-(\log R)^{1/4}}\right)\right)
\]
among the eligible marks, also conditional on any one prescription
of those symbols. In particular there are arbitrarily long initial
segments of maximum possible signed bias. The mark is chosen
afresh for each segment.

**Proof.** By symmetry of the twist parameter,
\[
           z_a(q_i)=(-1)^{B_2(q_i a)+B_2(a)}=(-1)^{D_{q_i}(a)}.
\]
Use the [comparison with 1](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime)
at each **fixed** \(q_i\). Its double commutator flips that
difference, fixes eligibility and all the quadratic labels, and is
trivial on every other comparison field by unramifiedness at
\(q_i\). The corresponding central translations preserve the sizes
of conjugacy classes. Chebotarev gives the first assertion. In
particular, making all the signs positive forces every \(B_2(aq_i)\)
to equal the *unknown* \(B_2(a)\). The construction does not
choose this common value.

For uniformity take the compositum \(E\) of these bounded-degree
Galois fields, the fixed eligibility field and the label fields.
Its degree \(d\) and
\(H=\log(|\operatorname{disc}E|d^d)\) satisfy
\[
             d+H\le \exp(O(s+1)).
\]
Indeed the fixed prime theorem gives \(q_s\ll s\log(2s)\). Each
factor has log discriminant \(O(1+\log q_s)\) by the ramification
bound in the comparison. Multiply degrees and use submultiplicativity
of root discriminants. Choose \(c\) small enough that
\(d+H\le(\log R)^{1/4}\) eventually.

To change one specified bit, pair conjugacy classes by the
corresponding central translation
\(z\), retaining the quadratic labels. We detail why this gives an
error smaller than even the mass of one word. Use
[Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)
with the abelian subgroup \(\langle g,z\rangle\) for the classes of
\(g,zg\). The log conductor parameter is \(O(H)\) by
conductor–discriminant and the intermediate field degree is at
most \(d\). As in the
[paired class estimate](HECKE_GROWING_PAIRINGS.md#removing-the-individual-bits),
a real zero at distance \(\gg 1/H\) costs
\(O(\exp(-c_1\log R/H))\) relatively to the trivial main term.
Any closer exceptional zero is simple and contributes equally to
the two classes. Indeed write \(z=[b,h']\). In the factorisation
for \(\langle b,z\rangle\) the unique vanishing character is
invariant under \(h'\) and therefore kills \(z\). Thus the zero is
already in the zeta function of \(E^{\langle z\rangle}\), so the
vanishing character in the factorisation for \(\langle g,z\rangle\)
kills \(z\) as well. This works with the same small constant in
the simple-zero region for both subgroups.

Importantly, the two class counts agree to **relative** error
\(O(\exp(-c_2(\log R)^{3/8}))\) even on the interval \((R,2R]\).
This follows from the multiplicative errors in Theorem 1.4 since
\(\sqrt{\log R/d}\ge(\log R)^{3/8}\). In the only delicate case
the common main term apart from the class proportion is
\(M(x)=\operatorname{Li}(x)-\operatorname{Li}(x^\beta)\),
\(\beta>1/2\). The error at the endpoints is harmless because
\[
 M(R)\le\frac{2R}{\log R}(1-R^{\beta-1}),\qquad
 M(2R)-M(R)=\int_R^{2R}\frac{1-t^{\beta-1}}{\log t}\,dt
 \ge\frac{R}{\log(2R)}(1-R^{\beta-1}).
\]
Thus we need no prime theorem giving the expected mass of each
moving prescription of quadratic symbols. That prescription
is nonempty by inertia at the \(q_i\) in the label compositum
over the eligibility field. Summing paired classes preserves the
relative estimate. The two counts for words differing in one
bit therefore have ratio \(1+O(\exp(-c_2(\log R)^{3/8}))\).
At most \(s\) flips connect any two words. Normalising these
counts proves the assertion. \(\square\)

For fixed \(p\) outside the probes the same conclusion applies
to the mixed scores \(z_a(q_i)m(p,q_i)\), by changing the target
word. In the growing statement one can take any \(p\) outside the
probes and the sampling interval. In particular a candidate selected
for maximum bias on a finite sample has a different interpretation
from a single prime with nonvanishing discrepancy in (2).


## Why the product constraint does not introduce another test

We spell out a smoothing step. A law close in weak convergence
for column sums would not exclude an invisible parity restriction.
In particular the prime used to complete the product may depend
on **every** preceding prime.

Use the [distinguished-prime model](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime).
Replace the polar entries between primes above \(Y\) by fresh
fair signs, keeping all other entries, the \(z_i\) and the set of
small prime identities. The replacement follows from the
[marked row estimate](HECKE_SELMER_ORIGIN.md#how-small-can-the-list-of-marks-be)
with one extra individual bit. It holds after exclusion of \(a\)
since that event has probability bounded below. The actual set
of small primes has the law of \(C\) up to \(o(1)\) in total
variation, with \(|C|\le h\) with high probability. Conditional
on its identities the outside columns have letters
\[
                 \left(z(q),(m(p,q))_{p\in C}\right).
\]
Write \(B=2^{|C|+1}\) and \(\nu\) for the harmonic letter law on
\((Y,X]\).

**Completion estimate.** On cores with \(\min_j\nu_j\ge 1/(2B)\),
after permutation of the outside positions one can replace the
entire array of outside letters by independent draws from \(\nu\)
at \(o(1)\) total variation cost averaged over the cores. The
letters can be arbitrary functions of a single prime and the core.
An estimate conditional on the values of the large primes is
neither needed nor asserted.

For the proof draw \(k-1\) harmonic primes, imposing distinctness
and sum of logarithms below \(\log X\), then complete by a
log-weighted eligible prime up to \(X\) divided by their product.
This change costs \(o(1)\) by the cited model. Use the original
unconditioned denominator throughout, since the conditioning has
mass bounded below. Ignore collisions above \(Y\) at cost
\(O(k^2/Y)\). Up to \(o(1)\) the last prime is outside, and its
probability of a given letter is a function \(g_j(u)\) of the
remaining log budget \(u\). In defining \(g_j\) drop the exclusion
of previously used primes. Indeed \(u>2\log Y\) except on a set
of probability \(o(1)\) by the boundary estimate in that model,
and exclusions cost \(O(k\log(X/d)/(X/d))\) for budget
\(\log(X/d)\), counting only primes in range. The fixed-field
prime theorem gives
\[
 \sum_j |g_j(u')-g_j(u)|=o(1)
 \quad\text{for } u>2\log Y,\quad |u-u'|\le 2/k^2.
\]
Use that a change in cutoff affects just an interval at the top,
regardless of the colouring.

It suffices to replace this last letter by one fixed letter in
the histogram. Here are details accounting for the dependence.
Set \(U=\log X\), \(\eta=k^{-1/3}\). Among the first \(k-1\) primes
call an outside draw low if its logarithm is at most \(U^{1-2\eta}\).
With probability \(1-o(1)\) there are \(l\ge k/2\) low draws and
at least one draw with log in a complete dyadic interval
\([V,2V]\subset[U^{1-\eta},U]\). Indeed the latter intervals have
total harmonic probability \(\eta+O(1/L)\). Fix the categories
and the first such position and bin. Freeze the other nonlow
draws. Before imposing the budget, the low draws and this one
reserved draw are independent. Distinguish the reserved letter
by a sum over its possibilities, without conditioning on a rare
letter. Each low letter still has probability at least \(1/(3B)\)
as the removed harmonic fraction is \(O(\eta)\).

Add independent uniform noise on \([0,k^{-3}]\) to these
logarithms, leaving the letters unchanged. The preceding continuity
and boundary estimates show this costs \(o(1)\) for any bounded
histogram test including the budget indicator. The reserved log
density is \(O(1/V)\), even for the submeasure of any one letter.
The low log density is bounded above and below by constant multiples
of \(1/(Lu)\) at log \(u\), except within \(k^{-3}\) of its ends
where just the upper bound is needed. This follows by partial
summation on log intervals of width \(k^{-3}\) from the fixed-field
prime theorem with error \(O(e^{-c\sqrt{u}})\) relative to the main
scale. Take \(D\) large so this error is \(o(k^{-3})\). The two
end strips have negligible mass. Only the **uncoloured** prime
theorem enters these density estimates.

For any real \(t\), let
\(\mu_t(j)=\mathbb E[e^{itu}{\bf1}_{\text{low letter}=j}]\)
for one smoothed low draw. Regard these as masses on the histogram
unit vectors \(e_j\). With convolution on histograms, uniformly
in \(t,i,j\),
\[
 \left\|(\delta_{e_i}-\delta_{e_j})*\mu_t^{*l}\right\|_1
             \ll \sqrt{B/k}+\exp(-c k/B^3).                     \tag{3}
\]
Indeed, if \(|t|u\le k^{-2}\) except on mass \(1/(6B)\) or
less, each of \(i,j\) has at least \(1/(6B)\) slow mass.
Remove the phase on just equal portions \(1/(6B)\) of the two
slow masses. The error in the convolution norm is \(O(1/k)\).
The number of draws from these portions in the binomial expansion
has mean \(l/(3B)\), and the rest has total variation bounded
by its complementary mass per draw. Conditional on \(s\) such
draws, shifting one count costs at most twice the largest mass
of a fair binomial of size \(s\), hence \(O((1+s)^{-1/2})\).
This gives the first term.

Otherwise \(|t|u\ge 8\pi\) on mass \(\gg 1/B\), since the
intervening log interval has mass \(O(\log k/L)=o(1/B)\).
After dropping the partial periods at its ends we retain mass
\(\gg 1/B\), as two partial periods cost \(O(1/L)\).
On each whole period the density is comparable to uniform.
Whatever the assignment of the letters, a fixed fraction is at
angular distance \(\gg1/B\) from all \(B\) arguments of
\(\mu_t(j)\), by the length of the union of short arcs. Taking
real parts after rotating each letter by its argument gives
\(\sum_j|\mu_t(j)|\le 1-c/B^3\). This proves (3).

For each reserved letter and each completion letter \(i\), compare
putting \(i\) or the fixed \(j\) in a bounded test on the final
histogram. The budget weight is \(g_i\) times the indicator of
positive budget, evaluated at a constant minus the reserved and
low log sum. Truncate this function to the possible range of
that sum, of length \(O(V)\) since \(kU^{1-2\eta}=o(V)\).
Its \(L^2\) norm is \(O(\sqrt V)\), and that of the reserved
subdensity is \(O(1/\sqrt V)\). Fourier inversion after convolving
these two functions costs \(O(1)\) in Fourier \(L^1\) by Plancherel
and Cauchy–Schwarz. At each frequency the signed difference
against the low draws is bounded by (3). Summation over at most
\(B^2\) letter pairs still costs \(o(1)\), since
\(B=O(\lambda^{0.087})\). This proves the claimed replacement
of the completion letter. The use of a reserved prime is what
allows an arbitrary dependence on the remaining budget.

Finally use the [product cutoff](HECKE_SELMER_ORIGIN.md#the-product-cutoff)
at \(Z=X^{1/k^4}\), testing the budget on the draws above \(Z\)
alone. There are \(O(\lambda)\) such draws with high probability.
The other outside draws are now independent harmonic primes up to
\(Z\). Changing their letter law to \(\nu\) costs \(o(1)\) in
total variation, since the one-draw distance is \(O(\lambda/L)\)
and the product chi-square bound is
\(\exp(O(kB\lambda^2/L^2))-1=o(1)\).
The \(O(\lambda)\) prescribed letters, including the completion,
are hidden by permutation. At \(s\) overlapping prescribed
positions two injections cost at most \((2B)^s\) in the second
moment against \(\nu\), and the probability of at least \(s\)
overlaps is \(O(\lambda^2/k)^s\). This proves the completion
estimate. Knowing the histogram suffices because the order is
uniform.


## Proof of the criterion

The [small-prime column calculation](HECKE_SELMER_ORIGIN.md#why-the-core-does-not-select-a-polar-graph)
bounds all nonconstant column means omitting \(z\) by
\(O((1+\lambda^2)/L)\). In sign notation the other means are
exactly \(b_J\). The [coupling for sums](HECKE_SHUFFLED_GRAPH.md#a-distinguished-prime)
allows \(O(\lambda)\) columns to be changed relative to independent
draws with law \(\nu\). This is sufficient to see that if
\(|\theta|\to\infty\), then \(T=\theta+O_{\Pr}(1)\) whereas
the null statistic is tight. Otherwise pass to a subsequence
with \(\theta\) bounded.

Write \(w=\lambda^{1/3}\). On the fair model the probability of
rejecting by the scan is \(o(1)\). Indeed the
[null net estimate](HECKE_SHUFFLED_GRAPH.md#the-two-sides-of-the-scan-threshold)
applies to the column characters in \(R(I)\). They still have
identity covariance and squared norm at most \(2^{|I|+1}\). The
logarithmic cost beyond \(-|I|\lambda-w\) is
\(O(h+2^{h+1}\log\lambda)=o(w)\).

For a core \(C\) write \(p(C)\) for its conditional crossing
probability in (1). When the Euclidean norm of
\((\sqrt{k} b_J)_{\varnothing\ne J\subseteq C}\) exceeds
\(4\sqrt{h\lambda}\), the whole core crosses with probability
\(1-o(1)\) in the Gaussian experiment. The same holds for the
actual score on these cores in integrated probability. Use the
coupling for sums and the \(O(2^{h+1})\) second moment bound on
the squared norm of the centred normalized column sums. We can
therefore discard these cores in bounding the law on acceptance.

On the remaining cores Walsh inversion gives all cell probabilities
\((1+o(1))/B\). Apply the completion estimate, then use an
independent model on outside letters in which
\[
 \Pr(z=\pm1)=(1\pm b_\varnothing)/2,\qquad
 \Pr(m=\xi\mid z)=2^{-|C|}\left(1+z
      \sum_{\varnothing\ne J\subseteq C} b_J\prod_{p\in J}\xi_p\right).
                                                               \tag{4}
\]
Indeed the omitted means without \(z\), and the changes to them
of size \(b_\varnothing b_J\), cost
\(O(k2^h((1+\lambda^2)^2/L^2+h\lambda/k^2))=o(1)\)
in the exponent of the product chi-square bound. Keep the actual
internal signs on a uniform injection of the core.

Compare with the law \(Q_\theta\) of iid vertex signs with that
bias and fresh independent fair polar entries, including at the
core. Trim the arithmetic model by requiring **all** true-core
subsets to have score at most \(|I|\lambda-w\).
Conditional on any typical list of vertex signs consistent with a
given core injection, the probability of keeping it is \(1-p(C)+o(1)\),
uniformly. The same holds for the barrier with \(+w\).
To verify this, the weighted characters
\(z_v\prod_{i\in J}m_{iv}\) on outside vertices have means \(b_J\)
by (4). Their centred normalised sums have covariance within
\(O(2^h\sqrt{h\lambda/k})\) of identity in operator norm. The
unweighted characters have means \(z_v b_J\), so take as typical those lists with
\(\left|\sum_i z_i\right|\le\sqrt k\lambda\),
of probability \(1-o(1)\) under either law. Their normalized
drifts are then \(o(1)\) in norm. The centred squared norms of
both lists are \(O_{\Pr}(2^h)=o_{\Pr}(w)\). Internal columns
change each normalized sum by \(O(h/\sqrt k)\).
Apply the [Taylor replacement for the linear scores](HECKE_SHUFFLED_GRAPH.md#the-two-sides-of-the-scan-threshold)
to the independent weighted list. It uses only bounded third
moments and the covariance of the sum, so identical distributions
are unnecessary. The same error
\(O((2^h\sqrt{h\lambda}/w)^3 2^{3h/2}/\sqrt{k})\)
tends to zero. The normal boundary error is
\(O(2^h w/\sqrt\lambda)+o(1)=o(1)\).
This proves the assertion on the stated typical vertex labels.
It also shows that the discarded mass is \(p_a+o(1)\) and lies
on rejection up to \(o(1)\).

Here are details that rule out any extra information on acceptance.
Work conditional on a typical list of vertex signs. The weight
of an injection of \(m=|C|\) labelled core vertices, relative to
the uniform injection, is multiplied by the indicator that its
prescribed signs match, divided by their probability under
\(Q_\theta\). This multiplier is at most \(3^m\) and averages to
\(1+o(1)\) over injections, uniformly by sampling without replacement
from the typical list. Thus the trimmed mass conditional on the
signs, relative to \(Q_\theta\), is \(1-p_a+o(1)\).

For its second moment compare two injections. Project each
likelihood onto the polar entries common to the injections, as
in the [overlap argument](HECKE_SHUFFLED_GRAPH.md#averaging-the-likelihood).
If they overlap on \(s\ge1\) vertices, project first to these
rows outside the first core. The maximum conditional likelihood
there is bounded by the exponential of the sum of the two empirical
relative entropies against uniform, each multiplied by the number
of columns with its vertex sign. This is because (4) is iid
within either sign. That sum is at most
\[
                         s\lambda-w+o(1).
\]
In fact write \(N_+,N_-\) for the two sample sizes and \(S_{J,\pm}\)
for the unweighted character sums within the two groups. The
quadratic entropy terms are
\(\sum_{J\ne\varnothing,\pm}S_{J,\pm}^2/(2N_\pm)\).
Replacing \(2N_\pm\) by \(k-s\) costs \(o(1)\) by typicality and
trimming. Adding or removing the \(O(h)\) internal columns likewise
costs \(o(1)\). The resulting sum is exactly \(R(I)\), by adding
and subtracting the two sums. The relative cell errors are
\(O(\sqrt{2^h h\lambda/k})\), so the cubic remainders cost \(o(1)\).
The remaining shared entries cost \(2^{O(h^2)}\).
Including the vertex weights, the total overlap contribution is
at most
\[
  3^{2h}2^{O(h^2)}\sum_{s=1}^h (2h^2/k)^s
                         \exp(s\lambda-w+o(1))=o(1).
\]
For disjoint injections just the rectangle between the cores is
shared. Conditional on the two column histograms of one injection,
one histogram per vertex sign, its projection on the rectangle
is within a factor \(1+o(1)\) of uniform by the same cell bounds
and sampling at most \(h\) columns without replacement. Trimming
respects these permutations. Thus disjoint injections give at most
\((1-p_a)^2+o(1)\) in total. This proves concentration of the
trimmed likelihood in conditional \(L^2\). The atypical vertex
lists cost \(o(1)\) also under the trimmed measure by the elementary
binomial tail with at most \(h\) prescribed signs.

Consequently, in total mass norm the trimmed measure differs by
\(o(1)\) from \((1-p_a)Q_\theta\). Its complement is detected by
the scan at negligible null cost. Under the null
\[
 \log(dQ_\theta/dQ)=\theta T-\theta^2/2+o(1)
\]
for bounded \(\theta\). The central limit theorem applied to
the bounded overlap function \(\min(1,(1-p_a)dQ_\theta/dQ)\)
gives (2), taking convergent subsequences of the two parameters.
This proves the criterion. \(\square\)

### How far to search

It suffices in (1) to keep only sets with
\(\prod_{p\in J}p\le k\), independent of the size of the fixed
mark. In particular no numerical search over primes up to
\(Y\) is needed for the small auxiliary rows. The prime being
averaged still ranges up to \(X\).

Indeed first move the lower cutoff in the averages to
\(W=\exp(\exp(\lambda^2))\). The vector of shifts changes by
\(O(2^{h/2}\sqrt k(1+\lambda^2)/L)\) in norm, negligible even
after multiplication by \(\sqrt{h\lambda}\). As in the
[product truncation](HECKE_SHUFFLED_GRAPH.md#only-products-at-most-the-graph-size-matter),
large shifts cross with high probability and for the others the
normal boundary estimate applies. The column functions indexed
by distinct sets have inner products given by the nonempty
symmetric differences of their polar rows, since \(z^2=1\).
Thus Bessel applies to **all** sizes here. The expected deleted
squared shift length is at most \((1+o(1))20^h\), using
\(\rho\le20\) and the probability that a given set occurs.
With high probability the cost in every score is then
\(O_{\Pr}(\lambda^{0.39})\) by Cauchy–Schwarz as in the
linked truncation. The normal boundary error still vanishes
since \(0.39+0.087<1/2\). A vertex in no retained set can
only raise the barrier. Move the lower cutoff back to \(Y\)
to conclude.

## How many candidates can the singleton test leave?

**Corollary (A constant in the exceptional-prime bound).**
For fixed \(0<\epsilon<1\), put \(t_\epsilon=
2\Phi^{-1}((1+\epsilon)/2)\). In the same range,
\[
 \limsup_{X\to\infty}\ \frac1k
 \#\{a\in\mathcal P:a\le Y,\ d_a>\epsilon\}
                 \le \frac{2}{\pi t_\epsilon^2}.                 \tag{5}
\]
For any fixed \(0<\eta<\epsilon\), all but
\(O_\eta(k/\log k)\) marks have
\(\left|d_a-(2\Phi(|\theta|/2)-1)\right|\le\eta\)
for sufficiently large \(X\).

**Proof.** By (2) the error from ignoring the row test is bounded
by \(p_a+o(1)\). A conditional crossing with probability bounded
below requires
\(k\sum_{\varnothing\ne J\subseteq C} b_J^2\ge\lambda/2\),
by a normal tail bound and union bound. Sum expectations of this
energy over \(a\). Up to constant signs the means are
\(\mathbb E[\tau(q)\chi_{J\cup\{a\}}(q)]\) in
[the Bessel bound (5)–(6)](HECKE_SELMER_ORIGIN.md#how-small-can-the-list-of-marks-be).
Use its cutoff \(W=\exp(\exp(\lambda^2))\) here. Moving from \(Y\)
to \(W\) costs \(O((1+\lambda^2)/L)\) per mean, negligible in the
norm of **each** shift vector before applying Bessel. The expected
sum over marks after this move is \(O(k)\). This proves the
\(O_\eta(k/\log k)\) assertion.

For the other marks in (5) we need
\(|\theta|\ge t_{\epsilon-\eta}\).
Again move to \(W\), changing each normalized mean by \(o(1)\).
On a list of \(N\) such primes use
\(m(a,q)=(-1)^{t_a+D_a(q)}\), where \(D_a(q)=B_2(aq)+B_2(q)\).
Choose signs \(\sigma_a\) to align the means of
\(z(q)=\tau(q)m(a,q)\). Then
\[
 \frac{N}{\sqrt k}(t_{\epsilon-\eta}-o(1))
 \le\mathbb E_{W<q\le X}\left|\sum_a\sigma_a m(a,q)\right|.
\]
For \(N\to\infty\) the right side is
\((\sqrt{2/\pi}+o(1))\sqrt N\). Indeed Bessel first gives
\(N=O_\epsilon(k)\) for \(\eta<\epsilon/2\). In any fixed moment
of the normalized sum the surviving monomials are exactly those
of independent fair signs up to a total error bounded by
\(N^{j/2}O(\exp(-\tfrac12\exp(\lambda^2/4)))\) at moment \(j\),
by the [uniform character estimate](HECKE_SELMER_ORIGIN.md#why-the-core-does-not-select-a-polar-graph).
Normal moment determinacy and bounded second moments give
convergence of the absolute first moment. Bounded \(N\) is
harmless. Let \(\eta\) decrease to zero. \(\square\)

The constant cannot be improved **using polar equidistribution
alone**. In a synthetic model preserve every \(m(p,q)\) and replace
\(\tau(q)\) by the majority of \(m(a,q)\) over an odd list of
\(N\sim\alpha k\) eligible primes \(a\le Y\). Set the new singleton
values arbitrarily on the list and define the new pair values by
quadratic interpolation. The sum of the aligned harmonic means
above \(W\) now attains the absolute-moment bound. In fact for
these means \(u_a\),
\(\sum_a(\sqrt N u_a-\sqrt{2/\pi})^2/N=o(1)\).
To see this, approximate the sign of the normalized sum in \(L^2\)
of a standard normal by a fixed polynomial. The approximation
error passes to the limit by the moment bounds and continuity
off zero. Bessel bounds the squared error of the vector of
coefficients by this mean square error up to \(o(1)\).
For a polynomial the coefficients agree up to a negligible
error by the same fixed-moment estimate and symmetry of the
independent model. Their average for the sign function was
computed above. This proves the assertion. Taking
\(\alpha<2/(\pi t_\epsilon^2)\) makes all but \(o(k)\) of this list
exceptional already by the singleton central limit test. The
latter uses just the coupling for sums, valid for arbitrary
individual signs. This construction changes the arithmetic
singleton data and produces no actual exceptional prime.

**Corollary (No exceptions under the short-sum hypothesis).**
Under [hypothesis (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem),
\(\max_{a\in\mathcal P,\ a\le Y}d_a=o(1)\) in the stated range.

**Proof.** The means for \(J\), including the empty set, contain
one spin times the ray characters of \(J\cup\{a\}\), up to a
constant. The [fixed-field spin argument](HECKE_SHUFFLED_GRAPH.md#uniformity-of-the-spin-estimate)
allows their product for any size up to \(h+1\). Its conductor
still has logarithm \(O(\lambda^2\log\lambda)\). Parity of the
size was used there only to leave one spin, already present here.
Thus every mean is \(O((1+\lambda^2)/L)\). Both parameters of (2)
go to zero uniformly. \(\square\)

This application uses the extension in the linked argument.
[Koymans–Milovic, Theorem 1](https://arxiv.org/pdf/1809.09597#page=2)
assumes a Galois field, excludes inverse pairs and still assumes a
short character sum estimate. It is not by itself a theorem on
these varying marks.


## Screening the first ten marks

**Corollary (Conditional finite screen).**
In the first ten primes of \(\mathcal P\), only 6217 and 22993 retain the direction of their
signed harmonic mean both on deleting the smallest observation
and on taking the next ten primes. **Neither** keeps that direction
on the ten primes after those. In the reverse direction, among
the 45 pairs from primes 11–20 there is exactly one perfect mixed
score on primes 1–10. This statement about second pairings
follows from [the elliptic quotient and full order formula](HECKE_PRIME_SPIN.md#absolute-central-values-and-full-group-orders) or from [the rank-zero input (BSD0)](HECKE_PRIME_SPIN.md#reading-every-stage-under-the-rank-zero-bsd-input).
The coefficient computations below are independent of (BSD0) and
of the short-sum assumption.

For a sample \(S\) use the signed mean of \(z(q)\) with weights
\(1/q\) on \(S\setminus\{a\}\), divided by their sum. Positive means
favour agreement with the mark's own bit. Screen on the first ten
primes, test the direction on primes 11–20, then take just the two
survivors to primes 21–30. Deletion in the third column applies only
to the screen. The follow-up columns use disjoint prime intervals.

| Mark | First nine others | Delete smallest | Next ten | Last ten |
|---:|---:|---:|---:|---:|
| 11497 | +.872 | +.797 | −.245 | |
| 19417 | +.788 | +.669 | −.325 | |
| 2393 | −.525 | −.381 | +.569 | |
| 6217 | −.520 | −.204 | −.387 | +.436 |
| 22993 | +.516 | +.248 | +.459 | −.045 |
| 28097 | +.412 | +.090 | −.044 | |
| 27457 | +.333 | −.034 | −.370 | |
| 5393 | +.310 | −.163 | +.525 | |
| 15193 | +.278 | −.135 | −.148 | |
| 7673 | +.053 | −.541 | +.271 | |

The two retained rows make the same prediction in the original
coordinates. Since \(C_{6217}=16\) and \(C_{22993}=56\), their
own bits are zero and one respectively. Both rows favour
\(B_2(aq)=1\), meaning an exact \((\mathbb Z/4)^2\) primary group.
Each gives 6 of 9, then 7 of 10. The last ten give 3 and 5,
respectively. The first mixed test uses \(z(q)m(p,q)\) on the
other eight primes. Among the 45 unordered pairs the largest
absolute score is \(+.856\) for \(15193,28097\). This falls to
\(-.100\) on primes 11–20. We have not scanned larger sets here.

There is a stronger example when we exchange the sets of marks and
observations. Take as marks two primes from positions 11–20 and
probe them on the first ten. The unique perfect pair is
\(a=28537,\ p=51473\). It has \(C_a=64,\ C_p=40\), hence
\(t_a=0,\ t_p=1\). Its ten mixed signs are **all negative**. Equivalently
\[
                    B_2(28537q)+B_2(51473q)=B_2(q)
                     \qquad(q\text{ among the first ten}).
\]
Test this same equality on the primes in positions 21–30, which
were not used to select the pair. It fails at 56569, 60961 and
62929, leaving seven matches with a signed mean of \(-.342\).
The selected direction has reference tail \(164/1024\) on this
last sample. The earlier ten were selected for agreement and
must not be treated as ten further independent confirmations.

As a scale check, orient each row by the sign on the first sample.
For independent fair signs on the next ten primes, enumerate all
1,024 possibilities with those actual weights. The one-sided tail
counts for 6217 and 22993 are 126 and 77. The best of all ten rows,
5393, has count 56. Equal sums from two different sign patterns
are impossible by clearing denominators and reducing modulo each
prime. Thus in a model of fresh independent fair cross edges,
conditional on the first sample, the probability of a tail count
at most 56 on at least one row is \(1-(1-56/1024)^{10}=0.4302\)
to four decimals. This calculation calibrates the screen only.
It imposes no independence on arithmetic prime pairs. These short
intervals also differ from the range \((Y,X]\) in (1). Even
sign agreement on every interval would not prove exceptionality.

### Arithmetic and replay

To prove the finite statement put \(C_m=C(17447m)\) as in the
[coefficient calculation](HECKE_PRIME_SPIN.md#an-independent-coefficient-test).
The same comparison with 19417 works for each of the 30 singletons
and 185 products. In fact the negative discriminant is fundamental,
one modulo eight and inert at 431. Each extra twist prime is a
three-cycle with Tamagawa factor one. The two-Selmer plane survives
the first pairing throughout. The period scales as the inverse square root of the absolute discriminant and the embedding packets at 431 are unchanged. Thus (10) applies to these products. As in that calculation nonvanishing
gives rank zero and finite Sha, and (BSD0) gives primary order
\(2^{2(v_2(C_m)-1)}\). If the coefficient vanishes, a second bit
one would force corank zero, contradicting (BSD0). Therefore
\[
 (-1)^{B_2(m)}=(-1)^{C_m/8}.
\]
In particular for the pair test the exponent is
\((C_a+C_{aq}+C_p+C_{pq}+C_q)/8\), including the singleton at
the moving prime.

The largest argument \(17447m\) is 78,777,794,136,751. We use a
different enumeration to go beyond the range of the original
checker. Take the same [26 weighted lattices](HECKE_PRIME_SPIN.md#replaying-the-table).
For each one count
\[
 a n=\ell^2+431(Ay^2+2Byz+Cz^2),\qquad \ell\equiv by+cz\bmod a,
 \qquad AC-B^2=4a .
\]
Here \(a\) denotes a matrix entry. One of the two opposite
nonzero roots for \(\ell\bmod431\) counts one representative
up to overall sign. The residual binary target is strictly positive
because \(0<a<239\) and \(v_{239}(n)=1\). Divide the form and
target by the content, skipping nonintegral targets. Use
[PARI qfbsolve, flag 3](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Arithmetic_functions.html#qfbsolve)
for all orbits including imprimitive solutions. Restore both signs
before testing the congruence. The only larger proper unit group
encountered is for \([1,1,1]\), where the powers of
\((y,z)\mapsto(-z,y+z)\) give all six rotations. Each passing
pair specifies exactly one integer first coordinate. Summation
with the integral Brandt weights gives the stored coefficients.

Run [check_fixed_marks.py](hecke-slice-profiles/replay/check_fixed_marks.py)
with Python 3.10+ and assertions enabled for the recorded table.
Use Sage and PARI/GP with the controls option to regenerate the
prime list, singleton coefficients and the \(19417\cdot2393\)
control. Eligibility uses the same fixed Selmer plane and PARI
first Cassels pairing test as in the prime calculation. Full replay
also recomputes every product by the binary form enumeration.

~~~sh
cd research/arithmetic/hecke-slice-profiles/replay
python3 check_fixed_marks.py
sage -python check_fixed_marks.py --controls
sage -python check_fixed_marks.py --replay --jobs 3
~~~
