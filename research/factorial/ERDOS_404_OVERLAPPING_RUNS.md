# Two factorial runs with overlapping frequency digits

At \(p=257\), two separated physical runs can test almost exactly
the **same** digits of a frequency numerator. At each prescribed
boundary, for almost all the pairs below, the price of passing a
second run under uniform counting is still the full single-run
exponent, even conditional on passing the first. More precisely
we prove an upper bound on the conditional fraction. The two
runs need one common continuation.

For runs of \(m\) sites the bounds on the joint fraction are
\[
  W^{-(5/8-o(1))m}\quad\text{for the linked tests},\qquad
  W^{-(0.74-o(1))m}\quad\text{for the absolute distances}.
\]
The [single-run exponents](ERDOS_404_LINKED_INTERVALS.md#how-many-incoming-states-can-work)
are \(5/16\) and \(0.37\). The gap can be \(m\lfloor\sqrt{\log W}\rfloor-m\)
sites long. Treating the convex hull as one run would exceed
the available precision in the general resultant bound.

Two determinants enter. The first cancels the entire factorial
product across the gap. A common complex evaluation then constrains
the ratios of leading coefficients of short relations. The second
determinant shows that many nearby leading positions would force
those ratios onto a rational linear fractional function of very
small height. The factorial recurrence rules this out.

These are uniform counts at fixed lower prefixes. At a missed target
the spectrum of a legal witness law would have to concentrate on
the exceptional pairs. We give that implication below. We do not
exclude such concentration or prove infinite lifting.

## Two runs and one choice of digits

Use the [state at a cut](ERDOS_404_LINKED_INTERVALS.md#state-at-a-cut).
Here \(p=257,\ R\le r<R^3\) in the cubing schedule starting at 19,
\(W=p^{\lceil9\log_p R\rceil},\ p^r\mid N>0,\ A=N-W\),
\(J(x)=v_p(x!)\), and \(D=J(W-1)\). For \(R-1<t\le r\)
a fine frequency is described by a unit \(z\bmod p^{D+t}\).
Put
\[
 x_i=z(i!/A!)/p^{D+t}\pmod1,\qquad
 u(i)=t+J(N-1-i).
\]
The state \(z\bmod p^{u(i)}\) determines the phases from \(i\)
onwards, since \(v_p(N-j)=v_p(j)\) for \(0<j\le W\).
All asymptotics are as \(R\) grows and allow arbitrary additional
divisibility of \(N\).

Set \(L=\lfloor W^{1/4}\rfloor,\ H=\lfloor W^{1/16}\rfloor\).
Take the largest multiple \(m\) of \(L\) at most
\(\sqrt{W/(100p\log_p W)}\). In the first half starting at \(A\)
form a grid of whole runs of \(m\) sites, dropping the remainder.
Consider runs starting at \(n,n+T\), both on the grid, with
\[
 2m\le T\le m\sqrt{\log W},\qquad
 g=\lceil 5m^2\log_p W\rceil,\qquad K=\lfloor W^{0.371}\rfloor .
\]
Write \(u=u(n)\) and \(d=u-u(n+T+m)=O_p(T+a)\), where
\(a=\log_p W\). This follows by counting multiples of each
\(p\)-power. In particular
\[
           d=o(m\log W),\qquad d<g<u
\]
for large \(W\), since \(u\ge W/(3p)\). The two bands of \(g\)
digits ending at \(u(n)\) and \(u(n+T)\) overlap in \(g-o(g)\)
digits.

With \(s=N-n\) define the polynomials
\[
 U_i(X)=\prod_{j=1}^i(X-s+j),\qquad
 V_i(X)=\prod_{j=1}^i(X-s+T+j),\qquad B(X)=U_T(X).
\]
For a prescribed unit \(z\bmod p^{u-g}\), lifting uniformly
through \(u\) gives the joint phase vector, up to a fixed translation,
\[
   \frac{v}{p^g}
       \big((U_i(N))_{i<m},\ (B(N)V_i(N))_{i<m}\big),\qquad
                      v\bmod p^g\ \text{uniform}.                 \tag{1}
\]
Indices start at zero. The initial factorial unit permutes \(v\).
The multiplier \(B(N)\) generally has positive valuation.

A relation of height \(b\) consists of integer coefficient vectors
bounded in absolute value by \(b\), giving
\[
 P=\sum_{i<m}c_iU_i,\qquad Q=\sum_{i<m}e_iV_i,\qquad
              P(N)+B(N)Q(N)=0\bmod p^g.                          \tag{2}
\]
The zero vectors are included. A relation with a nonzero component
has the corresponding nonzero polynomial by triangularity.

## Eliminating the gap

**Lemma (One complex point for all two-run comparisons).**
There is one \(\xi\in\mathbb C\), common to every grid pair at
this \(N,W\), at which any two relations of height \(2K\) on the
same pair satisfy
\[
                    P(\xi)Q'(\xi)=P'(\xi)Q(\xi).                 \tag{3}
\]
Primes in (3) denote a second relation. Also if a relation has
only one nonzero component, that component vanishes at \(\xi\).

**Proof.** Collect the nonzero determinant polynomials
\(PQ'-P'Q\) from all the pairs and the single components in the
last assertion. Each evaluated at \(N\) is divisible by
\(p^{g-O_p(m\sqrt{\log W}+a)}\). The determinant cancels \(B(N)\)
without division. For a single \(Q\) the loss is at most
\(v_p(B(N))\le d\). If the collection is empty use \(\xi=0\).

Here are the height details for the
[common factor argument](ERDOS_404_RESULTANT_BRIDGE.md).
For a polynomial \(F\) with leading coefficient \(c\) and complex
roots \(\zeta\) counted with multiplicity put
\[
       M_W(F)=|c|\prod_\zeta\max(W,|\zeta|).
\]
It is multiplicative and bounded by \(\max_{|X|=W}|F(X)|\):
average the logarithm on the circle, using that the average of
\(\log|X-\zeta|\) is \(\log\max(W,|\zeta|)\). This follows by
expanding \(\log(1-z)\) inside the unit disc and taking radii
approaching \(W\) from above if a root lies on the circle.
For every collected polynomial \(F\) the elementary product
bound on \(U_i,V_i\) gives, with a uniform \(o(1)\),
\[
 |F(X)|\le \max(W,|X|)^{(2+o(1))m},
 \qquad
 \log_p M_W(F)\le (2+o(1))m\log_p W .
\]
Indeed each local factor is at most \(2\max(W,|X|)\).

Factor one collected polynomial in \(\mathbb Z[X]\), including
its content. Some irreducible factor \(f\) has
\[
        v_p(f(N))\ge (5/2-o(1))m\log_p M_W(f)
\]
by multiplicativity and the weighted average, with valuation
infinity allowed. A constant prime factor cannot have this ratio.
For every collected \(F\), the integer resultant of \(f,F\)
has valuation at least \(\min(v_p(f(N)),v_p(F(N)))\), by its
integer Bézout identity. Its absolute value is at most
\(M_W(f)^{(2+o(1))m}\) by the root product formula.
Since \(\log_p M_W(f)\le(2+o(1))m\log_p W\), the valuation
lower bound exceeds the logarithm of this upper bound. Hence
the resultant vanishes and \(f\) divides every \(F\).
Take any complex root of \(f\). \(\square\)

Discard pairs with \(|\xi-s|<W^{0.999}\). For every allowed \(T\)
these are at most \(O(1+W^{0.999}/m)\) starting positions.
This is a vanishing fraction, uniformly. In the rest write
\(Z=|\xi-s|\). All individual factors in either run have
modulus \(Z+O(T)\). Thus every nonzero \(P\) of height \(2K\)
with leading index \(j\) satisfies
\[
              P(\xi)/U_j(\xi)=c_j+O(K/Z),                       \tag{4}
\]
by a geometric series, and similarly for \(Q\).
In particular single-component relations are impossible.
If there are nonzero relations they have one common nonzero
ratio \(P(\xi)/Q(\xi)\), by (3).

## How often a leading position can occur

**Lemma (Sparse leading indices).**
Outside the discarded cluster, the first components of the
nonzero height-\(2K\) relations on each pair have \(o(m)\)
distinct leading indices, uniformly. Consequently the number
of height-\(K\) relations on that pair is \(W^{o(m)}\).

**Proof.** We show that in any interval of a fixed integer length
\(J_0\) the number of such indices is at most 249 for sufficiently
large \(W\) depending on \(J_0\). Suppose there are 250. Choose
one relation for each and write its two leading indices as
\(j_0+h,k_h\), with \(j_0\) the least chosen first index,
\(0\le h\le J_0\). Write \(k_0\) for the corresponding second
index when \(h=0\).

First \(k_h=k_0+h\). Indeed the ratio of
\(U_{j_0+h}(\xi)/U_{j_0}(\xi)\) to
\(V_{k_h}(\xi)/V_{k_0}(\xi)\) has modulus between
\((5K)^{-2}\) and \((5K)^2\) by (3) and (4).
Since all factors have modulus between \(Z/2\) and \(2Z\),
this first bounds \(|k_h-k_0|\) by a constant depending on
\(J_0\). Any mismatch of the two increments would now cost
at least a constant times \(Z\) in the ratio or its inverse,
whereas \(K^2=o(Z)\).

Write \(a_h,b_h\) for the signed integer leading coefficients,
interchanging the two runs if necessary so that
\(|a_0/b_0|\le1\). Before any interchange put
\[
 u_0=\xi-s+j_0,\qquad v_0=\xi-s+T+k_0 .
\]
An interchange exchanges \(u_0,v_0\) too. In either orientation
let \(\kappa=(v_0-u_0)/u_0\), so
\(|\kappa|\asymp T/Z\) because \(T\ge2m\). By (3)–(4) there
is a nonzero complex \(\lambda\), independent of \(h\) and of
modulus at most two, such that
\[
 \frac{a_h+O(K/Z)}{b_h+O(K/Z)}
   =\lambda\prod_{i=1}^{h}\frac{v_0+i}{u_0+i}
   =\lambda\left(1+h\kappa+O_{J_0}(T^2/Z^2)\right).             \tag{5}
\]
The bound on \(\lambda\) uses \(h=0\). Thus the ratios \(a_h/b_h\)
are all distinct, since their relative errors \(O(K/Z+T^2/Z^2)\)
are \(o(T/Z)\). Clearing the individual denominators in (5) gives
the more useful **absolute** comparison
\[
 a_h=\lambda(1+h\kappa)b_h+O_{J_0}(K E),\qquad
                      E=1/Z+T^2/Z^2 .                           \tag{6}
\]
The errors on the two coefficients in (5) were absolute before
forming their ratio, which is essential in (6).

### An approximation determinant

The determinant with rows
\((b_h,h b_h,a_h,h a_h)\) for any four indices is the
denominator-cleared approximation determinant of
[Huxley, Lemma 2.1, with both sizes two](https://www.impan.pl/shop/en/publication/transaction/download/product/83110).
We give the rank and height argument, including possible vanishing
denominators. Subtract \(\lambda b_h+\lambda\kappa h b_h\)
from column three and \(\lambda h b_h\) from column four.
By (6) the integer determinant is
\[
            O_{J_0}(K^4 E\,T/Z)=o(1).
\]
Indeed \(T\le W^{1/2+o(1)}\), \(Z\ge W^{0.999}\), and
\(4(0.371)-0.998-0.499=-0.013\). It must vanish.

There are therefore primitive integers \(A_0,A_1,C_0,C_1\)
of magnitude \(O_{J_0}(K^3)\) such that
\[
             b_h(A_0+A_1h)=a_h(C_0+C_1h)                         \tag{7}
\]
for all 250 indices. In fact the rank is three: any three
points with distinct abscissae and distinct ratios have rank
three. After dividing rows by \(b_h\), use columns \(1,h,y\)
if \(y=a_h/b_h\) is not affine at those three points, and
\(1,h,hy\) if it is affine with nonzero slope. Take signed
three-row minors and divide by their common divisor.
The determinant \(A_0C_1-A_1C_0\) is nonzero, or (7) would
give a constant ratio away from at most one index, or one
linear polynomial would be identically zero and force the
other to vanish. In particular neither linear polynomial
vanishes at a sample point.

For \(g_h=\gcd(A_0+A_1h,C_0+C_1h)>0\) each \(g_h\) divides
\(|A_0C_1-A_1C_0|\), and \(\gcd(g_h,g_i)\mid |h-i|\) by
primitivity. The product of the \(g_h\)'s is at most their
least common multiple times the product of all pairwise gcds
(check prime by prime). It is therefore \(O_{J_0}(K^6)\).
At least three indices have \(g_h\le W^{0.01}\), since
\(248(0.01)>6(0.371)\).

At these indices both linear forms in (7) are at most
\(2K W^{0.01}\) in absolute value, by reduction of the ratio,
and their vector is a scalar multiple of \((a_h,b_h)\) by a
factor of magnitude at most \(W^{0.01}\). In particular all
four coefficients are \(O_{J_0}(K W^{0.01})\).
Use (6) at the three indices and interpolate the quadratic
\[
        A_0+A_1 h-\lambda(1+\kappa h)(C_0+C_1 h).
\]
Each coefficient has magnitude \(O_{J_0}(K W^{0.01}E)\) by
bounded integer abscissae. The quadratic coefficient gives
\[
      |\lambda C_1|\ll_{J_0} K W^{0.01}(1/T+T/Z)=o(1).
\]
Since \(|\kappa C_0|=o(1)\), the linear coefficient gives
\(A_1=o(1)\), hence \(A_1=0\). Then \(A_0\ne0\), so the constant
coefficient gives \(|\lambda|^{-1}=O_{J_0}(K W^{0.01})\).
Returning to the linear coefficient yields
\[
       |C_1|\le|\kappa C_0|+O_{J_0}(K^2 W^{0.02} E)=o(1),
\]
contradicting \(A_0C_1-A_1C_0\ne0\).

This proves the assertion on every fixed length \(J_0\).
Partition into such intervals and then let \(J_0\) tend to
infinity, giving \(o(m)\) leading indices. Restrict a height-\(K\)
relation to just those coordinates in its first component.
If two restrictions agree, the difference would be a
height-\(2K\) relation with no possible leading index or a
forbidden single component. Thus the restriction is injective,
and the count is at most \((2K+1)^{o(m)}=W^{o(m)}\).
\(\square\)


## Cost of a second pass in the same frequency digits

An original test on \(L\) consecutive grid-aligned sites passes
when the sum of circular distances \(\|x_i\|\) to zero is at most
\(1/(8H)\). Use either of the following requirements on a run.

* Allow at most \(j=o(m/L)\) failed tests, with \(j\ge0\).
  Put \(\gamma=5/16\).
* Require \(\sum\|x_i\|\le m/V\) over that run, where
  \(V=W^{0.37+o(1)}\). Put \(\gamma=0.37\).

**Theorem (Conditional pass counts on overlapping bands).**
At each boundary and every pair outside the discarded cluster,
prescribe any unit prefix modulo \(p^{u-g}\). Count uniformly
either full states through \(u\) or incoming states through
\(u-d\) above this prefix. In the latter count a state qualifies
if there is an extension through \(u\) meeting the specified
requirements.

For either single run the fraction qualifying is
\(W^{-(\gamma+o(1))m}\). For both runs with **one common
extension** it is at most
\[
                        W^{-(2\gamma-o(1))m}.                   \tag{8}
\]
Thus among states qualifying for either specified run alone,
the fraction qualifying jointly is at most
\(W^{-(\gamma-o(1))m}\). The bounds are uniform in the order
parameter \(t\), the prefix, and the allowed gap, with the
stated asymptotic restrictions on \(j,V\).

**Proof.** By (1), the average of a nonnegative trigonometric
polynomial of coordinate degrees at most \(K\) on the joint
phases is bounded by \(W^{o(m)}\) times its torus integral.
Indeed each Fourier coefficient has magnitude at most the
integral, and summing a geometric series in \(v\) leaves only
the relations counted in the sparse leading indices lemma.
On either single run there is exact equality with the integral
since single-component relations are impossible.

Use the grid argument from the
[one-run count](ERDOS_404_LINKED_INTERVALS.md#how-many-incoming-states-can-work).
Take \(b=32HL\) in the first case and \(b=\lceil V\rceil\)
in the second. Round each constrained coordinate to \(j_i/b\)
using centered indices. In the first case the sum of \(|j_i|\)
in each passing test is at most \(b/(8H)+L/2\le5L\), giving
at most \(2^L{6L\choose L}\) choices there. In the second the
sum on each run is at most \(3m\), giving at most
\(2^m{4m\choose m}\) choices. Including the choice of omitted
tests costs in total \(\exp(O(m))\) boxes, each constraining
\(M=2m-o(m)\) coordinates in the joint count.

The polynomial
\[
 f_b(y)=\left|b^{-1}\sum_{h=0}^{b-1}\exp(2\pi i h y)\right|^2
\]
is at least \(4/\pi^2\) for \(\|y\|\le1/(2b)\) by the sine
formula, and has integral \(1/b\). Use its translates at the
grid centers and multiply over the constrained coordinates.
Thus the fraction in one box is at most
\(W^{o(m)}(\pi^2/(4b))^M\). This proves (8) for full states.
For a single run use \(M=m-o(m)\), giving the corresponding
upper bound. Passing to incoming states costs at most
\(p^d=W^{o(m)}\), since each has that many full extensions.

For the single-run lower bound keep \(b=32HL\) in the first
case and take \(b=\lceil4V\rceil\) in the second. We have
\(l b\le K\) for \(l=2\lceil10\log W\rceil\) eventually.
Set \(a_l=\int f_b^l\ge1/(lb)\), by Cauchy–Schwarz on the
distribution of a sum of \(l\) uniform digits from \(0\) to
\(b-1\). On the chosen run tilt the uniform law of full states
by \(\prod_i(f_b(x_i)^l/a_l)\). It has mass one by exact
single-run integration. The probability in this law of
\(\|x_i\|>2/b\) is at most \(16^{-l/2}/a_l\), by bounding
\(f_b^l\) there by \(16^{-l/2}f_b^{l/2}\) and integrating
the product bound over all phases. The union costs less
than half. Everywhere else the run satisfies its requirement,
even with zero failures for the first case. Since the tilt is
at most \((lb)^m\), the original probability is at least
\(1/(2(lb)^m)\). The incoming fraction is at least as large.
Dividing (8) by this lower bound proves the conditional
statement. \(\square\)

## Consequence for one legal law at a missed target

**Corollary (A pair restriction on the legal spectrum at failure).**
Assume the [missed-target hypotheses with earlier all-divisible covers](ERDOS_404_RECIPROCAL_DEFICIT.md#moving-from-free-sites-to-all-sites).
At a sufficiently late missed target, for **one** legal intermediate
law and every allowed \(T\), at \(1-o(1)\) of the grid pairs with
that separation, its joint spectral law of \(t\) and incoming
state gives probability at least \(1/2-o(1)\) to the following
event. Some common continuation has sum of distances at most
\(m/V\) on each run, with \(V=W^{0.37-o(1)}\) as in the proof.
At every such pair, for each \(t\) and each unit prefix separately,
the event has uniform incoming fraction at most
\[
                          W^{-(0.74-o(1))m}.                     \tag{9}
\]
For a single fine frequency with at most \(W^{0.70}\) failed
tests in the first half, its incoming state at \(1-o(1)\) of the
pairs for each \(T\) belongs instead to the joint test event
with \(j=\lfloor W^{-0.02}m/L\rfloor\), of uniform incoming
fraction at most \(W^{-(5/8-o(1))m}\).

**Proof.** The absolute distance theorem puts at least half the
spectral probability of one legal law on frequencies with
total distance at most \(W^{0.63+\epsilon_W}\) over the whole
window, for a uniform \(\epsilon_W\ge0\) tending to zero.
Use \(V=W^{0.37-\epsilon_W}/\log W\). Each such frequency
exceeds the run budget on at most \(O(1/\log W)\) of the runs.
For fixed \(T\) each run occurs at most twice among the pairs,
and there are \((1-o(1))W/(2m)\) pairs. Averaging over the
spectrum and applying Markov's inequality, at all but
\(O(1/\sqrt{\log W})\) of the pairs the mass lost from this
event is \(O(1/\sqrt{\log W})\). Each retained frequency itself
provides the common extension. Discard also the cluster and
apply (8). For the test version, at most
\(W^{0.70}/(j+1)\) runs exceed the failure budget, a fraction
\(O(W^{-0.03})\). Apply (8) again. \(\square\)

The spectral conclusion uses only the existing disjoint allocation.
It adds no new masks. The law is the same for all separations,
though the exceptional starts may differ. The high probability
statement averages over prefixes in that law. For example, on
each qualifying pair, prefixes together with orders on which
the conditional probability is at least \(1/4\) have joint mass
at least \(1/3-o(1)\), by splitting that average at \(1/4\).

The two-run estimate does not give a new uniform digit after
conditioning on a long history of successful runs. In particular
one cannot multiply (8) over pairs with overlapping bands.
To rule out failure it would suffice to bound the actual spectral
mass on these joint events by \(1/2-\eta\) on a positive
fraction of pairs for some fixed \(\eta>0\), uniformly for the
legal laws at issue, or to exclude every path with so few failed
tests. Neither follows from counting states. The verified finite
base through depth eighteen would also have to reach any eventual
cutoff.
