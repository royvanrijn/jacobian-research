# Quadratic twists conditioned on marked Selmer data

At level 5603 the two orders of vanishing have limiting correlation
\(-6/7\). The prediction for the **sizes** of their first nonzero
Taylor coefficients, after centring separately by sign, is two
independent Gaussians. The distinction can be made precise.

* We prove the product law with arbitrary fixed finite arithmetic
  conditions for actual values a little to the right of the centre.
* At the centre we prove a joint upper-tail bound and reduce the
  full assertion to **unconditioned one-form** central limit theorems.
  Even an unconditioned theorem mixing the two signs will suffice
  if each observation is centred by its own sign.
* The remaining lower-tail problem concerns unusually small nonzero
  values. A rank theorem does not settle it. We give an equivalent
  low-zero criterion under GRH.

These are written arguments using the inputs specified below, including
preprints. There is no numerical or independent verification here.

## The distribution at 5603

Count fundamental discriminants of either sign by \(|d|\le X\).
Take the degree 108 and 87 orbits in that order, one complex
embedding each, and their specified degree-one places above two.
Use the full integer models in the [joint primary law](HECKE_JOINT_PRIMARY.md).
All logarithms are natural. Put
\[
 V=\log\log X,\quad b_i=(1-w(f_i\otimes\chi_d))/2,\qquad
 L_i(s,d)=L_{\rm classical}(f_i\otimes\chi_d,s+1/2).
\]
For \(a_i=\operatorname{ord}_{1/2}L_i\) write
\[
 Z_i=\frac{\log|L_i^{(a_i)}(1/2,d)/a_i!|-(b_i-1/2)V}{\sqrt V},
 \qquad
 Z_i^+=\frac{\log|L_i(1/2+V^4/\log X,d)|+V/2}{\sqrt V}.
\]
An exceptional zero at the shifted argument may be given any value.
The [rank transfer](HECKE_BSD.md) gives \(a_i=b_i\) simultaneously
off a density-zero set. Thus the relevant central normalisations
are \(+V/2\) added to the logarithm for values and \(V/2\) subtracted
for derivatives. Rank one means coefficient rank one.

**Theorem (Transfer from individual laws to marked joint laws).**
Let \(\mathcal A\) prescribe the signs, both finite primary groups
and, when both ranks are one, coincidence or separation of the two
rational Kummer lines in the common residual cohomology. Components of
this prescription may be omitted. For a positive-mass event and fixed
real \(s,t\),
\[
 \Pr(Z_0^+>s,Z_1^+>t\mid\mathcal A)
   \longrightarrow \bar\Phi(s)\bar\Phi(t),\qquad
 \limsup\Pr(Z_0>s,Z_1>t\mid\mathcal A)
   \le \bar\Phi(s)\bar\Phi(t),
\]
where \(\bar\Phi\) is the standard normal upper tail. The same upper
bound holds with either coordinate omitted. If each \(Z_i\) separately
has standard normal limit over **all** twists, the second limit
exists with equality, simultaneously for every such prescription.
For a fixed joint sign it suffices to assume each marginal limit
on its own relevant single-sign family.

In particular put \(C=\prod_{l\ge1}(1-2^{1-2l})\). Here are the first
strata. Multiply the last column by the Gaussian probabilities for
the joint mass with the indicated size test, with the qualifications
above.

| Signs | Primary groups | Rational lines | Density among all twists |
|---|---|---|---:|
| \(+,+\) | both zero | none | \(C/28\) |
| \(-,-\) | both zero | same | \(2C/28\) |
| \(-,-\) | both zero | distinct | \(0\) |
| \(-,-\) | \((\mathbb Z/2^{h_i})^2,\ h_i\ge1\) | same | \(p_1(3)8^{2-h_0-h_1}(7/8)^2/(28\cdot7)\) |
| \(-,-\) | as above | distinct | six times the preceding mass |

Indeed equal signs require \(13\mid d\) and each equal pair has mass
\(1/28\). The initial residual dimension \(n\) is common. For trivial
groups it is \(b\), of conditional masses \(p_0(0)=C,\ p_1(1)=2C\)
respectively. In the last two rows \(n=3\). The transition out of
dimension three has probability \(7/8\) at each step. For arbitrary
groups use (1) of the joint primary law and multiply, in the double
negative case, by \(1/(2^n-1)\) or its complement by
[coincidence of rational lines](HECKE_BSD.md#passing-from-selmer-to-rational-and-analytic-ranks).
Here and below the rational lines mean images modulo two, with no
condition on heights of generators.

### Scope for longer lists

Use any fixed list satisfying the hypotheses of
[P11.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
with an identified common residual representation \(U\).
Thus the forms have weight two, odd squarefree level, trivial character,
ordinary degree-one dyadic place with completion \(\mathbb Q_2\), and
full binary residual image. Arbitrary fixed mutual congruence depths
are allowed. Use any fixed test of signs, local square classes at a
fixed finite set, primary groups and incidences of the rational
reductions, or of the finite histories defined below. The product
law and upper bound apply with the corresponding number of coordinates.
Repeated copies of the same analytic newform use the **same**
Gaussian. Different primitive eigenforms, including distinct Galois
conjugates in the sense of coefficient-field embeddings giving different
eigenvalues, use independent coordinates. This is a covariance statement
about the limiting Gaussian, with no claim of moment convergence for
the central logarithms.

More precisely the shifted law factors with the **actual probability
at \(X\)** of the arithmetic event up to \(o(1)\), and similarly
for the central upper bound and the conditional implication. Thus one
needs only positive lower density to divide. The proof does not give
the missing joint arithmetic masses for general lists. In particular
it never assumes independence of their Selmer processes.

## A source of randomness invisible to bounded descent

Put \(W=\exp(V^2)\), \(Y=X^{1/V^6}\), and at good primes write
\(\lambda_i(l)=a_l(f_i)/\sqrt l\). Define
\[
 P_i(d)=\sum_{W<l\le Y}\frac{\lambda_i(l)\chi_d(l)}{\sqrt l}
 \quad(l\text{ prime}),\qquad G_i=P_i/\sqrt V .
\]
We prove the following factorisation before comparing any \(L\)-values.

**Lemma (Independence of prime sums from finite histories).**
For distinct forms as above, any fixed real vector \(t\), and bounded
tests \(B\) of the indicated finite arithmetic data, of modulus at most
one,
\[
 \mathbb E_X B(d)\big(\exp(i t\cdot G(d))-\exp(-|t|^2/2)\big)=o(1).
 \tag{1}
\]
A history to height \(h\) records the first residual Selmer space,
the successive images \(F_j=2^{j-1}S[2^j]\) in it for the projected
infinite Selmer group \(S\), and their Cassels–Tate lifting forms
\(B_j\), \(1\le j\le h\). Include identifications in residual
cohomology, so incidences between forms are allowed. The test only
uses these spaces and forms, the fixed local data and their natural
maps, without extra labels depending on the twisting primes.

**Proof.** There are two separate assertions. On a suitable product
of prime sets a bounded history uses at most \(h\) successive
differences. On the same product a centred prime-sum test has
vanishing correlation around every fixed-dimensional box of dimension
at least two, on average over its vertices.

### Producing the boxes in discriminant order

Take \(k=h+1\ge2\), \(\eta=1/(4k)\) and \(0<\delta<\eta\) fixed
until the end. Use primes in \([X^\delta,X^\eta]\) with three-cycle
Frobenius on \(U\). Their reciprocal sum tends to
\(\mu=\log(\eta/\delta)/3\) by Chebotarev and partial summation.
On integers through \(X\) the count of such divisors has mean
\(\mu+o(1)\) and variance at most \(\mu+o(1)\), by summing over
single primes and pairs with rounding loss \(O(X^{2\eta-1})\).
The proportion with fewer than \(k\) tends to zero as
\(\delta\downarrow0\), also on fundamental discriminants by positive
density. Restrict to \(\omega(d)\le C_0V\) for large fixed \(C_0\),
using \(\sum_{n\le X}2^{\omega(n)}\le X(1+\log X)\).

Use intervals of ratio \(1+1/V\) and vary the \(k\) largest eligible
factors in this range. Discard collisions of two eligible factors
in one interval. The reciprocal sum of the pairs is \(O_\delta(1/V)\)
by bounding one interval by the sum over all its integers.
Freeze the signed cofactor \(m\), including the dyadic part, so
\(d=m p_1\cdots p_k\). Require no eligible divisor of \(m\) in
or above the first selected interval within the range. Discard
boxes straddling \(X\), at cost \(O_k(X/V)\) integers. Colour
the primes of each interval by their local square classes at
\(2,\infty\), all level and fixed test primes and all primes of
\(m\). The number of colours per slot is at most \((\log X)^c\)
for fixed \(c\). Each resulting product is wholly retained or
wholly excluded by fundamentality and the fixed local restrictions.
The slots are independent with uniform counting measure. No variable
prime divides \(m\).

In an interval starting at \(P\) discard colours of size below
\(P/(\log X)^{c+5}\). To bound the loss for a given slot, fix
\(m\) and the other primes, of absolute product \(u\) including
\(|m|\). The sum of the left endpoints up to \(X/u\) is
\(O(VX/u)\). Sum over \(u\le X\), counting at most
\(O_{\delta,k}(1)\) choices of the other designated divisors of
\(u\). This costs \(o(X)\). Finally impose a fixed large bound on
all residual dimensions. These are tight by the first-space law
used in P11.1, and constant on a box as shown next.


### What happens to a pairing under one difference

At a moving prime \(p\), \(H^0(\mathbb Q_p,U)=H^2(\mathbb Q_p,U)=0\)
by the three-cycle and self-duality. Local Euler characteristic gives
\(H^1=0\) too. This remains true for any successive extension of copies
of \(U\), by exactness. At the fixed bad places the twists are
locally identified by the colours, uniquely on two-torsion.
Everywhere else the conditions are unramified. This proves constancy
of the first spaces.

We give the descent detail since fixing a first space need not fix
even its first pairing. Use the self-dual two-divisible modules
with determinant pairing and projected local conditions of P11.1.
Allow also restrictions of scalars formed in earlier differences.
Their pairings are the orthogonal sums in geometric coordinates.
The local conditions are the induced rational finite conditions,
passed to torsion by image and inverse image. The sum and difference
maps below preserve them, by restriction and trace on local points
or on the rational finite conditions. The residual modules have a
filtration by \(U\) since the added permutation group is a two-group.
In particular there are no rational invariants, the finite Selmer
groups identify with \(S[2^j]\), and the previous local vanishing
applies at all previously used primes.

Duplicate a slot using \(p,p'\) in the same colour. Suppress the
common remaining twist. For any one current module write \(D_p,D_{p'}\)
for its two versions. Take \(D_*\) induced from \(D_p\) over
\(\mathbb Q(\sqrt{pp'})\) for distinct choices. The comparison and
its adjoint in geometric coordinates are given by
\[
 \phi:D_p\oplus D_{p'}\longrightarrow D_*,
 \qquad (a,b)\longmapsto(a+b,a-b),\qquad \phi^\dagger\phi=2 .
\]
The relative character interchanges the outputs. On residual modules
the reverse map is \((\pi,\pi)\) for coordinate sum \(\pi\).
The residual exact sequence has diagonal kernel and quotient the
old residual module. On first Selmer spaces the kernel of \(\pi\)
is contained in the diagonal old space. Indeed a kernel class lifts
globally along the diagonal. At all fixed bad places the quadratic
extension splits and either projection tests its local condition.
At comparison and variable primes the cohomology vanishes, and
at good unramified places the diagonal is injective on inertia
cohomology since inertia acts trivially. Thus the new first
dimension is at most twice the old one and is fixed as the other
slots vary. This argument iterates with the old comparison primes
included among the vanishing places.

For \(j\ge2\) take \(x,y\) surviving on both sides to \(F_j\).
Let \(T=F_{*,j-1}\), \(C_*=B_{*,j-1}\) and \(K=\ker(\pi|_T)\).
Choose \(X_0,Y_0\in T\) over \(x,y\) orthogonal to \(K\). Then
\[
 B_{p,j}(x,y)+B_{p',j}(x,y)=C_*(X_0,Y_0).                    \tag{2}
\]
Indeed lift the two copies of \(x\) to \(u\) at level \(2^j\).
Then \(2^{j-1}\phi u=0\) and \(X_0=2^{j-2}\phi u\) works,
since the adjoint annihilates \(K\). For the analogous lift \(v\)
of \(y\), naturality gives
\(2^{j-2}\langle\phi u,\phi v\rangle=2^{j-1}\langle u,v\rangle\)
in the Cassels–Tate pairing. Any ambiguity is in \(K\cap K^\perp\).
This is the adjoint calculation of
[(J4) in the joint primary law](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/primary.tex)
with the induced module in place of the diagonal quotient. The argument
uses duality and the local conditions, with no law on the induced space.

At \(j=1\) the difference is **constant over the remaining slots**.
Use the Baer sum of the two sequences of four-torsion with common
residual ends and their Selmer conditions. The middle term consists
of pairs with equal doubles modulo diagonal two-torsion. Doubling a
pair therefore gives zero in the quotient. A further common quadratic
twist acts trivially there. The summed local structures are fixed
at the coloured places by the local identifications, zero at moving
and previous comparison primes, and unramified elsewhere. For the last
assertion one can take the fibre product of unramified classes
and project. Unramified cohomology is coinvariants, right exact,
so these operations give the unramified condition. By
[Morgan–Smith, Theorem 1.3 and Definition 4.3, Proposition 4.4](https://arxiv.org/pdf/2103.08530v3#page=21)
this computes precisely the sum of the two first pairings. Their
kernel theorem also identifies the radical of each lifting form with
the next image. Thus histories up to \(j-1\) specify the spaces on
which (2) is needed.

### From differences to a box average

Let \(g\) be the parentheses in (1). For independent pairs of draws
from each slot write \(d_\epsilon\) for the \(2^k\) corners, and
\(\mathcal C\) for complex conjugation. Uniformly on the retained boxes,
\[
 |\mathbb E B g|^{2^k}
 \ \ll\ \mathbb E\prod_{\epsilon\in\{0,1\}^k}
             \mathcal C^{|\epsilon|}g(d_\epsilon)+o(1).          \tag{3}
\]
For details, partition by all histories below the highest height
and Fourier expand the remaining bounded function in the entries
of the top forms, extending by zero on unused matrices. There are
boundedly many terms since all dimensions and the list are bounded.
On each term square by Cauchy–Schwarz over the remaining slots,
duplicating the first slot inside the square. The two lower-history
indicators remain. On their support the top characters evaluate sums
on the same vectors, so (2) replaces them by a function of histories
one step shorter, on the two original lists and the induced list.
At height one use the constant difference instead. The cost of
identical duplicate choices is \(o(1)\). After taking absolute values
outside the remaining-slot averages, repeat, using Jensen on earlier
duplicates. After \(h\) steps there is only a constant bounded weight
inside the last slot. One more squaring gives (3). No estimate of
the rate of convergence in any arithmetic distribution is required.

### The vertices have independent Gaussian limits

For primitive forms the fixed Rankin–Selberg pole and nonvanishing
at one give
\[
 \sum_{l\le u}\lambda_i(l)\lambda_j(l)/l
    =\mathbf1_{i=j}\log\log u+O(1).
\]
Here and in prime sums omit fixed bad primes. Take the log Euler
product at \(1+1/\log u\). Prime powers of order at least two
cost \(O(1)\) by Deligne, and removing the smoothing costs \(O(1)\)
by partial summation and the prime counting upper bound.
See [Harcos–Thorner, p. 2 and Theorem 1.1](https://arxiv.org/pdf/2303.16889v6#page=2).
Over the indicated interval the sum is
\(\mathbf1_{i=j} V+O(\log V)\). Removing the primes of \(m\)
costs \(O(V/W)\).

Expand any fixed joint moment of order \(a\) at the vertices.
For one slot draw from a colour \(D\) in \([P,2P]\) put
\(c_D(L)=\mathbb E_{p\in D}(p/L)\) for odd squarefree \(L\).
Then
\[
 \sum_{1\le L\le Y^a}|c_D(L)|^2\ll P/|D|\ll(\log X)^{c+5}.
\]
Indeed the character rows on **all integers** of the interval
have squared norm at most \(2P\), and inner products between
distinct rows \(O(Y^{2a})\) by complete periods. The maximum
absolute row sum of their Gram matrix is \(O(P+Y^{3a})=O(P)\).
Apply this bound to \(\mathbf1_D/|D|\).

Partition moment terms by equality of the summation primes.
Each of the \(2k\) slot draws contributes \(c_D\) at the product
of the primes occurring an odd number of times at that draw.
There are no zeros from divisibility of a slot by a small prime.
If there are singleton primes, freeze all repeated primes, whose
total absolute coefficient cost is \(O_a((1+V)^a)\). Keep just
the factors for axes one and two, dropping the other factors in
absolute value. Each singleton occurs in precisely one draw on
each of these axes. Bound its coefficient by \(2/\sqrt W\).
Cauchy–Schwarz over all singleton primes separates the two axes.
For each axis the square sum then factors after relaxing distinctness
between its two draws. Within one draw the squarefree product
determines its singleton primes up to \(a!\) assignments, since the
frozen primes are disjoint. The preceding row estimate thus costs
only a fixed power of \(\log X\), absorbed by \(W^{-1/2}\).

Without singletons any multiplicity above two is negligible by
\(\sum_{l>W}l^{-3/2}\ll W^{-1/2}\). For a pair at distinct
vertices some axis sees it once in one draw. Keep this factor
and sum over that prime last by Cauchy–Schwarz using the row
estimate and \(\sum_{l>W}l^{-2}\ll W^{-1}\). Only within-vertex
pairings remain. Their slot characters square to one, and the
prime covariance above gives exactly the independent Gaussian
moments after division by \(V^{a/2}\). Repeated choices across
different pairs in the factored main term cost \(O_a((1+V)^a/W)\).

The moment argument is uniform, and the Gaussian law is
moment-determinate. Thus the right side of (3) tends to zero
by bounded continuous testing. Sum the boxes, let the dimension
bound grow and then let \(\delta\) decrease to zero. This proves
(1) for histories. For prescribed groups and rational lines use
finiteness and the rank transfer. Beyond the exponent of the prescribed
group the image must have dimension \(b_i\) and equals the rational
reduction. The dimensions up to that step determine all elementary
divisors on the density-one rank set. For unspecified groups one
can truncate using tightness of each single primary law. This proves
(1) in the stated scope. \(\square\)


## Going from primes to values

We use the mean-square bound in the local copy of
[The mean analytic rank of quadratic twists of elliptic curves](sources/openai-mean-analytic-rank-2026-10-06.pdf),
Proposition 3.1. To specify their scope, factor a fundamental
discriminant into prime discriminants and put all factors supported
on \(S=\{p:p\mid 2M_i\}\) into a fixed primitive twist \(F\).
The remaining \(d'\) is signed squarefree, prime to \(S\), and
\(1\bmod4\). Then \(L_i(s,d)=L(s,F\otimes\chi_{d'})\),
with unitary coefficients \(\lambda_F(n)\chi_{d'}(n)\) and
completion \((C_F |d'|)^s\Gamma(s+1/2)\),
\(C_F=\sqrt{N_F}/(2\pi)\). There are finitely many \(F\).
We use the extension to such forms verified in
[the analytic tail proof](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-tails.tex),
paragraph on analytic inputs. In particular this
uses the finite family closed under twisting at the bad primes,
Ramanujan, the same gamma factor and quadratic twist rule at all
remaining primes. It does not require the eigenvalues to be rational.

**Lemma (Approximation at a shrinking real shift).**
For each coordinate \(Z_i^+=G_i+o_{\Pr}(1)\) over all discriminants.

**Proof.** Write \(s=V^4/\log X\), \(R=X^{1/10}\),
\(U_0=X^{1/V^2}\). Replace the \(L\)-function at \(1/2+s\) by
its Dirichlet polynomial with smooth cutoff \(w(n/R)\) equal to
one up to \(R\) and zero beyond \(2R\). In Mellin inversion move
the line to \(-s\). The residue is the value in question. By
Proposition 3.1 the error in averaged \(L^2\) norm is
\(\ll R^{-s}(\log X)^{O(1)}\), since the transform on the new
line costs at most \(O_A(s^{-1}(1+|t|)^{-A})\).

For polynomials of length at most \(2R\) used here we can compare
their squared norms to a simple model, as an **upper bound**.
Sum over all integers in each fixed residue class modulo eight
before restricting to fundamental parameters. Outside two, replace
\((d'/p)\) by independent \(Z(p)\) with probabilities
\(1/p,(1-1/p)/2,(1-1/p)/2\) at \(0,1,-1\). Fix the symbol at two.
The error per coefficient pair in the normalised sum is \(O(R^2/X)\)
by complete periods, hence a power saving after summing, since the
coefficient one-norm is \(O(\sqrt R\log(2R))\).

In this polynomial discard indices with some prime factor above
\(U_0\). In the model squared norm only pairs with even total
valuation at each odd prime contribute. With absolute coefficients
the resulting Euler majorant has \(p\)-factor
\(1+O(p^{-1-2s})\) and bounded dyadic factor. Requiring at least
one large prime thus costs
\[
  (\log X)^{O(1)}\sum_{p>U_0}p^{-1-2s}
     \ll \exp(-2V^2+O(V)).
\]
To restore all smooth indices, compare the truncated smooth
polynomial with the finite Euler product
\(P_*=\prod_{p\le U_0}L_p(1/2+s,F\otimes\chi_{d'})\).
Here one must control the tail on **integers**, not only in the
model. Use blocks \(U_0^{2^{-i-1}}<p\le U_0^{2^{-i}}\) and truncate
each local product by total degree \(m_i=\lceil c V^2+i\rceil\)
in the symbols for sufficiently small absolute \(c>0\). The
product \(Q_*\) of truncations has length
\(\le U_0^{2c V^2+6}<R\).
The model norm of the difference from the smooth polynomial is
\(O(\exp(-c' V^2))\). In fact each discarded monomial exceeds
one block cutoff. In the absolute even-pair majorant insert a
degree weight \(2^{\deg}\) in that block on one side at cost
\(O(1)\), then sum \(2^{-m_i}\) and absorb \(\exp(O(V))\).
For primes up to 16 use degree weight \(6/5\) instead throughout,
so the local geometric series converge even at two. The stated
bound follows with smaller \(c'\), also for integers by the short
polynomial comparison.

For the relative approximation \(Q_*/P_*\), put
\(H_i=\sum_{p\ {\rm in\ block}\ i}\lambda_F(p)\chi_{d'}(p)p^{-1/2-s}\).
With probability tending to one \(|H_i|\le c_1 m_i\) for all
blocks, for any fixed \(c_1>0\). Indeed their second moments are
bounded by complete periods and the reciprocal-prime sum per block
is bounded. Sum the Chebyshev bounds. On \(|z|\le6/5\) the log
of the block product with symbols multiplied by \(z\) equals
\(z H_i+O(1)\) by the same reciprocal-prime bound. Cauchy's
estimate, divided by its value at one, gives relative error
\(O(e^{-c_2 m_i})\) on choosing \(c_1\) small. Thus \(Q_*/P_*\)
tends to one in probability.

Finally the logarithm of \(P_*\) is
\[
 \sum_{p\le U_0}\lambda_F(p)\chi_{d'}(p)p^{-1/2-s}
 +\tfrac12\sum_{p\le U_0,\ p\notin S}
    (\lambda_F(p)^2-2)\chi_{d'}(p)^2p^{-1-2s}+O(1).
\]
Replacing squares by one costs \(O_{\Pr}(1)\) by summing \(O(p^{-2})\)
in expectation. Partial summation of the prime covariance gives
\(-V/2+O(\log V)\) for the second term, using
\(\log(1/s)=V-4\log V\). The linear term differs from \(P_i\)
by \(O_{\Pr}(\sqrt{\log V})\) by the short second moment, since
the omitted intervals have reciprocal sum \(O(\log V)\) and
\(s\log Y=V^{-2}\). In particular \(\log P_*=O_{\Pr}(V)\),
so the exponentially small absolute errors above are negligible
even relative to \(P_*\). This proves the lemma. \(\square\)

## Why individual central laws suffice

**Lemma (One-sided comparison at the centre).**
For each \(\epsilon>0\),
\[
 \Pr_X(Z_i>G_i+\epsilon)=o(1).                                \tag{4}
\]
This holds for both signs without a zero hypothesis.

**Proof.** Work on \(X/2<|d|\le X\) and a fixed progression as
above, fixing also \(d'\) modulo \(H=8\prod_{p\in S,\ p>2}p\)
and its sign. We may enlarge \(H\) by fixed prime powers if
necessary. Suppress \(i\) and use the parity bit \(b\).
For fundamental parameters the weight
\(L^{(b)}(1/2,F\otimes\chi_{d'})\) is nonnegative. For values this
is [Lapid–Rallis, Theorem 1](https://arxiv.org/pdf/math/0402371#page=1)
for the trivial-central-character form. For a negative sign fix
the twist first and choose an imaginary quadratic discriminant
\(D<-4\) splitting every prime of its level, coprime to \(d\).
One can choose \(D\) with the companion central value nonzero by
the rank transfer for the **original** form on the positive-density
subfamily of parameters \(dD\), whose root sign is positive.
Apply [Cai–Shu–Tian, Theorem 1.1](https://arxiv.org/pdf/1408.1733#page=2)
with trivial class character and conductor one. Every level prime
splits, so both Heegner conditions hold, even for nonsquarefree
twisted level. The derivative of the product is the derivative
in question times the positive companion value, and is a positive
constant times a nonnegative height.

Here is the first moment needed for (4). We include the details
for both signs of the discriminant and for \(d\) ramified at
level primes. This is the short-multiplier range of the method of
[Radziwiłł–Soundararajan, Proposition 1](https://arxiv.org/pdf/1403.7067)
and [Hamdar–Leung, Lemma 2.1](https://arxiv.org/pdf/2609.26786v1#page=4).
The latter is stated for negative discriminants. We give a weaker
power saving directly to avoid extending its range by assumption.

Use a nonnegative smooth majorant \(\Phi(d'/X)\) of the scaled
interval supported away from zero with the specified sign. Let
\(\xi_p\) be independent with masses \(1/(p+1),p/(2p+2),p/(2p+2)\)
at \(0,1,-1\) away from \(S\), and fixed by the progression in \(S\).
Extend multiplicatively. For \(l\le X^{o(1)}\) prime to \(S\), the
normalised sum
\[
 X^{-1}\sum_{d'}\Phi(d'/X)\chi_{d'}(l)L^{(b)}(1/2,F\otimes\chi_{d'})
\]
equals, up to \(O(X^{-c_3})\) for a fixed \(c_3>0\),
\[
 2c_H\,\operatorname{Res}_{z=0}
 \frac{\Gamma(1+z)(C_F X)^z}{z^{1+b}}
 \int\Phi(x)|x|^z\,dx\ \mathbb E_\xi[\xi(l)\mathcal L(z,\xi)] .   \tag{5}
\]
Here the entire product is inside the residue,
\(c_H=H^{-1}\prod_{p\nmid H}(1-p^{-2})\) and \(\mathcal L\)
is the formal Euler product at \(1/2+z\) with symbols \(\xi\).
Expectations are continued from absolute convergence.


To see (5), integrate the completed function, divided by its
conductor factor at the centre, against \(dz/(2\pi i z^{1+b})\).
The functional equation gives twice the right integral and the
derivative of the conductor and gamma factors makes no contribution
when \(b=1\). This supplies the weight
\[
 V_b(y)=\frac{1}{2\pi i}\int_{(2)}\Gamma(1+z)y^{-z}\frac{dz}{z^{1+b}},
 \qquad y=n/(C_F|d'|).
\]
Its scaled derivatives grow at most logarithmically near zero
and decay faster than any power at infinity.

Insert \(\sum_{a^2\mid d'}\mu(a)\) and truncate at \(a\le X^\alpha\)
for small fixed \(\alpha>0\). For the discarded terms write
\(d'=v^2 d_0\) with fundamental \(d_0\) prime to \(S\).
There are at most \(\tau(v)\) terms per parameter. The Dirichlet
series in the weight integral is now the primitive series for
\(d_0\) with factors at \(p\mid v\) removed. Move to
\(\Re z=1/\log X\), without crossing the pole of the weight.
The removed factors cost \(O_\epsilon(v^\epsilon)\). By Proposition
3.1 and Cauchy–Schwarz in \(d_0\) the normalised total is
\(\ll_\epsilon(\log X)^{O(1)}\sum_{v>X^\alpha}v^{-2+2\epsilon}\).
This use of the primitive mean square avoids treating nonsquarefree
parameters as primitive twists.

For retained \(a\), write \(d'=a^2u\), so \((a,nl)=1\) is
necessary and \(u\) runs through a fixed reduced class modulo \(H\).
Poisson summation in \(u\) on this progression gives the complete
mean at frequency zero. Restoring the \(a\)-sum there gives exactly
\(c_H\) times the fundamental symbol model. Indeed at \(p\nmid H\)
an odd exponent in \(nl\) gives zero. A positive even exponent
replaces \(1-p^{-2}\) by \(1-p^{-1}\). The cost of restoration
is \(O_\epsilon(X^{-\alpha+\epsilon})\), since off \(S\) the
index must be the squarefree part of \(l\) times a square and the
\(S\)-part sums absolutely with weight \(n_S^{-1/2}\).

We spell out the nonzero-mode bound to track uniformity. Split
\(n=n_S n'\) with \(n_S\) supported on \(S\) and on a smooth
block \(n'\asymp N\) put \(U'=X/a^2\). Apart from the factor
\(O(\tau(n_S)/(\sqrt{n_S}a^2))\), frequency \(h\ne0\) costs at most
\[
 (\log X)^{O(1)} N^{-1/4}(a l |h|)^{C_1}
 \left(1+\frac{|h|U'}{H l N}\right)^{-J}
 \left(1+\frac{n_S N}{X}\right)^{-J}                           \tag{6}
\]
for every fixed \(J\), with \(C_1\) independent of \(J\). Here is
the one-variable version of the Poisson estimate in Lemmas 3.4–3.5
of the mean-rank paper. For \(r=l n'\) coprime to \(H\), summing
the additive phase modulo \(Hr\) gives the Gauss sum modulo \(r\)
at \(h\bar H\), times a phase depending on \(r\bmod H\) and the
progression. The former differs from the sum at \(h\) by \((H/r)\).
Expand the periodic factors in characters modulo \(H\), including
the mod-four units converting the Gauss sum to the multiplicative
normalisation \(B_{\pm h}\) of (3.4) there. After division by \(r\)
and inclusion of \(1/\sqrt{n'}\), the variable Dirichlet coefficients
are \(\lambda_F(n')\psi(n')B_{\pm h}(ln')/n'\) with overall
factor \(1/\sqrt l\), restricted by \((n',a)=1\).
Mellin inversion in \(n'/N\) permits moving the series line from
absolute convergence to \(3/4\). Away from \(2Hahl\) the local
series is \(1+\lambda_F(p)\psi(p)(\pm h/p)p^{-s}\), so after
extracting the corresponding twisted cusp \(L\)-function the
remaining product converges absolutely there. At exceptional primes
(3.5) gives support only up to \(v_p(h)+1\) in the Gauss argument
and bound \(p^{v_p(ln')/2}\), hence polynomial cost in \(al|h|\).
The twisted cusp function is entire with polynomial vertical
and conductor bounds by its functional equation, since the twisting
conductor divides \(4H|h|\). The line shift gains \(N^{-1/4}\).
Fourier integration by parts in \(u/U'\) followed by Mellin
integration by parts gives both cutoffs in (6) with arbitrary
vertical decay. These bounds also cover bounded first blocks.

For \(n_SN>X^{1+\alpha}\) use rapid weight decay directly before
Poisson summation. For the other blocks with \(N<X^{1/2}\) the
frequency cutoff saves an arbitrary power. Above that range the
sum over \(h\) costs \(X^{O_{C_1}(\alpha)+o(1)}\), since
\(lN/U'\le X^{3\alpha+o(1)}\). Choose \(J>C_1+10\) sufficiently
large and then \(\alpha\) small. The factor \(X^{-1/8}\) pays
also for summing the \(a\)'s and blocks. This proves power saving.

For the zero mode move the expectation integral to \(\Re z=-1/10\).
Off the primes of \(Hl\) the expected Euler factor is
\(1+\lambda_F(p^2)p^{-1-2z}+O(p^{-2-4\Re z}+p^{-2-2\Re z})\).
Extract the incomplete symmetric square at \(1+2z\). It is regular
in this strip with polynomial growth, by the symmetric-square
continuation for a non-CM form (also recalled in
[Harcos–Thorner, §2.2](https://arxiv.org/pdf/2303.16889v6)).
The exceptional factors cost at most \(l^{O(1)}\). The shift gives
(5), including a power saving for \(l=X^{o(1)}\).

### Removing the expected exponential

Put \(P=P_i(d)\), \(D=\sum_{W<p\le Y}\lambda_i(p)^2/p
=V+O(\log V)\) and take the nonnegative multiplier
\[
 M(P)=\left(\sum_{j=0}^{\lceil V^2\rceil}
                    \frac{(-P/2)^j}{j!}\right)^2 .
\]
It is a linear combination of \(\chi_{d'}(l)\) of length
\(Y^{2\lceil V^2\rceil}=X^{o(1)}\) and coefficient one-norm
\(X^{o(1)}\), by the trivial bound for each prime coefficient sum.
On \(|P|\le V\) it equals \((1+o(1))e^{-P}\) uniformly.
The complement has negligible probability by the prime sum law.

On \(|z|\le1/\log X\) the expectation with this multiplier in
(5) is \(O(e^{-D/2})\). Here is a justification that keeps
the cancellation in the first moment. Write \(a_p=\lambda_F(p)/\sqrt p\),
so \(P=\sum a_p \xi_p\) in the model. For bounded complex \(t\)
the expected Euler product with multiplier \(e^{tP}\) equals the
unweighted one times
\[
 \exp\left(\sum_{W<p\le Y}a_p^2(tp^{-z}+t^2/2)+O_t(1)\right).
\]
Only the large-prime factors are divided out. Expand them through
degree two, using the zero mean and variance \(p/(p+1)\) of \(\xi_p\).
The errors are absolutely summable and the unweighted product is
bounded near zero. Replacing \(p^{-z}\) by one costs \(O(1)\)
since \(\log Y/\log X=V^{-6}\). Evaluate at \(t=-1\).
For the two Taylor truncations use two variables \(t_1,t_2\) with
\(t=t_1+t_2\). On both unit circles the bound is \(\exp(O(V))\),
so Cauchy's estimate makes the discarded terms at
\((-1/2,-1/2)\) negligible relative to \(e^{-D/2}\).
Bounding the residue on the indicated \(z\)-circle now gives
\[
 X^{-1}\sum_{d'}\Phi(d'/X)L^{(b)}(1/2,F\otimes\chi_{d'}) M(P)
       \ll (\log X)^b e^{-D/2}.
\]
On the event in (4), outside the exceptional ranks and \(|P|>V\),
each summand on the interval is at least
\(\tfrac12\exp((b-1/2)V+\epsilon\sqrt V)\).
Nonnegativity and Markov's inequality give
\(O(\exp(O(\log V)-\epsilon\sqrt V))\) for its probability there.
The argument applies also on every fixed dyadic fraction of the
original interval with the same cutoffs, and omitted fractions have
arbitrarily small mass. This proves (4). \(\square\)

### Completing the transfer

Apply (1) to the indicator of the prescribed data. Characteristic
functions give the claimed independent normal limits for \(G\),
also after division by any event mass bounded below. The shift lemma
transfers these limits to \(Z^+\). Equation (4) and continuity of
the Gaussian tails give the upper bounds.

Suppose now that \(Z_i\) has the proposed marginal law on the whole
population or on its own sign family. Any subsequential joint limit
of \((Z_i,G_i)\) there has equal standard normal marginals and first
coordinate at most the second. It is supported on the diagonal,
as seen by integrating any bounded strictly increasing function.
Thus \(Z_i-G_i\to0\) in probability there and on each positive-mass
subevent. Take the union of the finitely many exceptional sets.
This proves the transfer theorem. In particular **any failure**
of the full product law over all the strata requires a failure of a
single-form law. No separate mixed small-value estimate is necessary.


## A single arithmetic test at 5603

**Proposition (Product of the two BSD expressions).**
Take the
[abelian leading-term formula, Theorem 1.1](sources/openai-abelian-bsd-2026-12-25.pdf)
as an external input. Use the actual twists \(A_i=A_{f_i}^{(d)}\)
of dimensions \(g_0=108,g_1=87\). Put
\[
 B_i=\frac{\Omega_{\mathbf Q}(A_i)R_{\mathbf Q}(A_i)
           \#\Sha(A_i)\prod_p c_p(A_i)}
          {\#A_i(\mathbf Q)_{\rm tors}\#A_i^\vee(\mathbf Q)_{\rm tors}},
 \quad
 U=\frac{\log(B_0B_1)-\sum_i g_i(b_i-1/2)V}{\sqrt{195V}} .
\]
Use the entire real period with the local Néron differential factors
and the absolute determinant of the pairing with the dual on full
free lattices. In particular this expression uses the **whole** Sha
of each twist. A single projected primary group does not suffice.

For every fixed \(t\), \(\limsup\Pr(U>t)\le\bar\Phi(t)\).
If the reverse lower bound holds for every rational \(t\) over all
twists, the full marked Gaussian law follows for **all 195**
embeddings simultaneously. Conversely the unconditioned joint
product law for those embeddings implies that lower bound. This
gives a sufficient test for the original two chosen coordinates.
No converse from just two coordinates is asserted.

**Proof.** The coefficient idempotents split the rational Tate
module after scalar extension. Taking monodromy kernels and inertia
invariants commutes with the direct sum, including at the bad primes,
as in [the newform comparison, p. 50](sources/openai-equivariant-bsd-2026-12-25.pdf#page=50).
Consequently the finite Euler product for each variety factors into
the primitive conjugate functions. Their first nonzero Taylor
coefficients multiply, even if orders differ. Taking absolute values
and using positivity of the BSD expressions gives exactly
\[
 U=195^{-1/2}\sum_{i,\sigma}Z_{i,\sigma}.
\]
All embeddings use the same sign within an orbit by conjugacy of
the Atkin–Lehner eigenvalues \(\pm1\) for the primitive twists.
For the marked histories keep the original two dyadic places.
The analytic coordinates range over the conjugates of these same
forms. They are distinct since the Fourier coefficients generate
the fields and the two orbits have different degrees.

Put \(H=195^{-1/2}\sum G_{i,\sigma}\). By (1) it is asymptotically
standard normal, also against the marked histories. By (4) every
\((Z_{i,\sigma}-G_{i,\sigma})_+\) tends to zero in probability,
hence so does \((U-H)_+\). This proves the upper bound. The lower
bound on a dense set gives convergence of \(U\) to the same law.
The diagonal argument above now gives \(U-H=o_{\Pr}(1)\).
The sum of the negative parts of the coordinate differences equals
the sum of their positive parts minus \(\sqrt{195}(U-H)\), so
each difference tends to zero in probability. Restriction to any
of the positive-mass marked events preserves this conclusion.
Conversely summing independent standard normal limits gives the
assertion about \(U\).

This reduces a sufficient lower-tail estimate to one scalar
arithmetic statistic without imposing a zero-spacing hypothesis.
The lower bound itself remains open. In particular knowing the
orders of all central zeros does not establish it.

## The remaining analytic question

**Proposition (A necessary and sufficient spacing test under GRH).**
Assume GRH for the primitive quadratic twists in question. On any
one of the indicated positive-mass families, let \(1/2+i\gamma\)
denote the nontrivial zeros of a given coordinate, counting both
signs and multiplicities. The standard normal marginal law there
is equivalent to
\[
 \Pr\left(\exists\gamma:\ 0<|\gamma|<
        e^{-\epsilon\sqrt V}/\log X\right)\longrightarrow0
 \quad\text{for every fixed }\epsilon>0.                       \tag{7}
\]
Consequently the simultaneous law on that family is equivalent to
the separate tests (7). No independence of the smallest zeros is
required.

**Proof.** Write \(x=X^{1/10}\), \(v=10/\log x\), and
\(F(u)=\sum_\gamma u/(u^2+\gamma^2)\). The logarithmic derivative
of the completed function at \(1/2+u\) is \(F(u)\) by the paired
Hadamard product. We first verify
\[
 F(v)=O_{\Pr}(\log X),\qquad
 \log L(1/2+v)=P_i-V/2+o_{\Pr}(\sqrt V).                      \tag{8}
\]
Here \(L=L_i(\,\cdot\,,d)\) is positive to the right of the centre
under GRH. Put \(A(u)=-L'/L(1/2+u)\), with Dirichlet coefficients
\(\Lambda_L(n)\) for \(-L'/L\). Smoothing with \(\log(x/n)/\log x\)
gives for \(u\ge v\)
\[
 \sum_{n\le x}\frac{\Lambda_L(n)}{n^{1/2+u}}
                       \frac{\log(x/n)}{\log x}
 = A(u)+\frac{A'(u)}{\log x}
 -\frac{1}{\log x}\sum_\gamma\frac{x^{-u+i\gamma}}{(u-i\gamma)^2}
 +O(x^{-1-u}/\log x).
\]
Indeed integrate the translated logarithmic derivative against
\(x^s/(s^2\log x)\). The double pole at zero gives the first two
terms, the nontrivial zeros give the displayed sum, and the trivial
zeros at \(-1/2,-3/2,\ldots\) give the error. To shift left, first
fix the left line between successive trivial zeros, sending the
horizontal edges to infinity away from the ordinates. The paired
product and the \(O_d(\log(2+T))\) unit-interval zero count allow
heights separated by \(\gg_d1/\log(2+T)\), with logarithmic
derivative \(O_d(\log^2(2+T))\) in the fixed strip. On successive
left lines use the functional equation and Stirling. These contour
limits need no uniformity in \(d\).

The left side at \(v\) is \(O_{\Pr}(\log X)\) by complete periods
for the prime sum, using \(\sum_{p\le x}\log^2 p/p\ll\log^2 x\).
The higher powers cost \(O(\log x)\) absolutely. Since
\(A(v)=O(\log X)-F(v)\) and
\(|A'(v)|\le O(1)+F(v)/v\), the two error terms involving zeros
cost at most \((1+e^{-10})F(v)/10\), which can be absorbed.
Integrating from \(v\) to infinity now costs \(O_{\Pr}(1)\) in
the derivative and zero terms, using
\(\sum_\gamma (u^2+\gamma^2)^{-1}\le F(v)/v\) for \(u\ge v\).
The integrated polynomial has the prime terms with the smooth
weight \(p^{-v}\log(x/p)/\log x\). Replacing these by \(P_i\)
costs \(O_{\Pr}(\sqrt{\log V})\) as in the shift lemma. The prime
squares give \(-V/2+O_{\Pr}(1)\) by partial summation, and the
higher powers are bounded. This proves (8).

Remove the central zero of order \(b_i\) on the density-one set.
For the completed function the remaining log change from zero
shift to \(v\) is exactly the paired-zero sum below. The conductor
and gamma terms cost \(O(1)\), and \(-b_i\log v=b_i V+O(1)\).
Thus
\[
 Z_i=G_i-\frac1{2\sqrt V}\sum_{\gamma\ne0}
               \log(1+v^2/\gamma^2)+o_{\Pr}(1).
\]
The nonnegative deduction must vanish in probability for a normal
marginal, by the diagonal argument, and this suffices. For
\(|\gamma|\ge v\) the unnormalised sum is \(O_{\Pr}(1)\) by
\(2v F(v)\). The number with \(|\gamma|<v\) is tight by the same
bound. Hence (7) suffices by first bounding their number and then
taking \(\epsilon\) arbitrarily small. Conversely even one such
noncentral zero costs at least \(\epsilon+o(1)\) after scaling.
All probability estimates pass to a positive-lower-density selection.
\(\square\)

### Comparison with the literature and limits

[Hough, Hypothesis 1.3](https://arxiv.org/pdf/1109.1783#page=4)
uses low zeros in other orthogonal and symplectic families.
[Radziwiłł–Soundararajan, Theorem 1](https://arxiv.org/pdf/2308.00169#page=3)
give a conditional lower bound for central values of elliptic twists.
[Wong, Theorem 1.1](https://arxiv.org/pdf/2403.18382#page=2) gives
a GRH lower bound with factor \(1-M/4\) for joint derivative boxes
of up to three distinct newforms on the specified common family.
These bounds do not supply the marginal limit assumed here.
In particular a family restricted to discriminants prime to 5603
misses **both** equal-sign strata.

The contribution here is the separation of marked finite descent
from the prime sums, and the reduction of the entire conditioned
question to individual lower tails. The unconditional central upper
bound is for increasing tails, not for bounded boxes. We have
neither proved (7) nor excluded dependence of exceptionally small
values on the arithmetic data. We make no prediction here for
twisting only by primes, varying the forms or the prescribed
heights with \(X\), conditioning on zero-density strata, or for
the unnormalised lower-order covariance.
