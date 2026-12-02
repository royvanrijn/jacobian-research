# Quadratic-form counts beyond the mean spacing and a limit of CRT averaging

Fix a negative discriminant \(d\) of primitive positive-definite integral binary
quadratic forms. Let \(E\) be the positive values of one genus or one proper
class, counted without multiplicity. Write \(b(d)\) for Bernays' common
class and genus constant, \(L=\log X\), and
\[
 Z_E(t,H)=\#(E\cap(t,t+H]),\qquad \mu_X(H)=b(d)H/\sqrt L.
\]
Write \(\mathbb E_X\) for the uniform average over the integers \(X<t\le2X\).
The same limits in Sections 1 and 2 hold for uniform integer starts in
\([1,X]\). The arguments use classical inputs and the indicated primary
sources. They do not require ZF, G, or Hypothesis U(k).

## 1. Unconditional positive moment bounds

Summing the prime-square upper sieve and its bounded mean of collision
factors over distinct tuples gives, for fixed \(k\) and \(1\le H\le X\),
\[
 \mathbb E_X(Z_E)_k\ll_{k,d}(H/\sqrt L)^k+H^kX^{-19/20}.
 \tag{1}
\]
The sieve endpoint error is uniform in the shifts and the interval
of starting points. Thus (1) also holds for \([1,X]\) and for intervals
of length comparable to \(X\). For any fixed \(c>0\), if
\(c\sqrt L\le H\le X\), all fixed moments of \(Z_E/\mu_X(H)\)
are bounded uniformly in \(H\).
[Upper sieve and collision average](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)

At \(H=\lfloor\tau\sqrt L/b(d)\rfloor\) the exact first moment
tends to \(\tau\), by Bernays and endpoint translation. For fixed
\(0<\tau\le1\), the second factorial upper bound and the first moment
give
\[
 \begin{split}
 \limsup_{X\to\infty}\Pr_X(Z_E\ge2)&\ll_d \tau^2,\\
 \limsup_{X\to\infty}|\Pr_X(Z_E=1)-\tau|&\ll_d \tau^2,\\
 \limsup_{X\to\infty}|\Pr_X(Z_E=0)-(1-\tau)|&\ll_d \tau^2 .
 \end{split}
 \tag{2}
\]
For example, the expectation lost from the singleton event is at
most \(\mathbb E_X(Z_E)_2\), since \(z1_{z\ge2}\le(z)_2\).
This gives a first-order small-\(\tau\) bound with no Poisson
assumption.

## 2. All averaged factorial moments in growing windows

**Theorem.** For every fixed \(r\ge1\) and every integer length
\(1\le H\le X\) with \(H/\sqrt{\log X}\to\infty\),
\[
 \mathbb E_X\left|{Z_E(t,H)\over\mu_X(H)}-1\right|^r\longrightarrow0.
 \tag{3}
\]
In particular \(\mathbb E_X(Z_E)_k\sim\mu_X(H)^k\) for each fixed
\(k\). The assertion also gives joint relative concentration in
finitely many fixed translates measured in units of \(H\), when
each interval has length a fixed positive multiple of \(H\) and
the translates and lengths stay in \(O(X)\) in the positive
sampling range.

The number-field norm theorem of Matomäki and Radziwiłł gives the
corresponding concentration for the principal norm form of a
maximal order. Their multiplicative-function theorem supplies a
way to treat the individual genus restrictions and arbitrary
conductors. We use Theorem 1.9 in arXiv v1, with its zero-frequency
clause for almost real-valued functions. In that theorem the
short length is \(h_0\mathcal H(g;Y)\) with
\(2\le h_0\le Y^\theta\), \(\theta\le1/16\), and
\(\mathcal H(g;Y)=\prod_{p\le Y}(1+(|g(p)|-1)^2/p)\).
For \(h_0\to\infty\), the stated comparison with the dyadic mean
has error \(o(\prod_{p\le Y}(1+(|g(p)|-1)/p))\) in probability.
To see the last statement, first fix a positive comparison
tolerance in Theorem 1.9, take \(Y,h_0\to\infty\), then let the
tolerance tend to zero.
[Matomäki–Radziwiłł, Theorems 1.4 and 1.9](https://arxiv.org/pdf/2007.04290v1)

First consider a genus \(\mathcal R\). For \(n>0\), the integral
local-to-genus criterion identifies membership in \(E_{\mathcal R}\)
with membership in its local sets \(S_p\) at all primes.
[Local-to-genus criterion and proof](HEIMRATH_CORRELATION_BRIDGES.md#local-membership-and-its-rough-component)

Let \(P\) be the primes dividing \(2d\), and fix \(J\ge1\). Truncate
to \(v_p(n)<J\) for every \(p\in P\). Write \(n=a m\) uniquely with
\(a=\prod_{p\in P}p^{v_p(n)}\) and \((m,2d)=1\).
Let \(s(m)\) indicate \((m,2d)=1\) and even valuations at the
inert primes outside \(P\). The split primes outside \(P\) have
no restriction. For fixed \(a\), the remaining condition
\(am\in S_p\) at \(p\in P\) depends only on the unit square class of
\(m\). Indeed, multiplication by the square of a unit on the
values of a form is induced by scalar multiplication on its
variables, and the inverse square acts in the same way. The unit
square groups have quotient modulo \(p\) for odd \(p\), and modulo
\(8\) at \(2\). Thus the finite remaining condition is the preimage
of a subset of a group of exponent two, modulo
\(q=8\prod_{p\in P,\ p\ne2}p\). Its character expansion is finite
and has real character values. The truncated genus indicator is
therefore a finite sum of constant multiples of
\[
 1_{a\mid n}\,g(n/a),\qquad g(m)=s(m)\chi(m),
 \tag{4}
\]
where \(\chi\) runs through those real Dirichlet characters modulo
\(q\). In particular all \(g\) are real-valued,
multiplicative, and 1-bounded. This reduction includes all
ramified valuations below \(J\) and the prime \(2\).
[Heimrath, Lemma 5.2 and Propositions 5.5–5.6](https://arxiv.org/pdf/2611.32160v1)

For each \(g\) in (4), \(|g(p)|\) is one precisely on split
primes outside \(P\). By the prime number theorem in fixed
progressions and partial summation,
\(\sum_{w<p\le z}|g(p)|/p=\tfrac12\sum_{w<p\le z}1/p+
O_d(1/\log w)\) for \(2\le w\le z\). This verifies Definition 1.8
with \(\alpha=1/2\). It also gives
\(\mathcal H(g;Y)\asymp_d\sqrt{\log Y}\) and
\(\prod_{p\le Y}(1+(|g(p)|-1)/p)\asymp_d(\log Y)^{-1/2}\).
For \(H\le X^{1/32}\), use \(Y=X/a\) and \(h=H/a\); the fixed
\(a\) gives \(h/\mathcal H(g;Y)\to\infty\) and eventually
\(h/\mathcal H(g;Y)\le Y^{1/16}\). For integer starts \(t\), the
new start \(\lfloor t/a\rfloor\) has at most \(a\) preimages, and
shifting the ends of the interval costs \(O(1)\). Consequently
the sum of (4) over the window divided by \(H\) differs from its
own dyadic mean divided by \(X\) by \(o(L^{-1/2})\) in probability.
This holds for the whole finite truncated indicator at each fixed \(J\).

For the discarded set, each \(p\in P\) with \(p^J\mid n\)
gives an integer \(n/p^J\) satisfying even inert valuations
outside \(P\). The one-variable upper sieve for this inert-prime
set bounds its count up to
\(3X/p^J\) by \(O_d(X p^{-J}/\sqrt L)\) for fixed \(J\) and
sufficiently large \(X\). Both the dyadic mean and the
expectation of the discarded window count, in their respective
normalizations, are thus \(O_d(\sum_{p\in P}p^{-J})\).
Markov's inequality, then \(J\to\infty\), puts back the omitted
integers. Bernays' asymptotic for the genus sets its dyadic mean.
For an individual class, the expectation of the difference from
the genus over the window is \(o(\mu_X(H))\) by Bernays'
class–genus comparison, since each exceptional integer occurs in
at most \(H\) starting windows. This transfers concentration in
probability. The uniform higher moment bounds (1) turn these
probability statements into (3), by uniform integrability at
every fixed moment order.
[Heimrath, §2, Inputs A–B](https://arxiv.org/pdf/2611.32160v1)

For longer \(H\le X\), take
\(h=\min(\lfloor\sqrt{H\sqrt L}\rfloor,\lfloor X^{1/32}\rfloor)\),
so \(h/H\to0\) and \(h/\sqrt L\to\infty\). Divide the window into
length \(h\) blocks and a remainder of length less than \(h\).
For starts in \((X,2X]\), all shifted starts of these blocks
lie in \([X,3X]\). The \(L^r\) bound (3) at length \(h\) on the
two covering dyadic ranges is uniform after restriction to each
translated interval of starting points. Their means
\(\mu_X(h)\) and \(\mu_{2X}(h)\) are asymptotic. Minkowski's
inequality for the sum of the blocks proves the limit, since the
remainder is bounded by an additional length \(h\) count with
\(L^r\)-norm \(O(\mu_X(h))=o(\mu_X(H))\).
For starts in \([1,X]\), first keep finitely many dyadic intervals
covering \([\varepsilon X,X]\). The proof applies to each of
these fixed-proportion ranges, with the same logarithmic
normalization. A fixed number of length \(h\) dyadic estimates
still covers longer translated starts up to \(2X\). The moment
bound (1) on the full starting range then lets
\(\varepsilon\) tend to zero. The same covering argument treats
the stated translated windows. The factorial claim follows
from (3) and \(\mu_X(H)\to\infty\).

In the notation of Heimrath's §4, for uniform starts in \([1,X]\)
and \(E=E_{\mathcal R}\), the theorem proves the signed estimate
\[
 \sum_{\substack{1\le h_1,\ldots,h_k\le H\\\mathrm{distinct}}}
       \bigl(\rho_k(\mathbf h;X)-\rho_1(X)^k\mathfrak S_{\mathbf h}\bigr)
       =o((H\rho_1(X))^k).
 \tag{5}
\]
Indeed the actual sum is given by the factorial moment, with
the factor \(\lfloor X\rfloor/X\), and the main-series sum is
given by Theorem 7.3. This removes pointwise U(k) at every order
for the relative asymptotic when \(H/\sqrt L\to\infty\).
At bounded positive \(H/\sqrt L\), Theorem 1.9 has no
vanishing error term. Even in the growing-window range (3)
only gives \({\rm Var}(Z_E)=o(\mu_X(H)^2)\).
[Heimrath, Theorem 7.3](https://arxiv.org/pdf/2611.32160v1)

## 3. Void probabilities and gap-power bounds for individual forms

**Proposition.** Fix \(d\), a class or genus \(E\), and
\(0<\varepsilon<1/2\). There is \(T_0>0\) such that, uniformly for
\(T\ge T_0\) and \(H=T\sqrt{\log X}\le X/2\), one has
\[
 \Pr_X(Z_E(t,H)=0)\ll_{d,\varepsilon}T^{-1/2+\varepsilon}.
 \tag{6}
\]
For the increasing enumeration \(e_1<e_2<\cdots\) of \(E\)
and each fixed \(1\le\gamma<3/2\),
\[
 \sum_{e_j\le X}(e_{j+1}-e_j)^\gamma
       \asymp_{d,\gamma} X(\log X)^{(\gamma-1)/2}.
 \tag{7}
\]

Write \(d=f^2D\) with \(D\) fundamental, \(F=\mathbb Q(\sqrt D)\),
and \(\mathcal O_d=\mathbb Z+f\mathcal O_F\). Choose a form
\(Q(x,y)=a x^2+bxy+cy^2\) in the class or genus and set
\(\beta=(b+\sqrt d)/2\). Then \(\mathcal O_d=\mathbb Z[\beta]\),
and \(I=\mathbb Za+\mathbb Z\beta\) is stable under that order,
since \(\beta^2-b\beta+ac=0\). The identity
\(N_F(ax+\beta y)=a Q(x,y)\) shows that the set of values of \(Q\)
contains
\[
  a f^2 \{N_F(z):0\ne z\in\mathcal O_F\}.
 \tag{8}
\]
Indeed \(f z\in\mathcal O_d\) and \(a f z\in I\). This uses the
leading coefficient of any representative, with no primitivity
restriction on the coordinates and no class-number restriction.

In Theorem 1.5 of Matomäki–Radziwiłł take \(K=F\), which is normal
quadratic, so their \(\delta_F(Y)\asymp_d1/\sqrt{\log Y}\).
Let \(M=a f^2\), \(Y=X/M\), and let \(h_0\delta_F(Y)^{-1}
=\lfloor H/M\rfloor\). For the asserted range, \(h_0\asymp_d T\),
and by increasing \(T_0\) we ensure
\(2\le h_0\le\delta_F(Y)Y\). The integer start
\(\lfloor t/M\rfloor\) has at most \(M\) preimages. Every
positive norm in \((\lfloor t/M\rfloor,\lfloor t/M\rfloor+
\lfloor H/M\rfloor]\) supplies a value in the original window
by (8). Part (i) gives (6), including the possible bounded
endpoint count.
[Matomäki–Radziwiłł, Theorem 1.5(i) and (5)](https://arxiv.org/pdf/2007.04290v1)

The gaps of \(E\) inside a gap of the subset (8) sum to that
larger gap, so their \(\gamma\)-powers sum to at most its
\(\gamma\)-power. The gaps with starts \(\le X\) are thus bounded
by an initial constant and the gaps of the subset with starts
\(\le X\). Multiplying norms by \(M\) rescales each gap power
by \(M^\gamma\), so Theorem 1.5(ii) gives the upper bound in
(7). For the lower bound the gaps counted have total length
at least \(X-e_1\) and there are \(\sim b(d)X/\sqrt{\log X}\)
of them. Jensen's inequality completes the proof.
[Matomäki–Radziwiłł, Theorem 1.5(ii)](https://arxiv.org/pdf/2007.04290v1)

For a uniformly sampled member of \(E\cap[1,X]\), let \(G_X\) be
its next gap multiplied by \(\rho_E(X)=\#(E\cap[1,X])/X\).
Bernays and (7) give \(\sup_{X\ge X_0}\mathbb E G_X^r<\infty\)
for each \(1<r<3/2\). Hence for every \(0<\gamma<3/2\) the
\(\gamma\)-powers are uniformly integrable, by choosing
\(\max(1,\gamma)<r<3/2\). If the normalized first-gap law
converges to a unit exponential, the \(\gamma\)-moments converge
to \(\Gamma(1+\gamma)\) in this range. The first moment already
converges to one unconditionally: the gap sum telescopes, and
the last gap is \(O_{d,r}((X(\log X)^{(r-1)/2})^{1/r})=o(X)\)
by (7), so the sum of the gaps divided by \(X\) tends to one.
[Conditional gap convergence](HEIMRATH_POISSON_MOMENTS.md#joint-poisson-laws-point-processes-and-gaps)

## 4. A CRT countermodel for the third factorial moment

**Proposition.** Fix a genus. There exist triangular arrays of
integer indicator values with one-point means
\(\sim b(d)/\sqrt{\log X}\) which obey the finite congruence
masks used at any fixed order in Heimrath's proof of Theorem 7.3.
They satisfy the uniformly normalized pair asymptotic U(2)
for every fixed mean-spacing shift budget. Nevertheless
their third factorial moments at intensity one tend to \(1/2\).
This concerns the information furnished by the finite
congruence masks and the pair asymptotic. The arrays have no
global arithmetic representation requirement.

To construct the arrays let \(B=\lfloor\sqrt{\log X}/b(d)\rfloor\),
\(Y=c\log B\) with fixed \(0<c<1/2\), and
\(R=\log B\exp(\sqrt{\log\log B})\). Set
\(\alpha_p=\lceil \log R/\log p\rceil\) for \(p\le Y\),
\(Q_0=\prod_{p\le Y}p^{\alpha_p}\), and let \(T\subset\mathbb Z/Q_0\)
be the allowed set defined by all the reductions of \(S_p\) at
these powers. For each fixed \(k\), the depth parameter eventually
exceeds \(\log B(\log\log B)^k\), so this imposes every corresponding
congruence of the proof at window scales \(B\) and \(H\le B\) with
the chosen cutoff constant \(c\). Write the normalized pair
factor of this stronger periodic mask as
\[
  \Phi(h_1,h_2)
  = \frac{\#((T-h_1)\cap(T-h_2))/Q_0}{(|T|/Q_0)^2}.
\]
Put \(\delta_0=|T|/Q_0\). The prime number theorem and
\(p^{\alpha_p}<pR\) give \(Q_0\le B^{2c+o(1)}=o(B)\).
The one-point lower bound \(\delta_{\{0\}}(p)\ge1/6\) at
exceptional primes and \(\delta_{\{0\}}(p)=p/(p+1)\) at
unramified odd inert primes give
\(\delta_0\gg_d(\log Y)^{-1/2}\).
[Heimrath, Theorem 7.3 and Lemmas 5.18–5.21, 6.11](https://arxiv.org/pdf/2611.32160v1)

For clarity the pair factor converges *uniformly in absolute
error* to the full singular series for distinct
\(|h_i|\le B^2\). Both the exact and truncated factors at an odd
inert prime are at most \(1+1/p\), so the product bound for
\(p\le Y\) is \(O_d((\log Y)^{1/2})\) by Mertens in fixed
progressions. The local truncation errors from Lemmas 5.18
and 6.11 are \(O_d(1/R)\); telescoping costs
\(O_d((\log Y)^{1/2}\pi(Y)/R)=o(1)\), even if some exact
small-prime factors vanish. For \(p>Y\) the normalized factor
is \(1+O(p^{-2})\) away from the shift difference \(h_1-h_2\).
At collision primes it is \(1+O(1/p)\). The lower bound in
this last estimate follows from
\(\mu_p((S_p-h_1)\cap(S_p-h_2))\ge2\mu_p(S_p)-1\)
and \(\mu_p(S_p)=p/(p+1)\).
There are at most \(\log|h_1-h_2|/\log Y\) collision primes
above \(Y\), hence the tail product differs from one by
\(O(1/\log\log B)\). The bound on the small-prime product
makes the resulting additive error \(O_d((\log\log B)^{-1/2})\).
In particular \(\Phi(h_1,h_2)=\mathfrak S_{\{h_1,h_2\}}+o(1)\)
uniformly in the stated range.

Take \(H=Q_0\lfloor B/Q_0\rfloor\sim B\) and partition the
integers into consecutive blocks of length \(H\). Each block
has exactly \(M=H\delta_0\to\infty\) eligible positions, those in
\(T\) modulo \(Q_0\). Use independent choices for the blocks.
In each block choose a uniform subset of the eligible positions
of size \(N\in\{0,1,2\}\), where
\[
  \Pr(N=1)=1/M,\qquad
  \Pr(N=0)=\Pr(N=2)=(M-1)/(2M).
\]
Thus \(\mathbb E N=1\), \(\mathbb E(N)_2=(M-1)/M\).
Each eligible site has probability \(1/M\) of selection,
and each distinct eligible pair has joint probability \(1/M^2\),
regardless of whether they share a block. For three distinct
eligible sites, the joint probability is zero within one
block and \(1/M^3\) otherwise. Write \(A_X(n)\) for the
resulting indicator array.

The expected average of \(A_X(n)\) over \(1\le n\le X\) is
\(H^{-1}(1+O(Q_0/X))\) by complete periods. The expected pair
average equals \(H^{-2}(\Phi(h_1,h_2)+o(1))\), since
discarding the incomplete period costs \(O(Q_0/X)\) before
division by \(M^2\). To compute the third factorial moment of
the window, write \(u\) for the phase of its start as a fraction
of a block. The two pieces have \(M(1-u)+O(\delta_0 Q_0)\) and
\(Mu+O(\delta_0 Q_0)\) eligible sites by their periodicity.
Their sum is \(M\). The expected third factorial moment is
\(1-(1-u)^3-u^3+o(1)\), uniformly in \(u\), by excluding
triples lying wholly in either piece. Integrating over the
asymptotically uniform block phase gives \(1/2\).

A deterministic realization exists for every sufficiently
large \(X\) with these asymptotics. Averages over \(1\le n\le X\)
of the one- and two-site functions for \(|h_i|\le B^2\) have
variance \(O(B^2/X)\): terms farther apart than \(2B^2+2H\)
in their starts use disjoint blocks, and the summands are
bounded. By Chebyshev and a union bound over \(O(B^4)\) pairs,
the probability that any such average differs from its
expected value by more than \(H^{-3}\) tends to zero.
The sliding-window third factorial average has variance
\(O(H/X)\) because the counts are bounded by four and windows
more than \(2H\) apart use disjoint blocks. Require its error
to be at most \(1/H\) in the same realization.
The one-site normalization is then \(H^{-1}(1+O(H^{-2})+
O(Q_0/X))\). Replacing \(H^{-2}\) in the pair asymptotic
by the square of this mean costs a uniform \(o(1)\) after
normalization, since the pair factors are
\(O_d((\log\log B)^{1/2})\). The range \(B^2\) contains each
fixed multiple of the mean spacing for large \(X\).

The arrays even reproduce the mixed triple limits with their
finite CRT density. Put \(D_X(n)=M^{-1}1_T(n\bmod Q_0)\), whose
sum over each length \(H\) window is exactly one and whose
supremum is \(1/M\). The one- and two-actual window sums tend to
one, by the pair asymptotic and Theorem 7.3 at order two.
Inserting one, two or three \(D_X\) factors in the ordered
distinct triple sum gives respective limits one: remove the
distinctness conditions involving model slots at cost \(O(1/M)\),
using the bound of four actual points per window. Expanding
the product of three \(A_X-D_X\) factors gives a signed
ordered distinct-shift sum with limit \(-1/2\).

This construction shows where the finite CRT argument stops.
It gives exact normalized volume and averaging identities for
the periodic mask, and even exact agreement of the auxiliary
array with the mask's rescaled pair law in expectation, while
the allocation of actual triples within a block remains free.
For the Gaussian indicator the unresolved analytic estimate
is the signed triangularly weighted centered triple (1) in
the existing note, or its equivalent restricted integral (7).
Its known model and pair subtractions remain in force. The
countermodel does not rule out using the exact multiplicative
invariances of the actual indicator to prove that estimate.
[Averaged Gaussian-norm triples](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#model-concentration-and-the-exact-signed-target)
