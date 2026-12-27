# Local St Petersburg laws for the cyclotomic λ-invariant

An individual value near the center occurs on the order of
\(X/\log\log X\) times. Far out on the right, the same density profile
reappears around a translate by a large power of two. Almost every
twist at such a value has exactly one prime responsible for the
translation. Removing its contribution recovers the central
conditional law of the whole payoff vector. In both regimes one can prescribe **one exact value**
and still get the usual distribution of the two-primary group.

## Statements

Use the [family and payoff formula](HECKE_ST_PETERSBURG.md#the-family-and-the-payoffs)
of the phase theorem. Thus \(E/\mathbb Q\) has odd squarefree conductor
\(N>1\), good ordinary reduction at two, negative minimal discriminant
of odd valuation at every bad prime, full binary image and torsion
classical cyclotomic Selmer dual with \(\mu=0\). Choose \(D\) uniformly
among positive squarefree integers up to \(X\) congruent to one modulo
four and prime to \(N\). At 431 take \(E=[1,-1,1,-9,-8]\) and \(d=2\).
In general put
\[
 d=\lambda(E),\quad S=\lambda(E_D)-d=\sum_{j\ge1}2^j C_j,\quad
 L=\log\log X,\quad t=2L/3,\quad
 \theta_X=t/2^{\lfloor\log_2 t\rfloor},\quad
 y_k=2k/t-\log_2 t .
\]
Here \(C_j\) counts primes dividing \(D\) with even trace and
\(p\equiv 2^{j+1}\pm1\bmod 2^{j+2}\). Let \(C=(C_j)_{j\ge1}\),
and let \(f_\theta\) be the density of
[\(Z_\theta\) in (2)](HECKE_ST_PETERSBURG.md#the-limit-laws).
All limits below are as \(X\to\infty\).

**Theorem (Exact values and their dyadic translates).**
The densities are jointly continuous in phase and position, real
analytic in position and strictly positive everywhere. We have
\[
 \sup_{k\in\mathbb Z}
 \left|\frac t2\,\mathbb P_X(S=2k)-f_{\theta_X}(y_k)\right|
 \longrightarrow 0.                                                \tag{11}
\]
Uniformly for \(|y_k|\le M\) with \(M\) fixed, and integers \(h\) with
\(L^4\le 2^h\le\exp(L^{1/3}/2)\),
\[
 \begin{aligned}
 \mathbb P_X(S=2k)&\sim \frac{2}{t} f_{\theta_X}(y_k),\\
 \mathbb P_X(S=2^h+2k)&\sim \frac{2}{2^h} f_{\theta_X}(y_k).
 \end{aligned}                                                      \tag{12}
\]
In the second line the conditional probability of \(C_h=1\) tends
uniformly to one. Moreover, writing \(e_h\) for the unit vector
of index \(h\),
\[
 d_{\rm TV}\big(\mathcal L_X(C-e_h\mid S=2^h+2k),
                       \mathcal L_X(C\mid S=2k)\big)=o(1)            \tag{12a}
\]
uniformly in the same range. View both vectors in the space of
finitely supported integer sequences, allowing the exceptional
negative entry. No optimal endpoint is claimed.

**Theorem (Conditioning on rare payoff events).**
Let \(\mathbf n=(\dim_{\mathbb F_2}2^{i-1}\operatorname{Sel}_{2^\infty}
(E_D/\mathbb Q)[2^i])_{i\ge1}\). Write \(\Pi\) for the
[fair-parity alternating matrix chain](HECKE_ST_PETERSBURG.md#independence-before-rescaling).
There are \(\epsilon_X\to0\) and \(\rho_X=o(\eta_X)\), where
\(\eta_X=\exp(-L^{1/3})\), such that for **every** set \(U\) of
count vectors,
\[
 \sum_{c\in U}\sum_v
 \left|\mathbb P_X(C=c,\mathbf n=v)-\mathbb P_X(C=c)\Pi(v)\right|
 \le \epsilon_X\mathbb P_X(C\in U)+\rho_X .                        \tag{13}
\]
In particular, conditional on any such event of probability at least
\(\eta_X\), the entire path law tends to \(\Pi\) in total variation,
uniformly in the event.

**Corollary (Rank and two-primary Sha on exact fibres).**
In (13) one may replace the path by
\(A=(\operatorname{rank}E_D(\mathbb Q),\Sha(E_D/\mathbb Q)[2^\infty])\)
and \(\Pi\) by [the group law \(\Pi_*\) in (10)](HECKE_ST_PETERSBURG.md#the-group-and-the-rank),
using the low-corank converse specified there. In particular
\[
 \sup_{k\in\mathbb Z}\sum_a
 \left|\frac t2\,\mathbb P_X(S=2k,A=a)-f_{\theta_X}(y_k)\Pi_*(a)\right|
 \longrightarrow0.                                                 \tag{14}
\]
On **each** fibre in either line of (12) the conditional law of \(A\)
is within \(o(1)\) of \(\Pi_*\) in total variation, uniformly.
One can also include \(A\) alongside both vectors in (12a).
For example the conditional probability of rank zero and trivial
two-primary group tends to
\(\tfrac12\prod_{i\ge1}(1-2^{1-2i})\) in both windows.
This leaves room for the different [fixed-value laws at 431](HECKE_FIXED_LAMBDA_SHA.md#the-law-at-fixed-lambda).

### Inputs and strategy

[Kevei and Terhesiu, Theorem 2](https://real.mtak.hu/204452/1/SRTrev2.pdf#page=8)
give a local limit for independent identically distributed lattice
variables of span one under their geometric partial attraction
hypothesis (9). The arithmetic sum has dependent prime indicators.
We use Fourier inversion directly, obtaining high frequency decay
by varying the prime divisors inside short intervals. The weak
phase theorem supplies the low frequencies.

For (13) we need accuracy beyond a qualitative exceptional set.
We use [Smith I, v2](https://arxiv.org/pdf/2207.05674v2)
and [Smith II, v2](https://arxiv.org/pdf/2207.05143v2),
abbreviated I and II. The inputs are I, Theorems 5.2 and 4.18
on symbols and higher Selmer groups, and II, Proposition 7.7
on first-layer moments. We check the grid hypotheses again after
fixing growing dyadic residues. We give our own exceptional-set
estimates and the variant of the character estimates in II,
Proposition 9.3 needed here. A qualitative marginal limit on a fixed
twist family alone would give no such conditioning result.

## Partition into products of prime intervals

Write \(K=\mathbb Q(E[2])\), \(V=E[2]\), and fix \(V_0\) containing
\(2,\infty\) and the primes of bad reduction, enlarged by I,
Proposition 3.12 for the starting tuple \((K/\mathbb Q,V_0,2)\).
Write \(A_0=K(V_0)\) for the maximal elementary abelian two-extension
of \(K\) unramified outside \(V_0\), and \(G=\operatorname{Gal}(A_0/\mathbb Q)\).
This is a fixed finite normal extension. Set
\[
 R_a=\exp(\exp(L^a)),\qquad \delta=e^{-L^2},\qquad
 J=\lceil L^{0.35}\rceil,\qquad q=2^{J+2}.
\]
All implied constants may depend on the fixed data.

A coarse box fixes the prime factors of \(D\) below \(R_{0.36}\),
including the part supported in \(V_0\). Each remaining
prime is assigned a half-open interval of successive endpoints
\(R_{0.36}(1+\delta)^i\), \(i\ge0\), and a residue modulo four.
Call these primes moving. Those with left endpoint below \(R_{0.52}\)
are medium and the others large. Primes below \(R_{0.36}\) outside
\(V_0\) are called small. Keep only boxes with

* distinct moving intervals and every product in \([\sqrt X,X]\),
* \(n=L+O(L^{0.8})\) moving coordinates, at most \(L^{0.40}\)
  small and at most \(L^{0.56}\) medium coordinates.

We can take \(3L^{0.8}\) for the tolerance in the second condition.
The congruence modulo four is constant in a box. Retained boxes
are disjoint, and the conditional measure is the product of uniform
measures on the indicated sets of primes.

Here and below the discarded probability is \(o(\eta_X)\). We
detail the estimates to keep this scale explicit. Take
\(r=\lceil L^{0.34}\rceil\), \(Y=X^{1/(10r)}\). For any set of
primes up to \(Y\) with reciprocal sum \(B\), count the distinct
divisors from it of a uniform integer up to \(X\). The \(2r\)-th
moment about \(B\) differs from its independent Bernoulli analogue
with means \(1/p\) by \(O(4^rY^{2r}/X)\). Expand into ordered
tuples and use the floor error for divisibility by the product of
the distinct selected primes. The independent moment is at most
\((C_0r(B+r))^r\) for an absolute \(C_0\). Indeed the centered
exponential moments at \(\pm u\), \(0<u\le1\), are at most
\(\exp(O(Bu^2))\). Bound the even term in their sum with
\(u=\sqrt{r/(B+r)}\).

There are at most \(10r\) larger prime factors. By the prime
reciprocal sum estimate the means up to \(Y,R_{0.36},2R_{0.52}\)
are \(L-O(\log L),L^{0.36}+O(1),L^{0.52}+O(1)\), respectively.
The indicated deviations thus cost \(O(\exp(-c r\log L))\) by
Markov's inequality. Restricting to our family costs a bounded
factor by [the count in (5)](HECKE_ST_PETERSBURG.md#divisibility-and-the-critical-range).
Two primes in the same interval cost
\(\ll\sum_{R_{0.36}\le p\le X}p^{-1}(\delta+1/p)
\ll L\delta+1/R_{0.36}\), by counting multiples.
The ratio of any two products in a box is \(1+O(L\delta)\).
Products in boxes meeting either boundary cost
\(O(L\delta+X^{-1/2})\), allowing also all smaller integers.

### Uniform Chebotarev estimates

For an interval \([H_0,(1+\delta)H_0)\) used above, Frobenius
in \(A_0(\zeta_q)/\mathbb Q\) has the uniform group law on
conjugacy classes (mass proportional to class size), with relative
error \(O(e^{-L^6})\) per class. For large intervals we will also
use the same estimate with
\[
 P=K(V_0\cup\{\text{small primes of the box}\})
\]
in place of \(A_0\), after a further exclusion of probability
\(o(\eta_X)\).

Here are details using [II, Theorem 8.6 and Proposition 8.7](https://arxiv.org/pdf/2207.05143v2#page=45).
The degrees and logarithms of absolute discriminants of these two
normal fields with \(\zeta_q\) adjoined are at most
\(\exp(O(L^b))\), with \(b=0.35,0.40\), respectively.
Indeed the Kummer space for \(P/K\) has dimension
\(O_E(1+\#\{\text{small primes}\})\) by the unit and class groups
and valuation parities. The ramified primes have sum of logarithms
\(O_E(1+L^{0.40}\exp(L^{0.36}))\) in the second case and bounded
sum in the first. The usual different bound
\(v_p(\Delta)\le [F:\mathbb Q](1+v_p([F:\mathbb Q]))\) for a
normal field \(F\) gives the assertions.

Use the exceptional-zero proposition at \(x=R_{0.355},R_{0.46}\),
respectively. The possible exceptional quadratic field has squarefree
radicand of absolute value \(\gg\log x\). In the first case this
excludes containment by ramification. In the second, discard boxes
where its odd prime support outside \(V_0\) is contained in the
small primes. The product of that support is \(\gg_E\log x\), so
counting multiples costs \(O_E(1/\log x)=o(\eta_X)\). This exclusion
depends on the small primes alone.

In each case \(\log H_0\ge \exp(L^a)\) with \(a=0.36,0.52\),
respectively. Thus \(\log H_0\) exceeds ten times the degree times
the squared logarithmic discriminant. Relative to \(H_0\), the
zero term and the remaining error in Theorem 8.6 at either endpoint
are \(O(\exp(-\exp(cL^a)))\), using the zero gap \(\gg1/\log x\).
Even after division by \(\delta\), multiplication by \(\log H_0\le e^L\)
and loss of the degree, the claimed relative error follows.

## The lattice law

Write \(W(p)\) for the contribution of \(p\) to \(S\) and
\(\xi(p)\) for the sign of its permutation on the three nonzero
points of \(V\). On a retained coarse box the moving pairs
\((W(p),\xi(p))\) differ in total variation by \(o(\eta_X)\) from
\(n\) independent copies of the pair given by
\[
 \mathbb P(W=0)=1/3,\qquad
 \mathbb P(W=2^j)=\tfrac23\,2^{-j}\quad(j\ge1),\qquad
 \mathbb E(\xi\mid W)=
 \begin{cases}1&W=0,\\-1/2&W>0.\end{cases}                         \tag{15}
\]
Indeed \(K\) is disjoint from the dyadic cyclotomic fields by its
sign field \(\mathbb Q(\sqrt{-N})\). Each level \(j\le J\) has
one of its two residue classes in each odd class modulo four.
The identity and transpositions occur in ratio \(1:3\).
Payoffs above \(2^J\) have total probability
\(O(L2^{-J}+Le^{-L^6})=o(\eta_X)\) over the moving coordinates,
and summing relative errors over the remaining categories proves
the comparison. The primes fixed below \(R_{0.36}\) keep their
actual contributions.

We record the parity consequence now. By
[the root number formula (8)](HECKE_ST_PETERSBURG.md#selmer-inputs)
and quadratic reciprocity the root number on the box is a fixed
sign times the product of the moving \(\xi(p)\). Indeed
\(\xi(p)=(-N/p)\), and \(p\bmod4\) is fixed. Conditional on the
individual independent payoffs, the mean of the product has expected
absolute value \((1/3+(2/3)/2)^n\). Passing to the coarser statistic
\(C\) only decreases this bound. The comparison and the discarded
mass therefore give
\[
 \sum_c |\mathbb E_X[1_{C=c}\,w(E_D)]|=o(\eta_X).                  \tag{16}
\]

### Fourier inversion

For the characteristic function \(\phi\) of \(W\) in (15),
\[
                |\phi(v)|\le \exp(-c|v|),\qquad |v|\le\pi/2.
\]
For \(v\ne0\) take the least \(j\ge1\) with \(2^j|v|\ge1\).
Then \(2^j|v|\le\pi\) and \(2^{-j}\gg |v|\). The cross term
of the atoms \(0,2^j\) in \(1-|\phi(v)|^2\) gives the bound.
Consequently, for \(Y_X=S/t-\log_2 t\),
\[
 |\mathbb E_X e^{iuY_X}|\le e^{-c'|u|}+o(\eta_X)
                        \qquad(|u|\le\pi t/2)                      \tag{17}
\]
uniformly, since \(n\sim L\) in every retained box. The fixed small
contributions affect only the argument of the conditional
characteristic function.

The [phase theorem](HECKE_ST_PETERSBURG.md#why-the-phase-survives)
gives weak convergence along every convergent phase and the uniform
bound \(e^{-c|u|}\) for the limiting characteristic functions
\(\psi_\theta\). Thus the empirical characteristic function cut off
to the interval in (17) differs from \(\psi_{\theta_X}\) by
\(o(1)\) in \(L^1(du)\). Use bounded convergence on compact sets
along phase subsequences and then (17), since \(t\eta_X\to0\).
The inverse integral with factor \(e^{-iuy_k}/(2\pi)\) gives
\((t/2)\mathbb P_X(S=2k)\) for the cut-off function and
\(f_{\theta_X}(y_k)\) for the limit. This proves (11).

The same exponential bound gives joint continuity and analyticity
in the spatial variable by Fourier inversion. Split every Poisson
mean, centering term and drift in the series for \(Z_\theta\) into
two halves. The two independent summands have the same density,
real analytic by the square root of the modulus bound. It is
nonnegative, integrates to one and has isolated zeros. Its
self-convolution is strictly positive at every point. This gives
a uniform lower bound on each compact phase-position set and
proves the first relative estimate of (12).

### A single large contribution

Put \(B=2^h\) in the range of (12) and \(s=2k\) with \(|y_k|\le M\).
In particular \(0<s<B\) for large \(X\). On the retained coarse
boxes replace the moving payoffs by the independent ones in (15),
using the original box probabilities normalized to sum to one.
The total error on events is \(o(\eta_X)=o(1/B)\). Conditional on **any**
retained box in this model the mass of any single value of the
sum is \(O(1/t)\), by integrating the bound for \(|\phi|^n\).

Write \(C^-,S^-\) for the counts and sum after deleting one
specified moving coordinate. For any vector of **moving** counts
with \(u\) positive games in total, the ratio of its probabilities
for \(n-1\) and \(n\) games is exactly
\[
                       \frac{n-u}{n/3}
\]
by the multinomial formula, including zero ratio at \(u=n\).
This is \(1+O(n^{-1/4})\) when \(|u-2n/3|\le n^{3/4}\).
The complement has mass \(O(e^{-c\sqrt n})\) under either law
by the binomial exponential bound. Adding back the fixed counts
and restricting to total \(s\) shows, uniformly for all sets \(F\),
\[
 \mathbb P(C^-\in F,S^-=s\mid\text{box})
 =\mathbb P(C\in F,S=s\mid\text{box})+o(1/t).
\]
Here the restriction to one total is important for the error,
using the within-box bound just proved.

Mark one moving coordinate paying \(B\). The expected number of
marks on \(S=B+s,\ C-e_h\in F\), using \(\mathbb E_{\rm box}\)
for the mixture, is
\[
 \frac{2}{3B}\mathbb E_{\rm box}
       [n\,\mathbb P(C^-\in F,S^-=s\mid\text{box})]
       =\frac tB\mathbb P_X(C\in F,S=s)+o(1/B).
\]
Here \(n/L\to1\) uniformly and the right side has returned to the
arithmetic measure at a cost \(o(t\eta_X/B)\). At this total
there is room for at most one mark. A prime below \(R_{0.36}\) paying \(B\) occurs with
probability \(O_E((L^{0.36}+h+1)/B)\) by
[the reciprocal estimate (4) and divisibility (5)](HECKE_ST_PETERSBURG.md#reciprocal-prime-sums-with-a-moving-modulus).
That is a condition on the box. Multiplying by the within-box
bound \(O(1/t)\) makes this case \(o(1/B)\).

Finally work in the original family. If the total is \(B+s\) and
no prime pays \(B\), all payoffs are at most \(B/2\). Put
\(w_p=W(p)1_{W(p)\le B/2}\). The ordered sum of \(w_pw_{p'}\)
over distinct prime divisors is then at least \(B^2/2\), by
subtracting the sum of squares. Its expectation is at most
\[
   O_E\left(\left(\sum_{p\le X,\ p\nmid2N} w_p/p\right)^2\right)
             =O_E((hL+h^2)^2)
\]
by the same two estimates. Since \(h=O(L^{1/3})\) and \(B\ge L^4\),
this case also costs \(o(1/B)\). Thus
\[
 \mathbb P_X(C-e_h\in F,S=B+s)
      =\frac tB\mathbb P_X(C\in F,S=s)+o(1/B)
\]
uniformly in \(F\). Taking the whole space and using the first
line of (12) proves its second line. Dividing by that mass gives
(12a) and the assertion about \(C_h\), since \(s<B\).

## Holding the payoffs fixed in the Selmer calculation

Refine each coarse box by the rational Frobenius conjugacy class
in \(G\) and exact residue modulo \(q\) at each moving prime.
Discard moving payoffs above \(2^J\), at the cost already estimated.
On every resulting box \(C\) and parity are constant. The extra
conditions below discard only \(o(\eta_X)\) of the original measure.

Let \(I\) index all prime factors outside \(V_0\), including the
small singletons. Require, among the large coordinates, at least
\(3|\mathcal C||I|/(4|G|)\) occurrences of each conjugacy class
\(\mathcal C\) of \(G\). Require also at least \(L^{0.58}\)
identity coordinates with intervals contained in
\([R_{0.54},R_{0.60}]\) and at least \(L^{0.9}\) identity coordinates
with left endpoint above \(R_{0.80}\). Call these last two sets
the early and late identity coordinates.

To verify the cost, apply the moment bound above to each class
between \(R_{0.54}\) and \(Y\), and to the identity between
\(R_{0.55},R_{0.59}\) and between \(R_{0.81},Y\). The corresponding
means are asymptotic to \(|\mathcal C|L/|G|\),
\(L^{0.59}/|G|\) and \(L/|G|\) by fixed-field Chebotarev and
partial summation. The smaller windows used for counting leave
room at the endpoints. A fixed fractional downward deviation in
any of these counts costs \(O_E(\exp(-cr\log L))\), since all the
means exceed \(r\) by a power of \(L\) and \(|I|\sim L\).

### Passing to a grid

Use the ramification section from an assignment of approximate
generators as in I, Notation 3.8 and §3. Take the module
\(E[2^\infty]\) with its local Kummer conditions.
As in [the proof of P11.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex),
I, Definitions 4.2–4.3 and Example 4.4 apply, and II, Case 2.13 holds
for every set of local twists. Briefly, the Weil pairing identifies
the dual conditions. The invariant quadratic refinement on \(V\)
taking sign \(-1\) on each nonzero vector kills the Poonen–Stoll
obstruction. Simplicity leaves just the submodules \(0,V\), both
giving ratio one, and \(\operatorname{End}_{S_3}V=\mathbb F_2\).
A universal class vanishes on \(G_K\) by the cyclic restriction
test and then by \(H^1(S_3,V)=0\). The latter follows from the
normal subgroup of order three with zero invariants. There is no
rational torsion correction, so the ranks in I are the \(n_i\).

Choose representatives \(\sigma_s\in G\) for the moving coordinates,
distributing each class as evenly as possible among its elements
on the large coordinates. In particular every group element
occurs there at least \(|I|/(2|G|)\) times, allowing for rounding.
This and the bounds on the small and medium counts give II, (7.4),
since \(G_1=G\) here. Use an arbitrary single lift of each small
prime to \(\overline{\mathbb Q}\) and its Frobenius representative.

For a moving coordinate retain, for each rational prime in the box,
one algebraic prime over each place of \(A_0\) with Frobenius
**equal** to \(\sigma_s\). This is a grid \( \mathcal X=\prod_s X_s\)
in I, Definition 4.7. Equality implies the equivalence of I,
Definition 3.6. There are exactly
\(|Z_G(\sigma_s)|/\operatorname{ord}(\sigma_s)\) choices per
rational prime by conjugation and the decomposition group.
Thus counting grid points gives the uniform twist measure on the
box. The unit parameters of II, §5.2 are unique at exponent two.
Choose the character \(\chi_0\) supported on \(V_0\) by matching
one point, subtracting its ramification sections from its twist.
By I, Definition 3.10, the restrictions at \(V_0\) stay fixed.
Every point therefore gives the desired positive twist, since its
sign and ramification at the odd primes determine the signed
squarefree parameter up to a factor of two, fixed at two.

Let \(H_s\) be the largest rational prime below a lift in \(X_s\)
and \(H=\prod_s H_s\). Then \(\log\log H=L+O(1)\),
since only the bounded \(V_0\)-part was omitted. The interval
estimate for \(A_0(\zeta_q)\) gives on every moving coordinate
\[
            |X_s|/H_s\ge \exp(-O_E(L^2)),\qquad H_s\ge R_{0.36}.
                                                                    \tag{18}
\]
Indeed we have restricted to a nonempty class and residue with
density at least the reciprocal of the degree, in an interval
of relative length \(\delta\).

### Cancellation after imposing the residues

We verify for the two maxima of II, Definition 6.1 and Notation 6.2,
on these grids,
\[
                    c_{\rm bilin}+c_{\rm Cheb}\ll_E e^{-L^5}.         \tag{19}
\]
This is the step where a finer prime partition needs justification.
Use the line formula in [II, Proposition 5.4](https://arxiv.org/pdf/2207.05143v2#page=26),
as in the proof of II, Proposition 9.3. At exponent two the
off-diagonal symbols have one sign per double coset, all choices
allowed by I, Propositions 3.16–3.17 and Notation 3.18.
The alternative evaluation in I, Definition 3.21 agrees with
the corresponding symbol entry since \(m_\tau=e_0=2\).
Order the coordinates with moving ones first.

For a bilinearly ignorable pair, fix all but the two witnessing
moving coordinates \(s,t\). Up to separate functions of each of the
two primes, the phase in II, (5.5) is a character of their symbol,
nontrivial by (6.1) there. Indeed the variation in one coordinate
in Proposition 5.4 contains just the displayed interaction with the
other and terms depending on that coordinate alone. The separate
factors are signs up to a constant. Split each prime set according
to its sign and apply [I, Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=35)
on the resulting subsets. No two chosen lifts are above the same
place of \(A_0\). The uniform main terms cancel on summing the
character, and the normalized error is
\[
 \ll_E \frac{H_sH_t}{|X_s||X_t|}(H_s^{-\alpha}+H_t^{-\alpha})
\]
for a fixed \(\alpha>0\). This is sufficient by (18).

For a pair ignorable by Chebotarev, vary the witnessing large
coordinate \(s\) alone. There is no spin term by II, (6.2), and
there are no moving interactions by failure of bilinear
ignorability. What remains up to a constant is a nontrivial
character of the symbols with the fixed small primes. We verify
their joint uniformity despite the prescribed residue.

First,
\[
 P\cap K(\zeta_q)=K(\zeta_8)\subset A_0,\qquad
                   P\cap A_0(\zeta_q)=A_0 .
\]
Indeed \(P/K\) has exponent two and the maximal elementary
two-quotient of the dyadic cyclotomic group cuts out level eight.
The second equality follows by comparing degrees over \(P\) and
over \(A_0\). Thus after specifying \(\sigma_s\) and a compatible
residue, Frobenius in \(P\) is uniform up to \(O(e^{-L^6})\) in
total variation on the lifts of \(\sigma_s\). To see the measure
precisely, first choose a uniform rational prime in the interval
and a uniform place above it in \(P(\zeta_q)\). Frobenius is uniform
on each conjugacy class so the relative estimate applies per
element. Condition on the two specifications. Every eligible
rational prime has the same number of eligible places of \(A_0\),
each with equal probability, giving the grid measure there.
The symbol entries are unchanged on replacing the further lift
by our chosen one, by I, Proposition 3.16(2).

For clarity, fix a small coordinate with algebraic prime \(\mathfrak l\).
Put \(\Gamma=\operatorname{Gal}(K/\mathbb Q)\) and let \(D_l\)
be its decomposition subgroup in \(\Gamma\). An approximate
generator \(\alpha_{\mathfrak l}\in K^{D_l}\) as in I, Notation 3.8
has odd valuation at the indicated prime and even valuations
elsewhere outside \(V_0\). The prime is inert in \(K/K^{D_l}\).
Thus the conjugates indexed by \(\Gamma/D_l\) have distinct unit
valuation vectors modulo two at the primes of \(K\) above \(l\).
Different small coordinates have disjoint support there.
Their square classes are independent modulo the Kummer space of
\(A_0/K\), which has even valuations at all these primes.
Their square roots lie in \(P\), so a uniform element of
\(\operatorname{Gal}(P/A_0)\) supplies independent signs on them.

If \(g=\sigma_s|_K\), each orbit of \(g\) on \(\Gamma/D_l\)
corresponds to one double coset. The entry evaluates the quadratic
character on Frobenius raised to the orbit length for the
corresponding conjugate generator, by I, Definitions 3.13 and 3.21.
Indeed that length is the residue degree in the conjugate of
\(K^{D_l}\), and adjoining \(K^{\langle g\rangle}\) leaves that
local degree unchanged. Multiplying one lift of \(\sigma_s\) by
an element of \(\operatorname{Gal}(P/A_0)\) therefore multiplies
this entry by the product of the signs on that orbit, by expanding
the power of the product. These orbit products are independent
fair signs. This proves the claimed cancellation and finishes (19).

### First-layer moments on each refined box

For a fixed positive integer \(a\) apply
[II, Assumption 7.6 and Proposition 7.7](https://arxiv.org/pdf/2207.05143v2#page=39)
to \(a\) identical copies of the twistable module, with the full
ramification submodule \(Q=V^a\). We have verified (7.4). There is
no cancellable alternating map in II, Definition 7.2. Indeed an
equivariant map \(V^a\to (V^\vee)^a\) is a binary matrix of
multiples of the residual Weil identification. Each entry lifts
to a map on the four-torsion respecting the two connecting maps
by naturality. For an alternating map the matrix is symmetric,
so the two evaluations in (7.1) agree by duality (the sign is
irrelevant in characteristic two). Equivalently, writing
\(\delta_\sigma\) using \((\sigma-1)\) on a lift by two, pairing
with an invariant vector is dual to applying \((\sigma^{-1}-1)\)
to its lift, which induces the same connecting map in binary
coinvariants. Thus arbitrary subsets of the full-ramification
parameters are allowed in the proposition.

We explain why these parameters, when Selmer, count independent
ordered tuples exactly. In II, Definition 5.2 the ramification
subspace is generated by differences of arbitrary translates of
the inertia vectors \(u_s\in (V^a)^{\sigma_s}\). A relation among
the classes kills these differences. Conversely a proper submodule
is killed by a nonzero binary row, by simplicity and
\(\operatorname{End}_{S_3}V=\mathbb F_2\). Applied to the \(u_s\),
this row gives a common invariant vector, hence zero. The same
combination of classes is unramified outside \(V_0\). Its cocycle
\(\phi_0\) factors through \(G\), since on \(G_K\) it is a
homomorphism into \(V\) unramified away from \(V_0\). By II, (5.2),
\(\phi_0(\sigma_s)=0\) in the coinvariants for every \(s\), as
the copies are identical and the inertia combination vanishes.
Every element of \(G\) occurs. In particular \(\phi_0\) vanishes
on \(\operatorname{Gal}(A_0/K)\). Inflation-restriction and
\(H^1(S_3,V)=0\) make the combination zero.

Write \(J_a(n)=\prod_{i=0}^{a-1}(2^n-2^i)\). The full parameter
set is nonempty for large \(X\), as verified just below. In the
proposition the invariant group is trivial, the two copy parameters
are both \(a\), and the error tends uniformly to zero by (19) and
\(|I|\sim L\). Hence on each retained refined box
\[
                  \mathbb E J_a(n_1)=2^{a(a+1)/2}+o_a(1).           \tag{20}
\]

We also need the assertion for a subset of tuples. In the parameter
space of II, §5.2, before imposing the local conditions at \(V_0\),
the coordinates \(u_s\) at the identity positions are free in \(V^a\).
The conditions at \(V_0\) have codimension \(O_{E,a}(1)\) because
they take values in fixed finite local cohomology groups. This
gives \(M_0=M_1(V^a)\), since (5.3) is vacuous for the full
submodule. Under uniform counting before those conditions, every
vector in \(V^a\) occurs at least \(\lceil 2\log L\rceil\) times
in **each** of the early and late identity sets with probability
\(1-o_a(1)\), by the binomial variance bound and the finite union
bound. This persists under the bounded codimension conditions.
These occurrences already force full ramification by taking
differences with zero. Thus full parameters constitute proportion
\(1-o_a(1)\) of \(M_1(V^a)\). In Proposition 7.7 take the subset
of full parameters failing the occurrence requirement. Its main
term is \(o_a(1)\) by the proportion factor in that proposition.
So the expected number of independent Selmer tuples failing this
requirement is \(o_a(1)\), uniformly on the box.

### Determining the distribution

Fix the parity \(b\) of a box. The first moment gives tightness.
Every subsequential limit of \(n_1\) has all the moments (20),
by uniform integrability from the next moment. These are precisely
the moments of \(p_b\) in the phase theorem. Indeed for a uniform
alternating binary matrix of size \(m\ge a\), the expected number
of independent ordered \(a\)-tuples in its radical is
\[
               J_a(m)\,2^{-am+a(a+1)/2}.
\]
After a change of basis the first \(a\) rows and columns must
vanish. Taking \(m\to\infty\) through parity \(b\) gives the
moments, again using the next moment. The limiting probabilities
are \(p_b\) by the alternating matrix count, for instance
[the direct count in P11](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex).

For uniqueness, (20) for the limit with \(a=n\) bounds its mass
at \(n\) by \(O(2^{-n(n-1)/2})\), since
\(J_n(n)\gg 2^{n^2}\). The generating function of the difference
of two candidate laws is entire. The moment polynomials are monic
in \(2^n\), so the function vanishes at \(2^i\) for all integers
\(i\ge0\), and at their negatives by common parity. If nonzero,
divide out its order of vanishing at zero. On \(|z|=2^m\) the
logarithm to base two of the maximum modulus is at most
\(m^2/2+O(m)\) by the coefficient bound. Jensen's formula gives
at least \(2\sum_{i<m}(m-i)+O(1)\), a contradiction. This proves
convergence in total variation to \(p_b\), uniformly by applying
the argument to any sequence of boxes of parity \(b\).

### Higher layers

We check [I, Definition 4.19](https://arxiv.org/pdf/2207.05674v2#page=33)
for all but \(o(1)\) of the grid measure, uniformly over the retained
refined boxes. Put \(\ell=\log\log H=L+O(1)\).

1. We have \(|I|\le\ell^2\). By (18) every nonsingleton has
   \(H_s\ge\exp(\exp(\ell^{1/3}))\) and
   \(|X_s|/H_s\ge\exp(-\exp(\ell^{2/7}))\) for large \(X\).
2. The classes in I, Definition 4.7 are specified by \(O(|I|^2)\)
   symbols including spins, each with a bounded alphabet by I,
   §3. Hence classes of relative measure below
   \(\exp(-\exp(\ell^{1/4}))\) have total measure \(o(1)\).
   The first rank is tight, so the bound \((\log\ell)^{1/4}\)
   in (4.9) also holds outside measure \(o(1)\).
3. First bound \(n_1\) by a fixed constant. By the subset estimate
   after (20), except on measure \(o(1)\) every basis has the
   required occurrences, applying the estimate with \(a=n_1\)
   for each possible positive dimension. In dimension zero all
   projections vanish. This property is constant on a grid class
   by I, Proposition 4.8. The early identity positions are eligible
   prefix indices by (4.8), since \(0.60<2/3\), and the late ones
   are eligible for the two test positions since \(0.80>3/4\).
   For every positive integer \(k\le\log\ell\) take \(k\) early
   positions with zero projection on the entire first layer.
   The dual condition follows by the Weil identification. At
   the late positions every linear map of this layer to \(V\)
   occurs as a projection, by prescribing the images of a basis.
   In particular given an independent pair and a complement,
   use two projections killing the complement and opposite
   members of the pair, with the two surviving images paired
   nontrivially. This gives condition (5) there, vacuous for
   dimension at most one. Remove the fixed dimension bound by
   uniform tightness.
4. Condition (6) is the alternating structure and vanishing
   obstruction checked above.

[I, Theorem 4.18](https://arxiv.org/pdf/2207.05674v2#page=32)
therefore gives the alternating matrix transitions for the entire
path, with total variation error \(o(1)\) after averaging over
classes in the box. Together with (20) and its uniqueness argument
this gives the law \(\Pi(\cdot\mid b)\) with error \(o(1)\)
uniformly over the retained refined boxes. Only this last error
is relative to the box mass. No quantitative speed for first-layer
moment inversion is needed.

## Summation and the group

On summing over boxes with \(C\in U\), the uniform within-box
error costs \(o(1)\mathbb P_X(C\in U)\) in summed absolute
differences. Restoring excluded twists costs \(o(\eta_X)\).
The two parity laws can then be mixed with weights \(1/2,1/2\)
at each \(c\), with total error bounded by (16). This proves (13).

A path determines the Selmer corank and the finite quotient of the
two-primary group by its divisible part. For this pair (13) follows
by applying a map, with no converse input. On paths reaching zero,
Kummer gives rank zero and the whole two-primary group. On paths
reaching one use [the low-corank converse, Theorem 1.1 at two](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
as in [the proof of (10)](HECKE_ST_PETERSBURG.md#the-group-and-the-rank).
The limiting path reaches zero or one almost surely. By (13) the
mass of other paths over \(U\) is at most
\(\epsilon_X\mathbb P_X(C\in U)+\rho_X\), so allowing their actual
outcomes changes only the constants in (13). This proves the
group version. Taking \(U=\{c:\sum_j2^jc_j=2k\}\), (11) gives
\(\sup_k\mathbb P_X(C\in U)=O(1/t)\), yielding (14).
Both probabilities in (12) exceed \(\eta_X\) uniformly for large
\(X\) by strict positivity on compact sets. Division in (13) now
gives both conditional assertions. In fact (13) bounds the distance
of the joint law of \(C,A\) on either fibre from the conditional
count law times \(\Pi_*\). Applying the shift to \(C\) in the upper
fibre and using (12a) proves the joint deletion statement.

These are internal written arguments. The grid calculation uses
the cited versions of Smith directly. It does not require the
fixed-pair independence input to the averaged law. The identification
in corank one uses the imported preprint above. No numerical
experiment, independent review or formal verification is asserted.
