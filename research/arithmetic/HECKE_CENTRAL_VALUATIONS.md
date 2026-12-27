# Central 2-adic valuations, cyclotomic λ and the two-primary group

For \(E=[1,-1,1,-9,-8]\) of conductor \(431\), let \(D\) run uniformly
over the positive odd fundamental discriminants up to \(X\) prime to
431. Use the full real Néron period and put
\[
 V=v_2\big(L(E_D,1)/\Omega_{E_D}\big),\quad v_2(0)=+\infty,\qquad
 A=\Sha(E_D/\mathbb Q)[2^\infty],\qquad L=\log\log X.
\]
Write \(\mathcal N=\{V<\infty\}\), \(\mathcal R=\{\operatorname{rank}
E_D(\mathbb Q)=0\}\). Conditional on \(\mathcal N\),
\[
 \boxed{\displaystyle
 \frac{V-5L/6}{\sqrt{7L/6}}\ \Longrightarrow\ N(0,1).}                 \tag{1}
\]
The same law holds after prescribing one exact central value of
\(\lambda(E_D)\), even with any fixed doubled finite two-group \(A\) prescribed.
The valuation is **even**. In fact, for even \(v\), with or without
one exact central cyclotomic degree prescribed, its mass is
\[
 \frac{2}{\sqrt{7L/6}}\left(\varphi\left(\frac{v-5L/6}{\sqrt{7L/6}}\right)
                   +o(1)\right)
\]
uniformly in \(v\), where \(\varphi\) is the standard normal density.
The [summation argument](#summation-at-a-common-valuation) proves
this after forgetting the group. The result also holds conditional on
\(\mathcal R\), with the corank-one input specified below.

Two primes paying the same amount towards \(\lambda\) can have
different Tamagawa numbers. This variation supplies smoothing in the
valuation coordinate even at a fixed \(\lambda\). We first prove a
two-dimensional lattice estimate, then use the Selmer distribution
**before** averaging over root numbers.

## The family and its parity

The proof works separately for either sign of \(D\), or their union,
with \(0<|D|\le X\), \(D\equiv1\bmod4\) squarefree and \((D,N)=1\).
It applies to all [six models](HECKE_RADO_FAMILY.md#six-tests-including-a-failure-of-base-vanishing)
and more generally to any \(E/\mathbb Q\) satisfying the
[finite ordinary criterion](HECKE_RADO_FAMILY.md#adding-the-analytic-condition).
Thus \(N>1\) is odd squarefree, reduction at two is ordinary, the
minimal discriminant is negative with odd valuation at every bad
prime, the binary image is \(S_3\) and both the algebraic and analytic
tests there pass at some layer. Put \(d=\lambda(E)\) and
\((-1)^e=w(E)\), \(e\in\{0,1\}\). At 431, \(d=2,\ e=0\) by the
quartic calculation and the nonzero base symbol.

For \(p\mid D\) write \(b_p=\dim_{\mathbb F_2} E[2]^{\mathrm{Fr}_p}\).
With \(T=\sum_{p\mid D}b_p\), put
\[
 S=\lambda(E_D)-d=\sum_{p\mid D} W(p),\qquad
 W(p)=1_{b_p>0}\,2^{1+v_2((p^2-1)/8)} .
\]
This is the [integral cyclotomic formula (2)](HECKE_CYCLOTOMIC_MAIN_CONJECTURE.md#the-integral-equality).
Here \(b_p\) counts fixed dimensions. The multiplicity used in
[the ordinary calculation at 431](HECKE_431_ORDINARY.md#notation-and-local-data)
is two even for a transposition, which has just one fixed dimension.
The Tamagawa number at \(p\) is \(2^{b_p}\), and all old indices
are odd. Compare [Burungale–Tian v2, §3.2](https://arxiv.org/pdf/2611.11566v2#page=16)
for the local factor on admissible twists. We use the [central comparison (4)](HECKE_RADO_FAMILY.md#from-one-finite-layer-to-all-odd-twists)
on the entire indicated family, equivalently
[(6) at 431](HECKE_431_ORDINARY.md). It gives, including infinities,
\[
 V=T+\operatorname{length}_{\mathbb Z_2}
                \operatorname{Sel}_{2^\infty}(E_D/\mathbb Q).
                                                                    \tag{2}
\]
Consequently \(\mathcal N\) is exactly Selmer corank zero. By Kummer
this is rank zero **and** finite \(A\). On this event
\(V=T+h(A)\), \(h(G)=\log_2|G|\), and the alternating Cassels–Tate
pairing makes \(A\) a doubled finite abelian two-group. In particular
\(h(A)\) is even.

For the first Selmer dimension \(n_1\), [parity and the sign formula
in P11.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
give
\[
 (-1)^{n_1}=w(E_D)=w(E)\chi_D(-N)
       =(-1)^e\prod_{p\mid D}(-N/p)=(-1)^{e+T}.                     \tag{3}
\]
Indeed \(D=\prod_{p\mid D}(-1)^{(p-1)/2}p\). Reciprocity gives the
third equality for either sign. The last symbol is the permutation
sign by the quadratic subfield of the division field. Thus on
\(\mathcal N\), both \(T,V\) lie in \(e+2\mathbb Z\), whereas
\(\lambda=\lambda(E_D)\in d+2\mathbb Z\) throughout.

## Joint laws

Write \(\mathbb P\) for the family measure and \(\mathbb P_0\) for
conditioning on \(\mathcal N\). Define
\[
 a=5/6,\qquad \sigma=\sqrt{7L/6},\qquad x_m=(m-aL)/\sigma,\qquad
 t=2L/3,\quad\theta=t/2^{\lfloor\log_2 t\rfloor},\quad
 y_k=2k/t-\log_2 t.
\]
Let \(\varphi\) be the standard Gaussian density and \(f_\theta\)
the density of [the St Petersburg variable \(Z_\theta\)](HECKE_ST_PETERSBURG.md#the-limit-laws).
Use the following two choices of \(s,u\).

| Range | \(s\) | \(u\) |
|---|---:|---:|
| All \(k\in\mathbb Z\) | \(2k\) | \(t\) |
| \(\lvert y_k\rvert\le M,\ B=2^j,\ L^4\le B\le\exp(L^{1/3}/2)\) | \(B+2k\) | \(B\) |

All errors are uniform in the indicated ranges, with \(M\) fixed.
A central fibre means the first row with \(|y_k|\le M\).

**Theorem (Tamagawa sum and cyclotomic degree).**
Uniformly also in \(m\in\mathbb Z\),
\[
 \frac{u\sigma}{2}\mathbb P(T=m,S=s)
       =\varphi(x_m)f_\theta(y_k)+o(1).                             \tag{4}
\]
In particular the unconditioned sum has lattice step one. There is
no parity relation with \(S/2\).

Let \(\nu\) be the even chain law of the whole group. For
\(G=H\oplus H\), put \(r_i=\dim_{\mathbb F_2}(2^{i-1}G/2^i G)\).
If \(P(n,r)\) is the nullity probability for a uniform alternating
binary matrix of size \(n\), then
\[
 c=\prod_{i\ge1}(1-2^{1-2i}),\qquad
 \nu(G)=\frac{c\,2^{-r_1(r_1-1)/2}}{\prod_{i=1}^{r_1}(1-2^{-i})}
                  \prod_{i\ge1}P(r_i,r_{i+1}).                      \tag{5}
\]
All other groups have mass zero. This is [the law (10)](HECKE_ST_PETERSBURG.md#the-group-and-the-rank)
conditional on the even branch. The support includes every such
\(G\), since a symplectic block and a zero block realize each
allowed drop.

**Theorem (Joint local limit for nonvanishing twists).**
We have \(\mathbb P(\mathcal N)\to1/2\) and, for \(m\in e+2\mathbb Z\),
\[
 \sup_{s,m}\sum_G\left|
 \frac{u\sigma}{4}\mathbb P_0(V=m+h(G),S=s,A\simeq G)
       -\varphi(x_m) f_\theta(y_k)\nu(G)\right|\longrightarrow0.      \tag{6}
\]
The supremum is taken separately for each row and runs over all
its parameters and all such \(m\). The sum runs over
doubled finite two-groups. In particular the following
pointwise joint limit holds uniformly in all three labels
\(v\in e+2\mathbb Z,\ s,\ G\).
\[
 \boxed{\displaystyle
 \frac{u\sigma}{4}\mathbb P_0(V=v,\lambda=d+s,A\simeq G)
       =\varphi(x_v) f_\theta(y_k)\nu(G)+o(1).}                      \tag{7}
\]
The two factors of two come from the two lattice steps. For fixed
\(G\) and bounded \(x_v,y_k\) this gives a relative asymptotic.
For example at 431, with \(s=2k\) and even \(v\) in these windows,
the proportion **among all twists** with \(V=v,\lambda=2+2k,A=0\)
is asymptotic to \(2c\,\varphi(x_v)f_\theta(y_k)/(t\sigma)\).

For a probability version, let \(Q_X\) be the law of \(aL+\sigma Z\),
\(Z\) standard normal, rounded to the nearest point of \(e+2\mathbb Z\).
Let \(F_X\) be the law of \(t(\log_2 t+Z_\theta)\) rounded to the
nearest even integer. Then
\[
 d_{\rm TV}\big(\mathcal L_0(V,S,A),Q_X\otimes F_X\otimes\nu\big)=o(1).
                                                                    \tag{8}
\]
Thus even for the unscaled variables the joint law approaches the
product of its marginals. Along \(\theta\to\theta_0\) the scaled
variables \((x_V,S/t-\log_2 t,A)\) converge to independent variables
of laws \(N(0,1),Z_{\theta_0},\nu\).

On **each** fibre in either row with \(|y_k|\le M\),
\[
 \begin{aligned}
 \mathbb P(\mathcal N\mid S=s)&=\tfrac12+o(1),\\
 d_{\rm TV}\big(\mathcal L_0(V,A\mid S=s),Q_X\otimes\nu\big)&=o(1),\\
 \frac{\sigma}{2}\mathbb P_0(V=v,A\simeq G\mid S=s)
     &=\varphi(x_v)\nu(G)+o(1).
 \end{aligned}                                                      \tag{9}
\]
The last line uses \(v\in e+2\mathbb Z\). All three assertions
are uniform. The last two also hold without
conditioning on \(S\). In particular one may take \(k\) nearest to
\(t(\log_2 t+y)/2\) for any fixed \(y\). This differs from holding
\(\lambda\) bounded. For instance [at 431 with \(\lambda=2\)](HECKE_FIXED_LAMBDA_SHA.md#the-local-contributions)
one always has \(A=0,\ T=V=0\).

**Corollary (Conditioning on rational rank zero).**
With the [low-corank Selmer converse, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at two, the conclusions (6)–(9) hold with \(\mathcal R\) replacing
\(\mathcal N\) in the conditioning and density statements. Keep
\(V=+\infty\) at a zero. The exceptional set
\(\mathcal R\setminus\mathcal N\) has probability \(o(1)\), also
conditionally on each fibre of (9). This gives no pointwise
equivalence of rational rank zero and nonvanishing. The theorem
on \(\mathcal N\) needs no corank-one converse.

## Proof of the lattice estimate

[Radziwiłł–Soundararajan, §5, Lemma 4](https://arxiv.org/pdf/1403.7067#page=12)
compute the two reciprocal prime sums for log Tamagawa factors,
including the \(S_3\) case. Their Proposition 7 concerns moments
of a real prime sum minus a truncated log Tamagawa sum. We need a
second Fourier variable for a lattice statistic with infinite-mean
limiting prime law.

Use the [coarse boxes and estimates through (15)](HECKE_ST_PETERSBURG_LOCAL.md#partition-into-products-of-prime-intervals).
We recall precisely what passes to the present problem. The box
fixes primes below \(R=\exp(\exp(L^{0.36}))\) and intervals and
residues modulo four of all moving primes. Their number is
\(n=L+O(L^{0.8})\), with at most \(O(L^{0.40})\) fixed primes.
Write \(\eta=\exp(-L^{1/3})\). Discarding boxes and replacing the
moving marks by independent copies of \((b,W)\) costs \(o(\eta)\)
in total variation, keeping the distribution of retained boxes
renormalized to mass one. Indeed the pair (15) there determines
\(b\) exactly. Its law is
\[
 \mathbb P(b=W=0)=1/3,\quad
 \mathbb P(b=1,W=2^j)=2^{-j}/2,\quad
 \mathbb P(b=2,W=2^j)=2^{-j}/6,\qquad j\ge1.                        \tag{10}
\]
The three-cycle, transposition and identity have fixed dimensions
\(0,1,2\). The division field is disjoint from the dyadic cyclotomic
fields, and either odd class modulo four allows the same proportion
at each level.

For negative \(D\) count \(|D|\equiv3\bmod4\) in place of
\(1\bmod4\). The [divisibility calculation (5)](HECKE_ST_PETERSBURG.md#divisibility-and-the-critical-range)
just uses the other odd residue for the cofactor, with the same
main term and floor error. The box exclusions bound counts of
multiples among **all** integers, at bounded cost for either family.
The interval estimates are already conditional on each prime's
residue modulo four. Thus (10) and the exception bound hold separately.
The same reasoning applies to the further exclusions used below.

### Low frequencies and the random number of primes

In (10), \(\mathbb E b=a\), \(\mathbb E b^2=7/6\) and
\(\operatorname{Var}b=17/36\). Fixing the number of moving primes
at \(L\) would give the wrong Gaussian variance. In the box mixture,
\[
                       (n-L)/\sqrt L\Longrightarrow N(0,1).
\]
Here is a moment proof. Count divisors \(p\le z=X^{1/L^{1/4}}\),
\(p\nmid2N\). For any fixed power \(r\), expanding the \(r\)-th
moment about the independent mean and using (5) cited above gives
the moment of the sum of independent Bernoulli variables of means
\(1/(p+1)\), up to \(O_{r,N}((z+L)^r X^{-1/2})\). Repetitions
use the product over distinct primes. The mean and variance are
\(L+O(\log L)\) by the prime reciprocal sum, and every fixed
higher cumulant is \(O_r(L)\) by expanding
\(\log(1+(e^w-1)/(p+1))\) at zero. Thus the normalized moments tend
to the Gaussian moments, which determine the law. There are at most
\(L^{1/4}\) larger prime factors. Removing the fixed primes on
retained boxes costs \(o(\sqrt L)\), and discarding the other boxes
does not affect weak convergence.

For fixed real \(\alpha,\beta\), the difference between the joint
characteristic function of one mark at
\((\alpha/\sigma,\beta/t)\) and the product of its marginals is
\[
 O_{\alpha,\beta}\big(\sigma^{-1}\mathbb E\min(1,W/t)\big)
                   =O_{\alpha,\beta}(\log t/(\sigma t)).
\]
Subtract one from both exponentials in the covariance and split
(10) at \(2^j=t\). Multiplying \(n\) factors still gives \(o(1)\).
The \(W\)-factor to the power \(n\) may be replaced by its power
\(\lfloor L\rfloor\) since the cost is \(O_\beta(L^{0.8}\log t/t)\).
The fixed primes contribute \(o_{\mathbb P}(t)\) to \(S\). Indeed
by [the reciprocal estimate (4)](HECKE_ST_PETERSBURG.md#reciprocal-prime-sums-with-a-moving-modulus)
and divisibility, their probability of any payoff above \(t\) is
\(O_E((L^{0.36}+\log t)/t)\), and their expected sum below or at
\(t\) is \(O_E((L^{0.36}+\log t)\log t)\).

The centered \(W\)-factor tends along \(\theta\to\theta_0\)
to the characteristic function \(\psi_{\theta_0}\) of \(Z_{\theta_0}\).
In its logarithm the quadratic remainder is \(O_\beta(L(\log t/t)^2)\).
Replacing \(\lfloor L\rfloor\) by \(L\) in the linear term leaves
\[
 t\sum_{j\ge1}2^{-j}(e^{i\beta 2^j/t}-1)-i\beta\log_2 t.
\]
Set \(r=j-\lfloor\log_2 t\rfloor\). Subtract the linear term inside
the parentheses for \(r\le0\), leaving drift \(-i\beta\log_2\theta\).
The summands are now \(O_\beta(2^{-|r|})\), giving exactly the
Poisson exponent in [the phase law (2)](HECKE_ST_PETERSBURG.md#the-limit-laws).
On the Gaussian side the conditional factor for \(x_T\) is
\[
 \exp\left(i\alpha a(n-L)/\sigma-
       \frac{\alpha^2 n}{2\sigma^2}\operatorname{Var}b\right)+o(1)
\]
uniformly, since \(b\le2\) and the fixed contribution is \(o(\sigma)\).
Averaging adds \(a^2\) to \(17/36\), yielding \(7/6\).
The joint characteristic function therefore tends to
\(e^{-\alpha^2/2}\psi_{\theta_0}(\beta)\).

### Two-dimensional inversion

For \(\chi(z,w)=\mathbb E e^{i(zb+wW)}\) we claim
\[
 |\chi(z,w)|\le \exp(-c_1(z^2+|w|)),\qquad
                  |z|\le\pi,\quad |w|\le\pi/2                       \tag{11}
\]
with \(c_1>0\). In \(1-|\chi|^2\) the pair \((1,2),(2,2)\)
contributes \(\gg z^2\). For \(w\ne0\) take the least \(j\ge1\)
with \(2^j|w|\ge1\), so \(2^j|w|\le\pi\) and \(2^{-j}\gg|w|\).
If \(|z|\le1/2\), the pair \((0,0),(1,2^j)\) contributes
\(\gg |w|\), as \(1-\cos(z+2^j w)\) is bounded away from zero.
For \(|z|>1/2\) the first bound suffices.

On the scaled inversion rectangle the empirical modulus is therefore
at most \(e^{-c_2(\alpha^2+|\beta|)}+o(\eta)\) by (10), uniformly,
for some \(c_2>0\). The area is \(O(t\sigma)\). Extend by zero
outside. The low-frequency limit, the exponential bound for
\(\psi_\theta\) from [the phase proof](HECKE_ST_PETERSBURG.md#why-the-phase-survives)
and compactness of \([1,2]\) give \(L^1\) difference \(o(1)\)
from \(e^{-\alpha^2/2}\psi_\theta(\beta)\), first on compact sets
and then on their complements. Inversion for steps \(1,2\) proves
(4) in the first row. Setting one frequency to zero and inverting
in the other coordinate gives, uniformly,
\[
 \sigma\mathbb P(T=m)=\varphi(x_m)+o(1),\qquad
 (t/2)\mathbb P(S=2k)=f_\theta(y_k)+o(1).                           \tag{12}
\]
Inside any retained box in the independent model (11) also gives
a bound \(O(1/(t\sigma))\) for a pair of totals and \(O(1/t)\)
for the second total alone.

### Translates by one large prime

We adapt the [deletion argument](HECKE_ST_PETERSBURG_LOCAL.md#a-single-large-contribution)
at the finer error scale. Put \(s_0=2k\) with \(|y_k|\le M\), so
\(0<s_0<B\) eventually. Mark one moving prime paying \(B\).
Its \(b\)-value is \(i=1,2\) with respective probabilities
\(\gamma_1=3/4,\gamma_2=1/4\) given this payoff. The remaining
\(n-1\) moving marks may be replaced by \(n\) in counting
\((T,S)=(m-i,s_0)\), at cost \(o(1/(t\sigma))\) in each box.
Indeed for the counts of each positive pair in (10), with total
count \(l\), the ratio of the two multinomial masses is
\((n-l)/(n/3)\). It is \(1+O(n^{-1/4})\) for
\(|l-2n/3|\le n^{3/4}\), the complement has exponentially small
mass in \(\sqrt n\) under either law, and the box bound applies.
There is at most one mark at the desired total. Multiplying by
\(2n/(3B)\) and averaging gives the marked contribution
\[
 \frac tB\sum_{i=1}^2\gamma_i\mathbb P(T=m-i,S=s_0)
                         +o(1/(B\sigma)).
\]
Here \(n/L\to1\) uniformly and the replacement by the arithmetic
measure is valid since \(B\sigma\eta\to0\).

A fixed prime paying \(B\) has probability
\(O_E((L^{0.36}+j+1)/B)\). This condition on the box gains another
factor \(O(1/t)\) from the sum constraint, giving \(o(1/(B\sigma))\).
If no prime pays \(B\), all payoffs are at most \(B/2\).
As in the deletion argument the ordered distinct-pair sum of their
products is at least \(B^2/2\). For payoffs truncated to zero above
\(B/2\) its expectation is \(O_E((jL+j^2)^2)\) by the reciprocal
bound and counting multiples. The probability is
\(O_E((jL+j^2)^2/B^2)=o(1/(B\sigma))\) since \(j=O(L^{1/3})\)
and \(B\ge L^4\). This proves the second row of (4), since
\(\varphi(x_{m-i})-\varphi(x_m)=o(1)\) uniformly. Omitting the
first total in the same argument uses the \(O(1/t)\) box bound
and gives \((B/2)\mathbb P(S=B+s_0)=f_\theta(y_k)+o(1)\).

## From prime sums to central values

Let \(\mathbf n=(n_i)\) be the successive Selmer dimensions in
[the local law](HECKE_ST_PETERSBURG_LOCAL.md#statements) and
\(\Pi_b\) the alternating chain of parity \(b\). The estimate we
need is, for every set \(U\) of pairs of totals,
\[
 \sum_{(m,s)\in U}\sum_{\mathbf r}
 \left|\mathbb P(T=m,S=s,\mathbf n=\mathbf r)-
  \mathbb P(T=m,S=s)\Pi_{(e+m)\bmod2}(\mathbf r)\right|
 \le\epsilon_X\mathbb P((T,S)\in U)+o(\eta),\quad\epsilon_X\to0.     \tag{13}
\]
This uses a step in the proof of the local theorem. Its final
fair-parity formula for the payoff counts alone would be incorrect
for \(T\).

Indeed the [refinement by Frobenius and dyadic residues](HECKE_ST_PETERSBURG_LOCAL.md#holding-the-payoffs-fixed-in-the-selmer-calculation)
already fixes \(b_p\) at every moving coordinate by restriction to
\(\mathbb Q(E[2])\). The fixed primes are specified individually.
Consequently \(U\) selects whole retained boxes, each with parity
given by (3). The [uniform first-layer moments](HECKE_ST_PETERSBURG_LOCAL.md#first-layer-moments-on-each-refined-box),
[uniqueness](HECKE_ST_PETERSBURG_LOCAL.md#determining-the-distribution)
and [higher-layer estimate](HECKE_ST_PETERSBURG_LOCAL.md#higher-layers)
give \(\Pi_b\) with summed absolute error \(o(1)\) on **each**
retained refined box of parity \(b\). No extra prime restrictions
or quantitative moment inversion enter. For the negative family the
[grid construction](HECKE_ST_PETERSBURG_LOCAL.md#passing-to-a-grid)
chooses the starting character by matching a negative member.
The infinity and dyadic restrictions are fixed at that member,
and the signed odd squarefree parameter is again unique. The
module conditions there hold for every set of local twists. The
character estimates involve the same prime sets, the local conditions
still have bounded codimension and the class counts used for the
further exclusions have the bounds above for either sign.
Summing the within-box errors and restoring \(o(\eta)\) discarded
mass proves (13), without the parity averaging in (16) of that note.

On even parity the limiting path reaches zero almost surely. On
odd parity it never does. Project paths reaching zero to the group
given by the successive differences \(n_i-n_{i+1}\) as multiplicities
of \(\mathbb Z/2^i\), discarding other paths. By (2) and Kummer the
resulting subprobability measure counts exactly \(\mathcal N,A\).
Thus (13) holds for these masses with
\(1_{m\equiv e\bmod2}\nu(G)\) in place of the path law.

The two parities of \(T\) have probabilities \(1/2+o(1)\), by
(12) and Gaussian Riemann sums, controlling tails by total mass.
The same is true conditional on \(S=s\) in (9). Indeed
\((u/2)\mathbb P(S=s)=f_\theta(y_k)+o(1)\), bounded below uniformly
by [strict positivity on compact sets](HECKE_ST_PETERSBURG_LOCAL.md#fourier-inversion).
Divide (4) by this estimate and sum first over \(|x_m|\le K\)
on each parity, then let \(K\to\infty\). The two limiting masses
exhaust one. Applying (13) to the whole space or to the fibre
now gives both nonvanishing densities. Applied to a singleton,
(13) costs \(o(1/(u\sigma))\) by (4) and \(u\sigma\eta=o(1)\).
Dividing by \(\mathbb P(\mathcal N)\) proves (6).

To see (7), take \(m=v-h(G)\). In the main term we can replace
\(x_{v-h(G)}\) by \(x_v\) uniformly after multiplication by \(\nu(G)\).
For bounded \(h(G)\) use uniform continuity, and for larger \(h(G)\)
use the arbitrarily small tail of the fixed law \(\nu\). The phase
densities are uniformly bounded by Fourier inversion. Division by
the conditional fibre mass proves the pointwise part of (9).
Applying (13) to \(\{m\}\times\mathbb Z\) and using the first
formula of (12) proves its version without \(S\).

For (8), first use (6) for \((T,S,A)\) under \(\mathbb P_0\).
On \(|x_m|,|y_k|\le K\) the number of lattice pairs is
\(O_K(\sigma t)\). The summed absolute error therefore tends to
zero. Integrating the two densities over the rounding cells gives
the same estimate by uniform continuity on compacts. Outside the
rectangle the product law has uniformly small mass as \(K\to\infty\)
by tightness of the phase laws, hence so does the actual law by
normalization. The identical argument in one coordinate, using
(6) divided by the conditional fibre mass, gives the total variation
assertion for \((T,A)\) on each fibre of (9). The same holds after
forgetting \(S\) in (8).

Finally push forward by \(T\mapsto T+h(A)\). The change in the
product law is bounded by
\[
 \sum_G\nu(G)\, d_{\rm TV}(Q_X+h(G),Q_X)=o(1).
\]
For each even shift, rounding commutes with translation, and the
unrounded normals have total variation distance tending to zero.
Use dominated convergence. This proves (8)–(9) including (1).
Replacing each reference marginal by the actual marginal costs
\(o(1)\) by contraction. Prescribing a fixed group is legitimate
since every doubled group has positive mass.

For the rational rank assertion, use the stated preprint at \(p=2\)
for \(E_D/\mathbb Q\) with the full Kummer conditions. Selmer corank
one gives rational rank one. Thus \(\mathcal R\setminus\mathcal N\)
requires a path of eventual value at least two. Both limiting chains
give this event mass zero, so (13) makes its probability \(o(1)\)
globally and after division by any of the fibre masses in (9).
For total variation this suffices. For local estimates with finite
\(V\), the numerator is **unchanged** and the ratio of denominators
tends uniformly to one. No rate for the exceptional rank-zero
mass at \(+\infty\) on the Gaussian lattice scale is used.

## The exact excess over the Tamagawa sum

**Corollary (Distribution of the excess).**
For \(j\ge0\), on nonvanishing twists,
\[
 \mathbb P_0(V-T=2j)\ \longrightarrow q_j=\frac{c\,2^{-j}}{\prod_{i=1}^{j}(1-4^{-i})}.                   \tag{14}
\]
Convergence is in total variation, also on the fibres of (9) and
even when further fixing \(T=m\equiv e\bmod2\) with bounded \(x_m\).
In (7) and the last line of (9) one can replace \(A\simeq G\) by
\(V-T=2j\) and \(\nu(G)\) by \(q_j\), uniformly in \(j\).
In particular the probability of equality \(V=T\) tends to \(c\).

For the calculation compare [Bhargava–Kane–Lenstra–Poonen–Rains,
Theorem 3.9](https://arxiv.org/pdf/1304.3971#page=9) on Haar
alternating cokernels. Here is a direct derivation from the chain.
Take a Haar alternating matrix over \(\mathbb Z_2\) of size \(2n\).
Conditional on its reduction, split off a nonsingular block modulo
two by a lifted basis change. Given this block and the cross block,
the remaining Schur complement is uniform alternating divisible by
two, since subtraction is by a fixed alternating matrix and its
reduction is zero. Dividing by two gives a fresh Haar alternating
matrix of size the previous nullity. Thus the successive nullities
count the elementary divisors divisible by \(2^i\), starting with
the nullity modulo two. Their sum is the valuation of the determinant
almost surely. As \(n\to\infty\) the initial law tends in total
variation to the even initial law in (5) by the alternating matrix
count in P11.1. The transition kernel is unchanged, so the entire
path converges in total variation.

Alternatively, let \(J\) be the minimum valuation among the \(2n-1\)
upper entries of the first row. Then \(\Pr(J\ge l)=2^{-(2n-1)l}\).
Using a basis change in the other coordinates depending only on
that row, put it in the form \((0,2^J,0,\ldots,0)\). The remaining
principal block is still Haar alternating. Expansion along the
first row and column gives \(2^{2J}\) times a fresh determinant of
size \(2n-2\). This proves almost sure nonsingularity by induction,
and yields the generating function of half the limiting valuation,
for \(|z|<1\),
\[
 Q(z)=\prod_{i\ge1}\frac{1-2^{1-2i}}{1-2^{1-2i}z}.
\]
Now \((1-z/2)Q(z)=Q(z/4)\) and \(Q(0)=c\), proving (14).
Apply (8)–(9), or divide (6) by its sum on the given central
pair to obtain the conditional laws. For the uniform statement,
sum (6) only over \(h(G)=2j\) with \(m=v-2j\), then remove the
shift against the mass \(q_j\) as in (7).

## Summation at a common valuation

**Theorem (Local valuation after forgetting the group).**
On the fibres of (9), uniformly for all finite \(v\equiv e\bmod2\),
\[
 \lim_{J\to\infty}\limsup_{X\to\infty}
 \sup_{s,v}\sigma\,\mathbb P_0(V=v,\ h(A)>2J\mid S=s)=0.              \tag{15}
\]
In fact for every fixed \(D_*>0\), uniformly for \(m\in\mathbb Z\)
and \(H\ge0\),
\[
 \sigma\,\mathbb P_0(T=m,\ h(A)\ge H\mid S=s)
       \ll_{E,M,D_*} 2^{-H/2}+L^{-D_*}.                             \tag{16}
\]
Thus on \(0\le H\le L^C\) for any fixed \(C>0\) one has the
summable bound \(\ll_{E,M,C}(1+H)^{-2}\).
For this take \(D_*>2C\). The additive error gives no such
assertion for unrestricted \(H\). The conclusion at a common valuation is
\[
 \begin{aligned}
 \sup_{s,v}\sum_G\left|
 \frac{\sigma}{2}\mathbb P_0(V=v,A\simeq G\mid S=s)
             -\varphi(x_v)\nu(G)\right|&=o(1),\\
 \frac{\sigma}{2}\mathbb P_0(V=v\mid S=s)&=\varphi(x_v)+o(1).
 \end{aligned}                                                       \tag{17}
\]
Equations (15)–(17) also hold without prescribing \(S\).
In (7) the absolute errors can likewise be summed over \(G\)
uniformly in both rows, including all \(k\) in the first.
For bounded \(x_v\), (17) gives a relative Gaussian equivalent
and convergence in total variation of the group law given \(v,s\)
to \(\nu\). The finite-valuation conclusions carry over to rational
rank zero under the hypothesis of the rank corollary.

The issue is that (6) sums at a common \(T\). Even in the rounded
product model one could redirect a fraction \(1/\sigma\) at each
\(T\le v-2\) into groups of order \(2^{v-T}\), keeping \(T\)
fixed, for \(v\) nearest the centre on the allowed lattice. This
preserves the \(o(1)\) error at the scale of (6) but creates a
spike at \(V=v\). We keep the actual first rank and approximate
only the subsequent transitions. The depth needed is a constant
times \(\log L\). In [Smith I, Theorem 6.2, (6.2)](https://arxiv.org/pdf/2207.05674v2#page=42)
even a path staying at two would require the square of the depth
to be \(O(\log L)\).

We use the [differencing argument for the degree transition](HECKE_LAMBDA_TRANSITION.md#differencing-the-first-j-1-positions)
one more time, including at the first pairing. This leaves an
obstruction to lifting **binary** classes through a quadratic
induction. Two split primes read this obstruction through a
bilinear symbol. Its field only needs the small pairs used for
differencing. In particular there is no requirement that the
last test prime dominate the remaining support in size.

### A quantitative estimate on the boxes

Write \(U=E[2]\), \(K=\mathbb Q(U)\), and \(R_a=\exp(\exp(L^a))\).
Use the refined boxes of (13), with the fixed set of places
\(V_0\) and the elementary two-extension of \(K\) denoted by \(A_0=K(V_0)\) as in
[the box construction](HECKE_ST_PETERSBURG_LOCAL.md#partition-into-products-of-prime-intervals).
Require in addition at least
\(L^{0.55}\) moving three-cycle positions with intervals in
\([R_{0.54},R_{0.60}]\). The same [divisor moment estimate](HECKE_ST_PETERSBURG_LOCAL.md#partition-into-products-of-prime-intervals)
on \([R_{0.55},R_{0.59}]\), with mean asymptotic to \(L^{0.59}/3\),
costs \(o(\eta)\) globally. Call these positions early. Use as
late positions the at least \(L^{0.9}\) identity positions above
\(R_{0.80}\) already required there. Keep the algebraic prime
lifts of the [grid measure](HECKE_ST_PETERSBURG_LOCAL.md#passing-to-a-grid).
Write \(\mathbb P_{\mathcal B}\) for the product probability on
a retained box.

**Lemma (Growing depth on a refined box).**
Fix \(C,D_*>0\). Uniformly over these boxes the law of the first
\(1+\lfloor C\log L\rfloor\) dimensions differs in total variation
by \(O_{E,C,D_*}(L^{-D_*})\) from the chain started at the
**observed distribution** of \(n_1\) on the box with transitions
\(P\) of (5). Moreover \(\mathbb E_{\mathcal B}2^{n_1}\ll_E1\).

First we ensure enough late inertia projections. Put
\(a_*=\lceil c_*\sqrt{\log L}\rceil\), with \(c_*\) sufficiently
large in terms of \(D_*\). For \(1\le a\le a_*\) the
[first-layer argument](HECKE_ST_PETERSBURG_LOCAL.md#first-layer-moments-on-each-refined-box)
gives
\[
 \mathbb E_{\mathcal B}J_a(n_1)=2^{a(a+1)/2}+O_E(e^{-c_0 L})
\]
with \(c_0>0\), where \(J_a(n)=\prod_{i=0}^{a-1}(2^n-2^i)\).
Indeed in [Smith II, Assumption 7.6 and Proposition 7.7](https://arxiv.org/pdf/2207.05143v2#page=39)
the constant depends only on the fixed starting tuple, the corank
is \(2a\), and the error is bounded by
\(\exp(-c_E L+O_E(a^2))+\exp(O_E(aL))O_E(e^{-L^5})\).
The two character maxima in (19) of the linked proof have the
same bounds for these copies. Each witnessing pair still uses
a single nontrivial character of the same symbol, with arbitrary
separate sign weights, or a single nontrivial character of the
small-prime symbols. There is no sum over tuples in those maxima.
The full ramification criterion and absence of cancellable maps
there hold for every \(a\).

For the subset estimate, before the local conditions at \(V_0\)
the late images of an ordered tuple are independent uniform in
\(U^a\). The probability that some value occurs fewer than twice
is \(\le 4^a\exp(-cL^{0.9}4^{-a})\) by the binomial bound.
The local equations cost at most \(2^{O_E(a)}\) by taking copies.
The complementary event implies full ramification, so the bad
fraction among full parameters is \(\ll\exp(-L^{0.8})\).
The same proposition applied to this subset bounds the expected
number of bad independent tuples by \(O_E(\exp(-L^{0.7}))\).
Also \(J_{a_*}(a_*)\gg 2^{a_*^2}\), giving
\(\mathbb P_{\mathcal B}(n_1\ge a_*)\ll 2^{-a_*(a_*-1)/2}\).
Thus outside \(O_{E,D_*}(L^{-D_*})\) every linear map of the
first space into \(U\) occurs at least twice as a late inertia
projection. Apply the subset bound to bases of each possible
positive dimension below \(a_*\). The moment with \(a=1\)
gives the claimed exponential moment.

### Coordinates during differencing

Let \(F_i\) be the successive spaces of dimensions \(n_i\) and
\(B_i\) their [alternating lifting pairings](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex),
with \(F_{i+1}=\operatorname{rad}B_i\). For \(1\le j\le C\log L\)
take a specified good first space in the coordinates below, a
history \(B_1,\ldots,B_{j-1}\), and a nonzero test
\(t_0\in\bigwedge^2 F_j\). Extend the sign of \(B_j(t_0)\)
by zero off these specifications. We show its mean is
\(O(\exp(-\exp(L^{0.5})))\). We always bound sums normalized by
the original prime set sizes, without dividing by the probability
of any specification.

Choose distinct late positions \(p,q\) with inertia maps
\(x\mapsto\alpha(x)u,\ x\mapsto\beta(x)w\) on \(F_1\), where
\((\alpha\wedge\beta)(t_0)=1\) and \(e_U(u,w)=1\) for the binary
Weil pairing \(e_U\). Such functionals exist by reading a nonzero
wedge coefficient in a basis of \(F_j\) and extending to \(F_1\).
Here and below \(p,q\) also denote the primes in those positions. Take \(j\) distinct early positions,
freeze every other position and keep \(p,q\) variable until the end.
Partition by each early prime's square class at two, infinity,
the primes of \(N\) and every prime with positive contribution
to \(T\), including \(p,q\). At the latter two this
just specifies individual Legendre symbols. These labels
have \(O_E(jL)\) bits. A label indicator stays inside the sum.
Duplicating one early variable by Cauchy–Schwarz therefore produces
two primes \(r_i,r'_i\) with \(r_i r'_i\) locally square at all
these places, on the contributing set.

After \(d\) duplications off the diagonals take
\(K_J=\mathbb Q(\sqrt{r_i r'_i}:i\in J)\) for \(J\subseteq[d]\).
The varieties used are restrictions of scalars from these fields
of the twists obtained by choosing one prime from each duplicated
pair. Their binary modules are
\[
 W_J=U[\operatorname{Gal}(K_J/\mathbb Q)],\qquad \pi_J:W_J\to U
                  \quad\text{(coordinate sum)} .
\]
The action combines the residual action and translations, and the
pairing is the orthogonal sum on the coordinates. The fields of
the pairs are independent of one another and of \(K\) by disjoint
new ramification. The augmentation filtration refines to factors
\(U\). Thus there is no rational two-torsion and at every three-cycle
prime local \(H^1\) is zero, even at duplicated primes, by the
vanishing for \(U\) and exactness. The sum of the origin divisors
gives the alternating lifting rule. For fixed \(p,q\) the first
spaces are independent of the remaining early variables on their
labels. At the comparison places the twists are fixed locally, at
three-cycle primes the local groups vanish, and elsewhere we use
unramified conditions. The coordinate sums map first spaces to
the initial first space, by split local conditions at comparison
places and the unramified condition elsewhere.

Here are common finite coordinates, so partitions made before
the last average are unambiguous. Normalize cocycles to vanish at
one fixed Galois element over a three-cycle. Subtracting a unique
coboundary does this on every \(W_J\) by the filtration. Record
inertia at the positive positions (one tame generator per chosen
place) and values on a fixed finite set of Galois elements separating
all \(U\)-cocycles unramified outside \(2N,\infty\). Such a set
exists by finiteness of the bounded-ramification cohomology, or
by restriction to \(K\) and finiteness of the corresponding square
classes. These coordinates are injective. For a cocycle with zero
records, project to a quotient \(U\) of the filtration. At each
three-cycle prime the projection is locally a coboundary and hence
unramified. It is unramified also at all other good odd primes
by the inertia records and good reduction away from the support.
Thus it is zero. Repeat in the kernel, using local vanishing for
each filtration submodule. The coordinates commute with the sums
of copies. In particular all recorded subspaces, maps, histories
and characters use \(L^{O_C(1)}\) bits, since there are at most
\(3^d\) varieties, each module has dimension at most \(2^{d+1}\)
and there are \(O_E(L)\) positions. At each stage we can partition
by the new binary spaces in these coordinates.

### Reducing a test to binary lifts

At depth \(d\) the signed test on the current tuple of forms at
height \(b=j-d\) has wedges \(t_i\) on the current spaces, with
\[
               \sum_{i:J_i=[d]}(\wedge^2\pi_{J_i})t_i=t_0.          \tag{18}
\]
This holds initially. If \(r\) is the next early variable and \(z\)
denotes all the others, Cauchy–Schwarz gives for the signed test \(f\)
\[
 \left|\mathbb E_{z,r} f(z,r)\right|^2
   \le \mathbb E_{r,r'}\left|\mathbb E_z f(z,r) f(z,r')\right|.
\]
All indicators are inside \(f\). The diagonal over the same rational prime costs
\(O(\exp(-\tfrac12\exp(L^{0.54})))\) by (18) of the refined-box
proof and bounded lift multiplicities.

For \(b\ge2\) include for each old variety the two separate twists
and the restriction of one over the new quadratic field. Use the
[orthogonal lift identity (*)](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Explicitly, on inputs surviving on both twists the sum of their
height-\(b\) pairings is the height-\((b-1)\) pairing of the
restriction on lifts orthogonal to the kernel of the new sum map
on its \((b-1)\)-st space. The sum-and-difference isogeny \(\phi\)
has \(\phi^\dagger\phi=2\). For matched \(2^b\)-Selmer lifts \(z\),
\(\phi z\) is killed by \(2^{b-1}\), since \(\phi\) kills the
residual diagonal. Then \(2^{b-2}\phi z\) gives the required lift
by naturality and \(\phi^\dagger=(\pi,\pi)\) on binary classes,
where \(\pi\) sums the new pair. Indeed testing against a kernel
element pairs \(z\) with its zero adjoint image. For matched lifts
\(z,z'\) the value is
\(2^{b-2}\langle\phi z,\phi z'\rangle_{\rm CT}
=2^{b-1}\langle z,z'\rangle_{\rm CT}\) on their images in \(\Sha\).
Orthogonal choices differ by a
kernel element pairing trivially with the other lift.

Partition by the enlarged first spaces and histories through
\(b-2\). The product, including both earlier history indicators,
is a function of the \((b-1)\)-st forms, extended by zero on
failed tests or missing orthogonal lifts. Translate every form
using all \(d+1\) pairs by the pullback of the same alternating
form \(\gamma\) on \(F_1\) along the total sum map. This fixes the
separate twist tests and all tests against the kernel. The sign
is multiplied by \((-1)^{\gamma(t_0)}\) by (18). Hence in the
finite Fourier expansion **every** character with nonzero
coefficient satisfies (18) at the next depth, by testing all
\(\gamma\). The coefficients have modulus at most one. Only
binary space and prime labels persist outside the new signed
history tests. In particular no unspecified dependence on higher
forms remains after the next duplication.

When \(b=1\) duplicate once more. There are now \(j\) fixed
pairs and only \(p,q\) vary. No lower history is left. For each
term with \(J\subseteq[j-1]\), the sum of the two first pairings
on its common classes is the Cassels–Tate pairing for
\[
 0\longrightarrow W_J\xrightarrow{\mathrm{diag}} W_{J\cup\{j\}}
                   \xrightarrow{\pi}W_J\longrightarrow0.            \tag{19}
\]
This is [Morgan–Smith, Field change, §8.2, (8.2)–(8.4) and the equality following (8.4)](https://arxiv.org/pdf/2206.13403#page=35)
applied to the old restriction of scalars and the last quadratic
twist, with the product polarisation. The endpoint local conditions
agree by the labels, vanishing and good reduction above. The middle
one is Kummer on the restriction. We have specified binary spaces
only for subsets omitting the last index. We impose **no** condition
on the middle Selmer space of (19).

### The last two primes

Set \(F=K K_{[j]}\), with group \(\Gamma=S_3\times C_2^j\).
Both \(p,q\) split completely in \(F\) on the contributing set.
After fixing the duplicated primes their label requirements at
\(p,q\) are separate conditions on those two primes. Enlarge the
fixed \(V_0\) by all frozen primes and the pairs, and unpack
\((F/\mathbb Q,\Sigma,2)\) by [Smith I, Proposition 3.12](https://arxiv.org/pdf/2207.05674v2#page=16),
calling the resulting set \(\Sigma\). Auxiliary places can avoid
both finite prime sets by Chebotarev in the construction (also
for primes representing ideal classes). Fix a ramification
section \(B_{\ell,W}\) as in I, Definition 3.10, natural in the
binary \(\Gamma\)-module \(W\).

We describe the information depending on the two primes together.
For any module used here, every global class unramified outside
\(\Sigma,p,q\) is uniquely
\[
             x=x_0+B_{p,W}(x_p)+B_{q,W}(x_q),                       \tag{20}
\]
where \(x_0\) is unramified outside \(\Sigma\) and \(x_p,x_q\)
are the inertia values. This follows by subtraction since both
primes split. Partition the two sets **separately** by their
Smith classes and the following finite data.

* Record the restrictions of the sections at \(\Sigma\), their
  normalized cocycle records at the fixed tests, and their own
  local values at the indexing prime. Record the evaluations of
  a basis of the fixed \(x_0\)-space at that prime.
* Record square classes at the fixed comparison places and the
  Kummer conditions at the indexing prime for either possible
  unit square class of the other prime. At \(p,q\) use the
  common local coordinates of inertia and a chosen lift of
  Frobenius, since the modules are trivial locally.
  Record also the difference between the rational quadratic
  class of the indexing prime and its section for the trivial
  binary module. This difference is supported on \(\Sigma\).

Data for linear maps are needed only on bases. In (20) the
records at the other moving position for a section have zero
inertia. The only missing local data are the two cross Frobenius
evaluations, including those for the trivial module to read
\((p/q),(q/p)\). Write \(z_g\) for the binary symbol entries
indexed so that the contribution from \(p\) at \(q\) is
\[
                         \sum_{g\in\Gamma} z_g\, g x_p .            \tag{21}
\]
Indeed both decomposition groups in \(F\) are trivial. Apply
[Smith I, Propositions 3.16–17 and 3.22, (3.4)](https://arxiv.org/pdf/2207.05674v2#page=20).
There is one free bit per group element in the uniform symbol
model. In the reverse direction a change of \(z_g\) acts by
\(g^{-1}\), by reciprocity with the classes fixed. Explicitly
for the approximate generators \(a_p,a_q\) in \(F\), the two
bits compare \(g a_p\) at the prime above \(q\) and
\(g^{-1}a_q\) at the prime above \(p\). Apply Hilbert reciprocity
to \(g a_p,a_q\). The other symbols away from \(\Sigma\) are
trivial by even valuations, and the symbols at \(\Sigma\)
are fixed by I, Notation 3.8. Thus all earlier binary space
records can be computed from the separate data and the symbol
on modules omitting \(j\). This includes the spaces at intermediate
stages, since the still unduplicated early primes there can be
taken at their eventual choices. Their labels give the same
local conditions. The fixed tests in (20) are additive under
our unique normalization.

Change the symbol by toggling precisely
\[
                    z_{(1,\delta)},\qquad \delta\in C_2^j .          \tag{22}
\]
The change in either direction is the norm
\(\sum_\delta\delta\). It vanishes on all proper subsets of
indices by even multiplicity, including the trivial module.
Consequently the labels, both unit square classes and **all**
the binary specifications made so far are preserved. On the full
module the norm gives the constant vector of the total sum.

To compute how (19) changes we need an unrestricted global
cohomology lift of \(x\) on the right, with its dependence on the
two primes explicit. Lift \(x_p,x_q\) arbitrarily as vectors in
the middle module and use the corresponding sections. By
naturality it remains to lift \(x_0\). Its connecting obstruction
is locally zero. Indeed \(x\) has allowed local lifts by (19)
and we have subtracted global lifts of its two sections.
The kernel of localization in \(H^2(\mathbb Q,W_J)\) is zero by
[Poitou–Tate duality, Morgan–Smith (3.6)](https://arxiv.org/pdf/2103.08530v3#page=13).
For the dual module, everywhere locally trivial classes restrict
to homomorphisms on \(G_F\) vanishing by Chebotarev, and
\(H^1(\Gamma,W_J^\vee)=0\) by the normal subgroup of order three
with zero invariants and odd order. Thus \(x_0\) lifts globally.
Remove any ramification outside \(\Sigma\) by subtracting sections
of the kernel module, since the inertia values there lie in that
kernel. Choose these lifts once on a basis of the liftable
\(x_0\)-subspace and use their local evaluations as further
separate data. Equivalently they belong to the fixed space for
the middle module already recorded.

Use the [global cocycle lift formula, Morgan–Smith, Definition 3.2 and proof of Proposition 3.5](https://arxiv.org/pdf/2103.08530v3#page=14).
Pair the difference between this lift and allowed local lifts
with the second input \(y\) by local Tate duality and sum the
invariants. There is no global primitive term since the lift is
a cocycle. Only \(\Sigma,p,q\) matter by unramifiedness.
At \(\Sigma\) the local data are fixed. In particular at the
fixed bad and support places the local twist is determined by the
separate square classes. At auxiliary good places the condition
is unramified. The local discrepancy pairing only needs the
cohomology classes. Any ambiguity in a preimage from the kernel
module lies in the diagonal preimage of the middle condition,
which is orthogonal to \(y\). At \(p,q\) the endpoint classes and
the allowed conditions stay fixed, so use identical local lifts
in the split sequence. For \(J\ne[j-1]\) even the
middle module is unchanged under (22). For \(J=[j-1]\) the
global lift at \(q\) changes by an unramified class, with
Frobenius value the constant vector of \(\pi_J x_p\), embedded
diagonally. This is independent of the chosen vector lift.
The same holds at \(p\) with the roles reversed. Pairing an
unramified class with \(y\) reads its Frobenius value against
inertia, by the odd-prime Hilbert symbol. Summing the orthogonal
copies, the change in the bit is exactly
\[
       e_U(\pi_J x_p,\pi_J y_q)+e_U(\pi_J x_q,\pi_J y_p).
\]
Thus on the full-index terms it is the pullback of
\(\alpha\wedge\beta\) and the combined bit changes by one by
(18). For \(j=1\) this toggles the two bits over the residual
identity. The old binary evaluations are fixed and a single
pair of complementary inertia values contributes one.

More precisely, for fixed separate data the summand is constant
at each realized symbol, and opposite at the toggled symbol
whenever both are realized. For the first assertion use the same
calculation with zero change in (21). On each two-element orbit
extend the summand to be odd under (22), using zero on orbits
without realizations. This pairs opposite signs **in the uniform
symbol sum**, without requiring an arithmetic involution of primes.

### Uniform errors

Here are the sizes needed to justify that replacement. We have
\(n=[F:\mathbb Q]=6\cdot2^j=L^{O_C(1)}\) and
\[
       \log|\Delta_F|+|\Sigma|\le \exp(L^{0.62})
\]
eventually. Indeed the only new ramification in \(F\) is at
the early pairs and possibly two. The discriminant bound follows
also by multiplying the discriminant bounds for the quadratic
fields in the compositum, with degree factors. Unpacking costs
at most \(n+\log_2|\mathrm{Cl}_F|\) places, using the class
number bound before I, (5.6). Even very large frozen primes
enter \(\Sigma\) only by their **number**.

The logarithm of \([F(\Sigma):\mathbb Q]\) for the elementary
two-extension in Smith's notation is \(\le\exp(L^{0.63})\)
by I, (5.6). Each fixed class space in (20) factors through this
group by restriction to \(G_F\). Its binary dimension is at most
the dimension of the module times the log to base two of the
group order, by evaluating cocycles on generators. Local \(H^1\)
dimensions are \(O(\dim W)\) by the local Euler characteristic
formula over \(\mathbb Q_v\) and duality (at infinity use the
cyclic group directly). Consequently even recording the indicated
matrices, subspaces and evaluations for all modules costs at most
\(\exp(L^{0.65})\) bits. One may record all fixed-space restriction
matrices as well. This larger partition occurs only **after**
all early primes have been duplicated.

Apply [Smith I, Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=35)
on each pair of subsets. No two chosen lifts are over the same
place of \(F(\Sigma)\), which contains \(A_0=K(V_0)\), and the
intervals are disjoint. The theorem has exponent \(1/(3n+2)\)
and prefactor with logarithm
\(O(n(|\Sigma|+\log\log(2|\Delta_F|))+\log|\Delta_F|)\).
For upper endpoints \(Y_p,Y_q\) the original set sizes are
\(\ge Y_i\exp(-O_E(L^2))\) by the box estimate. Hence even
after summing over the separate data and all \(2^n\) symbols
the normalized absolute error is at most
\[
       \exp\left(\exp(L^{0.67})-
                  \frac{\exp(L^{0.80})}{3n+2}\right)
              \le \exp(-\exp(L^{0.75})).
\]
Here the unnormalized bound uses increasing powers of the
endpoints, so it applies even to very small subsets. The uniform
term vanishes by (22).

At every preceding step, the number of partitions and Fourier
terms is at most \(\exp(L^{O_C(1)})\). Taking at most \(j\)
square roots divides the negative exponents from this last
estimate and the early diagonals by at most \(2^j=L^{O_C(1)}\).
All products of the preceding losses have logarithm polynomial
in \(L\). This proves the claimed sign estimate. Fourier inversion
on each history now replaces the next form by a fresh uniform
alternating form in summed absolute error. Indeed each atom error
against the **actual** history mass times the uniform probability
is bounded by the maximum nontrivial sign error. The number of
atoms, histories and first spaces still costs only
\(\exp(L^{O_C(1)})\). Summing step errors by contraction and
restoring the exceptional first spaces proves the lemma.

### The cutoff and the diagonal

On an even box start the model chain at the actual first
dimension \(r\). The sum of the later dimensions has the law
of the determinant valuation of a Haar alternating matrix of
size \(r\), by the proof of (14). Its tail at \(l\ge0\) is
\(\ll 2^{-l/2}\) uniformly in even \(r\), including zero.
Indeed half the valuation is a sum of the first \(r/2\)
independent geometric variables in the product formula for \(Q\),
dominated by the infinite sum of law (14). Including \(r\)
itself gives tail \(\ll 2^{r/2}2^{-H/2}\) at \(H\), so the box
average is \(\ll_E 2^{-H/2}\). Survival through \(j+1\)
dimensions requires each of them to be at least two and thus
costs \(O_E(2^{-j})\). Take \(j=\lfloor C\log L\rfloor\)
with \(C\log 2>D_*\). In the actual family the event in (23)
is contained in the union of two prefix events. Either the last
dimension is positive, or it is zero and the sum of the recorded
dimensions is at least \(H\). Indeed on absorption that sum is
exactly \(h(A)\). The lemma and the two model bounds give
\[
 \mathbb P_{\mathcal B}(\mathcal N,\ h(A)\ge H)
        \ll_{E,D_*}2^{-H/2}+L^{-D_*}.                               \tag{23}
\]
On odd boxes the left side vanishes. No rate of convergence to
the initial law (5) has been used.

Sum (23) on boxes of prescribed \(m,s\). By (4) their total
mass is \(O(1/(u\sigma))\), and the omitted \(o(\eta)\) is
negligible after multiplication by \(u\sigma L^{D_*}\).
This gives (16) by the lower bound on
\(\mathbb P(\mathcal N,S=s)\) in (9), (12) and its translate.
Without \(S\) use the first estimate in (12).

For fixed \(v,s\) sum over \(h=2i>2J\) up to
\(H_0=2\lceil 2\log_2 L\rceil\), using (23) at \(m=v-2i\).
After scaling by \(u\sigma\) the cost is
\(\ll 2^{-J}+O(L^{-2}\log L)+o(1)\), taking \(D_*=2\).
Above \(H_0\) use (23) just once over **all** boxes with
\(S=s\), of total mass \(O(1/u)\). The scaled cost is
\(O(\sigma L^{-2})+o(1)\). These estimates also work without
\(S\), omitting \(u\). This proves (15), including uniformity
in \(v\) without a Gaussian window. The model tail costs
\(O(2^{-J})\) by (14). Bounded orders give only finitely many
groups, so (7) and (9) now give all the asserted summed errors
and (17). For the converse on a central window, subtracting
the bounded-order sums from the scalar equivalent gives (15).
At finite \(v\) the change to rational rank zero uses the same
denominator argument as before.

## Evidence

This is a written argument using the internal ordinary comparison
and the uniform refined-box proof. The growing-depth estimate uses
the binary comparison (19) and the bilinear average (21)–(22).
The main points for review are preservation of earlier binary
spaces under (22), the choice of global lifts and the uniform
losses in the two different partitions. The six finite inputs can be
replayed from the repository root with Python 3.12.3 and PARI/GP
2.15.4.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
~~~

The internal replay passed all six comparisons, including the 431
symbol bits \(0101\) and degree two. It checks the finite inputs
only. No independent review, formal verification or priority claim
is made.
