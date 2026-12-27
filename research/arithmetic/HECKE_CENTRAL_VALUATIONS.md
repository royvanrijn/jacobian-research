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
The valuation is **even**. The result also holds conditional on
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

## What summation over the group would require

**Open question (Local valuation after forgetting the group).**
On every central \(\lambda\)-fibre, can one sum the absolute errors
in the last line of (9) over all \(G\) **at the same** \(v\), still
uniformly for \(|x_v|\le M\)? This would in particular give the
pointwise Gaussian equivalent for the valuation alone there.

The precise missing estimate is
\[
 \lim_{J\to\infty}\limsup_{X\to\infty}
 \sup_{\substack{|y_k|,|x_v|\le M\\v\equiv e\bmod2}}
 \sigma\,\mathbb P_0(V=v,\ h(A)>2J\mid S=2k)=0.                     \tag{15}
\]
Indeed, bounded orders give finitely many groups, so (9) proves
sufficiency. Conversely even the scalar local equivalent would
give (15) by subtracting the finite sums and using (14).
The grouped estimate (6) sums at a common \(T\). At a common
\(V\) the contributing \(T=v-h(G)\) vary with \(G\). Qualitative
total variation convergence alone cannot supply (15). For example
in the rounded product model for \((T,A)\) one could redirect mass
\(1/\sigma\) from \(T\le v-2\) into groups of order \(2^{v-T}\),
keeping \(T\) fixed, for \(v\) nearest the centre on the allowed
lattice. Taking a proportion \(O(1/\sigma)\) at each such \(T\)
preserves an \(o(1)\) error at the scale of (6), yet creates a
spike at \(V=v\). This is a distinction between estimates, with
no assertion of such arithmetic behaviour.

There is an averaged consequence without (15). On each central
fibre the scalar equivalent and conditional group law hold outside
\(o(\sigma)\) admissible \(v\) in each bounded Gaussian window.
Indeed the sum over \(v,G\) of absolute mass errors is uniformly
\(o(1)\) by (9). Remove \(v\)'s with group-summed error exceeding
\(\sqrt{\varepsilon_X}/\sigma\), where \(\varepsilon_X\to0\) is a
positive uniform bound on that sum, then
use \(Q_X(v)\gg_M1/\sigma\) on the window. The same argument
applies without a fibre restriction or in the translated window.

## Evidence

This is a written argument using the internal ordinary comparison
and the uniform refined-box proof. The six finite inputs can be
replayed from the repository root with Python 3.12.3 and PARI/GP
2.15.4.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
~~~

The internal replay passed all six comparisons, including the 431
symbol bits \(0101\) and degree two. It checks the finite inputs
only. No independent review, formal verification or priority claim
is made.
