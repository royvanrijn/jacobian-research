# Radical amplification for additive relations

Two proofs of the upper bound in Erdős 943 use the same operation.
Choose several representations independently. Multiply their heights,
but charge each prime of their combined support only once. The obstruction
to using this comparison is algebraic. A large set on a line escapes
every fixed nonzero polynomial. In several variables one must account
for the whole exceptional hypersurface.

The [product proof](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate)
uses the marked-line inequality directly. Chey Loveday independently
proved the positive weighted sum bound by a telescope and sharp higher
\(abc\). See the [proof](https://github.com/CheyLoveday/erdos-943-powerful-numbers/blob/7042f079b6afd5f857b5edd7ee617745a7888111/docs/proof.md),
[Telescope.lean](https://github.com/CheyLoveday/erdos-943-powerful-numbers/blob/7042f079b6afd5f857b5edd7ee617745a7888111/E943/Telescope.lean)
and [Grid.lean](https://github.com/CheyLoveday/erdos-943-powerful-numbers/blob/7042f079b6afd5f857b5edd7ee617745a7888111/E943/Grid.lean).
Their [attribution record](https://github.com/CheyLoveday/erdos-943-powerful-numbers/blob/7042f079b6afd5f857b5edd7ee617745a7888111/docs/sources.md)
also notes Slide4Carla's separate formal submission. JustARandomGuy's
[concurrent preprint, v1](https://hexagonmath.org/2612.01710v1) announces
the unweighted sum bound from the product inequality. These are source
comparisons, without a replay of the other projects or a priority claim.

The two further applications here are a [count at unit radical budget](#the-unit-radical-budget)
and an alternative arithmetic input for the [three-factor asymptotics](#which-inequality-is-needed).
The decisive extra estimate for the latter is
[quadratic norm spacing](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#spacing-for-two-square-terms-and-a-varying-cube).

## A grid with a shared prime support

Let \(m\ge1\) be fixed. In position \(i\) let \(E_i\) be a set of
rational points of an affine space, with multiplicative heights
\(H_i(x)\ge1\) and squarefree positive support products \(L_i(x)\).
Suppose that for every small \(\rho>0\) a fixed nonzero polynomial
on the product and a constant \(C_\rho\) give, off its zero set,
\[
  \left(\prod_i H_i(x_i)\right)^{1-\rho}
       \le C_\rho\operatorname{lcm}_i L_i(x_i).                  \tag{1}
\]
The polynomial and constant must be uniform in the sets, including
any parameters used to select them.

**Amplification principle.** If the right side without \(C_\rho\)
is at most \((\prod_i H_i)^{1-\delta}\) throughout the grid, for
fixed \(\delta>0\) and sufficiently large minimum product height,
one \(E_i\) lies on a nonzero polynomial of bounded degree.
It suffices, for instance, to have
\[
 L_i(x)\mid B c_i(x),\qquad B^{\theta_i}c_i(x)\le H_i(x)^{1-\delta},
 \qquad \theta_i\ge0,\quad\sum_i\theta_i=1.                     \tag{2}
\]
One may allocate different fractions of each \(\log p\) separately.
More generally, on heights \(\le X^A\) it suffices to have
\(\operatorname{lcm} L_i\le X^{-\eta}\prod H_i\) for fixed
\(A,\eta>0\) and large \(X\).

Indeed choose \(\rho<\delta\), or \(mA\rho<\eta\) in the last
version. The whole grid must lie in the exceptional zero set.
If evaluation on each set were injective on polynomials of degree
at most the corresponding block degree, successively taking
coefficients in each block would force that polynomial to vanish
identically. The lcm in (2) divides \(B\prod c_i\).
This also proves the version with individual prime charges by
multiplying the bounds. For one-dimensional blocks one side thus
has bounded cardinality. For the same set repeated, repetitions
are allowed. On a rational line with ordinary height, bounded-height
points can be removed at constant cost.

For \(x=a/w\), \(0<a<w\), \((a,w)=1\), put \(b=w-a\),
\(H=w,\ L=\operatorname{rad}(abw)\). Equation (1) is precisely
\(\mathrm V_m\), in the [rational normalization](formal/square-full/SquareFull/Rational.lean)
of OpenAI's [joint radical theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean).
For a common divisor \(D\mid L\) the symmetric test is
\[
        L/H\le D^{1-1/m}H^{-\delta}.                          \tag{3}
\]
The exponent \(1-1/m\) measures exactly the \(m-1\) copies saved.
The cover forgets further intersections away from \(D\).
For \(L/H\le X^\alpha,\ D\ge X^\beta\) in a bounded power range
the test works when \((m-1)\beta>m\alpha\). Equality gives
no contradiction. In particular, two factors already handle
every fixed positive shared mass at the unit budget.
Individual \(abc\) inequalities count the shared primes \(m\) times.

## Charging only the primes that occur

There is a stronger version when the shared divisors can change
with the row. For a finite nonempty set \(E\) of distinct reduced
positive triples as above put \(T=|E|\) and
\(f_p=T^{-1}\#\{x\in E:p\mid L(x)\}\). Assume \(H\le X^A\),
\(X\ge2\), with \(A\) fixed. Under \(\mathrm V_m\), for each
\(\epsilon>0\),
\[
 \sum_p\left(f_p-\frac{1-(1-f_p)^m}{m}\right)\log_X p
 \le \frac1T\sum_{x\in E}\log_X(L(x)/H(x))
       +\epsilon+O_{A,m,\epsilon}(1/T+1/\log X).                \tag{3a}
\]
Indeed sample \(m\) rows independently with replacement. A prime
occurs in the union with probability \(1-(1-f_p)^m\). A nonzero
polynomial of total degree \(d\) vanishes with probability at most
\(d/T\) by the polynomial grid bound (induct on the variables,
using the leading coefficient in the last one). The omitted
height on those tuples is at most \(mA\) in base \(X\).
Writing \(U\) for the lcm on the sampled tuple, (1) gives
\[
 \mathbb E\log_X U\ge
 (1-\rho)m\,\mathbb E\log_X H-mAd/T-O_\rho(1/\log X)
\]
since even on the exception \(\log_X U\ge0\). Subtract from
\(m\,\mathbb E\log_X L\), divide by \(m\) and take
\(A\rho<\epsilon\).

In particular, suppose \(B\le X^\gamma\) for a positive integer
\(B\), and the average of \(\log_X(L/H)\) is at most \(\alpha\)
while the average of \(\log_X\gcd(L,B)\) is at least
\(\beta\in(0,\gamma]\). Then \(T=O(1)\) for fixed parameters if
\[
           \beta-\frac{\gamma}{m}
             \left[1-(1-\beta/\gamma)^m\right]>\alpha.          \tag{3b}
\]
The summand function of \(f_p\) in (3a) is increasing and convex.
Keep the primes of \(B\), pad their \(\log_X p\) weights to
\(\gamma\) at frequency zero and apply Jensen's inequality.
For bounded \(X\) use the height cap. Charging the full \(B\)
on every tuple gives only \(\beta-\gamma/m\) on the left.
At \(m=2\) the exact expression is \(\beta^2/(2\gamma)\).
For the pointwise hypotheses \(L/H\le X^\alpha\) and
\(\gcd(L,B)\ge X^\beta\) the [coloring below](#what-the-telescope-preserves)
thus gives \(O_\varepsilon(X^\varepsilon)\) under \(\mathrm S_m\).
An arbitrary thinning need not preserve the two averages.

**Unit-budget consequence.** Fix \(C,\delta>0\). For any integer
\(B\ge1\), only \(O_{C,\delta}(1)\) primitive positive triples
over all heights can satisfy
\[
       L\le H,\qquad B\le H^C,\qquad (L,B)\ge H^\delta
\]
under \(\mathrm V_2\). For \(B\ge2\) take \(X=B\),
\(A=1/\delta,\ \gamma=1,\ \beta=\delta/C,\ \alpha=0\),
discarding the impossible case \(\delta>C\). This removes the
dimension dependence on \(C/\delta\) from a direct application
of (2). There need be no common prime. For example the graph
on unit-budget triples joining two whenever
\(\gcd(L,L')\ge(HH')^\delta\) has bounded degree. Fix the
second triple and take \(B=L'\), since an edge implies
\(L'\le H'\le H^{1/\delta}\). Compare the
[earlier support argument](ABC_PRIME_SUPPORT_SUNFLOWERS.md#light-cores-at-the-small-budget-endpoint),
which treats a different range and uses no product inequality.
The left side of (3a) still tends to zero if every prime occurs
in a vanishing fraction of the rows, since \(\log_X L\le3A\)
and the summand is \(O_m(f_p^2)\). Thus average overlap also
has a precise limitation.

## What the telescope preserves

Write \(\mathrm S_m\) for the rational sharp higher \(abc\)
inequality for **\(m+2\) nonzero entries summing to zero**.
In [OpenAI's theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/SharpHigherAbc.lean)
take \(n=m+1\), both fields \(\mathbb Q\), degree bound one and
the free positive parameter one. This is also the specialization
in [Loveday's fromOpenAI](https://github.com/CheyLoveday/erdos-943-powerful-numbers/blob/7042f079b6afd5f857b5edd7ee617745a7888111/E943/SharpDependency.lean).
Both field terms are constant. On dividing an integral tuple by its
content, the height is the log of its largest absolute coordinate,
and a prime contributes once exactly when it divides some primitive
coordinate. Exponentiating and taking the tolerance
\(\rho/(1-\rho)\) gives the exponent \(1-\rho\) in (1). The exception
is one nonzero homogeneous polynomial in the first \(m+1\) entries.

Allow \(a_i,w_i>0\) coprime, \(b_i=w_i-a_i\ne0\) of either sign.
Set \(x_i=a_i/w_i\),
\[
 P_i=\prod_{j\le i}a_j\prod_{j>i}w_j,\qquad
 T=(-P_0,P_0-P_1,\ldots,P_{m-1}-P_m,P_m).
\]
This is Loveday's chain with varying denominators. Dividing by \(P_0\)
gives the chart with first entry \(-1\) and middle entries
\((1-x_i)\prod_{j<i}x_j\). Conversely successive residuals
\(R_i=-T_0-\sum_{j=1}^iT_j\) recover \(x_i=R_i/R_{i-1}\).
On the open locus of nonzero residuals this is a rational inverse
up to scale. Thus a nonzero homogeneous exception pulls back to
a nonzero polynomial, of individual degrees at most the original
degree by multiaffinity. These are the roles of
`chain_sum`, `chain_coordinates`, `chart_hits`, `pull_ne_zero` and `escape`.
The original Lean chain uses positive natural differences and a common
denominator. The signed and varying versions here are written arguments.

There are two precise losses.
\[
 \operatorname{cont}(T)=\gcd_{0\le i\le m}P_i,\qquad
 \frac{\max_i P_i}{m+1}\le\|T\|_\infty\le\max_i P_i.          \tag{4}
\]
Indeed the \(P_i\) are the residuals and all are positive. At \(p\)
the exact content exponent is
\(\min_i(\sum_{j\le i}v_p(a_j)+\sum_{j>i}v_p(w_j))\).
It is positive exactly when \(p\mid a_j,w_k\) for some \(j<k\).
The primitive radical divides \(\operatorname{lcm}_i L_i\).
A prime can disappear only at a content prime. Without content,
\(P_0,P_m\) cover all \(w_i,a_i\), and the differences cover the
\(b_i\). Among primes in the original support, precisely those
for which both endpoints and every difference have valuation
equal to the content exponent disappear.

If all \(a_i<w_i\) the maximum is \(P_0=\prod H_i\). If all
\(a_i>w_i\) it is \(P_m=\prod H_i\), with \(H_i=\max(a_i,w_i)\).
In either case \(\|T\|_\infty=\prod H_i\). For mixed inequalities
order the increasing steps first, or split the pool by sign.
In particular **a common denominator preserves the entire estimate
for each sign**, including large bounded differences. For
\(x_1=1/t,x_2=t\), \(t\ge2\), the displayed order loses a factor
\(t\) at infinity. Conversely even for positive sums take
\(x_1=t/(t+1),x_2=1/t\). The content is \(t\) and the primitive
tuple is \((-(t+1),1,t-1,1)\). A growing loss in this chart does
not refute an inequality off an exceptional set.

**Transfer for varying denominators.** Every nonempty pool of the reduced
fractions above of heights at most \(Y\) has a subpool of relative size
\(Y^{-o(1)}\) on which all cross pairs \((a_i,w_j)\) are coprime.
Independently color each prime red or blue with equal probability.
Keep a row when all numerator primes are red and denominator primes
blue. Its retention probability is \(2^{-\omega(aw)}=Y^{-o(1)}\)
uniformly by the divisor bound. Take a coloring attaining the mean
or better. This works also after selecting a single sign.
Thus \(\mathrm S_m\) gives the same counts on a repeated pool as (2) up to
\(O_\varepsilon(Y^\varepsilon)\), including for an arbitrary cover.
For bounded numbers of prime factors the loss is bounded. With the
strict power gap and all heights allowed, the product proof gives
\(O(1)\) directly. Coloring alone does not recover this last uniform
conclusion. Nor does it prove (1) on an arbitrary mixed tuple.

The distinction matters for dependencies. Both constructions use
a space of dimension \(m\). A dominant rational chart from \(m\)
independent parameters to a space of smaller dimension cannot have
a rational inverse, by transcendence degree. This rules out dimension
compression by this inverse-chart argument alone. The sharp theorem
is a sufficient replacement on the indicated families. No strict
logical comparison of the two general inputs is asserted.

## Uniform weighted sums and differences

For \(X,Y\ge1\) count positive square-full \(P\le X,Q\le Y\) on
\[
                        uP+vQ=N .
\]
For **arbitrary nonzero real** \(u,v,N\) the count is
\(\ll_\varepsilon (2XY)^\varepsilon\), independently of their
sizes and of the signs. In fact if two distinct points occur, the
line has a unique primitive integer normal up to sign. Taking the
primitive integer equation gives \((|u|,|v|)=1\),
\(|u|\le Y, |v|\le X, |N|\le2XY\) by differencing. With at most
one point there is nothing to prove. For all nonzero integer data, under either
\(\mathrm V_m\) or \(\mathrm S_m\), \(m\ge2\), the count is
\[
        \ll_{m,\varepsilon} (2XY)^\varepsilon
                            \operatorname{rad}(|N|)^{2/m}.     \tag{5}
\]
It is enough to use the normalized equation. The original
integer target is a multiple of the normalized one, so its radical
can only increase. In what follows use the normalized data.
Thus even at fixed dimension the radical of the coefficients need
not appear in (5).

For positive weights and sums, multiplying by \((uv)^2\) or
\(\operatorname{rad}(uv)^2\) already gives Loveday's conclusion from
the unweighted theorem, since \(u,v\le N\) on a nonempty fibre.
See the [existing coefficient reduction](ERDOS_943_TRUNCATED_VOJTA.md#actual-kernel-graphs-and-six-cycles).
The same scaling gives the subpower conclusion on normalized bounded
lines. To retain (5), take absolute terms, order and change the
overall sign to write \(A\pm B=n>0\) after dividing by
\(g=\gcd(|u|P,|v|Q)\mid |N|\), with \(n=|N|/g\).
Then \(A,B,n\) are pairwise coprime. Relabel the corresponding weights and
caps with the inputs when interchanging the sides. On the first side put
\[
 u'=|u|/(|u|,g),\qquad h=g/(|u|,g).
\]
Since \(h\mid P\), the integer \(P/h\) is square-full outside \(g\).
With the analogous reduction on the second side write
\[
 A=u'Sx^2 y^3,\quad B=v'Tz^2 t^3
\]
where \(S,T\) collect exact valuation one in the two **input quotients**
and \(y,t\) are squarefree. Now \(ST\mid\operatorname{rad}(g)\).
Fix \(g,S,T\), and put \(F=u'Sv'T\).
For \(H=\max(A,B,n)\) and \(D=\operatorname{rad}(n F)\) the joint
test uses
\[
 D^{1/m}L/D
 \le H\frac{\operatorname{rad}(n)^{1/m}F^{1/m-1/2}}{\sqrt{yt}}
                 \frac{\sqrt{AB}}{H},\qquad L=\operatorname{rad}(ABn).
                                                               \tag{6}
\]
Indeed \(L/D\le xyzt\). Hence for fixed \(\xi>0\) all but boundedly
many solutions on this slice have
\[
 yt\le H^\xi \operatorname{rad}(n)^{2/m}
                     F^{2/m-1}\frac{AB}{H^2}.                 \tag{7}
\]
Use (2) with gap \(\xi/2\), the common-denominator chart \(A/n\)
for sharp higher \(abc\), and \(A/n\) or \(B/A\) for the positive
product version. Each coordinate determines the solution on this slice.

Dropping the factors at most one on the right, the number of
remaining kernel pairs is \(\ll J\log(2J)\) for
\(J=(2XY)^\xi\operatorname{rad}(n)^{2/m}\), by the divisor sum.
For each pair the [primitive quadratic count](ERDOS_943_TRUNCATED_VOJTA.md#proof-of-the-pointwise-bound)
costs \(O(2^{\omega(n)}\log(2XY))\) by slopes modulo \(n\) and
dyadic spacing, including \(n=1\). There are
at most \(\tau_{\rm div}(|N|)^3\) choices for \(g,S,T\), and \(H\)
is at most \(2XY\). This proves (5) with \(\xi\)
sufficiently small. Loveday's \(M^2\) count allows all pairs in
a square, and the bound \(nuv\le n^3\) charges all three supports.
The product cutoff and the exact simple-prime factors avoid both
losses. The strict gap test still leaves the square part to count.

For sums with integer positive weights, take \(X=Y=N\) or use
the actual caps \(N/u,N/v\). Shrinking the epsilon allowance
absorbs all constants for sufficiently large \(N\).
Zero inputs add at most two points. For \(N=0\) and opposite signs,
an irrational slope gives no positive points. At rational slope
the positive integer points are \((ak,bk)\) for fixed coprime
\(a,b>0\). Necessarily \(k\) is square-full since at least one of
\(a,b\) is a unit at each prime. The exact additional
condition is that every valuation-one prime of \(ab\) divide \(k\).
This gives \(O(\sqrt{\min(X/a,Y/b)})\), attained in order on the diagonal.
If a coefficient is zero there is a free variable whenever the
other coordinate is admissible. Without a height bound,
\(P-Q=1\) has the Pell family \(P=x^2,Q=8z^2\). Even for positive
sums no uniform constant is possible. The primitive Gaussian
factor choices at \(k\) distinct primes \(1\bmod4\) give unboundedly
many representations by two squares. Indeed for each prime
choose one of the conjugate Gaussian factors, then multiply.
Distinct choices are nonassociate by unique factorization, and at
most four sign choices yield the same ordered pair of squared
coordinates. No product lies on an axis, since its norm is nonsquare.

### Only one input bounded

There is a stronger asymmetric form. Let \(P\le X\) and leave
\(Q\) **unbounded**. Use nonzero integer data \(u,v,N\) in
\(uP+vQ=N\), normalized to \((u,v)=1\) as above. Put
\(G=\gcd(|u|,|N|)\). Then
\[
           \#\{(P,Q)\}\ll_\varepsilon
                       (2X\operatorname{rad}(G))^\varepsilon .       \tag{7a}
\]
The symmetric bound uses \(\gcd(|v|,|N|)\) when \(Q\le Y\).
With both caps one may take the best of these and the box bound.
In particular if the coefficient of the capped variable is coprime
to the target the other cap can be dropped entirely. For real data
with two points use the unique primitive integer equation.

Here is the reason for the particular gcd. Write \(Q=Gq\),
\(n=N/G,\ h=u/G\), so that
\[
            vq=n-hP,\qquad (n,h)=1,\qquad
            \gcd(q_i,q_j)\mid |P_i-P_j|\quad (i\ne j).
\]
Indeed \(G\mid Q\) since \((u,v)=1\), and every \(q_i\) is
coprime to \(h\). Put \(B=\operatorname{rad}(G)\). The reduced
values \(q\) are square-full outside \(B\). We show that either
there are boundedly many points or \(M=\max q\le(2XB)^{O(1)}\).
This step does not use fullness of \(P\). Then \(B^2 q\) is
square-full, so apply the bounded line theorem to \(P,B^2q\)
with a smaller epsilon. The entire argument works with just the
product inequalities or just sharp higher \(abc\), allowing all
dimensions for the last bounded line theorem.

**Two endpoints as fixed factors.** Take the two extreme positions
\(P_0,P_1\) in the set of solutions, with \(q_0=M\) by linearity.
For each interior \(P_i\) let \(d=|P_1-P_0|,\ e_i=|P_1-P_i|\).
Interpolation gives
\[
      d q_i=e_i q_0+(d-e_i)q_1,\qquad
      z_i=\frac{e_i q_0}{d q_i}\in(0,1).
\]
These fractions are distinct since \(z_i/(1-z_i)\) is a positive
constant times \(e_i/(d-e_i)\). Use **three** independent interior
positions. The radical of the union for this tuple is at most
\[
          X^7 B\, M^{5/2},                                    \tag{7b}
\]
since there are \(d\), six differences bounded by \(X\), and just
five values \(q\), each square-full away from \(B\).
For any interior \(i,j\), including \(i=j\),
\(\gcd(e_i q_0,d q_j)\le X^3\). Thus each reduced height is
at least \(M/X^3\). In the telescope built directly from the
unreduced fractions the content divides the gcd of the two
endpoints, bounded by the product of the nine cross gcds, at most
\(X^{27}\). Its primitive height is at least \(M^3/X^{27}\).
Hence under either \(\mathrm V_3\) or \(\mathrm S_3\), off a
fixed nonzero polynomial in the three \(z_i\),
\[
            (M^3/X^{27})^{11/12}\ll X^7 B\,M^{5/2}.
\]
The exponent of \(M\) on the left is \(11/4>5/2\). If the grid
cannot escape, its side has bounded size. This proves the claimed
alternative. Two interior positions would give equality before
the tolerance. Here control of every cross gcd is what permits
the sharp argument without any height-dependent thinning.

**Five positions suffice with a moving divisor.** A separate input
removes the unknown grid threshold from this height step.
Use [OpenAI, Theorem B, p. 2](sources/openai-abc-2026-12-11.pdf#page=2)
over \(\mathbb Q\) with \(r=5,\ \eta=1/4\) and the squarefree
binary form \(F(S,T)=\prod_{i=1}^5(S-P_iT)\) at \((n:h)\).
Its coefficient height is \(O(\log(2X))\), since it is monic
with all roots bounded by \(X\). The truncated count is exactly
\(\log\operatorname{rad}(|v|\prod q_i)\) by primitivity. Writing
\(R=\max(|n|,|h|)\), we have \(q_i\le 2XR\) and
\(|v|\le X\) by differencing. Thus
\[
       R^{11/4}\le(2X)^{O(1)} B R^{5/2},
\]
giving the bound on **every** \(q\) as soon as five positions
occur. This is a direct application of the moving form theorem.

Four positions cannot suffice in general even when \(B=1\)
and the \(P_i\) are square-full. Fix one primitive four-term
powerful progression on the \(P\)-axis and put infinitely many
primitive powerful progressions on the \(Q\)-axis, in reverse order.
See [Bajpai, Bennett and Chan, Theorem 1.2](https://arxiv.org/pdf/2302.03113#page=3)
and the [progression results](ERDOS_937_POWERFUL_PROGRESSIONS.md).
Each pairing gives a positive weighted sum line, and \(G=1\)
since it divides all four \(Q_i\), whose gcd is one. Their maximum
is unbounded while \(X\) is fixed.

Finally the dependence on the common multiplier cannot simply
be erased. For integer \(X\ge2\) take \(G=(X!)^2\) and
\(Q=G(X+1-P)\) for every square-full \(P\le X\). All the \(Q\)
are square-full and the line has at least \(\lfloor\sqrt X\rfloor\)
points. Taking \(Q=G(X+1+P)\) with \(G=((2X+1)!)^2\)
gives the same obstruction for differences.

## Mixed orders and moving coefficients

The line theorem remains valid for any two orders at least two.
There is a stronger statement away from the critical reciprocal sum.
For **coprime weighted terms** in
\[
                 uP\pm vQ=N>0,\quad u,v>0
\]
with \(P\) \(p\)-full and \(Q\) \(q\)-full, \(p,q\ge2\) integral
and \(1/p+1/q<1\), the count is \(O(1)\) uniformly in all data,
even without input caps. Use \(m=7\), \(D=\operatorname{rad}(uvN)\)
and \(H=\max(uP,vQ,N)\). Then
\[
 D^{1/7} L/D\le(uvN)^{1/7} P^{1/p}Q^{1/q}
 \le H^{1/7+1/\min(7,p)+1/\min(7,q)}\le H^{41/42}.
\]
This is the [hyperbolic signature argument](ERDOS_943_TRUNCATED_VOJTA.md#generalized-fermat-equations-and-mordell-curves)
with fullness in place of exact powers. For fixed \(p,q\) any \(m\)
with the corresponding strict inequality suffices. For \((2,3)\)
and a full target cost \(N\asymp H\), \(m=6\) gives equality.
Even with **arbitrary gcd**, for fixed integer weights and target the
mixed count over **all heights** satisfies
\[
 \#\{(P,Q)\}\ll\tau_{\rm div}(N_{\ge k}),\qquad
 k=\min(p,q),\qquad N_{\ge k}=\prod_{\ell^e\parallel N,\ e\ge k}\ell^e .
                                                               \tag{8}
\]
In particular a **\(k\)-free target** gives an absolute constant,
even if it has arbitrarily many prime factors. Divide out the
gcd of the weights first, unless it fails to divide the target,
in which case there are no solutions. This can only decrease the
divisor bound. Use \(u,v,N\) for the normalized data.
To see this take \(u',v'\) and the two input quotients as before.
Fix just the product \(R\mid\operatorname{rad}(g)\) of the primes
of \(g\) still dividing either input quotient. Put
\(D=\operatorname{rad}(nu'v'R)\). For input quotients \(P',Q'\),
write \(R_P=(R,\operatorname{rad}(P'))\), and likewise for \(Q'\).
These factors are coprime and multiply to \(R\). All primes outside
\(D\) retain their original fullness. Thus
\[
 D^{1/7}L/D\le (nu'v'R)^{1/7}
       (P'/R_P)^{1/p}(Q'/R_Q)^{1/q}\le H^{41/42}
\]
using \(R_P\le P'\) and \(R_Q\le Q'\), with the same capped
exponents. Indeed \(u'R_P\cdot(P'/R_P)=A\), and similarly on
the second side. This gives a constant per \(g,R\), independently of
the weights. The same proof works with only \(\mathrm S_7\)
because \(n\) is fixed on each slice.

It remains to count the slices that can occur. For
\(\ell^e\parallel N\) write \(j=v_\ell(g)\). The prime can
belong to \(R\) only for \(j=e\), since otherwise it divides
\(n\), coprime to both reduced terms. Thus the local possibilities
are \(0,\ldots,e-1\) and at most two choices at \(e\).

* If \(\ell\nmid uv\), positive \(j\) is at least \(k\) by fullness.
  In particular \(j=1\) is impossible, leaving at most \(e+1\)
  choices for \(e\ge k\) and only \(j=0\) for \(e<k\).
* If \(\ell\mid uv\), exactly one weight is divisible by \(\ell\).
  The equation forces both terms to be divisible, ruling out \(j=0\).
  For \(e<k\) the term with unit weight has valuation at least
  \(k>e\). Hence the other has valuation exactly \(e\), giving
  \(j=e\), with \(\ell\in R\) forced by the unit-weight term.

Multiplying these counts proves (8).
An absolute count over all gcds would be false. Given many
distinct positive rational decompositions of 1, clear denominators
and multiply all entries by the same sufficiently high power of
their combined prime support to make both entries full of any
prescribed orders. The same construction works for differences.

For moving weights in a polynomial box, one can count them as
well as the inputs if \(\operatorname{rad}(uv)\mid B_0\) for a
single \(B_0\) of polynomial size. More generally the same subpower
bound holds for the **term pairs** bounded by \(Z\), square-full
outside \(B_0\le Z^C\), with prescribed nonzero sum or difference.
In the reduced terms the simple-prime parts have product dividing
\(\operatorname{rad}(g B_0)\), giving \(Z^{o(1)}\) choices. Apply
(6)–(7) with \(u'=v'=1\), then the quadratic count. Recover the
weights as divisors of the terms. Without any shared restriction,
\(P=Q=1,\ u+v=N\) already gives \(N-1\) choices. More generally,
for a primitive pair \(A\pm B=n\), fix \(n\) and a support
product containing \(\operatorname{rad}(n)\). If the two
radicals outside that support cost at most \(H^\alpha,H^\beta\)
and the support product costs at most \(H^\gamma\), (2) gives
a bounded count when \(\alpha+\beta+\gamma/m<1\). This allows
a deficit on one side to pay for excess on the other. The
condition on the total cost alone at equality does not give a
constant. At denominator 1 the Pell example has
\(\alpha=\beta=1/2,\ \gamma=0\) with cover 1. Its heights
are unbounded.

## The unit radical budget

Write \(N_\lambda(X)\) for primitive positive ordered triples
\(a+b=c\le X\) with \(L=\operatorname{rad}(abc)<c^\lambda\).
The following proof works also with a weak inequality. For fixed
\(m\ge2,\ \lambda\ge1\), under **either** \(\mathrm V_m\) or
\(\mathrm S_m\),
\[
 N_\lambda(X)\ll_{m,\lambda,\varepsilon}
 X^{\,\lambda/3+\frac m{m-1}(\lambda-1)+\varepsilon}.           \tag{9}
\]
In particular **two factors, or sharp four-term \(abc\), give
\(N_1(X)\ll_\varepsilon X^{1/3+\varepsilon}\)**. With all dimensions
the exponent in (9) is \(4\lambda/3-1+\varepsilon\), useful near
one. The mechanism is a dichotomy between repeated support and
at most two large primes. It also gives a subpower bound at unit
budget on the latter part when the remaining radical is subpower.

Work on \(Z/2<c\le Z\), \(Z\ge2\). Put
\(h=\frac m{m-1}(\lambda-1)+\delta\) for a small fixed \(\delta>0\).
If \(L\) has a divisor
\(Z^h\le D\le Z^{h+\lambda/3}\), fix it. Then
\[
  D (L/(Dc))^m\le 2^m Z^{-(m-1)\delta}.
\]
Thus (3) or its colored version costs \(O_\varepsilon(Z^\varepsilon)\)
per \(D\). Summing over \(D\) gives the desired bound with the
extra \(\delta\). This step does not require the divisor to belong
to a single letter.

Otherwise the product \(S\) of the primes of \(L\) at most
\(Z^{\lambda/3}\) is below \(Z^h\), by stopping at the first
partial product reaching that threshold. The other primes number
at most two, and have exponent one or two since each exceeds
\(Z^{1/3}\). For each \(S\), all three parts supported on \(S\)
can be fixed at cost \(Z^{o(1)}\). Indeed for every \(\nu>0\)
the count of one part is bounded by
\(Z^\nu\prod_{p\mid S}(1-p^{-\nu})^{-1}=Z^{\nu+o(1)}\).
Order the primes and use \(p_j\ge j+1,\ \omega(S)=O_\lambda(\log Z)\)
(for \(\delta\le1\)) in the log of the product. If the large primes
are confined to a single letter the other two determine it.

With two occupied letters fix the signs, exponents and allocation.
The equation has the form
\[
                 \pm A x^e\pm B y^f=C,\qquad
          e,f\in\{1,2\},\quad A,B,C>0
\]
with absolute terms pairwise coprime. Here \(x,y\) are the two
primes, \(xy\le Z^\lambda\). If both powers are quadratic the
same primitive slope count used for (5) gives \(Z^{o(1)}\)
solutions. Otherwise take \(e=1\) and put \(x\asymp U,\ y\asymp V\)
in dyadic intervals. Then \(y^f\) is fixed modulo \(A\) in a unit
class, allowing \(Z^{o(1)}\) classes of \(y\). By monotonicity and
the derivative on this interval, \(y\) ranges over a subinterval
of length
\[
         O\!\left(V\min\{1,AU/(BV^f)\}\right).
\]
Thus per class the count is
\[
 \ll 1+\frac{UV}{\max(AU,BV^f)}\ll 1+Z^{\lambda-1}.
\]
Indeed at least one of the two variable terms is at least \(c/2\),
even when \(C=c\). Each \(y\) fixes \(x\). The cost after summing
over \(S\) is \(Z^{h+\lambda-1+o(1)}\), absorbed for
\(1\le\lambda\le3/2\). For larger \(\lambda\), (9) is already
implied by the elementary \(X^{2\lambda/3+\varepsilon}\) count
obtained by fixing the two cheapest radicals and their supported
values. Shrink \(\delta\) and sum the shells.

[BBLT v2, Proposition 1.1 and Theorems 1.2–1.3](sources/bernert-browning-lichtman-teravainen-2410.12234v2.pdf#page=2)
give the elementary comparison and distinguish \(\lambda=1\)
from strict budgets. The [certificate bound](ABC_PAIR_DEVIATION_CERTIFICATE_AUDIT.md#a-strict-improvement-through-unit-radical-budget)
uses different inputs. The [earlier product argument](POWERFUL_TRIPLES_COMMON_DIVISOR_BOUND.md#shared-divisors-and-the-threshold-at-three)
gives \(\lambda/2\) for \(1\le\lambda<3/2\) by choosing a whole
coordinate. Formula (9) improves this near one. In the
[moving cutoff](EFFECTIVE_ABC_POWERFUL_NUMBERS.md)
one may now use \(N_1(Y)\ll_\varepsilon Y^{1/3+\varepsilon}\)
with the extra two-factor input. There is no new effective
constant here.

This support argument alone does not give the endpoint
\(X^{o(1)}\) for **all** unit-budget triples. For example, three disjoint primes of size near
\(Z^{1/3}\) in different letters leave no smaller positive mass
to charge. This is a support model, with no assertion that the
corresponding powers solve the equation. Even a single such
divisor per triple can cost \(Z^{1/3}\) choices. To go further
by this route one needs a restriction on which large supports
can occur, or an arithmetic count with at least three free primes.
The [two-ratio argument](ABC_RADICAL_COUNTING_BY_DIAGONAL_REPULSION.md#the-surface-estimate-using-only-rational-fractions)
gives the subpower bound under either of the same two inputs by
exploiting the relative positions of the fractions. The geometric
argument there also treats larger budgets.

## Several summands and systems of equations

For a fixed \(r\ge2\) take positive blocks
\(A_1+\cdots+A_r=D\) with \((A_r,D)=1\) and use their
\(r-1\) coordinates \(A_j/D\), \(j<r\).
Let \(L=\operatorname{rad}(D\prod_j A_j)\).
For a common denominator and a fixed cover \(L\mid Bc\) with
\(B^{1/m}c\le D^{1-\delta}\), all such blocks lie on one
nonzero polynomial of bounded degree in the \(r-1\) coordinates,
uniformly in \(D,B\), under \(\mathrm S_{m(r-1)}\).

Indeed pass on \(A_r/D\) in each step of the telescope and emit
the other \(r-1\) fractions multiplied by the incoming residual.
With the initial \(-1\) and the last residual this gives
\(m(r-1)+2\) coordinates. Each output block divided by its
incoming residual recovers its free coordinates, so the exceptional
pullback is nonzero. After clearing \(D^m\) the endpoints are
coprime and the height is \(D^m\). All primes come from the
original blocks. Apply the grid principle. For bounded \(D\)
a product of finitely many linear polynomials suffices.
For instance pairwise coprime positive \(p_j\)-full summands
satisfy the test when \(\sum 1/p_j+1/m<1\), taking
\(B=\operatorname{rad}(D)\) and \(c=\prod\operatorname{rad}(A_j)\).
Here pairwise coprimality between summands alone does **not** imply
\((A_r,D)=1\) for \(r>2\), so retain the latter hypothesis.
A hypersurface can have arbitrarily many rational points once
\(r>2\). This conclusion alone gives no constant count.

There is also a numerical consequence for higher-rank systems.
Let \(M\) be a real matrix of rank \(k\) with \(r>k\) nonzero
columns. Choose \(k+1\) columns \(I\) of rank \(k\), and count
solutions of \(M\mathbf P=v\) with \(P_i\le X_i\) positive and
\(s_i\)-full, \(s_i\ge2\) fixed. Suppose the contribution
\(M_J\mathbf P_J\) is nonzero, where \(J\subseteq I\) is the
support of the unique dependence up to scale among the chosen
columns. Uniformly in the matrix and \(v\),
the count is
\[
  \ll_{\mathbf s,\varepsilon}
     (2\prod_{i\in I} X_i)^\varepsilon\prod_{j\notin I}X_j^{1/s_j}
                 \qquad(X_i\ge1).
\]
Fix the outside coordinates using the
[elementary full-number count](ERDOS_943_TRUNCATED_VOJTA.md#consequences).
The fibre is empty or an affine line avoiding the origin. Its
direction has at least two active coordinates because the columns
are nonzero. If two active coordinates have a projection avoiding
the origin, apply the weighted line theorem. If all active
projections pass through zero, the active part is proportional
to the direction and contributes zero to the image,
contrary to the condition on \(J\). Each nonconstant projection
determines the whole point.
For a single equation one can therefore remove the two largest
count exponents whenever their two terms do not cancel.
For equal square-full orders and all positive summands the
exponent \(r/2-1\) is optimal for a uniform bound. Already the
\(r\)-tuples of squares in \([1,X]\) occupy at most \(rX\)
sums. If cancellation is allowed, \(P_1-P_2+P_3=1\) with
\(P_3=1\) has \(\gg\sqrt X\) solutions on the lost line.
With a third order greater than two this contradicts the bound
without the condition on \(J\).

## Which inequality is needed

* The positive sum and the bounded difference use only the common
  denominator version of (1). At fixed \(m\), sharp \(abc\) with
  \(m+2\) entries gives (5) with the same exponent. Taking \(m\)
  large still matters for arbitrary square-full inputs. The
  nonzero mixed gap gives (8) in fixed dimension.
* In the [three-factor reduction](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#a-remaining-family-in-dimension-three)
  the height is at most \(X\) and each discarded family has a fixed
  power gap. Coloring before the telescope replaces \(O(1)\) per
  divisor by \(O_\varepsilon(X^\varepsilon)\), absorbed in the
  error. Therefore sharp **five-term** \(abc\) suffices in place of
  \(\mathrm V_3\) for the stated power savings, with the same
  conic analysis and quadratic 3-torsion mean. At \(W=X^{1/2}\)
  the size bound \(L/w\le X^{1/4}\) would require a divisor
  larger than \(X^{1/2}\) in the two-factor test. For three
  comparable cube factors the first term of the norm estimate
  also falls short. The [two-factor reduction](SQUAREFULL_TWO_FACTOR_TAIL.md)
  uses all three choices of norm and the full pairwise comparison.
  The [common determinant](SQUAREFULL_TWO_FACTOR_TAIL.md#one-determinant-in-two-coordinates)
  saves a power for \(W\ge X^{1/2+\delta}\) at any fixed
  \(\delta>0\). Counting occupied fibres around \(W=\sqrt X\)
  with a power saving using just two factors remains open.
* The [unit count](#the-unit-radical-budget) takes only four-term
  sharp \(abc\) or two marked lines. No dimension choice in (3)
  saves on a pool with disjoint prime support and \(L\) comparable
  to \(H\). Here the extra step is the elementary two-prime count.

Two other published statements require care in this comparison.
[FourTermEquation](sources/alpoge-statements/FourTermEquation.lean)
bounds the height of solutions of \(\sum_{i=1}^4 c_i x_i^N=0\) with
\(N\ge7,\ N\ne8\), all coefficients nonzero and no cancelling pair.
The bound charges the coefficient heights and their bad primes.
Taking the four telescope entries as coefficients and \(x_i=1\)
leaves a zero point height. This gives no sharp radical bound
\(\mathrm S_2\) for general primitive entries.

The bounded-degree clause of
[VojtaBothDegrees](sources/alpoge-statements/VojtaConjecture.lean)
contains a truncated counting function. Using it for the
[diagonal blowup](ABC_RADICAL_COUNTING_BY_DIAGONAL_REPULSION.md#a-blowup-of-the-marked-product)
would require identifying the variety, canonical and boundary divisors,
big divisor, local Weil functions and proper exceptional set in that
formulation. This specialization is unverified. The existing geometric
argument cites its own truncated Vojta input. Neither comparison gives
the signed estimate (33) or the sufficient test (38) in the two-factor
reduction.

These are written implications. The original Lean project
[verifies its own pointwise statements](formal/square-full/README.md)
with the joint radical input. It does not certify the extensions here.

## Finite controls

Run `python3 -B research/arithmetic/verify_radical_amplification.py`
from the repository root with assertions enabled (Python 3.12.3,
standard library). The [checker](verify_radical_amplification.py)
uses only integer arithmetic. In the internal run the 157,464 ordered
length-three chains of reduced nonunit fractions with numerator and
denominator from 1 to 9 had 79,712 nontrivial contents and 11,192
strict losses of support. The mixed test used both signs, weights
from 1 to 12 and square-full and cube-full inputs through 200.
Among 56,788 nonzero targets it checked the powered inequality in
(8), including 37,746 with \(R>1\) and 1,963 with \(n=1\).
For coprime weights it also checked the forced local states at
valuation one and the local counts for higher valuations.
The norm test permuted primitive triples of height through 200,
with \(st>1\), without imposing the size window. It checked the
norm and odd-prime coprimality in 72,940 cases, including 72,900
with \(d>1\) and 4,124 with even \(b_3\), and the two explicit
quadratic examples. These controls do not test the asymptotic
claims, the ideal-class count or the imported height inequalities.
