# Prime-height escape in diffuse subresultant relations

Fix an ordinary two-monomial core, adjacent orders \(n,N=n+1\) with
\(n\ge2\), and the integer added signed gap \(h\). Use the exact
[common rational normalization](MULTIVARIATE_DIFFUSE_CLOCK_PRIME_HEIGHT.md#the-two-eliminants-in-rational-coordinates)
\(X\) for the shared tail, with all equal rows discarded. Write \(\eta\)
for its largest relative gap in the midpoint convention. At an ordinary
collision every first-subresultant minor in the
[prime-height character test](MULTIVARIATE_DIFFUSE_SYLVESTER_PRIME_HEIGHT.md)
vanishes. The argument works with any finite collection of rational
polynomials in \(X\) that vanish on the sequence, including the two
earlier eliminants. Combine like monomials and discard zero coefficients.

Take an ordinary collision sequence approaching a fixed positive
physical Gaussian contact \((q_*,v_*)\) with \(\eta\to0\). Then
\(X\to X_*=\Psi(q_*,v_*)\) with positive algebraic coordinates. Use any
\(0<\gamma\le1\) for which \(X-X_*=O(\eta^\gamma)\). Such a rate follows
from the [finite exception theorem](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md#from-coefficient-error-to-distance-to-the-finite-set)
and the comparison of the normalized ordinary and Gaussian
coefficients. The midpoint and larger-endpoint conventions give
equivalent relative-gap bounds. The rate is \(\gamma=1\) for a
specified simple transverse contacting pair.

## A necessary escape inequality

After subsequence extraction, one of the following conclusions holds.

1. For each vanishing polynomial, the terms partition into minimal
   zero-sum blocks, and every ratio of two terms of a block is constant.
   The resulting partition satisfies the rational-ratio constraints
   and survives the strict factorial character test. When the collection is
   the complete first-subresultant list, the bounded radical criterion
   also holds, without the unit assertions.
2. Some polynomial supplies a fixed set of \(t\ge3\) monomials \(X^{a_i}\)
   and fixed nonzero rational coefficients \(c_i\) with
   \(\sum_i c_i X^{a_i}=0\) on the subsequence. Let \(Y\) be the primitive
   signed integer vector proportional to \((c_i X^{a_i})_i\), with positive
   rescaling, and let \(H=\max_i|Y_i|\). Then \(H\to\infty\). For any
   fixed finite set of primes \(S\) put
   \[
     D_{S^c}(Y)=\sum_{p\notin S}\sum_i v_p(Y_i)\log p .
   \]
   For every \(\epsilon>0\), eventually on this same subsequence,
   \[
     D_{S^c}(Y)\ \ge\ (1-\epsilon)\log H
                   + L_t\log(1/\eta)-O(1).                    \tag{1}
   \]
   One can take \(L_t=(t-2)\gamma\). If the actual common roots
   approach a specified simple transverse contact pair, one can take
   \[
        L_t=t-2+\max(0,t-4).
   \]
   At such a contact on the signed bias boundary
   \(|\lambda_*|=W_*>0\) of the midpoint clocks, one can take
   \(L_t=t-2+\max(0,t-3)\).

The inequality applies with \(S=\varnothing\). Since each \(|Y_i|\le H\),
it then implies \((t-1+\epsilon)\log H\ge L_t\log(1/\eta)-O(1)\).
The height and place set need not be controlled to obtain (1).
The assertion is necessary for the extracted dependence and supplies
no general upper height bound. The chosen dependence can have
different rational coefficients from the original monomials.

## Selecting a dependence that cannot drop rank

For each polynomial, extract along the sequence so that its evaluated
terms have the same partition into minimal zero-sum blocks. Among the
finitely many ratios of pairs of its monomials, extract again so that
each ratio is constant or has height tending to infinity. This is
possible by finiteness of rational numbers of bounded height.
If each block consists of one constant-ratio class, alternative 1
follows. In particular the limits of the ratios are rational and all
within-block characters are exactly equal to their limits. The
clock-rank and strict-character arguments in the earlier test use
only this constancy.

Otherwise, within a block with several classes, combine each
constant-ratio class to one monomial times a fixed rational
coefficient. That coefficient is nonzero because the class is
a proper subset of the minimal block. There is an additive relation
among the representatives, with every pairwise ratio having
unbounded height tending to infinity. Choose, among these
representatives, a shortest fixed rational linear relation that
holds on an infinite subsequence. Keep that subsequence. Its support
has size \(t\ge3\): a two-term relation would fix a pairwise ratio.
No fixed nonzero rational linear relation on a proper subset of this
support can hold infinitely often. This minimality concerns all
rational relations, including relations with coefficients different
from the coefficients of the original polynomial.
Any ratio \(Y_i/Y_j\) has height at most \(\log H\), proving \(H\to\infty\).
All \(|Y_i|\) are comparable to \(H\) since their ratios tend to fixed
nonzero real values.

## The projective outside-prime charge

Drop a fixed coordinate, say \(Y_t\), and regard
\(x=(Y_1,\ldots,Y_{t-1})\) as coordinates on the hyperplane
\(\sum Y_i=0\). The dropped coordinate is the negative sum of the
others. Thus \(x\) is primitive and its logarithmic height is
\(\log H+O(1)\). At a finite prime \(p\in S\), choose the \(t-1\)
coordinate forms giving all terms except one of valuation zero.
They are linearly independent on the hyperplane, and their product
of absolute values is \(\prod_i|Y_i|_p\). There are finitely many
choices over the fixed set \(S\).

At the real place use one nonvanishing coordinate, say \(Y_1\).
The \(t-2\) forms \(Y_i-\theta_i Y_1\), \(2\le i<t\), where
\(\theta_i=\lim Y_i/Y_1\), are independent and vanish at the
reference projective point. These are algebraic linear forms.
More generally, choose any basis of the annihilator of that
point, with rates \(O(H\eta^{w_i})\) for its forms, and include
\(Y_1\) to complete the basis. All \(w_i=\gamma\) are available,
and the next section gives stronger bases at transverse contacts.

The product formula applied to the full primitive vector shows
that the product of our real and finite-place forms is at most
\[
  C\,\frac{\exp(D_{S^c}(Y))}{H}\,
                                 \eta^{\sum_i w_i}.             \tag{2}
\]
Indeed the real product before replacing the small forms is
comparable to \(H^{t-1}\), whereas \(\prod_i|Y_i|\) is comparable
to \(H^t\). The finite-place part equals
\(\exp(D_{S^c}(Y))/\prod_i|Y_i|\). If (1) with
\(L_t=\sum_i w_i\) fails infinitely often, the product in (2) is
at most \(H^{-\epsilon/2}\) infinitely often. The
[projective Subspace Theorem, Evertse–Ferretti equation (1.1)](https://arxiv.org/pdf/math/0408381)
applies with \(t-1\) independent forms at each of the fixed
places on the primitive vector \(x\). The projective norm
denominator is \(H^{t-1}\) up to a fixed factor because all
finite-place norms are one. The solutions lie in finitely many
proper linear subspaces. Taking the rational span of rational
points in one such subspace gives a proper rational subspace
containing infinitely many of the vectors \(x\). This contradicts
the choice of the shortest rational dependence. This argument
applies to any fixed \(S\) on the same extracted subsequence.
It needs no independence of the limiting ratios over \(\mathbb Q\).

For scale, the synthetic tuple
\((2^m,2^m+1,-2^{m+1}-1)\) with \(S=\{2\}\) has
\(D_{S^c}=2\log H+O(1)\), and its nonconstant ratio errors are of
order \(H^{-1}\). It saturates the leading two height terms of
(1) with a single real small form. It is an additive example,
with no ordinary tail realization asserted.

## Second-order real forms at a transverse pair

Use the midpoint statistics \(W,\lambda,K,Z,B_4,L_2\) and notation
\(F_j,H_j,G_j,c,\Delta\alpha,\Delta\kappa,\Delta\gamma\) from the
[matched expansion](MULTIVARIATE_POSITIVE_DIFFUSE_EXCEPTION_SIGNED_JETS.md).
The added strength stays bounded. Hence \(K,Z,L_2=O(\eta)\) and
\[
                B_4=\sum_i(d_i^2/m_i)(d_i/m_i)^2
                              \le W\eta^2.
\]
Write \(\beta=\lambda/(2nN)-cL_2\) and
\(\beta_*=\lambda_* /(2nN)\). At the specified simple transverse
pair the physical root equation, to first order, is
\[
  \Delta\alpha_*(W-W_*)+(\beta-\beta_*)+
                         \Delta\kappa_* K+\Delta\gamma_* Z
                          =O(\eta^2).                           \tag{3}
\]
This follows from (2)–(5) of the matched expansion, using the
transverse rate \(O(\eta)\) for \(W-W_*,\lambda-\lambda_*\) and
the above bound on \(B_4\). Because
\(\Im\Delta\alpha_*\ne0\), the real and imaginary parts express
\(W-W_*,\beta-\beta_*\) as two fixed real algebraic linear
combinations of \(K,Z\), up to \(O(\eta^2)\). The coefficient
\(cL_2\) disappears into the effective relative argument scale
\(\beta\).

For clarity, let \(\ell_{j,k}\) be the exact log multiplier
of the tail after separate positive endpoint normalizations
at order \(j\). The normalized coefficients satisfy
\[
 \log X_{j,k}
   =\ell_{j,k}-k\ell_{n,1}
                +\mathbf{1}_{j=N} k[\log(D_N/D_n)-h\log\Lambda].
\]
The matched expansion gives
\(\ell_{j,k}=WF_j(k)+K H_j(k)+Z G_j(k)+O(\eta^2)\) and
\(\log(D_N/D_n)-h\log\Lambda=-\beta+O(\eta^2)\).
Thus \(\log X-\log X_*\) has, up to \(O(\eta^2)\), two
algebraic directions with coordinates linear in \(K,Z\).
Exponentiating and normalizing the monomial terms by \(Y_1\)
shows that \(x/Y_1\) lies within \(O(\eta^2)\) of the reference
point plus the corresponding two algebraic directions. The
latter have first component zero. Of the \(t-2\) small forms,
one can therefore choose at least \(\max(0,t-4)\) annihilating
the first-order directions as well as the reference point.
Use rate two for those and rate one for the rest. Rank smaller
than two only improves this choice.

On the bias boundary let \(\sigma=\lambda_*/W_*\in\{-1,1\}\).
The transverse rate implies \(W-\sigma\lambda=O(\eta)\).
All rows except the aligned signed unit gaps contribute at
least half their curvature to this nonnegative deficit. As
\(|d_i|/m_i\le\eta\) and \(1/m_i\le\eta\) for unequal ordinary
rows, they contribute \(O(\eta^2)\) to \(K\) and \(Z\).
The aligned rows satisfy \(K_i=\sigma Z_i\). Hence
\(K=\sigma Z+O(\eta^2)\), leaving at most one first-order
direction. This gives the additional \(\max(0,t-3)\) rate-two
forms asserted in (1).

## A polynomial-size threshold for the previous height hypothesis

Let \(T\ge3\) bound the number of terms in each of the chosen
polynomials. Write \(\mathrm h_{S^c}(r)\) for the logarithmic
height of the rational part of \(r\) on primes outside \(S\),
as in the [earlier height condition](MULTIVARIATE_DIFFUSE_CLOCK_PRIME_HEIGHT.md#a-height-version-allowing-arbitrarily-many-outside-primes).
The original conclusion of constant minimal-block ratios
continues to hold under
\[
 \mathrm h_{S^c}(X^{a-b})\le\alpha\,\mathrm h(X^{a-b})+B,
 \qquad 0\le \alpha<1/\binom{T}{2},                            \tag{4}
\]
for fixed \(S,B\) and all pairs from each chosen support.
This replaces the much smaller threshold obtained there
from a quantitative near-unit theorem. It also applies when
there is no prescribed real limit, by using coordinate forms
at infinity and omitting the convergence term from (1).

Indeed in alternative 2 enlarge \(S\) by the prime divisors
of the fixed rational coefficients. For \(p\notin S\), at least
two of the \(v_p(Y_i)\) are zero since the tuple is primitive
and \(\sum_iY_i=0\). The sum of pairwise distances between the
valuations is therefore at least twice their sum. Moreover
\[
 \sum_{p\notin S}|v_p(Y_i/Y_j)|\log p
                  \le 2\mathrm h_{S^c}(X^{a_i-a_j}),
 \qquad
 \mathrm h(X^{a_i-a_j})\le\log H+O(1).
\]
Summing yields \(D_{S^c}(Y)\le\binom t2\alpha\log H+O(1)\),
contrary to (1) for small enough \(\epsilon\). Without a real
limit the same proof at infinity can omit a coordinate of
maximal archimedean absolute value, partitioning into finitely
many choices. Inequality (2) without the convergence factor
still holds exactly up to the indicated constants.

One can also work directly with the outside charge of every
subtuple of the support monomials, scaled to a primitive tuple.
If each subtuple of unbounded height has outside charge at
most \((1-\delta)\) times its logarithmic projective height plus
a fixed constant, for fixed \(\delta>0\), the same contradiction
works. Multiplying a fixed subtuple by fixed rational
coefficients changes its height and outside charge by at most
a constant, by the local valuation formula after removing
the minimum valuation at each prime.

## A separate test with freely moving marked primes

For rational terms satisfying \(\sum_{a\in J}t_a=0\)
at an actual profile, take the signed primitive integer tuple
\(Y\) proportional to the terms. Fix a nonempty proper
subset \(I\subset J\), and put
\[
 g_I=\gcd_{a\in I}|Y_a|,\qquad
 H_I=\max_{a\in I}|Y_a|/g_I,\qquad
 \rho_I=\frac{|\sum_{a\in I}Y_a|}{\max_{a\in I}|Y_a|}.
\]
Suppose the partial sum is nonzero and write
\(m_I(p)=\min_{a\in I}v_p(Y_a)\). Then
\[
 \sum_p (m_{I^c}(p)-m_I(p))_+\log p
                          \le \log H_I+\log \rho_I.            \tag{5}
\]
In fact the nonzero integer \(\sum_{a\in I}Y_a/g_I\)
has absolute value \(H_I\rho_I\). It equals the negative
outside sum divided by \(g_I\), giving the displayed
divisibility at every prime with a positive charge.
Any greater certified lower bound on the valuation of the
outside sum may replace \(m_{I^c}(p)\). The primes on which
the test charges can vary with the particular profile.

If the normalized reference partial sum is zero but the actual
one is nonzero, \(\rho_I=O(\eta^\gamma)\). Then the sum of all
marked depths plus \(\gamma\log(1/\eta)\) is at most
\(\log H_I+O(1)\). When the actual partial sum vanishes one
may restrict to minimal actual blocks. The subset gcd makes
the bound independent of any common scaling and can cancel
primes that are large in the full coefficient tuple.

As an exact signed-term control, take an odd integer \(K>1\),
\(A=K(K+1)\), and terms
\((A+1,-A-2,A,-K(K+2))\). Each prime has at least two
minimum-valuation terms. For primes dividing \(K\) the first
pair consists of units, and for all other primes one term
from each pair is a unit. The real sum divided by \(A\)
tends to zero. Yet the first pair sums to \(-1\) and has
gcd one. If the total were zero, the primes of \(K\) would
charge at least \(\log K\) in (5), exceeding the right side
zero. This illustrates the partial-sum test beyond minimum
valuation ties, without identifying such a pattern in an
ordinary factorial collision candidate.

## Combining binomial faces into a strict factorial character

For the selected vanishing polynomials call a prime good if
their nonzero rational coefficients are units there. At a good
prime \(p\), suppose exactly two terms \(c_aX^a,c_bX^b\) of one
polynomial have minimum valuation, and all other terms have
valuation at least \(\delta>0\) higher. The vanishing equation
gives
\[
             \frac{X^{a-b}}{-c_b/c_a}\ \in\ 1+p^\delta\mathbb Z_p .
                                                                    \tag{6}
\]
If there are no other terms the ratio equals one. This conclusion
also follows from any stronger valuation bound on the outside
sum. The pair \((a-b,-c_b/c_a)\) can be combined multiplicatively
with pairs from other vanishing polynomials at the same prime.
An integral combination with exponent vector \(Qe\) and
constant product one proves \(X^{Qe}\in1+p^{\delta_p}\mathbb Z_p\).
Here \(\delta_p\) can be the smallest of the certified depths used,
and negative combination coefficients cause no difficulty for units
congruent to one.

The same gate admits a rational-span implementation. Append to each
exponent difference the valuations of \(|c_b/c_a|\) at the finitely
many coefficient primes. Check if \((e,0)\) lies in the rational span
of these augmented vectors from the available faces at \(p\). There
are only finitely many menus of possible binomial faces before
valuation specialization. For every menu passing the test choose
a rational solution and clear the denominators with a common even
integer \(Q\); use twice a common multiple of the denominators so
that all signed powers are even. The combined constants are then
one exactly. This gives one \(Q\) for the test even if the menus
and depths change from prime to prime and profile to profile.
Coefficient specialization to a fixed core and \(h\) precedes this
construction.

Take \(e\) to be the \(r\)-th forward log difference at a fixed
index of either order, with even \(r\ge4\) and the full difference
contained in the coefficient grid. Set \(Y=X^e=A/D\) in lowest
terms. For a nonempty unequal ordinary tail of bounded strength,
\[
                 0<\log Y\le C_{j,r}W\eta^{r-2}.                \tag{7}
\]
The lower bound is the
[strict factorial character](MULTIVARIATE_DIFFUSE_SYLVESTER_PRIME_HEIGHT.md#strict-factorial-characters).
For the upper bound integrate the \(r\)-th derivative of each
row's log Gamma coefficient over the forward-difference
cube. Its even derivative in the factorial argument \(x\) is
\((r-1)!\sum_{\ell\ge1}(x+\ell)^{-r}\le (r-2)!x^{1-r}\),
by integration of the decreasing summand on \([0,\infty)\).
For \(\eta\le1/2\) all arguments obey \(x\ge jm_i/2\).
The chain factor \(|d_i|^r\) therefore bounds the row by a
constant times \((d_i^2/m_i)(|d_i|/m_i)^{r-2}\), proving (7).
In particular \(A^Q-D^Q\ne0\). For any collection of the moving
good primes that pass (6) for this character,
\[
              \sum_p\delta_p\log p+(r-2)\log(1/\eta)
                         \le Q\log D+O(1).                     \tag{8}
\]
Indeed each \(p^{\delta_p}\) divides the same nonzero integer
\(A^Q-D^Q\), whose size is \(D^Q(Y^Q-1)\). The implied constant
depends on the order, \(Q\), and the bound on \(W\). This gate
has no exact-zero case for the character and does not require
individual binomial ratios to approach their local constants.

The outside-prime and marked-prime bounds identify quantities to
estimate when the contributing primes are unbounded. Unrestricted
nonlifting still requires a general source of enough local depth,
or upper bounds on the reduced heights in the surviving cases.
