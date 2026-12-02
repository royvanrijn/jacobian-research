# Irrational-bias clocks and the two-count nonlifting test

Fix adjacent orders \(n,N=n+1\), \(n\ge2\). At a positive
physical Gaussian contact write
\[
 q_*=\exp[-T_* /(2nN)],\qquad v_*=\exp[-\lambda_* /(2nN)].
\]
The [physical exception theorem](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md)
makes both clocks positive algebraic numbers, with
\(0<q_*<1\) and \(q_*\le v_*\le q_*^{-1}\).
The rational-bias condition is equivalent to multiplicative
dependence of these two specified positive algebraic numbers.

There is an exact finite decision for this multiplicative
dependence from the isolated algebraic clocks, without a
comparison of logarithms. However, the defining Gaussian
resultants and the requirement that both coefficient arrays
come from one positive joint moment law allow multiplicatively
independent clocks at every terminal \(N\ge3\).
Ordinary factorial coefficients impose additional restrictions.

For the [two independent affine count groups](MULTIVARIATE_TWO_COUNT_GROUP_RATIONAL_BIAS.md),
the integer auxiliary and differential rank proof extends to
any supplied algebraic relation between \(\log q_*\) and
\(\log v_*\), including at irrational bias. No conjecture about
when logarithms are algebraically dependent is used.

## A bounded exact search for rational bias

Let \(D\) bound \([\mathbb Q(q_*,v_*):\mathbb Q]\).
For instance, take the product of the degree of the angular
clock polynomial in \(q\) and \(nN\), by the nonzero physical
resultant fiber in \(v\). Let \(U\ge1\) be an integer upper
bound for the Mahler measure of the primitive minimal polynomial
of \(q_*\). Such a \(U\) can be obtained from that polynomial
by coefficient and root modulus bounds. If the bias is rational,
write it as \(A/B\) with \(B>0\), \(\gcd(A,B)=1\) and \(|A|\le B\).
Then \(v_*^B=q_*^A\).

Let \(uB+wA=1\) be an integer Bézout identity. The positive
number \(x=q_*^u v_*^w=q_*^{1/B}\) lies in the same joint field.
Its absolute logarithmic height is \(h(q_*)/B\). Here the
standard height identities follow directly from the product
formula. Multiplication by \(B\) scales each local logarithm
by \(B\), and for an algebraic number of degree \(d\) the
height is \(d^{-1}\) times the logarithm of the Mahler measure
of its primitive minimal polynomial. The latter identity
follows by factoring the minimal polynomial at every place
and applying the multiplicativity of its local Gauss norm
at the finite places.

Write \(P\) for the primitive minimal polynomial of \(x\).
Its degree is at most \(D\), so its Mahler measure is at most
\(U^D\). Each coefficient is at most \(2^D U^D\) in absolute
value by the elementary symmetric expressions in its roots.
Since \(x\ne1\), \(P(1)\) is a nonzero integer. The mean-value
theorem on \([x,1]\) gives
\[
  1-x\ge M^{-1},\qquad M=\frac{D(D+1)}2\,2^D U^D.
\]
Consequently \(B\le M|\log q_*|\). For the ordinary contact
range \(T_*\le12\), the bound \(B\le 6M/(nN)\) uses no
transcendental approximation. At any positive contact
one can also use \(B\le M(q_*^{-1}-1)\) and a
rational upper bound for the right side. Enumerate these
denominators and test the algebraic equalities \(v_*^B=q_*^A\)
for \(|A|\le B\). This handles even the case where both clocks
are algebraic units. A pair of prime-adic valuation rows of
rank two gives a cheaper certificate of independence when
available, by applying the two valuations to any proposed
multiplicative relation.

This is an exact classification of the rational-bias members
of any isolated contact list. It does not decide the algebraic
dependence of the logarithms in the irrational-bias members.

## Multiplicatively independent clocks in the linked moment model

Let \(U,V\) be positive random variables. Normalize each
polynomial \(\mathbb E[(U+zV)^j]\) by its constant coefficient.
Its binomial-stripped coefficients are the first \(j\) moments
of the positive ratio \(R=V/U\) under tilt by \(U^j\).
There are bounded positive joint laws with rational atoms
and masses for which the associated Gaussian reference
pair has multiplicatively independent physical clocks.

For an explicit transverse example take \(n=2,N=3\),
\(q_*=19/20\), \(v_*=20/21\), \(h=0\). Set
\[
 \begin{split}
 Q_2(z)&=1+q_*^{-3}z+z^2,\\
 Q_3(z)&=1+2q_*^{-4}v_*^{-1}z+2q_*^{-4}v_*^{-2}z^2
                         +v_*^{-3}z^3 .
 \end{split}
\]
With \(H_j(q,z)=\sum_k[z^k]Q_j\,q^{(nN/j)k(j-k)}z^k\),
one has \(H_2(q_*,z)=1+z+z^2\) and
\(H_3(q_*,v_* z)=(1+z)(1+z+z^2)\).
The pair is in the physical cone since \(q_*<v_*<1\).
Independence follows from the valuations at \(19\) and \(7\).
For \(x=q/q_*\), the two reciprocal quadratics on the
contacting branches have middle coefficients \(x^3\)
and \(2x^4-1\). Their upper root arguments differ to
first order at \(x=1\) by a derivative \(5/\sqrt3\),
using the cosine formula for a reciprocal quadratic.

To realize the same-law condition, use the four ratio
nodes \(1/16,3/16,1,4\). For the order-two tilted weights
\(\alpha_i\), set the last to \(1/24\) and solve the
remaining \(3\times3\) Vandermonde system for moments
\((1,q_*^{-3}/2,1)\). For order three, solve the
\(4\times4\) system for the weights \(\beta_i\) and
moments \((1,2q_*^{-4}/(3v_*),2q_*^{-4}/(3v_*^2),v_*^{-3})\).
All weights are strictly positive by the exact rational
[checker](verify_multivariate_irrational_bias_clock_boundary.py).
Let \(R_i\) be the nodes and set \(U_i=\beta_i/\alpha_i\),
\(V_i=R_iU_i\), with base masses proportional to
\(\alpha_i/U_i^2\). The normalized \(U^2\)-tilt
has weights \(\alpha_i\); the \(U^3\)-tilt has weights
\(\beta_i\). This proves the claimed exact linkage.

For scope, the same obstruction occurs at every terminal.
Use the [positive-law consecutive collision](MULTIVARIATE_POLYA_FREQUENCY_DECONVOLUTION.md#a-collision-with-the-ordinary-upper-law-and-signed-quotient)
at \(n,N\), whose two tilted ratio laws have positive
densities on \((0,\infty)\). Its nonreal common root gives a
common quadratic \(H\) of the real normalized parent polynomials.
The two truncated moment vectors lie in the interior of the
convex hull of the rational moment curve
\[
                         t\mapsto (t,t^2,\ldots,t^j),
                   \qquad t\in\mathbb Q_{>0}.
\]
Indeed each vector lies in the closed convex hull by discrete
approximation, using its finite moments including order \(j\).
A proper supporting hyperplane at the vector would define a
nonzero polynomial nonnegative on \(t>0\) with zero expectation.
Positive density gives strict expectation for such a polynomial.
The elementary finite-dimensional convexity fact that a convex
set and its closure have the same interior follows by choosing
and perturbing the vertices of a simplex containing an interior
point. This proves interior membership for the hull itself.

Normalize \(H\) and its two cofactor polynomials to constant
term one. Perturb their coefficients to rationals, preserving an
irreducible real quadratic \(H\) and keeping the binomial-stripped
moment vectors of the products in the same interiors. For the
resulting rational pair \(P_n,P_N\), undo the Gaussian multipliers
and the physical \(v_*\)-rescaling to define \(Q_j\), so
\(H_n(q_*,z)=P_n(z)\) and \(H_N(q_*,v_*z)=P_N(z)\).
When \(q_*,v_*\) are close enough to one, this keeps both moment
vectors in their interiors. Choose \(q_*=(p-1)/p\),
\(v_*=(r-1)/r\) for sufficiently large distinct primes \(p<r\).
These choices are independent by the \(r\)-valuation and then
the \(p\)-valuation, with \(q_*<v_*<1\).

To realize the rational moment vectors, choose finitely many
rational nodes whose convex hull contains each moment vector in
its interior in the corresponding order. Such finite node sets
exist by taking finite supports for the vertices of a small
simplex about each vector. Replace both node lists by their
union. Assigning a sufficiently small positive mass at each
node still leaves an interior residual vector after removal of
that mass and normalization. Hence both vectors admit strictly
positive probability weights on the union. Those weights can be
chosen rational by solving the rational linear equalities for
the moments and using density of the rational points in their
affine solution spaces. With these \(U^n\) and \(U^N\) ratio
weights \(\alpha_i,\beta_i\), the same recipe
\(U_i=\beta_i/\alpha_i\), \(V_i=R_iU_i\), base masses proportional
to \(\alpha_i/U_i^n\) proves the same-law linkage for all \(N=n+1\).

These examples concern the Gaussian defining equations for
rational linked positive moment arrays. They supply no ordinary
factorial core exhibiting an irrational-bias contact.

## Effective two-count exclusion given a relation between logarithms

Use precisely the affine template, balance equations, independent
strength and bias directions, and full joint divisor rank of the
[two-count theorem](MULTIVARIATE_TWO_COUNT_GROUP_RATIONAL_BIAS.md).
Suppose an exact nonzero polynomial relation over \(\mathbb Q\)
between \(\log q_*\) and \(\log v_*\) is supplied for the specified
positive physical contact. Then there is a computable contact
neighborhood and height cutoff excluding ordinary collisions
uniformly in both integer counts. This includes irrational bias,
multiple reference roots, and vanishing shares of either count
group. For a relation over \(\overline{\mathbb Q}\) it suffices to
supply an exact rational relation, obtainable by multiplying its
conjugates over a finite number field.

Write \(p_a=u r_a\), \(u=1/M\), and let \(p_{1,*},p_{2,*}\) be the
two limiting count fractions. They are invertible rational
linear combinations of the two logarithms. At least one of
them is transcendental by Hermite–Lindemann and \(0<q_*<1\).
Enlarge a number field \(K\) to include the central algebraic
coefficients of the reference arrays. Factor the supplied
relation in \(K[P_1,P_2]\) after this change of coordinates.
Precisely one irreducible factor \(f\) vanishes at the two
count fractions. If two did, the intersection of coprime
plane polynomials would make both coordinates algebraic.
The nonvanishing factors can be detected by certified interval
evaluation, identifying the remaining factor effectively.
The entire evaluation kernel on \(K[P_1,P_2]\) is \((f)\):
it is a height-one prime because the transcendence degree is
one. Thus exact field operations for the specialized fractions
use the fraction field of \(K[P_1,P_2]/(f)\).
This is the coefficient-field argument of the
[opposed two-clock theorem](MULTIVARIATE_OPPOSED_TWO_CLOCK_DEPENDENCE.md)
and its [effective formulation](MULTIVARIATE_OPPOSED_EFFECTIVE_RATIONAL_CONTACTS.md#effective-exclusion-given-a-relation-between-irrational-bias-clocks).

In the common-height two-count coordinates, the row log
series \(L_{j,k,g}(u)\) have rational coefficients and
are \(O(u)\). Center the clocks in rational linear
coordinates \(W,V\) around \(p_{1,*},p_{2,*}\). At \(u=0\),
constant exponentials are algebraic by the specified
clocks and the remaining exponential depends on \(W,V\)
only. For \(a\ge1\) the order-\(u^a\) coefficients after
exponentiation are polynomials of total degree at most
\(a\) in the two central count fractions over \(K[[W,V]]\).
Before exponentiation each exponent coefficient at
positive \(u\)-order is affine-linear in the fractions,
so every product forming the order-\(u^a\) coefficient
contains at most \(a\) such factors. Resultants, minors,
and division by coefficient units with constant term
independent of the fractions preserve this bound.

Lift \(u^aP_1^iP_2^j\) to \(U_0^{a-i-j}U_1^iU_2^j\) in
the parameter ring for the two Weierstrass preparations.
Specialization uses \(U_0=u\) and \(U_\ell=u p_{\ell,*}\).
The central angular and physical regularity and the resulting
finite analytic remainder algebra are unchanged from the
[two-count construction](MULTIVARIATE_TWO_COUNT_GROUP_RATIONAL_BIAS.md#a-polynomial-constraint-on-the-integer-count-branches).
For a polynomial \(J(M,r_1,r_2)\) of degree at most \(D\),
its cleared expression \(J^\sharp=u^D J(1/u,p_1/u,p_2/u)\)
has count-fraction degree at most \(D\) before division.
Its remainder at order \(u^a\) consequently has degree
at most \(D+a\) in the two central placeholders.
Use a degree-compatible monomial order to reduce these
coefficients modulo \(f\). The remaining monomials
through degree \(m\) number \(O(m+1)\), since the multiples
of the leading monomial of \(f\) have been discarded.
Enforcing vanishing through order \(2D-1\) therefore gives
only \(O(D^2)\) rational linear constraints against
\(\binom{D+3}{3}\) unknowns, with constants independent
of \(D\). This produces the same nonzero integer \(J\).
Its value on actual nearby ordinary common points is
\(O(u^D)\), hence vanishes for sufficiently large \(M\).

The [Ax rank contradiction](MULTIVARIATE_TWO_COUNT_GROUP_RATIONAL_BIAS.md#excluding-all-branches-with-a-positive-count-fraction)
after adjoining \(J\) uses only the divisor rank, independent
linear clock directions, and the positive limiting strength.
It does not use any arithmetic hypothesis on the bias.
It therefore excludes every convergent Puiseux branch of
the finite preparation algebra surviving \(J=0\) and all
the common-factor minors. Thus their ideal is the unit ideal
over \(\mathbb C((u))\). Linear rank descent gives a unit
representation over \(\operatorname{Frac}(K[P_1,P_2]/(f))((u))\).
The
[finite Laurent-jet search and contour bounds](MULTIVARIATE_TWO_COUNT_GROUP_RATIONAL_BIAS.md#computing-a-neighborhood-and-height-cutoff)
work over this computable coefficient field. Any nonzero
denominator remains nonzero after specialization, so a
positive lower bound for its modulus is computable by
interval refinement. The analytic error and the integer
threshold then give the claimed neighborhood and cutoff.

Consequently any surviving accumulation at irrational
bias in this template requires the two specified clock
logarithms to be algebraically independent. The condition
is necessary for accumulation. It is not a proof of
nonlifting at independent logarithms.

## Exact replay

From the repository root run

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_irrational_bias_clock_boundary.py
~~~

The checker verifies the exact four-atom moment data,
the clock identities and the valuation and transverse
obstructions in the terminal-three linked example.
The bounded dependence search and the count argument
are proved in the text.
