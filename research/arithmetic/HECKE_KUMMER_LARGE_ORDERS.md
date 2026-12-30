# Large coordinate orders on the 431 surface

Use the [unit rows](HECKE_KUMMER_ORDERS.md), writing \(G_B\) for the group of the
factor \(B=E,A\) on a given row and \(m_B\mid n_B\) for its invariant factors.
A disk means a whole residue disk in the smooth model of the Kummer surface.
Call it missed if it is not contained in the closure of the rational points.

**Theorem (Large coordinate orders).**
For every fixed \(\eta>0\) and every sufficiently large prime \(p\),
every ordinary disk with at least one coordinate of order \(>p^{1/2+\eta}\)
is contained in the closure of the rational points.

Two ingredients enter the proof. If one can divide a smaller invariant
factor by a suitable divisor, we can prescribe divisible points and
then reach them from a direction through the origins. Otherwise the
number of distinct prime factors of each smaller invariant factor
is small. We will compare the two rows directly in this case.

## The graph on opposite rows

Use the shifted coordinates \(X,q\) of the [graph involution](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction), with cubic polynomials
\[
  F_0(X)=X^3+gX^2+hX+f,\qquad P(q)=q^3+hq^2+gfq+f^2.
\]
Write \(B=E\times A\), using the abscissae \(X,q\). The ordinate
of the second curve is scaled over the geometric field so its square
is \(P(q)\). The graph \(G_*\) acts on abscissae by
\[
 W=(q+X^2+gX+h)/(Xq-f),\qquad
 X'=qW-X-g,\qquad q'=fW.
\]
Consequently
\[
             XX'=q+q'+h,\qquad qq'=f(X+X'+g).                 \tag{I}
\]
These identities follow by substitution on the generic point.
Conversely they determine the outputs wherever \(Xq\ne f\).

**Lemma (Opposite rows).**
For sufficiently large primes let \(B_+, B_-\) be the two finite
groups of pairs on opposite unit twists. There exists a subgroup
\(\Lambda\) of \(B_+\times B_-\), containing \(2B_+\times2B_-\)
and surjecting to both sides, with the following property.
For subgroups of index prime to \(p\), say \(U\le B_+\), \(V\le B_-\) invariant by the two
individual negations one has
\[
 p^{-2}\#\{R\in U\ {\rm ordinary}:G_*R\ {\rm ordinary\ on\ }-
                                 \ {\rm in}\ V\}
     =\tfrac12\Pr_{\Lambda}(R\in U,\ R'\in V)+O(p^{-1}).          \tag{II}
\]
The estimate extends by linearity to given linear combinations of
such indicators, with the error multiplied by the product of the
two sums of absolute coefficients. The probability is uniform on
\(\Lambda\). In particular, conditional on any supported pair
of mod-two cells the two variables are independent uniform.

*Proof.* First work in characteristic zero. Let \(D\) be the genus-two
gluing curve of the [ordered fibre construction](HECKE_KUMMER_TWISTS.md#the-ordered-fibre) with its map \(\rho:D\to B\).
Its image is the curve \(Xq=f\) on the product, since the two
abscissae there and the ordinates recover its parameter and ordinate
on the common open. In fact given \(Xq=f\) away from poles and zeros,
the ratio of the two elliptic ordinates gives the parameter on \(D\)
by the displayed formulas there. Let \(J=JD\), let
\(\psi:J\to B\) be the pushforward pair and
\(\phi:B\to J\) its dual. They have degree four and their two
composites are multiplication by two by the [gluing calculation](HECKE_KUMMER_GLUING.md#two-explicit-curves). Use the
odd embedding \(j:D\to J\) subtracting the degree-one class
\(\Theta\) of three marks in the first cubic orbit minus a
hyperelliptic fibre. Indeed twice the class is a hyperelliptic
fibre, and the sum of the three marked images on each elliptic
curve is zero. Thus \(\psi j=\rho\).

On the open where the abscissae are ordinary consider the lifts
\(R=(P,Q)\) and \(R'=(P',Q')\) in \(B\) of an input-output pair
for (I). Of the choices of signs retain those satisfying
\[
                  R+R'=\rho(D_1),\qquad R-R'=\rho(D_2).
\]
Here \(D_i\) denote points of the gluing curve. We check that
exactly one choice of the sign of \(Q'\) works generically for
each choice of the other three. Put \(X_\pm=X(P\pm P')\) and
\(q_\pm=q(Q\pm Q')\). The addition formula gives
\[
\begin{aligned}
 X_+X_-&=\frac{(XX'-h)^2-4f(X+X'+g)}{(X-X')^2}
         =\frac{(q-q')^2}{(X-X')^2},\\
 X_++X_-&=\frac{2((X+X')(XX'+h)+2gXX'+2f)}{(X-X')^2}.
\end{aligned}
\]
The corresponding product on the other curve is
\(q_+q_-=f^2(X-X')^2/(q-q')^2\), and its sum has numerator
\(2((q+q')(qq'+gf)+2hqq'+2f^2)\) over \((q-q')^2\).
Consequently (I) gives equality of the unordered pairs
\(\{X_+,X_-\}=\{f/q_+,f/q_-\}\). The entries are generically
distinct by the addition formula, so the sign of \(Q'\) is forced.

This signed graph is geometrically irreducible. Over the geometric
abscissa plane it is obtained by adjoining the three square roots
of \(F_0(X), P(q), F_0(X')\). They are independent since the third
has an odd pole along \(Xq=f\), where the other two are units
at the generic point. Indeed the numerator of \(W\) is
\(F_0(X)/X\) there. The forced fourth sign and \(D_1,D_2\) are
rational over this extension by uniqueness, and the signed graph
is defined over \(\mathbb Q\) using the actual curves. Therefore
\[
                \phi R=j(D_1)+j(D_2).                          \tag{III}
\]
The difference lies in \(\ker\psi\) by construction, hence is
a constant rational two-torsion point. There is no nonzero such
point since a nonzero class of \(J[2]\)
is a pair of marks and the two cubic orbits contain no stable pair.

Conversely the surface (III) over \(D\times D\) is geometrically
connected, hence integral since it is finite étale over a smooth
surface. Indeed its restriction to \(D\times\{D_0\}\) over the
geometric field is connected by the character criterion for
\(\phi\) and the isomorphism
\(j^*:\operatorname{Pic}^0(J)\to\operatorname{Pic}^0(D)\).
Each component would surject onto the base. The signed graph is
birational to this surface. The map into (III) just constructed
has a rational left inverse \(R'=\psi j(D_1)-R\) on its image,
and that image is dense by equal dimensions. This proves the
graph identities also in the reverse direction on a common dense open.
Replacing \(R'\) by \(-R'\) exchanges the two \(D_i\), and
simultaneously negating both \(R,R'\) negates both \(j(D_i)\).
The open can be taken stable under these symmetries.

Spread out and use the twist in which the first row is rational.
Call the resulting objects \(B,J,D\) again and write \(\sigma\)
for Frobenius. The same proof applies to this common twist by the
sign compatibility. Now \(B_+=B(\mathbb F_p)\) and
\(B_-=\ker(1+\sigma:B(\overline{\mathbb F}_p)\to
B(\overline{\mathbb F}_p))\). Frobenius on the second variable
has sign minus, so \(D_2=\sigma D_1\) and
\(D_1\in D(\mathbb F_{p^2})\). Thus the signed graph over these
rows identifies with
\[
      R\in B_+,\quad D_1\in D(\mathbb F_{p^2}),\quad
      \phi R=(1+\sigma)j(D_1),\quad R'=\psi j(D_1)-R.
\]
For each ordinary mixed-sign input there are generically two
signed choices of \(R'\), differing by simultaneous negation.
All discarded loci on either surface have \(O(p)\) relevant points. On the graph they are bounded-degree curves over the geometric field
and the sign-twisted descent gives curves over \(\mathbb F_p\).
For (III) use descent exchanging \(D_1,D_2\), or embed equivariantly
in fixed projective space and apply a bounded-degree curve point
bound. Explicitly one may use the Segre embedding on the two
\(D\)-factors and the product with the embedding of \(B\), so that
the descent is a linear change after choosing a basis fixed by the
semilinear involution. This gives the same bound even if individual
components are not defined over the residue field.

Consider the finite group
\[
 C=\{(R,I)\in B_+\times J(\mathbb F_{p^2}) :
                           \phi R=(1+\sigma)I\},
 \qquad (R,I)\longmapsto(R,\psi I-R)\in B_+\times B_-.
\]
The image \(\Lambda\) contains \((2R,0),(0,2R')\) using \(I=\phi R\)
or \(I=\phi R'\), respectively. Both projections are onto since
the norm \(1+\sigma:J(\mathbb F_{p^2})\to J(\mathbb F_p)\)
is surjective. Indeed this isogeny is onto geometrically and
applying \(1-\sigma\) shows any preimage of a rational point
is \(\mathbb F_{p^2}\)-rational. Likewise \(1-\sigma\) surjects
onto the anti-invariants. For the second projection, solve
\((1-\sigma)I=\phi R'\), put \(R=\psi I-R'\), and check
\(\sigma R=R,\ \phi R=(1+\sigma)I\). By the norm statement
\(|C|=|B_+|\,|J(\mathbb F_{p^2})|/|J(\mathbb F_p)|
=|J(\mathbb F_{p^2})|\), using isogeny.

Take \(C_0\le C\) satisfying the two subgroup conditions of
(II). The projection to \(I\) has fibres of cardinality \(e\le4\)
over a subgroup \(K\) of \(J(\mathbb F_{p^2})\).
Its index is prime to \(p\) when the two given indices are.
Indeed \([J(\mathbb F_{p^2}):K]=e[C:C_0]\).
By the [Lang subgroup count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups) over \(\mathbb F_{p^2}\)
on the Abel–Jacobi curve, since \(j^*\) is an isomorphism,
\[
 e\,\#\{D_1\in D(\mathbb F_{p^2}):j(D_1)\in K\}
        =(p^2+1)|C_0|/|C|+O(p).
\]
Divide by two for the two lifts. Invariance by the individual
negations is needed since the resolved graph chooses signs modulo
simultaneous negation and these need not agree with the auxiliary
choices in the signed graph. This proves (II). \(\square\)

## The reduction for large orders

Here \(L=\log p,\ l=\log L,\ J_\sigma=m_{E,\sigma}m_{A,\sigma}\).
Call a residue disk available when the entire disk is in the closure
of rational points. It suffices to approximate its dense open part.
Any rational operation defined on the disk continues to act on this
closure by continuity. Rational approximations can be restricted to
the domain by first restricting local targets there.

Use the [ordinary pairs and exceptional
lines](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction)
on the smooth model. Write \(T\) for the matched translation of that
pencil and \(G_*\) for the graph involution there. For each fixed rational
automorphism here, exclude finitely many primes to extend it and its
inverse to the smooth model.

First obtain all non-axis disks on the exceptional line \(E_{00}\)
over the origins. There is a row on which both orders are prime
to \(p\). Indeed by Hasse a divisible order must equal \(p\), and traces
on the same row are congruent modulo four by the four-torsion
isomorphism, so opposite anomalies are impossible. By Hasse–Weil
choose a parameter on \(T(E_{00})\) on this non-anomalous row,
away from poles and ramification. The geometric connectedness
and bounded genus are in [Three curves over the exceptional line](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line). Choose a rational lift with both formal tests
nonzero as there. To see the disk assertion, on that rational twist the two
points multiplied by their own orders generate dense subgroups of
the respective formal kernels by the logarithm. Independent multiples on the common rational
twist fill the entire ordinary residue disk of this pair. Applying
\(T^{-1}\) gives a whole direction disk at \(E_{00}\), and scalars
prime to \(p\) act on the two odd parameters there with arbitrary
nonzero ratio modulo \(p\). Hence all such disks are available,
and so are the disks of **all ordinary parameters** of
\(T(E_{00})\), including those on an anomalous row.

On ordinary
pairs, missed disks are stable under independent unit scalars and
under taking any scalar preimages which reduce to ordinary points
and have multipliers prime to \(p\). In arguments using \(G_*\)
and \(T\) before proving availability of the other directions,
one may restrict to the common ordinary opens and their inverses,
with bounded-degree curve exclusions. In the Bessel argument
we use the missed indicator on the whole
resolved surface, which is exactly invariant by \(T\).

For each fixed \(\eta>0\), suppose some ordinary missed pair
has a coordinate order \(k>p^{1/2+\eta}\). Then for either
prescribed target row, holding the other coordinate fixed,
varying this one through generators and applying \(T\) has the
following Lang count. Impose subgroup conditions on both outputs
jointly of indices \(b_E,b_A\) supported on primes \(>C\), for
a sufficiently large fixed \(C\). Before bounded exclusions the
count on the normalization of the four-sheeted fixed-line cover is
\[
  \frac{(p+1)\varphi(k)}{N b_E b_A}+O(2^{\omega(k)}\sqrt p),       \tag{IV}
\]
where \(N\) is the order of the input group varied. If the input has order \(p\),
omit the generator test and exclude the identity. This changes
the displayed main term by \(O(1)\).

Apply the fixed-line calculation of [Varying just one coordinate](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate), including the extension to split
cubics of [Connecting scalar translates on both signs](HECKE_KUMMER_DENSITY.md#connecting-scalar-translates-on-both-signs).
We explain why one can insist on the chosen output row even for
even input index. Write \(z\) for the varying first abscissa and
\(z',v'\) for the two outputs under \(T\). The three cubic
squareclasses in question satisfy
\(G(v')=G(v_0) F(z')/F(z)\), and \(z',v'\) are nonconstant.
The double covers of the \(z\)-line defined by \(F(z),F(z')\)
are geometrically independent, by nonexistence of a rational
parametrization of either elliptic curve. Over the first double
cover the second is **ramified**. Indeed its branch set downstairs
has at least four points since its normalization maps nonconstantly
to an elliptic curve. If it were contained in the four branch
points of \(F(z)\), the two sets would coincide, contradicting
independence on the geometric projective line. Twisting the two
covers separately to the given input and chosen output signs
does not affect these geometric statements. A ramified degree-two
map onto an elliptic curve has injective pullback on its Jacobian
(by the étale double-cover test). Thus the Lang count on the input
subgroup alone has the exact main term even for even index.

Include the two outputs together. The three maps
on the double square-root cover are odd for the three distinct
nontrivial characters of the two signs. Thus mixed push-pulls
vanish. The diagonal is \(2,D_2,D_3\) with both \(D_i<C\)
uniformly bounded. The input map is ramified as just proved.
Consequently any character relation must vanish on the two
output factors by pushing forward, then vanish identically.
At an additional fixed prime \(r\le C\) a subgroup test on one
output of index \(b\) has the corresponding upper bound from
(IV), with main term multiplied by \(O(1)/b\). At most
\(4D_2^2D_3^2\) characters can be lost. In using this upper
bound together with exact inclusion-exclusion tests at the
primes \(>C\), note that the possible component count and the
offset depend only on the tests supported at the small primes,
by coprimality. When imposing a small-prime test, one may also
drop the input generator condition and small-prime restrictions
on the input, but this could lose a totient factor. Instead
keep inclusion-exclusion at all primes, separating the finitely
many input primes \(\le C\) first. Their main terms can be
bounded in absolute value at a constant cost. All subgroup
indices tested must be prime to \(p\). On an anomalous factor
ordinary inputs and outputs already have full order.

For the two signs together,
\[
                 J_+J_-\ll p l^4/L^2.                         \tag{V}
\]
Indeed for either curve the smaller invariants \(m_+,m_-\)
have gcd at most two and both divide the coefficient of Frobenius
in a basis \(1,\omega\) of its endomorphism order over the
residue field. Divisibility follows from factoring
Frobenius minus or plus 1 through multiplication.
Thus their least common multiple squared divides
\((a_p^2-4p)/\operatorname{disc}(\operatorname{End}_{\mathbb F_p})\).
Use the discriminant lower bound of [Schoof as applied to this pair](HECKE_KUMMER_TWISTS.md#the-simultaneous-count).
Both curves are non-CM by multiplicative reduction. In the
supersingular case at \(p>3\), trace zero gives \(m_\pm\mid 2\)
directly.

### Prescribing divisible reductions

Choose a sign. For each of its two factors choose
\(d_B\mid m_B\), prime to all primes \(\le C\), with
\(d_B\le p^{\eta/16}\), allowing \(d_B=1\).
We claim the missed input is impossible if
\[
                      J_\sigma/(d_Ed_A)\le\sqrt p/L^2.           \tag{VI}
\]
Put \(z=c\log p\) with small fixed \(c>0\) depending on \(\eta\)
and
\[
             w_B=d_B\prod_{\substack{C<r\le z\\r\mid n_B}}r .
\]
Then \((w_Ew_A)^2\le p^{\eta/2}\) by taking \(c\) small.
Anomalous factors require no subgroup tests below. An ordinary
point already generates and \(w_B=1\) there. Using (IV) impose on each
output that it be of the form
\(w_B U_B\), where \(U_B\) has order \(k_B\mid n_B\) equal to
the full exponent at all primes \(>C\) and with \(n_B/k_B\)
bounded by a fixed constant. Here is the count. Membership in
\(w_BG_B\) has index at most \(w_B^2\). At \(r>C\), writing
\(b=v_r(n_B)\) and \(a=v_r(w_B)\), if \(a\ge b\) every image
allows a full-order preimage at \(r\). Otherwise exclude
\(w_BG_B[n_B/r]\), of relative index at least \(r\).
This is exactly the test that the image have full exponent on
its \(r\)-primary image group. CRT permits independent lifts.
The loss by all these exclusions is accounted for by
inclusion-exclusion, retaining a fraction at least
\(\prod_{r\mid n_E n_A}(1-1/r)^2\gg l^{-2}\) of the main term.
The total error is \(\sqrt p\,p^{o(1)}\). At \(r\le C\)
exclude orders deficient by at least \(r^D\), costing at most
\(O_C(r^{-D})\) of that remaining main term plus the same error.
Indeed the offending subgroup has index at least \(r^D\) when the
test is applicable. The statement about small-prime offsets after
(IV) allows the same retention fraction at the large primes.
Choose \(D\) sufficiently large. This supplies both preimages.

Now on the initial direction curve \(T(E_{00})\) use the
connected [direction count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups) on
\[
               K_B=\langle U_B\rangle+G_B[d_B].
\]
Since \(d_B\mid m_B,\ d_B\mid k_B\), this has size \(k_B d_B\).
The index product is \(\ll\sqrt p/L^2\) by (VI).
The quotient by \(G_B[d_B]\) is cyclic of order \(k_B/d_B\).
At each prime \(r\) where \(r^{1+v_r(w_B/d_B)}\) divides this order,
exclude coefficients in that quotient divisible by
\(r^{1+v_r(w_B/d_B)}\) relative to \(U_B\). These exclusions
ensure that some multiple of the parameter point gives \(w_B U_B\).
Use a multiplier divisible by \(d_B\), solving the remaining
coefficient congruence modulo \(k_B/d_B\). On an anomalous factor
all ordinary points already generate, and the multiplier can be
taken prime to the characteristic.

Apply inclusion-exclusion for the fixed primes \(r\le C\), then
subtract the other bad events individually with these fixed tests
still imposed. The relative loss from those latter events on both
sides together is
\[
        \le 2\sum_{r>C}r^{-2}
               +\frac{\omega(n_E)+\omega(n_A)}z <1/2
\]
for large fixed \(C\) and then large \(p\). The error
\(O_C(\sqrt p L)\) is negligible by (VI). The ordinary parameters
obtained have whole disks available. Hence so do both output
coordinates together, contradicting the original missed input
after undoing \(T\) and the unit scaling.

For the remaining case assume no (VI). Both \(J_\sigma\)
then satisfy
\[
           \sqrt p/L^2 < J_\sigma\ll\sqrt p\,l^4
\]
by (V). Each \(m_B\) has product of prime powers supported on
\(C<r\le p^{\eta/32}\) at most \(L^4\), else multiplying the
prime factors successively with multiplicity gives a divisor
between \(L^4\) and \(p^{\eta/16}\), which would give (VI).
In particular
\[
        \omega(2m_B)=O_\eta(l/\log l),\qquad
        2^{\omega(2m_B)}=L^{o(1)}.                            \tag{VII}
\]
Anomalous orders are impossible here, by the elementary
opposite-sign bound. Indeed if one order is \(p\), the
smaller factors for that curve are one and at most three, using
\(\gcd(p+2,p-1)\) on the opposite row. For the other curve at
least one smaller factor is \(O(p^{1/4})\) by the same Frobenius
discriminant calculation. Then (VI) already holds with both
divisors one.

### Removing the cyclic primes in mean

Work in case (VII). On each full product group let \(b_\sigma\)
be the missed indicator, extended to zero outside ordinary pairs.
It is invariant under separate unit scalars and both negations.
For each factor split off the primary components at the primes
dividing \(2m_B\), called the retained part. All omitted primary
groups are cyclic. For an omitted prime \(r\) on one factor and
\(r^j\mid n_B\) use the centered test
\[
             g_{r,j}={\bf1}_{r^j G_B}-r^{-j}.
\]
It is supported in the sense of extension by zero off this row
and off the ordinary set. Let \(g\) be the sum of these tests
for the two factors on the chosen row. Within that row the
variance under uniform measure before ordinary exclusions is
\(O(l)\). Distinct primes on a factor and the two factors are
independent, and the sum of covariances at one prime is
\(O(\sum_{j\ge1} j r^{-j})=O(1/r)\). There are \(O(L)\)
tests in total.

We claim that
\[
                   |\mathbb E_{B_\sigma} b_\sigma g|\ll L^{-1/5}.
                                                                    \tag{VIII}
\]
To see this use the indicator of unavailable disks on the full
resolved surface, invariant under \(T\). The functions \(g\)
descend to that surface since simultaneous signs do not matter.
Replacing the average on the row by the sum over the surface
divided by \(p^2\) costs a factor comparable to one (each ordinary
image has two lifts). Take \(N=\lceil L^{1/2}\rceil\).
There are \(p^2+O(p^{3/2})\) points on the surface, by counting
the rows and the exceptional sets. We have
\[
 p^{-2}\sum_{x\in X(\mathbb F_p)}g(x)g(T^i x)=O(p^{-1/2+o(1)})
       \quad (1\le i\le N).
\]
Indeed for two individual terms fix the input coordinate not
tested by the first. Apply the fixed-line curve argument to
\(T^i\), with its chosen output sign and one output subgroup.
The nonconstancy argument for \(T\) works unchanged for this
power. The limiting specialization still acts as the identity,
and the generic translation is nonzero since on a geometric
finite branch it acts by \(i\) times a nonzero constant, with
\(i<p\). All degrees and genus bounds, including the number
of ordinary exclusions, are \(O(C_0^i)=p^{o(1)}\) for a fixed
\(C_0\), by composing bounded-degree formulas. For a fixed line
one may take a reduced formula for the composite. The map \(T^i\) is regular
on the smooth surface and the rational formulas in the two
abscissae descend to the plane. Reduced coprime numerators and
denominators have no common line, and the nonconstant outputs
exclude any identically vanishing denominator.

In the two-output count here (one input and one translated
coordinate), any geometric character relation forces the input
character to be killed by two, by the diagonal push-pull with
first degree two. Its order is odd and hence the input component
of the relation is trivial. Thus the geometric monodromy is the
product of the full input quotient with the geometric image for
the output alone, and possible Frobenius offsets concern only
the output. The count imposing the input subgroup is consequently
\(r^{-j}\) times the output-only count, with error
\(O(p^{1/2+o(1)})\) uniformly on the fixed line. Here the number
of components is bounded by the square of the output map degree
as in the [fixed-line estimate](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate). Centering cancels the main terms. Sum over the
other coordinate and the \(O(L^2)\) pairs of tests. This proves
the correlation estimate. By averaging \(g\circ T^i\) over
\(1\le i\le N\) and applying Cauchy–Schwarz against the invariant
indicator, the squared bound is \(O(l/N)+p^{-1/2+o(1)}\).
This gives (VIII).

Conditional on the retained parts, the indicator depends on the
other coordinates only through their independent valuations in
the cyclic groups, by unit invariance. In each valuation it is
nonincreasing as divisibility increases, by closure under
preimages. Setting it to zero on nonordinary inputs respects
this monotonicity since the omitted primes are odd. For a
zero-one decreasing function of a single valuation, its variance
is at most the negative covariance with the sum of the centered
tests at that prime. If nonconstant it is itself one minus a tail
indicator, and all other tail covariances are nonnegative.
By the variance inequality for independent variables,
conditionally on the retained parts,
\[
 \mathbb E\,\operatorname{Var}(b_\sigma\mid\text{retained})
       \le -\mathbb E b_\sigma g \ll L^{-1/5}.
\]
For completeness the variance inequality follows by revealing
the independent coordinates one at a time and using Jensen on each
martingale difference to bound its squared mean by the expected
variance in that coordinate with all others fixed. Thus rounding
the conditional mean to zero or one changes \(b_\sigma\) in
\(O(L^{-1/5})\) of the row.

### The two rows cannot support a substantial missed set

The rounded function depends only on the cyclic subgroup generated
by the retained point on each side, since this is precisely its
unit orbit label. Write \(n'_B\) for the retained exponent, \(d\)
for its ratio to the retained point order. Under uniform measure
\[
 \mathbb E d^{1/2}\le
         \prod_{r\mid 2m_B}(1-r^{-1/2})^{-1}=L^{o(1)}
\]
by (VII), since \(r^j\mid d\) has probability at most \(r^{-j}\)
using the long component. Discard labels with \(d>L^{1/10}\)
on either side, changing the rounded function in at most
\(L^{-1/20+o(1)}\) additional measure. The remaining zero-one
function \(u_\sigma\) has a subgroup-indicator expansion with
sum of absolute coefficients at most \(J_\sigma L^{1/5+o(1)}\).
Indeed for a fixed order \(k\) on a retained factor there are at
most \(m_B k/\varphi(k)\) subgroups by counting points killed by
\(k\). There are at most \(L^{1/10}\) orders on each factor.
A generator indicator of a fixed cyclic subgroup uses
\(2^{\omega(k)}=L^{o(1)}\) subgroup tests by inclusion-exclusion.
On the omitted cyclic components there is no condition.

Under the crossed action of \(G_*\) the two actual indicators
agree. The sum of their squared differences, replacing them by
\(u_+,u_-\), divided by \(p^2\), is at most \(L^{-1/20+o(1)}\),
since the operation is an involution on ordinary crossing disks.
Apply (II) to this squared difference. The error by (V) is at
most \(J_+J_-L^{2/5+o(1)}/p=L^{-8/5+o(1)}\). Thus
\(\mathbb E_\Lambda (u_+-u_-)^2\le L^{-1/20+o(1)}\).
On each supported pair of mod-two cells the two variables are
independent so the expectation dominates both variances. Every
cell has a paired cell of probability bounded below since the
two projections are onto and the doubling indices are bounded.
Consequently in every mod-two cell the actual missed proportion
or its complement is at most \(L^{-1/20+o(1)}\).

To exclude nearly full cells, a refinement is necessary because
high generators need not occur in the zero doubling class. In
each group \(G_B\) fix the desired class modulo \(2G_B\). Use
the connected Lang count on \(T(E_{00})\) to obtain \(\gg p/l^2\)
ordinary parameters in the prescribed two cells with both orders
\(k_B\gg n_B\). Indeed fix an attainable residue modulo \(4G_B\)
in the requested class that has long-coordinate valuation at
most one, or use any lift if the long two-part has order at most
two. For a fixed coset in the Lang count first translate
the target by its rational representative. On all odd primes impose
full exponent on both sides.
This is subgroup inclusion-exclusion with odd-prime main factors at
least \(1-1/r\) per side and error \(\sqrt p\,p^{o(1)}\). One fixed
product of cyclic subgroups of these orders contributes at most
\(O(p/J_\sigma+\sqrt p)=O(p l^4/J_\sigma)\) parameters before
enforcing generation by the same count. Thus
\(\gg J_\sigma/l^6\) disjoint generator rectangles, each of size
\(\gg p^2/(J_\sigma l^2)\), are available in this cell by the
direction disks and separate unit scalings. Odd scalars preserve
the doubling classes. The complement of the missed set therefore
has measure \(\gg l^{-8}\) there. It follows that
\[
             \mathbb E_{B_\sigma} b_\sigma\le L^{-1/20+o(1)}
                    \qquad(\text{both rows}).                   \tag{IX}
\]

### Eliminating a high-order missed pair

By (IV) with \(w_B=1\) and its proof, a missed pair with a
coordinate order \(>p^{1/2+\eta}\) gives on either prescribed row
a missed pair with both orders \(k_B\ge n_B/C_1\) for a fixed
\(C_1\). This only uses a lower bound \(\gg l^{-2}\) for the
retained fraction of generator inputs. The same count holds for
\(G_*\) in place of \(T\). Indeed with \(q\) fixed ordinary,
\(X'=(fX+q^2+hq+fg)/(Xq-f)\) has nonzero determinant \(-P(q)\)
and \(q'=f(q+X^2+gX+h)/(Xq-f)\) is nonconstant. With \(X\)
fixed the roles reverse. Independence of the required squareclasses
holds as the varying input cubic and translated first cubic are nonsquares and
their product is, up to a constant and a square,
the other translated cubic on the fixed line. Here we use
preservation of the Kummer equation under \(G_*\), or simply that
the surface double-cover coordinate transforms by a rational factor
on the abscissa plane. The involutions of the fixed-line cover
therefore give the same diagonal push-pull. Enlarge \(C,C_1\) once
to serve both operations.

Fix one such missed generator rectangle on row \(+\), whose
cyclic product group is \(K_0\). One of its two orders is
\(\gg p^{3/4}/l^2\) by the bound on \(J_+\). Apply (IV) for
\(G_*\) varying this coordinate and fixing each generator of
the other. Hence at least \(\gg p^2/(J_+ l^4)\) inputs in
\(K_0\) have images in missed rectangles on row \(-\) whose
orders satisfy \(k_B\ge n_B/C_1\). Write \(D_-\) for the number
of those rectangles. Each has distinct generators and hence
(IX) gives \(D_-\ll J_- l^2 L^{-1/20+o(1)}\).
On the other hand (II) applied to \(K_0\) and each output
cyclic product counts at most
\[
               O(p^2/(J_+J_-)+p)=O(p^2/(J_+J_-))
\]
inputs per rectangle by (V), since the index of \(\Lambda\) is
bounded. Therefore \(D_-\gg J_-/l^4\), a contradiction. This
proves that all ordinary missed orders, if any, are
\(\le p^{1/2+o(1)}\), as asserted. \(\square\)

## Scope of verification

These are internal written arguments. In particular (II) requires
the descent exchanging the two points of \(D\), and (VIII) uses
ordinary exclusions uniformly in growing powers of the translation.
The [consequence for individual primes](HECKE_KUMMER_ORDERS.md)
also requires a separate small-order argument.

The [symbolic check](hecke-slice-profiles/replay/kummer_orders_431.gp)
replays (I), the inverse, the two addition identities and the
fixed-line determinants in the rational function field in
\(X,q,g,h,f\). It clears the common denominator before testing the
reciprocal sums and products. Run from the repository root with
PARI/GP 2.15.4.

    gp -qf -s 64M research/arithmetic/hecke-slice-profiles/replay/kummer_orders_431.gp

Require the final pass message and no errors. These identities
are also derived above. The check does not verify descent or the
uniform error estimates.
