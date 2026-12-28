# Exponentials of normalized K3 periods from finite Frobenius data

For a projective K3 surface of geometric Picard number one with scalar
Hodge endomorphisms, divide a rational basis of the 21 transcendental
periods by its first member. The remaining 20 ratios satisfy a quadric
equation. **All 20 exponentials** with multiplier \(2\pi i\) are
algebraically independent over the field of all ordinary periods under
the two inputs below. For the four quartics distinguished at \(5,7,37\)
the joint answer is 80. The distinction is between the dimension of a
variety and linear relations among functions on it.

There is a finite test for arbitrary rational functions in specified
coordinates, and there are families for which the answer needs no
coordinate input. Even the full sequence of point counts cannot match
arbitrary choices of cycles on two copies of a surface.

## Fields and inputs

Let \(k=\overline{\mathbf Q}\subset\mathbf C\), \(T=2\pi i\),
\(\mathcal P\) the effective Kontsevich–Zagier period ring,
\(\mathcal P^*=\mathcal P[T^{-1}]\),
\(F_0=\operatorname{Frac}(\mathcal P)\), \(F=\overline{F_0}\) in
\(\mathbf C\), and \(\mathcal L=\exp^{-1}(k^\times)\), a rational
vector space. Algebraic base extension from \(F_0\) to \(F\) leaves
transcendence degrees unchanged.

Take a finite tuple of projective K3 surfaces \(X_i/\mathbf Q\).
Write \(x=(x_i)\) for their holomorphic period lines in rational Betti
bases, \(D=k(x)\) for the field of their ratios, and \(Y\) for the
joint Hodge orbit. A normalized function is an element of \(k(Y)\).
For example take a quotient of polynomials of the same multidegree in
the period vectors with denominator nonzero on a dense open of \(Y\).
Rescaling each two-form has no effect. We use algebraic de Rham
generators to see \(D\subset F_0\) by ordinary smooth projective
comparison. Tate twists cancel in the ratios.

* **Comparison (C).** Either assume [(M)](MIXED_HODGE_FLAGS.md#comparison-hypothesis-and-scope)
  as used in MF3, or assume [(O)](PROJECTIVE_PERIOD_RATIOS.md#simultaneous-comparisons)
  with the joint twisted second cohomologies and the auxiliary
  enlargements of PR2. The former uses [Goel, Theorem 5.2(4)](https://hexagonmath.org/pdf/2612.01785v1#page=20)
  for algebraic pairs. The latter uses persistence on the connected
  dyadic orbit. We specify below how little auxiliary comparison is
  needed. The comparison for a bare tuple of K3 surfaces in isolation
  supplies only the genericity step of this argument.
* **Exponential rank (S).** Assume the in-field case of
  [Long–Le Blanc, 2612.01535v1, Theorem 8.2, pp. 19–20](https://hexagonmath.org/pdf/2612.01535v1#page=19).
  For \(z\in F^n\) we use
  \[
    \operatorname{trdeg}_{F}F(\exp z)
      =\dim_{\mathbf Q}\langle z_j+\mathcal L\rangle
                       \quad\text{in }\mathbf C/\mathcal L.       \tag{1}
  \]
  Their theorem allows arguments algebraic over the field obtained
  by adjoining the exponentials. Its assumptions are §2(i)–(ii),
  [28, Theorem 7.3] and [29, Lemma 3.1] in their numbering. We take
  this implication with those inputs as conditional, as in [the flag exponential theorem](FLAG_EXPONENTIALS.md#assumptions-and-the-two-families).
  It needs no
  Hypothesis G from their Corollary 8.3. We keep (C) and (S) separate
  even though the cited arguments use some common estimates.

## Which constants survive

**Lemma KE1 (normalized logarithms, conditional on C).**
Evaluation identifies \(k(Y)\) with \(D\), and
\[
             \overline D\cap T^{-1}\mathcal L=\mathbf Q.          \tag{2}
\]

By [the joint orbit theorem](K3_PERIOD_DEPENDENCE.md#which-factors-can-be-shared),
\(Y\) is a product over \(k\) of smooth projective quadrics and
projective spaces, with one factor per distinct active label. A point
contributes no factor. The lines are whole Hodge steps. Under (M)
[MF3, equation (4)](MIXED_HODGE_FLAGS.md#three-period-intersections)
gives genericity and
\(\overline D\cap\mathcal P^*=\Gamma(Y,\mathcal O_Y)=k\)
by projectivity and geometric integrality. Under (O) the connected
group on the twisted second cohomologies gives this same orbit by
[the joint comparison](K3_PERIOD_DEPENDENCE.md#the-comparison).
The top lines are algebraic on the de Rham side. Apply
[PR2, equation (2)](PROJECTIVE_PERIOD_RATIOS.md#simultaneous-comparisons)
for the same conclusions.

If \(a=\exp(Tb)\in k^\times\), then \(Tb\) is the integral of
\(dt/t\) from 1 to \(a\) with the appropriate winding. It is an
effective period, so **\(b\) is an extended period**. Hence
\(b\in\overline D\) implies \(b\in k\). For \(a=1\) already
\(b\in\mathbf Z\). Otherwise apply
[Gelfond's logarithm-ratio theorem, pp. 628–630](https://www.mathnet.ru/eng/im4924)
to \(a,-1\) with logarithms \(Tb,\pi i\). Their ratio \(2b\) is
rational or transcendental, so \(b\in\mathbf Q\). Conversely rational
\(b\) gives a root of unity. This proves (2). The effective-period
intersection alone would miss the division by \(T\).

In fact the comparison proof only needs the K3 tuple and Tate line,
enlarged by **one** \(H^1(\mathbf G_m,\{1,a\})\) at a time for
\(a\in k^\times\setminus\{1\}\). To see this, project the connected
group \(J\) of that enlargement onto the K3 group. This is surjective
by restriction of Mumford–Tate groups under (M), or by taking connected
closures of the projected dyadic image under (O). In the latter case
use the relative presentation in PR2. Here the Tate period is read
on \(\mathbf Q(-1)\), dual to the adjoined Tate line if necessary.
Inversion of the comparison is regular in the isomorphism scheme. In either case comparison
relations persist on \(J\) acting on inverse comparison. On \(J\)
the translated path entry divided by the translated Tate period is
regular, since the latter is a nonzero constant times a character.
Its value at the identity is \(b\). Clear the denominators of an
algebraic equation over \(D\) there and translate. The resulting
regular function for the normalized path is algebraic over
\(q^*k(Y)\) for \(q(g)=gx\), with nonzero leading coefficient by
dominance. [Projective descent PR1](PROJECTIVE_PERIOD_RATIOS.md#projective-descent)
makes the function constant in \(k\). This recovers exactly the
intersection needed above. The quantifier runs over possible
algebraic endpoints, without a prior bound on their number or heights.

## Rank and all equations

**Theorem KE2 (exponential rank, conditional on C and S).**
For \(f_1,\ldots,f_n\in k(Y)\), put \(y_j=\exp(Tf_j(x))\). Then
\[
 \boxed{\operatorname{trdeg}_{F} F(y_1,\ldots,y_n)
       =\dim_{\mathbf Q}\langle 1,f_1,\ldots,f_n\rangle-1
       =n-\operatorname{rank}_{\mathbf Z}\Lambda,}                \tag{3}
\]
where
\[
 \Lambda=\{m\in\mathbf Z^n:\ \sum_jm_j f_j=c(m)\in\mathbf Q\}.
\]
The entire Laurent ideal over \(F\) is generated, for any lattice
basis of \(\Lambda\), by
\[
                      Z^m-\exp(Tc(m)).                           \tag{4}
\]
The same generators work over \(F_0\). Contract from the Laurent
ring for the polynomial ideal, equivalently saturate by \(\prod_j Z_j\)
after clearing negative powers.

Under (M) the degree is already the pure projective case of
[FE2, equation (6)](FLAG_EXPONENTIALS.md#exponentials-of-algebraic-functions).
For either comparison route the argument is short.
Indeed \(z_j=Tf_j(x)\in F_0\), so the argument hypothesis of (1)
holds before adjoining anything. By (2) and injectivity of evaluation,
a rational combination of the \(z_j\) belongs to \(\mathcal L\)
exactly when the corresponding combination of functions is rational
constant. This gives (3). For (4), the lattice is saturated since
\(k(Y)/\mathbf Q\) is a rational vector space. Complete a basis to
a unimodular basis of \(\mathbf Z^n\). In those Laurent coordinates
the first entries are the specified roots of unity and the rest must
be algebraically independent by (3). This proves the ideal assertion,
also when the rank is zero or the list is empty. The equations (4)
and the resulting **upper bound** hold without either input wherever
all expressions are defined at the actual lines.

The rank formula even holds numerically for \(b_j\in\overline D\)
in place of \(f_j(x)\), taking the rational span of \(1,b_1,\ldots,b_n\).
The finite calculation below concerns rational functions.

## A finite matrix for the dependence test

**Proposition KE3 (two rational kernels).**
Choose one rational chart per distinct active factor. Reuse its
variables at every occurrence. Projective spaces have affine charts,
and for a quadric over \(k\) take coordinates
\(2X_0X_{m-1}+q(X_1,\ldots,X_{m-2})=0\) and substitute
\([1:t:-q(t)/2]\). A real four-space can instead use the Segre chart
\([1:u:v:uv]\), and a conic \([1:u:u^2]\) in suitable bases.
The orbit projections identify these simultaneous variables by
[Theorem 3](K3_PERIOD_DEPENDENCE.md#from-the-group-to-the-orbit).
For given Betti expressions the input includes the algebraic maps
from these charts to the marked lines.

In the resulting independent variables write \(f_j=G_j/H\) over
one embedded number field \(K\), using a common monic denominator.
Reject a denominator restricting identically to zero. Pick the leading
monomial of \(H\), let \(a_j\) be its coefficient in \(G_j\), and
put \(P_j=G_j-a_jH\).

1. Form a matrix \(A\) whose columns list all coefficients of \(P_j\),
   expanding each in the same rational basis of \(K\) starting with 1.
2. Append the coordinates of the \(a_j\) other than the coordinate
   of 1, obtaining \(A^+\). Write \(a_{j,0}\) for the omitted coordinate.

For \(r\in\mathbf Q^n\), the identity \(\sum r_jG_j=cH\) forces
\(c=\sum r_j a_j\) by the chosen coefficient. Thus \(\ker A\)
tests constancy over \(k\), and \(\ker A^+\) tests constancy over
\(\mathbf Q\). The latter gives (3) as \(\operatorname{rank} A^+\)
and on the kernel \(c(r)=\sum r_j a_{j,0}\). Clearing row denominators
and using Smith reduction gives the full integer kernel. Clearing
denominators of an arbitrary rational kernel basis individually could
leave finite index.

For functions vanishing at a common algebraic base point, or taking
rational values there, \(A\) alone suffices. Another option is to
replace each \(f_j\) by \(f_j-f_j(y_0)\) at a common regular
\(y_0\in Y(k)\). This changes the question for the original list.
For example \(u,u+\sqrt2\) have ranks 1 and 2 in the two tests for a
nonconstant \(u\). The extra exponential is transcendental over \(F\)
under the inputs. Also \(u,\sqrt2\,u\) give two independent directions
even modulo \(k\) because the **scalars of the relation** are rational.

## What finite counts determine

Use a supplied positive multiple \(B\) of all bad primes of the tuple
and residues
\[
 b_i(p)=(\#X_i(\mathbf F_p)-1)\bmod p,\qquad
 p\nmid2B,\quad p\le L(7744,2B),\quad
 L(h,M)=(2^{h+1}M)^{310\cdot 2^{h+1}}.
\]
[Theorem 4](K3_PERIOD_DEPENDENCE.md#recovering-the-overlaps) recovers
the isomorphism classes of the rational transcendental Hodge structures,
the endomorphism fields \(E_i\) embedded by the top lines, the dimensions
\(m_i=\dim_{E_i}T_i\) of the transcendental spaces and the sets \(A_i\)
of active labels up to joint renaming. These arithmetic conclusions
are unconditional. In geometric Picard rank one throughout, use
[Theorem 1](K3_PERIOD_DEPENDENCE.md#picard-rank-one) and \(L(7056,2B)\).
The bounds concern original inputs and are not estimates of practical
running time.

**Corollary KE4 (monomials in shared coordinates, conditional on C and S).**
Write \(d_a\) for the dimension of factor \(a\), and
\(d_J=\sum_{a\in\cap_{i\in J}A_i}d_a\) for nonempty \(J\). Choose any
one rational parametrization over \(k\) per factor and use it
consistently. From surface \(i\) take every nonconstant monomial
of total degree at most \(h_i\ge0\) in its chart variables. Apply
\(f\mapsto\exp(Tf(x))\) to the concatenated lists. The degree over
\(F\) is
\[
 \sum_{\varnothing\ne J\subseteq\{1,\ldots,s\}}
  (-1)^{|J|+1}\left[\binom{d_J+\min_{i\in J}h_i}{d_J}-1\right],   \tag{5}
\]
where \(s\) is the number of surfaces. Only the displayed arithmetic
data and degree limits are needed for this number.

Indeed each monomial pulls back from that surface by the projection
description of its orbit. Distinct formal monomials together with 1
are independent over \(k\). Intersection of lists keeps exactly the
common variables and smallest degree limit, giving (5) by
inclusion-exclusion and (3). More generally attach any functions of
the abstract shared variables and use KE3, specifying them up to the
same simultaneous relabelling. The two rulings of a real four-space
are separate variables. Identifying all isomorphic abstract
\(\mathbf P^1\)'s would collapse unrelated factors.

For example, the [Kummer surfaces](K3_PERIOD_DEPENDENCE.md#examples-of-all-the-exceptional-pair-types)
\(K(A,B'),K(A,C)\) there have chart sets \(\{u,v\},\{u,w\}\).
At common degree \(h\) the answer is
\(2(\binom{h+2}{2}-1)-h=h^2+2h\), hence 8 at degree two.
The three additional surfaces with chart \(\{u\}\), including the
two different CM partners, add nothing at the same limit. In degree
one (5) recovers the orbit dimension, including \(19s_1+5s_3+s_7\)
in Picard rank one with \(s_e\) isomorphism classes of field degree \(e\).

### Complete lists in rational Betti bases

The next family uses actual rational cycles and allows arbitrary bases.
For each selected surface take a rational basis of \(T_i^\vee\) and
denote its period entries by \(p_{i1},\ldots,p_{ir_i}\),
\(r_i=[E_i:\mathbf Q]m_i\). Equivalently take a basis of rational
cycles modulo those annihilating the top line. Indeed the kernel
consists of divisor classes by reality, orthogonality and Lefschetz
\((1,1)\). Choose a nonzero rational linear form \(\ell_i\) on
\(T_i\). Denote its period by \(b_i\) in this section. For \(h_i\ge1\)
use the complete list
\[
       f_{i,\nu}=\frac{\prod_j p_{ij}^{\nu_j}}{b_i^{h_i}},
           \qquad \nu\in\mathbf Z_{\ge0}^{r_i},\quad |\nu|=h_i.    \tag{6}
\]
One may use a spanning list of cycles, even with repetitions or zero
entries, since expanding products gives the same rational span.
A constant 1 in the list can be omitted.

**Theorem KE5 (complete lists, conditional on C and S).**
Assume that on \(Y\) the zero divisors of \(\ell_i\) and \(\ell_j\)
have no common irreducible component for any \(i\ne j\). This holds for **every** choice
if the participating active sets are pairwise disjoint, in particular
for one representative per Hodge isomorphism class in geometric Picard rank one.
It can always be arranged by successive choices. Put
\[
 e_i=[E_i:\mathbf Q],\qquad
 H_i(h)=\binom{m_i+h-1}{h}-
 \begin{cases}
   \binom{m_i+h-3}{h-2} & E_i\text{ totally real and }h\ge2,\\
   0 & \text{otherwise}.
 \end{cases}
\]
For a nonempty family the exponential degree of (6) is
\[
 \boxed{\quad\sum_i e_i\big(H_i(h_i)-1\big)
           +\dim_{\mathbf Q}\left(\sum_i E_i\right)-1.\quad}      \tag{7}
\]
The sum of embedded fields is a **vector sum** inside their compositum.
Its dimension is computed by expanding field bases in a common number
field. For an empty list the answer is zero.

**Proof.** On the distinguished \(E_i\)-block the rational linear
forms restrict to precisely the linear forms over \(E_i\) in an
\(E_i\)-basis. Indeed each rational functional is uniquely
\(\operatorname{Tr}_{E_i/\mathbf Q}\circ l\) with \(l\) linear over
\(E_i\), by the perfect trace pairing. After splitting by embeddings,
evaluation on the distinguished block retains just that component of
\(l\). In particular a nonzero rational form restricts nontrivially.
Products of \(h_i\) such forms span over \(\mathbf Q\) the entire
space of degree \(h_i\) forms over \(E_i\), since a field coefficient
can be put on the first factor.

By the [individual orbit description](K3_PERIOD_DEPENDENCE.md#from-the-group-to-the-orbit),
the image in this block is projective space for a CM field and a
smooth quadric for a totally real field. In the latter case its
equation is defined over \(E_i\). Indeed the pairing on \(T_i\) is
the trace of the symmetric \(E_i\)-bilinear form determined by
\(\operatorname{Tr}(a\phi(v,w))=(av,w)\) for every \(a\in E_i\),
since real multiplication is self-adjoint. Equivalently the adjoint
involution on a totally real field is trivial by positivity (a nonzero
anti-invariant element would have negative trace of its product with
its adjoint). The distinguished component of this form cuts out the
quadric. Its homogeneous ideal is generated by that one polynomial,
also for the conic and the Segre surface. Thus the degree \(h_i\)
image has dimension \(H_i(h_i)\) over \(E_i\), by subtracting the
multiples of degree \(h_i-2\). These bases stay independent after
extension to \(k\) by the same polynomial quotient.

Dividing by \(b_i^{h_i}\) and pulling back to \(Y\) are injective
on this image, the latter by surjectivity of the orbit projection.
The resulting rational space \(V_i\) has dimension \(e_iH_i(h_i)\)
and \(V_i\cap k=E_i\). For the last equality take a basis over
\(E_i\) beginning with the denominator power and use its independence
after extension. This also handles a CM point, where \(H_i=1\).

If \(\sum v_i\), \(v_i\in V_i\), is constant, a pole of one summand
along a prime divisor would have to be cancelled by another. The
hypothesis excludes this. Absence of divisorial poles implies regularity
here directly, since the product is covered by affine space charts
(use the quadric chart at each point after a linear change), and a
nonconstant reduced denominator there would give a pole. Projectivity
forces each \(v_i\) constant. Therefore the dimensions modulo \(k\)
add, and the constants in the sum are exactly \(\sum E_i\). Quotienting
by \(\mathbf Q\) proves (7) by KE2.

For disjoint active sets the divisors come from different factors
of a product and share no component. In general avoid the finitely
many previous components when choosing each new form. Vanishing
identically on one component is a proper linear condition even on
rational forms, since their restrictions span the coordinate system
and have no common zero. A finite union of proper subspaces cannot
cover a rational vector space. This proves existence. Certifying a
particular choice with overlapping factors may require the marked
orbit maps. One can also transport a whole list to Hodge-isomorphic
copies with the same denominator up to rational scaling and count it
just once, retaining the largest degree since lower degrees are
included by multiplication by powers of the denominator.

For classes with totally real \(m_i\ge5\) or CM-field \(m_i\ge3\),
there is an exact simplification for arbitrarily many denominators.
Transport to one representative per class. Group the denominators
by proportionality over \(E_i\) on the distinguished block, keeping
the largest degree in each group. This works also for an \(E_i^\times\)
rescaling since each numerator space is \(E_i\)-linear. Distinct groups
within a class have distinct irreducible hyperplane sections. On a
quadric the restricted quadratic form has rank at least \(m_i-2\ge3\),
so even a tangent section is integral. Each section spans its hyperplane,
as its ideal there is generated in degree two. In projective space the
assertion is immediate. The sections remain irreducible after pullback
along product projections, and these active sets are private to the
class by Theorem 3. Thus (7) applies to the resulting groups.

### Four quartics from three primes

Take \(c=(27/256)^7\) and the four surfaces
\[
 -x^4+x^3y+y^3z+z^3w-ctw^4=0,\qquad
                  t=-3,-143,-528,-1088 .
\]
[ZQ1 and ZQ2](ZHENG_QUARTIC.md) use the two Frobenius polynomials
at 5 and 7 to give geometric rank one and \(E_i=\mathbf Q\).
The primitive traces at 37 are respectively \(-8,-1,-20,-33\).
Their absolute values separate the four Hodge isomorphism classes. Thus one may
take **any** rational basis and its first period as denominator on
each surface. At common degree \(h\ge1\), (7) becomes
\[
     4\left(\binom{20+h}{h}-\binom{18+h}{h-2}-1\right),
\]
with a negative lower index giving zero. This yields 80 for linear
ratios and 916 for quadratic products. In the first case all 80
exponentials after omitting the four units are independent. In the
second case there is one independent quadric relation per surface
before quotienting by the constants. The degree grows without bound
even for one fixed surface. These deductions use the finite arithmetic
certificates of ZQ1–ZQ2 and neither the cycle nor the Chow assumptions
of ZQ3.

## Coincidences and missing markings

For the five Kummer rows choose the indicated common elliptic
coordinates on shared factors. A non-CM elliptic ratio \(u\) is used
for \(A\), and \(v,w\) for the other non-CM curves. In rational bases
the CM ratios can be taken to be \(i\) and \(\delta=\sqrt{-3}\),
since their rational period spaces are lines over the corresponding
quadratic fields. Künneth gives the following complete lists at \(h=1\)
after dropping 1.

| Surface | Normalized entries |
| --- | --- |
| \(K(A,B')\) | \(u,v,uv\) |
| \(K(A,C)\) | \(u,w,uw\) |
| \(K(A,A)\) | \(u,u^2\) |
| \(K(A,D)\) | \(u,i,iu\) |
| \(K(A,D')\) | \(u,\delta,\delta u\) |

All five denominator sections vanish at \(u=\infty\), so use KE3.
The coefficient of \(u\) contributes three rational directions
\(1,i,\delta\). The other monomials \(v,w,uv,uw,u^2\) give five more.
Constants add \(i,\delta\) modulo \(\mathbf Q\), giving **10** over
\(F\) under (C) and (S). The orbit dimension is three. The equality
of the repeated \(u\)'s uses the chosen bases.

Still under (C) and (S), take the same scalar Picard-number-one surface
twice and use (6) at \(h=1\) on each copy. Matching denominators give 20.
Interchanging the first and second basis elements on the second copy
gives 40 by the hyperplane argument above. These give identical
reductions at **every** prime, with the same rule of dividing by the
first entry of the chosen basis. Thus an algorithm for arbitrary
marked expressions needs information beyond the point counts. This
obstruction persists with a known \(B\). Separately, assuming (C) and (S) for all these
pairs, an algorithm computing (5) at degree one from exact prime counts
and bad-prime symbols alone without \(B\)
would recover the scalar Hodge partition on pairs, contrary to
[Proposition 5](K3_PERIOD_DEPENDENCE.md#why-a-bad-prime-bound-matters).

## Related calculations and checks

[Desai, Theorem 7.1](https://hexagonmath.org/pdf/2612.01676v1)
gives the single K3 period cone and ratio dimension under the orbit
input. [Long–Le Blanc, Corollary 6.3](https://hexagonmath.org/pdf/2612.01619v1#page=10)
count poles on elliptic projective lines. For mirror quintics
[Pineda Montoya, Lemma 6.4 and proof of Theorem H, pp. 49–51](https://hexagonmath.org/pdf/2612.03727v1#page=49)
uses projective denominators, saturated relations and a Laurent change
of variables under separate tower hypotheses. KE3 works also when
poles overlap on the K3 product, and KE5 keeps the rational coefficient
spaces contributed by the endomorphism fields. No priority claim is
made.

[Exact chart calculation](k3_exponential_rank.py) implements KE3.
Pass the chart variables, pairs of polynomial numerators and denominators,
and a common embedded algebraic field to `relation_lattice`.
It returns both ranks and an integral basis with rational constants.
For example, with \((u+1/2,u,u+\sqrt2)\) the ranks are 1 and 2,
and the first two exponentials have ratio \(-1\). Supply the pairs
after orbit substitution to preserve denominator checks.

From the repository root, using CPython 3.12.3 and SymPy 1.14.0 for
the first command, the internal replay is

```sh
.venv/bin/python research/arithmetic/k3_exponential_rank.py
python3 research/arithmetic/verify_zheng_quartic.py
```

The first passed the two Kummer ranks \(8,10\), rational and irrational
shifts, changing poles, coefficients over composita, empty and constant
cases, a primitive lattice test, substitution checks, quadric charts
(including the ranks 20 and 40), and rejection
of floating coefficients and a zero denominator. The second reproduced
the two polynomials and the 17 traces at 37. These checks do not
construct Betti identifications, execute the general finite search or
test transcendence. Independent review of the two comparison routes,
the constant test, the trace restriction, the pole hypothesis and the
arithmetic examples remains open.
