# A squarefree elliptic curve with two independent classes of order eight

**Theorem (Exact exponent eight above 431).**
The elliptic curve

\[
 A:\quad y^2+xy+y=x^3-360x^2+301928x-386838623
\]

is semistable of conductor \(154\,342\,503\,767=431\cdot3643\cdot98299\).
Its two-torsion is isomorphic over \(\mathbb Q\) to that of
\([1,0,0,0,-1]\) of conductor \(431\). It satisfies

\[
 \operatorname{rank} A(\mathbb Q)=0,\qquad
 \Sha(A/\mathbb Q)[2^\infty]\simeq(\mathbb Z/8)^2 .
\]

The key is to do two different things with the same four labels. A
global square-class match **with a choice of product sign** halves an
intersection of quadrics. On the resulting cover a section with even
zero divisor gives a reciprocity obstruction to halving again. We
certify evenness by taking a norm down to the original intersection
and excluding two zeros in one fibre. This keeps the largest displayed
equations in four variables.

The [exact checker](hecke-slice-profiles/replay/check_squarefree_eight.py)
contains the long coefficients and all local witnesses. The proof uses
no analytic order formula.

## The available two dimensions

**Proof.** In \(K=\mathbb Q[t]/(t^3-t-8)\) the abscissae of the
nonzero two-torsion are conjugate to \((t^2-1)/4\) on the base curve
and to \((1439t^2-507t)/8\) on \(A\). Matching the three points is
linear over \(\mathbb F_2\). The field discriminant is \(-431\) and
the action is the full \(S_3\). Direct reduction gives discriminant
\(-431(3643\cdot98299)^2\) for the displayed equation, split
multiplicative reduction at all three odd bad primes and \(a_2=1\).
Both added Frobenius elements on the residual space are transvections.
The modular interpretation uses
[Wiles, Theorem 0.4](https://annals.math.princeton.edu/1995/141-3/p01).
Irreducibility at two makes passage to the optimal curve harmless
since an isogeny kernel of even order contains the full two-torsion
and we can remove a multiplication by two.

Use [Volume III, Theorem F](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/connected-lines.tex) with the
[cubic calculation for the exponent-four example](HECKE_SQUAREFREE_FOUR.md#the-selmer-plane).
The norm-positive unit and the two ramified columns are
\[
 13-6t,\qquad 3643(-11t^2+9t+33),\qquad 98299(15t^2+17t+45).
\]
The class number is one and the first unit is fundamental. At its
own prime each of the last two columns has valuations \(2,1\) at
the linear and quadratic places and norm the fourth power of the
prime. Thus they supply the two allowed valuation bits. Reading
the odd unit bits after removal of these powers and the three
dyadic residues modulo four in root order \(24,13,27\bmod32\) gives
\[
 M=\begin{pmatrix}1&1&0\\1&1&0\end{pmatrix},\qquad
 U=\begin{pmatrix}0&1&1\\1&0&1\\1&1&0\end{pmatrix}.
\]
The strict kernel has dimension one. The image \(U(\ker M)\) is
spanned by \((1,1,0)\), exactly the connected line since the three
abscissa valuations are \(0,0,-2\). Thus \(\dim\operatorname{Sel}_2(A)=2\).

## The order-four candidate

Let \(C\subset\mathbb P^3\) have equations \(z^t M_i z=0\) with
\[
 M_0=\begin{pmatrix}
 -1267&-93&-155&709\\-93&-1947&587&1513\\-155&587&372&1792\\709&1513&1792&-60
 \end{pmatrix},\quad
 M_1=\begin{pmatrix}
 613&45&75&-343\\45&942&-284&-732\\75&-284&-180&-867\\-343&-732&-867&29
 \end{pmatrix}.
\]
Then \(\det(98299 M_1+(47559-x)M_0)=98299^2 g(x)\), where
\[
 g(x)=-972x^4+1552x^3-2771x^2+5740x-568 .
\]
This quartic is irreducible. The discriminant of the original binary
pencil determinant is \(2^8\Delta_A\). Thus \(C\) is a smooth
genus-one intersection with good reduction outside \(2N\), where
\(N\) is the conductor. The rational hyperplane class \(H\) has degree four, so \(4[C]=0\).
By the [ruling argument](HECKE_SQUAREFREE_FOUR.md#the-class-and-its-double),
\(\operatorname{Pic}^2(C)\) is the smooth model of \(s^2=g(x)\).
Indeed the two complementary pencils on a smooth quadric are
distinguished by the square root of the determinant. They coincide
on the four cones. The invariants \(I=c_4(A), J=2c_6(A)\) identify
the Jacobian with \(A\) by [Fisher, §2](https://arxiv.org/pdf/2208.14977#page=2).
We will prove \(2[C]\ne0\) after excluding a further halving.

## A reusable halving criterion

**Proposition (Oriented halving with persistent labels).**
Let \(X\) be an everywhere locally soluble genus-one torsor under
an elliptic curve \(E/\mathbb Q\), and \(H\) a rational divisor class
of degree \(2d>0\). Index its four halves in \(\operatorname{Pic}^d\)
by their étale algebra \(L\). Choose conjugate sections \(\ell_i\)
of \(H\) cutting out \(2D_i\), one effective divisor \(D_i\) in each
half class. Such choices exist. Over each field of definition the
curve is everywhere locally soluble, so the Brauer obstruction to
representing a rational class by a divisor vanishes locally and
hence globally by [Milne, VIII, Theorem 4.2](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=250).
Use Riemann–Roch in positive degree. The sum of the four half
classes is \(2H\), since the elements of \(E[2]\) sum to zero.

Here is an exact test for \([X]\in2\Sha(E)\). Seek \(\alpha\in L^\times\)
and a rational section \(q\) of \(2H\) such that, with \(l_i=\ell_i/\alpha_i\),
\[
 \prod_i l_i=q^2.
\]
At every place require a point \(z\in X(\mathbb Q_v)\) off the zeros,
a scalar \(c\in\mathbb Q_v^\times\) and \(u\in(L\otimes\mathbb Q_v)^\times\)
such that in one trivialisation
\[
             u_i^2=c\,l_i(z),\qquad \prod_i u_i=c^2q(z).                 \tag{1}
\]
The sign of \(q\) is chosen globally. The product condition selects
one of two components of the projective square roots. The class
is divisible by two in \(\Sha\) if and only if the test succeeds.
On the resulting half there is a class of twice the original
degree whose four halves carry the same Galois action.

**Proof of the criterion.** To see sufficiency, take the smooth completion \(Y\) of (1) with
projective coordinates \([u]\) in the projectivisation of \(L\).
Over the algebraic closure, adjoining the square roots of the three
ratios \(l_i/l_1\) gives an étale cover of degree four. Indeed the
half divisors of the ratios represent the three nonzero classes of
\(E[2]\), with just the one relation given by their sum. Even
valuations give étaleness. The sign fixes the dependent root.
Thus \(Y\) is geometrically connected of genus one. Pullback on
Jacobians kills \(E[2]\) and has degree four. It factors uniquely
through \([2]\) by an isomorphism defined over the ground field.
Dualising identifies \(\pi:Y\to X\) with a map of torsors of type
\([2]\). In particular \(2[Y]=[X]\). The local conditions put
\([Y]\) in \(\Sha\).

Conversely, given such a locally soluble half, the four pullbacks
\(\pi^*D_i\) have a common rational class \(H'\) of degree \(4d\),
represented by a rational divisor as above. Fix an isomorphism
\(2H'\simeq\pi^*H\) of line bundles over the ground field. Choose
conjugate sections of \(H'\) with divisors \(\pi^*D_i\). Their
squares differ from the pulled-back \(\ell_i\) by constants,
giving \(\alpha\). Their product descends to a section \(q\) of
\(2H\). Indeed \(\sum D_i\sim 2H\) over the ground field and the
product differs from the pullback of a section with that divisor
by a rational constant. Local points can avoid finitely many
zeros. This proves necessity. On the constructed cover the same
sections are recovered from the projective roots by their ratios,
whose divisors are \(\pi^*(D_i-D_j)\). In the application the
four \(\ell_i\) span the linear forms, so the projective roots
have no common zero and give \(H'\) directly.

**The labels persist.** The halves of \(H'\) have the same Galois
set as the halves of \(H\). Choose geometric origins compatible
with \(\pi=[2]\), and use the sum coordinate on each Picard variety.
If \(D_i\) has coordinate \(d_i\), its pullback has coordinate
\(2d_i\), by summing the four preimages of each point. Thus the
halves upstairs again have coordinates \(d_i\). If the two origins
move by \(t_Y,t_X\) under Galois then \(2t_Y=t_X\), so the affine
translations on these coordinates are \(2d\,t_Y=d\,t_X\).
The identification also respects change of compatible origins.
In particular the test can be iterated in the same étale algebra.
At every successful step the order of a nonzero two-primary class doubles.

## The half at this level

For \(X=C\) the four halves of \(H\) are the rulings of the cones.
Write
\[
 L=\mathbb Q[w]/(w^4-1459w^2-29144w-162732),\qquad
 \theta=(-115w^3+1608w^2+144610w+1361780)/52974.
\]
Then \(g(\theta)=0\), and \(\operatorname{disc}L=-16\cdot431\cdot3643^2\).
The checker uses the labels \(w_i\) conjugate to \(w\). The section
called ll is a tangent plane to the cone at \(\theta\). Its row is
\(v^t(98299 M_1+(47559-\theta)M_0)\) for an isotropic vector \(v\)
outside the vertex. Thus its zero divisor on \(C\) is twice a
ruling. The four rows are independent. The checker uses a0 of norm
\(-2140\) as \(\alpha\), and qvec in monomial order
\(z_1^2,z_1z_2,\ldots,z_4^2\) by rows as \(q\). It verifies
\(\prod l_i=q^2\ne0\) in the homogeneous ring of \(C\).

At the real place set \(z=(x,y,1,1)\). Sturm's test gives two real
roots of the resultant in \(y\) and a linear elimination recovers
\(x\). Move off the zero divisors. There are two real embeddings of
\(L\), and the two real radicands have the same sign by the norm.
Choose \(c\) accordingly and adjust one real root to get (1).

At \(p=2,431,3643,98299\) the checker supplies \(c,z,u\) in
witnesses. It verifies both equations on \(C\) modulo \(p^n\) and
computes the minimum valuation \(s\) of the two-row Jacobian minors.
With \(n>2s\) the two-variable Hensel lemma corrects \(z\) modulo
\(p^{n-s}\). Take \(h=14\) at two and \(6\) otherwise. Here
\(n-s\ge h+4\). At each place of ramification index \(e\) over \(p\),
both \(u\) and \(\alpha\) are integral of valuation at most \(e\).
The square equation holds to precision \((h+2)e\), still so after
correcting \(z\). Hensel at \(u\) loses at most \(2e\). Hence its
norm is correct modulo \(p^h\). The same holds for \(c^2q(z)\)
by the displayed precision and the denominators of qvec. Its
valuation is less than \(h-1\), distinguishing the two signs.
This proves (1), including at two.

At all other odd primes \(p\), \(L\) is étale locally over the
integers and the pencil is smooth as an intersection. The content
ideal of ll divided by \((\alpha)\) has even valuation at every
place here. This is the vertical order of \(l_i\), since a primitive
linear form cannot vanish on the entire special fibre. All
horizontal orders are even as well. After unramified splitting,
each ratio defining the cover is a unit times a square locally
on the smooth integral model, by factoriality of regular local
rings. Adjoining the square roots of the units extends the cover
by finite étale normalisation. The smooth proper special fibre is
geometrically connected by constancy of geometric components, and
has genus one. Hasse and Hensel give a local point. We have proved
that \(Y\) is everywhere locally soluble and \(2[Y]=[C]\).

## Certifying a second tangent by its norm

We now test whether \([Y]\) has a half. The construction of
[Stamminger, §§3.2–3.6 and §8.4](https://mathe2.uni-bayreuth.de/stoll/papers/Stamminger-8descent.pdf#page=97)
suggests looking at the points of fourfold hyperplane contact on
\(C\). Here we certify the resulting sections directly, without
requiring any assertion about the completeness of a search for them.

In the notation of (1) set \(c=1\) geometrically. Let \(\mu_i\)
be the conjugates of the row m0 evaluated on \(z\). The checker
constructs linear forms \(\nu_i\) with \(\mu_i^2=l_i\nu_i\)
on the corresponding cones. The sections \(V_i=\mu_i/u_i\) of
\(H'\) are regular since \(V_i^2=\nu_i\). When working with a
general representative in (1), use \(V_i=c\mu_i/u_i\).

Fix a label \(i\). Use the two rows aa and bb in the checker,
evaluated at \(w_i\), as \((d_0,\ldots,d_3)\) and
\((e_0,\ldots,e_3)\). Set
\[
 (a_i,b_i)=(d_0,e_0),\qquad
 (a_j,b_j)=\sum_{k=0}^2(d_{k+1},e_{k+1})w_j^k\quad(j\ne i).
\]
Our test section and its four summands are
\[
 f_i=\sum_j y_j,\qquad y_j=a_j u_j+b_j V_j,\qquad
 h_j=y_j^2=a_j^2l_j+2a_jb_j\mu_j+b_j^2\nu_j .
\]
Thus \(f_i\) is defined over the \(i\)-th copy of \(L\). The deck
translations act through even changes of signs modulo simultaneous
negation. Multiply the four evaluations, taking representatives
that keep sign \(i\) positive. The resulting section of \(2H\) is
\[
 F_i=2\sum_j h_j^2-\left(\sum_j h_j\right)^2+
          8\frac{\prod_j(a_jl_j+b_j\mu_j)}{q}.
\]
Indeed \(u_j y_j=a_jl_j+b_j\mu_j\) and \(\prod u_j=q\).
Changing the distinguished positive coordinate negates two of
the four representatives and preserves the product.

Two checks suffice to prove that every zero of \(f_i\) is even.

1. The checker proves \(qF_i=q\,z^t D z\) modulo both quadrics
   with \(D\) symmetric of rank one over \(L\). It uses the
   cubic algebra of the other three roots over \(L\) to take
   traces and determinants. It first solves for a quadratic
   representative, then adds a pencil member, linearising the
   two-row minors. The final rank and identity are checked again.
   Since \(q\ne0\) on the generic point, \(F_i\) has even zeros.
2. If two sheets give zero at the same \(z\), subtracting their
   evaluations shows that one pair of summands cancels and so
   does the complementary pair. Thus \(h_i=h_j\) for some
   \(j\ne i\). This argument extends across zeros of \(u_j\)
   by regularity of the sections and the sign action. The checker
   intersects the norm hyperplane (the first row of \(D\)) with
   \(h_i=h_j\) and restricts both quadrics to the resulting
   line. At the split prime \(13873\) they have no common
   projective zero, by a polynomial gcd and the point at infinity,
   for every ordered pair of distinct roots. Properness excludes
   a common zero in characteristic zero.

The order of \(F_i\) at a zero is the sum of the orders on the
four sheets, since the map is étale. Only one sheet contributes.
Consequently \(\operatorname{div}_0 f_i=2D'_i\) with
\(2[D'_i]=H'\). A square norm alone would not have sufficed.

## Why a further half is impossible

Take \(\gamma\) from gamma0. It is integral, positive at both
real places, and has norm \(98299^2\). For any local point \(P\)
of \(Y\) off the exceptional divisors form the sign
\[
 \epsilon_v(P)=\prod_{\mathfrak p\mid v}
                    (\gamma,f(P))_{L_{\mathfrak p}} .
\]
The square norm makes this independent of a common rational local
scale. If \(Y\) has an everywhere locally soluble half, the
necessity argument for (1) applied to the \(D'_i\) gives
\(f(P_v)=\beta c_v s_v^2\) for suitable points simultaneously,
with \(\beta\in L^\times\), \(c_v\in\mathbb Q_v^\times\).
Even if some classes coincide the pullback argument still works,
since their differences are killed by two. The projection formula
and Hilbert reciprocity would then give \(\prod_v\epsilon_v(P_v)=1\).

### Local variation at the bad primes

At \(431,3643\), respectively, \(\gamma,3643\gamma\) are squares
locally in \(L\). The norm of \(f\) is a constant times a square
in a rational trivialisation. Indeed \(\sum D'_i-2H'\) represents
a rational two-torsion class, necessarily zero. Thus one evaluation
suffices at each of these primes.

For \(2,98299\) we transfer variation to the cheaper evaluation
of the original tangent ll on \(C\). Here are details of the transfer.

* The labels form a transitive set of four by irreducibility of
  \(g\). The permutation image surjects onto \(S_3\) on differences.
  Its order is divisible by twelve, and \(A_4\) has no such quotient.
  It is \(S_4\). By the persistence of the labels, the map
  \(i\mapsto[D'_i]\) to the halves of \(H'\) is an equivariant
  self-map of this set. A point stabiliser fixes only that point,
  so it is the identity.
* Choose local origins on the two curves and identify them by
  translation in the common elliptic coordinates, independently
  of the degree-four map. The differences \([D'_i-D_i]\) are the
  same for every \(i\) by the sum-coordinate description. Represent
  this invariant class by a local rational divisor \(D_*\), using
  the local origin. After trivialising the bundles by rational
  sections with divisors \(H'_0,H_0\), the ratio of the two
  evaluations has divisor
  \(2(D'_i-D_i-D_*)+(2D_*-H'_0+H_0)\).
  The first summand is twice a principal divisor over the local
  label field and the second is rational principal. Thus the
  ratio is constant modulo rational scalars and squares up to a
  fixed tuple of constants. Constancy of the symbol for ll
  implies constancy for \(f\), possibly with a different value.

Here is why just four images of ll at two, and two at \(98299\),
are exhaustive. Over \(k=\mathbb Q_p\) the projective square class
of ll is constant on translates of \(2A(k)\) by the pullback
argument applied to \(R\mapsto P_0+2R\). At \(98299\) the quotient
has size two by transvection and invertibility of two on an open
pro-\(p\) subgroup. At two its size is eight, since all two-torsion
is rational and doubling has index two on a sufficiently small
formal subgroup. Forgetting the product sign identifies pairs here.

For the last assertion choose any origin \(O\in C(k)\) off the
zeros, and take the projective square roots of
\(\ell_i(P)/\ell_i(O)\). The component through the all-ones point
is \([2]:A\to C\) with origin \(O\). Its deck group is the
even signs modulo the diagonal, identified with \(A[2]\).
The other component is its twist by the odd signs modulo the
diagonal. These four odd signs are indexed by the exceptional
coordinate. Their torsor is exactly the torsor of halves of \(H\).
Indeed the identification of even signs with differences of
labels is equivariant (the pair and its complement have the same
difference), and agrees with the deck identification because the
only automorphism commuting with the global \(S_3\) is the identity.
For this last use of global equivariance one can use \(Y\to C\)
over \(\mathbb Q\) first. Over the algebraic closure, coordinatewise
rescaling identifies it with the component through the all-ones
point over \(O\), over the identity of \(C\). Such identifications
differ by translations and preserve the actions on the Jacobian
and by the even signs.

In coordinates based at \(O\), the odd-sign torsor therefore
represents the Kummer class of \(h=[H-4O]\). It is nontrivial
since neither dyadic place of \(L\) has degree one. The two
fibres over \(P\) have torsor classes \(\partial(P-O)\) and
\(\partial(P-O)+\partial h\), where \(\partial\) is the local
Kummer map. A rational projective root on either component
is exactly equality modulo scalars and squares. Thus \(O\)
and \(O+h\), and likewise their translates by doubling, have
the same image. We may start at any \(O\), and changing \(O\)
does not change \(h\bmod 2\). This gives at most four images.

The routine classes exhibits the indicated numbers of distinct
images, testing all rational scalar square classes in each case.
Their symbols for ll are all \(-1\). The routine point evaluates
the actual \(f\) on (1), giving \(+1\) at all four bad places.
For precision, in units of the valuation of \(p\) the errors of
\(u\) have order at least \(h\) with \(h=14,6\) as above.
The denominator in \(\mu\) costs at most one, and inversion of
\(u\) costs at most two. The rows aa and bb are integral. The
checker requires the remaining precision to exceed the valuation
of each evaluation by more than twice that of two. This fixes
the square class. At infinity positivity gives \(+1\).

### All good places, including primes dividing the large coefficients

Fix a good odd \(p\) and a place \(\mathfrak p\mid p\) of \(L\).
Write \(m_{\mathfrak p}\) for the minimum valuation of the entries
of the rank-one matrix \(D\) above. Then
\[
          v_{\mathfrak p}(f_i(P))\equiv m_{\mathfrak p}/4\pmod2
\]
for a common normalisation. To see this, work over an unramified
splitting extension. Use primitive \(z\) and a chart on which
one coordinate is a unit. Each \(l_j\) is locally a square times
a unit on the integral model. Hence \(c\) can be taken to be a
unit after common scaling. Locally one may adjoin its square
root étale, so the convention \(c=1\) costs only a unit. At the
generic point of the special fibre all four translates of \(f_i\)
have the same order, since the special fibre upstairs is
geometrically integral and the sign changes extend over the
model. Their product has order \(m_{\mathfrak p}\). Indeed the
primitive reduction of a rank-one quadratic form is a nonzero
multiple of a linear square and the special curve lies in no
hyperplane. This computes the vertical order. Every horizontal
order of \(f_i\) is even, also across the apparent denominators
in \(V_j\). In the regular local ring at a specialisation, removing
the vertical factor therefore leaves a unit times a square.
This proves the parity assertion for all evaluations off the zeros.

Here \(\gamma\) is a unit, so a negative symbol occurs precisely
when this vertical order is odd and the residue of \(\gamma\)
is nonsquare. Factoring the fractional ideal of the entries of
\(D\) gives exactly three such places, of norms
\[
                             5,\qquad 109^2,\qquad 191 .
\]
The global sign is \(-1\) for every choice of points. Hence
\([Y]\notin 2\Sha(A/\mathbb Q)\).

## The whole primary group

The two-primary group is cofinitely generated since its two-torsion
is finite. The image of \([Y]\) in the quotient by its divisible
subgroup is nonzero modulo doubles. The Cassels–Tate pairing on
that finite quotient is perfect alternating for elliptic curves
([Poonen–Stoll, §1](https://arxiv.org/pdf/math/9911267#page=2)).
Thus it needs at least two generators. The Kummer sequence bounds
the sum of this two-rank, the divisible corank and the Mordell–Weil
rank by the two available dimensions. Consequently both ranks
vanish and the entire primary group is \((\mathbb Z/2^m)^2\).

Now \(A(\mathbb Q)/2=0\) by rank zero and irreducibility. If
\(2[C]=0\), then \(s^2=g(x)\) has a rational point. With that
origin the degree-two pencil has a rational half of degree one
since \(A(\mathbb Q)/2=0\). Its unique effective representative
would be a rational branch point, impossible by irreducibility.
Hence \(C\) has order four and \(Y\) has order eight. Every class
outside the doubles of \((\mathbb Z/2^m)^2\) has order \(2^m\).
This gives \(m=3\) and proves the theorem.

## Reusing the construction

**Finding the section.** For a label \(i\) take the four geometric
points \(P_a\) with \(2P_a\sim D_i\) on \(C\). They have
\(4P_a\sim H\). The divisors \(\pi^*P_a\) all have the same class
\(B_i\) since their differences pull back from two-torsion.
Thus \(2B_i=H'\). The four sections \(s_a\) cutting them out
form a geometric basis of \(H^0(B_i)\). Indeed their lines are
eigenlines for the translations of the cover, after linearising
by one pullback bundle. Their characters are distinct since an
invariant ratio would descend with divisor \(P_a-P_b\).
For \(a\ne b\), \(P_a+P_b\) belongs to one of the other three
pencils. Thus \(s_as_b\) can be found up to scale in its
two-dimensional space of pulled-back sections. These mixed terms
suggest working in the six coordinates of the exterior square.
Two independent decomposable bivectors with wedge product zero
represent planes meeting in a line. To search for this line solve
the Plücker quadric and its polar equation on a second point of
the same quadric. Squaring a section on the common line gives
a candidate \(f_i\). This describes the search motivation. All
scaling and descent issues for the candidate are checked directly
by the rational identities and the even-divisor test above.

**Stopping at any height.** Starting with a locally soluble class
of exact order four, (1) is a necessary and sufficient test for
that class to lift to order eight. In a finite two-primary
group with two generators and perfect alternating pairing this is
equivalent to exponent at least eight. More generally, for \(h\ge2\)
one can seek a chain of \(h-2\) successes followed by a negative
reciprocity product. For an irreducible residual representation
and a Selmer plane, it suffices to start with a pencil as above
with irreducible quartic. The same final Kummer argument proves
rank zero and exact group \((\mathbb Z/2^h)^2\). The obstruction
is sufficient for stopping. Failure to find a negative product
is inconclusive. The four labels persist, but the divisor degrees
and the sections used to read them change.

### A fixed finite search through the tower

One can bound the number of global choices in (1) **before**
finding the sections on the next cover. For this pencil put
\(S=\{2,431,3643,98299,\infty\}\). The bound is sixteen oriented
choices at each stage. If a stage succeeds, exactly four isomorphism
classes of everywhere locally soluble covers occur over that stage.

Here is the reduction, valid more generally after enlarging \(S\)
to contain two, the archimedean places, the primes of bad reduction
of \(X\), those ramifying in \(L\) and enough primes to kill the
class group of \(L\) away from \(S\). Work on the smooth proper
model away from \(S\). Extend \(H\) by closing up a divisor and
scale the rows \(\ell_i\) by a single element of \(L^\times\)
to have vertical order zero everywhere outside \(S\). The latter
uses principality of fractional ideals over the ring of \(S\)-integers.
At an outside prime, evaluation in an integral generator of the
bundle has even order at every place above that prime. This follows
from the even horizontal divisor and regularity, just as in the
good-prime proof above. Thus (1) forces the valuation parities
of \(\alpha\) over that prime to agree. Remove the common odd
parities by a rational scalar, and the remaining even valuations
by a square in \(L\), again using principality. It suffices to search
\[
  \mathcal O_{L,S}^{\times}/
       \big(\mathcal O_{\mathbb Q,S}^{\times}
                       \mathcal O_{L,S}^{\times 2}\big).
\]
Changing \(\alpha\) by \(b v^2\) changes the matching \(q\) by
\(1/(b^2 N(v))\) and the projective roots by \(1/v\). Conversely
each candidate satisfying the section identity has automatic local
points outside \(S\) and again gives good reduction there, by the
étale extension argument. The same \(S\) works inductively.

There are nine finite places of \(L\) above \(S\). The class
group has order two and is generated by a place above two.
The checker certifies the class group and computes the norm map on
the twelve binary unit generators using sign and the four rational
valuation parities. It has rank four. The five rational unit bits
inject since the point stabiliser \(S_3\) in \(S_4\) lies in no
index-two subgroup. They are in the kernel of the norm on square
classes. The identity \(\prod_i(\ell_i/\alpha_i)=q^2\) fixes one
norm square class, since \(\sum D_i\sim2H\) rationally.
This leaves \(12-5-4=3\) bits and the two choices of sign of
\(q\). In particular this bound concerns global candidates, not
the cost of constructing sections or solving the local equations.

Finally, given one everywhere locally soluble cover of type \([2]\), all others over
the same base curve are twists by \(H^1(\mathbb Q,A[2])\).
Indeed over the algebraic closure they are isomorphic over the
base and the deck translations are exactly \(A[2]\). A twist has
a local point precisely when its image in \(H^1(\mathbb Q_v,A)\)
vanishes, by translating the local origin on the original cover.
Thus the everywhere locally soluble twists are indexed by \(\operatorname{Sel}_2(A)\),
of size four. The criterion represents all of them. At our first
step one witness therefore forces four locally soluble covers over \(C\).
At the next step the negative sign excludes all choices over \(Y\).

## Infinitely many raises preserving the old Selmer space

**Proposition (Transporting the Selmer space at squarefree level).**
Start at either of the squarefree examples of exponent four or eight.
There are infinitely many choices of one additional transvection
prime \(q\) and a semistable elliptic curve of conductor \(Nq\)
with the same marked two-torsion such that
\[
  \operatorname{Sel}_2(A_{\rm old})\subset
  \operatorname{Sel}_2(A_{\rm new}),\qquad
  \dim\operatorname{Sel}_2(A_{\rm new})-
  \dim\operatorname{Sel}_2(A_{\rm old})=
   \begin{cases}1&\text{split multiplicative at } q,\\
                 0&\text{nonsplit multiplicative at } q .
   \end{cases}
\]
The inclusion is inside the same cohomology group. The construction
can be repeated, with the old local equations preserved to any
prescribed finite precision at their bad primes and at two.

**Proof.** Write \(x_t=(at^2+bt)/8\), and take the monic cubic on
the conjugate abscissae as the right side after completing the square.
Subtract \((x+1)^2/4\) to recover \(a_1=a_3=1\). Put
\[
 B=b-at,\qquad F(a,b)=N_{K/\mathbb Q} B=b^3-a^2 b-8a^3,\qquad
 \Delta=-431(F(a,b)/64)^2 .
\]
The last formula follows by taking differences of the three
abscissae. The seeds \((a_0,b_0)\) are \((447,1189)\) and
\((1439,-507)\) respectively. Use subscripts zero for old data,
including \(B_0,F_0\). Let \(S_0\) consist of two and the old
bad primes. It contains every prime dividing \(F_0\).

Choose \(D\) a sufficiently divisible positive integer supported
on \(S_0\) with \(|F_0|\mid D\). Take
\((a,b)=(a_0,b_0)+D(m,n)\). Over each prime in \(S_0\) require
\(B/B_0\) to be as close to one as needed, in particular a square
at every place above it. This follows by increasing the exponents
in \(D\). The translated cubic
\[
               -F(a_0+Dm,b_0+Dn)/F_0
\]
is integral and has constant term \(-1\), hence is primitive
with no fixed prime divisor. The homogeneous form before
translation, \(-\operatorname{sgn}(F_0) F\), is primitive and
irreducible by the minimal polynomial of \(t\). Apply
[Heath-Brown and Moroz, Theorem 1](https://ora.ox.ac.uk/objects/uuid%3Af9bbed32-c170-427e-b683-8fd72a426827/files/m98f5c889f0f41496bdbd5f3cfca2b711)
to obtain infinitely many prime values \(q\notin S_0\).

Write \(\xi=B/B_0\), of norm \(-q\). In particular
\(q\equiv-1\bmod431\) by our choice of precision, so
\((-431/q)=(q/431)=-1\). The valuation of \(F\) at \(q\)
is one, hence \(a\) is a unit there and \(r=b/a\bmod q\)
is the unique linear root of the cubic for \(t\). The other
two roots have the same new abscissa modulo \(q\) since their
sum is \(-r\). The linear root has a different abscissa since
\(3r^2-1\ne0\). This gives a node with discriminant valuation
two. The old reductions stay unchanged by closeness, and
the equation is integral at two by the same choice of \(D\).
This gives the required conductor and permits iteration.

Use ordinary two-descent in the fixed norm-square kernel in
\(K^\times/K^{\times 2}\), as in [Stoll, §4, Proposition 4.2,
Lemmas 4.3–4.4 and Proposition 4.6](sources/stoll-two-descent-hyperelliptic-jacobians.pdf).
A square rescaling of the abscissae clears dyadic denominators
without changing any square classes. The local Kummer subspaces
at \(S_0\) are unchanged for sufficiently high precision. Indeed
represent their finitely many elements by points off the roots
and infinity. At fixed \(x\) the nonzero square giving the ordinate
after completing the square stays a square, and \(x-x_t\) retains
all its local square classes. The local dimensions are unchanged
since the étale algebra is fixed. At infinity the norm kernel
is trivial. At other good odd places the condition is even valuation.

The principal fractional ideal of \(\xi\) is the degree-one prime
\(\mathfrak q\) above \(q\). For any old Selmer representative \(z\)
the valuations away from \(S_0\) are even, and its real sign is
positive by the square norm. Apply [Hilbert reciprocity](sources/milne-cft403.pdf)
over \(K\) to \((z,\xi)\). At the old places \(\xi\) is square,
at infinity \(z\) is square, and away from these and \(\mathfrak q\)
both valuations are even. Thus \(z\) is a square at \(\mathfrak q\).
At the quadratic place over \(q\) it has even valuation and square
norm, hence is square there too, by the residue-field norm. This
proves the inclusion, independently of the sign at \(q\).

There is just one possible new valuation bit, at the quadratic
place, as the norm forces even valuation at \(\mathfrak q\).
Its candidate is \(Z=-q\xi\) of norm \(q^4\), square at all old
places, with valuations \(2,1\) above \(q\). Its linear component
is square. To see this, write \(\xi_1,\xi_2\) for the two local
components. Then \(Z_1=\xi_1^2 N(\xi_2)\). The norm of the
quadratic unit reduces modulo \(q\) to
\[
      a^2(3r^2-1)(b_0-a_0r)/F_0 .
\]
Here the derivative is the product of the differences from the
other two roots. Apply the same reciprocity argument to
\(( (3t^2-1) B_0/F_0,\xi)\). The first entry is positive at the
real place and supported on \(S_0\), since the derivative has
norm \(4\cdot431\). This proves the claimed squareness.

Finally the new local Kummer image at \(q\) has size two.
A point reducing away from the node gives trivial image.
For an integral abscissa away from the node the quadratic component is a unit of
rational residue, hence square, and the norm gives the linear
component. Near infinity the leading term gives the same conclusion
by removing a square (the ordinate squared is asymptotic to \(x^3\)
in the local field). At the node the two conjugate differences
have equal positive valuations and differ by an element of
valuation one, so each has valuation one. The linear component
has residue the double abscissa minus the simple one. This is a
square precisely in the split case, by the tangent cone.
Consequently \(Z\) has the required local image exactly in that
case. The norm and the valuation determine the quadratic
component once the linear square class is specified. Any class
meeting the conditions away from \(q\) differs from an old
Selmer class by zero or \(Z\), since removing the new valuation
bit restores the old good-prime condition at \(q\). All old
classes vanish locally there. This proves the dimension formula.

This construction preserves both initial mod-two classes at
arbitrarily many squarefree levels. It does not identify their
higher lifts or even exclude new rational points. Those depend
on the new curve. Infinitude at either exact exponent and
existence for every \(h\) remain open here. The twist constructions
of Theorems G and H use squared conductor primes and do not supply
this step.

## Replay

Run from the repository root with SageMath 10.9 and PARI/GP 2.15.4.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_squarefree_eight.py
~~~

The checker uses [the cubic and central-value routines](hecke-slice-profiles/replay/check_selmer_line.py).
As a separate check, the positive-sign sum
\(2\sum a_n t^n/n\), \(t=\exp(-2\pi/\sqrt N)\), through
\(B=1\,571\,456\) terms gives \(24.5723<L(A,1)<24.5724\),
including the tail bound \(4t^{B+1}/(1-t)\) from the divisor
bound on \(a_n\). The rank and primary group above were obtained
algebraically.
