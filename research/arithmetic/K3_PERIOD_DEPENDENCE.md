# K3 period ratios from finite point counts

Let \(X_1,\ldots,X_n\) be projective K3 surfaces over \(\mathbf Q\).
Fix \(k=\overline{\mathbf Q}\subset\mathbf C\). Write \(T_i\) for the
rational transcendental part of \(H^2(X_i)(1)\), \(E_i=\operatorname{End}_{\rm Hdg}(T_i)\)
embedded by the holomorphic line, and \(R_i\) for the field over \(k\)
of ratios of periods of any nonzero holomorphic two-form on \(X_i\).
Take all integral two-cycles and omit zero denominators. Rational cycles
give the same field. Isomorphisms of \(T_i\) are rational Hodge
isomorphisms, with no requirement on the pairing or lattice.

The arithmetic and period assertions use different inputs.

* For finite recovery take **one positive integer \(B\)** divisible by
  every prime of bad reduction of every input, with extra factors allowed.
  Use \(b_i(p)=(\#X_i(\mathbf F_p)-1)\bmod p\) at primes \(p\nmid 2B\).
  Put \(L(h,M)=(2^{h+1}M)^{310\cdot 2^{h+1}}\). This is the
  [unconditional cutoff](K3_POINT_COUNTS.md#a-prime-in-each-class).
* For a transcendence lower bound assume **(O) for the one joint sum**
  \(\bigoplus_i H^2(X_i)(1)\). Precisely, every \(k\)-polynomial relation
  on the de Rham to Betti comparison persists on its left translate by
  the connected dyadic group in Betti coordinates. See
  [the orbit input](ZHENG_PERIODS.md) and [the comparison below](#the-comparison).
  Separate instances for the individual surfaces would leave joint
  relations uncontrolled.

## Picard rank one

**Theorem 1 (arithmetic classification).**

Suppose every geometric Picard number is one. The data through
\(L(7056,2B)\) compute the partition by rational Hodge isomorphism
and the unique quadratic character
(possibly trivial) relating the transcendental representations of
each pair in a class. They also compute every \(E_i\). No ERH or
period hypothesis is used.

**Theorem 2 (conditional period formula).**

Suppose every geometric Picard number is one. Under (O), if every
\(E_i=\mathbf Q\) and there are \(s\) classes, then
\[
             \boxed{\operatorname{trdeg}_k R_1\cdots R_n=19s.}
\]
More generally, still in Picard rank one, the answer is
\[
           19s_1+5s_3+s_7,\qquad
 s_d=\#\{\text{classes with }[E_i:\mathbf Q]=d\}.                 \tag{1}
\]
Within a class the fields are equal unconditionally. Under (O) the
fields from different classes are jointly algebraically independent
over \(k\), in the sense that their tensor product injects into
\(\mathbf C\) by multiplication. The right side of (1) is always an
upper bound.

The scalar case has a short group proof below. [The general
classification](#which-factors-can-be-shared) proves the rest of (1)
and treats all Picard numbers. [The last section](#why-a-bad-prime-bound-matters)
shows why the ramification information in Theorem 1 matters even for
two surfaces with scalar endomorphisms.

### The signed test

List the squarefree signed integers \(a\) whose prime factors divide
\(2B\), including \(1\), and retain for the pair \(i,j\) just those with
\[
              b_j(p)=\left(\frac a p\right)b_i(p)
       \quad(p\nmid 2B,\ p\le L(7056,2B)).                       \tag{2}
\]
Join the pair if this list is nonempty. This uses the count **minus
one**. Two zeros impose no condition. A single zero, or a quotient
other than a sign, rejects the pair. In fact no list need be stored.
Use one bit for each generator \(-1\) and \(q\mid 2B\) prime. Write
the Legendre symbols of the generators and the required sign as
powers of \(-1\). Each nonzero comparison becomes one linear equation
in the bits over \(\mathbf F_2\). The proof below shows that a consistent
system has exactly one solution.

Here and throughout use geometric Frobenius. Write \(V_i\) for the
dyadic realization of \(T_i\), with action \(\rho_i\) and trace \(\chi_i\).
[Commelin, Theorem 10.3 and Remark 10.4(iii)](https://content.algebraicgeometry.nl/2019-6/2019-6-028.pdf#page=26)
give the joint Mumford–Tate theorem. Over a finite extension one can
define all divisors, take the indicated twists and project to the
orthogonal complements. Neither side's connected group changes on
extending the number field. In particular for every open subgroup
\(U\subset G_{\mathbf Q}\), its closure contains the joint identity
component \(H_{\mathbf Q_2}\), where \(H\) is the joint Mumford–Tate
group of the \(T_i\). The invariants of \(H_{\mathbf Q_2}\) in a
cross Hom are exactly rational Hodge maps tensored with \(\mathbf Q_2\),
by linear base change. Each \(T_i\) is simple by polarization and
Lefschetz \((1,1)\). A summand missing the holomorphic line and its
conjugate would be algebraic.

Suppose \(T_i\simeq T_j\). As in the
[proof of exact agreement density](K3_MULTIPLICITY_ONE.md#why-the-components-suffice),
the fields coincide as embedded fields \(E\), Galois over \(\mathbf Q\).
On \(G_E\) the two representations identified by a Hodge isomorphism
differ by a finite character with values in \(E^\times\). Indeed
absolute Hodge transport acts on the \(E\)-line of maps by \(g\alpha/\alpha\)
there, for the scalar \(\alpha\) on rational de Rham generators. Its
kernel is open. Since \([E:\mathbf Q]\mid21\), \(E\) is totally real
and the character is a sign. It extends in this case by the formula
\[
                        \epsilon=\det\rho_j/\det\rho_i .
\]
Both determinants are signs by orthogonality and on \(G_E\) the
21st power of the sign is itself. Outside \(G_E\) both traces vanish
by [trace support](K3_POINT_COUNTS.md#the-field-from-the-transcendental-trace).
Thus the characters of \(V_j\) and \(V_i\otimes\epsilon\) agree
everywhere, giving an isomorphism by semisimplicity. The sign is
unramified away from \(2B\), hence occurs in the list. In fact at
any common good prime one may use a different coefficient prime
to see unramifiedness on the Hodge Hom. Equivalently, on \(G_E\)
the sign is independent of the realization, and there is at most
one extension as a sign since the index is odd. This also proves
the twist assertion at every coefficient prime.

Conversely test a candidate \(\epsilon=(a/\,\cdot\,)\).
The rational ample class spans the divisor part. The trace formula gives
\(p\chi_i(\mathrm{Frob}_p)=\#X_i(\mathbf F_p)-1-p-p^2\).
Consequently (2) puts \(\chi_j-\epsilon\chi_i\) in
\([-42,42]\cap\mathbf Z\) at every tested prime, by the Weil bounds.
Take stable lattices in \(V_j,V_i\otimes\epsilon\) and use the
[finite value test](K3_POINT_COUNTS.md#finite-sets-of-trace-values)
with trivial auxiliary quotient, \(2^7>84\) and
\(8(21^2+21^2)=7056\). The difference takes values in that finite
set everywhere. It is locally constant, and on any sufficiently
small open coset the sign too is constant. The
[locally constant trace lemma](K3_POINT_COUNTS.md#one-bit-per-prime)
makes the difference zero there. Thus the two representations are
isomorphic after twisting. Restrict to the kernel of the sign and
use the joint Hom calculation. A nonzero rational Hodge map exists,
so the structures are isomorphic. Taking determinants forces uniqueness.
Finally the [ordinarity bits](K3_POINT_COUNTS.md#one-bit-per-prime)
through \(L(3393,2B)\) already recover all the fields. This proves
Theorem 1. In the scalar case the three densities \(0,1/2,1\)
correspond to no survivor, a nontrivial sign and the trivial sign,
respectively. The algorithm never estimates a density.

### The scalar case

A period vector represents the holomorphic line in Betti coordinates.
It lies in the transcendental space since it pairs trivially with
divisors. Passing to rational coordinates there or twisting all entries
by a Tate factor does not change the ratio field. A rational Hodge
isomorphism carries one line to the other, so projective changes of
coordinates in both directions give equality of fields.

Choose one representative per class. For scalar endomorphisms the
[rank-one Hodge product argument](K3_SIMULTANEOUS_BRAUER_GROWTH.md#fixed-primes)
applies. Over \(k\) the Lie algebra surjects on each simple
\(\mathfrak{so}_{21}\). Exactly one simple ideal supplies each
projection, since images of distinct ideals commute. A repeated ideal
would identify two factors. Type \(B_{10}\) has no diagram symmetry,
so the two vector modules would intertwine over \(k\). Invariants
descend by linear equations, contradicting the choice of representatives.
This excludes higher-order dependencies as well. Connectedness and
dimension give the full product over \(\mathbf Q\), with repeated
copies acting diagonally via the chosen Hodge isomorphisms.

The orbit of the lines is now the product of \(s\) smooth quadrics
in \(\mathbf P^{20}\) over \(k\). Isometries act transitively on
isotropic lines and the determinant can be corrected on the complement
of a hyperbolic plane. Each quadric has dimension 19. The comparison
argument below makes the tuple generic on this product under (O).

## Which factors can be shared

Drop the Picard number restriction. Set \(F_i=E_i\) in the totally
real case and \(F_i=E_i^+\) in the CM case. Write \(f_i=[F_i:\mathbf Q]\),
\(m_i=\dim_{E_i}T_i\). CM type is the case of a CM field with \(m_i=1\).

Work with the simple ideals of \(\operatorname{Lie}(H^{\rm der})_k\).
The Hodge cocharacter \(\mu\) acts by \(z^p\) on type \((p,-p)\).
Call an ideal active if the induced cocharacter in its adjoint group
is nontrivial. Let \(A_i\) consist of the active ideals acting
nontrivially on \(T_i\). Thus a label shared by two \(A_i\)'s is a
single simple ideal of the joint group. Isomorphism of abstract Lie
algebras alone does not give a shared label.

**Theorem 3 (joint projective orbit).**

The orbit of the tuple of lines is defined over \(k\). It is a product
with one factor per
distinct active label. Projection to any subtuple forgets the unused
factors. The table gives the factors used by one surface.
Here \(Q^a\) denotes a smooth projective quadric of dimension \(a\).

| Field and dimension \(m\) | Active simple algebras | Factors over \(k\) |
| --- | --- | --- |
| Totally real, \(m\ge5\) | \(\mathfrak{so}_m\) | \(Q^{m-2}\) |
| Totally real, \(m=4\) | two \(\mathfrak{sl}_2\) | two \(\mathbf P^1\) |
| Totally real, \(m=3\) | \(\mathfrak{sl}_2\) | one \(\mathbf P^1\) |
| CM field, \(m\ge3\) | \(\mathfrak{sl}_m\) | \(\mathbf P^{m-1}\) |
| CM field, \(m=2\) | \(\mathfrak{sl}_2\) | one \(\mathbf P^1\) |
| CM field, \(m=1\) | none | point |

Every overlap requires \(F_i=F_j\) in the given embeddings. Except
for the following possibilities an overlap forces \(T_i\simeq T_j\).
For a nonisomorphic pair the joint orbit dimension drops below the
sum exactly when there is **one common active
\(\mathfrak{sl}_2\)** in these rows.

* A real \(m=4\) with real \(m=3\) or \(4\), or CM-field \(m=2\).
  In every participating four-space the two simple ideals over the
  distinguished embedding must be individually defined over \(F_i\).
* A real \(m=3\) with CM-field \(m=2\).
* Two CM fields with \(m=2\) and **different** embedded CM fields.

The numerical types restrict the possibilities. The common-ideal
test is essential. [Theorem 4](#recovering-the-overlaps) decides it
arithmetically. It also recovers all higher intersections.

### From the group to the orbit

Use Zarhin's Theorems 1.6, 2.2.1 and 2.3.1 in the form of
[Cadoret–Moonen, proof of Proposition 6.2, pp. 14–15](sources/cadoret-moonen-integral-adelic-mt.pdf#page=14).
For the simple weight-zero structure the individual group over \(k\)
has one block per embedding of \(F_i\). It acts by \(\mathrm{SO}_m\)
on the corresponding \(E_i\)-space in the real case (\(m\ge3\)),
or by \(\mathrm{GL}_m\) on a standard space and its dual in the CM
case. Only the distinguished block has nontrivial \(\mu\). The
orthogonal weights there are \(1,0,\ldots,0,-1\). On the unitary
label carrying the holomorphic line they are \(1,0,\ldots,0\), with
their negatives on the dual.

The joint group is connected reductive by polarizability. It projects
onto each individual group by minimality of the Mumford–Tate group.
As in the scalar proof each individual simple summand comes from
exactly one joint simple ideal. Within one surface these ideals are
distinct by surjectivity onto its entire group. The centre acts by
scalars on each labelled space, and the inactive blocks fix the
holomorphic line. The isotropic quadric in dimension four is the
Segre surface of rank-one \(2\)-by-\(2\) matrices for the determinant
form. The two \(\mathrm{SL}_2\)'s act by left and right multiplication
and cover \(\mathrm{SO}_4\) by dimension and finite kernel. Both are
active, since the top line is a tensor of highest lines and the
cocharacter has a unique highest and lowest weight. In dimension
three the isotropic conic is \(\mathbf P^1\). This gives the table.

In each active adjoint factor the stabilizer of the indicated point
is precisely the parabolic \(P(\mu)\) defined by existence of
\(\lim_{z\to0}\mu(z)g\mu(z)^{-1}\). In the orthogonal case it preserves
the line and its orthogonal hyperplane, in the linear case just the
top line on the chosen label. These are exactly the weight flags,
including the two Borel subgroups in the Segre case. This can be
checked before quotienting by the centre, or on the two projective
lines separately. Thus multiple uses of an ideal impose **the same**
parabolic, since all use the same projected cocharacter. The adjoint
group is the product of its simple factors and the orbit is the product
of their quotients just described. This argument also identifies the
projections. For descent conjugate \(\mu\) into a maximal torus defined
over \(k\). It then has integral weights in a split torus, so is defined
over \(k\), as are the resulting top lines, parabolics and orbit maps.
Undoing the conjugation leaves the orbit unchanged. This is the
[flag argument of PR4](PROJECTIVE_PERIOD_RATIOS.md#hodge-filtrations-beyond-the-two-pencils).

### Why the list is exhaustive

If a label \(a\) belongs to \(A_i\), then for \(\sigma\in\operatorname{Gal}(k/\mathbf Q)\)
\[
      \sigma a\text{ is active}\quad\Longleftrightarrow\quad
      \sigma|_{F_i}=1 .                                          \tag{3}
\]
Indeed the projections to individual Lie algebras are rational.
Conjugation moves the embedding block, and within the distinguished
block all its simple summands are active. This uses the action on
ideals, without assuming that \(\mu\) is rational. A shared label
therefore gives equal stabilizers of the distinguished embeddings,
hence equal \(F_i\). A singleton intersection is fixed by \(G_{F_i}\).
For \(m=4\) that forces both ideals to descend individually.

The graded Lie algebra of a shared factor must agree on both sides.
For an orthogonal simple block put \(d=m-2\), for a special linear
block put \(d=m-1\). This is the dimension of degree \(-1\). The total
dimensions are respectively \((d+2)(d+1)/2\) and \(d(d+2)\).
Equality across types forces \(d=1\). In particular
\(\mathfrak{so}_6\simeq\mathfrak{sl}_4\) produces no extra case.

For two orthogonal blocks with the same full set of active ideals
the graded identification preserves the vector module. Here is a
direct verification, including triality in dimension eight. Write the
graded space as \(ke_+\oplus U\oplus ke_-\) after the conjugation above,
with the outer vectors a hyperbolic pair and \(\dim U=d\). Degree
\(-1\) identifies with \(U\) by evaluation on \(e_+\), and degree
zero acts faithfully on it by scalars and \(\mathfrak{so}(U)\).
For \(d\ge3\) an identification on degree \(-1\) must be a similarity,
since the derived degree-zero algebra preserves a unique symmetric
form up to scalar (the standard module is irreducible). For \(d=2\)
it must respect or exchange the two weight lines of the traceless
part, the two isotropic lines, so it is again a similarity. For
\(d=1\) this is automatic. Extend a similarity of multiplier \(c\)
by sending \(e_+\) to its counterpart and \(e_-\) to \(c\) times
its counterpart. The induced identification agrees on degree
\(-1\), hence on degree zero by faithfulness and on degree one
by the perfect Killing pairing with degree \(-1\). Thus there is
a nonzero intertwiner on the two distinguished spaces for the
joint derived group. The centre acts trivially on these orthogonal
modules. Extend by zero on the other labels and descend invariants
by linear equations to obtain a rational Hodge isomorphism.

For two unitary blocks with \(m\ge2\) sharing their simple ideal,
write the distinguished positive spaces as \(\ell\oplus U\).
Any graded identification of the two \(\mathfrak{sl}_m\)'s is
induced by a linear identification of these spaces. Indeed on
degree \(-1\) it identifies \(\operatorname{Hom}(\ell,U)\) on the
two sides. Choose a map of lines, then the induced map of \(U\)'s.
Degree zero acts faithfully on this Hom, and the Killing pairing
finishes the proof as above.

It remains to check the centre. The line of derived intertwiners
between the positive labels is stable under \(H_k\). Consider also
all its Galois conjugates. By (3) both labels of any such pair are
inactive together or active together. In the latter case their
orientations agree for \(m\ge3\). Indeed the traceless grading element
on the positive standard module has eigenvalues
\((1-1/m,-1/m,\ldots,-1/m)\), different as a multiset from their
negatives on the dual. A derived intertwiner matches these grading
elements. For \(m=2\) the orientations still agree if \(E_i=E_j\),
since the distinguished embeddings were chosen on both positive
labels. In all these cases the traces of the full grading operators
are equal as well. Hence \(\mu\) acts trivially on each intertwiner
line (the weight is the difference of the mean weights). Their sum
is defined over \(\mathbf Q\) by Galois descent. The original \(\mu\)
also fixes it pointwise, since it is \(H\)-stable. In weight zero
this makes it a space of rational Hodge maps after descent. Simplicity
gives the claimed isomorphism. If the CM fields differ, a rational
Hodge isomorphism is already impossible by the holomorphic embeddings.

This covers every case including an overlap of both ideals for two
real four-spaces. Conversely isomorphic structures use identical
labels by equivariance of every Hodge map. In Picard rank one the
only \(([E:\mathbf Q],m)\) are \((1,21),(3,7),(7,3)\), all totally
real. No exceptional pair occurs. The full twisted group is the
product of the individual restricted orthogonal groups over class
representatives. Indeed any shared inactive ideal could be moved to
an active one by conjugating its embedding block. There are no
central torus factors and the Lie algebra gives equality by dimension.

### The comparison

Apply [the projective genericity step of PR2](PROJECTIVE_PERIOD_RATIOS.md#simultaneous-comparisons)
to the **full twisted second cohomologies**. These are allowed smooth
projective systems tensored with a Tate line in (O), with algebraic
de Rham top lines. Connected monodromy is trivial on the divisor
summands and equals \(H\) on the rest by Commelin. There is no need
to present a conjectural projector. A multihomogeneous \(k\)-equation
at the tuple becomes a polynomial equation in the comparison entries
by evaluating on the chosen algebraic columns. Under (O) it holds
on the entire joint orbit. As this orbit is defined over \(k\), the
tuple is \(k\)-generic there. This uses only the orbit assertion of
[Theorem 7.3, §§5.3 and 8.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf),
with its underlying estimates assumed. No auxiliary relative periods
are required.

For every subset \(I\) this gives
\[
  \operatorname{trdeg}_k\prod_{i\in I}R_i
     =\sum_{a\in\bigcup_{i\in I} A_i}\dim D_a,                    \tag{4}
\]
where the product denotes compositum and \(D_a\) is the corresponding
factor in the table. The empty compositum is \(k\). The upper bound
follows without (O) by orbit containment. This proves Theorem 2 and
the conditional interpretation of Theorem 3. More precisely, the
factors are rational over \(k\) by projection from a point on a
quadric or by an affine chart. Take separate rational coordinates
on each. Under (O) their values are jointly algebraically independent
and each \(R_i\) is generated by exactly the groups of coordinates
labelled by \(A_i\), since the respective orbit maps are projections.
In particular intersections are the fields of the common coordinates
(by independence of the remaining variables). Even without (O),
a shared factor has the same point under the indicated
\(k\)-identifications. Its field of definition over \(k\) is then
contained in both ratio fields. Its transcendence degree still
requires a lower bound.

For comparison, [Desai, Theorem 7.1 and Example 7.5](https://hexagonmath.org/pdf/2612.01676v1)
give the single-surface dimensions \(m-2,m-1\) and the entries
\(19,5,1\). The joint assertion needs the identifications of the
active factors and a simultaneous orbit input.

## Recovering the overlaps

**Theorem 4 (all Picard numbers, arithmetic).**

From \(B\) and the residues through \(L(7744,2B)\) one can compute the
Hodge partition,
all \(E_i,m_i\), and the labelled subsets \(A_i\) up to simultaneous
renaming, with their factor dimensions. In particular every orbit
dimension on the right of (4) is computable without the period input.
This is a termination result. The internal searches can be much larger
than the bound on primes queried from the original surfaces.

### Hodge equivalence

Use [residue recovery](K3_POINT_COUNTS.md#counts-modulo-the-residue-characteristic)
for ranks and fields. For each pair enumerate the Galois fields
\(K/\mathbf Q\) of degree at most \(16000\) unramified outside \(2B\)
by [bounded enumeration](K3_POINT_COUNTS.md#effective-enumeration).
Test whether the residues agree at all input primes splitting completely
in \(K\). Accept a pair if some \(K\) passes.

Indeed on \(G_K\) the difference \(\chi_i-\chi_j\) is then finite-valued.
Use the finite value test at depth parameter 7 on the two transcendental
lattices with the identity class in \(\operatorname{Gal}(K/\mathbf Q)\).
The divisor traces are integers, so the same set \([-42,42]\cap\mathbf Z\)
works, and \(8(21^2+21^2)+14=7070\le7744\). Local constancy again
gives equality on \(G_K\). Semisimplicity on this open subgroup and
the connected Hom calculation give a Hodge isomorphism.

In the other direction [the field of the maps](K3_MULTIPLICITY_ONE.md#why-the-components-suffice)
is \(L'=E(\alpha)\), normal over \(\mathbf Q\), unramified outside
\(2B\) since the representations are. All Hodge maps are fixed on
\(G_{L'}\), so this field passes. Its relative degree \(u\) is the
order of a root of unity in \(E\). Thus \(\varphi(u)\le [E:\mathbf Q]\le20\)
and \(u\le2\varphi(u)^2\le800\), by the prime-power formula (only
the factor at two can lose a factor two). This proves the search bound.
It avoids assuming descent of a character from \(G_E\) to \(G_{\mathbf Q}\).

### Counting the shared projective lines

Keep one representative per Hodge class. All factors of dimension
greater than one are now private by Theorem 3. Ignore the point rows.
Group the remaining surfaces with only \(\mathbf P^1\) factors by
the common embedded \(F\), of degree \(f\). For any sublist \(I\) of
such a group write \(H_I\) for its joint twisted Mumford–Tate group.
Then
\[
  \left|\bigcup_{i\in I}A_i\right|
   =\frac{\operatorname{rank} H_I-z_I}{f},\qquad
           z_I=\dim H_I^{\rm ab}.                                \tag{5}
\]
Here rank means geometric maximal torus dimension. The derived Lie
algebra is a sum of copies of \(\mathfrak{sl}_2\), each of rank one.
Each ideal lies over an embedding of \(F\) independent of the surface
where it is read. Indeed, conjugate that embedding on one surface
back to the distinguished one. The ideal becomes active, so its
embedding on every other surface using it is distinguished as well.
Galois transitivity now gives equally many ideals over each embedding.
This proves (5), even when conjugation exchanges the two ideals of
a four-space. Projection to a sublist keeps precisely the ideals it
uses. The union sizes for all sublists determine the number of labels
with each exact incidence set by inclusion-exclusion. Explicitly
the number supported inside \(J\subseteq I\) is the full union
size minus the union size for \(I\setminus J\). Invert these subset
sums and restore repetitions.

To compute \(z_I\), take determinants on all the CM-labelled spaces,
including both conjugate embeddings. The common kernel on \(H_I\)
has identity component \(H_I^{\rm der}\). In fact a central Lie
element projects to zero on every orthogonal factor and to scalars
on the linear factors, detected by the determinant differentials.
The determinant image is the smallest rational subtorus of the
product of the \(\operatorname{Res}_{E_i/\mathbf Q}\mathbf G_m\)
containing the projected \(\mu\), by minimality in weight zero.
Its dimension is the rational rank of the Galois translates of
**one simultaneous vector**. In each CM field place \(1\) at the
distinguished embedding, \(-1\) at its conjugate and zero elsewhere.
Permute all entries by the same element of the Galois group of the
compositum. These are precisely the determinant weights, and the
span computes the subtorus up to isogeny. With no CM labels use zero.
This subtraction prevents shared central characters from being counted
as projective dependencies.

### A finite rank test

Here are details for the remaining rank in (5). They work for any
sublist. A related use of Frobenius polynomials is
[Zywina, Theorem 1.1 and §1.6](https://arxiv.org/pdf/2009.07441)
for abelian varieties, under the two hypotheses of that theorem,
with generic primes and a probabilistic algorithm. We need a certified
stopping rule for K3 surfaces. We test identities on a finite list
of candidate tori.

**Get access to characteristic polynomials.** Use the
[matching presentation search](K3_POINT_COUNTS.md#computing-the-rank)
for each surface. Briefly, enumerate smooth projective K3 presentations
\(Y_i\) with certified excluded primes dividing \(B_i'\). The finite
input computes any further residue outside \(2B\) by the finite-depth
trace test. Compare outside \(2BB_i'\) through \(L(7744,2BB_i')\).
The search terminates because a presentation of the original surface
occurs. A match has isomorphic dyadic transcendental representation.
Taking these isomorphisms together preserves joint connected monodromy,
and adjoining all divisor spaces adds only finite images. Hence the
rank sought equals that of the connected closure on the **full**
twisted cohomologies of the \(Y_i\). Put \(M=2B\prod B_i'\).
At \(p\nmid M\), counting on these found equations over
\(\mathbf F_{p^j}\), \(1\le j\le22\), gives the power traces
\((\#Y_i(\mathbf F_{p^j})-1-p^{2j})/p^j\), hence the characteristic
polynomials by Newton identities. This introduces no further oracle
input.

**A finite list.** Put \(N=22|I|\), with the empty case immediate.
Over an algebraic closure, diagonalize a maximal torus of the connected
group on this \(N\)-space. Its image has rational cocharacter space
\(W\subset\mathbf Q^N\) spanned by vectors in \(\{-1,0,1\}^N\).
To see this on the Hodge side, take a rational maximal torus and
conjugate the simultaneous \(\mu\) into it. Take the span of its
Galois and Weyl translates. All have the same weight multiset on
the rational representation. The span surjects on the cocharacter
space of the abelianization by minimality. It contains the coroot
space of every simple factor. Indeed every such factor is hit
nontrivially by some translate, by the embedding description above.
Subtract a reflection moving this projection to get a nonzero
multiple of a coroot there. Weyl translates span the factor by
irreducibility of its root system. This proves the assertion, which
passes to the dyadic group by joint Mumford–Tate. Enumerate all spans
of subsets of that finite cube.

**Remove components.** Let \(e=|\mathrm{GL}_{22}(\mathbf Z/4)|\).
For any joint image element \(g\) on the integral lattices, \(g^e\)
is the identity modulo four and belongs to the identity component
of the algebraic closure. Indeed its eigenvalues lie in
\(1+4\mathcal O_{\overline{\mathbf Q}_2}\) since \((g^e-1)/4\)
is integral. This group has no nontrivial torsion, by the binomial
expansion (odd powers preserve the valuation of the difference from
one and squaring increases it by one). Thus the eigenvalue relation
lattice is saturated. The closure of the cyclic semisimple part is
the connected torus cut out by these relations, as follows by
independence of distinct exponential sequences. The unipotent part
lies in a connected one-parameter subgroup by logarithm and exponential.
Both parts belong to the algebraic closure by Jordan decomposition,
and the unipotent powers are dense in that subgroup if nontrivial.
This proves the assertion. Conversely the Zariski closure of these
powers contains the full connected group. Indeed the original image
is dense in its closure, and raising to \(e\) on the connected group
is dominant by its differential at the identity.

**Test one candidate \(W'\).** Take an integral basis \(b_j\) of
\((W')^\perp\cap\mathbf Z^N\) and split each vector into its positive
and negative parts. For eigenvalues \(x\) of \(g^e\), require every
coefficient in \(t\) of
\[
  \prod_{\sigma\in S_N}
   \left(\sum_j t^j
      \big((\sigma x)^{b_j^+}-(\sigma x)^{b_j^-}\big)\right)       \tag{6}
\]
to vanish. This means some ordering lies on the candidate subtorus,
since a polynomial ring over a field is a domain. An empty sum is
zero. Each coefficient is symmetric integral in the eigenvalues
of \(g\) itself, using \(x_r=\lambda_r(g)^e\). Express it in elementary
symmetric functions by symmetric polynomial division. Monomials in
these functions are traces of tensor products of exterior powers,
including the trivial representation. Therefore each coefficient
is an explicit integral linear combination of traces on stable lattices
unramified outside \(M\). Apply the finite value test with set \(\{0\}\),
parameter \(1\) and trivial quotient. For block dimensions \(d_j\)
it suffices to check through \(L(2\sum d_j^2,M)\), omitting identically
zero expressions. Every operation involves finite integer or rational
arithmetic.

The true torus passes by conjugacy of maximal tori and the semisimple
part of each powered element. For a passing candidate the polynomial
identities hold on the entire connected group by the power argument.
In particular the true diagonal torus lies in the finite union of
permutations of the candidate. Irreducibility forces containment in
one of them. The minimum passing dimension is therefore precisely
\(\operatorname{rank}H_I\). This finishes Theorem 4.

## Examples of all the exceptional pair types

Let \(A,B',C\) be pairwise geometrically nonisogenous non-CM elliptic
curves over \(\mathbf Q\), and \(D,D'\) elliptic curves over \(\mathbf Q\)
with CM by different fields, for example \(y^2=x^3-x\) and
\(y^2=x^3+1\). Write \(u,v,w\) for the respective non-CM period
ratios. Write \(E_D,E_{D'}\) for the CM endomorphism fields.
For \(K(P,Q)=\operatorname{Km}(P\times Q)\) one obtains

| Surface | \(E,m\) | Ratio field |
| --- | --- | --- |
| \(K(A,A)\) | \(\mathbf Q,3\) | \(k(u)\) |
| \(K(A,B')\) | \(\mathbf Q,4\) | \(k(u,v)\) |
| \(K(A,C)\) | \(\mathbf Q,4\) | \(k(u,w)\) |
| \(K(A,D)\) | \(E_D,2\) | \(k(u)\) |
| \(K(A,D')\) | \(E_{D'},2\) | \(k(u)\) |

Indeed [Kummer pullback and Künneth](K3_POINT_COUNTS.md#two-different-lattices)
identify second cohomology with that of the product plus sixteen
divisor lines over \(\mathbf Q\) in Betti realization. The top vector
on the cross term is the tensor of the two elliptic period vectors.
Their individual ratios can be read back from the rank-one matrix,
and a CM elliptic ratio is algebraic by the endomorphism action.

For detail, the Hodge group of a non-CM elliptic curve is
\(\mathrm{SL}_2\). Its connected reductive subgroup in \(\mathrm{SL}_2\)
cannot be a torus by the scalar commutant. Hodge maps in degree one are
rational homomorphisms by clearing denominators on the lattices.
Thus the three non-CM groups form a product by the simple-ideal
argument, since all automorphisms of \(\mathfrak{sl}_2\) preserve
its two-dimensional module. A CM elliptic factor contributes a
one-dimensional torus with opposite characters, independent of the
semisimple product. For the square the transcendental module is
\(\operatorname{Sym}^2 H^1(A)(1)\), the alternating line being
algebraic. For the unequal pairs it is the full twisted cross term
since there are no Hodge maps. Taking commutants gives the stated
fields (for a CM partner the two distinct character spaces give
commutant dimension two). The two real four-spaces are nonisomorphic
because different simple factors act trivially on them. The shared factor is the one acting on
\(H^1(A)\). Thus all listed pair types occur over \(\mathbf Q\) already for \(F=\mathbf Q\).
The field identities are unconditional. Under (O), \(u,v,w\) are
jointly independent by the product just computed. For instance the
last two rows together have rank three, with two independent CM
determinants (conjugate just one of the two imaginary quadratic
fields). Equation (5) gives one projective line. The second and third
rows have rank three and no centre of positive dimension, giving
three projective lines out of four occurrences.

For explicit choices take \(y^2=x(x-1)(x-a)\) at \(a=3,4,8\).
The short check below uses the [two-centralizer argument](K3_POINT_COUNTS.md#two-different-lattices).
At \(p=13,17,19\) the respective rows of traces are
\((-2,-2,2),(-6,2,-6),(4,4,-8)\). They follow by subtracting twice
the number of inputs yielding a nonzero square from \(p-3\). The counts
in the same order are \((6,6,4),(10,6,10),(6,6,12)\).
The Frobenius eigenvalue ratios have infinite order since
\(a_p^2/p-2\) is nonintegral. The centralizer algebras over
\(\mathbf Q_3\) of every positive power are determined by the
square classes of \(a_p^2-4p\), respectively
\[
 (-3,-3,-3),\qquad(-2,-1,-2),\qquad(-15,-15,-3).
\]
The first row is ramified and the second split or unramified.
The geometric endomorphism algebra tensored with \(\mathbf Q_3\)
embeds in both centralizers, excluding CM. Every two columns differ at some row since
\(-2\) is a square in \(\mathbf Q_3\) and \(5\) is not.
An isogeny over a finite extension would intertwine a common power
at each prime, impossible.

## Why a bad-prime bound matters

**Proposition 5 (no unrestricted oracle algorithm).**

With no input
besides an oracle returning exact counts at good primes and a bad
symbol otherwise, no deterministic algorithm terminating on every
promised pair can compute \(s\), even in the scalar rank-one case.
Assuming (O) for every such pair, the same holds for the requested
transcendence degree.

Use [Zheng's quartic pencil, ZQ1](ZHENG_QUARTIC.md) at positive
integers \(t\equiv-3\bmod35\), restricting to \(t(t-1)\) squarefree
away from \(2,3,5,7\). Call this set of parameters \(P\).
For \(p>7\) the displayed model is smooth if \(p\nmid t(t-1)\).
Otherwise the prime is genuinely bad. Indeed the
[geometric orders and specialization calculation](ZHENG_MIXED.md#inertia-at-every-indexing-prime)
gives projective inertia of order \(27\) at contact one with zero
and \(2\) at contact one with one on the primitive dyadic space.
Specifically the quartic's two local orders are prime to \(p\),
and adjoining the corresponding root of the local parameter kills
the monodromy after normalization by purity. A valuation-one
specialization realizes that cyclic inertia surjectively. This part
of the calculation uses only the contact order, with no restriction
to the prime-indexed sequence there. Nontrivial inertia precludes good
reduction by smooth proper base change. The primes 5 and 7 are good
throughout. Thus away from 2 and 3 each individual oracle answer on
\(P\) is determined by the parameter modulo that prime.

Every nonempty congruence class in \(P\) admits the further restriction
\(t\equiv q\bmod q^2\) for any fresh prime \(q>7\) coprime to its
modulus. To check this, fix the old prime conditions to at least
second powers using one existing member, include the progression
modulo 35, and impose the new condition by CRT. For remaining primes
\(p>7\) discard the two classes \(0,1\bmod p^2\). The finite sieve
through \(Y\) has density at least the reciprocal of the fixed
modulus times \(\prod_{p>7}(1-2/p^2)>0\). Up to \(x\) the tail for
\(t>1\) costs \(O(x/Y+\sqrt x)\) by summing \(2(x/p^2+1)\) through
\(\sqrt x\). The same sieve starting with just \(-3\bmod 35\) gives
nonemptiness of \(P\).

Color \(P\) by the two answers at 2 and 3. There are finitely many
colors by the Weil bounds. Some color is dense in a nonempty
congruence class relative to \(P\). Otherwise one could successively
refine a nonempty class to avoid each color. Fix \(t\) of this color
there. Run the proposed algorithm on the repeated surface \(S(t),S(t)\).
After it stops, refine the class through \(t\) by every queried prime
greater than 3. Take a fresh \(q>7\) also avoiding \(t(t-1)\).
The further restriction just proved contains a member \(t'\) of the
same color. The pair \(S(t),S(t')\) gives the identical transcript.
But at \(q\) the projective inertia groups have orders 1 and 27,
so the representations cannot be quadratic twists. Theorem 1
therefore distinguishes \(s=1\) from \(s=2\), a contradiction.
This also rules out an oracle using just residues. Equations with a
certified smooth model away from finitely many primes supply the
missing exclusion multiple.

## Review scope

These are written arguments. A local CPython 3.12.3 rerun of
[the ZQ1 checker](verify_zheng_quartic.py) reproduced the certificates
at 5 and 7. It does not check the inertia argument or the period input.
The quantitative ingredient is the finite trace test, including the
unconditional prime estimate. The matching presentation and torus
searches are existence algorithms,
with no practicality claim. The single-surface comparison is cited
for context. No independent verification of (O), external review,
formalization or priority determination is claimed. Independent
review should check the sign extension, Galois descent of the
unitary intertwiner lines, the two rulings, the finite torus test
and the contact-one use of the quartic calculation.
