# One excess Hecke relation over two imaginary quadratic fields

At the restriction of the level-431 representation, the minimal marked integral
comparison fails over both \(\mathbb Q(\sqrt{-7})\) and
\(\mathbb Q(\sqrt{-31})\). A single count detects both failures.
At sufficient precision the selected Hecke algebra needs **one more relation**
than the Galois problem allows. At discriminant \(-31\), four dimensions of
the reduced algebra disappear on cohomology with binary coefficients. The
calculation below keeps them.

The [normalised special fibre](HECKE_BIANCHI_MARKS.md#removing-a-possible-cubic-relation-at-minus-thirty-one)
shows that the Galois length at minus thirty-one is exactly 18,
and the [integral kernel calculation](HECKE_BIANCHI_MARKS.md#one-missing-binary-class-conditional-on-existence)
identifies the missing class if a full marked map exists. The
initial bounds below are inputs to that proof.

Use \(W=\mathbb Z_2,\ k=\mathbb F_2\), the effective projective
\(\Gamma_0((431))\), trivial central character, and the conventions of
[the split Bianchi comparison](HECKE_BIANCHI_COMPARISON.md#the-galois-calculation).
Write \(R\) for the classical marked ring with cyclotomic determinant,
tame transvections with variable quotient signs at both level primes and
the two separate finite flat ordered ordinary units at two. Write \(T\)
for the image in the derived category of the localised integral complex,
including the spherical operators and the normalised signs.
The computations concern a specified subalgebra \(U\subset T\).
In the table \(e\) is the relative embedding dimension,
\(n\) the exponent in the precision \(2^n\), and \(\mu\) counts module
generators over the relevant local algebra. Write \(C_d=\mathbb Z/d\).

| Invariant | \(-7\) | \(-31\) |
|---|---:|---:|
| Class numbers of base and relative cubic | 1, 2 | 3, 3 |
| \(e(R)=e(U)\) | 7 | 6 |
| Upper length of \(R/2\), attained by \(U/2\) | 32 | 18 |
| Dimension of the image on \(H^1(C\otimes^{\mathbf L} k)\) | 32 | 14 |
| \(n\), length of \(U/2^n\) | 8, 86 | 7, 58 |
| \(\mu(U[2]),\ \mu((U/2^n)[2])\) | 2, 3 | 5, 6 |
| Minimal relations of \(U/2^n\) over \(W[[X_1,\ldots,X_e]]\) | 16 | 15 |
| Upper bound for \(R/2^n\) over the same base | 15 | 14 |

The first column uses the [earlier field and symbol calculation](HECKE_BIANCHI_COMPARISON.md#the-automorphic-calculation-at-431)
and a new relation count. The second uses its own field and symbol inputs.
Neither column assumes a Galois representation with Hecke coefficients.

## A test by counting integral relations

**Theorem (Relation obstruction).**
Suppose the two split dyadic local
rings are as in [the three-socle-class theorem](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex)
and the [one-excess-equation hypotheses](HECKE_BIANCHI_COMPARISON.md#the-galois-calculation)
hold. For \(n\ge1\), put \(V=U/2^n\), where \(U\) is a finite local
\(W\)-algebra of residue field \(k\) acting in a commutative image \(T\)
of the same kind. Suppose

* \(U/2\to T/2\) is injective and \(\dim_k U/2\) reaches an upper
  bound for \(\dim_k R/2\).
* For a minimal set \(v_1,\ldots,v_e\) of relative algebra generators
  in the maximal ideal of \(V\),
  \[
       \dim_k H_1(2,v_1,\ldots,v_e;V)> e+8 .
  \]

Then \(R\) is not isomorphic as a \(W\)-algebra to \(T\) or any intermediate
image. For integral \(U\) the analogous threshold is \(e+7\).

**Proof.** Equality forces the intermediate image to equal \(U\) by
Nakayama. The ambient product of the two framed rings with \(g\) smooth
variables has \(14+g\) variables and twelve minors. The global problem
adds \(9+g\) equations. If its relative embedding dimension is \(e\),
eliminate \(14+g-e\) independent linear parts in the regular ambient ring
by formal substitution. This costs that many equations, leaving at most
\(e+7\). Reduction modulo \(2^n\) adds at most one. For a minimal
presentation \(\Lambda=W[[X_1,\ldots,X_e]]\twoheadrightarrow V\)
with kernel \(I\), Koszul homology on \(2,X_1,\ldots,X_e\) computes
\(\operatorname{Tor}_1^\Lambda(k,V)=I/\mathfrak m_\Lambda I\).
Any two minimal generating tuples are related by substitution invertible
on the relative cotangent space, hence by a formal automorphism.
The same reasoning works integrally. \(\square\)

For computation write \(L=\operatorname{length}_W V\). The first
differential has image of length \(L-1\). If the six or seven
multiplications and multiplication by two are \(M_i\), the second
differential has columns with \(M_j\) in row \(i\) and \(-M_i\) in row
\(j\) for \(i<j\). Thus the test counts \(eL+1-\operatorname{length}(\operatorname{im} d_2)\).
The image lengths are 587 and 334, respectively. All lengths here count
binary digits. In both examples \(U\) has an augmentation to \(W\) by a
rational base change at 431. Centering the variables at that point makes
\(I\subset(X_1,\ldots,X_e)\) in the integral presentation. Then \(2^n\)
adds exactly one minimal relation, by evaluation at zero and cancellation
of \(2^n\) in \(W\). The integral counts are therefore 15 and 14.

## The arithmetic contribution to the count

**Proposition (Varying the base).**
Let \(F\) be imaginary quadratic of odd class number with 2 and
431 split. For the restriction of the same level-431 representation put
\(K=F(r)\), \(r^3-r-8=0\), and \(\rho_K=\dim_k\mathrm{Cl}(K)[2]\).
With the same marks one has
\[
                        e(R)=6+\rho_K.
\]
If the special fibre is finite the integral relation bound is
\(13+\rho_K\), and at finite precision it is \(14+\rho_K\).

**Proof.** The quadratic resolvent is ramified at 431, so the residual
image remains \(S_3\). Use the trace-zero permutation basis
\(E_{12},E_{21},I+E_{12}+E_{21}\).
By Shapiro, the allowable square classes have even valuation except at
the simple primes of \(K\) over 431. Indeed the tame trace reads the
inertia square at the exchanged pair. Vanishing of this bit suffices
at first order by the transvection basis. At two the finite flat test
gives unit classes, with no further linear restrictions by the framed
minor presentation.

The kernel of all valuation parities has dimension \(3+\rho_K\) by
the square-class sequence: \(K\) has three complex places, unit rank
two and one root-of-unity direction modulo squares. Both simple-prime
parities are available independently. For each level prime of \(F\)
take a generator of an odd principal power. In \(K\) its valuation
at the ramified prime is even and that at the simple prime is odd.
Conjugation by a trace-one matrix removes one direction, the class of
\(-431\), as in the [split calculation](HECKE_BIANCHI_COMPARISON.md#the-marked-special-fibre-at-431).
The two ordinary marks each supply one further direction. Thus the
count is \(3+\rho_K+2-1+2\). The odd base class number ensures tame
detection of the dual invariants, giving the asserted bounds by the
relation obstruction. \(\square\)

## Field calculation at discriminant minus 31

**Proposition (Six tangent directions).**
For \(F=\mathbb Q(\sqrt{-31})\)
the relative embedding dimension of \(R\) is six and
\(17\le\dim_k R/2\le18\). If the upper bound holds,
\(\mu_R(R[2])\le5\).

**Proof.** Put \(o=(1+\sqrt{-31})/2\), \(K=F(r)\) with \(r^3-r-8=0\).
The two roots of \(o^2-o+8=0\) at 431 are 206 and 226.
The element \(\pi=19+2o\) generates the first prime. Two splits, and
the rational cubic has three dyadic embeddings. Its quadratic resolvent
is distinct from \(F\), so the image remains \(S_3\). The certified
class groups of \(F,K\) are both \(C_3\). The odd base class number
gives the needed injectivity on dual invariants. As in the
[rank-four quotient](HECKE_BIANCHI_COMPARISON.md#the-marked-special-fibre-at-431),
ramification at 31 makes restriction injective on the rational marked
functor, giving the rank-four base quotient.

The preceding proposition gives six directions. Use coefficients
\((a+x+y,b,x,y)\) on \(-1,\pi\) and the two fundamental units in the
[checker](hecke-slice-profiles/replay/check_bianchi_31.py), and keep
both ordinary marks.

In order \(2r+1=1,3,7\bmod8\), the residue triples are

| \(2o+1\bmod8\) | \(-1\) | \(\pi\) | first unit | second unit |
|---|---|---|---|---|
| 1 | 777 | 333 | 573 | 753 |
| 3 | 777 | 555 | 573 | 753 |

Read residues \(3,7\) for reciprocity at \(-1\), and \(3,5\) for
reciprocity at 2. Calling the two diagonals after subtracting the
ordinary mark \(z,h\), this gives
\[
 L=\begin{pmatrix}a+b&x&z&y\\y&a+b&x&z\end{pmatrix},
 \qquad
 M=\begin{pmatrix}a&x&h&y\\y&a&x&h\end{pmatrix}.
\]
The marks have shifts \(z+b+x+y,h+b+x+y\). At the ramified primes of
\(K\) remove powers of \(-431\) before taking quadratic residues.
The sign shifts are \(a+b,a\). The two first minors sum to \(b^2\),
so it suffices to add \(a^2\). The initial algebra from these thirteen
quadrics has Hilbert function \((1,6,9,2)\). This proves finiteness,
hence the one-excess-equation calculation applies.

There are \(8+g\) independent linear cuts. After these, the actual
square equation for the second sign has leading term \(a^2\), independent
of the minors. Its coefficient on the last cut must be a unit, so
it can replace that cut. In the regular six-variable ambient ring
modulo two the thirteen equations now have twelve independent quadrics.
No additional quadratic is possible. Only one independent combination
has order at least three. In degree three this can remove at most one
of the two remaining classes, since all other cubic consequences are
linear multiples of quadrics. This proves the lower bound.

Here is why the cyclic torsion argument at discriminant \(-7\) needs
modification. Retain one linear cut \(f\) until last. Extend the tangent
space by a direction with coordinate \(t=\operatorname{in}(f)\), replacing
the columns of \(L,M\) by
\[
 ((a+b+t,y),(x,a+b+t),(z,x+t),(y+t,z)),\qquad
 ((a+t,y+t),(x+t,a+t),(h+t,x+t),(y,h+t)).
\]
Such a direction exists in the ambient tangent space since the framed
entries are independent there. It is transverse, for instance the two
upper inertia entries differ by \(t\). Choose the other linear cuts
to vanish on it. Lift the sign shift with zero additional coefficient
of \(t\) by adding a multiple of \(f\). Its square equation still
replaces the nonlinear cut. Let \(S\) be the quotient before imposing \(f\).

The initial minors in these seven variables together with \(a^2\)
give a finite graded algebra \(D\) of length 32. In fact
\(\operatorname{gr}(S/2)=D\). To see this, the tangent cone of each
framed input modulo two has the trace-zero homogeneous minors.
The homogeneous quotient is free over the four linear parameters of
P10.1 on the same four basis elements. Reduction by the four
parameters gives \((1,3)\), hence graded
generation. Independence follows directly by taking initial forms
in the triangular parametrisation in P10.1. With \(s\) in the
coefficient field the parameters map to \(t,u,vs^2,us^2+v\) and
the basis to \(1,us,us^2,vs\). Writing \(w=us^2+v\), the fourth-degree
expression \(vs^2=us^4+ws^2\) gives independence by degrees modulo
four over \(k(t,u,w)\). Thus no extra initial relation occurs.
Taking both factors and the smooth variables gives a Cohen–Macaulay
cone. The \(7+g\) linear cuts and the quadratic sign equation are a
homogeneous parameter sequence on it by the finiteness just checked.
Successive regular initial forms give the claimed equality and the
integral cuts together with two are parameters. Thus \(S\) is finite
free over \(W\).

If the length reaches 18, the associated graded of \((0:f)_{S/2}\)
is \((0:t)_D\) by inclusion and equality of dimensions, both 18.
The latter module has successive radical dimensions \(18,13,7,0\)
by multiplication in \(D\), so five generators suffice after lifting.
The sequence for multiplication by two on \([S\xrightarrow{f} S]\)
surjects \((0:f)_{S/2}\) onto \(R[2]\). This proves the assertion.
In particular the number five on the Hecke side does not by itself
give a contradiction. \(\square\)

## The integral calculation with three cusp classes

**Proposition (The effective 431 complex at discriminant minus 31).**
The localised complex is perfect and self-dual with shift \(-3\).
Its nonzero integral cohomology and the additive structure of the
selected image are
\[
\begin{aligned}
 H^1 &= W^4,\\
 H^2 &= W^4\oplus C_2^6\oplus C_4^2\oplus C_{16}^2\oplus C_{64}^2,\\
 U &\simeq W^4\oplus C_2^8\oplus C_4^2\oplus C_8\oplus C_{16}
                \oplus C_{32}\oplus C_{64}.
\end{aligned}
\]
Here \(U\) is generated by the spherical operators below. It contains
both level involutions. Its reduction has Hilbert function \((1,6,9,2)\).
The two generator counts in the table are five and six.

**Proof.** We give details of the change of field, in particular the
integral symbol presentation and the use of nonprincipal ideals. For
the characteristic-zero conventions see
[Cremona–Thalagoda–Yasaki, §§2–3](https://arxiv.org/pdf/2502.00141#page=6).
Their odd class number argument recovers the trivial-character
eigensystems on the principal component. Here the class group acts by
central translation, permuting determinant components by the square map.
This is simply transitive, so evaluation on the principal component
identifies invariant cochains with the cochains there, with inverse
given by translation. The central correction is essential for the
two nonprincipal dyadic operators.

### Boundary, stabilisers and duality

The cubic is irreducible at three and three is inert. Localise first at
\(T_{(3)}=1\bmod2\). The determinant-one projective group at this level
is torsion-free since \(-1,-3\) are nonsquares at 431. Each of the
three cusp classes splits into four cusps by the two level flags.
Indeed write the integral lattice in the cusp frame as a sum of
invertible ideals using the saturated cusp line and its projective
quotient. The translation ideal maps onto both residue coordinates
by the Chinese remainder theorem in that frame. Thus at each prime
there are just the fixed and moving flag orbits. This also supplies
the two translation orbits at three. The correspondence at three
preserves the ideal class and the flags, since the elementary divisor
at three is principal and the level is prime to three. Upon return,
the scalings of the line and quotient ideals are \(3,1\) or \(1,3\)
up to units. Both ratios act identically modulo two on the translation
lattice. With transfer degrees one and nine, the sum is zero on the
associated graded of boundary cohomology, killing it after localisation.

For the determinant quotient of order two the fixed axes again join
cusps. Their endpoint-preserving centralisers act by units on the two
eigenideals, hence projectively by at most the same involution.
An endpoint interchange would enlarge a finite point stabiliser.
For a stabiliser \(s\) the two fixed sheets at three are still given
by \(1+2(1\pm s)/2\), integral of determinant three, preserving the
two flags and fixing the endpoints individually. Thus the fixed interval
Tate argument in [Boundary and stabilisers](HECKE_BIANCHI_COMPARISON.md#the-automorphic-calculation-at-431)
applies to the absolute and relative complexes. The other sheets cancel
in pairs. After localisation the norm is an equivalence, giving
perfectness and the stated duality. There are no constants, and the
coefficient sequence and duality leave just degrees one and two with
degree one free. The reverse spherical correspondence is obtained by
the adjugate, with the same content and determinant ideal. The central
character is trivial. The two normalisers square to scalars modulo level
elements. These correspondences are therefore self-adjoint. In particular
the pure Ext ideal of the ambient derived endomorphisms has additive
group \((H^2_{\rm tors})^4\). Its intersection with the image is zero
by duality as in [the finite precision argument](HECKE_BIANCHI_COMPARISON.md#the-integral-action-at-finite-precision).
The action on coefficients must still include the maps between free
and torsion coordinates.

### A presentation that retains even stabilisers

With coefficients \(W/2^j\), relative degree one is equivariant Hom
out of the augmentation kernel on the set of cusps in \(\mathbb P^1(F)\).
This follows by applying derived Hom to the augmentation sequence,
using Shapiro on the cusp orbits and their stabilisers. In particular
one must impose \(2v=0\) when an edge is identified with its reverse.
Induce to the full group and index values by bottom rows in
\(\mathbb P^1(\mathbb F_{431})^2\) at \(o=206,226\).

Here are verification details for the finite presentation. The
[discriminant-31 geometry data of bianchi-progs](https://github.com/JohnCremona/bianchi-progs/blob/437ebc5526c2df3b0b0e1d8a7ee48d0bd550396b/code/geodata/geodata_31.dat)
suggest the centres. The checker verifies the cells and cycles using
field arithmetic. For a primitive pair \((a,c)\) use the hemisphere
centred at \(a/c\) of squared radius \(1/N(c)\). The cell of infinity
in the highest-cusp decomposition is above these hemispheres. Use
all integral translates of 0 and the positive and negative entries
in this list, numbered \(1,2,\ldots,12\) in pairs:
\[
 (1+o)/3,\quad 3/(o-1),\quad 3/o,\quad (1+2o)/4,
 \quad(1+2o)/(o-4),\quad(2o-3)/(3+o).
\]

For each centre, the region where its height squared dominates is
given by affine inequalities in the horizontal coordinates. Include
the four translates by \(\pm1,\pm o\) for boundedness and every
intersecting projected disk. The centre distance is then at most two,
so the imaginary coefficient differs by less than one and the real
basis coefficient by less than three. All polygon vertices have
nonnegative height squared, so disjoint disks cannot affect the polygon,
by concavity. These polygons cover the plane by taking a maximum.
At positive vertices the squared height is at least \(2/49\). Check
\[
              |cx-a|^2+N(c)\,\mathrm{height}^2\ge1
\]
for primitive pairs with \(N(c)\le24\) by enumerating the lattice
points within one of \(cx\). At zero height \(x\) is a translate of
\(\sigma=o/2\) or \((1-o)/2\). The nonzero numerator \(2(cx-a)\)
lies in the corresponding prime over two and has norm at least four
since that prime is nonprincipal. Equality \(cx=a\) is impossible for
a primitive pair. The displayed test restricted to the face is affine,
so this proves completeness. The decomposition by all principal cusps
is locally finite in the interior since on a compact set only bounded
denominators can rival infinity.

The dual graph has principal cusps for vertices. Its relations are
reversals and the cycles about ridges: connect interior cell points by
paths, and put paths and contracting disks in general position in
hyperbolic space. Crossings of ridges give precisely those cycles.
The code follows each side midpoint through its neighbouring cells,
normalising after each crossing by the determinant-one matrix taking
the next cusp to infinity. For a sphere of centre \(q\) and lower
left entry \(c\), the new horizontal coordinate on it is the image
of infinity minus \(\overline{x-q}\,\bar c/c\). This verifies closure
and the actual endpoints.

Add edges from incident principal cells to the two nonprincipal cusp
orbits. They are represented by \(\sigma\) above since the conjugate
prime classes are inverse and distinct. Require agreement across each
incident side at a zero-height vertex. This suffices: after sending that
cusp to infinity, the incident cells tile a sufficiently high horosphere
by connected polygons with connected adjacency graph. Indeed the height
comparisons there are between weighted squared distances to lattice
points. In a fixed cusp frame the denominator ideal is discrete, and
above a compact translation parallelogram only the minimal nonzero
denominator norm can win at large height. Its translates give the
ordinary nearest-centre polygons. Thus the value of the added cusp
relative to the principal vertices is well-defined. Equivalently these
relations let one integrate every closed edge assignment to a function
on all cusps up to a constant.

Only the edges from infinity to \(0,o/2,(1-o)/2\) need be stored.
Their pointwise stabilisers are generated by negation or by negation
followed by translation by \(2\sigma\). The first edge also has the
inversion reversal. For centres 3 through 12 the zero-height corners
express the edge through a singular cusp, with both expressions required
at 7 and 8. The first pair is expressed through the triangle starting
with centre 11 and its negative counterpart. The functions
\(\mathrm{comb}\) and \(\mathrm{endpoints}\) verify these identities.
The reductions to the three representative edges respect stabilisers
since the pointwise stabiliser of a principal pair at infinity is
trivial unless twice the other endpoint is integral. After reversals,
the two corner choices and selected cycles, the signed matrix has
264380 rows and 233286 columns. Every ridge cycle is checked either
as a translated relation up to reversal or directly on **all** lifted
columns at their individual precisions. This last test suffices at
every precision through 13 by Smith reduction. No assertion about a
smaller integral presentation in arbitrary precision is needed.

### Projection and action

Binary conjugation exchanges the two level coordinates and the two
singular edges. On invariant variables the folded system has 132871
rows, 116859 columns and nullity 616. For a solution \(v\) first solve
for \(d=v+\bar v\) in the invariant system. Require zero on fixed
coordinates. Subtract the lift with entries \(0,d\) on each pair,
then solve for the invariant remainder. Testing the combined errors
in the second system leaves 42 more kernel vectors. The code checks
the permutation of the binary rows, the rank of the resulting 658
vectors and their original equations. The same procedure gives a
linear section on the image by correcting a particular \(d\) with
invariant kernel vectors. Retain the errors of columns that stop
lifting, as in the [Smith calculation](HECKE_BIANCHI_COMPARISON.md#the-automorphic-calculation-at-431).
At heights one through six the numbers lifting to the next height are
\(613,97,73,57,53,49\) before projection.

Use the primes
\[
 (3),\ (2,0),(2,1),(5,2),(5,4),(7,3),(7,5),
 (19,6),(19,14),(31,16),(101,38),
\]
where \((q,u)\) denotes \((q,o-u)\). For a principal generator use
the usual triangular representatives. Otherwise choose content
\(\mathfrak t=(2,v)\) with \(v=o\) or \(1-o\) so
\(\mathfrak t^2\mathfrak q=(4a+bv)\), and start with
\[
                 g=\begin{pmatrix}2&v\\-bv&2(a+2b)\end{pmatrix}.
\]
It has the required content and determinant since \(v^2=v-8\).
These elementary divisors determine the orbit: locally divide out
the content and take the kernel line at \(\mathfrak q\). Equal lines
give left-equivalent matrices by integrality of their ratio at all
places, and the integral determinant-one group is transitive on the
lines by elementary matrices. Translate on the right so the second
column vanishes there after content removal, using \(v/2\bmod\mathfrak q\)
or zero at the dyadic prime where \(v\) has valuation three. Right
inversion and the \(q\) translations then give all lines. In the
coset frame reindex the row by the adjugate of each representative,
as for principal symbols. Subdivide the transformed edge by descending
Ford disks. Every step strictly reduces the norm of the denominator
in a fixed fractional ideal class. The zero-height endpoints are
handled as singular edges.

For the level involution at \(\pi\) use a normaliser with bottom row
\((431,\pi)\) and determinant \(\pi\), possible by coprimality with
\(\bar\pi\). For a row \((1,x)\) at \(\pi\) take the right representative
\(\left(\begin{smallmatrix}1&x\\0&\pi\end{smallmatrix}\right)\);
for \((0,1)\) take \(\operatorname{diag}(\pi,1)\).
Multiplying the normaliser times the coset frame by the inverse of
this representative gives an integral unimodular frame with respective
rows \((0,1),(1,0)\) projectively at \(\pi\). At the other place use
the adjugate. Interchange the primes for the second sign.

The characteristic polynomial at three contains \((X+1)^{16}\)
exactly. Evaluate the complementary factor and raise to \(2^{11}\)
at precision \(128\), checking idempotence, inverse coordinates and
all order divisibilities. This selects the sixteen columns of heights
\[
                  1^6,\quad 2^2,\quad 4^2,\quad 6^2,\quad 13^4
\]
where the superscripts are multiplicities and 13 is the testing cap.
The four rational eigenpoints at 431 give four distinct cuspidal
[cyclic base changes](https://arxiv.org/pdf/1310.5385#page=1).
The level primes split and the unramified parameters at 31 stay
unramified. Twisting by the quadratic character of \(F\) ramifies
there, ruling out identifications and self twists. The characteristic-zero
cohomology comparison above gives the lower bound four. This exhausts
the liftable classes at height seven. The coefficient sequence now
gives the claimed integral cohomology. The last four projected columns
come from integral cohomology modulo 128 since they lift through
\(13=7+6\), killing the torsion contribution. Here projection commutes
with reduction by uniqueness of the primary idempotent.

On binary coefficients the differences from the residual eigenvalues
are jointly nilpotent, with common kernel dimension four. Their
commutant has dimension 25 and acts by scalars on this kernel, by
solving the commutation equations. Every nonzero summand meets the
kernel. Thus no further commuting idempotent splits the block, by
duality and Nakayama. The two dyadic operators differ by a map of rank
six there. Both are ordinary, so \(T_v=\alpha_v+2/\alpha_v\)
determines the marked unit by Hensel lifting.

### The two reductions of the image

Put \(m_i=2^{\min(s_i,7)}\) for the heights above. On the unscaled
columns use matrices \(X\) reduced by column modulo \(m_j\); on the
actual generators they are \(X'= \operatorname{diag}(m_i) X
\operatorname{diag}(m_j)^{-1}\), reduced by row. Embed the additive
image by
\[
                    H=X\operatorname{diag}(128/m_j)\pmod {128}.
\]
The action on the four free columns has binary dimension four, equal
to the maximum generic rank by the four base changes. It is saturated
on the free part, including the dual by adjointness. The
[finite precision theorem](HECKE_BIANCHI_COMPARISON.md#the-integral-action-at-finite-precision)
therefore identifies the matrix image with \(U/128\). Self-adjointness
and duality over \(W/128\) allow the use of degree one alone.

Start with the identity and close the additive span under the eleven
spherical matrices. The two involutions lie in the resulting span.
This is true integrally as well: adding them keeps the same saturated
free image, so equality at precision 128 implies equality by Nakayama.
Smith elimination gives multiplicities \(8,2,1,1,1,1,4\) for exponents
one through seven and length 58. Only the four free directions attain
seven. In this Smith basis the regular representation modulo two has
radical dimensions \(18,17,11,2,0\). The linear shifts in the stated
operator order are
\[
 b,\ z+b+x+y,\ h+b+x+y,\ b,\ b,\ 0,\ 0,\
 a+x+y+b,\ a+x+y,\ x,\ y .
\]
On the field side these use the sum on a three-cycle and the reading
on the exchanged pair on the square of a transposition. On the
matrix side the checker verifies the dependencies, the two sign shifts
and all the quadratic initial relations modulo the radical cube.

For the kernel of two multiply each Smith basis vector of order
\(2^j\) by \(2^{j-1}\) and divide its embedded entries by 64 to
obtain binary matrices. Left multiplication is by \(X\bmod 2\).
The resulting module has radical dimensions \(18,12,3,0\).
Its kernel on the free columns has dimensions \(14,9,3,0\).
Indeed the latter removes precisely the four free contributions
since the free image is saturated and the torsion exponent divides
64. These are the two claimed generator counts. \(\square\)

## Why the full comparison fails

**Theorem (Persistence at the split level).**
For both fields the
minimal marked comparison \(R\simeq T\) fails. This holds for every
commuting intermediate image containing the specified \(U\).

**Proof.** For discriminant \(-7\) take the thirteen operators in
[the original calculation](HECKE_BIANCHI_COMPARISON.md#the-integral-obstruction).
The binary action already detects \(U/2\), so its inclusion into \(T/2\)
is injective. For \(-31\) the binary action loses four dimensions.
We check that none of them is divisible by two even in the commuting
image at precision 128.

Indeed, take the four rows \(H_i\) representing a basis of the kernel
of \(U/2\) on binary coefficients, in the additive embedding above.
If \(2Z=\sum c_iH_i\) in the embedding, allowing arbitrary lifts of
these classes only changes \(Z\) by an element of \(U/128\).
Each \(H_i\) can be divided entrywise by two, and any solution is
\(\sum c_i H_i/2+64D\) with \(D\) binary. Ignore any order
restrictions on \(D\). Commutation with an operator requires
\[
        XD-DX'=-\sum_i c_i(XH_i-H_i X')/128\pmod2.
\]
Use the actual integral representatives before dividing, with the
input matrices on opposite sides in their respective conventions.
On the left
the simultaneous linear map has rank 230. Adjoining the four right
sides raises it to 234. This excludes every nonzero combination.
In particular \(U/2\hookrightarrow T/2\), without assuming generation
by the selected operators. Applying the relation obstruction to the
two columns proves the result. \(\square\)

One can see when the count first detects the obstruction. For \(i=1,\ldots,n\)
truncate each cyclic order \(2^j\) in \(U/2^n\) to \(2^{\min(i,j)}\)
and use the same multiplication matrices on the quotient. The counts
for \(U/2^i\), in order, are
\[
  \begin{array}{c|rrrrrrrr}
  -7 &14&15&15&15&16&16&16&16\\
  -31&13&14&14&14&14&15&15&
  \end{array}.
\]
Thus any surjection \(R\to T\) would force \(T=U\) and a nonzero
kernel already after reduction modulo 32 and 64 respectively.
This follows by the same dimension argument and the strict relation
inequality at those precisions. Earlier counts alone cannot decide
equality. These are quotients of the integral image. An action
computed only on cohomology at a smaller precision can lose classes.

The argument distinguishes three inputs. Class groups and local
square classes determine the tangent dimension and the initial
length bound. The split dyadic presentations and global equation
count bound the number of integral relations relative to that
dimension. Torsion in degree two and the integral action determine
whether the image violates this bound. The change of cubic class
number eliminates the earlier cyclicity test but preserves the excess
of one relation. This is a sufficient obstruction. Passing the test
does not construct a comparison. The computations give exact counts
for \(U\). The [good traces](HECKE_BIANCHI_MARKS.md#the-full-image-and-the-local-tests)
give \(T=U\) independently of the marked conditions. A marked map
through a proper quotient, or a derived action through such a map,
remains a separate question.

## Replay and scope

From the [replay directory](hecke-slice-profiles/replay/check_bianchi_31.py)
use Sage 10.9 with PARI/GP, g++ and M4RI:

    OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_31.py --both
    sage -python check_bianchi_431_galois.py

Omitting the flag runs only discriminant \(-31\). The flag recomputes
the other field's symbol matrices with its existing solver and applies
the same relation count. The new computation uses that solver's PLUQ
wrapper with eight entries per row. The largest floating-point products
are exact integer sums bounded by \(658(27\cdot128)^2<2^{53}\).
No analytic class-number assumption or precomputed Hecke table enters.
These are internal proofs and calculations. The most useful checks for
a second reader are the nonprincipal cusp incidences, the use of
fixed sheets at three and the two different matrix conventions in the
division test.
