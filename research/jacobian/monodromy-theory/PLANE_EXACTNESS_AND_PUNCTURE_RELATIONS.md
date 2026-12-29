# Does an exact time differential give a puncture relation?

Let \(X\) be a smooth connected affine complex surface with an étale
map \(F=(A,B):X\to\mathbb A^2\) of generic degree \(N>1\).
We allow polynomial coordinate changes of determinant one on the
target, writing \(P,Q\) for the resulting functions on \(X\). Then
\[
             \Omega=dA\wedge dB=dP\wedge dQ
\]
is a global nowhere vanishing volume form. The relative time form
on \(P=t\) is globally exact with primitive \(Q\). For a plane
Keller pair of determinant one we have \(\Omega=dx\wedge dy\).

Write \(K=\overline{\mathbb C(t)}\), let \(U\) be the geometric
generic fibre of \(P\), \(C\) its smooth projective completion and
\(S=C\setminus U\). We take pencils with connected smooth fibres.
A **puncture relation** means a nonzero divisor in the kernel of
\[
             \operatorname{Div}^0(S)\longrightarrow
             \operatorname{Pic}^0(C).
\]
A nonzero divisor going to torsion also suffices, by multiplication.
This kernel is precisely \(\mathcal O(U)^\times/K^\times\) by taking
divisors.

There are three conclusions.

* After the two shears used below, existence of a puncture relation
  is equivalent to existence of a **nonconstant unit on the whole
  surface**. If the image meets every target curve the two groups
  modulo constants agree integrally.
* For every \(N\ge3\) we give globally exact examples with **no
  puncture relations** on rational affine surfaces with zero
  rational first homology. There are also examples of unbounded
  degree with simply connected source.
* There is a positive implication for a family of target lines
  indexed by a rational function on a source covered by polynomial
  curves. It excludes this type of intermediate extension for plane
  Keller maps in every degree.

For the unrestricted plane problem it remains open to force a
relation. Doing so for every putative counterexample in the
normalized coordinates would prove plane inversion, by
[PlaneGeometricUnits](PLANE_FINITE_ORBIT_MONODROMY.md#the-finite-orbits-and-the-unit-group).
The examples here have different sources. The role of the
choice of pencil can already be seen in degree three, where the
unsheared level has principal differences of punctures.

## Where the units come from

**Theorem SurfacePunctureDescent.**
For each integer \(L\ge N\) one can choose \(P,Q\) having all the
pencil, pole and monodromy conclusions of
[PlaneShearedGonality](PLANE_TIME_POLES_AND_GONALITY.md#normalizing-a-hypothetical-counterexample)
with volume \(\Omega\), such that
\[
 \mathcal O(X)^\times/\mathbb C^\times
       \longrightarrow \mathcal O(U)^\times/K^\times              \tag{1}
\]
is injective and its two sides vanish simultaneously. If \(F(X)\)
meets every irreducible target curve, (1) is an isomorphism.
In this case on an ordinary fibre \(U_t\) one also has
\[
 H^1(U_t,\mathbb Q)_{\rm fin}
       =\operatorname{im}\big(H^1(X,\mathbb Q)\to H^1(U_t,\mathbb Q)\big),
                                                                    \tag{2}
\]
where the subscript means classes having finite orbit under
continuation in \(t\).

We spell out the changes to the plane argument. Choose a reduced
curve \(\Delta\) off which \(F\) is finite étale, by clearing
denominators for finitely many affine generators. In the proof of
PlaneShearedGonality the inverse image off \(\Delta\) is connected
since it is a nonempty Zariski open of the smooth connected \(X\).
The punctured vertical line, inverse branch disks and estimates at
infinity all take place in the target. Each affine fibre component
meets the cover, by quasi-finiteness and the fixed nonzero leading
coefficient of the intersection polynomial. Thus the same first
shear gives a coordinate \(B\) with all fibres smooth irreducible
and nonempty, and \(\Delta\) monic in the other coordinate \(A\).
Here and below we relabel after that shear.

Use the second family of [PlaneGraphPencil](PLANE_FINITE_ORBIT_MONODROMY.md#choice-of-graph-and-pencil),
with \(V\) the degree \(k\) graphs \(A=f(B)\) of fixed leading
coefficient \(-T\). The choice of the finite exceptional set
\(I\) there only needs the irreducible components of the inverse
image of each target branch. They need no global defining
functions. Each component dominates its target branch by
quasi-finiteness and is finite étale over a dense open there.
If the inverse image is empty, no cycle of its transverse
monodromy is filled in the affine curve. The local models, the
surjection on fundamental groups from a general constant-term
line and the uniform disk argument are otherwise unchanged. This
gives \(P=A-f_0(B),\ Q=B\) on such a line \(f=f_0+t\). In
particular each \(P\)-fibre is smooth, irreducible and nonempty.
The divisibility of the finite puncture orbit sizes follows as
there by mapping each orbit to the intersections with its target
branch.

A unit on \(X\) becoming constant on \(U\) belongs to
\(\mathbb C(t)^\times\), since the generic fibre is geometrically
integral. Such a unit can have neither zeros nor poles at any finite
\(t\), hence is constant. This gives injectivity. If the image misses
a target curve, its irreducible equation pulls back to a nonconstant
unit, so both sides are nonzero. We may henceforth assume every
curve is met. This last assumption ensures that over every ordinary
point of each target branch there is at least one affine lift,
after enlarging \(I\) if necessary. Indeed a nonempty inverse image
of a curve is a divisor.

### Marking one puncture on the actual affine fibre

Take the slice \(W\) of graphs with the values \(f(b_i)=g_i\)
fixed off \(\Delta\) at all \(b_i\in I\), with \(I\) nonempty.
As in [PlaneMarkedGraphInvariants](PLANE_FINITE_ORBIT_MONODROMY.md#invariants-after-marking-one-end),
write \(W^o\) for its transverse locus and \(M^o\to W^o\) for the
cover marking a single finite puncture. It comes from
\[
 M=\{(r,f)\in E\times W:f(b(r))=a(r)\}
\]
where \(E\) is a connected cover labelling an unfilled cycle
over a target branch with coordinates \(a(r),b(r)\). For no mark
take \(M=W\) and drop \(E\) and its equation. Poles at infinity
are fixed individually. The family we use over \(M\) is
\[
            Y=\{(x,r,f): x\in X,\ (r,f)\in M,\ A(x)=f(B(x))\}.
\]
It includes **all** affine lifts over \(\Delta\).

We claim that the invariants on \(H^1(U_f,\mathbb Q)\) over
\(M^o\), where \(U_f=\{A=f(B)\}\), are exactly the restrictions
from \(X\). First, the meridian and section argument for (3) of
PlaneMarkedGraphInvariants still gives all invariants by restriction
from \(Y\). Indeed the submersion has a section at a fixed lift of
\((g_i,b_i)\). The general discriminant fibres are connected since
their open parts off \(\Delta\) are connected by the jet and
transitive disk argument there, and every component meets that
open. The marking map is finite over \(W\), so general divisor
meridians upstairs can still be moved along those fibres to the
section. This proves the claimed use of the argument for the larger
fibres.

On removing \(B(x)=b_i\) and, when marked, \(B(x)=b(r)\), the
space \(Y\) is an affine space bundle over \(X\times E\) with those
divisors deleted, by solving for the evaluations of \(f\).
The divisors there are smooth and connected by the first shear.
Thus \(H^1\) on this open is spanned by classes from \(X,E\) and
the windings of \(B-b_i\) and \(B-b(r)\). Indeed their meridians
generate the kernel on first homology of filling the divisors, and
the corresponding windings are dual on these meridians.

Each extra winding has coefficient zero in a class from \(Y\).
For \(B-b_i\) use the fixed affine lift as above. For \(B-b(r)\)
take **any affine lift of the same target value as the mark**.
It exists by the hypothesis on curves. On the fibre through it
\(B-b(r)\) is a local coordinate by étaleness. The small meridian
there bounds a disk in \(Y\), on which the other windings are
regular and the classes from \(X,E\) have zero evaluation. This
kills the diagonal contribution even though the marked point
itself is missing. Restriction to this open detects \(H^1(Y)\)
by loop perturbation, and classes from \(E\) vanish on a fibre.
This proves the claim in both cases.

### From finite orbits to integral descent

Denote the image from \(X\) by \(H\), fixed by all continuation.
For the finite-orbit space over \(W^o\), the kernel of evaluation
on end circles consists of compact classes. The collision argument
of [PlaneGraphCompactOrbits](PLANE_FINITE_ORBIT_MONODROMY.md#collisions-on-the-compact-curve)
through its conclusion of **invariance** applies to them.
It only uses interpolation in \(W\), the transverse cycle pieces
of the completed cover, their lifted positive twists and normal
generation by tangency meridians. The last step in that lemma,
which uses plane factors to conclude vanishing, is unnecessary.
Here invariance puts the kernel in \(H\).

The finite-orbit space has a finite group action, by intersecting
the stabilizers of a basis. Choose an invariant inner product and
take a vector in the orthogonal complement of \(H\) there. Its
average under each end stabilizer is zero, since the stabilizer
invariants just calculated are \(H\). Averaging preserves evaluation
on the corresponding circle. Thus all its evaluations are zero,
so it belongs to \(H\) and vanishes. Restricting monodromy from
\(V^o\) to \(W^o\) and then using the surjection from the pencil
to \(\pi_1(V^o)\) proves (2). The image \(H\) transports along
every path because its classes come from the fixed source.

Let \(u\) be a unit on \(U\). Over a finite extension of
\(\mathbb C(t)\) it and its inverse spread to the affine fibres
over an ordinary open. Its winding class on one fibre has finite
orbit and is therefore **invariant** by (2). Its orders at the
punctures are precisely the evaluations on the corresponding
circles. Consequently its whole divisor is Galois invariant.
Indeed, after taking a finite Galois cover defining the ends and
shrinking the base, those orders are constant along the marked
sections, and continuation realizes the Galois permutations by
connectedness of the cover.

Here is an integral descent argument. Take a finite Galois extension
\(K'/\mathbb C(t)\) defining the data. The conjugates of \(u\)
differ by constants in \(K'^\times\), since their divisors agree
on the complete curve. Some sum
\(\sum_\sigma \sigma(cu)\), \(c\in K'\), is nonzero by linear
independence of the distinct embeddings of \(K'\) (evaluate on
powers of a primitive element and use Vandermonde). It is a scalar
multiple of \(u\) and is defined over \(\mathbb C(t)\). Its divisor
on \(X\) is vertical. Each finite fibre of \(P\) is irreducible,
reduced and cut out by \(P-t_0\). Dividing out the corresponding
integer powers leaves a rational function with zero divisor on
the smooth affine \(X\), hence a unit there. This proves (1)
without extracting roots.

## A case where polynomial curves force a relation

Suppose a dense open in \(X\) is covered by images of nonconstant
polynomial maps \(\mathbb A^1\to X\) of bounded degree in a fixed
affine embedding. This condition is often called
\(\mathbb C\)-uniruledness. It is independent of the embedding,
by polynomial substitution, and holds for the plane using lines.

**Theorem SurfaceLineParameter.**
Assume this covering condition and let \(F=(A,B)\) be as above.
Suppose there is a nonconstant \(s\in\mathbb C(X)\) satisfying
\[
             p(s)A+q(s)B+r(s)=0,                                 \tag{3}
\]
where \(p,q,r\) are binary forms of the same degree \(n\ge2\)
with no common projective zero, evaluated on \([s:1]\).
Then \(X\) has a nonconstant unit. In particular (3) forces a
puncture relation for the pencil of SurfacePunctureDescent.

Consequently **no plane Keller pair** admits (3), including after
polynomial changes of target coordinates. The parameter need not
generate the full extension. Indeed the polynomial in \(s\) in
(3) is irreducible over \(\mathbb C(A,B)\) of degree \(n\).
In \(\mathbb C[s,A,B]\) a factor independent of the target would
divide all three coefficients, while total target degree one
requires such a factor in any proper factorization. The leading
coefficient is nonzero by the condition at infinity. Thus (3)
tests an intermediate degree \(n\mid N\), allowing \(n=N\).

For comparison, [Nguyen Van Chau, Theorem 2](https://arxiv.org/pdf/0905.3939)
considers polynomial plane maps with finite fibres and assumes
**all** the curves in the pulled-back line pencil through the
origin are irreducible and rational. Here (3) selects a line
through each general image point by a rational function upstairs.
There is no genus assumption on its inverse images.

### A missed divisor

We use the following elementary form of the polynomial curve
argument. Compare [Jelonek and Lasoń, Proposition 1.1 and Theorem 1.2](https://arxiv.org/pdf/1906.06160)
on bounded polynomial curves and the nonproperness set of a
generically finite map. If \(h:X\to Y\) is dominant and quasi-finite
onto its image in a smooth affine surface, any closed irreducible
curve \(R\subset Y\) missed by \(h\) contains a nonconstant
polynomial curve.

Indeed take \(x_i\) in the covered open with \(h(x_i)\) tending
to a smooth point \(z\) of \(R\). This is possible since the
image of the open contains a dense open of \(Y\). The polynomial
curves through \(x_i\) give nonconstant curves in an affine
embedding of \(Y\), by quasi-finiteness, of uniformly bounded
degree. Translate the parameters to start at \(h(x_i)\) and
rescale so the maximum absolute value of all nonconstant
coefficients is one. A subsequence converges coefficientwise
to a nonconstant polynomial curve through \(z\) in the closed
affine model of \(Y\). Near the origin of the parameter, compose
with a local equation of \(R\). The approximants omit zero
whereas the limit takes value zero. If this zero were isolated,
Rouché on a small circle would give zeros of the approximants.
Thus the limit lies locally, hence everywhere, in \(R\).

### Proof of the line parameter assertion

The span of \(p,q,r\) has dimension at least two by the absence
of a common zero. In dimension two write (3) as
\(u(s)L_1(A,B)+v(s)L_2(A,B)=0\) with independent affine linear
forms \(L_i\) and a base point free pair \(u,v\) of degree \(n\).
Off the finite inverse image of the common zero set of \(L_1,L_2\),
the map \([L_2:-L_1]\circ F\) to \(\mathbb P^1\) is a submersion.
For parallel lines this is an affine coordinate followed by a
projective change. For intersecting lines it is projection from
their common point. It factors through \([u:v]\) by \(s\).
The rational lift \(s\) is regular on this open. In fact a
rational lift through a finite map extends on a normal source,
by integrality of the pullbacks of the affine coordinate rings.
The degree \(n\) map \([u:v]\) has at least two distinct critical
points by Riemann–Hurwitz, since each contributes at most \(n-1\)
to \(2n-2\). The lift avoids both by submersivity. A Möbius
function of \(s\) taking these two points to zero and infinity
is a nonconstant unit on the open. It and its inverse extend
over the finite omitted set by normality.

Now take \(p,q,r\) independent. Consider
\[
 Y=\{(a,b,s)\in\mathbb A^2\times\mathbb P^1:
                   p(s)a+q(s)b+r(s)=0\}.
\]
The projection \(\pi:Y\to\mathbb A^2\) is finite. It is projective
with finite fibres since the binary form never vanishes identically.
Equivalently, near any target point choose the parameter infinity
away from the roots, making the local equation monic. In particular
\(Y\) is affine. Over the complement of the common zeros of \(p,q\)
it is an affine line bundle in the sense of locally trivial
affine lines, with no fibre at the common zeros. Thus it is smooth
and irreducible. As above, (3) lifts \(F\) to a morphism
\(h:X\to Y\), dominant by dimension and quasi-finite since \(F\)
is. Its image avoids the critical locus of \(\pi\) by the chain
rule.

Suppose first that the parameter on \(h(X)\) omits a point of
\(\mathbb P^1\). If two points are omitted, take a Möbius unit
as before. Otherwise move the unique omitted point to infinity.
Over the remaining affine line \(p,q\) are coprime polynomials.
Bézout gives a polynomial particular solution \(a_0,b_0\) of
the line equation, and \(Y\) there is the affine plane with
coordinates \(s,z\) via
\[
             a=a_0(s)+zq(s),\qquad b=b_0(s)-zp(s).
\]
Its projection Jacobian \(a_s b_z-a_z b_s\) has coefficient
\(p'q-pq'\ne0\) on \(z\) by independence. This nonconstant
polynomial pulls back to a nonconstant nowhere vanishing function
on \(X\), hence a unit.

Finally suppose the parameter on \(h(X)\) is surjective. Then
\([p:q]\) has degree \(n\) and no base point. The critical locus
of \(\pi\) is given in local parameter coordinates by adjoining
\[
                         p'a+q'b+r'=0
\]
to the line equation. Over the complement of the critical points
of \([p:q]\) this gives a single section. At a critical point
the two coefficient rows are dependent. The equations either
have no solution or the entire line is critical. The latter is
impossible since \(h(X)\) meets that line. Consequently the
critical locus is a closed curve isomorphic to \(\mathbb P^1\)
minus the critical points of \([p:q]\). There are at least two
such points. This curve admits no nonconstant polynomial curve,
by taking a Möbius function omitting zero and infinity. It is
missed by \(h\), a contradiction to the preceding argument.
This finishes the proof.

In the cases producing a unit \(u\), the actual relation is
\(\operatorname{div}_C(u|_U)\). It is nonzero by injectivity
of (1). For a plane source even one such unit is impossible. The other
hypotheses are compatible, for instance on
\(\mathbb G_m\times\mathbb A^1\) with \(A=s^n,\ B=z\).
Here \(A-s^n=0\) gives the dependent case, and \(s\) itself
is a nonconstant unit.

## Testing the line equation on the geometric generic fibre

There is a descent issue if the proposed parameter is constructed
only after labelling the geometric punctures. Use \(A,B\) just
before the last shear, so that \(P=A-f_0(B)\), \(Q=B\),
\(k=\deg f_0>2N\) and on the geometric generic fibre
\(A=t+f_0(Q)\). In the next statement the binary forms are defined
over \(\mathbb C\), while the proposed parameter can use all of \(K\).

**Corollary GeometricLineParameter.**
Under the polynomial covering condition of SurfaceLineParameter,
if
\[
        p(s)\big(t+f_0(Q)\big)+q(s)Q+r(s)=0,\qquad s\in K(C),       \tag{4}
\]
with the forms of (3) and any \(n\ge2\), then \(n\mid N\),
\(s\in\mathbb C(X)\), and a puncture relation follows. In particular
(4) is impossible for a plane Keller pair.

First we show that the equation for \(s\) still has degree \(n\)
and is irreducible over \(K(Q)\). Write \(E\) for the degree \(n\)
field over \(\mathbb C(A,B)\) defined by (3), with abstract root
\(z\), and \(K_0=\mathbb C(t)\). We claim \(K_0\) is relatively
algebraically closed in \(E\). If \(p=0\), then \(B\) is a rational
function of \(z\) and \(E=\mathbb C(t,z)\), which suffices.
Otherwise \(E=\mathbb C(z,B)\), with
\[
              t=-f_0(B)+u(z)B+v(z)
\]
where \(u=-q/p,\ v=-r/p\) are not both constant.

A nontrivial finite subextension over \(K_0\) would give a rational
map from the \((z,B)\)-plane to its smooth projective curve.
On a general line \(z=\mathrm{constant}\) this map is nonconstant
because \(t\) varies. It extends over the complete line, so the
curve has genus zero by Riemann–Hurwitz. Thus
\(t=h(\lambda)\) with \(\lambda\in E\) and \(h\) a rational map
of degree \(d>1\) over \(\mathbb C\). Over \(\overline{\mathbb C(z)}\)
the left side has just one pole in \(B\). Surjectivity of the
nonconstant \(B\)-map \(\lambda\) forces \(h\) to have just one
pole and \(\lambda\) to take that value only at infinity. Moving
the pole to infinity makes both polynomials in their arguments.

Write \(e=\deg_B\lambda=k/d\). The leading coefficient of
\(\lambda\) is constant by comparing leading terms. Comparing
successively the coefficients of \(B^{k-j}\), \(1\le j\le e\),
forces every remaining coefficient of \(\lambda\) to be constant.
In fact each enters linearly with nonzero constant multiplier
from the leading power of \(h\), and the other terms use only
coefficients already known. The compared degrees are at least
\(k-e\ge2\). This contradicts variation of \(u\) or \(v\).

In characteristic zero the relative algebraic closure just proved
gives linear disjointness from every finite Galois extension of
\(K_0\), hence geometric integrality after extending constants.
In particular the degree over \(K(B)\) remains \(n\). Since the
degree of \(Q\) on \(C\) is \(N\), a root in (4) gives \(n\mid N\).

The binary discriminant of (3) is a nonzero polynomial in
\(A,B\) of total degree at most \(2n-2\). Indeed the degree \(n\)
polynomial is separable, and its discriminant has degree \(2n-2\)
in the coefficients by the derivative resultant formula.
Thus the following more general descent observation applies.
It puts \(s\) in \(\mathbb C(X)\), and SurfaceLineParameter
then gives the relation.

**Lemma GeometricRootDescent.**
In the same sheared pencil, let \(G(A,B;Z_0,Z_1)\) be a binary
form of degree \(d\ge2\) with polynomial target coefficients.
If its nonzero discriminant has total target degree \(<k\),
every projective root in \(K(C)\) is defined over \(\mathbb C(X)\).
In particular coefficient degrees at most \(D\) suffice whenever
\((2d-2)D<k\) and the form is generically separable. This part
needs no polynomial covering condition on \(X\).

By the degree bound no graph \(A=f_0(B)+c\) is contained in the
discriminant locus.
At the generic point of every finite \(P\)-fibre the
equation therefore has distinct projective roots, since the fibre
dominates that graph by quasi-finiteness. Write \(s\) for the root
in an affine chart. The field obtained by adjoining \(s\) to
\(\mathbb C(X)\) is unramified there. Indeed move the parameter
infinity away from the reduced roots,
then divide by the leading unit over the local discrete valuation
ring. The resulting monic polynomial with unit discriminant gives
a finite étale algebra, including its field factors over the
generic point.

On the other hand \(s\in K(C)=\mathbb C(X)K\). The field
\(\mathbb C(X)\) is regular over \(K_0\) by geometric integrality
of the generic fibre. Working inside a finite Galois extension of
constants containing the coefficients defining \(s\), the subgroup
correspondence therefore gives
\(\mathbb C(X)(s)=\mathbb C(X)K_1\) for a finite extension
\(K_1/K_0\). Any ramification of \(K_1\) over a finite \(c\)
would persist over the generic point of \(P=c\). Indeed base
change \(X\) to the normalization of the affine \(t\)-line in
\(K_1\). This is smooth over the new base since \(P\) is smooth,
and integral by flatness and geometric generic integrality.
At a point above \(c\) of index \(j\), a base uniformizer cuts
out the reduced fibre and \(P-c\) has order \(j\) there. This
contradicts the preceding unramifiedness if \(j>1\). There is
no nontrivial connected finite étale cover of the complex affine
line, so \(K_1=K_0\) as required.

## Globally exact examples without any relation

**Theorem SurfaceExactExamples.**
For every \(n\ge3\) there is a smooth rational affine surface
\(X_n\) and a degree \(n\) étale map \(F_n:X_n\to\mathbb A^2\)
whose image meets every curve. It is surjective for \(n\ge5\).
For any \(L\ge n\), in the coordinates of SurfacePunctureDescent
these maps have all the following properties.

1. \(P,Q\) are global regular functions, \(\Omega=dP\wedge dQ\)
   is nowhere zero and the time form is \(dQ\) on every level.
   Each finite affine fibre is smooth irreducible, with \(n\)
   simple poles of \(Q\), more than \(2L\) disjoint transitive
   disks and the orbit conclusions of PlaneShearedGonality.
2. There are no nonzero finite orbits on rational affine
   \(H^1\) and no puncture relations on the geometric generic
   fibre. The finite nonpolar punctures on an ordinary fibre
   are simple zeros of \(dQ\).
3. For odd \(n\), there even exist rational coordinates \(x,y\)
   generating the surface function field with
   \(\Omega=dx\wedge dy\) as rational forms.

There are also simply connected smooth rational affine examples
of degrees \(n(n-2)\) with the same exactness, pencil and
independence assertions, with \(L\ge n(n-2)\). The simple-zero
and rational-coordinate assertions are for the original family.

For context, [Adjamagbo, Theorem 1 and the preceding Kulikov construction](https://arxiv.org/pdf/1210.5281)
discuss a degree-three unramified map to the plane on a rational
simply connected affine surface with only constant units. The
calculation below gives the surfaces, the topology and the
geometric fibre statements directly.

### The two charts

In the preceding incidence surface use
\[
           a+s+s^{n-1}+b s^n=0,\qquad s\in\mathbb P^1,             \tag{5}
\]
homogenizing to degree \(n\). On the chart \(s\) use coordinates
\(s,b\), and on \(\rho=1/s\) use \(\rho,a\), with equation
\(b+\rho+\rho^{n-1}+a\rho^n=0\). Put \(m=n-2\). The derivatives
at fixed \(a,b\) are
\[
 w=1+(n-1)s^m+nb s^{n-1},\qquad
 v=1+(n-1)\rho^m+na\rho^{n-1},\qquad v=-s^{-m}w .
\]
Delete the ramification divisor \(R\) cut out by \(w\) on the first
chart and \(v\) on the second. It is a section
over \(s\in\mathbb C^\times\), with no points over \(0,\infty\).
The remaining \(X_n\) is affine. Indeed the full surface is
finite over the plane as above, and removal of an effective
Cartier divisor is an affine open immersion, as can be checked
on affine opens where it is principal. On this complement
\(F_n=(a,b)\) is étale, of generic degree \(n\) by (5).
The omitted curve \(R\simeq\mathbb C^\times\) in the full
surface also explains why the polynomial covering condition
of SurfaceLineParameter fails.

We check the fibres over the discriminant. A multiple root has
\(s\ne0,\infty\), and for \(z=s^m\) satisfies
\[
       -na=s(n-1+z),\qquad -nb=s^{-1}(n-1+z^{-1}).
\]
In particular
\[
        n^2ab=(n-1)^2+1+(n-1)(z+z^{-1}).                         \tag{6}
\]
If \(ab=0\), either \(0\) or \(\infty\) is already a simple
root. Otherwise at most two values \(z,z^{-1}\) occur and each
determines \(s\). A second distinct multiple root requires
\[
                 z^2\left(\frac{n-1+z}{n-1+z^{-1}}\right)^m=1 ,
\]
by comparing the first equations and taking \(m\)-th powers.
This nonconstant rational expression equals one only finitely
often. At a multiple root the second derivative in (5) is
\(-(n-1)(1+z)/s\). For \(z=-1\) the third derivative is
\(-(n-1)(n-2)s^{n-4}\ne0\), and no other multiple root occurs
by (6). Consequently the generic discriminant point has one
double root and \(n-2\) simple roots. There are at most two
double roots or a single triple root at the exceptional values
with \(ab\ne0\). This proves the image assertions. The
discriminant is the irreducible image of \(R\) under the finite
map. At an ordinary transverse graph intersection the unique
deleted double root gives local degree two over \(B\), hence a
simple zero of \(dQ\). No other finite ends occur there by
finiteness of the full surface.

### Topology, units and the volume

Away from the two lines over \(0,\infty\), the coordinates
\(s,w\) identify \(X_n\) with a two-dimensional torus on that
open. Its fundamental group is \(\mathbb Z^2\) in the winding
coordinates. Restoring those lines kills exactly the normal
subgroup generated by the meridians, by perturbing loops and
spanning disks transversely to the lines. At \(0\) one has
\(w=1\) on the line. At \(\infty\) one has \(v=1\) and
\(w=-\rho^{-m}v\) near the line. Thus the meridians are
\((1,0)\) and \((-1,-m)\), giving
\[
                  \pi_1(X_n)=\mathbb Z/m\mathbb Z .
\]
Likewise any unit is a Laurent monomial times a constant on the
torus, and the two zero meridian orders force both exponents to
vanish. The dense torus proves rationality. The compactly supported
Euler characteristic is two, from the torus and the two affine
lines, whereas that of the plane is one. Applying (1) and (2)
proves the asserted independence and monodromy statements.

On the torus
\[
                da\wedge db=-\frac1n s^{-m-1}w\,ds\wedge dw .
\]
For \(m\) odd take
\[
              x=s^{(1-m)/2}w,\qquad
              y=-\frac1n s^{(-1-m)/2}w .
\]
The exponents of \(s\) differ by one, so \(x/y=-ns\), and
differentiation gives \(dx\wedge dy=da\wedge db\). These are
birational coordinates. In particular \(y\) has a pole along
\(s=0\). This equality of rational forms does not provide
polynomial coordinates on the affine plane. Restricting to a smaller
coordinate chart can create extra punctures and hence new relations.

For example, at \(n=3\) the point \(a=b=1/3\) gives the binary
cubic \((1+s)^3/3\), so no sheet remains there. This case also
illustrates the role of the pencil. Before the shears, on a generic
level \(a=t\) one solves for \(b=-(t+s+s^2)/s^3\). The completion
is rational and \(s=0\) is missing. In the reciprocal coordinate
\(\rho=1/s\) the two roots of \(1+2\rho+3t\rho^2\) are also missing,
so their difference is principal. The absence of relations in the
theorem concerns the specified sheared pencil.

### A simply connected cover

Take \(t_1^m=w\) on the first chart and \(t_2^m=-v\) on the
second, gluing by \(t_2=t_1/s\). This is finite étale of degree
\(m\), since the right sides are units, and the total space is
affine. Its dense torus has coordinates \(s,t_1\), so the cover
is connected and rational. Over each of \(0,\infty\) we restore
\(m\) disjoint affine lines. Their meridians in torus coordinates
are \((1,0)\) and \((-1,-1)\), killing the full fundamental group
and again excluding nonconstant units. Its compactly supported
Euler characteristic is \(2m\). Composition with \(F_n\) has the
same image and degree \(nm\). Now apply SurfacePunctureDescent
to the composite with that degree. The coordinate choice may
depend on the cover.

## Consequence for the plane question

On the geometric generic fibres of the original examples the
divisor formula has the particularly simple form
\[
             \operatorname{div}(dQ)
             =\sum_{v\ {\rm finite\ end}}v
                         -2\sum_{v\ {\rm pole}}v .
\]
This represents the canonical class. The fact that \(dQ\) is
exact does not make this divisor principal. Even after all
punctures are labelled, **every** nonzero degree-zero vector
on them gives a point of infinite order in the Jacobian.

The [open plane deficit question](PLANE_FINITE_ORBIT_MONODROMY.md#what-remains-for-the-time-differential)
therefore needs an input sensitive to the source. The argument
with polynomial curves gives such an input for (3). There is no
argument here that an arbitrary Keller extension contains a
parameter of this kind. Without it, producing a nontrivial
puncture relation on a normalized plane counterexample remains
equivalent to plane inversion.
