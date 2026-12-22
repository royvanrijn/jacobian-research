# The class-group descent correction for binary special linear groups

There are two obstructions already at the level of the residual field.
For \(\mathrm{SL}_2(\mathbb F_8)\) at prime conductor, nonzero
transgression requires decomposition equal to inertia and a match
between complex conjugation and the prime modulo four. If both tests
pass, an exact criterion uses a quadratic character over the degree-63
field, one relative norm and a linear functional. It does not require the
class group of the degree-504 field.

The [upper triangular subgroup](#realization-on-the-upper-triangular-subgroup)
has the same degree-two cohomology and admits **nonzero** ordinary
transgression in a totally real example split completely at two.
The five nonic controls give zero. **Realization for the full group
with trivial dyadic restriction remains open here.**

## The Frobenius sum

Let \(q=2^f,\ f\ge3,\ k=\mathbb F_q\). Let \(\Omega/\mathbb Q\)
have group \(G=\mathrm{SL}_2(k)\), unramified at two, with transvection
inertia at the odd primes dividing the squarefree conductor \(N\).
Write \(c_\infty=1\) if complex conjugation is nontrivial and zero
otherwise. Set \(V=k^2\) with the entrywise squared action,
\(C=\mathrm{Cl}(\Omega)/2\) for the ordinary class group and
\(D=\operatorname{Hom}_{\mathbb F_2[G]}(C,V)\). We study
\[
 \epsilon=\operatorname{rank}_k\big(D\xrightarrow{\partial}H^2(G,V)\big).
\]
Here \(\partial\) pushes out the elementary Hilbert class field
extension by the indicated map. In the [minimal Hecke problem](HECKE_DEFORMATION_COMPARISON.md#class-groups-and-embedding-dimension)
one additionally requires complete splitting at two and the indicated
ordinary modular system. Only there do we draw the conclusion about
\(e(A)=\dim_k D+\omega(N)+3+(1-c_\infty)-\epsilon\).

At each \(p\mid N\) write inertia and a Frobenius lift, in a common
basis, as \(u(s_p),u(t_p)\), where
\(u(s)=\left(\begin{smallmatrix}1&s\\0&1\end{smallmatrix}\right)\)
and \(s_p\ne0\). This is possible since the centralizer of \(u(s_p)\)
is the upper unipotent group \(U\). Put \(b_p=t_p/s_p\). Upper
triangular changes scale the two entries together, and changing the
Frobenius lift adds at most one to \(b_p\).

**Theorem (A Frobenius obstruction to descent).**
If \(\epsilon=1\), then in \(k\)
\[
 \boxed{\quad c_\infty+\#\{p\mid N:p\equiv3\bmod4\}
                   +\sum_{p\mid N}(b_p^2+b_p)=0 .\quad}             \tag{1}
\]
For odd \(f\) the first two terms must cancel by absolute trace.
In particular at prime level for \(q=8\) both of the following
conditions are necessary.

* The decomposition group equals inertia. Equivalently, the degree-nine
  field on the projective line has local \((e,f_v)\) pairs
  \((1,1),(2,1)^4\) at the level prime.
* The prime is \(3\bmod4\) for a nonreal field and \(1\bmod4\) for a
  totally real field.

Failure of either gives the uncorrected formula in the Hecke setting.

**Proof.** We first identify the extension whose arithmetic realization
is at issue. Use the ring of length-two Witt vectors \(W_2(k)\) and form
\[
 \widehat G=\mathrm{SL}_2(W_2(k))/\{(1+2a)I:a\in k\}.
\]
Elementary matrices lift. The kernel of reduction modulo two consists,
before dividing by scalars, of \(I+2Z\) with trace-zero \(Z\).
Its off-diagonal entries identify the quotient with \(V\).
Over \(U\) the Teichmüller section \(u(x)\mapsto u([x])\) gives the law
\[
 (a,y,x)(a',y',x')=
 (a+a'+x^2y'+(xx')^{q/2},\,y+y',\,x+x').                        \tag{2}
\]
Indeed \([x]+[x']-[x+x']=2[(xx')^{q/2}]\), by squaring the sum
of the lifted square roots. The coordinates \(a,y\) are the top and
bottom entries of a kernel column multiplying the section on the left.

An involutive lift of \(u(s)\ne1\) must have \(y=1/s\).
Two such lifts at \(1,b\) cannot commute if \(b^3\ne1\).
Thus the class of (2) is nonzero. The upper-line and torus calculation
in [the class-group comparison](HECKE_DEFORMATION_COMPARISON.md#class-groups-and-embedding-dimension)
bounds \(\dim_k H^2(G,V)\) by one. It requires only the group.
Consequently \(\epsilon=1\) exactly when the quotient map onto \(G\)
lifts to \(\widehat G\) with kernel extension over \(\Omega\)
unramified at all finite places and split at real places. Indeed one
can scale any nonzero transgression to the class of \(\widehat G\).
Conversely such a lift restricts over \(\Omega\) to a map from \(C\)
whose pushout gives that class.

Pass to \(E=\Omega^U\), of degree \(q^2-1\).
The coordinates \(x,y:G_E\to k\) in (2) are additive characters.
The first cuts out \(\Omega/E\), and the second must be unramified
where \(x\) is unramified and zero at real places where \(x\) is zero.
Suppose \(x\) is ramified at \(v\mid p\), with inertia \(s\) and
Frobenius \(t\). The lifted inertia is an involution. Since \(p\) is
odd its lift commutes with lifted Frobenius by the tame relation.
Equation (2) therefore gives
\[
 y(\tau)=1/s,\qquad y(\mathrm{Frob})=t^2/s^3 .
\]
One must allow Frobenius lifts of order four. Their squares have top
coordinate \(t+t^4/s^3\). Commuting with lifted inertia alone does
not force \(t/s\) into \(\mathbb F_2\).

The cosets \(G/U\) are the nonzero columns. Inertia fixes \(q-1\)
of them, all fixed by decomposition. These give exactly the places
where \(x\) is ramified, each with \(E_v=\mathbb Q_p\) and the same
ratio \(b_p\) modulo \(\mathbb F_2\). Indeed a nonfixed column has
trivial inertia stabilizer. The same count gives \(q-1\) real places
with nontrivial \(x\) when \(c_\infty=1\).

Take the \(k\)-valued cup \(x\cup y\), using multiplication in \(k\)
and binary local invariants. At a fixed column write the ramified and
unramified binary characters as \(\chi,\nu\), with \(\chi\) zero on
the chosen Frobenius. Then
\[
 x=s(\chi+b_p\nu),\qquad y=s^{-1}(\chi+b_p^2\nu).
\]
Here \(\operatorname{inv}(\chi\cup\nu)=1\),
\(\operatorname{inv}(\nu\cup\nu)=0\), and
\(\operatorname{inv}(\chi\cup\chi)=(p-1)/2\bmod2\).
The last identity follows from \((a,a)=(a,-1)\) for the quadratic
Hilbert symbol and the odd valuation of \(a\).
Each nontrivial real restriction contributes one. All other terms
vanish, including the unramified dyadic terms. Global reciprocity
and oddness of \(q-1\) give (1). When \(q=8\), a nontrivial
Frobenius modulo inertia translates the eight affine letters in pairs
of inertia orbits, giving local pairs \((1,1),(2,2)^2\) instead.
This proves the prime assertion.

The class field theory inputs are [Milne, Class Field Theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf),
V, Theorems 5.3 and 5.5, and VIII, §§5.6–5.10 for the Hilbert symbol.
The proof of (1) only needs that both characters are unramified at two.

## An exact test when the local obstructions pass

Now take \(q=8\) and assume \(D_p=I_p\) at every \(p\mid N\).
This covers all remaining prime cases. Assume \(2\) splits completely
as in the minimal problem. Fix \(\alpha^3+\alpha+1=0\) in \(k\).
Let \(S\) consist of the finite and real places of \(E\) at which
\(x\) is ramified or nontrivial at infinity, respectively. On each
of these decomposition groups \(x=s_v\chi_v\) with \(\chi_v\) binary
and \(s_v\ne0\). Write \(h_z\) for an absolute Galois lift of
\(\operatorname{diag}(\sqrt z,1/\sqrt z)\), \(z\in k^\times\).
It normalizes \(G_E\) and scales \(x\) by \(z\) under conjugation.

Use the dual test space \(S_f(V)\) of the [prime tangent calculation](HECKE_DEFORMATION_COMPARISON.md#class-groups-and-embedding-dimension).
It consists of global classes unramified at all odd primes, with
unit Kummer classes at two and arbitrary real restriction. For
\(d\in S_f(V)\) let \(\ell_d\) be the lower coordinate of its restriction
to \(G_E\). This is a well-defined additive character since a coboundary
on \(U\) has zero lower coordinate.

**Theorem (One relative norm for the remaining descent test).**
Under these assumptions \(\epsilon=1\) if and only if the following
two tests pass.

1. Find an additive character \(y:G_E\to k\) with \(y_v=s_v^{-1}\chi_v\)
   at all \(v\in S\), unramified at every other finite place and
   zero at the remaining real places. Require
   \(y(h_z g h_z^{-1})=z^{-1}y(g)\).
2. Choose **any** such \(y\). Let \(a,b\in E^\times/E^{\times2}\)
   represent the binary characters
   \[
     X=\operatorname{Tr}_{k/\mathbb F_2} x,\qquad
     Y=\operatorname{Tr}_{k/\mathbb F_2}(\alpha y+\alpha^2 x).
   \]
   Solve \(N_{E(\sqrt a)/E}(\theta)=b\) for chosen representatives.
   A solution always exists. At \(v\notin S\) let \(l_v\) be the
   binary character on inertia given by its action on \(\sqrt\theta\),
   using the whole real group at a real place. Evaluate
   \[
     \mathcal L(d)=\sum_{v\notin S}
                \operatorname{inv}_v(l_v\cup\ell_{d,v})\quad\text{in } k.       \tag{3}
   \]
   At finite places extend \(l_v\) to a local character in any way.
   Require \(\mathcal L=0\) on \(S_f(V)\).

The functional itself is independent of \(y\), of the representatives
and of the norm solution with \(x,\alpha\) fixed. It kills the inflated
line \(H^1(G,V)\). In the nonreal minimal case
\(\dim_k S_0(V)=1\), only one \(k\)-valued reading remains, since
\(\dim_k S_f(V)=2\). Here \(S_0\) imposes unramifiedness everywhere
and trivial real restriction. This dimension assertion is conditional
on the indicated value of \(S_0\).

**Reading the two tests.** The first is a binary linear system on
quadratic characters of ray modulus the product of the finite primes
in \(S\) and the real places in \(S\). Impose the **full** indicated
local characters, including the values on uniformizers. Equivalently
\[
 \sum_{v\in S}s_v^{-1}\chi_v(\xi)=0
 \quad\text{for all }\xi\in E^\times/E^{\times2}
       \text{ with even valuations outside }S,                         \tag{4}
\]
where the evaluation uses local reciprocity. To see sufficiency,
prescribe the character on the full local groups at \(S\), on units
at other finite places, and on the remaining archimedean factors.
In the idèle class group modulo squares the only compatibility
relations are precisely the diagonal elements in (4). The subgroup
contains the units off a finite set and an open subgroup at the
remaining places, so a linear extension is continuous. Average any
solution as \(\sum_z z\,y(h_z g h_z^{-1})\) to impose equivariance.
This preserves the local prescriptions since there are seven summands.

For (3) at odd finite \(v\notin S\) it suffices to take the valuation
of \(\theta\) modulo two at a prime above \(v\), times
\(\ell_d(\mathrm{Frob}_v)\). The quadratic field there is split or
unramified and the two valuations in the split case agree modulo two.
At two take the Hilbert pairing of a local value of \(\theta\) with
the two-adic unit character coordinates. At a real place outside \(S\)
use the sign. Thus only finitely many places contribute.

### Proof of the norm test

**The binary cup.** Any admissible lift restricts to (2), and
commutation with Frobenius forces the first local prescription. The
averaging argument gives the required character. Conversely choose such
a \(y\). At \(v\in S\) at least one of \(X,Y\) vanishes locally. In fact
\[
 \operatorname{Tr}(s)\operatorname{Tr}(\alpha/s+\alpha^2s)=0
                   \quad(s\in k^\times).
\]
For \(s=1,\alpha+1,\alpha^2+1,\alpha^2+\alpha+1\), the four elements
of trace one, the second trace is zero. Elsewhere the two characters
are both unramified or zero at real places. Thus the local norm
condition holds everywhere. The cyclic Hasse norm theorem
(Milne VIII, Theorem 3.1) gives \(\theta\).

Write the action on \(\sqrt\theta\) as
\[
 g\sqrt\theta=(-1)^{l(g)}(\sqrt\theta)^{(-1)^{X(g)}}(\sqrt b)^{X(g)}.
\]
Composition gives \(dl=Y\cup X\). Consequently
\(L(g)=l(g)+X(g)Y(g)\) has \(dL=X\cup Y\). This is the binary
norm construction familiar from [Stevenhagen, §7](https://arxiv.org/pdf/1806.06250#page=18).
His minimal ramification and symbol statements concern rational
square classes. We use a different local test over \(E\).

The point of the trace choices is the identity of **cochains**
\[
 \sum_{z\ne0}z\,\operatorname{Tr}(r/z)
       \operatorname{Tr}(\alpha z v+\alpha^2 u/z)
       =\alpha\big(r^2v+(ru)^4\big) .                               \tag{5}
\]
Expand both traces. Summing powers of \(z\) retains just
\(1-2^i+2^j=0\bmod7\) at \((i,j)=(1,0)\), and
\(1-2^i-2^j=0\bmod7\) at \((2,2)\). By (5),
\[
 A(g)=\alpha^{-1}\sum_{z\ne0}z\, L(h_z^{-1}g h_z)
 \quad\text{satisfies}\quad
 dA(g,h)=x(g)^2 y(h)+(x(g)x(h))^4 .
\]
Thus \(\psi=(A,y,x)\) is a lift over \(E\). It has the right inertia
at \(S\) since the square in (2) is zero there. We must still remove
unwanted ramification away from \(S\).

**An affine sum of lifts.** A fibre of \(\widehat G\to G\) is a
torsor under \(V\). An odd number of points in it can be added by
choosing any origin and adding the coordinates, independently of
the origin. Products of such sums over the same odd index set agree
with the sum of the componentwise products, by the semidirect action
on differences. Index the 63 cosets by \(i\), choose representatives
\(r_i\) in \(G_{\mathbb Q}\) and lifts \(R_i\) of their residual
images in \(\widehat G\). Define a global lift \(\Psi(g)\) by the
affine sum of
\[
             R_{gi}\,\psi(r_{gi}^{-1}g r_i)\,R_i^{-1}.
\]
It is multiplicative by cancellation at the intermediate coset and
permutation of the summands. This step gives a lift without any local
restrictions yet. Changing \(\psi\) by a cocycle changes \(\Psi\)
by its corestriction, directly by this formula.

**The precise local error.** At each rational place fix a lift
\(\Psi_v^0\) factoring through the residual decomposition group.
Such lifts exist by (2) for the involution groups and by choosing an
element above a generator for the odd cyclic groups with order
adjusted to that of the generator. Equivalently, on an odd cyclic
group raise any lift to an exponent even and congruent to one
modulo its order downstairs. The difference
\(\eta_v=\Psi|_v-\Psi_v^0\) is a \(V\)-cocycle.
The desired local condition on its class is unramifiedness at finite
places and zero at infinity. At a transvection this follows from
\(H^1(C_2,V)=0\), since killing the kernel of residual inertia leaves
only a cocycle on \(C_2\). This also shows that the choice of local
reference does not matter.

Take a finite set of rational places containing \(2,\infty\), the
level and all ramification of \(\Psi\). A global correction exists
precisely when
\[
 \sum_v\operatorname{inv}_v\langle\eta_v\cup d_v\rangle=0
                   \quad(d\in S_f(V)),                             \tag{6}
\]
using determinant for the pairing. Indeed the global localization
image is its own annihilator by [Milne, Arithmetic Duality Theorems,
I, Theorem 4.10(b)](https://www.jmilne.org/math/Books/ADTnot.pdf).
The orthogonal to the unramified condition at odd places is the
unramified condition, including the transvection primes by the
[local dimension calculation](HECKE_DEFORMATION_COMPARISON.md#class-groups-and-embedding-dimension).
At two the residual action is trivial and the orthogonal consists of
unit classes. At infinity it is unrestricted. Taking the orthogonal
to the sum of global and allowed local images gives (6).
Binary duality uses the absolute trace of determinant. Testing all
\(k\)-multiples of \(d\) is equivalent to the \(k\)-valued equality.

**Computing (6).** Group the affine sum into orbits at a rational
place. For this calculation one can take the coset representatives
in each orbit to be \(g_j r_i\) for local elements \(g_j\), and the
lifts to be \(\Psi_v^0(g_j)R_i\). Changing representatives or lifts
changes the sum by conjugation by a kernel element, hence the local
difference by a coboundary. Indeed replacing \(r_i\) by \(r_i u_i\)
and \(R_i\) by \(R_i\psi(u_i)\) leaves each summand unchanged.
Further left translations by \(v_i\in V\) add
\((1-g)\sum_i v_i\) to the sum. With the indicated representatives
the difference on an orbit is the ordinary local corestriction of
the difference on its stabilizer, by the coset formula. The projection
formula and compatibility of invariants with corestriction
(Milne, Class Field Theory II, Proposition 1.39(d), and III, (30))
therefore compute (6) by summing local pairings over \(E\), with
\(d\) restricted to \(G_E\). Each orbit is included with its actual
number of summands, even for an orbit of size two.

The local reference on the stabilizer factors through its residual
group. At \(S\) the resulting difference is unramified or real-trivial
and pairs to zero. At a finite \(w\notin S\), the inertia error is
on \(ke_1\) and given by \(A|_{I_w}\). Indeed \(x,y\) are unramified
there and the local reference is trivial on that inertia. At odd
places any such binary inertia character extends, since the nonzero
one is tame quadratic. At two both \(X\) and the residual action
are trivial locally, so the local sign cochain is already a character.
Subtracting the upper-line character leaves an unramified difference,
orthogonal to the restricted test. The same computation uses the
whole real group when \(x=0\). The determinant then pairs the
upper-line error with \(\ell_{d,w}\). This proves the claimed freedom
in extending the inertia readings.

Finally \(\ell_d(h_z g h_z^{-1})=z^{-1}\ell_d(g)\) by the cocycle
identity, as the coboundary term has zero lower coordinate. In the
sum over all \(w\notin S\) the seven conjugate terms of \(A\)
therefore have identical contributions after the weights \(z\)
are included. On inertia \(L\) reads \(l\) there. Thus (6) is
\(\alpha^{-1}\mathcal L(d)=0\). Any two global lifts differ by a
global cocycle. Their contributions to (6) agree by global reciprocity,
which proves choice independence. The projected coboundary of
\(\operatorname{diag}(1,0)\) generating \(H^1(G,V)\) has upper-line
restriction on \(U\), so its lower coordinate vanishes. This completes
the proof.

### A version using only the Sylow field and quadratic extensions

There is a tradeoff if \(S_f(V)\) is unknown. Use several right-hand
sides of the same quadratic norm equation and a larger space of tests.
The input is \(E\) with the marked character \(x\) and its torus action.

For a first-stage solution \(y\) take the cochain \(A_y=A\) above.
Let \(T\subset E^\times/E^{\times2}\) consist of classes with even
valuation at all finite places and locally square at every place in \(S\).
Test the equations
\[
  \sum_{v\notin S}(A_y|_{I_v})(\xi)=0 \qquad(\xi\in T),             \tag{7}
\]
where one evaluates by local reciprocity, removing an even power of a
uniformizer first. At real places \(I_v\) means the whole real group.
Here **some** equivariant \(y\) must pass all the tests together.
For fixed \(y\), any two primitives \(A_y\) differ by a character
and give the same left side. Equations (7) are affine linear in \(y\)
since \(dA_y=x^2\cup y+x^4\cup x^4\), where powers denote pointwise
powers of characters. Evaluate once at a base solution and once at
each of its translates by a basis of the homogeneous solution space.

Indeed, (7) is exactly the condition that a global additive character
can cancel the inertia errors of \(A_y\) off \(S\), with no conditions
at \(S\). Apply the idèle argument for (4), this time prescribing only
on units off \(S\) and the remaining real groups. An idèle supported
on these groups is principal modulo squares precisely when its entries
are the local square classes of an element of \(T\). The adjusted
lift now kills inertia over \(\Omega\) and splits over real places of
\(\Omega\). The affine sum preserves both properties, since every
element of these inertia or real groups fixes every coset and its
conjugates are killed by the adjusted lift.

Conversely, an admissible global lift restricts to (2) over \(E\).
If necessary average its top coordinate by
\(\sum_z z^{-1}A(h_z g h_z^{-1})\) while averaging \(y\) as in (4).
Equation (2) still holds since \(z^7=1\), and the inertia and real
conditions persist. The top coordinate gives a primitive with zero
errors off \(S\), so (7) holds. This version uses no global Selmer
basis and no class group of \(\Omega\).

## Realization on the upper triangular subgroup

There is a sharp limit to what the Sylow calculation can exclude.
Write \(B=U\rtimes k^\times\subset\mathrm{SL}_2(\mathbb F_8)\)
for the order-56 upper triangular subgroup, with torus parameter \(z\)
acting on \(U\) by \(x\mapsto zx\). Restriction
\(H^2(G,V)\to H^2(B,V)\) is an isomorphism. Indeed the upper bound
by torus invariants in the proof of the class-group comparison works
already for \(B\), and (2) detects the nonzero class on \(U\).

**Theorem (Nonzero ordinary transgression for the upper triangular subgroup).**
There is a totally real \(B\)-extension \(\Omega_B/\mathbb Q\), split
completely at two, on which
\[
 \operatorname{Hom}_{\mathbb F_2[B]}(\mathrm{Cl}(\Omega_B)/2,V)
 \longrightarrow H^2(B,V)
\]
has rank one over \(k\). The image contains the restriction of the
Witt class for the full special linear group. This realizes the class
with an actual unramified extension. The residual module for \(B\)
is reducible and there is inertia of order seven at 631. Thus the
example does **not** realize the full-image Hecke correction.

**Proof.** Let \(F\) be the cyclic septic subfield of
\(\mathbb Q(\zeta_{631})\), with generator \(\eta\) of polynomial
\[
 X^7+X^6-270X^5+116X^4+19848X^3-31904X^2-375552X+720896 .
\]
Choose a generator \(\sigma\) of its Galois group. Put
\(\pi=63321+8\eta,\ \pi_i=\sigma^i\pi\) for \(0\le i<7\).
The [checker](hecke-slice-profiles/replay/check_sl28_descent.py)
verifies these inputs.

* The field \(F\) has class number one and two splits completely.
  For the class number, [PARI's bnfcertify with flag one](https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#bnfcertify)
  proves the true class group is a quotient of the computed trivial group.
* The \(\pi_i\) are totally positive and \(1\bmod8\). The norm of
  \(\pi\) is \(4409\cdot925630189617460587146472699049\), two
  distinct primes \(1\bmod8\) splitting completely in \(F\).
  At each of the fourteen primes in \(S_B\) over them, just one
  \(\pi_i\) has valuation one and the other six are nonsquare units.
* The quadratic residue readings of six integral units have binary
  rank six already above 4409. Thus among unit square classes only
  \(1,-1\) are locally square throughout \(S_B\). Indeed the unit
  square-class dimension is seven and \(-1\) is locally square there.

Write \(\chi_i\) for the quadratic character of \(\pi_i\). Put
\[
 x=\sum_i\alpha^i\chi_i,\qquad y=\sum_i\alpha^{-i}\chi_i .
\]
The characters \(\chi_i\) are independent by their valuations.
Consequently \(x\) is onto \(k\), and its kernel cuts out \(\Omega_B\)
over \(F\). Conjugation by a lift of \(\sigma\) scales \(x\) by
\(\alpha\) and \(y\) by \(\alpha^{-1}\). The field is Galois over
\(\mathbb Q\) with group \(B\), since a seventh power of a lift
in the finite quotient is fixed in \(U\) and hence zero. Its
reality and dyadic splitting follow from the corresponding facts
for the \(\pi_i\). Inertia at 631 has order seven since the
quadratic layers are unramified there.

At a prime of \(\pi_i\) all six unit characters restrict to the same
unramified character \(\nu\). The sum of the seven powers of
\(\alpha\) is zero, so
\[
             x=\alpha^i(\chi_i+\nu),\qquad
             y=\alpha^{-i}(\chi_i+\nu)
\]
on the full decomposition group. Thus
\(x^2\cup y+x^4\cup x^4\) vanishes there even as a cochain.
It vanishes in local cohomology elsewhere, since outside \(S_B\)
the finite restrictions are unramified and the real restrictions
are trivial. Brauer injectivity (Milne VIII, Theorem 4.2) over \(F\) gives a primitive \(A\)
coordinate by coordinate. Average it as
\[
 A_*(g)=\sum_{j=0}^6 \alpha^{-j} A(\widetilde\sigma^j g\widetilde\sigma^{-j}).
\]
Here \(\widetilde\sigma\) is a lift to the absolute group. This is
still a primitive because the two cup terms have weight one.

We verify that the errors of \(A_*\) off \(S_B\) can be killed by
a scalar character, as in (7). Since the class number is one,
the test classes of even valuation everywhere are represented by
units. The residue calculation leaves only \(-1\) to test.
On inertia off \(S_B\) the restriction of \(A\) is a character
unchanged by conjugation by \(G_F\) when the place is transported
along with it. Indeed \(x,y\) vanish on that inertia and the top
line is central in (2). The same holds at real places.
The sum of its local readings on \(-1\) is therefore unchanged
under each transport by \(\widetilde\sigma^j\), as \(-1\) is rational.
The sum for \(A_*\) vanishes by \(\sum_j\alpha^{-j}=0\).
This use of averaging requires no order-seven element in the
absolute Galois group.

After the scalar correction (2) gives a lift over \(F\) unramified
over \(\Omega_B\) and split at its real places. The odd affine sum
over the seven cosets gives a lift over \(\mathbb Q\) with the same
properties. Its restriction over \(\Omega_B\) factors through the
ordinary class group and has nonzero transgression, as required.

In fact the resulting elementary unramified extension has degree
\(64\) over \(\Omega_B\). For the affine sum take coset representatives
\(\widetilde\sigma^j\) and lifts with diagonal residual images, choosing
the residual lift of \(\sigma\) in the torus. On \(G_{\Omega_B}\)
the lower coordinate is still \(y\), since each transport cancels
the inverse weight. It is nonzero there. Otherwise \(y\) would be
an additive function of \(x\), hence a combination of \(x,x^2,x^4\),
whose three torus weights all differ from \(\alpha^{-1}\).
The lower image is therefore all of \(k\) by torus stability.
The differences under \(U\) then give the entire upper line.

## Arithmetic controls and scope

**Corollary (Vanishing in five nonic fields).**
For the five degree-nine fields below, the transgression on the
ordinary class group of the splitting field vanishes.

The five polynomials in the [checker](hecke-slice-profiles/replay/check_sl28_descent.py)
are from the [LMFDB degree-nine 9T27 list](https://www.lmfdb.org/NumberField/?galois_group=9T27).
The checks use SageMath 10.9 with PARI's degree-nine Galois data.
They verify irreducibility, group 9T27, signature \((1,4)\), field
discriminant \(p^4\) and the prime decompositions. A tame inertia
generator with the indicated cycle type is a transvection in
\(\mathrm{PSL}_2(8)=\mathrm{SL}_2(8)\).

| \(p\) | Degrees at two | Order of decomposition | Reason (1) fails |
|---:|:---|---:|:---|
| 1429 | 1, 1, 7 | 4 | nonzero Frobenius term and odd parity |
| 1567 | 1, 1, 7 | 4 | nonzero Frobenius term |
| 1613 | 9 | 4 | nonzero Frobenius term and odd parity |
| 1693 | 1, 1, 7 | 2 | odd parity |
| 1997 | 1, 1, 7 | 2 | odd parity |

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_sl28_descent.py
~~~

These are examples of vanishing for the ordinary class-group map.
None has trivial residual restriction at two. They do not test (3)
or give a Hecke dimension in the minimal scalar family. The checker
also verifies (5) for all 512 triples and the local trace and
commutation identities. The open case at nonreal prime level needs
\(p\equiv3\bmod4\), complete splitting at two and local pairs
\((1,1),(2,1)^4\) at \(p\), followed by (4) and (3).
