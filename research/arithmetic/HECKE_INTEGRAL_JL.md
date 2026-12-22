# Three integral lattices in one Jacquet–Langlands packet

Fix the binary system at 431 cut out by \(X^3-X-8\). At discriminant
\(41\cdot61=2501\) and Eichler level 431 the Shimura Jacobian has
**eight** residual copies. Its integral Hecke order is the same as
the simultaneous-new modular order at 1077931. The modular optimal
quotient has **eighteen** copies and its embedded dual has **two**.

| Localised object | Order rank | Order type | Tate rank | Tate top | Residual multiplicity |
|---|---:|---:|---:|---:|---:|
| Full modular Jacobian | 488 | 3 | 976 | 4 | 2 |
| Simultaneous-new optimal quotient | 288 | 27 | 576 | 4 | 18 |
| Embedded modular dual | 288 | 27 | 576 | 36 | 2 |
| Shimura Jacobian | 288 | 27 | 576 | 16 | 8 |

Ranks are over \(\mathbb Z_2\). Type means socle dimension of the
order modulo two. Tate top means dimension modulo the maximal ideal.
Multiplicity counts copies of the **two-dimensional** residual
representation in the maximal-ideal torsion. The factor of two
between Tate top and multiplicity in the last row comes from
self-duality. One cannot read that row from the type by the full
modular Jacobian formula.

## Transfer with one ramified prime held fixed

Take a prime \(a\ge5\) satisfying the minimal hypotheses and **both**
base inputs of [Type under scalar level raising](HECKE_SCALAR_RAISES.md#statement)
at \(N=a\). In particular the conductor forces nontrivial transvection
inertia at \(a\). Write \(k\) for the residual trace field and
\(W=W(k)\). At 431 these inputs are supplied by the
[base calculation](HECKE_SCALAR_RAISES.md#two-split-primes-over-431).
Let \(Q\) be distinct primes \(\ge5\) away from \(a\) of residual
trace zero, with the marks \(U_q\equiv1\). Each residual Frobenius
is scalar or a transvection. Write \(d_S=\prod_{q\in S}q\),
\(s=s(S)\) for the number of scalar primes in \(S\subseteq Q\), and
\[
 T=T_Q,\qquad E_S=T/(U_q^2-1:q\in S),\qquad
 D_S=\begin{cases}d_S& |S|\text{ even},\\ a d_S& |S|\text{ odd}.\end{cases}
\]
Use the full local order including \(T_2\). Let \(J_S\) be the Jacobian
of discriminant \(D_S\), Eichler level \(a d_Q/D_S\), with \(D=1\)
meaning the modular curve. Thus \(J_\varnothing\) is at the **full**
level. Denote the localised covariant Tate lattice by \(V_S\).

**Theorem (Integral transfer at two).**
The Hecke image on \(J_S\)
is \(E_S\), of type \(3^{1+s}\). Let \(\rho_S\) be the marked
two-dimensional representation over this order. With the local
modules below, all extended to \(E_S\), there is an isomorphism
of Hecke and Galois modules
\[
 V_S\simeq \rho_S\otimes_{E_S} N_S,\qquad
 N_S=\mathcal L_2\otimes_{E_S}\bigotimes_{q\in S} C_q,\qquad
 C_q=\operatorname{coker}[\,P_q\ M_q\,].
 \tag{1}
\]
Here \(P_q=\rho_S(\tau_q)-1\), \(M_q=U_q^{-1}\rho_S(F_q)-1\)
for a tame generator and arithmetic Frobenius. The cokernel uses
**all four columns** in the two-row matrix. The dyadic factor
\(\mathcal L_2\) is (9) of the
[modular lattice calculation](HECKE_SCALAR_RAISES.md#saturation-for-all-the-cuts).
At a transvection prime \(C_q\) is free of rank one. At a scalar
prime it contributes a factor two to both top and reduced socle.
In particular
\[
 \dim_k N_S/\mathfrak m N_S
 =\dim_k\operatorname{soc}(N_S/2)=2^{1+s},\qquad
 J_S[\mathfrak m]\simeq\bar\rho^{\oplus 2^{1+s}} .
 \tag{2}
\]
For the same rational constituents the modular optimal quotient
uses only \(\mathcal L_2\) over \(E_S\). Its embedded dual uses the
dual coefficient lattice, with adjoints identified by Fricke.
Their multiplicities are \(2\cdot3^s\) and \(2\).

In particular, take **any even number** \(s\) of completely split
primes for the 431 field, and put all of them in the discriminant.
Multiplicities on these Shimura curves are unbounded at a fixed
residual representation. The primes are available by Chebotarev
in the fixed \(S_3\) splitting field. Neither 2 nor 3 is needed
as a discriminant prime.

### Proof. Orders and character groups

The [classical correspondence](sources/jacquet-langlands-IAS-2026.pdf)
and the Jacobian isogeny identify the characteristic-zero representations
on the two sides. See [Hamidi, §2](sources/hamidi-d-new-modular-shimura-degree-2607.23244v1.pdf)
and [Pastén, §4](sources/pasten-shimura-abc-1705.09251v4.pdf).
All constituents are new at \(a\) by inertia. At a transferred
prime use the operator normalised to match the modular Steinberg
root \(U_q\). At a retained split place the same local representation
on Iwahori invariants gives the same operator, including on both
old translates. This identifies the **generated** integral orders
by identifying generators inside the rational endomorphism algebra.
No integral isogeny is being assumed. The mixed image theorem
[(1) for scalar raises](HECKE_SCALAR_RAISES.md#statement) now gives
the stated order and type.

On this rational representation Galois acts by the matrices of
\(\rho_S\) on the first factor, identically on translates. Four
Galois elements forming a residual matrix basis still form an
\(E_S\)-basis of the matrix algebra since the determinant is a unit.
Thus the matrix units preserve \(V_S\). Splitting by them gives
\(V_S=\rho_S\otimes N\) integrally with \(N\) a \(W\)-lattice,
generically free of rank one. For the latter assertion each two-copy
old space is cyclic for its companion matrix, even in the event of a
repeated root. Products of such spaces are cyclic for the several
commuting marks.

For semistable reduction at \(v\ne2\) write \(X_v(J)\) for the
characters of the torus of the **dual** Jacobian, completed and
localised, covariant in \(J\). Then
\[
 X_v(J)=V/V^{I_v}.
 \tag{3}
\]
Indeed the toric Tate module of the dual is saturated and is
the orthogonal complement of the invariants by
[SGA 7 I, IX, §2](sources/grothendieck-sga7-ix-2-toric-part.html)
and [§9.2](https://grothendiecksga.com/read/sga7/en/9-9.html).
Dualising its inclusion using the perfect Weil pairing gives (3).
Invariants are saturated. Replacing them by the image of a tame
difference without checking its index would be wrong at a scalar prime.
At \(a\), however, \(P_a^2=0\) and \((P_a e,e)\) is a basis for a
suitable \(e\) by residual ramification. So \(X_a(J_S)=N\) whether
\(a\) divides the discriminant or the level.

### The local quotient and saturation

Over the new scalar ring \(S_q\) of
[(2) in the local calculation](HECKE_SCALAR_RAISES.md#the-local-factor-with-the-frobenius-root),
the matrix pair has all two-row minors zero. Apart from the sign
ring \(W[U_q]/(U_q^2-1)\) the ring is free of rank four over
\(W[[b,z,c-y]]\), in the coordinates there. Reducing the parameters,
two and \(U_q-1\) leaves \(k[A,C,X]/(A,C,X)^2\) and
\[
 P=\begin{pmatrix}A&0\\ C&A\end{pmatrix},\qquad
 M=\begin{pmatrix}X&C\\0&X\end{pmatrix}.
\]
The cokernel has basis \(e_1,e_2,Ce_1,Ce_2\) since
\(Ae_1=Ce_2,\ Ae_2=Xe_1=0,\ Xe_2=Ce_1\).
The last two form its socle and the ring acts faithfully.
The same four generators lift over the parameters **with** the sign
ring. On inverting two, \(M/(q-1)\) is a rank-one idempotent and all
columns lie in its image. Hence the surjection from the free module
on these four generators is an isomorphism after inverting two
and therefore integrally. For a socle computation with parameters
alone the extra sign factor reduces to \(k[v]/v^2\), with socle
dimension one. At a transvection prime \(M\) has a unit entry,
so the minors already give a free line as cokernel.

For \(\mathcal L_2\) the local test in (9) gives the same module
up to a rotation of the two coordinates. In particular it too is
faithful on its separate parameter reduction. Take completed tensor
products over \(W\) in the independent local variables, with the
smooth variables of the raised presentation. All modules just used
are free over the product of the parameter rings, so are maximal
Cohen–Macaulay. The lifted global equations and two are parameters
for every mixture of full and new rings by
[Changing several conditions](HECKE_SCALAR_RAISES.md#changing-several-conditions).
Consequently all the tensor products cut by these equations are
\(W\)-free. This argument also applies if a further prime is made
new in the **ring** before its module \(C_q\) is inserted.

Suppose (1) holds at \(S'\) and \(q\notin S'\). First project its
coefficient lattice to \(E_{S'\cup\{q\}}\). Then quotient the two
copies by the four displayed columns acting on that projection.
The result is
\[
 X_q(J_{S'})\simeq
 (N_{S'}\otimes_{E_{S'}}E_{S'\cup\{q\}})\otimes C_q .
 \tag{4}
\]
Indeed the map from the Tate lattice to the right is onto.
Rationally the projection kills the unramified translates and on
every Steinberg constituent the columns span the inertia-fixed
line since \(P_q\ne0\). The target is torsion-free by the preceding
paragraph. The kernel is therefore exactly the saturation in (3).
This also removes dependence on the choice of lift of Frobenius
or generator of tame inertia.

### Changing the discriminant

Start at \(S=\varnothing\) with the modular lattice (10) in the
[scalar-raise proof](HECKE_SCALAR_RAISES.md#saturation-for-all-the-cuts).
For \(q\in S\) put \(S'=S-\{q\}\) and \(m=d_{Q-S}\).
There are two different steps.

* If \(|S|\) is odd, put \(D=d_{S'}\). The character sequence is
  \[
  0\longrightarrow X_a(J_0^{Daq}(m))
   \longrightarrow X_q(J_0^D(maq))
   \longrightarrow X_q(J_0^D(mq))^{\oplus2}\longrightarrow0.
  \]
  The right term vanishes locally. Every characteristic-zero
  representation there is unramified at \(a\), impossible for
  our residual system, and the lattice is torsion-free.
  See [Helm, Theorem 5.4 and §10](https://arxiv.org/pdf/math/0401265)
  and [Kohel, Theorem 4.2](sources/kohel-hecke-module-structure.pdf).
* If \(|S|\) is even, the two groups
  \[
      X_a(J_0^{d_S}(ma)),\qquad X_q(J_0^{a d_{S'}}(mq))
  \]
  are both the degree-zero divisor lattice of the definite
  quaternion algebra of discriminant \(a d_S\) with Eichler
  level \(m\). Use [Kohel, §3 and Theorem 4.3](sources/kohel-hecke-module-structure.pdf)
  and [Buzzard, Theorems 4.7 and 4.10](https://www.ma.imperial.ac.uk/~buzzard/maths/research/papers/shimura.pdf)
  with the coarse-model discussion in Helm.

Here is the operator detail needed for iteration. Kohel states
compatibility away from the level. On the common definite set keep
the same Iwahori flags at each \(\ell\mid m\). At either reduction
prime the two degeneracies at \(\ell\) forget the oriented edge
or take its other endpoint. This follows directly by transporting
the prime-to-reduction subgroup on the supersingular object through
the isogeny. Hence the correspondence for \(U_\ell\) sums the
continuations other than the reverse edge on **both** sets.
On degree-zero graph cycles the forward map for forgetting sends
an edge to its image. The transpose for the weighted monodromy
pairing counts each lift with weight the ratio of the stabiliser
orders downstairs and upstairs, precisely the number of lines
in its orbit. Equivalently one can count the lifts on a fine
cover first. Reversing the convention for characters transposes
the action by the pairing and is intertwined by reversing the
\(\ell\)-edge on both sides. This proves the needed compatibility
also at the remaining old places, without dividing a lattice by a
stabiliser order. On the common support the new marks are already
determined rationally by the good eigenvalues and multiplicity one.
Equality of maps of free lattices can be checked rationally.
Localisation away from the level selects the desired marks since
all allowed roots reduce to one.

Both steps identify \(X_a(J_S)\) with \(X_q(J_{S'})\). Applying
(4) proves (1). Top dimensions multiply before cutting and are
unchanged by the local quotient. Reduced socle dimensions can be
computed with any parameters on a maximal Cohen–Macaulay module
by regular-element change of rings for Ext from \(k\). Compute
with the separate local cuts and take simultaneous kernels in
each factor. This gives (2). The modular comparison is
[(7) for optimal quotients](HECKE_SCALAR_RAISES.md#multiplicity-in-the-optimal-quotient-and-its-dual).
This proof uses the integral character sequence at two, independently
of the odd-prime multiplicity theorem of
[Manning, Theorem 1.1](https://arxiv.org/pdf/1902.06878#page=2).

## Projectors, degrees and signs

**Theorem (Transfer of congruence exponents).**
For \(S=Q\) let
\(E=E_Q\). For any rational projector in the new Hecke algebra,
the least power of two clearing it on the Shimura lattice, the
modular optimal lattice and the embedded dual is the same as in
\(E\). On the full modular lattice use \(T\) instead. These statements
hold also after extending \(W\) to a splitting DVR \(\mathcal O\),
using its uniformiser \(\pi\).

In particular, at one new eigenpoint \(\lambda\), write \(e_\lambda\)
for its primitive projector and \(c_R(\lambda)\) for the least \(i\)
with \(\pi^i e_\lambda\in R\otimes_W\mathcal O\), extending by zero on
the old space for \(R=T\). Then
\[
 c_T(\lambda)-c_E(\lambda)
   =\sum_{q\in Q} \min_{i,j} v_\pi\bigl(\lambda(P_{q,ij})\bigr).
 \tag{5}
\]
The right side measures precisely the depths of trivial inertia,
with zero allowed. The sum concerns a **single eigenpoint**.

### Proof. Faithfulness through the cut

For each of the coefficient modules in (1) and the optimal quotient,
the ring acts faithfully **modulo two**. Here are the details that
allow a change of parameters in this assertion. Before the global cut
map the product algebra to several copies of the product module by
evaluating on generators. Modulo the separate parameters and two
this map is injective by the explicit two-generator calculations
above, tensoring the faithful representations over \(k\). A regular
module at a remaining factor is harmless. Source and target are finite
free over the regular parameter ring, so a maximal minor is a unit.
The cokernel is free over that parameter ring and therefore maximal
Cohen–Macaulay if nonzero. The injection survives the global equations
and two. The dual case follows by transposition.

Thus the multiplier order of each lattice is exactly its Hecke order.
Indeed if a rational multiplier stabilises the lattice, clear a minimal
power of two to put it in the ring. A positive power would give a
nonzero residue acting as zero. The same proof works after extension
using \(\pi\). This proves the projector assertion.

For (5) let \(I_q=(P_{q,ij})\) in the full local ring \(L_q\).
The old ring is \(O_q=L_q/I_q\). The identity
\(I_q=\operatorname{ann}_{L_q}(\delta_q)\) follows since
\(\delta_q=U_q^2-1\) is regular on \(O_q\) and kills \(I_q\).
The module \(I_q\) is maximal Cohen–Macaulay by the sequence with
quotient \(O_q\), and is canonical over \(S_q\) by this annihilator
description and Gorensteinness of \(L_q\). In detail, reduce by
common parameters and two. The inclusion of \(I_q\) survives since
\(O_q\) has full depth. Its reduced image in the Artin Gorenstein
ring is the whole annihilator of \(\delta_q\) by length, using
\(0\to O_q\xrightarrow{\delta_q}L_q\to S_q\to0\)
and \(0\to I_q\to L_q\to O_q\to0\).
Thus the reduction is the dual of the reduced \(S_q\), in particular
faithful.

Tensor the inclusions \(I_q\subset L_q\) before the global cut.
The cokernel is filtered by products with one \(O_q\) and remaining
factors \(I_r\) or \(L_r\), by changing one factor at a time.
All have full depth. The product inclusion therefore stays saturated
over \(W\) after cutting. Its image \(J=\prod I_q T\) is exactly
the lattice of elements of \(T\) supported on the simultaneous-new
space, since every new inertia is nontrivial in characteristic zero.
Viewed in \(E\), \(J\) has multiplier order \(E\) by the same
faithfulness argument with the canonical factors. These statements
persist over \(\mathcal O\).

On the \(\lambda\)-coordinate the projection of \(J\) is
\(\pi^b\mathcal O\) for \(b\) the sum in (5), whereas its intersection
with that coordinate is \(\pi^{c_T(\lambda)}\mathcal O\). The least
\(i\) with \(\pi^i e_\lambda J\subset J\) is consequently
\(c_T(\lambda)-b\). By the multiplier assertion it equals
\(c_E(\lambda)\), proving (5).

For any of these lattices \(V\), the congruence group for a projector
\(e\) is
\[
 V/\big((V\cap eV[1/2])+(V\cap(1-e)V[1/2])\big)
       \simeq eV/(V\cap eV[1/2]).
\]
Its exponent is precisely the denominator on \(V\). For a self-adjoint
orbit projector on a principally polarised Jacobian this is the local
kernel of the polarisation restricted to the embedded factor. Indeed
the orthogonal projection of a unimodular lattice is dual to its
saturated intersection, since integral functionals on that intersection
extend. For an optimal elliptic factor the restricted polarisation is
multiplication by the parametrisation degree. Thus for an elliptic
newform in this setting the drop from the classical modular degree
to the Shimura degree in two-adic valuation is (5) over \(\mathbb Z_2\).
Use the standard optimal degrees with compatible degree-one divisor
normalisation, or intrinsically the polarisation integers. This is
a conditional application to such eigenforms, not an assertion that
a given block contains an elliptic factor. For higher-dimensional
orbits the projector determines the **exponent** locally. To get
the order one needs all the elementary divisors. Compare
[Hamidi, Theorems A and B](sources/hamidi-d-new-modular-shimura-degree-2607.23244v1.pdf),
whose Theorem B treats odd residue characteristic.

### Simultaneous signs

For \(G=C_2^{|Q|}\) acting by the new marks, \(E\) and the three
coefficient lattices are free over \(W[G]\). Indeed before the global
cut the separate new factors and modules are free over the independent
sign rings, by the calculation above and the transvection presentation.
They are flat over \(W[G]\), being finite free over power series in
the separate parameters over this ring. Resolve the global cut by
its Koszul complex. After sign augmentation and reduction modulo two
the equations are still parameters on the remaining Cohen–Macaulay
products, since the quotient is finite length and removing the signs
modulo two removes only nilpotents. Thus first Tor with \(k\) vanishes,
which implies freeness for finite modules over the local sign ring.
Duality preserves regular summands. Replacing \(U_q\) by \(-U_q\)
only relabels the characters.

If a lattice has regular rank \(b\), its quotient by the sum of all
simultaneous sign eigensublattices is
\[
 \bigoplus_{i=1}^{|Q|}(W/2^i)^{b\binom{|Q|}{i}}.
 \tag{6}
\]
Indeed the inclusion matrix per regular summand is the tensor power
of the two-sign character table, with Smith factors 1 and 2 at each
step. These exponents grow even with the residual representation
fixed. They concern sign lattices as a whole.

## Component groups and the modular polarisation length

Take \(S=Q\) and for \(q\in Q\) write \(E^{-q}\) and \(N^{-q}\)
for the order and Shimura coefficient lattice with that prime **omitted
from the level**, still new at the other primes. The parity convention
for \(D_S\) still applies. Let \(\Phi_q\) be the geometric component
group of \(J_Q\) at \(q\), localised at the specified system and
completed at two. Put \(K_{\rm mod}\) equal to the local kernel of
the polarisation from the embedded modular dual to the optimal quotient.

**Theorem (Component groups and the total congruence length).**
There are presentations as \(W\)-modules
\[
 \Phi_q\simeq\operatorname{coker}\left(
   \begin{pmatrix}q+1&T_q\\ T_q&q+1\end{pmatrix}:
    (N^{-q})^2\longrightarrow (N^{-q})^2\right),
 \tag{7}
\]
where \(T_q\) is the good operator at the lower level. Moreover
\[
 \operatorname{length}_W K_{\rm mod}
     =2\sum_{q\in Q}\operatorname{length}_W\Phi_q .
 \tag{8}
\]
Here the component groups are those of the **whole localised
Shimura Jacobian**, and the left side measures the whole simultaneous
new subspace in the classical Jacobian. Compare the elliptic
parametrisation formula discussed in [Pastén, §6.2](sources/pasten-shimura-abc-1705.09251v4.pdf).
No individual isogeny or ordering of the transferred primes occurs
in (8).

### Proof. The primitive invariant line

Set \(M=\mathcal L_2\otimes\bigotimes_{r\ne q} C_r\) over \(E\).
Thus \(N_Q=M\otimes C_q\). Write \(e_1,e_2\) for the classes of the
standard generators of \(C_q\). In the \(q\)-frame put
\[
 \iota:M\longrightarrow (M\otimes C_q)^2,\qquad
 m\longmapsto(-m\otimes e_2,m\otimes e_1).
\]
This injection is saturated. On the separate parameter reduction
it is the tensor of the identity on the other modules with evaluation
on both generators of the faithful \(C_q\). The free-cokernel
argument used for the multiplier order applies before cutting.

Write \(P_q=\left(\begin{smallmatrix}a'&b\\ c&-a'\end{smallmatrix}\right)\).
The relations \(a'e_1+ce_2=be_1-a'e_2=0\) give \(P_q\iota=0\).
Applying \(P_q\) to the four generators of \(C_q^2\) gives the
multiples \(c,-a',-a',-b\) of \((-e_2,e_1)\), in order by copy
and then generator. Therefore the invariants are exactly \(\iota(M)\)
by rational rank and saturation, and the tame image is
\(\iota(I_q M)\). The local representation is entirely Steinberg
at \(q\), so the invariant lattice is toric. The monodromy cokernel
sequence [Kohel, Theorem 4.1](sources/kohel-hecke-module-structure.pdf)
and SGA 7 IX, §9.2 give
\[
                     \Phi_q\simeq M/I_q M .
\]
This uses a generator with unit tame character. Replacing the tame
image by its saturation here would erase the component group.

Passing through the **old** image at \(q\) and retaining all other
new conditions gives
\[
 E/I_q E
   = E^{-q}[U]/(U^2-1,\ T_q-(q+1)U).
 \tag{9}
\]
Indeed the old image with its two translates first adjoins a root of
\(U^2-T_q U+q\) by the companion action. Impose \(U^2=1\) and multiply
by the unit \(U\). All these are ordinary ring quotients of \(T\),
even when the last one has torsion. The other inertia and dyadic
matrices on this quotient are obtained by base change from the lower
level. This follows already over the flat old image by trace descent
and uniqueness up to change of basis at an absolutely irreducible
system. The cokernels are invariant under these basis changes.
Presenting the resulting module using \(1,U\) and interchanging
rows and signs gives (7).

### Proof. Filter the saturated intersection

In the full modular coefficient lattice retain just the part supported
on the new rational subspace. This intersection equals the image of
the external product of the \(I_q\)'s with the dyadic module after
the full cut. Indeed the proof for \(J\) in (5) applies with
\(\mathcal L_2\) in the dyadic slot, so the image is saturated and
has the required generic support. Project it into the optimal lattice
\(M_0=\mathcal L_2(E)\). Its image there is \((\prod I_q)M_0\).
It follows by the two matrix-unit summands that
\[
 \operatorname{length}_W K_{\rm mod}
   =2\operatorname{length}_W\big(M_0/(\prod I_q)M_0\big).
\]

Order the primes arbitrarily. After the primes in an initial segment
\(B\) have been used the lattice is \(M_B=(\prod_{r\in B}I_r)M_0\).
It is the cut of the external product using the canonical modules
\(I_r\) of the **local** new rings in these slots and regular new
rings in the other slots. Indeed that product maps onto \(M_B\),
is \(W\)-free by full depth and is generically an isomorphism by
nonzero Steinberg inertia. In particular this description commutes
with the next quotient by \(I_q\). Here one tensors the
local ideal of entries in \(L_r\) over \(S_r\) via the marked local
representation, before taking its image in the global ring.
Changes of frame give
isomorphic modules by conjugating the pair of matrices and the
entry ideal. One can first adjoin formal entries for a strict
change of basis, conjugate over this flat power series extension
and then specialise the entries. A residual change of basis is
handled first with a fixed lift.

By (9) the quotient \(M_B/I_q M_B\) thus has the same presentation
as (7) with the analogous lower-level lattice using \(I_r\) at
\(r\in B\) and regular modules elsewhere, always with the dyadic
factor. It is a full lattice in the same generic rank-one
\(E^{-q}[1/2]\)-module as \(N^{-q}\). The determinant of the
displayed operator is independent of this lattice and nonzero by
the Weil bound. Thus its cokernel length equals the length in (7).
Adding the lengths proves (8). This determinant argument gives
equality of lengths, without identifying all Smith factors of the
successive quotients or splitting their extensions.

## Numerical certificate and polarisation

**Proposition (The packet at discriminant 2501).**
The ranks in the
opening table hold. The coefficient lattice on the Shimura side is
the localised degree-zero definite divisor lattice of discriminant
1077931 with the dot product. It is even unimodular of rank 288.
The Tate polarisation has 288 unit symplectic pairs. Each of the
four new sign spaces has order rank 72 and Tate rank 144. The
simultaneous sign congruence groups are
\(C_2^{144}\oplus C_4^{72}\) on the order and
\(C_2^{288}\oplus C_4^{144}\) on each of the three Tate lattices.

### The rank calculation

Run from the [replay directory](hecke-slice-profiles/replay)
with assertions enabled, Sage 10.9, GCC with M4RI, then Python
with NumPy.

    sage -python check_integral_jl.py
    python3 check_scalar_polarisation.py

The [rank checker](hecke-slice-profiles/replay/check_integral_jl.py)
works at **definite discriminant 431 with two flags**. This computes
the full order and its new quotient. The proof of (1) changes the
lattice. It would be circular to call the quotient of the flag
calculation the Shimura lattice at 2501.

* In the algebra \((-1,-431)\) use the maximal order and right-ideal
  Hom lattices from [the one-flag calculation](hecke-slice-profiles/replay/check_raised_brandt.py).
  The norm-one test separates 37 ideal classes and their masses sum
  to \(430/12\) with units taken modulo sign. The two projective
  lines of sizes 42 and 62 modulo the simultaneous unit actions
  give 93312 classes. Good operators sum the norm shells modulo
  target units. At a flag prime follow its isogeny and take every
  line except the reverse. Functions use the transpose convention.
* The [binary elimination](hecke-slice-profiles/replay/integral_jl.cpp)
  peels equations with one active column, then factors the remaining
  square matrix of size 21890 by PLUQ. Repeated inverse images of
  zero for \(T_3+1\) have dimensions
  \(192,340,420,480,512,536,552,552\). Each step checks independence
  and substitution. The Eisenstein line is excluded since \(3+1\)
  is even. The \(T_5+1\) cut leaves 488. All the remaining named
  shifts are nilpotent there. Good trace bits away from two are
  one exactly for irreducible reduction of \(X^3-X-8\).
* Evaluating monomials through \(T_{43}\), including \(T_2,U_{41},U_{61}\),
  on two top generators gives 488 independent operators. To see
  why this suffices, the selected primary summand lifts by idempotents.
  Its full integral image has rank at most 488 by characteristic-zero
  multiplicity one with cyclic old translates. The computed operators
  therefore span that order modulo two and generate by Nakayama.
  Commuting nilpotent shifts generate a nilpotent ideal, so this is a
  single local block. The old translates from 431 identify the system.
* The two operators \(U_{41}^2-1,U_{61}^2-1\) have ranks 112 and 104
  and joint image dimension 200. This is also the rational old
  dimension \(2\cdot56+2\cdot52-4\cdot4\) by the
  [lower-level counts](HECKE_SCALAR_RAISES.md#two-split-primes-over-431).
  Thus the quotient has dimension 288. The checker also finds 288
  independent operators on its dual, with top 18 and socle two.
  These last dimensions refer to a **coefficient** module.

For a check on the local types, take the evaluation vectors of the
independent monomials as columns. Multiplying the columns by every
shift and solving in this basis recovers the regular action. The
checker verifies the equalities on all rows, takes the common kernel
and iterates radical images. In full and simultaneous-new order the
two Hilbert functions are respectively
\[
 (1,11,48,106,126,82,45,38,22,7,2),\qquad
 (1,11,46,90,81,28,16,15).
\]
The common kernels have dimensions 3 and 27. In the new order the
product of the two sign differences has rank 72, agreeing with (6).

### The two pairings

At 431 formula (3) and the transvection basis identify the coefficient
lattice on the Shimura side with the definite lattice in the even
step. The monodromy form is the diagonal weight
\(|\operatorname{Aut}|/2\) by Kohel. All weights are one since 61
splits in both \(\mathbb Q(i)\) and \(\mathbb Q(\sqrt{-3})\), precluding
either extra unit field in the definite algebra. The dot product
on degree-zero divisors is even. For unimodularity, all operators on
the final packet are self-adjoint for the principal polarisation.
The good operators are self-adjoint and the new marks are scalar
signs on their orthogonal constituents. The local summand therefore
inherits a perfect pairing. In coordinates \((P_a e,e)\) its
alternating form is the determinant form times a symmetric form on
\(N_Q\), by rational Galois equivariance and multiplicity one.
Evaluating on \(((\tau_a-1)v,w)\) gives the monodromy form with
the tame character normalised to one by SGA 7 IX, §9.2, up to the
convention for sign. Since \(P_a\) takes the second copy isomorphically
onto the first, the symmetric form is perfect. This proves the
polarisation assertion and (6) gives the sign groups.

In contrast the map from the embedded modular dual to the optimal
quotient has local kernel of binary dimension **192**, length **622**
and exponent **\(2^{16}\)**. Its nonunit elementary divisors, written
as exponent followed by multiplicity, are
\[
 1:60,\ 2:32,\ 3:56,\ 4:2,\ 5:4,\ 6:18,\ 7:4,\
 8:4,\ 9:4,\ 10:4,\ 13:2,\ 16:2 .
\]
This is the [lower-level polarisation computation](HECKE_SCALAR_RAISES.md#the-polarisation-on-the-431-system)
replayed by [the second checker](hecke-slice-profiles/replay/check_scalar_polarisation.py).
In particular \(2^{16}\) is also the denominator in the **full**
order of the simultaneous-new projector, by faithfulness above.
It is different from the exponent four for separating signs inside
the new order. Neither number specifies the degree of an arbitrary
choice of Jacquet–Langlands isogeny.

### Two more finite checks

Run the [component checker](hecke-slice-profiles/replay/check_jl_components.py)
with Sage in the replay directory.

    sage -python check_jl_components.py

For \(q=41,61\) let \(r\) be the other prime. The odd step identifies
\(N^{-q}\) with \(X_r(J_0(431r))\), computed on definite discriminant
\(r\) with one 431 flag. The respective flag sets for \(r=41,61\)
have 1440 and 2160 elements. The \(T_3+1,T_5+1\) primary cuts give
\(60,44\) and \(64,48\). These final ranks already equal the
independently known lower new ranks. The checker uses functions,
so it sees the dual lattice. Both measured tops and socles for the
tested shifts are four. Transposition preserves the Smith factors
in (7). The [primary lifting and Smith routines](hecke-slice-profiles/replay/check_scalar_polarisation.py)
use 32 bits. All pivots are visible, with largest valuation 12.

| Component at | Nonunit Smith factors, exponent followed by multiplicity | Binary dimension | Length |
|---|---|---:|---:|
| 41 | 1:16, 2:12, 4:8, 5:5, 6:2, 7:1, 8:1, 9:1, 11:1, 12:1 | 48 | 156 |
| 61 | 1:16, 2:10, 3:2, 4:10, 5:3, 6:3, 8:1, 10:1, 11:2 | 48 | 155 |

Thus (8) gives \(2(156+155)=622\) from quaternionic calculations
at two smaller discriminants. The modular calculation above uses
degeneracies on modular symbols. It gives the same length and the
additional extension data visible in exponent 16.

The verification is internal. The finite computations certify the
ranks, the component presentations and the modular kernel. The transfer, including compatibility
at remaining Iwahori places and saturation in (4), is a written
argument and has not been independently refereed.
