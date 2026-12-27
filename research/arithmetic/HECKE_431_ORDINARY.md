# The ordinary two-part for odd twists at 431

Let \(E_0=[1,-1,1,-9,-8]\). Write \(E=E_0^{(D)}\), where \(D\)
is an odd fundamental discriminant prime to 431, allowing \(D=1\).
Write \(P\) for the set of primes dividing \(D\). Use all finite Euler
factors and the period of the absolute minimal differential on the entire
real curve. Put \(v_2(0)=+\infty\), and give an infinite two-primary
Selmer group length \(+\infty\).

**Theorem (Ordinary comparison at 431).** For every such \(D\),
\[
 v_2\left(\frac{L(E,1)}{\Omega_E\prod_\ell c_\ell(E)}\right)
          =\operatorname{length}_{\mathbb Z_2}
                     \operatorname{Sel}_{2^\infty}(E/\mathbb Q).       \tag{6}
\]
The rational torsion is trivial. In particular a unit is equivalent to
\(\operatorname{Sel}_2(E/\mathbb Q)=0\), including when the central
value vanishes.

The argument uses Kato's ordinary divisibility **after inverting two**.
Its missing integral information comes from equal degrees. On the analytic
side it suffices to compute four modular symbol differences. On the
algebraic side a single calculation in degree twelve controls the whole
cyclotomic tower. Both degrees then increase by the same amount at every
new prime. The comparison uses no conjectural leading coefficient or
general rank converse.

## Notation and local data

Let \(F_n=\mathbb Q(\zeta_{2^{n+2}})^+\), \(F_\infty=\bigcup F_n\),
\(\Gamma=\operatorname{Gal}(F_\infty/\mathbb Q)\),
\(\Lambda=\mathbb Z_2[[\Gamma]]=\mathbb Z_2[[t]]\), with \(1+t\)
the image of 5. For odd \(q\) let \(g_q=[\Gamma:\overline{\langle q\rangle}]\)
using its image modulo sign. This is finite. For \(q\in P\) set
\[
 b_q=\begin{cases}2 & a_q(E_0)\text{ even},\\0 & a_q(E_0)\text{ odd}.\end{cases}
 \qquad d(P)=2+\sum_{q\in P} b_q g_q .
\]
Equivalently \(b_q\) is the multiplicity of 1 in the characteristic
polynomial of Frobenius on \(V=E_0[2]=E[2]\), including multiplicity
two for a transposition.

The [minimal model and local calculation](HECKE_RADO_VALUES.md#passing-to-central-values)
apply unchanged, with the number of roots allowed to vary. Thus the
only indices different from one can occur at \(q\in P\), and there
\[
 c_q(E)=1+\#\{\text{roots of the auxiliary cubic in }\mathbb F_q\}
       =\# V^{\mathrm{Fr}_q}.
\]
There are no rational invariants on \(V\), even over \(F_\infty\),
since the residual image contains the group of order three there.
Good reduction at two with \(a_2(E)=\pm1\) excludes odd torsion over
\(\mathbb Q\). Let \(\alpha\) be the unit root of \(X^2-a_2(E)X+2\)
and \(u=v_2(1-\alpha)=v_2(\#\widetilde E(\mathbb F_2))\).

## The analytic degree

Use the [rational symbols and the two calibrations](HECKE_RADO_VALUES.md#exact-examples-without-the-general-bsd-assumption)
in (5), which only require the curves of conductors 431 and 3879.
For each sign put \(Y_\pm=2X_\pm/R(D_0)\) with \(D_0=1,-3\)
respectively, and write \(Y(r)=Y\{\infty,r\}\). The following are
exact checks on the level 431 symbols.
* On every Manin path the two \(Y\)'s are integral and equal modulo two.
  Indeed bottom rows \((0,1),(1,j)\) for \(0\le j<431\) represent all
  left cosets for \(\Gamma_0(431)\). Decomposition by continued
  fractions therefore gives the assertion on every rational path.
* For \(a=1,5,9,13\), the differences
  \(Y_+(a/16)-Y_+(a/8)\) are \((-6,-1,-8,-1)\).

With \(h=|D|\), define
\[
 S_D(r)=\tfrac12\sum_{b\bmod h}\chi_D(b)Y_{\operatorname{sgn}D}(r+b/h).
\]
This is even in \(r\). It is the plus symbol of the twist in real
period units. Indeed character summation of the translates gives
\(\tau(\chi_D)f_E\), and pairing \(b,-b\) picks the indicated sign.
The scalar is fixed by the same-sign reference in (5), since
\(\tau(\chi_D)/\sqrt h\) and \(\sqrt h\,\Omega_E\) are constant
for each sign. In particular \(S_D(0)=L(E,1)/\Omega_E\).
This reasoning uses the whole translated primitive, so it remains
valid when \(S_D(0)=0\).

On odd classes \(a\bmod 2^k\) take the masses
\[
 \alpha^{-k}\big(S_D(a/2^k)-\alpha^{-1}S_D(a/2^{k-1})\big).
\]
The relation \(\sum_{j=0}^1 S_D((r+j)/2)=a_2(E)S_D(r)-S_D(2r)\)
shows compatibility. Push to \(\Gamma\), pairing opposite classes
for \(k\ge2\). This gives an **integral** element \(\mathcal L_D\)
by the first check. The total mass, computed at \(k=1\), is
\[
             \mathcal L_D(0)=(1-\alpha^{-1})^2 L(E,1)/\Omega_E.       \tag{7}
\]
At a primitive even character \(\chi\) of conductor \(2^k>1\), evaluation
at \(\chi^{-1}\) gives \(\alpha^{-k}\tau(\chi^{-1})L(E,\chi,1)/\Omega_E\).
The second term cancels by primitivity and the first follows by
Gauss summation as in (5).

For \(D=1\) the second check gives reduction
\((1+t)+(1+t)^3=t^2+t^3\bmod(2,t^4)\). For general \(D\), reduce
the paired masses modulo two. Every character weight on a unit becomes
one and either sign gives \(Y_+\). For a prime \(q\in P\) the
sum of the nonzero translates of the original symbol is
\[
 \sum_{j=1}^{q-1} Y_+(r+j/q)
       =a_q(E_0)Y_+(qr)-Y_+(q^2r)-Y_+(r)
\]
by the Hecke relation at \(qr\). Iterate for distinct primes, since
multiplication by \(q\) permutes the other sets of shifts. Chinese
remaindering gives exactly the shifts by units modulo \(h\).
Thus the reduction is multiplied by
\(\prod_{q\in P}(a_q(E_0)[q]^{-1}-[q]^{-2}-1)\) in the group ring,
where \([q]\) denotes the image in \(\Gamma\). A factor is a unit
for odd trace and a unit times \(([q]-1)^2\) otherwise. The order
of \([q]-1\) modulo two is \(g_q\), by writing \([q]=(1+t)^{g_q z}\)
with \(z\in\mathbb Z_2^\times\). Hence
\[
                   \operatorname{ord}_t(\mathcal L_D\bmod2)=d(P).   \tag{8}
\]

## A group with exact specialization

Put \(T=T_2E\), \(A=E[2^\infty]\). At two use the [ordinary sequence](https://arxiv.org/pdf/math/9809206#page=14)
from the discussion between Greenberg's Propositions 2.1 and 2.2,
\(0\to T^+\to T\to T^-\to0\) given by reduction. The étale
quotient is unramified of rank one with Frobenius \(\alpha\).
Write \(A^\pm=T^\pm\otimes\mathbb Q_2/\mathbb Z_2\),
\(V^\pm=T^\pm/2\). At 431 inertia acts by a primitive unipotent
on \(T\), by Tate uniformization with discriminant valuation one
(the possible quadratic splitting character is unramified). In
particular formation of inertia invariants commutes with reduction
modulo every power of two.

At level \(F_n\), use the mapping fibre \(C_n(W)\) of the following
map of continuous cochains for \(W=T,V\) or \(T/2^j\).
\[
 C^\bullet(G_{F_n,S},W)\longrightarrow
 C^\bullet(F_{n,2},W^-)\ \oplus\
 \bigoplus_{v\mid431} C^\bullet(F_{n,v},W)/C^\bullet_{\rm ur}(F_{n,v},W).
                                                                    \tag{9}
\]
Here \(S\) comprises the places over \(2,431,P,\infty\). The unramified
subcomplex is inflated from the residue field on inertia invariants.
There is **no** target at \(P\). The mapping fibre is the cone
shifted by \(-1\), so its long exact sequence goes from global to
local degree \(i\) and then to fibre degree \(i+1\).

Write \(C_\infty(W)\) for (9) over \(\mathbb Q\) with coefficients
\(W\otimes\Lambda\), with inverse tautological action on the second
factor. Use the same convention for the local terms. Here are the
control facts used below, with the real place included.
* At every finite level \(H^0(C_n)=0\) and \(H^i(C_n)=0\) for \(i>2\).
  The first follows from the absence of global invariants. At a real
  place complex conjugation on \(V\) is a transposition. A vector
  and its conjugate giving a basis modulo two lift to a permutation
  basis of \(T\). Hence all positive and Tate cohomology there
  vanishes. Global cohomology in degrees above two is detected at
  the real places. In degree two localization onto the finite places
  is surjective by Poitou–Tate since the dual global invariants vanish.
  The local maps onto degree two of both targets are surjective by
  local cohomological dimension two and residue field dimension one.
* On \(V\) the Euler characteristic in dimensions of the fibre is zero.
  Both global and dyadic complexes have Euler characteristic
  \(-[F_n:\mathbb Q]\), since the real invariant dimension is one
  and \(V^-\) has dimension one. Each odd local quotient has
  characteristic zero. In particular the dimensions in degrees one
  and two agree.
* Shapiro identifies the quotient by \(\omega_n=(1+t)^{2^n}-1\)
  with the cochains at level \(n\), up to quasi-isomorphism, with
  corestriction as transition. This applies also to the unramified
  subcomplex since the tower is unramified at 431. Taking inverse
  limits computes the compact cohomology, first with finite
  coefficients and then over the powers of two. The finite groups
  satisfy Mittag-Leffler. The coefficient sequences for multiplication
  by \(\omega_n\), or by 2 on integral coefficients, give exact
  sequences of cochains (the quotients admit continuous set sections).
  For the unramified terms use the primitive inertia action above.
  Thus degree three vanishes also in the limit, and
  \[
    H^2(C_\infty(W))/\omega_n=H^2(C_n(W)),\qquad
    H^2(C_\infty(T))/2=H^2(C_\infty(V)).
  \]
  The notation for quotients means quotient by the image of
  multiplication. The limit modules are finitely generated over their
  completed group rings by compact Nakayama, or continuous cohomology
  finiteness.

For these cohomological facts see
[Nekovář, §§4.2.2–4.2.3 and 5.7.1.6–7](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=140)
and [Milne, I.2.3, I.2.8, I.2.13, I.4.10, I.4.15, I.5.1](sources/milne-arithmetic-duality-2006.pdf#page=75).
All the finite modules have order a unit outside \(S\).

## The algebraic degree

Let \(B_n(P)\subset H^1(F_n,V)\) impose unramified conditions at
all odd primes outside \(P\), no condition above \(P\), and zero
projection to \(H^1(F_{n,2},V^-)\). In (9) the odd quotient has
zero \(H^0\) and its degree-one test is precisely unramifiedness.
The dyadic target has invariant dimension one. Thus
\[
  \dim H^2(C_n(V))=\dim H^1(C_n(V))=1+\dim B_n(P).                   \tag{10}
\]

**The quartic calculation.** First take \(P=\varnothing\),
\(F=F_2=\mathbb Q(\pi)\), \(\pi=\zeta_{16}+\zeta_{16}^{-1}\),
\(\pi^4-4\pi^2+2=0\). Put \(L=F(y)\), \(y^3-y-8=0\).
The permutation module on the roots splits as the constants plus
\(V\), so before the dyadic test the classes are the norm kernel
on squareclasses of \(L\) with even valuations outside two. Indeed
restriction to inertia followed by Shapiro on each orbit tests
unramifiedness in the corresponding local extensions, which for
quadratic characters in odd residue characteristic means even
valuation. This includes the ramified prime over 431.

The [exact replay](hecke-slice-profiles/replay/check_rado_values.py)
certifies signature \((4,4)\), class group \(C_4\), and a dyadic
prime giving a generator. Thus after inverting two the class group
vanishes, also for \(F\) on its two-part by extension and norm of
odd degree. The squareclass spaces are therefore the two-unit spaces
modulo squares of dimensions \(4+4+3=11\) and \(4+1=5\).
Norm is split by inclusion, so the kernel has dimension six.

The three dyadic completions of \(L\) identify with \(F_{2,2}\).
Label the coordinate with \(y\equiv13\bmod32\) by \(f\).
It is the formal point, the unique one with
\(x=(3y^2+7y)/8\) of negative valuation. In the even-sum
permutation model the formal line is generated by the vector zero
at \(f\) and one at the other two coordinates. Hence the étale
projection is coordinate \(f\). Project any two-unit \(z\) to the
norm kernel by \(z\mapsto zN_{L/F}z\). Its coordinate at \(f\)
is the product of the other two coordinates modulo squares.

The checker pairs this product for eleven two-unit generators against
\[
       \pi,\quad 1+\pi^j\quad(j=1,3,5,7,8)
\]
by local quadratic Hilbert symbols. The six tests have Hilbert
matrix of binary rank six, the full local squareclass dimension
\([F_{2,2}:\mathbb Q_2]+2\). The resulting six by eleven matrix
has rank five. Thus \(\dim B_2(\varnothing)=6-5=1\).

**Stabilization.** Write \(N_P=H^2(C_\infty(V))\) over
\(\mathbb F_2[[t]]\). The calculation gives
\(\dim N_\varnothing/t^4=2\). Each free summand or elementary
divisor of length at least four would contribute four. Hence
\(N_\varnothing\) has length two. By (10),
\(B_n(\varnothing)\) has dimension one for every \(n\ge2\).
Restriction from \(F_2\) is injective by the absence of residual
invariants, and preserves these local conditions. It is therefore
onto.

**Adding the primes.** The old local conditions are self-annihilating
for the Weil pairing. At two they are \(H^1(F_{n,2},V^+)\) inside
the split local module, since the two-torsion is rational there.
At odd primes the unramified subspace is isotropic by residue
field cohomological dimension one and has half the dimension by
local duality and the Euler characteristic. Finite Poitou–Tate
therefore gives exactness at the middle terms of
\[
 0\longrightarrow B_n(\varnothing)\longrightarrow B_n(P)
 \longrightarrow \bigoplus_{v\mid P} H^1(F_{n,v},V)/H^1_{\rm ur}(F_{n,v},V)
 \longrightarrow B_n(\varnothing)^\vee .
\]
The last arrow pairs with the localizations of the old classes.
Indeed the image of global localization in the sum of local
\(H^1\)'s is its own annihilator by duality. Allowing an adjustment
by the old local subspaces leaves exactly the tests from global
classes meeting those subspaces.

For all sufficiently large \(n\) that arrow is zero. Every old
class descends from \(F_2\), and at \(q\in P\) it is unramified.
The local residue degree in the tower eventually doubles at each
step. On \(V\) the Frobenius has order one, two or three. In the
order-three case the unramified quotient is zero, and otherwise
restriction through a residue extension of degree divisible by four
kills the class by the sum of Frobenius powers. At such high levels
there are \(g_q\) primes over \(q\). The quotient at each has
dimension \(b_q\), since a sufficiently high two-power of Frobenius
is identity in the first two cases and still of order three in the
last. By (10), \(\dim N_P/t^{2^n}=d(P)\) for all large \(n\), so
\(N_P\) has length \(d(P)\).

Finally \(H^1(C_\infty(V))\) has no \(t\)-torsion by vanishing of
\(H^0(C_0(V))\). Its quotients modulo \(t^{2^n}\) inject into
\(H^1(C_n(V))\), of bounded dimension. It is thus zero. Reduction
modulo two now shows
\[
 M=H^2(C_\infty(T))\quad\text{is free of rank }d(P)
                         \text{ over }\mathbb Z_2 .                 \tag{11}
\]
Indeed \(M[2]=0\), and \(M/2=N_P\) is finite, so lifts of a
basis generate over \(\mathbb Z_2\) by compactness. In particular
there is no finite submodule to distort specialization.

## Comparison with the ordinary Selmer group

The comparison preserves **every height-one length**, including at
\((2)\). The finite errors disappear there but can affect specialization
at \(t=0\). We keep them for the separate calculation of \(M/tM\).

Write \(X_n=\operatorname{Sel}_{2^\infty}(E/F_n)^\vee\) and
\(X=\varprojlim X_n\), with transition dual to restriction.
Thus \(X\) is the dual of the classical group over \(F_\infty\).
Indeed discrete cohomology commutes with the direct limit over these
fields. Outside \(S\) the finite-layer unramified classes for \(A\)
vanish locally, since Frobenius minus one is surjective on \(A\)
at good odd primes (its kernel is finite). A descended global
class has only finitely many possible ramified places. At odd
places outside \(S\) unramifiedness descends because inertia is
unchanged. At \(S_f\) there are
eventually finitely many fixed branches, and local Kummer images
commute with direct limit by descent of points. Real terms vanish.
Thus a class satisfying the local conditions upstairs satisfies them
at some common finite stage.

Let \(G=G_{F_n,S}\), \(k=F_{n,2}\), and put
\[
  J_n=H^1(k,T)/E(k)^{\wedge}_2,\qquad
  Z_n=\ker\left(H^2(G,T)\to\bigoplus_{v\in S_f}H^2(F_{n,v},T)\right).
\]
Here \(E(k)^{\wedge}_2\) is the Kummer image of the two-adic
completion. The local quotient \(J_n\) is free over \(\mathbb Z_2\)
by Kummer. Poitou–Tate gives
\[
 0\to\operatorname{coker}\big(H^1(G,T)\to J_n\big)
           \to X_n\to Z_n\to0.                                      \tag{12}
\]
Indeed take inverse limits in finite duality with the self-dual
Kummer conditions. The quotient at an odd finite place is zero
since the discrete Kummer condition for \(A\) there is zero, so
its compact annihilator is everything. Real cohomology contributes
nothing. Equivalently, quotient the local \(H^1\) terms in
Poitou–Tate by the annihilators of the discrete Kummer conditions,
using [local Tate duality](sources/milne-arithmetic-duality-2006.pdf),
I.3.2 and the multiplication sequence.

For (9), write \(J'_n=H^1(k,T^-)\). The odd quotient at 431 has
zero \(H^1\) on \(T\). Indeed \(H^1(I,T)=T_I(-1)\) there is free
of rank one by primitive tame monodromy and Frobenius acts by the
unramified splitting sign divided by the residue cardinality.
It has no invariants. Degree two of the odd quotient is all of
local degree two. Hence (9) gives
\[
 0\to\operatorname{coker}\big(H^1(G,T)\to J'_n\big)
       \to H^2(C_n(T))\to Z'_n\to0,                                 \tag{13}
\]
where \(Z'_n\) tests degree two only at 431 and on \(T^-\) at two.
Both (12) and (13) use the same global localization.

We give the local indices explicitly. Write \(\ell\) for two-adic
length and put
\(e=\ell H^0(k,A)\), \(m=\ell H^0(k,A^+)\).
Since \(k/\mathbb Q_2\) is totally ramified,
\(\ell H^0(k,A^-)=u\), so \(0\le e-m\le u\).
* \(J'_n\) has torsion of length \(u\). It is the unramified
  subgroup \(T^-/(\alpha-1)T^-\), by the sequence of the lattice
  in its rational line. The image of \(E(k)^{\wedge}_2\) is all
  this torsion. Indeed projection of the Kummer cocycle is the
  Kummer cocycle of the reduction, by reducing division points.
  Reduction is surjective by good reduction. On the finite field
  this Kummer map identifies the completed group with unramified
  cohomology by the connecting isomorphism on \(H^0(A^-)\).
* The cokernel of \(H^1(k,T)\to J'_n\) has length \(u-(e-m)\).
  The cohomology sequence identifies it with the kernel of
  \(H^2(k,T^+)\to H^2(k,T)\). By local duality the source has
  length \(u\), and the image has length \(e-m\), since the
  dual map is \(H^0(k,A)\to H^0(k,A^-)\).
  Thus \(J_n\to J'_n/\mathrm{tors}\) has this same cokernel and
  is injective. Both free ranks equal \([k:\mathbb Q_2]\) by local
  Euler characteristic and the rank of the local points.
* The quotient \(Z'_n/Z_n\) has length
  \[
     e-m+\sum_{v\mid P}\ell H^0(F_{n,v},A).
  \]
  In fact global degree-two localization is onto, and the dyadic
  kernel on \(H^2\) has length \(e-m\). At \(v\mid P\), ramified
  quadratic twisting of good reduction gives \(A^{I_v}=V\).
  These terms are uniformly bounded, with at most \(g_q\) places
  over each \(q\).

**The transition maps.** Denote the left terms of (12) and (13)
by \(L_n,L'_n\). Put \(U_n=(J'_n)_{\rm tors}\) and
\[
  C_n^0=\operatorname{coker}\big(H^1(G,T)\to J'_n/U_n\big).
\]
The injection \(J_n\hookrightarrow J'_n/U_n\) carries the global
image **onto** the global image, since both maps start with the
same localization. Thus
\[
 L_n\hookrightarrow C_n^0,\qquad L'_n\twoheadrightarrow C_n^0,\qquad
 Z_n\hookrightarrow Z'_n .
\]
In order, the cokernel, kernel and cokernel have lengths
\(u-(e-m)\), at most \(u\), and at most \(u+2\sum_{q\in P}g_q\).
The middle error is a quotient of \(U_n\). The bounds are independent
of \(n\) for each fixed twist.

All arrows are equivariant with the compact action and the
contragredient action on duals. For \(F_r/F_n\), use corestriction
on global cohomology and the sum of local corestrictions over each
place below. Localization commutes with these maps by the double
coset formula. Kummer classes go to Kummer classes by the point
norm, projection to \(T^-\) is natural, and torsion maps to torsion.
This gives the maps on the three left terms and on both kernels
in degree two. For (13) use the coefficient projection in Shapiro
for (9), including inertia invariants at the unramified tower
primes over 431. For (12), at finite coefficients one can apply
Poitou–Tate over \(F_n\) to the induced module from \(F_r\) and
its trace to the original module. The dual coefficient map is the
diagonal. Under Shapiro these are corestriction and restriction.
The local pairing is the sum over the places above, by the cup
product projection formula and \(\operatorname{inv}_v\circ
\operatorname{cor}_{w/v}=\operatorname{inv}_w\). Hence on the
Selmer dual the transition is precisely dual restriction, also
after passing over the powers of two. See Nekovář, Lemma 8.1.5
and the Brauer group diagram in §9.2.2, and Milne I.4.10.

**Passage to the limit.** Inverse limits of these short exact
sequences are exact. To lift a compatible element, the product of
its nonempty compact fibres has the finite intersection property
for the closed transition equations, by lifting at the largest
specified index. Moreover, a tower of groups of order at most
\(C\) has limit of order at most \(C\). Any \(C+1\) distinct
compatible sequences would already differ pairwise at one common level.
This order bound is essential. Bounded exponent alone would allow
\(\Lambda/(2)\).

Write \(L,L',C^0,Z,Z'\) for the limits. Thus \(L,L'\) compare
through \(C^0\) up to finite groups, as do \(Z,Z'\). Since \(M\)
is finitely generated over \(\Lambda\), so are \(L',Z'\), hence
\(C^0,L,Z\) and \(X\). The same argument in both directions
shows that \(M\) is finitely generated over \(\mathbb Z_2\) if
and only if \(X\) is. These assertions need no degree bound.
Finite modules have support only at \((2,t)\), so (12) and (13)
give equal ranks over \(\Lambda\) and, in the torsion case, equal
lengths at every height-one prime by additivity. In particular by (11)
\[
 \operatorname{char}_\Lambda(X)=\operatorname{char}_\Lambda(M),
 \qquad \mu_2(E/F_\infty)=0,\qquad \lambda_2(E/F_\infty)=d(P).       \tag{14}
\]
Indeed \(M\) is free of rank \(d(P)\) over \(\mathbb Z_2\).
This uses only the algebraic degree and duality. There is no need
for a map between the two middle terms or an identification of their
finite-layer specializations.

At \(n=0\) the middle groups in (12) and (13) are finite together.
In that case \(H^1(G,T)\) is free of rank one. Its torsion vanishes
by \(H^0(G,A)=0\), its degree-two group is finite by (12) and local
duality, and global Euler characteristic gives the rank. Its map to
the rank-one \(J_0\) has finite cokernel and hence zero kernel.
Consequently the image in \(J'_0\) misses all nonzero torsion.
Subtracting the lengths in (12) from (13) gives
\[
 \begin{split}
 \ell(M/tM)-\ell X_0
    &= u+\big(u-(e-m)\big)+(e-m)+\sum_{q\in P}\ell V^{\mathrm{Fr}_q}\\
    &= 2u+\sum_{q\in P}v_2(c_q(E)).
 \end{split}                                                       \tag{15}
\]
This accounts for both ordinary factors and the full local correction.

## Kato's divisibility and equality

Let \(f_M(t)\) be the characteristic polynomial of \(t\) acting
on the free \(\mathbb Z_2\)-module in (11). It generates the
characteristic ideal, by presentation with \(tI\) minus the action
matrix. It is distinguished of degree \(d(P)\), since \(t\) acts
nilpotently modulo two. In particular \(v_2(f_M(0))=\ell(M/tM)\),
also when the determinant vanishes.

Use [Kato, Theorem 17.4(1)–(2)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=158)
for the weight-two form of \(E\). It is modular by twisting the
form of \(E_0\), and good ordinary at two. The theorem gives
torsion and the characteristic-ideal divisibility at height-one
primes away from two. Part (3) excludes two and is **not** used.
Here are the component and period conventions.
* In §§14.1 and 17.3 take Kato's lattice \(T_2E(-1)\) and \(r=1\).
  Thus the full cyclotomic Selmer dual in his theorem is the
  classical dual twisted by \(+1\). Untwist and take the real
  component after inverting two. This gives \(X[1/2]\), since
  restriction to the quadratic extension from each real layer
  followed by corestriction is multiplication by two and the
  reverse composite is the norm. These maps preserve the local
  point conditions.
* On the analytic side this change evaluates Kato's series at
  \(\kappa\chi^{-1}\) for even \(\chi\), with \(\kappa\) cyclotomic.
  [Theorem 16.2](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=154)
  gives exactly the interpolation above up to a single nonzero
  period scalar, since \(2^k/\tau(\chi)=\tau(\chi^{-1})\) for
  primitive even characters. Choose compatible roots of unity.
  Only the plus period enters, and the differential and Betti
  basis may be chosen rational with both Betti projections nonzero.
  Equivalently the constant is the ratio at any nonzero specialization,
  which exists by (8) and Weierstrass preparation. Bounded series
  agreeing at all finite characters agree identically by the same
  preparation theorem. A fixed scalar disappears in the rational
  divisibility.

By (14), \(f_M\) divides \(\mathcal L_D\) over \(\Lambda[1/2]\).
By (8), \(\mathcal L_D\) is a unit times a distinguished polynomial
of degree \(d(P)\). Its order at the prime \((2)\) is zero, as is
that of \(f_M\). Thus divisibility holds integrally by factoriality,
and the quotient is a unit by equality of the degrees modulo two.
This is the step that recovers the integral information.

Finally (7) and (15) give (6) by cancelling \(2u\), with simultaneous
infinities handled before subtraction. Kummer identifies
\(\operatorname{Sel}_2(E)\) with \(\operatorname{Sel}_{2^\infty}(E)[2]\)
since \(E(\mathbb Q)[2]=0\). This proves the unit criterion.

## Replay and scope

Run from the root with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_values.py
~~~

The new finite inputs are all 432 path checks, the four differences,
the certified class group with dyadic generators and the two Hilbert
ranks \(6,5\). The passage to all twists is the argument above.
The [family criterion](HECKE_RADO_FAMILY.md#an-algebraic-test-for-greenbergs-conjecture)
also gives freeness of \(X\). There is no positive-rank leading-term
claim. The proof and replay are internal.
