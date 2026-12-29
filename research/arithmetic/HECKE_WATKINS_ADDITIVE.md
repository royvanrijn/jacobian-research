# Watkins divisibility with odd additive reduction and quadratic twists

For an elliptic curve \(E/\mathbf Q\) write \(s(E)=\dim_{\mathbf F_2}\operatorname{Sel}_2(E/\mathbf Q)\) and
\(m_E\) for the least degree of a nonconstant rational map
\(X_0(N_E)\to E\). Call \(E\) **semistable up to quadratic twist at 2**
if its restriction to \(\mathbf Q_2\) has a quadratic twist with good or
multiplicative reduction, allowing the trivial twist. Put \(\nu(E)=1\)
for nonsplit multiplicative reduction at 2 with even minimal
discriminant valuation and zero in all other cases.

**Theorem (Odd additive primes and twists).**

With the inputs below, if \(E[2]\) has image \(S_3\) and \(E\) is
semistable up to quadratic twist at 2, then
\[
 v_2(m_E)\ \ge\ s(E)+\omega(N_E)-1-\nu(E).                         \tag{1}
\]
There are no restrictions at odd primes. In particular every quadratic
twist of every semistable elliptic curve over \(\mathbf Q\) satisfies
Watkins's rank divisibility, using the [two-isogeny argument](#rational-two-torsion-at-arbitrary-level) for rational two-torsion.
For a curve with just one additive prime \(p\ge5\), (1) covers the entire
absolutely irreducible case. The [cyclic invariant calculation](HECKE_WATKINS_CYCLIC.md)
gives \(v_2(m_E)\ge s(E)+\ell-1\) for cyclic cubic image with
the same dyadic hypothesis or dyadic defect 3 or 6, without a
class-number restriction.
It strengthens the elementary [class criterion](#cyclic-cubic-image).
For \(S_3\) the [order-three chart and its twists](HECKE_WATKINS_TAME_TWO.md)
give \(v_2(m_E)\ge s(E)+\beta-1\) at dyadic defects 3 and 6.
At dyadic defect 24 with split two-division the
[paired comparison](HECKE_WATKINS_WILD_TWO.md#the-global-bound-at-split-exceptional-two)
gives at least this bound for \(S_3\) and
[the invariant functional](HECKE_WATKINS_WILD_TWO.md#cyclic-cubic-image)
gives \(s(E)+u-1\) for cyclic cubic image, with \(u\) all odd
additive primes. The [quaternionic comparison](HECKE_WATKINS_QUATERNIONIC.md)
gives this last bound also at split defect eight. Together these
results give \(s(E)+\ell-1\) for every cyclic cubic image with
the stated inputs, using the fixed-determinant comparison in
[Appendix A](../../unpublished/watkins/watkins.pdf#page=126).

This is an internal argument. It uses the preprint
[OpenAI, *Fontaine–Mazur modularity at the prime 2*, October 2026](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf)
(FM) and the [semistable proof](HECKE_WATKINS_SEMISTABLE.md) with its
[good-reduction](HECKE_WATKINS_RAMIFIED_TWO.md) and
[ordinary](HECKE_WATKINS_LOCAL_DEFECT.md) inputs. For nonzero rational
two-torsion see [the separate proof below](#rational-two-torsion-at-arbitrary-level),
adapting [Tang, v1, Theorem 1.1](https://hexagonmath.org/pdf/2611.00285v1#page=1).
The manuscript proves the rank assertion using that method without
assuming the theorem. The remaining preprint inputs and both
internal arguments need independent review.
The [strict canonical comparison](HECKE_WATKINS_STRICT.md)
gives a proposed conditional proof for the other wild types
and assembles the rank statement for all curves.

[Allen, Theorem 1.2 and §§2.7, 4.6, 5.8](https://patrick-allen.github.io/research/watkins.pdf#page=2)
allows odd additive primes when \(2\parallel N_E\), there is no rational
two-torsion and every multiplicative valuation is odd. We keep his
unrestricted odd additive places. One such place suffices to balance
the integral presentation even when there is no ramified multiplicative
prime. To handle twists we use Selmer classes of the **target** in this
presentation for the **base**. This avoids charging for every unramified
switch of splitness or for a change at the real place.

## Comparison with unrestricted odd places

Let \(F\) have image \(S_3\), \(4\nmid N_F\), and use its Tate lattice.
Partition the odd bad primes as follows.

* \(U\) consists of all additive primes, \(u=|U|\).
* \(P,Q,R\) are multiplicative, with sizes \(k,t,r\). Write
  \(n_p=v_p(\Delta_F)\). At \(P\) it is odd. At \(A=Q\cup R\)
  it is even, with residual Frobenius a transvection at \(Q\)
  and scalar at \(R\).
* Put \(m_p=v_2(n_p)\) on \(A\). At \(R\), \(a(p)\) is the
  largest depth at which inertia is trivial and Frobenius equals
  \(a_p(F)I\) on torsion of that depth, i.e. on \(F[2^{a(p)}]\).
  The Tate matrix gives \(1\le a(p)\le m_p\).

Let \(C\) be the strict fixed-cyclotomic-determinant global problem
with one chosen Frobenius root per prime of \(A\), the variable signs
at \(P\), the odd real condition, and the dyadic chart specified below.
Allow ramification just at these places and \(U\), imposing **no**
further equation or mark at \(U\). Write \(B\) for its quotient new
at \(A\), allowing both signs. For an augmented finite flat algebra \(D\)
with character \(\lambda\), put \(J=\ker\lambda\),
\(\Phi_D=J/J^2\), \(\eta_D=\lambda(\operatorname{Ann}_D J)\) and
\(e_D=v_2(\eta_D)\).

**Proposition (Full Hecke quotient with odd additive places).**

For \(U\ne\varnothing\), with FM the ring \(C\) is a finite flat parameter cut receiving an
augmentation-preserving surjection from the full local Hecke algebra
at level \(N_F\). The same parameters work after any subset of the
new conditions at \(A\), and
\[
                  v_2(m_F)\ge e_C=e_B+\sum_{p\in A}m_p .              \tag{2}
\]
For \(U=\varnothing\) we only need the corresponding parameter and
length conclusions of the squarefree proofs.

*Proof.* Take \(U\ne\varnothing\). Use the
[marked odd factors and the signed multiplicative chart](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order).
At good 2 use the [two unramified ordinary charts](HECKE_WATKINS_LOCAL_DEFECT.md#the-two-dyadic-charts)
or the [ramified ordinary or supersingular chart](HECKE_WATKINS_RAMIFIED_TWO.md#the-local-problems).
All use the actual residual module and framing. Each dyadic ring is
flat Cohen–Macaulay of relative dimension four. An ordinary mark is
the unramified unit root, a multiplicative mark is the unramified
sign, and supersingular points have the integral crystalline trace.
We do not first lower to a minimal tame level.

### The equation count

Let \(T=\{2,\infty\}\cup P\cup A,\ S=T\cup U,\ L=\operatorname{ad}^0 F[2]\).
Use one global frame. With the **entire** local equations at \(T\)
already imposed the product has relative dimension
\(4+2+3(k+t+r)=3|T|\). Set
\(g=\dim\ker(Z^1(G_{\mathbf Q,S},L)\to\bigoplus_T Z^1(G_v,L))\).
Use \(g\) relative variables by complete Nakayama. The marks are part of
the local data, so a change of a mark is never invisible here.

In a small pushout of the relation space, the two successive obstructions
are the global multiplication defect in the kernel of restriction on
\(H^2\) to \(T\), then a matching discrepancy in the cokernel on \(Z^1\)
to \(T\). The [integral pushout proof](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison)
applies with the signs already imposed. Set-theoretic lifts have fixed
determinant, prescribed local lifts are representations, and a compatible
lift would kill the tested relation since no relative variable has a
linear relation. This counts equations over singular local rings too.

Restriction on \(H^2\) to \(T\) is **surjective**. In the Poitou–Tate
last map the summand at any one place of \(U\) surjects onto the dual
of the global invariants of \(L^\vee(1)\), by duality and injectivity
of restriction in degree zero. It can therefore cancel the sum of any
prescribed local invariants at \(T\). Use the same truncated Euler
characteristics as in the [variable-sign calculation](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/balanced-signs.tex)
(Milne, *Arithmetic Duality Theorems*, I.2.8, I.4.10, I.5.1).
With \(\chi_*=h^0-h^1+h^2\), the global value \(h^0_\infty-3\)
is the sum over \(T\) since the deleted odd terms are zero.
Using \(\dim Z^1=3-h^0+h^1\) gives
\[
 \dim\ker H^2+\dim\operatorname{coker} Z^1
       =g+3(|T|-1)+\chi_{\rm glob}-\sum_T\chi_v=g+3(|T|-1).
\]
Removing the frame costs three by absolute irreducibility. Hence at
most \(g+3|T|\) equations suffice, including when \(k=0\).

### Integral trace identities

**Lemma (Integral trace identities).**
Over a number field with a finite allowed set containing two
and infinity, let \(O\) be the integers in a finite extension
of \(\mathbf Q_2\). For any semisimple residual representation
of dimension two over its residue field the pseudo-ring with
fixed or variable determinant is Noetherian, with finite
Cayley–Hamilton algebra. After local base change admitting
split spectral idempotents and a unit pairing between opposite
corners, with a unit trace, this algebra is the matrix algebra
with its trace and determinant.

*Proof.* Restriction can make the closed residue scalar. We therefore
start with identities valid even when all traces vanish.
Compare Chenevier [Lemma 1.9 and Theorem 2.22](https://arxiv.org/pdf/0809.0415v2#page=11).
For \(G=G_{L,S_L}\) and a finite local \(O\)-algebra \(D\),
a continuous two-dimensional determinant amounts to a continuous
character \(\chi\) and a continuous cyclic trace \(T\) with
\[
 T(1)=2,\qquad T(g)T(h)=T(gh)+\chi(h)T(gh^{-1}).
\]
Indeed the quadratic law on \(\sum t_g g\) has square
coefficients \(\chi(g)\) and cross coefficients
\(f(g,h)=\chi(h)T(gh^{-1})\) by factoring out \(h\).
Multiplicativity forces the identities by comparing
coefficients. Conversely \(f\) is symmetric and scales by
\(\chi\) under common left or right translation. The only
remaining coefficients of multiplicativity say
\[
 f(ag,bh)+f(ah,bg)=f(a,b)f(g,h),
\]
the trace identity at \(b^{-1}a,gh^{-1}\) multiplied by
\(\chi(bh)\).

The linear trace descends by cyclicity and this identity to
the quotient by the closed ideal
\[
 E=D[[G]]/(g+\chi(g)g^{-1}-T(g):g\in G).
\]
Here \(g^*=\chi(g)g^{-1}\) gives an anti-involution,
\(a+a^*=T(a)\) and \(aa^*\) equals the quadratic law on
any finite sum by expansion.

Start with the semisimple residual kernel \(U_0=\ker\bar\rho\) and let \(U_{i+1}\) be the
closed subgroup generated by squares in \(U_i\). Each quotient
\(U_i/U_{i+1}\) is elementary abelian and finite by Kummer
theory (finite class group and finitely generated \(S\)-units
in the field of \(U_i\)). For \(g\in U_0\) the trace reduces
to zero, so \(g^2=1\) modulo \(\mathfrak m_D E\).
Representatives of \(G/U_1\) span \(E\) modulo \(\mathfrak m_D\)
by density, hence over \(D\) by nilpotence.

For fixed residue form the pseudo-ring \(R\) by imposing
the identities on finite quotients and taking the inverse
limit over these and all maximal ideal truncations, with
surjective transitions. Over dual numbers \(U_1\) maps
into \(1+\mathfrak m_D E\), of exponent at most two,
and \(\chi(U_1)=1\). Hence \(T,\chi\) factor through
\(G/U_2\). Differences from fixed lifts
for representatives of \(G/U_2\) span every relative
cotangent space, so generate each truncation over
\(O\) by Nakayama and the limit by compactness. Thus \(R\)
is Noetherian and the same representatives span \(E\) over
\(R\) by passage to the limit. Fixing \(\chi\) takes a quotient.
For framed matrices use the actual residual kernel instead.
Tangent matrices already factor through \(G/U_1\). The same
proof works locally by local Kummer theory.

After scalar extension to a local ring where some trace is
a unit, scalars inject into \(E\) by the linear trace.
Whenever an element has split characteristic polynomial
with unit root difference, its spectral idempotents \(p,q\)
are exchanged by \(*\) and both have trace one. Thus \(b+b^*=T(b)\) gives
\(b=T(b)p\) on \(pEp\), and similarly on \(qEq\).
If opposite corners pair to a unit, rescale one pair to
get matrix units by cyclicity. They span since the diagonal
corners are lines. In this basis \(T\) is ordinary trace,
\(*\) is adjugation and \(gg^*=\chi(g)\) recovers determinant. \(\square\)

### Trace charts in characteristic two

**Lemma (Trace charts in characteristic two).**

Over a number field with a finite allowed set containing two
and infinity, take a finite residue field containing \(\mathbf F_4\)
and a semisimple residual representation of image
\(S_3\) or \(C_3\) in the binary plane. In characteristic two
at determinant one the framed trace chart with \(m\) invariant
lines at specified subgroups is of finite type over the complete
trace ring. On a domain quotient of its completion at a residual
point, if the generic representation is absolutely irreducible,
passing to the closed trace image loses at most \(3+m\)
dimensions.

*Proof.* Let \(G=G_{L,S_L}\) over the number field \(L\). Here is a direct proof
of the required cases of [FM, Proposition 3.1 and Lemma 3.2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=10). Apply [the integral calculation](#integral-trace-identities).
Return to characteristic two, \(\chi=1\), and
\(k\supset\mathbf F_4\). A lift of a three-cycle has unit trace
and splits by Hensel. Over any trace curve field, if opposite
corners pair to zero the diagonal entries give two characters.
Otherwise we have the full matrix algebra. Either way the
realization is continuous by finiteness of \(E\) over \(R\),
and compactness gives a stable lattice.

Take the scheme \(Y\) of framed representations
of this algebra with the prescribed trace and determinant
and an invariant line at each mark. It has finite type over
\(R\). Assign matrices to finitely many generators and impose
the algebra and line equations. Completion at a residual point
gives exactly the continuous framed problem with these lines.
Indeed on Artin rings the algebra action is continuous by
finiteness and every such representation factors through the
algebra by Cayley--Hamilton.

Count directly in the completed chart. Let \(C\)
be the chosen domain quotient, \(L'\) its fraction field and
\(K'\) the fraction field of the trace image \(R'\subset C\).
We claim
\[
                   [L':(L')^2]\le 2^{3+m}[K':(K')^2].
\]
The group matrices and marked slopes generate \(C\)
topologically over its finite residue field, since they give
the traces too.
A finite subset suffices by Nakayama. Grouping power series
over squares, these elements generate \(L'\) over \((L')^2\).
Two slopes specify the eigenlines of \(z\). Normalize a vector
on each by a unit coordinate. In this basis write the entries
as \(a_g,b_g,c_g,d_g\) in row order. The traces of \(g,zg\)
give both diagonal entries in \(K'\). Now
\(b_g c_j=a_{gj}-a_g a_j\in K'\), and neither list vanishes
by irreducibility. Thus one nonzero \(b_g\) recovers both
lists. Together with the slopes this gives at most \(3+m\)
generators over \((L')^2 K'\), proving the claim.
By finite power series normalization the degrees over squares
are \(2^{\dim C}\) and \(2^{\dim R'}\), as the tower formula cancels
the same extension degree before and after squaring. This
gives \(\dim R'\ge\dim C-3-m\). \(\square\)

### One field for the whole locus

**Lemma (Simultaneous control of odd inertia).**
For finitely many of the integral pseudo-families over a totally
real solvable field, a common totally real solvable Galois
extension split at two makes inertia unipotent at all allowed
odd places on the reduced families. It can contain prescribed
finite local extensions there, in particular those killing
any specified finite local images and making the residue
sizes one modulo four.

*Proof.* Here is the part of [FM Lemma 3.9](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=17) we use. At each allowed
odd place pass to a finite local extension killing the
image in \(E/\mathfrak m_R E\) and the residual determinant
for each family. Both congruence kernels are pro-two, so
the trace and determinant see only pro-two tame inertia.
Frobenius conjugates its generator to its \(q\)-th power,
for residue size \(q\). Thus at every field point this
power permutes the two characteristic roots, by the trace
recurrence on powers. Both have order
dividing \(q^2-1\), so a tame extension of that ramification
index leaves unipotent inertia. Equivalently all inertia
polynomials are \((X-1)^2\) on the reduced family, first
on powers of the generator and then by continuity.

Realize the local requirements inside a totally real solvable
extension split at two. Local Galois groups of finite extensions
are solvable by the wild, tame and residue filtration, so
work up a tower of cyclic prime-degree steps. To prescribe
local characters to \(\mathbf Z/p\), including zero at two and
infinity, restrict them to every place above them after
adjoining \(\mu_p\). Kummer theory [Milne, Appendix A](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=235)
and weak approximation [Milne, Theorem 7.20](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=116) give
one character there since local \(p\)-th powers are open.
Average its conjugates as additive characters. This preserves
the restrictions and descends by inflation--restriction
since the cyclotomic step has degree prime to \(p\).
Local restriction is injective for the same reason.
Composita and Galois closure preserve the required splitting
and solvability. \(\square\)

### Transfer at a supported curve

**Lemma (Transfer at a supported curve).**

In the trivial-centre setting let a characteristic-two curve in
the completed support have non-virtually-solvable generic image
and finite images at the allowed odd places. After the preceding
extension for both the source and the supplying Hecke family,
the curve is supported at Iwahori level at those places and
hyperspecial level elsewhere away from two. We can include any
prescribed totally real solvable extension split at two and take
the new field Galois over the rationals.

*Proof.* Use the [definite forms and interpolation](HECKE_WATKINS_TAME_TWO.md#from-classical-vectors-to-the-integral-action)
and [§11.4, (Gram)](../../unpublished/watkins/main.tex). Choose
four elements of the new Galois subgroup whose matrices span at
the generic point by absolute irreducibility. The determinant
of the matrix of traces of their pairwise products is nonzero
there by the perfect trace pairing. Every classical test
where it is nonzero remains absolutely irreducible on restriction.
Apply [BLGGT, Lemma 2.2.2](https://arxiv.org/pdf/1010.2561v4#page=35)
to those tests with alternating pairing and inverse cyclotomic
multiplier. The odd local comparison in Theorem 2.1.1(2) retains
monodromy. Unipotent inertia gives the asserted Iwahori level
also for Steinberg. Transfer back by
[Badulescu–Renard, Theorem 18.1(a)](https://arxiv.org/pdf/0905.4143v1#page=44).
Each equation of this new support pulls back to an element
annihilated by the determinant, by density. Cancel only on
the given curve. This supplies the part of FM Lemma 4.6 at
issue here. \(\square\)

### Completion at the trace curve

**Lemma (Completion at the trace curve).**
For an absolutely irreducible global curve representation
over a characteristic-two Laurent series field, graph completion
represents continuous deformations over finite-length coefficient
algebras, with the original dimension on each component through
the curve. This holds for global determinants and local framed
representations, compatibly with restriction. On the global
ring \(s>0\) independent frames add \(4s-1\) smooth parameters.

*Proof.* Use one stable lattice of the curve representation \(\rho\)
and its restrictions, retaining the actual residual matrices
for local frames. Allow a finite curve extension and enlarge
\(O\) to contain \(i\), \(i^2=-1\), and the needed residue
coefficients. Write \(\pi\) for its uniformizer and \(k[[z]]\)
for the normalized curve with field \(K=k((z))\). We verify
the case of [FM Lemma 3.4](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=13) needed here.

Carry the same variable \(z\) through every ring, even if
the local restriction is constant. For \(R=O[[X_1,\ldots,X_r]]/J\)
lift the coordinate values to \(a(z)\in zO[[z]]^r\).
Translation \(Y=X-a(z)\) gives at the graph prime
\(\mathfrak p=\ker(R[[z]]\to k[[z]])\)
\[
 \widehat{R[[z]]_{\mathfrak p}}
   =\mathcal L[[Y]]/J(a(z)+Y),\qquad
 \mathcal L=\widehat{O[[z]]_{(\pi)}}.                       \tag{G}
\]
Indeed reduce modulo powers of \((\pi,Y)\), using
\(\mathcal L/\pi^j=(O/\pi^j)((z))\).
The map from the original localization is faithfully flat,
being flat and local. An original component of dimension \(e\)
through the curve retains dimension \(e\) by catenarity.
Adjoining \(z\) adds one, the graph quotient has
dimension one and completion preserves dimension.

Take a finite-length local Artin \(\mathcal L\)-algebra
\(C\) with residue \(K\), in the Laurent series topology.
A local \(\mathcal L\)-map in (G) inducing the identity on \(K\)
substitutes nilpotent increments into
the original series. This is continuous since only finitely
many increment degrees survive and \(a(0)=0\).

Conversely the entries or trace and determinant of a continuous
lift form a compact set with residues in \(k[[z]]\).
Write \(B\) for the image of \(O[[z]]\) in \(C\).
Subtracting lifts in the compact ring \(B\) leaves bounded
differences in \(\mathfrak n=\mathfrak m_C\). They lie in
a finite \(B\)-module \(W\subset\mathfrak n\) by clearing
a common power of \(z\) in finite Laurent coordinates.
If \(\mathfrak n^j=0\), the order
\(B+W+\cdots+W^{j-1}\) is finite over \(B\), local with
quotient \(k[[z]]\) by its nilradical. Its compact topology
is the induced topology and is maximal-ideal-adic since
the quotient by \(z\) is Artinian. Thus the original universal
property applies. Extending by \(z\) gives the inverse map
in (G), independently of the order since two orders admit
a common enlargement.

Now the global trace and determinant classify lifts up to
strict conjugacy. Indeed \(\rho\) spans \(M_2(K)\) by
absolute irreducibility. In \(E\otimes_R C\) lift a linear
combination giving \(\operatorname{diag}(1,0)\).
Its trace is a unit and its polynomial splits by Hensel.
Project lifts of the two off-diagonal matrix units into
opposite corners. Their product has unit trace. Thus the
matrix units of
[the integral calculation](#integral-trace-identities) apply, even for scalar closed residue. These choices
can be made compatibly at all depths by lifting the initial
coefficients in \(\mathcal L\). The resulting matrices are
continuous by finiteness of \(E\) and (G). Every realization
factors through this algebra by Cayley–Hamilton over a
common order. In it lift the first basis vector in the first
summand and apply the lower matrix unit for the second.
This gives strict conjugacy and a scalar centralizer.
The correspondence respects restriction, determinant
equations and twists.
Adding \(s\) independent frames contributes \(4s-1\) smooth
variables by normalizing one diagonal entry of the first
frame against the common scalar.

At an odd place where the curve is trivial, a lift over
\(C\) lands in \(1+M_2(\mathfrak n)\), of bounded two-power
exponent by its nilpotent filtration. Thus only tame
pro-two inertia remains. Conversely two lifts of the identity
satisfying the tame relation give a continuous representation
since both generators have finite two-power order. \(\square\)

### Choosing the auxiliary primes

**Lemma (Auxiliary primes by trace evaluation).**
Let \(F\) be totally real of degree \(d\), split completely
at two, and \(S\) finite containing the real and dyadic places.
Let \(K=k((z))\) for \(k\) finite of characteristic two and
\(\rho:G_{F,S}\to\mathrm{GL}_2(K)\) continuous with
non-virtually-solvable image. For each sufficiently large fixed
\(h\) and each \(n\ge1\) choose a set \(Q\) of \(h\) primes
outside \(S\) with norms one modulo \(2^{n+1}\) and regular
semisimple Frobenius so that the following hold.

* The classes in \(H^1(G_{F,S},\operatorname{ad}\rho)\) vanishing
  at \(Q\) are exactly the scalar characters spanned by the
  quadratic classes of \(-1\) and \(2\). The framed relative
  tangent count with full adjoint and fixed matrices at \(S\)
  is \(2h+1\).
* There is a quotient \((\mathbf Z/2^n)^{h-2d+2}\) of
  \(G_{F,S\cup Q}\) trivial at the real and dyadic places
  and unramified outside \(Q\).

*Proof.* We adapt [FM Lemmas 5.2–3](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=33).
The trace test avoids any choice of eigenvalues. We use only
distinctness, including for (Edge) below.

**Counting by finite duality.**
Use \(M=\operatorname{End}_K(K^2)\) with conjugation by
\(\rho\), since the determinant may vary. In
\(H^1(G_{F,S\cup Q},M)\) let \(X,Y\) be the kernels of
localization at \(S,Q\), respectively. We claim
\[
  \dim X-\dim Y=\tfrac12\left(\sum_Q h^1_v-\sum_S h^1_v\right),
       \qquad h^j_v=\dim_K H^j(F_v,M).                     \tag{Bal}
\]
Indeed take the endomorphism lattice \(T\) of a stable
\(k[[z]]\)-lattice. On \(T/z^aT\) use the matrix trace
pairing followed by extraction of the coefficient of
\(z^{a-1}\) and the field trace to \(\mathbf F_2=\mu_2\).
This is perfect. By Poitou–Tate
[Milne, Arithmetic Duality Theorems, I.2.3 and I.4.10](https://www.jmilne.org/math/Books/ADTnot.pdf#page=65) the localization image is
its own annihilator. Its projection to the \(Q\)-summand
has annihilator its intersection with that summand.
Subtracting the two projection dimensions gives (Bal)
at finite level.

Divide the \(k\)-dimensions by \(a\) and pass to the limit.
Indeed continuous cochains for \(T\) are inverse limits,
and cohomology commutes with the limit by finite-level
finiteness. It is finite over \(k[[z]]\) by compact Nakayama,
since reduction modulo \(z\) injects into cohomology modulo
\(z\). Inverting \(z\) gives the cohomology of \(M\) by
compactness of the cochain domains. Modulo \(z^a\) the
cokernel of the same injection is bounded by the torsion
in the next degree. Thus localization kernels also give
the asserted limits by elementary divisors. This proves
(Bal) and finiteness, including for \(Q\) empty.

**Two undetected characters.**
Put
\[
 F_\infty=F(\mu_{2^\infty},2^{1/2^\infty}),\qquad
 U=\ker(G_{F,S}\to\operatorname{Gal}(F_\infty/F)).
\]
The tower over \(\mathbf Q\) is solvable and pro-two, unramified
away from two. Its quadratic subfields are exactly those
given by \(-1,2,-2\). None splits at two, so the tower is
disjoint from \(F\), since any nontrivial intersection
would contain a quadratic field.

For \(\sigma\in U\) with \(\operatorname{tr}\rho(\sigma)\ne0\)
test classes in \(H^1(G_{F,S},M)\) by
\[
           c\longmapsto\operatorname{tr}\dot\rho(\sigma),
              \qquad \dot\rho(g)=c(g)\rho(g).
\]
These tests kill coboundaries by cyclicity of trace. Such \(\sigma\) are dense in
\(U\). Indeed every open subgroup of \(U\) acts absolutely
irreducibly, since otherwise an open subgroup of \(G_{F,S}\)
would have solvable image by the solvable tower quotient.
The subgroup matrices span \(M\) by Burnside, hence so do those in
every coset.

If all tests vanish, take the \(K\)-span of
\(\rho(g)+e\dot\rho(g)\) for \(g\in U\), where \(e^2=0\).
It is an algebra projecting onto \(M\), with trace in \(K\)
by continuity. The projection has zero kernel since \(eA\) in the kernel
forces \(\operatorname{tr}(AB)=0\) for every \(B\).
Thus the span is the graph of a derivation \(D\).
It is inner. Indeed give \(B\) the columns \(D(E_{j1})e_1\).
Differentiating \(AE_{j1}=\sum_i A_{ij}E_{i1}\) gives
\(D(A)=BA-AB\). Thus \(c\) restricts to a coboundary on \(U\).
By inflation–restriction, since \(M^U=K\), the common kernel
consists exactly of the two scalar tower directions.

Choose a basis of the span of the tests and pad the list
to a fixed size \(h>2d-2\). By Chebotarev
[Milne, Class Field Theory, V.3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173) choose distinct primes outside \(S\)
with Frobenii close enough to preserve rank and nonzero
trace, splitting in \(F(\mu_{2^{n+1}},2^{1/2^n})\).
These open conditions use only finite quotients and the
tests are conjugacy invariant. Now \(Y\) has dimension
exactly two. Indeed its classes descend to \(G_{F,S}\)
since inertia acts trivially at \(Q\), and vanish on the new
Frobenius tests. Conversely the two tower
characters vanish locally at \(Q\).

**The generator count.**
By local duality and the Euler formula
[Milne, I.2.3 and I.2.8](https://www.jmilne.org/math/Books/ADTnot.pdf#page=39), \(h^1_v-2h^0_v\) is four at
two and zero at odd places. At a real place it is minus
four by the involution complex in characteristic two,
with ordinary \(h^0_v\). At \(Q\) nonzero trace gives
distinct eigenvalues, so \(h^0_v=2\). Thus (Bal) gives
\[
     \dim X+\sum_S h^0_v-1=2h+1 .                           \tag{Gen}
\]

**The same primes supply the twists.**
There is a Galois quotient
\[
           A_n=(\mathbf Z/2^n)^b,\qquad b=h-2d+2 ,
\]
split at real and dyadic places and unramified outside \(Q\).
Indeed take the ordinary ray class group of modulus the
product of \(Q\) and kill the dyadic prime classes
[Milne, V.1.7, V.5.3 and V.5.5](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=188). The map from the
product of the residue unit groups has kernel the image of
\(O_F[1/2]^\times\), of free rank \(2d-1\)
[Milne, Algebraic Number Theory, Theorem 5.11](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=92). The element \(2\) is primitive
by its valuations. Both \(2\) and \(-1\) die in the cyclic
residue quotients of order \(2^n\) by our splitting
conditions. Thus only \(2d-2\) generators impose relations.
Elementary divisors give the claimed quotient first of the
image of the residue units, hence of the whole group.
Indeed a subgroup with this quotient forces at least \(b\)
cyclic factors of order divisible by \(2^n\). \(\square\)

**Compatible presentations.**
Use [graph completion](#completion-at-the-trace-curve) at a curve as above with
independent \(S\)-frames. Work with the two tame models
\(\eta=i,1\) of (6), allowing determinant variation away
from the fixed real and dyadic places and bad inertia.
In the tangent space relative to the framed local rings
at \(S\), each class of \(X\) admits local trivializations.
Their choices form a torsor for \(\bigoplus_S H^0(F_v,M)\)
modulo a common scalar. Thus (Gen) is the relative tangent
dimension for both models.

For each type write \(R_{\eta,n}\twoheadrightarrow R_\eta\)
for passage to the old variable-determinant level. Fix
representatives for a basis of the relative cotangent
space of \(R_\eta\). At every depth lift them and complete
to a basis using elements in the actual kernel. This is
possible because the squares of the maximal ideals and
the local base ideals map onto their counterparts.
The cotangent spaces agree for the two types since they
are computed modulo \(\pi\). Make the choices first in that
common diagram. After arbitrary lifting to each type, the
image in the old ring can be adjusted to its prescribed
value by subtracting \(\pi\) times a lift of the discrepancy
divided by \(\pi\). Any such division suffices. This also works
for prescribed value zero. Complete Nakayama gives the maps
in (13) with identical reductions and fixed old composites,
without a torsion-freeness assumption.

### The real and dyadic base

**Lemma (The enhanced base).**
Over the even-degree field of degree \(d\) split at two as in the
propagation argument, the completed product of the framed real
and dyadic rings of fixed inverse cyclotomic determinant, enhanced
as in [the completion lemma](#completion-at-the-trace-curve), is a flat domain of
dimension \(1+8d\).

*Proof.* Here is the part of FM Proposition 3.10 that we need.
First form the product of the real and dyadic factors
over \(O\), before completing at the curve. Each real factor
has trace zero and determinant \(-1\), equivalent to the
involution equation with that determinant. At scalar residue
its equation is \(a^2+2a+bc=0\). Its special fibre is a
normal surface by the isolated singularity criterion. At
nonscalar residue one off-diagonal entry is a unit and the
chart is smooth of relative dimension two.

For each dyadic factor use
[Böckle–Iyengar–Paškūnas, Theorems 1.1 and 1.5](https://arxiv.org/pdf/2110.01638v2#page=3) over \(\mathbf Q_2\), with the
actual residual matrices and determinant \(\varepsilon^{-1}\).
This gives a flat complete intersection with normal special
fibre of dimension \(8-2=6\), subtracting the character
dimension. No irreducibility of the residue is required.

The combined equations are regular modulo \(\pi\), since
the variables are disjoint and completed tensor over the
residue field is exact here. Indeed each complete factor
is a product of copies of the field as a topological vector
space. Permuting \(\pi\) past the equations gives flatness.
The special fibre is normal by [Tabaâ, Theorem 3.3](https://arxiv.org/pdf/2002.02727v2#page=4).
We work over a perfect field and the products are Noetherian
local by the power series presentations with common residue
field. Normality of the special fibre persists on adjoining
\(z\), localizing and completing by excellence. Thus the
enhanced base \(A_{\rm rd}\) is a domain by taking leading
\(\pi\)-adic terms. Its dimension is \(1+8d\) by (G). \(\square\)

### The raw tame ring

At a bad odd place in [FM (6)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=18) the two matrices
reduce to the identity, the residue size \(q\) is one modulo four,
and the Frobenius determinant is free. We work at trace zero
on inertia, before passage to any reduced or flat quotient.
Compare [Shotton, Proposition 0.9](https://www.maths.dur.ac.uk/users/jack.g.shotton/papers/2-adic.pdf#page=5)
for the corresponding component in the special fibre.
His equations use \(2A-\mu\), which here is \(2(i+x)\).
Dividing by the unit \(i+x\) leaves the first entry \(2\)
of the matrix in (Min).

**Lemma (The raw tame ring).**
Start with a complete Noetherian local domain \(D\) of
mixed characteristic \((0,2)\) containing \(i\). One bad
place adds four dimensions and preserves integrality.

*Proof.* In the raw equations of FM (6) put
\[
  \tau=\begin{pmatrix}i+x&v\\w&-i-x\end{pmatrix},\qquad
  \phi=\begin{pmatrix}1+a+(i+x)t&b\\c&1+a\end{pmatrix}.
\]
These are formal coordinates since \(i+x\) is a unit.
We have \(\tau^2=-1\), so \(\tau^q=\tau\) for \(q\equiv1\bmod4\).
The determinant and commutation equations are exactly
\[
 x(x+2i)+vw=0,\qquad
 \text{all minors of order two of }
       \begin{pmatrix}2&v&w\\ t&b&c\end{pmatrix}
       \text{ vanish}.                                      \tag{Min}
\]

First omit \(x\). The minor ideal is the kernel of
\((t,b,c)\mapsto(2r,vr,wr)\) over \(D[[a,v,w]]\).
Work homogeneously in the three variables. In positive
degree reduce modulo \(2\) and set \(t=0\). The remaining
relation on \(v,w\) is generated by \(vc-wb\). Indeed
reducing modulo \(v\) makes the coefficient of the pure
power of \(c\) divisible by \(v\). Trade \(vc\) for \(wb\),
factor out \(b\) and induct, cancelling the nonzerodivisor
\(v\). Lift and subtract that relation. The terms free of
\(t\) are now divisible by \(2\). Trade \(2b,2c\) for
\(vt,wt\), factor out \(t\) and induct, cancelling \(2\).
The homogeneous expressions sum in the completed ring.
The same proof with just \(2,v\) shows \((2b-vt)\) prime.
Thus the minor ideal has height two, strictly between this
prime and \((t,b,c)\) of height three.

Adjoining \(x\) by the monic equation is finite free of
rank two, so the injection persists. Its target is still
a domain. In fact set
\[
        x=y\ell,\qquad v=y,\qquad w=-\ell(y\ell+2i).
\]
Replacing every \(vw\) by \(-x(x+2i)\) converges since
order does not decrease. Terms involving \(v^j\) or
\(w^j\) for \(j>0\) now have exponent difference \(j\)
or \(-j\) in \(y,\ell\). Each coefficient series in \(x\)
is therefore recovered separately, since \(y\ell+2i\)
is nonzero. This gives an embedding into \(D[[a,r,y,\ell]]\).
The dimension assertion follows by catenarity. \(\square\)

This proves the assertion about the type \(i\) product in
[FM Proposition 3.10(1)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=19) given its real and
dyadic base. At each step the preceding domain can have
nonreduced quotient modulo two. In the proof it suffices
that \(v,w\) are new variables over that quotient.
The final reduction can itself have nilpotents. For example
at one place on inverting \(t\) modulo the uniformizer
the minor equations set \(v=w=0\) and leave \(x^2=0\).

### Diamond operators at auxiliary level

**Lemma (Diamond operators at auxiliary level).**
Work over the even-degree totally real solvable field of
the next proposition, split at two, after the base changes
there. Use our residue, inverse cyclotomic determinant and
trivial centre. At a characteristic-two curve with absolutely
irreducible generic representation, take the [graph completion](#completion-at-the-trace-curve) and independent frames
at the old places. Use \(O\) containing \(i\), with uniformizer
\(\pi\), and \(\mathcal L=\widehat{O[[z]]_{(\pi)}}\).
At bad odd places the curve is trivial and the norm is one
modulo four. Use \(h\) auxiliary places of norms one modulo
\(2^n\) with distinct Frobenius eigenvalues on the curve.
Write \(R_{i,n}^f\) for the corresponding fixed-determinant
ring, \(R_0\) for the old special fibre with unipotent bad
inertia, and \(H\) for a common source with fixed composite
to \(R_0\) as in (13) of FM.

Let \(N_n\) be the fixed-determinant block module of type
\(i\) at auxiliary ratio level as in FM §5.2.
We prove the assertions of [FM Lemma 4.5(1)–(2)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=30) needed
here. Put \(\Delta=(\mathbf Z/2^n)^h\) with generators \(U_j=1+V_j\).
Then \(N_n\) is finite over \(R_{i,n}^f\), flat over
\(\mathcal L[\Delta]\), and
\[
  U_j^2-T(\tau_j)U_j+1=0,\qquad
  N_n/(\pi,V_1,\ldots,V_h)N_n=C .                         \tag{Aux}
\]
Here \(T\) is the untwisted trace and \(\tau_j\) corresponds
to \(U_j\) by local reciprocity. The module \(C\) consists of
\(2^h\) copies of the old type \(1\) residue module, with its
original \(R_0\)-action. This last assertion fixes the action
of \(H\) independently of the auxiliary primes.

*Proof.* **The integral lattice.**
At an auxiliary place let \(I_v\subset K_v=\mathrm{GL}_2(O_v)\)
be upper Iwahori. Use the kernel of the diagonal ratio
\(a/d\) modulo \(\lambda\) projected to the quotient of
order \(2^n\), with \(\lambda\) a uniformizer. At each bad odd place prescribe
the character of this ratio taking a tame generator to \(i\).

In the [definite function model](HECKE_WATKINS_TAME_TWO.md#from-classical-vectors-to-the-integral-action) shrink
the compact subgroup at two until projective stabilizers
vanish at the coarser Iwahori levels. There are only finitely
many to remove and a rational element scalar at two is central.
Thus above each compact orbit the finer level gives a free
\(\Delta\)-orbit of copies, since the ratios kill scalars.
The same description with the bad characters trivializes
their transformation law on each copy. In particular reduction
identifies types \(i\) and \(1\) modulo \(\pi\).
The compact dual is a product of copies of \(O[\Delta]\),
hence flat by the finite ideal test, and augmentation gives
exactly the Iwahori dual.

These assertions pass to the residual summand and through
the [exact block functor](HECKE_WATKINS_TAME_TWO.md#from-classical-vectors-to-the-integral-action) of (Prod), applied to finite
presentations of the ideals. For (Act) and (Prod) at type
\(i\) first take the kernel level and extend coefficients.
On compact duals imposing the character is a quotient by
the transformation relations, by the same orbit description.
This needs no character idempotent. All comparisons commute
with the Hecke operators away from the specified levels,
hence with the interpolated traces by Chebotarev.

**What a ratio detects.**
Use the dense regular cuspidal packets of (Eight). At odd places the comparison is
\(\operatorname{rec}(\pi_v\otimes|\det|^{-1/2})\)
[BLGGT, Theorem 2.1.1(2)](https://arxiv.org/pdf/1010.2561v4#page=33). Trivial centre gives the
polarization by \(1\). In particular geometric Frobenius
\(\phi\) has determinant \(q\), the residue size.

To check inertia at either level, let \(n(x)\) denote
upper translation, \(w\) the permutation matrix and
\(\Pi=w\operatorname{diag}(\lambda,1)\).
On vectors fixed by the inverse image of the upper unipotent
group, \(\Pi\) normalizes the level and the double coset
\(S=\sum_{x\bmod\lambda}n(x)w\) satisfies
\[
 S^2=q+S\sum_{b\in\kappa_v^\times}
                  \operatorname{diag}(b,-b^{-1}).
\]
Indeed for unit lifts use
\(wn(b)w=n(b^{-1})w\operatorname{diag}(b,-b^{-1})n(b^{-1})\).
Thus \(S\) is invertible on this finite-dimensional space. Moreover
\((S\Pi)^r\) sums \(n(x)\operatorname{diag}(\lambda^r,1)\)
over \(x\bmod\lambda^r\). A vector zero in upper unipotent
coinvariants is a finite sum of differences, so its average
over \(n(\lambda^{-r}O_v)\) vanishes for large \(r\).
Then \((S\Pi)^r\) kills it. Hence our vectors inject into
the Jacquet module.

A ratio character \(\nu\) therefore gives diagonal unit
characters \(\nu,\nu^{-1}\) there. Take a torus character
quotient of that direct summand over algebraically closed
coefficients. It exists since Iwasawa decomposition makes
the Jacquet module finitely generated over the torus from
one finite \(K_v\)-span. By Frobenius reciprocity our representation
embeds in the corresponding principal series. Its semisimple
inertia thus has characters \(\nu,\nu^{-1}\), including in
the special case [Henniart, §A.1.2](https://www.imo.universite-paris-saclay.fr/~christophe.breuil/PUBLICATIONS/multiplicite.pdf#page=74).
This proves the first identity in (Aux) by density and
torsion-freeness. Dualizing may invert the diamond, which
preserves the identity. At the bad generators the trace is
\(i+i^{-1}=0\), as required for \(R_{i,n}^f\).

**Recovering the old action.**
At one auxiliary place write \(a\) for pullback from
vertices to oriented edges (hyperspecial to Iwahori),
\(b\) for the sum over \(K_v/I_v\) and \(W\) for the
action of \(\Pi\). Thus \(W^2=1\) and \(ba=c=q+1\).
Put
\[
   P=(a,Wa),\qquad D=\binom b{bW},\qquad A=bWa .
\]
On the two vertex copies and on edges respectively we have
\[
 (DP-c)^2=\begin{pmatrix}0&A\\A&0\end{pmatrix}^{\!2}
      =T(\phi)^2,\qquad (PD-c)^2=T(\phi)^2 .              \tag{Edge}
\]
Indeed on an unramified normalized principal series with
parameters \(\alpha,\beta\) and \(\alpha\beta=1\),
adjacency sums \(n(x)w\Pi\) and \(\Pi\), giving
\(q^{1/2}(\alpha+\beta)\). Its square is \(T(\phi)^2\)
by the comparison above. The two vertex lines span the
two Iwahori vectors by Bruhat decomposition. Coincident
lines would be stable under \(K_v\) and \(\Pi\), hence the
whole group, impossible for a cuspidal packet. Now
\((PD-c)P=P(DP-c)\). On a special factor the vertex space
vanishes and the Frobenius ratio is \(q^{\pm1}\), so
\(T(\phi)^2=(q+1)^2\). This exhausts the possibilities by
the preceding calculation with \(\nu=1\).

By density (Edge) holds integrally, hence on duals and
block modules. At the enhanced curve \(T(\phi)\) is a unit
by distinctness in characteristic two. For either composite
\(B\) we have
\[
          B(B-2c)=T(\phi)^2-c^2,
\]
whose right side is a unit. Thus both composites are invertible without dividing by
\(q+1\). Iteration gives \(2^h\) old copies with their
original trace action. To see the old quotient integrally,
choose four \(g_j\) whose matrices form a basis on the
absolutely irreducible curve. Their lifts in the universal
representation \(r\) of (G) remain a basis by Nakayama.
For each auxiliary inertia element \(\tau\),
\[
 T(\tau g_j)-T(g_j)=
   \operatorname{tr}\big((r(\tau)-1)r(g_j)\big).
\]
The trace pairing on matrices is perfect even in residue
characteristic two. Hence these four differences generate
exactly the entry ideal of \(r(\tau)-1\). Killing them
imposes unramifiedness before taking radicals, also after
adjoining the independent frames. This proves the second identity in (Aux).

**Flatness at the curve.**
Finiteness follows from (Prod) and trace interpolation.
Flatness over \(A'=O[\Delta]\) survives adjoining the
variable by products, then localization, completion and
framing by flat base change on the commuting rings.
For \(B'=\mathcal L[\Delta]\),
the shared uniformizer and nilpotence of the augmentation
ideal modulo \(\pi\) for the two-group \(\Delta\) give
\(B'/\mathfrak m_{A'}B'=\mathcal L/\pi\), its residue field.
A free resolution of the residue field of \(A'\)
extends to one over \(B'\) by flatness. Thus
\(\operatorname{Tor}_1^{B'}(N_n,-)\) vanishes on the
residue field and hence on all finite length modules.
For an ideal \(J'\subset B'\) the kernel of
\(J'\otimes_{B'}N_n\to N_n\) therefore comes from
\((J'\cap\pi^t B')\otimes_{B'}N_n\) for every \(t\), by
testing \(B'/(J'+\pi^t B')\). It vanishes by Artin–Rees
and separation, since the tensor is finite over the
complete local deformation ring. Further finite extensions of
\(\mathcal L\) preserve flatness by scalar extension. \(\square\)

### Propagation at finite level

**Lemma (Finite level growth and full support).**
Let \((H,\mathfrak m)\) be a complete Noetherian local ring
of dimension \(e\), with \(D=H_{\rm red}\) a domain. Assume
\(H\) is a local algebra over a complete mixed characteristic
DVR \(\mathcal L\) with the same residue field and uniformizer
\(\pi\) nonzero in \(D\). Fix a quotient \(H/I\) and a nonzero
finite \(H/I\)-module \(C\) of dimension \(p\).

Let \(M_n\) be finite \(H\)-modules with \(r\ge1\) commuting
\(H\)-linear operators. Write \(J\) for the ideal they
generate in the commuting action algebra. Suppose

* \(M_n/JM_n=C\) as \(H\)-modules and \(J^a M_n\subset I M_n\)
  for some fixed \(a\ge1\),
* for each \(q\), for all sufficiently large \(n\), the layers
  \(J^j M_n/J^{j+1}M_n\) are sums of \(\binom{j+r-1}{r-1}\)
  copies of \(C\) as \(H\)-modules for \(0\le j\le q\).

If \(p+r\ge e\), the support of \(C\) is all of \(\operatorname{Spec}(H/I)\).

*Proof.* The first condition bounds the number of generators of \(M_n\)
independently of \(n\). Modulo \(\mathfrak m\) take the monomials of
degree less than \(a\) on lifts of generators of \(C\). Write \(w\)
for a common bound.

For large \(q\) choose \(n\) large enough for the asserted layers.
We claim that \(\ell_H(M_n/\mathfrak m^q M_n)\gg q^e\) uniformly
for these \(n\). This is (Len) in [Lemma 11.4](../../unpublished/watkins/main.tex).

There is one constant \(c\ge1\) for all these layers.
For any extension \(P\subset W\) with quotient a sum of
copies of \(C\),
\[
         P\cap\mathfrak m^b W\subset\mathfrak m^{b-c}P
                          \quad(b\ge c).
\]
As in [FM (19)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=38), lift a fixed free presentation of \(C\)
in that many copies to \(W\). An element on the left is,
modulo \(\mathfrak m^b P\), the lift of a relation in
\(\mathfrak m^b\) times the free module. Artin–Rees for
the fixed relation module gives the assertion, with the same
constant on direct sums. Iterating with \(W=J^j M_n\) and
\(P=J^{j+1}M_n\) gives
\[
      J^jM_n\cap\mathfrak m^q M_n
               \subset\mathfrak m^{q-cj} J^jM_n\qquad(cj\le q).
\]
Thus for \(j\le q/(2c)\) each copy contributes at least
\(\ell_H(C/\mathfrak m^{\lfloor q/2\rfloor} C)\gg q^p\)
by Hilbert–Samuel. There are \(\gg q^r\) copies, proving (Len).

**A missing component would cost one power.**
Suppose \(x\in H\) kills \(C\) but is not nilpotent modulo \(I\).
Then \(xM_n\subset JM_n\), so \(x^aM_n\subset IM_n\).
On \(w\) generators express this action by a matrix with
entries in \(I\). Subtracting it from \(x^r\) times the
identity and taking the determinant gives
\[
     f_n M_n=0,\qquad f_n\equiv x^{aw}\pmod I .
\]
The images of \(f_n\) in the domain \(D=H_{\rm red}\) stay
outside one fixed power of its maximal ideal by Krull intersection
in \((H/I)_{\rm red}\). We show uniformly that
\[
                  \ell_H(H/(f_n,\mathfrak m^q))=O(q^{e-1}).
\]
It suffices to do this in \(D\), by filtering by powers of
the nilradical, whose successive layers are fixed finite
\(D\)-modules. By completeness, parameters modulo \(\pi\)
make \(D\) finite over \(P=\mathcal L[[y_1,\ldots,y_{e-1}]]\).
The map is injective by dimension. The order at the maximal
ideal of \(P\) is a valuation since its graded ring is
polynomial. Extend it to a normal closure of the fraction
field extension. Under each embedding of \(D\) this valuation
is centred at its maximal ideal by finiteness. Its values
on the \(f_n\) are bounded above. Indeed the valuation ideals
of increasing integral order have zero intersection, so lie
eventually in any fixed maximal ideal power by completeness.
To see this, their images stabilize at each depth by finite
length. A nonzero stable image would lift through the stable
images to a nonzero element in the intersection since ideals
are closed.

Thus the field norms of the \(f_n\) have bounded order in \(P\).
Each norm belongs to \(f_nD\) by the characteristic polynomial
and normality of \(P\). In the polynomial graded ring one
nonzero initial form of bounded degree leaves only \(O(q^{e-1})\)
monomials through degree \(q\), by division by its leading
monomial. A fixed generating set of \(D\) over \(P\) gives
the bound since \(\mathfrak m_P^qD\subset\mathfrak m^qD\). Applied to
\(w\) generators it contradicts (Len). \(\square\)

**Proposition (Propagation in the special fibre).**
Over a totally real solvable field of even degree split
completely at two, use the global pseudo-ring with our residue,
inverse cyclotomic determinant and fixed allowed set.
Let a potentially pro-modular characteristic-two curve have
non-virtually-solvable generic image and finite images at
the allowed odd places. Every irreducible closed locus in
the special fibre containing it is potentially pro-modular.

*Proof.* This concerns the direct support step. We derive
the characteristic-two case of FM Theorem 5.1 using the preceding
lemmas. For the further step to characteristic zero see
[the coefficient points](#modularity-at-the-coefficient-points).

**The old quotient.**
First pass to a solvable field supporting the curve.
Apply [simultaneous inertia control](#one-field-for-the-whole-locus) to both the source and the supplying
Hecke family. Also kill the finite local images of the curve
and include an unramified quadratic extension at each odd
place in question. Thus the new norms are one modulo four.
By [transfer at the curve](#transfer-at-a-supported-curve) we now have support at Iwahori
level there and hyperspecial level elsewhere away from two.
New ramification of the field creates none in a restricted
representation. Write \(d\) for the new degree, \(u\) for the
number of allowed odd places and \(s=2d+u\).
Nonvirtual solvability persists.

Use [graph completion](#completion-at-the-trace-curve) and
independent frames at the \(s\) places, with \(i\in O\).
Let \(R_0\) be the old global ring in the
special fibre with fixed determinant and unipotent bad
inertia. This is \(R_i^f/\pi=R_1^f/\pi\) in FM, since
\(i+i^{-1}\) and \(2\) agree there. We seek full support
over \(R_0\).

**The two counts.**
Choose the \(h\) auxiliary places and \(b=h-2d+2\) twisting
directions of [the prime calculation](#choosing-the-auxiliary-primes).
With \(H=B_i\) the product of the framed local rings at \(S\)
with \(2h+1\) variables adjoined, take the resulting presentations
\[
  H\twoheadrightarrow R_{i,n}\twoheadrightarrow R_0,\qquad
  e=\dim H=8d+4u+2h+2 ,
\]
where the composite is independent of \(n\). Here \(R_{i,n}\)
allows ramification at the auxiliary places and varying determinant
subject to its prescribed values at the real and dyadic places
and on bad inertia. At the bad places the inertia eigenvalues
are \(i,-i\) with Frobenius determinant free.

For the dimension formula use [the real and dyadic base](#the-real-and-dyadic-base)
\(A_{\rm rd}\), a flat domain of
dimension \(1+8d\). Adjoin the \(2h+1\) variables and apply
[the raw tame calculation](#the-raw-tame-ring) successively.
Thus \(H\) itself is a domain with \(\pi\ne0\).

For the fixed-determinant block module \(N_n\) at type \(i\) and
auxiliary ratio level apply [the diamond calculation](#diamond-operators-at-auxiliary-level).
We obtain (Aux) with \(C\) fixed as an \(H\)-module since
the old composite is fixed. Thus \(C\ne0\) and \(p=\dim\operatorname{Supp} C\ge
2d+4s-1\) as in FM (17). Indeed the old curve is supported.
The [tree bound](HECKE_WATKINS_TAME_TWO.md#the-size-of-a-hecke-component) gives dimension at least \(2d\) on a
special-fibre component through it. By (G) this dimension
persists and independent frames add \(4s-1\)
at the absolutely irreducible curve.

**Twist before counting.**
Use the character quotient \(A_n=(\mathbf Z/2^n)^b\) above.
Give
\[
             M_n=N_n\otimes_{\mathcal L}\mathcal L[A_n]
\]
the \(H\)-action obtained by twisting by the tautological
character \(\theta_n\). It is trivial at real and dyadic
places and unramified outside the auxiliary set. This module
is finite over \(H\). Indeed twisting preserves the prescribed
local determinants and bad inertia, so is an automorphism
over the group algebra on the variable problem, with inverse
the opposite twist. Then impose the fixed determinant on the
untwisted side. Adjoining the finite group to the twisted
image thus recovers the whole acting quotient.

Put \(X_j\) equal to the \(j\)-th group generator minus one
and \(J=(\pi,V_1,\ldots,V_h,X_1,\ldots,X_b)\) in the commuting
operators. Write \(I=\ker(H\to R_0)\). On \(M_n/IM_n\),
evaluating the determinant divided by the fixed one on
elements mapping to the generators gives \((1+X_j)^2=1\),
so \(X_j^2=0\). The old quotient is unramified at the auxiliary primes.
Thus the twisted traces of the \(\tau_j\) vanish there, hence so do the untwisted ones since the multiplier
is a unit. Thus \(V_j^2=0\) as well. In particular
\[
 M_n/JM_n=C,\qquad J^rM_n\subset IM_n,\qquad
 r=1+h+b,\qquad p+r\ge e .
\]
Here \(2d+4s-1+r=e\). The first hypothesis holds with \(a=r\).
For a prescribed degree \(q\) take \(n\) sufficiently large.
For \(0\le j\le q\) the \(j\)-th \(J\)-graded piece
is a sum of \(\binom{j+r-1}{r-1}\) copies of \(C\) with the
fixed \(H\)-action. The group relations \((1+Z)^{2^a}-1\) have
order tending to infinity in \((\pi,Z)\) by the binomial
formula. Thus the graded ring of the group algebra of the product
is polynomial in \(r\) variables through that degree. Before passing to graded pieces, \(M_n\) is flat over the
product group algebra by scalar extension from the diamond
group algebra. Multiplying
by monomials therefore gives the assertion and commutes with \(H\).

The lemma gives full support for \(C\) over \(R_0\). The restricted locus
in characteristic two satisfies the old conditions. At its
absolutely irreducible curve the frames are smooth and the
enhanced completed localization is faithfully flat over the
localization by (G). Thus every equation of Hecke
support is nilpotent on the completed source germ. It vanishes
in the localization of the reduced locus, hence everywhere
since a domain injects into its localization. \(\square\)

### From the special fibre to mixed characteristic

The crossings above lie in the special fibre. The coefficient
points require one more step. Write \(i^2=-1\).

**Lemma (Propagation at trivial centre).**
Under the hypotheses of the special-fibre proposition, the same
conclusion holds for every irreducible closed locus containing
the curve, including one meeting characteristic zero.

*Proof.* The complete argument is in
[Lemma 11.4, pp. 78–88](../../unpublished/watkins/watkins.pdf#page=78).
Here are the changes relative to the general proposition below.
Use [transfer at the curve](#transfer-at-a-supported-curve)
and (G) over the graph. The estimate (Len) detects any sequence
whose action tends to zero, uniformly in the level. Change the
tame eigenvalues from \(i,-i\) to \(1,1\) modulo the common
uniformizer, lifting the relative generators from the same
reduction. Multiplication by a fixed power of the uniformizer
shifts the polynomial layers. The cokernel in the shifted
truncation has a filtration by fixed sums of the old module,
giving uniform division by Artin–Rees.

For the trivial tame character take the two incidence charts
of the paper, either trivial inertia or a marked image line
with the two Frobenius diagonals in ratio \(q\). In the latter
case the line is recovered on the nonzero inertia locus.
For the former the unconstrained Frobenius trace is nonzero
at the special generic point. Thus each reduced component
has a special prime belonging to no other, generated locally
by the uniformizer. After clearing denominators and killing
the other components, iterate division at this prime as on
p. 87. Multiplication by the quadratic character of reduced
norm intertwines the trace actions before taking the old
quotient. The sign ideals then give full support by the
product argument below. \(\square\)

For comparison the following more general formulation retains
the indicated finite-level hypotheses.

**Proposition (Propagation on the full germ).**
Under the hypotheses of [FM Theorem 5.1](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=32),
assume the level transfer in FM Lemma 4.6,
the compatible actions (15)–(18) of FM §5.2,
[Proposition 3.10 and the incidence description (9)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=21)
and [Lemma 4.5(3)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=30).
Then the old fixed-determinant type-one block module has full
support on the enhanced completed framed ring after the indicated
base changes. Thus every irreducible closed locus through the
given curve is potentially pro-modular, including a horizontal
locus.

Here the curve is in characteristic two over an even-degree
totally real solvable field split completely at two, with the
fixed determinant and allowed set of that theorem. It is
potentially pro-modular, with non-virtually-solvable generic
image and finite images at all allowed odd places. For general
residue we use the dimension bound in (17) as input. For the
Watkins applications the [tree estimate](HECKE_WATKINS_TAME_TWO.md#the-size-of-a-hecke-component)
supplies that bound for the relevant blocks.

*Proof.* Use the same base changes, coefficient ring, independent
frames and auxiliary groups as in the
[special-fibre proof](#propagation-at-finite-level), with the
chosen determinant \(\chi\) throughout. Include the kernels
of its finite local inertia characters among the requirements
on the base change. The
[trace test and compatible presentations](#choosing-the-auxiliary-primes)
give (13) and the character quotient for both models.
Proposition 3.10 gives (14). The determinant must
satisfy the target
hypothesis of FM Theorem 5.1. The proof uses no
patched ring or module.

**What a sequence of operators can kill.**
For \(H=H_\eta=B_\eta\), \(\eta=i,1\), write \(M_n=M_{\eta,n}\)
for the twisted finite module constructed above. The construction
at type \(1\) uses the same auxiliary groups as the one at
type \(i\). The number of generators is uniformly bounded in
both models by the calculation modulo the old special fibre.
Their \(J\)-graded pieces, up to any fixed degree for
all sufficiently large \(n\), are the polynomial layers on the
same \(C\), with the common action modulo \(\pi\).
Here and below use the maximal ideal topology of the indicated
local ring. We shall prove the implication
\[
  \left.
  \begin{array}{c}
     f_n\in H,\qquad
     f_nM_n\subset \mathfrak m^{k_n}M_n\\
     k_n\longrightarrow\infty
  \end{array}
  \right\}
  \quad\Longrightarrow\quad
     f_n\longrightarrow0\ \text{in }H_{\rm red}.                 \tag{A}
\]
No relation between \(k_n\) and the orders of the auxiliary
groups is required. The left side means that for every
\(q\) the action lands in \(\mathfrak m^q M_n\) for all sufficiently large \(n\).

For \(H_i\) this follows directly from the two length estimates.
Otherwise along a subsequence the images of \(f_n\) stay outside
a fixed maximal ideal power in the [horizontal domain](#the-raw-tame-ring)
\(H_i\). The norm argument gives an upper bound
\(O(q^{e-1})\) for the length of \(M_n/\mathfrak m^q M_n\) whenever
\(k_n\ge q\), since \(f_n\) kills this quotient. Fix a sufficiently
large \(q\), then take \(n\) far enough along the subsequence
for both this inequality and (Len). They contradict one another.

We use two elementary consequences.

1. In a reduced quotient of either ambient ring, \(z_n^w\to0\)
   for a fixed positive integer \(w\) implies \(z_n\to0\).
   On each positive-dimensional component take a discrete
   valuation of the fraction field centred at its maximal ideal.
   As in the norm argument, extend the maximal ideal order
   from a finite power series normalization, over \(\mathcal L\)
   on horizontal components and over its residue field on
   vertical ones. Values of \(z_n\) go to infinity,
   so the descending-ideal argument in the norm estimate
   applies. The field case is immediate. The ring embeds in
   the finite product of its components with induced topology
   by Artin–Rees.
2. If (A) holds and the generator bound is \(w\), it also holds
   for any fixed quotient \(H/L\) and \(M_n/LM_n\). Lift \(f_n\)
   from the quotient. Its action has entries in
   \(L+\mathfrak m^{k_n}\) on \(w\) generators. The determinant
   trick gives an annihilator congruent to \(f_n^w\) modulo
   \(L+\mathfrak m^{k_n}\). Apply (A) upstairs and the first
   observation in \((H/L)_{\rm red}\).

Take \(L=(\pi)\) on the \(i\)-model. The rings and the twisted
actions for the two models agree modulo \(\pi\), by the common
presentations in (13), the congruence in FM §5.2 and the same
character twist. We obtain (A) on \(H_1/\pi\) for
\(M_{1,n}/\pi M_{1,n}\).

**Uniform division.**
Now work over \(H=H_1\). If \(\pi^t f_n\) satisfies the
left side of (A) for a fixed \(t\), then so does \(f_n\).
To see this fix \(s\ge1\). For all sufficiently large \(n\)
multiplication by \(\pi^t\) gives an injection of \(H\)-modules
\[
      M_n/J^sM_n\ \longrightarrow\ M_n/J^{s+t}M_n .
\]
Indeed on graded pieces it is multiplication by a monomial
in the variable for \(\pi\). Its image intersects each filtration
step exactly in the image of the corresponding shifted step,
by the first nonzero homogeneous term. Thus its cokernel has
a filtration of fixed length by fixed sums of \(C\), given
by the monomials outside that image. Apply the uniform
Artin–Rees bound of the length lemma successively along the
preimages of this filtration. For a constant \(c_{s,t}\)
independent of \(n\), the hypothesis gives
\[
          f_nM_n\subset J^sM_n+
                   \mathfrak m^{k_n-c_{s,t}}M_n
          \qquad(k_n\ge c_{s,t}).
\]
Since \(J^rM_n\subset\mathfrak mM_n\) with \(r=1+h+b\)
by the square-zero calculation on the old special fibre,
first choosing \(s\) and then \(n\) proves uniform division.
This step would not follow from injectivity of \(\pi\)
separately at each level.


**Lifting (A) to each component.**
Let \(\mathfrak p\) be a minimal prime of \(H_1\) and
\(D=H_1/\mathfrak p\). There is a special-fibre generic point
\(\mathfrak q\) on this component through which no other
horizontal component passes. In addition
\[
                     \mathfrak qD_{\mathfrak q}=\pi D_{\mathfrak q}.
\]
Here we use the same letter for the point on \(H_1\) and on
\(D\). The extra equality concerns the **reduced horizontal
component**. It does not assert reducedness of \(H_1/\pi\).

Indeed the horizontal components in FM Proposition 3.10(3)
are the images of the proper incidences for the unramified
and ramified choices at each place. At the matching special
generic point, every chosen ramified \(N_j=\tau_j-1\) is
nonzero. On the open set where these matrices have rank one,
their image lines are regular functions of the matrices, by
using a column with a unit entry. Hence the projection from
the integral incidence is an isomorphism there onto the
reduced image. The special fibre of this incidence is integral
by the free completed charts of (9) over the integral special
fibre of the real and dyadic base and the connected closed
fibre argument of Proposition 3.10. This gives the equality.
Uniqueness uses the different patterns on the special fibre,
as in (10). All minimal primes are horizontal.

Set \(E_j=D\cap\pi^jD_{\mathfrak q}\). These ideals decrease
to zero, so by completeness they eventually lie in every
maximal ideal power. We show for \(f_n\) as in (A) that its
image in \(D/E_j\) tends to zero for every \(j\). Start with
\(E_0=D\). Given the assertion for \(j\), change \(f_n\) by
terms tending to zero in \(H_1\) so its image \(u_n\) lies
in \(E_j\). This is possible by lifting maximal ideal powers,
and preserves the left side of (A).

Fix \(v\notin\mathfrak q\) with \(vE_j\subset\pi^jD\),
by clearing denominators on a finite generating set.
Write \(v u_n=\pi^j g_n\) in \(D\). Choose \(z\) outside
\(\mathfrak q\) in all the other minimal primes by multiplying
one element from each, possible by uniqueness. With arbitrary
lifts to \(H_1\), the difference
\[
                    zv f_n-\pi^j z g_n
\]
lies in every minimal prime. Raise it to a fixed power \(w_0\)
for which the nilradical to that power is zero. The expansion shows that
\(\pi^{jw_0}(z g_n)^{w_0}\) belongs to \((f_n)\), so satisfies
the left side of (A). Divide uniformly, then apply (A)
modulo \(\pi\). Thus \((z g_n)^{w_0}\to0\) in \(D/\mathfrak q\).
Taking out the fixed power and using Artin–Rees on the
injection given by multiplication by \(z\) gives
\(g_n\to0\) in \(D/\mathfrak q\).

Finally the map
\[
 E_j/E_{j+1}\ \longrightarrow\ D/\mathfrak q,\qquad
                  u\longmapsto vu/\pi^j\bmod\mathfrak q
\]
is injective since \(\mathfrak qD_{\mathfrak q}=\pi D_{\mathfrak q}\).
Artin–Rees gives the induced topology again. This proves the
assertion for \(j+1\), and therefore convergence in \(D\).
Taking all components proves (A) for \(H_1\).

**Removing the signs.**
Take the fixed old quotient \(R_1^f=H_1/I\) in mixed
characteristic, with unipotent inertia at the allowed odd
places. By the quotient observation, (A) holds for the
modules \(W_n=M_{1,n}/IM_{1,n}\) over \(R_1^f\).
Write \(N_1\) for the old untwisted block module and let
\(x\in R_1^f\) annihilate \(N_1\).

In \(W_n\) the determinant gives
\[
                      (1+X_j)^2=1 \qquad(1\le j\le b).
\]
For each sign tuple \(\sigma\), specialize \(1+X_j=\sigma_j\).
This gives the untwisted finite module \(N_{1,n}\) with
its action twisted by the corresponding quadratic character,
then reduced modulo \(I\). By FM Lemma 4.5(3) and the sign
intertwiners at the start of p. 38, this is isomorphic as
an \(H_1\)-module to \(N_{1,n}/I N_{1,n}\). Apply the
intertwiner **before** quotienting by the old ideal. There
is no requirement that a ramified twist preserve that ideal.

On the untwisted quotient, (18) gives \(V_j^2=0\) since
auxiliary inertia has trace two. Modulo all \(V_j\) the
action is the old one by (16), so \(x^{h+1}\) annihilates
each sign specialization. The product of all \(2^b\) sign
ideals acts by zero on \(W_n\). Indeed for each value of
the first sign the product over the remaining signs lies
in the first sign equation by induction, and the two first
equations multiply to zero. Consequently
\(x^{(h+1)2^b}W_n=0\) for all large \(n\). Applying (A)
to this constant sequence makes \(x\) nilpotent. This is
full support over \(R_1^f\).

The descent from the completed germ now works for all the
irreducible loci of the theorem. After base change they have
the old local conditions on the reduced locus, so the support
equations vanish at the germ by faithful flatness and then
on the entire locus by irreducibility. \(\square\)

The proof uses the stated finite stages and local geometry.
It supplies a replacement for the support argument of FM
§§5.3–5.4, without verifying the other ingredients of that
preprint or its separate classicality argument.

### Modularity at the coefficient points

**Lemma (The subline from one inertia element).**
Suppose the restriction of \(r=V^\vee\) to the totally real
field of the descent test is absolutely irreducible, with
its traces on the support of the definite forms of §11.
At a place over two suppose \(r\) is a nonsplit extension
with subcharacter \(\lambda\) finite on inertia and quotient
\(\mu=\varepsilon^{-1}\lambda^{-1}\). In the simple Banach
factors obtained from (Prod) at this point, the local order
\((\lambda\varepsilon,\mu)\) is impossible.

*Proof.* The four traces below are a specialization of the
ordinary trace relation in [Pan, Definition 5.3.2 and Lemma 5.3.3](https://arxiv.org/pdf/1901.07166v2#page=75).
Compare [Calegari–Specter, Definition 2.5(3)](https://msp.org/ant/2019/13-7/ant-v13-n7-p02-s.pdf#page=7)
and [Dieulefait, Lemma 3.1 and Proposition 3.3](https://hexagonmath.org/pdf/2611.00067v1#page=4).
We need the relation as a bounded operator on lower invariants
fixed in the limit by the factorial powers of \(U\).
Use geometric reciprocity. The two orders in
[Paškūnas–Tung, Corollary 6.10](https://arxiv.org/pdf/2104.08948v2#page=29)
apply to \(r\varepsilon\), with the character and continuous
Steinberg possibilities when \(\lambda^2=1\).
See [§12.2, pp. 90–92](../../unpublished/watkins/watkins.pdf#page=90)
for the lattice direction. The excluded order would give a
nonzero eigenfunction \(f\) fixed by lower integral unipotents,
with \(t=\operatorname{diag}(1,5)\) acting by \(\mu(5)\)
and the lower operator \(U\) by the unit \(\mu(2)\).

On the space of lower orbits \(t^2\) has no finite orbit by
finiteness of projective stabilizers. The lengths in finite
quotients are powers of two tending uniformly to infinity.
For a function pulled back from a fixed depth, a sum over a
finer orbit acquires the ratio of the two orbit lengths. Thus
subtracting the finer sum at a single point kills the whole
sum at arbitrarily small cost. This approximates \(f\) by
smooth vectors with no \(t^2\)-invariant component.
The integral contractions \(U^{m!}\) at each finite level
then project to the unit part, preserving the approximation.
Only this one place needs an ordinary projector.

On a smooth packet of diagonal unit type
\((\chi^{-1},\chi)\) in this approximation the lower
Jacquet module gives second character \(\eta\) with
\(\eta(2)=u/2\) for a unit \(U\)-eigenvalue \(u\). Its
restriction to units is \(\chi\). In (Order) the character
of slope \(-1\) is therefore \(\eta\). The weight-two
comparison uses [BLGGT, Corollary 1.2](https://arxiv.org/pdf/1105.2242v1#page=6)
with distinct inertial characters since \(\chi(5)^2\ne1\).
After removing the block twist the subcharacter is
\(\eta|\cdot|^{-1}\), equal to \(\chi\) on units.

Choose inertia \(\tau\) over 5, any local conjugate \(h\)
and any global \(g\) over the chosen field. The single operator
\[
  T(\tau hg)-5^{-1}t^{-1}T(\tau g)-tT(hg)+5^{-1}T(g)
\]
kills the smooth approximations by (Line) and is bounded on
the integral lattice. Thus it kills \(f\). With
\(a=\mu(5),\ b=5^{-1}a^{-1}=\lambda(5)\), this is the
trace of \((r(\tau)-a)(r(h)-b)r(g)\) times \(f\).
The global matrices span, so the first two factors multiply
to zero. Every local conjugate of the \(a\)-eigenline is
then that eigenline, since \(a\ne b\). This contradicts
nonsplitting. The algebra of these last steps is checked
by [lineTrace and inertiaEigenspace](../../unpublished/watkins/lean/Watkins.lean).
The analytic approximation and local correspondence are
written arguments. \(\square\)

**Lemma (The direct sum at two).**
In the same definite support suppose \(r\) stays absolutely
irreducible on open subgroups and at every dyadic place is
\(\lambda\oplus\mu\) with the characters above. There is a
simple quotient of the compact Hom fibre whose Banach factors
all have nonzero smooth vectors.

*Proof.* See [§12.2, pp. 92–95](../../unpublished/watkins/watkins.pdf#page=92)
for the construction. Repeat the density argument for (Eight)
with the sign of \(\mathrm{GL}_2(\mathbf F_2)\) at each place.
A principal series has no such compact type. Thus the packets
have irreducible Weil parameters and absolutely irreducible
dyadic restrictions by [local-global compatibility II, Corollary 1.2](https://arxiv.org/abs/1105.2242v1).
A product of their local trace determinants cuts a proper
closed set on the chosen component. A curve through our point
escaping that set gives \(r_D\) over \(D=K[[u]]\) by the
global matrix units. Remove \(D\)-torsion from the pullback
of \(L\) in (Prod). Its special fibre has no simple quotient
with a character at any place. Such a quotient would give
invariance by all norm-one elements by [Voight, Main Theorem 28.5.3](https://jvoight.github.io/quat-book.pdf#page=493).
The squared good Hecke relation would contradict absolute
irreducibility on the connected monodromy subgroup. Thus
the noncharacter corner generates, also on the curve.

The [compact dual calculation](HECKE_WATKINS_TAME_TWO.md#the-two-compact-types)
gives the **first** inducing character, including over truncated
coefficients. In \(r_D\varepsilon\) order the \(\tau\)-eigenlines
by \(\mu\varepsilon=\lambda^{-1},\lambda\varepsilon\) at the point,
corresponding to the smooth and unwanted orders respectively.
Write \(b_g,c_g\) for the off-diagonal entries and \(B_g,C_g\) for
the corresponding maps in the noncharacter corner. By (CH),
\(B_g C_h=b_gc_h\) and \(C_h B_g=c_hb_g\). All joint sign
summands have equal positive rank by inverting \(u\).

Let \(i=\min v_u(b_g)\), \(j=\min v_u(c_g)\). Both are positive
and finite. Over \(A=D/u^{i+j}\) each direction survives but
all products vanish. If some \(B_g\) survives modulo \(u\), a
primitive row maps onto \(A\) and kills every \(C_h\). Hence
we obtain the lower diagonal character \(\delta\) to this depth.
By (Dual) that quotient is the corner of upper induction of
\((\delta,\delta^{-1})\), specializing to the unwanted order.

The idempotent lifting and the dual regular representation
of the other places in §12.2 give a pairing detecting every
scalar. Apply the bounded operator to disk vectors and their
scalar multiples. Here \(t\) acts by \(\delta(\tau)^{-1}\).
The roots of \(r_D(\tau)\) are \(\delta(\tau)^{-1},\delta(\tau)/5\)
in that order. Their difference is a unit. Thus the first line
is invariant over \(A\), forcing every \(c_g\) to vanish,
a contradiction. See [truncatedLowerEntry](../../unpublished/watkins/lean/Watkins.lean)
for the matrix step.

Consequently every upper arrow vanishes on the special fibre.
The simultaneous first sign is a nonzero quotient. Lift it
back from the corner, taking the continuous Steinberg factor
when \(\lambda^2=1\). These factors have smooth vectors.
\(\square\)

**Lemma (Modularity at the coefficient points).**
Take an absolutely irreducible coefficient point of the transitive
problems in the paper. Its odd finitely ramified representation
\(V\), of cyclotomic determinant and weights \(0,1\) in the Tate
convention, comes from a weight-two newform of trivial character,
conditional on the stated inputs.

*Proof.* See [§12.2](../../unpublished/watkins/watkins.pdf#page=89)
for the argument adapting FM §§7–8.

- If two lines are permuted, use the ideal character of the inducing
  line. [Conrad, Appendix B](https://math.stanford.edu/~conrad/papers/locchar.pdf)
  gives its powers on small units. At arithmetic Frobenius the
  principal ray condition therefore has exponent one on one
  embedding and zero on the other. The unit test forces imaginary
  quadratic induction. [Hecke–Shimura, in Schütt, Theorem 1.4](https://arxiv.org/pdf/math/0511228v5#page=3)
  gives both this form and the weight-three form from the square.
- Otherwise restrictions stay absolutely irreducible.
  Use an unrestricted framed component over
  the first field of §11.1. Forgetting the basis costs at most
  three dimensions on the finite type matrix scheme. There is
  enough room for the four trace tests. Join the resulting
  characteristic-two curve to the seed, then use
  [propagation at trivial centre](#from-the-special-fibre-to-mixed-characteristic)
  on the component through the original point. In (Prod) take a
  **quotient** on compact modules and pair with smooth vectors.
  If locally irreducible these exist by PT Proposition 6.11 and
  Colmez Theorem 0.20. For a nonsplit extension the subline lemma
  leaves only the smooth inducing order or its character and
  Steinberg constituents. At a direct sum use the simultaneous
  quotient in the preceding lemma. Apply solvable descent as in §11.1.
  \(\square\)

### Monodromy in the retained charts

**Lemma (Monodromy in the retained charts).**

Let \(\pi\) be a weight-two cuspidal packet over \(\mathbf Q\)
with trivial centre. Use the cohomological representation
\(r_\ell\), dual to the Tate convention. At an odd prime with
\(\ell=2\), and at \(2\) with \(\ell=3\), we have
\[
  \mathrm{WD}(r_\ell|_{G_p})^{F\text{-}\mathrm{ss}}
          \simeq\operatorname{rec}(\pi_p\otimes|\det|^{-1/2}).
\]
The same holds for \(p=\ell=2\) if the semisimple Weil representation
has trivial or nonscalar inertia. The comparison retains monodromy.

Away from \(\ell\) this is [BLGGT, Theorem 2.1.1(2)](https://arxiv.org/pdf/1010.2561v4#page=33).
Weight two is regular algebraic with highest weight \((0,0)\).
The packet is self-dual with polarization \(1\), and geometric
Frobenius at good primes has polynomial \(X^2-a_pX+p\).
At \(p=\ell=2\) use [BLGGT, Corollary 1.2](https://arxiv.org/pdf/1105.2242v1#page=6)
only for the semisimple Weil representation. This does not require
Shin-regularity. Weil inertia has finite image in characteristic zero
and is unchanged up to isomorphism by semisimplification.

* If inertia is nonscalar, both monodromy operators are zero.
  Otherwise a nonzero operator would be one nilpotent Jordan block,
  whose centralizer contains no nonscalar element of finite order.
* If inertia is trivial, \(\pi_2\) is spherical or an unramified
  twist of Steinberg by [Emerton, §2.1, pp. 289–290](https://www.intlpress.com/site/pub/files/_fulltext/journals/pamq/2006/0002/0002/PAMQ-2006-0002-0002-a001.pdf).
  Both have Iwahori invariants. In the second case take the indicator
  of one orbit in the projective line modulo constants. Thus
  [BLGGT, Theorem 2.1.1(4)](https://arxiv.org/pdf/1010.2561v4#page=34)
  applies before deciding which case holds. \(\square\)

These cases suffice after the initial twists. Weil inertia is trivial
in the semistable charts. In each remaining additive type its order
is greater than two and it has determinant one, so it is nonscalar.
In particular for the elliptic seed at defect eight we can compare
the three-adic and dyadic Weil parameters at 2 through the same
packet. Irreducible inertia forces Frobenius semisimplicity, since
a power of Frobenius centralizes inertia and hence is scalar.
Dualizing preserves the quadratic self-twist. This comparison moves
no integral lattice between the two primes.

### Finiteness and generic comparison

For clarity about the FM input, assume a positive-dimensional special
fibre, and take a normalized curve over a finite residue extension.
Its trace varies by the [matrix-basis and monic mark argument](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order).
Begin with \(P\cup A\cup U\) in FM §§6–7. The modular form of
\(F\) gives the **cuspidal seed** of FM §7.4 even with CM. Its
dual Tate module stays absolutely irreducible over the totally
real base by [Faltings, Sätze 3–4](https://doi.org/10.1007/BF01388432)
since endomorphisms defined over a real field are integral scalars.
Thus [BLGGT, Lemma 2.2.2](https://arxiv.org/pdf/1010.2561v4#page=35)
applies as in [§11.1](../../unpublished/watkins/main.tex).
The direct argument uses [transfer at the curve](#transfer-at-a-supported-curve)
and requires no separate target.

For comparison, there is also a **target** if invoking FM Theorem 5.1 directly.
After Lemma 2.2 that target is assumed not virtually solvable.
The requirement is on the determinant. The semisimple residue
is specified separately, as also observed in the proof of
[Proposition 2.3, pp. 6–7](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Unrestricted-pro-modularity-at-the-prime-two-October-6-2026/two-adic-promodularity.pdf#page=6).

For all curves take \(J_0:y^2+y=x^3-x^2\), label
[11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3).
Here \(\Delta=-11,\ c_4=16\), and \(4x^3-4x^2+1\)
is irreducible modulo three. Thus \(V_2(J_0)\) has cyclotomic
determinant, is regular de Rham, and admits no rational line
by reduction of a saturated lattice. At 11 the infinite unipotent
inertia group has a unique fixed line defined over \(\mathbb Q_2\).
A solvable identity component of algebraic monodromy would
preserve this line, hence by normality so would the entire group.
Its **dual** works as the target on that route. This leaves
the monodromy test unchanged and gives exponents \(0,-1\).
In FM Table 1 and Proposition 4.2, with \(\varepsilon\) cyclotomic,
we get
\[
  \chi_{\rm FM}=\varepsilon^{-1},\qquad
  \psi=\chi_{\rm FM}\varepsilon=1,\qquad
  \det_{\rm block}=\chi_{\rm FM}\varepsilon^2=\varepsilon.
\]
Thus the weight-two seed already has the required central
character. Arithmetic Frobenius on the Tate module and geometric
Frobenius on its dual have the same polynomial. The twist of
the dual by \(\varepsilon\) in the block recovers the Tate
module by the integral Weil pairing. Both determinants are
one on reduction. The original deformation problem still
has cyclotomic determinant. Include 11 only in the allowed
set for support before choosing fields.

The [tree calculation](HECKE_WATKINS_TAME_TWO.md#the-size-of-a-hecke-component)
gives special-fibre dimension at least twice the field degree
on each Hecke component in these blocks. The determinant-one
congruence subgroups have three generators per place, whereas
on each branch of the tree the last two levels generate
the finite truncation under one translation. This supplies
the dimension for the initial supported curve using the
definite lattice and the [integral product comparison](HECKE_WATKINS_TAME_TWO.md#from-classical-vectors-to-the-integral-action).
The calculation (Order) derives the classical comparisons of FM pp. 27–28.
If a sum of integral images needs a denominator of order
\(r\), compare actions at depth \(n+r\) before returning
to depth \(n\).

Here is the test in [Lemma 11.1](../../unpublished/watkins/main.tex)
for finding curves to which [vertical propagation](#propagation-at-finite-level) applies. Let \(L\) be
one of our totally real abelian two-extensions of degree \(d\).
In the characteristic-two trace space of determinant one prescribe
a residual Frobenius trace at each allowed odd place, with at
least one such place. Every closed trace locus left of dimension
greater than \(d\) contains a curve with the required image
properties.

* Take \(H\) the inverse image of the order-three subgroup, of
  index \(e=1,2\). Its abelian pro-two rank is at most
  \(ed-(d-1)\) by class field theory, using just the units
  downstairs. Their rational module is the regular representation
  minus constants, by Dirichlet. Each constituent stays irreducible
  over \(\mathbb Q_2\) by Eisenstein for translated cyclotomic
  polynomials of two-power order. Multiplicity one forces any
  nonzero kernel of the simultaneous dyadic logarithms to contain
  a rational vector. This would give a nontorsion unit of zero
  logarithm, impossible.
* For a varying virtually solvable curve the connected monodromy
  fixes one or two lines, since scalars would give finite image.
  Every lift of a three-cycle has nonzero trace, so cannot swap
  lines. Such lifts generate \(H\). Thus the trace on \(H\) is
  \(a+a^{-1}\), and it is zero off \(H\) by irreducibility for
  \(S_3\). Ordering the distinct roots at one lift \(z\), with
  first root \(\lambda\), recovers
  \(a(g)=(T(zg)-\lambda^{-1}T(g))/(\lambda-\lambda^{-1})\).
  Multiplicativity and the trace identities are closed conditions.
  On the reduced locus, after removing the residual character,
  only the free abelian parameters contribute. An allowed odd
  Frobenius raised to \(e\) has infinite cyclotomic image but
  constant character value. This removes one rank and leaves
  dimension at most \((e-1)d\).
* Take a line in a Noether normalization missing the bad image
  generically, after extending constants, and normalize a curve
  above it. At each allowed odd place the image becomes pro-two
  after killing the residual matrices over a finite extension.
  A tame generator then has eigenvalues of finite order by
  Frobenius conjugation and its unipotent part squares to one.
  Thus inertia is finite. The original Frobenius also has finite
  order by its prescribed trace and determinant.

This proves the two image properties directly in both cases.
Only the seed and the curves used for crossing intersections
require them. We use no family assertion of Theorem 7.1 for a
vertical component.

For \(S_3\) take the [single cyclic field and unmarked
calculation](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support).
The residue stays absolutely irreducible. With \(u\) allowed
odd places and degree \(d>u+1\), the completed framed chart
has at least \(2d+3\) more variables than equations. By the
[trace chart lemma](#trace-charts-in-characteristic-two), each
successive intersection leaves trace dimension at least
\(2d-1-u>d\) after the odd Frobenius cuts. Hence the [finite level argument](#propagation-at-finite-level)
propagates support to our curve, with the original marks forgotten.
After further solvable totally real base change split at 2 the trace
is supported on completed forms of fixed tame level. It stays
nonconstant by the monic trace-of-a-power identity.

The exclusions are local at two. Constant dyadic pseudo
contradicts finiteness in (Prod). For ordinary and supersingular
reduction use the [single compact-open test](HECKE_WATKINS_TAME_TWO.md#a-single-compact-open-test)
with the unramified trace disk and the crystalline disk respectively.
Only the local pseudo enters. No odd local condition is needed
after propagation. This proves special-fibre finiteness. The count now cuts
a flat Cohen–Macaulay product by parameters, proving finite flatness.
Replacing a full marked factor by its new quotient preserves its
dimension and Cohen–Macaulay property and only takes a quotient of
the finite special fibre. The same equations therefore work.

At an absolutely irreducible characteristic-zero point use
[modularity at the coefficient points](#modularity-at-the-coefficient-points).
Use [monodromy in the retained charts](#monodromy-in-the-retained-charts)
at two and the same lemma at all odd primes.
In [Emerton, §§1.3, 2.1–2.3, (4), Theorem 2.3.1 and §2.5](https://www.intlpress.com/site/pub/files/_fulltext/journals/pamq/2006/0002/0002/PAMQ-2006-0002-0002-a001.pdf)
geometric Frobenius has the polynomial of arithmetic Frobenius
on our Tate module. Thus by Chebotarev the representation
there is our dual. The line killed by special monodromy in the
dual is dual to our unramified quotient and geometric Frobenius
there gives its arithmetic eigenvalue.

With zero monodromy a pair of characters differing by the norm
or its inverse would give a determinant character by the classical
correspondence in Emerton §2.1.1. This is impossible. The first
Fourier coefficient of the normalized cusp form is nonzero, giving
a nonzero Whittaker functional at each place by fixing the other
factors. At 2 the good chart gives exponent zero. A crystalline
point of the signed multiplicative chart would have roots
\(\alpha,2\alpha\), exactly the excluded pair. Thus this chart
forces exponent one. At \(P\cup A\) the exponent is one
or zero as prescribed by the nilpotent. At each \(p\in U\) the Swan
conductor is the same as for \(F\). Indeed wild inertia is pro-\(p\)
and the reduction kernel is pro-two. The ranks of invariants of all
positive ramification groups are preserved by averaging over their
finite odd images. The remaining conductor term is at most two,
attained for \(F\) since it is additive. This includes wild reduction
at 3. Thus every point has level dividing \(N_F\). At \(U\) send
\(U_p\) to zero. If the exponent drops to one or zero, take the
\(p\)-depleted old vector, respectively
\(f-a_pf(pz)\) or \(f-a_pf(pz)+p f(p^2z)\), possible because
\(p^2\mid N_F\). These choices commute for distinct primes.

We must also handle infinitesimal points. For such a modular
representation \(W\) at an odd place every adjoint class is unramified.
Indeed local duality and the Euler formula give dimension
\(h^0(\operatorname{ad}W)+h^0(\operatorname{ad}W(1))\), of which
the first term is the unramified dimension. The second vanishes.
With finite inertia a nonzero map \(W\to W(1)\) has rank
one by determinants. Its image is a quotient of \(W\) and the
cyclotomic twist of a subline of \(W\). This forces the excluded
pair as composition factors with zero monodromy.
For special type, untwist to a nonsplit extension of \(1\) by \(\chi\)
with nonzero monodromy. A map to its cyclotomic twist must kill the
subline (the twisted quotient cannot split off), then vanish on the
quotient. At good 2 use the [crystalline infinitesimal argument](HECKE_WATKINS_RAMIFIED_TWO.md#generic-fibre-and-the-integral-order).
At multiplicative 2 use [the unit adjustment by diagonal conjugation](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order).
The global differences therefore lie in adjoint \(H^1_f\).

[Newton–Thorne, Theorem 5.4](https://arxiv.org/pdf/1912.11265#page=41)
covers **all** these points. A CM form cannot have nonzero monodromy
at 2. At good 2 its imaginary quadratic inducing field is unramified
there, since the inducing permutation character is detected on the
two lines of the induced representation at an auxiliary prime away
from 2 and inertia acts trivially. Every imaginary quadratic subfield
of \(\mathbf Q(\mu_{2^\infty})\) ramifies at 2. Thus part (2) applies
in the CM case and part (1) otherwise. Trace zero is a direct summand
in characteristic zero.

Inducting on the Artin layers now makes the representation constant
up to conjugation. The only possible infinitesimal marks are old
quadratic roots at \(A\). The good ordinary root is simple by its
unit valuation and the supersingular trace is a function of the
crystalline representation. For an omitted prime of \(A\) the two
old translates realize the entire quadratic algebra of \(U_p\),
even at a repeated root, by the companion matrix in the
[squarefree proof](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order).
The translates of the jointly depleted form are still independent
by initial terms. Thus every full Hecke relation holds on every
Artin factor and, by flatness, integrally. Good traces generate
together with marks by absolute irreducibility and Chebotarev.
The marks are in the image, using Hensel for the ordinary unit
root of \(X^2-T_2X+2\). This gives the asserted surjection.

The [nonprincipal cut proof](HECKE_WATKINS_SEMISTABLE.md#changing-the-odd-conditions)
uses just the full factor at the changed prime, the other
Cohen–Macaulay factors and common parameters. It gives the factor
\(n_p\) in the congruence ideal for each prime of \(A\). The
augmentation is isolated generically since every such prime is
new at \(F\). An annihilator descends under a surjection. Apply
[Agashe–Ribet–Stein, Theorem 2.1 and Remark 5.3](sources/agashe-ribet-stein-modular-degree-congruences.pdf)
at \(4\nmid N_F\) to obtain (2) for the optimal curve, hence the
inequality for every target by factorization through it. \(\square\)

## Selmer classes of a different twist

Take \(E=F^{(D)}\), where \(D\) is a fundamental discriminant
(including 1). Identify both two-torsion modules with \(V\). Let
\(G\) be the odd primes dividing \(D\) of good reduction for \(F\),
\(H\) those dividing \(D\) of multiplicative reduction for \(F\).
Here assume that no prime of \(U\) divides \(D\). Put
\[
 d_p=\dim V^{G_{\mathbf Q_p}},\quad
 L=\sum_{p\in G}d_p+|P\cap H|,\quad
 w=k+t+r+u,\quad h=v_2(D)\in\{0,2,3\}.
\]
Thus \(d_p=\dim F(\mathbf F_p)[2]\) at odd good primes.
For ease of comparison the following local costs are **upper bounds**.

| Place | Direct cost in an upper bound for \(s(E)-s(F)\) | Cost in the base tangent calculation |
|---|---:|---:|
| Odd good, unramified twist | 0 | 0 |
| \(G\) | \(d_p\) | \(d_p\) |
| \(P\) | 0 if unramified, at most 1 otherwise | same |
| \(Q\) | at most 1 | at most 1 |
| \(R\) | at most 2, at most 1 if unramified | 0 |
| \(U\) | at most \(d_p\) | 0 |
| 2 | at most \(1+d_2\) | see below |
| Real | at most 1 | 0 |

For the middle column one can always use the dimension of the new
Kummer space modulo its intersection with the old one. Localizing
the new Selmer group into these quotients has kernel contained in
the old group. The open pro-\(p\) subgroup at odd primes gives
dimension \(d_p\), the formal open subgroup at 2 gives \(1+d_2\),
and the component group gives the real bound. At odd good places
unramified twists give the same unramified space by good reduction
and dimension. At \(P\) the unramified space has dimension one
and is the Kummer space for either multiplicative sign by the
[Tate calculation](HECKE_WATKINS_SEMISTABLE.md#tangents-after-the-odd-cuts).
At split residual primes \(R\) the two multiplicative signs share
the line with \(w_p=z_p=0\) in the
[local equations](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations).
The direct column can spend too much at primes outside the support.

**Lemma (Twisted tangent estimate).**

For the base \(F\) with the comparisons just given, put
\[
 \kappa_2=\begin{cases}
 -1& F\text{ good at }2,\\
 -\nu(E)& F\text{ multiplicative at }2,\ h=0,\\
 0& F\text{ multiplicative at }2,\ h>0 .
 \end{cases}
\]
Then
\[
        v_2(m_F)\ge s(E)-L-\mathbf1_{h>0}(1+d_2)+w+\kappa_2.            \tag{3}
\]

*Proof.* Kill localization at \(G\) and \(P\cap H\), and also at
2 if \(h>0\). These cost at most the displayed losses. The remaining
classes are unramified off \(S\). At \(Q\) impose zero pairing with
the fixed toric point of \(F\), at cost at most \(t\) in total
since \(d_q=1\), even if the twist is additive there. At \(R,U\)
and infinity take every localization. This use of infinity only
requires a real **deformation** satisfying the odd trace equation.
At scalar conjugation trace zero follows from fixed determinant to
first order, and at a transvection the involution relation makes the
cocycle value commute with it, also giving zero trace variation.

Choose linear cocycle representatives and lift by the equivariant
linear section \(v\mapsto I+N_v\) for
\(v\ne0\), zero at zero, with \(N_v(x)=\langle x,v\rangle v\).
The three \(N_v\) sum to \(I\) and their classes exhaust the
nonzero elements of \(\operatorname{ad}^0 V/\mathbf F_2 I\).
This splits off \(V\), called the plane below. A lifted cocycle
\(Z\) gives the deformation \((I+\xi Z)\bar\rho\), \(\xi^2=0\).
Add arbitrary scalar characters supported on \(-1,2,P,A,U\).
At \(P\) the plane class is unramified. At \(Q\) the cocycle takes
values in the toric line, and prescribe its inertia coefficient
as the scalar inertia bit, making the matrix variation there
nilpotent in that line. This suffices in the cyclic Frobenius chart
and the sign is free. At \(R\) both matrices vanish residually,
so their minor equations have zero derivatives and the sign is
free. See [the tangent construction](HECKE_WATKINS_SEMISTABLE.md#tangents-after-the-odd-cuts)
for the basis changes. There are \(k+r+u+2\) scalar dimensions
left and \(t+r\) free odd marks. The extra \(u\) characters do
not impose extra plane tests. Strict conjugacy loses at most one
dimension, from matrices modulo trace-zero matrices.

Here are the dyadic changes to this count, **including** dyadic
defect. When \(h=0\), use the local Kummer class for \(E\).
At good ordinary reduction the connected line is unchanged by
unramified twisting, as is the finite flat two-torsion by descent
(\([-1]\) acts trivially). At supersingular reduction the
[Kummer line computation](HECKE_WATKINS_RAMIFIED_TWO.md#the-local-problems)
applies with the same residual identification. At multiplicative
reduction the Tate parameter and toric point are unchanged, with the
splitting sign taken on \(E\). When \(h>0\) the local plane class
has already been killed, so use zero up to a local coboundary.

* At good scalar 2 retain unit scalar characters and one free mark.
  All plane entries are unit characters by flat Kummer theory
  (the connected–étale sequence splits integrally when the generic
  module splits, by extension of the rational section over the DVR).
  The four-column depth-one cone costs two in defect. The net is
  \(-1+1-2=-2\).
* At good unramified nonscalar 2 kill the connected pairing, an
  unramified bit. Retain unit scalars and prescribe their inertia bit
  using \(-1\) to cancel the diagonal on inertia. With the free mark
  the change is at least \(-1-2+1=-2\), by the
  [ordinary binary test](HECKE_WATKINS_LOCAL_DEFECT.md#the-two-dyadic-charts).
  At ramified ordinary 2 kill the same pairing and retain unit
  scalars. The [ramified test](HECKE_WATKINS_RAMIFIED_TWO.md#ramified-ordinary-chart)
  allows both unit diagonals, giving at least \(-2\).
* At supersingular 2 lift the local plane line through the crystalline
  tangent. Correct the scalar difference modulo the unramified sign
  by \(-1,2\), costing at most two. The sign is a full-matrix
  coboundary, as in the [good dyadic proof](HECKE_WATKINS_RAMIFIED_TWO.md#proof-of-the-degree-bound).
* At multiplicative 2 the toric pairing test costs at most
  \(\nu(E)\) for \(h=0\), and nothing further for \(h>0\).
  When nonscalar, the unramified sign and shear against three
  character equations cost at most one more. When scalar, add one
  mark. Divide the five dyadic pivot rows by two. They cost at most
  three dimensions on the upper triangular subspace, restore five
  in length and subtract four in defect. The additional change is
  \(1-3+5-4=-1\), by the [five-row calculation](HECKE_WATKINS_SEMISTABLE.md#the-five-dyadic-rows).

Thus the dyadic change is at least \(\kappa_2-1\). At each \(p\in R\)
the [determinantal cut lemma](HECKE_WATKINS_LOCAL_DEFECT.md#defect-of-a-determinantal-presentation)
adds \(3(a(p)-1)\) to the binary nullity bound by row division
and subtracts \(2a(p)\) for defect. Those divided rows still
vanish modulo two, so this is simultaneous with the dyadic estimate.
Combining with (2), after the initial localization losses we gain
at least
\[
 -t+(k+r+u+2)+(t+r)-1+(\kappa_2-1)
   +\sum_Q m_q+\sum_R(m_p+a(p)-3)
 \ \ge\ w+\kappa_2 .
\]
This uses \(m_q\ge1\) and \(m_p+a(p)\ge2\). For squarefree base
the same calculation uses the parameter cuts of the original
odd and even proofs, with only the input plane classes changed.
This proves (3). \(\square\)

## Degree change and proof of the theorem

**Lemma (Primewise degree comparison).**

Keep \(4\nmid N_F\), \(E=F^{(D)}\), \((D,\prod_{p\in U}p)=1\).
Here either transitive residual image is allowed. Then
\[
 v_2(m_E)-v_2(m_F)=2v_2(c_E)+\sum_{p\in G} g_p+
             \sum_{p\in H}v_2(p^2-1)+g_2,                            \tag{4}
\]
where \(c_E\) is the Manin constant for a least-degree map,
\(g_p=v_2((p-1)((p+1)^2-a_p(F)^2))\), and \(g_2=0\) if \(h=0\).
For \(h>0\),
\[
 g_2=2h-3+\frac{v_2(\Delta_E)-v_2(\Delta_F)}6+
 \begin{cases} v_2(9-a_2(F)^2)&F\text{ good at }2,\\
                0&F\text{ multiplicative at }2 .
 \end{cases}                                                        \tag{5}
\]
In particular \(g_2\ge3\) for \(h>0\), and \(g_2\ge6\) in the
good ordinary case.

*Proof.* The Manin constants are integral by expansion at the smooth
Tate cusp. Also \(v_2(c_F)=0\) by [Česnavičius, Theorem 1.2](sources/cesnavicius-manin-semistable.pdf)
at the optimal quotient. A least-degree isogeny from that quotient
is cyclic (otherwise divide out full prime torsion) and has odd degree
because a rational cyclic kernel of even order gives rational
two-torsion, also on the dual side. Its differential multiplier is
a dyadic unit by the dual isogeny. Multiplicity one at exact level
gives factorization through the optimal quotient. These arguments
also explain the use of (2) for the lattice of \(F\).

[Esparza-Lozano–Pasten, Lemmas 2.1–3 and (2.4)](https://arxiv.org/pdf/2102.04185#page=2)
give the degree in terms of the squared Petersson norm, differential
and Manin constant. Lemma 2.2 alone gives an inequality with a
possible loss of one. Use the direct unfolding in
[§14.2](../../unpublished/watkins/main.tex), comparing
[Tang, Proposition 5.4, (5.7)–(5.8)](https://hexagonmath.org/pdf/2611.00285v1#page=25).
The area contribution to the ratio of
\(m/c^2\) is \(|\Delta_E/\Delta_F|^{1/6}\), by the weights of
a minimal differential and discriminant. Unramified local twists
preserve conductor, squared coefficients and minimal discriminant
valuation. A ramified character of conductor exponent \(b\) changes
either unramified or special type to exponent \(2b\), since both
Weil characters on inertia are then ramified and no inertia-fixed
term remains. The new coefficient series at that prime is 1.

The norm ratio is the level-index ratio times the ratio of the
residues of the squared-coefficient series at 2. At a good prime the
old local series at \(X=p^{-2}\) is
\((1+pX)/((1-pX)((1+pX)^2-a_p^2 X))\) by the Hecke recurrence.
At a multiplicative prime it is \((1-X)^{-1}\). The index ratios
are \(p^{2b-1}(p+1)\) and \(p^{2b-1}\), respectively. Dividing
by the old series gives
\[
 p^{2b-3}(p-1)((p+1)^2-a_p^2),\qquad p^{2b-3}(p^2-1).
\]
This proves (4)–(5), including the dyadic denominator.

For good \(F\), the new discriminant valuation is positive, congruent
to \(6v_2(D)\bmod12\) by twisting and scaling. Hence the area term
is at least 2 for \(h=2\) and 1 for \(h=3\). At ordinary 2,
\(a_2=\pm1\). For multiplicative \(F\), \(c_4(F)\) is a unit.
The discriminant increment is three times the new \(c_4\)-valuation,
which is \(2h\bmod4\). It is positive by additive reduction, and
cannot be 2 since \(c_4=b_2^2-24b_4\) is odd or divisible by eight
on an integral model. This gives at least 2 and 3 respectively
for the area term. \(\square\)

For \(p\in G\), the two factors \(p+1\pm a_p\) are the orders
of the curve and its nonsquare twist over \(\mathbf F_p\).
Both are divisible by \(2^{d_p}\). Thus
\[
       g_p\ge1+2d_p,\qquad v_2(p^2-1)\ge3\quad(p\in H).
\]
In particular a new prime with order-three Frobenius may give
just one power, but costs no local Selmer dimension. The old
multiplicative primes in \(H\) cost at most one **extra** each in
(3). No real loss is needed. If \(h>0\) at good 2, the gain covers
\(1+d_2\) plus the one new conductor prime. Indeed \(d_2=0\) in the
supersingular case and \(d_2\le2\) otherwise. At multiplicative 2
it covers \(1+d_2\) and the prime was already counted.

It follows from (3)–(5) that (1) holds whenever \(F\) has image
\(S_3\) and \(D\) satisfies the hypotheses of (4). In fact there is
an additional \(\sum_G d_p+2|H|\) on its right. This includes
\(D=1\), twists supported only on bad primes, and \(D=-4,8,-8\).
For an arbitrary curve as in (1), untwist at 2 by one of \(1,-4,8,-8\), which exhaust the local quadratic characters modulo unramified ones.
Use that base and twist back. If \(\nu(E)=1\), there is an odd bad
prime, by the [squarefree image lemma](HECKE_WATKINS_SEMISTABLE.md#reduction-to-multiplicative-two)
when no odd additive prime exists. The global Kummer injection
\(E(\mathbf Q)/2E(\mathbf Q)\hookrightarrow\operatorname{Sel}_2(E)\)
gives \(s(E)\ge\operatorname{rank} E(\mathbf Q)\), so (1) implies
the rank assertion.
For every twist of a semistable curve with trivial rational two-torsion
the same image lemma gives \(S_3\), unchanged by twisting. The other
branch follows from the [two-isogeny argument](#rational-two-torsion-at-arbitrary-level). This proves the theorem.

## Cyclic cubic image

There is another source of a factor of two independent of the
deformation comparison.

**Proposition (Full Atkin–Lehner factor for real two-division).**

If \(E[2]\) is irreducible over \(\mathbf F_2\), all its points are
real and \(v_2(N_E)\ne2\), then
\[
                           v_2(m_E)\ge\omega(N_E).                     \tag{6}
\]
The same conclusion holds when \(v_2(N_E)=2\) if \(W_4\) has positive
sign.

*Proof.* Let \(W\) be the Atkin–Lehner group of order \(2^{\omega(N_E)}\).
For a modular map normalized at infinity use
[Tang §1.2, (1.1)](https://hexagonmath.org/pdf/2611.00285v1#page=3).
It follows also by comparing differentials that \(w\) acts on the
target by its eigen-sign followed by translation by the image of
\(w\infty\), a rational torsion point by Manin–Drinfeld. Positive
involutions therefore act trivially, and all negative ones act by
the same reflection. Translate the map by minus half of that
translation, possible over \(\mathbf Q\) since the torsion has odd
order. Now every element acts by its sign.

Take the geometric fibre over a nonzero two-torsion point \(T_0\).
It is \(W\)-stable. A negative element fixing a point there cannot
fix a cusp. Indeed a representative of \(W_d\) times a level matrix
has integer entries, determinant \(d>1\) and trace divisible by \(d\).
A rational eigenline would give integer eigenvalues of the same sign
with absolute values \(a,b\), so \(1/a+1/b\) is integral. This forces
\(a=b=2\) and \(d=4\), excluded for negative elements here.

An interior fixed point is imaginary quadratic by the fixed-point
equation. Its field of definition is contained in the ring class
field of conductor \(N_E f\) over the CM field, where \(f\) is the
conductor of the source CM order. Indeed [Clark–Saia, Proposition 6.1](https://arxiv.org/pdf/2212.13327#page=21)
provides a model over that field with all cyclic subgroups of order
\(N_E\) defined, including at the exceptional \(j\)-values. The
ring class field is Galois over \(\mathbf Q\) with conjugation
acting by inversion on the abelian part
([Clark §2.5, (5) and p. 16](https://arxiv.org/pdf/2212.13316#page=16)).
Its totally real Galois subextensions thus have elementary abelian
two-group. It cannot contain \(\mathbf Q(T_0)\), whose normal closure
is totally real of degree divisible by three. This contradicts
rationality of the translated map.

Every stabilizer in the fibre therefore acts trivially on the map.
Its order divides the ramification index by factorization through
the positive quotient. Multiplying by the orbit size shows each
orbit contributes a multiple of \(|W|\) to the degree. \(\square\)

**Theorem (Cyclic cubic class criterion).**

Let \(K=\mathbf Q(E[2])\) be cyclic cubic and suppose \(E\) is
semistable up to quadratic twist at 2. Let \(\ell\) count the
finite primes ramified in \(K\), \(h_K=\dim\mathrm{Cl}(K)[2]\),
and let \(\sigma\) be 1 if there is a unit with mixed real signs,
0 otherwise. Then
\[
           v_2(m_E)-s(E)\ \ge\ \ell-2-h_K+\sigma .                    \tag{7}
\]
In particular odd class number suffices for Selmer divisibility.
There is an ideal-class improvement described below.

*Proof.* The field is real. It cannot ramify at 2 by the tame
Frobenius relation. It ramifies somewhere by Minkowski, and every
ramified prime is additive by Tate uniformization. At an odd additive
prime unramified in \(K\), the curve becomes semistable by quadratic
twist. For potentially multiplicative reduction this is Tate
uniformization. For potentially good reduction the finite inertia
image on the 2-adic Tate module lies in \(1+2M_2(\mathbf Z_2)\).
Its square lies in the torsion-free level-four kernel (by successive
squaring). Determinant one forces it into \(\{\pm I\}\). The
nontrivial inertia character is the unique tame quadratic one,
so a ramified quadratic twist gives good reduction.

Untwist at all these primes and at 2 to get \(F\) with exactly
\(\ell\) odd additive primes and \(4\nmid N_F\). Use the product
of the signed odd prime discriminants and the required dyadic
character. Other local changes are unramified. Write \(r\) for the
number of odd multiplicative primes of \(F\) and \(\delta=1\)
if \(F\) is multiplicative at 2, zero otherwise. All multiplicative
primes split completely in \(K\) since their local images have
order at most two. At good 2 supersingularity is impossible by the
[local splitting field](HECKE_WATKINS_RAMIFIED_TWO.md#the-local-problems),
and the ordinary local image also has order at most two. In particular
2 splits completely.

Use the square-norm description of \(H^1(\mathbf Q,V)\) by the
even triples in the permutation module and Shapiro, as in the
[local equations](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations).
At a ramified prime the norm forces even valuation since it is
totally ramified. Good odd primes away from the twist contribute
no valuation, and good 2 without ramified twist contributes none
by flat Kummer theory and the split connected–étale sequence.
At a multiplicative prime with unramified twist the valuation
vector has at most one bit, zero at the toric coordinate and equal
at the other two. Indeed pairing with the toric point is unramified
by the norm calculation, also at 2, and the total parity is even.
An odd good prime in \(G\) contributes at most \(d_p\) bits
(zero if inert), an odd prime in \(H\) at most two in total, and
a ramified dyadic twist at most two in total. These last bounds
use just the even triples. Thus the valuation image has dimension
at most
\[
       r+\delta+\sum_G d_p+|H|+(2-\delta)\mathbf1_{h>0}.
\]
One may subtract the rank in \(\mathrm{Cl}(K)/2\) of the map
sending the allowed parity vectors to the classes of their ideal
products. Indeed a principal ideal gives zero there. For this
refinement use the actual vector spaces just described, before
the class constraint.

The kernel maps by halving the principal divisor into
\(\mathrm{Cl}(K)[2]\), with unit kernel of dimension at most
\(2-\sigma\). Dirichlet gives two norm-positive unit dimensions
modulo squares. If mixed signatures occur their cyclic translates
span the even sign plane, whereas the real Kummer image is just
a line. This proves the claimed upper bound for \(s(E)\) by addition.
On the other side (6) gives \(v_2(m_F)\ge\ell+r+\delta\).
The increments in (4) cover all twist costs, proving (7).
In fact the surplus beyond (7) includes at least
\(\sum_G(1+d_p)+2|H|+(1+\delta)\mathbf1_{h>0}\).

If \(h_K=0\) then \(\sigma=1\). Indeed, suppose all norm-positive
units are totally positive. Their three dyadic unit bits modulo
4 form a cyclically invariant subspace of the even plane. It is
totally isotropic for the dot product by Hilbert reciprocity.
The odd places pair units trivially, the real signs are positive
and the dyadic Hilbert symbol on odd units is the product of their
mod-four bits in additive notation. The plane is irreducible
under cycling and is not totally isotropic. Thus every such unit
is \(1\bmod4\) at all dyadic places. A nonsquare one gives a
nontrivial everywhere unramified quadratic extension split at
infinity (at 2 use \(Y^2+Y=(u-1)/4\)). This contradicts odd class
number by class field theory. \(\square\)

For example, consider \(y^2+xy=x^3+x^2-4x-4\).
Here \(c_4=217,\ \Delta=62^2\), so there is multiplicative
reduction with \(n_2=2\) and additive type II at 31.
The cubic \(4x^3+5x^2-16x-16\) is irreducible modulo 3 with
square discriminant over \(\mathbf Q\). For a root \(z\) of
\(g=z^3-z^2-10z+8\), substitution gives a root
\(z^2/4-z/2-2\) of the first cubic. Thus \(g\) defines \(K\).
Its polynomial discriminant is \(62^2\) and 2 splits, so the
field discriminant is \(31^2\) (the field is nontrivial and
unramified outside 31). The ideal class bound is \(2\cdot31/9<7\).
The polynomial has no root modulo 3 or 5, and \(g(-3)=2\)
makes one prime over 2 principal, hence all three by conjugacy.
This proves odd class number by hand. The conductor is \(2\cdot31^2\)
and the argument gives \(s(E)\le2\le v_2(m_E)\).

### Cyclic image with additive two of any type

A weaker variant needs no comparison at 2. Suppose \(K\) is cyclic
cubic and 2 is additive. Let \(u_i,u_s\) count the odd additive
primes inert and split in \(K\), respectively. Let \(x=1\) if
\(v_2(N_E)=2\) and \(W_4\) has negative sign, zero otherwise.
Then
\[
       v_2(m_E)-s(E)\ge
         \ell+u_i-u_s-1+\sigma-d_2-h_K-x.                           \tag{7a}
\]
Indeed work on \(E\) itself. The \(r\) odd multiplicative primes
contribute at most \(r\) valuation bits. The odd additive primes
contribute at most \(2u_s\) by norm, and 2 contributes at most
\(d_2\), which is zero for inert and two for split. The kernel
bound is unchanged. For the degree use (6), or the positive
subgroup alone if \(x=1\), giving
\(r+\ell+u_i+u_s+1-x\).

The implication \(h_K=0\Rightarrow\sigma=1\) also holds when
2 is inert. In the unramified cubic local field the space of
unit square classes has dimension four. Its Hilbert pairing
has radical the unramified quadratic line, by nondegeneracy on
all square classes and the norm characterization of that line.
The norm-one unit plane is nondegenerate. In fact the invariant
summand consists of the two rational unit dimensions by odd-degree
descent and pairs trivially with the plane by projection under
norm. The radical belongs to that invariant summand. As above, if
all norm-positive global units were totally positive, their local
image would be a cyclically invariant totally isotropic subspace
of this irreducible plane, hence zero. A nonsquare unit would give
the same unramified extension contradiction. Thus for instance (7a)
suffices at inert 2 with odd class number and no split odd additive
prime, including \(x=1\).

## Additive reduction at two

The [Dembélé–Freitas–Voight Main Theorem and Table 1](https://jvoight.github.io/articles/inertial-types-042325.pdf#page=3)
give the following list. Here \(e\) is the order of inertia in
potentially good reduction, \(n=v_2(N_E)\), and a subscript on
\(\varepsilon\) is a quadratic discriminant. The symbols for types
are theirs at 2. At odd places the unrestricted proof above includes
special twists and finite inertia of orders \(2,3,4,6\), also 12
at 3. No new inequality per odd type is needed for \(S_3\).

| Dyadic inertia | \(n\) | Type or reduction |
|---|---|---|
| Special twist | 4, 6 | Untwist to multiplicative, covered by (1) |
| \(e=2\) | 4, 6 | Untwist to good, covered by (1) |
| \(e=3,6\) | 2, 4, 6 | [\(\tau_{\rm sc,2}(5,1,3)\) and its quadratic twists](HECKE_WATKINS_TAME_TWO.md) |
| \(e=4\) | 8 | \(\tau_{\rm ps,2}(1,4,4)\) or \(\tau_{\rm sc,2}(5,4,4)\), each with or without \(\varepsilon_{-4}\) |
| \(e=8\) | 5, 6 | \(\tau_{\rm sc,2}(d,3,4)\), \(d=-4,-20\), with \(\varepsilon_8\) at 6 |
| \(e=8\) | 8 | \(\tau_{\rm sc,2}(-4,6,4)\) with or without \(\varepsilon_8\) by [DFV Proposition 6.5.1(c)](HECKE_WATKINS_WILD_TWO.md#ramified-two-division-and-realization) |
| \(e=24\) | 3, 4, 6 | \(\tau_{\rm ex,2,1}\) and its quadratic twists |
| \(e=24\) | 7 | \(\tau_{\rm ex,2,2}\) and its quadratic twists |

One cannot simply replace the modular degree at \(4\mid N_E\) by
the full congruence number. The following comparison uses a smaller
space. Fix an embedding into \(\overline{\mathbf Q}_2\) for coefficient
packets. Transport the expansions via a compatible isomorphism
\(\overline{\mathbf Q}_2\simeq\mathbf C\) as in CNS. Write \(N=N_E=2^n M\), \(M\) odd. For \(n\ge2,\ M>1\) set
\(\epsilon=0\) if \(n=2\) or some odd \(p\mid M\) is \(3\bmod4\),
and 1 otherwise. One can also set \(\epsilon=0\) if some good
\(q\equiv3\bmod4\) has odd \(a_q(E)\).

**Proposition (Congruences with fixed dyadic representation).**

Let \(D\) be a finite flat augmented quotient over \(\mathbf Z_2\)
of the full Hecke algebra at \(N\) with the eigencharacter of \(E\).
Assume that every characteristic-zero packet in \(D\) has the
same local automorphic representation at 2 as \(E\), including
the unramified parameter, and that \(n\ge2,\ M>1\). Then
\[
                        v_2(m_E)\ge e_D-\epsilon .                     \tag{8}
\]

*Proof.* Write \(e_\lambda\) for the primitive projector in \(D[1/2]\)
at the exact-level elliptic form. The corresponding factor is
one-dimensional by multiplicity one. The least \(a\) with
\(2^a e_\lambda\in D\) is \(e_D\), by the annihilator definition.
Choose a \(\mathbf Z_2\)-linear functional on \(D\) taking value 1
on this primitive integral vector. By the perfect coefficient pairing
([Agashe–Ribet–Stein §3, before Lemma 3.3](sources/agashe-ribet-stein-modular-degree-congruences.pdf))
it gives a cusp form \(Y\) with integral expansion at infinity and
elliptic projection \(2^{-e_D}f_E\). Indeed the coefficient of index
one of the projected form is evaluation at the projector. All other
summands are in the complementary newform spaces with their old
translates, since good Hecke operators separate distinct packets.
There are no old translates at 2.

We claim that \(Y\) belongs to the dualizing lattice at 2. Use
[Česnavičius–Neururer–Saha](sources/cesnavicius-neururer-saha-manin-degree.pdf)
(CNS), the proof of Lemma 4.5, (4.6.1), Corollary 4.7 and
Proposition 5.14. For \(0\le i\le n\) take the cusp represented
by \(\gamma_i=\left(\begin{smallmatrix}1&0\\2^iM&1\end{smallmatrix}\right)\).
Its width \(w_i=2^{\max(n-2i,0)}\) is a power of two. At index
\(2^j m\), \(m\) odd, the coefficient in the expansion in
\(q^{1/w_i}\) is
\[
               a_m(Y)\,B_{\pi_2}(i,j,m).
\]
Here \(B\) is the single dyadic Whittaker factor including the
weight-two and width normalization and the common phase. To see the
factorization, in the adelic Fourier expansion translate the finite
vector by \(\gamma_i^{-1}\). At every odd prime it is fixed by this
matrix since the lower left entry is divisible by the odd level.
The index \(2^j m/w_i\) differs from \(m\) by an odd-place unit,
whose diagonal matrix also fixes the vector. Thus the product of
odd factors is the one at infinity for \(m\). The normalized dyadic
Whittaker function at the odd unit \(m\) there is 1. This argument
applies to arbitrary odd old vectors by linearity in the tensor
factor away from 2. At 2 there is just the conductor new line.
The ratio of the weight factors is \(2^j/w_i\), exactly as in
the proof of CNS Lemma 4.5. This proves the formula on each
summand and hence on the combination, even with denominators.

The local bounds in the proof of CNS Theorem 4.6, specialized as
in Corollary 4.7, are uniform in \(j\ge0\) and the unit argument
of that Whittaker factor. They give \(v_2(B)\ge -n,\,i-n+1,\,0\)
for \(i=0,\,0<i<n,\,i=n\), respectively. These are precisely
(5.14.1). Applying Proposition 5.14 over
\(\mathbf Z_2\) proves the claim. Integrality of individual
normalized eigenforms alone would not justify this step.

By CNS Proposition 6.2, Remark 6.11 and Theorem 6.12(c), \(2^\epsilon Y\)
is an invariant differential on the Néron model of \(J_0(N)\) for
the first definition of \(\epsilon\). The hypothesis \(M>1\) matters
for the bound on the cokernel. Pull it back along the dual of the
homomorphism induced by the least-degree map. On the elliptic
differential \(f_E\) this pullback is \((m_E/c_E)\omega_E\) by
CNS Lemma 7.1, and it kills the other packets by good Hecke
equivariance. Integrality and \(v_2(c_E)\ge0\) prove (8).
For the additional option for \(\epsilon=0\), view \(Y\) by the
first degeneracy pullback at \(Nq\). The same cusp argument there
gives Néron integrality without loss. Trace along the second
degeneracy map gives \(T_qY\) by the defining Hecke correspondence,
integral by functoriality on Jacobians. Its elliptic projection has
acquired only the unit \(a_q(E)\). This proves the option. \(\square\)

For \(S_3\), such a \(q\) exists by Chebotarev unless the quadratic
resolvent is \(\mathbf Q(i)\), by taking a three-cycle and the
nontrivial action on \(i\). For cyclic cubic image they are always
compatible. A transitive image also implies \(M>1\). Otherwise
the cyclic case is excluded as above. In the \(S_3\) case inertia
at 2 cannot be all of \(S_3\) since wild inertia would give a
normal two-subgroup and tame inertia is cyclic. Order-three inertia
would leave the quadratic resolvent unramified everywhere finite.
For inertia of order at most two use the class-number-one argument
of the [squarefree image lemma](HECKE_WATKINS_SEMISTABLE.md#reduction-to-multiplicative-two).

### A sufficient local inequality

Here is a sufficient test for the wild \(S_3\) cases. The
[strict comparison](HECKE_WATKINS_STRICT.md#a-strict-comparison-using-a-canonical-class)
instead uses a canonical class and the new conditions at every
multiplicative prime. This forgoes the \(\sum_{Q\cup R}m_p\)
bonus and avoids the depth and exact Tor requirements at two.
Use the odd sets and depths of the comparison now for \(E\) itself.
Write \(j=\#\{q\in Q:a_q(E)=-1\}\) and put
\[
 \beta=k+u+t-j+\sum_Q m_q+\sum_R(m_p+a(p)-1)\ \ge\ \omega(M).
\]
At 2 seek a strict-frame-stable quotient \(D_2\) of the framed
cyclotomic determinant deformation ring, with no auxiliary marks,
containing the elliptic section. Require it to be flat
Cohen–Macaulay of relative dimension four and smooth at the generic
section. Write \(D_2=S_0/I\), \(S_0=\mathbf Z_2[[x_1,\ldots,x_b]]\)
centered on the section. In \(\bigwedge^{b-4}\mathbf Z_2^b\) take
the image of
\[
 \operatorname{Tor}^{S_0}_{b-4}(D_2,\mathbf Z_2)
       \longrightarrow \operatorname{Tor}^{S_0}_{b-4}
                                  (\mathbf Z_2,\mathbf Z_2).
\]
It is a rank-one lattice by the generic Koszul calculation, of
index \(2^\gamma\) in its saturation. Let \(W_2\) be the binary
reduction of the integral tangent vectors annihilating the
saturation of the span of \(dI\) at the section. The primitive
generator on the wedge line is the exterior product of a basis of
that saturated span. The space \(W_2\) has dimension four. Let \(c\)
be the codimension imposed by membership in \(W_2\) on the space
of local trace-zero cocycles whose plane class is Kummer, allowing
all scalar characters. Framing coboundaries lie in \(W_2\) by
differentiating integral conjugations.

**Proposition (Conditional dyadic test).**

Assume the indicated \(D_2\) exists and the global problem with
this factor and the odd factors above has finite special fibre and
receives an augmented full Hecke surjection satisfying the packet
hypothesis of (8). Then
\[
             v_2(m_E)-s(E)\ge 1+\beta+\gamma-c-\epsilon .             \tag{9}
\]

*Proof.* The equation count holds with \(U\ne\varnothing\).
If \(U=\varnothing\), some \(P\) must exist by the same
no-ramification-outside-two argument. Use the
[deferred tame sign count](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order),
which only needs relative dimension four at 2. Hence we have
regular parameter cuts. Apply (8) and the prime changes of (2).

In the all-new cut restore the odd cone trace equations to the
parameters. Use a primitive wedge for the saturated dyadic conormal
and the three unscaled pivot rows at each \(R\). Wedging these rows
with the parameter differentials gives a determinant \(J\).
The [top Tor comparison](HECKE_WATKINS_LOCAL_DEFECT.md#defect-of-a-determinantal-presentation)
gives \(e_B=\gamma+\sum_R a(p)+v_2(J)\). Indeed the local top
comparison images multiply, since the free resolutions tensor
over the DVR and the top kernels at the section are free. The
odd image factor is \(2^{a(p)}\) on its primitive wedge by the
explicit transverse cut there. The final Koszul complex adds just
the wedge of parameter differentials. The generic elliptic factor
is simple by the assumed Hecke surjection, so the determinant is
nonzero.

Take the tangent count of (3) before the dyadic changes, now losing
at most \(j\) at \(Q\). Require \(W_2\), costing at most \(c\),
and impose the unscaled odd rows, costing at most \(3r\).
These are the binary kernel conditions for \(J\). Consequently
\[
 v_2(J)\ge s(E)-j+(k+r+u+2)+(t+r)-1-c-3r .
\]
Addition gives (9). \(\square\)

The numerical target is \(c-\gamma+\epsilon\le1+\beta\).
For a uniform bound it suffices to reach 2 on the left. The
unrestricted local cocycle space has dimension \(7+d_2\) by
local duality, the Euler formula and the plane splitting. Thus
\(c\le3+d_2\) even without identifying the Kummer intersection.
This isolates the small-\(\beta\) cases if suitable comparisons
are obtained.

## Remaining obligations

* Audit the [strict comparison](HECKE_WATKINS_STRICT.md)
  for global \(S_3\), especially the change of residual completion,
  the trace divisions, the CM adjoint argument, the middle cusp
  and the action on the quotient of differential lattices.
* For cyclic image audit the [quaternionic proof](HECKE_WATKINS_QUATERNIONIC.md),
  particularly the cycle multiplicities, the self-twist quotient,
  the scalar tangent test, the differential of the half-trace on
  the cone and the degree-five cocycle.
* Independent review is needed for the preprint imports, the integral
  cut and Hecke direction, the twisted Selmer tests, the fixed-point
  argument and the cusp calculation. For the extensions also
  audit the sign and edge modules, lattice variation, saturated lines,
  marked propagation and integral residue on the elliptic projector.
  Check the opposite-sign flatness and reduction, half-difference
  at every cusp and split elliptic orders separately. For the
  cyclic comparison check the sign mark, the weight-zero top
  form and the orbit correction in (L2).
  No formal verification or independent replay is claimed.

## Rational two-torsion at arbitrary level

**Theorem (Rank and the two-isogeny descent).**

Suppose \(E/\mathbb Q\) has nonzero rational two-torsion. Then
\(v_2(m_E)\ge\operatorname{rank}E(\mathbb Q)\). If \(N\) is
squarefree, \(L(E,1)=0\), or at least two odd primes are additive, then
\[
 v_2(m_E)\ge \dim\operatorname{Sel}_2(E) - \dim E(\mathbb Q)[2].
\]

This follows from the [all-conductor Selmer bound](HECKE_WATKINS_UNIVERSAL_SELMER.md)
of [Theorem 14.3](../../unpublished/watkins/watkins.pdf#page=109).
The argument in §§14.4–14.6 adapts [Tang §§2–8](https://hexagonmath.org/pdf/2611.00285v1).
For [squarefree level](HECKE_WATKINS_SEMISTABLE.md#rational-two-torsion)
use four-torsion for the last parity test. Otherwise the real sign
in the two descents restricts the discriminants to be positive.
This excludes self-twists. For each Fourier coefficient the level
drops cut out an affine space. Each equation costs at most one
power of two in the character sum and supplies one in the coefficient.

For the integral step distinguish the Néron lattice of the quotient
from the invariant lattice upstairs. When \(4\nmid N\) use cusp
tests on the nodal quotient and relative duality. At additive two
first lift the sum of maps using §14.1. The lifted map can require
doubling before descent. The extra power in (H) pays for it.
If twisting can remove every odd additive prime, use (N) instead
with the least-degree Manin constants compared in (Man). Section 14.7
handles a surviving Fricke translation with at most one odd additive
prime. The sign calculation uses Rohrlich §1 and Proposition 8(ii).
The model comparison uses Agashe–Ribet–Stein §5.2 and Raynaud’s
identification of the connected Picard scheme. Neither transitive-image
argument enters the proof.

The [nonsquarefree test](../../unpublished/watkins/verification/nonsquarefree.py)
checks a relaxation of (Des) on 71,310 pinned models, taking all
odd additive primes in the twist space. It finds no violation of
the adjusted inequality, including in the rank-zero cases with
fewer than two odd additive primes. The finite check tests neither
central vanishing nor the cusp translations.
