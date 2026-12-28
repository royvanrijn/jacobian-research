# Effective arithmetic Hodge loci for polarized K3 surfaces

A Picard jump gives a primitive algebraic class. There is a second way
for the primitive Hodge group to drop. The Picard number can stay one
while the transcendental lattice acquires real multiplication. In rank
21 a single integral endomorphism detects the latter event.

The arithmetic step uses **determinant lines**. On a real multiplication
block every special orthogonal transformation fixes its volume element.
Inside the full Clifford algebra these lines contribute to ordinary
abelian endomorphisms. Projecting onto their sum and differentiating the
exterior power recovers the field trace pairing, including its integral
denominators. The geometric step uses the definite conjugate blocks to
bound lattice minima everywhere on a multiplication locus.

## Results and conventions

Let \(D\ge1\) bound the absolute degree of a number field over which
a smooth projective K3 surface has a model. Fields can vary. Fix a
complex embedding. Use geometric Picard groups, let \(T\) be their
integral orthogonal complement in \(H^2\), and set
\[
 V=T_{\mathbb Q}(1),\qquad E=\operatorname{End}_{\rm Hdg}(V),\qquad
 f=[E:\mathbb Q],\quad m=\dim_E V,\qquad
 O=E\cap\operatorname{End}_{\mathbb Z}(T).
\]
The Tate twist is suppressed in the lattice notation. The discriminant
of \(O\) uses the field trace. In particular it sees the index in the
maximal order. Use the constants
\[
 \begin{split}
 n&=2^{28},\quad g=n/2,\quad c=2\cdot3^{784},\quad
 a=\operatorname{ack}(6,g+9),\\
 W&=n^{n^2}(acD)^a,\qquad B=g^{56}W,\qquad K=7!\,W .
 \end{split}                                                     \tag{1}
\]
The arithmetic input is the geometric regular trace discriminant
theorem of Alpöge–Anonymous–Claude, project 01, in the
[retained statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
and [statement and bridge comparison](K3_UNIFORM_POLARIZATIONS.md#the-endomorphism-input).
The Ackermann function uses Mathlib's convention. All bounds below
are computable and far too large for enumeration in practice.

* At **every** Picard rank the order discriminant is polynomially
  bounded by (2). For Picard number one and \(E\ne\mathbb Q\),
  \(\operatorname{disc}O\le K^{2f}\). A generator of \(E\) in \(O\)
  has every conjugate bounded by \(7^4K^7\).
* At primitive square \(H=2d>0\), (6) gives an explicit list of
  integral tensors up to change of marking. The associated loci are
  compact in the full period quotient. Equation (10) bounds the sum
  of their projective degrees and (11) includes all Picard jumps.
* For a smooth primitively polarized family over a curve of genus
  \(p\) with \(s\) punctures and very general primitive Hodge group
  \(\mathrm{SO}_{21}\), (12) bounds the number of exceptional geometric
  parameters by an explicit polynomial times \(2p-2+s\). For Zheng's
  quartic pencil this last factor is one.

Here the exceptional condition is a strict drop from the **full**
special orthogonal group on twisted primitive cohomology. Equivalently
there is a nonscalar rational Hodge endomorphism of that cohomology.
For a Picard jump the projector onto the nonzero primitive algebraic
part works. Otherwise apply Zarhin's theorem below and the scalar
commutant of the standard representation. The technical term Hodge-maximal in
[Cadoret–Moonen, Proposition 6.2](sources/cadoret-moonen-integral-adelic-mt.pdf#page=14)
has a different meaning that applies even to K3 structures with
extra endomorphisms.

For absolute degree \(D_0\) on the **coarse** polarized moduli space
substitute \(D=3^{484}D_0\) by the frame descent in the
[K3 divisors theorem](UNIFORM_NOETHER_LEFSCHETZ.md#the-k3-list).
For models supplied over degree at most \(D_0\) use \(D=D_0\).

## The order in the full Hodge field

**Theorem (Integral Hodge orders).**

With (1), at every Picard rank one has
\[
 |\Delta_E|\le |\operatorname{disc}O|\le
 \begin{cases}
 (m!\,W)^{2f} & E\ \text{totally real},\\
 (2B(2W)^2)^f & E\ \text{CM}.
 \end{cases}                                                     \tag{2}
\]
The second case includes CM endomorphism fields of higher relative
dimension. No bound on a polarization degree is required.

*Proof.* The Hodge structure is simple. A rational Hodge summand
missing the extreme lines would be algebraic by Lefschetz \((1,1)\),
and polarizability gives complements. We use Zarhin, Theorems 1.6,
2.2.1 and 2.3.1, in the form stated in
[Cadoret–Moonen, proof of Proposition 6.2, pp. 14–15](sources/cadoret-moonen-integral-adelic-mt.pdf#page=14).
For totally real \(E\) the split group is a product of \(f\) special
orthogonal groups on the embedding spaces \(V_i\) of dimension \(m\ge3\).
The trace of a symmetric \(E\)-form gives cup product. For CM \(E\)
there is one general linear factor per conjugate pair, on a standard
space and its dual. The pairing is the trace of a Hermitian form.
In both cases the adjoint on \(E\) is complex conjugation. For transcendental
rank 21, even \(f\) is impossible and the only nonscalar possibilities are
\[
        (f,m)=(3,7),\ (7,3).
\]
For the geometry of these cases see also
[van Geemen, Theorem 2.8 and Lemma 3.2](https://arxiv.org/pdf/math/0609839#page=8)
and [Bayer-Fluckiger–van Geemen–Schütt, Theorem A and Proposition 8.3](https://arxiv.org/pdf/2401.04072v5#page=15).
Both cases occur in complex families. Their existence theorem does
not impose the arithmetic degree bound here.

### Integral denominators in exterior powers

Use the [fixed-level lift](K3_UNIFORM_POLARIZATIONS.md#one-lift-at-fixed-level)
and its [two discriminant comparisons](K3_UNIFORM_POLARIZATIONS.md#two-discriminant-comparisons).
In this construction \(T\) is primitive with pairing minus cup product
in the even unimodular rank-28 lattice \(L\). The full Clifford lattice
\(C=C(L,b/2)\), with \(x^2=b(x,x)/2\), is the integral homology
of the lift over a field of degree at most \(cD\). Put
\(R=\operatorname{End}_{\rm Hdg}(C_{\mathbb Q})\cap\operatorname{End}_{\mathbb Z}(C)\).
The first, geometric branch of `UniformEndRings` bounds the regular
discriminant by \((acD)^a\). By (3) of the comparisons, for the trace
on **homology** we have
\[
  1\le u=\left|\det(\operatorname{tr}_C(r_i r_j))\right|\le W
\]
in any integral basis of \(R\). Also \(h=|\det T|\le B\).
In divisibility arguments we keep the actual determinant \(u\) until
the final numerical estimate.

Let \(P\) be trace-orthogonal projection of \(\operatorname{End}_{\mathbb Q}(C_{\mathbb Q})\)
onto \(R_{\mathbb Q}\). Inverting that Gram matrix gives integral \(uP\).
This is projection onto the trivial isotypic summand for the
Mumford–Tate group of the lift. Indeed the trace pairing is invariant,
the fixed space is \(R_{\mathbb Q}\), and every nontrivial simple
summand pairs trivially with it. Complete reducibility here also follows
from polarizability. In particular **every rational Hodge substructure**
is preserved. After extending scalars its image is the scalar extension
of the rational fixed space. On a construction from \(V\) this is
also the invariant projection for the group of \(V\). Indeed the
image on \(V\) of the abelian Mumford–Tate group is that group,
since it contains the Hodge homomorphism and the inverse image of
the group of \(V\) already contains the abelian Hodge homomorphism.
In weight zero the Mumford–Tate and Hodge groups coincide.

For \(1\le j\le\operatorname{rk}T\) send a wedge to left multiplication by
\[
     \iota_j(v_1\wedge\cdots\wedge v_j)=
     \frac1{j!}\sum_{\pi}\operatorname{sgn}(\pi)
                     v_{\pi(1)}\cdots v_{\pi(j)}.
\]
It is a Hodge embedding, by multiplication in the endomorphism algebra
and the vector embedding of the lift. Its leading symbol in Clifford
degree \(j\) is the original wedge. Write \(\Pi_j\) for the restriction
of \(P\) in these coordinates. For an integral wedge, first apply
\(j!\,\iota_j\), then \(uP\) on left multiplications, then evaluate
at \(1\) and take the degree-\(j\) symbol. The result is integral in
\(\bigwedge^j L\) by the ordered Clifford basis, and lies in
\(\bigwedge^j V\). Primitivity of \(T\) makes that intersection
\(\bigwedge^j T\), by extending a basis. Consequently
\[
              k_j\Pi_j\ \text{is integral},\qquad k_j=j!\,u .     \tag{3}
\]
This construction works for odd \(j\) because the lift uses the full
Clifford algebra. It avoids any identification of an individual
embedding space with a rational Hodge summand.

### Recovering the trace dual

Over a splitting field write \(e_i\) for the coordinate idempotents of
\(E\). For an arbitrary matrix \(X\) on \(V\) set
\[
 x_i=\operatorname{tr}(e_i X),\qquad F(X)=\sum_i x_i e_i .
\]
This operator descends to \(\mathbb Q\). For \(a'\in E\),
\(\operatorname{Tr}_{E/\mathbb Q}(F(X)a')=\operatorname{tr}_V(Xa')\).
In particular \(F\) is **\(m\) times** the ordinary trace projection
onto \(E\). One has
\[
  F(\operatorname{End}_{\mathbb Z}(T))=O^\vee
    :=\{z\in E:\operatorname{Tr}_{E/\mathbb Q}(zO)\subseteq\mathbb Z\}.
                                                                    \tag{4}
\]
Indeed \(O\) is saturated, so every integral functional extends to
the matrix lattice, which is unimodular for matrix trace. If \(bF\)
is an integral operator, \(bO^\vee\subseteq O\), and hence
\([O^\vee:O]\le b^f\). The index equals the absolute order
discriminant. This also proves the lower bound in (2) by the square
of the index in the maximal order.

Let \(d_j X\) be the sum of the \(j\) actions of \(X\) in one slot
of a wedge. It preserves integrality. In the totally real case the
invariants of \(\bigwedge^m V\) over the splitting field are exactly
\(\bigoplus_i\det V_i\). In the multidegree decomposition, a factor
of exterior degree strictly between zero and \(m\) has no invariants.
In orthonormal coordinates a sign change on one included and one
omitted coordinate negates the corresponding coefficient. Only the
full determinant degrees remain. The projection kills the other
multidegrees. On \(\det V_i\), compression of \(d_m X\) gives the scalar
\(x_i\), since a change of block in one slot leaves the determinant
multidegree. Thus for arbitrary \(X,Y\)
\[
 \operatorname{tr}_V(F(X)Y)
  =\sum_i x_i y_i
  =\operatorname{tr}_{\wedge^m V}(\Pi_m d_m X\,\Pi_m d_m Y).        \tag{5}
\]
For example, with three blocks of size seven and \(X=e_1\), the
compressed diagonal is \((7,0,0)\), and \(F(X)=7e_1\).
For a matrix entirely off the three diagonal blocks both sides vanish
for every \(Y\). By (3) and matrix trace unimodularity, \(k_m^2 F\)
is integral. Apply (4).

### The unitary case

Pair the embeddings \(i,\bar i\) and write \(F=F_++F_-\) by taking
half the sum and half the difference of the two coordinates.
In \(\bigwedge^2 V\) the invariants are one identity line per pair
in \(V_i\otimes V_{\bar i}\simeq\operatorname{End}(V_i)\). Scalar
matrices in each general linear group exclude all other multidegrees.
The projection in the indicated summand is trace divided by \(m\)
times identity. On the identity line the compressed \(d_2 X\) is
\((x_i+x_{\bar i})/m\), since the second slot acts by its transpose
in dual bases. Hence
\[
 \operatorname{tr}_V(F_+(X)Y)
 =\tfrac{m^2}{2}\operatorname{tr}_{\wedge^2 V}(\Pi_2 d_2 X\,\Pi_2 d_2 Y).
\]
Thus \(2k_2^2 F_+\) is integral.

For the other half use the Hodge isomorphism
\(J(v\wedge w)=v w^t G-w v^t G\) onto the skew endomorphisms, with
\(G\) a cup product matrix. Under this isomorphism \(\Pi_2\) is the
invariant projection onto \(E^-\), the skew part of \(E\). Matrix
trace pairs skew and self-adjoint spaces to zero. It is nondegenerate
on \(E^-\) by the field trace, so invariance gives
\[
 F_-(X)=m J\Pi_2 J^{-1}\big((X-G^{-1}X^tG)/2\big).
\]
In wedge coordinates the argument after \(J^{-1}\) is the alternating
matrix \((XG^{-1}-G^{-1}X^t)/2\), with denominator dividing \(2h\).
It follows that \(2h k_2^2 F\) is integral. Applying (4) proves the
second line of (2), even when \(m=1\). \(\square\)

For comparison, [Schlickewei, Theorem 1](https://arxiv.org/pdf/0907.2503#page=2)
computes a rational endomorphism algebra up to isogeny for real
multiplication. Formula (5) uses the actual integral realization
to retain the order index. The [CM period argument](CM_K3_FINITENESS.md#integral-periods-from-the-discriminant)
gives a separate bound and the individual period lines when \(m=1\)
in the CM case. Its central abelian Hodge projector need not exist in
the real multiplication setting.

## Explicit detecting tensors

Let \(M=U^2\oplus E_8(-1)^2\oplus\langle-H\rangle\) with cup product
\(q\), rank \(r=21\). Let \(\mathcal D\) be one component of the
space of oriented positive two-planes, identified with period lines.
Write \(\Gamma=\widetilde O^+(M)\) for the component-preserving
discriminant kernel and \(\Gamma_3\) for its subgroup congruent to
identity modulo three. Write \(X,X_3\) for the quotients. The
[period and label description](UNIFORM_NOETHER_LEFSCHETZ.md#the-k3-list)
identifies the ample moduli space with an open in \(X\).

**Proposition (Tensor list).**

For an arbitrary integer \(K\ge1\) set
\[
 \begin{split}
 S&=7^4K^7,\qquad P_0=4^r r^r H K^{2(r-1)},\qquad J_0=(rP_0)^r,\\
 N&=2H(1+2P_0)^{231}(1+2SP_0)^{231}.
 \end{split}                                                     \tag{6}
\]
A list of at most \(N\) integral self-adjoint tensors \(A\in M^\vee
\otimes M\), taken up to \(\Gamma\), detects all rank-one periods
with nonscalar field and order discriminant at most \(K^{2f}\).
For the arithmetic assertion take \(K\) from (1). In the listed
bases \(|A_{ij}|\le S J_0\). The field is recovered as \(\mathbb Q[A]\)
at every detected Picard-rank-one point. If desired replace \(A\)
by \(fA-\operatorname{Tr}_{E/\mathbb Q}(A)I\) for a trace-free tensor.
The test for the original tensor is
\[
             A\omega\wedge\omega=0,\qquad [\omega]\in\mathcal D.
                                                                    \tag{7}
\]
A list up to \(\Gamma\) means that one tests a period in some compatible
marking. There is no bound on entries after arbitrary integral changes
of basis.

*Proof.* The trace lattice of \(O\) under its real embeddings has
covolume \(\sqrt{\operatorname{disc}O}\le K^f\) and minimum at least
one by the norm. In rank \(l\) and covolume \(v\), successive shortest
independent vectors have product of lengths at most \(l^{l/2}v\).
Indeed in orthonormal coordinates adapted to their flag, the open
box of half-widths \(\ell_i/\sqrt l\) contains no nonzero lattice
point, by the last nonzero coordinate. Half the box therefore injects
modulo the lattice. In particular a nonscalar among these vectors in
\(O\) has all conjugates at most \(f^{f/2}K^f\le S\). It generates
the field because \(f\) is prime. Self-adjointness and reality show
that (7) is necessary and sufficient for it to be Hodge. The conjugate
period line is preserved and so is their orthogonal complement.
Conversely a detected field embeds into the rank-one Hodge field, which
by the degree alternatives must equal it.

Consider all integral self-adjoint actions \(A\) with irreducible
totally real minimal polynomial of degree \(f=3,7\), all roots at most
\(S\) in absolute value. Require that exactly one real block has
signature \((2,m-2)\) and the others be negative definite. This is
necessary in (7) by orthogonality of distinct eigenspaces. Require
also
\[
 \operatorname{disc}\big(\mathbb Q[A]\cap\operatorname{End}(M)\big)
                 \le K^{2f}.
\]
It is the saturated matrix order that is tested. For each action
the periods form the type IV domain of the exceptional block in the
chosen component, of complex dimension \(m-2=5\) or \(1\).

For any plane \(z\) in this domain give \(M_{\mathbb R}\) the positive
majorant \(g_z\) obtained by reversing the sign on \(z^\perp\). We claim
\[
               \|x\|_z\ge K^{-1}\qquad(0\ne x\in M).             \tag{8}
\]
Write \(E'=\mathbb Q[A]\), \(O'=E'\cap\operatorname{End}(M)\).
Define \(y\in E'\) by
\(\operatorname{Tr}_{E'/\mathbb Q}(a'y)=q(a'x,x)\) for every \(a'\in E'\).
Its components are \(q(x_i,x_i)\) on the real blocks, each bounded
in absolute value by \(\|x\|_z^2\) by orthogonality for the majorant. Each projection
\(x_i\) is nonzero, as seen in an \(E'\)-basis. At least one block
is negative definite, so \(y\ne0\), even if \(q(x,x)=0\).
Now \(yO'\subseteq (O')^\vee\) and
\[
 1\le [(O')^\vee:yO']=|\operatorname{Norm}(y)|\operatorname{disc}O'
                 \le \|x\|_z^{2f} K^{2f}.
\]
This proves (8) on the whole domain, including points with additional
algebraic classes.

The majorant has determinant \(H\) in an integral basis. The box
argument and (8) give independent vectors of lengths at most
\(R=r^{r/2}\sqrt H K^{r-1}\). For a basis with the same flag, at
step \(i\) take a generator of the saturated \(i\)-th span modulo the
preceding saturated span. It is the \(i\)-th vector divided by a positive
integer, plus a combination of the preceding basis vectors whose
coefficients can be reduced to absolute value at most \(1/2\).
Induction gives lengths at most \(2^rR=\sqrt{P_0}\).

In such a basis record the two symmetric integral matrices
\(G=(q(v_i,v_j))\) and \(F=(q(v_i,A v_j))\).
Their entries are bounded by \(P_0,SP_0\), respectively, since \(A\)
has majorant operator norm at most \(S\). Conversely enumerate exactly
these two boxes. Keep even \(G\) of signature \((2,19)\) with the
discriminant form of \(M\), and put \(A=G^{-1}F\). Cofactors give
\(|A_{ij}|\le r! P_0^r S\le S J_0\). Check integrality and the
conditions above. The order is computed by saturating the integral
span of \(I,A,\ldots,A^{f-1}\) in the matrix lattice. Its Gram
matrix uses matrix traces divided by \(m\).

By [Huybrechts, Chapter 14, Theorems 1.1 and 1.5](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=285)
the lattice is isometric to \(M\), since the discriminant group is
cyclic and the lattice indefinite of rank 21. An integral isometry
can thus be found by exhaustive search. To cover its possible transports
modulo \(\Gamma\) allow \(2H\) choices. In detail the discriminant action
is multiplication by a unit \(b\bmod H\) with \(b^2\equiv1\bmod 2H\).
In \(U\oplus\mathbb Z v\), \(v^2=-H\), replace \(v\) by
\[
           b v+H(e+t e'),\qquad t=(b^2-1)/(2H),
\]
where \(e,e'\) are a hyperbolic pair. This has square \(-H\) and
divisibility \(H\), hence splits off with even unimodular complement
of signature \((1,1)\), isometric to \(U\) by Theorem 1.1.
The transport induces \(b\). Reflection in \(e+e'\) switches components
and acts trivially on the discriminant. This gives the required choices.
There are \(r(r+1)/2=231\) entries in each box. All the tests are
exact. These bounds concern list size and adapted coordinates, with
no running time claim. \(\square\)

For a check on the order test, let \(\theta^3-3\theta+1=0\) and
\(O_0=\mathbb Z[\theta]\). The cubic has no rational root and
discriminant 81, so it gives a totally real cubic field. On the
free abelian group \(O_0^7\) take multiplication by \(2\theta\) on each
block. The power order has basis \(1,2\theta,4\theta^2\) and index
eight in \(O_0\). The saturated matrix order is exactly \(O_0\), by
evaluation at the first copy of one. Its discriminant is 81, while the
power order has discriminant \(64\cdot81\). This checks the arithmetic
distinction independently of whether a particular quadratic lattice
admits this action.

For higher Picard ranks (2) also bounds a field generator intrinsically.
Use the real and complex embeddings together with the metric
\(\operatorname{Tr}(x\bar x)\), counting each complex pair twice.
Its covolume is \(\sqrt{|\operatorname{disc}O|}\) by the embedding
determinant, and the minimum is at least one. Take the \(f\) independent
vectors above. A combination with coefficients in
\(\{0,\ldots,\binom f2\}\) separates every pair of embeddings, since the
product of their differences is a nonzero polynomial of total degree
\(\binom f2\) and cannot vanish on that grid by interpolation. For \(f>1\)
this gives an integral generator of norm at most
\(f\binom f2 f^{f/2}\sqrt{|\operatorname{disc}O|}\).
On the primitive lattice it extends by zero on the algebraic part
after multiplication by \(h=|\det T|\), because orthogonal projection
of an integral vector lies in \(T^\vee\). For detecting the drop in
these ranks it is enough to use the much simpler primitive algebraic
vectors of the Noether–Lefschetz list. A dual vector \(v\) there gives
the integral endomorphism \(x\mapsto q(x,v)H v\) of \(M\), Hodge
exactly on its hyperplane.

## Projective degrees

Write \(\lambda\) for the positive automorphic line of weight one,
with its rational interpretation on the compactification. We give
an explicit weight on the neat quotient. This removes any need to
supply an embedding degree for a given pencil. Put
\[
 I=3^{441},\qquad w=19\cdot 2^{20}\,20!\cdot21\cdot20,\qquad
 V_H=4H^{10}\prod_{j=1}^{10}(1+|B_{2j}|),                         \tag{9}
\]
where \(B_{2j}\) are Bernoulli numbers.

**Lemma (Period embedding and area).**

On the Baily–Borel compactification \(\bar X_3\) the bundle of weight
\(w\) in (9) is very ample, and \(\int_{\bar X_3} c_1(\lambda)^{19}
\le I V_H\). For any algebraic map from a smooth connected curve of
genus \(p\) with \(s\) punctures to \(X_3\), the pullback degree of
this embedding on the completed curve is at most
\(w\max(0,2p-2+s)\).

*Proof.* The index is at most \(I\) by reduction modulo three.
The group \(\Gamma_3\) has determinant one and is neat, since its
eigenvalues at three lie in the torsion-free multiplicative group
\(1+3\overline{\mathbb Z}_3\). On the domain the canonical bundle
is the 19th power of the tautological period line with the determinant
character, by adjunction on the quadric. The character is trivial here.

Use [Mumford, Theorems 1.4 and 3.1, Proposition 3.4](https://www.dam.brown.edu/people/mumford/alg_geom/papers/1977b--HirzProp-GT.pdf#page=28)
on a smooth toroidal compactification \(Y\) with simple normal crossings
boundary \(D_Y\) and map \(\pi:Y\to\bar X_3\). The log canonical
bundle \(K_Y+D_Y\) is the pullback of an ample line bundle extending
the canonical bundle on \(X_3\), with its good invariant metric.
The Baily–Borel boundary has dimension at most one by the
[orthogonal compactification description](UNIFORM_NOETHER_LEFSCHETZ.md#the-degree-of-all-the-relevant-divisors).
Thus the ample bundle is \(K_{\bar X_3}=19\lambda\) in additive notation,
since the canonical sheaf is taken reflexively. The pair
\((\bar X_3,0)\) is log canonical. Indeed, the log canonical identity
is crepant, using a common rational top form on the interior. Any
difference of divisors would be principal and exceptional, hence zero
by normality and projectivity. The reduced boundary upstairs has
simple normal crossings. Apply [Fujino, Theorem 1.1, Remark 1.3,
1.6 and (5.3)](https://arxiv.org/pdf/1604.01845#page=2) with Cartier
divisor \(K_{\bar X_3}\), dimension 19 and coefficient 2, since
\(2K_{\bar X_3}-K_{\bar X_3}\) is ample. This proves the embedding
assertion. Compare [Jaswal, Theorem 1.6 and §4](https://hexagonmath.org/pdf/2611.00339v4#page=15)
for a smaller point-separating power.

By [Gritsenko–Hulek–Sankaran, Proposition 1.2 and §3.5,
pp. 232–233](https://ems.press/content/serial-article-files/26000#page=18),
the weight-one top intersection at neat level is twice the
Hirzebruch–Mumford volume. The volume at neat level is the downstairs
volume times the **projective** index, at most \(I\). For the stable
group of \(M=L_{2d}^{(2)}\) their expression for twice the volume is
\[
  2^{-9} d^{10}\prod_{\ell\mid d,\ \ell\ {\rm prime}}(1+\ell^{-10})
      \frac{|B_2B_4\cdots B_{20}|}{20!!}
\]
with an extra factor two at \(d=1\). This is at most \(V_H\), using
\(\prod(1+\ell^{-10})\le\zeta(10)<2\).

For the area assertion use the following coordinates, also needed
for the smaller domains. At any centre choose an isotropic generator
\(e\) of its period line with \(q(e,\bar e)=1\) and an orthonormal
negative real frame \(b_i\) perpendicular to the plane. Write
\[
 \omega(z)=e+\sum_{i=1}^{l}z_i b_i+\tfrac12(z^t z)\bar e,\qquad
 h(z)=q(\omega(z),\overline{\omega(z)})
       =1-|z|^2+|z^t z|^2/4 .
\]
Here \(l\) is the complex dimension. The projection of a positive
plane to the centre is invertible and preserves orientation in the
chosen component. For coefficients \(\alpha,\beta\) on \(e,\bar e\)
this says \(|\alpha|^2>|\beta|^2\), so normalization to \(\alpha=1\)
works throughout. Thus \(|z^tz|<2\), \(h>0\), \(|z|^2<2\).
The invariant first Chern form is
\(\Omega=-(i/2\pi)\partial\bar\partial\log h\). At the centre its
Hermitian matrix in this normalization is identity.

For a hyperbolic source lift the map from its universal disk, choosing
the centre at the image of zero. Schwarz's lemma with the ball of
radius \(\sqrt2\) gives \(|z'(0)|^2\le2\). Hence the pulled-back
\(\Omega\) is bounded by the curvature \(-1\) hyperbolic area form
divided by \(2\pi\), by moving the centre. Its integral is at most
\(2p-2+s\) by Gauss–Bonnet. A nonhyperbolic source gives a constant
map by boundedness on its universal cover.

To identify this integral with degree, extend the map of the curve to
the proper toroidal compactification. The good metric on \(K_Y+D_Y\)
restricts to a good metric on the curve. Locally each boundary
coordinate meeting the curve pulls back to \(t^a\) times a unit,
\(a>0\). Logarithmic growth bounds for the metric and its inverse
persist, and the Poincaré differentials
\(dz_i/(|z_i|\log|z_i|)\) in norm are bounded after pullback by a
constant times \(|dt|/(|t|\,|\log|t||)\). The same comparison applies
to the connection and curvature bounds in Mumford's definition.
Theorem 1.4 therefore gives the degree as the integral with no added
mass at punctures. The canonical metric on the open is the 19th power
of the period metric up to constant by invariance. Taking the power
in (9) proves the lemma. \(\square\)

**Theorem (Polynomial degree cover).**

For the list (6) the sum of degrees of its distinct reduced loci on
\(\bar X_3\), counting all lifts, is at most
\[
                  C_{\rm RM}= I N(18 w J_0^2)^5.                \tag{10}
\]
With (1), every failure of full primitive Hodge group at model degree
at most \(D\) lies in a union of proper loci of total degree at most
\[
 \begin{split}
 R_*&=B+361H,\\
 C_{\rm NL}&=10^3 I w^{18}V_H(1+R_*^{11}),\\
 C(H,D)&=C_{\rm RM}+C_{\rm NL}.
 \end{split}                                                     \tag{11}
\]
Every point of this union in ample moduli is exceptional, though it
may have large degree or be transcendental. Downstairs in any fixed
very ample weight \(w_0\) the same bounds hold with \(w_0\) in place
of \(w\). The cover describes Hodge loci by tensors, without producing
their projective equations.

*Proof.* It suffices to bound the sum of volumes of the multiplication
domains modulo the stabilizers of their **tensors**. We give the
compactness and volume argument together. Form the disjoint union of
pairs \((A,z)\) for all actions passing the intrinsic tests in the
tensor list and all their period planes. Divide by \(\Gamma_3\). This
is the disjoint union, over action orbits, of the type IV domains
modulo the centralizers in \(\Gamma_3\). These are complex manifolds
since the ambient action is free and properly discontinuous.

Every pair admits a basis with squared lengths at most \(P_0\) by (8).
For each pair of matrices \(G,F\) in (6) there are at most \(2HI\)
orbits of choices of basis in \(M\), by the same marking argument
and the level index. Thus the disjoint union of quotients is covered
by images of at most \(IN\) subsets of domains, each with a **fixed**
basis and action, cut out by these length inequalities. A single
action may need many such charts. The bound counts them over all
actions together.

In one nonempty subset centre the coordinates of the lemma at any
point of it, within the exceptional real block. In the fixed basis
the majorants at the centre and at any other point have determinant
\(H\) and trace at most \(rP_0\), so each eigenvalue lies between
\(H/(rP_0)^{r-1}\) and \(rP_0\). Hence \(g_{\rm centre}\le J_0 g_z\).
On \(\omega(z)\) the former Hermitian norm squared is at least one,
and the latter is exactly \(h(z)\). Thus \(h(z)\ge 1/J_0\).
The subset is compact. In the closed ball \(|z|^2\le2\) the condition
\(|z^t z|=2\) would force \(h=0\), as would \(|z|^2=2\) for a limit
of domain points. Inside the domain the length inequalities are closed.

The positive complex Hessian of \(-\log h\) has largest eigenvalue
at most \(1/h+8/h^2\).
Indeed \(-\partial\bar\partial h\) has matrix identity minus a
positive semidefinite matrix and \(|\partial h|\le2\sqrt2\).
Thus the Chern volume \(\int\Omega^l\) of the subset is at most
\[
      l!\,\pi^{-l}(9J_0^2)^l
            \operatorname{vol}_{\mathbb R^{2l}} B(0,\sqrt2)
      =(18J_0^2)^l .
\]
The restricted period line has exactly this metric. Passing to each
quotient can only reduce the volume supplied by a chart, by local
invariance and counting preimages. The finite compact cover proves
compactness of the disjoint union and bounds its total volume.

Each compact quotient maps by a holomorphic immersion to \(X_3\).
Its image is closed analytic, hence algebraic in the projective
compactification by Chow's theorem. The integral of \((w\Omega)^l\)
upstairs counts its degree with the generic multiplicity, at least
one, by Chern–Weil and the projection formula. This proves (10) since
\(l=1,5\). It also explains why no boundary degree is missing for
these loci.

For Picard jumps use the [Noether–Lefschetz list and degree series,
(2), (3) and (6)](UNIFORM_NOETHER_LEFSCHETZ.md).
The cutoff is at most \(R_* /(2H)\). At neat level contract directly
with \((w\lambda)^{18}\) on \(\bar X_3\), without dividing by the
level degree. The zero row of the modular transformation there bounds
the reduced union by
\[
 e^{2\pi} w^{18}\left(\int_{\bar X_3} c_1(\lambda)^{19}\right)
   \left(1+\sqrt H\left(\frac{R_*}{2H}\right)^{21/2}\right).
\]
Every component occurs with positive multiplicity on this level.
The lemma and \(e^{2\pi}<10^3\) give (11). The finite map to the
coarse quotient pulls the rational weight class back to the weight
class. Pushing down each reduced component with its positive generic
degree proves the asserted downstairs version. \(\square\)

## Exceptional parameters

**Theorem (Pencil bound).**

Let \(U\) be a smooth geometrically connected curve over a number
field \(k\), of completed genus \(p\) and with \(s\) geometric punctures.
Let a smooth projective family of K3 surfaces on \(U\) have a primitive
polarization of square \(H\) and very general primitive Hodge group
\(\mathrm{SO}_{21}\). For integer \(b\ge1\) put \(D=[k:\mathbb Q]b\).
The number of geometric parameters \(t\in U(\bar k)\) with
\([k(t):k]\le b\) and smaller primitive Hodge group is at most
\[
             w\,\max(0,2p-2+s)\, C(H,D).                        \tag{12}
\]
The term \(C_{\rm RM}\) alone suffices when counting only jumps at
unchanged Picard number. One can use the pullback degree of the period
embedding on a level cover, divided by its covering degree, in place
of the factor preceding \(C(H,D)\). At fixed \(H\),
\[
                  C(H,D)\le C(H,1) D^{28497a}.
\]

*Proof.* The family supplies models at the stated degree.
Over \(\mathbb C\) take the connected finite étale cover of \(U\)
killing primitive monodromy modulo three. If its degree is \(j\), the
log canonical degree of its base is \(j(2p-2+s)\) by Riemann–Hurwitz.
The polarized period map lifts to \(X_3\) since the monodromy fixes
the gluing to the polarization line, and preserves the component.
The lift is algebraic, for example by taking its section of the finite
pullback of \(X_3\to X\) over the algebraic coarse map. More explicitly
the graph is a component over the open where the reduction of that
finite pullback is étale, so it extends algebraically by normality.
Here one may shrink just for proving algebraicity. The actual level
cover is étale over all of \(U\).

A constant map has no exceptions. Otherwise the image avoids containment
in every component of (11) by the very general hypothesis. For each
component \(Z\) of dimension \(l\) there is a hypersurface of degree
at most \(\deg Z\) containing it and missing a chosen image point
outside it. Project generically to \(\mathbb P^{l+1}\) with centre
disjoint from the join with that point, and pull back the equation
of the projected image. On the completed covering curve these sections
are nonzero, so the sum of their zero counts is bounded by the
pullback degree times \(C(H,D)\). Each exceptional parameter contributes
all \(j\) points above it. Divide by \(j\) and apply the area lemma.
This argument includes repeated values of the parameter map, branch
points and curves running to the Baily–Borel boundary.

In (6) the \(K\)-degrees of \(P_0,S,J_0\) are \(40,7,840\).
Thus (10) has degree \(231(40+47)+10\cdot840=28497\) in \(K\).
The other term in (11) has degree at most \(11a\) in \(D\). Positivity
of the coefficients gives the asserted exponent. \(\square\)

**Corollary (Zheng quartic).**

For the smooth quartics
\[
 -x_1^4+x_1^3x_2+x_2^3x_3+x_3^3w_1
             =(27/256)^7 t\,w_1^4,\qquad t\notin\{0,1,\infty\},
\]
at most \(w C(4,b)\) geometric parameters of absolute degree at most
\(b\) have Picard number greater than one or a nonscalar transcendental
Hodge endomorphism, using the inclusive degree cutoff of Zheng's
Theorem A.

*Proof.* The [two reductions theorem ZQ1](ZHENG_QUARTIC.md#two-reductions)
supplies the smooth base and a single fibre with full group at \(t=-3\).
The hyperplane class is primitive since dividing its square four
by a nontrivial square cannot give a positive even integer. On the
universal cover, each rational endomorphism is Hodge on a closed
analytic set, by preservation of the Hodge filtration. Every nonscalar
one fails at a lift of \(-3\). There are only countably many matrices
and a proper analytic subset of a connected Riemann surface is
discrete. Thus at a very general point the commutant is scalar.
This gives the required full group by the criterion above, and
\(2p-2+s=1\). \(\square\)

There is a second route to genericity via the geometric monodromy
assertion in [Zheng, (1.1), §2 and Proposition 2.2](https://hexagonmath.org/pdf/2612.07734v1#page=7).
Indeed, the everywhere-Hodge rational endomorphisms on the universal
cover form a monodromy-stable space with a positive definite invariant
form \(\operatorname{tr}(A^\dagger B')\) by polarization. Here the cup
product adjoint agrees on Hodge maps with the majorant adjoint.
Monodromy preserves the integral lattice in the space, hence acts on
it through a finite group. Full orthogonal monodromy would therefore
force its connected Zariski closure \(\mathrm{SO}_{21}\) to fix the space
pointwise, leaving only scalars. The single-fibre proof above avoids
any monodromy or cycle input from that preprint.

## Comparison and review scope

[Zheng, Lemma 4.1](https://hexagonmath.org/pdf/2612.07734v1#page=10)
uses Cadoret–Tamagawa to obtain bounded-degree finiteness. The
corollary bounds the size of the exceptional set needed for the
quartic Hodge group. It supplies neither an identification of all
exceptional parameters nor a height cutoff. The companion cubic
fourfold and the joint exceptional set for the two pencils are outside
this corollary.

[Goel, Theorem 1.1 and Question 6.1](https://hexagonmath.org/pdf/2612.01229v1#page=25)
uses announced pure Shimura results for atypical intersections.
In Theorem 1.1(1b) the degree parameter controls the field of the
**input subvariety** and the discriminant statements concern special
closures. Here it controls the field of a **point**, and (2) bounds
its integral order. The degree estimate includes ordinary Picard jumps
of one. It gives polynomial dependence on \(H,D\) and linear dependence
on the logarithmic degree of the base for this question. It does not
replace the constants for arbitrary complex unlikely intersections,
bound heights of defining equations or produce integral similitudes
from a nongeneric basepoint.

These are internal written deductions using the cited arithmetic
theorem. There is no local replay of project 01, independent review,
formalization of the deductions or claim of priority. Independent
review should check the integral symbol in (3), the two trace
normalizations in (4)–(5), the compact chart count including markings,
the weight and volume conventions in (9)–(11), and the pullback at
punctures in (12).
