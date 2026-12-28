# Complementary threefolds in genus-six Jacobians

Fix a principally polarized complex abelian threefold \(A\). Write \(J=J(C)\)
with its canonical polarization. All moduli spaces below are over
\(\mathbb C\). A dagger denotes the adjoint for principal polarizations.

**Theorem G6.1 (Simultaneous prescription).** Fix nonempty analytic opens
\(U\subset\mathcal M_6\) and \(V\subset\mathcal A_3\). For every sufficiently
large **integer** \(n\) there are \(C\in U\), \(B\in V\) and embeddings
\[
 j_A:A\hookrightarrow J,\qquad j_B:B\hookrightarrow J,\qquad
 j_A^\dagger j_A=[n],\quad j_B^\dagger j_B=[n],\quad j_A^\dagger j_B=0.
\]
Addition \(A\times B\to J\) is an isogeny of degree \(n^6\). Its kernel
is the graph of an anti-isometry on \(n\)-torsion. Each embedding is a
Prym–Tyurin realization of exponent \(n\).

Both quotient maps can be transverse with their respective targets held
fixed. Both maps from the curve can be everywhere unramified and
birational onto their images after every isogeny of the target.
There are \(\gg_{A,U,V} n^{15/2}\) pairwise nonisomorphic such curves.
For **simple** \(A\) there are \(\gg_{A,U,V} n^{21}\).
For primes and \(\operatorname{End}(A)=\mathbb Z\) the latter estimate
has an elementary multiplicity proof once one has the frame count.

In fact the transverse solutions, counted by maps to \(A\), have a
local product distribution. The complement has invariant Siegel volume
and the curve has the density (6) below. For simple \(A\) the same law,
divided by \(|\operatorname{Aut}(A,\lambda_A)|\), counts distinct
curve–complement pairs. In any fixed relatively compact product with
null boundary it also counts distinct curves asymptotically. The scale is
\[
 D_n=|\operatorname{Sp}_6(\mathbb Z/n)|
    =n^{21}\prod_{\ell\mid n}\prod_{i=1}^3(1-\ell^{-2i})
    \asymp n^{21},                                               \tag{1}
\]
where \(\ell\) runs through primes. In particular \(D_p/p^{21}\to1\).

The proof uses the [fixed-frame deformation and integral criterion](PRESCRIBED_THREEFOLD_QUOTIENTS.md#fixed-homology-maps)
(TQ1–TQ2b). First we prove existence directly. Then we count the integral
gluings, transfer their distribution to moduli and remove the multiplicity.
The application to Ceresa classes at the end uses the additional hypothesis (F).

## Keeping both blocks

Use integral cohomology and order the six symplectic pairs in two blocks
\(E,F\) of three pairs. Denote the standard unimodular lattice by
\(\Lambda=E\oplus F\), and use \(\langle\, ,\,\rangle\) for its form.
Periods are positive Lagrangians in the complexification. Fix a marked
period \(a\) of \(A\) and let \(b\) vary over the Siegel space
\(\mathfrak H_3\). Write \(t(c)\) for the marked curve period and
\(\iota(b)=a\oplus b\). Put \(G=\operatorname{Sp}_{12}(\mathbb R)\),
\(\Gamma=\operatorname{Sp}_{12}(\mathbb Z)\).

**Lemma G6.2 (Integral complement).** If \(X:E\to\Lambda\) is primitive
with pairing multiplied by \(n>0\), its integral orthogonal complement
\(T\) has unimodular alternating form after division by \(n\). Every
integral similitude \(M=(X,Y)\) of multiplier \(n\) has \(YF=T\).
Such completions exist and form one free orbit under change of symplectic
basis of \(F\).

*Proof.* Put \(S=XE\). The pairing map \(\Lambda\to S^*\) is onto by
unimodularity and primitivity. It has kernel \(T\) and takes \(S\) onto
\(nS^*\). Thus \(\Lambda/(S\oplus T)\simeq(\mathbb Z/n)^6\).
Since \(S\) is saturated, \(T^\perp=S\) integrally. Interchanging
\(S,T\) thus identifies this group with the
cokernel of the pairing on \(T\), which is primitive as a kernel.
All six Smith factors are \(n\), giving the assertion about the form.
Choose an integral symplectic basis for the divided form by splitting
off successively pairs of pairing one. Conversely the columns of \(Y\)
span a sublattice of \(T\) of the same determinant, hence the whole
lattice. \(\square\)

For \(g=M/\sqrt n\) impose
\[
                        t(c)=g\,\iota(b).                       \tag{2}
\]
The two blocks are then integral Hodge maps. By
[TQ2b](PRESCRIBED_THREEFOLD_QUOTIENTS.md#connected-quotients) these
are pullbacks by connected-kernel quotients \(q,r\) with
\(qq^\dagger=rr^\dagger=[n]\) and \(qr^\dagger=0\). Conversely, given
such a \(q\), the complement of \(q^*H^1(A)\) is a Hodge structure,
and its divided form gives a principally polarized \(B\). Each basis
in G6.2 yields exactly one \(b\) and one solution of (2). In the
Jacobian \(j_B=r^\dagger\) identifies \(B\) with \(\ker q\), with
polarization the restriction divided by \(n\). Hence its isomorphism
class \(B_q\) depends only on \(q\).

The adjoint of addition via \(j_A=q^\dagger,j_B\) is \((q,r)\).
Their composite on the product is multiplication by \(n\), giving the
degree in G6.1 by duality. The kernel lies in \(A[n]\times B[n]\) and
projects injectively onto each factor, hence bijectively by its order.
It is isotropic for the product pairing since the addition map pulls the
principal form back to \(n\) times the product form. Indeed lifts of
kernel elements map to integral lattice vectors, so their pairing for
this pullback is integral. This proves the assertion about the graph.

**Local prescription.** At \(c\) put \(H=H^{1,0}(C)\). Call a
three-plane \(W\subset H\) good if multiplication
\[
           W\cdot H\longrightarrow H^0(C,2K_C)                  \tag{3}
\]
is invertible and its plane map is birational, using \(W\cdot H\)
inside \(\operatorname{Sym}^2 H\). By [TQ1](PRESCRIBED_THREEFOLD_QUOTIENTS.md#a-net-of-canonical-forms)
on a general curve the good planes contain a dense open. Taking
Hermitian orthogonal complements is a diffeomorphism of its Grassmannian.
Thus in \(U\) choose a marked curve and an orthogonal decomposition
\(H=W\oplus W^\perp\) with both planes good. For **any** \(b\) over
\(V\), choose unitary isomorphisms from the two input Hodge spaces to
these planes. Together with their conjugates they give \(g_0\in G\)
satisfying (2).

At fixed \(g_0\) the \(b\)-directions in (2) fill
\(\operatorname{Sym}^2(W^\perp)^*\) in the period tangent
\(\operatorname{Sym}^2 H^*\), with the other blocks zero.
Modulo these directions the curve derivative is dual to (3) by TQ2.
Thus the combined complex derivative in \((c,b)\) is invertible
(\(15+6=21\)). This is the transversality used for counting below.
Switching the planes gives the fixed-\(B\) assertion. Every \(g\)
sufficiently close to \(g_0\) has a unique nearby solution by the
implicit function theorem. We choose the original planes in the open
conditions of TQ1 so that both nets retain the curve-map properties
of TQ2.

The proof of [TQ2a](PRESCRIBED_THREEFOLD_QUOTIENTS.md#integral-frames-with-a-prescribed-multiplier)
hits **any open of the full group** by \(M/\sqrt n\) with first block
primitive for every large \(n\), including repeated prime factors.
G6.2 now proves existence. If the polarized \(A\) is defined over an
algebraically closed subfield of \(\mathbb C\), TQ2 descends \(C,q\)
by isolation. The connected kernel and its divided polarization descend
as well. For the latter, divisibility of the restricted polarization by
\(n\) means that it kills the \(n\)-torsion, so it factors through
multiplication by \(n\) over the same field.

## Counting primitive gluings

Let \(\mathcal P_n\subset G\) be the matrices \(M/\sqrt n\) of G6.2
in the fixed bases, including **all** choices of output basis. Normalize
Haar measure \(dg\) by \(\operatorname{vol}(\Gamma\backslash G)=1\).

**Lemma G6.3 (Primitive distribution).** For \(n\to\infty\) through all
positive integers,
\[
 \#(\Gamma\backslash\mathcal P_n)=D_n,\qquad
             D_n^{-1}\sum_{g\in\mathcal P_n}\delta_g
                         \ \longrightarrow\ dg                 \tag{4}
\]
against compactly supported continuous functions on \(G\).

*Proof.* Invert the left coset to view it as a lattice
\(L=g^{-1}\Lambda\) in \(G/\Gamma\). It is symplectically unimodular and
\[
 \sqrt n\Lambda\subset L\subset n^{-1/2}\Lambda,\qquad
 L\cap E_{\mathbb R}=\sqrt n E,\quad L\cap F_{\mathbb R}=\sqrt n F .
\]
The inclusions follow from integrality and duality, the intersections
from primitivity. In \((n^{-1/2}\Lambda)/(\sqrt n\Lambda)=\Lambda/n\)
the subgroup \(L/\sqrt n\Lambda\) has order \(n^6\), is isotropic and
meets neither summand nontrivially. It is the graph of an anti-isometry
\(E/n\to F/n\). Conversely every such graph gives an integral unimodular
symplectic lattice by inverse image, using isotropy and the index.
A symplectic basis gives \(L=g^{-1}\Lambda\) with \(\sqrt n g\)
integral by the first inclusion and both blocks primitive by the
intersections. Lattices determine left cosets exactly.

The graphs form a torsor under \(\operatorname{Sp}_6(\mathbb Z/n)\),
using a sign change on the last half of a symplectic basis as one
anti-isometry. Over \(\mathbb Z/\ell^e\), in rank \(2j\) there are
\(\ell^{2je}(1-\ell^{-2j})\) primitive first vectors and
\(\ell^{(2j-1)e}\) partners pairing to one. Split off their hyperbolic
plane and repeat on the free unimodular complement over this local ring.
Multiplication for \(j=3,2,1\) and Chinese remaindering prove (1),
including the lower bound by convergence of the Euler products.

At a prime one could now use [TQ2a, (L)](PRESCRIBED_THREEFOLD_QUOTIENTS.md#integral-frames-with-a-prescribed-multiplier)
to discard \(O(1/p)\) of the whole Hecke orbit. To see the identification,
a full Hecke coset gives a Lagrangian in \(\Lambda/p\) by the same
lattice construction without the intersection conditions. Right
multiplication acts transitively on the Lagrangians by TQ2a. For general
\(n\), sieving away a bad set at each prime need not give a vanishing
loss. Even at \(p=2\) there are \(3\cdot5\cdot9\cdot17\cdot33\cdot65
=4\,922\,775\) Lagrangians but only \(2^9\cdot3\cdot15\cdot63
=1\,451\,520\) graphs. We use invariance of the graphs themselves.

Put \(H_0=\operatorname{Sp}(E_{\mathbb R})\times
\operatorname{Sp}(F_{\mathbb R})\). The finite set of lattices above
is invariant under the block integral group. It suffices to use the
subgroup \(\Delta\) generated in each block by transvections with
parameter one along the basis vectors and their pairwise sums.
This is a closed finitely generated subgroup of \(G\), Zariski dense
in \(H_0\). Indeed integral powers give the full one-parameter subgroups
in the Zariski closure, and the corresponding squares span the symmetric
square, the symplectic Lie algebra. Thus its adjoint Zariski closure is
semisimple with no compact factor and no nontrivial bounded algebraic
quotient of the image. In fact any nontrivial such quotient retains
a nonidentity unipotent from the generators, with unbounded powers.
The centralizer of \(\Delta\) in \(G\) consists of the
independent block signs, by the two inequivalent absolutely irreducible
standard modules.

Apply [Benoist–Quint, *Stationary measures and invariant subsets of homogeneous
spaces (III)*, Theorems 1.4 and 1.7(a,b)](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n3-p05-p.pdf#page=5)
to \(\Delta\) acting on \(G/\Gamma\), a real Lie group modulo a lattice.
The invariant ergodic finite-volume homogeneous subspaces, identified
with their probability measures, form a compact space. A converging
sequence of them is eventually contained in its limit. Each individual
finite \(\Delta\)-orbit here qualifies with its uniform measure.

For any sequence of these orbits with \(n\to\infty\), let \(Z\) be a
subsequential limit. The Lie algebra of its stabilizer is
\(\operatorname{Ad}\Delta\)-stable, hence \(H_0\)-stable. In
\[
 \mathfrak{sp}_{12}=\mathfrak{sp}(E_{\mathbb R})\oplus
 \mathfrak{sp}(F_{\mathbb R})\oplus(E_{\mathbb R}\otimes F_{\mathbb R})
\]
the three summands are inequivalent irreducibles. Containing the mixed
summand forces the whole algebra. Indeed the bracket of \(u\otimes v\)
and \(u\otimes v'\) gives a nonzero multiple of the square of \(u\)
when \(\langle v,v'\rangle\ne0\), and similarly in the other block.
So if \(Z\) is proper, the identity component of its stabilizer lies
in \(H_0\), since \(G\) is connected.

There are only finitely many orbits of this identity component on
\(Z\). They are countably many Borel sets (images of a sigma-compact
Lie group), permuted transitively with equal mass by the full stabilizer,
which preserves the probability on \(Z\). On each orbit the covolume of
\(L\cap E_{\mathbb R}\) in \(E_{\mathbb R}\) is constant, taking infinity
for deficient rank. But for the gluings it is \(n^3\) in standard
coordinates. Eventual containment is impossible. Thus every such limit
is Haar probability on the entire space. This argument allows an
arbitrary choice of one orbit at each \(n\), so it applies to their
size-weighted average as well.

Finally invert back and periodize a compactly supported test on \(G\)
by left \(\Gamma\). This gives a continuous compactly supported test
on the quotient and unfolds to (4). \(\square\)

## The joint law

For each isomorphism class choose one representative curve. Count **maps**
\(q:J(C)\to A\) satisfying (Q) of TQ2b at multiplier \(n\), with no
division by automorphisms of \(A\). Count only transverse \(q\), meaning
that (3) is invertible for the image of its holomorphic forms. Write
\[
             \mu_n=\frac1{D_n}\sum_{C,q}\delta_{(C,B_q)} .
\]
This convention counts both \(q\) and \(-q\). Compact subsets see only
finitely many maps, as will also follow from the proof.

**Theorem G6.4 (Product limit).** There is a smooth nonnegative density
\(d\eta\) in curve charts, positive over a dense open, independent of \(A\),
such that
\[
                 \mu_n\longrightarrow d\eta\,d\nu_3              \tag{5}
\]
against continuous functions of compact support on
\(\mathcal M_6\times\mathcal A_3\). Here \(\nu_3\) is invariant Siegel
volume with the quotient convention below. The limit is unchanged if
one requires transversality for the complementary quotient too and the
two curve-map properties of G6.1.

To specify the normalization, give each \(\mathfrak H_j\) the invariant
Hermitian metric with the trace metric on symmetric matrices in unitary
coordinates, and write \(dv_j\) for its Riemannian volume. Write
\(K=U(6)\), with Haar probability \(dk\), and let \(c_6\,dv_6\) be
the projection of \(dg\) to \(G/K\). Integrate \(dv_3\) on the quotient
by \(\Gamma_3=\operatorname{Sp}_6(\mathbb Z)\) with stabilizers, so a
small chart is divided by the order of its stabilizer, including
\(\{\pm1\}\). This defines \(d\nu_3\). Curve densities descend with
the same convention, with trivial generic curve stabilizer.

Use unitary coordinates on the varying Hodge spaces. For a curve chart
give its tangent any Hermitian metric with volume \(dv_c\). Write
\(L_c=dt_c\) in these frames and \(I\) for the inclusion of the last
symmetric \(3\times3\) block in the symmetric \(6\times6\) matrices.
For \(k\in K\) let \(k_*\) denote its isotropy action on the period
tangent. Then
\[
 d\eta(c)=c_6\left(\int_K
       |\det_{\mathbb C}[\,L_c,\ -k_* I\,]|^2\,dk\right)dv_c .  \tag{6}
\]
Determinants use orthonormal bases. A change of orthonormal basis has
determinant of modulus one. Changing the curve metric rescales the
squared determinant inversely to \(dv_c\), and changes of unitary
Hodge frames disappear under the Haar integral. There is no assumption that the curve density is a power of
the restricted Siegel form.

*Proof.* We use the local intersection argument of
[Tayou–Tholozan, *Equidistribution of Hodge loci II*, v2, §§3.1–3.3,
especially Theorems 3.2 and 3.6](https://arxiv.org/pdf/2103.15717#page=16).
Their [Theorem 1.22](https://arxiv.org/pdf/2103.15717#page=7) assumes
one dimension at most two, used in Lemma 6.20 to compute the form.
Here the dimensions are 15 and 6. Moreover the primitive set need
only be invariant under block changes of input bases. We give the local transfer
from (4) and compute the form directly.

Work in relatively compact marked coordinate boxes for \(c,b\) with
slightly larger charts. Choose real analytic sections \(s(c),h(b)\)
in \(G\) carrying the reference period to \(t(c),\iota(b)\), respectively,
with \(h\) block diagonal. Such sections exist locally by the analytic
submersion theorem. The incidence (2) is parametrized by
\[
             \Phi(c,b,k)=s(c)k h(b)^{-1},\qquad k\in K .
\]
Each solution for a fixed \(g\) specifies exactly one \(k\). The source
and target have real dimension \(30+12+36=78\). Translate the derivative
at the point by the fixed left and right factors to the identity.
In right logarithmic coordinates it becomes
\[
        s^{-1}ds + dk\,k^{-1} - \operatorname{Ad}(k)(h^{-1}dh),
\]
where \(dk\,k^{-1}\) here denotes the differential of the group variable.
The vertical variable maps isomorphically to \(\mathfrak k\) and
the horizontal quotient has complex-linear matrix
\([L_c,-k_* I]\). Indeed the second period changes isometrically in
just the last block and the period maps are holomorphic. Haar measure
disintegrates into \(c_6\,dv_6\) and Haar probability on the fibre.
The absolute Jacobian density is consequently the integrand in (6)
times \(c_6\,dv_c\,dv_3\,dk\). Invertibility is exactly the transversality
in the proof of G6.1. In particular (6) is positive whenever TQ1 gives
one invertible net, by continuity and transitivity of \(K\).

Here are details justifying the transfer even close to critical points.
For a continuous test \(f\) supported compactly inside these charts
(including the \(k\) variable if desired), set
\[
       F_f(g)=\sum_{\Phi(z)=g,\ d\Phi_z\ {\rm invertible}} f(z).
\]
The number of regular preimages in the support is bounded independently
of \(g\). Indeed cover the support by finitely many closed boxes in
slightly larger analytic coordinates, also on \(K\). The graph restricted
to each box is definable in the restricted analytic structure
\(\mathbb R_{\rm an}\). Its fibres have uniformly bounded numbers of
connected components by the definable trivialization theorem quoted
in [§3.1, Theorem 3.2](https://arxiv.org/pdf/2103.15717#page=16).
Each regular point is isolated in its fibre. This also proves local
finiteness since \(\mathcal P_n\) is discrete and closed.

Thus \(F_f\) is bounded with compact support. Outside the compact
image of the critical points in these boxes it is continuous by local
inversion and compactness of the support. That image is Haar null by
Sard's theorem. Equation (4) applies to \(F_f\) by continuous upper
and lower approximation, or the portmanteau theorem with a compact
cutoff. Changing variables on the regular locus gives the integral
of \(f\) against the absolute Jacobian density just computed. Critical
points contribute zero to this integral. This is the unsigned count
of transverse solutions. No measure on positive-dimensional fibres
is included.

To forget the marking of \(B\), sum over the solutions with a continuous
compactly supported cutoff \(\chi(b)\) satisfying
\(\sum_{\gamma\in\Gamma_3}\chi(\gamma b)=1\) above the compact test
support in \(\mathcal A_3\). Such a cutoff is obtained by taking a bump
positive on a finite collection of lifted neighborhoods and dividing
by its locally finite periodization there, with an additional base cutoff
equal to one on the support. By G6.2 all choices of \(Y\) are related
freely by \(Y\mapsto Y\gamma\), \(b\mapsto\gamma^{-1}b\). Even a
stabilizer of \(b\) changes the columns. This counts each \(q\) once
and integrates to precisely \(d\nu_3\). In particular dropping the
central signs only on the period side would give a factor-of-two error.

On the curve side first use injective automorphism-free charts. In a
finite local deformation chart with group \(P\), division of the sum
upstairs by \(|P|\) counts the maps at a curve with weight
\(1/|\operatorname{Aut} C|\). The nontrivial stabilizer locus is a
proper analytic subset, hence null for the limit upstairs, and
\(|\operatorname{Aut} C|\le |P|\) there. Its contribution on compact
sets tends to zero even with unit weights. Partitions of unity now give
(5). Finally the bad nets can be enclosed in the complement of the
dense algebraic open of TQ1. For a general curve this complement is
null on the Grassmannian, and remains null under orthogonal complementation
and pullback to \(K\). The resulting closed bad set in compact chart
supports has zero limiting mass by the transfer with \(k\) retained.
This proves the last assertion. \(\square\)

In particular for relatively compact nonempty opens \(U,V\) with
volume-null boundaries the number of maps is
\((\eta(U)\nu_3(V)+o(1))D_n\). Under uniform sampling of those maps
the two moduli points converge in law to the **independent** normalized
restrictions of these measures. Every nonempty open product contains
such a smaller product. For an arbitrary \(A\) use the packing argument
of TQ2b on one such marked curve box. The unitary three-frames have
real dimension 27 and distinct normalized integral pullbacks are
separated by \(n^{-1/2}\) in matrix coordinates, so the multiplicity
is \(O(n^{27/2})\). This proves the \(n^{15/2}\) count in G6.1.

## Multiplicity at one curve

**Proposition G6.5 (Prime bound).** Suppose \(\operatorname{End}(A)=\mathbb Z\).
On any smooth genus-six curve there are at most four homomorphisms
\(q:J\to A\) with \(qq^\dagger=[p]\) for an odd prime \(p\), counting
signs and allowing disconnected kernels.

*Proof.* The endomorphism hypothesis implies simplicity by complete
reducibility. The free abelian group \(\operatorname{Hom}(J,A)\) has rank
at most two by the isogeny decomposition, since each copy of \(A\)
uses three dimensions. Write
\[
           xy^\dagger=[(x,y)]_A,\qquad Q(x)=(x,x).
\]
This pairing is integral and symmetric by adjunction and positive
definite by the Hodge metrics (equivalently take the normalized trace
of \(xx^\dagger\)). The quadratic value is the multiplier, while the
threefold endomorphism \([Q(x)]\) has degree \(Q(x)^6\).
The lattice cannot represent 1. Such a map splits off \(A\) as a
principally polarized direct factor by its adjoint and the complementary
projection \(1-q^\dagger q\). A product has reducible theta divisor,
whereas the Jacobian theta divisor is a translate of the irreducible
image of \(\operatorname{Sym}^5 C\).

Only rank two needs consideration. Its Gram determinant \(\Delta\)
is an integer greater than one. In fact a shortest vector of norm
\(a\ge2\) is primitive. Complete it to a basis and reduce the off-diagonal
entry to absolute value at most \(a/2\) by a shear. Then
\(\Delta\ge3a^2/4\). Suppose \(p\) is odd. A representation has nonzero
reduction modulo \(p\) since \(p^2\nmid p\). If \(Q\bmod p\) is nonzero, its projective
zero set consists of at most two lines. Two independent representatives
\(x,y\) on the same line would have
\[
            p^2\ \ge\ p^2-(x,y)^2
            =\Delta\,\det(x,y)^2\ \ge\ \Delta p^2,
\]
an impossibility. Each line therefore contributes at most one sign pair.

If \(Q\bmod p=0\), the entire Gram matrix is divisible by \(p\)
since \(p\) is odd. In the divided integral lattice the representatives
are unit vectors, mutually orthogonal up to sign by integrality and
strict Cauchy–Schwarz. This gives at most four again.
At \(p=2\) a bound of six follows since all representatives are
shortest vectors, with angle at least \(\pi/3\) between any two
distinct ones by taking their difference. \(\square\)

**Corollary G6.5a (Elementary multiplicity route).** For \(\operatorname{End}(A)=\mathbb Z\)
and all sufficiently large primes \(p\), at least \(c_{A,U,V}p^{21}\)
distinct curves satisfy G6.1 at \(n=p\), for some \(c_{A,U,V}>0\).

*Proof.* Apply G6.5 to the prime frame count of TQ2a.
Take the full open about \(g_0\) used in G6.1, with both quotient
projections of \(G\) injective there. At genus six TQ2a gives
\(\gg p^{21}\) distinct first blocks there. The curve chart can be
chosen injective, so division by four suffices. This argument uses
neither G6.3–G6.4 nor the next theorem. \(\square\)

## Forgetting the map

**Theorem G6.6 (Distinct curves for a simple target).** Let \(A\)
be simple, with arbitrary endomorphism ring. Outside one proper
closed algebraic subset of \(\mathcal M_6\) depending on \(A\), any
solution has \(\operatorname{Hom}(B_q,A)=0\). At such a curve all
solutions of the same multiplier are obtained from one by the free
action of \(\operatorname{Aut}(A,\lambda_A)\), with the same complement.
Consequently (5) holds for the sum over distinct transverse
\((C,B_q)\), each counted once, with right side divided by
\(|\operatorname{Aut}(A,\lambda_A)|\). In particular for the windows
of G6.4,
\[
 \#\{C\in U:\exists\ \text{transverse }q,\ B_q\in V\}
     \ \sim\ \frac{D_n}{|\operatorname{Aut}(A,\lambda_A)|}
                       \eta(U)\nu_3(V).                          \tag{7}
\]
The two additional net conditions of G6.4 are allowed here too.

*Proof.* If \(\operatorname{Hom}(B_q,A)\ne0\), simplicity and equality
of dimensions imply \(B_q\sim A\), hence \(J\sim A^2\). These
Jacobians lie in the **generalised** Hecke orbit of the point \(A^2\)
of \(\mathcal A_6\). Indeed any rational Hodge identification conjugates
the Mumford–Tate group of \(A^2\) to that of \(J\). The latter lands
in the ambient symplectic similitude group by the polarization of
\(J\). Thus the conjugation restricted to the former group is a
rational morphism carrying the Hodge homomorphism to the one for
\(J\), as in [Richard–Yafaev, *Height functions on Hecke orbits*,
v3, Definitions 2.1–2.2](https://arxiv.org/pdf/2109.13718#page=7).
The identification need not preserve the product polarization.

By [Richard–Yafaev, *Generalised André–Pink–Zannier conjecture for
Shimura varieties of abelian type*, Theorem 1.3](https://doi.org/10.1007/s10240-025-00154-4)
a subvariety of a Shimura variety of abelian type meeting a single
generalised Hecke orbit densely in the Zariski topology is a finite
union of weakly special subvarieties. This applies to Siegel moduli
and permits any complex starting point.

The irreducible Torelli closure in \(\mathcal A_6\) cannot be such a
union. Its dimension is 15, whereas a Hodge generic weakly special
subvariety here is either a point or the whole 21-dimensional space.
Indeed the generic Mumford–Tate group of the curve variation is
\(\operatorname{GSp}_{12}\). The monodromy contains a finite-index
subgroup of the integral symplectic group, which normalizes the
generic group. Bracketing the generator of the noncentral Hodge
circle with \(\mathfrak{sp}_{12}\) gives a nonzero subspace. By
normalization the ideal it generates in that simple algebra lies
inside the generic Lie algebra. The weight gives the center, as in the pure part of [TQ4](PRESCRIBED_THREEFOLD_QUOTIENTS.md#the-mixed-input-and-the-generic-dimension).
In the description of a weakly special subvariety by a Shimura
subdatum with some adjoint factors fixed, Hodge genericity forces
the full datum and the adjoint group is \(\mathbb Q\)-simple.
This proves the claim. Pulling back the closure of the exceptional
intersection under Torelli therefore gives a proper closed subset.

Off it any other map \(q':J\to A\) kills \(B_q=\ker q\) and thus
factors **integrally** as \(u q\) for \(u\in\operatorname{End}(A)\).
Equality of multipliers gives \(uu^\dagger=1\), making \(u\) a
polarized automorphism. Conversely these automorphisms preserve the
conditions, act freely by surjectivity, and form a finite group by
integrality and compactness in the Hodge metric.

On compact windows (5) assigns asymptotically zero normalized mass to
the exceptional curves by absolute continuity and closedness. Their
pair and curve counts are bounded by the map count there, even if the
multiplicities grow. This proves the asserted limit and (7), finishing
G6.1. For \(\operatorname{End}(A)=\mathbb Z\) the denominator in
(7) is exactly two. \(\square\)

## Ceresa classes

**Corollary G6.7 (Independence in fixed windows, conditional).**
Fix \(m\ge1\) and assume the [unmarked point estimate (F)](PRESCRIBED_THREEFOLD_QUOTIENTS.md#the-mixed-input-and-the-generic-dimension)
for \(g=6\) and this \(m\). For any principally polarized \(A\), sample
one transverse solution independently and uniformly by maps in each
of \(m\) relatively compact open products \(U_i\times V_i\) as in G6.4,
all with the same multiplier \(n\). With probability tending to one
the curves are distinct and their pushed Ceresa classes in
\(\operatorname{Griff}^2(A)_{\mathbb Q}\) are linearly independent,
even for **any** one surjection onto \(A\) per selected curve. The
assertion includes the full injectivity of (5) of TQ5. For simple \(A\)
one can sample uniformly by distinct curves instead.

*Proof.* Take the product of the normalized restrictions from G6.4,
or G6.6 for simple \(A\). Their limiting curve marginals are absolutely
continuous. The diagonals and the closed exceptional subset of
[TQ5](PRESCRIBED_THREEFOLD_QUOTIENTS.md#the-common-target) have product
measure zero. Weak convergence and TQ5 prove the assertion. Thus in
arbitrary prescribed opens one can also choose independent classes with
the specified complements for every sufficiently large integer, by
first shrinking the opens. \(\square\)

**Corollary G6.8 (Nonsimple targets under (F)).** The distinct-curve limit extends
to every \(A\) assuming (F) for \(g=6,m=2\).

*Proof.* For nonsimple \(A\) the
pure flag orbit of \(A\) has dimension at most \(N_1+N_2=4\), by a
rational polarized splitting. Call a curve exceptional if some solution
has \(\operatorname{Hom}(B_q,A)\ne0\). Its complement then contains up
to isogeny a simple factor of \(A\) of dimension at least one, by
complete reducibility. In a pair of exceptional curves the flags on
these factors are determined by the common \(A\)-flag via Hodge maps.
The remaining complement in each \(B_q\) has at most \(N_2=3\) flag
parameters. More explicitly the rational splittings and identifications
are Hodge tensors in the pair, using a copy of \(A\) from the first
curve. The joint pure orbit therefore has dimension at most \(4+2\cdot3=10\).
By TQ4 the mixed orbit has dimension at most \(10+2b_6<12+2b_6=e(X)\).
Thus (F) puts the square of the exceptional set in a proper algebraic
subset after passage from level as in TQ5. Its own closure is proper.
The factorization and counting argument of G6.6 now applies. \(\square\)

## Scope and review

The geometric and counting results through G6.6 are unconditional.
The limit counts isolated transverse maps, with separate control of
multiplicity for simple targets. We have no estimate here for escape
towards the boundary of the two moduli spaces, no rate of convergence,
and no unconditional distinct-curve asymptotic for nonsimple targets.
G6.7 concerns linear independence at fixed tuple size. It gives neither
a rank growth rate nor a distribution on the Griffiths group.

These are internal written proofs. Independent review should check
the two lattice conventions in G6.2–G6.3, the stabilizer and covolume
argument for finite orbits, the incidence Jacobian and marking weights,
the generalised Hecke orbit in G6.6 and the use of (F) separately.
No priority, independent verification or formalization is claimed.
