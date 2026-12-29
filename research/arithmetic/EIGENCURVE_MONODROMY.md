# Full symmetric monodromy on finite pieces of the eigencurve at two

**Theorem EM2 (Geometric monodromy).**
Work over \(\mathbb C_2\) at \(p=2\), tame level one, on even weight
space. For each
\[
           N=2^m\quad(m\ge1),\qquad\text{or}\qquad
           N=2^m-1\quad(m\ge2),
\]
there is an explicit connected strict weight affinoid \(\Omega_N\) inside
\(v_2(\kappa(5)-1)\ge3\) on which the first \(N\) cuspidal slopes
are separated from the rest. The corresponding part of the Fredholm
zero space is a connected finite étale cover of \(\Omega_N\) of degree \(N\).
Its geometric étale monodromy on the \(N\) sheets is **\(S_N\)**.
The inverse image of this part in the Coleman–Mazur eigencurve maps
isomorphically to it. Thus the covers are pieces of the weight map.

The sheets are labelled by increasing slope at one common Gauss weight.
Each of two weight paths groups them into disjoint adjacent pairs,
with different pairings on the two paths. At a given depth a whole
set of pairs can meet. We compute the permutation as the product of
the swaps for the pairs **first** meeting there. Previously joined
pairs have equal slopes but split over the completed residue field.
For \(N=2^m\) the last permutation is just \((N-1\ N)\).

This is an internal written proof. It uses the operator calculation
[G2.1](GHOST_TWO.md#the-cuspidal-fredholm-determinant), the rational
factors [BC1 (4)–(5)](BUZZARD_CALEGARI.md#triangular-factors-as-rational-functions)
and the analytic and Hecke constructions in [S2](SPECTRAL_TWO.md).
The special centres allow a direct estimate in place of the general
block induction. The circles of [EL2](EIGENCURVE_LOOPS.md) motivate
the paths. The permutations come from completed residue fields and
étale fibre functors, independently of singular homology.

For comparison, [Liu–Truong–Xiao–Zhao, Theorem 9.6, Corollary 9.7
and §9.11](https://arxiv.org/pdf/2302.07697) control Fredholm factors
of their ghost type for \(p\ge5\), with the modular corollary under
genericity hypotheses for \(p\ge11\). Factor rigidity alone would
leave the permutation group undetermined even for a connected finite
piece. [Ghitza–McAndrew, Conjecture 1.1](https://arxiv.org/pdf/1207.3480)
state Maeda's prediction for classical Hecke polynomials over
\(\mathbb Q\). EM2 concerns geometric monodromy of a varying \(U_2\)
spectrum. It gives no specialization theorem. In fact the particular
affinoids below avoid all integral classical weights.

## Two paths and a common affinoid

Write \(P(w,X)=\det(1-XU_2\mid S^\dagger_\kappa)\) for the
cuspidal Fredholm series. A root has slope \(-v(X)\). Use
\(v=v_2,\ v(2)=1\), \(v(0)=+\infty\), \(w=\kappa(5)-1\), and
\[
 Y=\frac{\log(1+w)}{2\log 5}=2Z+e,\qquad
 c_e=1-2e,\qquad b_e=2c_e+e,\qquad e=0,1 .
\]
By [G2 (18)](GHOST_TWO.md#the-two-regions-of-weight-space) the unit
\(Y\)-disc is the indicated closed weight disc. Its Gauss point is
\(o\). In chart \(e\) let \(x_e(s)\) be the Gauss point about
\(Z=c_e\) at depth \(s\), equivalently about \(Y=b_e\) at depth
\(1+s\). Both paths start at \(s=-1\) at \(o\).

For \(h\equiv e\bmod 2\), \(h\ge1\), put
\[
 q=h+e,\qquad d=v(q),\qquad E_h=1+d,\qquad t_h=2h+1 .
                                                               \tag{1}
\]
The two neighbours of \(q\) are odd, so this is the depth in
[EL2.1 (1)](EIGENCURVE_LOOPS.md#two-arms-from-the-same-simple-fibre).
Since \(t_h-c_e=2q\), the disc of depth \(E_h\) around \(t_h\)
is exactly the one around \(c_e\). This explains why two paths suffice.

Set \((S_0,S_1)=(m,m+1)\) for \(N=2^m\) and \((m,m)\) for
\(N=2^m-1\). In the unit disc impose
\[
 \Omega_N:\qquad v(Y-a)\le \min\{1+S_e,v(a-b_e)\}
       \quad(a\in\mathbb Z,\ a\equiv e\bmod 2,\ e=0,1).
                                                               \tag{2}
\]
One representative per class modulo \(2^{1+S_e}\) of the indicated
parity suffices by the ultrametric inequality. Thus we remove finitely
many open discs, obtaining a strict affinoid. It contains both paths
to depth \(S_e\). Indeed at \(x_e(s)\) the distances in its parity
are truncated at \(1+s\) and distances in the other parity have
valuation zero. Every integer is excluded by (2).

The two connected affinoids
\[
           V_e=\Omega_N\cap\{v(Y-b_{1-e})=0\}
\]
cover \(\Omega_N\) and contain \(o\). To see connectedness, from a point
\(y\) take the seminorm of \(f(Y(y)+T)\) over \(\mathcal H(y)\)
at Gauss radius \(r\) increasing from 0 to 1. This gives a continuous
path on polynomials and then on restricted series by uniform
approximation. It ends at \(o\) since translation by an integral
element preserves the unit Gauss norm. Each \(|Y-a|\) becomes
\(\max(|Y(y)-a|,r)\), preserving the defining conditions.

On \(V_e\), use chart \(e\) and put \(s=v(Y-b_e)-1=v(Z-c_e)\).
Then \(-1\le s\le S_e\) and for every integer \(a\)
\[
 v(Z-a)=\min(s,v(c_e-a)),\qquad v(2Z-(2a+1))=0.                \tag{3}
\]
The first assertion follows from (2) at \(2a+e\) in the possible
tie case. For the second, (2) prevents any gain over
\(v(Y-b_{1-e})=0\) in the opposite parity. In particular every
linear denominator used below is nonzero throughout this chart.

## Which pairs meet

**Lemma EM2.1 (Pivots and triangular entries).**
At any \(y\in V_e\), let \(C=LDR\) be the matrix of G2.1 with the
unit triangular factors and diagonal pivots \(D_i\) of BC1.
Write \(\lambda_i=v(D_i)\). These increase to infinity, allowing
equalities precisely at
\[
          \lambda_h=\lambda_{h+1}
          \quad\Longleftrightarrow\quad
          h\equiv e\bmod 2,\quad s\ge E_h .                    \tag{4}
\]
After a diagonal conjugation for \(s<0\), on each finite square
\(L,R\) are integral. The only off-diagonal entries surviving in
reduction are \(L_{h+1,h},R_{h,h+1}\) for the pairs in (4).

**Proof.**
For \(s<0\) put \(a=-s\). By (3) and BC1 (4), with \(u=i-1+e\),
\[
         \lambda_i=3i+(1-a)\lceil u/2\rceil .
\]
Indeed the \(u\) rising numerator factors have value \(-a\),
and \(\lfloor u/2\rfloor\) even offsets in the denominator
contribute \(1-a\) each. Step-two odd factors are units. In BC1
(5), for \(j=i+r>i\), the lower and upper entries have valuations
\[
 v(L_{ji})=r-v(r!)-2ar,\qquad v(R_{ij})\ge2r+ar .
\]
The lower numerator has \(3r\) variable factors of value \(-a\).
In the upper numerator the \(2r\) consecutive integers contribute
at least \(v((2r)!)=r+v(r!)\). Both rising denominators contribute
\(-ar\). Conjugate by \(\operatorname{diag}((Z^{-2})^i)\) on the
left and its inverse on the right, adding \(2ar\) to the lower
and subtracting it from the upper values. Both become strictly positive.

For \(s\ge0\), put \(V(a)=v(Z-a)\), \(b'_h=\lfloor(3h-e)/2\rfloor\).
The first pivot has valuation 3 for \(e=0\) and \(4+V(3)\) for
\(e=1\). Taking the ratio in BC1 (4) gives
\[
 \lambda_{h+1}-\lambda_h=
 2+b'_{h+1}-b'_h+
 \sum_{a=3h+e}^{3h+2+e}V(a)+\sum_{a=b'_h+1}^{b'_{h+1}}V(a)
             -2V(2h+1).                                      \tag{5}
\]
Indeed the two other negative offsets \(2h,2h+2\) in
[BC1 (13)](BUZZARD_CALEGARI.md#the-geometry-of-one-step) are even.
For \(s<1\) or \(h\not\equiv e\bmod2\), the negative cost is at most
two. Otherwise \(b'_{h+1}-b'_h=1\), the first list relative to \(c_e\)
is \(3q-1,3q,3q+1\), and the second is \(3q/2\). The gap becomes
\[
     3+\min(s,d)+\min(s,d-1)-2\min(s,d+1).                     \tag{6}
\]
This is positive for \(s<d+1\) and zero thereafter. Every other
gap is at least one, proving divergence.

Here is a direct bound for **all** longer jumps. In BC1 (5) let
\(H\) denote the product of \(2r\) consecutive factors. The extra
numerator \(M\) is integral. For \(0\le s<1\), \(H\) contributes at
least \(rs\) in the lower and \(r\) in the upper entry, against at
most \(\lceil r/2\rceil s\) in the rising denominator. The prefactor
contributes \(r-v(r!)>0\).

Suppose \(s\ge1\) and write \(\ell=\lceil r/2\rceil,\ q=i+e\),
now allowing either parity. Only odd offsets of
\((2i+1-Z)_r\) cost anything. Their costs are
\(\min(s,1+v(q+j))\) for \(0\le j<\ell\). At \(Z=c_e\) the list
in \(H\) is
\[
\begin{array}{c|cc}
     &e=0&e=1\\ \hline
 L &[i-r,i+r-1]&[i-r+2,i+r+1]\\
 R &[i-r+1,i+r]&[i-r+1,i+r].
\end{array}
\]
Each list includes \([q,q+\ell-1]\). By (3) these factors pay
all but at most one per corresponding denominator factor. The
remaining two intervals have lengths \(r,r-\ell\) or
\(r-1,r+1-\ell\). Each interval of length \(k\) pays at least
\(\lfloor k/2\rfloor\). For \(r=2j\ge2\) the sum of these two
floors is at least \(j\), and for \(r=2j+1\ge3\) it is at least
\(j\) as well. After subtracting \(\ell\), strict positivity follows
from \(r-v(r!)\ge1\) for even \(r\), and \(\ge2\) for odd \(r>1\)
by the binary digit sum formula. A zero upper entry needs no estimate.

For \(r=1\) and odd \(q\) the denominator costs one and \(H\)
pays at least one. For even \(q\), put \(d=v(q)\). The single \(M\) in each
entry is odd at \(c_e\), as is the other factor in \(H\).
The lower and upper valuations are respectively
\[
  1+\min(s,d)-\min(s,d+1),\qquad 1+d-\min(s,d+1).
\]
They vanish precisely in (4). \(\square\)

## Residual separation for the Fredholm series

**Lemma EM2.2 (The two quadratics).**
At \(y\in V_e\) the actual cuspidal slopes are the \(\lambda_i\).
Every geometric spectral root is simple. For a pair in (4) put
\[
 z_h=
 \begin{cases}
  (1+u)^{-1},\quad u=\overline{(Z-c_e)/2^{E_h}}, &s=E_h,\\
  1, &s>E_h .
 \end{cases}                                                   \tag{7}
\]
Scale the spectral variable \(X=U_2^{-1}\) by \(X=T/D_h\),
divide the series by its coefficient of \(T^{h-1}\), reduce and
strip \(T^{h-1}\). The result is
\[
                          1+T+z_h^2T^2.                        \tag{8}
\]
At \(x_e(E)\), \(2\le E\le S_e\) integral, all pairs first meeting at depth \(E\) split over
one and the same quadratic extension of \(\mathcal H(x_e(E))\),
each irreducible over the base field. All other roots there already
belong to the base field.

**Proof.**
At \(s=E_h\) the residue \(u\ne1\) by (3) at \(t_h\). In the
adjacent entries of BC1 (5) the only factor whose normalized
residue can vary is \(2h+1-Z\), occurring once in each denominator.
It equals \(2q-(Z-c_e)\), with \(v(2q)=E_h\). The non-unit
numerator factor at \(c_e\) has valuation \(d<E_h\).
In the pivot ratio \(D_{h+1}/D_h\) the same denominator appears
twice. The positive lists in (5) have valuations at the centre at
most \(d\), and the even offsets and odd step-two factors are
units. These lists follow as factors from BC1 (4) before taking
valuations, by extracting 2 from every even denominator offset.
All constant rational units reduce to 1. Thus
\[
   \overline{L_{h+1,h}}=\overline{R_{h,h+1}}=z_h,\qquad
                  \overline{D_{h+1}/D_h}=z_h^2 .               \tag{9}
\]
For \(s>E_h\) even the central denominator has constant normalized
residue, giving the second case of (7).

We justify that no other matrix entries change (8). Take finite
leading squares ending at a strict cut beyond the face. After the
possible scaling in EM2.1, conjugate \(LDR\) to \(DRL\). Dividing
row \(i\) by \(D_i\) gives the integral matrix \(RL\). Its reduction
is block diagonal by EM2.1, with determinant one on each block.
For a pair, dividing both rows by \(D_h\) instead gives the reduced
block
\[
      \begin{pmatrix}1&0\\0&z_h^2\end{pmatrix}
      \begin{pmatrix}1&z_h\\0&1\end{pmatrix}
      \begin{pmatrix}1&0\\z_h&1\end{pmatrix}.
\]
It has trace 1 in characteristic two and determinant \(z_h^2\).
A singleton reduced using its own pivot gives \((1)\).

In detail, for any block starting at \(h\) substitute \(X=T/D_h\)
in the determinant. A principal index set \(I\) has valuation bound
\(\sum_{i\in I}(\lambda_i-\lambda_h)\). To attain the minimum it
must contain every earlier index and no later block. The set of
earlier indices alone attains it, uniquely at size \(h-1\).
After division by that coefficient the earlier determinants cancel
in reduction, leaving \(T^{h-1}\) times the characteristic factor
of just the displayed block or singleton. In particular both extreme
indices attain the bound. This holds for every such truncation.
The coefficients converge in \(\mathcal H(y)\) by G2.1, since the
uniform principal-minor estimates there apply on the whole unit
disc. The normalizing coefficient has fixed finite valuation, so
the reductions pass to the limit. The bound \(v([X^j]P)\ge j(j+1)\)
of G2.1 controls the tail for every fixed scaling. The consecutive
faces so obtained cover the polygon.

For clarity, over \(H=\mathcal H(y)\) one may normalize instead by
the last coefficient of maximal norm in the scaled series. This
changes the reduction only by a unit scalar. The series is then a
monic truncation plus a tail of norm \(<1\). Division by the
truncation has quotient and remainder operators of norm at most
one. Iterating on the error from the tail, starting with the
monomial of the truncation degree, gives a monic polynomial with
that same reduction, equal to the series times a unit, as in
[EL2.3, Spectral fibres](EIGENCURVE_LOOPS.md#a-single-point-at-each-end).
Its roots are integral and its unit roots reduce to the nonzero
residual roots with multiplicity. Both (8) and the singleton
\(1+T\) have derivative 1 in reduction. Thus the unit roots are
simple and lift uniquely over any complete extension where the
residual roots are defined. A root of the original series must
have a face slope, since otherwise one term strictly dominates.

At \(x_e(E)\) the residue field is \(\overline{\mathbb F}_2(u)\)
with \(u=\overline{(Z-c_e)/2^E}\) transcendental, by reducing
fractions for the unit Gauss norm and passing to the completion.
For \(E_h<E\) the quadratic \(1+T+T^2\) has both roots in the
constant field. For \(E_h=E\), in the coordinate
\(\bar U=\overline{(Z-t_h)/2^E}=u+1\) the quadratic is exactly
\(1+T+\bar U^{-2}T^2\). The reciprocal equation becomes
\(x^2+x+\bar U^{-2}=0\). Translating by \(\bar U^{-1}\) replaces
the constant by \(\bar U^{-1}\), impossible for a rational root
because poles of \(x^2+x\) have even order.

In particular adjoin a root of
\[
                   x^2+x+(1+(Z-c_e)/2^E)^{-2}=0
\]
to \(H=\mathcal H(x_e(E))\). Its irreducible reduction gives a
quadratic field with both residual roots. Over it simple-root lifting
splits every new quadratic face. Neither lift for such a pair can
belong to \(H\), by reduction. The nontrivial automorphism therefore
interchanges both members of **every** new pair simultaneously,
fixing every other root. This argument uses a common residue
coordinate for all new pairs. \(\square\)

## Constructing the finite covers

**Proposition EM2.3 (A common cut).**
The first \(N\) ranks give a finite étale spectral cover on \(\Omega_N\),
isomorphic to its Hecke inverse image. On \(V_e\) it decomposes
into subcovers on the pairs \(\{h,h+1\}\) for \(h<N\),
\(h\equiv e\bmod2\), and the remaining singletons.

**Proof.**
For \(N=2^m\) the cut after \(N\) could first fail in chart zero
at \(1+v(N)=m+1>S_0\). For \(N=2^m-1\) it could first fail in
chart one at \(1+v(N+1)=m+1>S_1\). All cuts in the opposite
parity to a chart persist on that chart by (4).

Here are the analytic details for any of these strict cuts after
rank \(j\). We use the spectral norm on reduced affinoids and the
locality of finite and finite étale morphisms as in
[Temkin, Facts 2.2.2.3, 3.1.2.1(iii), §§4.2.2 and 4.2.5](https://arxiv.org/pdf/1010.2235).
The weight domains are strict affinoid subdomains of a smooth disc.
Write \(P=\sum f_iX^i\). At each weight choose \(b\in\mathbb Q\)
strictly between slopes \(j,j+1\) and \(\beta\in\mathbb C_2\)
with \(v(\beta)=-b\). In \(P(\beta T)\) term \(j\) strictly
dominates in Gauss norm. It still dominates on an affinoid
neighbourhood. Indeed first bound \(|f_j\beta^j|\) away from zero,
use the uniform tail bound, and then impose finitely many closed
rational bounds on the other terms relative to it, with slack at
the chosen point and a common ratio \(<1\).

Over the algebra \(A\) of this neighbourhood the normalized series
is \(T^j+g\) with \(\|g\|<1\) in \(A\langle T\rangle\). Division
by \(T^j\) and iteration on the error as above give
\(T^j-r=(T^j+g)B\) with \(\deg r<j,\ \|r\|<1,\ \|B-1\|<1\).
Consequently the zero space in \(|T|\le1\) is finite free of
degree \(j\), with algebra \(A[T]/(T^j-r)\) by monic division.
Its discriminant is a unit since all geometric roots are simple
by EM2.2. This gives finite étaleness. On overlaps the two bounds
on \(|X|\) select the same analytic domain, since there are no
roots between them in any fibre. These domains are open and closed
in the spectral restriction locally over the base, by absence of
boundary roots. Compactness gives a finite covering by such
neighbourhoods. Gluing yields the asserted finite étale cover.
Taking differences of nested open and closed prefixes gives the
pair and singleton subcovers on \(V_e\).

For the Hecke comparison use the cuspidal family of
[S2.4](SPECTRAL_TWO.md#transfer-to-hecke-eigenvalues), from
[Buzzard–Calegari, §7, Lemma 7.4](https://arxiv.org/pdf/math/0503362)
and [Buzzard, *Eigenvarieties*, Theorem 3.3, §4 and §5 through
Lemma 5.5](https://www.ma.imperial.ac.uk/~buzzard/maths/research/papers/eigenvarieties.pdf).
The first slope is positive by EM2.1 and its calculation of
\(\lambda_1\), so the Eisenstein factor \(1-X\) is disjoint.
The small-radius cusp module has property (Pr), \(U_2\) is compact,
and the commuting Hecke action includes \(U_2\). The spectral domains
just constructed are affinoid, finite flat and cut out by idempotents
over their weight affinoids. These are precisely the conditions used
in §5. The selected polynomial normalized to have constant 1 has
unit leading coefficient and is coprime to the complementary factor,
which is invertible on the selected finite domain.

More explicitly one may start on any base-changed Riesz piece of
S2.4 and restrict the base to the overlap with a weight affinoid
above. Flat base change preserves its finite Hecke image algebra.
Intersecting with the chosen prefix cuts out an idempotent in the
spectral algebra. Apply it also to the projective Riesz module and
the Hecke algebra via \(X=U_2^{-1}\). The latter summand is exactly
the image algebra on the module summand, since it is zero on the
other summand. Work on a connected base of algebra \(A\) where the
intersection has degree \(l>0\). Its projective module \(M\) has
rank \(l\) and characteristic factor equal to the polynomial of
this intersection normalized at zero. Indeed on geometric fibres
the projector selects the corresponding generalized eigenspaces,
with multiplicities given by the characteristic factor of the
original piece. In the intersection they are all simple. This proves
the rank and the polynomial identity, since \(A\) is reduced.

In fact \(A[U_2]\) is the entire centralizer here. Locally at any
maximal ideal, first choose a basis for \(M\). In the residue field
\(\mathbb C_2\) the eigenvalues are distinct, so a sum of eigenvectors,
one nonzero from each line, is cyclic by the Vandermonde determinant.
Lift that vector. Its first \(l\) iterates starting at exponent zero
form a basis over the local ring by the unit determinant test.
A commuting operator is determined by its value on this vector and
therefore is a polynomial in \(U_2\). The same basis proves there
is no relation of degree below \(l\). Since \(U_2\) is invertible
on the summand, the spectral algebra with \(X\mapsto U_2^{-1}\)
is thus the Hecke algebra at every maximal ideal, giving the
isomorphism globally. \(\square\)

## Transport to one labelled fibre

**Proof of EM2.**
Take a geometric point above \(o\) and label its fibre by increasing
slope \(3,6,\ldots,3N\). Write \(G\le S_N\) for the image of the
finite étale fundamental group of \(\Omega_N\). We claim that for both
charts and every integer \(2\le E\le S_e\),
\[
         \sigma_{e,E}=
         \prod_{\substack{1\le h<N,\ h\equiv e\pmod2\\
                           1+v(h+e)=E}} (h\ \ h+1)
                  \quad\text{belongs to }G .                  \tag{10}
\]

For a nonempty product choose a geometric point above \(x_e(E)\),
using a complete algebraically closed extension of
\(\mathcal H(x_e(E))\). An automorphism of a
separable closure of \(\mathcal H(x_e(E))\) acts on every
finite étale geometric fibre there by composition with the field
embeddings. This action is functorial. Choose a lift of the nontrivial
automorphism from EM2.2. Use
[de Jong, Example 2.8 and Theorems 2.9–2.10](https://www.numdam.org/item/CM_1995__97_1-2_89_0.pdf)
on **the connected space \(V_e\)**. There is an isomorphism between
the two fibre functors on this space. Conjugating by it and restricting
to covers pulled back from \(\Omega_N\) gives an element of the fundamental
group at the chosen point above \(o\).

Naturality for the inclusions of the EM2.3 subcovers forces the
bijection of fibres to take each pair to that same labelled pair.
Either ordering within the pair transports its swap to the same
transposition. EM2.2 gives exactly (10), including the identity on
earlier pairs. The choices of fibre-functor isomorphisms may vary
with the endpoint. All the resulting permutations act on the same
labelled fibre. This is étale transport. No ordinary loop in the
weight disc is required.

For \(N=2^m\), \(1\le h<N\), every even \(h+e\) is at most \(N\).
Only \(h=N-1\) gives \(E_h=m+1\).
Thus \(\sigma_{1,m+1}=(N-1\ N)\). Every other generator in (10)
fixes \(N\), and their subgroup is transitive on \(1,\ldots,N-1\).
Indeed each consecutive pair in this interval is exchanged by some
generator, so is in a common orbit. This includes the trivial
one-point case. Conjugating the last swap gives every \((i\ N)\),
which generate \(S_N\).

For example in degree eight the generators at depth two are
\((2\ 3)(6\ 7)\) and \((1\ 2)(5\ 6)\), at depth three they are
\((4\ 5)\) and \((3\ 4)\), and at depth four just \((7\ 8)\).
The last fibre has four pairs of equal slopes. Only the last pair
moves under the local Galois action.

For \(N=2^m-1\), put \(a=2^{m-1}\). At depth \(m\) the only
possible \(h+e\) is \(a\), so the two generators are
\((a-1\ a)\) and \((a\ a+1)\). They generate the symmetric group
on these three ranks. If we have the full symmetric group supported
on an interval of length at least three, take a boundary rank \(i\)
with exterior neighbour \(j\) and interior neighbour \(k\).
Some generator \(\sigma\) exchanges \(i,j\). Being a product of
disjoint adjacent swaps, it takes \(k\) to a rank still inside the
interval. Conjugating \((i\ k)\) by \(\sigma\) gives
\((j\ \sigma(k))\). The symmetric group thus extends to the larger
interval. Induction proves \(G=S_N\) also in these degrees.
Transitivity implies connectedness by finite étale duality. \(\square\)

## Exact controls and review scope

Run [the finite checks](check_eigencurve_monodromy.py) with
CPython 3.12.3 and python-flint 0.9.0 from the repository root.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_eigencurve_monodromy.py
~~~

For both degree families through \(m=7\), excluding degree one,
the script checks the predicted ties and the last supporting line
from the original ghost tents at every half-integral depth from
\(-1\) through \(S_e\). It uses the omitted-height bound from
[S2](SPECTRAL_TWO.md#exact-controls-and-review-scope) via the
[shared routines](check_spectral_two.py). It also computes the orbit
of one transposition under the proposed generators by conjugation.
In all 13 degrees the orbit contained every adjacent swap and had
size \(\binom N2\).

For a separate check of (8), interpolate the actual order-24
determinant as in S2 and examine every pair within ranks 1 to 8
at integral depths 2 through 3 in chart zero and 2 through 4 in
chart one whenever its slopes coincide. With \(Z=c_e+2^E U\)
and normalized coefficient reductions \(A,B,C\) at indices
\(h-1,h,h+1\), the checks test \(AC=B^2\) for older pairs and
\((1+U^2)AC=B^2\) for new ones, rejecting the opposite identity.
The quotient \(AC/B^2\) is invariant under scaling the spectral variable.
All 14 faces passed internally, with minimum omitted-minor margin
\(203/4\) by [the EL2 tail bound](EIGENCURVE_LOOPS.md#exact-checks-and-review-scope).
These computations supply finite controls only.

Separate review should check (3) at the boundary, the longer jumps
in EM2.1, the common quadratic extension and Fredholm limit in EM2.2,
the analytic and Hecke identifications in EM2.3 and naturality in
(10). The underlying operator and factorization retain their review
obligations. No independent replay, formal verification, external
review or priority claim is made.
