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
spectrum. The affinoids (2) avoid all integral classical weights.
[EM3](#reaching-classical-weights) extends the same covers to
\(k=12N+4\) for \(N=2^m\) and \(k=12N+10\) for \(N=2^m-1\).
There it realizes a single arithmetic transposition for \(m\ge2\).
Full arithmetic monodromy remains a separate question.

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
One representative per class modulo \(2^{2+S_e}\) of the indicated
parity suffices by the ultrametric inequality. The extra digit
matters because the deleted discs are open. At the cap, centres
differing by \(2^{1+S_e}\) give distinct discs. Thus we remove finitely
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

## Reaching classical weights

**Theorem EM3 (Classical fibres and inertia).**
For either degree of EM2 write
\[
 M=2^m,\quad N=M-e\ge2,\quad e\in\{0,1\},\qquad
 k_*=12N+4+6e .
\]
There is a connected strict affinoid \(\Omega_N^+\supset\Omega_N\)
containing \(k_*\) on which the first \(N\) cuspidal slopes remain
separated from the rest. The degree-\(N\) finite étale cover of EM2
extends there, still isomorphic to its Hecke inverse image, still
with geometric group \(S_N\). At \(k_*\) its sheets are precisely the
smaller-slope stabilizations of **all** the level-one cusp eigenforms.
In particular for \(N=2^m\) the last selected slope is \(4N\) and
the first omitted one at \(12N+4\) is \(6N+1\).

For \(m\ge2\) the classical \(T_2\) polynomial is squarefree. Over
\(\mathbb Q_2\) it has \(2-e\) linear factors, one ramified quadratic
and \(M/2-2\) unramified quadratics. Inertia at two acts by a single
transposition on its roots. For \(N=2\) both roots are rational over
\(\mathbb Q_2\).

The extension also contains \(k_*+16M l\) for every integer \(l\ge0\).
There it selects the smaller-slope stabilizations for the first \(N\)
level-one ranks. The same local factor counts apply to these ranks.
For \(l>0\) the level-one dimension is larger.

For \(m\ge2\) three events must be distinguished. At the end of one of the
paths, one last pair acquires equal slopes. Moving another binary
digit makes its two normalized eigenvalues equal **in reduction**.
The actual double roots occur at two nonintegral weights. We locate
them to sufficient precision to retain every rational unit in the
last coordinate.

For comparison, [Buzzard–Calegari, Conjecture 1 and Theorem 1](https://arxiv.org/pdf/math/0311364)
give a level-one polygon prediction for even \(k\ge12\) and a
weight-zero theorem, respectively.
[Bergdall–Pollack, Definition 2.1 and Conjecture 2.5](https://arxiv.org/pdf/1611.03804)
give the tent multiplicities and predict the cuspidal polygon also
at two in tame level one. Even the full polygon leaves the two
roots on a repeated slope to be separated. Here the internal block
bounds of BC1 give the extra precision for the Fredholm determinant.

### The enlarged affinoid

Use chart \(e\) corresponding to the degree above, so \(S_e=m\).
Put
\[
 t=c_e+M,\qquad K=c_e+3M=3N+1+e,\qquad
 U=(Z-t)/M,\quad V=U/2,\quad r=v(U).                          \tag{11}
\]
Then \(k_*=4K+2e\) corresponds to \(V=1\). At \(x_e(m)\) both
\(Z-c_e\) and \(Z-t\) have valuation \(m\). The direction \(r>0\)
at this point is the deleted open disc about \(2t+e\) in \(Y\).
In (2) drop just the conditions with
\(a\equiv 2t+e\bmod 2^{m+2}\) in this parity. Their union of
excluded discs is precisely \(r>0\). All other conditions hold there
by the ultrametric inequality. In their place impose
\[
                     r\le1,\qquad v(V^2+1)\le1 .               \tag{12}
\]
This defines \(\Omega_N^+\). Both inequalities already hold on
\(\Omega_N\). The extra domain before the second deletion, including
its outer boundary where it meets \(\Omega_N\), is
\[
             \mathcal A:\quad 0\le r\le1,\quad v(Z-c_e)=m .
\]
At \(r=0\) these are exactly the directions with both distances
truncated at depth \(m\), as in (3). For \(r>0\) the second equality
is automatic. The second deletion in (12) is one open disc over
\(\mathbb C_2\). Indeed for \(\iota^2=-1\), \(v(2\iota)=1\) gives
\(v(V^2+1)>1\) exactly when \(v(V-\iota)>1/2\).
Consequently both the enlarged domain and its chart obtained as for
\(V_e\) are strict affinoids and connected by the increasing-radius
argument after (2). All odd rational integers \(V=1+2l\) satisfy
\(v(V^2+1)=1\).

### The cut and the moving slopes

**Lemma EM3.1 (One varying tent).**
At \(x_e(m)\) write \(H_j=\sum_{i=1}^j\lambda_i\), \(H_0=0\).
Let \(f_j=[X^j]P\). On \(\mathcal A\), for \(0\le j\le N\),
\[
 \begin{split}
 v(f_j)&=H_j+rT_j,\\
 d&=\lfloor(t-e)/3\rfloor,\qquad
 T_j=\max(0,\min(j-d,t-1-d-j)).
 \end{split}                                                   \tag{13}
\]
The lower polygon has singletons at \(N\) and also at \(1\) if
\(e=0\). Its other blocks through \(N\) are precisely
\([i,i+1]\) for \(1\le i<N,\ i\equiv e\bmod2\). The slope of any
block is the mean of the corresponding increments in (13).
Throughout the **whole** direction \(r>0\), even beyond (12),
\[
         s_N=4N+e,\qquad s_{N+1}\ge4N+e+2                     \tag{14}
\]
for the ordered Fredholm slopes.

**Proof.**
At depth \(m\) all these pairs have met by (4). The next gap is
two by (6) at \(h=N\). The gap at each opposite-parity cut is
at least four. In (5) the constant is four, each positive list
has an odd offset, and the negative cost is two. EM2.2 gives
\(v(f_j)=H_j\) here even at pair interiors by the nonzero trace.

Take the Gauss valuation about \(t\) at depth \(m+r\),
\(0\le r\le1\). By [BC1 (11)](BUZZARD_CALEGARI.md#refining-the-weight-disc)
the only possible variable offset through rank \(N\) is \(t\).
Indeed the offsets are positive, at most \(3N+e-1<K\), and
variation requires congruence to \(t\bmod 2M\). The preceding
representative \(t-2M\) is negative and the next is \(K\).
The multiplicity in the partial product is \(T_j\) by
[G2 (21)–(22)](GHOST_TWO.md#matching-the-ghost-ratios), or by
counting the positive and negative occurrences in BC1 (11).
Thus the **pivot** heights are \(H_j+rT_j\). All later partial
sums are at least \(H_j\), since every offset has nonnegative
multiplicity in a partial product by the same count.

Here \(T_N=T_{N-1}=0\). The last pivot has the same valuation
as at \(K\), since the only changing factor in this range is at
distance of valuation \(m+1\) from \(K\). In
[BC2 (20)](BUZZARD_SLOPES.md#from-factorials-to-digit-sums)
take \(i=N,\ x=1,\ n=M,\ b=M+1\). The digit sums give
\(\lambda_N=4N+e\), as \(\sigma(3M+1)=3\).

For \(m\ge2\) set
\[
                       h=M/2-e,\qquad t=2h+1 .
\]
Then \(d<h\), and \(d\) has parity opposite to \(e\)
(use \(M\equiv 2,4\bmod6\)). The same parity holds at \(2h-d\).
Thus the added increments are \(+r\) on \(d<i\le h\),
\(-r\) on \(h<i\le 2h-d\), and zero elsewhere. Every old pair
translates together except \([h,h+1]\), whose increments now
lie \(r\) above and below their mean \(\mu=\lambda_h\).
Hence these blocks satisfy the initial-sum inequalities and
consecutive means differ by at least \(4-2r\ge2\), including
at the outside cuts within the prefix. The tail stays above the
line from rank \(N\) of slope \(4N+e+2\). This proves the claimed
grouping of the Gauss pivots. For \(M=2,\ e=0\) the tent vanishes
and both ranks are singletons.

We need the **actual coefficients** at depth \(m+1\), including
the middle one of the exceptional pair. Write \(w_*\) for this Gauss
valuation, with residue variable \(\bar V\), and \(A_j=H_j+T_j\).
We prove
\[
       w_*(f_j)=A_j,\qquad
       \overline{2^{-A_j} f_j}=\bar V^{T_j}\quad(0\le j\le N). \tag{15}
\]
For \(m\ge2\) we also prove, in Gauss valuation,
\[
 \frac{f_h}{2^\mu f_{h-1}}\equiv 2V,\qquad
 \frac{f_{h+1}}{2^{2\mu} f_{h-1}}\equiv -1\pmod4 .            \tag{16}
\]

### The middle coefficient modulo four

Use [BC1 (12)](BUZZARD_CALEGARI.md#refining-the-weight-disc)
at \(w_*\), on leading squares ending at block ends past \(N\).
As in [S2.3](SPECTRAL_TWO.md#the-quadratic-over-the-residue-function-field),
conjugation leaves \(\operatorname{diag}(B_I)W\), where
\(B_I=L_{II}D_I R_{II}\) and \(W=\mathcal R\mathcal L\) is the
product of the exterior unit block triangular matrices. All entries
are rational functions over \(\mathbb Q_2\) at an integral depth,
so strict off-block positivity in BC1 gives divisibility by two.
In particular
\[
           W\equiv 1\bmod 2,\qquad W_{II}\equiv 1_I\bmod4 .
\]
A return to the same block requires two off-block entries.
Each \(B_I\) has entry valuations at least its mean and determinant
valuation exactly its size times the mean.

At a block end \(j\le N\), the leading principal minor alone
contributes in reduction after division by \(2^{A_j}\).
Its reduction is that of \(\prod_{i\le j}D_i/2^{A_j}\), namely
\(\bar V^{T_j}\). Indeed the only nonconstant normalized linear
factor in this product is \(Z-t=2M V\), with the multiplicity just
counted. All rational unit constants reduce to one.

For a pair \(I=[i,i+1]\) let \(t_i=2i+1,\ E=1+v(i+e)\).
Here \(i+e\) is even and \(i>d_{t_i}=\lfloor(t_i-e)/3\rfloor\).
We use the following expansion, with \(J\) the two by two reversal,
\[
 \frac{B_I}{D_i}=\frac{\gamma_i}{Z-t_i}J+
                   \begin{pmatrix}1&0\\0&0\end{pmatrix}+R_i,
 \qquad v(\gamma_i)=E,\qquad w_*(R_i)\ge1 .                  \tag{17}
\]
To see this, [BC1 (7)–(10)](BUZZARD_CALEGARI.md#what-survives-at-a-pole)
give a scalar times \(J\) for \(B_I(t_i)\) and a simple zero
of \(D_i\). The cost in (7) there is \(E\) since the three integers
are \(i+e-1,i+e,i+e+1\). The only possible integral poles of
\(B_I/D_i\) come from the two adjacent entries and \(D_{i+1}/D_i\),
so are among \(t_i,t_i\pm1\) by BC1 (5), (13). After subtracting
the displayed polar term the remainder is regular on
\(v(Z-t_i)>E-1\). At depth \(E-1\) about \(t_i\) the two triangular
entries have valuation at least one, and the pivot ratio has valuation
two by EM2.1, since this Gauss point is \(x_e(E-1)\). The polar
term also has valuation one. The bottom right entry of the quotient
is the product of those entries plus the pivot ratio. These bounds
give the assertion for \(R_i\) at depth \(E-1\) and hence at \(w_*\),
since \(v(t-t_i)\ge E\). This is the pair calculation behind
[QF4 (18)](BUZZARD_FIELD_DENSITY.md#a-repeated-factor-that-forces-ramification)
with the depth allowed to vary.

For \(i\ne h\), \(E<m\) and \(v(t-t_i)=E\). Thus (17) reduces
to \(J+\operatorname{diag}(1,0)\), of trace one. At size \(i\)
the terms of minimum row cost include all earlier rows and one
of the two rows in \(I\). Their sum in reduction uses this trace
times the normalized \(D_i\) and the earlier block determinants.
This proves (15) at the ordinary pair interiors.

For \(i=h\) we have \(E=m\). The first pivot has valuation
\(\mu+1\) and \(D_h/2^{\mu+1}\) reduces to \(\bar V\), by the
increment \(T_h-T_{h-1}=1\). Consequently
\[
  2^{-\mu}B_I\equiv aJ+\operatorname{diag}(2V,0)\pmod4,\qquad
  a=\frac{D_h}{2^{\mu+1}}\frac{\gamma_h}{M V}\equiv1\bmod2 .
\]
The trace is \(2V\bmod4\) and the determinant is \(-1\bmod4\)
since \(a^2\equiv1\bmod4\).

For each size \(h-1,h,h+1\), divide by the power of two of exponent
\(A_{h-1}+(j-h+1)\mu\) at size \(j\). Any index set missing an
earlier row or taking a later row loses at least two by the gaps
between block means. In the remaining determinants, after removal
of the row powers, a permutation using an off-block entry uses at
least two, so vanishes modulo four. On a diagonal block the factor
\(W_{II}\) can be replaced by the identity even for the one-row
choice. The common earlier determinant is a unit. Cancelling it
gives (16) with the middle sign immaterial modulo four. This also
proves (15) at \(h\) since \(A_h=A_{h-1}+\mu+1\).
All congruences pass to the Fredholm coefficients by uniform convergence
in G2.1. The earlier determinants used for cancellation are independent
of the size of the truncation.

Finally expand \(f_j(t+M U)\) in \(U\), suppressing the weight
coordinate change. At the unit Gauss norm all term valuations are
at least \(H_j\). With \(U=2V\), (15) says the unique minimum term
has exponent \(T_j\) and value \(H_j+T_j\). Thus the same term
attains \(H_j\) at the outer Gauss point, and is uniquely minimal
for every \(0<r\le1\) by linear interpolation of term valuations.
This gives (13) pointwise, with \(r=0\) covered by EM2.2.
For \(j=N-1,N\) the winning term is constant, so the assertion
persists for all \(r>0\). Every other coefficient retains at least
the bound \(H_j\) from the outer Gauss point. The two supporting
lines at \(N\) there now prove (14), including strict separation
from the preceding rank since \(N\) was a singleton. \(\square\)

### The two branch weights

**Proposition EM3.2 (Collisions on the annulus).**
For \(m\ge2\) there are exactly two weights of \(\mathcal A\)
where any of the first \(N\) roots coincide. Each is a simple
branch value of the pair \([h,h+1]\). Both have
\(v(V)=0,\ v(V-1)=1/2,\ v(V^2+1)\ge2\). For \(N=2\) there are
no collisions there.

**Proof.**
Singletons pose no problem. For every pair other than the exceptional
one, the middle coefficient stays on the face by (13). Scaling
to unit roots and removing the monomial gives a quadratic with
nonzero linear coefficient in characteristic two. Its roots are
simple and lift as in EM2.2.

For the exceptional pair put \(x=U_2/2^\mu\) and consider
\[
 F(x)=\frac{x^{h+1}P(w,2^{-\mu}/x)}{2^{-(h-1)\mu} f_{h-1}}
      =x^2+b x+c+\text{other powers}.
\]
On the unit circle in \(x\), all other terms have valuation at
least two by the adjoining gaps and the tail bound. Here
\(v(b)=r,\ v(c)=0\). At \(r=1\) work simultaneously on the
circle \(|V|=1\) over \(\mathbb Q_2\). In the integral Laurent
algebra \(\mathbb Z_2\langle V,V^{-1}\rangle\) we have
\(b\equiv2V,\ c\equiv-1\bmod4\) by (16). Indeed the normalized
denominator is a unit by its monomial reduction (15), and the
Laurent norm equals the Gauss norm. The Fredholm tail converges
uniformly by G2.1.

We record the elementary preparation used here. If a Laurent
series in \(x\) differs from a monic quadratic \(Q\) with bounded
coefficients and unit constant of norm and inverse norm one by
an error of norm \(\epsilon<1\), it is a unit times a monic
quadratic differing from \(Q\) by at most \(\epsilon\). This works
over the complete valued field of a weight or over the coefficient
algebra of the circle above, with coefficients of \(Q\) of norm
at most one. Divide each Laurent monomial by \(Q\) with remainder
of degree below two and quotient a Laurent polynomial. Positive
powers reduce by the leading coefficient, negative powers by the
constant, so both operations have norm at most one and extend by
convergence. For error \(Q B+R\), divide the series by \(1+B\)
and use the new quadratic \(Q+R\). The remaining error has norm
at most \(\epsilon^2\). Iterating proves the assertion and the
unit converges with distance less than one from 1. Both roots of
the polynomial are units in every fibre.

Thus for \(r<1\) the actual monic quadratic \(x^2-\tau x+\delta\)
has \(v(\tau)=r,\ v(\delta)=0\). Its discriminant has valuation
\(2r<2\). For \(r=1\) preparation preserves (16) modulo four,
so on the whole circle
\[
          D(V)=\frac{\tau^2-4\delta}{4}
              =V^2+1+4L(V),\qquad
             L\in\mathbb Z_2\langle V,V^{-1}\rangle .          \tag{18}
\]
In fact \(\tau/2\equiv V\bmod2\), which can be squared modulo
four. Applying the same preparation to (18) in \(V\) gives a
monic quadratic congruent to \(V^2+1\bmod4\) times a unit.
It has two roots counting multiplicity, both units. They are simple
since \(v(2V+4L'(V))=1\) there. Each satisfies \(v(V^2+1)\ge2\),
which forces \(v(V-1)=1/2\) by expanding about 1. Locally the
cover is \((x-\tau/2)^2=D(V)\), so a simple zero gives ramification
index two. Both branch values are excluded by (12). \(\square\)

### The classical specialization

**Proof of EM3.**
By EM3.1–EM3.2 and EM2.3 there is a strict cut after \(N\)
throughout \(\Omega_N^+\) and all selected geometric roots are
simple and of positive slope. The Fredholm division and cyclic
vector proof of EM2.3 applies verbatim to this prefix. On the
original domain the restriction is exactly the EM2 cover, since
both select the same roots. On a common geometric fibre the
permutation image over the larger domain therefore contains
\(S_N\) by functoriality. This gives full geometric monodromy and
connectedness. The old pair and singleton subcovers extend on
the enlarged chart \(e\) by the same strict cuts between blocks.

We identify the sheets without a density assertion about classical
points. Put \(K'=K+4M l,\ k=4K'+2e,\ d'=\lfloor(K'-e)/3\rfloor\).
Thus \(V=1+2l,\ d'\ge N\), with equality just for \(l=0\).
The leading \(K'-1\) square of G2.1 is the classical level-two
cuspidal matrix and the entries below it in those columns vanish,
by [BC1 (2)](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary)
and the [BC4 basis](BUZZARD_SLOPES.md#the-dimension-and-the-two-degeneracy-maps).
The full determinant therefore has that classical factor. The
complementary square on indices \(\ge K'\) has entries of valuation
at least \(2i+2j-1\) by integrality of the binomials at \(K'\).
Its limiting determinant has all slopes at least \(4K'-1\)
by the principal-minor expansion.

By [BC4 (26)](BUZZARD_SLOPES.md#the-full-level-two-spectrum)
the first \(d'\) ranks are the low roots \(\alpha\) of
\[
           \alpha^2-a_2\alpha+2^{k-1}=0,\qquad
           v(\alpha)=v(a_2)<(k-2)/2 .                         \tag{19}
\]
Indeed the other old roots are above \((k-2)/2\) and the new
quotient is at that slope. This uses the two old copies and the
last-slope bound in BC2. For \(l=0\) the new quotient has dimension
\(K-1-2N=N+e>0\). Thus the first omitted slope at \(k_*\) is
\(6N+1+3e\). On the two copies of a normalized level-one form \(f\)
the low eigenline is generated by
\(f(q)-(2^{k-1}/\alpha)f(q^2)\), by the Fourier formulas of BC4.
Equivalently the simple low roots give simple \(T_2\) eigenlines
by (19), preserved by the commuting Hecke operators. Their nonzero
eigenvectors normalize since the first coefficient of \(T_n f\)
is the \(n\)-th of \(f\). The odd Hecke eigenvalues are unchanged
on stabilization by their Fourier formulas.

The local Galois action on the selected \(\alpha\)'s is identical
to that on the selected \(a_2\)'s. The inverse map is
\(a_2=\alpha+2^{k-1}/\alpha\), and the low root in (19) is unique.
At the rational weight every singleton gives a \(\mathbb Q_2\)
root. Each ordinary pair has integral slope and, on scaling by
that power of two, residual polynomial \(x^2+x+1\) over
\(\mathbb F_2\) by (13). It gives an unramified quadratic by
simple-root lifting. For the exceptional pair (18) gives
\(D(1+2l)\equiv2\bmod4\), of valuation one. The two normalized
roots are \(\tau/2\pm\sqrt D\), so they form a ramified quadratic
and their difference has valuation \(3/2\). There are \(M/2-1\)
pairs when \(m\ge2\). This proves the counts. \(\square\)

There is also an exact check on the classical discriminant. Write
\(P_*(X)=\det(X-T_2\mid S_{k_*})\), with ordered slopes \(s_i\).
Then
\[
 v(\operatorname{disc}P_*)=2\sum_{i=1}^{N-1}(N-i)s_i+
                                3\mathbf1_{m\ge2}.              \tag{20}
\]
Indeed (19) preserves difference valuations between low roots
since \(1-2^{k_*-1}/(\alpha_i\alpha_j)\) is a unit. Distinct
slopes give the smaller valuation, and the same rule holds at
equal slopes with distinct normalized residues. The exceptional
pair alone adds \(3/2\) before squaring.

For example, at \(k_*=100\) the eight slopes are
\(3,9,9,17,17,26,26,32\), followed by \(49\). The slope-17
pair gives the ramified factor and the discriminant valuation is
637. The two slope-9 roots and the two slope-26 roots split over the
same unramified quadratic. For
\(M=2\), the two slopes at weight 28 are \(3,8\).

### Which permutation specializes

In [Ghitza–McAndrew, Lemma 2.1](https://arxiv.org/pdf/1207.3480)
the reduction must be separable to read off a Frobenius permutation.
Here the whole polynomial reduces to \(X^N\) at two. Instead, at
\(k_*\) with \(m\ge2\), restrict inertia at two to the splitting
field of the rational \(T_2\) polynomial. It fixes the unramified
roots and surjects on the ramified quadratic group, since that
quadratic is disjoint from the maximal unramified extension.
Label the classical fibre by transport **inside the enlarged chart**
to the fibre over \(o\). The subcovers force the inertia image to be
generated by
\[
                   (h\ \ h+1)=\sigma_{e,m}.
\]
Indeed \(i+e=M/2\) is the only index value with valuation \(m-1\)
in (10) on this chart. This identifies permutations after transport.
The arithmetic action comes from (18)–(19), independently of the
choice of geometric transport. A lift of residue Frobenius fixing
the ramified pair swaps all ordinary pairs simultaneously.

It follows that for these weights, primitivity of the global
action on the \(T_2\) roots would suffice for the full symmetric
group. The graph of the global conjugates of this one transposition
has invariant connected components. Primitivity forces a single
component, and edge swaps in a connected graph generate the symmetric
group. Arithmetic transitivity and exclusion of nontrivial systems
of blocks remain open in general. In particular the other generators
of (10) have not thereby been realized over \(\mathbb Q\).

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

For EM3 the same 13 degrees passed the tent, block and supporting
line tests at \(r=0,1/2,1\). The checker forms the full level-one
\(T_2\) matrix at each \(k_*\) using
[the Fourier routine](check_buzzard_fields.py) with the full
\(2^{k_*-1}\) correction. It compares all coefficient heights of
\(\det(1-XT_2)\) with (13) at \(r=1\). At the exceptional slope
it checks that only the three central terms matter modulo four
after normalization, the two outside terms cancel at 1 modulo four,
and reversing one sign fails. In degrees through 16 it also takes
the resultant with the derivative. The valuations in degrees
\(2,3,4,7,8,15,16\) are \(6,39,75,469,637,4579,5299\) as in
(20). These are finite checks on the classical polynomials.

For \(N=2,3,4,7,8\) it also checks (15) and, when applicable, (16)
directly on the order-24 determinant in \(V\). For each \(1\le j\le N\)
it subtracts \(A_j\) from the omitted-minor lower bound
\((15/4)(j(j-1)/2+25)-(1-e)j\) of
[G2](GHOST_TWO.md#a-collision-and-exact-controls), valid at depth
at least two. The minimum margin was \(207/4\). It rejects the
opposite determinant sign in (16). These checks do not certify
the argument for arbitrary \(m\).

Separate review should check (3) at the boundary, the longer jumps
in EM2.1, the common quadratic extension and Fredholm limit in EM2.2,
the analytic and Hecke identifications in EM2.3 and naturality in
(10). For EM3 check the extra digit in the deleted discs, (13)–(17)
at both Gauss points, isolation modulo four, Laurent preparation,
the two simple branch values, and the classical and inertia actions.
The underlying operator and factorization retain their review
obligations. No independent replay, formal verification, external
review or priority claim is made.
