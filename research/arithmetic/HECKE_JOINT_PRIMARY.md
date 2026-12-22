# Two primary groups on the same quadratic twist at 5603

The two newforms have opposite signs at 13. When the twist ramifies
there, their two-Selmer spaces coincide. Otherwise one is a hyperplane
in the other. Once the two starting dimensions are known, the later
lifting steps on the two factors are independent in the limit.

At simultaneous rank zero with finite primary groups this gives a
sharp prescription rule. The groups must have the **same number of
binary generators**. Their exponents can then be specified separately.
For instance one group can be \((\mathbb Z/8)^2\) and the other
\((\mathbb Z/2)^2\).

## The distribution

Use the [two newform lines](HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines)
at \(431\cdot13\), with \(W_{431}=-1\), in order of global degrees
\(108,87\). Their \(W_{13}\) signs are \(+,-\).
Use the full integer models and the indicated degree-one places
\(\lambda_i\) of [the one-place theorem](HECKE_PRIME_DEPTH.md#quadratic-twists-at-a-degree-one-place)
(P11.1). Write \(A_i\) for the varieties, indexed by \(i=0,1\), and
\[
 X_i(d)=\Sha(A_i^{(d)}/\mathbb Q)[\lambda_i^\infty].
\]
Count all fundamental discriminants of either sign by \(|d|\). Put
\(Y_i=X_i/(X_i)_{\rm div}\), the finite quotient by the maximal
divisible subgroup. Use the root number of the individual twisted
newform, writing \(b_i=0\) for \(+\) and \(b_i=1\) for \(-\).

Let \(p(a\mid n)\) be the probability of nullity \(a\) for a uniform
alternating binary matrix of size \(n\), including \(p(0\mid0)=1\).
For \(n\ge0\) of parity \(b\) put
\[
 p_b(n)=
 \frac{2^{-n(n-1)/2}\prod_{l\ge1}(1-2^{1-2l})}
      {\prod_{l=1}^n(1-2^{-l})}.
\]
It is zero on the opposite parity. Write \(C=p_0(0)\simeq0.41942\)
in the numerical examples.

**Theorem (Joint primary law at 5603).**
For any finite abelian 2-groups \(B_i\) define the desired
Selmer dimensions by
\[
 n_{i,j}=b_i+2\dim_{\mathbb F_2}(2^{j-1}B_i/2^j B_i),
 \qquad n_i=n_{i,1}.
\]
The density of twists with the specified ordered signs and
\(Y_i\simeq B_i\oplus B_i\) for both \(i\) is
\[
 \boxed{\displaystyle
 w(b_0,b_1)\,M(n_0,n_1)
 \prod_{i=0}^1\prod_{j\ge1}p(n_{i,j+1}\mid n_{i,j}).}            \tag{1}
\]
Here \(w=1/28\) for each equal-sign pair and \(13/28\) for each
mixed pair. The initial probability \(M\), conditional on the signs,
is given by this table. For mixed signs, \(n_+\) and \(n_-\)
follow the signs, independently of the order of the two factors.

| Signs | Starting dimensions | \(M\) |
|---|---|---:|
| Equal, with bit \(b\) | \(n_0=n_1=n\) | \(p_b(n)\) |
| Mixed | \(n_-=n_++1\) | \(2^{-n_+}p_0(n_+)\) |
| Mixed | \(n_-=n_+-1\) | \((1-2^{-n_+})p_0(n_+)\) |
| Any | All other cases | \(0\) |

All products terminate because \(p(b\mid b)=1\). These masses sum
to one. The conditional law is unchanged on any nonempty family
with fixed local quadratic characters at \(2,13,431,\infty\).

**Both signs positive.** Formula (1) gives the density of rank
zero on both factors with the actual \(X_i\) finite and prescribed,
without any conjecture on finiteness. Unequal generator counts
are impossible in this event, even on exceptional twists. Every
compatible prescription has positive mass. Given common dimension
two on this stratum, the two groups are \((\mathbb Z/2^{a_i})^2\)
with probabilities \(2^{-a_0-a_1}\) for \(a_0,a_1\ge1\).

**Mixed signs.** The negative-sign finite quotient has either the
same number of binary generators as the positive one or two fewer,
up to density zero. In either ordered mixed family the probabilities
for the pair \((Y_+,Y_-)\) are

| Outcome | Conditional probability |
|---|---:|
| Both trivial | \(C\) |
| Only \(Y_-\) trivial | \(C\) |
| Only \(Y_+\) trivial | \(0\) |
| Both nontrivial | \(1-2C\) |

Indeed \(n_+=0\) forces \(n_-=1\), and \(p_1(1)=2C\).
When \(n_+=2\), the negative starting dimension is one with
probability \(3/4\) and three with probability \(1/4\).
The negative-sign calculation leaves open whether the missing
corank comes from rational points or divisible Tate–Shafarevich
classes.

There are three steps. Identify the two first spaces using the
congruence modulo four and the one exceptional local condition.
The failure of congruence modulo eight makes the **difference**
of the first pairings random on the intersection. At every later
step we lower a difference of pairings by one level on an auxiliary
lattice. This needs simultaneous tests on Smith's grids. Applying
a one-module distribution theorem to a direct sum would predict
spurious entries between the summands.

### Inputs and conventions

Use the following primary sources, with theorem numbers in the linked versions.

* [Morgan–Smith](https://arxiv.org/pdf/2103.08530v3) (MS), Theorem 1.3,
  Example 1.4, Theorem 1.7, Remark 1.8 and §5.3, for naturality,
  alternation and the local quadratic form.
* [Smith I](https://arxiv.org/pdf/2207.05674v2) (I), §§3–4 for
  ramification parameters and pairings, §§6–8 for the test estimate.
* [Smith II](https://arxiv.org/pdf/2207.05143v2) (II), §2 for the
  marginal law, §§5–7 for counting with parameters and §§8–10 for
  passage to conductor order. We use the alternating matrix
  probabilities in I, Definition 4.17, as in P11.1.

Suppressing twists, write \(T_i\) for the two Tate lattices,
\(V_i=T_i[1/2]\), \(N_i=V_i/T_i\), and \(U\) for the common
two-torsion. Write \(e\) for the determinant on \(U\).
For a twistable module \(N\) below use the rational finite local
subspaces, their images on \(N\), and preimages on \(N[2^j]\).
Write \(S_N\) for the infinite Selmer group on the twist in question,
\[
 F_{N,j}=2^{j-1}S_N[2^j],\qquad
 b_{N,j}(x,y)=\langle \widetilde x,y\rangle_N,\quad
 2^{j-1}\widetilde x=x,\quad \widetilde x\in S_N[2^j].
\]
Here the pairing is written in binary units on these arguments.
All residual modules will be sums of \(U\), without global invariants.
Thus the finite-level groups identify with \(S_N[2^j]\).
The forms are alternating with radical \(F_{N,j+1}\) by MS and
I (4.6). For \(N_i\) use the determinant pairing and the invariant
quadratic form equal to one on the three nonzero vectors of \(U\).
For the auxiliary module we give the pairing below. Write \(i\)
instead of \(N_i\) in subscripts.

By P11.1 and its [proof](../../unpublished/sign-equation-reconstruction/04-selmer/P11.tex),
parity equals root sign on each twist, in the sense that
\(\dim F_{i,1}\equiv b_i\bmod 2\). The Selmer corank equals
\(b_i\) outside a density-zero set simultaneously for the two
factors. The Kummer kernel of \(S_i\to X_i\) is divisible.
Consequently \(Y_i=S_i/(S_i)_{\rm div}\) on every twist, since
the inverse image of a divisible subgroup under this surjection
is divisible. This quotient is a doubled finite group by
alternation and nondegeneracy. The eventual Selmer dimension adds
to each layer dimension of \(Y_i\), giving the formula for
\(n_{i,j}\) off the exceptional set. Finiteness of \(S_i\) is
equivalent to rank zero and finiteness of \(X_i\), in which case
\(S_i=X_i\) and necessarily \(b_i=0\).

The two signs agree exactly for \(13\mid d\) by P11.1, with
probability \(1/14\). The common sign factor is fair in each
case, giving \(w\). We work in each fixed local family, allowing
ramification at two and at 431. No support restriction on moving
primes will enter.

## The common first space

[The two congruence depths](../../unpublished/sign-equation-reconstruction/02-level-raising/newforms.tex)
are \(2,4\) in our order. The
[sign calculation](hecke-slice-profiles/replay/check_431_signs.py)
gives the following residues modulo 256 (the two rows of
the depth check for \(q=13\)). To reproduce both rows run
`python3 research/arithmetic/hecke-slice-profiles/replay/check_431_signs.py --depths`
with PARI/GP 2.15.4. The full command also checks \(q=31\).

| Degree | \(U_{13}\) | \(a_2\) | \(a_3\) | \(a_{19}\) |
|---:|---:|---:|---:|---:|
| 108 | −1 | 59 | 7 | 211 |
| 87 | +1 | 15 | 211 | 183 |

At all good primes both traces agree with the 431 curve modulo four.
By Chebotarev this holds on the Galois group. Four residual basis
matrices lift to bases with the same invertible trace Gram matrix.
Triple traces determine multiplication, so matching these bases
identifies the two representations modulo four by a matrix algebra
automorphism. It is inner over the local ring (use the images of the
matrix units). Choose bases accordingly, with determinant pairings
agreeing in these coordinates. Define
\[
 Z(g)=\frac{\rho_1(g)\rho_0(g)^{-1}-1}{4}\pmod 2
             \in\operatorname{End}U.
\]
It is a cocycle unchanged by the common twist. On \(G_K\), for
\(K=\mathbb Q(U)\), it is a nonzero homomorphism. Indeed
\(H^1(S_3,\operatorname{End}U)=0\), by inflation from the quotient
of order two acting by Frobenius on the \(C_3\)-invariants
\(\mathbb F_4\), a free binary module. If \(Z\) vanished on \(G_K\),
conjugation by a matrix \(1+4X\) would identify the representations
modulo eight, contradicting \(a_3\).

**Local comparison.** For \(13\mid d\), the two local conditions on
\(H^1(\mathbb Q_v,U)\) coincide at every place. Denote them by \(L_v\)
in this case. For \(13\nmid d\) only the condition at 13 changes
between the factors.

At odd good primes with unramified twist use the unramified condition.
For a ramified twist at an odd good prime or at 13 the twisted inertia
difference is twice an invertible matrix. At 13 this uses the two
inertia depths \(5,6\) in the congruence theorem. Thus the local
invariants on \(N_i^{(d)}\) are killed by two, and their connecting
classes are determined modulo four. These classes are the entire
condition since the rational finite subspace is zero at odd primes.

At 431 use the primitive transvection. Before twisting its saturated
image line is recovered even modulo four from the inertia difference.
Choose adapted bases agreeing modulo four. The two diagonal characters
are identical integrally by the common Steinberg sign. The inertia
invariants for an unramified twist lie on the divisible first line,
so the local condition is unramified (the connecting classes are
unramified and both spaces have dimension one). For a ramified
twist an inertia generator acts by minus a primitive unipotent.
Its fixed subgroup has order four by the determinant of its difference
from one. Its second coordinates are killed by two. Thus the two
local invariant groups agree inside the identified four-torsion.
To take a connecting class halve an invariant in the eight-torsion.
The second coordinate of this half is killed by four, so the possible
difference of upper right entries, divisible by four, has no effect.
At infinity the residual transvection gives zero cohomology.

For now assume \(13\mid d\). At two the residual action is trivial. The two connected lines coincide
by the [inertia calculation in Theorem F](../../unpublished/sign-equation-reconstruction/04-selmer/connected-lines.tex)
applied before twisting. Denote the line by \(W\). The unramified
ordinary quotient characters agree modulo four because their unit
roots solve \(\alpha=a_2-2/\alpha\) and \(a_2\) agrees modulo four.
Project the local conditions to \(H^1(\mathbb Q_2,U/W)\).
Their projections lie in a common line. Indeed the rational finite
condition projects to zero on the twisted ordinary quotient. Over
the field killing the twist the projection is unramified by good
ordinary reduction (project the integral Kummer torsors to the
étale quotient), and rational unramified cohomology there vanishes
since the unit root is no root of unity. Restriction on rational
cohomology is injective by corestriction. Thus the projections
lie in the connecting line of the invariants of the twisted divisible
quotient. For the unramified character this line is unramified.
For a ramified character the invariants have order two, so the
character modulo four determines the line.

Each local condition is Lagrangian of dimension three. Inside
\(H^1(\mathbb Q_2,W)\) both contain the two-dimensional annihilator
of that projection line. Here we use self-duality and the perfect
pairing between the line and quotient cohomologies. They also
annihilate the **same quadratic form**. Indeed the local theta
construction of MS, Definition 5.19, Example 5.20 and Proposition 5.21,
uses the paired four-torsion, which agrees. The local four-conditions
map onto the two-conditions by divisibility and are self-orthogonal,
as required by (5.18).

If the conditions differed, their intersection would have dimension
two. The image of global classes relaxed at two with all remaining
conditions imposed is Lagrangian by Poitou–Tate. Explicitly, in
the restricted product let \(G\) be the global image and \(P\)
the local conditions away from two with zero at two. By MS,
proof of Proposition 3.5, (2) on p. 13, \(G=G^\perp\). The image
at two is
\[
 ((G\cap P^\perp)+P)/P\ \subset\ P^\perp/P=H^1(\mathbb Q_2,U).
\]
Its orthogonal is the same space since
\((G\cap P^\perp)^\perp=G+P\) (the sum is closed as \(P\) is
compact open). This image is also totally singular by reciprocity
for the same theta group. Reduce it along the common intersection
\(I\) by intersecting with \(I^\perp\) and
projecting modulo \(I\). It gives a singular line in the hyperbolic
plane \(I^\perp/I\), necessarily one of the two proposed lines.
Thus the two global Selmer dimensions would differ by one, since
their strict kernels agree. This contradicts equal sign parity.
This proves the claim at two for \(13\mid d\). Every dyadic
square class occurs among twists ramified at 13 by weak approximation.
The local comparison at two therefore holds for every twist.

### The two possibilities at 13

Write \(S=F_{0,1}+F_{1,1}\) and \(H=F_{0,1}\cap F_{1,1}\) in
the common \(H^1(\mathbb Q,U)\). If \(13\mid d\) we have
\(S=H=F_{0,1}=F_{1,1}\). Otherwise Frobenius at 13 acts on
\(U\) as a transvection by eligibility, so the local cohomology
has dimension two by local duality and the Euler characteristic.
The local conditions are lines. They must differ, since the two
global parities differ and all other local conditions agree.
Their intersection is zero. Thus \(H\) is the space with zero
localisation at 13. The relaxed global image at 13 has dimension
one by the same orthogonality argument as at two. Each initial
space contains \(H\) with codimension at most one, and the two
codimensions have opposite parities. Hence one space is \(H\)
and the other is the full relaxed group \(S\).

The two marginal laws in P11.1 now determine the joint starting
law. In the mixed case the only edges are between neighbouring
nonnegative integers of opposite parity. The mass at zero fixes
the first edge. Successive subtraction at \(1,2,\ldots\) fixes
all remaining edges. To check the table, write \(p(n)\) for
\(p_{n\bmod 2}(n)\) in this paragraph. Then
\[
       p(n)(1-2^{-n})=2^{1-n}p(n-1)\qquad(n\ge1).
\]
Thus the mass of edge \((n,n+1)\) is \(2^{-n}p(n)\) and the
two incident masses at every vertex sum to its marginal. This
also establishes uniqueness of the limit by tightness of the
marginals.

## Randomness of the first difference

Put \(L=b_{0,1}|_H+b_{1,1}|_H\). Given both initial dimensions,
we will prove that the matrix of \(L\) in a uniformly chosen ordered
basis of \(H\) tends to the uniform alternating law. We work with
the larger initial space \(S\), of dimension \(n\). In the mixed
case we test separately each choice of larger factor, without
assuming this choice is independent of the pairings.

Take a common unpacked starting tuple \((K/\mathbb Q,\Sigma,2)\)
as in I, Proposition 3.12, containing \(2,13,431,\infty\) in
\(\Sigma\). Fix the local characters there. In the notation of
II, §5.2, a parameter \(m_x=(\phi_x,(n_{x,s})_s)\) for \(x\in S\)
consists of an old class and ramification vectors
\(n_{x,s}\in U^{\sigma_s}\) at the moving primes. Here \(\sigma_s\)
represents the prescribed Frobenius class. For clarity write
\(\mathcal M\) for the parameter space and \(\mathcal M_0\) for the
subspace imposing the fixed local conditions for whichever single
factor is being counted. In (2) we use only arguments in \(H\).
In the mixed case the extra condition cutting out \(H\) inside
either initial space is the vanishing of the localisation at 13.

For \(x,y\in H\),
\[
 L(x,y)=L_\Sigma(x,y)+
              \sum_s e\big(Z(\sigma_s)n_{x,s},n_{y,s}\big).      \tag{2}
\]
The term \(L_\Sigma\) factors through restriction at the fixed
places. Its rank is bounded independently of the grid. To see the
formula, use MS, Definition 3.2, with the same global cochain and
the same correction cochain for both four-torsion sequences.
What remains is the sum of local pairings of the difference of
the two local lifts of \(x\) with \(y\). This is well defined on
local classes. Changing either lift adds a two-condition, and
changing its preimage adds a connecting class of local invariants,
also in the two-condition. These annihilate \(y\). In the mixed
case both arguments are locally zero at 13, so that place contributes
zero despite the different local lines.

At a moving prime \(s\) the twist has inertia \(-1\) on the lattice.
Thus \(x\) locally is the connecting class of \(n_{x,s}\), read
off on inertia. Lift to the four-condition by taking the coboundary
of a fourth root of \(n_{x,s}\) in the eight-torsion, using the same
coordinate vector for the two roots. The difference is unramified
and evaluates on Frobenius to \(Z(\sigma_s)n_{x,s}\) in coinvariants.
Pairing with the inertia value of \(y\) gives (2) by local duality.
The formula is constant in the moving prime classes by I, Remark 3.7,
applied to \(Z\) and then evaluated on a fixed vector. In particular
\(L\) is fixed on each initial grid class, with the coordinates of I.
For fixed parameters the old restrictions are fixed throughout the grid
by I, Proposition 4.8, first paragraph of the proof.

### Counting with the sign in (2)

Use the good filtered grids and refinements of II, §§8–10. All uses
of the estimates below are for fixed tuple size and fixed step as
height tends to infinity. The bad ideals have negligible mass, also
with any fixed moment weight for either \(N_i\), by II, Theorem 2.6 and
§§9–10. Both ratios for each \(N_i\) are one. A fixed local
family has positive density and height a constant times \(|d|\).

For an ordered independent \(t\)-tuple, \(t\) fixed, the ramification
submodule \(Q\) of II, Definition 5.2, is all \(U^t\) on good grids
of sufficiently large height. Indeed \(U\) is simple with endomorphism
field \(\mathbb F_2\). A proper submodule would give a nonzero binary
combination with all moving entries zero (their common value would
be invariant). By (5.3) of II the old cocycle in this combination
is zero in the coinvariants at every Frobenius class, since all occur.
It vanishes on \(G_K\) by I, Remark 3.7, and \(H^1(S_3,U)=0\).
Conversely full \(Q\) implies independence.

Here is the useful quantifier in II, Assumption 7.6 and Proposition 7.7.
Take \(N=N_i^t,\ a=b=t,\ Q=U^t\) for either \(i\). **Any subset** of the
full-\(Q\) parameters in \(\mathcal M_0^t\) is allowed in this case.
Indeed an equivariant alternating map to the dual is a symmetric
binary matrix of copies of \(e\). They all commute with the connecting
maps since \(e\) lifts to the determinant duality. Equivalently,
for full \(Q\) both dual vectors in Definition 7.2 are prescribed,
and naturality of the connecting map and symmetry give equality
in its test (7.1). Thus no cancellable map triggers (7.5).
The other hypotheses are those verified for P11.1 on every local
family, and (7.4) follows from the good grid counts with balanced
representatives within classes as in II, §10. Assign them evenly within
classes since the maps to coinvariants depend only on the class.
The expected count of tuple parameters in any such subset is
\(2^{t(t+1)/2}\) times its proportion among full-\(Q\) parameters
plus \(o(1)\), uniformly by II, Proposition 9.3.

### Conditioning on which space is larger

Let \(\epsilon=0\) for equal signs and \(1\) for mixed signs.
Choose \(i=0\) for equal signs. In the mixed case run the following
count for each \(i\) separately. We want only the event
\(S=F_{i,1}\), with \(\dim S=n\), \(\dim H=n-\epsilon\).

Choose a nonzero wedge \(w\in\bigwedge^2\mathbb F_2^t\). For any
fixed \(a\ge0\) count independent tuples of length \(t+\epsilon+a\)
in \(F_{i,1}\), weighting them by the sign of (2) on \(w\) on the
first \(t\) arguments. In the mixed case require those arguments
to have zero localisation at 13 and the next argument to have
**nonzero** localisation there. The latter is a single prescribed
value in a binary line. It selects exactly the event that \(i\)
is larger. The last \(a\) arguments have no extra restrictions.

Apply the preceding parameter count to the two signs separately.
The new requirements are affine conditions of bounded codimension
on the parameters, since the restrictions at 13 are fixed linear
functions throughout the grid. If inconsistent the sum is zero.
Otherwise the exponent of the sign is a quadratic polynomial by
(2). Its polar rank tends to infinity. Indeed choose a
\(\sigma\in G_K\) with \(Z(\sigma)\ne0\). Its class in
\(\operatorname{Gal}(K(\Sigma)/\mathbb Q)\) is a singleton in
the equivalence of I, Definition 3.6. A growing number of positions
have this class, and each supplies a nonzero polar block on \(U^t\)
by any nonzero entry of \(w\). Blocks have disjoint variables.
The old restrictions contribute bounded rank, and restriction
to the fixed local conditions and the specified affine slice costs
at most twice their bounded codimension. Full \(Q\) has proportion
\(1-o(1)\) even after slicing by the growing number of identity
positions and the finite union over nonzero combinations.
Squaring the mean of a quadratic sign and summing over differences
bounds its absolute value by \(2^{-\mathrm{rank}/2}\) for polar
rank \(\mathrm{rank}\). This proves vanishing of the expected
**sum** of the sign over the specified tuples.

Let \(a_n\) be any simultaneous subsequential limits of the
probability of the indicated event at dimension \(n\) times the
conditional sign mean on a random independent \(t\)-tuple in
\(H\), zero for \(n<t+\epsilon\). Put
\[
 J(t,h)=\prod_{l=0}^{t-1}(2^h-2^l),\qquad
 A_n=a_n J(t,n-\epsilon)\,2^{\epsilon(n-1)}\quad(n\ge t+\epsilon)
\]
and \(A_n=0\) below this range. The factor \(2^{n-1}\) in the
mixed case counts the choices outside \(H\), all independent
of the first \(t\) vectors. Thus for every \(a\ge0\)
\[
 \sum_n A_n\prod_{l=t+\epsilon}^{t+\epsilon+a-1}(2^n-2^l)=0
\]
by the preceding count and uniform integrability from II, Theorem
2.6. These identities are triangular in powers of \(2^n\). Hence
\(f(z)=\sum_n A_n z^n\) vanishes at every \(2^a\) and by fixed
parity at \(-2^a\). Since \(|a_n|\le p_{b_i}(n)\), its maximum
on \(|z|=2^m\) is at most \(2^{m^2/2+O_t(m+1)}\).
If nonzero, after dividing out its initial power of \(z\), Jensen's
formula at that radius gives at least \(2^{m(m+1)+O_t(m+1)}\)
from the paired zeros, a contradiction. Taking \(t=n-\epsilon\)
for each \(n\) and using binary Fourier inversion proves the claim.
In dimensions zero and one there is just the zero alternating form.

## Lowering the higher differences

Take \(B=N_0\oplus N_1\) and \(C=B/\Delta U\) with quotient
\(\phi\) and reverse map \(\psi\) induced by multiplication by two.
These are maps of twistable modules. On the common rational space
use twice the sum of determinants for \(C\). In the bases above the
new lattice is the inverse image of the diagonal two-torsion. Its
integral coordinates on a vector \((r,s)\) are
\((X,Z')=(2r,r-s)\). The new pairing is integral and perfect with
residual form
\[
 e_C((x,z),(y,w))=e(x,y)+e(x,w)+e(y,z).
\]
Indeed substitution gives also the integral term \(2e(Z',W')\)
which disappears on reduction. Thus \(\phi^\dagger=\psi\).
The action in these coordinates is
\[
 \begin{pmatrix}
 \rho_0&0\\ (\rho_0-\rho_1)/2&\rho_1
 \end{pmatrix}.
\]
In particular \(C[2]=U\oplus U\), with invariant quadratic refinement
\(\mathbf1_{x\ne0}+e(x,z)\). The connecting matrix at a
\(\sigma\) fixing \(U\) has lower left block \(Z(\sigma)\).
This is the reason to use the diagonal quotient even though its
two-torsion splits. The rational conditions are the direct sums on
both sides. They give dual local structures for the rescaled form,
and the automatic conditions away from \(\Sigma\) by I, §4.
The maps respect the local conditions in both directions.

Write \(\pi(x,z)=x,\ \iota(z)=(0,z)\).
On two-torsion \(\psi=(\pi,\pi)\) and \(\phi(u,v)=\iota(u+v)\).
Thus \(\pi F_{C,1}\subset H\) and \(\iota S\subset F_{C,1}\). In fact
\[
                 \ker(\pi|F_{C,1})=\iota S.                   \tag{3}
\]
For the reverse inclusion needed in (3), suppose \(\iota z\)
satisfies a local condition. Its image in \(H^1(C)\) is represented
by a rational finite class. Lift this class on the rational space
to \(B\) and subtract its image from \((z,0)\) in \(H^1(B)\).
The result comes from \(H^1(\Delta U)\). Thus \(z\) is a sum of
classes satisfying the two original local conditions. The sum
is \(L_v\) where the conditions coincide, and the full local
space at 13 for mixed signs. The resulting global space is
exactly \(S\) in both cases by the calculation at 13. This
proves (3).

For \(j\ge2\) take \(x,y\in F_{0,j}\cap F_{1,j}\) and put
\(T=F_{C,j-1},\ K'=\ker(\pi|T),\ \beta=b_{C,j-1}\).
We have
\[
 b_{0,j}(x,y)+b_{1,j}(x,y)=\beta(X,Y),\quad
 \pi X=x,\quad\pi Y=y,\qquad X,Y\in T\cap (K')^{\perp_\beta}.  \tag{4}
\]
Indeed lift \((x,x)\) to \(u\in S_B[2^j]\) under \(2^{j-1}\).
Then \(\phi u\) is killed by \(2^{j-1}\) and \(X=2^{j-2}\phi u\)
works. Naturality in MS, Theorem 1.3(ii), or I (4.6), gives
\(\langle\phi u,Y\rangle_C=\langle u,\psi Y\rangle_B\);
putting an element of \(K'\) in place of \(Y\) gives orthogonality.
The ambiguity is in \(K'\cap (K')^{\perp_\beta}\).
Adding \(\pi^*\eta\) to \(\beta\) preserves the choices and changes
(4) by \(\eta(x,y)\). This is the [pairing comparison](HECKE_SHARED_PLANES.md#lowering-the-pairing)
on coefficient lattices.

### Enough independent coordinates

On an initial grid class, keep \(n=\dim S\) bounded. The spaces and
maps on two-Selmer groups above are fixed in the parameters of I,
Definition 4.7 and Proposition 4.8, using the same ramification
sections for direct sums. Put \(c=\dim\pi F_{C,1}\), choose a basis
\(x_1,\ldots,x_n\) of \(S\) starting with a basis of this image,
extending first to \(H\), and take lifts \(X_l=(x_l,z_l)\) for
\(l\le c\). By (3) these lifts
and the \(\iota x_i\) form a basis upstairs.

The following availability statement is for almost all twists,
uniformly for these bounded dimensions. On the potential prefix
indices and the potential late indices of I, Definition 4.19,
every prescribed vector in \(U^{n+c}\) occurs arbitrarily often as
the ramification values of
\[
                  x_1,\ldots,x_n,z_1,\ldots,z_c.               \tag{5}
\]
It suffices that the number of occurrences exceed any fixed bound.
Here and below discard whole initial classes, using properties of
their two-Selmer parameters. We give the count since applying the
one-place theorem to \(C\) would bypass an extra submodule.

1. Choose \(i\) with \(F_{i,1}=S\), treating each possibility
   separately. For the \(x_l\) alone the full-\(Q\) count on
   \(N_i^n\) bounds all deficient tuples and hence those with the
   chosen larger factor. On a growing set of positions fixed by
   the residual action, independent
   uniform coordinates miss a given pattern except a bounded number
   of times with probability exponentially small in the set size.
   The same bound up to a constant holds on the bounded-codimension
   subspace. This also applies to the growing set of positions with
   the particular class \(\sigma\) of (2), where \(Z(\sigma)\ne0\).
2. Regard the whole tuple as a Selmer element for
   \(N'=C^c\oplus N_i^{n-c}\). Its ramification submodule must be
   full outside the exceptional set in step 1. Otherwise a binary
   combination of the \(z_l\) with coefficients \(a_l\), not all
   zero, would agree at every position with a combination of the
   \(x_i\). Apply that relation to the difference of (5.3) of II
   at two positions of class \(\sigma\). The common diagonal
   connecting blocks cancel. The result is
   \[
        Z(\sigma)\sum_{l\le c}a_l(n_{x_l,s}-n_{x_l,t})=0 .
   \]
   All patterns on the \(x_i\) occur there, a contradiction.
3. For this full submodule use II, Proposition 6.11 with \(Q=Q_0=N'[2]\)
   (ratio one) to discard borderline parameters in the terminology
   of II, Definition 6.5. For the remaining full tuples Proposition
   6.8 bounds the number of unignorable dual parameters per tuple by
   a constant, since all its quotient factors are trivial.
   In the character sum of II, §5.3 the ignorable terms contribute
   \(o(1)\) by Proposition 9.3 and §6.1, also after restricting the
   parameter set. The size of the full parameter space divided by
   the number of dual parameters is bounded by a constant, since
   \(\dim (N'[2])^{\sigma_s}=\dim (N'[2]^\vee)^{\sigma_s}\).
   Thus the expected number of deficient full tuples is at most
   a constant times their unrestricted proportion plus \(o(1)\).
   Use the same elementary counting bound as in step 1. This is
   the argument of II, §10.4 with the second step added.

The position sets in steps 1 and 3 grow by II, Notation 8.4(5),(7).
In the use of Proposition 6.11 the number of large identity
positions minus twice the number of small and medium positions
grows linearly in the number of positions by 8.4(3–5). The errors
in Proposition 9.3 absorb the exponential in the number of positions
for our fixed modules.
All estimates count tuples, so they allow any choice of basis and
lifts on the class. The finitely many \(n,c\) under a fixed cap
cost a bounded sum. The height, size and initial class density
requirements of I, Definition 4.19(1–3), hold after discarding
negligible mass as in II, §10.4. Proposition 9.2 of II accounts
for the multiplicities of refined tuples in the conductor count.

## A restricted simultaneous grid test

We spell out the modification of I, Theorem 6.2. It concerns a
fixed list of alternating modules with bounded initial ranks, at
fixed step \(k\). Only diagonal blocks of their pairing matrix are
tested. On a common initial grid class fix all the forms through
step \(k-1\), hence the spaces at step \(k\). Choose \(k\) prefix
positions with all initial ramification zero, and two late positions
\(a,b\) as in I, Definition 4.19. In each component \(D\) denote
the residual ramification maps by \(a_D,b_D\). Require
\(\operatorname{rank}a_D\le1\) on its initial space. The second map
is unrestricted. Define the alternating form
\[
 t_D(v,w)=e_D(a_D v,b_D w)+e_D(a_D w,b_D v).                   \tag{6}
\]
Restrict it to \(F_{D,k}\). For a test \(w_D\in\bigwedge^2 F_{D,k}\)
on each component, if \(\sum_D t_D(w_D)=1\), then
\[
 \frac1{|[x_0]|}\sum_{\substack{x\in[x_0]\\
                       \text{specified previous forms}}}
              (-1)^{\sum_D b_{D,k,x}(w_D)}=o(1).               \tag{7}
\]
The bound is relative to the **initial** class. Equivalently, with
any previous history imposed, the unnormalised distribution of
current forms is invariant up to \(o(1)\) under translation by
\((t_D)_D\). This follows by Fourier inversion in bounded dimension.

Here are the changes in the proof. The full readiness condition
I, Definition 4.19(5), would ask to separate arbitrary pairs in the
direct sum. In particular it would ask for tests across components.
Instead use the chosen positions for this one character.

* The higher class of the sum is exactly the intersection of the
  higher classes of the summands, since its forms are orthogonal
  sums. The covering by suitable prefixes in I, §6.2 uses only the
  sizes, prime classes and symbols once the active indices have
  been chosen. Work on one such prefix, as in I, Theorem 6.4.
* Choose \(u_D\) generating \(\operatorname{im}a_D\), zero for
  image zero. Construct **one** governing expansion of I,
  Definition 8.6 for the direct sum with initial vector
  \((u_D)_D\), by lifting this vector under \(\omega^k\) as on
  p. 68 of I. All submodules and quotients in that definition
  commute with finite direct sums. The same restriction of the
  expansion at \(b\), with scalar function \(g\) in I, Notation 8.11,
  therefore gives \(g u_D\) in each projection. This construction
  requires a vector of the residual module fixed at the active
  prime, with no requirement that it be the inertia value of a
  **single tested argument**. In detail the bound on governing
  classes in Proposition 8.16 uses the size of the module and its
  field. In Proposition 8.19 the nested commutator with the \(k\)
  prefix inertias sends the chosen lift to its \(\omega^k\)-multiple
  in the selected prefix coordinate. This acts componentwise and
  gives every required array of multiples of the tuple with the
  **same** coefficients. Thus Proposition 8.20, which requests
  differences in just that direction (the common offset disappears
  modulo the diagonal of Notation 8.8), and the density estimates
  of §8.3 apply with the sum as coefficient module. There is no
  assertion of independent governing expansions.
* On the small product of I, Notation 8.3, impose strict signatures
  componentwise as in Theorem 8.12. One can include the value at
  the fixed \(b\) inertia in the signature, as in Definition 8.4.
  The number of joint signatures is bounded at fixed \(k\) and
  initial dimensions by (8.1) and the finite signature target.
  Include also the values at a bounded number of constant inertia
  generators detecting the entire initial space of each component.
  Such generators exist by (5), using occurrences outside the fixed
  active set. Indeed any nonzero combination of the listed basis
  classes has a nonzero ramification value on some pattern. Successive
  choices thus need at most the initial dimension. These extra
  signature coordinates preserve the closure proof of Lemmas 8.5
  and 8.9. In (8.3) their values are constant, and (8.5) holds on
  their inertia since these primes belong to \(V_1\) of I, §8.
  When extending over a zero-sum relation with coefficient one at
  the new point, the correction is therefore zero at these generators
  and their values extend unchanged.
  Normalise cocycles by vanishing at the first prefix inertia.
  This is possible since the value there reduces to zero on
  residual projection, so belongs to \(2D[2^k]\), and a coboundary
  changes the value by \(-2\) times any element of \(D[2^k]\).
  The remaining coboundaries are binary and fixed. An element
  with zero signature is zero by reduction to the binary kernel
  of Definition 8.2 and induction on its order.
* To see closure, start with a point of the required history and
  signature. The set carrying certificates for all its normalised
  cocycles is closed by Lemma 8.9 and intersections. Indeed (8.4)
  holds with either the projected expansion or zero, by the rank
  condition at \(a\). This also works for cocycles of smaller
  order included in \(D[2^k]\), with zero expansion. The certificates
  preserve orders since the signature is injective. For a cocycle
  of order \(2^l\) its \(2^{l-1}\)-multiple has the same initial
  parameter everywhere on the piece. Indeed the constant inertia
  readings are preserved and distinguish these parameters.
  To check closure inside the prescribed history, adjoin a point
  in the closure of a common signature piece. By I, Definition 7.2
  there is a zero-sum-in-lines relation supported there with
  coefficient one at that point. In increasing order of earlier
  steps apply Lemma 8.10 to the smaller-order certificates. Each
  test wedge can be expanded into pairs with second argument in
  \(\ker a_D\), since the latter has codimension at most one.
  That argument is unramified at all varying positions. The
  zero expansion gives zero sum for each earlier entry. Its value
  at the added point must agree, so the radicals agree and the
  next step is on the same space. At the end the ranks through
  \(k\) agree, so containment of the strict signatures is equality
  by the order count at the end of Theorem 8.12. This proves
  closure of the pieces used in (7).
* At step \(k\) expand the character into the same kind of pairs.
  In a zero-sum-in-lines relation \(a'\), Lemma 8.10 gives zero
  if the first argument also has zero ramification at \(a\).
  Otherwise the coefficient of \(a'\cdot g\) is
  \(e_D(u_D,b_D w)\) for second argument \(w\).
  Summing gives exactly \(\sum_D t_D(w_D)\) in binary units.
  This replaces the last contraction in (8.9). Hence the
  discrepancy argument of Proposition 7.9 and Corollary 8.13
  gives the same vanishing test mean. The passage back to the
  suitable prefix and the initial class in §§8.3 and 6.2 only
  uses this estimate and the preceding size bounds.

This proves (7) for the specified tests. In particular there is no
need to infer conditional independence from uniform marginals.

## Separating the two chains

Work first in a good initial class of bounded dimension. All estimates
below are in mass relative to this class. Label \(S\) in a basis
adapted to \(H\), with the same labels on the intersection.

At the first step (5) permits \(a_i(v)=l(v)u,\ b_i(v)=m(v)v_0\)
on **both** original modules by restriction, for any linear forms
\(l,m\) on \(S\) and any \(e(u,v_0)=1\). Thus (7) gives common
translations by \(l\wedge m\), which span all alternating forms
on \(S\). These translations are transitive on pairs with the
given difference \(L\) on \(H\). In fact one factor has initial
space \(S\), so its entire form can be translated arbitrarily,
and the other form on \(H\) is then its restriction plus \(L\).
Thus the larger form is uniform to \(o(1)\) on each initial class.
Average over classes in a random basis of \(H\) extended to \(S\).
By the signed count with the localisation test, conditional on both
starting dimensions the first forms are independent uniform forms
in the limit.

At step \(j\ge2\) fix the earlier original forms. A character is
specified by two wedges \(w_i\in\bigwedge^2 F_{i,j}\). If their
sum in \(\bigwedge^2 S\) is nonzero, the same choice of \(l,m\)
detects it by (7) at \(k=j\).

Otherwise a nontrivial character is a common nonzero wedge \(w\)
on \(F_{0,j}\cap F_{1,j}\), by extending a basis of the intersection
to bases of the two spaces and then of their sum. Apply (7) at
\(k=j-1\) to \(N_0,N_1,C\). Partition by earlier auxiliary forms
through \(j-2\). Choose \(l,m\) on \(S\) with
\((l\wedge m)(w)=1\). Use (5) at \(a\) to set all \(x_i\) values
zero and the values of \(z_i\) to \(l(x_i)u\).
At \(b\) set the values of \(x_i\) to \(m(x_i)v_0\) and those
of \(z_i\) to zero. At the prefix use zeros everywhere.
The translation at step \(k\) is then
\[
                        (0,0,\pi^*(l\wedge m)).
\]
Indeed on the lifts the first map into \(C[2]\) takes values in
the second copy of \(U\), which pairs with the first copy at \(b\).
On \(\iota S\) it vanishes and the second map takes values in the
isotropic second copy.

Consequently this translation preserves **all** the imposed original
history, including the two forms at \(j-1\). Formula (4) makes the
character at \(j\) a function of these data and the auxiliary form
at \(j-1\), and the translation reverses its sign. For the finite
Fourier argument define that function to be zero when orthogonal
lifts do not exist. This exceptional condition is translation
invariant and never occurs on the specified actual history.
The resulting mean is zero in the limit. There are only boundedly
many histories in this calculation.

Thus, given the two starting dimensions, the two strings have
independent uniform alternating transitions at every fixed finite
depth. For a finite prescription it suffices to reach \(b_i\) at
the required step on each side, since the parity prevents any
further decrease. The probability of never reaching \(b_i\) in
the limiting chain is zero, since there is a positive chance of
decreasing from each larger state. The same holds for the pair
by the union bound. Summing over the local families gives (1).

### What is being counted

The simultaneous inputs are the weighted first difference (2)
with a prescribed local reading when the signs differ,
the use of \(Z\) to force the extra coordinates in (5), and the
restricted test (7). The latter is a proof adaptation of Smith I,
not an assertion that the direct sum satisfies its full readiness
hypothesis. The numerical check at 5603 only checks the eigenvalue
input. No empirical sampling of the joint distribution enters the
proof. On a negative sign, almost surely the coefficient rank and
the divisible primary corank sum to one. The joint law of the
finite quotients does not separate these alternatives.
