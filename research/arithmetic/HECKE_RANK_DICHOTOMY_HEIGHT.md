# Two ranks in one totally real tower, by height

One curve has rank zero throughout the tower. Its twist by a single
prime gains one independent point for **each** character of each
finite field in the tower, using the low-corank converse. The prime
is the first label of one infinite sequence. The choice of curve,
twist and sequence is made once.

Write \(C_2=\mathbb Z/2\), \(X(D/L)=\operatorname{Sha}(D/L)[2^\infty]\)
and \(S(D/L)=\operatorname{Sel}_{2^\infty}(D/L)\) with the full
Kummer conditions. Order rational isomorphism classes by
\(H=\max(4|a|^3,27b^2)\) in a short integral equation
\(y^2=x^3+ax+b\) with no common fourth and sixth power scaling.

**Theorem 1 (One tower per curve).**
A positive lower proportion of **all** elliptic curves \(A/\mathbb Q\)
admit increasing good primes \(p_1,p_2,\ldots\) acting as transpositions
on \(A[2]\), with \(p_i\equiv1\bmod840\) and \(p_j\equiv1\bmod p_i\)
for \(j>i\), with the following properties. Put
\[
 P_T=\prod_{i\in T}p_i,\quad A_T=A^{(P_T)},\quad B=A^{(p_1)},\qquad
 K_m=\mathbb Q(\sqrt{p_1p_i}:2\le i\le m),\quad K_\infty=\bigcup_m K_m .
\]
Thus the generators use pairs of individual prime labels with one
common label. The fields are totally real of degree \(N_m=2^{m-1}\).
We take \(K_1=\mathbb Q\).

For every finite \(T\subset\mathbb N_{\ge1}\), including the empty
set, put \(t=|T|\), \(\epsilon=t\bmod2\). Simultaneously
\[
 S(A_T/\mathbb Q)\simeq(\mathbb Q_2/\mathbb Z_2)^\epsilon
                         \oplus C_2^{\,t-\epsilon}.                 \tag{1}
\]
On every even support the rank is zero and \(X(A_T/\mathbb Q)=C_2^t\).
At every level \(m\ge2\),
\[
 \operatorname{rank}A(K_m)=0,\qquad
 |X(A/K_m)|=2^{m\,2^{m-1}},\qquad
 \operatorname{corank}_{\mathbb Z_2}S(B/K_m)=N_m.                 \tag{2}
\]
More generally, for **every** finite subfield \(F\subset K_\infty\),
put \(n=[F:\mathbb Q]\) and let \(r(F)\) count the rational primes
ramifying in \(F\). Then
\[
 \operatorname{rank}A(F)=0,\qquad
 \log_2|X(A/F)|=n\,r(F),\qquad
 \operatorname{corank}_{\mathbb Z_2}S(B/F)=n.                     \tag{3}
\]
This includes \(X(A/\mathbb Q)=0\). These assertions use no rank
converse or finiteness conjecture.

**Corollary 2 (Ranks and orders of vanishing).**
With the [all-prime Selmer converse, Theorem 1.1 at two](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3),
on the very same sequence
\[
 \begin{aligned}
 \operatorname{rank} A_T(\mathbb Q)
     &=\operatorname{ord}_{s=1}L(A_T,s)=\epsilon,&
 X(A_T/\mathbb Q)&\simeq C_2^{\,t-\epsilon},\\
 \operatorname{rank} A(F)&=\operatorname{ord}_{s=1}L(A/F,s)=0,&
 \operatorname{rank} B(F)&=\operatorname{ord}_{s=1}L(B/F,s)=n .
 \end{aligned}                                                    \tag{4}
\]
All these full Tate–Shafarevich groups are finite. The rational
character twists of \(B\) for \(K_m\) run through exactly the odd
supports in \([m]\). In particular their central derivatives are all
nonzero. No leading-term formula is used.

For instance \(K_3\) has four characters. On the \(A\) side the
supports are \(\varnothing,12,13,23\), with primary orders \(1,4,4,4\).
On the \(B\) side they are \(1,2,3,123\), with primary orders
\(1,1,1,4\) by (4). The rank-zero side over \(K_3\) has primary
order \(2^{12}\). Multiplying its four rational orders accounts for
only six of the twelve bits.

The [construction at 431](HECKE_RANK_DICHOTOMY.md) gives a model
for fixing a base before the depth. We extend its prime choice to
any residual \(S_3\) curve having multiplicative reduction
of odd discriminant valuation at a prime greater than 7. At composite conductor the induced Kummer conditions must
be checked separately at each multiplicative prime. We combine
the [signed height insertion argument](HECKE_PFAFFIANS_HEIGHT.md#choosing-the-fixed-primes)
with the [simultaneous difference row](HECKE_TWO_HEIGHT.md#2-simultaneous-comparison),
including a kernel argument for different base conditions. This makes
two candidate bases disagree on every pair and ensures that adding
other labels never changes either entry. Infinite Ramsey then gives
one base with the complete matrix on all supports.

For comparison, [Costa–Lozano-Robledo, Theorem 1.2(3) and §5.1](https://arxiv.org/pdf/2610.31925v2#page=2)
construct independent squarefree generators with prescribed signs.
In their all-negative case exact growth follows in the branch with
simple zeros on every nonidentity character. Here the odd supports
give corank one on **every** character, paired with a second curve
of rank zero over the same fields. The height input is the
[large-family count and strict Selmer average](HECKE_RADO_FAMILY.md#positive-lower-density-by-height)
over a fixed biquadratic extension. The growing fields enter only
after that count.

## 1. Candidate bases and prime progressions

We first allow an arbitrary elliptic curve \(E/\mathbb Q\) with
\(S_3\) acting on \(V=E[2]\). Let \(M>1\) be a squarefree product
of primes \(\ell>7\) of multiplicative reduction with **odd**
minimal discriminant valuation. A single such prime suffices.
Write \(R\) for the product of the other odd bad primes. Fix any
unit class \(c\bmod M\) with \(\prod_{\ell\mid M}(c/\ell)=-1\).
Consider the whole set
\[
 \mathcal D=\{d\in\mathbb Z\setminus\{0\}:\ d\text{ squarefree},
     \ (d,M)=1,\ \operatorname{Sel}_2(G_d/\mathbb Q)=0\},
 \qquad G_d=E^{(d)} .
\]

**Proposition 3 (At most one exception).**
For each fixed \(E,M,c\) as above, all but at most one \(d\in\mathcal D\)
give \(A=G_d\) as in Theorem 1 with the additional requirements
\[
       p_i\equiv c\bmod M,\qquad
       p_i\equiv1\bmod\operatorname{lcm}(840,R,|d|).              \tag{5}
\]
In fact the first Cassels–Tate matrix on every \(A_T\) in the
singleton basis will be the complete graph matrix. The exception
may depend on \(c\). The local conditions of the bases may differ.

Take any two distinct labels \(d_0,d_1\) in the set. Write
\(G=G_{d_0}\), \(G'=G_{d_1}\) and \(\delta=d_0d_1\) in squareclasses.
Require (5) for both labels, as well as \(p_j\equiv1\bmod p_i\)
for \(j>i\). At each step this is a reduced progression by the
Chinese remainder theorem. The residual sign field is generated
by the square root of the minimal discriminant. Since \(p\equiv1\bmod8\)
and \(p\equiv1\bmod R\), reciprocity gives sign \(-1\) by the choice
of \(c\), hence transposition Frobenius.

Let \(\Sigma\) consist of two, infinity and the primes dividing
\(MRd_0d_1\). Each vertex is locally square at \(\Sigma\) except
possibly above \(M\). There both bases retain multiplicative
reduction with the same odd valuation, so an unramified twist
preserves the local Kummer condition by
[Mazur–Rubin, Lemma 2.10(iii)](https://arxiv.org/pdf/0904.3709#page=7).
Outside \(\Sigma\) at each selected vertex the twist switches the
unramified line to the unique transverse singular line. All other
good odd conditions stay unramified. We use
[Mazur–Rubin, Lemma 2.11](https://arxiv.org/pdf/0904.3709#page=7)
and [Klagsbrun–Mazur–Rubin, Lemmas 3.7, 5.2 and 5.4](sources/klagsbrun-mazur-rubin-disparity-1111.2321v4.pdf#page=12).

To get common classes use the [common vertex condition](HECKE_TWO_FIXED.md#common-vertices-across-different-bases).
Write \(\mathcal H\) for the classes of \(H^1(\mathbb Q,V)\)
unramified outside \(\Sigma\), and impose at every chosen \(p\)
\[
                     \operatorname{loc}_p\mathcal H=0.            \tag{5a}
\]
In the direct sum of local cohomology at \(\Sigma\) the image of
\(\mathcal H\) is Lagrangian by [the proof of Theorem 3.9](sources/klagsbrun-mazur-rubin-disparity-1111.2321v4.pdf#page=7).
It meets each product of base Kummer conditions trivially by
base vanishing. This also gives injectivity on \(\mathcal H\),
hence finiteness.

On either base the singleton switch at \(p_i\) gives a line.
Indeed localization injects into the ramified line and the dimension
changes parity by that same theorem. By reciprocity and (5a) the
singleton class localizes at \(\Sigma\) orthogonally to the image
of \(\mathcal H\), hence inside that image. It also satisfies the
base conditions there, so localizes to zero. It thus belongs to
both switched spaces. Write \(x_i\) for this common generator.
Separate ramification proves independence even modulo \(\mathcal H\).

Require each new prime to give zero localizations of all earlier
classes. Reciprocity gives the reverse zeros by transversality.
On any support \(T\) the two-Selmer space for either base is then
\(\langle x_i:i\in T\rangle\), since subtracting the ramified
coordinates leaves a base class. This is the
[graph kernel argument](HECKE_RADO_FAMILY.md#the-exact-graph-criterion).
Use \(B_T^G,B_T^{G'}\) for the first forms on these spaces,
reading \(1/2\) as one. Until the final selection the indices refer
to the unthinned list.

## 2. A joint choice at the next prime

**Lemma 4 (Preserving entries while prescribing differences).**
Suppose \(a\) vertices satisfy (5a) and have zero pairwise
localizations. One can
adjoin a larger vertex \(j\) in the prescribed progression with
(5a) and zero row, keep every old pair entry unchanged upon inserting \(j\),
and preserve each new entry on \(i,j\) when any old third vertex
is inserted. This holds on both bases. At the same time the \(a\) bits
\[
           B_{\{i,j\}}^G(x_i,x_j)+B_{\{i,j\}}^{G'}(x_i,x_j)
                     \qquad(1\le i\le a)                          \tag{6}
\]
can be prescribed arbitrarily. Here the insertion tests compare
pairs with triples. The same changes apply in the presence of
any further vertices of the list.

**Proof.** Write \(j\) for the fresh prime as well as its label.
Use the [signed comparison formula (2)](HECKE_PFAFFIANS_HEIGHT.md#local-comparison)
for the difference of two first forms. For a character \(\chi\)
it uses the diagonal and sum sequence on the induced module
\(V\oplus V\), whose coordinates are interchanged by \(\chi\).
For a common pair of cocycles \(x,y\) the formula uses a primitive
\(d\gamma=x\cup_e y\), where \(e\) is the binary Weil pairing, and
local lifts through the sum satisfying the induced Kummer condition.
See [Morgan–Smith, Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
and [Example 4.6 and (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35).

First, the change from \(G\) to \(G'\) on a pair is independent
of its surrounding support. Use \(\chi_\delta\) in this formula.
At all vertices the character splits by reciprocity and the
congruences, so the split lift \((x,0)\) works and the local term
vanishes. At a nonsplit place dividing \(\delta\) the ratio of
the surrounding products is square there. The same holds at two
and infinity. At any remaining nonsplit odd place it is a unit
and becomes square in the unramified quadratic extension. The
induced local conditions therefore agree, so the same lifts give
the same terms. This proves the assertion even for composite
\(\delta\). Likewise, insertion of one vertex \(k\) on a fixed
pair for \(G\) has an effect independent of all other vertices.
Use \(\chi_{p_k}\), split at all other vertices by reciprocity.
At \(p_k\) the inputs vanish locally and one can use the same
coboundary lift. Elsewhere the preceding square comparison applies.
Thus it suffices to handle the three orders of insertion for \(G\)
and the pair differences (6).

### Inserting the latest vertex

First require (5a) and the zero row on the old list. This is possible in the
progression by simultaneous evaluation below. For each old pair \(i,l\) choose
the primitive \(\gamma_{il}\) for \(x_i,x_l\) as in the
[signed joint law](HECKE_PFAFFIANS_HEIGHT.md#joint-law).
The cup class is zero by local isotropy and Brauer reciprocity.
Outside \(\Sigma\) and the old vertices, remove extra inertia from
each primitive by adding the corresponding signed prime characters.
Indeed its differential there is unramified so its restriction to
inertia is a character, necessarily zero or the tame quadratic one,
and continuity leaves only finitely many to remove.
Fix a reference candidate \(j_0\) of this row outside the ramification
of the cochains. Compare insertion of \(j\ne j_0\) with insertion
of \(j_0\) on this pair. The character of \(jj_0\) splits at all
old vertices and **every** old bad prime, by equal residues at
\(M\) and residue one at the other prescribed primes. It also
splits at two and infinity. Only \(j,j_0\) contribute. Their sum is
\[
 \psi_{il}(\mathrm{Fr}_j)+\psi_{il}(\mathrm{Fr}_{j_0}),\qquad
 \psi_{il}(\sigma)=\gamma_{il}(\sigma)+e(P,x_l(\sigma)),\quad
                    (\sigma-1)P=x_i(\sigma).                     \tag{7}
\]
Indeed the inputs are locally zero at both primes. Substituting
the lift \(d(P,0)\) pairs the ramified character with the unramified
bit displayed here. The ambiguity in \(P\) is orthogonal to
\((\sigma-1)V\). At other good unramified places use unramified
lifts, choosing candidates away from the finite exceptional set
as in the [insertion proof](HECKE_PFAFFIANS_HEIGHT.md#choosing-the-fixed-primes).
Hence preserving the old entries amounts to one specified value
of (7) for each old pair.

### Inserting earlier vertices and comparing the two bases

For each \(i\) take the characters \(\chi\) of \(p_k\) for every
old \(k\ne i\), and also that of \(\delta\). Compare \(G^{(p_i)}\)
with its twist by \(\chi\). In the first case the two spaces are
the singleton line and the \(i,k\) plane. In the second both are
the same singleton line. In either case the intersection is a
line, so the sum of forms on it is zero. By
[Morgan–Smith, Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=36)
there is an induced Selmer lift of \(x_i\). Choose it before \(j\).
After adjusting a coboundary write it as
\[
            X_{\chi,i}=(x_i,0)+\Delta b_{\chi,i},\qquad
                         db_{\chi,i}=\chi\cup x_i,                 \tag{8}
\]
with \(\Delta\) the diagonal.

Twisting the two curves further by \(j\) leaves the induced
conditions unchanged away from \(j\). It is square at the older
vertices, \(2,3,5,7,\infty\) and every divisor of \(Rd_0d_1\).
At any remaining nonsplit place the unit \(j\) becomes square
over the unramified quadratic extension. At a remaining split
place both copies have good reduction or multiplicative reduction
of odd valuation, so their unramified twists preserve both Kummer
conditions. This checks every divisor of \(M\) individually.

At \(j\) the character splits. The old lift is unramified, with
two equal coordinates in the unramified line because \(x_i\)
localizes to zero. Their common bit is
\[
                  b_{\chi,i}(\sigma)\bmod(\sigma-1)V,\qquad
                           \sigma=\mathrm{Fr}_j .                 \tag{9}
\]
For \(\chi=\chi_{p_k}\) require zero. The lift then survives the
switch at \(j\), so the change on \(x_i,x_j\) on inserting \(k\)
is zero by the same radical criterion.

For \(\chi=\chi_\delta\) the bit (9) is exactly (6). Here the
[difference row test (3)](HECKE_TWO_HEIGHT.md#the-local-test-for-each-entry)
needs care because the two bases can have different local conditions.
Zero suffices as before. Conversely if (6) vanishes, the sum form
on the common plane vanishes, and there is a new lift of \(x_i\).
Its two local coordinates at \(j\) agree in the ramified line.
Adding a multiple of \(\Delta x_j\) kills them. The difference
from the old lift now lies in the old induced Selmer group and
projects to zero. By the diagonal and sum sequence it is
\(\Delta z\) for a class in the Selmer group with **sums** of
the two old local conditions. Outside \(\Sigma\) and \(p_i\)
these sums are unramified. At \(p_i\) they give the same ramified
line. Subtracting a multiple of \(x_i\) puts \(z\) in \(\mathcal H\).
Thus \(z\) vanishes at \(j\) by (5a) and the zero row. This forces
(9) to vanish, without identifying the old kernel with a line.

### Independence in one quotient

By continuity and compactness all actions, cochains and residue
conditions factor through one finite Galois quotient at this step.
On elements fixing \(V\)
the \(x_i\) and a basis of \(\mathcal H\) jointly evaluate onto
\(V^{a+\dim\mathcal H}\), even after fixing the abelian data.
Indeed \(H^1(S_3,V)=0\) by the order-three subgroup.
A proper image would be killed by a nonzero combination of the
projections by simplicity and scalar endomorphisms, contradicting
independence by inflation–restriction. The image has no nonzero
trivial quotient, as in the
[progression proof](HECKE_RADO_FAMILY.md#the-exact-graph-criterion).
Projecting to the binary coinvariants at a fixed transposition gives
(5a) and the zero row with relative density \(2^{-\dim\mathcal H-a}\)
in the progression. The \(a+1\) characters of all old primes and
\(\delta\) are independent over the residual field. Each old prime
separates its own character by inertia. The nonsquare \(\delta\)
is prime to \(M\), whereas the unique quadratic subfield of the
residual field ramifies at every divisor of \(M\). We can therefore
choose the character vector and all old evaluations independently
on the residual kernel.

For \(g,h\) fixing \(V\) put \(w=[g,h]\). Then \(w\) fixes all
abelian data and kills every ordinary \(V\)-cocycle, preserving (5a).
Comparing \(gh\) and \(hg\) in the two differentials gives
\[
 \begin{aligned}
 \gamma_{il}(w)&=e(x_i(g),x_l(h))+e(x_i(h),x_l(g)),\\
 b_{\chi,i}(w)&=\chi(g)x_i(h)+\chi(h)x_i(g).
 \end{aligned}                                                    \tag{10}
\]
Left multiplication of a candidate Frobenius by \(w\) translates
(7) and (9) by these values, reducing the second line in the
coinvariants. It preserves the row. To flip just one (7), take
both character vectors zero and use evaluations supported on
\(i\) for \(g\) and \(l\) for \(h\) with pairing one. To change
just one block of (9), take \(g\) with the corresponding unit
character vector and **all** evaluations zero. Take \(h\) with
zero characters and arbitrary evaluations. Then the first line
vanishes, and the second gives every desired bit in that block.

These translations are bijections over each fixed residual
transposition and residue datum. The tests are conjugacy invariant
by their local interpretations. Thus for the zero row, all the
chosen values in (7) and (9) occur jointly by
[Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3).
More precisely the relative natural density in the progression
of the sufficient tests including the zero row is
\(2^{-\dim\mathcal H-2a-3\binom a2}\), from (5a), \(a\) row bits, \(\binom a2\)
primitive bits and \(a(a-1)+a\) lift bits. This is a finite-step
count. \(\square\)

## 3. Fixing the base and counting it

Start with the empty list and iterate Lemma 4, requiring one in
every position of (6). Every stage has finitely many requirements
and admits arbitrarily large primes. For a triple the three
insertion orders were all covered at the stage of its largest
vertex. Independence of surrounding support and repeated deletion
therefore identify each matrix entry on **any** finite set with
the entry on its pair, on both bases.

Colour each pair by the unique base with entry one. Select the
first vertex, keep an infinite tail of one colour from it, and
repeat on successive tails. An infinite subsequence of the selected
vertices has a common outgoing colour, hence all pairs of this
subsequence have that colour. Set \(A\) equal to that base and
renumber the subsequence \(p_1,p_2,\ldots\). Now fix \(B=A^{(p_1)}\).
For every finite support we have
\[
 \operatorname{Sel}_2(A_T/\mathbb Q)=\langle x_i:i\in T\rangle,\qquad
                  B_T^A=I_t+\mathbf1\mathbf1^{\mathsf t} .        \tag{11}
\]
Here the **Selmer graph** is empty while the **pairing graph** is
complete. The same list works for every support and field.
Since at least one of any two candidates works, at most one fails.
This proves the selection in Proposition 3.

For the height conclusion take an output \(E\) of the
[height construction](HECKE_RADO_FAMILY.md#positive-lower-density-by-height).
It has residual image \(S_3\) and zero two-Selmer. Before the
switches at 3 and 5 its minimal discriminant is \(-N_0\), with
\(N_0>1\) squarefree and prime to 210. Take \(M=N_0\). Its primes
remain of type \(I_1\). Choose one \(c\) per \(E\). Here 7 is good
with three-cycle Frobenius and \(-7\) is square at two. The twist
leaves all Kummer conditions unchanged, including the switched
lines at 3 and 5 by the [height local checks](HECKE_FOUR_HEIGHT.md#1-the-curves-and-the-local-conditions).
Thus \(1,-7\in\mathcal D\). At least one of
\(E,E^{(-7)}\) gives (11). The second has discriminant valuation
six at 7 by twisting a good model, so is minimal and bad there.
The first is good there. Thus the chosen \(A\) recovers \(E\),
and \(H(A)\le 7^6 H(E)\). This counts the rank-zero bases themselves.
In the notation of the [height count](HECKE_RADO_FAMILY.md#positive-lower-density-by-height),
the input family has count asymptotic to \(C_{\mathcal F}X^{5/6}\)
with \(C_{\mathcal F}>0\). The mean of the size minus one of the
Selmer group strict at 3 and 5 is \(1/2\) by
[Paterson, Proposition 2.13 and Corollary 5.14](https://arxiv.org/pdf/2401.08836v1#page=27)
with \(\mathbb Q(\sqrt{-3},\sqrt5)\). Hence at least half in lower
density have zero strict group. The injective switches at 3 and 5
cost at most \(15^6\) in height. Consequently
\[
 \liminf_{X\longrightarrow\infty}
 \frac{\#\{A:H(A)<X,\ A\text{ admits (11) as above}\}}{X^{5/6}}
                \ \ge\ \frac{C_{\mathcal F}}{2\cdot105^5}>0.       \tag{12}
\]
The entire short-model box contains
\((C_{\rm box}+o(1))X^{5/6}\) pairs, with
\(C_{\rm box}=4/(4^{1/3}\sqrt{27})\). Dividing the bound in (12)
by \(C_{\rm box}\) gives a positive lower proportion among all
rational isomorphism classes even before removing nonminimal
models from the denominator. There is no
height charge for \(p_1\) since the counted curve is \(A\).
We assert no joint height bound on the pair \(A,B\).

## 4. Every rational character

The radical of (11) is zero for even \(t\), and the all-ones line
for odd \(t\). Indeed a kernel vector must be constant with value
equal to its coordinate sum. Write \(S=S(A_T/\mathbb Q)\).
There is no rational two-torsion by the \(S_3\) action. Thus
\(\operatorname{Sel}_{2^j}=S[2^j]\) by torsion inclusion and
Kummer, and the radical is \(2S[4]\) by
[Morgan–Smith, Theorem 1.3 and Example 1.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5).
For a cofinitely generated two-primary group this dimension counts
one per divisible summand and one per finite cyclic factor of
order at least four.

Kummer identifies the finite quotient of \(S\) by its divisible
subgroup with the corresponding quotient of \(X(A_T/\mathbb Q)\).
That quotient has a perfect alternating pairing, so each cyclic
order occurs with even multiplicity. Indeed a generator of maximal
order pairs to that order with a second generator, giving a
nondegenerate direct summand, and one repeats on the orthogonal
complement. See [elliptic alternation and duality](HECKE_SQUAREFREE_FOUR.md#why-the-answer-stops-at-four).
Thus a radical of dimension at most one excludes all higher finite
orders. The corank is \(\epsilon\), proving (1) since
\(\dim S[2]=t\). In even dimension Kummer gives rank zero and the
asserted group. In odd dimension the sole divisible direction could
at this stage come from points or from Sha.

By prime valuations \(p_1p_i\) for \(2\le i\le m\) are independent
squareclasses spanning all even supports. Any finite \(F\) in the
union lies in some \(K_m\), with character group a binary subspace
\(W\) of those supports, \(|W|=n\). The characters on \(A\) give
\(A_T\) for \(T\in W\), and on \(B\) give \(A_{T\triangle\{1\}}\).
The rational point spaces after tensoring with \(\mathbb Q\) split
into these eigenspaces by descent. Hence \(A(F)\) has rank zero.
Also \(V(F)=0\), since a multiquadratic field intersects the
residual field in at most its sign field and the order-three
subgroup fixes no nonzero vector. In particular \(A(F)\) is finite
of odd order.

For \(D=A,B\) the signed restriction and trace maps \(i_T,t_T\)
on Selmer groups between the rational twists and \(D/F\) preserve
local Kummer conditions by restriction and norm. They obey
\[
 t_T i_T=n,\qquad t_U i_T=0\ (U\ne T),\qquad
                         \sum_{T\in W} i_T t_T=n.                 \tag{13}
\]
Indeed the maps come from the isogenies between the product
of the rational twists and the Weil restriction. Over \(F\)
these maps are the character table and its transpose, by the
twist identifications. Their composites are multiplication by
\(n\) already as morphisms, hence also on the Selmer groups by
Shapiro and Kummer compatibility. The same identities hold on Sha.
The kernel and cokernel of the sum of restrictions on \(S\) are killed by \(n\), hence
finite by cofiniteness. Equation (1) now gives corank \(n\) for
\(B/F\) and finite \(X(A/F)\). The same finiteness and odd point
group arguments apply to \(A_T/L\) for every \(T\in W\) and
intermediate \(L\), since all the corresponding rational supports
are even.

## 5. The integral contribution of ramification

The [order calculation at 431](HECKE_RANK_DICHOTOMY.md#the-local-contribution-to-the-order)
uses two local properties of the tower. We verify both for (5)
and spell out the count, since (13) alone loses powers of two.
Compare [Qiu, Theorem 2.1](https://arxiv.org/pdf/1003.4393#page=8),
which assumes finiteness of the full Sha groups. Only primary
finiteness is needed here.

At every old odd bad prime all even products are squares, by the
common residues modulo \(M\) and the ones at odd primes dividing
\(Rd\). They are also squares at two and infinity.
At \(p_i\) every other \(p_j\) is square by reciprocity.
Consequently in \(F\) the prime \(p_i\) splits completely unless
the coordinate \(i\) is active on \(W\), meaning that some \(T\in W\)
contains it. In that case the local extension is exactly the
ramified quadratic \(\mathbb Q_{p_i}(\sqrt{p_i})\). No other
prime ramifies. Thus \(r(F)\) is the number of active coordinates.

Consider a quadratic step \(L'/L\) in a chain to \(F\), with
involution \(g\), and a curve \(D=A_T\) over \(L\) as above.
Write \(D^-\) for its twist by this step, represented by adding
one character in \(W\). Put \(Y=X(D/L')\), \(Y_+=X(D/L)\),
\(Y_-=X(D^-/L)\). We claim
\[
       \log_2|Y|=\log_2|Y_+|+\log_2|Y_-|+
                     \#\{v\text{ of }L\text{ ramified in }L'\}.   \tag{14}
\]

First, restriction on primary Weil–Châtelet classes identifies
the lower group with the invariants upstairs, by inflation–restriction
and the odd order of \(D(L')\). It follows that \(Y^g/Y_+\)
embeds in the sum of the local restriction kernels. At split
places these are zero. At other unramified places the curve has
good reduction of odd residue characteristic, since even a ramified
twist at a label prime can occur only where the local step splits
or ramifies. Unramified restriction detects the Kummer condition
on torsion of two-power order by unchanged inertia.

At a ramified place use the good curve \(A\) upstairs. In local
inflation–restriction the formal subgroup contributes no cohomology
by unique two-divisibility. On the finite reduction group the action
is trivial or negation according as \(D\) was good or a ramified
twist. Its first cohomology is respectively the two-torsion or
the quotient by doubles, both of order two by transposition
Frobenius and residue degree one.

All tuples in these kernels occur. Lift them to local cohomology
on \(D[2]\), zero elsewhere, and include into \(D[2^j]\). By
[finite Poitou–Tate duality, (3.7)](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=13)
the obstruction modulo Kummer conditions pairs with the dual
\(2^j\)-Selmer group, here the same Selmer group. By adjunction
only its image under \(2^{j-1}\) in two-Selmer matters. That image
is zero for large \(j\) by finiteness of \(S(D/L)\). The resulting
global class has the prescribed localizations and becomes locally
trivial above. This proves surjectivity onto the sum, as in
[signed descent](HECKE_SHA_EXPONENT.md#the-extra-invariant-classes-and-the-order-in-every-degree).

Finally \((1-g)Y\) is the restricted copy of \(Y_-\). Indeed
restriction of \(Y_-\) is injective by the same odd point argument,
and its adjoint signed trace is onto by perfect primary pairings
and [Morgan–Smith, Corollary 4.9](https://arxiv.org/pdf/2206.13403#page=14).
Their composite on \(Y\) is \(1-g\). Counting its kernel and
image proves (14).

Expand (14) down a chain \(\mathbb Q=F_0\subset\cdots\subset F_b=F\)
of quadratic steps, using successive basis vectors of \(W\).
The leaves run once through \(W\) and contribute
\(\sum_{T\in W}|T|=nr(F)/2\) by (1), since every active coordinate
is one on half the space. If \(p_i\) first ramifies at step \(j\)
it splits completely below, so there are \(2^{j-1}\) ramified
places at each of \(n/2^j\) nodes. The local extension is exhausted
at this step. This adds exactly \(n/2\) per active coordinate.
Together these counts give (3), including the trivial field by
the empty sum. All \(m\) coordinates are active for \(K_m\) when
\(m\ge2\), proving (2) and completing Proposition 3 and Theorem 1. \(\square\)

## 6. The converse and the analytic product

For Corollary 2 use the stated external theorem of 7 October 2026
only on the rational curves \(A_T\), at \(p=2\). Equation (1)
verifies its full Selmer corank hypothesis in both cases. It gives
the two rational ranks and finiteness of the entire Sha group.
Kummer now identifies the divisible subgroup in (1) with the
points, giving exactly the rational primary groups in (4).

Every character space of \(B(F)\otimes\mathbb Q\) therefore has
dimension one. The field Sha groups of both curves are finite by
(13), since the trace targets are finite and the common trace kernel
is killed by \(n\) and finite by finite descent. Finally
\[
 L(A/F,s)=\prod_{T\in W} L(A_T,s),\qquad
 L(B/F,s)=\prod_{T\in W} L(A_{T\triangle\{1\}},s).
\]
Indeed for either curve the induced rational \(\ell\)-adic
representation from \(F\) is its Tate representation tensored
with the regular representation, which splits into these quadratic
characters. Locally, induction splits over the places above the
given prime. In each summand the inertia invariants consist of
one copy of the local inertia invariants per residue coset, cyclically
permuted by Frobenius with return map the upstairs Frobenius.
Taking the Euler determinant thus gives the local factor with
the residue degree in the exponent, including at ramified primes
(choose \(\ell\) different from that prime). This proves the products
in the convergence region and gives continuation by the rational
factors. Adding their orders proves (4). \(\square\)

The proof is internal. The [separate audit of the accepted converse](MORDELL_RAY_CASSELS_TATE_PAIRING.md)
is incomplete. The prime list is existential. The density of the
finite tests gives no size bound after Ramsey selection.
