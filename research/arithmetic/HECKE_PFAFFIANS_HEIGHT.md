# Uniform Cassels–Tate matrices and binary codes by height

A positive lower proportion of rational elliptic curves support the
following experiment. Choose any finite number of labels. Give each
label a fixed prime. One more prime \(q\) supplies a uniform alternating
matrix \(M(q)\) on the labels, and **every even principal Pfaffian**
is a test for the first pairing on the corresponding twist to have
zero radical. A fixed choice of primes works simultaneously on all
subsets. The moving primes have absolute prime density \(1/6\).
Every binary linear code has a uniform realization by these tests.

There is also a single weight-\(3/2\) cusp form per curve. The
[coefficient construction](#3-one-fourier-expansion) uses the
project's accepted rank converse for calibration. It gives exact
central-value **ratios**. Reading the pairing tests as squarefree coefficient
bits needs a further [relative two-part comparison](#4-the-two-adic-comparison).
The December elliptic quotient theorem suffices as an explicit
assumption, as does strong elliptic BSD. The pairing and coding
results in Sections 1–2 use neither analytic input. With a
[moving prime squared](#5-universal-coefficient-coding-with-a-prime-square)
the same integral form realizes every binary linear code without
a leading-term input. Both populations have density \(1/6\). The
squarefree construction uses all negative three-cycles. The
prime-square construction selects by the trace modulo four and a
fixed quadratic character.

## 1. The moving form

Use every output \(E\) of the [height construction](HECKE_RADO_FAMILY.md#positive-lower-density-by-height)
and also allow \(G=E^{(-7)}\) as in the
[four-prime construction](HECKE_FOUR_HEIGHT.md#1-the-curves-and-the-local-conditions).
Write \(G=E\) when the extra twist is omitted. Before all switches
the semistable seed has minimal discriminant \(-N_0\), with \(N_0\)
odd and squarefree, prime to \(3\cdot5\cdot7\). Write \(J\subseteq
\{3,5,7\}\) for the actual switches and \(s=|J\cap\{3,5\}|\). Then
\[
 N=N_G=N_0\prod_{v\in J}v^2,\qquad
 \mathbb Q(V)^{A_3}=\mathbb Q(\sqrt{-N_0}),\qquad V=G[2].
\]
Indeed at a switch the good cubic becomes type \(I_0^*\) with
discriminant valuation six and conductor exponent two, including at
three, by [Tate's algorithm, steps 34–37](sources/cremona-modular-elliptic-curves-chapter3.pdf#page=6).
The residual action is unchanged. The sign field splits at 7, so
\(N_0>1\). In particular \(N\) is never a square.

Order rational isomorphism classes by \(H=\max(4|A|^3,27B^2)\)
in short integral models with no common fourth and sixth power
scaling. Even using just \(G=E\), the lower limit of the count
below \(X\) divided by \(X^{5/6}\) is at least
\(C_{\mathcal F}/(2\cdot 15^5)>0\) in the notation of the height
construction. The total is \(O(X^{5/6})\). No choice depending on
the code, a dimension or a bound on primes enters this count.

Among good primes congruent to \(i\bmod4\), \(i=1,3\), write
\(\mathcal P_i\) for transpositions and \(\mathcal Q_i\) for
three-cycles on \(V\). Use the marked graph \(A\) of
[the graph criterion](HECKE_RADO_FAMILY.md#the-exact-graph-criterion).
The two bases have the same Kummer conditions, base two-Selmer
zero and the same vertex classes \(a_p\), ramified at their own
prime and unramified at the other vertices. For a finite set \(T\)
of vertices let \(D_T=\prod_{p\in T}p^*\), with \(p^*=(-1/p)p\),
and \(K_T=\ker A[T]\) in the basis \(a_p\), extended by zeros.
Let \(B_T(u)\) be the first Cassels–Tate form of \(G^{(uD_T)}\)
on its two-Selmer group, with \(1/2\) read as \(1\) in \(\mathbb F_2\).

**Theorem 1 (Signed uniformity and simultaneous restrictions).**
For any good odd three-cycle prime \(q\) and every \(T\),
\[
 \operatorname{Sel}_2(G^{(q^* D_T)})=K_T,\qquad
 B_T(q^*)+B_T(1)
 \ \text{agree on intersections as }T\text{ varies}.              \tag{1}
\]
On any fixed edgeless pool \(X\) of size \(m\), the entries
\(M_{ij}(q)=B_{\{i,j\}}(q^*)(a_i,a_j)\) are jointly uniform in
natural density. This holds in every compatible fixed reduced
progression, in particular on all of \(\mathcal Q_3\). On \(T\subseteq X\)
the actual matrix is \(M(q)[T]+C_T\) with fixed entries
\[
 (C_T)_{ij}=(B_T(1)+B_{\{i,j\}}(1))(a_i,a_j).
\]
One can choose \(X\subset\mathcal P_1\) arbitrarily large with
**all** \(C_T=0\), even on odd supports.

### Local comparison

The sign field is ramified at each prime of \(N_0\), so the entire
\(S_3\) field is disjoint from the eighth cyclotomic field. This gives densities \(1/4\) for
each \(\mathcal P_i\) and \(1/6\) for each \(\mathcal Q_i\), with
half in each lift modulo eight. More generally the intersection of
the residual field with any cyclotomic field is at most the sign field.
Compatibility means simultaneous solubility of the residue conditions
and the indicated residual sign on units.

At \(q\), Frobenius minus one is invertible, so both the unramified
and tame inertia terms of \(H^1(\mathbb Q_q,V)\) vanish. At a
ramified vertex or a switched 3 or 5 use the unique ramified
singular line transverse to the good unramified line in the original
hyperbolic plane. All unit multiples give that line. At a switched
7 the local cohomology is zero. At an \(I_1\) place use the odd
multiplicative valuation, at two good reduction and unramified
twisting, and at infinity the negative discriminant. These are the
[old-place and line comparisons](HECKE_FOUR_HEIGHT.md#1-the-curves-and-the-local-conditions).
They prove the space assertion, even for \(q^*\equiv5\bmod8\).

For clarity, we check the extra induced conditions in the
[signed comparison at 431](../combinatorics/THETA_THREE_CYCLES.md#comparing-the-pairings).
For a twist character \(\chi\) use the sequence
\(V\overset{\Delta}{\longrightarrow}\operatorname{Ind}_{\ker\chi}V
\overset{+}{\longrightarrow}V\) with sum, induced Kummer and
intersection conditions. Its pairing on common classes is the sum
of the two first pairings by [Morgan–Smith, Example 4.6 and
(8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35).
For cocycles \(x,y\) representing the classes let \(e\) be the
binary Weil pairing and \(d\gamma=x\cup_e y\). Local Kummer isotropy
and Brauer reciprocity give a primitive. At good odd places outside
the supports its restriction to inertia is a character. Subtract
the corresponding ramified quadratic characters of signed primes
to clear the finitely many extra inertia terms. With \(f=(x,0)\)
and a local cocycle lift \(f_v\) satisfying the middle condition, the
[cochain formula, Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
uses
\[
 \operatorname{inv}_v\big(\Delta^{-1}(f-f_v)\cup_e y
                     +\chi\cup\gamma\big),\qquad
 df=\Delta(\chi\cup x).                                          \tag{2}
\]
Here and below use the same representatives on both supports.

Take \(\chi=\chi_{q^*}\). At a split place \(f_v=f\) works. At
\(q\) or any vertex changing membership the classes are locally
zero, in the latter case by transversality. If \(x=dP\) locally,
use \(d(P,0)\) for either support. At any remaining nonsplit odd
old place the two parameters differ by a unit, square over the
unramified quadratic extension. This works even at a shared
additive place since **only the ratio** must be square. At two
the ratio is \(1\bmod4\), hence square in the nonsplit unramified
extension. At infinity use zero cohomology. These isomorphisms
preserve the marking, so the induced lifts can be identical.
At good unramified places lift the Frobenius value through the sum
map. The invariant is zero by unramified inflation. Thus (2) agrees
term by term and proves (1).

### Joint law

Refine the progression to fix residues modulo \(8\operatorname{rad}(N)
\prod_{p\in X}p\). For each pair \(x=a_i,y=a_j\), all old terms
are now constant. In particular at odd old primes \(v\) the possible
nonsplit term is selected by \((q^*/v)=(v/q)\). It need not vanish.
At two the test is \((2/q)\) and at infinity it is \((-1/q)\).
At \(q\), writing \(\sigma=\mathrm{Fr}_q\), the coboundary lift gives
\[
 \psi_{xy}(\sigma)=\gamma(\sigma)+e(P,y(\sigma)),\qquad
                      (\sigma-1)P=x(\sigma).                     \tag{3}
\]
Indeed the invariant pairs a ramified character with the unramified
character \(\gamma+e(P,y)\). The same formula works if \(\sigma-1\)
is singular and both classes vanish locally. The choices differ by
a fixed vector, orthogonal to \((\sigma-1)V\). Conjugating by \(g\)
replaces \(P\) by \(gP+x(g)\), and the coboundary equation cancels
the change in the second term. See the [local calculation (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison).

On the residual kernel the \(a_i\) evaluate onto \(V^m\) even
after fixing abelian data, by separate ramification, \(H^1(S_3,V)=0\)
and simplicity with scalar endomorphisms. A proper submodule would
give a vanishing linear combination and no nonzero quotient has
trivial action. For \(g,h\) fixing \(V\),
\[
 \gamma([g,h])=e(x(g),y(h))+e(x(h),y(g)).
\]
Choose evaluations on just \(i\) for \(g\) and just \(j\) for \(h\)
with pairing one. Left multiplication of Frobenius by this commutator
fixes all residues and cocycles and toggles exactly that bit in (3).
Continuity permits a common finite Galois quotient. The resulting
bijections and [Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
give relative mass \(2^{-\binom m2}\) per matrix on every refinement,
hence before refinement. Equation (1) gives the formula for \(C_T\).

The field sizes in the signed argument also persist. Add the fixed
binary linear combinations of the old quadratic characters just
listed to the primitives to absorb the old terms. Over the action
and all \(m\) cocycles the corrected primitives restrict to invariant
characters on the common kernel, by their differentials. Keeping
\(b\) independent linear combinations gives degree \(6\cdot4^m2^b\)
by the same commutators. Keeping \(i=\sqrt{-1}\) as well doubles it
since the sign field differs from \(\mathbb Q(i)\), the translations
have no trivial quotient and the commutators fix \(i\).

### Choosing the fixed primes

Fix a transposition progression \(1\bmod 8\cdot3\cdot5\cdot7\)
with fixed unit residues at \(N_0\) whose Legendre symbols have
product \(-1\). This is possible since \(N_0>1\). Require each new
vertex to be one modulo all previous ones, so the characters split
at one another. We give the induction behind the
[independent insertion lemma](../combinatorics/ONE_PRIME_PFAFFIANS.md#prescribing-changes-of-pairing),
including the comparison at the old bad places.

First consider a new prime \(j\) in this progression with prescribed
row on an existing finite list. On an old support the part of its
kernel killed by the new row survives, with zero \(j\)-coordinate.
The first pairing on this subspace after insertion can be prescribed
arbitrarily. In fact compare two candidates \(j,j_0\) of this row
and progression by (2) for the character of \(jj_0\). It splits at
all old places, including **every** divisor of \(N\), by the common
residues. The inputs are locally zero at \(j,j_0\) by the row.
So the difference is the sum of (3) at the two primes. The primitive
can be chosen from the old support alone. Commutators for a basis
of the surviving subspace prescribe all its entries while keeping
the row, just as above. Existence of the initial row follows from the
[progression law](HECKE_RADO_FAMILY.md#the-exact-graph-criterion).
Each prescription has positive prime density.

Choose the row zero and prescribe that insertion of \(j\) preserve
all old entries on the full old set. The effect of inserting a vertex
\(k\) on a pair \(i,l\) is independent of the other vertices present
in an edgeless pool. Compare (2) with character of \(k\) on those
supports. The character splits at two, infinity and all other vertices.
At \(k\) the inputs vanish and at a nonsplit old bad place the ratio
becomes square, exactly as above. At a split old bad place use
the split lift on both supports. Thus we have dealt with inserting
the latest vertex on any earlier pair.

Conversely, for **each ordered pair** \(k,i\) of distinct earlier
vertices, compare the twists by \(i\) and \(ik\), writing primes
also for their labels. Their common Selmer space is the line on \(a_i\),
so the sum pairing vanishes by alternation. By [Morgan–Smith,
Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=36) choose an
induced Selmer lift of that class for the character of \(k\), adjusted
by a coboundary to the form
\[
          (a_i,0)+\Delta b_{k,i},\qquad db_{k,i}=\chi_k\cup a_i .
\]
Choose all lifts before selecting \(j\). To insert \(k\) on the pair
\(i,j\), this global cocycle still works locally away from \(j\).
Indeed \(j\) is square at the other vertices, two, infinity and
the switched primes. At any remaining bad place where \(k\) is
nonsplit the unit \(j\) becomes square over the unramified extension. Where
\(k\) splits at such a place use unchanged \(I_1\) Kummer conditions
on **both** copies. This last case can occur at composite level.
At \(j\), avoid ramification of the lifts. Since \(k\) splits and
\(a_i\) is locally zero, the two unramified local coordinates agree,
represented by \(b_{k,i}(\sigma)\bmod(\sigma-1)V\). Making this
zero gives a global Selmer lift, hence zero change against \(a_j\).

For \(g,h\) fixing \(V\),
\[
 b_{k,i}([g,h])=\chi_k(g)a_i(h)+\chi_k(h)a_i(g).
\]
Choose \(g\) with all old evaluations zero and old character vector
the unit at \(k\), and \(h\) with zero characters and arbitrary old
evaluations. Separate ramification gives independence of those
characters over the residual field, and evaluation is full over the
abelian constraints. Left multiplication by this commutator adjusts
the \(k\)-block by arbitrary coinvariants and changes no earlier
prescription in (3), since the evaluations on \(g\) vanish. The
local vanishing tests are conjugacy invariant. Chebotarev in a
common finite quotient now supplies \(j\). This proves the zero
change in all three orders of a triple. Repeated insertion proves
\(C_T=0\) for every subset, finishing Theorem 1.

## 2. Simultaneous tests and universal coding

For a two-Selmer space of even dimension \(r\) let the test return
one when \(2\operatorname{Sel}_4=0\) in that space. This is equivalent
to nondegeneracy of its alternating first form by
[Morgan–Smith, Theorem 1.3 and Example 1.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
and the [elliptic lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
Over \(\mathbb F_2\) it gives the Pfaffian in any basis, since the
determinant is the square of the Pfaffian. The empty test is one.
Equivalently the full two-primary Selmer group has length \(r\),
with infinite length allowed on the other side. Its subgroups killed
by two and four are the corresponding Selmer groups since \(V\) has
no rational invariants, and any larger exponent gives an order-four
element.

**Theorem 2 (Simultaneous Pfaffians and planes by height).**
On the chosen pool and all \(q\in\mathcal Q_3\) the tests on
\(G^{(-qP_T)}\), \(P_T=\prod_{i\in T}p_i\), give
\(\operatorname{Pf}(M(q)[T])\) simultaneously for every even \(T\).
In particular the test for four vertices is
\[
 M_{ij}M_{kl}+M_{ik}M_{jl}+M_{il}M_{jk}.                         \tag{4}
\]
It is one with limiting probability \(7/16\). More generally, each
plane of the core can be read with one test on a twist using the
same \(q\). Every binary linear code occurs uniformly, with no
selection within \(\mathcal Q_3\).

**Proof.** The Pfaffians follow from Theorem 1. In (4) the first
row is nonzero with probability \(7/8\), then its complementary
dot product is fair. For the plane assertion take the core
\(X=\mathbb F_2^t\) in the marked basis. Choose further transposition
primes, called helpers, for any finite list of rows \(\lambda\in X^\vee\).
Each has this row on \(X\) and zero row on the preceding helpers.
Use the same progression and insertion prescription to preserve
the first form of \(X\) at \(u=1\) on \(\ker\lambda\) when the
helper alone is inserted. For a subset \(H\) of helpers the equality
persists on the common kernel. Indeed compare insertion alone with
insertion after earlier helpers on those inputs by (2). The character
splits at the other vertices and the inputs vanish at the new prime.
Use the same induced comparison at bad places. Equation (1) then
transfers the equality to every \(q\). This also works after deleting
unwanted core coordinates. Compare each deletion with deletion from
the core alone on the retained common subspace. At the deleted
vertex the retained core inputs vanish by edgelessness, the deletion
character splits at all helpers, and the change on the core alone
is zero by construction.

Choose \(t-2\) helpers whose rows form a basis of a plane's annihilator.
The adjacency matrix has just the row block and its transpose.
Independence forces all helper coordinates to zero and the rows
cut out precisely the plane. Thus the test there reads \(M(q)(x,y)\)
for any basis \(x,y\), using \(2t-1\) factors including \(q\).
Even \(16t\) helpers suffice for all planes. For independent uniform
rows failure requires some plane and a proper hyperplane of its
annihilator such that no row hits the difference. For \(t>2\)
the union bound is \(2^{3t}(7/8)^{16t}<1\), and \(t=2\) needs none.

For codes take \(h\ge2,\ t=h+1\), and write the core as
\(\langle e_0\rangle\oplus U\), \(\dim U=h\). For each nonzero
column \(v\in U\) use the plane \(\langle e_0,v\rangle\). A zero
column may use one zero row and \(h-2\) independent rows instead,
giving nullity four. Use the fixed test “dimension two and zero
radical” for all columns. It returns zero there. In fact at most
\(6h+1\) fixed primes suffice. Extend helper rows on \(U\) by zero
on \(e_0\). A list of \(5h-1\) uniform rows spans every hyperplane
by its members within it with positive probability, since the
[union bound](../combinatorics/THETA_GRAPH.md#one-varying-prime)
is \((2^h-1)(2^{h-1}-1)(3/4)^{5h-1}<1\). Add the zero row.
All products can be fixed before the code. For a generator matrix
padded to \(h\) rows the output evaluates its columns against
\(M(q)(e_0,-)|_U\), uniform on \(U^\vee\). Thus each word has
relative density \(2^{-\dim C}\), also for repetitions or the zero
code. Each index has \(2h+1\) factors. \(\square\)

With affine selection on entry probes one also obtains every finite
Boolean map. Reserve independent entries as input bits. Write each
output as a sum of squarefree monomials over \(\mathbb F_2\) and
use separate directed paths from a source to a sink, with edge
weights the factors of each monomial and unit padding to give each
path a private internal vertex. Use a unit path for a constant one
and no paths for zero. In topological order the weighted adjacency
\(L\) is strictly upper triangular, so the source-to-sink entry of
\((I+L)^{-1}\) is the path sum. Since \(\det(I+L)=1\) this is a
determinant of the submatrix \(R\) obtained by deleting the sink
row and the source column. Impose a separate principal block
\(\left(\begin{smallmatrix}0&R\\R^\top&0\end{smallmatrix}\right)\)
for each output by affine equations. Pad with identity rows and
columns in \(R\) to size at least two. The Pfaffian reads \(\det R\).
These constraints leave equally many completions for every input,
so the selector has positive relative density and uses only entries.
In particular any set of \(2^k\) words is uniform by a bijection.
No prime size estimate or uniformity with growing dimension is used.

## 3. One Fourier expansion

By [modularity, Theorem A](https://math.stanford.edu/~conrad/papers/tswfinal.pdf)
let \(g\) be the normalized weight-two newform of \(G\), with
trivial character, and put \(R_0=\operatorname{rad}(N)\). For
squarefree \(n>0\), \(n\equiv3\bmod4,\ (n,N)=1\), write
\[
 A_n=G^{(-n)},\quad L_n=L(A_n,1),\quad
 \Omega_n=\int_{A_n(\mathbb R)}|\omega_{\min}|,\qquad
 \gamma_v=(-n/v)\quad(v\mid N).
\]
Call a tuple **admissible** when \(\prod_{v\mid N_0}\gamma_v=-1\).
Take \(\gamma_\infty=-1\) throughout. The following construction
uses the [accepted all-prime converse, Theorem 1.1 at corank zero](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
and [Kato's finiteness implication](HECKE_PRIME_DEPTH.md#rank-zero-after-bounded-extra-ramification).
It uses no leading-term formula.

**Theorem 3 (An integral form and its ratios).**
There is one integral holomorphic cusp form \(f_G=\sum c(n)e^{2\pi inz}\)
of weight \(3/2\) on \(\Gamma_1(32R_0^2)\), supported on
\(n\equiv3\bmod4\) prime to \(N\) of admissible type. Each type
has a reference \(q_\gamma\in\mathcal Q_3\) with \(c(q_\gamma)\ne0\).
For every squarefree index of that type,
\[
 \frac{c(n)^2}{c(q_\gamma)^2}
   =\frac{\sqrt n\,L_n}{\sqrt{q_\gamma}\,L_{q_\gamma}}
   =\frac{L_n/\Omega_n}{L_{q_\gamma}/\Omega_{q_\gamma}}.           \tag{5}
\]
On each type the coefficients have content one, already on its
squarefree indices. In particular at those indices \(c(n)=0\)
exactly when the full two-primary Selmer group is infinite. This
form is a sum on disjoint residue classes. We do not claim it is
a single Hecke eigenvector.

### The signs in Theorem 9.2

In [Sirolli–Tornaría, arXiv:2107.04483v2](https://arxiv.org/abs/2107.04483),
use [Theorem 9.2, (9.1) and (9.3)](sources/sirolli-tornaria-2107.04483v2.pdf#page=24)
at \(k=0\). The root number of \(G\) is \(+1\) by two-Selmer
vanishing and [two-parity, Theorem 1.4](sources/dokchitser-dokchitser-2008-parity-v3.pdf#page=2).
Indeed \(G(\mathbb Q)[2]=0\), so the full two-primary Selmer group
has zero two-torsion and is zero. Hence the finite Atkin–Lehner
signs have product \(-1\), including the eigenvalues at the square
factors. Thus (9.1) is precisely
\[
 \prod_{v\mid N}\varepsilon_g(v)\gamma_v^{\operatorname{ord}_v N}
       =-\prod_{v\mid N_0}\gamma_v=1 .
\]
At \(v\in J\) **both** signs are allowed and zero is forbidden.
At \(v\mid N_0\) we use only units, so never need the optional
zero symbol. The level for this constituent is \(4NN'\), with
\(N'=\prod_{v\mid N_0,\ \gamma_v\ne\varepsilon_g(v)}v\).
There is no dyadic level correction and \(2^{\omega(-n,N)}=1\).

For every odd prime \(p\nmid N\),
\[
 \left(\frac{-N_0}{p}\right)
   =(-1/p)\prod_{v\mid N_0}(p^*/v).
\]
Consequently each admissible tuple occurs on \(\mathcal Q_3\).
Prescribe \((-q/v)=\gamma_v\) by CRT and \(q\equiv3\bmod4\),
then use a three-cycle over this even residual sign. Its absolute
prime density is \(1/(3\cdot2^{\omega(N)})\), since the congruences
cost \(2^{-1-\omega(N)}\) and two of three even permutations work.
In particular \(qP_T\) for \(q\in\mathcal Q_3\) and any even
selection of \(\mathcal P_1\) is admissible. For a **fixed** type,
choose the vertices in the common progression of Section 1 so
every even product has symbol \(+1\) at each old prime. Restrict
\(q\) to that type. For the full family take all
\(2^{\omega(N)-1}\) tuples. There is no lower bound independent of
\(G\) asserted for the prime density of one tuple.

For the individual signs at a switch \(v\), one has
\(\varepsilon_g(v)=(-1/v)\), thus \(-1,+1,-1\) at switched
\(3,5,7\) respectively. Here is a check. Untwist at \(v\) to
the newform \(g_0\) of level \(m=N/v^2\). The quadratic twist
by the Legendre character modulo \(v\) is the sum of translates
\(g_0(z+u/v)\) weighted by \((u/v)\) and divided by the Gauss sum.
This follows on Fourier expansions, including the zero Euler
coefficients at \(v\) for \(g\). Write \(W=\left(\begin{smallmatrix}
 v^2a&b\\mv^2c&v^2d\end{smallmatrix}\right)\) of determinant \(v^2\)
for the Atkin–Lehner operator and \(T_x\) for translation by \(x\).
Then \(v^{-1}T_{u/v}WT_{-w/v}\in\Gamma_0(m)\) for
\(w\equiv b/(umc)\equiv-b^2/u\bmod v\), since \(-bmc\equiv1\bmod v\).
The permutation changes the weights by \((-1/v)\), as claimed.

### A theta lift without auxiliary finite primes

The theorem uses absolute squares. To read binary digits we must control
the phase of each coefficient and the content of the complete
Fourier expansion. For both, use the general construction behind
Theorem 9.2, [Theorem B and §§3–6](sources/sirolli-tornaria-2107.04483v2.pdf#page=3).
It permits a different quaternion order for each tuple.

Choose the definite quaternion algebra ramified at infinity and at
exactly the \(v\mid N_0\) with \(\gamma_v=-1\). Their number is
odd. Use the orders (3.4)–(3.5) with \(e(R_v)=\gamma_v\) for
\(v\mid N\). For exponent one this means a split Eichler order or
a division maximal order. For exponent two both choices are in
the split algebra, with \(r=1,t=0\) in (3.5) for negative sign.
Take maximal orders elsewhere. These local specifications give
a global order \(R\) by intersecting with the rational algebra,
using a fixed maximal order away from the finite changes. Its
reduced discriminant is \(N\).

Now the auxiliary parameter in \(H_l\) can be **\(l=1\)**.
The signs just chosen give \(1=\gamma_v e(R_v)\), also at infinity
where both signs are negative. The required \(L(G,1)\ne0\) follows
from the full Selmer vanishing above by the accepted converse.
For \(H_\chi\) use any odd character modulo \(v\) at each
\(v\mid N\) where \(\gamma_v^{\operatorname{ord}_vN}\ne
\varepsilon_g(v)\), and no other ramified characters. The number
of such places is even by (9.1). In particular switch 5 needs no
weight of type II. The special choice in §9 of ramification at
just one finite prime is unnecessary.

Use the quaternionic line of \(g\) in §6 before Lemma 6.7 and the
projection in the proof of Theorem B. It has a rational generator
\(\phi\). Indeed in weight zero the Hecke matrices (3.1) count on
a finite class set, and the eigenvalues away from \(N\) are the
integers \(a_r(G)\). The common cuspidal eigenspace is the line
used there by multiplicity one and local uniqueness. Cuspidality
is rational by the weights \(1/t_x\) in §3, so solving the rational
equations gives the generator. Clear denominators so all
\(\phi(x)/t_x\) are integers.

By (4.13), (5.2) and (5.10) the coefficient \(b_\gamma(n)\) is
\[
 \sum_{x\in\mathrm{Cl}(R)}\frac{\phi(x)}{t_x}
       \sum_{\substack{y\in R_x/\mathbb Z\\ \Delta(y)=-n}}
                        w(xyx^{-1}),\qquad \Delta(y)=(y-\bar y)^2. \tag{6}
\]
Here \(R_x\) has completion \(x^{-1}\widehat R x\). To be explicit
about the sign, the signature in §5 is \(\rho=-\operatorname{sgn}l=-1\).
Use \(u=-1\) in Proposition 2.3 and (2.7), sending the index
\(-n\) to \(n\), then the classical rescaling \(z\mapsto2z\)
of §2. The sentence after Theorem 9.2 giving \(u=-\gamma(\infty)\)
would give \(+1\) here and would leave the negative index unchanged.
The defining transformation and (2.7) fix the convention, in agreement
with \(u=-\operatorname{sgn}l\) in Remark 5.14. The two
quadratic character factors from Proposition 2.3 and the classical
conversion cancel. Theorem B gives (9.3) with a fixed positive
constant per tuple, since the base central value is nonzero.
The variable \(s=1/2\) in that formula is the elliptic \(s=1\)
with all finite Euler factors. At a new ramified prime the local
factor of the good representation twisted by the ramified character
is one, and at an old place we are twisting by an unramified character.

### Removing the phase and projecting

For each type II prime \(v\), fix \(z_v\) as in (4.5). For a term
of (6) at \(n\) prime to \(N\), the argument \(\xi\) of the local
character satisfies
\[
            \xi^2\Delta(z_v)\equiv -n\bmod v .
\]
Indeed (3.4) or (3.5) gives a rank-one discriminant form modulo
\(v\), and \(\xi\) is projection onto that coordinate by the
polar form. Fix one of the two roots for each represented residue.
Dividing by its character value leaves \(+1\) or \(-1\) for every
summand, since the character is odd. There are no type I weights.
Thus division by a root of unity \(\eta_\gamma(n)\) depending
only on the residue removes the phase **before** summation over
classes. This uses the observation of [Remark 4.10](sources/sirolli-tornaria-2107.04483v2.pdf#page=11).
It does not presume the modified weight is a character.

Keep \(n\equiv3\bmod4\) prime to \(N\) with the specified tuple,
multiply by \(\eta_\gamma(n)^{-1}\), and set every other coefficient
to zero. This is multiplication by a periodic function modulo
\(M=4R_0\), hence a finite linear combination of translates by
\(j/M\). It preserves cuspidality and modularity on
\(\Gamma_1(2M^2)\). Indeed for
\(\beta=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\)
there, \(T_{j/M}\beta T_{-j/M}\) is integral, with lower row
\((c,d-cj/M)\). It lies in \(\Gamma_0(4NN')\) since
\(4NN'\mid 2M^2\), and its character value is one because the
diagonal entries are one modulo \(M\) and the character conductor
divides \(M\).
The theta multiplier is unchanged. For \(c\ne0\) the lower right
entries agree modulo eight and every odd prime dividing \(c\), so
quadratic reciprocity gives the same Kronecker symbol with numerator
\(c\). The linear factor on the translated argument is \(cz+d\).
For \(c=0\) use periodicity. Rational translation preserves vanishing
at all cusps, as is seen by moving its image cusp to infinity,
leaving an upper triangular change with positive scale.

Denote the resulting integral coefficients by \(d_\gamma(n)\).
Choose any \(q_\gamma\) of this type in \(\mathcal Q_3\). Its
two-Selmer group is zero by (1) on the empty support. The converse
gives \(L_{q_\gamma}\ne0\), hence \(d_\gamma(q_\gamma)\ne0\).
Divide this series by the positive gcd of all its coefficients
and sum over the tuples. The supports are disjoint. Equation (9.3)
now gives the first equality of (5). The same converse at any
finite two-primary group, and Kato in the other direction, prove
the vanishing criterion. For Kato, use Corollary 14.3 over the
trivial extension with trivial character. Each twist is a modular
quotient of \(J_1\) at its own conductor, and §14.1 includes the
two-primary group.

### Periods and content

For a global minimal equation complete the square at odd primes
and write the resulting equation as \(Y^2=g_3(x)\) with monic
cubic. Twist by \(D=-n\) using \(D^3g_3(x/D)\). At two one can
restore the original \(a_1,a_3\) integrally since \(D\equiv1\bmod4\).
The discriminant has valuation zero there, and at odd primes the
only positive valuations are one and six. This model is minimal
everywhere. The real period is \(\Omega_G^-/\sqrt n\) where
\(i\Omega_G^-\) is the primitive imaginary period of \(G\). Indeed
the isomorphism over \(\mathbb C\) interchanges the real and
imaginary lines with differential scaling of absolute value
\(\sqrt n\) from the twist to \(G\). Both real curves are connected.
This gives the second equality of (5).

Here is a content check also covering nonsquarefree indices. For
\(r\nmid2N\) let \(\xi_r\) be the product of the local weight
characters on the unit \(r\), so scaling a lattice vector by \(r\)
multiplies its weight by \(\xi_r\). In the unprojected series
\(b=b_\gamma\) one has
\[
 a_r(G)b(n)=\xi_r^{-1}b(r^2 n)+(-n/r)b(n)
                         +r\xi_r b(n/r^2),                       \tag{7}
\]
with zero at nonintegral indices and the middle symbol a Legendre
symbol. We include the count to avoid a normalization assumption on
the half-integral Hecke operator in Proposition 5.11.

In (3.1) the \(r+1\) neighbours change just the lattice at \(r\).
The operator is self-adjoint for the weights \(1/t_x\). Indeed the
directed incidences from \(x\) to a class \(x'\), divided by \(t_x\),
count simultaneous classes of the ordered pair with weight inverse
common stabilizer order, by orbit-stabilizer modulo scalar units.
Reversing the lattice inclusion up to homothety gives the reverse
incidence with that same weight. Equivalently \(h\mapsto r h^{-1}\)
reverses the local double coset, with central rational and unit
factors acting trivially. Thus we can apply the neighbour sum to the
inner counts of (6) in place of applying it to \(\phi\).

At \(r\) identify the order with endomorphisms of a lattice
\(\Lambda\) of rank two and take trace-zero representatives modulo
scalars. Neighbours are endomorphism orders of lattices between
\(r\Lambda\) and \(\Lambda\) corresponding to lines modulo \(r\).
An integral \(y\) belongs to as many neighbours as there are invariant
lines, namely \(1+(-n/r)\) if nonscalar modulo \(r\), and \(r+1\)
if scalar, in which case \(y=0\bmod r\) in the quotient. The
correction for the latter is \(r\xi_r b(n/r^2)\).
For a nonintegral \(y\) in a neighbour, \(z=ry\) is integral
and primitive at \(r\), of discriminant \(-r^2n\). Conversely
such a \(z\) reduces to a nonzero nilpotent with unique image and
kernel line. In a basis with that first line, its diagonal entries
are divisible by \(r\), its upper right entry is a unit and the
determinant forces its lower left entry divisible by \(r^2\).
Hence \(z/r\) belongs to exactly this neighbour. Its total contribution
is \(\xi_r^{-1}b(r^2n)-b(n)\), subtracting the imprimitive vectors.
All old weights are unchanged by changing the order at \(r\).
This proves (7).

The projection conditions persist on multiplying or dividing by
\(r^2\) at integral indices, and all phase factors are algebraic
units. For a retained \(n=d u^2\), \(d\) squarefree, (7) inductively
gives \(b(n)\in b(d)\mathcal O\) in the ring of integers of the
character field. Thus \(d_\gamma(n)\) is an integer multiple of
\(d_\gamma(d)\), since a rational algebraic integer is integral,
with vanishing inherited when the latter is zero. This proves the
content assertion and completes Theorem 3.

### A single constituent

For a positive lower proportion one can even use a **single original
Sirolli–Tornaría form** on a fixed type, with an explicit constant
shift of the digit. We may suppose \(N_0\) has a factor \(p\equiv3\bmod4\).
In fact the excluded seeds have density zero. At each prime
\(p>7\) of this class there are \(p\) pairs modulo \(p\) with
\(4A^3+27B^2=0\), parametrized by the double root. The upper
proportion avoiding any finite list in the full height box is
the product of \(1-1/p\) over the list. This tends to zero by
prime density \(1/2\) and partial summation. The bounded height
switches preserve negligibility.

Take \(\gamma_v=\varepsilon_g(v)\) at \(v\mid N_0\), reversing
just at \(p\) if their product is \(+1\), and set \(\gamma_v=1\)
at the square factors. Every required type II prime is \(3\bmod4\)
by the switch calculation. Take the Legendre characters, which
are odd there. Then (6) is already integral on the original level
\(4NN'\), with \(N'=1\) or \(p\). For any primitive integral
scaling \(b\) of this lift set \(j=v_2(b(q_\gamma))\).
On its type use \(b(n)/2^j\) in place of \(c(n)\) in the digit
laws below, by (5) and the odd reference proved there. This is a
fixed shift, with no assertion that \(j=0\) for the original level.
The assembled form removes both that shift and the restriction
to a single type.

## 4. The two-adic comparison

At the old primes the product of the Tamagawa factors of \(A_n\)
is \(2^s\). Each \(I_1\) contributes one. At a switch the
distinct-root cubic in Tate's algorithm is a unit scaling of the
original good cubic, giving two for a transposition at 3 or 5
and one for a three-cycle at 7. At any fresh \(r\mid n\) the
same calculation gives \(c_r(A_n)=\#V^{\mathrm{Fr}_r}\), namely
\(1,2,4\) for three-cycle, transposition and identity respectively.
These statements include a fresh 3 if unswitched. At two all
twists are good ordinary, with two or four points over \(\mathbb F_2\).
Odd torsion therefore vanishes by reduction and even torsion by
the residual action. Put
\[
 t(n)=\sum_{r\mid n}\dim V^{\mathrm{Fr}_r},\qquad
 \ell(n)=\operatorname{length}_{\mathbb Z_2}
                       \operatorname{Sel}_{2^\infty}(A_n).
\]
In particular \(t(q_\gamma)=\ell(q_\gamma)=0\), even when
the old product is four.

**Theorem 4 (Relative comparison and coefficient readings).**
Assume [the December elliptic quotient, Theorem 1.8](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=7)
only for rank-zero pairs \(A_n,A_{q_\gamma}\) with finite Selmer
groups at two. Alternatively assume [strong elliptic BSD, Theorem 1.1](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=1)
as in [the four-prime comparison](HECKE_FOUR_HEIGHT.md#5-reading-the-graph-in-central-values).
Then for the single integral \(f_G\) of Theorem 3,
\[
                 2v_2(c(n))=t(n)+\ell(n)                         \tag{8}
\]
on every admissible squarefree index, with \(v_2(0)=+\infty\).
In particular all reference coefficients are odd. The positive
lower proportion of Section 1 supports simultaneous one-coefficient
readings of every principal Pfaffian and uniform realization of
every binary linear code.

**Proof.** If \(\ell(n)<\infty\), both groups in the comparison
give corank zero. The accepted converse gives rank zero, central
nonvanishing and finite full Sha. The curves are geometrically
isomorphic. Apply the quotient to exponents \(1,-1\), with unit
regulators, the full minimal periods and all Euler factors. The
Kummer sequence identifies the finite two-primary Selmer groups
with the two-primary parts of Sha. Equation (5) gives
\[
 \frac{c(n)^2}{c(q_\gamma)^2}
     =2^{t(n)}
       \frac{\#\operatorname{Sha}(A_n)}
            {\#\operatorname{Sha}(A_{q_\gamma})}.                 \tag{9}
\]
Both \(2^s\) factors cancel. The same equation follows by dividing
two rank-zero leading-term formulas. Infinite length gives zero
coefficient by Theorem 3. Thus the least valuation on this type
is attained at the reference. By the content assertion it is zero.
This proves (8), without taking a two-adic valuation of a Petersson
norm, a real period or a complex character value.

For \(T\subset\mathcal P_1\) even and \(q\in\mathcal Q_3\), write
\(r_T=\dim K_T\), even by alternation of \(A[T]\).
Then \(t(qP_T)=|T|\). From (8) and the lifting rule,
\[
 \frac{c(qP_T)}{2^{(|T|+r_T)/2}}\bmod2
                         =\operatorname{Pf}(B_T(-q)|_{K_T}).      \tag{10}
\]
On the chosen core this gives **the same matrix** in every size,
\[
 M_{ij}(q)=c(qp_ip_j)/4\bmod2,\qquad
 c(qP_T)/2^{|T|}\bmod2=\operatorname{Pf}(M(q)[T]).
\]
In particular the five-prime coefficient modulo 32 is the sum
of the three products of complementary three-prime coefficients.
On an arbitrary edgeless pool include \(C_T\) as in Theorem 1.
For the planes of Section 2 the divisor is \(2^t\) since
\(|T|=2t-2\). The nullity-four zero column has an extra factor
of two. Thus for \(h\ge2\) one pool of at most \(6h+1\) primes
works for every length and dimension at most \(h\), with the
single bit \(c(qP_T)/2^{h+1}\bmod2\) per coordinate. The affine
Boolean construction likewise reads each output from one coefficient.

A shorter reading uses moving transpositions \(q\in\mathcal P_3\)
of prime density \(1/4\). Take an odd set \(S\subset\mathcal P_1\).
Here \(n=qP_S\) is admissible by the sign calculation, and
\[
 c(n)/2^{(|S|+1)/2}\bmod2=\det A[S\cup\{q\}].
\]
Indeed \(t(n)=|S|+1\), and length zero is equivalent to zero
two-Selmer. Use \(h\) edgeless vertices, \(h-1\) fixed helper
columns and the moving column. Every matching pairs the first
\(h\) with the other \(h\). Its parity is the determinant of
the column matrix. Use the same hyperplane list in dimension \(h\ge2\)
as in Section 2. A basis of \(v^\perp\) gives the functional \(v\)
on the uniform moving column, and including the zero column gives
zero. This is the [matching construction](../combinatorics/THETA_GRAPH.md#one-varying-prime)
with \(6h\) fixed primes and \(2h\) factors per reading. Its
determinant or Selmer version again needs no analytic input.
\(\square\)

### Sharpness for the raw entry matrix

Under the same comparison, the [sharp density and split-prime
obstruction](../combinatorics/THETA_THREE_CYCLES.md#how-large-can-the-population-be)
persist for \(f_G\). Fix the core and omit the finitely many
collisions and bad primes. For \(q\equiv1\bmod4\) the coefficients
at even supports vanish by projection. For \(q\in\mathcal P_3\)
the sign product is wrong. The remaining primes outside
\(\mathcal Q_3\) are the completely split primes \(3\bmod4\),
of density \(1/12\). Here the sign product is right but \(t(qP_T)\)
is \(|T|+2\).

At a split prime write \(v_i=a_i(\mathrm{Fr}_q)\in V\).
On an edgeless \(T\) the common space before and after twisting
by \(-q\) is the kernel of the column map \(L=(v_i)_{i\in T}\),
by transversality at \(q\). If its rank is two this is the entire
new group. Indeed the old localizations fill the unramified
Lagrangian, so a new localization is orthogonal to that Lagrangian
by reciprocity and old-place isotropy. It belongs to its transverse
as well, hence vanishes. At smaller rank the common space alone
forces the bit at \(2^{|T|}\) to vanish by (8).
Thus \(c(qp_ip_j)/4\bmod2=\det(v_i,v_j)\), giving matrix rank at
most two. The columns are uniformly distributed before simultaneous
conjugation by the evaluation argument in Section 1. Each such bit
is one with probability \(3/8\). On four labels the right side of
(4) vanishes, but the coefficient divided by 16 is odd with relative
probability \(105/256\). Indeed rank two has probability
\(15\cdot14/16^2\), and conditional on any column orbit the surviving
plane has fair pairing. Apply (2)–(3) to its basis with \(P=0\)
at \(q\) since the two evaluations vanish. The commutator on the
two independent classes toggles the entry and fixes the columns.

For \(m\ge4\) a particular rank-four matrix occurs only on
\(\mathcal Q_3\), with absolute density \(2^{-\binom m2}/6\).
Hence any selection with the full uniform matrix law has upper
density at most \(1/6\). For \(m=2,3\), with selection by outputs,
the maximum is \(11/48\). Every nonzero matrix then has rank two
and arises from exactly six ordered bases of its row space in the
split calculation. Its absolute mass is
\(2^{-\binom m2}/6+6/(12\cdot4^m)\). The zero matrix is more
frequent, so retain every nonzero output and thin the zeros in
order to equalize the masses. Multiplication by \(2^{\binom m2}\)
gives the claimed maximum. These bounds are specific to the stated
readings and the projected form.

**Open question (Squarefree comparison without a leading-term input).**
Can one prove (8) on a positive lower proportion of the height
outputs without a general BSD or quotient formula? For this
normalization the exact residual condition is constancy, within
each type on the finite-length twists, of
\[
 v_2\left(\frac{L_n}{\Omega_n\,2^{s+t(n)}}\right)-\ell(n).
\]
Interpret differences of these valuations by first forming ratios
to the reference, which are rational by (5). Subtraction at \(q_\gamma\) and
the content argument prove sufficiency. Equation (5) and (8) give
necessity. The constant need not be computed. For the Pfaffian bit
alone it would suffice to prove the divisibility in (10) with
equality of valuations precisely for zero radical. The rank converse
distinguishes infinite length but does not distinguish finite lengths.

## 5. Universal coefficient coding with a prime square

There is a way to avoid even the relative leading-term assumption
if the index may contain a square. It uses the same \(f_G\) and
a different population of moving primes. The arithmetic information
here comes from the good-prime Hecke action.

**Theorem 5 (One common digit without the quotient formula).**
For every \(G\) above and every \(h\ge1\) there exist a single
integer \(k\ge0\), fixed positive multipliers \(m_v\) for
\(v\in\mathbb F_2^h\) and a set of moving primes of absolute
natural density \(1/6\) such that
\[
             \frac{c(m_v q^2)}{2^{k+1}}\bmod2=v^\top X(q)
                     \qquad(v\in\mathbb F_2^h),                   \tag{11}
\]
where \(X(q)\) is uniform on \(\mathbb F_2^h\) in the prime limit.
The quotients are integral for every admitted prime. One form per
curve and one table per dimension suffice for every finite binary
linear code by taking generator columns as in Theorem 2. This
result uses the accepted corank-zero converse in Theorem 3.
It does not use (8).

**Proof.** From (7), at retained \(n\) and \(r\nmid2Nn\),
\[
             |c(n r^2)|=|a_r(G)-(-n/r)|\,|c(n)|.                \tag{12}
\]
Both indices are in the same type and the factors discarded by
absolute values have modulus one. Fix an admissible tuple,
\(d_0=q_\gamma\), and distinct good three-cycle primes \(p_i\)
congruent to \(1\bmod 4R_0\), available by the sign calculation.
Put \(d_v=d_0\prod_{v_i=1}p_i\), using \(d_0\) for the zero vector.
All \(d_v\) are in this same type. Each \(A_{d_v}\) has zero
two-Selmer by the local checks in Section 1 applied successively,
so all \(c(d_v)\ne0\). For example \(h=2\) and columns
\((1,0),(0,1),(1,1)\) use squarefree parts \(d_0p_1,d_0p_2,
d_0p_1p_2\). The three bits will be \(X_1,X_2,X_1+X_2\).

For any such \(d\), a good three-cycle prime \(r\nmid 2Nd\)
can be chosen with
\[
                 a_r(G)\equiv-(-d/r)\pmod4.
\]
Indeed the [good Frobenius polynomial](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
\(X^2-a_r(G)X+r\) on the two-adic Tate module gives the trace
modulo four on \(G[4]\). Modulo two its trace is one precisely
on three-cycles. The field of \(G[4]\) is
[unramified at \(d_0\)](sources/serre-tate-good-reduction-1968.pdf)
by good reduction, whereas the quadratic field of
\(-d\) ramifies there. Thus either sign can be prescribed by
Chebotarev. Each such square factor raises the valuation in (12)
by exactly one, also after other distinct squares. Take
\(k=\max_v v_2(c(d_v))\) and multiply each \(d_v\) by
\(k-v_2(c(d_v))\) fresh prime squares of this kind to obtain
\(m_v\) with \(v_2(c(m_v))=k\).

Omit all primes in these multipliers and \(2N\). Take the good
three-cycle primes \(q\) satisfying
\(a_q(G)\equiv(-d_0/q)\bmod4\), allowing both residues modulo four
for \(q\). The characters of \(-d_0,p_1,\ldots,p_h\) are jointly
independent over the four-division field, since each nonempty
product ramifies at one of its separate good odd primes. Thus this
set has density \((1/3)(1/2)=1/6\), and the bits defined by
\((-1)^{X_i(q)}=(p_i/q)\) are jointly uniform there. Now (12)
divided by \(2^{k+1}\) gives a one just when
\((-m_v/q)\ne(-d_0/q)\), proving (11). The zero column works
even when the Hecke factor itself vanishes. This proof also works
on the original integral constituent of Section 3 when available,
using its own \(k\). If the digit may vary with the column, take
\(m_v=d_v\) and use \(v_2(c(d_v))+1\) in the exponent in (11).
Then only the moving prime is squared. We have no bound on the
padding cost. Formula (11) gives no squarefree Pfaffian identification. \(\square\)
