# Fixed bases and random primes at 431

For any fixed finite list of eligible bases with zero two-Selmer group we
can put their prime graphs on a common positive-density vertex set.
On this set every independent **difference** of first pairings has the
random graph law, both on fixed rows and in one moving interval. The
bases need not belong to one fibre. This gives three conclusions about
the **actual** colours.

* In one interval, two fixed bases with compatible cells cannot both
  have a missing or arbitrarily rare finite pattern at the same scales.
  Along any common subsequence with convergent finite laws there is at
  most one exception for the standard cells.
* Take one independent random prime per interval, on any deterministic
  schedule tending to infinity. For a fixed nonsquare residue at 431,
  all but at most **two bases in the whole family** almost surely support
  every countable three-coloured graph on subsequences of the sample,
  with the divisibility congruences of the original construction.
* For any starting base one can specify a family of \(2^m\) twists
  in advance. On a typical tuple with fewer than \((2-\epsilon)m\)
  pairs, every refinement of the observed adjacency graph into
  actual colours occurs **exactly equally often** in this family.

The [absolute product limit](HECKE_TWO_RANDOM.md#the-order-of-limits)
remains open. We give an equivalent test involving one quartic field per
pair of rows, with a bounded number of Frobenius conditions even as the
fields vary.

## Common vertices across different bases

Use \(E=[1,-1,1,-9,-8]\), \(V=E[2]\), \(G_d=E^{(d)}\) and
\[
 Z=\{d>0\text{ squarefree}: d\equiv1\bmod8,\ (d/431)=1,\
                       \operatorname{Sel}_2(G_d)=0\}.
\]
A cell for \(d\) consists of good primes away from \(2\cdot431d\)
with \((p/431)=-1\), one fixed odd residue modulo 8 and fixed Legendre
signs at all split divisors of \(d\) (Frobenius identity on \(V\)).
The standard cell uses residue 1 and all signs positive. Cells are
compatible if all their common prescriptions agree.

Recall the [local switches](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes).
The singleton \(x_{d,p}\in H^1(\mathbb Q,V)\) switches just the
Kummer line at \(p\), ramifying there. For distinct vertices in one
cell write \(A_d(p,q)\) for its binary unramified localization at \(q\).
The colours of \(G_d^{(pq)}\) are

| Test | Colour | Meaning |
|---|---|---|
| \(A_d=1\) | \(0\) | trivial two-Selmer |
| \(A_d=0,\ B_d=1\) | \(K\) | rank zero and \(\Sha[2^\infty]\simeq(\mathbb Z/2)^2\) |
| \(A_d=0,\ B_d=0\) | \(L\) | the whole two-Selmer plane lifts to four-Selmer |

At a nonedge (\(A_d=0\)), \(B_d\) is the Cassels–Tate bit on
\(x_{d,p},x_{d,q}\). Colour \(0\) also gives rank zero.

Fix \(d_0,\ldots,d_m\in Z\) with compatible cells. Let \(S\) consist
of \(\infty,2,431\) and the prime divisors of all the \(d_j\). Write
\(\mathcal H=H^1_{\mathrm{unr\ outside}\ S}(\mathbb Q,V)\).
In the cell intersection take the primes \(q\) satisfying
\[
  \lambda_{\sigma_q}h(\mathrm{Fr}_q)=0\quad(h\in\mathcal H),       \tag{1}
\]
where \(\sigma_q\) is residual Frobenius and \(\lambda_\sigma\)
is the nonzero functional killing \((\sigma-1)V=V^\sigma\).
Call this vertex set \(P\). It may further be restricted to any
compatible reduced progression. If the bases lie in one
[fibre](HECKE_TWO_DENSITY.md#2-grouping-by-local-conditions), **omit
(1)** and take the full common cell, again allowing a progression.

Within any such progression and cell intersection, (1) has relative
prime density \(2^{-\dim\mathcal H}\). Indeed for any independent list
of classes the [simultaneous evaluation argument](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
gives the full image \(V^t\) on the residual kernel, also after
fixing cyclotomic data. Here \(t\) is the list length. A proper
image would be annihilated by a nonzero binary combination of the
projections, impossible by \(H^1(S_3,V)=0\). The module \(V^t\)
has no nonzero trivial quotient, so abelian restrictions preserve
this image. Apply [Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to a basis and project to binary coinvariants. This also applies
after adjoining independent classes to the list.

For \(q\in P\) the class \(x_q=x_{d_j,q}\) is independent of \(j\).
In the case of (1), equation (3) and the complementary Lagrangians
in [the local calculation](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes)
apply with this enlarged \(S\). They give \(x_{d_j,q}|_S=0\) for
every \(j\). Two such classes have unramified difference at \(q\)
by uniqueness of the ramified line. Their difference lies in
\(\mathcal H\) and vanishes on \(S\), hence is zero by base vanishing.
Within a single fibre all local conditions already agree. Write \(A\)
for the common adjacency and on a nonedge put
\[
                     D_j=B_{d_j}+B_{d_0}\quad(1\le j\le m).
\]

## A relative graph law

**Theorem 1 (Fixed bases).**
Assume that the squareclasses \(d_0d_j\), \(1\le j\le m\), are
independent. On \(P\) use a separate edge symbol for
\(A=1\) and a vector \(D\in\mathbb F_2^m\) for \(A=0\).

1. Given distinct old vertices \(a_1,\ldots,a_t\) in \(P\), the row to
   a fresh prime of \(P\) has independent entries in relative natural
   prime density, each with law
   \[
             \Pr(A=1)=1/2,\qquad
             \Pr(A=0,D=v)=2^{-1-m}\quad(v\in\mathbb F_2^m).       \tag{2}
   \]
   One may additionally impose any compatible reduced progression
   on the fresh prime, including congruence to one modulo all \(a_i\)
   when compatible.
2. On uniform ordered distinct primes of \(P\cap(Y,2Y]\) the joint law
   of all pairs on \(k\) vertices has total variation distance \(o(1)\)
   from the product of (2) for \(k\le c\sqrt{\log Y}\), as \(Y\to\infty\).
   Each individual pattern has additive error
   \(O(k^2\exp(-b\sqrt{\log Y}))\) for \(k\le\#(P\cap(Y,2Y])\).
   The positive constants may depend on all fixed data.

For two distinct bases in one fibre this gives the probabilities
\(1/2,1/4,1/4\) for zero, equal bits and unequal bits in **every**
cell. It leaves the orientation of the bits undetermined.

### A cochain for a difference

Fix the old vertices and a row of adjacencies, with nonedge indices
\(I\). By separate ramification the \(x_i=x_{a_i}\) are independent
modulo \(\mathcal H\). Thus every adjacency row has conditional density
\(2^{-t}\) by the same evaluation argument, with or without (1).

Partition the fresh primes of this row by local squareclasses at
\(S'=S\cup\{a_1,\ldots,a_t\}\) and Frobenius conjugacy class on
\(V,x_1,\ldots,x_t\). In each nonempty part choose a reference \(r\)
and mark places above \(r,q\) giving the same representative \(g\)
of that class. For \(i\in I\) add a fixed coboundary to \(x_i\)
so that \(x_i(g)=0\), possible by the nonedge test. These cocycles
now vanish on both marked decomposition groups. Put
\(\sigma=g|_V,\ \alpha_j=\chi_{d_0d_j}\), with binary quadratic
characters.

For each \(j\), including zero, take a relaxed lift \(z_{ji}\) of
the chosen \(x_i\) to \(G_{d_j}^{(a_i r)}[4]\), four-Kummer off \(r\)
and unramified \(V\)-valued at \(r\). Existence and the normalization
are exactly the [relaxed lifts in Lemma 3](HECKE_TWO_RANDOM.md#the-cochain-identity).
Identify underlying four-torsion groups by twisting. The difference
\(Z_{ji}=z_{ji}-z_{0i}\) takes values in \(V\) and
\[
       \partial Z_{ji}=\alpha_j\smile x_i,\qquad
       D_j(a_i,q)=\lambda_\sigma Z_{ji}(\mathrm{Fr}_q).             \tag{3}
\]
The differential follows since changing a sign adds the double of a
four-torsion value. The cochain is unramified outside \(S,a_i\),
even at \(r\).

For the second identity when \(q\ne r\), use \(z_{ji},z_{0i}\) as
global cochains for the twists with \(q\) in place of \(r\). Both
differentials in the new actions are \(\chi_{qr}\smile x_i\).
In [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
the right input is the **same cocycle** for \(x_q\), so use the same
primitive in both formulas. At \(S'\) the ratio is locally square,
and the two old lifts are still four-Kummer in their respective
curves. Use them locally there. At \(r,q\) use zero local lifts.
At \(r\) both discrepancies and the right input are unramified.
At \(q\) the discrepancies are unramified \(V\)-valued, and pairing
with the ramified generator reads their projected difference.
At all other places take genuine unramified four-Kummer lifts in
the new curves, possible by good odd reduction and local Kummer
surjectivity onto the two-Kummer condition. The old cochains are
unramified but need not be cocycles there. After cancelling the common
primitive the difference of the two discrepancies is an unramified
\(V\)-cocycle, since their differentials agree. It pairs trivially
with the unramified right input. This proves (3). For \(q=r\) apply the relaxed
local formula directly. No comparison of the two four-Kummer
conditions at a bad prime of the bases is needed.

### Translating the row

Use the finite quotient recording the action on \(V\), the \(x_i\),
a basis of \(\mathcal H\), the \(\alpha_j\), the abelian tests and
the indicated \(Z_{ji}\). Equation (3) gives its multiplication law.
The projected values above \(g\) are independent of the marking.
Indeed if \(h\) centralizes \(g\) downstairs on \(V,x_1,\ldots,x_t\),
then \(x_i(h)\in V^\sigma\) for \(i\in I\). For \(b\) over \(g\)
compare \(hb\) and \((hbh^{-1})h\) in (3). The new value is
\[
  Z_{ji}(hbh^{-1})=h Z_{ji}(b)+(1+\sigma)Z_{ji}(h)
                              +\alpha_j(b)\sigma x_i(h).
\]
Its projection is unchanged. This works even if the prime is inert
for \(\alpha_j\).

The characters \(\alpha_j\) remain independent on the residual
kernel, since the only quadratic subfield of \(\mathbb Q(V)\) is
imaginary and all the products are positive. Choose \(u\) fixing \(V\)
with \((\alpha_j(u))_j\) any specified unit vector. Choose \(h\)
fixing \(V\) and the quadratic fields with \((x_i(h))_i\) arbitrary
by simultaneous evaluation. The commutator \(z=[u,h]\) fixes all
abelian labels and kills all ordinary \(V\)-cocycles, including the
tests in (1). Comparing \(uh\) and \(hu\) gives
\[
                         Z_{ji}(z)=\alpha_j(u)x_i(h).             \tag{4}
\]
Left translation by \(z\) thus shifts a chosen column arbitrarily
above \(g\). Conjugate the translation over conjugates of \(g\).
All words on the nonedges occur equally often in this finite group,
also after the further congruences. Chebotarev proves part 1.

### The interval estimate

Use the normalized cut norm on the \(N\) vertices in this interval,
the supremum of \(|N^{-2}\sum F(p,q)f(p)g(q)|\) over weights bounded
by one in modulus. Here \(N\asymp Y/\log Y\) by natural density and
the prime number theorem. It suffices to get cut error
\(O(\exp(-b\sqrt{\log Y}))\) for
\[
        (-1)^A,\qquad {\bf1}_{A=0}(-1)^{v\cdot D}
                                  \quad(0\ne v\in\mathbb F_2^m)   \tag{5}
\]
with zero diagonal, by finite Fourier inversion. The first is a
restriction of [Proposition 4](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move)
by extending weights by zero, at bounded normalization cost.

For the second use Cauchy–Schwarz as in (11) there. For distinct
rows \(p,p'\) the inner sum over \(q\) uses the product of their
entries in (5), extended by zero off \(P\). Use (3) with \(t=2\),
both nonedges required. There are boundedly many parts and all
quotients have bounded degree depending only on the fixed data.
The varying squareclass tests at \(p,p'\) use just quadratic
characters. No progression modulo \(p\) or \(p'\) is imposed.
The ramification is confined to a fixed set and \(p,p'\), because
the reference primes disappear from (3).

In (4) take the unit vector at a nonzero coordinate of \(v\).
We can choose \(h\) in the normal closure of inertia at \(p\) with
\(x_p(h)\) arbitrary and \(x_{p'}(h)=0\). In fact inertia gives a
nonzero translation, and its conjugates give all three nonzero
vectors. They fix \(V\) and kill all \(\alpha_j\) for large \(Y\).
Thus the commutator also belongs to this normal closure. Choosing
\(\lambda_\sigma x_p(h)=1\) reverses the sign on the part while
preserving all restrictions. Each class function, extended by zero,
therefore averages to zero on every coset of that normal subgroup.

The [faithful character estimate](https://arxiv.org/pdf/2405.08383#page=3)
of Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9, now applies
exactly as in Proposition 4. Every contributing irreducible character
on its faithful quotient retains ramification at \(p\), and all
discriminants are at most \(Y^B\) for fixed \(B\) by the bounded
degree and ramification. With \(2B\varepsilon<1/4\) the exceptional
fields exclude \(O(Y^{1/4})\) first primes. For every other first
prime each inner sum is \(O(N\exp(-b_0\sqrt{\log Y}))\), allowing
bounded changes at ramified primes. The squared cut norm is at most
the normalized sum of absolute row correlations, including a diagonal
cost \(1/N\). This proves the claimed saving. Finally the
[pattern and event telescoping bounds](HECKE_TWO_RANDOM.md#from-cuts-to-random-graphs)
cost \(O(k^2)\) and \(O(k^2(1+2^m)^{2k})\) times the cut error
respectively, plus \(O(k^2/N)\) for collisions. This proves part 2.
\(\square\)

## How often the actual patterns occur

**Theorem 2 (Two fixed bases in one interval).**
Take distinct \(d,e\in Z\) and compatible cells. For each fixed \(h\)
there is \(\rho>0\) such that at **every sufficiently large** \(Y\),
one of these two bases has frequency at least \(\rho\) for **every**
labelled three-colour pattern on \(h\) vertices in its own full cell
in \((Y,2Y]\). The base may depend on \(Y,h\).

Consequently, from any sequence of scales tending to infinity one can
extract a single subsequence on which the following holds.

* In the standard cells, for all but at most one fixed \(d\) in all
  of \(Z\), every fixed pattern has a strictly positive limiting frequency.
* For all cells simultaneously the same conclusion holds outside
  \(O_\epsilon(X^\epsilon)\) bases up to \(X\), for each \(\epsilon>0\).
* For each such base and cell a sample of **any** feasible size
  \(k(Y)\to\infty\) contains all patterns through any fixed size with
  probability tending to one along the subsequence.

These conclusions hold on every subsequence on which all the finite
frequencies converge. In particular, if all these limits exist on
the full sequence, the positivity conclusions hold there.

**Proof.**
Work first on the common set \(P\) of Theorem 1. On these vertices
there are three known indicator matrices, for \(0\), for equal bits
and for unequal bits. Their cut errors from \(1/2,1/4,1/4\) tend
to zero by (5). Use zero diagonal for all indicators. For any set
\(U\) of size at least a fixed positive fraction of \(N\), count a
pattern on \(s\) vertices by injective labelled copies divided by
\(|U|^s\). We prove that either all \(h\)-patterns for \(d\), or all
\(j\)-patterns for \(e\), have these densities bounded below by a
constant \(c_{h,j}>0\) for large enough \(Y\). The constant can be
independent of the fraction, with the threshold allowed to depend
on it. This is immediate for \(h=1\) or \(j=1\).

Induct on \(j\) for fixed \(h\ge2\). Choose \(0<\tau<1/4\) so small
that \((j-1)\tau<c_{h,j-1}4^{1-j}/4\), and set
\(\delta=(\tau/2)^h/(4h)\). If every rectangle \(A\times B\) in
\(U^2\) with both sides of size at least \(\delta |U|\) has density
at least \(\tau\) of each \(d\)-colour, embed any prescribed
\(h\)-pattern greedily. Keep candidate sets for later vertices.
When choosing a vertex, fewer than \(\delta |U|\) candidates fail
to send a required colour to at least a \(\tau/2\) fraction of any
one later set. Each candidate set has size at least
\((\tau/2)^{h-1}|U|\), and excluding the failures leaves at least
\(\delta |U|\) choices. The zero diagonal prevents collisions.
This gives density at least \(\delta^h\).

Otherwise fix a deficient rectangle. Its rare colour cannot be \(0\)
for large \(Y\). If, for instance, \(K\) is rare for \(d\), then
the \(K,L\) indicators for \(e\) on this rectangle agree respectively
with unequal and equal bits except on the rare pairs. Interchange them
if \(L\) is rare. Thus each \(e\)-colour differs from its proposed
constant in cut norm normalized on \(A\times B\) by at most
\(\tau+o(1)\). The sets may overlap.

Apply the induction hypothesis inside \(B\). A lower bound for all
\(d\)-patterns there transfers to \(U\) with factor at least
\(\delta^h\). Otherwise for any \(e\)-pattern of size \(j\), put its
first vertex in \(A\) and the others in \(B\). Sum over unrestricted
tuples, since zero diagonal enforces injectivity in the initial product.
Replace just the \(j-1\) cross indicators by their constants, one
at a time. Fixing
all other variables leaves two separated weights, so the normalized
count is at least
\[
            4^{1-j}c_{h,j-1}-(j-1)(\tau+o(1))>0 .
\]
Transfer to \(U\) with factor at least \(\delta^j\). Taking the
minimum of the resulting positive bounds proves the induction.
Use \(j=h,\ U=P\cap(Y,2Y]\). Both full cells contain \(U\) with
positive limiting proportion. Passing to sampling without replacement
only increases the lower bound. This proves the first assertion.

Extract a common convergent subsequence by diagonalization over the
countably many bases, cells and patterns. A cell with any zero limit
is called bad here. Two bad cells on distinct bases are incompatible,
by the first assertion with \(h\) the larger witness size (extend
the smaller witness arbitrarily). This gives the standard-cell claim.
For each base having a bad cell choose one. In the probability space
of a uniform odd residue modulo 8 and independent fair signs at all
split primes, these cylinder sets are pairwise disjoint. Thus
\[
           \sum_{d\text{ with a bad cell}}2^{-2-s(d)}\le1,
           \qquad s(d)=\#\{\text{split primes dividing }d\}.
\]
Since \(2^{s(d)}\ll_\epsilon d^\epsilon\) by absorbing the finitely
many primes \(\ell<2^{1/\epsilon}\), this proves the count.

Finally use the first \(\min(k,\lfloor N_C^{1/3}\rfloor)\) draws
where \(N_C\) is the full cell size. They can be coupled to draws
with replacement with collision error \(o(1)\). In independent
blocks of \(h\) draws every fixed pattern then has probability bounded
below on the good cells. There are only finitely many patterns
through size \(h\). This proves the sampling claim. \(\square\)

## Countable graphs on actual random primes

**Theorem 3 (At most two exceptions in \(Z\)).**
Fix a nonzero nonsquare \(c\bmod431\) and a deterministic sequence
\(Y_n\to\infty\). Independently sample a uniform prime from each
\((Y_n,2Y_n]\), ignoring any empty initial intervals. For all but at
most two fixed \(d\in Z\), almost surely the sample has an increasing
subsequence carrying every countable three-coloured complete graph
in its given order on further subsequences. The vertices of the
subsequence satisfy
\[
  p\equiv c\bmod431,\qquad p\equiv1\bmod\operatorname{lcm}(840,d),
  \qquad q\equiv1\bmod p\quad(p<q).
\]
The exceptional bases may depend on \(c\) and the schedule.
In particular the [original set \(U_c\)](HECKE_TWO_DENSITY.md)
satisfies \(\#(Z\setminus U_c)\le2\) without truncation. Its relative
density among eligible bases is \(\prod_{j\ge1}(1-2^{1-2j})\).

**Proof.**
For any three distinct members of \(Z\) the two ratios are independent
squareclasses. Use the standard cells and impose both fixed
congruences with all three bases in the modulus in place of \(d\).
These congruences are compatible. In Theorem 1 every fixed finite
row request with the additional earlier-prime congruences has
positive natural density among **all** primes. Indeed all the old
vertices are coprime to the modulus. Such a set has the same positive
limiting fraction in \((Y_n,2Y_n]\), by \(\pi(2Y)/\pi(Y)\to2\).
Independence gives infinitely many hits almost surely by multiplying
the miss probabilities on any tail. There are only countably many
requests, including all possible finite lists of old vertices and
all triples of bases. Thus the construction below can use fresh
hits in sample order, increasing in size at every step.

We adapt the [two marked levels in Proposition 3](HECKE_TWO_DENSITY.md#4-two-ways-to-code-a-nonedge).
Use vertices \((u,r)\) indexed by finite binary strings and integers
\(r>|u|\), filled by increasing \(r\), breaking ties arbitrarily.
For incomparable \(u,v\) with \(|u|<r<|v|<s\) prescribe the pair of
\((u,r),(v,s)\) by the two-bit word \(w=v(|u|)v(r)\), starting at
position zero. Code \(11\) gives colour \(0\). Codes \(00,10,01\)
give nonedges with \(D=w\). Take all other pairs of vertices to have
colour \(0\). This only prescribes relative information.

For a strong embedding \(f:2^{<5}\to2^{<\omega}\) with level map
\(M\), record the six reference bits on
\[
           (f(i),M(2)),\quad (f((1-i)w),M(4)),
           \qquad i=0,1,\quad w=00,10,01.
\]
Here juxtaposition concatenates bits. Strong means that \(f(uj)\)
extends \(f(u)j\) and levels increase strictly. These are nonedges of
the indicated codes. Apply [Milliken's theorem, Definition 2.20 and
Theorem 2.26](https://arxiv.org/pdf/2007.09739v2#page=27) to the
leafless binary tree. Two successive applications with at most
sixteen colours each suffice, first fixing four bits, then the
remaining two inside the resulting infinite strong subtree.

In the final subtree, if the marking levels also belong to its level
set, the reference bit of every coded nonedge depends only on \(w\)
and the direction \(i\) taken by the shorter string at the meet.
Use that meet as root, then the four levels \(|u|,r,|v|,s\), completing
the unused branches in the subtree. For each direction let \(b\)
be the three reference bits in the displayed code order. The three
words on the three bases are
\[
                        b,\qquad b+010,\qquad b+001 .
\]
At most one is constant, since no pair differs by \(000\) or \(111\).
The two directions exclude at most two bases. On a remaining base
both \(K\) and \(L\) can be requested in either direction, and
\(11\) always supplies \(0\).

For clarity, let \(f_\infty\) denote the final embedding with level
map \(M_\infty\). For the \(n\)-th vertex use a string \(t_n\) of
length \(3n+1\), putting one at \(3n\) and zeros at \(3j,\ j<n\).
Fill positions \(3j+1,3j+2\) successively for increasing \(j<n\).
The direction of \(t_j\) at its meet with \(t_n\) is already known,
as the strings diverge by \(3j\). Choose the code for the requested
colour. Then
\((f_\infty(t_n),M_\infty(3n+2))\) reads exactly these codes, since
a strong embedding preserves the bits at its marked levels. Apply
this to the graph on nonnegative integers whose \(j,n\) colour for
\(j<n\) is ternary digit \(j\) of \(n\) in a fixed ordering of the
colours. Every finite prescription on earlier indices occurs
arbitrarily late, so this one graph contains all the required graphs
on subsequences, as does each of its tails.

It remains to put the choice of exceptional bases **before** the
random draws. For a fixed \(d\) let \(E_d\) be the event of an
embedding of that ternary graph with the required congruences and
increasing primes. It is unchanged by deleting any finite prefix.
Here are measurability details to account for the infinite search.
For each finite increasing list \(s\) of sample indices let \(A_s\)
be the set where it starts such an embedding. Choose a measurable
superset \(H_s\) of equal outer measure inside the cylinder where
the finite embedding is valid, using a countable intersection of
approximations. Since \(A_s=\bigcup_n A_{s^\frown n}\) over possible
next indices, \(H_s\setminus\bigcup_n H_{s^\frown n}\) is null.
Off the countable union of these null sets every point of
\(H_\emptyset\) has an infinite branch. Thus \(E_d\) is measurable
in the completion, and the same proof on each tail puts it in every
completed tail sigma field. By independence it is independent of
each finite cylinder, hence of itself by the monotone class argument,
so its probability is zero or one.

Every triple has union probability one by the construction. At most
two bases can have probability zero, and countable intersection
allows all remaining bases simultaneously. Restrict the ternary
graph to an ordered universal two-colour graph on \(0,K\) to obtain
the rank-zero sequence in \(U_c\). The reverse inclusion \(U_c\subseteq Z\)
and the density of \(Z\) are the [base obstruction and density theorem](HECKE_TWO_DENSITY.md).
\(\square\)

### What differences alone cannot force

There is a sharp obstruction in abstract sign arrays. Fix two
bases \(d,e\) and enumerate the primes increasingly, extending any
undefined adjacency entries by zero. Give vertex \(n\) the key
\[
           ((A_d(i,n),A_e(i,n)))_{i<n}
\]
padded by zeros, ordered lexicographically with ties broken by \(n\).
On each pair in prime order add one common bit to all defined
pairing bits, chosen to force \(B_e=0\) on increasing keys if
defined and \(B_d=0\) on decreasing keys if defined. All differences
and all adjacencies are preserved. But \(K\)-pairs on \(d\) now
require increasing keys, and on \(e\) decreasing keys. Neither can
realize an ordered graph with all pairs in the tail \(1,2,\ldots\)
coloured \(K\) and with alternating \(0,K\) from vertex zero.
In a monotone sequence of keys every finite initial segment of the
key eventually stabilizes, including the entry for the initial
prime of the proposed embedding.

Even the **pair frequencies** can be biased simultaneously at every
base in a fixed fibre while retaining all relative information.
Enumerate its members \(d_j\), choose positive \(\lambda_j\) summing
to one, and on each nonedge independently pick \(j\) with these
probabilities and flip all bits together to make \(B_{d_j}=0\).
The conditional expectation of the new signed nonedge entry for
\(d_i\) is the sum with weights \(\lambda_j\) of the old products
\({\bf1}_{A=0}(-1)^{B_{d_i}+B_{d_j}}\), extended by zero on edges.
Its average converges to \(\lambda_i/2\) by (2) for pairs and
truncation of the summable tail. The variance of the actual average
is \(O(N^{-2})\) by independence over unordered pairs. The variances
are summable over integer \(Y\) since \(N\asymp Y/\log Y\).
Thus almost surely all these limits hold simultaneously by Chebyshev
and the union bound on tails. Moving \(Y\) by less than one changes
only \(O(1)\) vertices, giving the same limits for real \(Y\).
These two examples concern the information in comparisons. Neither is an arithmetic counterexample.

## Exact counts on the same sampled vertices

There is a way to remove the unknown orientation **exactly** if
we allow a further random choice of base. The vertices are drawn
first. We can then count how many members of a prescribed finite
family of curves realize each assignment on these very vertices.

Fix any \(d\in Z\) and a cell. In increasing order take the
three-cycle primes \(\ell_i\equiv1\bmod 8d\) away from \(2\cdot431d\).
These have positive prime density by Chebotarev, since the residual
field meets the cyclotomic field trivially (its only quadratic
subfield has conductor 431). For \(a\in\mathbb F_2^m\) put
\[
                        d(a)=d\prod_{i=1}^m\ell_i^{a_i}.
\]
All \(2^m\) bases lie in the same fibre in \(Z\), with exactly the
same vertex cell and adjacency.

**Theorem 4 (Equally many realizations of every refinement).**
There is \(c>0\) such that for any \(m=m(Y)\to\infty\) with
\(m\le c\sqrt{\log Y}\), the following holds for \(k\) uniform
distinct primes of the cell in \((Y,2Y]\). Suppose
\(\binom k2\le(2-\epsilon)m\) for fixed \(0<\epsilon<2\).
With probability \(1-o(1)\), if the tuple has \(r\) nonedges,
**each** of the \(2^r\) assignments of \(K,L\) to them occurs
on exactly \(2^{m-r}\) of the \(d(a)\). All other pairs have
colour \(0\) throughout. In particular a uniform independent
choice of \(a\) gives the absolute product law in total variation
up to \(o(1)\), with exactly fair independent bits conditional on
each successful tuple.

For example, on a triangle with two nonedges, each of the four
assignments occurs on one quarter of the bases on success. Above
the threshold, if \(\binom k2\ge(2+\epsilon)m\), the probability
of realizing all assignments tends to zero.

**Proof.**
First, on every nonedge of the cell the actual bit is affine in
the parameter,
\[
 B_{d(a)}=B_d+\sum_i a_i(B_{d(e_i)}+B_d),                         \tag{6}
\]
where \(e_i\) is the \(i\)-th unit vector. We verify the four-term
identity for \(0,a,b,a+b\) without any splitting requirement at
the vertices. In the exact sequences for \(G_{d(a)}^{(pq)}[4]\)
the kernel and quotient are the common \(V\) with common local
conditions. Fix cocycles for \(x_p,x_q\). Take the same underlying
global four-torsion cochain lifting \(x_p\) in all four calculations.
Relative to the action for \(d\) its differential changes by
\(\chi_{d(a)d}\smile x_p\). Thus the four differentials sum to zero.
The sum of the four primitives in
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
is a global Brauer cocycle and contributes zero in total by
[reciprocity, Theorem 4](https://www.numdam.org/article/AST_1992__209__215_0.pdf#page=6).

At every place other than the \(\ell_i\) the varying twist characters
have locally at most two values as characters. They are trivial at
two and infinity and unramified at the remaining finite places.
Choose the same local four-Kummer cocycle lift of \(x_p\) whenever
the local character agrees, using the twist identifications. Indeed
the local square ratio gives an isomorphism identifying the Kummer
conditions, with either sign giving the same subgroup. Each character
occurs an even number of times, so the four \(V\)-valued discrepancies
sum to zero. At \(\ell_i\), \(H^1(\mathbb Q_{\ell_i},V)=0\), so
write the local \(x_p\) as a coboundary and take the coboundary of
a fixed lift of that point in each action. These are four-Kummer
lifts of the chosen cocycle. Their changes are linear in the varying
character, since a sign change adds the double of a point. Again
the discrepancies sum to zero. This proves (6).

For every \(a\ne0\) the cut norm on the common cell of
\[
            {\bf1}_{A=0}(-1)^{B_{d(a)}+B_d}
\]
is at most \(C\exp(Cm-b\sqrt{\log Y})\), for constants \(C,b>0\)
independent of \(m\le\sqrt{\log Y}\). Here we retain the dependence
on the number of primes in the [proof of Proposition 4](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move).
Indeed \(\ell_i\ll_d (i+1)\log(i+2)\) by the fixed positive
prime density, so \(d(a)\le\exp(O_d(1+m\log(m+2)))\le Y\) for large
\(Y\). Take \(R=X=Y\) and exponent one there. Before the final
absorption of \(2^{O(|S|)}\), there are \(2^{O_d(1+m)}\) row parts
and that many terms per inner sum. The degrees per term and the
power bounding discriminants are absolute since the product of
ramifying primes is \(O(Y^4)\). Thus the same exceptional-field
bound, saving per term and Cauchy–Schwarz step give the displayed
estimate. Restricting the weights to the fixed cell costs only a
constant. The adjacency sign alone has cut bound
\(C\exp(-b\sqrt{\log Y})\), decreasing \(b\) if necessary.

Set \(s=\binom k2\). For any fixed shape of the adjacency graph,
the linear part of (6) on the \(r\) nonedges gives an \(r\times m\)
matrix \(D\). Fix \(0\ne u\in\mathbb F_2^r\). Fourier inversion gives
\[
 \Pr(\text{shape},\ u^tD=0)
 =2^{-m}\Pr(\text{shape})
    +O\left(C\exp(Cm-b\sqrt{\log Y})+s/N\right),                  \tag{7}
\]
where \(N\) is the cell size. In fact for each nonzero Fourier
index \(a\), the selected pairs in the product for the shape now
carry the signed indicator for \(d(a),d\) by (6). Keep just one
selected pair free. All other factors give separated weights after
fixing the other vertices. This costs one cut bound with replacement,
and avoiding collisions costs \(O(s/N)\). The Fourier coefficients
have absolute sum one.

On shapes with \(r\le(1-\epsilon/4)m\), sum (7) over nonzero \(u\)
and then over shapes. The main terms total at most \(2^{-\epsilon m/4}\).
The errors cost at most \(3^s\) times the displayed error since
\(\sum_{\rm shapes}2^r=3^s\). This tends to zero for sufficiently
small \(c\). On the other hand \(r\) has the binomial \((s,1/2)\)
law up to \(o(1)\) in total variation by the adjacency cut estimate
and event telescoping. Its mean in that model is at most
\((1-\epsilon/2)m\) and variance \(O(m)\). Thus the excluded shapes
have probability \(o(1)\). With high probability the matrix has full
row rank, including the empty matrix when \(r=0\). Every fibre of
the affine map has size \(2^{m-r}\), proving the claim. Mixing over
the adjacency shapes gives the total variation assertion.

For the converse use just the first vertices up to the least size
with at least \((2+\epsilon)m\) pairs. The same binomial comparison
applies since that size is \(O(\sqrt m)\). With high probability
there are more than \(m\) nonedges already there. Fewer bases than
assignments makes full realization impossible. \(\square\)

## The remaining absolute estimate

Fix one \(d\in Z\) and any one full cell. In \((Y,2Y]\) write
\(N\) for its size and put
\[
  W(p,q)={\bf1}_{A_d=0}(-1)^{B_d(p,q)},\qquad
  S_{p,p'}=\sum_q W(p,q)W(p',q),\qquad
  R=N^{-3}\sum_{p\ne p'}|S_{p,p'}|.                               \tag{8}
\]
As before the diagonal is zero. Only common nonedges enter each sum.

**Theorem 5 (A four-cycle test and one quartic field).**
For this fixed base and cell the following are equivalent as \(Y\to\infty\).

1. All finite labelled patterns converge to the independent law
   \((1/2,1/4,1/4)\) on \(0,K,L\).
2. On four uniform distinct vertices in cyclic order the probability
   that the four cycle pairs are **all \(K\) or all \(L\)** is at most
   \(1/128+o(1)\). The two diagonals are unrestricted.
3. \(R=o(1)\).

Each \(S_{p,p'}\) for distinct rows has the formula (11) below with
one quartic field of absolute discriminant \(\asymp_d(pp')^2\).
It uses \(O_d(1)\) pieces and Frobenius data of degree \(O_d(1)\)
and discriminant at most \(Y^{O_d(1)}\). These bounds are unconditional.

### Why the upper bound suffices

Use independent uniform vertices for averages, with collision cost
\(O(1/N)\) for four vertices. For the weighted cut norm \(\delta\)
of \(W\) one has
\[
 \delta^2\le R+1/N,\qquad R\le\delta,\qquad
 R^2\le t_4(W)=N^{-4}\sum_{p,p'}S_{p,p'}^2 .                     \tag{9}
\]
Cauchy–Schwarz in the second coordinate proves the first inequality
by expansion. For the second, fix \(p'\) and use the weights
\(\operatorname{sgn}S_{p,p'}\) (zero at \(p=p'\)) and \(W(p',q)\).
The last is Cauchy–Schwarz and symmetry. The displayed \(t_4\) is
the average product of \(W\) around a four-cycle.

The nonedge indicator \(M\) has cut error \(o(1)\) from \(1/2\) by
Proposition 4 of the [interval theorem](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move)
with \(d\) fixed. The \(K,L\) indicators are \((M-W)/2,(M+W)/2\).
Expand the two cycle products and replace each \(M\) by \(1/2\)
by telescoping. Only even terms in \(W\) remain. With
\(w(p)=N^{-1}\sum_q W(p,q)\) the probability in part 2 is
\[
 \frac1{128}+\frac18\left(
       \mathbb E w^2+\tfrac12(\mathbb E w)^2+t_4(W)\right)+o(1).   \tag{10}
\]
Indeed four adjacent edge pairs give the degree second moment and
two opposite pairs give the squared mean. All terms in parentheses
are nonnegative. Thus 2 implies 3 by (9), and 3 gives cut convergence
for all colours, hence 1 by the same telescoping. The product law
gives \(2(1/4)^4=1/128\), proving necessity.

### One moving field per pair of rows

We adapt the [quartic formula for fixed rows](HECKE_RADO_PRIME_ROWS.md#one-quartic-field-for-each-sum-of-bits).
Write \(p_1=p,p_2=p'\), \(x_i=x_{d,p_i}\), \(x=x_1+x_2\) and
\(\Sigma=\{\infty,2,431,p,p'\}\cup\{\ell:\ell\mid d\}\).
The affine action \(v\mapsto gv+x(g)\) has full group
\(V\rtimes S_3\simeq S_4\), by separate ramification and simultaneous
evaluation. Write \(J\) for the quartic field of the origin,
\(H\) for its closure and \(F=\mathbb Q(V)\). Changing representatives
conjugates the point stabilizer, hence gives the same field up to
isomorphism. The action is unramified outside \(\Sigma\).
Inertia at each moving row prime acts by a nonzero translation,
a tame double transposition of discriminant exponent two for large
\(Y\). The other discriminant exponents are bounded in degree four,
as in the [local different bound](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move).
This proves the stated discriminant size.

For common nonedges \(q\) mark places and normalize both \(x_i\)
on each Frobenius class on \(V,x_1,x_2\) as in (3). The two fixed
points of \(\sigma\) give two linear primes in \(J\), the other
orbit a quadratic prime \(\mathfrak Q_q\). Let \(\mathfrak q\)
be the linear prime at zero. Refine by the class of \(\mathfrak q\)
in the narrow ray group **modulo squares**, with finite modulus
\(8\mathcal O_J\) above two and exponent one at primes above the odd members of
\(\Sigma\). These are marked Frobenius data by
[Milne, V.3.5–3.6](sources/milne-cft403.pdf#page=167).
Choose a marked reference \(r\) in the same interval for each
occurring part, with corresponding linear prime \(\mathfrak r\).
Choose \(\alpha\in J^\times\) totally positive and congruent to
one at the finite modulus with
\[
                (\alpha)=\mathfrak q\mathfrak r^{-1}\mathfrak b^2 .
\]
The ray criterion gives such a fractional ideal \(\mathfrak b\)
prime to the modulus. It can also avoid all places over \(q,r\)
by multiplying by a principal ideal with prescribed valuations
and generator congruent to one at the modulus, changing \(\alpha\)
by a square. This uses weak approximation. For \(q=r\) with the
reference marking use \(\alpha=1\). In general \(N_{J/\mathbb Q}\alpha=q/r\)
modulo squares. Since the ray conditions make \(\alpha\) locally
square above \(\Sigma\), \(q/r\) is locally square there as well.

Let \(z_{i,r}\) be the relaxed lifts in \(G_d^{(p_i r)}[4]\) as
above. For each of the common nonedges we have
\[
 \boxed{\displaystyle
 W(p,q)W(p',q)=
 (-1)^{\lambda_\sigma((z_{1,r}+z_{2,r})(\mathrm{Fr}_q))}
                  \left(\frac{\alpha}{\mathfrak Q_q}\right)_J .}   \tag{11}
\]
The evaluation in the exponent is \(V\)-valued at the marked place.
Summing gives \(S_{p,p'}\).

To prove the formula, let \(\chi=\chi_{qr}\) and use the action
\(g(a,v)=(a,gv+a x(g))\) on \(\mathbb F_2\oplus V\). Take square
roots of the four conjugates of \(\alpha\). Their signs under Galois
transport give the permutation Kummer cocycle. Send basis vectors at
\(v\) to \((1,v)\), an equivariant map for the affine permutation
action. The resulting cocycle \((\chi,U)\) has the stated first
coordinate by the norm and satisfies \(\partial U=x\smile\chi\).
Hence \(C=U+\chi x\), with pointwise product, satisfies
\(\partial C=\chi\smile x\). At \(\Sigma\) the permutation cocycle
is a coboundary, so \(C\) is locally a coboundary plus a multiple
of \(x\). Away from \(\Sigma,q,r\) it is unramified by even valuations.
At \(q,r\) for \(q\ne r\) just the linear prime at zero has odd
valuation. The inertia image is generated by \((1,0)\), and \(C\)
is an unramified \(V\)-cocycle there because \(x\) vanishes locally.

Take also relaxed lifts \(z_{i,q}\) of the same representatives.
For \(q\ne r\) the sum
\[
                   C+\sum_{i=1}^2(z_{i,q}-z_{i,r})
\]
is a global \(V\)-cocycle by cancellation of the differentials.
At \(\Sigma\) except \(p,p'\) the differences satisfy the base
Kummer conditions. Indeed the twist ratio is locally square, so the
four-Kummer lifts are on locally identified curves. Their difference
in the kernel satisfies the two-Kummer condition by local Kummer
exactness, and the pair twist preserves the base condition there.
The correction does also, since both \(x_i\) satisfy it. At \(q,r\)
the differences are unramified \(V\)-valued, and at all other good
places all terms are unramified. Thus the sum lies in the base
group relaxed at \(p,p'\), spanned by \(x_1,x_2\) by subtracting
the two ramified coordinates and using base vanishing. Its class
at \(q\) is zero.

Project there by \(\lambda_\sigma\). The \(z_{i,q}\) terms read
the actual two bits by the relaxed local formula. The projection
of \(C\) sums exactly the sign bits on the orbit of length two,
where \(\lambda_\sigma(v)=1\). Their product telescopes to the
sign of \(\mathrm{Fr}_q^2\) on the square root at either member of
the orbit, the quadratic residue symbol in (11). This proves (11)
for every such \(\alpha\), including the reference case directly
from the local formula. No separate ray choices for \(x_1,x_2\)
have entered.

### Uniformly bounded auxiliary data

For a field \(T\) let \(B(T)\) be the space of binary characters
unramified outside the places above \(\Sigma\). Its dimension for
the fixed \(F\) is \(O_d(1)\). By Kummer theory the classes have
even valuations outside these places. Recording the parities at
the added places costs bounded dimension, and the everywhere-even
classes map by the half-divisor to the finite class group two-torsion,
with kernel the units modulo squares.

For each quadratic step \(T'/T\) in \(H/F\), with involution \(\tau\),
\[
 \dim B(T')\le 2\dim B(T')^\tau\le 2(\dim B(T)+1).
\]
The first bound uses \((\tau-1)^2=0\). For the second, an invariant
character of the subgroup extends across the index-two group if
it kills the square of a chosen coset representative. This one
linear condition suffices by the multiplication law, taking value
zero on the representative. Such extensions are unramified outside
the indicated places because \(T'/T\) is. Apply twice since
\(\operatorname{Gal}(H/F)=V\). Restricting from \(J\) to \(H\)
loses at most one dimension since \(\operatorname{Gal}(H/J)=S_3\).
Thus \(\dim B(J)=O_d(1)\). Ray reciprocity puts the dual of the
mod-square ray group in \(B(J)\), proving the bound on its size.

More explicitly, after fixing a representative of each initial
Frobenius class, adjoin the normal closures of these elementary
ray fields. Choose a representative above the initial one for
each refined conjugacy class. This chooses a marked ray label
without imposing any arbitrary subset of primes. Pick the references
with these markings. The actions on four-torsion and values of the
reference cocycles use finite affine groups of bounded order. Adjoin
these fields too and again lift the chosen representatives on each
conjugacy class, so that the prefactor in (11) is fixed on each piece.
At reference primes use the original markings and separate those
finitely many summands. Every stage uses boundedly many fields of
bounded degree, with bounds depending on \(d\). Ramification is
confined to \(\Sigma\) and boundedly many reference primes of size
at most \(2Y\), giving the polynomial discriminant bound. The last
residue symbol in (11) still involves two primes over the **same**
moving rational prime. \(\square\)

### What an analytic estimate must save

For the [fixed-base question](HECKE_TWO_RANDOM.md#the-order-of-limits)
one needs (8) to tend to zero in each cell of each fixed member
of a density-one subset of \(Z\). This allows \(o(N^2)\) exceptional
ordered row pairs for every fixed positive threshold on
\(|S_{p,p'}|/N\). Conversely, failure at a fixed base and cell
forces, along a sequence of scales, \(\gg N^2\) row pairs each
with an **unweighted** symbol sum of size \(\gg N\) on some piece
of (11), by boundedness and pigeonholing. These include \(\gg N^2\)
nonisomorphic quartic fields since their two large ramified primes
recover the unordered row pair. Cancellation piece by piece for
almost all pairs would suffice. The equivalence only requires
cancellation after adding the pieces with their prefactors.

[Koymans–Milović, Theorem 1](https://arxiv.org/pdf/1809.09597#page=2)
uses a Galois field, a set disjoint from its inverses and a short
character sum hypothesis, with the implied constant depending on
the field. The [fixed-row spin argument](HECKE_RADO_PRIME_ROWS.md)
also fixes the fields. Here even the quartic discriminants grow
like \(Y^4\). Another possible comparison is
[Koymans–Smith, Theorem 3.2](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=13).
Their trilinear estimate allows pair weights but saves against
three full height ranges. Tying the character of \(q\) to the
singleton of \(q\) would restrict two inputs to the same prime.
Even at three heights \(Y\) the displayed bound there is of order
\(Y^{3-c}\) times logarithms with \(c<1\), too large for a
two-variable diagonal of order at most \(Y^2\). Neither application
supplies the required varying-field average.
