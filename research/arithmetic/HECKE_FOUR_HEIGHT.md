# Every countable graph in four-prime twists of a positive proportion of elliptic curves

The two fixed primes can be chosen **before** the graph. Every pair of
vertices then gives the same two-dimensional Selmer space, with zero
first Cassels–Tate pairing. The second pairing records adjacency.

Order rational isomorphism classes by \(H(E)=\max(4|A|^3,27B^2)\)
in the short integral model \(y^2=x^3+Ax+B\) with no common fourth
and sixth power scaling. Write \(E_d=E^{(d)}\) and identify all
\(E_d[2]\) with \(V=E[2]\). Use binary values for the pairings,
identifying \(1/2\) in \(\mathbb Q/\mathbb Z\) with one. Write
\(B_d\) for the first form on \(\operatorname{Sel}_2(E_d)\).
On its radical, \(B_d^{(2)}(x,y)\) pairs a four-Selmer lift of
\(x\) with \(y\) via their images in the Tate–Shafarevich group.

**Theorem 1 (Matrices and graphs by height).**
A positive lower proportion of all elliptic curves over \(\mathbb Q\)
have distinct fixed primes \(a,b\) and independent fixed classes
\(x,y\in H^1(\mathbb Q,V)\) with both properties below.

* For every binary matrix \((w_{ij})_{i,j\ge1}\) there are disjoint
  increasing prime sequences \(p_i,q_j\) with
  \(B_{abp_iq_j}^{(2)}(x,y)=w_{ij}\) for all \(i,j\).
* For every simple graph on the positive integers there is an
  increasing prime sequence \(p_i\) with
  \(B_{abp_ip_j}^{(2)}(x,y)=\mathbf1_{\{i,j\}\text{ is an edge}}\)
  for all \(i<j\).

In both assertions every indicated \(d\) is the product of **four
distinct good primes**, all \(1\bmod 8\) and all acting as
transpositions on \(V\). For each such \(d\),
\[
 \operatorname{Sel}_2(E_d)=S=\langle x,y\rangle,\qquad B_d=0.
\]
A one means rank zero and \(\operatorname{Sha}(E_d/\mathbb Q)[2^\infty]\simeq
(\mathbb Z/4)^2\). A zero means the entire plane lifts to eight-Selmer,
allowing positive rank. These readings follow from the
[lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group).
Here \(\operatorname{Sha}\) denotes the Tate–Shafarevich group. Neither assertion
uses BSD.

We first prove the rectangular assertion on the entire output family
of the [height theorem](HECKE_RADO_FAMILY.md#positive-lower-density-by-height).
It allows either value of \(B_{ab}(x,y)\). For the graph, we compare
two bases differing by the fixed twist \(-7\). The comparison forces
their bits at a suitable nonedge to be opposite. Selecting the base
with bit zero costs a bounded factor in height.

## 1. The curves and the local conditions

Let \(E\) be an output of the height construction, including its
congruence at 7 before the auxiliary twists. We will also use
\(F=E_{-7}\). The original good fibres at 3 and 5 have transposition
Frobenius. The fibre at 7 stays good on \(E\), with three-cycle
Frobenius since \(X^3+2\) has no root modulo 7. Twisting preserves
the residual module. Thus \(H^1(\mathbb Q_7,V)=0\) by local duality
and the odd-prime Euler characteristic formula, since \(V\) is
self-dual and has no local invariants there.

The following facts hold for **either** base, denoted by \(G\).
They also explain which local comparisons will be needed over
quadratic fields.

1. \(V\) has image \(S_3\) and \(\operatorname{Sel}_2(G)=0\).
   For the second assertion on \(F\), the twist \(-7\) leaves every
   local Kummer condition of \(E\) unchanged. At 7 use the preceding
   vanishing. At two the twist is square and at infinity the negative
   discriminant gives connected real points. At odd good places away
   from 7 use unramified twisting, and at fibres \(I_1\) use the odd
   discriminant valuation in
   [Mazur–Rubin, Lemma 2.10](https://arxiv.org/pdf/0904.3709#page=7).
2. At 3 and 5 an unswitched fibre is good. A switched fibre is a
   ramified twist of the **original good curve** at a transposition.
   In its binary local hyperbolic plane all ramified twists give the
   unique singular line transverse to the unramified line, by
   [Mazur–Rubin, Lemma 2.11](https://arxiv.org/pdf/0904.3709#page=7)
   and [Klagsbrun–Mazur–Rubin, Lemmas 3.7, 5.2, 5.4 and proof of
   Proposition 5.9](https://arxiv.org/pdf/1111.2321#page=14).
   Multiplying the twisting parameter by any unit, including \(-7\),
   keeps this line. This handles both additive fibres even though
   their Tamagawa numbers are two.
3. Consequently the [graph kernel and progression law](HECKE_RADO_FAMILY.md#the-exact-graph-criterion)
   hold on both bases with the **same** marked classes. At a good
   odd transposition prime \(u\) write \(L_u,M_u\) for the unramified
   and ramified lines. Let \(a_u\) be the unique nonzero class
   obtained by switching just \(u\). In the coordinates \(L_v,M_v\)
   it has localization \((A_{vu},\mathbf1_{v=u})\) at each such \(v\).
   The matrix \(A\) is symmetric with zero diagonal. Relaxing at
   finitely many vertices gives the span of their classes by base
   vanishing and separate ramification. Switching them gives the
   kernel of their principal submatrix. For primes \(1\bmod8\) the
   twisting parameter is just their product.

We may require transpositions congruent to 1 modulo
\(8\cdot3\cdot5\cdot7\) and any further fixed good primes outside
this modulus. Indeed the sign field of \(V\) is imaginary quadratic,
unramified at \(3,5,7\) and at those further primes. Its squareclass
has an odd representative by good reduction at two. If there were
no odd ramification the field would therefore be \(\mathbb Q(i)\),
impossible since 7 splits in the sign field. There is an odd
ramified prime outside the prescribed modulus. We can complete the
residues to a single progression modulo 8 and all odd bad or
specified primes with negative sign. This uses only the quadratic
character of the discriminant. In \(S_3\) negative sign suffices.

## 2. Two sides with matching first forms

Use \(G_d=G^{(d)}\) and write its forms as \(B_d,B_d^{(2)}\).
Choose distinct transpositions \(a,b\equiv1\bmod8\) outside
\(3,5,7\) with \(A_{ab}=0\), possible by the progression law.
Put \(x=a_a,\ y=a_b,\ S=\langle x,y\rangle\) and \(c=B_{ab}(x,y)\).
Fix one transposition progression as above with residue 1 modulo
\(8\cdot3\cdot5\cdot7ab\). For primes \(u\) in it missing both
\(a,b\), set \(t(u)=B_{abu}(x,y)\). The old space at \(abu\) is
\(S+\langle a_u\rangle\). For distinct such \(u,v\),
\[
 B_{abuv}(x,y)=t(u)+t(v)+c.                                      \tag{1}
\]
Indeed compare inserting \(u\) on \(G_{ab}\) and \(G_{abv}\).
By [Morgan–Smith, §8.2, (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35)
the changes are the pairings for the same diagonal and sum
sequence over \(\mathbb Q(\sqrt u)\). At split places the lift
\((x,0)\) works for both. At \(u,v\) the inputs vanish locally,
so the same coboundary lifts work. At every remaining nonsplit
place the extension is unramified quadratic and \(v\) becomes
square there, since it is an odd-place unit and already square at
two and infinity. Thus the induced local conditions agree by
[Shapiro, Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).
In the cochain formula the global data and all local lifts can be
taken identical. This proves (1).

We recall precisely the Frobenius calculation used here and below.
For common fixed inputs \(z,w\) on a marked module \(W\) with
pairing \(e_W\), compare two moving primes \(v,v_0\) in a residue
class refined so \(vv_0\) is locally square at all old places.
Fix the module, cocycles and a primitive unramified away from the
old places, with \(d\gamma=z\cup_{e_W}w\). The inputs are
locally zero at both moving primes. By the
[local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
the change of first entry is the sum of the two evaluations of
\[
 \psi_{zw}(\sigma)=\gamma(\sigma)+e_W(P,w(\sigma)),\qquad
                  (\sigma-1)P=z(\sigma).                         \tag{2}
\]
Here the old places include two, infinity and all bad primes before
inserting the moving prime. The comparison uses the coboundary
lift \(d(P,0)\) at each new prime. This is the necessary change to
[Morgan, Proposition 3.3 and (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=10),
whose fixed-vector hypothesis fails at a transposition. The linked
proof gives existence of the primitive, independence of \(P\) and
conjugacy invariance. The same proof works for a restriction of
scalars with the product polarization.

All these tests factor through finite Galois quotients. If \(h,h'\)
fix \(W\), left multiplication of Frobenius by their commutator
fixes the module and cocycle values and changes (2) by
\[
 e_W(z(h),w(h'))+e_W(z(h'),w(h)).                                 \tag{3}
\]
This follows by expanding the coboundary equation on the subgroup
acting trivially. We may prescribe evaluations of independent
\(V\)-classes on elements fixing \(V\) and any fixed abelian
extension. Indeed \(H^1(S_3,V)=0\) by the subgroup of order three,
\(V\) is simple with scalar endomorphisms, and a product of copies
of \(V\) has no trivial quotient. These give the
[full joint image](HECKE_SHA_PROGRAMMING.md#relations-and-uniformity).
For \(W=V\) choose \(h,h'\) evaluating respectively on \(x,y\)
alone with values pairing to one. This toggles \(t(v)\) at fixed
congruences and fixed adjacency row on any finite list. Thus each
type has half the primes missing \(a,b\) and the other incidences
remain independent fair bits, by
[Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3).

Take \(P,Q\) to be the sets missing \(a,b\) of types
\(\tau,\tau+c\) respectively, for either \(\tau\). They may coincide.
For \(p\in P,\ q\in Q,\ p\ne q\) with \(A_{pq}=1\), the edge block
is invertible, so the kernel at \(abpq\) is precisely \(S\).
Equation (1) gives zero first form. Write \(b_p(q)=B_{abpq}^{(2)}(x,y)\)
on these pairs.

## 3. Prescribing a row of second pairings

We give the transfer of the [four-prime comparison](HECKE_FIXED_FOUR.md#3-comparing-two-third-primes)
in detail because one must preserve local conditions on a restriction
of scalars as well as on both elliptic curves. Fix a nonempty finite
\(J\subset P\). Vary \(q\in Q\) meeting **every** member of \(J\),
excluding \(J\) itself. This is a positive-density Frobenius condition.
For distinct \(p,t\in J\) put
\[
 K=\mathbb Q(\sqrt{pt}),\qquad R=\operatorname{Res}_{K/\mathbb Q}(G_{abp})_K,
 \qquad 0\longrightarrow V\xrightarrow{\Delta}W=R[2]
                  \xrightarrow{\pi} V\longrightarrow0 ,
\]
where the maps are diagonal and sum. The two geometric coordinates
have the orthogonal sum pairing. The sum of the two origin divisors
descends, and \(W\) has no invariants by the sequence. These facts
persist on twisting \(R\) by \(q\). In particular the first forms
are alternating, also by Shapiro and elliptic alternation over \(K\).

Write \(T,T_q\) for the two-Selmer groups of \(R,R^{(q)}\).
By [Morgan–Smith, (8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35),
\(\pi T\) is the radical of the sum of the two old first forms
on the common space \(S\). It equals \(S\) since the types agree.
The kernel is the diagonal of the Selmer group for the local sums,
so in particular \(\Delta a_p,\Delta a_t\in T\).
Choose lifts \(X,Y\in T\) of \(x,y\). At \(q\) they are unramified
with zero local projection. Right exactness on Frobenius coinvariants
makes each localization the diagonal image of an unramified class on
\(V\). Add \(\Delta a_p\) if necessary to kill it, since \(A_{pq}=1\).
This works also when \(q\) is inert. There are finitely many choices
determined by old Frobenius tests.

These adjusted \(X,Y\) and \(r=\Delta(a_p+a_t)\) belong to \(T_q\).
They vanish locally at \(q\), for \(r\) by the two equal incidences.
Here is the check away from \(q\) over \(K\).

* At \(p,t\) the old twisting valuations become even, giving good
  reduction. The new twist is unramified.
* At \(2,3,5,7,a,b\) the field splits and \(q\) is locally square.
  In particular the two copies of a switched condition at 3 or 5
  agree before and after the twist. The argument allows even
  Tamagawa numbers there.
* At every other old bad prime the field splits by the common
  residue class of \(p,t\). Each copy has multiplicative reduction
  of discriminant valuation one, so even a nonsquare unit \(q\)
  preserves the condition. At infinity use positivity. Elsewhere
  good unramified conditions apply.

Let \(C\) be the first form on \(T_q\) and put \(s=\Delta a_q\).
The kernel of \(\pi\) there is
\[
 K_0=\Delta S+\langle r,s\rangle.                                 \tag{4}
\]
Indeed the local sums relax \(p,t\) and impose ramified conditions
at \(a,b,q\). In the relaxed five-vertex basis the only equation
is equality of the \(p,t\) coordinates, from the row at \(q\).
Also \(\Delta S\) pairs trivially with \(T_q\) by adjunction,
since \(\pi T_q\subseteq S\) and \(B_{abpq}=0\).

Set \(D_{pt}=(C(X,r),C(Y,r))\), \(H_{pt}=C(X,Y)\). Then
\[
             D_{pt}=0\quad\Longrightarrow\quad
                    b_p(q)+b_t(q)=H_{pt}.                        \tag{5}
\]
In fact the [sum and difference isogeny (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
gives lifts \(X',Y'\) orthogonal to \(K_0\) with
\(C(X',Y')=b_p(q)+b_t(q)\). The ratio of the two elliptic twists
has squareclass \(pt\) and both classes lift to four-Selmer on both
twists, as required. The isogeny sends a pair of such lifts to a
two-torsion Selmer class since it kills the diagonal on two-torsion.
Its adjoint composed with it is doubling, giving the equality by
[Cassels–Tate naturality](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5).
If \(D_{pt}=0\), the differences from \(X',Y'\) lie in
\(K_0\cap r^\perp\), totally isotropic by (4). Modulo \(\Delta S\)
it lies on the \(r\)-line if \(C(r,s)=1\), and otherwise the
whole kernel is isotropic. This proves (5).

### Relative bits on a star

Fix a centre in \(J\) and use only its pairs with leaves.
Refine the moving primes by residues at all fixed vertices,
the conjugacy classes of the old actions and the tests choosing
the lifts. On each
nonempty part use a reference prime in that part. Formula (2)
applies to the three entries for each pair, since \(X,Y,r\)
are fixed and locally zero at both moving primes. It also reads
the type on \(x,y\). Take a common finite normal quotient for all
these data. We spell out the two translations from the
[star argument](HECKE_FIXED_FOUR.md#4-a-random-set-of-comparisons).

* Take \(h,h'\) fixing \(V\) and every pair field, evaluating
  among \(x,y,(a_u)_{u\in J}\) only on \(x\) and \(a_t\)
  respectively, with values pairing to one, for a given leaf \(t\).
  In (3), pairing with a diagonal vector takes the sum of the
  other coordinates. Thus this toggles the first entry of \(D\)
  on exactly that spoke, preserving the type. Using \(y\) instead
  toggles the second entry. We can make every \(D\) zero.
* Now let \(h,h'\) fix the same actions and evaluate only on
  \(x,y\) respectively with values pairing to one. Take inertia
  \(g\) at the leaf \(t\) nontrivial on the ramified quadratic
  field of its spoke. It fixes \(V\) and swaps the two coordinates
  only on that spoke. For \(k=[g,h]\), any old \(W\)-cocycle \(Z\)
  satisfies \(Z(k)=(g-1)Z(h)\), hence has value
  \(\Delta(\pi Z)(h)\) on that spoke and zero elsewhere.
  All \(V\)-cocycles vanish on \(k\). Using \([k,h']\) in (3)
  therefore preserves all \(D\)'s and the type and toggles only
  that spoke's \(H\). Indeed \(X(k)=\Delta x(h)\) there and
  \(Y(k)=r(k)=0\).

These multiplications fix the old cocycle tests for choosing lifts
because the two entries of each final commutator act trivially on
each module. All abelian labels are fixed. The conditions on
localizations and pairing differences are conjugacy invariant.
Thus Chebotarev gives infinitely many primes with all spokes
successful and any assigned differences from the centre. This
also holds for a singleton by the incidence law alone. Only the
relative bits have been specified.

### Absolute bits and countable choices

For each binary word \(w\) on \(J\), infinitely many primes give
either \(w\) or its bitwise complement. This
holds in both directions since the two types merely exchange roles
and all local checks use the same progression.

If some word on a finite set \(A\subset P\) has only finitely many
witnesses in \(Q\), delete its coordinates from \(P\). For any
word on a disjoint finite set \(B\subset P\), prescribe the failed
word on \(A\) and the complement of the desired word on \(B\).
Infinitely many witnesses of the complementary orientation must
remain. Hence every word on the remainder occurs infinitely often.
If no word fails, no deletion is needed. Apply the same argument
in reverse. Finite deletions on the varying side cost only finitely
many witnesses. When \(P=Q\) one deletion suffices.

Choose \(p_1,q_1,p_2,q_2,\ldots\) successively, each larger than
all preceding primes and meeting the prescribed bits against the
previous opposite vertices. This proves the rectangular assertion
for every base in Section 1. When \(c=0\) we have \(P=Q\), so
instead choose one vertex at a time prescribing its bits against
**all** earlier vertices. This gives the graph assertion whenever
the base nonedge has zero first form.

## 4. Finding a nonedge with zero first form

**Lemma 2 (Opposite first pairings).**
For each height output \(E\) of Section 1 and any good
transposition \(a\equiv1\bmod8\) outside \(3,5,7\), consider the
transpositions \(b\equiv1\bmod 8\cdot3\cdot5\cdot7a\)
with \(A_{ab}=0\). They have positive prime density. Exactly half
in relative natural density satisfy
\[
                 B^E_{ab}(a_a,a_b)+B^F_{ab}(a_a,a_b)=1,
                 \qquad F=E^{(-7)}.                              \tag{6}
\]
The superscripts here distinguish the bases.

**Proof.** Put \(K=\mathbb Q(\sqrt{-7})\),
\(R=\operatorname{Res}_{K/\mathbb Q}(E_a)_K,\ W=R[2]\), with
\(\Delta,\pi\) as in Section 3. The two curves \(E_a,F_a\) have
identical local conditions and common Selmer line \(\langle x\rangle\),
\(x=a_a\). Both first forms vanish on that line by alternation.
Thus (8.4) and Theorem 8.4 of Morgan–Smith give
\[
 T=\operatorname{Sel}_2(R),\qquad \pi T=\langle x\rangle,\qquad
             \ker(\pi|_T)=\Delta\langle x\rangle .
\]
Fix a lift \(X\in T\) of \(x\).

Choose \(b\) as above, missing \(a\), so \(x_b=0\), where
subscripts on classes denote localization. The progression
exists by Section 1 and splits in \(K\) by quadratic reciprocity.
At \(b\) the unramified class \(X_b\) belongs to the diagonal
of \(L_b\oplus L_b\). **Its nonzero value can be forced.**
Take inertia \(g\) at 7 swapping the coordinates of \(W\) and
fixing \(V\). Take \(h\) fixing \(K,V\) with \(x(h)\) arbitrary.
Then
\[
                  X([g,h])=(g-1)X(h)=\Delta x(h).
\]
Left multiplication by \([g,h]\) preserves \(x\) on Frobenius,
the residual action and all congruences. It changes the diagonal
value by any desired element of \(V/(\sigma-1)V\) for the chosen
transposition \(\sigma\). Splitting of \(b\) makes that diagonal
injective on coinvariants. The nonzero condition is invariant under
conjugation, so there is a positive-density Frobenius set with
\(X_b\ne0\).

Let \(U=\operatorname{Sel}_2(R^{(b)})\). Its local conditions
agree with those of \(T\) away from \(b\). Over \(K\), use local
squareness at \(2,3,5,7,a\) and positivity at infinity. At each
other odd place either the field splits and the good or \(I_1\)
comparison applies, or the unit \(b\) becomes square over the
unramified quadratic extension. This also covers all old bad
primes where \(b\) cannot be prescribed square simultaneously.

Suppose \(X'\in U\) projects to \(x\). At the split prime \(b\)
its localization lies in \(M_b\oplus M_b\) with sum zero. It is
therefore \(\delta\Delta y_b\) for \(y=a_b\) and some binary
\(\delta\). Since \(y\) belongs to both new elliptic Selmer
groups, \(\Delta y\in U\). Now
\[
                       X+X'+\delta\Delta y
\]
lies in \(T\) everywhere, projects to zero, and has nonzero
localization \(X_b\) at \(b\). This contradicts the displayed
kernel since \(x_b=0\). Thus \(x\notin\pi U\). By Theorem 8.4
the sum of the two first forms on their common plane
\(\langle x,y\rangle\) has \(x\) outside its radical. This is
exactly (6). Conversely if \(X_b=0\), then \(X\in U\), so \(x\)
lies in the radical and the sum is zero. Above each fixed residual
transposition the commutator interchanges the two diagonal values
bijectively while preserving the row and residues. Counting elements
in the finite quotient and then applying Chebotarev gives the
claimed half. \(\square\)

**Completion of Theorem 1.** Choose one such pair per output \(E\).
Exactly one of \(E,F\) has zero first bit there. Keep that curve
and apply Section 3 with this same pair for both conclusions.
The choice is injective, since \(E\) is good at 7 and \(F\) is bad
there (the twisted good model has discriminant valuation six and
is minimal). Untwisting recovers the input. The short twist equation
gives \(H(F)\le7^6H(E)\). With the positive constant
\(C_{\mathcal F}\) of the height theorem the resulting count satisfies
\[
 \liminf_{X\to\infty}
 \frac{\#\{G:H(G)<X,\ G\text{ satisfies Theorem 1}\}}{X^{5/6}}
 \ \ge\ \frac{C_{\mathcal F}}{2\cdot15^5\cdot7^5}.
\]
The total count is \(O(X^{5/6})\). The optional factor \(-7\)
belongs to the choice of base curve. Each reading from that base
uses exactly four good primes. We have not proved that every
original output before this choice admits a zero base bit.
\(\square\)

## 5. Reading the graph in central values

**Corollary 3 (Using strong elliptic BSD).**
With [OpenAI, 25 December 2026, Theorem 1.1 and (1.1)](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=1)
as external input, write for \(A=G_d\)
\[
 V_G(d)=v_2\left(\frac{L(A,1)\,\#A(\mathbb Q)_{\rm tors}^2}
                        {\Omega_A\prod_\ell c_\ell(A)}\right),
 \qquad v_2(0)=+\infty .
\]
Use every finite Euler factor and integrate the absolute minimal
differential over the whole real locus. For the twists of Theorem 1,
\[
 \begin{aligned}
 B_d^{(2)}(x,y)=1 &\iff V_G(d)=4,\\
 B_d^{(2)}(x,y)=0 &\iff V_G(d)\ge6 .
 \end{aligned}
\]
The same input supplies the [central-value graph by height](HECKE_RADO_FAMILY.md#higher-weights-and-the-remaining-analytic-input)
on all transposition primes, where a unit tests the original
two-Selmer adjacency.

**Proof.** The imported statement applies to every elliptic curve over
\(\mathbb Q\). At positive rank the central value vanishes and the
two-primary Selmer group is infinite by Kummer. At rank zero the
regulator is one and finiteness of \(\operatorname{Sha}\) gives
\[
 V_G(d)=v_2(\#\operatorname{Sha}(A/\mathbb Q))
       =\operatorname{length}_{\mathbb Z_2}\operatorname{Sel}_{2^\infty}(A).
\]
Thus the length identity holds in both cases. Since \(V\) has no
rational invariants, the two-Selmer group is the subgroup killed by
two, giving the unit test and the same length input for the matching
and weighted conclusions of the linked transfer. A one in Theorem 1
gives length four. For a zero the two independent lifts to eight-Selmer
give length at least six, since their quadruples are independent.
This proves both equivalences. \(\square\)

[Andrew Sutherland's December 29 record](https://math.mit.edu/~drew/full-bsd/)
reports eight successful checks for the
[StrongBSD challenge](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/lean/ComparatorChallenges/StrongBSD.lean)
with two author patches to commit `0364b3e06d1c`. Those checks
concern the exported formal theorem. The identification with the
normalizations above and the four-prime argument are mathematical
deductions here. No local formal replay is claimed.

**Open question (Four-prime central values without general BSD).**
Can the two valuation tests on the constructed twists be proved for
a positive lower proportion of bases without a general BSD input?
The [unit test by height](HECKE_RADO_FAMILY.md#higher-weights-and-the-remaining-analytic-input)
is also open by that standard. Here one would have to distinguish
length four from survival to length at least six. No nonvanishing
is asserted for the zero bit.
