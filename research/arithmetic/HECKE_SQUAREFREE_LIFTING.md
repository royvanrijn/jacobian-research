# Testing the exponent after a squarefree raise of the 431 curves

Changing the two coefficients of a cubic can keep the residual representation
and change the four-torsion. For the two known Selmer planes we can measure
this change by one quadratic residue in a **fixed** extension of the cubic
field. At every later step we can test the obstruction at one **fixed**
old conductor prime. The extension used to construct the later test varies.

The [exponent-four](HECKE_SQUAREFREE_FOUR.md) and
[exponent-eight](HECKE_SQUAREFREE_EIGHT.md) curves supply the starting
planes. The results below give a stopping test and finite examples.
Infinitude at any prescribed exponent in this construction is open.

## A prime value and two signs

Write \(K=\mathbb Q(t)\), \(t^3-t-8=0\). Its class number is one.
Use the following data, with \(p\) reserved for the last column.

| Seed exponent | \(a_0\) | \(b_0\) | \(d_0\) | \(p\) |
|---|---:|---:|---|---:|
| 4 | 447 | 1189 | \(31\cdot211\cdot1741\) | 1741 |
| 8 | 1439 | −507 | \(-3643\cdot98299\) | 98299 |

Put \(B=b-at,\ F(a,b)=N B=b^3-a^2b-8a^3\), with subscript zero for
seed values, so \(F_0=64d_0\). Take
\[
 D=2^{10}\cdot431\,d_0^2,\qquad
 (a,b)=(a_0,b_0)+D(m,n),\qquad q=-F(a,b)/F_0
\]
with \(m,n\) integers and \(q\) a positive prime. Our curve \(A\) is
\[
 y^2+xy+y=\prod_{i=1}^3(x-\lambda_i)-(x+1)^2/4,\qquad
 \lambda_i=(a t_i^2+b t_i)/8 ,
\]
where the \(t_i\) are the conjugates of \(t\). Let \(V=A[2]\), marked
by the three roots, and identify its first cohomology with the
norm-square kernel in \(K^\times/K^{\times2}\). For the first row put
\[
 z_1=31(t^2+3t+5),\quad z_2=211(6t^2+14t+23),\quad
 z_3=1741(-4t^2+4t+13),\qquad X=z_1z_2,\quad Y=z_2z_3 .
\]
For the second row put
\[
 X=(13-6t)3643(-11t^2+9t+33),\qquad Y=X\cdot98299(15t^2+17t+45).
\]
In each case \(X,Y\) give a basis of the seed Selmer plane \(W\) by
the odd and dyadic matrices in the seed proofs. In particular at \(p\)
the first class is zero and the second generates the local Kummer line.
Indeed \(p\) is split multiplicative with discriminant valuation two,
and the valuation on the quadratic factor detects that line.

There is just one preliminary norm to solve per seed. The exact polynomials
\(U,V_0\) are the two corresponding rows of CERT in the
[checker](hecke-slice-profiles/replay/check_squarefree_lifting.py).
They satisfy
\[
 U^2-XV_0^2=Y,\qquad \beta=U+V_0\sqrt X .
\]
The denominators are supported at primes of \(2d_0\). Both real values
of \(\beta\) are positive since \(U>0\) there and \(Y\) has square norm.
Write \(r=b/a\bmod q\), and define bits \(\sigma,d\) by
\[
 \sigma=\mathbf1_{-a(3r^2-1)/8\ \mathrm{square}\bmod q},\qquad
 (-1)^d=\left(\frac{U(r)+V_0(r)\sqrt{X(r)}}q\right).
 \tag{1}
\]
The square root in the second test exists, and either choice works.

**Theorem (First lifting bit at a binary cubic prime).**
Infinitely many distinct primes \(q\) occur. The curves are semistable of
conductor \(431|d_0|q\) with the fixed irreducible 431 two-torsion. We have
\[
 W\subseteq\operatorname{Sel}_2(A),\qquad
 \dim\operatorname{Sel}_2(A)=2+\sigma,\qquad
 B_1^A(X,Y)=d ,
\]
where \(B_1\) is the binary Cassels–Tate pairing on two-Selmer.
If \(\sigma=0\), the bit \(d=1\) gives rank zero and exactly
\((\mathbb Z/2)^2\) in the two-primary Tate–Shafarevich group.
For \(\sigma=d=0\) the entire plane lifts to four-Selmer.

**Proof.** Write \(S_0\) for the finite places dividing \(862d_0\).
Use the [squarefree transport argument](HECKE_SQUAREFREE_EIGHT.md#infinitely-many-raises-preserving-the-old-selmer-space).
In particular the translated polynomial has constant coefficient \(-1\)
and is a primitive affine translate and rescaling of an irreducible binary
cubic. [Heath-Brown and Moroz, Theorem 1](https://ora.ox.ac.uk/objects/uuid%3Af9bbed32-c170-427e-b683-8fd72a426827/files/m98f5c889f0f41496bdbd5f3cfca2b711)
gives the prime values. Here \(q\equiv-1\bmod 8\cdot431|d_0|\).
The coefficients stay integral since the product has denominators
dividing 512 before cancellation and \(2^{10}\mid D\). The odd old
reductions are unchanged. The discriminant is \(-431(d_0 q)^2\).
The unique linear root at \(q\) is \(r\), since \(q\nmid a\) and
\((-431/q)=-1\). The double abscissa minus the simple one is
\(-a(3r^2-1)/8\). Thus \(\sigma=1\) is precisely split reduction.
Equivalently test \(-D(mb_0-a_0n)/(8F_0)\), since
\((3r^2-1)(b_0-a_0r)/F_0\) is square by the transport proof.

Put \(\xi=B/B_0\). Its ideal is the linear prime \(\mathfrak q\)
over \(q\). At the old odd places \(\xi\) is one modulo the maximal
ideal since \(B_0\) has valuation at most one there. At two the three
valuations of \(B_0\) are \(0,1,5\) in some order, so \(\xi\equiv1\bmod32\).
These precisions suffice for the local matching proved below. Thus the
two-descent argument of transport applies with this specific \(D\).
In particular \(X,Y\) are locally trivial at \(q\). Indeed Hilbert
reciprocity against \(\xi\) gives squareness at \(\mathfrak q\), then
the norm gives squareness at the quadratic place. This also proves
choice independence in (1), since the two possible residues multiply
to \(Y(r)\).

### The change in four-torsion

We use the cochain definition of [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11).
Compare [Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
for quadratic twists. In this calculation the change of action has
three permuted entries and need not be scalar.

Write \(P_i=(\lambda_i,0)\) after completing the square and identify
\(v\in V\) with the even-sum triple \(v_i=e_2(P_i,v)\) in additive
notation. The Weil pairing is the dot product on this plane. Set
\(P=\mathbb F_2^3=\operatorname{Ind}_K^{\mathbb Q}\mathbb F_2\)
with its permutation action. For \(h\in P\) let
\[
               Z(h)v=\sum_i h_i v_i P_i .
\]
Then \(\langle Z(h)v,w\rangle=\sum_i h_i v_i w_i\).
Let \(\Xi\) be the permutation cocycle of the three square roots of
\(\xi\). Identify the old and new four-torsion as abstract groups
lifting the marking of \(V\). We can choose this identification so that
\[
             \rho_A(g)\rho_{\rm old}(g)^{-1}=1+2Z(\Xi(g)).
 \tag{2}
\]
Here \(2Z\) means reduction to \(V\), application of \(Z\), then
inclusion into four-torsion.

Indeed \(\lambda_i-\lambda_j=(t_i-t_j)(b-at_k)/8\).
Pass from old square roots \(s_{ij}\) of differences to the new ones
by multiplying by \(\sqrt{\xi_k}\), keeping
\(s_{ji}=\sqrt{-1}s_{ij}\) for a fixed orientation. Match the halves
\[
  (\lambda_i+s_{ij}s_{ik},-s_{ij}s_{ik}(s_{ij}+s_{ik}))
\]
of \(P_i\). Changing the sign of \(s_{ij}\) adds \(P_k\) to this
half by the chord law and does the same for \(P_j\). The chosen
half of \(P_k\) stays fixed. To justify simultaneous matching, two
halves above distinct points are a basis. All relations among the
displayed halves, including choices of signs and orderings, are
constant on the family of ordered square roots over \(\mathbb Q(i)\).
After translation its base is the irreducible quadric
\(s_{13}^2=s_{12}^2+s_{23}^2\) with the three zero divisors removed.
Equality of sections of the finite étale four-torsion is open and
closed there. Thus the same reordering rules hold on both sides,
also when \(g\) changes the sign of \(i=\sqrt{-1}\). The residual
sign changes are exactly those in (2).

### Matching the local conditions

At \(v\in S_0\) instead use the square roots of the ratios close to one.
They give an equivariant matching differing from the global one by
\(1+2Z(\theta_v)\) for some \(\theta_v\in P\) with
\(d\theta_v=\Xi|_v\). This matching carries the local four-Kummer
subgroup to its counterpart.

* At two the point with abscissa of valuation \(-2\) is the unique
  formal nonzero two-torsion point. The other two abscissae are
  integral. In its half formula the two possible abscissae are
  \(\lambda_i(1\pm u)\). The two integral abscissae have the same reduction, since the special
  fibre is ordinary and has just one nonzero geometric two-torsion point.
  Thus \(u^2=(1-\lambda_j/\lambda_i)(1-\lambda_k/\lambda_i)\equiv1\bmod8\).
  One abscissa has valuation \(-1\), the other is integral. Matching
  preserves which is which since the two root ratios are one modulo 16
  and the change in \(\lambda_i\) is divisible by 128. This identifies
  the connected subgroups. The isomorphism extends over the integers
  by the [ordinary torsor argument](HECKE_JOINT_PRIMARY.md#one-digit-for-the-kummer-conditions)
  (étale quotients and Cartier duals extend, then extend over the
  quotient sections by properness of the isomorphism torsors).
  Use [Česnavičius, Proposition 2.5(d)](https://arxiv.org/pdf/1301.4724v4)
  for multiplication by four.
* At an old odd bad prime the simple root gives the nontrivial
  two-torsion in the smooth torus. Its halves with smooth reduction
  are matched, since the residues of their coordinates are unchanged.
  These generate the toric four-torsion. In the split case the Kummer
  subgroup is the image of the cohomology of this toric subgroup by
  Tate uniformisation. In the nonsplit case here the prime is 431 with
  discriminant valuation one. The component group is trivial and the
  formal group is uniquely four-divisible. Thus the Kummer subgroup is
  the image of **unramified** toric cohomology. Indeed reduction gives
  the finite-field torus Kummer map, surjective by Lang's theorem,
  and smooth halves and quarters lift over the unramified extension.

Passing by multiplication by two gives the two-Kummer matching as well.

### The global primitive and its one local term

Let \(x,y\) be \(V\)-cocycles representing \(X,Y\). There is a
\(P\)-valued one-cochain \(\Gamma\) satisfying
\[
                  d\Gamma_i=(x\smile y)_i
\]
where this product is componentwise in the permutation algebra.
On the distinguished stabiliser its primitive is obtained from
\(\sqrt\beta\). Explicitly, on \(G_K\) write
\(g\sqrt\beta=(-1)^{\gamma(g)}(\sqrt\beta)^{(-1)^{x(g)}}(\sqrt Y)^{x(g)}\),
using the distinguished coordinates. Composition gives
\(d\gamma=y\smile x\), so use \(\gamma(g)+x(g)y(g)\).
Transport this cochain to the three cosets by Shapiro. Concretely, for
representatives \(s_i\) carrying the chosen root to \(i\), evaluate on
\(s_i^{-1}g s_{g^{-1}i}\), with identity representative at the chosen root.
This respects componentwise cup products. The resulting representatives
of the two characters differ from the desired cocycles by coboundaries.
Replacing \(x\) by \(x+da\) adds \(a\smile y\) to the primitive, and
then replacing \(y\) by \(y+db\) adds \((x+da)\smile b\).
These changes vanish on a fixed coordinate where both characters vanish.
The cochains are unramified outside \(S_0\) since \(X,Y,\beta\) are
units there and the residual splitting field is unramified there.

The seed pairing vanishes because its entire plane lifts. Take an old
four-Selmer lift of \(x\) with reduction exactly \(x\), and use the same
cochain \(f\) on the new curve. By (2) its differential is
\(Z(\Xi)\smile x\). Therefore
\[
         df\smile_{e_2} y=d\epsilon,\qquad
         \epsilon=\sum_i(\Xi\smile\Gamma)_i .
\]
In the local formula sum the invariants of
\((f-f_v)\smile_{e_2}y-\epsilon\) for local Kummer lifts \(f_v\) of
the same cocycle. At old places use the matched lift. The resulting
term is \(d\sum_i(\theta_v\smile\Gamma)_i\), hence contributes zero.
At good odd places other than \(q\), use unramified lifts. Unramified
degree-two cohomology vanishes.

At \(q\) and infinity write \(x=dR\) locally, and take \(f_v=d\widetilde R\)
for a lift of \(R\). The old difference from the old coboundary is a
\(V\)-cocycle and pairs trivially with the locally trivial \(y\).
The change of coboundary in (2) leaves the local term
\[
              \sum_i\big(\Xi\smile(\Gamma+R\smile y)\big)_i .
\]
The second factor is now a cocycle. Under local Shapiro and
corestriction the invariant is the sum over the places of \(K\).
The complex place contributes zero, and the real coordinate contributes
zero by positivity of both values of \(\beta\). At the quadratic place
over \(q\) both characters are unramified. At \(\mathfrak q\) the
characters of \(X,Y\) are zero, so the second factor reads precisely
the sign on \(\sqrt\beta\). The first has odd valuation, and the
invariant is (1). This proves the formula. When the plane is all of
two-Selmer, a nonzero alternating form on it is perfect. The radical
is the image of four-Selmer, giving both assertions by Kummer theory.

## One old prime at all heights

Suppose now that \(\sigma=0\). Put
\(F_j=2^{j-1}\operatorname{Sel}_{2^j}(A)\subset W\).
The following test works without knowing the rank or assuming
finiteness of the Tate–Shafarevich group. Use the split Tate sequence
at the old prime \(p\) in the table, with projection
\(\pi_l:A[2^l]\to\mathbb Z/2^l\).

**Theorem (Single-place stopping rule).**
Start at \(c_1=X\). While \(F_j=W\), choose any lift \(c_j\)
of \(X\) in \(2^j\)-Selmer. There is a global cohomology class \(C\)
in \(H^1(\mathbb Q,A[2^{j+1}])\) mapping to \(c_j\) and satisfying
the Kummer conditions everywhere except possibly \(p\). There are
exactly four such classes for fixed \(c_j\). The character
\(\pi_{j+1} C_p\) is unramified with values in \(2^j\mathbb Z/2^{j+1}\).
Define
\[
 b_j=2^{-j}(\pi_{j+1} C_p)(\operatorname{Frob}_p)\in\mathbb F_2 .
 \tag{3}
\]
It is independent of every lift. If zero, take \(c_{j+1}=C\) and
continue. The first nonzero bit at step \(h\) is equivalent to
\[
 \operatorname{rank}A(\mathbb Q)=0,\qquad
 \Sha(A/\mathbb Q)[2^\infty]=(\mathbb Z/2^h)^2 .
 \tag{4}
\]
In particular \(b_1=d\). For exponent four test \(d=0,b_2=1\).
For exponent eight test \(d=b_2=0,b_3=1\).

**Proof.** Use the exact sequence
\(0\to V\to A[2^{j+1}]\xrightarrow{2} A[2^j]\to0\)
with ordinary Kummer conditions. The sequence of local conditions
is exact by the point Kummer sequences. The induced pairing of
\(c_j\) against \(W\) is the Cassels–Tate pairing on their images
in \(\Sha\) by [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
It vanishes against \(X\), whose image is \(2^{j-1}\) times that
of \(c_j\), by alternation.

At \(p\) enlarge the middle local condition to the preimage of the
lower Kummer condition and the kernel condition to all of
\(H^1(\mathbb Q_p,V)\). The right dual Selmer group now consists
of the elements of \(W\) locally zero at \(p\), exactly the span of
\(X\). Functoriality in the inclusion of local conditions restricts the
pairing to this line. Its vanishing gives the required global lift
by the left-kernel assertion of the same theorem. The difference
space is the relaxed two-Selmer group since there are no rational
points of order two. Relaxing at \(p\) adds nothing. Indeed by
reciprocity a relaxed class pairs trivially at \(p\) with \(Y\),
and this local condition is its own annihilator by Tate duality.
Thus the difference space has order four.

The kernel of the local projection on cohomology is exactly the
Kummer subgroup by split uniformisation and the Kummer map for
\(\mathbb G_m\). Subtract a genuine local Kummer lift of \(c_j\).
The difference comes from \(H^1(\mathbb Q_p,V)\), so its projection
is a binary character times \(2^j\). In the residual Tate sequence
the extension class is a nonsquare unit modulo squares. Indeed the
Tate period has valuation two and the residual Frobenius is a
transvection. The projected character cups trivially with this unit
by the connecting sequence. Hence it is unramified. Its value in
(3) vanishes exactly for the Kummer line and so is the unique
nontrivial linear functional on the quotient by that line. This is
also the local pairing with \(Y\).

In the global Cassels–Tate formula take \(C\) itself as cochain lift
with zero differential. Every term away from \(p\) vanishes and
the term at \(p\) is exactly (3). For any other \(c_j\) the difference
in \(\Sha\) is killed by \(2^{j-1}\) and \(Y\) is divisible there by
\(2^{j-1}\) since \(F_j=W\). Thus the answer is unchanged. The resulting
form on \(F_j=W\) is alternating, and its radical is \(F_{j+1}\)
by the left-kernel assertion. Therefore a zero gives the whole plane
and a one gives zero.

For clarity, the Kummer sequence identifies \(\dim F_j\) with the
rank plus the binary dimension of \(2^{j-1}\Sha[2^j]\).
A zero space at \(h+1\) excludes both positive rank and any elements
of order \(2^{h+1}\). The plane at \(h\) then forces exactly two
cyclic factors of order \(2^h\), since the entire group has binary
rank two. The converse follows by the same count. See also
[Milne, Arithmetic Duality Theorems, I §6](sources/milne-arithmetic-duality-2006.pdf)
for the divisible radical. With the additional finiteness input,
[indefinite survival is equivalent to rank two](HECKE_BSD.md#a-decision-procedure-for-the-squarefree-lifting-test).
Searching simultaneously for independent rational images modulo two
gives a terminating test for each curve.

### Constructing a relaxed lift

Here is a finite procedure for (3). Its bounds concern the number
of equations and say nothing about the heights of their solutions.

1. Choose a set-theoretic lift of a cocycle for \(c_j\). Its
   differential is a two-cocycle in \(V\), locally exact everywhere
   by the local Kummer lifts. Include \(V\) in \(P\), apply Shapiro
   and project to the distinguished coordinate over \(K\). The class
   is zero by the injection of the Brauer group of \(K\) into the
   sum of its local groups. This suffices since the even-sum
   projection \(P\to V\) splits the inclusion. We use
   [Milne, Class Field Theory](sources/milne-cft403.pdf), II §§1–2,
   VII Theorem 7.1 and VIII §4.
2. More explicitly take \(L/K\) cut out by the action on
   \(A[2^{j+1}]\) and the cocycle \(c_j\), using the affine action.
   This is a two-group extension of degree at most \(2^{1+4j+2j}\).
   The residual stabiliser has order two, the matrix kernel has
   order \(2^{4j}\), and translations have order at most \(2^{2j}\).
   The projected differential \(\alpha\) factors through this group
   for a lift chosen as a function of the cocycle value. As an
   \(L^\times\)-cocycle it is trivial in cohomology by the relative
   Brauer injection. Solve \(db=\alpha\) in \(L^\times\) by at most
   \(6j+1\) quadratic norm equations with Hilbert 90. Indeed split the
   extension defined by this factor set first on an index-two normal
   subgroup \(H\), recursively. Conjugation of the splitting by a
   lift of the other coset differs from the prescribed conjugation
   by a one-cocycle of \(H\) in \(L^\times\). Adjust the lift by
   Hilbert 90. Its square divided by the chosen lift of the squared
   coset representative is then fixed by \(H\) and by that representative.
   To make it one solve a norm equation from \(L^H\) to the base.
   Solvability follows from the existence of a splitting of the whole
   group, whose restriction can be conjugated to the chosen splitting
   by the same Hilbert 90 argument.
3. Now \(b^2\) is a one-cocycle. Write it as \(da\) by Hilbert 90,
   inflate and divide \(b\) by \(d\sqrt a\). This gives a binary
   primitive. Transport it back by Shapiro, correcting the difference
   from the original differential. This last correction is a finite
   binary system since Shapiro already applies to the finite quotient
   on which the original data factor (use a normal closure containing
   the residual field). Project to \(V\) and subtract the primitive
   from the lifted cochain.
4. Remove any extra ramification outside \(S=S_0\cup\{q\}\).
   At a good odd place the inertia restriction lies in \(V\), is
   tame and is Frobenius invariant. Its permutation coordinates give
   one parity per prime of \(K\) there. Prescribe these valuations
   with no others by principality and project the square class \(z\)
   to \(zN z\). This projection preserves the requested even-sum
   tuple. Only finitely many places of the constructed extension are
   involved.
5. The remaining corrections are the norm-square \(S\)-units modulo
   squares of \(K\). Their dimension is
   \(1+\sum_{v\in S}(\#\{w\mid v\}-1)\) by class number one,
   the unit theorem and surjectivity of norm on rational square
   classes. It is eight for the first row and seven for the second.
   Compare at each place other than \(p\) with any local Kummer lift.
   The difference is represented by a residual class modulo the local
   Kummer line or subspace. The ambiguity from the local connecting
   homomorphism on rational torsion lies in that same subspace.
   Thus the correction system has rank six or five, respectively,
   at **every** height, since the solution set is a translate of
   \(W\). Local Kummer lifts can for example be found by listing
   points modulo a sufficiently deep formal subgroup and comparing
   division cocycles. The formal logarithm puts a sufficiently deep
   subgroup inside \(2^{j+1}A(\mathbb Q_v)\).

The field \(L\) in step 2 need not be common to different \(q\).
The construction proves existence and the size of the residual
linear problem. The numerical replay below implements (1) and checks the fixed
residues at 431 in (5).

### Testing failure before solving the correction system

There is a shortcut if only a yes or no answer is needed. Take **any**
global lift \(C'\) after step 4, unramified outside \(S\). Change the
second basis vector to \(Y'=XY\) in the first row and retain \(Y'=Y\)
in the second. Alternation preserves the answer. Let
\[
  T=\{31,1741\}\quad\text{or}\quad T=\{3643,98299\},
\]
respectively. At 2 take a local point representing \(c_{j,2}\) and
its Kummer class one level higher. Subtract this local lift from
\(C'_2\), pull the difference back to \(H^1(\mathbb Q_2,V)\), and let
\(l_2\) be its local pairing with \(Y'\). Different choices give the
same bit by isotropy. Then
\[
 b_j=l_2+\sum_{v\in T}2^{-j}(\pi_{j+1} C'_v)(\operatorname{Frob}_v)
 \quad\text{in }\mathbb F_2 .
 \tag{5}
\]
Here each projection uses the split Tate sequence at the indicated
place. In particular there is no local calculation at the moving
prime after the global lift has been made unramified away from \(S\).

Indeed \(Y'\) vanishes at \(q\) and at infinity. At 431 both components
are square units. For the first row remove the square \(z_2^2\)
from \(XY\). The two residues, up to ordering, are \(38,221\) in the
first row and \(164,246\) in the second, all squares modulo 431.
At the remaining old odd primes the valuation bit detects \(Y'\),
so its nonzero localisations are exactly those in \(T\). The proof of
(3) computes their contributions without imposing any other local
conditions on the lift. The terms at good places vanish by unramifiedness.
This proves (5) by the same cochain formula. A one certifies the exact
exponent immediately. A zero still requires finding a Selmer lift to
start the next stage.

## Where the distribution problem starts

**Theorem (The ambient ray class and the binary restriction).**
In either row let \(H=K(\sqrt X,\sqrt Y,\sqrt\beta)\). Among prime ideals
of \(K\) in the narrow ray class of \((\xi)\) modulo
\(8\cdot431|d_0|\) and the real place, the central sign in (1) takes
each value with relative natural density \(1/2\). This remains true
in each compatible refinement by a fixed finite abelian extension
of \(K\). The binary prime values require a further restriction.

**Proof.** The two independent square classes give a biquadratic
extension. If \(\beta\) were square there, then either \(\beta\) or
\(\beta/Y\) would be square in \(K(\sqrt X)\). Their norms are \(Y\)
and \(1/Y\), impossible. The involution changing \(\sqrt X\) lifts
by sending \(\sqrt\beta\) to \(\sqrt Y/\sqrt\beta\), fixing \(\sqrt Y\).
The involution changing \(\sqrt Y\) lifts fixing the other two roots.
Their commutator changes only the sign of \(\sqrt\beta\).
Thus the group is dihedral of order eight and its commutator subgroup
is its centre. Outside \(S_0\) the extension is unramified by the unit
and norm conditions.

The class in question is fixed since \(\xi\) is negative at the real
embedding and one modulo the finite modulus. Its primes split in the
biquadratic field by reciprocity against \(X,Y\), exactly as for
\(\mathfrak q\). In the compositum with the ray field and any further
finite abelian field over \(K\), the nontrivial commutator still acts
trivially on the entire abelian part. Each compatible Frobenius value
therefore has exactly two lifts, both central, of equal density by
Chebotarev. Restriction to degree-one primes does not affect the
answer by the prime ideal theorem. At the linear prime of a binary
value, Frobenius on \(\sqrt\beta\) is exactly (1).

The further restriction is that a generator \(\xi\) must give
\(B_0\xi=b-at\) with **zero quadratic coefficient** and the specified
congruences. Neither the ray calculation nor the prime-values theorem
supplies equidistribution on this set. Moreover \(\sigma\) contains
the moving numerator \(mb_0-a_0n\). Even a marginal distribution
for \(d\) alone would not give the needed joint distribution.

### Conditional reduction with three additional conductor primes

Use just the exponent-eight seed. For a fixed \(h\) it suffices to
produce infinitely many distinct prime values with
\[
        \sigma=0,\qquad b_1=\cdots=b_{h-1}=0,\qquad b_h=1.
\]
Then (4) holds at each of those levels with exactly three primes
besides 431, independently of \(h\). Equivalently a positive lower
proportion of nonsplit values, followed at each fixed stage by
positive lower conditional proportions for both outcomes among
survivors, would suffice by multiplication of finitely many bounds
(count distinct primes with one chosen representation each).
There is no independence assumption in the stopping test. The
positive proportions, even infinitude with the two prescribed bits
for \(h=1\), are not proved here.

## Finite checks

The entries are \((m,n)\). Each row exhibits all four combinations
of the split bit and the first pairing on the old plane.

| Seed | \((0,0)\) | \((0,1)\) | \((1,0)\) | \((1,1)\) |
|---|---|---|---|---|
| 4 | \((8,-5)\) | \((13,2)\) | \((1,-4)\) | \((9,9)\) |
| 8 | \((-9,-16)\) | \((-15,-16)\) | \((-5,-3)\) | \((-5,-7)\) |

In the second data column the two curves have rank zero and exact
binary group by the first theorem. In the first data column both
classes lift, with higher order and rank undecided by this computation.
In the split columns only the restriction to \(W\) is tested.

For a fixed finite population use every pair with \(|m|,|n|\le100\).
The positive prime values are all distinct, including across rows.
The same tests give the following counts.

| Seed | \((0,0)\) | \((0,1)\) | \((1,0)\) | \((1,1)\) | Total |
|---|---:|---:|---:|---:|---:|
| 4 | 162 | 153 | 168 | 154 | 637 |
| 8 | 140 | 140 | 129 | 136 | 545 |

Thus 293 curves have certified rank zero and exact group
\((\mathbb Z/2)^2\) by (1). Another 302 have \(F_2=W\) and are
candidates for (3) at \(j=2\). The counts are finite and do not
establish an asymptotic law.

Run from the repository root with Python 3 and PARI/GP, plus Sage
for the original eight-cover certificate.

~~~sh
r=research/arithmetic/hecke-slice-profiles/replay
python3 "$r/check_squarefree_four.py"
sage -python "$r/check_squarefree_eight.py"
python3 "$r/check_squarefree_lifting.py" --descent --box
~~~

The last command checks the fixed norms, certifies primality, constructs
the eight displayed integral equations and checks their conductors,
residual markings, signs and symbols. For the box it tests primality
and computes (1) directly, without constructing the curves. The optional PARI two-descent comparison on the four
nonsplit examples returns first three entries \([0,2,0]\) for both
zero bits \(d\) and \([0,0,2]\) for both ones. No BSD or analytic rank
prediction is used.
