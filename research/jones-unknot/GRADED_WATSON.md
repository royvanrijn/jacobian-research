# Graded splitting and the Alexander polynomial of a branch component

Use the [preferred quotient and endpoint hypotheses](WATSON_ENDPOINTS.md).
Write \(K_1,K_2\) for the component knots of the straight closure and
\(\rho_i=\dim\widetilde{\mathrm{Kh}}(K_i;\mathbb F_2)\). All complexes
here are over \(\mathbb F_2\) or \(\mathbb F_2[G]\). Degree conventions are
\(u\) homological, \(q\) quantum, \(j=q/2\), and \(\ell=u-q\).

The split limit retains the first differential of the reduced
Bar–Natan deformation. At every Watson rank, if one component is
unknotted and the other's reduced rank is seven or nine, then
the latter needs at least one Bar–Natan pair \(G^r\) with \(r\ge2\).
This strengthens the [inequality for order-one pairs](#the-first-differential).

We apply these tests to the full complexes
\[
           Y_n=A\oplus qF_n\oplus qh F_n,\qquad n\ge2
\]
from the [formal construction](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization).
For such a realization one component would be unknotted and the other
would have reduced rank seven or nine by the
[component test](GEOMETRIC_SPLITTING.md#testing-the-longer-formal-models).
We prove that **the latter component must have Alexander polynomial 1**.
This contradicts the [knot Floer lower bound](LOW_RANK_FLOER.md#trivial-alexander-polynomial),
so **none of these complexes is realized**. The argument requires
the full complex. Its stable rank or stable dimension polynomial alone
does not give the needed maps.

## Splitting with the variable retained

Use the [curved differential](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential)
on a minimal Bar–Natan tangle complex \(Y\). Apply the additive functor
that keeps the straight vertex, discards the cap vertex, kills \(s\)
and evaluates \(D_\bullet=G\). This respects the quiver relations.
The curvature \(D_\circ\) vanishes. The result on the straight generator
space \(B_\bullet\) is a complex with differential
\[
               d_{\mathrm{sp}}=C+GV+G^2V^{(2)}+\cdots,             \tag{1}
\]
using the constant and single-loop matrices of the
[split limit](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction).
It has total degree \(+1\) in \(\ell\), where \(G\) has degree 2.
In particular \(V\) decreases generator \(\ell\) by one.

**Claim.** Equation (1) is homotopy equivalent, with this total
grading, to the tensor product over \(\mathbb F_2[G]\) of the two
reduced Bar–Natan knot complexes.

For this step it matters that the homotopy equivalences in
[Gujral and Levine, Theorem 4.1 and §6.1](https://arxiv.org/pdf/2009.03406)
are **undotted**. Their undotted category uses the sphere, torus and
four-tube relations (§2.3, Definition 2.15, Figure 2). All three hold
with \(G\) retained in the marked dotted category of
[KWZ, §2 and §6](https://arxiv.org/pdf/2602.23442).
An undotted sphere is zero. Neck cutting a tube between disks \(i,j\)
gives the two dot terms \(X_i+X_j\) and \(G\) times the untubed
surface. On a torus this gives two dotted spheres and a multiple of
an undotted sphere. In the four-tube relation both sides contain all
four dot terms and two copies of the \(G\) term. Thus we can apply
the undotted identities before imposing the marked relations and
the functor defining (1). In characteristic two with weights 0 and 1,
the reverse term at a mixed crossing has coefficient one, as in the
curved differential. The crossing change is the identity on the
corresponding resolutions after interchanging their indices
(Gujral and Levine, Lemma 6.2 and Remark 6.4). The shifts of two
in their grading \(q-u\) cancel by Remark 6.3, since changing
mixed crossings to separate the strands takes linking number zero
to zero. Reidemeister equivalences have degree zero.

After separation the strands lie in disjoint balls, each giving
a long knot, with no reverse terms. Delooping their circles and
evaluating the straight vertex amounts to tensoring the two
long-knot complexes with the dot on the marked open segment set
to zero and that on the other open segment set to \(G\).
Indeed the latter dot is \(D_\bullet\) at the straight vertex
(see the endpoint dot calculation in the proof of KWZ
Proposition 3.24). Equivalently, close the two segments separately
and evaluate each basepoint variable at its indicated root.
On the second complex the change \(X\mapsto X+G\) on every circle
exchanges the two roots in
\(\mathbb F_2[G,X]/(X^2=GX)\). It preserves multiplication, the
unit and the counit \(\epsilon(1)=0,\epsilon(X)=1\), hence also
comultiplication. This identifies the second factor with the usual
reduction. The grading is normalized by giving each reduced
crossingless strand degree zero. The cube shifts add on disjoint
diagrams. The homotopy equivalences used in
[minimizing the curved complex](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential)
descend under the same functor. This proves the claim.

## The first differential

In the reduced Bar–Natan normal form of a knot there is one free
generator and pairs with differential \(G^r\), \(r\ge1\), by
[KWZ, *Immersed curves in Khovanov homology*, Propositions 3.6 and 3.8](https://arxiv.org/pdf/1910.14584).
On reducing modulo \(G\) a pair gives two classes with
\[
                  (\Delta u,\Delta j)=(1,r),\qquad
                  \Delta\ell=1-2r .                               \tag{2}
\]
Call a pair with \(r=1\) an order-one pair. Let \(b_i\) count these
pairs for \(K_i\). Put \(c=\operatorname{rank} C\) and
\(v=\operatorname{rank} V_0\), where \(V_0\) denotes the single-loop
part of the **ordinary** differential on the straight vertex.

For an arbitrary preferred quotient under the endpoint hypotheses,
\[
   (\rho_1-2b_1)(\rho_2-2b_2)
     \ \le\ \rho_1\rho_2-2\max(0,v-2c).                           \tag{3}
\]
Indeed \(CV+VC=0\) by (1). On \(H(B_\bullet,C)\) the map \(V_*\)
induced by \(V\) is the first differential for the \(G\)-adic
filtration. To compute it, lift a cycle modulo \(G\), take its
differential modulo \(G^2\), divide by \(G\), then take the class
modulo \(G\). Equation (1) shows directly that changes of lift add
a boundary, that \(V_*^2=0\), and that chain homotopy equivalences
over \(\mathbb F_2[G]\) identify these maps. On the tensor product
this differential is the sum of the two order-one differentials,
each acting on its own factor. By the field Künneth formula
\[
   (\rho_1-2b_1)(\rho_2-2b_2)
      =\dim H(H(B_\bullet,C),V_*)=\rho_1\rho_2-2\operatorname{rank} V_*.
\]
Every correction to \(V_0\) in \(V\) raises \(u\) by less than one.
Consequently \(\operatorname{rank} V\ge v\), even separately on
each source \(\ell\), by taking the highest \(u\) in any putative
relation among images with independent leading terms. Restricting
to \(\ker C\) and projecting modulo \(\operatorname{im} C\) each
cost at most \(c\) in rank. This proves (3).

## Graded pairs for the formal models

Let \(K\) be the component of rank \(\rho\in\{7,9\}\). The other
component contributes just a free generator in degree zero.
Use the [nine straight generators and scalar arrows](GEOMETRIC_SPLITTING.md#testing-the-longer-formal-models)
of \(Y_n\). The normalization has \(A\) in \((u,q)=(0,0)\), since
meridional pairing kills both \(F_n\) summands and gives the graded
unknot, just as for \(A\) alone. For \(a,b\in\{0,1\}\),
\[
 \ell(L_{ab})=n-1+a-b,\qquad \ell(R_{ab})=-n+a-b .
\]
The ordinary \(V_0\) takes each top \(b=0\) to the corresponding
bottom \(b=1\).

* If \(\rho=9\), then \(C=0\). The four arrows of \(V_0\) force
  \(\operatorname{rank} V_*=4\) by (3). All four pairs are of
  order one. Their source \(\ell\) values are
  \(n-1,n,-n,1-n\), since the rank lower bounds on each source
  degree already account for the whole rank. The free class has
  \(\ell=0\), hence \(u=j=0\) by KWZ Proposition 3.8.
* If \(\rho=7\), then \(c=1\). For \(n=3\) the only arrow is
  \(A\to L_{01}\). The leading terms on \(L_{10},R_{00},R_{10}\)
  survive in \(H(B_\bullet,C)\) with independent images
  \(L_{11},R_{01},R_{11}\). In fact their source degrees
  \(3,-3,-2\) are distinct, and the indicated coefficients cannot
  change under lower-\(u\) corrections or projection off the boundary.
  Thus all three pairs are of order one.
* The remaining rank-seven case has \(n=2\) and
  \(C(R_{10})=\alpha A+\beta L_{01}\ne0\), with \(C\) zero
  elsewhere. As above, \(L_{10},R_{00}\) give two independent
  images through \(L_{11},R_{01}\). Their source degrees are
  \(2,-2\). If the rank of \(V_*\) is two, removing these two
  order-one pairs leaves degrees \(1,0,-2\). Indeed \(C\)
  removes one class in each of \(-1,0\), then the pairs remove
  \(2,1,-2,-3\). By (2) the remaining pair must have \(r=2\)
  and run from \(1\) to \(-2\). In particular at most one pair
  has higher order, and its two \(j\) parities agree.

## Transport of parity to knot Floer homology

We now allow **any** realization with one component unknotted and
the other component \(K\) of rank \(\rho\in\{7,9\}\), under the
following pair condition on \(K\). All its pairs are of order one,
except that for \(\rho=7\) we allow one of order two. The preceding
calculation verifies this condition for every \(Y_n\) under consideration.

For \(\widetilde{\mathrm{Kh}}(K)\) use \(\delta=j-u\).
By [Nahm, *Spectral sequences in unoriented link Floer homology*,
v1, Theorems 1.1–1.2, Corollary 11.17 and Remark 11.18](https://arxiv.org/pdf/2505.01914v1#page=52),
there is a spectral sequence over \(\mathbb F_2\) from this space to
\[
           H=\widehat{HFK}(\overline K;\mathbb F_2)
\]
for the mirror knot. The relative \(\delta\) grading descends to
\(d=M-A\), and relative \(j\bmod2\) descends to \(A\bmod2\), with
\(M,A\) now Maslov and Alexander degrees. On page \(k\ge2\) the
differential has \((\Delta j,\Delta u)=(k-1,k)\) and vanishes for
even \(k\). Thus a cancellation removes two entries at **adjacent**
\(\delta\) and the **same** \(j\) parity. An order-one Bar–Natan
pair contributes both parities at a single \(\delta\).

Assume \(\Delta_K\ne1\). The mirror has the same normalized
Alexander polynomial. We use the
[Alexander table](WATSON_ENDPOINTS.md#alexander-polynomials-at-small-rank)
and the [Euler, symmetry and vertical differential facts](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials)
for \(H\), from [Ozsváth–Szabó, equation (1), Lemma 3.6 and
Propositions 3.9–3.10](https://arxiv.org/pdf/math/0209056)
and [Wang, §3 and equation (6.3)](https://arxiv.org/pdf/2612.31249v1).
Write \(h=g-1\). All nonconstant cases have coefficient norm seven
or nine. Since \(\dim H\le\rho\le9\), symmetry and Maslov parity
force equality with the absolute coefficient dimension at every
positive Alexander degree. Any excess would cost four dimensions
together with its reflection. Only the center can have excess.
In particular \(\dim H=7\) or \(9\).

The numbers of even and odd Alexander entries in \(H\) are
\((3,4)\) at rank seven and \((5,4)\) at rank nine.
Indeed in the three-square rows \(a^2=2g-1\) gives \(a,g\)
both odd and \(h\) even. In the four-square row \(a,b\)
have opposite parities. The reflection at each positive degree
has the same \(d\) and the same Alexander parity.

Here is the constraint we need. **At a level \(d\) with two odd
Alexander entries, there are at least two even entries if
\(\dim H=9\), and at least one if \(\dim H=7\).**

* When \(\rho=9\), the four order-one pairs and the free class
  give \(j\)-parity counts \(5,4\) in some order. At every level
  the overall majority parity has at least as many entries as the
  minority. With no cancellation this majority corresponds to even
  Alexander degree. If \(\dim H=7\), a cancellation in the minority
  would leave counts \(5,2\), impossible. A cancellation in the
  majority leaves counts \(3,4\), so the majority again corresponds
  to even Alexander degree. At most one such entry is lost per level.
* When \(\rho=7\), there is no cancellation. If all three pairs
  have order one, either parity can outnumber the other by at
  most one at any level. Otherwise the two order-one pairs
  contribute two of each parity. The \(r=2\) pair contributes
  twice to one parity, necessarily odd Alexander since the final
  counts are \((3,4)\). Its two levels differ by one, so at most
  one odd entry per level lacks an even mate.

This argument uses no absolute identification of \(\delta\) with \(d\).

## The sparse alternatives cannot occur

Let \(P\) consist of the four entries at \(A=\pm g,\pm h\).
They share a level \(D\) by [Wang's two inequalities for the
first differentials](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials)
and symmetry, since the top and next groups have dimension one.

In the three-square rows the level \(X\) at \(\pm a\) has parity
opposite to \(D\). Indeed \(g,a\) are odd and their coefficients
have opposite signs, hence opposite Maslov parities. The two
odd Alexander entries at \(X\) therefore need their even partners
at \(A=0\). Select one such central entry if \(\dim H=7\), two
if \(\dim H=9\), and let \(Q\) consist of these and the entries at
\(\pm a\). All lie at \(X\). The selected central entries can be
chosen in a homogeneous basis. Since \(a\ge3\), no two Alexander
values of \(Q\) are adjacent.

In the four-square row put \(Q=\{\pm a,\pm b\}\), denoting entries
by their Alexander degrees. Here \(\dim H=9\). The congruence
\(b^2-a^2\equiv 2g-1\pmod4\) gives \(b\equiv g\pmod2\) and
\(a\equiv h\pmod2\).
The coefficients at \(b,g\) have opposite signs, as do those at
\(a,h\). Thus the \(d\) parity throughout \(Q\) is opposite to
that of \(P\). The two odd Alexander entries of \(Q\) have the
same level \(X\) and need two even entries there. Since the center
alone supplies at most one, the even Alexander pair in \(Q\) must
also be at \(X\). Again no two Alexander values in \(Q\) are
adjacent. In particular \(b-a=1\) would give \(g=b\).

Thus \(P,Q\) lie at distinct levels \(D,X\) and exhaust \(H\)
except for one central entry when \(\dim H=9\).
In the reduced knot Floer complex the vertical differential has
a matching of \((\dim H-1)/2\) disjoint arrows. For each arrow
\[
           A_{\rm source}-A_{\rm target}
                  =1+d_{\rm target}-d_{\rm source}\ \ge1 .
\]
An arrow internal to one level must join adjacent Alexander degrees.
There are none internal to \(Q\). Within \(P\) the only possibilities
are \(g\to h\) and \(-h\to-g\), and their ranks sum to one by
[the first-differential bound](LOW_RANK_FLOER.md#the-reduced-complex-and-its-two-first-differentials).
At most one pair uses the extra central entry, when present.
Hence at least two arrows join \(P\) to \(Q\) in either dimension.
They must point from the lower to the higher \(d\) level and have
the same Alexander drop \(1+|D-X|\). If they start in \(P\) their
sources must be \(g,h\), since all of \(Q\) lies strictly between
\(-h\) and \(h\). If they end in \(P\) their targets must be
\(-h,-g\). In either case their other ends are adjacent Alexander
values in \(Q\), a contradiction.

## Scope of the exclusion

Thus \(\Delta_K=1\). Yet \(K\) is nontrivial since \(\rho>1\).
The [trivial-polynomial bound](LOW_RANK_FLOER.md#trivial-alexander-polynomial)
requires \(\dim H\ge11\), whereas Nahm gives \(\dim H\le9\).
Consequently, at every Watson rank, if one component is unknotted
and the other has rank \(\rho\in\{7,9\}\), the latter has at most
\((\rho-3)/2\) order-one pairs. By (3) this forces
\[
                        v-2c\le(\rho-3)/2 .
\]
The pair condition applied above also excludes a single exceptional
order-two pair at rank seven. This rules out all \(Y_n\) above,
including the rank-sixteen \(Y_2\). The [span obstruction](GEOMETRIC_SPLITTING.md#excluding-all-stable-spans-at-most-four)
already excludes \(Y_1\). Other balanced Bar–Natan complexes,
including other possibilities at Watson rank sixteen, are outside
this exclusion. These are internal written arguments.
