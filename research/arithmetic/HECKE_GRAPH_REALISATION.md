# Which graphs occur on the two-torsion of a rank-zero twist?

Fix \(E=[1,-1,1,-9,-8]\) of conductor \(431\). A labelled graph
\(G\) on \(n\) vertices has binary adjacency matrix \(A_G\) and
nullity \(d\). We want independent classes \(x_1,\ldots,x_n\)
in the two-torsion of
\(H=\mathrm{Sha}(E^{(D)}/\mathbb Q)[2^\infty]\) with
\[
             \langle x_i,x_j\rangle_{\rm CT}
                 =(A_G)_{ij}/2\quad\text{in }\mathbb Q/\mathbb Z .
\]
The marks must come from specified primes before the final twist
is chosen. The graph usually cannot be recovered from the abstract
group. Changing the basis of an alternating form can change all
its edges.

For even \(n\), the marks can form a basis of \(H[2]\), with
\(|H|=2^{n+d}\). This is the least possible order even if we allow
extra classes. There is a trade between additional basis vectors
and cyclic factors of order four. A single transition matrix counts
all the possibilities, including arbitrary higher exponents.

## Two graphs on the same labels

First use [the graph of transvection primes](HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks)
to choose \(s\) distinct vertices with **no edges among them**.
At 431 the base strict dimension is zero. Each new vertex can avoid
every earlier edge, by the positive relative density for each pattern
with the prefix fixed. Write \(\Delta\) for the signed product
congruent to one modulo four, with empty product one. By
[the whole Selmer space calculation](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero),
\[
 S=\operatorname{Sel}_2(E^{(\Delta)}/\mathbb Q)
     =\bigoplus_{i=1}^{s}\mathbb F_2 a_i.
\]
Here \(a_i\) is the original singleton class, distinguished by
ramification at its own prime. The local calculation identifies the
strict space with the entire Selmer space because the connected
and global lines at two are different. Using \(G\) itself in this
first construction would give only \(\ker A_G\).

Now put \(D=\Delta m\). Let \(m\) be positive squarefree, supported
away from \(2,431\) and the vertices on primes acting as three-cycles
on \(E[2]\), and locally square at those excluded primes. The common
two-torsion has image \(S_3\) and no rational fixed vector. In
particular the marked Selmer group stays \(S\) by
[Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings).
The **second graph** is the matrix of the first Cassels–Tate form
on these fixed classes, identifying \(1/2\) with \(1\) in
\(\mathbb F_2\). This is where we impose \(G\).

All proportions below are relative to these admissible products for
the fixed tuple of vertices, in conductor order. For a conclusion
using forms through step \(h\) they also hold with exactly \(b\)
additional prime factors for each fixed \(b\ge h\), including when
each prime is individually admissible. For \(h=1\) this includes a
single prime. The fixed-count assertion uses the conductor-order
part of [Theorem H](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
and [P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
Existence with \(h\) individually admissible primes also follows
from the successive limits in the
[proof of Theorem H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
The auxiliary primes enter the conductor squared. These are restricted
twist families. The results make no assertion about all discriminants,
semistable level raising or the second pairing on individual primes.

## A graph as the full first pairing

**Corollary (A prescribed graph on a basis at rank zero).**
For even \(n\), choose \(s=n\) above. The same choice of vertex
primes works for every labelled graph on these vertices, allowing
\(m\) to vary. Infinitely many distinct twists have rank zero,
the prescribed graph on the images of the \(a_i\) as a basis of
\(H[2]\), and
\[
 H\simeq(\mathbb Z/2)^{n-d}\oplus(\mathbb Z/4)^d,\qquad
 2H=\ker A_G\subseteq H[2]=S .
\]
The relative proportion of this joint event is
\[
 \boxed{2^{-\binom n2}P_d},\qquad
 P_d=\prod_{i=1}^{d/2}(1-2^{1-2i}),\qquad P_0=1 .
\]
Two additional primes suffice. One suffices when \(d=0\).

**Proof.**
Theorem G gives every alternating matrix on \(S\) with the same
frequency \(2^{-\binom n2}\). On the event \(B_1=A_G\), the image
\(F_2\) of 4-Selmer in \(S\) is the specified radical. Since an
alternating form has even rank, \(d\) is even. For this single curve
the map \(\bigwedge^2 F_2\to\bigwedge^2 S\) is injective. Hence
Theorem H applies to every nonzero character of the next form,
conditional on that exact first matrix. The conditional probability
that \(B_2\) is perfect is \(P_d\) by the
[alternating form count](HECKE_PRIME_DEPTH.md#prescribed-flags-in-the-primary-group).
If \(d=0\) the first form alone suffices.

In the notation of the [lifting rule](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex),
\(F_j=2^{j-1}\operatorname{Sel}_{2^j}\subseteq S\).
We now have \(F_3=0\). Rational classes modulo two lift through
every stage, so the rank is zero. The Kummer sequence identifies
the Selmer groups with the corresponding torsion in \(\mathrm{Sha}\)
since rational two-torsion vanishes. An element of order eight
would have a nonzero fourth multiple in \(F_3\). Thus \(H\) is
killed by four, and \(\dim H[2]=n,\ \dim 2H=d\) give the formula.
Conversely these group and rank conditions force \(F_3=0\), hence
a perfect second form on the prescribed radical. This proves the
exact frequency. The empty graph on zero vertices is included.

For odd \(n\) adjoining an isolated vertex **to the target graph**
gives a basis of size \(n+1\), nullity \(d+1\) and order \(2^{n+d+2}\).
Below we attain \(2^{n+d}\) with the same number of marks.

## What the higher forms determine

**Lemma (Lifting an isometry of the marked two-torsion).**
Let \(H\) be a finite abelian 2-group with a perfect alternating
pairing \(\lambda:H\times H\to\mathbb Q/\mathbb Z\). On
\(R_j=2^{j-1}H[2^j]\) put
\[
 C_j(x,y)=2^{j-1}\lambda(\widetilde x,\widetilde y)
      \in\tfrac12\mathbb Z/\mathbb Z,
 \qquad 2^{j-1}\widetilde x=x,\quad 2^{j-1}\widetilde y=y .
\]
These data on \(H[2]\) are complete. Every linear isomorphism of
two such two-torsion spaces matching the flags and forms extends
to an isometry of the paired groups.

**Proof.**
Changes of lift are killed by \(2^{j-1}\), so the formula is
independent of them. The radical is \(R_{j+1}\). Indeed
\(C_j(x,y)=\lambda(x,\widetilde y)\) and the annihilator of
\(H[2^j]\) is \(2^jH\) by perfection and cardinality.

In a nonzero group take the least \(j\) with \(C_j\ne0\).
Choose \(x,y\in R_j\) pairing to \(1/2\). Their lifts have order
\(2^j\) and pairing an odd multiple of \(1/2^j\). Rescale one
lift by an odd unit to make the value \(1/2^j\), preserving its
specified top multiple. The lifts span a perfect plane
\(P\simeq(\mathbb Z/2^j)^2\). Pairing against its basis gives
an orthogonal splitting \(H=P\oplus P^\perp\).

By minimality \(R_j=H[2]\). Inside this space the two-torsion
of \(P^\perp\) is exactly the \(C_j\)-orthogonal complement of
\(x,y\), since the decomposition splits every \(R_i,C_i\).
The given isomorphism carries this complement to the corresponding
one on the other side. Match the two normalised planes, then use
induction on their complements with the restricted flags and
forms. This proves extension on the original marks.

**Corollary (Prescribing a paired group with all order-two marks).**
Take any such \(H\), an ordered basis of \(H[2]\), and write
\(s_j=\dim R_j\), \(s=s_1\), with exponent dividing \(2^h\),
\(h\ge1\). Choose \(s\) isolated primes. The relative proportion
of rank-zero twists admitting an isometry to this paired group
sending the \(s\) vertex classes to the ordered basis is
\[
                         2^{-\sum_{j=1}^h\binom{s_j}{2}} .
\]

**Proof.**
Use the basis to prescribe the successive matrices \(C_j\).
Theorem G and then Theorem H give each specified form conditional
on all earlier ones with probability \(2^{-\binom{s_j}{2}}\).
The next space is its radical. The final zero gives rank zero
and finite primary group by the lifting rule. The pairing is
perfect by the [last nonzero layer argument](HECKE_PRIME_DEPTH.md#prescribed-flags-in-the-primary-group).
The lemma now gives the isometry. Conversely the isometry forces
each of these forms. There is no factor counting choices of lifts.

## All possible ambient groups and their frequencies

For a fixed number of extra vertices we now prescribe only the graph
on the first \(n\) marks. Define a transition matrix on nonnegative
integers by
\[
 K(a,a+1)=2^{-a},\qquad K(a,a-1)=1-2^{-a}\quad(a>0),
\]
with \(K(0,1)=1\) and other entries zero. This transition concerns bordering an
alternating pairing.
The original transvection primes were already chosen and fixed.

**Theorem (Completion of a marked graph at 431).**
Let \(H\) be any finite abelian 2-group with a perfect alternating
pairing. Write \(s_j=\dim 2^{j-1}H[2^j]\), \(s=s_1,\ k=s_2\),
and \(s_{h+1}=0\) for some \(h\ge1\). There are rank-zero twists
as above with this primary group and \(G\) on the first \(n\) of
the \(s\) independent vertex classes exactly when
\[
                  \boxed{s-k\ge n-d,\qquad s+k\ge n+d.}
\]
For \(s\ge n\) their relative frequency is
\[
  2^{-\binom n2}(K^{s-n})_{d,k}
         \prod_{j=2}^h (K^{s_j})_{0,s_{j+1}}.                 \tag{1}
\]
Every possible type has positive relative frequency. The inequalities
imply \(s\ge n\). Here the
remaining \(s-n\) marks and the higher pairings are free.

**Proof.**
An alternating matrix of nullity \(a\) bordered by a column, its
transpose and a zero diagonal entry gains one null dimension when
the column kills the old radical. In that case the column lies
in the image of the old matrix and a change of the last basis
vector clears it. Otherwise a radical vector pairs nontrivially
with the added vector and the nullity falls by one. A uniform
column therefore gives \(K\).

On \(H[2]\) the first form has radical \(2H[4]\) by the lemma.
Starting at \(G\), any extension to \(s\) independent marks must
therefore satisfy \(|k-d|\le s-n\), giving the two inequalities.
Conversely all \(s_j\) are even, since successive quotients carry
perfect alternating forms. Also \(d\equiv n\bmod2\). Hence if the
inequalities hold one can reach \(k\) by first taking all required
up steps and then all required down steps. Both counts are
nonnegative integers and this path has positive probability.

On the fixed \(s\)-dimensional Selmer space Theorem G supplies
the first two factors in (1). From then on Theorem H gives the
uniform alternating matrix of size \(s_j\) conditional on every
previous matrix. Bordering from dimension zero gives the stated
transition power. Each required nullity is attainable since
\(0\le s_{j+1}\le s_j\) and their difference is even.
Terminal zero is equivalent to rank zero and the prescribed
primary type along this sequence. Indeed \(s_j\) counts the
cyclic factors of order at least \(2^j\), and the plane splitting
in the lemma shows that the unmarked isometry type is fixed by
those counts. This proves both the count and sufficiency.

**Corollary (Sharp order and every minimiser).**
In any finite perfect alternating 2-group containing the specified
graph on independent order-two classes,
\[
                               |H|\ge 2^{n+d}.
\]
All equality types occur arithmetically at 431. They are exactly
\[
 H=(\mathbb Z/2)^{n-d+2t}\oplus(\mathbb Z/4)^{d-t},
 \qquad 0\le t\le d,\qquad t\equiv n\bmod2 ,
\]
where \(t\) is the number of additional basis vectors. At fixed
\(s=n+t\) the relative proportion for this minimum and the graph is
\[
             2^{-\binom n2}
             \prod_{i=0}^{t-1}(1-2^{i-d})\,P_{d-t}.            \tag{2}
\]
One extra twisting prime suffices for \(t=d\), two for the others.

**Proof.**
The subgroup \(U\) of the \(n\) marks has
\(|U\cap U^\perp|=2^d\), so
\(|H|=|U|\,|U^\perp|\ge2^{n+d}\) by perfection.
Equivalently \(\log_2|H|=\sum_j s_j\ge s+k\ge n+d\).
Thus equality forces \(s_3=0\) and \(k=d-t\), with \(s\) and \(k\)
even. Each of the \(t\) steps from \(d\) must then go down.
Their probabilities followed by perfection on the remaining
radical give (2). For \(k=0\) there is no second test.

In particular for odd \(n\), \(d\ge1\). Pick a radical vector with
nonzero coordinate \(i\) and connect just vertex \(i\) to a new
vertex in the **target** graph. This single column lowers the
nullity to \(d-1\). With \(t=1\) the original graph is induced on
the first \(n\) vertices and the primary group has type
\((\mathbb Z/2)^{n-d+2}\oplus(\mathbb Z/4)^{d-1}\).
This saves a factor of four in order compared with the isolated
extension. Formula (2) sums over all successful columns. Prescribing
that particular column gives \(2^{-\binom{n+1}2}P_{d-1}\).

## Scope and finite checks

The abstract minimum has a classical context.
[Guérin, main theorem](https://arxiv.org/pdf/1604.07227#page=4)
embeds an arbitrary finite alternating module in a symplectic
one of order the product of the original order and the radical
order. Here we classify the possible ambient types for this binary
input and realise them with fixed arithmetic coordinates. For
elliptic curves the Cassels–Tate pairing is alternating and
nondegenerate modulo divisibles, as recalled by
[Poonen and Stoll, §1](https://arxiv.org/pdf/math/9911267#page=2).
A finite two-primary part is therefore perfect, since different
primary parts are orthogonal.

[Morgan, Theorem 5.8](https://arxiv.org/pdf/2309.02374#page=17)
prescribes an admissible first pairing preserving a Selmer space
under his cohomological hypothesis. The kernel statement is the
one used in [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
Here the exact primary group for \(d>0\) uses the subsequent
conditional form in the draft's Theorem H. These deductions inherit
the [review obligations of Volume IV](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/README.md#review)
on the first pairing, higher comparison and fixed-count estimates.

For an example choose the four **isolated** arithmetic vertices
\(73,239,641,683\), giving \(\Delta=7638348941\).
The labelled four-cycle as **target** has \(d=2\). Its exact frequency
with primary group \((\mathbb Z/2)^2\oplus(\mathbb Z/4)^2\) is
\(1/128\) on this four-dimensional space. With two more isolated
prime marks, the same induced cycle occurs with the other minimal
type \((\mathbb Z/2)^6\) with frequency \(3/512\) in the resulting
six-dimensional family. Both groups have order 64. This differs from
starting with the arithmetic four-cycle, which produces a
two-dimensional Selmer space. The starting twist here has
[PARI ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
output \([0,0,4,[]]\), giving a check of the four-dimensional
space and a nonsingular first form at \(m=1\). It is not a
four-cycle witness.

From the repository root with Python 3.12.3 and PARI/GP 2.15.4 run
the [finite checker](hecke-slice-profiles/replay/check_graph_realisation.py)
and the existing [lifting tests](hecke-slice-profiles/replay/check_selmer_line.py).

~~~sh
r=research/arithmetic/hecke-slice-profiles/replay
python3 "$r/check_graph_realisation.py"
python3 "$r/check_selmer_line.py" --lifting
~~~

The first command checks the four starting primes and twist,
enumerates all alternating matrices through size six and counts
extensions of every labelled leading graph (35,063 graph and
ambient dimension pairs). It lifts all 576 filtered isometries of
the order-two space for each sum of two standard planes with
respective exponents \((2,4),(2,8),(4,8)\). The second checks
the existing radical counts and comparison algebra. The arithmetic
frequency statements are written deductions. Neither computation
measures the second pairing on the four-dimensional family.
