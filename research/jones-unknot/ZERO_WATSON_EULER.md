# Can Watson's invariant cancel in every quantum degree?

Work over \(\mathbb F_2\), taking Euler characteristics in \(\mathbb Z\).
For a strong inversion use the preferred quotient \(T\), meridional
unknot \(\tau_T(\infty)\), zero-surgery link \(\tau_T(0)\) and integer
fillings \(\tau_T(n)\) of the
[strong inversion criterion](STRONG_INVERSION_JONES.md).
Write \(R_T=\dim\varkappa(T)\) for Watson's stable rank, \(u\) for
homological degree, \(j=q/2\) for Jones degree and
\[
 P_T(x,t)=\sum_{u,j}\dim\varkappa^{u,2j}(T)\,x^u t^j,\qquad
 S_T(t)=P_T(-1,t),\qquad d_T=|S_T(-1)|.
\]
Translate the relative bigrading to integral \(u,j\). The choice only
multiplies \(P_T\) by a monomial. Use \(a_T\) for the normalized through
coefficient and \(k_T\) for the signed rational slope. By
[equations (3) and (6)](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial),
\[
 d_T=|k_T|,\qquad
 S_T\doteq (1+t+t^2)\frac{a_T-(-t)^{k_T}}{1+t},\qquad
 a_T(-1)=1,\quad a'_T(-1)=0.                                      \tag{1}
\]
Here \(\doteq\) permits multiplication by a signed monomial.

**Reduction.** The following existence statements are equivalent.

1. Some knot of unknotting number one has Jones polynomial 1.
2. Some nontrivial strongly invertible lift has \(a_T=1\).
3. Some strong inversion has \(R_T>0\) and \(S_T=0\).
4. Such cancellations occur with arbitrarily large stable rank on
   reflection doubles, with lifts of the form \(J\#\overline J\).

**Geometric bound.** The [one-crossing fillings](BAND_FLOER.md)
give \(R_T\ge16\) without any special length conjecture. More precisely
the lower bound increases with the gaps between diagonals having odd
numbers of elementary blocks. At ranks sixteen and twenty
[both branch components are unknots](BRANCH_FLOER.md) and
[every closure preserves the Conway polynomial](CONWAY_FILLINGS.md)
of the corresponding closure of two straight strands. At sixteen
[three pairs of partitions remain](RANK_SIXTEEN.md).
For the dimensions of \(Y_2\) their [ordinary lifts](MIXED_SPECIALS.md)
are restricted to five forms per pair, including a
[formal all-short model](ALL_SHORT.md#formal-models-for-every-allowed-gap)
with a contracting deformation.

**Pairing obstructions.** In (3), \(4\mid R_T\), \(R_T\ge 8\), and at least
three special components are necessary. Under reflection doubling a positive
rank with zero Euler polynomial grows to at least \(6R_T+8\) by
[the concatenation formula](#exact-growth-under-concatenation). If the stable space is a sum
of the four-dimensional blocks of Kotelskiy, Watson and Zibrowius
(KWZ), then \(8\mid R_T\) and \(R_T\ge 16\). In particular the
two-block cancellation in the earlier note fails a knot filling test.
No conjecture on special lengths is used for the first bound.

**Formal construction.** Both rank bounds are sharp for the algebraic
tests below. There are finite complexes over the Bar–Natan tangle
algebra with the meridional pairing of the trivial tangle and nonzero
special part, for which the reduced graded Euler contributions agree
with the trivial tangle against *every* finite test complex. The [geometric span test](GEOMETRIC_SPLITTING.md) and
[graded splitting test](GRADED_WATSON.md) exclude the specific
complexes \(Y_n\) below. Realization by other complexes remains open.

## Reflection and the rank of the double

Let \(T^*\) be the reflection reversing the horizontal coordinate, with
no added twists. Form \(D(T)=TT^*\) by horizontal concatenation. Its
meridional closure is a connected sum of unknots. By the
[product argument](STRONG_INVERSION_JONES.md#concatenation-cannot-hide-a-failing-factor)
its framing is preferred and
\[
                     a_{D(T)}(t)=a_T(t)a_T(t^{-1}).
\]
Indeed reflection interchanges the bracket smoothings and negates
the meridional writhe. In particular \(a_{D(T)}=1\) if and only if
\(a_T=1\), since a Laurent unit subject to (1) is 1.

For the lift, consider the disk of concatenation, meeting the strands
twice. Its branched double cover is an annulus. On either side, the
boundary of that disk encloses a pair joined by a meridional cap, so
the two boundary curves upstairs are parallel meridians. To see the
slope, push the disk separating the two caps of the meridional filling
into its ball. It lifts to two disjoint disks in the filling solid
torus, transverse to the core once each. Capping the annulus with
these disks gives a sphere meeting the new core twice. Cutting there
and closing off recovers the two original cores. In detail, the
filling solid torus cut along the two disks consists of two
\(D^2\times I\) pieces with straight core arcs. Each exterior now
has one such piece attached along its outer annulus. Capping the
resulting sphere with a ball and trivial arc supplies the other
piece of that side's meridional filling. Thus the new core is
\(J\#\overline J\) up to knot orientations.

Write \(f(0)=2\) and \(f(m)=|m|\) otherwise. By
[KWZ, Theorem 3.1, Lemma 3.6 and the rank formula on p. 236](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf),
\[
 \dim\widetilde{\mathrm{Kh}}(\tau_T(n))=R_T+f(n-k_T).
\]
Reflection of the double sends the closure with \(n\) twists to that
with \(-n\) twists. The twist box can be moved from one end to the
other through the closing arcs. Mirroring dualizes reduced Khovanov
homology and orientation shifts do not change its rank. Applying the
formula at \(n,-n\) with \(n>|k_{D(T)}|\) gives
\(n-k_{D(T)}=n+k_{D(T)}\). Thus \(k_{D(T)}=0\) for **every** \(T\).

We can measure how much stable information survives. Let
\(X=\widetilde{\mathrm{Kh}}(T)=B\oplus C\) denote the **tangle**
complex in the curve model, with \(B=r_1(k_T)\) and \(C\) the sum
of all the special components. Write
\(e(Y,Z)=\dim H_*\operatorname{Mor}(Y,Z)\), ignoring shifts.
Then
\[
                 R_{D(T)}=2R_T+\tfrac12 e(C,C).                    \tag{2}
\]
Here and below we use the complexes and conventions of
[KWZ, *On mutation invariance in Khovanov homology*, v1, Figure 4,
Propositions 2.36–2.37, Theorem 2.38 and Corollary 3.16](https://arxiv.org/pdf/2602.23442).
In particular, pairing **two reduced tangle complexes** counts twice
the reduced link rank. The straight closure of the double glues the
tangle ball to its mirror by the identity of the marked boundary.
In Figure 4 coordinates one uses the mirror with crossings switched,
then the depicted half turn, giving exactly the end-for-end reflection.
The mirror operation on the first input therefore cancels the dual
in the morphism formula, up to shift. Hence
\(e(X,X)=2(R_{D(T)}+2)\).

Replace the tangle on one side by the rational tangle of its rational
component, keeping the gluing. This computes the integer filling in
which the rational slopes agree, namely the pairing with \(a(k_T)\).
It has rank \(R_T+2\), by the same rank formula. Replacing the other
side instead gives its mirror. Replacing both gives the two-component
unlink. Thus
\[
 e(B,X)=e(X,B)=2(R_T+2),\qquad e(B,B)=4 .
\]
Expanding \(e(X,X)\) proves (2). If \(R_T>0\), \(C\) cannot be
contractible since its pairing with the zero arc has nonzero homology.
Its identity then survives in \(H_*\operatorname{Mor}(C,C)\).
Consequently \(R_{D(T)}>2R_T\).

The [band equivalence](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
and the [lift criterion](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization)
give the equivalence of statements 1 and 2. By
[Watson, Theorem 1](https://arxiv.org/pdf/1311.1085) nontriviality
of the lift is equivalent to \(R_T>0\). Starting from statement 2,
iterating the double gives statement 4 by (1) and (2) above. Statement 4
implies 3, and \(S_T=0\) forces \(k_T=0\) and \(a_T=1\) by (1),
giving statement 2. In particular excluding the zero case alone would
settle the unknotting-number-one problem.

## A two-generator factor for arbitrary special lengths

Set \(z=xt\), \(W(z)=1+z^3\). A special component \(s_{2n}(\infty)\)
contributes, up to translation,
\[
                     W(z)\sum_{i=0}^{n-1}z^{2i}.                    \tag{3}
\]
For \(n=2\) this gives \(V(z)=1+z^2+z^3+z^5\), the block in
[KWZ, Definition 2.4 and Lemma 2.5](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf).
We give the calculation also for odd \(n\), since the divisibility of
all special lengths by four is Conjecture 3.10 there.

Use [KWZ v1, Definitions 2.6, 2.9 and 3.12, Lemma 3.9 and
Proposition 3.10](https://arxiv.org/pdf/2602.23442#page=17).
Write \(s\) for the quiver arrow called \(S\) there, to distinguish
it from the Euler polynomial. The two vertices are \(\bullet,\circ\).
The loop \(D\) has quantum degree \(-2\), the arrow \(s\) switching
vertices has degree \(-1\), and \(sD=Ds=0\). Put \(G=s^2+D\) in
characteristic two. All paths have homological degree zero.
The zero arc \(A=a(0)\) is a single \(\bullet\) and the infinity
arc \(A'=a(\infty)\) a single \(\circ\).

Write \(F_n=C(s_{2n}(\infty))\). Rotating the slope-zero picture
exchanges the two vertices. Each of its two rows consists of
\(\bullet\), then \(2n\) copies of \(\circ\), then \(\bullet\).
The arrows point right. Each end arrow is \(s\), and between
interior positions \(i\) and \(i+1\) the label is \(D\) for odd
\(i\), \(s^2\) for even \(i\), starting with \(i=1\). There is
a downward \(D\) at each end. The upper left degree is
\((u,q)=(-n-1,-2n-1)\). Each arrow increases \(u\) by 1
and \(q\) by minus the quantum degree of its label.

Compute \(\operatorname{Mor}(A,F_n)\) by appending these arrows to
paths starting at \(\bullet\). At each end the available paths are
\(1,D^a,s^{2a}\) for \(a\ge 1\) (including 1 once). In the interior
they are \(s,s^3,s^5,\ldots\). Thus the horizontal \(D\)'s act
by zero. An interior \(s^2\) is injective and misses just the
shortest path \(s\) at its target. This leaves \(s\) at positions
\(3,5,\ldots,2n-1\) in both rows. At the left, the end maps by
\(s\) hit every odd path. The kernel consists of positive \(D\)
powers. The vertical \(D\) maps the upper kernel injectively to the
lower with cokernel represented by \(D\). At the right, the incoming
\(s\) maps are injective with image all positive even powers of \(s\).
On the quotients the vertical \(D\) maps \(\mathbb F_2[D]\) to
itself, leaving 1 at the lower end. These computations use disjoint
pieces since each horizontal \(D\) is zero on the path spaces.

The first class, the lower left \(D\), has \((u,q)=(-n,-2n-1)\).
Relative to this class, the two rows at position \(2i+1\) contribute
\((u,j)=(2i,2i),(2i+1,2i+1)\) for \(1\le i<n\). The lower right
class contributes \((2n+1,2n+1)\). This proves (3), including
\(n=1\) where there are only the end classes. The identification with
the stable space uses the special part of the zero-arc pairing
in [KWZ, Definition 3.5 and Lemma 3.6](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf).

There is also a direct check that
\(\operatorname{Mor}(A',F_n)\) is acyclic. Now the ends have odd
\(s\) powers, so the vertical maps vanish. In either row the first
\(s\) injects onto the positive even \(s\) powers. These are precisely
the kernel of \(D\) at position 1. Its image is all positive \(D\)
powers, precisely the kernel of the next \(s^2\) or the final \(s\).
The pattern repeats and the final \(s\) surjects onto the odd powers.

## A knot filling restricts cancellations

By (3) write \(P_T=W(xt)Q(x,t)\) for a Laurent polynomial \(Q\)
with nonnegative integer coefficients. If \(S_T=0\), then
\(Q(-1,t)=0\), since \(\mathbb Z[t^{\pm1}]\) has no zero divisors.
Equivalently, for each \(j\) the copies of \(W\) starting at that
\(j\) have equally many even and odd starting \(u\)'s, counted
with multiplicity. Hence \(4\mid R_T\). The same argument with
\(V\) in place of \(W\) gives \(8\mid R_T\) whenever a decomposition
into copies of \(V\) exists. The latter holds, for example, if every length
is divisible by four, by grouping successive pairs in (3).

For a second test, form the graph on the stable generators, with
multiplicities, joining
\[
                        (u,j)\ \longrightarrow\ (u+1,j+r)
                        \quad(r\ge 1).
\]
Ignore direction when taking a matching. If \(S_T=0\), the graph
admits a matching leaving at most two vertices uncovered. If two
remain, one is even and one odd in \(u\). In particular **two isolated
vertices of the same homological parity are impossible**.

Indeed \(k_T=0\), so the \(+1\) filling has reduced Khovanov homology
a translate of the stable space plus one generator from the rational
component. It is a knot because the two strands run straight through
and one twist swaps them. For a knot over a field, the reduced
Bar–Natan normal form of
[KWZ, *Immersed curves in Khovanov homology*, v2,
Propositions 3.6 and 3.8](https://arxiv.org/pdf/1910.14584#page=22)
decomposes the reduced Khovanov vector space into one free generator
and two-generator pieces with arrow \(H^r\) for \(r\ge1\).
Since \(H\) has quantum degree \(-2\) and the differential degree
is \((1,0)\), these pieces give edges of the indicated form. Deleting
the rational generator destroys at most one pair. This leaves at most
two unmatched stable vertices. There were equally many even and odd
stable vertices by \(S_T(1)=0\), and each surviving edge removes
one of each. This proves the test, independently of absolute shifts.

Now one special component cannot cancel by (3). If two cancel,
their \(t\)-supports after dividing by \(W(-t)\) are identical
progressions of step two, with opposite signs. Thus the lengths
agree and the homological shifts differ by an odd integer. After
translation the two summands start at \((0,0)\) and \((b,0)\)
with \(b>0\) odd. Their common diagonal pattern has offsets
\(0,2,3,\ldots,2n-1,2n+1\), omitting the middle for \(n=1\).
The earliest vertex \((0,0)\) is isolated since at homological
degree 1 there is at most another vertex of Jones degree 0.
The latest vertex \((b+2n+1,2n+1)\) is isolated by the reverse
argument. Both are even. This excludes two components for every
length. In particular it excludes rank four, and the same proof
with two copies of \(V\) excludes rank eight in the four-dimensional block
case. The bounds follow.

## Formal cancellation before geometric realization

Here is a construction in the category of complexes over the quiver
algebra. It tests more than the numerical matching condition. Denote
a grading translation by \(q^\alpha h^\beta\), with \(h\) shifting
\(u\), and set
\[
             Y_n=A\oplus qF_n\oplus qhF_n,\qquad n\ge 1.
\]
Use the reduced tangle operation of
[KWZ v1, §2.2, Remark 3.13](https://arxiv.org/pdf/2602.23442#page=7),
\[
             K(Y)=[q^{-1}h^{-1}Y\xrightarrow{G} qY].
\]
The following checks concern algebraic objects only.

* The meridional morphism complex from \(A'\) to \(Y_n\) is homotopy
  equivalent over \(\mathbb F_2[G]\) to the one from \(A'\) to \(A\).
  The extra summands are acyclic by the path calculation. They are
  bounded complexes of finite graded free modules by the path basis
  of KWZ Definition 2.9, hence contractible by splitting from the
  terminal end. This leaves the single free tower of odd \(s\) powers
  generated by \(s\). After applying \(K\), the meridional homology is
  one-dimensional.
* Multiplication by \(G\) on \(F_n\) is null-homotopic. For \(D\) on
  the two end columns, use the identity maps from the lower to the
  upper row at **all** columns. The horizontal terms cancel in pairs.
  For \(D\) on the interior, reverse the horizontal \(D\)'s with label
  1. Each such pair has no other outgoing arrow at its source or
  incoming arrow at its target. For \(s^2\), reverse every horizontal
  \(s^2\) with label 1 and every end \(s\) with label \(s\).
  These edges partition each row into pairs. The possible cross
  terms with the vertical maps vanish by \(sD=Ds=0\). Summing the
  three homotopies gives \(dH+Hd=G\,\mathrm{id}\), with \(H\) of
  bidegree \((-1,-2)\) in \((u,q)\).
* Consequently \(K(A)=r_1(0)\) and
  \(K(F_n)\simeq q^{-1}h^{-1}F_n\oplus qF_n\), since a cone on a
  null-homotopic map splits. Thus \(K(Y_n)\) has one slope-zero
  rational component and four vertical special components of length
  \(2n\). Pairing its special part with \(A\) gives, up to translation,
  \[
                 (1+x)(1+xt) W(xt)\sum_{i=0}^{n-1}(xt)^{2i}.       \tag{4}
  \]
  The rank is \(8n\). The factor \(1+x\) kills its Euler polynomial,
  while \(1+xt\) supplies a perfect matching with \(r=1\).
  For \(n=1\) the rank is eight with length-two specials. For \(n=2\)
  it is sixteen with length-four specials.
* For every bounded finite bigraded test complex \(Z\) over the
  quiver algebra, the homologies of
  \(\operatorname{Mor}(Z,K(Y_n))\) and \(\operatorname{Mor}(Z,K(A))\)
  have equal graded Euler polynomials. Indeed the two added terms
  are identical except for one homological shift. These Euler sums
  are finite since the morphism complex to \(K(Y)\) is a cone of
  multiplication by \(G\) on a bounded complex of finite free
  \(\mathbb F_2[G]\)-modules. Its homology is finite over the field
  by reduction modulo \(G\) (multiplication is termwise injective).
  In particular this cancellation persists for every rational
  filling test, with no choice of shifts depending on the filling.

## Exact growth under concatenation

Let \(n_i\) and \(m_j\) be the half-lengths of the special components
of two preferred tangles \(T,U\). In the same twist coordinates as (1),
\[
 \begin{split}
 k_{TU}&=k_T+k_U,\\
 R_{TU}&=R_T+R_U+4\sum_{i,j}\min(n_i,m_j).                       \tag{5}
 \end{split}
\]
In particular \(R_{D(T)}\ge 4R_T\). For \(S_T=0,\ R_T>0\) the
stronger bound is \(R_{D(T)}\ge 6R_T+8\).

First we compute the morphism term for two vertical specials.
\[
                          e(F_m,F_n)=8\min(m,n).                  \tag{6}
\]
Reversing the paths and arrows gives the opposite complex as in
[KWZ v1, §2.7](https://arxiv.org/pdf/2602.23442#page=11).
Each \(F_n\) is self-dual up to shift, by reversing the order of the
columns and interchanging the rows. Dualizing morphisms therefore
lets us assume \(m\ge n\).

Let \(L_m\) be just the upper row of \(F_m\). Filter
\(\operatorname{Mor}(L_m,F_n)\) by source column. The differential
acts within each column by postcomposition and goes to the preceding
column by precomposition. The interior columns are shifts of the
acyclic \(\operatorname{Mor}(A',F_n)\). The leftmost column is a
subcomplex. After quotienting by it the interior columns form an
acyclic subcomplex by their finite filtration, leaving the rightmost
column. Thus the only possible cancellation in the long exact
sequence is a connecting map from the rightmost to the leftmost
column of homological degree \(+1\).

Both end columns have homology given by (3), with source shifts.
Their source degrees differ by \(2m+1\). A connecting map from
an offset \(b\) on the right would therefore have to land at offset
\(b-2m\) on the left. No two offsets in
\[
           \{2i,2i+3:0\le i<n\}
\]
differ by \(2m\). Indeed for \(m>n\) the span is too short and for
\(m=n\) both 1 and \(2n\) are missing. Thus \(e(L_m,F_n)=4n\).

The two rows of \(F_m\) are joined by multiplication by the central
element \(D_\bullet\), equal to \(D\) on the ends and zero on
\(\circ\). On the morphism complex to \(F_n\), precomposing with
this map equals postcomposing with \(D_\bullet\) on \(F_n\) by
centrality. The latter is null-homotopic by the lower-to-upper
identity maps used above. Hence both row contributions survive,
giving (6).

To see (5), compute the closure of \(TU\) with \(p\) additional
integer twists using the same two-complex pairing as in (2). The
half turn in Figure 4 preserves the tangle complex up to shifts
over \(\mathbb F_2\), by [KWZ v1, Theorem 4.2 and the sign changes
preceding it](https://arxiv.org/pdf/2602.23442#page=20), since
these signs disappear and the cone defining the reduced complex
is preserved. Put the twists at the end pair away from the marked
point. By [Corollary 3.7 and Definition 3.14](https://arxiv.org/pdf/2602.23442#page=16)
the action on the curves is componentwise. Twisting fixes the vertical
slope and preserves the lengths. Dualizing a vertical special also
preserves it by the row reversal above. Hence the special-special
part contributes \(\tfrac12\sum_{i,j}e(F_{n_i},F_{m_j})\) to link
rank, independently of \(p\).

Replacing a tangle by its rational component amounts to inserting
the braid with \(-k\) twists, since its pairing with the \(p\)-twist
closure is the \((2,p-k)\) torus link. More explicitly the rational
component is the reduced curve of an integer rational tangle by
Corollary 3.16, and the sign of its twist count is fixed by the
rank function \(f(p-k)\) at large positive and negative \(p\).
Replacing both tangles therefore gives rank \(f(p-k_T-k_U)\).
Replacing just \(U\) gives \(R_T+f(p-k_T-k_U)\), so the special
part of \(T\) paired with the rational part of \(U\) contributes
\(R_T\). Exchanging sides contributes \(R_U\). All ranks here
include the division by two from the reduced-reduced pairing.
The total is \(R_{TU}+f(p-k_{TU})\). Comparing the constant terms
for large positive and negative \(p\) proves both formulas in (5).

For the double write \(n_1\ge\cdots\ge n_N\) and
\(M=\sum_i n_i=R_T/2\). The reflected list is identical, so
\[
           \sum_{i,j}\min(n_i,n_j)=M+2\sum_i(i-1)n_i\ge M.
\]
If \(S_T=0\) and \(R_T>0\), the signed balance in \(Q(-1,1)=0\)
allocates each entire component to one sign, because its starts
are spaced by two. Thus \(n_1\le M/2\). Also \(N\ge3\), so
\(\sum_i(i-1)n_i\ge M-n_1+n_3\ge M/2+1\). Substituting these
bounds in (5) gives the two asserted inequalities.

## Finite matrix check

Run the [checker](verify_watson_pairing.py) from the repository root.

~~~sh
python3 research/jones-unknot/verify_watson_pairing.py
~~~

This is a finite check on the calculations, separate from the proofs.
For \(1\le n\le7\) and sources \(Z=A,A',F_m\) with \(1\le m\le7\),
form \(B=\operatorname{Mor}(Z,F_n)\) and compute the bigraded
homology of \(B/GB\) by binary column elimination. In the quotient
\(D=s^2\) and \(s^3=0\). The basis consists of all source and target
generator pairs with a path of length 0 or 2 for equal vertices,
1 otherwise. Precomposition and postcomposition add lengths, discarding
lengths at least 3. This gives the entire differential at \(G=0\).

Since \(B\) is free over \(\mathbb F_2[G]\) and \(G\) acts
null-homotopically by the target homotopy, the sequence
\(0\to q^{-2}B\xrightarrow{G}B\to B/GB\to0\)
gives the dimension polynomial of \(H_*(B/GB)\) as that of \(H_*(B)\)
times \(1+h^{-1}q^{-2}\) in homological and quantum variables.
Thus the expected mod-\(G\) rank for (6) is \(16\min(m,n)\).
For the zero arc we check every degree from (3) after this doubling.
For (4) we take the two shifts of this computed space and check the
rank and the signed sums. The meridional special contribution must
always vanish. Controls use the two arc pairings with \(A\), of ranks
one and two, and rejection of an altered grading.

Internal replay with Python 3.12.3 passed the controls, seven graded
arc and formal cancellation checks, and 49 special pairs. This does
not test geometric realization.

## What remains open

Can a nontrivial strongly invertible knot have \(S_T=0\)? Equivalently,
can an actual preferred quotient tangle have a nonempty collection
of special components with the signed balance after (3)? The [endpoint bounds](WATSON_ENDPOINTS.md) and the exclusion of
\(Y_n\) leave other balanced complexes to consider. KWZ v1 Theorem 3.17
detects a rational tangle when the **whole** reduced complex is the
single rational component. It does not remove extra summands with
zero Euler polynomial.

These are internal written arguments. No independent replay, formal
verification or external review is claimed.
