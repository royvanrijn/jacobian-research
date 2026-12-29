# A splitting obstruction to geometric realization of Watson cancellation

Suppose \(T\) is the preferred quotient of a strong inversion and
\[
             \varkappa(T)\ne0,\qquad S_T(t)=0.
\]
Use \(\mathbb F_2\) for the complexes and integer coefficients for
dimension polynomials. Write \(u,q\) for homological and quantum
gradings and \(j=q/2\) for Jones degree. The **Jones-degree span of the
space** is the largest occupied \(j\) minus the smallest. Take this
span before any Euler cancellation.

By the [stable Euler formula](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial)
and [KWZ on strong inversions, Theorem 3.1 and Lemma 3.6](https://msp.org/obs/2022/5-1/obs-v5-n1-p10-p.pdf)
the reduced tangle complex has one rational component \(\mathrm{r}_1(0)\)
and \(N\) vertical specials of lengths \(2n_i\). Put
\(m=\#\{i:n_i=1\}\). The straight closure is a two-component link.
Write \(K_1,K_2\) for the individual component knots and \(\rho_i\) for
their reduced Khovanov ranks.

**Geometric restrictions.** The following statements hold without a
bound on the number of crossings.

* The Jones-degree span of \(\varkappa(T)\) is at least **five**.
  In particular the rank-eight model \(Y_1\) from the
  [formal construction](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization)
  cannot occur, even allowing arbitrary translation of its stable space
  relative to the rational part.
* The component knots satisfy \(\rho_1\rho_2\le 1+2N-m\).
* If the Bar–Natan tangle complex is the specific model \(Y_n\) of
  that construction up to an overall shift, \(n\ge2\), exactly one
  component is unknotted. The other's reduced rank is 7 or 9 for
  \(n=2,3\) and 9 for \(n\ge4\). In particular none of the models
  works with two unknotted components.

These results do not settle the existence question. The method uses
a reverse-saddle deformation on the Bar–Natan tangle complex
before setting \(G=0\). Pairings and the Euler polynomial alone do
not supply this deformation.

## From an actual diagram to a curved differential

We use the conventions of [Kotelskiy, Watson and Zibrowius (KWZ),
*On mutation invariance in Khovanov homology*, v1, §§2.1–2.3,
Definition 3.12 and §6](https://arxiv.org/pdf/2602.23442).
Let \(B\) denote the two-vertex quiver algebra. The vertices
\(\bullet,\circ\) denote the straight and cap resolutions respectively,
\(s\) switches vertices, \(D\) is the loop at either vertex,
\(sD=Ds=0\) and \(G=D+s^2\). The degrees of \(s,D\) are
\(-1,-2\) in \(q\) and zero in \(u\). Write \(D_\circ\) for the
central element equal to \(D\) on \(\circ\) and zero on \(\bullet\).

Let \(Y\) denote a minimal complex for the Bar–Natan tangle invariant
\(\mathcal D(T)\) over \(B\). Minimal means that the differential
\(d\) has only positive-length paths. We use both \(Y\) and
\[
           K(Y)=[q^{-1}h^{-1}Y\xrightarrow{G}qY],
\]
where \(h,q\) indicate shifts of \(u,q\). The cone is the reduced
tangle complex \(\mathcal D_1(T)\). All the special lengths above
belong to this cone.

For a genuine diagram there is a deformation on \(Y\) of the form
\[
 \partial=d+\sum_{a\ge1}d_a,\qquad
 \deg_{u,q}d_a=(1-2a,-2a),\qquad \partial^2=D_\circ.              \tag{1}
\]
The degrees describe maps including path labels. We call \(a\)
the order, with \(d=d_0\). There are finitely many orders since the
homological degrees are bounded.

To see this before minimization, give the two through strands distinct
weights 0 and 1, assigning 1 to the strand at the distinguished end.
Use the reverse saddle at every mixed crossing in addition to the
ordinary differential. This is the construction of
[Batson and Seed, §2](https://arxiv.org/pdf/1303.6240) and
[Gujral and Levine, §§3.1–3.4](https://arxiv.org/pdf/2009.03406).
We need the curvature **with \(G\) retained**, so check it directly.
The reverse saddle has degree \((-1,-2)\) because the forward edge
has a positive unit shift of quantum degree and the saddle itself
has degree \(-1\). Distinct crossings commute as cobordisms and
their two orders cancel. The two successive saddles at a mixed
crossing give the two adjacent dot terms and \(G\) by neck cutting,
as in KWZ Lemma 6.2. Equivalently, on each resolution they give
the sum of dots on the incident segments of the weight-one strand,
plus \(G\). A self crossing of that strand can be counted twice,
once for each passage, since each passage gives the same sum with
\(G\). Summing along the strand cancels internal dots. The number
of mixed crossings is even since the straight endpoint pairs do not
interleave. The \(G\)'s therefore cancel as well. Of the endpoint
dots one is zero by marking, the other is \(D_\circ\) in the quiver
(KWZ, proof of Proposition 3.24). This proves (1) on the cube after
delooping.

Here are details on retaining (1) on a minimal model. Cancel scalar
pivots in the ordinary complex, performing each cancellation in the
deformed complex as well. A pivot of order zero from \(e\) to \(f\)
is an identity and cannot acquire a higher-order term in that entry
by homological degree. Replace \(f\) by \(\partial e\). The span
of \(e,\partial e\) is invariant with differential taking the second
generator to \(D_\circ e\), and is contractible with homotopy sending
the second generator to the first. The quotient has the usual
elimination formula, adding composites through the inverse pivot.
The curvature descends by centrality. Orders add in each correction,
since the inverse pivot has degree \((-1,0)\), and the order-zero
quotient is the ordinary cancellation. This removes a contractible
summand also after setting \(G=0\). For example, in the triangular
matrix with the contractible pair first, any off-diagonal block \(b\)
satisfies \(d_{\rm pair} b+b d_{\rm quot}=0\) by central curvature.
The change of splitting by the contracting homotopy times \(b\)
kills this block.

Bounded bigraded minimal models here are unique up to isomorphism.
A homotopy equivalence between them is an isomorphism on the
path-length-zero quotient since both differentials there vanish.
After removing its invertible scalar part the remaining correction
strictly increases generator quantum degree, hence is nilpotent.
This also allows (1) to be transported to a prescribed minimal
representative. The argument applies to \(K(Y)\) as well, which is
already minimal when \(Y\) is.

## The split limit and a second-order obstruction

Set \(G=0\) only now. Then \(D=s^2,\ s^3=0\).
With the total grading \(\ell=u-q\), the deformed complex is
homotopy equivalent to a sum of straight vertices with **zero
differential**. Its multiplicity is \(\rho_1\rho_2\), with grading given up
to translation by the tensor product of the two reduced knot
homologies in \(\ell\).

Indeed [Gujral and Levine, Theorem 4.1 and Lemma 6.2](https://arxiv.org/pdf/2009.03406)
allow Reidemeister moves and changing mixed crossings in the dotted
category. Their weight difference is a unit. The marking quotient
preserves the identities, and the crossing changes only cost overall
shifts in the total grading (Remark 6.3, we use the negative of their
grading). Make one strand overpass the other everywhere.
The strands can then be moved into disjoint balls by separating their
heights in the interior, running each to its own adjacent endpoints.
The individual long knots close to \(K_1,K_2\). There are now no
reverse terms. Delooping gives straight vertices only. The marked
strand gives its reduced knot complex, and the unmarked strand gives
its knot complex over \(E=\mathbb F_2[X]/X^2\), with \(X\) a dot on
that strand, acting by \(s^2\) at the straight vertex. This follows
also by closing each long knot with a crossingless arc. On the open
segment the two labels before reduction are \(1,X\), and the other
circles carry the ordinary Khovanov Frobenius algebra.

For completeness the unmarked complex is homotopy equivalent over
\(E\) to a free module with zero differential. On every resolution the
sum of the derivatives \(X\mapsto1,\ 1\mapsto0\) on all labels
commutes with multiplication and comultiplication in the sense of
the Leibniz and co-Leibniz rules. For the latter use
\(\Delta(1)=1\otimes X+X\otimes1,\ \Delta(X)=X\otimes X\).
This gives a chain operator \(\nu\) with \(\nu X+X\nu=1\).
Thus the homology has \(\ker X=\operatorname{im} X\), hence is
free over \(E\). A bounded complex of finite free modules with free
homology splits by descending from its top degree, splitting off the
homology and then the adjacent boundary pairs. These splittings can
be made graded, choosing homogeneous free bases modulo \(X\) and
lifting them. Reduction modulo \(X\) gives the reduced knot ranks
and degrees up to a common shift. This proves the split assertion.

Return to (1) over \(B\). On the generator spaces \(B_\bullet,B_\circ\)
let \(C,C'\) be the coefficients of the constant paths in \(\partial\),
\(V,H\) the coefficients of the single loops \(D_\bullet,D_\circ\).
Let \(a:B_\bullet\to B_\circ\), \(b:B_\circ\to B_\bullet\) be
the single-\(s\) coefficients and \(W\) the coefficient of \(s^2\)
at \(\bullet\). Subscripts on matrices indicate order. Reading the
constant, loop and single-\(s\) coefficients of (1) gives
\[
 C^2=(C')^2=0,\quad CV+VC=0,\quad C'H+HC'=1,\quad
 aC=C'a,\quad bC'=Cb.                                             \tag{2}
\]
In particular \(C_0=C'_0=0\). Projecting the split limit to straight
vertices modulo all positive paths gives
\[
                 \dim H(B_\bullet,C)=\rho_1\rho_2.                     \tag{3}
\]
The total grading distribution is the one just described. A scalar
arrow of order \(i\ge1\) sends \((u,j)\) to
\((u+1-2i,j-i)\).

The key extra restriction is
\[
             Q=V+W+bHa,\qquad Q(\ker C)\subseteq\operatorname{im} C.
                                                                        \tag{4}
\]
To prove it, take an arbitrary \(v\in\ker C\). After setting \(G=0\)
it lifts to a cycle from a straight vertex with components
\(v+s^2w\) at \(\bullet\) and \(sz\) at \(\circ\), ignoring shifts.
In fact the homotopy equivalence from the zero-differential split
model gives lifts of representatives of a basis of \(H(B_\bullet,C)\).
Any scalar boundary can be added by applying \(\partial\) to a
vector at \(\bullet\), since curvature is zero there. The cycle
equations give \(C'z=av\) and
\(Cw=(V+W)v+bz\). By (2), \(z=Hav+C'Hz\), proving (4).
In particular \(\operatorname{rank} Q\le2\operatorname{rank} C\)
by restriction to the kernel and passage to the quotient.

## Reading the obstruction from reduced curves

Put \(P=b_0H_0a_0\) on \(B_\bullet\). Its bidegree on generators is
\((3,4)\), since it traverses two \(s\) arrows and one \(D\) arrow.
Every other term in \(Q\) has strictly smaller homological increase.
Consequently \(\operatorname{rank} Q\ge\operatorname{rank}P\).
Indeed choose homogeneous inputs with independent \(P\)-images in
each degree. In a relation among the \(Q\)-images the highest input
degree gives a relation among those leading \(P\)-images.

The following computations pass from \(K(Y)\) back to \(Y\).
They only involve order zero. The first path coefficients \(a_0,b_0\)
and the single \(D\) coefficients are invariant up to the scalar
change of bases of a minimal isomorphism. This follows by reducing
the chain-map identity modulo paths of length at least two. In the
cone, single-\(s\) maps consist of two shifted copies of their maps
on \(Y\). Each single-\(D\) map likewise has two copies, with an
extra identity from the first to the second. For \(P\) the extra
block is \(b_0a_0=0\), by the \(s^2\) coefficient of \(d^2=0\).

Use the [two-row special complex](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
In \(K(Y)\) each special contributes four straight generators, two
at each end. The rational component contributes two. The path
\(s,D,s\) goes from the left to the right end in each row exactly
for a length-two special. It vanishes on all longer specials and
on the rational component. Hence
\[
           \dim B_\bullet=1+2N,\qquad \operatorname{rank}P=m.
\]
Combining (3) and (4) proves \(\rho_1\rho_2\le1+2N-m\).

## Excluding all stable spans at most four

Suppose the Jones-degree span is at most four. By
[the special pairing formula (3)](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
each length \(2n\) contributes the diagonal block with polynomial
\((1+z^3)\sum_{i=0}^{n-1}z^{2i}\), \(z=xt\), up to a shift.
It has span \(2n+1\), so all specials have length two.
Write \(M=N=m>0\).

On \(B_\bullet\) use the flag
\[
        R=\operatorname{im} b_0\ \subseteq\
        F=\ker a_0\ \subseteq\ B_\bullet,\qquad L=B_\bullet/F .
\]
Choose graded complements to write the space as \(L\oplus U\oplus R\)
with \(U\) representing \(F/R\). Both \(L,R\) have dimension \(M\),
\(U\) has dimension one, and \(P:L\to R\) is an isomorphism.
Indeed in the cone the left ends project to a basis of the quotient
and the right ends span the image. Only the rational pair remains
between them. The cone repeats each flag space twice. In particular
\(V_0\) preserves the flag since this holds in the displayed reduced
curve model (the single loops run vertically at the ends), and the
diagonal blocks in the cone are the original maps. The same holds
for \(C_1\) by the single-\(s\) equations in (2) at order one.

The bidegrees of \(L\) are the starts of the stable blocks, up to a
common translation. To see the relative shifts explicitly, each
length-two special in the cone has its two left ends separated by
\((1,2)\) in \((u,q)\), and its first stable class is the lower
left \(D\) in the arc pairing, of degree \((1,0)\) relative to the
upper left end. Passing from \(Y\) to \(K(Y)\) also repeats every
quotient generator with separation \((1,2)\) up to common shift.
Cancel the common factor \(1+xt\) in the two dimension polynomials.
This gives the assertion without assigning the two copies to
particular curves.

Translate \(j\) so that \(L\) occurs only in levels 0 and 1, of
multiplicities \(\alpha,\beta\). Indeed the blocks have span three.
Then \(R\) occurs in levels 2 and 3. At each occupied start level
the even and odd \(u\) multiplicities coincide by \(S_T=0\) after
cancelling the common factor \(1-t^3\). In particular \(\alpha,\beta\)
are even. We make **no assumption** on the degree of \(U\).

Let \(v_L,v_R\) be the ranks induced by \(V_0\) on \(L,R\).
The \(L\)-to-\(L\) and \(R\)-to-\(R\) blocks of \(C\) can only
have order one. Each goes from the higher of its two levels to the
lower. The corresponding \(V_0\) blocks go the other way and
commute with these maps by (2) at order one on the flag spaces.
Both products on each space are zero because they are supported
on opposite levels. Hence the respective \(C\) ranks are at most
\(\min(\alpha,\beta)-v_L\) and \(\min(\alpha,\beta)-v_R\).

The projection of \(Q|_L\) onto \(R\) is invertible by its leading
term \(P\). Thus (4) applied to cycles in \(L\) gives
\[
 M\le\operatorname{rank}(C|_L)+
         \dim\operatorname{pr}_R(\operatorname{im} C)
   \le 2\min(\alpha,\beta)-v_L-v_R+1.                              \tag{5}
\]
Indeed \(C\) strictly lowers \(j\), so cannot send \(L\) to \(R\).
The single extra generator \(U\) can contribute at most one to
the sum, since \(L\to U\) and \(U\to R\) cannot both occur.
As \(M=\alpha+\beta\) and both counts are even, (5) forces
\(\alpha=\beta\) and \(v_L+v_R\le1\).

### The ordinary differential forces incompatible degrees

Specialize the **ordinary** complex to \(s=0,D_\bullet=1\) at the
straight vertex, discarding the other vertex. The resulting
square-zero matrix \(D_*\) on \(B_\bullet\) has rank \(M\).
Here is a direct geometric justification. Close straight at \(G=1\).
In the marked theory one endpoint has dot 0. Project the other
strand's dot to eigenvalue 1. This discards the cap vertex since
both marked ends then lie on the same closed circle at that
resolution. On the straight vertex it evaluates the other dot at 1,
exactly the specialization above. In the cube use the idempotents
\(X,1+X\) of \(\mathbb F_2[X]/(X^2=X)\). They copy under splitting,
multiply to themselves, and have mixed product zero. Thus edge
colourings separate the complex into subcubes. A crossing with all
edges alike gives a contractible identity direction. In the remaining
states opposite edges at every crossing have opposite colours, so
each component changes colour at every passage. Its starting colour
is prescribed, and the number of passages is even since self crossings
count twice and mixed crossings have even total. This gives exactly
one colouring with a unique compatible smoothing everywhere.
The homology has rank one, proving the rank assertion on the
\(2M+1\) generators.

Deleting the row and column of \(U\) loses at most one rank.
In fact write the matrix in the order \((L\oplus R),U\) as
\(\left(\begin{smallmatrix}E&f\\g&0\end{smallmatrix}\right)\).
The bottom right entry is zero by homological degree. If both \(f,g\)
are nonzero then \(E^2=fg\) implies \(f\) lies in the column space
of \(E\). If either is zero the rank bound is immediate.

An ordinary \(D^k\) arrow increases \(u\) by 1 and \(j\) by \(k\ge1\).
In \(E\) the diagonal blocks therefore have ranks \(v_L,v_R\), and
the only other possible block \(Z\) goes from \(L\) to \(R\).
Write \(I\) for the multiset of homological degrees of \(L\).
Since \(P\) has homological degree 3, the degrees of \(R\) are
\(I+3\). Thus \(Z\) can only send a degree \(i\) to the copy
indexed by \(i-2\). The minimum of each parity in \(I\) cannot
be a source, giving
\[
             M-1\le\operatorname{rank} E
                  \le v_L+v_R+\operatorname{rank} Z
                  \le v_L+v_R+M-2 .
\]
Consequently \(v_L+v_R=1\) and \(\operatorname{rank}Z=M-2\).

Now equality is necessary throughout (5). On the side with zero
\(v\), the order-one scalar map must be an isomorphism from its
higher level to its lower level. This decreases \(u\) by 1.
As \(P\) identifies the two sides up to shift, \(I\) is therefore
\(I_0\sqcup(I_0+1)\), where \(I_0\) is the degree multiset of
the lower level of \(L\). The multiset \(I_0\) contains both parities.

But rank \(M-2\) means that on each parity the entries of \(I\)
form a single step-two progression with multiplicity one. Indeed
the rank on one parity is bounded by the sum of the minima of
successive multiplicities. The deficit is the sum of positive
increases in multiplicity starting from zero, at least one per
nonempty parity. Equality allows just one increase of one.
The smallest element of \(I_0\) and its successor in \(I_0+1\)
start the two progressions. They have equal sizes by parity balance,
so their union is a consecutive interval without repetition.
Its decomposition into adjacent pairs is unique, by removing
the lowest pair repeatedly. All lower members then have the same
parity, contradicting balance in \(I_0\). This proves the span bound.

## Testing the longer formal models

Now take specifically \(Y_n=A\oplus qF_n\oplus qh F_n\), \(n\ge2\),
where \(A\) is the isolated straight vertex at \((0,0)\) and
\(F_n\) the [symmetrically graded special complex](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
This assumption fixes the full Bar–Natan complex. A stable dimension
polynomial alone need not supply it.

The scalar space has nine generators. In addition to \(A\) write
\(L_{ab},R_{ab}\) for the left and right ends in copy \(a=0,1\)
and row \(b=0,1\) from top to bottom. Their \((u,j)\) are
\[
 L_{ab}=(-n-1+a+b,-n+b),\qquad R_{ab}=(n+a+b,n+b).
\]
Here \(V_0\) carries each top to the corresponding bottom and
vanishes otherwise. Scalar arrows within the left set or within
the right set could only reverse those same pairs. Their coefficients
vanish by \(C_1V_0+V_0C_1=0\) evaluated on each top and projected
back to it. The remaining possibilities from
\(\Delta u=1-2i,\ \Delta j=-i,\ i\ge1\) are

| \(n\) | Possible scalar entries before further relations |
| --- | --- |
| 2 | \(A\to L_{11},\ A\to L_{00},\ R_{10}\to A,\ R_{10}\to L_{01}\) |
| 3 | \(A\to L_{01}\) |
| \(\ge4\) | none |

For example \(u-2j\) increases by one. Its values on the left
are \(n-1+a-b\), and on the right \(-n+a-b\). Equating the
difference to one with \(j\) decreasing gives the table.
For \(n=2\), the order-one arrow from \(A\) to \(L_{11}\)
is forbidden since \(C_1\) preserves \(\ker a_0\). Thus \(C_1=0\)
and \(C_2\) commutes with \(V_0\) by (2). This rules out
\(A\to L_{00}\), since \(A\) is killed by \(V_0\) but \(L_{00}\)
is not. Only one possible source remains.

By (3) the rank product is 7 or 9, necessarily 9 for \(n\ge4\).
The only factorization to exclude with both factors greater than one
is \(3\cdot3\). In this case \(C=0\). In \(\ell=u-q\) the nine
generators have polynomial
\[
             1+(y^{n-1}+y^{-n})(1+y)(1+y^{-1}).
\]
Its span is \(2n+1\ge5\), with both extreme coefficients one and
their neighbours two. It cannot be the product of two nonnegative
Laurent polynomials each of coefficient sum three. Indeed each
factor, translated to start in degree zero, must have three distinct
terms of coefficient one since both extremes are one. The second
coefficient of the product requires each middle term at degree one.
The penultimate coefficient requires each middle term one below the
top. Both spans would then be two.

It follows that one reduced rank is one. This detects the unknot
over \(\mathbb F_2\) by the universal coefficient inequality and
[Kronheimer and Mrowka, Corollary 1.3, Proposition 1.4 and the
argument between them](https://arxiv.org/pdf/1005.4346), which give
rational rank greater than one for any nontrivial knot.
The other component has the stated larger rank.

## Why the deformation by itself does not finish the problem

For each \(n\ge2\) one can actually equip \(Y_n\) with a formal
differential satisfying (1) and giving a zero-differential sum
of nine straight vertices after splitting at \(G=0\). This checks
the algebraic limit of the preceding test. It gives no component
knot realizing the required graded distribution.

Keep \(A\) unchanged. On each \(F_n\) number columns from 0 to
\(2n+1\), including the ends. Use \(\partial=d+p+w\).

* In each row \(p\) reverses the interior \(D\) arrows with label 1.
* The map \(w\) sends upper column \(i\) to lower column \(i-2\)
  for \(2\le i\le2n+1\). Its label is \(s\) for \(i=2,2n+1\)
  and 1 otherwise.

Both have degree \((-1,-2)\). The identity \(dp+pd=D_\circ\)
follows from the disjoint interior pairs. In \(dw+wd\) the
horizontal arrows two columns apart have matching labels away
from the ends. At columns 2 and \(2n\) the two composites both
give \(s^2\), and the outside terms are \(Ds\) or \(sD\).
Vertical arrows have no composites with \(w\). Thus \(dw+wd=0\).
Also \(p^2=w^2=0\), and \(pw=wp\) since the only nonzero
composites start in even upper columns from 4 to \(2n\) and
end three columns earlier in the lower row. This proves (1).

In the notation of (2)–(4) we have \(C=W=0,\ H=H_0\).
The composite \(bHa\) sends each upper end to the lower end
on the same side. At the left it goes via upper columns 1 and 2,
and at the right via lower columns \(2n-1\) and \(2n\).
There is no horizontal path across since \(2n>2\).
Consequently \(bHa=V\) and \(Q=0\).

To check the whole split limit, work at \(G=0\). The column
\((1,sHa)^{\mathsf T}\) and row \((1,sbH)\) give inclusion
from and projection to the zero-differential straight generators,
by (2), \(C=Q=0\) and \(s^3=0\). Their composite there is the
identity since \(H^2=0\). The complementary summand reduces
modulo \(s\) to the complex on \(\circ\) with contraction \(H\).
To lift
this contraction, sandwich the map \(H\) on those generators by
the complementary projection, obtaining \(J\). On the complement
\(\partial J+J\partial\) is the identity modulo \(s\), hence
invertible, and commutes with \(\partial\) by central curvature.
Composing \(J\) with this inverse contracts the complement.
In particular the length-two obstruction cannot be extended to
these length-four and longer models using (1) and a formal split
limit alone.

## Remaining geometric question

Does a preferred quotient tangle realize nonzero stable homology
of span at least five with zero Euler polynomial? The split test
restricts both the reduced curves and possible Bar–Natan complexes
lifting them. For the length-four model \(Y_2\) this test gives the two
rank pairs \(\{1,7\}\) and \(\{1,9\}\). The [graded splitting
argument](GRADED_WATSON.md) excludes both and all longer \(Y_n\).
Whether other balanced configurations are realized remains open.

These are internal written arguments without independent or external
review or formal verification. No crossing-number search is used.
