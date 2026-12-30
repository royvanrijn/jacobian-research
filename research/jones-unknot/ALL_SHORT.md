# The splitting number when every special is short

Assume positive Watson rank and zero integer Watson Euler polynomial
for a [preferred quotient](WATSON_ENDPOINTS.md). Work over
\(\mathbb F_2\). Suppose every special has length two. At rank
sixteen let \(b,k\) be as in the [table of starts](RANK_SIXTEEN.md).
For the straight two-component link \(L\) the following alternatives
are necessary.

* If \(k=1\), the Batson–Seed spectral sequence with distinct weights
  collapses at \(E_2\).
* If \(k=b+1\), there is a nonzero differential on page \(k\) or
  later. In particular **the splitting number is at least \(b+1\)**.

The proof uses the interaction of two maps on the space of left
ends. The reverse saddles give a differential there which must
be acyclic whenever both components are unknots, at **any rank**
with only short specials. The ordinary single-loop map commutes
with its first part. At rank sixteen we determine both maps up to
choice of bases. At the end we give formal models of both families,
including one with the stable dimensions of \(Y_2\), for which the
entire deformed extra summand contracts.

## The scalar differential on left ends

Write products as compositions from right to left. Use the
[curved deformation](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential)
on the minimal ordinary complex before forming the cone. Write
\(C,C'\) for its scalar parts on straight and cap generators, and
\(V,H\) for the corresponding coefficients of \(D\). Use subscripts
for reverse order. Thus \(C_0=C'_0=0\). By the
[endpoint count](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space)
the straight basis consists of the left ends \(X\), one generator
\(U\), and the right ends \(Y=X+(3,2)\) in \((u,j)\).
The ordinary single-\(s\) coefficient \(A\) consists of the two
arrows \(a_0\) into the caps and \(b_0\) out. It has square zero.
There are two cap generators per special and
\(P=b_0H_0a_0\) identifies \(X\) with \(Y\). Hence \(A\) pairs
all generators except \(U\).

We can arrange that **all** terms with positive powers of \(s\)
are exactly \(sA\), without changing the order-zero scalar bases.
Here are details. Ignore the \(D\) paths and first work in order
zero. Eliminate coefficients of \(s^r\) for \(r\ge2\) in increasing
order. Next work in each positive reverse order \(i\) in turn,
starting with \(r=1\). If the coefficient to remove is \(B\), the
coefficient of \(s^{r+1}\) in that order of the square gives
\(AB+BA=0\). Indeed the lower orders now have only scalars and
the order-zero \(sA\). Let \(J\) reverse the pairs of \(A\) and
let \(\pi\) project to \(U\). Then \(AJ+JA=1+\pi\), and
\(\pi B\pi=0\) by its odd homological degree. Consequently
\[
             B=AT+TA,\qquad T=JB+\pi BJ .
\]
Conjugate by \(1+s^{r-1}T\) in order \(i\), meaning that the
correction has bidegree \((-2i,-2i)\) including its label.
Its vertex types are correct since \(J\) switches vertices.
This removes \(B\) without changing earlier coefficients. In order
zero the correction raises generator quantum degree, and in
positive order it lowers homological degree. Both procedures are
finite by bounded degrees. The changes preserve curvature and the
filtration by reverse order. In particular \(V_0,H_0,C_1,C'_1\)
are unchanged.

Now \(a_0 C=C'a_0,\ b_0 C'=Cb_0\), so \(C\) preserves the
flag \(Y\subset Y+\langle U\rangle\). Its quotient on \(X\)
will be denoted by \(S\). Its restriction to \(Y\) is conjugate
to \(S\) via \(b_0 H a_0\). Indeed \(C'H+HC'=1\) and \(b_0a_0=0\).
The leading term \(P\) is an isomorphism between these spaces
and all corrections have smaller \(u\) shift. This identification
shifts \(\ell=u-2j\) by \(-1\).

If the components are unknots then \(S\) is acyclic. To see this,
cancel the internal pairs on \(X,Y\) for the scalar differential,
keeping the flag and grading \(\ell\). By the preceding identification
the remaining outer spaces are \(H(S)\) and its translate by
\(-1\), with just \(U\) in between. Let \(h=\dim H(S)\).
The two parities of \(\ell\) on \(X\) balance by the
[stable Euler condition](ZERO_WATSON_EULER.md#a-knot-filling-restricts-cancellations),
so they also balance on \(H(S)\). If \(h>0\), the remaining map
between the outer spaces has rank at most \(h-2\). In the unshifted
coordinates it raises \(\ell\) by two, hence kills the highest
occupied level of each parity. The maps through \(U\) add at most
one to this rank since their composite must vanish. This leaves
at least three classes, contrary to the
[split limit](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction)
of dimension one. This proves acyclicity.

## The two maps in rank sixteen

Now use the [two unknotted components](BRANCH_FLOER.md) and the
rank-sixteen table. Denote the left ends by
\[
      A_i=(z_i,z_i),\qquad B_i=(z_i+b,z_i),\qquad
      (z_0,z_1,z_2,z_3)=(0,1,k,k+1).
\]
Use a prime for the corresponding right ends. Write \(V_X\)
for \(V_0\) on the quotient \(X\). Both \(V_0\) and \(C_1\) preserve
the flag and induce the same maps on the two outer spaces under
\(P\), by the [single-arrow comparison](RANK_SIXTEEN.md#mixed-lengths)
and the preceding argument. On \(X\),
\[
 V_X^2=S_1^2=0,\qquad V_X S_1=S_1 V_X .
\]
These are coefficients of the square, using \(CV=VC\). The maps
\(V_X,S_1\) respectively increase and decrease \(z\) by one on
the same diagonal. In general \(S_i\) changes \((u,j)\) by
\((1-2i,-i)\). Thus its only possible higher part goes from the
\(B\) to the \(A\) diagonal at order \(b+1\).

For \(k=1\) the first part \(S_1\) must already be acyclic on
each diagonal. Indeed a square-zero acyclic map admits a disjoint
matching by nonzero entries, as in the
[ordinary matching argument](WATSON_ENDPOINTS.md#the-ordinary-matching-and-its-missing-degree)
using \(\ell\) as grading. All four middle entries require partners
at the outside levels. Thus the potential higher arrow \(B_3\to A_0\)
when \(b=1\) cannot be used. The rank on each diagonal is two.
In a basis with \(S_1\) taking one middle element to the bottom
and the top to the other middle element, a commuting \(V_X\)
is either zero or has rank two. Indeed its bottom image lies
in the kernel at the middle, and that coefficient also determines
its middle-to-top map. It cannot vanish on the \(A\) diagonal.
Otherwise \(A_0\) and both middle \(A\)'s could only have \(U\)
as a partner for the ordinary matching, by \(\Delta u=1,\Delta j\ge1\).
Only one end can be left unmatched. Reversing the picture treats
the other diagonal. Thus \(V_X\) also has rank four.

For \(k=b+1\) the complete list of nonzero entries on \(X\) is
\[
 \begin{array}{c|l}
 V_X&A_0\to A_1,\ B_2\to B_3\\
 S_1&B_1\to B_0,\ A_3\to A_2\\
 S_k&B_2\to A_0,\ B_3\to A_1 .
 \end{array}                                                     \tag{1}
\]
First \(A_0,B'_3\) cannot both lack an ordinary matching partner
among the ends. Otherwise one needs \(U\) as partner and the other
is uncovered at \(u(U)\), but their homological degrees are not
adjacent. Their only possible partners among ends are \(A_1,B'_2\),
respectively. Hence at least one displayed single-loop arrow is
present. By mirroring if necessary suppose \(B_2\to B_3\) is
present. Mirroring negates both coordinates, interchanges ends
and reverses arrows, which interchanges the two extreme tests.

Commutation at \(B_3\) rules out \(S_1:B_3\to B_2\). A perfect
matching of \(S\) must now use \(B_3\to A_1\), and \(B_0,A_3\)
force \(B_1\to B_0,A_3\to A_2\). This leaves \(B_2\to A_0\).
These are the only scalar entries. For \(b=1\) the two possible
middle arrows vanish by \(S_1^2=0\). The arrow \(A_1\to A_0\)
vanishes by \(S^2=0\) on \(B_3\). Commutation now excludes
\(V_X:B_0\to B_1,A_2\to A_3\).

Suppose \(V_X:A_0\to A_1\) is absent. The ordinary matching
requires \(u(U)=0\) or \(1\), since \(A_0\) must be uncovered
or matched to \(U\), and a unique lowest \(U\) at \(-1\) would
itself have to be uncovered. We check the possibilities.

* If \(b\ge5\), \(A'_0\) has no available partner. At \(u=2,4\)
  only \(A'_1\) occurs, and its arrow is absent.
* For \(b=1\), both \(A'_0=(3,2)\) and \(A_3=(3,3)\) would need
  \(B_1=(2,1)\). Here the possible single-loop arrow
  \(A'_0\to B_3\) is forbidden by the flag.
* For \(b=3\), \(A'_0\) must pair with \(A_2\), then \(B_0\)
  with \(A'_1\). Evaluate the entire straight differential with
  \(s=0,D=1\), calling the matrix \(F\). In \(F^2\) from
  \(B_1=(4,1)\) to \(A'_1=(4,3)\) the intermediate degree must
  be \(u=3\) or \(5\), since every step changes \(u\) by an odd
  integer at most one. The path through \(B_0\) contributes one,
  by \(S_1\) and the forced ordinary arrow. The path through
  \(A'_0\) is absent by hypothesis. The only other candidate,
  \(A_3=(5,5)\), cannot reach the target because \(\ell\)
  would increase by three, whereas every entry raises it by at
  most one. This contradicts \(F^2=0\).

Thus both extreme arrows are present. For \(b=1\) any middle
single-loop arrows now vanish by \(V_X^2=0\), completing (1).

## The spectral sequence of the straight link

Use [Batson–Seed, Theorems 1.1 and 1.2](https://arxiv.org/pdf/1303.6240#page=2)
with weights 0 and 1. We first compute in the marked reduction.
The unreduced filtered complex is two quantum shifts of this
complex in characteristic two. In fact the sum of derivatives
\(\nu\) on the circle factors commutes with **both** saddle
directions, by the [Frobenius identities](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction).
For the marked dot \(X_*\) we have
\(X_*\nu+\nu X_*=1\). Hence the subcomplex \(X_*C_{\rm link}\)
and its translate by \(\nu\) split the complex, with homogeneous
maps, and the quotient by the subcomplex identifies with the
marked reduction.

Closing the normalized deformation straight at \(G=0\) gives the
reduced filtered complex. Indeed the only mixed crossings are
inside the tangle, and the cancellations to a minimal model and
the above basis changes preserve the quantum filtration, with
order \(i\) lowering quantum degree by \(2i\). A straight generator
has plain and dotted copies \(1,D\), a cap just the copy \(s\).
The relations are \(D=s^2,\ s^3=0\). The ordinary maps pair plain
left ends into caps by \(a_0\) and the complementary caps onto
dotted right ends by \(b_0\). These pairs leave precisely
\[
             \dot X,\quad Y,\quad U,\dot U
\]
on \(E_1\). To check this directly, dotted vectors are cycles.
Each plain right end and \(U\) can be corrected to a cycle by
adding caps, since \(V_0\) takes those vectors into the right
ends by the flag. These cycles and the dotted left ends and
\(\dot U\) are independent modulo boundaries by the two pivot
maps. Relative to \(\dot X\) the list \(Y\) has shift \((3,3)\).

On these representatives the first page differential has
\(\dot X\)-to-\(\dot X\) and \(Y\)-to-\(Y\) blocks \(S_1\).
The block from \(\dot X\) to \(Y\) is zero. Indeed dots kill
all positive paths on these inputs, and the plain right
coordinates can only come from the scalar maps on plain inputs.
The cap corrections cannot produce plain right coordinates.
Thus for \(k=1\) the rank is at least eight, by the two rank-four
blocks. The limit has dimension two since the link splits into
two unknots. This proves collapse at \(E_2\).

For \(k=b+1\), initially omit the two \(U\) coordinates.
On the remaining sixteen coordinates the diagonal blocks have
rank two each. An entry from \(Y\) to \(\dot X\) must increase
the start value \(z\) by two on the same diagonal. For \(k\ge4\)
there is none. For page \(i\) with \(1<i<k\), the differential
has \((\Delta u,\Delta j)=(1-2i,-i)\) and thus increases
\(j-u\) by \(i-1\). No two of the sixteen positions permit that
shift. Consequently the total rank lost in pairs before page
\(k\) is at most \(4+2\) pairs. In detail, at page one choose
a nonzero minor of size the rank with disjoint input and output
coordinates as in the ordinary matching argument. Removing its
rows and columns using exceptional coordinates leaves a nonsingular
minor of size at least the rank minus the number of such coordinates
used, by retaining independent rows and columns. The latter
minor has size at most four. Each later pair requires an exceptional
coordinate still unused. Page by page the unused multiplicities
are exactly the next page dimensions at each bidegree.

For \(k=2\), the first differential preserves each diagonal.
On either stable diagonal its matrix \(B\) omitting the exceptional
positions has rank at most three. On the \(A\) diagonal the
only possible extra rank comes from \(A'_1\to\dot A_3\),
since \(A'_0\to\dot A_2\) lands in the image of the dotted block.
On the \(B\) diagonal it comes from \(B'_0\to\dot B_2\),
since \(B'_1\) already has an independent image in the plain
block. In both cases rank three requires a nonzero square, by
following the extra arrow with \(\dot A_3\to\dot A_2\), or
preceding it by \(B'_1\to B'_0\), respectively.
At most one exceptional position occurs on each diagonal.
Restoring it cannot raise the rank above three. Indeed for a
square-zero extension
\(\left(\begin{smallmatrix}B&f\\g&0\end{smallmatrix}\right)\)
with \(B^2=fg\ne0\), the column \(f\) and row \(g\) are in the
column and row spaces of \(B\). For \(Bx=f\) we have
\(fgx=Bf=0\), so the rank does not increase. If \(B^2=0\),
one of \(f,g\) vanishes. Exceptional positions off the two
diagonals are alone. This again gives rank at most six.

Thus in all cases with \(k=b+1\) the reduced \(E_k\) has dimension
at least six, exceeding the limiting dimension two. Applying the
unreduced splitting bound proves the assertion.

## Formal models for every allowed gap

Here is a construction in the two-vertex quiver, with no assertion
of topological realization. Start with one row
\[
           \bullet\xrightarrow{s}\circ\xrightarrow{D}\circ
                         \xrightarrow{s}\bullet .
\]
For \(m,n\ge1\) form a block \(B(m,n)\) with four such rows,
whose starting degrees are the subset sums of \((1,m)\) and
\((2n-1,n)\) in \((u,j)\), counting the two directions separately.
Use quantum degree \(q=2j\) and the indicated path shifts within
each row. Along the first direction add ordinary \(D^m\) arrows
at the two straight ends only. Along the second direction add
reverse order \(n\) identities backwards at every position.
Also reverse each interior \(D\) by an order-one identity.

The ordinary square vanishes by the path relations. The full square
is \(D_\circ\). Indeed the interior reversals account for this
curvature, the end maps have zero composites with the horizontal
arrows, and maps on independent directions commute in characteristic
two. The whole deformed block contracts by the forward identities
in the second direction, in total grading \(\ell\). In the ordinary
straight specialization \(s=0,D=1\) the first direction pairs
every end. The meridional morphism complex is contractible by
the [row calculation](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).

The ordinary reduced cone of the block is four short specials.
Indeed on a single row the cone's \(G\) map is homotopic to
\(D_\bullet\), by reversing the two \(s\)'s with \(s\) and the
interior \(D\) with the identity. Thus its cone is exactly the
two-row short special up to isomorphism and shift. The extra
\(D^m\) maps between such cones are null-homotopic. They act by
the central \(D_\bullet^m\), and \(D_\bullet\) is null-homotopic
on the two-row special by reversing its two vertical arrows with
identities at **all** columns. This splits off the rows after
taking the cone.

Add a single straight generator with zero differential. For the
eight starts use the following two blocks, where shifts specify
the first start of each block relative to the common origin.
\[
 \begin{array}{c|cc}
 k&\text{first block}&\text{second block}\\ \hline
 1&B(1,1)+(0,0)&B(1,1)+(b,0)\\
 b+1&B(1,k)+(0,0)&B(k,1)+(b,0)
 \end{array}
\]
The starts are precisely \(A_i,B_i\). Their stable dimensions are
\((1+x^b)(1+xt)(1+(xt)^k)(1+(xt)^3)\) up to a monomial,
so the integer Euler polynomial vanishes for odd \(b\).
For \(b=1,k=2\) this gives the dimensions of
[\(Y_2\)](ZERO_WATSON_EULER.md#formal-cancellation-before-geometric-realization)
using eight length-two specials. The construction imposes the
curved square and an actual contraction of all extra deformed
summands over the path algebra. It gives neither a diagram nor
a proof of the other conditions satisfied by geometric tangles.
