# Integral rigidity at a visible four-braid crossing

Let \(L\in B_4\) have writhe \(u=0,\pm2\), and let \(X\) be a
positive half twist along an arc \(\alpha\) of the four-punctured
disk. Assume \(LX\) and \(LX^{-1}\) both close to knots with Jones
polynomial 1. Use the [four-braid conventions](FOUR_BRAID_UNKNOTTING_ONE.md)
and write
\[
 n(L)=\operatorname{tr}N(L)(-1),\qquad
 \rho=|n(LX)-n(L)|=\tfrac12|n(LX)-n(LX^{-1})|.
\]
The second equality follows from the trace of a transvection.

**Detection theorem.** Both closures are unknots in each of the
following cases.

* \(\rho\le1\).
* \(u=0,\ \rho=2\), by the [centralizer and Pell argument](FOUR_BRAID_PELL.md).
* The ordered pair \(X,LXL^{-1}\) is simultaneously conjugate to
  \[
                          A,\quad B^b C B^{-b}                    \tag{6}
  \]
  for some integer \(b\).

At \(u=2,\rho=2,n(L)=-14\) the [integral orbit test](#an-integral-orbit-test-at-trace-minus-fourteen)
also gives detection whenever the lower left entry of the plane
isometry vanishes or has Laurent span at most six. The
[image obstruction](FOUR_BRAID_BURAU_IMAGE.md) rules out the
exceptional sign, and the [coefficient bound](FOUR_BRAID_SPAN_SIX.md)
classifies the next two spans.

The geometric case includes disjoint arcs, arcs with disjoint interiors and one
common endpoint, and arcs with four distinct endpoints and one
interior intersection. The last configuration is (6) with \(b=2\).
Indeed the full twist on the middle two points takes the right
arc across the left one once. Conversely the two arcs form an
embedded tree with one four-valent vertex. Its alternating ends
give a unique oriented neighborhood up to homeomorphism with the
arcs unoriented, and the identification extends over the annular
complement. The adjacent case is \(b=1\), by the same neighborhood
argument with three points and a fourth point outside. For disjoint
arcs use two neighborhoods and \(b=0\).

There is no bound on \(|b|\) in (6). In particular the theorem
reaches hyperbolic smoothing folds of unbounded trace. Its hypothesis
concerns the **pair of arcs**, without assuming a form for \(L\)
itself. The proof uses the generic faithfulness theorem of
[Bharathram, Birman and Brendle, v2](https://arxiv.org/pdf/2607.05283v2),
with the [change of basis](FOUR_BRAID_UNKNOTTING_ONE.md#lifting-matrix-relations)
already given. The determinant obstruction below uses no faithfulness.

## Why the determinant cannot force triviality

The [integral adjugate formula (4)](FOUR_BRAID_UNKNOTTING_ONE.md#the-integral-adjugate)
holds on actual essential unknotting crossings. For \(j\ge2\) take
\[
 W=(AC)^j,\quad E=A^{-1}BC,\quad L=W^{-1}EW B^{-1},\quad X=B.
\]
Then \(LB\) is conjugate to \(E\) and destabilizes to the unknot.
Both closures are knots since the two permutations coincide. With
\(p=(-t)^j,\ P=1+t,\ D=P(1+t^2)\), direct multiplication gives
\[
\begin{gathered}
 \det(I-M(L))=0,\qquad
 \det(I-M(LB))=D/t,\qquad \det(I-M(LB^{-1}))=D/t^2,\\
 w=\left(t^2(p-1)/P,\ 1,\ -(pt+1)/P\right),\qquad
 n(L)=2+(2j+1)^2,\\
 V_{\widehat{LB^{-1}}}-1=
 -\frac{(p-1)(p+t)(t-1)(pt+1)(pt^2-1)(t^2+t+1)}
 {p^2 t^3 P^3}.
\end{gathered}
\]
To reproduce the product, replace \(M(A^j)\) by
\(I+(p-1)(I-M(A))/P\), and likewise for \(C\).
In the fold \(W=A^{2j}\), so substitute \(p^2\) for the eigenvalue.
Use \(p^{-1}\) for the inverse powers and the
[closure trace](FOUR_BRAID_WRITHE_FIVE.md#a-necessary-trace-equation).
For the integer trace use \(A^{2j}=I+2j E_{12}\) at \(-1\).
The row has \(wq=1\) for \(q=e_2\), and the column \(Jq\) in (4)
has middle entry \(P\) and value \((2j+1)(1,0,1)^t\) at \(-1\).
Thus the common scalar is a unit. Every displayed Jones difference
is nonzero, proving that the change is essential.

Even fixing the entire fold to that of a trivial pair can fail.
Keep \(E,X\) but use \(W=A^{-3}CB^{-1}C^3 B^{-1}A\) and
\(L=W^{-1}EW B\). Now \(LB^{-1}\) unknots and the determinants
for \(L,LB,LB^{-1}\) are \(0,D,D/t\). At \(-1\) the folded matrices
for \(B^{-1}LB\) and \(AB^{-2}CB^2\) are both
\(\left(\begin{smallmatrix}-5&4\\-4&3\end{smallmatrix}\right)\).
The writhe is 2 in both cases so the folds coincide by the
[central kernel calculation](FOUR_BRAID_UNKNOTTING_ONE.md#from-the-two-skein-values-to-the-folded-smoothing).
This conjugation keeps \(B\) fixed. The comparison braid gives
two unknots by destabilizing on \(C\), whereas \(LB\) here has
traces \(3503/128,-21/2\) at \(t=2\), giving Jones value \(7939/64\).

## The second pairing

Mirror if necessary so \(u=2r\) with \(r=0,1\), exchanging the
two crossing signs. This preserves \(\rho\) and sends \(b\) to
\(-b\) in (6) after taking the positive half twists. Conjugate
\(X\) to \(A\). Write \(q=e_1\) in either dimension,
\(G=(1+t)H\), \(G_2\) its leading two-row and two-column block,
\(c=t+t^{-1}\), \(d=c+1\), \(P=1+t\), and abbreviate \(M=M(L), N=N(L)\).
Use the pairings
\[
                   a=q^*GMq,\qquad a'=q^*G_2Nq .
\]
They satisfy
\[
              d a+a'=P t^{-r},\qquad
              \rho=|a(-1)|=|N_{21}(-1)|.                         \tag{7}
\]
Indeed subtract the weighted Jones traces for \(L\) and \(LX\)
using the reflection formula. The two values are fixed by the
unlink smoothing and unknot polynomials. Compute the difference on
\(A^{u-1} C,B\), where the pairings are \(0,P\) for \(u=0\) and
\(1-t,1+t^2\) for \(u=2\). At \(-1\) use the quotient
\((x,y,z)\mapsto(x-z,y)\), and \(N(A)(-1)=I+E_{12}\).

Conversely, for the two knot closures, the integral factorization
(4) with \(\det(I-M)=0\), the last equality of (5), and (7)
suffice for the two Jones conditions. Indeed (5) recovers the
weighted smoothing trace and (7) the positive neighbor trace.
The skein relation gives the negative neighbor. Thus the outstanding
problem can be posed using just these Laurent equations on genuine
braids. The following consequence uses the integrality of (4).

Put \(p=Mq,\ z=M^{-1}q,\ F_3=\det[q,p,z]\). Then
\[
 F_3\overline{F_3}
 =K(c+2-a\bar a)-c\big(2(c+2)-\bar P a-P\bar a\big).              \tag{8}
\]
In particular the right side, determined by the folded pair alone,
has to be a Laurent norm. To see this, use \(v=\operatorname{adj}(G)w^*\)
from (4). The identity
\(\det[y,Rx,Rz]=\det[\operatorname{adj}(R)y,x,z]\)
with \(R=I-M\) gives \(\det[v,q,z]=-t^{1-r}F_3\).
For \(H\), the squared norm of \(v\) is \(cK\), and
\(\langle q,v\rangle=\langle z,v\rangle=tc\) since
\(wq=wz=1\). Also \(\langle z,q\rangle=a/P\).
Taking the Gram determinant and using \(\det H=c/(c+2)\)
gives (8). This is an identity of rational functions with removable
denominators.

More precisely, the Gram matrix of \((q,p,z)\) itself is fixed by
the folded pair. Besides \(\langle q,p\rangle=a/P\) one needs only
\(\langle z,p\rangle=\langle q,M^2q\rangle\). If
\(T=\operatorname{tr}M\), then
\[
                  M^2=T M-t^u\bar T I+t^u M^{-1}                 \tag{9}
\]
by Cayley–Hamilton and unitarity, and \(T\) follows from (5).
We will compare with explicit unknot pairs. If \(q,p,z\) agree
for two such matrices, (9) gives equality of the matrices when
the three vectors form a basis. Even without that assumption, the
actions agree on \(z,q\), which are independent in all applications
below. On the positive definite arc the common determinant fixes
the remaining one-dimensional isometry, hence equality holds
identically. Generic faithfulness then gives braid equality.

## From small trace changes to actual arcs

First suppose \(\rho=0\) or 1. Put \(h=(AB)^3\) in the fold.
Conjugating by a power of \(A\), we have
\[
            F(L)=B^b h^k A^{u-b-6k},\qquad b=\rho .               \tag{10}
\]
Indeed for lower left entry zero the specialized matrix is a signed
power of \(A\). For lower left entry \(\pm1\), absorb a sign to
get \(-1\) and use a shear to make the upper left entry 1.
The determinant forces the form \(BA^j\) up to sign. Use the
central kernel at \(-1\) and writhe to lift.

The neighbor of writhe one has unit Alexander polynomial by the
[small writhe argument](FOUR_BRAID_UNKNOTTING_ONE.md#which-data-survive-twisting).
For \(b=0\) its fold is \(h^k A^{1-6k}\), so \(k=0,1\) by the
[normal form restrictions](FOUR_BRAID_UNKNOTTING_ONE.md#consequences-for-normal-forms).
For \(b=1\) its fold is \(h^k BA^{-6k}\). If \(k>0\) this is a
mixed form, forcing \(k=1\). If \(k<0\), use \(h B^{-1}=A^2 B A^2\)
to conjugate it to \(h^{k+1}B^{-1} A^{-6k-4}\). This mixed form
forces \(k=-1\).

Write \(x=(1-(-t)^b)/P\). The specialized trace is
\[
                  n(L)=(-1)^k(2-b(u-b-6k)).
\]
For \(b=0\), the square condition (3) and the known trace-two
case leave only \(u=2,k=1\). For \(b=1\) the square condition
leaves \(k=0,-1\) at \(u=0\) and \(k=0,1\) at \(u=2\).
Here and below (10) gives
\[
                 a'=(-t)^{-b}t^{u-3k}(P-tx).                     \tag{11}
\]
Thus (7) gives \(a=0\) for the remaining \(b=0\) case. For
\(b=1\) it gives \(a=1,t,1,t^{-1}\), respectively, in the four
cases just listed.

On the positive definite arc the lines of the reflections for
\(X,LXL^{-1}\) are generated by the unit vectors \(q,p\). When
\(a=0\) they are orthogonal. When \(a\) is a unit the absolute
inner product is \(1/|P|\), just as for \(A,B\). After rephasing,
equality of Gram matrices gives an isometry of the spans extending
to a unitary map. Hence the reflections commute in the first case
and satisfy the braid relation in the second. They are distinct in
both. These are Laurent identities and lift by generic faithfulness.
[Bell–Margalit, v2, Lemmas 4.8 and 4.9 and the following remark](https://arxiv.org/pdf/math/0403145v2#page=12)
give disjoint supporting two-curves or adjacent arcs, respectively.
They lift the half twists to Dehn twists on the branched double
cover and recognize intersection zero or one upstairs. In the
commuting case distinct disjoint two-curves enclose disjoint pairs
of points. Thus we obtain (6) in both cases.

### Intersection numbers and cancellation

There is a useful geometric version for four distinct endpoints.
Let \(I(\alpha,L\alpha)\) be the equivariant intersection of the
two arcs, summing the crossing signs with powers of \(t\) recording
deck shifts in the total-winding cover. Use minimal position. Then
\[
                   a\doteq (1-t) I(\alpha,L\alpha),               \tag{12}
\]
up to a Laurent unit and possibly inverting \(t\) with the deck
convention. In particular \(\rho=2|I(\alpha,L\alpha)(-1)|\).

Here are details of the normalization. In the lifted meridian graph
with edge basis \(f_i\), the boundary sends every \(f_i\) to \(t-1\).
The figure eight following one meridian and the inverse of its
neighbor represents \(f_i-f_{i+1}\) up to a unit. The local Artin
action on the two edges has columns \((1-t,t)^t,(1,0)^t\)
by lifting the words \(x_i x_{i+1}x_i^{-1},x_i\).
In the difference basis \(f_{i+1}-f_i\) the matrices are exactly
\(M\). Thus the figure eights over the two arcs represent \(q,p\)
up to units. By [Bigelow, proof of Theorem 1.4, Figures 1–2](https://arxiv.org/pdf/math/9904100#page=4),
applying the half twist about \(\alpha\) inserts its lifted figure
eight at every transverse crossing with that arc. The coefficient
on \(q\) in \((M(X)-I)p=-a q\) is therefore the signed deck sum
against the second figure eight, up to the lift and orientation.
Its two parallel traversals of \(L\alpha\) are opposite and differ
by one deck shift around an endpoint. Neither endpoint contributes
a crossing. This gives (12).

The [disk argument of Bharathram–Birman–Brendle, §§3–4, Lemma 4.2](https://arxiv.org/pdf/2607.05283v2#page=7)
uses a boundary-to-puncture test arc. For the present two joining
arcs the needed parity implication follows directly. Between
successive crossings along \(L\alpha\), close the segment by the
subarc of \(\alpha\). The change in deck exponent is the signed
number of punctures in this disk, by total winding. If the crossing
sign changes exactly when that number is odd, all terms at \(-1\)
have the same sign. Under this explicit hypothesis the geometric
intersection is \(\rho/2\). In particular \(\rho=2\) gives (6)
with \(b=2\). The parity hypothesis cannot simply be dropped from
this argument. Nor does \(wq=1\) represent a one-crossing Moody
polynomial. The integral fixed row need not come with any embedded
test arc.

### The first remaining trace change

Suppose \(u=2,\rho=2\). The shear argument giving (10) still
works with \(b=2\), since after making the lower left entry
\(-2\) by a sign the upper left entry is odd. The writhe-one
neighbor now folds to \(h^k B^2 A^{-1-6k}\). For \(k\ge0\) the
mixed form forces \(k=0,1\). For \(k<0\), use \(h=B^2 A B^2 A\)
to write the fold cyclically as \(h^{k+1}B^{-2}A^{-3-6k}\).
This forces \(k=-1\), giving \(n(L)=10\), contrary to (3).
At \(k=0\) the trace is 2. So beyond the known cases we need only
consider
\[
           F(L)=B^2 h A^{-6},\qquad n(L)=-14,\qquad
           a=(t-1)/t^2
\]
by (7) and (11). The crossing transposition joins the two cycles
of the smoothing permutation, since its product with that
permutation is a four-cycle. Modulo two \(N(-1)=I\) here, so the
smoothing cannot have cycle lengths \(3,1\). Indeed the map on
permutations is the action of \(S_4\) on the three partitions
into pairs, as is seen on the generators, and a three-cycle acts
nontrivially. With lengths \(2,2\), the two arcs have distinct
endpoints. Thus (12) is a unit after dividing out \(1-t\).
Unless the arcs intersect once, they must intersect at least
three times with opposite signs in some common deck, violating
the disk parity condition. This is a specific cancellation
problem even before considering larger \(\rho\).

## The fold in the geometric case

Assume (6). For \(|b|=1,2\) we may take \(b>0\) by the neighborhood
arguments above, and at \(u=0\) we may take \(b\ge0\) by mirroring.
Now (10) holds with this \(b\) without any size restriction. Indeed
\(B^b\Delta\), with \(\Delta=(ACB)^2\), conjugates \(A\) to the
required twist. The remaining right factor centralizes \(A\), so its
fold lies in \(\langle h,A\rangle\) by the centralizer of the
transvection at \(-1\). Also
\[
           p=\lambda(0,x,1)^t,\qquad a=-\lambda x
\]
since \(M(B^b)e_3=(0,x,1)^t\), and \(\lambda\) is a Laurent unit
by invertibility over the ring. In particular \(\rho=|b|\).

For \(b=0\), (7) and (11) give \(k=r\). Otherwise put \(y=(-t)^b\)
and \(m=k-r\). Multiplying (7) by \(P t^{r-1}\), using
\(P^2=t(d+1)\), and dividing by \(d\) yields
\[
       -\lambda t^{r-1}(1-y)=1+\frac{1-t^{-3m}}{d}-t^{-3m}/y.    \tag{13}
\]
The fraction on the right has \(2|m|\) distinct monomials, none
constant, by \(t d(1-t)=1-t^3\). Thus \(|m|\le1\).
For \(m=1\) the first three terms after expansion are
\(1+t^{-1}-t^{-2}\), requiring cancellation by
\((-1)^b t^{-3-b}\), possible only at \(b=-1,-2\).
For \(m=-1\) inversion of the variable gives \(b=1,2\).
At \(u=2\) these exceptions give \(n(L)=1,2\), already
[settled](FOUR_BRAID_UNKNOTTING_ONE.md#a-rigidity-theorem-for-a-visible-crossing).
At \(u=0\) replace \(L\) by its inverse. This exchanges the
neighbors up to inversion and conjugation, preserving unknot closure.
The ordered arcs are equivalent to the original pair in reverse
order, so can again be put in position \(b=1,2\). The signed trace
change \(N_{21}(-1)=(-1)^{k+1} b\) reverses, forcing \(k=0\).
Thus henceforth
\[
            k=r,\qquad \lambda=t^{1-r}/y\ \ (b\ne0).             \tag{14}
\]

Compare with
\[
 X_0=B,\qquad L_0=A^{u-1} B^{b+u} C B^{-b-u}.
\]
Both neighbors destabilize on \(C\), then reduce to the two-letter
unknot. Conjugate by \(B^{1-u}A^{1-u}\), writing the result as
\(A,L_*\) in crossing-first order. Multiplication gives
\[
 L_*= B^b\Delta h^{r-1} A^{1-b-2u} f_0,\qquad
 f_0=\begin{cases}(hCh^{-1})^{-1}&u=0,\\ C^{-1}&u=2.\end{cases}   \tag{15}
\]
Here \(h=(AB)^3\) on the first three strands. For instance one can
check the identity on the generic matrices by replacing \(B^b,A^{-b}\)
by \(I+x(B-I), I-(x/y)(A-I)\) and using faithfulness.
Thus (6), (10) and (14) hold for this model as well. In particular
\(n(L_*)=2+b^2\) for \(u=0\) and \(2-(b+2)^2\) for \(u=2\).

## The remaining coordinate

Use a star subscript for the model. For \(b=0\) the \(u=0\) case
has trace two. At \(u=2\) we have \(p_* =z_*=e_3\) by multiplication.
Equality of Gram matrices on the positive definite arc gives \(p=z\).
Then \(p=\lambda e_3\) with \(\lambda(-1)=1\) since
\(N(-1)q=-q\) in the quotient. Thus \(\lambda=(-t)^j\).
Conjugation by \(A^j\) makes \(p=z=e_3\), giving equality as
explained after (9).

Suppose now \(b\ne0\). Then \(p=p_*\). Put \(F_*=\det[q,p,z_*]\).
The values needed here are
\[
\begin{array}{c|c}
 (u,b)&F_*\\ \hline
 (0,1)&-t^2\\
 (2,b)&-t^{-2b-1} [b][b+2]
\end{array}
\qquad [i]=(1-(-t)^i)/P .
\]
They follow from (15) or the conjugated product. For \(u=2\) the
excluded \(b=-2\) was already normalized to \(2\). All displayed
nonzero determinants have only self-reciprocal prime factors up to
units, since the nonunit factors are cyclotomic. Equation (8)
therefore gives \(F_3=\epsilon t^j F_*\), \(\epsilon=\pm1\).

To determine the phase, observe that \(z-z_*\) is orthogonal to
both \(q,p\). The determinant of the \(G\)-pairing on this plane is
\[
                      t(c+2-[b]\overline{[b]}).
\]
Suppose at a nonzero specialization this vanishes while \(G\)
is nonsingular and \(F_*\ne0\). Then the phase must equal 1. Indeed
\(q,p\) remain independent, so the common kernel of the two pairing
rows is a line contained in their span. Thus \(z-z_*\) contributes
zero to the determinant there.

* For \(b=1\) use a primitive cube root of unity. This gives
  \(\epsilon=1,\ j=3i\). Let \(h'=C^{-1}hC\).
  Since \(C^{-1}BC=BCB^{-1}\), this element centralizes both
  twists and acts by \(t^3\) on their two lines. Conjugation
  by \((h')^i\) acts on the triple by \(t^{-3i}M(h')^i\),
  fixing \(q,p\) and multiplying the determinant by \(t^{-3i}\).
* For \(b=2,\ u=2\) the plane determinant equals \(2tc\).
  Reduce instead over \(\mathbb F_2(t)\), where the same argument
  applies since \(G\) is invertible and \(F_*\) remains nonzero.
  This forces \(j=0\). To remove a negative sign, put
  \(s=(1,P,1)^t\), orthogonal to \(q,p\). In the basis
  \([q,p,s]\) the matrix of \(A^{-1} C^{-1} B^{-1} A^{-2} B^{-1}\)
  is \(-t^{-2}\operatorname{diag}(1,1,-1)\) by multiplication.
  Its conjugation fixes \(q,p\) in the triple and negates \(F_3\).
* For \(n=|b|\ge3,\ u=2\) the plane determinant has a nonzero
  root \(t_0\) off the unit circle. For odd \(n\), the bracket
  \(c+2-[b]\overline{[b]}\) is positive at 1 and negative for
  large positive \(t\), since the product has leading term
  \(t^{n-1}\). For even \(n\), multiply the bracket by \(c+2\)
  to obtain
  \[
                   (c+2)^2-2+P_n(c),\qquad
                   P_n(t+t^{-1})=t^n+t^{-n}.
  \]
  The recurrence \(P_{j+1}=cP_j-P_{j-1}\) starting at \(2,c\)
  shows this is monic of degree \(n\) with no term of degree
  \(n-1\). Its roots sum to zero and include \(-2\). None
  lies in \((0,2]\), where \(P_n(c)\ge-2\). Thus some root
  lies outside \([-2,2]\), yielding the required \(t_0\).
  In both cases \(D\) and \(F_*\) are nonzero there, so
  \(\epsilon t_0^j=1\) forces \(\epsilon=1,j=0\).

In each case \(F_3=F_*\) now holds identically, and \(z-z_*\)
lies both in the plane and in its orthogonal complement. Since the
plane is generically nondegenerate, \(z=z_*\). This proves the
claim in these cases by (9).

## Writhe zero and many intersections

It remains in (6) to handle \(u=0,b\ge2\). The determinants in the
previous argument can now have nonreciprocal factors. Instead we
use the reduced word in the centralizer of \(A\). Write \(Y=C\),
\(Z=hCh^{-1}\). By the [fixed subgroup description](FOUR_BRAID_UNKNOTTING_ONE.md#the-case-of-folded-smoothing-trace-one)
and (10), (14), write
\[
           L=B^b\Delta h^{-1} A^j f(Y,Z),\qquad
           j+\operatorname{exp} f=-b .
\]
In fact \(j=1-b\) since \(M(\Delta)e_1=-t^3 e_3\) gives
\(\lambda=-(-t)^j\). Thus \(\operatorname{exp} f=-1\).

Write braids also for their matrices. The columns of
\(V=[e_3,h e_3/t]\) are the two unit reflecting vectors of overlap
\(\ell=c-1\), both orthogonal to \(q\). Put \(R=(t-1)(t^4-1)\).
Direct multiplication gives
\[
 E=\frac{P}{x} V^* H B^b\Delta h^{-1} V
    =\begin{pmatrix}1&t^2\\ (x-R)/(t^2x)&1\end{pmatrix}.
\]
The word \(f\) has alternating nonzero power blocks with letters
\(i_j\in\{Y,Z\}\) and exponents \(a_j\). Equate traces with (15),
subtract the term for \(f=1\), and scale by \(P/x\). Expanding
each power as identity plus \(((-t)^{a_j}-1)\) times its line
projection gives
\[
 \sum_{\varnothing\ne S}
 E_{i_{\max S},i_{\min S}}\ \ell^{c(S)}
             \prod_{j\in S}((-t)^{a_j}-1)=(-t)^{-1}-1.
\]
Here \(c(S)\) counts changes between successive selected letters.
The endpoint factor uses \(A^j V=V\), and the right side uses the
diagonal entry for \(f_0=Z^{-1}\).

For \(b\ge3\) the lower left entry has order 0 at zero and upper
degree at most 1 at infinity, since \(x=1-t+t^2+O(t^3)\) and
\(\deg x=b-1\). For \(b=2\) that entry is \(t^2\).
Suppose there are at least two blocks. The full term has strictly
more changes than any proper sublist. If its entry of \(E\) has
order zero, it gives the unique lowest order, since \(\ell\)
has order \(-1\) and each selected factor has nonpositive order.
That order is below \(-1\), since some exponent is negative.
Otherwise the full term has entry \(t^2\) of maximal upper degree.
It then gives a unique highest degree above zero by the same
argument at infinity. Both contradict the right side.

Thus \(f=Z^{-1}\) or \(Y^{-1}\). The former gives (15).
For the latter, conjugate \(A B^b C^{-1}B^{-b}, B\) by
\(B^{-1}A^{-1}\). This gives \(B^b\Delta h^{-1}A^{1-b}Y^{-1}, A\)
by the same multiplication as in (15). Both neighbors again
destabilize to unknots. This completes the geometric case.

## An integral orbit test at trace minus fourteen

Take \(u=2,\rho=2,n(L)=-14\) under the opening hypotheses. Use
\(X=B\) and the model
\[
             L_0=A B^4 C B^{-4},\qquad
             N(L_0)(-1)=\begin{pmatrix}-11&-2\\-16&-3\end{pmatrix}.
\]
Conjugate by a power of \(B\) so \(F(L)=F(L_0)\). Indeed in the
\(A\) coordinates both have fold \(B^2 h A^{-6}\) up to a power
of \(A\) acting by conjugation, by (10) and the trace. In \(B\)
coordinates the upper right entry is \(-2\), so the power matching
the folded matrices is unique.

Use \(q=e_2\) and \(S,Y,Z\) from the
[orthogonal plane calculation](FOUR_BRAID_PELL.md#a-word-and-the-action-on-the-plane).
With \(M=M(L)\), define
\[
 K=[q,Mq,M^{-1}q],\quad U=KK_0^{-1},\qquad
 S^{-1}US=\operatorname{diag}(1,R).
\]
Here \(K_0\) is the corresponding matrix for \(L_0\), with determinant
\(-(t-1)^2(t^2+1)/t^6\). The Gram argument at (9) gives a unique
isometry fixing \(q\) and conjugating \(M(L_0)\) to \(M\), namely
\(U\). Thus the block form holds. The
[pole argument](FOUR_BRAID_PELL.md#the-remaining-isometry) gives
\(R\in\mathrm{GL}_2(\mathbb Z[t^{\pm1}])\) preserving
\(\operatorname{diag}(1,c)\). The possible double pole at 1 is
excluded by the same leading vector argument as a simple pole.
In particular \(U\) is Laurent integral as well, since the only
possible extra denominator from \(S^{-1}\) is \(1+t\) and
\(K_0^{-1}\) is regular there. Since the last two columns of
\(S(-1)\) sum to \(-q\) and are independent,
\(R(-1)(1,1)^t=(1,1)^t\).

**Criterion.** The two arcs intersect once in minimal position if
and only if \(R\) belongs projectively to \(\langle Y,Z\rangle\).
In that case both closures are unknots. This holds in particular
if \(R_{21}=0\) or its Laurent span is at most six for an actual braid.
The proof below treats spans through four, with the last exclusion
by the [image obstruction](FOUR_BRAID_BURAU_IMAGE.md).
[Spans five and six](FOUR_BRAID_SPAN_SIX.md) use the same obstruction.

Indeed one intersection gives (6) with \(b=2\). The proof of
(14)–(15) and the phase correction then give simultaneous braid
conjugacy to precisely \(L_0,B\). Conversely that conjugacy gives
one intersection. A braid conjugator centralizes \(B\) and after
rescaling to fix \(q\) must equal \(U\), so the projective condition
is necessary by the plane calculation. If it holds, lift the word
and rescale to fix \(q\). The two plane actions differ by a Laurent
unit since both are Laurent invertible. They both fix \((1,1)^t\)
at \(-1\), so that unit is \((-t)^j\), realized after rescaling
by \(B^{-j}\). Faithfulness now gives the braid conjugacy.

### Reading the word

Set \(D_0=\operatorname{diag}(1+t,1)\). For a matrix \(R\) let
\(s(R)\) be the largest upper degree minus the smallest order at
zero over the nonzero entries of \(D_0^{-1}RD_0\). For any reduced
word
\[
                 Y^{j_0} ZY^{j_1}\cdots ZY^{j_a},
                 \qquad j_i\ne0\quad(0<i<a)
\]
we have \(s=2a+\sum |j_i|\). With \(a>0\) every entry is nonzero
and the difference of the two row maxima of upper degree is
\(j_0\). Indeed all four entries of \(D_0^{-1}ZD_0\) have upper
degree 1 and order \(-1\). For fixed endpoints the interior choice
at each power of \(Y\) is unique at either extreme. Taking extrema
over the endpoints gives the formula. Scalar Laurent units do not
affect the test. For a diagonal matrix check for a projective
power of \(Y\) directly. Otherwise require four nonzero entries,
recover \(j_0\) and replace \(R\) by \(ZY^{-j_0}R\), requiring a
drop of \(2+|j_0|\) in \(s\). This terminates, and reversing
successful steps recovers a word.

### The first possible failure

Write the first column as \((f,g)^t\). At \(-1\) the isometry fixes
a nonisotropic vector, so it is \(I\) or the reflection \(-Z(-1)\)
fixing that vector. Thus \(g(-1)=0,-2\). The equation
\[
                       f\bar f+c g\bar g=1
\]
gives \(g(1)=0\) by integrality. If \(g=0\) the diagonal criterion
holds since the diagonal entries are units with value 1 at \(-1\).
Otherwise write \(g=t^m(t-1)H_0(t)\) with \(H_0\) a polynomial of
nonzero constant term. On the unit circle for \(0<c<2\),
\[
                  c(2-c)|H_0|^2\le1,\qquad |H_0(-1)|\le1 .
\]
Suppose the span of \(g\) is at most four, so \(\deg H_0\le3\).
At a primitive sixth root the first bound gives the remainder of
\(H_0\) modulo \(\Phi=t^2-t+1\) as \(0,\pm1,\pm t,\pm(t-1)\),
by the norm \(a^2+ab+b^2\) of \(a+bt\).
Since \(\Phi(-1)=3\), the bound at \(-1\) forces
\[
              H_0=k(t^3+1)+r,\qquad r=0,\ \pm1,\ \pm t,\ \pm t^2 .
\]
Indeed in the quotient \(kt+l\) one needs \(l=k\) except for
remainder \(\pm(t-1)\), when \(l=k\pm1\).

For \(r=0\) take \(c=1/2\), where \(|t^3+1|^2=5/8\), giving
\(|k|=1\). For \(r=\pm1\) the same test gives
\(1+5k(k\pm1)/8\le4/3\), forcing \(k=0\) since the constant
term cannot vanish. For \(r=\pm t,\pm t^2\) the cross term is
\(\pm k(c+2)(c-1)\). Choose \(c=1/2\) or \(3/2\) to make it
positive for \(k\ne0\), already violating the bound. Thus
\(H_0=\pm1\) or \(\pm(t^3+1)\).

In the first case \(f\bar f=(1-c)^2\), so \(f\) is associated to
\(1-c\). The first column agrees with that of \(-Z\) up to powers
of \(-t\) in each row, since both agree at \(-1\). Adjust by a
common scalar and a left power of \(Y\). The remaining right factor
fixes the first basis vector and at \(-1\) fixes \((1,1)^t\), hence
is a projective power of \(Y\). This proves the claimed span bound.

In the second case the span is four. The norm of \(f\) is the norm
of \(1-(1+t)(1-c)^2\), the upper left entry of \(ZYZ\).
Its numerator up to units is \(t^5-t^4+t^3-t+1\), irreducible
modulo two by testing the linear factors and \(t^2+t+1\).
Thus \(f\) is associated to this entry or its reciprocal, the
entry for \(ZY^{-1}Z\). The lower left entry of \(ZYZ\) is
\((t-1)(t^3+1)/t^2\), and that of \(ZY^{-1}Z\) is its associate.
Both vanish at \(-1\), leaving the relative sign undetermined.
The same adjustment as before now gives, up to left and right
powers of \(Y\) and a scalar, just
\[
      ZY^{\pm1}Z\quad\text{or}\quad E ZY^{\pm1}Z E,\qquad
                         E=\operatorname{diag}(1,-1).
\]
The latter fail the test. For \(R_0=E ZYZ E\), the degree formula
on the entries gives \(s(R_0)=5\) and \(j_0=0\), but
\(s(ZR_0)=7\). The other sign gives its inverse.

### A matrix obstruction

The distinction between integral isometries and braid conjugators
also occurs in [Lee, Theorem 1.2 and its proof](https://arxiv.org/pdf/2412.11853v2#page=16),
which uses a sign involution to construct a nonimage element in
a generator centralizer assuming faithfulness. Here the failed
sign above gives a direct example adapted to the two Jones traces.
Set
\[
       R_* = (-t)^{14}Y^{-35}R_0,\qquad
       U_*=S\operatorname{diag}(1,R_*)S^{-1},\qquad
       M_* = U_* M(L_0) U_*^{-1}.
\]
Indeed \(R_0(-1)=I\), so the pole of \(S^{-1}\) cancels. The powers
make \(U_*(1)=U_*(-1)=I\) by multiplication. Thus \(U_*\) is an
integral isometry of determinant \(t^{-6}\) fixing \(q\), and
\(M_*\) has the same permutation specialization and quotient at
\(-1\) as the model. With \(N=N(L_0)\), all determinants, the
weighted Jones traces and (4), (5), (7) hold by simultaneous
conjugation. Yet no braid centralizing \(B\) conjugates the model
to \(M_*\), by uniqueness and the failed test. In fact **no braid realizes \(M_*\)**.
The [two fold comparisons](FOUR_BRAID_BURAU_IMAGE.md#comparing-the-fold-at-even-orders)
exclude the entire sign family including all left and right powers
of \(Y\) and admissible scalars. At \(-1\) the sign block contributes
a folded shear of exponent 49, but at \(t=-\exp(2\pi i/10)\)
its braid lift contributes just one. This proves detection at span
four. In contrast the [simultaneous finite tests](FOUR_BRAID_FINITE_IMAGES.md#the-sign-family-passes-every-finite-first-order-test)
all pass, even with first derivatives.

## Remaining obligation

The full determinant only controls the fixed lines. The Jones
equations also control the Gram matrix of the crossing and its
two images. For general \(\rho\) it remains to recognize which
such triples come from a braid, or to obtain a different obstruction
to an essential change. In particular with \(|u|=2,\rho=2\),
a monomial equivariant intersection with cancellation need not be
covered by the parity proof. At trace \(-14\) the lower left
entry must now have span at least seven in a counterexample.
Higher span isometries outside the word group remain, including
the image question for \(E ZY^{45}Z E\) with diagonal adjustments.
Configurations beyond (6) at larger \(\rho\) also remain.
None of these arguments moves an arbitrary
unknotting disk into a four-braid diagram.

## Exact checks

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_arcs.py
~~~

The [symbolic checks](verify_four_braid_arcs.py) use the
[existing matrices](verify_four_braid_bands.py). They verify both
determinant obstructions, including the first as an identity with
\(p\) indeterminate, the matching fold in the second, the models
with \(y=(-t)^b\) indeterminate, the two phase corrections, the
Gram norms on the models, the projection table, and the frame,
sign and specialization calculations at trace minus fourteen. Internal replay
passed. The geometric deductions and degree comparison are written
arguments. There is no independent replay, formal verification or
external review.
