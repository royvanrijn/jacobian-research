# Four braids with an unknotting crossing

**Open target.** Does every knot of braid index at most four and
unknotting number one have \(V_K\ne1\)? The following restrictions
and subclass results leave a gap even for some crossings visible on
a braid. Throughout, \(A,B,C\) are the Artin generators of \(B_4\),
\(F:B_4\to B_3\) identifies \(C\) with \(A\), and \(M,N\) are the
three-dimensional and folded two-dimensional matrices in the
[trace formula](FOUR_BRAID_WRITHE_FIVE.md#a-necessary-trace-equation)
with \(z=-t\). Write \(n(\beta)=\operatorname{tr}N(\beta)(-1)\).

* A counterexample has braid index four. Up to mirror its four-braid
  writhe is 1 or 3. Its whole band family has unit HOMFLY-PT polynomial,
  but the braid indices tend to infinity in both directions.
* For **any** four-braid representative of a candidate the folded
  symmetrized Seifert form splits off the original form integrally.
  This gives a signed square test, constrains the
  central power in the folded three-braid, excludes all proper powers
  in the hyperbolic case and leaves only three parabolic possibilities
  up to conjugacy and mirror. The trace-zero case gives an unknot
  using the generic Burau faithfulness theorem cited below.
* **If the changed crossing is visible in the four-braid**, apply
  a different test to its smoothing braid \(L\). The trace difference
  \(|2-n(L)|\) must be a square. The cases \(n(L)=2,1\) force two
  unknots. The [integral and arc tests](FOUR_BRAID_ARC_RIGIDITY.md)
  also give detection when the trace changes by at most one on
  inserting the crossing, by two at smoothing writhe zero, and
  for a family of arc pairs with no
  bound on the hyperbolic trace. The geometric conclusions use the
  same faithfulness input.
* [Long powers in the folding kernel](FOUR_BRAID_BAND_POWERS.md)
  give an explicit class of unknotting-number-one knots with nonunit
  Jones polynomial. They also show that arbitrarily many prescribed
  root-of-unity derivatives, even across the entire band family, can
  miss the obstruction with the full folded braid fixed.

## Which data survive twisting?

Use \(v^{-1}P_+-vP_-=zP_0\) and \(P_U=1\) for the unknot \(U\).
Here \(z\) denotes the skein variable, separate from the matrix notation.
A single crossing change gives a genus-one cobordism to \(U\) by two
oriented saddles, so \(g_4(K)\le1\). Stabilize to four strands if
necessary. The permutation is a four-cycle, so \(w\) is odd. The
ordinary slice-Bennequin bound
\(|w|\le 2g_4+3\) ([Feller, v2, equation (1), p. 2](https://arxiv.org/pdf/2204.05288v2#page=2))
leaves \(1,3,5\) in absolute value. The
[writhe-five obstruction](FOUR_BRAID_WRITHE_FIVE.md) excludes both
signs of 5.

[Korzun, Lanina and Sleptsov, Theorem 3.2 and §4.1](https://arxiv.org/pdf/2402.02553#page=11)
require \(|w|=2m+5,\ m\ge0\), on the **nonunit** HOMFLY-PT branch.
Here is the short degree argument for the part we need, also given
in [Rideout, Lemma 1 and the degree bound](https://github.com/prideout/math/blob/main/notes/0009/four-braid-reduction.md#trace-formulas-and-the-degree-bound).
Rideout's Theorem 2 reports the implication from unit Jones to unit
HOMFLY-PT for all four-braid knots. We need only the small-writhe case.

The function \(v^{-w}P_{\widehat\beta}\) satisfies the quadratic
relation \(\sigma_i^2=z\sigma_i+1\) inside a word. Eliminate inverses
and reduce to increasing subwords of \(ABC\) under cyclic closure.
Indeed, between consecutive highest letters reduce inductively to at
most one occurrence of the next lower letter. Commute the highest
letters inward and use the square or braid relation to remove one.
With a single \(C\) at the end, reduce the prefix to at most one \(B\)
and cycle the trailing \(A\)'s past \(C\) to combine them. An increasing
subword of length \(j\) closes to the \((4-j)\)-component unlink,
so contributes \(v^{-j}((v^{-1}-v)/z)^{3-j}\). Thus the \(v\)-powers
of \(P_K\) lie in \(w-3,w-1,w+1,w+3\). For \(|w|\le3\) this same list
supports \(P_K-1\).

At \(z=x-x^{-1}\), this difference vanishes at \(v=x^{\pm1}\)
and \(v=x^{\pm2}\). The first two evaluations give the invariants
\(1\) and \((-1)^{\#\text{components}-1}\) in some order by the skein
relation. The latter two are Jones and its reciprocal-variable value
since changing the sign of \(z\) preserves the knot polynomial
(by the same component parity in the skein relation). After removing
\(v^{w-3}\) a polynomial of degree at most three in \(v^2\) has four
distinct roots over \(\mathbb Q(x)\). Hence
\[
                        P_K=1,\qquad \Delta_K=1.
\]
At braid index at most three the
[three-braid determinant and Conway test](Y2_TANGLES.md#a-braid-index-restriction)
now gives the unknot.

Fix any unknotting crossing, with no visibility assumption. The
[oriented band construction](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
gives the nonsplit smoothing \(S\) and twists \(K_j\), with \(K_0=U\),
\(K=K_{\pm1}\). Index so the positive member of each skein pair
has larger index. Every smoothing is \(S\). More generally, even
without \(P_K=1\), subtracting consecutive skein equations gives
\[
 P_{K_j}-1=\frac{v^{2j}-1}{v^{2e}-1}(P_{K_e}-1),
 \qquad e\in\{1,-1\},\quad j\in\mathbb Z.                       \tag{1}
\]
The ratio is a Laurent polynomial, including for negative indices.
In particular \(zP_S=v^{-1}-v\) and \(P_{K_j}=1\) for every \(j\)
in the candidate case. **As polynomial conditions the infinite
family and the single neighbor are equivalent** once the unknot
filling is fixed. This is the antiparallel full twist of a band.
The quadratic obstruction to an appended even twist on parallel
braid strands in [the seven-block study](FOUR_BRAID_TRACE_CANCELLATION.md#exact-reduction-for-one-even-twist)
does not apply.

In fact \(b(K_j)\to\infty\) as \(|j|\to\infty\). The twisting circle
has algebraic linking zero with the untwisted banding, since its disk
meets the two sides with opposite signs. Pair opposite intersections
of a spanning disk of \(K_0\) with the circle by tubing along it,
successively using adjacent opposite signs and nested tube radii.
The resulting oriented surface lies outside a neighborhood of the
circle. Twisting the complementary solid torus carries it to surfaces
of one fixed genus for all \(K_j\). The band result gives pairwise
distinct knot types on the tails. Bounded genus and bounded braid
index allow only finitely many knot types by Birman–Menasco
([Ito, v3, Theorems 1 and 2](https://arxiv.org/pdf/2010.12150v3#page=1)).
Thus only finitely many of the \(K_j\) can be four-braid closures.

## The single trace equation

For odd \(w\) the trace formula gives the following necessary and
sufficient equation for \(V_K=1\), with \(d=t+1+t^{-1}\).
\[
 d\operatorname{tr}M(\beta)+\operatorname{tr}N(\beta)
 =t^{(1-w)/2}+t^{-(1+w)/2}-(t^2+d+t^{-2}).                     \tag{2}
\]
Both traces here belong to the **original presentation**.
The other rows of (1) provide no new evaluations of its two traces.
For instance \(A B^{2k+1} C^\epsilon B^{-2k}\), \(k\ge0\),
has unknot closure for either sign of \(\epsilon\), by cycling \(C\)
to the end and destabilizing. Its folded trace at \(-1\) is
\(1-\epsilon(1+2k(2k+1))\) by multiplying the two transvections below.
At this crossing the entire family has unit polynomial. The example
has unknotting number zero and split smoothing. It shows why the
polynomial identities alone cannot bound the folded trace.

## The integral form of the fold

Use lower-case \(a,b,c\) for the generators in this calculation.
Let \(\nu\) replace \(c\) by \(a\) in a word \(\beta\) with knot closure.
Write \(N=N_\nu(-1)\), so \(a,b\) act by
\(A=I+E_{12}, B=I-E_{21}\), and put \(m=2-\operatorname{tr}N\).
Let \(K=\widehat\beta\). Suppose \(\det K=1\) and \(\sigma(K)=0\), as holds for a knot with
Alexander polynomial one. Indeed, for a Seifert matrix \(S\), the
[Seifert formulas, Conway §2](https://arxiv.org/pdf/1903.04477#page=2)
give \(\det(tS-S^T)\) a unit. Thus \(S+S^T\) is unimodular and
\((1-t)S+(1-\bar t)S^T\) is nonsingular on the unit circle away
from 1. Its signature is zero near 1 by the nonsingular skew form
\(S-S^T\) in the first derivative, hence zero also at \(-1\).
We have
\[
  |\sigma(\widehat\nu)|\le 1,\qquad
  \operatorname{coker}(I-N)\text{ cyclic, including }\mathbb Z\text{ if }m=0.
\]

Use the canonical braid Seifert surface of oriented disks in parallel
planes connected by signed half-twisted bands at the successive angular
positions. Retraction to its disk and band graph identifies integral first
homology with the vectors of band coefficients whose sum in each generator
is zero. Each edge goes from disk \(i\) to \(i+1\) and the simple graph
is a path. All three generators occur by connectedness. Let \([s,t]\)
be the class with coefficients \(+1,-1\) at two occurrences \(s<t\) of
the same generator, traversing the first band toward the higher-numbered
disk. These classes generate.

In the symmetrized Seifert form \(Q\), with positive Hopf annulus of
square \(-2\), the class \([s,t]\) has square \(-\epsilon_s-\epsilon_t\)
for crossing signs \(\epsilon_i\). Delete unused bands to obtain the Hopf
or untwisted annulus. By polarization the restriction on one generator
is the restriction of \(\operatorname{diag}(-\epsilon_i)\), since all
differences of basis vectors have known squares. Distant generators pair to zero.

For two neighboring generators only the cyclic order of the four attachments
and the traversals matter. The two cycles use disjoint bands. Changing the
sign of one adds a full twist in a ball disjoint from the other cycle, so
cannot affect the mixed linking numbers. After deletion of unused bands and
disks the two classes lie on the same three-disk model for either neighboring
pair. In the noninterleaved case one can rotate the start to put the occurrences
in order \(aabb\). Place the two groups of attachments in opposite semicircles
and connect each pair by chords in its own half, separating the cycles and their
push-offs by a plane. In order \(abab\) the pairing is a fixed \(\lambda\),
and in order \(baba\) it is \(-\lambda\), since rotating past the first
attachment reverses precisely one of the chosen traversals. Its magnitude is
one. Indeed the all-positive \(abab\) surface has matrix
\(\left(\begin{smallmatrix}-2&\lambda\\\lambda&-2\end{smallmatrix}\right)\)
and determinant of absolute value three since \((ab)^2\) closes to the trefoil
(the two-strand closure of three positive crossings, of determinant three).

Map the original lattice into the folded one by negating every \(c\)-band
coefficient and retaining the rest. The two zero sums at \(a,c\) now imply the
single zero sum at the merged generator. This preserves the symmetrized forms.
The \(a,c\) loops have disjoint support at the merged generator, hence still pair
to zero. The order of the two neighboring generators is reversed on the \(b,c\)
pair, exactly compensating for the negation. The image is primitive of codimension
one, being the kernel of the sum over the original \(c\) positions in the
folded lattice, surjective by taking one merged loop from \(c\) to \(a\).
As the original form is unimodular, subtracting integral orthogonal projections
gives \(Q_\nu\simeq Q_\beta\oplus[d]\) for some integer \(d\).
Thus the signature bound follows and \(\operatorname{coker}Q_\nu\) is cyclic.

Identify this latter group by linear algebra. Let \(V\)
have columns \(v_i=e_1\) or \(e_2\) according to the folded generator, let
\(E=\operatorname{diag}(\epsilon_i)\), and let \(U\) have entries
\(v_i^t Jv_j\) for \(i<j\) and zero otherwise, where
\(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
The restriction of \(-E+U\) to \(\ker V\) is symmetric because
\(U-U^t=V^tJV\). Its interleaved \(abab\) pairing is \(+1\),
with all other pairings as above. If necessary negate all \(b\)-coefficients
to change \(\lambda\) to \(+1\), giving integral congruence with \(Q_\nu\).
Expanding the ordered product and using the finite geometric series gives
\[
 N=\prod_i(I+\epsilon_i v_i v_i^tJ)=I+V(E-U)^{-1}V^tJ.
\]
Eliminate the unimodular block \(E-U\) from
\(\left(\begin{smallmatrix}E-U&V^t\\V&0\end{smallmatrix}\right)\)
to get the cokernel of \(I-N\), since \(J\) is unimodular.
Alternatively use a basis with \(V=(0,I_2)\) and eliminate the final
four rows and columns. Their block has form
\(\left(\begin{smallmatrix}*&I\\I&0\end{smallmatrix}\right)\)
whose inverse has zero upper left block. This gives the cokernel of \(Q_\nu\)
and proves the identification. In particular \(|d|=|m|\).

## Consequences for normal forms

Mirror so \(w\in\{1,3\}\). The folded permutation is a transposition, since it is odd in \(S_3\).
Put \(h=(ab)^3\). Use the cyclic reduction in [the three-braid argument](Y2_TANGLES.md#a-braid-index-restriction),
interchanging generators by conjugation where needed.
The only odd rotation case is \(h^k aba\), forcing \(k=0,w=3\).
A mixed case is
\(\nu\sim h^k a^{-p_1}b^{q_1}\cdots a^{-p_s}b^{q_s}\) with all
\(p_i,q_i\ge1\). The trace has absolute value above two and sign
\((-1)^k\), by conjugating the two unipotents by \(\operatorname{diag}(1,-1)\)
to make them nonnegative. By [Erle, Theorem 2.6(ii)–(iv), p. 166](https://da.lib.kobe-u.ac.jp/da/kernel/E0003685/E0003685.pdf#page=7),
the signature is \(\sum(p_i-q_i)-4k=2k-w\). Therefore
\[
\begin{array}{c|cc}
 &\operatorname{tr}N>2&\operatorname{tr}N<-2\\\hline
w=1& k=0 & k=1\\
w=3& k=2 & k=1
\end{array}
\]
and the projective class of \(N\) cannot be a proper power. Indeed any such
power has odd exponent \(2l+1>1\) by reduction modulo two, and one can
absorb a central sign into the root \(H\) in \({\rm SL}_2(\mathbb Z)\).
Then
\[
 N-I=(H-I)H^l\left(1+\sum_{j=1}^l\operatorname{tr}(H^j)\right).
\]
Here \(|\operatorname{tr} H|\ge3\), and the traces in absolute value
start with \(2,|\operatorname{tr}H|\) and obey \(x_{j+1}=|\operatorname{tr}H|x_j-x_{j-1}\).
Thus each subsequent term exceeds twice its predecessor from \(j=1\),
so even with alternating signs the scalar has modulus at least two.
Modulo a prime divisor this contradicts cyclicity.

In the remaining parabolic case \(\nu\sim h^k a^r\) with
\(r=w-6k\ne0\). For even \(k\), the cokernel is
\(\mathbb Z\oplus\mathbb Z/|r|\), giving \(r=1,k=0,w=1\).
For odd \(k\) Erle gives \(2k-w\) again, so \(k=1\) and
\(r=-5,-3\) at \(w=1,3\), respectively.

Controls for these tests are the unknots \(abc,abc^{-1},ab^{-1}cb^2,
ab^{-3}cb^2,ab^{-1}c,ab^{-5}cb^4,ab^3cb^{-2}\), respectively with
\((w,\operatorname{tr} N)=(3,0),(1,2),(3,-2),(1,-2),(1,4),(1,-16),(3,-6)\).
All destabilize on \(c\), then on \(a\) and the remaining generator.
These include every parabolic option and show why the remaining forms
alone cannot certify a counterexample.

### A square condition beyond cyclicity

Still write \(m=2-\operatorname{tr}N\). For \(m\ne0\) the split
form gives a further restriction. In the standard basis there must
exist a column \(v\in\mathbb Z^2\) such that
\[
  J\operatorname{adj}(I-N)\equiv (-1)^{(w+1)/2} v v^t\pmod{|m|}.
\]
On each diagonal the stronger residue modulo \(2|m|\) is the
corresponding signed square **plus** \(m\).

Indeed the lower right block of the inverse of the augmented matrix
above is \(J(I-N)^{-1}\), by the first elimination. For the other
elimination choose the two lifts of the standard basis under \(V\)
to be single band coordinates. In this basis the matrix becomes
\[
 \begin{pmatrix}
 D&R&0\\
 R^t&T&I\\
 0&I&0
 \end{pmatrix}
\]
with \(D\) congruent to \(-Q_\nu\), \(T\) integral with odd diagonal,
and the two off-diagonal blocks transposes since the skew part
vanishes on \(\ker V\) against all vectors. The inverse block in
question is \(R^tD^{-1}R-T\). Now \(D\) splits as an even unimodular
form and \([-d]\). The unimodular inverse is integral and even,
so the only possible fractional contribution is \(-vv^t/d\) from
the last row \(v^t\) of the transformed \(R\).
Multiply by \(m\). Since \(|d|=|m|\) and
\(\operatorname{sign}(d)=\sigma(\widehat\nu)\), the normal forms
above give \(-m/d=(-1)^{(w+1)/2}\) in every nonsingular case,
including trace zero (the positive \(aba\) closes to a positive
Hopf link by destabilization). This proves both residues.

For example, consider \(a^{-j}ba^{-2}b^j\) for \(j>0,\ j\equiv2\bmod5\).
Its writhe is 1 and
\[
 N=\begin{pmatrix}1+3j+3j^2&-2-3j\\-1-3j&3\end{pmatrix}.
\]
The signature is \(-1\), and the two off-diagonal entries differ by
one, so the cokernel is cyclic and the hyperbolic fold is primitive
projectively by the power argument. But \(5\mid m\) and the upper
left residue requires \(v_1^2\equiv1+3j\equiv2\bmod5\). This
excludes infinitely many distinct traces that pass the earlier tests.

## A square at a visible crossing

Suppose \(L X^{\pm1}\) both close to knots with Jones polynomial one,
where \(X\) is a positive half twist (conjugate of a generator).
Assume \(u=w(L)\in\{0,\pm2\}\). These hypotheses apply to a visible
unknotting crossing of a candidate since both four-braid writhes
have absolute value at most three. Then
\[
                 2-n(L)=(-1)^{u/2-1}s^2,\qquad s\in\mathbb Z.    \tag{3}
\]

Here is a direct matrix proof. Conjugate \(X\) to \(B\). On the unit
circle use the invariant Hermitian matrix with diagonal 1, upper
diagonal \(-1/(1+t)\), lower diagonal \(-t/(1+t)\) and remaining
entries zero. With \(q=e_2\), \(M(B)=I-(1+t)q q^*H\), and similarly
for the other generators and the two-dimensional restriction.
Use nonsingular points, extending Laurent identities afterwards.
For two braids of equal writhe with equal Jones polynomial,
the differences \(T,T'\) of their \(M,N\) traces satisfy \(dT=-T'\).
Dimension two gives \(T'=D\overline{T'}\) for the common determinant
\(D\), so \(T=D\overline T\). Hence their determinants
\(\det(I-M)\) agree, since the difference is \(-T+D\overline T\).

The smoothing has unlink Jones polynomial by the skein relation.
Compare it with \(A^\epsilon C^\eta\) where \(\epsilon+\eta=u\).
Compare \(LB\) with \(A^\epsilon C^\eta B\). Directly this gives
\[
 \det(I-M(L))=0,\qquad
 \det(I-M(LB))=t^{u/2-1}(1+t)(1+t^2).
\]

### The integral adjugate

Keep the full identities over \(R=\mathbb Z[t^{\pm1}]\), with
\(\bar t=t^{-1}\) and star denoting conjugate transpose. Write
\[
 P=1+t,\quad G=PH,\quad D=\det G=P(1+t^2),\quad
 T=t^{u/2-1},\quad J=\operatorname{adj}(I-M(L)).
\]
There is a unique fixed row \(w\) with \(wq=1\), and it is integral.
In fact
\[
             J=T\,v w,\qquad v=\operatorname{adj}(G)w^*,
             \qquad Gv=Dw^*.                                    \tag{4}
\]
If \(c_0\) is the gcd of the entries of \(v\), the primitive
factorization is \(J=T c_0(v/c_0)w\). The content \(c_0\) divides
\(D\), the primitive right evaluation is \(q^*G(v/c_0)=D/c_0\),
and the primitive left evaluation is 1. Thus the two factors of
\(D\) are distributed without overlap between the scalar and the
right evaluation. This holds even when the specialization at
\(-1\) has higher nullity.

Indeed \(M(B)=I-qq^*G\) gives
\[
             q^*GJq=\det(I-M(LB))=TD
\]
by the rank-one update and \(JM(L)=J\). In particular \(I-M(L)\)
has rank two over \(\mathbb Q(t)\). Choose a primitive right
fixed column \(x\), and let \(g\) be the gcd of the entries of
\(Gx\). Multiplying by the adjugate shows \(g\mid D\). Invariance
\(M(L)^*G M(L)=G\) and \(G^*=t^{-1}G\) give the primitive left
row \((Gx)^*/\bar g\). Thus
\[
                 J=c\, x (Gx)^*/\bar g,\qquad c\in R.
\]
The two lines give this formula over the field, and no prime can
remain in a denominator because each primitive vector has an entry
coprime to that prime. This uses unique factorization, without a
Bézout assumption.

Put \(z=q^*Gx\). Then \(g\mid z\) and
\(c z\bar z=TD\bar g\). Away from the primes of \(D\) all the
valuations of \(z,c\) vanish. At either self-reciprocal prime of
\(D\) the valuations satisfy
\(\nu(c)+2\nu(z)=1+\nu(g)\), with \(\nu(z)\ge\nu(g)\).
Thus \(z\) and \(g\) are associates. Taking \(w=(Gx)^*/\bar z\)
gives the claimed integral normalization. Now \(v=Dx/z\) and
the determinant fixes the scalar in (4). In particular both
determinant identities alone suffice for (4).

At \(-1\), \(e=(1,0,1)^t\) is fixed, the quotient by \(e\) via
\((x_1,x_2,x_3)\mapsto(x_1-x_3,x_2)\) gives \(N(-1)\), and
\(\operatorname{adj}(G)(-1)=ee^t\). Hence taking traces in (4)
gives (3) directly with \(s=w(-1)e\), including \(s=0\).

There is also a Laurent norm test using only the smoothing fold.
Set \(r=u/2,\ c_t=t+t^{-1},\ d=1+c_t\). Then
\[
 K=t^{-r}\operatorname{tr}J
 =w\,t^{-1}\operatorname{adj}(G)w^*
 =c_t+2+\frac{t^{-r}\operatorname{tr}N(L)-(t^r+t^{-r})}{d}.       \tag{5}
\]
Indeed \(\operatorname{tr}J=2-\operatorname{tr}M(L)+t^u\) by
the eigenvalue 1. Compare the smoothing traces with the same
two-letter unlink as above. The last equality of (5) uses the
Jones condition in addition to the determinants.

Every square actually occurs on trivial pairs. Take
\(L=A^\epsilon B^s C B^{-s}, X=B\), with \(\epsilon=\pm1\),
and also take mirrors. The trace is \(2-\epsilon s^2\), and cycling
\(C\) to the end and destabilizing leaves a conjugate of
\(A^\epsilon B^{\pm1}\). Thus the sign and square tests have no size
cutoff even with both polynomial identities.

## A rigidity theorem for a visible crossing

**Proposition.** Let \(X\) be a positive half twist and \(L\in B_4\) have
exponent \(u\in\{0,2,-2\}\). Suppose the two closures of \(LX^{\pm1}\)
are knots with Jones polynomial 1 and
\[
                        \operatorname{tr}N(L)(-1)=2.             \tag{V1}
\]
Then after simultaneous conjugation \(X=B\) and \(L=A^\epsilon C^\eta\)
for signs \(\epsilon,\eta\). In particular both knots are unknots.

This applies when the changed crossing occurs in a four-braid word,
with \(L\) the braid obtained by smoothing that crossing. If the two
writhe values have absolute value at most three then \(u\) is as stated.
Condition (V1) concerns this particular presentation. Even the unlink
presented by \(AB\) with a spare fourth strand has folded trace 1 at
\(-1\). Neither visibility nor (V1) is automatic.

### From the two skein values to the folded smoothing

The skein relation gives \(V_{\widehat L}=-t^{1/2}-t^{-1/2}\).
We may mirror both diagrams, exchanging the two crossing signs, to
take \(u=0\) or \(2\). At \(-1\), replacing the generators by their
inverses conjugates both folded generator matrices by
\(\operatorname{diag}(1,-1)\), preserving (V1).

Put \(h=(AB)^3\) in \(B_3\). At \(t=-1\) the folded generators are
the elementary unipotents with off-diagonal entries \(1\) above and
\(-1\) below. They generate \(\mathrm{SL}_2(\mathbb Z)\) by the
Euclidean algorithm, with kernel \(\langle h^2\rangle\) in \(B_3\).
Indeed \(h\) is central with matrix \(t^3I\) before specialization.
Modulo \(h\), set \(a=ABA,\ b=AB\), so \(a^2=b^3=1\). Cyclic reduction
leaves the identity, one letter \(a,b^{\pm1}\), or a nonempty product of
\(b^{-1}a=A,\ ba=B^{-1}\) modulo the center. The letters have nonscalar
image, and each nonempty product has a nonzero off-diagonal entry since
these two unipotents are nonnegative. Thus only central braids map to
a scalar, proving the kernel assertion.

A trace-two integral determinant-one matrix has a primitive fixed
vector. Completing it to an oriented integral basis conjugates the
matrix to the image of \(A^m\) for some integer \(m\), including
\(m=0\). Thus (V1) gives
\[
                   F(L)\sim h^{2k} A^m,\qquad m=u-12k .          \tag{V2}
\]
We now show \(k=0\).

On \(t=e^{i\theta}\), \(0<\theta<\pi/2\), the tridiagonal Hermitian
form of the [four-braid calculation](FOUR_BRAID_WRITHE_FIVE.md#two-embeddings-and-a-finite-stabilizer)
has diagonal 1 and upper diagonal \(-1/(1+t)\). It is positive
definite since \(|1+t|>\sqrt2\). Each generator acts by
\(I-(1+t)Q_i\), with \(Q_i\) the orthogonal projection onto the
\(i\)-th coordinate line. The same holds for \(N\) in dimension two
with \(C\) acting like \(A\). Thus both blocks are unitary there.

Compare \(L\) with \(L_0=CA^{-1}\) for \(u=0\) or \(L_0=AC\) for
\(u=2\). These have unlink closure. The trace formula gives
\[
 \operatorname{tr} M(L)=1+t^{u/2}r,\qquad
 r=r_0+\frac{2\cos(u\theta/2)-2\cos(m\theta/2)}{1+2\cos\theta},
 \qquad
 r_0=\begin{cases}-2\cos\theta&u=0,\\ -2&u=2.\end{cases}
\]
Here (V2) gives the cosine for \(m\). In particular \(r\) is real.
Writing \(T=\operatorname{tr}M(L)\), unitarity and determinant \(t^u\)
give \(\det(I-M(L))=1-T+t^u\overline T-t^u=0\). The two remaining
eigenvalues have modulus one, so \(|r|\le2\).

If \(u=2\) and \(k\ne0\), then \(|m|\ge10\), and
\(\theta=4\pi/|m|\) gives \(r<-2\). For \(u=0\) and odd \(k\), the
limit at \(\pi/2\) is 4. For nonzero even \(k\), use
\(\theta=\pi/2-2\pi/|m|\ge5\pi/12\). Then
\(\cos(m\theta/2)=-1\), and with \(c=\cos\theta<0.26\) we get
\(r=-2c+4/(1+2c)>2\). This proves \(k=0\). Consequently \(F(L)\)
is conjugate to \(A^u\) and \(M(L)\) has the spectrum of \(M(L_0)\).

### Lifting matrix relations

We use the [Main Theorem of Bharathram, Birman and Brendle, v2](https://arxiv.org/html/2607.05283v2#S1)
on faithfulness of the generic four-strand Burau representation.
To match conventions, rescale the basis in
[Kohli, Definition 1.1](https://arxiv.org/pdf/1506.05912#page=2)
by \(t^{(j-1)/2}\) in position \(j\). The unreduced local block becomes
\(\left(\begin{smallmatrix}1-t&t\\1&0\end{smallmatrix}\right)\).
The constant vector is fixed. The kernel of \((1,t,t^2,t^3)\) is a
complement over the rational function field, with basis
\(t^{1-i}(-t e_i+e_{i+1})\), \(1\le i\le3\), giving exactly \(M\).
Hence a matrix relation in \(M\) valid throughout the arc, thus
identically by Laurent polynomial equality, holds in \(B_4\).

We record the group calculations for both cases. Put
\(x=CA^{-1},\ y=BxB^{-1}\). The folding kernel is free on \(x,y\),
with conjugation actions
\[
         A:(x,y)\mapsto(x,x^{-1}y),\qquad
         B:(x,y)\mapsto(y,yx^{-1}y).                             \tag{V3}
\]
Indeed \(A\) fixes \(x\), and \(CBC=BCB\) gives \(A y A^{-1}=x^{-1}y\).
Applying the two conjugations \(ABA=BAB\) to \(x\) gives the formula
for \(B y B^{-1}\). Conversely the displayed maps are automorphisms
of the free group (the second output pair recovers \(x\) by
\(y(yx^{-1}y)^{-1}y\)). Their two triple composites agree on both
generators. In the corresponding semidirect product with \(B_3\),
\(C=xA\) satisfies \(AC=CA,\ CBC=BCB\). The two constructions are
inverse on generators. This proves (V3) and freeness.

### Smoothing exponent two

The spectra on the arc give rank-one orthogonal projections
\(P,Q,P',Q'\) with
\[
 \begin{aligned}
 M(L)&=-tI+(1+t)P,& M(X)&=I-(1+t)Q,\\
 N(L)&=I+(t^2-1)P',& N(X)&=I-(1+t)Q'.
 \end{aligned}
\]
Put \(a=\operatorname{tr}(PQ),\ b=\operatorname{tr}(P'Q')\), and
use a subscript 0 for the pair \((AC,B)\). Comparing \(LX\) with
\(ACB\), whose closure is the unknot, gives
\[
 (1+2\cos\theta)(a-a_0)+(t-1)(b-b_0)=0
\]
by subtracting the two Jones formulas and dividing by \(-(1+t)^2\).
The traces of products of orthogonal projections are real. Hence
\(a=a_0,\ b=b_0\). In particular \(\operatorname{tr}N(LX)\) agrees
identically with the model, and at \(-1\) is zero.

Arrange \(F(L)=A^2\) by conjugation. At \(-1\), \(N(X)\) is a conjugate
of \(N(A)\), of the form \(I+v(-s,r)\) for a primitive column
\(v=(r,s)^T\). The trace of its product with \(N(A^2)\) is \(2-2s^2\).
Thus \(|s|=1\), and conjugating by a power of \(A\) fixes \(F(L)\)
and makes \(v=\pm(0,1)^T\). This gives \(F(X)=B\) since the kernel
at \(-1\) is \(\langle h^2\rangle\) and exponents agree.

Set \(D=LX,\ \delta=ACB\). For each point of the arc, equality \(a=a_0\)
gives simultaneous unitary conjugacy of \(M(L),M(X)\) to the model.
Indeed \(a\) is the squared absolute inner product of unit generators
of the projection lines. Adjust phases to make their Gram matrices
equal and extend the isometry of their spans. Now
\(\delta^2=\Delta\) is the half twist, interchanging \(A,C\) and fixing
\(B\) by conjugation. These identities also follow by the Artin relations,
since \(ACBACB=ACBCAB=ABCBAB=ABCABA\).
The fourth power \(\delta^4\) acts by the scalar \(t^4I\) in \(M\),
by multiplication. Simultaneous conjugacy and faithfulness now give
\[
                      D^4=\delta^4,\qquad [D^2,X]=1.              \tag{V4}
\]

Here \(D=g\delta\) with \(g\) in the free kernel. Let \(\phi\) be
conjugation by \(\delta\) on this kernel. Its square inverts each
letter \(x,y\), without reversing order. Thus the fold is injective
on the centralizer of \(\delta^2\), since a nonempty reduced word
cannot be fixed by that action. Write \(D^2=v\delta^2\) with
\(v=g\phi(g)\). By (V4), \(v\phi^2(v)=1\), so the reduced word for \(v\)
is a palindrome. On the mod-two abelianization \(\phi\) interchanges
\(x,y\) by (V3) and \(\delta=xA^2B\). Hence the two letter counts in
\(v\) have equal parity. Its length is even, giving
\(v=s\phi^2(s)^{-1}\) for its first half \(s\). Conjugating the pair
by \(s^{-1}\) preserves both folds and makes \(D^2=\delta^2\).
Thus \(D\) and \(X\) both centralize \(\delta^2\). The fold on this
centralizer forces \(D=\delta,\ X=B\), as claimed.

### Smoothing exponent zero

Conjugate \(X\) to \(B\). Here \(F(L)=1\) and \(M(L)\) has
eigenvalues \(1,-t,-t^{-1}\). In this section write a braid also for
its \(M\)-matrix when acting on vectors. Let \(q=e_2\), the unit
vector spanning the reflecting line of \(B\), and put
\(\ell=t+t^{-1}-1\). Comparing \(LB\) with \(xB\) in the Jones
formula, their folded blocks agree and their smoothing traces agree.
It follows by expanding the reflection \(B\) that
\[
 \langle q,Lq\rangle=\langle q,xq\rangle
   =1-\frac{(1+t)+(1+t^{-1})}{|1+t|^2}=0 .
\]
As \(B\) and \(LBL^{-1}\) reflect in orthogonal lines, they commute
in the representation and hence in the braid group by faithfulness.
The characteristic polynomial of \(L\) is
\(\lambda^3+\ell\lambda^2-\ell\lambda-1\).
Applying the corresponding identity after multiplying by \(L^{-1}\)
and pairing against \(q\) gives
\[
                         \langle q,L^2q\rangle=\ell.             \tag{V5}
\]
Both pairings hold also with \(L^{-1}\) in place of \(L\), and with
\(x\) in place of \(L\).

Put \(z=yx^{-1},\ w=x^{-1}zx\), using \(x,z\) as free generators.
By (V3) conjugation \(\alpha\) by \(B\) sends \(x\) to \(zx\) and
fixes \(z\). Its fixed subgroup is \(H=\langle z,w\rangle\).
To see this write a reduced word as
\[
              z^{a_0}x^{\epsilon_1} z^{a_1}\cdots
                   x^{\epsilon_k} z^{a_k},\qquad \epsilon_i=\pm1 .
\]
Conjugation adds \(d_i=[\epsilon_{i+1}=+1]-[\epsilon_i=-1]\) to
each \(a_i\), with missing signs contributing zero. Opposite
successive signs have \(d_i=0\), so no \(x\)-letters cancel.
All the increments vanish exactly for an empty sign list or a
list of alternating pairs \((-,+)\). These are precisely the words
in \(H\), since \(x^{-1}z^a x=w^a\).

The lifted commutation says \(\alpha(L)L^{-1}\in H\), because this
element is \(B(LBL^{-1})^{-1}\). It is nontrivial, since otherwise
\(L\) preserves the reflecting line of \(B\), contrary to the zero
pairing. Let \(r\) be the last index with \(d_r\ne0\) in \(L\).
After cancelling the common suffix, the sign list of
\(\alpha(L)L^{-1}\) consists of \(\epsilon_1,\ldots,\epsilon_r\)
followed by their reversed negatives, separated by \(z^{d_r}\).
Thus the first \(r\) signs of \(L\) alternate starting negative.
The remaining signs alternate ending positive by the vanishing
of all later increments, with empty lists allowed on either side.
A nonzero \(d_r\) means a repeated sign at the join, an initial
positive sign or a final negative sign. In each case all signs
except one can be paired into consecutive \((-,+)\) pairs on
either side of that letter. Hence \(L\in Hx^{\pm1}H\).

Replace \(L\) by its inverse if necessary, then conjugate by a
member of \(H\) to write \(L=xh\), \(h\in H\), keeping \(B\) fixed.
The two pairings above are unchanged. Let \(p=xq,\ c=x^{-1}q\).
They are unit vectors in \(q^\perp\) with \(\langle c,p\rangle=\ell\)
by (V5) for \(x\). Since \(h\) acts by a phase on \(q\), (V5) for
\(L=xh\) implies
\[
                        |\langle c,hp\rangle|=|\ell|.             \tag{V6}
\]
On \(q^\perp\) the elements \(z=B(xBx^{-1})^{-1}\) and
\(w=(x^{-1}Bx)B^{-1}\) act as \(Y^{-1}\) and \(Z\), where \(Y,Z\)
are the reflections with eigenvalue \(-t\) along \(p,c\), respectively.
Remove an initial power of \(w\) and a terminal power of \(z\) from a
reduced expression of \(h\) in \(w,z\). This preserves (V6). If any
letters remain, their action is
\(Y^{a_1}Z^{b_1}\cdots Y^{a_k}Z^{b_k}\) for \(k\ge1\) and nonzero
exponents.

Expand \(f=\langle c,Y^{a_1}Z^{b_1}\cdots Y^{a_k}Z^{b_k}p\rangle\)
using \(R^e=I+((-t)^e-1)P_R\) for the corresponding line projection.
The term choosing all projections is
\(\ell^{2k+1}\prod_e((-t)^e-1)\) with exponents counted with
multiplicity. Each other term has a lower power of \(\ell\), since
it takes inner products of a shorter list of vectors between
\(c\) and \(p\), and uses a subset of the displayed factors.
Consequently the extreme Laurent degrees come uniquely from the
all-projection term. They are
\[
              2k+1+\sum_e\max(e,0),\qquad
             -2k-1+\sum_e\min(e,0).
\]
In particular the span of \(f\) exceeds two. But (V6) implies the
Laurent identity \(f(t)f(t^{-1})=\ell^2\), as all coefficients are
real and the equality holds throughout the arc. The left side has
span twice that of \(f\), and the right side has span four. This
contradiction proves \(h=w^a z^b\).
Thus \(L=z^a x z^b\). Conjugating first by \(z^b\), then by
\(B^{-a-b}\), leaves \(B\) fixed and gives \(x\). Undoing a possible
inversion replaces \(x\) by \(x^{-1}\).

Finally, each model \(A^\epsilon C^\eta B^{\pm1}\) closes to the
unknot by successive destabilizations of the outer strands, then
the two-strand closure. This proves the proposition.

## The case of folded smoothing trace one

With the hypotheses of the visible-crossing proposition, replace
(V1) by \(u=2,\ \operatorname{tr}N(L)(-1)=1\). Then both closures are
again unknots. The mirror gives the same conclusion for \(u=-2\).

Write \(h=(AB)^3\) in the subgroup on \(A,B\), or in its isomorphic
fold. The cyclic reduction used above forces \(F(L)\) conjugate to
\(AB\), since the alternatives for trace 1 are \(h^{2k}(AB)^{\pm1}\)
and \(u=2\). Thus \(\operatorname{tr}N(L)=-t\). Comparing \(L\) with
the unlink \(AB\) gives \(\operatorname{tr}M(L)=1-t\), so its spectrum
on the arc is \(1,t\omega,t\omega^2\) for a primitive cube root
\(\omega\). Set \(U=L^3\). Then \(F(U)=h\) and
\[
           M(U)=t^3 I+(1-t^3)P,\qquad M(X)=I-(1+t)Q
\]
with \(P\) projecting onto the 1-eigenspace of \(M(L)\).

The projections have the same overlap as for \(L_0=AB,\ X_0=C\).
Indeed the determinant of \(I-M(LX)\) agrees with that for \(ABC\).
Write \(D=-t^3\) and let \(T\) denote the difference of the
three-dimensional traces between \(LX\) and \(ABC\). By the Jones
formula, \(T\) is the corresponding two-dimensional trace difference
divided by \(-d\). Two-dimensional unitarity gives \(T=D\overline T\)
on the arc, so the determinant difference \(-T+D\overline T\)
vanishes. Now the rank-one determinant formula gives
\[
 \det(I-M(LX))=(1+t)(1+t+t^2)\operatorname{tr}(PQ)
\]
because \(\operatorname{adj}(I-M(L))=(1+t+t^2)P\). This proves the
overlap assertion and simultaneous conjugacy of \(M(U),M(X)\) to
\(M(h),M(C)\) pointwise on the arc.

Set \(r=hC\). Direct multiplication gives \(M(r)^2=t^4 M(A)^2\),
so \(r^2=\Delta^2 A^2\). Hence for
\[
                          W=(UX)^2\Delta^{-2}
\]
the pair \(M(W),M(X)\) is simultaneously conjugate to
\(M(A)^2,M(C)\) on the arc. In particular \(W\) centralizes both
\(X\) and \(U\) by faithfulness, and \(F(W)=F(X)^2\)
since \(F(\Delta^2)=h^2\).

We first put \(W,X\) into standard position. Arrange \(X=A\) by
conjugation. From (V3), conjugation by \(A\) fixes \(x\) and sends
\(y\) to \(x^{-1}y\), so its fixed subgroup on the free kernel,
also for any nonzero power of \(A\), is freely generated by
\(x,\ y^{-1}xy\). This follows by the sign-list argument for (V3)
with \(y,x^{-1}\) in place of \(x,z\), multiplying the increments
by the power of \(A\). Freeness follows by expanding any reduced
alternation of nonzero powers of the two indicated words.
Write
\[
          Y=C=Ax,\qquad Z=hCh^{-1}=A y^{-1}x^{-1}y .
\]
The latter equality follows by (V3). Consequently every element
of folded image \(A^j\) centralizing \(A\) has a unique expression
\(A^d f(Y,Z)\) with \(f\) freely reduced. Indeed expansion in
\(x,y\) after moving \(A\) left gives the freely reduced expression
in the fixed subgroup, and the total exponent fixes \(d\).
The same description applies for elements centralizing \(A^2\)
with this folded image.

The two reflections \(Y,Z\) fix \(e_1\) and on \(e_1^\perp\)
their lines have unit generators \(e_3,h e_3\) with inner product
\(1-t+t^2=t\ell\) by multiplication. Rephase one generator by
\(t^{-1}\) to give real overlap \(\ell=t+t^{-1}-1\). We will use
the following trace calculation. For a cyclically reduced mixed
word in \(Y,Z\) with \(l\) cyclically alternating nonzero power
blocks of exponents \(b_i\), the trace on \(e_1^\perp\) has span
\[
                              2l+\sum_i |b_i| .                  \tag{V7}
\]
Indeed the all-projection term in the trace is
\(\ell^l\prod_i((-t)^{b_i}-1)\) since the last and first lines also
differ. Every other term uses strictly fewer overlaps and a subset
of the factors, so neither Laurent extreme cancels.

Now \(W=A^d f(Y,Z)\) fixes \(e_1\) by simultaneous conjugacy
with the model, so \(d=0\). Its trace on \(e_1^\perp\) is \(1+t^2\).
By (V7) it is conjugate within \(\langle Y,Z\rangle\) to \(Y^2\)
or \(Z^2\), the only single powers with this trace. The element
\(h\) commutes with \(A\) and satisfies \(hYh^{-1}=Z\). Thus we can arrange \(W=C^2,X=A\),
and then conjugate by \(\Delta\) to get \(W=A^2,X=C\).

In this position \(U\) centralizes \(A^2\), has folded image \(h\)
and acts on \(e_1\) by \(t^3\), just as \(h\) does. The last
assertion uses the simultaneous conjugacy for the triple \(W,U,X\)
to \(A^2,h,C\) and the simple \(t^2\)-eigenline of \(A^2\).
Thus \(Uh^{-1}\) is a word in \(Y,Z\) by the fixed subgroup
description and the action on \(e_1\). Conjugation by \(r=hC\)
exchanges \(Y,Z\), since \(rYr^{-1}=Z\) and \(r^2=\Delta^2 A^2\)
commutes with both. Write this swap as \(\sigma\). Then
\(UC=v r\) for \(v\in\langle Y,Z\rangle\), and \((UC)^2=r^2\)
gives \(v\sigma(v)=1\). In a reduced word for \(v\) the second half
must be the swapped inverse of the first, since no middle letter
can equal its own swapped inverse. Thus \(UC=g r g^{-1}\).

By conjugation by a power of \(Y=C\), strip any initial power of
\(Y\) from \(g\). If the remainder is nonempty, it begins with \(Z\).
Let \(f=g^{-1}Y^{-1}g\). Since \(g^{-1}Ug=r f\) and \(r^2\)
commutes with \(g\), \(U^2r^{-2}\) conjugates to \(\sigma(f)f\).
If \(g\) has \(j\ge1\) alternating power blocks, \(f\) has \(2j+1\)
blocks and begins and ends in the same generator. Hence
\(\sigma(f)f\) has \(4j+2\) cyclically alternating blocks.
But on \(e_1^\perp\) the trace of \(U^2r^{-2}\) is
\(t^{-4}(1+t^6)\) by the spectrum of \(U\), contradicting (V7).
Therefore \(g\) is empty and \(U=h\).

Finally write \(L=k\beta\) with \(k\) in the folding kernel and
\(\beta\in\langle A,B\rangle\). Since \(L^3=h\) and \(h\) commutes
with \(\beta\), the word \(k\) commutes with \(h\). Expanding
\((hC)^2=\Delta^2 A^2\) with \(C=xA\) gives
\[
                   h^2=\tau\Delta^2,\qquad \tau=y^{-1}xyx^{-1}.
\]
Thus \(k\) commutes with \(\tau\). In the free group the centralizer
of \(\tau\) is generated by \(\tau\). Indeed a commuting element
acts by translation on the axis labelled by repetitions of this
cyclically reduced four-letter word in the Cayley tree. Its least
positive period is four and the action on vertices is free.
Since \(\tau=h^2\Delta^{-2}\) commutes with \(\beta\), we have
\(L^3=k^3\beta^3=h\), forcing \(k=1\) by freeness. Thus
\(L=\beta\) is conjugate to \(AB\) on the first three strands.
Both \(LC^{\pm1}\) destabilize to the unknot.

## Trace zero on the original braid

Assume \(|w|\in\{1,3\}, V_{\widehat\beta}=1\) and \(n(\beta)=0\).
This case uses no visible crossing. By the normal forms, after mirroring
and conjugation \(w=3\) and \(F(\beta)=F(\delta)\), where
\(\delta=ACB\) and \(A^2B\) is conjugate to \(ABA\). The fold has
trace identically zero. By (2) the three-dimensional trace is \(-t\).
On the positive definite arc the inverse trace is its conjugate,
so the characteristic polynomial is \((T+t)(T^2+t^2)\).
Thus \(M(\beta)^4=t^4 I\). By the same cited faithfulness theorem
\(\beta^4=\delta^4\). Apply the palindrome argument after (V4) to
\(D=\beta\) alone. It uses only this fourth power and the fold to
conjugate \(D^2\) to \(\delta^2\) within the folding kernel. Then
\(D\) centralizes \(\delta^2\), giving \(D=\delta\) in that position.
This proves detection for the trace-zero class.

## Algebra checks

The [symbolic checks](verify_four_braid_bands.py) verify the Hermitian
form, the comparison determinants for both signs of each outer
crossing, the identities for \(\delta,h,x\), the seven example
traces, and the residue tests. For the command and scope see the
[replay instructions](FOUR_BRAID_BAND_POWERS.md#replay).
The proofs of the free group and surface arguments are separate.

## Remaining obligation

It remains to exclude an essential unknotting crossing for a solution
of (2) with a surviving parabolic or primitive hyperbolic fold.
For a visible crossing (3) still leaves \(n(L)=2+s^2\) with
\(|s|\ge1\) or \(n(L)=2-s^2\) with \(|s|\ge2\).
The [arc restrictions](FOUR_BRAID_ARC_RIGIDITY.md) further require
\(|n(LX)-n(L)|\ge2\) (at least three for \(u=0\)) and exclude the indicated family of arc pairs.
A crossing on another diagram supplies no such smoothing braid.
In particular, one would need a way to control the position of the
band relative to the braid axis, or an obstruction on the original
presentation alone. The restrictions on the fold do not prove this.
The use of generic Burau faithfulness above imports the stated
preprint theorem. No independent verification of its proof or
external review of these deductions is claimed.
