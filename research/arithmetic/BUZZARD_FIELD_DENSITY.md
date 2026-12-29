# Frequencies of local coefficient degrees in level one

A block of span \(r\) formed at depth \(p=2r\) can be repeated every
\(D=2^p\) indices. If the weight leaves the centre at exactly that
depth, the next centre that could absorb a copy is at least \(D\)
away. Moving that far costs at least **another \(2D\) binary digits**
of agreement. Counting the indices on which this can happen gives
a uniform lower bound within each weight.

There are two families. The first gives the unramified degrees of
[QF3](BUZZARD_FIELDS.md#an-iterated-merger). In the second, a repeated
residual root at the first step produces ramification index two.
The same index persists through arbitrarily many residue degree
doublings. The argument for this assertion needs the classical
characteristic polynomial modulo four after slope normalization.

## The frequency bound

Count the \(d\) normalized cuspidal eigenforms separately over
\(\overline{\mathbb Q}_2\), including conjugates. Throughout,
\[
 k=4K+2e\ge12,\quad e\in\{0,1\},\quad d=\lfloor(K-e)/3\rfloor,
 \quad v=v_2,\quad v(2)=1.
\]
Write \(L_f=\mathbb Q_2(a_m(f):m\ge1)\). Distinguish the three quantities
\[
 g(f)=[L_f:\mathbb Q_2],\qquad f_2(f)=[\kappa(L_f):\mathbb F_2],
 \qquad b(f)=[\mathbb F_2(\overline{2^{-v(a_2)}a_2}):\mathbb F_2].
\]
The bar denotes reduction in the residue field and the slopes are
integral by [BC1](BUZZARD_CALEGARI.md). Thus \(b\mid f_2\mid g\).
The distinction matters when residual roots repeat.

**Theorem QF4 (Positive proportions in progressions).**
Fix \(n\ge1\) and \(\delta=0\) or \(1\). Use the sequence for that choice
of \(\delta\) throughout, putting
\[
 r_1=1,\quad p_i=2r_i+\delta,\quad D_i=2^{p_i},\quad
 r_{i+1}=r_i+D_i,\qquad (r,p,D)=(r_n,p_n,D_n).
 \tag{11}
\]
Choose \(0\le h_0<D\) such that adding \(h_0\) to \(3r\) in binary
has no carries. Take the progression
\[
 K=3r+2-2e+2h_0+Du,\qquad u>0\ \text{odd}.
 \tag{12}
\]
Let \(N_{n,\delta}(k)\) count forms for which \(a_2\) is simple and
\[
 g=2^n,\qquad f_2=b=2^{n-\delta},\qquad
 e(L_f/\mathbb Q_2)=2^\delta.
\]
For each progression,
\[
 \liminf_{u\to\infty,\ u\ {\rm odd}}\frac{N_{n,\delta}(k)}d
 \ \ge\ \frac{2^n}{D}(1-\epsilon_D),\qquad
 \epsilon_D=\frac{4\,2^{-2D}}{1-2^{-4D}} .
 \tag{13}
\]
The progressions for a fixed \(n,\delta\), taking both \(e\), have
combined natural density \(1/(2\cdot4^n)\) among even weights. A single
one has density \(1/(8D)\) among all integer weights. In particular
one can take \(h_0=0,\delta=0\) in every degree.

For \(n=1,\delta=0\), (13) exceeds \(49.21\%\) on the classes
\(k\equiv30,4\bmod32\). For \(n=1,\delta=1\) the bound exceeds
\(24.99\%\) on its classes. For \(n=2,\delta=0\) the classes combine
to \(k\equiv62,68\bmod128\), with lower bound
\((1-\epsilon_{1024})/256\). Here and below a liminf bound gives
every strictly smaller proportion at **every sufficiently large**
weight in the indicated progression.

[Buzzard, Questions 4.3–4.4](https://www.numdam.org/item/AST_2005__298__1_0.pdf#page=13)
ask for degree bounds. [Buzzard–Calegari, Corollaries 1–2](https://arxiv.org/pdf/math/0311364#page=3)
obtain rationality from distinct slopes for finite-slope overconvergent
forms of weight zero in tame level one. [Kiming–Rustom–Wiese, §§2.2–2.4](https://arxiv.org/pdf/1408.3249#page=8)
distinguish the residue degrees of local fields from reductions of
the Hecke order in their finiteness questions. In the classical
problem here, a frequency statement requires control of repeated
slopes and of the passage from a residue root to the full field.

## What one sees at the first residue

We first give the reduction for **every** final slope block. We use
[BC1 (4)–(17)](BUZZARD_CALEGARI.md#refining-the-weight-disc) and the
[block facts in QF3](BUZZARD_FIELDS.md#block-facts-used-from-bc1).
The depth \(s\) is a Gauss valuation parameter about \(K\), distinct
from a classical slope. For \(A=[a,c]\) of span \(r=c-a>0\), write
\(t=a+c,\ B_A=L_{AA}D_A R_{AA},\ H_A=B_A/D_a\), where \(D_a\)
is a pivot of BC1, distinct from the period in (11). Write \(J\)
for reversal. Define
\[
 E_a(t)=r+\sum_{j=3a+e-t}^{2t-3a+e-1}v(j)-v(r!)-v((r-1)!).
\]
Every nonsingleton has \(3a+e>t\), and at depth \(s\) its first pivot
exceeds the block mean by
\[
 \eta_A(s)=\min(s,v(K-t))-E_a(t)\ge0,\qquad E_a(t)\ge2r.
 \tag{14}
\]
Its last pivot lies as far below that mean. Blocks only merge.
For an interval present at the integer depth \(P=v(K-t)<\infty\),
set \(\eta=P-E_a(t)\) and
\[
 U_A=2^\eta H_A(K).
\]
A singleton has \(U_A=(1)\). The definition also applies to an
intermediate block subsequently absorbed. The Gauss bound (12) of
BC1 gives \(w_P(2^\eta H_A)\ge0\). By [QF3, property 3](BUZZARD_FIELDS.md#block-facts-used-from-bc1),
\(H_A\) has principal part \(\gamma J/(Z-t)\), \(v(\gamma)=E_a(t)\),
and no other poles in \(v(Z-t)>P-1\), since \(r<2^P\).
Subtract the principal part before evaluating. This gives integrality
at \(K\). For a final block of slope \(\mu_A\), \(U_A\) is
\(2^{-\mu_A}B_A(K)\) times a unit by (14). The principal-minor argument
in [QF3 (9)](BUZZARD_FIELDS.md#passage-to-eigenvalues) therefore gives
\(\det(X-\overline U_A)\) as the nonzero-root part of the normalized
classical reduction.

**Theorem QF5 (Residual factors and their first weights).**
Put \(\phi_j=\mathcal Q^j(X+1)\), with
\(\mathcal Q(F)=X^{\deg F}F(X+X^{-1})\) over \(\mathbb F_2\).
Every irreducible factor of \(\det(X-\overline U_A)\) is a \(\phi_j\).
In particular \(b(f)\) is always a power of two. For \(n\ge1\) the
least weight with \(b(f)\ge2^n\) is exactly
\[
 W_n=4(3r_n+2^{2r_n})+2\qquad(\delta=0).
 \tag{15}
\]
Thus the running maximum of \(b\) below \(W_1\) is one once there
are forms, and is \(2^n\) from \(W_n\) through \(W_{n+1}-1\).

*Proof.* If \(A\) already exists just before \(P\), then
\(w_s(2^\eta H_A)\ge P-s>0\) there by (14). The scaled polar term
also has valuation \(P-s\). The remainder is regular on the open
disc of depth \(s\) and specializes to zero modulo two. Hence
\(\overline U_A=J\) and its polynomial is \((X+1)^{|A|}\).

Otherwise at \(P\) the last pair of reflected blocks joins, together
with any central block. Let \(I\) be the left one, of size \(m\).
Its endpoint sum \(t_0<t\) differs from \(t\) by at most \(r\), so
\(P_0=v(K-t_0)=v(t-t_0)<P\). If nonsingleton, \(I\) was already
present at \(P_0\), since any creation at a later step would require
a deeper congruence with \(t_0\). By (14) its endpoint difference
is constant just before \(P\), and equals \(\eta\) by continuity at
the merger. This holds also for a singleton with difference zero.
The factorization of \(B_A\) over the old blocks then gives
\(w_s(2^\eta H_A)\ge0\) with strict inequality outside \(I\times I\)
just before \(P\). Every other block has strictly higher mean, and
any contribution from \(I\) outside that corner uses a positive
off-diagonal valuation. Subtract the polar term as above. Inside
the corner triangularity gives \(2^\eta H_I(K)=U_I\) exactly.
Since the reversal misses the corner,
\[
 \overline U_A=J+\operatorname{diag}(\overline U_I,0),\qquad
 \det(X-\overline U_A)=(X+1)^{|A|-2m}\mathcal Q(\det(X-\overline U_I)).
 \tag{16}
\]
This is the Schur complement of [QF3 (10)](BUZZARD_FIELDS.md#doubling-a-simple-factor).
The trace induction there proves irreducibility and degree \(2^j\)
for \(\phi_j\). This proves the factor claim by recursion.

For \(\phi_n\), \(n>1\), the left block must contain \(\phi_{n-1}\).
If its span is \(R\), then
\[
 r-R=t-t_0\ge2^{P_0}\ge2^{2R}.
\]
Starting from span at least one for \(\phi_1\), induction gives
\(r\ge r_n\) with \(\delta=0\). For a final block,
\(a\ge r+1-e\) and \(K-t\ge2^{2r}\) since \(t\le2d<K\).
Minimizing \(4K+2e\) gives (15), attained by QF3 with \(e=u=1\).
\(\square\)

A repeated \(\phi_j\) need not describe the residue field after
lifting. For example, a unit of the form \(1+2\theta\) can reduce to
one while generating the same extension as \(\theta\). Thus (15)
does not impose a tower lower bound on the weight needed for a
given **full** local degree. QF2 already gives a different mechanism
for degree four.

## Forming the translated blocks

Return to (11). Allow **any** \(h\ge0\) with carry-free sum \(h+3r\).
Write
\[
 a=r+1-e+h,\quad c=a+r,\quad A=[a,c],\quad t=2a+r.
\]
We claim \(A\) is a block at depth \(p\) about \(t\), with endpoint
difference \(\delta\). For \(n>1\) its final merger is exactly at \(p\)
and its left block just beforehand is \(I=[a,a+r_{n-1}]\).

Indeed \(Q_a(t)=[h+1,h+3r]\cap\mathbb Z\). Whenever \(3r<2^l\)
the low \(l\) digits of \(h\) plus \(3r\) sum to less than \(2^l\).
Thus \(Q_a\) contains no multiple of \(2^l\). Its valuation sum is
\(v((3r)!)\) by the factorial digit formula. As in QF3,
\[
 E_a(t)=r+v((3r)!)-v(r!)-v((r-1)!)=2r.
 \tag{17}
\]
In fact at a step \(r=R+D_0\), \(R=r_{n-1}\), \(D_0=2^{2R+\delta}\),
one has \(3R<D_0\), so the three factorial valuations increase by
\(3D_0-2,D_0-1,D_0-1\), respectively. The same separation of binary
digits gives \(\sigma(3r)=2n\), where \(\sigma\) counts ones.

For \(r=1\) the two pivots meet at depth two and no larger block is
possible through \(2+\delta\). For the inductive step put
\(p_0=2R+\delta\). The left block \(I\) has centre parameter
\(t_0=t-D_0\), and its translation \(h+D_0\) adds without carries to
\(3R\). Indeed \(h\) avoids all the one-bits of \(3R+3D_0\).
The induction applies through depth \(p_0\) on the same disc. At
greater depths its endpoint difference stays \(\delta\) until absorbed.

A first absorption at depth \(s>p_0\) would have parameter
\(t'\equiv t\bmod 2^{p_0+1}\) and therefore span at least
\(R+|t'-t_0|\ge r\). This forces \(s\ge2r\). For \(s\le p\) the span
must be exactly \(r\), and \(t'=t\) since \(t'\equiv t\bmod 2^{2r}\)
and \(|t'-t|\le2D_0<2^{2r}\). The left endpoint must then still be
\(a\). By equality of the merging means its endpoint difference
satisfies \(s-E_a(t)=\delta\), forcing \(s=p\). This last argument
is needed for \(\delta=1\).

In the last step BC1 reflection applies on all of \(A\) since
\(3r<2^p\). The means on \(I\) and its reflection have offsets
\(s-2r-\delta\) and \(2r+\delta-s\) from the midpoint by (14) and
BC1 (14). At \(p\) all intervening means are squeezed to the same
value. The span bound excludes any larger merger. This proves the
claim, also about any \(K\) with \(v(K-t)=p\).

For \(\delta=0\), (16) and the initial pair at depth two give
\(\phi_n\) exactly once, since the added powers of \(X+1\) at each
stage can only yield lower iterates. If \(A\) survives to the
classical polygon, Hensel lifting gives the required unramified
orbit as in QF3. This reasoning uses the **actual** final mean in
(14). The formula \(2t-1+e\) for the slope in QF3 was proved for
\(h=0\). For example in weight \(94\), \(K=23,\ e=1\), the copy
at \(h=4\) has indices \(5,6\) and \(t=11\). Substituting into
BC1 (11) gives both pivots valuation \(23\), whereas \(2t-1+e=22\).

## A repeated factor that forces ramification

For \(\delta=1\) we prove the following two assertions for the blocks
just constructed, at every integer \(K\) with \(v(K-t)=p\).
They apply before any test for later absorption.

* The factor \(\phi_{n-1}\) occurs exactly twice in
  \(\det(X-\overline U_A)\).
* For every integral \(x\) in a finite unramified extension whose
  reduction is a root of \(\phi_{n-1}\),
  \[
               v(\det(x-U_A))=1.                              \tag{18}
  \]

The multiplicity follows from (16), starting with \(J_2\) at depth
three. For (18) the base case can be checked directly on the disc.
At depth one the two pivots differ by two, by the gap formula
BC1 (13) with \(h\) there equal to \(a\). Indeed the positive lists
together with their constant give four, since the three integers
of \(Q_a\) have valuations \(0,1,0\), and the negative list costs
two. Equivalently take the endpoint \(s=1\) of BC1 (14).
The off-diagonal triangular entries have positive Gauss valuation
there by BC1 (12). Hence \(H_A\) has upper left entry one,
off-diagonal entries of valuation at least one, and lower right
entry of valuation at least two. Subtract \(\gamma J_2/(Z-t)\)
of depth-one valuation one. The remainder is regular on the open
disc of depth one. Multiplying by two and evaluating gives
\[
                 U_A\equiv u_*J_2+\operatorname{diag}(2,0)\pmod4,
 \qquad u_*\in\mathbb Z_2^\times .
\]
For \(x\equiv1\bmod2\), \(x^2-2x-u_*^2\equiv2\bmod4\).

### The outer corners modulo four

Suppose \(n>1\). Use \(R,p_0,D_0,I\) as above, and let \(I'\) be
the reflection of \(I\). Reverse the order on \(I'\) when displaying
the outer square. We claim
\[
 (U_A)_{I\cup I',I\cup I'}\equiv
 \begin{pmatrix}U_I&u_*\,1_m\u_*\,1_m&0\end{pmatrix}\pmod4,
 \qquad m=R+1,\quad u_*\in\mathbb Z_2^\times,
 \tag{19}
\]
where \(1_m\) denotes the identity. Both blocks coupling this square
to the middle vanish modulo two by (16).

Here is the extra precision estimate. Work about \(t\) with
\(s_0=p_0+1\), \(s_1=p-2\). At \(s_1\) the end blocks still exist
and are reflected, since \(3r<2^{s_1}\) and the no-carry condition
holds. Their means differ by four. For \(N=L,R^{\mathsf T}\), we need
\[
        w_{s_1}(P^N_{I',I})\ge2,\qquad P^N_{I',I}=N_{I'I}N_{II}^{-1}.
 \tag{20}
\]
In \(v(Z-t)>s_0\) the only possible pole is at \(t\), since all
offsets have absolute value at most \(r<2^{s_0}\). It is simple at
worst, as \(N_{II}\) is unit triangular and regular at \(t\).
Its residue has valuation at least \(p\) by
[BC1 (17)](BUZZARD_CALEGARI.md#continuing-the-off-diagonal-factors)
applied in the step ending at \(p\). Indeed the average of the
\(E_i(t)\) on \(I\) equals \(p\) by the meeting of its mean with the
midpoint at \(p\).

At \(s_0\) a jump of length \(l>0\) within \(A\) in either \(N\)
has valuation at least \(2l-s_0\). In BC1 (5)–(6) the \(l\)
consecutive denominators cost at most \(v((l-1)!)+s_0\) by counting
multiples at each level through \(s_0\). The numerator bound applies
at this Gauss depth because the consecutive products have lengths
at most \(2r<2^{s_0+1}\), so all levels needed for their factorial
bounds are counted. The upper numerator involving \(2Z\) has at
least the same truncation depth. Expanding the triangular inverse
in chains of at most \(R\) jumps now yields
\[
 w_{s_0}(P^N_{I',I})\ge 2(D_0-R)-(R+1)s_0\ge2.
\]
The right side before the last inequality is six at \(R=1\) and
increases for \(R\ge1\), since \(D_0=2^{2R+1}\) and \(s_0=2R+2\).
Subtract the polar term at \(s_0\) and restore it at \(s_1\).
Its valuation at both depths is at least two. This proves (20).

Factor \(2H_A\) over the blocks at \(s_1\). Its first diagonal factor
has valuation at least zero, by the endpoint difference one. All
others have larger means. In the two off-diagonal outer corners
(20) gives valuation at least two. In the lower right corner the
direct term from \(I'\) has valuation at least four. Any earlier
contribution has two strictly positive off-diagonal valuations,
each at least one since \(s_1\) is integral. Thus all three corners
outside \(I\times I\) in (19) have valuation at least two at \(s_1\).
The polar term \(2\gamma J/(Z-t)\) also has valuation two there.
After subtraction the regular remainder retains the bound at \(K\).
The polar term at \(K\) is a unit times the reversal, and triangularity
gives the exact first corner \(U_I\). This proves (19).

For \(x\) as in (18), \(\bar x\ne1\) at this step. The middle
\(x-J\) is invertible modulo two. Eliminating it changes the outer
square only by multiples of four. By (19) its determinant, up to a
unit and modulo four, is
\[
           \det\big((x-u_*^2/x)1_m-U_I\big).
\]
The new argument reduces to a root of \(\phi_{n-2}\), and
\(v(K-t_0)=p_0\). Induction proves (18).

### Passing through the other slopes

Suppose now that \(A\) survives and has slope \(\mu\). In the
[classical factorization of BC1](BUZZARD_CALEGARI.md#returning-to-the-classical-space)
write the matrix after conjugation as \(T=W\operatorname{diag}(B_J)\),
where here \(J\) ranges over final blocks. We have
\[
           W\equiv1\bmod2,\qquad W_{JJ}\equiv1_{|J|}\bmod4.
 \tag{21}
\]
Indeed the classical basis matrices \(V_0^{-1},V\) are the identity
with the indicated padding modulo **four**, from their columns
\(G^j(1+4G)^{K-3j-e}(1-8G)^e\). The two remaining triangular factors
have identity diagonal blocks and even off-diagonal entries by BC1
(12). Their product gives (21), since a return to the same block
uses two such entries. The classical correction absorbed on the
right also vanishes modulo four. Its valuation is at least \(6d+5\)
before division, and the BC1 pivot bound gives at most
\(4d+v((d-1)!)+d+2\le6d+1\) for any mean. The normalized diagonal
blocks have integral inverses.

Divide each column of \(2^\mu x-T\) belonging to \(J\) by
\(2^{\min(\mu,\mu_J)}\). The resulting determinant is the primitive
slope polynomial of [QF1 (1)](BUZZARD_FIELDS.md#a-standalone-quartic-certificate)
at \(x\), since the minimum coefficient height after slope scaling
is the sum of \(\mu_J-\mu\) over earlier columns. All off-diagonal
blocks are even. Modulo four the determinant therefore equals the
product of the diagonal determinants, since off-block permutations
use at least two such entries. For a unit \(x\) all factors outside
\(A\) are units, and the factor on \(A\) is
\(\det(x-2^{-\mu}B_A(K))\bmod4\) by (21). Replacing \(U_A\) by this
unit multiple preserves (18) by rescaling \(x\).

At each root of \(\phi_{n-1}\) the reduction has multiplicity two.
Choose a lift \(x\) in the unramified extension of degree \(2^{n-1}\).
In the Taylor expansion of the primitive polynomial about \(x\)
the constant has valuation one, the linear coefficient is even and
the quadratic coefficient is a unit. Thus both roots reducing to
\(\bar x\) have distance of valuation \(1/2\) from \(x\). Equivalently
\(\Phi(\alpha)\) has valuation \(1/2\) for each such normalized root
\(\alpha\), with \(\Phi\) any monic integral lift of \(\phi_{n-1}\),
by separability and \(\Phi(x)\equiv0\bmod2\). This last test takes
place in \(\mathbb Q_2(\alpha)\) itself. The ramification index is
at least two and the residue degree at least \(2^{n-1}\). There are
only \(2^n\) roots over the whole residual factor, with multiplicity,
so equality holds and they form a single simple orbit. The
[simple-eigenvalue argument](BUZZARD_FIELDS.md#eigenvalues-and-fields)
identifies the full field in both families.

## Counting later absorptions

In (12) take the candidates
\[
 h=h_0+Dq,\quad q=0,\ldots,M-1,\qquad
 M=\max\{0,1+\lfloor(d-(2r+1-e+h_0))/D\rfloor\}.
\]
They are disjoint, lie in the classical range, and
\(M=d/D+O(1)\). Each has \(v(K-t)=p\), since
\(K-t=D(u-2q)\). The preceding arguments apply to all of them.

At its first later absorption, say at depth \(s>p\), a candidate
has new parameter \(t'=t+jD\) with \(j\) odd and nonzero by the
new congruence modulo \(2^{p+1}\). If the two ends move out by
\(l_-,l_+\ge0\), then \(l_+-l_-=jD\) and the span is at least
\(r+|j|D\). In fact
\[
              v(K-t')\ge s\ge p+2|j|D.                         \tag{22}
\]
When both ends move the span alone suffices by (14). If an end stays
fixed, its pivot differs from the common mean at contact by precisely
\(\delta\) in absolute value. Thus (14) on the new block supplies
the extra \(\delta\) even in the case of minimum span.

Consequently
\[
        2q\equiv u-j\pmod{2^{2|j|D}}.
\]
For each signed odd \(j\) this eliminates at most
\(M\,2^{1-2|j|D}+1\) candidates. The protected cut at \(d\) in BC1
ensures \(0<K-t'<K\), so only \(p+2|j|D\le\log_2 K\) can occur.
This finite cutoff is essential for summing the rounding errors.
Put \(J_*=\max(0,\lfloor(\log_2 K-p)/(2D)\rfloor)\).
Summing over the two signs and the positive odd offsets gives at most
\[
          M\epsilon_D+2\lceil J_*/2\rceil
 \tag{23}
\]
absorptions. The additive term is \(O(1+(\log K)/D)\). Every survivor gives \(2^n\) forms with the asserted
invariants. Distinct survivors have strictly different final slopes.
This proves (13). The no-carry test fixes \(2n\) bits of \(h_0\)
to zero since \(3r<D\) and \(\sigma(3r)=2n\). The \(D/4^n\) choices
give different classes modulo \(2D\) in \(K\), proving the density
statement of QF4. \(\square\)

The leading loss in (23) is sharp for the translated candidates.
For \(h_0=0\) take the subprogression \(u\equiv3\bmod 2^{2D}\).
For every \(q\equiv1\bmod 2^{2D-1}\) with \(q,q+1\) in range,
put \(r'=r+D,\ p'=p+2D,\ h'=(q-1)D\). The next block has parameter
\(t'=t(q)+D\), where \(t(q)\) is the parameter at \(q\). It contains
both candidates as its end intervals. Indeed \(v(K-t')\ge p'\)
and \(h'\) is a multiple of \(2^{p'-1}>3r'\), so formation at \(p'\)
follows from the carry-free construction. The pairs are disjoint,
giving lost fraction at least \(4\,2^{-2D}-O(1/M)\). The difference
between this leading term and the upper bound is \(O(2^{-6D})\).
An absorbed block may still contribute large degrees by another
mechanism.

## Distribution as the weight varies

For \(d>0\) let \(\mathbb P_k\) give each normalized form mass \(1/d\).
There are different answers for a single weight tending to infinity
and for statistics averaged over weights.

**Theorem QF6 (Tails and limits).**
The distributions of the full degrees \(g\) have no common limit
as even \(k\to\infty\). They are uniformly tight. More precisely,
for integers \(m\ge2\),
\[
 \mathbb P_k(g\ge m)\le \frac Kd (m+\tfrac12)\,4^{1-m}.
 \tag{24}
\]
For \(b\) there is a continuous family of probability laws
\(\nu_e(z)\) on the powers of two, indexed by \(z\in\mathbb Z_2\),
with continuity in total variation. If \(e\) is fixed, \(K\to\infty\)
in the ordinary sense and \(K\to z\) dyadically, the law of \(b\)
tends to \(\nu_e(z)\). Averaging the laws of \(b\) equally over
even weights, or pooling all their forms up to a weight cutoff, gives
the same limit
\[
             \frac12\sum_{e=0}^1\int_{\mathbb Z_2}\nu_e(z)\,dz ,
 \tag{25}
\]
with normalized Haar measure. It has unbounded support. Moreover
as \(n\to\infty\), using \(\delta=0\) in (11),
\[
 \limsup_{k\to\infty,\ k\ {\rm even}}\mathbb P_k(b\ge2^n)
            \ \sim\ 2^n/D_n .                               \tag{26}
\]

*Proof.* By [M18](MAEDA_DYADIC_EXPONENT.md) the power-of-two weights
have all slopes distinct and \(g=1\) throughout. QF4 for \(n=1\)
gives a positive proportion with \(g=2\) along another sequence.
This excludes a common limit even for \(e=0\).

For \(L\ge2\) the fraction of indices in final nonsingletons with
\(P=v(K-t)\ge L\) is at most
\[
                     B_L=\frac Kd\,\frac{L+3}{2}\,2^{-L}.      \tag{27}
\]
Indeed their centres \(t\) are distinct since the blocks are disjoint.
There are at most \(K/2^j\) with \(P\ge j\), by counting positive
multiples \(K-t\). Each has size at most \(1+P/2\). Sum \(1+L/2\)
per block, then an extra \(1/2\) for each level \(j>L\) reached.
Since every local orbit lies in one slope, \(g\ge m\) forces
\(P\ge2(m-1)\) by (14). This gives (24), with \(K/d\le6\).

For the law of \(b\) stop the BC1 mergers at depth \(L\). Give each
index of a nonsingleton with \(P<L\) the same probability vector,
the degrees of the roots of (16) or of the pure reversal, counted
with multiplicity and divided by the size of the block. Use the
point mass at one on all other indices. This prescription uses
the history through \(L\) only. In particular at a block's last
congruent depth \(P\), it records whether the merger happened
exactly at \(P\), and in that case uses the left block's record.
A final singleton is labelled correctly. A block which changes later
is contained in a final block with \(P\ge L\). Hence averaging the
labels on \(1,\ldots,d\) gives total variation error at most \(B_L\).

The labels are periodic in the index with period \(2^L\), determined
by \(e\) and \(K\bmod2^L\). To see this, start with all singletons.
In the step ending at \(l\le L\), BC1 uses the intervals at integers
\(t\equiv K\bmod2^l\) with \(Q_a(t)\) free of multiples of \(2^l\).
Shifting indices by \(2^L\) shifts \(t\) by \(2^{L+1}\) and \(Q_a\)
by \(2^L\), preserving the test and every valuation in the accepted
ranges. Inside a range the means relative to the midpoint are
determined by the averages of \(s-E_i(t)\) on the left blocks,
their negatives on the right, and zero in the middle. These determine
every merger including endpoint ties. Exterior cuts persist. For the
left boundary one can run this rule on all integer indices with all
integer \(t\). No accepted nonsingleton crosses from \(a\le0\) to
\(c\ge1\), since then \([2a-c+e,2c-a+e)\) contains zero. On the
positive half the rule therefore agrees with BC1, and its cut at
\(d\) is protected. This proves periodicity including the history
used for the labels.

Call the average over a period \(\nu_{e,L}(K)\). The error relative
to the classical law is at most \(B_L+2^L/d\). For any
\(z\in\mathbb Z_2\) compare two such averages at levels \(L'\ge L\)
on arbitrarily large integers \(K\equiv z\bmod2^{L'}\). The triangle
inequality and \(K/d\to3\) show they are uniformly Cauchy in total
variation, with error \(O(L2^{-L})\). Their uniform limit is
continuous, and the same estimate with fixed \(L\) proves the stated
convergence. For fixed \(L\) each residue class occurs equally often
asymptotically, also with weights \(d=K/3+O(1)\) by summing arithmetic
progressions. Passing to the uniform limit gives (25). By QF4 with
\(\delta=0\) the mass at \(2^n\) in (25) is at least
\((1-\epsilon_{D_n})2^n/(2\cdot4^n D_n)\).

Finally let \(n\ge2\), \(r=r_n,\ D=D_n,\ R=r_{n-1},\ D_0=D_{n-1}\)
in the unramified sequence. If a block supports \(b\ge2^n\) and
has span less than \(r+D_0\), the proof of QF5 forces its left
block to have span exactly \(R\) and \(P_0=2R\). Otherwise the
jump is at least \(2D_0\). The jump is then an odd multiple of
\(D_0\), hence exactly \(D_0\), giving span \(r\). Iterating at
minimum span shows there are exactly \(2^n\) roots of degree at
least \(2^n\) there, from a single \(\phi_n\). The initial case
uses the unique pair producing \(\phi_1\) at span one. By (14)
the left block has zero endpoint difference, so \(P=E_a(t)\).

All these \(t\)'s agree modulo \(D\) with \(K\), so their \(a\)'s
agree modulo \(D/2\). Their intervals \(Q_a(t)\) of length \(3r<D/2\)
are translates by multiples of \(D/2\). If none contains a multiple
of \(D/2\), their \(E_a(t)\)'s are identical. Exact valuation
\(P=E_a(t)\ge2r\) then fixes \(t\) modulo at least \(2D\). Otherwise
each interval has such a multiple, giving \(E_a(t)>2r\) since
the level \(2r-1\) contributes an extra multiple over the factorial
bound (17). Again \(t\equiv K\bmod 2D\) in this latter case.
Thus at most \(d/D+1\) blocks of minimum span qualify. All longer
ones together cost at most \(B_{2(r+D_0)}\), which is
\(o(2^n/D)\) as \(n\to\infty\), uniformly in \(k\). QF4 gives the
matching lower bound in (26). \(\square\)

## Remaining questions

The full degree is at most \(1+\lfloor\frac12\log_2(K-2)\rfloor\)
by (14). Its running maximum is at least the staircase (15).
Closing this gap requires information beyond the first residual
factors. In particular the following remain unresolved here.

* Must \(f_2\) be a power of two even on the repeated factors not
  separated by (18)?
* Can the ramification indices exceed every bound?
* What is the optimal growth of the running maximum of \(g\)?
* Do the full degrees have a limit after averaging over weights,
  or along every convergent dyadic weight sequence at fixed \(e\)?
  Bound (24) prevents loss of mass at infinity but does not settle
  the lifting of repeated factors.

## Exact controls and scope

Run from the root with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python -B research/arithmetic/check_buzzard_field_density.py
~~~

The [checker](check_buzzard_field_density.py) uses the [Fourier and
isolation routines](check_buzzard_fields.py) of QF2. The internal run
gave the following results.

* Every even weight from 12 to 320 was included, skipping the empty
  space at 14. Full Fourier characteristic polynomials agreed with
  the recursive residual rule for 1568 singleton, 216 two-index and
  18 three-index blocks. To read the pre-merger hull on a block of
  size \(m\), the checker uses depth \(P-1/(m+1)\). Merger depths
  there are averages of integral energies over at most \(m\) indices.
* For \(n=1,\delta=h_0=0\), both orientations and odd \(1\le u\le1027\),
  the final hull computed directly from BC1 (1) retained 175694
  candidates and absorbed 780. Every loss passed the congruence test.
  At \(u=1027\) exactly \(q=1,2,129,130,257,258\) disappeared in
  each orientation.
* The isolated unit factors modulo 16 passed the ramified quadratic
  test at 46 and 52, the simple quartic test at 4286 and 4292
  (\(h=16\)), and the ramified quartic test at 2097518 and 2097524
  (\(h=32\)). The last two used Fourier prefixes of sizes 105 and
  95. The test rejected an exact square, a perturbation by four
  and a factor of multiplicity three.
* In the third ramified step \(r=524297\), for \(h=0,32\), the
  reflected prefix sums from BC1 (14) were nonnegative, with
  equality in the left half exactly at lengths \(2,8,10\).
  This tests the merger geometry only.

The infinite statements use the written proofs and the internal
theorems BC1, QF3 and M18. The check is finite and shared code
limits its independence. No independent replay, external review
or formal verification is recorded.
