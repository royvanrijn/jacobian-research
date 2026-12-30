# An unknotting crossing conjugated by long powers

Put \(A=\sigma_1,B=\sigma_2,C=\sigma_3\) in \(B_4\), and set
\(X=AC^{-1},\ Y=BXB^{-1}\). Take any nonempty word
\[
  W=D_1^{m_1}\cdots D_k^{m_k},\qquad
  D_i\in\{X,Y\},\quad D_i\ne D_{i+1},\quad |m_i|\ge3.
\]
Write \(S=\sum_i|m_i|\). For either sign \(\epsilon=\pm1\), let
\[
 \beta_\epsilon(W)=W B^{2\epsilon}W^{-1}B^{-\epsilon}AC,\qquad
 K=\widehat{\beta_\epsilon(W)} .
\]

**Theorem.** These knots have unknotting number one. In the
[trace convention](FOUR_BRAID_WRITHE_FIVE.md#a-necessary-trace-equation)
their Jones polynomials have highest \(t\)-degree
\[
 \deg V_K=2S-k+
 \begin{cases}
 4+{\bf1}_{D_1=Y}&\epsilon=1,\\
 2&\epsilon=-1 .
 \end{cases}                                                     \tag{1}
\]
There is no bound on the number, signs or sizes of the power blocks.
The result uses no generic faithfulness theorem.

**Limitation of finite tests.** Fix positive integers \(N,r\) and either
sign. Infinitely many distinct examples have braid index exactly four
and, for **every** integer \(j\), their associated oriented bandings satisfy
\[
 (t^N-1)^r\ \big|\ P_{K_j}(v,x-x^{-1})-1,\qquad t=x^2,            \tag{2}
\]
in \(\mathbb Z[v^{\pm1},x^{\pm1}]\). Here \(K_0\) is the unknot and
\(K_{\pm1}\) on the appropriate side is \(K\). Thus the Jones
polynomials of all members agree with 1 through order \(r-1\) at
each prescribed root. The full folded braid of the original knot
is fixed, equal to \(B^\epsilon A^2\), the fold of an unknot of the
same writhe. The visible smoothing also has fixed fold \(A^2\),
since one \(B^\epsilon\) remains after smoothing and cancels
\(B^{-\epsilon}\) under the fold. Its trace at \(-1\) is 2,
precisely a case where [exact equality forces unknots](FOUR_BRAID_UNKNOTTING_ONE.md#a-rigidity-theorem-for-a-visible-crossing).
Equation (2) is a congruence, and (1) precludes the exact unit identity.

[Rideout, Theorem 1 and “Matching derivatives on four strands”](https://github.com/prideout/math/blob/main/notes/0009/four-braid-reduction.md#matching-derivatives-on-four-strands)
gives four-braid examples matching any finite Jones derivatives at
roots of unity. We use the same folding-kernel generators and
commutator principle. Conjugating a single full twist enforces
unknotting number at most one. A degree calculation works uniformly
for all the words above, and interpolation at four values of \(v^2\) gives
the simultaneous two-variable statement for the band family.

## A unique term of highest degree

Changing one of the two indicated \(B\)-crossings cancels the pair,
leaving \(B^{-\epsilon}AC\), which destabilizes to the unknot.
The permutation is a four-cycle. Folding \(C\mapsto A\) kills \(W\).
Compare with the unknot \(B^\epsilon AC\) in
[the single trace equation](FOUR_BRAID_UNKNOTTING_ONE.md#the-single-trace-equation).
Writing \(M\) for the three-dimensional block and \(w=2+\epsilon\)
gives
\[
 V_K-1=\frac{t^{(w+1)/2}(t+1+t^{-1})}{1+t}
 \left(\operatorname{tr}M(\beta_\epsilon(W))-
       \operatorname{tr}M(B^\epsilon AC)\right).                 \tag{3}
\]

Work over \(\mathbb Q(t)\) with degree of a nonzero fraction equal
to numerator degree minus denominator degree. The bases for \(X,Y\)
respectively are the columns of
\[
 U=\begin{pmatrix}
 t^{-1}&0&1/(1+t)\\
 0&0&1\\
 0&1&t/(1+t)
 \end{pmatrix},\qquad
 V=M(B)U\operatorname{diag}(1,1,t^{-1}).
\]
In its own basis each power has diagonal
\(((-t)^m,(-t)^{-m},1)\). Between consecutive diagonals in the
cyclic trace of \(W B^{2\epsilon} W^{-1} B^{-\epsilon} AC\) insert
either a basis change or a matrix of
\(H=B^{2\epsilon}, J=B^{-\epsilon}AC\) in the adjoining basis.
For example \(H\) sits between the last diagonal of \(W\) and its
inverse, in the same basis on both sides.

Here are all entrywise degrees, with a matrix subscript denoting
the basis, e.g. \(H_U=U^{-1}M(H)U\). Every entry is nonzero.
They follow by multiplication from the two bases above. In particular
one can use
\[
 U^{-1}M(B)U=\begin{pmatrix}
 1/(t+1)&-t/(t+1)&t(t^2+1)/(t+1)^2\\
 -t/(t+1)&1/(t+1)&t(t^2+1)/(t+1)^2\\
 1&1&-t(t-1)/(t+1)
 \end{pmatrix},\qquad M(AC)_U=\operatorname{diag}(-t,-t,1).
\]
\[
\begin{array}{c|c|c}
 & U & V\\ \hline
 \text{change to the other basis (row basis shown)}
 &\deg(U^{-1}V)=\begin{pmatrix}-1&0&0\\0&-1&0\\0&0&0\end{pmatrix}
 &\deg(V^{-1}U)=\begin{pmatrix}0&-1&0\\-1&0&0\\0&0&0\end{pmatrix}\\[3pt]
 H,\ \epsilon=1
 &\begin{pmatrix}1&1&2\\1&1&2\\1&1&2\end{pmatrix}
 &\begin{pmatrix}1&1&1\\1&1&1\\2&2&2\end{pmatrix}\\[3pt]
 H,\ \epsilon=-1
 &\begin{pmatrix}0&-1&0\\-1&0&0\\-1&-1&-1\end{pmatrix}
 &\begin{pmatrix}0&-1&-1\\-1&0&-1\\0&0&-1\end{pmatrix}\\[3pt]
 J,\ \epsilon=1
 &\begin{pmatrix}1&0&0\\0&1&0\\0&0&-1\end{pmatrix}
 &\begin{pmatrix}0&1&1\\1&0&1\\1&1&1\end{pmatrix}\\[3pt]
 J,\ \epsilon=-1
 &\begin{pmatrix}0&1&1\\1&0&1\\1&1&1\end{pmatrix}
 &\begin{pmatrix}0&1&1\\1&0&1\\1&1&1\end{pmatrix}
\end{array}
\]

In the trace expansion choose one of the three indices at each
of the \(2k\) diagonals. At any diagonal, switching to its unique
largest entry in degree gains at least three. In the two neighboring
matrices this changes one row choice and one column choice, costing
at most one each by the table. Thus the unique largest term uses all
preferred indices. This comparison also works for \(k=1\).

The preferred index of an inverse interchanges 1 and 2. Hence the
two basis changes at each internal boundary of \(W\) and its reverse
contribute a total of \(-1\), for either ordering and both possible
relative signs. The \(H\) entry is off-diagonal of degree \(\epsilon\),
and the \(J\) entry has degree zero for \(D_1=X,\epsilon=1\) and one
otherwise. The trace degree is therefore
\[
 2S-(k-1)+\epsilon+{\bf1}_{D_1=Y\ \mathrm{or}\ \epsilon=-1}.
\]
It exceeds the degree of the comparison trace, at most three by the
three Artin letters. Substitution in (3) gives (1), proving
nontriviality and therefore exact unknotting number one.

## Matching any finite set of derivatives

Let \(m\ge4\) run over multiples of \(2N\). Start with
\(W_1=[X^m,Y^m]\) and define
\[
      W_{i+1}=[W_i,X^m W_i X^{-m}],\qquad [a,b]=aba^{-1}b^{-1}.
\]
In the abstract free group on \(X^m,Y^m\) these words remain
nontrivial. Indeed a nontrivial word acts by translation on its axis
in the Cayley tree. A commuting nontrivial conjugate has the same
axis, so commutation here would force \(X^m\) to preserve that axis.
The only invariant line of this generator is its own axis, whose
translations in the group are powers of the generator. But every
\(W_i\) has zero abelianization. This proves the induction. Free
reduction thus gives a nonempty alternating list of blocks with
exponents nonzero multiples of \(m\), as required for (1).

At any \(N\)-th root \(t\ne-1\) the matrices \(M(A),M(C)\) are
diagonalizable with eigenvalues \(1,-t\), hence \(M(X^m)=I\).
At \(-1\), \(M(X)=I+(e_1+e_3)e_2^T\). The added matrix squares
to zero and \(M(B)\) fixes \(e_1+e_3\). Thus this matrix and its
\(B\)-conjugate have product zero in both orders. It follows that
\(M(W_1)=I\) at all these roots, including \(-1\) if present.
The identity
\[
 [G,H]-I=((G-I)(H-I)-(H-I)(G-I))G^{-1}H^{-1}
\]
shows that \(M(W_i)-I\) vanishes entrywise to order at least \(2^{i-1}\).
The same order holds for the trace difference in (3), which is zero
when the inserted conjugator is identity. Division by \(1+t\)
costs at most one order.

Choose \(2^{i-1}\ge r+4\). Then \(V_K-1\) vanishes to order at least
\(r+3\) at every \(N\)-th root. To see the extra information about
HOMFLY-PT, use the [four-point argument](FOUR_BRAID_UNKNOTTING_ONE.md#which-data-survive-twisting)
on \(v^{3-w}(P_K(v,x-x^{-1})-1)\) as a cubic or lower in \(v^2\).
At \(v^2=t^{\pm1}\) its values are zero. At \(v^2=t^{\pm2}\) its values
are Laurent monomials times \(V_K(t^{\pm1})-1\). Lagrange interpolation
divides each value by a product of three differences of distinct
monomials in \(t\), each with at most a simple zero at a nonzero
point. This loses at most three orders, even where points coalesce.
Thus all coefficients vanish to order at least \(r\) there. The
coefficients are integral Laurent polynomials in \(t\) by evenness in
the skein variable. Monic division gives the claimed integral
divisibility. The band recurrence (1) of the linked argument now
gives (2) for every \(j\), with no division in \(t\).

Finally specialize \(v=1\). The Alexander polynomial agrees with 1
at \(-1\) and through order two at 1 if we started instead with
\(2N\) and \(\max(r,3)\), which preserves (2). Thus the determinant
is one and \(a_2=0\). The
[three-braid test](Y2_TANGLES.md#a-braid-index-restriction) and (1)
give braid index exactly four. For fixed recursion depth the reduced
block pattern is independent of \(m\), so (1) gives distinct degrees
as \(m\) increases.

## Replay

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_bands.py
~~~

The [checker](verify_four_braid_bands.py) uses the displayed matrices
over \(\mathbb Q(t)\). Internal replay checked the smoothing and
central-element identities, seven folded controls, the symbolic obstruction
modulo five, the six nonsingular residue controls, all 90 nonzero
entries and their degrees, row and column variations, and all paired
internal transitions. As a separate control it computed (3) directly
for either first letter, either sign and exponents \(3,-3\) (single
blocks) or \((3,-4)\) (two blocks). All twelve degrees and the
normalizations at 1 agreed. The unique largest term and commutator
arguments supply the unbounded statements. There has been no
independent replay, external review or formal verification.
