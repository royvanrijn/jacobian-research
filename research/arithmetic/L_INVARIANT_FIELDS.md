# Local fields from signed L-invariants at two

At weight **12350**, each sign of \(a_2\) has six newforms with
\(v_2(\mathcal L_f)=-2060\), the minimum. The polynomial of the six
residues of \(2^{2060}\mathcal L_f\) is
\[
             X^6+X^5+X+1=(X+1)^2(X^4+X^3+X^2+X+1).
\]
Four forms in each sign give one unramified quartic orbit. The
repeated linear factor leaves the other two local fields undetermined
by this reduction.

The same construction gives **every unramified degree \(2^h\)**,
\(h\ge1\), in each sign. The weight derivative at a merger retains
the preceding corner of [QF3](BUZZARD_FIELDS.md#an-iterated-merger).
The reversal supplies the two sign factors. Removing them recovers the
corner polynomial itself, one application of \(\mathcal Q\) earlier
than in the displaced classical weight.

[Anni–Böckle–Gräf–Troya, arXiv:1807.10082v2, pp. 2, 5–7](https://arxiv.org/pdf/1807.10082v2)
explain the field question and recover the signed polynomial from
Fredholm derivatives. [Chenevier, arXiv:0708.2046v2, Corollary (ii)](https://arxiv.org/pdf/0708.2046#page=3)
identifies special forms from their sign and invariant at a fixed weight. Neither step
computes the residual factors in a family of weights. The additional
step here is to reduce the Fredholm series with the **weight variable
still free**, including the terms inside a straight segment.

## The signed polynomial at a merger

Use \(v=v_2,\ v(2)=1\) and a fixed embedding in \(\overline{\mathbb Q}_2\).
Take the normalized cuspidal newforms of trivial character on
\(\Gamma_0(2)\), counted once per eigenline. Use the Fontaine–Mazur
invariant with logarithm zero at 2. Keep the notation of
[BP2 (1)–(10)](L_INVARIANTS_TWO.md),
\[
 k=4K+2e\ge12,\quad e=0,1,\quad c=2K+e-1,\quad d=\lfloor(K-e)/3\rfloor,
 \quad n=K-1-2d,\quad m=\lfloor n/2\rfloor,\quad R=\lfloor\log_2 K\rfloor .
\]
Sign \(\sigma\) means \(a_2(f)=\sigma 2^c\). Write
\(\tau_1\ge\cdots\ge\tau_m\) for the depths from the lower hull in
BP2 (1). For a distinct depth \(P>R\) in this list set
\[
 j_0=\#\{i:\tau_i>P\},\quad l=\#\{i:\tau_i=P\},\quad
 a=d+j_0+1,\quad I=[a,a+l-1],\quad A=[a,K-a],\quad N=|A|=n-2j_0 .
 \tag{1}
\]
Thus \(2l\le N\). For the rational triangular factors \(C=LDR\) of
[BC1 (4)–(5)](BUZZARD_CALEGARI.md#triangular-factors-as-rational-functions)
write \(B_S=L_{SS}D_S R_{SS}\) on an interval \(S\). Earlier indices
have already been eliminated. The prime denotes \(d/dZ\) at \(Z=K\)
in the chart \(Z=K+t,\ k'=k+4t\).

**Proposition LF1 (Signed residues).**
Every such \(P\) is an integer. The matrix \(2^{P-c}B_I'(K)\) is
integral with invertible reduction \(M\). For **each** sign,
\[
 \prod_{\substack{a_2(f)=\sigma2^c\\ v(\mathcal L_f)=-P-2}}
       \bigl(X-\overline{2^{P+2}\mathcal L_f}\bigr)
             =\det(X\,\mathrm{Id}_l-M).
 \tag{2}
\]
The right side comes from just the \(l\) rows and columns in \(I\).

### The linear term of the reflected block

*Proof.* At Gauss depth \(s=P\) about \(K\), \(A\) is a single block of mean
\(c\). For \(s=P-\epsilon>R\) sufficiently close to \(P\), \(I\) is
its leftmost block, of mean \(c-\epsilon\). All others inside \(A\)
have strictly larger means. Indeed these are precisely the maximal
constant runs in [BP2.1 (2)](L_INVARIANTS_TWO.md#separation-depths),
using its proof for the pivot hull, including the two exterior cuts.
In particular \(2\max I<K\). The pivots on \(I\) have simple zeros
at \(K\) and both triangular factors there are regular by BC1 (4)–(5).
Thus
\[
 B_I'(K)=L_{II}(K)\operatorname{diag}_{i\in I}(D_i'(K))R_{II}(K).
 \tag{3}
\]

To see that \(P\) is integral, observe that the first pivot has
valuation \(c+s-E_{j_0+1}\) by BP2 (1), so its excess over the mean
of \(I\) is \(\eta=P-E_{j_0+1}\). For a singleton this is zero.
Otherwise put \(t_0=\min I+\max I<K\). Then \(P_0=v(K-t_0)\le R<s\),
and [BC1 (14a)](BUZZARD_CALEGARI.md#the-geometry-of-one-step)
gives \(\eta=P_0-E_a(t_0)\), an integer in the notation of BC1 (7).

The entire matrix \(B_A\) is regular for \(v(Z-K)>R\). In BC1
(4)–(5) every possible integral pole has offset between 1 and
\(2\max A<2K\), so the only candidate in this disc is \(K\).
[BC1 (9)](BUZZARD_CALEGARI.md#what-survives-at-a-pole) removes that
pole and gives \(2^{-c}B_A(K)=(-1)^{e+1}J_N\), where \(J_N\)
is reversal. Expand \(2^{-c}B_A(K+t)=\sum_{b\ge0}C_b t^b\).
At \(s=P-\epsilon\), the block factorization of \(B_A\) over its
constituent blocks has both exterior triangular factors equal to the
identity modulo the maximal ideal by BC1 (12). This follows by
factoring \(L_{AA}\) and \(R_{AA}\) by their diagonal blocks.
Consequently \(w_s(2^{-c}B_A)\ge-\epsilon\), strictly outside
\(I\times I\). Any term from the least block reaching outside that
corner uses an off-diagonal entry of positive valuation. Hence
\[
                   v(C_b)+bP\ \ge\ (b-1)\epsilon ,
\]
again strictly outside the corner. The Taylor bound follows since
the series converges on this closed disc and the Gauss valuation
is the minimum over its terms. Thus only the constant and linear
terms survive at depth \(P\). Triangularity identifies the leading
square with \(B_I\), giving
\[
 \overline{2^{-c}B_A(K+2^P T)}
       =J_N+T\operatorname{diag}(M,0),\qquad
 M=\overline{2^{P-c}B_I'(K)}.                                 \tag{4}
\]
Finally \(\sum_{i\in I}v(D_i'(K))=l(c-P)\), by summing
\(s+v(D_i'(K))\) over the block just before the merger. Equation
(3) therefore gives a unit scaled determinant.

### From the corner to both signs

Let \(F(t,X)\) be the actual cuspidal Fredholm determinant with
spectral variable \(2^{-c}X\), as in BP2.3. Write \(H\) for the shifted
height at degree \(d\) at \(t=0\). Set
\[
 h=H+\sum_{i=1}^{j_0}(P-\tau_i),\qquad
 \det(1+Y M)=\sum_{b=0}^l q_bY^b .
\]
Here \(h\) is the sum of the shifted block means before \(A\), counted
with multiplicity, by BP2.1. We claim the following identity in
\(\mathbb F_2[T,X]\).
\[
 \overline{2^{-h}F(2^P T,X)}
    =T^{j_0}X^{d+j_0}
       \sum_{b=0}^l q_b (TX)^b(1+X)^{N-2b}.                   \tag{5}
\]

Work over the completion of \(\mathbb Q_2(T)\) for the unit Gauss
valuation, keeping the residue \(T\) transcendental. As in
[G2, passage to the Fredholm series](GHOST_TWO.md#from-finite-blocks-to-every-fredholm-slope),
take finite squares ending at block ends past \(A\). Conjugating
off the lower block triangular factor leaves the block diagonal
times a matrix reducing to the identity by BC1 (12). The row
valuation bounds after scaling are strictly negative before \(A\),
zero on \(A\) and strictly positive later. In a principal minor,
only all earlier indices, an arbitrary subset of \(A\) and no later
indices can achieve \(h\). Scaling each block's rows by its bound
(over an extension if necessary) gives block diagonal reduction.
Thus the common earlier factor after normalization is the reduction of
\(2^{-h}\prod_{i<a}(2^{-c}D_i(K+2^P T))\), since each complete
block has determinant the product of its pivots. It equals \(T^{j_0}\).
Indeed the first \(d\) pivots have neither zero nor pole at \(K\)
and the next \(j_0\) have a simple zero. All other linear factors
have constant leading residues by the offset bound of BP2.1. The
remaining unit scalar reduces to one.

The contribution on \(A\) is the determinant of one minus \(X\)
times (4). Reverse the order of the last \(l\) coordinates.
The middle reversal contributes \((1+X)^{N-2l}\). The outer two
groups give by a Schur complement
\(\det((1+X)^2\mathrm{Id}_l+TXM)\). Expanding gives (5) on
every such square. The principal minor bound of
[G2.1 (19)](GHOST_TWO.md#the-cuspidal-fredholm-determinant)
applies in Gauss norm as well. A set \(S\) costs at least
\(2\sum_{i\in S}i-c|S|-h\) after normalization. This tends to
infinity with \(\max S\), since the negative summands occur only
at finitely many indices. Hence (5) passes to the limit. The reduced
analytic series is a polynomial and embeds in \(\mathbb F_2(T)[X]\),
so the computation retains its separate \(T\)-coefficients.

Write \(F_j=[t^j]F\). For \(j=j_0+b,\ 0\le b\le l\) we have
\(j\le m\). Divide **in characteristic zero** as in
[BP2.2 (7)–(8)](L_INVARIANTS_TWO.md#a-signed-transfer-from-the-newton-polygons),
\[
 F_j=(1-X)^{a_+-j}(1+X)^{a_--j}Q_j,\qquad
 Q_j(\sigma)=2^{2j}Q_0(\sigma)e_j^\sigma .
\]
Here \(a_\pm\) are the two sign dimensions, \(e_j^\sigma\) the
elementary symmetric functions of the invariants of sign \(\sigma\),
and the parameter in BP2.2 is \(z=-2\). Both factors have Gauss
norm one. Thus \(2^{Pj-h}Q_j\) is integral by (5) and reduces to
\(q_b X^{d+j}\) on cancelling \((1+X)^{n-2j}\). This holds also
when \(q_b=0\). Since \(2^{-H}Q_0\) reduces to \(X^d\), evaluation
at either sign gives
\[
             \overline{2^{(P+2)j+H-h} e_j^\sigma}=q_b .        \tag{6}
\]
To identify these coefficients, expand
\(2^{H-h}\prod_f(1+2^{P+2}\mathcal L_f Y)\) in the chosen sign.
By BP2.3 the \(j_0\) factors of negative scaled valuation have
total valuation \(h-H\). After normalization they contribute just
a nonzero scalar times \(Y^{j_0}\) on reduction. Factors of positive
scaled valuation contribute one, and precisely \(l\) unit factors
remain. The scalar is \(q_0=1\) by (6). Reversing the polynomial
of degree \(l\) after removing \(Y^{j_0}\) proves (2). This also
accounts for any extra rank on the larger side. \(\square\)

## Unbounded degrees in each sign

**Theorem LF2 (Unramified orbits).**
Set \(r_1=1,\ r_{h+1}=r_h+2^{2r_h}\). For each \(h\ge1\) take
\[
 r=r_{h+1},\qquad K=3r+2-2e,\qquad k=4K+2e,\qquad e=0,1 .
 \tag{7}
\]
For each \(\sigma=\pm1\), the minimum \(v(\mathcal L_f)\) is
\(-2r-2\), with multiplicity \(r_h+1\). On scaling by \(2^{2r+2}\),
the polynomial of these residues is \(P_h\) of QF3. It contains
\[
 \phi_h=\mathcal Q^h(X+1),\qquad
       \mathcal Q(g)=X^{\deg g}g(X+X^{-1})
\]
exactly once. The forms reducing into this factor through their
scaled invariants constitute one orbit per sign over \(\mathbb Q_2\).
Their full local coefficient field equals
\(\mathbb Q_2(\mathcal L_f)\), unramified of degree \(2^h\).

*Proof.* We have \(d=r-e,\ n=r+1,\ a_+=a_-=(r+1)/2\).
Take the **centre** of [QF3 (5)–(8)](BUZZARD_FIELDS.md#geometry-with-translated-indices),
with zero translation and index \(h+1\). Here \(P=2r>R\) as
\(r\ge5\). At depth \(P\) the entire interval
\([d+1,K-d-1]\) is a block. Just before \(P\), its left block
is \([d+1,d+1+r_h]\) of mean \(c+s-P\). By BP2.1 this gives
\(\tau_1=P,\ j_0=0,\ l=r_h+1\).
At \(Z=K+2^P\) the scaled first pivot is a unit by BC1 (10) and
QF3 (7). Thus QF3 (8) gives
\[
 \overline{2^{-c}B_A(K+2^P)}
     =J_{r+1}+\operatorname{diag}(M_h,0)
\]
for the QF3 matrix \(M_h\). Comparison with (4) at \(T=1\)
gives \(M=M_h\). This substitution is valid on the regular block.
Knowing a single value at \(T=1\) without the linearity proof
would not determine the derivative in characteristic two.

By LF1 the polynomial is \(P_h=\det(X\,\mathrm{Id}-M_h)\).
For clarity, \(P_0=X+1\), and with \(l_0=1,\ l_i=r_i+1\) for
\(i\ge1\), [QF3 (10)](BUZZARD_FIELDS.md#doubling-a-simple-factor)
gives
\[
 P_i=(X+1)^{l_i-2l_{i-1}}\mathcal Q(P_{i-1}).
\]
The trace argument there starts from 1. If \(\beta\) and its inverse
both have absolute trace one, \(x^2+\beta x+1\) is irreducible
over \(\mathbb F_2(\beta)\), since the Artin–Schreier right hand
side \(\beta^{-2}\) has trace one. Both a root and its inverse have
relative trace \(\beta\), so the argument iterates. Each root
recovers its predecessor by addition of its inverse. Thus \(\phi_i\)
has degree \(2^i\) and is irreducible. Multiplicativity of
\(\mathcal Q\) shows that the added linear factors can give only
lower iterates, proving simplicity.

### Why these are the full fields

Write \(E_f=\mathbb Q_2(a_j(f):j\ge1)\). These are special points in
[Chenevier, pp. 2–3](https://arxiv.org/pdf/0708.2046#page=2),
since the tame level is one, \(p=2\), the weight character is
\(x\mapsto x^k\) and \(a_2(f)^2=2^{k-2}\). Corollary (ii) gives
\(E_f\subseteq\mathbb Q_2(a_2(f),\mathcal L_f)=\mathbb Q_2(\mathcal L_f)\)
and injectivity of \(f\mapsto\mathcal L_f\) at fixed weight and sign.
For the converse, [Lemma 6.1 and §6, formula (4)](https://arxiv.org/pdf/0708.2046#page=17)
give étaleness over weight and the same logarithmic derivative as
BP2.3. In particular the derivative belongs to the residue field
of the point, by taking the ratio of \(dU_2\) and the nonvanishing
weight differential there. It is Galois equivariant because both
functions and the weight coordinate are defined over \(\mathbb Q_2\).
Every local Galois automorphism fixing \(E_f\) fixes the point by its Hecke
eigenvalues, hence fixes this algebraic derivative. This gives
\(\mathcal L_f\in E_f\).

In each sign the set of forms at the indicated minimum is Galois
stable, so the monic polynomial of their scaled invariants lies
in \(\mathbb Z_2[X]\). The \(2^h\) simple roots of \(\phi_h\) lift
uniquely by Hensel in the unramified extension of degree \(2^h\).
Their residues already require that degree. Equivariance and
injectivity now give the asserted orbit and full fields. \(\square\)

## How early a residue can occur

**Corollary LF3 (First weights in the range of LF1).**
Among all forms with \(v(\mathcal L_f)<-R-2\), the residue after
scaling to a unit has minimal polynomial some \(\phi_i\), \(i\ge0\).
For \(h\ge1\) the first weight with residue degree at least \(2^h\)
is \(12r_{h+1}+2\), separately for each sign. This restriction to
the indicated range and to the degree of the residue is essential
to the claim. Repeated residues admit further lifting.

*Proof.* Keep (1). When \(I\) is a singleton, \(M=(1)\).
Otherwise \(P_0=v(K-t_0)\le R\) as in LF1. The block \(I\) was
already present at depth \(P_0\). Its creation at a later step
would require \(t_0\equiv K\bmod 2^{P_0+1}\) by BC1, and blocks
only merge. Put \(H_I=B_I/D_a\). It is regular at \(K\) by (3)
and the simple zeros of the pivots. Then
\[
  2^{P-c}B_I'(K)=2^{P-c}D_a'(K)H_I(K),\qquad
  v(2^{P-c}D_a'(K))=P-E_{j_0+1}=\eta .
\]
Thus \(M\) is the reduction of \(U_I=2^\eta H_I(K)\) of
[QF5 (14)–(16)](BUZZARD_FIELD_DENSITY.md#what-one-sees-at-the-first-residue).
Its proof covers intermediate blocks. They reduce to a reversal,
or to a reversal plus a smaller corner. The recursion gives only
the \(\phi_i\), and a factor \(\phi_i\) with \(i\ge h\ge1\) requires
span \(b=l-1\ge r_h\) by the minimal span induction there.

Now \(P_0\ge2b\) by BC1 (14a). Hence the span \(r'=K-2a\) of
\(A\) satisfies
\[
          r'=b+(K-t_0)\ge b+2^{2b}\ge r_{h+1}.
\]
As \(a>d\), we have \(3a+e>K\), giving \(a\ge r'+1-e\).
Thus \(k\ge12r'+8-6e\). Take \(e=1\) in LF2 for equality. \(\square\)

## Exact controls and scope

Run from the root with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python -B research/arithmetic/check_l_invariants_two.py
~~~

The [checker](check_l_invariants_two.py) computes every depth from
BP2 (1). In (3) it differentiates the single zero factor \(K-Z\)
in [BC1 (4)](BUZZARD_CALEGARI.md#triangular-factors-as-rational-functions).
It multiplies over the rationals **before** reducing the matrix.
At 116 the individual scaled pivots have valuations \(1,-1\).
For \(14,26,38,62,94,116,142\) it also uses
[the signed trace computation and omission bounds](L_INVARIANTS_TWO.md#finite-controls-and-review)
to check every coefficient of (2) in each sign. A point on the
supporting chord contributes one and a point above contributes zero.
In addition to the five controls there, the interior faces at 94 and
142 have \(j_0=1\) and width two. With truncation sizes 32 and 48
the minimum precision margins are \(461/16\) and \(61/4\). They give
\(X^2+X+1\) at valuation \(-14\) and \(X^2+1\) at \(-21\), respectively.

| Weight | First depth | First corner | Polynomial in either sign |
|---:|---:|:---|:---|
| 62 | 10 | \(M_1\) | \(X^2+X+1\) |
| 116 | 19 | \(J_2\) | \((X+1)^2\) |
| 12350 | 2058 | \(M_2\) | \((X+1)^2\phi_2\) |
| 12356 | 2058 | \(M_2\) | \((X+1)^2\phi_2\) |

At 12350 we have \(K=3087,\ d=1028,\ c=6174,\ n=1030\).
The first six of 515 depths are 2058, followed by 2042.
For both large weights the calculation checks (3) on six indices
only, obtaining \(J_6+\operatorname{diag}(M_1,0_4)\) with
\(M_1=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\).
It tests the quartic for simplicity and irreducibility. The signed
interpretation uses LF1. There is no full operator calculation at
either large weight.

The scan for LF3 uses \(v(q!)=q-\mathrm{wt}(q)\) in BP2 (1).
Through 62 it factors every deep corner of width at least two.
From 64 through 12350 it needs only widths at least four, since
a factor degree cannot exceed the width. Among all even weights
from 12 through 12350 the counts for widths 4, 5 and 6 are
1556, 3 and 1, with no larger width in this range. The first
degrees at least two and four occur at 62 and 12350.

These are internal proofs and checks. Independent review should test
the changing block partition, Gauss convergence in (5), cancellation
at both signs in (6), the use of intermediate blocks in LF3 and the
coefficient field descent. No independent replay, formal verification,
external review or priority claim is recorded.
