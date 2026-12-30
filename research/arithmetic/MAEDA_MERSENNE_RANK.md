# Three dyadic eigenlines and bounded trace tests

Use [M48–M52](MAEDA_MERSENNE.md) and
[M56–M59](MAEDA_MERSENNE_TRACES.md). Thus \(m\) is an odd prime,
\(d=2^m-1,\ k=12d+10,\ w=(k-1)/2\), and \(L\ge 2m+1\)
is the least prime divisor of \(d\). Write \(A=\mathbb Q[T_2]\)
on the level-one cusp forms, \(\mathbb T\) for the integral Hecke
order, \(\mathcal O=\bar A\) for its normalization, and \(G\)
for the permutation group on the \(d\) eigenlines. Write \(\alpha\)
for the dyadic singleton and \(\beta,\beta'\) for the ends of the
inertia transposition. Fix the labelling in the splitting field
and a place above two. Write \(Z_s\) for evaluation on a line,
\(a_{sj}=(T_j)_s\), and \(\|Z\|_\infty\) for the maximum absolute
value at the **real** embeddings. Congruences use \(v_2(2)=1\).

* [M61](#one-rank-for-all-block-sizes) replaces the search over all
  partitions by a dimension at three lines. When \(A\) is a field
  and actually has a nontrivial proper subfield, the test recovers
  its largest proper subfield. A separate test at the singleton
  decides transitivity.
* [M62](#keeping-the-whole-local-partition) gives an alternative
  if one retains the partition. Extra trace columns force exact
  descent at \(O(k\log d)\) bits uniformly in the block size.
* [M63–M64](#bounded-multipliers) give a bounded version of the
  multiplier method with a larger choice of trace weights than
  (109). There is one test for vertices and one for pairs.
  The precision is at most \((3/4+o(1))d^3\), or \(o(d^3)\)
  along [M52](MAEDA_MERSENNE.md#prime-exponents-and-comparison-with-weight-22).
  [M65](#using-only-the-hecke-order) retains the latter bound
  with integral Hecke weights throughout.
* [M66](#when-short-congruences-are-automatic) gives lower bounds
  on the required precision, matching the order in the Hecke
  version of the singleton test.

These are equivalences or necessary conditions at each weight.
**No infinite sequence with full symmetry is proved.** In particular
the polynomial precision bound below does not apply to the three
diagonal coefficients in M59.

## One rank for all block sizes

Put \(H_j=\tau(j)j^w\) for the divisor count \(\tau\), so
\(\|T_j\|_\infty\le H_j\) by [the Deligne bound in
M56](MAEDA_MERSENNE_TRACES.md#one-test-for-all-odd-ranks).
Use \(\lg=\log_2\). Take
\[
 R_0=d^{20},\qquad R=d^{21+w},\qquad
 N=\left\lceil\frac{d-1}{L-1}\right\rceil,\qquad
 D=\max\left(\sum_{i=1}^{d-1}\left\lceil\frac i{L-1}\right\rceil,
                   \frac d2\left(\frac dL+1\right)\right).
\]
The extra polynomial factors allow for Fourier approximation below.
Choose integer precisions
\[
 \begin{split}
 h_0&>d\lg R_0,\\
 h&>\max\left\{6d+15d\lg d,\ \lg(2R),\
                  \tfrac14(d\lg d+2D\lg R)\right\}.             \tag{110}
 \end{split}
\]
Define two rational spans of finite sets of algebraic integers
\[
 \begin{split}
 V&=\langle Z\in\mathcal O:\ \|Z\|_\infty\le R_0,\
                    Z_\alpha\equiv0\bmod 2^{h_0}\rangle_\mathbb Q,\\
 W&=\langle Z\in\mathcal O:\ \|Z\|_\infty\le R,\
         Z_\alpha\equiv Z_\beta\equiv Z_{\beta'}\bmod 2^h
                                              \rangle_\mathbb Q .
 \end{split}                                                     \tag{111}
\]
Only the generators obey the displayed height and precision bounds.
One can specify each \(Z\) by the single integral column
\(x_i=\operatorname{Tr}_A(ZT_i)\), reconstruct by (106),
and test integrality by the characteristic polynomial. In particular
these are finite conditions with
\(|x_i|\le d H_i\|Z\|_\infty\). Use the same column at all lines.

**Theorem M61 (The singleton and the common block).**
At the precisions (110),
\[
 G\text{ is transitive}\ \Longleftrightarrow\ V=0,\qquad
 G=S_d\ \Longleftrightarrow\ V=0\ \text{and}\ \dim W<L.          \tag{112}
\]
If transitive and imprimitive, then
\[
 W=C:=\{Z\in A:Z_\alpha=Z_\beta\},
\]
the largest proper subfield. The least integer choices in (110)
satisfy \(h_0=O(d\log d)\), \(h\le(3/4+o(1))d^3\), and
\(h=o(d^3)\) on the unbounded sequence of (98).

*Proof.* In the intransitive case the indicator of the complement
of the global orbit of \(\alpha\) is a nonzero integral idempotent
among the generators of \(V\). In the field case a nonzero such
generator has nonzero integer norm at most \(R_0^d\), divisible by
\(2^{h_0}\). This proves the first assertion simultaneously for
all ranks.

Assume transitivity. Subfields correspond to block systems on the
embeddings. In particular equality of two embedding values cuts out
a subfield, as in the [principal subfields theorem of van Hoeij,
Klüners and Novocin, slide 8](https://pari.math.u-bordeaux.fr/Events/PARI2013/talks/Klueners-subfields.pdf#page=8).
Here \(C\ne A\) since \(T_2\) separates the lines. By
[M48](MAEDA_MERSENNE.md#the-only-fixed-block) **every** proper
subfield has all three embeddings equal on it. Hence \(C\)
contains them all. For any proper subfield \(B\), including
\(\mathbb Q\), the elements
\[
                       \operatorname{Tr}_{A/B}(T_j),
                      \qquad 1\le j\le d,                       \tag{113}
\]
span \(B\) by surjectivity of trace, since the \(T_j\) span \(A\).
They are integral and have real sizes at most \(dH_j\le R\).
They lie among the generators of \(W\). Thus \(C\subseteq W\)
and a nontrivial \(C\) gives \(\dim W\ge L\).

Here are two elementary dimension and height arguments for the
converse. Write products of spaces for the rational span of all
products. When \(A\) has no intermediate field, nonzero subspaces
\(U,V'\) with \(1\in V'\) satisfy
\[
            \dim UV'\ge\min(d,\dim U+\dim V'-1).
\]
This is the trivial-stabilizer case for proper product spaces of
[Hou–Leung–Xiang, Theorem 2.4](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/Kneser-167tfeu.pdf#page=4)
over \(\mathbb Q\). For completeness, if \(0\ne x\in U\) with
\(xV'\not\subseteq U\), replace the two spaces by
\(U+xV'\) and \(V'\cap x^{-1}U\). Their dimension sum is preserved,
the product stays inside the previous product and the second
space still contains 1. The first dimension increases. At termination
the first space is stable by the field generated by the second
(the algebra generated in a finite field extension is a field).
It is therefore all of \(A\) or the second dimension is one.
This proves the inequality.

For any basis consisting of products of generators of \(W\)
of total degree \(D'\) across the basis, the square of the
determinant of its embedding matrix is a positive integer.
It is the determinant of its trace Gram matrix. At two, subtract
row \(\alpha\) from both rows \(\beta,\beta'\). Hadamard at
infinity gives
\[
                         4h\le d\lg d+2D'\lg R .                \tag{114}
\]
In the absence of an intermediate field, if \(\dim W\ge L\),
then \(1\in W\) and \(\dim W^i\ge\min(d,1+i(L-1))\).
Starting with 1 and extending the basis at each degree by products
gives \(D'\le D\), contradicting (110). A primitive group with a
transposition is symmetric. Indeed the graph of its conjugate
swaps has invariant components, so is connected and its swaps
generate \(S_d\). This proves (112).

If \(C\ne\mathbb Q\), write \(q=[C:\mathbb Q]\), \(b=d/q\).
If any generator \(Z\) of \(W\) is outside \(C\), then \(C(Z)=A\).
Use a basis from (113) for \(C\) and multiply it by
\(1,Z,\ldots,Z^{b-1}\). This gives \(D'\le d(b+1)/2\le D\),
again impossible. This proves recovery of \(C\).

Finally \(D\le d(d-1)/(2(L-1))+d\) and
\(\lg R=(6d+O(1))\lg d\). Use \(L\ge2m+1\) and
\(\lg d<m\), then \(L\gg m\log m\) in (98). \(\square\)

The precision cost in (114) comes from using just two row
differences regardless of the number of blocks. Knowing the
whole local partition changes this cost substantially.

## Keeping the whole local partition

Assume transitivity. For a dyadic partition \(\pi\) into \(q>1\)
blocks of size \(b>1\), let \(W_\pi\) be the span in (111) with
the congruence replaced by constancy modulo \(2^u\) on every
block. The blocks may be exchanged at two.

**Theorem M62 (Descent with additional traces).**
Require (106) at precision \(u+6d\) on the column and require
\(\dim W_\pi\ge q\). For
\[
                        u>2\lg d+8\lg R                         \tag{115}
\]
the passing partitions are exactly the global block systems.
It suffices in place of the rank requirement to impose (106)
also with \(s_j\) replacing \(s_2\), for all \(1\le j\le d\),
using the bound \(bH_j\) for each lift and the same partition.
The total count over all proper sizes is at most
\[
                  \sum_{i=0}^{\lfloor\log_L d\rfloor} d^i .
                                                                    \tag{116}
\]
If nonempty the list has a unique finest member.

*Proof.* The global lifts are (113). Conversely (106) gives
an element \(Y\) among the generators of \(W_\pi\) separating
different blocks, by [M58](MAEDA_MERSENNE_TRACES.md#equal-blocks)
and \(u>4d+1\). With all the columns, each lift \(Y_j\)
satisfies \((Y_j)_s\equiv s_j(C_s)\bmod 2^u\), where \(C_s\)
is the block at \(s\). The matrix of local sums with one row per
block has a right inverse with entry valuations at least \(-6d\).
Indeed take the Hecke coefficients of one line projector per
block, by [M50 (92)](MAEDA_MERSENNE.md#integral-estimates-for-this-weight).
Multiplying the corresponding rows of the lift matrix by this
right inverse gives the identity modulo positive valuation.
Thus the lifts have rank at least \(q\).

Put \(n=\dim W_\pi^2\) and choose \(n\) independent products of
two generators. Their trace Gram determinant is a positive integer
at most \(d^n R^{4n}\). In every maximal minor of their \(d\)-row
embedding matrix at most \(q\) rows need be retained as representatives.
Subtracting the appropriate representatives from the other rows
gives valuation at least \(u(n-q)\). Cauchy–Binet therefore gives
\[
                   2u(n-q)\le n(\lg d+4\lg R).
\]
Thus \(n<4q/3\). Start the dimension argument of M61 with
\(U=V'=W_\pi\). Both spaces retain 1. At termination
\(W_\pi\subseteq U\subseteq W_\pi^2\) and \(U\) is a vector
space over \(H=\mathbb Q(V')\) with
\([H:\mathbb Q]\ge\dim V'\ge2q-n>2q/3\). Hence \(U=H\).
Since \(Y\in H\), the fibres of restriction of embeddings to
\(H\) refine \(\pi\). They have equal size dividing \(b\),
so \([H:\mathbb Q]\) is a multiple of \(q\) below \(4q/3\).
It is \(q\), as required.

For (116) fix a point stabilizer \(G_0\). Its overgroups in \(G\)
give the blocks at that point. Each can be generated over \(G_0\)
by adjoining at most \(\lfloor\log_L d\rfloor\) elements, since
each strict enlargement inside the overgroup has index dividing
\(d\) and at least \(L\). Choose each element from a fixed list
of \(d\) left coset representatives modulo \(G_0\). This gives
(116). The largest proper subfield in M61 gives the finest
proper partition. \(\square\)

The cost of (115) is additional global information. In particular
there is no deduction that the original single column at this
precision meets the extra rank condition.

## Bounded multipliers

We give a quantitative alternative to the limiting argument in
[M59](MAEDA_MERSENNE_TRACES.md#one-multiplier-for-the-complement-of-the-swap-orbit).
Two features matter. First, choose the multiplier in a trace dual
so the possible obstructions are short elements of a specified
lattice. Second, aim at phases that annihilate the whole space of
these obstructions. For edges we can do so even when its dimension
is positive.

**Lemma M63 (Approximating prescribed phases).**
Let \(\Lambda\) be a full rational lattice in \(A\), identified
with its image under the \(d\) real embeddings. Its Euclidean dual
is \(\Lambda^\vee\) for the trace pairing. Write
\(\Lambda_2=\Lambda\otimes\mathbb Z_2\).
Use \(n\le d^2\) rows and \(t\le d\) columns of elements
\(U_{ij}\in\Lambda_2\), with \(n,t\ge1\). Take \(M=2^a\)
and positive weights \(B_j\). Suppose
\[
 \delta_j=d^{20}B_j/M
       <\min_{0\ne Z\in\Lambda}\|Z\|_\infty\qquad (1\le j\le t).
\]
Call an integer row vector \(l\) with \(|l_i|\le d^{14}\)
admissible if for every \(j\) there is a \(Y_j\in\Lambda\) with
\[
 Y_j\equiv\sum_i l_i U_{ij}\pmod{M\Lambda_2},
               \qquad \|Y_j\|_\infty\le d^{20}B_j.              \tag{117}
\]
If \(\theta\in\mathbb R^n\) satisfies \(l\cdot\theta\in\mathbb Z\)
for all admissible \(l\), then there exist \(c_j\in\Lambda^\vee\)
such that
\[
 \begin{split}
 \|c_j\|_\infty&\le M/(d^6 B_j),\\
 \left\|\frac{(\sum_j\operatorname{Tr}(c_jU_{ij})\bmod M)}{M}
                               -\theta_i\right\|_{\mathbb R/\mathbb Z}
                          &<d^{-5}\qquad(1\le i\le n).
 \end{split}                                                     \tag{118}
\]
Here the trace inside a residue is the extension to \(\mathbb Q_2\)
of the regular trace. The norm on the circle is distance to an integer.

*Proof.* Put \(s=d^{14}\). On the real torus
\(\mathbb R^d/\Lambda\) periodize the function
\[
      g_j(x)=\prod_{\nu=1}^d \cos^s(\pi x_\nu/\delta_j)
          \quad (|x_\nu|\le\delta_j/2),
\]
extended by zero outside that cube. Translates of the support
by different lattice points are disjoint. Choose \(c_j\) independently
on the dual lattice with probabilities proportional to
\(|\widehat g_j(c_j)|^2\) using characters \(e^{2\pi i c\cdot x}\).
By Parseval the expectation of \(e^{2\pi i c_j\cdot z}\)
is the normalized integral of \(g_j(x)g_j(x+z)\) on the torus.
It is nonnegative, and vanishes unless \(z\) lies within
sup distance \(\delta_j\) of \(\Lambda\).

For each \(l,j\) lift \(\sum_i l_iU_{ij}\) modulo \(M\Lambda_2\)
to \(Z_j\in\Lambda\) in lattice coordinates. Apply the last observation
to \(z=Z_j/M\). If the expectation is nonzero, subtracting \(M\)
times the nearby lattice point from \(Z_j\) gives (117).
Thus for the random phase vector \(x\) on the left of (118)
before subtracting \(\theta\), every frequency in the stated
range has nonnegative real expectation, zero unless admissible.

The size restriction in (118) costs very little. For any coordinate
\(\nu\), the \(s\)-th weak derivative in that variable has
\(L^2\) norm at most \((\pi s/\delta_j)^s\|g_j\|_2\).
Boundary terms vanish through order \(s-1\). On the interval the
exponentials in the expansion of the cosine power are orthogonal,
since their frequencies differ by multiples of \(1/\delta_j\).
Applying Parseval again gives
\[
 \Pr\bigl(|(c_j)_\nu|>M/(d^6 B_j)\bigr)
   \le \left(\frac{s d^6 B_j}{2\delta_j M}\right)^{2s}=2^{-2s}.
\]

The polynomial \(\prod_i\cos^{2s}(\pi(x_i-\theta_i))\) has expectation
at least \((2s+1)^{-n}\), from its constant term. Indeed the
untranslated coefficients are nonnegative, and every contributing
frequency has translation factor one. Outside the open target box
it is at most \(\exp(-\pi^2 s d^{-10})\), using
\(\cos u\le\exp(-u^2/2)\) for \(0\le u\le\pi/2\).
For \(d\ge7\), this plus \(d^2 2^{-2s}\) is less than
\((2s+1)^{-d^2}\), since \(\log(2s+1)<15\log d\) and
\(\pi^2 d^2>15\log d+1\). Hence a choice satisfying both
requirements exists. \(\square\)

### Two lists of residues

Use \(\Lambda=\mathcal O\). A certificate consists of (118)
for each of the following lists. The coefficients in the two
lists may be chosen separately.

1. For vertices, take the dyadic orbits \(D_i\) off \(\alpha\).
   Take \(a=h_0\), one column \(U_{i1}=\mathbf1_{D_i}\), weight
   \(B_1=1\), and \(\theta_i=1/(4d)\).
2. For pairs, let \(F_*=\{\alpha,\beta,\beta'\}\).
   On the unordered pairs of different lines omit the three
   pairs inside \(F_*\). Take the orbits \(D_i\) under the group
   generated by dyadic decomposition and all permutations of
   \(F_*\) fixing the other points. Write \(A_i\) for the symmetric
   zero-diagonal adjacency matrix of \(D_i\), with entries 1
   in **both** orders. Take \(a=h,\ t=d,\ B_j=H_j\), and
   \[
        (U_{ij})_s=\sum_v (A_i)_{sv}a_{vj},\qquad
        \theta_i=-\operatorname{tr}(P A_i)/(4d).                \tag{119}
   \]
   Here \(P\) is any one rational symmetric idempotent on
   \(\mathbb R^d\) with \(P\mathbf1=0\) and
   \(\operatorname{rank}P\ge d-L+1\). It is part of the certificate.
   Lowercase \(\operatorname{tr}\) is ordinary matrix trace.

The arrays are in \(\mathcal O_2\) by decomposition equivariance
and integrality of their geometric values. In particular the
residues of the trace pairings exist even if a single geometric
value of \(c_j\) is nonintegral. The pair weights in (118) sum
\((c_j)_s a_{vj}+(c_j)_v a_{sj}\) on an unordered pair. They include
mixed Hecke coefficients. The ordinary rational matrix \(P\) only
sets targets on the circle. It has no assumed arithmetic invariance.

**Theorem M64 (Two bounded certificates for full symmetry).**
At the precisions (110), the vertex certificate exists exactly
in the transitive case. Both certificates exist exactly when
\(G=S_d\). For the converse in the pair test one can take
\(\ker P\) spanned by at most \(L-1\) integer vectors of entry
sizes at most \(d^{14}\).

*Proof of sufficiency.* If the action is intransitive, the complement
of the orbit of \(\alpha\) is a nonempty union of vertex rows with
indicator in \(\mathcal O\). Its pairing with \(c_1\) is an integer
of absolute value at most \(dM/d^6\), where \(M=2^{h_0}\).
After division by \(M\), (118) places it on the circle within
\(d^{-4}\) of a number in \([1/(4d),1/4]\). This is impossible.

Now take any nontrivial proper invariant partition \(\pi\).
All three distinguished vertices are in one block by M48, so
the cross-block matrix
\[
             A_\pi=\mathbf1\mathbf1^t-
                   \sum_{C\in\pi}\mathbf1_C\mathbf1_C^t
\]
is a sum of whole pair rows \(A_i\). The corresponding sum of
\(U_{ij}\) is \(\operatorname{Tr}_A(T_j)1-
\operatorname{Tr}_{A/B}(T_j)\in\mathcal O\), where \(B\) is
the block field. Its real size is at most \(dH_j\) by the
cross-block expression. Thus the sum of the weighted traces
is an integer of absolute value at most \(M/d^3\), now with
\(M=2^h\). On the other hand the sum of the target phases is
\[
       -\frac{\operatorname{tr}(P A_\pi)}{4d}
       =\frac{1}{4d}\sum_{C\in\pi}\|P\mathbf1_C\|_2^2
       \in\left[\frac{b(q-L+1)}{4d},\frac14\right].             \tag{120}
\]
Indeed the normalized indicators are orthonormal, and the sum of
their squared projections onto \(\ker P\) is at most \(L-1\).
Since \(q\ge L\), even allowing \(d^2d^{-5}\) error in the phase
cannot put the sum within \(d^{-3}\) of zero modulo one.
This excludes all proper systems at once. Apply the swap argument
of M61.

*Proof of necessity.* The minimum nonzero real sup norm on
\(\mathcal O\) is one, by taking a field norm on a nonzero factor.
Thus the support hypothesis in M63 follows from (110). In the
transitive case each admissible vertex frequency gives a witness
in (117) lying in \(V\), so that witness is zero by M61.
Every \(l_i\) then vanishes modulo \(2^{h_0}\) on its own orbit,
and hence vanishes. M63 gives the vertex certificate.

Suppose \(G=S_d\). For each admissible pair frequency put
\(D_l=\sum_i l_i A_i\). The three rows on \(F_*\) are identical,
including their zeros on \(F_*\). Hence every \(Y_j\) supplied by
(117) lies in \(W\). We claim
\[
 \dim_\mathbb Q\left\langle \mathbf1,\ \text{all columns of all }
                  D_l\text{ for admissible }l\right\rangle
                         \le\dim W .                            \tag{121}
\]
In fact write \(E=(a_{sj})\), and let \(Y(l)\) be the matrix of
dyadic embedding values of these \(Y_j\). Then
\[
      Y(l)\equiv D_l E\bmod 2^h,\qquad
      Y(l)E^{-1}\equiv D_l\bmod 2^{h-6d}
\]
by (92), since the columns of \(E^{-1}\) give the line projectors.
The columns on the left of the second congruence, over **all**
\(l\), belong to the same scalar extension of the evaluated
space \(W\), as does \(\mathbf1\). If (121) fails, a nonzero
integer minor of order \(\dim W+1\le d\) on the right, with
\(\mathbf1\) also allowed, is divisible by \(2^{h-6d}\).
Its absolute value is at most \(d!\,(d^{14})^d\), contradicting
(110). This proves (121).

Project orthogonally onto the complement of the span in (121).
This gives a rational \(P\) as required by (112). Indeed for an
independent column basis \(B'\) of that span take
\(P=I-B'(B'^tB')^{-1}B'^t\). Now
\(l\cdot\theta=-\operatorname{tr}(P D_l)/(4d)=0\) for every
admissible \(l\). M63 proves (118) with the targets (119).
\(\square\)

The use of a projection in (120) allows some nonzero admissible
frequencies. Trying to exclude them all using only the two row
differences in (111) would require a rank bound much stronger
than \(\dim W<L\).

## Using only the Hecke order

Let \(F=(\operatorname{Tr}_A(T_iT_j))\) and
\(\Delta=\det F>0\). For a trace-dual version of the tests
use
\[
 \Lambda=\mathbb T^\vee,\qquad
 \mathcal L=\{Z\in\Lambda:\ v_2(Z_s)\ge0\text{ on every line}\}.
\]
Thus one works with integral trace columns and the real height
bound, testing integrality only at two. In (111) use \(\mathcal L\)
in place of \(\mathcal O\). In (118) use
\(\Lambda^\vee=\mathbb T\). This allows exactly integral linear
combinations of \(T_1,\ldots,T_d\) in each column.

**Theorem M65 (Integral Hecke weights).**
The conclusions of (112) and recovery of \(C\) hold with these
changes at precisions \(h_0,h\), and the certificate equivalences
of M64 hold at precisions \(h_0+6d,h+6d\), respectively, if
\[
 \begin{split}
 h_0&>d\lg R_0+\lg\Delta,\\
 h&>\max\left\{6d+15d\lg d,\ \lg(2R),\
             \tfrac14(d\lg d+2D\lg R+2N\lg\Delta)\right\}.
 \end{split}                                                     \tag{122}
\]
One can take \(h_0=O(d^2\log d)\) and \(h=O(d^3)\).
Both can be taken \(o(d^3)\) on the sequence of (98).

*Proof.* The global witnesses are still available since
\(\mathcal O\subseteq\mathbb T^\vee\). We first account for
odd denominators in (114). Write \(y_i=T_i^\vee\), and at
an odd prime \(p\) put \(e_s=-\min_i v_p((y_i)_s)\ge0\),
where nonnegativity follows from \(1\in\Lambda\). Then
\[
                          \sum_s e_s\le v_p(\Delta).             \tag{123}
\]
Indeed for \(Y=\sum_i X_i y_i\) with indeterminates \(X_i\),
\[
        \Delta\prod_s Y_s
             =\det(\operatorname{Tr}_A(YT_iT_j))\in\mathbb Z[X].
\]
The entries are integral because \(\mathbb T\) is an order.
The minimum coefficient valuation of a product is the sum
of the minima, by scaling to integral primitive polynomials
over a splitting field and reducing. This proves (123).

In the field case \(\Delta\,\mathrm N(Y)\) is a nonzero integer
for nonzero \(Y\in\Lambda\), giving the singleton result for
\(\mathcal L\). In both uses of (114) the maximum degree of a
basis product is at most \(N\), since \(b\le d/L\le N\).
Each determinant term loses at most \(N\sum_s e_s\) at \(p\).
Thus the squared determinant times \(\Delta^{2N}\) is integral
and still divisible by \(2^{4h}\). This proves the rank and
recovery assertions with (122).

For M63 the minimum norm on \(\Lambda\) is at least
\(\Delta^{-1/d}\) in the field case by the norm identity.
Only that case is needed for either necessity proof. Also
\(d^{20}H_j\le R\), and the bounds (122) give
\(h_0>\lg R_0+(\lg\Delta)/d\) and \(h>\lg R+(\lg\Delta)/d\).
The latter follows by using the third term and \(D\ge d-1\).
Thus the support sizes suffice. At two all geometric entries
of \(\Lambda_2\) have valuation at least \(-6d\) by (92).
With the extra \(6d\) bits, (117) therefore gives integral values
at two and congruences to the original precisions \(h_0,h\)
in (111). This also leaves the original precision \(h-6d\)
after applying \(E^{-1}\) in (121). The rest of M64 applies
unchanged.

By Hadamard on the columns of \(E\),
\(\lg\Delta\le d\lg d+2\sum_j\lg H_j=O(d^2\log d)\).
Use \(N=O(d/L)\) and M52 to obtain the precision estimates.
\(\square\)

## When short congruences are automatic

The rank tests use real boxes, so counting supplies an unconditional
lower limit on the precision needed to make them informative.
Here let \(h_0,h\) vary freely in (111), without the lower bounds
in (110) or (122). Write \(V_{\mathbb T}, W_{\mathbb T}\)
for the versions using \(\mathcal L\) in M65.

**Proposition M66 (Necessary precision for the rank inequalities).**
In growing weight,
\[
 \begin{array}{ll}
 V_{\mathbb T}=0 &\Longrightarrow\
                   h_0\ge (6-o(1))d^2\lg d,\\
 \dim W_{\mathbb T}<L &\Longrightarrow\
                   h\ge (6-o(1))d^2\lg d\qquad (d\text{ composite}),\\
 \dim W<L &\Longrightarrow\
                   h\ge (3\lg e-o(1))d^2\qquad (d\text{ composite}).
 \end{array}                                                     \tag{124}
\]
In particular (122) has the correct order for the singleton rank
test. These restrictions apply to those particular spans. They
do not assert a minimum precision for a multiplier or for a test
with additional conditions on the trace columns.

*Proof.* Take a box of integral coefficients \(0\le n_i\le B_i\)
on independent elements of the lattice being tested. Choose it
so all differences meet the real bound. At the singleton there
are at most \(2^{h_0}\) residue classes. For the other test
record \(Z_\beta-Z_\alpha\) in the integers of the ramified
quadratic field modulo \(2^h\). This has at most \(2^{2h}\)
values, and the conjugate gives the other difference. In a fibre
all differences lie in the tested span. If its dimension is \(r\),
projection on some \(r\) coefficient coordinates is injective on
each fibre, by a nonzero minor. Thus with \(a=h_0\) or \(2h\),
\[
             a\ge\sum_i\lg(1+B_i)-r\max_i\lg(1+B_i).            \tag{125}
\]

Use the unit triangular cusp basis \(h_i\) of M48. Let \(R_i'\)
be the integral basis of \(\mathbb T\) satisfying
\(a_1(R_i'h_j)=\delta_{ij}\), and \(y_i'\) its trace dual.
Then \((y_i')_s=a_1(P_s h_i)\) by expanding the line projector
in that basis. By [(92) and the Petersson estimate in the proof
of (90)](MAEDA_MERSENNE.md#integral-estimates-for-this-weight),
\(2^{6d}y_i'\) belongs to \(\mathcal L\) and its real size is
at most \(2^{Ck}i^{-w}\) for an absolute \(C\). Indeed the
Petersson contraction bound applies to each single orthogonal
projector. On these independent elements take
\[
           B_i=\left\lfloor S i^w/(d\,2^{Ck})\right\rfloor,
                \qquad S=R_0\text{ or }R .
\]
Then \(\sum_i\lg(1+B_i)\ge d\lg S+w\lg(d!)-O(dk)\),
and each summand is \(O(d\log d)\). Insert \(r=0\) for the
singleton and \(r<L\le\sqrt d\) for composite \(d\) in the
second case. This gives the first two bounds of (124).

For the last use \(T_i\in\mathcal O\) and
\(B_i=\lfloor R/(d H_i)\rfloor\). Now the sum is at least
\(w(d\lg d-\lg(d!))=(6\lg e+o(1))d^2\), using \(\tau(i)\le d\)
and the integral estimate for \(\lg(d!)\). The rank correction
is \(O(d^{3/2}\log d)\). Divide by two. \(\square\)

## What is left

A sufficient estimate independent of prime factorizations of
Hecke polynomials would be to prove the two inequalities
\(\dim V=0,\ \dim W<L\) in (111) along an unbounded sequence
of prime exponents. A proof may impose more necessary conditions
on the witnesses. For example, when a nontrivial \(C\) exists,
(113) for \(j=2,3,5\) must give three elements in the **same**
field \(W=C\), with the first generating that field by
[M50](MAEDA_MERSENNE.md#integral-estimates-for-this-weight).
For any partition coming from it, all identities among the block
traces must use the same blocks. A bound on the number of such
partitions like (116) still permits one.

The proofs of necessity in M64 and M65 use the group hypothesis
through (112). They give no independent construction of the
multipliers in growing weight. The original question of (109)
at \(h\le d^3\) with only three diagonal weights also remains open.
These are written arguments with internal checks only.
