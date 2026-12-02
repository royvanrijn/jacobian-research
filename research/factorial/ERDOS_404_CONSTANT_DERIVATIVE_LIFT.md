# Constant–derivative collisions for Erdős #404

The [factorial-subsums note](ERDOS_404_FACTORIAL_SUMS.md) proves uniform
prime-41 covers through jump size nine. This note gives a sufficient
collision estimate for larger jumps, verifies the entropy budget of
aligned windows, and proves a weaker uniform collision bound.

## The collision criterion

**Theorem (Two-family constant–derivative lift).**
Let \(p\) be prime, \(J(n)=v_p(n!)\), and \(N=p^r u\).
Take a window \([A,N)\) with \(A=N-W>0\), \(W\le p^r\), and write
\(D=J_p(W-1)=J(N-1)-J(A)\). Assume \(D\le r\) and \(0\le s<r\).
For an index offset \(j\) define
\[
 F_j(X)=\prod_{i=1}^{j}(X-W+i),\qquad a_j=F_j(0),\qquad b_j=F_j'(0).
\]
Suppose reserved terms cover modulo \(p^{D+s}\) after normalization by
\(A!\). Split the remaining eligible terms into two disjoint families.
For each family take independent fair binary choices and write
\(X=\sum_j\epsilon_j a_j\), \(Y=\sum_j\epsilon_j b_j\). Let
\(C_{\rm full}\) be the collision probability of the pair
\((X\bmod p^{D+r},Y\bmod p^D)\), and let \(C_{\rm low}\) be the
collision probability of \((X\bmod p^{D+s},Y\bmod p^D)\).
If the ratio \(R=C_{\rm full}/C_{\rm low}\) in each family satisfies
\[
                             R<\frac{2}{p^{r-s}},                 \tag{1}
\]
then the full window covers modulo \(p^{D+r}\). The same two selected
families work for every \(u\) for which the reserved cover is available.

For a lower pair \(z\) of probability \(m_z>0\), let \(e_z\) be the
collision probability of the upper constant residue conditioned on
that pair. Then \(C_{\rm low}=\sum_z m_z^2\) and
\(C_{\rm full}=\sum_z m_z^2 e_z\). Some \(z\) therefore has \(e_z\le R\),
and Cauchy–Schwarz bounds the size of its upper support below by
\(1/e_z\). In either family choose such a pair and retain all subsets
realizing it. The derivative is now fixed modulo \(p^D\). The exact
Taylor identity
\[
                  F_j(N)\equiv a_j+p^r u b_j\pmod{p^{D+r}}
\]
follows from \(D\le r\). Thus evaluating at \(N\) preserves each
family's common lower residue and translates its upper support by an
amount common to its choices. Here the common lower residue can depend
on \(u\). The reserved terms can absorb the sum of those two lower
residues. For any remaining upper target \(x\), the upper supports
\(S_1\) and \(x-S_2\) intersect, since their sizes sum to more than
\(p^{r-s}\). All chosen terms belong to disjoint sets. The proof also
gives the asymmetric sufficient inequality \(R_1^{-1}+R_2^{-1}>p^{r-s}\).
If all free terms are used in one family, the stricter bound
\(R<1/(p^{r-s}-1)\) forces its chosen fibre to fill the upper group.

## Aligned windows and the entropy budget

**Proposition (Aligned prime-41 entropy surplus).**
Set \(p=41\) and \(s=6\). Assume each smaller jump of size \(j\ge2\)
admits a cover with a width at most \(41j\), a multiple of 41.
There is an aligned width \(W=40r-O(\log r)\) with \(D+6\le r\) so
that the reserved terms cover modulo \(41^{D+6}\). After the reserves,
the free terms can be split into two families, each with at least
\((53165/3280)r-O(\log r)\) terms. The joint modulus in (1) is
\(41^{2D+r}\), with binary logarithm at most \(3r\log_2 41\).

Use the largest admissible \(m\le m_0=\lfloor 40(r-6)/41\rfloor\)
and set \(W=41m\). An internal boundary at distance \(41b\) from \(N\),
\(0<b<m\), has size \(j=1+v_p(b)\). The cut is admissible if
\(m-b\ge j\) for all these boundaries. To see the required width,
take \(q=p^t\) to be the least power exceeding
\(B=\lfloor\log_p m_0\rfloor\). The largest multiple of \(q\) at most
\(m_0\) satisfies every inequality. If \(k=v_p(b)\le t\), the positive
difference \(m-b\) is a multiple of \(p^k\), so is at least \(k+1\).
If \(k>t\), the difference is at least \(q>B\ge k\). For large \(r\)
this comparison cut is positive and loses only \(O(\log r)\) slots.
Legendre's formula gives \(D\le r-6\) and \(D=r-O(\log r)\).

Protect the last \(41j\) offsets before every internal size-\(j\)
boundary with \(j\ge2\). Each protected interval fits inside the
window by admissibility and includes the assumed smaller cover.
Protect the final 41 terms for the [existing sixth-power cover](ERDOS_404_FACTORIAL_SUMS.md#prime-41-and-equal-low-residues).
In each remaining layer reserve offsets \(0,2,3,4,5,10\). Their
normalized residues \(1,2,6,24,38,13\) cover modulo 41 by subset sums.
Strong induction on the internal boundaries gives every low residue
through \(J(N-1)-J(A)=D\) using only these reserved terms. At a larger
internal boundary this induction can restart at the beginning of its
reserved cover. The final layer then gives the next six digits.

There are at most \(W/41^j\) internal boundaries of size \(j\), each
protecting \(j\) layers. Since \(\sum_{j\ge2}j/41^{j-1}=81/1600\),
the number of free terms is at least
\[
 35\left(\frac{1519W}{1600\cdot41}-1\right)
     = \frac{53165}{1640}r-O(\log r).
\]
The implementation splits the 35 offsets in each untouched layer
into fixed sets of sizes 17 and 18, interchanging the assignment in
successive untouched layers. The sets are given in the
[checker](verify_erdos404_collision_window.py). Each family gets half
the free terms up to one. The margin over the joint modulus is at
least \(0.13618r-O(\log r)\) bits per family. Positivity is an exact
integer comparison \(2^{53165}>41^{9840}\). This is a capacity
estimate. It imposes no distribution hypothesis on the subsets.
The checker also supports using the cap \(40r\) in place of
\(40(r-6)\) with `--wide`. Equality of the derivative class lets the
anchors absorb the common lower translation even when \(D+6>r\).

If (1) holds for all \(r\ge r_0\), and the smaller sizes below \(r_0\)
have compatible covers of width at most \(41j\), the construction
closes every jump by strong induction on size. Its width is less than
\(41r\). The [all-boundary induction and compactness argument](ERDOS_404_FACTORIAL_SUMS.md#uniform-lifting-obligation)
then gives \(f(1,41)=\infty\) and the infinite sequence. The classification
of other starting points and primes remains a separate question.

## Exact Fourier formulation

Write \(M=p^{r-s}\) and let \((h,k)\) range over the full dual group
with moduli \(p^{D+r},p^D\). For one family put
\[
 \Phi(h,k)=\prod_j\cos^2\!\left(\pi\left(
              \frac{h a_j}{p^{D+r}}+\frac{k b_j}{p^D}\right)\right).
\]
This is the Fourier transform of the difference of two independent
subset selections. Inversion in the full group and in the lower
quotient gives the exact identity
\[
                    M R=\frac{\sum_{h,k}\Phi(h,k)}
                                    {\sum_{M\mid h,\ k}\Phi(h,k)}.
\]
Thus (1) asks whether the sum over \(M\nmid h\) is smaller than the
sum over \(M\mid h\). Both sums use the original valuation offsets.
For \(m=W-j-1\) the weight recurrence is
\((a_{j+1},b_{j+1})=(-m a_j,a_j-m b_j)\), with adjacent determinant
\(a_j b_{j+1}-a_{j+1}b_j=a_j^2\).

[Howe, Huffman, Kohlmeyer and Kruer](https://hexagonmath.org/pdf/2611.00310v1),
Theorem 1.1, fixes the factorial-unit modulus. Lemma 3.1 contracts on
\(b+1\) free index digits at unit precision \(b\). Proposition 3.2
uses \(3b-1\) digits per buffered block, with the two buffers both
zero with probability \(p^{-2(b-1)}\). On an \(O(r)\) lookback
there are only \(O(\log r)\) index digits, whereas the primitive
additive phases here require precision growing linearly in \(r\).
At that precision their buffered argument has no full blocks inside
the lookback. The phases here also retain the valuation offsets and
the additive derivative coordinate.

The polynomial concentration regime of
[Nguyen and Vu, Theorems 2.1 and 2.4](https://arxiv.org/pdf/1004.3967v2#page=7)
is different. Those statements concern a polynomially large maximum
atom in a torsion-free setting. This task concerns a relative
collision at exponentially small scales in a growing prime-power
quotient. The bound below already gives superpolynomial decay of the
unconditioned full maximum atom in the proposed families.

## The joint lattice and a growing collision bound

Use the ring \(\mathcal O=\mathbb Z_p[\epsilon]/(\epsilon^2)\) and
the nested lattices \(\Lambda_j=F_j(\epsilon)\mathcal O\), under the
identification of \(a+b\epsilon\) with \((a,b)\). At a boundary at
backward distance \(d\ne0\) and size \(j=v_p(d)\ge1\), the adjacent
factor across the boundary is \(\epsilon-d\). The other factors in
the preceding layer are units. Thus the quotient of the layer-start
lattice by the next lattice is \(\mathcal O/(\epsilon-d)\), cyclic of
order \(p^{2j}\). One can use the map \(\epsilon\mapsto d\) modulo
\(p^{2j}\), since \(d^2\) generates the scalar relation. Relative
to the layer start, the term at offset \(i\) maps to
\(\prod_{l=1}^i(l-p)\) in this quotient. At \(j=1\) these are fixed
weights modulo \(41^2\). The two free offset sets each fill that
quotient. Their exact squared counts of subset multiplicities are
\(10\,517\,350\) for 17 terms and \(41\,507\,536\) for 18 terms.
For either family, the difference law in that quotient is maximal
at zero by Cauchy–Schwarz. This controls the lower ideal filtration
through each untouched ordinary layer.

**Proposition (Subexponential relative collision bound).**
Under the smaller-window hypothesis of the aligned construction,
both families obey \(C_{\rm full}/C_{\rm low}\le2^{-c r/\log r}\)
for some \(c>0\) and all sufficiently large \(r\).

Take a terminal width \(V\) equal to the largest power of \(p\) at
most \((\log p)r/(2\log r)\). For large \(r\), \(V\le W\) and
\(3(V-1)!<p^r\). Let \(i=W-V\), \(d=v_p(a_i)\), and let
\(\Gamma_t=p^{D+t}\mathbb Z_p\times p^D\mathbb Z_p\). Then
\(D-d=J_p(V-1)\). The product derivative formula gives
\(v_p(b_i/a_i)\ge-\lfloor\log_p(W-1)\rfloor\), since the ratio is a
sum of reciprocals of nonzero factors. In particular
\(D+s-d\ge -v_p(b_i/a_i)\) for large \(r\), as \(D-d\) grows on
the \(r/\log r\) scale. For \((X,Y)\in\Gamma_s\) we can therefore
solve \((X,Y)=(a_i a,b_i a+a_i b)\) with \(a,b\in\mathbb Z_p\).
Thus \(\Gamma_r\subseteq\Gamma_s\subseteq\Lambda_i\).

Let \(C_i\) be the probability that the *early* difference, from
offsets before \(i\), is in \(\Lambda_i\). All late weights are in
\(\Lambda_i\). Distinct late subsets give distinct residues modulo
\(\Gamma_r\). In fact a collision implies the normalized constant
difference after division by \(a_i\) is zero modulo \(p^r\), and its
absolute value is less than \(3(V-1)!\). Hence it vanishes as an
integer. The [signed reciprocal-factorial argument](ERDOS_404_FACTORIAL_SUMS.md#localization-of-sparse-switches)
allows only the equal-sign last pair for this zero, and the final
layer is reserved. If the family has \(m\) late terms, the maximum
atom of its late difference in the full quotient is at most
\(2^{-m}\). Because a full collision forces the early difference
into \(\Lambda_i\), \(C_{\rm full}\le C_i2^{-m}\).

The full difference, including late terms, lies in \(\Lambda_i\)
with probability \(C_i\). Its collision probability modulo the
finer lattice \(\Gamma_s\) is at least \(C_i/[\Lambda_i:\Gamma_s]\)
by Cauchy–Schwarz on the cosets of \(\Lambda_i\). Consequently
\[
 \frac{C_{\rm full}}{C_{\rm low}}
       \le p^{2J_p(V-1)+s}2^{-m}.
\]
The index formula follows from \([\mathbb Z_p^2:\Lambda_i]=p^{2d}\).
All protected windows ending inside the terminal piece fit there,
since the terminal length is a power of \(p\) and \(41j\le41^j\)
for every smaller size \(j\ge2\). The same reserve count gives
\(m\ge17(1519V/(1600\cdot41)-1)\). The coefficient of \(V\) in
this bit count exceeds \(2\log_2(41)/40\).
This proves the bound, since \(V\) is of order \(r/\log r\).
Convolution with the flat late support also bounds the full maximum
atom by \(2^{-m}\). Inequality (1) still requires exponential decay
in \(r\), leaving a logarithmic loss in the exponent.

At the last layer \(\Lambda_*=F_{W-p}(\epsilon)\mathcal O\), a sheared
lower congruence makes the index exactly \(p^s\). Put \(x=a_{W-p}\),
\(y=b_{W-p}\), \(\lambda=y/x\) and \(H=\max(0,-v_p(\lambda))\). Require
equality of lower constants together with
\(\Delta Y-\lambda\Delta X\in p^D\mathbb Z_p\).
For \(D+s\ge H\) this is a well-defined finite congruence on the
integer scores. Its kernel is inside \(\Lambda_*\) and has index
\(p^s\) there in the coordinates \((x a,y a+x b)\). For \(r>H\)
the full congruence is unchanged. Within a lower class, evaluated
differences equal \((1+N\lambda)\Delta X\) modulo \(p^{D+r}\).
The factor is a common unit, so the two-family sufficiency proof
still applies with the sheared lower collision probability.

### Exact calibration of the proposed split

For an aligned window shorter than \(41^2\), every internal boundary
has size one. Before the last free layer the lower kernel is inside
each successive lattice, as the absolute derivative loses at most one
valuation there. A lower collision forces survival through each prior
ordinary quotient. Each survival probability is bounded by the local
zero difference probability \(E/2^{2n}\), where \(E\) is the local
squared subset count and \(n\) is the number of free terms in that layer.
The verifier checks that the last free layer has pairwise distinct
lower subsets. Its maximum lower difference probability is \(2^{-n}\).
The diagonal alone gives a full collision probability of at least
\(2^{-\sum n}\). Combining these bounds gives the exact lower bound
\(M\prod (2^n/E)\) for \(MR\), with the product over the free layers
before the last. At every \(10\le r\le19\) this bound exceeds two
in both implemented families. The bound at \(r=20\) is inconclusive.
This rejects (1) for the specified windows and split at sizes 10–19.
The wider windows at sizes 10, 15, 19 and 20 give inconclusive lower
bounds. These checks leave the boundaries' actual coverage open.

From the repository root, using Python 3.12, replay the construction
and calibration with

~~~sh
python3 research/factorial/verify_erdos404_collision_window.py 10 100 10000 100000
python3 research/factorial/verify_erdos404_collision_window.py --calibrate {10..20}
python3 research/factorial/verify_erdos404_collision_window.py --wide --calibrate 10 15 19 20
~~~

### Truncating the normalized constants loses the needed information

Keep the derivative weights exact and replace each constant of
valuation \(v_j\) by \(p^{v_j}\) times its least positive unit lift
modulo \(p^B\), where \(B\ge1\). This preserves the offset valuations,
the first \(B\) unit digits, and the constant and derivative recurrence
congruences modulo \(p^{v_{j+1}+B}\) and \(p^{v_j+B}\), respectively.
There are at most 18 terms in one family at each valuation up to
\(D\). Every new constant sum is less than
\(18p^{D+B+1}/(p-1)\). In any prescribed lower class the upper constant
support therefore has size at most \(1+18p^{B-s+1}/(p-1)\), irrespective
of the exact derivative class. Even with \(B=r-1\), this bound is
\(1+0.45p^{r-s}<p^{r-s}/2\) for \(p=41\) and \(r>s\).
Such truncated data force the surrogate ratio above the
threshold in (1). An argument based only on these growing but
truncated unit congruences cannot establish (1) for the true factorials.

The [scalar Fourier construction](ERDOS_404_SCALAR_FOURIER_LIFT.md)
uses actual boundary weights without fixing a derivative class.
It gives complementary frequency tests and the exact transfer
through the projected valuation filtration.
