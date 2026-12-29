# Why the exceptional clasp collapse fails

**Finding.** Proposition 5.12(G2) in Avishy Carmi and Eliahu Cohen,
[*On trivial Jones–Vassiliev polynomials*, arXiv:2606.22410v1](https://arxiv.org/pdf/2606.22410v1),
is false. The proposed local isotopy on pp. 45–46 fails for the pictured
length three. The coefficient implication (C2) on p. 27 also fails, even
at lengths used in Theorem 6.8. The argument below concerns this proof of
Jones unknot detection. The detection question remains open here.

The counterexample uses the three-crossing positive trefoil. The proposition
is uniform in the exterior and precedes any assumption of a unit Jones
polynomial. A separate argument below rules out the simultaneous residual
degree estimates used for *any* admissible pair in Theorem 5.11, Step 2.

## The two diagrams on page 46

Use the paper's normalization
\[
 V_U=1,\qquad p=x-x^{-1},\qquad
 x^{-2}V_+-x^2V_-=pV_0,\qquad \delta=-x-x^{-1}.
\]
Adding a split circle multiplies \(V\) by \(\delta\), by the skein at a
kink. Use the closure of the positive two-strand braid \(\sigma_1^3\)
and take one of its crossings as the seed, with both strands pointing up
as on p. 41. The two exterior crossings are positive. Denote the
seed-smoothed polynomial by \(H\). Here the smoothing gives the positive
Hopf link, and switching the seed gives the unknot. Applying the skein to
the Hopf link and then to the trefoil gives
\[
 H=x^4\delta+x^2p=-x-x^5,\qquad
 T=x^4+x^2pH=x^2+x^6-x^8.
\]

Write \(R_j\) for the residual **ordinary antiparallel twist** with signed
sum \(2j+1\), in the exterior just specified. Adjacent opposite signs
cancel by Reidemeister II. In particular \(R_{-1}=1\) and \(R_0=T\).
Smoothing a twist crossing leaves the seed smoothing with removable kinks.
Changing a positive crossing to negative lowers the signed sum by two.
Using a cancelling pair if needed to exhibit a positive crossing gives
\[
 R_j=x^4 R_{j-1}+x^2pH,\qquad
 R_j-R_{j-1}=x^{4j}(T-1) \quad (j\in\mathbb Z).                 \tag{1}
\]
The second equality follows by subtracting consecutive instances of the
first and iterating in both directions.

Now keep the **original oriented shadow on p. 41**. Write \(W_{a,b}(j)\)
for its signed polynomial, where \(a,b\) encode the left and right clasps.
For each clasp write \(s=+1,-1\) for the pairs \(++\) and \(--\), respectively,
and \(s=0\) for either mixed pair. This last label denotes a cancelling
pair, with both crossings still signed. Set
\[
 A_s=x^{4s},\qquad B_s=sx^{2s}p .
\]
Then
\[
 W_{a,b}(j)=
 \big(A_a A_b\delta+B_a A_b+A_a B_b\big)H+B_a B_b R_j.          \tag{2}
\]

To see (2), solve the skein at the upper crossing of a same-sign clasp.
The switched term has mixed signs and detaches by Reidemeister II with
coefficient \(A_s\). In the smoothed term the lower crossing is a kink
and the loop joins the seed strand with coefficient \(B_s\). For a mixed
pair just detach. Do this at both ends.

* Two detachments leave a split circle and the seed smoothing. The twist
  unwinds from a free end by Reidemeister I.
* One joining and one detachment give the seed smoothing after the same
  unwinding, with the extra circle now joined to a strand.
* Two joinings leave the ordinary twist \(R_j\), as in (G4) on p. 47.
  The signs of the two removed kinks do not matter.

For \(L=2m+1\ge3\), (G2)'s isotopy identifies the all-positive state
with the same clasp signs and one negative twist crossing. Relative
isotopy would survive our choice of exterior. Instead, (1)–(2) give
\[
 W_{+,+}(m)-W_{+,+}(m-1)=x^{4m+4}p^2(T-1)\ne0.               \tag{3}
\]
For the actual example \(L=3\), set \(x=i\). Then \(H=-2i\),
\(R_0=-3\), \(R_1=-7\), and \(W_{+,+}(j)=-8-4R_j\) at this value.
The purportedly equal states therefore give **20 and 4**.

The last drawing on p. 46 helps locate the error. Compare the direction
of the upper arc at the left clasp before and after the moves. It points
left initially and right finally. The loop segment forming the bigon with
the upward seed strand changes from antiparallel to parallel. Reversing
the auxiliary loop to restore the original orientation reverses all four
clasp signs, preserving the self-crossing signs of the twist. Hence the
final drawing cannot be read as the stated vertex of the fixed signed
cube. Indeed (1)–(2) give \(W_{+,+}(m)=x^{12}W_{-,-}(m-1)\), consistent
with the writhe change of eight for that orientation reversal in
\((-A^3)^{-w}\), \(x=A^{-2}\). The obstruction in (3) does not depend on
interpreting the intermediate drawings.

## A direct counterexample to (C2)

In the basis \(1,x\) over \(\mathbb Z[p]\), let \(f_q=(a_q,b_q)\)
denote the coefficient pair at \(p^q\), and \(G_q\) its vanishing on
the entire signed machine cube with exterior fixed. For this host
\(\widehat B=3\cdot3+11=20\). Hypothesis (C2) requires that if
\(r>20\) and \(G_{r+1},G_{r+2}\) hold, then \(f_r\) vanishes at both
exceptional vertices.

Here \(j\) ranges from \(-m-1\) through \(m\). Summing (1) from
\(R_{-1}=1\) shows that the Laurent supports of all \(R_j\) lie in
\([-4m,4m+8]\). Indeed for \(j\ge0\) the added terms are
\(x^{4k}(T-1)\) with \(0\le k\le j\), and for \(j<-1\) subtract the
terms with \(j<k\le-1\). Only \(R_m\) reaches the top exponent, with
coefficient \(-1\).

In (2) the part multiplying \(H\), including \(H\) itself, has support in
\([-8,14]\). The product \(B_a B_b\) has support in \([-6,6]\), with
exponent \(6\) only for \(a=b=+1\). Thus every signed polynomial has
support in
\[
 [-4m-6,4m+14],
\]
and only the all-positive vertex reaches \(4m+14\), with coefficient
\(-1\). From \(x^2=px+1\), the highest layer of \(x^d\), \(d>0\), is
\(p^{d-1}x\). Multiplication by \(x^{-1}=x-p\) increases degree by at
most one, so the negative powers cannot cancel that layer. Consequently
\[
 r=4m+13=2L+11,\qquad
 G_{r+1},G_{r+2}\ \text{hold},\qquad f_r([++;++],\alpha_Z)=(0,-1).
\]
This violates (C2) for **every odd \(L\ge5\)**. In particular at
\(L=23>\widehat B+2\), the full cube satisfies \(G_{58},G_{59}\),
but \(b_{57}=-1\) at the exceptional vertex. The residual state \(R_{11}\)
has degree 51, whereas the intended application of Lemma 5.8 would bound
it by 22. Length three alone refutes the isotopy but its top level 17
does not exceed the threshold 20.

## Why the two-face application cannot have the required bound

This argument uses only the ordinary residual twist, independently of
the clasp drawings. Fix any exterior at \(u\) and write
\(D=V_{u+}-V_{u-}\). Equation (1) holds with \(T-1\) replaced by \(D\)
and \(H\) by the corresponding smoothing. In particular the two outer
differences of the residual cube are
\[
 R_m-R_{m-1}=x^{4m}D,\qquad R_{-m}-R_{-m-1}=x^{-4m}D .
\]
If all residual polynomials have \(p\)-degree at most \(C\), their
\(x\)-exponents lie in \([-C,C+1]\) by expanding \(p^q\) and \(xp^q\).
The same holds for their differences. Any exponent of a nonzero \(D\)
would have to fit in this interval after both shifts, requiring
\(8m\le 2C+1\). This is impossible for \(L=2m+1>C\), \(m\ge1\).
Thus the bound forces \(D=0\). Conversely, \(D=0\) makes the whole
ordinary twist family constant by (1).

Theorem 5.11, Step 2 (p. 37), applies Lemma 5.8 with
\(C=\widehat B+2<L_u\) over **both signs** of \(v\). Denote the
two-crossing Jones polynomials by \(V_{\sigma,\tau}\), using \(0\) for
an oriented smoothing. The bound just proved necessary would imply
\(V_{+,\tau}=V_{-,\tau}\) for \(\tau=\pm\). The skein at \(u\) then
gives \(V_{0,\tau}=\delta V_{-,\tau}\), since
\(x^{-2}-x^2=p\delta\). Applying the skein at \(v\) and cancelling \(p\)
gives \(V_{0,0}=\delta V_{-,0}\). Evaluate at \(x=1\), where crossing
changes preserve the polynomial and hence an \(\ell\)-component link
has value \((-2)^{\ell-1}\). For an admissible pair the first smoothing
splits a knot and the second merges the two components. Therefore
\(V_{0,0}(1)=1\) whereas \(\delta(1)V_{-,0}(1)=4\).

This contradiction uses no vanishing assumption on the host. It rules
out the residual bound over this two-state exterior family for every
admissible pair. Increasing the fixed overhead while still taking the
length above the resulting bound cannot repair this step.

## Scope of the review and replay

The expansion in Lemma 3.1 follows by monic reduction and the inverse
substitution \(x^{-1}=x-p\). Each crossing difference introduces a
factor \(p\) by (59), so iterating at distinct crossings proves the
finite-type bound. The two higher vanishing levels in Lemma 4.5 remove
the endpoint terms of (11), and smoothing removes the other difference
on an antiparallel pair. The resulting propagation leaves precisely the
possibility of exceptional support. Equation (29) is a valid double
skein identity. Its use in Lemma 5.8 needs the signed bound.

The failure is the supply of (C2) by Proposition 5.12. Lemma 5.5 needs
(C2) for the exceptional vertices before Theorem 5.6 can give that signed
bound. The conditional implications in §§5.2–5.5 do not establish that
their hypotheses hold. The final count in Theorem 6.8 is consistent as
a contradiction given vanishing on the sign face, but Step 1 lacks the
required premise. Consequently Theorem 6.9 and Corollary 6.10 do not
follow from this proof. No counterexample to their conclusions is claimed.

The reviewed v1 PDF has SHA-256
`ba379268b5ca1f614d6cc1ba7cfa1dc3ff588892d7a1e793356ac9c36302e30f`.
For a separate arithmetic check run
`python3 research/jones-unknot/verify_clasp_collapse.py`
from the repository root (CPython 3.12.3, standard library). The
[checker](verify_clasp_collapse.py) encodes the oriented ports of p. 41
and evaluates the writhe-normalized bracket directly using
[Kauffman, Theorem 2.8](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/kauffmanjones.pdf).
It combines equal boundary matchings during the state sum, then compares
the resulting integer Laurent polynomials with (1)–(3) and reduces them
in the basis \(1,x\). For each of the 16 clasp assignments it uses one
twist word per signed sum, sufficient by Reidemeister II.

| Length | Signed representatives | Maximum signed degree | All-positive residual degree |
|---:|---:|---:|---:|
| 3 | 64 | 17 | 11 |
| 5 | 96 | 21 | 15 |
| 23 | 384 | 57 | 51 |

The local run passed these checks, including uniqueness of the signed
maximum, its coefficient pair and the two evaluations at \(i\).
The general statements above follow from the skein arguments. This is
an internal mathematical audit with a finite cross-check, without formal
verification or external review.
