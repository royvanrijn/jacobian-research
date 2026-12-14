# Effective prime augmentation gaps for the entire protected family

Use the [uniform braid and coloring](UNIFORM_PROTECTED_AUGMENTATION_GAPS.md), the [fixed parent](PROTECTED_UNIVERSAL_PARENT_CANDIDATE.md) and the [threaded-curl isotopy](UNBOUNDED_PRIME_AUGMENTATION_GAP_FAMILIES.md). In braid words, an integer denotes a signed Artin generator. Put

\[
 U=(1,2,-3,-3,2,-3,-3,2,1,1,2,2,2,-3),\quad
 \delta_b=(2,3,4,-3,5,\ldots,b-1)
\]
with the final range empty at \(b=5\). For integers \(b\ge5,\ k\ge0\), write

\[
 d=b-2,\quad q=b-5,\quad t=1+d(d+1)k,\qquad
 K_{b,k}=\widehat{U\delta_b^{1+dt}} .
\]

**Theorem E1.** Every \(K_{b,k}\) is hyperbolic and prime, with
\[
 \operatorname{ar}_{\mathbb C}(K_{b,k})\le b-1<
 \operatorname{mr}(K_{b,k})=\operatorname{br}(K_{b,k})=b .
\]
Thus \(B=5\) and \(k_0(b)=0\) work. Every two-cusped parent \(M_b\) in the uniform construction is hyperbolic. The proof leaves the exact augmentation rank and the possibility of a gap of two undecided.

## 1. Both slopes in one marking

**Lemma E2.** In the original meridian and preferred longitude bases on the three-component exterior \(N\), the exterior of \(K_{b,k}\) is
\[
 N\bigl(D_0:(1,-q),\ C:(1+qt,-t)\bigr).
\]

Indeed, the disk filling at \(D_0\) in the [fixed diagram, Section 1](PROTECTED_UNIVERSAL_PARENT_CANDIDATE.md) leaves the exterior of the closure of \(R\sigma_4^{2q}\). The [oriented diagram lemma, Sections 1–4](UNBOUNDED_PRIME_AUGMENTATION_GAP_FAMILIES.md) identifies this link, including the old circle \(C\), with the link for \(M'_b\). The isotopy preserves preferred longitudes in the **new** ambient sphere.

To compute the change of framing, restore the knot component by its meridian. Before surgery on \(D_0\), in the homology of the remaining two-component exterior we have \([\lambda_D]=[\mu_C]\) and \([\lambda_C]=[\mu_D]\), since the linking number is one. Filling imposes \([\mu_D]=q[\mu_C]\). The old meridian of \(C\) survives as the meridian, so its new preferred longitude is
\(\lambda'_C=\lambda_C-q\mu_C\). This is the unique zero-homology lift with longitude coefficient one. Reversing the orientation of just one component changes both linking signs and leaves the framing correction unchanged.

The disk in \(M'_b\) encircles the same \(d\) consecutive strands as in [Section 3 of the uniform construction](UNIFORM_PROTECTED_AUGMENTATION_GAPS.md). The slab argument there applies with initial exponent one. Filling \(\mu_C-t\lambda'_C\) inserts \(t\) positive full twists, giving exponent \(1+dt=(d+1)(1+d^2k)\) after conjugation. Substitution gives E2. Both slopes are primitive, since \(\gcd(1+qt,t)=1\). This calculation does not transport a longitude through an unmarked exterior homeomorphism.

## 2. Finite interval input

The [replay](verify_effective_protected_fillings.py) verifies the following complete, orientable, finite-volume hyperbolic exteriors. For each manifold with several cusps, let \(m,l\) denote the meridian and longitude translations on the boundaries of **one simultaneous system** of embedded horocusps. The longitude is real and positive. The bounds hold at **each** cusp, so no ordering or choice of signs is required in the length estimates.

| Exterior | Tetrahedra in increasing order of \(b\) | Certified bounds |
|---|---|---|
| \(N\) | 35 | \(\lvert\Re m\rvert<4,\ \lvert\Im m\rvert>9/10,\ l>19/10\) |
| \(M'_b\), \(5\le b\le10\) | 31, 34, 35, 36, 36, 37 | \(\lvert m\rvert<3,\ l>2\) |
| Exterior of \(K_{b,0}\), \(5\le b\le10\) | 30, 34, 38, 38, 40, 40 | Complete structure only |

For \(N\) the checker replays the [marked PD and triangulation certificate](verify_protected_universal_parent_candidate.py) on the [retained input](protected_universal_parent_candidate_inputs.json). For the six smaller bridge numbers it constructs the two literal braid closures \(R\sigma_4^{2q}\) and \(U\delta_b^{d+1}\) directly. It verifies the complete structures by interval existence, logarithmic equations and positive orientations. The [receipt](effective_protected_fillings_verification.json) records the braid words, planar diagrams for the new inputs, decorated signatures, outward rounded translation intervals in units of \(10^{-4}\), and software pins. At every measured cusp it also fills the other meridians and this longitude. The resulting first homology is infinite cyclic, confirming zero framing since a longitude offset by \(a\) meridians would impose the relation \(a\mu=0\).

The computational imports are the Spherogram 2.4.1 braid and link exterior conventions, SnapPy 3.3.2 triangulation operations, meridians and homology, its [verified hyperbolicity routines](https://snappy.computop.org/verify.html) and [verified cusp translations](https://snappy.computop.org/manifold.html#snappy.Manifold.cusp_translations), and Sage 10.9 interval arithmetic. The checker uses 256 bits, `method="trigDependent"`, `policy="unbiased"` and `verified=True`. The triangulation-dependent method supplies admissible areas. Maximality is unnecessary. Any boundary tangencies can be removed by a sufficiently small shrink using the strict margins below. The reported intervals enclose the translations for the chosen system, without asserting upper bounds on maximal cusp areas.

## 3. Proof of E1 and volume bound

We use [Futer, Kalfagianni and Purcell, Theorem 1.1 and the paragraph following it, p. 2](sources/futer-kalfagianni-purcell-dehn-volume-2006-author.pdf). On a complete finite-volume hyperbolic manifold the slopes on a subset of disjoint horocusps must each have length greater than \(2\pi\). Their geometrization hypothesis applies here since the knot cusp always stays unfilled, as in their stated special case.

For \(q\ge6\) the real part on \(D_0\) bounds the length below by
\[
 ql-\lvert\Re m\rvert > 19q/10-4 .
\]
On \(C\) the imaginary part gives length \(>(9/10)(1+qt)\ge(9/10)(1+q)\).
The smaller of the two lower bounds for \(q\ge6\) is
\(L_q=9(1+q)/10\ge63/10>44/7>2\pi\).
The theorem applies both to \(D_0\) alone and to the simultaneous filling in E2. The former gives \(M'_b\), homeomorphic to \(M_b\) by a disk twist.

For \(0\le q\le5\) the table verifies \(M'_b\) and the knot exterior at \(k=0\). If \(k\ge1\), then \(t\ge13\). On \(M'_b\) the slope \((1,-t)\) has length at least \(tl-\lvert m\rvert>2t-3\ge23\), so the same theorem applies. These two ranges exhaust all parameters.

A hyperbolic knot is nontrivial and prime. In particular a nontrivial sum would give noncommuting elements from the two summand peripheral groups centralizing the common meridian, impossible in a torsion-free hyperbolic three-manifold group. The [uniform Theorem 1](UNIFORM_PROTECTED_AUGMENTATION_GAPS.md) already supplies the rank and bridge inequalities for every parameter, completing E1.

**Corollary E3.** For \(q=b-5\ge6\) and every \(k\ge0\),
\[
 \bigl(1-(2\pi/L_q)^2\bigr)^{3/2}
 \ \le\ \frac{\operatorname{vol}(S^3\setminus K_{b,k})}{\operatorname{vol}(N)}\ <1 .
\]
Thus convergence to the fixed parent volume as \(b\to\infty\) is uniform in \(k\). The lower estimate is the volume conclusion of the same filling theorem. The strict upper bound is [Thurston, Theorem 6.5.6](sources/thurston-gt3m-2002-dehn-filling-volume-excerpts.pdf) for a proper hyperbolic filling. This gives no ordering of individual volumes.

## 4. Distinctness without geometry

**Proposition E4.** Different pairs \((b,k)\) give distinct knot types, even allowing reversal of knot orientation and mirroring.

The bridge number from the uniform coloring separates different \(b\). Every closed \(n\)-braid has bridge number at most \(n\), by presenting its strands monotonically and closing with \(n\) exterior arcs, each adding just one maximum. Hence these \(b\)-braids realize the braid index. Their exponent sums are
\[
 w_{b,k}=4+(d-1)(d+1)(1+d^2 k).
\]
Here \(U\) has nine positive and five negative letters, and \(\delta_b\) has exponent sum \(d-1\). For fixed \(b\) the displayed number is positive and strictly increasing.

By [Dynnikov and Prasolov, arXiv:1206.0898v2, Theorem 9](https://arxiv.org/pdf/1206.0898v2#page=47), two minimal braids closing to the same oriented link have equal exponent sum. See also [LaFountain and Menasco, arXiv:1302.1247v2, Theorem 1.2](https://arxiv.org/pdf/1302.1247v2#page=1). Rotating a braid diagram through a half turn in the page and orienting it downward realizes the reversed knot with unchanged crossing signs. Mirroring negates the sum. Thus the absolute sum separates all the parameters. This proof uses neither interval geometry nor eventual volume convergence.

## 5. A test for a gap of two on the same parent

**Proposition E5.** Fix \(b,k\) in E1 and put \(n=b-1\). There is an explicit system of polynomial equations of degree at most two over \(\mathbb Q\) with
\(O(n^2(1+\log(2+q)+\log(2+t)))\) scalar variables and equations whose ideal is the unit ideal exactly when
\(\operatorname{ar}_{\mathbb C}(K_{b,k})\le b-2\).
A single such unit certificate would realize a hyperbolic prime gap of at least two by E1. No such certificate is claimed.

**The seven generators.** Read the 32 letters of \(RD\) from [the fixed diagram](PROTECTED_UNIVERSAL_PARENT_CANDIDATE.md) on seven invertible \(n\)-by-\(n\) matrices \(X_i\), using
\[
 (a,b)\longmapsto (b,b^{-1}ab)
 \quad\text{or}\quad (aba^{-1},a)
\]
for a positive or negative letter. Let \(Y\) denote the tuple just after \(R\). Impose equality of the final tuple with the initial tuple. These are precisely the Wirtinger equations after eliminating the intermediate meridians. The top entries \(X_1,X_5,X_7\) are meridians of the knot, \(C\), and \(D_0\) respectively. Define
\[
 L_D=Y_4Y_5,\qquad L_C=X_5^{-1}X_2X_3X_4X_5X_7,\qquad
 A=X_5^{-q}L_C.
\]
Impose the two equations
\[
 X_7=L_D^q,\qquad X_5=A^t .
\]

Here is the peripheral check. With this Wirtinger convention a positive underpass appends the overpassing label to the conjugating word, and a negative one appends its inverse. Following a component once gives its parallel, with the self-writhe correction for the preferred longitude, as in [Audoux and Meilhan, Definition 1.11 and the classical interpretation on pp. 4–5](https://arxiv.org/pdf/1904.04763v4). Neither circle has self-crossings. Number crossings starting at one. The old circle passes under at 4, 5, 6 and 28, all positive. Its successive factors are \(X_5^{-1}X_jX_5\) for \(j=2,3,4\), then \(X_7\). The new circle passes under at 30 and 31, with product \(X_7^{-1}Y_4Y_5X_7\), equal to \(L_D\) by its closure relation. Thus \(L_C,L_D\) are based preferred longitudes and commute with their respective meridians. In particular \(A\) is the longitude after the first surgery. The two equations are exactly E2, also when \(q=0\). There are no diagonalizability or finite-order requirements on the circle images.

**Irreducibility without enumerating words.** Choose a basis with
\(X_1=I+e_1\phi\), where \(e_1\) is the first column of the identity and \(\phi\) is a variable row. Require \(\phi e_1\ne0\) by adjoining a scalar inverse. Invertibility of \(X_1\) already excludes \(1+\phi e_1=0\). Thus the knot meridian has one exceptional eigenvalue \(\mu=1+\phi e_1\notin\{0,1\}\) and is semisimple. All knot meridians in the filled group are conjugate with consistent orientation.

Introduce an invertible matrix \(F\) with rows \(f_j\), where \(f_1=\phi\). For each \(2\le j\le n\) impose
\[
 e_j=\sum_{i=1}^{7}\sum_{h<j} a_{jih} X_i e_h,\qquad
 f_j=\sum_{i=1}^{7}\sum_{h<j} c_{jih} f_h X_i
\]
with independent scalar coefficients. An irreducible representation admits such bases. Starting from the displacement line, at every proper prefix some generator takes some basis vector outside its span, or that span would be invariant. Choose this new vector as the next basis vector. This gives the first equations in the resulting coordinates. Repeat with the rows starting at \(\phi\), using irreducibility on the dual, since a stable proper nonzero row space has a stable proper nonzero annihilator. A subspace stable under all the invertible generators is also stable under their inverses by finite dimensionality.

Conversely, if a nonzero invariant subspace were annihilated by \(\phi\), the row equations would make every row of \(F\) annihilate it. Hence \(X_1-I\) maps some vector of that subspace to a nonzero multiple of \(e_1\). The column equations now put all basis vectors in it. This proves irreducibility in both directions.

**Size and exact scope.** Use inverse matrices with product equal to the identity, introduce entries for intermediate matrix products including \(FX_i\), and use binary powering for the two varying exponents, with the zeroth power equal to the identity. The fixed braid costs only a constant number of matrix operations. The two triangular lists use \(7n(n-1)\) scalar coefficients in total. With the intermediate products every equation has degree at most two, giving the stated counts. The counts concern equations and variables, without bounding expanded monomial counts or solving time.

By [Cornwell, Theorem 1.2, Definition 1.8 and Proposition 2.12](sources/cornwell-kch-1310.7526v3.pdf), solutions over \(\mathbb C\) correspond in existence to rank \(n\) cord augmentations in the usual \(U=1,\ \mu\ne1\) convention. The uniform upper bound is \(n\). By the Nullstellensatz, no complex solution is equivalent to an identity \(\sum h_i P_i=1\) for the equation polynomials \(P_i\). The coefficients of the multipliers can be taken rational, since at any successful degree the coefficient equations are linear over \(\mathbb Q\). This proves E5. Failure to find a representation over some finite fields or within a search limit cannot certify this identity.

**Corollary E6.** If a complex solution at \(b,k\) has \(A\) of finite order \(s\), then \(\operatorname{ar}_{\mathbb C}(K_{b,k'})=b-1\) for every nonnegative \(k'\) with
\[
 k'\equiv k\pmod{s/\gcd(s,d(d+1))}.
\]
Indeed only the exponent \(t\) changes, by \(d(d+1)(k'-k)\), so the same representation and both span witnesses still work. This gives a way to eliminate entire progressions from the gap-two search. It requires finite order only for \(A\) and gives no conclusion about other progressions.

## Replay

From the repository root with the pinned Sage Python and SnapPy installation, run

```bash
~/.local/share/jacobian-sage-10.9/bin/python research/meridional-rank/representations/verify_effective_protected_fillings.py
```

The default replay recomputes and compares the entire receipt. The interval software and topological algorithms are trusted imports. This is an internal computation with a written all-parameter proof. Independent replay, external review, formal verification and priority are unclaimed.
