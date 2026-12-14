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

## Replay

From the repository root with the pinned Sage Python and SnapPy installation, run

```bash
~/.local/share/jacobian-sage-10.9/bin/python research/meridional-rank/representations/verify_effective_protected_fillings.py
```

The default replay recomputes and compares the entire receipt. The interval software and topological algorithms are trusted imports. This is an internal computation with a written all-parameter proof. Independent replay, external review, formal verification and priority are unclaimed.
