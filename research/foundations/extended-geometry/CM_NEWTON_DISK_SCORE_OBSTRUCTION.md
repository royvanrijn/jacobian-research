# A ceiling on the analytic disk criterion

The [ordinary-density test](CM_NEWTON_ADELIC_JET_COMPARISON.md)
needs a score \(A>2\) for any positive lower density. On every
positive-genus auxiliary curve in that test, **\(A\le 0\)**.
The obstruction already comes from the function field and abelian
integrals on the same disks. It concerns this test, leaving the
[denominator lower bound](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
open.

## Comparison with primitives

Keep the notation and either disk convention of the test. Fix one
label and suppress it. Set
\[
 L=\sum_{v\in B}d_v\log r_v,\qquad
 H=h^{-1}\sum_{v\in B}d_v\log M_v,\qquad
 S=L-H/2,\qquad A_i=1-D+S .
\]
Outside \(B\) take the open unit disks in \(t\), with limiting
\(r_v=M_v=1\). All disks lift to \(C\) as explained below.
We can use a finite extension to define auxiliary objects, imposing
the disk conditions above **every** original place and dividing
the new local weights by the extension degree. Thus \(D\) and
the scores stay fixed. At conjugate complex embeddings use conjugate
data.

**Theorem (comparison on the same disks).** Always \(L\le H\).
Suppose \(k\ge1\) rational differentials regular at \(x\) are
independent modulo exact rational differentials over the constant
field. At each place assume the lift omits every pole with nonzero
residue of each differential. With \(m=k+1\),
\[
 L-H/m\le (1-m^{-2})D,\qquad
 S\le \frac{m+1}{2m}D,\qquad
 A_i\le1-\frac{kD}{2(k+1)}.                         \tag{1}
\]
In particular a single label with \(k\ge2\) precludes \(A>2\),
since \(D\ge3\) and the other two scores are at most one each.

**Disk lifts.** Choose any basis element \(g_b\). Ratios of the
weighted \(u_i\) germs give all \(g_a/g_b\) as quotients of analytic
functions, even if the denominator vanishes at zero. These ratios
form a basis over \(K(t)\), and \(t=\phi\) is meromorphic. Thus
every rational function on \(C\) pulls back meromorphically.
Identities hold by their germs. In projective coordinates clear
denominators and remove common zeros, giving a map into the smooth
projective curve with the prescribed germ at zero. A rational
differential pulls back by the same construction, using
\((\omega/dt)(\phi)\,d\phi\) on this branch. Pole orders and residues
can be checked in local parameters. Outside \(B\), the \(g_a\)
have integral expansions and the horizontal series converge on
the open disk by the iterated Frobenius estimate of the test.

For clarity, over \(\mathbf C_p\) work on a slightly larger closed disk
of radius in the value group, or exhaust an open disk by smaller ones.
After scaling to radius one, a nonzero analytic denominator is a
polynomial times a unit. Indeed normalize its last coefficient of
maximal norm to one, say at degree \(q\). The truncation \(P\) there
is monic of Gauss norm one and the tail has norm less than one.
Division by \(P\) has quotient and remainder operators of norm at
most one by monic long division and completion. To divide \(z^q\)
by the full series, divide by \(P\) and repeatedly correct the error
from the tail, contracting by its norm at each step. The resulting
quotient is one plus a series of norm less than one, and the remainder
has degree below \(q\). This proves the assertion. Thus one may
remove common roots and cancel poles by finite polynomial operations.
In particular a quotient with no poles on this disk is analytic there.

**Auxiliary columns.** Write \(F_j(0)=0,\ dF_j=\omega_j\) for the
formal primitives at \(x\), and \(F_0=1\). The pulled back
differentials have zero residues, since ramification multiplies
residues by local degrees. Subtract their finitely many principal
parts on a slightly larger disk, integrate these rationally and
integrate the analytic remainder termwise. At finite places
\(|1/l|_v\le l\) for \(l\ge1\), so any strict decrease in radius
suffices. Adjust constants at zero. This gives meromorphic
continuations of the \(F_j\) on a neighborhood of the closed disk.
One common multiplier with constant term one clears all poles of
the finitely many \(g_aF_j\) there. No continuation of the original
multiplier is required.

Take the \(R=mhn\) columns
\[
           t^b g_a F_j \quad(0\le b<n,\ 1\le a\le h,\ 0\le j<m).
\]
We also allow \(m=1\) for the scalar assertion. We prove that some
\(R\)-minor in the first \(R+C_0\) rows is nonzero for a constant
\(C_0\) independent of \(n\). A nontrivial linear combination has form
\(U=P_0+\sum P_jF_j\) with rational coefficients having pole divisor
bounded by \(P=(n-1)(t)_\infty+G\) for fixed \(G\) away from \(x\).
They are not all zero by the basis property. By a constant change of
basis reduce the nonconstant part to \(\ell\) primitives whose
coefficients \(P_1,\ldots,P_\ell\) are linearly independent over the
constants. Their differential classes are still independent. For
\(\ell=0\) the pole degree bounds the order directly.

For \(\ell>0\) start at \(s_0=(P_0,\ldots,P_\ell)\) and iterate
\[
 s_{a+1}=s_a'+\Big(\sum_{j=1}^\ell s_{aj} f_j,0,\ldots,0\Big),
 \qquad f_j=\omega_j/dt,\quad ' = d/dt ,
\]
using the transformed forms. On rows \(0,\ldots,\ell-1\) the last
\(\ell\) columns are invertible by the ordinary Wronskian criterion
(take a constant basis of distinct orders at zero and use the
Vandermonde leading term). If the square determinant through row
\(\ell\) vanished, its first column would be a combination of the
others with rational coefficients \(B_j\). Differentiating that
relation on each of the first \(\ell\) rows and comparing with the
next row gives \(\sum_j s_{aj}(B_j'+f_j)=0\) on those rows.
This forces exactness of all the transformed forms, a contradiction.

Each differentiation adds at most a fixed pole divisor, since the
pole support is fixed and one divides by \(dt\). All transformed
forms use the same fixed bound. Hence the determinant has pole
degree at most \((\ell+1)hn+O(1)\). Adding the last columns times
their primitives to the first gives \(U,U',\ldots,U^{(\ell)}\)
there, with all other entries regular at zero. Thus
\(\operatorname{ord}_0 U\le(\ell+1)hn+O(1)\le R+O(1)\).
This proves the minor assertion, including combinations of lower
rank. Fix one such minor \(\Delta\) over the number field.

**Local accounting.** Enlarge \(B\) by the finitely many places
needed for the expansions \(f_j\) to be integral, using the original
forms. This follows by spreading out the étale chart at \(x\).
At added places work with \(t=cz\), \(|c|_v<1\) tending to one.
The old open disks suffice by the continuation argument. Take
\(n\to\infty\) before passing to the radius limit.

At selected places apply the complementary-minor calculation of
the [test](CM_NEWTON_ADELIC_JET_COMPARISON.md) with the new common
multiplier. Substitution has triangular determinant of absolute value
\(r_v^{(R+C_0)(R+C_0-1)/2}\), and complementary minors of size
\(C_0\) cost \(\exp(O_v(R))\). There are now \(mh\) blocks of powers
of \(\phi\). Each costs \(M_v^{n(n-1)/2}\) apart from exponential
factors, using the same monic Faber change in the univalent case.
Thus
\[
 \log|\Delta|_v\le -R^2(\log r_v-(mh)^{-1}\log M_v)/2
                              +O_v(R\log R).
\]
At good places \(l[t^l]F_j\) is integral for \(l\ge1\). Write
\(J=R+C_0\). Primes \(p\le\sqrt J\) cost at most
\(DR\sum_{p\le\sqrt J}\lfloor\log_p J\rfloor\log p=O_K(R^{3/2})\).
For \(p>\sqrt J\) each entry costs at most one \(p\), only in rows
of index at least \(p\), and only in the \((1-1/m)R\) primitive
columns. The determinant expansion therefore costs at most
\[
 D\sum_p\min((J-p)_+,(1-1/m)R)\log p
   = \tfrac12 DR^2(1-m^{-2})+o(R^2).
\]
This uses every residue degree and the prime number theorem, integrating
\(\min(1-s,1-1/m)\) from zero to one. The product formula gives the
first inequality of (1), and \(L\le H\) for \(m=1\). Combine these
with respective weights \(m/(2(m-1))\) and \(1-m/(2(m-1))\)
to get the asserted bound on \(S\). \(\square\)

## Consequences for the choice of curve

* In genus \(g>0\) take \(k=2g\). Indeed, over a finite extension
  choose \(Q\ne x\) rational and \(a>2g\). Differentials with poles
  bounded by \((a+1)Q\) have dimension \(g+a\) by Riemann–Roch
  and zero residues by the residue theorem. Exact ones come from
  functions with poles bounded by \(aQ\), modulo constants, of
  dimension \(a-g\). Thus every label satisfies (1) and
  \(A\le3-3Dg/(2g+1)\le0\). In particular increasing the genus
  cannot bring the score to its target.
* In any genus with \(h>1\), using only \(M_v=r_v\) forces
  \(L\le H=L/h\), hence \(S\le0\). More generally positive \(S\)
  requires \(\sum d_v\log(M_v/r_v)\ge(h-1)L>0\).
* In genus zero, \(x\) identifies the curve up to coordinates with
  the projective line. Omitting \(k+1\) distinct common points away
  from \(x\) gives \(k\) independent logarithmic differentials.
  Send one omitted point to infinity and use \(ds/(s-a_j)\) at
  the others. Their residues prove independence. For example, with
  \(t\) a global coordinate, omitting \(1,\infty\) at the selected
  places suffices for \(k=1\), since the good open unit disks
  already omit them. If this holds for all three labels then
  \(A\le3-3D/4\le3/4\).
* If omission holds only after shrinking finitely many disks to
  radii \(\rho_v\le1\) in the source, then
  \[
   A_i\le1-\frac{kD}{2(k+1)}
      +(1-1/(2h))\sum_v d_v\log(1/\rho_v).
  \]
  Indeed \(r'_v=\rho_v r_v\) and \(M'_v\le\rho_v M_v\) by
  Schwarz's lemma or the Gauss norm, with equality for the
  univalent convention. Use limits from below at open boundaries.
  This quantifies the cost required to escape (1). No automatic
  omission at exceptional finite places is presumed.

For context, [Bakker–Tsimerman](https://benjamin-bakker.github.io/HMV.pdf),
Theorem A, bound torsion sections of a non-isotrivial family of
abelian varieties with real multiplication over a complex
quasi-projective curve in terms of genus and relative dimension.
In their setting a section of order exceeding the genus-zero bound
on the **family** excludes genus zero. Level on one fiber alone
does not supply such a section.

The scalar obstruction is related to the degree and conformal radius
comparison of [Bost–Charles](https://arxiv.org/abs/2206.14242),
Corollary 8.3.5. The denominator discount \(1-m^{-2}\) is the
one integral block case of the zero-row refinement in
[Calegari–Dimitrov–Tang](https://arxiv.org/abs/2408.15403),
Theorem 2.5.1 and §2.7. The calculation here uses the actual lifted
disks, number-field weights and \(h\) integral columns per power,
then combines two different ranks on the same disks. It makes no
inference about how often the horizontal Hodge denominators fail.
