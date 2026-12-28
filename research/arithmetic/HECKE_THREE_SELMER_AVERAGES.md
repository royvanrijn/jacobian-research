# Full three-Selmer sizes in the twists of \(y^2=x^3+16\)

Write \(E_t=E^{(t)}:y^2=x^3+16t^3\), \(K_t=\mathbf Q(\sqrt t)\),
\(r(t)=\dim_{\mathbf F_3}\mathrm{Cl}(K_t)[3]\), \(h(t)=3^{r(t)}\) and
\(s(t)=\dim_{\mathbf F_3}\mathrm{Sel}_3(E_t/\mathbf Q)\).
We count signed squarefree integers once each, by absolute value.
All proportions below are relative to the indicated family. All uses of
[Bhargava's second moment](sources/bhargava-ternary-cubic-2612.02815v1.pdf)
refer to Hexagon 2612.02815v1.

**Theorem (Complete mean).** The mean of \(3^{s(t)}\) is \(58/9\).
It is \(19/3\) for positive twists and \(59/9\) for negative twists.
Here are the separate means in the four squareclasses of \(\mathbf Q_3^\times\).
The weights are within either sign.

| Local representative of \(t\) | Weight | \(t>0\) | \(t<0\) |
|---|---:|---:|---:|
| \(1\) | \(3/8\) | \(6\) | \(22/3\) |
| \(-1\) | \(3/8\) | \(22/3\) | \(6\) |
| \(3\) | \(1/8\) | \(6\) | \(22/3\) |
| \(-3\) | \(1/8\) | \(14/3\) | \(46/9\) |

For the first three rows the local image at 3 fills a single character
coordinate. In the last row it is a graph. The additional statistic pairs
a cubic character killing a prime over 3 with a virtual unit that is a
cube at 3 **in the same field**. The two conditions can be imposed in
Bhargava's Theorem 6 using only the first cubic and the marked value \(c\).
We prove the theorem after computing this statistic.

## The progression and the two discriminants

**Theorem (Simultaneous small Selmer groups).** For \(t<0\) squarefree,
\(t\equiv5\bmod12\), the respective means of \(3^{s(t)},3^{s(2t)}\)
are \(6,22/3\). The lower proportion with \((s(t),s(2t))=(2,1)\)
is at least \(1/4\).

*Proof.* Neither parameter is a trivial squareclass. At 3 they are
respectively inert and split, so the
[unit formula (1)](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three)
gives
\[
 3^{s(t)}=h(t)^2,\qquad 3^{s(2t)}=3h(-6t)^2.
\]
At 2 the curve before twisting has good reduction, and the ramified
twist by \(2t\) has zero local image by the
[unramified comparison (3)–(5)](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md#the-two-characters-and-the-fixed-set-of-places).
The three discriminants of \(K_t,K_{2t},K_{-6t}\) are \(t,8t,-24t\).
Indeed \(t\equiv1\bmod4\) and both other radicands are squarefree
and \(2\bmod4\). For \(|t|\le X\) the two moment samples are exactly
\[
 \begin{array}{ll}
 -X\le D<0, & D\equiv5\pmod {12},\\
 0<D'\le24X, & D'\equiv168\pmod {288}
 \end{array}
\]
among fundamental discriminants. Conversely, in the second row
\(D'/4=6(7+12k)\) is squarefree by fundamentality, so
\(t=-D'/24\) recovers the progression. The samples have equal
cardinality, asymptotic to \(3X/(4\pi^2)\) by the squarefree sieve
(\(X/12\) times \(\prod_{p>3}(1-p^{-2})\)). There is no factor of 24
in the normalized mean.

By [Corollary 29(i) and its proof, pp. 55–56](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=55),
the first and second moments of \(h\) are \(2,6\) in the first
sample and \(4/3,22/9\) in the second. For the first moments see also
[Bhargava–Varma, Corollary 4 and §5.4](sources/bhargava-varma-1401.5875v1.pdf#page=3).
Here the restrictions specify unions of local quadratic algebras at
2 and 3. This proves the means.

For \(H=h(t)\) and \(J=h(-6t)\), powers of three, use
\[
 \mathbf1_{H=3}\ge (H-1)(9-H)/12,\qquad
 \mathbf1_{J>1}\le(J-1)/2.
\]
The right sides have means tending to \(5/12\) and \(1/6\).
Subtracting gives the lower bound \(1/4\) on the same parameters.
No joint distribution or existence of a limiting proportion is needed.
\(\square\)

For example \(t=-31\) gives discriminants \(-31,744\). In the
imaginary field the Minkowski bound is below 4, 3 is inert and a
prime over 2 is nonprincipal with principal cube, by the norm form
\(a^2+ab+8b^2\). In \(\mathbf Q(\sqrt{186})\) the bound is below 14.
The primes 2 and 3 ramify, 11 is inert, and the norms of
\(14+\sqrt{186},12+\sqrt{186},15+\sqrt{186}\) are \(10,-42,39\).
They express a prime over each of \(5,7,13\) in terms of ramified
classes. Thus \(H=3,J=1\).

## From Selmer dimensions to Sha

**Corollary (Simultaneous asymmetry).** On the same progression, the
lower proportion with ranks \(0,1\) and respective dimensions of
\(\Sha[3]\) equal to \(2,0\) is at least \(1/4\), using the rank input
below. No finiteness input is needed for the rank-zero side.

*Proof.* There is no rational three-torsion on either twist since
neither \(u\) nor \(-3u\) is a square for \(u=t,2t\). Hence
\[
 s(u)=\operatorname{rank} E_u(\mathbf Q)+\dim_{\mathbf F_3}\Sha(E_u)[3].
\]
The root numbers are \(+1,-1\). Indeed
[Nekovář, §§II.2, II.4 and III.5, pp. 9, 12–13](sources/nekovar-class-numbers-shimura.pdf#page=13)
gives the sign \(\left(\frac{-3}{|u|}\right)\) for the twist
\(uY^2=4X^3-27\) with \(3\nmid u\). Its model
\(y^2=x^3-432u^3\) is the quotient of \(E_u\) by the line at \(x=0\)
(the map on \(y^2=x^3+b\) is
\((x,y)\mapsto((x^3+4b)/x^2,y(x^3-8b)/x^3)\)).
Isogeny preserves the sign. Here \(|t|\equiv1\) and
\(2|t|\equiv2\bmod3\).

[Smith, Theorem 1.1 and (1.1)–(1.2)](sources/smith-bsd-implies-goldfeld-2503.17619v1.pdf#page=2)
give full \(2^\infty\)-Selmer corank at most one outside \(o(X)\)
exceptions up to \(X\). This is Case I since \(x^3+16\) has no rational
root. Apply the estimate up to \(X\) and \(2X\) and use injectivity of
doubling. The union of the exceptions is negligible even relative to
the progression. Parity fixes the two coranks at zero and one there.
The first rank is zero. For the second,
\[
 1=\operatorname{rank} E_{2t}(\mathbf Q)+
       \operatorname{corank}_{\mathbf Z_2}\Sha(E_{2t})[2^\infty].
\]
Thus it suffices to have zero divisible 2-primary corank on the doubled
side outside a negligible subset of the selected pairs. This is equivalent
pointwise to finiteness of that primary part by
[Milne, ADT I, Remark 6.7](sources/milne-arithmetic-duality-2006.pdf#page=85).
[OpenAI, Theorem 1.1](sources/openai-sha-finiteness-2026-12-25.pdf#page=1)
supplies this over \(\mathbf Q\) alone. We use the corrected December 25
text of the December 19 preprint, with the same theorem statement and
final deduction on pp. 599–600. Removing the exceptions from the preceding
theorem and applying Kummer gives the result. \(\square\)

There are two useful refinements of the input. On **every** selected
double \(s(2t)=1\) already bounds the rank by one. Finiteness of just
\(\Sha(E_{2t})[3^\infty]\) there also suffices. Indeed the finite
reduced primary group has a perfect alternating pairing by
[Milne, I, Remark 6.10(b) and Theorem 6.13(a)](sources/milne-arithmetic-duality-2006.pdf#page=87),
so has even three-rank by pairing cyclic factors of maximal order and
splitting off their orthogonal complements. Without finiteness this
argument gives \(3^\infty\)-Selmer corank one, since only a divisible
part can contribute the odd dimension besides points. Thus the
[October all-prime converse, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at \(p=3\) is an alternative to the general finiteness preprint. On the selected doubles with dyadic corank one, rank
one is equivalent to finiteness of either primary part separately.
Indeed rank one exhausts both coranks. Smith alone on the negative-sign
side allows rank zero with divisible Sha.

## The ramified local conditions

Write a squarefree parameter divisible by three as \(-3d\), where
\(3\nmid d\), and set \(e=\mathbf1_{d>0}\), \(\nu=3^e\).
For \(d\equiv1\bmod3,\ d\ne1\), let
\[
 q=\dim_{\mathbf F_3}(\mathrm{Cl}(K_d)/\langle[\mathfrak p]\rangle)[3],
 \quad \mathfrak p\mid3,\qquad
 a=r(-3d),\qquad A=3^a,\quad B=3^q .
\]
The two possible primes have inverse classes. The quotient is taken
before taking three-torsion.

**Proposition (Ramified formula).** For \(d\equiv-1\bmod3\) one has
\(s(-3d)=2r(d)+e\). For \(d\equiv1\bmod3,\ d\ne1\),
\[
 \ell=q+e+1-a\in\{0,1,2\},\qquad
 s(-3d)=a+q+\mathbf1_{\ell=1}.
 \tag{1}
\]
Equivalently in the latter case,
\[
 3^{s(-3d)}=6AB-\tfrac32(A^2/\nu+\nu B^2).
 \tag{2}
\]
The two exceptional global squareclasses satisfy \(s(1)=s(-3)=1\).

*Proof.* Write \(M_u=\mathbf F_3(\chi_u)\). For \(t=-3d\) the two
lines are \(M_t,M_d\). Use the
[tangent projections](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three)
in that order,
\[
 f_Q=y+2\sqrt{-3t}(x+2t),\qquad f_T=y+4t\sqrt t .
\]
Their values are read modulo cubes over the respective fields of
definition, up to inversion. Square scaling changes the functions by
cubes. The unramified conditions off 3 for \(E_t\) and \(E_d\) agree
coordinate by coordinate, with the two lines interchanged. In both
local calculations below the unit square roots exist by Hensel lifting.

For \(d\) inert, take \(t=3\) locally, \(x=1,\ y^2=433,\ y\equiv1\bmod9\).
Then \(f_Q=y+42\sqrt{-1}\) is noncubic in the unramified quadratic
extension, as its eighth power is not 1 modulo 9. With \(\pi^2=3\),
\(f_T=y+12\pi\equiv(1-\pi)^3\bmod\pi^4\) is a cube. Indeed the
logarithm identifies \(1+\pi^2\mathcal O\) with \(\pi^2\mathcal O\),
so its cubes fill \(1+\pi^4\mathcal O\).
The one-dimensional Kummer image therefore fills the \(M_t\)
coordinate (the minus line of the unramified quadratic units modulo
cubes). This is exactly the same local condition as for \(E_d\) at
inert 3, giving the first formula.

For \(d\) split, take \(t=-3\) locally, \(\sqrt{-3t}=3\) and
\(\pi^2=-3\). Now
\[
 U=H^1(\mathbf Q_3,M_t)=\mathbf Q_3^\times/\mathbf Q_3^{\times3},
 \qquad V=H^1(\mathbf Q_3,M_d)=H^1(\mathbf Q_3,\mathbf F_3)
\]
both have dimension two. The local image has dimension two by the
local point index formula. Its projection to **each** space is an
isomorphism, as the following two points show.

* Take \(x=1,\ y^2=-431,\ y\equiv1\bmod9\). Then
  \(f_Q=y-30\equiv7\bmod9\) is a noncube unit.
  Also \(f_T=y-12\pi\equiv1+4\pi^3\bmod\pi^4\).
* Take \(x=3,\ y=9b,\ b^2=-5,\ b\equiv1\bmod3\).
  Then \(f_Q=9(b-2)\) has valuation two, while
  \(f_T=\pi^3(4+b\pi)\).

The two \(f_Q\) classes
are independent by valuation. In \(\mathbf Q_3(\pi)\) a cube with
residue 1 is 1 modulo \(\pi^4\), since
\((1+c\pi)^3\equiv1+(c^3-c)\pi^3\bmod\pi^4\).
After dropping the cube \(\pi^3\), the two \(f_T\) units have first
nonzero terms in degrees 3 and 1, so are independent as well.

Consequently the Kummer space is the graph of an isomorphism
\(g:U\to V\). The symmetric local Tate pairing vanishes on each
coordinate by the Weil pairing and identifies \(V\) with \(U^*\).
The graph is isotropic. These facts use
[Klagsbrun–Mazur–Rubin, Theorem 3.1, Lemma 3.4 and Lemma 5.4](sources/klagsbrun-mazur-rubin-disparity-1111.2321v4.pdf#page=5)
with the curve \(E_t\) itself, coefficient prime three and **trivial**
twisting character in Definition 5.3. In particular
\(g(u)(u)=0\), since 2 is invertible.

We compute the two global images under localization at 3. In each
coordinate write *relaxed* for unramified away from 3, with no
condition at 3, and *strict* for the kernel of this localization.
Assume first \(d\ne1\).

* On \(M_t=\mu_3\otimes\chi_d\) the strict space has dimension
  \(a\), since the local unramified space at 3 vanishes. It consists
  precisely of virtual units \([\alpha]\) of \(K_d\), meaning
  \((\alpha)=J^3\), that are cubes at both primes over 3.
  The relaxed space has dimension \(q+e+1\). Indeed the virtual
  units contribute \(r(d)+e\). Extra valuations modulo three must be
  opposite at \(\mathfrak p,\bar{\mathfrak p}\), and a nonzero pair
  is possible exactly when \(2[\mathfrak p]=0\) in
  \(\mathrm{Cl}(K_d)/3\). This is the condition that
  \(\mathfrak p/\bar{\mathfrak p}\) times a cubed fractional ideal
  be principal. Its generator then has cube norm, giving the required
  minus class. In this case \(q=r(d)\), otherwise \(q=r(d)-1\).
  The localized space \(L\subset U\) thus has dimension \(\ell\).
* On \(M_d\) strict classes are unramified characters trivial on
  \([\mathfrak p]\), of dimension \(q\). The relaxed dimension is
  \(a+1-e\) by the split ray calculation in the
  [unit formula, proof of (1)–(2)](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three).
  Indeed it gives \(r(d)+1-\epsilon\) with \(a=r(d)+e-\epsilon\).
  The image in \(V\) has dimension \(2-\ell\). By global reciprocity
  it annihilates \(L\), since the local pairings away from 3 vanish
  on the common Kummer conditions. Hence it is \(L^\perp\).

The two global coordinates can be chosen independently before imposing
the local condition at 3. The graph meets \(L\oplus L^\perp\)
trivially if \(\ell=0,2\), and in a line if \(\ell=1\), since
\(g(u)(u)=0\). Adding the two strict dimensions proves (1).
Now \(A/(\nu B)=3^{1-\ell}\), so dividing (2) by \(AB\) gives
\(1,3,1\) for the three possible dimensions.

For \(d=1\) the relaxed spaces on \(\mu_3,\mathbf F_3\) are the
line generated by 3 and the cubic character line modulo 9 by
[ray class reciprocity](sources/milne-cft403.pdf) over \(\mathbf Q\),
since \(1+9\mathbf Z_3\) consists of cubes and
\((\mathbf Z/9)^\times/\{\pm1\}\) has order three.
Both localize injectively, and their images annihilate each other.
The graph thus gives \(s(-3)=1\). At \(t=1\) the unit calculation
allows precisely the character coordinate, giving \(s(1)=1\).
\(\square\)

## A character and a virtual unit at the same split prime

**Lemma (Two tests at three).** Fix a sign and a positive-density
congruence family of fundamental discriminants \(D\) with \(3\) split.
Let \(d\) be the squarefree radicand, so \(D=d\) or \(4d\). In the
notation of (1), ordered by \(|D|\),
\[
                  \operatorname{Avg}(A-1)(B-1)=1/3.              \tag{3}
\]

*Proof.* We give the modification of
[Bhargava, §§2–5 and 16.1–2](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=8)
in detail. Write \(h=h(d)\). A cubic field of discriminant \(D\)
corresponds to an inverse pair of nontrivial cubic characters of
\(\mathrm{Cl}(K_d)\). Requiring complete splitting at 3 leaves
\((B-1)/2\) choices, by Frobenius at \(\mathfrak p\).
There are \(\nu h\) virtual units \((J,\alpha)\) up to
\((J,\alpha)\sim(\lambda J,\lambda^3\alpha)\). Exactly \(A\)
of them are cubes locally at 3, by the strict \(M_{-3d}\) calculation.
The unrestricted mean of \((h-1)(\nu h-1)\) is 3 by Corollary 29(i)
and its proof.

In [Theorem 6 and Proposition 8](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=11)
retain the discriminant restrictions and impose
\[
           F\bmod3\text{ has type }111,\qquad 9\mid c .
 \tag{4}
\]
These are allowed invariant congruences on the first cubic and the
marked value. They are insensitive to the two orientations. The
first test has relative mass \(1/3\) on split discriminants, even
with the fixed congruences, by Corollary 29(ii), proof. We compute
the effect of the second test in two ways.

**In the local integral.** For fixed \(F\) the proof of
[Lemma 11, pp. 17–18](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=17)
gives total mark mass \(1-3^{-2}\) in the split ring \(\mathbf Z_3^2\).
Here \(\beta=(y+c\sqrt D)/2\) generates the cube of a primitive integral
ideal. As \(\sqrt D\) is a unit the condition \(9\mid c\) says \(\beta_1\equiv\beta_2\bmod9\).
Both must be units, since at least one is a unit. Thus only the unit
ideal enters. In this part of Lemma 11 put \(\beta=v z\), with
\(z=(z_1,z_2)\) a pair of units and \(v=z_1z_2\). The measure is
additive \(dz_1\,dz_2\). The congruence becomes \(z_1\equiv z_2\bmod9\),
of measure \((2/3)^2/6\). The relative mass is consequently
\[
               \frac{(2/3)^2}{6(1-3^{-2})}=\frac1{12}.
\]
It is independent of \(F\). Thus (4) multiplies the marked main term
by \(1/36\). More precisely, for each fixed mark scale \(R\) take the
smooth weights in §16.1 with discriminant scale \(X\). The tests persist
as the fundamental sieve cutoff goes to infinity after \(X\), since
Corollary 7 and Theorem 26 bound the discarded terms absolutely.
Proposition 8 identifies the resulting count with the restricted sum
in (7) of that paper, including the factor \(1/2\).

**On a fixed lift.** Now \(\beta=\alpha z^3\) for the primitive vector
\(z\in J^{-1}\). Choose \(J\) prime to 3 by principal scaling, so
\(\alpha_1,\alpha_2\) are units with product a cube. The test requires
\(z_1,z_2\) units and
\[
                \alpha_1 z_1^3\equiv\alpha_2 z_2^3\bmod9 .
\]
It forces the two local cube classes of \(\alpha\) to agree, since
\(1+9\mathbf Z_3\) consists of cubes. They are inverse, so both vanish.
Conversely for such a lift absorb local cube roots into the coordinates
of \(z\). Cubes of units modulo 9 are \(1,-1\) according to the residue
modulo 3. Thus exactly two of the eight nonzero vectors modulo 3 pass,
a fraction \(1/4\). The local basis changes permute these eight vectors.

Here is why this fraction survives removal of the mark. Use the
normalized lattices \(|D|^{-1/4}\alpha^{1/3}J^{-1}\) and the smooth
compactly supported pullback weight \(f\) of Theorem 5. Their covolume
\(\kappa_\sigma\) is fixed in each sign. First restrict to lattices
with shortest length at least \(\delta>0\). Reduced bases are uniformly
bounded there. For any one nonzero class modulo 3, the primitive
sum of \(f(w/R)\), divided by \(R^2\), tends uniformly to
\[
 \frac{\int f}{9\kappa_\sigma}
       \sum_{3\nmid m}\frac{\mu(m)}{m^2}
       =\frac{\int f}{8\kappa_\sigma\zeta(2)} .
\]
Indeed in Möbius inversion each \(m\) prime to 3 permutes the classes.
For fixed \(m\) use the Riemann sum on a translate of three times the
lattice at scale \(R/m\). The nonzero point count is
\(O_{\delta,f}((R/m)^2)\) by packing, and zero once the support radius
is less than \(\delta\). This gives a summable uniform majorant.
The number of lifts with field multiplicities is \(O(X)\) by Theorem 4.

On the remaining nonidentity lattices the normalized primitive sum is
bounded uniformly, by the disjoint triangles argument in the proof of
Theorem 5 (collinear primitive vectors give at most two). Theorem 4,
equation (5), bounds their total weighted multiplicity on the support
by \(O(X\delta^2)+o(X)\). The identity lift contributes nothing for
fixed \(R\) and large \(X\), since only rational vectors are short
enough and they have \(c=0\). Thus in the order \(X\to\infty\),
\(R\to\infty\), \(\delta\downarrow0\), the restricted unmarked
expression is \((B-1)(A-1)/2\) times **one quarter** of the usual
archimedean constant. Comparing to the unrestricted count therefore
gives
\[
 \tfrac14\operatorname{Avg}[(A-1)(B-1)]=\tfrac1{36}\cdot3.
\]
This comparison first gives the limit for every smooth discriminant
weight supported away from zero, since the mark removal errors tend
to zero in the specified order. Positivity gives interval cutoffs by
smooth approximation, with the initial segment controlled by the
unrestricted linear bound of Theorem 4. This proves (3). \(\square\)

## Assembly of the means

*Proof of the complete mean.* For a squarefree \(d\) prime to three
write \(D=\operatorname{disc} K_d\), omitting \(d=1\). Then
\(\operatorname{disc}K_{-3d}=-3D\) since \(-3\equiv1\bmod4\).
Within each sign and fixed nonzero residue of \(d\bmod3\), separate
\(d\equiv1,2,3\bmod4\). The resulting \(D\)'s are precisely the odd
fundamental discriminants or the ones \(8,12\bmod16\), respectively,
with the specified residue modulo 3. The cutoffs are multiplied by
\(1,4,4\). Multiplication by \(-3\) is a bijection onto the reflected
congruence families with cutoffs tripled, since division by \(-3\)
preserves fundamentality on this image. Equivalently impose the
original residue tests after division and exclude \(9\mid D'\).
All these families have positive density. Thus the same conditional
means apply in each dyadic part and in their union.

The unit formula gives the first two rows, and the inert ramified
formula gives the third, by Corollary 29(i). For the fourth row
\(t=-3d\) with \(d\equiv1\bmod3\), use
[Corollary 29(i)–(ii) and its proof](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=55)
for \(A,A^2\) on the reflection and \(B,B^2\) on the original field
with split prime 3. In particular \(\operatorname{Avg} B=1+1/(3\nu)\)
and \(\operatorname{Avg} B^2=1+4/(3\nu)+1/(9\nu^2)\).
Equation (3) gives the product column by adding the two first
moments and subtracting \(2/3\). All entries after \(\nu\) are means.

| Sign of \(d\) | \(\nu\) | \(A\) | \(A^2\) | \(B\) | \(B^2\) | \(AB\) | (2) |
|---|---:|---:|---:|---:|---:|---:|---:|
| positive | 3 | 2 | 6 | \(10/9\) | \(118/81\) | \(22/9\) | \(46/9\) |
| negative | 1 | \(4/3\) | \(22/9\) | \(4/3\) | \(22/9\) | 2 | \(14/3\) |

Within either sign the squarefree sieve gives relative weight \(3/4\)
to \(3\nmid t\) and \(1/4\) to \(3\mid t\), divided equally by unit
residue in each case. This gives the displayed weights. The two
unit rows contribute \(5\) to either sign, the ramified rows add
\(4/3\) for positive and \(14/9\) for negative parameters. Averaging
the two signs gives \(58/9\). \(\square\)

## Scope and comparison

[Nekovář, Theorem 4.6](sources/nekovar-class-numbers-shimura.pdf#page=11)
determines the dimensions for the two degree-three isogenies of the
Fermat twists. His proof uses the unramified subspaces and Cassels'
ratio. In the graph case here the local projections are both surjective
but the full local condition relates them. The computation above
keeps this relation. The
[general bounded-mean comparison](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md)
also discusses average isogeny Selmer sizes. The exact mean here
concerns this single quadratic twist family. The
[mixed moment at \(D,8D\)](QUADRATIC_MIXED_CUBIC_MOMENT.md)
and unbounded doubling gaps remain separate questions.

These are internal written deductions using the cited theorems as
external inputs. Priority, external review, independent replay of the
preprints and formal verification are not asserted.
