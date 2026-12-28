# Full three-Selmer sizes in the twists of \(y^2=x^3+16\)

Write \(E_t=E^{(t)}:y^2=x^3+16t^3\), \(K_t=\mathbf Q(\sqrt t)\),
\(r(t)=\dim_{\mathbf F_3}\mathrm{Cl}(K_t)[3]\), \(h(t)=3^{r(t)}\) and
\(s(t)=\dim_{\mathbf F_3}\mathrm{Sel}_3(E_t/\mathbf Q)\).
We count signed squarefree integers once each, by absolute value.
All proportions below are relative to the indicated family. All uses of
[Bhargava's second moment](sources/bhargava-ternary-cubic-2612.02815v1.pdf)
refer to Hexagon 2612.02815v1.

On the negative squarefree progression \(t\equiv5\bmod12\), the
[square-root means for \(\Sha[3]\)](#square-roots-and-exceptional-ranks)
are \(2\) and \(4/3\) at \(t\) and \(2t\), using the stated rank input
for the double. The [full means](#the-full-means-and-the-remaining-marked-count)
are still open. The mixed moment estimate (9) reduces the missing
weighted rank estimate to fixed two-Selmer dimensions.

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
is at least \(1/3\).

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

Put \(H=h(t),\ G=h(-3t),\ J=h(-6t)\). For the second sample use
the [reflected mixed moment (31)](QUADRATIC_UNITARY_AVERAGE.md#reflecting-the-marked-field-at-three)
with first discriminant \(D'\), multiplier two and marked
discriminant \(\Delta=D'/8=-3t\equiv3\bmod9\). Its reflection
is \(t\). Hence \(\mathbf E HJ\to8/3\), while the unfiltered
[fixed multiplier theorem (29)](QUADRATIC_UNITARY_AVERAGE.md#fixed-positive-multipliers)
gives \(\mathbf E GJ\to16/9\). In particular
\[
 \mathbf E (H-1)(J-1)\longrightarrow \tfrac13.
\]
Use that \(H,J\) are powers of three to obtain
\[
 \mathbf1_{H=3}\ge (H-1)(9-H)/12,\qquad
 \mathbf1_{H=3,\,J>1}\le (H-1)(J-1)/4.
\]
The right sides have means tending to \(5/12\) and \(1/12\).
Subtracting gives the lower bound \(1/3\) for \(H=3,J=1\).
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
\(\Sha[3]\) equal to \(2,0\) is at least \(1/3\), using the rank input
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

## Square roots and exceptional ranks

Let \(\mathcal T(X)=\{t<0:|t|\le X,\ t\equiv5\bmod12,\ t\text{ squarefree}\}\).
Write \(\mathbb E_X\) for its uniform mean and \(\mathbb P_X\) for its
probability. Use the following two rows separately.

| \(i\) | curve | field discriminant \(D_i\) | \(h_i\) | \(\nu_i\) | \(e_i\) | \(M_i\) |
|---|---|---:|---|---:|---:|---:|
| 1 | \(E_t\) | \(t\) | \(h(t)\) | 1 | 0 | 6 |
| 2 | \(E_{2t}\) | \(-24t\) | \(h(-6t)\) | 3 | 1 | \(22/9\) |

For \(i=1,2\) put \(R_i=\operatorname{rank} E_{it}(\mathbf Q)\),
\(C_i=\operatorname{corank}_{\mathbf Z_2}\mathrm{Sel}_{2^\infty}(E_{it})\),
\(d_i=\dim_{\mathbf F_2}\mathrm{Sel}_2(E_{it})\), and
\(Z_i=|\Sha(E_{it})[3]|\). The progression calculation and Kummer give
\[
 W_i=h_i^2=3^{-e_i}|\mathrm{Sel}_3(E_{it})|,\qquad
 Z_i=W_i\,3^{e_i-R_i},\qquad
 \mathbb E_X h_i\to 1+1/\nu_i,\quad \mathbb E_X W_i\to M_i .
 \tag{5}
\]
In particular \(Z_2=|\mathrm{Sel}_3(E_{2t})|/3\) holds exactly at rank one.

**Theorem (Square-root means).**
On this progression,
\[
 \lim_{X\to\infty}\mathbb E_X\sqrt{Z_1}=2,\qquad
 \lim_{X\to\infty}\mathbb E_X\sqrt{Z_2}=\frac43 .
 \tag{6}
\]
The first assertion needs no finiteness of Sha. For the second it
suffices that \(R_2=1\) off a density-zero set among the doubles with
\(C_2=1\). This follows from the
[October converse, Theorem 1.1 at \(p=2\)](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
or the [December finiteness input](sources/openai-sha-finiteness-2026-12-25.pdf#page=1).
Here the rank input must cover all but negligibly many of the
corank-one doubles, including those with \(s(2t)>1\).

*Proof.* By [Smith and the signs above](#from-selmer-dimensions-to-sha),
\(C_i=e_i\) off a set of density zero and \(R_i\le C_i\).
Thus \(\delta_i=\mathbb P_X(R_i\ne e_i)=o(1)\) with the indicated
inputs. Even if \(R_2=0\) on some exceptions, \(\sqrt3-1<1\). Hence
\[
 \mathbb E_X|\sqrt{Z_i}-h_i|
 \le\mathbb E_X[h_i\mathbf1_{R_i\ne e_i}]
 \le(\delta_i\,\mathbb E_X W_i)^{1/2}.
\]
This proves (6). More generally, for \(0<\theta<1\), Hölder gives
\[
 \mathbb E_X|Z_i^\theta-W_i^\theta|
 \le 2(\mathbb E_X W_i)^\theta\delta_i^{1-\theta}.
 \tag{7}
\]
Only the comparison is asserted at general \(\theta\). \(\square\)

## How much weight can exceptional ranks carry?

The following estimate controls large **two-Selmer dimensions** under
the full three-Selmer weight. The point is to match two parameters at
every small prime dividing either one. The unmatched large prime
divisors then cost few dimensions. We first prove the needed uniform
sieve estimate.

**Lemma (Small prime factors and local squareclasses).**
Let \(\mathbb P_{i,X}\) give \(t\) probability proportional to \(W_i(t)\).
Take \(y=X^{1/u}\ge5\), \(u\ge2\), and set
\[
 m_y(t)=\prod_{\substack{5\le p\le y\\p\mid t}}p,\qquad
 L_y(t)=(m_y(t),\,t\bmod 24m_y(t)^2).
\]
For some \(c>0\), uniformly over all sets \(B\) of these data,
\[
 |\mathbb P_{i,X}(L_y\in B)-\mathbb P_X(L_y\in B)|
 \ll \exp(-cu\log u)+X^{-c}.
 \tag{8}
\]

*Proof.* For either measure, every set of residues of \(t\bmod q\)
has probability equal to its limiting squarefree density in the
progression, with error \(O(q^A X^{-\eta})\) for some \(A,\eta>0\).
For uniform counting this follows by summing
\(\sum_{a^2\mid t}\mu(a)\) and counting residue classes, with
unnormalized error \(O(q\sqrt X)\). For \(W_i\) use
[Bhargava, Theorem 32 (70), pp. 58–59 and §17.6](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=59).
Intersect the first discriminant family with the test modulo \(q\).
In the second use the image under multiplication by \(-24\) modulo
\(24q\) and intersect with the condition modulo 288. The new moduli
are \(O(q)\). Theorem 32 compares the weighted count with \(M_i\)
times the actual unweighted count, with a power saving even for an
arbitrary union of residues. Divide by the total, which is \(\asymp X\).
This use of the marked count requires no rank condition on its orbits.

In the limiting local model, the primes \(p\ge5\) divide \(t\)
independently with probabilities \(\lambda_p=1/(p+1)\), by counting
allowed residues modulo \(p^2\). Conditional on the divisibilities,
the nonzero multiples of \(p\bmod p^2\) are uniform. The two allowed
residues 5 and 17 modulo 24 are equally likely and independent of
these primes.
We compare each measure with this model. Write \(m=m_y\).
Choose \(b>0\) so that \((2+3A)b<\eta/2\). It suffices to treat
large \(u\) depending on \(b\).

Fix a possible \(m\le X^b\). First impose \(m\mid t\) and the desired
residues modulo \(24m^2\), with model probability \(\rho_m\).
For the remaining primes up to \(y\) we must exclude every divisor.
Group them into blocks
\((y^{2^{-j-1}},y^{2^{-j}}]\), \(j\ge0\), omitting primes below 5
and primes dividing \(m\). There are \(O(1+\log\log X)\) relevant
blocks. Each has \(\sum\lambda_p\le C\) for an absolute \(C\).
Indeed \(\sum_{p\le z}(\log p)/p\le 2\log z\) follows from
\(\log(\lfloor z\rfloor!)\ge\sum_{p\le z}\lfloor z/p\rfloor\log p\).
Thus \(V_j=\prod_{p\text{ in block }j}(1-\lambda_p)\gg1\).

Let \(n_j\) count the prime divisors in block \(j\), and \(k_j\) be
the smallest even integer at least \(bu/8+2j\). Put
\[
 U_j=\sum_{a=0}^{k_j}(-1)^a\binom{n_j}{a},\qquad
 T_j=\binom{n_j}{k_j}.
\]
The two consecutive Bonferroni bounds give
\(0\le U_j-\mathbf1_{n_j=0}\le T_j\). Hence the product of the
\(U_j\) overestimates the required exclusion indicator by at most
\(\sum_j T_j\prod_{\ell\ne j}U_\ell\). In the model,
\(\mathbb E T_j\le C^{k_j}/k_j!\) and
\(V_j\le\mathbb E U_j\le V_j+\mathbb E T_j\). Independence and
\(\sum_j C^{k_j}/(k_j!V_j)\ll e^{-c u\log u}\) show that the
upper product and the error bound have respective expectations
\[
 (1+O(e^{-cu\log u}))\prod_j V_j,\qquad
 O(e^{-cu\log u})\prod_j V_j .
\]
The same comparisons after imposing the initial residues carry
the additional factor \(\rho_m\).

Every expanded product tests divisibility by a squarefree \(a\)
coprime to \(6m\), with
\(a\le y^{\sum_j 2^{-j}k_j}\le y^{bu}=X^b\), since the exponent
is at most \(bu/4+8\) and we are treating large \(u\).
For each product a given \(a\) occurs at most once. The combined
test uses modulus \(24m^2a\). Over all \(m,a\) and products, the
total absolute cost of replacing actual probabilities by model
probabilities is
\(O((1+\log\log X)X^{(2+3A)b-\eta})\).
The main errors sum to \(O(e^{-cu\log u})\) since
\(\sum_m\rho_m\prod_j V_j\le1\), using the blocks for each \(m\).

Finally in the model put \(s=\log u/\log y\). Convexity gives
\(p^s-1\le(u-1)\log p/\log y\) for \(p\le y\), so
\[
 \mathbb P(m>X^b)\le X^{-bs}
 \prod_{5\le p\le y}(1+\lambda_p(p^s-1))
 \le \exp(-bu\log u+2u).
\]
Apply the comparison just proved to the whole event \(m\le X^b\)
to control the complementary probability under each actual measure.
This proves (8) after decreasing \(c\). \(\square\)

**Theorem (Mixed Selmer moments).**
For either \(i\) and every fixed \(a>0\),
\[
 \mathbb E_X\!\left[W_i\,2^{a\max(d_1,d_2)}\right]\ll_a 1.
 \tag{9}
\]
In particular for \(j=1,2\), the \(W_i\)-mass in the uniform mean
where \(R_j\ge k\) is \(O_a(2^{-ak})\), uniformly in \(X,k\).
This assertion uses no finiteness of Sha.

*Proof.* First, for each fixed positive integer \(g\),
\(\mathbb E_X 2^{g d_j}\ll_g1\) by
[Smith II v2, Definitions 2.2, 2.4, Theorem 2.6 and §3.1](sources/smith-twist-families-ii-2207.05143v2.pdf#page=6).
Take \(N=E[2^\infty]\), \(\xi=-1\), the elliptic Kummer conditions
and \(V_0=\{2,3,\infty\}\). The fixed group \(N[-2]=E[2]\)
is irreducible since \(x^3+16\) has no rational root. The only
submodules in the Tamagawa denominator are zero and the whole
\(E[2]\). Both ratios equal one since multiplication by two
identifies \(N/E[2]\) with \(N\). The theorem's size condition
\(4^{200g}\le\log\log X\) holds eventually. All quadratic characters
are admissible. Their height is the product of ramified primes
outside \(V_0\), here \(|t|\) for both twists. Each row injects into
the twists of height at most \(X\), of which there are \(O(X)\)
by the bounded choices at \(2,3,\infty\). Use
\(|\mathcal T(X)|\asymp X\) and positivity.

If \(L_y(t)=L_y(t')\), the two twists in row \(j\) have identical
local squareclasses at \(2,3,\infty\) and the primes of \(m_y\).
Indeed the ratio is 1 modulo 8 at two and 1 modulo each relevant
odd prime, after cancelling the common valuation. All twists have
the same two-torsion module \(V\), since twisting acts by a sign.
At any odd prime of common good reduction the Kummer conditions
in \(H^1(\mathbf Q_p,V)\) are both unramified. To see this, division
by two on the good model is finite étale, so division points are
unramified. The local quotient by two has order \(|V^{G_p}|\),
the size of \(V/(\mathrm{Frob}_p-1)V\) at good primes. The order
formula holds also at bad odd primes by quotienting by an open
pro-\(p\) subgroup on which doubling is bijective. Thus a change
at any odd prime costs at most two dimensions. Indeed imposing
zero localization on one Selmer group at the changed places gives
a common subspace. Its codimension in the first group is at most
the sum of the original local image dimensions. Interchange the groups
for the reverse bound. There are at most \(2u\) primes above \(y\)
dividing \(tt'\), whence
\[
 |d_j(t)-d_j(t')|\le4u.
 \tag{10}
\]

Write \(d=\max(d_1,d_2)\). For \(k\) large take \(u=k/8\) in (8).
Use the union of the fibres of \(L_y\) meeting \(\{d\ge k\}\).
By (10) the union lies inside \(\{d\ge k/2\}\). Thus
\[
 \mathbb P_{i,X}(d\ge k)
 \ll_g 2^{-gk/2}+\exp(-c' k\log k)+X^{-c'} .
 \tag{11}
\]
To check the range and the last error, comparison with the untwisted
curve costs \(O(1)\) dimensions at \(2,3,\infty\) and at most
\(2\omega(|t|)\) elsewhere, where \(\omega\) counts distinct primes.
The local groups at the fixed places are bounded over the finitely
many squareclasses. Since \(\omega(|t|)!\le X\), the maximum possible
\(d\) is \(O(\log X/\log\log X)\). Thus \(y\ge5\) for all relevant
\(k\) once \(X\) is large. Summing (11) against \(2^{ak}\) up to
this maximum costs \(O_a(1)\) for \(g>2a\), with total contribution
\(X^{-c'+o(1)}\) from the last term. This gives (9) by (5).
Finally \(R_j\le d_j\) by Kummer. \(\square\)

**Corollary (A growing cutoff).**
Write \(L=\sqrt{\log\log\log X}\). For some \(c_0>0\),
\[
 \mathbb E_X[W_i\mathbf1_{\{C_i>e_i,\ h_i\le\exp(c_0 L)\}}]
       \ll \exp(-c_0 L).
 \tag{12}
\]
With the corank-one converse at two for row 2, both errors in (6)
are \(O(\exp(-c_0 L))\), decreasing \(c_0\) if necessary.

*Proof.* The cubic \(x^3+16\) is irreducible of nonsquare discriminant,
so the two-division group is \(S_3\). Apply
[Smith II, Case 2.13, Theorem 2.14 and Example 3.3](sources/smith-twist-families-ii-2207.05143v2.pdf#page=9)
with the same height and local conditions as in (9). All twists
are favored by the two ratios above. For each of the finitely many
represented local twist choices at \(V_0\), the theorem bounds
the sum of absolute errors for entire rank sequences by
\(\exp(-cL)\). In the alternating model the probability of staying
forever at a given dimension \(n\ge2\) is zero, since remaining
there at each step requires the zero alternating matrix, of
probability \(2^{-\binom n2}<1\). Every nonincreasing sequence of
nonnegative integers stabilizes. Its terminal value for the actual
twist is the corank, as the finite part drops out. Summing the
errors and using the size comparison in (9) gives
\(\mathbb P_X(C_i>e_i)\ll\exp(-cL)\) by parity.
Multiplication by \(\exp(2c_0L)\) proves (12) for \(3c_0\le c\).
For (6) apply Cauchy–Schwarz as before. The first moments in (5)
have power-saving errors by
[Bhargava, Theorem 32 (68) and §17.6](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=59)
with the fixed discriminant tests, since the oriented cubic count
is \(h_i-1\). \(\square\)

## The full means and the remaining marked count

**Proposition (Full-mean criterion).**
The first row requires no finiteness hypothesis. For the second assume
rank one on a density-one set as in (6) and \(R_2\ge1\) everywhere.
Finiteness of the two-primary part on all doubles suffices for both
requirements by parity. Then
\[
 \begin{aligned}
 5&\le\liminf_X\mathbb E_X Z_1\le\limsup_X\mathbb E_X Z_1\le6,\\
 7/3&\le\liminf_X\mathbb E_X Z_2\le\limsup_X\mathbb E_X Z_2\le22/9 .
 \end{aligned}
 \tag{13}
\]
In each row the following statements are equivalent.

1. \(\mathbb E_X Z_i\to M_i\).
2. \(\mathbb E_X[W_i\mathbf1_{R_i>e_i}]\to0\).
3. \(\mathbb E_X[W_i(R_i-e_i)]\to0\).
4. For every fixed \(k\) the sum of \((h_i-1)(h_i-3)\) on
   \(R_i>e_i,\ d_i=k\) in \(\mathcal T(X)\) is \(o(X)\).

If the two-primary part is finite everywhere on the row, one may
replace \(R_i\) throughout the tests by \(C_i\), and the exceptional
threshold becomes \(C_i\ge e_i+2\).

*Proof.* Put \(B_i=\{R_i>e_i\}\), of probability \(o(1)\). Pointwise
\[
 \tfrac23 W_i\mathbf1_{B_i}\le W_i-Z_i
   =(1-3^{e_i-R_i})W_i\le W_i\mathbf1_{B_i}.
 \tag{14}
\]
With rank parity the lower factor improves to \(8/9\).
This proves the first equivalence. The third implies the second by
integrality. Conversely Cauchy–Schwarz bounds the third expression
by \((\mathbb E_X[W_i\mathbf1_{B_i}])^{1/2}
(\mathbb E_X[W_i d_i^2])^{1/2}\), whose second factor is bounded by (9).

For \(Q_i=(h_i-1)(h_i-3)\), the identity
\[
 W_i=4h_i-3+Q_i,\qquad Q_i\ge0,\qquad
 \mathbb E_X Q_i\longrightarrow 1/\nu_i^2
\]
uses the powers of three and (5). On any subset of \(B_i\) the
contribution of \(4h_i-3\) to the mean is \(o(1)\) by Cauchy–Schwarz.
This proves (13) and reduces statement 2 to the vanishing of the
exceptional \(Q_i\)-mean. By (9) the part with \(d_i>K\) is uniformly
\(O_a(2^{-aK})\), proving equivalence with 4 by letting \(X\) tend
to infinity first. The assertion for \(C_i\) follows from the
two-primary Kummer sequence and Smith's parity formula. \(\square\)

The lower bound \(7/3\) actually needs only Smith. Off the negligible
set \(C_2>1\) one has \(R_2\le1\), hence \(Z_2\ge W_2\ge4h_2-3\).
Removing this set from the linear term costs \(o(1)\). For the
upper bound the difference matters. Even with the corank-one
converse, rank zero on the remaining exceptions would give
\(Z_2=3W_2\). Thus the sign in (14) needs the additional input.

**Counting the remaining weight.** There are \((h_i-1)/2\) cubic
fields of discriminant \(D_i\), up to isomorphism. Thus \(Q_i/4\)
counts **ordered pairs of distinct fields**. Equivalently \(Q_i\)
counts ordered independent cubic characters. One can instead use
the marked parametrization with a single bounded region as follows.
On any subset of \(B_i\), replacing \(Q_i\) by
\((h_i-1)(\nu_i h_i-1)/\nu_i\) changes the sum by \(o(X)\), since
the difference is \(O(h_i)\).

For \(D=D_i\) use the lifts \((J,\alpha)\) of
[Bhargava, §§2–3, Proposition 8](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=8).
Here \(V_D\) is the group of virtual units defined above by
\(J^3=(\alpha)\) modulo principal scaling. Write
\(M=\alpha^{1/3}J^{-1}\), using real cube roots at real embeddings.
For a vector \(w\in M\) set
\[
 x=w\bar w,\qquad c(w)=(w^3-\overline{w^3})/\sqrt D .
\]
The bar exchanges the two embeddings. At a complex place changing
the cube root merely rotates \(M\) and its marks. Count triples
consisting of a cubic field of discriminant \(D\), a lift in \(V_D\)
and a primitive \(w\in M\) with
\[
             \|w\|\le 2|D|^{1/4},\qquad c(w)>0 .
 \tag{15}
\]
Use the maximum norm in the real case and the complex absolute value
otherwise. This is a restriction of the orbit count in Proposition 8,
with its factor of one half. Indeed \(w^3\) has trace of absolute
value \(\sqrt{4x^3+Dc^2}\) and norm \(x^3\), so the bound is invariant
under the trace sign and is determined by \(D,c,x\).

For all large \(|D|\) the number of triples is bounded above and
below by positive absolute multiples of \((h_i-1)(\nu_i h_i-1)\).
Here are the details. The identity lattice has no qualifying mark,
since a nonrational integer in the field has length at least
\(\sqrt{|D|}/2\) and rational marks have \(c=0\). Every other lift
has a primitive shortest vector in the ball by Minkowski, since the
covolume is \(\sqrt{|D|}\) or \(\sqrt{|D|}/2\), respectively.
Its \(c\) is nonzero by the
[proof following Theorem 22, p. 39](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=39).
Indeed \(w^3\in\mathbf Q\) would give \((w^3)^2=x^3\), hence
\(w^3=n^3\) for a rational integer \(n\), and for \(w=\alpha^{1/3}z\)
this gives \(zJ=n\mathcal O\), the identity lift. Choose the sign
giving \(c>0\). The number of primitive vectors in the ball is
uniformly bounded by the triangle argument used above. Multiply by
the number of cubic fields and use \(|V_D|=\nu_i h_i\).
Thus the same \(o(X)\) test in statement 4 can use (15), without
an interchange of mark and height limits.

**Open question (Weighted rank exceptions).**
For each fixed \(k\), are there \(o(X)\) such triples on
\(d_i=k,\ C_i\ge e_i+2\)? Under the stated finiteness input this
would give exactly \(6\) and \(22/9\). Bhargava’s Theorem 32 allows
congruences on the first cubic. It supplies (8), but (10) still loses dimensions
at the large primes and gives no comparison of the higher Selmer
pairings inside a fibre. By (12) and the upper bound for the count in (15) it
suffices to count on \(h_i>\exp(c_0 L)\). Even after (9) a fixed
exceptional rank could carry a positive portion of the independent pairs.

For example, the numerical moment constraints alone admit the
following probability models, separately in each row. Take
\(L=3^n\), \(n\ge2\), give \(h=L\) probability
\(p=1/(\nu_i^2(L-1)(L-3))\), give \(h=3\) probability
\((1/\nu_i-p(L-1))/2\) and put the rest at \(1\).
Then \(\mathbb E h=1+1/\nu_i\) and \(\mathbb E h^2=M_i\) exactly.
Set \(R=e_i+2\) at \(L\) and \(R=e_i\) elsewhere, and even take
\(d=R\). All fixed exponential moments of \(d\) under \(h^2\)
weight are bounded and the exceptional probability tends to zero.
Yet the mean deficit in (14) tends to \(8/(9\nu_i^2)\).
This is a test of the moment inference only. It makes no claim
about arithmetic realization or the marked orbit distribution.

## Scope and comparison

[Nekovář, Theorem 4.6](sources/nekovar-class-numbers-shimura.pdf#page=11)
determines the dimensions for the two degree-three isogenies of the
Fermat twists. His proof uses the unramified subspaces and Cassels'
ratio. In the graph case here the local projections are both surjective
but the full local condition relates them. The computation above
keeps this relation. The
[general bounded-mean comparison](HECKE_THREE_SELMER_QUADRATIC_CLASS_GROUPS.md)
also discusses average isogeny Selmer sizes. The exact mean here
concerns this single quadratic twist family. The simultaneous
bound also uses the unitary count with one reflected field.
Unbounded doubling gaps remain a separate question.

These are internal written deductions using the cited theorems as
external inputs. Priority, external review, independent replay of the
preprints and formal verification are not asserted.
