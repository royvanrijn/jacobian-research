# The two exceptional places of the 431 Kummer surface

Let \(X=\operatorname{Kum}(E\times A)\) for the conductors \(431,228442499\).
Use the [models and marking](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
and the [diagonal coordinates](HECKE_KUMMER_DIAGONAL.md#coordinates-on-the-whole-nonzero-locus).
Thus \(dy^2=F(x),\,dw^2=H(u),\,z=dyw\), modulo simultaneous negation.
At either exceptional prime put \(D=-101,\ U=(u+r)/p\).
Write **V** for \(U\) a unit. Here the twist is necessarily \(D\) locally.
On V choose \(w/(u+r)\equiv\gamma\) as in the diagonal proof, so that
the first point \(P\) has a definite sign. Write the two first reductions as
\[
           iG+jT,\qquad hG'+lT',\qquad (n,n')=(32,4304).
\]
The long indices have moduli \(n,n'\), the short ones modulus two.
By the [Brauer calculation](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set)
the invariant is zero off V, and on V is half the parity of the long index.

**Theorem (Approximation at both exceptional primes).**
Every product of opens at \(61,8689,\infty\) containing a triple with
equal finite invariants contains rational chart points on infinitely many
distinct common quadratic twists of positive rank on both sides.
This uses the [low-corank Selmer converse, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at two as accepted in this project. The proof at these three places needs
no prime-density estimate. It does not settle full adelic approximation.

For a direct example take \(d=-13231\) and
\[
 P=\left(\frac{167}{121},\frac{332}{1331}\right),\qquad
 Q=\left(-\frac{143200327415}{88965244},
              \frac{219373229875193851}{48261064877924}\right).
\]
Transporting both ordinates by the square roots \(58,4684\) of
\(d/D\) on reduction gives the chosen orientations. The units are
\(33,6592\) and \(P\) reduces to \(14G+T,2734G'+T'\).
Thus \(([2311]P,Q)\) gives **exactly** \(2G+T,2G'+T'\)
on reduction, since \(2311\cdot14\equiv2\bmod32\) and
\(2311\cdot2734\equiv2\bmod4304\). This certifies a particular
pair of reductions without any assertion about generators.

We first prove a separate strengthening of binary prescription. For full
precision we use four individual Cassels–Tate calculations together with
explicit points. This avoids inferring control at 269 or on the formal
groups from a distribution at two. The [nonzero diagonal](HECKE_KUMMER_DIAGONAL.md)
is already known. The work below is on the zero diagonal. Here is how the
cases fit together. An index on V is always taken even in this table.

| Target | Argument |
|---|---|
| Both on V | [Regular first reductions and the origin at 61](#both-places-on-v), then the finite roots and the multiplier 269 |
| Just one on V, the other unramified | [Leaving V](#leaving-v-at-one-place) and the earlier [zero regions](HECKE_KUMMER_ZERO.md) |
| Just one on V, the other ramified | The same exits for the three easier types, then [the gluing cubic with returns](#ramification-against-v) |
| Neither on V | The zero regions, the [ramified-pair theorem](HECKE_KUMMER_TRACE.md) and [unit coverage at 61](#full-unit-coverage-at-active-61) against the remaining ramified types |

The multiplier 269 on the first factor is useful throughout.
It permutes every first local group at 61. At 8689 on V it
carries the locus \(269\nmid h\) **onto** the locus \(269\mid h\).
Indeed the first groups on reduction have the exponents above, and the
multiplier is a unit on both formal groups. For the other twists
at 61 use the [unit and ramified group descriptions](HECKE_KUMMER_ZERO.md#from-cubic-disks-to-elliptic-targets).

## Reading the next bit with the other curve

**Theorem (Marked generators modulo four).**
Fix nonsquare unit twists at both places and any local specifications
at \(2,431,\infty\) giving odd–odd parity. At each exceptional prime
independently prescribe \(j,\epsilon\in\{0,1\}\) and either binary
class of \(A^D\) on V. On a set of twists of positive natural density
in the family ordered by absolute fundamental discriminant, both
ranks are one and the generators have the stated
second binary classes and first classes
\[
                         jT+2\epsilon G\bmod 4
\]
with the primed convention at 8689. In particular take both bits one
at both places. These classes are insensitive to the choices of sign.
Good reduction and the formal group identify the first quotient with
\(\mathbb Z/4\oplus\mathbb Z/2\). The second binary bit besides valuation
is the square character of \(D U\), from either close-root entry.

Use the notation and inputs of the [localized law](HECKE_KUMMER_LOCALIZATION.md#the-distribution-with-localization-retained),
with just the exceptional pair relaxed. In this paragraph \(U_E,W_A\)
denote its two binary local conditions in dimension eight,
\(I=U_E\cap W_A\) has dimension two, and \(x_0=(jT,lT')\in I\)
in binary coordinates. Let \(y_1,y_2\) be the prescribed second classes
supported separately. They lift a basis of \(W_A/I\) since their
valuation bits are the two unit vectors.

Choose the relaxed image \(L\) so
\[
 L\cap U_E=\langle x_0\rangle,\qquad
 L\cap W_A=\langle x_0,y_1,y_2\rangle .
\]
Indeed complete the \(y_i\) by their duals in \(U_E\) to two
hyperbolic planes. Their orthogonal complement contains \(I\) as
a singular Lagrangian. In it take a singular Lagrangian meeting \(I\)
in exactly \(\langle x_0\rangle\), by taking the indicated basis vectors
of \(I\) and the complementary duals in a hyperbolic basis. Adjoin the
\(y_i\). Take strict dimension zero if \(x_0\ne0\), one otherwise.
In formula (3) there the required parity is \(1-\dim\langle
x_0\rangle\bmod2\), so this gives positive mass. Thus \(S_E=\langle x\rangle\)
is a line localizing to \(x_0\), and \(S_A\) has basis \(x,v_1,v_2\)
with \(v_i\) lifting \(y_i\). Choose the lifts uniformly as there.

Use the common four-torsion. Choose an \(E\) level-four local lift of
\(x\) everywhere, at the two primes using exactly the prescribed
classes modulo four. At other places any local Kummer lift suffices.
Compare with an \(A\) level-four Kummer lift of \(x\). Pair their
difference, pulled back to binary cohomology, with \(v_i\) and sum
the local invariants in binary units. More explicitly, let \(r_v\)
be the reference lift for \(E\), \(a_v\) the lift for \(A\), and
\(\iota\) the map on cohomology induced by inclusion of the common
two-torsion into the common four-torsion. Write
\[
  \iota(\delta_v)=r_v-a_v,\qquad
  d_i=\sum_v\langle \delta_v,\operatorname{loc}_v v_i\rangle_v
  \quad\text{in }\mathbb F_2 .
\]
The connecting ambiguity from invariant binary torsion is in both
local conditions by the four-congruence. Variation of the \(A\) lift
is killed by the \(A\) condition and away from the pair the two binary
conditions agree. These facts give well-defined sums.

Here the two arguments need not both be common classes. The
[difference formula (5)](HECKE_KUMMER_LOCALIZATION.md#the-difference-on-the-intersection)
still computes these **local** sums with arguments \(x,v_i\). Indeed
at a moving prime the coboundaries of fourth roots of the same
two-torsion point differ by the unramified class with value
\(Z(\sigma_s)n_{x,s}\), tested against \(n_{v_i,s}\). At the fixed
places away from the pair use the ordinary bilinear difference on
the common condition. At the pair the two inputs and reference
lifts are fixed, so the extra term is constant. In particular
the sums are fixed within a labelled initial grid class.

Conditional on the chosen image and strict dimension, \((d_1,d_2)\)
is asymptotically uniform. Here are the details of the extension of
the signed count. Prescribe an adapted full basis of \(L\) in (4)
of the localized law, followed by \(t\) strict vectors and then any
fixed number of extra zeros, with \(t=0,1\) respectively in the two
cases above. Use the first strict vector as \(x\) when needed. For
each nonzero character with coefficients \(a_1,a_2\), the variable
part at every identity position with \(Z=1\) is
\[
                 e(n_x,a_1 n_{v_1}+a_2 n_{v_2}).
\]
These are independent coordinate blocks before slicing, each with
nonzero polar rank. There are linearly many such positions by the
Frobenius cube at 19 in that proof. Fixed-place terms have bounded
polar rank and the affine slice has fixed codimension. The subset
estimate in (4) and the quadratic sum bound give signed mean zero
in the limit. The [signed inversion](HECKE_KUMMER_LOCALIZATION.md#the-difference-on-the-intersection)
with this \(t\) applies verbatim, since the partial frames are uniform,
the absolute masses have the same bound and strict dimensions have
one parity. This proves the assertion, including the case \(x_0=0\).

On these same classes the first \(A\) form is uniform even with the two
sums fixed. Indeed the [initial-class translation test](HECKE_KUMMER_LOCALIZATION.md#the-two-forms-given-their-difference)
applies to the full relaxed basis, the exceptional mass is still
negligible, and the restrictions of the wedges span all alternating
forms on \(S_A\). The \(E\) form is zero on its line. This uses the
within-class estimate before averaging, since an unconditional
marginal law would not give the assertion.

Select \(d_1=d_2=1\) and the \(A\) form with entries \(1,1,0\)
on \(xv_1,xv_2,v_1v_2\). Its radical is \(\langle v_1+v_2\rangle\).
The positive limiting probability in labels also gives a positive-density
event on twists. In fact changing a lift by \(x\) changes neither
sum (the comparison tested against \(x\) gives the difference of two
diagonal entries), and the condition on the form can equivalently
require both entries against \(x\) to be one and the radical to have
the specified localization. When strict dimension is one, either
choice of the last entry works, as it only adds \(x\) to
the radical generator. Thus inside the chosen image and strict
dimension the basis-independent sufficient event has limiting
probability \(1/32\) for \(x_0\ne0\) and \(1/16\) otherwise.
Apply the [radical argument](HECKE_KUMMER_LOCALIZATION.md#from-radicals-to-points)
to get both rational lines.

Finally insert the **global** four-Kummer class of the first generator
as the lift of \(x\) in [Morgan–Smith, Definition 3.2 and the proof of Proposition 3.5](sources/morgan-smith-cassels-tate-2103.08530v3.pdf).
Its differential is zero, so the correction cochain can be zero.
The resulting comparison sums are precisely the two \(A\) form entries.
Replacing a reference first lift by this actual lift at one prime
adds the local pairing of the half-difference with \(y_i\).
By (1) of the localization proof this is exactly the discrepancy
in \(\epsilon_i\), and zero at the other test. Indeed the
half-difference modulo two is that discrepancy times the class
of \(G\) or \(G'\), up to a two-torsion class killed by the test.
Hence the actual bit is
\[
      \epsilon_i+d_i+b'_A(x,v_i)=\epsilon_i+1+1=\epsilon_i.
\]
This proof only prescribes the stated family of
classes. It does not prescribe arbitrary four-Kummer data on both curves.

## Four individual second generators

The approximation argument needs a supply of points with more precise
reductions than the modulo-four assertion gives.
The [point table](hecke-slice-profiles/data/kummer_disks_431.txt)
gives sixteen \(d\)'s with first points. In twelve rows it also gives
a second point on V at both places. For the other four we certify
the binary classes of a second generator. The table shows the three
upper entries \(12,13,23\) of the first Cassels–Tate form in the
supplied basis, its radical vector and the character of \(U\) at 61.

| \(d\) | form | radical | \(\chi_{61}(U)\) |
|---:|:---:|:---:|---:|
| −34330774 | 100 | 001 | + |
| −2071126849 | 011 | 110 | − |
| −5419173565 | 101 | 101 | − |
| −191147385982 | 010 | 010 | + |

For reproducibility here is the descent and pairing calculation. We
use [Fisher, Lemma 2.1, §2, Theorem 3.1 and Remark 3.3](https://www.dpmms.cam.ac.uk/~taf1000/papers/bq-ctp.pdf)
over \(\mathbb Q\). Use \(A_d\) in monic coordinates \((du,d^2w)\).
Normalize the six [quartics per row](hecke-slice-profiles/data/kummer_four_431.txt)
by dividing by four when necessary to give
\(I=c_4(A)d^2,\ J=2c_6(A)d^3\). Thus the Jacobian
\(Y^2=X^3-27IX-27J\) has \(X=36d(u+5/12)\). The discriminant
is nonzero. For \(\phi^3-3I\phi+J=0\) the class of a quartic
\(g=[a,b,c,e,f]\) is represented by
\(Z_g=(4a\phi+3b^2-8ac)/3\) modulo squares in the cubic field.
The checker verifies solubility of all six at infinity and primes
dividing \(210\operatorname{disc}(g)\) by exhibiting a nonzero
square value locally. Elsewhere good reduction and the Hasse bound
give a point. Coefficient denominators here involve only two.

Use [PARI's ell2cover](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)
for the full binary basis, of size three. The underlying root field
is the cubic of discriminant \(-431\) by (9) of the Brauer calculation.
The checker also certifies the class and unit data for this cubic
field with PARI. It relies on the PARI descent implementation. The seven
nonempty products of the first three stored classes match the seven
nonempty products for this basis bijectively by square tests.
In particular no particular choice of the PARI basis is required.
For clarity about localization, the returned covering maps have
\(X=3h_g/(4g)\) by direct check in the function field, with \(h_g\)
Fisher's Hessian. Thus \(X+3\phi\) has squareclass \(Z_g\) at
a local point by \(Z_g(4\phi g+h_g)/3=H_g^2\) and local
squareness of \(g\). This identifies the cubic invariant with
the local descent triple, including after changing basis.

The last three quartics represent sums \(21,31,32\), checked by
finding \(m^2=Z_i Z_j Z_{ij}\). For each pair extract the
\(\phi^2\) coefficient of \(mH_i/Z_i\) and take its primitive
part \(\gamma_i\). Rational rescaling has no effect by the product
formula. Multiply the Hilbert symbols of the leading coefficient of
\(g_j\) with \(\gamma_i\) evaluated at local points of \(g_i\).
Include also every prime of that leading coefficient. The omitted
primes give one by Fisher's Remark 3.3. All local evaluations used
have nonzero arguments. This gives the displayed matrices.

As above a single radical line gives corank one and, by the converse,
rank one with that rational binary class. Evaluate its product of
\(Z\)'s at both roots \(\phi=-12d(\beta+5/12)\) above the close pair.
The valuations are odd at both primes. This is precisely V by the
local description in [the zero regions](HECKE_KUMMER_ZERO.md#opening-the-pencil),
and at 61 the character of the unit part is \(\chi_{61}(dU)\).
The displayed character removes the nonsquare \(d\). There is no
choice here of the relative signs of the second generator at the
two primes. We allow both in the coverage test.

## Both places on V

Call a V reduction regular if the first point does not reduce to
two-torsion, including the origin among the excluded points. Work
first with \(16\nmid i,\ 269\nmid h\), both indices even.
The coordinates on full disks are \(P,U\) as on the nonzero
diagonal. Use its [three moves](HECKE_KUMMER_DIAGONAL.md#moving-between-disks),
first multiplication \(M_b\), ratio cubic multiplication \(N_b\)
for \(b=1+3a\), and matched translation. The formulas and disk
bijections there use only regular input and output and unit linear
parts at the residue characteristics. In particular the cubic
multiplies \(U\) on reduction by the ratio of output and input
ordinates, and translation adds \((16,8)\) to the two long indices
modulo \(32,16\).

### The starting disks

For each row take the span of the given first points modulo
\((32,2,16,2)\), transporting ordinates by a local square root
of \(d/D\). For explicit second points take the signs given by
\(\gamma\). For the four other rows require coverage separately
for either relative sign, allowing a different combination of the
first points. Overall negation leaves the span unchanged. A change
of a coefficient by 32 supplies any 269-part since at least one
first point has nonzero projection there. Identify pairs of indices by
\[
    (i,h)\longmapsto (b i+16e,b h+8e)\pmod{(32,16)},
           \qquad b\text{ odd},\quad e=0,1,
\]
keeping the short indices and \(\chi_{61}(U)\). The finite check
finds all 112 labels (56 orbits times two characters). These
identifications are realized by \(M_b\) and translation, taking
\(b\) prime to both characteristics and 269. Translation preserves
the character at 61 because its ordinate ratio is
\(-F'(\alpha_*)/(x-\alpha_*)^2\) on reduction and both \(-1\)
and \(F'(\alpha_*)\) are squares there.

We explain why these inputs give full disks even with an unknown
second point. At each prime some listed first point generates the
first formal group after multiplication by a divisor of the local
exponent, by the [primitive-step test](HECKE_KUMMER_DIAGONAL.md#finite-certificate).
Taking multiples of the common exponent and using CRT gives the two
full first disks with the second point fixed.

On the ratio cubic take \(b\equiv1\bmod 3\cdot32\cdot269\)
and \(b\equiv2\) at both characteristics. This fixes the reductions.
With the second point fixed, vary the first abscissa in its disk.
The derivatives of the output first abscissa and output \(U\)
on reduction, in the input abscissa, are respectively
\[
                         b,\qquad U(b-1)F'(x)/(2F(x)).
\]
Indeed in the smooth \(t=ps\) family the special fibre map is
multiplication by \(b\) in the \(P\) coordinate independently of
\(s\), and \(U\) changes by the ordinate ratio. These are derivatives
of the reduced morphism, using the invariant differential at the
fixed reduction. They are units by the finite check. Each projection
therefore ranges over its disk. Avoid at most one first lift digit
per factor where the formal multiple is not primitive, using \(n,n'\)
and \(4(p-1)\) respectively. These multipliers take the points into
the first formal groups, and are prime to both characteristics.
For the second disk use the [formal-coset calculation](HECKE_KUMMER_LOCALIZATION.md#the-disks-reached-at-the-switching-prime).
Independent elliptic multiples returning on reduction now fill all
four disks. This step uses no distribution of formal logarithms.

### All units

First restore the same first reductions after \(N_b\) by an inverse
\(M_{b'}\) on the finite groups. With \(b=1\bmod32\) and varying
\(b\bmod269\) through units the 8689 ordinate ratios generate the
entire multiplicative group for each even index modulo 16 and each
short bit. Thus any changes there can be corrected last. At 61
varying the odd multiplier generates the squares for
\(\gcd(i,32)=2,4\). It generates only a sign for gcd eight.

For this last case use the [graph involution](HECKE_KUMMER_TRACE.md#a-pencil-through-the-two-gluing)
with \(X=x-c,\ q=(u+r)/634,\ f=F(c),\ g=3c,\ H_0=3c^2-139,\ J=X^2+gX+H_0\).
On regular V disks
\[
           X'\equiv H_0/X,\qquad U'\equiv K(X)/U,\qquad
            K(X)=634^2(f/p^2)F(x)/X^2 \pmod p.
\]
Indeed \(W=(q+J)/(Xq-f),\ X'=qW-X-g,\ q'=fW\).
Taking the lift preserving \(z/(Xq-f)\) gives \(y'/y\equiv X'/X\),
so the first reduction is the negative of translation by the
starred root. These formulas are integral in the scaled coordinates
with unit denominators, and involutivity gives disk bijections.

At 61 multiplication of the second point by \(a=5,9,17\) takes
\(U\) to \(48^{(a-1)/4}U^a\) on reduction by the finite test.
An integer \(a=1\bmod4\) preserves the chosen orientation at both
places since \(4Q\) is smooth. Indeed points with opposite orientations
cannot differ by a smooth point. Their difference is the sum of
two points of the same orientation, whose secant slope reduces to
\(\gamma\) or \(-\gamma\), giving the node. For coincident residues
this follows by differentiating the lifted ordinate as a function
of \(u\) on that disk. The scalar 17 permutes the disks at both
places since it is prime to \(4(p-1)p\).

For gcd eight the abscissae are \(41,0\), fixed by \(X\mapsto H_0/X\),
with \(K=3,25\). First apply the inverse second scalar on reductions (use a positive
integer inverse of 17 modulo the common finite exponent, prime
to both characteristics), then the graph, scalar 17 and the graph. The first
reductions return at both primes and \(U\) at 61 is multiplied by
\(K^{-16}48^{-8}\), of order 15 in either case. The sign comes from
\(N_b,M_{b'}\) with \(b=-1\bmod32\). This supplies all squares.
Together with the two starting characters this finishes regular
61 reductions with \(269\nmid h\).

### The origin at 61

The row \(-10381\) alone supplies **either** \(i=0,16\), \(j=0\),
against every even \(h\) and either \(l\), with full starting
disks by both explicit primitive-step tests. Here \(U_{61}=11\).
Still keep \(269\nmid h\). For \(i=0\) take the first formal
parameter of valuation exactly one. Thus \(t=w/y=p^4s\) at 61
with \(s\) a unit. Put \(V=(u+r)/p^2,\ X_1=p^{4/3}x\) over the
totally ramified cubic extension. The ratio cubic is
\[
 p^2 V^3+kV^2+c_1V+c_0
        =s^2(X_1^3-139p^{8/3}X_1-634p^4),
 \quad k=5/4-3r,\ c_1=H'(-r)/p^2,\ c_0=H(-r)/p^4 .
\]
It has smooth reduction by the separable quadratic in
[model 1](HECKE_KUMMER_ZERO.md#opening-the-pencil). Our point
reduces to the infinity flex. In the chart \(V=1\) projectively
write \(\xi=X_1/V,\ \zeta=1/V\). Their valuations are \(1/3,1\).
The section at \(\xi=0\) near the flex has \(3R-L\) zero modulo
\(p^2\), since after dropping the terms divisible by \(p^2\) it
is a flex even over the coefficient ring. More explicitly the
line \(\zeta=0\) cuts out \(\xi^3=0\) there. Thus for
\(D_a(R)=R+a[3R-L]\) the leading \(\xi\) is multiplied by
\(1+3a\), by the formal law. For a unit multiplier the leading
\(\zeta\) is multiplied by its cube, by \(k\zeta\sim s^2\xi^3\).
Hence \(U\) changes by any inverse cube. The resulting abscissa
has valuation \(-2\) and the second point remains on V.

These are full disk moves. For fixed \(s\) the formal difference
has valuation that of the difference of the \(\xi\)'s. The inverse
on a chosen residue disk for a unit linear part exists by the formal
law, also on the smaller ball fixing the leading \(\xi\). The inverse
inherits rationality over \(\mathbb Q_p\) by uniqueness, since
\(\xi=p^{1/3}(p^3x/(u+r))\) and the leading condition is invariant.
Equivalently the coordinates \(s,\xi/p^{1/3}\) are integral disk
coordinates over the ground field. If \(v\) is a first odd formal
parameter divided by \(p\), their leading monomials in \(v,U\)
are constant units times \(Uv^3,v^{-2}/U\), with exponent
determinant \(-1\). Their unit Jacobian gives the same conclusion.

The three choices of second scalar \(1,5,9\) before this move give
all cube classes since \(48\cdot11^4\) is a noncube. At 8689 they
preserve V and orientation and carry a full disk onto a full disk.
Take \(a\) divisible by \(4304\cdot8689^m\) to return there while
prescribing \(1+3a\bmod61\). Conversely the 8689 ratio adjustments
above can return at 61 by taking the cubic indices divisible by
growing powers of 61, since \(3R-L\) is formal there. Take the
first scalars tending to one there too. This sets both units.
Finally odd first scalars returning at 8689 fill the whole origin
disk by the primitive formal step.

## Leaving V at one place

We detail the coordination. All inclusions below are in the closure
of rational chart points. Apply a fixed rational map to approximants
on its regular open before taking limits of integer indices. At
torsion pairs and infinity approach on the smooth cubic with its
ratio specified. One can shrink to dense chart opens before taking
preimages on local lifts. On a fixed smooth fibre the nonconstant
multipliers have finite preimages of excluded points. In each
application a full disk can be used via dense opens and continuity.

First treat these two orders of operation.

* **Active 8689.** Keep at 61 all regular V targets with even
  index. We have those paired with every 8689 V reduction, since
  \(M_{269}\) supplies the missing 269-part zero from nonzero
  preimages and permutes the allowed 61 set. At 8689 take the
  root \(927\) and \(t\equiv8\).
* **Active 61.** Keep all V targets at 8689 with even \(h\) and
  \(269\nmid h\). Use the \(-10381\) start at \(i=16,j=0\).
  Take \(t\equiv5\) at 61. To set the 8689 unit independently,
  the ratio operations with \(b=1\bmod32\) can return here by
  taking their indices divisible by \(59\cdot61^m\), using the
  good cubic of order 59. This preserves the starting disks
  with the indicated ratio by limits.

In each case, for every lift of \(t\) take \(u=-r+pU\) in the
starting disk and solve for \(x\) at the simple root. In the
second case \(U\equiv11\), in the first we can let the residue
vary. On reduction the input is respectively
\((927,3826),(51,32)\). The class \(3R-L\) generates the entire
group of order \(8539,59\) respectively. Use \(D_a\) to reach
the ordinary point \((6463,8563)\) or \((0,19)\) respectively
at index one on reduction, with both cubic derivatives and
both ordinates units. Choose \(1+3a\) a unit at the active
prime. For the return at the other prime use \(32\cdot61^m\) or
\(4304\cdot8689^m\), coprime to the active order and characteristic.

For precision one must account for the lost first digit when
\(U\) is fixed modulo \(p\). We give the detail at 61. The initial
second scalar 5 replaces 11 by a **different** residue and preserves
the star disk. At 8689 one can again set the unit by the same
return argument. A third residue comes from scalar 9. Indeed
the three cube classes differ. When 8689 is active all residues were
available already. Thus for each fixed \(t\) there are at least
three possible first digits in \(u\) at the input, giving distinct
digits in the output fibre by étaleness. On the ordinary output
both projections are étale along the fibre, so at most two of
these digits in total fail the two primitive-step tests. The
orders used are those of the unit groups in the zero proof,
prime to the active characteristic. Independent return multiples
fill the two elliptic disks. They can return identically at the
passive place by CRT on the formal digits, since none of the
passive exponents contains the active prime. Equivalently first
vary the passive target by preimages for unit scalars. This gives
a whole cubic disk over the chosen ratio disk. Its \(3R-L\) is
still a generator since \(1+3a\equiv4\) modulo the active order. Hence one
more \(D_a\) with unit derivative reaches every residue disk of
this row.

We now have all root pairs at that place as limits with arbitrary
nonzero ratio by the [root initialization](HECKE_KUMMER_ZERO.md#supplying-the-inputs).
Indeed in a neighborhood of a pair of finite roots the independent
odd scalar closures contain products of neighborhoods of the two
roots. This gives the other odd-order rows of that proof, including
the two model 1 rows at 8689 and both \(s=11\) rows at 61.
For model 0 at 61 use the finite pair \((13,11)\) in the \(s=11\)
row. Its order is 77 and the tangent output \((32,17)\) has
derivatives \((40,54)\). The 8689 orders \(8539,8527,8677\) are coprime to \(32\cdot61\),
and \(59,77\) to \(4304\cdot8689\). The tangent and formal
arguments of the zero proof therefore apply with returns. The
result at active 8689 now includes **all** its square and nonsquare
unit targets off V and the three ramified types finite–finite,
\(O,O\), \(O,\mathrm{simple}\), by the [residue and formal coverage](HECKE_KUMMER_ZERO.md#from-cubic-disks-to-elliptic-targets).
The scalars used there are units on the passive 61 groups, so
preimages at 61 are allowed. At active 61 the two \(s=11\) rows
give the same three ramified types by minimal odd parameters.
We provide the additional argument needed at 61 below.

### Full unit coverage at active 61

The passive set here can be either the indicated 8689 V set or
any minimal ramified type finite–\(O\) or \(O\)–close there.
For the latter start with [square 61 against every ramified target](HECKE_KUMMER_ZERO.md).
Use the \(s=11\) infinity initialization at 61. At the passive
minimal types \(3R-L\) is formal by the flex argument in
[the reverse construction](HECKE_KUMMER_ZERO.md#coordinating-the-two-places).
In particular all finite root initializations just used are valid.
In both cases the square 61 locus is available. For passive V one
can use the two \(s=11\) rows with odd scalars. On the second
square group the cyclic order is 62, and on the first it is 30,
coprime to 269. Thus the scalars can be units on the corresponding
passive groups. In detail the first passive exponent is 4304,
the second divides \(4\cdot8688\). The only common prime on
corresponding sides is two. All such scalar statements use
preimages of the whole passive set.

For either model \(i=0,1\) in (1) of the zero proof, the full
input disk at each pair of finite roots is available for **every**
unit \(s\). From \(s=11\) change the first factor by an odd
scalar scaling its first parameter by the required unit on
reduction. Its local inverse on the translated formal disk gives
the entire required input, with the ratio read from the two
ordinates. This uses only the first simple root and works also at
the reduced double root in model 0. Use the same argument on
ramified lifts, or pass by density from the chart, choosing the
scalar prime to the passive exponents.

From each such root disk apply even indices \(a\) in \(D_a\)
with \(61\nmid1+3a\). On the passive V set this operation is
surjective if \(269\nmid1+3a\) and the multiplier is a unit at
8689. Indeed the smooth rescaled reduction acts by this multiplier
on the first point and the ordinate ratio on the second unit,
and every disk map is invertible. These extra choices are free
by CRT since the active orders are at most 77. On the passive
ramified set take returns by powers of 8689. Smoothness of
the active models for all units was checked in the zero proof.

For ordinary points of the nonsquare twist, meaning reduction outside two-torsion
on the first factor and unit scaled ordinates, record
\[
               (\gcd(i_E,32),j_E,\gcd(i_A,12)).
\]
Here the first two entries use a cyclic generator and independent
two-torsion, and the second cyclic index is on the smooth group
of order 60, after translating by a close root in model 1.
There are 48 types in each model. Each type from a full disk
gives every ordinary disk of that type. Odd first scalars act
transitively on the indicated first type. On the second side take
scalars prime to six, freely choosing their residues modulo 5.
For the 5-component one needs a **nonzero** source if the target
component is nonzero. The check below uses sources with this
property. These scalars can be units at 8689 and on its respective
finite groups. Signs can be prescribed separately.

The finite test starts with all even-index moves just described
on the finite root pairs. In model 0 it obtains all 48 types.
In model 1 complete the test with another even-index move from
the ordinary pair \((36,3)\) at \(s=5\). For each \(s\) the
calculation on one sign of \(s\) suffices since the reduced
equation involves its square. A full input disk gives the full
output disk by the unit linear part for each fixed \(s\).
The ordinary disks in turn give all second reductions for these
first points. For a missing second torsion reduction choose a
preimage with nonzero 5-part and apply the second scalar 5.

For a finite first root use [the two formal models](HECKE_KUMMER_ZERO.md#completing-the-two-root-disks-at-61)
with \(v(t)=-1,1\). In the former, from one of the two root
inputs all integral \(u\) are reached by fibre indices. Restricting
to even indices costs nothing in the pro-61 calculation. Use this
for **each** smooth unit ordinate on the second side and fill
the first disk by odd scalars. In the latter model the even indices
already give the complete root disk on the cubic, thus every
ordinary close second point against that first disk. Again the
second scalar 5 covers the excluded second torsion reductions.
In the formal operations choose the indices returning at 8689,
since the only active requirements are powers of 61 and parity.

### The remaining origin disks off V at 61

Use the graph involution. At 8689 it permutes the passive V set.
On the two minimal ramified types its images are either another
such type or on V with first point reducing to \(O\), as checked
below. When using the latter V target we may first extend coverage
with finite first reduction at 61 to all even \(h\) by the final
first multiplier 269. It permutes all 61 groups and their formal
disks. We will also use this extension for the smooth-origin case
after proving that case with \(269\nmid h\).

Suppose the first reduction at 61 is \(O\) on the nonsquare unit
twist, so \(v(X)=-2n<0\). The graph has
\[
      X'=\frac{q^2+H_0q+f(X+g)}{Xq-f},\qquad
      q'=f(q+J)/(Xq-f).
\]
For a smooth second point with unit ordinate, \(q\) is a unit.
Thus \(v(X')\ge2,\ v(q')=2-2n\). This is a finite first root
on a unit twist off V or a ramified finite–simple pair. In the
ramified case \(q'\) must be a unit since a pole has even order
here. This proves the smooth case, again allowing second scalar
5 for the other smooth reductions, including \(O\).

For an ordinary close second point \(v(q)\ge2\). The denominator
has valuation at least \(2-2n\), so \(q'\) has a pole of order
at least \(2n\). If its order is even the image is in a unit case
already handled. If odd, the numerator of \(X'\) has valuation
\(2-2n\), and \(X'\) too has a pole of odd order, giving the
ramified \(O,O\) type. The second scalar 5 finishes the close case.
This use of the involution with a passive ramified target can be
ordered by proving each case first with passive V and then with
passive ramification. Together with the zero regions this covers
all pairs off V. For a passive ramified target of either difficult
type it suffices to do this at minimal parameters, then use odd
scalars returning at 61.

## Ramification against V

Here are the graph calculations used above. Write \(b_i=\alpha_i-c\),
\(q_i=f/b_i\), with \(b_*\) of valuation two. At a minimal
finite–\(O\) on a nonstarred root, \(v(X-b_i)=1,\ v(q)=-1\).
Then \(W-1/X=F(x)/(X(Xq-f))\) has valuation two. Thus
\(v(X')=-1,\ v(q'-q_i)=3\), a minimal \(O\)–close pair.
Conversely when \(v(X)=-1,\ v(q-q_i)=3\) the denominator
has valuation one, \(v(q')=-1\), and \(v(X'-b_i)=1\).
Indeed the numerator after subtracting \(b_i\) factors as
\((q-q_i)(q+q_i+H_0-b_iX)\). These conclusions use the
[translated parameter tests](HECKE_KUMMER_ZERO.md#valuation-one-and-ramified-targets).
For the starred minimal finite–\(O\), \(v(X)=1,\ v(q)=-1\)
give \(v(X')=-2,\ v(q')=1\). Conversely V with \(v(X)=-2n<0\)
gives \(v(X')=1,\ v(q')=1-2n\), a ramified starred finite–\(O\).
We need no control on which of the two ramified classes occurs in
these conversions, since both classes are allowed throughout.

Keep a regular V target at the passive place, requiring a nonzero
269-part when it is 8689. We have already supplied all targets at
the active place except the two difficult ramified types and any
V targets involving torsion reductions still to be addressed.
For precision about the latter, all 8689 reductions on V against
regular 61 were supplied by \(M_{269}\). At 61 all finite first
roots on V against the indicated 8689 set follow from the full
model 0 row of order 59, exactly as in the
[valuation-one construction](HECKE_KUMMER_ZERO.md#valuation-one-and-ramified-targets).
The origin was treated separately above.

Thus the starred finite–\(O\) follows by the graph. For a nonstarred
finite–\(O\) use the [four rows of the gluing cubic](HECKE_KUMMER_TRACE.md#moving-the-originclose-demand)
**before** graph conjugation. At the active prime take the minimal
point \(R\) of the desired class there. With the notation of (3)
of that proof, \(N_iR\) has \(X_1,q_1\) nonzero and \(F(c+X_1)\)
a unit, so is an available unit input off V. We use the return
congruences (6) there, applying the unconjugated map \(N_j\)
to go from \(N_iR\) back to \(R\).
The \(O\)–close case will then follow from the graph involution.
We check the new passive return carefully.

In the notation of [the discriminant calculation](HECKE_KUMMER_TRACE.md#return-at-the-other-prime),
use \(k=F(x)H(u)/(634^3(Xq-f)^2)\) and write
\[
 B_0=k^2+(18f-2gH_0)k+\operatorname{disc}(F),\quad
 I_0=B_0^2-48fk^3,\quad \Delta=f^2 k^6(B_0^2-64fk^3).
\]
On a regular V disk \(k\equiv H_0J/X\), a unit, and
\(B_0\equiv H_0^2(X-H_0/X)^2\). If \(X^2\ne H_0\) on reduction
the \(j\)-valuation is \(-4\), giving exactly the bound (5) there.
Equality would mean translation by the star negates \(P\), hence
\(2P\) is the star on reduction. At 8689 this is excluded by the
269-part.

At 61 equality occurs at abscissae 41 and 0. Now \(k\bmod61^2\)
depends only on the abscissa residue and \(\bar U\). Indeed
\(H_0J/X\) is stationary in \(X\) there, and after writing
\(q=pU/634\) the remaining terms have a factor \(p\) and unit
denominators. The check of \((B_0^2-64fk^3)/p^2\bmod p\) gives
zero only for \(\bar U=\pm8,\pm5\) respectively. The scalar 17 on
the second factor maps each exceptional pair disjointly from itself.
For such targets use its inverse on the passive group first and
apply 17 at the end. On active ramified lifts this preserves the
minimal types and acts bijectively.

Consequently in this case \(v(\Delta)=6,\ v(I_0)\ge2\).
The projected binary quartic has invariants \(I_0,J_0\) satisfying
\(4I_0^3-J_0^2=6912\Delta\), so \(v(J_0)\ge3\).
Its Jacobian \(y^2=x^3-27I_0x-27J_0\) acquires good reduction
by scaling with \(\sqrt{61}\). The residue group has order at
most 77. In (6) of the trace proof take the passive return modulus
\(\operatorname{lcm}(1,\ldots,77)\) times growing powers of 61.
The active order is \(8688=16\cdot3\cdot181\), and the index 48
is divisible by 12, the common factor after dividing the active
congruence by four. Thus the same CRT proof works. This establishes
the minimal pair with arbitrary allowed passive target. Independent
odd scalars tending to one on the passive groups now fill the
ramified translates, since the passive exponents are prime to the
active characteristic.

This gives both difficult ramified types against regular V. At
passive 8689 remove the restriction on the 269-part by \(M_{269}\)
using preimages at 61. At passive 61 with a finite first root use
the square start against either minimal ramified type and the
\(s=11\) row as above. With first reduction \(O\) on V the graph
takes the 61 target to ramification. At 8689 a minimal difficult
type then gives either ramification or V. The first combination is
the [ramified-pair theorem](HECKE_KUMMER_TRACE.md), and the second
was just proved with ramification at 61. This covers the last
products. As before one can go from minimal parameters to arbitrary
ones by scalars returning at the other prime.

## Conclusion and checks

We have obtained the entire zero diagonal on the chart. The
[real and infinitude argument](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)
applies inside every finite product open. In particular one shrinks
off all torsion abscissae, arranges a nontorsion cubic class at an
auxiliary good place, changes the real sign if necessary and uses the
genus-seven covers to obtain infinitely many twists. Chart density
and local constancy give the assertion on the resolution. Neither
rank one on these final twists nor approximation at arbitrary
additional places is asserted.

From the repository root run

    gp -qf -s 256M research/arithmetic/hecke-slice-profiles/replay/kummer_four_431.gp
    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_disks_431.py

Require no errors and both final pass messages. The
[GP checker](hecke-slice-profiles/replay/kummer_four_431.gp) uses
the four fixed rows, exact arithmetic and finite-precision local
tests with nonzero leading digits. It also checks the three
second multipliers on all 60 units by lifting one abscissa per
disk. The formal-coset argument above justifies that reduction.
The [Python checker](hecke-slice-profiles/replay/check_kummer_disks_431.py)
reads the point table as whitespace-separated rational numbers.
After \(d\) it takes the second point except in the four named
rows, then the first points in pairs. It reuses the diagonal and
zero checkers' group laws. The coverage test intersects the two
possible sets of orbit labels **before** union over twists. The
affine test follows each finite orbit until return, allowing
only indices with an even representative and a linear part
prime to 61. To retain freedom at five it uses only source
indices prime to five in the smooth cyclic group.

The direct example on twist \(-13231\) is checked in the same loop.
The local replays used PARI/GP 2.15.4 and Python 3.12.3 with
assertions. The four matrices, both close-root valuations at
each prime, four characters, 180 scalar tests, 112 labels, two
torsion starts, unit tests, exits and 96 affine types passed.
In separate negative tests, replacing the first matrix by zero,
flipping the first character, changing the expected starting unit
or changing the first exit ordinate gave rejection. The
prescribed-generator distribution, disk implications and
coordination are written arguments. The imported converse, the
PARI basis calculation and the proof here have no new independent
review or formal verification. The open question is density in
the full Brauer–Manin set, including simultaneous control away
from these three places.
