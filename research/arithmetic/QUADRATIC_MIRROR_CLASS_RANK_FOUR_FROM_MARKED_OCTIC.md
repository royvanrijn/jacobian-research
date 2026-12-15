# Four virtual cubic classes after a cubic change of parameter

On the first genus-three gluing in
[HG1–HG3](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md),
two different primes obstruct two of the three marked
norm directions. A second gluing admits a local parameter
slice on which all three are virtual units and cubes at
\(3\). Its octic also has a fourth norm identity. A cubic
change of parameter makes the valuations of this fourth
direction divisible by three at moving primes. The four
directions then give class \(3\)-rank at least three in
the real field and at least four in its imaginary mirror.
Together MO3–MO4 give at least forty associated complex
cubic fields of the same fundamental discriminant,
three specified positive-rank elliptic twists with
conductors \(28D^2,252D^2,126D^2\), and
\(\gg X^{1/12}/(\log X)^2\) distinct real discriminants
at most \(X\). The real bound is three; a bound of four
on both sides remains open.

Already on the original parameter line, MO2 gives
\(\gg X^{1/4}/(\log X)^2\) imaginary quadratic fields of
absolute discriminant at most \(X\) and class \(3\)-rank at
least three. Corollary MO2a below isolates this consequence
and its comparison with Kulkarni–Levin's Theorem 1.5.
Its proof and historical priority still require specialist review.

The [joint radical argument](LEVIN_YAN_WILJANEN_FIXED_DENOMINATOR_FIFTH_CLASS.md#the-two-marked-octic-counts)
removes both logarithms in MO2a and MO4, including the
[conductor and tower counts](LEVIN_YAN_WILJANEN_FIXED_DENOMINATOR_FIFTH_CLASS.md#other-discriminant-and-tower-counts).
The arguments here retain the Stewart–Top estimates.

The subsequent [torsion calculation](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md)
exhausts the rational cubic directions on this cover.
The [scale classification](MARKED_OCTIC_BETA_CUBIC_SCALE_CLASSIFICATION.md)
leaves two inequivalent covers when the fourth marking
is also a local cube above three. Both have exactly
four rational cubic directions. The remaining
rank-four question is arithmetic: separate the four
marked classes from the unit line, or construct a
fifth virtual class by another method.

## A second marked octic

**Theorem MO1.** Put
\[
 F(t)=49t^8+750t^6-2403t^4+27000t^2+63504.
 \tag{1}
\]
The curve \(C:R^2=F(t)\) has genus three and its Jacobian
is isogenous over \(\mathbb Q\) to the product of
\[
 E_i:\quad Y^2=X^3+(h_i X+h_i+1)^2,\qquad
 (h_1,h_2,h_3)=(-16/11,24/11,3/22).
 \tag{2}
\]
The pulled-back cubic norm functions
\(\alpha_i=Y_i+h_iX_i+1+h_i\) are geometrically
independent. Each of the three fixed elliptic twists
by \(F(t)\) has generic rank one.

Use
\[
 x=(t+6/t)/2,\quad y=(6/t-t)/6,\quad
 w=\frac{108R}{121(6t)^2}.
\]
Then \(x^2-9y^2=6\), and
\[
 w^2=\frac{5778x^4+103518y^4-116883}{14641}.
\]
The three genus-one quotients under the sign involutions
in \(x,y\) have the same shape as in HG1, with data
\(v_i^2=a_i z_i^4+b_i z_i^2+c_i\) given by
\[
 \begin{array}{c|r|r|r|r|r}
 i & z_i & v_i & a_i & b_i & c_i\\ \hline
 1 & y & -11w/54 & 196/121 & 214/121 & 125/484\\
 2 & x & 11w/6 & 196/121 & -426/121 & -7875/484\\
 3 & x/y & 11w/(9y^2) &125/484&1443/242&-7875/484.
 \end{array}
\]
The quartic-to-elliptic maps are exactly (5) of HG1,
with \(X_i=U_i-1,\ Y_i=V_i\). The identities can also be
checked directly in (1). All three maps have degree
eight and lie in the three nontrivial sign eigenspaces.
The joint morphism on Jacobians is an isogeny.
The pullback addition map has degree \(2^9\), and
[HG5](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md#exact-transfer-of-three-primary-descent)
gives the exact \(3^n\)-Selmer and \(3^n\)-Sha transfer
for every quadratic twist.
The curves have traces \((-4,2,-4)\) at \(13\) and
\((6,6,0)\) at \(23\), giving pairwise rational
nonisogeny. This proves the generic ranks and independence
of the divided divisors as in HG1.
The octic is squarefree modulo \(13\).
It is positive on the real line, since \(x^2\ge6\)
and \(5778\cdot36>116883\).

## Three virtual classes on the original parameter line

**Theorem MO2.** There are
\(\gg X^{1/4}/(\log X)^2\) distinct real quadratic
fields \(K\) of discriminant \(D\le X\) from (1) such that
\[
 \operatorname{rk}_3\operatorname{Cl}(K)\ge2,\qquad
 \operatorname{rk}_3\operatorname{Cl}(\mathbb Q(\sqrt{-3D}))\ge3.
\]
The three \(D\)-twists of (2) have positive rank and
conductors \(44D^2,396D^2,198D^2\), respectively. The
bounds hold on one fixed open parameter slice in the
local conditions described below.

Take \(t\) in sufficiently small neighborhoods of the
following centers. The first row of data gives the
local squareclass of \(F(t)\), expressed by the valuation
parity and normalized unit where needed.
\[
 \begin{array}{c|r|l}
 p&t_p&\text{squareclass condition}\\ \hline
 2&-1/2&\text{split}\\
 3&-2/3&\text{split}\\
 5&-1/2&\text{odd valuation}\\
 7&-1&\text{odd valuation}\\
 11&-1&\text{split}.
 \end{array}
\]
Write \(L_i=h_iX_i+h_i+1\) and \(S_i=Y_i^2\).
In a split completion, the valuations of both conjugates
of \(\alpha_i\) are \(0\bmod3\) if the smaller of the
two is \(0\bmod3\), by the cube norm. When the valuations
of \(Y_i,L_i\) differ, this smaller value is the minimum
of those valuations. If the valuations agree, it is
their common value for odd primes, and this common
value plus one at \(2\). These claims follow by
subtracting the two conjugate expressions, or at
\(2\) by reducing the two unit factors modulo four.

At the \(2\)-adic center the pairs
\((v_2(Y_i),v_2(L_i))\) are
\((-6,1),(-6,-1),(1,0)\).
At the \(11\)-adic center they are \((-3,-3)\) for
each row. These give virtuality at both split primes.
At \(5,7\) the field has one prime above the rational
prime, where the cube norm forces the valuation to be
divisible by three. At \(3\) multiply the three
evaluations by \(3^6,3^3,1\), respectively.
The resulting pairs \((S_i,L_i)\) after scaling
by the square and first power of these factors are
\((1,0),(1,0),(7,4)\bmod9\).
The normalized sums are cubes on at least one branch
of \(\mathbb Q_3\), and on the other by the cube norm.
Indeed the units congruent to \(\pm1\bmod9\) are cubes,
and in the last pair the choice \(Y_i\equiv4\bmod9\)
gives sum \(8\). Off these five fixed primes the constants
of the linear forms are units and the pole or unit
argument of BT2 applies.

For independence impose \(t\equiv10\bmod13,\ t\equiv
3\bmod19,\ t\equiv2\bmod31\). At the respective split
branches \(w=2,1,14\), the residue triples are
\((10,4,7),(13,15,2),(10,12,5)\).
With cube roots of unity \(3,7,5\) in the residue fields,
their cubic character rows are
\((1,2,2),(2,2,1),(1,2,1)\), of rank three.
The local constraints are open and simultaneously
attainable by weak approximation.

In a real quadratic field the unit contribution to
the space of virtual units modulo cubes has dimension
one. The three independent virtual classes therefore
give real ideal class rank at least two. Adjoin
\(\zeta_3\) to \(K\), and use the descent of
[MT2](QUADRATIC_MIRROR_RANK_TWO_FROM_MARKED_MESTRE_TWISTS.md#the-common-local-conditions-and-the-mirror-classes)
on all three classes. The argument works with these
signs as well. The cube norms make the simultaneous
conjugation fixing the imaginary mirror act trivially
on the Kummer group. Virtual valuations give
unramifiedness away from \(3\), and the local cubes at
\(3\) give complete splitting there. Thus the imaginary
mirror has an elementary abelian unramified cubic
extension of degree \(27\), split over \(3\).

The base conductors are \(1540,13860,6930\).
All three cubic factors after removing \(X\) from
the \(3\)-division polynomials are irreducible.
As in HG2, the Kummer evaluations of the three twist
points give positive rank on all three curves. The
local twists at \(2,3,11\) are trivial and at \(5,7\)
each ramified twist gives conductor exponent two.
The same exponent holds at the other odd primes
dividing the radicand, where the base curves have good
reduction. Since \(2\) splits, the squarefree radicand
equals \(D\) and the stated law follows.
Finally apply
[Stewart–Top, Theorem 2](sources/stewart-top-ranks-of-twists.pdf)
to the squarefree binary octic in fixed numerator and
denominator congruences inside the stated neighborhoods.
The fields give distinct imaginary mirrors of
discriminant \(-3D\).

## The imaginary quadratic count and its dependencies

**Corollary MO2a (imaginary class rank three).** As \(X\to\infty\),
\[
 \#\{M\text{ imaginary quadratic}:\ |\operatorname{Disc}M|\le X,
                 \ \operatorname{rk}_3\operatorname{Cl}(M)\ge3\}
       \gg \frac{X^{1/4}}{(\log X)^2}.
\]
The implicit constant is fixed by the single local slice of MO2.

Proof. On this slice \(2\) and \(3\) split in the real field.
Thus its positive fundamental discriminant \(D\) is squarefree,
\(D\equiv1\pmod4\), and \(3\nmid D\). The mirror
\(M_D=\mathbb Q(\sqrt{-3D})\) has fundamental discriminant
\(-3D\). Applying MO2 with the bound \(D\le X/3\) gives
\[
 \#\{M_D:\ |\operatorname{Disc}M_D|\le X\}
 \gg \frac{(X/3)^{1/4}}{(\log(X/3))^2}
 \gg \frac{X^{1/4}}{(\log X)^2}.
\]
Distinct \(D\)'s give distinct \(-3D\)'s and therefore distinct
imaginary quadratic fields. Each mirror has the unramified
\((\mathbb Z/3)^3\) extension constructed in MO2.
The loss of one unit direction occurs only in the map from
real virtual classes to the real ideal class group. Mirror descent
uses all three independent classes in \(K^\times/K^{\times3}\),
including any real unit direction, before taking that quotient.

The dependencies needed for this consequence can be reviewed in
four parts. The elliptic twist ranks and conductor formulas of MO2
are additional conclusions; they are not needed for this count.

| Required part | Proof and exact input | Review obligation |
|---|---|---|
| Three independent specialized classes | MO1 and MO2: degree-eight maps, norm identities and the rank-three cubic-character matrix at \(13,19,31\); [exact checker](verify_marked_octic_mirror_class_rank_four.py) | Check specialization on one common nonempty local slice, including poles and zeros. |
| Virtuality and local cubes | MO2 at \(2,3,5,7,11\), with the off-support pole/unit argument in [BT2](QUADRATIC_MIRROR_RANK_TWO_FROM_BIELLIPTIC_TWISTS.md#local-conditions-mirror-classes-and-elliptic-conductors) | Verify every finite valuation and both completions at \(3\); finitely many centers supply certificates for the written open-neighborhood argument. |
| Three mirror class directions | [MT2 mirror descent](QUADRATIC_MIRROR_RANK_TWO_FROM_MARKED_MESTRE_TWISTS.md#the-common-local-conditions-and-the-mirror-classes), applied to all three independent classes as in MO2, and unramified class field theory | Check independence after the degree-two cyclotomic base change, the conjugation action and descent of unramifiedness. No real unit quotient enters this step. |
| Discriminant count | [Stewart–Top, Theorem 2, printed p. 954](sources/stewart-top-ranks-of-twists.pdf), with \(k=2\), degree \(8\), and fixed numerator/denominator congruences; the injective mirror map above | The homogeneous octic is squarefree by MO1, hence has no square factor and is not a power of a linear form. Clear the fixed local denominators and check the common congruence class. The theorem counts distinct squarefree parts, not parameter values. |

For the same counting function,
[Kulkarni–Levin, Theorem 1.5](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf)
(arXiv:2111.15582v1, p. 3; proof on p. 8) gives
\(\gg X^{1/5}/(\log X)^2\). Corollary MO2a improves that
explicit bound by a factor of \(X^{1/20}\) in the displayed
lower-bound functions. The comparison is with that theorem;
a broader literature comparison and specialist review of the
complete construction remain open before any current-record claim.
The exact checker supports the displayed algebra and local data;
it does not prove the field count or replace that proof review.

## The fourth norm identity and a cubic change of parameter

**Theorem MO3.** On a fixed local parameter slice of
\[
 t=3u^3/7,\qquad u\in\mathbb Q^\times,
 \tag{3}
\]
the real field \(K=\mathbb Q(\sqrt{F(t)})\) has four
independent virtual classes modulo cubes, all local
cubes at \(3\). Its real class \(3\)-rank is at least
three and the class \(3\)-rank of its imaginary mirror
is at least four. The latter has at least forty complex
cubic fields of fundamental discriminant \(-3D\) and
an unramified \((\mathbb Z/3)^4\) extension split at \(3\).
The prime classes above \(19,31,37,43\) are independent
modulo cubes in the imaginary mirror class group.
The three \(D\)-twists in (2) all have positive rank, with
conductors \(28D^2,252D^2,126D^2\), respectively.

Use the additional identity
\[
 P=7t^4+\frac{375}{7}t^2+252,\qquad
 F(t)=P^2-11\left(\frac{198}{7}t^2\right)^2,\qquad
 \beta=\frac{7(P+R)}{18t^2}.
 \tag{4}
\]
Then \(\operatorname N(\beta)=11^3\).
At a prime \(p\nmid2\cdot3\cdot5\cdot7\cdot11\) where
\(t\) is a unit, both conjugates of \(\beta\) are units.
If \(t\) has nonzero valuation there, the completion
splits: \(F/P^2\) is a square unit congruent to one
modulo \(p\). One branch has \(P+R\) of valuation
\(v_p(P)\), which equals \(0\) for \(v_p(t)>0\)
and \(4v_p(t)\) for \(v_p(t)<0\).
Thus the two valuations of \(\beta\) are
\(\pm2v_p(t)\). Condition (3) makes both multiples of
three, even though the primes moving with the parameter
are unrestricted. As before, the \(\alpha_i\) are
virtual at all these primes.

For the five fixed primes take the following centers
in the \(t\)-coordinate:
\[
 \begin{array}{c|r|l}
 p&t_p&\text{squareclass condition}\\ \hline
 2&3/56&\text{split}\\
 3&1/63&\text{split}\\
 5&-1/2&\text{odd valuation}\\
 7&3/2401&\text{split}\\
 11&19&\text{odd valuation}.
 \end{array}
\]
They lie in the image of (3) over the respective local
fields. For \(2,3,7\) the \(u\)-centers are \(1/2,1/3,1/7\).
For \(5,11\) the desired \(u^3\) is a unit, and cubing
is bijective on those local unit groups. At \(5,11\)
the cube norms take care of all four virtual-unit
conditions. At \(2\), the three \((v_2(Y_i),v_2(L_i))\)
pairs are \((-12,-4),(-12,-5),(1,0)\);
the corresponding pair for \(\beta\), separating
its multiple of \(R\) and its rational term in (4),
is \((-7,-7)\).
Thus the smaller branch valuations are
\(-12,-12,0,-6\), all multiples of three.
At \(7\) those four pairs are
\((-9,-6),(-9,-6),(1,0),(-6,-6)\), with minima
\(-9,-9,0,-6\).

At \(3\), multiply \(\alpha_1,\alpha_2,\alpha_3,\beta\)
by \(3^9,3^6,1,3^6\), respectively, all rational cubes.
The normalized pairs consisting of the squared irrational
term and the rational term are
\[
 (1,0),\quad(1,0),\quad(7,4),\quad(7,5)\pmod9 .
\]
The first two give unit cubes on both branches.
For the last two select the root \(4\) of \(7\bmod9\):
the sums are \(8,0\bmod9\), respectively. For the fourth
use the other root, \(-4\), to obtain \(1\bmod9\).
In each case one cube evaluation and the cube norm
give both local cubes. These calculations hold in
sufficiently small neighborhoods, since the valuations
and the finite unit residues are locally constant.

The following four residue rows enforce independence.
Each value \(w\) selects a split branch of the octic
in the displayed reduction. The last column records
the exponents after taking \((q-1)/3\) powers with
respect to \(\zeta\).
\[
 \begin{array}{c|r|r|r|r|c|c}
 q&u&t&w&\zeta&(\alpha_1,\alpha_2,\alpha_3,\beta)&
 \text{exponents}\\ \hline
 19&4&3&1&7 &(13,15,2,4)&(2,2,1,2)\\
 31&3&16&14&5 &(14,22,11,21)&(2,1,1,1)\\
 37&3&1&3&10 &(9,4,7,35)&(2,1,1,2)\\
 43&21&13&13&6 &(3,26,39,35)&(2,1,0,0).
 \end{array}
\]
The matrix is invertible modulo three.
All the congruences are conditions on \(u\) and can
be imposed together. The unit kernel consumes at
most one real direction, giving the real class bound.
The mirror descent now gives degree \(81\) and its
\((81-1)/2=40\) distinct fundamental cubic fields.
At the four indicated primes the splitting field
\(K(\zeta_3)\) is completely split and the four rows
are the Frobenius evaluations in the unramified
mirror extension. Thus the corresponding four prime
classes span the degree-\(81\) quotient.

The rank proof of MO2 applies to the three original
directions. The fixed bad primes now split at \(2,3,7\)
and ramify at \(5,11\). At the latter two primes the
ramified twists of the multiplicative base reduction
have exponent two. This gives the stated three
conductors.

**Corollary MO4.** The fields in MO3 have at least
\(\gg X^{1/12}/(\log X)^2\) distinct real discriminants
at most \(X\), and distinct imaginary mirrors of
absolute discriminant at most \(3X\).
The corresponding conductor triples have at least
\(\gg Z^{1/24}/(\log Z)^2\) values with largest conductor
at most \(Z\).

Indeed the degree-\(24\) polynomial \(F(3u^3/7)\) is
squarefree since \(F\) is squarefree and \(F(0)\ne0\).
Clear the fixed denominator by a square and apply
Stewart–Top, Theorem 2, on numerator and denominator
congruences for \(u\). The
[exact checker](verify_marked_octic_mirror_class_rank_four.py)
replays the maps, the new norm identity, both sets of
local residue data, and the binary form hypotheses.

## Infinite mirror towers split above three and five

**Corollary MO4a (two completely split ramified primes).** Every
imaginary mirror \(M=\mathbb Q(\sqrt{-3D})\) on the MO3 slice admits
an infinite everywhere unramified pro-\(3\) extension \(L/M\), Galois
over \(\mathbb Q\), in which the primes above \(3\) and \(5\) split
completely. Its full abelianization is \(\operatorname{Cl}(M)_{(3)}\).
There are
\[
 \gg X^{1/12}/(\log X)^2
\]
distinct such imaginary quadratic fields with absolute fundamental
discriminant at most \(X\).

Proof. On the MO3 slice, \(3\) splits in the real field, so
\(3\nmid D\), while \(5\) ramifies. The imaginary mirror has
fundamental discriminant \(-3D\), and both \(3\) and \(5\) ramify
in it. Each therefore has one prime \(\mathfrak l_p\) in \(M\), with
\(\mathfrak l_p^2=(p)\). Its ideal class has order dividing two and
maps to zero in \(\operatorname{Cl}(M)_{(3)}\). The two Frobenius
elements in the maximal unramified pro-\(3\) group consequently lie
in the closed commutator subgroup. By
[MP6](MIXED_THREE_POWER_CLASS_GROUPS_FROM_TWO_PRIME_FIBRES.md#infinite-towers-with-prescribed-moving-prime-decomposition),
each can be killed by one relator of Zassenhaus depth at least two,
while preserving the whole abelianization.

MO3 gives \(d=\operatorname{rk}_3\operatorname{Cl}(M)\ge4\).
For the quotient by these two Frobenius elements the polynomial is
bounded above by \(1-dt+2t^2+dt^3\). At \(t=2/5\),
\[
       1-\frac{2d}{5}+\frac8{25}+\frac{8d}{125}
         =\frac{165-42d}{125}\le-\frac3{125}<0.
\]
Thus the quotient is infinite, and killing Frobenius gives complete
splitting in this entire extension, including at the prime over
\(3\). Both marked primes are fixed by quadratic conjugation, so
the extension is Galois over \(\mathbb Q\). Finally MO4 with
\(D\le X/3\) gives the displayed count, since distinct positive
fundamental \(D\)'s give distinct imaginary discriminants \(-3D\).

This applies to the original MO3 slice, where \(5\) ramifies; it
does not assert the same cut for the different slices on which
\(5\) splits. The proof combines the existing marked rank-four
family with the classical tower-cut mechanism. It makes no
historical novelty claim and has not received independent review.
The exact octic checker verifies the finite family inputs, not
infinitude of this quotient.

## Rigidity of the two boundary fibers

**Theorem MO5.** On \(C\) let \(P_0^\pm\) and \(P_\infty^\pm\)
be the two points over \(0,\infty\), labeled by the signs
of \(R\) at zero and of \(R/t^4\) at infinity. Set
\[
 \delta_0=P_0^- -P_0^+,\qquad
 \delta_\infty=P_\infty^- -P_\infty^+,\qquad
 B_0=\delta_0+\delta_\infty .
\]
Then \([B_0]\) has exact order two, and the subgroup of
principal divisors in \(\mathbb Z\delta_0+\mathbb Z\delta_\infty\)
is generated by \(2B_0=\operatorname{div}(\beta)\).
For an odd prime \(\ell\) and any \(c\in\mathbb Q^\times\),
let \(C_{\ell,c}\) be the smooth model of
\(R^2=F(c u^\ell)\). The corresponding four boundary
points give a class \([B_{\ell,c}]\) of order exactly
\(2\ell\). The corresponding subgroup of principal
divisors on \(C_{\ell,c}\) is generated by
\(2\ell B_{\ell,c}\).
In particular the divided divisor of \(\beta\) after
pullback gives a rational class of exact order \(\ell\).

The polynomial in (4) shows
\(R(0)=\pm252\) and \(R/t^4=\pm7\) at the two infinities.
The rational function \(\beta\) has a pole of order two
on the two plus branches and no other poles.
Its quadratic norm is constant, so the matching
minus branches are its two zeros of order two.
Thus its divided divisor \(B_0\) has order at most two.
If \(B_0\) were principal, the poles
\(P_0^++P_\infty^+\) would give a degree-two map to
\(\mathbb P^1\). The unique hyperelliptic degree-two
pencil has invariant fibers under the hyperelliptic
involution. These two points do not form such a fiber.

The image of \(P_0^+\) on \(E_3\) in the map of MO1 is
\((75/121,1750/1331)\), and \(P_0^-\) maps to its
negative. The point has infinite order. Its order if
torsion would divide six, from the reductions of \(E_3\)
at \(13,23\), whose group orders are \(18,24\); in fact its
sixfold multiple is nonzero. Thus \([\delta_0]\) is
nontorsion. As \([B_0]\) has order two, any principal
combination \(m\delta_0+n\delta_\infty\) must have
\(m=n\) and \(n\) even. This proves the first subgroup
statement even over the algebraic closure.

The map \(C_{\ell,c}\to C\) is totally ramified over the
four boundary points, so the pullback of \(\beta\) has
divisor \(2\ell B_{\ell,c}\). Pushforward sends
\(B_{\ell,c}\) to \(B_0\) and similarly on both
differences, so the order of \([B_{\ell,c}]\) is even
and any principal combination upstairs has equal
coefficients. It remains to rule out order two.
Over the algebraic closure the function-field
extension is obtained by adjoining \(t^{1/\ell}\).
If \(\beta\) became an \(\ell\)-th power there, its original
class modulo \(\ell\)-th powers would belong to the line
of \(t\), by cyclic Kummer theory. The valuations of \(t\)
at \(P_0^+,P_0^-\) are both one, while those of \(\beta\)
are \(-2,2\). These are unequal modulo any odd prime
\(\ell\). Thus \(2B_{\ell,c}\) cannot be principal,
giving order \(2\ell\) and the asserted subgroup.
This proves that the two indicated boundary fibers
supply a single additional norm direction by this
mechanism. The arithmetic specialization in MO3
uses the \(\ell=3\) instance and also needs its finite
prime conditions.

## The genus-eleven cover and its Prym

**Proposition MO6.** Let \(C':R^2=F(3u^3/7)\) and
\(\pi:C'\to C\) be the degree-three map of MO3.
Then \(g(C')=11\), the norm kernel
\[
 P=\ker(\pi_*:\operatorname{Jac}(C')\to\operatorname{Jac}(C))
\]
is connected of dimension eight, and the rational order-three
class \(T=[2B_{3,3/7}]\) from MO5 lies in \(P\).
The addition map
\[
 \operatorname{Jac}(C)\times P\longrightarrow
 \operatorname{Jac}(C'),\qquad (a,p)\longmapsto\pi^*a+p
\]
is an isogeny with kernel isomorphic to
\(\operatorname{Jac}(C)[3]\), of order \(3^6\).
In particular, it does not give a prime-to-three
Selmer transfer.

The polynomial of degree \(24\) defining \(C'\) is squarefree,
as in MO4, so its hyperelliptic genus is eleven.
The map \(\pi\) is totally ramified at the four points
over \(t=0,\infty\), with ramification index three.
Riemann–Hurwitz also gives
\(2g(C')-2=3(2\cdot3-2)+4(3-1)=20\).

The identity \(\pi_*\pi^*=[3]\) makes \(\pi_*\)
surjective. To check connectedness of its kernel,
it suffices by duality to check that \(\pi^*\) is
injective. Work over the algebraic closure.
Any nonzero line bundle in \(\ker\pi^*\) would have
exact order three. Its associated connected étale
cyclic cover of \(C\) would become trivial on \(C'\),
so \(\pi\) would factor through that cover. Both
covers have degree three, contradicting the ramification
of \(\pi\). Thus \(\pi^*\) is injective, the norm kernel
is connected, and its dimension is \(11-3=8\).
The boundary points are individually rational and
pushforward gives
\(\pi_*B_{3,3/7}=B_0\). By MO5,
\(\pi_*T=[2B_0]=0\), proving \(T\in P\).

The intersection of \(\pi^*\operatorname{Jac}(C)\)
with \(P\) is exactly
\(\pi^*\operatorname{Jac}(C)[3]\), by injectivity and
push-pull. The two subvarieties therefore span the
eleven-dimensional Jacobian, and the kernel of addition
is
\(\{(a,-\pi^*a):a\in\operatorname{Jac}(C)[3]\}\).
This proves the degree assertion.

The inherited directions already lie in \(P[3]\), so
membership in the Prym never establishes new independence.
The more precise
[CK2–CK3 calculation](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md#exact-rational-torsion-on-the-marked-cover)
now shows that \(P_c(\mathbb Q)[3]\) has rank exactly
four for every nonzero rational scaling \(c\), and that
these are all the rational \(3\)-torsion classes of the
full Jacobian for every \(c\in\mathbb Q^\times\).
Consequently another rational norm function whose divisor
is divisible by three on any of these covers cannot supply a fifth
independent direction. CK2 uses smaller quotient
Jacobians and exact finite-group witnesses, beyond a
bound from the genus-eleven characteristic polynomial
alone. The associated checker has been replayed internally;
this is not independent or external review.

The restriction is stronger for a fixed rational function
on this cover: [CK5](MARKED_CUBIC_BASE_CHANGE_RATIONAL_THREE_TORSION.md#virtuality-on-a-positive-proportion-of-parameters)
allows an additional independent virtual class at only
\(o(H^2)\) rational parameters of height at most \(H\).
For any fixed finite list of functions,
[VB4](QUADRATIC_VIRTUALITY_BINARY_FORM_POWER_OBSTRUCTIONS.md#applications-to-the-existing-field-counts)
improves the exceptional parameter count to
\(O(H^{3/2}\log H)\). At the construction height
\(H=O(X^{1/24})\) of MO4, this accounts for at most
\(O(X^{1/16}\log X)\) exceptional fields. These bounds
concern the specified witnesses, not all representations
of fields of discriminant at most \(X\).

Changing the cubic scale also cannot add a generic
direction. [BS2–BS4](MARKED_OCTIC_BETA_CUBIC_SCALE_CLASSIFICATION.md#the-allowable-cube-classes-and-the-cover-isomorphisms)
classify twelve virtual scales, of which precisely
\(49,147,14,42\) allow the fourth marking to be a local
cube above three. Their reciprocal pairs give two
inequivalent covers. CK2 gives rational \(3\)-rank exactly
four for the full Jacobian at every nonzero rational
scale, including all twelve virtual scales. BS4 gives split slices
with the same class-rank lower bounds and field-count
exponent as MO3–MO4, and twist conductors
\(1540D^2,13860D^2,6930D^2\). These slices are distinct
from MO3 by their splitting at \(5,11\); no disjointness
between the two inequivalent covers' field sets is asserted.

A fifth arithmetic virtual class would therefore need
a construction on a thinner parameter set, field-dependent
input, or a different cover. Combining the markings of
the two inequivalent covers in common quadratic fields
is a possible route, but neither the necessary infinitude
of common fields nor extra independence is proved.
The unit-line route in MO7 is the priority for the existing
marked family: a fifth direction from any fixed finite
list cannot improve its established field-count scale.
Independently,
MO5 already excludes another direction from repeating
its two-boundary-fibre construction.

## The real unit line is the remaining arithmetic loss

**Proposition MO7.** For a real field \(K\) in MO3, put
\[
 V_3(K)=\{a\in K^\times:v_{\mathfrak p}(a)\equiv0\bmod3
                  \text{ for every finite }\mathfrak p\}/K^{\times3},
 \qquad U=\mathcal O_K^\times/\mathcal O_K^{\times3}.
\]
Let \(W\subset V_3(K)\) be the four-dimensional marked
space of MO3. Its image in \(\operatorname{Cl}(K)[3]\)
has dimension \(4-\dim(W\cap U)\).
Thus \(W\cap U=0\) gives real class \(3\)-rank at least
four. A sufficient condition is that a fundamental
unit of \(K\) is not a cube in at least one completion
above \(3\). Alternatively, a fifth virtual class
independent of \(W\) gives the same real class bound.

Indeed the virtual-unit exact sequence is
\[
 0\longrightarrow U\longrightarrow V_3(K)
 \xrightarrow{\ [a]\mapsto[\mathfrak a],\ (a)=\mathfrak a^3\ }
 \operatorname{Cl}(K)[3]\longrightarrow0.
\]
It is surjective by the definition of ideal class
three-torsion, and its kernel consists exactly of
unit classes. Dirichlet's theorem gives \(\dim U=1\);
the sign contributes nothing modulo cubes.
All four marked classes are cubes in both completions
above \(3\). If a fundamental unit is not a local cube
in one completion, localization is injective on the
one-dimensional \(U\), whereas it vanishes on \(W\).
Hence \(W\cap U=0\). Five independent virtual classes
lose at most one dimension in the same exact sequence.

The concrete remaining target is unit-line separation,
with the sufficient local condition directing attention
to fundamental units and their three-adic regulators.
The local cube conditions on the markings do not
establish that condition on the fundamental unit.
The exact sequence proves these sufficient implications,
not the fundamental-unit condition or the fifth class
on any infinite subfamily. Establishing either route
uniformly on an admissible local slice would preserve
the count in MO4; isolated specializations or an
unspecified infinite set do not establish that count.
The imaginary mirror bound in MO3 remains at least four.

## Three fully cubicized fibres cannot come from a rational parameter

**Proposition MO8.** In characteristic zero there is no
nonconstant morphism \(f:\mathbb P^1\to\mathbb P^1\)
whose ramification indices are all divisible by three
above each of three distinct target points.

If \(n=\deg f\), each such fibre has at most \(n/3\)
geometric points, since the ramification indices sum
to \(n\). Its contribution to ramification is therefore
\(\sum(e_x-1)=n-\#f^{-1}(y)\ge2n/3\).
The three disjoint fibres contribute at least \(2n\),
whereas Riemann–Hurwitz gives total ramification \(2n-2\).
This is impossible.

Thus a third fully cubicized fibre needs a different
divisor construction or a parameter curve of positive
genus. The proposition excludes this particular
rational-parameter method; it supplies no obstruction
to all possible fifth virtual classes.
