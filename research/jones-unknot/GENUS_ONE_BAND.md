# A wrapping-two satellite obstruction for the one-crossing knots

Write \(\rho(K)=\dim_{\mathbb F_2}\widetilde{\mathrm{Kh}}(K)\).
Let \(J\subset S^3\) be a nontrivial knot and \(P\) a knot pattern
in the solid torus of **wrapping number two**, the minimum geometric
intersection number with a meridional disk. Let \(w\) be its algebraic
winding number. Then
\[
 \begin{split}
 \rho(P(J))&\ge 4\rho(J)^2-3 \qquad\text{if }w=0,\\
 \rho(P(J))&\ge 2\rho(J)^2-1 \qquad\text{if }|w|=2.
 \end{split}                                                     \tag{1}
\]
In particular a wrapping-two satellite with trivial Alexander
polynomial has reduced rank at least **33**. This rules out every
such satellite description of either one-crossing knot at Watson
ranks sixteen and twenty, including the genus-one knot admitting
a single unoriented band to the unknot.

The [cable argument of Zibrowius, Theorem 6.1 and proof of
Proposition 1.15](https://arxiv.org/pdf/2212.08501#page=27)
gives the companion contribution for an integer braid on two strands.
For a general pattern one must also account for the possibility that
every curve of the pattern has the same slope as the companion
specials. The number of special curves on each side controls that
case.

## The companion double

Cut the pattern along a meridional disk realizing the wrapping
number. The result is a tangle \(X\) of two arcs in a ball.
Restoring the satellite amounts to gluing in the double tangle
\(T_J\) of two parallel copies of the long knot \(J\), routing both
strands through the companion. Choose the zero framing for \(T_J\)
and include any framing adjustment in \(X\). Use coordinates where
the double of the unknot is the straight tangle of slope zero and
the side caps have slope \(\infty\).

By the cited Theorem 6.1 the reduced Khovanov tangle invariant of
\(T_J\) has a single rational \(r_1(k)\), with \(k\) even, and
vertical specials \(s_{2n_i}(\infty)\), \(1\le i\le b\).
Let \(A=\sum_i 2n_i\) and \(d=\rho(J)\). We need both inequalities
\[
                     A\ge 2d^2-2,\qquad 2b\ge d^2-1 .             \tag{2}
\]
Add an even number of twists to translate the rational slope to zero.
Twists about the meridional pair preserve the vertical specials
and their lengths by [Kotelskiy–Watson–Zibrowius (KWZ),
Lemma 3.2 and Corollary 3.7](https://arxiv.org/pdf/2602.23442#page=14).
The straight closure now has two components each of knot type \(J\).
Its reduced rank is \(A+2\), by the rational and special pairings
in the proof of Zibrowius's Proposition 1.15. The same proof gives
the Batson–Seed lower bound \(2d^2\), proving the first inequality.

For the other inequality use the
[split limit, equation (3)](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction).
The two open strands go straight across in their endpoint pairing,
as required for the reverse-saddle deformation. The straight
generator space of the minimal ordinary Bar–Natan complex has
homology of dimension \(d^2\) under the scalar part of that
deformation. Its dimension before taking this homology is
\(1+2b\). Indeed the reduced cone doubles its generators, and the
[endpoint count](GEOMETRIC_SPLITTING.md#reading-the-obstruction-from-reduced-curves)
is two straight generators for \(r_1(0)\) and four for each
vertical special. This proves (2). Both the split limit and this
count use the connectivity and the stated curve shapes. They
require no cancellation of the graded Euler polynomial here.

## A nonvertical curve on the pattern side

Take \(T_J\) on the source side of the
[gluing formula, KWZ, Propositions 2.36–2.37 and Theorem 2.38](https://arxiv.org/pdf/2602.23442#page=12).
Mirroring preserves the vertical slope and the special lengths.
Pairing the two reduced complexes gives **twice** the reduced
link rank. After division by two the rational component of the double
contributes the rank of the knot obtained by replacing the double
with an even integer braid, hence at least one. Indeed that braid
has the same endpoint pairing and every knot has nonzero Jones
polynomial at 1.

Suppose a curve of \(X\) has primitive finite slope \(p/q\),
\(q>0\), and length \(\ell\). By the
[nonvertical pairing calculation](WRAPPING_TWO.md#pairing-with-the-exterior),
pairing it with the special of length \(2n_i\) gives at least
\(4n_i\ell q\) before division by two. This part of the calculation
holds for any individual curve in a reduced tangle complex.
It uses diagonal support at different slopes and the Euler
calculation on the two special rows. Thus
\[
                        \rho(P(J))\ge 1+A\ell q.                   \tag{3}
\]

If \(w=0\) the endpoints of \(X\) are paired vertically. Indeed
the two passages of the pattern through the disk have opposite
orientations, so successive cuts leave arcs returning to the same
face. For this connectivity \(\ell q\ge2\). Specials have even
length, and an odd-length rational must have \(q\) even by
[KWZ, Definition 3.21 and Theorem 3.22](https://arxiv.org/pdf/2602.23442#page=19).
If \(|w|=2\), the arcs go across the ball and give the crossed
pairing, since closing them by the straight double gives a knot.
There must then be a nonvertical curve by the same theorem and
[KWZ, Lemma 6.4](https://arxiv.org/pdf/2602.23442#page=35), since
\(X\) has no closed component. In that case just use \(\ell q\ge1\).
This gives (1) whenever there is a nonvertical curve.

## All curves vertical on the pattern side

Now \(w=0\). There is at least one special on the pattern side.
Otherwise [Kotelskiy–Lidman–Moore–Watson–Zibrowius, Theorem 3.1
and the following change of slope](https://link.springer.com/article/10.1007/s00208-023-02697-5)
imply that \(X\) is vertically split. That splitting disk would be
a meridional disk missing the pattern. Indeed its boundary separates
the two faces of the cut meridional disk in the standard vertical
class, so can be isotoped into the intervening annulus as its core.
After the faces are identified the disk is still properly embedded,
contradicting wrapping number two.

In fact there are **at least two specials**. Rotate to make the
common slope zero. The rotated tangle has straight connectivity.
Take a minimal ordinary complex \(Y\) and its reduced cone \(K(Y)\).
The reduced cone is minimal and its generator positions agree with
those of the minimal curve complexes by the
[minimality argument](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential).
By [KWZ, Definition 3.12](https://arxiv.org/pdf/2602.23442#page=17)
every rational of slope zero uses only straight vertices, including
rationals of length greater than one. A single special of length
\(2n\) would therefore give all the cap vertices in the cone.
In homological grading their dimension polynomial is, up to shift,
\[
                         (1+h)(1+h^{2n+1}),
\]
from the two ends of the two rows. The cone contributes the
factor \(1+h\) up to shift, so the ordinary cap space would
have two generators separated by \(2n+1\ge3\).

This contradicts the cap equation
\(C'H+HC'=1\) from the
[reverse-saddle deformation, equation (2)](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction).
Here \(C'\) is the scalar part on caps and \(H\) the coefficient of
the single cap loop \(D_\circ\). Minimality gives \(C'_0=0\).
The order-one part of the equation therefore gives
\[
                         C'_1 H_0+H_0 C'_1=1 .
\]
But \(H_0\) raises homological degree by one and must vanish on the
two stated positions. This excludes a single special.

By the [parallel-special calculation, equation (6)](ZERO_WATSON_EULER.md#exact-growth-under-concatenation),
a pair of lengths \(2m,2n_i\) contributes \(8\min(m,n_i)\)
before division by two. Each of the at least two pattern specials
therefore contributes at least \(4b\) to reduced rank. Including the
rational contribution of the companion gives
\[
                  \rho(P(J))\ge1+8b\ge4d^2-3 ,
\]
completing (1).

## Consequences for trivial Alexander polynomial

A nontrivial companion has \(d\ge3\), since the reduced rank is
odd by the value of the Jones polynomial at 1, and rank one
forces the unknot by the [Floer comparison and genus detection](WATSON_ENDPOINTS.md#a-floer-bound-at-every-watson-rank).
Thus the zero-winding bound is at least 33.

If \(|w|=2\) and \(\Delta_{P(J)}=1\), the
[satellite formula, as stated in equation (4) of
Barge and Sánchez-Gabites](https://arxiv.org/pdf/1806.11151#page=11)
gives \(\Delta_{P(J)}(t)=\Delta_{P(U)}(t)\Delta_J(t^w)\) up to
units, where \(U\) is the unknot. Thus \(\Delta_J=1\).
The [trivial Alexander bound](LOW_RANK_FLOER.md#trivial-alexander-polynomial)
and the same Floer comparison give \(d\ge11\), so (1) gives at
least 241 in this case.

At Watson ranks \(R=16,20\), the [two one-crossing knots](FLOER_NEIGHBORS.md#orientation-and-knot-gradings)
have genera one and two, Alexander polynomial 1 and
[reduced ranks \(R+1\)](BAND_FLOER.md#the-two-neighboring-knots).
These ranks are 17 and 21 respectively for the two values of \(R\).
Hence neither knot has a wrapping-two satellite description.

## Ordinary unknotting number and tunnel number

In fact **any genus-one knot \(K\) of determinant one with
\(\rho(K)<33\) has both ordinary unknotting number and tunnel
number at least two**. Thus the genus-one neighbor above needs
at least two crossing changes despite admitting one unoriented
band to the unknot.

Recall that a two-bridge link \(S(p,q)\) has determinant \(|p|\),
and \(|p|=1\) gives the unknot. Indeed the bridge balls lift to
solid tori whose meridians have distance \(|p|\) by the rational
slope description. This computes the order of the first homology
of the cover, with determinant zero at \(p=0\). At distance one,
twists extending over the first trivial tangle carry the second
meridian to the standard complementary one. The two complementary
crossingless pairings give the unknot.

If a crossing change unknots \(K\), the genus-one classification
of Scharlemann–Thompson, as given in
[Coward–Lackenby, Corollary 2.2 and Figure 2](https://ems.press/content/serial-article-files/43258?nt=1#page=2),
makes it a doubled knot. With unknotted companion this is a twist
knot, hence two-bridge by its two twist boxes. Otherwise the
displayed pattern has a meridional disk meeting the two parallel
strands with opposite orientations. The wrapping number cannot
be zero, since then the pattern lies in a ball and gives the same
knot with unknotted companion. Thus the wrapping number is two
by parity, contradicting (1).

If \(K\) has tunnel number one, [Scharlemann, Corollary 8.2](https://arxiv.org/pdf/math/0106017#page=72)
forces it to be a satellite since it is not two-bridge.
By [Goda–Teragaito, *Tunnel Number One Genus One Non-Simple
Knots*, construction on p. 99 and theorem on p. 100](https://doi.org/10.3836/tjm/1270041615)
the companion can be taken to be a nontrivial torus knot, with
pattern one component of the two-bridge link \(S(8m,4m+1)\)
in the exterior of the other, for some \(m\ne0\).

To check wrapping in either order, use
\[
             \frac{8m}{4m+1}=2+\frac{1}{-2m+1/(-2)} .
\]
In the [four-plat convention of Liu, Figure 3.6(a) and Case I](https://arxiv.org/pdf/1409.0075#page=13)
this is the plat of \(\sigma_2^2\sigma_1^{2m}\sigma_2^{-2}\)
up to mirror. The right pair of strands bounds a disk meeting
the left component twice. In the braid region sweep the interval
joining the right pair down the diagram, extending it over the
two closing arcs. During either outside full twist the two middle
points revolve once about their midpoint. The left component
passes through the interval exactly once, when its moving point
is to the right of the other moving point on their common diameter.
The two full twists have opposite signs, so the intersections
cancel algebraically. The middle box misses the interval.
For the other component replace \(\sigma_1^{2m}\) by
\(\sigma_3^{2m}\) in the spherical braid region. A full twist
on either pair induces the same Dehn twist on the four-punctured
sphere, about the circle separating the two pairs. Thus the two
plat links agree with the components labelled. The left disk now
works in exactly the same way. Wrapping zero would split this
link, impossible since its determinant is \(|8m|>0\). The pattern
therefore has wrapping two and winding zero, unchanged by the
solid-torus homeomorphism of the construction. Again (1) excludes it.

These restrictions leave other wrapping numbers and nonsatellite
knots open. They are internal written arguments without independent
review.
