# A twice-punctured disk divides Watson rank by four

Let a preferred quotient tangle \(T\) have zero Watson Euler polynomial
and positive Watson rank \(R\). Suppose the two components of its
straight closure \(L\) are unknots. If either component bounds an
embedded disk meeting the other transversely in two points, there is
**another preferred quotient with zero Watson Euler polynomial and
positive rank \(R/4\)**.

In particular \(16\mid R\) and \(R\ge64\) in this case, by the
[one-crossing filling bound](BAND_FLOER.md#the-two-neighboring-knots).
For \(R<64\) and two unknotted components, **every spanning disk of
either component has at least four punctures** when transverse to
the other. Indeed the link
is nonsplit with linking number zero by the
[lift criterion](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization).
The same disk restriction holds for a least-positive-rank zero Euler
example if both components are unknots.

## From the disk to a second quotient

Take a slightly enlarged product neighbourhood of the disk, with
two vertical segments of the other component through it and the
boundary circle of the disk encircling the two segments. Denote
this four-ended tangle, including the circle, by \(M\), and the
complementary tangle by \(U\). Use coordinates in which deleting the
circle from \(M\) leaves the caps joining the left ends together and the
right ends together. Then the meridional closure of \(U\) is the
second unknot. Since the vertical segments have opposite orientations
and the meridional closure is connected, both arcs in \(U\) run
straight across in their endpoint pairing.

Use the [normalized bracket coordinates](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization)
\(aI+bE\) for \(U\), before determining the framing, with
\(r=t^{1/2}\), \(\delta=-r-r^{-1}\), and one circle worth 1.
Here \(I\) joins across and \(E\) joins on each side. Filling \(M\)
by \(I\) gives the two-component unlink, since the two vertical
segments then turn back together and slip off the encircling circle.
Filling by \(E\) gives the connected sum of two Hopf links on the
encircling component. In the product picture the two outside return
arcs run separately at left and right, making the two closed strands
meridians of the circle on opposite sides.

In this diagram the two Hopf clasps have opposite writhe for the
given orientations. Each has unnormalized bracket \(2-\delta^2\)
by resolving the two crossings. The total additional writhe from
the circle is zero. Hence
\[
             a+\delta b=1,\qquad V_L=\delta a+(2-\delta^2)^2 b.
\]
The hypothesis gives \(V_L=\delta\). Subtraction forces
\((\delta^2-1)(\delta^2-4)b=0\), so \(a=1, b=0\).
Thus the straight closure of \(U\) has the unlink polynomial and
determinant zero. Its [band to the meridional unknot](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
makes this the zero surgery framing. In particular \(U\) is a preferred
quotient. Write \(R'\) for its Watson rank and \(k'\) for its signed
rational slope. We have yet to show \(k'=0\).

## The rank of the encircled closure

Use reduced Khovanov ranks over \(\mathbb F_2\). We prove
\[
       \dim\widetilde{\mathrm{Kh}}(M\cup U)
          =4R'+f(k'),\qquad f(0)=2,\quad f(p)=4|p|\text{ for }p\ne0.
                                                               \tag{1}
\]
This formula only requires that \(U\) be a preferred quotient.

First fill \(M\) with the integer braid of \(p\) half twists on
the horizontal pair. The resulting rank is \(f(p)\).
For \(p=0\) this is the unlink. For \(p\ne0\) the determinant is
\(4|p|\). In fact up to a monomial of unit modulus at \(r=i\)
the braid bracket is
\[
 (I+rE)^p = I + \frac{(-t)^p-1}{\delta} E .
\]
At \(r=i\) the fraction evaluates to \(p\,i\), since \(-t=1+r\delta\).
The two bracket evaluations on \(M\) are then 0 and 4. The determinant
is a lower bound for reduced rank by evaluating its graded Euler
polynomial at \(-1\).

For the upper bound we use the elementary crossing inequality. The
reduced cube at a crossing is a cone on the two smoothings, so its
rank is at most the sum of their ranks. This gives rank at most
\(j\) for the closure of a two-braid with \(j\ge1\) like-signed
crossings, by induction from the unknot, since one smoothing gives the
previous closure and the other an unknot. At \(p=\pm1\), rotate the
single crossing to regard the two vertical segments as part of a
closed two-braid with one crossing and the circle as its axis. This
is the \((2,4)\) torus link up to mirror. Indeed on a torus about the
axis the braid has meridional winding two and longitudinal winding
\(\pm1\). Push the axis to a parallel copy inside that solid torus.
The two parallel curves give the claimed torus link. Thus the rank
is at most four.

The \(E\) filling also has rank four. Resolving a crossing on one
Hopf summand gives two Hopf links as the two alternatives, each
of rank at most two, and the determinant is four. Now resolve an
end crossing in any longer twist box. One smoothing shortens the
box by one and the other gives the \(E\) filling with removable
kinks. This proves the upper bound \(4|p|\) by induction for either
sign.

## Contribution of a vertical special

Let \(X\) denote the reduced tangle complex of \(M\), with the
marking on an open segment. Use [Kotelskiy, Watson and Zibrowius,
*On mutation invariance in Khovanov homology*, §2.2, Figure 4 and
Propositions 2.36–2.37](https://arxiv.org/pdf/2602.23442#page=12).
The morphism pairing into \(X\) from the mirrored **ordinary**
complex of the other tangle gives reduced link homology. Pairing
from its mirrored **reduced** complex gives two shifted copies.
Orientation changes for probes affect only shifts.

Write \(A_\bullet,A_\circ\) for the single vertices corresponding
to \(I,E\). Then \(H\operatorname{Mor}(A_\bullet,X)\) and
\(H\operatorname{Mor}(A_\circ,X)\) have dimensions 2 and 4 by the
two crossingless fillings above. The maps between these spaces
induced by precomposing with the single saddle \(s\) in either
direction both have rank one. Indeed each direction occurs in the
ordinary two-term complex of a single crossing, for one of the two
signs. The cone has rank four by the \(p=\pm1\) computation, giving
\(2+4-2\operatorname{rank}(s_*)=4\).

Let \(F_n\) be the [two-row complex of a vertical special of length
\(2n\)](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths).
Dualization preserves it up to shift by reversing columns and
exchanging rows. We claim
\[
                 \dim H\operatorname{Mor}(F_n,X)=16n.             \tag{2}
\]
Filter by the homological degree of the source generators. The
differential from \(X\) preserves it and precomposition with the
source differential lowers it by one. The filtration is finite.
On taking homology first in \(X\), each row contributes two
\(\bullet\) ends and \(2n\) interior \(\circ\) positions, for
a total dimension \(8+16n\) on this page. The next differential is
induced by precomposition. Number columns from 0 to \(2n+1\).
Select source columns 1 and \(2n+1\) in both rows and project to
target columns 0 and \(2n\) in both rows. This gives four diagonal
saddle blocks of rank one each. Vertical maps keep the column
and no other arrows in this submatrix occur. Thus at least eight
dimensions disappear, proving the upper bound.

For the lower bound evaluate the graded Euler sum at quantum variable
\(i=\sqrt{-1}\), using weight \((-1)^u i^q\). Its modulus is a
lower bound on dimension and it is preserved on subsequent pages.
The two ends of each row contribute opposite weights because their
\((u,q)\) separation is \((2n+1,4n)\). All \(4n\) interior copies
have the same phase since the step between consecutive interiors
and the separation between rows are both \((1,2)\). These phase
statements also hold for the inverse grading shifts of the source.
Each interior copy has Euler modulus four by the determinant of
the \(E\) filling. Hence the total modulus is \(16n\), proving (2).

The reduced complex of \(U\) has one rational component and vertical
specials as in the [strong inversion pairing](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial).
The rational component is the reduced complex of an integer braid
with twist count \(\pm k'\) up to shift. Its pairing contributes
\(2f(k')\). Each special contributes \(16n\) for its length \(2n\).
Summing and dividing by two proves (1).

## Descent

For the original quotient the rank of the straight closure is
\(R+2\), since its slope is zero. This is 2 modulo 4. Comparing
with (1) forces \(k'=0\). Since \(a=1\), the
[stable Euler identity](STRONG_INVERSION_JONES.md#recovering-the-shift-and-proving-the-criterion)
now gives \(S_U=0\), and \(R=4R'>0\) as claimed.

The construction replaces the band using the spanning disk.
It gives no relation requiring a twice-punctured disk for the new
branch link. In particular it leaves open the geometric case in
which all spanning disks on both sides have at least four punctures.

## The Hopf clasp with two unknotted components

Let \(L=H(T,U)\) be a nonsplit Eliahou–Kauffman–Thistlethwaite
Hopf clasp of two tangles with unknotted numerator closures.
Suppose \(V_L=-t^{1/2}-t^{-1/2}\). Then
\[
             \dim_{\mathbb F_2}\widetilde{\mathrm{Kh}}(L)\ge66.
\]
If both inputs are nonrational the lower bound is **258**. Thus a
zero Watson Euler quotient with this straight closure would have
Watson rank at least 64, or at least 256 for two nonrational inputs.
These bounds allow an arbitrary band on \(L\). The link rank bound
itself does not assume a band on \(L\).

Use [EKT, §2 and Figure 1](https://homepages.math.uic.edu/~kauffman/ekt.pdf).
Each input sits in one of two Hopf-linked solid tori, with two parallel
return arcs along the core. Rotate each input's coordinates through
a quarter turn so that **numerator** closure is meridional. Then
the \(I\) input is EKT's vertical tangle and \(E\) is their horizontal
tangle. By the [clasp reduction](EKT_BAND_HOMOLOGY.md#clasping-two-unknot-numerators)
we can choose \(T\) so its straight closure is a nonsplit band
target with unlink Jones polynomial. In particular \(T\) is a
preferred quotient with nontrivial lift and through coefficient 1.

Write \(A\) for the Watson rank of \(T\) and \(d\) for the absolute
rational slope. Then \(A+d\ge16\) by the
[one-crossing filling bound](BAND_FLOER.md#the-two-neighboring-knots),
including the case of nonzero slope.

### Two fillings of the exterior of the first input

Write \(P\) for the reduced rank of \(M\cup U\). The meridional
closure of \(U\) is an unknot, so the double cover is a knot
exterior and the displayed framing differs from its preferred one
by an integer twist. Such twists translate the rational slope by
integers and preserve the vertical specials up to shifts by
[KWZ, Lemma 3.2 and Corollary 3.7](https://arxiv.org/pdf/2602.23442#page=14).
Thus (1) gives \(P=4B+f(b)\), where \(B\) is the Watson rank of
that lift and \(b\) the rational slope **in the clasp coordinates**.
Indeed the proof of (1) uses only the vertical specials and the
placed rational component. If \(B>0\), its evenness gives \(P\ge10\).
If \(B=0\), the single rational component makes \(U\) the integer
tangle of slope \(b\) by [KWZ, Theorem 3.17](https://arxiv.org/pdf/2602.23442#page=18).
Then \(b=0\) would split the clasp. Hence \(P\ge4\) in all cases.

Denote the reduced complex of the exterior of the first input by \(X\).
Mark an end on an open strand. Let \(g(j)\) be the reduced rank after
filling this exterior by the rational tangle whose ordinary complex
on the source side of the pairing is the arc of slope \(j\). The
mirror in the pairing may change the sign of a twist. In particular
\(g(0)=2\), since \(I\) turns the two parallel arcs back together and
splits off an unknot from the other unknot. For \(g(\infty)\) the
\(E\) filling closes those same arcs separately, giving two parallel
copies of the first Hopf core. Deleting either gives \(M\cup U\).
In fact the remaining core is a meridian of the other solid torus,
encircling its two return arcs in a single meridional disk.

Apply [Batson–Seed, Theorems 1.1 and 3.3](https://arxiv.org/pdf/1303.6240#page=18)
with weight 1 on the deleted component and 0 elsewhere. Over
\(\mathbb F_2\) the difference is a unit. The unreduced rank is at
least the product of those of the deleted unknot and remaining link.
Unreduced rank is twice reduced rank by the
[marked-circle derivative](GEOMETRIC_SPLITTING.md#the-split-limit-and-a-second-order-obstruction),
which works unchanged for any number of circles in any resolution.
Consequently \(g(\infty)\ge2P\).

### Pairing with the exterior

By [KWZ, Theorems 2.38 and 3.19 and Corollary 3.16](https://arxiv.org/pdf/2602.23442#page=19)
we may sum over individual rational and special curves \(\gamma\)
of \(X\). Write their lengths as \(\ell\) and primitive slopes as
\(p/q\), with \(q\ge0\). For a finite integer \(j\) each contributes
\(\ell|jq-p|\) to \(g(j)\) when the slopes differ. For the vertical
probe this is \(\ell q\). A parallel probe gives two for a rational
curve and zero for a special curve. See
[Kotelskiy, Lidman, Moore, Watson and Zibrowius, Lemma 2.10](https://link.springer.com/article/10.1007/s00208-023-02697-5)
and the [curve calculation in KWZ, proof of Lemma 6.4](https://arxiv.org/pdf/2602.23442#page=35)
after changing coordinates to make the probe horizontal. We use
only this calculation per curve, since the exterior does have a
closed component.

Let \(v\) count vertical rational curves, \(V\) be the sum of lengths
of all vertical curves, and \(C=\sum_\gamma\ell q\). Then
\[
    v\le V\le\sum_\gamma\ell |p|\le g(0)=2,\qquad
    C=g(\infty)-2v\ge2P-2v.
\]
The rational component of \(T\) gives \(2g(k)\) in the reduced
complex pairing for some \(|k|=d\). Keeping the vertical terms
separate gives
\[
              g(k)\ge V+dC-(2-V)=dC+2V-2.                         \tag{3}
\]

Each vertical special \(F_n\) of \(T\) contributes at least \(4nC\)
in the same pairing. To see this, take a nonvertical \(\gamma\)
and write \(X_\gamma\) for its complex. The space
\(H\operatorname{Mor}(A_\circ,X_\gamma)\) has rank \(\ell q\) and
is supported on one Khovanov diagonal. Indeed the vertical rational
curve \(r_1(\infty)\) pairs with \(\gamma\) on one diagonal by
[KWZ, *Thin links and Conway spheres*, Figure 14 and Definition/Lemma 6.7](https://arxiv.org/pdf/2105.06308#page=32).
Its complex is the cone of \(G\) on \(A_\circ\). Multiplication by
\(G\) is nullhomotopic on the reduced complex \(X\), itself a cone
of \(G\), by the identity map back between its two copies. This
descends to each homotopy summand by inclusion and projection.
Hence precomposition with \(G\) on the arc morphism homology is
zero by centrality. The cone exact sequence embeds a shift of that
homology in the rational curve pairing, proving the diagonal claim.

In particular the graded Euler modulus at quantum variable \(i\) of
the vertical arc pairing is exactly \(\ell q\), since
\((-1)^u i^{q_{\rm Kh}}\) is constant on a diagonal
\(q_{\rm Kh}/2-u\). Repeat the [source filtration](#contribution-of-a-vertical-special)
with \(X_\gamma\) in place of the encircling complex. The ends still
cancel and the \(4n\) interior copies have equal phase, giving
modulus \(4n\ell q\). Sum over the nonvertical curves and discard
the nonnegative ranks for the vertical curves. This proves the claim.

Finally \(\sum 2n=A\). Dividing the reduced complex pairing by two
and using (3) gives
\[
 \dim\widetilde{\mathrm{Kh}}(L)
   \ge (A+d)C+2V-2
   \ge (A+d)(2P-4)+2.
\]
The last inequality uses \(V\ge v\) and minimizes at \(v=2\).
Now \(P\ge4\), and \(P\ge10\) if the second input is nonrational.
Together with \(A+d\ge16\) these give the asserted bounds.

These are internal written arguments without independent verification.
