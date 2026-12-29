# Testing Watson cancellation with unknot bands on closed braids

An oriented smoothing of a final braid crossing can supply the unknot
band needed for a [geometric realization](GEOMETRIC_SPLITTING.md#testing-the-longer-formal-models).
There are two restrictions on this approach.

* If a positive-rank cancellation has Watson rank at most 28 and
  the straight closure has braid index at most four, **both components
  are unknots**. More generally the same holds whenever the product
  of the reduced component ranks is less than 15. This restricts
  the link itself, regardless of how its band is drawn.
* The seven-strand construction below gives preferred quotient
  tangles for two arbitrary integer parameters and 64 sign choices.
  One component is unknotted, both have Alexander polynomial 1, and
  an infinite set of parameters even gives \(\Delta_J''(1)=0\) on
  the lift. Yet **none realizes zero Watson Euler polynomial with
  positive stable rank**. We can detect every nondegenerate case by
  one evaluation of the Jones polynomial, at \(t=4\).

## A braid index restriction

A knot \(K\) with determinant one and \(a_2(K)=0\) that is a closed
three-braid must be an unknot. This includes smaller braid indices by
stabilization. The [component test](WATSON_ENDPOINTS.md#the-component-knots)
gives one unknotted component and imposes these two conditions on
the other whenever the rank product is less than 15. That product
is at most 13 for Watson rank at most 28. Deleting the unknot
component of a braid on at most four strands would exhibit the
other as a braid on at most three. In particular this rules out
such a link for any of the specific models \(Y_n\), \(n\ge2\),
since they require a nontrivial component.

To prove the three-strand assertion use the reduced Burau
matrices
\[
 M_1=\begin{pmatrix}-t&1\\0&1\end{pmatrix},\qquad
 M_2=\begin{pmatrix}1&0\\t&-t\end{pmatrix}.
\]
For a braid with matrix \(M\) the Alexander polynomial is
\(\det(I-M)/(1+t+t^2)\) up to a unit by
[Kohli, Definitions 1.1–1.2](https://arxiv.org/pdf/1506.05912#page=2).
Indeed rescale the unreduced basis by \(t^{(i-1)/2}\) to get local block
\(\left(\begin{smallmatrix}1-t&t\\1&0\end{smallmatrix}\right)\).
Take consecutive differences to quotient by the constants, then use
the basis \((t(1+t),-t),(-t,1+t)\) on the differences over the
rational function field. The unit ambiguity has scalar of modulus one
since the permutation is a three-cycle at \(t=1\).

Write \(x=\sigma_1\sigma_2\sigma_1\), \(y=\sigma_1\sigma_2\),
\(h=x^2=y^3\). This last element is central, with matrix \(t^3I\).
Modulo \(h\) we can cyclically reduce any word in \(x,y\) by
\(x^2=y^3=1\). Besides the identity and the single letters
\(x,y^{\pm1}\), we get products of \(y^{-1}x=\sigma_1\) and
\(yx=\sigma_2^{-1}\) modulo \(h\). The identity, \(x\), and powers
of just one braid generator have the wrong permutation.

At \(-1\) the two latter generators give the upper and lower elementary
unipotent matrices with off-diagonal entry 1. A product containing
both has trace at least three, with equality only for one of each.
Indeed rotate the product to begin with the two different factors.
Their product is strictly positive and each further factor increases
the trace. Including the central power the trace has to be 1 or 3,
since \(|2-\operatorname{tr}M(-1)|=1\). Thus the central power is even
here and also for \(y^{\pm1}\), whose trace at \(-1\) is 1.

The remaining cases, up to conjugacy, have the following symmetric
Alexander polynomials by the same two matrices.

| Word | \(\Delta_K(t)\) | \(a_2(K)\) |
| --- | --- | --- |
| \(y^r,\ r=6k\pm1\) | \((t^r+1+t^{-r})/(t+1+t^{-1})\) | \((r^2-1)/3\) |
| \(h^{2k}\sigma_1\sigma_2^{-1}\) | \((t^{6k}+t^{-6k}-1+t+t^{-1})/(t+1+t^{-1})\) | \(12k^2\) |

The zero coefficient leaves \(r=\pm1\) or \(k=0\), and both closures
destabilize to the unknot.

## Constructing the bands

Use signed generator indices with words stacked from top to bottom.
Take the two half twists from [Bigelow, proof of Theorem 1.2,
pp. 403–404](https://arxiv.org/pdf/math/9904100#page=7), in reversed
order,
\[
 P=(-4,5,5,2,-1,-1),\quad Q=(4,-5,-2,1),\quad
 A=P^{-1}\sigma_3P,\quad B=Q^{-1}\sigma_3Q .
\]
They exchange \((2,5)\) and \((1,6)\) respectively and commute in the
unreduced Burau representation. The [checker](verify_y2_tangles.py)
also verifies the matrix identity directly. For integers \(m,n\) set
\[
 W=A^m B^{2n} A^{-m} B^{-2n},\qquad
 C=\sigma_1^{e_1}\cdots\sigma_5^{e_5},\qquad e_i\in\{-1,1\}.
\]
Append a seventh strand and close
\[
                 L=\widehat{W C\sigma_6^{e_6} W^{-1}\sigma_6^{-e_6}}.
                                                               \tag{1}
\]
Here \(e_6\) is another independent sign. Smoothing the last crossing
along the braid gives the closure of a conjugate of
\(C\sigma_6^{e_6}\), an unknot by successive destabilizations. The
outside of the oriented smoothing band is the required tangle.

The braid \(W\) is pure. Its deletion of strand six is trivial since
\(A\) fixes that strand and deleting an endpoint kills \(B^{2n}\).
For the latter observation, delete the strand through the conjugating
word, leaving one strand of the twist box and inverse outside words.
Thus (1) has an unknotted component on strand seven. Following this
strand, it occupies position six through \(W^{-1}\), so the remaining
component is \(K=\widehat{W C}\) on six strands. The two mixed
\(\sigma_6\) crossings cancel in the linking number. All mixed
crossings within \(W^{-1}\) have signed sum zero since deleting
strand six preserves its zero exponent sum.

By the Burau formula above, \(\Delta_K=1\), since \(W\) acts trivially
and \(\widehat C\) is an unknot. Likewise the one-variable Alexander
polynomial of \(L\) vanishes, since its Burau matrix is that of \(C\)
with a spare strand. Hence its branched double cover has infinite
first homology by the determinant formula recalled by
[Stoimenow, p. 423](https://msp.org/pjm/2007/232-2/pjm-v232-n2-p11-p.pdf#page=3).
The [band argument](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
then identifies this filling as zero surgery on the lifted knot \(J\).

## The lift test can vanish

Use \(r=t^{1/2}\), \(\delta=-r-r^{-1}\), and \(V_U=1\). In the
all-positive choice \(e_i=1\), we get
\[
          V_L-\delta=-48mn(9m+22n-5)\,\delta+O(\delta^2)
          \qquad(r\to i).                                      \tag{2}
\]
In particular \(m=3+22k,\ n=-1-9k\), for any integer \(k\), gives
\(\Delta_J''(1)=0\). Indeed \(\delta\) has a simple zero there, so
[equations (2) and (4) of the lift criterion](STRONG_INVERSION_JONES.md#casson-information-at-the-neighboring-knot)
give \(a_T-1=O((t+1)^3)\) and then the claimed vanishing.

Here and below use [Kauffman, Theorem 2.8](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/kauffmanjones.pdf#page=6).
At a positive crossing the normalized bracket is \(-r(I+rE)\),
where \(E\) pairs the two top and the two bottom ends, \(E^2=\delta E\).
A negative crossing uses \(r^{-1}\) instead. To check (2) put
\(r=i(1+z)\) modulo \(z^2\), so \(\delta=-2iz\). With \(T=iE\)
we have \(T^2=2zT\), and for any integer \(a\)
\[
               (I+rE)^a= I+(a+a^2z)T .
\]
The full scalar prefactor is \((-r)^5\). Each parameter occurs in
four power boxes. The two coefficients in the first-order expansion
therefore have degree at most five in each parameter, since at most
one box can contribute its quadratic term. The checker verifies the
constant and linear coefficients on \(\{-2,-1,0,1,2,3\}^2\), which
proves (2) by interpolation.

In detail, for a pairing \(p\) with \(c\) circles on braid closure,
the checker stores coefficients with the phase \(i^{7-c}\) removed.
Appending \(T\) either detaches a circle, contributing \(2z\), or
changes the closure count to \(c'=c\pm1\) by joining or splitting.
In the latter case the phase adjustment is \(i^{1+c'-c}=c-c'\).
On closure the restored phase times \(\delta^{c-1}\) is \(-1\) for
\(c=1\), \(2z\) for \(c=2\), and zero otherwise.

## Jones obstruction for all integer powers

At \(r=2\), put \(X=(-4)^m,\ Y=16^n\). Each variable power box,
omitting scalar factors that cancel between opposite powers, is
\[
                (I+2E)^a=I+\frac{2(1-(-4)^a)}5 E .
\]
Indeed \(E^2=-5E/2\). The Jones difference \(V_L(4)+5/2\) is thus
a Laurent polynomial in \(X,Y\) supported in \([-2,2]^2\).
The checker uses integer arithmetic by scaling the ordinary positive
and negative crossings by 2 and 8, the power boxes by 5 and the
closure by \(2^6\). A pairing closing to \(c\) circles receives
\((-5)^{c-1}2^{7-c}\). It subtracts the scaled unlink value and
removes common integer content.

Write \(v_{ij}\) for the 2-adic valuation of the resulting coefficient
of \(X^iY^j\), ignoring zero coefficients. The four corners in order
\((-2,-2),(-2,2),(2,-2),(2,2)\) have the following values.

| Valuations | Number of sign choices |
| --- | ---: |
| \((0,0,0,0)\) | 52 |
| \((1,1,0,0)\) | 8 |
| \((1,0,1,0)\) | 2 |
| \((4,0,4,0)\) | 2 |

Assume \(mn\ne0\). The term valuations are
\(v_{ij}+2mi+4nj\). The linear part has a unique minimizing corner
and moving one step costs at least two. Thus if its coefficient
valuation is at most one, the minimum remains unique, precluding
cancellation. The only other case is the last row with \(n>0\).
Along \(j=-2\) all valuations are at least four. If \(n\ge2\), moving
off that edge costs at least eight in the linear part, giving the
same conclusion. For \(n=1\), substitute \(Y=16\) and clear the
denominator and common content. The five coefficient valuations in
increasing \(i\) are \((0,2,1,2,0)\) for both exceptional choices.
Again the minimum occurs at just one end.

This proves \(V_L\ne\delta\) for all \(mn\ne0\), which excludes
\(S_T=0\) by the [stable Euler formula](STRONG_INVERSION_JONES.md#extracting-the-relative-euler-polynomial).
For \(mn=0\) we have \(W=1\), (1) is the unlink and the band gives
a trivial lift by the [split-band argument](STRONG_INVERSION_JONES.md#the-lift-and-the-normalization).
No Watson rank calculation for the other tangles is needed.

## Replay and scope

From the repository root run

~~~sh
python3 research/jones-unknot/verify_y2_tangles.py
~~~

Internal replay on CPython 3.12.3, standard library only, checked
the 36 first-order samples and all 64 sign choices. It checks the
Burau identity for \(AB,BA\) at 23 distinct nonzero values of \(t\),
sufficient since multiplying by \(t\) to the number of negative
letters clears denominators and leaves degree at most 22. Controls
include rejection of a changed conjugator, the stabilized trefoil
\(V=t+t^3-t^4\), and recovery of the unlink value on both parameter
axes. The proof covers (1) without a crossing bound. It gives no
classification of quotient tangles outside this construction and
does not settle unknot detection. No independent replay, formal
verification or external review is claimed.
