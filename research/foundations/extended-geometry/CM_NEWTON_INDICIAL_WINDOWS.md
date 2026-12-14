# Why the Legendre order interval loses its divisibility

The negative local term in the [Legendre control](CM_NEWTON_ORDER_REGISTERS.md)
depends on where the parameter puts infinity. A long run of zeros
in the first \(p\) coefficients would give a short polynomial
solution modulo \(p\). Its degree is constrained by monodromy
at infinity in characteristic zero. In particular the Legendre
mechanism cannot occur in **any** fixed rational frame on the
neat rational base with a global coordinate. This removes a
frame choice from the dyadic contraction estimate.

## A first block theorem

Use a smooth projective curve \(C\) over a number field, a rational
function \(t\) with a simple zero at \(x\), and a regular singular
connection of rank \(r>1\), nonsingular at \(x\), in a fixed rational
frame invertible there. Assume its complex monodromy on the curve
is irreducible. Let \(U=\sum U_jt^j\) be the fundamental matrix
at the chosen branch with \(U_0=I\). Take the poles of \(t\) to be
simple and assume unipotent local monodromy there. The hypotheses
at other punctures do not require unipotence.

**Theorem.** There is a fixed \(B\) such that at every sufficiently
large good finite place of characteristic \(p\), for every nonzero
residue vector \(v\), and every \(0\le a\le p-B\),
\[
             \operatorname{span}\{\bar U_jv:a\le j<a+B\}
                    =\overline{k}^{\,r}.
\]
We work over the algebraic closure of the residue field throughout
this assertion. In characteristic zero the same conclusion holds
without the upper cutoff. In particular a covector chosen after
seeing the prime and the interval cannot kill the block.

**Proof.** The coefficients through \(p-1\) are integral by the
ordinary-point recursion, after spreading out the frame, connection
and étale parameter at \(x\). We construct one equation, independent
of both the initial vector and the covector. Write
\(\theta=t\,d/dt\). Over the unbranched part of the \(t\)-line
take the direct image connection (restriction of scalars on
function fields) and \(r\) copies of it. Read out the scalar sum
of coordinate \(i\) of copy \(i\), traced over the sheets. For a
local horizontal input, successive Euler derivatives of the output
are given by successive rational rows on this system. Stop at
the first dependence. The preceding \(m\) rows are independent
over \(K(t)\), and we get an equation of order \(m\) for the output.

On a small disk of ordinary values each sheet and each copy can be
used separately, so the equation kills every entry of \(U\), by
continuation to the chosen branch. Conversely the space of outputs
has dimension \(m\) at a generic point, by the rank of the rows
evaluated on a fundamental matrix. It therefore supplies **all**
solutions of the scalar equation. This last assertion avoids
spurious exponents from a nonminimal scalar multiple of the
operator.

Clear denominators and collect powers of \(t\), obtaining
\[
           \mathcal L=\sum_{q=0}^{D} t^q P_q(\theta),
                  \qquad P_D\ne0 .
\]
All roots of \(P_D\) are integers. Here is a direct check of the
indicial argument, with signs corresponding to powers of \(t\)
at infinity. Since each sheet there is unramified, local solutions
have convergent Laurent expansions in \(1/t\) with polynomial
coefficients in \(\log t\), bounded above in \(t\)-degree. Indeed
untwisting a fundamental matrix by the exponential of a nilpotent
logarithm of monodromy makes it single-valued with moderate growth,
hence meromorphic. Rational frames change only the Laurent bounds.
This is the regular singular situation of
[Beukers, §§2.2–2.3](https://swc-math.github.io/aws/2008/08BeukersNotesDraft.pdf).
For each leading degree \(j\) filter the scalar solution space by
degree at most \(j\). The quotient by degree at most \(j-1\) is a
space of leading polynomials \(Q(\log t)\). If the quotient has
dimension \(b_j>0\), some such polynomial has degree at least
\(b_j-1\). It satisfies
\(P_D(j+d/dz)Q(z)=0\), forcing multiplicity at least \(b_j\)
at \(j\) by looking at the first nonzero derivative term.
Since \(\sum b_j=m\) and \(\deg P_D\le m\), this accounts for
every root. The same proof with ramification indices \(e_y\) and
unipotent monodromy upstairs gives roots in
\(\bigcup_{y\mid\infty} e_y^{-1}\mathbf Z\), using Laurent series
in \(t^{-1/e_y}\) on each sheet.

Choose \(M\ge0\) bounding the absolute values of the integral roots
in the simple-pole case. No scalar \(uU(t)v\) with both \(u,v\)
nonzero is a polynomial in characteristic zero. Otherwise the span
of \((\gamma-1)v\) over monodromy elements is invariant and killed
by \(u\) at the base point. By irreducibility it vanishes, giving
an invariant vector, again impossible. In particular a fixed
segment from \(M+1\) through some \(J\) contains a nonzero
coefficient for every such pair, by the descending closed sets on
the product of projective spaces. The same statement holds after
reduction away from finitely many places, since the finite system
has empty projective zero locus and the projection is proper.

Take \(B>\max(J+1,D,M+1)\). Suppose that a scalar \(u\bar Uv\)
vanishes on the indicated block. Truncate just before \(a\).
The resulting polynomial \(R\) has degree \(d>M\) by the segment
test (the block ends beyond \(J\)). Its residual \(\mathcal L R\)
has degree at most \(a-1+D\) and vanishes through \(a+B-1\), since
Euler differentiation preserves orders and we used only indices
below \(p\). Thus \(P_D(d)=0\bmod p\) by the leading coefficient.
But \(M<d\le p-B-1\), which is impossible after excluding the
prime divisors of the leading constant of \(P_D\). The same
argument in characteristic zero ends with \(d>M\). \(\square\)

There is also a quantitative test when poles are ramified but
monodromy upstairs is unipotent. Increase \(M\) to bound the
absolute values of all rational roots and repeat the segment
test. A rank-deficient block in the first \(p\) terms forces the
last nonzero index \(d\) of the killing scalar before the block
to satisfy
\[
       d=(kp+b)/e,\qquad 0<k<e,
\]
for a root \(b/e\) in lowest terms, \(e>1\), of the fixed
polynomial \(P_D\). The endpoints are excluded by the margins
\(M<d<p-B\). This localizes where a long gap can **start**, not
where every shorter subinterval of it must start.

## Application to partial Hodge vectors

For a neat Hilbert modular family on an open of \(C\), keep the
nonzero partial Kodaira–Spencer coordinates at \(x\).
Regular singularity follows from [Katz, Theorem 14.1](https://web.math.princeton.edu/~nmk/old/nilpconn.pdf)
and passage to summands as in the
[horizontal minor argument](CM_NEWTON_HORIZONTAL_MINOR_RANK.md).
The boundary monodromies are unipotent by neatness. On the rational
base irreducibility is proved in that argument. Here is the
extension to all genera for these real rank-two systems.

A preserved nonreal line would give a fixed point in the upper
half-plane by conjugation if needed. The squared modulus of the
period map in disk coordinates centered there would be a bounded
single-valued subharmonic function and hence constant by extension
to the compact curve. A preserved real line would put monodromy
in the real affine group acting by \(z\mapsto az+b\), \(a>0\).
For a local period coordinate \(\tau\), the function
\(h=-\log\operatorname{Im}\tau\) is subharmonic and changes only
by additive constants. Around a puncture the multiplier \(a\)
is one. On that punctured disk \(\operatorname{Im}\tau\) is a
single-valued positive harmonic function bounded below near the
puncture by a positive constant. Indeed compare on annuli with
the radial harmonic function equal to the positive outer minimum
on the outer circle and zero on a shrinking inner circle. Thus
\(h\) extends locally as a subharmonic function. Its local
differentials glue as currents globally, so the positive measure
\(dd^c h\) has total mass zero by Stokes. In the interior the
Laplacian is \(|\tau'|^2/(\operatorname{Im}\tau)^2\) in a complex
coordinate. Either case forces a constant period, contrary to
Kodaira–Spencer. One can always arrange simple poles of \(t\)
by a fractional linear change fixing zero with derivative one,
sending a regular value to infinity. Such a change alters sectors.

**Corollary (all fixed frames).** Use such a simple-pole parameter
and any fixed rational frames regular and invertible at \(x\).
For good split places, set \(I=[X,2X)\cap\mathbf Z\),
\(X+B\le p\le2X-B\), with \(B\) large enough for all three labels.
The minimum valuation in each interval of vector coefficients
is exactly \(-1\) for an ordinary label and zero for a failed one.
The [separate order tensor and its contraction](CM_NEWTON_ORDER_REGISTERS.md)
both have minimum valuation \(-f\), where \(f\) counts ordinary
labels. Thus no failed label gives the extra positive valuation
of the Legendre control in these boxes.

**Proof.** For a failed label use the interval \([X,p)\), where the
first block theorem gives a unit in every \(B\) consecutive
coefficients. The [denominator staircase](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
gives integrality on the whole box. For an ordinary label multiply
by \(p\). The first nonzero reduction is in degree \(p\), and
the next block through \(2p-1\), starting at \(p\), is
\(\bar U_j v\) at degree \(p+j\) for that nonzero leading vector
\(v\). This follows by the same recursion since \(p+j=j\bmod p\).
Use \([p,2X)\) for these labels. After scaling, each of the
three polynomials has a nonzero reduction, and their first
nonzero terms give a nonzero term of the convolved tensor.
\(\square\)

The proof also recovers the finite-place price bounds of
[the order calculation, (2)](CM_NEWTON_ORDER_REGISTERS.md)
in these frames. Use
\[
       L=\left\lfloor{\min(p-X,2X-p)\over 3B}\right\rfloor
\]
when positive. In the restriction use indices
\(a_l+3Bh+r\), \(0\le h<L,\ 0\le r<B\), starting at \(a_l=X\)
for a failed label and \(a_l=p\) otherwise. The sum register
determines \(\sum h\) after subtraction of \(\sum a_l\) and
integer division by \(3B\). The three residue blocks give unit
two-row minors by the theorem. The same integral wire extraction
and output evaluation therefore give
\[
  0\le H(T)+\lambda\log F_v(T)-P_v(T)
          \le w\log((3X-2)/L)
\]
for every planar placement, where \(w\) is the common-label rate
of the order and sum sites and \(F_v\) is the coefficient maximum.
With fixed bounded placements this has total weighted cost
\(O(X/\log X)\) on any fixed interior fraction by prime counting.
The bound scales under tensor powers. It leaves growing distances,
different masks and ramified parameters open. It does not assert
that failed coefficients still span **above** \(p\).

## Moving the pole in the linked example

In the [Legendre example](CM_NEWTON_ORDER_REGISTERS.md) at
\(z=1/2+t\), the scalar equation
\((1-4t^2)u''=u\) has top Euler polynomial proportional to
\((2\theta-1)^2\) after multiplication by \(t^2\).
The fractional root \(1/2\) permits termination at \((p+1)/2\)
for \(p\equiv3\bmod4\). The recurrence there gives exactly this
last degree for \(u\) below \(p\), and \((p+3)/2\) for the second
coordinate \(-(1-4t^2)u'\).

Now put \(t=s/(1+s)\), keeping the very same frame. The tangent
is unchanged and infinity in \(s\) lies over the ordinary
differential-equation point \(z=3/2\). The first block theorem
applies. Indeed at each of \(t=\pm1/2\) the indicial roots are
zero and one, so monodromy there is unipotent. A common line
would make the product of those two matrices have eigenvalue one,
whereas infinity has both eigenvalues \(-1\) by the repeated
half exponent. These are all the singularities, and the frame
with second coordinate \(-(1-4t^2)u'\) gives the same local system
off them. Thus for the very same failed primes away from the
edges the transformed interval now has minimum valuation zero
instead of one. First denominator degrees have not changed,
since the transformation and its inverse are integral at zero.
For three linked failed copies the former negative term of at
least \(3\lambda\log p\) in magnitude is reduced to a bounded
one at fixed placements on the interior, and to zero at one site.

Run `python3 verify_cm_newton_indicial_windows.py` here. For the 93
primes from 11 through 511 it compares the first blocks by the
exact binomial substitution. In the 49 failed cases it checks
the last nonzero vector before \(p\) in the old coordinate.
The longest rank-deficient run in the new one has length three
in this range, attained at \(p=103\). This finite maximum is
not asserted to be universal.
