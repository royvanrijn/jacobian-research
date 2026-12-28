# The first two mod-eight tests over the field of discriminant −31

**Theorem (One more direction and a scalar test).**
At level 431 over \(F=\mathbb Q(\sqrt{-31})\) the
[separating quotient](HECKE_BIANCHI_MARKS.md#six-small-quotients-for-the-integral-test)
\(A_{3,3}\) of length eight passes the full marked comparison. In the
order of the [thirteen local rows](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step)
the defects of the good-trace class on \(A_{1,3}\) of length six have form
\[
             ii0\mid 0s\mid0s\mid ddd\mid ddd .
\]
Both sets of dyadic minors vanish. In particular with \(L=T_{\rm tors}\)
and \(J_2=2\mathfrak m_T^2 L\),
\[
 \mathfrak o\subseteq J_2+\langle4e_4\rangle_{\mathbb Z_2}
 \subset 4L,\qquad \ell(\mathfrak o)\le9.
\]
The remaining test for \(T/J_2\) is exactly \(i=s=d=0\).
Here \(i,s,d\) are readings of a single representation. No independence
of the three bits is asserted.

**Proof.** Use the [full image and local tests](HECKE_BIANCHI_MARKS.md#the-full-image-and-the-local-tests).
The representation with the good traces exists on both rings before
testing any marks. We construct a reference on the longer ring by
cancelling three scalar errors together. On the shorter ring we construct
a reference only up to scalar error. The transpositions suffice to
compare it with the actual class in that quotient of the matrix space.

## Coefficients and local conventions

Use the zero-based Smith indices. The following are the images of
\(e_0,\ldots,e_6\), with all later images zero.

| Ring | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| \(A_{1,3}\) | 1 | \(4+t\) | 2 | \(6+t\) | \(5t\) | 0 | 0 |
| \(A_{3,3}\) | 1 | \(t\) | \(t+l\) | \(2t+m\) | \(4+2t+l+m\) | \(4+7t+l\) | \(4+7t+l\) |

In the first ring \(t^2=0\) over \(\mathbb Z/8\). The second has additive
orders \(8,8,2,2\) on \(1,t,l,m\), with
\[
 t^2=-2t,\quad tl=m^2=0,\quad tm=l^2=lm=q=4t .
\]
Put \(z=l+m\). Then \(z^2=q,\ lz=0\).
The [checker](hecke-slice-profiles/replay/check_bianchi_eight.py)
verifies all products, orders and surjectivity. The two characters
factor by the rows \((0,5),(5,7,4,0)\) on these bases. The lengths
in the separating table therefore identify the pairing quotients.
The ordered units and normalised signs, respectively, are
\[
 (5+5t,5+3t),\quad(-1+4t,-1)
 \qquad\text{and}\qquad
 (1+t,1+5t),\quad(5+2t+l,1+5t).
\]
In each case \(4L\) maps to the socle line of \(4t\).

Write \(o=(1+\sqrt{-31})/2,\ \delta=2o-1,\ \pi=19+2o\).
Use \(E=[1,0,0,0,-1]\) and its matrix \(M\) on \(E[8]\).
Retain \(r^3-r-8=0,\ a=(r^2-1)/4,\ D^2=d_r=3a^2+a/2\)
and the [half-point conventions of (17)](HECKE_BIANCHI_MARKS.md#the-lifts-and-their-determinant).
Use \(N_i=P_iP_i^tJ\) on the coordinate columns \(P_i=(1,0),(0,1),(1,1)\)
also modulo eight. Write \(j=e_4(P,Q)\) on the halves and
\(C=(I+\bar N_1)(I+\bar N_2)\). A bar denotes binary reduction.
Set \(b=\chi_\pi,c=\chi_{-1}\) in bits and write \(p\) for the permutation
parity. All indexed bits and exponents use destination indices.
The sign bits \(d_i^*\) of \(D_i\) sum to \(c+p\), since
\((4\prod D_i)^2=431\). For any sextic radicand \(h\) use
\(\theta_h=\sum\chi_{h,i}\bar N_i\).

At two take the [three generators](HECKE_BIANCHI_CUBIC.md#a-formula-for-the-third-dyadic-generator)
over \(-1,2,5\), with cyclotomic values \(-1,1,5\). We may set their
eighth-root exponents on 5 to \(0,1,0\). The parities follow from
the unramified quadratic extension and the commutator of the first
two gives twice an odd exponent. For these choices the ordered point
on **either** ring has
\[
                   \rho(\sigma)=I-2H,\qquad H=\rho(\tau)-I.       \tag{1}
\]
Indeed in the universal formula there, with \(J'=G-\alpha I\),
the error is \(b'((\alpha^{-1}-\alpha)H+2J')\), where
\(b'=\alpha b_0(\alpha^2-1)\). Specialising to the upper unit
Kummer extension for 5 modulo **eight** at \(\alpha=1\)
gives \(2b_0(0)=0\bmod8\). On the longer ring \(\alpha^2=1\).
On the shorter one \(b'\in(4,2t)\), \(\alpha^{-1}-\alpha\in(2t)\)
and \(J'\in(t)\) entrywise. Both errors vanish.

Here are details on the constant elliptic matrices used in this argument.
Use dyadic root order \(0,5,3\bmod8\). The [ordinary description](HECKE_BIANCHI_POINTS.md#the-global-obstruction-at-minus-seven)
has diagonal characters \(\chi_{\rm cyc}\psi^{-1},\psi\) with
\(\psi(\Phi)=5\bmod8\) and a possible upper \(4\)-times-unit character.
The half of the first point in the linear frame lies on the
connected line. Indeed \(4a_1\equiv-1\bmod4\) and
\(4D_1\equiv-1\bmod4\) by using the two imaginary roots with
their rational factors, after scaling by 2, both \(1\bmod4\).
Thus the abscissa has valuation \(-1\), giving reduction to the
origin. One can lift this basis to an ordinary one.
In fact \(M(\Phi)=5I\). To see this, above the second two-torsion point
take either rational half offset \(D\). The cyclic subgroups of order
eight above that half up to sign are distinguished by a square root of
\[
               D(2D+3a+1/4).
\]
Indeed for a generator with double of abscissa \(a+D\), the average
of its abscissa and that of its triple minus \(a+D\) is this root.
The halving formula gives the product of the square roots of the two
differences from the other roots, since translation by \((a,0)\) reverses both of those signs.
Equivalently substitute translation \(x-a\mapsto d_r/(x-a)\)
and the duplication formula. At the second root one can substitute
\(r=1818317\bmod 2^{22}\). Then \(a=48138\bmod2^{17}\) and
\(D=1159,889\bmod2048\). The two choices give valuation \(-2\) and odd parts
\(1,7\bmod8\) in some order. Thus \(\Phi\) fixes a cyclic line
reducing to the second point, excluding an upper \(4E_{12}\).
Also \(M(\sigma)=\operatorname{diag}(5,1)\). On \(\tau\) the
possible upper entry \(4\eta\) can be retained. In the shorter ring
its only contribution to a mixed minor multiplies the bottom
row of \(J'\), which is divisible by \(4t\). For the longer ring
we use a diagonal frame. In the ordinary basis change the
second vector by twice the first if needed to diagonalise \(\tau\)
modulo eight. This preserves the binary frame, the scalar \(\Phi\)
and the matrix of \(\sigma\). The effect on offsets in the calculation
below is specified there.

## A reference through length eight

Put \(u=13-6r,\ v=69r^2+149r+255\) and use the square roots
\(U_i,V_i\) of product \(1,31\) from the
[quaternion construction](HECKE_BIANCHI_MARKS.md#a-simultaneous-lift-for-the-two-cubic-classes).
Use its two quaternion lifts in **that order**, with the same map
on each factor
\[
 -1\mapsto(1+q)I,\qquad i_j\mapsto I+z(I+\bar N_j)+qC .
\]
Call their product times \(1+q\chi_{-\delta}\) the matrix \(P\).
The two factors now need not commute. Each separately has the
stated equivariant multiplication law by \(z^2=q\). In composing,
the extra scalar in units of \(q\) is
\(\sum_i v_i' u_i''\), with primes denoting the sign bits of
the first argument on \(V\) and double primes those of the second
on \(U\), transported by the first permutation. This follows by
commuting the two linear matrices. The commutator is scalar with
bit the trace pairing, which is the dot product on even triples.

The [certificate](hecke-slice-profiles/data/bianchi-marks/eight.json)
gives \(A_1,B_1,A_2,B_2,A_3,B_3,g,h\) in \(F(r)\).
Each row is a denominator followed by numerators on
\(1,r,r^2,o,or,or^2\). Put
\[
 n_j=A_j^2-a_j' B_j^2,\quad (a_1',a_2',a_3')=(u,d_r,ud_r).
 \qquad n_1n_3=v,\quad n_2n_3=g\pi.                         \tag{2}
\]
These identities can be found by taking norms of units away from
\(2,31,431\) in the three quadratic extensions, solving the two
product requirements simultaneously modulo squares and absorbing
the square factors in the first two pairs. Only (2) and the support
checks enter the proof.

Take \(W_i^4=g_i,\ B^4=\pi\), with exponents \(k_i,n\) on \(j\).
Write \(K=\sum k_iN_i\). Take square roots \(L_1,L_2,L_3\) of
the three factors \(A_j+B_j\sqrt{a_j'}\) at each index, using
\(U,D,UD\) in order. Fix square roots of the norms with products
\(V,W^2B^2\) as in (2). Let \(f\) be the sum of all nine sign
bits on the \(L\)'s, replacing a destination \(L_j\) by
\(\sqrt{n_j}/L_j\) when the corresponding radical changes sign.
Define
\[
 F_0=f+\lfloor n/2\rfloor+\sum_i d_i^*(k_i+b)\pmod2 .
\]
Our reference is
\[
 (-1)^c(1+t)^{c+b}
 (1+lb)\,P\,
 \left(I+4\theta_h+2tK+q(bC+F_0I)\right)M .                 \tag{3}
\]
The determinant of \(1+lb\) contributes \(1+qb\), cancelled by
\(bC\) since \(C\) has trace one. All other corrections have
determinant one.

For the group law write cups with permutation transport and sum over
the three indices when indicated by a dot. The scalar errors from
\(1+lb,P,K,bC\) are respectively
\[
 b\cup b,\qquad v'\mathbin{\cdot\cup}u',\qquad
 d^*\mathbin{\cdot\cup}\bar k,\qquad p\cup b.
\]
For \(K\) use (17) modulo four, and for \(C\) use that odd permutations
add \(I\). No other cross terms occur since \(lz=2tz=0\).
Substitution of the replacement rule gives coboundary of \(f\)
equal to
\(v'\mathbin{\cdot\cup}u'+(\bar k+b)\mathbin{\cdot\cup}d^*\)
by (2). The dot term of \(F_0\) reverses the second cup.
The high bit of \(n\) has coboundary \(b\cup b+c\cup b\).
Using \(\sum d_i^*=c+p\) gives precisely the four errors above.

These identities also apply to changes of frames. In detail the
data compose by permutation, multiplication of the signed quaternion
pair, fourth-root exponents with multiplier \((-1)^c\), and the
replacement rule with the norm-root signs. A change of basis on
the halves uses its determinant bit for \(c\). For such a transition
the offset sum is still \(c+p\). For a matrix \(I+2A\) it is
\(\operatorname{tr}\bar A\) by the three offset rules, and the swap
of the two basis vectors and the shear taking the second to their
sum give the formula on generators. The sign of \(j\) changes with
the determinant. The quaternion frames transform as in (13), with
the signed axis on odd permutations. Thus the same multiplication
check with a transition and its inverse gives conjugation of the
matrices. In particular local radical choices with the specified
products are allowed. The only possible ramification outside
\(2,31,431\) in the new factors would come from (2). All denominators
are supported there and the norms are units elsewhere, as are
\(g,h\) with absolute norms \(40992251392,27584\).

## The absolute readings in length eight

For the fourteen detectors the Hecke traces minus (3), divided
by \(q\), are
\[
             01110110111001 .
\]
The resulting local correction by the
[linear calculation](HECKE_BIANCHI_MARKS.md#linear-corrections-for-every-small-step) is
\[
             000\mid10\mid00\mid111\mid001 .                  \tag{4}
\]
For the trace computation remove the scalar in front of (3).
On a transposition only the linear part \(z\theta_{uv}\) of \(P\)
contributes, because its quadratic terms are in the span of \(I,C\),
both pairing to zero. On rotations choose \(U,V\) cyclically.
Then \(P\) contributes \(q\chi_{-\delta\gamma}\) beyond the identity,
with \(\gamma\) from (13). Compute \(K\) and \(F_0\) by residue
Frobenius using the actual halves. For instance when \(D\) changes
sign and \(U\) does not, the replacement multiplies the product of
the three destination roots by \(W^2 B^2/(L_2L_3)^2\).
This explains the sign calculation without individual norm-root
choices. As \(q\) is the socle, equality of all lower detector
traces identifies the lower class, so the linear comparison applies.

At 31 the exchanged \(v\)-reading after division by \(-31\)
is zero as in (13). The same trace calculation gives zero discrepancy.
Inertia acts trivially on \(P\) by the cancellation with \(-\delta\)
in (13). The new \(g,h\) are units. In the norm calculation the
first two coefficients have valuation one on the exchanged orbit,
all others zero there, and \(n_1\) has valuation two. Thus both
conjugate factors have valuation one and their two inertia bits
over the two indices cancel. At the simple prime all three norm
factors are units. This gives the first three zeros of (4).

### At 431

Write \(e=1,0\) for \(o=206,226\) respectively. Use the
[Tate frame](HECKE_BIANCHI_MARKS.md#coinvariants-at-431)
through order eight, so tame inertia is \(I+E_{12}\) and
\(\Phi\) is diagonal with entries \(-431,-1\). Order the roots
simple first, take paired square roots on the double root with
\(U,V\) reducing to \(u_0,v_0\) where \(u_0^2=85,\ u_0v_0=150\).
As in (14) the two sign patterns vanish on inertia and agree
on \(\Phi\), where both have axis one. Thus \(P=I\) on inertia,
and \(P(\Phi)=(1+qe)I\) since the two equal axis factors square
to \(1+q\) and \(\chi_{-\delta}(\Phi)=1-e\).

We detail the orientation because a change in the fourth-root
exponent by two can affect the quotient sign. Write \(q_E\) for
the Tate parameter. Take the cyclotomic basis first and
\(q_E^{1/8}\) second, fixing this radical under the untwisted
Frobenius. In the pairing convention \(e_4(\zeta_4,q_E^{1/4})=\zeta_4\).
For instance on the multiplicative uniformisation use
\(\Theta(x)=(1-x)\prod_{n>0}(1-q_E^nx)(1-q_E^n/x)\).
For \(a^4=q_E^h\) the function
\(x^{-h}(\Theta(x/a)/(\Theta(x)\Theta(1/a)))^4\) descends and
has divisor \(4[a]-4[1]\). Taking the normalised function ratio
on the two points and using \(\Theta(1/x)=-\Theta(x)/x\) gives
the stated pairing. Thus tame inertia multiplies \(q_E^{1/4}\)
by \(j\).

Put \(w_2=r_2+12\). The cubic gives \(-431/w_2^2\equiv9\).
In the Tate abscissa series the terms of least valuation at
\(q_E^{1/2},q_E^{1/4}\) are respectively \(2q_E^{1/2},q_E^{1/4}\)
from the terms with indices \(0,-1\) and \(0\).
The change to our abscissa has scale \(-1\) in the residue field
and translation reducing to the node at \(-72\). Indeed \(c_4=1\)
and \(c_6\equiv1\), whereas the Tate invariants reduce to \(1,-1\).
The translation differs from \(-72\) by a multiple of 431.
Since \(a_2+72\) has leading term \(-6w_2\), we have
\(q_E^{1/2}/w_2\equiv3=36^2\). Choose \(\sqrt{w_2}\) with
\(q_E^{1/4}/\sqrt{w_2}\equiv36\). This ratio is itself a square
unit as \(36=6^2\). Consequently \(\Phi\) fixes \(w_2^{1/4}\)
and \(D_2,D_3\) have leading coefficients \(-36,-36j\) in units
of \(\sqrt{w_2}\). The second follows by inertia.

The ramified valuations of \(g,h\) are \(e,0\). The sum of
the exchanged \(k_i\) on inertia is \(e\bmod4\) by squaring
inertia. Pairing \(K\) with the transvection reads its negative.
The trace is therefore
\[
             (1+t)^e(1+el)(2-2te)=2+qe .
\]
This is cancelled by (4).

Here are details for repeating the Frobenius calculation. At the
simple root take \(D_1\equiv108,\ U_1\equiv1/85\). The sign for
the product of the three roots is the nonsquare bit of
\(\prod_j L_j^2\) after removing powers of \(-431\). On the other two indices divide each
quantity by its power of \(w_2\), allowing quarter powers, before
taking residue. Write \(X,Y,Z\) for the leading residues of
\(L_1^2,L_2^2,L_3^2\). Only \(Y\) has nonzero order, \(3e/2\).
For \(e=1\) its leading term comes from \(B_2D\), with the
opposite residue of \(B_2/w_2\) at the third index compared with
the second. The residue \(Z\) comes from \(A_3\), so the residue
of \(n_3\) is \(Z^2\). Use leading coefficients also for \(W,B\).
The two replacement ratios are
\[
            \frac{v_0}{XZ},\qquad
            \frac{v_0 W_3^2 B^2}{X Y Z^2}.
\]
Indeed \(U\) changes sign at both indices, \(D\) only at the
third. Compare each ratio to \((XYZ)^{215}\) for the sign.
Together with the simple term and the last two terms of \(F_0\)
these give
\[
 k_3+2F_0=3,2\pmod4,\qquad
 (\chi_{h,1},\chi_{h,3},\bar k_1,\bar k_3)=(1-e,e,1,e).
\]
The lower right scalar terms \(qe\) of \(P\) and \(qbC\)
cancel. The normalised coinvariant row begins with \(et\)
modulo \((2t,4,l,m)\), by the inertia matrix. Multiplying the
upper right entry therefore adds
\(qe(\chi_{h,1}+\chi_{h,3}+\bar k_1+\bar k_3)\).
After the scalar twist the two signs are
\(5+2t+l,1+5t\), as required.

### At two

Put \(e=1,0\) for even and odd \(o\). In root order \(0,5,3\)
the valuations of \(h,g\) are constant \(1,1+e\). Their odd
parts modulo eight are
\[
\begin{array}{c|cc}
 e& h &g\\ \hline
 1&317&131\\
 0&571&137
\end{array}
\]
On both \(\tau,\Phi\) the linear matrix of \(P\) is
\(\bar N_1+\bar N_2\), since \(uv\) has parts \(3,3,1\).
For the minors discard the \(q\) terms, read parts \(3,7\) on
\(\tau\) and \(3,5\) on \(\Phi\), and use \(b=e,1\) respectively.
The checker multiplies each pair of columns of \([H\ \ G-\alpha I]\)
in the displayed ring, giving six zeros at each place.

Choose \(\sigma\) also with fourth-root exponent one on 2.
Its parity is one and commuting with the first generator changes
it by two without changing the fourth-root exponent on 5
(use the commutator with \(\sigma\), then adjust the eighth-root
exponent on 5 by a square of the earlier commutator).
Thus on \(2^a\) times a unit of odd part \(v_0\) the fourth-root
exponent on \(\sigma\) is \(a+2[v_0=3\bmod4]\).
It gives \(k=(2,0,2),(1,3,3)\), respectively. We have
\(\lfloor n/2\rfloor=e\), the \(D,U,V\) are fixed, and \(P=I\)
by the unit argument of (13).

To compute \(f\), put \(g_5=\sqrt5\), \(\eta=1+4(1+g_5)/2\).
In \(\mathbb Q_2(j,g_5)\) the product of the nine \(L_j^2\)
is a square times \(j g_5,(1+j) g_5\), respectively.
The replay exhibits these decompositions with relative square
errors of valuation above 40, normalising \(v(2)=2\). Thus the
errors are squares by Hensel at 1. The square-root bits of
\(j,g_5,1+j\) are \(1,0,1\). For the last use
\(1+j=\sqrt2\,\zeta_8\) with \(\zeta_8^2=j\). Both factors
contribute \(j\) on their square roots. Hence \(f=1\).
Changing the signs of \(U_i\) adds the corresponding \(V_i\)-bits,
zero here, and changing two offset signs adds two equal bits
from \(g\pi\). In particular the upper shear used for \(M(\tau)\)
does not change the result. The checker uses the halves directly.

The constant term at \(\sigma\) is
\((1+4)M(\sigma)=\operatorname{diag}(1,5)\).
For the \(2t\) coefficient, write \(D_{\rm loc}\) for the
permutation matrix combination from the appropriate final triple
of (4). The remaining identity modulo four is
\[
 K+2((1+e)I+D_{\rm loc})
     =(1-e)\operatorname{diag}(-1,1)+2\theta_g(\tau).
\]
The triples above give it directly. This proves (1) on the
corrected class, completing the local checks through length eight.

## The dual numbers

The constant trace list is exactly the elliptic one modulo eight.
By the detector theorem choose the frame with representation
\((I+tX)M\), where \(X\) is an adjoint cocycle, traceless modulo
eight. The reduction of \(X\) modulo four is precisely (17),
since the first coefficient map reduces to \(d_0+t y_0\)
there. Lift that alignment by a change of frame \(I+tV\).

Continue to use \(w\) for the sextic integer of (17), and now
take
\[
 W_i^8=-v_iw_i^2,\quad H_i^2=A_i+W_i^4/w_i,\qquad
 A_i=9r_i^2+4r_i-19 .
\]
Write \(k_i\) for eighth-root exponents with respect to the Weil
pairing on the order-eight basis. Use the auxiliary signs \(f_i\)
of (17) on \(H_i\). Put \(S_0=\sum N_i,\ L_i'=2S_0+4N_i\).
A reference modulo the scalars \(4I\) is
\[
                       X_*=\sum_i(k_iN_i+f_iL_i').             \tag{5}
\]
In fact the fourth power of the chosen eighth root supplies the
square root of \(-v_i\) after division by \(w_i\). Modulo four
the exponent picks up twice the bit on \(w_i\), as required.

Here is the calculation modulo eight. Write \(A\equiv_* B\)
for equality modulo \(4I\). For a basis change \(M\) carrying
index \(i\) to \(j'\), with determinant \(\chi\),
\[
 \operatorname{Ad}(M)N_i\equiv_*
      \chi N_{j'}+d^*_{j'}L_{j'}',\qquad
 \operatorname{Ad}(M)L_i'\equiv_* L_{j'}'.
\]
For the first identity write the transported column as \(P_{j'}+2V\)
and expand its outer product times \(J\). Parallel \(V\bmod2\)
gives zero correction modulo \(4I\), by odd squares modulo eight.
Changing \(V\) by twice a column changes only a scalar \(4I\).
For an independent column use \(V=(0,1),(1,0),(1,0)\) at
indices \(1,2,3\), respectively. The three differences have
off-diagonal entries \((0,4),(4,0),(0,0)\) and diagonals
\(2,-2\) up to \(4I\). These are \(L_{j'}'\), unchanged
modulo \(4I\) by an odd multiple. The second identity follows by
doubling and summing. The offset bit is exactly independence by
(17). Now compose \(k\) with multiplier \(\chi\), and \(f\)
with the extra \(d^*_{j'}\bar k_i\) of (17). This proves (5).
The same calculation applies to transitions of bases and radicals,
as in (17), with the fourth-root choice there induced by the
eighth root and a square root of \(w\). Thus changing frames adds
a coboundary modulo \(4I\). The construction is unramified outside
the same support by (17).

Identify \(\mathfrak{sl}_2(\mathbb F_2)/\langle I\rangle\)
with even triples by adding the coordinate sum to each coordinate.
Then \((X-X_*)/4\) gives a permutation cocycle \(R\) in this plane.
All readings used below are invariant under the frame coboundaries.
Indeed a remaining nontraceless binary change at \(4t\) contributes
only a scalar beyond a traceless coboundary since \(C\) has trace
one and is carried to \(C\) or \(C+I\).

On transpositions the trace difference divided by four reads the
exchanged sum of \(R\), equal to its fixed-index bit. On rotations
the sum of \(R\) is zero, so insert zeros there, without using (5)
to predict a scalar trace. In detector order this gives
\[
               00000001111110 .
\]
At 31 use a Frobenius fixing a square root of \(\delta\).
On the exchanged orbit reduce \(-v/(-31)\) as in (17) and
\(w/\delta\) by taking half the coefficient of \(o\) in \(w\).
Indeed the constant after setting \(o=1/2\) vanishes on that orbit
modulo 31 and has valuation at least two. The two auxiliary bits
sum to one by the nonsquare test in the
[transposition calculation](HECKE_BIANCHI_RECIPROCITY.md#the-transpositions).
The extra trace bit required at 31 is one.
Applying the thirteen-row matrix to the padded list gives
\[
                     011\mid00\mid01\mid011\mid011 .           \tag{6}
\]
On inertia above 31 the exchanged exponents are both four,
the simple one zero and the auxiliary signs trivial. Thus the
first two entries cancel the nonscalar inertia and the third
gives the correct Frobenius trace. At 431 use the paired radicals
of (17). On inertia the only possible exponent is at the simple
root from the valuation of \(w\), multiplying \(N_1\), and the
auxiliary signs are zero. The two tame traces therefore pass by
(6). The quotient signs still depend on the scalar.

At two the minors reduce to checking the bottom row of
\(5X(\Phi)-\alpha_t I\) modulo four, where \(\alpha_t=5,3\)
is the coefficient of \(t\) in the mark. Indeed \(J'\) is a
multiple of \(t\) and the constant part of \(H\) is
\(\operatorname{diag}(-2,0)\) in the diagonal frame.
In the [linear frame](HECKE_BIANCHI_CUBIC.md#computing-the-dyadic-matrices)
before the shear, (17) gives \(X(\Phi)=2N_1+3N_2+3N_3+2N_{1+e}\)
modulo four. The row vanishes as required. Equivalently compute
before the shear, whose only possible additional factor is a
multiple of four times that bottom row.

For \(\sigma\), in the same frame the auxiliary bits are \(110\)
by the [dyadic radical calculation](HECKE_BIANCHI_RECIPROCITY.md#the-absolute-local-values).
The exponents in (5) are \(0,2+4(1-e),0\). To check them write
\(-v_i=(-1)^s5^l c_i^4\) with pairs
\((s,l)=(0,2),(1,3),(0,3)\), using the square roots
\(j^s g_5^l c_i^2\). For \(-v_iw_i^2\) replace \(l\) by
\(n\) with the residual unit \(1\bmod32\), hence an eighth power.
The fourth power of the eighth root has to be the indicated square
root times \(w_i\). The sign adjustment is read by \(w_i\bmod4\)
since \(5^{(l-n)/2}\equiv1\bmod4\). It adds four to the exponent
exactly for \(w_i\equiv3\bmod4\). The sign factor \((-1)^s\)
contributes \(2s\). Thus adding (6) to (5) gives
\((6+4(1-e))N_2+4I\bmod8\) up to the unknown scalar \(4I\).
This is projectively the required coefficient by (1), since
\(X(\tau)=3N_2+2(1-e)\bar N_2\bmod4\) in (17).
This leaves one scalar reading at each dyadic place.

### Pairing the remaining readings

Conjugate the field and send \(t\) to \(-t\).
On the fourteen detectors the sums of the two original \(t\)
coefficients are four times \(00000110000000\).
This uses also \(71_{45}\), with coefficient four. In particular
the lower traces agree after the change, and the conjugate marks
are exactly the original ones. The two prescribed sign lists
differ by \(4t\) at both places. The linear matrix gives
\(000\mid01\mid01\mid000\mid000\), exactly those changes of signs
and no change on the dyadic triples. Thus the two sign defects agree
and the two dyadic scalar defects agree. The two inertia entries
at 31 already agree by scalarity. This proves the claimed form.

Finally the [mod-four result](HECKE_BIANCHI_RECIPROCITY.md)
puts the integral obstruction in \(4L\). The new length-eight
test kills the \(4e_6\) coordinate modulo \(J_2\), since \(4e_4\)
maps to zero and \(4e_6\) to \(4t\). This leaves length at most
\(8+1=9\). The dual numbers read precisely the other coordinate.
The largest marked quotient criterion proves the assertion. \(\square\)

## Replay and remaining work

From the [replay directory](hecke-slice-profiles/replay/check_bianchi_eight.py)
with the [symbol prerequisites](hecke-slice-profiles/replay/check_bianchi_31.py)
run

    OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_eight.py

The checker uses Sage 10.9 and PARI/GP 2.15.4. It rebuilds the symbol
action, checks the Smith products, the three norms and support,
the traces and the indicated local calculations. It uses 180 binary
digits at two and 80 digits at 431. At 431 only valuations and
nonzero leading residues are used. As negative controls, increasing
the first numerator in (2) by one, adding four to Smith coordinate
five at \(5_2\) or to coordinate four at \(7_3\), and adding one to
coordinate one at \(101_{38}\) each failed a corresponding check.
The cocycle laws, local interpretations and obstruction argument are
written proofs. The scalar discrepancy of (5) must still be integrated
and evaluated at inertia above 31, one level Frobenius and one dyadic
generator above 5. The higher integral layers and the derived action
remain open.
