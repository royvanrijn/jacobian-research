# A polynomial dual for several poles with zero residues

A local primitive at each pole of the time form can be tested against
the **same holomorphic differential**. In the following family the
local contributions are equal and nonzero. The argument does not use
an automorphism of the curve. It allows arbitrary additive deformations
in one variable on the generic level, even ones that break the visible
root of unity action.

## The family

**Theorem PlaneMultiplePolePeriods.**
Choose an even integer \(r\ge2\),
put \(b=r+1,\ N=2r+1\), and take an integer \(a\) with \(2a>b\)
and \(b\nmid 2a\). Write
\[
  h=\gcd(b,2a),\qquad e=b/h,\qquad
  w=x^{2a}(1+x^a y),\qquad
  P=\frac{w^r(w-1)^b}{x^{aN}}+\frac{1-(N/b)w}{x^a}+f(x),
       \qquad f\in\mathbb C[x].
\]
Then \(P\) is a polynomial with geometrically irreducible generic
level. On its smooth complete generic curve write
\(dP\wedge\omega=dx\wedge dy\) for the time differential. The
\(2a-1\) differentials
\[
              \alpha_j=x^j\omega,\qquad 0\le j\le 2a-2
\]
all have zero residues and have linearly independent de Rham classes
over the algebraic closure of the level field. For
\[
                       m_j=(2a-b(1+j))/h
\]
none of these integers is zero. When \(m_j>0\), the differential has
exactly \(h\) poles, each of order \(1+m_j\). Otherwise it is
holomorphic. Consequently \(J(P,Q)=G(x)\) is impossible for a
polynomial \(Q\) and a nonzero polynomial \(G\) of degree at most
\(2a-2\).

For constant \(f\) the polynomial is a submersion with every fibre
irreducible. On its generic curve all residues of \(y\,dx\) vanish
as well. The independence assertion concerns the generic curve, or
equivalently the calculation below on general complex levels. It is
not asserted on all special levels.

For example \(r=8,\ a=30\) gives 59 independent classes and three
poles of order 18 for \(\omega\). Replacing \(a\) by \(30+9k\) for
\(k\ge0\) keeps three poles and increases their order by \(6k\).
The number of poles is also unbounded. For any odd \(h_0\ge3\),
take \(b=3h_0,\ a=2h_0\), giving \(h=h_0\).

### The affine part

The numerator after factoring \(x^{-a}\) from the first two terms is
\((1+x^a y)^r(w-1)^b+1-(N/b)w\), divisible by \(x^a\) since \(b\)
is odd. Thus \(P(0,y)=-ry+f(0)\). This gives a smooth rational
point on the integral generic curve over \(\mathbb C(t)\). Indeed
its affine ring is a localization of the plane ring. Smoothness of
the whole generic affine curve follows since any curve of critical
points has constant \(P\), by restriction of the differential, and
there are only finitely many components of the critical locus.
The generic curve is geometrically irreducible. For instance, its
geometric components are transitively permuted by Galois, by
irreducibility before base change. They are disjoint by smoothness
and one contains the rational point, so there is just one.

For \(x\ne0\) use
\[
 z=x^{-a},\quad U=w/x^a,\quad V=U-z,\quad
 H(U,V)=U^r V^b-(r/b)U-V,\quad F(U,z)=H(U,U-z).
\]
Then \(P=H+f(x)\), \(U_y=x^{2a}\), and
\[
             \omega=-x^{-2a}\,dx/F_U .
\]
The equation \(F(U,z)=t-f(x)\) is monic of degree \(N\) in \(U\).
Thus the only possible missing points of the affine curve lie above
\(x=0,\infty\).

For constant \(f\) the critical equations for \(H\) require
\(U^{r-1}V^b=U^r V^{b-1}=1/b\), so \(U=V\), excluded here.
We give details of irreducibility on special levels too. Translate
the constant away. The Newton polygon of \(H-t\) at \(t=0\) is a
triangle with a primitive side. Since factor polygons add, a
nontrivial two-dimensional summand needs all three directions and
would consume the whole primitive side. A segment summand needs
parallel opposite edges, absent here. A point summand could only be
a monomial and neither variable divides \(H-t\). For \(t\ne0\)
the oriented sides are
\[
       (1,0),\quad(r-1,b),\quad(-r,1-b),\quad(0,-1).
\]
The two unit sides must go intact to summands, and a polygon using
only the two oblique directions cannot close. A nontrivial splitting
therefore requires a summand containing the first side but not the
last. If its fractions of the two oblique sides are \(p,q\), closure
gives \(1+(r-1)p-rq=0,\ bp=(b-1)q\). Thus \(bp=b(b-1)/(N-1)
=(r+1)/2\), not an integer. The polygon rule follows by multiplying
initial forms in each direction.

On \(z=0\), \(F(U,0)=U^N-(N/b)U\) has simple critical points with
distinct critical values. For each \(t\) some root of \(F(U,0)=t\)
is simple. There \(z\) has order one on the base curve. Adjoining
\(x^{-1}\) with \((x^{-1})^a=z\) has degree \(a\) by Eisenstein.
On \(z\ne0\) the resulting ring is free over the base ring and
embeds in this extension field. No component is supported on \(x=0\),
proving the assertion for all levels when \(f\) is constant.

### Orders at the two ends of the projection

Work now on the generic level with arbitrary \(f\). At \(x=\infty\)
put \(L=\deg f\) for nonconstant \(f\), and \(L=0\) otherwise. With
\(U=x^{L/N}u\), dividing the equation by \(x^L\) gives a limiting
polynomial with simple nonzero roots. For \(L>0\) it is
\(u^N+\operatorname{lc} f\), and for \(L=0\) use the generic value
of \(t\). Hence \(U\) has growth \(x^{L/N}\), \(w\) has growth
\(x^{a+L/N}\), and \(F_U\) has growth \(x^{(N-1)L/N}\), each up to
a unit. In particular \(\alpha_j\) is regular there. A coefficient
of \(dx\) of growth at most \(x^{-2}\) suffices even with ramification.

At \(x=0\) the equation becomes
\[
 w^r(w-1)^b+x^{2ar}\big(1-(N/b)w+x^a(f(x)-t)\big)=0.              \tag{1}
\]
Above \(w=0\), set \(w=x^{2a}v\). The initial equation \(v^r=1\)
gives \(r\) distinct branches with parameter \(x\), on each of which
\(P_y\) is a unit. Indeed (1) divided by \(x^{2ar}\) has unit
\(v\)-derivative and equals \(x^a(P-t)\) with \(v=1+x^a y\).
All \(\alpha_j\) are regular there. For constant \(f\) the expansions
of \(v\) are in powers of \(x^a\), so \(y=x^{-a}(v-1)\) has no
\(x^{-1}\) coefficient since \(a\ge2\).

Above \(w=1\) put \(x=s^e,\ w=1+s^u v,\ u=2ar/h\).
Since \(\gcd(b,r)=1\), \(\gcd(u,e)=1\). The \(b\) distinct roots
\(v_0^b=r/b\) of the initial equation lift uniquely, in series with
exponents in the semigroup generated by \(u\) and \(e\), with no
positive exponent below \(\min(u,ae)\). This follows by the implicit
equation after dividing (1) by \(s^{bu}\). The corrections involve
\(s^u,\ s^{ae}(f(s^e)-t)\). Rotations of \(s\) permute the roots
in orbits of size \(e\). This gives \(h\) branches and with the
previous \(r\) branches accounts for all \(N\) sheets.

Write \(\mu=m_0=(2a-b)/h\). On one of these branches the leading
terms are
\[
 \begin{split}
 P_y&\sim b v_0^{b-1}s^{2ae-u},\\
 \alpha_j &\sim -\frac{e}{b v_0^{b-1}}s^{-m_j-1}\,ds .
 \end{split}                                                       \tag{2}
\]
Indeed the derivative from the first term of \(P\) is
\(x^{3a-aN} w^{r-1}(w-1)^{b-1}(Nw-r)\), and the other derivative
is \(-(N/b)x^{2a}\). The relative corrections in (2) start no
earlier than \(\min(u,ae)>\mu\). This proves the zero residues and
the pole assertions, since \(b\nmid 2a\).

For constant \(f\), \(y\,dx\) is regular above \(x=\infty\) since
\(y=x^{-2a}U-x^{-a}\). Above \(w=1\) a residue in
\(y=x^{-3a}w-x^{-a}\) would require
\(e(3a-1)=i u+je\) with \(i\ge1,\ j\ge0\), from the nonconstant
part of \(w\). This forces \(e\mid i\) and \(3a-1\ge u\), whereas
\(h\) is a proper divisor of the odd number \(b\), so
\(u=2ar/h\ge6ar/(r+1)>3a-1\). The other branches were checked above.

### The polynomial tests

For \(m_j>0\) use the polynomial
\[
       M_j=x^{2a-2-j}(1+x^a y)^{r-1}(w-1)^{r-1},
                          \qquad \gamma_j=M_j\omega .
\]
This test is holomorphic on the completion. At \(w=0\) above zero
use the preceding unit calculation. At \(x=\infty\) the coefficient
of \(dx\) in \(\gamma_j\) grows as \(x^{-2-j-2L/N}\), since
\(1+x^a y=w/x^{2a}\). At a pole branch above \(w=1\),
\[
       M_j\sim v_0^{r-1}s^{\mu+m_j},\qquad
       \gamma_j\sim-\frac{e}{b v_0}s^{m_j-1}\,ds .
\]
For the order identity use
\(e(2a-2-j)+(r-1)(u-2ae)=\mu+m_j\).

In a nonzero linear combination take the **smallest** index \(j\)
with nonzero coefficient, and scale it to one. If \(m_j<0\), the
combination is a nonzero holomorphic differential, since \(x\) is
nonconstant. Otherwise pair it with \(\gamma_j\). Only the term of
index \(j\) contributes at each pole. Its local primitive starts with
\(e s^{-m_j}/(b v_0^{b-1}m_j)\). The resulting residue is
\[
           -\frac{e^2}{b^2 m_j v_0^b}
             =-\frac{e^2}{br m_j}.
\]
It is independent of the branch. All other points contribute zero.
If a rational primitive existed, its product with \(\gamma_j\) would
therefore have total residue \(-he^2/(brm_j)\ne0\), impossible.
This proves independence. For \(r=8,\ a=30,\ j=0\) the sum is
\(-3/136\).

The source line \(x=0\) has affine linear restriction, so the
[one-line theorem](../../hessian/hc4-triangular-graphs/sources/gwozdziewicz-alg-geom-9305008v1.pdf)
already precludes a Keller counterexample in this family. The period
argument rules out the full stated space of weighted equations and
exhibits explicit separating differentials. No assertion of
submersivity for arbitrary nonconstant \(f\) is needed.

## One period can be constant

Take \(f=0\) and any \(v_0\ne1\) with \(v_0^r=1\) over \(w=0\).
The polynomial weight \(G=-P_y x^{a-1}y\) has
\[
            G\omega=x^{a-1}y\,dx=(v-1)\,dx/x
\]
there. The residue on this marked branch is the nonzero constant
\(v_0-1\) throughout the ordinary base. Its successive derivatives
after the first coefficient are all zero. Thus in
[the series construction](PLANE_BOUNDARY_DUAL.md#a-functional-on-the-twisted-quotient-from-one-ordinary-level)
this individual coordinate is rational and disappears, although the
class is nonzero. This is a control for the lift of general weights.
The time differential itself has zero residues.
