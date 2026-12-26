# Matching the two scalar edges in partial degrees (16,24)

**Theorem PlanarTwoRootLaurentExclusion.**
A noninvertible characteristic-zero planar Keller pair of partial
degrees \(16,24\) cannot have a common leading factor with exactly
two geometric roots. Consequently in the
[leading-root theorem](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md)
the even degree \(r\) of the squarefree factor is at least four.
The geometric degree is a multiple of \(42\) at least \(84\).

**Corollary PlanarPartialTwentyFourCutoffThreeThirtySix.**
A planar Keller pair in characteristic zero of common partial degree
at most \(24\) in one variable is invertible when every member
of partial degree \(24\) has leading-coefficient degree below
\(336\) in the other variable. The same condition using differential
order gives generation for a pair in the first Weyl algebra with
nonzero scalar commutator.

The obstruction comes from comparing the two local scalar systems
on a single double cover. The Laurent expansions at its two ends
have the same constant coefficient. Matching this coefficient of
the first output already forces an involution with a fixed critical
point. This uses both ends even though the residue interpolation
condition alone is empty for two roots.

## A Laurent variable for the two roots

Work over an algebraically closed field, with descent of invertibility
as in the leading-root theorem. Normalize \(A(y)=y^2-1\) by affine
change and rescale the outputs. Thus \(P,Q\) have leading terms in
\(x\) equal to \(x^{16}A^{56},x^{24}A^{84}\). Let \(\kappa=J(P,Q)\).
Use the local coordinates \(u=A,\ t=xA^4\) and nonzero constants
\(C_+,C_-\) of the [compatibility proposition](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots),
at \(y=1,-1\), respectively. In particular \(C_+^5=-C_-^5\).

Take the polynomial chart at \(y=\infty\) of that theorem,
\(x=v^7 Z+g(v),\ v=1/y\). Choose \(H(y)\) to agree in degrees
at least two with the Laurent polynomial \(A(y)^4g(1/y)\),
and choose its linear and constant terms so \(H(\pm1)=C_\pm\).
Set
\[
 y=\frac{1+T^2}{1-T^2},\qquad S=\frac{2T}{1-T^2},\qquad
 S^2=A(y),\qquad x=\frac{H(y)+S z}{S^8}.
\]
Denote the two substituted outputs by \(P,Q\) again.
They belong to \(K[T,T^{-1},z]\). Indeed the only other possible
poles occur at \(T=\pm1\), where
\(H-A^4g=O(y)\), \(S=O(y)\), so \(Z=y^7(x-g)\) is bounded
coefficientwise in \(z\). The polynomial chart applies.
The Jacobian and symmetry are
\[
 J_{z,T}(P,Q)=\frac{\kappa}{32}T^{-6}(1-T^2)^5,\qquad
 (P,Q)(-z,-T)=(P,Q)(z,T).
\]

Write \(h=T\) at zero and \(h=1/T\) at infinity.
In both coordinates \(J_{z,h}\) has the same displayed formula
with \(T\) replaced by \(h\). Put \(\alpha=C_+/2\) at zero and
\(\beta=-C_-/2\) at infinity, so \(\alpha^5=\beta^5\).
For a statement at either end write \(\gamma=\alpha\) or \(\beta\).
We have \(S=\pm 2h+O(h^3)\) and
\((t-C_\pm)/S=z+O(h)\). Use \(S\) as the chosen square root of
\(u\). The scalar terms at each end are
\[
       P=\gamma^2 h^{-2}p(z)+O(h^{-1}),\qquad
       Q=\gamma^3 h^{-3}q(z)+O(h^{-2}),
\]
with \(p,q\) monic even and odd polynomials of degrees \(14,21\).
Their scalar \(K_0=2p q'-3p'q=\kappa/(32\gamma^5)\)
is the same nonzero constant at both ends.

More precisely the coefficients of \(h^i\) have \(z\)-degrees
at most \(16-|i|,24-|i|\) for \(P,Q\) in their respective
ranges \([-2,2],[-3,3]\), and parity \(i\bmod 2\).
Indeed \(S^{16}P,S^{24}Q\) before \(t=H+Sz\) are regular polynomials
in \(t\) at each end by the primitive face. Each power of \(z\)
costs one power of \(S\). The leading terms in \(z\) are \(z^{16}\)
and \(z^{24}\) by normalization. The coefficient of \(z^{15}\)
in \(P\) begins with \(2\gamma/h\), since the reduction of
\(S^{16}P\) is \(t^2(t-C_\pm)^{14}\), and substituting
\(H+Sz\) gives coefficient \(16C_\pm-14C_\pm=2C_\pm\)
after removing \(S^{15}\).

## Two correction equations

Let \(w=h/\gamma\) at the chosen end. Then
\[
 \begin{aligned}
 P&=w^{-2}p+w^{-1}U+V+O(w),\\
 Q&=w^{-3}q+w^{-2}U_*+w^{-1}V_*+O(1),\\
 J_{z,w}(P,Q)&=K_0 w^{-6}(1-\gamma^2 w^2)^5.
 \end{aligned}
\]
In particular \(V\) is the same at both ends, with leading term
\(z^{16}\). Also \([z^{15}]U=2\).
The following formulas give all possibilities for \(U,V\).
There are scalars \(b,l,c\) such that, writing
\[
            v=\frac{2}{13}z^2+b,\qquad
            \eta=-\frac4{39}z^3+l z ,
\]
we have
\[
 \begin{aligned}
 U&=v p'-v'p/2,\\
 V&=\tfrac12(v U'-v'U/4)
        +\eta p'-\tfrac23(\eta'+5\gamma^2)p+c .
 \end{aligned}                                                    \tag{1}
\]

Here is the kernel calculation for completeness. At order \(k=1,2\)
the differences \(X,Y\) between two solutions with the same earlier
terms satisfy
\[
      (k-3)p'Y-3qX'+2pY'-(k-2)q'X=0 .
\]
With \(R=pY-3qX/2\), this gives
\(R'=(5-k)(p'Y-q'X)/2\). Solving using \(K_0\ne0\) yields
\[
 X=Bp'-\frac{2}{5-k}B'p,\qquad
 Y=Bq'-\frac{3}{5-k}B'q,\qquad B=2R/K_0 .
\]
The bounds on \(X,Y\) are \(14+k,21+k\).
If \(\deg B>k+1\), comparison in \(X\) forces
\(\deg B=7(5-k)\). For \(k=1\) subtract a multiple of \(p^2\)
from \(B\) to remove that degree. This changes only \(Y\) by
a multiple of \(p\). For \(k=2\) subtract a multiple of \(q\),
changing only \(X\) by a constant. In either case the same
comparison now gives \(\deg B\le k+1\). Its parity is \(k+1\bmod2\).
At order one, where the inhomogeneous term vanishes, this gives
\(B=v\) by \([z^{15}]U=2\). We can subtract a scalar multiple
of \(P\) from \(Q\) locally to remove the extra multiple of \(p\)
in \(U_*\). This leaves \(P\), including the common \(V\), unchanged.

To verify a particular second-order solution, act on the two
leading terms by \(1+D_1+D_1^2/2+D_2\), where
\[
 D_1=w v\partial_z+w^2(v'/4)\partial_w,\qquad
 D_2=w^2\eta\partial_z+w^3(\eta'+5\gamma^2)\partial_w/3 .
\]
This is the expansion of a formal change of variables to relative
order two. The divergences with respect to \(w^{-6}dz\wedge dw\)
are \(0,-5\gamma^2w^2\), so the bracket has the required two
corrections. Equivalently, apply the product rule for the Lie
derivative of that volume form twice. This gives (1) with \(c=0\).
The kernel calculation permits all odd \(\eta\) of degree at most
three and the additive \(c\). Comparing \(z^{16}\) gives
\(1=29/13+12[z^3]\eta\), hence the stated cubic coefficient.

## Matching the middle coefficient

Use the [five-class scalar theorem](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#the-five-covers-and-the-laurent-bands).
Normalize a representative of each class by
\[
  p_i(z)=E_i(z^2),\qquad q_i(z)=z F_i(z^2)/f_i,\qquad
  f_i=[t^{10}] F_i,\qquad
  H(E_i,F_i)=E_i F_i+2tE_i F_i'-3t E_i' F_i=1,
\]
where \(E_i\) is monic of degree seven with coefficient of
\(t^6\) equal to one. The scalar is \(2/f_i\).
The finite calculation below verifies that this gauge occurs for
all five classes. A nonzero \(t^6\) coefficient fixes the rescaling
of the argument uniquely.

By scaling \(z\) and restoring monicity of \(P,Q\) in \(z\),
we may use one of these representatives at zero.
Under \(z\mapsto \lambda z\), with outputs divided by
\(\lambda^{16},\lambda^{24}\), the two constants \(\alpha,\beta\)
are divided by \(\lambda\), so their fifth powers remain equal.
At infinity the pair is a rescaling of class \(j\), with
\[
       p_*(z)=\delta^7 E_j(z^2/\delta),\qquad
       q_*(z)=\delta^{10} z F_j(z^2/\delta)/f_j,\qquad
       \delta^{17}= f_j/f_i .
\]
The last equation is equality of the two scalar brackets.
Set \(\psi=\beta^2/\alpha^2\), so \(\psi^5=1\).

Extract the seven coefficients of \(z^2,z^4,\ldots,z^{14}\)
from the second line of (1). In this order they form
\[
                 L_0+bL_1+b^2 L_2+l L_3+\gamma^2 L_4 .
\]
Write \(L\) for these columns at \(p_i\) and \(R\) for the columns
at \(p_*\). Since \(V\) agrees, the matrix
\[
                N=[L_1,L_2,L_3,R_1,R_2,R_3,L_4-\psi R_4]
\]
takes \((b,b^2,l,-\tilde b,-\tilde b^2,-\tilde l,\alpha^2)\)
to \(R_0-L_0\), using tildes for infinity.
Let \(\Delta=\det N\) and let \(\Delta_1,\Delta_2\) replace the
first, respectively second, column by the right side before
taking the determinant. A necessary condition is
\(\Delta_1^2-\Delta_2\Delta=0\) by the adjugate identity.

The [finite checker](verify_two_root_laurent_matching.py) proves
that this condition is impossible unless \(i=j,\delta=1\).
Here are the exact scope and lifting argument.

1. Work modulo the prime \(4021\). The five pairs of coefficient
   lists in `DATA` satisfy \(H(E,F)=1\) and \(f_i\ne0\).
   The Jacobian of the seventeen coefficient equations in degrees
   \(0,\ldots,16\), with variables \(E_0,\ldots,E_5,F_0,\ldots,F_{10}\),
   has determinants \(1143,3403,615,1197,221\), respectively.
   The degree-17 coefficient cancels identically.
   Each simple point lifts by solving the same invertible linear
   system successively for the next digit. Their \(E\)'s are
   distinct in the fixed gauge. Thus these are representatives
   of all five characteristic-zero classes. The finite class
   count applies over any algebraically closed characteristic-zero
   field by embedding the finitely generated field of any proposed
   extra finite collection of solutions into \(\mathbb C\).
2. In each of the 25 ordered pairs of lifts take
   \(D=\delta^{17}-f_j/f_i\), dividing by \(\delta-1\) when
   \(i=j\). For all five fifth roots \(\psi\) the reductions of
   both \(\Delta\) and \(\Delta_1^2-\Delta_2\Delta\)
   have gcd one with \(D\). The checker constructs the columns
   by applying (1) to each even monomial and computes determinants
   by cofactor expansion over the finite-field polynomial ring.
   This checks 125 polynomial tests, including non-rational roots
   of \(D\) over the residue field. Every characteristic-zero
   choice can be viewed over an algebraic closure of the local
   field, since the finite normalized solution set is algebraic
   over \(\mathbb Q\). The scale and fifth root are integral units
   there. The reduced polynomial tests therefore exclude every
   such choice. This only reduces necessary identities in the
   normalized leading data. It requires no integrality of \(b,l\)
   or of the two Keller polynomials.
3. For the omitted diagonal \(i=j,\delta=1\), the four columns
   \(L_1,L_2,L_3,L_4\) have rank four for each of the five points
   modulo \(4021\), hence in characteristic zero.
   Equality of \(V\) forces \(b=\tilde b\) and
   \(\alpha^2=\beta^2\). Since the fifth powers agree,
   \(\alpha=\beta\).

Now \(p\) and \(U\) agree at the two ends by (1).
The whole Laurent polynomial \(P\) is invariant under
\(T\mapsto 1/T\), since the only nonconstant powers are
\(\pm1,\pm2\) with matching coefficients \(\alpha U,\alpha^2 p\).
Together with simultaneous negation this gives the symmetry
\((z,T)\mapsto(-z,-1/T)\). At \(z=0,\ T^2=-1\) its derivative
is minus the identity, so \(dP=0\), contradicting the nonzero
Jacobian there. This proves the theorem.

The cutoff follows from the [cap-24 reduction and transfer](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree)
since the leading-coefficient degree of the order-24 member
is \(84r\). The least remaining count is four. The Laurent
comparison used the rational double cover for exactly two roots.
For larger even counts \(S^2=A(y)\) has positive genus.

## Replay

From this directory run
`python3 verify_two_root_laurent_matching.py`
with Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0.
The internal replay verified the five lifts, five ranks and
125 polynomial tests. The inputs are the small modular pairs
in the checker, verified there by substitution. They can be
obtained by reducing the leading equations in the earlier Laurent
calculation and rescaling each class to the \(t^6\) gauge.
No lower coefficient archive is needed for this comparison.
