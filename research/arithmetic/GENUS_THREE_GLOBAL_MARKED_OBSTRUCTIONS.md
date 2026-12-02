# Global marked torsion: exact arithmetic and restricted obstructions

The [HG22](GENUS_THREE_HG21_LOCAL_MARKED_SOLVABILITY.md) local marked
solutions do not yet give a rational point of the
[HG21 intersection](GENUS_THREE_CUBIC_GLOBAL_INTERSECTION.md). This note
settles the exact arithmetic of its fixed simple Mestre comparison curve,
rules out all its quadratic twists as solutions of the maximal rational
three-torsion problem, and excludes lines and conics through the original
seed in one fixed-mark chart. A different two-mark construction reduces a
third norm identity to four explicit rational equations.

None of these results supplies a geometrically simple genus-three
hyperelliptic Jacobian with exact rational torsion \(C_3^3\) over
\(\mathbb Q\). That global existence problem and the HG21 rational
intersection remain open.

## HG23a. Exact arithmetic over the cyclotomic quadratic field

Use the fixed HG21 circle-node cubic, with \(m=55/343\):
\[
\begin{split}
r(X,T)={}&(m-1)X^3+
 \bigl((T^2-2T+4)/3-m\bigr)X^2\\
 &+(1-m)TX+mT-(T+2)^3/27.
\end{split}
\]
Put
\[
\Delta=\operatorname{disc}_X r,\qquad
 F_0=16\Delta/(T-1)^2,\quad \lambda=8/27,\quad F=F_0/\lambda^2.
\]
Then \(F\) is monic, squarefree and of degree seven. Let
\(C_0:Y^2=F(T)\), \(J_0=\operatorname{Jac}(C_0)\),
\(W=\infty\), and \(K=\mathbb Q(z)\), \(z^2=-3\).
The octic \(B\) of HG21 is isomorphic to this curve over \(\mathbb Q\).

**Theorem HG23a.** The Jacobian \(J_0\) is geometrically simple and
\[
 J_0(K)_{\rm tors}\simeq C_3^3,\qquad
 J_0(\mathbb Q)_{\rm tors}\simeq C_3^2,\qquad
 J_0^{(-3)}(\mathbb Q)_{\rm tors}\simeq C_3.
 \tag{1}
\]
There is a basis \(R_1,R_2,A\) of the first group in which the
nontrivial automorphism of \(K/\mathbb Q\) acts by
\(\operatorname{diag}(1,1,-1)\). This subgroup is isotropic for the
Weil pairing on \(J_0[3]\). In addition,
\(\operatorname{rank}J_0(\mathbb Q)\ge1\); no exact rank is asserted.

### The two rational classes and the quadratic class

Reuse the three pairs \((A_i,B_i)\) of HG21, equation (3), numbered
\(i=0,1,2\). Their exact coefficients are retained once, in the
function visible_sections of the
[HG21 checker](verify_genus_three_cubic_global_intersection.py).
They satisfy
\[
 B_i^2-F_0=(T-1)A_i^3,\qquad B_i(1)=s=663552/117649.
 \tag{2}
\]
Let \(D_i\) be the degree-three divisor \(A_i=0,\ Y=B_i/\lambda\).
HG21's divisor calculation gives
\[
 3[D_i-3W]=-[P_+-W],\qquad P_+=(1,s/\lambda).
 \tag{3}
\]
Consequently \(R_1=[D_1-D_0]\) and \(R_2=[D_2-D_0]\) are
rational classes killed by three.

Write \(r=aX^3+bX^2+cX+d\), and form the Cardano invariants
\[
 U=b^2-3ac,\qquad V=2b^3-9abc+27a^2d.
\]
The polynomial identity
\[
                V^2+27a^2\Delta=4U^3
\]
is verified by exact expansion. Thus, with
\[
             e=z(2a/9)(T-1),
\qquad V^2-F e^2=4U^3.                                \tag{4}
\]
Here \(U\) has degree four, \(V\) degree six, and
\(\gcd(U,V(T-1))=1\); \(U\) is squarefree. The function
\(h=V+eY\) has pole order twelve at \(W\). The other norm
factor does not vanish at a zero of \(h\) above \(U=0\), so
\[
                  \operatorname{div}(h)=3D_U-12W.
\]
It defines \(A=[D_U-4W]\in J_0(K)[3]\). Conjugation sends
\(h\) to \(V-eY\); since their product is \(4U^3\),
it sends \(A\) to \(-A\). The exact checker verifies the norm,
coprimality, these divisor classes by Mumford reduction, and their
27 distinct combinations over \(K\), also independently modulo 13.
In particular \(A\ne0\) and it is not rational over \(\mathbb Q\).
No approximate reconstruction is a proof input.

### Full torsion bound and descent

HG21 already proves absolute simplicity using good reduction at 13.
Its exact Frobenius polynomials at 13 and 17 give
\[
 \#J_0(\mathbb F_{13})=2943,\qquad
 \#J_0(\mathbb F_{17^2})=P_{17}(1)P_{17}(-1)=23887872.
\]
The prime 13 splits in \(K\) and 17 is inert. These are therefore
orders at two good primes of \(K\), and their gcd is 27.
Also \(13\nmid23887872\) and \(17\nmid2943\), so each prime's
own-primary torsion is bounded using the other prime. The usual
prime-to-residue-characteristic reduction injection proves
\(\#J_0(K)_{\rm tors}\mid27\). The 27 constructed classes prove
equality and elementary exponent. Taking the two eigenspaces of
conjugation proves the remaining two equalities in (1), including
the full torsion assertions.

Equation (3) also proves positive rational rank. If
\(P_+-W\) were torsion, then \(D_i-3W\) would be torsion.
But the exact group in (1) is killed by three, so (3) would give
\(P_+-W=0\). A genus-three curve has no nonconstant function with
a single simple pole, so distinct points \(P_+,W\) cannot be linearly
equivalent. This contradiction proves the rank assertion.

### A direct isotropy certificate

The rational classes \(R_1,R_2\) pair trivially, since
\(\mu_3(\mathbb Q)=\{1\}\). For their pairings with \(A\), use the
principal functions
\[
 f_i=(Y-B_i/\lambda)/(Y-B_0/\lambda),\qquad h=V+eY.
\]
Their divisors are \(3(D_i-D_0)\) and \(3(D_U-4W)\).
The supports are disjoint, as checked by exact gcds. At \(W\),
\(f_i(W)=\operatorname{lc}(B_i)/\operatorname{lc}(B_0)\).
Evaluation over a finite divisor is a resultant with its monic
abscissa polynomial. These evaluations give, for \(i=1,2\),
\[
       \frac{f_i(D_U)}{f_i(W)^4}
                 \frac{h(D_0)}{h(D_i)}=1.               \tag{5}
\]
The checker verifies (5) exactly over \(K\), and modulo 13.
There is no shared-support sign in (5). Hence
\(\langle R_1,R_2,A\rangle\) is a maximal isotropic subgroup.
This proof does not depend on HG22's pairing calculation.

## HG23b. All quadratic twists of this curve are excluded

**Corollary HG23b.** For a rational squareclass \(d\), let
\(J_0^{(d)}\) be the Jacobian of \(dY^2=F(T)\). Then
\[
\dim_{\mathbb F_3}J_0^{(d)}(\mathbb Q)[3]=
\begin{cases}
2,&d=1,\\
1,&d=-3,\\
0,&d\ne1,-3.
\end{cases}                                             \tag{6}
\]
For every quadratic field \(L\ne K\),
\(J_0(L)[3]=J_0(\mathbb Q)[3]\); for \(L=K\) its dimension
is three. In particular no quadratic twist gives three rational
order-three directions.

**Proof.** Write \(\chi\) for the quadratic character of \(K\), and
let \(M=\langle R_1,R_2,A\rangle\subset V=J_0[3]\).
Theorem HG23a gives
\[
 M\simeq\mathbf1^2\oplus\chi,\qquad
 V/M\simeq M^\vee\otimes\chi
       \simeq\chi^2\oplus\mathbf1.                       \tag{7}
\]
The second isomorphism follows from maximal isotropy and the
principal Weil pairing, whose multiplier is the mod-three cyclotomic
character \(\chi\). If a character \(\chi_d\ne\mathbf1,\chi\)
had a nonzero eigenvector in \(V\), its image in \(V/M\) would be
zero by (7), and then it would be zero in \(M\) as well.
Such an eigenvector is exactly a rational three-torsion point on
the \(d\)-twist. The other cases are (1).
The plus/minus decomposition over a quadratic extension, valid
since \(2\ne0\) in \(\mathbb F_3\), proves the field statement.
This excludes a specific infinite route; it is not an obstruction
to all geometrically simple genus-three Jacobians.

## HG23c. No lines or conics in the fixed-mark seed surface

Use the rational Hermite coordinates of
[HG18](GENUS_THREE_CUBIC_MARKED_NORMS.md), fixing
\(\ell_1=(x+1)^2,\ell_2=x^2,\ell_3=(x-2)^2\).
The eighteen affine coordinates are, in each row, the four
coefficients of \(r_i\) and the two free coefficients of monic \(k_i\).
Let \(S\) be the open subset where \(c_i\ne0\), defined by the
sixteen coefficient equalities \(f_1=f_2=f_3\).
Its rational seed \(p\) is the original HG18 seed.

**Proposition HG23c.** There is no affine line or geometrically
integral plane conic through \(p\), over \(\overline{\mathbb Q}\),
contained locally in \(S\).

This refers to degree in this particular affine coordinate embedding.
It does not exclude higher-degree rational curves, curves varying
the \(\ell_i\), rational points elsewhere, or formal deformations.

**Proof.** Let \(M\) be the \(16\times18\) Jacobian of the matching
map at \(p\). Exact differentiation gives rank 16 and a two-row
kernel basis \(K_0,K_1\) whose first two columns are the identity.
Every tangent direction is \(v=K_0+uK_1\) or \(v=K_1\).
For an arc \(p+sv+s^2w\), write \(Q(v)\) for its quadratic
residual at \(w=0\). Solving using the sixteen pivot columns gives
one \(w_0(v)\) with \(Mw_0=-Q(v)\). Every possible second
coefficient is
\[
                     w=w_0+A K_0+B K_1.
\]
The cubic residual of the arc is affine linear in \(A,B\).
Let \(C(u)\) be its \(16\times3\) augmented coefficient matrix.
The first two nonzero \(3\times3\) minors have gcd 1 in
\(\mathbb Q[u]\); the checker derives them and verifies an exact
Bezout identity. Thus they have no common zero even over
\(\overline{\mathbb Q}\). For \(v=K_1\), the coefficient and
augmented ranks are respectively 2 and 3. No tangent direction
therefore permits a zero cubic residual.

A nonconstant line has third Taylor coefficient zero. A smooth
plane conic through an affine point, after a fractional linear
reparametrization removing the linear denominator term, has the form
\[
             p+\frac{sv+s^2w}{1+qs^2}.
\]
Its third coefficient is \(-qv\), killed by \(M\). Consequently
the zero cubic residual just excluded is necessary for either
kind of curve. This proves the proposition. General formal arcs
can have a third coefficient outside the tangent line; rank 16
allows it to cancel the cubic residual, consistently with HG18.

## HG23d. A good-reduction constraint at two

**Proposition HG23d.** If \(C/\mathbb F_2\) is a smooth
hyperelliptic curve of genus \(g\ge2\), then
\[
             \dim_{\mathbb F_3}\operatorname{Jac}(C)(\mathbb F_2)[3]<g.
\]
Consequently a hyperelliptic curve over \(\mathbb Q_2\) with
good curve reduction and \(g\) independent local rational
three-torsion classes cannot exist.

**Proof.** Use the Weil-pairing step of
[HG6a](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md).
Suppose the fixed space of Frobenius on \(J[3]\)
has dimension at least \(g\). Its multiplier is \(2=-1\bmod3\),
so its fixed space is isotropic and has exactly dimension \(g\).
On the quotient Frobenius acts by \(-1\). In a compatible basis
it has blocks \(\left(\begin{smallmatrix}I&B\\0&-I\end{smallmatrix}\right)\);
its square is the identity. Thus \(J(\mathbb F_4)\) contains
all \(3^{2g}\) geometric three-torsion points.

The Frobenius product formula and absolute values in
[Milne, Abelian Varieties v2.0, II Theorem 1.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
give the Weil bound \(\#J(\mathbb F_4)\le3^{2g}\), now an equality.
Each complex Frobenius eigenvalue over \(\mathbb F_4\) has
absolute value two; equality in every factor
\(|1-\alpha|\le3\) forces \(\alpha=-2\). Hence
\(\#C(\mathbb F_4)=5+4g\ge13\).
The hyperelliptic quotient is a genus-zero curve over a finite
field, hence a projective line, and its degree-two map bounds
this number by \(2\#\mathbb P^1(\mathbb F_4)=10\).
This is a contradiction.

For the local consequence, prime-to-two torsion specializes
injectively. The smooth reduction is geometrically hyperelliptic:
after a finite extension, extend the generic degree-two line
bundle over the smooth proper model. Semicontinuity gives at least
two special-fiber sections. A degree-one bundle cannot have two
sections on a positive-genus curve, so no base point occurs and
the bundle gives a degree-two map. The unique hyperelliptic
involution descends to the finite residue field. This proves the
claimed applicability to good curve reduction.

For the genus-three global target, **the curve must have bad
reduction at 2**. This says nothing by itself about good reduction
of its Jacobian: compact-type bad curve reduction is not excluded.
It also cannot be diagnosed merely by singularity of a naive
equation \(y^2=f\) in characteristic two. The genus-one exception
is real: \(y^2+y=x^3\) has three points over \(\mathbb F_2\)
and nine over \(\mathbb F_4\).

## HG23e. Four explicit remaining equations for another construction

There is an alternative small system, outside the fixed-ell seed
chart and without a claimed solution in the HG21 coefficient region.
For \(a,v\in\mathbb Q\), \(v\ne\pm1\), set
\[
\begin{split}
d&=(av+3v^2+2a+6v+3)/(v-1),\\
q_1&=t^3+at^2+(1-v^2-d)t-1,\\
q_2&=t^3+dt^2+(a+d)t-v^2,\\
H&=(v^2+v+1)(t^2+t+1)/(v+1),\\
g_1+g_2&=(q_1^2+q_1q_2+q_2^2)/H,\qquad
g_1-g_2=H(q_2-q_1).
\end{split}                                               \tag{8}
\]
The quotient is polynomial, and
\[
 N=g_1^2+q_1^3=g_2^2+q_2^3=t^2 f_{a,v}
\]
with \(f_{a,v}\) monic of degree seven.
At \(v=2\) this is exactly HG11. For smooth specializations with
the usual coprimality, the two norms give two marked classes;
their independence is an additional open-condition check,
known at the HG11 seed but not asserted for every parameter.

Seek a third monic cubic and quartic norm with the same \(\ell=t\):
\[
 q=t^3+A t^2+B t-w^2,\qquad
 g=D t^4+E t^3+L t^2-\tfrac32Bw\,t+w^3,\qquad w\ne0.
\]
Write \(N_j=[t^j]N\), and eliminate
\[
 A=(N_8-D^2)/3,\quad
 B=(N_7-3A^2-2DE)/3,\quad
 L=N_2/(2w^3)+3B^2/(8w)-3Aw/2.
\]
**Proposition HG23e.** On the chart \(v\ne\pm1,\ w\ne0\),
the full identity \(g^2+q^3=N\) is equivalent to the following
four rational equations in \(a,v,D,E,w\):
\[
\begin{split}
0={}&2Ew^3-3BwL+B^3-6ABw^2+3w^4-N_3,\\
0={}&L^2-3BwE+2Dw^3+3AB^2-3A^2w^2-6Bw^2-N_4,\\
0={}&2EL-3BwD+3A^2B+3B^2-6Aw^2-N_5,\\
0={}&E^2+2DL+A^3+6AB-3w^2-N_6.                 \tag{9}
\end{split}
\]
This follows by comparing all ten coefficients: degrees
0,1,2,7,8,9 already agree by construction. The checker verifies
the identities symbolically and tests both original rows as exact
positive controls at the HG11 seed.

Equation (9) is a reduced parameter-space problem, not an existence
theorem. The known rows already give components; exclude their
identical and sign variants, and check independence of any third
class, rather than counting a third norm as a third direction.
Neither dimension one nor genus is asserted for the residual
locus. A viable specialization must separately certify smoothness,
independence, absolute simplicity and full torsion. Membership in
HG21 would additionally require its coefficient congruences after
a suitable rational model change. Elimination attempts that did
not finish supply no emptiness or genus conclusion.

## Literature, evidence and remaining obligations

The norm construction and visible divisor relations are reused
from HG18 and HG21, and ultimately from
[Levin–Yan–Wiljanen, Section 5](sources/levin-yan-wiljanen-large-three-rank.pdf).
The Cardano identity is classical; its exact divisor calculation
above supplies the quadratic direction for this particular curve.
It is not a new general discriminant construction.
Good-reduction full-torsion bounds are as in
[Müller–Reitsma, Section 1.1](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf).
Absolute simplicity and its complete root-ratio certificate are
already HG21, using Howe–Zhu.

[Bruin–Nasserden, Corollary 2.4 and the paragraph following it,
arXiv:1705.09006v3](sources/bruin-nasserden-burkhardt-1705.09006v3.pdf)
exclude full three-torsion for genus-two Jacobians over
\(\mathbb F_4,\mathbb F_7,\mathbb F_{13}\), and note bad curve
reduction at 2 for their full-level examples over \(\mathbb Q\).
Their statement concerns genus two and a stronger prescribed
Galois module; it is not imported as a genus-three theorem.
HG23d instead proves directly the finite-field maximal-rank
obstruction for every hyperelliptic genus at least two.
Their Proposition 2.8 is a lower-genus analogue of the cubic
discriminant/étale-cover mechanism, not a genus-three module theorem.

The contributions established here are the exact arithmetic and
complete quadratic-twist exclusion for this fixed simple curve,
the complete line/conic obstruction in a specified coordinate chart,
the explicit reduction (9), and the elementary good-curve-reduction
constraint. No historical-priority claim is made. These do not resolve
the Müller–Reitsma simple exact \(C_3^3\) target over \(\mathbb Q\).

Reproduce the exact computation with SageMath 10.9:

~~~sh
sage -python research/arithmetic/verify_genus_three_global_marked_obstructions.py
sage -python research/arithmetic/verify_genus_three_cubic_global_intersection.py
sage -python research/arithmetic/verify_genus_three_hg21_local_marked.py
~~~

The first command verifies the exact number-field divisor classes,
conjugation, full torsion bounds, direct disjoint-divisor Weil
pairings, all tangent directions in HG23c, and the coefficient
equivalence (9). It reuses the HG21 finite/simplicity checker.
HG23d and the representation-theoretic implication in HG23b are
written proofs, with a genus-one computational positive control.
All three commands passed internally in the canonical checkout.
This is not independent external replay, external mathematical
review, formal verification, or proof of historical novelty.
The submitted manuscript is unchanged.

The global HG21 marked point, a simple exact \(C_3^3\) curve over
\(\mathbb Q\), and external review of these new arguments remain
explicit unresolved obligations.
