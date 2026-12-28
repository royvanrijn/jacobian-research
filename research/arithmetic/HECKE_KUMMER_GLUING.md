# Reading genus-two gluings from a product Kummer surface

Let \(E,A\) be elliptic curves over a number field \(K\) with
\(\operatorname{Hom}(\bar E,\bar A)=0\), and set
\(B=E\times A,\ X=\operatorname{Kum}(B),\ n=2^h,\ h\ge1\).
Write \(G_K=\operatorname{Gal}(\bar K/K)\). The intrinsic test for an
optimal polarized \((n,n)\)-gluing of these factors is
\[
             1\in Q_n\big(\operatorname{Br}(\bar X)[n]^{G_K}\big).
\]
The sign matters already at four. For the conductors \(431,228442499\)
the two invariant generators have value **three**. There is a rational gluing at
two only. A second cyclic subgroup on the same geometric surface has
generators of value **one**, exchanged by the character of
\(\mathbb Q(\sqrt{-431})\). It gives a rational gluing at four after
twisting one factor. This changes the surface over \(\mathbb Q\),
as the invariant values at four show. [Both curves and their maps](#two-explicit-curves)
are given below.

## The signed form

**Theorem (The signed determinant at every height).**

Put \(L=L_X=(\operatorname{NS}(\bar X)\otimes\mathbb Z_2)^\perp\)
inside \(H^2_{\mathrm{et}}(\bar X,\mathbb Z_2(1))\), with cup product
followed by trace. Use \(b_X=(\, ,\,)_X/2\). For
\(\beta\in\operatorname{Br}(\bar X)[n]\) write
\(\beta=b_X(v,-)\bmod n\) as a functional on \(L\). Then
\[
       Q_n(\beta)=\frac{(v,v)_X}{4}\bmod n
            =-\det f,\qquad
       e_{A,n}(fP,fQ)=e_{E,n}(P,Q)^{\det f}.                      \tag{1}
\]
Here \(f:E[n]\to A[n]\) is the map corresponding to geometric pullback
of \(\beta\) with the mixed pairing \((P,R)\mapsto e_{A,n}(fP,R)\).
The determinant uses bases with the **same** primitive pairing value.
This includes singular maps. The form is split, nonsingular, invariant
under Galois and natural under isomorphisms of K3 surfaces.

*Proof.* The [integral comparison in the residual determinant proof](HECKE_KUMMER_BRAUER_DEPTH.md#the-intrinsic-quadratic-form)
gives an isomorphism \(j=p_*\sigma^*:L_B\to L\) with
\(b_X(jz,jt)=(z,t)_B\). In particular \(b_X\) is even unimodular.
The functional identification there works modulo \(n\). Indeed, the
Kummer sequence quotients the reduction of integral cohomology by the
reduction of the divisor lattice, since \(H^3\) has no 2-torsion.
Restriction by the original cup pairing identifies the integral
quotient with \(L^\vee\) by primitivity and full unimodularity.
Only then do we use \(b_X\) to write the functional as a vector.
Changing \(v\) by \(nw\) adds
\(n b_X(v,w)+n^2 b_X(w,w)/2\) to the half-norm. The polar form is
\(b_X\bmod n\). This construction uses the surface alone.

By [Skorobogatov–Zarhin, Propositions 1.3, 3.3 and (17)–(18)](https://arxiv.org/pdf/0911.2261),
geometric pullback identifies the whole group with
\(\operatorname{Hom}(E[n],A[n])\). If its mixed representative is
\(z\bmod n\) in \(L_B\), the projection formula gives
\(\beta(jt)=(z,t)_B\bmod n\) for every \(t\), since exceptional
divisors pair trivially with \(\sigma^*t\). Hence \(v=jz\bmod nL\).

To keep track of orientation, embed \(K\) in \(\mathbb C\), take
positively oriented integral period bases and divide by \(n\) to
get torsion bases. In these bases the two Weil pairings have the
same matrix \(J=\pm\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)
in exponents with respect to \(\exp(2\pi i/n)\). This follows from
the degree-one Riemann forms and [Milne, I, Example 13.3, pp. 58–59](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
The common choice of inverse pairing does not affect the determinant.
The dual period bases have cup value one on each curve. A period loop
lifts under multiplication by \(n\) with displacement the period
divided by \(n\), so the coefficient matrix of the mixed cup in those
dual bases is \(C=f^{\mathsf t}J\bmod n\). Thus \(\det C=\det f\).
The identity \(f^{\mathsf t}Jf=(\det f)J\) gives the pairing statement.

For any integral lift of the coefficients, commuting the middle
degree-one factors gives \((z,z)_B=-2\det C\). Consequently
\((jz,jz)_X/4=(z,z)_B/2=-\det C\), proving (1). In these coordinates
the form is a sum of two hyperbolic planes. \(\square\)

For \(m\mid n,\ m\ge2\), reducing the functional gives
\(Q_m((n/m)\beta)=Q_n(\beta)\bmod m\). This is restriction of the
torsion map. Including an \(m\)-torsion class into level \(n\)
instead multiplies its representing vector by \(n/m\), so its norm
scales by \((n/m)^2\). In particular a class of order two has value
zero at level four, even when its own binary value is one.

## The gluing test

**Corollary (Intrinsic detection of optimal gluings).**

The following are equivalent.

1. Some \(\beta\in\operatorname{Br}(\bar X)[n]^{G_K}\) has \(Q_n(\beta)=1\).
2. There is a \(G_K\)-equivariant anti-isometry \(E[n]\to A[n]\).
3. There is a smooth genus-two curve \(C/K\) and an optimal polarized
   \((n,n)\)-splitting \(E\times A\to\operatorname{Jac}(C)\) over \(K\).

We use [Bruin–Doerksen, Definition 2.7](https://arxiv.org/pdf/0902.3480#page=6).
The kernel must be a graph and the pullback of the canonical
polarization must be \(n\) times the product polarization.

*Proof.* Equation (1) is equivariant and determinant \(-1\) forces
invertibility and exact order \(n\). The graph of an isomorphism is
isotropic for the product pairing precisely when the two pairing
values cancel. Its order is \(n^2\), so it is maximal isotropic.
By [Bruin–Doerksen, Lemma 2.4](https://arxiv.org/pdf/0902.3480#page=5)
the quotient has the required principal polarization. In period
coordinates this amounts to enlarging the product lattice by the graph
inside \(\frac1n\Lambda/\Lambda\). The product alternating form
multiplied by \(n\) is integral there exactly by isotropy, and its
determinant becomes \(n^4/(n^2)^2=1\). The polarization is unique
by surjectivity of the quotient and finiteness of the dual kernel,
hence descends as a polarization homomorphism.

Both factors embed, since the graph meets each axis trivially.
Every geometric elliptic subvariety of the quotient is one of their
images. Indeed the identity component of its inverse image is an
elliptic curve in \(B\), and nonzero projections to both factors would
make them isogenous. Each restriction of the quotient polarization
has degree \(n\) as a line bundle. A geometric polarized product
would contain an elliptic curve of degree one. This excludes both
product cases of [González–Guàrdia–Rotger, Theorem 3.1](https://arxiv.org/pdf/math/0409352#page=8)
and gives a Jacobian over \(K\). For clarity about descent, on a
geometric genus-two Jacobian the conjugates of a theta curve are its
translates. The translating points are unique since the polarization
is principal and its line bundle has one section up to scalar. The
translations identifying the conjugates therefore satisfy the cocycle
condition. Translation has trivial action on degree-zero differences,
so the descended Jacobian has the given polarized identification.
No rational theta divisor or point of \(C\) is needed. Conversely an
optimal splitting supplies the anti-isometry by its kernel. \(\square\)

This is the graph construction of [Frey–Kani, §1, pp. 3–6](https://www.queensu.ca/academia/kani/sites/acadkaniwww/files/uploaded_files/Papers/FreyKani1989.pdf).
Their converse construction assumes odd \(n\) when selecting a
symmetric divisor in Proposition 1.1. The argument above uses the
polarization and genus-two descent at even level.

In the terminology of [split specializations, before S3](UNIFORM_SPLIT_SPECIALIZATION.md#from-the-lattice-to-the-parameter-line),
the least geometric elliptic degree of this curve is **exactly \(n\)**.
Indeed the two embedded elliptic curves exhaust the possibilities
and both have that polarization degree. Taking a base point over
\(\bar K\) gives covers of this degree. Every elliptic map factors
through a primitive one by taking the connected kernel on Jacobians.
The intrinsic test concerns existence of the splitting. A
simultaneous quadratic twist preserves the product Kummer surface
and the Hom module, so one should not expect to recover a distinguished
pair of equations from it.

### What the Selmer test forgets

Write \(I_n=\operatorname{Br}(\bar X)[n]^{G_K}\) and
\(T(X)=\operatorname{Br}(X)/\operatorname{Br}_1(X)\).
By [the exact image theorem](HECKE_KUMMER_BRAUER_DEPTH.md#which-classes-extend),
\(T(X)[n]=2I_{2n}\). For \(n\ge4\), the
[intrinsic Selmer criterion](HECKE_KUMMER_BRAUER_DEPTH.md#the-selmer-criterion-without-an-image-hypothesis)
at \(n/2\) tests for an **odd** value on \(I_n\), since
\((n/4)T(X)[n/2]=(n/2)I_n\). Gluing asks for **one** on \(I_n\).
Testing \(T(X)[n]\) for value one would additionally require an
equivariant lift to \(2n\), whose multiplier need not be \(-1\bmod 2n\).

There is a short test for existence at arbitrary height. It suffices
to find a class in \(I_n\) with value \(1\bmod\gcd(n,8)\). Indeed
rescaling by a unit multiplies the value by its square. Every odd
square is \(1\bmod8\), and for \(k\ge3\) replacing an odd square root
\(u\) by \(u+2^{k-1}\) toggles the \(2^k\) bit of \(u^2\). Thus the
inverse value has a square root modulo \(n\). The class still has
to exist at the **full** level.

## Detecting a twist on the same geometric surface

For any quadratic character \(\chi\), including the trivial one, take
\[
 I_n(\chi)=\{\beta\in\operatorname{Br}(\bar X)[n]:
                           g\beta=\chi(g)\beta\text{ for all }g\}.
\]
Identifying \(A^\chi\) with \(A\) geometrically preserves the Weil
pairing and multiplies the action on the Hom module by \(\chi\).
Thus value one on \(I_n(\chi)\) detects the gluing of \(E,A^\chi\).
At level four one can simply list the Galois-stable cyclic subgroups
of order four and read the action on their generators.

**Proposition (Two characters at four).**

Suppose \(E[2]\) has full \(S_3\) image and \(E[4]\simeq A[4]\)
equivariantly. Exactly two quadratic characters give unit values
at four. They are the trivial character and the sign \(\epsilon\)
of the action on the three nonzero points of \(E[2]\). Each gives
exactly two such vectors, opposite to each other. Their values agree
within each pair and are negatives between the pairs. In particular
one character gives an optimal gluing at four.

*Proof.* Fix one equivariant isomorphism \(f\). Any other isomorphism
with character \(\chi\) has the form \(fU\). Modulo two \(U\)
centralizes the full binary group \(\bar\rho(G_K)\), hence fixes all
three nonzero vectors since the centre of \(S_3\) is trivial.
Write \(U=1+2N\) with \(N\in M_2(\mathbb F_2)\). The
character condition reads
\[
    \bar\rho(g)N\bar\rho(g)^{-1}=N+\tfrac{1-\chi(g)}2\,I .
\]
Thus \(\chi\) factors through \(S_3\). For the trivial character
the only \(N\) are the two scalar matrices, since commuting with
both elementary transvections forces this. For the sign character
take \(N=\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)\).
The two three-cycles are \(N,N^2=N+I\), interchanged by odd
permutations. Any two distinct solutions differ by \(I\) and
\(\det(1+2N)=1+2\operatorname{tr}N=-1\bmod4\).
Under the identification with \(A\), the maps \(f\) and \(f(1+2N)\)
give the same map on two-torsion. In Brauer terms the two cyclic
subgroups have the same double. The matrix \(1+2N\) occurs in [Bruin–Doerksen, Corollary 7.4](https://arxiv.org/pdf/0902.3480#page=20).
The calculation also excludes every other character. \(\square\)

## The sign for 431 and 228442499

**Proposition (The rational and quadratic gluings at 431).**

Take the [nonisogenous pair and root matching](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
over \(\mathbb Q\). Use completed-square coordinates
\[
\begin{aligned}
 E &: y^2=F(x)=x^3-139x-634,\\
 A &: w^2=H(u)=u^3+\tfrac54u^2-\tfrac{14279023}2u-\tfrac{1122817707359}4.
\end{aligned}
\]
Put \(D=-431\) and \(A^{(D)}:w^2=D H(u)\). Then
\[
\begin{array}{c|c|c|c}
\text{factors}&\det f\pmod4\text{ for every isomorphism over }\mathbb Q
 & Q_4\text{ on generators}&\text{optimal two-power levels over }\mathbb Q\\ \hline
 E,A &1&3&2\\
 E,A^{(D)} &3&1&2,\ 4
\end{array}
\]
For \(E,A\) even allowing arbitrary integers \(n>1\) gives only
\(n=2\). The unique quadratic field over which the original pair
admits a \((4,4)\)-gluing is \(\mathbb Q(\sqrt D)\).

*Proof.* The earlier computation gives full \(S_3\), an equivariant
isomorphism on four-torsion, \(I_4\simeq\mathbb Z/4\) and \(T(X)\simeq\mathbb Z/2\).
Set
\[
 c=-19321/2536,\qquad h_0=634F(c),\qquad r=-75313433/10144 .
\]
The change \(u=h_0/(x-c)-r,\ w=h_0 v/(x-c)^2\) identifies \(A\)
with \(v^2=634(x-c)F(x)\) with origin \((c,0)\).
The sign character is the character of \(D\) since
\(\operatorname{disc} F=16^2D\). The [explicit degree-four maps](#two-explicit-curves)
prove that the twist gives an anti-isometry, using only the models,
nonisogeny and residual simplicity. The two-character proposition
forces the original pair to be direct.

This agrees with [Bruin–Fisher, Lemma 6.1](https://arxiv.org/pdf/1701.07528#page=16)
at \(t=0\). Indeed \(-F(0)=634,\ \gamma(0)=c\), and the cusp
polynomial is \(-530029\) there. This gives the direct family.
For the reverse family, [Bruin–Doerksen, Proposition 7.2](https://arxiv.org/pdf/0902.3480#page=19)
at \(s=0\) gives the second quartic, up to the square factor
\(4\cdot16^2\).

The trace pair at \(19\) is \((7,3)\), unchanged by twisting since
\(D\equiv6\equiv5^2\bmod19\). This excludes level eight for both
pairs. Any higher anti-isometry would restrict to one there.
For the original pair all odd-primary equivariant Hom groups vanish
by the [two trace tests](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
At two the residual isomorphism is itself an anti-isometry.
Over \(\mathbb Q(\sqrt D)\) the sign character disappears. For any
other quadratic field the residual image is still \(S_3\), since its
splitting field has only one quadratic subfield. Thus the original
direct map and its negative still exhaust the possibilities. \(\square\)

Both rows have the same residual test even on the arithmetic image.
The four-isomorphisms lift the residual map and no isomorphism lifts
to eight. Simplicity implies that every equivariant map of order
eight at level eight would be invertible. Thus for either surface
the two-primary arithmetic image is cyclic of order two and its
generator has binary value one. Only the second row has a gluing at
four. Thus on each surface the generators at level four are
Galois invariant but do not descend to arithmetic Brauer classes.

## Two explicit curves

**Proposition (Equations and optimal maps).**

The following smooth projective models over \(\mathbb Q\) realize
the first row at two and the second at four.

For \(E,A\), put \(x=c+t^2/634\). Then
\[
       C_2:\quad Y^2=F(x),\qquad
       (x,y)=(x,Y),\qquad (x,v)=(x,tY).
\]
The last two pairs are the two degree-two projections in the cubic
and quartic coordinates above. This is the normalization in
[Bruin–Doerksen, Theorem 3.2](https://arxiv.org/pdf/0902.3480#page=7).
It gives a rational curve on the original Kummer chart
\(z^2=F(x)H(u)\) via
\[
    u=h_0/(x-c)-r,\qquad z=h_0 t F(x)/(x-c)^2.
\]
Indeed simultaneous negation is the hyperelliptic involution and the
display recovers \(t\) generically. This is the characteristic-zero
version of the [boundary fibre product](HECKE_KUMMER_BOUNDARY.md#two-actions-on-one-boundary-line).
The six branch points are \(\pm(\alpha_i^2-139/2)\), where the
\(\alpha_i\) are the roots of \(F\), by the matched-root identity.

For \(E,A^{(D)}\), take \(C_4:Y^2=G(t)\) with
\[
\begin{aligned}
 G(t)=-317\big(&4700788915508t^6+6754544816760t^5+570353507889513t^4\\
 &-165246096563523t^3+16212720559599746t^2\\
 &-55840044952453823t+127011762911795819\big).
\end{aligned}
\]
If \([a_0,\ldots,a_m](t)=\sum a_i t^i\), put
\[
\begin{aligned}
 R(t)&=\frac{-634[29618431,16587934,2229837,331550,13498](t)}
                  {(1304t^2+10177t+59769)^2},\\
 S(t)&=\frac{P(t)}{4(1013806816t^2-32715149485t-8127244741)^2},\\
 P(t)&=894979664579113583123452t^4-3946471955225575183894844t^3\\
     &\quad +52493199257028003901634895t^2-236887138497685227682245114t\\
     &\quad +557808785053164417502701211,\\
 L(t)&=221062486t-1050388376,\qquad M(t)=239652t+1782808 .
\end{aligned}
\]
The maps are
\[
     (x,y)=\left(R,Y\frac{R'}{L}\right),\qquad
     (u,w)=\left(S,Y\frac{S'}{M}\right).                            \tag{2}
\]
Over \(\mathbb Q(\sqrt D)\) dividing \(w\) by \(\sqrt D\) gives
the map to the original \(A\).

*Proof.* Both sextics are squarefree of degree six. For (2) the
[exact identities](hecke-slice-profiles/replay/check_kummer_gluing_431.gp) are
\[
    G(t)\cdot R'(t)^2=L(t)^2 F(R(t)),\qquad
    G(t)\cdot S'(t)^2=M(t)^2 D H(S(t)).
\]
Rational maps extend to the smooth projective
models by properness. The two abscissas in (2) have degree four
after cancellation, so comparison with the degree-two maps to the
projective lines gives degree four for each cover. The same argument
gives degree two on \(C_2\).

For either curve let \(p_i\) be the two maps, of common degree \(m\),
and \(\Phi=p_1^*+p_2^*\) on the product. Then
\(\Phi^\dagger\Phi=[m]\), by push-pull on the diagonal and geometric
nonisogeny off it. Thus \(\Phi\) is polarized of degree \(m^2\).
Each pullback is injective. Indeed its kernel is killed by \(m\),
and if nontrivial it contains the whole corresponding two-torsion by
Galois simplicity. It then factors through \([2]\), leaving a
homomorphism \(i\) with \(4 i^\dagger i=[m]\). This is impossible for
\(m=2\). For \(m=4\), \(i^\dagger i=1\) would give a degree-one map
from the genus-two curve to the elliptic factor by composing Abel–Jacobi
over the algebraic closure with \(i^\dagger\), as in the
[elliptic degree calculation](UNIFORM_SPLIT_SPECIALIZATION.md#from-the-lattice-to-the-parameter-line).
Hence the kernel projects injectively onto each \(m\)-torsion group
and, by size, is a graph. Polarization forces the anti-isometry.
This proves optimality and certifies the rational twist in (2). \(\square\)

### Reconstructing the sextic

Here is a short way to generate \(G\) from the root matching.
Following the quadratic splittings in [Bruin–Doerksen, §§4 and 8](https://arxiv.org/pdf/0902.3480#page=10),
start with \(Y^2=F(c+s^2/(634D))\), the intermediate two-gluing
for the twisted pair. In \(K_0=\mathbb Q[a]/(F(a))\) set
\[
 q(s)=\frac{s^2-\dfrac{16Da}{3a^2-139}s
                -D(-139a^2/2+634a+19321/4)}{634D}.
\]
The norm of \(q\) is the intermediate sextic. Indeed orient the roots
by \((\alpha_1-\alpha_2)(\alpha_2-\alpha_3)(\alpha_3-\alpha_1)=16\sqrt D\).
For cyclic \((i,j,k)\), the quadratic at \(a=\alpha_k\) pairs
\(\sqrt D(\alpha_i^2-139/2)\) with \(-\sqrt D(\alpha_j^2-139/2)\).
Odd permutations reverse the cycle and change the sign of \(\sqrt D\),
preserving this partition.

Solve the three linear equations for \(p(Z)\in K_0[Z]\) given by
\(\operatorname{Tr}(q(s)p(Z))=(s-Z)^2\), comparing coefficients of
\(s\). The trace matrix is invertible. With
\(T=(348679t-1656764)/(378t+2812)\) the result is
\[
    1884359584^2 G(t)=-D(378t+2812)^6
                         \operatorname{Norm}_{K_0/\mathbb Q}(p(T)).
\]
The sign here is for the displayed positive trace identity.
Writing \(q_i,p_i\) for the conjugates, imposing
\(q_1p_1+q_2p_2=0\) gives
\(\prod q_i p_i=-(q_1p_1)^2(s-Z)^2\). The map identities in (2)
fix the twist without an appeal to a Richelot sign convention.

## Evidence and scope

From the repository root run

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_brauer_431.py
    gp -qf research/arithmetic/hecke-slice-profiles/replay/check_kummer_gluing_431.gp

The internal rerun with Python 3.12.3 verified the original models,
root matches, traces and local inputs. PARI/GP 2.15.4 verified both
squarefree sextics, the cubic factors, the degrees and identities in
(2), both norms and the trace system over exact rational and cubic
field arithmetic. Replacing the leading multiplier \(-317\) by \(317\)
in a control copy failed at the first degree-four map, as expected.
The graph, descent, signed pairing and optimality arguments are
written proofs. Independent replay, specialist review and formal
verification remain outstanding. No priority claim is made.
