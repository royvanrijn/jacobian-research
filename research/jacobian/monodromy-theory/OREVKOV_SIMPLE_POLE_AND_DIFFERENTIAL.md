# A simple pole and a differential obstruction for Orevkov maps

We work over \(\mathbb C\). Use the notation and relations of the
[integer system](OREVKOV_SMALL_BOUNDARY_DATA.md#finite-calculation).
Here \(N\) is the sheet number and \(n\) the transverse ramification
index. **Actual data** include the one dicritical, the marked lifts,
their incidences, indices and chain determinants in
[Adachi I, Definitions 2.10 and 5.17](sources/adachi-2612.00809v3.pdf).
The arguments below start with those hypotheses. The separate assertion
that these data exhaust all Orevkov maps enters the sheet bound.

The first argument treats J at 21 and a family containing it. The
second uses the parametrization of the branch curve and the local
degrees on the finite normalization. The equality case of a degree
estimate is important at 22.

## A pencil with one simple pole

**Theorem SP (one pole).** No actual profile satisfying the displayed
integer relations has
\[
 t_1=k_D=1,\qquad d_D>d_R,\qquad t_D>x=n+d_H,\qquad
 L\ge2,\qquad t_2\ge2 .
\]
This includes [J](OREVKOV_SMALL_BOUNDARY_DATA.md#at-twenty-one-sheets),
where \(x=7,\ t_D=20,\ L=2,\ t_2=3\).

This case is already excluded by
[Adachi IV, Corollary 1.4](sources/adachi-2612.01169v1.pdf).
J is the \(d_R=d_2=3\) case of Corollary 1.5. We give the pencil
construction needed here, adapting IV, Theorem 4.9 and the
[argument for D](OREVKOV_TWO_SMALL_PENCILS.md#fourteen-sheets).
A single simple pole contradicts positive genus directly, so no
semigroup comparison on a limiting curve is required.

Write \(T,V\) for the distinguished lifts of \(L_1,L_2\) and \(B\)
for the dicritical. The smaller target pole order is \(d_R\) on
\(L_1\) and \(d_R d_2\) on \(L_2\). Denote the corresponding pulled-back
coordinate by \(Q\). Put \(l=n_1d_R\). The relations give
\[
 n_1=m i_2,\quad k_R=n_1 i_D x,\quad t_D=lx-1,\quad
 n_2=mL,\quad n_2d_2/n_1=L t_2,\quad xt_Q=L t_2t_D-1.
\]
In particular \(t_Q>L t_2\).

### The polar divisor

Use [the target coordinates and covering lattices](OREVKOV_BOUNDARY_REDUCTION.md#coordinates-on-the-target).
In first-fan coordinates consisting of the two pole orders, the
ray of \(T\) is \((n_1d_D,l)\). Toward the zero of \(Q\) the
unramified end is \((0,-1)\). At the marked point the lattice has
index \(n_1 i_D\) and contains this end, so divide the first
coordinate by \(n_1 i_D\). In the reduced lattice the subdivision is
\[
 (t_D,l),\quad (x,1),\quad (1,0),\quad (0,-1).
\]
The two interiors \(A,A'\) have squares \(-l,-x\), by the neighbor
sums. Their pole orders for \(Q\) are one and zero. At the single
full point the index is \(n_1d_D\), so the analogous cone is regular
with no interior. In that chart \(Q\) is a unit times the transverse
zero coordinate divided by the \(l\)-th power of a local equation of
\(T\). Thus the closure \(Z_c\) of a general level \(Q=c\) meets
\(T\) there with intersection one. The other first twig has only
full points and regular end cones, with no \(Q\)-zeros.

Here and below we contract the unmarked determinant-one twigs and
minimize the three chains from \(V\) toward \(T\), the outer end and
\(B\), keeping \(T,V,B\). Their determinants are \(t_Q,t_2,L\).
For each chain the negative of its intersection matrix has positive
determinant, hence is positive definite by the Hodge index theorem.
Indeed there can be at most one negative eigenvalue, so the positive
determinant rules it out. Compare IV, Lemmas 3.1–3.2.
A determinant-one twig contracts completely, since a nonempty linear chain with all
negative squares of magnitude at least two has determinant at least
two. Each contraction of a \((-1)\)-curve preserves the determinant
of the remaining chain by the Schur complement. Over the second
modification all the extra sheets at the unmarked connectors are
such twigs by (Sh4). All these changes can be made on a smooth
completion without changing the open plane. At the marked first
twig the explicit regular fan above keeps the curve of order zero.
At the full point the regular cone need not preserve \(Q\) as a
morphism, which is why we use the closure of a general level.

Let \(S\) consist of \(T,V\) and the interiors of the three chains.
All its components are polar for \(Q\). Indeed in the second fan
the order is \(d_R\) times the first order coordinate, positive
up to the unramified end. At the crossing with the branch it is
\(d_Rd_2\) times the order of the \(L_2\) parameter, positive up to
\(B\). The corresponding normalized coordinates are units near
these chains. Thus \(Z_c\) misses \(S\) except for the one point on
\(T\) just described. It also misses \(A\), whose neighboring
nonpolar end \(A'\) is retained. The affine tail and \(B\) have no
poles. Consequently with \(D=(Q)_\infty\),
\[
 G=(D-A)/l
\]
is supported on \(S\), has coefficients \(1,Lt_2\) at \(T,V\),
and satisfies \(G C=0\) for each component \(C\) of \(S\), since
\(D\sim Z_c\). Also \(GA=1\).

The divisor \(G\) is integral. On deleting \(T\) the remaining
matrix on \(S\) has determinant of absolute value \(t_1=1\) by
the actual branch determinant at \(T\), unchanged by the
contractions. Its equations with coefficient one prescribed at
\(T\) have an integral right-hand side. On the connector, the first
coefficient next to \(T\) is
\[
             (t_Q'+L t_2)/t_Q,
\]
where \(t_Q'\) is the determinant after deleting that first vertex.
This follows by solving the tridiagonal chain equations, whose
end-to-end cofactor is one. Since \(0<t_Q'<t_Q\), this coefficient
is a positive integer less than two. Thus it is one and \(T^2=-1\).
The same cofactor at the other two chains gives terminal
coefficients \(L,t_2\), respectively. The support has just the
trivalent vertex \(V\) and three ends. Adjunction and \(GC=0\)
therefore give
\[
 K G=\sum_{C\subset S} G_C(\operatorname{val}_S(C)-2)
     = L t_2-1-L-t_2=(L-1)(t_2-1)-2 ,
\]
where \(G_C\) is a coefficient.

### Triviality on the full fiber

Blow down \(T\). Its neighbor in \(S\) has coefficient one, so
the image \(G'\) is smooth and reduced near the center and pulls
back to \(G\). Both \(Z_c\) and \(A\) meet \(T\) transversely at
points away from this neighbor. Their images each cut out the
same simple point on \(G'\) and miss the rest of that divisor.
Their difference pulls back to \(Z_c-A\). It follows that
\(\mathcal O_G(lG)\) is trivial, including on the nonreduced part.

On the reduced rational tree \(\mathcal O_G(G)\) is trivial by
multidegree zero. The kernel of restriction to the reduction has
no torsion. For the nilpotent ideal \(\mathcal I\) the finite
logarithm identifies \(1+\mathcal I\) with its additive sheaf,
and constant units lift, so the kernel is \(H^1(G,\mathcal I)\).
Hence \(\mathcal O_G(G)\) is trivial. On the rational surface
\(H^1(\mathcal O)=0\), so a trivializing section lifts and gives,
with the section cutting out \(G\), a base point free pencil.
The curve \(A\) is a section by \(GA=1\), forcing connected fibers
by Stein factorization. The general member is smooth and has genus
\((L-1)(t_2-1)/2>0\). Its restriction of \(Q\) has one simple pole,
since it misses \(G\) and meets \(A\) at a general point. A degree-one
map to the projective line is impossible. This proves SP.

## Local degree and the parametrization

Now assume \(m=1\). On the normalization of the affine branch curve
write its polynomial parametrization as \(t\mapsto(P(t),Q(t))\).
Here \(P,Q\) denote functions on the normalization, not the
coordinate functions on the source plane. Define
\[
 \alpha_t=\min\{\operatorname{ord}_t(P-P(t)),
                     \operatorname{ord}_t(Q-Q(t))\},\qquad
 s=\deg\gcd(P',Q')=\sum_{t\in\mathbb C}(\alpha_t-1).
\]
In this formula the order is taken in a variable near the indicated
point. Self-intersections with distinct parameters do not identify
the summands.

**Lemma LD (excess bound).** For the one dicritical and linear
contracted tail of the actual data,
\[
                 N-1-n+[d_H>1]\ \le\ (n-1)s.                 \tag{1}
\]

*Proof.* We recall the count of
[Adachi III, Lemmas 3.1 and 5.1](sources/adachi-2612.01330v1.pdf)
and give a bound using a generic slice. In the full finite
normalization of the target in the source field, the complement
of the source plane is the affine dicritical with the contracted
tail collapsed to its attaching point. Indeed this is the finite
part of Stein factorization over the affine target, with the
source embedded by Zariski's main theorem. The only possible
positive-dimensional fiber there is the contracted tail. Since
\(m=1\), the remaining curve is parametrized bijectively by the
affine line. The finite surface thus has compactly supported Euler
characteristic two. Write \(\mu_t\) for the local degree there.
Over each target point the sum of local degrees is \(N\), by
counting over a nearby regular value in disjoint finite germs.
Stratifying the target for the finite map and counting the missing
points with multiplicity gives
\[
 2=N-(n-1)-\sum_t(\mu_t-n).
\]
Indeed the source plane is étale, and the generic local degree on
the omitted curve is \(n\). This counts the separate omitted germs
even when their images coincide.

At a smooth point off the tail take \(p=1\). At the attachment
take \(p=d_H\). If \(p=1\), the tail blows down to a smooth point
and the curve remains smooth. For \(p>1\) use the
[cyclic quotient chart](KELLER_BOUNDARY_CUSP_PROFILES_AND_OREVKOV_INVARIANT.md#small-ramification-indices-at-a-contracted-endpoint)
from the linear chain. The analytic identification uses
[Popescu-Pampu, Propositions 6.2–6.3](sources/popescu-pampu-math-0506432v2.pdf).
After contracting exceptional \((-1)\)-curves the chain determinant
is the lattice index \(p\) by the neighbor recurrence. In the
smooth cyclic cover the lifted end curvette is a single smooth
branch. In diagonal coordinates for the action it can be written
\(u=v^b\phi(v^p)\) in the end chart, for the appropriate inverse
weight \(b\). Subtracting the right hand side straightens it to
\(u=0\), and \(v^p\) is a parameter on the quotient curve.

Compose the finite germ with this smooth cover and take general
linear target coordinates \(f,g\) centered at the image. Its degree
is \(p\mu_t\), the order of \(f(0,v)\) is \(p\alpha_t\), and its
Jacobian is \(u^{n-1}\) times a unit. The last assertion follows
because the quotient is étale away from the origin and the map is
unramified off the single lifted divisor. Thus
\[
 I(f,J(f,g))=(n-1)p\alpha_t,\qquad I(f,g)=p\mu_t.
\]
The germ \(f=0\) is reduced since any repeated component would
divide the Jacobian and \(u\) does not divide \(f\). On each branch
choose a generic linear coordinate \(a\) of order the branch
multiplicity \(r\), with complementary coordinate \(b\). In a
normalization parameter the identity
\(J_{a,b}(f,g)a'=-f_b g'\) gives
\[
 \operatorname{ord} J_{a,b}(f,g)\ge\operatorname{ord}g-1
\]
on the branch. More precisely if \(f\) has multiplicity \(h\) at
the point then \(\operatorname{ord} f_b\ge r(h-1)\) and
\(\operatorname{ord} a'=r-1\). For \(h\ge2\) this gives at least
\(\operatorname{ord}g\) on every branch. For \(h=1\) there is just
one branch. Summing yields
\[
 p\mu_t\le (n-1)p\alpha_t+1 .
\]
For \(p>1\) integrality removes the final \(1/p\) after division.
Summing the resulting bounds on \(\mu_t-n\) proves (1).

For \(n=2,\ d_H=1\), equality holds in (1). Indeed the Jacobian
has a simple zero, so at least one of the coordinate differentials
is nonzero and the generic \(f\) is smooth. With \(a\) a parameter
on \(f=0\) the factor \(f_b\) in the branch calculation is a unit.
Thus \(\mu_t=\alpha_t+1\) and \(s=N-3\).

In this case every singular image branch has characteristic pair
\((\alpha_t,\alpha_t+1)\). To see this when \(\alpha_t>1\), use
\(f,y\) as coordinates with \(y\) a parameter along the smooth
omitted divisor. Write that divisor as \(f=\phi(y)\), where
\(\phi(y)=c y^{\alpha_t}+\cdots\) and \(c\ne0\). Then
\(g_y=(f-\phi(y))\epsilon(f,y)\) for a unit \(\epsilon\).
On substituting \(f=\phi(y)\) in
\[
           g(f,y)-g(f,0)=\int_0^y(f-\phi(z))\epsilon(f,z)\,dz ,
\]
the leading term is
\(c\epsilon(0,0)\alpha_t y^{\alpha_t+1}/(\alpha_t+1)\).
These two consecutive orders are coprime. This describes the
individual branches and does not preclude multiple branches at
one point.

## A low-degree differential

**Proposition DD (first determinants two and three).** Suppose
\(m=1,\ \{d_R,d_D\}=\{2,3\},\ d=d_2>1\) and \(0<h=p_2<2d\).
Then
\[
           N-1-n+[d_H>1]\le(n-1)(d-1).                      \tag{2}
\]
In particular this excludes both rows at 24 with \(d=9,h=16\),
since \(24-1-3=20>2\cdot8\). It also excludes both markings at
18 (\(15>12\)) and all three numerical patterns of III,
Corollary 3.3 in the integer system. Indeed \(N=n_1 k_R d_R\ge
2m(n+d_H)\) forces \(m=1\) in each of the three. The two sides
of (2) are respectively \(11>8\) at 16, \(16>12\) at 21 and
\(11>9\) at 22 with \(n=10\). The latter pattern also fails a
coprimality test.

*Proof.* Order the target coordinates so the parametrization has
degrees \(3d,2d\). There are affine changes and nonzero scalings
giving
\[
               P^2-Q^3-aQ=R,\qquad \deg R\le\max(d,h).                 \tag{3}
\]
Here are the details. As in the
[target fan](OREVKOV_BOUNDARY_REDUCTION.md#coordinates-on-the-target),
the pole orders on the branch at infinity are \(3d,2d\).
When the first coordinate equals \(z^{3d}\), the other is
\(z^{2d}\) times a unit in \(z^{-1}\), normalized to constant one.
The first exponent in that unit not divisible by \(d\) is \(d_Q\).
Indeed the transverse parameter at the first distinguished ray has
order \(d\), and subtracting its powers in the coordinate along the
ray leaves this first nondivisible order, the second fan determinant
\(d_Q\). Compare [III, Lemma 3.2](sources/adachi-2612.01330v1.pdf).
Here \(d_Q=6d-h>4d\) and \(\gcd(d,d_Q)=1\).

Consequently the square minus the cube starts below order \(6d\)
in descending powers of \(z\), has only multiples of \(d\) above
\(h\), and has a nonzero coefficient at \(h\) from the cube.
Cancel successively the orders \(5d,4d,3d,2d\) using
\(PQ,Q^2,P,Q\). If \(h<d\), there
is a potential order \(d\) with no such monomial. No subtraction changes
the coefficient at \(h\),
since the nondivisible terms of every subtracted monomial start
strictly lower. Completing the square in \(P\) and translating \(Q\)
to remove the quadratic term of the cubic preserves the degrees
and the ideal of derivatives. Thus in general (3) gives
\(\deg R\le\max(d,h)\), with equality to \(h\) when \(h>d\).

Set \(D=2Q P'-3P Q'\). This polynomial is nonzero. Otherwise
\(P^2/Q^3\) would be constant, making both coordinates polynomials
in a common polynomial of degree \(d>1\), contrary to birationality.
Differentiating (3) gives
\[
              P D=Q R'-3R Q'-2aQ Q'.
\]
The right hand side has degree at most \(4d-1\). Hence
\(s=\deg\gcd(P',Q')\le\deg D\le d-1\), proving (2).
When \(a=0\) the last estimate improves by at least one.

## The equality case at twenty-two

**Theorem EQ (the remaining 22-sheet profile).** No actual profile
has
\[
 (N,n,m,d_H)=(22,6,1,5),\qquad \{d_R,d_D\}=\{2,3\},\quad
 d_2=5,\quad d_Q=24.
\]
This is distinct from the row with \(n=10,d_H=1\) in
[Adachi III, Theorem 1.1](sources/adachi-2612.01330v1.pdf).

*Proof.* Here \(h=6\). By (1) and the proof of DD,
\[
        16\le5s,\qquad s\le\deg D\le4 .
\]
Thus \(D\) is a constant multiple of \(\gcd(P',Q')\).
Since it divides \(R'\) and \(\deg R'=5\),
\[
                         R'/D
\]
is an affine linear polynomial of degree exactly one. We show that
its differential vanishes at the point of the contracted tail.

In the local cyclic cover used in LD the group has order five.
Take diagonal coordinates \(u,v\) with \(u=0\) the lifted divisor,
and let the two weights be \(a_1,a_2\) modulo five. Both are units.
Invariance of the pulled-back two-form
\(u^5\epsilon\,du\wedge dv\) gives \(6a_1+a_2=0\bmod 5\), so
the weights are opposite. For either centered coordinate function
the derivative in \(u\) on \(v=0\) has order at least four and
the derivative in \(v\) there has order at least one. Since the
Jacobian has order exactly five there, some coordinate has a nonzero
\(uv\) coefficient. This is the only possible quadratic term.
A generic linear combination \(f\) therefore has an ordinary node,
and we may also insist that on \(u=0\) it has order \(5\alpha\),
where \(\alpha\) is the multiplicity at this parameter of the
image branch. Take an independent linear combination \(g\).

Choose local analytic coordinates \(U,V\) with \(f=UV\) by using
the two smooth transverse factors, absorbing the unit. On the lifted
divisor one of \(U,V\), say \(V\), has order one, since that divisor
is smooth. The order of \(U\) there is \(k=5\alpha-1\). The lifted
divisor is thus \(U=\psi(V)\) with \(\operatorname{ord}\psi=k\).
The Jacobian identity reads
\[
                 Vg_V-Ug_U=(U-\psi(V))^5\cdot\text{unit}.
\]
Give \(U,V\) weights \(k,1\). The right hand side has no terms
of weight below \(5k\). The operator on the left multiplies
\(U^i V^j\) by \(j-i\). Hence for some polynomial \(b\),
\(g-b(f)\) has weight at least \(5k\). Restricting to the lifted
divisor and dividing orders by the covering degree five yields
\[
                  g=b(f)+O(\tau^{5\alpha-1})
\]
on the branch normalization, with \(\tau=t-t_0\) a parameter at
the attaching point. The point has \(\alpha\ge2\). Indeed if
\(\alpha=1\), the local estimate in LD gives \(\mu_{t_0}\le5\),
whereas \(\mu_{t_0}\ge6\) by the nearby generic degree.

Now \(P,Q\) are affine linear combinations of \(f,g\) there and
\(f\) has order \(\alpha\). Both \(P'/f'\) and \(Q'/f'\) are
constant modulo \(\tau^2\), since \(b'(f)=b'(0)+O(\tau^\alpha)\)
and the differentiated error divided by \(f'\) has order at least
\(4\alpha-1\). The same holds for \(R'/f'\) by (3), and for
\(D/f'\) by its definition. Moreover \(D/f'\) is a unit, because
the gcd has order \(\alpha-1\). Their quotient \(R'/D\) has zero
linear coefficient at \(t_0\). This contradicts its degree one.

## Scope

All arguments here concern specified actual data. SP uses the
geometry behind the pencil and LD uses the local excess count.
Neither needs the minimum test of IV or the three special exclusions
of III. The [finite enumeration and conditional transfer](OREVKOV_SMALL_BOUNDARY_DATA.md#the-new-counts)
are separate. In particular these arguments do not exclude every
pair of Keller polynomials of the component degrees associated to a
row, or establish the plane Jacobian conjecture.
