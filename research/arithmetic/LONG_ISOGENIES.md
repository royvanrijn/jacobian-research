# Long's rank-five family on every unramified cover

Let \(E:Y^2=X(X-120)(X+8)\) and take the smooth projective model of
\[
 T:\ w^2=(3t^2+1)(5-13t^2),\qquad
 x=\frac{1+5t^2}{1+t^2},\qquad H=(x^2-1)(x^2-25)(5x^2+3).
\]
Write \(E^{(H)}\) for the twist with left side \(HY^2\).
This is [Long's December construction, §§2–5](sources/long-quadratic-twists-2612.01930v1.pdf).
On \(T\), \(H\) and his octic \(D(t)\) differ by a square.

**Theorem LT16 (Rank five on every étale cover).**
For every connected finite étale cover \(U\to T\) over
\(\overline{\mathbb Q}\),
\[
 \operatorname{rank} E^{(H)}(\overline{\mathbb Q}(U))=5 .
\]
The new part of the Prym for the double cover obtained by
adjoining \(\sqrt H\) has zero geometric Hom to \(E\).
For a geometrically connected cover defined over \(\mathbb Q\) the rank
over \(\mathbb Q(U)\) is also five. In particular this holds for
every finite cover by a smooth projective geometrically integral curve
over \(\mathbb Q\) with infinitely many rational points.

The key is to test **all** torsion characters on one elliptic curve at
once. An extra map to \(E\) forces an exact regular differential at
a supersingular prime. For tame orders above two the
character must satisfy a polynomial of degree 14 at 31 and one of
degree 9 at 23. The resulting order bounds
are incompatible outside the old characters. At 31 we must first
arrange good étale reduction even for the 31-part of a cyclic cover.
A single Frobenius at 17 does this at every depth.

[Silverman, §2 and Theorem 13](https://arxiv.org/pdf/math/0305028)
uses nonconstant \(j\) and a Tate conjecture hypothesis for an arithmetic
orbit bound. Here \(j=241^3/225\) is constant. A closer comparison is
[Ozman–Pries, §8.2, Proposition 8.1](https://arxiv.org/pdf/1502.05959)
on the Raynaud theta divisor and ordinarity for cyclic covers of
prime degree different from the characteristic. We work directly on
the anti-invariant differentials of this fixed curve, allowing composite
orders. The calculations below give necessary conditions only and
use neither of those results as a premise.

## The elliptic quotient and the characters

Work over algebraically closed constants until descent. Put
\[
 a^2=A=-(9x-19)(x+1),\qquad b^2=B=-(x-1)(x-5).
\]
Here \(a=2w/(1+t^2)\), \(b=4t/(1+t^2)\). Retaining \(ab\) gives
Long's elliptic quotient \(S=T_0\) with origin \(O\) at infinity,
\[
 z=27-\frac{84}{x+1},\quad v=\frac{42ab}{(x+1)^2},\qquad
 v^2=R(z)=z(z+15)(z-13).
\]
With \(W=(0,0)\), \(T\to S\) is the double cover for \(W-O\),
since \(A=-2352z/(27-z)^2\) and \(\operatorname{div}(z)=2W-2O\).
It is étale. On \(T\) use the twist
\[
 g(z)=(z-48)(z^2+51z+2304),\qquad
 HB=387072\,g(z)\left(\frac{(z+15)(z-13)}{(27-z)^4}\right)^2 .
\]
Removing the constant here is only a geometric operation. Let
\(C\to S\) be \(y^2=g(z)\). It branches at the six simple zeros
of \(g\) on \(S\) and has no branch at \(O\). For any connected
étale \(V\to S\), write \(C_V=C\times_S V\). It stays connected
by ramification. The double involution \(\iota\) negates \(y\).

Such a \(V\) has genus one. Choosing origins above \(O\) makes the map
an isogeny, with finite abelian deck group \(G\). A character of
\(G\) corresponds to a point of \(\operatorname{Pic}^0(S)=S\).
Indeed each eigensheaf of the pushforward of the structure sheaf is
invertible by étale local triviality, and multiplication identifies
tensor products with the product character. The same description
works in positive characteristic for groups of order prime to that
characteristic. A trivial eigensheaf gives a nonzero constant global
section, so the character map is injective.
Equivalently, the divisor of a rational eigenfunction descends to
a divisor of that class, up to the convention for inversion. These
classes are exactly the kernel of pullback on \(\operatorname{Pic}^0\), since
a function trivializing a pulled-back divisor transforms by constants.
For a cyclic cover of degree \(n\), the cyclic subgroup determines
the cover. A generating class \(D\) gives the extension by an \(n\)-th
root of a function of divisor \(nD\), unique up to the choice of
generator and of an \(n\)-th power. This description is Galois equivariant
on subgroups.

The odd forms on \(C_V\) are
\[
 f\,\frac{dz}{v y},\qquad f\in H^0(V,\mathcal O_V(3q^*O)),\qquad q:V\to S .
\]
In fact \(dz/v\) is invariant and nowhere zero on \(S\), the simple
ramification cancels the zeros of \(y\), and \(y\) has poles of
order three over \(O\). Thus every character gives dimension three
by Riemann–Roch on \(S\), since the eigensheaf has degree zero.
Over \(\mathbb C\) the odd \(H^1\) has dimension six per character,
including the conjugate differentials. The even \(H^1\) comes from
\(V\), of dimension two with trivial translation action.

Sections correspond to odd maps \(C_V\to E\). After tensoring with
\(\mathbb Q\) this gives Hom from the odd Jacobian factor, the Prym,
to \(E\). Indeed odd constants are 2-torsion and composition with
\(P\mapsto[P-\iota P]\) realizes twice any odd homomorphism, as in
[Long, Proposition 2](sources/long-quadratic-twists-2612.01930v1.pdf#page=4).
On \(T\) the two classes \(O,W\) together already give geometric
rank five. For the twist \(g\), \(O\) accounts for the two characters
\(HB,HA\) on the \(x\)-line, and \(W\) for \(H,HAB\), hence ranks
two and three respectively.

Suppose there is a gain for \(U\to T\to S\). The characters trivial
on the subgroup for \(U\to T\) are precisely \(O,W\). Take a contributing
character outside these and quotient by its kernel. This gives a cyclic
cover of \(S\) of degree \(n\) and a nonconstant odd map \(\phi\) on its
double cover, supported on faithful characters. Explicitly one can
first sum a map over the kernel and descend, then for every prime
\(\ell\mid n\) apply \(\ell-\sum_{\sigma\in G_\ell}\sigma\) by
precomposition, where \(G_\ell\) is the subgroup of order \(\ell\)
in the cyclic quotient. These integral operators preserve a nonzero
projection to the chosen character and give exact identities
\[
                 \sum_{\sigma\in G_\ell}\phi\circ\sigma=0.
 \tag{1}
\]
Existence of a starting map with nonzero projection follows by
diagonalizing the finite group action on the rationalized maps over
\(\mathbb C\). A nonzero rationalized odd map cannot be constant.

## Étale reduction at 31 in arbitrary degree

Write \(n=31^a m\), with \(31\nmid m\). The cyclic cover is the fibre
product of the two coprime subcovers. At either prime \(p=31,23\),
the curves \(S,E,C\) have good reduction since the cubics for \(S,E\)
and the product \(Rg\) remain squarefree. The traces are
\[
\begin{array}{c|rrr}
 p&17&31&23\\ \hline
 S&-6&-4&0\\
 E& &0&0
\end{array}
\]
For Frobenius polynomials and degrees use
[Milne, I Proposition 10.20, II Theorem 1.1 and IV after Corollary 3.6](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
In particular \(F^2-a_p F+[p]=0\) on the reduced elliptic curve.
Indeed the determinant on a prime-to-\(p\) Tate module is the degree,
\(\deg(1-F)=\#S(\mathbb F_p)\) for \(S\), and the action is faithful.

Prime-to-\(p\) covers extend étale after finite extension. For instance
they are quotients of multiplication by their degree, whose kernel
is finite étale on the good model. Subgroups become constant after
finite extension and the intermediate covers are finite étale by
étale local triviality. The special fibre remains geometrically
connected, being dominated by the connected multiplication cover.

For the \(31^a\) part we may choose a Galois conjugate of the **whole**
cover and map. We need no independence from the action on the \(m\)-part.
Here are the two ingredients for \(a>0\).

1. At least one geometric cyclic cover of degree \(31^a\) has good
   étale reduction at 31. On the reduction put \(V_0=-[4]-F\).
   Then \(V_0F=[31]\), and \(V_0\) has degree 31 and nonzero
   differential. Thus \(V_0^a\) is étale with cyclic kernel of order
   \(31^a\). Indeed \(F\) is bijective on geometric points, so
   \(S[31]\) has just 31 geometric points. Lift this cover with its
   deck action over the complete DVR of a finite unramified extension
   splitting the kernel by [Stacks, Lemma 58.9.1](https://stacks.math.columbia.edu/tag/0BQC).
   Its hypotheses hold for the proper smooth model over the henselian
   local ring. The torsor identities lift by full faithfulness.
   The geometric generic fibre is connected by upper semicontinuity of
   \(h^0(\mathcal O)\) and proper smoothness. Over
   \(\overline{\mathbb Q}_{31}\) this cover corresponds to a cyclic
   subgroup of \(S[31^a]\), all of whose points are algebraic over
   \(\mathbb Q\). Thus it is among the geometric covers under study.
2. Frobenius at 17 is transitive on the cyclic subgroups of order
   \(31^a\) for every \(a\). On the 31-adic Tate module its polynomial
   \(f=X^2+6X+17\) is irreducible modulo 31. For a root \(\alpha\)
   in the unramified quadratic ring, \(\alpha^{16}\) is nonscalar
   modulo 31, while
   \[
        \alpha^{32}\equiv389+682\alpha\pmod{31^2}.
   \]
   The mod-31 projective order is therefore 32. The ratio of
   \(\alpha^{32}\) to its conjugate differs from 1 by valuation
   exactly one. Raising to the 31st power increases that valuation by
   one by the binomial theorem, and prime-to-31 powers preserve it.
   Thus the projective order modulo \(31^a\) is \(32\cdot31^{a-1}\).
   Indeed the matrix algebra generated by Frobenius is the quadratic
   ring modulo \(31^a\), since a primitive vector and its image form
   a basis by irreducibility. A power is scalar exactly when it agrees
   with its conjugate, since the difference of the two roots is a unit.
   Moreover any power fixing a line acts by the same scalar on its generator
   and on the Frobenius image of that generator. The projective
   order equals the number of lines, proving transitivity.

We may now reduce the selected cover at 31. Its product with the
prime-to-31 part stays connected on the special fibre by coprimality.
All identifications and the map are defined over some finite local
extension. This argument also applies without conjugation at 23
once \(23\nmid n\) is known.

## What a surviving map forces

Work over the algebraic closure of the residue field at either prime
of étale reduction just specified. Write \(n=p^a m\), \(p\nmid m\)
locally in this section. The total double curve is smooth and proper
over the DVR, being the étale pullback of the smooth model of \(C\).
The map to \(E\) extends by the Néron property
([Bosch–Lütkebohmert–Raynaud, §1.4 Proposition 2](https://www.math.stonybrook.edu/~kamenova/homepage_files/Bosch_Raynaud_Neron_Model_tc.pdf)).
It stays surjective since its image is closed by properness and contains
the generic fibre of the target. Oddness and (1) persist by separatedness.

Even if the reduced map is inseparable, write it as \(F_E^e\circ\psi\)
with \(\psi\) separable. Indeed if the differential vanishes, both
coordinates are \(p\)-th powers in the source function field, and
taking roots gives a map to the same \(E\) since the equation is over
\(\mathbb F_p\). Repeat, decreasing the degree. Since \(F_E\) is
an injective homomorphism on geometric points, \(\psi\) still satisfies
oddness and (1). Thus \(\psi^*(dX/Y)\) is a nonzero regular odd
differential killed by the subgroup sums in (1), by additivity of
invariant differentials.

This form is exact as a rational differential. To see the test we
will use repeatedly, for any separating coordinate \(z\) in a
one-variable function field \(K\) over perfect constants,
\(1,z,\ldots,z^{p-1}\) is a basis over \(K^p\). Indeed \([K:K^p]=p\)
by comparison with the rational field under Frobenius and
\(z\notin K^p\). Hence \(\sum_{i=0}^{p-1} c_i^p z^i dz\) is exact
if and only if \(c_{p-1}=0\), by differentiation. This property
is unchanged by multiplying by a nonzero \(p\)-th power or by
separable field extension, using the same basis. On the target put
\(h=(p-1)/2\) and \(b_E(X)=X(X-120)(X+8)\).
Then \(dX/Y=b_E(X)^h dX/Y^p\), and the only relevant coefficient
\([X^{p-1}]b_E(X)^h\) vanishes at both primes. This is the
supersingular side of the test. For the Cartier interpretation of
the coefficient test compare
[Achter–Howe, §2.2](https://arxiv.org/pdf/1710.10726v5).

Project the differential to a nonzero eigenspace for the cyclic
group of order \(m\). It stays exact since exact forms constitute a
linear subspace stable under automorphisms. The character is faithful.
If an order-\(\ell\) subgroup with \(\ell\mid m\) acted trivially,
its sum would act by the nonzero scalar \(\ell\). Now the cyclic
\(p\)-group commutes with the tame group and preserves this nonzero
space of odd exact forms. It has a nonzero fixed vector, since a
generator minus the identity is nilpotent. This vector descends to
the quotient by the \(p\)-group. Regularity descends by étaleness
and exactness by the basis test. We have proved the following
necessary condition, also allowing \(m=1\).

> On the reduced cyclic cover of \(S\) of degree \(m\), the double
> curve must have a nonzero regular exact odd differential of
> character order **exactly** \(m\).

In particular we never divide by \(p\) in the group algebra of the
special fibre. Nor do we require the differential of the original
map to remain nonzero under reduction.

## One polynomial for all tame characters

Write \(q:V\to S\) for the reduced cyclic cover of degree \(m\).
Since \(p\) is invertible modulo \(m\), choose a character whose
\(p\)-th power is the required character and a rational eigenfunction
\(s\) on \(V\) for it. After multiplication by a base function
we may take \(\operatorname{div}(s)=q^*(P-O)\) for \(P\in S\) of
exact order \(m\). The required differential then reads
\[
 s^p f\,\frac{dz}{v y},\qquad
 f\in L(3O+p(P-O))\quad\text{on } S.
\]
Indeed the quotient of its coefficient by \(s^p\) is invariant.
This choice makes the eigenfunction disappear from the exactness
test.

For \(m>2\) write \(P=(u,v_0)\), \(v_0\ne0\), \(U=u^p\).
Multiplying \(f\) by \((z-u)^p\) gives a function with only a pole
of order at most \(p+3\) at \(O\) and a zero of order at least \(p\)
at \(-P\). Thus
\[
 (z-u)^p f=A_0(z)+v B_0(z),\qquad
 \deg A_0\le h+2,\quad \deg B_0\le h .
\]
These bounds use the pole orders 2 and 3 of \(z,v\). At \(-P\),
\(z-u\) is a uniformizer. Multiply by the unit \(R^h\) there and
use \(v^p\equiv-v_0^p\bmod (z-u)^p\). We obtain
\[
       R^h A_0\equiv v_0^p B_0 \pmod {z^p-U}.                 \tag{2}
\]
In particular \(A_0\ne0\).

Removing \(p\)-th powers reduces exactness to that of
\[
 \big((Rg)^h A_0 + v^p g^h B_0\big)\,dz .
\]
Both terms must separately be exact, by the involution \(v\mapsto-v\)
on \(C\) and separable descent from \(C_V\). For a polynomial times
\(dz\), all coefficients with index \(ip-1\) for \(i\ge1\) must
vanish. Retain the indices \(2p-1,3p-1\) for the first polynomial
and \(p-1\) for the second after removing \(v^p\).

Here is the full square matrix used in the test. Indices start at
zero. Let \(L\) have \(p\) rows and \(h+3\) columns, column \(j\)
the coefficients in ascending order of \(R^h z^j\bmod(z^p-U)\).
Let \(L_0\) be its first \(h+1\) rows, \(L_1\) the rest. Put
\[
 D_p(U)=\det\begin{pmatrix}L_1\\ J\\ K L_0\end{pmatrix},
 \qquad
 J_{ij}=[z^{(i+2)p-1-j}](Rg)^h\quad(i=0,1),\qquad
 K_j=[z^{p-1-j}]g^h\quad(0\le j\le h).
\]
The three groups of rows have sizes \(h,2,1\). By (2) and the
coefficient tests they annihilate the column of \(A_0\). Thus
\(D_p(u^p)=0\), equivalently \(D_p(u)=0\). No sufficiency assertion
is needed. The [exact calculation](verify_long_isogenies.py) gives
\[
\begin{aligned}
 D_{31}&=29 U^2 Q(U),\\
 Q&=U^{12}+5U^{11}+U^{10}+13U^9+5U^8+21U^7+24U^6\\
   &\hspace{12mm}{}+16U^5+6U^4+2U^3+18U^2+11U+26,\\
 D_{23}&=12 U^2(U+6)(U+10)(U+15)
          (U^4+17U^3+20U^2+15U+5).
\end{aligned}
\]
The displayed degree-twelve and degree-four factors are irreducible
over the respective prime fields.

## Intersecting the order bounds

Return to \(n=31^a m\). At 31, if \(m>2\), the point has
\(Q(u)=0\) since \(u=0\) is two-torsion. In the field of degree
twelve one has
\[
              R(U)^{(31^{12}-1)/2}\equiv-1\pmod{Q}.
\]
Thus \(F^{12}P=-P\). The separable endomorphism \(1+F^{12}\)
has kernel of order
\[
 N=31^{12}+1+s_{12}=787662783258361924,\qquad
 s_0=2,\quad s_1=-4,\quad s_i=-4s_{i-1}-31s_{i-2}
\]
by the determinant formula. Its kernel contains all of \(S[2]\),
so the exponent divides \(N/2\) because the quotient by \(S[2]\) has
order \(N/4\). Consequently \(m\mid N/2\), also true for \(m=1,2\).
In particular \(23\nmid n\), since \(N\equiv6\bmod23\).

At 23 the full order \(n\) is therefore tame. If \(n>2\) the
new \(u\) belongs to \(\mathbb F_{23^4}\), so \(F^8P=P\).
Here \(F^2=[-23]\). We have
\[
 n\mid 23^4-1=279840,\qquad
 31\nmid279840,\qquad \gcd(279840,N/2)=2 .
\]
This contradicts \(n>2\). The two tests constrain the order alone.
They need not produce the same generator, lift or place.

For \(n=2\) the only new classes on \(S\) are the points with
\(z=u=-15,13\), which remain distinct at 31. Their covers adjoin
\(\sqrt{z-u}\). On the double curve the part odd in both square roots
\(y,\sqrt{z-u}\) splits under the \(v\)-sign into the forms from
\[
         Y_1^2=g(z)(z-u),\qquad Y_2^2=g(z)R(z)/(z-u).
\]
The functions \(Y_1=y\sqrt{z-u}\), \(Y_2=yv/\sqrt{z-u}\) exhibit
the maps. The genera one and two account for all three dimensions.
For each right side \(f_i\) use the matrix
\(([z^{31i'-j}]f_i^{15})_{1\le i',j\le g_i}\) on the usual
hyperelliptic basis, by the same exactness test. The determinant
pairs at 31 are \((8,30)\) and \((8,29)\), respectively.
There are no exact forms in either new character. This leaves only
\(O,W\), proving geometric rank five. The five original rational
sections survive every rational pullback, giving equality there too.

## Double covers and multiplication by three

The argument gives a single-prime test for these examples. For the
composite \(T\xrightarrow{[r]}T\to S\), choose compatible origins,
or translate upstairs geometrically. The labels on \(S\) are
\[
             \{P\in S:[r]P\in\{O,W\}\}.
\]
Indeed pullback commutes with multiplication on \(\operatorname{Pic}^0\).
Each character of \(T[r]\) corresponds to the pair \(P,P+W\)
by restriction. It gives six odd holomorphic differentials and
twelve dimensions in odd \(H^1\). The identity character is the old
pair \(O,W\).

| Pullback | New labels on \(S\) by exact order | New characters on \(T\) | New Prym dimension |
|---|---|---:|---:|
| A connected double cover | two of order 2, or two of order 4 | 1 | 6 |
| \([2]\) | two of order 2 and four of order 4 | 3 | 18 |
| \([3]\) | eight of order 3 and eight of order 6 | 8 | 48 |

For \([3]\) the eight characters group into four inverse pairs,
one for each cyclic degree-three quotient. Each such pair gives
dimension twelve in the Prym. All these new parts are ordinary
at 31. Indeed \(N\equiv1\bmod3\) and \(N/2\equiv2\bmod4\), so
none of the labels of orders \(3,4,6\) can support an exact form.
The two other order-two labels were checked separately. For any one
character this test can be made on its cyclic quotient since forms
descend along the étale kernel. The space of regular exact forms
is stable under the full group, so absence in every character gives
absence on the entire new summand.

Here ordinarity can be seen directly on the Jacobian. Write \(Z\)
for the double curve upstairs. In the exact sequence on its Frobenius
twist
\[
 0\longrightarrow\mathcal O_{Z^{(p)}}\longrightarrow F_*\mathcal O_Z
  \xrightarrow{d} B^1\longrightarrow0
\]
\(B^1\) is the image of differentiation. A regular rationally exact
form is locally exact. In a uniformizer all negative powers of a
primitive must have exponent divisible by \(p\), so their principal
part is a \(p\)-th power and can be subtracted. Thus \(H^0(B^1)\)
is the kernel of Frobenius on \(H^1(\mathcal O)\), since the map on
constants is onto. On the new summand this kernel vanishes.
The projectors for oddness and for subtracting the old part are
averages with denominators prime to 31. Clearing these denominators
splits the Jacobian up to prime-to-31 isogeny. Indeed the sum of the
images of complementary projectors times a common denominator maps
onto the Jacobian with kernel killed by that denominator.
On the Picard tangent space \(H^1(\mathcal O)\), the map just tested
is the differential of pullback along relative Frobenius (apply it
to transition functions \(1+\epsilon f_{ij}\)). This pullback
composed with relative Frobenius on the Picard variety is \([p]\),
as seen on line bundles. On the new factor of dimension \(d\) it
therefore has degree \(p^d\), and is separable by the tangent test.
Thus the factor has \(p^d\) geometric \(p\)-torsion points. This
also explains the ordinary versus supersingular distinction without
requiring an iterated matrix convention.

### Direct check on both multiplication maps

A second calculation at 31 bypasses the character polynomial. Choose
origins so \(T\to S\) is a homomorphism, which changes a multiplication
cover only by a translation upstairs. Compute \(z_r=z([r]P)=a_r/b_r\)
on \(S\) in lowest terms for \(r=1,2,3\). The tangent and chord
formulas, with slopes multiplied by \(v\), read
\[
 t_0=R'/2,\quad z_2=t_0^2/R-2-2z,\quad
 c_0=-2R/(z_2-z)-t_0,\quad z_3=c_0^2/R-2-z-z_2.
\]
Put \(G_r=b_r^3g(a_r/b_r)\). Up to constants, \(b_2\) is \(R\)
times a square, and \(b_1,b_3\) are squares. Thus \(G_r\) represents
the pulled-back class on \(S\) geometrically. The double curve above
the source \(T\) adjoins the three square roots of \(R,z,G_r\)
to the line. The four characters odd in the last root give the
hyperelliptic blocks \(G_r,RG_r,zG_r,(R/z)G_r\), in that order.
The roots of \(RG_r\) are simple. For each block the coefficient
matrix used above gives the following pairs (genus, matrix rank).

| \(r\) | First | Second | Third | Fourth | Total nullity |
|---|---|---|---|---|---:|
| 1 | (1,0) | (2,1) | (1,0) | (2,0) | 5 |
| 2 | (5,3) | (7,4) | (6,6) | (6,6) | 5 |
| 3 | (13,12) | (14,13) | (13,12) | (14,12) | 5 |

Indeed the forms from each quotient are independent by signs and
their genera sum to \(6r^2\), the entire odd dimension. The old
exact forms inject by separability. The unchanged nullity leaves
no new exact form, in agreement with the torsion calculation.

### Rational forms of the double covers

For an explicit list of the double covers use the four roots
\(\pm\alpha,\pm\beta\) of the quartic for \(T\), where
\(\alpha^2=-1/3,\ \beta^2=5/13\).
Adjoin the square root of the product of the linear factors for
one pair. Complementary pairs agree, and the three partitions are
distinct since only the quartic class dies on the line after pullback
to \(T\). The resulting classes are unramified by even valuations
and exhaust \(\operatorname{Pic}^0(T)[2]\setminus\{0\}\).
The mixed partitions are exchanged over \(\mathbb Q\) since
\((\alpha\beta)^2=-5/39\) is nonsquare. Thus all geometrically
connected rational double covers have the form
\[
                 c^2=d(3t^2+1),\qquad d\in\mathbb Q^\times/\mathbb Q^{\times2}.
\]
Indeed the quotient of two representatives of the same geometric
class is a square up to a constant since Galois acts on a
square root by signs, removable by a constant quadratic twist.

Exactly \(d=7\) has rational points, and every rational point of
\(T\) lifts to it. As in [Long, §6](sources/long-quadratic-twists-2612.01930v1.pdf#page=5),
write \(t=m/n\) in lowest terms. There are no rational points at
infinity. The positive integers \(L=3m^2+n^2,\ J=5n^2-13m^2\)
have square product and gcd dividing 28. The valuation of \(L\)
at two is zero or two. If \(7\nmid L\), then \(J/L\equiv5\bmod7\)
cannot be a square. Thus the minimum valuation at seven is one
and both valuations there are odd. This gives \(L=7s^2\), as claimed.
If connectedness is required only over \(\mathbb Q\), the additional
geometrically disconnected cases are constant quadratic extensions.
They have no rational points and give no gain by Long's geometric rank.

## Rational parameters and scope

For a smooth projective geometrically integral curve \(U/\mathbb Q\)
finite and nonconstant over \(T\), Riemann–Hurwitz gives \(g(U)\ge1\).
If \(U(\mathbb Q)\) is infinite then
[Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf#page=17)
forces equality, hence no ramification. Choosing a rational point
as origin makes the map a rational isogeny followed by translation.
Conversely all such isogeny sources have positive rank by duality
and [Long, §2](sources/long-quadratic-twists-2612.01930v1.pdf).
Each fixed twist class occurs only finitely often on any such
source by applying the same finiteness theorem to the genus-two
curve \(dY^2=H(x)\) and using finiteness over the \(x\)-line.

LT16 excludes a sixth independent **generic** section on any of
these covers. It leaves open infinitely many rank jumps on rational
fibres, as well as other families. In particular it does not decide
the [Park–Poonen–Voight–Wood prediction, §8.3](https://arxiv.org/pdf/1602.01431#page=22)
of finiteness above rank five in a fixed quadratic twist family.

## Replay and review

Run from the repository root with SageMath 10.9 and assertions enabled.

```sh
sage -python research/arithmetic/verify_long_isogenies.py
```

Internal replay passed for the model identities, traces, projective
order calculation, polynomial determinants, irreducibility, quadratic
character, two-torsion blocks, order intersection and direct
multiplication checks. No search cutoff
occurs. Independent review and replay remain open. In particular check
the choice of the étale conjugate at 31, the faithful tame character
after removing inseparability, and the divisor and coefficient bounds
in (2). The checker verifies the finite inputs to these arguments.
