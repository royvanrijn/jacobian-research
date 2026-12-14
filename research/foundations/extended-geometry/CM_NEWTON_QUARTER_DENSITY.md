# Quarter-degree Taylor coefficients and ordinary primes on two genus-two families

Take the [two quotient quintics and differential equations](CM_NEWTON_PADE_TERMINATION.md)
over \(K=K_D=\mathbf Q(\sigma)\), \(\sigma^2=D\in\{13,17\}\). The parameter
is \(u=t/(1+t)^2\) in terms of the covering coordinate. Write
\(\mathcal U_D\subset\mathbf A^1_K\) for the open set where
\(\operatorname{disc}_x f_D(x,u)\ne0\), and \(A_b\) for the Jacobian of
the smooth projective curve at \(u=b\).

For a fixed \(b\in\mathcal U_D(K)\), consider the rational primes
\(p\) at which \(A_b\) has **good ordinary reduction at every place
above \(p\)**. Outside a finite set of primes this means that both
Cartier labels survive at both places if \(p\) splits, or at the
unique place with residue field \(\mathbf F_{p^2}\) if \(p\) is inert.

**Theorem (explicit progressions).** This set has natural density one
for every integer \(b\equiv4\bmod m_D\), where
\[
             m_{13}=17\cdot29=493,\qquad m_{17}=19\cdot43=817 .
\]
All these fibers are smooth. In particular the simultaneous conclusion
holds for \(b=4+402781k\), \(k\in\mathbf Z\), including \(b=4\).
The proof uses two Frobenius tests per family and requires no
open-image theorem.

**Corollary (all but finitely many parameters).** For each \(D\) there is
a finite \(E_D\subset\mathcal U_D(K)\) such that the same density is one
for each fixed \(b\in\mathcal U_D(K)\setminus E_D\). For all but finitely
many \(b\in\mathbf Q\) one can require both families simultaneously.
The set of primes may depend on \(b\). In both statements the relative
natural density is also one within the split primes and within the
inert primes, or within any fixed positive-density prime set.

For the Taylor conclusions take \(U(b)V(b)\ne0\) in the notation below.
The short label is \(j=2\) at split primes, of degree
\(k_j=\lfloor(p-1)/4\rfloor\), and \(j=1\) at inert primes, of degree
\(k_j=\lfloor(p-3)/4\rfloor\). For all sufficiently large primes in the
ordinary set, at each place above \(p\) and for **every**
\(k_j<n\le p-(j+2)\), the block \(z_n,\ldots,z_{n+j+1}\) of the
slope-one solution is nonzero modulo the place. Its coefficient
\(z_p\) has valuation \(-1\) with \(v(p)=1\). The extra exclusion
\(V(b)=0\) concerns the differential equation. Its sole root is
irrational for both families.

The [quantitative argument](CM_NEWTON_QUANTITATIVE_ORDINARY.md) and
[CM classification](CM_NEWTON_CM_CENTERS.md) give the sharper conclusion
for every smooth rational center, with exactly one irrational exception
over the two respective quadratic fields. The proofs below give an
alternative qualitative route.

There are two distinct issues in this result.

* The smaller good primes admit short denominator supports and an
  exact test for the first pole. But the absolute estimates used in
  the [Dickson product formula](CM_NEWTON_FRACTIONAL_TERMINATION.md)
  lose too much here. A height inequality applies at every fixed center
  in this coordinate. At 4 one can see the loss in actual coefficients.
* For these surfaces a separate Frobenius argument gives the density.
  [Sawin, Theorems 2.1 and 2.3](https://www.numdam.org/item/10.1016/j.crma.2016.01.025.pdf)
  give the ordinary density over a number field, always at least \(1/4\)
  for an abelian surface. Over \(K\) that already gives a positive
  proportion of ordinary **places** above split primes for every fixed
  smooth \(K\)-fiber. Inert rational primes are invisible to this
  count by norm. We test squares on components that exchange the two
  conjugate Tate modules. The monodromy needed for this test passes
  from \(4\) to the generic point by inclusion and then to all but
  finitely many \(K\)-points by open image.

## Smaller primes

Keep the notation \(A_j,B_j,C_j,U,V,L,M,H_j\) of the quotient calculation,
so \(U=u(1-4u)(1-Lu)\), \(V=1-Mu\) and \(A_j=UV^{j-1}\).
Throughout the local estimates let \(b\in K\) satisfy \(U(b)V(b)\ne0\).
Use \(z=u-b\) and
\[
 Z=\sum z_m z^m,\qquad \mathcal L_j Z=0,\qquad z_0=0,\quad z_1=1 .
\]
Exclude \(p=2,3,D\), also 7 for \(D=13\), and the places where \(b\)
is nonintegral or \(U(b)V(b)\) is a nonunit. Call the remaining places
good. Write \(i=j\) at split primes, \(i=3-j\) at inert primes,
\(H=H_j,\ k=\deg H\), and \(W_j=V^{j-1}/U\). All valuations have
\(v(p)=1\).

[Bogo, Theorem 1](https://arxiv.org/pdf/2512.09188v1) proves integrality
outside a finite set for normalized holomorphic solutions at a cusp
with exponents \((0,0)\), for the affine Kobayashi geodesics and models
there. The initial data at a smooth center are different. We bound them
directly by reducing differentials on the fixed quintic.

**Lemma (denominator bound).** Outside a fixed finite set of places,
the denominator exponent through order \(N\ge1\) is at most
\(\lfloor\log_p(2N)\rfloor\). For \(N<p\) it is zero.

**Proof.** The assertion for \(N<p\) follows from the ordinary-point
recursion. Put \(g=f(x,b)\) and work on the fixed curve \(y^2=g\).
Expand \(x^{j-1}f(x,b+z)^{-1/2}dx\) formally in \(z\) using \(y\)
for the initial square root. In order \(m\) we obtain a sum of
\[
               P(x)g^{-h}dx/y,\qquad 0\le h\le m,\quad
               \deg P\le 3h+1 .
\]
Indeed each positive-order term of \(f\) has \(x\)-degree at most
three and the binomial denominators are powers of two. Work modulo
exact rational differentials in characteristic zero.

At each root \(\rho\) of \(g\) use the local parameter
\(x=\rho+w^2\), after an unramified extension splitting the roots
and adjoining the needed unit square roots. The polar part has
even powers starting no lower than \(-2m\) times \(dw\). Its primitive
has only odd negative powers with denominators at most
\(p^{\lfloor\log_p(2m)\rfloor}\) in the local norm. Realize all five
principal parts by \(yR(x)/g^m\) with \(\deg R<5m\). Indeed, after
removing \(w^{1-2m}\) times an integral unit in \(w^2\), this prescribes
\(R\bmod(x-\rho)^m\). The Chinese remainder interpolation is integral
since root differences are units. This primitive has pole order at
most three at infinity. Subtract its differential. The result is odd
under the hyperelliptic involution, regular on the affine curve and
has pole order at most four at infinity. It is therefore a combination
of \(x^r dx/y,\ 0\le r\le3\), with the same denominator bound by
monic division by powers of \(g\). These four classes are independent.
An odd primitive without finite poles would be \(y\) times a polynomial,
of pole order at least five unless zero.

The four resulting component series solve the scalar equation by
the exact derivative identity (2) in the quotient calculation.
Their value and derivative vectors at \(b\) are independent.
To see this first work generically. On the cover at \(t=-1\) the
classes of the two differentials and their derivatives span all
four coordinates by the determinant in the
[exact degree proof](CM_NEWTON_PADE_TERMINATION.md#cartier-support-and-exact-degrees).
This proves generic independence of each pair since reduction by
principal parts uses rational functions of the parameter. Changing
coordinates generically scales the section and changes the derivative
by a nonzero multiple and a multiple of the section. Differentiating
a moving \(x\)-coordinate changes forms only by an exact differential,
by the chain rule.

For specialization at \(b\), the same formal expansion and reduction
transport the four basis forms to a matrix with identity constant term.
They carry exact forms to exact forms coefficientwise, so a generically
independent pair remains independent over \(K((z))\). In the fixed
coordinates every two-component Wronskian of the section and its
derivative solves \(w'=-(B_j/A_j)w\). Since \(A_j(b)\ne0\), a nonzero
such Wronskian cannot vanish at \(b\). Thus a constant linear combination
of the components gives \(Z\), costing only finitely many fixed
denominators. The argument for \(m=0\) uses the initial form itself.
\(\square\)

**Lemma (first pole and later support).** At good places
\[
           p z_p\equiv H(b)^2 W_i(b)^p/W_j(b) \pmod{\mathfrak p}.
                                                               \tag{1}
\]
In particular a denominator at order \(p\) detects survival of the
label, including at inert primes. Outside a fixed finite set, for
\(p>2\sqrt{N+4}\) sufficiently large and \(m\le N\), a denominator
can occur only if
\[
                     m\ge p,\qquad m\bmod p\le k .                \tag{2}
\]

**Proof.** The Wronskian factor is \(W_j\), since
\(W_j'/W_j=-B_j/A_j\). We first compute the rational differential
with coefficient \(R=W_j/H^2\) in characteristic \(p\). For all
\(a\in\{0,1/4,1/L\}\) its residue is
\[
                 c_a=\left(V(a)^{i-1}/U'(a)\right)^p.            \tag{3}
\]
Here is a finite verification for both splitting types. At each \(a\)
the specialized quintic is \((x-r)^2(x-s)^2(x-w)\) with roots in \(K\)
and \(rs(r-s)(r-w)(s-w)\) a unit. Put \(\tau=1\) at split primes
and let \(\tau\) be conjugation otherwise. By translating \(x\) by
\(r\) and taking the coefficient of order \(p-1\), as in the
[one-row calculation](CM_NEWTON_PADE_TERMINATION.md#cartier-support-and-exact-degrees),
the square of the raw surviving entry is the reduction of
\[
 d_a=\left(\frac{r^{j-1}}{\tau(r)^{i-1}}
                 \frac{\tau(r-s)}{r-s}\right)^2
                  \frac{\tau(r-w)}{r-w}.
\]
The [exact calculation](verify_cm_newton_quarter_density.py) in
`cusp_constants` factors the three quintics, checks the units and
substitutes both choices of double root to verify over \(K\)
\[
 \frac{V(a)^{j-1} d_0}{U'(a)d_a}
                     =\tau\left(\frac{V(a)^{i-1}}{U'(a)}\right).
\]
This proves (3). At a simple zero of \(H\) the double pole has zero
residue by \(H''/H'=W_j'/W_j\) there. The sole possible further pole
is the triple pole at a double zero of \(H_2\). Its residue is zero
too, since the residues in (3) sum to zero by partial fractions of
\(W_i\), and \(R=O(u^{-2})\) at infinity.

Consequently even in the Laurent expansion at \(b\) we have
\[
                        [z^{p-1}]R=W_i(b)^p .                    \tag{4}
\]
Indeed the higher poles are exact derivatives, and a simple pole
contributes \(c_a/(b-a)^p\). At \(H(b)\ne0\), lift the solution
\(H\) by lifting its value and slope at \(b\) and solving in
characteristic zero. The lift \(Y\) agrees through order \(p-1\)
modulo the place. Reduction of order gives
\[
          Z=\frac{Y(b)}{W_j(b)}Y\int_0^z W_j/Y^2\,dz .
\]
Only the last integration denominator can contribute to \(p z_p\).
At \(H(b)=0\), the reduction through order \(p-1\) is \(H/H'(b)\).
The recurrence for \(p(p-1)z_p\) then has zero right side modulo
the place since this polynomial solves the equation. This proves (1).

For (2) put \(S=pZ\bmod\mathfrak p\), truncating at
\(M=N+2p+8\). For large \(p>2\sqrt{N+4}\) one has \(2M<p^2\), so
the first lemma applies. Then
\[
 c=(HS'-H'S)/W_j,\qquad c'=O(z^{M-1}),\qquad (S/H)'=cR .
\]
Through order \(M-1\) only multiples of \(p\) occur in \(c\).
If its first nonzero term has degree \(ap\le N+1\), compare order
\(ap+p-1\) in the last identity. The next possible term of \(c\)
could enter via a simple pole of \(R\), but that Laurent coefficient
is zero at \(b\). All poles there have order at most two.
By (4) the right coefficient is nonzero and the left is zero,
a contradiction. Hence \(c=O(z^{N+2})\), and \(S/H\) through
order \(N\) has only powers of \(z^p\), with no negative term.
Multiplication by the polynomial \(H\) proves (2). \(\square\)

## The product-formula threshold

Write \(t=(u-b)/b\) locally, unrelated here to the covering parameter,
and put \(Z(b+bt)/b=\sum c_m t^m\) (viewing \(Z\) as a function of
\(u\)). Thus \(c_m=b^{m-1}z_m\). Use local absolute values extending
those on \(\mathbf Q\), weighted by \(\nu_v=[K_v:\mathbf Q_v]/2\).
Use the maximum norm of the \(\ell=j+2\) coefficients starting at \(n\).
The block is nonzero by the fixed-center test.

**Proposition (cost of the absolute bounds).** For either choice of
short label, the available negative term for failure at primes above
\(n+O(1)\) has total possible weight \(3n/2+o(n)\). Outside a fixed
finite set the positive log cost at primes through \(n+\ell\) is at most
\[
  (C_*+o(1))n,\qquad
  C_*=\tfrac12\sum_{\alpha=1/4,3/4}\sum_{a=1}^\infty
        \left(\frac1a-\frac1{a+\alpha}\right)
       =8/3-3\log 2 .
\]
The following Cauchy and recurrence estimates at the remaining places
give a sufficient condition \(B+C_*<3/2\) for positive relative lower
density. They cannot meet it at any \(b\) in these coordinates.

**Proof.** The [fixed-center tests](CM_NEWTON_PADE_TERMINATION.md#divisibility-away-from-the-singularities)
cover \(n+\ell\le p\le4n+O(1)\) for the chosen splitting type.
Let \(\Theta(x)\) count surviving places of that type through rational
prime \(x\) with weights \(\nu_v\log p\). Each type has total weight
\(x/2+o(x)\) by the prime number theorem in arithmetic progressions.
For the smaller primes through \(2\sqrt{n+\ell+4}\) the denominator
bound gives \(O(\sqrt n\log n)\). Above this cutoff, (2) restricts
the primes costing a denominator to the union
\[
             \frac{n-O(1)}{a+\alpha}\le p\le\frac{n+\ell}{a},
             \qquad a\ge1
\]
where \(\alpha\) is \(1/4\) on the chosen type and \(3/4\) on the
other type. This already covers all entries of the block. The tail
\(a>J\) costs \(O(n/J)\), and applying the same prime number theorem
for fixed \(J\) proves the series bound. Summing the two residue
classes of odd denominators modulo four gives the displayed evaluation
by the harmonic sums \(H_{4J}-H_{2J}/2\) for the odd terms, removing
\(1,1/3\) and shifting the upper endpoints by bounded amounts.

For clarity, one explicit choice of \(B\) is as follows. In \(t\)
write the equation with coefficients
\(\tilde A=A_j(b+bt),\ \tilde B=b B_j(b+bt),\
\tilde C=b^2 C_j(b+bt)\).
At infinity take the log of the largest inverse distance from zero
to a root of \(\tilde A\). This gives a limsup bound per order by
Cauchy on smaller disks. At the finite exceptional places use
\[
 \log\max\left(1,\max_{1\le a\le\ell}
    \max_{D_a=\tilde A_a,\tilde B_{a-1},\tilde C_{a-2}}
         |D_a/\tilde A_0|_v^{1/a}\right)+\frac{\log p}{p-1},
\]
where missing coefficients are zero. Indeed the recurrence on \(m!c_m\)
after clearing \(\tilde A_0\) has multipliers that are integral
multiples of those three coefficients, and the factorial costs the
last summand. Take the weighted sum of these local bounds, enlarging
the finite set to include all nonunit distances to the cusps.
By the product formula on any nonzero coordinate,
\[
 0\le (B+C_*-3/2)n+\Theta(4n)-\Theta(n)+o(n).
\]
In particular a strict saving would give relative lower natural
density at least \((3/2-B-C_*)/2\) counting the two split places
separately or the one inert place once.

Already the three cusp distances imply
\[
 B\ge h(1:x:y),\qquad x=b/(b-1/4),\quad y=b/(b-1/L)
\]
for the absolute logarithmic projective height. At a finite place
the bound follows by factoring \(\tilde A/\tilde A_0\), or the
nonarchimedean root bound. Since
\(L/4=y(x-1)/(x(y-1))\),
\[
 h(L/4)\le 2h(1:x:y)+\log 2 .
\]
The minimal polynomials up to scalar for \(L/4\) are
\(2^{18}X^2-2^{18}X+3\) and \(128X^2-1151X+1024\), respectively.
Both roots for 13 lie between zero and one, and both for 17 exceed
one. Thus the heights are \(9\log 2,5\log 2\), giving
\(B\ge4\log 2,2\log 2\), respectively. Even the latter plus \(C_*\)
exceeds \(3/2\). This rules out this particular estimate, including
an optimization of the fixed center. \(\square\)

**Proposition (actual loss at five).** For \(b=4\), either label
and either family, at every place over 5,
\[
                     v_5(c_{5^r})=1-5^r-r\qquad(r\ge1).
\]
Thus even retaining only the positive cost at 5 along this subsequence
costs \((\log 5+o(1))n\), more than the whole available \(3n/2\).
This concerns the specified scaling and a bound uniform in \(n\).
It does not exclude using selected orders or signed cancellations.

**Proof.** At \(a=1/4\) use the residue construction of the
[normalized cusp solution](CM_NEWTON_PADE_TERMINATION.md#reconstructing-the-failure-loci),
now based at the double root of \(f(x,a)\). The unit checks above
apply at 5, so it gives an integral series \(Y(a)=1\) solving the
equation. Both \(U'(a)\) and \(V(a)\) are units, and \(v_5(b-a)=1\).
Consequently
\[
 W_j/Y^2=\gamma/(u-a)+E(u-a)
\]
with \(\gamma\) a unit and \(E\) integral. Recenter at \(b\), within
the open unit disk. The coefficient of order \(m\ge1\) in the
primitive vanishing at \(b\) has valuation exactly \(-m-v_5(m)\).
The polar term attains it and the regular term costs at most
\(v_5(m)\). In order \(5^r\) this valuation is strictly smaller than
all preceding ones. Multiplication by \(Y\) preserves it since
\(Y(b)\) is a unit. The multiplier \(Y(b)/W_j(b)\) adds one,
and \(b\) is a unit. \(\square\)

## A density argument for rational primes

We first obtain two maximal tori for each explicit fiber. Their relative
position forces enough roots for a trace test. This condition makes
sense for an arbitrary smooth fiber, even when we have no Frobenius
polynomials for it.

**Lemma (two Frobenius tests).** For each \(D\) the following table
gives good degree-one primes of every integer fiber
\(b\equiv4\bmod m_D\), with polynomial
\(X^4-aX^3+cX^2-paX+p^2\). The last column gives the irreducible
factor degrees modulo 5, with all factors distinct. Put
\(N=(c+2p)^2-4pa^2\).

| \(D\) | \(p\) | \(\sigma\bmod p\) | \(a\) | \(c\) | \(N\) | degrees |
|---:|---:|---:|---:|---:|---:|---|
| 13 | 17 | 9 | 3 | 33 | 3877 | 4 |
| 13 | 29 | 10 | −5 | 61 | 11261 | 2, 2 |
| 17 | 19 | 6 | −6 | 30 | 1888 | 4 |
| 17 | 43 | 19 | −5 | 88 | 25976 | 2, 2 |

In each case **every** positive power of Frobenius has distinct
eigenvalues and generates a Zariski dense subgroup of a maximal
torus of \(\mathrm{GSp}_4\) on the 5-adic Tate module.

**Proof.** Each selected prime is odd and the coefficients of \(f_D\)
are integral there by the [quotient identities](CM_NEWTON_PADE_TERMINATION.md#the-two-quintics-and-their-equations).
At the indicated place, for an indeterminate \(Z\),
\[
                f_D(x,4+m_DZ)\equiv f_D(x,4)\pmod{\mathfrak p}
\]
coefficientwise since \(p\mid m_D\). One squarefree reduction already
forces the discriminant at that integer parameter to be nonzero in
characteristic zero. The checker `traces` verifies this polynomial
identity, specializes the quintic at 4, checks
squarefreeness and counts points over both \(\mathbf F_p\) and
\(\mathbf F_{p^2}\) by quadratic characters including the single point
at infinity. The two traces are \(a,a^2-2c\). We use the good-reduction
Tate module and Weil pairing, the Weil absolute values and the
curve point-count formula as in
[Milne, Abelian Varieties, I §10, II Theorem 1.1, III Theorem 11.1 and IV §3](https://www.jmilne.org/math/CourseNotes/AV.pdf).

Write the roots as \(\alpha,p/\alpha,\beta,p/\beta\), choosing
\(\alpha,\beta\) to be the two \(p\)-adic units, possible since
\(p\nmid c\) by the Newton polygon. The two pair sums are the roots
of \(T^2-aT+c-2p\), of discriminant \(D\) times a nonzero square.
Over \(K\) the quadratic discriminants for the pairs are the squares
of the pair sums minus \(4p\). They are totally negative and have
product \(N\). Neither \(N\) nor \(N/D\) is a rational square.
Thus the two square classes are independent over \(K\). Galois
can invert either pair alone, exchanging a unit and a nonunit.
If \(\alpha^r\beta^s p^t\) is a root of unity, valuation gives
\(t=0\). Applying each exchange to this relation and taking the same
valuation gives \(r=s=0\). For every positive power the four
eigenvalues are therefore distinct. In an eigenbasis paired by
the polarization, the first two entries \(\alpha,\beta\) and the
multiplier \(p\) are independent coordinates on the diagonal similitude torus.
No nontrivial character is trivial on a positive power, proving
Zariski density. \(\square\)

**Lemma (long roots in each projection).** For any fiber in the
explicit progressions the connected 5-adic algebraic monodromy over
\(K\) contains a maximal torus of \(\mathrm{GSp}_4\) and its Lie
algebra contains all four long root spaces relative to that torus.
These assertions persist in any connected algebraic overgroup inside
\(\mathrm{GSp}_4\). We work over \(\overline{\mathbf Q}_5\).

**Proof.** The identity component contains the tori from both rows
since some power of each Frobenius lies in it. The tori differ.
The first has its four eigenlines cycled transitively by local
Galois at 5, the second has two orbits of size two. This follows
by unramified lifting of the squarefree factorizations. A common
torus would have the same eigenline decomposition for both regular
elements. The connected group therefore strictly contains the first
torus.

For that torus, write the weights on the symplectic space in additive
notation as \(\chi/2\pm e_1,\chi/2\pm e_2\), with \(\chi\) the
similitude. The Lie algebra is torus stable and contains some root
space in addition to the diagonal. The group and this torus
are defined over \(\mathbf Q_5\), so the occurring root spaces are
stable as a set under local Galois. The local four-cycle respects
pairing, acting up to choice of signs as \(e_1\mapsto e_2\mapsto-e_1\).
Thus the Lie algebra contains either all \(\pm2e_i\) spaces or all
\(\pm e_1\pm e_2\) spaces. In the latter case the bracket for
\(e_1-e_2,e_1+e_2\) gives the \(2e_1\) space. In a symplectic basis
this is the bracket of \(E_{12}-E_{43}\) and \(E_{14}+E_{23}\),
equal to \(2E_{13}\). Galois gives the rest.

Any connected overgroup still contains this maximal torus and all
four long root spaces. If it has a short root space, bracketing with
the long roots flips either sign in \(\pm e_1\pm e_2\). For example,
\([E_{24},E_{12}-E_{43}]=-(E_{14}+E_{23})\), and changing symplectic
basis by signed permutations gives the other brackets. Hence the Lie
algebra is either the torus plus the four long roots or all of
\(\mathfrak{gsp}_4\). In the first case it is the direct sum of the
scalar line and two copies of \(\mathfrak{sl}_2\), one on each paired
plane. In either case the Lie algebra of the unipotent radical is
a solvable ideal, hence scalar. A nilpotent scalar vanishes, proving
reductivity. \(\square\)

**Lemma (squares on exchanging components).** Fix a smooth \(K\)-fiber
whose connected 5-adic algebraic monodromy contains a maximal torus
of \(\mathrm{GSp}_4\) and whose Lie algebra contains its four long
root spaces. Induce its Tate representation from \(G_K\) to
\(G_{\mathbf Q}\) on \(V_0\oplus V_1\), the two conjugate spaces.
Let \(G\) be the Zariski closure of the image, including the
permutation of the spaces and the cyclotomic character \(\chi\).
Put \(H=G^\circ\). On any component set \(f=1\) if it
preserves the spaces, \(f=2\) if it exchanges them. For either space
the regular function
\[
        g\longmapsto
        \frac{\operatorname{tr}(\wedge^2(g^f|_{V_i}))}{\chi(g)^f}
                                                               \tag{5}
\]
is nonconstant on that component.

**Proof.** The subgroup preserving the two spaces is the closure of
the image of \(G_K\). Its two projections are the original algebraic
image and the image after precomposition with conjugation by a coset
representative, hence agree up to identification. A surjective
algebraic group map takes identity components onto identity components
by finite index. Thus both projections of \(H\) have the stated torus
and roots, and are reductive by the preceding Lie algebra argument.
The unipotent radical of \(H\) maps trivially into both projections
and into \(\mathbf G_m\) under \(\chi\), so \(H\) is reductive.
No independence between the projections is required.

Work over the algebraic closure. Choose a maximal torus \(T\) of
\(H\). Its images are maximal tori of the projections. Indeed for a
surjection of connected reductive groups, the Lie algebra of the
source is the sum of its center and simple ideals, and taking a
quotient removes simple ideals and part of the center. A Cartan
subalgebra therefore maps onto a Cartan subalgebra. By conjugacy,
each projected torus still has the four long roots. Under the
surjection of Lie algebras their root spaces lift weight by weight
for \(T\), since a torus acts semisimply. Thus on each space the
difference of the two weights in each symplectic pair is a root
of \(H\) on \(T\).

Choose a representative \(g\) in the given component normalizing
\(T\), by conjugacy of maximal tori in \(H\). Multiplying it on the
left by a Weyl representative in \(H\), arrange that it preserves
a positive root system. Here we use
[Milne, Reductive Groups, 15.20, 18.8, 19.11 and 19.22](https://www.jmilne.org/math/CourseNotes/RG.pdf).
The action of \(g\) on \(T\) has finite order since a power lies in
\(N_H(T)\) and \(N_H(T)/T\) is finite. Sum the orbit of an integral
cocharacter strictly inside the chosen chamber. Every positive root
pairs positively with each summand, so the sum is an invariant regular
cocharacter \(\lambda\). Write \(c=\langle\chi,\lambda\rangle\).

On \(V_i\) each paired set of weights has exponents summing to
\(c\) on \(\lambda\), and they differ by regularity on the long
roots. Thus exactly two exponents exceed \(c/2\). Their two-dimensional
space is stable under \(g^f\), since \(g\) centralizes \(\lambda\).
The determinant line of this space is the unique highest weight space for
\(\lambda\) on \(\wedge^2 V_i\). Substituting \(g\lambda(s)\) into
(5) gives a Laurent polynomial. If \(a_1,a_2>c/2\) are the two
exponents, then \((g\lambda(s))^f=g^f\lambda(s)^f\) gives highest
exponent \(f(a_1+a_2-c)>0\) with coefficient the determinant of
\(g^f\) on this plane divided by \(\chi(g)^f\). It is nonzero even
if the two top weights coincide on \(\lambda\). This proves nonconstancy. \(\square\)

## Proof of the density statement

**Proposition (density criterion).** At any smooth \(K\)-fiber satisfying
the torus and long-root hypothesis of the squares lemma, the set of
rational primes of good ordinary reduction at every place has natural
density one. The Taylor conclusions hold when \(U(b)V(b)\ne0\).

**Proof.** Discard the finitely many primes ramified in \(K\), those
excluded in the quotient calculation, \(5\), and primes where \(b\)
is nonintegral or \(\operatorname{disc}_x f_D(x,b)\) is a nonunit
at some place.
For arithmetic Frobenius \(g\) at a remaining rational prime \(p\),
the local residue size is \(q=p^f\). On restriction to \(G_K\) the
two summands are the original and conjugated representations. For
\(f=1\) they therefore read off Frobenius at the two split places.
For \(f=2\), \(g^2\) gives Frobenius over the unique inert place and
its actions on the two spaces are conjugate via \(g\). Thus (5) at
each space equals \(c_{\mathfrak p}/q\), with \(c_{\mathfrak p}\)
the corresponding middle coefficient.

A nonordinary reduction gives \(p\mid c_{\mathfrak p}\), enough
when \(f=1\). For \(f=2\) the [Cartier support lemma](CM_NEWTON_PADE_TERMINATION.md#cartier-support-and-exact-degrees)
holds as a polynomial identity, including at \(\bar b\) outside
\(\mathbf F_p\). Write the Cartier matrix as
\(C=\left(\begin{smallmatrix}0&r\\s&0\end{smallmatrix}\right)\).
Nonordinarity gives \(rs=0\). The linear iterate
\(C C^{(p)}=\operatorname{diag}(rs^p,sr^p)\) vanishes since inverse
Frobenius is Frobenius over \(\mathbf F_{p^2}\). By
[Achter–Howe, corrected v5 §2.5](https://arxiv.org/pdf/1710.10726v5)
the Frobenius polynomial is \(X^4\bmod p\). There are no unit roots and all
four slopes are \(1/2\). Indeed the Newton slopes are paired about
\(1/2\), and a slope with reduced denominator \(d\) has multiplicity
divisible by \(d\). A slope strictly between 0 and \(1/2\) would
therefore require at least six dimensions together with its partner.
For the multiplicity rule use
[Milne, II Theorems 2.8–2.9](https://www.jmilne.org/math/CourseNotes/AV.pdf)
on each simple isogeny factor. With \(E=\mathbf Q(\pi)\), the
multiplicity of its minimal polynomial is the index of the division
algebra. The local invariant is the slope times \([E_v:\mathbf Q_p]\)
modulo one. Multiplying by the index makes this integral, and the
index times the local degree is the contribution to multiplicity.
Thus each Frobenius root has \(p\)-adic valuation one for \(q=p^2\).
Every pair product has valuation two, proving \(p^2\mid c_{\mathfrak p}\).

The Weil bound now confines (5) to the integers in \([-6,6]\) on
the nonordinary locus. By the preceding lemma the union of these
closed conditions over both spaces is proper on every component.
Indeed each component is irreducible, and conjugation permutes the
two tests since it permutes the spaces. As in
[Sawin, proof of Theorem 2.1](https://www.numdam.org/item/10.1016/j.crma.2016.01.025.pdf)
it has density zero by Chebotarev. Explicitly, in the compact image
a closed algebraic subset of positive Haar measure would contain
an irreducible subvariety of smallest dimension with positive measure.
All sufficiently small group translates of that subvariety intersect
it in positive measure, by continuity of translation in \(L^1\).
They therefore stabilize it by minimality. The stabilizer contains
an open subgroup, whose Zariski closure contains \(H\) by finite
index. This forces a whole component. Hence the measure is zero.
Approximate from above by inverse images in finite congruence
quotients and use finite Chebotarev
([Milne, IV Theorem 3.3](https://www.jmilne.org/math/CourseNotes/AV.pdf)).
This gives natural density zero. At a regular center remove also
the finitely many primes where \(U(b)V(b)\) is a nonunit at some
place. The [fixed-center tests](CM_NEWTON_PADE_TERMINATION.md#divisibility-away-from-the-singularities)
and (1) give the asserted blocks and pole, in fact for either label
with its own \(k_j\). \(\square\)

The long-root lemma verifies this criterion on both progressions.
Their moduli are coprime with product \(402781\). For any fixed
integer in the common progression, intersect the two density-one
sets of rational primes.

### Passing from four to all but finitely many parameters

**Proof of the corollary.** Over \(\mathcal U_D\) the affine curves
complete to a smooth proper family. At infinity use \(w=1/x\) and
\(Y=w^3 y\), giving \(Y^2=w^6 f_D(1/w,u)=w+O(w^2)\).
This supplies a smooth section. The two charts give a finite flat
double cover of the relative projective line, branched at six distinct
geometric points on each fiber. The family is projective and smooth
with geometrically integral fibers of genus two. Its relative Jacobian
is an abelian scheme of relative dimension two, compatible with base
change by [Milne, III Theorem 8.1 and the discussion following it](https://www.jmilne.org/math/CourseNotes/AV.pdf).

Let \(\Gamma\subset\mathrm{GSp}_4(\mathbf Z_5)\) be the arithmetic
image of \(\pi_1(\mathcal U_D)\) on the generic Tate module, with
similitude given by the Weil pairing. Write \(M_{\rm gen}\) for the
identity component of its Zariski closure. The finite étale
\(5^n\)-torsion systems identify the pullback along any \(K\)-point
with the fiber representation up to conjugacy. In particular the
connected group at \(4\) lies in \(M_{\rm gen}\). By the overgroup
assertion of the long-root lemma, \(M_{\rm gen}\) has the required
torus and roots. Equality with the group at \(4\) is unnecessary.

Here \(\mathcal U_D\) is a smooth, separated, geometrically connected
curve over a number field. The integral rank-four representation
is geometrically Lie perfect by
[Cadoret–Tamagawa I, Theorem 5.1](https://webusers.imj-prg.fr/~anna.cadoret/UOI1.pdf).
Thus [Cadoret–Tamagawa II, Theorem 1.1 and the following paragraph](https://webusers.imj-prg.fr/~anna.cadoret/UOI2.pdf)
with \(k=K,\ \ell=5,\ d=1\) give a finite set \(E_D\) of \(K\)-points
outside which the fiber image is open in \(\Gamma\). It has finite
index by compactness. Its Zariski closure therefore has the same
identity component \(M_{\rm gen}\), since finitely many translates
cover the full closure. The density criterion applies separately
to every such fiber. The progression argument works regardless of
whether the specialized image is open.

For rational \(b\), remove the rational points of the two finite
exceptional sets and the zeros of the two nonzero discriminants.
Intersect the two density-one prime sets for each remaining \(b\).
The exceptional primes still have density zero, hence relative
density zero in every positive-density splitting class. \(\square\)

**Corollary (prefix denominators).** At any fixed regular center covered
by the theorem or its corollary, omit the exceptional places in the
denominator bound and those where \(b\) is a nonunit. Sum the positive
denominator exponents of the prefix \(c_0,\ldots,c_N\) (the maximum
at each place), weighted by \(\nu_v\log p\). For either label the
sum is \(N/2+o(N)\) on each splitting type, hence \(N+o(N)\)
in all. Indeed the small primes cost \(o(N)\), those above
\(2\sqrt{N+4}\) through \(N\) cost at most one power and by (1)
attain it on the density-one set since \(c_p=b^{p-1}z_p\).
The missed primes contribute \(o(N/\log N)\log N=o(N)\). The
weights above each remaining prime sum to one, and the prime number
theorem in progressions gives \(N/2+o(N)\) per type. Primes above
\(N\) cost nothing. This concerns the common denominator of a prefix. A fixed
short block has the different restriction (2). \(\square\)

## Evidence and limits

Run `sage -python verify_cm_newton_quarter_density.py` here under
SageMath 10.9. It imports the [quotient data](verify_cm_newton_pade_termination.py).
It checks the exact cusp identities and the four Frobenius rows,
including the coefficientwise reductions for \(4+m_D Z\).
At \(b=4\) it checks (1) at 68 good choices of label and embedding
through 41, the support through order \(\min(125,\lfloor p^2/2\rfloor)\)
in these samples and the first three powers of five. These last tests
are finite checks of the local formulas.

For a second arithmetic check, the traces over \(\mathbf F_{p^2}\)
in table order are \(-57,-97,-24,-151\). They can be computed with
the prime-field quadratic character of \(v^2-dw^2\) for each value
\(v+w\sqrt d\) of the quintic, taking any nonsquare \(d\bmod p\).
The [exact derivative identities used for Cartier support](CM_NEWTON_PADE_TERMINATION.md#the-two-quintics-and-their-equations)
also admit a triangular check. In (2) of that calculation, subtract
\(4R_x f-6R f_x\) one monomial of \(R\) at a time, descending from
\(x^7\) to \(1\). Monicity makes the pivot in degree \(i+4\) equal
to \(4i-30\) for \(x^i\). Over \(K[u]\) all four residuals vanish
and the recovered coefficients have denominators supported on
\(2,3\). Reduce the resulting identities, so no pivot need be
inverted in the residue field.

The open-image proof gives no list of exceptional parameters, common density-one
set over infinitely many fibers or uniform error term. The valuation
formula at powers of five and the [complete block height estimates](CM_NEWTON_QUARTER_BLOCK_HEIGHT.md)
remain specific to \(4\). The exact good-prime estimates do not settle
whether a different selection of coefficients can prove a density
bound by heights alone. In particular the surface argument uses the
bounded normalized middle coefficient and the four-dimensional slope
constraint. Neither supplies the missing estimate for a single failed
label of an independent real cubic threefold.
