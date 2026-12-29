# A uniform conductor obstruction in Mazur’s crystalline closure problem

Let \(v=v_2\), with \(v(2)=1\) and \(v(0)=\infty\). Use arithmetic
Frobenius, and let \(\chi\) be the dyadic cyclotomic character.
All congruences modulo \(2^h\) mean valuation at least \(h\) in
\(\overline{\mathbb Q}_2\).

**Theorem MC2 (Two traces).**
Let \(f\) be a normalized cuspidal newform of weight \(k\ge2\), trivial character and exact level \(2^n\).
Put \(c_\ell(k)=1+\ell^{k-1}\), \(d_\ell=v(a_\ell(f)-c_\ell(k))\).
For every dyadic embedding the following entries are exact.

| Conductor exponent | \(d_3\) | \(d_5\) |
|---|---:|---:|
| \(3\) | 5 | 7 |
| \(4\) | 3 | |
| odd \(n\ge5\) | \(2^{4-\lceil n/2\rceil}\) | |
| even \(n\ge6\) | | \(2^{4-n/2}\) |

Blank entries are unnecessary. For \(n=0,1\) both depths are at least
seven. In particular for **every** \(n\ge3\), no cyclotomic twist of a
level-one eigenform can agree with \(f\) modulo **128** at both 3 and 5
and in determinant at 5. This includes negative twist exponents. The
same exclusion holds against a sum of two cyclotomic powers.

**Corollary MC2.1 (Crystalline closure at tame level one).**
Take \(N=1,\ p=2\) in
[Calegari–Emerton, Introduction, Conjecture 1.2 and Theorem 2.3](https://www.math.uchicago.edu/~emerton/pdffiles/index.pdf).
Every classical cuspidal point of the closure of the crystalline locus
has trivial nebentype and primitive level dividing four, hence becomes
semistable over a tame extension of \(\mathbb Q_2\). The conclusion
also holds up to Tate twist. There is no restriction on the weight or
the ramification of the coefficient field. In fact agreement with
one odd crystalline representation unramified outside two on the
traces and determinants at 3 and 5 modulo 128 suffices. For this
four-value test the modulus is sharp among powers of two.

The corollary for the **full** crystalline locus uses the
[October 2026 Fontaine–Mazur preprint, Theorem 1.1](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf).
The obstruction for the closure of level-one modular representations
and their twists is independent of that input. Calegari–Emerton
Theorem 2.3 assumes an unramified coefficient field and at two treats
weight two. Their argument after Lemma 3.3 uses selected congruences
at small primes. Here the two unipotent translations in (4) have differences from
the identity of distinct valuations when
\(n\) is odd. At even \(n\) a term of degree four replaces the
degree-three term used at odd \(n\).

The sequences of [CL2](THREE_FAMILY_LIMIT.md) have exponents zero and
one. Their common limit lies outside the classical hypothesis. MC2
tests the proposed classical target directly, so it requires no
classification of high-slope limits or convergence rates.

## Filtering the 128 systems

[KR3 (13)–(14)](KRW_TWO.md#all-odd-systems-modulo-512) gives 128 triples
\((w\bmod128,a_3,a_5)\) for level one modulo 512. The exponent in
the determinant is \(w-1\). Adjoin all twists
\((w+2i,3^i a_3,5^i a_5)\) for \(i\bmod128\). There are 3072 distinct
resulting triples. Here are the counts by depths relative to the
**shifted** weight, truncating both depths at nine.

| Depth pair | Count | Depth pair | Count | Depth pair | Count |
|---|---:|---|---:|---|---:|
| (4,5) | 1536 | (5,6) | 768 | (6,7) | 384 |
| (7,8) | 128 | (7,9) | 64 | (8,8) | 32 |
| (8,9) | 64 | (9,8) | 32 | (9,9) | 64 |

These counts concern triples. Only the two lower bounds at level one
are needed for the exclusion, and we give a short separate check below.
For \(m=k-1\) odd, determinant agreement modulo 128 at 5 forces
\(w-1+2i\equiv m\bmod32\), since 5 has order 32 there. Every odd
unit has order dividing 32. Thus agreement of traces would require
\[
 a_\ell(f)-c_\ell(k)\equiv
 \ell^i+\ell^{m-i}-1-\ell^m
 =-(\ell^i-1)(\ell^{m-i}-1)\pmod {128},\qquad \ell=3,5.       \tag{1}
\]
The same calculation works for two powers with exponent sum
congruent to \(m\). Of the two exponents one is even, say \(h\).
If \(h=0\) the defects vanish. Otherwise by successive squaring
the right sides have valuations \(3+v(h),4+v(h)\), respectively.
In particular \(n\ge4\) fails at the indicated prime of MC2.
At level eight the first depth forces \(v(h)=2\), giving depth
**six** at 5, contrary to seven. This proves the claimed exclusion
from the table. Every higher precision projects to this test.

## The small levels by Fourier expansion

For \(n\ge2\) a newform has sign \(-1\) for translation by \(1/2\)
and for its Fricke conjugate. Indeed translation by \(1/2\) normalizes
\(\Gamma_0(2^n)\) by direct multiplication and squares into it.
Its invariant part is old. An invariant form is \(g(2z)\), with
\(g\) modular on \(\Gamma_0(2^{n-1})\), since after scaling the group
with upper-right entry even is enlarged by translation by one to
that whole group. This follows by reducing the upper-right entry
modulo two. Orthogonality to oldforms and unitarity give the sign.
Fricke interchanges the two degeneracy maps by direct conjugation,
giving the other sign.

Use \(F=\Delta(2z)/\Delta(z)\), \(G=64F\), \(B=E_4/(1+4G)\),
\(A=E_6/(B(1-8G))\) and the [BC1 identities](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary).
At level eight set \(g(z)=f(z/2)\). It transforms on
\(\Gamma_0(2)\) with sign \((-1)^{b+c/2}\) for entries
\(\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\).
Indeed the original group in this coordinate has \(2\mid b,4\mid c\),
and the extra generators with signs are translation by one and the
lower unipotent of step two. The function \(F^{1/2}\), starting
\(q^{1/2}\), has exactly this character. It is holomorphic and
nonvanishing on the upper half-plane and has sign \(-1\) around
both cusps by the simple zero and pole. These parabolics generate
modulo sign, for example by even Euclidean reduction on \(\Gamma(2)\)
and adding translation by one.

Use \(t=1\) for this character and \(t=2\) for ordinary level-two
cusp forms (including level one). Write \(k=4(K+t)+2e,\ e=0,1\).
A basis is
\[
             B^{K+t} A^e G^{j+t/2},\qquad 0\le j\le K.         \tag{2}
\]
To see this, divide by the first element. At both cusps the required
vanishing is at least \(t/2\). The elliptic zero of \(A\) when
\(e=1\) is forced also in the signed case since the elliptic
generator with rows \((1,-1),(2,-1)\) has positive character.
As in [KR1](KRW_TWO.md#odd-hecke-matrices) the quotient is polynomial
in \(F\) of degree at most \(K\), and the space is zero for \(K<0\).
Fricke reverses (2) up to a common scalar. The odd Hecke operators
commute with Fricke and preserve these spaces. For \(t=1\) one can
work at level eight in the original coordinate, where the subspace
is cut out by odd Fourier support and the same condition after Fricke.
The Fourier formula preserves odd support. Fricke commutation follows
by conjugation of the determinant-\(\ell\) representatives with
lower-left entry divisible by the level. In (2) the Fourier indices
in that case are in \(q^{1/2}\).

For \(T_\ell-c_\ell(k)\) let \(H_d(a,b)\) be the entry in column
\(a=j\), row \(j+d\), with \(b=K-j\). On the quadrant of admissible
indices the forward differences satisfy
\[
 v(\Delta_a^r\Delta_b^s H_d)\ \ge\
       \max(6|d|,4r+6d,4s-6d).                                 \tag{3}
\]
Indeed the unit triangular basis using \(F\) instead of \(G\) gives
the bound \(-6d\) before reflection. A \(b\)-step in a Fourier
summand multiplies the input by \(B\), the output by \(B^{-1}\)
and the divisor factor by a fourth power of an odd integer.
All are 1 modulo 16. More explicitly take the input and output
series in separate variables, form the product with the divisor
power, then apply the fixed linear coefficient selection of the
Hecke formula and the integral change of parameter. The common
factor \(F^{t/2}\) is removed on output, stripping its initial
power and dividing by a unit series. Each difference inserts one
copy of the product of multipliers minus one. This gives \(4s-6d\)
even after \(a\)-differences. Fricke gives the opposite bound.

For the diagonal, orders \(r\ge2\) or \(s\ge2\) give zero modulo
256. It suffices to check \(a,b\in\{0,1\}\) by finite Newton
expansion. For \(d=-1\) the same precision needs only \(s=0\)
and \(r\le3\), so use \(a=1,2,3,4,\ b=0\). The following residues
are the same at both \(e\).

| \(t\) | \(\ell\) | modulus | all four diagonals | all four entries at \(d=-1\) |
|---|---:|---:|---:|---:|
| 1 | 3 | 64 | 32 | 0 by (3) |
| 1 | 5 | 256 | 128 | 0 |
| 2 | 3 or 5 | 128 | 0 | 0 |

For example \(B F^{1/2}=q^{1/2}(1-4q-2q^2+\cdots)\), giving
\(-4-28=-32\) and \(-2-126=-128\). The [finite check](check_mazur_two.py)
uses \(F=q\prod_{i\ge1}(1+q^i)^{24}\) and the series for \(E_4,E_6\)
through index \(\ell(2K+t)\) in \(q^{1/2}\). Reflect for \(d=1\).
Larger offsets already vanish by (3). A unit coordinate of a
primitive eigenvector proves MC2 at these levels.

The level-eight example just computed also proves sharpness.
Indeed \(f(z)=(BF^{1/2})(2z)\) spans \(S_4(\Gamma_0(8))\).
Its transformation and cuspidality follow from (2) and the sign
character. The index is 12 and there are four cusps, so the valence
bound leaves no other zeros and division gives dimension one.
At level four the index is 6 with three cusps, so there are no old
forms. The level-eight depths are 5 and 7. The level-one weight-12 form
\(\Delta\) twisted by \(\chi^4\) has determinant \(\chi^{19}\),
equal to \(\chi^3\) modulo 64. Its traces
\(3^4\cdot252,\ 5^4\cdot4830\) equal \(-4,-2\) modulo 64,
respectively. This compares the specified four values only.
The level-eight form is wild since tame Weil inertia would give
conductor at most two, including the monodromy term.

## Two translations on periods

Suppose \(n\ge4\), \(a=\lfloor n/2\rfloor,\ b=\lceil n/2\rceil\).
Write
\[
 X=\begin{pmatrix}1&2\\0&1\end{pmatrix},\qquad
 Y=\begin{pmatrix}1&0\\2&1\end{pmatrix},\qquad
 L=1+2M_2(\mathbb Z_2),\qquad \Gamma=\Gamma(2).
\]
Put \(g(z)=f(z/2^a)\). Its original group is the subgroup of
\(\Gamma\) with upper-right and lower-left entries divisible by
\(2^a,2^b\) respectively. Inside \(L\) put
\[
 H=\{u:2^{a-1}\mid u_{12},\ 2^{b-1}\mid u_{21}\},\qquad
 \eta(u)=(-1)^{u_{12}/2^{a-1}+u_{21}/2^{b-1}} .
\]
This is a character since the diagonal entries are odd. The two
signs above give \(g|u=\eta(u)g\) for \(u\in H\cap\Gamma\).
Indeed the two enlarged steps independently generate the quotient
by the original group, as seen from the two parity maps.

Use the signed permutation representation \(V\) of \(L\) on functions
\(v(hu)=\eta(h)v(u)\), with \(R(w)v(u)=v(uw)\). Every coset has a
representative in \(\Gamma\). In fact the classes in \(H\backslash L\) are specified by
\[
  u_{12}/u_{11}\bmod 2^{a-1},\qquad
  u_{21}/u_{22}\bmod 2^{b-1},
\]
by multiplying one representative by the inverse of the other.
For \(Y^j X^i\) these coordinates are \(2i,2j/(1+4ij)\), giving
all pairs. Define the vector of forms \(\mathbf g\) by
\(\mathbf g_u=g|u\) on integral representatives of determinant one,
extending by the sign. We use determinant-normalized slash.
Then \(\mathbf g|\gamma=R(\gamma)\mathbf g\) on \(\Gamma\).
For \(D=k-2\), let
\[
 P=\int_0^{i\infty}\mathbf g(z)\otimes(z,1)^{D}\,dz,\qquad
 [u]=R(u)\otimes\operatorname{Sym}^{D}(u)                       \tag{4}
\]
with the column action. Path transport by \(\gamma\in\Gamma\)
acts by \([\gamma]\).

Here \(P\ne0\). Otherwise the integrals from infinity to its
translates by \(X,Y\) vanish, since \(X\) fixes infinity and \(Y\)
fixes zero. They vanish on all of \(\Gamma\) by concatenation.
Indeed \(X,Y,-1\) generate it by reducing the first column by
even multiples, with strict decrease of the larger entry by
opposite parity. Thus the primitive from infinity of the integrand
\(\omega\) in (4) transforms equivariantly. Pair it against
\(\overline\omega\) by the signed permutation dot product and the
pairing induced by determinant on the symmetric power. The exterior
derivative of this invariant one-form is the pairing of
\(\omega\) with \(\overline\omega\), a nonzero constant times
\(\sum_u|\mathbf g_u|^2 y^D dx\,dy\) on coset representatives,
since \(\det((z,1),(\bar z,1))=2iy\). Stokes gives integral zero.
Indeed the side terms cancel and at each cusp, in a fixed cusp
coordinate and frame, the differential decays exponentially times
a polynomial and its primitive stays bounded. This contradicts
positivity.

For \(\ell=3,5\) take representatives \(M=\operatorname{diag}(\ell,1)\)
and \(M=\left(\begin{smallmatrix}1&w\\0&\ell\end{smallmatrix}\right)\)
with \(w=0,\pm2,\ldots,\pm(\ell-1)\). Then
\[
 a_\ell(f)\mathbf g
   =\ell^{k/2-1}\sum_M R(M)^{-1}(\mathbf g|M).                 \tag{5}
\]
For the identity component one may take \(w\) divisible by \(2^a\)
instead, running over the same classes modulo \(\ell\). All those
matrices and their inverses lie in \(H\) with positive sign.
Scaling gives the usual formula for \(f\). Changing the even lift
left-multiplies \(M\) by an element of \(\Gamma\) and leaves the
summand unchanged. For right multiplication by \(\gamma\in\Gamma\)
write \(M\gamma=\gamma' M'\) by matching kernels modulo \(\ell\).
This permutes the representatives, with \(\gamma'\in\Gamma\)
by integrality and reduction modulo two. Hence the right side of
(5) transforms like \(\mathbf g\), proving all components.

Integrating (5) gives one term \([\operatorname{adj}M]\) applied
to the integral from \(M0\) to infinity for each \(M\). Indeed the
symmetric power of the inverse absorbs \(\ell^{k-2}\) as adjugate,
and scalar units act trivially on \(V\). For \(w=su\) with
\(s=\pm1,\ u>0\), use the word
\[
 \gamma=(Y^s X^{s t})^{u/2},\qquad
 t=1\ \text{if }(\ell,u)=(5,2),\quad t=-1\ \text{otherwise}.
\]
It sends zero to \(w/\ell\). The path integral from that cusp to
infinity equals the alternating sum of the translates of \(P\)
by successive prefixes, starting with the empty prefix and ending
with the full word. This telescopes since the alternating letters
fix zero and infinity respectively. Thus define a signed list
\(\mathcal A_\ell\) of matrices \(A=\operatorname{adj}(M)\gamma_j\),
one for each prefix of length \(j\) with sign \((-1)^j\), using
just the empty word for \(M0=0\). We have
\[
                   a_\ell(f)P=\sum_{A\in\mathcal A_\ell}\pm[A]P. \tag{6}
\]
The operator on the right is an integer matrix in the signed coset
and monomial bases. Consequently the
eigenvalue assertion passes to every dyadic embedding without any
comparison of complex and dyadic periods.

## The lattice for growing conductor

Set
\[
 m=2^{a-2},\quad M_0=2^{b-2},\quad r=1/m,\quad s=1/M_0,\quad
 J(u)=\operatorname{diag}(u,u^{-1}),\quad B_\ell=\operatorname{diag}(1,\ell).
\]
In this section \(n\ge5\), so \(s\le1/2\) and \(r=s\) or \(2s\).
We construct a basis in which each translation difference, divided
by a scalar of its predicted valuation, is invertible on reduction.

First work on \(V\) alone. Write \(x=R(X)-1,\ y=R(Y)-1,\ h=R(J(5))-1\),
and let \(e_0\) be supported on \(H\), with value 1 at the identity.
Use the basis and valuation
\[
  x^i y^j e_0\quad(0\le i<m,\ 0\le j<M_0),\qquad
  \nu\Big(\sum c_{ij}x^iy^j e_0\Big)=\min_{ij}(v(c_{ij})+ir+js). \tag{7}
\]
Indeed \(R(X)^i R(Y)^j e_0\) are the distinct signed coset vectors by
the preceding coordinates applied to \(Y^{-j}X^{-i}\). The change
of basis is unit triangular. Valuation of an operator means minimum
gain in \(\nu\). Work over a finite extension containing elements
of the indicated rational valuations when reducing scaled operators.

We claim
\[
 \nu(x)\ge r,\quad \nu(y)\ge s,\quad \nu(h)\ge 9s/2,
 \qquad x^m\sim-2,\quad y^{M_0}\sim-2,                           \tag{8}
\]
where \(\sim\) means equality of operators up to gain strictly
greater than one in the last two comparisons.

Here are details of the filtration argument. Give the letters
\(x,y,h\) formal costs \(r,s,9s/2\), adding coefficient valuations.
Interchanging adjacent letters gives the reversed word plus terms
of strictly higher cost. For \(x,y\) use
\[
             XY=Y^{1/5}J(5)X^{1/5}.
\]
For a letter of cost \(q=r,s\), changing exponent 1 to \(1/5\)
costs at least \(\min(2+q,1+2q,4q)\) in the difference, by the
binomial expansion for an exponent divisible by four. This and
\(9s/2\) exceed \(r+s\). For interchanging \(h\) with a letter
of cost \(q\), conjugation by \(J(5)\) multiplies the exponent
by \(25\) or \(1/25\). The difference costs at least
\[
            \min(3+q,2+2q,1+4q,8q)>q+9s/2.
\]
These estimates follow also by squaring twice or three times and
then taking an integral dyadic power.

Move \(h\) to the right, where it kills \(e_0\). Any run of \(m\)
copies of \(x\) may be moved to the right modulo strictly higher
cost and there replaced using
\[
 x^m e_0=-2e_0-\sum_{i=1}^{m-1}\binom mi x^i e_0
\]
since \(R(X)^m e_0=-e_0\). All intermediate terms cost strictly
more than one. The same holds for \(y,M_0\). Hence at unchanged
cost one merely sorts commuting letters, discards \(h\), and
reduces the two powers to \(-2\). This terminates at each cost.
For rigor, truncate first at any fixed cost. There are finitely
many costs below it and the higher terms omitted tend uniformly
to zero in the ordinary lattice as the cutoff grows. Indeed \(L\)
acts on \(V\) through a finite 2-group, by reduction modulo a high
power of two. Its augmentation ideal modulo two is nilpotent
(induct on the order by killing a central involution, whose
difference from 1 has square zero modulo two). Thus sufficiently
long words gain an ordinary bit per fixed block of letters, while
bounded lengths at increasing cost have coefficients tending to
zero. This also justifies the binomial series and passage to the
limit in (7). Applying the reduction to each basis vector proves
(8), including the power relations on the whole space.

Every \(J(u)\) for \(u\) odd acts as 1 up to gain at least \(9s/2\).
Indeed \(u\) is a sign times a dyadic power of 5 by successive
squaring, and \(-1\) acts trivially. Also
\[
 \nu(R(B_3)-1)\ge s,\qquad \nu(R(B_5)-1)\ge\min(2,1+s,3s).
                                                                    \tag{9}
\]
Both fix \(e_0\). Conjugation changes the exponents of \(X,Y\)
by factors \(\ell^{\pm1}\), so subtracting the original letter
gains at least \(\min(1,q)\) beyond \(q\) at 3 and
\(\min(2,1+q,3q)\) at 5. Apply this to (7).

Now use the monomial lattice on the symmetric factor of (4), with
(7) on each component, and use \(x=[X]-1,\ y=[Y]-1\) henceforth.
The symmetric factors for \(X,Y\) differ from 1 by valuation at
least one, those for \(B_3,B_5\) by at least one and two, and
that for \(J(u)\) by at least three since \(D=k-2\) is even.
Thus the lower bounds persist. Both \(x,y\) scaled to valuation
zero have invertible reductions by (8) when their costs are less
than one. If \(r=1\), the reduction of \(x/2\) is
\(-1+e_1\partial_{e_2}\) on symmetric monomials, still invertible
since the derivative operator squares to zero in characteristic two.
Here \(e_1,e_2\) denote the two basis vectors of the column plane.

## The leading terms at 3 and 5

For \(A=\left(\begin{smallmatrix}\alpha&\beta\\\gamma&\delta\end{smallmatrix}\right)\)
in (6), the exact factorization is
\[
       A=Y^{\gamma/(2\alpha)}J(\alpha)
                  X^{\beta/(2\alpha\ell)} B_\ell .                \tag{10}
\]
Drop \(J(\alpha)\) for now. Before the final factor \([B_\ell]\)
the coefficients of \(y^i x^j\) are the signed sums
\[
 b_{ij}=\sum_{\mathcal A_\ell}\pm
    \binom{\gamma/(2\alpha)}i\binom{\beta/(2\alpha\ell)}j.
\]
These are dyadic integers. Here are their valuations for \(i+j\le4\),
in increasing \(j\) in each row. The [checker](check_mazur_two.py)
multiplies the prefixes in (6) and evaluates the binomials over
\(\mathbb Q\).

| \(i\) | \(\ell=3\) | \(\ell=5\) |
|---:|---|---|
| 0 | \(2,\infty,3,3,1\) | \(1,\infty,5,5,3\) |
| 1 | \(\infty,1,0,0\) | \(\infty,2,1,3\) |
| 2 | \(\infty,0,0\) | \(\infty,1,0\) |
| 3 | \(\infty,0\) | \(\infty,3\) |
| 4 | \(\infty\) | \(\infty\) |

For example at 3 the two negative middle prefixes give the only
mixed terms. Their pairs of exponents are
\((1,-1/3),(-1,1/3)\), giving \(b_{11}=2/3,\ b_{21}=-1/3\).
In both columns \(b_{00}=1+\ell\).

For \(n\ge5\) all omissions of \(J(\alpha)\) cost more than \(4s\)
by (8). Terms of degree at least five cost at least \(5s\).
The constant term after subtracting \(c_\ell(k)\) costs more than
\(4s\), since \(v(\ell^D-1)\ge3\) and (9) gives
\(2+s>4s,\ 1+\min(2,1+s,3s)>4s\), respectively.
The only remaining term of cost at most \(4s\) is
\[
 \begin{cases}
 b_{21}y^2 x & n\text{ odd},\quad r=2s,\quad\ell=3,\\
 b_{22}y^2 x^2 & n\text{ even},\quad r=s,\quad\ell=5.
 \end{cases}                                                     \tag{11}
\]
Both coefficients are units, and the final factor is the identity
on reduction. By (8) and the symmetric-power check, division by a
scalar of valuation \(4s\) gives an integral operator invertible
on reduction in the scaled basis. Its eigenvalues are units
(apply integrality also to its inverse). This proves the asserted
depth \(4s\).

For \(n=4\), \(V\) has dimension one with both signs negative.
Now \(x,y\) have valuation at least one, and modulo two
\(x/2=1+U,\ y/2=1+W\) for \(U=e_1\partial_{e_2}\),
\(W=e_2\partial_{e_1}\). At 3 the positive prefixes with
\(\alpha=3\) number three and all remaining \(\alpha\) are
\(\pm1\). Restore the omitted diagonal factors modulo 16.
They add \(3([J(3)]-1)\) since their differences cost three and
the surrounding operators are the identity modulo two.
On \(e_1^j e_2^{D-j}\) the constant and this correction together,
after division by eight, give modulo two
\[
 \frac{4(3^{D-j}-1)-3(3^D-1)+3(3^{2j-D}-1)}8
       \equiv (D-j)-D/2+(j-D/2)=0.
\]
By the table the remaining reduction after division by eight is
\[
 (1+W)(1+U)+(1+W)^2(1+U)+(1+W)(1+U)^2=1+WU=1.
\]
Indeed \(U^2=W^2=0\) and \(WU\) acts by \((D-j)(j+1)\), even.
This proves the last case of MC2.

## From the trace test to crystalline closure

We give details of the inputs here because the crystalline locus
in Conjecture 1.2 is defined in a deformation space. The statement
about its classical points does not follow merely by considering
untwisted modular sequences.

We use two modularity and compatibility inputs.

1. For a primitive cusp eigenform of weight at least two, its dyadic
   representation is potentially semistable at two. At every finite
   prime the conductor exponent of its Weil–Deligne representation
   equals the exponent in the primitive level. We use the
   Deligne–Langlands–Carayol and Saito compatibility theorems in
   [Emerton, §§2.1.2–2.3, Theorem 2.3.1 and §2.5 (5)](https://www.intlpress.com/site/pub/files/_fulltext/journals/pamq/2006/0002/0002/PAMQ-2006-0002-0002-a001.pdf)
   and the conductor comparison in
   [Diamond–Im, p. 124, Theorem 12.5.14 and its justification](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf#page=86).
   The latter uses an auxiliary coefficient prime distinct from the
   local prime. At two, apply it with auxiliary odd prime and compare
   both Weil–Deligne parameters to the same automorphic factor by
   Emerton's statement, including monodromy. Frobenius
   semisimplification, dualizing and unramified normalizations do
   not alter conductors. At two, exponent zero means trivial
   Weil inertia and zero monodromy, equivalent to crystallinity
   by descent. More generally, for determinant
   unramified on Weil inertia, exponent at most two suffices for
   tame potential semistability. Indeed nontrivial wild image in
   the finite inertia representation fixes no nonzero vector,
   since a finite-order determinant-one matrix with
   eigenvalue 1 is the identity. It would contribute codimension
   two and strictly positive Swan conductor. With wild image trivial
   the kernel on inertia contains wild inertia. Passing to a finite
   tame extension killing the finite inertia action gives
   semistability by descent on the potentially semistable module,
   as in [Calegari–Emerton, Lemma 4.1](https://www.math.uchicago.edu/~emerton/pdffiles/index.pdf).
   Explicitly, in a finite Galois semistabilizing extension take
   the fixed field of its wild inertia subgroup. Descent across
   this totally ramified subgroup loses no dimension. For trivial
   inertia the same argument with all inertia leaves an unramified
   extension, across which ordinary semilinear descent applies.
2. We use [OpenAI, Theorem 1.1, §2.1 and §8.8](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf)
   for continuous irreducible odd dyadic representations of
   \(G_{\mathbb Q}\) unramified outside finitely many places and
   de Rham with distinct Hodge–Tate weights. Its conclusion is
   classical cuspidal modularity up to Tate twist, including scalar
   residual semisimplification. This is a preprint input. Only this
   step of the argument needs its modularity assertion.

Let a classical point lie in the stated closure in the ordinary
dyadic topology. Twisting the entire problem by a fixed integral
Tate power preserves crystallinity and tame potential semistability,
so use the usual classical normalization. Throughout, the classical
target is unramified outside two, as required in the deformation
space. Near the point restrict
to odd representations, since complex conjugation has determinant
in \(\{1,-1\}\) and the target is odd. Every crystalline character
unramified outside two is a power of \(\chi\). Indeed remove its
integral cyclotomic exponent, leaving a crystalline character of
weight zero. Its rank-one filtered Frobenius module has trivial
filtration and unit Frobenius by admissibility, hence is the
module of an unramified character (take that Frobenius unit in
the corresponding convention). For the underlying rational
representation use [Berger, Propositions 31.1–2 and 31.5](https://perso.ens-lyon.fr/laurent.berger/autrestextes/CoursIHP2010.pdf#page=71)
on full faithfulness, subquotients, tensor operations and
admissibility. In detail the coefficient field acts by endomorphisms,
so full faithfulness respects it. At weight zero the rank-one
Frobenius scalar has norm of valuation zero on restriction of
scalars. The matching unramified character is crystalline also
with finite extension coefficients. Indeed on a stable rational
lattice write arithmetic Frobenius as right multiplication on
rows by an invertible integral matrix \(C\). Solve
\(\varphi(U)=U C^{-1}\) over Witt vectors of
\(\overline{\mathbb F}_2\), first modulo two by finite field
descent (take an extension of degree a multiple of the order of
\(\bar C\)), then by lifting with left corrections
\(1+2^j T\) using surjectivity of \(T\mapsto T^{(2)}-T\)
entrywise. The rows of \(U\) give an invariant basis. Frobenius
acts there by \(U C^{-1}U^{-1}\), exactly the inverse scalar
under the transported coefficient action.
Globally there is no nontrivial character of \(\mathbb Q\)
unramified at every finite prime, by the discriminant bound.

Thus the determinants in the approximating locus are \(\chi^m\)
for odd integers \(m\). Their Hodge–Tate weights cannot coincide,
since the sum is odd. For irreducible approximants fact 2 applies,
and fact 1 forces the primitive level to be one. Reducible
approximants have traces of sums of two integral powers by closure
of crystalline representations under subquotients. This suffices
even if they are nonsplit.

Trace and determinant evaluations are continuous. Take one such
approximant in the neighborhood fixing both
traces and both determinants at 3 and 5 modulo 128. Its determinant
is \(\chi^m\) with \(m\) odd. The target determinant is
\(\epsilon\chi^{k-1}\), with \(\epsilon\) finite and unramified
outside two, hence a character of the dyadic units by Kronecker–Weber.
At 5, \(\epsilon(5)\equiv1\bmod4\) forces \(\epsilon(5)=1\),
since nontrivial roots of 2-power order differ from 1 by valuation
at most one. Thus \(m\equiv k-1\bmod32\). At 3 the same comparison
now forces \(\epsilon(3)=1\). Together 3 and 5 topologically
generate the units. Consequently \(\epsilon=1\) and \(k\) is even,
also excluding weight one. By fact 1 the primitive level is a
power of two. MC2 forces \(n\le2\).
The Weil determinant is unramified on inertia, so fact 1 finishes
the proof.

If semisimple Eisenstein systems are included, the same determinant
argument leaves characters \(\theta,\theta^{-1}\chi^{k-1}\) with
\(\theta\) of finite 2-power order and conductor a power of two.
A nontrivial \(\theta\) is nontrivial on 3 or 5 since these generate
the dyadic units topologically. For such \(\ell\), put
\(\zeta=\theta(\ell)\). The trace defect is
\((\zeta-1)(\zeta-\ell^{k-1})/\zeta\). At order at least four
its valuation is \(2v(\zeta-1)\le1\) by the cyclotomic polynomial,
and at order two it is 3 at 3 or 2 at 5. All contradict (1).
The surviving sum is crystalline. No conclusion for arbitrary
extension classes with those traces is used.

## Evidence and limits

Run from the root with CPython 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 -B research/arithmetic/check_mazur_two.py
gp -fq research/arithmetic/check_mazur_two.gp
~~~

The [Python check](check_mazur_two.py) reproduced the two counts and
the depth distribution, 32 diagonal and 24 upper entries and both
degree-four tables from 8 and 18 signed terms. It rejected deleting
the last edge for either prime. The [GP control](check_mazur_two.gp)
computed the Newton slopes of the centered Hecke operators directly
on all nonempty trivial-character newspaces for \(3\le n\le10\),
\(2\le k\le22\) even and \((k-1)2^n<3000\). All 63 spaces, of
total dimension 1369, agreed. This control is separate from the
proof. The [KR3 checker](check_krw_two.py) also passed internally
with python-flint 0.9.0.

The sharpness example uses no restriction to a particular residual
lattice or fixed determinant. It concerns a uniform test over the
whole locus. No wild system survives to higher precision. This is a necessary
condition on classical limits. It does not assert membership in the
closure for every tame level-four system or settle other tame levels
or primes. Independent review should check the character spaces,
period transport, filtered reordering and power reductions, the two
small boundary cases and the modularity and conductor inputs.
No independent replay, formal verification, external review or claim
of priority is recorded.
