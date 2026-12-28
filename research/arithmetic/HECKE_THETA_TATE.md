# The conductor-27 theta series and the fourteenth Tate twist

Put \(q=e^{2\pi iz}\), \(\theta(z)=\sum_{m\in\mathbf Z}q^{m^2}\) and
\(\partial=q\,d/dq\). Use the sign of
[Pacetti–Tornaría, §2 and Table 1](https://www.cmat.edu.uy/~tornaria/pub/Pacetti-Tornaria-CompositeLevels.pdf#page=3).
Thus \(g=\sum c(-n)q^n=\frac12\sum_{\mathbf Z^3}(q^{Q_1}-q^{Q_2})\)
starts \(q^4-q^7-q^{19}+q^{28}-2q^{40}+2q^{43}\), where
\[
 Q_1=4x^2+27y^2+28z^2-4xz,\qquad
 Q_2=7x^2+16y^2+31z^2+4xy+2xz+16yz .
\]

**Theorem (The signed congruence and the next digit).**
For every positive squarefree \(n\equiv7\bmod12\),
\[
 \boxed{c(-n)\equiv n^7L(-13,\chi_{3n})\pmod{27}.}                \tag{1}
\]
In fact let \(\mathcal H_{14}=\sum H(14,m)q^m\) be Cohen's series,
let \(U_3\) take the coefficients at \(3n\) to \(n\), and let
\(\pi\) retain \(n\equiv1\bmod3\). Write
\[
 F=\pi U_3\mathcal H_{14},\qquad S=\partial^7 F,\qquad
 X=1-\theta(3z)^4,\qquad
 P(X)=-1+X^5+X^6-X^7+X^8-X^{10}-X^{18}.
\]
Then in \(\mathbf Z_{(3)}[[q]]\)
\[
 \boxed{g-S\equiv27gP(X)\pmod{81}.}                              \tag{2}
\]
This includes imprimitive coefficients, as well as even indices.
In particular the divided discrepancy \((g-S)/27\bmod3\) is
\[
 R=gP(X)\bmod3=-q^4+q^7-q^{19}-q^{28}-q^{31}+q^{40}+\cdots .
\]
It is the reduction of a holomorphic form of weight \(75/2\) on
\(\Gamma_0(108)\) with trivial theta character, given below.
Formula (2) also gives the recovery formula \(g\equiv S(1+27P(X))\bmod81\).
The correction can therefore be computed without using the unknown coefficient
of \(g\). A constant cannot replace \(P\), as the terms at 7 and 19 show.

The main step is to differentiate against a weight-one theta series supported
on multiples of 27. Its derivatives vanish modulo 81, and its undifferentiated
factor cancels as a unit. The proof uses no central-value theorem, rank
converse or BSD input. The [Selmer consequence](#class-numbers-and-the-selmer-plane)
and the [Hecke interpretation](#the-trace-defect-at-81) are separate.

## A modular comparison at level 324

Use the usual theta factor \(J=\epsilon_d^{-1}(\frac cd)(cz+d)^{1/2}\)
for \(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\)
in \(\Gamma_0(4)\), with \(\epsilon_d=1,i\) for \(d=1,3\bmod4\),
respectively. Then \(J^2=\chi_{-4}(d)(cz+d)\), \(J^4=(cz+d)^2\).
Weight \(k\) with theta character \(\chi\) means factor
\(\chi(d)J^{2k}\) for half-odd-integral \(k\).
For the multiplier and even lattice theta theorem see
[Gangl, Remark 7.10 and Theorem 7.17](https://www.maths.dur.ac.uk/users/herbert.gangl/MF-2014/MFLecture7-easyreading.pdf).
The latter gives weight \(r/2\) and character of
\((-1)^{r/2}\det M\) for a positive definite even Gram matrix \(M\)
of even rank \(r\) on \(\Gamma_0(N)\) when \(NM^{-1}\) is even integral.

In particular \(g\theta\) has weight two and trivial character at 108.
Indeed, writing \(Q_i(v)=v^t M_i v\), both \(M_i\) have determinant
\(54^2\), positive leading minors, and \(54M_i^{-1}\) even integral.
Adjoining one square gives Gram matrix \(2M_i\oplus(2)\) with square
determinant and level dividing 108. Thus \(g\) has factor \(J^3\)
by cancellation. Holomorphy at cusps also follows directly from the
ternary sums, which are \(O(y^{-3/2})\) as \(y=\Im z\to0\) uniformly
in the real part. This gives bounded expansions after slashing at
finite cusps. Use also
\[
 A(z)=\sum_{x,y\in\mathbf Z}q^{x^2+xy+y^2},\qquad W(z)=A(27z).
\]
The Gram matrix of \(A\) is \(\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\).
Thus \(A,W\) have integral weight one, character \(\chi_{-3}\) and
levels dividing 3 and 81. Rotation \((x,y)\mapsto(-y,x+y)\) has
orbits of length six off zero. In particular
\[
 A\equiv W\equiv1\bmod3,\quad A^{27}\equiv1\bmod81,\quad
 \partial^j W\equiv0\bmod81\quad(j\ge1).                         \tag{3}
\]
Cubing improves precision by at least one power of three, and every
positive exponent of \(W\) is a multiple of 27.

For Cohen's theorem use [Su, Theorem 9.1, pp. 26–27](https://arxiv.org/pdf/1403.7662v2#page=26),
with \(F_{\rm base}=\mathbf Q,\ \kappa=14,\ \chi'=1\), including the
membership in the plus space just before the theorem. This gives factor
\(J^{29}\) on \(\Gamma_0(4)\), constant term \(\zeta(-27)\), and zero
unless \(m\equiv0,1\bmod4\). For positive \(m=Df^2\) with \(D\) a
fundamental discriminant (allowing \(1\)),
\[
 H(14,m)=L(-13,\chi_D)
 \sum_{b\mid f}\mu(b)\chi_D(b)b^{13}\sigma_{27}(f/b).              \tag{4}
\]
Here \(\sigma_j(u)=\sum_{e\mid u}e^j\). On the support of \(F\),
\(m=3n\) has \(v_3(m)=1\), so \(v_3(D)=1\) and \(D>1\).
In the Bernoulli formula
\[
 -14D L(-13,\chi_D)=
 \sum_{a=1}^D\chi_D(a)D^{14} B_{14}(a/D)
\]
the terms of \(D^{14}B_{14}(a/D)\) other than \(a^{14}\) are in
\(3\mathbf Z_{(3)}\). Indeed \(B_1=-1/2\), and the even Bernoulli
numbers through 14 have at most one factor of 3 in the denominator.
Where \(\chi_D(a)\ne0\), \(a^{14}\equiv1\bmod3\), and the character
sums to zero. Thus \(F\) is 3-integral. The displayed Bernoulli formula
follows by grouping the Dirichlet series into Hurwitz zeta functions,
using \(\zeta(-13,x)=-B_{14}(x)/14\) from the generating function.
There is a common denominator prime to three. Indeed, after multiplying
the sum by 30, all terms except \(30\sum\chi_D(a)a^{14}\) are integral
multiples of \(D\), by the coefficients of \(B_{14}(x)\). For each prime
\(p>3\) dividing \(D\), this last sum vanishes modulo \(p\) by the
Chinese remainder theorem, since the nontrivial local factor at 3
sums to zero. Such \(p\) occur only to the first power, and the 2-part
of \(D\) divides 8. Thus \(14\cdot 10\cdot8\) suffices for \(F\).

To check the character of \(F\), let \(f=\mathcal H_{14}\) and
\(\xi=e^{2\pi i/3}\). Then
\[
 F(z)=\tfrac19\sum_{s\bmod9}\xi^{-s} f((z+s/3)/3).
\]
For \(\gamma\in\Gamma_0(108)\) put
\(L_s=\left(\begin{smallmatrix}1&s/3\\0&3\end{smallmatrix}\right)\).
Choose \(t\) by \(at\equiv3b+sd\bmod9\).
The matrix \(L_s\gamma L_t^{-1}\) has bottom row
\((3c,d-ct/3)\) and top row
\((a+sc/3,(3b+sd-at-sct/3)/9)\). It lies in \(\Gamma_0(4)\).
The substitution permutes \(s\bmod9\) with \(t\equiv s\bmod3\).
For \(c>0\), the quadratic symbol with numerator \(3c\) has conductor
dividing \(c/3\), since its odd part uses only the distinct odd primes
of \(c\), and the 2-part divides 4 if \(v_2(c)=2\) and 8 otherwise.
Both denominators are coprime to \(3c\). Thus the theta factor at
\(L_tz\) equals \((\frac3d)J(\gamma,z)\). Translations and \(-I\)
handle the remaining signs. The rational changes of variable preserve
holomorphy at the cusps, by factoring the matrix at each cusp into
an integral unimodular matrix and an upper triangular one of positive
determinant. Hence \(F\) has weight \(29/2\) and character \(\chi_{12}\)
at 108.

## Seven derivatives and the correction polynomial

On \(\Gamma_0(324)\) take the seventh Rankin–Cohen bracket
\[
 J_7=\sum_{j=0}^7(-1)^j {7\choose j}{41/2\choose j}
                (\partial^j W)(\partial^{7-j} F).
\]
Its first term is \(WS\). The binomial coefficients are 3-integral,
since any 3-adic integer can be approximated by nonnegative integers
and each binomial polynomial is continuous over \(\mathbf Q_3\).
Thus \(J_7\equiv WS\bmod81\).

Here are details of modularity to account for the half weight.
For a factor \(\rho(\gamma)(cz+d)^k\), stripping
\(\rho(\gamma)(cz+d)^{k+2m}\) from the transform of \(\partial^m f\)
gives by differentiation
\[
 \sum_{u=0}^m {m\choose u}(k+u)_{m-u}
 \left(\frac{c}{2\pi i(cz+d)}\right)^{m-u}\partial^u f
\]
with rising factorials. Apply this to both factors. For fixed
\(u,v\) derivatives left on \(W,F\), the dependence of the summand
on \(j\) reduces to \((-1)^j/((j-u)!(7-j-v)!)\), times a common
factor. The sum vanishes for \(u+v<7\). The same chain rule for
slash transforms gives the bracket of the cusp expansions, with
no negative exponents. The resulting factor is
\(\chi_{-3}(d)\chi_{12}(d)J^{29}(cz+d)^{15}=J^{59}\),
since \(\chi_{-3}\chi_{12}=\chi_{-4}\). Thus the weight is \(59/2\)
with trivial theta character. Both the character change and the
derivative correction matter.

To realize \(R\) as one modular form, put \(Y=A^2-\theta(3z)^4\)
and write \(P(X)=\sum p_j X^j\). Set
\[
 C=\sum_{j=0}^{18} p_j Y^j A^{36-2j}.
\]
Both \(A^2\) and \(\theta(3z)^4\) have weight two with trivial
character at level 12. Hence \(C\) has weight 36 there and reduces to
\(P(X)\bmod3\). The promised representative is \(gC\).
One way to find the polynomial is to expand
\((g-S)/(27g)\) at infinity, provisionally on a finite prefix.
Since \(g\) starts at \(q^4\) with coefficient 1 and
\(X\equiv q^3+O(q^6)\bmod3\), successively cancelling the coefficients
at \(q^{3j}\) through \(j=18\) fixes this candidate. No divisibility
or degree assumption from that search enters the proof.

Now compare
\[
 M=\theta\big(g W A^{35}-A^8 J_7-27g C\big)
       \in M_{38}(\Gamma_0(324),1).
\]
Indeed \(W A^{35}\) has trivial character and \(J^4=(cz+d)^2\).
By (3) and \(WA^8\equiv1\bmod3\),
\[
 M\equiv\theta W A^8\big(g-S-27gP(X)\big)\pmod{81}.
\]
The multiplier on the right has constant term one. Since
\([{\rm SL}_2(\mathbf Z):\Gamma_0(324)]=324(1+1/2)(1+1/3)=648\),
the bound is \(38\cdot648/12=2052\).
The [exact computation](#exact-replay) checks every coefficient of
the parenthesis from 0 through 2052, including all 342 eligible
indices, 108 of them with \(f>1\) in (4). This proves the same
vanishing for \(M\) through the bound. Clear the common denominator
prime to three and apply [Sturm, Theorem 1](sources/sturm-congruence-1987-theorem-preview.pdf#page=2)
modulo three. Divide the resulting integral form by three and repeat,
four applications in total. This proves \(M\equiv0\bmod81\)
globally, whence (2) by cancellation. For the squarefree \(n\)
in (1), \(3n\) is fundamental, so (4) gives (1). \(\square\)

## Relation to the classical congruence

**Proposition (Normalization).**
Let \(a(n)=[q^n]\eta(6z)\eta(18z)\theta(3z)\). For all positive
\(n\equiv3\bmod4\),
\[
 a(n)=
 \begin{cases}
  c(-n)&n\equiv7\bmod8,\\
  3c(-n)&n\equiv3\bmod8.
 \end{cases}                                                     \tag{5}
\]
Thus on our squarefree progression the signed coefficient is exactly
Nekovář's \(c^0(-n)\).

*Proof.* The eta product times theta is \(F_-\) of
[Nekovář, Propositions 6.3–6.4 and p. 16](sources/nekovar-class-numbers-shimura.pdf#page=14),
of weight \(3/2\), level 108 and trivial theta character.
Project the two differences in (5) onto the respective classes
modulo 8 by averaging translates by \(s/8\) with phases
\(e^{-2\pi irs/8}\) for \(r=7,3\).
Each projection has the same factor on \(\Gamma_0(1728)\).
For \(c>0\) take \(t=s\). Conjugating as above with translations
\(z\mapsto z+s/8\) and \(z\mapsto z-t/8\) gives bottom row
\((c,d-ct/8)\) and integral top row since \(64\mid c\) and
\(a\equiv d\bmod8\) for the matrix entries. The symbol of numerator
\(c\) and \(\epsilon_d\) are unchanged since \(c/8\) is divisible by
8 and all odd primes dividing \(c\). Again translations and \(-I\)
handle the remaining signs. Multiplying by \(\theta\)
gives weight two and trivial character. Its bound is
\(2\cdot3456/12=576\), and the checker verifies (5) exactly through
that index. Apply Sturm at every prime and cancel \(\theta\).
The definition following Proposition 6.4 divides the raw coefficient
by three exactly for \(-n\equiv5\bmod8\). \(\square\)

[Nekovář, Proposition 7.2 and (7.1)](sources/nekovar-class-numbers-shimura.pdf#page=18)
covers the unscaled negative class and poses the broader question.
[Ono, case (i)](https://uva.theopenscholar.com/files/ken-ono/files/032.pdf)
proves the missing negative case \(n\equiv19\bmod24\) by comparison
with three squares after division by three. In particular his positive
case (ii) concerns a different series. A close methodological precedent is
[Kazalicki, Proposition 4.8(c)](https://web.math.pmf.unizg.hr/~mkazal/reprints/values.pdf#page=19).
It compares the weight-\(13/2\) form for \(\Delta\) modulo 81 with
a multiple of the first derivative of \(U_3\mathcal H_{13}\) and a square-supported term.
The conductor-27 comparison here has a different weight, derivative
and correction. These comparisons do not establish priority.

## Class numbers and the Selmer plane

**Corollary (A signed test for the three-primary group).**
For squarefree \(n\equiv7\bmod12\), write \(B=L(-1,\chi_{3n})\),
\(H=h(-n)\) and \(r=\dim_{\mathbf F_3}\mathrm{Cl}(\mathbf Q(\sqrt{-n}))[3]\).
Then
\[
 c(-n)\equiv n^7(4B-6H)\pmod{27},\qquad c(-n)\equiv-H\bmod3.
\]
If \(r=1\), put \(E=E_{-n}:y^2=x^3-16n^3\). Then
\[
 \operatorname{rank}E(\mathbf Q)=0,\quad
 \Sha(E/\mathbf Q)[3^\infty]\simeq C_9\oplus C_9
 \quad\Longleftrightarrow\quad c(-n)\equiv\pm9\bmod27.
\]
Likewise valuation one gives exactly rank zero and \(C_3^2\)
on this plane, and \(27\mid c(-n)\) is equivalent to full image
from 27-Selmer in 3-Selmer.

*Proof.* Apply [the shifted sum, (7) and its proof](HECKE_TATE_FOURTEEN_TWISTS.md#a-short-sum-for-the-exponent).
In its notation \(B=2nH-6U\), giving the reduction modulo three.
Since \(n\) is a unit at three, (1) identifies the two valuations
truncated at three, with \(v_3(0)=\infty\). Apply the
[exponent-nine theorem and image table](HECKE_TATE_FOURTEEN_TWISTS.md).
For the converse at valuation one, rank zero with \(C_3^2\)
forces zero reduction from nine by Kummer. \(\square\)

For example, the following residues use the sign \(g-S\).

| \(n\) | \(c(-n)\) | \([q^n]S\bmod81\) | \([q^n]R\bmod3\) |
|---:|---:|---:|---:|
| 7 | −1 | 53 | 1 |
| 19 | −1 | 26 | 2 |
| 31 | 0 | 27 | 2 |
| 43 | 2 | 2 | 0 |
| 139 | 3 | 57 | 1 |
| 199 | −3 | 51 | 1 |
| 1399 | 0 | 54 | 1 |
| 3559 | 9 | 36 | 2 |

Already \(n=7\) rules out 81 in (1). At 1399 the correction is
\(54+27\cdot1\equiv0\bmod81\), whereas the scalar has valuation three.
At 3559 it gives \(36+27\cdot2\equiv9\bmod81\).
The [certified classes and points](HECKE_TATE_FOURTEEN_TWISTS.md#the-break-at-81)
give \(r=1\) in both cases and rank two at \(-1399\).

## The trace defect at 81

**Proposition (A nontrivial Hecke extension).**
Restrict to \(n\equiv3\bmod4\) by using a subscript \(o\) on
\(g,S,R\). For \(p>3\) prime let \(a_p\) be the conductor-27
eigenvalue, and use the weight-\(3/2\) coefficient operator
\[
 (T_{p^2}b)_n=b_{p^2 n}+\left(\frac{-n}{p}\right)b_n+p b_{n/p^2},
\]
with zero at nonintegral indices. This is also the reduction of
the weight-\(75/2\) formula on the projection of \(gC\) as in (5),
since
\(p^{36}\equiv1\bmod3\) and \(p^{73}\equiv p\bmod3\). In \(\mathbf F_3[[q]]\),
\[
 (T_{p^2}-a_p)R_o=\delta_p g_o,\qquad
 \delta_p=\frac{a_p-p^{14}(1+p^{27})}{27}\bmod3.                  \tag{6}
\]
For \(p\equiv2\bmod3\) the defect is zero. For \(p\equiv1\bmod3\)
write \(a_p=2u,\ p=u^2+27v^2,\ u\equiv1\bmod3\) in
\(\mathbf Z_3\) as in the CM matrix calculation. Then
\[
                         \delta_p=-v^2\bmod3.
\]
At 7 this is \(-1\), so the two series span a two-dimensional
space on which \(T_{49}\) has a nontrivial Jordan block.

*Proof.* By (5) and [Nekovář, Proposition 6.4](sources/nekovar-class-numbers-shimura.pdf#page=15),
\(T_{p^2}g_o=a_pg_o\), since \(p^2\equiv1\bmod8\) preserves the
normalizing factor. The coefficient convention is
[Purkait, Theorem 4, citing Shimura, Theorem 1.7](https://arxiv.org/pdf/1208.4326v1).
On the other side (4) gives
\[
 S_{p^2n}+p^{27}\left(\frac{3n}p\right)S_n+p^{55}S_{n/p^2}
       =p^{14}(1+p^{27})S_n.                                    \tag{7}
\]
Indeed the local divisor factors for \(p^e\Vert f\) are
\(\sigma_{27}(p^e)-\chi_D(p)p^{13}\sigma_{27}(p^{e-1})\),
with the second term omitted for \(e=0\). They obey the two-term
recursion with multipliers \(1+p^{27},-p^{27}\) for \(e\ge1\),
and at \(e=0\) the middle symbol supplies the missing term.
Multiplication by \((p^2n)^7\) gives (7), also valid off the
support by preservation of the residue classes.

Euler's theorem and reduction modulo three give
\(p^{27}\equiv\chi_{-3}(p)\) and \(p^{55}\equiv p\bmod81\).
Thus the left side of (7) agrees with \(T_{p^2}S\) modulo 81.
By (2) and \(c(-7)=-1\), the two
eigenvalues agree modulo 27. Subtract and divide by 27 to get (6).

For clarity, the trace and determinant can be read from
[Nekovář, §5](sources/nekovar-class-numbers-shimura.pdf#page=12).
There is no norm \(p\) for inert \(p\), so \(a_p=0\) and
\(1+p^{27}\equiv0\bmod81\). At a split prime the two generators
congruent to 1 modulo 3 are conjugate, with trace \(a_p\).
Indeed the Eisenstein integers are norm-Euclidean, and their six units
are distinct modulo 3 and exhaust the units there. Writing one generator
as \(u+3v\sqrt{-3}\) gives the asserted parameters, allowing halves.
Since \(p^{27}\equiv1\bmod81\) and \(u+p^{14}\equiv2\bmod3\),
\[
 \frac{2u-2p^{14}}{27}
 =\frac{2(u^2-p^{28})}{27(u+p^{14})}
 \equiv -v^2\bmod3.
\]
At 7 one has \(u=-1/2,\ v=\pm1/2\). This proves the nontriviality
and independence in (6). \(\square\)

This is the same lost term as in
[the untwisted representation (5)](HECKE_TATE_FOURTEEN_TWISTS.md#why-the-scalar-tests-the-whole-plane).
For split Frobenius the characteristic polynomial has trace \(2u_g\)
and determinant \(u_g^2+27v_g^2=p\). The curve used there is
3-isogenous to \(y^2=x^3-432\), the model of the Fermat cubic
obtained by scaling \(Y^2=4X^3-27\). The map on \(y^2=x^3+b\)
is \(((x^3+4b)/x^2,y(x^3-8b)/x^3)\) with \(b=16\).
Thus \(u_g=u\) and \(v_g^2=v^2\bmod3\). Formula (6) sees this
failure of scalar continuation in the Hecke action. The [weight-one comparison](HECKE_THETA_ARTIN.md)
identifies the divided Shimura lift and recovers the squarefree
coefficients in the space above. The fourth Selmer pairing splits
into scalar and cubic terms. Whether their sum vanishes exactly
when \(81\mid c(-n)\) on the indicated plane remains
[open](HECKE_THETA_ARTIN.md#the-remaining-comparison).

## Exact replay

From the repository root with PARI/GP 2.15.4 run the
[checker](hecke-slice-profiles/replay/theta_tate.gp).

~~~sh
gp -q -f -s 128M research/arithmetic/hecke-slice-profiles/replay/theta_tate.gp </dev/null
~~~

For each \(Q(v)=v^t Mv\), Cauchy–Schwarz bounds
\(v_i^2\le3559(M^{-1})_{ii}\) when \(Q(v)\le3559\). The checker
counts the whole box, compares with twice the half-count from
`qfrep`, and checks all 16 applicable signs in Table 1.
For (2) it uses rational Bernoulli sums and (4), cross-checking
each projected input against `mfEH(29/2)`. It multiplies truncated
series for the correction, including the constant \(-1\) of \(P\).
For (5) it uses the finite Euler products through 576. All tests passed
internally, with 234 fundamental \(3n\) among the 342 eligible indices
through 2052, including 158 odd squarefree \(n\). The displayed controls
also passed. These finite checks give global conclusions only with
the transformation and Sturm arguments above. Independent replay,
external review and priority remain separate.
