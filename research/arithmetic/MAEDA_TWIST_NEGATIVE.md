# Complete nonvanishing for negative discriminants prime to three

**Theorem M82 (Negative discriminant comparison).**
Let \(D<0\) be fundamental with \(D\equiv2\bmod3\), and put \(n=-D\).
For every normalized level-one cusp eigenform \(f\) of weight
\(k=2w\ge12\) with \(w\) odd, let \(c_f(j)\) denote the coefficients
of a nonzero corresponding Kohnen plus form of weight \(w+1/2\).
Then \(c_f(7)\ne0\), and at every prime \(\mathfrak p\) of the Hecke
field above three the following ratio is integral and satisfies
\[
  \frac{c_f(n)}{c_f(7)}
  \equiv L(0,\chi_D)=\frac{2h(D)}{\#\mathcal O_D^\times}
                                  \pmod{\mathfrak p}.
\]
Here \(h(D)\) is the class number of the maximal order \(\mathcal O_D\)
of \(\mathbb Q(\sqrt D)\). In particular \(3\nmid h(D)\) suffices for
\(L(f\otimes\chi_D,w)\ne0\) for **every** such eigenform in **every**
admissible weight. The right side is \(h(D)\) except at \(D=-4\),
where it is \(1/2\).

Take the auxiliary discriminant \(-11\). The products \(-11D\) lie
on the nonsplit surface of [M78](MAEDA_TWIST_THREE.md). A determinant
character transports the bound on the depth of the period to the
other weight parity. The genus sum at \(77=(-11)(-7)\) then detects
the resulting line on a single edge. The reference coefficient in
weight eighteen comes from a bracket whose reduction involves only
the constant term and the indices \(3a^2\) of a Cohen series.

## The period in the other weight parity

*Proof of M82.* Keep \(m=w-1\), now even, and the notation
\(Q=[a,b,c]=aX^2+2bXY+cY^2\), \(Q*g=(Q\circ g)/\det g\) of
[M78.1](MAEDA_TWIST_THREE.md#a-period-congruence-at-three).
Take the same odd part in \(b\),
\[
 H(Q)=\frac12\int_0^{i\infty}f(z)
                  \big(Q(z,1)^m-Q(-z,1)^m\big)\,dz.
\]
Its coefficient of \(a^{m-1}b\) is \(2m\int_0^{i\infty}f(z)z^{2m-1}\,dz\),
a nonzero multiple of \(L(f,k-2)\). Indeed \(k-2>k/2+1\), where
the Dirichlet series and Euler product converge absolutely, using
\(a_j(f)=O_f(j^{k/2})\) by Fourier inversion at height \(1/j\)
and boundedness of \(y^{k/2}|f(z)|\). Termwise Mellin integration
is therefore valid. The local series multiply their quadratic Hecke
polynomials to 1, so the absolutely convergent product is nonzero.

Choose a Hecke-field linear functional on the span of the coefficients
nonzero on this coefficient. As in M78.1, the image polynomial \(P\)
can be scaled so its values on \(\mathcal Q=\{ac-b^2=1\}\) over
\(\mathbb Z_3\) are integral with nonzero reduction \(h\).
Homogeneity gives \(h(-Q)=h(Q)\). In the right relations (A) of
M78.1 the only change is \(h(Q*R)=-h(Q)\), since \(R\) reflects
the cross coefficient and its determinant now contributes sign \(+1\).
In particular the edge and reflected-edge proof of (A) still uses
\(k=2m+2\) and Hecke scalars \(\ell^{-m}a_\ell(f)\) at \(\ell=2,7\).

On \(\mathrm{PGL}_2(\mathbb Z_3)\) put
\[
 F(g)=h([1,0,1]*g),\qquad F'(g)=(\det g\bmod3) F(g).
\]
The character is well-defined since squares of units reduce to 1.
For \(F'\) the signs at \(S,R\) are \(-1,+1\). The triangle is
unchanged and the two Hecke scalars are multiplied by \(\ell\bmod3\).
Left invariance under
\(\tau=\left(\begin{smallmatrix}1&3\\-3&1\end{smallmatrix}\right)\)
is preserved. The [group calculation in M78.1](MAEDA_TWIST_THREE.md#why-the-modulus-is-bounded)
uses precisely these right relations with initially unknown scalars
and this single left invariance. Thus the scalars for \(F'\) are
\(1+\ell\), and \(F'\) factors modulo 27. The same holds for \(F\)
since \(\ell(1+\ell)=1+\ell\bmod3\). The triangular representatives
in M78.1 now give this modulus for \(h\).

Use one variable for each of the 243 forms
\[
  [a,b,(1+b^2)/a]\pmod{27},\qquad a\equiv1\bmod3.
\]
Negate any output with leading coefficient \(2\bmod3\) **without**
changing its value. This accounts for every form since \(1+b^2\)
is a unit. The [exact rank test](check_maeda_twist_negative.py)
over \(\mathbb F_3\) appends all rows of each kind on these inputs.

| Equations appended | Cumulative rank |
|---|---:|
| \(S\) with sign \(-1\) | 131 |
| Triangle | 211 |
| \(R\) with sign \(-1\) | 231 |
| Hecke at 2 | 241 |
| Hecke at 7 | 242 |
| Evaluation at \([1,18,1]\) | 243 |

All ranks persist over residue-field extensions. Hence there is a
unique solution of the first five sets of equations normalized to
value 1 at \([1,18,1]\). Rescale \(P\) by a unit to achieve this.
Its reduction is independent of \(f,w,\mathfrak p\).

## The cycle at discriminant 77

Write \(d=-11\), \(\Delta=dD\), so \(\Delta>0\) and
\(\Delta\equiv2\bmod3\) is nonsquare. Sum over proper classes of
integral forms \(Q=aX^2+BXY+cY^2\) of discriminant \(\Delta\).
Write \(\omega_d(Q)=\chi_d(r)\) if \(Q\) represents an integer \(r\)
prime to 11, and zero if all coefficients are divisible by 11.
This is well-defined since a nonzero form of discriminant zero
modulo 11 is a scalar times a square there, and
\(\chi_{-11}(r)=(r/11)\). Even when \(11\mid D\) every contributing
form is primitive. Indeed if \(g>1\) divides the content, then
\(\Delta/g^2\) is a discriminant. Removing the common prime
discriminant \(-11\) from \(D\) gives \(\Delta/11^2\) fundamental
when \(11\mid D\), and otherwise \(\Delta\) itself is fundamental.
Thus only content 11 could intervene, and the character kills it.

The coefficient at \(n\) of the \(d\)-th Shintani lift, up to a
common nonzero factor independent of \(D\), is
\[
 C_f(D)=\sum_{[Q]}\omega_d(Q)
             \int_{\gamma_Q\infty}^{\infty} f(z)Q(z,1)^m\,dz ,
 \qquad
 \gamma_Q=\begin{pmatrix}(t-Bu)/2&-cu\\au&(t+Bu)/2\end{pmatrix}
\]
with \(t,u>0\) the first Pell solution \(t^2-\Delta u^2=4\).
See [Bringmann–Guerzhoy–Kane (1.1), (3.1), (3.5)](https://www.mi.uni-koeln.de/Bringmann/Shintani.pdf#page=2).
The two discriminant powers cancel in (1.1). Their translating
matrix is \(\gamma_Q^{-1}\), so their arc from a point to its
translate gives this orientation by invariance of the differential
and the cusp limit of [M78](MAEDA_TWIST_THREE.md#passing-from-edges-to-shintani-cycles).
For adjointness and the Fourier formula see also
[Casazza–de Vera-Piquero, §2.2, (9)–(13)](https://arxiv.org/pdf/1912.05655#page=7)
at \(N=N_0=N_1=1\), trivial character, parameter \(w\) and
\((-1)^w d>0\). There is only the term with divisor 1, with overall
factor \((-1)^{\lfloor w/2\rfloor}2^w\). No coprimality between
\(d\) and \(D\) is required. The lift is in the corresponding plus
eigenline, possibly zero. This also follows by adjointness since
the Shimura map takes each plus eigenform to a multiple of its own
normalized level-one eigenform. We use the decomposition, Hecke
field of definition and nonvanishing equivalence in
[Xue, (1.4)–(1.5)](https://arxiv.org/pdf/2612.44072#page=2).

Reflection \(Q\mapsto Q\circ R\) preserves the genus character
and reverses the translated path as in M78. Thus we may evaluate
the sum by adding the odd periods \(H(Q\circ e)\) on the unimodular
edges \(e\) of these paths, with the genus weights. After the linear
functional and scaling, its image is integral with residue
\[
 \sum_{[Q]}\omega_d(Q)\sum_e h(s_\Delta Q\circ e),
 \qquad s_\Delta\in1+3\mathbb Z_3,\quad s_\Delta^2\Delta=-4.
\]
Indeed the scale \(s_\Delta\) exists by simple-root lifting, and
homogeneity introduces only \(s_\Delta^{-m}\equiv1\bmod3\).
The use of \(s_\Delta\) occurs in the completion after projection.

At \(\Delta=77\) there are just the classes of
\(\pm Q_0\), \(Q_0=X^2+XY-19Y^2\). Minimize \(|a|\) and
translate to \(|B|\le |a|\). Then \(4a^2\le |B^2-77|\), hence
\(|a|\le4\). Even \(a\) is impossible modulo eight and
\(3\mid a\) impossible modulo three. Translation at \(|a|=1\)
gives the claimed forms, distinguished by \(\omega_d(\pm Q_0)=\pm1\).
The first solution \((t,u)=(9,1)\) gives \(\gamma_{Q_0}\infty=4\).
The single edge from 4 to infinity replaces \(X\) by \(X+4Y\),
yielding \(X^2+9XY+Y^2\). Since \(s_{77}\equiv1\bmod27\),
the half-cross coordinates are \([1,18,1]\) modulo 27.
The negative class has inverse translation, the same integrand
as \(m\) is even, and opposite character, so doubles the first
contribution. The normalized residue is therefore 2.

This proves \(C_f(-7)\ne0\), hence \(c_f(7)\ne0\). The identity
\(C_f(D)=(c_f(n)/c_f(7)) C_f(-7)\) has multiplier in the Hecke
field. It survives the projection. Dividing by the unit at \(-7\)
proves integrality and independence of the residue from the eigenform
and its weight.

## Evaluation by a bracket in weight eighteen

Let \(H_3=\sum_{j\ge0} A(j)q^j\) be the Cohen series of weight \(7/2\),
\(E=E_4(q^4)=1+240\sum_{r>0}\sigma_3(r)q^{4r}\), and
\(\mathcal D=q\,d/dq\). By [Su, Theorem 9.1](sources/su-kohnen-plus-1403.7662v2.pdf#page=26)
at \(\mathbb Q\), parameter 3 and trivial character,
\(A(0)=\zeta(-5)=-1/252\), and when \(-j=D' a^2\) with \(D'\)
fundamental, \(a>0\),
\[
 A(j)=L(-2,\chi_{D'})\sum_{b\mid a}\mu(b)\chi_{D'}(b)b^2\sigma_5(a/b).
\]
Other positive coefficients vanish. Form
\[
 G=3(7H_3\mathcal DE-8E\mathcal DH_3)=\sum_j C(j)q^j.
\]
This first Rankin–Cohen bracket is cuspidal of weight \(19/2\).
The extra derivative terms cancel since \(7\cdot4=8\cdot(7/2)\),
and at every cusp the resulting bracket of the transformed
holomorphic series has zero constant term. Support is \(0,3\bmod4\),
so \(G\) is in the plus space. We have \(A(3)=-2/9,\ A(7)=-16/7\),
hence \(C(7)=3(-56 A(7)+240(28-24) A(3))=-256\).
This gives a generator since the corresponding level-one cusp
space of weight eighteen has dimension one.

For \(D'\ne-3\) the number \(L(-2,\chi_{D'})\) is integral at three.
In fact, writing \(N=|D'|\), \(S_i=\sum_{x=1}^N x^i\chi_{D'}(x)\),
the Bernoulli formula gives
\[
 L(-2,\chi_{D'})=-S_3/(3N)+S_2/2-NS_1/6.
\]
If \(3\nmid N\) use \(S_3\equiv S_1\bmod3\). If \(3\mid N\),
then \(3\parallel N\) and \(x^3\equiv\chi_{-3}(x)\bmod9\).
Thus \(S_3\equiv0\bmod9\) by the Chinese remainder theorem since
\(\chi_{D'/(-3)}\) is nontrivial. For \(D'=-3\),
\[
 9A(3a^2)\equiv1\pmod3,\qquad 9A(0)\equiv2\pmod3.
\]
Indeed each local factor in the divisor sum at \(p^j\), \(j\ge1\),
is \(\sigma_5(p^j)-\chi_{-3}(p)p^2\sigma_5(p^{j-1})\equiv1\bmod3\),
also for \(p=3\).

Since \(n\equiv1\bmod3\), the term \(-24n A(n)\) vanishes modulo
three. For \(r>0\) a term at \(j+4r=n\) contributes
\(80(7\cdot4r-8j)\sigma_3(r)\cdot9A(j)\).
Only \(j=3a^2\) can survive, including \(a=0\). There
\(7\cdot4r-8j\equiv n\bmod3\). Counting both signs when
\(a\ne0\), and using \(80\equiv2\bmod3\), gives
\[
 C(n)\equiv n\!\!\sum_{\substack{3a^2+4r=n\\a\in\mathbb Z,\ r>0}}
                 \sigma_1(r)
       \equiv -5nL(-1,\chi_{3n})\pmod3 .
\]
For the last equality \(3n=(-3)D\) is a positive fundamental
discriminant. Apply [Zagier, §2, (3) and (7)](https://people.mpim-bonn.mpg.de/zagier/files/scanned/QuadraticToModularFunctions/fulltext.pdf#page=4)
to \(x^2+4t=3n\), \(t>0\). If \(3\nmid x\) then \(t\equiv2\bmod3\)
and \(\sigma_1(t)\equiv0\bmod3\) by pairing divisors \(b,t/b\).
Otherwise \(x=3a,\ t=3r\) and \(\sigma_1(3r)\equiv\sigma_1(r)\bmod3\).

Finally write \(\chi=\chi_D,\ S=\sum_{x=1}^n x\chi(x)\), and let
\(B_i\) sum \(\chi(x)\) over the same range with \(x\equiv i\bmod3\).
Oddness gives \(B_2=0,\ B_1=-B_0\). Multiplication by three modulo
\(n\), with \(\chi(3)=-1\), gives
\[
 -S=3S-n\sum_{x=1}^n\lfloor3x/n\rfloor\chi(x)=3S-2nB_0.
\]
Indeed the middle third sums to zero and the last third sums to
\(-\sum_{x<n/3}\chi(x)=B_0\).
In the Bernoulli sum for \(L(-1,\chi_{3n})\), group terms \(x+jn\)
for \(j=0,1,2\). The sums of \(\chi_{-3}(x+jn)\) with weights
\(1,j,j^2\) are respectively zero, \((-1,-1,2)\) and
\((-3,-1,4)\) by residue class of \(x\). Thus
\[
 L(-1,\chi_{3n})
 =-\frac1{6n}\sum_{x=1}^n\chi(x)\sum_{j=0}^2(x+jn)^2\chi_{-3}(x+jn)
 =\frac{S+nB_0}{3}-\!\!\sum_{x\equiv2\ (3)}x\chi(x)
 \equiv S\equiv -L(0,\chi_D)\pmod3 .
\]
Here \(nB_0=2S\) is an exact equality before division and
\(L(0,\chi_D)=-S/n\). Now \(C(7)=-256\equiv-1\bmod3\), giving
the asserted ratio. The [class number formula as in M76](MAEDA_TWIST_NONVANISHING.md#a-positive-density-family-beyond-the-unit-criterion)
gives the stated interpretation, with four roots of unity at \(-4\).
This proves M82. \(\square\)

## Density and limits

**Corollary M83 (Negative discriminant density).**
Among negative fundamental discriminants ordered by absolute value,
those outside [Xue's (1.10)](https://arxiv.org/pdf/2612.44072#page=2)
with complete nonvanishing in all admissible weights have lower
natural density at least \(3/16\). The relative lower density is at
least \(1/2\) among those inert at three. Both bounds persist with
any compatible fixed local quadratic algebra conditions at finitely
many primes other than three.

*Proof.* By [Bhargava–Varma, Corollary 4(a) and §5.4](sources/bhargava-varma-1401.5875v1.pdf#page=3)
the mean size of the 3-torsion group is two in this imaginary
quadratic family with inertness at three imposed. The size is one
or at least three, so at least half in lower density have
\(3\nmid h(D)\). Apply M82. As in [M79](MAEDA_TWIST_THREE.md#identifying-the-residue-and-counting-discriminants),
write \(D=t\) or \(4t\) with \(t<0\) squarefree. Each allowed
residue class of \(t\) away from three has eight equally frequent
squarefree lifts modulo nine, three giving \(D\equiv2\bmod3\).
Negating the sieved variable to count by absolute value merely
permutes the classes. The odd parts in Xue's list have at most
two prime factors and density zero by the same estimate as in M79.
Thus the unconditional lower density is at least
\((3/8)(1/2)=3/16\). \(\square\)

The comparison gives no vanishing conclusion at zero residue.

## A test when three splits

**Corollary M86 (Negative split discriminants).**
Let \(D=-n<0\) be fundamental with \(D\equiv1\bmod3\).
For \(f\) as in M82 one has \(c_f(8)\ne0\), and at all primes
above three
\[
             \frac{c_f(n)}{c_f(8)}
              \equiv \frac{L(-1,\chi_{3n})}{3}\pmod{\mathfrak p}.
\]
Both sides are integral there. A nonzero residue again gives
complete nonvanishing. For example \(D=-23\) has
\(L(-1,\chi_{69})=-24\), so the residue is one.

*Proof.* Take the auxiliary discriminant \(-3\) in the genus
formula of M82. Now \(3n\) is fundamental, so all the forms are
primitive. Since \(n\equiv2\bmod3\), use the surface
\(\mathcal Q_1\) and index-three transfer \(W\) of
[M84](MAEDA_TWIST_RAMIFIED.md#the-index-three-sublattice).
For \(Q\in\mathcal Q_1\) let \(\nu(Q)\in\{\pm1\}\) be the sign of
the unique nonzero value represented modulo three. On the scaled
forms this is exactly the genus character \(\omega_{-3}\),
since \(s_{3n}\equiv1\bmod3\) and \(\chi_{-3}(r)=(r/3)\).
For a matrix of unit determinant in \(\mathbb Z_3\) the sign is
multiplied by the residue of its determinant under the star action.
Moreover \(\nu(Q*g_Q)=\nu(Q)\). In fact if \(a\) is a unit the
opposite coefficient after transfer is
\((3+(b-at)^2)/(3a)\equiv1/a\bmod3\) in M84's notation, and
if \(c\) is the unit and \(3\mid a\), then
\(a/3=(3+b^2)/(3c)\equiv1/c\bmod3\).

Use the projected polynomial of M82, now of even degree \(m\),
and average with \(W\). The lattice argument of M84 uses positive
bases, additivity and determinant-one equivariance, all unchanged.
For determinant minus one the equivariance acquires a minus sign
on both sides of the commutation with \(W\), by the \(R\) relation.
The average preserves the genus sum since the sign is unchanged
by the transfer. It is nonzero by the same polynomial test on
\(3\mid a\) as in M84.

Normalize by an edge value of least valuation and multiply the
reduction by \(\nu(Q)\). This yields an odd function under
negation with positive \(R\) sign. The triangle and reversal
are unchanged and Hecke scalars are multiplied by \(\ell\bmod3\).
The resulting function satisfies the right equations used in M84
with initially unknown scalars. It is fixed by \(W\) and vanishes
at \([2,-1,2]\) by the characteristic-zero triangle there.
Thus it lies on the same unique residual line of M84 for \(u=1\).
The genus weights have been absorbed into this function, so its
ordinary cycle traces agree up to a common nonzero residue scalar
with the positive case at discriminant \(3n\). The reference
\(n=8\) gives the unit trace at 24. Taking the quotient and
applying M84 proves the formula. \(\square\)

[M87–M89](MAEDA_TWIST_IWASAWA.md) identify this test with cyclotomic
lambda one and prove a lower proportion of one half for split
discriminants. Together with M83 this gives \(3/8\) for all negative
discriminants. Those divisible by three remain outside these comparisons.

## Exact checks

Run from the repository root with CPython 3.12.3 and the standard library.

    python3 research/arithmetic/check_maeda_twist_negative.py

The [checker](check_maeda_twist_negative.py) reuses the group rank
calculation and edge arithmetic in the [M78 checker](check_maeda_twist_three.py)
and Bernoulli sums in the [dyadic checker](check_maeda_twist_nonvanishing.py).
The internal run passed the degree-four test, the rank table, the
zero test at \([1,0,1]\), direct bracket evaluations at 4 and 7
and the divisor-sum and Bernoulli comparisons at
\(n=4,7,19,31,40,55\). Only the rank calculations are needed for
the uniform proof. Independent review remains open.
