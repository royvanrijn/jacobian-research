# Watkins's conjecture after transvection raises

Watkins's conjecture says that \(2^{\operatorname{rank}E(\mathbb Q)}\) divides the
modular degree \(m_E\). The note on
[prime conductor](HECKE_WATKINS_SCALAR_AT_TWO.md) treated curves of odd prime
conductor. This note adds primes \(q\) of multiplicative reduction at which
\(E[2]\) is unramified and Frobenius is a transvection. Theorem C of Volume I
gives two complementary equations at such a prime. Each pair of equations
moves the congruence ideal of \(E\) by an explicit factor, and no complete
intersection is needed. What is left after the pairs is bounded below by two
further arguments. A form of weight one for \(E[2]\) gives two forms of weight
two modulo 2 that survive every raise. The Atkin–Lehner signs at the primes
ramified in the cubic field act freely. The 2-Selmer group is bounded
separately, by a descent in the cubic field of \(E[2]\).

The [split-prime theorem](HECKE_WATKINS_SPLIT_PRIMES.md) sharpens both
bounds below. It gives \(v_2(m_E)\ge\beta_E+k+r+\mathbf1_{D>0}\)
and \(\operatorname{sel}_2(E)\le s-1+t+r\). Hence \(t+k\ge1+h_2\)
suffices for any \(r\). Under the additional base hypotheses of scalar
level raising, including over 431, each completely split bad prime
contributes a factor of valuation \(1+v_2(n_p)\) before the final
sign-fixed congruence exponent. The transvection formula below uses
the larger base level that retains these primes.

The transvection results, for \(E/\mathbb Q\) of odd squarefree conductor \(N'\) with
\(\operatorname{Gal}(\mathbb Q(E[2])/\mathbb Q)=S_3\) and \(E[2]\) unramified at 2,
with cubic field \(K\):

- Let \(Q\) be the set of bad primes at which Frobenius is a transvection on
  \(E[2]\), and \(n_q=v_q(\Delta_E)\). Then
  \[
   v_2(m_E)=\sum_{q\in Q}\bigl(1+v_2(n_q)\bigr)+\varepsilon_E .
  \]
  Here \(\varepsilon_E\) is the congruence exponent of \(E\) in the Hecke order
  that is new at \(Q\) with the signs of \(E\). Every \(n_q\) is even, so each
  prime of \(Q\) contributes at least two.
- \(\varepsilon_E\ge1\) always. So \(v_2(m_E)\ge2t+1\) for \(t=|Q|\).
- Let \(k\) be the number of bad primes that ramify in \(K\). Then
  \(\varepsilon_E\ge k\) if \(K\) is complex and \(\varepsilon_E\ge k+1\) if
  \(K\) is real. Equality occurs in both cases.
- With \(r\) the number of bad primes with trivial Frobenius on \(E[2]\), and
  \(s=\dim\operatorname{Sel}_2(K_3)\),
  \[
   \operatorname{sel}_2(E)\le s-1+t+2r .
  \]
  This uses no modularity.
- Hence \(2^{\operatorname{sel}_2(E)}\mid m_E\), and Watkins's conjecture holds
  for \(E\), whenever \(t+k\ge1+h_2+2r\) with
  \(h_2=\dim\operatorname{Cl}(K)[2]\). If no bad prime splits completely in
  \(K\) and \(K\) has odd class number, then
  \(2^{\operatorname{sel}_2(E)+\omega(N')-1}\mid m_E\).
- These statements rest on theorems of Volume I that are internal and not
  independently reviewed: Theorem C with its signed exact pairs, and for the
  bound by \(k\) also the residual sign criterion. For real \(K\) they also use
  Wiese's theorem on dihedral representations and the descent from
  \(\Gamma_1\) to \(\Gamma_0\) of Volume I.
- A survey shows no failure of the Selmer bound or Watkins's inequality
  in 228 rows (227 distinct classes), or of the bounds for
  \(\varepsilon_E\) in 513 distinct classes. Integral computations of the
  Hecke blocks at nine levels with complex \(K\) and six with real \(K\)
  confirm the formula for \(v_2(m_E)\) and the bounds for \(\varepsilon_E\)
  exactly, and show that both bounds are attained.
- The older criterion below reaches 201 rows. The split-prime theorem
  reaches all 228, including the 27 classes missed by that criterion.

## What is known

- Allen proves \(2^{s+n-1}\mid m_E\) when \(2\,\|\,N\), \(E[2](\mathbb Q)=0\)
  and every multiplicative discriminant valuation is odd
  ([Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf)). The
  curves here have odd conductor and, when \(t\ge1\), an even multiplicative
  valuation. They lie outside his hypotheses on both counts.
- Agashe, Ribet and Stein prove \(m_E\mid r_E\) and
  \(\operatorname{ord}_2r_E=\operatorname{ord}_2m_E\) when \(4\nmid N\)
  ([Theorem 2.1 and Remark 5.3](https://www.math.fsu.edu/~agashe/math/moddeg3.pdf)).
- Dummigan and Krishnamoorthy bound \(v_2(m_E)\) from below by Atkin–Lehner
  involutions. As quoted by Bhakta, Krishnamoorthy and Pasupulati, the bound is
  \(v_2(m_E)\ge\mu-\dim(W/W')-\dim E(\mathbb Q)[2]\), with \(\mu=\omega(N)\),
  \(W\) the group of Atkin–Lehner involutions and \(W'\) the subgroup acting
  by \(+1\) on \(E\) ([§2.5](https://arxiv.org/abs/2308.13708)). For the curves
  here this is \(v_2(m_E)\ge\omega(N)-1\). The original paper was not read.
- At odd residue characteristic \(p\), Kim and Ota prove that the congruence
  ideal changes by Tamagawa exponents when Steinberg conditions are imposed,
  for weights \(2\le k\le p-1\)
  ([Theorem 1.1](https://arxiv.org/abs/1905.02926)). This is the quantitative
  form of the degree comparison of Ribet and Takahashi. The weight restriction
  excludes \(p=2\).
- Calegari and Emerton prove that the 2-adic local Hecke algebra at an
  irreducible residual system of prime level is \(\mathbb Z_2\) only for
  systems supersingular at 2
  ([Theorems 1.6 and 1.7](https://arxiv.org/abs/math/0503359)). At prime
  level and ordinary reduction this gives \(\varepsilon_E\ge1\).
- Wiese proves that every dihedral representation of \(G_{\mathbb Q}\) in
  characteristic \(p\) that is unramified at \(p\) comes from a Katz cusp
  eigenform of weight one, of level the conductor
  ([Theorems 1 and 9](https://arxiv.org/pdf/math/0402163)). For \(p=2\) and a
  real quadratic field no form of weight one in characteristic zero of that
  level need exist, and his proof treats this case separately (Lemma 2(b)).
- Kedlaya and Medvedovsky count the dihedral systems modulo 2 at prime level.
  Their Conjecture 13(iii)(a) gives dimension at least two for the
  generalised eigenspace of an ordinary system induced from the imaginary
  quadratic field, and their Proposition 14 proves it by constructing two
  forms
  ([§§4 and 6](https://doi.org/10.2140/obs.2019.2.325)).
  Taylor proves the conjectures of that paper at prime level
  ([Theorem 1.1](https://arxiv.org/pdf/2001.01814)). So at prime level the
  lower bound two of the section on the exponent is known. That section works
  at squarefree level and after raises, and with the full Hecke algebra. The
  two papers are quoted here as in the note on cotangent directions. They
  were not read again for this note.

A search on 24 December 2026 for lower bounds on \(v_2(m_E)\) from even
discriminant valuations, at odd level and without rational 2-torsion, found
none. This does not establish that the results below are new.

## The setting

Let \(E/\mathbb Q\) be an elliptic curve of odd squarefree conductor \(N'\) with
\(\operatorname{Gal}(\mathbb Q(E[2])/\mathbb Q)\simeq S_3\). Let \(K\) be a cubic
subfield of \(\mathbb Q(E[2])\), and assume its discriminant is odd. Write
\(\bar\rho\) for the representation on \(E[2]\) and \(n_p=v_p(\Delta_E)\) for the
valuation of the minimal discriminant at \(p\mid N'\). Put
\[
 s=\dim_{\mathbb F_2}\operatorname{Sel}_2(K_3)=r_1+r_2+h_2,\qquad
 h_2=\dim_{\mathbb F_2}\operatorname{Cl}(K)[2],
\]
where \(\operatorname{Sel}_2(K_3)\) is the group of square classes of \(K\) with
all valuations even, as in the note on prime conductor.

**Lemma (Shape of the regime after raises).**

1. The curve has good ordinary reduction at 2, and \(\bar\rho(\mathrm{Frob}_2)\)
   has order at most two. So 2 splits completely in \(K\), or
   \(2=\mathfrak p_1\mathfrak p_2\) with residue degrees one and two.
2. Let \(p\mid N'\) with \(n_p\) odd. Then inertia at \(p\) acts on \(E[2]\)
   through a transposition, \(p=\mathfrak p^2\mathfrak q\) in \(K\), and the
   Tamagawa number at \(p\) is odd.
3. Let \(p\mid N'\) with \(n_p\) even. Then \(\bar\rho\) is unramified at \(p\),
   and \(\bar\rho(\mathrm{Frob}_p)\) is a transvection or the identity. In the
   first case \(p=\mathfrak q_1\mathfrak q_2\) with residue degrees one and two.
   In the second case \(p\) splits completely in \(K\).
4. The discriminant of \(K\) is \(\pm\prod p\) over the primes of part 2, and
   there is at least one such prime.

*Proof.* (1) At supersingular reduction, inertia at 2 acts on \(E[2]\) through
a fundamental character of level two, which is nontrivial. Since \(\bar\rho\)
is unramified at 2, the reduction is ordinary. The connected–étale sequence of
\(E[2]\) over \(\mathbb Z_2\) gives a line stable under the decomposition
group. Over \(\mathbb F_2\) a stable line is a fixed nonzero point. An element
of \(S_3\) fixing a nonzero point has order at most two.

(2) and (3) After an unramified quadratic twist, \(E\) is a Tate curve at
\(p\) with parameter \(q_E\) of valuation \(n_p\). Its 2-torsion is generated
by \(-1\) and a square root of \(q_E\). The twist does not change the action
on 2-torsion points. So the point \(-1\) is fixed by the decomposition group,
and \(\bar\rho\) is unramified at \(p\) exactly when \(n_p\) is even. If
\(n_p\) is odd, inertia exchanges the two square roots, which is a
transposition. The decomposition group fixes a point and contains this
transposition, so it equals inertia, and \(p=\mathfrak p^2\mathfrak q\). The
Tamagawa number is \(n_p\) at split reduction and \(1\) at nonsplit reduction
with \(n_p\) odd. If \(n_p\) is even, Frobenius fixes the point \(-1\), so it
is a transvection or the identity, with the stated splitting.

(4) Ramification at the primes of part 2 is tame with \(v_p(\operatorname{disc}K)=1\).
The field \(K\) is unramified elsewhere, and \(K\ne\mathbb Q\). \(\square\)

Write \(P\), \(Q\) and \(R\) for the sets of bad primes with \(n_p\) odd, with
transvection Frobenius, and with trivial Frobenius. Put
\[
 k=|P|\ge1,\qquad t=|Q|,\qquad r=|R|,\qquad
 \beta_E=\sum_{q\in Q}\bigl(1+v_2(n_q)\bigr)\ \ge\ 2t ,
\]
and \(N=N'/\prod_{q\in Q}q\), the **base level**. The replay scripts call
\(\beta_E\) simply `B`.

Let \(\mathcal T\) be the completion of the full Hecke algebra of
\(S_2(\Gamma_0(N'))\), with \(T_2\) and all \(U_p\), at the maximal ideal of
\(\bar\rho\). By part 1 this ideal contains \(T_2-1\), and it contains every
\(U_p-1\) because \(a_p(E)=\pm1\). Let \(\lambda_E:\mathcal T\to\mathbb Z_2\)
be the eigencharacter of \(E\). For a finite flat local \(\mathbb Z_2\)-algebra
\(S\) with a surjection \(\lambda:S\to\mathbb Z_2\), put
\[
 \eta_S(\lambda)=\lambda\bigl(\operatorname{Ann}_S\ker\lambda\bigr),\qquad
 \ell\Psi_S(\lambda)=\operatorname{length}\,\mathbb Z_2/\eta_S(\lambda).
\]
Let \(P\mathcal T\) be the image of \(\mathcal T\) on the forms that are new at
every \(q\in Q\) with \(U_q=a_q(E)\), and
\(\varepsilon_E=\ell\Psi_{P\mathcal T}(\lambda_E)\).

The level-raising theorem needs one statement about the base level. It is
proved in the section on the exponent, and is kept as a named hypothesis until
then.

- **(H-low)** The representation \(\bar\rho\) occurs in \(S_2(\Gamma_0(N))\) at
  the base level.

A form of level \(N\) with residual representation \(\bar\rho\) is ordinary at
2, by the argument of part 1. So under (H-low) the completion of the Hecke
algebra of level \(N\) at \(\bar\rho\) is a nonzero ordinary full block \(B\)
over \(\mathbb Z_2\), as in the first paragraph of
[Volume I, paper 2, §"Two complementary equations"](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex).
The primes of \(R\) stay in the base level.

## The congruence ideal across exact pairs

**Lemma (Congruence ideals and exact pairs).**

Let \(S\) be a finite flat local \(\mathbb Z_2\)-algebra with a surjection
\(\lambda:S\to\mathbb Z_2\). Let \(I\subset\ker\lambda\) be an ideal and
\(c\in S\) with
\[
 (0:I)=cS,\qquad (0:c)=I .
\]
Then \(\eta_S(\lambda)=\lambda(c)\,\eta_{S/I}(\bar\lambda)\), where
\(\bar\lambda\) is the induced map on \(S/I\).

*Proof.* Put \(J=\ker\lambda\). Since \(I\subset J\), we have
\(\operatorname{Ann}J\subset(0:I)=cS\). For \(x\in S\),
\[
 cxJ=0\iff xJ\subset(0:c)=I\iff \bar x\,\bar J=0\ \text{in }S/I .
\]
So \(\operatorname{Ann}_SJ=c\cdot\pi^{-1}(\operatorname{Ann}_{S/I}\bar J)\) for the
projection \(\pi\), and \(\bar J=\ker\bar\lambda\). Apply \(\lambda\). \(\square\)

The lemma needs no reducedness, no Gorenstein property and no complete
intersection. By the lemma on successive exact pairs of Volume I
(`lem:exactcuts`), its hypothesis holds for \(I=(a_1,\dots,a_m)\) and
\(c=\prod c_i\) whenever each \((a_i,c_i)\) is an exact pair that stays exact
after killing any subset of the other \(a_j\).

**Lemma (The inertia entry at an elliptic curve).**

Let \(q\in Q\), and let \(b_q\in\mathcal T\) be a generator of the ideal of
inertia differences at \(q\), as in equation `eq:tamepair` of
[Volume I, paper 1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/comparison.tex).
Then \(\lambda_E(b_q)\mathbb Z_2=n_q\mathbb Z_2\).

*Proof.* The residual representation is absolutely irreducible, so the Hecke
traces come from a representation \(\rho_{\mathcal T}\) over \(\mathcal T\). At
a transvection prime, `eq:tamepair` writes a generator of the pro-2 tame
inertia image as \(1+P\), where \(P\) is \(b_q\) times a matrix with a unit
entry. So \((b_q)\) is the ideal generated by the entries of \(P\), in any
basis. Its image under \(\lambda_E\) is the ideal of entries of
\(\rho_\lambda(\tau)-1\), where \(\rho_\lambda\) is the specialisation and
\(\tau\) generates the pro-2 tame inertia. The specialisation is a stable
lattice in the rational 2-adic Tate module of \(E\). Its reduction is
irreducible, so all stable lattices are homothetic, and \(\rho_\lambda\) is
the Tate module \(T_2E\). By Tate's uniformisation, in a suitable basis of
\(T_2E\) the element \(\tau\) acts by
\(\begin{pmatrix}1&n_qu\\0&1\end{pmatrix}\) with \(u\) a unit. An unramified
quadratic twist does not change the action of inertia.
[Tate, Galois-compatible uniformization of the multiplicative curve](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf).
\(\square\)

**Theorem (The 2-adic modular degree after transvection raises).**

Let \(E\) be as in the setting, and assume (H-low). Then
\[
 v_2(m_E)=\beta_E+\varepsilon_E
        =\sum_{q\in Q}\bigl(1+v_2(n_q)\bigr)+\ell\Psi_{P\mathcal T}(\lambda_E).
\]
Moreover \(\varepsilon_E\ge1\) exactly when \(P\mathcal T\ne\mathbb Z_2\). This
holds when the special fibre \(B/2B\) of the base block has type at least two.

*Proof.* By the proposition on the Wiles defect in the note on prime
conductor, \(v_2(m_E)=\ell\Psi_{\mathcal T}(\lambda_E)\), since \(4\nmid N'\).
This is the theorem of Agashe, Ribet and Stein.

Apply Theorem C of Volume I (`th:branches`) to the base block \(B\) and the
added set \(Q\). Every prime of \(Q\) is a transvection prime, and
\(\mathcal T\) is the full upper block. For \(q\in Q\) put \(\sigma_q=a_q(E)\),
\[
 a_q=U_q-\sigma_q,\qquad c_q=b_q\,(U_q+\sigma_q).
\]
This is the row "new with \(U_q=\sigma\)" of the corollary on exact pairs with
prescribed signs (`cor:signedcuts`) in
[Volume I, paper 2](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex).
By that corollary each pair stays exact after imposing the other rows,
\(P\mathcal T=\mathcal T/(a_q)_{q\in Q}\), and multiplication by
\(c=\prod c_q\) identifies \(P\mathcal T\) with the joint annihilator
\((0:I)=c\mathcal T\) of \(I=(a_q)_q\). In particular \((0:c)=I\). Each \(a_q\)
lies in \(\ker\lambda_E\). The lemma on congruence ideals gives
\[
 \eta_{\mathcal T}(\lambda_E)=\lambda_E(c)\,\eta_{P\mathcal T}(\lambda_E),\qquad
 \lambda_E(c)=\prod_{q\in Q}2\sigma_q\lambda_E(b_q).
\]
By the lemma on the inertia entry, \(v_2(\lambda_E(c))=\beta_E\).

If \(P\mathcal T=\mathbb Z_2\), then \(\ker\lambda_E=0\) there and
\(\varepsilon_E=0\). Otherwise \(\ker\lambda_E\ne0\), its annihilator contains
no unit, and \(\lambda_E\) maps the maximal ideal into \(2\mathbb Z_2\), so
\(\varepsilon_E\ge1\). By Theorem C and `lem:exactcuts`, the special fibre of
\(P\mathcal T\) has the socle dimension of \(B/2B\). A field has socle
dimension one. \(\square\)

**Remark (How the pairs are used).**
The quotient \(\mathcal T/(a_q)\) is not a Hecke algebra of lower level. It is
the order at the same level \(N'\) on the forms that are new at \(q\) with the
sign of \(E\). The curve is new at every prime of its conductor, so it never
passes to a lower level, and there is no induction over levels. All the pairs
are applied at once at the top level. The block at the base level enters only
through (H-low) and through its type, which the exact pairs carry up to
\(P\mathcal T\). The factor two in \(\lambda_E(c_q)=\pm2\lambda_E(b_q)\) is the
cost of fixing the sign of \(U_q\). The factor \(\lambda_E(b_q)\) has the
2-adic valuation of the Tamagawa exponent \(n_q\), as in the theorems of
Ribet–Takahashi and Kim–Ota at odd primes.

## The exponent is positive

The representation \(\bar\rho\) is unramified at 2, so it has weight one in
the sense of Serre. A form of weight one gives two forms of weight two modulo
2, and \(T_2\) exchanges them. Both survive a raise at any prime of trace
zero. So \(P\mathcal T\) is never \(\mathbb Z_2\).

Let \(D=\operatorname{disc}K\) and \(M=|D|=\prod_{p\in P}p\). Define
\(\varphi=\sum_{n\ge1}c_nq^n\in\mathbb F_2[[q]]\) by: \(c_1=1\), \(c\) is
multiplicative, and
\[
 c_{p^j}=1\ \ (p\mid M),\qquad
 c_\ell=\operatorname{tr}\bar\rho(\mathrm{Frob}_\ell),\quad
 c_{\ell^{j+1}}=c_\ell c_{\ell^j}+c_{\ell^{j-1}}\ \ (\ell\nmid M).
\]
So \(c_\ell=1\) exactly when \(\ell\) is inert in \(K\). By the lemma on the
shape of the regime, \(c_2=0\), and \(c_r=0\) for \(r\in Q\cup R\). Write
\(c_x=0\) when \(x\) is not an integer. Then for every \(n\ge1\) the
relations **(R)** hold:
\[
 c_{\ell n}+c_{n/\ell}=c_\ell c_n\ \ (\ell\nmid M),\qquad c_{pn}=c_n\ \ (p\mid M).
\]

**Proposition (Two forms of level \(|\operatorname{disc}K|\) from weight one).**

The series \(\varphi(q)\) and \(\varphi(q^2)\) are the expansions of two
elements \(g_1,g_2\) of \(S_2(\Gamma_0(M);\mathbb Z)\otimes\mathbb F_2\). On
them \(T_\ell g_i=c_\ell g_i\) for odd primes \(\ell\nmid M\), \(U_pg_i=g_i\)
for \(p\mid M\), and \(T_2g_1=g_2\), \(T_2g_2=g_1\).

*Proof.* *The Hecke action.* The lattice \(S_2(\Gamma_0(M);\mathbb Z)\) is
saturated in \(\mathbb Z[[q]]\), so an element of its reduction is determined
by its expansion. In weight two at odd level, \(T_\ell\) sends \(\sum a_nq^n\)
to \(\sum(a_{\ell n}+\ell a_{n/\ell})q^n\), and \(U_p\) sends it to
\(\sum a_{pn}q^n\). Modulo 2 the first is \(a_{\ell n}+a_{n/\ell}\) for odd
\(\ell\) and \(a_{2n}\) for \(\ell=2\). By (R) the series \(\varphi\) is an
eigenvector of the first kind with eigenvalue \(c_\ell\), and is fixed by
\(U_p\). The same holds for \(\varphi(q^2)\), because these operators commute
with \(q\mapsto q^2\). Since \(c_2=0\), (R) gives \(c_{2n}=c_{n/2}\). So
\(a_n\mapsto a_{2n}\) sends \(\varphi(q)\) to \(\varphi(q^2)\), and it sends
\(\varphi(q^2)\) to \(\varphi(q)\). It remains to find \(g_1\) and \(g_2\).

*Existence when \(D<0\).* Let \(F=\mathbb Q(\sqrt D)\). The discriminant of
\(K\) is squarefree, so \(\mathbb Q(E[2])/F\) is an unramified cyclic cubic
extension. Let \(\chi\) be a character of order three of the class group of
\(F\) that cuts it out, and
\[
 \theta_\chi=\sum_{\mathfrak a}\chi(\mathfrak a)\,q^{N\mathfrak a},
\]
the sum over the nonzero integral ideals of \(F\). This is a cusp form of
weight one, level \(M\) and character \(\chi_D\), because \(\chi\) is not real
([Conrey–Iwaniec, (2.14)–(2.20)](https://arxiv.org/pdf/math/0111012)). Its
coefficients are integers: an ideal and its conjugate have the same norm and
conjugate values of \(\chi\). Its Euler factor at \(X=\ell^{-s}\) is
\((1-X)^{-1}\) at \(p\mid M\): the prime \(\mathfrak p\) above \(p\) has
\(\mathfrak p^2=(p)\), so \(\chi(\mathfrak p)^2=1\), and \(\chi\) has order
three. It is \((1-X^2)^{-1}\) at \(\ell\) inert in \(F\), and
\((1-a_\ell X+X^2)^{-1}\) at \(\ell=\mathfrak l\bar{\mathfrak l}\), with
\(a_\ell=\chi(\mathfrak l)+\chi(\mathfrak l)^{-1}\) equal to \(2\) or \(-1\) as
\(\mathrm{Frob}_\ell\) is trivial or of order three. Modulo 2 these are the
factors of \(\varphi\). So \(\theta_\chi\equiv\varphi\pmod2\).

Let \(\Theta_0=\sum_{(x,y)\in\mathbb Z^2}q^{x^2+xy+\frac{1-D}4y^2}\) be the theta
series of the principal form. It is a modular form of weight one, level \(M\)
and character \(\chi_D\) (same reference; it is twice the series of the
principal class, with its constant term). The vectors \((x,y)\) and
\((-x,-y)\) give the same exponent, so \(\Theta_0\equiv1\pmod2\). Put
\[
 G_1=\theta_\chi\Theta_0,\qquad G_2=\theta_\chi^2 .
\]
Both are cusp forms of weight two on \(\Gamma_0(M)\) with trivial character
and integer coefficients. Modulo 2, \(G_1\equiv\varphi(q)\), and
\(G_2\equiv\varphi(q^2)\) because \((\sum a_nq^n)^2\equiv\sum a_nq^{2n}\).

*Existence when \(D>0\).* Now \(F\) is real, and a form of weight one in
characteristic zero of level \(M\) need not exist. Over \(\mathbb F_4\) the
representation \(\bar\rho\) is induced from a cubic character of \(G_F\). It
is irreducible, unramified at 2, of determinant one, and of conductor \(M\),
because inertia at \(p\mid M\) is a transposition. In characteristic 2 the
condition of oddness is empty. By
[Wiese, Theorems 1 and 9](https://arxiv.org/pdf/math/0402163) there is a Katz
cusp form \(f\) of weight one on \(\Gamma_1(M)\) over \(\bar{\mathbb F}_2\),
with trivial character, which is an eigenform for all Hecke operators and has
Galois representation \(\bar\rho\). So \(T_\ell f=c_\ell f\) for \(\ell\nmid2M\).
Normalise \(a_1(f)=1\), and let \(a_2\) and \(a_p\) be the eigenvalues of
\(T_2\) and of \(U_p\), \(p\mid M\).

Multiplication by the Hasse invariant and the Frobenius give two Katz cusp
forms of weight two on \(\Gamma_1(M)\), with expansions \(f(q)\) and
\(f(q^2)\). They span a plane \(W\) that is stable under the Hecke operators.
On \(W\) the diamonds are trivial, \(T_\ell\) for odd \(\ell\) and \(U_p\) act
by the eigenvalues of \(f\), and \(T_2\) has characteristic polynomial
\(X^2-a_2X+1\)
([Wiese, On Galois representations of weight one, (2.3)–(2.4)](https://arxiv.org/pdf/1102.2302)).
By Proposition 2.2 of the same paper, \(W\) lies in the reduction of the
lattice of cusp forms of weight two on \(\Gamma_1(M)\) with integral
expansions, over the ring of integers \(\mathcal O\) of a finite unramified
extension of \(\mathbb Q_2\) with residue field \(k\).

The passage to \(\Gamma_0(M)\) is that of Volume I, paper 1, §"Localisation for
cubic fields", in
[`fricke.tex`](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex).
Let \(V_1\) be the sum of the generalised eigenspaces, in the reduced lattice
at \(\Gamma_1(M)\), of the full systems of eigenvalues that occur in \(W\).
Let \(C_M\) be the 2-Sylow subgroup of the group of diamonds. Choose primes
\(l>3\) and \(s\) not dividing \(2M\), with \(l\equiv3\bmod4\),
\(s\equiv1\bmod M\), \(c_l=c_s=1\) and \(X_1(Ml)\) of genus at least two.
They exist by Chebotarev, because \(\mathbb Q(E[2])\) meets
\(\mathbb Q(\zeta_{4M})\) in \(F\) and the elements of order three of \(S_3\)
are trivial on \(F\). By the proposition on splitting on the lower cusp
lattice (`prop:split`, second row), \(V_1\) is free over \(k[C_M]\). On a free
module the invariants are the image of the norm. So a vector of \(V_1\) fixed
by all diamonds is the reduction of a form on \(\Gamma_0(M)\): lift a preimage
under the norm, average over the diamonds of odd order, and apply the norm.
That section is written for fields in which 2 splits completely. The three
steps used here are the choice of \(l\) and \(s\), `prop:split`, and the norm.
None of them involves the prime 2. Hence
\(W\subset S_2(\Gamma_0(M);\mathcal O)\otimes k\).

Now the eigenvalues at the bad primes and at 2. Take an eigenvector of \(T_2\)
in \(W\), with eigenvalue \(\alpha\). It is a root of \(X^2-a_2X+1\), so
\(\alpha\ne0\). The Hecke algebra of \(S_2(\Gamma_0(M);\mathcal O)\) is finite
and flat, so this system of eigenvalues lifts to an eigenform \(\tilde g\) of
weight two on \(\Gamma_0(M)\) in characteristic zero. Its residual
representation has the traces \(c_\ell\), so it is \(\bar\rho\). It is
ramified at \(p\mid M\), so \(\tilde g\) is new at \(p\) and
\(a_p(\tilde g)=\pm1\). Hence \(a_p=1\). The eigenvalue \(a_2(\tilde g)\) is a
unit, so \(\tilde g\) is ordinary at 2, and Frobenius at 2 acts on the
unramified quotient of its representation by the unit root, which reduces to
\(\alpha\) (as in the paragraph "The ordinary residue" of the same section).
So \(\alpha\) is an eigenvalue of \(\bar\rho(\mathrm{Frob}_2)\). That element
has order at most two, so \(\alpha=1\) and \(a_2=0\). The eigenvalues of \(f\)
are therefore those that define \(\varphi\), and \(f\) has expansion
\(\varphi\). A form in \(S_2(\Gamma_0(M);\mathcal O)\otimes k\) with expansion
in \(\mathbb F_2[[q]]\) lies in \(S_2(\Gamma_0(M);\mathbb Z)\otimes\mathbb F_2\).
\(\square\)

**Theorem (The exponent is positive).**

Let \(E\) be as in the setting. Then (H-low) holds, and
\[
 \dim_{\mathbb F_2}P\mathcal T/2P\mathcal T\ \ge\ 2 .
\]
Hence \(\varepsilon_E\ge1\) and
\[
 v_2(m_E)\ \ge\ 1+\sum_{q\in Q}\bigl(1+v_2(n_q)\bigr)\ \ge\ 2t+1 .
\]

*Proof.* For a prime \(r\) not dividing the level \(M'\), let \(V_r\) send
\(\sum a_nq^n\) to \(\sum a_nq^{rn}\). It maps \(S_2(\Gamma_0(M');\mathbb Z)\)
to \(S_2(\Gamma_0(M'r);\mathbb Z)\), as \(g(z)\mapsto g(rz)\). For a set \(S\)
of primes in \(Q\cup R\) put
\[
 h_i^S=\prod_{r\in S}(1+V_r)\,g_i\ \in\ S_2\bigl(\Gamma_0(M\textstyle\prod_Sr);\mathbb Z\bigr)\otimes\mathbb F_2,
 \qquad i=1,2 .
\]
On expansions \(T_\ell\) for \(\ell\nmid2M\prod_Sr\), \(U_p\) for \(p\mid M\),
and \(a_n\mapsto a_{2n}\) commute with every \(V_r\). So \(T_\ell h_i^S=c_\ell h_i^S\),
\(U_ph_i^S=h_i^S\), and \(T_2\) exchanges \(h_1^S\) and \(h_2^S\). Let
\(r\in S\). Then \(U_rV_r=1\), and \(U_r\) commutes with \(V_{r'}\) for
\(r'\ne r\). Since \(c_r=0\), (R) gives \(c_{rn}=c_{n/r}\), so
\(U_rg_i=V_rg_i\) on expansions. Hence
\(U_r(1+V_r)g_i=(V_r+1)g_i\), and \(U_rh_i^S=h_i^S\).

*(H-low).* Take \(S=R\). The form \(h_1^R\) has level \(N\), is not zero, and
is an eigenvector of \(T_\ell\) with eigenvalue \(c_\ell\) for \(\ell\nmid2N\).
The Hecke algebra of level \(N\) is finite and flat over \(\mathbb Z\), so
this system modulo 2 lifts to an eigenform of level \(N\) in characteristic
zero. Its residual representation has the traces of \(\bar\rho\) and is
\(\bar\rho\), which is irreducible.

*The dimension.* Take \(S=Q\cup R\) and write \(h_i=h_i^S\), of level \(N'\).
Then \(a_1(h_1)=1\), \(a_1(h_2)=0\) and \(a_2(h_2)=1\), so \(h_1,h_2\) span a
plane. For \(\ell\nmid2N'\) we have \(a_\ell(E)\equiv c_\ell\). So the plane is
killed by \(T_\ell-a_\ell(E)\), by \(U_p-1\) for every \(p\mid N'\), and by
\((T_2-1)^2\). It lies in the subspace \(\bar S_{\mathfrak m}\) of
\(S_2(\Gamma_0(N');\mathbb Z)\otimes\mathbb F_2\) on which the maximal ideal
\(\mathfrak m\) of \(\bar\rho\) is nilpotent, and it is killed by \(U_q-1\)
for \(q\in Q\).

The pairing \((T,g)\mapsto a_1(Tg)\) between the full Hecke ring and
\(S_2(\Gamma_0(N');\mathbb Z)\) is perfect (Volume I, paper 1, proof of the
residual sign criterion). So \(\mathcal T/2\mathcal T\) is the dual of
\(\bar S_{\mathfrak m}\), and \(\mathcal T/(2,U_q-1)_{q\in Q}\) is the dual of
the subspace killed by all \(U_q-1\). Under (H-low), which is now proved, the
theorem on the modular degree gives
\(P\mathcal T=\mathcal T/(U_q-a_q(E))_{q\in Q}\), and \(a_q(E)=\pm1\). So
\(P\mathcal T/2P\mathcal T\) is that quotient, of dimension at least two.
Then \(P\mathcal T\ne\mathbb Z_2\), and \(\varepsilon_E\ge1\) by the same
theorem. \(\square\)

**Remark (What the two forms are).**
The reduction of \(f_E\) is \(h_1+h_2\): both are normalised eigenvectors for
\(\mathfrak m\). So \(T_2-1\) sends \(h_1\) to the reduction of \(f_E\), and
\(T_2-1\) is a nonzero element of the maximal ideal of
\(P\mathcal T/2P\mathcal T\). At a prime \(r\) with \(c_r=0\) the two roots of
\(X^2-c_rX+r\) are both 1 modulo 2, so the old forms \(g(z)+g(rz)\) are fixed
by \(U_r\) modulo 2. This is why the plane lies in the part with
\(U_q=a_q(E)\) for either sign: modulo 2 the two signs are the same
condition. In the eight computed blocks with \(t=1\), the forms new at \(q\)
with the other sign have the same rank as \(P\mathcal T\).

For \(D<0\) the proof uses no Katz forms and no theorem of Volume I other
than Theorem C with its corollary. For \(D>0\) it also uses Wiese's theorem
and the internal proposition `prop:split`.

## The base primes

Every form in the block is new at the primes of \(P\), because \(\bar\rho\) is
ramified there. So \(U_p^2=1\) in \(\mathcal T\) for \(p\in P\), and
\(U_p=-W_p\) for the Atkin–Lehner involution \(W_p\). These signs act freely
on \(P\mathcal T\), with one exception for complex \(K\). Each free sign
contributes a factor two to the congruence ideal, on top of the factor from
the two forms of weight one.

Let \(P'=P\) if \(D>0\). If \(D<0\), choose a prime \(p_0\in P\) and let
\(P'=P\smallsetminus\{p_0\}\). Let \(C=C_2^{P'}\) be the elementary abelian
2-group with one generator \(u_p\) for each \(p\in P'\).

**Proposition (Freeness of the new order for the base signs).**

Let \(u_p\) act on \(P\mathcal T\) by \(U_p\). Then \(P\mathcal T\) is a free
module over \(\mathbb Z_2[C]\).

*Proof.* This is the proof of the corollary on freeness for the added signs
of Volume I (`cor:addedsigns` in
[`lattices.tex`](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)),
with the group of added signs enlarged by the \(W_p\), \(p\in P'\). The
corollary states the enlarged version only for image \(A_5\) at prime base
level. Its proof has three steps. What each needs here is as follows.

*Step 1, before newness.* For \(Q'\subseteq Q\) let \(L(Q')\) be the lattice of
forms with integral expansions in the block of \(\bar\rho\) at level
\(N\prod_{q\in Q'}q\). It is not zero by (H-low). Let \(G_{Q'}\) be the group
generated by the \(W_q\), \(q\in Q'\), and the \(W_p\), \(p\in P'\). The claim
is that \(L(Q')/2\) is free over \(\mathbb F_2[G_{Q'}]\). The residual sign
criterion of Volume I, paper 1 (`th:criterion`) gives this for the summand of
the good operators, given a prime \(l>3\) not dividing \(2N'\) with
\[
 l\equiv3\bmod4,\qquad\Bigl(\frac dl\Bigr)=1\ \text{for every product \(d\) of primes of }Q\cup P',\qquad c_l=1,
\]
and \(X_1(N'l)\) of genus at least two. The summand of the good operators is
the block, because every \(U\) has the single residue 1 there. Such \(l\)
exist. The condition \(c_l=1\) says that \(\mathrm{Frob}_l\) has order three.
It forces \((D/l)=1\) and nothing else on the characters of \(l\), because
\(\mathbb Q(E[2])\) meets an abelian extension of \(\mathbb Q\) in a subfield
of \(F=\mathbb Q(\sqrt D)\). For \(l\equiv3\bmod4\),
\((D/l)=\pm\prod_{p\in P}(p/l)\) with the sign of \(D\). If \(D>0\), the
conditions \((p/l)=1\) for all \(p\in P\) agree with \((D/l)=1\). If \(D<0\)
they do not, but \((p/l)=1\) for \(p\in P'\) with \((p_0/l)=-1\) do. The
conditions at the primes of \(Q\) are independent of these. Chebotarev gives
infinitely many \(l\).

*Step 2, removing an old pair.* For \(q\in Q'\) and \(J\subseteq Q'\smallsetminus\{q\}\),
the sequence (OP) of that proof,
\[
 0\to L(Q',J\cup\{q\})\to L(Q',J)\to\mathbb Z_2[\langle W_q\rangle]\otimes L(Q'\smallsetminus\{q\},J)\to0 ,
\]
is exact and equivariant, where \(L(Q',J)\) is the sublattice new at \(J\).
The proof there allows the group to be "enlarged by original involutions
supported on primes forced new by the residual conductor". The primes of
\(P'\) are of this kind. Exactness is Theorem C.

*Step 3, induction.* Induct on \(|J|\), at all sublevels together. The middle
term is free by induction, and so is the right term. So the sequence splits
over the group ring and the kernel is projective, hence free. In the end
\(L(Q,Q)\), the lattice of forms new at all of \(Q\), is free over
\(\mathbb Z_2[G_Q]\). On it \(W_q=-U_q\) and \(W_p=-U_p\). By the coefficient
pairing the order \(\mathcal T/(U_q^2-1)_{q\in Q}\) is free over the group
ring of \(C_2^Q\times C\) acting by the \(U\). Tensoring with the character
\(U_q\mapsto a_q(E)\) of the first factor gives \(P\mathcal T\), by the
corollary on signed exact pairs. It is free over \(\mathbb Z_2[C]\).
\(\square\)

**Theorem (The base primes).**

Let \(E\) be as in the setting. Then
\[
 \varepsilon_E\ \ge\ k\quad(D<0),\qquad \varepsilon_E\ \ge\ k+1\quad(D>0).
\]
So \(v_2(m_E)\ge\beta_E+k\) for complex \(K\), and
\(v_2(m_E)\ge\beta_E+k+1\) for real \(K\).

*Proof.* Let \(h=|P'|\), so \(h=k-1\) or \(k\). Put
\[
 I=\bigl(U_p-a_p(E)\bigr)_{p\in P'},\qquad c=\prod_{p\in P'}\bigl(U_p+a_p(E)\bigr)
\]
in \(P\mathcal T\). In \(\mathbb Z_2[C]\) the kernel of the character
\(u_p\mapsto a_p(E)\) is generated by the \(u_p-a_p(E)\). Its annihilator is
generated by \(\prod(u_p+a_p(E))\), and conversely. The same holds in a free
module. So \((0:I)=c\,P\mathcal T\) and \((0:c)=I\), and \(I\subset\ker\lambda_E\).
The lemma on congruence ideals gives
\[
 \eta_{P\mathcal T}(\lambda_E)=\lambda_E(c)\,\eta_{P\mathcal T/I}(\bar\lambda_E),\qquad
 \lambda_E(c)=\pm2^h .
\]
The ring \(P\mathcal T/I=P\mathcal T\otimes_{\mathbb Z_2[C]}\mathbb Z_2\) is free
over \(\mathbb Z_2\). Its reduction modulo 2 is
\(\mathcal T/(2,\,U_q-1,\,U_p-1)_{q\in Q,\,p\in P'}\). This is dual to the
forms in \(\bar S_{\mathfrak m}\) fixed by these operators, and they contain
\(h_1\) and \(h_2\). So \(P\mathcal T/I\ne\mathbb Z_2\), and its congruence
exponent at \(\bar\lambda_E\) is at least one, as in the proof of the theorem
on the modular degree. Hence \(\varepsilon_E\ge h+1\). \(\square\)

Both bounds are attained. For complex \(K\), \(\varepsilon_E=k\) in five of
the nine computed blocks below, four with \(k=1\) and one with \(k=2\). So the
sign at \(p_0\) cannot be added in general when \(D<0\). For real \(K\),
\(\varepsilon_E=k+1\) in four of the six computed blocks, with \(k=1,2,3\).
The condition on \(l\) that fails for the full group when \(D<0\) is the one
that fails for the Fricke involution in Volume I.

At \(t=0\) and \(r=0\) the conductor is \(|D|\) and the theorem reads
\(v_2(m_E)\ge\omega(N')\) for complex \(K\) and \(v_2(m_E)\ge\omega(N')+1\) for
real \(K\). The bound of Dummigan and Krishnamoorthy quoted above gives
\(\omega(N')-1\) for these curves. For \(t\ge1\) and \(r=0\) the theorem gives
\(v_2(m_E)\ge2t+k=\omega(N')+t\) at least.

The proposition also shows that \(\operatorname{rank}P\mathcal T\) is a
multiple of \(2^h\), and at least \(2^{h+1}\). The corollary on the added
signs shows that the forms new at \(Q\) with any other signs at \(Q\) have
the same rank as \(P\mathcal T\).

## The Selmer bound

**Proposition (Cubic-field 2-descent with transvection and split primes).**

For \(E\) as in the setting,
\[
 \operatorname{sel}_2(E)\ \le\ s-1+t+2r .
\]
More precisely \(\operatorname{Sel}_2(E)\) lies in the group \(X\) of classes
\(\alpha\in K^\times/K^{\times2}\) of square norm whose valuations are even at
every prime of \(K\) not above \(Q\cup R\). Above \(q\in Q\) the valuation at
the prime of degree one is even. The classes of \(X\) with all valuations even
form the norm-square subgroup of \(\operatorname{Sel}_2(K_3)\), of dimension
\(s-1\).

*Proof.* As in the note on prime conductor, Shapiro's lemma identifies
\(H^1(\mathbb Q,E[2])\) with the classes of square norm in
\(K^\times/K^{\times2}\). The coordinate of a class at a place \(w\) of \(K\) is
the Weil pairing of the cocycle with the 2-torsion point \(P_w\) that belongs
to \(w\).

At \(\ell\nmid2N'\) the local condition is unramified, and \(K\) is unramified
at \(\ell\), so the valuations above \(\ell\) are even.

At \(p\in P\) the Tamagawa number is odd, so the Kummer image is the
unramified subgroup. It is generated by the unramified character times the
inertia-fixed point. Its coordinate at \(\mathfrak q\) is trivial and its
coordinate at \(\mathfrak p\) is the unramified class. Both valuations are
even.

At 2 the Kummer image is the image of the flat cohomology of the finite flat
group scheme \(\mathcal E[2]\) over \(\mathbb Z_2\). For a dyadic place \(w\),
the point \(P_w\) extends to a section over the ring of integers
\(\mathcal O_w\). The Weil pairing with it is a homomorphism of finite flat
group schemes \(\mathcal E[2]\to\mu_2\) over \(\mathcal O_w\). So the
\(w\)-coordinate of a flat class lies in the flat cohomology of \(\mu_2\),
which is \(\mathcal O_w^\times/\mathcal O_w^{\times2}\). The valuations at the
dyadic places are even.

At \(q\in Q\) there are two places, \(\mathfrak q_1\) with completion
\(\mathbb Q_q\) and \(\mathfrak q_2\) with the unramified quadratic completion
\(F\). The norm of \(\alpha\) is
\(\alpha_1\cdot N_{F/\mathbb Q_q}(\alpha_2)\), and the second factor has even
valuation. The norm is a square, so \(v_{\mathfrak q_1}(\alpha)\) is even. Only
the parity of \(v_{\mathfrak q_2}(\alpha)\) is free.

At \(r\in R\) there are three places of degree one. The sum of the three
valuations is even. Two parities are free.

So the parities above \(Q\cup R\) define a map
\(X\to\mathbb F_2^{\,t}\oplus\mathbb F_2^{\,2r}\). Its kernel consists of the
classes of square norm with all valuations even. If \((\alpha)=\mathfrak a^2\),
then \(N(\alpha)=\pm N(\mathfrak a)^2\), and \(N(-1)=-1\). So the kernel has
codimension exactly one in \(\operatorname{Sel}_2(K_3)\). \(\square\)

The proposition uses no modularity. The Kummer conditions at the primes of
\(Q\) and \(R\) are not used, so the bound need not be sharp. In the survey
below it is attained in 22 of 228 rows. For the exact conditions see
[the local equations](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations).

## The Watkins bound

**Theorem (Selmer form of Watkins's conjecture after transvection raises).**

Let \(E\) be as in the setting, and \(h_2=\dim_{\mathbb F_2}\operatorname{Cl}(K)[2]\). Then
\[
 v_2(m_E)-\operatorname{sel}_2(E)\ \ge\
 \sum_{q\in Q}v_2(n_q)+\varepsilon_E-(s-1)-2r\ \ge\
 \sum_{q\in Q}v_2(n_q)+k-1-h_2-2r .
\]
In particular \(2^{\operatorname{sel}_2(E)}\mid m_E\), and Watkins's conjecture
holds for \(E\), whenever
\[
 \sum_{q\in Q}v_2(n_q)+k\ \ge\ 1+h_2+2r .
\]
This holds whenever \(t+k\ge1+h_2+2r\).

*Proof.* Subtract the bound of the descent proposition from the formula of
the theorem on the modular degree, which holds because (H-low) does. For
complex \(K\) we have \(s-1=1+h_2\) and \(\varepsilon_E\ge k\). For real
\(K\) we have \(s-1=2+h_2\) and \(\varepsilon_E\ge k+1\). In both cases
\(\varepsilon_E-(s-1)\ge k-1-h_2\). Since \(E[2](\mathbb Q)=0\), the Kummer map
embeds \(E(\mathbb Q)/2E(\mathbb Q)\), of dimension equal to the rank, in
\(\operatorname{Sel}_2(E)\). Every \(v_2(n_q)\) is at least one. \(\square\)

**Corollary (No bad prime split completely).**

Let \(E\) be as in the setting, with \(r=0\). Then
\[
 v_2(m_E)\ \ge\ \operatorname{sel}_2(E)+\omega(N')-1-h_2 .
\]
So Watkins's conjecture holds for \(E\) when \(\omega(N')\ge1+h_2\). If the
class number of \(K\) is odd, then
\(2^{\operatorname{sel}_2(E)+\omega(N')-1}\) divides \(m_E\), and in particular
\(2^{\operatorname{rank}E(\mathbb Q)+\omega(N')-1}\mid m_E\).

*Proof.* With \(r=0\) we have \(\omega(N')=t+k\) and
\(\sum_Qv_2(n_q)\ge t\). \(\square\)

Allen's bound \(2^{s+n-1}\mid m_E\) at \(2\,\|\,N\) has the same shape, with
one factor two for every prime of the conductor beyond the first. With only
\(\varepsilon_E\ge1\) in place of the theorem on the base primes, the
condition of the theorem reads \(\sum_Qv_2(n_q)\ge s-2+2r\).

**Corollary (The family over a negative prime discriminant).**

Let \(N\) be a prime and \(K\) a cubic field of discriminant \(-N\) with odd
class number in which 2 splits completely. Let \(E/\mathbb Q\) be an elliptic
curve of odd squarefree conductor \(Nq_1\cdots q_t\), \(t\ge0\), with
\(K\subset\mathbb Q(E[2])\), such that every \(q_i\) is inert in
\(\mathbb Q(\sqrt{-N})\). Then
\[
 v_2(m_E)\ \ge\ 1+\sum_{i=1}^t\bigl(1+v_2(n_{q_i})\bigr)\ \ge\ 2t+1,\qquad
 \operatorname{sel}_2(E)\le t+1,
\]
and \(2^{\,t+\operatorname{sel}_2(E)}\) divides \(m_E\). In particular
\(2^{\,t+\operatorname{rank}E(\mathbb Q)}\mid m_E\).

*Proof.* The only prime ramified in \(K\) is \(N\), so \(P=\{N\}\). A prime
\(q_i\) inert in the quadratic resolvent has Frobenius of order two, so
\(R=\emptyset\) and \(Q=\{q_1,\dots,q_t\}\). The base level is \(N\). Theorem
B.1 of Volume I (`th:primenormal`) describes the block at level \(N\): its
special fibre has dimension \(2r_0\ge4\) and type three. So (H-low) holds and
\(\varepsilon_E\ge1\). The field \(K\) is complex with odd class number, so
\(s=2\). Now apply the theorem on the modular degree and the descent
proposition. \(\square\)

At \(t=0\) this is the corollary of the note on prime conductor. For \(t\ge1\)
the inequality \(v_2(m_E)\ge\operatorname{sel}_2(E)+t\) is stronger than
Watkins's conjecture by the factor \(2^t\). The statement follows from the
theorem on the exponent and the case \(k=1\), \(h_2=0\) of the preceding
corollary, which need neither a prime discriminant nor the splitting of 2.
The proof given here is independent of the two forms of weight one: it takes
\(\varepsilon_E\ge1\) from the type of the base block.

## A conditional bound that counts the split primes

The [unrestricted sign argument](HECKE_WATKINS_SPLIT_PRIMES.md#a-sign-on-forms-with-both-old-translates)
now gives a stronger bound without (JL). The following comparison keeps
the Shimura-curve hypothesis explicit.

The theorem on the base primes does not use the primes of \(R\). By the bound
of Dummigan and Krishnamoorthy quoted above,
\(v_2(m_E)\ge\omega(N')-1=k+t+r-1\) for the curves here, and this counts them.
That bound comes from Atkin–Lehner quotients of \(X_0(N')\). It is not
additive with \(\beta_E\) as it stands. The same argument on a Shimura curve
would make it additive, as follows.

**Proposition (An Atkin–Lehner bound for the new order, conditional).**

Let \(E\) be as in the setting. Let \(D\) be the product of
the primes of \(Q\), times one prime of \(P\) if \(t\) is odd, and
\(M=N'/D\). Assume:

- **(JL)** The Hecke algebra of the Jacobian \(J\) of the Shimura curve
  \(X=X_0^D(M)\) over \(\mathbb Q\), generated by the \(T_\ell\) for
  \(\ell\nmid N'\), by \(T_2\), by the \(U_p\) for \(p\mid M\) and by the
  Atkin–Lehner involutions \(w_p\) for \(p\mid D\), has the eigensystems of
  the forms of level \(N'\) that are new at \(D\), with multiplicity one, and
  \(w_p\) corresponds to \(\pm U_p\). The Atkin–Lehner involutions of \(X\)
  form a group of order \(2^{\omega(N')}\) of automorphisms over \(\mathbb Q\)
  that commute with the \(T_\ell\).

Then \(\varepsilon_E\ge k+r-1\).

*Proof.* Let \(\mathcal T^{\rm new}=\mathcal T/(U_q^2-1)_{q\in Q}\) be the order
on the forms new at \(Q\). Every form in the block is new at the primes of
\(P\), because \(\bar\rho\) is ramified there. So by (JL) the completion of
the Hecke algebra of \(J\) at \(\bar\rho\) is \(\mathcal T^{\rm new}\). The row
"new" of `cor:signedcuts`, with \(c_q=b_q\), and the lemma on congruence
ideals give \(v_2(\eta_{\mathcal T}(\lambda_E))=\sum_Qv_2(n_q)+\ell\Psi_{\mathcal T^{\rm new}}(\lambda_E)\).
Comparing with the theorem, \(\ell\Psi_{\mathcal T^{\rm new}}(\lambda_E)=t+\varepsilon_E\).

Let \(\pi:J\to E_X\) be the optimal quotient attached to \(\lambda_E\), with
connected kernel \(B_X\), and \(\iota:E_X\to J\) its dual for the canonical
polarisations. Then \(\pi\iota=\delta_X\) is an integer. Let \(h\) be a Hecke
operator with \(h\ker\lambda_E=0\). It kills \(B_X\), so \(h=\tau\pi\) for some
\(\tau:E_X\to J\). By multiplicity one every homomorphism \(E_X\to J\) has
image in \(\iota(E_X)\), and \(\iota\) is injective, so \(\tau=\psi\iota\) with
\(\psi\in\mathbb Z\). Then \(\lambda_E(h)\pi=\pi h=\psi\delta_X\pi\). Hence
\(\delta_X\) divides \(\eta(\lambda_E)\), and
\(v_2(\delta_X)\le t+\varepsilon_E\).

Each Atkin–Lehner involution preserves \(B_X\) and acts on \(E_X\) by a sign.
Let \(W'\) be the group of those with sign \(+1\). Its order is at least
\(2^{\omega(N')-1}\). For \(w\in W'\) we have \(\pi w=\pi\) and, dually,
\(w\iota=\iota\). Let \(f:X\to Y=X/W'\). Then \(f_*f^*=|W'|\) and
\(f^*f_*=\sum_{w\in W'}w\). For a point \(x\) of \(J\) fixed by \(W'\),
\(|W'|x=f^*f_*x\). So the connected component of the fixed points is
\(f^*J_Y\), and it contains \(\iota(E_X)\). A line bundle in the kernel of
\(f^*\) has a trivialisation on \(X\) on which \(W'\) acts through a character
with values \(\pm1\). If the character is trivial the trivialisation
descends. So \(\ker f^*\) embeds in \(\operatorname{Hom}(W',\mu_2)\), a group of
exponent two with trivial Galois action. Let \(E''\) be the connected
component of the preimage of \(\iota(E_X)\) in \(J_Y\). The kernel of
\(f^*:E''\to\iota(E_X)\) lies in \(E''(\mathbb Q)[2]\). This group is zero,
because \(E''\) is isogenous to \(E\) and \(E[2]\) is irreducible. So
\(\iota=f^*\iota''\) for some \(\iota'':E_X\to J_Y\). The pullback of the
canonical polarisation of \(J\) under \(f^*\) is \(|W'|\) times that of
\(J_Y\). Hence \(\delta_X\) is \(|W'|\) times the integer by which the
polarisation of \(J_Y\) pulls back to \(E_X\) under \(\iota''\).

Together, \(t+\varepsilon_E\ge v_2(\delta_X)\ge\omega(N')-1=t+k+r-1\). \(\square\)

Hypothesis (JL) is the Jacquet–Langlands correspondence with its standard
compatibilities. It was not checked against a primary source here, so the
proposition is recorded as conditional. It improves the theorem on the base
primes only when \(r\ge2\) for complex \(K\), and when \(r\ge3\) for real
\(K\).

## A survey of the regime

**Computation (Survey of isogeny classes in the regime).**

The script
[`watkins_raises_survey.gp`](hecke-slice-profiles/replay/watkins_raises_survey.gp)
and its output
[`watkins_raises_survey.txt`](hecke-slice-profiles/data/watkins_raises_survey.txt)
cover three sets of curves in the setting above, one curve for each isogeny
class within each part.

- **Part 1.** Reduced minimal models with \(a_1,a_3\in\{0,1\}\),
  \(a_2\in\{-1,0,1\}\), \(|a_4|\le40\), \(|a_6|\le60\) and \(t\ge1\), of conductor
  at most 60000 for \(t=1\) and at most 400000 for \(t\ge2\): 161 classes, of
  which 24 have a real cubic field.
- **Part 2.** The curves \(y^2=\operatorname{minpoly}(\alpha)\) for
  \(\alpha=bw_2+cw_3\) in the cubic field of discriminant \(-431\), with
  \(0\le b\le40\), \(|c|\le40\), after the minimal quadratic twist, of conductor
  divisible by 431 and at most 1500000: 67 classes.
- **Part 3.** The box of Part 1 with \(t=r=0\), so that the conductor is
  \(|\operatorname{disc}K|\), of conductor at most 20000: 288 classes, of which
  71 have a real cubic field. The two classes of conductor 431 are also in
  Part 2. Parts 1 and 2 also share \([1,1,1,-14,18]\) of conductor 5603.
  This gives 227 distinct classes in Parts 1 and 2 and 513 overall, by
  [cross-part enumeration](HECKE_WATKINS_SPLIT_PRIMES.md#survey-coverage).

For each class of Parts 1 and 2 the script computes the splitting types of the
bad primes in \(K\), the number \(s\) with a certified class group,
\(\operatorname{sel}_2(E)\) by `ell2cover`, the rank bounds of `ellrank`, and
\(v_2\) of `ellmoddegree`. In Part 3 it computes only the last. The
predictions P1 to P4 were written in the script header before its first run:

- **P1** \(\operatorname{sel}_2(E)\le s-1+t+2r\);
- **P2** \(v_2(m_E)\ge\beta_E\);
- **P3** \(\operatorname{sel}_2(E)\le v_2(m_E)\);
- **P4** in the 431 family with \(r=0\): \(v_2(m_E)\ge\beta_E+1\) and
  \(\operatorname{sel}_2(E)\le t+1\).

No prediction fails in any of the 228 rows of Parts 1 and 2. P4 holds in
the 40 classes of Part 2 with \(r=0\). The two descent programs agree on
\(\operatorname{sel}_2\) everywhere.

The observation **O5**, \(v_2(m_E)-\beta_E\ge k\), was made in an exploratory
run and added to the script afterwards. It holds in all 228 rows. The
prediction **P6** is the theorem on the base primes:
\(v_2(m_E)-\beta_E\ge k\) for complex \(K\) and \(\ge k+1\) for real \(K\). It
was added together with Part 3 and the sign of \(\operatorname{disc}K\), after
the theorem was derived and before this run. For complex \(K\) it is O5,
which had been observed. For real \(K\) one thing was known beforehand: the
earlier output printed every class of Part 1 with \(v_2(m_E)-\beta_E\le1\), and
a scratch computation had shown that all printed classes have complex \(K\).
So P6 was known not to fail for real \(K\) with \(k=1\) in Part 1. Real
classes with \(k\ge2\), and all of Part 3, had not been looked at.

P6 fails in none of the 513 distinct classes, of which 95 have a real cubic field.
Both bounds are attained in every cell
of the following table, which gives the number of classes and the minimum of
\(v_2(m_E)-\beta_E\) (in Part 3, \(\beta_E=0\)).

| part | \(K\) | \(k=1\) | \(k=2\) | \(k=3\) | \(k=4\) |
|---|---|---|---|---|---|
| 1 | complex | 67 classes, min 1 | 58, min 2 | 12, min 3 | none |
| 1 | real | 14, min 2 | 9, min 3 | 1, min 4 | none |
| 2 | complex | 67, min 1 | none | none | none |
| 3 | complex | 67, min 1 | 104, min 2 | 41, min 3 | 5, min 4 |
| 3 | real | 32, min 2 | 31, min 3 | 8, min 4 | none |

The next table lists, for each \((t,r,k,s)\) in Parts 1 and 2, the number of
classes, the minimum of \(v_2(m_E)-\beta_E\), the largest
\(\operatorname{sel}_2\), the number of classes where the Selmer bound is
attained, and the number where \(\beta_E\ge s-1+t+2r\).

| part | \(t\) | \(r\) | \(k\) | \(s\) | classes | \(\min(v_2(m_E)-\beta_E)\) | \(\max\operatorname{sel}_2\) | bound attained | \(\beta_E\) suffices |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | 0 | 1 | 2 | 48 | 1 | 2 | 10 | 48 |
| 1 | 1 | 0 | 1 | 3 | 29 | 1 | 2 | 0 | 8 |
| 1 | 1 | 0 | 2 | 2 | 49 | 2 | 2 | 7 | 49 |
| 1 | 1 | 0 | 2 | 3 | 15 | 2 | 2 | 0 | 4 |
| 1 | 1 | 0 | 3 | 2 | 11 | 3 | 1 | 0 | 11 |
| 1 | 1 | 0 | 3 | 3 | 2 | 4 | 1 | 0 | 1 |
| 1 | 1 | 1 | 1 | 2 | 1 | 5 | 2 | 0 | 0 |
| 1 | 1 | 1 | 2 | 2 | 1 | 5 | 0 | 0 | 0 |
| 1 | 2 | 0 | 1 | 2 | 2 | 1 | 2 | 0 | 2 |
| 1 | 2 | 0 | 1 | 3 | 1 | 3 | 1 | 0 | 1 |
| 1 | 2 | 0 | 2 | 2 | 2 | 2 | 2 | 0 | 2 |
| 2 | 0 | 0 | 1 | 2 | 2 | 1 | 1 | 1 | 0 |
| 2 | 0 | 1 | 1 | 2 | 22 | 4 | 2 | 0 | 0 |
| 2 | 0 | 2 | 1 | 2 | 1 | 11 | 0 | 0 | 0 |
| 2 | 1 | 0 | 1 | 2 | 20 | 1 | 2 | 3 | 20 |
| 2 | 1 | 1 | 1 | 2 | 4 | 4 | 2 | 0 | 0 |
| 2 | 2 | 0 | 1 | 2 | 18 | 1 | 3 | 1 | 18 |

What the tables show:

- The theorem on the Selmer form proves \(2^{\operatorname{sel}_2(E)}\mid m_E\)
  for 201 of the 228 rows (200 of 227 distinct classes): the script counts the classes with
  \(\beta_E+k\ge s-1+t+2r\) for complex \(K\), and with
  \(\beta_E+k+1\ge s-1+t+2r\) for real \(K\). The bound
  \(v_2(m_E)\ge\beta_E\) alone suffices for 164 rows. The 27 remaining classes all
  have a prime with trivial Frobenius. The split-prime theorem covers
  all 27.
- The bounds of the theorem on the base primes are sharp for both signs and
  for every \(k\) that occurs, if the Manin constants of the curves attaining
  the minimum are odd. The block computations below give \(\varepsilon_E=k\)
  at five levels with complex \(K\), and \(\varepsilon_E=k+1\) at four levels
  with real \(K\), without that assumption.
- The Selmer bound is attained in 22 classes. One of them is the curve
  \([1,0,0,8,511]\) of conductor \(220241=7\cdot73\cdot431\), with \(t=2\),
  rank 3 and \(v_2(m_E)=8\).
- The 22 classes with \(t=0\), \(r=1\) in Part 2 have \(v_2(m_E)\ge4\).
  The [two classes at 431](HECKE_WATKINS_SCALAR_AT_TWO.md#the-two-curves-of-conductor-431)
  have values 1 and 3. Comparing minima does not isolate a contribution.
  At 17671 the [integral calculation](HECKE_WATKINS_SPLIT_PRIMES.md#the-elliptic-points-at-17671-and-26291)
  separates newness, the sign, and the remaining congruence exponent.

`ellmoddegree` returns \(m_E/c^2\) for the Manin constant \(c\). Its valuation is
a lower bound for \(v_2(m_E)\). So a failure of P2, P3, P4, O5 or P6 in the
output could come from an even Manin constant, and none occurred. A minimum
in the tables is the minimum of the computed values. Isogenies in these
classes have odd degree, so \(v_2(m_E)\), \(\operatorname{sel}_2\) and every
\(v_2(n_q)\) depend only on the class. The survey is a finite computation and
proves nothing beyond its classes. The run took seven minutes with PARI/GP
2.15.4 on 24 December 2026. There is no independent replay.

## Integral blocks at nine levels

**Computation (The formula on nine integral Hecke blocks).**

The script
[`watkins_raises_blocks.gp`](hecke-slice-profiles/replay/watkins_raises_blocks.gp)
and its output
[`watkins_raises_blocks.txt`](hecke-slice-profiles/data/watkins_raises_blocks.txt)
compute \(\mathcal T\) and \(P\mathcal T\) as \(\mathbb Z_2\)-algebras for nine
curves. Eight have one transvection prime. The curve of conductor
\(7923=3\cdot19\cdot139\) has two. The prediction was written in the script
header before the first run: for each curve,
\[
 \ell\Psi_{\mathcal T}(\lambda_E)=\beta_E+\ell\Psi_{P\mathcal T}(\lambda_E),\qquad
 \ell\Psi_{\mathcal T}(\lambda_E)=v_2(\texttt{ellmoddegree}(E)),
\]
and the special fibres of \(\mathcal T\) and \(P\mathcal T\) have the same socle
dimension.

All three statements hold at all nine levels.

| \(N'\) | curve | \(\operatorname{disc}K\) | \(q\) (\(n_q\)) | rank \(\mathcal T\) | rank \(P\mathcal T\) | base level: rank | \(\beta_E\) | \(\varepsilon_E\) | \(\ell\Psi_{\mathcal T}\) | socle | \(\operatorname{sel}_2\) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| \(649=11\cdot59\) | \([1,0,0,-1,4]\) | \(-59\) | 11 (2) | 12 | 4 | 59: 2 | 2 | 1 | 3 | 1 | 1 |
| \(749=7\cdot107\) | \([1,0,0,-4,-5]\) | \(-107\) | 7 (2) | 16 | 6 | 107: 2 | 2 | 3 | 5 | 1 | 1 |
| \(849=3\cdot283\) | \([1,1,1,5,-4]\) | \(-283\) | 3 (4) | 24 | 2 | 283: 10 | 3 | 2 | 5 | 1 | 1 |
| \(1477=7\cdot211\) | \([1,0,0,-6,7]\) | \(-211\) | 7 (2) | 16 | 4 | 211: 4 | 2 | 1 | 3 | 1 | 2 |
| \(1819=17\cdot107\) | \([1,-1,0,8,-1]\) | \(-107\) | 17 (2) | 8 | 2 | 107: 2 | 2 | 1 | 3 | 1 | 0 |
| \(2505=3\cdot5\cdot167\) | \([1,0,0,-10,-25]\) | \(-835\) | 3 (2) | 24 | 8 | 835: 4 | 2 | 2 | 4 | 1 | 1 |
| \(2815=5\cdot563\) | \([1,0,0,10,-25]\) | \(-563\) | 5 (4) | 36 | 4 | 563: 14 | 3 | 1 | 4 | 1 | 1 |
| \(5603=13\cdot431\) | \([1,1,1,-14,18]\) | \(-431\) | 13 (2) | 16 | 4 | 431: 4 | 2 | 2 | 4 | 3 | 1 |
| \(7923=3\cdot19\cdot139\) | \([1,1,1,8,-28]\) | \(-139\) | 3 (2), 19 (2) | 32 | 2 | 139: 2 | 4 | 3 | 7 | 1 | 2 |

Here \(\varepsilon_E=\ell\Psi_{P\mathcal T}(\lambda_E)\) is computed in
\(P\mathcal T\), the column \(\ell\Psi_{\mathcal T}\) is computed in
\(\mathcal T\), and in every row it equals both \(\beta_E+\varepsilon_E\) and the
valuation of `ellmoddegree`. The socle dimension is the same for \(\mathcal T\)
and \(P\mathcal T\) in every row.

What the table shows:

- At 7923 both pairs are applied together: \(\beta_E=4\), \(\varepsilon_E=3\),
  and the valuation is 7. This is the only test of the formula with two
  transvection primes on a block.
- (H-low) holds at all nine levels. The script computes the block of
  \(\bar\rho\) at the base level directly, and its rank is positive.
- At 5603 the base block at 431 has rank 4, and both \(\mathcal T\) and
  \(P\mathcal T\) have socle dimension 3. This is the type-three block of
  Theorem B.1 carried up by Theorem C.
- \(\varepsilon_E=k\) at 649, 1477, 1819 and 2815, where \(k=1\), and at 2505,
  where \(k=2\). It is larger at 749, 849, 5603 and 7923.
- \(P\mathcal T\ne\mathbb Z_2\) in every row.
- In the eight rows with one transvection prime, the forms new at \(q\) with
  the other sign have the same rank as \(P\mathcal T\). This is an observation
  from the output line "rank T - 2*(base rank) - rank PT".

Method. The script uses modular symbols of both signs. On PARI's basis the
Hecke operators and the star involution are integral at these levels, which
the script checks. The lattice is the saturated integer kernel of
\(\mathrm{star}-1\). The block is the joint generalized eigenspace modulo
\(2^{140}\) of the \(T_p-a_p(E)\) modulo 2, for all primes up to the Sturm bound
\(\psi(N')/6\) and all primes dividing \(N'\). These operators generate the
Hecke algebra as a ring
([Agashe–Stein, appendix](https://www.math.fsu.edu/~agashe/math/appdx.pdf)).
The algebra is the closure of their restrictions under products. For
\(P\mathcal T\) the same is done on the saturated integer kernel of
\(\mathrm{star}-1\) and of the \(U_q-a_q(E)\). The length
\(\ell\Psi\) is computed from the structure constants as the valuation of
\(\lambda_E\) on the annihilator of \(\ker\lambda_E\). The script stops if a
lattice is not saturated, if a kernel has the wrong rank, if the restricted
operators do not commute, if the algebra and the block have different ranks,
or if the precision is not sufficient.

The base block is computed at level \(N=N'/\prod_Qq\) with residue 0 for
\(T_q\), \(q\in Q\), and the residues of \(E\) elsewhere, for all primes up to
the Sturm bound of the full level \(N'\). A mod 2 eigensystem of level \(N\)
with these residues gives, with \(U_q=1\), a mod 2 eigenform of level \(N'\)
whose coefficients agree with those of \(E\) up to that bound. It is then the
reduction of \(E\). So a positive rank is equivalent to (H-low) for \(E\).

The run took 20 minutes on one core with PARI/GP 2.15.4 on 24 December 2026,
of which 15 minutes were spent at level 7923. The script was run several times
while it was being changed: first a non-square lattice basis, then the memory
needed at the larger levels. Every level that was reached gave the same
values in every run. The level 7923 was added after the eight smaller levels
had passed. There is no independent replay. The computation proves the
formula only for these nine curves.

## Integral blocks with a real cubic field

**Computation (Integral blocks at six conductors with a real cubic field).**

The nine blocks above all have complex \(K\). The script
[`watkins_raises_real_blocks.gp`](hecke-slice-profiles/replay/watkins_raises_real_blocks.gp)
runs the same functions on six curves with real \(K\) and no prime of \(R\).
Its output is
[`watkins_raises_real_blocks.txt`](hecke-slice-profiles/data/watkins_raises_real_blocks.txt).
The predictions were written in the script header before the first run:

- **R1** \(\ell\Psi_{P\mathcal T}(E)\ge k+1\);
- **R2** \(\operatorname{rank}P\mathcal T\) is divisible by \(2^k\) and is at least
  \(2^{k+1}\);
- **R3** the block of \(E[2]\) at the base level has rank divisible by \(2^k\)
  and at least \(2^{k+1}\);
- **R4** \(\ell\Psi_{\mathcal T}(E)=\beta_E+\ell\Psi_{P\mathcal T}(E)\).

All four hold at all six curves.

| curve | conductor | \(\operatorname{disc}K\) | \(k\) | \(t\) | rank \(P\mathcal T\) | \(\varepsilon_E=\ell\Psi_{P\mathcal T}\) | base rank | \(\ell\Psi_{\mathcal T}=\beta_E+\varepsilon_E\) |
|---|---|---|---|---|---|---|---|---|
| \([1,0,0,-2,-1]\) | \(229\) | 229 | 1 | 0 | \(4=2\cdot2\) | 3 | 4 | \(3=0+3\) |
| \([1,-1,1,-12,18]\) | \(469=7\cdot67\) | 469 | 2 | 0 | \(12=4\cdot3\) | 5 | 12 | \(5=0+5\) |
| \([1,0,1,-7,-7]\) | \(1101=3\cdot367\) | 1101 | 2 | 0 | \(8=4\cdot2\) | 3 | 8 | \(3=0+3\) |
| \([1,1,1,-5,-6]\) | \(2089\) | 2089 | 1 | 0 | \(18=2\cdot9\) | 2 | 18 | \(2=0+2\) |
| \([1,1,1,-12,0]\) | \(3687=3\cdot1229\) | 1229 | 1 | 1 | \(4=2\cdot2\) | 2 | 8 | \(5=3+2\) |
| \([1,1,0,-7,4]\) | \(5685=3\cdot5\cdot379\) | 5685 | 3 | 0 | \(16=8\cdot2\) | 4 | 16 | \(4=0+4\) |

So \(\varepsilon_E=k+1\) at four of the six curves, and the rank of
\(P\mathcal T\) is the least allowed, \(2^{k+1}\), at four. The bound for real
\(K\) in the theorem on the base primes is attained, with no assumption on
the Manin constant. In each case \(\ell\Psi_{\mathcal T}\) equals \(v_2\) of
`ellmoddegree`. At 3687 the prime 3 is a transvection prime with \(n_3=4\),
and the formula of the theorem on the modular degree holds with
\(\beta_E=3\). At 2089 the special fibre has socle dimension three.

What was known before the run: the survey gives \(v_2\) of `ellmoddegree` for
these curves, and four of them were chosen because that value is
\(\beta_E+k+1\). So R1 was expected, given R4 and an odd Manin constant. No
rank of a block with real \(K\) had been computed. R2 and R3 are the test of
freeness over the group ring of all \(k\) signs. For complex \(K\) the nine
blocks above have ranks divisible by \(2^{k-1}\), as the proposition requires:
8 at conductor 2505 with \(k=2\), and \(k=1\) elsewhere.

The script reads its functions from `watkins_raises_blocks.gp`. That file
gained a guard for this purpose, which leaves its own run unchanged; the
nine-curve run was not repeated with the edited file. A first attempt at the
run loaded no functions and computed nothing; the header of the script
records why. The run recorded here took 18 minutes with
PARI/GP 2.15.4 on 24 December 2026. There is no independent replay. The
computation proves these statements only for these six curves.

## The two forms at 25 discriminants

**Computation (The two forms of weight one at 25 cubic discriminants).**

The script
[`watkins_raises_weight_one.gp`](hecke-slice-profiles/replay/watkins_raises_weight_one.gp)
and its output
[`watkins_raises_weight_one.txt`](hecke-slice-profiles/data/watkins_raises_weight_one.txt)
test the proposition on the two forms directly. The fields are all non-Galois
cubic fields of odd squarefree discriminant in which 2 is not inert, with
\(|D|\le600\) for complex fields (20 fields) and \(D\le1300\) for real fields
(5 fields: 229, 469, 733, 1101, 1229). The prediction was written in the
script header before the first run: for every field, \(\varphi(q)\) and
\(\varphi(q^2)\) are reductions modulo 2 of forms in
\(S_2(\Gamma_0(|D|);\mathbb Z)\).

The prediction holds at all 25 fields. As a control, \(\varphi(q^w)\) for the
least odd prime \(w\nmid D\) is not in the reduced lattice at any of them.

Method. The cusp space is PARI's `mfinit([|D|,2],1)`. Its coefficient matrix up
to \(B=2\psi(|D|)/6+20\) terms is saturated by `matrixqz`. Since \(B\) exceeds
the Sturm bound, the saturated lattice is \(S_2(\Gamma_0(|D|);\mathbb Z)\)
truncated at \(B\). Membership modulo 2 is tested on the first \(B\)
coefficients. This is evidence, not a proof: agreement of a form with
\(\varphi\) up to \(B\) does not show agreement beyond \(B\). For \(D<0\) the
proposition is proved by theta series and the test guards against an error.
For \(D>0\) it is the only numerical test of the derivation from Wiese's
theorem and `prop:split`. The run took six seconds with PARI/GP 2.15.4 on
24 December 2026. There is no independent replay.

## What remains open

The [odd squarefree theorem](HECKE_WATKINS_RAMIFIED_TWO.md#statement)
gives Selmer divisibility for arbitrary cubic class rank with the
stated Fontaine–Mazur inputs. The [mixed parameter argument](HECKE_WATKINS_LOCAL_DEFECT.md#lifting-the-comparison-and-measuring-the-defect)
also supplies the inertia annihilator after the other cuts in this
setting. These conclusions leave two distinct questions.

- **The exact exponent.** The bounds \(\varepsilon_E\ge k\) and
  \(\varepsilon_E\ge k+1\) are attained in the data. What is the exact value?
  At prime level and complex \(K\) the note on prime conductor relates the
  excess to the class group of \(K\).
- **Review of the internal inputs.** The theorem on the exponent uses
  Theorem C and its corollary on signed pairs. For real \(K\) it uses
  `prop:split` as well. The theorem on the base primes uses the residual sign
  criterion and the proof of the corollary on the added signs, read with a
  larger group than the one in its statement. None of these has been reviewed
  outside this project. The six blocks with real \(K\) and the nine with
  complex \(K\) agree with every statement, which is a test and not a review.
- **(JL).** The proposition on Atkin–Lehner involutions needs its hypothesis
  checked against a primary source.

The [remaining questions](HECKE_WATKINS_SEMISTABLE.md#scope-and-remaining-questions)
are tracked separately from review and from the resolved divisibility bound.
