# Watkins's conjecture at prime level with trivial dyadic restriction

Watkins's conjecture says that \(2^{\operatorname{rank}E(\mathbb Q)}\) divides the
modular degree \(m_E\) of every elliptic curve \(E/\mathbb Q\). Allen proves the
stronger inequality \(2^{s+n-1}\mid m_E\), with \(s=\dim\operatorname{Sel}_2(E)\)
and \(n=\omega(N)\), when \(2\,\|\,N\), \(E[2](\mathbb Q)=0\) and every
multiplicative discriminant valuation is odd
([Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf)). His proof
passes through a complete intersection. This note asks whether his chain
survives in the series' regime. The Hecke algebra there is not a complete
intersection and the residual representation is trivial at 2. Allen's theorem
does not reach this regime, because the conductor is odd.

The [local defect theorem](HECKE_WATKINS_LOCAL_DEFECT.md#statement)
gives both hypotheses below for either sign of the discriminant.
For negative discriminant split at 2 the general argument relies on
the October 2026 Fontaine–Mazur preprint.

- Without the complete-intersection property, Allen's chain loses exactly the
  Wiles defect: \(v_2(m_E)\ge e(A)-\delta_E\) for the special fibre \(A\) of the
  local Hecke algebra.
- At prime level with trivial dyadic restriction, the cotangent space predicted
  by the series has two directions that the 2-Selmer group of \(E\) never meets:
  the class of \(-1\) (the level direction) and \(T_2-1\) (the ordinary unit).
  Where the series computes the defect, it is two, so these two directions pay
  for it exactly.
- Hence \(v_2(m_E)\ge \dim\operatorname{Sel}_2(K_3)-1\ge\dim\operatorname{Sel}_2(E)\)
  for the cubic field \(K\) of \(E[2]\). This needs two hypotheses: the cubic
  cotangent conjecture of Volume I holds at the block, and \(\delta_E\le2\).
- Both hypotheses are proved in the series for negative prime discriminant
  and odd cubic class number. There the Selmer group has dimension at most one,
  so Watkins's inequality is elementary. The non-complete-intersection structure
  adds exact values of \(v_2(m_E)\) and sharpness.
- Two examples in the positive family are 4481 and 11321, where the
  discriminant is positive. Integral computations of the Hecke blocks there
  give defect exactly two at each \(\mathbb Z_2\)-point: five at 4481, three
  of them elliptic curves, and four at 11321, two of them elliptic curves.
- The conditional bound depends only on \(K\). For \(N\equiv1\bmod 8\) it predicts
  \(4\mid m_E\) for every such curve. In a survey of 249 isogeny classes it
  never fails and is attained in 125.

## What is known

- Allen's chain ([§5 and Corollary 4.5](https://patrick-allen.github.io/research/watkins.pdf))
  bounds the 2-Selmer group by a Galois cohomology group of the adjoint
  representation (Lemmas 5.5-5.7). He maps that group to the tangent space of a
  deformation ring \(R_D\), with a one-dimensional kernel (Lemma 5.9). Theorem 4.3
  identifies \(R_D\) with a Hecke algebra that is a complete intersection.
  Wiles's numerical criterion (Corollary 4.5) then bounds the tangent dimension
  by the length of \(\mathcal O/\eta\), which is \(v_2(m_E)\) when \(4\nmid N\).
  Allen remarks that at an odd multiplicative prime where the residual
  representation is trivial, the deformation ring is likely not a complete
  intersection.
- Agashe, Ribet and Stein prove \(m_E\mid r_E\), with
  \(\operatorname{ord}_p r_E=\operatorname{ord}_p m_E\) whenever
  \(\operatorname{ord}_p N\le1\), where \(r_E\) is the congruence number
  ([Theorem 2.1 and Remark 5.3](https://www.math.fsu.edu/~agashe/math/moddeg3.pdf)).
  Their counterexamples to \(r_E=m_E\) fail multiplicity one. The equality of
  2-adic valuations at odd level does not need multiplicity one.
- Calegari and Emerton prove that a curve of prime conductor without rational
  2-torsion and with odd modular degree has \(N\equiv3\bmod8\). If the 2-adic
  local Hecke algebra at an irreducible residual system of prime level is
  \(\mathbb Z_2\), the system is supersingular at 2 and totally complex
  ([Theorems 1.6 and 1.7](https://arxiv.org/abs/math/0503359)). In the regime
  below, the reduction at 2 is ordinary, so \(m_E\) is even.
- Kazalicki and Kohen state, in their abstract, that odd modular degree forces
  rank zero. They also state that Watkins's conjecture holds for rank-two curves
  of prime conductor and positive discriminant
  ([arXiv 1611.05671](https://arxiv.org/abs/1611.05671)). Kazalicki and
  Slijepčević state, in their abstract, that \(4\mid m_E\) for every
  positive-rank curve of prime conductor and root number \(+1\). This gives
  Watkins's conjecture in rank two ([arXiv 2608.13371](https://arxiv.org/abs/2608.13371)).
  Bhakta, Krishnamoorthy and Pasupulati treat prime conductor under extra
  hypotheses ([arXiv 2308.13708](https://arxiv.org/abs/2308.13708)). For these
  three only the abstracts and parts of the text were read.
- For quadratic twists with rational 2-torsion, see Esparza-Lozano and Pasten
  ([arXiv 2102.04185](https://arxiv.org/abs/2102.04185)) and Caro
  ([arXiv 2206.10008](https://arxiv.org/abs/2206.10008)). Curves with rational
  2-torsion lie outside the regime here.
- The 2-parity theorem over \(\mathbb Q\) is the case \(p=2\) of
  [Theorem 1.4](https://arxiv.org/pdf/math/0610290v3) of Dokchitser and
  Dokchitser. They attribute this case to Monsky. It concerns the
  \(2^\infty\)-Selmer corank.

The series cites Allen in the introduction of Volume I. It notes that his local
image has order two, while the prime family of Volume I has trivial local image.

## The setting

Let \(N\) be an odd prime and \(E/\mathbb Q\) an elliptic curve of conductor
\(N\) with \(E[2](\mathbb Q)=0\) and \(E[2]\subset E(\mathbb Q_2)\). Write
\(\bar\rho\) for the representation on \(E[2]\), \(K\) for a cubic subfield of
\(\mathbb Q(E[2])\), and \(\operatorname{Sel}_2(K_3)\) for the square classes of
\(K\) with all valuations even (Volume I, §I.1.3.1.1). Put
\[
 s=\dim_{\mathbb F_2}\operatorname{Sel}_2(K_3)=r_1+r_2+h_2,\qquad
 h_2=\dim_{\mathbb F_2}\operatorname{Cl}(K)[2],
\]
and \(\operatorname{sel}_2(E)=\dim_{\mathbb F_2}\operatorname{Sel}_2(E)\).
Let \(\mathfrak m\) be the maximal ideal of the full Hecke algebra of
\(S_2(\Gamma_0(N))\) at \(\bar\rho\), \(\mathcal T\) its completion at
\(\mathfrak m\), \(A=\mathcal T/2\mathcal T\), and \(e(A)\) the embedding
dimension. For the point \(\lambda_E:\mathcal T\to\mathbb Z_2\) with kernel
\(J\), the series writes \(\Phi_E=J/J^2\), \(\Psi_E=\mathbb Z_2/\lambda_E(\operatorname{Ann}J)\)
and \(\delta_E=\ell\Phi_E-\ell\Psi_E\) (Volume I, §I.1.5.6 and Theorem I.1.B.2).

**Lemma (Shape of the regime).**

The curve has good ordinary reduction at 2. The valuation \(v_N(\Delta_E)\) is
odd, and inertia at \(N\) acts through a transposition. The field \(K\) has
discriminant \(D=\pm N\) with \(D\equiv1\bmod 8\), so \(N\equiv\pm1\bmod8\).
Also \(D<0\) exactly when \(E(\mathbb R)\) is connected. Thus \(K\) and
\(\bar\rho\) form a cubic system of Volume I, §I.1.2, and \(E\) lies in its
ordinary block.

*Proof.* At supersingular reduction, inertia at 2 acts on \(E[2]\) through a
fundamental character of level two, which is nontrivial. Trivial dyadic
restriction therefore forces ordinary reduction, and \(T_2=a_2(E)\) is a unit.

If \(v_N(\Delta_E)\) were even, the Tate parametrisation would make \(\bar\rho\)
unramified at \(N\). It is unramified at 2 as well, so \(\mathbb Q(E[2])\)
would be unramified everywhere. That field would then be \(\mathbb Q\),
contradicting \(E[2](\mathbb Q)=0\). Hence inertia at \(N\) has order two. Its
decomposition group equals inertia, since a transposition is not normal in
\(S_3\). Consequently \(N=\mathfrak p^2\mathfrak q\) in \(K\), with residue
degrees one. Tame ramification gives \(v_N(D)=1\). The quadratic resolvent
\(\mathbb Q(\sqrt D)\) is unramified at 2, and 2 splits completely in it. This
gives \(D\equiv1\bmod8\). Finally \(D>0\) exactly when all three 2-torsion
points are real, that is, when \(\Delta_E>0\). \(\square\)

## Allen's chain with a defect

**Proposition (Modular degree, cotangent space and Wiles defect).**

Let \(E/\mathbb Q\) have conductor \(N\) with \(4\nmid N\), and let \(\mathcal T\)
and \(A\) be the local Hecke algebra and its special fibre at the 2-adic
residual system of \(E\). Then
\[
 v_2(m_E)=\ell\Psi_E=\ell\Phi_E-\delta_E\ \ge\ e(A)-\delta_E .
\]
If \(\mathcal T\) is a complete intersection, \(\delta_E=0\). This is the
inequality \(\dim(\text{tangent space})\le\ell(\mathcal O/\eta)\) of Allen's
Corollary 4.5.

*Proof.* By Agashe–Ribet–Stein, Remark 5.3, the congruence number is the order
of \(\mathbb Z/\lambda_E(\operatorname{Ann}_{\mathbb T}I_E)\), where
\(I_E\) is the kernel of the eigencharacter on the full Hecke algebra
\(\mathbb T\). After tensoring with \(\mathbb Z_2\), the algebra
\(\mathbb T\otimes\mathbb Z_2\) is the product of its completions. The
annihilator of \(I_E\) lies in the factor at \(\mathfrak m\), so
\(v_2(r_E)=\ell\Psi_E\). Theorem 2.1 of Agashe–Ribet–Stein gives
\(v_2(m_E)=v_2(r_E)\), since \(\operatorname{ord}_2N\le1\).

Next, \(\lambda_E(\mathfrak m_{\mathcal T})=2\mathbb Z_2\), so
\(\mathfrak m_{\mathcal T}=J+2\mathcal T\). Then
\(J\cap(\mathfrak m^2+2\mathcal T)=J^2+(J\cap 2\mathcal T)=J^2+2J\), because
\(\mathcal T\) is torsion-free. Thus
\(\Phi_E/2\Phi_E\simeq\mathfrak m/(\mathfrak m^2+2\mathcal T)=\mathfrak m_A/\mathfrak m_A^2\).
A finite \(\mathbb Z_2\)-module needs at least \(\dim\Phi_E/2\Phi_E\) cyclic
summands, each of length at least one, so \(\ell\Phi_E\ge e(A)\). The value
\(\delta_E\) is the defect by definition. It vanishes for complete
intersections by Wiles's numerical criterion. \(\square\)

The modular degree here is that of the optimal curve. Isogenies in the class
have odd degree, because a rational 2-isogeny would give a rational 2-torsion
point. So \(v_2\) is the same for every curve of the class.

## Selmer classes in the deformation tangent space

**Proposition (Cubic-field 2-descent with trivial dyadic restriction).**

In the setting above, \(\operatorname{Sel}_2(E)\) lies in the subgroup of
\(\operatorname{Sel}_2(K_3)\) of classes with square norm. That subgroup has
dimension \(s-1\), so \(\operatorname{sel}_2(E)\le s-1\). A class \(x\) of this
subgroup lies in \(\operatorname{Sel}_2(E)\) exactly when:

1. \(x\) is a square in \(K_{\mathfrak q}=\mathbb Q_N\) at the simple prime
   \(\mathfrak q\) above \(N\);
2. \(x\equiv1\bmod4\), up to squares, at the dyadic place of \(K\) that
   belongs to the 2-torsion point in the kernel of reduction;
3. if \(D>0\), \(x\) lies in the Kummer image of \(E(\mathbb R)\).

*Proof.* The permutation module on the three nonzero 2-torsion points is
\(\mathbb F_2\oplus E[2]\), since three is odd. Shapiro's lemma therefore
identifies \(H^1(\mathbb Q,E[2])\) with the classes in
\(K^\times/K^{\times2}\) of square norm. The class of \(P\) is \(x(P)-\theta\),
and its coordinate at the embedding \(\theta\mapsto e_i\) is the Weil pairing
of the Kummer cocycle with the point \(P_i\).

At \(\ell\nmid2N\) the local condition is unramified, so valuations are even.

At \(N\), the Tamagawa number is \(v_N(\Delta)\) or \(1\), and both are odd.
Hence the Kummer image is the unramified subgroup. It is generated by the
unramified character times the inertia-fixed point \(P_{\mathfrak q}\). Its
\(\mathfrak q\)-coordinate is trivial and its \(\mathfrak p\)-coordinate is the
unramified class of \(K_{\mathfrak p}\). Thus the conditions at \(N\) are: a
square at \(\mathfrak q\), and a unit at \(\mathfrak p\).

At 2 the connected-étale sequence of \(E[2]\) over \(\mathbb Z_2\) has
extension class in \(\mathbb Z_2^\times/\mathbb Z_2^{\times2}\). This class
injects into \(\mathbb Q_2^\times/\mathbb Q_2^{\times2}\), and it is trivial
there because the Galois action is trivial. So \(E[2]\simeq\mu_2\times\mathbb Z/2\)
over \(\mathbb Z_2\), with \(\mu_2\) spanned by the connected point \(P_c\). The
Kummer image is the flat cohomology, namely unit classes on \(\mu_2\) and
unramified classes on \(\mathbb Z/2\). Write a class as
\(\chi P_c+\psi P_d\). Its coordinates are \(\psi\) at \(c\), \(\chi\) at \(d\)
and \(\chi\psi\) at the third place. So the local condition is: units at all
three dyadic places, and the unramified class \(\{1,5\}\) at \(c\).

All valuations are therefore even, which gives the inclusion. If
\((x)=\mathfrak a^2\), then \(N(x)=\pm N(\mathfrak a)^2\). Since
\(N(-1)=-1\), the norm-square classes have codimension exactly one. The listed
conditions are the remaining local conditions. \(\square\)

**Remark (Where the Selmer group sits in the cotangent space).**
Volume I, §I.1.3.1.1 proves the row bound
\[
 e(A)\le1+\dim\mathcal Y=\omega(N)+\dim\operatorname{Sel}_2(K_3)=1+s .
\]
Here \(\mathcal Y\) is dual to \(\mathcal X/\langle D\rangle\), and
\(\mathcal X=\operatorname{Sel}_2(K_3)\oplus\mathbb F_2[N]\) is the space of
square classes with even valuations away from the simple prime above \(N\). The
extra one is the direction of \(T_2-1\), which is the ordinary unit \(\alpha\).
The quotient by \(D\) identifies \(\mathcal X/\langle D\rangle\) with
\(\operatorname{Sel}_2(K_3)\). When \(D=-N\) it matches the level class \([N]\)
with the class of \(-1\). By the descent proposition, \(\operatorname{Sel}_2(E)\)
lies in a hyperplane of this space that misses \(-1\). So it misses two
independent directions of the row space:

- the class of \(-1\), which for \(D=-N\) is the level direction
  \(U_N-1\) (the level row reads one on \(-1\) in the proof of Lemma I.1.3.6);
- the direction of \(T_2-1\).

Allen's Lemmas 5.7 and 5.9 give \(\dim(\text{tangent})\ge\operatorname{sel}_2+n-1\),
which at \(n=1\) is only \(\operatorname{sel}_2\). With trivial dyadic restriction,
Conjecture I.1.1 would put the cotangent dimension at least two above
\(\operatorname{sel}_2(E)\).

On the deformation side, Theorem `th:unified` of Volume I, paper 2 (Class group
multiplicity and embedding dimension) counts the minimal ordinary problem of
P10 at an odd-rotation dihedral image. With \(m_V=h_2\) and \(t=1\) exactly when
\(D>0\), it gives
\[
 e(\mathcal R/2)=m_V+\omega(N)+2+t=1+s .
\]
This is the same number.

## The Watkins bound

**Theorem (Selmer form of Watkins's conjecture, conditional).**

In the setting above, assume:

- **(T)** \(e(A)=1+s\) for the ordinary block of \(\bar\rho\), which is Conjecture
  I.1.1 at this block;
- **(D)** \(\delta_E\le2\).

Then
\[
 v_2(m_E)\ \ge\ s-1\ \ge\ \operatorname{sel}_2(E)\ \ge\ \operatorname{rank}E(\mathbb Q),
\]
and more precisely
\(v_2(m_E)-\operatorname{sel}_2(E)\ge(2-\delta_E)+(s-1-\operatorname{sel}_2(E))\).
In particular \(2^{\operatorname{sel}_2(E)}\mid m_E\). This is Allen's
inequality (1) with \(n=1\), here at odd prime conductor.

*Proof.* The proposition on the Wiles defect, (T) and (D) give
\(v_2(m_E)\ge e(A)-\delta_E=1+s-\delta_E\ge s-1\). The descent proposition
gives \(\operatorname{sel}_2(E)\le s-1\). Since \(E[2](\mathbb Q)=0\), the
Kummer map embeds \(E(\mathbb Q)/2E(\mathbb Q)\), of dimension equal to the
rank, in \(\operatorname{Sel}_2(E)\). \(\square\)

**Status of the hypotheses.**
The row bound always gives \(e(A)\le1+s\), so (T) is the reverse inequality. It
is proved:

- for \(D=-N\) with odd cubic class number, by Theorem I.1.B.1, where
  \(\mathcal R\simeq\mathcal T\);
- at 4481 and 11321, by Theorems I.1.3.9 and I.1.4.1;
- for \(D=-N\) with cubic class number twice an odd number
  (`ARITH-HECKE-SINGLE-CLASS-COTANGENT`, \(e(A)=4\));
- in the transverse case with \(h_2=1\)
  (`ARITH-HECKE-TRANSVERSE-COTANGENT`).

The [minimal comparison](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison)
now gives (T) throughout the present elliptic setting, with the
[additional preprint inputs](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support)
for general negative \(D\) split at two. The broader question
`GAP-ARITH-HECKE-SLICE-EMBEDDING-DIMENSION-SELMER` concerns cubic
fields without the elliptic hypothesis as well.

Hypothesis (D) follows from the same comparison by the
[determinantal calculation](HECKE_WATKINS_LOCAL_DEFECT.md#defect-of-a-determinantal-presentation).
It has also been computed
at 4481 and 11321 (see the computations of the integral blocks below), where
\(\delta=2\) at every \(\mathbb Z_2\)-point. In the first family Theorem I.1.B.2 gives
\(\delta_\lambda=2\min\{1,\nu(\lambda(x))/e\}\), which is \(2\) at a
\(\mathbb Z_2\)-point. If the formula \(\delta_\lambda=2t_\lambda/e\) holds more
generally, (D) follows. Indeed \(t_\lambda\le e\): the determinant is
cyclotomic, and \(3\in\chi_{\rm cyc}(G_{\mathbb Q_2})\) with \(3-1=2\).

**Corollary (Negative prime discriminant with odd cubic class number).**

Let \(D=-N\) and let the class number of \(K\) be odd. Let \(\varepsilon_0\)
be the fundamental unit of norm \(+1\) (up to sign). Then:

1. \(\operatorname{Sel}_2(E)\subset\langle\varepsilon_0\rangle\). Membership
   is decided by conditions 1 and 2 of the descent proposition, and
   \(\operatorname{sel}_2(E)\le1\).
2. \(v_2(m_E)\ge1\), and \(2^{\operatorname{sel}_2(E)}\mid m_E\).
3. With \(x\), \(b=\lambda_E(x)\) and the sign polynomials \(q\) (on
   \(W_N=+1\)) and \(f\) (on \(W_N=-1\)) of Lemma I.1.5.6,
   \[
    v_2(m_E)=\begin{cases}1+\nu(q'(b)), & W_N(E)=+1,\\
                          \nu(f'(b))-1, & W_N(E)=-1.\end{cases}
   \]
4. \(\operatorname{sel}_2(E)=(1+W_N(E))/2\), where \(W_N(E)=-a_N(E)\). So
   \(\varepsilon_0\in\operatorname{Sel}_2(E)\) exactly when \(W_N(E)=+1\).

*Proof.*
- (1) Here \(s=2\) and \(\operatorname{Sel}_2(K_3)=\langle-1,\varepsilon_0\rangle\).
- (2) Hypothesis (T) is Theorem I.1.B.1. Hypothesis (D) is Theorem I.1.B.2,
  since \(\nu(b)\ge1\).
- (3) Lemma I.1.5.6 with \(e=t=1\) gives
  \(\ell\Psi_E=1+\nu(q'(b))\) and \(\nu(f'(b))-1\) on the two signs. Then
  apply \(v_2(m_E)=\ell\Psi_E\).
- (4) By Dokchitser–Dokchitser, Theorem 1.4, the \(2^\infty\)-Selmer corank has
  the parity of the root number \(w(E)\). The Cassels–Tate pairing is
  alternating, so the finite part of \(Ш(E)[2^\infty]\) has even
  \(\mathbb F_2\)-rank in its 2-torsion. Hence
  \(\operatorname{sel}_2(E)\equiv(1-w(E))/2\bmod2\). At prime level and weight
  two, \(w(E)=-W_N(E)\). Now use (1). \(\square\)

In this family Watkins's inequality does not need the non-complete-intersection
structure. Part 1 and Calegari–Emerton's Theorem 1.7 already give it: ordinary
reduction makes \(\mathcal T\ne\mathbb Z_2\), and a local order of rank above
one has \(\ell\Psi_E\ge1\). What the structure adds is the exact value (3) and
the sharpness at 431 below.

## The two curves of conductor 431

**Computation (The two curves of conductor 431).**

The block at 431 has depth \(r=2\). It consists of \(E_1\), \(E_0\), and a
\(\mathbb Q_2\)-conjugate pair, which is a quadratic 2-adic factor of the
24-dimensional newform orbit.

| | \(E_0=[1,0,0,0,-1]\) | \(E_1=[1,-1,1,-9,-8]\) |
|---|---|---|
| \(a_2\), \(a_{431}\) | \(-1,\ -1\) | \(-1,\ +1\) |
| \(W_N\), root number | \(+1,\ -1\) | \(-1,\ +1\) |
| rank, \(\operatorname{sel}_2\) | 1, 1 | 0, 0 |
| \(b=a_3+1\) | 2 | 4 |
| \(\ell\Psi_E\) from Lemma I.1.5.6 | \(1+\nu(q'(2))=1\) | \(\nu(f'(4))-1=3\) |
| \(\ell\Phi_E=\ell\Psi_E+2\) | 3 | 5 |
| \(m_E\) (PARI) | \(10\) | \(40\) |

The sign ranks are 3 on \(W_N=-1\) and 1 on \(W_N=+1\), and
\(\nu(f'(4))=4\). Both predicted values of \(\ell\Psi_E\) equal \(v_2(m_E)\).

The cubic field is \(X^3+X^2-64\) (with \(X=4x\) for \(E_0\)). It has
discriminant \(-431\) and class number one. The unit \(\varepsilon_0\) is a
square at the simple prime above 431. At the three dyadic embeddings its
classes modulo 8 are \(7,3,5\). The connected point of \(E_0\) sits at the
embedding with class 5, so \(\varepsilon_0\in\operatorname{Sel}_2(E_0)\). The
connected point of \(E_1\) sits at the embedding with class 7, so
\(\operatorname{Sel}_2(E_1)=0\). The generator \((1,0)\) of \(E_0(\mathbb Q)\)
has descent image \(\varepsilon_0\). The two curves share \(\bar\rho\) and
\(K\). They differ in the Fricke sign and in which dyadic place carries the
connected point, and that place decides the Selmer group.

At \(E_0\), Allen's Corollary 4.5 would need
\(e(A)\le\ell(\mathbb Z_2/\eta)=v_2(m_E)\). Here \(e(A)=3>1=v_2(m_E)\), so the
complete-intersection step cannot simply be dropped. The corrected chain is
\(\operatorname{sel}_2+2\le e(A)\le\ell\Phi_E=\ell\Psi_E+\delta_E\), that is
\(1+2\le3\le1+2\), with equality at every step.

Scripts:
[watkins_controls_431.gp](hecke-slice-profiles/replay/watkins_controls_431.gp),
[watkins_block_431.gp](hecke-slice-profiles/replay/watkins_block_431.gp),
[watkins_selmer_431.gp](hecke-slice-profiles/replay/watkins_selmer_431.gp).
Outputs: [watkins_431.txt](hecke-slice-profiles/data/watkins_431.txt).

## A survey of the regime

**Computation (Survey of 249 isogeny classes).**

The script enumerates reduced minimal models with \(a_1,a_3\in\{0,1\}\),
\(a_2\in\{-1,0,1\}\) and \(|a_4|,|a_6|\le40\). It keeps one curve for each
isogeny class of odd prime conductor \(N\le300000\) with \(E[2](\mathbb Q)=0\)
and three 2-adic roots of the 2-division cubic. Three predictions were fixed
before the first run:

- **P1** (descent, proved above): \(\operatorname{sel}_2\le s-1\).
- **P2** (parity, proved above): \(\operatorname{sel}_2\equiv(1-w)/2\).
- **P3** (the conditional theorem): \(v_2(m_E)\ge s-1\).

All 249 cubic class groups were certified with `bnfcertify`. There were no
failures of P1, P2 or P3, and no odd modular degree.

| sign of \(D\) | \(h_2\) | \(s-1\) | classes | \(v_2(m_E)=s-1\) | \(\operatorname{sel}_2=s-1\) |
|---|---|---|---|---|---|
| \(-\) | 0 | 1 | 96 | 55 | 44 |
| \(-\) | 1 | 2 | 72 | 37 | 36 |
| \(-\) | 2 | 3 | 13 | 10 | 4 |
| \(+\) | 0 | 2 | 53 | 21 | 10 |
| \(+\) | 1 | 3 | 15 | 2 | 4 |

All 68 classes with \(N\equiv1\bmod8\) have \(4\mid m_E\), including those of
rank zero and of root number \(-1\). The bound is attained, for example:

- at 4481, where \([1,-1,1,-13,20]\) has rank and Selmer rank two and
  \(v_2(m_E)=2\), and \([1,1,1,-6,2]\) has rank one and \(v_2(m_E)=2\);
- at 39023, where \([1,-1,1,-6,12]\) has \(h_2=2\) and
  \(\operatorname{rank}=\operatorname{sel}_2=v_2(m_E)=3\).

Both curves at 4481 have the 2-division field \(X^3-17X-8\) of Theorem I.1.3.9,
so they lie in that block, where \(e(A)=4=1+s\). With \(v_2(m_E)=2\), each of
them has \(\delta_E\ge e(A)-v_2(m_E)=2\). The integral computation below shows
\(\delta_E=2\) exactly. The curves of rank three in the
survey are those at 18097, 39023, 88337, 97423, 108343, 119689, 141319 and
157649. All of them satisfy Watkins's inequality.

Script: [watkins_scalar_survey.gp](hecke-slice-profiles/replay/watkins_scalar_survey.gp).
Output: [watkins_scalar_survey.txt](hecke-slice-profiles/data/watkins_scalar_survey.txt).

The modular degrees are PARI's `ellmoddegree`, which returns \(m/c^2\) for the
Manin constant \(c\). Since \(c\) is an integer, the 2-adic valuation of the
PARI value is a lower bound for \(v_2(m)\). So the absence of failures of P3
does not depend on \(c\). The equality counts and the exact values at 431 do
assume that \(c\) is odd. That was not checked here.

Isogenies within a class have odd degree, so the class chosen does not change
\(v_2\). The Selmer dimensions are PARI's `ell2cover`, and the ranks are
`ellrank` bounds, which agree in every listed class. This is a finite
computation and proves nothing beyond the listed classes.

## The integral block at 4481

**Computation (The integral Hecke block at 4481).**

The script uses PARI's integral modular symbols of sign \(+1\) at level 4481.
The Hecke matrices are integral on PARI's basis, so \(\mathbb Z^{374}\) is a
Hecke-stable lattice. The block is the joint generalized eigenspace, modulo
\(2^{120}\), of \(T_p-a_p(E)\) for all primes \(p\le747\), the Sturm bound. The
\(T_n\) with \(n\le747\) generate the Hecke algebra additively
([Agashe–Stein, Sturm generation and the integral pairing](sources/agashe-stein-hecke-generation-sturm.pdf)).
Since \(4481>747\), the \(T_p\) with \(p\le747\) therefore generate it as a ring.
The results:

- The block has rank 8. The algebra \(\mathcal T\) generated by the restricted
  \(T_p\) is free of rank 8 over \(\mathbb Z_2\). Its special fibre has Hilbert
  function \((1,4,3)\), so \(e(A)=4\), as in Theorem I.1.3.9. The Fricke
  involution lies in \(\mathcal T\), and its two eigenspaces have rank 4.
- \(\mathcal T\otimes\mathbb Q_2\simeq\mathbb Q_2^5\times L\) with
  \([L:\mathbb Q_2]=3\). Three of the five \(\mathbb Z_2\)-points are the
  eigensystems of the curves in the table. The script carries their
  eigenvalues as extra coordinates of \(\mathcal T\), and the rank stays 8, so
  each is a ring homomorphism on \(\mathcal T\). At the other two points the
  computed \(a_p\) are not small integers. Those points were not identified
  further.
- At every \(\mathbb Z_2\)-point, \(\delta=2\) and \(\Phi/2\Phi\simeq(\mathbb Z/2)^4\).

| curve | rank, \(\operatorname{sel}_2\) | \(W_N\) | \(\Phi_E\) | \(\ell\Phi_E\) | \(\ell\Psi_E\) | \(\delta_E\) | \(v_2\) of `ellmoddegree` |
|---|---|---|---|---|---|---|---|
| \(E_a=[1,-1,1,-13,20]\) | 2, 2 | \(-1\) | \((\mathbb Z/2)^4\) | 4 | 2 | 2 | 2 |
| \(E_b=[1,1,1,-6,2]\) | 1, 1 | \(+1\) | \((\mathbb Z/2)^4\) | 4 | 2 | 2 | 2 |
| \(E_c=[1,0,1,-197,-1077]\) | 1, 1 | \(+1\) | \(\mathbb Z/8\oplus(\mathbb Z/2)^3\) | 6 | 4 | 2 | 4 |

The prediction for \(E_a\) and \(E_b\), \(\delta_E=2\) and
\(\Phi_E\simeq(\mathbb Z/2)^4\), was fixed before the first run. That run also
found a third \(\mathbb Z_2\)-point whose \(a_2,\dots,a_{23}\) agree modulo
\(2^{38}\) with \(1,-2,3,-3,-3,-1,6,1,6\). The curve \(E_c\) with these
coefficients appears in the
[LMFDB list for conductor 4481](https://www.lmfdb.org/EllipticCurve/Q/4481/),
outside the coefficient box of the survey. Its values \(\ell\Psi=4\) and
\(\delta=2\) predicted \(v_2(m_{E_c})=4\) before its modular degree was
looked up or computed. PARI then gave valuation 4. For all three curves, PARI's value has
the same 2-adic valuation as \(\ell\Psi_E\). By the proposition on the Wiles
defect, \(\ell\Psi_E=v_2(m_E)\). This is consistent with an odd Manin
constant.

So at 4481 both hypotheses of the conditional theorem hold, with \(s=3\), and
its conclusion \(v_2(m_E)\ge2\ge\operatorname{sel}_2(E)\ge\operatorname{rank}\)
holds for all three curves. Watkins's inequality for these curves was already
visible from their modular degrees. What is new is the mechanism: the defect
is two, the number of cotangent directions that the Selmer group always
misses, and at
\(E_a\) every inequality of the chain is an equality,
\(\operatorname{sel}_2+2=e(A)=\ell\Phi=\ell\Psi+\delta=4\).

The block is found modulo \(2^{120}\). The working precision of the algebra is
\(2^{94}\), and the elementary divisors read off are at most 8. This is a finite
computation at one level, by an internal script. It has not been independently
replayed.

Script: [watkins_defect_4481.gp](hecke-slice-profiles/replay/watkins_defect_4481.gp).
Output: [watkins_defect_4481.txt](hecke-slice-profiles/data/watkins_defect_4481.txt).

## The integral block at 11321

**Computation (The integral Hecke block at 11321).**

The script is the one for 4481, with the level and the curves changed. Here the modular
symbols have dimension 944, and the Sturm bound is \(1887<11321\). The
[LMFDB list for conductor 11321](https://www.lmfdb.org/EllipticCurve/Q/11321/)
has three curves, each alone in its isogeny class and each with Manin constant 1.
Two have discriminant \(+11321\), so their 2-division field is the cubic field
\(X^3-29X-44\) of Theorem I.1.4.1. These are \(E_a=[1,0,0,-26,-53]\) and
\(E_c=[1,1,0,-13,-24]\). The script checks that their \(a_p\) agree modulo 2
for every prime \(p\le1887\). The third curve, \([1,1,0,6,1]\), has
discriminant \(-11321\), and its \(a_3\) is not congruent modulo 2 to that of
\(E_a\). So it lies outside the block.

Before the run, these values were predicted:

- \(e(A)=4\);
- for \(E_a\): \(\delta=2\), \(\ell\Psi=2\) and \(\Phi\simeq(\mathbb Z/2)^4\);
- for \(E_c\): \(\delta=2\), \(\ell\Psi=4\) and \(\ell\Phi=6\), with
  \(\Phi/2\Phi\simeq(\mathbb Z/2)^4\).

The LMFDB modular degrees (692 and 528) had already been seen, so only the
predictions of \(\delta\) and \(\Phi\) were blind. The results:

- The block has rank 8, and \(\mathcal T\) is free of rank 8 over
  \(\mathbb Z_2\). Its special fibre has Hilbert function \((1,4,3)\), so
  \(e(A)=4\), as in Theorem I.1.4.1. The Fricke involution lies in
  \(\mathcal T\), and its two eigenspaces have rank 4. Both curves' eigensystems
  are ring homomorphisms on \(\mathcal T\).
- \(\mathcal T\otimes\mathbb Q_2\simeq\mathbb Q_2^4\times L_1\times L_2\) with
  \([L_i:\mathbb Q_2]=2\). Two of the four \(\mathbb Z_2\)-points are \(E_a\)
  and \(E_c\). The \(a_p\) at the other two are not small integers.
- At every \(\mathbb Z_2\)-point, \(\delta=2\) and \(\Phi/2\Phi\simeq(\mathbb Z/2)^4\).

| curve | rank, \(\operatorname{sel}_2\) | \(W_N\) | \(\Phi_E\) | \(\ell\Phi_E\) | \(\ell\Psi_E\) | \(\delta_E\) | \(v_2\) of `ellmoddegree` |
|---|---|---|---|---|---|---|---|
| \(E_a=[1,0,0,-26,-53]\) | 2, 2 | \(-1\) | \((\mathbb Z/2)^4\) | 4 | 2 | 2 | 2 |
| \(E_c=[1,1,0,-13,-24]\) | 1, 1 | \(+1\) | \(\mathbb Z/8\oplus(\mathbb Z/2)^3\) | 6 | 4 | 2 | 4 |

All predictions held. The pattern is the same as at 4481, point for point. At
both levels the rank-two curve has \(W_N=-1\) and \(\Phi=(\mathbb Z/2)^4\), and
there \(\operatorname{sel}_2+2=e(A)=\ell\Phi=\ell\Psi+\delta=4\). The curve with
\(\Phi=\mathbb Z/8\oplus(\mathbb Z/2)^3\) has \(v_2(m_E)=4\). So at 11321 both
hypotheses of the conditional theorem hold, with \(s=3\), and its conclusion
holds for both curves. As at 4481, Watkins's inequality for them was already
visible from their modular degrees.

The block is found modulo \(2^{120}\). The working precision of the algebra is
\(2^{105}\), and the elementary divisors read off are at most 8. The run took
28 minutes. This is a finite computation at one level, by an internal script.
It has not been independently replayed.

Script: [watkins_defect_11321.gp](hecke-slice-profiles/replay/watkins_defect_11321.gp).
Output: [watkins_defect_11321.txt](hecke-slice-profiles/data/watkins_defect_11321.txt).

## What remains open

An argument for negative \(D\) split at 2 independent of the
Fontaine–Mazur preprint would be useful outside the known minimal
comparisons. The [local defect theorem](HECKE_WATKINS_LOCAL_DEFECT.md#remaining-questions)
also gives the relaxation \(\delta_E\le2+\ell(2\Phi_E)\) under (T).
For positive \(D\), including the result \(4\mid m_E\) when
\(N\equiv1\bmod8\), the general proof uses Allen's ordinary
families. The computed blocks above give separate finite checks.
