# The weight-one correction and the fourth Selmer pairing

Use the [signed theta series and congruence](HECKE_THETA_TATE.md).
Write \(G=g_o,\ R=R_o\) here, with subscript \(o\) retaining indices
\(3\bmod4\). Both reductions are supported on \(7\bmod12\).
A subscript on a series denotes a Fourier coefficient. In particular
\(G_7=G_{19}=-1,\ R_7=1,\ R_{19}=-1\) in \(\mathbf F_3\).

The same cubic extension enters two calculations.

* After fixing the first coefficient, the Shimura lift at seven is
  the divided weight-one congruence. Inside the space supplied by the
  theta theorem, three Hecke operators recover even the squarefree
  coefficients. There is also an inverse using two lifts.
* At 81 the mixed Cassels–Tate entry is a **sum** of the scalar entry
  and a pairing for the permutation representation on the roots of
  \(x^3-3\). The latter uses one fixed local nine-descent line.
  Either summand can detect exponent 27 when the other vanishes.
  The two [examples](#two-exponent-27-certificates) need no BSD input.

The [remaining comparison](#the-remaining-comparison) concerns the
vanishing of the sum, including cancellation. An identification of
the two Hecke modules alone does not give this comparison.

## The divided series

Write \(\omega=\chi_{-3}\) and put
\[
 e_m=\sum_{d\mid m}\omega(d),\qquad
 E(q)=\sum_{3\nmid m}e_m q^m,\qquad
 D=(B-E)/3,\qquad H^*(q)=\sum_{(m,6)=1} H_m q^m .
\]
Here \(B\) is [243.1.b.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/243/1/b/a/),
with [Artin label 2.243.3t2.b.a](https://www.lmfdb.org/ArtinRepresentation/2.243.3t2.b.a).
We give a theta construction to specify the series independently of
the labels. In particular the Eisenstein term has its factor at three
removed **before** division. In the notation of the theta theorem
\(E=(A(z)-A(3z))/6\), since the Eisenstein integers are norm-Euclidean,
with six associates and \(e_m\) ideals of norm \(m\) by prime factorization.

For \(i=0,1\) let \(\Theta_i\) count all vectors of the respective forms
\[
 x^2+9xy+81y^2,\qquad 13x^2+63xy+81y^2 .
\]
Then
\[
 B=(\Theta_0-\Theta_1)/2,\qquad
 D=-\tfrac12\sum_{3\nmid m}(\Theta_1)_m q^m .                    \tag{1}
\]
Indeed let \(\tau=(1+\sqrt{-3})/2\). For any ideal prime to three
choose the unique generator \(u+3v\sqrt{-3}\equiv1\bmod3\), allowing
halves. The six units run through the units modulo three.
The function \(\bar v=v\bmod3\) is additive on products. Sum the character
\(\zeta_3^{\bar v}\) over these ideals by norm. Conjugation negates \(v\).
Up to sign the same generators are \(x+3m\tau\), \(3\nmid x\).
The three classes are \(m\equiv0,x,-x\bmod3\), with the latter
two conjugate, since after normalization \(v\equiv m/(2x)\).
The first two lattices have the displayed norms. On indices divisible
by three both lattices restrict to \(3\mathbf Z+9\tau\mathbf Z\).
Thus the character sum is \(B\) as in (1), and the trivial sum counts
the first class once and the second twice. This proves integrality and (1).

Both binary discriminants are \(-243\), with primitive forms and even
Gram matrices of level 243. The [even theta theorem](sources/gangl-modular-forms-lecture7.pdf)
gives weight one and character \(\omega\). The label can also be checked
from the displayed LMFDB expansion through 54. Multiply the difference
by \(A\) and apply [Sturm's theorem](sources/sturm-congruence-1987-theorem-preview.pdf)
at all primes in weight two, level 243, index 324, then cancel \(A\).
The [checker](hecke-slice-profiles/replay/theta_artin.gp) compares
with the normalized newform through 100. The proofs below use (1).

At a split prime the two summands of \(B_p\) give 2 if \(3\mid v\)
and \(-1\) otherwise. This is the cubic test of
[Pollack, Theorem 2.27, p. 69](https://www.pollack-math.net/NABDofficial.pdf#page=82),
with \(4p=(2u)^2+27(2v)^2\) and \(3\mid2v\) equivalent to a
representation with 243 in place of 27. Uniqueness up to signs
follows by the same generator choice. At an inert prime both traces
vanish. Therefore
\[
 D_p=\delta_p\pmod3,\qquad p>3 .
\]
The two local generating series at \(p\ne3\) have reciprocals
\(1-B_p Z+\omega(p)Z^2\) and \(1-e_p Z+\omega(p)Z^2\),
respectively. This follows by summing powers of the prime ideals,
including the single norm \(p^2\) ideal in the inert case.
In particular \(B_{4m}=B_m,\ E_{4m}=E_m\), with zero coefficients
at indices of odd 2-adic valuation. Hence \(D^*=D-D(q^4)\).

## The lift and its inverse

**Theorem (The divided Shimura lift).**
Reduce the coefficient map
of weight \(75/2\), level 1728, trivial theta character modulo three.
For every squarefree \(t\equiv7\bmod12\),
\[
 \operatorname{Sh}_t G=G_t E^*,\qquad
 \operatorname{Sh}_t R=R_t E^*+G_t D^* .                        \tag{2}
\]
In particular \(\operatorname{Sh}_7 R=E^*-D^*\).
The choice \(H=-R-G\) gives \(\operatorname{Sh}_7 H=D^*\) and
\(\operatorname{Sh}_7(-G)=E^*\). These maps identify the two
Hecke extensions away from six, as reduced Fourier series.
Inside
\[
 \mathcal V=\{(g\,f(X))_o:\ f\in\mathbf F_3[X],\ \deg f\le18\},
 \qquad X=1-\theta(3z)^4 ,
\]
the entry \(R_7=1\) and the defect equations at \(5,7,11\) specify
\(R\) uniquely. The pair of lifts at 7 and 19 is injective on
\(\mathcal V\) even without imposing Hecke equations.

*Proof.* First check cuspidality. For the matrices of the two ternary
norms, the changes \(Q_1(Cv)=Q_2(v)\) hold for
\[
 C=\tfrac12\begin{pmatrix}-1&-4&-2\\0&0&-2\\-1&0&0\end{pmatrix},
 \qquad
 C=\tfrac13\begin{pmatrix}-3&3&0\\-1&-2&-1\\0&0&-3\end{pmatrix}.
\]
Both have determinant of absolute value one. Thus modulo any denominator
\(c\) the forms are equivalent by the Chinese remainder theorem.
At \(a/c+iy\), multiply each theta by \(y^{3/2}\) and let \(y\)
decrease to zero. On each residue class the Gaussian Riemann sum tends
to the same integral divided by \(c^3\), times its phase. The integrals
agree by determinant and the sums of phases agree by equivalence.
This cancels the constant at every finite cusp, and infinity is immediate.
Multiplication by the weight-36 forms constructed by homogenizing with
\(A^2\) in [the theta proof](HECKE_THETA_TATE.md#seven-derivatives-and-the-correction-polynomial)
and the residue projections there preserve cuspidality. This includes
\(g A^{36}\) for \(G\). The translations by eighths give level 1728.

Use [Purkait, Theorem 5 and Proposition 3.4](sources/purkait-hecke-1208.4326v1.pdf#page=4).
For \(k=75,\lambda=37\), the lift has weight 74. Its reduced coefficient is
\[
 (\operatorname{Sh}_t F)_m=
 \sum_{d\mid m,\ (d,6)=1}\left(\frac{-t}{d}\right) F_{t(m/d)^2}.
\]
Indeed \(d^{36}=1\bmod3\) on the indicated divisors. The character
is imprimitive at 2 and 3. The other factor also forces \((m/d,6)=1\)
by support. The formula commutes with the good Hecke operators even
when \(p\mid t\), and the integral-weight last multiplier reduces to
\(p^{73}\equiv\omega(p)\).

For the weight-one pair the local series and multiplicativity give
\(T_p E^*=e_p E^*\) and
\(T_p D^*=e_p D^*+D_p E^*\) modulo three. On the half-integral
side use [the defect equation](HECKE_THETA_TATE.md#the-trace-defect-at-81)
and \(a_p\equiv e_p\). The right sides of (2) now satisfy the same
two coefficient recursions as the lifts, with the same initial values.
Induct on \(m\), using a prime divisor of \(m\) at each step.
This proves (2), including prime powers. Independence follows from
the coefficients at 1 and 7. The equality compares reductions of
different weights. It makes no assertion of a characteristic-zero
weight-one Shimura lift.

Here are two finite inverses. Put \(F_j=(gX^j)_o\) for \(0\le j\le18\).
For the first matrix take columns \(F_j\) and rows, in order,

* coefficient 7,
* coefficients \(7,19,\ldots,115\) in steps of 12, then 139, of
  \((T_{25}-e_5)F_j\),
* coefficients \(7,19,31,43,55\) of \((T_{49}-e_7)F_j\),
* coefficients \(7,19\) of \((T_{121}-e_{11})F_j\).

The right side starts with 1 and has entries \(G_n D_p\) thereafter.
For the second matrix use coefficients \(1,5,7,11,13,17,19,23,25,29\)
of \(\operatorname{Sh}_7 F_j\), then the first nine of these indices
for \(\operatorname{Sh}_{19}F_j\). The right sides are respectively
\(E^*-D^*\) and \(-E^*-D^*\). Both determinants are 2 modulo three
by exact computation. Each inverse returns
\[
 f=-1+X^5+X^6-X^7+X^8-X^{10}-X^{18}.
\]
The first solve uses just the space, the normalization and the weight-one defects.
Existence in this space follows from the theta theorem. This determines
every coefficient by multiplication, including at a fresh squarefree
index. The bound 18 is substantive. For example, among arbitrary
series with the same defect and seventh lift we can add the projection
of \(G\) onto \(19\bmod24\), since \(p^2\equiv1\bmod24\) for \(p>3\).
This even gives a modular ambiguity at the projected level. \(\square\)

## Splitting the fourth pairing

Now take squarefree \(n>0,\ n\equiv7\bmod12\),
\(K=\mathbf Q(\sqrt{-n}),\ \chi=\chi_{-n}\), and
\(\mathcal E=E_{-n}:y^2=x^3-16n^3\). Use
[the Tate comparison](HECKE_TATE_FOURTEEN_TWISTS.md) throughout.
Write \(\nu\) for the cyclotomic character, \(\alpha=\nu^{14}\bmod81\)
and \(P_m=\mathbf Z/m(\chi\alpha)\) for \(m\mid81\).
This is its strict \(P_{m,14}\) since \(\omega=\nu^{27}\bmod81\).
Use \(I=P_3,\ J=I^\vee=\mathbf F_3(\chi\omega)\) and denote
their Selmer groups by \(X_0,Y_0\). The conditions are unramified
off three and respectively zero and full at three. Identify \(J\)
with the second axis of \(\mathcal E[3]\) by the Weil pairing, using
the same dual identification in every pairing below.

Assume
\[
 \dim\mathrm{Cl}(K)[3]=1,\qquad 27\mid c(-n).
\]
Thus \(S_3=X_0\oplus Y_0\) is a plane, with \(S_m=\mathrm{Sel}_m(\mathcal E/\mathbf Q)\),
and \(D_{27}=S_3\) for \(D_m=\operatorname{im}(S_m\to S_3)\).
Choose generators \(x,y\) of the axes. Put
\(b=v_3(L(-13,\chi_{3n}))\ge3\).

Let \(r=\sqrt[3]{3}\) be real. Label the roots by \(r\zeta_3^i\)
and write \(\kappa_\sigma\) for the exponent in \(\sigma r/r\),
choosing the orientation as below. Define
\[
 N=\mathbf F_3[\{r,r\zeta_3,r\zeta_3^2\}]\otimes\chi .
\]
In coordinates \((a,h,z)\) send the root basis vector indexed by \(i\)
to \((1,-i,i^2)\). These three columns are independent. The action is
\[
 \sigma(a,h,z)=\chi(\sigma)
 \big(a,\ \omega h-\kappa a,\ z+\kappa\omega h+\kappa^2a\big),      \tag{3}
\]
where the characters and cocycle are evaluated at \(\sigma\).
Write \(U=N/I_z\) for the quotient by the last coordinate,
\(L=\ker(N\xrightarrow{a} I)\). Thus \(L\) extends \(J\) by \(I_z\),
and \(U\) extends \(I\) by \(J\).

Use unramified conditions off three throughout. At three give \(U\)
the image of \(H^1(J)\) and give \(L,N\) the following line and its
image. Use the compatible CM basis \(T_m,Q_m\) of the Tate comparison.
The submodule \(\langle3T_9,Q_9\rangle\) of \(\mathcal E[9]\)
modulo \(3Q_9\) maps to \(L\) by
\[
 3zT_9+hQ_9\longmapsto (0,\bar h,z).
\]
Take the local nine-Kummer image in this submodule, then project.
This prescription costs just one local calculation for all \(n\).
Indeed \(-n\) has squareclass \(-1\) at three. On the twist by
\(-1\) take the nine-Kummer class of
\((2,\sqrt{-8})\) with root \(1\bmod9\), then transport by square
scaling. Its reduction generates the local line by
[the local tangent calculation](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three).
Equivalently take a ninth part of that point over the algebraic
closure and the cocycle of differences. The resulting line is
independent of the choice of part and of the sign of scaling.

**Theorem (A scalar and a cubic pairing).**
There exist lifts
\(Z\in\mathrm{Sel}(P_{27})\) and \(u\in\mathrm{Sel}(U)\) of \(x\).
On \(S_3\) the pairing obtained by lifting the first entry to 27 and
testing against the second has right kernel \(D_{81}\). Its mixed
entry, with the indicated identifications, is
\[
 \boxed{\quad q_{81}(x,y)=
 \underbrace{\mathrm{CTP}_{I\to P_{81}\to P_{27}}(Z,y)}_{\lambda}
 +\underbrace{\mathrm{CTP}_{I_z\to N\to U}(u,y)}_{\gamma}.\quad}   \tag{4}
\]
Each summand is independent of the lifts. Moreover
\[
 \lambda=0\iff b\ge4,\qquad
 \gamma=0\iff x\in a\,\mathrm{Sel}(N).
                                                                    \tag{5}
\]
Consequently
\[
 \operatorname{rank}\mathcal E(\mathbf Q)=0,\quad
 \Sha(\mathcal E/\mathbf Q)[3^\infty]\simeq C_{27}^2
 \quad\Longleftrightarrow\quad \lambda+\gamma\ne0.                 \tag{6}
\]

*Proof.* First identify the cocycle, including its ramification.
In [the CM matrix (5)](HECKE_TATE_FOURTEEN_TWISTS.md#why-the-scalar-tests-the-whole-plane),
\[
 \rho(\sigma)=\chi
 \begin{pmatrix}u_\sigma&3v_\sigma\omega\\-9v_\sigma&u_\sigma\omega\end{pmatrix},
 \qquad u_\sigma^2+27v_\sigma^2=\nu/\omega\equiv\alpha^2\bmod81.
\]
Multiplication shows that \(\bar v\) is a cocycle for
\(\mathbf F_3(\omega)\). Before twisting it is unramified off three
by good reduction and it vanishes on complex conjugation. It is
nonzero on split Frobenius at seven. Kummer theory identifies its
class with a power of 3 in \(\mathbf Q^\times/\mathbf Q^{\times3}\),
since every other valuation is divisible by three. A coboundary
vanishing on conjugation is zero. Choosing the primitive cube root
accordingly gives \(\bar v=\kappa\) as cocycles. Reversing the
orientation changes the middle coordinate by a sign. Since
\(u_\sigma+\alpha\equiv2\bmod3\), we have
\(u_\sigma=\alpha+27\kappa^2\bmod81\).
This also identifies the root permutation trace minus one with \(B_p\)
away from six by (1).

Put \(M=\langle T_{27},9Q_{27}\rangle\) and
\(\widehat M=\langle T_{81},9Q_{81}\rangle\). Multiplication by
three maps the latter onto \(M\) with kernel \(\mathcal E[3]\).
Quotient \(\widehat M\) by \(27Q_{81}\) to get \(W\) with kernel
\(I\) over \(M\). On \(W=\mathbf Z/81\oplus\mathbf F_3\), the action is
\[
 (A,h)\longmapsto\chi\big(
 \alpha A+27(\kappa^2\bar A+\kappa\omega h),\
 \omega h-\kappa\bar A\big).                                      \tag{7}
\]
Thus \(M=P_{27}\times_I U\), with entries \((A\bmod27,h)\).
Equation (7) uses the **permutation** module. The characteristic-zero
two-dimensional trace by itself would discard one of its three layers.

Give \(M\) the local image of \(H^1(J)\) at three and
\(\widehat M\) the image of the local nine-Kummer group, via
\(\mathcal E[9]\subset\widehat M\). Give \(W\) the latter's image.
Here and below local cohomology in this paragraph is at three.
To check these conditions, both residual characters are nontrivial
locally, so modules filtered by them have no invariants and all
submodule inclusions used here inject on \(H^1\). Reduction of the
nine-Kummer group lands in \(J\) and surjects onto \(H^1(J)\).
Thus it lies in the cohomology of \(\langle3T_9,Q_9\rangle\).
Its kernel under reduction is the image of the three-Kummer group
by Kummer exactness, hence comes from \(3Q_9\). The quotient map to
\(L\) is equivariant by the same matrix. Its image is therefore a
line mapping isomorphically to \(H^1(J)\), exactly the stated local
condition. It follows that
\(\mathcal E[3]\to\widehat M\to M\) has the Kummer condition on
its kernel, and \(I\to W\to M\) and \(I_z\to N\to U\) have strict
kernel and the prescribed quotient conditions. All maps to the
elliptic Kummer sequences respect conditions. Away from three
the inertia sign kills local cohomology at primes dividing \(n\)
by local duality and Euler characteristic as in the Tate comparison.
Elsewhere use Frobenius coinvariants for surjectivity of unramified
conditions and restriction to inertia for inverse images.
Real cohomology vanishes.

Now \(S_{27}\to S_9\) is onto. Indeed \(D_{27}=S_3\) gives the
required reductions at three and differences in the kernel of
\(S_9\to S_3\) come from \(S_3\), which itself lifts to nine.
Choose the strict nine-lift of \(x\) on \(P_9\) from
[the exponent-nine proof](HECKE_TATE_FOURTEEN_TWISTS.md#why-the-scalar-tests-the-whole-plane).
Lift its elliptic image to \(S_{27}\). This class comes from
\(\mathrm{Sel}(M)\), since its image in
\(\mathcal E[9]/P_9=\mathcal E[27]/M\) is zero.
Locally at three its reduction at nine is zero, so it comes from
the three-Kummer group. At unramified places the inclusion on
inertia cohomology is injective. Its two projections give \(Z,u\).

The elliptic pairing on \(S_{27}\times S_3\) descends to an
alternating pairing on the plane. On choosing both lifts it is
\(9\langle\widetilde x,\widetilde y\rangle_{\rm CT}\) on their
images in \(\Sha[27]\). Changing a lift adds a class killed by nine.
Its right kernel is \(D_{81}\) by
[Morgan–Smith, Theorem 1.3 and Example 1.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5).
By naturality through \(\widehat M\), then \(W\), the mixed entry
equals the pairing of \(I\to W\to M\) on the chosen lift and \(y\).
Indeed the dual of the kernel projection onto \(I\) embeds \(I^\vee\)
as the second axis.

For clarity, over \(M\) take the simultaneous pullback of \(P_{81}\)
and \(N\). Its elements are \((A,h,z)\) where the \(N\)-element is
\((\bar A,h,z)\). The map to \(W\) is
\[
                   (A,h,z)\longmapsto(A+27z,h).
\]
It is equivariant by (3) and (7), adding the two copies of \(I\)
on the kernel. At three use the line from \(L\) with \(A=0\),
mapping onto the prescribed line in \(M\) and in \(W\). The kernel
condition is zero on both copies. Elsewhere the same unramified
checks apply. Naturality to each projection and to the sum proves
(4), equivalently [Morgan–Smith, Proposition 4.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=21).

The strict group at 27 is cyclic generated by \(Z\), since reduction
has kernel of order at most three at each step and \(9Z\) is the
inclusion of \(x\). The first summand kills \(3Z\) and the
[scalar reduction lemma](HECKE_TATE_FOURTEEN_TWISTS.md#scalar-characters-and-their-selmer-groups)
gives its right kernel \(27A_{14}[81]\) in \(Y_0=A_{14}[3]\)
with \(A_{14}\) cyclic of order \(3^b\). This proves the first test.
Two \(U\)-lifts differ by a class from \(Y_0\), by exactness and
the local conditions. Every such class lifts to \(L\) by taking
a global nine-Selmer lift in \(S_9\), restricting the
module to the inverse image of \(J\) and projecting as above.
Here \(D_9=S_3\) is essential. Thus the cubic term is independent
of \(u\), and the left kernel theorem, since \(y\) spans the test
space, gives the second test.

Finally an alternating form on a plane has zero radical exactly
when its mixed entry is nonzero. Then \(D_{81}=0\) rules out
rational points of infinite order and any element of order 81
in the three-primary group by Kummer. Full \(D_{27}\) forces
two cyclic factors of order 27. Conversely rank zero with that
group gives \(D_{81}=0\). This proves (6). \(\square\)

## Two exponent-27 certificates

**Corollary (Opposite nonzero summands).**
Both twists in the table
have rank zero and \(\Sha[3^\infty]\simeq C_{27}^2\).

| \(n\) | \(\mathrm{Cl}(K)\) | \(c(-n)\) | \(L(-13,\chi_{3n})\bmod81\) | \(R_n\) | \(\lambda\) | \(\gamma\) |
|---:|---|---:|---:|---:|---|---|
| 141079 | \(C_{219}\) | −27 | 54 | 0 | nonzero | zero |
| 162439 | \(C_{291}\) | 27 | 0 | 1 | zero | nonzero |

*Proof.* The first four columns are exact checks below. The fifth
follows by the signed congruence since \(n^7\equiv1\bmod3\).
Apply (5) for the scalar. To decide the cubic term put
\(F=\mathbf Q(r)\). By [Shapiro and transfer, Milne II.1.11 and the definition before II.1.30](sources/milne-cft403.pdf),
\(H^1(\mathbf Q,N)=H^1(F,I)\), with \(a\) inducing corestriction.
Indeed \(N\) is induced from the root stabilizer, and the sum of
the coordinates on cosets is the transfer on cocycles.
Away from three the root field is unramified, so the usual
decomposition into local cosets respects unramified conditions.
At three it suffices for a positive lift to be locally zero.
For an obstruction we will even allow arbitrary ramification there.

For \(n=141079\), put \(s^2=3n\), \(F'=F(s)\). Since
\(I=\mu_3\otimes\chi_{3n}\), take the minus part for \(s\mapsto-s\)
of the cube class of
\[
 \beta=-21316+\tfrac{763485}2 r+\tfrac{323265}2 r^2
       +s(-920-\tfrac{57}2 r-\tfrac{355}2 r^2).
\]
Here minus projection means applying \((1-\sigma)/2\) to Kummer
classes. Restriction over a quadratic extension identifies the
twisted group with this eigenspace by restriction and corestriction.
The three nonzero ideal valuations are all 3. At the unique place
over three, of ramification index 6, \(\beta\) is a unit and, with
\(u=s/r\), satisfies
\[
 \beta\equiv(2+u+2u^2+u^3)^3\bmod\mathfrak p^{10}.
\]
It is locally a cube. In general with \(v(3)=e\), any element of
\(1+\mathfrak p^k\) for \(k>3e/2\) is a cube by taking log, dividing
by three and exponentiating. Both series are inverse and valuation
preserving on depth \(>e/2\) by their power series. Away from three
the divisibility of valuations gives unramified Kummer classes,
detected after quadratic restriction.

Corestriction, restricted to \(\mathbf Q(s)\), takes this minus
class to the minus projection of the norm from \(F'\). This follows
by the single double coset for the disjoint cubic and quadratic fields
and the Kummer norm formula, obtained by multiplying the conjugate
cube roots. The norm is 7 modulo the prime \(13,\ s=3\), a noncube
in \(\mathbf F_{13}\). Its rational norm is a signed cube by the
ideal valuations, so the class is already minus. Thus the image
generates \(X_0\) and \(\gamma=0\).

For \(n=162439\), work instead over \(F K\) and write
\(w=(1+\sqrt{-n})/2\). The ideal \(\mathfrak j=(55,45+w)\) of
\(K\) generates the class group modulo cubes. In \(F K\) set
\[
 \beta=\frac{2(-1004359448815-1108098513525r+902074679925r^2)
       +w(-18972490091+12131960967r+2090020869r^2)}
             {13614253832152}.
\]
The only nonzero valuations of \(\mathfrak j\mathcal O_{FK}/(\beta)\)
are 3 and 3. At the unique prime over three, of ramification index
3, \(\beta\) is a unit congruent to \((2+2r+2w)^3\bmod\mathfrak p^5\).
It is again locally a cube.

If \(x\) lifted to \(N\), restriction of the corresponding \(F\)-class
to \(F K\) would give a cubic character unramified away from three.
Its value on the extended ideal must equal \(x|_K(\mathfrak j)\).
Indeed after restriction to \(K\) the sum of the three coordinates is corestriction
from \(F K\). For each unramified prime in \(\mathfrak j\), each cycle
of Frobenius on the cosets contributes its power by the cycle length,
the Frobenius of the corresponding prime upstairs. This gives
extension of ideals. But the character kills the ideal cube, and
kills \((\beta)\) by [global reciprocity, Milne VII.8.1(a)](sources/milne-cft403.pdf#page=221)
since \(\beta\) is a cube at three. This contradicts the nonzero
value of the everywhere unramified character \(x|_K\) on
\(\mathfrak j\). Hence \(\gamma\ne0\). Apply (6) in both cases.
\(\square\)

## The remaining comparison

Under the plane and divisibility hypotheses put
\(s_n=n^7L(-13,\chi_{3n})/27\bmod3\). The precise open step is
\[
              \lambda+\gamma=0
       \quad\stackrel{?}{\Longleftrightarrow}\quad s_n+R_n=0.     \tag{8}
\]
On \(b\ge4\) this asks exactly whether \(R_n=0\) detects the
existence of a lift through \(N\) with the stated local line.
For \(b=3\) one can normalize by \(\lambda\ne0\). One needs to
compare \(\gamma/\lambda=-1\) with \(R_n/s_n=-1\).
The arithmetic criterion (6) needs no central-value theorem.
Its replacement by \(v_3(c(-n))=3\) would follow from (8).
Neither the prime identity nor inversion in \(\mathcal V\)
compares these two ratios.

There is genuine cancellation at 31 and 1399. The
[certified rank-two examples](HECKE_TATE_FOURTEEN_TWISTS.md#the-break-at-81)
have \(b=3\) and full image at 81, forcing
\(\gamma=-\lambda\ne0\). Their coefficients vanish as well.
These controls and the two examples above do not prove (8) in general.

## Exact replay

From the repository root with PARI/GP 2.15.4 run

~~~sh
gp -q -f -s 256M research/arithmetic/hecke-slice-profiles/replay/theta_artin.gp </dev/null
~~~

The [checker](hecke-slice-profiles/replay/theta_artin.gp) counts the
binary forms through 100 by completing squares, checks the two rational
isometries and uses the ternary half-counts from `qfrep` through 162439.
The two matrices need indices at most 11875. The class groups of the
two imaginary quadratic fields are certified with `bnfcertify`.
For \(d=3n\), summing \(420d^{14} B_{14}(a/d)\chi_d(a)\) modulo
729 leaves two extra factors of three for the division by
\(-14\cdot420d=-9\cdot1960n\).
The sextic tests use only the displayed witnesses, exact ideal
factorizations, residue arithmetic and local valuations. In particular
they require no assumption on a sextic class group. All checks passed
internally. The uniform conclusions also require the arguments above.
No independent replay, external review or priority claim is implied.
