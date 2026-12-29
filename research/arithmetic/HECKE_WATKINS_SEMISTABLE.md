# Watkins's conjecture at squarefree conductor

**Theorem (Semistable Watkins divisibility).**

With the preprint inputs specified below, for every semistable elliptic
curve \(E/\mathbb Q\) of conductor \(N\),
\[
                         2^{\operatorname{rank} E(\mathbb Q)}\mid m_E .
\]
Here \(m_E\) is the least degree of a nonconstant rational modular
parametrisation from \(X_0(N)\). For \(E(\mathbb Q)[2]=0\) we obtain
\[
 v_2(m_E)\ \ge\ \dim_{\mathbb F_2}\operatorname{Sel}_2(E)
                    +\omega(N)-1-\nu,                                      \tag{1}
\]
where \(\nu=1\) if reduction at 2 is nonsplit multiplicative **and**
\(v_2(\Delta_{\min})\) is even, and \(\nu=0\) otherwise. In the exceptional
case there is at least one odd bad prime. With rational two-torsion we obtain the Selmer bound after
subtracting the dimension of that torsion, by the separate
[argument below](#rational-two-torsion).

This is an internal proof. For the irreducible branch we use the results of
[OpenAI, *Fontaine–Mazur modularity at the prime 2*, October 2026](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf)
(FM) specified here and in the
[odd-conductor theorem](HECKE_WATKINS_RAMIFIED_TWO.md#statement).
These FM results are inputs. There is no independent verification
of this argument or of the imported proofs here.

[Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf)
gives the bound with \(\nu=0\) for \(2\parallel N\), trivial rational
two-torsion and all multiplicative valuations odd. His Lemma 2.2 uses a
ramified residual image of order two. Our change at 2 is to require the
unramified quotient to be a **sign** from the outset. This suffices for
a lower bound on the full congruence exponent. It makes the local
pseudorepresentation constant on the reduced special fibre. It also
allows a third Kummer coordinate. At scalar residue the resulting six
columns cost four in Wiles defect. Dividing five rows of the cotangent
matrix by two recovers the loss because only three diagonal conditions
survive on the chosen Selmer directions.

## Reduction to multiplicative two

**Lemma (Residual image and odd ramification).**

If \(N\) is squarefree and \(V=E[2]\) has no rational nonzero point,
its image is \(S_3\). If \(2\mid N\), there is an odd prime of odd
minimal discriminant valuation.

*Proof.* The action on the three nonzero points is transitive. At an
odd bad prime, Tate uniformisation gives the action on
\(-1,\sqrt{u},-\sqrt{u}\) for the Tate parameter \(u\). The unramified
quadratic twist acts trivially on two-torsion. Inertia has order at
most two, with equality just for odd valuation. At other odd primes
inertia is trivial. Thus a cyclic cubic image could ramify only at 2.
In a cyclic cubic extension ramification there would be tame and total.
Frobenius would conjugate a generator to its square, impossible in an
abelian group. An everywhere finite-unramified cubic field over
\(\mathbb Q\) contradicts Minkowski's bound.

If reduction at 2 is multiplicative, its decomposition group also has
order at most two on \(V\). If no odd inertia is nontrivial, the
quadratic subfield of the \(S_3\)-extension is one of
\(\mathbb Q(\sqrt{-1}),\mathbb Q(\sqrt{2}),\mathbb Q(\sqrt{-2})\).
The cyclic cubic extension above it is unramified at every finite
place since inertia intersects \(A_3\) trivially, and at infinity
by odd degree. Each quadratic field has class number one by Minkowski
(the ideal class bound is less than two). Class field theory excludes
this extension. \(\square\)

For nonzero rational two-torsion use the [squarefree Selmer
bound](#rational-two-torsion) and Kummer theory. Compare
[Tang v1, Lemma 1.2 and Proposition 4.6](https://hexagonmath.org/pdf/2611.00285v1#page=20),
which give the rank statement for every parametrization. The
argument here also treats the last Selmer dimension in rank zero.

Otherwise the lemma applies. For odd \(N\) apply the odd-conductor
theorem. In all cases a map to \(E\), after translation, factors
through the optimal newform quotient followed by an isogeny, by
multiplicity one at exact level. Its degree is a multiple of the
optimal degree. We can work at the elliptic eigencharacter attached
to \(E\) itself, using its lattice \(T_2 E\). The Kummer injection
bounds the rank by the Selmer dimension. The lemma gives
\(\omega(N)-1\ge\nu\) at even conductor. It remains to prove (1)
when \(2\parallel N\) and the image is \(S_3\).

## The even-conductor bound

Write \(s=\dim_{\mathbb F_2}\operatorname{Sel}_2(E)\),
\(n_p=v_p(\Delta_{\min})\) and partition the **odd** bad primes
into \(P\) with \(n_p\) odd and \(A=Q\cup R\) with \(n_p\) even.
At \(Q\) residual Frobenius is a transvection and at \(R\) it is the
identity. Write \(k,t,r\) for the sizes of \(P,Q,R\), respectively.
Put \(j=\#\{q\in Q:a_q(E)=-1\}\) and \(m_p=v_2(n_p)\) for \(p\in A\).
At \(p\in R\) let \(a(p)\) be the largest \(a\) for which inertia
is trivial and Frobenius acts by \(a_p(E)I\) on \(E[2^a]\).
The Tate inertia matrix gives \(1\le a(p)\le m_p\).

**Theorem (Multiplicative two with arbitrary odd valuations).**

For \(2\parallel N\) squarefree and image \(S_3\), using FM,
\[
 v_2(m_E)-s\ \ge\
 k+t-j-\nu+\sum_{q\in Q}m_q+
                   \sum_{p\in R}(m_p+a(p)-1).                            \tag{2}
\]
Since \(\sum_Q m_q\ge t\ge j\), each summand at \(R\) is at least
one and \(k+t+r=\omega(N)-1\), this proves (1).

We use an augmented finite flat order \(C\) in which the prime 2 is
required new and all odd primes retain their marks and old translates
where possible. We only need a surjection from the full local Hecke
order to \(C\). In \(C\) we can change each odd condition separately.
Write \(B\) for the quotient imposing newness at all of \(A\), without
fixing any signs. For an order \(D\) with augmentation \(\lambda\)
write \(\Phi_D=\ker\lambda/(\ker\lambda)^2\),
\(\eta_D=\lambda(\operatorname{Ann}_D\ker\lambda)\) and
\(\ell\Psi_D=v_2(\eta_D)\), with lengths over \(\mathbb Z_2\).

## The signed dyadic condition

Let \(\chi\) be cyclotomic. Mark an unramified character \(\psi\)
with \(\alpha=\psi(F)\), \(\alpha^2=1\), for arithmetic Frobenius
\(F\). Put \(X(g)=\psi(g)^{-1}\rho(g)-I\). Take
\(g_1,g_2,g_3\in G_{\mathbb Q_2}\) dual modulo two to the Kummer
characters of \(-1,5,2\), respectively. Choose compatible roots
to define the three integral Kummer cocycles in \(\mathbb Z_2(1)\).
Their evaluation matrix is invertible over \(\mathbb Z_2\). Use
linear combinations \(f_i\) giving the identity matrix of evaluations.

These evaluations determine any continuous cocycle with coefficients
in a finite 2-primary module with scalar action \(\chi\). Indeed the
assertion for a binary coefficient is Kummer theory, and a filtration
with binary factors proves injectivity in general. The \(f_i\) give
surjectivity by scalar multiplication. Pass to inverse limits for
complete coefficients. In particular
\(\chi(g)-1=\sum f_i(g)(\chi(g_i)-1)\), by the cocycle identity.

**Proposition (The framed sign chart).**

For \(X_i=X(g_i)\) use the three traces \(\chi(g_i)-1\) and all
two-row minors of
\[
                              [X_1\ X_2\ X_3].                           \tag{3}
\]
Complete at the given residual matrices and \(\alpha=1\), with the
independent equation \(\alpha^2=1\). This defines a framed local
condition of fixed determinant \(\chi\), flat Cohen–Macaulay of
relative dimension four. At nonscalar residue there are four smooth
coordinates besides the sign. At scalar residue every trace-zero
binary matrix character and every infinitesimal sign are allowed.

*Proof.* Define \(X(g)=\sum f_i(g)X_i\). The minors say
\(\operatorname{adj}(X_i) X_j=0\), hence
\(X_i X_j=(\chi(g_i)-1)X_j\). Therefore
\[
 X(gh)=X(g)+\chi(g)X(h)=X(g)+X(h)+X(g)X(h).
\]
The trace and determinant give \(\det(I+X(g))=\chi(g)\).
This construction is stable under conjugation and recovered from
the representation and mark. It contains every marked triangular
lift with diagonal \((\chi\psi,\psi)\), since after untwisting the
upper entry is a cocycle. In particular it contains the Tate lift,
with the splitting sign at 2.

In a basis starting with the toric point the residual matrices are
\(c(g_i)E_{12}\) for the Kummer character \(c\) of the Tate parameter.
If \(c\ne0\) a unit second-column entry determines the common image
line by its slope. In the basis obtained by a lower unitriangular
shear all lower rows vanish, the first diagonal entries are prescribed
and the three upper entries are free. This works over Artin rings.
If \(c=0\), modulo two all traces vanish. The generic two-by-six cone
has relative dimension seven and is Cohen–Macaulay by the calculation
below. The three trace equations cut its special fibre to dimension
four. Away from the origin choose the common image line in
\(\mathbb P^1\), then each trace-zero matrix with image there is
one free multiple of a map from the quotient to the line. This
homogeneous dimension count holds at the vertex. Thus two and the
three traces form a regular sequence, and adjoining the monic sign
preserves flatness and dimension. There is no linear minor condition
at the vertex. \(\square\)

If \(n_2\) is odd, \(c\) is ramified. For even \(n_2\) the unit
square class can be ramified, unramified nonzero, or trivial.
All three cases are covered by (3). Over characteristic zero a
nonzero trace supplies a pivot and the representation is an
unramified sign twist of an extension of \(1\) by \(\chi\).
At scalar residue the elliptic entry ideal in (3) is exactly \((2)\).
Indeed all entries are even and \(\chi(g_1)=-1\bmod4\) by its action
on \(i\).

For example, consider the even, nonsplit, scalar case with just
one odd bad prime. The equation
\[
                      y^2+xy+y=x^3+x-2
\]
has \(c_4=-71\) and \(\Delta=-4\cdot431\), hence is minimal and
multiplicative at both bad primes. At 2 the tangent cone at
\((1,0)\) is \(Y^2+XY+X^2\), irreducible over \(\mathbb F_2\).
The two-division cubic \(4x^3+x^2+6x-7\) has no root modulo three,
so the residual image is \(S_3\) by the lemma. Its sign character
is the square class of \(\Delta\), trivial at 2 since
\(-431\equiv1\bmod8\). The local image has order at most two,
so it is trivial. Here \(k=\nu=1\) and \(t=r=0\), precisely the
case where (2) has no spare power of two.

## The comparison with the full Hecke order

**Proposition (A parameter quotient retaining the odd marks).**

Let \(C\) represent strict global deformations with cyclotomic
determinant, unramified outside \(S=\{2,\infty\}\cup P\cup A\),
with (3), the odd real condition, transvection inertia of trace two
at \(P\), and the full marked factors \(L_p\) at \(A\) described
below. With FM, \(C\) is a finite flat parameter quotient of the
product of those factors with the dyadic chart and auxiliary smooth
variables. There is an augmentation-preserving surjection
\(\mathcal T_N\twoheadrightarrow C\) from the full local Hecke order.
The same parameters work after any subset of odd new conditions.

*Proof.* Use the [full tame factors](HECKE_SCALAR_RAISES.md#the-local-factor-with-the-frobenius-root)
over \(\mathbb Z_2\). At \(p\in A\) write \(P_p=\rho(\tau_p)-I\)
for a pro-two tame generator, \(F_p\) for the Frobenius matrix,
\(U_p\) for the root and \(\delta_p=U_p^2-1\).
In the scalar case use the minors of \([P_p\ M_p]\) with
\(M_p=U_p^{-1}F_p-I\), traces \(0,p/U_p^2-1\), and
\(\delta_p P_p=0\). At a transvection use the cyclic basis
\(e,F_pe\) and
\[
 F_p=\begin{pmatrix}0&-p\\1&U_p+p/U_p\end{pmatrix},\qquad
 P_p=h_p\binom{-U_p}{1}(1\ \ U_p),\qquad h_p\delta_p=0 .
\]
The two coordinates of \(F_pe\) in the original basis are free.
These are actual local representations. Each full factor is flat
Gorenstein of relative dimension three, with flat Cohen–Macaulay
new quotient \(S_p=L_p/(\delta_p)\) of the same dimension, as proved
in the cited calculation. At \(P\) use the basis
\((P_p y,y)\) with \(y\) fixed, so \(P_p=E_{12}\) and Frobenius is
upper triangular with diagonal \(p/U_p,U_p\) and \(U_p^2=1\).
All conditions are framed quotients with the indicated marks.
Absolute irreducibility permits the strict slice.

**Equation count.** Use the
[integral variable-sign count](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison)
and its [obstruction calculation](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/balanced-signs.tex).
Here are the changes and the count. Write \(z=1\) for scalar complex
conjugation and zero otherwise. The real chart has \(2+z\) variables
and \(z\) equations (trace zero for determinant \(-1\) near the
identity, or the basis \(y,cy\) at a transvection). Take one global
frame. Let \(g\) be the kernel dimension on restricting global
\(Z^1(\operatorname{ad}^0 V)\) to all local cocycles at \(S\).
With the local marks fixed this is exactly the relative tangent.
Use \(g\) more variables and defer the \(k\) sign squares at \(P\).
The ambient relative dimension before imposing the real equation is
\[
                  l=4+3|A|+4k+2+z+g .
\]
After the real equation, in a one-dimensional small pushout of the
relation module, the prescribed lifts at 2 and **all** of \(A\) have
zero multiplication defect. No equations of these local rings are
being deferred. At \(p\in P\) the tame relator contributes
\((U_p^2-1)E_{12}\) in the binary kernel. The global invariant in
\((\operatorname{ad}^0 V)^\vee(1)\) represented by an order-three
matrix pairs to one with each such \(E_{12}\). These invariants
have dimension one, since conjugation changes a representative by
a scalar character of \(S_3\) and the centralizer is scalar.
Reciprocity therefore saves one of the \(k\ge1\) equations.

For functionals killing those squares the remaining tests are the
restriction kernel on \(H^2\) and cokernel on \(Z^1\). The marks
are already supplied locally, so matching the matrices matches the
local data with those marks. As in the cited count, Poitou–Tate
and Euler characteristics bound the sum of test dimensions by
\(g+3(|S|-1)+1\). Removing the frame costs three equations.
In total \(z+(k-1)+g+3(|S|-1)+1+3=l\). This argument uses the
bounded number of **global** relations over the already imposed
local rings, including the singular factors.

**Finiteness.** Suppose the special fibre has positive dimension.
Pass to a one-dimensional domain quotient and normalize to a power
series DVR over a finite field. The global trace must vary. Indeed
traces and marks generate the strict ring. For the trace assertion,
a first-order lift with unchanged trace is conjugate to the original
one. Choose four group elements spanning the residual matrix algebra.
Their trace pairing is perfect and determines all multiplication
constants and the coordinates of every group element. The resulting
matrix-algebra automorphism reducing to the identity is inner by a
strict change of basis. Complete Nakayama gives generation. Every
mark is a sign or satisfies a monic Frobenius quadratic, so constant
traces would force all generators constant on this curve.

Use [the characteristic-two propagation argument](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support)
through the constant-local-trace case. We detail why it applies.
Use \(V_2(E)\) as the modular seed, allowing all odd primes of \(N\).
It is regular de Rham, with the specified determinant. It is not
virtually solvable, since at a prime of \(P\) its connected algebraic
monodromy contains a nontrivial unipotent. If solvable this group
would have a unique invariant line, globally stable by normality.
The seed in FM §7.4 only needs a cuspidal lift with the required
residue. Multiplicative reduction at 2 is allowed.

Use the single field of FM §6.1 in the linked proof. With degree
\(d\) and \(u\) allowed odd places take \(d>u+2\). The residue
remains absolutely irreducible. Forget our extra roots. The
seed trace image has dimension at least \(2d-u\) after cutting
by two and prescribing the odd Frobenius traces. The corresponding
bound at each intersection in the framed scheme is \(2d-2-u\),
still greater than \(d\). Thus the curve selection and FM Theorem
5.1 apply throughout. Our characteristic-two family restricted to this field
lies in that scheme. Thus after a further solvable totally real
extension its traces occur on the support of completed forms at a
fixed tame level. We use the component argument because the given
characteristic-two family need not contain a characteristic-zero
point.

All dyadic pseudorepresentations there are constant. In fact (3)
gives trace \(\psi(1+\chi)\), zero modulo two, and determinant one
modulo two. The normalization twist is also trivial modulo two.
FM Proposition 4.2 makes the completed Hecke algebra finite over
the product of those local pseudo-bases. The restricted trace is
therefore constant. This is impossible even after finite extension.
Pass to a Galois closure of degree \(n\). For any global element
\(\sigma\), the trace of \(\sigma^n\) is monic of degree \(n\) in
the trace of \(\sigma\) at fixed determinant, so the latter must be
constant too. This proves special-fibre finiteness.

The ambient product is flat Cohen–Macaulay by taking local parameters
and completing the products of the resulting finite free modules.
Thus the counted equations together with two form a system of
parameters. This proves finite flatness and regularity of the cut.
Replacing \(L_p\) by \(S_p\) at any subset leaves the dimension
unchanged and the quotient finite, so the same proof applies.

**Characteristic zero and integral direction.** At every coefficient
point the representation is absolutely irreducible by its residue,
odd and semistable at 2 with cyclotomic exponents \(0,1\).
Indeed after untwisting it is an extension classified by
\(H^1(\mathbb Q_2,K(1))\) for a coefficient field \(K\).
All such extensions are semistable and the crystalline subspace
is exactly the unit Kummer line
([Brinon–Conrad, Lemma 8.3.9 and Examples 9.2.8–9](https://math.stanford.edu/~conrad/papers/notes#page=125)).
FM Theorem 1.1 gives a weight-two newform of trivial character,
since the weights fix the twist and the determinant fixes the
character. By [the monodromy comparison](HECKE_WATKINS_ADDITIVE.md#monodromy-in-the-retained-charts)
the local Weil–Deligne representations agree including monodromy
over the rationals. A crystalline point at 2 would have roots
\(\alpha,2\alpha\), giving the [excluded pair](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
with zero monodromy. The line killed by monodromy in the dual
has geometric eigenvalue equal to our arithmetic quotient sign.
Thus 2 occurs exactly once with eigenvalue \(\alpha\). At odd
primes nonzero tame nilpotent gives exponent one with eigenvalue
\(U_p\), and zero gives an unramified factor. At \(P\) the nilpotent
is always nonzero, excluding CM.

We need control over nilpotents before passing to an integral
quotient. Work in a geometric local Artin factor of \(C[1/2]\)
over a sufficiently large coefficient field. At any old odd prime
the root cannot be \(\pm1\), since that would give trace
\(\pm(p+1)\). Hence \(\delta_p\) is invertible there and inertia
is trivial even over this factor. At a new odd prime a nonzero
inertia entry forces the sign equation and the nilpotent is conjugate
to \(E_{12}\) by a basis with first vector \(P_py\). The sign at
2 and all new signs are constant.

Induct on powers of the maximal ideal to make the underlying
representation constant up to conjugacy. Given constancy to one
order, the next difference gives adjoint classes with coefficients
in a square-zero layer. They are unramified at odd primes by the
preceding bases. At 2 a trace pivot in (3) recovers the line over
the Artin factor, compatibly with reduction. Straighten it by a
change of basis equal to the identity at the previous order.
The differences then come from the upper \(K(1)\) via inclusion
in the adjoint. In an upper basis the derivative of
the upper entry times \(E_{12}\) is exactly the adjoint cocycle,
as is seen by multiplying by the inverse of the untwisted matrix.
The original extension has nonzero valuation
coordinate by noncrystallinity. Infinitesimal diagonal conjugation
adds any multiple of that extension class to the upper difference.
We can thus represent it by a unit class. This lies in \(H^1_f\)
by the cited Kummer calculation, and its image does too by
functoriality. [Newton–Thorne, Theorem B(1)](https://arxiv.org/pdf/1912.11265#page=2)
kills these global classes for each non-CM point, including at 2.
This proves the induction.

Consequently any remaining variation is in old roots of
\(U_p^2-a_p(f)U_p+p\). The full Hecke action on the translates
\(f(dz)\), \(d\) dividing the product of the omitted primes, realises
the tensor product of these quadratic algebras, even for repeated
roots. Indeed \(U_p\) has columns \((a_p(f),-p)^t,(1,0)^t\)
on each pair and the squarefree monomials applied to the translate
of largest index give a basis. Independence of translates also
follows by their initial Fourier terms. Thus every Hecke relation
holds on this Artin factor when good operators go to Frobenius
traces and bad operators to the marks. By flatness it holds in
\(C\). The map localizes at the given residual system and is onto
by trace generation and Chebotarev. Indeed the integral image is
closed and contains the traces at good primes, hence all traces.
For the strict ring generation argument the local variables are
recoverable from the matrices and marks, even when \(c\) is
unramified nonzero.
The Tate lift gives the stated augmentation. This proves the
proposition without any saturation theorem for raising from
even level. \(\square\)

## Changing the odd conditions

For \(J\subseteq A\) put \(C_J=C/(\delta_p:p\in J)\), \(B=C_A\).
For \(p\in A\setminus J\) one has
\[
                   \eta_{C_J}=n_p\,\eta_{C_{J\cup\{p\}}}.                 \tag{4}
\]
Indeed the proof of the [nonprincipal cut formula](HECKE_WATKINS_SPLIT_PRIMES.md#the-exact-formula)
needs precisely the common parameters just obtained and the full
tame factor at \(p\). To recall the argument, let \(I\) be generated
by the inertia entries. Multiplication by \(\delta_p\) injects the
old quotient \(L_p/I\) into \(L_p\) with cokernel \(S_p\).
On a common Artin parameter fibre the full factor is Gorenstein.
Hence the annihilator of \(I\) has the length of the old quotient
and is exactly the image of this injection. Multiplication by the
list of inertia entries from \(S_p\) to copies of \(L_p\) is
therefore split injective over the regular parameter base by a unit
maximal minor. Its cokernel remains maximal Cohen–Macaulay after
tensoring with the other factors. Cutting by the global parameters
and any \(2^b\) preserves the injection. Thus
\(\operatorname{Ann}(I)=(\delta_p)\) modulo every \(2^b\) in \(C_J\).
In the Tate lattice \(\tau_p-I\) has sole nonzero entry
\(n_p\) times a unit in a suitable basis, since the Kummer class
of a unit is unramified at odd \(p\). Hence
\(\lambda(I)=(n_p)\), so the cited congruence
ideal lemma proves (4).

An element annihilating the augmentation ideal maps to one doing
the same in any augmented quotient. By the
[full congruence comparison](HECKE_WATKINS_SCALAR_AT_TWO.md#allens-chain-with-a-defect)
([Agashe–Ribet–Stein, Theorem 2.1 and Remark 5.3](sources/agashe-ribet-stein-modular-degree-congruences.pdf),
\(4\nmid N\)) we have
\[
 v_2(m_E)\ \ge\ \ell\Psi_C
                   =\ell\Psi_B+\sum_{p\in A}m_p .                      \tag{5}
\]
The full-order equality on the left before taking the quotient is
for the optimal curve. We need no assertion about equality after
requiring newness at 2.

## Tangents after the odd cuts

Let \(b=s-j-\nu+k+t+2r\). We construct a binary tangent subspace
of \(B\) of dimension at least \(b\) for nonscalar residue at 2
and \(b+2\) for scalar residue there. In the latter case the
matrices \(dX_i\) on this subspace are upper triangular in a Tate
basis. This last assertion is essential.

At each \(q\in Q\) and at 2 impose vanishing of the pairing of the
local Kummer cocycle with the toric point \(v\) represented by
\(-1\). This is an actual quadratic character since \(v\) is fixed.
For split multiplicative reduction a point is represented by a
rational element and its half gives a cocycle in the line of \(v\).
For nonsplit reduction take a representative \(x\) in the unramified
quadratic extension with norm \(u^h\), \(u\) the Tate parameter.
Such a representative exists by the Tate quotient over the splitting
field and inversion descent. For elements fixing that field the
half cocycle still lies in the toric line. On the other coset it
is represented by
\(1/(\sigma(\sqrt{x})\sqrt{x})\), whose square is \(u^{-h}\).
The pairing is unramified with bit \(h\bmod2\). Since
\(2v_p(x)=hn_p\), the bit vanishes for odd \(n_p\). This proves
the cost at most \(j+\nu\) also at residue characteristic two.
It explains the change from Allen's norm-one calculation when
\(n_2\) is even.

Choose linear cocycle representatives for these surviving Selmer
classes. Use the [equivariant section](HECKE_WATKINS_LOCAL_DEFECT.md#from-descent-to-cotangent-length)
\(v\mapsto I+N_v\) on nonzero vectors, where
\(N_v(x)=\langle x,v\rangle v\), and send zero to zero.
The three \(N_v\) sum to \(I\), giving a linear splitting of the
plane quotient of \(\operatorname{ad}^0 V\). Add an arbitrary scalar
quadratic character \(\lambda_0\) unramified outside \(S\). Write
the lift as \((I+\xi Z)\bar\rho\) where \(\xi^2=0\).

* At \(P\) the plane class is unramified. Indeed the split case
  allows a representative of even valuation by multiplying by the
  Tate parameter. In the nonsplit case \(h\) is even and one can
  take norm one. A half then gives zero on inertia, since the prime
  is odd. After a local coboundary only a scalar inertia variation
  remains and the transvection trace stays zero modulo two. The
  tame basis gives the required chart. The real trace condition
  holds for every such cocycle by the involution relation (at a
  transvection the cocycle value commutes with it).
* At \(q\in Q\) the restricted plane cocycle has form \(\theta_q v\)
  by the pairing test. Prescribe \(\lambda_0=\theta_q\) on inertia.
  Its matrix variation there is then a multiple of \(N_v\).
  The Frobenius trace variation vanishes because the lower left
  entry is zero. These are precisely sufficient in the cyclic basis
  above. The derivative of \(U_q+q/U_q\) is zero modulo two, and
  the residual nilpotent in the formula for \(P_q\) spans the maps
  with image and kernel the fixed line. At \(R\) the two matrices
  vanish residually, so no linear minor condition remains and the
  traces follow from determinant. All \(t+r\) added signs are free
  to first order.
* The global scalar characters have basis the classes of \(-1,2\)
  and all odd bad primes. The \(t\) inertia prescriptions are
  independent, leaving \(k+r+2\) scalar dimensions. No extra
  ramification occurs at good odd primes.

At 2 write \(\bar\rho=I+cN_v\). By the imposed test, \(Z\) on
this group is \(D I+\theta N_v\), with \(D=\theta+\lambda_0\)
and \(\theta\) a quadratic character. If \(c=0\), these variations
and an independent sign variation satisfy (3). In particular all
\(dX_i\) are upper triangular with equal diagonals.

If \(c\ne0\), introduce the shear variation \(l\) and the sign
variation \(a\). With \(u_{\rm nr}\) the unramified binary
character the only requirement is
\[
                        D=a u_{\rm nr}+l c .                            \tag{6}
\]
Indeed conjugation by \(1+\xi l E_{21}\) varies both diagonals
by \(\xi l c\). After removing the shear and untwisting the sign,
the upper variation is a character and the three free upper
coordinates realise it. Explicitly the variation of the upper
entry after both operations is \(\theta+l c\) since \(c^2=c\).
Conversely the pivot recovers the shear.
Equation (6) costs at most three dimensions, the whole local
character dimension. Even when \(c=u_{\rm nr}\), the two variables
here introduce no spurious tangent. The sign is marked and once
it is given the shear is determined.

Before the dyadic variables and strict conjugacy the dimension
is at least \(s-j-\nu+k+r+2+t+r=b+2\). In the scalar case add one
mark. In the nonscalar case add two variables and subtract at
most three. Finally strict conjugation loses at most one dimension.
Indeed coboundaries from trace-zero matrices were already removed by
the splitting and choice of representatives, and the full matrix
space modulo trace-zero has dimension one. Pure marks are unchanged
by conjugation. This proves the claimed dimensions. At scalar
residue the \(dX_i\) are also unchanged under strict conjugation.

## The five dyadic rows

We compute the congruence length in \(B\). Restore the trace
coordinates, imposing their equations among the parameters. There
is one generic two-by-four matrix at each \(p\in R\) of depth
\(a(p)\), and if \(c=0\) one two-by-six matrix of depth one at 2.
Depth means valuation of the entry ideal at the augmentation.
At an odd scalar prime this follows directly from \(P_p,M_p\).
All matrices have rank one there over \(\mathbb Q_2\). Signs,
smooth variables and the global equations give a parameter cut by
the dimension calculation. The cotangent is finite because at the
elliptic point all odd primes are new and the adjoint calculation
leaves no infinitesimal old roots.

Here is the extension of the [determinantal cut lemma](HECKE_WATKINS_LOCAL_DEFECT.md#defect-of-a-determinantal-presentation)
needed for six columns. For a two-by-\(d\) rank-one cone of depth
\(a\), the defect contribution is \((d-2)a\). The cotangent
presentation uses \(d-1\) pivot rows divisible by \(2^a\).
Indeed the graded basis indexed by column multisets and number of
upper entries gives Hilbert series
\[
             \sum_{n\ge0}(n+1)\binom{n+d-1}{d-1}X^n
                       =\frac{1+(d-1)X}{(1-X)^{d+1}} .
\]
Over an unramified extension take distinct residue slopes \(b_i\)
with \(b_1=0\). For columns \((x_i,b_ix_i+y_i)^t\), the \(y_i\)
and \(\sum x_i\) are free parameters with basis \(1,x_2,\ldots,x_d\).
Indeed the quotient has all quadratic products zero by the minors
and the sum, and graded generation and the series prove freeness.
This proves the Cohen–Macaulay assertion used above.

Integral row and column changes put the point at the single entry
\(2^a\) in position \((1,1)\). The pivot differentials are
\(2^a\) times the remaining bottom coordinates, and generate all
minor differentials. For clarity, in a regular ambient ring
\(S_0=\mathbb Z_2[[x_1,\ldots,x_n]]\) translated to the section,
write \(h=\sum(d-1)\) over the cones. A length-\(h\) free resolution
of their product tensored with the Koszul complex of the \(n-h\)
parameters resolves the cut. In top Tor against the section the
map to the exterior algebra of the section variables is multiplication
of the two comparison maps. The first has image a fixed nonzero
multiple of the wedge of the unscaled pivot rows, by localization
at the generic section where those minors generate a regular
sequence. The second wedges the parameter differentials, since
the parameters vanish on the section. Thus the congruence ideal,
the image of top Tor by the Koszul calculation on the \(x_i\),
varies by the same determinant as the cotangent length, as in
the cited lemma. This argument uses only the codimension \(h\).
For the comparison cut set \(y_i=0,\ \sum x_i=2^a\) separately
and fix the other variables. Then \(x_ix_j=0\) for \(i\ne j\)
and \(x_i^2=2^a x_i\). The annihilator on the first branch is
generated by \(x_1\) and the cotangent has length \((d-1)a\).
Products add both lengths, proving the formula. In particular
\[
         \ell\Phi_B-\ell\Psi_B
                   =2\sum_{p\in R}a(p)+4\mathbf1_{c=0}.                 \tag{7}
\]

Use the square presentation by pivot and parameter differentials.
At each odd scalar prime divide its three pivot rows by
\(2^{a(p)-1}\), keeping their binary reductions zero. This removes
\(3\sum_R(a(p)-1)\) from the determinant valuation. If \(c\ne0\)
the resulting matrix has binary nullity at least \(b\), so its
determinant valuation is at least \(b\).

If \(c=0\), divide **all five** dyadic pivot rows by two as well.
To see the effect on the preceding subspace use a Tate basis, in
which the elliptic matrices have zero bottom row. The top left
entry of \(X_1\) is \(\chi(g_1)-1\), of valuation one, so this is a
pivot without row changes. If \(2w_i\) are the six top entries,
\(w_1\) a unit, and \(dY_i\) the bottom variations in column order,
the divided rows are
\[
                      w_1 dY_i-w_i dY_1,\qquad 2\le i\le6.
\]
On the constructed subspace \(dY_1=dY_3=dY_5=0\), the three
lower left entries. At most three new conditions remain. Thus
the divided matrix has binary nullity at least \(b+2-3=b-1\).
Restoring five factors gives at least \(b+4\), exactly the
allowance needed in (7). This is a determinant estimate, requiring
no claim that binary tangents lift to characteristic four.

In both cases
\[
 \ell\Phi_B\ge b+3\sum_{p\in R}(a(p)-1)+4\mathbf1_{c=0}.
\]
Already (7) gives
\[
  \ell\Psi_B-s\ \ge\ (k-\nu)+(t-j)+\sum_{p\in R}(a(p)-1)\ \ge\ 0 .
\]
Thus the rank divisibility uses only the surjection onto \(B\),
even without (4). Adding the odd factors in (5) gives
(2), since \(2+3(a-1)-2a+m=m+a-1\). This proves both the
even-conductor theorem and semistable divisibility. \(\square\)

## Rational two-torsion

**Theorem (Squarefree two-isogeny bound).**

Let \(E/\mathbb Q\) have squarefree conductor \(N\) and a rational
point of order two. Write \(n=\omega(N)\) and
\(u=\dim_{\mathbb F_2}\operatorname{Sel}_2(E)-\dim_{\mathbb F_2}E(\mathbb Q)[2]\).
Then
\[
 u\le n-1,\qquad v_2(m_E)\ge\max(n-2,u).
\]

The full proof is [Theorem 14.2 in the paper](../../unpublished/watkins/main.tex).
It adapts the isogeny descent and common translation kernel in
[Tang §§2–4](https://hexagonmath.org/pdf/2611.00285v1).
The squarefree rank result there uses positive rank to kill the
Fricke translation. Here it can be nonzero. We use only the
following implication. When the sign of the Fricke involution is
positive, integration on its reversed path kills its translation.

* At equality in descent every permissible prime generator on the
  side unramified at two must be \(1\bmod4\). This holds for every
  choice of rational kernel.
* On an optimal target, the component calculation (Cpt) forces a
  point reducing to the origin at two to be outside every bad identity
  component. The lift through the dual isogeny uses the integral
  parameter at the Tate cusp and the argument of §14.1 from
  [Calegari–Dimitrov–Tang, Theorem 1.0.1](https://arxiv.org/abs/2109.09040v4).
  The component inputs are [Katz–Mazur, §4.9, §8.11, Corollaries
  10.13.12 and 12.6.2, Proposition 13.4.4 and Theorem 13.4.7](https://math.bu.edu/people/jsweinst/AWS/Files/KatzMazurArithmeticModuli.pdf).
  Use full auxiliary level prime to the residue characteristic,
  fixing the Weil pairing. Cartier duality identifies the
  connected-subgroup generator on the ordinary fibre with the
  Igusa generator. See also [Chi–Liu–Nie, §§4–5](https://arxiv.org/abs/2610.25672v1).
* The restrictions of the prime coordinates to the positive
  Atkin–Lehner subgroup distinguish the bad component maps when the
  Fricke sign is negative. At most one bad prime can detect the
  surviving translation. If that prime is two or \(3\bmod4\), omit
  it from the quotient and the negative involution. The remaining
  torsion translation has odd order.
* On a quotient using primes \(1\bmod4\), a lift of a fixed point gives
  an endomorphism squaring to \(-d\). Over \(\mathbb Q(i)\), the Weil
  pairing gives determinant one on four-torsion after transport by
  the level isogeny. Anticommuting with the endomorphism would give
  determinant minus one. The residue field therefore contains
  \(\sqrt{-d}\), so all fixed orbits are even. This gives the last
  factor of two without a CM reciprocity computation.
* An odd isogeny identifies two-Selmer groups. An even isogeny from
  the optimal target pays for the step from \(n-2\) to \(n-1\).
  The descent upper bound applies directly to the new target.

The [finite checks](../../unpublished/watkins/verification/squarefree.py)
compare 29,338 curves below conductor 30,000 with the proposed bound.
The [484 records](../../unpublished/watkins/verification/squarefree.csv)
have \(u=n-1\) strictly above rank. The [replay instructions](../../unpublished/watkins/README.md#squarefree-conductor-with-rational-two-torsion)
distinguish the full data from this selection. The checks supply
no premise of the theorem.

## Scope and remaining questions

With no odd raises, odd \(n_2\) gives \(s+k\), as in Allen's
semistable case. With \(k=1\) and nonsplit even \(n_2\), (1)
still gives \(s\) even when there are no other odd primes.
The proof does not establish that the loss \(\nu\) is necessary.
It gives no general result for additive reduction.

At odd squarefree conductor and \(S_3\) image,
[Selmer divisibility](HECKE_WATKINS_RAMIFIED_TWO.md#statement)
has no class-rank restriction with its stated inputs. At odd
cubic discriminant the [inertia annihilator](HECKE_WATKINS_LOCAL_DEFECT.md#lifting-the-comparison-and-measuring-the-defect)
also follows in the stated comparison. Two different questions
remain in that setting.

* After subtracting \(\sum_{q\in Q}(1+m_q)\) from \(v_2(m_E)\),
  determine the remaining exponent in the image new at \(Q\)
  with the signs there fixed to those of \(E\). In particular,
  characterize equality in the lower bounds \(k+r\) for a
  complex cubic field and \(k+r+1\) for a real cubic field from
  the [split-prime theorem](HECKE_WATKINS_SPLIT_PRIMES.md#statement).
* For the separate Shimura-curve argument take discriminant
  the product of \(Q\), with one prime of \(P\) added if necessary
  to make the number of factors even. Check Jacquet–Langlands
  compatibility for the full marked image including old translates,
  local involutions and their rational action. The stronger lower
  bound on the modular curve already suffices without this comparison.

Independent review of the sign and doubling arguments and of the
present deformation calculation is separate from both questions.
In particular check the mixed-characteristic relation count, the
application of FM to the special fibre, the direction of the Hecke
quotient and the divided rows. No external review or formal
verification is asserted.
