# Completely split bad primes in the Selmer form of Watkins's conjecture

At \(17671=431\cdot41\) the annihilator of \(U_{41}^2-1\) needs three
generators. Nevertheless the congruence exponent drops by **one** upon
requiring newness at 41, then by **one more** upon fixing the sign. This
holds for both elliptic points in the 431 block. Their Selmer dimensions
are 0 and 1. The two calculations below explain different parts of this
example.

* A multiplicative prime contributes at most one valuation bit in cubic
  descent, even when all three points of order two are rational locally.
  This recovers the semistable Brumer–Kramer bound. Keeping the unit
  conditions gives an exact matrix.
* The sign at such a prime contributes at least one to the modular-degree
  bound. One can use the involution on **forms** while retaining both old
  translates. This works for any number of these primes.
* Under the additional base hypotheses of [scalar level raising](HECKE_SCALAR_RAISES.md#statement),
  including at 431, there is an exact formula. The key is that the
  annihilator of the inertia ideal remains the old ideal modulo powers
  of two. The inertia ideal itself can be nonprincipal.

The [local Wiles defect theorem](HECKE_WATKINS_LOCAL_DEFECT.md#statement)
removes the class bound and gives the extra \(\omega(N')-1\) powers
throughout the odd-discriminant setting. For negative \(D\)
split at 2 the general comparison uses the October 2026
Fontaine–Mazur preprint.

These are internal arguments. The modular bounds depend on results of
Volume I. The exact formula over the specified bases also uses its
parameter presentation. No independent review or general solution of
Watkins's conjecture is claimed.

## Statement

Let \(E/\mathbb Q\) have odd squarefree conductor \(N'\), residual image
\(S_3\) on \(E[2]\), and cubic two-division field \(K\) of odd discriminant
\(D\). Put \(n_p=v_p(\Delta_{\min})\). Partition the bad primes as follows.

| set | local condition | count |
|---|---|---|
| \(P\) | \(n_p\) odd | \(k\) |
| \(Q\) | \(n_p\) even, residual Frobenius a transvection | \(t\) |
| \(R\) | \(n_p\) even, residual Frobenius the identity | \(r\) |

Write \(A=Q\cup R\), \(h_2=\dim_{\mathbb F_2}\mathrm{Cl}(K)[2]\),
\(d=\mathbf1_{D>0}\), \(s=2+d+h_2\), and
\[
 b=\#\{p\in A:a_p(E)=-1,\ 4\mid n_p\},\qquad
 \beta=\sum_{q\in Q}(1+v_2(n_q)).
\]
Here \(a_p=1\) means split **multiplicative reduction**. This sign carries different information from whether \(p\) splits in the **cubic field**.
Let \(m_E\) be the modular degree of the optimal curve in the class and
\(\operatorname{sel}_2(E)=\dim_{\mathbb F_2}\operatorname{Sel}_2(E)\).

**Theorem (Watkins bound including completely split primes).**

In this setting
\[
 \operatorname{sel}_2(E)\le s-1+t+r-b,\qquad
 v_2(m_E)\ge \beta+k+d+r .
 \tag{1}
\]
Consequently
\[
 v_2(m_E)-\operatorname{sel}_2(E)
 \ge \sum_{q\in Q}v_2(n_q)+k-1-h_2+b .
 \tag{2}
\]
In particular \(2^{\operatorname{sel}_2(E)}\mid m_E\) whenever
\(k+t+b\ge 1+h_2\), regardless of \(r\). This includes every such \(E\)
with \(K\) of odd class number. The same divisibility with rank in place
of Selmer dimension follows by Kummer theory since \(E(\mathbb Q)[2]=0\).

The two bounds are proved separately below. Subtraction gives (2).
For the strengthened result over 431 see [the exact formula](#the-exact-formula).
In contrast, [Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf)
requires \(2\parallel N'\), no rational two-torsion and odd multiplicative
discriminant valuations. His factor \(2^{\omega(N')-1}\) beyond the
Selmer exponent is also obtained here under the additional base hypotheses
and odd class number.

## The local equations

The residual representation is unramified at 2 since the permutation
action on the roots is faithful and \(D\) is odd. The curve is ordinary
there. Indeed all geometric two-torsion would reduce to the identity
in the supersingular case, whereas the formal group over the maximal
unramified extension has at most one nonzero point of order two. In
the supersingular case the coefficient of degree two in
the doubling series is even, so at any parameter of positive integral
valuation the linear term \(2z\) has strictly lowest valuation. In the
ordinary case the connected line is fixed, so residual Frobenius at 2
has order at most two.

At an odd multiplicative prime use the Tate parameter \(u\) of valuation
\(n_p\), twisting by the unramified quadratic character if \(a_p=-1\).
The three points are represented by \(-1,\sqrt u,-\sqrt u\). Write \(T\)
for the first. The twist fixes the action on two-torsion. Thus inertia
is a transposition at \(P\), and is trivial at \(A\). At \(P\) the
decomposition group fixes \(T\) and equals inertia. This gives
\(M=|D|=\prod_{p\in P}p\) by tame ramification, with \(k\ge1\).
At \(p\in A\) write \(\mathfrak t_p\) for the degree-one place belonging
to \(T\). On a minimal integral model it is the simple root modulo \(p\)
of the two-division cubic in \(X=4x\). Indeed \(T\) is the nonzero
two-torsion in the torus of the smooth locus, while the other two points
have component \(n_p/2\) over an unramified splitting field and reduce
to the node.

Use the square-norm description of \(H^1(\mathbb Q,E[2])\) in
\(K^\times/K^{\times2}\). The map pairs a cocycle with each nonzero
two-torsion point by the Weil pairing. This identifies the plane with
the even triples in the permutation module. The norm splits off the
constant triples since the degree is odd, and Shapiro gives the assertion.

**Proposition (One valuation bit and the remaining unit equation).**

At \(p\in A\) require even valuation at \(\mathfrak t_p\) and a common
valuation parity \(z_p\) at the remaining places. There is one remaining
place of degree two at \(Q\), and two of degree one at \(R\).
Let \(w_p\) be the nonsquare bit of the unit part at \(\mathfrak t_p\).
The exact additional condition is
\[
 \begin{array}{c|c}
 a_p=1 & w_p=0\\
 a_p=-1,\quad n_p\equiv2\pmod4 & w_p=z_p\\
 a_p=-1,\quad 4\mid n_p & z_p=0 .
 \end{array}                                                     \tag{3}
\]
At all finite places away from \(A\) require even valuations. At the
dyadic place of the connected point additionally require a class
\(1\bmod4\) up to squares. For \(D>0\) impose the real Kummer condition
as well. Together these tests on square-norm classes are necessary and
sufficient.

*Proof.* The local description uses the split and twisted Tate maps of
[Mazur–Rubin, Proposition 2.2 and Lemmas 5.4 and 5.6](https://arxiv.org/pdf/1203.0620).
For split reduction take a representative \(v\in\mathbb Q_p^\times\).
The boundary of its half \(\sqrt v\) takes values in the line of \(T\),
with inertia bit \(v_p(v)\bmod2\). Its pairing with \(T\) vanishes.

For nonsplit reduction take \(v\) in the unramified quadratic extension
with norm \(u^j\). This describes all points since over the extension
the Tate quotient is by \(u^{\mathbb Z}\) and descent acts by inversion
after conjugation. The valuation of \(v\) is \(jn_p/2\). Inertia on a
half again gives \(T\) times the valuation parity. At a lift \(F\) of
Frobenius the boundary is represented by
\(1/(F(\sqrt v)\sqrt v)\), whose square is \(u^{-j}\). Its pairing
with \(T\) therefore has bit \(j\bmod2\). In both cases pairing the
inertia value with the three points gives \((0,z_p,z_p)\) in the
ordering starting at \(T\). This remains the valuation rule at the
degree-two place, which has the same inertia group. This proves necessity.

For sufficiency, at \(R\) the unit bits in the square-norm group have
two degrees of freedom, with \(w_p\) one of them. At \(Q\) the degree-two
class determines the degree-one class by norm. The norm of a nonsquare
residue is nonsquare, so the one unit bit is \(w_p\). Thus (3) leaves
dimension two and one respectively. These equal
\(\dim E(\mathbb Q_p)[2]=\dim E(\mathbb Q_p)/2\) by the open pro-\(p\)
subgroup. At \(P\), in the split case multiplication by \(u\) can make
the representative's valuation even. In the nonsplit case \(j\) is
even and one can normalise the norm to one. In either case all valuations
of the boundary are even. The even-valuation square-norm subgroup has
dimension one since the other completion is ramified quadratic and its
unit norms are squares. This again equals the Kummer dimension. At good
odd primes the unramified condition is exactly even valuations.

At 2 a Kummer torsor extends over \(\mathbb Z_2\) by good reduction.
Pairing with the sections over each completion gives unit classes by
flat Kummer theory. The connected subgroup of the ordinary two-torsion
is \(\mu_2\) (its Cartier dual is étale of order two). Restriction of
the pairing to this subgroup lands in its constant Cartier dual, so
the connected coordinate is unramified, i.e. \(1\bmod4\) up to squares.
If 2 splits, the square-norm units have dimension four. Otherwise the
unramified quadratic unit class determines the degree-one class by norm,
giving dimension three. The extra condition has codimension one in both
cases, by surjectivity of the unit norm for an unramified extension.
These dimensions after the cut are \(1+\dim E(\mathbb Q_2)[2]\), as
required by the open subgroup isomorphic to \(\mathbb Z_2\). For complex
\(K\) the real norm kernel is trivial. This proves the proposition.
\(\square\)

The all-even square classes fit into the usual sequence with kernel
\(\mathcal O_K^\times/\mathcal O_K^{\times2}\) and quotient
\(\mathrm{Cl}(K)[2]\), by taking the square root of the principal ideal.
Their dimension is \(s\). Square norm removes exactly one dimension
since \(-1\) has negative norm. Adjoining the possible \(z_p\) now gives
the first bound in (1). In fact subtract also the rank in
\(\mathrm{Cl}(K)/2\) of the ideals \((p)/\mathfrak t_p\) for the allowed
bits, since a parity vector must give a square ideal class.

With \(b\) omitted the estimate is the semistable case of
[Brumer–Kramer, Proposition 7.1](https://doi.org/10.1215/S0012-7094-77-04431-3)
as stated in [Klagsbrun–Sherman–Weigandt, Proposition 3.1](https://arxiv.org/pdf/1606.07178).
The original was inaccessible. The proof here is direct. Compare the
[scalar toric conditions](HECKE_SCALAR_SELMER.md#the-local-condition)
for eigenpoints over 431 and [Le Hung–Li, Lemma 6.6(3)](https://arxiv.org/pdf/1501.01344),
which treats order-two Frobenius with positive sign.

## A sign on forms with both old translates

Let \(\mathcal T\) be the full integral weight-two Hecke block at level
\(N'\) for \(E\), including \(T_2\) and every \(U_p\), over \(\mathbb Z_2\).
Use \(S\) for its integral image on the space new at \(Q\), with all
signs and all translates at \(R\) retained. For any such order \(B\)
containing the elliptic factor let
\[
 \eta_B=\lambda(\operatorname{Ann}_B\ker\lambda),\qquad
 e_B=v_2(\eta_B),
\]
where \(\lambda=\lambda_E\) and valuations are ideal valuations.
By [Agashe–Ribet–Stein, Theorem 2.1 and Remark 5.3](sources/agashe-ribet-stein-modular-degree-congruences.pdf)
we have \(v_2(m_E)=e_{\mathcal T}\), since \(2\nmid N'\).
See also [the congruence number argument](HECKE_WATKINS_SCALAR_AT_TWO.md#allens-chain-with-a-defect).

If \(d=1\) set \(P'=P\), otherwise omit one prime \(p_0\) of \(P\).
Let \(H\) be generated by \(W_p\) for \(p\in P'\cup Q\cup R\). Thus
\(\log_2|H|=k-1+d+t+r\).

**Lemma (Signed evaluation on a free lattice).**

Let \(L\) be free over \(\mathbb Z_2[H]\) for an elementary abelian
two-group. Let \(f\in L^\chi\) and \(\phi\in(L^\vee)^\chi\) for a sign
character \(\chi\). Then \(\phi(f)\in |H|\mathbb Z_2\). Suppose an integral
operator \(T\) commutes with \(H\), \(\phi T=a\phi\), and
\(\bar f=(T-a)\bar h\) for \(\bar h\in(L/2)^H\). Then
\(\phi(f)\in 2|H|\mathbb Z_2\).

*Proof.* The signed sum \(\sum_{g\in H}\chi(g)g\) maps the module onto
\(L^\chi\), as is seen on a regular summand. In particular
\(\phi(L^\chi)\subset |H|\mathbb Z_2\), and reduction maps \(L^\chi\)
onto \((L/2)^H\) by the same sum. Lift \(\bar h\) to \(h\in L^\chi\).
Then \(f-(T-a)h\in 2L^\chi\) by torsion-freeness. Apply \(\phi\).
\(\square\)

**Proposition (Degree bound from the unrestricted scalar signs).**

One has
\[
 e_{\mathcal T}=\sum_{q\in Q}v_2(n_q)+e_S,\qquad
 e_S\ge 1+\log_2|H| .
 \tag{4}
\]

*Proof.* We give the level and lattice details because \(W_p\) need
not commute with \(U_p\) on the old space at \(p\in R\).

**The doubled form.** At level \(M\) the residual system occurs on a
plane \(g_1,g_2\) of reduced integral cusp forms, with \(T_2\) exchanging
them. Here are the inputs to the
[diamond descent of Volume I](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
in this setting. The representation is absolutely irreducible, induced
from a cubic character over \(\mathbb Q(\sqrt D)\), of odd conductor \(M\)
and determinant one. It is unramified at 2, and odd in the determinant
convention at 2. Thus [Wiese, Theorem 1](https://arxiv.org/pdf/math/0402163)
gives a normalised Katz cusp eigenform of weight one and trivial character.
Its Hasse and Fourier Frobenius images \(g_1,g_2\) have initial terms
\(q,q^2\), the same odd eigenvalues and diamonds, and \(T_2\) has determinant
one on the plane. They lie in the reduction of the classical
\(\Gamma_1(M)\) lattice by [Wiese, Proposition 2.2 and (2.3)–(2.4)](https://arxiv.org/pdf/1102.2302),
since \(M>1\). Work over a finite residue extension if needed.

For the diamond row of Volume I, paper 1, proposition
“Splitting on the lower cusp lattice”, take large auxiliary primes
\(l\equiv3\bmod4\) and \(s_0\equiv1\bmod M\), both with residual Frobenius
of order three. They exist by Chebotarev since the intersection of the
splitting field with \(\mathbb Q(\zeta_{4M})\) is \(\mathbb Q(\sqrt D)\).
The genus test holds for large \(l\). The full projectors containing the
plane commute with diamonds and both good eigenvalues are nonzero.
The proposition therefore gives freeness over the effective diamond
two-group. Its hypothesis concerns these projectors, with no restriction
on whether Frobenius at 2 is scalar. Lift a preimage under the diamond
norm of each invariant, average over the odd part and apply the norm.
This puts the plane in the reduced \(\Gamma_0(M)\) lattice.

Every \(T_2\) eigenvalue on the plane is nonzero and lifts as part of
a full eigenpacket in the finite flat Hecke algebra. Good odd traces
identify the residual representation by Chebotarev and absolute
irreducibility. All \(p\mid M\) are forced new by ramification, so the
\(U_p\) residues are 1. By the ordinary quotient calculation of
Volume I, paper 1, “The ordinary residue”, the \(T_2\) residue is an
eigenvalue of residual Frobenius at 2, hence 1 even in the transvection
case. The doubling matrix therefore exchanges \(g_1,g_2\).

Raise both forms by \(\prod_{p\in A}(1+V_p)\), with \(V_p g(z)=g(pz)\),
to obtain \(h_1,h_2\). Each lower good eigenvalue at \(p\in A\) is zero
modulo two. Thus \(U_pg_i=V_pg_i\) on expansions there, and \(U_pV_p=1\).
Consequently \(U_ph_i=h_i\) at all bad primes. Moreover \(W_p\) exchanges
the two translates \(g(z),p g(pz)\) and acts diagonally on translates
at other primes, so \(W_ph_i=h_i\) at \(A\). At \(P\) use \(W_p=-U_p\).
By the coefficient pairing the normalised full eigenvector is unique,
hence
\[
 \bar f_E=h_1+h_2=(T_2-a_2(E))h_1 .
 \tag{5}
\]
The same construction at every sublevel containing \(M\) supplies the
ordinary residual block there. The reduced plane and the relation
descend to \(\mathbb F_2\) by their expansions or linear algebra.

**Removing just the transvection old spaces.** Take \(M\prod_R p\)
as base. Only transvections are being added in
[Theorem C of Volume I](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex).
For \(q\in Q\), killing \(\delta_q=U_q^2-1\) cuts out the integral new
image and its annihilator is generated by the inertia entry \(b_q\),
with \((0:b_q)=(\delta_q)\), also after other such cuts. If
\(J=\ker\lambda\), then \(xJ=0\) implies \(x=b_q y\) since
\(\delta_q\in J\), and the condition becomes \(yJ\subset(\delta_q)\).
Thus the congruence ideal is multiplied by \(\lambda(b_q)\) going
from the quotient back to the full order. Its valuation is \(v_2(n_q)\).
Indeed the entries of a tame generator minus one generate the inertia
ideal and specialise to the entries on \(T_2E\). All stable lattices
are homothetic by residual irreducibility (scale into one lattice with
nonzero image modulo two and use Nakayama). On the Tate curve the
off-diagonal entry is \(n_q\) times a unit by adjoining compatible
two-power roots of the parameter. This proves the equality in (4).

**Freeness.** Let \(L\) be the saturated lattice of forms new at \(Q\)
in the block, dual to \(S\) by the coefficient pairing. Before imposing
newness, at every sublevel retaining \(R\) the good projector including
\(T_2\) is the full block. All old quadratics at the added primes have
the single residual root 1, and all new signs reduce to 1. Apply the
residual sign criterion in the same paper on
[diamond descent](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
with the signs present from \(H\). Choose \(l\equiv3\bmod4\) large with
\((p/l)=1\) for every \(p\in P'\cup A\), and \((p_0/l)=-1\) if a prime
was omitted. These prescriptions give \((D/l)=1\) and are compatible
with a three-cycle by the same intersection argument. This proves
freeness modulo two and hence integrally by lifting a basis.

In the induction removing the old pair at \(q\in Q\), use
[sequence (OP) of Volume I](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex).
Its surjectivity comes from the integral injection by \(\delta_q\)
of Theorem C, valid after the preceding transvection cuts. To check the
extra \(W_p\) for \(p\in R\), on rational \(q\)-old translates the
adjusted map in (OP) is
\[
 \begin{pmatrix}q+1&T_q^{(0)}\\ T_q^{(0)}&q+1\end{pmatrix}
\]
and it vanishes on the \(q\)-new part. Here \(T_q^{(0)}\) is good at
the lower level. The two translates carry identical \(W_p\) actions
by the coprime degeneracy maps, and \(W_p\) commutes with \(T_q^{(0)}\)
and preserves the \(q\)-new part. Thus the map is equivariant integrally
as well. This check needs no newness at \(p\). The target is a lower
lattice tensored with the regular \(W_q\) pair. Induct simultaneously
at all sublevels on the number of cuts. The middle and right terms are
free, so (OP) splits over the local group ring and the kernel is free.
This proves \(L\) free over \(\mathbb Z_2[H]\).

**Evaluation.** Theorem C identifies \(S=\mathcal T/(\delta_q:q\in Q)\).
Dualising modulo two puts \(h_1\) in \(L/2\), since every \(\delta_q\)
kills it. It is fixed by \(H\). For \(x\in\operatorname{Ann}_S J\) take
\(\phi(g)=a_1(xg)\), now with \(J=\ker(\lambda:S\to\mathbb Z_2)\).
Rationally this functional is supported only on the line of \(f_E\).
Indeed the other newform packets, including all their translates, are
separated by good operators by multiplicity one, and \(E\) has full
conductor. Each packet is preserved by \(H\). Thus \(\phi\) has the
sign of \(f_E\), even though \(W_p\) on unrestricted forms at \(p\in R\)
need not be a Hecke operator. Also \(\phi T_2=a_2(E)\phi\).
Apply signed evaluation to (5). This gives
\(2|H|\mid\phi(f_E)=\lambda(x)\), completing (4) and (1).
\(\square\)

## The exact formula

**Lemma (Congruence ideal across a nonprincipal cut).**

Let \(B\) be finite flat local over \(\mathbb Z_2\) with augmentation
\(\lambda\), \(J=\ker\lambda\), \(a\in J\), \(C=B/(a)\) flat, and
\(I\subset B\) an ideal with \(aI=0\). Suppose
\(\lambda(I)=(2^m)\ne0\) and, if \(m>0\),
\[
 \operatorname{Ann}_{B/2^m}(I)=(a)\quad\text{in } B/2^m .
 \tag{6}
\]
Then \(\eta_B=\lambda(I)\eta_C\).

*Proof.* If \(\bar y\) kills the augmentation kernel in \(C\), then
\(yJ\subset(a)\), so \(Iy\subset\operatorname{Ann}_B J\). This gives
one inclusion. Conversely take \(xJ=0\). For \(i\in I\) we have
\(ix=\lambda(i)x\in 2^m B\). By (6), the image of \(x\) in \(C\)
is \(2^m z\), also trivially so for \(m=0\). Flatness gives
\(z\bar J=0\). Evaluating proves the reverse inclusion. \(\square\)

**Theorem (Exact change of congruence ideal at scalar primes).**

Assume additionally that 2 splits completely in \(K\) and that the
minimal full ordinary block of level \(M\) satisfies both hypotheses of
[Volume I, paper 2, “Type under scalar level raising”](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/scalar-primes.tex).
Precisely, the refined deformation map is an isomorphism and modulo
two it has the stated parameter presentation over the marked framed
dyadic ring with auxiliary variables. Let \(B_J\) be the integral image
new at \(J\subseteq A\) with all signs retained. For \(p\in A\setminus J\),
\[
 \eta_{B_J}=n_p\,\eta_{B_{J\cup\{p\}}}.
 \tag{7}
\]
If \(B_*\) is the image new at \(A\) with the signs of \(E\) at
\(A\cup P'\), then
\[
 v_2(m_E)=\sum_{p\in A}(1+v_2(n_p))+k-1+d+e_{B_*},
 \qquad e_{B_*}\ge1 .
 \tag{8}
\]
In particular
\[
 v_2(m_E)-\operatorname{sel}_2(E)
 \ge \sum_{p\in A}v_2(n_p)+k-1-h_2+b
 \ge \omega(N')-1-h_2+b .
 \tag{9}
\]
The two base hypotheses hold for the residual field of
\(y^3-y-8\) at 431 by [P10.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex)
and [the 431 parameter check](HECKE_SCALAR_RAISES.md#two-split-primes-over-431).
Its class number is one. Hence for this residual system, for every
curve in the setting, \(2^{\operatorname{sel}_2(E)+t+r}\mid m_E\).

*Proof.* We verify (6) at every precision, including after any preceding
new conditions. It would be insufficient to know only the type of the
full special fibre.

**One local factor.** Use the full factor \(L_p\), its inertia-entry
ideal \(I=(i_1,\ldots,i_j)\), the old factor \(O=L_p/I\) and the new
factor \(C=L_p/(\delta)\) with \(\delta=U_p^2-1\). These are the rings
of (S2)–(S3) in the cited proof. In particular \(\delta I=0\), and
\[
 0\longrightarrow O\xrightarrow{\delta}L_p\longrightarrow C
       \longrightarrow0
 \tag{10}
\]
is exact. They are flat Cohen–Macaulay of relative dimension three,
and \(L_p\) is Gorenstein, including at a scalar prime. Choose three
parameters modulo two of \(L_p\) and lift them. All three rings are
finite free over the resulting regular power series ring
\(\Lambda=\mathbb Z_2[[u_1,u_2,u_3]]\), since the same parameters cut
each to finite length modulo two and all have the same dimension.

Consider multiplication
\[
 C\longrightarrow L_p^j,\qquad \bar x\longmapsto(i_1x,\ldots,i_jx).
 \tag{11}
\]
It is split injective **over \(\Lambda\)**. Indeed reduce at the closed
point of \(\Lambda\), writing a subscript 0 for this reduction.
The Artin Gorenstein algebra \(L_{p,0}\) has a perfect multiplication
pairing obtained by taking a functional nonzero on the socle. Thus the
annihilator of the images of the \(i_\nu\) has dimension \(\dim O_0\).
It contains \(\delta L_{p,0}\), already of this dimension by (10)
and freeness of \(C\). Hence (11) is injective on the fibre. A unit
maximal minor gives the splitting and a free cokernel over \(\Lambda\).
This does not make \(I\) principal.

**Passing through the global equations.** In (S5) and “Changing several
conditions” of the same proof, the other factors are full or new
according to \(J\), together with the dyadic factor and auxiliary
variables. Complete the tensor product of (11) with these factors
over \(\mathbb Z_2\). The sequence including the cokernel stays exact
and its three terms are free over a common power series ring in the
local parameters, since the other factors are finite free over their
parameter rings. In particular the cokernel, if nonzero, is maximal
Cohen–Macaulay over the full ambient product. Here the module structure
is well defined because (11) is \(L_p\)-linear.

Let \(f\) be the common lifted global equations. The sequence
\(f,2^a\) for any \(a\ge1\) is a system of parameters of that product
by the finite flat mixed presentation of Volume I. It is therefore
regular on the cokernel. Successive reduction preserves injectivity
of (11) by the non-zero-divisor test on the cokernel. We obtain
\[
 B_{J\cup\{p\}}/2^a\hookrightarrow(B_J/2^a)^j
\]
by the inertia entries, with source \(B_J/(\delta,2^a)\). This is
exactly (6) for the ideal of those entries. Their values generate
\(n_p\mathbb Z_2\) by the Tate calculation in (4), which uses no
residual pivot when applied to the **whole** ideal. The lemma gives (7).

**Signs.** The same parameter argument applied to (10) gives the
saturated old injection by \(\delta\) after each earlier cut. At the
other end its old order is the lower mixed image with one free quadratic
root adjoined, by the two translates. Thus the proof of (OP) and the
freeness induction in (4) now work with every prime of \(A\) required
new. This time \(W_p=-U_p\) on the final space for every \(p\mid N'\).
Coefficient duality makes \(B_A\) free over \(\mathbb Z_2[H]\) with
the \(U_p\) acting as generators (twist the regular action by signs).
For \(I_*=(U_p-a_p(E):p\in A\cup P')\) the quotient is free over
\(\mathbb Z_2\), hence equals the integral sign image \(B_*\). The
annihilator of \(I_*\) is generated by
\(c=\prod_{p\in A\cup P'}(U_p+a_p(E))\) and \((0:c)=I_*\), by the
regular module calculation. As in (4), the factor is
\(\lambda(c)=\pm|H|\). Moreover the type of \(B_*/2\) is that of
\(B_A/2\), namely \(3^{1+r}\) by (S1). Indeed the group norm identifies
coinvariants with invariants in the free reduction, and the latter
contain the whole socle. Thus \(B_*\ne\mathbb Z_2\), forcing
\(e_{B_*}\ge1\) since an annihilator containing a unit would force
\(\ker\lambda=0\). This proves (8), and subtraction gives (9).
\(\square\)

For comparison, [Böckle–Khare–Manning, Theorem 1.1 and §5](https://arxiv.org/pdf/2108.09729v2)
work in odd residue characteristic. The proof here uses the marked
two-adic factors with both signs present. Without the two additional
base hypotheses, (4) still applies. The [mixed presentation](HECKE_WATKINS_LOCAL_DEFECT.md#lifting-the-comparison-and-measuring-the-defect)
now supplies (6) after the other cuts throughout the present setting.

## The elliptic points at 17671 and 26291

**Proposition (Congruence and Kummer calculations at 41 and 61).**

In the following table the last three entries are congruence exponents
in the full block, the image new at \(p\), and the image new at \(p\)
with \(U_p=a_p(E)\). The sign at 431 stays free to vary. Here \(n_p=2\).

| \(N'\) | minimal model | \(a_p\) | Kummer rows | \(\operatorname{sel}_2\) | full | new | signed |
|---|---|---|---|---|---|---|---|
| 17671 | \([1,1,0,8,-37]\) | \(+1\) | \(11,01\) | 0 | 4 | 3 | 2 |
| 17671 | \([1,1,0,13,-32]\) | \(+1\) | \(10,10\) | 1 | 5 | 4 | 3 |
| 26291 | \([1,0,0,358,-26101]\) | \(-1\) | \(10,10\) | 1 | 5 | 4 | 3 |

*Descent.* The columns are a norm-one fundamental unit and a positive-norm
generator of \((p)/\mathfrak t_p\), with representatives in the
[descent output](hecke-slice-profiles/data/watkins_split_descent.txt).
The first row tests the connected coordinate modulo four and the second
tests (3). For example on the second curve put \(X=4x\) at a root of
\(X^3+5X^2+208X-2048\). The second column is \(2X-13\) of norm \(41^2\).
At the connected place \(X\) is odd, so \(2X-13\equiv1\bmod4\).
The simple root \(23\bmod41\) gives \(33\equiv19^2\bmod41\). This column survives,
whereas the first does not. The ranks agree with the
[toric-line computation](HECKE_SCALAR_SELMER.md#the-line-and-rank-computation).

*Integral calculation.* Run the [checker](hecke-slice-profiles/replay/check_watkins_split.py)
with Python 3.12.3, NumPy 1.26.4 and assertions enabled from the repository root.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_watkins_split.py
~~~

It uses the [signed symbol lift](HECKE_SCALAR_RAISES.md#exact-replay)
modulo \(2^{32}\), with successive relative dimensions \(3025,136,104\)
and \(4465,144,112\) for the primary cuts at \(T_3-1,T_5-1\).
The boundary disappears at \(T_3\). On these spaces the operators at
\(2,3,5,7,13,17,23,p\) generate respectively 52 and 56 monomials
independent modulo two. This saturates the characteristic-zero rank
bound of half the homology dimension by the cusp pairing and the two
copies in homology. A unit minor thus supplies an integral basis of the
full order. The checker verifies every generator product in this basis.
The elliptic character values come from direct point counts.

Multiplication by \(U_p^2-1\) has rank eight, the two translates of the
rank-four base block. Its kernel has rank 44 or 48, and quotient by
its maximal-ideal multiple has dimension three in both cases. Its
character image has valuation one. Quotienting the **order** by the
image of multiplication gives new ranks 44 and 48. Quotienting instead
by \(U_p-a_p(E)\) gives signed ranks 22 and 24, by sign freeness.
Unit minors give both quotients without loss of precision. The three
types are \(3,9,9\) at each level.

In each order stack the multiplication matrices of the generators
minus their elliptic values. The binary kernel computes the socle.
The integral kernel is the annihilator of the augmentation kernel,
of rank one by the rational elliptic factor. Smith elimination has
largest nonzero pivot valuation one. Unimodular row and column
operations modulo \(2^{32}\) thus recover a primitive generator to
31 bits. Indeed the transformed coordinates at nonzero pivots vanish
modulo \(2^{31}\) for the true kernel and its remaining coordinate must
be a unit. The observed valuations are below 31. This computation uses
neither (7) nor a numerical modular degree as input.

**Cotangents on the same integral lattices.** The checker also computes
the Smith exponents of \(J/J^2\) by choosing a unit entry of \(\lambda\)
and solving for that coordinate in \(J=\ker\lambda\). This gives a
basis of \(J\) to the full 32 bits. Apply each shifted algebra generator
to this basis, delete the solved coordinate and concatenate the columns.
They generate \(J^2\) in \(J\) since the shifts generate \(J\) as an
ideal. The transposed matrix has a pivot for every column, all of
valuation at most two, so all elementary divisors are determined.
The test order \(\mathbb Z_2[x]/(x(x-4))\) at zero gives exponent two
in either basis ordering.

In table order the pairs are the numbers of summands of orders two
and four. The defect is **four** for all nine order-point pairs.

| curve by conductor and \(a_4\) | full | new | signed |
|---|---|---|---|
| 17671, 8 | (6,1) | (7,0) | (6,0) |
| 17671, 13 | (5,2) | (6,1) | (5,1) |
| 26291, 358 | (5,2) | (6,1) | (5,1) |

For the first full order \(\ell\Phi=8,\ \ell\Psi=4,\ \ell(2\Phi)=1\).
Thus the [relaxed prime-level target](HECKE_WATKINS_LOCAL_DEFECT.md#remaining-questions)
would fail if applied unchanged at raised level. In (1) of the local
defect theorem there is a second contribution of two from 41.

## Survey coverage

**Proposition (The 27 remaining classes).**

The original two sets contain **228 rows and 227 distinct isogeny
classes**. The model \([1,1,1,-14,18]\) of conductor 5603 occurs in both.
It already passed the old criterion. Among the 27 distinct failures of
that criterion, nine have Selmer dimension zero, twelve have dimension
one and six have dimension two. Every row satisfies (2) with nonnegative
right hand side even with \(b\) omitted.

| sufficient comparison | rows reached | distinct classes |
|---|---:|---:|
| old lower bound \(\beta+k+d\) against \(s-1+t+2r\) | 201 | 200 |
| same lower bound against \(s-1+t+r\) | 205 | 204 |
| same lower bound with the exact local tests on the 27 | 225 | 224 |
| (1) on both sides | 228 | 227 |

The three left by exact descent alone are at conductors 145247, 163349
and 224551. Each has \(t=0,\ k=r=1,\ D=-431\) and Selmer dimension
two. The sign bound gives two and (8) gives at least three. In the
two-prime example \(1077931\) the exact Selmer dimension is zero.

*Reproduction.* Use PARI/GP 2.15.4 in the replay directory, with
[the input generator and checker](hecke-slice-profiles/replay/watkins_split_descent.gp)
and the [recorded output](hecke-slice-profiles/data/watkins_split_descent.txt).

~~~sh
gp -fq -s 256M watkins_split_descent.gp < /dev/null
~~~

The first set runs over reduced models with \(a_1,a_3\in\{0,1\}\),
\(|a_2|\le1,\ |a_4|\le40,\ |a_6|\le60\), taking \(t\ge1\) and conductor
at most 60000 for \(t=1\), 400000 otherwise. The second uses the minimal
twist of the curve defined by the minimal polynomial of
\(by+c(y^2-y)/2\) in \(y^3-y-8=0\), with \(0\le b\le40,\ |c|\le40\),
coprime coefficients and \(c>0\) when \(b=0\), conductor divisible by
431 and at most 1500000. Only curves in the setting are retained.
The third set checks overlaps with the same box at \(t=r=0\) and
conductor at most 20000. Keys are conductor and traces at primes 11
through 18 in one-based prime indexing. Distinct keys imply distinct
classes. Repeated keys within and across sets are checked to have identical models.
The third set adds 288 rows with two overlaps at 431, giving 513
distinct classes overall.

The checker certifies the class groups and recomputes the sufficient
comparisons without modular degrees. All 29 rows with \(r>0\) have a
complex cubic field of class number one. Thus one positive-norm fundamental unit
and a positive-norm generator of each \((p)/\mathfrak t_p\), \(p\in A\),
give a basis before the local equations by their independent parities.
For the cubic \(X^3+b_2X^2+8b_4X+16b_6\), the connected place is
the unique place where \(X\) is a unit, since the connected point
has negative \(x\)-valuation. The matrix lists this dyadic test and
then (3) in prime order. Every nullity is checked against
\(\#\texttt{ell2cover}(E)\), including the separate control at 26291.
The counts give, by part, the total, rows with \(r>0\), the four
comparisons in table order, and rows with
\(h_2=0\). These are internal replays on the specified finite sets.

## Remaining questions

The [class quotient and defect calculation](HECKE_WATKINS_LOCAL_DEFECT.md#which-class-directions-are-needed)
addresses the class obstruction. For \(D<0,\ D\equiv1\bmod8\)
an independent proof of the required comparison without the
Fontaine–Mazur preprint remains desirable. The 27 cases above
are independent of this input. The case of even cubic discriminant
requires other dyadic conditions.
