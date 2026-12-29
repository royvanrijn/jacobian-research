# Opposite signs in the Conti–Gräf local conjecture

**Theorem CG-L (Counterexample).**
For every \(p\ge5\), at weight four
any two opposite signs with \(v_p(\mathcal L),v_p(\mathcal L')<0\)
have **exact trace and physical depth one**. In particular take
\[
             (p,k,\mathcal L,\mathcal L')=(5,4,1/3125,-1/3125).
\]
Here \(C_{5,4}=4\), both valuations are \(-5\) and the sum is zero.
The predicted depth is six. Even congruence modulo 25 fails, for
traces and hence for stable lattices.

The target is [Conti–Gräf v1, Conjecture 2.1](https://arxiv.org/pdf/2602.15211v1#page=8)
(also Conjecture 2), with the standard semistable normalization explained
below. The [standalone paper](../../unpublished/conti-graf-local/)
gives two finite proofs. The first uses Kisin modules. The second uses
the filtered quotient constructed after CG-L2. Neither needs a
deformation ring or any modular computation. We also check the
proposed limit, including its precision.
A restriction to *numbers* occurring as valuations still fails. At
\((17,14)\) the actual modular points give two pairs of exact depth six,
but one can move one parameter by \(1\) and lose a digit. The distinction
leads to a conjecture on modular points at the end.

## Which signs and which traces?

Put \(v=v_p,\ v(p)=1,\ v(0)=+\infty\), take \(k=2m+2\ge4\), and use
\(\mathbb Q_p\) coefficients. Write \(V_s(L)\) for the representation
with contravariant \(D_{\mathrm{st}}^*\) given by
\[
 \varphi=s\,\mathrm{diag}(p^{m+1},p^m),\qquad
 Ne_1=e_2,\quad Ne_2=0,\qquad
 \mathrm{Fil}^{1}=\cdots=\mathrm{Fil}^{k-1}=\langle e_1+L e_2\rangle ,
 \quad s=\pm1.                                                   \tag{1}
\]
The filtration is full through 0 and zero from \(k\). The Newton and
Hodge totals are \(k-1\). The only stable line for finite \(L\) is
\(\langle e_2\rangle\), of Hodge number zero and positive Newton number.
This gives a weakly admissible object and an absolutely irreducible
representation. Write \(d(V,W)\) for the largest \(n\ge0\), possibly
infinite, for which the traces on **every** element of \(G_{\mathbb Q_p}\)
agree modulo \(p^n\). Physical congruence means isomorphic reductions
of some stable lattices. It implies the trace condition.

Here are the source conventions.

* [Conti–Gräf §§1.1–1.3](https://arxiv.org/pdf/2602.15211v1#page=4)
  give Definitions 1.3, 1.4 and 1.6 and
  \(C=C_{p,k}=\lfloor\log_p((k-2)/(p-1))\rfloor+5\).
  The local hypotheses are \(v(L),v(L')<-C,\ v(L+L')\ge-C\).
  Thus \(h=-v(L)=-v(L')>C\) and the asserted depth is \(h+1\).
  No modular realization or splitting condition occurs in §2.1.
* The finite display on p. 5 repeats the exponent \(k-2\) of
  \(\varpi=\sqrt p\) on both diagonal entries. The display at infinity
  also drops the sign. [Conti–Torti v4 §7.3](https://arxiv.org/pdf/2403.20232v4#page=37)
  likewise repeats the exponent. Taken literally the scalar matrix
  violates \(N\varphi=p\varphi N\) for \(N\ne0\) and gives Newton total
  \(k-2\). Keeping the printed second eigenvalue forces the first to
  be \(\varepsilon\varpi^k\), giving (1) with \(s=\varepsilon\).
  The dual in their §1.2 means \(D_{\mathrm{st}}(V^\vee)=D\), exactly
  the contravariant convention above.
* [Bergdall–Levin–Liu (BLL) (1.1)–(1.2)](https://arxiv.org/pdf/2006.16294v2#page=1)
  give (1) with \(s=1\). The other sign is the unramified quadratic
  twist, leaving \(L\) unchanged. [Breuil–Mézard (BM), Example
  3.1.2.2(iv) and §4.3.3](https://www.imo.universite-paris-saclay.fr/~christophe.breuil/PUBLICATIONS/multiplicite.pdf)
  give the same matrices with \(\mu=p^m/a_p=s\) for trivial character.
  Their covariant functor in Corollary 3.1.2.1(ii) agrees here with
  the contravariant realization via the determinant pairing, since
  \(\bigwedge^2D\) has Frobenius \(p^{k-1}\) and filtration jump \(k-1\).
  With the modular label of Conti–Gräf §1.1 one has
  \(a_p=-\varepsilon(f)p^m\), hence \(s=-\varepsilon(f)\). BM write their line parameter
  as minus the invariant in Mazur's convention. A common negation of
  both line parameters preserves both valuation tests. Relabelling the
  two signs simultaneously amounts to twisting both representations,
  which preserves all trace depths.

In particular the traces \(s p^m(p+1)\) are those of **module Frobenius**.
Identifying them with traces of a Galois element at the ramified prime
would leave a gap.

## A finite bound independent of the limiting argument

**Lemma CG-L1 (Frobenius bound).**
For odd \(p\), physical congruence of
\(V_+(L),V_-(L')\) modulo \(p^n\) implies
\[
                      n\le m+c(1,k-1),                         \tag{2}
\]
where \(c(e,r)\) is the torsion comparison constant of
[Tong Liu, Theorem 2.4.2 and Corollary 4.2.5](https://www.numdam.org/item/ASENS_2007_4_40_4_633_0.pdf#page=22).
In particular \(n\le m\) if \(k<p\). This holds also at the crystalline
endpoints of (1). The bound applies to trace depth whenever the
residual representations are absolutely irreducible.

**Proof.** Use \(K=\mathbb Q_p\), uniformizer \(p\), absolute ramification
index \(e=1\), height \(r=k-1\), and restrict the lattices to the group
\(G_\infty\) fixing a compatible tower of \(p\)-power roots of \(p\).
By [Liu §5.4, Theorem 5.4.1 (Kisin)](https://www.numdam.org/item/ASENS_2007_4_40_4_633_0.pdf#page=28)
the two lattices have finite free Kisin modules \(M,M'\) over
\(\mathfrak S=\mathbb Z_p[[u]]\) of height at most \(r\).
The linearized Frobenius cokernel is killed by \((u-p)^r\).
Specializing at zero and inverting \(p\) recovers the Frobenius
in (1). Indeed the rational comparison just after Theorem 5.4.1
identifies the Breuil base change with the one from \(D\). Evaluation
at zero commutes with Frobenius and its coefficient twist on
\(\mathbb Z_p\) is trivial. The rational module is unchanged on passing
to a different lattice by full faithfulness up to isogeny
(Liu Corollary 4.2.6).

The torsion modules \(M/p^n,M'/p^n\) realize the restricted reductions
(apply the quotient construction at the start of Liu §6 to multiplication
by \(p^n\)). For \(n>c\), Corollary 4.2.5(2) identifies them modulo
\(p^{n-c}\) as Frobenius modules. In the common étale module the two
multiples by \(p^c\) coincide, and freeness over \(\mathfrak S/p^n\)
identifies these multiples with the respective quotients modulo
\(p^{n-c}\). Now specialize at \(u=0\). The conjugate linear maps give
\[
                       p^{n-c}\mid 2p^m(p+1).
\]
This proves (2), immediate also for \(n\le c\). Liu takes \(c=0\)
when \(er<p-1\), including \(p=5,r=3\).

For the trace assertion choose stable lattices. In the absolutely
irreducible residual case the images span the full matrix ring over
\(\mathbb F_p\) by density, hence over \(\mathbb Z/p^n\) by Nakayama.
The two group-ring maps have the same kernel by the perfect pairing
\((A,B)\mapsto\mathrm{tr}(AB)\) and equality of traces of products.
The induced matrix-ring automorphism is inner. Indeed the images of
the two diagonal matrix units split the free module into rank-one
summands and the other matrix units identify their bases. This gives
physical congruence. \(\square\)

**Proof of CG-L.** For \(k=4,\ p\ge5,\ v(L)<0\), [BLL Theorem 1.1 and
the paragraph following it](https://arxiv.org/pdf/2006.16294v2#page=2)
use BM Theorem 4.2.4.7(iii). The residual semisimplification is induced
from the unramified quadratic extension with inertia exponent \(3\)
for the fundamental character of level two. It is absolutely irreducible
since \(p+1\nmid3\), and is unchanged by the unramified quadratic
twist, trivial on the inducing subgroup. Thus depth one holds, and
CG-L1 rules out two. At five the two Frobenius traces are \(30,-30\),
whose difference \(60\) is nonzero modulo 25. For all \(p\ge5\) one has
\(C_{p,4}=4\), so every \(L=p^{-h},L'=-p^{-h},h\ge5\) works. \(\square\)

More generally for odd \(p\) and fixed even \(k\ge4\), put
\(H=m-1+v((k-2)!)\). For \(h>H\) the same BLL result gives
absolute irreducibility since \(k-1\) is odd and \(p+1\) even.
Hence \(h>\max(C,H),\ h\ge m+c(1,k-1)\) already contradicts the
predicted depth for the opposite pair. For \(4\le k<p\), all integral
\(h\ge m\) with \(h>C\) suffice.

## Checking convergence on Galois traces

In the basis \(e_1,b=L e_2\) the filtration line is generated by
\(x=e_1+b\) and \(Ne_1=t b\) with \(t=1/L\). Setting \(t=0\) gives
the crystalline \(V_s(\infty)\) in [BLL §1.2](https://arxiv.org/pdf/2006.16294v2#page=3)
and its twist. Both eigenlines now have Hodge number zero and positive
Newton number, so each limit is absolutely irreducible.

[Conti–Torti, Theorem 7.11](https://arxiv.org/pdf/2403.20232v4#page=38),
read with the corrected normalization, has inequality
\(v(L)<-H+1-n\). At weight four over \(\mathbb Q_p,\ p\ge5\),
the exponent \(\gamma_{\mathbb Q_p/\mathbb Q_p}(n)\) is \(n\)
and this permits \(n=h\), **not** \(h+1\). Their proof uses the BLL
residual disc in Proposition 7.10. Here is a direct verification for
weight four, so the use of continuity does not depend on resolving
the displays in that preprint.

**Lemma CG-L2 (Integral limit at weight four).**
For \(p\ge5\) and
\(h=v(t)\ge1\) finite, \(V_s(1/t)\) and \(V_s(\infty)\) have
isomorphic lattice reductions modulo \(p^h\).

**Proof.** It suffices to treat \(s=1\). Use BM §§3.2.1–3.2.3
with coefficient ring \(\mathbb Z_p\). Let \(S\) be the completed
divided-power ring in \(u\), \(E=u-p\), \(\varphi(u)=u^p\),
\(N_S=-u\,d/du\). The filtration \(F^jS\) consists of the convergent
divided-power expansions starting at \(E^j/j!\). In particular
\(\varphi(F^3S)\subset p^3 S\) and \(c_0=\varphi(E)/p\) is a unit.
Use the tensor product operators on \(S[1/p]\otimes D\). Set
\[
 y=p^{-3}\varphi(x),\quad z=Nx=t b=\frac{t}{1-p}(p^2y-px),
 \quad a=p+p^2,\quad M=Sx+Sy.
\]
Then \(\varphi y=-x+a y,\ Ny=z/p,\ \varphi z=pz\). Thus \(M\)
is stable under both operators. With
\(\ell=E/p-E^2/(2p^2)\), put \(w=x+\ell z\). We have
\[
                   F^3 M=S w+(F^3S)M.                          \tag{3}
\]
Indeed \(w\) is integral since \(t\in p\mathbb Z_p\). The rational
filtration requires the values at \(p\) of each of \(f,Nf,N^2 f\)
to lie in the line of \(x\), by the recursion in BM §3.2.3.
Here \(Nw=(E^2/p^2)z\), so \(w\) qualifies.
In the rational basis \(w,y\) the three tests successively kill the
constant, linear and quadratic Taylor coefficients of the \(y\)
coordinate at \(p\), since \(N_SE|_{p}=-p\). This is also an integral
basis because the \(x\) coefficient of \(w\) is \(1-pt\ell/(1-p)\),
a unit (the positive divided powers are in the maximal ideal).
Vanishing of those coefficients is exactly membership in \(F^3S\).
This proves (3), including saturation. The recursion also gives
\(F^1S\,N(F^3M)\subset F^3M\).

Write
\[
 q=\frac{t}{1-p}\varphi(\ell)\in tS,\qquad
 Y=p^{-3}\varphi(w)=y+q(y-x/p).
\]
Since \(\varphi(\ell)=c_0-c_0^2/2\), these are integral and \(x,Y\)
are a basis. The divided Frobenius images of \(w,E^3y\) are
\(Y,c_0^3(-x+ay)\) and generate \(M\), as \(1+q-aq/p=1-pq\)
is a unit. Divisibility on the rest follows from (3).
Thus this is a strongly divisible lattice, including at \(t=0\).

Identify \(x,Y\) with the corresponding basis at zero. Modulo \(t\)
we have
\[
 Nx=NY=0,\qquad \varphi x=p^3Y,\quad \varphi Y=-x+aY.
\]
Indeed \(N(y-x/p)=0\), \(N_S q\in ptS\) by
\(N_S\varphi(\ell)=p\varphi(-1+E^2/p^2)\), and
\(\varphi Y=-(1+\varphi q)x+(a+p\varphi q)y\).
In the last formula \(a\in p\mathbb Z_p\) absorbs \(y-Y\in(t/p)M\).
In this basis \(w=A x+B Y\) with \(B\in tS\), \(A\) a unit
and \(\varphi A\equiv1\bmod t\). For the last assertion substitute
\(y=(Y+qx/p)/(1+q)\) in \(w\), using \(\varphi(\ell)\in S\).
Hence (3) reduces to the filtration at zero and the divided
Frobenius agrees on \(w\) as well as on \((F^3 S)M\).
BM Corollary 3.2.2.3(i) and Lemma 3.2.3.1 now give the required
isomorphism, since \((t)=(p^h)\). \(\square\)

Consequently at every fixed precision \(n\), the two finite traces
agree with their respective limits once \(h\ge n\). If the conjecture
held along any unbounded sequence of these pairs, the limiting
characters would agree at every precision, hence in characteristic
zero. By semisimplicity the representations would be isomorphic,
contradicting (1) at \(t=0\). This proves the proposed limiting
argument without exchanging a Galois trace with a period-module trace.

## A second proof of CG-L by a filtered quotient

Use the lattice in the proof of CG-L2, with its sign restored. Keep
\(b=L e_2,\ x=e_1+b,\ y=p^{-3}\varphi(x)\). Write \(a_s=sp(p+1)\).
Then
\[
 z=\frac{t}{1-p}(s p^2y-px),\quad Ny=s z/p,\quad
 \varphi y=-x+a_s y,\quad \varphi z=spz.
\]
The same calculation gives (3) and
\(\varphi_3(w)=Y=y+q(y-sx/p)\), where \(\varphi_3=p^{-3}\varphi\)
on the filtered part. The determinant after removing \(c_0^3\)
is \(1+q-s q a_s/p=1-pq\). In the basis \(x,Y\) the reductions
modulo \(p\) have filtered part generated by \(x\) and \((F^3S)M\),
\(\varphi_3(x)=Y,\ \varphi x=0,\ \varphi Y=-x,\ Nx=NY=0\).
Indeed \(N(y-sx/p)=0\), \(N_S q\in p^2S\), and the \(x\) coefficient
of \(w\) in \(x,y\) has Frobenius congruent to one. The rule on
\(fM\) for \(f\in F^3S\) is \(\varphi_3(fm)=(\varphi(f)/p^3)\varphi(m)\).
This is the simple crystalline reduction in the proof of BM
Proposition 4.1.1(ii) at \(k=4,\nu=0\), with inertia exponents
\(3,3p\). Hence the reductions agree and are absolutely irreducible.

Now work **at the finite parameter** modulo \(p^2\), including when
\(v(t)=1\). Relative to these lattices, trace congruence would give
isomorphic reductions by the elementary matrix argument in CG-L1.
By BM Corollary 3.2.2.3(i) and **Lemma 3.2.2.1(iii)** the torsion
Breuil modules would be isomorphic with filtration and divided
Frobenius. The weight restriction is \(4\le p-1\).
Recover ordinary Frobenius functorially by
\(\varphi(m)=c_0^{-3}\varphi_3(E^3m)\). Specialize \(S\) by
\(u\mapsto0\) in \(\mathbb Z/p^2\), where Frobenius becomes linear.
The image of (3) is exactly the line of \(x\), since
\(j-v_p(j!)\ge3\) for \(j\ge3\), \(\ell(0)=-3/2\), and
\(z\in p^2 M\). This line is killed by \(\varphi\). On its free
rank-one quotient \([y]\) has Frobenius scalar \(a_s\bmod p^2\).
The two scalars differ, at five giving \(5\) and \(20\) modulo 25.
This excludes depth two without Liu's comparison or the semistable
residual table. \(\square\)

## Precision inside the reducible residual range

For \(4\le k<p\) and \(L\in\mathbb Q_p\) of valuation \(-h<0\),
BM Theorem 4.2.4.7(iii) cuts the parameters into two ranges.
The exterior range \(h\ge m\) has irreducible reduction as above.
For \(1\le h\le m-1\), write \(u_L=p^h L\). The residual characters
have inertia exponents
\[
                        m+1+h,\qquad m-h                         \tag{4}
\]
and their unramified factors are \(s b^{-1},s b\), respectively,
in BM's notation for unramified characters, with
\(b=B_{k,h}\overline{u_L}\) and \(B_{k,h}\in\mathbb F_p^\times\)
independent of \(L,s\). Only proportionality is needed.
In particular the residual trace **varies with the unit** on the
valuation circle. For opposite signs, equality modulo \(p\)
is equivalent to \(v(L+L')\ge1-h\) at this common valuation.

**Proposition CG-L3 (One possible class).**
In the range (4),
for any fixed sign and any two parameters of valuation \(-h\),
\[
                  d(V_s(L_1),V_s(L_2))=v(p^h(L_1-L_2)).          \tag{5}
\]
For either sign comparison of two parameters at that valuation,
trace congruence implies physical congruence at the same precision,
so (2) bounds the opposite-sign trace depth by \(m\).

In particular, fix \(V_s(L)\). The set of \(L'\) of valuation \(-h\)
giving opposite-sign depth at least \(h+1\) is empty or **exactly one**
coset \(L'_0+p\mathbb Z_p\). If such an \(L'_0\) exists, then for all
\(L'\) of that valuation
\[
 \min\{h+1,d(V_s(L),V_{-s}(L'))\}
             =\min\{h+1,h+v(L'-L'_0)\}.                         \tag{6}
\]

**Proof.** We first justify the trace step in this reducible case.
Use the lattice in BM Proposition 4.2.4.6(i) whose residual representation
is a nonsplit extension of the second character \(\psi\) by the first
\(\chi\). The inertial exponent of \(\xi=\chi/\psi\) is \(2h+1\)
between \(3\) and \(k-3\), so \(\xi\ne1,\omega\), with \(\omega\)
the residual cyclotomic character. Thus
\(\dim H^1(G_{\mathbb Q_p},\mathbb F_p(\xi))=1\) by the local Euler
characteristic formula and Tate duality. Equivalently, pass to the
compositum of \(\mathbb Q_p(\mu_p)\) and the unramified extension of
degree \(p-1\). Its group has order prime to \(p\) and kills both
characters. By Kummer theory one needs the \(\omega/\xi\) part of
the multiplicative group modulo \(p\)-th powers. Valuations and roots
of unity contribute only \(1,\omega\), and the torsion-free principal
units modulo \(p\) give the regular representation, by the logarithm
over \(\mathbb Q_p\), normal basis and the integral character
idempotents.

Suppose traces agree modulo \(p^n\), \(n\ge1\). The two residual
characters agree in order by (4). Choose \(\tau\) on inertia separating
them, diagonalize its action over \(\mathbb Z_p\) in that order, and
write the matrices of \(g\) as \((a_g,b_g;c_g,d_g)\) in row order.
The eigenvalues of \(\tau\) agree modulo \(p^n\) by simple lifting
(the determinant follows also from traces of squares). Traces of
\(g,\tau g\) determine \(a_g,d_g\) modulo \(p^n\). Rescale so
\(b_{g_0}=1\) for a fixed \(g_0\) in both representations. Such a
common choice exists because modulo \(p\) the functions \(b_g/\psi(g)\)
are nonzero cocycles vanishing at \(\tau\). Evaluation at \(\tau\)
identifies coboundaries with the coefficient field, so these normalized
cocycles span the same line. Now \(a_{g_0g}\) determines \(c_g\).
If the upper entries agree modulo \(p^j\), \(1\le j<n\), their
difference divided by \(p^j\psi(g)\) modulo \(p\) is again a
\(\xi\)-cocycle by the product law, vanishing at \(\tau,g_0\).
It is zero. This proves conjugacy at full precision. The residual
endomorphisms are scalars by nonsplitting and the distinct characters.

For (5), distinct residues of \(u_L\) are already separated by (4).
For a common residue \(\alpha\), use the one-variable branch in
BM §5.2.3(viii), Proposition 5.2.4.1 and the proof of Theorem 5.3.1,
steps (i)–(ii). We specify the imported integral assertion since
a parametrization of characteristic-zero points alone would not
suffice. For this nonsplit residual orientation and fixed determinant
the family of BM lattices over \(\mathcal O[[X]]\) has
\(p^h L=[\alpha]+X\), with \([\alpha]\) the Teichmüller lift.
The map from the universal deformation ring onto **each individual**
branch is surjective, before inverting \(p\). BM establish this
by the tangent-space criterion, detailing the two-variable case
and stating the one-variable cases by the same method. We use this
branch assertion as an imported result. No surjectivity to the
product of the two branches is assumed. The possible finite residue
extension in BM does not change reduction modulo \(p^n\) on
\(\mathbb Z_p\).

Evaluation at congruent \(X\)'s gives congruent lattices by BM
Corollary 3.2.2.3. Conversely the conjugacy just proved is strict
after the fixed residual identifications and a scalar adjustment.
Thus the two maps from the universal ring to \(\mathcal O/p^n\)
agree. Surjectivity onto the branch forces the \(X\)'s to agree
modulo \(p^n\). This proves (5). Finally compare both candidates
with \(V_{-s}(L'_0)\) at every precision through \(h+1\) and apply
(5), proving (6). \(\square\)

For \(h>C\) the cancellation ball \(-L+p^{-C}\mathbb Z_p\) contains
\(p^{C+1}\) cosets modulo \(p\mathbb Z_p\). Hence keeping just this
ball and a permitted numerical \(h\) cannot work anywhere in (4).
This conclusion uses the individual-branch assertion above. Neither
CG-L nor the existence of the modular pairs below requires it.

## The arithmetic test

We work with trivial character in level \(p\), and \(h=-v(\mathcal L_f)\). In general there is
a useful one-sided cutoff. For an odd prime, even \(k\ge4\), and a
form with **reducible residual local semisimplification**, BLL forces
\[
                    h\le m-1+v_p((k-2)!).                       \tag{7}
\]
Indeed beyond the bound the residual induction is irreducible.
This qualification matters. BLL §1.3, Table 1, for example reports
weight-four data at level 51 and \(p=3\) outside that range. We do
not impose (7) on irregular forms or turn an expected statistical
interval into a support bound.

At level five in weight four the cusp space is one dimensional.
Its normalized form is
\[
 f=\frac{26(5E_2(5z)-E_2(z))^2-16(E_4(z)+25E_4(5z))}{1152}.
\]
It vanishes at both cusps by the constant term and Fricke symmetry.
Through \(q^6\) its coefficients are \(1,-4,2,8,-5,-8\).
Modulo five they equal those of \(\theta(-E_6/504)\), where
\(\theta=q\,d/dq\). Lift the derivative to weight 12 as below and
compare with \(E_4^2 f\) by the bound \(12\cdot6/12=6\). It follows
that the residual global traces are those of
\(\omega\oplus\omega^2\), since at primes away from five they are
\(\ell(1+\ell^5)\bmod5\). Chebotarev gives this also on restriction
to the local group. Hence (7) gives \(h\le0\). There is no admissible
form in the finite counterexample's weight and level.

**Theorem CG-L4 (All modular points at \(p=17,k=14\)).**
All 18 newforms have completely split Hecke fields at 17.
Precisely four are admissible, each with \(h=5\), and they form
two unique pairs as in Conti–Gräf Conjecture 1.9. Both pairs have
exact spherical Hecke and local trace depth six. Even the universal
implication of Conjecture 2.1 holds when both parameters are required
to be realized with the indicated signs in this weight and level.

**Proof.** Here \(C=4,\ m=6\). The table identifies the residual
traces by the pair \((a_2,a_3)\bmod17\). Each listed sign occurs once.
Write \(G_w\) for the level-one Eisenstein series of weight \(w\)
with positive coefficients \(\sigma_{w-1}(n)\) at \(q^n\), and
\(E_w\) for the one with constant term 1.

| Label | \(U_{17}\) signs | Modulo 17 | Inertia exponents |
|---|---|---|---|
| (1,7) | both | \(\theta G_{12}\) | 1,12 |
| (3,8) | both | \(\theta\Delta\) | 1,12 |
| (12,16) | both | \(\theta^2 G_{10}\) | 2,11 |
| (12,1) | both | \(\theta^3 G_8\) | 3,10 |
| (3,9) | both | \(\theta^9\Delta\) | 9,4 |
| (1,10) | both | \(\theta^4 G_6\) | 4,9 |
| (16,4) | both | \(\theta^5 G_4\) | 5,8 |
| (6,11) | both | \(\theta^7(\Delta E_4)\) | 7,6 |
| (4,0) | \(+\) | \(\theta^6(\Delta E_6)\) | 6,7 |
| (5,9) | \(+\) | \(\theta^6 G_{18}\) | 6,7 |

Here is the certificate for the table. The standard dimension formula
gives genus one, two cusps and two elliptic points of order two,
none of order three. Thus the cusp dimension is
\(13(1-1)+2(7-1)+2\lfloor14/4\rfloor=18\).
There are no level-one cusp forms of weight 14. Use the five
forms of weights \(2,4,4,6,6\)
\[
 17 E_2(17z)-E_2(z),\quad E_4(z),\quad17^2 E_4(17z),
 \quad E_6(z),\quad17^3 E_6(17z).
\]
The Fricke involution negates the first and interchanges each pair.
In weight 14 project the monomials by \(1-s W_{17}\) and eliminate
the constant term against one nonzero constant in that sign.
The other cusp vanishes by symmetry. The ranks through \(q^{21}\)
are \(8,10\) for \(s=-1,+1\). Their sum proves spanning.

Use the [exact checker](check_conti_graf_local.py) from the root with
CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python -B research/arithmetic/check_conti_graf_local.py
~~~

For each sign the checker solves for \(A=T_2\) by the coefficient
formula \(a_{2n}+2^{13}a_{n/2}\) (fractional indices give zero).
For its characteristic polynomial \(f\) it finds \(\deg f\) distinct seeds
modulo \(17^2\) satisfying the strict Hensel inequalities and giving
that precision. Each lifts to a root in \(\mathbb Z_{17}\). All
eigenlines are simple over \(\mathbb Q_{17}\) in each sign. Every
Hecke-field embedding leads to one of these lines, proving complete
splitting.

For a root \(\alpha\) the matrix
\[
             \left.\frac{f(T)-f(X)}{T-X}\right|_{T=A,X=\alpha}
\]
has image the corresponding eigenline. Multiply on the left by
the matrix of basis expansions and clear denominators by a common
denominator of \(A\) to the power \(\deg f-1\). This is an integral
polynomial matrix in \(X\). The 60-digit lifts therefore give 60
digits before normalization. The checker uses a column with first
coefficient of valuation \(r\), verifies \(r+7\le60\) and that all
entries have valuation at least \(r\), then divides, retaining seven
digits. It also checks the \(U_{17}\) eigenvalue.

For each label the coefficient comparison with \(\theta^j F_w\)
runs through \(q^{(w+18j)18/12}\), at most \(q^{261}\).
Indeed \(\theta\) lifts modulo 17 from weight \(w\) to \(w+18\)
by
\[
 E_{16}(\theta F_w-w E_2 F_w/12)+w E_{18} F_w/12
\]
using the Serre derivative and \(E_{16}\equiv1,\ E_{18}\equiv E_2\).
Use \(E_{16}\) to raise the weight-14 side. The level-five argument
uses \(E_4,E_6\) in the same way. All these forms are integral at
the chosen prime.

The Sturm bound \(W(p+1)/12\) in weight \(W\) works
also at this bad prime. If a first nonzero reduced coefficient
occurred beyond it, multiply the difference by its other translates
in the level-one norm, first scaling each other expansion to be
integral with nonzero reduction. The expansions have bounded
denominators at the two cusps by Fricke symmetry of the level-\(p\)
eigenforms and modularity of the level-one terms. The product
reduces to a nonzero series of order greater than its weight over
12. This is impossible at level one by the triangular basis
\(\Delta^i E_4^a E_6^b\) with one monomial of leading coefficient
one per available order \(i\). Dividing by a common prime power
first proves the higher-precision version.

The Eisenstein rows have residual traces of
\(\omega^j\oplus\omega^{w-1+j}\) at primes away from 17. In the
cuspidal rows the base forms are ordinary, with \(a_{17}\) equal
modulo 17 to \(10,7,1\) for \(\Delta,\Delta E_4,\Delta E_6\).
Hence they have the same inertial exponent rule by BM Corollary
4.3.2.1(i) and Remark 4.3.2.2 (including weight 18). The table
follows by twisting, Chebotarev and residual semisimplification.

Now apply BM Theorem 4.2.4.7 and §4.3.3. None of the rows can
lie beyond (7). For integral \(v(L)\ge0\), reducible reduction
has exponents \(6,7\). For negative integral valuation use (4).
Thus exactly the first two labels have \(h=5\). Their low-exponent
unramified factors are distinct, respectively \(1,10\), since
\(\Delta\) has ordinary quotient with unramified value \(10\).
Within each label (4) gives \(v(L+L')\ge-4\), whereas between
labels it gives \(-5\). In particular there is only one possible
cancelling partner.

For those two pairs the checker compares every coefficient through
21 modulo \(17^6\), including at 17. In sign order \((-,+)\)
the second coefficients modulo \(17^7\) are
\[
 (355425903,403701041),\qquad (26173016,291686275).
\]
Both differences have valuation six, which proves exact depth
away from 17 by the Sturm argument. Restricting the global trace
congruence obtained by Chebotarev gives local depth at least six.
The trace-to-lattice argument of CG-L3 and CG-L1 give the matching
upper bound. \(\square\)

For either of these actual pairs write its signed line parameters
as \(L_f,L_g\). Keep \(L_f\) and replace \(L_g\) by \(L_g+1\).
The valuations are still \(-5\) and the sum still has valuation
at least \(-4\), but (6) gives depth **five**. This shifted point
cannot come from this modular space, since the sole cancelling
partner of that sign was \(g\). More precisely only one of the
\(17^5\) classes in the cancellation ball gives depth six.

## An arithmetic replacement

**Conjecture CG-A (Local partners on the modular set).**
Fix \(p\),
even \(k>2\), trivial character, level \(\Gamma_0(p)\) and an embedding
at \(p\). For every normalized newform \(f\) with \(p\) split completely
in its Hecke field and \(h=-v(\mathcal L_f)>C_{p,k}\), there exists a
normalized newform \(g\) at the same level and weight with opposite
Fricke sign such that
\[
 v(\mathcal L_f+\mathcal L_g)\ge-C_{p,k},\qquad
 d(\rho_f|_{G_{\mathbb Q_p}},\rho_g|_{G_{\mathbb Q_p}})\ge h+1 .
\]
Here we allow all geometric partners, measuring traces in
the compositum at the chosen embedding with \(v(p)=1\).
Under the blanket splitting convention of Conti–Gräf Assumption 1.8
one can further require complete splitting for \(g\). No matching
at other primes or uniqueness is required here.

This is the local consequence of the global prediction by restriction.
The quantifier is existence for each form. The global prediction does
not supply the implication for **every** cancelling pair at repeated
valuations. In (4) the precise local target, when nonempty, is a
single class by (6). The arithmetic question is whether a cancelling
modular partner lands in it. CG-L4 proves this for the entire indicated
space. [CG2](CONTI_GRAF_TWO.md) supplies the corresponding dyadic
existence in its proved ranges by restriction, with geometric partners
and with complete splitting on both sides where established there.

The general arithmetic statement and the global twin conjecture remain
open. These are internal proofs with a local exact replay of the
weight-14 certificate. Independent review should check the integral
comparison, BM's branch projection in CG-L3, the residual conventions
and the modular certificate. No formal verification, independent replay,
publication or priority claim is made.
