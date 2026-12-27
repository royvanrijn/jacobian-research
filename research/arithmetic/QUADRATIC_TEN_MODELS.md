# Rational models of the invariant period-ten curves on Voznyy’s quotient

Put \(D=2740223761\), \(K=\mathbb Q(\sqrt D)\), and let \(\sigma\) be
conjugation. Use [Voznyy’s curve and points](QUADRATIC_TEN_TORSION_DESCENT.md)
and [the degree-ten quotient](QUADRATIC_TEN_ISOGENY.md)
\[
 \begin{split}
 E:\ y^2+xy&=x^3-205713712424839495182187630x
                   +1135645897421162263400172079715907730052,\\
 U&=(26776025444,33617521028775622778),\qquad A=E/\langle U\rangle .
 \end{split}
\]
A rational model of \(C/K\) means a smooth projective curve over
\(\mathbb Q\) whose base change is **\(K\)-isomorphic** to \(C\).
Write \(r=\operatorname{rank}E(K)\). The calculation works for both
possible ranks and uses no finiteness hypothesis on \(\Sha\).

**Theorem (Rational models at period ten).**
Among the classes of exact period ten in \(\Sha(A/K)\) fixed by
\(\sigma\), the obstruction to rational descent has two independent
binary coordinates. The following counts are exact for the indicated rank.

| \(r\) | Fixed torsor classes | Classes descending to \(\mathbb Q\) | Distinct \(K\)-curves in the fixed classes | With a rational model | Without one |
|---:|---:|---:|---:|---:|---:|
| 5 | 360 | 72 | 180 | 36 | 144 |
| 4 | 744 | 168 | 372 | 84 | 288 |

At rank five each of the 36 curves has exactly four rational models
up to \(\mathbb Q\)-isomorphism. None is everywhere locally soluble
over \(\mathbb Q\). The failure sets of all four are given below.
The fixed classes in the table require the action to be fixed too.
We discuss the other sign separately at the end.

## Equations and the test

Write \(T=5U=(t,-t/2)\), \(t=8278725248444\), \(V=2U\), and let
\(\ell_P=y-y(P)-\lambda_P(x-x(P))\) be the tangent at \(P\), with
\(\lambda_P=(3x(P)^2+a_4-y(P))/(2y(P)+x(P))\) and \(a_4\) the
coefficient of \(x\) on \(E\).
For \(z,q\ne0\) let \(C(z,q)\) be the smooth projective normalization
over \(E\) obtained by adjoining
\[
  u^2=\frac{4(x-t)}{z}, \qquad
  v^5=\frac{f}{q},\qquad
  f=\left(\frac{\ell_V}{x-x(2V)}\right)^2\ell_{2V}.
  \tag{1}
\]
In particular the equations specify the function field, including
the convention at apparent poles.

Use the constants
\[
 \begin{array}{ll}
 d_1=357,&d_2=-183,\\
 z_1=42(466603+13\sqrt D),&z_2=14(88576-\sqrt D),\\
 m=-6651218.&
 \end{array}
\]
At rank five the complete list of fixed classes of exact period ten is
\[
 z=d_1^i d_2^j z_1^k z_2^l,\quad (i,j,k,l)\in\mathbb F_2^4\setminus\{0\},
 \qquad q=48^a170^b,\quad (a,b)\in\mathbb F_5^2\setminus\{0\}.
 \tag{2}
\]
**A rational model exists exactly when \(k=l=0\).** Forgetting the
action identifies only \((a,b)\) and \((-a,-b)\) for fixed binary
coordinates. For example \(C(357,48)\) has a rational model failing
only at 17, whereas \(C(z_1,48)\) is isomorphic to its conjugate over
\(K\) and has no rational model.

For any dual two-isogeny Selmer representative \(z\), put \(n=N_{K/\mathbb Q}z\).
The same obstruction coordinates, read modulo two, are
\[
                 k=v_{23}(n)+v_2(n),\qquad
                 l=v_5(n)+v_{23}(n).
                 \tag{3}
\]
At rank four include a further factor \(m^h\) in (2), allowing any
nonzero binary five-tuple. The test is unchanged.

## Why these covers represent the torsors

Write \(\phi_p:E\to B_p\) for the quotient by \(T\) or \(V\) for
\(p=2,5\), and \(\psi_p:B_p\to E\) for its dual. Use
\(\delta_p\) for the connecting map **from** \(E\) for \(\psi_p\).
For the two functions in (1) before division by the constants the
divisors are \(2[T]-2[O]\) and \(5[V]-5[O]\). Indeed the tangent at
\(V\) has third intersection \(-2V\), and the tangent at \(2V\)
has third intersection \(V\). In the parameter \(y/x\) at \(O\),
the leading coefficients are \(4,1\), respectively.
Compare [Miller–Stoll, §2, pp. 4–5](https://www.mathe2.uni-bayreuth.de/stoll/papers/isogeny-descent.pdf#page=5)
for the normalized descent function at an odd prime greater than three.

Here is the covering argument in both degrees. Adjoining the respective
root with constant one gives a geometrically connected étale cover.
All divisor multiplicities are multiples of \(p\), and the divisor
divided by \(p\) represents a point of exact order \(p\), so the
function is no geometric \(p\)-th power. The leading coefficient gives
a rational point over \(O\). With this origin the cover is a degree
\(p\) isogeny by Riemann–Hurwitz and the group law. Its pullback on
\(\operatorname{Pic}^0\) kills the indicated point by construction,
so this pullback is \(\phi_p\) up to isomorphism. Thus the cover is
\(\psi_p\). Multiplying the root by a \(p\)-th root of the constant
identifies the twisted cover with this one geometrically. The deck
group acts by translations, identifying \(B_p[\psi_p]\) with \(\mu_p\).
The fibre above a point evaluates the descent function modulo \(p\)-th
powers. More precisely, identifying a deck transformation
by the multiplier on the root, the fibre of the untwisted
cover over a point of \(E\) away from the divisor has the evaluation
class. In the twisted cover the
fibre above \(O\) has the inverse constant class since the leading
coefficient is a \(p\)-th power. Its image in \(H^1(B_p)\) gives the
torsor. The common minus sign has no effect on the basis tests.

The two covers with constant one have fibre product \(A\) over \(E\).
Indeed the duals of the remaining arrows \(B_p\to A\) map \(A\)
into the product over \(E\), both composing to the dual degree-ten
map. Their kernels have coprime orders and the product cover has
degree ten, giving the isomorphism. Twisting the two factors gives
(1) with its \(A\)-action. Its class is killed by ten,
since the twisting cocycle takes values in the product of the two
deck groups. Projection detects the two primary
components separately, since its degree is prime to the component
in question and composition with the dual multiplies by that degree.
In particular the two local torsor classes vanish together exactly
when the product class vanishes.

We use the [prime Selmer computations](QUADRATIC_TEN_ISOGENY.md#points-torsors-and-the-trace).
Over \(K\), \(B_p(K)=\phi_p E(K)\), and
\[
 0\longrightarrow E(K)/pE(K)\xrightarrow{\delta_p}
 S_p=\operatorname{Sel}_{\psi_p}(B_p/K)
 \longrightarrow \Sha(B_p/K)[p]\longrightarrow0 .
 \tag{4}
\]
The binary quotient has dimension \(9-r\) and is fixed. The invariant
part of the quintic quotient has dimension two. Over \(\mathbb Q\),
\(\delta_2\) identifies \(E(\mathbb Q)/2E(\mathbb Q)\) with the full
rational dual Selmer group. On \(T,P_1,P_2,P_3\) in the order of the
[rational calculation](QUADRATIC_TEN_TORSION_DESCENT.md#the-rational-calculation)
its basis is
\[
                    -187119030,\quad -2415,\quad 15,\quad -19 .
                    \tag{5}
\]

## Evaluating the transgression

Put \(B=B_2,\ \phi=\phi_2,\ \psi=\psi_2\), and let \(T'\) generate
\(B[\psi]\). For \(J=B,A\) write \(\operatorname{Tr}=1+\sigma\)
on points and \(G=\operatorname{Gal}(K/\mathbb Q)\).
[González-Avilés, Lemma 3.1](https://arxiv.org/pdf/math/9804163#page=4)
identifies the cokernel of restriction on \(H^1\) into the invariants
with the **kernel of inflation** inside
\[
          H^2(G,J(K))=J(\mathbb Q)/\operatorname{Tr}J(K).
\]
The low-degree sequence used there requires no finiteness of \(\Sha\).
The order theorem later in that paper has additional hypotheses.
Here we compute the map on the classes in (4).

**Lemma (Norm formula).**
For \(z\in S_2\), choose \(P\in E(\mathbb Q)\)
with \(\delta_2(P)=N z\) modulo rational squares. The transgression
of the associated \(B\)-torsor is
\[
                [\phi P]\ \in B(\mathbb Q)/\operatorname{Tr} B(K).
                \tag{6}
\]
The norm belongs to the rational dual Selmer group by compatibility
of the connecting maps with local traces, so (5) gives \(P\).
Changing \(P\) by a double or \(z\) by a point class leaves (6)
unchanged, since the norm of \(\delta_2(Q)\) is
\(\delta_2(\operatorname{Tr}Q)\) and the kernel of \(\delta_2\)
on rational points is \(2E(\mathbb Q)\).

To prove the formula, let \(H=G_K\subset\Gamma=G_{\mathbb Q}\),
choose \(s\in\Gamma\setminus H\), and represent the class on \(H\)
by \(c(h)=\chi_z(h)T'\) using the quadratic character of \(z\).
Write \(\eta=\chi_{Nz}\). Applying Galois elements to
\(\sqrt z\,s(\sqrt z)\) gives
\[
 \eta(h)=\chi_z(h)+\chi_z(s^{-1}hs),\qquad
 \eta(s)=\chi_z(s^2).
\]
Choose \(R\in B(\overline{\mathbb Q})\) with \(\psi R=P\).
Then \(gR-R=\eta(g)T'\). A cocycle extending \(c\) must take at \(s\)
a value \(F\) satisfying
\[
 hF-F=s c(s^{-1}hs)-c(h)=hR-R.
\]
Thus \(F=R+Q\) with \(Q\in B(K)\). The remaining relation has defect
\[
        F+sF-c(s^2)=2R+\operatorname{Tr}Q=\phi P+\operatorname{Tr}Q.
\]
Indeed extending by \(c(hs)=c(h)+hF\) satisfies the mixed relations,
leaving just the product of the two nonidentity cosets. This is the
transgression cocycle up to sign, immaterial in the norm quotient.
A lift restricting to a cohomologous cocycle can first be adjusted by
a coboundary. This proves (6) even for unrestricted Weil–Châtelet lifts.

Since \(B(K)=\phi E(K)\), (6) vanishes exactly when \(P\) is a trace
modulo \(T\). The point \(T\) is itself the trace of either nonrational
two-torsion point. Moreover
\[
 \operatorname{Tr}E(K)/2E(\mathbb Q)=\langle T,P_3\rangle .
 \tag{7}
\]
In fact the [local norm tests at 17 and 61](QUADRATIC_TEN_TORSION_DESCENT.md#two-local-tests-over-the-quadratic-field)
give rows \((1,1,0),(1,0,0)\) on \(P_1,P_2,P_3\).
For the converse take the line through \(-P_3\) of slope
\(465913235108012/102530525\). Substituting it in the equation of
\(E\) and dividing out \(x-x(P_3)\) gives a quadratic of discriminant
\[
               D(1043844567539241375000/16820013690841)^2 .
\]
The two residual intersections are conjugate and sum to \(P_3\).
This gives a direct trace certificate without a fifth independent point.

Thus the obstruction has coordinates on \(\phi P_1,\phi P_2\).
Reading off their coefficients in (5) gives (3). The projection
\(A\to B\) of degree five identifies the two norm quotients since
they have exponent two. Its dual takes the obstruction basis to
\(\pi P_1,\pi P_2\), where \(\pi:E\to A\) is the original quotient.

## A basis at two

Use \(M=(2,3,5,7,19,23,2039)\) and \(L=(11,17,61,233,1031)\).
The [local ratios](QUADRATIC_TEN_ISOGENY.md#the-local-ratios)
give the following tests for \(S_2\).

* At \(L\) the image of \(\delta_2\) is trivial over both local
  fields. The dual ratio is \(1/2\) with kernel of order two,
  also after ramification.
* At \(M\) the forward ratio is \(1/2\) with kernel of order two,
  so the forward map is onto. Hence the dual image has size
  \(|E(\mathbb Q_p)/2E(\mathbb Q_p)|\). All two-torsion is rational
  locally since these primes split. The size is four at odd primes
  and eight at two, the full square-class group in each case.
  Indeed on an open subgroup isomorphic to \(\mathbb Z_p\) the
  cokernel-to-kernel ratio of doubling is \(|2|_p^{-1}\), and the
  finite quotient contributes ratio one. The real image is full
  by the negative class of \(T\).
* At good odd places the image consists of the classes of even
  valuation. The unit differential gives ratio one, hence image
  size two, and the translated equation of \(E\) forces even
  valuation away from the support of its linear coefficient.

For \(d_1,d_2,m,D\) all prime factors lie in \(M\cup L\). At the
primes of \(L\) in order, their valuation parities are
\[
 \begin{array}{c|ccccc}
       &11&17&61&233&1031\\ \hline
 d_1&0&1&0&0&0\\
 d_2&0&0&1&0&0\\
 m&0&0&0&1&0\\
 D&1&1&1&1&1
 \end{array}
 \tag{8}
\]
For each entry \(\epsilon\) at \(p\) the unit
\((d/p^\epsilon)(D/p)^\epsilon\) is a square modulo \(p\).
For example \(357/17=21\) and \(D/17\equiv2\bmod 17\), so the
product is \(8\equiv5^2\bmod 17\).
Thus the local class is \(D^\epsilon\) over \(\mathbb Q_p\) and
trivial over \(K_w\). This proves membership after restriction.
Over \(\mathbb Q\) the ones in (8) are precisely the failures
of local solubility for the binary torsors.

For the other two labels the exact norms are
\[
          Nz_1=-2415(42\cdot10080)^2,\qquad
          Nz_2=15(14\cdot18449)^2.
\]
At \(L\) the units reduce to \(42\cdot466603\) and \(14\cdot88576\),
both squares in each residue field. The only possible prime outside
\(M\cup L\) dividing the norms is \(971\), from \(18449=19\cdot971\).
It cannot divide both conjugates at a common place since their
difference for \(z_2\) is \(-28\sqrt D\). Thus its valuation two in
the norm gives even valuations above it. This proves \(z_1,z_2\in S_2\).
They have obstruction vectors \((1,0),(0,1)\) by (5)–(7).

In fact these vectors span **all** locally trivial classes in
\(H^2(G,B(K))\). They are locally trivial by naturality since their
torsors lie in \(\Sha(B/K)\). The subspace
\(\phi E(\mathbb Q)/\operatorname{Tr}B(K)\) has dimension two by (7).
Its index in the full quotient is two by the rational forward
calculation, with extra coset represented by \(T'\) of connecting
class \(D\) for \(\phi\). That coset is detected at 11 since
\((D,D)_{11}=-1\) excludes a local norm for \(D\), while the connecting
class of a trace is a norm. This also proves the corresponding
local-to-global norm statement for \(A\) by the odd isogeny.

It remains to identify the kernel at the level of representatives.
On the point subspace in (4), of dimension \(r+2\), the norm has
rank two by (5) and (7). Its kernel therefore has dimension \(r\).
It contains the four independent rational point classes (5), which
stay independent since the kernel of restriction on rational square
classes is generated by \(D\), supported on \(L\). The three classes
\(d_1,d_2,m\) are independent modulo these four after restriction,
by (8) even allowing the \(D\)-row.

At rank five \(m\) is also a point class over \(K\). Indeed the
rational twist has rank two and rational two-torsion of dimension
one, exhausting its three-dimensional 2-Selmer group. Thus the
[locally soluble covering of class \(m\)](QUADRATIC_TEN_TORSION_DESCENT.md#a-covering-for-the-missing-direction)
has a rational point away from the exceptional fibres, since once
soluble it has infinitely many. Passing to \(K\) removes the twist
factor \(D\) in the translated coordinate. The five point classes now
exhaust the norm kernel on points. At rank four the first four alone
exhaust it. Consequently the independent rational labels on the
torsor quotient are \(d_1,d_2\) at rank five and \(d_1,d_2,m\) at
rank four. Together with the two obstructed labels they exhaust
dimension \(9-r\).

## The fifth-power labels

Every fixed class \(b_5\in\Sha(A/K)[5]\) lifts uniquely in
\(\Sha(A/\mathbb Q)[5]\) by \(3\operatorname{cor}(b_5)\), since restriction
of corestriction is \(1+\sigma\) and corestriction of restriction is
doubling. The same holds for \(B_5\). For explicit equations use
[the invariant dual Selmer space](QUADRATIC_TEN_ISOGENY.md#vanishing-at-five).
It is exactly the six-dimensional kernel of the two fifth-power
residue tests at \(61,1031\) on the eight rational prime columns
\((2,3,5,7,23,11,17,233)\). Both 48 and 170 are supported there and
pass both tests. Valuations modulo five of \(f(U),f(P_1),f(P_2),f(P_3)\),
followed by \(48,170\), give
\[
 \begin{pmatrix}
 1&1&1&1&4&2&2&3\\
 1&1&0&2&1&0&4&1\\
 3&4&3&2&0&0&2&3\\
 1&0&0&4&2&1&2&0\\
 4&1&0&0&0&0&0&0\\
 1&0&1&0&0&0&1&0
 \end{pmatrix}.
\]
The determinant on the first six columns is four modulo five.
Restriction is injective on rational fifth-power classes by the
norm. The first four rows therefore exhaust the invariant point
space of dimension four in (4), without assuming that the three
listed nontorsion points generate the free part integrally.
The last two rows give the asserted basis of the quotient.
The rational covers for these constants are locally soluble as
\(B_5\)-torsors everywhere, since they become so over local extensions
of degree dividing two and their classes are killed by five.

## Forgetting the action and counting all models

The preceding bases give \((2^{9-r}-1)24\) fixed classes of exact
period ten, of which \((2^{7-r}-1)24\) descend as \(A\)-torsors.
There is no way to remove the obstruction in this list by changing
the rational Jacobian. Indeed \(j(A)\) has negative valuation at two,
so the only geometric automorphisms preserving the origin are
\(\pm1\). A rational model must have Jacobian isomorphic to \(A\)
over \(K\), giving one of the two descent signs in
\(H^1(G,\{\pm1\})\). With the negative sign the transported class
\(\xi\) would satisfy \(\sigma\xi=-\xi\). A fixed class of order ten
cannot do this. With the positive sign the Jacobian is \(A\) over
\(\mathbb Q\), and the two identifications give \(\xi\) and \(-\xi\).
Translation changes a cocycle only by a coboundary. This proves the
curve criterion and the halving in the table.

To count *all* lifts, use the restriction kernel
\(H^1(G,A(K))\) of González-Avilés, Lemma 3.1. The computation is the
one in [Qiu, Theorem 1.5](https://arxiv.org/pdf/1003.4393#page=6)
for a quadratic extension of number fields. In detail let
\(H_0=A(K)\) and \(H_\pm=\ker(1\mp\sigma)\) in \(H_0\).
The maps \(1\pm\sigma\) identify \(H_0/(H_++H_-)\) with
\((1\pm\sigma)H_0/2H_\pm\), since a preimage of a double differs
from an element of \(H_\pm\) by an element of \(H_\mp\).
Their common index calculation
gives \([H_-:(1-\sigma)H_0]/[H_+:(1+\sigma)H_0]
=|H_-/2H_-|/|H_+/2H_+|\).
The two eigengroups have ranks \(3,r-3\) and the same two-torsion.
Thus
\[
 \begin{split}
 |H^1(G,H_0)|&=[H_-:(1-\sigma)H_0]\\
             &=2^{r-6}[H_+:(1+\sigma)H_0]=2^{r-3},
 \end{split}
\]
using the order eight of the norm quotient computed above.

For rank five and \(k=l=0\) the four models are precisely
\[
                 C(d_1^i d_2^j m^e D^s,48^a170^b),
                 \qquad e,s\in\{0,1\}.
                 \tag{9}
\]
Their local failures are given by the sum of rows of (8) modulo two,
with coefficients \(i,j,e,s\). Equivalently, start with the indicated
subset of \(\{17,61\}\), optionally add 233, then optionally take
the complement in \(L\). For \(C(357,48)\) the four sets are
\(\{17\},\{17,233\},\{11,61,233,1031\},\{11,61,1031\}\).
All choices restrict to the same class and the different failure
sets separate them. The kernel count proves completeness even among
lifts of unrestricted period. In particular every lift here has
period ten, since (1) is killed by ten and restriction has order ten. Negation exchanges the two disjoint
fibres over \(\xi,-\xi\), so the count for a fixed choice of sign
is already the number of rational curve models. At rank four fix
\(e=h\) from the binary label and vary only \(s\), obtaining the two
models. In either case every failure set is nonempty.

For clarity, outside the table there are also curves whose class is
sent to its negative. For a period-ten class this means a nonzero
anti-invariant fifth component and any nonzero binary component.
They all descend with Jacobian \(A^{(D)}\). For the binary part repeat
the cocycle argument for (6) with \(s\) acting by \(-s\). The mixed
relation is unchanged since \(c\) takes values of order two. Taking
\(F=R\) gives \(R-sR=c(s^2)\), so the defect vanishes. The odd
isogeny transports this lift to the twist of \(A\), and the fifth
component is invariant for the twisted action and descends by
corestriction. This adds \((2^{9-r}-1)(5^{9-r}-1)/2\) distinct
\(K\)-curves with rational models, **4,680 at rank five**, if invariance
is imposed only after forgetting the action. Mixed nonzero signs
at five cannot even give conjugate-isomorphic curves.

## Reproduction and scope

From the repository root with PARI/GP 2.15.4 run

~~~sh
gp -fq research/arithmetic/hecke-slice-profiles/replay/quadratic_ten_torsion.gp
gp -fq research/arithmetic/hecke-slice-profiles/replay/quadratic_ten_quotient.gp
gp -fq research/arithmetic/hecke-slice-profiles/replay/quadratic_ten_models.gp
~~~

All three ended with **Finite checks passed.** The
[model checker](hecke-slice-profiles/replay/quadratic_ten_models.gp)
verifies the secant, support and residue tests, norms, fifth-power
evaluations and counts. Changing the secant numerator by one, changing
466603 to 466604, negating 357 or replacing 170 by 171 separately
caused rejection. The cohomology and exhaustiveness arguments are
written proofs. The calculation does not establish a fifth independent
point, independent review, formal verification or priority.
