# Three-Selmer near-companions and quadratic class groups

Over \(\mathbf Q\), the Mazur–Rubin conjecture at three for the single pair
\[
             E:\ y^2=x^3+16,\qquad E^{(2)}
\]
is **equivalent** to unbounded differences of the quadratic class-group
three-ranks at \(d\) and \(2d\). In particular it implies unbounded
three-ranks. The implication uses neither the two-power criterion nor
an average theorem. The rank difference itself remains open here.

There is also a bounded mean for the **size** of the full three-Selmer
group in every rational quadratic twist family with a rational
three-isogeny. For split three-torsion, this mean bound is itself
equivalent to the linear second-moment bound for quadratic class-group
three-torsion. We use Pagano's theorem for that bound.

Write \(K_t=\mathbf Q(\sqrt t)\), \(M_t=\mathbf F_3(\chi_t)\) for the
quadratic character of the squareclass \(t\), and
\[
 r(t)=\dim_{\mathbf F_3}\mathrm{Cl}(K_t)[3],\quad h(t)=3^{r(t)},\quad
 s_A(d)=\dim_{\mathbf F_3}\mathrm{Sel}_3(A^{(d)}/\mathbf Q).
\]
Use ordinary class groups, with \(K_1=\mathbf Q,\ r(1)=0\).
Products of parameters are in \(\mathbf Q^\times/\mathbf Q^{\times2}\).
In particular \(2d\) need not itself be a fundamental discriminant.

## The two characters and the fixed set of places

**Proposition (Uniform comparison).**

Let \(A/\mathbf Q\) have a rational three-isogeny with kernel character
\(\chi_a\). Put \(t=ad,\ t^*=-3t\), and let \(S\) consist of 3 and the
bad primes of \(A\). Then
\[
 r(t)-|S|-1\ \le s_A(d)\ \le r(t)+r(t^*)+1+2|S|.                 \tag{1}
\]
If \(A[3]\) splits as a sum of characters, put
\(b_p=\dim A^{(d)}(\mathbf Q_p)[3]\) and \(b=\sum_{p\in S} b_p\).
Then
\[
 -b\ \le s_A(d)-r(t)-r(t^*)\ \le 1+b.                          \tag{2}
\]
Consequently \(s_A(d)=2r(ad)+O_A(1)\) in the split case.
Even without splitting, unboundedness of \(s_A(d)\) over all twists
of any one such \(A\) is equivalent to unbounded quadratic three-ranks.

*Proof.* The kernel character takes values in \(\mathbf F_3^\times\).
The Weil pairing gives determinant \(\chi_{-3}\), so after twisting
there is an exact sequence
\[
       0\longrightarrow M_t\longrightarrow V=A^{(d)}[3]
                    \longrightarrow M_{t^*}\longrightarrow0.      \tag{3}
\]
For a finite module \(W\) let \(R_S(W)\subset H^1(\mathbf Q,W)\)
be the classes trivial on inertia outside \(S\), and write
\(U(W)=R_\varnothing(W)\). At infinity \(H^1\) vanishes by the
order of complex conjugation.

For the rest of the proof define \(b_p\) and \(b\) as in (2) also for nonsplit
modules. At each \(p\notin S\) the Kummer condition for \(V\) equals the
unramified condition, including at 2 if it occurs. For an unramified
twist the curve has good reduction by unramified descent. Every point
becomes divisible by three over the maximal unramified extension,
by the finite étale multiplication map on the good model. For any
finite prime the local Kummer image has dimension
\[
               b_p+\mathbf 1_{p=3}.                              \tag{4}
\]
Indeed a sufficiently small open subgroup of the local points is
isomorphic by the formal logarithm to \(\mathbf Z_p\). On the finite
quotient the kernel and cokernel of multiplication by three have the
same order, so the ratio of cokernel to kernel on the full group is
3 at 3 and 1 elsewhere. The unramified local cohomology is
\(V^{I_p}/(\mathrm{Fr}_p-1)V^{I_p}\) by inflation, of dimension \(b_p\).
This gives equality in the good case. For a ramified twist, inertia
acts through the nontrivial scalar sign since \(A[3]\) was unramified.
Thus \(V^{I_p}=0\) and both spaces vanish. This argument also covers
wild quadratic ramification at 2. In particular no error term grows
with the number of primes in the twist.

For every squareclass \(u\),
\[
                         \dim U(M_u)=r(u).                        \tag{5}
\]
For \(u\ne1\), restriction to \(K_u\) identifies global cohomology
with the minus eigenspace of continuous homomorphisms
\(G_{K_u}\to\mathbf F_3\) by inflation-restriction, since 2 is
invertible. The unramified condition goes both ways even at a
ramified prime. The inertia subgroup upstairs has index at most two
in the one downstairs, so restriction on inertia cohomology is
injective. By [unramified Artin reciprocity](sources/milne-cft403.pdf#page=13)
(Milne, *Class Field Theory* 4.03, Theorems 0.4 and 0.8, V.3.9),
these unramified homomorphisms are the dual of
\(\mathrm{Cl}(K_u)/3\). A real place has no cubic inertia, and
conjugation acts by inversion on ideal classes since the product
with the conjugate ideal is principal. Equivariance follows on primes
by conjugating Frobenius. Thus the whole dual occurs. For \(u=1\)
use the trivial class group of \(\mathbf Q\).

For split \(V\), (5) gives \(\dim U(V)=r(t)+r(t^*)\). The subspace
of \(U(V)\) vanishing locally on \(S\) has codimension at most \(b\).
It is exactly the kernel of localization on \(S\) in the Selmer group,
since the conditions coincide elsewhere. By (4) the image there has
dimension at most \(1+b\). This proves (2) without decomposing the
Kummer conditions at the bad places. For general \(V\), start instead
with \(U(M_t)\) and impose zero at \(S\), losing at most \(|S|\)
dimensions. The map into \(H^1(\mathbf Q,V)\) kills at most one more
by \(H^0(\mathbf Q,M_{t^*})\) in (3). Its image lies in the
Selmer group, giving the lower bound of (1).

For the upper bound we use the same two lines in reverse order.
For any \(u\), put \(v=-3u\). Since \(M_u=\mu_3\otimes\chi_v\),
restriction and Kummer theory realize \(H^1(\mathbf Q,M_u)\)
as the minus part of \(K_v^\times/K_v^{\times3}\) for \(v\ne1\).
For \(v=1\) use all of \(\mathbf Q^\times/\mathbf Q^{\times3}\).
A class in \(R_S(M_u)\) has valuations divisible by three outside
\(S\) in \(K_v\). Indeed the cube root exists over the maximal
unramified extension there, which does not change the value group.
The same reasoning applies even above 3 for classes in \(U(M_u)\).

Classes with valuations divisible by three everywhere fit into
\[
 0\longrightarrow\mathcal O_{K_v}^\times/\mathcal O_{K_v}^{\times3}
 \longrightarrow \{[x]:(x)=\mathfrak a^3\}
 \longrightarrow\mathrm{Cl}(K_v)[3]\longrightarrow0
\]
by sending \([x]\) to \([\mathfrak a]\). By Dirichlet’s unit theorem the
dimension \(e(v)\) of the first term is 1 for a real quadratic field or \(\mathbf Q(\sqrt{-3})\) and 0
otherwise, including \(\mathbf Q\). In the minus part each rational
prime of \(S\) adds at most one valuation coordinate. At a nonsplit
prime it adds none, and at a split prime the two coordinates are
opposite. For \(K_v=\mathbf Q\) there is one coordinate per prime.
It follows that
\[
       \dim R_S(M_u)\le r(v)+e(v)+|S|,\qquad
       r(u)\le r(v)+e(v).                                         \tag{6}
\]
Applying the second inequality both ways recovers the needed
[Scholz reflection inequality](https://msp.org/ant/2010/4-5/ant-v4-n5-p01-s.pdf)
(Fouvry–Klüners, (1)). For \(u>0\),
\(r(u)\le r(-3u)\le r(u)+1\), with \(1,-3\) checked by their
class numbers one. In either sign \(e(t)+e(t^*)=1\).

Finally the sequence
\[
         R_S(M_t)\longrightarrow R_S(V)
                      \longrightarrow R_S(M_{t^*})
\]
is exact in the middle. Given a global lift to \(H^1(\mathbf Q,M_t)\)
of a kernel element, its inertia restrictions outside \(S\) vanish
because \(H^1(I_p,M_t)\to H^1(I_p,V)\) is injective. For trivial
inertia action this is injection on homomorphisms. For nontrivial
scalar inertia, \(M_{t^*}^{I_p}=0\) suffices. Thus the Selmer group
lies in a space of dimension at most the sum of the two bounds (6),
giving (1). Multiplication by \(a\) permutes the squareclasses, proving
the last assertion. \(\square\)

## The single pair and the split case of Mazur–Rubin

**Theorem (The fixed multiplier two).**

For \(E\) as above, let \(b(d)\) be 1 if either \(d\) or \(-3d\)
is a square in \(\mathbf Q_3\) and 0 otherwise.
Then
\[
  -b(d)\le s_E(d)-r(d)-r(-3d)\le 1+b(d),\qquad
  \left|s_E(d)-s_E(2d)-2\big(r(d)-r(2d)\big)\right|\le3.          \tag{7}
\]
The following statements are equivalent.

1. [Mazur–Rubin, Conjecture 7.14](https://arxiv.org/pdf/1203.0620#page=17)
   at \(n=3\) holds over \(\mathbf Q\) for \(E,E^{(2)}\).
2. These curves are not three-Selmer near-companions.
3. \(\sup_d |r(d)-r(2d)|=\infty\).

Each implies unbounded three-ranks in **both** quadratic signatures.

*Proof.* The three-division polynomial is \(3x(x^3+64)\).
The points \((0,4)\) and \((-4,4\sqrt{-3})\) generate distinct
stable lines. Thus \(E[3]=M_1\oplus M_{-3}\), whereas
\(E^{(2)}[3]=M_2\oplus M_{-6}\) has no rational invariants.
The substitution \(x=4X,\ y=8Y+4\) gives \(Y^2+Y=X^3\) of
discriminant \(-27\). Hence \(S=\{3\}\), and the two characters
cannot both be trivial at 3. This gives the first assertion in (7).
The local squareclasses are \(1,2,-3,-6\), so \(b(d)+b(2d)=1\).
For example, at 3 the twist by 1 has one trivial character and the
twist by 2 has none. At 2 the ramified twist has zero Kummer image.
The two errors relative to the reflected sums therefore differ
by at most 2. The reflection increments \(r(-3u)-r(u)\) at
\(u=d,2d\) both belong to \(\{0,1\}\) for positive \(d\) and to
\(\{-1,0\}\) for negative \(d\). This proves the second assertion.

By [Definition 7.11](https://arxiv.org/pdf/1203.0620#page=16),
near-companionship asks for maps to a common group for each twist
with kernels and cokernels uniformly bounded in order. This bounds
the ratio of the two sizes in both directions. Conversely, for
three-Selmer groups a dimension gap at most \(C\) allows the larger
space to project onto the smaller with kernel of order at most
\(3^C\), using the identity on the smaller. Since the modules are
nonisomorphic, the conjectural implication for this pair holds
exactly when the dimensions have unbounded difference. Now
\(s_{E^{(2)}}(d)=s_E(2d)\), so (7) proves the equivalence.
The involution \(d\mapsto2d\) reverses the signed difference and
\(d\mapsto-3d\) changes the sign of the field discriminant while
changing the rank difference by at most one. Thus either signature
and either direction of the gap suffice. Omitting the finitely many
trivial fields makes no difference. \(\square\)

**Corollary (All split pairs).**

Put
\[
 P=\{c:\sup_d|r(cd)-r(d)|<\infty\}.
\]
It is a subgroup by the triangle inequality and contains \(1,-3\).
For rational curves with split three-torsion of types
\(\{M_a,M_{-3a}\}\) and \(\{M_b,M_{-3b}\}\), near-companionship
is equivalent to \(b/a\in P\) by (2) and the change of variable
\(d\mapsto ad\). Module isomorphism is equivalent to
\(b/a\in\{1,-3\}\). Every type occurs among the twists of \(E\).
Hence the split case over \(\mathbf Q\) of Conjecture 7.14 at three
is exactly \(P=\{1,-3\}\). One multiplier tests only \(2\notin P\).

Unbounded ranks by themselves give no such comparison. For example,
as an abstract function on squareclasses assign value \(j\) on
\(q_j\langle2,-3\rangle\) for distinct primes \(q_j>9^{2j}\)
increasing with \(j\ge1\), and zero elsewhere. This function is
unbounded, satisfies the reflection inequalities and has zero
doubling gap. Even its exponential second moment is linear, since
the exceptional contribution through discriminant \(X\) is at most
\(4\sum_{9^{2j}\le X}9^j=O(\sqrt X)\). This only tests the logical
force of these estimates. It is not a counterexample about class
groups. We have no converse from actual rank unboundedness alone.

## A bounded mean for the full group

**Theorem (Full three-Selmer mean).**

For every fixed \(A/\mathbf Q\) admitting a rational three-isogeny
and \(X\ge1\),
\[
          \sum_{\substack{D\ {\rm fundamental}\\0<|D|\le X}}
             |\mathrm{Sel}_3(A^{(D)}/\mathbf Q)|\ll_A X.            \tag{8}
\]

*Proof.* By (1), including for a nonsplit extension (3),
\[
 |\mathrm{Sel}_3(A^{(D)})|
       \le 3^{1+2|S|} h(aD)h(-3aD).                               \tag{9}
\]
For fixed nonzero squarefree \(c\), the map \(D\mapsto cD\) on
squareclasses is injective on fundamental discriminants. The
squarefree representative of \(cD\) has absolute value at most
\(|cD|\), so its field has absolute discriminant at most \(4|c|X\).
The trivial output contributes at most one. Thus
[Pagano, Theorem 1.1 and Corollary 1.2](sources/pagano-quadratic-3-torsion-second-moment-2026-12-03.pdf#page=2)
give \(\sum_D h(cD)^2\ll_c X\) for this range. Cauchy–Schwarz
applied to (9) with the fixed squareclasses \(a,-3a\) proves (8).
Reflection would also bound the product by \(3h(aD)^2\).
No independence between the fields is used. \(\square\)

For split \(A[3]\), (2) and reflection give
\[
                   |\mathrm{Sel}_3(A^{(D)})|\asymp_A h(aD)^2.
\]
Thus (8) even for a single split family implies the linear second
moment over quadratic fields. For a target field of discriminant
\(\Delta\), take \(D\) representing \(a\Delta\) with
\(|D|\le4|a||\Delta|\) for squarefree \(a\), again losing at most
one trivial class. In particular the bounded mean and the
unbounded-gap question have different content.

## Antecedents and scope

[Česnavičius, *Selmer groups and class groups*](https://arxiv.org/pdf/1307.4261),
v3, Theorems 2.2(a), 3.1 and 4.1, already give the size comparisons
up to constants by quadratic base change. Indeed \(B=A^{(a)}\)
has a filtration by \(\mathbf Z/3,\mu_3\). Over \(L=K_{ad}\)
of degree two, restriction identifies the two eigenspaces of
\(\mathrm{Sel}_3(B/L)\) with the rational Selmer groups of \(B\)
and \(A^{(d)}\). This follows by restriction and corestriction
globally and locally, since their composite is multiplication by
two and the twist interchanges signs. In particular the local
obstruction in \(H^1(\mathbf Q_p,B)[3]\) is detected after restriction,
and likewise for the twist. The first rational factor is fixed.
Theorem 4.1(b) gives the upper bound by \(h(ad)^2\), and 4.1(a)
gives the lower bound by a constant times \(h(ad)\). For a split
module use both factors in 2.2(a). Inverting 3 removes at most two
generators from the class group, the narrow correction is two-primary,
and the remaining local factors are bounded as in the proof of 4.1.
This gives the lower bound by a constant times \(h(ad)^2\) as well.
The trivial extension accounts for a single twist. The direct proof
above gives explicit errors and keeps track of the two characters.

[Bhargava–Klagsbrun–Lemke Oliver–Shnidman](sources/bhargava-klagsbrun-lemke-oliver-shnidman-three-isogeny.pdf#page=3),
v2, Theorems 2.1 and 2.4, compute the average isogeny Selmer size
and bound the average rank. Separate first moments alone would not
control the product in (9). [Kim, Definition 1.5 and Theorem 1.6](https://arxiv.org/pdf/2504.10896#page=2)
use characters into \(\mu_p\), a different twist family at three.

The [December 3 Pagano preprint](https://github.com/google-deepmind/superhuman/blob/40c1a885f5c9a8fee7fd857fce1d661ceb8210d9/cohen_lenstra/second_moment_3_torsion.pdf)
is an imported theorem. The statements and the assembly in §7.2
were checked against the retained PDF. There is no independent
replay of that proof here. These deductions are internal written
arguments, with no priority, formal verification or external review
claim. The main review points are inertia at ramified twists, exactness
for (3) after imposing unramified conditions, and the discriminant
change in both directions of the mean comparison.
