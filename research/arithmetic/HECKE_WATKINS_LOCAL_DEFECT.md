# Local Wiles defects and the class group in Watkins's conjecture

In the [split-prime setting](HECKE_WATKINS_SPLIT_PRIMES.md#statement)
one can remove the class-number restriction. We give two routes
to the minimal comparison. For a real quadratic resolvent or 2
nonsplit in the resolvent we use Allen's ordinary families. For
an imaginary resolvent split at 2 the general argument uses the
October 2026 [Fontaine–Mazur preprint](#the-split-imaginary-case-and-characteristic-two-support),
including its special-fibre propagation result. All conclusions
using that argument depend on those preprint results.

The key local calculation is that a rank-one matrix with four columns
and entry ideal \((2^a)\) costs \(2a\) in Wiles defect but gives **three**
relations divisible by \(2^a\) in the cotangent calculation. At 2 the
trace fixes \(a=1\) in the scalar case. At a completely split odd prime
we also use the change in congruence ideal on requiring newness.

## Statement

Let \(E/\mathbb Q\) have odd squarefree conductor \(N'\), image \(S_3\)
on \(V=E[2]\), and cubic two-division field \(K\) of **odd** discriminant
\(D\). Use \(P,Q,R,k,t,r,n_p,b,d,h_2\) of the split-prime theorem.
Thus \(P\) consists of the \(k\) bad primes of odd discriminant valuation.
At the remaining bad primes \(A=Q\cup R\) the residual Frobenius is a
transvection at the \(t\) primes of \(Q\) and trivial at the \(r\) primes
of \(R\). Put \(M=|D|=\prod_P p\), \(m_p=v_2(n_p)\) for \(p\in A\),
and \(\epsilon=1\) if 2 splits completely in \(K\), zero otherwise.
The [local calculation](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations)
gives \(k\ge1\) and good ordinary reduction, with unramified dyadic
image trivial or of order two. Thus \(\epsilon=1\) exactly for
\(D\equiv1\bmod8\).

Use full integral ordinary blocks, including the unit mark at two
and all tame marks. At \(p\in R\) put \(a(p)\) equal to the largest
\(a\) for which inertia is trivial and an arithmetic Frobenius is
\(a_p(E)I\) on \(E[2^a]\). Then \(1\le a(p)\le m_p\), by the
Tate inertia matrix. Write \(B\) for the integral image new at every
prime of \(A\), keeping both signs. For either this order or the full
order \(\mathcal T\), use the elliptic augmentation and write
\(e(C)=\dim_{\mathbb F_2}\Phi_C/2\Phi_C\),
\(\delta(C)=\ell\Phi_C-\ell\Psi_C\) as in the
[defect chain](HECKE_WATKINS_SCALAR_AT_TWO.md#allens-chain-with-a-defect).

**Theorem (Selmer divisibility from the minimal comparison).**

Throughout the stated odd-discriminant setting, using the FM
inputs below in the split imaginary case unless an independent
marked minimal comparison is known, one has
\[
 \delta(\mathcal T)=\delta(B)=2\epsilon+2\sum_{p\in R}a(p),\qquad
 \ell(2\Phi_B)\ \ge\ 3\sum_{p\in R}(a(p)-1).
 \tag{1}
\]
Put \(j=\#\{q\in Q:a_q(E)=-1\}\). Then
\[
 v_2(m_E)-\dim\operatorname{Sel}_2(E)
 \ \ge\ k-1+t+\sum_{q\in Q}m_q-j
                 +\sum_{p\in R}\big(m_p+a(p)-1\big)
 \ \ge\ \omega(N')-1 .
 \tag{2}
\]
In particular the strengthened inequality holds for arbitrary \(h_2\)
throughout this setting. All conclusions also follow directly
given the marked minimal isomorphism of
[P10](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex)
in the scalar case. For example the
[length-twelve comparison](HECKE_DEFORMATION_COMPARISON.md#a-minimal-comparison-with-one-unramified-plane-direction)
with cubic 2-class group \(C_2\) and the specified \(117\) or \(557\)
rows works without FM, also after any of these raises.
The hypotheses on the other
rows in that comparison are essential to this invocation.

When \(A=\varnothing,\ \epsilon=1\), one has more precisely
\[
 e(\mathcal T)=k+2+d+h_2,\qquad
 v_2(m_E)=k+d+h_2+\ell(2\Phi_{\mathcal T}).
 \tag{3}
\]
At prime conductor this proves both the cotangent prediction and
defect two for **either sign** of \(D\) in the scalar regime. The minimal
defect calculation holds at every \(\mathbb Z_2\)-point of the block.
At raised level a scalar prime contributes even in the full order.
Consequently localisation just at 2 would give the wrong answer there.

The [integral example at 17671](HECKE_WATKINS_SPLIT_PRIMES.md#the-elliptic-points-at-17671-and-26291)
has \(\delta(\mathcal T)=4\) with \(\ell(2\Phi_{\mathcal T})=1\)
on the first curve. This rules out using the relaxed minimal target
unchanged at raised level.

The results here are written internal arguments. Both finiteness
arguments below use pro-modularity with explicit local hypotheses. Neither the finite block calculations nor a
modularity statement for characteristic-zero points alone gives
finiteness.

## Defect of a determinantal presentation

[Böckle–Khare–Manning](sources/bockle-khare-manning-local-global-wiles-defect-2108.09729v2.pdf)
fix \(p>2\) in §1.5. Their Theorem 1.1 uses odd residual characteristic
and a finite-flat condition at \(p\). The useful model here is the
invariance under regular cuts in Theorem 3.29 and the additivity in
Proposition 3.30. We give a proof for the presentations needed here,
including at 2.

**Lemma (Changing the parameter cut).**

Start over \(O=\mathbb Z_2\) with independent generic two-by-four
matrices, impose all two-row minors within each matrix and allow
additional free variables. Complete at the origin. At an augmentation
suppose each matrix has rank one over the fraction field and its entries
generate \((2^{a_i})\), \(a_i\ge1\). Cut by as many equations in the
augmentation ideal as the relative dimension, giving a finite flat
order \(C\) with finite cotangent module at this point. Then
\[
 \delta(C)=2\sum_i a_i,\qquad
 \ell\Phi_C\ge e(C)+3\sum_i(a_i-1).
 \tag{4}
\]

*Proof.* We may extend \(O\) unramifiedly to have four distinct residue
scalars. Kernels of multiplication maps commute with flat base change
and lengths over the new DVR are unchanged. Each matrix ring is free
of rank four over five linear parameters. Indeed choose four lifts
\(b_i\) distinct modulo two, and write the columns as
\((x_i,b_ix_i+y_i)^t\). Kill the four \(y_i\) and \(\sum x_i\).
The resulting graded algebra has basis \(1,x_2,x_3,x_4\), with all
quadratic products zero. These elements generate over the parameter
ring by degree induction. In degree \(n\) the ring of minors has
basis the multiset of \(n\) columns together with the number of
upper entries. The minors interchange upper and lower choices and
substitution of a column as \(z_i(u,v)^t\) proves independence.
Thus its Hilbert series is
\(\sum(n+1)\binom{n+3}3 X^n=(1+3X)/(1-X)^5\), proving freeness
before and after completion. This proves the Cohen–Macaulay assertion
also for the product with free variables.

Here is a direct comparison of two cuts. Write the uncut ring as
\(R=S/I\), \(S=O[[X_1,\ldots,X_n]]\), translating variables to make
the augmentation \(X=0\). Let \(c\) be three times the number of
matrices, \(l=n-c\), and \(f_1,\ldots,f_l\) lifts of a cut.
They are regular on \(R\) since together with 2 they are parameters.
In each matrix use invertible row and column changes over \(O\) to
make the only nonzero point entry \(2^{a_i}\) in position \((1,1)\).
The differentials of the minors are then \(2^{a_i}\) times the
three bottom coordinates in columns 2 through 4, with the other
differentials zero. Let \(W\) be the wedge of all these **unscaled**
coordinates in the cotangent space of \(S\) over \(O\). In the
coordinate volume basis put
\[
             L_f=W\wedge df_1\wedge\cdots\wedge df_l .
\]
The Jacobian presentation gives \(L_f\ne0\) and
\(\ell\Phi_C=3\sum a_i+v_2(L_f)\). Dividing those three rows per
matrix by \(2^{a_i-1}\) leaves the binary rank unchanged. The
resulting square determinant has valuation at least its binary
corank, giving the second assertion of (4).

The congruence ideal is the image of
\[
 \operatorname{Tor}_n^S(C,O)\longrightarrow
 \operatorname{Tor}_n^S(O,O)=\bigwedge^n O^n
\]
induced by the augmentation. Indeed the Koszul complex on \(X\)
identifies its source with \(\operatorname{Ann}_C(X)\) and the map
with evaluation. Take a free resolution \(P_\bullet\) of \(R\) over
\(S\) of length \(c\), by regularity of \(S\) and the depth formula.
After tensoring with \(O\), top homology is free of rank one. It
is a submodule of a free module, and over the fraction field at the
point the \(c\) pivot minors are a regular sequence generating the
ideal there by elimination. In particular the top map induced by
\(R\to O\) has image \(uO W\) for a fixed nonzero \(u\). To see the
line, use the Koszul resolution on those pivot minors at the generic
point of the section. The comparison with the Koszul complex on
\(X\) takes the top generator to the wedge of their differentials.

Now \(P_\bullet\otimes_S K(f)\) resolves \(C\). A comparison to
\(K(X)\) is given by a lift \(P_\bullet\to K(X)\) of the augmentation,
a map \(K(f)\to K(X)\) expressing \(f\) in \(X\), and exterior
multiplication. After tensoring with \(O\) the Koszul complex on \(f\) has
zero differential and its comparison is given by the \(df_i\).
Thus the congruence ideal is \(uL_f O\). The difference of lengths
is independent of the cut.

For the convenient cut take \(b_1=0\) in the column coordinates
above, kill \(y_i\), and set \(\sum x_i=2^{a}\) for the matrix of
depth \(a\). Fix the free variables at their point values. In one
factor the relations are \(x_ix_j=0\) for \(i\ne j\) and
\(x_i^2=2^a x_i\), with augmentation at the first component.
The three augmentation generators have cotangent length \(3a\)
in total. The annihilator is \(O x_1\), of evaluation ideal
\(2^aO\). For the tensor product the cotangents add and annihilators
tensor, by successively taking kernels in free modules. This gives
(4), including the empty product. \(\square\)

## The two dyadic charts

At minimal level use the strict deformation problem of P10 with
cyclotomic determinant, tame inertia trace two, ramification confined
to \(2M\infty\), and the following marked framed condition at 2.
Use \(\tau,F\) over \(-1,2\) by reciprocity, \(\chi\) cyclotomic,
\(\alpha=1+T\) the unramified quotient value at \(F\), and set
\(H=\rho(\tau)-I,\ J=\rho(F)-\alpha I\).

For \(\epsilon=1\) use P10.1 exactly. The framed ring \(D_2\) has
the minors of \([H\ J]\) and traces \(-2,\alpha^{-1}-\alpha\).
It is flat Cohen–Macaulay of relative dimension four. We use both
the presentation and the identification with the marked crystalline
closure in the proof of P10.1. In characteristic zero its points
are crystalline of weights \(0,1\). At an integral rational point
the entry ideal is exactly \((2)\) by the first trace.

For \(\epsilon=0\) take the residual Frobenius upper unipotent with
upper entry 1. We describe explicitly the quotient used for \(D_2\)
in this case. It is smooth of relative dimension four. Only the
following marked condition is used, so no assertion about equality
of different integral flat deformation functors is necessary.

First in the **scalar** chart prescribe
\[
 H=\begin{pmatrix}-2&u\\0&0\end{pmatrix},\qquad
 J=\begin{pmatrix}\alpha^{-1}-\alpha&v\\0&0\end{pmatrix}
 \quad\text{over }\mathbb Z_2[[T,u,v]] .
\]
This gives a representation by P10.1. It is upper triangular with
diagonal \(\chi\psi^{-1},\psi\), where \(\psi(F)=\alpha\) is
unramified. Indeed after inverting 2 the \(-1\) line of \(\tau\)
is the first line and the ordered identities give both characters.
Torsion-freeness descends the identities. Each upper entry is
\(u f_g(T)+v h_g(T)\), linear in \(u,v\). Conjugating by
\(\operatorname{diag}(3,1)\) scales both variables by 3, and the
entries on \(\tau,F\) and the mark determine the representation.
Comparing homogeneous terms gives linearity. In particular these
formulas still define a continuous representation on putting
\(v=1+v'\) with \(v'\) a formal variable. The coefficient functions
are continuous by extraction from the universal formulas. The
group law for the upper entry is linear.

Use this last family conjugated by the lower unitriangular shear of
slope \(s_0\), over \(\mathbb Z_2[[T,u,v',s_0]]\). This is a framed
quotient. The second column of \(J\) recovers the slope by its ratio
of bottom to top, then undoing the shear recovers \(u,v\).
The chart is stable under strict changes of frame. In fact these
send its line to another line of this form. In triangular bases
the remaining changes are diagonal scalings and upper shears.
The formulas are linear and include all upper coboundaries, by
conjugating the diagonal family in the scalar chart. This proves
stability also on Artin rings. Every characteristic-zero point is
crystalline, since multiplying the two upper parameters by 2 gives
a scalar-chart point isomorphic after inverting 2. Conversely every
ordinary crystalline integral lift with this residue and unramified
quotient belongs to the chart. The saturated line reduces to the
unique invariant line, and scaling the upper entries by 2 puts the
lift in the scalar chart. There P10.1 determines it by the scaled
parameters, so cancellation gives the claim.

We record the binary tangent test. In an adapted frame write
\(\bar\rho(F)=1+N_0\) with \(N_0=E_{12}\). Over the dual numbers
with variable \(\xi\), it suffices that
\[
 \rho(i)=1+\xi\,c(i)N_0\quad(i\text{ in inertia}),\qquad
 \operatorname{tr}\rho(F)=0 ,
 \tag{5}
\]
where \(c\) on inertia is the restriction of a unit Kummer character
of \(\mathbb Q_2\) and the determinant is fixed. The mark can vary
freely. Here are details about the other group elements. On inertia
the upper entry of the \(v\)-family vanishes modulo 2 identically
in \(T\). Indeed conjugating the diagonal family to give parameters
\((-2,\alpha^{-1}-\alpha)\) gives upper entry \(\chi(i)-1\).
Reduce modulo 2 and cancel \(\alpha^{-1}-\alpha\) in
\(\mathbb F_2[[T]]\). At \(T=0\) the \(u\)-coefficient modulo 2 is
a unit character by the [finite flat test](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
on the scalar dual numbers. It takes value 1 at \(\tau\) and
therefore spans the unit restrictions to inertia. Finally the
determinant and trace of Frobenius force equal diagonal variations
and zero lower variation. The shear adjusts the common diagonal
variation for any given mark, and \(v'\) adjusts the upper entry.
Inertia and Frobenius determine the representation. This proves (5).

## Finiteness and the integral comparison

**Proposition (Minimal comparison outside the split imaginary case).**

For \(D>0\) or \(D\equiv5\bmod8\) the marked minimal map for the
above charts is an isomorphism. In both ranges of the theorem
\(\mathcal T_0\) is a parameter quotient over \(D_2\) with auxiliary
variables, integrally.

*Proof.* The [doubled form argument](HECKE_WATKINS_SPLIT_PRIMES.md#a-sign-on-forms-with-both-old-translates)
gives an ordinary characteristic-zero eigenform \(f_0\) of level
\(M\) lifting the system. All primes of \(M\) are forced new.
The map to the full integral Hecke order follows as in P10.1.
In particular absolute irreducibility gives matrix descent over
the trace order and the marks give all generators, with
\(T_2=\alpha+2/\alpha\). For the smooth chart the column ratio is
integral over the order itself since its denominator is a unit.
The chart identities can be checked on individual eigenpackets
and then hold over the order by torsion-freeness and reducedness.

**Counting equations integrally.** The
[variable-sign count](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/balanced-signs.tex)
is stated modulo two. For flatness we need the count over
\(\mathbb Z_2\). We spell out the change. Use \(S=\{2,\infty\}\cup P\),
\(L=\operatorname{ad}^0\bar\rho\),
\(\eta=\dim H^0(\mathbb Q,L^\vee(1))=1\), and \(g\) the kernel
dimension on restricting global \(Z^1(L)\) to the local groups
at \(S\). Use one global frame. Start over \(D_2\) with four variables
per tame place as in P10, first specifying
\[
 \rho(\tau_p)=I+E_{12},\qquad
 \rho(F_p)=\begin{pmatrix}p/U_p&*\\0&U_p\end{pmatrix}
\]
in the basis \(((\rho(\tau_p)-I)y,y)\) with \(y\) fixed. Two
variables give the first vector. Defer \(r_p=U_p^2-1\).
At infinity take \(2+d\) variables and impose the one real
hypersurface of P10 if \(d=1\). Add \(g\) relative variables.
The ambient relative dimension before the real equation is
\(l=4+4k+2+d+g\). Relative tangent generation suffices by complete
Nakayama. The mark is part of the prescribed local data.

After imposing the real equation test the kernel \(I\) of the
framed quotient on \(I/\mathfrak n I\), \(\mathfrak n\) the ambient
maximal ideal, by one-dimensional pushouts as in the cited proof.
One may first truncate high enough by Artin–Rees. In such a small
extension lift global matrices set-theoretically with **cyclotomic**
determinant. Their multiplication defect is an \(H^2(G_{\mathbb Q,S},L)\)
class. At two and infinity its restriction vanishes. At \(p\) the
prescribed local generator lifts give defect
\(p(U_p^{-2}-1)E_{12}=r_p E_{12}\) on the tame relation in the
small kernel, since that kernel is killed by \(\mathfrak n\).
Thus the reduction of the **error** is binary even in mixed
characteristic. The invariant in
\(L^\vee(1)=\operatorname{End}(V)/\mathbb F_2 I_2\) pairs to 1
with \(E_{12}\) at every transposition. For instance take the
class of an order-three matrix, whose conjugate by a transposition
differs by the identity. Its lower entry in the tame basis is 1.
The local invariant is the value on the relator by the same tame
central extension test as in the variable-sign count. Global
reciprocity now saves one equation, \(\sum r_p=0\) in
\(I/\mathfrak n I\).

On functionals killing the tame squares the two remaining tests are
the kernel on \(H^2\) and the cokernel on \(Z^1\) of restriction.
Indeed after killing the global obstruction one must match the
prescribed local representations. The mark is already specified,
and changes of relative variables in the small kernel cannot change
relations by relative minimality. The sum of test dimensions is
at most \(g+3(|S|-1)+\eta\) by the Euler characteristic and
Poitou–Tate calculation in the same proof (the real term occurs
on both sides). Killing the frame costs three equations. Hence the
bound is \(d+(k-1)+g+3(|S|-1)+1+3=l\). If the special fibre is
finite these equations together with 2 are parameters and form
a regular sequence, proving flatness. This already proves the
parameter assertion whenever the minimal isomorphism is assumed.

**Finiteness in the first range.** We use
[Allen, arXiv:1301.1113v2](sources/allen-ordinary-1301.1113v2.pdf),
especially §§4.1, 4.4. Compare the argument of
[Allen, Powers of 2 in the modular degree, Theorem 3.2](https://patrick-allen.github.io/research/watkins.pdf).
His Lemma 2.2 requires ramified residual image of order two and
does not apply at our dyadic place. We work directly with the
ordinary family over a specified field and the marked local charts.
It is enough to prove finiteness of the special fibre.

Choose distinct auxiliary primes \(u\equiv7,\ v\equiv1\bmod8\)
away from \(2M\), and take
\(F'=\mathbb Q(\sqrt2,\sqrt u,\sqrt v)\). This totally real
degree-eight extension is disjoint from the residual field since
it omits the unique quadratic subfield \(\mathbb Q(\sqrt D)\).
Every dyadic completion is \(\mathbb Q_2(\sqrt2,\sqrt{-1})\),
totally ramified of degree four. Every \(p\mid M\) is unramified in
\(F'\) with residue degree one or two, so the set \(\Sigma\) of
places above \(M\) has even cardinality. The residual image remains
\(S_3\) and the inducing extension is \(L'=F'(\sqrt D)\).

Check the two alternatives of Allen §4.4.

* For negative \(D\equiv5\bmod8\), the unramified quadratic dyadic
  field remains nonsplit over the totally ramified completions.
* For positive \(D\), \(L'\) is totally real multiquadratic. Its
  maximal abelian pro-two extension unramified outside any fixed
  finite set including 2 has zero anti-invariant rank over \(L'\).
  Indeed local units away from 2 and the class group give no rank.
  The product of dyadic unit groups tensored with \(\mathbb Q_2\)
  is the regular representation by logarithms and the normal basis
  theorem. For every nontrivial character a fundamental unit of
  its real quadratic field has nonzero logarithm (the kernel on
  local units is torsion), transforming by that character since
  its norm is a sign. Thus global units fill the entire nontrivial
  part. Class field theory gives the assertion and \(0<8-3\).

Use \(\psi=1\) in Allen's determinant convention. Enlarge the
coefficient DVR to contain the local embeddings, the eigenform
coefficients and all residual eigenvalues. The weight-two base
change of \(f_0\) is cuspidal by residual irreducibility on restriction
([Thorne, Lemma 7.1(1)](https://www.dpmms.cam.ac.uk/~jat58/version_over_F.pdf#page=39),
deducing soluble base change from Langlands). By local compatibility
it stays unramified off \(\Sigma\) at finite places and Steinberg
up to unramified twist at \(\Sigma\). At 2 it has the ordinary
stabilisation, since the unramified Satake unit stays a unit under
restriction. Take at \(\Sigma\) the unramified signs \(\gamma_w\)
of that form. The transfer to the definite algebra ramified at
\(\Sigma\) and all real places supplies the eigenform of §4.1.2
by Allen Proposition 2.1.10 and §§2.4.1–2. Its weight is parallel
two with zero determinant twist and its dyadic quotient characters
are unramified, so the torsion character \(\eta_v\) there is trivial.
The ideal is non-Eisenstein since even over the maximal abelian
extension the residual image contains the order-three subgroup.
Choose the auxiliary unramified places, including one inert in
\(L'/F'\), and the auxiliary neat level as in §§4.1.1–3.

By Allen Proposition 4.4.3 every prime of his ordinary global
ring of §4.1.6 (the image with fixed determinant, without auxiliary
ramification) comes from the ordinary Hecke algebra. Its surjection
therefore has nilpotent kernel. By Corollary 2.3.4 the Hecke algebra
is finite over the weight algebra of dyadic units. Thus imposing
the augmentation of those units and reducing modulo the coefficient
uniformiser gives an Artin ring, also on the deformation side.

We check that the restriction of our universal **special fibre**
with the dyadic quotient characters factors through this last
problem, after residue extension.

1. The dyadic character is the restricted unramified character of
   value \(\alpha\) on rational Frobenius. The local quotient of
   §1.4.3 is a scheme-theoretic image. On the integral framed
   charts the map kills its defining ideal, by Proposition 1.4.4
   on characteristic-zero points and their density. Indeed this
   is P10.1 for the scalar chart and a power series ring with a
   specified line for the other. We can therefore reduce this
   factorisation modulo two **before** any global flatness result.
2. At \(p\mid M\) inertia still contains the transvection.
   On the special fibre the sign squares to 1, but need not equal
   1. First quotient by all \(U_p-1\). The discarded ideal is
   nilpotent, so this suffices for finiteness. The fixed-sign tame
   chart over the integers with the sign of \(f_0\) is a power
   series ring by the displayed tame basis. Its restriction factors
   through Allen Proposition 1.5.4 with that restricted sign by
   density of its characteristic-zero points. Reduction gives
   exactly the required factorisation since both signs reduce to 1.
3. At infinity use the odd chart of P10 and Allen Proposition
   1.5.6. At all additional finite places the representation is
   unramified. With frames chosen, these local factorisations
   give the map out of the framed ring and hence out of its
   unframed image with the characters.

For clarity, let \(C\) be the resulting sign-fixed special fibre
over the enlarged residue field. Modulo the extended maximal ideal
of the Artin ring the representation on \(G_{F'}\) is conjugate
to its residual representation. After this conjugation, the
matrix of any \(g\in G_{\mathbb Q}\) differs from its residual
matrix by a scalar, since \(G_{F'}\) is normal and its residual
matrices span the full matrix algebra. The scalar squares to 1
by determinant and is constant on cosets. Also the mark is fixed,
since the dyadic residue degree is one. Thus the quotient of \(C\)
is finite dimensional. Indeed traces and the mark generate the
minimal ring by absolute irreducibility and the tame basis, and
only finitely many square-zero scalar shifts occur. Equivalently,
after passing to any reduced quotient all shifts vanish. The
extended maximal ideal is nilpotent, proving finiteness of \(C\),
then of the original special fibre. This proves the required
flatness by the integral count.

**Generic points and tangents.** Apply Allen Theorem 5.2.1 over
\(\mathbb Q\) with \(k=2,w_\tau=0,\phi=1\) in his notation
(so his \(w=2\)). The determinant is cyclotomic, the representation
odd, the dyadic quotient unramified, the residual representation
absolutely irreducible and \(f_0\) supplies the initial ordinary
form. The only possible inducing quadratic is \(\mathbb Q(\sqrt D)\),
which satisfies (5) of that theorem in the first range. Thus each
geometric generic point is modular. Crystallinity and the nontrivial
unipotent tame inertia give level exactly \(M\), trivial character
and weight two by local compatibility as in P10.2. The unit is
recovered in characteristic zero from
\(2\alpha=\operatorname{tr}((\rho(\tau)+I)\rho(F))\).

The generic tangent argument of P10.2 applies with one change to
the non-CM check. In detail the idempotent \((I-\rho(\tau))/2\)
cuts out the ordinary line also over characteristic-zero dual
numbers. The quotient and line as two-dimensional representations
over the coefficient field are unramified up to Tate twist.
For the Hom from quotient to line all four constituents are
\(\chi\psi_0^{-2}\) with \(\psi_0\) the specialised unramified
quotient. Here \(\psi_0(F)^2\ne1\) since \(a_2=\pm3\) violates
the Weil bound. Thus \(H^0,H^2\) vanish, and \(H^1_f\) and \(H^1\)
both have dimension four by the crystalline and Euler formulas
in P10.2. The extension is crystalline. At tame primes inertia
is constant up to conjugacy in the displayed basis. Hence the
tangent maps into the finite adjoint Selmer group, injectively
since the marks are recovered and the frame has been removed.
A CM representation would have potentially abelian image and
finite inertia away from 2, impossible at any prime of \(P\).
[Newton–Thorne, Theorem B(1)](https://arxiv.org/pdf/1912.11265#page=2)
therefore kills the tangent. The finite generic fibre is reduced,
all its points occur on the Hecke side, and flatness proves the
integral isomorphism. \(\square\)

## The split imaginary case and characteristic-two support

The CM nonsplitting hypothesis above fails after every base change
when \(D<0,\ D\equiv1\bmod8\). Here is a different finiteness
argument. It uses results of the October 2026 preprint
[OpenAI, *Fontaine–Mazur modularity at the prime 2*](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf),
abbreviated FM, in particular Propositions 4.1–2 and
Theorem 5.1. We take those results as inputs. We have not
independently verified the preprint's patching argument.

The following distinction matters. FM Theorem 1.1 gives modularity
of characteristic-zero points. Its Theorem 7.1 on families through
such a point does not directly apply to a possible vertical
component. We use **localized propagation** at successive intersections.
For another approach to the ordinary step see
[Dieulefait, Proposition 8.8](https://hexagonmath.org/pdf/2611.00067v1#page=18).
That proposition uses generic residual blocks. Here the local
semisimplification is scalar. We will use the two distinct
**generic** Frobenius roots on the putative characteristic-two
curve, with trivial inertia on the characters.

**Proposition (Finiteness at split imaginary discriminant).**

In the remaining case \(D<0,\ D\equiv1\bmod8\), the special
fibre of the minimal ring is finite using the stated FM inputs.
With FM Theorem 1.1 the marked minimal integral comparison follows.

*Proof.* Suppose the special fibre has positive dimension. Pass to
a one-dimensional domain quotient and normalize to \(k[[z]]\),
enlarging the finite residue field \(k\) as needed. The global trace
cannot be constant. Indeed absolute irreducibility makes the
representation determined up to conjugacy by its trace (lift a
matrix basis and use the nondegenerate trace pairing). The tame
marks are determined, and the dyadic mark satisfies the monic
Frobenius equation. A constant trace would leave only constant
generators of the domain. At 2 the trace is the sum of an
unramified character of value \(\alpha\) and its inverse, by the
marked identities. In particular its Frobenius trace is
\(s=\alpha+\alpha^{-1}\).

**Getting into completed forms.** Use the actual representation on
\(V_2(E)\) for the residual data, determinant and seed of FM §§2,
6 and 7. It is odd, regular crystalline at 2, irreducible by its
residue, and modular. It is not virtually solvable. Indeed tame
multiplicative inertia contains a nontrivial unipotent of infinite
order. A solvable connected algebraic monodromy group containing
such a unipotent would have a unique invariant line, hence a
globally invariant line by normality. Include all bad primes of
the curve in the allowed set. Use the cyclic totally real field
\(F_0\) of FM §6.1, split at two and totally ramified at one new
odd prime. The allowed odd primes are inert, so their number \(u\)
does not grow with \(d=[F_0:\mathbb Q]\). Take \(d>u+1\). The field
is disjoint from the residual field. Forget our local marks.
Base change and transfer as in FM §7.4 give a completed
Hecke summand. Its components have special-fibre dimension
at least \(2d\) by the [tree calculation](HECKE_WATKINS_TAME_TWO.md#the-size-of-a-hecke-component).
Here the central character is \(\varepsilon^2\), obtained by
multiplying the weight-two form by \(\varepsilon\) of reduced
norm. Reduction and the simple blocks are unchanged. Fixing
the residual Frobenius trace at each allowed odd place leaves
\(2d-u>d\). The [curve test](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
using any one allowed odd prime gives a supported curve
with non-virtually-solvable generic image and finite images at
the allowed odd places.

Here is the unmarked argument of
[Lemma 11.1](../../unpublished/watkins/main.tex) in brief.
Use the unrestricted fixed-determinant framed representation
scheme in characteristic two. Its residual fibre is a single
conjugacy orbit, so the two curves can be framed at the same
residual point. In the completion each real place contributes
two variables net of equations. The global count relative to
the real places contributes at least three more. Restriction
on \(H^2\) is onto since an omitted dyadic summand surjects
onto the dual of the global invariants by local duality. By [connectedness](https://stacks.math.columbia.edu/tag/0ECR),
components can be joined through intersections of dimension at
least \(2d+2\). Every representation here is absolutely
irreducible by the residue. Contract to the finite-type scheme
before forgetting the frame. The trace image loses at most
three dimensions, leaving at least \(2d-1-u>d\) after cutting
the odd Frobenius traces. Thus we can choose another such curve
in the closed trace image of each intersection. FM Theorem 5.1
applied first to the component containing the seed and then to
each successive closed irreducible trace image gives potential
pro-modularity throughout. Contraction of minimal primes along
completion gives the component images on the original scheme.

Apply this to the given characteristic-two family restricted to
\(F_0\), which defines a point of the same framed scheme over
\(k[[z]]\). Thus after another totally real solvable extension
our trace belongs to the support of completed definite forms at
one fixed tame level. We can take a Galois closure \(F\) over
\(\mathbb Q\) by FM Lemma 4.6, still split completely at 2.
Restriction cannot make all traces constant. For \(g\in G_\mathbb Q\)
and \(n=[F:\mathbb Q]\) the trace of \(g^n\) is a monic polynomial
in the trace of \(g\) with constant coefficients, by the determinant.
At each place above 2 the local trace is the same one as over
\(\mathbb Q_2\). The normalization twist in FM is trivial modulo
two. If \(s=0\) all these local pseudorepresentations are constant,
and FM Proposition 4.2 (finiteness over the local pseudo-base)
makes all restricted traces constant. Consequently \(s\ne0\),
of positive valuation. We must rule out exactly this last case.

**The scalar block after inverting \(s\).** Write \(R_v\) for the
local central pseudodeformation base at \(v\mid2\) in FM
Proposition 4.2, and \(E_v=\operatorname{End}(P_v)\) for the
endomorphism ring of its compact projective generator. Here and
below \(E_v\) denotes an algebra, not the elliptic curve. We use
[Paškūnas–Tung, arXiv:2104.08948v2](https://arxiv.org/pdf/2104.08948v2),
abbreviated PT. By PT §4.1, case (vi), the simples on the smooth
side are the trivial representation and Steinberg. Let \(e_v\)
be the idempotent for the projective cover of the dual of Steinberg.
By PT Proposition 4.18 and Theorem 6.3 the opposite of the corner
\(e_v E_v e_v\) is a quotient of the universal Cayley–Hamilton
algebra with its given central action. We need only the surjection.

Map \(R_v\) to \(k[[S]]\) by the unramified determinant-one
pseudorepresentation of Frobenius trace \(S\). It exists by
taking the sum of the unramified characters with values \(1+X\)
and \((1+X)^{-1}\), where
\[
             S=(1+X)+(1+X)^{-1}=X^2/(1+X).
\]
Their symmetric functions lie in \(k[[S]]\), first on integral
powers and then by continuity. The extension \(k[[S]]\to k[[X]]\)
is free quadratic by the Eisenstein equation
\(X^2+SX+S=0\), separable on fraction fields. The given curve
uses the injection \(S\mapsto s\) into \(k[[z]]\).

Over \(k((S))\) the idempotent \(e_v\) is full. To see this,
modulo the coefficient uniformiser the quotient of \(E_v\) by
\(E_v e_v E_v\) is finite-dimensional over \(k\). Every finite
quotient of its regular right module corresponds to a compact
object with only trivial composition factors. Such an object is
trivial on \(\mathrm{SL}_2(\mathbb Q_2)\) by PT §4.2, or by
perfectness and the unipotent filtration. Its central character
is trivial, so it factors by determinant through the finite group
\(\mathbb Q_2^\times/\mathbb Q_2^{\times2}\). The cosocle
multiplicity is at most one by cyclicity and the basic projective
generator. Nakayama over this finite group algebra bounds the
length by its order. Taking inverse limits gives the assertion.
The ideal is closed by module finiteness over \(R_v\) (PT Corollary
6.4). The local maximal ideal therefore acts nilpotently on the
quotient, which disappears after inverting \(S\).

Over \(K_X=k((X))\) the corner has at most two simple modules.
Indeed Frobenius \(f\) has distinct roots \(a=1+X,b=a^{-1}\).
In the Cayley–Hamilton algebra its two spectral idempotents
\(e_i\) satisfy
\[
                  e_i g e_i=\chi_i(g)e_i
\]
for each local group element \(g\), where \(\chi_i\) has the
corresponding Frobenius value. To verify this, use
\(g+g^{-1}=T(g)\) and \(fg+g^{-1}f^{-1}=T(fg)\) with \(T\) the
specialised trace. Sandwich between \(e_i\)'s and solve using
\(a-b\ne0\). Hence \(e_i g e_j h e_i=0\) for \(i\ne j\) by
multiplicativity of \(\chi_i\). The off-diagonal spaces give a
square-zero ideal and the diagonal quotient is a quotient of
\(K_X\times K_X\). These identities suffice on group elements
since the finite algebra is spanned by them, by compact Nakayama
before base change. They hold for the opposite algebra as well.

**Realising both simples.** Put \(B_X=k[[X]]\). Take the smooth
unnormalised principal series \(I_X\) over \(K_X/B_X\), with
unramified inducing characters of values \(1+X,(1+X)^{-1}\).
This means smooth functions with values in that discrete module,
the characters acting by multiplication. It is the union for the
coefficient submodules killed by \(X^n\). Let \(H_X\) be its
compact dual. For the projective-generator functor \(m_v\) of
PT §4.1 the module \(m_v(H_X)\) is free of rank two over \(B_X\),
with \(e_v\) part free of rank one. Indeed multiplication by \(X\)
on the smooth side is surjective by the compact picture on
\(\mathrm{GL}_2(\mathbb Z_2)\). Its kernel is the induction of
the trivial pair with constituents \(1,\mathrm{Sp}\) once each.
Apply exactness and compact Nakayama to the dual.

Here are details verifying the central action on this entire
torsion family. Lift \(B_X\) to \(\mathcal O[[X]]\), with
\(\mathcal O\) the coefficient DVR, and use the unramified
character \(\lambda\) of value \(1+X\) paired with
\(\psi_v\lambda^{-1}\), where \(\psi_v\) is the central character
of completed forms. Use the discrete continuous dual of this
coefficient ring as values and dualize the induction as before.
Formation of this compact module commutes with coefficient
quotients. In the compact picture the unit characters are fixed,
and functions are freely specified on local sections of the
projective line (use the two disjoint compact open disks).
Equivalently, on the discrete side taking the submodule killed
by a coefficient ideal just restricts values to its annihilator.
The projective-generator functor commutes with these quotients
by exactness and finite generation of the ideals. The resulting
module is free of rank two over \(\mathcal O[[X]]\). Reduction
modulo the uniformiser is the free module just computed and the
uniformiser acts injectively before reduction, so lifting the
basis suffices.

Specialize \(X\) at sufficiently small nonzero elements of
\(\mathcal O\). The dual lattice gives the continuous unitary
induction on inverting 2. Discard the finitely many values
where the two inducing characters agree, testing at Frobenius.
The proof of PT Proposition 6.9(1) gives absolute irreducibility.
Its parameters are \(\psi_1=\lambda\) and
\(\psi_2=\psi_v\lambda^{-1}\chi\), since the second inducing
character is \(\psi_2\chi^{-1}\). Thus the central trace is
\(\psi_1+\psi_2\) in the geometric reciprocity convention.
The equality holds on the lattice by torsion-freeness,
and on the family by the power series identity principle, since
these specialisations accumulate at zero. Reduction gives exactly
the map from \(R_v\) above, independently of the Frobenius
convention.

The rank-one corner thus gives a character of the specialised
corner algebra. Its Frobenius value must be one of \(a,b\).
Replacing \(X\) by \((1+X)^{-1}-1\) preserves the central map
and exchanges these roots. Hence **both** simple modules occur.
Over \(K_X\) each full module obtained this way is simple by
fullness of the idempotent and the equivalence with its corner.

**Excluding a curve by admissibility.** Put \(R=\widehat\otimes_v R_v\)
and \(E_{\rm loc}=\widehat\otimes_v E_v\), over the coefficient
DVR for \(v\mid2\). Use FM Proposition 4.2 with compact completed
forms \(M_F\) and \(L=m(M_F)\) for the product generator. Its
faithfulness and finiteness over the completed Hecke summand
give a nonzero fibre at the prime of our restricted curve by
Nakayama. Consequently \(L\otimes_R K_X\ne0\) for the common
unramified central map. Indeed the central map into \(k((z))\)
factors through \(K_X\) via \(X\mapsto\alpha-1\).
Over \(K_X\) the specialised product algebra is the tensor
product of the corresponding finite algebras, by module finiteness.
All its simples are the exterior tensor products just obtained.
One can pass to the full product corner, where the sum of the
off-diagonal ideals is nilpotent with split diagonal quotient.

Choose a simple quotient. Realise its factors with the appropriate
choice of \(X\) or \((1+X)^{-1}-1\) at each place. The lattice
given by their tensor product over \(B_X\) is \(m(H)\), where
\(H\) is the dual of the product induction on the single value
module \(K_X/B_X\) with these choices. To see the product assertion,
start with the exterior completed tensor of the compact factors
with independent variables. The generator functor tensors there
by the finite-length equivalences and inverse limits (FM
Proposition 4.2, product category). For external products one
can check this on simple tensors, then use exactness over \(k\)
and filtrations. Quotient by the differences of the coefficient
variables to make the value parameter common. On the smooth side
this takes functions with values in the annihilator of those
differences, the dual of \(B_X\), as claimed. The generator
functor again commutes with the quotient.

Clearing a power of \(X\) on finitely many generators now gives a
nonzero continuous \(E_{\rm loc}\)-linear map \(L\to m(H)\).
Continuity follows from finiteness over the complete local
base \(R\), since \(B_X\) is finite over its image. By the
compact equivalence and duality there is a nonzero equivariant
map from the product induction into the smooth torsion forms.

This is impossible. The product induction is generated as a smooth
representation by the functions on the product of the standard
Iwahori disks with arbitrary value in \(K_X/B_X\). Indeed translates
give functions on all product disks, by translations, dilation
and inversion on the projective line. In the affine coordinate a
disk is obtained by an upper or lower triangular translation and
dilation in the corresponding unipotent chart, with a constant
invertible multiplier on the values. The inducing characters
are trivial on units. Subdivision gives all locally constant
functions in the compact picture. These generating vectors are
fixed by the product of the Iwahoris and divisible within that
subspace by every power of the local central Frobenius trace
\(S=X^2/(1+X)\). Their images are in a finite-dimensional space
by admissibility (FM Proposition 4.1), since they are killed by
the coefficient uniformiser. The central trace acts nilpotently
on this space. For instance its dual is a finite-dimensional
quotient of the corresponding compact coinvariants in the residual
block, and the trace lies in the maximal ideal of the local
pseudo-base. Thus every generator maps to zero. This contradiction
proves finiteness.

The integral equation count now gives flatness. At each geometric
generic point FM Theorem 1.1 applies by oddness, absolute
irreducibility, finite ramification and crystallinity of distinct
weights \(0,1\). These weights fix the Tate normalization to weight
two. The level, tangent and reducedness arguments above are
unchanged. This proves the claimed comparison. \(\square\)

## Lifting the comparison and measuring the defect

We detail the passage to the raised level because the dyadic
transvection chart changes the type at the base. Use the
[local factors](HECKE_SCALAR_RAISES.md#the-local-factor-with-the-frobenius-root)
\(L_p\) with old quotient \(O_p\), new quotient \(S_p\),
inertia-difference ideal \(I_p\), and \(\delta_p=U_p^2-1\).
In particular \(S_p=L_p/(\delta_p)\) and
\[
 0\longrightarrow O_p\xrightarrow{\delta_p}L_p\longrightarrow S_p
 \longrightarrow0 .
\]
They are flat Cohen–Macaulay of relative dimension three.
Both \(L_p,O_p\) have type one. At \(Q\), \(S_p\) is a power series
extension of the sign ring. At \(R\), it has the independent sign
and minors of \([P_p\ M_p]\) with traces \(0,p-1\), where \(P_p\)
is a tame generator minus one and \(M_p=U_p^{-1}\rho(F_p)-I\).

Use [lifting parameters from the old quotient](HECKE_SCALAR_RAISES.md#lifting-parameters-from-the-old-quotient)
and [changing several conditions](HECKE_SCALAR_RAISES.md#changing-several-conditions).
Here is the argument with the base type left variable.

* In one frame start with \(C_0=D_2[[w_1,\dots,w_s]]\) of the
  minimal presentation and tensor with the \(L_p\) over \(\mathbb Z_2\),
  completing throughout. This maps onto the global marked problem
  and then the full order. The latter map uses the same matrix
  descent as above, characteristic-zero local identities on the
  packets, and the tame marks on both old translates. Modulo the
  inertia ideals the problem is exactly the minimal one with the
  old monic quadratic roots freely adjoined. Thus one can lift the
  frame and \(w_i\) from the old quotient. Relative tangent generation
  follows since the added inertia entries already belong to the
  displayed factors.
* Modulo two lift the parameters of the all-old quotient to the
  global kernel. There are exactly as many as the dimension of
  the ambient special fibre, since each \(O_p\) has three free
  Frobenius variables to identify with the lower representation
  and one monic quadratic root. Perturb the tuple by elements of
  the maximal ideal times the kernel to the **Hecke** fibre to
  obtain parameters, by successive prime avoidance as in the
  cited argument. This is possible since the latter kernel contains
  a power of the maximal ideal. The old images still generate
  by Nakayama.
* Multiplication by \(\prod_A\delta_p\) injects the old ambient
  product into the full one, with cokernel filtered by products
  with one new factor. All nonzero terms are Cohen–Macaulay of
  the same dimension, so this injection survives the parameter
  cut. The composite to the Hecke fibre is injective by successive
  applications of the [integral new quotient lemma](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
  on full orders with the other old quadratic bases retained.
  Both cut ambient rings have the same type, that of \(D_2\),
  equal to three or one. Indeed type multiplies on the finite
  parameter fibres and is preserved by regular cuts. Thus the
  injected old socle fills the entire full socle, forcing the
  surjection to the Hecke fibre to be an isomorphism. Undo the
  perturbation by Nakayama. This proves the comparison modulo two
  and then integrally by flatness of the Hecke order.
* Lift the common equations integrally. Replacing any subset of
  \(L_p\) by \(S_p\) gives the corresponding integral new image
  with these same equations. Indeed the quotient is finite, so
  the equations together with two are parameters. This gives
  flatness and the generic action identifies the image.

In particular the [nonprincipal cut proof](HECKE_WATKINS_SPLIT_PRIMES.md#the-exact-formula)
of (7) there applies without a change of type assumption on the
dyadic factor. It uses freeness over a parameter ring at two,
the Gorenstein property of each **full tame** factor and regularity
of the common equations on the cokernel of the inertia-entry map.
In particular after any preceding new cuts the annihilator of
the remaining inertia ideal at \(p\in A\) is \((U_p^2-1)\) modulo
every \(2^a\), since the common equations and \(2^a\) are regular
on that cokernel. Hence
\[
 v_2(m_E)=\ell\Psi_{\mathcal T}=\ell\Psi_B+\sum_{p\in A}m_p .
 \tag{6}
\]

Apply (4) to \(B\). Restore the eliminated trace coordinates,
imposing the two prescribed traces per matrix as part of the cut.
The sign equations, the remaining smooth variables and the global
equations give exactly the required number of parameters by the
dimensions above. At \(R\) the entry ideal of the matrix pair is
\((2^{a(p)})\) by its definition and the marked Tate representation.
It has rank one since inertia is nontrivial in characteristic zero.
At scalar 2 the depth is one. The finite cotangent condition holds
by the isolated elliptic factor. This proves (1) for \(B\).

For the full order the cotangent length also changes by
\(\sum_A m_p\). At \(Q\) the sign equation in the new presentation
is replaced by \(h_p\delta_p\) in the full one, with \(h_p\) an
inertia generator. At \(R\) keep the full trace \(p/U_p^2-1\)
in both presentations. The additional full equations are the
entries of \(\delta_p P_p\) instead of \(\delta_p\).
At the point their differentials span \(2^{m_p}O\,d\delta_p\)
in both cases. This scales the sign row by \(2^{m_p}\).
No determinant can avoid that row. Indeed the minor differentials
per matrix are generated by three rows by the pivot calculation
of (4), also after substitution. Including the signs and global
equations gives a square presentation of full rational rank for
\(B\). One may take these same rows in the full order before
scaling the signs. The length change follows by the determinant.
Together with (6) this proves (1) for \(\mathcal T\).

## From descent to cotangent length

Write \(S_E=\operatorname{Sel}_2(E)\) using square-norm classes
as in the [exact local equations](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations).
At \(Q\) impose \(w_q=0\) in addition to those equations.
At 2 if \(\epsilon=0\), impose that the connected coordinate is
a square, removing at most the unramified bit. Denote the resulting
space by \(S'\) and put \(c=\dim S_E-\dim S'\). Then
\[
 c\le j+1-\epsilon .
 \tag{7}
\]
Indeed at \(Q\) equation (3) there already gives \(w_q=0\) for
split multiplicative reduction. For nonsplit reduction with
\(4\mid n_q\) it gives only \(z_q=0\), leaving \(w_q\)
unrestricted. For the other nonsplit primes it gives \(w_q=z_q\).
Thus all nonsplit primes of \(Q\) are included in \(j\).

**Lemma (Tangent directions surviving newness).**

With the comparisons above,
\[
                 e(B)\ \ge\ \dim S'+k+\epsilon+t+2r .
 \tag{8}
\]

*Proof.* There is an \(S_3\)-equivariant linear section
\[
 V\longrightarrow\operatorname{ad}^0\bar\rho,\qquad
 v\mapsto N_v+I_2\quad(v\ne0),\qquad 0\mapsto0,
 \quad N_v(x)=\langle x,v\rangle v .
\]
Indeed the three nonzero \(N_v\) sum to \(I_2\) by inspection in
a symplectic basis. The quotient by the scalar line is \(V\).
Lift a cocycle for a class of \(S'\) by this section, allowing an
additional scalar quadratic character. Write the resulting lift
as \((1+\xi Z)\bar\rho\). Its determinant is fixed.

At \(P\) the plane class is unramified, so on inertia one can
first subtract a coboundary. A scalar inertia variation has trace
zero after multiplication by the transvection, so all tame trace
conditions hold. The tame mark is determined there. At \(R\)
there is no linear condition beyond determinant and the sign,
since both matrices vanish residually. At \(q\in Q\), use the
basis with \(N_v=E_{12}\) for the toric point \(v\). The inertia
value of the plane cocycle is \(z_qv\). Set the scalar inertia
bit equal to \(z_q\), making the matrix variation \(z_q N_v\).
The trace variation at Frobenius is the lower left entry of
\(Z(F_q)\), which is precisely its pairing in the plane with \(v\),
namely \(w_q\). This is zero. These conditions suffice. In the
transvection chart the basis \(e,F_qe\) is cyclic, the trace
must be \(U_q+q/U_q\) and inertia varies by an arbitrary multiple
of the nilpotent with this fixed line. The mark is free at first
order since the derivative of the trace in \(U_q\) is zero
modulo two. The same mark freedom at \(R\) follows from the minors.

At scalar 2 the entries of the plane cocycle are unit characters
by descent. These and any scalar unit character are allowed,
with arbitrary mark, by P10.1 or the finite flat test and the
ordered identities. At nonscalar 2 let \(v\) be the connected
point. The pairing with \(v\) vanishes on the whole decomposition
group by the extra square condition. It is an actual character
since \(v\) is fixed. The cocycle thus takes values in
\(\langle v\rangle\), say \(\theta v\), for a quadratic character
\(\theta\). Its restriction to the unramified quadratic extension
is a unit character by the other two coordinates of descent, hence
\(\theta\) itself has even valuation. Choose the scalar inertia
bit at 2 to cancel the scalar part of the section on inertia.
Now (5) holds, including the Frobenius trace condition.

These scalar prescriptions are simultaneous. Use the characters
of \(q\) for the prescribed bits at \(Q\), with the character of
\(-1\) correcting the dyadic inertia bit if needed. The remaining
scalar choices have dimension \(k+r+\epsilon\), from the primes
in \(P\cup R\) and the sign at infinity, subject to one dyadic
unit restriction if \(\epsilon=0\). There is no extra real
restriction on an actual binary cocycle. Modulo strict conjugacy
at most one dimension is lost. Trace-zero coboundaries have
already been divided out by taking plane cohomology and scalar
characters, and all matrices modulo trace-zero matrices have
dimension one. Finally add \(1+t+r\) independent pure marks at
2 and \(A\). They are invariant under conjugation. This proves
(8). \(\square\)

Combining (1), (6) and (8) gives the sharper version of (2) with
\(k-1-j\) replaced by \(k-\epsilon-c\). Equation (7) proves (2)
since \(m_q\ge1,\ j\le t\), and \(m_p+a(p)-1\ge1\) at \(R\).
For (3) the minimal scalar tangent count of
[Volume I, paper 2, P13](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P13.tex)
gives \(k+2+d+h_2\). Equivalently use the argument of (8) with
all even-valuation square-norm classes (dimension \(1+d+h_2\))
and no real or connected-coordinate cut, then the
[cubic row upper bound](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex).
Subtracting defect two gives (3). This finishes the theorem.

## Which class directions are needed

The following calculation works throughout the odd-discriminant
setting, independently of any deformation comparison. It gives
two different ranks, the surviving class rank and the cost of the
extra trace tests.

**Proposition (Class directions modulo unit corrections).**

Let \(W\) be the all-even square-norm space, \(U\) its unit
subspace. Then \(W/U=\mathrm{Cl}(K)[2]\). In the standard ideal
sequence one can correct the norm sign by \(-1\), so
\(\dim U=1+d\). For the non-forced parity bits in (3) of the
[local equations](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations)
let
\[
 Z=\ker\left(\mathbb F_2^{t+r-b}\longrightarrow\mathrm{Cl}(K)/2,
             \quad e_p\mapsto[(p)/\mathfrak t_p]\right).
\]
Each vector of \(Z\) lifts to a square-norm class. Multiply its
ideal by the square of a fractional ideal to make it principal.
Its absolute norm is a square, and \(-1\) corrects the sign.
Choose a linear lift of \(Z\) to this space and a
linear lift of \(\mathrm{Cl}(K)[2]\) to \(W\). Form the local matrix
\([L_U\ L_C\ L_Z]\) on these columns. Its rows are the connected
test, the real test if applicable, and the remaining unit equations
of (3). Put
\[
 \begin{split}
 u_0&=1+d-\operatorname{rank}L_U,\\
 h_0&=h_2-\operatorname{rank}[L_U\ L_C]+\operatorname{rank}L_U,\\
 z_0&=\dim Z-\operatorname{rank}[L_U\ L_C\ L_Z]
                         +\operatorname{rank}[L_U\ L_C].
 \end{split}
\]
Then \(\dim S_E=u_0+h_0+z_0\). More precisely the class directions
in \(S_E\cap W\) are exactly
\[
 \ker\big(\mathrm{Cl}(K)[2]\xrightarrow{L_C}
                   \operatorname{coker}L_U\big).
\]
Indeed filter the nullspace first by units and then by zero
valuation bits. A vector at either later step lifts exactly when
its local column can be cancelled by preceding columns. This
proves the formulas and independence of the lifts. There is no
canonical projection of classes with nonzero parity to
\(\mathrm{Cl}(K)[2]\). Appending the rows defining \(S'\) to the
whole matrix increases its rank by exactly \(c\).

Write \(G=k+d+r+\sum_Q(1+m_q)\) for the previously proved universal
lower bound and \(g_E=v_2(m_E)-G\). The exact amount still required
from \(g_E\) is
\[
 \max(0,h_0-(G-u_0-z_0)).
\]
Here \(G-u_0-z_0\ge0\). For example in the length-twelve family
at minimal level the nonunit column \(a\) has all three dyadic
inertia bits zero, and positive norm after choosing the square-norm
representative (the norm is \(1\bmod4\) up to squares). There is
no real test. It survives for **every** connected place, so
\(h_0=1\). The norm-corrected unit \(-\eta\) has bits \(110\).
Thus the Selmer dimension is two exactly at the third connected
place, and one otherwise. Formula (3) gives at least two in
either case, whereas \(G=1\).

## Remaining questions

At a minimal scalar block put \(e_*=k+2+d+h_2\). Without any
comparison, the exact identity
\[
 v_2(m_E)-(e_*-2)
 =2+\ell(2\Phi_{\mathcal T})-\delta(\mathcal T)
                    -(e_*-e(\mathcal T))
\]
gives the relaxed target \(\delta\le2+\ell(2\Phi)\) under the
cotangent prediction. For the Selmer inequality alone one may
also add \(e_*-2-\dim S_E\) to the allowable defect. The relaxed
bound itself requires a modular input since
\(\delta-\ell(2\Phi)=e(\mathcal T)-v_2(m_E)\) identically.

For negative \(D\equiv1\bmod8\) every dyadic place of every
base change still splits in the inducing quadratic algebra.
Allen §4.4 and Theorem 5.2.1 do not supply the two needed steps.
The general argument here uses FM. An independent proof in this
range could instead establish finiteness of the minimal special
fibre and detect its three socle classes on forms as in P10.1.

Odd squarefree conductor alone also permits even cubic discriminant.
The [ramified calculation](HECKE_WATKINS_RAMIFIED_TWO.md#statement)
uses different dyadic charts and proves the same degree bound in
both remaining cases, again using FM.
