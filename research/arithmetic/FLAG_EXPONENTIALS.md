# Exponentials of mixed Hodge flags and nomes of a fixed elliptic curve

Write \(k=\overline{\mathbf Q}\), \(T=2\pi i\), and let \(\mathcal P\)
be the ring of ordinary Kontsevich–Zagier periods. Put
\[
 \mathcal P^*=\mathcal P[T^{-1}],\qquad
 \mathcal F=\operatorname{Frac}(\mathcal P),\qquad F=\overline{\mathcal F}.
\]
All algebraic closures are inside \(\mathbf C\). Transcendence degrees
of tuples over \(\mathcal F\) and \(F\) agree since the base extension
is algebraic.

**Theorem FE1 (one curve and one point, conditional on M and S).**
Let \(E/k\) be non-CM and \(P\in E(k)\) non-torsion. In one
uniformization take an oriented period basis \((\omega_1,\omega_2)\)
and any fixed elliptic logarithm \(z_P\). Set
\(\tau=\omega_2/\omega_1\in\mathfrak H\) and \(\lambda=z_P/\omega_1\).
The indexed family below is algebraically independent over \(F\).
\[
 \boxed{\quad q_n=\exp\!\left(\frac{-T}{\tau+n}\right),\qquad
             u_n=\exp\!\left(\frac{T\lambda}{\tau+n}\right)
                 \qquad(n\in\mathbf Z).\quad}                       \tag{1}
\]
Indeed, the basis \((\omega_2+n\omega_1,-\omega_1)\) has ratio
\(-1/(\tau+n)\) and the same lattice. Thus \(q_n\) is a nome with
\(j(-1/(\tau+n))=j(E)\), and \(u_n\) is a multiplicative representative
of \(P\) in \(\mathbf C^\times/q_n^{\mathbf Z}\). The second assertion
uses the map \(z\mapsto\exp(Tz/(\omega_2+n\omega_1))\).

## Assumptions and the two families

* **(M)** Use the [comparison hypothesis of MF1–MF4](MIXED_HODGE_FLAGS.md#comparison-hypothesis-and-scope).
  For full relative cohomology of an algebraic pair over \(k\) with
  \(\mathbf Q(1)\) adjoined, the \(k\)-locus of Betti to de Rham
  comparison \(c\) in the isomorphism scheme becomes \(c\,G_{\mathbf C}\)
  for its Betti Mumford–Tate group \(G\). This includes finite disjoint
  unions with arbitrary auxiliary pairs. This is the orbit assertion of
  [Goel, Theorem 5.2(4)](https://hexagonmath.org/pdf/2612.01785v1#page=20).
* **(S)** Retain all the external hypotheses of
  [Long–Le Blanc, *A relative Schanuel theorem over fields of periods*,
  Theorem 8.2, pp. 19–20](https://hexagonmath.org/pdf/2612.01535v1#page=19).
  These are their [§2(i)–(ii)](https://hexagonmath.org/pdf/2612.01535v1#page=3)
  (sheet and packet estimates, comparison of filtrations, actual orbit
  estimate, flag calculus and mean order bound with the stated presentation
  and uniformity conditions), their [28, Theorem 7.3] on period orbits
  and [29, Lemma 3.1] on the Kummer image. Their references [28] and
  [29] use the December 11, 2026 editions of *Monodromy and algebraic
  relations among periods* and *Schanuel's conjecture*, respectively.
  The external comparison and arithmetic inputs remain assumed here.

Write
\[
 \mathcal L=\{\ell\in\mathbf C:\exp(\ell)\in k^\times\}.
\]
All branches are included. This is a rational vector space since \(k\)
is algebraically closed. For a finite tuple \(z\), put \(y_i=\exp z_i\).
Theorem 8.2 under (S) gives
\[
 \operatorname{trdeg}_F F(y_1,\ldots,y_s)
 =\dim_{\mathbf Q}\langle z_i+\mathcal L\rangle_{i=1}^s
 \quad\text{if each }z_i\text{ is algebraic over } F(y_1,\ldots,y_s).
                                                                    \tag{2}
\]
Here \(F\) is their \(F_{\rm KZ}\). All our arguments already belong to
\(F\). We use no extension of (2) to unrestricted complex arguments.

**Proof of FE1.** By [MF1](MIXED_HODGE_FLAGS.md), \(R=k(\tau,\lambda)\)
is a rational function field in two variables inside \(\mathcal F\) and
\(\overline R\cap\mathcal P^*=k\). In particular all arguments in (1)
lie in \(\mathcal F\). Every \(\ell\in\mathcal L\) is an effective
period by integration of \(dt/t\) from \(1\) to \(\exp\ell\) on
\(\mathbf G_m\), with loops accounting for branch changes. Consequently
\(\ell/T\in\mathcal P^*\).

Take finitely supported sequences \(a_n,b_n\) of rational numbers.
If a combination of the arguments lies in \(\mathcal L\), division
by \(T\) gives
\[
      \sum_n\frac{-a_n+b_n\lambda}{\tau+n}
           \in R\cap\mathcal P^*=k.                                \tag{3}
\]
By algebraic independence this is a constant identity in \(k(Y)(X)\)
with \(X,Y\) replacing \(\tau,\lambda\). Multiply by \(X+m\) and
specialize at \(X=-m\). All other terms and the constant vanish, so
\(-a_m+b_mY=0\). Thus every \(a_m,b_m\) vanishes. By (2) each finite
subfamily has full transcendence degree, proving (1). In particular,
this step never needs to determine which algebraic constants can
occur in (3).

Changing \(z_P\) by \(h\omega_1+j\omega_2\) multiplies \(u_n\) by
\(q_n^{jn-h}\). The conclusion holds for any fixed lift. Including
several lifts at the same time can give monomial relations.

**Comparison.** [Goel, Corollary 5.3](https://hexagonmath.org/pdf/2612.01582v1#page=15)
gives independence of one nome and four periods and quasi-periods over
\(k\) for a non-CM algebraic curve. More directly,
[Long–Le Blanc, *Relative Schanuel for several elliptic curves*,
Corollaries 6.2–6.3, pp. 10–11](https://hexagonmath.org/pdf/2612.01619v1#page=10)
already count distinct rational poles for nomes at repeated isogeny
classes, even adjoining \(e\), under their stated inputs. One class
and the maps \(X\mapsto-1/(X+n)\) give the entire nome subfamily by
finite support. Their partial fractions argument extends here because
the point contributes a second independent numerator at every pole.
Neither comparison result is a premise of FE1.

## Exponentials of algebraic functions

Let \(D=k(x)\) be a geometric flag field of
[MF3](MIXED_HODGE_FLAGS.md#three-period-intersections), or a directed
union of such fields obtained by taking finite joint tuples. Thus the
coordinates are within-step ratios of whole Hodge steps from relative
cohomology of quasi-projective pairs over \(k\), Tate objects and their tensor
constructions and Hodge subquotients. For a finite tuple with orbit
\(X\), genericity identifies \(D\) with \(k(X)\) by evaluation.
Algebraic functions mean elements of \(\overline D\), with compatible
choices of values in one algebraic closure. In particular a finite
extension of \(k(X)\) is evaluated using one embedding extending
evaluation at \(x\).

Define the rational vector space
\[
           K_D=D\cap T^{-1}\mathcal L.
\]
It contains \(\mathbf Q\). We first identify the role of the Tate
period and then describe \(K_D\) geometrically.

**Theorem FE2 (flag exponentials, conditional on M and S).**
For any finite list \(z_i\in\overline{D(T)}\),
\[
 \operatorname{trdeg}_F F(\exp z_i:i\le s)
       =\dim_{\mathbf Q}\langle z_i+T K_D:i\le s\rangle.             \tag{4}
\]
In particular, for \(f_i,g_i\in\overline D\) one has
\[
 \operatorname{trdeg}_F F\big(\exp(f_i+Tg_i):i\le s\big)
   =\dim_{\mathbf Q}\langle (f_i,g_i+K_D):i\le s\rangle
       \quad\text{in }\overline D\oplus(\overline D/K_D).           \tag{5}
\]
For every [MF4 compositum](MIXED_HODGE_FLAGS.md#the-boundary-of-the-exclusion)
of non-CM elliptic ratio fields and smooth projective Hodge flag fields,
\(K_D=\mathbf Q\). The same holds whenever
\(\overline D\cap\mathcal P^*=k\). In this case the two pure forms are
\[
 \begin{aligned}
 \operatorname{trdeg}_F F(\exp f_i:i\le s)
     &=\dim_{\mathbf Q}\langle f_1,\ldots,f_s\rangle,\\
 \operatorname{trdeg}_F F(\exp(Tg_i):i\le s)
     &=\dim_{\mathbf Q}\langle 1,g_1,\ldots,g_s\rangle-1.
 \end{aligned}                                                     \tag{6}
\]
The first formula holds for every geometric \(D\) above. In the
second, a singleton algebraic irrational constant has rank one.

**Proof.** By MF3, \(D\subset\mathcal F\) and
\(\overline D\cap\mathcal P=k\). Hence \(T\) is transcendental over
\(D\), since \(T\) is a transcendental effective period. One can also
see its transcendence over \(k\) directly from (M) for the Tate line,
whose group is \(\mathbf G_m\).

For \(\ell\in\mathcal L\) put \(a=\exp\ell\) and \(\alpha=\ell/T\).
For \(a\ne1\), the line \(F^1\) of
\(H^1(\mathbf G_m,\{1,a\})\) has coordinates \([T:\ell]\) from a
positive loop and a path. Thus \(D(\alpha)\) is again a geometric
flag field. For \(a=1\) the ratio is already integral. In either
case \(T\) is transcendental over \(D(\alpha)\) by the same MF3
argument with this enlargement. If \(\ell\in\overline{D(T)}\), then
\(\alpha\) is algebraic over \(D(T)\). Counting in both orders gives
\[
  1=\operatorname{trdeg}_D D(T,\alpha)
   =1+\operatorname{trdeg}_D D(\alpha).
\]
Thus \(\alpha\) is algebraic over \(D\). Since it belongs to
\(\mathcal P^*\subset\mathcal F\), MF3 gives \(\alpha\in D\).
The reverse inclusion follows from the definition of \(K_D\), giving
\[
                  \overline{D(T)}\cap\mathcal L=T K_D.              \tag{7}
\]
For a directed union the equations use only finitely many coefficients.
Now \(\overline{D(T)}\subset F\), so (2) and (7) give (4).
Transcendence of \(T\) over \(\overline D\) makes
\(f+Tg\in T K_D\) equivalent to \(f=0,\ g\in K_D\), proving (5).

If \(\overline D\cap\mathcal P^*=k\), then \(K_D\subset k\).
To see \(k\cap T^{-1}\mathcal L=\mathbf Q\) under (M), suppose
\(\alpha\notin\mathbf Q\). The above Kummer structure is an extension
of \(\mathbf Q(-1)\) by \(\mathbf Q(0)\). A splitting would put
\([1:\alpha]\) on a rational line. Hence its unipotent radical is
nonzero by semisimplicity for reductive groups, and is the full
one-dimensional group of translations of this coordinate. The orbit
is an affine line, so \(\alpha\) is transcendental by MF3. Conversely
rational constants give roots of unity. This proves (6).

## The correction for general mixed flags

**Proposition FE3 (normalized logarithms in a flag field, conditional on M).**
For a finite flag tuple with orbit \(X\) put
\(d=\dim\operatorname{Spec}\Gamma(X,\mathcal O_X)\) as in MF2.
Then
\[
 K_D\ \subset\ \operatorname{ev}_x\Gamma(X,\mathcal O_X),
 \qquad \dim_{\mathbf Q}(K_D/\mathbf Q)\le d.                      \tag{8}
\]
For \(a\in k^\times\setminus\{1\}\) let \(X_a\) be the joint orbit
after adjoining the Kummer line \([T:\log a]\). One has
\[
             (\log a)/T\in K_D
             \quad\Longleftrightarrow\quad \dim X_a=\dim X.         \tag{9}
\]
This test is independent of the branch. It tests a given endpoint
and does not presume an algorithm listing all such endpoints.

**Proof.** The inclusion is MF3 since every normalized logarithm
belongs to \(\mathcal P^*\). By joint genericity the dimension
difference in (9) is the transcendence degree of \(D((\log a)/T)\)
over \(D\). If it vanishes, MF3 places the ratio in \(D\), since it
lies in \(\mathcal F\). The converse follows by inclusion. Branch
changes translate by integers.

For the bound take \(\alpha_1,\ldots,\alpha_b\in K_D\) independent
modulo \(\mathbf Q\). The joint Mumford–Tate group of their Kummer
structures acts on the affine coordinates by a common dilation and
individual translations. Its unipotent radical is a rational vector
subgroup of \(\mathbf G_a^b\), since the graded quotient is the Tate torus.
If it is proper, take a nonzero rational row \(v\) killing it. In
the direct sum of the extensions pull back along the diagonal
\(\mathbf Q(-1)\) and push out the kernel \(\mathbf Q(0)^b\) along
\(v\). The resulting extension has line \([1:\sum v_i\alpha_i]\).
The unipotent radical acts trivially, so the representation factors through
the reductive quotient and splits. A rational splitting puts
\(\sum v_i\alpha_i\) in \(\mathbf Q\), a contradiction. Thus all
translations occur. By MF3 these \(b\) coordinates are algebraically
independent over \(k\). They lie in the evaluated polynomial ring
of dimension \(d\) from MF2–MF3, proving (8).

For example, take \(D=k(\alpha)\) from the Kummer line of \(2\),
\(\alpha=\log(2)/T\). Here \(d=1\), so
\(K_D=\mathbf Q+\mathbf Q\alpha\). Under (S) as well, \(\exp(T\alpha)=2\)
and \(\exp(T\alpha^2)\) have respective ranks zero and one by (5),
since \(\alpha\) is transcendental.
Thus quotienting by rational constants alone can overcount, while
quotienting by all regular functions can undercount.

## Counting poles with several marked points

**Corollary FE4 (all oriented bases, conditional on M and S).**
Fix \(E\) as in FE1 and finitely many \(P_j\in E(k)\), with fixed
lifts \(\lambda_j=z_{P_j}/\omega_1\). Let \(r\) be the dimension
of their span in \(E(k)\otimes_{\mathbf Z}\mathbf Q\). For a finite
set \(S_0\subset\mathrm{SL}_2(\mathbf Z)\) let \(p\) count distinct
poles of \(\gamma X=(aX+b)/(cX+d)\), including \(\infty\) for \(c=0\).
Write \((a,b),(c,d)\) for the rows of \(\gamma\). Take the nome for
**every** matrix and the point coordinates for all listed points. Then
\[
 \operatorname{trdeg}_F F\left(
      \big(\exp(T\gamma\tau)\big)_{\gamma\in S_0},
      \left(\exp\frac{T\lambda_j}{c\tau+d}\right)_{\gamma\in S_0,j}
         \right)=(1+r)p.                                       \tag{10}
\]
Adjoining \(e\) increases the right side by one. In particular one
may select a single basis for each primitive first period up to sign,
including the original basis, and retain all the corresponding pairs
in FE1 when \(r=1\) and there is a single non-torsion point.

**Proof.** Choose \(r\) independent points from the list. Every other
\(\lambda_j\) is a rational combination of their lifts and \(1,\tau\),
by clearing denominators in the point relation, killing torsion and
using the lattice kernel. After division by \(c\tau+d\) the last two terms are
in the rational span of \(1,\gamma\tau\), by the invertible matrix
of the basis change. Hence the omitted exponentials are algebraic
over the retained ones by clearing denominators.

For the chosen points, \(\tau,\lambda_1,\ldots,\lambda_r\) are
algebraically independent over \(k\) under (M). Here are details
for the joint assertion. Put \(V=H^1(E;\mathbf Q)\) and include
\(V\) and the \(r\) relative extensions (5) of MF1 in the tuple.
The graded group is \(\mathrm{GL}(V)\) as in MF1. The unipotent
radical acts by rows from \(V\) to the \(r\) kernels. Conjugation
makes this row space a rational \(\mathrm{GL}(V)\)-submodule of
\((V^\vee)^r\). A proper submodule is killed by some nonzero
rational row on the multiplicity space, by complete reducibility
and \(\operatorname{End}_{\mathrm{GL}(V)}(V^\vee)=\mathbf Q\).
Pull back the direct sum along the diagonal \(V\) and push out
its kernel along this row \(v\). The unipotent radical would act
trivially, so the resulting extension would split. Its Hodge line
\([\omega_1:\omega_2:\sum v_j z_{P_j}]\) would then lie in a
rational complement to the last coordinate. Clearing denominators
would give a nontrivial integral relation among the chosen points.
Hence all rows occur. The pure line varies over \(\mathbf P^1\),
and the rows translate the \(r\) last coordinates independently on
the chart with first coordinate one. MF3 gives the asserted genericity,
also for \(r=0\) using just the pure line.

The chosen ratios lie in a joint MF4 field. Apply (6) to their
rational functions. For \(c\ne0\) use
\[
 \gamma X=\frac ac-\frac{1}{c^2(X+d/c)},\qquad
 \frac{Y_j}{cX+d}=\frac{Y_j}{c(X+d/c)}.
\]
Thus modulo rational constants each finite pole contributes
\(1,Y_1,\ldots,Y_r\) divided by the same linear factor. At infinity
the contributions are \(X,Y_1,\ldots,Y_r\) up to nonzero rational
factors. Taking residues first at every finite pole leaves just the
polynomial part, which is independent modulo constants. These are
exactly \((1+r)p\) directions. Formula (5) adds the independent
pair \((1,0)\) for \(e\).

These are conditional written arguments. Independent
review of the comparison inputs, Kummer enlargement and joint
extension arguments remains open.
