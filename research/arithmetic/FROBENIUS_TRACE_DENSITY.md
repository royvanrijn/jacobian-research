# The density of transcendental Frobenius traces

Let \(F\) be a number field and \(p\) a rational prime. Consider a continuous
representation \(\rho:G_F\to\mathrm{GL}_d(\mathbb C_p)\), \(d\ge1\),
unramified outside finitely many places. Write \(t_v\) for the trace
of arithmetic Frobenius at an unramified finite place \(v\). Algebraicity
is over \(\mathbb Q_p\). Descent means that a single change of basis
puts the whole image over a finite extension of \(\mathbb Q_p\).

**Theorem FT1 (Nonzero algebraic traces).**
Suppose \(\rho\) is irreducible and does not descend. Then
\[
             \delta\{v: t_v\in\overline{\mathbb Q}_p^\times\}=0.
\]
Let \(H\) be the Zariski closure of the image over \(\mathbb C_p\),
\(\Phi=H/H^\circ\), and \(S\subseteq\Phi\) the components on which
the trace is not identically zero. Then
\[
 \boxed{\quad\delta\{v:t_v\notin\overline{\mathbb Q}_p\}
       =\delta\{v:t_v\ne0\}=\frac{|S|}{|\Phi|}\ \ge\ \frac{1}{d^2}.\quad} \tag{1}
\]
All densities here and below exist both naturally, ordering places by norm,
and in the Dirichlet sense. Equality in the bound holds exactly when the
projective image is finite of order \(d^2\).

More precisely, let \(U=\rho^{-1}(H^\circ)\). Suppose that on \(U\) there
are \(r\) distinct irreducible constituents, each of dimension \(n\)
and multiplicity \(e\), so \(d=rne\). Then
\[
                   \frac{|S|}{|\Phi|}\ge\frac{1}{r e^2}
                      =\frac{r n^2}{d^2}.                          \tag{2}
\]
In particular irreducibility on \(U\) gives density one. This recovers
the [strongly irreducible dichotomy used in KR7](EIGENFORM_LIMIT.md#a-trace-dichotomy).
If all determinant values are algebraic, (2) gives at least \(2/d^2\)
for \(d>1\). If \(\rho\) descends, all its traces are algebraic.

**Theorem FT2 (Sharpness).**
For every \(F,p,d\) as above there is an irreducible example attaining
\(1/d^2\). Outside a finite set its traces are transcendental precisely at
the places splitting completely in a Galois extension with group
\((\mathbb Z/d)^2\), and zero elsewhere.

**Theorem FT3 (Several constituents).**
For a semisimple \(\rho\), let \(\tau\) be the sum, with multiplicity,
of the irreducible constituents which do not descend. If \(\tau=0\),
then \(\rho\) descends. Otherwise write \(s_v\) for the trace of
\(\tau\) at \(v\), and define \(S_\tau,\Phi_\tau\) as in FT1 using
\(\tau\). Nonzero algebraic \(s_v\) occur with density zero, and
\[
 \delta\{v:t_v\notin\overline{\mathbb Q}_p\}
   =\delta\{v:s_v\ne0\}
   =\frac{|S_\tau|}{|\Phi_\tau|}\ \ge\ \frac{1}{\sum_i d_i^2},
\]
where \(d_i\) are the dimensions of the **distinct** irreducible summands
of \(\tau\). In particular \(\rho\) cannot descend.

For example, adjoining the trivial character to an example in FT2 makes
the trace equal to one on the zero components. The first assertion of
FT1 would fail there for \(d>1\).

## Where the density comes from

[Khare, Larsen and Ramakrishna (KLR), Corollary 4.4](https://arxiv.org/pdf/math/0404254#page=20)
prove descent for irreducible finitely ramified representations with
algebraic traces on a set of Dirichlet density one. Their Theorem 3.10
gives an infinitely ramified irreducible representation that does not
descend despite having algebraic Frobenius traces at density one. We
use the numbering of arXiv:math/0404254v1.

[Walji, p. 2](https://arxiv.org/pdf/1501.07343#page=2) discusses Serre's
extremal examples for **zero** traces. [Serre, §6.5, Propositions 15–16,
Lemma 8 and the following remark](https://www.numdam.org/item/10.1007/BF02698692.pdf#page=50)
gives the component formula for vanishing, the bound and the projective
equality criterion. The algebraic group argument works in characteristic
zero. We give a finite group proof of the bound below that also yields (2).

The additional point is to account for every *nonzero* algebraic trace.
We choose one conjugate of the coefficients that fixes every algebraic
trace but separates constituents even after passage to an open normal
subgroup. On a component of trace equality, the two characters must
then vanish separately. This permits whole components of zeros, exactly
the obstruction to density one.

## Separating the restrictions

Write the nonzero sum in FT3 as \(\tau=\bigoplus_i V_i^{\oplus m_i}\)
with the \(V_i\) pairwise inequivalent of dimensions \(d_i\). For FT1
take \(\tau=\rho\). It is continuous and finitely ramified since it
is a direct summand. Write \(t\) for its trace. Removing constituents
with finite coefficient fields changes each trace by an algebraic number.
Finitely many such fields have finite compositum, also proving the
assertion for \(\tau=0\).

**One field.** All algebraic values of \(t\) lie in one finite
extension \(L/\mathbb Q_p\). Here is the application of KLR Lemmas 2.2
and 4.3. Put the compact image in integral matrices. Its reductions
modulo \(p^j\) are finite by compactness, and the kernel modulo \(p\)
is pro-\(p\) by the successive additive congruence quotients. It is a
finitely ramified pro-\(p\) Galois group over the number field of the
first reduction. Hence it is topologically finitely generated by the
Hermite–Minkowski consequence in the proof of KLR Corollary 4.4.
Indeed there are only finitely many index-\(p\) open subgroups, and
any proper closed subgroup of a pro-\(p\) group is contained in one,
by passage to a finite quotient. Choose an element outside each such
subgroup. These elements generate the kernel topologically. Adjoin
coset representatives to generate the image.

For the entries \(b_j\) of these generators and their inverses, take
the finite field \(k\) generated by their residues. Using Teichmüller
lifts, form the map
\[
 W(k)[[X_1,\ldots,X_s]]\longrightarrow\mathcal O_{\mathbb C_p},
             \qquad X_j\longmapsto b_j-[\bar b_j].
\]
Its image is compact by continuity for the maximal ideal topology,
since the variables map to elements of positive valuation. This complete
Noetherian local domain contains all entries by closure. Every algebraic trace in it
is integral over \(W(k)\), so Sen's argument in KLR Lemma 4.3 gives \(L\).
This step avoids taking a countable union of density-zero sets of primes.

**One conjugate.** For each \(i\), choose \(g_i\in G_F\) with a
transcendental trace on \(V_i\), possible by KLR Corollary 4.4. At
least one eigenvalue \(\lambda_i\) of \(V_i(g_i)\) is transcendental.
Choose \(\sigma\in G_L=\operatorname{Gal}(\overline{\mathbb Q}_p/L)\)
such that for every \(i\)
\[
 \sigma(\lambda_i)\notin
    \bigcup_{\beta\in\operatorname{Spec}(\tau(g_i))}
                      \beta\,\mu_\infty,                           \tag{3}
\]
where \(\mu_\infty\) denotes all roots of unity. Indeed each forbidden
equality cuts out an empty set or a closed coset of the stabilizer
of \(\lambda_i\) in \(G_L\). The action extends isometrically to
\(\mathbb C_p\) with continuous orbit maps by algebraic approximation.
The stabilizer has empty interior. Otherwise an open subgroup would
fix \(\lambda_i\), putting it in a finite extension by the
[fixed-field theorem of Ax, p. 417 and §3](https://math.bu.edu/people/jsweinst/AWS/Files/AxZerosOfPolynomialsOverLocalFields.pdf).
Baire's theorem on the compact group \(G_L\) excludes a countable
cover by these cosets. Also \(\sigma\) fixes every algebraic value of \(t\).

**Clifford theory.** For any open normal \(N\lhd G_F\), an irreducible
representation restricts semisimply. The translates of a simple
\(N\)-submodule are simple and span the whole space, by normality and
irreducibility. They form one orbit of isomorphism types, and the group
permutes the isotypic subspaces transitively, so multiplicities agree.
The same applies after coefficient conjugation, which transports
invariant subspaces bijectively.

If \(V_i^\sigma|_N\) and \(V_j|_N\) shared a constituent, their
sets of types would therefore coincide. Choose \(a>0\) with
\(g_i^a\in N\). Ignoring multiplicities, the two spectra at \(g_i^a\)
would be equal. Thus \(\sigma(\lambda_i)^a=\beta^a\) for some eigenvalue
\(\beta\) of \(V_j(g_i)\), contradicting (3). Consequently
\[
           \tau|_N\quad\text{and}\quad\tau^\sigma|_N
           \quad\text{have disjoint simple constituents}             \tag{4}
\]
for **every** such \(N\). Choosing \(N\) after \(\sigma\) is essential
when using the joint monodromy group.

## Components and density

For a finite family of pairwise inequivalent finite-dimensional simple
modules \(W_j\) of a group over \(\mathbb C_p\), the simultaneous span of its matrices
is \(\bigoplus_j\operatorname{End}(W_j)\). Indeed in
\(\bigoplus_j W_j^{\dim W_j}\) take the tuple consisting of a basis
for each \(W_j\). If its orbit spanned a proper submodule, the quotient
would have a simple quotient. The resulting map to some \(W_j\) is a
nonzero scalar combination of the corresponding projections by Schur's
lemma, so cannot kill the tuple. Reading the vectors as columns gives
the assertion. Repeated copies just repeat their blocks.

Apply this to \(R=\tau\oplus\tau^\sigma\) and
\(N=R^{-1}(J^\circ)\), where \(J\) is the Zariski closure of \(R(G_F)\).
Components of an algebraic group are finitely many closed cosets. Their
preimages are clopen, all nonempty by Zariski density, and the image in
each component is Zariski dense there. In particular \(N\) is open normal.
If the difference of the two block traces vanishes identically on the
component of \(R(g)\), then
\[
  \operatorname{tr}(\tau(g)\tau(u))
      =\operatorname{tr}(\tau^\sigma(g)\tau^\sigma(u))
                      \qquad (u\in N).                            \tag{5}
\]
By (4) and the span assertion, a linear combination of the pairs at
\(u\) gives \((\tau(u_0),0)\) for any prescribed \(u_0\in N\).
Thus the first trace vanishes throughout \(gN\), hence on the component.
The second vanishes there too.

Both \(R\) and \(\tau\) are continuous and finitely ramified because
coefficient conjugation is isometric and preserves trivial inertia.
Here is the density argument for either representation.
For a conjugation-invariant regular function \(f\) on the closure,
the places with \(f=0\) on components where \(f\) is not identically
zero have density zero. In fact replace \(f\) by \(1\) on the
identically zero components. The resulting function is regular since
the components are open and closed, and remains invariant. It extends
to a regular function on the ambient general linear group by closed
immersion. By [KLR Proposition 2.3](https://arxiv.org/pdf/math/0404254#page=4),
the clopen sets where its valuation is at least \(j\) have normalized
Haar measures tending to zero. Each such invariant set in the compact
image is a union of classes in a finite quotient, pulled back to the
image. Indeed the image is profinite, and compactness gives one common
open normal subgroup refining a finite cover by cosets. By
[finite Chebotarev, Lenstra, Theorem 3.1, p. 3](sources/lenstra-chebotarev-density-notes.pdf),
these measures bound both upper densities of the indicated places.
The components themselves are counted in conjugation-stable unions
by the same theorem on the finite component quotient.

Use this first for the block trace difference. Algebraic values of
\(t\) give equality, and by (5) any *nonzero* such value must occur off
the components of identical equality. This proves the zero-density
assertion for \(\tau\). Now use it for the trace on the closure of
\(\tau\) alone. The density of nonvanishing is exactly the proportion
of components supporting the trace, and it equals the transcendence
density for \(\rho\).

To see the bound in FT3, choose \(b=\sum_i d_i^2\) image matrices
forming a basis for the span of \(\tau(G_F)\), using the span assertion
above. For each image matrix \(A\), some basis element \(B\) has
\(\operatorname{tr}(BA)\ne0\), since \(A^{-1}\) is in the span and
\(\operatorname{tr}(A^{-1}A)=\dim\tau\). Thus the component group
is covered by \(b\) translates of the components supporting the trace.
This proves FT3 and the bound in (1).

## A bound from one isotypic subspace

Return to irreducible \(\rho\), with \(U,r,n,e\) as in FT1. Identify
\(G_F/U\) with \(\Phi\). Fix one isotypic subspace
\(W\otimes\mathbb C_p^e\), where \(U\) acts by \(W(u)\otimes I_e\).
Its stabilizer \(I\) has index \(r\). For \(h\in I\) the action
on this subspace factors as
\[
                             A_h\otimes B_h .
\]
Indeed an intertwiner \(A_h\) implementing conjugation on \(W\) exists
by stability of the type and is unique up to scalar. Removing it leaves
an operator commuting with \(U\), hence acting on the multiplicity
space. Thus \(h\mapsto[B_h]\) defines a homomorphism
\(I/U\to\mathrm{PGL}_e\) with finite image \(P\). It acts irreducibly
in the sense of invariant subspaces of the lifts. Otherwise translating
a proper nonzero \(I\)-submodule \(W\otimes M\) by representatives
of \(G_F/I\) would give a proper nonzero subrepresentation in the
direct sum of the \(r\) distinct isotypic subspaces.

If \(\operatorname{tr}B_h\ne0\), the component \(hU\) supports the
trace. In the span of \(\rho(U)\) we may prescribe \(A_h^{-1}\)
on \(W\), repeated \(e\) times, and zero on all other types. After
multiplication by \(\rho(h)\) its trace is \(n\operatorname{tr}B_h\ne0\).
Thus some \(u\in U\) gives a nonzero trace at \(hu\), regardless of
the action on the other subspaces.

For completeness, average conjugation by \(P\) on \(M_e(\mathbb C_p)\).
This is a projection onto the scalars by irreducibility, so taking
traces gives
\[
  1=\frac{1}{|P|}\sum_{x\in P}
                 \operatorname{tr}(B_x)\operatorname{tr}(B_x^{-1}), \tag{6}
\]
where \(B_x\) is any lift. Each lift can be rescaled to finite order
since a power is scalar. Embed the cyclotomic field of all the resulting
eigenvalues into \(\mathbb C\). Each summand becomes a squared absolute
trace, at most \(e^2\), with equality only at the identity of \(P\)
by diagonalizability and equality in the triangle inequality.
Thus the fraction of \(x\) with nonzero trace is at least \(1/e^2\).
It equals \(1/e^2\) exactly when \(|P|=e^2\), since then the identity
alone exhausts (6). Pulling back to \(I/U\) and using its index \(r\)
proves (2).

Equality in (1) forces \(r=n=1\), so \(U\) acts by scalars, \(e=d\),
and \(P\) is the whole projective image. In this case the trace test
on \(P\) counts the supporting components exactly. Conversely, if the
projective image is finite, \(H^\circ\) acts by scalars since the inverse
image of that finite group is Zariski closed with disjoint scalar cosets.
Hence \(r=n=1\), and (6) proves the stated criterion in both directions.

In particular, for \(d>1\) a representation as in FT1 with algebraic
determinant values satisfies the stronger bound \(2/d^2\). Indeed
\(r=n=1\) would make every image matrix scalar after taking some
positive power. Its determinant would make that scalar algebraic,
forcing every eigenvalue and every trace to be algebraic.

## Sharp examples over any number field

Fix a primitive \(d\)-th root \(\zeta\in\mathbb C_p\). On a basis
indexed by \(j\in\mathbb Z/d\) put \(Xe_j=e_{j+1}\) and
\(Ye_j=\zeta^j e_j\). Since \(YX=\zeta XY\), the finite group
\[
         D=\{\zeta^c X^aY^b:a,b,c\in\mathbb Z/d\}
\]
has order \(d^3\), with scalar subgroup of order \(d\) and quotient
\((\mathbb Z/d)^2\). In fact a scalar must have \(a=0\) by the shift,
then \(b=0\) by the diagonal. The representation is irreducible by the
distinct eigenlines of \(Y\) and transitivity of \(X\). The trace is
zero for \(a\ne0\) by the shift and for \(a=0,b\ne0\) by the geometric
sum. Otherwise it is \(d\zeta^c\). This works for composite \(d\)
and for \(p\mid d\).

This finite Heisenberg group has central commutators, so it is solvable.
Realize it as a Galois group over \(F\) by Shafarevich's theorem, for instance
[Fehm–Legrand, Theorem 1.1 and §3.1](https://arxiv.org/pdf/2011.07536)
with empty prescribed set. Write \(\pi:G_F\twoheadrightarrow D\) for
the resulting finite representation and \(K/F\) for the field of the
projective quotient.

Choose an integral transcendental \(\alpha\in\mathbb C_p\). For instance
take \(\sum_{j\ge0}p^j[a_j]\) with Teichmüller digits of unbounded
residue degrees. It converges, and if it lay in a finite extension,
successively reducing, subtracting the Teichmüller lift in that field
and dividing by \(p\) would put all digits in one finite residue field.
For the cyclotomic character \(\chi_p\), set
\[
             \psi(g)=\exp\!\left(\alpha
                      \log(\chi_p(g)^{p(p-1)})\right).
\]
Raising a unit to the power \(p(p-1)\) gives one modulo
\(p^2\), including at two. For \(v_p(x)\ge2\) the series for
\(\exp x\) and \(\log(1+x)\) converge, since \(v_p(k!),v_p(k)\le k-1\)
for \(k\ge1\). On this ball the usual formal identities converge, giving
\(\log(\exp x)=x\), \(\exp(\log(1+x))=1+x\)
and the exponential addition law. Thus \(\psi\) is a continuous
character unramified away from \(p\).

For \(v\nmid p\), let \(q=Nv>1\). On arithmetic Frobenius the logarithm
in the formula is \(\log(q^{p(p-1)})\in\mathbb Q_p^\times\), nonzero
by injectivity on \(1+p^2\mathbb Z_p\). If \(\psi(\mathrm{Frob}_v)\)
were algebraic its logarithm would lie in the same complete finite
extension, making \(\alpha\) algebraic. Therefore the scalar twist
\(\rho=\psi\otimes\pi\) is irreducible, finitely ramified and has
transcendental trace at every \(v\nmid p\) unramified in the realization
with scalar \(\pi(\mathrm{Frob}_v)\). Its other traces at these good
places are zero. The scalar condition means complete splitting in
\(K/F\), of density \(1/d^2\) by finite Chebotarev. This proves
non-descent and FT2 without a disjointness condition on the two factors.
For \(d=1\) the finite group is trivial. For \(d=2\) the finite group
is dihedral of order eight, giving density \(1/4\).

## Review scope

An internal AI review reconstructed the separation and density arguments,
the projective bound and the examples. The matrix span argument now
specifies a finite family. The specialization to KR7 recovers the trace
dichotomy only. Independent review remains open, especially for (3)
after powering, repeated constituents in (5), the two component groups,
(6) and the logarithm at two. These are written proofs without a
computational premise. No formal verification, external review or
priority claim is recorded.
