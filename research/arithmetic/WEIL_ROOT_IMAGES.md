# A root curve and a first homology test for Weil classes at seven

Work over \(\mathbb C\), with \(R=\mathbb Z_7\) and \(v=v_7\),
\(v(0)=\infty\). Use a very general reflection cover \(C\) and very
general matched eightfold \(A\) as in
[W17](WEIL_DESCENT.md#taking-the-image-with-multiplicity-one).
Use [W6](WEIL_TRANSFER.md) for the lattice and the period chart,
[W10–W12](WEIL_SYLOW.md) for local coefficients, and
[W13–W16](WEIL_DESCENT.md) for the Hodge obstruction. We take all
the very general conditions there simultaneously. The reflection
data are those of [Severn, Appendix A](https://hexagonmath.org/pdf/2610.00387v2).
The question here concerns integral cycles on the fibres.

Let \(e\) be the least integer \(j\ge0\) such that \(7^j L_{A_0}\)
is algebraic over \(\mathbb Z_{(7)}\) at **every** period of this
WT5 eightfold domain. Here \(L\) is the saturated sum of the
polarization line and the Weil plane in middle degree. W10 gives
\(0\le e\le8\). We give an exact formula for \(e\) using just one
Jacobian. If a fourfold there attains the best possible Weil pairing
on that Jacobian, losing even one dimension on first homology in
the relevant summand would improve the uniform bound. We also
construct smooth fourfolds attaining that pairing with **no** loss
of rank. W22 uses one smooth fourfold on the abelian variety and
three residue labels to recover the algebraic Weil lattice on a
very general fibre after inverting 2 and 3. The numerical value
of \(e\) remains undetermined.

## The curve and the pushforward lattice

Use the two direct summands \(V_\pm\) of \(H^1(A,R)\) for the
Eisenstein action. Write \(\Lambda_\pm\) for the dual summands of
\(H_1(A,R)\), labelled by evaluation against \(V_\pm\).
Fix generators \(w_\pm\) of \(\det V_\pm\) with
\(\int_A w_+ w_-=1\). For any four-cycle \(Z\) on \(A\), put
\[
 a_\pm(Z)=\int_Z w_\pm,\qquad
 [Z]=t_Z\theta^{[4]}+a_+(Z)w_-+a_-(Z)w_+ .
\]
Use cycle classes in cohomology and \(x^{[i]}=x^i/i!\). This
decomposition follows from the very general special linear action
in W6. All three coefficients are integral at 7, as the
polarization is perfect there and the pure and mixed summands
are separate. The same conventions apply to Hodge classes over
\(R\) in the sense of W13.

**Theorem W18 (Exact pushforwards from one curve).**

There is an intermediate curve \(D=C/H\) of degree 756 over the
sphere and genus \(g=1675\), with a surjection \(\beta:JD\to A\)
surjective on first homology over \(R\). For \(0\le d\le8\) the
\(R\)-span of the pushforwards by \(\beta\) of integral cycles of
dimension \(d\) is exactly
\[
 \begin{cases}
  7^d R\,\theta^{[8-d]} & d\ne4,\\
  7^4 R\,\theta^{[4]}\ \oplus\ 7^8(R w_++R w_-) & d=4 .
 \end{cases}                                                     \tag{25}
\]
The same lattice results if one allows arbitrary homomorphisms to
\(A\) from all products of intermediate Jacobians and all integral
Hodge homology classes at 7 of the indicated degrees.

For the Abel map \(u:D^{(8)}\to JD\) from the eighth symmetric
power, the map \(q=\beta u\) is generically finite with
\(v(\deg q)=8\). Already \(q_*\) on four-cycles gives the full
second line of (25).

### Mixed tests

Here is the extra divisibility beyond W13. Let \(f\) be an
integral Hodge functional at 7 on degree \(2d\) of \(J^m\) for
\(J=JC\). For \(x_i\in L_X(m)\), \(z_i\in L_{X^\vee}(m)\)
in the notation of W13,
\[
 f(x_1\wedge\cdots\wedge x_d\wedge z_1\wedge\cdots\wedge z_d)
                    \ \in\ 7^d R.                               \tag{26}
\]
Indeed replace **only** the \(x_i\) by the integral lifts of
[W13, (21) and the next paragraph](WEIL_DESCENT.md#proof-of-the-divisibility).
Their projections are \(x_i/7\). Every error lies in a block
\(S(\tau)\) with \(r_\tau\ge2\) of the same nonreal central
character as \(X\). The unmodified \(z_i\) are in the dual
reflection block, so they supply no dual of any such error.
For each error block its independent special linear group from
W15 acts on at most eight arguments by the standard representation
of dimension at least sixteen, and trivially on the rest. Its
centre kills every term containing that error. This gives (26)
by integrality of the lifted evaluation. Lifting both sides would
allow pairings of errors with their duals.

The intermediate-curve argument of W14 works unchanged in degree
\(2d\). Factors with \(7\mid |H|\) contribute no reflection
constituent. On the other factors pullback to \(C\) has retraction
by normalized trace, so the functional extends integrally by the
exterior power of that retraction. The pullbacks from \(V_+,V_-\)
land in the two lattices of (26), in one of the two orders.

To see precisely what (26) tests, the invariants on
\(\bigwedge^i V_+\otimes\bigwedge^j V_-\) over a splitting field
of characteristic zero are the scalar endomorphisms for \(i=j\)
and the two additional lines for \((i,j)=(0,8),(8,0)\).
Indeed the exterior powers of the standard representation of
\(\mathrm{SL}_8\) are irreducible and pairwise distinct except
for the two trivial ends. In a basis \(p_i\) of \(V_+\) and a
suitable basis \(n_i\) of \(V_-\) one has
\(\theta=\sum_{i=1}^8 p_i n_i\) over \(R\), since the pairing is
perfect and the action preserves it. Testing with
\(\prod_{i=1}^d p_i n_i\) evaluates \(\theta^{[8-d]}\) to a unit
and vanishes on the two extra lines when \(d=4\). This avoids
the factor \(\binom84=70\) in a test by \(\theta^{[4]}\).
Together with W14 this proves containment in (25), including
the empty test for \(d=0\).

### The root quotient

Let \(\mathcal R\) be the orbit under \(G\) of the first normalized root
**vector** of W9, of squared length two. Let \(H\)
be its stabilizer. The finite check below gives 756 vectors and
270 fixed by each generating reflection. Thus each of the twenty
inertia permutations has 243 transpositions. Riemann–Hurwitz gives
\(g=1-756+20\cdot243/2=1675\). Also \(7\nmid |H|\) by W12
and orbit-stabilizer.

For the rank-twelve lattice \(E\) of W12 over \(\mathbb Z_{(7)}\)
write \(h(x,y)=\operatorname{Tr}_{K/\mathbb Q}(\bar x^t y)\).
Use the equivariant coefficient map
\[
  I:E\longrightarrow\mathbb Z_{(7)}[\mathcal R],\qquad
  x\longmapsto(h(r,x))_{r\in\mathcal R}.
\]
It has rank twelve modulo 7 and
\[
                    I^t I=252h                                  \tag{27}
\]
in the coordinate basis, as checked below. For a check on the
factor, \(\sum r\bar r^t\) is scalar by irreducibility and has
trace \(2\cdot756\). The pure terms in the product of traces
sum to zero by the nonreal central scalar in W15. The other two
terms give \(252h\). All denominators of the roots divide a
power of 3.

For the rank assertion the orbit contains the normalized vectors
numbered \(1,2,3,7,9,10\) and their \(\omega\)-multiples. The
unnormalized six-vector determinant is \(1-\omega\) by W12, a
unit at both primes above seven. Normalization uses only units
there. Thus these twelve rows are the pairings against a basis
of \(E\). The trace form has six blocks with diagonal 2 and
off-diagonal \(-1\), of determinant three each. This gives
a specific unit minor despite the factor seven in (27).

On \(T(E)\) the map \(T(I)\) is injective modulo 7 as well.
Indeed use (18) of W15. The eight copies of the negative
eigenspace for the common reflection exhaust \(T(E)\) over \(R\)
by the two embedding calculations there. In the target the
corresponding eight copies are a direct summand. The coefficient
map is injective after reduction on each copy since the negative
eigenspace is a direct summand by the involution projector.

By the Hodge realization of W12 and the rational isometric
matching in W6, \(T(I)\) gives the pullback of a homomorphism
\(\beta:JD\to A\) after clearing denominators prime to 7. We use
the same marking to identify the two polarization pairings, up
to a unit at 7. Injectivity modulo 7 proves the asserted
surjectivity on homology. Write \(B_D,B_A\) for the inverse
polarization pairings on degree one with the curve convention,
using the principal class \(\Theta\) on \(JD\). By the compact
support description in W12 and (27),
\[
 B_D(\beta^*x,\beta^*y)=c B_A(x,y),
                      \qquad c\in\mathbb Q,\quad v(c)=1.         \tag{28}
\]
In particular there is a homomorphism \(s:A\to JD\) satisfying
\[
                     \beta s=[7b],\qquad 7\nmid b               \tag{29}
\]
for a nonzero integer \(b\). Take the polarization adjoint
\(\lambda_{JD}^{-1}\beta^\vee\lambda_A\), with \(\lambda\)
denoting the polarization isogenies. Its pullback is the
adjoint of \(\beta^*\) for the inverse pairings. Thus the
composition acts by \(c\) on degree one, and one may clear any
remaining prime-to-7 denominators. In particular (29) uses an
actual morphism.

### Attaining all summands

The two classes \(\beta^*w_\pm\) are algebraic over \(R\).
Pull first from \(D\) to \(C\) on degree one, using the pullback
of the norm homomorphism \(JC\to JD\). The coefficient map then
has entries \(h(v_1,g^{-1}x)\) for the first normalized root
\(v_1\). On each embedding this is the diagonal inclusion \(i\)
of W10 followed by a constant integral row on its six coordinates.
The ambient volume of (15) is algebraic, and the exterior action of
the row is algebraic by the mixed kernels of W10. The marking and
clearing factors are units on the determinant. Finally trace on
degree one divided by \(|H|\) retracts the curve pullback and its
exterior power is again allowed by W10. This proves the claim on
\(JD\) without presupposing algebraicity of \(w_\pm\) on \(A\).

Let \(u_d:D^{(d)}\to JD\) denote any Abel map. The ordered-product
calculation in W6 gives \(u_{d*}[D^{(d)}]=\Theta^{[g-d]}\).
Its pushforward by \(\beta\) evaluates on any \(2d\) one-forms
by the Pfaffian of (28). Thus
\[
       (\beta u_d)_*[D^{(d)}]=
       \frac{c^d}{\int_A\theta^{[8]}}\,\theta^{[8-d]} .           \tag{30}
\]
The denominator is a unit. This proves attainment for the mixed
part and gives the degree assertion at \(d=8\).

Put \(U=D^{(8)}\). The two classes \(q^*w_\pm\) on this smooth
eightfold are algebraic over \(R\) by pullback through \(u\).
Their pushforwards are \((\deg q) w_\pm\). To get the mixed part
from \(U\) itself, fix four extra points and use \(D^{(4)}\subset U\).
Translations have no effect on classes, so (30) applies. This
finishes W18.

## Reduced images on the symmetric power

Call an irreducible fourfold \(Y\subset U\) sharp if
\(\min_\pm v(a_\pm(q_*Y))=8\). It then maps generically finitely
to a fourfold \(Z\), taken with multiplicity one. Put
\(k=v(\deg(Y/Z))\).

**Proposition W19 (Degree and polarization tests).**

Sharp fourfolds in \(U\) exist. Every one satisfies
\[
  k+\min_\pm v(a_\pm(Z))=8,\qquad
  k+v(t_Z)\ge4,\qquad e\le8-k .                                  \tag{31}
\]
Full algebraicity at 7 on the domain is equivalent to the
existence of such a \(Y\) with \(k=8\), even requiring that \(Y\)
meet the inverse image of the finite étale locus of \(q\).

Indeed decompose an algebraic representative of \(q^*w_-\) over
\(R\) into irreducible cycles. Its pairing with \(q^*w_+\) has
valuation eight, and each summand has valuation at least eight
by W18. This gives existence. Both constraints in (31) follow
by applying (25) to the pushforward with its actual degree.

We use the following consequence of W17 throughout. For either
choice of sign separately,
\[
                 e=\min_{Z\subset A} v(a_\pm(Z)),                \tag{32}
\]
where the minimum runs over irreducible fourfolds. Indeed the
operator \(\rho^*-1\) kills the polarization component and
preserves both valuations. The signed Hilbert scheme and conjugate
marking argument of W17 transports the resulting bound from this
very general point to the whole domain, for both lines. Conversely
algebraicity of \(7^e L_A\) supplies a linear combination pairing
to \(7^e\) on either specified line over \(R\). This proves (32)
and the last assertion of (31).

If \(e=0\), translate a \(Z\) with a unit pairing to meet the
nonempty open where \(q\) is finite étale. Over its generic point
the field degrees sum to \(\deg q\) and each has valuation at
least eight by (25) applied to the closure of the corresponding
point. Some degree has valuation exactly eight. Its closure is
the required sharp fourfold. The converse follows from (31).

In particular a sharp image with \(7^4\nmid t_Z\) would improve
the bound. A unit \(t_Z\) would give \(e\le4\). These are tests
on the **reduced** image. Every pushforward counted with its
degree passes the divisibility test in (25).

## Measuring the obstruction by first homology

Choose the plus sign. Choose \(\lambda\) equal to \(3+\omega\)
or its conjugate so that it has valuation one in the plus
embedding and zero in the minus embedding. Its norm is seven.
The isogeny \([\lambda]:A\to A\) has covering group
\[
                 P=\Lambda_+/7\Lambda_+\simeq\mathbb F_7^8
\]
by the integral lattice description, and
\([\lambda]^*w_+=\lambda_+^8w_+\) with \(v(\lambda_+^8)=8\).

For an irreducible fourfold \(Y\) with a morphism \(f:Y\to A\)
write
\[
 \nu_f(Y)=v\left(\int_Y f^*w_+\right),\qquad
 M_f(Y)=\operatorname{im}\big(H_1(Y_{\rm sm},\mathbb Z)
           \xrightarrow{f_*} H_1(A,\mathbb Z)\to P\big),\qquad
 r_f(Y)=\dim_{\mathbb F_7}M_f(Y).
\]
Here \(Y_{\rm sm}\) is the smooth locus. One may use any dense
smooth open. Removing a proper complex algebraic subset of a
connected smooth variety leaves it connected and induces a
surjection on fundamental groups, by perturbing paths and loops
off a stratification of real codimension at least two.

**Theorem W20 (The optimal exponent by a rank test).**

For the one Jacobian \(B=JD\) of W18,
\[
 \boxed{\displaystyle
   e=\min_{Y\subset B}
            \big(\nu_\beta(Y)-8+r_\beta(Y)\big)} ,               \tag{33}
\]
over irreducible fourfolds. Thus \(e=0\) holds exactly when some
\(Y\) has \(\nu_\beta(Y)=8\) and \(M_\beta(Y)=0\). Even a
single missing dimension with \(\nu_\beta(Y)=8\) gives \(e\le7\).
The same assertions hold with the opposite embedding.

More precisely take any quotient \(P\twoheadrightarrow P_m\)
of dimension \(m\). Let \(B_m\to B\) be the connected étale cover
obtained by pulling back the corresponding intermediate cover of
\([\lambda]\) along \(\beta\). Let \(b_m\) be the minimum valuation
of the pairing with \(w_+\) **downstairs on \(A\)** of four-cycles
on \(B_m\), via \(B_m\to B\to A\). Along any flag of such quotients,
\[
  b_0=8,\qquad b_{m+1}-b_m\in\{0,1\},\qquad b_8=8+e .             \tag{34}
\]
At every level the corresponding minimum for integral Hodge
homology classes at 7 is exactly eight. In particular full
algebraicity at 7 would force the algebraic and Hodge minima
to agree on every one of these covers.

### Proof of the rank test

Surjectivity of \(\beta_*\) modulo 7 ensures connectedness of
the covers. Over \(Y_{\rm sm}\) the covering monodromy is the
image of \(M_\beta(Y)\) in \(P_m\), acting by translations. Every
orbit has size \(7^{r_m(Y)}\), where \(r_m(Y)\) is its image
dimension. Thus every component of the inverse image dominating
\(Y\) has this generic degree. Indeed on the smooth open the
connected finite étale covers are irreducible, and taking closures
computes the field degrees. Conversely every irreducible fourfold
upstairs occurs in this way for its image since the map is finite.
Consequently
\[
                 b_m=\min_Y(\nu_\beta(Y)+r_m(Y)).                \tag{35}
\]
This gives the first two assertions in (34) using W18.

At level eight the second projection \(B_8=B\times_{A,[\lambda]}A
\to A\) is a morphism \(\gamma\). The downstairs map is
\([\lambda]\gamma\). Thus every downstairs valuation is at least
\(8+e\) by (32). For the reverse inequality lift (29) to
\[
           A\longrightarrow B_8,\qquad
                   x\longmapsto (s(x),[b\bar\lambda]x).
\]
The composite with \(\gamma\) acts by a unit on \(w_+\). Push
a cycle attaining (32) along the lift. The resulting downstairs
pairing has valuation exactly \(8+e\), including all degrees.
This proves (34) and hence (33) by (35). The assertion at \(e=0\)
uses both \(\nu_\beta\ge8\) and \(r_\beta\ge0\).

For the Hodge minimum, the lower bound is W18 after pushforward
to \(B\). For equality use the same lift from \(A\) with the
integral Hodge homology class Poincaré dual to \(w_-\), then
project to any intermediate cover. This argument makes no claim
that this input on \(A\) is algebraic. Equations (33)–(35) express
the difference between the two minima in terms of actual
irreducible subvarieties.

### Combining both tests

The covering argument on \(Y_{\rm sm}\) also works for an
arbitrary \(f\) as above, even if it is only generically finite
onto its image. A component of the base change to \([\lambda]\)
has degree \(7^{r_f(Y)}\) over \(Y\). Evaluating its pushforward
by the second projection and using (32) gives
\[
                    e\le \nu_f(Y)-8+r_f(Y).                      \tag{36}
\]
The argument with \([\lambda^n]\) gives an integral refinement.
Let \(N\) be the image of \(H_1(Y_{\rm sm},R)\) in \(\Lambda_+\).
Subtract from \(\nu_f(Y)\) the length of
\(\Lambda_+/(N+7^n\Lambda_+)\) in (36) in place of \(8-r_f(Y)\).
Indeed the orbit degree now has valuation equal to \(8n\) minus
that length. If \(\nu_f(Y)\) is finite these lengths are bounded,
so \(N\) has full rank. They stabilize at
\(\delta_f(Y)=v([\Lambda_+:N])\).

For \(Y\subset U\) sharp in the plus test and \(Z=q(Y)\), use
this on the inclusion of the reduced image \(Z\) to obtain
\[
                    k+\delta_{\rm incl}(Z)+e\le8 .               \tag{37}
\]
One can instead use (36) directly on \(Y\) if its first homology
is easier to compute. In either case the homology in question is
that of a smooth open. Loops through identifications at singular
points need not lift to the covering component.

## What general moving representatives accomplish

**Proposition W21 (Sharp smooth fourfolds of degree one).**

There are smooth irreducible fourfolds \(Y\subset U\) mapping
birationally by \(q\) onto their reduced images \(Z\), with
\[
 v(t_Z)=4,\qquad v(a_+(Z))=v(a_-(Z))=8,\qquad
 H_1(Y,R)\twoheadrightarrow H_1(A,R).                            \tag{38}
\]
In fact their three normalized coefficients modulo \(7^l\)
can be prescribed arbitrarily among units for every fixed
\(l\ge1\). Here the normalization divides \(t_Z\) by \(7^4\)
and \(a_\pm(Z)\) by \(7^8\).

More generally suppose an irreducible \(Y_0\subset U\) has finite
\(\nu_q(Y_0)\), and let \(M=M_q(Y_0)\). For every \(h>\nu_q(Y_0)\)
there is an irreducible \(Y\subset U\) with
\[
 [q_*Y]\equiv[q_*Y_0]\pmod {7^h},\qquad
 M_q(Y)=M,\qquad \deg(Y/q(Y))=1.                                \tag{39}
\]
In (39) one gets a smooth projective birational model of \(Y\)
inside a specified étale cover of \(U\). Thus a gain from missing
rank on the source could be retained even with degree one.

### Moving a codimension-four class

Here are details of the moving argument. Let \(X\) be a connected
smooth projective complex eightfold, \(f:X\to A\) generically
finite and dominant, and \(X'\to X\) a fixed connected finite
étale cover. For any algebraic \(R\)-class \(\xi\) of codimension
four on \(X\) and any \(h\ge1\), we construct a smooth connected
fourfold \(T\subset X\) with class congruent to \(\xi\) modulo
\(7^h\), meeting the inverse image of the finite étale locus of
\(f\), mapping birationally onto its image, with connected inverse
image in \(X'\).

For an integral codimension-four subvariety \(F\) of \(X\) take
the virtual bundle of a finite locally free resolution of
\(\mathcal O_F\). Such resolutions exist by successive surjections
from sums of negative twists, since the local rings are regular
of dimension at most eight. Its first three Chern classes vanish
and the fourth is \(-6[F]\) in the Chow ring. For precision, cut
out the singular locus of \(F\), of codimension at least five
in \(X\). On the remaining open the immersion is regular of
codimension four. Apply [Stacks, Lemma 42.55.4, parts (1)–(2)](https://stacks.math.columbia.edu/tag/0FEH)
and push the localized classes to the ambient open as in
[§42.50, (50.2.1)](https://stacks.math.columbia.edu/tag/0FB1).
The open is quasi-compact and all schemes are of finite type
over \(\mathbb C\). Localization for Chow groups loses no classes
in codimensions at most four, giving the assertion on \(X\).

Approximate the finitely many coefficients of \(-\xi/6\) in
a cycle expression by integers modulo \(7^h\). Add the corresponding
virtual bundles with these multiplicities. By multiplicativity
of the total Chern class this gives \(c_4\equiv\xi\). Replace
each signed multiplicity of an actual bundle in the resolutions
by a nonnegative congruent integer. This preserves the total
Chern class through codimension four modulo \(7^h\), since for
\(1\le j\le4\) the binomial polynomial \(\binom{x}{j}\) has
unit denominator at 7. Add trivial summands to reach rank
\(r\ge4\). Twist the resulting bundle \(E_0\) by a sufficiently
high multiple \(m\) of \(7^h\) of a very ample class. By the
Chern root formula \(E=E_0(m)\) still has \(c_4\equiv\xi\).
We may arrange generation and simultaneous surjectivity of
evaluation at any two distinct points. Indeed generate
\(E_0(m-1)\) and use hyperplanes separating the points.

Take \(r-3\) general sections of \(E\). Their rank-drop locus
is smooth of dimension four if nonempty, and the rank drops
by just one there. To see this, at a fixed point evaluation
onto matrices is surjective. The locus of corank \(j\) in the
source of a matrix has codimension \(j(j+3)\), by choosing
its kernel and then the injective map on the quotient.
The corank-one stratum is smooth by the same description.
The incidence over \(X\) therefore avoids corank at least two
for general parameters since \(10>8\), and generic smoothness
in characteristic zero gives the assertion on the first stratum.
Equivalently on \(X\times\mathbb P^{r-4}\) take the zero scheme
of the universal linear combination in \(E\boxtimes\mathcal O(1)\).
A unique kernel line identifies it with the rank-drop locus,
also scheme-theoretically by eliminating an invertible minor.
The top Chern class pushed down is \(c_4(E)\), the coefficient
of the top projective-space power.

For nonemptiness and connectedness use the Koszul complex of
that section, both on this product and after pullback to
\(X'\times\mathbb P^{r-4}\). It resolves the structure sheaf
of the zero scheme, including the empty case, by the expected
codimension. Its term in degree \(-j\), \(1\le j\le r\), is
\[
         (\bigwedge^j E_0^\vee)(-jm)\boxtimes\mathcal O(-j)
\]
or its pullback. By Serre duality and vanishing for the ample
twist on both eightfolds, the first factor has cohomology only
in degree eight for large \(m\), simultaneously for these
finitely many \(j\). The second factor has cohomology only
possibly in degree \(r-4\), also for \(r=4\). Hence these terms
contribute only in total degrees \(r+4-j\ge4\).
The global functions on each zero scheme are therefore
\(\mathbb C\). This proves nonemptiness and connectedness, and
smoothness gives irreducibility.

Finally take an open \(A^\circ\) over which \(f\) is finite
étale. On its inverse image's complement the same incidence
bound gives intersection dimension at most three. Over
\(A^\circ\) the variety of ordered distinct pairs of points
with equal image has dimension at most eight. Requiring both
points in the rank-drop locus imposes eight conditions on the
sections by simultaneous evaluation. Thus for general parameters
there are at most finitely many such pairs. The resulting
fourfold \(T\) maps generically one-to-one, hence birationally
in characteristic zero.

### Applying the construction

The map \(q\) induces a surjection on first homology modulo 7.
Indeed adding seven fixed points embeds a copy of \(D\) in \(U\)
on which the Abel map induces the usual isomorphism on first
homology to that of \(JD\), and W18 applies. Consequently the
base change of \([7]:A\to A\) to \(U\) is connected. Use this
cover for \(X'\) with \(X=U\). By (25) on \(U\) we may prescribe
the three coefficients of \(q_*\xi\) independently in the
displayed ideals. Use \(h=8+l\). Connectedness on \(T\) says
its first homology maps onto the entire translation group
\(H_1(A,\mathbb Z)/7\), giving surjectivity over \(R\).
Birationality gives (38) with the prescribed residues.
In particular the mixed and both exceptional minima occur
on a single irreducible image.

For (39) let \(X\to U\) be induced from the quotient \(P/M\)
of the \([\lambda]\)-cover. The full \(P\)-cover \(X'\to U\)
factors through \(X\) with group \(M\), and both are connected.
Over the smooth locus of \(Y_0\) the \(P/M\)-cover is trivial
by definition. Take the closure of a degree-one lift and use
its class as \(\xi\) on \(X\), with \(f\) the composite to \(A\).
The constructed \(T\) maps birationally both to its image \(Y\)
in \(U\) and to its image in \(A\). Its monodromy in \(P\)
lies in \(M\) and equals \(M\) by connectedness in \(X'\).
Pass to a common smooth open to obtain \(M_q(Y)=M\). Pushing
the congruence forward proves (39).

## One smooth input for the labelled homomorphism series

The passage through a virtual bundle can also preserve the Weil
component **exactly**. This gives a fibre construction with one
smooth input and three labels.

**Theorem W22 (One smooth fourfold and three labels).**

Put \(S=\mathbb Z[1/6]\) and \(W_{\mathbb Z}=W_K\cap H^8(A,\mathbb Z)\).
On every period \(A_0\) of the fixed domain there is a smooth
irreducible fourfold \(Z\subset A_0\) with \([Z]\in L_{A_0}\)
and \(v(t_Z)=0\) such that the following two differences of
norm-one coefficients form an \(S\)-basis of
\(7^e W_{\mathbb Z}\otimes S\).
\[
 \begin{split}
 \mathcal T_{Z,r}(Q)&=\sum_{a\in r+3O,\ a\ne0}
                               [a]_* Z\, Q^{a\bar a},\\
   {[Q]}(\mathcal T_{Z,\omega}-\mathcal T_{Z,1}),\qquad
   &[Q](\mathcal T_{Z,\omega^2}-\mathcal T_{Z,1}).                 \tag{40}
 \end{split}
\]
The basis assertion concerns fibre classes. This submodule is the
entire algebraic part of the Weil plane over \(S\) on a very
general period. The single smooth input exists relatively after
finite étale base change over a dense open in level moduli.
One can also replace \(e\) by the known upper bound eight for
the existence and basis assertions, without determining \(e\).

### Keeping the exceptional component fixed

On \(W_{\mathbb Z}\) use the \(O\)-action in which \(\omega\)
acts by \(\rho_*=[\omega]_*\). Indeed its two eigenvalues on the
plane are primitive cube roots by [WT3](WEIL_PRYM_THETA.md#a-theta-series-with-cycle-coefficients).
This lattice is torsion-free of rank one over \(O\), hence free
since the Eisenstein norm is Euclidean. Choose a generator \(w\).
By W10 and the definition of \(e\), \(Nw\) is the class of an
integral signed cycle for \(N=6^a7^e\) with some \(a\ge0\).
In detail the class of \(w\) in the quotient by algebraic classes
has order dividing \(6^a7^8\) by W10, and its 7-part divides
\(7^e\) by localization. This also works with \(e\) replaced
by eight.

Apply the resolution calculation of W21 on \(A_0\) to this signed
cycle. It gives a virtual bundle \(E_+-E_-\) with \(c_i=0\) for
\(1\le i\le3\) and \(c_4=-6Nw\) in cohomology. Fix the ample
polarization line bundle \(L\) with class \(\theta\). Choose a
large multiple \(d\) of seven and a surjection
\((L^{-d})^{\oplus j}\to E_-\), using generation of \(E_-(d)\).
Replace the virtual bundle by
\[
 E_+\oplus\ker((L^{-d})^{\oplus j}\to E_-)\oplus L^{\oplus4}.
\]
This is an actual bundle, of rank at least four. Its virtual
class differs from the original by line bundles with classes
proportional to \(\theta\). Thus its fourth Chern class differs
from \(-6Nw\) only by a multiple of \(\theta^4\), and its lower
Chern classes are multiples of the corresponding powers of
\(\theta\). Twisting by a sufficiently high multiple of seven
of \(L\) preserves these assertions by the Chern root formula.
Modulo seven the polarization contribution to \(c_4\) is exactly
\(\theta^4\), from the four copies of \(L\). The coefficient
on \(\theta^{[4]}\) is therefore \(24\) modulo seven, a unit.

Apply the general sections argument of W21 with \(X=A_0\) and
the identity map. The resulting smooth irreducible \(Z\) has
\[
             [Z]=t_Z\theta^{[4]}-6Nw,\qquad v(t_Z)=0 .
\]
In each of the three residue classes in (40) the indicated unit
is the only norm-one element, by the six distinct unit residues
modulo \(3O\). The two differences therefore have classes
\(-6N(\omega-1)w\) and \(-6N(\omega^2-1)w\) in the indicated
module notation. Since \(1,1+\omega\) form a \(\mathbb Z\)-basis
and \(\omega-1\) has norm three, these span precisely the claimed
lattice over \(S\). Conversely (32) forces each of the two
coordinates of any algebraic class there on a very general fibre
to be divisible by \(7^e\). Divisibility at seven of a vector
in the free \(S\)-lattice is equivalent to membership in its
\(7^e\)-multiple. This proves maximality on that fibre.

For the relative assertion take such a \(Z\) at a very general
point on the level component of W6. As in W17 avoid the images
of all nondominating relative Hilbert components. On a component
through \(Z\) the class is parallel, so membership in \(L\),
the polarization coefficient and the basis condition on (40)
persist. Smooth geometrically connected fibres of the universal
subscheme persist on a nonempty open there, by proper flatness,
openness of smoothness and upper semicontinuity of the dimension
of global functions. A closed point in this open over the generic
point of moduli gives the desired finite étale cover after
normalization and shrinking in characteristic zero, as in W6.
The endomorphisms in (40) act on the universal abelian scheme.
No trace down the cover is used.

The smooth \(Z\) here lies on the abelian variety. At a very
general matched period any lift of a translate of this \(Z\)
through \(q\) that is generically finite over it must have degree
divisible by \(7^{\max(4,8-e)}\) for the optimal choice in (40).
Indeed both valuations of the Weil pairings equal \(e\), since
\(w\) generates the rank-one Eisenstein module, and (25) also
tests the unit polarization coefficient. This explains why
replacing \(Z\) by a pushforward from \(U\) can lose information.
The exceptional input to (40) still comes from algebraicity in
W10 and the definition of \(e\). The homomorphisms by themselves
would preserve the divisor algebra by WT1.

## Checks and unresolved step

Run from the repository root

~~~sh
python3 research/arithmetic/check_weil_root_images.py
~~~

The checker uses the ten roots in the W9 checker and the W12
reflection action. It enumerates actual coordinate vectors,
scaled by three, closing under all ten generators. Each new
vector is reached by a word, and closure exhausts the orbit.
The norm test is 18 and the fixed counts are 270 on 756 vectors.
The twelve columns are traces against the coordinate vectors
and their \(\omega\)-multiples. The checker verifies membership
of the twelve basis vectors used for the unit minor, the
six-vector determinant and all entries of (27) with the extra
factor nine from scaling. Deleting the last orbit element or
one of the specified basis vectors makes the frame check fail.
These are internal finite checks. The geometric arguments and
the exponent formula require independent review.

The remaining test at seven is to obtain
\(\nu_\beta(Y)+r_\beta(Y)<16\) in (33), or to exclude that
inequality for every irreducible fourfold in \(JD\). Among
sharp fourfolds, a missing direction amounts to triviality of
one specified nonzero character of the covering on the smooth
open. W21 explains why general moving representatives with
prescribed congruences alone need not exhibit such a character.
Neither a positive gain nor a lower bound \(e>0\) follows.
The questions at two and three are separate.
