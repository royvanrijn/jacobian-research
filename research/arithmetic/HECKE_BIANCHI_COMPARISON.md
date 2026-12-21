# The split dyadic problem over an imaginary quadratic field

There are three separate issues at two. What does the derived
deformation ring look like? Which finite computations could certify
an integral comparison? Could a free module over the derived ring
give the automorphic complex? For the marked problem below the
last question has a negative answer under self-duality. This still
allows an integral comparison with a nonfree module. These are internal
proofs under the stated hypotheses. The example at the end of the
Galois calculation gives a base-change quotient, leaving the full comparison open.

Use constant coefficients \(W\). Integral \(H^1\) is torsion-free by
universal coefficients. The extra mod-two classes in degree one
come from \(H^2[2]\), as in
[Şengün, Proposition 3.2(c)](https://arxiv.org/pdf/1005.5179#page=4)
for torsion-free finite-index groups, here in weight two.
Use a manifold level or check the amplitude and duality hypotheses
separately. At two one cannot just discard stabilisers of even order.

The Hecke algebra acting in the derived category and its image on
integral cohomology may differ. Compare
[Newton–Thorne, Theorem 1.3](https://arxiv.org/pdf/1511.04913#page=3),
where the representation for small level and a non-Eisenstein system
over a CM field, under their unramifiedness hypotheses, is given modulo a
nilpotent ideal in the stated setting. We do not obtain a marked
representation into the full image from this.
[Cai, Theorem 3.32](https://arxiv.org/pdf/2108.13135v1)
gives a graded freeness comparison at an odd prime with residual,
Galois and vanishing hypotheses. Here the local input at each of
two places is the non-Gorenstein ring of P10.1.

## The Galois calculation

Let \(F\) be imaginary quadratic with \(2\) split, \(k\) finite of
characteristic two, \(W=W(k)\). Fix an absolutely irreducible
\(\bar\rho:G_F\to\operatorname{SL}_2(k)\), trivial on both dyadic
decomposition groups, with tame transvection inertia at the primes
in a finite set \(\Sigma\) away from two and unramified elsewhere.
Write \(M=\operatorname{ad}^0\bar\rho\). Suppose
\[
  H^0(F,M^\vee(1))\longrightarrow k^\Sigma,\qquad
  [A]\longmapsto (d_{\tau_v})_v,\qquad
  \bar\rho(g)A\bar\rho(g)^{-1}-A=d_g I
\]
is injective. This holds for odd class number of \(F\). Indeed
\(M^\vee(1)=\operatorname{End}(k^2)/kI\) by trace duality and the
trivial residual cyclotomic character. The additive character \(d\)
is then everywhere unramified if these values vanish, hence zero
by class field theory. Absolute irreducibility makes \(A\) scalar.
It also suffices that the residual image has no quotient of order two.

Take the same derived conventions as in
[the determinant calculation](HECKE_PRIME_DEPTH.md#the-determinant-in-the-derived-comparison).
Use pointed framed deformations unramified outside \(2\Sigma\).
Take the homotopy fibre of determinant over the cyclotomic character
globally and at each place in the finite set **before** imposing local conditions.
Slice the three global conjugation directions. Use discrete framed
local inputs with a chosen basis at each place by restriction of
the global frame. At \(v\mid2\) take the finite flat ordered
ordinary problem with variable unit of P10.1. In particular use the discrete framed ring
of pairs with \(\det\rho=\chi_{\rm cyc}\) and chosen ordinary
unit \(\alpha\) lifting one. In the notation there the minor
relations are those of the concatenation of \(\rho(\tau)-1\)
and \(\rho(F_v)-\alpha I\), for the reciprocity lifts of
\(-1,2\). At \(v\in\Sigma\)
use the tame transvection problem with variable quotient sign
\(U_v\) satisfying \(U_v^2=1\). There is no condition at a real
place. Denote the resulting derived pullback by \(\mathscr R\).
Assume \(\dim_k R/2R<\infty\) for \(R=\pi_0\mathscr R\).

**Theorem (One excess equation over an imaginary quadratic field).**
Let \(D_1,D_2\) be the two dyadic input rings. For some \(g\ge0\),
put \(B=(D_1\widehat\otimes_W D_2)[[x_1,\ldots,x_g]]\) and
\(d=8+g\). Then \(\mathscr R\) is a derived zero locus over \(B\)
of \(d+1\) elements \(f\). The ring \(R=B/(f)\) is finite over \(W\) and
\[
 \pi_i\mathscr R=0\quad(i>1),\qquad
 \pi_1\mathscr R=H_1(K_B(f))\text{ is free over }W,\qquad
 \operatorname{rank}_W\pi_1\mathscr R=\operatorname{rank}_W R .
\]
In particular a purely torsion \(R\) gives a discrete derived ring.
In this case \(R\) has socle dimension nine.

**Proof.** Work relative to the product of the two dyadic inputs.
The unrestricted framed fixed-determinant tangent has degree zero
\(Z^1(M)\) and degrees \(i>0\) given by \(H^{i+1}(M)\). Framing
uses pointed cochains and the trace on matrices is surjective even
in characteristic two. Slicing removes three directions in degree
zero since conjugation is by the full projective group.
Use [Milne, Arithmetic Duality Theorems, I.2.8, I.4.10 and I.5.1](https://www.jmilne.org/math/Books/ADTnot.pdf).
The global Euler characteristic in dimensions is \(-3\) from
the complex place. Thus \(t^0-t^1\) in dimensions is \(3-(-3)-3=3\)
globally after slicing. Each unrestricted framed dyadic target
contributes \(3-(-3)=6\), and each tame target contributes \(3\).
Each tame input has four variables and one equation by the tame
mark calculation. There is no higher global or local group
cohomology above degree two. Hence the relative tangent Euler
characteristic is \(3+3|\Sigma|-12-3|\Sigma|=-9\).

To rule out a relative tangent in degree two, the dual of the
cokernel of restriction on \(H^2\) is \(H^0(F,M^\vee(1))\) by
Poitou–Tate. The tame inputs detect it. In a basis with inertia
\(1+E_{12}\), vary \(U_v=1+t\) over \(k[t]/t^2\). Lift Frobenius
with diagonal \(U_v^{-1},U_v\) to \(k[t]/t^3\), keeping inertia
and the upper entry fixed. Since the residue norm is odd the
tame relation has error \(1+t^2E_{12}\). Pushing out by
\(\operatorname{Tr}(A\,\cdot)\) gives \(A_{21}=d_{\tau_v}\).
The pushed-out error is independent of the lifts since the
exponent sums \(0,1-\mathrm Nv\) are even. A nonzero value
therefore detects a nonzero central obstruction. This is the
finite-place argument of [P3.5](HECKE_PRIME_DEPTH.md#the-real-contribution-after-fixing-the-determinant).
The assumed injectivity proves surjectivity in tangent degree one.

Thus the relative tangent dimensions are \(g,g+9\) in degrees
zero and one. Adjoin \(g\) variables dual to a tangent basis.
This gives a surjection on \(\pi_0\) by complete Nakayama.
The remaining relative tangent lies in degree one. By
[Galatius–Venkatesh, Proposition 4.3(ii) and §4.2](https://arxiv.org/pdf/1608.07236v3)
choose \(g+9\) relative paths giving a basis on relative cotangents.
Each consists of an element of \(B\) and a nullhomotopy in
\(\mathscr R\). Attaching the corresponding one-cells gives a
tangent equivalence, hence an equivalence, as in the relative
cell argument of P3.5. This uses their formal machinery only.
The underlying module is the Koszul complex \(K_B(f)\), with
\(K_i\) in cohomological degree \(-i\).

By the local part of [P10.1](../../unpublished/hecke-blocks/hecke-companion.pdf#page=69),
\(B\) is finite free of rank sixteen over
\(P=W[[t_1,\ldots,t_d]]\), with parameter fibre
\[
 B/\mathfrak m_P B\simeq
 (k[a,b,c]/(a,b,c)^2)^{\otimes_k 2}.
\]
It is Cohen–Macaulay, with type \(3^2=9\).
Finiteness modulo two and completeness give finiteness of \(R\)
over \(W\). In \(B/2\) the \(d+1\) equations generate a primary
ideal for the maximal ideal. After a faithfully flat local extension
with infinite residue field, take \(d\) independent linear combinations
forming a parameter sequence by successive prime avoidance, and
complete to an invertible change of equations. These \(d\) form
a regular sequence. Thus the reduced Koszul homology occurs only in
degrees zero and one with equal lengths, the cokernel and kernel
of one multiplication on an Artin ring. The assertions descend.
The coefficient sequence for multiplication by two gives
\(H_i(K)=0\) for \(i>1\) by Nakayama, \(H_1(K)[2]=0\), and
\[
 0\longrightarrow H_1(K)/2\longrightarrow H_1(K/2)
     \longrightarrow R[2]\longrightarrow0.
\]
The rank formula follows since
\(\dim_k R/2-\dim_k R[2]=\operatorname{rank}_W R\).
If \(R\) is torsion the \(d+1\) equations already form a parameter
sequence in \(B\), preserving its type. \(\square\)

For a concrete residual input take \(F=\mathbb Q(\sqrt{-7})\)
and restrict the splitting representation of \(y^3-y-8\).
The cubic is irreducible modulo three, has discriminant \(-4\cdot431\)
and has a simple dyadic root. Its discriminant is a square in
\(\mathbb Q_2\), so all three roots are dyadic. The quadratic
resolvent differs from \(F\), retaining \(S_3\) and absolute
irreducibility. The only odd ramification is simple at \(431\).
Both \(2\) and \(431\) split in \(F\), and the quadratic Minkowski
bound \(2\sqrt7/\pi<2\) gives class number one. This checks the
residual inputs. Finiteness of the marked special fibre and the
automorphic comparison at this level remain to be shown.

There is an unconditional quotient at this input. Put \(k=\mathbb F_2\)
and write \(R_F\) for the classical marked ring without assuming
special-fibre finiteness. Restriction gives
\[
 R_F\twoheadrightarrow R_{\mathbb Q,431}
             \simeq\mathcal T_{\mathbb Q,431}.
\]
Indeed both rational marked primes split, and the two dyadic marks restrict
to the same base mark. The map \(G_F\to G_{\mathbb Q,\{2,431,\infty\}}\)
is onto since the quadratic extension ramifies at seven. Thus two
base lifts strictly conjugate after restriction were already strictly
conjugate before it. This gives injection on tangent spaces, hence
surjection of the complete local rings. The comparison and rank
four on the right are [Theorem B.1 at 431](../../unpublished/hecke-blocks/hecke-blocks.pdf#page=56).
The base computation gives three tangent directions. Over \(F\) one
can vary just the second dyadic mark over the dual numbers, holding
the underlying residual representation fixed. Indeed the new unit
\(1+\varepsilon\) squares to one and the inertia difference vanishes.
The tangent difference of the two marks detects this extra direction
and kills every restriction. Thus
\(\dim_k\mathfrak m_{R_F}/(2,\mathfrak m_{R_F}^2)\ge4\).
If the special fibre is finite, \(\pi_1\mathscr R_F\) therefore
has rank at least four by the **rank-four quotient**. The tangent
bound alone would not give this conclusion.

## The integral action at finite precision

Let \(C\) be a localised perfect cochain complex over \(W\) in
degrees one and two, with \(M_1=H^1(C)\) free and \(N=H^2(C)\).
Set \(E=\operatorname{End}_{D(W)}(C)\) and let \(T\subset E\) be
the commutative image of the specified Hecke operators. Use the same
operators at every precision. Write \(T_n\) for their simultaneous
image on **both** cohomology groups of \(C\otimes_W^{\mathbf L}W/2^n\).
Put \(2^s=\exp(N_{\rm tors})\), taking \(s=0\) for no torsion.
Inside \(E_{\rm fr}=E/E_{\rm tors}\) let \(L\) be the image of \(T\).
Take any \(a\ge0\) killing the saturation quotient in the sense that
\[
  2^a\big((L\otimes_W\operatorname{Frac}W)\cap E_{\rm fr}\big)
  \subset L .
\]
An upper bound can be found from any full-rank set of generators
of the rational image lying in \(L\), using Smith reduction on the
two free cohomology quotients.

**Theorem (A finite precision test with torsion).**
Suppose a surjection \(R\twoheadrightarrow T\) is given, for any
finite \(W\)-algebra \(R\). For \(n\ge a+s+1\) it is an
isomorphism if and only if
\[
 \operatorname{length}_W(R/2^{s+1}R)
 \le \operatorname{length}_W(T_n/2^{s+1}T_n).
\]
Sufficiency holds for any \(n\ge1\). If the cohomology is purely
torsion and nonzero then \(T_s=T\) and this smaller precision suffices
in both directions.

**Proof.** Over a DVR the complex is noncanonically the sum of
its shifted cohomology modules. Thus as a \(W\)-module
\[
 E\simeq \operatorname{End}(M_1)\oplus\operatorname{End}(N)
        \oplus\operatorname{Ext}^1_W(N,M_1).
\]
The Ext summand is a square-zero ideal invisible on integral
cohomology. In particular \(2^s E_{\rm tors}=0\).
Here \(E_{\rm fr}\) is the endomorphism space on the two free quotients by the direct sum decomposition over \(W\). The action of \(E/2^nE\) on the two reduced cohomology groups
is faithful. Here are the details that matter at unequal exponents.

* The coefficient sequence gives \(M_1/2^n\) and \(N[2^n]\)
  as the two successive pieces in degree one, and \(N/2^n\)
  in degree two. These sequences split as modules using the chosen
  decomposition of \(C\).
* Test a map \(W/2^i\to W/2^j\) between summands of \(N\).
  When \(j\le i\), reduction on cokernels reads its parameter
  modulo \(2^{\min(n,j)}\). When \(j>i\), write its value at one
  as \(2^{j-i}b\). On the source kernel generator
  \(2^{\max(i-n,0)}\) the image vanishes precisely when
  \(2^{\min(n,i)}\mid b\). In each case exactly the multiples of
  \(2^n\) in the Hom group disappear. Maps out of a free summand
  are read on cokernels and maps from torsion to free vanish.
* A class \(m\in M_1/2^i M_1\) in the Ext term has off-diagonal
  action \(2^{\max(n-i,0)}m\bmod 2^n M_1\) on that generator.
  Indeed in the resolution with differential \(2^i\) reduced
  modulo \(2^n\), the kernel generator is \(t=2^{\max(n-i,0)}\).
  It corresponds under the connecting map to
  \(2^i t/2^n=2^{\max(i-n,0)}\) in \((W/2^i)[2^n]\).
  The cochain representing the Ext class acts on \(t\), so
  exactly the multiples of \(2^n\) in the Ext group disappear.

Consequently \(T_n=T/(T\cap 2^n E)\). For \(t\in T\cap 2^nE\),
write \(t=2^n e\). If \(n\ge a+s+1\) there is \(t'\in T\)
agreeing with \(2^a e\) on the free quotient. Thus
\(t=2^{n-a}t'\in2^{s+1}T\). This proves necessity.
For sufficiency let \(I=\ker(R\to T)\). Equality of lengths
in the chain of surjections implies \(I\subset 2^{s+1}R\).
If \(2^{s+1}r\in I\), the image of \(r\) is torsion and is
killed by \(2^s\). Hence \(I=2I=0\).
For purely torsion cohomology \(M_1=0\) and \(2^s E=0\).
\(\square\)

The [coefficient checker](hecke-slice-profiles/replay/check_bianchi_coefficients.py)
tests both maps over \(\mathbb Z_2\) by enumerating the kernel in
the reduced resolution. Run it with Python 3. For \(1\le i,j\le8\)
and \(1\le n\le9\) it checks 13482 cyclic maps and 4590 distinct
off-diagonal cases. These tests use no Bianchi Hecke data.

Both the precision and the action matter. For
\(C=W[-1]\oplus(W/2)[-2]\) the nonzero off-diagonal Ext class
acts trivially on integral cohomology and nontrivially in degree
one modulo two. Also \(W/2^{s+1}\to W/2^s\) for \(s>0\) agrees
modulo \(2^s\) without being an isomorphism.

In the purely torsion case the finite test, when passed for the
marked Galois ring above, identifies two discrete objects.
Indeed \(R\) is then torsion, so \(\mathscr R\) is discrete.
The connective endomorphism algebra of \(C\simeq N[-2]\) is
also discrete since negative Ext vanishes. The comparison with
the Hecke image in those endomorphisms therefore has no positive
homotopy left to check. This says nothing about identifying
independently defined degree-raising derived Hecke operators.

## Why ordinary graded freeness cannot transfer

Assume now that \(X=C[2]\) has an action of \(\mathscr R\)
in the derived module sense and that the action of \(R\) in
\(D(W)\) admits a perfect duality
\[
         X\simeq \mathbf R\operatorname{Hom}_W(X,W)[1].
\]
Require compatibility with the \(R\)-action, allowing a local
adjoint involution on \(R\). For a three-manifold one would use
Poincaré–Lefschetz duality after killing the boundary, and must
check adjoints on the entire marked action. Self-duality of the
abstract residual representation by itself is insufficient.

**Theorem (The dual generator obstruction).**
Under these assumptions a nonzero \(X\) cannot be free of finite
positive rank over \(\mathscr R\) on generators in degree zero.
This also excludes freeness of its graded homotopy on such
generators for an action lifted to derived modules.

**Proof.** Write \(K=K_B(f)\) for the underlying \(B\)-complex.
We claim that \(H^1(\mathbf R\operatorname{Hom}_W(K,W))\)
has nine minimal \(R\)-generators. Let \(\omega=\operatorname{Hom}_P(B,P)\).
For each parameter \(t_i\) choose a monic distinguished polynomial
\(g_i(t_i)\) vanishing in \(R\). For example, lift multiplication
by \(t_i\) on a minimal finite \(W\)-generating set of \(R\) to a
matrix over \(W\) and take its characteristic polynomial. Its
reduction is a power of the variable. Put \(P'=P/(g_1,\ldots,g_d)\).
These polynomials are a regular sequence and \(P'\) is finite free
and self-dual over \(W\) by the pairing extracting the coefficient
of the top monomial in the reduced polynomial basis.

Each \(g_i\) lies in \((f)\), so multiplication by it on \(K\)
is nullhomotopic over \(B\) by exterior multiplication by a
linear combination of Koszul generators. Successive cones give
\[
 K\otimes_P P'\simeq\bigoplus_{i=0}^d K[i]^{\binom di}
 \quad\text{in }D(B).
\]
The dual of \(K\) has cohomology only in degrees zero and one
since \(H^{-1}(K)\) is free. Hence the degree \(d+1\) cohomology
of the \(W\)-dual on the left is precisely the claimed degree-one
module from the last summand. On the other hand the left complex
is finite free over \(W\). Dualising its last Koszul differential
computes that same module as
\[
 \operatorname{Hom}_W(B\otimes_P P',W)/(f)
       \simeq \omega/(g,f)\omega = \omega/(f)\omega .
\]
These are module identifications, using the dual action by
precomposition. Modulo the maximal ideal of \(B\) the dimension
is the socle dimension of the parameter fibre, namely nine.

If \(X\) were the sum of \(b>0\) copies of the regular derived
module, \(H^0(X)\) would need \(b\) generators and its identified
dual would need \(9b\), impossible even up to involution.
For a graded free basis in degree zero, choose representatives
in \(H^0(X)\). The resulting map from the sum of free derived
modules induces an isomorphism on homotopy and is an equivalence.
\(\square\)

The distinction is visible even in a parameter quotient. Take
\(f=(t_1,\ldots,t_d,2)\). The resulting discrete ring is the
sixteen-dimensional parameter fibre above. Its linear dual has
nine generators. The tuple with last entry replaced by zero
gives equal free ranks sixteen in homotopy degrees zero and one.
These are algebra examples, with no Bianchi realisation asserted.

There is also a test requiring no coherent action. If \(R=T\)
is purely torsion and the faithful \(N\) has a perfect symmetric
\(W\)-linking pairing with self-adjoint \(T\)-action, put
\(b=\dim_k N/\mathfrak m_T N\). Each \(t\in\operatorname{soc}T\)
gives the symmetric form \((x,y)\mapsto\langle tx,y\rangle\)
on this quotient with values in \((\operatorname{Frac}W/W)[2]\simeq k\).
The assignment is injective by perfectness and faithfulness.
Thus \(9\le b(b+1)/2\), forcing \(b\ge4\). An alternating
pairing is not assumed.

### The missing arithmetic comparison

At the restriction of the 431 system to \(\mathbb Q(\sqrt{-7})\),
the next test is the localised differential in degrees one and two,
including the elementary divisors at two and both ordinary marks.
One needs the full marked Galois representation into the Hecke
image, finiteness of the special fibre and matching lengths in
the finite precision test. Even then a comparison with a geometric
derived action would require constructing a compatible nonfree
module and its operations. No such arithmetic comparison is claimed.
