# The split dyadic problem over an imaginary quadratic field

At the restriction of the level-431 system to \(\mathbb Q(\sqrt{-7})\)
the proposed integral comparison fails for the effective constant
coefficient complex. The marked equations allow at most 32 dimensions
modulo two. The selected Hecke action attains this bound and even
matches the predicted quadratic products. At precision 256 its kernel
of multiplication by two needs **three generators**. Equality with the
Galois ring would allow at most two. The calculation below proves
this obstruction without assuming a marked representation into the
full derived Hecke image.

The [comparison on rational traces](HECKE_BIANCHI_MARKS.md)
keeps the two dyadic marks independent, computes the integral
kernel on the selected Hecke side and gives a dichotomy for
the kernel of any full marked surjection at this field.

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
For the stronger input at split two and the descent to the effective
level see [the full image argument](HECKE_BIANCHI_MARKS.md#the-full-image-and-the-local-tests).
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
finite-place argument of [P3.4](HECKE_PRIME_DEPTH.md#the-real-contribution-after-fixing-the-determinant).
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
cell argument of P3.4. This uses their formal machinery only.
The underlying module is the Koszul complex \(K_B(f)\), with
\(K_i\) in cohomological degree \(-i\).

By the local part of [Volume I, paper 2, Theorem P10.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex),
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
residual inputs. The marked special fibre is bounded below in the next calculation and bounded above in the following section.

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
four on the right are [Volume I, paper 1, Theorem B.1 at 431](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex).
The base computation gives three tangent directions. Over \(F\) one
can vary just the second dyadic mark over the dual numbers, holding
the underlying residual representation fixed. Indeed the new unit
\(1+\varepsilon\) squares to one and the inertia difference vanishes.
The tangent difference of the two marks detects this extra direction
and kills every restriction. Thus
\(\dim_k\mathfrak m_{R_F}/(2,\mathfrak m_{R_F}^2)\ge4\).
Since finiteness is proved below, \(\pi_1\mathscr R_F\) therefore
has rank at least four by the **rank-four quotient**. The tangent
bound alone would not give this conclusion.

## The marked special fibre at 431

Write \(o=(1+\sqrt{-7})/2\), \(K=F(r)\) with \(r^3-r-8=0\),
and \(W=\mathbb Z_2\). Use the two variable tame signs and the two
independent dyadic units throughout. In the rest of the note a
suffix \([2]\) on a module denotes the kernel of multiplication by
two, and \(\mu\) counts generators over the indicated local ring.

**Theorem (A finite upper bound and one remaining equation).**
The marked ring \(R_F\) has relative cotangent dimension seven and
\(\dim_k R_F/2\le32\). It has a presentation \(S/(f)\) with \(S\)
finite free over \(W\) of rank at most 32. If the upper bound is attained, then
\[
  \mu_{R_F}(R_F[2])\le1,\qquad
  \mu_{R_F/2^n}((R_F/2^n)[2])\le2\quad(n\ge1).
\]
No automorphic length or Galois representation with Hecke coefficients
is used here.

**Proof.** The trace-zero matrices form the permutation module on
\(E_{12},E_{21},I+E_{12}+E_{21}\), whose sum is \(I\).
Apply Shapiro and Kummer theory to the global cocycle. Conjugation
by a matrix of trace one removes the class of \(-431\) since conjugation
on an order-three residual matrix interchanges it with its inverse
exactly on odd permutations, and the two differ by \(I\).
At each prime above 431 the trace condition on a tame generator
annuls the sum of the two exchanged coefficients. This sum is the
Kummer character on the square of that generator at the ramified
prime of \(K\). Thus valuations are even except at the two simple
primes over 431. At the dyadic places this uses the finite flat unit
test on each entry. Conversely the unit characters give all local
tangents since the six minors in P10.1 have no linear terms.
The tame trace test suffices because the residual transvection
gives a basis \(((\rho(\tau)-1)v,v)\) and the tame equation
recovers the quotient sign. The marks at two are free tangents.

The [field calculation](hecke-slice-profiles/replay/check_bianchi_431_galois.py)
certifies \(\mathrm{Cl}(K)=C_2\) by PARI's bnfcertify.
The roots of unity have order two and the unit rank is two.
The two primes of \(F\) have generators \(\pi=11+10o\) and its
conjugate, each odd at just one simple prime and even at the
ramified primes. Modulo \(-431\), take the five Kummer coordinates
\(a,b,x,y,c\) in order on \(-1,\pi\), the two fundamental units in
the checker, and a generator of the square of a nonprincipal ideal.
Independence and spanning follow from valuations and the exact
sequence from units modulo squares to even-valuation classes to
the class group killed by two.

Here are the dyadic unit residues modulo eight after removing
even valuations by powers of four. Order the three coordinates
by \(2r+1=1,3,7\bmod8\) at each place independently.

| \(2o+1\bmod8\) | \(2r+1\bmod8\) | \(a,b,x,y,c\) |
|---|---|---|
| 7 | 1 | 7,1,3,1,1 |
| 7 | 3 | 7,1,1,5,3 |
| 7 | 7 | 7,1,5,5,3 |
| 5 | 1 | 7,7,3,5,1 |
| 5 | 3 | 7,7,1,3,3 |
| 5 | 7 | 7,7,5,7,3 |

The bits for reciprocity at \(-1,2\) select residues
\(\{3,7\},\{3,5\}\), respectively. Subtract the ordinary unit
from the second matrix at each place and denote its resulting
diagonal entry by \(z,h\), respectively. The two linearised
concatenations are
\[
 M=\begin{pmatrix}a+c&x+c&z&y+c\\0&a+c&x&z\end{pmatrix},
\qquad
 N=\begin{pmatrix}a+b+y+c&x+y+c&h&y+c\\0&a+b+y+c&x+y&h\end{pmatrix}.
\]
At 431 choose Frobenius with trivial residual image by adjusting
by inertia. The tame relation forces the exchanged coefficients
on it to agree. Their common value gives the quotient diagonal,
read at the ramified prime of \(K\) by the quadratic residue of
the unit part. **Remove powers of \(-431\)**, the square of a local
uniformiser. Dividing by the opposite sign changes a residue bit.
At \(o=42,390\bmod431\) the readings are \(a+b+y,a\).
In particular the second sign square gives \(a^2\) in degree two.

In the polynomial ring in these seven variables the twelve minors
and \(a^2\) give Hilbert function \((1,7,15,9)\) and zero in degree
four. The checker reduces this ideal over \(k\). The other square
adds nothing since \((b+y)^2\) is the sum of the first minors.
The associated graded ring of \(R_F/2\) is a quotient, proving
finiteness. In particular the earlier excess calculation applies
and the derived first homotopy has rank at least four.

To see why **one** equation remains, work in \(B\) of that calculation.
Modulo two it has cotangent dimension \(14+g\) by P10.1.
Select \(7+g\) independent linear parts among the \(9+g\) cuts,
by an invertible change. After these cuts the degree-two relations
from the ambient ring are exactly the span of the twelve minors
above. Indeed, eliminate the linear variables in the ambient power
series ring before imposing the minors, which start in degree two.
The square \(a^2\) is independent of that span by the dimension
15 in degree two. Lift the actual tame sign equation to this
intermediate ring. It belongs to the ideal of the last two cuts,
and some coefficient is a unit since both cuts have zero linear
part modulo two. Use it as the penultimate cut. This gives
\(S/2\) of length at most 32. The \(8+g\) cuts together with two
are a system of parameters in the Cohen–Macaulay ring \(B\), so
\(S\) is finite free over \(W\). For any ideal \(I\subset S\),
multiplication by two gives an injection
\((S/I)[2]\hookrightarrow I/2I\), an isomorphism if \(I\subset2S\).
If \(\dim_k R_F/2=32\), equality of lengths forces \(f\in2S\).
Apply the isomorphism to \((f)\) and \((f,2^n)\). The hypothesis
of equality matters since a submodule of a cyclic module can have
several generators. \(\square\)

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

## The automorphic calculation at 431

Use trivial central character, constant weight-two coefficients and the
**effective** group \(\Gamma=\Gamma_0((431))\) in
\(\mathrm{PGL}_2(\mathcal O_F)\). The two dyadic operators are the
hyperspecial \(T_v\), or equivalently their ordinary units, the unique
roots congruent to one of \(X^2-T_vX+2\). The inverse formula is
\(T_v=\alpha_v+2/\alpha_v\). No extra diamond variables or finite-level
Iwahori torsion at two are included. Take the residual system given by
restriction, using the spherical operators and the two normalised
Atkin–Lehner signs at 431. Write \(T\) for the image in \(D(W)\).
For the calculation use its subalgebra \(T^\circ\) generated by the
thirteen spherical operators at the following principal primes in the order shown.
\[
 3,\ o,\ 1-o,\ 1+2o,\ 3-2o,\ 5,\ -1+2o,\ -5+2o,\
 3+2o,\ -3+4o,\ -1+4o,\ -5+4o,\ 1+4o .
\]
This choice makes the obstruction independent of any claim that a
finite list already generates the full image.

**Theorem (The two-degree calculation at the split level).**
The localised complex \(C\) has a perfect duality
\(C\simeq\mathbf R\operatorname{Hom}_W(C,W)[-3]\).
Its integral cohomology is
\[
 H^1=W^4,\qquad
 H^2=W^4\oplus C_2^{18}\oplus C_4^4\oplus C_8^2
                 \oplus C_{16}^2\oplus C_{128}^2 ,
\]
where \(C_d=W/dW\). All other groups vanish. The spherical and
sign operators are self-adjoint. The algebra \(T^\circ/2\) has
Hilbert function \((1,7,15,9)\), and
\[
  \mu_{T^\circ}(T^\circ[2])=2,\qquad
  \mu_{T^\circ/256}((T^\circ/256)[2])=3 .
\]

**Proof. Boundary and stabilisers.** First localise at the eigenvalue
one modulo two for \(T_{(3)}\). The cubic is irreducible modulo three
and three is inert, so the residual trace of the squared three-cycle
is one. Let \(Y\) be the compact Borel–Serre manifold with boundary
for the determinant-one subgroup in the effective group. That subgroup is
torsion-free at this level. A nonidentity finite-order element in
the projective determinant-one group would have trace \(0,\pm1\)
on a determinant-one lift. Its characteristic polynomial cannot
have an eigenline modulo 431 since \(-1,-3\) are nonsquares.
The quotient acting on \(Y\) is \(G=C_2\), represented by
\(\operatorname{diag}(-1,1)\). Use homotopy invariants of cellular
cochains, including boundary cochains. This retains even stabilisers.

The four cusps are labelled by whether each reduction is infinity.
Indeed upper translations give all finite shifts independently by
the Chinese remainder theorem. At each cusp the correspondence at
three has two pieces, of degrees one and nine on one leg and nine
and one on the other. These are the two translation orbits at
three, since the width is prime to three. Both return to the same
cusp. To see the action in cusp coordinates choose an integral
unimodular frame taking infinity to that cusp. After returning the
image by a level element, the triangular map has diagonal ratio
\(3\) or \(1/3\), up to a unit. The return preserves the two
level flags. On the cohomology of the translation lattice modulo
two both scalings are identity. The unit quotient is unchanged,
and the transfer indices are odd. Thus the sum acts by zero on
the associated graded of the cusp group cohomology
spectral sequence over \(k\). This kills the boundary after
localisation, also integrally by finite generation in each degree.

There is a second check for duality. Every nontrivial point
stabiliser is \(C_2\), represented by a determinant-minus-one
involution with eigenvalues \(1,-1\). Its axis joins rational
cusps. Its centraliser fixing the endpoints acts through units
on both eigenlattices, hence gives just the involution projectively.
An endpoint interchange would fix a point of the axis and enlarge
the finite stabiliser. Thus the fixed locus upstairs consists of
disjoint intervals, with endpoints on the boundary. This also follows
at a cusp from the fixed points of negation on its translation torus.

For either absolute or relative cellular cochains the Tate complex
for \(G\) reduces to the fixed intervals. In fact the kernel of
restriction to the fixed set has a finite filtration by free
cell orbits, with zero Tate complex. In the pullback and transfer
at three only fixed sheets survive. One can see this on an
equivariant subdivision of the covering correspondence, where
nonfixed lifts above a fixed cell are exchanged in pairs. There
are exactly two fixed neighbours, the two eigenlines over
\(\mathbb F_9\). For the stabiliser matrix \(s\) take the projectors
\(e_\pm=(1\pm s)/2\). The maps \(1+2e_\pm\) are integral of
determinant three, preserve the level flags, and represent these
two sheets. They commute with \(s\) and preserve both endpoints.
Thus on fixed intervals both maps return to the same component
with degree one, also relative to endpoints. Their sum vanishes
on Tate cohomology. This argument uses the principal prime
\((3)\), so clearing the projector denominators introduces no
other Hecke correspondence.

Consequently after this localisation the norm from homotopy
coinvariants to homotopy invariants is an equivalence for both
complexes. More explicitly one may split the \(T_{(3)}\)-primary
idempotent on the bounded upstairs complexes in the equivariant
derived category. Their endomorphism modules in degree zero are
finite over \(W\) by the finite-group spectral sequence. Taking
Tate commutes with the splitting. Homotopy invariants are bounded
below and homotopy coinvariants bounded above, hence their common
value is perfect over \(W\). Equivariant Poincaré–Lefschetz duality
on \(Y\), followed by duality between coinvariants and invariants,
gives the claimed duality after boundary elimination. For
correspondences use the subgroup of the determinant-one group
cut out by the additional flag, with the same determinant quotient
on both legs. Equivalently take the equivariant maps up to the
deck identifications on the two covers. Transfer and restriction
are adjoint and the norm is natural. The transpose double coset is
the original one up to a central scalar at spherical primes.
The two normalisers square to central scalars in the level double
coset. Thus each mark and each ordinary root is self-adjoint.
The first localisation kills degree zero since \(T_{(3)}=10\) on
constants. Duality, torsion-freeness in degree one and the relative
coefficient sequence leave just degrees one and two.

**Relative symbols.** The
[automorphic checker](hecke-slice-profiles/replay/check_bianchi_431.py)
works first with the entire relative group in degree one.
Put \(S_0=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\),
\(D=\operatorname{diag}(-1,1)\), and write \(t_b\) for translation.
Use the [presentation of Kızılaslan–Şengün, §4.1](https://eprints.whiterose.ac.uk/id/eprint/135164/1/kizilaslan_sengun_revised.pdf#page=8)
and adjoin \(D\), commuting with \(S_0\) projectively and inverting
translations. By relative Shapiro the coefficient module is functions
on the cosets, indexed by bottom rows in
\(\mathbb P^1(\mathbb F_{431})^2\) using \(o=42,390\).
Normalise a relative cocycle to zero on the stabiliser of infinity
by subtracting its boundary primitive. The remaining value \(v\)
on \(S_0\) determines it uniquely. In right row notation put
\(A=S_0t_1,\ B=S_0t_{1-o},\ L=B S_0t_o\). The relations are
\[
 v(sD)=v(s),\quad v(sS_0)=-v(s),\quad
 \sum_{j=0}^2v(sA^j)=0,\quad
 v(s)+v(sB)+v(sL)+v(sLB)=0 .
\]
In particular a sign conflict imposes \(2v=0\). These equations
present the relative degree-one functor at **every** precision.
For a prime generator \(d\) apply the triangular representatives
\(\operatorname{diag}(d,1)\) and
\(\left(\begin{smallmatrix}1&b\\0&d\end{smallmatrix}\right)\),
\(b\bmod d\), to the unimodular edge from infinity to zero.
Reindex after the coset frame \(g\) by writing \(\alpha g=g'\alpha'\).
Then \(g'\) has bottom row projectively that of \(g\,\mathrm{adj}(\alpha')\)
at the level. Subdivide the edge ending at \(b/d\) by Euclidean
division. The first subdivision matrix is
\(\left(\begin{smallmatrix}d&-b\\0&1\end{smallmatrix}\right)t_q\)
on rows, for the first quotient \(q\). Invert the remainder and
iterate. This is the formula in decom and image. The test on
the norm of every remainder is exact.

After identifying signed columns and removing repeated equations,
the matrix has size \(77774\) by \(46658\) and binary nullity 196.
For clarity, let \(H\) be this matrix and let \(Y_i\) be independent
modulo two with \(HY_i=0\bmod 2^{s_i}\). At height \(j\) reduce
the errors \(HY_i/2^{s_i}\) in the binary cokernel using the same
linear section on the image. Keep the independent errors, in
increasing order of \(s_i\). A dependent column of height \(j\)
lifts by adding the corresponding \(2^{j-s_i}Y_i\) and a binary
correction times \(2^j\). This is Smith elimination by induction.
The scaled columns \(2^{j-s_i}Y_i\) generate the kernel at precision
\(j\), and a combination lifts exactly when its error vanishes in
the cokernel. Retaining earlier independent errors allows every
choice of lower digits. The checker verifies the original equations
at each step through 15.

**Localisation and free rank.** For the first four operators project
onto the generalised eigenvalue one modulo two by characteristic
polynomials and the Chinese remainder theorem. Lift the product of
these projectors by raising to 256 at precision eight. Its square
equals itself. The successive dimensions of the reductions to
precision one of symbols lifting through \(j=1,\ldots,8\) are
\[
                 32,\ 14,\ 10,\ 8,\ 6,\ 6,\ 6,\ 4 .
\]
For the lower bound on free rank use cyclic base change of the four
characteristic-zero points at 431. See the [local base change rules
of Şengün–Tsaknias, §1](https://arxiv.org/pdf/1310.5385#page=1)
and the [weight-two cohomological identification in Cremona–Pacetti](https://www.famaf.unc.edu.ar/~apacetti/papers/curves.pdf#page=4).
At 431 both places are split and the conductor exponent stays one.
Unramified parameters remain unramified at seven. Neither a self
twist nor an identification by the quadratic twist of \(F\) is
possible since that twist introduces ramification at seven.
Thus the four cuspidal base changes are distinct and all have
the stated residual system. This exhausts the four liftable classes
at precision eight. The coefficient sequence now gives exactly the
displayed elementary divisors. A model over \(W\) consists of four
free terms in each degree and one differential \(2^j\) from degree
one to degree two for each cyclic summand of that order.

There is no further local splitting. On the 32-dimensional binary
space the thirteen residual differences generate a nilpotent ideal
of fourth power zero. Their common kernel has dimension four.
The simultaneous commutant has dimension 39 and restricts to
scalars on that kernel, as checked by solving the commutation
equations. Any nonzero invariant direct summand meets the kernel,
so a commuting idempotent is zero or one. Duality and Nakayama
detect any further Hecke summand in degree one modulo two. The
rank-four base changes identify the residual system on this
unique block. The two dyadic operators differ by a map of rank 18
on that binary space.

**The image and the invisible maps.** For these cohomology groups
the ambient Ext ideal of the finite precision theorem is
\[
  C_2^{72}\oplus C_4^{16}\oplus C_8^8\oplus C_{16}^8\oplus C_{128}^8 .
\]
It is essential to retain its off-diagonal action on coefficients.
Here the map from the derived Hecke image to the integral
cohomology image is injective for a separate reason. A pure
Ext endomorphism dualises to a map from the free quotient of
\(H^2\) into its torsion. In the split model this is the isomorphism
\[
 \operatorname{Ext}^1_W(N,M_1)
 \simeq\operatorname{Hom}_W(M_1^\vee,\operatorname{Ext}^1_W(N,W)).
\]
A nonzero such map is visible on the dual cohomology, hence a
self-adjoint pure Ext element is zero. This applies to every
polynomial in the commuting self-adjoint operators. It does not
supply a Hecke-equivariant splitting. Similarly at precision eight
perfect duality over the self-injective ring \(W/256\) makes the
action on degree one alone faithful on the simultaneous image.

In the Smith coordinates the checker computes \(X_{ij}\) from
the image of \(Y_j\) modulo \(m_j=2^{\min(s_j,8)}\), expanding
in the unscaled \(Y_i\) by inverting a unit minor. One has
\(m_j\mid m_i X_{ij}\). Thus the action on the actual generators
\((256/m_j)Y_j\) has entries \(m_iX_{ij}/m_j\bmod m_i\).
Ordinary matrix products with column reductions give composition
in unscaled coordinates. To test equality embed each matrix
additively as \(X\,\mathrm{diag}(256/m_j)\bmod256\).
Left multiplication in this embedding is ordinary matrix
multiplication. The checker verifies the inverse maps onto the
projected summand with the divisibilities in both directions.

The last four projected columns lift through precision 15.
Their reductions at eight span the reduction of \(H^1(C)\),
since \(15-8=7\) kills the torsion in the coefficient sequence.
On these four columns the generated algebra modulo two has
dimension four. In characteristic zero it acts diagonally on
the four base changes. The rank is therefore four and the image
on the free lattice is saturated, by the four independent
reductions. The adjoints give the same saturation on both free
quotients together. Thus \(s=7,a=0\) in the finite precision
theorem and the simultaneous image is exactly \(T^\circ/256\).

Starting at the identity, adjoin products with the thirteen
operators while the additive span grows, using binary Smith
pivots in the embedding above. The resulting image has length
86 and the following cyclic multiplicities.

| exponent \(j\) in \(2^j\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| multiplicity | 17 | 5 | 2 | 2 | 0 | 1 | 1 | 4 |

The action at precision one has dimension 32, so detects the
entire reduction of this algebra. The dimensions of successive
radical powers are \(32,31,24,9,0\). Choose 32 products independent
at precision one. They generate by Nakayama. For their embedded
matrices take successive inverse images of divisibility by
\(2^j\) through \(j=7\) on the coefficient lattice. Divide the
resulting matrices by 128 and reduce modulo two. Their span
has dimension 32 and left multiplication by all thirteen residual
differences gives a span of dimension 29. This gives
\(32-29=3\) generators for the kernel of two at precision eight.
Restricting to the kernel on the four free columns removes the
four order-256 summands' elements of order two, by saturation.
What remains is exactly \(T^\circ[2]\), since the torsion exponent
divides 128. Its radical layers have cumulative dimensions
\(28,26,19,4,0\), giving \(28-26=2\) generators. \(\square\)

### What does match modulo two

There is a check stronger than agreement of Hilbert functions with
an upper bound. Let each operator denote its residual difference
in the cotangent space of \(T^\circ/2\). The field calculator reads
the eleven odd traces in list order as
\[
 b,\ a+b+x,\ a+x,\ 0,\ c,\ a+x,\ a+b+x,\ 0,\ 0,\ x,\ x+y .
\]
For a three-cycle the derivative of trace is the sum of all three
coefficients, read on its cube. For a transposition it is the sum
of the exchanged coefficients, read on its square. These are
ordinary quadratic residues at the corresponding primes of \(K\).
The mark at \(1-o\) contributes \(z+x+y+c\), that at \(o\)
contributes \(h+x+c\). The order matters since \(2o+1\equiv7\)
at \(1-o\). The operator calculation in traces_and_minors verifies
these linear dependencies and the twelve minors and tame square
modulo the radical cube. The resulting seven variables generate,
and equality of dimensions identifies the **associated graded of
the selected image modulo two** with the displayed homogeneous
upper algebra. This test does not construct a global Galois lift.

## The integral obstruction

**Theorem (Failure of the split marked comparison at 431).**
For the effective complex and local conditions above there is
no integral isomorphism \(R_F\simeq T\). This holds also for any
intermediate Hecke image containing \(T^\circ\) on this same
complex. In particular a derived comparison inducing that
degree-zero identification is impossible.

**Proof.** Any such image has reduction of dimension at least
32 by its action on degree one modulo two. An isomorphism would
force the Galois bound to be attained. The selected operators
then already span the full reduction, and Nakayama forces the
image to equal \(T^\circ\). But at precision 256 the kernel of
two needs three generators, whereas \(S/(f,256)\) permits at most
two. Equivalently the integral kernels need two and at most one,
respectively. This contradiction requires no generation conjecture
for the full image and no assumed map from the deformation ring.

If a surjection \(R_F\to T\) is constructed, the same equalities
modulo two give \(T=T^\circ\) and \(R_F=S/(f)\) with \(f\in2S\).
The kernel \(J\) of \(S\to T\) lies in \(2S\) and \(J/2J=T[2]\),
so it needs exactly two generators. The length test must fail,
with \(\operatorname{length}(R_F/256)\ge87\) against 86. This
isolates an extra integral relation even in that case. \(\square\)

Run the two linked checkers from the replay directory with
Sage 10.9, PARI/GP, g++ and M4RI. No precomputed Hecke table is read.

    sage -python check_bianchi_431_galois.py
    sage -python check_bianchi_431.py
    python3 check_bianchi_coefficients.py

These are internal computations and proofs. The most useful
independent checks are the equivariant fixed-sheet transfer,
the relative pointed determinant count and a second implementation
of the unequal-exponent action. The remaining arithmetic question
is whether the full image carries the specified marked representation
at all, and whether a compatible nonfree action exists **through
a proper quotient**. The obstruction does not rule out such an
action. It concerns this minimal marked problem and effective level,
without any conclusion about other Bianchi levels or modified
deformation conditions.
