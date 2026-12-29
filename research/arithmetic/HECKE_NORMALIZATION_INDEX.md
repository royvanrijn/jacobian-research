# A three-halves lower bound for the new Hecke index

Let \(N\ge1\), let \(p\) be any prime and let \(k\ge2\) be integral. Write
\(\Gamma=\Gamma_1(N)\), and let \(S=S_k^{\rm new}(\Gamma)\) be the span
of the normalized cuspidal newforms of conductor \(N\), with all
nebentypus characters. We use that these forms are simultaneous
eigenforms for all \(T_s\) with first coefficient one, as in the
definition of a normalized newform. Put \(d=\dim_{\mathbb C}S\).
Take the full order
\[
 T=\mathbb Z[T_s|_S:s\ge1]\otimes_{\mathbb Z}\mathbb Z_p,\qquad
 O=\widetilde T\ \text{in}\ T[1/p].
\]
In particular we include \(T_p\) and every \(U_\ell\) for \(\ell\mid N\).
Let \(r\) be the size of any fixed finite generating set of \(\Gamma\)
and put
\[
 C=r^2(p^3+p^2+p+1).
\]
Such a set exists since \(\Gamma\) has finite index in the
two-generator group \({\rm SL}_2(\mathbb Z)\). For instance, take representatives
\(t\) for \(\Gamma\backslash{\rm SL}_2(\mathbb Z)\) including \(1\).
Use \(tg(t')^{-1}\) for each standard generator \(g\) or its inverse,
where \(\Gamma tg=\Gamma t'\). Multiplying these transitions along
a word in \(\Gamma\) recovers the word.

**Theorem HI1 (Smith factors of the new Hecke order).**
Write \(p^{e_1},\ldots,p^{e_D}\) for the invariant factors of \(T\subset O\)
in increasing order, retaining the units. Then
\[
 \#\{i:e_i<m\}\le Cm^2\quad(m=1,2,\ldots),\qquad
 e_i\ge\left\lceil\sqrt{i/C}\right\rceil-1.                    \tag{1}
\]
In particular
\[
 \boxed{\displaystyle
 v_p([O:T])\ \ge\ \sum_{i=1}^{d}
       \big(\lceil\sqrt{i/C}\rceil-1\big)
 \ \ge\ \frac{2d^{3/2}}{3\sqrt C}-d.}                           \tag{2}
\]
Thus \(v_p([O:T])\gg_{N,p}d^{3/2}\) as \(d\) grows, including when
\(p\mid N\). For \(d=0\) the sum and valuation are zero. The asymptotic
does not assert a positive lower bound for every small dimension.
For example, a rank-one order over \(\mathbb Z_p\) has index one.

The key is to lift **words** in the Hecke operators to integral
matrices. Each block remains a sum of symmetric powers, even when the
lifts do not commute. An ambient congruence of words forces a congruence
in \(O\) by integrality. This direction avoids choosing a newspace
projector, controlling its denominator or identifying a cohomology
lattice with a Fourier lattice.

## Symmetric powers at finite precision

Let \(V_n=\mathbb Z_p[X,Y]_n\) be the homogeneous polynomials of degree
\(n\ge0\), with basis \(b_i=X^{n-i}Y^i\), \(0\le i\le n\). Write
\(\rho_n(g)\) for the operator
\[
 P|g=P(aX+bY,cX+d'Y),\qquad
 g=\begin{pmatrix}a&b\\ c&d'\end{pmatrix}.
\]
This is a right action, so applying \(g\) and then \(h\) gives \(gh\).
Let \(E_n=\operatorname{End}_{\mathbb Z_p}(V_n)\).

**Lemma HI2 (A saturated lattice of approximations).**
For every \(m\ge1\) there is a saturated submodule \(L\subset E_n\)
of rank at most \((p^3+p^2+p+1)m^2\) such that
\[
           \rho_n(g)\in L+p^m E_n\qquad(g\in M_2(\mathbb Z_p)). \tag{3}
\]

*Proof.* By homogeneity it suffices to treat primitive matrices, those
having a unit entry. Zero acts by zero for \(n>0\) and by the identity
for \(n=0\). Group the primitive reductions by their projective class
in \(\mathbb P^3(\mathbb F_p)\), removing a unit scalar. In each class
fixed left and right changes in \({\rm GL}_2(\mathbb Z_p)\) bring its
chosen residue representative to \(I\) or \(E_{11}\) modulo \(p\).
Undoing the changes acts by integral automorphisms on the operator
space. It suffices to give a rational subspace of dimension at most
\(m^2\) per class containing integral approximations modulo \(p^m\).

At \(I\), for \(A,B,F,H\in\mathbb Z_p\) substitute
\[
       X\mapsto (1+pA)X+pB Y,\qquad
       Y\mapsto pF X+(1+pH)Y .
\]
Keep total degree less than \(m\) in the four perturbations. The
discarded terms are integral multiples of \(p^m\). The coefficient
on the diagonal \(b_i\mapsto b_{i+s}\) with \(s=u-v\), from \(u\)
choices of \(pB\), \(v\) of \(pF\), \(\alpha\) of \(pA\) and
\(\beta\) of \(pH\), is the scalar monomial times
\[
 \binom{n-i}{u}\binom{n-i-u}{\alpha}
 \binom{i}{v}\binom{i-v}{\beta}.                               \tag{4}
\]
This is a polynomial over \(\mathbb Q_p\) in \(i\) of degree
at most \(m-1\), with the usual zero for impossible choices
(by the falling factorial product). For \(s\ge0\) it is divisible
by \((n-i)_{\underline{s}}\), and for \(s<0\) by
\(i_{\underline{-s}}\), where \(x_{\underline t}=\prod_{j=0}^{t-1}(x-j)\).
Thus on the valid entries the dimension is at most \(m-|s|\)
for \(|s|<m\), and all other diagonals vanish. Summation gives
\(m+2\sum_{s=1}^{m-1}(m-s)=m^2\). The count is over the field.
Integrality of the approximations comes from the binomial expansion
itself, including when a factorial in (4) is divisible by \(p\).

At \(E_{11}\), the substitution has the form
\(X\mapsto (1+pA)X+pB Y,\ Y\mapsto pF X+pH Y\).
Each input \(Y\) contributes a factor \(p\), and each output
\(Y\) also requires such a factor.
Consequently the entry \(b_i\mapsto b_j\) is divisible by
\(p^{\max(i,j)}\). Retain only the corner \(i,j<m\), of dimension
at most \(m^2\). This estimate allows a single choice of a term to
supply both divisibilities.

Sum the transported rational subspaces over the
\((p^4-1)/(p-1)\) classes and intersect the sum with \(E_n\).
This intersection is saturated, contains all the integral
approximations and has the asserted rank. \(\square\)

## Lifting all Hecke operators

**Lemma HI3 (Integral lifts on generator values).**
Put \(n=k-2\). There are endomorphisms \(B_s\) of
\((\mathbb Z[X,Y]_n)^r\) for all \(s\ge1\), each block an integral
sum of operators \(\rho_n(g)\) with \(g\in M_2(\mathbb Z)\).
The unital algebra generated by the \(B_s\) surjects onto the
integral Hecke order on \(S\) by \(B_s\mapsto T_s\).
After extension to \(\mathbb Z_p\) the target is finite free,
reduced, and of rank \(D\ge d\).

*Proof.* We give the period calculation to cover small levels,
weight two and all determinants in one convention. Use
\[
 (f|_k A)(z)=(\det A)^{k-1}(cz+d')^{-k}f(Az)
\]
for a positive determinant matrix with bottom row \((c,d')\).
For \(T_s\) take representatives \(A_i\) for the orbits
\(\Gamma A_i\) in
\[
 \Delta_s=\{A\in M_2(\mathbb Z):\det A=s,\
                   A\binom{1}{0}\equiv\binom{1}{0}\bmod N\}.
\]
The set is stable under \(\Gamma\) on both sides. Explicitly take
\[
  \sigma_a\begin{pmatrix}a&b\\0&h\end{pmatrix},\qquad
  ah=s,\quad a,h>0,\quad (a,N)=1,\quad 0\le b<h ,
\]
where \(\sigma_a\in\Gamma_0(N)\) has lower right entry \(a\bmod N\)
and \(\sigma_1=I\). Such matrices exist by Bézout. Indeed, separating
off the upper triangular Hermite representative leaves a unimodular
factor whose first column modulo \(N\) must be \((a^{-1},0)^t\).
This specifies exactly one orbit of factors under left multiplication
by \(\Gamma\), since their reductions are upper triangular with fixed
diagonal. Define \(T_s f=\sum_i f|_k A_i\). Summing over \(b\) gives
\[
 a_j(T_s f)=\sum_{\substack{a\mid(s,j)\\(a,N)=1}}
          a^{k-1}a_{sj/a^2}(f|_k\sigma_a).
                                                                    \tag{5}
\]
Here \(a_j\) denotes a Fourier coefficient. Indeed, the sum keeps
indices divisible by \(h\), with multiplier \(h s^{k-1}h^{-k}\).
This is the classical normalization including \(a_1(T_s f)=a_s(f)\).
For \(\ell\mid N\) it gives \(a_j(U_\ell f)=a_{\ell j}(f)\).
The coset permutation gives modularity, and the transforms are cuspidal
at every cusp by taking the upper triangular decomposition there.

For a cusp form \(f\) choose a polynomial-valued primitive
\[
 F(z;X,Y)=\int_{z_0}^{z} f(w)(X-wY)^n\,dw .
\]
Write \((F\Vert A)(z)=F(Az)|A\). Differentiating gives
\[
        (F\Vert A)'(z)=(f|_k A)(z)(X-zY)^n.                   \tag{6}
\]
Indeed \((aX+bY)-(Az)(cX+d'Y)=\det(A)(X-zY)/(cz+d')\).
Thus \(c_F(\gamma)=F\Vert\gamma-F\) is constant in \(z\) for
\(\gamma\in\Gamma\), and
\(c_F(\gamma\delta)=c_F(\gamma)|\delta+c_F(\delta)\).
Allow any \(P\in\mathbb C[X,Y]_n\) independent of \(z\) to be added
to \(F\), so the tuple of values on the \(r\) generators is taken
modulo tuples \((P|\gamma-P)_\gamma\).

This map from cusp forms into the complex quotient is injective.
If the tuple vanishes there, change the constant so that
\(F\Vert\gamma=F\) on the generators and hence throughout \(\Gamma\).
Then \(\phi(z)=F(z;z,1)\) has weight \(-n\), since
\(\phi(z)=(cz+d')^n\phi(\gamma z)\). At any cusp with scaling
matrix \(\sigma\in{\rm SL}_2(\mathbb Z)\), the transformed function
is \((F\Vert\sigma)(z;z,1)\). By (6) the polynomial coefficients
of \(F\Vert\sigma\) have bounded limits up a vertical strip of
bounded width, since \(f|_k\sigma\) decays exponentially. Thus the
transformed function grows at most polynomially. Its periodicity
(translation by \(N\) suffices) excludes negative Fourier indices, so it
extends holomorphically at the cusp. For \(n>0\) a nonzero \(\phi\) would give
a positive interior maximum of the invariant \(|\phi(z)|y^{-n/2}\),
\(y=\operatorname{Im}z\), since this tends to zero at the cusps.
The Euclidean Laplacian of its logarithm there is \(n/(2y^2)>0\),
a contradiction. For \(n=0\) holomorphy on the compactified curve
makes \(\phi\) constant. In either case
\(\phi^{(n+1)}=n!f\) by differentiating the integral with kernel
\((z-w)^n\), since the added \(P(z,1)\) has degree at most \(n\).
Thus \(f=0\).

For each generator \(\gamma\), write
\(A_i\gamma=\gamma_i A_{\pi(i)}\), where \(\pi\) is a permutation
and \(\gamma_i\in\Gamma\). A primitive for \(T_s f\) is
\(\sum_i F\Vert A_i\), and its tuple at \(\gamma\) equals
\[
                 \sum_i c_F(\gamma_i)|A_{\pi(i)}.             \tag{7}
\]
Express each \(\gamma_i\) as a fixed word in generators and inverses.
Expand (7) by the cocycle identity and
\(c_F(\delta^{-1})=-c_F(\delta)|\delta^{-1}\). This defines \(B_s\)
on **all** tuples, even those failing the group relations. It has
the claimed blocks. It preserves the tuples from constants, since
a constant \(P\) gives the constant \(\sum_i P|A_i\) for the new
primitive. Hence on the injected space it induces \(T_s\).

Consequently every integral relation among words in the \(B_s\)
holds on \(S\). This gives the asserted surjection even though a
Hecke relation on \(S\) may fail on arbitrary tuples. The source
is finite as a module, being a subgroup of a finite free matrix
lattice. Its image is torsion-free and diagonal on a basis chosen
from the spanning newforms. Over \(\mathbb Q\) it is therefore
a finite reduced commutative algebra, a product of number fields.
Extension to \(\mathbb Q_p\) remains reduced by separability.
The \(d\) chosen forms give distinct characters by (5) and
normalization. A product of number fields of total degree \(D\)
has exactly \(D\) complex characters, proving the needed \(D\ge d\).
The argument also works if one defines the order by the tuples of
all \(p\)-adic eigensystems. Transport the algebraic eigenvalues by
one embedding and take the image after tensoring. The \(d\) distinct
characters remain and the same surjection applies. \(\square\)

## Descent to the normalization

**Lemma HI4 (Ambient congruences and Smith factors).**
Let \(M\) be finite free over \(\mathbb Z_p\), let
\(E=\operatorname{End}_{\mathbb Z_p} M\) and let \(B\subset E\) be
a unital \(\mathbb Z_p\)-subalgebra surjecting by a \(\mathbb Z_p\)-algebra
map \(\pi\) onto a finite free reduced commutative order \(T\).
If \(B\subset L'+p^m E\) for a saturated
submodule \(L'\subset E\) of rank \(R\), then the image of \(T\)
in \(O/p^mO\), \(O=\widetilde T\), has at most \(R\) generators as
a \(\mathbb Z_p\)-module.

*Proof.* If \(b\in B\cap p^mE\), then \(p^{-m}b\in B[1/p]\cap E\).
Its characteristic polynomial on \(M\) is monic integral and
annihilates it by Cayley–Hamilton. Apply \(\pi[1/p]\) to the identity. It follows that
\(p^{-m}\pi(b)\) is integral over \(\mathbb Z_p\), hence belongs
to \(O\). We have a surjection
\[
  \operatorname{im}(B\to E/p^mE)
       \twoheadrightarrow \operatorname{im}(T\to O/p^m O).      \tag{8}
\]
The source is a submodule of \(L'/p^m L'\) by saturation. Its
inverse image in \(L'\) is free of rank at most \(R\) over the
discrete valuation ring, so its quotient in (8) needs at most
\(R\) generators. \(\square\)

The target in (8) is \(T/(T\cap p^mO)\). Replacing it by
\(T/p^mT\) would generally be false. For example, take
\(T=\{(a,b)\in\mathbb Z_p^2:a\equiv b\bmod p\}\) acting diagonally.
The lift \(\operatorname{diag}(p,0)\) is divisible by \(p\) in the
ambient matrix ring while \((p,0)\notin pT\).

*Proof of HI1.* Apply HI3 over \(\mathbb Z_p\), taking \(B\) to be
the algebra of the lifts. Tensoring the integral inclusion in the
matrix ring is injective by flatness. Every block of every word is
a sum of actions of integral matrices by closure under composition.
Hence (3) gives \(B\subset M_r(L)+p^m M_r(E_n)\). The approximants
in \(M_r(L)\) need not act on the subquotient. Only the original
lifts enter (8).

The normalization is a product of the integer rings of the local
fields in \(T[1/p]\), free of rank \(D\) over \(\mathbb Z_p\).
In Smith bases the image modulo \(p^mO\) is isomorphic to
\[
          \bigoplus_{e_i<m}\mathbb Z_p/p^{m-e_i}\mathbb Z_p .
\]
Its minimal number of generators is the number of summands, by
reduction of this abstract module modulo \(p\). HI4 gives (1)
on taking \(R\le Cm^2\), then \(m=e_i+1\). Summing the first \(d\)
bounds and using \(\sum_{i=1}^d\sqrt i\ge\int_0^d\sqrt x\,dx\)
proves (2). \(\square\)

In particular, at every precision we obtain
\[
 \log_p|\operatorname{im}(T\to O/p^mO)|
   =\sum_{j=1}^m\#\{i:e_i<j\}
   \le C\,m(m+1)(2m+1)/6 .                                   \tag{9}
\]
Indeed \(O/(T+p^mO)\) is a quotient of \(O/T\), so subtracting
(9) from \(mD\) gives a lower bound for the index valuation.
It recovers the leading constant in (2) by choosing
\(m=\lfloor\sqrt{d/C}\rfloor\) for \(d\ge C\). HI4 also proves (1)
with the same constant for every order obtained by projecting \(T\)
to any subset of the field factors. In (2) one can then use the total
degree of those factors in place of \(d\).

## Limits of the ambient estimate

**Proposition HI5 (Sharpness before imposing Hecke relations).**
Uniformly in \(n\), the orders of growth \(m^2\) for the generator
bound and \(m^3\) for the logarithmic size cannot be reduced for the
span of all \(\rho_n(g)\) modulo \(p^m\), even using just integral
matrices of positive determinant.

*Proof.* Let \(h=1+\lfloor m/4\rfloor\) and choose \(n=p^a-1\ge h-1\).
All \(\binom nj\) are units, by dividing \(1+X^{p^a}\) by \(1+X\)
in characteristic \(p\). Use
\[
     g_{u,v}=\begin{pmatrix}1&u\\v&uv+p^m\end{pmatrix},
      \qquad 0\le u,v<h .
\]
Modulo \(p^m\) the entries at \(0\le i,j<h\) are
\(\binom nj u^j v^i\), with zeroth powers equal to one. The projected
span is therefore the reduction of the column span of a tensor
product of two Vandermonde matrices, up to unit row factors.
Each matrix \((u^j)_{j,u<h}\) becomes
\((j!\binom uj)_{j,u<h}\) by a unitriangular row change to falling
factorials, and \((\binom uj)\) is unimodular. Thus the projected
span has \(h^2\) cyclic summands of lengths
\(m-v_p(i!)-v_p(j!)\ge m-2(h-1)\ge m/2\), using
\(v_p(t!)=\sum_{b\ge1}\lfloor t/p^b\rfloor\le t\).
This gives both lower bounds. The projected matrices have no
required Hecke symmetry, so this says nothing about optimality
of (2) for newforms. \(\square\)

## Comparison and review

- [Calegari and Emerton, §2, Theorem 2.1](https://www.math.uchicago.edu/~emerton/pdffiles/index.pdf#page=2)
  give linear growth in weight for the full new order. On sequences
  where \(d\) grows linearly in weight, (2) gives the three-halves
  power in weight. Using dimension avoids a growth assumption on
  empty spaces or excluded parities. The
  [2011 erratum, pp. 1–2](https://www.math.uchicago.edu/~emerton/pdffiles/index-erratum.pdf)
  points out that the normalization need not contain the auxiliary
  diagonal coefficient ring and adjoins it to the relevant rings.
  HI4 uses only integrality over \(\mathbb Z_p\) in \(T[1/p]\),
  even for ramified factors.
- [Kiming, Rustom and Wiese, §2.7, Lemma 7 and Proposition 8](https://arxiv.org/pdf/1408.3249#page=12)
  obtain a finite quotient for the Hecke algebra away from \(p\)
  across weights. Here we count at one weight, uniformly in that
  weight, and include all determinants. The generator calculation
  follows [KRG4](KRW_VERY_GENERIC.md#a-reduction-without-residual-hypotheses).
  For the classical period method compare
  [Paşol and Popa, Theorem 2.1 and §5.1, Proposition 5.2](https://arxiv.org/pdf/1202.5802#page=10).
  HI3 proves the part needed here directly. No assertion about a
  finite list of strong eigenforms across weights follows from (9).
- [Calegari and Stein, Conjecture 1](https://arxiv.org/pdf/math/0406243#page=9)
  concerns level \(p\) and \(p\ge k-1\).
  [Agashe, Theorem 1.2](https://arxiv.org/pdf/2602.02954#page=3)
  concerns conjugate congruences for an individual eigenform.
  [M19](MAEDA_DYADIC_EXPONENT.md#the-full-normalization-at-two)
  gives an exact formula with quadratic growth for level one at two in
  power-of-two weights. None of these comparisons establishes priority.

This is a written proof without computational premises. Independent
review remains open, especially the diagonal count with nonunit
factorials, the coset and determinant conventions in (5)–(7), the
passage from arbitrary tuples to words, and the direction of (8).
