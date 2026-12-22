# Five generators at prime icosahedral level

At the prime \(p=1\,628\,697\,788\,147\) the two coefficient embeddings
of an icosahedral system give embedding dimension **five**. The first
seventeen examples in [the prime-level calculation](HECKE_DEFORMATION_COMPARISON.md#prime-level-growth-for-a-fixed-icosahedral-image)
give four. The [four-character certificate](HECKE_ICOSAHEDRAL_SIX.md)
gives at least six at \(1884598182272715599\) with the same multiplicity.
There is no assertion of least conductor.

The simplification is to use the six Sylow 5-subgroups of \(A_5\).
Their permutation representation has the natural binary representation
between two trivial factors. This gives an *exact* rounding rule using
one ordinary class group of degree six. Even the distinction between
class ranks two and three is immaterial.

## An exact test in degree six

**Theorem (A sextic formula for the prime icosahedral tangent).**
Let \(\Omega/\mathbb Q\) have group \(G=A_5\), nontrivial complex
conjugation, complete splitting at 2 and a single finite ramified prime
\(p>5\), with \(p\equiv3\bmod4\) and \(D_p=I_p=C_2\). Let \(M\) be
the fixed field of the normalizer of a Sylow 5-subgroup. Write
\(\rho_M=\dim_{\mathbb F_2}\mathrm{Cl}(M)/2\) for the ordinary class
rank. For either coefficient embedding, let \(A\) be the full
weight-two mod-2 block at \(\Gamma_0(p)\) over \(k=\mathbb F_4\),
including the ordinary mark and variable tame sign. Then
\[
 m_V=\left\lfloor\rho_M/2\right\rfloor,\qquad
 e(A)=4+\left\lfloor\rho_M/2\right\rfloor,\qquad
 e(A/(U_p-1))=3+\left\lfloor\rho_M/2\right\rfloor.
\]
In particular, unboundedness in this family is equivalent to unbounded
ordinary 2-rank in these sextic fields. The example below does not
prove unboundedness.

**Proof.** Write \(S_0(T)\) for global degree-one cohomology with
coefficients in \(T\), unramified at every finite place and zero at
infinity. The [prime tangent theorem](HECKE_DEFORMATION_COMPARISON.md#prime-level-growth-for-a-fixed-icosahedral-image)
uses \(V\), the Frobenius twist of the natural column over \(k\), and
\(m_V=\dim_k S_0(V)-1\). Its deformation dimensions give the two Hecke
dimensions by the [minimal nonsolvable comparison](HECKE_DEFORMATION_COMPARISON.md#minimal-lifting-at-two).
Occurrence in weight two is the [icosahedral construction](HECKE_DEFORMATION_COMPARISON.md#prime-level-growth-for-a-fixed-icosahedral-image)
of Theorem I.2.5.4. The remaining assertion is a calculation with \(S_0\).

On the six letters let \(P=\mathbb F_2^6\), \(U=\ker(\sum:P\to\mathbb F_2)\),
\(C\) the constant line and \(W=U/C\). An involution fixes two letters
by counting the five involutions in each of the six normalizers.
An element of order three fixes none. Choose generators \(r,s\) of
orders five and two with \(rs\) of order three, for instance
\((12345),(12)(34)\) on the original five letters. The subgroup has
order divisible by 30 and \(A_5\) has no subgroup of index two.
On the six letters label \(r=(12345)\) and \(s(6)=1\).
Since \(rs\) has order three, \(s=(16)(25)\).

For \(\alpha^2+\alpha+1=0\) send the class of \(e_i+e_6\) to
\(R^{i-1}(1,0)^t\), where
\[
 R=\begin{pmatrix}0&1\\1&\alpha\end{pmatrix},\qquad
 S=\begin{pmatrix}1&\alpha+1\\0&1\end{pmatrix}.
\]
The five columns are \((1,0),(0,1),(1,\alpha),(\alpha,\alpha),(\alpha,1)\).
Their only binary relation is their sum, and \(S\) gives the displayed
action of \(s\) on the classes. This identifies \(W\) with the underlying
binary column for \(G\simeq\mathrm{SL}_2(k)\). Squaring entries identifies
the two twists over \(\mathbb F_2\). Thus
\(\dim_{\mathbb F_2} S_0(W)=2\dim_k S_0(V)\).

By Shapiro, including its restriction to inertia orbits and real places,
\(S_0(P)\) is the binary dual of the ordinary class group of \(M\).
Here and below we use [class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
for ordinary unramified characters, Shapiro and Brauer injectivity.
Apply first \(0\to U\to P\to\mathbb F_2\to0\).
The invariant constants map to zero by augmentation, and
\(S_0(\mathbb F_2)=0\) over \(\mathbb Q\). Every class of \(S_0(P)\)
therefore lifts globally. Every lift satisfies the local conditions,
since the sequence splits on every inertia group and at infinity by
a fixed letter. The connecting homomorphism contributes one dimension.
Consequently \(\dim S_0(U)=\rho_M+1\).

Next \(0\to C\to U\to W\to0\) also splits on these same subgroups,
by evaluating at a fixed letter. Thus \(S_0(U)\to S_0(W)\) is injective.
Indeed, a scalar class accounting for a kernel element is itself
unramified and real-trivial. The cokernel has dimension at most one.
To see this, lift a given \(S_0(W)\) class locally at each finite prime
by lifting its unramified Frobenius value. The map \(U^I\to W^I\)
is onto by the inertia splitting, and an unramified class is a
coinvariant for Frobenius on the invariant module. At infinity take zero.
The obstruction in \(H^2(\mathbb Q,C)=\mathrm{Br}(\mathbb Q)[2]\)
is locally zero and hence zero.

In a global lift all remaining inertia restrictions are scalar. At each
odd prime there is just one possible nonzero quadratic inertia character.
Twist additively by the scalar character of the product of those odd
primes, including \(p\) if needed. At two the sequence splits over the
whole decomposition group. The remaining inertia character is the
restriction of a local quadratic character, removable by the rational
classes of \(-1\) and \(2\) since \(5\) is unramified there. This gives
a lift unramified at all finite places. Its real restriction lies in
the image of \(H^1(\mathbb R,C)\), of dimension at most one. Taking
the space of all such lifts and imposing that last condition costs
at most one dimension. We obtain
\[
 \rho_M+1\le 2\dim_k S_0(V)\le \rho_M+2 .
\]
There is only one even integer in the interval. This proves the formula.

## The field and the block

**Theorem (A prime icosahedral block of embedding dimension five).**
Take the splitting field of
\[
 f=x^5-x^4-16856x^3+4125716x^2-219860368x+12448279680 .
\]
The preceding hypotheses hold at \(p=1628697788147\). The full block
has five generators, eight minimal relations and type three. The
fixed-sign block has four generators. The residual multiplicity is two.

**Proof.** The [checker](hecke-slice-profiles/replay/check_a5_sextic.py)
verifies primality, irreducibility, signature \((1,2)\), field discriminant
\(p^2\), five roots over \(\mathbb Q_2\) and local pairs
\((e,f)=(1,1),(2,1),(2,1)\) at \(p\). The square discriminant puts
the group in \(A_5\). For the six pairs of complementary pentagons
on the roots, square the difference of the sums of the edge products.
The polynomial with these six values as roots is integral by symmetry
and is recovered by isolating each coefficient in an interval. It is
irreducible. The group thus has order divisible by both five and six,
so it is \(A_5\). The pentagon pairs have the six normalizers as
stabilizers. The resulting sextic field is isomorphic to that defined by
\[
 g=x^6-x^5+3121x^4+42937x^3-3355698x^2+40558536x-79204608.
\]
It has signature \((2,2)\) and discriminant \(p^2\). Tame inertia
at \(p\) is a double transposition. The decomposition group centralizes
it and preserves its two separate two-letter orbits, leaving only
inertia inside \(A_5\).

We prove \(2\le\rho_M\le3\) below. Substitution gives \(m_V=1\),
so the projective tangent has dimension two. The relation count
\(e(A)+3\), type and multiplicity use the minimal comparison cited
above. This is a field calculation with that comparison as input.
There is no modular-symbol computation at this level.

For reproducibility, a way to obtain the quintic uses \(h=\sqrt{-3}\),
\(a=19-5h,\ c=21+3h,\ r=21a/c\) and
\(L=\bar a^5 c(1+h)(29+15h)^3/2\). Take the primitive part of the
coefficient of \(h\) in
\[
 L(x+h)^3\big((x+h)^2+r(x^2+3)+(13/49)r^2(x-h)^2\big).
\]
PARI's polynomial reduction gives \(f\). The proof starts directly
from \(f\).

## Lower bound and unit index

Run from the repository root with SageMath 10.9 and PARI/GP 2.15.4.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_a5_sextic.py
~~~

PARI's \(\mathtt{bnfinit}\) proposes three units \(u_i\) and two ideals
\(J_i\). The checks use no assertion about the completeness of its
class group or unit group. Check integrality and absolute norm one for
the units and verify \(J_i^2=(a_i)\) by equality of ideal Hermite forms.
The six elements
\[
 -1,\ u_1,\ u_2,\ u_3,\ a_1,\ a_2
\]
give rank six in the binary quadratic residue tests at primes above
\(3\) through \(17\) where all six are units. Dirichlet's theorem
gives unit square-class dimension four. Thus the first four exhaust
it, and neither ideal nor their product can be principal. This proves
\(\rho_M\ge2\) and odd index for the proposed units together with \(-1\).

Write \(R_*\) for the regulator of this subgroup. Interval evaluation
at isolated roots, with complex logarithms of absolute values counted
twice, gives
\[
 89980003007<R_*<89980003008 .
\]
We need a lower bound for the full regulator \(R_M\). In fact
\(R_M=R_*\). Put \(s_i=\log_2|\sigma_i(u)|\) for the two real places
followed by one place from each complex pair. Thus
\(s_4=-(s_1+s_2)/2-s_3\). The following bound on the shortest log vector
keeps the subsequent saturation small.

Cover \([-48,48]^3\) by boxes of radius two about centres
\(c_1,c_2,c_3=-48,-44,\ldots,48\), taking the coordinates independently.
Extend each centre by the same linear rule for \(c_4\), with error
at most four. Any unit in this box satisfies
\[
 \sum_{i=1}^4 2^{-2c_i}|\sigma_i(u)|^2
 \le 3\cdot 16+256=304 .
\]
In the integral basis, form a lower matrix for each squared absolute
value by rounding the real Gram entries after scaling by \(2^{320}\).
Check entry errors below one and subtract \(8I_6\), more than the
operator norm of the error. Combine with weights \(2^{192-2c_i}\).
The resulting integral form is at most \(2^{512}\) times the left side.

For every box the script checks a unimodular basis change and positive
leading principal minors for the reduced matrix \(G\). A vector \(v\)
in these coordinates must satisfy
\(v_i^2\le304\cdot2^{512}(G^{-1})_{ii}\) by Cauchy–Schwarz.
In all 15,625 boxes at most one coordinate can be nonzero. A unit is
primitive, so it must equal a signed basis vector. Exact norms leave
only \(1,-1\). This argument uses reduction only to choose the basis.

The first three log coordinates therefore have lattice covolume at
least \(48^3\) by disjoint translates of the open cube of side 48.
Hence \(R_M\ge 2(48\log 2)^3\), giving index less than \(1\,300\,000\).
For each of the 100,020 odd primes \(\ell\) up to this bound let \(s\)
be the lcm of residue degrees. They are all unramified. The homomorphism
\[
 u\longmapsto (u^{\ell^s-1}-1)/\ell\bmod\ell\mathcal O_M
\]
kills \(\ell\)-th powers, and the three columns have rank three in
every case. Powers are computed modulo \(\ell^2\), in the integral
basis at primes dividing the power-basis index. No odd prime divides
the index, proving the regulator assertion.

## A class-number bound without GRH

The [analytic class number formula](https://math.mit.edu/classes/18.785/2021fa/LectureNotes19.pdf)
gives \(\kappa_M=\mathrm{Res}_{s=1}\zeta_M(s)=8\pi^2 h_M R_M/p\).
It suffices to show
\[
 \log\kappa_M<4.24<\log(8\pi^2\cdot16\cdot89980003007/p).
\]
Then \(h_M<16\) and \(\rho_M\le3\). We use the unconditional
[Weil–Poitou identity in Belabas and Friedman, equation (1)](https://www.math.u-bordeaux.fr/~kbelabas/research/residue-arxiv.pdf#page=3).
Their residue approximation assumes GRH. Here a one-sided estimate
suffices, so we arrange a sign on the whole critical strip.

Put \(b=14\) and for \(t>0\) set
\[
 r_t(x)=\frac{e^{-t|x|}+(e^{-t|x-b|}+e^{-t|x+b|})/2}{1+\cosh(bt)},
 \qquad D_t(x)=\frac{r_t(x)+r_{1+t}(x)}{1+e^{-|x|}} .
\]
Then \(D_t(x)=e^{-tx}\) for \(x\ge b\). Take
\(F(x)=e^{-|x|/2}D_t(x)/2\), continuous and piecewise analytic,
with the required weighted bounded variation for any \(0<\epsilon<t\).
On both lines \(\operatorname{Im}\gamma=\pm1/2\), the real part of
\(\widehat F(\gamma)\) is the real-axis Fourier transform of
\((r_t+r_{1+t})/4\). It is nonnegative since
\[
 \widehat r_s(y)=
 \frac{2s(1+\cos(by))}{(s^2+y^2)(1+\cosh(bs))}\quad(y\in\mathbb R).
\]
Integration by parts gives uniform decay on the vertical sides of
expanding rectangles in this strip. The harmonic minimum principle
therefore gives nonnegative real part at every zero parameter.

Let \(\Lambda_M(n)\) sum \(\log N\mathfrak p\) over
\(N\mathfrak p^m=n\). Dropping the zero contribution yields
\[
 \sum_{n\ge2}\frac{\Lambda_M(n)}nD_t(\log n)
 \le cD_t(0)+\int_0^\infty(D_t(0)-D_t(x))K(x)\,dx
       +J(t)+J(1+t),
\]
where
\[
 c=\log p-3\gamma_{\rm E}-3\log\pi-4\log2,\quad
 K(x)=\frac3{e^x-1}+\frac1{e^x+1},\qquad
 J(s)=\frac{\mathrm{sech}^2(bs/2)}s .
\]
Indeed the pole term integrates \(r_t+r_{1+t}\) on the positive
half-line. In the two archimedean integrals split
\(D_t(0)-e^{-x/2}D_t(x)\) at \(e^{-x/2}D_t(0)\).
The extra coefficients of \(D_t(0)\) are \(6\log 2\) and
\(\pi/2-\log 2\), respectively, giving \(c\).

Restore the finite difference \(e^{-tx}-D_t(x)\) at \(x=\log n<b\)
to bound \(-\zeta'_M/\zeta_M(1+t)\). Integrate from \(\epsilon\)
to infinity, add \(\log\epsilon\) and let \(\epsilon\downarrow0\).
The left side tends to \(\log\kappa_M\). The four bounds on the right
are as follows.

1. Since \(r_s(0)=2/(1+e^{bs})\), the constant term is
   \(c(\log2+\log(1+e^{-b}))/b<1.001\).
2. The triangle inequality gives \(r_s(x)\ge r_s(0)e^{-sx}\), so
   \(D_t(0)-D_t(x)\le x(tr_t(0)+(1+t)r_{1+t}(0))/2\).
   Integrating this majorant gives at most
   \(2b^{-2}\int_0^\infty xK(x)\,dx=2b^{-2}(7\pi^2/12)<0.062\).
3. The poles with \(\log\epsilon\) give less than \(0.5-\log b\).
   After \(y=bt\) the constant beside \(-\log b\) is
   \[
    -\int_0^1\frac{\tanh^2(y/2)}y\,dy+
     \int_1^\infty\frac{\mathrm{sech}^2(y/2)}y\,dy+
     \int_b^\infty\frac{\mathrm{sech}^2(y/2)}y\,dy .
   \]
   Discard the negative part below \(0.1\), enclose the remainder
   up to \(b\) on intervals of width \(0.001\), and bound both tails
   together by \(8e^{-b}/b\).
4. Write \(D(x)=\int_0^\infty D_t(x)\,dt\). For \(0<x\le b\),
   discard \(r_{1+t}\) and use \(\cosh(tx)\ge1\) in
   \(r_t(x)=(e^{-tx}+e^{-bt}\cosh(tx))/(1+\cosh(bt))\).
   On \(y\ge0\) the density \(1/(1+\cosh y)\) has mass one,
   mean \(\log4\) and expectation of \(e^{-y}\) equal to \(\log4-1\).
   Jensen's inequality gives
   \[
    D(x)\ge L(x)=\frac{\exp(-x\log(4)/b)+\log4-1}{b(1+e^{-x})}.
   \]
   The checker enumerates all 93,121 prime ideal powers of norm
   \(n\le\lfloor e^{14}\rfloor=1202604\), counting ideals separately.
   Interval summation gives
   \[
    \sum_{n=N\mathfrak p^m\le1202604}
       \frac{1-(\log n)L(\log n)}{mn}<5.1 .
   \]

Together \(1.001+0.062+0.5-\log14+5.1<4.24\), as required.
The replay bounds the log residue by \(3.962\). This proves the
class-rank interval without a complete class-group calculation.
