# Genuine sixth moments after a central deletion

The chamber model **remains a genuine sixth-moment tensor** when the
middle third is removed. One probability law works for all real shifts.
In particular no linear transformation of the Motzkin sextic separates
the resulting tensor, even if the transformation mixes arbitrarily many
shifted values.

The key is to differentiate in the width of the chamber. Combine its two
moving faces with a phase and expand in a Fourier basis with that same
phase. Each Fourier coefficient of a cubic profile factors into three
values of a single real function. Parseval then represents the whole
derivative by sixth powers. The functions even have only real zeros.

There are two different positivity questions. Write \(F\) for the full
model, \(P\) for the proposed replacement and \(D=F-P\) for the deficit.
The physical positivity tests apply to \(P\).

* If one also requires \(D\) to be positive on cubic squares, the largest
  deficit allowed by the support and projection tests below is exactly
  \(14/6561\), uniquely attained by the middle third.
* Dropping that extra requirement, a different genuine \(P\) passes the
  same tests with deficit \(0.02020912996\ldots\). This gives a ceiling
  of \(41.97979087003\ldots\) for deductions from these tests alone.
  The [polynomial ceiling](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#2-a-stronger-bound-from-a-sphere-in-six-variables)
  \(42-6\pi/715=41.97363698\ldots\) is still lower. Whether the enlarged
  method can beat that value remains open.

These are statements about a relaxation of the sixth-moment problem.
They supply no upper bound for zeta and no realization by Hardy values.

## 1. The test and the model

For real \(X,Y,Z\) put
\[
 M(X,Y,Z)=X^4Y^2+X^2Y^4+Z^6-3X^2Y^2Z^2.
\]
AM–GM proves nonnegativity. The midpoint of \((1,0,0),(0,1,0)\)
shows nonconvexity. For completeness, if it were a sum of cubic
squares, each cubic exponent would belong to half the Newton polygon
of \(M\). Indeed, in any weight direction the squares of the leading
forms cannot cancel. The only possible monomials are \(X^2Y,XY^2,Z^3,XYZ\).
The coefficient of \(X^2Y^2Z^2\) would then be nonnegative.

[Blekherman, Theorem 1.1](https://arxiv.org/pdf/1010.3465v2) gives a
separating functional on ternary sextics for each nonnegative form
outside the sum-of-squares cone, using nine intersection points of
two cubics, at most two nonreal. The functional is allowed to depend
on the form. [Mao and Wang, Theorem 1.1](https://arxiv.org/pdf/2612.18636v1)
place all convex real ternary sextic forms in the sum-of-squares cone.
Neither result decides membership for a prescribed tensor such as the
one here. These comparisons play no role in the proofs.

Use centered coordinates, \(I_t=(-t/2,t/2)\), and let
\(\Omega_{k,t}\) be the ordered part of \(I_t^k\). Write
\(\Delta(x)=\prod_{i<j}(x_j-x_i)\). For real \(k\)-tuples \(a,b\) set
\[
 H_a(x)=\frac{\det[e^{ia_i x_j}]_{i,j=1}^k}{\Delta(ia)},\qquad
 F_{k,t}(a,b)=\int_{\Omega_{k,t}} H_a(x)\overline{H_b(x)}\,dx .
\]
Remove collisions by analytic continuation, since the determinant is
alternating in \(a\). The functions \(H_a\) are alternating in \(x\).
At \(k=3\) these are exactly the centered profiles of
[Qihang Wang v2, §§2.1, 2.3 and 4](sources/wang-sixth-moment-2612.15262v2.pdf).
We use \(F_t=9!F_{3,t}\), \(F=F_1\). Then \(H_0=\Delta/2\),
\(F_t(0,0)=42t^9\), and \(F_t\) integrates over the concentric
\(D_t\Omega\) of [CentralMass](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#1-what-contraction-fixes)
after translation by \(1/2\). In general
\[
 F_{k,t}(a,b)=t^{k^2}F_{k,1}(ta,tb).
\]
Expanding both determinants and integrating gives the determinant of
the entries \(t\,\mathrm{sinc}((a_i-b_j)t/2)\) divided by
\(\Delta(ia)\overline{\Delta(ib)}\), where \(\mathrm{sinc}(x)=\sin(x)/x\).
This is the phase-corrected unitary correlation kernel in
[Kösters, (1.2) and Appendix B](https://arxiv.org/pdf/0803.1141)
with distinct shifts \(ta/(2\pi),tb/(2\pi)\) and the scaling just
displayed. The issue here is positivity of *differences* of kernels.

## 2. A positive measure on each shell

**Theorem ShellMoments.** For every integer \(k\ge1\) and \(0\le u<v\),
\(F_{k,v}-F_{k,u}\) is the joint \(2k\)-th moment of a family of real
random variables indexed by all real shifts. The same holds for
\(\partial_t F_{k,t}\) at every \(t>0\). Here \(F_{k,0}=0\).

**Proof.** Write \(m=k-1,\ A=-t/2,\ B=t/2\). For \(0\le\theta<2\pi\)
and a strictly increasing list \(N=(n_1,\ldots,n_m)\) of integers put
\[
 \xi_j=(\theta+2\pi n_j)/t,\qquad
 Y_{\theta,N,t}(z)=
 \frac{2\sin((tz-\theta)/2)}{\prod_{j=1}^m(z-\xi_j)} .
\]
Use removable values and the usual empty products. This function is
real on the real axis. Its zeros are exactly the remaining sites of the
real lattice. We claim the identity
\[
 \partial_t F_{k,t}(a,b)=
 \frac{1}{2t^m}\int_0^{2\pi}
 \sum_{n_1<\cdots<n_m}\Delta(\xi)^2
 \prod_{i=1}^k Y_{\theta,N,t}(a_i)Y_{\theta,N,t}(b_i)
 \,\frac{d\theta}{2\pi}.                                      \tag{P1}
\]

Integrate over the full cube and divide by \(k!\). Differentiating gives
\(1/(2m!)\) times the sum of the two face pairings on \(I_t^m\).
This sum is the uniform phase average of the pairing of
\[
 G_a(x)=H_a(B,x)-e^{i\theta} H_a(A,x)
\]
with \(G_b\), since the mixed terms average to zero. Expand on the cube
in the orthonormal basis \(t^{-m/2}e^{i\xi\cdot x}\), initially using
all integer lists. The coefficient is
\[
 \frac{t^{-m/2}}{\Delta(ia)}
 \det\left[D_i,\quad
       \left(\frac{D_i e^{-i\xi_jB}}{i(a_i-\xi_j)}\right)_{j=1}^m
     \right]_{i=1}^k,\qquad
 D_i=e^{ia_iB}-e^{i\theta}e^{ia_iA}.
\]
Indeed the last \(m\) columns integrate the separate variables and
\(e^{it\xi_j}=e^{i\theta}\). Also \(D_i=2i e^{i\theta/2}
\sin((ta_i-\theta)/2)\). The determinant with columns \(1\) and
\(1/(a_i-\xi_j)\) equals
\[
 \pm\frac{\Delta(a)\Delta(\xi)}{\prod_{i,j}(a_i-\xi_j)}
\]
with a fixed sign. Multiply each row by \(\prod_j(a_i-\xi_j)\).
The first polynomial is monic of degree \(m\), and evaluating the
other \(m\) polynomials at the \(\xi_j\) gives a diagonal matrix with
determinant \(\pm\Delta(\xi)^2\). Dividing by the evaluation Vandermonde
proves the formula.

Thus the coefficient is \(t^{-m/2}\Delta(\xi)\prod_i Y_{\theta,N,t}(a_i)\)
times a unit phase independent of \(a\). The same formula extends at
collisions by continuity of each coefficient. Repeated frequencies give
zero and the \(m!\) orders of a distinct list contribute equally to the
pairing. Parseval gives (P1). For \(k=1\) the empty list occurs once.

Cauchy–Schwarz bounds the integral of the absolute product by the two
diagonal pairings, first on each shell and then over \(u<t<v\).
For \(u=0\) the scaling law gives the zero endpoint. Hence integrating
(P1) uses a positive, sigma-finite measure and a product of the same
real function at every shift. To get one probability law, choose any
strictly positive density of integral one relative to this measure
and multiply each sample function by the inverse \(2k\)-th root of
the density. A positive normalization factor such as \(9!\) can be
absorbed in this rescaling. \(\square\)

In particular, for any finite list of shifts \(\lambda\), any real
three-row matrix \(L\) of matching width and \(P=F-F_u\) with \(0\le u\le1\),
the evaluation of \(P\) on \(M(LX)\) is the integral of
\(M(L(Y(\lambda_j))_j)\) with positive weights. The same assertion
holds for every globally nonnegative homogeneous sextic in any finite
number of variables. This decides the whole family without a search
over transformations.

## 3. What the support and projection tests allow

For clarity define the relaxation precisely. Use the same letter for
a tensor and its frequency distribution, with \(F(a,b)\) denoting
evaluation on \(\exp(i(a,b)\cdot u)\). For smooth one-slot functions
put \(f^*(u)=\overline{f(-u)}\) and use the simultaneous operation
on triples. For a triple symbol \(b\), write \(h_b\) for the centered
Schur profile, so \(h_{\exp(ia\cdot u)}=H_a\). We write \(D[b,c]\)
for \(D(b\otimes c^*)\). In particular
\[
 F_t[b,c]=9!\int_{\Omega_{3,t}} h_b\overline{h_c}.
\]
This follows by Fourier inversion. Compact cutoffs equal to one on the
relevant cubes are understood. The Schur integrals only use frequencies
between the extreme profile coordinates and preserve their sum.

One may first average any real shifted law with its reflection in the
shifts. This preserves moment positivity and the zero-shift value and
gives a real, even frequency distribution. Take \(D=F-P\) with sign
opposite to Wang's physical defect. Impose
the following consequences of [Wang v2, §§5–6 and A.7](sources/wang-sixth-moment-2612.15262v2.pdf).

1. \(D\) is real, invariant under permutations and simultaneous negation,
   annihilated by multiplication by \(\sum u_i\), and supported where
   \[
    |u_i-u_j|\le 1/2,\qquad
    |u_i+u_j+u_l|\le 1/2\quad(i,j,l\ \text{distinct}).            \tag{P2}
   \]
2. For every smooth cubic symbol \(b\),
   \[
       D[b,b]\ \le\ 9!\int_{E_*}|h_b|^2 .                       \tag{P3}
   \]
   Here \(E_*\) is translated to centered coordinates. The real form
   extends to complex symbols by symmetry. Multipliers depending on the
   trace agree on the two triples. In particular Wang's weight
   \(4-16s^2\), \(s=\sum_{i=1}^3u_i\), is allowed by applying (P3)
   with a smooth square root after adding a positive constant on the
   relevant trace range and taking the limit.

In addition require \(P\) to be a genuine sixth moment on real shifts.
Its value at zero is \(42-D[1,1]\). We impose no additional arithmetic
pairings or simultaneous lower-order moment constraints. For \(D=F_{1/3}\),
(P2) follows from the middle interval, and (P3) from
\(\Omega_{3,1/3}\subset E_*\) up to null sets. Theorem ShellMoments
gives the required positivity of \(P\).

**Proposition PositiveDeficit.** Under (P2)–(P3) and the symmetries and
trace relation above, suppose also \(D[b,b]\ge0\) for all smooth \(b\).
Then \(D[1,1]\le14/6561\), with equality only for \(D=F_{1/3}\).

**Proof.** For any such positive form \(Q\), if
\(Q[f^{\otimes3},f^{\otimes3}]=0\), every sixfold product containing
\(f\) vanishes under \(Q\). Here is the square-positivity argument.
Write juxtaposition for separate slots. Cauchy–Schwarz kills the row
\(fff\). The cubic \(fff^*\) has the same squared norm and hence zero
row. For arbitrary \(g\) the squared norm of \(ffg\) contains \(fff^*\)
after permutation, so vanishes. The cubic \(ff^*g\) has that same
squared norm. Finally the squared norm of \(fgh\) contains \(ff^*g\)
for every \(h\). Its row vanishes as claimed.

Apply this to \(D\) and \(f\) supported in \((1/6,\infty)\) or in
\((-\infty,-1/6)\). Three such equal factors violate (P2).
Thus \(D\) is supported on \([-1/6,1/6]^6\). Products suffice to test
support by a partition into boxes and smooth Fourier expansion there.

In fact \(D\le F_{1/3}\) as cubic forms. Extend \(h_b\) by alternation
and take a symmetric smooth cutoff \(0\le\chi\le1\) equal to one
near the closed middle cube, supported in a slightly larger cube.
With \(V=(\partial_2-\partial_1)(\partial_3-\partial_1)(\partial_3-\partial_2)\),
let
\[
          b_\chi=V(\chi h_b)/6 .
\]
Then \(b_\chi=\operatorname{Sym}_3 b\) near the cube and
\(h_{b_\chi}=\chi h_b\) by
[(C3)](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#2-a-stronger-bound-from-a-sphere-in-six-variables).
Equivalently, on exponentials \(V\) cancels the alternant denominator
and on the input side gives the alternating sum. Fourier inversion
extends both identities to smooth compact inputs. By symmetry and
support \(D[b,b]=D[b_\chi,b_\chi]\). Apply (P3) and shrink the cutoff,
using dominated convergence. This gives the asserted order without
assuming that \(D\) has a density.

Consequently \(Q=F_{1/3}-D\) is positive on squares. Equality at the
constant makes \(Q[f^{\otimes3},f^{\otimes3}]=0\) for every \(f(u)=e^{iau}\)
by the trace relation. The row argument kills all exponentials, hence
\(Q=0\). Finally \(42/3^9=14/6561\). \(\square\)

## 4. A larger deficit with genuine remaining moments

**Theorem FilteredShell.** There is a genuine \(P\) satisfying the
relaxation of §3 with
\[
 D[1,1]=42(3/7)^9-\frac{154}{243}\big((3/7)^9-3^{-9}\big)
       =\frac{557223601558}{27572864474169}.                    \tag{P4}
\]

**Proof.** Construct \(P\) from (P1) with \(k=3\) and factor \(9!\).
Discard \(t\le1/3\), keep the ordinary shells above \(3/7\), and on
\(1/3<t\le3/7\) multiply the weight by
\[
                       3\,1_{\,3\mid n_2-n_1}.
\]
All weights are nonnegative and bounded relative to (P1). The six
slots are interchangeable. Simultaneous negation preserves the law
of the products by reflecting the frequency lattice. Adding a common
shift to all six arguments translates \(\theta\) modulo \(2\pi\) and
reindexes both integers by the same amount, proving the trace relation.

To check the other tests, write the same filter on the two-dimensional
face functions \(G\) in the proof of (P1). For a symbol \(b\) replace
\(H_a\) there by \(h_b\). Extend in each free coordinate by
\(G(x+t,y)=e^{i\theta}G(x,y)\) and likewise in \(y\). The filter is
the sum of the identity and the two translations
\[
              (x,y)\mapsto(x+vt,y-vt),\qquad v=1/3,\ 2/3 ,
\]
by their Fourier multipliers. This sum is three times an orthogonal
projection. The deficit on these shells is the **negative** of the
two translations, giving the upper bound by the identity. All these
formulas apply to smooth symbols by Fourier inversion, or directly
by Parseval and density. For Fubini, the absolute product is integrable
uniformly in the shifts by Hölder, since the weights are at most three
times the original ones and each single-shift sixth moment is the same
by common translation. In particular the formulas define continuous forms
on the profiles. On six-slot test functions the bounded shift moments
give distributions by Fourier inversion, with product tests sufficient
as in §3.

For a translation let \(x'=x+vt-mt,\ y'=y-vt-nt\) be the representatives
in \(I_t\). Use \(c,c'\in\{A,B\}\) for the original and new endpoints.
The quasi-period contributes \(e^{i(m+n)\theta}\). The face \(A\)
contributes \(-e^{i\theta}\), the face \(B\) contributes \(1\).
Conjugating the original factor and averaging over \(\theta\) leaves
exactly
\[
                c'=c+(m+n)t,\qquad s=c+x+y=c'+x'+y'.
\]
For \(s>1/2\), both endpoints must be \(B\), and all four free
coordinates lie within \(3t/2-1/2\le t/3\) of \(B\). Their circular
displacements of \(t/3\) are impossible up to null boundaries.
The same reasoning applies for \(s<-1/2\). Thus the deficit vanishes
on these traces, including all cross terms. Every slot lies in
\([-3/14,3/14]\) by profile support, so the distance bound holds.
Trace preservation in the Schur integrals and permutation symmetry
give (P2) for every triple.

For (P3), restrict the face functions to \(|s|\le1/2\), which leaves
the deficit unchanged. There it is bounded above by the ordinary face
norm since the filtered form is positive on every input. All the
retained shapes are in \(E_*\) up to null sets. Indeed, translate back
to \(0<x<y<z<1\). In the lower half \(1<r=x+y+z<3/2\) one has
\[
 x\ge2/7,\quad z\le5/7,\quad z-x\le3/7,\quad
 4/7\le k'=x+y<1,\quad \sigma=2-1/k'\ge1/4 .
\]
Thus the extra upper restriction on \(x\) in Wang A.7 is inapplicable,
and the remaining lower threshold \(k'f(\sigma)\) is below \(0.173\).
The inequalities \(3x+r>3/2,\ 3z+r<9/2\) also hold. Use reflection
in the upper half. Integrating the restricted ordinary face norms
in \(t\) counts each shape once, including the discarded middle cube
on its own interval. This proves (P3).

For the exact mass, scale the two free variables to \([0,1]\) and
the endpoint to \(c=0,1\). Each face profile at zero becomes \(t^3 h_c\),
where \(h_c(x,y)=(x-c)(y-c)(y-x)/2\). The two free differentials
supply another \(t^2\). Suppress the common factor \(9!t^8/4\).
The identity contributes \(\sum_c\int h_c^2=1/240\).
The translations are adjoints with equal real contributions.
For \(v=1/3\) the following entries are **per choice** of \(c\).
Integrate \((2c-1)(2c'-1)h_c(x,y)h_{c'}(x+v-m,y-v-n)\) with
\(c'=c+m+n\).

| \((m,n)\) | \(c\) | \(x\) | \(y\) | Integral |
|---|---|---|---|---:|
| \((0,0)\) | 0 or 1 | \([0,2/3]\) | \([1/3,1]\) | \(-17/32805\) |
| \((0,-1)\) | 1 | \([0,2/3]\) | \([0,1/3]\) | \(-8/32805\) |
| \((1,0)\) | 0 | \([2/3,1]\) | \([1/3,1]\) | \(-8/32805\) |
| \((1,-1)\) | 0 or 1 | \([2/3,1]\) | \([0,1/3]\) | \(-277/1049760\) |

These are elementary polynomial integrals. For example in the first
row with \(c=0\), set \(u=y-v,\ b=1-v\). The integrand on \([0,b]^2\)
is \(x(x+v)u(u+v)((u-x)^2-v^2)/4\). With
\(J_i=b^{i+3}/(i+3)+vb^{i+2}/(i+2)\) this gives
\((2J_0J_2-2J_1^2-v^2J_0^2)/4\). For all rows one can expand and
replace \(x^iy^j\) by the product of the two interval power integrals.
Alternatively each variable has degree at most four, so on each
interval its integral equals the length times the weighted sum at five
equally spaced points including the ends, with weights
\((7,32,12,32,7)/90\), as checked on \(1,x,\ldots,x^4\).
The sum is \(-359/174960\). The retained fraction is therefore
\(1-480\cdot359/174960=11/729\), and \(42\cdot11/729=154/243\).
Integration in \(t\) proves (P4). \(\square\)

The deficit here cannot itself be positive on cubic squares by §3.
Its sign changes are compatible with genuine moments for \(P\).
The example precludes a deduction of the lower constant 42 solely
from the stated relaxation, even with unlimited shifts.

## 5. Smooth changes in the central region

There is also a local reason why small deficits survive. Put \(I=I_1\)
and take a real smooth function \(q\) compactly supported in \(I^6\),
invariant under permutations and simultaneous negation. Define
\[
 Q(b)=\int b(u)q(u)\,\delta\Big(\sum u_i\Big)\,du ,
\]
where the delta eliminates the sixth variable with factor one.

**Theorem SmoothChanges.** For all sufficiently small \(|\epsilon|\),
\(F-\epsilon Q\) is a genuine sixth moment on all real shifts. Suppose
also that (P2) holds on the trace-plane support and every three-slot
projection of that support, after ordering, lies in \(E_*\) up to
null sets. Then (P3) holds for the deficit \(\epsilon Q\) as well.

**Proof.** We first give a second representation of the full tensor.
For integers \(j\) use \(e_j(x)=(-1)^j e^{2\pi ijx}\) on \(I\).
A real finitely supported vector \(w\) gives real values
\[
 X_{w,\alpha}(a)=\int_I e^{i(a+\alpha)x}\sum_j w_j e_j(x)\,dx .
\]
For \(T=(i<j<l)\) let \(b_T\) have entries \((j-l,l-i,i-j)\)
at these three sites and zero elsewhere. With \(\psi(i)>0\) proportional
to \((1+|i|)^{-2}\) and \(\sum_i\psi(i)=1\), one has
\[
 F(a,b)=\int_{\mathbb R}
 \sum_{T=(i<j<l)}
 \frac{9!\,\psi(i)}{(2\pi)^6\Delta(T)^4}
 \prod_{r=1}^3 X_{b_T,\alpha}(a_r)X_{b_T,\alpha}(b_r)
 \,\frac{d\alpha}{2\pi}.                                      \tag{P5}
\]
Indeed, first fix \(\alpha\) and apply Parseval to \(H_a,H_b\) on
the full cube with frequencies \(-\alpha-2\pi j\). As in (P1),
repetitions vanish and sorting cancels the cube factorial. A coefficient
is a unit phase independent of \(a\) times
\[
 (2\pi)^3\Delta(T)\prod_{r=1}^3
 \frac{2\sin((a_r+\alpha)/2)}
 {\prod_{d\in T}(a_r+\alpha+2\pi d)} .
\]
This time the Cauchy determinant has three reciprocal columns, by
integrating all three variables. The determinant formula follows by
the same evaluation proof, now with three degree-two polynomials.
Partial fractions give \(X_{b_T,\alpha}\) equal to the single ratio
times \(\pm(2\pi)^2\Delta(T)\). Thus the fixed-phase weights are as
in (P5) **without** \(\psi(i)\). Average over one period of length
\(2\pi\) in \(\alpha\). Translating all sites by \(n\) adds \(2\pi n\)
to the modulation up to a common sign on \(X\). Grouping the translates
for each pair of gaps unfolds the average to the real line. Splitting
each such integral back among translates with weights \(\psi(i)\)
proves (P5). Absolute convergence follows from the diagonal pairings.

We need a uniform finite-dimensional estimate. For a set \(S\) of
three to eight integers put
\[
 W_S=\{w\in\mathbb R^S:\ \sum w_j=\sum jw_j=0\},\qquad
 R=1+\max_{j\in S}|j|.
\]
For any homogeneous sextic \(p\ge0\) on \(W_S\),
\[
 \sup_{w\in W_S,\ |w|\le1}p(w)
       \le C R^B\sum_{T\subseteq S,\ |T|=3}p(b_T) .            \tag{P6}
\]
Here and below absolute constants and exponents can increase.

Induct on \(|S|\), starting with a line spanned by an integer vector
\(b_T\) of length at least one. Normalize a nonzero left side to one.
Each restriction to \(w_j=0\) has unit-ball norm at most
\(\delta=C R^B\sum_T p(b_T)\) by induction. Suppose \(\delta<1\).
On that restricted unit ball, every ambient unit directional derivative
in \(W_S\) is \(O(\sqrt\delta)\). Indeed the second derivatives on the
ball of radius two are bounded by norm equivalence in bounded dimension.
Taylor's inequality in both directions at distance \(\sqrt\delta\)
gives the bound by nonnegativity, with zero derivative at a zero.

The linear map taking a sextic to these restrictions and the restrictions
of all its first derivatives is injective. For \(|S|\ge4\) the coordinate
forms on \(W_S\) are pairwise nonproportional and nonzero, as seen by
choosing a triple through one index omitting another. Vanishing data
would force divisibility by \(\prod_{j\in S}w_j^2\), of degree at least
eight. The inverse on the image has norm at most a fixed power of \(R\)
times an absolute constant. In detail, eliminate two coordinates by the
two equations, both in \(W_S\) and separately on each hyperplane.
The parametrizations have entries rational of numerator and denominator
\(O(R)\) by the two-by-two formula, and their inverses are coordinate
projections. Use derivatives along the columns of the parametrization
of \(W_S\), of length \(O(R)\). In these coordinates the map on monomial coefficients
has bounded size and rational entries of polynomial height. A nonzero
full-column minor has absolute determinant at least \(cR^{-B}\) by
clearing denominators. Apply Cramer's rule. Passing between these
coefficient norms and ball norms costs only polynomial factors by
homogeneity and norm equivalence in the free coordinates. Hence
\(1\le C R^B\sqrt\delta\), proving (P6).

Expand \(q=\sum_{\mathbf n}c_{\mathbf n}\prod_{r=1}^6 e_{n_r}(u_r)\).
The coefficients are real by simultaneous negation and decrease faster
than any power. In each slot we can replace the coordinate vector
\(\mathbf e_j\) of \(e_j\) by
\[
       w(j)=\mathbf e_j+(j-1)\mathbf e_0-j\mathbf e_1 .
\]
Indeed the Fourier series and its derivative vanish at the endpoints
in each variable, giving both cancellations for each fixed choice
of the other indices. Thus each product now uses six vectors of norm
\(O(R)\) in \(W_S\), \(S=\{0,1,n_1,\ldots,n_6\}\). Terms with a zero
vector drop out. Fourier inversion of the delta expresses \(Q\)
as the integral in \(\alpha\) of these products evaluated via
\(X_{w,\alpha}\), with measure \(d\alpha/(2\pi)\). This is ordinary
one-dimensional inversion of a convolution at zero. Each one-slot
transform has \(L^6\) norm \(O(R)\) by the finite sum of translated
sinc functions, so Hölder and rapid decay justify termwise integration.

For each multi-index reserve a tensor
\[
 C|\epsilon c_{\mathbf n}| R^B\sum_{T\subseteq S,\ |T|=3}b_T^{\otimes6}
\]
from the weights of (P5). This tensor minus
\(\epsilon c_{\mathbf n}\operatorname{Sym}\bigotimes_r w(n_r)\)
is a positive sum of sixth powers in \(W_S\). Indeed (P6) and
polarization bound the absolute value of the mixed evaluation of
any nonnegative sextic by \(C R^B\sum_T p(b_T)\). This proves the
assertion by finite-dimensional separation. The cone generated by
sixth powers is closed since its slice of unit mass against \(|w|^6\)
is the convex hull of a compact set.

The available weight of any \(T\subseteq S\) is at least \(cR^{-14}\)
by (P5). The fraction used at any triple is therefore at most
\(C|\epsilon|\sum_{\mathbf n}|c_{\mathbf n}|R^{B+14}\), uniformly
less than one for sufficiently small \(|\epsilon|\). Choose each
finite decomposition once before modulation by \(\alpha\). The unused
weights and these decompositions give the required common positive
measure. Diagonal integrals converge by the budget bound and the
absolute estimate for \(Q\), hence so do all mixed moments by Hölder.
Normalize as in §2.

Finally symmetrize the two triple inputs of \(Q[b,b]\) and substitute
\(Vh_b/6\) and its reflected conjugate. Integrating both tangent
operators by parts on the trace plane differentiates only the smooth
density. The resulting bounded kernel has the same support restriction.
At each trace the free pairs range over bounded sets, so Cauchy–Schwarz
and integration in the trace give
\[
                       |Q[b,b]|\le C_q\int_{E_*}|h_b|^2 .
\]
This proves (P3) for sufficiently small \(|\epsilon|\). \(\square\)

For example, one can take a smooth nonnegative bump in a small ball
around the origin, positive at zero and invariant under the stated
symmetries. More generally the geometry of
[SphericalCeiling](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#2-a-stronger-bound-from-a-sphere-in-six-variables)
allows smooth radial densities supported strictly inside
\(\sum u_i^2<1/8\) on the trace plane. This gives no uniform scale as a
density approaches the spherical test, nor does it justify that test
at its full coefficient. A quantitative obstruction at \(6\pi/715\)
for genuine moments, or a stronger lower deduction exploiting their
positivity, would require a further argument. The
[pooled arithmetic sign](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#6-a-zero-shift-criterion-for-the-full-lower-constant)
is a separate route to 42.
