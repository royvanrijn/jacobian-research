# Computing the actual Gaussian period kernel

## Result and output

Fix any number of variables, a nonsingular symmetric rational covariance
\(C\), and any polynomial \(P\in\mathbb Q[X]\). Use the normalized Wick
functional for \(C\), including indefinite split pairs. Write
\(O=\mathbb Q[t]\), \(F=\mathbb Q(t)\), \(D=O\langle\partial\rangle\),
\(B=F\langle\partial\rangle\), where \(\partial t=t\partial+1\). Put

\[
 H=O[X]/\sum_i(\partial_i-(C^{-1}X)_i+tP_i)O[X],\qquad
 \partial[A]=[A_t+PA],\qquad \Phi[A]=E[Ae^{tP}].
\]

There is a terminating algorithm returning finite left \(D\)-generators of

\[
 T=\ker(H\to F\otimes_O H),\qquad
 K=\ker\Phi=\bigcap_{k\ge0}t^k H,
\]

a presentation of the actual image, its rational connection and the
coordinates of any polynomial amplitude. In particular it computes all
relations on any finite list of marked periods, with polynomial differential,
polynomial, rational or constant coefficients. The kernel in the space of
amplitudes is the inverse image of \(K\) under \(O[X]\to H\). No finite
\(O\)-generation of \(H\) or of the image is required.

For \(P=W(1+Z)^2Y\), the calculation below gives **\(T=K=0\)**. In particular
every vanishing polynomial-time amplitude is a polynomial Gaussian divergence.
The actual image has rank four even though the vacuum generates only two
generic directions. In contrast, for \(P=X^2\) a whole punctual summand
at \(t=1/2\) is invisible over \(F\), and for \(P=X^4\) there is a nonzero
generic kernel.

The key is to select **one series for the whole connection**. Minimizing
its equation determines the actual quotient over \(F\). Two polynomial
contractions, before and after minimization, distinguish source torsion
from new generic relations. The [implementation](gaussian_actual_kernel.py)
uses an explicit version of both steps. The [completion theorem](GAUSSIAN_FORMAL_COMPLETION_AND_POLYNOMIAL_HOM.md)
gives the intersection identity. The same proof for \(C\) follows by
diagonalization and the one-variable recurrence with variance \(c\),
\(E[X^j]=c(j-1)E[X^{j-2}]\).

## 1. Keeping the marks and selecting a cyclic period

Use the [whole integration construction](WHOLE_GAUSSIAN_SOURCE_HOM_AND_EFFECTIVE_CUTOFFS.md),
Sections 1–2 and 4. In [Oaku, Section 3, pp. 14–15](https://www.lab.twcu.ac.jp/oaku/Oaku2013.pdf#page=14)
use the module immediately before Definition 4, stopping before Algorithm 3
extracts the integration ideal. The changed quadratic part still gives a
rank-one polynomial exponential connection. Its commuting defining operators
reduce all derivatives to polynomials, with no polynomial relation on the
generator. Its characteristic variety is the zero section. We get
\(H=D^s/N\) with marks \(e_i=[A_i]\) and a way to express arbitrary
amplitudes in those marks. In the integration recurrence one can integrate
by parts in the quotient itself. Each term of lower integration weight
lowers spatial degree after moving spatial derivatives to the left.
Alternatively enumerate polynomial combinations of the marks and spatial
divergences by increasing degree and solve the finite coefficient systems.
Spanning guarantees termination. For zero variables take just the mark
\(1\) and relation \(\partial-P\).

Pass to \(H_F=B^s/BN\). Row-reduce the relations by leading derivative
order, breaking ties by position. Cancel equal leading positions by left
multiples, retaining the row of lower order. Each replacement lowers the
other leading term, so this stops. Rows of distinct leading positions
already form a basis for division, since the largest term of any nontrivial
combination cannot cancel. Holonomicity gives finite rank \(r\), so each
position has a pivot. The standard derivatives below the pivots give a
basis \(b\) written as a column, with \(\partial b=A b\). Here \(r>0\)
because \(\Phi[1](0)=1\) and the target embeds in \(\mathbb Q((t))\).

For a row \(v\) write \(\nabla v=v'+vA\). Try the marks for a cyclic
element \(h\) by testing the first \(r\) derivative rows for independence.
If necessary choose an ordinary rational point \(a\) of \(A\). Starting
with \(v=0\), for \(j=0,\ldots,r-1\) add

\[
 (t-a)^j(e^{\rm row}_{j+1}-(\nabla^jv)(a))/j!
\]

to \(v\), where the \(e^{\rm row}\) are coordinate rows. This corrects
jet \(j\) and leaves earlier jets unchanged. Thus \(h=vb\) is cyclic
and has a polynomial lift \(h=\sum H_i e_i\) in \(H\).
Let \(J_j=\nabla^jv\), and let \(L\) be the primitive polynomial equation
from the first dependence, at order \(r\). Inverting the matrix of the
first \(r\) rows expresses each \(e_i=B_i h\) over \(F\), with
\(\operatorname{ord}B_i<r\). A relation over \(F\) need hold in \(H\)
only up to torsion. Every such relation holds on periods since the
localized map takes values in a field. In particular \(S=\Phi(h)\)
is nonzero, or every period including the vacuum would vanish.

For \(L=\sum c_{ij}t^i\partial^j\), set \(w=\min(i-j)\) over its support.
The initial order of any nonzero series solution is a nonnegative integer
root of \(b(z)=\sum_{i-j=w}c_{ij}(z)_{\underline j}\). Indeed this is the
lowest possible coefficient multiplier, including the case of negative
output exponent where the falling factorials vanish. Distinct degrees give
\(b\ne0\). Compute \(S\) **through** the largest such root by Wick contraction
of the lifted amplitude. Beyond it, the coefficient at \(t^{k+w}\)
determines \(S_k\) from earlier terms. This works at irregular singularities
and for divergent series.

[Bostan, Rivoal and Salvy, Theorem 2.2](https://mathexp.eu/bostan/publications/BoRiSa24.pdf#page=8)
(Math. Comp. 93, 2024) applies exactly to a rational polynomial operator
and a truncation specifying a unique rational formal series solution.
It supplies a minimal right factor \(M\) annihilating this solution.
Right division here is over \(F\). Indeed the least-order monic annihilator
right-divides every annihilator by the remainder test. The theorem solves
this scalar step. It does not choose the mark, identify the whole source
or contract the relations. Section 2 gives a separate constructive proof
of the scalar step used in the code, so no implementation of the cited
factor-degree routine is needed.

Now \(1,\partial,\ldots,\partial^{m-1}\) on \(S\) are independent over
\(F\), where \(m=\operatorname{ord}M\). The remainder of \(B_i\) on
division by \(M\) gives the actual coordinates of \(e_i\). Reduction of
any combination uses **left** multiplication followed by right division.
This gives rank \(m\) and generic kernel dimension \(r-m\).

## 2. A finite minimization algorithm with an explicit degree test

Here is the degree argument behind the implementation. It uses the
exterior-power method of factorization, compare
[Compoint and Weil, Appendix A.1, Lemma 10](https://www.unilim.fr/pages_perso/jacques-arthur.weil/Papers/compoint_weil_absolute_reducibility.pdf#page=24).
We give the argument including the bound at irregular points.

Try possible actual ranks \(m=1,\ldots,r-1\) in increasing order.
Suppose the true rank is \(m\). Choose a basis \(g\) of actual periods
over \(F\), so \(g'=Gg\), \(\Phi(b)=Cg\) with \(C\) now denoting a
rational \(r\times m\) matrix of rank \(m\). Then \(C'=AC-CG\).
Its vector of maximal minors \(u\) satisfies

\[
 u'=A^{[m]}u-\operatorname{tr}(G)u .
\]

This follows by differentiating each determinant one row at a time for
the left action and one column at a time for the right action. The matrix
\(A^{[m]}\) replaces one row index at a time with the corresponding row of
\(A\), using alternating signs. Clear denominators and divide by the
common polynomial gcd of \(u\) to obtain a primitive polynomial vector
\(v\). Thus for some \(\beta\in F\),

\[
 v'+\beta v=A^{[m]}v .
\]

Introduce a formal invertible symbol \(z\) with \(z'=\beta z\), so
\(y=zv\) satisfies \(y'=A^{[m]}y\). This only uses differentiation in
a Laurent polynomial ring. We bound \(d=\max_i\deg v_i\) without
knowing \(C,G,v\) or \(\beta\).

At each monic irreducible finite pole \(p\) of \(A^{[m]}\) use
\(\delta=(p/p')\partial\), and at infinity use \(\delta=-t\partial\).
Write \(x=p\) or \(1/t\), respectively, so \(\delta x=x\).
At a finite place choose a component \(v_i\) which is a unit there,
possible by primitivity. At infinity choose one of degree \(d\).
Then \(h_i=\delta y_i/y_i\) has valuation at least the minimum of zero
and the entry valuations of \((\delta t)A^{[m]}\), by the system and
minimal valuation of \(v_i\). At every other finite place the same
unit argument shows that \(\beta\) is regular.

For each possible component compute a nonzero scalar equation
\(\sum a_j\delta^j y_i=0\) by successive row dependence for the system.
Starting at the lower valuation bound, enumerate possible coefficients
of \(h_i\) up to exponent zero. At level \(k\le0\), with earlier terms
removed, let \(l=\min_j(\nu(a_j)+jk)\). The coefficient \(c\) at level
\(k\) must satisfy the nonzero residue-field polynomial

\[
 \sum_{\nu(a_j)+jk=l}\operatorname{in}(a_j)c^j=0.
\]

Indeed the ratios \(\delta^j y_i/y_i\) are obtained from \(1\) by
iterating \(\delta+h_i\). For \(k<0\) the multiplication term alone
can attain the next lowest level. For \(k=0\) the derivation acts
trivially on the residue field. This argument also allows \(c=0\).
For a negative level lift each root to the polynomial of degree
\(<\deg p\) representing it (a constant at infinity), and substitute
\(\delta+\tilde c x^k\) for \(\delta\) in the current operator.
This removes that term from the unknown logarithmic derivative. The
substitution preserves the top coefficient. There are finitely many
levels and branches, using factorization over number fields.

At a finite place the trace of the final constant coefficient is the
sum of residues of \(\beta\,dt\) over the roots of \(p\). In fact
\(h_i\,dp/p=\beta\,dt+dv_i/v_i\), and the unit contributes zero.
Each removed term \(\tilde c p^{k-1}p'\,dt\) has zero **total**
residue there, since it has no other finite poles and is \(O(t^{-2})dt\)
at infinity. At infinity the constant coefficient equals
\(\operatorname{res}_\infty\beta\,dt-d\). Sum over the places including
infinity. The residue sum of a rational differential is zero by partial
fractions, so some choice of these finitely many values sums to \(-d\).
Over \(\mathbb Q\) take the floor of the negative sum of the separate
minima, allowing every component. An empty set or negative bound excludes
rank \(m\).

Clear the rows \(J_0,\ldots,J_m\) with **one** common denominator.
A relation on these derivatives of \(S\) is obtained from the alternating
maximal minors of the resulting matrix times \(C\) (take the product
before the minors). The first \(m\) derivatives are independent by
cyclicity and minimality. By Cauchy–Binet the common scalar in the minors
of \(C\) can be removed, leaving polynomial coefficients of degrees at
most the bound for \(d\) plus the sum of the \(m\) largest cleared row
degrees. Call this bound \(b_m\).

Solve for coefficients of that bounded degree annihilating \(S\) modulo
\(t^p\), using the recurrence and enough extra terms for differentiation.
An empty nonzero ansatz excludes this rank. For a surviving operator
\(U\), compute an annihilator of \(U S\) by row dependence starting at
\(\sum U_jJ_j\). The zero row needs only the identity operator.
The origin indicial bound from Section 1 decides equality to zero. If
the available precision is insufficient, increase it to at least twice
its value and beyond this new bound, and solve again. The nested spaces
of candidates are subspaces of one finite-dimensional vector space for
this order. Eventually they equal their intersection, the exact
annihilators. Hence each test terminates. The first success gives \(M\),
after removing common content. If no smaller order succeeds, use \(L\).
This is a fixed-degree version of formal minimization. No stabilization
of an unbounded sequence of guessed orders or degrees is used.


## 3. Pullback to polynomial time, including torsion

Use \(P_0=M\) and \(C_i=B_i\bmod M\) for the actual kernel. Use
\(P_0=L,\ C_i=B_i\) for source torsion. Temporarily adjoin a free mark
\(e_0\) for \(h\) and clear each denominator \(C_i=U_i/q_i\) on the
left. In the enlarged free module use the rows

\[
 R_0=P_0 e_0,\qquad R_i=q_i e_i-U_i e_0 .
\]

Over \(B\) these generate all relations by elimination and scalar
division. Over \(D\) we need their **contraction**
\(\mathcal R=(\sum B R_j)\cap D^{s+1}\).
We give the univariate computation explicitly. It is a triangular
module version of the scalar Weyl closure problem.

Write \(R\) for the matrix of rows. The quotient of \(\mathcal R\)
by their polynomial span is the left module

\[
 \{V\in B^{s+1}: V R\in D^{s+1}\}/D^{s+1}
\]

via \(V\mapsto VR\), by triangular independence. Every element has a
polynomial denominator. By Bézout it splits into primary parts, and each
\(p\)-primary part is generated over \(D\) by the elements killed by
\(p\). Indeed if \(p^a v=0\), then \(u=p^{a-1}v\) is killed by \(p\),
and \(p^{a-1}\partial^{a-1}u=(-1)^{a-1}(a-1)!(p')^{a-1}u\)
by commutation. The coefficient is invertible modulo \(p\).
Subtract a polynomial multiple of that derivative from \(v\) and induct
on \(a\). This handles arbitrarily high denominator powers.

For classes killed by \(p\) take representatives \(p^{-1}V\) with
polynomial operators \(V_j\) whose left coefficients have degree
\(<\deg p\). We need

\[
 V_iq_i=0\bmod p,\qquad V_0P_0=\sum_i V_iU_i\bmod p .
\]

Reduction modulo \(p\) refers only to the **left coefficients after
multiplication**. For \(i>0\), \(\operatorname{ord}V_i<\nu_p(q_i)\):
if the order is \(k\ge\nu\), the coefficient at order \(k-\nu\) is
the nonzero leading coefficient times
\(\binom{k}{\nu}q_i^{(\nu)}\) modulo \(p\).
Only factors of \(\operatorname{lc}_\partial(P_0)\prod q_i\) can
occur, since elsewhere the leading coefficient of \(V_0P_0\) would
also survive.

For \(P_0=\sum a_j\partial^j\), put \(v_j=\nu_p(a_j)\) on its support,
\(s_0=\max(j-v_j)\). If \(V_0\) has order \(k\) and \(k+s_0\ge0\),
the coefficient at order \(k+s_0\) in \(V_0P_0\) modulo \(p\) is its
leading input coefficient times

\[
 \sum_{j-v_j=s_0}(k)_{\underline{v_j}}\,(p')^{v_j}
                  (a_j/p^{v_j})\pmod p .
\]

This polynomial in \(k\) is nonzero by distinct falling-factorial
degrees. With zero operators assigned order \(-1\) for bounding purposes,
let \(c\) be the maximum of \(-1\) and
\(\nu_p(q_i)-1+\operatorname{ord}U_i\) over \(p\mid q_i,\ U_i\ne0\).
Then \(k\le c-s_0\) or \(k\) is a nonnegative integer root of the
displayed polynomial. A resultant norm suffices to find those roots.
Thus a finite rational linear system gives every needed \(V\).
Adjoin \(p^{-1}VR\) for a basis of its solutions at each candidate
prime. The generation argument proves completeness.

Substitute \(e_0=\sum H_i e_i\) in all rows. Every original relation
already occurs with zero \(e_0\) component, and substitution preserves
relations. Hence the resulting rows generate the exact polynomial
preimage. In the case \(M\), the map to formal series and its localization
have the same kernel on polynomial inputs by injectivity of
\(\mathbb Q[[t]]\to\mathbb Q((t))\). In the case \(L\) we have exactly
the kernel of rationalization. Reduce the two lists modulo \(N\) to
get \(K,T\) in \(H\). The actual preimage presents \(H/K\) on the
original marks. For instance \(t\partial-1\) alone misses
\(\partial^2\) in the annihilator of \(t\), since
\(\partial(t\partial-1)=t\partial^2\). The contraction adds it.

For a separate list of amplitudes, express their images in the minimal
frame. One can adjoin the list as redundant marks with defining relations
and eliminate the other positions over \(D\). Polynomial linear relations
also follow by clearing a common denominator of their coordinate matrix
and computing its polynomial syzygies. Rational relations use ordinary
row reduction and constant relations use coefficient comparison.

All loops now have a termination argument. Over a number field the same
proof works, taking the finite set of possible negative residue sums and
retaining its nonnegative integers in place of ordered minima. More
generally the proof works over characteristic-zero fields with effective
whole integration, polynomial factorization over the field and finite
extensions, and extraction of integer roots. This is a pointwise algorithm.
The code below uses rational inputs. There is no claim of an algorithm
on unpresented constants, a uniform coefficient stratification, or an
intersection algorithm over arbitrary nonreduced rings.

## 4. The quartic from the polynomial source

Use the split covariance and notation of the
[quartic baseline](GAUSSIAN_QUARTIC_BASELINE_RANK_FOUR.md),
\(P=W(1+Z)^2Y\), \(f=[1]\), \(k=[1-Z]\), \(j=[2(1+Z)Y]\),
\(h=[Z^2]\). We construct a presentation without assuming that any
periods are independent.

First invert \(t\), writing \(R=\mathbb Q[t,t^{-1}]\).
We may also invert \(1+Z\) in the spatial calculation. Indeed
\(\partial_W-Z+t(1+Z)^2Y\) is linear over \(R[Z,Y]\) and reduces to
\(\partial_W+1\) modulo \(1+Z\), an automorphism on polynomials by the
finite geometric series. Thus multiplication by \(1+Z\) on its cokernel
is surjective by lifting modulo \(1+Z\), and injective by reducing a
witness modulo \(1+Z\) and dividing it. Localization therefore induces
an isomorphism on this cokernel, intertwining the remaining commuting
connections. This argument precedes the \(Z\)-quotient.

Set \(c=(1+Z)^2\), \(s=Z/(tc)\). The \(Y\) operator
\(\partial_Y-Y+tcW\) now eliminates positive powers of \(W\) with
unit leading coefficient and no relation on the \(W\)-free part. The
commuting \(W\) operator there imposes \(tcY-Z=0\), so we evaluate
at \(Y=s\). On a representative \(a(Z,t)\) the residual operators are

\[
 a_Z+(-ss_Z-c'/c)a,\qquad a_t+(s^2-1)a/t.
\]

For example \(W b(Y)\) reduces to \((Yb-b_Y)/(tc)\) before evaluation.
With \(u=(1+Z)^{-1}\), \(s=(u-u^2)/t\), the spatial operator becomes
\(-(\partial_u-ss_u)(u^2a)\). Its image on \(R[u,u^{-1}]\) therefore
gives precisely the relations on \(F_n=[u^n]\)

\[
 2F_{n+3}=3F_{n+2}-F_{n+1}+nt^2F_{n-1},\qquad n\in\mathbb Z .
\]

The four indices \(-1,0,1,2\) freely span. Each nonnegative \(n\)
eliminates a distinct highest power, each negative \(n\) a distinct
lowest power with unit coefficient. In a finite relation first take the
largest nonnegative index, then the smallest negative one. Neither
extreme can contribute to a relation among the four survivors.

In this quotient put \(a=2F_1-F_0\). Then \(f=F_0,\ k=2F_0-F_{-1}\),
\(tj=f-a\). Directly using
\(F_n'=-F_n/t+(F_{n+2}-2F_{n+3}+F_{n+4})/t^3\)
and the recurrence gives

\[
 F_2=(a+f)/2-2t^2f-4t^3 f',\quad a'=0,\quad
 (tk)'=f,\quad L_f f=0,\qquad
 L_f=16t^3\partial^2+(48t^2-1)\partial+12t.
\]

Thus \(a,f,f',k\) is an \(R\)-basis. Reducing
\(F_{-2}-2F_{-1}+F_0\) gives
\(h=-j/(2t)+f+8tf'+2k\).
These calculations concern the **source**. They also show that
\(j,k\) generate after inverting \(t\).

By the [injectivity argument at zero](GAUSSIAN_FORMAL_COMPLETION_AND_POLYNOMIAL_HOM.md#2-the-actual-period-kernel-is-the-infinite-divisibility-part),
\(H\) embeds in this localization. The polynomial identities just found
therefore hold in \(H\). In fact \(N_0=Dk+Dj\) equals \(H\). It contains
\(f=(t\partial+1)k\), and \(f'=(t\partial+1)j\). Modulo \(tN_0\)
all derivatives of \(k,j\) reduce to derivatives of \(f\) by
differentiating these equations (diagonal factor \(l+1\) at derivative
\(l\)). In \(\partial^l L_f f=0\) the term \(-f^{(l+1)}\) is the
unique highest surviving derivative modulo \(tN_0\). Thus \(N_0/tN_0\)
is spanned by \(f\), nonzero in \(H/tH\). It follows that
\(N_0\cap tH=tN_0\), and injectivity of \(t\) gives \(H/N_0\) no
\(t\)-kernel. Since this quotient vanishes after inverting \(t\), it is zero.

Write \(E=t\partial+1\). On the ordered marks \(h,k,j\) the following
three equations give a whole polynomial presentation:

\[
 L_f E k=0,\qquad \partial E k-E j=0,\qquad
 h=(2+(-8t^2\partial^2-16t\partial-5)E)k+\tfrac12\partial j .
\]

The last identity substitutes \(j/t=f'/t-j'\) and \(L_f f=0\).
Eliminate \(h\). Over \(R\) the first two relations leave at most
\(k,k',k'',j\), hence are complete by the free basis above. They
are already saturated at \(t\). If a combination vanishes coefficientwise
modulo \(t\), its second multiplier must vanish modulo \(t\) by the
\(j\) column, since \(\partial^l E\) reduces to
\((l+1)\partial^l\). Then its first multiplier vanishes by the \(k\)
column, since \(\partial^l L_f E\) has leading surviving term
\(-(l+2)\partial^{l+1}\). Divide both multipliers by \(t\) on the left
and iterate. This proves completeness before localization.

## 5. Exact output and replay

Reduction in this presentation gives the generic basis \(h,h',k,j\).
The first mark \(h\) is cyclic. The scalar equation for its period has
coefficients in ascending derivative order, up to scale,

\[
 \begin{split}
 &(1440t^4+696t^2+4,\quad20160t^5+1512t^3+2t,\\
 &29520t^6+660t^4-4t^2,\quad10560t^7+148t^5-t^3,\quad
 960t^8+16t^6).
 \end{split}
\]

The determining jet through degree two is \((0,0,1)\) by Wick.
Here are the exclusion tests. The last column is the rank of the
matrix on all coefficients of a polynomial operator of the indicated
order and degree at most the indicated bound.

| Order | Minor degree bound | Operator degree bound | Output coefficients tested | Rank / columns |
|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 10 | 6 / 6 |
| 2 | 3 | 13 | 46 | 42 / 42 |
| 3 | 3 | 26 | 112 | 108 / 108 |

The checker also builds these matrices directly from
\([t^l]\Phi(h)=\binom{2l}{l-2}E[Y^l]\), with out-of-range binomials
zero. The degree proof is essential to this exclusion. The
[baseline, Sections 1–4](GAUSSIAN_QUARTIC_BASELINE_RANK_FOUR.md)
gives another proof by rational primitives and a cyclic determinant.
Contraction returns thirteen possibly redundant nonzero rows before
reduction. Each reduces to zero in the polynomial presentation.
Equivalently, rank four gives generic injectivity and the free localized
source plus injectivity at zero give global injectivity. Thus the **three
displayed equations already generate all actual polynomial differential
relations** on these marks. On arbitrary amplitudes the kernel is exactly
the original sum of spatial divergences. For example
\((1+Z)^2(ZW-Y^2)\) belongs to that sum, whereas adding 1 gives \(f\).

Run from the repository root with Python 3.12.3, SymPy 1.14.0 and
Singular 4.3.2 (random seed 1, same library as the whole-source producer).

~~~sh
.venv/bin/python research/moments/vanishing/verify_gaussian_actual_kernel.py
~~~

The [checker](verify_gaussian_actual_kernel.py) passed internally on the
quartic presentation, the zero phase, \(1,X,X^2,X^3,X^4,X_1X_2\)
with standard covariance, the scalar closure control and the indicated
residue-field and corrupted-amplitude tests. For the same singular equation
\((t\partial^2-6\partial)S=0\), the determining jets of \(1\) and
\(1+t^7\) selected distinct order-one annihilators. In the one-variable quadratic
and quartic cases it found \(K=D\cdot [X]\), with \(T=K\) and \(T=0\), respectively. For the quadratic
one can see the point class directly. With \(q=1-2t\), odd powers satisfy
\(q[X^{2l+1}]=2l[X^{2l-1}]\) and \(q[X]=0\). The assignment
\([X^{2l+1}]\mapsto 2^l l!/q^{l+1}\bmod O\), killing even powers, respects
all spatial relations and detects \([X]\).

For standard rational inputs in positive dimension use the following interface from the
directory containing the scripts.

~~~python
from gaussian_actual_kernel import gaussian, period
result = gaussian({"dimension": 1, "phase_terms": [[[4], 1]]})
assert result["kernel"] and not result["torsion"]
assert not period(result, [([2], 0, 1), ([0], 0, -1), ([4], 1, -4)])
~~~

The amplitude triples are spatial multi-index, time exponent and rational
coefficient. The result gives marks, source and image relations, kernel
and torsion generators modulo the source, cyclic lift, scalar equations,
initial jet, rank tests and minimal-frame coordinates. Operators are
tuples of left coefficients in ascending derivative order. The empty
tuple is zero. The quartic uses `presented` on the explicit split source.
The automatic standard-input wrapper uses the retained
[Singular producer](gaussian_source_hom_producer.py) and relies on its
presentation completeness for statements inside \(H\). These are local
exact computations, without independent replay, formal verification or
external mathematical review. No complexity guarantee or general
safety-to-purity implication follows.
