# Logarithmic-shift pairs for genera of binary quadratic forms

The fixed-discriminant pair asymptotic below uses the existing zero-free
and weighted-dilation imports ZF and G. It removes the discriminant,
conductor and class-number restrictions from the genus-level pair
application, and permits two different genera. The arithmetic model
calculation and its local-to-global input are unconditional.

## Statement

Let \(R_i\) be a fixed genus of primitive positive definite integral
binary quadratic forms of discriminant \(d_i<0\), for \(i=1,2\).
Let \(f_i\) indicate the positive integers represented by some class
in \(R_i\), and set \(f_i(n)=0\) for \(n\le0\). Write \(b_i=b(d_i)\)
for the Bernays counting constant. Denote the local value set of \(R_i\)
in \(\mathbb Z_p\) by \(S_{i,p}\), its Haar measure by \(s_{i,p}\), and
put
\[
 S_{12}(h)=\prod_p\frac{\mu_p(S_{1,p}\cap(S_{2,p}-h))}{s_{1,p}s_{2,p}}
 \qquad(h\ne0).
\]
Let \(D_i\) be the fundamental discriminant of \(\mathbb Q(\sqrt{d_i})\),
\(\chi_i=(D_i/\cdot)\), and let \(B\) contain \(2\) and every prime
dividing \(d_1d_2\). Set
\[
 m=8\prod_{\substack{p\in B\\p>2}}p,\qquad
 J_{12}(h)=
 \prod_{\substack{p\mid h,\ p\notin B\\\chi_1(p)=\chi_2(p)=-1}}
      \frac{p-1}{p-2},\qquad \delta_m=\frac{1}{8192\varphi(m)} .
\]
The conductors of both \(\chi_i\) divide \(m\). All constants below
may depend on the fixed genera and on \(B\).

**Theorem GenusLogarithmicPairs.** Under the
[scoped ZF and G inputs](PRIMITIVE_NORM_BINARY_IMPORTED_INPUTS.md),
for every fixed \(A>0\), uniformly for \(1\le |h|\le(\log X)^A\),
\[
 \sum_{X<n\le 2X} f_1(n)f_2(n+h)
 =\frac{b_1b_2 X}{\log X} S_{12}(h)
   +O_{R_1,R_2,B,A}\!\left(\frac{XJ_{12}(h)}
                          {(\log X)^{1+\delta_m}}\right). \tag{1}
\]
The same estimate holds on \(1\le n\le X\). The error is additive,
including on locally obstructed shifts.

For \(R_1=R_2=R\), \(S_{12}(h)\) is Heimrath's normalized singular
series for \(\{0,h\}\). The bound
\(J_{12}(h)\ll \log\log(3+|h|)\) follows from
\((p-1)/(p-2)=(1-1/p)^{-1}(1+O(p^{-2}))\) and the standard
bound for \(|h|/\varphi(|h|)\). The one-point estimate established
below also supplies its own rate for replacing \(b(d)/\sqrt{\log X}\)
by \(N_R(X)/X\). Thus (1) gives **Hypothesis \(U(2)\)** for every
fixed genus under the same imports, and the genus's first two
factorial moments and Poisson variance follow from
[Heimrath's Theorem 7.3 and §8](HEIMRATH_POISSON_QUADRATIC_FORMS.md).
The mixed [class discrepancy estimate](HEIMRATH_CLASS_CORRELATIONS.md#consequences-for-correlations-moments-and-patterns)
also gives (1) with either or both genus indicators replaced by
individual classes, with the same main term and error. The extra
discrepancy on this shift range is \(O(XL^{-5/4}(\log\log X)^{O_{d_1,d_2}(1)})\)
since the class saving is at least \(1/4\) and the collision factor
is at most a fixed power of \(\log\log X\). For a dyad subtract the two
cumulative comparisons, and for negative \(h\) first translate the two
shifts to nonnegative ones, with \(O(|h|)\) endpoint error. In particular
class-level \(U(2)\) has the same singular series.
The [class–genus moment comparison](HEIMRATH_POISSON_MOMENTS.md#classgenus-moment-transfer)
also directly gives the same variance limit for each class.

## Local membership and its rough component

Choose a representative \(Q_i(x,y)=a_i x^2+b'_i xy+c_i y^2\)
of \(R_i\) with \(a_i>0\). The integral local-to-genus criterion
identifies \(f_i(n)\), for \(n>0\), with simultaneous membership
in all the \(S_{i,p}\). One proof first uses Hasse–Minkowski on
\(Q_i(x,y)-nz^2\) to obtain a rational vector \(u\) of norm \(n\).
Definiteness forces \(z\ne0\) in any nonzero rational solution.
For each exceptional prime use an isometry of the rational local
quadratic space sending an integral representation vector to \(u\).
Witt extension gives this isometry because \(n\ne0\). A reflection
in the orthogonal complement of \(u\) can make its determinant one.
At all other primes \(u\) is already integral. The intersection
in \(\mathbb Q^2\) of these finitely modified local lattices and the
unmodified lattices at the other primes is a rank-two lattice with
the prescribed localizations. This follows by sandwiching the
intersection between \(M\mathbb Z^2\) and \(M^{-1}\mathbb Z^2\)
and applying CRT in \(M^{-1}\mathbb Z^2/M\mathbb Z^2\).
In a rational basis of the resulting lattice, the coefficients
of \(Q_i\) are integral at every prime and the change-of-basis
determinant is a rational unit at every prime, hence \(\pm1\).
Choosing the orientation makes it \(1\). This gives a primitive
integral form of the same discriminant in the same genus that
represents \(n\). The forward implication is local equivalence.

At an odd \(p\notin B\) the unimodular binary form represents
all of \(\mathbb Z_p\) if \(\chi_i(p)=1\) and exactly the elements
of even valuation, together with zero, if \(\chi_i(p)=-1\).
These are the split and unramified nonsplit norm forms, respectively.
They follow by diagonalizing over \(\mathbb Z_p\) and using the split
product or the surjective norm on unramified units. At \(p\in B\)
we keep the actual value set of \(Q_i\), including the dyadic and
nonmaximal-order restrictions.

Use the outer scale \(L=\log X\), \(y=\exp(L^{2/5})\),
\(E=\exp(\sqrt L)\), \(S=\{p\le y\}\), and
\(V=\prod_{p\le y}(1-1/p)\). Write \(n=r v\), with \(r=n_S\)
and \(v\) \(S\)-rough. For \(X\) large enough that \(B\subset S\),
write
\[
 P_{i,y}(n)=\prod_{p\le y}1_{S_{i,p}}(n),\qquad
 g_i(v)=\prod_{\substack{p>y\\\chi_i(p)=-1}}1_{2\mid v_p(v)} .
\]
Then \(f_i(n)=P_{i,y}(n)g_i(v)\). For fixed \(r\),
\(P_{i,y}(rv)\) depends periodically on the rough unit \(v\bmod m\).
Indeed, its good-prime tests depend only on \(r\). At each bad
prime a unit multiplier congruent to \(1\bmod p\) for odd \(p\),
or \(1\bmod 8\) at two, is a local square, and multiplication
by it preserves \(S_{i,p}\) in both directions. The periodic
function on rough units may be extended by zero to nonunits.

An exact character identity is needed for the model's normalization.
Completing the square gives
\[
 Q_i(x,y)/a_i
 =N_{\mathbb Q(\sqrt{D_i})/\mathbb Q}
        \left(\frac{2a_i x+b'_i y+y\sqrt{d_i}}{2a_i}\right).
\]
Thus \(P_{i,y}(n)=1\) implies \((n/a_i,D_i)_p=1\) for \(p\le y\),
where \((\cdot,\cdot)_p\) denotes the Hilbert symbol. The real symbol
is \(1\) by positivity. For \(p>y\), \(a_i\) is a \(p\)-adic unit
for all sufficiently large \(X\), so the unramified symbols there
have product \(\prod_{p>y}\chi_i(p)^{v_p(n)}=\chi_i(v)\).
Hilbert reciprocity therefore gives the exact equality
\[
                   P_{i,y}(n)(1+\chi_i(v))=2P_{i,y}(n).  \tag{2}
\]
The signs at individual bad primes need not agree across genera.
The reciprocity argument uses their actual local representations.

## The comparison hypotheses

For each \(i\) use the reference multiplicative indicator \(g_{0,i}\)
that is unrestricted at \(B\) and at split primes, and imposes even
valuations at inert primes outside \(B\). Let \(F_{i,p}(s)\) be its
Euler factors and \(K_{0,i}\) its counting constant, as in
[(QP.6)–(QP.8)](QUADRATIC_CHARACTER_INDICATOR_PAIRS.md#2-statement-and-normalization).
The rough series at \(y\) is \((s-1)^{-1/2}H_{i,y}(s)\) with
\[
 H_{i,y}(1)/\Gamma(1/2)=K_{0,i}\prod_{p\le y}F_{i,p}(1)^{-1}.
\]
Use the fixed-depth Hankel density \(M_{i,K}\) of
[(QP.12)–(QP.15)](QUADRATIC_CHARACTER_INDICATOR_PAIRS.md#3-rough-density-with-exactly-two-principal-branches),
with the same smooth nonnegative extension outside fixed power ranges.
Define
\[
 \mathcal D_i(n)=P_{i,y}(n)(1+\chi_i(v))\,M_{i,K}(v)/V .
\]
The two rough branches remain the principal character and \(\chi_i\).
The bad-place multiplier is a fixed-period coefficient in the rough
variable, so it is allowed within the one-variable centering estimate
(QP.15). It does not create further branches in the function
before multiplication by that periodic test. More explicitly, on
each fixed record the residual tested is
\(g_i(v)-(1+\chi_i(v))M_{i,K}(v)/V\), multiplied by
\(P_{i,y}(rv)\) and the periodic test of (C3). Its period is
multiplied by at most \(m\). The underlying rough square has
the factors \(L(s,\eta)L(s,\eta\chi_i)\), with a square correction
absolutely convergent to the right of \(1/2\) and the deleted Euler
factors. For polylogarithmic conductor and height \(\exp(L^{1/10})\),
the classical zero-free region and Siegel's theorem allow the
line \(1-c/\log y\) used in (QP.15). Increasing \(K\) after the
fixed period and derivative budgets gives any requested log saving.

These are (C1)–(C3) of the
[shared comparison](SPARSE_ARITHMETIC_MODEL_COMPARISON.md#1-independently-checkable-hypotheses).
For (C1), \(\mathcal D_i\ll_K L^{-3/10}\) since the good inert
primes have density \(1/2\) and \(M_{i,K}(v)\) is bounded by the
leading term on the retained range. Its smooth extension has the
same bound. For (C2) choose primes \(p\le y\) in the identity
class modulo \(m\). Such primes are split for both characters,
are outside \(B\), and multiply by a local square unit at every
prime of \(B\). This establishes \(f_i(pn)=f_i(n)\) and
\(\mathcal D_i(pn)=\mathcal D_i(n)\) exactly, including powers,
with the outer cutoff and the rough component fixed.

For (C4) use the scale \(XJ_{12}(h)/L\), which lies between
fixed logarithmic powers times \(X\). The selected banks lie
above \(L^A\), so no bank prime divides \(h\) and the two-endpoint
bank laws are exactly those in (C4). Retain records at most \(E\).
The elementary tilted moment for smooth parts, as in CK §2,
bounds the count of larger records on \([1,3X]\) by
\(XL^{O(1)}\exp(-cL^{1/10})\). Retained bank divisibilities
specify a progression, or an empty cell, and at its record
primes the valuation exactness costs the usual one extra root.
At a good inert prime for an actual endpoint, forbid
\(v_p=1\) up to a fixed small power \(w=X^\epsilon\), costing
\(\rho_p=(p-1)/p^2\) in residue mass. For a model endpoint the
same necessary test stops at \(y\). If both endpoints have a
test at \(p\nmid h\), their forbidden classes modulo \(p^2\)
are disjoint. At a shared inert prime dividing \(h\), use one
test for the upper bound. Its multiplicative collision cost
is at most
\[
 (1-\rho_p)/(1-2\rho_p)\le(p-1)/(p-2).
\]
The nonbank product before collisions has order
\((\log w)^{-1}\), \((\log y\log w)^{-1/2}\), or
\((\log y)^{-1}\) according to the number of model slots.
Indeed the first-order logarithms add the individual half-density
Mertens sums, and the quadratic corrections over the primes converge.
Dropping the fixed set \(B\) costs a constant.
Together with the model bound these give \(L^{-1}\) in all cases.
The prime-square Selberg upper sieve with level \(X^{1/100}\)
and \(w=X^{1/1600}\) gives (C4) by the same denominator argument
as [CK §3 and §7.2](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#72-the-sieve-scale-and-the-model-tails).
Each forbidden fraction is \(O(1/p)\), so the denominator
is a fixed proportion of the product by the reciprocal-mass
Markov argument. The CRT error \(X^{4/100+o(1)}\) per retained
record, summed over \(E^2=X^{o(1)}\) records, is \(o(X^{1/2})\).
All estimates hold with \(|I|\) for the main length of any
subinterval \(I\) of the dyad and uniformly in the shift.

The argument of
[CK §7.1](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#71-uniformity-in-the-graph-and-frequency-estimates)
now applies with modulus \(m\) in place of \(4\).
In G take its fixed shift exponent \(C_2=A\). The real-frequency
ideal bound uses the identity-class frame for \(m\), with no
shift dependence, and the physical reconstruction uses \(p\nmid h\)
at bank primes. The bilinear estimate approximates
\(h\theta\bmod1\). An approximant denominator \(r_0\le L^{B_0}\)
gives at most \(O(L^{A+2B_0})\) lifted arcs modulo one with
denominators \(q\le L^{A+B_0}\). If the two free-product scales
are \(U_1,U_2\), their radii are at most \(2L^{B_0}/(U_1U_2)\).
The additive-to-Dirichlet energy argument therefore has a fixed
window constant, low-frequency periodic costs at worst a fixed
power of \(L\), and high-frequency moduli
\(\operatorname{lcm}(m,q)\). Its upper height is
\(T_0=XL^{B_0+B_1}\), with \(B_1\) fixed after the prescribed
saving. The cofactor length \(XU_1U_2/P\) still exceeds \(T_0\)
by every logarithmic power, since \(P\le\exp(O(L^{1/4}))\)
is a small-bank prime and \(U_1,U_2\ge\exp(L^{1/3})\).
The fixed periodic costs, including the bad-place multiplier
in (C3), are absorbed before choosing the model depth.
The logarithmic reconstruction exponent is \(\delta_m\) of the
shared comparison theorem. These checks yield
\[
 \sum_{X<n\le2X}(f_1(n)f_2(n+h)-
              \mathcal D_1(n)\mathcal D_2(n+h))
                   \ll (X/L)J_{12}(h)L^{-\delta_m}.      \tag{3}
\]

## Local model product and density normalization

For \(n\asymp X\) with \(n_S\le E\), (2) and the rough density give
\[
 \mathcal D_i(n)=\lambda_{i,X}P_{i,y}(n)(1+O_K(L^{-1/2})),
 \qquad \lambda_{i,X}=
 \frac{2K_{0,i}}{\sqrt L}
 \prod_{\substack{p\le y,\ p\notin B\\\chi_i(p)=-1}}(1+1/p).
                                                               \tag{4}
\]
Here \(\log(n/n_S)=L+O(\sqrt L)\), and the later Hankel terms
are relatively \(O_K(L^{-3/5})\). At each prime of \(B\) and
each good split prime \(F_{i,p}(1)^{-1}/(1-1/p)=1\).
At a good inert prime it is \(1+1/p\), the reciprocal of
the singleton mass \(p/(p+1)\). This gives
\[
 \lambda_{i,X}\prod_{p\le y}s_{i,p}
   =\frac{\kappa_i}{\sqrt L},\qquad
 \kappa_i=2K_{0,i}\prod_{p\in B}s_{i,p}>0.                 \tag{5}
\]
The positivity follows because a nonzero local value generates
a positive-measure square-unit coset in \(S_{i,p}\).

For the arithmetic count of \(P_{1,y}(n)P_{2,y}(n+h)\),
truncate at every \(p\in B\) by replacing its value set by its
image modulo \(p^\alpha\), where \(p^\alpha\asymp_p E\).
This changes membership only when \(p^{\alpha-\eta_p+1}\) divides
the argument, with \(\eta_p=1\) for odd \(p\) and \(3\) for \(p=2\).
Indeed otherwise two lifts have the same valuation and their unit
ratio is \(1\bmod p^{\eta_p}\), hence a square. The change costs
\(O_B(X/E+1)\) integers and Haar mass \(O_B(E^{-1})\),
uniformly under translation. The retained finite-place tests
are ordinary congruence cells of modulus \(E^{O_B(1)}\).

At the good inert primes up to \(y\), split the corresponding
parts of the endpoints into exact squares \(a^2,c^2\), retaining
\(a,c\le E\). At either endpoint the discarded count is
\(\ll X/E+\sqrt X\) by summing \(X/a^2+1\) for
\(E<a\le\sqrt{3X}\). The Haar mass is \(O(E^{-1})\).
Inside compatible divisibility and bad-place cells the
quotients by \(a^2,c^2\) are integral linear forms in the
progression parameter. At a good prime each active inert test
excludes at most one root, or makes the cell empty if the quotient
vanishes identically. Thus at most two roots are excluded.
The sieve dimension is at most one, uniformly: the sum of
the two half-density Mertens bounds controls its product ratios,
even when the two inert sets differ. Apply the fundamental
lemma as in
[(QP.19) and its model calculation](QUADRATIC_CHARACTER_INDICATOR_PAIRS.md#5-the-full-model-product)
at level \(X^{1/100}\). Its relative error is
\(\exp(-cL^{3/5})\) and the total CRT error is \(X^{1/50+o(1)}\):
there are \(E^{O_B(1)}\) retained cells and at most
\(2^{\omega(q)}\) CRT roots for each squarefree sieve divisor \(q\).
The sum of the compatible main masses is at most one because the
cells and their valuation tests are disjoint. Completing the tails
therefore gives
\[
 \sum_{X<n\le2X} P_{1,y}(n)P_{2,y}(n+h)
 =X\prod_{p\le y}\mu_p(S_{1,p}\cap(S_{2,p}-h))
    +O_{A_0,R_1,R_2,B,A}(XL^{-A_0})
                                                               \tag{6}
\]
for every fixed \(A_0\).
The one-slot proof of (6) uses only one prefix and one root.
By (C3), summing over \(r\le E\), using
\(\sum_{r\;S\text{-smooth}}1/r=V^{-1}\), and smoothing the cutoff
on relative width \(L^{-A_0-2}\), the dyadic one-point difference
\(\sum(f_i-\mathcal D_i)\) is \(O(XL^{-A_0})\).
The discarded records are covered by the same tilted bound.
Equations (4)–(6) identify \(\kappa_i=b_i\) by Bernays, and give
\[
                     N_{R_i}(X)=\frac{b_i X}{\sqrt L}
                                      (1+O(L^{-1/2})).   \tag{7}
\]
For (7) the dyadic main terms sum to \(X/\sqrt L+O(XL^{-3/2})\),
and \(O(\sqrt X)\) covers the bottom of the sum.

For \(p\notin B\) inert for both endpoints and \(p\nmid h\)
the normalized factor in (6) is \(1-p^{-2}\).
At \(p\notin B\) inert for just one endpoint it is \(1\).
At a shared inert prime dividing \(h\) it is at most
\(1+1/p\), since the intersection has mass at most \(p/(p+1)\).
Thus both the finite normalized product and \(S_{12}(h)\)
are \(O_B(J_{12}(h))\). The omitted tail at \(p>y\), where
no \(p\mid h\), is \(1+O(y^{-1})\). Using (4)–(6) and
discarding the large full \(S\)-records with the tilted bound gives
the main term of (1) for the model, with error
\(O(XJ_{12}(h)L^{-3/2})\). Adding (3) proves (1) on the dyad.
Dyads above \(\sqrt X\) can all use shift exponent \(A+1\).
The remainder below \(\sqrt X\) is \(O(\sqrt X)\). Summing the
remaining dyads replaces their logarithms by \(\log X\) at cost
\(O(XJ_{12}(h)L^{-2})\). This proves the cumulative estimate.

## Existing correlations and precise scope

| Existing result | What it supplies for Heimrath's hypotheses |
|---|---|
| [CK fixed and logarithmic shifts](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#7-logarithmically-growing-shifts-and-the-second-moment) | For \(d=-4\), \(T_h=K^2S_{\{0,h\}}\) and the uniform dyadic and cumulative error is \(O_A(XT_hL^{-1-1/16384})\) under ZF and G. Since \(T_h\ll\log\log(3+|h|)\), and the one-point density has a logarithmic remainder, this is the additive normalization in \(U(2)\). Translating \((h_1,h_2)\) to \((0,h_2-h_1)\) costs \(O(|h_1|)\) in the count. |
| [Smilansky's fixed-shift applications](QUADRATIC_CHARACTER_INDICATOR_PAIRS.md#7-smilanskys-five-ordinary-quadratic-form-indicators) | Ordinary values of \(x^2+dy^2\) for \(d=1,2,3,4,7\), hence discriminants \(-4,-8,-12,-16,-28\), with explicit finite-place constants under ZF and G. The existing theorem is fixed-shift. Its multiplicative-mask theorem does not automatically identify the genus of every discriminant. |
| [CK Poisson variance](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#73-the-mean-second-factorial-moment-and-variance) | Mean \(\tau\), second factorial moment \(\tau^2\), variance \(\tau\), using \(H=\lfloor\tau\sqrt L/K\rfloor\), both dyadic and cumulative. Smilansky's Theorem 1 averages the local series, while the actual pair estimate uses ZF and G. |
| [CK centered triples](AVERAGED_GAUSSIAN_NORM_TRIPLES.md) | The actual averaged centered remainder remains the extra arithmetic input. Graph bounds for two endpoints have no assertion covering a third actual factor. |
| [CK fixed patterns](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#8-fixed-consecutive-gaps-and-patterns-with-two-ones) | Two prescribed ones and a fixed set of zeros, with constant \(T_h\) under ZF and G. A Selberg triple upper bound makes every excluded position lower order at a fixed shift. It gives no triple asymptotic. |

For the Gaussian field, Smilansky's \(W_2(h)\) is the dyadic
Haar density, equal to one fourth of \(W_2(h)\) in (CK.1).
Smilansky's \(T_h=2W_2(h)\) times the inert-prime collision
product is exactly (CK.1). Consequently the normalized Heimrath
series is \(T_h/K^2\), and Smilansky's weighted mean has leading
coefficient \(K^2\) in CK's raw count normalization. See
[Smilansky, (1.2) and Theorem 1](https://arxiv.org/pdf/1208.2419v2)
and [Freiberg–Kurlberg–Rosenzweig, §2.1 and (2.1)–(2.2)](https://arxiv.org/pdf/1701.01157v1).

ZF here is the fixed all-conductor, all-height Dirichlet zero-free
half-plane from the 30 September 2026 preprint, Part I, Theorem 3.1,
restricted to \(\Re s>11/12\). It enters the high Mellin-frequency
smooth-prime bound, where \(P=\exp(O(L^{1/4}))\) and
\(T_0=XL^{O(1)}\). The classical zero-free region does not supply
the needed saving by direct contour substitution at these scales.
The precise remaining classical estimate is
[(C.2)](SPARSE_ARITHMETIC_MODEL_COMPARISON.md#53-open-high-frequency-obligation).
It is the route tracked by
`GAP-SPARSE-FIXED-SHIFT-CLASSICAL-HIGH-ENERGY`.
For the logarithmic-shift pair proof, a sufficient ZF replacement
is (C.2) on the actual Gaussian residue pieces and retained Mellin
parameters with the enlarged \(q\le L^{A+B_0}\) budgets above.
This would fill the high-frequency step of that proof while retaining
G. An averaged second factorial moment could instead use weaker
signed control and does not entail this frequency estimate.
The imported G is Definitions 3.1–3.3, Lemmas 3.4 and 3.6,
Theorem 3.5 and Corollary 3.11 in the 24 September 2026
weighted-dilation preprint. The root moment requires a verified
small signed ideal norm, bounded big-label dependence independent
of the eventual \(J\), the graph's scale bounds and a mark-free
first endpoint in Corollary 3.11. Its proof is independent of ZF.
The ideal construction, Siegel–Walfisz in fixed progressions,
Walsh's elementary comparison inequalities and positive interval
reconstruction enter through the shared comparison theorem. The
prime-square sieve and finite model evaluation above do not use
either recent import. See
[the existing source validation](PRIMITIVE_NORM_BINARY_IMPORTED_INPUTS.md)
for the exact editions, proof dependencies and assurance recorded
there. The quantitative pair theorem is a written implication
using those imports. It does not remove either dependency.

## Fixed patterns and limits of transfer

For any one of these genera, the pair theorem and the unconditional
fixed-triple upper sieve give the following fixed-pattern consequence.
Let \(u<v\) and a finite set \(Z\) of additional positions be fixed,
and assume \(S_{\{u,v\}}>0\). The number of \(1\le n\le X\) with
\(f(n+u)=f(n+v)=1\) and \(f(n+z)=0\) for every \(z\in Z\)
is asymptotic to \(b(d)^2S_{\{u,v\}}X/\log X\) under ZF and G.
Subtract the union of the triple events. Their fixed
determinants cost only constants in the prime-square upper sieve,
and each count is \(O(X/L^{3/2})\) by imposing the three
inert-prime restrictions outside their collisions. If \(S_{\{u,v\}}=0\),
no such pair occurs because every nonempty pair intersection of
local value sets has positive Haar measure. A nonzero represented
value has an open square-unit orbit, and if one of the two arguments
vanishes a sufficiently small nonzero represented perturbation
preserves the other endpoint's open condition.
This also gives frequencies of each locally admissible fixed
consecutive gap in the ordered genus values. Both fixed-pattern
conclusions transfer to individual classes by the
[class discrepancy estimate](HEIMRATH_CLASS_CORRELATIONS.md#consequences-for-correlations-moments-and-patterns).

### A small-window bound for nearest-neighbour gaps

Let \(s_1<s_2<\cdots\) be the values of one genus or one class
of discriminant \(d\), normalized by its counting constant \(b(d)\).
Under ZF and G, for every fixed \(\tau>0\) put
\(H=\lfloor\tau\sqrt{\log X}/b(d)\rfloor\) and
\[
 F_X(\tau)=\frac{\#\{j:s_j\le X,\ s_{j+1}-s_j\le H\}}
                 {\#\{j:s_j\le X\}} .
\]
There is a constant \(C_d\), independent of \(\tau\), such that
\[
 \tau-C_d\tau^2\le\liminf_{X\to\infty}F_X(\tau)
       \le\limsup_{X\to\infty}F_X(\tau)\le \tau.          \tag{8}
\]
In particular this determines the term linear in \(\tau\) as
\(\tau\downarrow0\).

For the genus write \(S(h)=S_{\{0,h\}}\). Theorem 7.3 at
order two gives \(\sum_{1\le h<H}(H-h)S(h)\sim H^2/2\).
Since \(S(h)\ge0\), difference quotients between
\(\lfloor(1-\varepsilon)H\rfloor,H,\lceil(1+\varepsilon)H\rceil\)
squeeze \(\sum_{h\le H}S(h)/H\) between limits
\(1-\varepsilon/2\) and \(1+\varepsilon/2\).
Taking \(\varepsilon\downarrow0\) gives
\(\sum_{h\le H}S(h)\sim H\). Summing (1) over that range
therefore counts \((\tau+o(1))N_R(X)\) forward pairs with
first endpoint at most \(X\) and distance at most \(H\).

For a fixed first endpoint with \(r\) later values in the
window, \(0\le r-1_{r\ge1}\le\binom r2\).
The right side counts triples with the same first endpoint and
shifts \(0<u<v\le H\). The prime-square upper sieve bounds each
such count by
\[
 \ll_d XL^{-3/2}
   \prod_{\substack{p\mid uv(v-u)\\p>6}}(1-3/p)^{-1}
   +O_d(X^{1/2}).
\]
To see uniformity, impose the three forbidden-valuation-one
conditions at good inert primes up to \(X^{1/1600}\) away
from the shift determinant. At such primes the forbidden
classes are disjoint and have total mass \(3(p-1)/p^2\).
The omitted determinant primes cost at most the displayed
product, and the CRT remainder at level \(X^{1/100}\)
is \(o(X^{1/2})\).
For \(a(n)=\prod_{p\mid n,\ p>6}(1-3/p)^{-1}\),
one has \(\sum_{n\le H}a(n)^3\ll H\) by squarefree
divisor expansion, whose coefficients at primes are \(O(1/p)\)
and hence summable after division by the divisor.
Hölder bounds the sum of \(a(u)a(v)a(v-u)\) on these
shift pairs by \(O(H^2)\). The triple contribution divided
by \(N_R(X)\) is consequently \(O_d(\tau^2)+o(1)\),
proving (8) for the genus.

For a class in the genus, deleting one genus value alters at
most three consecutive edges. Only deletions up to \(X+H\)
can affect an edge counted in \(F_X(\tau)\). Bernays bounds
their number by \(O_d(XL^{-1/2-\theta})=o(N_R(X))\).
The two denominators are asymptotic, and the normalization is
the same \(b(d)\). This proves (8) for the class.

### Positive occupancy at each fixed order for sums of two squares

Let \(K=b(-4)\), fix \(\tau>0\), and take
\(H=\lfloor\tau\sqrt{\log X}/K\rfloor\). For each fixed \(M\ge1\)
there is \(c_{M,\tau}>0\) such that a proportion at least
\(c_{M,\tau}\) of integer starts \(t\in(X,2X]\) have at least
\(M\) sums of two squares in \((t,t+H]\), for all large \(X\).
In particular the \(\liminf\) of each fixed factorial moment is
strictly positive at this scale. This deduction uses no ZF or G.

Use the proof of Theorem 1 in §2.4 of the published
[Kimmel–Kuperberg article](https://doi.org/10.1017/S1474748025000131)
with their \(q=1\), \(M\ge2\), \(M_1=M\) and fixed
sufficiently small \(0<\eta<\tau/(4K)\).
In that proof \(M\) is the number of bins, and write \(K_0\)
for their number of candidate linear forms to avoid confusion
with the Landau–Ramanujan constant. Their equation (27) gives
\(S\gg_{M,\eta} X(\log X)^{K_0-1/2}/(\log D_0)^{K_0}\).
Each positive summand in (23) is at most a fixed constant
times \((\log R/\log D_0)^{K_0}\) by (24), and \(\log R\)
is a fixed positive multiple of \(\log X\).
For a fixed positive starting integer the candidates can be
recovered as the offsets in the window allowed by (8)–(9)
for which \(n+b\) has no inert prime \(p<X^\xi\) dividing it.
Condition (ii) in their proof gives this property for every
candidate. An eligible offset outside the candidate set has
some such prime dividing it to the first power, either by
condition (iii) or by its nonsquare gcd with \(W^2\).
Thus ordering the candidate set costs at most \(K_0!\).
The residue class of the integer in (23) is fixed. There are
therefore \(\gg_{M,\eta} X/\sqrt{\log X}\)
distinct positive starting integers \(n\in(X,2X]\).
Condition (i) after (23) gives at least \(M\) sums of two
squares in \((n,n+\eta\sqrt{\log X}+O(1)]\).
Condition (ii), with their fixed \(b_1=3\) and \(a_1=1\)
from (8)–(9), says \(n+4\) is divisible by no prime
\(p\equiv3\bmod4\) with \(p<X^\xi\), for the fixed \(\xi>0\)
in their proof.

Discard the \(O(H)\) starting integers within \(H\) of the
lower boundary \(X\). Count pairs of these remaining \(n\)
and starts \(n-\lfloor H/2\rfloor\le t\le n\).
There are \(\gg_{M,\tau} X\) such pairs, and the window at
every such \(t\) contains the whole cluster and its candidate
\(n+4\). For each \(t\) the number of pairs it can contribute
is bounded by \(V_t\), the number in \((t,t+H]\) free of
the above small inert primes.

The positive upper sieve gives
\(\sum_{X<t\le2X}V_t^2\ll_\tau X\). In detail, at a single slot
exclude the zero class modulo each inert prime up to
\(X^{\min(\xi/2,1/1600)}\). At two slots the two exclusions
are disjoint unless the prime divides their difference \(h\).
The weights of the uniform positive moment bound give a
pair upper bound \(O(XL^{-1}q(h)+X^{1/2})\), where
\(q(h)=\prod_{p\mid h,\ p\equiv3\bmod4}(1-2/p)^{-1}\)
and \(L=\log X\). The same squarefree-divisor expansion used
for (8) gives \(\sum_{h\le H}q(h)\ll H\).
The single-slot count is \(O(X/\sqrt L)\), so the diagonal
and distinct-slot contributions to \(\sum_t V_t^2\) are
\(O(XH/\sqrt L)\) and \(O(XH^2/L+X^{1/2}H^2)\).
Cauchy–Schwarz bounds the \(\gg X\) pairs by
\((\#\{t:Y_X(t)\ge M\})^{1/2}(\sum_tV_t^2)^{1/2}\).
This proves the claim for \(M\ge2\) and implies it for \(M=1\).
Taking a dyad contained in \([1,X]\) gives the cumulative
sampling version. The argument supplies a positive lower bound
with no evaluation of the Poisson factorial constants.

### Initial finite patterns and other norm problems

[Erdős #675](ERDOS_675_TRANSLATION_PATTERNS.md) asks for a positive
return of every initial binary block in the **fixed** Gaussian
norm set. The all-ones correlation at its prescribed positive
positions would suffice with natural-order lower bound:
each prescribed zero costs only the corresponding one-higher
Selberg upper bound. The positive positions are locally admissible
by the local argument in that note, so the issue is the global
count. Finite moments of a growing random interval do not imply
a natural-order lower bound at those particular offsets. For
example the initial block through \(4\) already has the three
positive offsets \(1,2,4\). The existing Pell examples and
Hooley's admissible triple existence, as discussed in
[Freiberg–Kurlberg–Rosenzweig, §2.1](https://arxiv.org/pdf/1701.01157v1),
do not give a lower bound large enough for that subtraction in
arbitrary initial blocks.

The nearest integral-form linear-correlation theorem of
[Matthiesen, Theorem 1.1](https://arxiv.org/pdf/1106.4690)
counts coordinate representations and requires affine forms with
pairwise independent linear parts. The forms \(n+h_i\) are
parallel, and an asymptotic with representation multiplicity
would additionally need a separate passage to indicators.
[Fuchs–Hsu–Rickards–Schindler–Stange, Theorem 1.1](https://arxiv.org/pdf/2504.20289)
counts primes represented by a shifted form under specified
congruence and primitivity hypotheses.
[Iyer, Corollary 1.3 and Theorems 1.6–1.7](https://arxiv.org/pdf/2505.23428)
uses a representation-weighted asymptotic to give ordinary-value
lower bounds on longer intervals and bounds on the gaps between
outputs of the mixed hexagonal and Gaussian shift problem.
These results leave the \(X/\log X\) indicator coefficient
and its logarithmic-shift uniformity as separate questions.
Likewise the inherited primitive
norm self-sum, class-error and splitting-semigroup estimates for
reflected positive lines involve a different interval and frequency
scale. The shared model machinery applies when both endpoints have
one common invariant prime class, can center all rough branches,
and admit the matching sparse sieve envelope. General Frobenian
prime sets with no common allowed class and models requiring
nonabelian twists are outside the proved extension. Neither
the CRT averaging of the local model nor the upper sieve supplies
the missing signed analytic estimate for three actual endpoints.

The closest general short-interval and multiplicative-function
theorems operate at different scales:

- [Matomäki–Radziwiłł, Theorem 1.4](https://arxiv.org/pdf/2007.04290)
  treats values of norm forms of arbitrary number fields. In the
  Gaussian case its almost-all count asymptotic applies when the
  length is \(h_0\) times the mean spacing with \(h_0\to\infty\).
  Its exceptional-set estimate at bounded \(h_0\) does not give a
  limiting variance or point-process law.
- [Baluyot–Gonek, Proposition 1.1 and Theorems 1.2, 1.5–1.6](https://doi.org/10.1112/mtk.70047)
  work under RH for \(\zeta\) and \(L(s,\chi_{-4})\).
  Their weighted variance integrates the centered error on
  multiplicative windows \((y,y+y/T]\) against \(dy/y^2\) over
  all \(y>0\). Its order is \(\sqrt{\log T}/T\), with a leading
  constant conditional on a separate fractional-moment conjecture.
  Their almost-all count theorem uses lengths
  \(\Phi(x)/(\log x)^{3/2}\to\infty\). The weighted variance
  averages over many scales and does not localize to the
  fixed-mean additive window.
- [Ordinary two-point correlations of multiplicative functions, Theorems 1.1–1.2](https://raw.githubusercontent.com/openai/math/main/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf)
  gives a quantitative result for Liouville and an \(o(X)\) result
  for fixed shifts of bounded multiplicative functions when one is
  uniformly nonpretentious. The vanishing at inert primes makes the
  usual quadratic Euler indicator uniformly nonpretentious in that
  statement, but \(o(X)\) supplies neither the sparse pair main term
  \(X/\log X\) nor an error below that scale. The positive sieve above
  already gives the sharper order-of-magnitude upper bound.
