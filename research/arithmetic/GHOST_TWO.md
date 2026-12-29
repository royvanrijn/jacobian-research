# The ghost polygon on the even 2-adic weight disc

**Theorem G2 (Tame level one).**
Let \(\kappa:\mathbb Z_2^\times\to\mathbb C_2^\times\) be any continuous
character with \(\kappa(-1)=1\). With \(w=\kappa(5)-1\), let
\(P_\kappa(X)\) be the Fredholm determinant of \(1-XU_2\) on
overconvergent **cusp** forms of weight \(\kappa\) and tame level one.
Let \(G(w,X)=\sum_{n\ge0}g_n(w)X^n\) be the ghost series of
[Bergdall–Pollack, Definition 2.1](https://arxiv.org/pdf/1611.03804).
Then
\[
                     \operatorname{NP}(P_\kappa)
                     =\operatorname{NP}(G(w,-)).
\]
This gives the \(p=2,N=1\) case of their Conjecture 2.5, with all
finite slopes and multiplicities. Equality of series or of individual
coefficient valuations inside a segment is not asserted.

This is an internal written proof. Its main input is the rational
factorization and the Gauss valuation theorem in
[BC1, (2)–(17)](BUZZARD_CALEGARI.md), **before** the passage to
classical forms. The classical polygon alone gives no control in
the residue directions missing from \(\mathbb Z_2\).
[Liu–Truong–Xiao–Zhao, Theorem 1.3](https://arxiv.org/pdf/2302.07697)
assumes \(p\ge11\), absolute irreducibility and a reducible very
generic local representation. We use no such theorem at two.

Write \(v=v_2\), with \(v(2)=1\) and \(v(0)=+\infty\).
The key is to stop the disc calculation at the **maximum** depth of
approximation by ordinary integers. At this depth every linear
denominator in the block calculation has exactly its Gauss valuation.
Numerators can only improve, and determinants are products of known
linear factors. This works even at a merger. Two shallow ranges need
separate estimates, including a change of scale on finite squares.

## The two regions of weight space

For \(0<v(w)<3\), [Buzzard–Kilford, Theorem B and its proof in §8](https://www.ma.imperial.ac.uk/~buzzard/maths/research/papers/annuli.pdf)
give the simple slopes \(0,v(w),2v(w),\ldots\) on all forms.
The constant-term quotient has dimension one with \(U_2=1\), so
the cuspidal list starts at \(v(w)\). This is precisely
[Bergdall–Pollack, unabridged version, Theorem 3.2(b)](https://arxiv.org/pdf/1607.04658).
Indeed all roots of \(g_n\) have valuation at least three, and
\(\deg g_n=n(n+1)/2\) as also computed below. This argument excludes
the circle \(v(w)=3\).

For the rest of the proof \(v(w)\ge3\), including \(w=0\). Put
\[
 Y=\frac{\log(1+w)}{2\log 5},\qquad k=2Y,\qquad
 Y=2Z+e,\quad e\in\{0,1\}.
\]
Thus \(v(Y)\ge0\), \(\kappa=\langle\cdot\rangle^k\), where
\(\langle x\rangle\in1+4\mathbb Z_2\) is \(x\) up to sign. Indeed
5 generates this group topologically and \(v(\log 5)=2\). The log
and exponential are inverse isometries at depth greater than one,
as follows by comparing their first terms with all higher terms.
Writing \(w_{2a}=5^{2a}-1\), we have
\[
                    v(w-w_{2a})=3+v(Y-a) .                    \tag{18}
\]
Both charts have \(v(Z)\ge-1\). We first identify the operator in
either chart and then choose the chart for estimating its factors.

## The cuspidal Fredholm determinant

**Lemma G2.1 (Operator).**
In either chart define, for \(i,j\ge1\),
\[
 C_{ij}=\frac{4^{i+j}}2[z^{2i-j}]
      P_e(z)(1+z)^{i+j-Z-1},\qquad
 P_0(z)=2+z,\quad P_1(z)=2(1+2z).
\]
Here a negative coefficient index gives zero. For \(C_H\) its leading
square of order \(H\),
\[
 P_\kappa(X)=\lim_{H\to\infty}\det(1-XC_H),\qquad
 v([X^n]P_\kappa)\ge n(n+1).                                 \tag{19}
\]
The coefficient limits are uniform for \(v(Y)\ge0\).

**Proof.**
We specify the overconvergent space since the scale \(64F\) of BC1
need not give a Banach basis at the required weight. Write
\[
 F=\Delta(q^2)/\Delta(q),\quad G_0=64F,\quad
 B=E_4/(1+4G_0),\quad A=E_6/(B(1-8G_0)).
\]
From BC1, \(B^3=h=\Delta(q)^2/\Delta(q^2)\),
\(A^2=B(1+G_0)\), and, for \(z(1+z)=16F\) with \(z(0)=0\),
\(B(q^2)/B(q)=1+z\). Powers of series with constant term one
are initially formal binomial series in \(q\).

We use [Buzzard–Calegari, *The 2-adic Eigencurve is Proper*, §2,
Remark 2.1 and §3, Corollary 3.4, Proposition 3.5 and Corollary 3.6](https://arxiv.org/pdf/math/0503362).
For \(\kappa=\langle\cdot\rangle^{-12S}\), \(|S|<8\), they use
\(h^{-S}M_0[r]\), with \(M_0[r]=\mathbb C_2\langle x\rangle\),
\(x=2^{12r}F\), for rational \(0<r<1/2+\min(v(S),0)/6\).
The operator on expansions takes \(a_n\) to \(a_{2n}\), is compact
and has radius-independent determinant. Here \(S=-k/12\) has
\(v(S)\ge-1\), so we may take \(0<r\le1/6\). Their comparison with
Coleman is for sufficiently small \(r\), which suffices.

Here are details of the comparison and of the other chart.
[Coleman, *P-adic Banach spaces and families of modular forms*,
§§B1–B4, especially pp. 450–452 and 458–459](https://wstein.org/people/coleman/papers/p-adic_banach_spaces.pdf)
uses the weight-one form \(E=1+4q+4q^2+4q^4+\cdots\) at level four
and the twist \(E^k\) for \(|k|<2\), of type zero here.
On a sufficiently small strict neighborhood of the ordinary component
at infinity the function coordinate is the quotient by \(E^k\).
The twisted operator on a function \(g\) is
\(U_2(g(E(q)/E(q^2))^k)\), exactly \(E^{-k}U_2(E^kg)\) on expansions
since \(U_2(V(a)b)=aU_2(b)\) for \(V(a)(q)=a(q^2)\). In
tame level one the canonical order-four subgroup has a generator
unique up to sign, so this is the weight-zero disc above. There is
just one cusp on this component (also the cusp count at the start of
Coleman's proof of Theorem B4.1).

In fact \(E^4 B=B(q^2)^2\). Both sides are holomorphic of weight
eight on \(\Gamma_0(4)\), as the character of \(E\) has order two.
Using \(B=1-16q+112q^2-448q^3+1136q^4+\cdots\) from \(B^3=h\),
both expansions are \(1-32q^2+480q^4+O(q^5)\). The valence bound
is \(8[\mathrm{SL}_2(\mathbb Z):\Gamma_0(4)]/12=4\).
Thus \(E^4=B(1+z)^2\) and \(1+G_0=(1+2z)^2\), giving
\[
 \frac{B^Z A^e}{E^k}=(1+z)^{-Y}(1+2z)^e,\qquad
 \frac{B^Z A^e}{h^{-S}}=(1+2z)^e.                            \tag{20}
\]
All roots here have constant term one. On the chosen disc
\(16F=2^{4-12r}x\), so the inverse series to \(z+z^2\), which has
integral coefficients, gives \(z\) of Gauss valuation at least two.
Since \(v(\binom{\pm Y}{m})\ge-v(m!)\), both (20) and their inverses
are analytic units of norm one. This explicitly implements the
small-radius comparison, without dividing by a variable Eisenstein
value. Consequently \(B^ZA^e x^j\), \(j\ge1\), is a Banach basis for
the cuspidal calculation. Omitting \(j=0\) removes the constant-term
quotient, whose factor on the full space is \(1-X\).

In the formal \(G_0\) coordinate the coefficient formula of
[BC1, (2)](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary)
continues to every \(Z\). Indeed for fixed \(i,j\), forming
\((B^ZA^e)^{-1}U_2(B^ZA^eG_0^j)\) through \(G_0^i\) uses only
finitely many coefficients through \(q^{2i}\), polynomial in \(Z\).
The formula holds for all large integers \(Z\), hence identically.
This interpolation uses **entries**, with no interpolation of polygons.
The actual matrix in the \(x\) basis is
\[
                         2^{(6-12r)(i-j)} C_{ij}.
\]
Each finite principal determinant is unchanged. For \(d=2i-j\ge0\)
we have \(v(C_{ij})\ge -2i+4j\). For \(d>0\) use the binomials of
orders \(d,d-1\), with every numerator factor of valuation at least
\(-1\) and \(v(d!)\le d-1\). For \(d=0\) use \(P_e(0)=2\).
The rescaled entry therefore has valuation at least
\((4-12r)i+(12r-2)j\ge12ri\), using \(j\le2i\).
Thus finite row projections converge in operator norm. The Fredholm
expansion is the convergent sum of principal minors, obtained from
these projections. For a principal index set \(J\), the unscaled
bound gives valuation at least \(2\sum_{j\in J}j\) in each
permutation term. This proves (19), including uniform convergence
and continuity in \(Y\). \(\square\)

## Matching the ghost ratios

Assume first \(Y\notin\mathbb Z_2\). Take \(e\) such that
\(v(Y-e)>0\) if possible, otherwise take \(e=0\).
Then \(v(Y-b)=0\) for every integer \(b\) of parity opposite to
\(e\). In particular all odd offsets of \(2Z\) are units, even if
\(v(Z)=-1\). Since \(Z\notin\mathbb Q_2\), no nonconstant
linear factor over \(\mathbb Q\) vanishes there.

Use \(C=LDR\) of [BC1, (4)–(5)](BUZZARD_CALEGARI.md#triangular-factors-as-rational-functions).
The successive ghost ratios in
[Bergdall–Pollack, Proposition 3.1(b)](https://arxiv.org/pdf/1607.04658)
give
\[
 v(g_i(w)/g_{i-1}(w))=3i+
     \sum_{a\in A_i}v(Y-a)-\sum_{b\in T_i}v(Y-b),
 \quad A_i=[4i+2,6i-1]\cup\{6i+1\},\quad T_i=[3i+1,4i-1],     \tag{21}
\]
where intervals list integers and may be empty. Indeed the weights
are twice these offsets. For completeness, at weight \(4t+2f\ge4\),
\(f=0,1\), the level-one dimension is \(d_t=\lfloor(t-f)/3\rfloor\)
and the level-two dimension is \(t-1\). For the latter, BC1 supplies
\(t-1\) independent forms, and vanishing at the other cusp bounds
the order at infinity by \(\lfloor(4t+2f)/4\rfloor-1=t-1\) by
valence. The two old copies are independent. In fact a level-one
form with only even powers of \(q\) is invariant under translation
by \(1/2\), hence under its conjugate by inversion. Together with
translation by 2 and inversion these generate
\(\operatorname{diag}(2,1/2)\), by multiplying the upper, lower,
upper unipotents with entries \(2,-1/2,2\) and then inversion.
Invariance is impossible for a nonzero cusp expansion by its first
power of \(q\). Thus the new dimension is \(t-1-2d_t\).

The ghost exponent in degree \(i\) is
\(\max(0,\min(i-d_t,t-1-d_t-i))\). Weight two contributes nothing.
The increment is \(+1\) for \(2i+1\le t\le3i+f-1\), and \(-1\)
for \(t<2i,\ 2t+f>3i\), zero otherwise. Taking \(2t+f\) gives
exactly \(A_i,T_i\), of sizes \(2i-1,i-1\). This proves (21) by
(18) and the degree formula used above.

The \(a\in A_i\) of parity \(e\) are \(2h+e\) for
\(2i+1\le h\le3i+e-1\). Their contributions are \(1+v(Z-h)\).
With \(u=i-1+e\), BC1 (4) reads
\[
 D_i=2^{5i+e-1}\frac{i!}{(2i)!}
 \prod_{\ell=0}^{i-1}(2i+1+2\ell-2Z)
 \frac{(2i+1-Z)_u}{(3i+1-e-2Z)_u},
\]
where \((x)_u\) is a rising factorial. The prefactor has valuation
\(4i+e-1=3i+u\), and the step-two product is a unit. The denominator
gives \(b=3i+1,\ldots,4i-1+e\) in \(b-Y\). The extra \(4i\) when
\(e=1\) is a unit. Hence
\[
             \lambda_i:=v(D_i)=v(g_i(w)/g_{i-1}(w)).          \tag{22}
\]
In particular the partial sums are ghost heights. This calculation
avoids any sign convention for negative weights. In
[Buzzard–Calegari, Conjecture 2](https://arxiv.org/pdf/math/0311364)
the printed factor \(-k-12j\) in the denominator would vanish at
\(k=-12,j=1\). The formula with \(-k+12j\) is the one in
[Bergdall–Pollack, Theorem 3.3](https://arxiv.org/pdf/1607.04658),
so G2 gives that corrected prediction at every nonpositive even weight.

## Specializing the reflected blocks

**Lemma G2.2 (Pointwise bounds).**
Keep \(Y\notin\mathbb Z_2\) and the chart just chosen. Group the
\(\lambda_i\) by the maximal segments of the lower polygon of their
partial sums. These are finite blocks since the heights are at least
\(3n(n+1)/2\) by (18) and the ghost degree. Write \(\mu_I\) for the
mean in a block \(I\). Up to a diagonal conjugation on finite squares,
the following inequalities hold for \(N=L,R^{\mathsf T}\).
\[
 \begin{split}
 B_I&=L_{II}D_I R_{II},\qquad v(B_I)\ge\mu_I,\qquad
             v(\det B_I)=|I|\mu_I,\\
 P^N_{h,I}&=N_{h,I}N_{II}^{-1},\qquad
             v(P^N_{h,I})>0 \quad(h>\max I).
 \end{split}                                                    \tag{23}
\]
Matrix valuations denote minima. Conjugation is needed only in a
range where every block is a singleton.

**Proof.**
Put \(s=\max_{a\in\mathbb Z_2} v(Z-a)\). This is finite and attained
by compactness since \(Z\notin\mathbb Z_2\). Choose an ordinary
integer \(K\) sufficiently close to a maximizer that \(v(Z-K)=s\).
For every integer \(h\),
\[
                     v(Z-h)=\min(s,v(K-h)).                   \tag{24}
\]
In the equal-distance case a larger valuation would contradict
maximality. This includes points whose leading residue lies outside
\(\mathbb F_2\) at an integral depth.

**Depth \(s\ge1\).** Let \(T\) denote the indeterminate of BC1
and apply [the Gauss bounds (11)–(17)](BUZZARD_CALEGARI.md#refining-the-weight-disc)
at center \(K\), depth \(s\), to the full sequence. Every denominator
of an entry in (23) is a product of constants and factors of the form
\(T-h\) or \(2T-b\) with integral offsets. This follows from
(4)–(5) there and the finite unit triangular inverse formula. By (24)
the first factors have exactly their Gauss valuations on evaluation,
as do the second by parity. Every polynomial numerator has valuation
at least its Gauss valuation by the triangle inequality. Moreover
**all** numerator factors of \(D_i\) have exact values in this sense.
Thus the Gauss partition is precisely the pointwise one by (22).
The inequalities in (12) of BC1 specialize in the required direction,
and \(\det B_I=\prod_{i\in I}D_i\) gives equality in (23).

In particular, at a collision we specialize the matrix of the
**union** given by [BC1, The instant of merging](BUZZARD_CALEGARI.md#the-instant-of-merging).
For a left block reflected at \(t\), (17) there bounds the residue by
the average of its \(E_i(t)\) from (7), with strict improvement past
the reflected block. It uses the inverse of the whole specialized
block \(B_I(T)/(T-t)\) at \(t\). No estimate of the separate
residues by that average is required. After joining, the internal pole
cancels from \(P^N\). The denominator test (24) therefore works even
when several earlier blocks meet, with no exception at the joining
depth. Nor does it require that \(Z\) itself be a generic point of
the disc.

**Depth \(0\le s<1\).** Here \(v(Z)\ge0\), and (24) is \(s\) on
one parity of \(h\) and zero on the other. In (22), taking the even
denominator offsets in (4) gives exactly BC1 (11) with these truncated
values. In the difference \(\lambda_{i+1}-\lambda_i\), the constant
is at least three, and the negative list of BC1 (13) is
\(2i,2i+1,2i+1,2i+2\). It costs at most \(2s\). The slopes are
strictly increasing. In (5) there, for a jump of length \(r>0\),
the factor \(2^r/r!\) has positive valuation. The rising denominator
costs at most \(\lceil r/2\rceil s\), while the \(2r\) consecutive
factors of \(H\) contribute at least \(rs\) in \(L\) and at least
\(r\) in \(R^{\mathsf T}\). All remaining numerator factors are
integral and step-two denominators are units. This proves (23).

**Depth \(-1\le s<0\).** Write \(a=-s=-v(Z)\). Each matching
parity in (21) contributes \(1-a\), so
\[
             \lambda_i=3i+(1-a)\lceil(i-1+e)/2\rceil .
\]
Again the slopes are strictly increasing. For \(j=i+r>i\), formula
(5) and the step-two products of
[M16, (27)](MAEDA_DYADIC_EXPONENT.md#a-rectangular-factorization)
give
\[
 v(L_{ji})=r-v(r!)-2ar,\qquad v(R_{ij})\ge 2r+ar .
\]
Indeed in \(L\) the \(2r\) factors of \(H\), the \(r\) factors of
\(M\) and the \(r\) rising denominator factors each have valuation
\(-a\). In \(R\) the consecutive integer product pays at least
\(v((2r)!)=r+v(r!)\), and \(M\) is integral. The step-two factors
are still units by the chart choice, including \(a=1\).
Replace \(C_H\) by \(S_H C_H S_H^{-1}\) with
\(S_H=\operatorname{diag}(\xi^i)\), \(v(\xi)=2a\), possible since
\(a\in\mathbb Q\). This adds \(2ar\) to the lower valuations and
subtracts it from the upper ones. The lower bounds now are
\(r-v(r!)>0\) and \((2-a)r>0\), respectively.
There is no assertion that these finite similarities extend to a
bounded automorphism of an infinite Banach space. \(\square\)

## From finite blocks to every Fredholm slope

For \(Y\notin\mathbb Z_2\), let \(H\) run through block ends.
Triangularity gives the exact factorization on each such square
\[
                   C_H=\mathcal L\,\operatorname{diag}(B_I)\,\mathcal R
\]
using the conjugated square if needed. Indeed write the lower factor as
\(\mathcal L\operatorname{diag}(L_{II})\) and similarly for the
transposed upper factor. The blocks below the diagonal have rows
\(P^N_{h,I}\). Thus the exterior factors are identity on diagonal
blocks and strictly positive in valuation off them by (23). Conjugating by \(\mathcal L\) leaves
\(\operatorname{diag}(B_I)\mathcal R\mathcal L\). Its rows in \(I\)
have valuation at least \(\mu_I\). Divide each by a scalar of valuation
\(\mu_I\), possible over \(\mathbb C_2\). The resulting reduction
modulo the maximal ideal is block diagonal with all blocks invertible
by (23).

Write \(b_n\) for the sum of the first \(n\) block slopes, repeated
with their lengths. Every principal minor of size \(n\le H\) has
valuation at least \(b_n\). At a block end \(n\), the first \(n\)
rows and columns give equality by reduction, and every other index
set has strictly larger row sum because the next block has larger
mean. Hence the coefficient has valuation \(b_n\) there. This holds
for every sufficiently large block end \(H\), so the coefficient limit
(19) has the same lower bounds and vertex equalities. A converging
sequence of fixed finite valuation has that valuation in the limit.
The desired polygon now follows from (22).

Finally take \(Y\in\mathbb Z_2\). This includes positive weights
where pivots can have poles and ghost coefficients can vanish.
Let \(\omega^2+\omega+1=0\) and take \(Y_m=Y+2^m\omega\)
for \(m\ge1\). These lie outside \(\mathbb Z_2\).
For either series \(F_Y(X)=\sum c_n(Y)X^n\) consider the support value
\[
                  \min_{n\ge0}\{v(c_n(Y))-bn\},
                        \qquad b\in\mathbb R.                 \tag{25}
\]
For each fixed \(b\) this uses only finitely many indices, uniformly
in \(Y\), by (19), the ghost degree bound and \(c_0=1\). Equivalently
its negative is the base-two logarithm of the maximum of the
corresponding finitely many \(2^{bn}|c_n(Y)|\). This is continuous
even at zero coefficients. Equality of (25) at \(Y_m\) thus passes
to \(Y\). The supporting lines of all real slopes determine the closed
lower convex hull. This proves G2 everywhere. \(\square\)

## A collision and exact controls

For \(e=0\), put \(Z=29+2^{18}\sqrt2\). The maximum in (24)
is \(37/2\). In positions 10 through 19 the slopes are
\[
 \underbrace{113/2,113/2}_{2},\quad
 \underbrace{57,\ldots,57}_{6},\quad
 \underbrace{115/2,115/2}_{2}.
\]
At \(Z=29+2^{19}\omega\) the depth is exactly 19 and they are all
57, as also at \(29+2^{19}\sqrt2\). The first two left residue
thresholds of [BC1's example](BUZZARD_CALEGARI.md#a-merger-of-previously-joined-blocks)
are 18 and 20. Their average 19 is essential.

Run the [exact checks](check_ghost_two.py) from the repository root
with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_ghost_two.py
~~~

The script uses rational matrices of size \(2H\) by restricting
scalars from the quadratic fields generated by \(\omega\) or
\(\pi=\sqrt2\). The two embeddings give conjugate characteristic
polynomials, with identical valuations since both quadratic algebras
remain fields at 2. Thus each slope is counted twice. The valuation
of \(a+b\omega\) is the minimum of the two rational valuations by
residue independence, and for \(a+b\pi\) the second valuation gets
an additional half. In the first chart the entries use the polynomial
\(u_{ij}\) of Buzzard–Calegari §3 at \(3S=-Z,r=1/6\). In the second
they use coefficient extraction in G2.1, also at \(r=1/6\).
For a check of the change of basis let \(T\) represent multiplication
by \(\sqrt{1+16x}\). The script checks
\(U^{(0)}(Z+1/2)T=T U^{(1)}(Z)\) over \(\mathbb Q[Z]\) through
16 rows and 32 columns. Since row \(i\) uses columns at most \(2i\),
this window is sufficient. Omitting \(T\) fails already in entry
\((1,1)\). The slope comparison uses the original ghost multiplicities,
without the pivot or block formulas.

Here is the truncation certificate. For \(v(Z)<0\) take
\((c,l)=(2,0)\) by (19). Otherwise choose an integer center \(K\)
and \(0\le p\le16\) with \(v(Z-K)\ge p\) as in the script and take
\((c,l)=(4-2^{-p},1)\). A binomial of order \(d\) in G2.1 loses
at most \(d/2^p\) in valuation. At levels \(1\) through \(p\),
the numerator pays at least \(\lfloor d/2^j\rfloor\) factors at
level \(j\), leaving at most \(\sum_{j>p}\lfloor d/2^j\rfloor\).
Since \(\sum(2i-j)=\sum i\) on a principal permutation, every
omitted size-\(n\) minor has valuation at least
\[
                   c\big(n(n-1)/2+H+1\big)-ln .
\]
At every segment slope up to the cutoff and at the cutoff itself,
the script checks this quadratic strictly above the corresponding
supporting line for every \(n\ge1\), using its increasing first
difference for the tail. Thus all the indicated faces and their
endpoints survive in the Fredholm series. On the ghost side the
degree bound permits truncation at the integer slope cutoff.

The internal run passed the chart test and all 13 inputs. It detected a raised final
vertex in each test. The first eight use \(H=30\) through slope 14
at \((Z,e)=(\omega/2,0),(\pi/2,1),(\omega,0),(1+\pi,1),
(3+2\omega,1),(5+16\pi,0),(3,1),(-3,0)\). The last two include
the zero of \(g_1\) at weight 14 and the sign check at weight
\(-12\). The three examples above use \(H=40\) through slope 58.
For \(e=1\) and \(Z=29+2^{19}\pi,29+2^{20}\omega\) the same
size through slope 59 gives eight middle slopes 58 flanked by
\(115/2,117/2\), then ten slopes 58. These five tests each cover
the first 19 slopes.

The computations check selected specializations. The unrestricted
proof uses the written Gauss induction of BC1 and the arguments here.
Separate review of G2 should check the small-radius identification,
the endpoint \(s=-1\), the residue estimate on already grouped
blocks and the two limits (19) and (25). No independent replay,
external review or formal verification of G2 is recorded.
