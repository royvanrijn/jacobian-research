# Small radicals in short intervals

A short interval supplies its own common denominator. At a qualifying
rightmost point \(N\), charge the primes of \(N\) once. Each other point
\(n\) then costs at most \(\operatorname{rad}(n)(N-n)/N\) relative to
its height. This gives bounds in terms of **the length and the radical
cap**, without any assumption about common divisors.

These are internal proofs from the 15 December 2026 research note for
Roy van Rijn, with a reduction of the input for \(k\ge3\) and a
[consequence for fluctuations](SQUARE_INTERVAL_FLUCTUATIONS.md).
The [Lean file](formal/square-full/SmallRadicalIntervals.lean) covers the interval
estimates and the subpower bound in Erdős #942. The other results
have written proofs. No independent review or priority claim is implied.

Write \(Q_k(t)\) for the count of positive integers at most \(t\) with
every nonzero valuation at least the integer \(k\ge2\), and \(S_\theta(t)\)
for the count satisfying \(\operatorname{rad}(n)\le n^\theta\), for
fixed real \(0<\theta<1\). Both include 1. Put
\(\Delta F(x,y)=F(x+y)-F(x)\), usually with \(1\le y\le x\).

| Conclusion | Sufficient arithmetic input |
|---|---|
| \(\Delta Q_k(x,y)\ll_k y^{1/k}\), sharp limiting ratio and exact extremal shift | Ordinary \(abc\) for \(k\ge3\), two factors for \(k=2\) |
| Asymptotic for \(Q_k\) at every fixed power above mean spacing | Dimension chosen for the desired error |
| \(\Delta S_\theta(x,y)\ll_{\theta,\varepsilon} y^{\theta+\varepsilon}\) | Dimension chosen for \(\theta,\varepsilon\) |
| Eventual strict subadditivity of \(S_\theta\), sharp limiting ratio and bounded extremal search | One fixed dimension depending on \(\theta\), plus Brüdern–Robert |
| \(h(q)\ll_\varepsilon q^\varepsilon\) in #942 | Dimension chosen for \(\varepsilon\) |

## The common denominator

Let \(V_m\) denote [SquareFull.ProductBound](formal/square-full/SquareFull/Grid.lean).
For fixed \(m\ge1\) and \(0<\rho<1\), a nonzero polynomial \(P\) over
\(\mathbb Q\) and a constant \(K\) give
\[
 (1-\rho)\sum_i\log w_i\le
 \log\operatorname{rad}\left(\prod_i u_iv_iw_i\right)+K
 \quad\text{if }P((u_i/w_i)_i)\ne0
\]
for primitive positive \(u_i+v_i=w_i\). We use the
[existing rational specialization](formal/square-full/SquareFull/Rational.lean)
and [product theorem](formal/square-full/SquareFull/Product.lean) of
the pinned OpenAI joint radical result used for #943 at bb378f99.
See the [source and replay details](formal/square-full/README.md).
Chey Loveday independently used a telescope for #943. The
[comparison](ERDOS_943_RADICAL_AMPLIFICATION.md) explains the common
mechanism and credits the concurrent work. No separate geometric
specialization or higher \(abc\) conjecture is needed here.

A higher fixed dimension implies each lower one. Specialize the extra
variables at rational points of \((0,1)\) keeping some coefficient of
the remaining polynomial nonzero, possible by interpolation. The extra
primitive triples cost a fixed factor. In dimension one, each of the
finitely many exceptional rational coordinates determines at most one
primitive triple, so \(V_1\) is ordinary \(abc\) in height form.

**Interval bound.** For integers \(n\) in a real interval of length \(Y\)
starting at \(X>0\), with \(\operatorname{rad}(n)\le R\), \(R\ge1\), the
count satisfies
\[
 T(X,Y,R)\ll_{m,\delta}1+YR^{1+1/m}X^{-1+\delta}                 \tag{1}
\]
under \(V_m\), for \(0<\delta<1\). Endpoints can be included.
For \(X\ge1,\ 0\le Y\le X\), the whole family gives, for any \(\delta>0\),
\[
 T(X,Y,R)\ll_\delta 1+YR X^{-1+\delta}.                         \tag{2}
\]

Here is the precise specialization of [shared](formal/square-full/SquareFull/Grid.lean).
For each \(0<n<N\) put \(g=(n,N)\),
\[
 (u,v,w)=(n/g,(N-n)/g,N/g),\qquad B=\operatorname{rad}(N),\qquad
 c_n=\operatorname{rad}(n)v.
\]
We have \(g\mid N-n\) and \((u,w)=1\). A prime of \(u\) divides
\(\operatorname{rad}(n)\), one of \(v\) divides \(c_n\), and one of \(w\)
divides \(B\). The coordinates \(n/N\) are distinct. Exactly
\[
 c_n/w=\operatorname{rad}(n)(N-n)/N.
\]
Thus at most \(D=\deg P\) such points can satisfy
\[
 \log B+m\log(\operatorname{rad}(n)(N-n))+K<m(1-\rho)\log N.    \tag{A}
\]
Indeed \(w\le N\) makes \(\log B+m\log c_n+K<m(1-\rho)\log w\).
On any ordered \(m\)-tuple, even with repetitions, the joint radical
divides \(B\prod c_n\). Summing forces \(P=0\) on the entire Cartesian
power, so interpolation gives the bound.

Take \(\rho=\delta\) and
\(L=\exp(-(K+1)/m)X^{1-\delta}R^{-1-1/m}\).
If \(N\) is the largest qualifying point, every other one within
distance \(L\) satisfies (A) with a margin of at least one. Remove
that cluster and repeat. Successive maxima are more than \(L\) apart,
giving at most \((D+1)(1+Y/L)\) points. This proves (1) without a
large-\(X\) threshold. For (2) cap \(R\) at \(2X\), use
\(\rho=\min(\delta/2,1/2)\) and \(m>1/\rho\).

## Spacing and the logarithmic question

At \(R=(2x)^\theta\), (2) gives
\[
 \Delta S_\theta(x,y)\ll_{\theta,\delta}1+yx^{-1+\theta+\delta}
  \ll_{\theta,\varepsilon} y^{\theta+\varepsilon}
\]
by taking \(0<\delta<\min(\varepsilon,1-\theta)\). This is
[Chan's powered Conjecture 1](sources/chan-powered-intervals-i.pdf#page=3)
for every real \(\ell=1/\theta>1\). [Chan II, Theorem 3](sources/chan-powered-intervals-ii-2406.10014v2.pdf#page=3)
uses ordinary \(abc\) for \(\ell>5/4\) and gives a different saving.

In \([q^k,(q+1)^k)\), use \(X=q^k,\ Y\ll_k q^{k-1},\ R=q+1\)
for sufficiently large \(q\). Every \(k\)-full integer qualifies.
There are \(O_{k,\varepsilon}(q^\varepsilon)\) such integers.
For [Erdős #942](https://www.erdosproblems.com/942) this says
\(h(q)\ll_\varepsilon q^\varepsilon\) **including** \(q^2\).
The [local curve estimate](ERDOS_942_COPRIME_SQUARE_INTERVALS.md)
gives \(48/211+\varepsilon\) by a different route.

For \(n=a^2b^3\) with \(b\) squarefree, \(\operatorname{rad}(n)\le
ab=\sqrt{n/b}\). In particular (2) gives
\[
 \#\{q^2\le n<(q+1)^2:\ n=a^2b^3,\ b>D\}
 \ll_\varepsilon 1+q^\varepsilon D^{-1/2}                     \tag{L}
\]
for \(D\ge1\), with a squarefree \(b\) understood. The same proof
works for \(b\ge D\). For any fixed \(\eta>0\) only \(O_\eta(1)\)
occupants have \(b\ge q^\eta\). The constants and dimensions are
uncontrolled as \(\eta\downarrow0\). This leaves precisely the possibility
of very many simultaneous hits at \(b=q^{o(1)}\). Neither (L) nor
any fixed list of moments determines the logarithmic maximum.

## Counting the power-free parameters

The unique decomposition and its weights are
\[
 n=a^k\prod_{j=1}^{k-1}b_j^{k+j},\quad
 B=\prod_j b_j,\quad W=\prod_j b_j^{1+j/k},\quad
 H=(x+y)^{1/k}-x^{1/k}\asymp_k yx^{1/k-1}.
\]
The \(b_j\) are squarefree and pairwise coprime. A valuation congruent
to \(j\ne0\bmod k\) contributes \(k+j\) to its block, leaving a nonnegative
multiple of \(k\) for \(a^k\). The factor \(a\) need not be coprime to \(B\).
Then \(W\ge B^{1+1/k}\) and \(\operatorname{rad}(n)\le aB\le(n/B)^{1/k}\).
For fixed \(B\) there are at most \((k-1)^{\omega(B)}\ll_{k,\nu} B^\nu\)
tuples, by absorbing the finitely many small primes. For a fixed tuple
the count is \(H/W+O(1)\). The absolutely convergent sum of \(1/W\) is
\[
 C_k=\prod_p(1+\textstyle\sum_{j=1}^{k-1}p^{-1-j/k}).
\]
In particular \(Q_k(t)\sim C_k t^{1/k}\) by dominated convergence
of the floors divided by \(t^{1/k}\).

At any \(D\ge1\), the floor errors up to \(B\le D\) are \(O(D^{1+\nu})\)
and the omitted main term is \(O(H D^{-1/k+\nu})\) for \(0<\nu<1/k\).
For \(B>D\) use (1) at \(R=(2x/D)^{1/k}\), taking an empty tail if \(R<1\).
Consequently
\[
 \Delta Q_k(x,y)\ll_{k,m,\nu,\delta}
 H+D^{1+\nu}+1+yx^{-1+(1+1/m)/k+\delta}D^{-(1+1/m)/k}.          \tag{T}
\]
Using (2) in place of (1) makes the last term \(O(x^\delta H D^{-1/k})\).
Taking \(D=\max(1,H^{k/(k+1)})\), retaining the main term and choosing
\(\nu,\delta\) sufficiently small proves
\[
 \Delta Q_k(x,y)=C_k H+
 O_{k,\varepsilon}\bigl(x^\varepsilon(1+H^{k/(k+1)})\bigr).       \tag{3}
\]
The relative error tends to zero uniformly for \(y\ge x^{1-1/k+\eta}\)
with fixed \(0<\eta\le1/k\), taking \(\varepsilon<\eta/(k+1)\).
This does not give a relative error for bounded \(H\).
Compare [Trifonov, Theorem 1](https://arxiv.org/pdf/2609.17715v1#page=2)
at \(k=2,\ y=x^{1/2+8/65+\varepsilon}\), by lattice point methods.

## How many factors are needed for the sharp bound?

We prove [Chan's powerful Conjecture 1](sources/abc-chan-powerful-short-intervals-2207.08874v1.pdf#page=1)
and the auxiliary assertion
\[
 \Delta Q_k(x,y)\ll_k y^{1/k},\qquad
 \Delta Q_k(x,y)=o(y^{1/k})\quad(y\to\infty,\ y/x\to0).             \tag{Q}
\]
The order of the first estimate is attained at \(x=y\).

**Direct checks of the two proposed routes.** For \(y\ge x^{k/(k+1)}\),
Chan's (1), \(Q_k(t)=C_kt^{1/k}+O_k(t^{1/(k+1)})\), gives the upper bound.
Below that cutoff (1) here with \(m=4,\ \delta=1/(24k)\) and the trivial
cap \((2x)^{1/k}\) has nonconstant term divided by \(y^{1/k}\) at most
\(O_k(x^{-2/(k+1)+31/(24k)})=o(1)\). For \(m=2\) use (T) with
\(D=y^{2/(3k)},\ \nu=1/4,\ \delta=1/(8(k+1))\).
The small-block error is \(y^{5/(6k)}\). The final term divided by
\(y^{1/k}\) is
\[
 y^{1-1/k-1/k^2}x^{-1+3/(2k)+\delta}
 \le x^{-(k-1)/(2k(k+1))+\delta}=o(1).
\]
Here (T) as an upper bound permits any \(\nu>0\). Both exponents stay
negative if the cutoff exponent is increased slightly. Above the
increased cutoff the global error is \(o(y^{1/k})\), giving the second
assertion of (Q) since \(H/y^{1/k}\ll_k (y/x)^{1-1/k}\).

**A one-factor proof for \(k\ge3\).** An elementary estimate supplies
the extra room in the long intervals. For \(1/(k+2)<\sigma<1/(k+1)\),
\[
                   \Delta Q_k(x,y)\ll_{k,\sigma} H+x^\sigma.      \tag{H}
\]
Fix the remaining blocks with \(c=\prod_{j\ge2}b_j^{k+j}\le2x\).
Put \(T=x/c\ge1/2,\ t=y/x,\ Z=T^{1/(2k+1)}\). Drop all restrictions
on \(a,b=b_1\) except \(T<a^kb^{k+1}\le(1+t)T\). For \(b\le Z\),
summing over \(b\) gives \(O_k(tT^{1/k}+Z)\). For \(b>Z\) one has
\(a\ll_k Z\), so summing over \(a\) gives
\[
 \ll_k Z+tT^{1/(k+1)}\sum_{a\ll_k Z}a^{-k/(k+1)}
 \ll_k Z+tT^{1/(k+1)}Z^{1/(k+1)}\ll_k Z.
\]
Sum the first term over \(c\) with weight \(c^{-1/k}\), and use
\(Z\ll T^\sigma\) for the rest. The sums converge since
\((k+2)\sigma>1\), proving (H).

Choose \(k\sigma<\tau<k/(k+1)\). For \(y\ge x^\tau\), (H) suffices
for both assertions. Below this use (T) with \(m=1\) and
\(D=y^{\alpha/k}\), \(\alpha<1\) close to one. The final term
divided by \(y^{1/k}\) is
\[
 y^{1-1/k-2\alpha/k^2}x^{-1+2/k+\delta}.
\]
Its worst power of \(x\) at \((\alpha,\delta)=(1,0)\) is
\[
 \frac{k-2}{k}\left(\frac{k+1}{k}\tau-1\right)<0.
\]
Choose \(\alpha,\delta>0\) retaining strict negativity and then
\(\nu>0\) with \(\alpha(1+\nu)<1\). This proves (Q) using only
ordinary \(abc\). For \(k=2\) the displayed margin vanishes for
**every** cutoff. This is a failure of this argument, with no
necessity claim about the second factor.

## Powered numbers in unequal intervals

For \(S=S_\theta\), [Brüdern–Robert, (1.1) and Theorem 2](sources/brudern-robert-powered-2306.05981v1.pdf)
give \(t^\theta\ll S(t)\ll_{\theta,\nu}t^{\theta+\nu}\) and
\(S(zt)/S(t)\to z^\theta\) uniformly on positive compact sets of \(z\).
Their theorem allows \(|\log z|\ll\log\log t\).
For \(x\ge y\) sufficiently large and any \(\beta>0\),
\[
 S(x)/S(y)\ll_{\theta,\beta}(x/y)^{\theta+\beta}.                 \tag{4}
\]
Indeed iterate \(S(2t)\le 2^{\theta+\beta}S(t)\) until reaching \(x\).

**Comparison by exact valuations.** Put \(J=\lceil4/\theta\rceil\),
\(\lambda=\theta/(4J)\), \(\gamma=\lambda/4\). Then
\[
 \Delta S(x,y)\ll_\theta(y/x+x^{-\gamma})S(x)+x^{7\theta/8}.      \tag{5}
\]
Write \(n=\prod_{j\ge1}u_j^j\) with \(u_j\) the product of all primes
of valuation exactly \(j\). If \(u_j<x^\lambda\) for all \(j\le J\),
then
\(\operatorname{rad}(n)\le x^{J\lambda}(2x)^{1/(J+1)}
\ll x^{\theta/2}\le n^{3\theta/4}\)
for large \(x\). Count these by \(S_{3\theta/4}(2x)\ll_\theta x^{7\theta/8}\).

For the others, sum over all qualifying \(j\le J\), grouping by
\(m=n/u_j^j\). For a nonempty group let \(U=(x/m)^{1/j}\).
Each candidate \(u=u_j\) is squarefree, coprime to \(m\), and satisfies
\[
 U<u\le U(1+y/x)^{1/j}\le2U,\qquad
 \operatorname{rad}(m)\,u^{1-j\theta}\le m^\theta.               \tag{6}
\]
We have \(U\ge x^\lambda/2\). For \(j\theta\le1\) take all squarefree
\(u'\) coprime to \(m\) in \((U/2,U]\), and for \(j\theta>1\) use
\((2U,4U]\). Monotonicity in (6) makes \(m(u')^j\) admissible and at
most \(4^Jx\). For each fixed \(j\) these outputs are distinct across
groups and replacements. No prime in \(m\) has valuation \(j\), so
the product of all primes of that exact valuation recovers \(u'\), then
division recovers \(m\).

In an interval of length \(h\) in \([U/2,4U]\), squarefree integers
coprime to \(m\) have count
\[
 h d(m)+O(2^{\omega(m)}\sqrt U),\qquad
 d(m)=\zeta(2)^{-1}\prod_{p\mid m}\frac p{p+1}.
\]
Expand \(\mu^2(u)=\sum_{a^2\mid u}\mu(a)\). For \(a\le2\sqrt U\)
coprime to \(m\), inclusion-exclusion gives
\(h\varphi(m)/(a^2m)+O(2^{\omega(m)})\) multiples of \(a^2\) coprime
to \(m\). Extending the main sum costs \(O(\sqrt U)\) and its Euler
product gives the stated density. Both \(2^{\omega(m)}\) and \(1/d(m)\)
are \(O_\theta(x^{\lambda/16})\) for \(m\le2x\), by separating small
primes. Relative to \(Ud(m)\) the error is therefore
\(O_\theta(x^{-\lambda/4})\). The comparison count is \(\gg Ud(m)\),
and the candidate interval has length at most \(Uy/x\). Summing the
resulting ratios against the comparison counts costs at most
\(J S(4^J x)\ll_\theta S(x)\), proving (5).

## Sharp limiting ratios

For \(F=S_\theta\) or \(F=Q_k\) with \(\theta=1/k\) in the latter case,
\[
 \lim_{y\to\infty}\ \sup_{x\ge y}
 \frac{\Delta F(x,y)}{F(y)}=2^\theta-1.                          \tag{7}
\]
For \(S_\theta\) choose \(\beta=(1-\theta)/2\) and
\(0<\xi<\min(\gamma/2,1/16)\). It suffices to take **one** \(m\)
with \(\theta/m<\xi(1-\theta)\). For \(y\le x^{1-\xi}\), apply
(1) with \(0<\delta<\xi(1-\theta)-\theta/m\). The ratio is
\[
 \ll y^{-\theta}+(y/x)^{1-\theta}x^{\theta/m+\delta}=o(1).
\]
Above this cutoff (4) and (5) give
\[
 \ll_\theta (y/x)^{(1-\theta)/2}
 +x^{-\gamma+\xi(\theta+\beta)}+x^{-\theta(1/8-\xi)}.
\]
Thus the ratio tends to zero whenever \(y/x\to0\) and \(y\to\infty\).
For \(Q_k\) the same follows from (Q).

On compact subsets of \(0<t=y/x\le1\), regular variation gives the
ratio as \(((1+t)^\theta-1)/t^\theta+o(1)\). Its main term has positive
derivative \(\theta t^{-1-\theta}(1-(1+t)^{\theta-1})\).
Taking a convergent subsequence of \(t\) for any sequence approaching
the supremum gives the upper bound. Equality in the limit is witnessed
by \(x=y\). Since \(2^\theta-1<1\), symmetry now gives strict
subadditivity for all sufficiently large pairs, strengthening
[Chan's powered Conjecture 2](sources/chan-powered-intervals-i.pdf#page=3).

## Exact extremal shifts

Write \(M_F(Y)=\max_{s\in\mathbb Z_{\ge0}}\Delta F(s,Y)\) for integer
\(Y>0\). Put \(l=\lfloor1/(1-\theta)\rfloor\) and let \(t_l\) be
the \(l\)-th positive integer counted by \(F\). For all sufficiently
large \(Y\),
\[
 M_F(Y)=F(Y)+\max_{0\le s<t_l,\ s\in\mathbb Z}
       \big(\Delta F(Y,s)-F(s)\big).                            \tag{8}
\]
In fact (7) bounds all potentially winning shifts by a constant.
In any fixed finite list of offsets, eventually at most \(l\) hits
are possible. To see this, take \(r=l+1\) distinct offsets \(a_i\).
The following argument is the rational case of the
[change of marks construction](SQUAREFULL_TWO_FACTOR_TAIL.md#other-forms-in-the-crossed-entries).

There is a rational polynomial \(f\) of degree \(d\) taking all
\(-a_i\) to \(0,1\) with finite critical values in \(\{0,1\}\).
Map the extremes affinely to 0 and 1. Whenever the current set has an
interior rational \(u/(u+v)\) with \(u,v\) positive integers, compose
with \(z^u(1-z)^v\) divided by its maximum on \([0,1]\).
The endpoints coalesce at zero, the chosen point maps to one,
and every new critical value is among the new marks. This reduces
their number until just the endpoints remain. For three offsets this
is the single double-root construction of the note.

The union of the two fibres contains \(d+1\) distinct finite roots,
since the derivative accounts for all \(d-1\) lost multiplicities.
Take the squarefree part of \(f(1-f)\) over \(\mathbb Q\) and remove
the \(r\) distinct factors \(Y+a_i\), leaving degree \(d+1-r\).
Clearing fixed denominators, all primes of \(f(Y)\) and \(1-f(Y)\)
outside a fixed finite set divide this squarefree part evaluated at
\(Y\), by factoring into primitive integer polynomials. The primitive
triple obtained from \(f(Y)+(1-f(Y))=1\) after clearing denominators
and moving signs has height \(\asymp Y^d\), since the common divisor
divides the fixed denominator. If all \(r\) offsets hit, its radical
is \(O(Y^{d+1-r+r\theta})\). This contradicts \(V_1\) for
\(0<\rho<(r(1-\theta)-1)/d\). There are finitely many choices of
offsets. Shifts \(s\ge t_l\) in the bounded range lose at least \(l\)
points, proving (8).

For \(\theta<1/2\) the maximum is \(F(Y)\). For
\(1/2\le\theta<2/3\), \(l=2,\ t_l=4\), so it is
\[
 F(Y)+\mathbf1_{\{\Delta F(Y,3)\ge2\}}.
\]
In particular these are exactly the formulas for \(k\ge3\) and
\(k=2\), respectively. The extra one occurs infinitely often in the
second range. Use \(u+v\sqrt8=(3+\sqrt8)^j,\ j\ge1\) and \(Y=8v^2-1\).
Then \(Y+1=8v^2,\ Y+2=u^2\) are square-full. At \(\theta=2/3\)
the three-offset height gap vanishes, and (8) uses a longer list.

## Verification scope

From the checkout run

~~~sh
(cd research/arithmetic/formal/square-full && bash check_intervals.sh)
python3 research/arithmetic/verify_small_radical_intervals.py
~~~

The Lean declarations are `anchored`, `interval`, `uniform` and
`squareInterval` in namespace `SmallRadicalIntervals`. The first two
take the indicated product estimate. The last two use the pinned theorem.
The local axiom query for the explicit square-interval estimate reported
only `propext`, `Classical.choice` and `Quot.sound`. The separate file
leaves the #943 release bundle unchanged. The Python checks exercise
finite examples of the arithmetic identities, comparison directions
and interval conventions. They supply no asymptotic thresholds.
