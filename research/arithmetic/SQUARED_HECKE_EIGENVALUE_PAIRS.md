# Squared Hecke-eigenvalue pairs and the prescribed shift one

**Mathematical status.** The prescribed shift-one asymptotic is open.
The square truncation gives error \(O(X^{4/5+\varepsilon})\) with the
positive constant (H.8). The hyperbolic truncation \(de\le X^{1+\kappa}\)
has a power-saving error for every fixed \(0<\kappa<1/20\).
The full asymptotic also reduces to the smaller signed region in (H.15i),
where both divisors exceed a square-root cutoff reduced by a power of
\(\log X\) and their product exceeds \(X^{1+\kappa}\), for
\(0<\kappa<1/20\). The individual divisor tails have second moment
of order \(X\log X\) at that cutoff.

The first target is the normalized Ramanujan form
\[
 \Delta(z)=\sum_{n\ge1}\tau(n)e(nz),\qquad
 \lambda_\Delta(n)=\tau(n)n^{-11/2},\qquad
 a(n)=|\lambda_\Delta(n)|^2.
\]
The arithmetic statements below also apply to two fixed normalized
holomorphic Hecke cusp forms of full level, with real eigenvalues and
trivial central character. Write \(a_f(n)=\lambda_f(n)^2\), and set
every sequence to zero on nonpositive integers. No ramified-level,
Maass-form or general varying-shift extension is asserted here.

## 1. Exact relation to the inspected literature

Walsh's [12 November revision, Section 1.2.4](https://arxiv.org/html/2610.40439v2#S1.SS2.SSS4),
printed pp.5–6, identifies squared holomorphic Hecke-eigenvalue
correlations as an extension to pursue. That passage does not prove a
weighted extension of its graph argument.

Kim's [arXiv:2011.06142v5](https://arxiv.org/abs/2011.06142v5),
Theorem 1.1, printed p.3, treats a fixed full-level holomorphic form.
For \(X^{2/3+\varepsilon}\le H\le X^{1-\varepsilon}\), its
dyadic correlation has error \(O(X(\log X)^{-A})\) outside
\(O(H(\log X)^{-3A})\) shifts in \([1,H]\). The exceptional
set may contain one at every scale. Equation (1.9) gives its predicted
coefficient. We do not claim its range is the best currently available:
a later Huang–Lü paper, [JNT 278 (2026), 128–177](https://doi.org/10.1016/j.jnt.2025.04.017),
also concerns almost-all shifts, but its full theorem ranges were not
verified in this audit.

Mangerel's [arXiv:2108.11401v2](https://arxiv.org/abs/2108.11401v2),
Section 1.3.1 and Corollary 1.1, gives one-variable short-interval
variance estimates. Lemma 5.6 supplies the harmonic prime mass for
\(|\lambda_f(p)|^2\), with the holomorphic Ramanujan hypotheses
satisfied. These are useful inputs, with a different conclusion from a
prescribed-shift binary asymptotic.

The exact cached primary editions and scoped imported statements are
registered with this note. Claims of exhaustive priority or an exhaustive
classification of the literature are separate from this source comparison.

## 2. The Hecke convolution and its one-variable cancellation

The Hecke relation gives the exact identities
\[
 c_f(n):=\lambda_f(n^2),\qquad
 a_f(n)=\sum_{d\mid n}c_f(d),\qquad c_f=\mu*a_f.       \tag{H.1}
\]
Deligne's bound implies
\[
 |\lambda_f(p)|\le2,\quad |c_f(n)|\le d(n^2)\le d_3(n),
 \quad \sum_{n\le Z}|c_f(n)|\ll Z\log^2(2Z).           \tag{H.2}
\]
Put
\[
 R_f=\frac{L(1,\operatorname{sym}^2f)}{\zeta(2)}>0.
\]
For \(\Re s>1\),
\[
 \sum_n\frac{a_f(n)}{n^s}
   =\zeta(s)\frac{L(s,\operatorname{sym}^2f)}{\zeta(2s)},
 \qquad
 C_f(s):=\sum_n\frac{c_f(n)}{n^s}
   =\frac{L(s,\operatorname{sym}^2f)}{\zeta(2s)}.        \tag{H.3}
\]
Here \(R_f\) is the usual Rankin–Selberg mean of \(a_f\).

Let \(\alpha_p,\beta_p\) be the unitary-normalized Satake roots, with
\(\alpha_p+\beta_p=\lambda_f(p)\) and \(\alpha_p\beta_p=1\).
Write \(P_{p,j}=\alpha_p^j+\beta_p^j\), the normalized Frobenius
power sum of degree \(j\) in the two roots. The prime-power Hecke
recurrence gives the following identities, including the case of
equal roots, by expanding the complete homogeneous polynomial in
\(\alpha_p,\beta_p\):
\[
 c_f(p^r)=\sum_{j=-r}^{r}\alpha_p^{2j}
         =1+\sum_{j=1}^{r}P_{p,2j},\qquad
 c_f(p^r)-c_f(p^{r-1})=P_{p,2r}\quad(r\ge1).
\]
The even power sums satisfy \(P_{p,0}=2\),
\(P_{p,2}=\lambda_f(p)^2-2\), and
\[
 P_{p,2j+2}=(\lambda_f(p)^2-2)P_{p,2j}-P_{p,2j-2}
 \qquad(j\ge1).
\]
The symmetric-square power sum is \(1+P_{p,2j}\). If \(A_f(n)\)
denotes the Dirichlet coefficients of \(L(s,\operatorname{sym}^2 f)\),
then \(A_f(p^r)=c_f(p^r)+A_f(p^{r-2})\), with the latter term taken as
zero for \(r<2\), by the factor \(\zeta(2s)^{-1}\) in (H.3).
Thus the two-root power sums control the local \(c_f\) bounds, while
the summation over \(n\) and then over shifted pairs requires cancellation
as primes and divisor pairs vary.

Kim's Lemma 1.3 records the consequence of
[Miller, Theorem 1.1](https://arxiv.org/abs/math/0404521v3)
\[
 \sum_{n\le T}c_f(n)e(\alpha n)
                 \ll_{f,\varepsilon}T^{3/4+\varepsilon}
 \quad(\alpha\in\mathbb R).                            \tag{H.4}
\]
Here the conversion from symmetric-square coefficients uses the
square-Möbius factor in (H.3), with absolute budget
\(\sum_{d\ge1}d^{-3/2-2\varepsilon}<\infty\).

For the untwisted sum use [Friedlander–Iwaniec, Proposition 3.2,
equation (3.4), printed p. 500](sources/friedlander-iwaniec-summation-l-functions-2005.pdf).
Their degree-three functional-equation estimate applies to
\(L(s,\operatorname{sym}^2 f)\). In the full-level case the conductor
is one, and the completed function is entire and self-dual with gamma
shifts \(1,k-1,k\) for the even weight \(k\)
([Iwaniec–Michel, equations (2.20)–(2.23)](sources/iwaniec-michel-symmetric-square-second-moment.pdf)).
These real shifts are nonnegative and have sum \(2k\), as required
in Friedlander–Iwaniec's equations (1.4)–(1.5). The gamma ratio in
(1.4) is holomorphic for \(\Re s>1/2\), since its numerator gamma
arguments have positive real part there. The finite-order input for
the convexity step follows from the cuspidal symmetric-square lift
[Gelbart–Jacquet, Theorem 9.3](https://www.numdam.org/articles/10.24033/asens.1355/)
and the order-one theorem for completed cuspidal standard \(L\)-functions
[Lagarias, Theorem 2.1(6)](https://www.numdam.org/item/AIF_2007__57_5_1689_0.pdf).
In the lift theorem a self-twist would be quadratic by the central
character, and every nontrivial quadratic character of \(\mathbb Q\)
is ramified at a finite prime. Twisting the unramified local principal
series there by a ramified character destroys its spherical vector.
Removing the gamma factors preserves finite order since the reciprocal
gamma function has order one.
The factors \(1,\alpha_p^2,\beta_p^2\) all have absolute value one, so
both coefficient sequences in their functional equation are bounded
in absolute value by \(d_3(n)\ll_\varepsilon n^\varepsilon\), and
there is no residue at one. Thus \(\sum_{n\le T}A_f(n)\ll T^{1/2+\varepsilon}\).
Equation (H.3) yields the exact convolution
\(c_f(n)=\sum_{d^2m=n}\mu(d)A_f(m)\), and applying the last bound to
each \(m\)-sum costs the convergent sum \(\sum_{d\ge1}d^{-1-2\varepsilon}\).
We obtain
\[
 \sum_{n\le T}c_f(n)\ll_{f,\varepsilon}T^{1/2+\varepsilon},\qquad
 B_f(T):=\sum_{n\le T}\frac{c_f(n)}n
       =R_f+O_{f,\varepsilon}(T^{-1/2+\varepsilon}).    \tag{H.5}
\]
The second statement follows by partial summation and taking
\(s\downarrow1\) in (H.3), using the uniform convergence on
\(1\le s\le2\) furnished by the first statement. The estimate in (H.5)
changes the untwisted exponent only. The argument below that sums an
arbitrary additive progression continues to use (H.4).

## 3. The positive normalized constant

Write \(A_{f,p}=\lambda_f(p)^2\). The actual local Euler factor is
\[
 F_{a_f,p}(s):=\sum_{k\ge0}a_f(p^k)p^{-ks}
   =\frac{1+p^{-s}}
    {(1-p^{-s})(1-(A_{f,p}-2)p^{-s}+p^{-2s})}.
\]
For a twisted local factor, replace \(p^{-s}\) throughout by
\(\eta(p)p^{-s}\). Define
\[
 m_{f,p}=(1-p^{-1})\sum_{k\ge0}\frac{a_f(p^k)}{p^k}
       =\frac{1+p^{-1}}
              {1-(A_{f,p}-2)p^{-1}+p^{-2}}.            \tag{H.6}
\]
The second formula follows from the prime-power Hecke recurrence. For
the shift one, at most one endpoint is divisible by \(p\). Hence
the raw \(p\)-adic pair mean is
\[
 H_{f,g,p}=1-2/p+(1-1/p)
       \sum_{k\ge1}\frac{a_f(p^k)+a_g(p^k)}{p^k}
             =m_{f,p}+m_{g,p}-1.                       \tag{H.7}
\]

**Proposition HeckePairConstant.** For fixed full-level holomorphic
forms \(f,g\), the normalized expression
\[
 C_{f,g}(1)=R_fR_g\prod_p J_{f,g,p},\qquad
 J_{f,g,p}=\frac{m_{f,p}+m_{g,p}-1}{m_{f,p}m_{g,p}}     \tag{H.8}
\]
defines a finite strictly positive constant; the displayed product is
absolutely convergent. This is an arithmetic normalization and is not
an assertion of the full shifted-pair asymptotic.

Indeed \(m_{f,p}=1+(A_{f,p}-1)/p+O(p^{-2})\), uniformly
in the Deligne range. Thus \(J_{f,g,p}=1+O(p^{-2})\).
Each raw mean in (H.7) is positive. For \(p>2\) its unit-unit
term is already positive. At two, the terms \(a_f(2^k)\)
cannot all vanish, by the Hecke recurrence. Absolute convergence and
positivity of the individual factors prove the assertion.

For \(f=g=\Delta\), (H.8) becomes the particularly simple formula
\[
 C_{\Delta,\Delta}(1)=R_\Delta^2
 \prod_p\left[1-
  \left(\frac{\lambda_\Delta(p)^2-1-p^{-1}}{p+1}\right)^2
       \right].                                       \tag{H.9}
\]
For example, \(\tau(2)=-24\) gives
\(A_{\Delta,2}=9/32\), \(m_{\Delta,2}=32/45\), and the
normalized factor at two is exactly \(855/1024\).

The local interpretation can also be made without a growing-prime
limit inside an integer sum. For fixed \(y\), put
\(D_{f,y}(n)=R_f\prod_{p\le y}a_f(p^{v_p(n)})/m_{f,p}\).
CRT, truncation of the finitely many valuations and
\(a_f(p^k)\le(k+1)^2\) give
\[
 \lim_{X\to\infty}\frac1X\sum_{n\le X}
       D_{f,y}(n)D_{g,y}(n+1)
       =R_fR_g\prod_{p\le y}J_{f,g,p}.                 \tag{H.10}
\]
The subsequent \(y\to\infty\) limit is (H.8). Transferring
this local model to the full coefficients is a separate obligation.

A graph application needs a model preserving every active bank record.
For a bank prime greater than \(y\), the multiplier of the model
in (H.10) is one, whereas the actual coprime multiplier is \(a_f(p)\).
Thus its centered remainder cannot be substituted directly into the
weighted marked comparison. The finite-prime model here identifies the
arithmetic coefficient; the graph model must retain the bank factors.

## 4. An unconditional truncated-pair asymptotic

For \(1\le Z\le X\), define the generally signed truncation
\[
 a_{f,Z}(n)=\sum_{\substack{d\mid n\\d\le Z}}c_f(d).
\]

**Theorem HeckeTruncatedPairs.** For fixed forms \(f,g\) as above,
\[
 \sum_{n\le X}a_{f,Z}(n)a_{g,Z}(n+1)
   =C_{f,g}(1)X+
       O_{f,g,\varepsilon}\bigl(XZ^{-1/2+\varepsilon}
                                  +Z^2\log^4(2Z)\bigr).       \tag{H.11}
\]
In particular \(Z=X^{2/5}\) gives error
\(O_{f,g,\varepsilon}(X^{4/5+\varepsilon})\), improving the previous
\(O(X^{8/9+\varepsilon})\) obtained from the untwisted case of (H.4).
The forms, prescribed shift and main constant are the same.

To prove this, expand the two finite divisor sums. CRT gives
\[
 \sum_{n\le X}a_{f,Z}(n)a_{g,Z}(n+1)
       =XM_Z+O(Z^2\log^4(2Z)),\quad
 M_Z=\sum_{\substack{d,e\le Z\\(d,e)=1}}
                         \frac{c_f(d)c_g(e)}{de},       \tag{H.12}
\]
using (H.2) for the sum of the \(O(1)\) progression errors.
The convergence of this signed double sum requires an argument.

Let
\[
 C_{f,p}(z)=\sum_{k\ge0}c_f(p^k)z^k
       =\frac{1+z}{1-(A_{f,p}-2)z+z^2},\qquad
 U_{f,p}(z)=1-C_{f,p}(z)^{-1}
       =\frac{z(A_{f,p}-1-z)}{1+z}.
\]
All positive-degree coefficients of \(U_{f,p}\) have absolute
value at most four. The coprime double Dirichlet series factors as
\[
 \sum_{(d,e)=1}\frac{c_f(d)c_g(e)}{d^se^t}
       =C_f(s)C_g(t)\mathcal H_{f,g}(s,t),\quad
 \mathcal H_{f,g}(s,t)=\prod_p
            \{1-U_{f,p}(p^{-s})U_{g,p}(p^{-t})\}.       \tag{H.13}
\]
Its double Dirichlet coefficients \(h(k,l)\) satisfy
\[
 \sum_{k,l}\frac{|h(k,l)|}{k^\sigma l^\tau}<\infty
 \quad(\sigma,\tau>0,\ \sigma+\tau>1).                 \tag{H.14}
\]
This follows directly by bounding the local positive-degree double
sum by \(16p^{-\sigma-\tau}/
((1-p^{-\sigma})(1-p^{-\tau}))\).

For use with unequal cutoffs as well, let \(M(Z,Y)\) be the signed
coprime sum in (H.12) with \(d\le Z,e\le Y\). Put \(B_f(T)=0\) for
\(T<1\). Convolution in (H.13) gives
\[
 M(Z,Y)=\sum_{k,l}\frac{h(k,l)}{kl}B_f(Z/k)B_g(Y/l).
\]
For \(0<\delta<1/2\), (H.5) gives uniform boundedness of the
partial sums and
\[
 M(Z,Y)=R_fR_g\mathcal H_{f,g}(1,1)+O(Z^{-\delta}+Y^{-\delta}).
\]
Indeed, the error is bounded by a constant times
\(\sum |h(k,l)|[Z^{-\delta}k^\delta+Y^{-\delta}l^\delta]/(kl)\),
which converges by (H.14). At \((1,1)\), each local factor is exactly
\(J_{f,g,p}\). Taking \(Y=Z\) and \(\delta=1/2-\varepsilon\)
proves (H.11).

## 5. Cancellation with one truncated endpoint

Define
\[
 r_{f,Z}(n)=\sum_{\substack{d\mid n\\d>Z}}c_f(d),\qquad
 a_f=a_{f,Z}+r_{f,Z}.
\]

**Theorem HeckeOneTruncatedEndpoint.** For the same fixed forms and
\(Z=X^{2/15}\), each sum with one truncated endpoint has the same
linear term:
\[
 \sum_{n\le X}a_{f,Z}(n)a_g(n+1)
 =C_{f,g}(1)X+O_{f,g,\varepsilon}(X^{14/15+\varepsilon}),\qquad
 \sum_{n\le X}a_f(n)a_{g,Z}(n+1)
 =C_{f,g}(1)X+O_{f,g,\varepsilon}(X^{14/15+\varepsilon}).
 \tag{H.15a}
\]
In particular the two mixed small/large divisor sums
\(\sum_{n\le X}r_{f,Z}(n)a_{g,Z}(n+1)\) and
\(\sum_{n\le X}a_{f,Z}(n)r_{g,Z}(n+1)\) are each
\(O_{f,g,\varepsilon}(X^{14/15+\varepsilon})\).

For the first sum in (H.15a), expand the full endpoint at the
auxiliary cutoff \(Y=X^{4/5}\).
The contribution of \(d\le Z,e\le Y\) is
\[
 XM(Z,Y)+O(ZY\log^4(2X))
   =C_{f,g}(1)X+O_{f,g,\varepsilon}
       \bigl(XZ^{-1/2+\varepsilon}+XY^{-1/2+\varepsilon}
                                     +ZY\log^4(2X)\bigr)
\]
by CRT and the unequal-cutoff calculation from Section 4.
For \(e>Y\), write \(n+1=ke\). Then \(k\le (X+1)/Y\) and
\(ke\equiv1\bmod d\), so only \((k,d)=1\) contributes. For
each \(k,d\) the allowable \(e\) lie in one arithmetic progression
in the interval \(Y<e\le (X+1)/k\). Averaging the additive
characters modulo \(d\) and subtracting the two endpoint sums
in (H.4) bounds the signed \(c_g(e)\)-sum by
\(O_{g,\varepsilon}((X/k)^{3/4+\varepsilon})\). Hence the entire
\(e>Y\) contribution is
\[
 O_{f,g,\varepsilon}\!\left(Z\log^2(2Z)
        \sum_{k\le (X+1)/Y}(X/k)^{3/4+\varepsilon}\right)
   =O_{f,g,\varepsilon}(ZX^{1+\varepsilon}Y^{-1/4}).
\]
Here the sum of \(k^{-3/4}\) is \(O(((X+1)/Y)^{1/4})\).
The terms \(XZ^{-1/2}\), \(ZY\) and \(ZXY^{-1/4}\) all have
exponent \(14/15\). For the second sum use the same proof with
the forms exchanged and the congruence \(ke\equiv-1\bmod d\)
for \(n=ke\) and \(d\mid n+1\). The interval is then
\(Y<e\le X/k\); the CRT count for the two truncated divisors is
unchanged. Subtract (H.11) at the common \(Z=X^{2/15}\) to
obtain the mixed estimates. The same proof gives \(o(X)\) for
both mixed terms at \(Z=X^\delta\) for every fixed \(0<\delta<1/5\).

**Proposition HeckeLargeDivisorReduction.** At \(Z=X^{2/15}\), the
full shifted-pair asymptotic with coefficient (H.8) holds if and only if
\[
 \mathcal B_{f,g}(X;Z):=\sum_{n\le X}r_{f,Z}(n)r_{g,Z}(n+1)=o(X).
                                                               \tag{H.15}
\]
In fact the exact expansion and (H.15a) give
\(\sum_{n\le X}a_f(n)a_g(n+1)=C_{f,g}(1)X+\mathcal B_{f,g}(X;Z)
+O_{f,g,\varepsilon}(X^{14/15+\varepsilon})\). The common cutoff for
this reduction differs from the optimized doubly truncated cutoff in
(H.11).

The remaining term is the bilinear sum
\[
 \mathcal B_{f,g}(X;Z)=
 \sum_{\substack{k\le X/Z,\ \ell\le(X+1)/Z}}
 \ \sum_{\substack{d,e>Z\\ \ell e-kd=1\\ kd\le X}}
             c_f(d)c_g(e).
\]
Only coprime \(k,\ell\) occur. The sector \(k=\ell=1\) already
contains the shift-one correlation of the signed coefficients
\(c_f(n),c_g(n+1)\). A sufficient estimate must control the total
signed bilinear sum, so it need not bound this sector individually.
Applying (H.4) as in the mixed proof would leave a varying signed
coefficient on the other endpoint. Pointwise Frobenius bounds give
\(|r_{f,Z}(n)|\le \sum_{d\mid n}d_3(d)=d_4(n)\ll_\varepsilon n^\varepsilon\),
which only bounds the bilinear sum by \(O(X^{1+\varepsilon})\).
A bound for the coupled large-divisor sum in (H.15) remains open
for \(f=g=\Delta\).

For the self-correlation, \((d,e)=1\) on this support, so
\(c_\Delta(d)c_\Delta(e)=c_\Delta(de)\). Because
\(S_{12}(\mathrm{SL}_2(\mathbb Z))=\mathbb C\Delta\), the conventional
unnormalized Hecke trace at index \(m^2\) is \(\tau(m^2)\).
Define
\[
 W_{X,Z}(m)=\#\{(n,d,e):1\le n\le X,\ d,e>Z,\
                 d\mid n,\ e\mid n+1,\ de=m\}.
\]
It follows that
\[
 \mathcal B_{\Delta,\Delta}(X;Z)
   =\sum_{m\le X(X+1)} W_{X,Z}(m)\,m^{-11}
                        \operatorname{tr}(T_{m^2}\mid S_{12}).
\]
The trace identifies the coefficient, and \(W_{X,Z}\) still contains
the coupled congruence and cutoffs that require an estimate.
Applying separate Eichler–Selberg formulas instead gives Hurwitz
arguments \(4d^2-u^2,4e^2-v^2\)
([Deng–Matsusaka–Ono, §2.1, equations (2.4)–(2.5)](https://doi.org/10.1017/fms.2024.126)).
Already for \(e=d+1\) their difference is \(8d+4+u^2-v^2\).
[Walker's Theorem 1.1](https://arxiv.org/abs/2402.01455) sums over all
discriminants at a prescribed difference. The coupled arguments and
their signed trace weights require an additional estimate.

Alternatively, expand both \(c\)'s using the square-Möbius identity
in Section 2. For any \(S\ge1\) the terms with square factors \(s^2,t^2\)
can be restricted to \(s,t\le S\), at error
\(O_{f,g,\varepsilon}(X^{1+\varepsilon}/S)\).
Indeed the full absolute divisor sum at either endpoint, with both
Hecke and square-Möbius divisors expanded, is at most \(d_5(n)\)
there, and for a fixed \(s^2\mid n\) its contribution is at most
\(d_4(n/s^2)\ll_\varepsilon X^\varepsilon\).
Summing over \(n\) and \(s>S\) costs at most
\(\sum_{s>S}(X+1)/s^2\ll X/S\). The other endpoint has the same bound,
and the pointwise divisor estimates absorb its factor in \(X^\varepsilon\).
For \(S=X^\eta\) and fixed \(\eta>0\), the error is \(o(X)\).
After this restriction the inner sums have Fourier coefficients
\(A_f(u)A_g(v)\) on
\(\ell t^2v-ks^2u=1\), with \(s^2u,t^2v>Z\) and \(ks^2u\le X\).
This locates a sufficient estimate in a weighted family of two
symmetric-square coefficient sums with dilated arguments.

### A linear upper bound for the full coefficients

For the same fixed forms,
\[
   \sum_{n\le X}a_f(n)a_g(n+1)\ll_{f,g} X.                \tag{H.15b}
\]
Apply [Henriot's corrected New Theorem 5, p. 377](sources/henriot-erratum-2014.pdf)
on dyadic intervals to the primitive linear polynomials \(x,x+1\)
and \(F(m,n)=a_f(m)a_g(n)\). Here the product polynomial has degree
two and fixed coefficient size, and the interval length equals its
left endpoint. The weight is nonnegative and multiplicative in
each slot. For coprime shifts in the definition of the weight class
\(\mathcal M_2\), the estimate \(a_f(p^j)\le(j+1)^2\le4^j\)
and the divisor bound give the required \(A^{\Omega}\) and
\(B_\epsilon(mn)^\epsilon\) bounds, for any sufficiently small
fixed \(\epsilon>0\).

In the theorem's corrected local sum, no prime divides both
consecutive integers. For a prime \(p\), the contribution of
valuation \(j\ge1\) in one slot and zero in the other has density
\((p-1)/p^{j+1}\) in the counting modulus \(p^{j+1}\).
Drop the product-size restriction inside the nonnegative sum,
retaining primes \(p\le x\) for the dyadic interval \((x,2x]\).
Its Euler product is bounded by the product of
\[
 1+(1-1/p)\sum_{j\ge1}\frac{a_f(p^j)+a_g(p^j)}{p^j}
  =1+\frac{a_f(p)+a_g(p)}p+O(p^{-2}).
\]
The factor at \(2\) is bounded; for \(p>2\), the sieve factor is
\(1-2/p\). By [Mangerel, Lemma 5.6](sources/mangerel-divisor-bounded-2108.11401v2.pdf)
and partial summation,
\(\sum_{p\le x}(a_f(p)-1)/p=O_f(1)\), and likewise for \(g\).
Taking logarithms of the positive product with the sieve factors
gives \(O_{f,g}(1)\) as an upper bound. The dyadic bounds sum to
(H.15b). Together with (H.15a), this also gives
\(\mathcal B_{f,g}(X;X^{2/15})=O_{f,g}(X)\). The sought saving
for the full asymptotic is \(o(X)\).

### A lower bound for the full Delta pair from the joint Gaussian law

**Proposition DeltaPairGaussianLowerBound.** For every fixed \(B>0\),
\[
 \sum_{n\le X}a_\Delta(n)a_\Delta(n+1)
 \gg_B \frac{X}{(\log X)^2}
                \exp\!\big(B\sqrt{\log\log X}\big).
 \tag{G1}
\]
Use [Klurman–Mangerel, arXiv:2009.03225v1, Propositions
1.15 and 3.1](sources/klurman-mangerel-monotone-chains-2009.03225v1.pdf)
with the two forms both equal to the weight-12,
level-one \(\Delta\), and shifts \(0,1\).
The tuple is admissible by Definition 1.5 in the
inspected edition, since its shift difference is \(1\).
In particular, at odd primes at least one residue avoids
both slots and at \(2\) the prime coefficient is \(-24\).

For the nonvanishing hypothesis (A) in their Theorem 1.7,
if \(\tau(p^\nu)=0\) while \(\tau(p)\ne0\), the two
unscaled local roots have to be distinct. Otherwise
the prime-power coefficient is \((\nu+1)\alpha^\nu\ne0\).
The prime-power formula in the distinct case forces
their ratio \(\zeta\) to be a nontrivial root of unity.
Consequently
\(\tau(p)^2/p^{11}=2+\zeta+\zeta^{-1}\in\{1,2,3,4\}\)
because it is a nonzero rational algebraic integer in
\([0,4]\). This is impossible at \(p\ge5\) by the odd
valuation \(11\), and at \(2,3\) by
\(\tau(2)=-24,\tau(3)=252\). Nonzero integral
\(\tau(p^\nu)\) have absolute value at least one, or at
least \(p^{-11\nu/2}\) in unitary normalization.

Write \(c=\tfrac12(1+\pi^2/6)\). The normalized coordinate
in Proposition 1.15 is
\[
 U(m)=\frac{\log|\lambda_\Delta(m)|+\tfrac12\log\log m}
                  {\sqrt{c\log\log m}}.
\]
Proposition 3.1 gives \(\gg X\) integers with both
coefficients nonzero. Proposition 1.15 gives a positive
limiting relative density for \(U(n)\) and \(U(n+1)\)
both in the fixed interval
\([B/(4\sqrt c),B/(4\sqrt c)+1]\). The resulting
\(\gg_B X\) integers may be restricted to \(n\asymp_B X\)
by discarding an initial interval shorter than half this
lower bound. Each remaining term satisfies
\[
 \log(a_\Delta(n)a_\Delta(n+1))
 \ge -2\log\log X+B\sqrt{\log\log X}+o_B(1).
\]
Summing yields (G1). The argument uses the unsigned
fixed-interval limit and gives no uniform statement in
\(B\) growing with \(X\).

### Averaged progression errors reach the square-root cutoff

For a fixed form \(g\) from Section 2 put
\[
 \kappa_g(q)=\frac{R_g}{\varphi(q)}
     \prod_{p\mid q}\left(\sum_{j\ge0}a_g(p^j)p^{-j}\right)^{-1}
   =\frac{R_g}{q}\prod_{p\mid q}m_{g,p}^{-1}.
\]
**Proposition HeckeAveragedProgressions.** Define \(E_g(X;q,b)=\sum_{n\le X,\ n\equiv b\bmod q}a_g(n)-\kappa_g(q)X\)
for \((b,q)=1\). For either \(b=1\) or \(-1\), \(1\le Z\le X^{1/2}\),
\[
 \sum_{q\le Z}|c_f(q)|\,|E_g(X;q,b)|
  \ll_{f,g,\varepsilon}X^\varepsilon
                  \bigl(X^{1/2}Z+X^{3/5}Z^{3/5}\bigr).
 \tag{AP1}
\]
For every fixed \(A>0\) there is a fixed \(L_0=L_0(A)>0\) such that at
\(Z=X^{1/2}/(\log(2X))^{L_0}\) the left side is
\(O_{f,g,A}(X(\log(2X))^{-A})\). The first estimate also holds for
arbitrary choices of reduced classes \(b=b_q\). The logarithmic
estimate below uses that the classes are \(1\) or \(-1\).

Write \(\pi=\operatorname{sym}^2 g\). This is a fixed
conductor-one cuspidal representation by the level-one assumptions.
For a primitive character \(\chi^\ast\) of conductor \(r\), a character
\(\chi\bmod q\) induced from \(\chi^\ast\) satisfies \(r\mid q\) and
\[
 \sum_n a_g(n)\chi(n)n^{-s}
   =\frac{L(s,\chi^\ast)L(s,\pi\otimes\chi^\ast)}
                 {L(2s,(\chi^\ast)^2)}
     \prod_{\substack{p\mid q\\p\nmid r}}
       \frac{\prod_{i=1}^{4}(1-\gamma_{p,i}\chi^\ast(p)p^{-s})}
            {1-\chi^\ast(p)^2p^{-2s}},
 \qquad
 \{\gamma_{p,i}\}=\{1,1,\alpha_p^2,\beta_p^2\}.
 \tag{AP2}
\]
In this formula the square character in the denominator is taken
modulo \(r\), hence its Euler factors at primes dividing \(r\) are
omitted even if it is induced from a smaller conductor. At a prime
dividing \(r\) the twists of each of the unramified local characters
of \(1\boxplus\pi\) are ramified, so the two numerator \(L\)-factors
have trivial local \(L\)-factors there. The same description shows
that the finite conductors of the degree-one and degree-three
primitive twists are \(r\) and \(r^3\). Parity changes the
archimedean gamma factors within a fixed finite set. On
\(\Re s>1/2\), the inverse denominator is bounded by
\(\zeta(2\Re s)\) and the finite factors are bounded by
\[
 P(q)=\prod_{p\mid q}(1+p^{-1/2})^4(1-p^{-1})^{-1}.
\]
The only possible pole between \(\Re s=1/2+\eta\) and the absolutely
convergent half-plane is at \(1\), for the principal character.
Its residue before character orthogonality is
\(R_g\prod_{p\mid q}\left(\sum_{j\ge0}a_g(p^j)p^{-j}\right)^{-1}\),
which gives \(\kappa_g(q)\).

Here is the hybrid estimate used on the shifted contour. For
\(0\le \eta\le1/4\), \(s=1/2+\eta+it\), \(R,V\ge1\) and \(m=1,3\),
\[
 \sum_{R\le r<2R}\ \sum_{\chi^\ast\bmod r}^{*}\
   \int_{V\le 1+|t|<2V}|L_m(s,\chi^\ast)|^2\,dt
 \ll_g (R^2 V+(RV)^{m/2})(\log(3RV))^{C},
 \tag{AP3}
\]
with a fixed \(C\). Here \(L_1=L(s,\chi^\ast)\) and
\(L_3=L(s,\pi\otimes\chi^\ast)\). The input for Dirichlet
polynomials is Gallagher's hybrid large sieve
\((R^2V+N)\sum_{n\le N}|u_n|^2\), with the sum over primitive
characters of moduli \(r\) in the displayed dyadic block and
height interval of length \(O(V)\). The bound is uniform in
the centre of the height interval by replacing \(u_n\) by
\(u_n n^{-it_0}\).
For dyadic \(n\asymp N\) one can also obtain this form directly:
convolve the discrete measure of the frequencies \(\log n\)
with the indicator of an interval of length \(1/V\).
Its Fourier multiplier has size \(\gg 1/V\) for
\(|t|\le V\), so Plancherel bounds the height integral by
\(O(V^2)\) times the squared norms of logarithmic-window
sums. Each window contains integers in an interval of length
\(O(1+N/V)\), so the multiplicative large sieve costs
\(O(R^2+N/V)\). Integrating the windows counts each
integer for length \(1/V\), giving \(O(R^2V+N)\).
For the single modulus \(r=1\) the elementary Dirichlet
polynomial mean bound \(O((V+N)\log(3N)\sum|u_n|^2)\)
suffices; it also follows by expanding the square on each
dyadic \(n\)-block and using the first derivative bound.

[Gallagher, Theorem 2](https://doi.org/10.1007/BF01403187) ·
[Conrey–Kwan–Lin–Turnage-Butterbaugh, Lemma 3.2 and (3.2)](sources/conrey-kwan-lin-turnage-butterbaugh-2607.00282v1.pdf).

For completeness, (AP3) follows from the approximate functional
equation with \(e^{z^2}\) in its Mellin weight. At conductor \(r\),
write \(G_{m,\chi}(s)\) for the archimedean factor and
\(\Lambda_{m,\chi}(s)=r^{ms/2}G_{m,\chi}(s)L_m(s,\chi)\).
Integrate
\(\Lambda_{m,\chi}(s+z)e^{z^2}/z\) on a line \(\Re z>1\), move the
line past zero, and apply the functional equation on the new line.
After dividing by \(r^{ms/2}G_{m,\chi}(s)\), the two resulting
Mellin-weighted Dirichlet series have arguments \(s,1-s\) and
characters \(\chi,\bar\chi\). The second has the usual multiplier of
absolute value \(O_g((RV)^{-m\eta})\) by Stirling. If \(r=1,m=1\),
the two completed zeta poles yield additional residues decaying
like \(O((1+|t|)^C\exp(-t^2+C|t|))\) here and contribute \(O(1)\)
to (AP3). This uses the same contour construction as
[Harcos, proof of Theorem 1](https://arxiv.org/abs/math/0111312v3).

On either series, split into dyadic \(n\) blocks \(n\asymp N\).
Put \(U=(RV)^{m/2}\) and take the Mellin line \(a=\Re z\) to be
\(1/\log(3RV)\) for \(N\le U\) and \(2\) for \(N>U\).
For \(z=a+iv\), the absolute gamma ratio together with \(r^{ma/2}\)
is at most \(O_g(U^a(1+|v|)^C e^{C|v|})\), uniformly in \(t\)
on the dyadic range and with \(s\) or \(1-s\) in the ratio.
Indeed the real parts of its gamma arguments are bounded below
by a positive constant, and
\((1+|t+v|)/(1+|t|)\) is between \((1+|v|)^{-1}\) and
\(1+|v|\). The Gaussian absorbs this growth and the \(1/z\)
integral costs \(O(\log(3RV))\). In the \(L^2\) norm over the
family, Minkowski and the hybrid sieve give for the first block a
bound of size
\[
  (R^2V+N)^{1/2}(U/N)^a
       (\log(3N))^C(\log(3RV))^C.
\]
We used the bound \(d_m(n)\) for the coefficients and
\(\sum_{n\asymp N} d_m(n)^2/n\ll_m(\log(3N))^{m^2}\).
The second block can have the additional factor \(U^{-2\eta}N^\eta\).
For \(N\le U\) both \((U/N)^a\) and this additional factor are
bounded, so those \(O(\log(3RV))\) block norms have the desired
sum. For \(N>U\) the factor \((U/N)^2\) gives a convergent
dyadic sum even with the \(N^\eta\) factor. Squaring proves (AP3).

Use a smooth \(w(u)\) equal to one for \(0<u\le X\), zero for
\(u\ge X+Y\), with transition derivatives \(O_j(Y^{-j})\). Its
Mellin transform satisfies
\[
 |\widehat w(\sigma+it)|\ll_{\sigma,D}
 X^\sigma(1+|t|)^{-1}(1+|t|Y/X)^{-D},
 \qquad \widehat w(1)=X+O(Y),
 \tag{AP4}
\]
uniformly for \(\sigma\) in the compact range \([1/2,3/4]\).
Integrate by parts once, so the integral is against \(w'\) on
\([X,X+Y]\), and then repeat to obtain the decay in (AP4).
Move the Mellin contour to \(1/2+\eta\), use (AP2) and group
characters by primitive conductor \(r\). For the power estimate
one has, uniformly in \(r\),
\[
 \sum_{\substack{q\le Z\\r\mid q}}
 \frac{|c_f(q)|P(q)}{\varphi(q)}
 \ll_\varepsilon \frac{X^\varepsilon}{r}.
\]
Indeed \(P(q)|c_f(q)|q/\varphi(q)\ll_\varepsilon q^\varepsilon\)
and the remaining sum is a harmonic sum over multiples of \(r\).

Cauchy–Schwarz between the two \(L\)-factors in (AP2), applied
to (AP3), gives for \(r\asymp R\), \(1+|t|\asymp V\) a bound
\[
 \frac{\bigl((R^2V+(RV)^{1/2})(R^2V+(RV)^{3/2})\bigr)^{1/2}}{RV}
 \ll R+R^{3/4}V^{1/4},
 \tag{AP5}
\]
up to the logarithm factors. The factor \(1/(RV)\) comes from
the conductor grouping and the Mellin transform. Summing dyadically
in \(V\) with (AP4) and in \(R\le Z\) gives analytic error
\(O_{f,g,\varepsilon}(X^{1/2+\varepsilon}
 [Z+Z^{3/4}(X/Y)^{1/4}])\), taking \(\eta>0\) sufficiently
small. The principal residue and the transition from \(w\)
to the sharp cutoff cost
\(O_{f,g,\varepsilon}(X^\varepsilon(Y+Z))\) in total over all
reduced classes, by the progression count \(O(Y/q+1)\) on the
transition interval, Deligne's divisor bounds, and
\(\kappa_g(q)\ll_g 1/\varphi(q)\).
Take \(Y=X^{3/5}Z^{3/5}\); then (AP1) follows.

For the logarithmic cutoff, put \(L=\log(2X)\) and
\[
 W_f(q)=|c_f(q)|\frac q{\varphi(q)}P(q).
\]
There is an absolute integer \(K\) with \(W_f(q)\le d_K(q)\).
Indeed, the local product apart from \(c_f\) is at most an
absolute constant per prime, and the \(p\)-part of \(|c_f|\)
is bounded by \(d_3(p^j)\). Choose \(B>0\) large in terms of
\(A\) and bound the contribution of \(W_f(q)>L^B\) by
\(|c_f(q)|\le L^{-B}d_{K^2}(q)\). For the actual progression
sums, sum first over \(n\), using
\(\sum_{q\mid n\mp1}d_{K^2}(q)=d_{K^2+1}(n\mp1)\) when
\(n\mp1>0\). Cauchy–Schwarz and
\(\sum_{n\le X}d_j(n)^2\ll_j X L^{j^2-1}\) bound this total
by \(O_{f,g}(X L^{-B+C_1})\) with fixed \(C_1\).
The \(n=1\) term for residue \(1\) costs
\(O_{f,\varepsilon}(Z^{1+\varepsilon})\).
The total residue on the exceptional moduli costs
\(O_{f,g}(X L^{-B+C_2})\) by the same weight bound and
\(\sum_{q\le Z}d_{K^2}(q)/\varphi(q)\ll L^{C_2}\).

For the remaining moduli the grouped conductor weight is
\(\ll L^{B+1}/r\). With \(\eta=1/L\) in (AP2)–(AP5) the
inverse denominator is \(O(L)\). These estimates give
\[
 O_{f,g}\bigl(X^{1/2}L^{B+C_3}
                  [Z+Z^{3/4}(X/Y)^{1/4}]\bigr).
\]
The tail at \(V>X^2\) is harmless by (AP4) with \(D\) large,
and the remaining logs in (AP3) are \(O(L)\). For the transition
interval of length \(Y\ge X^{1/2}\) sum first over \(n\).
The weight of its terms is at most
\(d_4(n)d_4(n\mp1)\), since \(|c_f(q)|\le d_3(q)\)
and \(a_g(n)\le d_4(n)\).
Henriot's corrected New Theorem 5 (printed p. 377) applies to
the two primitive linear polynomial arguments \(n,n\mp1\)
and the nonnegative multiplicative weight
\(F(u,v)=d_4(u)d_4(v)\). The two arguments cannot both
be divisible by the same prime. The positive-valuation
local term is \((1-1/p)\sum_{j\ge1}2d_4(p^j)/p^j
=8/p+O(1/p^2)\); multiplication by the sieve factor
\(1-2/p\) at \(p>2\) gives
\(O(Y L^6)\) as the total transition error. The residue
contribution \(O(Y)\sum_{q\le Z}|c_f(q)|\kappa_g(q)\)
is also \(O(Y L^6)\). Take \(Y=X/L^{A+8}\) and
\(Z=X^{1/2}/L^{L_0}\), with \(B>A+\max(C_1,C_2)+2\) and
\(L_0>A+B+C_3+2\), increasing \(L_0\) if necessary.
This proves the asserted logarithmic estimate.

Expanding the truncated endpoint in (H.1) weights
the unsigned progression bound with \(c_f(q)\) times the
unit class \(1\) or \(-1\). For the first endpoint use
\(m=n+1\) and \(m\equiv1\bmod q\); for the other use
\(m=n\) and \(m\equiv-1\bmod q\).
The missing initial \(m=1\) or any integer endpoint changes
these sums by \(O_\varepsilon(Z^{1+\varepsilon} X^\varepsilon)\).
The residues give \(X M(Z,\infty)\), since
\[
 \sum_{(e,q)=1}\frac{c_g(e)}e
    =R_g\prod_{p\mid q}C_{g,p}(1/p)^{-1}
    =R_g\prod_{p\mid q}m_{g,p}^{-1}.
\]
The first equality can be justified by the same absolutely
convergent correction as in (H.13)–(H.14), or by ordinary
partial summation of (H.5) and the finite local inverse factors.
Therefore (H.13)–(H.14) give \(M(Z,\infty)=
C_{f,g}(1)+O_\varepsilon(Z^{-1/2+\varepsilon})\).
Both one-endpoint truncations now have error
\[
 O_{f,g,\varepsilon}\!\left(
  X Z^{-1/2+\varepsilon}
      +X^{1/2+\varepsilon}Z+X^{3/5+\varepsilon}Z^{3/5}
 \right).
\]
At \(Z=X^{1/3}\) this is \(O_{f,g,\varepsilon}(X^{5/6+\varepsilon})\).
Subtracting (H.11) gives the same estimate for both mixed
terms. For every fixed \(0<\delta<1/2\), the cutoff
\(Z=X^\delta\) gives \(o(X)\) in both mixed terms, taking
\(\varepsilon\) small. At the logarithmic cutoff above,
(H.11) and the logarithmic estimate yield \(O(XL^{-A})\)
in both mixed terms as well, increasing \(L_0\) to
ensure \(2L_0-4\ge A\).

An alternative using only individual progression estimates is
[Jiang–Lü, Proposition 4.2](sources/jiang-lu-correlations-2204.08215v1.pdf),
specialized to its auxiliary squarefree dilation \(d=1\),
fixed full-level holomorphic \(g\), and \((b,q)=1\).
It supplies \(E_g(X;q,b)\ll_{g,\varepsilon}X^{3/5+\varepsilon}\)
for all \(q<X^{2/5-\varepsilon}\). In this range the same
residue argument gives error \(O(XZ^{-1/2+\varepsilon}
+X^{3/5+\varepsilon}Z)\), hence \(O(X^{13/15+\varepsilon})\)
at \(Z=X^{4/15}\).

### A hyperbolic truncation beyond the CRT range

**Theorem HeckeHyperbolicTruncation.** Fix the same level-one forms
and \(0<\kappa<1/20\). Set \(Y=X^{1+\kappa}\). For some
\(\xi=\xi(\kappa)>0\),
\[
 \sum_{n\le X}\!
     \sum_{\substack{d\mid n,\ e\mid n+1\\de\le Y}}
       c_f(d)c_g(e)
     =C_{f,g}(1)X+O_{f,g,\kappa}(X^{1-\xi}).             \tag{H.15c}
\]
Thus the full asymptotic is equivalent to an \(o(X)\) bound for
the signed divisor sum over \(de>Y\), with no separate lower cutoff
on either divisor. In complementary-divisor variables, the remaining
pairs have \(k\ell=n(n+1)/(de)\le 2X^{1-\kappa}\).

The proof also gives the following local range. For every fixed
\(0<\kappa<1/20\), choose a sufficiently small fixed \(\delta>0\)
and set \(Z=X^{1/2-\delta}\), \(Y=X^{1+\kappa}\). Then the portion
of \(\mathcal B_{f,g}(X;Z)\) with \(de\le Y\) is
\(O_{f,g,\kappa,\delta}(X^{1-\xi})\) for some \(\xi>0\).
The estimate concerns the signed double-large term at this cutoff.

**One divisor box.** Partition the divisors into dyadic intervals
of lengths comparable to \(D,E\), with truncated first or last
intervals allowed. Write \(P=DE\), \(M=\max(D,E)\),
\(N=\min(D,E)\). First smooth the \(n\)-cutoff by a function \(w\)
supported on \([0,1]\), equal to one on
\([X^{-\sigma},1-X^{-\sigma}]\), with \(0\le w\le1\),
bounded total variation, and \(\|w^{(j)}\|_\infty\ll_j X^{j\sigma}\).
For fixed \(\sigma>0\), the difference over all boxes is
\(O_\varepsilon(X^{1-\sigma+\varepsilon})\) by the pointwise absolute
divisor-sum bounds. Since \(d,e\) are coprime, Poisson summation in
\(n=dk\) with \(k\equiv-\bar d\bmod e\) gives the individual weighted
progression count
\[
  \frac X{de}\sum_{h\in\mathbb Z}
       \widehat w\!\left(\frac{hX}{de}\right)e(-h\bar d/e).
                                                        \tag{H.15d}
\]
Here \(\widehat w(u)=\int_{\mathbb R}w(t)e(-ut)\,dt\). If the longer
variable is \(e\), use \(n+1=e\ell\) and \(\ell\equiv\bar e\bmod d\)
with \(w(t-1/X)\) in place of \(w(t)\). This puts the longer length
in the numerator of the inverse phase in either orientation.

At frequency zero the box contributes
\[
  O_{f,g,\varepsilon}\bigl(X^{1+\varepsilon}M^{-1/2+\varepsilon}\bigr).
                                                        \tag{H.15e}
\]
To see this, insert the coprime convolution (H.13). For each pair
\(k,l\) in its correction \(h(k,l)\) and each fixed divisor of
the shorter endpoint, the other variable ranges over one interval
with lower bound comparable to \(M/l\) and upper cutoff from \(de\le Y\).
Equation (H.5), extended with \(B_f(T)=0\) for \(T<1\), bounds that
weighted interval sum by \(O((M/l)^{-1/2+\varepsilon})\). The short
variable can be summed in absolute value with a logarithmic loss.
Equation (H.14) sums the factors \(|h(k,l)|l^{1/2-\varepsilon}/(kl)\).
If \(P<X^{1-b}\), for any fixed \(b>0\), bounded-variation CRT already
bounds the discrepancy from (H.15e) by \(O(PX^\varepsilon)\).

For \(P\ge X^{1-b}\), take a small fixed \(\eta>\sigma\) and discard
\(|h|>\max(1,P/X)X^\eta\) in (H.15d). Repeated integration by parts in
\(\widehat w\) gives any power saving there. The same holds for the
shifted weight. These bounds use \(d e\asymp P\), and choosing the
number of integrations after \(\eta-\sigma>0\). On a dyadic frequency
interval \(H\le |h|\le2H\), separate the factor
\(\widehat w(hX/de)\) as a function of
\(\log(|h|/H)-\log(d/D)-\log(e/E)\). On this fixed compact range,
it has a compactly supported extension with Fourier \(L^1\) norm
\(O((1+HX/P)^2)\). Indeed \(\widehat w\) and its first two derivatives
are uniformly bounded by the compact support of \(w\), and two
integrations by parts give this Fourier norm after the change of
variable. This costs \(X^{O(b+\eta)}\) in the retained range.
The same separation treats the sharp condition \(de\le Y\).
In \(\log(de/P)\) use a smooth transition at the half-integer
\(\lfloor Y\rfloor+1/2\) of width \(O(1/P)\), agreeing with the indicator
at each allowed integer product. If the threshold meets the box,
a fixed compact extension has first derivative \(L^1\) norm \(O(1)\)
and second derivative \(L^1\) norm \(O(P)\). Its Fourier transform
is bounded by \(O(\min(1,|t|^{-1},P|t|^{-2}))\), with Fourier
\(L^1\) cost \(O(\log(2P))\). Thresholds outside the box have constant
indicator. The remaining factors \(1/d,1/e\) in (H.15d) are separated
and cost \(1/P\). All complex phases introduced into the three
sequences by the two Fourier integrals have modulus one.

For the resulting inverse phases use
[Pascadi, arXiv:2611.34917v1, equation (4.11)](sources/pascadi-kloosterman-fractions-2611.34917v1.pdf)
with multiplier \(1\) or \(-1\), \(\theta=7/64\), and a free amplifier
length \(L\ge1\). Replace the dyadic frequency length by the upper
bound \(A=\max(1,P/X)X^\eta\). The right side in (4.11) before
division by \(PA\) is increasing in \(A\). The sequence norms
give \(X^\varepsilon P A\) after squaring, up to bounded factors
in the lengths. Thus, after separation and the factor \(X/P\)
in (H.15d), the bound is \(X^{1+O(b+\eta)+\varepsilon}A\sqrt{\mathcal D}\)
per frequency interval, where
\[
 \mathcal D =
 \frac{A}{P}+\frac{M}{NAL}
 +\frac{\sqrt M}{N\sqrt L}+\frac1{\sqrt A\,L^{3/2}}
 +\frac{\sqrt N}{M}L^2
       \left(1+\frac{AM^3}{N^3 L^8}\right)^{1/8}
       \left(1+\frac{M^3}{N^2 L^7}\right)^\theta .        \tag{H.15g}
\]
For the near-square-root box estimate the separation loss
\(X^{O(b+\eta)}\) can use \(b=2\delta\), since \(P\ge Z^2\).

**Exponent ranges.** Put \(p=\log P/\log X\),
\(r=\log(M/N)/\log X\), \(\omega=\max(0,p-1)\) and
\(L=X^{\omega+r+\gamma}\) with a small fixed \(\gamma>0\). In the
limiting calculation \(p=1+\omega\), \(\eta=0\), the exponents
of the first four terms of \(A^2\mathcal D\) are
\[
 -1+2\omega,\quad -\gamma,\quad
 (-1+5\omega+r-2\gamma)/4,\quad -3(r+\gamma)/2 .
\]
The term \(AM^3/(N^3L^8)\) is bounded at this choice.
The last exponent is
\[
 -\tfrac14+\tfrac{15}{4}\omega+\tfrac54r+2\gamma
       +\theta\max\{0,(1-13\omega-9r-14\gamma)/2\}.      \tag{H.15h}
\]
The expression increases with \(r\). At \(r=\omega,\gamma=0\),
(H.15h) becomes
\[
 -\tfrac14+5\omega+\theta\max\{0,(1-22\omega)/2\}.
\]
It is strictly negative on \(0\le\omega\le\kappa<1/20\).
Choose \(\gamma>0\) small so that the last bound still saves
and the second and fourth terms gain a power from \(\gamma\).
The near-square-root cutoff gives \(p\ge1-2\delta\) and
\(r\le\omega+2\delta\). Choose \(\delta,\eta,\varepsilon\)
sufficiently small in terms of \(\gamma,\kappa\).
The strict inequalities then persist for \(p<1\), where
\(\omega=0\), and all separation losses are smaller than the
power saving. The first parenthesis \(1+AM^3/(N^3L^8)\)
stays bounded for \(\eta<\gamma\). Reducing \(\sigma\) below
\(\eta\) gives the required smoothing error. Summing the
logarithmically many boxes and frequencies proves the
near-square-root range.

**The two corners by the hybrid sieve.** Fix
\(Z=X^{1/2-\delta}\) and \(Y=X^{1+\kappa}\), with
\(\delta,\kappa>0\). In the part of the product tail \(de>Y\)
with \(d=q\le Z\), write \(n+1=ke\). Let \(T=X+1\) and
\(K_0=\lfloor TZ/Y\rfloor\). The corner is
\[
  \sum_{q\le Z}c_f(q)\sum_{k\le K_0}
       \sum_{\substack{ke\le T,\ qe>Y\\ ke\equiv1\bmod q}}
            c_g(e).
 \tag{C1}
\]
Indeed \(k<Tq/Y\le TZ/Y\), and \(e>Y/q\) already excludes
\(ke=1\). With the other short divisor use \(n=ke\),
\(T=X\), residue \(-1\), and interchange \(f,g\).
The corners are disjoint since \(Z^2<Y\).

Choose a smooth low-pass function \(v(t)\) on \(t>0\) equal
to one for \(0<t\le1\), zero for \(t\ge1+\rho\), with
\(0\le v\le1\) and transition derivatives
\(O_j(\rho^{-j})\), where \(\rho=X^{-s}\) and \(s>0\) is
fixed and small in terms of \(\delta\). Replace the two
inequalities in (C1) by
\(v(ke/T)(1-v(qe/Y))\). Terms in the boundary
\(T<ke\le(1+\rho)T\) cost \(O_\varepsilon(X^{1-s+\varepsilon})\)
by the absolute divisor bound at the two endpoints.
In the boundary \(Y<qe\le(1+\rho)Y\) we have
\(k\le 2Tq/Y\) and, for each such \(k\) coprime to \(q\),
the allowable \(e\) lie in one residue class modulo \(q\).
The trivial count is \(O(\rho Y/q^2+1)\) per class.
Thus this boundary costs at most
\[
 O_\varepsilon\!\left(X^\varepsilon\sum_{q\le Z}
   |c_f(q)|\,\frac{Xq}{Y}(\rho Y/q^2+1)\right)
 \ll_\varepsilon X^\varepsilon\bigl(X^{1-s}+XZ^2/Y\bigr).
 \tag{C2}
\]
The term \(XZ^2/Y\) has exponent \(1-2\delta-\kappa\).

Write the smoothed expression as the difference of the
expressions with \(v(ke/T)\) and with \(v(ke/T)v(qe/Y)\).
Open character orthogonality and Mellin inversion, on
\(\Re s_1=1/2+\eta,\Re s_2=\eta\) in the two-Mellin term,
with fixed small \(\eta>0\).
The \(e\)-series occurs at \(s_1+s_2\), or at \(s_1\) in
the one-Mellin term. It is
\[
 \sum_{j\ge1} c_g(j)\chi(j)j^{-z}
  =\frac{L(z,\operatorname{sym}^2 g\otimes\chi^\ast)}
             {L(2z,(\chi^\ast)^2)}
     \prod_{\substack{p\mid q\\p\nmid r}}
        \frac{\prod_{i=1}^{3}(1-\beta_{p,i}\chi^\ast(p)p^{-z})}
             {1-\chi^\ast(p)^2p^{-2z}},
 \tag{C3}
\]
where \(\chi^\ast\) is the primitive character inducing
\(\chi\bmod q\), \(r\mid q\) is its conductor, and
\(\{\beta_{p,i}\}=\{\alpha_p^2,1,\beta_p^2\}\) are the
unitary symmetric-square roots of \(g\). The finite
factors and the inverse denominator cost \(O_\varepsilon(q^\varepsilon)\)
on either line, as in (AP2). There is no pole in these contour
shifts, including for the principal character. The k-polynomial
on \(\Re s_1=1/2+\eta\) separates by Möbius inversion into
\[
 \sum_{k\le K_0}\frac{\chi(k)}{k^{s_1}}
 =\sum_{\substack{a\mid q\\(a,r)=1}}
      \frac{\mu(a)\chi^\ast(a)}{a^{s_1}}
             \sum_{j\le K_0/a}\frac{\chi^\ast(j)}{j^{s_1}}.
 \tag{C4}
\]
In a class of residue \(-1\) the extra character factor
has modulus one. The order of conjugations in orthogonality
does not affect the mean estimates.

Use \(H=X^{2s}\). By Mellin decay with transition width \(\rho\),
the portions \(|\Im s_1|>H\) or \(|\Im s_2|>H\) cost any
power saving after increasing the number of integrations by
parts. Fixed polynomial growth for twists on these lines
follows from their absolutely convergent Dirichlet series on
the right, functional equations, and convexity. The support
of the smooth weight gives the bound
\(O_{\eta,D}((1+|t|)^{-1}(1+\rho |t|)^{-D})\) for each
Mellin factor. In the retained two-Mellin term the
real factors cost at most \(T^{1/2+\eta}Y^\eta\) since
\(q^{-\eta}\le1\).

For each \(r,a\) in (C4), the total weight over moduli
\(q\le Z\) with \(r\mid q\), \(a\mid q\) is at most
\[
 \sum_{\substack{q\le Z\\ra\mid q}}
    \frac{|c_f(q)|q^\varepsilon}{\varphi(q)}
 \ll_\varepsilon \frac{X^\varepsilon}{ra},
\]
renaming \(\varepsilon\). The equality of the divisibility
conditions uses \((a,r)=1\). Including the bound
\(a^{-\Re s_1}\), the weight in \(a\) is at most
\(X^\varepsilon a^{-3/2}/r\).
For \(R\le r<2R\), fix \(t_2=\Im s_2\) in the retained
range (or put \(t_2=0\) for the one-Mellin term).
The hybrid large sieve on the last polynomial in (C4)
bounds its second moment over \(|t_1|\le H\) by
\(O_\eta(R^2H+K_0/a)\). Its squared coefficient norm
is bounded since \(\Re s_1>1/2\).
By (AP3) the \(L\)-factor in (C3), integrated over the
translated height interval \(|t_1+t_2|\le2H\), has
second moment \(O_\varepsilon(X^\varepsilon R^2H^{3/2})\).
Cauchy–Schwarz and the factor \(1/r\) give
\[
 O_\varepsilon\bigl(X^\varepsilon
            H^{3/4}(RH^{1/2}+(K_0/a)^{1/2})\bigr).
\]
Here the \(s_1\) Mellin factor can be bounded by a constant.
Sum over \(a\) with weight \(a^{-3/2}\) and over dyadic
\(R\le Z\), noting \(K_0\le Z\). The \(s_2\) Mellin
factor has absolute integral \(O_\eta(\log(2H))\).
The resulting analytic error is
\[
 O_{\eta,\varepsilon}\bigl(
       X^{1/2+(2+\kappa)\eta+\varepsilon} Z H^{5/4}
                       \bigr).
 \tag{C5}
\]
Choose \(s,\eta,\varepsilon\) so small that
\((2+\kappa)\eta+5s/2+\varepsilon<\delta\)
and the boundary exponents in (C2) are below one.
This gives a power saving for either entire product-tail
corner at the near-square-root cutoff \(Z\).

Consequently take any \(0<\kappa<1/20\) and a sufficiently
small fixed \(\delta>0\) permitted by the near-square-root
box estimate. The two corners in the full tail \(de>Y\)
are power-saving by (C2)–(C5), and the box estimate
removes the region \(d,e>Z,\ de\le Y\). The exact expansion
at \(Z\), with its mixed terms from (AP1) and the
doubly truncated estimate (H.11), then gives
\[
 \sum_{n\le X}\sum_{\substack{d\mid n,\ e\mid n+1\\de\le X^{1+\kappa}}}
           c_f(d)c_g(e)
     =C_{f,g}(1)X+O_{f,g,\kappa}(X^{1-\xi})
\]
for some \(\xi>0\). The unrestricted asymptotic is
equivalent to \(o(X)\) for the signed tail \(de>X^{1+\kappa}\)
without imposing a separate lower bound on either divisor.

Combining the local range with (AP1) and the logarithmic
progression estimate gives a second exact reduction. For each
fixed \(0<\kappa<1/20\) and \(A>0\), take
\(Z=X^{1/2}/(\log(2X))^{L_0(A)}\). Then
\[
 \sum_{n\le X}a_f(n)a_g(n+1)=C_{f,g}(1)X+
 \sum_{n\le X}\!
     \sum_{\substack{d\mid n,\ e\mid n+1\\d,e>Z,\ de>X^{1+\kappa}}}
       c_f(d)c_g(e)
 +O_{f,g,A,\kappa}\bigl(X(\log(2X))^{-A}\bigr).
                                                        \tag{H.15i}
\]
Indeed \(Z\ge X^{1/2-\delta}\) for all sufficiently large \(X\)
with the fixed \(\delta\) used in the box estimates. Those estimates
are uniform for intervals further shortened by \(d,e>Z\).
The dyadic power savings absorb the requested logarithmic error.
The small complementary-divisor sector \(k=\ell=1\) still occurs
in this residual range. Theorem 1 and Remark 1 of
[Pal–Pal](https://arxiv.org/abs/2510.15799v1) give a power saving
after averaging shifts on \(N^{1/6+\varepsilon}\le H\le
N^{1/2-\varepsilon}\). In (H.15i) the basic shift is prescribed,
and divisor switching also imposes the coupled dilation and
cutoff conditions.

### The individual remainder has a large second moment

**Proposition HeckeRemainderSecondMoment.** For every fixed \(0<\delta<1\), put \(Z=X^\delta\).
The same lower bound holds when \(Z=X^{1/2}/(\log(2X))^L\)
for any fixed \(L>0\). Then
\[
 \sum_{X/2<n\le X}|r_{f,Z}(n)|^2\gg_{f,\delta}X\log X.
 \tag{L2}
\]
Choose \(0<\rho<\min(\delta,1-\delta,1/2)\),
taking \(\delta=1/2\) for the logarithmic cutoff.
For \(m\le X^\rho\) and \(X/(2m)<p\le X/m\) prime, the
integer \(mp\) is in \((X/2,X]\). For large \(X\) the
prime \(p>\max(Z,\sqrt X)\) is its unique prime exceeding
\(\sqrt X\), since two such primes would give a product
greater than \(X\). Also \(m<Z\). Consequently the
representations \(mp\) are distinct and the divisors
of \(mp\) exceeding \(Z\) are exactly \(pd\) for \(d\mid m\).
Since \(p>m\), multiplicativity and (H.1) give
\(r_{f,Z}(mp)=c_f(p)a_f(m)\).

Apply Mangerel's Lemma 5.6 to \(f\) and to its cuspidal
symmetric-square lift. Both are fixed and have unit-modulus
finite Satake parameters; the prime coefficient of the
lift is \(c_f(p)=a_f(p)-1\). The prime estimates give
\[
 \sum_{y/2<p\le y} c_f(p)^2\gg_f \frac y{\log y},
 \qquad
 \sum_{p\le y}\frac{a_f(p)^2}{p}=2\log\log y+O_f(1),
\]
the latter from \(a_f(p)^2=1+2c_f(p)+c_f(p)^2\) and the
harmonic prime estimates for the two cusp forms. Thus
\[
 \sum_{X/2<n\le X}|r_{f,Z}(n)|^2
   \gg_f\frac{X}{\log X}\sum_{m\le X^\rho}\frac{a_f(m)^2}{m}.
\]
For \(M=X^\rho\), let \(y=M^\nu\) with a small fixed
\(\nu>0\). The total squarefree weight
\(\sum_{m\mid\prod_{p\le y}p}a_f(m)^2/m\) equals
\(\prod_{p\le y}(1+a_f(p)^2/p)\gg_f(\log y)^2\);
the logarithm of its Euler product uses the last display
and \(a_f(p)^2\le16\). After normalizing by this product,
the inclusion events of each prime are independent, with
probability \(a_f(p)^2/(p+a_f(p)^2)\le16/p\). Hence the
expected \(\log m\) is \(O(\log y)\), using
\(\sum_{p\le y}(\log p)/p\ll\log y\). For sufficiently
small fixed \(\nu\), Markov's inequality places at least
half of this mass on \(\log m\le\log M\). This gives
\(\sum_{m\le M}a_f(m)^2/m\gg_f(\log M)^2\) and proves (L2).
In particular, Cauchy–Schwarz applied just to the individual
second moments cannot yield an \(o(X)\) bound for the shifted
double remainder. Any power-saving argument must use the
joint arithmetic of the shifted endpoints.

For \(1\le Z\le X^{1/2}/(\log(2X))^2\), the matching upper bound
\(O_f(X\log(2X))\) also holds. In fact, expanding the square
of \(a_{f,Z}\) gives
\[
 \sum_{n\le X}|a_{f,Z}(n)|^2
  = X\sum_{g\le Z}\frac{\varphi(g)}{g^2}
       \left|\sum_{m\le Z/g}\frac{c_f(gm)}m\right|^2
      +O_f(Z^2\log^4(2Z)).
\]
This uses \(1/[d,e]=(d,e)/(de)\) and
\((d,e)=\sum_{g\mid d,e}\varphi(g)\). To bound the inner sum,
write \(g=\prod_{p\mid g}p^{k_p}\). Its sequence in \(m\) is the
convolution of \(c_f\) with the local corrections
\[
 V_{p,k}(z)=C_{f,p}(z)^{-1}\sum_{j\ge0}c_f(p^{k+j})z^j .
\]
The coefficients of \(C_{f,p}^{-1}\) are absolutely bounded.
Since \(|c_f(p^{k+j})|\le 2(k+j)+1\), the absolute sum of the
coefficients of \(V_{p,k}\) weighted by \(p^{-j}\) is at most
\(U_{p,k}=|c_f(p^k)|+C(k+1)/p\) for an absolute \(C\).
The bounded partial sums \(B_f\) in (H.5) give
\(\bigl|\sum_{m\le Z/g}c_f(gm)/m\bigr|\ll_f\prod_{p\mid g}U_{p,k_p}\).
Using \(\varphi(g)\le g\), the sum over \(g\) is therefore at most
a constant times
\(\prod_{p\le Z}(1+c_f(p)^2/p+O(p^{-2}))\ll_f\log(2Z)\).
Here the terms with \(k\ge2\) are \(O(p^{-2})\) and the harmonic
prime-square bound follows from the same symmetric-square prime
estimate used for (L2).
Finally \(\sum_{n\le X}a_f(n)^2\ll_f X\log(2X)\) by Henriot's
corrected New Theorem 5 for the single primitive polynomial \(x\)
and weight \(a_f^2\), which is nonnegative, multiplicative and
bounded by \(d(n)^4\). At each prime its local factor with the
sieve factor is \(1+(a_f(p)^2-1)/p+O(p^{-2})\) and
\(\sum_{p\le X}(a_f(p)^2-1)/p=\log\log X+O_f(1)\).
The upper bound follows from \(r_{f,Z}=a_f-a_{f,Z}\).
In particular, at every fixed cutoff \(X^\delta\) with
\(0<\delta<1/2\), and at the logarithmic cutoffs with \(L\ge2\),
the dyadic second moment has order \(X\log X\).

## 6. What changes in the graph argument

**Proposition HeckePrimeInvarianceObstruction.** The whole sequence
\(a(n)=\tau(n)^2/n^{11}\) fails the current common-prime
invariance condition at every prime.

Indeed \(a(p)=1\) would imply \(\tau(p)^2=p^{11}\),
an equality between an integer square and a nonsquare. Thus
\(a(p\cdot1)\ne a(1)\) for every prime. Also
\(a(p^2)=(a(p)-1)^2\), so repeated powers cannot be replaced by
complete multiplicativity. No assumption that \(\tau(p)\ne0\)
is made; division by individual eigenvalues is unnecessary.

For a finite bank union \(\mathcal P\), however, the exact
factorization \(a(n)=a(n_\mathcal P)a(n/n_\mathcal P)\)
leaves an invariant rough factor. The varying record coefficient can
therefore be treated separately. The
[weighted marked-comparison calculation](HECKE_WEIGHTED_BANK_COMPARISON.md)
uses the original graph label law and normalizes the physical vertex
weights. For a self-correlation, set
\[
 b(p)=a(p),\quad V_g=\sum_{p\in\mathcal P_g}1/p,\quad
 W_g=\sum_{p\in\mathcal P_g}b(p)^2/p,\quad R_g=W_g/V_g.
\]
With bounded invariant factors, normalization by \(R_g^{-M/2}\)
per endpoint keeps the physical squared norm bounded independently of
the eventual fixed mark length \(M\). Shared-label compression
leaves the explicit comparison factors \(\prod_gR_g^{1-t_g}\).
They cost only a fixed logarithmic power when the number of banks is
\(O(\log\log X)\). This result retains the stated G and ideal
comparison imports; it is not an application of the whole-weight
invariance theorem to \(a\).

Positive bank mass already follows from known input: if
\(\sum_{p\in\mathcal P_g}b(p)/p\asymp V_g\), then
Cauchy–Schwarz and \(0\le b(p)\le4\) imply
\[
 \frac{(\sum b(p)/p)^2}{V_g}\le W_g\le4\sum b(p)/p.
\]
Individual small or zero prime coefficients cause no singularity.

The remaining analytic prime sum is
\[
 \sum_{p\in I}b(p)\eta(p)p^{it}
     =\sum_{p\in I}\eta(p)p^{it}
       +\sum_{p\in I}\lambda_\Delta(p^2)\eta(p)p^{it}. \tag{H.16}
\]
The second term belongs to twisted symmetric-square automorphic
theory. Harcos–Thorner's
[arXiv:2303.16889v6, Theorem 2.1](https://arxiv.org/abs/2303.16889v6)
supplies a genuine fixed-representation Siegel–Walfisz input for
Rankin–Selberg prime coefficients in polylogarithmic progressions.
Its precise hypotheses and pole terms matter. A low-frequency prime
progression theorem does not settle the full height range in (H.16).
A standard region of width \(c/\log(q(|t|+3))\) alone produces
no fixed logarithmic saving for subpower bank primes at polynomial
\(X\)-height. Such a bound, or a sufficient integrated substitute,
must be established at the exact graph comparison scales.

There is a useful distinction between rough means and prime sums.
For a primitive Dirichlet character \(\eta\), the twisted
coefficient series is
\[
 \sum_n a_\Delta(n)\eta(n)n^{-s}
    =\frac{L(s,\eta)L(s,\operatorname{sym}^2\Delta\otimes\eta)}
            {L(2s,\eta^2)}\qquad(\Re s>1).
\]
For a character induced to a larger modulus, delete the Euler factors
at every additional prime of that modulus on both sides. This convention
is necessary when expanding periodic tests into imprimitive characters.
The principal pole has order one. Higher Taylor terms of its Hankel
density carry \(1/\Gamma(1-j)=0\) for \(j\ge1\); its
principal rough density is therefore constant. Zeros of the entire
symmetric-square numerator do not obstruct a coefficient-mean contour
shift. The prime estimate instead concerns a logarithmic derivative,
where those zeros matter. Section 7 proves the growth bound for
the mean. The [conditional prime estimate](GLN_TRANSFER.md#weighted-primes-for-delta)
gives the individual prime sums in (H.16) at polynomial height under a
separate hypothesis on zeros. Its use of the Rankin–Selberg product
keeps the principal term intact.

The current obligations are weighted tails for the unbounded invariant
factors, a positive bank-record envelope, the full weighted frequency
comparison, and attachment of the rough-mean calculation below to the full
record-preserving graph model. The marked
normalization and the arithmetic constant do not imply those estimates.
The general \(f,g\) case also needs a separate audit of shared
cross-masses; the self-correlation normalization alone supplies no such
extension.

## 7. A rough-mean contour calculation with an explicit analytic input

This paragraph isolates the automorphic assertion used in the coefficient
mean; it is separate from the prime estimate (H.16). Let **(AUT)** mean:
for every primitive character \(\eta\) of conductor \(q\), the
coefficient product
\[
 Q_\eta(s)=\frac{L(s,\eta)L(s,\operatorname{sym}^2 f\otimes\eta)}
                         {L(2s,\eta^2)}
\]
is meromorphic on \(\Re s\ge3/4\), has only the simple pole
at one for the principal primitive character, of residue \(R_f\),
and satisfies, for some fixed \(C_f\),
\[
 |(s-1)^{\mathbf1_{\eta=1}}Q_\eta(s)|
             \ll_f \{q(3+|\Im s|)\}^{C_f}
 \quad(3/4\le\Re s\le2).                              \tag{H.17}
\]
Use the corresponding polynomial bound for \(L(s,\eta)\).

**Proof of (AUT).** Let \(\pi\) be the unitary representation of the
fixed full-level form and let \(\eta\) be primitive of conductor \(q\).
Use the Rankin–Selberg function with its archimedean factors omitted
\[
 B_\eta(s)=L(s,\pi\times(\pi\otimes\eta))
          =L(s,\eta)L(s,\operatorname{sym}^2 f\otimes\eta).
\]
At \(p\nmid q\) the four roots are \(\eta(p)\) times
\(\alpha_p^2,1,1,\beta_p^2\). At \(p\mid q\) the unramified
tensor parameter twisted by a ramified scalar has no inertia
invariants. This gives the identity by Euler products on \(\Re s>1\).
Both cuspidal factors have central character trivial on the positive
reals. Since \(\pi\) is self-dual, the only pole occurs at one for
\(\eta=1\). Indeed a primitive nontrivial twist is ramified at some
finite place where \(\pi\) is spherical. In the principal case (H.3)
gives the simple residue \(\zeta(2)R_f\).

Use [Harcos–Thorner, §§3.1–3.2 and Lemma 3.2](sources/harcos-thorner-rankin-selberg-2303.16889v6.pdf),
in particular (3.8) and (3.11)–(3.13) with derivative order zero.
For \(\delta=\mathbf1_{\eta=1}\) and \(0\le\sigma\le 4\) these give
\[
 \left|\left(\frac{s-1}{s+1}\right)^\delta B_\eta(s)\right|
 \ll_f (q(3+|\Im s|))^{C_f},\qquad \sigma=\Re s .       \tag{H.17a}
\]
Indeed \(\pi\otimes\eta\) has finite conductor \(q^2\) by twisting
the two unramified characters at each ramified prime. Its infinity
type has just the two parity choices. Thus (3.8) bounds the analytic
conductor of the pair by \(O_f(q^4(3+|\Im s|)^4)\). The same lemma
applies to the pair \(1,\eta\) on \(\mathrm{GL}_1\), giving the
Dirichlet estimate. On the required strip the extra factor
\((s+1)^\delta\) costs at most a polynomial. The absolutely convergent
inverse of \(L(2s,\eta^2)\) is bounded by \(\zeta(3/2)\) there,
with the Euler factors at primes of \(q\) omitted. This proves
(H.17), including its residue. For a character induced to modulus
\(Q\), the additional inverse local factors in (AP2) are each bounded
by \((1+p^{-3/4})^4/(1-p^{-3/2})\). Their product is polynomial in
\(Q\), and they multiply the principal residue by their values at
one. The Dirichlet deletions obey the same polynomial bound.
This proof uses no zero-free hypothesis.

Put \(L=\log X\), \(y=e^{L^{2/5}}\),
\(V_y=\prod_{p\le y}(1-1/p)\),
\(\rho_y=R_f\prod_{p\le y}F_{a_f,p}(1)^{-1}\), and
\(\kappa_y=\rho_y/V_y\). For a bounded periodic test \(b\)
of period at most \(L^B\), and a smooth weight \(W\) supported
on \([T,2T]\), with \(T^j\|W^{(j)}\|_\infty\) bounded by fixed powers of
\(L\) for sufficiently many fixed orders, (AUT) gives, uniformly for \(X^{2/5}\le T\le X^2\),
\[
 \sum_{\substack{n\ge1\\(n,\prod_{p\le y}p)=1}}
       (a_f(n)-\kappa_y)b(n)W(n)
       \ll T\exp\{-c\log T/\log y\}L^{C'}.            \tag{H.18}
\]
The constants may depend on the fixed form, period exponent and test
budgets. In particular the bound is smaller than every fixed negative
power of \(L\) times \(T\).

To check this implication, expand the periodic test into characters on
the units modulo its period; all nonunits are absent from the rough
sum for sufficiently large \(X\). Inflate primitive characters with
the Euler-factor convention above. On
\(\sigma=1-1/\log y\), the inverse small-prime factors obey
\[
 \prod_{p\le y}|F_{a_f,\eta,p}(\sigma+it)^{-1}|
 \le\exp\{O(\sum_{p\le y}p^{-\sigma})\}
                                      \ll(\log y)^{O(1)}.
\]
This uses the exact rational local factor and \(A_{f,p}\in[0,4]\).
The same bound holds for deleting the small Euler factors of ordinary
\(L(s,\eta)\). Mellin inversion and (H.17), with sufficiently
many integrations by parts in \(\widehat W\), permit moving the
contour to \(\sigma\). The new integral is bounded by
\(T^\sigma L^{C'}\). The only residue is principal: \(\rho_y\)
for the actual coefficients and \(V_y\) for the rough constant
sequence. Their residues agree after multiplication by \(\kappa_y\).
The principal coefficient of the periodic test is its average on unit
residue classes, \(\varphi(q)^{-1}\sum_{(a,q)=1}b(a)\), in
both sums. This proves (H.18).

For exact small records \(r\le e^{\sqrt L}\), their multiplier
has the crude bound \(a_f(r)\le d(r)^2\le r^2\). This costs
at most \(e^{2\sqrt L}\), still dominated by the exponential
saving in (H.18). Thus the one-variable estimate has the required
recordwise margin. The remaining truncation and bank-envelope arguments,
and the full weighted frequency estimate, are separate from this lemma.

## 8. Verification scope

The companion [exact checker](verify_squared_hecke_pairs.py) checks finite Hecke,
convolution, local-density and CRT identities using independently generated
integer coefficients of \(\Delta\). The truncated, progression and product-gate bounds follow from the
written arguments in Sections 2, 4 and 5. The full signed bilinear estimate, the weighted frequency
estimate and the full pair asymptotic remain open. The written arguments
and source comparisons have internal AI review. No external human
review, independent whole-proof replay, formal verification, prescribed
numerical onset or historical priority is claimed.
