# Squared Hecke-eigenvalue pairs and the prescribed shift one

**Mathematical status.** The asymptotic for the full squared-eigenvalue
correlation at the prescribed shift one remains **open in this work**.
This record gives an unconditional truncated-pair asymptotic with error
\(O(X^{4/5+\varepsilon})\) and its explicit positive constant. It proves
that both mixed small/large divisor terms are \(o(X)\) at a common cutoff
\(X^{2/15}\). At that cutoff the full asymptotic is equivalent to cancellation
in the signed term with two large divisors. These estimates use established
Hecke, Deligne, Friedlander–Iwaniec and Miller inputs. The weighted
marked-graph route has separate analytic obligations.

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
where those zeros matter. Bounds uniform in the required twists and
heights still have to be proved in either application.

The current obligations are weighted tails for the unbounded invariant
factors, a positive bank-record envelope, the required weighted frequency
estimate, and attachment of the rough-mean calculation below to the full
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
These are the standard automorphic continuation and growth inputs;
Kim's proof of Lemma 3.7 uses the associated twisted convexity bound.
The implication proved here retains (AUT) explicitly, rather than treating
it as part of the imported Dirichlet-only ZF assertion.

Put \(L=\log X\), \(y=e^{L^{2/5}}\),
\(V_y=\prod_{p\le y}(1-1/p)\),
\(\rho_y=R_f\prod_{p\le y}F_{a_f,p}(1)^{-1}\), and
\(\kappa_y=\rho_y/V_y\). For a bounded periodic test \(b\)
of period at most \(L^B\), and a smooth weight \(W\) supported
on \([T,2T]\), with fixed derivative budgets bounded by powers of
\(L\), (AUT) implies, uniformly for \(X^{2/5}\le T\le X^2\),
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
integer coefficients of \(\Delta\). The improved \(4/5\) exponent and
the mixed estimates follow from the written arguments in Sections 2,
4 and 5. The full signed bilinear estimate, the weighted frequency
estimate and the full pair asymptotic remain open. The written arguments
and source comparisons have internal AI review. No external human
review, independent whole-proof replay, formal verification, prescribed
numerical onset or historical priority is claimed.
