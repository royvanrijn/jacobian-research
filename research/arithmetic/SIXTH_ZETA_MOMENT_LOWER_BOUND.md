# The sixth zeta moment lower bound and a fifth-cell pairing

Write
\[
 R(T)=\frac{9!}{a_3T(\log T)^9}\int_0^T|\zeta(1/2+it)|^6\,dt,
 \qquad a_3=\prod_p(1-p^{-1})^4(1+4p^{-1}+p^{-2}).
\]

**Theorem SixthMomentLowerBound.** Using Wang's unconditional
Proposition 7.1, the degree-19 rational certificate below gives
\[
                   \liminf_{T\to\infty}R(T)>41.8019420743949853186 .
\]
This improves the degree-17 value in [Wang v2, Lemma 7.2](sources/wang-sixth-moment-2612.15262v2.pdf)
by about \(0.00046256\). It uses the same arithmetic region.
The certificate is an internal computational proof with an imported
analytic theorem. Neither independent review nor priority is claimed.
The [five-slot calculation in §6](#6-a-numerical-gain-from-permuting-five-slots)
raises the bound to \(41.8019420766351201041\) with the same
matrices. The limit \(42\) remains open.

The [central-region analysis](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md)
bounds every value of Wang v2 (9) by \(42-6\pi/715\). It also gives
a strict gain over the exact \(C\) below by testing a nonpolynomial
direction near a different face, and a zero-shift criterion for 42.

There is a separate arithmetic opportunity. On a small part of the
fifth cell the remaining barrier in the marked test is \(AD=\sqrt T\).
Section 3 specifies the shifted sums for the full pairing and §4
reduces **strict further improvement** to a one-sided estimate for
one real weight and zero spectral shifts. The
[spread-face estimate](SIXTH_ZETA_MOMENT_FOURIER_ENERGY.md#9-a-nonzero-pairing-at-zero-shift)
proves that one-sided inequality. The full shifted row remains open.

## 1. Exact lower bound

The primary input is Qihang Wang, [arXiv:2612.15262v2](https://arxiv.org/pdf/2612.15262v2),
28 December 2026, Proposition 7.1, with the normalization of §1,
the profiles of §2.1 and Appendix B.3, and \(E_*\) of Proposition 6.1
and Appendix A.7. Its hypothesis is an exact identity for any finite
lists of real three-variable polynomials. Degree 17 is specific to
the subsequent example. We verify the hypothesis afresh.

For \(c,e\in\{0,1\}\) let \(v_{ce}\) list individual monomials
\(X^\alpha\) with \(\alpha_1\ge\alpha_2\ge\alpha_3\ge0\),
\(|\alpha|\le19-c,\ |\alpha|\equiv e\bmod2\), ordered by degree
then decreasing lexicographic order. The [witness](sixth_zeta_gram.json.xz)
is XZ-compressed JSON with common positive integer denominator `den`
and the four lower triangles `Z` of symmetric integer numerators
in order \(00,01,10,11\). Denote the rational matrices by \(A_{ce}\).
Their orders are \(148,166,148,126\).

**Lemma SixthMomentGramCertificate.** All four \(A_{ce}\) are
positive definite. For \(X'=(X_1,X_2,X_3),\ X''=(X_4,X_5,X_6)\),
\(S=\sum_{i=1}^3X_i\), the average over the \(6!\) permutations satisfies
\[
 \operatorname{Sym}\sum_{c,e}(4-S^2)^c
     v_{ce}(X')^\top A_{ce}v_{ce}(-X'')=1
                  \qquad\left(\sum_{i=1}^6X_i=0\right).
\]
Put \(H_{ce}=h_{v_{ce}(4\,\cdot\,-2)}\) entrywise and
\(W=9!\sum_{c,e}(4-(4r-6)^2)^c H_{ce}^\top A_{ce}H_{ce}\).
Then \(C=42-\int_{E_*}W\) satisfies
\[
        418019420743949853186<10^{19}C<418019420743949853187.
\]

**Proof by exact computation.** Run the [checker](verify_sixth_zeta_lower_bound.py)
from the repository root with CPython 3.12.3, standard library only.

```sh
python3 -I -B -S research/arithmetic/verify_sixth_zeta_lower_bound.py
python3 -I -B -S research/arithmetic/verify_sixth_zeta_lower_bound.py --reverse --exact
```

The following explains the finite reduction, including all regions
and normalization factors. The search is unnecessary for verification.

1. For a pivot \(d>0\), lower column \(v\) and remaining block \(B\)
   of order \(m\), recurse on \(B-\operatorname{round}(vv^\top/d)
   -\lceil m/2\rceil I\) in the integer numerator. The symmetric
   rounding error has absolute row sums at most \(m/2\), so positivity
   implies positivity of the actual Schur complement. All 588 pivots pass.
2. On the trace plane replace \(4-S^2\) by \(4+S\sum_{i=4}^6X_i\).
   Swapping triples preserves this expression and the sign
   \((-1)^{|\alpha|}\) is constant within a block. Thus we double
   off-diagonal entries. Subtract the denominator times the constant.
   Each sorted exponent represents a permutation **average**, including
   repetitions. For a unique largest part of \(a\), set \(b=a-e_1\),
   \(m=\#\{i:b_i=b_1\}\). Averaging \(X^b\sum X_i\) replaces
   \([a]\) by \(-\sum_{i>m}[b+e_i]/m\). All sorted terms decrease
   lexicographically at fixed degree. Every nonzero leading term permits
   this reduction until the residual is empty, through degree 38.
3. For \(P=4p-2\), \(p=(x,y,z)\), Wang (10) gives the profile of
   monomial \(\alpha\) as a sum over partitions \(\lambda=(i,j,k)\)
   of \(|\alpha|\). Put \(m=\alpha_1+\alpha_2,\ v=(k,j+1,i+2)\).
   The coefficient of \(\det[P_b^{v_a}]_{a,b=1}^3\) is
   \[
   \frac{\prod_b\alpha_b!}{64\prod_b v_b!}
        [1+\min(i,m-k)-\max(j,m-j,\alpha_1,\alpha_2)]_+ .
   \]
   The checker clears \(64\cdot22!\) and checks divisibility for
   every coefficient. For \(\alpha=0\) this gives the Vandermonde
   in \(P\) divided by 128. Expand the two determinants and insert
   \(4-(\sum P_i)^2\) for \(c=1\). The degree is at most 44.
   Reflection reverses and negates \(P\), multiplying a profile by
   \((-1)^{|\alpha|}\), so every block cost is invariant.
4. Use the inequalities of §2 with \(k>1/2\) replacing \(k>121/192\).
   Cut \(\sigma\) at \(67/490,1/7,1/4,347/1219,50/121,1\).
   In the five successive intervals impose \(dx\ge ak-b(2k-1)\)
   for \((a,b,d)\) equal respectively to
   \((67,236,127),(391,469,1576),(301,375,1202),(25,39,86),(0,0,1)\).
   Also \(x\le4k-2\) in the first two. These are precisely Appendix A.7
   with both additional faces. Each vertex of a full-dimensional
   bounded cell is the intersection of three independent supporting
   planes. Enumerate all such triples and retain feasible points.
   Deduplicate facets by their vertex sets. Cone from the first vertex
   over facets missing it, and on each such facet from its first vertex
   to edges missing that vertex. Intersections of distinct facets with
   two vertices give exactly the edges. This partitions each convex
   polytope up to null sets. The reverse order gives a second partition.
5. For tetrahedron vertices \(v_i\) in \(P\)-coordinates, the integral
   of \(P^\alpha\) in \(dP\) is
   \[
   |\det(v_1-v_0,v_2-v_0,v_3-v_0)|
   \frac{\prod_j\alpha_j!}{(|\alpha|+3)!}
   [t^\alpha]\prod_{i=0}^3(1-v_i\cdot t)^{-1}.
   \]
   Expand in barycentric coordinates and integrate the monomials
   to obtain this formula. Multiplying by the inverse of each linear
   factor successively determines coefficients from lower degrees.
   Undo all denominator scales and multiply by \(2\cdot9!/64\) for
   reflection, normalization and \(dp=dP/64\). Integrating the whole
   chamber without doubling gives exactly 42.

Both orders give the following losses, including reflection, truncated
downward. The final comparison uses the unrounded rationals.

| Cell | Loss |
|---|---:|
| 1 | 0.0000006195797140248 |
| 2 | 0.0005406913115349610 |
| 3 | 0.0003270571138232109 |
| 4 | 0.0012256067449275965 |
| 5 | 0.1959639508550148879 |

As a check on the comparison, Wang §8 reports \(0.19640722\)
in cell five, so this cell alone saves about \(0.00044327\).
The SHA-256 of the reduced ASCII fraction for \(C\) is
`c34ac4d64289d8952c76cbd7e740127dcd9d59f9bf30fba9c5ce82f593b3c11e`.
The checker rejects an indefinite matrix and a wrong constant identity
as negative controls. A separate internal calculation adapting Wang's
ancillary checkers also gave the five identical rational costs via
boundary integration, checked positive Gram residuals and eliminated
\(X_6\) directly. Only the standalone verification is needed. \(\square\)

**Proof of the theorem.** Factor each positive definite matrix as
\(B^\top B\). Take the real polynomial rows of \(Bv_{ce}\), combining
both parities for each \(c\). The lemma proves exactly Wang (8).
Linearity of the profile identifies Wang (9) with \(C\). Thus
\(\liminf R(T)\ge C\), proving the strict lower bound. \(\square\)

**Conditional payoff.** The checker also integrates the box (3) and
its reflection with these same matrices. It checks the answer twice,
using the polytope calculation and ordinary binomial expansion on a
rectangular box in \((P_1,P_1+P_2,P_3-P_1)\) of unit absolute
Jacobian. The resulting \(\int_{O\cup JO}W\) lies strictly between
\(4.0981751759\cdot10^{-9}\) and \(4.0981751760\cdot10^{-9}\).
This **additional** gain would follow from (7) by Wang §8. It is
excluded from the theorem's value.

**Search provenance.** Adapted [Wang's v2 source archive](https://arxiv.org/src/2612.15262v2),
`anc/search`, CPython 3.12.3, CVXOPT 1.3.3, three BLAS threads.
In `cone.precondition` add \(10^{-16}I\) to the metric before
Cholesky, solely for the search. Use `lowpack.solve` with degree 19,
floor \(10^{-10}\), 40 iterations. CVXOPT returned `unknown`.
In `recover.recover` accept that header, use 100 repair steps, power
0.47, margin \(10^{-5}\) times the minimum transformed eigenvalue,
up to 50 refinements with repairs allowed at indices 0 through 2.
After rational elimination apply the explicit move below. The floating
iterate and convergence play no role in the bound.

**A direction of improvement.** In zero-based indices decrease
\(A_{00}[2,0]\) and its transpose by \(t\), and \(A_{01}[0,0]\)
by \(2t\). We used \(t=1/125000000\) to obtain the retained witness.
This changes the identity by the permutation average of
\(2t(X_1X_4-X_1X_2)\), exactly zero even off the hyperplane. Write
\(H_\alpha=h_{(4\,\cdot\,-2)^\alpha}\). The increase in \(C\)
is \(tD\), with
\[
 D=2\cdot9!\int_{E_*}(h_1H_{110}+H_{100}^2)\,dp,\qquad
           0.05153278560395<D<0.05153278560396 .
\]
The same exact integration applied just to these two entries verifies
the interval. For a check, writing \(s_P=\sum P_i,\ m_2=\sum P_i^2\),
formula (10) of Wang gives \(H_{100}=s_Ph_1/3\) and
\(H_{110}=(3s_P^2-m_2)h_1/24\). The improvement therefore depends
only on the region and the step, independently of the starting matrices.
Whenever both affected blocks are positive definite and contain these
monomials, another sufficiently small positive step is possible by
openness. In particular no such interior witness is optimal. The
reported bound uses only the explicit step with verified final matrices.

## 2. Which boundary is active?

Use Wang's chamber \(\Omega=\{0<x<y<z<1\}\), reflection
\(J(x,y,z)=(1-z,1-y,1-x)\), and coordinates
\[
 r=x+y+z,\quad k=x+y,\quad \sigma=2-1/k,\quad \beta=x/k .
\]
By Appendix A.7 and Proposition 6.1, the **surviving** lower fifth cell,
up to null faces, is exactly
\[
 1<r<3/2,\quad k>121/192,\quad z-x<1/2,\quad
 3x+r>3/2,\quad 3z+r<9/2 \qquad(p\in\Omega).                 \tag{1}
\]
The other half is its reflection. The label \(k>121/192\) says
\(\sigma>50/121\). It does not specify the analytic obstruction.

In particular, \(k-x<z<x+1/2\) gives \(\beta>\sigma/4\).
The first of Wang's two extra faces and \(z<x+1/2\) also give
\(4x>1-k\), hence
\[
                    \beta>(1-\sigma)/4.                     \tag{2}
\]
At the left endpoint the latter floor is \(71/484\), whereas the
previous arithmetic cap \((25-39\sigma)/86\) ends at \(50/484\).
Merely continuing that line cannot reach the surviving points.

I checked the later caps omitted in Wang's Appendix A.7 against (2).
In [GeWu, Proposition 4.1 and §4.2](sources/gewu-sixth-moment-24867587.pdf),
the relevant pieces of \(f_E\) are
\((115-181\sigma)/364\) up to \(17/41\), then
\(1515/3116-69\sigma/76\) up to \(21/50\). The adjacent \(f_A\) ends
at \(409/1000\). The last §4.2 edge is
\((675-1233\sigma)/1492\) up to \(17/41\). The three applicable
lines decrease, each starts its relevant interval below \(0.12\),
and (2) is at least \(0.145\) throughout these intervals. Thus their
new direct strips in these coordinates miss (1). This check concerns
the displayed edges, with no assertion of optimality for that method.

Instead cross the **spread face**. Use the open box \(O\) in the
coordinates \((k,x,\delta)\) with \(p=(x,k-x,x+1/2-\delta)\),
\[
 \frac{121}{192}<k<\frac{631}{1000},\qquad
 \frac{145}{1000}<x<\frac{146}{1000},\qquad
                 0<\delta<\frac1{1000}.                      \tag{3}
\]
This change has absolute Jacobian one. Here \(0.644<z<0.646\),
\(0.484<y<0.486\), \(1.274<r<1.277\). In particular (1) holds,
\(z>k\) and \(r-1<k<r/2\) with room. The checker tests all eight
corners against the closed inequalities. The same strict margins
persist on the other side for small negative \(\delta\). Any thinner
fixed open interval inside (3) works too.

### The spectral ranges

Write [OKAF](sources/oneill-kirkby-sixth-moment.pdf) for O'Neill,
Kirkby, Astra and Fable. In their Theorem 39 and §5.5.7 put
\[
 X=T^r,\ H=X/T,\ Q=T^k,\ D=T^x,\ A=Q/H=T^{1-z},
 \quad N=Q^3/X,\quad K=Q\sqrt{A/N}=\sqrt T .
\]
These are dyadic sizes up to constant factors. In the theorem's
exponents \(h=(r-1)/r,\ s_0=k/r,\ t_0=x/r\), we have
\(0<h<1/2,\ \max(h,1/3)<s_0<1/2,\ t_0>0\). But
\[
 p_{\rm sp}=(1+h)/2-s_0-t_0=-\delta/r,\qquad
 AD=T^{1/2+\delta},\qquad
 \frac{D\sqrt{AN}}Q=T^\delta,\quad \frac K{AD}=T^{-\delta}.    \tag{4}
\]
Thus exactly the \(p_{\rm sp}>0\) hypothesis fails. Before absorbing
the exceptional spectrum, the cuspidal majorant relative to the target
contains \(T^\delta(1+T^{-2\theta\delta})\) even at the small
Möbius label \(\ell=1\), apart from small exponent losses.
The continuous term \(X^{(3s_0+h)/2-1}\) still saves a power.
Improving only \(\theta\) leaves the first term. An extra saving
\(T^{-\gamma}\), \(\gamma>\sup\delta\) on a compact subbox, in the
cuspidal majorant before the last summation would suffice there with
sufficiently small auxiliary exponents and \(\ell\)-cutoff. This
stronger dyadic objective is dispensable.

## 3. Exact arithmetic target for Lemma 2.1

Take a sequence \(\tau_n\) realizing the finite lower limit of \(R\)
(the infinite case needs no bound), \(0<\eta<1/4\), \(1\le j\le K_0\)
fixed, \(T=(1-\eta)2^{-j}\tau_n,\ L=\log T,\ s=1/2+it\).
Take any fixed nonnegative \(\Phi\in C_c^\infty((1,2))\) of positive
integral. Inner products are linear in the first factor, integrated
against \(\Phi(t/T)\,dt\) and divided by \(a_3TL^9\int\Phi\).
All limits below are on these selected scales. The choice of \(\Phi\)
and the scale parameters precedes the limit. Wang §§2.2, 5 and A.1
bound the normalized cubic norms by Hölder on the padded interval.
This uses no global sixth-moment upper bound.

For a real \(\psi\in C_c^\infty(O)\) put
\(\Psi(r,k,u)=\psi(u,k-u,r-k)\) with zero extension, and write
\(\lambda_n=\log n/L\). Use OKAF Definition 24 with
\[
 m=-\partial_u\Psi,\quad
 B(q;r)=\sum_{\ell de=q}\frac{\mu(\ell)}{\ell}
                 m(r,\lambda_q,\lambda_d),\qquad
 M_\psi(n)=L^2\sum_q\frac{c_q(n)}q B(q;\lambda_n),\qquad
 W_\psi=\sum_n M_\psi(n)n^{-s}.                                \tag{5}
\]
Here \(c_q\) is the Ramanujan sum. For a smooth compact symbol \(b\),
\(P_b=\sum b(\lambda_{n_1},\lambda_{n_2},\lambda_{n_3})(n_1n_2n_3)^{-s}\)
and \(h_b\) denotes Wang's Schur profile (§2.1).
Let \(V=(\partial_2-\partial_1)(\partial_3-\partial_1)(\partial_3-\partial_2)\).
Then \(h_{V\psi}=\psi\). In OKAF (19), differentiating
\(m(r,u+v,u)\) in \(u,v\) at fixed \(r\) gives precisely \(V\psi\),
since the initial negative mark derivative is \(\partial_2-\partial_1\).

### What is already available on this box

Although OKAF state their marked construction on the spread side,
the following steps of their proofs only use strict interior support
in \(1<r<2,\ r-1<k<r/2,\ 0<x<k/2\).

* **Gram matrix.** For some \(\epsilon>0\), \(T^{r-1+\epsilon}
  \le q\le T^{r/2-\epsilon}\) on the support. All fixed trace derivatives
  of \(B\) are \(O_\psi(\tau_3(q))\), where \(\tau_3=d_3\). Lemma 29
  applies. Before normalization the main is
  \(TL^5(\int\Phi)\int\sum_q\varphi(q) B_\psi(q;r)B_\xi(q;r)/q^2\,dr\).
  In Lemma 28 (24) the \(2\times2\) nonnegative table of total \(k\)
  with first margins \(u,v\) has free length
  \(\min(u,v,k-u,k-v)\). This equals the integral over \(0<w<k/2\)
  of the two indicators \(w<u,v<k-w\). Integrating either mark from
  \(w\) to \(k-w\) gives \(\Psi(r,k,w)\) or its counterpart. Thus
  \(\langle W_\psi,W_\xi\rangle_T\to\int_\Omega\psi\xi\), including
  the norm, by the bounded convergence in Proposition 30.
* **Cubic representative.** In Proposition 32 replace the marks
  \((q,d)\) by \((\ell q,\ell d)\) in the log arguments. For
  \(\ell\le T^\nu,\ 0<\nu<\epsilon/2\) the change is \(O(\nu)\)
  times the majorant \(D(q)=\sum_{\ell de=q}\ell^{-1/2}\).
  Above this cutoff use \(T^{-\nu/2}D(q)\) and the one-sided form
  of Lemma 29 since only the upper modulus cutoff survives.
  The bound \(\sum_{q\le T}D(q)^2/q\ll L^4\) follows from
  \(D(p)=2+p^{-1/2}, D(p^a)\ll a+1\). These errors have normalized
  limsup in norm \(O(\nu)\). The shifted mark inverts by (20)
  with Laplace multipliers \(L/\zeta(1+A/L)\to A\) on \(\Re A=1\)
  in each variable. Their polynomial bound from Wang A.1 and rapid
  transform decay give smooth convergence on the compact trace range
  after a common cutoff. Fourier inversion and the padded Hölder
  bound take this to convergence in norm, then \(\nu\downarrow0\).
  Hence \(\|W_\psi-P_{V\psi}\|_T=o(1)\). No spectral saving enters.

### What remains

For fixed \(u=(u_1,u_2,u_3)\in(i\mathbb R)^3\) set
\[
 b_u(n)=\sum_{n_1n_2n_3=n}\prod_i n_i^{-u_i/L}.
\]
Choose \(\rho\in C_c^\infty((1,3/2))\) equal to one near the trace
support of \(\psi\). For \(a,q\ge1,\ (a,q)=1\) set
\[
 F_{qa}(v)=\rho(\log v/L)B(q;\log v/L)\Phi(2\pi av/(qT)),\qquad
 E_u(-a,q;F)=\sum_n b_u(n)e(-an/q)F(n)-\mathcal P_u(q;F),
\]
where \(e(v)=e^{2\pi i v}\). With \(i,j,k'\) running over the three
choices of distinguished \(i\) and its two complements, let
\(b=(u_j-u_i)/L,\ c=(u_{k'}-u_i)/L\) in each term. OKAF (28) gives
\[
 \mathcal P_u(q;F)=\frac1q\sum_i
 \zeta(1+b)\zeta(1+c)
 \left(\sum_{\ell de=q}\mu(\ell)\ell^{-1-b-c}d^{-b}e^{-c}\right)
                 \int_0^\infty F(v)v^{-u_i/L}\,dv .             \tag{6}
\]
Here \(e^{-c}\) in the divisor sum means the factor indexed by the
integer \(e\). At collisions take the sum of residues on one contour
as in Lemma 34, including the full triple pole at zero.

**Proposition MarkedPairingCriterion.** A sufficient missing estimate
for adding \(O\cup JO\) to Wang's Lemma 2.1 is
\[
 \boxed{\quad \Sigma_\psi(u):=
 \sum_{q\ge1}\frac1q\sum_{\substack{a\ge1\\(a,q)=1}}
 E_u(-a,q;F_{qa})=o(TL^7).\quad}                              \tag{7}
\]
It suffices for each fixed real smooth compact \(\psi\) on \(O\) and
each distinct fixed imaginary triple, on the selected scales and
windows above. No uniformity as shifts coincide is required.

**Proof.** By Wang (1), the shifted source \(\prod_i\zeta(s+u_i/L)\)
can be cut to the coefficients \(b_u(n)\rho(\lambda_n)\) in its
pairing with (5). Indeed a common plateau through 10 gives the exact
coefficients on this trace range. Outside the cutoff the two log
indices are separated by a fixed gap, so rapid Fourier decay in
\(T\log(n/m)\) absorbs all polynomial losses in the finite sums.
For \(S_\alpha\) take \(u=-i\alpha\) and include
\(e^{-i\sum\alpha_j/2}\) as in Wang §2.3.

Poisson in the marked variable, OKAF Lemma 36, now gives the
unnormalized pairing as \(2\pi L^2\) times the sum in (7) **before**
polar subtraction, up to \(O(T^{1-\epsilon'})\) for some
\(\epsilon'>0\). Its proof uses (18), \(r<2\) with a margin and
\(b_u(n)\ll_\epsilon n^\epsilon\). The dyadic partition sums to one.
In Lemma 37 summation over \(a\) in the polar part uses
\(qT/v\gg T^\epsilon\). Möbius inversion and Poisson give the main
\(\varphi(q)T\int\Phi/(2\pi v)\), with error \(O(\tau(q))\)
by the sum-integral bound. The latter saves a power after summation
since \(qT/v\gg T^\epsilon\). After \(v=T^r\) and division by
\(a_3TL^9\int\Phi\), the two zetas divided by \(L^2\) supply
\(1/((u_j-u_i)(u_{k'}-u_i))\). Lemma 28 (23) supplies the remaining
\(L^4\) and the table integral. Integrating out the same free entry
as above leaves
\[
 \int \Psi(r,k,x)\int_x^{k-x}
    e^{-(u_j-u_i)v-(u_{k'}-u_i)(k-v)}\,dv\,dx\,dk .
\]
Multiply by \(e^{-ru_i}\), sum with the indicated denominators and
integrate in \(r\). Identity (30) gives
\[
 \left\langle\prod_i\zeta(s+u_i/L),W_\psi\right\rangle_T
  =\langle h_{\exp(-u\cdot a)},\psi\rangle+
          \frac{2\pi\Sigma_\psi(u)}{a_3TL^7\int\Phi}+o(1).      \tag{8}
\]
These uses of Lemmas 36–37 precede the invocation of Theorem 39
and have no \(p_{\rm sp}>0\) condition in their proofs.

Under (7), Wang §5.3 Fourier inversion now gives the mixed limit
for every fixed smooth first symbol. The bounded normalized norms
on the padded range dominate the Schwartz integral, with polynomial
bounds beyond that range. The collision planes have measure zero.
Using a smooth cutoff times the exponential also recovers repeated
shifts, by (1). Each existing real direct or reflected test has a
smooth cubic representative up to \(o(1)\) in norm by Wang A.5–6.
This supplies the cross terms with the old space. The antiunitary
\(A\mapsto e^{-6i\theta(t)}\overline A\) fixes \(S_\alpha\) and reflects
profiles by conjugation and \(J\). Applying it and reversing slots
supplies the other cross terms, including those between the two new
patches. Complex linear extension and density of compact smooth
profiles finish the proof. \(\square\)

A direct alternative for **any** compact patch in (1) is useful
where \(z\le k\) prevents the short-modulus proof of (5).
For a different marked pairing covering this range see
[LongMarkedPairing](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#4-a-marked-pairing-without-a-short-modulus-hypothesis). Put \(c=V\psi\),
\(F_\omega(v,w)=\int c(v,w,z)e^{\omega(1-z)}\,dz\) and
\(\mathbf s=(u_1,u_2,u_3,\omega)\in(i\mathbb R)^4\).
The required four-shift row pairs
\(\chi(1-s)\prod_{i=1}^4\zeta(s+\mathbf s_i/L)\) with the sum
\(\sum_{h,j} F_\omega(\lambda_h,\lambda_j)(hj)^{-\bar s}\)
as a **multiplier** in the window integral. Here
\(\zeta(s)=\chi(s)\zeta(1-s)\). Its normalized main is
\(\int F_\omega(v,w)S(\mathbf s;v,w)\,dv\,dw\), where
\[
 S=\sum_i\frac{e^{-\mathbf s_i}U_i(v)U_i(w)}
                    {\prod_{j\ne i}(\mathbf s_j-\mathbf s_i)},\qquad
 \mathcal L U_i(t)=\prod_{j\ne i}(t+\mathbf s_j)^{-1}
 \quad(\Re t>0).
\]
Use continuous extension at collisions. More explicitly, define
\(d_{\mathbf s/L}\) by the same convolution as \(b_u\) with four
factors. The outstanding sufficient estimate in this formulation is
\[
 \sum_{h,j\ge1}\frac{F_\omega(\lambda_h,\lambda_j)}{hj}\,
 S^\flat(hj)=o(TL^9),\quad
 S^\flat(q)=\sum_{n\ge1}d_{\mathbf s/L}(n)\Phi(2\pi n/(qT))
 \left[e(-n/q)-\frac{\mu(q/(n,q))}{\varphi(q/(n,q))}\right].  \tag{9}
\]
Indeed \(k<2r/3<1\), strictly on compact support. OKAF (15), (44)
and the proofs of Propositions 68 and 80 then give stationary phase
with error \(O(T^{\max k+\epsilon})\), the principal character in each
gcd class as displayed, the principal off-pole bound
\(O(T^{1/2+2\epsilon})\), and the stated polar main. The remaining
term is \(2\pi\) times the left side of (9). The arithmetic ranges of
Propositions 76 and 81 are **not** assumed to extend. Wang A.3–4
invert in \(\omega\), using rapid decay of the spatial seminorms of
\(F_\omega\) and six-factor Hölder on the **complete** integral
before taking limits. The limiting kernel identification only needs
\(k<1\). Thus fixed imaginary shifts suffice. This explains the
two different shifted sums, with (7) confined to the dominant patch.

## 4. A single real inequality suffices for a strict gain

**Proposition OneMarkedDirection.** Fix just one nonzero nonnegative
\(\psi\in C_c^\infty(O)\) and put
\[
 J_\psi=\int_\Omega h_1\psi>0,\quad N_\psi=\int_\Omega\psi^2,\qquad
 h_1=(y-x)(z-x)(z-y)/2 .
\]
For example, multiply the three functions
\(\exp(-1/((v-a)(b-v)))\) on their intervals \((a,b)\), extended
by zero, using slightly smaller closed subintervals of (3).
For one fixed \(0\le c<1\) suppose on every selected scale and
window of §3 that
\[
 \boxed{\quad \liminf_n\frac{2\pi\Re\Sigma_\psi(0)}
                               {a_3TL^7\int\Phi}
                       \ \ge -cJ_\psi .\quad}                  \tag{10}
\]
Then the exact certificate value in §1 increases by at least
\[
            9!\,\epsilon_0(1-c)^2J_\psi^2/N_\psi>0,           \tag{11}
\]
where one may take
\(\epsilon_0=1/(2(A_{00}^{-1})_{00})\) in the constant coordinate
of the positive definite unweighted even block. This is a sufficient
condition for one direction. It does not assert an enlargement of
the entire test space.

**Proof.** First (8) holds at \(u=0\) as an identity with remainder.
Only the polar calculation at collisions needs care. The normalized
polar sums are holomorphic in \(u\) by the common contour in Lemma 34.
They are locally bounded near zero. Indeed use three concentric
circles of distinct small radii in the three coordinates. On their
product both zetas in each term are \(O(L)\) and the two divisor
weights are bounded by constants times
\(D_0(q)=\sum_{\ell de=q}\ell^{-1}\), since \(q\le T\).
In (6) the \(a\)-sum has \(O(qT/v)\) terms on support, and
\(\int dv/v=O(L)\) there. Thus including \(2\pi L^2\) the bound
is \(O(TL^5\sum_{q\le T}D_0(q)^2/q)=O(TL^9)\), by the bound
for \(D\) in §3. Cauchy's formula gives equicontinuity on a smaller
polydisc. Approach zero with distinct imaginary triples in the
polar limit, whose profile is continuous by its defining integral.
Poisson and trace separation already apply at zero. This argument
does not continue any hypothetical error estimate.

Use Wang (3), (5) and Proposition 6.1 with the real symmetric form
\[
 B_T(g,f)=K_T(g,f)+9!\int_{E_*} h_g h_f ,
 \qquad K_T(g,f)=9!\left(\Re\langle P_g,P_f\rangle_T-
                             \int_\Omega h_gh_f\right)+o(1).
\]
Its diagonal has nonnegative lower limit on each fixed real test.
For \(f=V\psi\) the model terms cancel against each other because
\(h_f=\psi\) is supported in \(E_*\). By §3,
\(B_T(f,f)=9!N_\psi+o(1)\). For Wang's common cutoff \(G_3\),
\(P_{G_3}=\zeta^3+o(1)\) in norm, so (8) and (10) imply
\(\liminf B_T(G_3,f)\ge9!(1-c)J_\psi\).
Apply positivity to \(G_3-tf\) with the fixed positive
\(t=(1-c)J_\psi/N_\psi\). Expanding gives
\[
       \liminf B_T(G_3,G_3)\ge9!(1-c)^2J_\psi^2/N_\psi .
\]
Split \(A_{00}=\epsilon_0 e_0e_0^\top+
(A_{00}-\epsilon_0 e_0e_0^\top)\). Conjugating by \(A_{00}^{-1/2}\)
shows the remainder is positive definite. In Wang's proof of
Proposition 7.1 use the improved diagonal for the separated constant
row and (7) of **Wang** for every other row. The total identity
and model cost are unchanged. This gives (11) locally. Its constant
is independent of the window and of \(\eta,j,K_0\), so summing the
fixed windows and taking the limits in Wang §3 preserves it.
\(\square\)

The stronger (7) would remove the full patch and its reflection by
Wang §8 and give the computable integral in §1. This comparison
holds with the matrices fixed, independently of further algebraic
optimization. The weaker (10) uses \(b_0=d_3\) and allows a signed
error of the same order as the main term. By
[SpreadPairing](SIXTH_ZETA_MOMENT_FOURIER_ENERGY.md#9-a-nonzero-pairing-at-zero-shift),
(10) holds for a fixed thin nonnegative mark in (3) with \(c=1/2\).
This uses the imported RH theorem and a weighted shifted moment
estimate. The stronger (7) remains open.

## 5. Relation to the November remainder

The [averaged divisor reduction](SIXTH_ZETA_MOMENT_AVERAGED_DIVISOR_REMAINDER.md)
(SM.6, SM.13–15) asks for
\[
 2\sum_{M,N}\frac T{\sqrt{MN}}\sum_{h\ne0}
       (A_h-\mathcal M_h)[F_{M,N}]=o(TL^9).
\]
It uses the actual gamma and time weights, two ordinary ternary
divisor functions, a separate diagonal and a double residue.
For comparison, **before** Poisson the cut pairing of §3 is exactly
\[
 T\sum_{n,m\ge1}\frac{b_u(n)\rho(\lambda_n)M_\psi(m)}{\sqrt{nm}}\,
       \widehat\Phi(T\log(n/m)),\qquad
 \widehat\Phi(v)=\int\Phi(w)e^{-ivw}\,dw .
\]
Set \(n=m+h\). For \(m\asymp X=T^r\) the same integration by parts
as in SM.10 restricts to \(|h|\ll (X/T)T^\nu\) for any fixed
\(\nu>0\), with arbitrarily small polynomial tail by taking enough
derivatives. On (3) the natural length is between \(T^{0.274}\)
and \(T^{0.277}\). This time \(h=0\) is retained, one coefficient
is a Ramanujan sum with a differentiated divisor mark, and the
main to subtract is \(2\pi L^2\sum_{q,a}q^{-1}\mathcal P_u(q;F_{qa})\)
over coprime pairs. The resulting signed remainder is
\(2\pi L^2\Sigma_\psi(u)+O(T^{1-\epsilon'})\).

Thus the signed summation and shift localization carry over. Even
at zero shift parameters SM.15 does not furnish a localized estimate
with this new second coefficient or its polar functional. A single
signed sum does not control its reweightings by termwise comparison.
The estimate (10) for one direction does not control (7) for all
marks or the upper bound needed for the full asymptotic.

## 6. A numerical gain from permuting five slots

**Theorem FiveSlotGain.**
With the exact certificate \(C=C_{19}\)
of §1, the permutation and projection estimates of Wang v2 give
\[
  \liminf R(T)\ \ge\ C+2\lambda J^2/N
       \ >\ 41.8019420766351201041,\qquad
                  \lambda=11/10^8 .                            \tag{12}
\]
Here \(J,N\) are the integrals in (14) below. This argument uses
no shifted upper bound. It fixes one of the six slots and averages
the other five. The resulting signed test has zero mixed defect
with the constant and a nonzero model pairing **on the residual
region**. It uses parts of all five cells. The separate
[spread-face result](SIXTH_ZETA_MOMENT_FOURIER_ENERGY.md#9-a-nonzero-pairing-at-zero-shift)
provides nonnegative compact tests entirely in cell five.

### An exact cancellation at zero shift

Use \(B_T\) as in §4 and write the six slots as \((u,1-v)\).
Take a real smooth \(\ell\) compact in \((1/12,1/6)\) and put
\[
 f(u)=G_3(u)\ell(u_1)(6+3u_1-5r),\qquad r=\sum u_i,\qquad
 f^*(u)=f(1-u).
\]
In \(K_T(f,G_3)\) fix \(u_1=t\) and average the five other slots.
With the common plateau, \(u_2+u_3\) is replaced by two fifths
of the remaining sum. Thus the factor \(6+3t-5r\) becomes
\(-2(\sum_{i=1}^6 s_i-3)\) for slots \(s\). By Wang (2),
\[
 K_T(f,G_3)=o(1),\qquad
 K_T(f,f)=K_T(f,f^*)+o(1)=o(1).                                \tag{13}
\]
For the self-pairing there are slots below \(1/6\) and above
\(5/6\), violating Wang (6). In the cross term two slots are
below \(1/6\), forcing every other slot below \(2/3\), impossible
at total 3. Reflection gives the remaining equalities.

Compute the residual profile as \(\ell\) increases smoothly to the
indicator of the interval. For \(p=(x,y,z)\in E_*\) a contribution
requires \(x<1/6\). Then \(r\le3x+1<3/2\) by the spread bound,
\(x\ge1/12\) by \(3x+r\ge3/2\), and \(y>1/2-x>1/6\)
since \(k>1/2\). For \(x<t<y\), \(u_1=t\), the integral of
\(\kappa(p;u)\) in \(u_2\) is \((t-x)(z-y)\). Indeed the kernel
is the length in \(v\in[y,z]\) with
\(x\le t+u_2-v\le t\). The lower endpoint in Wang §2.1 reduces
to \(\max(y,u_2)\). Equivalently \(v+x-t\le u_2\le v\),
which also keeps \(u_3\) in the cube. Integrate first in \(u_2\).
Consequently \(h_f\) on \(E_*\) tends in \(L^2\) by dominated
convergence to
\[
 \begin{split}
 H(p)&=(z-y)(1/6-x)_+^2\left((6+3x-5r)/2+1/6-x\right),\\
 J&=9!\int_{E_*} h_1 H,\qquad N=9!\int_{E_*} H^2.
 \end{split}                                                    \tag{14}
\]
The two residual profiles \(h_f,h_{f^*}\) are disjoint by trace
and related by chamber reflection. Apply positivity to
\(G_3-(J/N)(f+f^*)\) with each smooth cutoff fixed.
By (13), taking the height lower limit **before** the cutoff limit
gives
\[
                    \liminf B_T(G_3,G_3)\ge 2J^2/N .           \tag{15}
\]
There is no assertion about substituting a discontinuous symbol
in a finite-height estimate.

### Giving the constant row a verified weight

Let \(S=4r-6\), \(v=(1,S^2,S^4,S^6)^\top\). In the basis of
\(A_{00}\) let \(F_{\alpha i}\) be zero unless \(|\alpha|=2i\),
\(0\le i\le3\), and otherwise equal to
\(\#\operatorname{Orb}(\alpha)(2i)!/\prod\alpha_j!\).
Thus \(F^\top v_{00}\) equals \(v\) after symmetrization in the
three slots, which changes neither cubic, profile nor defect.
Use the integer matrix
\[
 M=\begin{pmatrix}
 107992&-193764&84008&-10821\\
 -193764&419194&-203084&29953\\
 84008&-203084&104611&-16195\\
 -10821&29953&-16195&2661
 \end{pmatrix}.
\]
The checker verifies
\[
 M>0,\quad A_{00}-10^{-11}FMF^\top>0,\qquad
               P(S)=10^{-11}v^\top Mv>\lambda\quad(|S|\le2).
\]
In the sum of residual diagonals in Wang's proof, the extracted
block contributes \(B_T(G_3,P(S)G_3)+o(1)\). This follows by the
trace relation on the physical defect and preservation of trace
by the profile. Its lower limit is at least \(\lambda\) times
(15). Use a smooth square root of \(P-\lambda\) near \([-2,2]\),
extend smoothly with a cutoff and use positivity. The extension
is irrelevant by Wang (6) and \(1\le r\le2\) on \(E_*\).
Every remaining row keeps its original inequality. The full
permutation identity and cost \(42-C\) are unchanged, so (15)
gives (12) locally and Wang §3 gives it globally.

The remainder is positive definite. One may therefore apply the
two reflected spread tests to its rows as in
[(F33)–(F34)](SIXTH_ZETA_MOMENT_FOURIER_ENERGY.md#what-the-permutations-recover).
This yields a further strict gain with the additional inputs of
that proof. No part of this further gain is included in the decimal
in (12).

### Exact calculation

Both commands in §1 also verify the new inequalities. The search
rounded \(0.9\cdot10^{11}(F^\top A_{00}^{-1}F)^{-1}\) entrywise
after numerical solution. Only the displayed integers enter the
proof. The same integer positivity test as in §1 applies to \(M\)
and to the cleared remainder. In \(t=S^2\) the polynomial has degree
six. On each \(t=(a+u)/2,\ a=0,\ldots,7,\ 0\le u\le1\), convert
its power coefficients \(p_r\) in \(u\) to Bernstein coefficients
\(\sum_{r\le j}p_r\binom jr/\binom6r\). All exceed \(\lambda\),
so their convex combination does too.

For (14) clip each of the five lower cells by \(6x\le1\) and use
the two vertex orders of §1. In \(P_i=4p_i-2\),
\[
 13824 H=(P_3-P_2)(4+3P_1)^2(-8-12P_1-15P_2-15P_3)
\]
on the clipped cells. Integrate this product against \(128h_1\)
and against itself, restoring the denominators, \(9!\) and the
Jacobian \(1/64\). Both orders give
\(J=0.0000580534917237590\ldots,\ N=0.0000003309826458147\ldots\)
and \(22401347855<10^{19}(2\lambda J^2/N)<22401347856\).
Together with §1 this proves the displayed strict decimal bound.
These are internal rational checks of the finite part only.
\(\square\)
