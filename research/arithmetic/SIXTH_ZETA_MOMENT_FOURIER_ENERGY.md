# Rational Fourier tests for the sixth moment

There are two different ways a second projection can fail. The auxiliary
vector can have positive norm and almost no correlation with the source.
Or its norm can go to zero with precisely the part of the source one
wants to detect. The following tests vary the **numerator**
of a reduced fraction.

* The moving Fourier square (F1) keeps the variation across the whole
  approximate functional equation, including the transition at
  \(X=T^{3/2}\). The rational packets (F5) use the logarithmic phase.
* For almost every fixed \(\beta\), weighting a central mark by
  \(e(\beta a^2)\) gives positive limiting test norm but **zero**
  limiting projection energy, even against the full zeta cube.
  On (C10) the exceptional set for the linear phase \(e(\beta a)\)
  has Hausdorff dimension at most \(1/21\).
* At \(\beta=1/2\), the second projection detects at least **one ninth**
  of the physical energy of the corresponding central cubic. This
  relative bound allows zero. Section 5 separates the denominator
  contribution from the genuinely centered numerator modes.
* For the full family (C13) the centered lower comparison (F16)
  sufficient for 42 remains **open**. Section 7 follows the determinant
  through a prime average with the phase rotation retained.
* On the [open box (F22)](#8-positive-energy-inside-the-omitted-fifth-cell)
  inside Wang's omitted fifth cell, the different-numerator sum tends
  to zero. The physical central cubic recovers its entire predicted
  mass **after** the known projection. This also gives a strictly
  positive average gain for shifted zeta products arbitrarily close
  to zero shift. The pointwise pairing on (F22) remains open.
* [Section 9](#9-a-nonzero-pairing-at-zero-shift) gives a positive
  **zero-shift** pairing on two other fifth-cell boxes, including
  one with overlapping fractions. It uses a weighted shifted upper
  bound under the imported RH theorem. The integrated gain has order
  \(\delta^3\) and the two reflected directions add. Section 10 gives
  a separate regrouping on bounded-moment subsequences without RH.
  The [numerical lower bound](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#6-a-numerical-gain-from-permuting-five-slots)
  uses a different permutation identity.

## 1. The moving Fourier square

Use \(e(u)=\exp(2\pi i u)\), \(L=\log T\), \(s=1/2+it\), a nonzero real
\(w\in C_c^\infty((1,2))\), \(\Phi=w^2\), \(I_\Phi=\int\Phi\).
Set
\[
 F(b)=\frac{1}{2\sqrt\pi}\int_b^\infty e^{-y^2/4}\,dy,\quad
 J=\sqrt F,\quad b_t(v)=\log\frac{(2\pi)^3v^2}{t^3}.
\]
In particular \(F(0)=1/2\). Write \(I(T;\Phi)\) for the integral
in [SM.2](SIXTH_ZETA_MOMENT_AVERAGED_DIVISOR_REMAINDER.md#1-the-moment-and-the-classical-reduction).

**Theorem MovingFourierSquare.**
For every fixed \(\nu>0\),
\[
 \begin{split}
 A_T(\theta)&=\sum_{n\ge1}d_3(n)w(2\pi n\theta/T)
                  J\big(\log(1/(n\theta^3))\big)e(-n\theta),\\
 I(T;\Phi)&=4\pi\int_0^\infty |A_T(\theta)|^2\,d\theta
                     +O_{w,\nu}(T^{-1/2+\nu})
 \end{split}\tag{F1}
\]
and
\[
 I(T;\Phi)=2\int\Phi(t/T)\left|\sum_n d_3(n)n^{-s}J(b_t(n))\right|^2dt
                     +O_{w,\nu}(T^{-1/2+\nu}).                \tag{F2}
\]
The two squares are global. The terms with \(n\asymp X\) live at
\(\theta\asymp T/X=1/H\), including \(H=X^{1/3}\) when \(X=T^{3/2}\).
We keep every cross term. The positive half-line avoids folding
the weights at small \(n\).

**Proof.** Start with [Ng v3, Proposition 2.1, (2.3)–(2.6)](sources/ng-sixth-moment-1610.04977v3.pdf)
at zero shifts with \(G(z)=e^{z^2}\), as in SM.3–4. For \(t\asymp T\)
and each fixed \(j,B\ge0\),
\[
 (t\partial_t)^j\big[V_t(\pi^3mn)-F(b_t(\sqrt{mn}))\big]
       \ll_{j,B} T^{-2}(1+mn/T^3)^{-B}.                       \tag{F3}
\]
Indeed \(F(b)\) is the inverse Mellin integral of
\(e^{z^2-bz}/z\) on a positive vertical line, by differentiation and
the limit at \(+\infty\). Use \(\Re z=-1/4\) for \(mn\le T^3\)
and \(B+1\) otherwise. The residues at zero agree, and the gamma poles
are to the left of the first line. For \(|\Im z|\le L^2\), set
\(v_\pm=1/4\pm it/2\), \(h=z/2\). Stirling expansion gives
\[
 \Gamma(v_\pm+h)/\Gamma(v_\pm)
   =v_\pm^h(1+h(h-1)/(2v_\pm)+O_B((1+|z|)^6 T^{-2})).
\]
This follows by Taylor expansion of log gamma in a fixed sector.
The errors after removal of \(v_\pm^h\) have the same order under
fixed scaled derivatives, by Cauchy on discs of radius \(cT\) in
the \(t\) variable with small fixed \(c\). Now
\(v_+^{-1}+v_-^{-1}=O(T^{-2})\) and \(v_+v_-=(t/2)^2+1/16\),
also with the corresponding derivative bounds. Thus after cubing,
the quotient by \((t/2)^{3z}\) differs from 1 by
\(O_B((1+|z|)^C T^{-2})\). Differentiating the extracted factor
only costs polynomials in \(z\) after scaling. On the tails, Stirling
away from bounded arguments and smoothness on the remaining compact
sets give polynomial bounds in \(T+|\Im z|\) times an exponential
of modulus at most one by
\(|t+\Im z|+|t-\Im z|\ge2t\). This holds for fixed derivatives too.
The Gaussian pays all these losses, proving (F3).

In a cross term write \(d=\log(m/n)\), \(b=b_t(\sqrt{mn})\).
The amplitude product in (F2) is \(J(b+d)J(b-d)\).
For (F1) put \(t=2\pi\sqrt{mn}\,\theta\). The Jacobian restores
the factor \(2/\sqrt{mn}\), the phase is
\(\exp(-it\,2\sinh(d/2))\), and the amplitude is
\[
 w(te^{d/2}/T)w(te^{-d/2}/T)\,J(b-d/2)J(b+d/2).
\]
In both formulas the amplitude including the window differs from
\(\Phi(t/T)F(b)\) by \(O_B(d^2(1+mn/T^3)^{-B})\) for \(|d|\le1\),
also after fixed scaled derivatives. The first derivatives in \(d\)
cancel. All derivatives of \(J\) are bounded and decay faster than
any exponential at \(+\infty\), by the Gaussian tail estimate
\(F(b)\asymp e^{-b^2/4}/(1+b)\) for \(b\ge0\) and differentiation.
The phase replacement costs \(O(T|d|^3)\).

Outside \(mn\le T^{3+2\delta}\) one can save arbitrary powers by taking
\(B\) large. For \(|d|>T^{-1+\delta}\) integrate each phase separately
by parts. The Fourier square has comparable endpoints on support.
For (F2), even at noncomparable endpoints, \(\max(m^2,n^2)\ge mn\)
supplies the required decay. The logarithmic phase has frequency \(|d|\). The derivative bounds above
pay arbitrarily many integrations. For the remaining pairs
\(m,n\asymp X\), the absolute weight including the integral,
summed before the errors, is
\(\ll T^{o(1)}(T+XT^\delta)\) by the divisor bound and integer counting.
Multiply by \(O(T^{-2+3\delta})\) and sum over
\(X\ll T^{3/2+\delta}\) dyadically, choosing \(\delta\) sufficiently
small in terms of \(\nu\). The same tails justify the expansions by
absolute convergence for fixed \(T\). This proves both formulas.
\(\square\)

On a fixed compact trace interval below \(3/2\),
\(J(b_t(n))=1+O_A(T^{-A})\) for every \(A\). This simplification is
**unavailable** in the transition. A test of the direct square pairs
with the direct polynomial in (F2). One must separately justify any
pairing with \(\zeta^3\).

## 2. The projection and the denominator range

[Harper and Soundararajan, (7)–(13), Propositions 2–3 and §5](sources/harper-soundararajan-1602.01984v1.pdf)
compare an exponential sum with a smooth short divisor sum. Their
Proposition 3 assumes \(KQ_0\le R\le\sqrt N\) and coefficients of size
\(O_\epsilon(N^\epsilon)\). It uses disjoint intervals about reduced
fractions and combines the numerators at a denominator into a Ramanujan
sum. Their Theorem 2 concerns variance over progression moduli up to
\(Q\) for \(N^{1/2+\delta}\le Q\le N\). Neither the full minor-arc integral nor the
complete set of numerators is available here.

Use [Wang v2, §§2–3 and Appendix A](sources/wang-sixth-moment-2612.15262v2.pdf)
on each of his selected scales \(T=(1-\eta)2^{-j}\tau_n\), where
\(\tau_n\) realizes a finite lower limit. The infinite case already
gives the lower bound. Keep \(\eta,j,w\) fixed. Write
\[
 D_T=a_3TL^9 I_\Phi,\qquad
 \langle f,g\rangle_T=D_T^{-1}\int \Phi(t/T) f(t)\overline{g(t)}\,dt .
\]
Let \(\Pi_T\) project orthogonally onto any fixed finite list of Wang's
known tests with linearly independent limiting profiles in \(U\).
We may take their smooth cubic representatives \(P_b\) by Appendix A.6.
These are the sums over \(n_1,n_2,n_3\) with weight
\(b(\lambda_{n_1},\lambda_{n_2},\lambda_{n_3})(n_1n_2n_3)^{-s}\),
where \(\lambda_v=\log v/L\). Exhaustion always means taking the height
limit first and then an increasing list dense in \(L^2(U)\).
There is no uniform assertion for ill-conditioned growing lists.

For a new vector \(Y\) and a source \(S\) use the exact second projection
\[
 Y^\perp=(1-\Pi_T)Y,\qquad
 g_T(S,Y)=\frac{|\langle S,Y^\perp\rangle_T|^2}{\|Y^\perp\|_T^2},
 \qquad g_T(S,Y)=0\ \text{if }Y^\perp=0 .                    \tag{F4}
\]
Its energy adds to \(\|\Pi_T S\|_T^2\). Centering a weight over
numerators does not implement \(1-\Pi_T\).

Put \(r=x+y+z,\ k=x+y\) and first take \(0\ne\psi\) real and smooth
with compact support in
\[
 \mathcal D=\{1/3<x<y<z<2/3,\quad 1<r<3/2\}.
\]
Use the [mark (C7)](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#4-a-marked-pairing-without-a-short-modulus-hypothesis)
\[
 \begin{split}
 B(q;r)&=\sum_{de=q}\frac{\varphi(d)}d m(r,\lambda_q,\lambda_d),\\
 m(r,k,u)&=-\partial_u\psi(u,k-u,r-k),\qquad
 V=(\partial_2-\partial_1)(\partial_3-\partial_1)(\partial_3-\partial_2),\\
 C_T&=P_{V\psi}.
 \end{split}
\]
Then \(h_{V\psi}=\psi\) by (C3), and \(\|\Pi_T C_T\|_T=o(1)\)
by Wang Lemma 2.1, Fourier inversion as in Proposition 3.1 and
\(\mathcal D\cap U=\varnothing\). This is why \(C_T\) is the diagnostic
source. The [deletion model](SIXTH_ZETA_MOMENT_POSITIVITY.md#3-what-the-support-and-projection-tests-allow)
assigns it norm zero. A projection of \(\zeta^3\) outside \(U\) could
instead be measuring retained shapes.

Use the following packets, with \(a\in\mathbb Z\), \(q\ge1\),
\((a,q)=1\), and no reduction of \(a\) modulo \(q\),
\[
 B_{a,q}(t)=\frac{L^2}q\int_0^\infty
      v^{-s}B(q;\lambda_v)J(b_t(v))e(av/q)\,dv,\qquad
 Y[c]=\sum_{q,a} c(a,q) B_{a,q}.                              \tag{F5}
\]
Poisson summation in each residue class gives
\[
 Y[1]= L^2\sum_n n^{-s}J(b_t(n))\sum_q c_q(n)B(q;\lambda_n)/q .
\]
Thus \(\|Y[1]-C_T\|_T=o(1)\) by (C7)–(C9) and the compact trace margin.
The exact time phase in the pairing with \(\zeta^3\) is obtained by
using Wang (1) with its common cutoff. For the direct source from
(F2) the integrand of its pairing with a packet includes
\((n/v)^{-it}J(b_t(n))J(b_t(v))e(-av/q)\).
On our compact trace supports the two mixed pairings agree up to
arbitrary power errors for bounded \(c\). Indeed outside a
slightly larger trace cutoff in \(n\), \(|\log(n/v)|\gg L\), and inside
it both coefficients including the gamma factors are \(d_3(n)\) up to
rapid errors. Integrate in \(t\) first after truncating the packet
tails as below. This does not identify the two source norms.

On \(v\asymp X,\ q\asymp Q\) the effective numerators are
\(a\asymp A=QT/X\). Here \(A=T^{1-z+o(1)}\), \(Q=T^{k+o(1)}\).
Every compact middle-third patch has \(k>z\), so \(Q^2/X\) grows
by a power. This reverses the spacing inequality in
[O'Neill, Kirkby, Astra and Fable (OKAF), Lemma 29](sources/oneill-kirkby-sixth-moment.pdf).
Their Theorem 39 also requires the positive spread margin, absent
here. Even retaining only \(1/X\)-separated fractions would leave
\(O(T)\) of them on a dyad. A pole of size \(O_\epsilon(T^\epsilon X/Q)\)
per fraction as in OKAF Lemma 34 gives at most
\(O_\epsilon(T^{1+\epsilon}X/Q^2)\) for the sum of squared polar
amplitudes after division of each amplitude by \(\sqrt X\).
Turning this into an upper bound on a projection would also require
a lower Gram bound. The following experiment keeps the overlaps.

## 3. Generic numerator phases

**Theorem QuadraticNumerators.**
Write \(Y_\beta=Y[e(\beta a^2)]\). For almost every \(\beta\in[0,1]\)
on the selected scales,
\[
 \|Y_\beta^\perp\|_T^2\longrightarrow\int_{\mathcal D}\psi^2,\qquad
 g_T(S,Y_\beta)\longrightarrow0                                \tag{F6}
\]
for \(S=C_T,\ \zeta^3\), or the direct polynomial of (F2). One null
set suffices for a fixed countable exhaustion of the old space.
This holds also for \(\psi\) crossing \(r=3/2\), compact in
\(1/3<x<y<z<2/3,\ k<1\), provided its restriction to \(\mathcal D\)
is nonzero. Use (F5) as written in this case, without identifying
\(Y[1]\) with an unweighted cubic.

**Proof.** In this section use ordinary \(L^2(dt)\) after inserting
\(w(t/T)\) into each vector. Write \(b_{a,q}=w B_{a,q}\),
\(b_a=\sum_q b_{a,q}\), and \(k_0=\max_{\operatorname{supp}\psi} k<1\).
We give bounds also for one derivative in \(\log T\) at fixed \(t\).
Constants can depend on fixed supports. All \(T^{o(1)}\) bounds allow
any fixed positive exponent.

First, the packet in (F5) is negligible unless \(a>0\) and
\(v_0=tq/(2\pi a)\) lies within a constant factor of the support.
On dyadic pieces outside this range repeated integration by parts
in \(v/X\) gains arbitrary powers of \((T+|a|X/q)^{-1}\), summable
over all omitted indices. Inside it, the leading term of \(b_{a,q}\) is
\[
 e^{i(t-t\log(t/(2\pi))+\pi/4)}(a/q)^{it}
 \frac{L^2}{\sqrt{aq}} w(t/T) B(q;\lambda_{v_0})J(b_t(v_0)).    \tag{F7}
\]
After extracting both phases the error and its fixed scaled time
derivatives are \(O(T^{-1+o(1)}/\sqrt{aq})\). Indeed substitute
\(v=v_0 y\), with residual phase \(t(y-1-\log y)\).
On a fixed neighborhood of 1 the smooth coordinate
\(\operatorname{sgn}(y-1)\sqrt{2(y-1-\log y)}\) has derivative 1
at 1. Fourier inversion against the Gaussian oscillatory integral
gives the leading factor \((2\pi/t)^{1/2}e^{i\pi/4}\) with a
relative-order \(O(1/t)\) remainder in smooth seminorms, by bounding
\(|e^{-i\xi^2/(2t)}-1|\le\xi^2/(2t)\). Differentiating the latter
multiplier costs only polynomial moments of the rapidly decreasing
transform. Away from 1 use integration by parts to any order, including
after differentiation. All required amplitude seminorms are
\(T^{o(1)}\) by the divisor bound and §1. The derivative in \(\log T\)
does not hit the phases. One can use smooth dyadic cutoffs throughout.

For a fixed \(a\), distinct \(q,q'\) have
\(T|\log(q/q')|\gg T^{1-k_0}\). Integration by parts in \(t/T\)
makes every such cross term negligible. Squaring (F7) therefore gives
\[
 \begin{split}
 \sum_a\|b_a\|_2^2
  &= L^4\int \Phi(t/T)\sum_q\frac1q
          \sum_{a\ge1,(a,q)=1}
           \frac{|B(q;\lambda_{v_0})|^2 F(b_t(v_0))}a\,dt+o(T)\\
  &= L^5\int \Phi(t/T)\int
       \sum_q\frac{\varphi(q)}{q^2}|B(q;r)|^2
                  F(b_t(T^r))\,dr\,dt+o(T).
 \end{split}\tag{F8}
\]
For the last equality Möbius inversion and the sum-integral error
bounded by total variation cost \(T^{o(1)}/A\) in the inner sum
on a dyad, with \(A\gg T^{1/3}\). Use \(da/a=-L\,dr\).
The leading square before taking a limit is \(O(T^{1+o(1)})\),
so the stationary phase remainder also fits in \(o(T)\).

For fixed \(r\), the \(q\)-sum without \(F\), divided by \(L^4\),
tends to \(a_3\int|\psi(x,k-x,r-k)|^2\,dx\,dk\) and is bounded
uniformly. Here one needs only OKAF Lemma 28 (24), independent of the
spacing hypothesis of Lemma 29. Indeed in (C7) write
\(d=\ell d'\) using \(\varphi(d)/d=\sum_{\ell\mid d}\mu(\ell)/\ell\).
Replacing \(\lambda_{\ell d'}\) by \(\lambda_{d'}\) costs
\(O(L^{-1}\sum_{\ell d'e=q}\ell^{-1/2})\).
The harmonic square sum of the majorant without \(L^{-1}\) up to
\(T\) is \(O(L^4)\) by the Euler product with first prime coefficient
\((2+p^{-1/2})^2\). In (24) the two margins \(u,v\) of the table
of total \(k\) have free length
\(\int_0^{k/2}1_{x<u,v<k-x}\,dx\). Integrating either derivative
mark over \((x,k-x)\) gives \(\psi(x,k-x,r-k)\) by ordering.
This proves the stated limit as in OKAF Proposition 30. After
\(t=T\tau\), the multiplier \(F\) tends to \(1_{r<3/2}\) off a
null plane. Dominated convergence gives
\(\sum_a\|b_a\|_2^2/D_T\to\int_{\mathcal D}\psi^2\).

Next, for arbitrary scalars \(u_a\),
\[
 \Big\|\sum_a u_a b_a\Big\|_2^2
           \ll T^{k_0+o(1)}\sum_a |u_a|^2 .                  \tag{F9}
\]
To see this, work first on a dyad \(X,Q\). The absolute Gram
entries of the individual packets are bounded by
\[
 T^{o(1)}\frac X{Q^2}(1+X|a/q-a'/q'|)^{-3}
\]
by (F7) and time integration by parts. The fractions are distinct
and spaced by at least \(1/(4Q^2)\) for \(q\in[Q,2Q]\).
The row sum is \(O(T^{o(1)}(1+X/Q^2))=T^{o(1)}\).
Repeating \(u_a\) over \(O(Q)\) denominators proves (F9) after
summing logarithmically many dyads. The same proof gives (F9)
and the trace bound \(\sum_a\|b_a\|_2^2\ll T^{1+o(1)}\) with
one height derivative. Rapid tails can throughout be removed in
absolute norm, also for the derivatives.

By Parseval in \(\beta\), any weighted target \(f\) satisfies
\[
 \int_0^1|\langle f,\sum_a e(\beta a^2)b_a\rangle_2|^2d\beta
                  \ll T^{k_0+o(1)}\|f\|_2^2 .
\]
For the squared norm minus its mean the corresponding second moment
is at most
\[
 T^{o(1)}\sum_{a,b}|\langle b_a,b_b\rangle_2|^2
                         \ll T^{1+k_0+o(1)} .                 \tag{F10}
\]
Indeed each nonzero \(a^2-b^2\) has divisor-many representations
with \(a,b>0\). The second inequality follows by (F9) and the trace
bound. Both estimates persist after differentiating the fluctuating
quantity once, using the product rule and (F9) on either family.

To check the almost-everywhere quantifier, cover the height axis by
geometric intervals \([Y,(1+c)Y]\) with small fixed \(c>0\).
On any interval meeting a selected height, the weighted targets and
their first height derivatives have squared norm \(O(Y(\log Y)^9)\).
For \(\zeta^3\) this uses the padded bound of Wang §2.2, and for
\(P_b\) it uses Appendix A.1, since differentiation also replaces
\(b\) by \(-\sum x_i\partial_i b/L\). For (F2) use that formula with
\(w\) and with \(v w'(v)\). The cutoff \(J(b_t(n))\) has no explicit
\(T\) dependence. Take \(c\) small enough to stay within the padding,
using compact window support. The elementary one-dimensional Sobolev
bound in \(\log T\) on each interval now bounds the integral in
\(\beta\) of the squared supremum of each error divided by \(D_T\)
by \(Y^{k_0-1+o(1)}\) (the normalization is inside the square).
This is summable. Hence the normalized errors tend to zero almost
everywhere, with no sparsity assumption on \(\tau_n\).
Apply the mixed estimate also to each old vector. Their limiting
Gram matrix is positive definite, so \(\|\Pi_TY_\beta\|_T=o(1)\).
Equation (F4) proves (F6). \(\square\)

The proof also explains a danger of using only diagonal counts.
The positive number in (F8) describes an average over the numerator
phase. The point \(\beta=0\) is the original central norm problem.

### Linear phases on the central box

**Corollary LinearNumerators.**
On the specific [box (C10)](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#5-what-remains-on-an-open-central-box)
\[
      (.334,.335)\times(.336,.337)\times(.664,.665)
\]
the same conclusions (F6) hold with \(e(\beta a)\) in place of
\(e(\beta a^2)\), outside a set of phases of Hausdorff dimension
at most \(1/21\).

**Proof.** Only the squared-norm fluctuation requires a different
second moment. Keep two dyads of sizes \(X,Q,A\) and \(X',Q',A'\)
in (F7). By time integration discard, with arbitrary savings, pairs
with \(T|\log(a/q)-\log(b/q')|>T^\nu\) for any small fixed \(\nu>0\).
Thus \(X'\asymp X\). For \(a\ne b\), reducedness gives
\[
  0<|a q'-b q|\ll T^\nu QQ'/X .
\]
For \(g=(a,b)\) the determinant is a nonzero multiple of \(g\).
For each of \(O(T^\nu QQ'/(Xg))\) possibilities, \(q\) belongs
to one class modulo \(a/g\). There are \(O(1+gQ/a)=O(gH)\) choices,
\(H=X/T\). Each inner product is \(O(T^{o(1)}X/(QQ'))\).
Thus the sum at fixed \(a,b\) is \(O(T^{\nu+o(1)}H)\).
Parseval now groups by \(a-b\), with at most \(O(\min(A,A'))\)
pairs at each difference. The second moment is bounded, apart from
\(T^{2\nu+o(1)}\), by
\[
   \min(A,A')AA'H^2\ll T^{.336} T^{2\cdot .672}=T^{1.680}.
\]
Here \(A,A'\ll T^{.336}\), \(AH\asymp Q,\ A'H\asymp Q'\).
Sum the dyads by the triangle inequality. These bounds persist for
the height derivative. For mixed products (F9) still gives exponent
\(1.672\) up to arbitrarily small losses.

For completeness let \(E\) be any of the normalized errors in the
maximal argument of §3. Truncate the rapid tails smoothly, so on
a height interval starting at \(Y\) the degree in \(\beta\) is
\(O(Y^{.336})\). For \(E,\partial_{\log T}E\) the squared integral
over that interval in \(d\log T\,d\beta\) is \(O_\nu(Y^{-.320+3\nu})\).
The same holds after applying \(Y^{-.336}\partial_\beta\) by Parseval.
Partition the phase circle into intervals of length comparable to
\(Y^{-.336}\). Apply the one-dimensional Sobolev bound successively
in the two rescaled coordinates. The sum over these intervals of
the squared suprema is \(O_\nu(Y^{.016+3\nu})\). Thus at any fixed
positive threshold only \(O_\nu(Y^{.016+3\nu})\) intervals, with a
constant depending on the threshold, can be bad. Their limsup
has dimension at most \((.016+3\nu)/.336\) by summing powers of
the lengths over geometric heights. Take countably many thresholds
and let \(\nu\downarrow0\). \(\square\)

## 4. A coherent phase and a relative lower bound

A divisibility condition on \(a\) has an explicit local Euler factor.
Here and in §§5–6 we use supports compact in the open cube with
\(1<r<3/2,\ k<1\). Ordering is needed only for the central application.
For prime \(p\) put \(u=p^{-1/2}\), \(Z=p^{-it}\) and
\[
 Q_p(Z)=\frac{(1-uZ)^2}{(1-u^2)^2},\qquad
 K_{p,j}(Z)=Z^{-j}\frac{(1-uZ)^3}{(1-u^2)^2}.
\]
Define the centered weights for \(j\ge1\) by
\[
 c_{p,j}(a,q)=1_{p\nmid q}\,p^{j/2}
       \big(1_{p^j\mid a}-p^{-1}1_{p^{j-1}\mid a}\big).          \tag{F11}
\]
They have mean zero over reduced numerator classes in a full period
\(p^j q\). The moving window need not contain complete periods.

**Lemma PrimeNumerators.**
For \(j\ge0\) fixed, \(p\) fixed or \(\lambda_p=o(1)\), in normalized
time norm,
\[
 \begin{split}
 Y[1_{p\nmid q} p^{j/2}1_{p^j\mid a}]&=Z^{-j}Q_p(Z)C_T+o(1),\\
 Y[c_{p,j}]&=K_{p,j}(Z) C_T+o(1)\qquad(j\ge1).
 \end{split}\tag{F12}
\]

**Proof.** Write \(a=p^j b\), change variable \(m=p^j v\) and use
Poisson on the \(b\)-sum. The factor \(p^{j/2}p^{j(s-1)}\) is
\(Z^{-j}\). What remains is the Ramanujan polynomial with
\(p\nmid q\), mark \(B(q;\lambda_m-j\lambda_p)\), and gamma factor
\(J(b_t(m/p^j))\). The latter can be dropped with arbitrary savings
by the trace margin and polynomial bounds. The mark is exactly that
of \(\psi(x,y,z-j\lambda_p)\).

For precision about removing \(p\), use the two Laplace variables of
[(C9)](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#4-a-marked-pairing-without-a-short-modulus-hypothesis),
say \(\Re A=\Re B'=1\), \(U_p=p^{-A/L}\), \(V_p=p^{-B'/L}\).
In the Dirichlet series with variable \(w'\), the local factor before
extracting the three zetas is now just \((1-p^{-w'})^{-1}\), since
only the \(q\)-exponent zero survives. Replace the correction at \(p\)
in (C9) by
\[
 \frac{(1-U_p p^{-w'})(1-V_p p^{-w'})}
      {(1-U_p/p)(1-V_p/p)} .
\]
This polynomial has bounded absolute coefficient sum weighted by
\(n^{-1/2}\). In this same norm replacing \(U_p,V_p\) by 1 costs
\(O((|A|+|B'|)\lambda_p/\sqrt p)\), since the denominators are
bounded away from zero. The product at other primes differs from
1 by \(O((|A|+|B'|)/L)\) in that norm, by (C9).
Inverting as in the proof there, the multiplier
\(L^2/(\zeta(1+A/L)\zeta(1+B'/L))\) is polynomially bounded
and tends to \(AB'\). The rapid transform decay and the smooth
cubic bound of Wang A.1 are uniform for our small translates.
For the remaining three coefficients \(1,p,p^2\) of the polynomial,
a trace displacement of at most \((j+2)\lambda_p\) changes fixed
symbol seminorms by \(O_{\psi,j}(\lambda_p)\). Hence the polynomial
acts by \(Q_p(Z)\) up to \(o(1)\). Subtract \(u\) times the previous
row to get the second identity. \(\square\)

**Theorem ParityProjection.**
For \(\psi\) supported in \(\mathcal D\) put
\(Y_*=Y[(-1)^{a+1}]=-Y_{1/2}\). Then
\[
 \frac19\|C_T\|_T^2-o(1)\ \le\ g_T(C_T,Y_*)\ \le\ \|C_T\|_T^2 .
                                                                  \tag{F13}
\]
In particular a positive lower limit in this projection is equivalent
to a positive lower limit of the physical central norm squared.

**Proof.** Even \(a\) forces odd \(q\). Thus by (F12) at \(p=2\),
\[
 Y_* = G(Z)C_T+o(1),\qquad
 G=1-\sqrt2 Z^{-1}Q_2=9-4\sqrt2 Z^{-1}-2\sqrt2 Z .
\]
On the unit circle, \(\Re G\ge9-6\sqrt2>1/2\) and
\[
              18\Re G-9-|G|^2=64(\Im Z)^2 .
\]
Pass to any subsequence where \(\|C_T\|_T^2\to m>0\), since for
\(m=0\) the upper bound suffices and the norms are bounded.
Average against the probability measure
\(\Phi(t/T)|C_T(t)|^2dt/(D_T\|C_T\|_T^2)\), writing \(b=E\Re G\).
Since \(\|\Pi_T C_T\|_T=o(1)\), removing \(\Pi_TY_*\) changes the
mixed product by \(o(1)\) and can only reduce the denominator.
Consequently (F4) gives at least
\[
 \|C_T\|_T^2\,\frac{b^2}{18b-9}-o(1)\ \ge\ \|C_T\|_T^2/9-o(1)
\]
by \(9b^2-(18b-9)=9(b-1)^2\). The upper bound is Cauchy–Schwarz.
The scalar inequality is sharp for a distribution on \(Z=\pm1\)
with \(E Z=8/(6\sqrt2)\), without any assertion of arithmetic
attainment. \(\square\)

The factor \(1/9\) refers to the source \(C_T\). Replacing it by
\(\zeta^3\) in (F13) would be unjustified. Also, if one puts the
entire long mark \(Y[1]\) itself into the old space, the residual
of \(C_T\) already has norm \(o(1)\). Wang's known projection does
not include that unproved central direction.

## 5. What the centered numerator modes distinguish

**Proposition ValuationTest.**
Fix \(p\). On a subsequence with positive limiting central energy let
\(\nu\) be any weak limit of the probability measures of the last
proof pushed forward by \(t\mapsto p^{-it}\). All the centered rows
(F11) have zero limiting mixed product with \(C_T\) after removing
the old projection if and only if
\[
 d\nu=\frac{|1-uZ|^{-6}}{M_p}\,dZ_{\rm Haar},\qquad
 M_p=\frac{1+4u^2+u^4}{(1-u^2)^5}.                             \tag{F14}
\]
Here the limits are taken along the subsequence defining \(\nu\).
If this law fails, some fixed centered row gives a strictly positive
lower projection energy there.

**Proof.** The mixed products in the order \(Y,C_T\) tend to the
limiting energy times \(\int K_{p,j}\,d\nu\) by (F12). Projection
does not affect them in the limit. The functions
\(Z^{-j}|1-uZ|^6\), \(j\ge1\), are combinations of the four rows
\(K_{p,j},\ldots,K_{p,j+3}\) by expanding \((1-uZ^{-1})^3\).
Hence all nonconstant Fourier coefficients of the positive measure
\(|1-uZ|^6\nu\) vanish, using conjugation for the opposite signs.
Uniqueness of the Fourier coefficients gives Haar measure up to
scale. The normalization follows by summing
\(\sum_{n\ge0}\binom{n+2}2^2 u^{2n}\). Conversely the centered
integral in (F14) is proportional to the constant term of
\(Z^{-j}(1-uZ^{-1})^{-3}\), which is zero. The bounded row norms
then give the last assertion whenever a mixed limit is nonzero.
\(\square\)

The same calculation supplies a joint extension of the deletion model.
For any finite set of primes add independent circles with laws (F14)
to the real shell representation of
[Theorem ShellMoments](SIXTH_ZETA_MOMENT_POSITIVITY.md#2-a-positive-measure-on-each-shell).
Multiply cubic vectors by the functions in (F12) on these circles.
This preserves the original real sixth moments. In particular at one
prime
\[
 E K_{p,j}\overline{K_{p,l}}
      =1_{j=l}\frac{1-u^2}{1+4u^2+u^4},\qquad
 E K_{p,j}\overline{Q_p}=0.
\]
The first formula cancels the density against the two cubic factors,
and the second has only negative Fourier powers. At \(p=2\),
\(E Q_2=E|Q_2|^2=4/13\) by expansion, and
\(G=(1-Q_2)-\sqrt2 K_{2,1}\).
Thus \(E G=9/13\), \(E|G|^2=1\). The nonzero model pairing comes
entirely from the even denominators, where every reduced numerator is
odd. The centered mode supplies none.

This extension concerns the displayed local identities. It assumes
no independence theorem about the values \(p^{-it}\) for zeta under
the cubic weight. In the deleted chamber \(C_T\) is represented by
zero, so all these bounded multiples are null there. The generic
positive-norm rows of (F6) can be orthogonal to the cubic space.
For any prescribed countable set of smooth cubic sources this last
orthogonality holds for almost every phase by the same mixed estimate.
Neither type of test excludes deletion on the information used here.

## 6. A positive energy threshold for 42

Use exactly the smooth family \(\psi_\epsilon\) in
[(C13)](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#6-a-zero-shift-criterion-for-the-full-lower-constant),
without cutting away the ties. In particular
\[
 \psi_\epsilon=\tfrac12\chi_\epsilon(r)\omega h_1 w_3,\qquad
 f=V\psi_\epsilon,\qquad h_f=\chi_\epsilon(r)\omega h_1,\qquad
 h_1=\tfrac12(y-x)(z-x)(z-y).
\]
Here \(w_i\) are the equivariant nonnegative weights of (C13) summing
to 1, distinct from the time window \(w\). Use (F5) with this mark.
Let \(p=p(T)\) be the least prime at least \(L\), so \(p\to\infty\)
and \(\lambda_p\to0\) by Bertrand's postulate. Define
\[
 U_a=\sum_{q:(q,a)=1} c_{p,1}(a,q) B_{a,q},\qquad
 \mathcal L_{\epsilon,T}=\Big\|\sum_a U_a\Big\|_T^2,\qquad
 \mathcal A_{\epsilon,T}=\sum_a\|U_a\|_T^2.                    \tag{F15}
\]

**Proposition NumeratorEnergyCriterion.**
It suffices for \(\liminf R(T)\ge42\) that on every selected scale
and window, along cutoffs tending to zero,
\[
 \boxed{\quad\liminf_{\epsilon\downarrow0}\liminf_{n\to\infty}
       \left(\mathcal L_{\epsilon,T}-\mathcal A_{\epsilon,T}\right)
                 \ \ge0 .\quad}                               \tag{F16}
\]
The only terms in the difference are mixed products with **different
numerators**. The second quantity is also
\(\int_0^1\|\sum_a e(\beta a^2)U_a\|_T^2d\beta+o(1)\), by removal of
nonpositive numerators. No full-residue asymptotic is needed to
evaluate it. For each fixed cutoff,
\[
 \begin{split}
 \mathcal L_{\epsilon,T}&=\|P_f\|_T^2+o(1),\\
 \mathcal A_{\epsilon,T}&=\int_\Omega |h_f|^2
                                    \sum_i w_i^2\,dp+o(1)
                          =\int_\Omega |h_f|^2\,dp+O(\epsilon)+o(1).

 \end{split}\tag{F17}
\]
Here \(dp\) denotes chamber volume.

**Proof.** The supports meet the hypotheses of (F12) with room for
each fixed cutoff. Since \(ZK_{p,1}=1+O(p^{-1/2})\) uniformly,
\(\|Z\sum_a U_a-P_f\|_T=o(1)\), giving the first formula.
For the second, equal numerators and distinct denominators still
have rapid decay since \(k<1\) with a fixed margin. For \(p\nmid q\)
the average of \(|c_{p,1}|^2\) conditional on \((a,q)=1\) over
a period is \(1-1/p\). In (F8) split the numerator sum into all
\(a\) and multiples of \(p\). The error bound there costs at most an
extra \(O(p)\), harmless since \(A\) grows by a fixed power. The
discard of \(p\mid q\) costs \(O(1/p)\) after normalization by
\(|B(q;r)|\ll_\epsilon\tau(q)\), \(\tau(pq')\le2\tau(q')\)
and \(\sum_{q'\le T}\tau(q')^2/q'\ll L^4\).
The calculation at (F8) now integrates the mark over \((x,k-x)\)
to give
\(\psi_\epsilon(x,k-x,z)-\psi_\epsilon(k-x,x,z)\).
By antisymmetry of \(h_1\) this equals \(\chi_\epsilon\omega h_1 w_3\)
on \(x<k-x\). Fold the three possible positions of \(z\) into
\(\Omega\), giving the sum of squares in (F17). Outside a strip of
volume \(O(\epsilon)\) near the largest tie, only one \(w_i\)
can be nonzero. All factors of the integrand are uniformly bounded.
This estimate concerns ordinary chamber measure only.

For the implication use the real physical-minus-model form \(K_T\)
in [§3 of the central analysis](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#3-a-strict-improvement-at-the-lower-face).
By Wang (3) and (F17),
\[
 9!(\mathcal L_{\epsilon,T}-\mathcal A_{\epsilon,T})
     =K_T(f,f)+O(\epsilon)+o(1)
     =K_T(G_3,\chi_\epsilon^2 G_3)+O(\epsilon)+o(1).             \tag{F18}
\]
Indeed the symmetrized symbol \(f\) equals \(\chi_\epsilon\)
near the full support (C5), by tangency of \(V\), (C3) and (C13).
Use the common plateau \(G_3\) and move the trace multiplier across
by Wang (2). Reflection supplies the same lower bound for
\(\chi_\epsilon(3-r)^2\). The unused trace weight is the square of
\[
 \prod_{v=r,3-r}\cos\theta_\epsilon(v)
                         \sqrt{1+\sin^2\theta_\epsilon(v)} ,
\]
where the product has two factors counted with multiplicity and
\(\chi_\epsilon=\sin^2\theta_\epsilon\). This follows from disjoint
supports. By Wang Proposition 6.1 its defect has lower limit at least
\(-O(\epsilon)\), since on \(E_*\) only strips at traces \(1,3/2,2\)
remain. Add these three inequalities and take the limits in order.
Wang §3 then gives the global lower bound by disjoint windows.
Smooth windows that are squares suffice by approximation of
intervals from inside. \(\square\)

One may also remove the old projection explicitly. In (F16) replace
\(\mathcal L_{\epsilon,T}\) by
\(\|(1-\Pi_T) Z\sum_a U_a\|_T^2\) and subtract from
\(\mathcal A_{\epsilon,T}\) the squared norm of the projection of
\(h_f\) onto the corresponding finite profile space. The difference
changes by \(o(1)\) by Wang Lemma 2.1 and (F12). On exhaustion the
benchmark is \(\int_{\Omega\setminus U}|h_f|^2+O(\epsilon)\).
For the unphased sum the corresponding old space is rotated by
\(Z^{-1}\). Omitting that rotation would change the question.

By (C2) and reflection the middle-third comparison predicts
\(-7/6561\) for the normalized difference
\(9!(\mathcal L_{\epsilon,T}-\mathcal A_{\epsilon,T})\) in (F18)
after the two limits. This prediction concerns the model alone. The missing arithmetic statement is a lower
bound on the coherent square relative to its computed diagonal.
(F12) explains why thinning at subpower primes alone cannot furnish
it. This is a lower-bound criterion, with no upper bound for zeta
and no proof of SM.15.

## 7. The determinant after averaging primes

Use either a fixed mark in (C13) or a real smooth mark compact in
\(\Omega\) with \(1<r<3/2\) and \(k<1\). For a prime \(p\) write
\(Z_p=p^{-it}\), and let \(U_{p,a}\) be (F15) with the chosen mark.
Denote by \(U^0_a\) the same sum with coefficient 1.
Choose any nonempty finite prime sets \(\mathcal P_T\) with
\(\min\mathcal P_T\to\infty\) and \(\max\mathcal P_T=T^{o(1)}\),
and any probability weights \(\alpha_p\) on them. In particular one
can average on \([L,2L]\). For positive rational \(h\) put
\[
 R_h=\sum_{p:\,ph\in\mathbb Z}\alpha_p Z_p U_{p,ph},
 \qquad Y=\sum_h R_h .
\]
As in (F7), nonpositive numerators cost arbitrary power savings.
All norms below use the selected scale and window.

**Proposition RotatedNumerators.**
With \(U^0_h=0\) for nonintegral \(h\),
\[
 \|Y-P_{V\psi}\|_T=o(1),\qquad
 \sum_h\|R_h-U^0_h\|_T^2=o(1).                                  \tag{F19}
\]
Consequently the off-diagonal for this average is
\[
 \sum_{h\ne h'}\langle R_h,R_{h'}\rangle_T
 =\|P_{V\psi}\|_T^2-\sum_a\|U^0_a\|_T^2+o(1).                   \tag{F20}
\]
It agrees to \(o(1)\) with the single-prime difference of (F15)
for the same mark. For an ordered mark the second term on the right
has limit \(\int_\Omega\psi^2\). For (C13) it has the limit in (F17).

**Proof.** The first estimate follows from (F12) and
\(Z_pK_{p,1}=1+O(p^{-1/2})\). This is uniform in the indicated primes,
since a sequence realizing the largest error still satisfies (F12).
For the second, treat each prime separately in the Hilbert direct
sum over \(h\). The subtraction in (F11) has norm \(O(p^{-1/2})\)
there by (F8) applied to \(p\nmid q\). It has the same bound up to
\(o(1)\) in the coherent sum by the first line of (F12) with \(j=0\).
For the remaining terms, substitution \(v'=pv\) in (F5) gives exactly
\[
 Z_p\sqrt p\, B_{pa,q}(t)
 =\frac{L^2}q\int_0^\infty (v')^{-s}
 B(q;\lambda_{v'}-\lambda_p) J(b_t(v'/p))e(av'/q)\,dv',
 \qquad p\nmid q .
\]
The compact trace margin permits replacing both gamma cutoffs by 1
with rapid errors. On the enlarged support the change in the mark
is \(O(\lambda_p\tau(q))\), also for each fixed trace derivative.
The unequal denominators at a fixed numerator still separate by a
power. Thus (F8) and \(\sum_{q\le T}\tau(q)^2/q\ll L^4\) bound the
squared direct-sum error by \(O(\lambda_p^2)+o(1)\). Restoring
\(p\mid q\) costs \(O(1/p)+o(1)\) in squared norm as in (F17).
Here all numerator scales grow by fixed powers, which suffices for
the sum-integral error in (F8). Take the convex combination. Expanding
the square proves (F20), including the singleton case. \(\square\)

For the cross term from \(p,\ell\) the frequency ratio in (F7) is
\(\ell a q'/(p b q)\). With unrotated numerators \(a,b\), the determinant
and the numerator diagonal are therefore
\[
       \ell a q'-p b q,\qquad \ell a=p b .
\]
If \(p\ne\ell\) and both denominators are prime to \(p\ell\),
divisibility of the determinant by \(p\) is equivalent to \(p\mid a\),
and similarly for \(\ell\mid b\). For a single prime the unrotated
determinant \(a q'-b q\) is divisible by \(p\) exactly when
\(a\bar q=b\bar q'\bmod p\), which need not be the zero class.
In either case (F19) allows us to keep just the leading terms
\(a=pu,\ b=\ell v\) in the aggregate comparison. Their rotated
determinant is \(p\ell(uq'-vq)\), with no congruence gain on the
remaining integer. In particular counting \(a\ne b\) across distinct
primes would count the entire leading diagonal \(u=v\).

### Size of the cancellation

**Proposition DeterminantVariation.**
Let \(\psi\ne0\) be compact in
(C10) or (F22) below and set
\(\sigma=\sup_{m(r,k,x)\ne0}(k-z)>0\), with \(z=r-k\). Group the
positive-numerator packets of \(Y\) by their **reduced frequencies**
\(a/(pq)=u/v\), writing the resulting vectors as \(B^*_{u/v}\).
For distinct reduced frequencies write \(d=uv'-u'v\). For any
fixed \(0<\xi<\sigma\), each sign satisfies
\[
 \sum_{T^{\sigma-\xi}<|d|\le T^{\sigma+\xi}}
   \big(\pm\Re\langle B^*_{u/v},B^*_{u'/v'}\rangle_T\big)_+
              =T^{\sigma+o(1)},                               \tag{F21}
\]
where the sum runs over ordered pairs and \(x_+=\max(x,0)\).
This is also the order over all \(d\ne0\).

**Proof.** By (F7) and integration by parts all regroupings are
absolutely convergent at fixed height. Expand to individual packets
for an upper bound. On dyads \(a\asymp A,q\asymp Q\) and
\(b\asymp A',q'\asymp Q'\), the normalized inner product including
the weights is \(O(T^{o(1)}/\sqrt{AQA'Q'})\). Up to arbitrary power
savings, for any small fixed \(\nu>0\),
\[
 \left|\log\frac{\ell a q'}{p b q}\right|\le T^{-1+\nu},
 \qquad AQ,A'Q'\ll T^{1+\sigma}.
\]
Indeed \(\lambda_{v_0}=\lambda_q+1-\lambda_a+O(1/L)\) in (F7).
The stationary expansion can be taken to any order by the same
Fourier argument there, expanding the Gaussian multiplier further.
Every coefficient vanishes off the closed mark support. This
justifies the support cut even for the remainder estimates.
In particular \(A'Q/(AQ')=T^{o(1)}\) and the raw determinant is
\(O(T^{\sigma+\nu+o(1)})\) by taking the geometric mean of the
two products.

The absolute contribution for \(0<|d|\le B\), \(B\ge1\), is
\(\ll B T^{o(1)}\). Indeed the raw determinant is \(d\) times
two reduction factors dividing \(p,\ell\). At fixed \(a,b\), put
\(g=(\ell a,p b)\). There are \(O(B T^{o(1)}/g)\) possible nonzero
multiples of \(g\). Each fixes \(q\) modulo \(\ell a/g\) and then
\(q'\), so costs \(O(Qg/A)\) choices since \(Q>A\) on both boxes.
Summing over \(a,b\) gives \(O(B T^{o(1)} A'Q)\) pairs. The
packet bound cancels the last factor. The dyads and prime choices
cost subpowers. This also proves the full upper bound by letting
\(\nu\downarrow0\).

For a lower bound take any point with \(m(r,k,x)\ne0\). Put
\(D=T^x,E=T^y,Q=DE,A=T^{1-z}\), where \(y=k-x\).
Take \(q=de\) with primes \(d\in[D,2D],e\in[E,2E]\), and
\(u\in[A,2A]\) prime to \(q\). There are \(N\gg AQ/L^2\)
distinct fractions \(u/q\) by the prime number theorem. Each
has exactly the packets with \(a=pu\) and this \(q\), one for
every auxiliary prime, because a nonmultiple would leave that
prime in the reduced denominator. Only the divisor \(d\) contributes
to the mark by ordering. After extracting the common phase in (F7)
and \((u/q)^{it}\), the averaged coefficient is
\[
       \frac{L^2}{\sqrt{uq}}\big(m(r,k,x)+o(1)\big)
\]
uniformly on the window, since \(\lambda_p=o(1)\). Partition the
bounded range of \(\log(uQ/(qA))\) into intervals of length
\(1/(10T)\). Cauchy–Schwarz gives \(\gg N^2/T\) ordered distinct
pairs in common intervals, since \(N/T\to\infty\). Their real
normalized inner products are \(\gg_\psi 1/(L^5AQ)\) for this fixed
point since their phases differ by at most \(1/5\). They have
different numerators because \(Q=o(T)\).

The positive part is thus \(\gg T^{k-z}/L^9\). Take fixed points
arbitrarily close to the supremum. The complete square is bounded
by (F19) and the selected-scale bound, and grouped diagonal terms
are nonnegative. Hence the negative part has the same exponent.
The upper estimates just proved discard the two ends of the
determinant range in (F21) for either sign. \(\square\)

Grouping by frequency here differs from grouping by \(h\) in
(F19). This variation estimate concerns the arithmetic before taking
the signed sum. It does not decide the sign on (C10).

## 8. Positive energy inside the omitted fifth cell

Consider the open box
\[
 \mathcal B=(.260,.265)\times(.485,.494)\times(.735,.740).
                                                                  \tag{F22}
\]
Here \(1.480<r<1.499\), \(k>.745\), \(.470<z-x<.480\),
\(3x+r>1.5\) and \(3z+r<4.5\). Thus the entire box survives
[Wang v2, Proposition 6.1 and A.7](sources/wang-sixth-moment-2612.15262v2.pdf)
in \(E_*\). Each coordinate lies between \(1/4\) and \(3/4\).
Even after reflecting any subset of the three coordinates, the
trace lies strictly between 1 and 2, since \(x+y+1-z>1.005\)
is the smallest such trace. In particular \(k-z>.005\) gives
genuine overlaps in (F7). This is a different patch from the
[dominant box (3)](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#2-which-boundary-is-active)
where \(z>k\), and from the narrower middle third in (C10).

**Theorem FifthCellEnergy.**
For every real nonzero
\(\psi\in C_c^\infty(\mathcal B)\), put \(f=V\psi,\ C_T=P_f\)
and use the centered rows of §7. On each selected scale and window,
with any fixed old projection from §2,
\[
 \begin{split}
 \sum_{h\ne h'}\langle R_h,R_{h'}\rangle_T&=o(1),\\
 \|C_T\|_T^2,\quad \|(1-\Pi_T)Y\|_T^2,\quad
 g_T(C_T,Y)&\ \longrightarrow\ J=\int_{\mathcal B}\psi^2>0 .
 \end{split}                                                     \tag{F23}
\]
This includes the single prime of (F15) with the mark replaced by
\(\psi\). In that case the first line is exactly the signed
different-numerator sum up to the negligible nonpositive tail.
The old energy \(\|\Pi_T C_T\|_T^2\) tends to zero. The same
limits persist on exhaustion in the order of §2.

The arithmetic step is to pair the small coordinate on one side
with the reflected large coordinate on the other. The products
with exponents \(x+1-z'\) and \(x'+1-z\) are simultaneously short
enough for a trilinear Kloosterman estimate. Pairing \(x\) with
\(y\) would give a product beyond its range.

### Two disjoint pairs of slots

Write \(D_T(b)\) for Wang's real six-variable defect as in (C55),
distinct from the normalization \(D_T\) in §2. For a fixed smooth
real test compact inside the six-dimensional unit cube, we claim
\[
 D_T(b)=o(1)
 \quad\text{if}\quad
 s_1+s_2<207/389,\qquad 2-s_4-s_5<207/389
 \quad\text{on its support}.                                   \tag{F24}
\]
Here \(s_i\) are the six frequency coordinates. Any disjoint pairs
in the indicated roles work by Wang's permutation symmetry.

**Proof of (F24).** Use
[(C54)–(C55)](SIXTH_ZETA_MOMENT_CENTRAL_REGION.md#15-a-nonnegative-smooth-weight-for-the-entire-sign-test)
with \(F^\natural=b\). Its last triple has the required support
because \(x+y=2-s_4-s_5<1\). This imports the full mean subtraction.
We bound \(S_T[F]\) by \(O_b(T^{1-c})\) for some \(c>0\).
The estimate is for this centered sum. The transfer in (C55) only
claims \(o(1)\) after normalization.

Use smooth dyads. Write \(P=n_1 n_2,\ Q=de,\ X=n_3,\ Z=u\)
in (C54) and let \(X,Z\) have sizes \(U,W\), respectively.
Then \(PUW/Q\asymp T\) on any contributing dyad. Choose
\(1/2<\beta<207/389\) so \(P,Q\ll T^\beta\) with room.
At fixed \(G=(P,Q)\) put \(M=P/G,\ R=Q/G\), of sizes \(M_0,R_0\).
Since \(C_Q(Gv)=C_R(v)\) for the centered cosine in (C49),
double Poisson in \(X,Z\) gives the first equality of (C51).
For clarity, writing \(W_0(X,Z)\) for the smooth dyadic weight,
the expression at fixed \(n_1,n_2,d,e\) is
\[
 \frac1{G R^2}\sum_{ij\ne0}\widehat W_0(i/R,j/R)
 \left(\cos(2\pi ij\bar M/R)-\frac{c_R(ij)}{\varphi(R)}\right).
                                                                  \tag{F25}
\]
Indeed the transform of \(e(-M XZ/R)\) on the two residue classes
with linear terms of positive sign at frequencies \(i,j\) equals \(R e(ij\bar M/R)\).
Averaging over unit multipliers transforms the Ramanujan mean,
and kills both axes in the difference. The identity includes \(R=1\).

Write \(A=R_0 M_0/T\asymp R_0^2/(UW)\).
Extract \(UW/(G R_0^2)\asymp 1/(G A)\). Up to tails with arbitrary
power savings, \(|i|\ll T^\nu R_0/U,\ |j|\ll T^\nu R_0/W\)
for any small fixed \(\nu>0\), hence \(|ij|\ll T^{2\nu} A\).
Empty ranges give zero. Below, \(T^{O(\nu)+o(1)}\) factors are
suppressed. For the mean, on a nonzero rectangle of lengths \(I,K\)
the sum of \((ij,R)\) is at most \(4IK\tau(R)^2\) by distributing
divisors between \(i,j\). Using \(|c_R(ij)|\le(ij,R)\), this costs
\(O(M_0/G)\) after summing over \(M,R\), including the prefactor.
There are only divisor-many representations of \(GM,GR\).

For the cosine, separate the smooth weight in the six scaled variables
\(n_1,n_2,d,e,i,j\), keeping signs separate. After extracting the
prefactor, its scaled derivatives are bounded to any fixed order.
Indeed in the transform use \(X/U,Z/W\) as integration variables.
Derivatives of the frequencies introduce only powers of
\(iU/R,jW/R\), absorbed by rapid decay in those same arguments.
The time window has bounded scaled derivatives by \(PUW/Q\asymp T\).
Fourier inversion in the logarithms on smooth dyads thus has bounded
integrated cost, using slightly larger cutoffs. Group the separated
coefficients by \(M,R,|ij|\). Their three Euclidean norms have
product \(\ll\sqrt{M_0 R_0 A}\) up to the suppressed factors by
divisor multiplicity. There is only the condition \((M,R)=1\).
In particular no coprimality with \(ij\) has been added.

Apply [Pascadi v1, Theorem 4.7, (4.11), pp. 41–42](sources/pascadi-kloosterman-fractions-2611.34917v1.pdf)
with arbitrary complex sequences, multiplier \(\pm1\),
\(\theta=7/64\), and free parameter \(H\ge1\). The symmetric
size majorant below uses the larger dyadic length first as in that
theorem and the proof of its Corollary 4.8. The prefactor times the three norms is
\(\ll\sqrt T/G\). With \(D\ge E\) the two dyadic lengths,
and \(B\) the dyadic length of \(|ij|\), the remaining factor is
the square root of
\[
 B^2+\frac{D^2}H+\frac{D^{3/2} B}{\sqrt H}
 +\frac{DE\sqrt B}{H^{3/2}}
 + B E^{3/2}H^2
  \left(1+\frac{B D^3}{E^3 H^8}\right)^{1/8}
  \left(1+\frac{D^3}{E^2 H^7}\right)^\theta .                   \tag{F26}
\]
This use of the fraction estimate parallels Pascadi's Theorem 5.1
for two shifted zetas and a short twist. Here (C55) allows all
six smooth slots to be localized.

Every term increases with all three lengths, since
\(3/2-3/8-2\theta>0\). Thus use \(D=E=T^\beta,\ B=T^{2\beta-1}\)
up to the suppressed factors. Take \(H=T^{2\beta-1+\gamma}\)
with \(\gamma>0\) small. The five exponents in (F26) are at most
\[
 4\beta-2,\quad 1-\gamma,\quad
 5\beta/2-1/2-\gamma/2,\quad 1-3\gamma/2,\quad
 15\beta/2-3+2\gamma+\theta\max(0,7-13\beta).
\]
At \(\gamma=0\) the last exponent reaches 1 at \(\beta=207/389\).
Choose \(\gamma\) within the strict margin, then \(\nu\) sufficiently
small. The contribution at fixed \(G\) is \(O(T^{1-c}/G)\),
also for the mean. Sum harmonically over \(G\) and over logarithmically
many dyads, decreasing \(c\). This proves (F24). \(\square\)

### Recovering the central norm and a shifted projection gain

**Proof of (F23).** In Wang (3) the slots of \(K_T(f,f)\) are
\((x,y,z,1-x',1-y',1-z')\). Permute them into the order
\[
           (x,1-z',y,\ 1-x',z,1-y').
\]
Both pair lengths in (F24) are now below \(.530<207/389\).
Consequently \(K_T(f,f)=o(1)\). Since \(h_f=\psi\) by (C3),
\(\|C_T\|_T^2=J+o(1)\). The same proof gives
\(\Re\langle P_{V\psi},P_{V\eta}\rangle_T\to\int\psi\eta\)
for any two such real marks. By Wang Lemma 2.1 and §5.3, the
mixed products with the old tests tend to zero since the profiles
have disjoint support. Thus \(\|\Pi_T C_T\|_T=o(1)\). Applying
(F19)–(F20) proves all three energy limits and the signed estimate.
\(\square\)

This recovers a localized part of the predicted mass with the
original shape weight as well. Choose \(0\le b\le1\) smooth and
compact in \(\mathcal B\), and take \(\psi=b h_1\).
Then \(J=\int b^2 h_1^2\), tending to \(\int_{\mathcal B}h_1^2\)
on exhaustion after the height limit. In sixth-moment units,
\[
  9!\int_{\mathcal B}h_1^2\,dp
   =\frac{5838330770416041219}{400000000000000000000000}
   =0.0000145958269260401030475 .
\]
This is the energy of the localized cubic in that order of limits.
Equivalently multiply (C13)
by the symmetric extension of \(b\) to all orderings. For small
fixed cutoff the only nonzero terms have the largest coordinate
last. Antisymmetry in the first two coordinates merges the two
orderings, each with factor \(1/2\), giving the same cubic. This
computes its self-pairing only. The complementary mark in (C13)
can still have an unknown cross term with this one.

**Corollary ShiftedGain.**
For the products
\(S_\alpha=e^{-3i\theta(t)}\prod_{j=1}^3 Z(t-\alpha_j/L)\)
of Wang §2.3 and the vector \(Y\) in (F23), on every fixed selected
scale and window, every nonempty bounded open set \(O\subset\mathbb R^3\)
satisfies
\[
 \liminf_{n\to\infty}\int_O g_T(S_\alpha,Y)\,d\alpha>0 .         \tag{F27}
\]
In particular \(O\) can be arbitrarily close to zero. The gain
is additional to the old projection in (F4). The assertion also
holds with \(C_T\) as test, and the lower limit is unchanged under
exhaustion of the old space in the prescribed order.

**Proof.** Write \(G_3\) for the common compact plateau in Wang
§5.3 and put
\[
 B_T(\alpha)=\left\langle
 P_{G_3(u)\exp(i\alpha\cdot(u-\mathbf1/2))},C_T
 \right\rangle_T .
\]
This is entire in the three shifts since the first entry is linear
and the polynomial finite. It is locally uniformly bounded on
\(\mathbb C^3\) by the smooth symbol bound of Wang §5.3 and
Appendix A.1, applied on the fixed plateau support. The same bound
gives polynomial growth on the real axes, uniformly in \(T\) on
the selected sequence. For each fixed real \(\alpha\), Wang §2.3,
(F19) and (F23) give
\[
   \langle S_\alpha,(1-\Pi_T)Y\rangle_T=B_T(\alpha)+o(1).
\]
On bounded real shift sets the norms of \(S_\alpha\) are uniformly
bounded by Hölder and the padded estimate. The projection gain
therefore differs in integral from \(|B_T|^2/J\) by \(o(1)\) on
\(O\), by dominated convergence. This comparison is independent of
the particular fixed old list in the limit.

If (F27) failed, take a subsequence with the integral tending to
zero. By local boundedness and Montel's theorem, pass to a further
subsequence converging locally uniformly to an entire function.
It vanishes on \(O\), hence everywhere by successive one-variable
uniqueness on a real box. But Fourier inversion in Wang's centered
convention gives
\[
        \int_{\mathbb R^3}\widehat f(\alpha) B_T(\alpha)\,d\alpha
            =\langle P_{G_3 f},C_T\rangle_T=\|C_T\|_T^2\to J .
\]
The rapid transform decay and uniform polynomial bound would give
zero. This contradiction proves the assertion. \(\square\)

**Remaining gap on (F22).** At the single point \(\alpha=0\) the pairing is
with \(\zeta^3\). The identity theorem gives no pointwise lower
bound there. For example, take \(p\) in (F22) and the other triple
near \((r/3,r/3,r/3)\) at the same trace. Every pair of the resulting
six slots has sum above \(207/389\), and the same holds after
reflection. Thus (F24) misses part of this mixed pairing. It also
misses every pair of triples in the strict middle third, including
the self-pairing on (C10). The deletion of that third remains
compatible with (F24). The full comparison (F16), the lower
constant 42 and the matching upper bound remain open.

## 9. A nonzero pairing at zero shift

Write \(q=1/2+x-z\). On the side \(q<0\), Wang's support theorem
gives the entire mixed row. Compare a thin test just inside with
its mirror just outside. The Fourier variable dual to \(q\) moves
two shifts in opposite directions. **Nine** pairs of shifts separate.
Decay of order \(9/2\) pays for all three derivatives in \(V\)
and leaves an integrable power. This supplies the additional
arithmetic input beyond (F27).

Write \(J_\psi=\int_\Omega h_1\psi,\ N_\psi=\int_\Omega\psi^2\).
Use nonzero nonnegative smooth bumps compact in the indicated open
intervals or rectangles. Take \(\rho\) on \((1,2)\) and fix
\(0<\epsilon<.0005\) before the height limit.

* In [box (3)](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#2-which-boundary-is-active)
  take \(b=b(k,x)\) on \((121/192,.631)\times(.145,.146)\).
  Put \(\psi_+=b(k,x)\rho(q/\epsilon)\) and \(d=1\).
* For a box with overlapping fractions take \(b=b(x)\) on
  \((.244,.246)\) and \(\nu\) on \((-1/4,1/4)\). Put
  \[
    \psi_+=b(x)\nu((y-1/2)/\epsilon)\rho(q/\epsilon),\qquad d=2 .
                                                               \tag{F28}
  \]
  Here \(1<r<3/2,\ k>121/192,\ 3x+r>3/2,\ 3z+r<9/2,\ z-x<1/2\)
  and \(k-z>3\epsilon/4\). Even the smallest coordinatewise
  reflected trace is \(x+\min(y,1-y)+1-z>1+3\epsilon/4\).

Both boxes survive Wang's Proposition 6.1 and A.7. They are distinct
from (F22). In both, \(J_{\psi_+},N_{\psi_+}\asymp\epsilon^d\)
by a unit-Jacobian change of variables and strict ordering at the
face. For every pair of points in the same box the two crossed
lengths of (F24) are below \(.504\).

**Theorem SpreadPairing.**
For either family, on every selected scale and window, and for
any fixed real smooth compact symbol \(g\),
\[
 \limsup_n\left|
 \Re\langle P_{V\psi_+},P_g\rangle_T-\int_\Omega\psi_+ h_g
 \right|\ll_{b,\rho,\nu,g}\epsilon^{d+1/2}.                    \tag{F29}
\]
The constant is independent of the scale and window. In particular
one can fix a single width and test throughout so that
\[
  \liminf_n\Re B_T(0)\ge J_{\psi_+}/2>0,\qquad
  \liminf_n \int_{[-\delta,\delta]^3}|B_T(\alpha)|^2\,d\alpha
            \ \ge\ (2\delta)^3 J_{\psi_+}^2/16                 \tag{F30}
\]
for all sufficiently small fixed \(\delta>0\). Here \(B_T\) is the
analytic family of §8 with \(C_T=P_{V\psi_+}\). The second integral
has order \(\delta^3\), or order one after division by volume.
On (3) this proves [(10)](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#4-a-single-real-inequality-suffices-for-a-strict-gain)
with \(c=1/2\).

### The arithmetic estimate and its window dependence

We use RH for the Riemann zeta function via the repository's imported
[Dedekind ERH, Theorem 1.1, p. 1, specialized to the rational field](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf).
This is an external theorem input with no local formal replay.
The [numerical improvement in the lower-bound proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#6-a-numerical-gain-from-permuting-five-slots)
does not use this input.

**Lemma WindowCorrelation.**
For each fixed \(a\in\mathbb R^6\),
with \([t]=1+|t|\),
\[
 \limsup_{T\to\infty}
 \frac{\int\Phi(t/T)\prod_{j=1}^6|\zeta(1/2+i(t-a_j/L))|\,dt}
      {T I_\Phi L^9}
 \ll \prod_{i<j}[a_i-a_j]^{-1/2}.                             \tag{F31}
\]
The constant is absolute. The onset may depend on \(a,\Phi\).

**Proof.** [Curran v2, Theorem 1.1 and §§2–4](sources/curran-correlations-2303.10123v2.pdf)
give the unweighted comparison under RH with six exponents
\(\beta_j=1/2\), shifts \(-a_j/L\) of size at most \(T/2\), and
factors \(|\zeta(1+1/L+i(a_i-a_j)/L)|^{1/2}\).
Bounding the window by its supremum would lose uniformity in (F31).
Here is the weighted argument, combining the shifts before truncation.

Put \(l=\log L,\ c_j=2^{j-1}/l^2,\ X_j=T^{c_j},\ X_0=1\),
and stop at the largest \(J\) with \(c_J\le c_*\) for a sufficiently
small absolute \(c_*>0\). Write \(A_m=\sum_i m^{ia_i/L}\).
For \(j\le s\le J\) put
\[
 D_{j,s}=\sum_{X_{j-1}<p\le X_j}
 \frac{A_p}{2p^{1/2+it+1/\log X_s}}\frac{\log(X_s/p)}{\log X_s}
   +1_{j=1}\sum_{p\le L}\frac{A_{p^2}}{4p^{1+2it}} .
\]
[Harper v1, Proposition 1, p. 5 and Theorem 1, p. 1](sources/harper-sharp-1305.4618v1.pdf)
are used under the same RH input. All translated heights on the
window are in \([T,2T]\) eventually, and \(L^2<X_s<T^2\).
Summing Proposition 1 gives
\[
 \prod_i|\zeta(1/2+i(t-a_i/L))|
 \ll e^{6/c_s}\left|\exp\Big(\sum_{j\le s}D_{j,s}\Big)\right|^2 .
\]
Call \(j\) bad if some \(|D_{j,s}|>K_j=c_j^{-3/4}\).
When there is no bad index use \(s=J\). When the first bad index
is \(j>1\) use \(s=j-1\) and multiply the bound by
\(\sum_{m=j}^J |D_{j,m}/K_j|^{2r_j}\), \(r_j=\lfloor1/(10c_j)\rfloor\).
On blocks \(i\le s\) replace \(\exp(D_{i,s})\) by its Taylor
polynomial through \(\lceil10K_i\rceil\). For \(|D|\le K\) the
tail is at most \(2(e/10)^{10K}\), whereas \(|e^D|\ge e^{-K}\).
The resulting relative factors have bounded product since the
\(K_i\) grow geometrically backwards.

Extend these squares over the whole window. Each polynomial has
length at most \(T^{22\sum c_i^{1/4}+1/10}<T^{3/4}\) on taking
\(c_*\) small. Its integral in mean square divided by \(T I_\Phi\)
is \((1+o_\Phi(1))\sum|a_n|^2\) for coefficients of \(n^{-it}\),
uniformly in the coefficients. Indeed the off-diagonal matrix has
row sums \(o_\Phi(1)\) by rapid Fourier decay and
\(T|\log(n/m)|\ge T^{1/4}|n-m|\). The diagonal factors across
disjoint prime blocks. For the Taylor factors, take absolute values
before extracting coefficients and drop the degree cut. At \(p\)
the bound is \(|A_p|/(2\sqrt p)\), and at \(p^h,\ h\ge2\) it is
\(p^{-h/2}[z^h]\exp(3z+3z^2/2)\). The latter squares sum to
\(O(p^{-2})\). Thus the product of these diagonals is
\[
 \ll\exp\left(\sum_{p\le T}\frac{|A_p|^2}{4p}\right)
 \ll L^{6/4}\prod_{i<j}|\zeta(1+1/L+i(a_i-a_j)/L)|^{1/2}.
\]
The last comparison follows by the Euler product. Replacing \(1/p\)
up to \(T\) by \(p^{-1-1/L}\) on all primes costs \(O(1)\) by
partial summation with the prime number theorem, and higher powers
cost \(O(1)\). For fixed \(a\), the Laurent expansion gives the
factor in (F31) after division by \(L^9\), since \(6/4+15/2=9\).

For the extra bad block the diagonal costs at most
\(r_j!(C/K_j^2)^{r_j}\) by the multinomial formula and the bounded
sum of \(1/p\) in that block (\(c_j/c_{j-1}=2\)).
Even multiplied by \((J-j+1)e^{12/c_j}\) this sums to \(O(1)\).
Indeed \(r_j/K_j^2\le\sqrt{c_j}/10\), so the exponential is
absorbed with a factor \(\exp(-1/c_j)\) to spare for small \(c_*\).
On the good set \(c_J>c_*/2\).

Finally the square-prime part is \(O(l)\) and \(K_1=l^{3/2}\).
For each first-block prime sum take the \(2r\)-th moment with
\(r=\lfloor c l^2\rfloor\) and small fixed \(c>0\). Its \(r\)-th
power has length \(\le T^c\). On \([T,2T]\) its mean square is
\(\ll r!(Cl)^r\) by the same diagonal estimate with a fixed smooth
majorant. The measure where the first block is bad is therefore
\(\ll JT(4Cr l/K_1^2)^r\ll T\exp(-c' l^2)\).
By Hölder and Harper's Theorem 1 with \(k=6\), the integral of the
square of the original product on the window support is
\(O(TL^{36})\). Cauchy–Schwarz discards this bad set even after
the fixed factor \(\|\Phi\|_\infty/I_\Phi\). This proves (F31).
\(\square\)

### Crossing the spread face

**Proof of (F29).** Replace \(\rho(q/\epsilon)\) by
\(\rho(-q/\epsilon)\) to form \(\psi_-\). Both supports stay in
\(\Omega\). For the minus sign \(z-x>1/2\), so Wang (3) and (6)
give
\[
  \Re\langle P_{V\psi_-},P_g\rangle_T=\int\psi_-h_g+o(1).
\]
The two model integrals differ by \(O_g(\epsilon^{d+1})\).
Change \(q\) to \(-q\) with the other two coordinates fixed and
use smoothness of \(h_g\) on this compact patch. This follows, for
example, from the alternant formula and Fourier inversion, with
divided differences at coincident shifts.

For the physical difference set \(f=V(\psi_+-\psi_-)\).
Wang §5.3 in normalized norm and (F31) bound
\(\limsup_n|\langle P_f,P_g\rangle_T|\) by a constant times
\[
  \int_{\mathbb R^6}|\widehat f(a')\widehat g(a'')|
                  \prod_{i<j}[a_i-a_j]^{-1/2}\,da,\qquad
                  a=(a',a'').                                 \tag{F32}
\]
Indeed the phase in the two products cancels and Hardy's functions
are real. Pass the limsup through the integral at **fixed** width
using the polynomial majorant of Wang §5.1 and Schwartz decay.
Only the majorant for this passage may depend on the window.
The three derivatives in \(V\) supply exactly
\(\prod_{1\le i<j\le3}|a_i-a_j|\) in absolute value.

Use a fixed compact plateau in \(x,y,z\) around both supports.
Before applying \(V\), Fourier invert the thin factors, leaving
the plateau times \(b\) as a fixed smooth function. Thus the
frequencies in (F32) are a rapidly decreasing perturbation of
\[
             (\tau,\sigma,-\tau,0,0,0),
\]
where \(\tau\) is dual to \(q\), and \(\sigma\) dual to \(y-1/2\)
is absent (zero) for \(d=1\). More precisely the convolution with
the absolute transforms of the fixed functions costs a bounded
factor after replacing each difference or derivative factor by
its bracket at this vector. Indeed
\([u]/[v]\le [u+v]\le [u][v]\), so the loss is polynomial in the
perturbation. The thin factors cost at most
\[
  C_A\epsilon^d\min(1,\epsilon|\tau|)
        [\epsilon\tau]^{-A}[\epsilon\sigma]^{-A}
\]
for each \(A\), by the zero integral of \(\rho(t)-\rho(-t)\).
Combining the derivatives and (F31) costs at most
\[
 \frac{[2\tau]^{1/2}[\tau-\sigma]^{1/2}[\tau+\sigma]^{1/2}}
      {[\tau]^3[\sigma]^{3/2}}
 \ll [\tau]^{-3/2}[\sigma]^{-3/2}
          +[\tau]^{-5/2}[\sigma]^{-1/2}.
\]
This bound includes collisions. In the first term the \(\tau\)
integral with the minimum costs \(O(\sqrt\epsilon)\), by splitting
at \(1/\epsilon\), and the \(\sigma\) integral costs \(O(1)\).
In the second the respective costs are \(O(\epsilon)\) and
\(O(\epsilon^{-1/2})\) using \(A=2\). For \(d=1\) omit the
\(\sigma\) integral. This proves (F29). \(\square\)

### Order at zero and the second projection

With \(g=G_3\) the model in (F29) is \(J_{\psi_+}\). Fix
\(\epsilon\) so the error is at most \(J_{\psi_+}/2\) in limsup.
For (3) the cubic representative in the
[marked-pairing proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#3-exact-arithmetic-target-for-lemma-21)
differs by \(o(1)\) in norm, so its zero-shift identity (8) with
the entire coalesced polar part gives (10). For (F28) the same
conclusion about the normalized remainder follows from (C8).
Neither conclusion requires a limit at a fixed positive width.

For a fixed mark the first derivatives of \(B_T\) on the real unit
box are bounded in limsup independently of the selected scale and
window. In fact (F32) applies to complex symbols by the same norm
inversion, and differentiation inserts \(i(u_j-1/2)\) in the
modulated plateau. The transforms have a common Schwartz majorant
there. Alternatively use (F32) at each fixed shift and pass from
finite nets by the locally uniform bounds of §8 on each sequence.
Consequently on any subsequence with \(B_T(0)\to0\) the integrated
square would have limsup \(O(\delta^5)\). Conversely a lower bound
exceeding that order as \(\delta\downarrow0\) forces
\(\liminf|B_T(0)|>0\). Here the real lower bound above gives
\(\liminf_n\inf_{|\alpha|_\infty\le\delta}|B_T(\alpha)|
\ge J_{\psi_+}/4\) for all sufficiently small \(\delta\).
This proves (F30), with the matching order upper bound by boundedness.

Put \(C_T=P_{V\psi_+}\). By the proof of (F23), its norm squared
tends to \(N_{\psi_+}\) and its old projection tends to zero.
Indeed the crossed lengths satisfy (F24), and one could also use
Wang (6) directly since \(x<1/4\). Thus (F30) holds for the
integrated gain (F4) with the right side divided by \(N_{\psi_+}\)
by the comparison in §8. At zero itself
\[
 \liminf_n g_T(\zeta^3,C_T)\ge J_{\psi_+}^2/(4N_{\psi_+}).
\]
All statements persist with the rotated \(Y\) of (F19) and in
the stated order of exhaustion.

### What the permutations recover

Write \(\mathcal Q_T(f,g)=K_T(f,g)+9!\int_{E_*} h_fh_g\) for
Wang's real residual form. For \(\psi=\psi_+\) and
\(\psi^J=\psi\circ J\), the two cubics with symbols \(V\psi,V\psi^J\)
have limiting diagonal \(9!N_\psi\) each and zero mixed limit in
this form. Their traces are separated. Simultaneous reflection and
permutation in Wang §5 give identical real pairings with \(G_3\)
up to \(o(1)\). Here the reversal of the three coordinates and
the three signs from reflection cancel in \(V\). Positivity on
\(G_3-J_\psi(V\psi+V\psi^J)/(2N_\psi)\) now gives
\[
   \liminf_n\mathcal Q_T(G_3,G_3)
       \ge 2\cdot9!\,J_\psi^2/(4N_\psi).                       \tag{F33}
\]
In the constant-row split of (11) this doubles the certified gain
for that row. The ten groupings describe the same sixfold defect.
The factor two comes from the two orthogonal tests alone.

In fact the whole certificate contributes to first order. Write
\(g_i\) for its fixed real polynomial rows with plateau, \(w_i(r)\)
for the corresponding weight \(1\) or \(4-(4r-6)^2\), and
\(W=9!\sum_i w_i h_{g_i}^2\). For either family let \(a_\epsilon\)
be its bump product with \(0\le a_\epsilon\le1\). Then
\[
 \liminf R(T)\ \ge\ C_{19}+
 \int_{\Omega} (2a_\epsilon-a_\epsilon^2)(p)\big(W(p)+W(Jp)\big)\,dp
 - O(\epsilon^{d+1/2}).                                        \tag{F34}
\]
To see this apply the weighted form of Wang (7) to each row minus
the two cubics with marks \(a_\epsilon h_{g_i}\) and
\((a_\epsilon\circ J)h_{g_i}\). The mixed terms use (F29) with
the fixed smooth profile factor absorbed into the plateau and
\(w_i g_i\) in the other slot. Use reflection for the second
mark. Multiplication by a trace function commutes with \(V\)
and moves between slots by Wang (2). The weighted self-pairings
are the model ones by (6), and the cross term vanishes by trace
separation. Expand and sum as in Wang Proposition 7.1, then use
his §3. Both contributions to the integral have order \(\epsilon^d\)
because the even unweighted block is positive definite and contains
the constant coordinate. One can thus recover arbitrarily close
to the full fraction of the cost on these thin boxes and their
reflections, choosing bump products close to one in rescaled
volume **before** choosing the width. This does not give the
fixed full-box integral of (3).

In particular the gain can be combined with the
[trace extraction in the lower-bound proof](SIXTH_ZETA_MOMENT_LOWER_BOUND.md#6-a-numerical-gain-from-permuting-five-slots)
by applying (F34)'s row calculation only to the positive definite
remainder, using its cost in place of \(W\) in the integral.
The extracted rows receive only their separate numerical gain.

The pairing on the original (F22) remains open. Its spread gap is
bounded away from zero, so the small error relative to the main
term in (F29) is unavailable. The middle-third deletion in
[ShellMoments](SIXTH_ZETA_MOMENT_POSITIVITY.md#2-a-positive-measure-on-each-shell)
would give the exact mixed model for either new box since the
marks and their reflections miss that third. These recovered rows
alone therefore do not determine the middle contribution or prove
(F16). The lower constant 42 and the asymptotic remain open.

## 10. A regrouping without a shifted upper bound

There is a separate way to pass to zero on the lower face using
only Wang's estimates. It gives one fixed nonnegative mark for all
subsequences with a prescribed bound on the local moment, including
all local lower limits at most 42. The width here may depend on that
bound. This distinction matters for arbitrary windows.

**Proposition LowerFacePairing.**
Fix nonzero nonnegative smooth bumps \(\lambda,\mu,\eta\) compact in \((1,2),(-1,1),(.538,.542)\),
respectively. For small fixed \(\epsilon>0\) put
\[
 \psi=\lambda((x-.10)/\epsilon)\mu((y+z-1.10)/\epsilon)\eta(y).
\]
On every selected subsequence with
\(\limsup 9!\|\zeta^3\|_T^2\le M<\infty\),
\[
 \limsup|\Re B_T(0)-J_\psi|\ll (1+\sqrt M)\epsilon^{5/2},
 \qquad J_\psi,N_\psi\asymp\epsilon^2.                          \tag{F35}
\]
Indeed \(3x+r-1.5\) lies between \(3\epsilon\) and \(9\epsilon\)
and all other fifth-cell inequalities hold with room, including
\(k>.638\). The self-defect vanishes by \(x<1/4\). Thus (F30) and
(F33) follow here too for sufficiently small width depending on
\(M\). For the derivative bounds use Wang §5.3 and Hölder with
the local bound \(M\) after taking the height limit, as in (C6).

**Proof.** Denote the other three slots by \(w=1-v\).
On (C5), \(x+.5-w_i\ge0\) and their sum is \(3x+r-1.5\).
Hence all \(w_i=.6+O(\epsilon)\). Insert identical smooth cutoffs
of \((w_i-.6)/\epsilon\), one on \([-10,10]\), by support.
In \(V\psi\) the factor \(\partial_3-\partial_2\) differentiates
only \(\eta\). Expanding the other two factors costs at most
\(\epsilon^{-2}\) in a bounded number of product terms. Permute
into triples
\[
                   (x,w_1,w_2)\quad\text{and}\quad(y,z,w_3).
\]
Write each term after extracting the scalar as \(K_T(a,b)\)
with the second triple reflected as in Wang (3). Both symbols
have bounded Fourier \(L^1\) norm by affine scaling, using \(y,y+z\)
as independent variables. Thus \(\limsup\|P_b\|_T\ll\sqrt M\)
by Wang §5.3, translation of the window and Hölder as in (C6).
Also \(\|h_b\|_2=O(1)\).

Now \(K_T(a,a)=o(1)\) since \(x\) and its reflected copy differ
by more than \(1/2\). On \(E_*\) a shape \(p\) contributing to
\(h_a\) has \(p_1\le .1+O(\epsilon)\), \(p_3\ge .6-O(\epsilon)\)
and \(p_3-p_1\le1/2\). Its trace is \(1.3+O(\epsilon)\).
Thus all three coordinates are within \(O(\epsilon)\) of
\((.1,.6,.6)\). The kernel satisfies
\(\kappa(p;u)\le(u_1-p_1)_+\) by Wang §2.1, and its integration
area on the symbol support is \(O(\epsilon^2)\).
Consequently \(\|h_a\|_{L^2(E_*)}\ll\epsilon^{9/2}\).
Apply Cauchy–Schwarz to a subsequential limit of the two-by-two
positive form \(\mathcal Q_T\), and also to its model term on \(E_*\).
This gives \(\limsup |K_T(a,b)|\ll(1+\sqrt M)\epsilon^{9/2}\).
Restoring \(\epsilon^{-2}\) proves (F35). \(\square\)

## 11. Exact checks

From the repository root run
`python3 -I -B -S research/arithmetic/check_sixth_numerators.py`
with CPython 3.12.3, standard library only. The [checker](check_sixth_numerators.py)
uses rational interpolation after clearing the Laurent denominators
in the parity gap and prime-law computations. It checks the scalar
endpoint mixture and the coefficients of the normalizing mass.
For \(p=2,3,5,7,\ 1\le q\le24,\ 0\le m<pq\) it also checks the
residue multisets for dilation and the complete sum, including
the failure of the coprime dilation at \(p\mid q\). All 5,100 cases
pass.

For (F22) the same command checks all eight corners, all reflected
traces, the 64 pairs of corners and the exponent margins in (F26)
at \(\beta=.530,\gamma=.001\). It checks equality in the last
exponent at \(207/389,\gamma=0\) and failure at \(2/3,\gamma=0\).
The inequalities for the box are affine. For its mass, expand
\(\Delta^2/4\) by two three-by-three determinants and integrate each
monomial by the power rule. The checker also obtains the displayed
fraction by applying the weights \((7,32,12,32,7)/90\) at five
equally spaced points on each interval and multiplying by volume.
These weights integrate degrees zero through four exactly, which
suffices in each coordinate. Both computations agree.

These are finite algebra checks. The analytic proofs are internal,
with no claim of independent review or formal verification.
