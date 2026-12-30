# Rational Fourier tests for the sixth moment

There are two different ways a second projection can fail. The auxiliary
vector can have positive norm and almost no correlation with the source.
Or its norm can go to zero with precisely the part of the source one
wants to detect. The following experiments vary the **numerator**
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
* A centered divisibility test gives a nonnegative sum of squares with a
  precise lower threshold sufficient for 42. The threshold is **open**.
  Neither strict positivity of a central cubic for zeta nor an improvement
  of the [current lower bound](SIXTH_ZETA_MOMENT_LOWER_BOUND.md) follows here.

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

## 7. Exact checks

From the repository root run
`python3 -I -B -S research/arithmetic/check_sixth_numerators.py`
with CPython 3.12.3, standard library only. The [checker](check_sixth_numerators.py)
uses rational interpolation after clearing the Laurent denominators
in the parity gap and prime-law computations. It checks the scalar
endpoint mixture and the coefficients of the normalizing mass.
For \(p=2,3,5,7,\ 1\le q\le24,\ 0\le m<pq\) it also checks the
residue multisets for dilation and the complete sum, including
the failure of the coprime dilation at \(p\mid q\). All 5,100 cases
pass. These finite checks address algebra only. The analytic proofs
are internal, with no claim of independent review or formal verification.
