# The multiplicity tail and entropy of square-full ratios

For ordered square-full triples, the number of ordered pairs sharing a ratio has an unconditional three-term expansion. The [square-full ratio estimates](SQUAREFULL_RATIO_MULTIPLICITIES.md) also give results on multiplicity and sampling. The multiplicity profile has two lower-order terms with opposite signs. The probability that two independent uniform triples have the same ratio decays as a positive constant times \((\log X)^{-2}\). For fixed fullness orders all at least three, this probability has a positive limit.

The global square-full estimates use the [large-cube tail](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four) with the stated power saving, supplied for instance by \(\mathrm V_4\). The higher-order quotient law retains its separate hypotheses. The expansion of the coefficient series \(F\) itself needs only the local conic results and a classical square-full counting theorem. The entropy arguments do not require the new terms of \(F\).

## The coefficient series and the observed tail

Count ordered positive square-full triples \(a+b=c\le X\). Let \(M_X(z)\) be the multiplicity of \(z=a/c\), \(B_r(X)=\#\{z:M_X(z)\ge r\}\), and \(A(X)=\sum_z M_X(z)\). For \(z=u/w\in(0,1)\) in lowest terms, \(d\) is the product of primes of valuation one in \(u(w-u)w\). The least representative has height \(H(z)=d^2w\). Its allowable multipliers are the positive integers square-full outside \(d\), in increasing order \(m_{d,r}\). Write \(N_d(U)\) for their count through \(U\), taken as zero for \(0<U<1\). Thus \(M_X(z)=N_d(X/H(z))\).

Use the [weights of the least representatives](SQUAREFULL_RATIO_MULTIPLICITIES.md#separating-the-gcd-on-a-fixed-conic) \(b_d\ge0\), indexed by squarefree \(d\). We have \(b_1>0\) and \(\sum_d b_d d^\alpha<\infty\) for \(0<\alpha<1/2\). The [uniform estimate](SQUAREFULL_RATIO_MULTIPLICITIES.md#uniformity-in-the-multiplicity-threshold) gives, for \(1\le r\le\sqrt X\), \(T=X/r^2\) and \(\delta=1/132\),
\[
 B_r(X)=\sqrt T\left(F(r)+O_\varepsilon(T^{-\delta+\varepsilon})\right),
 \qquad F(r)=\sum_d b_d\,r/\sqrt{m_{d,r}} .
\]
Define
\[
 R_d(s)=\prod_{p\mid d}\frac{1+p^{-s}}{1+p^{-3s}},\qquad
 K_d=\frac{\zeta(3/2)}{\zeta(3)}R_d(1/2),\qquad
 L_d=\frac{\zeta(2/3)}{\zeta(2)}R_d(1/3).
\]
Here \(K_d\) is the Euler product of the ratio note, \(C=\sum_d b_d K_d\), and \(L_d<0\) by the alternating zeta series. As \(r\to\infty\),
\[
 \begin{aligned}
 F(r)&=C-C_1r^{-1/3}+C_2r^{-2/3}+o(r^{-2/3}),\\
 C_1&=-\sum_d b_d L_d K_d^{1/3}>0,\qquad
 C_2=\tfrac13\sum_d b_d L_d^2 K_d^{-1/3}>0 .
 \end{aligned} \tag{1}
\]
For \(B_r(X)/\sqrt T\) retain the separate error in \(T\). With \(r\to\infty\) the term of order \(r^{-j/3}\) is resolved for \(r\le X^{1/(44j+2)-\eta}\) with a fixed positive margin \(\eta\) and \(j=1,2\). Indeed, at \(r\le X^a\) it suffices to have \((1-2a)/132>ja/3\), then take \(\varepsilon\) small. This gives the respective thresholds \(1/46\) and \(1/90\), without an endpoint claim.

## From ordinary square-full numbers to the weighted inverse

The Bateman–Grosswald estimate as recorded by [Shiu, (1.1)–(1.3)](sources/shiu-square-full-short-interval-1984.pdf#page=1) is
\[
 N_1(U)=K_1\sqrt U+L_1 U^{1/3}+o(U^{1/6}).
\]
[Suryanarayana and Sita Rama Chandra Rao, Theorem 3.1 and (2.2)](sources/suryanarayana-rao-square-full-1973.pdf#page=3) give a stronger unconditional remainder. Their proof removes the squarefree constraint by Möbius inversion in \(a^2 b^3\), splitting the resulting \(a^2 e^6 f^3\) count at a small multiple of \(U^{1/6}\) in \(e\). Only the displayed little-oh is needed. A big-oh at this exponent would leave the coefficient of \(r^{-2/3}\) undetermined.

The ordinary inverse problem already appears in [De Koninck and Ouellet, Theorem 1 and (5.1)](sources/de-koninck-ouellet-nth-element-2015.pdf#page=8). Their exponents \(1/2,1/3,1/6\) satisfy the upper equality in the hypothesis of Theorem 1. Inverting here in the variable \(r/\sqrt{m_{d,r}}\) will also give the domination needed for the sum over \(d\).

At \(p\mid d\) the allowed local series changes from \((1+p^{-3s})/(1-p^{-2s})\) to \(1/(1-p^{-s})\). Their ratio is the corresponding factor of \(R_d\). Write \(R_d(s)=\sum_n c_d(n)n^{-s}\) by geometric expansion. For every \(\eta>0\),
\[
 \sum_n |c_d(n)| n^{-1/6}
 \le\prod_{p\mid d}\frac{1+p^{-1/6}}{1-p^{-1/2}}\ll_\eta d^\eta,
\]
as each large-prime factor is at most \(p^\eta\). Coefficient comparison gives \(N_d(U)=\sum_n c_d(n)N_1(U/n)\). Let \(E_1(v)\) be the ordinary remainder divided by \(v^{1/6}\) for all \(v>0\). It is bounded, including for \(v<1\) by the zero extension. Consequently
\[
 \begin{aligned}
 N_d(U)&=K_d\sqrt U+L_d U^{1/3}+U^{1/6}E_d(U),\\
 E_d(U)&=\sum_n c_d(n)n^{-1/6}E_1(U/n).
 \end{aligned}
\]
This includes the main-term tails for \(n>U\). We have \(|E_d(U)|+K_d+|L_d|\ll_\eta d^\eta\) and \(E_d(U)\to0\) for each fixed \(d\) by dominated convergence.

Put \(t=r^{-1/3}\), \(m=m_{d,r}\), \(x=r/\sqrt m\). Since all squares are allowed and \(N_d(U)\le K_d\sqrt U\) by the [multiplier formula](SQUAREFULL_RATIO_MULTIPLICITIES.md#multipliers-and-the-constant-c), \(1\le x\le K_d\). Dividing \(N_d(m)=r\) by \(\sqrt m\) gives
\[
 x=K_d+t L_d x^{1/3}+t^2 E_d(m)x^{2/3}.
\]
Thus \(|x-K_d|\ll_\eta d^\eta t\), choosing smaller allowances for individual factors. For fixed \(d\), \(m\to\infty\), \(x\to K_d\), and \((x-K_d)/t\to L_d K_d^{1/3}\). Hence
\[
 \frac{x-K_d-tL_dK_d^{1/3}}{t^2}
 =L_d\frac{x^{1/3}-K_d^{1/3}}{t}+E_d(m)x^{2/3}
 \longrightarrow \frac{L_d^2}{3K_d^{1/3}} .
\]
The right side before taking the limit is \(O_\eta(d^\eta)\) since the cube root is Lipschitz on \([1,\infty)\). The moment of \(b_d\) therefore permits summation of this limit and gives absolute convergence in (1). Both strict signs follow already from \(d=1\).

## Equal-ratio pairs without a product hypothesis

Let \(S_2(X)=\sum_z M_X(z)^2\) count ordered pairs of ordered triples having the same ratio, including identical pairs. Sum over **all** reduced \(z=u/w\in(0,1)\), with \(d=d(z)\) and \(H_z=d^2w\) as above. Unconditionally,
\[
 \begin{aligned}
 S_2(X)&=V_2 X+2V_{KL}X^{5/6}+V_{LL}X^{2/3}+o(X^{2/3}),\\
 V_2&=\sum_z\frac{K_d^2}{H_z},\qquad
 V_{KL}=\sum_z\frac{K_dL_d}{H_z^{5/6}},\qquad
 V_{LL}=\sum_z\frac{L_d^2}{H_z^{2/3}} .
 \end{aligned}
\]
The three series converge absolutely and have signs \(+,-,+\). The expansion also holds for ordered pairs of distinct triples.

To see the exact multiplicity formula, write a representative as \(g(u,w-u,w)\). At each prime at least two reduced entries are units. Thus \(g\) must be square-full, and a valuation one in the remaining entry forces the prime to divide \(g\). These conditions suffice. Equivalently \(g=d^2m\) with \(m\) square-full outside \(d\), so \(M_X(z)=N_d(X/H_z)\). This uses no estimate for the number of ratios of a given multiplicity.

[Heath-Brown, Theorem 1.1](sources/heath-brown-2601.07817v1.pdf#page=3) counts positive square-full triples with unrestricted common divisor. Taking \(\varepsilon<3/1555\) gives
\[
 \#\{z:H_z\le Y\}\le A(Y)\ll Y^{3/5}.
\]
For \(0<\eta<2/15\), since \(d\le\sqrt{H_z}\), the sum of \(d^\eta H_z^{-2/3}\) on \(Y\le H_z<2Y\) is \(O_\eta(Y^{-1/15+\eta/2})\). This is summable on dyadic blocks. The bounds for \(K_d,L_d\) above give absolute convergence, and the signs follow termwise, already strictly for \(z=1/2\).

Subtract \(K_d^2U+2K_dL_dU^{5/6}+L_d^2U^{2/3}\) from \(N_d(U)^2\) and divide by \(U^{2/3}\). For \(U\ge1\) the resulting remainder is
\[
 2K_d E_d(U)+2L_d U^{-1/6}E_d(U)+U^{-1/3}E_d(U)^2.
\]
It tends to zero for fixed \(d\) and is \(O_\eta(d^\eta)\) by the finite-prime convolution above, using \(\eta/2\) for each factor. For \(0<U<1\), the zero count gives the same bound directly since the least subtracted exponent is \(2/3\). Substituting \(U=X/H_z\) and normalizing by \(X^{2/3}\) supplies the summable majorant \(O_\eta(d^\eta H_z^{-2/3})\). Dominated convergence proves the expansion. Removing the diagonal subtracts \(A(X)=o(X^{2/3})\).

### Collision probability

For independent uniform triples the probability of equal ratios is \(S_2(X)/A(X)^2\). The [unconditional lower bound](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#summing-the-conics) \(A(X)\gg\sqrt X\log X\) therefore gives an unconditional \(O((\log X)^{-2})\) upper bound. Assuming just the leading asymptotic \(A(X)\sim(C/2)\sqrt X\log X\) gives the equivalent \(4V_2/(C^2\log^2 X)\). The full uniform multiplicity theorem is unnecessary for this last implication.

## Entropy and collisions for square-full triples

Sample a triple uniformly. Write \(p_X(z)=M_X(z)/A(X)\), \(J=\sqrt X\), \(h=\log J\). All logarithms are natural. For \(s>0\), use \(H_s=(1-s)^{-1}\log\sum_z p_X(z)^s\) for \(s\ne1\) and \(H_1=-\sum_z p_X(z)\log p_X(z)\), with zero mass contributing zero. For each fixed order,
\[
 H_s=
 \begin{cases}
 \tfrac12\log X-\dfrac{s}{1-s}\log\log X+O_s(1),&0<s<1,\\
 \tfrac14\log X+\log\log X+O(1),&s=1,\\
 \dfrac{s}{s-1}\log\log X+O_s(1),&s>1.
 \end{cases}
\]
The proof below also identifies the bounded terms. Use the [two-term total count](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#common-squares-and-the-gcd-distribution) \(A(X)/J=Ch+D+O(X^{-\nu})\) for any fixed \(0<\nu<1/134\). For any function \(f\) with \(f(0)=0\), summing increments gives
\[
 \sum_z f(M_X(z))=\sum_{r\ge1}(f(r)-f(r-1))B_r(X).
\]
We have \(B_r(X)\ll J/r\) for all \(r\). Up to \(J\) this is the uniform estimate with bounded \(F\). Beyond \(J\) use monotonicity, \(B_{\lfloor J\rfloor}=O(1)\), and \(M_X(z)\le JK_d/(d\sqrt w)\ll J\).

**Orders below one.** For \(0<s<1\), the increments of \(r^s\) are \(O_s(r^{s-1})\). Dominated convergence with majorant \(O_s(r^{s-2})\) gives
\[
 J^{-1}\sum_z M_X(z)^s\longrightarrow
 U_s=\sum_{r\ge1}(r^s-(r-1)^s)\frac{F(r)}r>0 .
\]
Thus \(H_s=h-\frac{s}{1-s}\log h+(\log U_s-s\log C)/(1-s)+o(1)\).

**Shannon entropy.** The power saving in the threshold estimate gives a logarithmically weighted error bound. Set \(e_r=B_r(X)/J-\mathbf1_{r\le J}F(r)/r\). For \(0<\varepsilon<\delta\), put \(\beta=2(\delta-\varepsilon)>0\). For \(r\le J\), \(|e_r|\ll_\varepsilon r^{-1}(r/J)^\beta\), and beyond \(J\) the support ends by a constant times \(J\). Dyadic summation therefore gives
\[
 \sum_{r\ge1}|e_r|(1+|\log(r/J)|)\ll1 .
\]
Write \(G=\sum_{r\ge1}(F(r)-C)/r\). The previous \(F(r)=C+O(r^{-1/3})\) suffices for absolute convergence even with an extra \(\log r\). Summing \(e_r\) and using the total count gives
\[
 \sum_r e_r=D-C\gamma-G+O(J^{-1/3}+X^{-\nu}).
\]
The increments of \(r\log r\) are \(\log r+1+O(1/r)\), including \(r=1\) with \(0\log0=0\). In the \(e_r\) contribution replace \(\log r\) by \(h\) at cost \(O(1)\). Using \(\sum_{r\le J}(\log r)/r=h^2/2+O(1)\) gives
\[
 \frac1J\sum_z M_X(z)\log M_X(z)
 =\tfrac12 Ch^2+(C+D-C\gamma-G)h+O(1).
\]
Subtracting the multiplicity-weighted mean of \(\log M_X\) from \(\log A(X)\) yields
\[
 H_1=h/2+\log h+\log C-1-\frac D{2C}+\gamma+\frac GC+O(1/h).
\]
Here \(\log h=\log\log X-\log2\). The constant uses the secondary term of the total count, whereas the stated \(O(1)\) form needs only \(A(X)/J=Ch+O(1)\).

**Orders above one.** For each reduced ratio define \(a_z=K_d/\sqrt{H(z)}\). Then \(M_X(z)/J\to a_z\) and \(M_X(z)/J\le a_z\). Since \(K_d\ll_\eta H(z)^\eta\) and the number of ratios of least height at most \(Y\) is \(B_1(Y)\ll\sqrt Y\), dyadic summation gives \(V_s=\sum_z a_z^s<\infty\) whenever \(s>1\), by choosing \(s(1/2-\eta)>1/2\). Thus
\[
 \sum_z p_X(z)^s\sim\frac{V_s}{(Ch)^s},\qquad
 H_s=\frac{s\log h+s\log C-\log V_s}{s-1}+o(1).
\]
At \(s=2\) this agrees with the [collision probability](#collision-probability) above.

## All three fullness orders at least three

Fix integers \(s_1,s_2,s_3\ge3\), requiring each nonzero prime valuation in entry \(i\) to be at least \(s_i\). For uniform ordered triples with these restrictions, write \(P_X\) for the ratio law. The ratio \(u/w\) in lowest terms determines the primitive quotient \((u,w-u,w)\) bijectively. By [Theorem 6.4 and the tail statement of Corollary 1.2 in the higher-order draft](../../unpublished/powerful-triple-asymptotics/main.tex), \(P_X\) tends in total variation to a discrete probability \(P_\infty\). For some \(\kappa>0\), both laws give \(w>Y\) mass \(O(Y^{-\kappa})\) uniformly for sufficiently large \(X\) and \(Y\ge1\). This uses the \(J=0\) case of that theorem, valid also when the minimum order is three and the maximum is below 18.

The collision probabilities converge to \(\sum_z P_\infty(z)^2>0\), since their difference is at most \(2\sum_z|P_X(z)-P_\infty(z)|\). For Shannon entropy the block \(2^j\le w<2^{j+1}\) contains at most \(4^{j+1}\) ratios. For either law its mass \(u_j\) is \(O(2^{-\kappa j})\), and by concavity its entropy contribution is at most \(u_j\log(4^{j+1}/u_j)\), interpreted as zero at zero. This is \(O((1+j)2^{-\kappa j})\) by monotonicity for small mass. The tail is uniformly summable, so continuity on finitely many blocks proves convergence of Shannon entropy to the finite entropy of \(P_\infty\). Mixed orders with minimum two are outside this comparison.

## Numerical checks

Run the [pair and multiplier checker](verify_squarefull_ratio_tail.py) from the repository root with Python 3.12.3 and mpmath 1.3.0.

~~~sh
.venv/bin/python research/arithmetic/verify_squarefull_ratio_tail.py
~~~

At \(X=10^6\), a sieve excluding valuations equal to one left 2,027 positive square-full integers. Testing every \(a<c\) in this set for square-full \(c-a\) gave 30,105 triples in 4,279 groups indexed by reduced \(a/c\). Squaring the group sizes gave **3,740,275** ordered pairs. Counting both orders with every earlier member of the same group gave **3,710,170** distinct ordered pairs. The difference equals the diagonal count. These exact finite counts do not test the asymptotic error.

At \(r=10^6\), the internal run gave the following results. The last two columns truncate the expansion of \(x\) for the indicated \(d\).

| \(d\) | \(m_{d,r}\) | \(r/\sqrt{m_{d,r}}\) | Two terms | Three terms |
|---:|---:|---:|---:|---:|
| 1 | 215523459072 | 2.154035 | 2.153981 | 2.154038 |
| 2 | 135552789842 | 2.716100 | 2.716016 | 2.716091 |
| 6 | 77546766528 | 3.591023 | 3.590917 | 3.591028 |
| 30 | 44024049520 | 4.766011 | 4.765884 | 4.766060 |

Binary search through \(r^2\) used the exact count \(\sum_e\lfloor\sqrt{U/h_d(e)}\rfloor\) with \(h_d(e)=e^3/\gcd(e,d)^2\) over squarefree \(e\). The cutoff \(e^3\le r^2 d^2\) suffices. Each integer satisfies \(N_d(m-1)=r-1\) and \(N_d(m)=r\). The six-decimal columns agreed at 50 and 90 decimal digits of working precision. These are local checks only and do not estimate the weighted constants.
