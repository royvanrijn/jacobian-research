# Inverse moments of gaps between quadratic-form values

Fix a negative discriminant \(d\) and let \(E\) be the positive integers
represented by one genus \(R\), or by one class in \(R\), of primitive
positive definite binary forms of discriminant \(d\). List the values as
\(e_1<e_2<\cdots\), and write \(N_E(X)=\#\{j:e_j\le X\}\),
\(\rho=N_E(X)/X\) and \(s_X=1/\rho\). Let \(G_X=\rho(e_{j+1}-e_j)\)
under uniform sampling of \(j\) with \(e_j\le X\). Write
\(S(h)=\mathfrak S_R(\{0,h\})\) for Heimrath's normalized singular
series, which is the same for the genus and its classes. The proofs
below use Bernays' asymptotics, the prime-square upper bounds, and the
logarithmic-shift pair estimate only where indicated.
[Counting and local normalization](HEIMRATH_POISSON_QUADRATIC_FORMS.md)
· [Logarithmic-shift pairs](HEIMRATH_CORRELATION_BRIDGES.md#statement)

## Uniform small-gap estimates

For all sufficiently large \(X\), uniformly for \(0<t\le1\),
\[
 \Pr(G_X\le t)\ll_d t. \tag{1}
\]
This estimate is unconditional. Write \(P_X(h)=\sum_{n\le X}
1_E(n)1_E(n+h)\) and \(A_X(h)=\#\{j:e_j\le X,\ e_{j+1}-e_j=h\}\).
Then \(A_X(h)\le P_X(h)\). The upper sieve in equation (1) of the
averaged-moments note and the bounded divisor-product mean give, with
\(L=\log X\),
\[
 \sum_{h\le H}P_X(h)\ll_d H(X/L+X^{1/20}).
\]
Apply this with \(H=\lfloor ts_X\rfloor\), and use
\(N_E(X)\asymp_d X/\sqrt L\) and \(s_X\asymp_d\sqrt L\). When
\(H=0\) there are no such gaps. Consequently for \(0<\sigma<1\),
integrating (1) gives
\[
 \mathbb E[G_X^{-\sigma}1_{G_X\le t}]
  \ll_{d,\sigma}t^{1-\sigma},\qquad 0<t\le1.
\]
In particular these inverse powers are uniformly integrable. Any weak
limit of \(G_X\) fixes the corresponding limiting expectations.
[Upper bounds and collision-product means](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)

We also use the sharper comparison between all forward pairs and
nearest-neighbour pairs. Every pair of gap \(h\) that is not consecutive
has at least one intervening represented value, whence
\[
 \sum_{h\le H}(P_X(h)-A_X(h))
 \le \sum_{0<u<h\le H}\sum_{n\le X}1_E(n)1_E(n+u)1_E(n+h)
 \ll_d H^2(XL^{-3/2}+X^{1/20}). \tag{2}
\]
The bound uses the same upper sieve with one coordinate fixed at zero.
Partial summation gives the bound \(O_d(H(XL^{-3/2}+X^{1/20}))\) when
the summands on the left are divided by \(h\). For \(H=\lfloor ts_X\rfloor\)
this weighted difference divided by \(N_E(X)\rho\) is \(O_d(t)\)
uniformly for \(0<t\le1\). [Fixed-anchor divisor-product mean](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)

## A power-saving mean for the normalized local series

Let \(B\) be the primes dividing \(2d\), \(r=\#B\), and let \(\mathcal I\)
be the inert primes outside \(B\). Then
\[
 \sum_{1\le h\le H} S(h)=H+O_d\bigl(H^{1-1/(r+1)}\log(2H)\bigr).
 \tag{3}
\]
This is an unconditional two-point specialization. At \(p\in\mathcal I\)
let \(k=v_p(h)\). The unnormalized pair density is
\(\frac p{p+1}(1-p^{-(k+1)})\). For \(k=0\) the two sets of odd
valuations are disjoint, and for \(k=1\) only the unit residues
contribute. For \(k\ge2\) the density is \(1-1/p\) plus \(p^{-2}\)
times the density at \(k-2\), by factoring out \(p^2\) on the
nonunit acceptable residues. This proves the formula. Thus
\[
 S(h)= C_{\mathcal I} F(h)\sum_{\substack{m\mid h\\p\mid m\Rightarrow p\in\mathcal I}}\frac1m,
 \qquad C_{\mathcal I}=\prod_{p\in\mathcal I}(1-p^{-2}),
 \qquad F(h)=\prod_{p\in B}\lambda_{\{0,h\}}(p).
\]
At primes outside \(B\cup\mathcal I\), the local factors are one.
For a parameter \(M\ge2\), truncate the factors of \(F\) at the
least powers \(p^a\ge M\). The resulting product is bounded in
terms of \(d\), has period \(Q\ll_d M^r\), and has mean one
over a period by the anchored identity (4) of the averaged-moments
note. The approximation error is \(O_d(M^{-1})\) uniformly in \(h\)
by local regularity. Since each \(m\) supported on \(\mathcal I\)
is coprime to \(Q\), the mean over multiples of \(m\) up to \(H\)
gives
\[
 \sum_{j\le H/m} F(mj)=H/m+O_d(H/(mM)+Q).
\]
Sum with weight \(1/m\). The completed main term equals \(H\),
because \(C_{\mathcal I}\sum_m m^{-2}=1\), with \(m\) supported
on \(\mathcal I\). Its tail is \(O(H\sum_{m>H}m^{-2})=O(1)\).
The remaining error is \(O_d(H/M+M^r\log(2H))\), giving (3)
with \(M\asymp H^{1/(r+1)}\).
[Local regularity and convergence](HEIMRATH_POISSON_QUADRATIC_FORMS.md#local-regularity-and-singular-series-convergence)
· [Anchored identity](HEIMRATH_POISSON_MOMENTS.md#singular-series-averages-with-fixed-anchors)

In particular the arithmetic constant
\[
 c_R=\lim_{H\to\infty}\left(\sum_{h\le H}\frac{S(h)}h-\log H\right)
 \tag{4}
\]
exists by partial summation. The series \(\sum_{h\ge1} S(h)/h^\sigma\)
converges and is positive for every \(\sigma>1\), by (3) and
nonnegativity. The Gaussian comparison is Smilansky's pair factors and
Theorem 1 for the weighted mean in that case.
[Smilansky, equations (1.2)–(1.3) and Theorem 1](https://arxiv.org/abs/1208.2419)

## Critical and larger inverse powers under the pair inputs

Assume the ZF and G inputs of the logarithmic-shift pair theorem. Then
\[
 \begin{split}
 \mathbb E G_X^{-1}&=\log s_X+O_d(1),\\
 \lim_{X\to\infty}\rho^{\sigma-1}\mathbb E G_X^{-\sigma}
  &=\sum_{h\ge1}\frac{S(h)}{h^\sigma}\qquad(\sigma>1).
 \end{split}\tag{5}
\]
In the first line the leading term is \(\tfrac12\log\log X\).
To prove the first line and track the bounded term, fix \(0<t\le1\).
Uniformity of the pair theorem through \(h\le\lfloor ts_X\rfloor\)
gives
\[
 \frac{1}{N_E(X)\rho}\sum_{h\le ts_X}\frac{P_X(h)}h
   =\log s_X+\log t+c_R+o_{d,t}(1).
\]
Indeed \(N_E(X)\rho=b(d)^2X/L\,(1+O_d(L^{-\eta_d}))\) for some
\(\eta_d>0\), by the Bernays error and class comparison. The cumulative
pair error divided by \(N_E(X)\rho\), after the harmonic summation,
is \(O_d(L^{-\delta_m}\log(2s_X))=o(1)\), by the bounded collision
means. Apply (4) to the main term. By (2) we therefore have
\[
 \mathbb E[G_X^{-1}1_{G_X\le t}]-\log s_X
  =c_R+\log t+O_d(t)+o_{d,t}(1). \tag{6}
\]
The part \(G_X>1\) is bounded by one, proving the first line of (5).

For \(\sigma>1\), each fixed \(h\ge1\) has
\(A_X(h)/(N_E(X)\rho)\to S(h)\) by the pair theorem and the
fixed-shift triple upper bound. Through \(h\le s_X\) the pair upper
sieve gives \(A_X(h)/(N_E(X)\rho)\ll_d J_2(h)+L X^{-19/20}\),
where \(J_2\) is defined in the averaged-moments note. The
weighted tail of this envelope beyond any fixed \(H_0\) tends to zero
uniformly as \(H_0\to\infty\), because \(J_2\) has bounded mean
and \(\sigma>1\). For \(h>s_X\) the scaled contribution is at most
\(\rho^{-1}s_X^{-\sigma}=\rho^{\sigma-1}\). This gives the second line
of (5). The same argument for the upper bounds by themselves gives the
upper orders in both lines without ZF or G.

There is a corresponding implication for a limiting gap law. Under
the same pair inputs, if \(G_X\) converges in law to \(\nu\) along a
subsequence, along that subsequence
\[
 \lim_{X\to\infty}(\mathbb E G_X^{-1}-\log s_X)
  =c_R+\lim_{t\downarrow0}
      \left(\log t+\int_{(t,\infty)}\frac{d\nu(u)}u\right). \tag{7}
\]
At fixed \(t\), the unweighted pair theorem and (3) give
\(\sum_{h\le ts_X}P_X(h)/N_E(X)\to t\). Equation (2) bounds the
difference from the nearest-neighbour probability by \(O_d(t^2)\).
Thus \(\nu((0,t])=t+O_d(t^2)\) at continuity points. There is no atom
at zero by (1). Extend the estimate to all small \(t>0\) by monotonicity
and right-continuity. Integration by parts now shows that the finite part
in (7) exists. For each fixed continuity point \(t>0\), the tail
expectation in (7) passes to the limit by weak convergence, since
the integrand is bounded and its only discontinuity is
at \(t\). Letting \(t\downarrow0\) in (6) proves (7).
[Nearest-neighbour bounds](HEIMRATH_CORRELATION_BRIDGES.md#a-small-window-bound-for-nearest-neighbour-gaps)

If \(\nu\) is unit exponential, the finite part is
\(\Gamma'(1)=-\gamma_{\rm E}\), as follows by integrating
\(e^{-u}\log u\) by parts. In the Gaussian case \(d=-4\), one can
make \(c_R\) explicit. Formula (CK.1) shows, with \(q=2^{-z}\), that
the quotient \(\sum_{h\ge1} S(h)h^{-z}/\zeta(z)\) is
\[
 (1+q-3q(1-q)/(2-q))
 \prod_{p\equiv3\bmod4}\frac{1-p^{-2}}{1-p^{-1-z}}
 \qquad(\Re z>1).
\]
The dyadic factor sums the exact weights \(W_2(2^k)\) from (CK.1).
The quotient equals one at \(z=1\), and differentiation gives
\[
 c_{-4}-\gamma_{\rm E}
   =-\frac{\log 2}{3}-\sum_{p\equiv3\bmod4}\frac{\log p}{p^2-1}.
\]
For this identification, subtract \(\zeta(z)\) from the normalized
series and let \(z\downarrow1\). Partial summation and (3) identify
the limit with \(c_{-4}-\gamma_{\rm E}\), and the Euler product
identifies it with the derivative of the quotient at one.
[The Gaussian factors in (CK.1)](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#1-statement-and-imported-inputs)

## Positive powers in orders of the Gaussian field

If \(d=-4f^2\) for a fixed positive integer \(f\), the normalized
gap powers \(G_X^\gamma\) are uniformly integrable for every fixed
\(-1<\gamma<2\), unconditionally. For \(1\le r<2\), Plaksin's
Theorem 1 bounds the sum of \(r\)-th powers of Gaussian norm gaps
with starts up to \(X\) by \(O_r(X(\log X)^{(r-1)/2})\).
The original paper and the later correction together supply this
input. [Plaksin, Theorem 1](https://doi.org/10.1070/IM1988v031n01ABEH001054)
· [Plaksin, correction](https://doi.org/10.1070/IM1993v041n01ABEH002256)

For a fixed form \(Q\) in the class or genus, its value set contains
the Gaussian norm values multiplied by the fixed integer \(af^2\), where
\(a\) is the leading coefficient. The norm calculation is given in
equation (8) of the short-interval bounds note. Each gap of the dilated
norm set subdivides into gaps of \(E\). For \(r\ge1\), the sum of
\(r\)-th powers of the subgaps is at most the \(r\)-th power of the
original gap by convexity. Including a gap with start at most \(X\)
allows its right endpoint beyond \(X\), as in Plaksin's bound. The
finitely many initial gaps before the first dilated norm contribute
a constant. Scaling by \(af^2\) and applying Bernays' density therefore
gives \(\sup_{X\ge X_0}\mathbb E G_X^r<\infty\) for each \(1\le r<2\).
Take \(r>\max(1,\gamma)\) for positive \(\gamma<2\). For negative powers
use (1). [The norm-dilate containment and gap comparison](HEIMRATH_CENTERED_CANCELLATION.md#3-void-probabilities-and-gap-power-bounds-for-individual-forms)

## Moments of the distance to the \(r\)-th following value

For fixed \(r\ge1\) put \(G_{X,r}=\rho(e_{j+r}-e_j)\), with the same
represented-start sampling. For fixed \(d,r\), uniformly for sufficiently
large \(X\) and \(0<t\le1\),
\[
 \Pr(G_{X,r}\le t)\ll_{d,r} t^r.\tag{8}
\]
Indeed this event requires at least \(r\) distinct positive offsets in
\([1,\lfloor ts_X\rfloor]\). Count each such tuple with an actual anchor
at zero by the \((r+1)\)-slot upper sieve. The fixed-anchor collision
product has total \(O_r(H^r)\) with \(H=\lfloor ts_X\rfloor\), so
the probability is at most
\(O_{r,d}(H^r[X L^{-(r+1)/2}+X^{1/20}]/N_E(X))\). This is (8).
If \(H<r\), the event is empty. Integrating (8) gives uniform
integrability of the powers \(G_{X,r}^{-\sigma}\) for \(0<\sigma<r\).

For each fixed \(r\), the positive power uniform integrability also
extends from the first gap to \(G_{X,r}\). For any admissible \(p>1\),
use \((g_j+\cdots+g_{j+r-1})^p\le r^{p-1}\sum_{i=0}^{r-1}g_{j+i}^p\).
For large \(X\) the mean on the right is bounded by the gap-power upper
bound with starts up to \(2X\), since Bernays gives at least \(r\)
values between \(X\) and \(2X\). This gives uniform integrability for
all powers \(-r<\gamma<3/2\) for arbitrary fixed \(d\), and for
\(-r<\gamma<2\) when \(d=-4f^2\). In particular the single-window
Poisson hypothesis for all lengths, with no joint-process assumption,
would give
\[
 \mathbb E[G_{X,r}^{\gamma}]\longrightarrow
 \frac{\Gamma(r+\gamma)}{\Gamma(r)}
\]
over these ranges, using the Gamma marginal from (P.2) and the
represented-start count laws. [General positive gap-power bounds](HEIMRATH_CENTERED_CANCELLATION.md#3-void-probabilities-and-gap-power-bounds-for-individual-forms)
· [Following-neighbor marginals](HEIMRATH_PALM_TRANSFER.md#the-finite-difference-in-window-length)

## The fixed-tuple input for higher inverse moments

Fix \(r\ge2\) and \(\sigma>r\). Assume only the fixed-tuple asymptotic
\(\rho_{r+1}(\mathbf h;X)=\rho^{r+1}(\mathfrak S_R(\mathbf h)+o(1))\)
for each distinct fixed \((r+1)\)-tuple. For a class the same assumption
on its genus suffices by the pointwise class comparison. Then
\[
 \lim_{X\to\infty}\rho^{\sigma-r}\mathbb E[G_{X,r}^{-\sigma}]
  =\sum_{h\ge r}\frac{1}{h^\sigma}
     \sum_{0<u_1<\cdots<u_{r-1}<h}
          \mathfrak S_R(\{0,u_1,\ldots,u_{r-1},h\}). \tag{9}
\]
For fixed \(h\) count pairs of represented endpoints and choose
\(r-1\) represented intermediate offsets. This counts a gap to the
\(r\)-th following value exactly once when there are exactly \(r-1\)
intermediate values. The overcount from any additional intermediate
value is \(O_{h,d}(X L^{-(r+2)/2})\) by the \((r+2)\)-slot upper
sieve and the finite union over such tuples. Dividing by
\(N_E(X)\rho^r=X\rho^{r+1}\) gives the inner constant in (9).
To pass to the sum, (8) bounds the accumulated counts of distances
\(h\le H\le s_X\), divided by \(N_E(X)\rho^r\), by \(O(H^r)\).
Partial summation bounds the weighted tail above any fixed \(H_0\)
and below \(s_X\) by \(O(H_0^{r-\sigma})\). The tail \(h>s_X\)
is at most \(\rho^{\sigma-r}\). This proves convergence and shows
that fixed shifts suffice for this inverse statistic.
[Fixed-order correlations transfer between genus and class](HEIMRATH_CLASS_CORRELATIONS.md#consequences-for-correlations-moments-and-patterns)
