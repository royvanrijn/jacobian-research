# One positive law for all high characters after matching a factorial label

At \(p=257\), fix the **actual** boundary and the prescribed low
label. A single random binary mask can be chosen to match that label
exactly and to satisfy a collision estimate simultaneously for every
character of sufficiently high order. In consequence the squared
Fourier amplitudes are small on average along **every** long enough
arithmetic progression with a step of high order. The estimate includes
arbitrary initial frequencies. It yields a restriction on the earlier
carry spectrum at a missed target.

The previous [packing argument](ERDOS_404_MATCHED_INTERPOLATION.md#how-many-separated-phases-can-a-matched-fibre-supply)
can select different witnesses for different characters. Here the
random choices, including the last payment, are fixed before testing
any character. Independent copies of some of the bits occur only in
an inequality for collision probabilities.

## The law and the estimate

Use the [matched interpolation hypotheses](ERDOS_404_MATCHED_INTERPOLATION.md#the-statement).
In particular \(R_0=19,\ R_{i+1}=R_i^3,\ R\le r<R^3\)
for a schedule value \(R\). Assume the earlier all-divisible covers
through \(R-1\) in the polynomial caps. Take \(r\) sufficiently large
and \(N>0\) with \(p^r\mid N\). Use
\[
 \begin{split}
 J(j)&=v_p(j!),\qquad L(t)=p^{\lceil\log_p(4t/\log_p t)\rceil},\\
 W&=pL(r),\qquad w_n=n!/(N-W)!\quad(N-W\le n<N),\\
 D&=J(W-1),\qquad q=p^{D+s},\quad M=p^{r-s},\quad Q=qM,\\
 u&=\lceil\exp(\sqrt{\log r})\rceil,\qquad
 0\le s\le \exp(\sqrt{\log r}),\qquad H_0=p^{\lceil10\log_p u\rceil}.
 \end{split}
\]
Here \(s\) is integral. Write \(e(x)=\exp(2\pi i x)\), and let
\(\|x\|\) denote circular distance to zero in \(\mathbb R/\mathbb Z\).

**Theorem (Simultaneous phase collision at a prescribed label).**
There are probability laws \(\nu_b\) on the high parts \(Z\)
of legal masks with sum \(b+qZ\bmod Q\), one for each \(b\bmod q\),
using none of the independent reserve in the interpolation theorem.
Each projects uniformly on the first \(u\) high digits. For any
fixed \(0<\alpha<1\) there is \(c=c(p,\alpha)>0\) such that,
for every \(a\in\mathbb Z/M\) of additive order \(p^t\) with
\(t>u^{20}\), two independent draws from \(\nu_b\) satisfy
\[
     \Pr\big(\|a(Z-Z')/M\|\le p^{-\alpha t}\big)
                    \ \le\ p^{-c t/\log_p t}.                       \tag{1}
\]
The laws are independent of \(a\) and \(\alpha\). The threshold on
\(r\) may depend on \(\alpha\). The exponent is of the right order
for primitive characters in this window. Equal masks alone contribute
at least \(2^{-W}\) to the probability.

Here is the sampling procedure. Use consecutive power shells
\([N-pL,N-L)\) from \(N-W\) up to \(N-H_0\), with the
[physical allocation](ERDOS_404_MATCHED_INTERPOLATION.md#physical-allocation-and-changes-of-scale)
fixed on all of them. On each shell with
\(d'=J(pL-1)-J(L-1)\) choose one template 4 witness for each of
its distinct labels modulo \(p^{d'}\) in local units. Choose uniformly
among those witnesses. Use independent fair bits on the available
layer starts. Make all these choices independent across shells.

Pay the residual label modulo \(q\) on the disjoint payment sites,
using one fixed rule depending only on that residual label. Include
a uniform independent choice of the next \(u\) digits **of the
payment**. This is possible by the shell payments and the last
\(H_0\) sites, where the depth \(s+u<R\) cover fits, exactly as in
the terminal step of the interpolation proof. For each fixed outcome
of the other choices, the resulting high digits through \(u\) are
uniform by translation. The rule must select the same witness at
the same residual label and same extra digits.

## From many copies to one positive law

For a random variable \(X\) on a finite abelian group put
\(C(X)=\sum_x\Pr(X=x)^2\). For context,
[Madiman, Marcus and Tetali, Theorem 2.7(9)](https://arxiv.org/pdf/0901.0055)
bounds Shannon entropy growth for independent discrete summands
in an abelian group using a fractional covering. With the singleton
covering and identically distributed increments it bounds the
entropy gain from \(K\) steps by \(K\) times the one-step gain.
We need the corresponding inequality for \(-\log C\) with
identically distributed increments. It follows directly from Parseval.

**Lemma (Collision growth and the price of forgetting a label).**
For independent \(X,Y_1,\ldots,Y_K\) with \(Y_i\) identically
distributed and integer \(K\ge1\),
\[
 C(X+Y_1)^K\le C(X)^{K-1} C(X+Y_1+\cdots+Y_K).                    \tag{2}
\]
Indeed the ratio \(C(X+Y_1+\cdots+Y_j)/C(X)\) is the
\(j\)-th moment of \(|\widehat Y_1|^2\) under probability weights
proportional to \(|\widehat X|^2\) on the dual group. Use Jensen.

If \((x,\theta)\) has at most \(B\) possible first coordinates
and the second coordinate is on a cyclic grid, then for any function
\(g\) from the labels into that grid,
\[
                 C(\theta+g(x))\le B C((x,\theta)).                 \tag{3}
\]
At each output there is at most one input per label. Apply
Cauchy–Schwarz there and sum. In particular (3) allows arbitrary
dependence between the two coordinates.

## A separated box with bounded digits

**Proof of the theorem.** Fix \(a,t,\alpha\) as in (1). Set
\(L=L(t),\ d=s+J(pL-1)=\Theta_p(t/\log t)\) and
\(\Delta=p^{-\alpha t}\). We have \(s+H_0=o(d)\) uniformly
in this range. Use all available layer starts in
\([N-2L,N-L)\). There is a constant \(K=K(p,\alpha)\) and
a sublist of \(v\) starts with
\[
 (K+1)^v\ge p^{12d},\qquad
 \left\{\frac aQ\sum_{i=1}^v c_i w_{n_i}\bmod 1:
                          c_i\in\{0,\ldots,K\}\right\}             \tag{4}
\]
having different digit strings separated by at least \(\Delta\).

For precision about the constant 12, use the maximal sublist
proof of [phase packing](ERDOS_404_MATCHED_INTERPOLATION.md#how-many-separated-phases-can-a-matched-fibre-supply)
with the desired count changed from \(p^{3d}\) to \(p^{12d}\).
If the **maximal sublist** fails the count, then
\(v<12d/\log_p(K+1)\). The failure in question is small sublist
size, so no assertion about packing an arbitrary collection of
strings is needed. The determinant estimate for its rational
approximations is
\[
 O_p\big((v+L^{0.7})\log t+v\log(K+1)\big)
               \le C_p t/\log_p(K+1)+o_{p,K}(t)
\]
in base-\(p\) logarithms. Choose \(K\) so this is at most
\(\alpha t/3\) eventually. The same two real inversion tests apply.
An integral null vector would have norm at most
\(p^{\alpha t/3+o(t)}\) against product growth \(p^{(4-o(1))t}\).
The multiplier from the full-rank minor has the same size bound,
so the initial denominator retains at least \(t-\alpha t/3-o(t)\)
digits, while every phase would have distance at most
\(p^{-2\alpha t/3+o(t)}\) from an integer. This contradicts
the cofactor escape bound \(p^{-o(t)}\). This is where the proof
uses the actual factorial products. The order-two recurrence only
uses \(p^r\mid N\).

## Retaining the residual label until payment

In the sampling procedure keep random the template 4 choices from
\(N-pL\) up to \(N-H_0\) and the fair bits in the band of (4).
Fix all the other randomness, including the independent payment
digits. Let \(S\) be the retained template sum and \(V\) the
retained fair-bit sum. These are independent. Treat all low labels
in the following calculation modulo \(q\). The variable \(S\)
has at least
\[
           p^{J(pL-1)-J(H_0-1)-O_p(L^{0.7})}=p^{d-o(d)}
\]
equiprobable distinct labels, by the template support bound on
each shell and distinction at the first differing shell. All
the varying labels from \(S,V\) lie in the subgroup of order
\(p^d\), by their valuations.

Let \(U\) be independent uniform noise on \(l=\lfloor Q\Delta/4\rfloor\)
consecutive points starting at zero on the grid
\((1/Q)\mathbb Z/\mathbb Z\). Here \(l\asymp Q\Delta\).
Form variables in the product of the label group and that grid,
\[
           X=(-S\bmod q,aS/Q+U),\qquad Y=(-V\bmod q,aV/Q).
\]
For \(K\) independent copies of \(Y\), independent of \(X\),
\[
 \begin{split}
 C(X)&\le p^{-d+o(d)}/l,\\
 C(X+Y_1+\cdots+Y_K)&\le p^{-6d}/l .
 \end{split}
\]
For the second inequality fix \(S\) and every copied bit outside
the selected sublist. On it the digit counts are independent
\(\operatorname{Binomial}(K,1/2)\). Each atom is at most
\((K+1)^{-1/2}\). For even \(K=2j\) use
\[
 \left(\binom{2j}{j}/4^j\right)^2
    =\prod_{i=1}^j ((2i-1)/(2i))^2
    \le\prod_{i=1}^j(2i-1)/(2i+1)=1/(2j+1).
\]
For \(K=2j+1\) multiply the even central mass by
\((2j+1)/(2j+2)\). By (4) different digit strings have disjoint
noise intervals. Hence even the largest conditional joint atom
is at most \((K+1)^{-v/2}/l\le p^{-6d}/l\). The same holds
after averaging, and the maximum atom bounds collision.

Using (2) now gives
\[
                   C(X+Y)\le p^{-d-5d/K+o(d)}/l .
\]
This is a statement about one actual use of the bits. The first
coordinate of \(X+Y\) fixes the residual payment label because
the outside choices and \(b\) are fixed. The payment and those
outside choices add a translation depending just on that coordinate.
In detail, for fixed outside sum \(O\) and payment \(P_x\) at
\(b-O+x\) the translation is \(a(O+P_x-b)/Q\).
Thus (3) with \(B=p^d\) yields
\[
                   C(aZ/M+U)\le p^{-5d/K+o(d)}/l .
\]
The bound holds unconditionally by convexity of squared mass
on averaging over all the frozen random choices. Finally, the
difference distribution of two independent copies of \(aZ/M+U\)
has each atom bounded by this same collision, by Cauchy–Schwarz.
Phases within \(\Delta\) before adding the noise are always
within \(2\Delta\) afterwards. There are \(O(l)\) grid points
in that arc, proving (1).

## A restriction on the earlier carry spectrum

**Corollary (Averaged amplitudes and a necessary overlap).**
Write \(\widehat\nu_b(k)=\mathbb E e(kZ/M)\). For fixed
\(0<\alpha<1\) there is \(c_1>0\) such that at every \(b\),
for every initial frequency \(j\) and every step \(a\) of
order \(p^t\) with \(t>u^{20}\),
\[
 \frac1H\sum_{i=0}^{H-1}|\widehat\nu_b(j+ia)|^2
         \le p^{-c_1 t/\log_p t}
                        \qquad (H\ge p^{\alpha t}).                  \tag{5}
\]
Expand the square using independent copies. The inner geometric
average in absolute value is at most one, and at most
\(1/(2H\|a(Z-Z')/M\|)\) when the denominator is positive.
Use (1) at \(\alpha/2\) and bound the contribution from its
complement by \(p^{-\alpha t/2}/2\). This proves (5).

Take any additional legal family, compatible with the sampling
procedure at every label used. This can include the
[earlier carries and independent reserve](ERDOS_404_MATCHED_INTERPOLATION.md#consequences-at-the-fixed-target).
Fix a target of low label \(b_*\). Let \(\eta_y\) be any law
on the additional high parts at low label \(y\). Choose any
probability weights \(\lambda_y\) on the available labels. Put
\[
 A(k)=\sum_y\lambda_y|\widehat\eta_y(k)|^2,\qquad
 B(k)=\sum_y\lambda_y|\widehat\nu_{b_*-y}(k)|^2 .
\]
Then \(B\) satisfies (5) in place of the squared amplitude.
If the target is missing, inversion at each matched label,
the triangle inequality and Cauchy–Schwarz over \(y\) give
\[
              1\le\sum_{\substack{k\bmod M\\
                                  \operatorname{ord}(k)>p^u}}
                             \sqrt{A(k)B(k)}.                       \tag{6}
\]
In fact the constant term is one for each \(y\), the label
carry only changes phases, and all nonzero terms of order
at most \(p^u\) vanish by the uniform payment. For squared
coarse weights \(\lambda_y=w_y^2/\sum w_y^2\) from a full
additional law \(\rho\) with label masses \(w_y\),
\[
             A(k)=\frac{\sum_{i\bmod q}|\widehat\rho(k+Mi)|^2}
                              {q\sum_y w_y^2}.
\]
This is Parseval in the coarse variable. All these estimates
use one prescribed boundary.

For example, partition the sum in (6) into an exceptional
part \(E\) and sets \(I\) lying in progressions
\(j+ia\), \(0\le i<H_I\), satisfying (5) with order
exponent \(t_I\). Then a necessary condition for failure is
\[
   1\le\sum_{k\in E}\sqrt{A(k)}
        +\sum_I \left(H_I p^{-c_1 t_I/\log_p t_I}
                              \sum_{k\in I} A(k)\right)^{1/2}.     \tag{7}
\]
The progressions can overlap, since the sets \(I\) partition
the nonexceptional frequencies. A large value of (7) alone
says nothing about failure. In particular very short sets of
large earlier amplitudes can still be expensive to cover this
way. A bound on the actual earlier law strong enough in (6)
or (7), and a finite bridge above eighteen, remain open.
The small-arc estimate (1) does not give a fixed contraction
at every individual character.

## Exact checks

Run the [integer checks](verify_erdos404_matched_phase_law.py)
from the repository root with assertions enabled.

    python3 research/factorial/verify_erdos404_matched_phase_law.py

On a small product group the checker tests (2) through seven
copies and (3) for 125 graph and payment choices. For an actual
factorial check use \(W=3p,r=4,s=0,b=1729\) and \(N=5p^j\).
Use the first two layers, with a template 4 section uniform on
all \(p^2\) labels, fair offset-zero bits, and a fixed disjoint
ordinary anchor section for payment. The same \(4p^2=264196\)
equally likely paths are used at each frequency on that boundary.
The table gives the support and ordered collision count modulo
\(p^4\), and ordered close-pair counts at distance at most
\(1/p^2\) on the circle at two unit frequencies.

| \(j\) | Support | Equal pairs | Close at 1 | Close at 13 |
|---:|---:|---:|---:|---:|
| 4 | 264183 | 264222 | 2373782 | 2374286 |
| 5 | 264191 | 264206 | 2375400 | 2378646 |
| 12 | 264189 | 264210 | 2378660 | 2377886 |

The checker also tests projections to all smaller orders.
This finite example uses a deterministic lower payment with
no extra uniform digits. It checks the operations on the
graph and the arithmetic of matched masks. The proof of (1)
uses the asymptotic allocation and the earlier-cover hypothesis.
