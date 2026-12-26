# Fully shared binomials by comparing the two halves

Let \(a,b\) be distinct integer exponent columns in any finite dimension.
Delete equal rows and suppose every remaining entry is positive. Write
\[
 d_i=b_i-a_i,\quad S=\sum_i d_i^2/\max(a_i,b_i),\qquad
 Q_m(z)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,z^k.
\]

**Theorem.** The root arguments of \(Q_n,Q_{n+1}\) are disjoint for
\(n\le13\) and in the following ranges.

| Starting order \(n\) | Sufficient \(S\) |
| --- | --- |
| \(14\le n<200\) | \(8\) or more |
| \(n\ge200\) | \(31/4\) or more |

Thus \(S\ge8\) suffices for all orders. Independent positive
rescaling is allowed. A rational Bézout identity gives SFC(2) on
these supports over any characteristic-zero field.

For the original reduction see [Edo and van den Essen, §3](https://arxiv.org/pdf/1304.3956)
and [Rocks, §3.4](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf).
The support templates of Proposition 3.5 in the first reference and
Theorem 3.24 in the second do not give this comparison. We use the
[short orders and weighted curvature theorem](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#reduction-and-orientation)
to restrict to \(n\ge14,\ s\le S<10\), with \(s\) the relevant
threshold in the table. Throughout that range we prove strict
angular interlacing.

Here both halves contain the falling binomial numerator. Its sign
in the logarithm recurrence prevents using the private-unit positivity
argument directly. We keep the exact numerator for the discarded
coefficients and majorize its effect on the logarithm by one linear
factor. We also use cancellation between the two first harmonics in
the radial equation.

## The two expansions

Use endpoint-normalized coefficients
\[
 c_{m,k}=\binom mk\prod_i
 \frac{(ma_i+kd_i)!}{(ma_i)!^{1-k/m}(mb_i)!^{k/m}} .
\]
This only scales the variable and polynomial by positive factors.
For \(m=n,N=n+1\), write the normalized polynomial as
\(H_m^+(z)+z^m H_m^-(1/z)\). The two halves run through
\(k\le m/2\) from opposite ends with any central coefficient
halved. Work in each orientation separately, omitting the sign.
Set \(X=\sum_i d_i^2/a_i\) in that orientation. We have
\(s\le X\le120\), by \(X\le S(S+2)\) in the
[directed loss estimate](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient).
Take \(a_0\le n\), \(h_0=1/a_0\), \(x\le X\le y\), \(x\ge s\).
With \(h=1/m,\ U_m=c_{m,1}/m\), that estimate gives
\[
 \begin{split}
 U_m&\le U=\exp\left[-\frac{1-h_0}{2}
        \left(s+(x-s)\frac{2-4h_0}{3+(1+h_0)\sqrt x}\right)\right],\\
 c_{m,k}&\le \binom mk\exp[-L k(1-k/m)/2]\quad(0\le k\le m/2),\\
 L&=s+(x-s)\frac{3/2-3h_0}{3+(3/2)\sqrt x},\qquad
 0\le -m^2(\log U_m)'\le 11y/10 .
 \end{split}                                                     \tag{1}
\]
The derivative uses Gamma interpolation for \(n\le m\le N\).
Indeed only the shared losses remain in the derivative of
\(\log U_m\). The directed estimate uses \(s\) only as a lower
bound for \(S\).

Take a common cutoff \(1\le K<n/2\) for the two orders in this
orientation. Let \(T_m=[h\log H_m]_{\le K}\) formally, and put
\(\mathcal E=z\partial_z\). As in the
[logarithm recurrence and adjacent bound](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md#common-coefficient-estimates),
through degree \(K\) we have
\[
 C=\mathcal E T_m=z U_m G_h(h\mathcal E+C)1,\qquad
 G_h(w)=(1-w)\prod_{d_i>0}\prod_{\ell=1}^{d_i}
    (1+d_i w/(a_i+\ell h))
 \prod_{d_i<0}\prod_{\ell=0}^{|d_i|-1}
    (1-|d_i|w/(a_i-\ell h))^{-1}.
\]
Indeed \((k+1)c_{m,k+1}=mU_mG_h(kh)c_{m,k}\), and conjugating
\(h\mathcal E\) by the exponential gives the recursion. All
coefficients in the iteration have nonnegative expansions if the
sign in \(1-w\) is changed. Thus the absolute series and the
derivative estimates of the linked proof apply, with one extra
factor \(1+w\). Explicitly use the model
\[
 G^*_h(w)=(1+w)(1-w/(1-h))^{-y},\qquad
 M_0=1,\quad M_{\ell+1}/M_\ell=
 \frac{U G^*_h(\ell h)}{h(\ell+1)},\qquad
 t_j(h)=[z^j]h\log\sum_{\ell\ge0}M_\ell z^\ell .                  \tag{2}
\]
Only finite truncations with positive denominators are used.
For \(j\le K,\ (j+1)h_0<1\), put \(t_j=t_j(h_0)\). Then
\[
 |[z^j]T_m|\le t_j,\qquad
 N|[z^j](T_N-T_n)|\le
       h_0 t'_j(h_0)+(11y/10)h_0 j t_j=:d_j .                  \tag{3}
\]
Here \(U\) is held fixed in (2). For detail, each term of degree
\(j\) in the iteration has a sign, a positive constant, \(U_m^j\),
an explicit \(h^p\), and \(j-1+p\) slope factors, counting the
extra unit slope. At each occurrence of \(h\mathcal E+C\), choosing
the derivative contributes one \(h\) and no degree, and choosing
\(C\) attaches another positive-degree term. This gives the count
by induction. Freeze the increasing-row slopes and bound their
linear factors by exponentials of slopes \(d_i/a_i\). For decreasing
rows \(|d_i|/a_i<1\). Expanding the logs of the inverse factors
and using \(\ell/a_i\le1\) bounds the product coefficientwise
in \(h,w\) by the inverse power in (2).

The increasing-row slopes contribute in the opposite direction
to the other terms in the \(h\) derivative. Their logarithmic
derivatives have magnitudes at most \(\sqrt X\), since
\(\ell/a_i\le d_i/a_i\le\sqrt X\). If they dominate, subtract
\(mp\) from their cost \(\sqrt X(j-1+p)\), giving at most
\(11yj/10\) since \(m\ge14>\sqrt{120}\). Otherwise use the frozen
derivative plus the same bound for the \(U_m^j\) contribution.
These are bounds on each unsigned term before summing. The resulting
positive model for \(t_j(h)\) is nondecreasing coefficientwise in
\(h\), as is its derivative. Integrate with
\(N(1/n-1/N)=1/n\) to obtain (3).

## The phase test

For a series in one orientation, take the three absolute coefficient
sums at \(R>1\) with weights \(1,j,j^2\). For the opposite orientation
substitute \(1/z\). Both triples work on \(1/R\le|z|\le R\).
Write
\[
 E_m=H_m e^{-mT_m}-1,\qquad
 J_m^\pm=T_m^\pm+m^{-1}\log(1+E_m^\pm),\qquad
 J_m(z)=J_m^+(z)-J_m^-(1/z).
\]
We prove the norm of \(E_m\) is less than one in each orientation.
If its triple is bounded by \((p,q,r)\), then the logarithm has bounds
\[
 (e,f,g)=\left(\frac p{1-p},\frac q{1-p},
                      \frac r{1-p}+\frac{q^2}{(1-p)^2}\right).
\]
Alternatively we bound this last triple directly at the long orders.

Let \((H,F,G)\) bound the triple of the log polynomial \(T_m\),
including its first coefficient bound \(U R\) in \(H\), and
\((A,D)\) bound the first two norms of \(N(T_N-T_n)\). For either
orientation the checker returns
\[
 (H-UR+e/a_0,\ F+f/a_0,\ G+g/a_0,\
              A+(2+h_0)e,\ D+(2+h_0)f).
\]
Double the componentwise maximum over all \(X\) intervals, obtaining
\((H_*,F_*,G_*,A_*,D_*)\). This allows unrelated intervals at the
two ends. Require
\[
 R e^{-s(1-h_0)/2}+H_*<\log R,\quad F_*<1,\quad
              F_*+D_*+G_*A_* /(1-F_*)<1 .                      \tag{4}
\]
The first term need only be counted once because the real part of
the linear terms at \(z=\rho e^{i\theta}\) is
\((U_m^+\rho-U_m^-/\rho)\cos\theta\), bounded in absolute value
by the larger of the two positive terms before subtraction.

The root equation on the annulus is \(e^{mJ_m(z)}=-z^m\).
The [annular phase proof](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#splitting-off-an-exponential)
now applies verbatim to \(J_m\). In detail (4) makes the equation
\(\log\rho=\Re J_m(\rho e^{i\theta})\) uniquely solvable in the
interior. The phase \(b_m=m(\theta-\Im J_m)\) increases from zero
to \(2\pi m\) there. Its odd multiples of \(\pi\) exhaust the
degree. The log radii at fixed angle differ by at most
\(A_*/(N(1-F_*))\). Thus for \(0<\theta\le\pi\),
\[
 |b_N-b_n-\theta|\le\theta(F_*+D_*+G_*A_*/(1-F_*))<\theta .
\]
This gives strict angular interlacing by conjugation.

## Cancellation for the shorter orders

For \(14\le n<50\) use \(s=8,\ a_0=n\) and \(R=1.044\)
if \(n<18\), \(R=1.04\) otherwise. Three changes to the
bounded-order proof below allow the common threshold eight.

First, for the values \(t_j\) only, replace (2)'s model by
\[
             \widetilde G_h(w)=(1-w/(1-h))^{-y}-w .
\]
Indeed write \(G_h=(1-w)B\). The coefficients of \(B\) are
nonnegative and bounded by those of \((1-w/(1-h))^{-y}\)
by the same product estimate. The latter majorants increase
with index, so from degree two onwards they also dominate
the absolute difference of successive coefficients of \(B\).
At degree one use \(|B_1-1|\le y/(1-h)-1\), since \(y\ge8\).
The positive iteration and monotonicity in the mesh apply
with this new model. Keep the **original** \(d_j\) of (3)
for variation, including the original \(t_j\) inside \(d_j\).

Second, for \(n<30\) take \(K\le4\) if \(n<20\) and \(K\le5\)
otherwise. We establish the signs needed for cancellation in
\(H_m-e^{mT_m}\). Temporarily use the full unhalved coefficients
\(c_j=c_{m,j}\) through \(\lfloor m/2\rfloor\) and put
\[
 q_j=j[z^j]\log\sum c_i z^i,\qquad
                  j c_j=\sum_{i=1}^j q_i c_{j-i}.
\]
Then \(q_j\ge0\) through degree four for \(m\ge14\), and
through five for \(m\ge20\).

To prove this, on \(0\le w\le (K-1)/m\) one has
\(B^{(i)}(w)\ge(8-i+1)B^{(i-1)}(w)\) for \(1\le i<K\).
In a Leibniz term of the latter derivative, each undifferentiated
factor contributes at least \(|d_i|/\max(a_i,b_i)\) to its
logarithmic derivative by its explicit denominator and
\(w\le1-1/m\). The index here denotes the row of the factor.
All factors together have these lower bounds summing to
\(S\ge8\), and at most \(i-1\) differentiated factors are
discarded, each losing at most one. Nonzero differentiated
factors have nonnegative log derivative. Thus
\((1-w)B^{(i)}-i B^{(i-1)}\ge0\) in the indicated ranges
(use \(K=4,5\) for the respective assertions). The forward
differences of \(G_h\) at zero of orders \(0,\ldots,K-1\)
are nonnegative by integration on the mesh cubes.

Indeed interpolate \(G_h(jh)\) in \(\binom ji\) with these
differences as coefficients. For \(C(z)=\sum c_j z^j\), the
ratio recurrence through degree \(K-1\) gives
\[
 (\log C)'=m U_m\sum_{i<K}\Delta_h^i G_h(0)
                         \frac{z^i C^{(i)}}{i!\, C}\pmod{z^K}.
\]
The right coefficient at degree \(j-1\) uses only \(q_i\)
with \(i<j\) and is nonnegative by induction. In fact
\(C^{(i)}/C\) is a polynomial with nonnegative coefficients
in derivatives of \(\log C\), by differentiating the quotient
and adding its product with \((\log C)'\) to get the next one.

For \(14\le m\le21\) the sign extends to the entire unhalved
half. Put \(g_i=G_h(ih)\). Substituting the recurrence one
step earlier gives for \(j\ge2\)
\[
 q_j=m U_m\sum_{i=1}^{j-1} q_i c_{j-1-i}
       \left(\frac{g_{j-1}}{j-1}-\frac{g_{j-i-1}}{j-i}\right).
\]
The checker verifies for every remaining \(j\) through
\(\lfloor m/2\rfloor\) and \(1\le i<j\) that
\[
 \frac{g_{j-1}}{g_{j-i-1}}\ge
       \frac{m-j+1}{m-j+i+1}e^{8i/m}\ge\frac{j-1}{j-i}.
\]
The first inequality follows by taking the \(i\) successive
ratios. Each shared row contributes at least
\(d_i^2/(m\max(a_i,b_i))\) to each log ratio by its second
log-factorial difference, using \(\log(v/u)\ge(v-u)/v\)
on each of the \(|d_i|\) factors with \(v>u\).
This proves the extension.

Consequently, when \(n\le20\) the coefficients of \(e^{mT_m}\)
are between zero and \(c_j\) through the unhalved half by
truncating a nonnegative logarithm. The absolute residual
there is at most the actual half coefficient, even at the
halved center since \(|c_j/2-b|\le c_j/2\) for \(0\le b\le c_j\).
Thus remove the entire exponential tail bound at
\(K<j\le\lfloor n/2\rfloor\) from the sum of the two tail
bounds below. For \(21\le n<30\) the truncated logarithm
still has nonnegative coefficients. At each such index one
may therefore subtract the minimum of the exponential bound
and the two raw upper bounds, by \(|a-b|\le\max(a,b)\)
for nonnegative entries. This deduction is common to both
orders and can be made after the componentwise maximum.
For \(30\le n<50\) keep both tails in full.

Third, bound the Euler norm of \(N J_N-n J_n\) directly,
before the radial change. In each orientation replace the
contribution to \(F_*+D_*\) in (4) by
\[
             F+D+2f-UR\min(11y/(10n),2).
\]
The uncorrected cost \(F+D\) bounds the low polynomial part
by \(N(T_N-T_n)+T_n\). For its first coefficient,
\(N U_N-n U_n=U_n+N(U_N-U_n)\) lies between
\((1-11y/(10n))U_n\) and \(U_n\) by (1) and integration.
This gives the subtraction. The two logarithmic corrections
cost at most \(2f\) since their order denominators cancel.
Double the maximum of this new bound. The radial comparison
still costs \(G_* A_* /(1-F_*)\) by varying the radius in
the order \(N\) phase. The other tests of (4) are unchanged.

## The bounded orders

For \(50\le n<700\) put \(a_0=n,\ R=1.04\). The checker selects
an integer \(K\) separately for each interval, checking \(2K<n\).
For all bounded orders use the following procedure with the
modifications above when \(n<50\). Compute \(H,F,G,A,D\)
using (3). For the derivative in (2)
differentiate the factors of \(M_\ell\) and divide the differentiated
series by the original series. The factors \(h^{1-\ell}\) in the
scaled log contribute \(-(j-1)t_j\) to \(h t'_j\).

The coefficients of \(H_m-e^{mT_m}\) through \(K\) vanish. Bound
the remaining polynomial terms by (1), halving the midpoint, and
take the larger triple at the two orders componentwise. For the
remaining exponential terms put \(t(z)=\sum_{j=1}^K t_jz^j\).
Use the triple of \(e^{Nt}\) above degree \(K\), obtained by
subtracting the triple through \(K\) from
\[
                 e^{NH}(1,NF,NG+(NF)^2).
\]
Add these two triples and multiply by the last displayed triple
using the Euler product rule. This bounds \(E_m\) because
\(e^{-mT_m}\) is majorized by \(e^{Nt}\). It gives the three
logarithm bounds used in (4).

## Every starting order from 700

Set \(a_0=700,\ R=1.033,\ R_1=1.038,\ P=1.47\), with \(P\)
denoting an auxiliary radius here. Choose a rational \(0<\beta<1/2\)
and a positive integer \(J\le\beta a_0\) in each interval. Use
\(K=\lfloor\beta n\rfloor\) and (3) through \(J\).

### Higher coefficients with a moving mesh

For \(J<j\le K\) use the positive model (2) at
\(h'=w/j,\ w=1.001\beta\). This is at least \(1.001/n\).
Let \(i=.15,\ I=\lceil ij\rceil,\ c=i+1/J,\ z_0=w/(1-w/J)\).
The test \(w(1+c)<1-w/J\) ensures convergence up to \(I+j\).
The coefficients \(t_\ell(h')\) are nonnegative and
\(h'\mathcal E M=(\mathcal E(h'\log M))M\). Hence
\[
 t_j(h')\le \frac{h'(I+j)}{j}\frac{M_{I+j}}{M_I}
        \le \frac{w(1+c)}j q^j ,
\]
where
\[
 \log q=1-\log w-(1+i)\log(1+i)+i\log i+\log U
  +w(c+1/2)+y\int_c^{1+c}-\log(1-z_0 t)\,dt .
\]
Indeed in the denominator product use the right sum for
\(\int_0^1\log(i+t)\,dt\). For the numerator use
\(\log(1+v)\le v,\ I/j\le c,\ h'\le w/J\), and the left sum
of an increasing function. The primitive for the integral is
\((1-z_0t)(\log(1-z_0t)-1)/z_0\).

The same upper bound multiplied by \(1000+(11y/10)h_0j\) controls
the adjacent difference with factor \(N\) in (3). In that proof
first use \(1/n\) in place of \(h_0\) for the mesh, keeping the
same \(U\). Each power \(p\) in \(h\partial_h\) costs at most
\(1000(1.001)^p\) by the binomial theorem. This explains the
inflation and proves the difference estimate even when \(K\) grows.
Sum the geometric bounds to infinity, checking \(Pq<1\).
For a radius \(r\le P\), let \(H(r)\) be the resulting bound on
the mass of \(T_m\), including (3) through \(J\). The first two
Euler bounds and the adjacent bounds follow by weighting the same
terms. For the mass use \(1/j\le1/J\).

### The two errors on a larger disk

For a discarded polynomial index let \(v=k/m\).
The binomial theorem at probability \(v\) gives
\[
 \binom mk^{1/k}\le\exp(1-\log v-v/2).
\]
Indeed \(-(1-v)\log(1-v)/v\le1-v/2\) by expansion.
The convex function \(1-\log v-v/2-L(1-v)/2\) attains its maximum
on \([\beta/(1+h_0),1/2]\) at one of the endpoints. Write \(r\)
for \(R_1\) times the exponential of this maximum. The checker
verifies \(r<1\). At \(R_1\) the discarded terms are bounded in
mass by \(r^{\beta n}/(1-r)\) by (1). The corresponding tail of
the exponential is at most \(e^{NH(P)}(R_1/P)^{\beta n}\).
Multiplying by the inverse exponential gives the bound
\[
 \|E_m\|_{R_1}\le\frac{\exp(nu_1)}{1-r}+\exp(nu_2),\quad
 \begin{cases}
 u_1=(1+h_0)H(R_1)+\beta\log r,\\
 u_2=(1+h_0)(H(R_1)+H(P))+\beta\log(R_1/P).
 \end{cases}
\]
Both exponents are negative. Evaluate at \(n=a_0\), obtaining
\(p<1\). The logarithm at \(R\) has triple bounded by
\[
        \frac p{1-p}(1,C,4C^2),\qquad C=1/(e\log(R_1/R)),
\]
by maximizing \(j^k(R/R_1)^j\) for \(k=1,2\).
This completes the uniform test.

## Replay

Run the [checker](verify_multivariate_shared_log_halves.py) from
the repository root with python-flint 0.9.0, without optimization.

```sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_shared_log_halves.py
```

The checker uses \(300+2n\) bits for the bounded orders and
1024 bits for the uniform estimates. It accepts `--extra-bits 128`.
It checks 44,252 bounded-order intervals and 76 intervals from
order 700. For \(n<50\) there are 4,752 intervals. The checker uses steps
of \(1/32\) through ten, then \(1/8\) through fourteen and
then a factor \(17/16\) through 120. Floating-point comparisons
select only legal integer cutoffs and the numerator of
\(\beta\) with denominator 1000.
Every required hypothesis on them is tested with integers or balls.
The checker imports the Euler triple and geometric sum routines from
the [weighted-curvature checker](verify_multivariate_weighted_curvature_ten.py).
The smaller fully shared curvatures in the
[residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
remain open in general.
