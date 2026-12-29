# Simultaneous mirrored merger limits and permutation matchings

When finitely many mirrored factorial blocks approach complete
correlation at comparable rates, the scaled angular polynomial
is a finite free additive convolution of the individual limits.
It is also the expected weighted matching polynomial of a union
of independent colored permutation graphs. The limiting roots are simple
and real in every degree. The first four Euclidean pivots of every
consecutive pair are positive, uniformly in the number of blocks and
the starting degree. This proves consecutive interlacing through upper
degree six. A two-polynomial Bézoutian also gives strict interlacing
in **every degree** when \(\max_i h_i/(b_i^2 H)\le10^{-8}\), where
\(H=\sum_i h_i/b_i\). It uses the complete change of slots and a
weighted path estimate at the outer roots. Unrestricted multiblock
interlacing remains open.

## The simultaneous limit

For each block \(i\), let \(a_i\ge0\) be its smaller exponent
and \(d_i\ge1\) its positive gap, both integers. Set
\(b_i=2a_i+d_i\). Start with independent standard complex
Gaussians \(Z_i,W_i\), with variance one in each complex
coordinate, and let
\[
 X_i=|Z_i|^2,\quad
 Y_i=\left|\sqrt{1-\kappa_i\delta}\,Z_i+
             \sqrt{\kappa_i\delta}\,W_i\right|^2,
 \qquad \kappa_i\ge0 .
\]
At least one \(\kappa_i\) is positive. Take \(\delta>0\)
small enough for all square roots to be real. The two monomials
are
\[
 U_\delta=\prod_i (X_iY_i)^{a_i}X_i^{d_i},\qquad
 V_\delta=\prod_i (X_iY_i)^{a_i}Y_i^{d_i}.
\]
For \(m\ge1\) put \(P_m(z;\delta)=\mathbb E(U_\delta+zV_\delta)^m\).
Use \(y^{\underline{k}}\) for a falling factorial and set
\(h_i=\kappa_i d_i^2\).

**Theorem.** Locally uniformly in complex \(u\),
\[
 \frac{P_m(-e^{i\sqrt{\delta}u};\delta)}
 {(-i)^m\delta^{m/2}\prod_i\Gamma(mb_i+1)}
 \longrightarrow
 p_m(u)=\sum_{k=0}^{\lfloor m/2\rfloor}
  \frac{(-1)^k m^{\underline{2k}}}{k!}
        \mathbb E\left(\sum_i\frac{h_i}{G_i}\right)^k u^{m-2k},
                                                               \tag{1}
\]
where the \(G_i\) are independent, unit-scale Gamma variables
of shapes \(mb_i+1\). The polynomial \(p_m\) is monic, with
\(m\) distinct real roots.

For the limit, \((Y_i-X_i)/\sqrt\delta\) converges in every
finite \(L^p\) to \(\sqrt{\kappa_i X_i}\,H_i\), where the
\(H_i\) are independent real Gaussians of variance two and
independent of the \(X_i\). This follows by expanding the
squared modulus and using rotational symmetry of \(W_i\).
Let \(M=\prod_i X_i^{b_i}\). Factoring each difference
\(Y_i^{d_i}-X_i^{d_i}\) and telescoping the products gives
\[
 \frac{U_\delta-e^{i\sqrt\delta u}V_\delta}{-i\sqrt\delta}
   \longrightarrow
 M\left(u-i\sum_i\frac{\sqrt{\kappa_i}\,d_i H_i}{\sqrt{X_i}}\right)
\]
in every finite \(L^p\), uniformly for \(u\) in compact
sets. The apparent inverse powers on the right are
multiplied by \(M\), and \(b_i\ge1\). The finite polynomial
products and the exponential Taylor remainder justify
passage to the \(m\)-th moment by Hölder's inequality.
Conditioned on the \(X_i\), the real sum in this expression
has variance \(2\sum_i h_i/X_i\). Integrating its even
moments and tilting the independent \(X_i\) by \(M^m\)
proves (1).

To see simplicity, write \(\partial=d/du\). For each block
the constant-coefficient operator
\[
  \sum_{k=0}^{\lfloor m/2\rfloor}
          \frac{(-h_i)^k}{k!\,(mb_i)^{\underline{k}}}\partial^{2k}
\]
takes \(u^m\) to that block's polynomial. The operator product
takes \(u^m\) to \(p_m\) by the multinomial expansion in (1).
The product is precisely the degree-\(m\) symmetric additive
convolution. Every active single-block polynomial is a scaled
Gegenbauer polynomial of shape \(1+(b_i-1)m\), with simple
real roots. An inactive block is the identity \(u^m\).
[Single-block merger limit](SFC_PHYSICAL_MIRROR_MERGER_EDGE.md#the-angular-scaling-limit-for-an-ordinary-block)
[Symmetric additive convolution and Walsh's real-rootedness theorem](https://doi.org/10.1007/s00440-021-01105-w)

For completeness, the linear convolution with a fixed real-rooted
degree-\(m\) factor preserves real-rootedness also in degrees
below \(m\), by adjoining real roots that escape to infinity
and taking a coefficient limit. For every positive shift
smaller than the minimum gap of a simple real-rooted input,
that input and its shifted copy interlace. All their real
linear combinations are real-rooted. Convolution is linear,
commutes with translation, and preserves real-rootedness, so
the two output translates weakly interlace by the same
interlacing characterization. If the output had a repeated
root, a shift avoiding its finitely many root differences
would violate interlacing between those two equal roots.
Starting with an active block therefore gives simplicity.

For each fixed \(m\), the simple scaled roots account for all
\(m\) zeros at sufficiently small positive \(\delta\), by
Rouché's theorem on small disjoint disks in \(u\).
The scaled angular roots are real by the exact circle-location
theorem. Strict interlacing of \(p_n,p_{n+1}\), when available,
gives strict angular interlacing in a neighborhood of the
merger for that fixed pair of orders.
[Physical circle location](SFC_PHYSICAL_MIRRORED_ROOT_CIRCLE.md)

## A matching-polynomial representation

Give block \(i\) an independent uniform permutation on \(mb_i\)
slots, of which \(m\) are distinguished and identified with
common labeled vertices. Whenever the permutation maps
one distinguished vertex to a different one, put an undirected
edge copy between them, of color \(i\) and weight \(h_i\).
Opposite arrows give parallel copies. Discard loops and edges
involving nondistinguished slots. Then \(p_m\) is the expected
matching polynomial of the resulting weighted multigraph,
with the convention that a matching of size \(k\) contributes
\((-1)^k u^{m-2k}\) times the product of its edge weights.

In a matching with \(k_i\) edges of color \(i\), the prescribed
arrows have distinct starts and ends. The probability that
all occur is \(\prod_i[(mb_i)^{\underline{k_i}}]^{-1}\).
For fixed counts \(k_i\) with sum \(k\), the number of labeled
oriented colored matchings is
\(m^{\underline{2k}}/\prod_i k_i!\). This proves the identity
using \(\mathbb E G_i^{-k_i}=1/(mb_i)^{\underline{k_i}}\).

For the consecutive comparison, uniform permutations can be
coupled by inserting \(b_i\) slots of color \(i\), one
distinguished. Deleting those slots and stitching their
cycles recovers the lower uniform permutation. Stitching
changes edges between surviving vertices, so this coupling
does not identify the lower graph with a vertex deletion
of the upper graph. The usual matching-polynomial interlacing
under vertex deletion does not directly compare these two
averages.

Simplicity and adjacent interlacing of separate inputs also
do not suffice for a convolution argument. For example, take
\(a=99/100\), \(c=1/100\), and the strictly interlacing pair
\(f_3=u(u^2-a^2)\), \(f_4=(u^2-1)(u^2-c^2)\). Adding two copies
at each respective degree gives \(u(u^2-2a^2)\) and
\[
 u^4-2(1+c^2)u^2+2c^2+(1+c^2)^2/6 .
\]
The quartic is positive at \(u=\sqrt{2}\,a\), by direct
rational substitution. This precludes strict interlacing.
The example is an abstract convolution pair. Formula (1)
imposes additional inverse-Gamma constraints in the ordinary
merger limit.

## Exact adjacent slot shifts

There is an exact correction to derivative compatibility. For slot
parameters \(T_i\ge j\), define the monic polynomial
\[
 F_j(u;T,h)=\sum_{2|k|\le j}(-1)^{|k|}j^{\underline{2|k|}}
       u^{j-2|k|}\prod_i\frac{h_i^{k_i}}{k_i!T_i^{\underline{k_i}}}.
 \tag{2}
\]
The physical merger limit is \(p_j=F_j(u;jb,h)\). Put \(N=n+1\),
and \(E_i=h_i\partial_{h_i}\). Coefficient comparison proves
\[
 \frac1N p_N'(u)=F_n(u;Nb,h).
 \tag{3}
\]
For integer \(b_i\ge1\), its relation to the actual lower polynomial is
\[
 \boxed{\quad \frac1N p_N'
 =\prod_i\prod_{r=0}^{b_i-1}
       \left(1-\frac{E_i}{Nb_i-r}\right)p_n .\quad}
 \tag{4}
\]
Indeed, on a monomial of degree \(k_i\) in \(h_i\), the multiplier is
\[
 \frac{(Nb_i-k_i)^{\underline{b_i}}}{(Nb_i)^{\underline{b_i}}}
       =\frac{(nb_i)^{\underline{k_i}}}{(Nb_i)^{\underline{k_i}}}.
\]
Every eigenvalue in (4) is positive on the required finite degree space.
This statement alone does not order the roots.

For real \(b_i\ge1\), let the independent variables
\(Z_i\sim\operatorname{Beta}(nb_i+1,b_i)\). The complementary identity is
\[
 p_n(u)=\mathbb E\,F_n(u;Nb,(h_i/Z_i)_i).
 \tag{5}
\]
Its proof is the beta integral
\(\mathbb E Z_i^{-k}=(Nb_i)^{\underline k}/(nb_i)^{\underline k}\).
All these moments exist since \(k\le n/2<nb_i+1\).

The closest classical input is the degree-reduction identity for finite
free additive convolution: [Marcus, Spielman and Srivastava,
arXiv:1504.00350v2, Lemma 1.15 and its proof on printed page 9](https://arxiv.org/pdf/1504.00350v2).
It differentiates a fixed convolution factor and keeps its slot parameters
fixed. Equations (4) and (5) account for the additional change from
\(Nb_i\) to \(nb_i\). Thus that classical identity does not by itself
prove adjacent physical interlacing. This is a comparison of hypotheses,
not a claim that the general multiblock question is absent from the
literature.

## Four positive Euclidean pivots at every start

The following algebraic assertion allows any finite number of blocks,
real \(b_i\ge1\), and \(h_i\ge0\) with at least one \(h_i>0\).
It includes all the physical integer blocks above.

**Theorem.** Start Euclidean division with the monic polynomials
\(p_N,p_n\), replacing each negative remainder by its monic version.
For \(1\le k\le\min(4,n)\), the unnormalized negative remainder
has degree \(n-k\) and strictly positive leading coefficient \(\beta_k\).
In particular \(\beta_1=H\), \(\beta_2\ge H\), where
\(H=\sum_i h_i/b_i>0\). There is no bound on \(n\) or the block count.

Here is a complete finite polynomial certificate for this infinite
parameter statement. Put \(w_i=h_i/b_i\), and define
\[
 \begin{split}
 J_m&=\sum_i\frac{w_i^2}{mb_i-1},\qquad
 K_m=\sum_i\frac{w_i^3}{(mb_i-1)(mb_i-2)},\\
 L_m&=\sum_i\frac{w_i^4(5mb_i-6)}
                    {(mb_i-1)^2(mb_i-2)(mb_i-3)},\\
 c_m&=\frac{(m-1)(m-2)(m-3)}{2m},\quad
 e_m=\frac{\prod_{r=1}^5(m-r)}{6m^2},\quad
 f_m=\frac{\prod_{r=1}^7(m-r)}{24m^3},\\
 B_m&=c_m(H^2+J_m),\\
 C_m&=e_m(H^3+3HJ_m+4K_m),\\
 D_m&=f_m(H^4+6H^2J_m+3J_m^2+16HK_m+6L_m).
 \end{split}                                                     \tag{6}
\]
Use \(B_m\) only for \(m\ge2\), \(C_m\) for \(m\ge3\),
and \(D_m\) for \(m\ge4\), so all displayed denominators are positive.
The finite sums in (2) show that the first descending coefficients are
\[
 p_m=u^m-(m-1)Hu^{m-2}+B_mu^{m-4}-C_mu^{m-6}+D_mu^{m-8}+\cdots.
 \tag{7}
\]
A coefficient below degree zero is zero: the products in (6) supply
exactly that zero in their stated ranges. One can derive (6) directly
from (2) by grouping equal indices. Equivalently, the first four
cumulants of \(\sum_i h_i/G_i\), multiplied by \(m^r\) in order
\(r\), are \(H,J_m,4K_m,6L_m\), respectively.

Write the Laurent expansion at infinity as
\[
 \frac{p_n}{p_N}=u^{-1}+\mu_2u^{-3}+\mu_4u^{-5}
                        +\mu_6u^{-7}+\mu_8u^{-9}+\cdots.
\]
Then coefficient division gives
\[
 \begin{split}
 \mu_2&=H,\qquad \mu_4=nH^2-(B_N-B_n),\\
 \mu_6&=C_N-C_n+nH\mu_4-B_NH,\\
 \mu_8&=-(D_N-D_n)+nH\mu_6-B_N\mu_4+C_NH.
 \end{split}                                                     \tag{8}
\]
Set
\[
 A_2=\mu_4-H^2,\quad A_3=H\mu_6-\mu_4^2,\quad
 A_4=(\mu_4-H^2)\mu_8-\mu_6^2+2H\mu_4\mu_6-\mu_4^3.
 \tag{9}
\]
Expanding four levels of the formal continued fraction, or performing
four monic divisions using (7), gives
\[
 \beta_1=H,\qquad \beta_2=A_2/H,\qquad
 \beta_3=A_3/(HA_2),\qquad \beta_4=HA_4/(A_2A_3).
 \tag{10}
\]
These identities use no prior interlacing assumption. Each is used only
after the preceding positive denominator has been established.

For the second pivot put \(\alpha=c_N-c_n\) and
\(\delta_b=c_N/(Nb-1)-c_n/(nb-1)\). For \(n\ge2,b\ge1\),
\[
 \begin{split}
 \alpha&=n-\tfrac52+\frac3{nN},\qquad
 0\le\delta_b\le\delta_1=\tfrac12-\frac3{nN},\\
 \delta_1-\delta_b
   &=\frac{(b-1)(n-2)(bn+3b-2)}{2(bn-1)(bN-1)}.
 \end{split}
\]
The nonnegative lower bound follows directly from
\[
 \delta_b=\frac{(n-2)(n-1)(bn^2+5bn+3b-2n-3)}
                    {2nN(bn-1)(bN-1)}.
\]
Since \(\sum_i w_i^2\le H^2\), these formulas give
\(A_2=(n-1-\alpha)H^2-\sum_i\delta_{b_i}w_i^2\ge H^2\).

The remaining two signs have degrees four and six in the nonnegative
weights \(w_i\). To check the sign for arbitrarily many blocks, it
suffices to check every exponent partition of these fixed degrees.
The parameter at an index with weight exponent one drops out: the
nonlinear sums \(J,K,L\) use that index at least twice. Thus at most
two or three independent \(b_i\)'s occur in any coefficient, respectively.
For the coefficient of a particular monomial, factor its rational
function, and substitute \(n=3+x\) for \(A_3\), \(n=4+x\) for
\(A_4\), and \(b_i=1+y_i\) for its repeated indices.
The following table records the full numerator expansions. Every
nonzero coefficient of both numerator and denominator is positive,
and every numerator has the positive constant shown.

| Polynomial | Weight exponents | Numerator terms | Least coefficient | Constant |
|---|---|---:|---:|---:|
| \(A_3\) | 1111 | 5 | 62 | 3240 |
| \(A_3\) | 211 | 21 | 27 | 9936 |
| \(A_3\) | 22 | 81 | 22 | 59616 |
| \(A_3\) | 31 | 35 | 21 | 1728 |
| \(A_3\) | 4 | 49 | 12 | 864 |
| \(A_4\) | 6 | 144 | 144 | 4478976 |
| \(A_4\) | 51 | 99 | 312 | 5557248 |
| \(A_4\) | 42 | 405 | 2160 | 6652772352 |
| \(A_4\) | 411 | 117 | 2544 | 566009856 |
| \(A_4\) | 33 | 350 | 2556 | 6648293376 |
| \(A_4\) | 321 | 195 | 3228 | 5591669760 |
| \(A_4\) | 3111 | 55 | 3648 | 468115200 |
| \(A_4\) | 222 | 405 | 3544 | 221891788800 |
| \(A_4\) | 2211 | 117 | 4056 | 18543974400 |
| \(A_4\) | 21111 | 33 | 4558 | 1541376000 |
| \(A_4\) | 111111 | 9 | 5095 | 127656000 |

For an explicit short reconstruction of the five degree-four
coefficients, put
\[
 \begin{split}
 a&=(n-1)\alpha-\alpha^2-c_n+(e_N-e_n),\\
 q_b&=(n-1-2\alpha)\delta_b-c_n/(nb-1)
                         +3(e_N/(Nb-1)-e_n/(nb-1)),\\
 t_b&=e_N/((Nb-1)(Nb-2))-e_n/((nb-1)(nb-2)).
 \end{split}
\]
In the table's order they are
\(24a,12a+2q_b,6a+q_b+q_c-2\delta_b\delta_c,
4a+2q_b+4t_b,a+q_b-\delta_b^2+4t_b\).
For degree six, equations (6), (8), and (9) specify each coefficient
without any search bounds. Expansion and coefficient extraction produce
the eleven listed polynomials. Since some \(w_i>0\), the pure-power
coefficient already makes \(A_3>0\) and \(A_4>0\). Equations (10)
complete the proof. This is an exact computational polynomial-positivity
proof, rather than a claim inferred from sampled parameter values.

## A two-polynomial kernel and the exact slot correction

Write \(q=p_n,\ P=p_N,\ N=n+1\). Use the kernel
\[
 {\cal B}(x,y)=\frac{P(x)q(y)-q(x)P(y)}{x-y}.
\]
It is convenient to test the lower roots. With \(R=xq-P\) set
\(v_z=R(z)/q'(z)\) for \(q(z)=0\). Partial fractions give
\[
 {\cal B}(x,y)=q(x)q(y)+\sum_{q(z)=0} v_z
              \frac{q(x)}{x-z}\frac{q(y)}{y-z}.               \tag{11}
\]
If all \(v_z>0\), \(P/q=x-\sum_z v_z/(x-z)\) increases from
minus infinity to plus infinity on each complementary interval.
Thus the roots strictly interlace and at **every** upper root \(w\)
\[
 \frac{q(w)}{P'(w)}
   =\left(1+\sum_{q(z)=0}\frac{v_z}{(w-z)^2}\right)^{-1}>0.    \tag{12}
\]
Conversely positive upper residues imply strict interlacing by the same
partial-fraction argument and hence positive lower weights. The test
includes the two unbounded intervals. Formula (11) gives a sum of squares
on the diagonal once the lower weights are controlled.

Define symbols in an indeterminate \(t\) by
\[
 f_{m,i}(t)=\sum_k\frac{(-h_i)^k t^{2k}}{k!(mb_i)^{\underline k}},
 \qquad f_m=\prod_i f_{m,i},\qquad A_i=-f_{n,i}'/f_{n,i},\quad A=\sum_i A_i .
\]
Only terms through degree \(N\) in the factors are needed. Write \(D=d/dx\)
and use formal division at zero. Commuting \(x\) through \(f_n(D)\) gives
\[
 F_N(x;nb,h)=xq-A(D)q,\qquad
 R=\left[A(t)-N\frac{f_N(t)/f_n(t)-1}{t}\right]_{t=D}q.       \tag{13}
\]
Here (2) is used also at \(j=N,T_i\ge N-1\), where all required
denominators are positive. The quotient in (13) retains the full
stitching correction. Indeed (4) acts on each factor before division
by \(f_n\), also in degree \(N\) by the same coefficient calculation.
For real \(b_i\) the quotient is defined directly by the series.

### Two unit slot increments

When exactly two blocks are active and \(b_1=b_2=1\), the two factors in
\(f_N/f_n\) are \(1+t A_i/(2N)\). At a lower root \(z\) one has
\[
 \boxed{\quad v_z=\frac38\,\frac{A(D)q(z)}{q'(z)}
                    +\frac{4H-z^2}{8N}.\quad}               \tag{14}
\]
In fact the individual symbols satisfy
\(f_{n,i}''=(2n+1)f_{n,i}'/t+4h_i f_{n,i}\) through the required order.
Hence \(2t A_1A_2=t f_n''/f_n+(2n+1)A-4Ht\).
The double commutator applied to \(D x^n\) gives
\[
 D f_n''(D)x^n=x^2 q'-2nxq+n(xq-A(D)q).
\]
Inserting this into \(R=(A/2-t A_1A_2/(4N))(D)q\) proves (14).

The first summand is strictly positive. The polynomial \(F_N(x;nb,h)\)
is the convolution of scaled monic Chebyshev polynomials of the first
kind, by (2) with \(T_i=N-1\) (or the monic Chebyshev recurrence).
It has simple real roots by the same convolution argument as in (1),
and derivative \(Nq\). Thus its value divided by \(-q'\) at each
critical point is positive. This proves positivity on \(z^2\le4H\).
For \(z^2>4H\), (14) requires the sharper comparison
\(3N A(D)q(z)/q'(z)>z^2-4H\). The individual circle or interval
bounds do not justify dropping that comparison.

## All orders when the individual shares are small

**Theorem.** For any finite number of blocks with real \(b_i\ge1\),
\(h_i\ge0,\ H=\sum_i h_i/b_i>0\), put
\[
 p_i^*=\frac{h_i}{b_i H},\qquad
 \eta=\max_i\frac{p_i^*}{b_i}.
\]
If \(\eta\le10^{-8}\), then (11) has strictly positive weights at
every \(n\ge1\). In particular (12) holds in all degrees. There is
no restriction on the total weight, and the same threshold works
for every number of blocks. For instance any list with all active
\(b_i\ge10^8\) qualifies, as do \(10^8\) equal active unit blocks.
The constant is a sufficient bound.

The proof compares the weights to the Hermite case. The limiting
Hermite weights vanish at the spectral endpoints. Two features are
essential there. The exact slot quotient makes the perturbed limiting
weight vanish at the *moved* endpoint. A quadratic form for a path
with additional longer steps puts the actual roots strictly inside
that endpoint by enough to handle the finite-order error.

### Symbols and their bounds

Scale \(x\) by \(\sqrt{2H}\) and \(h_i\) by \(2H\), meaning that the
new variables are the old ones divided by those factors. We reuse the
letters after scaling, so \(2H=1,\ 2h_i=b_i p_i^*\). In this proof
\(p_i^*\) always denotes a share, never a polynomial. Use the symbol
variable \(s\) for the operator \(D/n\). Set
\[
 a_n(s)=-\frac1n\frac{d}{ds}\log f_n(ns),\qquad
 L_n(s)=\log\frac{f_N(ns)}{f_n(ns)},\qquad
 B_n(s)=a_n(s)-\frac{N}{n}\frac{\exp L_n(s)-1}{s}.
                                                               \tag{15}
\]
In particular \(R=B_n(D/n)q\). The following analytic extensions
agree through the needed orders, namely \(n\) for \(a_n,B_n\)
and \(n+1\) for \(L_n\).

For \(v\ge0\) define \(c_k(v)=\sum_i c_{i,k}(v)\) by
\[
 c_{i,1}=p_i^*,\qquad
 c_{i,k}(v)=
 \frac{\sum_{l=1}^{k-1} c_{i,l}(v)c_{i,k-l}(v)}
      {\max\{b_i,2b_i-2(k-1)v\}}\quad(k\ge2).
\]
Use \(c_k=c_k(0),\ \lambda=n/N\), and set
\[
 \begin{split}
 a_n(s)&=\sum_{k\ge1}(-1)^{k-1} c_k(1/n)s^{2k-1},\\
 L_n(s)&=\sum_{k\ge1}\frac{(-1)^{k-1}s^{2k}}{2k}
           n\left[c_k(1/n)-\lambda^{2k-1} c_k(1/N)\right].
 \end{split}                                                   \tag{16}
\]
The differential identity used in (14) has \(2nb_i+1\) in place of
\(2n+1\) for each block. Substituting its logarithmic derivative
gives the first recurrence with denominator \(2b_i-2(k-1)/n\).
For \(2k\le n+1\) this is at least \(b_i\). Integrating the two
logarithmic derivatives at the common argument \(ns\) gives the second
line of (16). In particular the change of order in the coefficients
as well as the factor \(\lambda^{2k-1}\) is necessary.

Drop the subscript \(n\) to denote the limits. Then \(a\) has coefficients
\(c_k\) with the same signs,
\[
 L=s a(s)-\int_0^s a(t)\,dt,\quad B=a-(e^L-1)/s,\quad
 B'(s)=(e^L-1)(1/s^2-a'(s)).                                \tag{17}
\]
Superscript \(0\) will denote the Hermite reference
\(a_n^0=a^0=s,\ L_n^0=\lambda s^2/2,\ L^0=s^2/2\), with \(B_n^0,B^0\)
defined by (15), (17).

Here are explicit bounds used below. Write
\(\|g\|_r=\sum_j |[s^j]g|r^j\), and \(\Delta g=g-g^0\), also for
finite \(n\). The binary tree expansion of the \(c_{i,k}\) has at most
\(4^{k-1}\) summands (encode a plane full binary tree by its balanced
parenthesis word). Each has \(k-1\) denominators at least \(b_i\).
Its absolute logarithmic derivative where defined is at most
\(2(k-1)^2\) for an active block. Integrating the piecewise derivative
and summing gives
\[
 c_k(v)\le(4\eta)^{k-1},\qquad
 |c_k(v)-c_k(w)|\le 2(k-1)^2 (4\eta)^{k-1}|v-w|.
\]
Consequently at radius three, for \(n\ge100\),
\[
\begin{array}{c|rrr}
 g & \|\Delta g_n\|_3,\ \|\Delta g\|_3
    & n\|\Delta g_n-\Delta g\|_3 & n\|g_n^0-g^0\|_3\\ \hline
 a &200\eta&300\eta&0\\
 L &500\eta&2000\eta&4.5\\
 B &16000\eta&160000\eta&170
\end{array}                                                     \tag{18}
\]
For \(a_n,a\) the first bound holds for every \(n\). To check the
table, sum the bounds for \(k\ge2\) with geometric factor
\((36\eta)^{k-1}\). For the first two columns of the \(a\) row the
multipliers are \(3,6(k-1)^2\). For \(L\) they can be taken to be
\(9(1+(k-1)^2/k),9(k+2(k-1)^2)\), using
\(0\le j-n(1-\lambda^j)\le j(j+1)/(2n)\) from Taylor's formula.
For the last row use submultiplicativity, division by \(s\) on
zero-constant series, and
\(e^{L_n}-e^{L_n^0}=\Delta L_n\int_0^1 e^{L_n^0+t\Delta L_n}\,dt\).
All exponentials here have norm below \(91\), also at the limit.
The last column follows by comparing \(\lambda\) to one in (15).
In addition \(\|B^0\|_3<33\).

### The root interval and the short orders

Put \(X(s)=1/s+a(s)\). There is a stationary point \(\rho\) with
\[
 |\rho-1|\le500\eta,\qquad e=X(\rho),\qquad |e-2|\le300\eta.
\]
Indeed on \([0.99,1.01]\) the first two derivatives of \(a-s\)
are bounded by \(200\eta,400\eta\) by (18), so \(X''>1\) there.
For a root \(z\) of \(q\) define
\[
 u_j=\frac{(D/n)^j q(z)}{q'(z)/n},\qquad u_0=0,\quad u_1=1 .
\]
In particular \(u_j=0\) for \(j>n\). With \(a_{n,l}=[s^l]a_n\),
\[
 z u_j=(1-(j-1)/n)u_{j-1}+\sum_{l\ge1} a_{n,l}u_{j+l},\quad 1\le j\le n .
                                                               \tag{19}
\]
Indeed \(x(D/n)^j x^n=(1-(j-1)/n)(D/n)^{j-1}x^n\).
Commuting \(x\) through \(f_n(D)\) adds the logarithmic derivative
term \(a_n(D/n)(D/n)^j q\). The \(n\) simple roots give the whole spectrum of
this matrix.

For \(n\ge100\) set \(v_j=u_j/\rho^j\), extend by zero off
\([1,n]\), and normalize this vector to Euclidean norm one. Write
\(E_l=\sum_{j\in\mathbb Z}(v_{j+l}-v_j)^2\le l^2 E_1\) by telescoping.
Taking the inner product in (19) gives
\[
 e-z=\frac{E_1}{2\rho}
     +\frac1{n\rho}\sum_{j=1}^n (j-1) v_j v_{j-1}
     +\frac12\sum_{l\ge1}[s^l]a\,\rho^l E_l
     +\sum_{l\ge1}[s^l](a-a_n)\rho^l\sum_j v_jv_{j+l}.
\]
The last term costs at most \(300\eta/n\). The terms \(l>1\) in
the preceding sum cost at most \(100\eta E_1\) since
\(l^2\rho^l\le3^l\). Use
\(2v_jv_{j-1}=v_j^2+v_{j-1}^2-(v_j-v_{j-1})^2\), including the
boundary \(j=n+1\) in the weighted sum (its product vanishes).
It follows that
\[
 e-z\ge0.48 E_1+\frac1{n\rho}\sum_{j=1}^n (j-1/2) v_j^2-300\eta/n.
\]
As \(v_j^2\le j E_1\), the weighted sum is at least
\(5.5-35 E_1\), using \(\sum_{j=1}^5 j(6-j)=35\).
Thus \(e-z\ge5.4/n\). By reflection we may use
\(y=2|z|/e\) throughout, and obtain
\[
                  0\le y<2,\qquad n(4-y^2)\ge20.              \tag{20}
\]
Indeed \(2-y\ge5.3/n\), and \(n\ge100\).

For orders \(n<100\) we give a direct spectral comparison. At either
degree \(m=n,N\), diagonally conjugate (19) using \(u_j=d_j v_j\)
with \(d_1=1,\ d_{j+1}/d_j=\sqrt{1-j/m}\) for \(j<m\).
The adjacent entries then agree. In reverse order the symmetric
part coming from the two adjacent diagonals is the path with edges
\(\sqrt{k/m},\ 1\le k<m\). Every further diagonal is a weighted
shift, of norm at most the corresponding absolute coefficient.
Their sum in norm is at most \(4\eta/(1-4\eta)<5\eta\) by (16).
The spectrum is thus within \(5\eta\) of the path spectrum, by the
resolvent norm for a symmetric matrix.

For clarity, the path of size \(m\) represents
\(m^{-m/2}\mathrm{He}_m(\sqrt m\,x)\), by determinant expansion.
The positive eigenvalues in a given path are separated from zero
by at least \(1/m\). Indeed the sum of their inverse squares is
at most \(m^2\), by the ratio of the two lowest nonzero Hermite
coefficients (remove the odd zero first). Consecutive roots are
also at distance at least \(1/m\). Between two roots the function
\(g=e^{-mx^2/4}\mathrm{He}_m(\sqrt m\,x)\) satisfies
\(g''+(m^2+m/2-m^2x^2/4)g=0\) by the Hermite equation, which
follows by differentiating its coefficient sum. Integrating against
\(g\) and using \(\int g^2\le(\text{length})^2\int(g')^2/2\)
by Cauchy–Schwarz from the left endpoint proves the separation.
The disjoint spectral neighborhoods therefore each contain one
root by continuity as the further diagonals are turned on.

For the comparison between degrees, delete either end of the upper
path. Both subpaths strictly interlace it by the determinant recurrence
and principal submatrix interlacing. The leading subpath is the lower
path multiplied by \(\sqrt{n/N}\). The trailing one has edge ratios
\(\sqrt{n(k+1)/(Nk)}\) against the lower path. These decrease to
\(n/\sqrt{n^2-1}\) for \(n\ge2\). After factoring out that minimum,
the remaining ratios are decreasing and at least one. They can be
realized by scaling the vertices on both sides by factors at least
one. Indeed the logarithms of the vertex factors, solved backwards
from zero at the last vertex, are nonnegative alternating sums.
In odd/even order the positive eigenvalues are the singular values of
the rectangular block. Scaling rows and columns up increases them
weakly by the Gram matrix comparison. Thus each positive lower root
is separated from the upper roots on either side by at least
\[
 \frac1n\min(1-\sqrt{n/N},\, n/\sqrt{n^2-1}-1)\ \ge\ 1/(3n^3).
\]
Reflection and the bound at zero handle the middle, including
\(n=1\) directly. These gaps exceed \(10\eta\) for \(n<100\), so
strict interlacing persists. This proves the short-order assertion.

### A convergent expansion at a root

Assume \(n\ge100\). The derivative recurrence also gives a convenient
extension of the weights away from the actual roots. For \(0\le y\le2\)
solve for a sequence \(u=u_n(y)\), starting with \(u_0=0,u_1=1\),
by writing (19) as
\[
 u_{j+1}=(ey/2)u_j-(1-(j-1)/n)_+ u_{j-1}
            -\sum_{l\ge3}a_{n,l}u_{j+l},\quad j\ge1.          \tag{21}
\]
Here \(t_+=\max(t,0)\). Denote the linear right side, with zeroth
and first outputs zero, by \(T_n\). Thus \(u=\sum_{m\ge0}T_n^m e_1\)
where \(e_1\) is the sequence supported at index one with value one.
This is a weighted walk sum, with signed long steps. For \(n=\infty\)
use \(a\) and replace \((1-(j-1)/n)_+\) by one. For the Hermite reference
use \(e^0=2\), with no long steps. In the sequence norms
\(|u|_r=\sup_{j\ge0}|u_j|/r^j\), the map has norm bounded by
\[
          (2+300\eta)/r+1/r^2+200\eta/r .
\]
Thus at \(r=5/2,3\) the inverse \( (I-T_n)^{-1}\) has norm at
most \(26,5\), respectively. These bounds include the infinite and
reference cases. All the solutions have norm at most one by the
fixed first coordinate and the strict contraction on the other
outputs. At a nonnegative root \(z=ey/2\), the finite sequence in
(19) solves (21), hence agrees by uniqueness.

Pair coefficients against these sequences, writing
\[
 W_n(y)=\langle B_n,u_n(y)\rangle
       =\sum_j [s^j]B_n(s)\,u_{n,j}(y)
\]
and similarly for \(W,W_n^0,W^0\). At the roots \(W_n(y)=n v_z\)
by (13) and parity. At \(y=2\) the limiting sequence is
\(u_j=j\rho^{j-1}\), since differentiating
\(X(s)s^j=s^{j-1}+a(s)s^j\) at \(\rho\) gives (21).
It belongs to both normed spaces. In particular
\[
              W(2)=B'(\rho)=0,\qquad W^0(2)=0                \tag{22}
\]
by (17). This is where the linked slot shift enters the edge
estimate. Bounding its size without retaining its derivative would
lose the cancellation.

We give details of the error estimate
\[
 |W_n(y)-W_n^0(y)|
       \le 10^6\eta(2-y)+7\cdot10^6\eta/n .                  \tag{23}
\]
In either norm \(\|\Delta T_n\|\le500\eta\), also for the limit.
From radius \(5/2\) on the input to radius \(3\) on the output,
\(\|T_n-T_\infty\|\le2/n\) and
\(\|\Delta T_n-\Delta T_\infty\|\le300\eta/n\). For the clipped
coefficient use \(j(5/6)^{j-1}/9\le1\), and for the rest use (18).
Here \(T_\infty\) designates the limiting operator. The identity
\[
 u_S-u_T=(I-S)^{-1}(S-T)u_T
\]
for the fixed points with common first coordinate gives
\[
 |\Delta u_n|_{5/2}\le13000\eta,\quad
 |\Delta u_n|_3\le2500\eta,\quad |u_n-u_\infty|_3\le10/n .
\]
The first two include \(n=\infty\), and the last includes the
reference. Subtract the equations
\((I-T_n)\Delta u_n=\Delta T_n u_n^0\) at finite and infinite order.
The three terms on the right after moving the change of operator
across are bounded by \(26000\eta/n,300\eta/n,5000\eta/n\), so
\(|\Delta u_n-\Delta u_\infty|_3\le160000\eta/n\).
Differentiating (21) in \(y\) gives
\(|\partial_y u_\infty|_3\le5\) and
\(|\partial_y\Delta u_\infty|_3\le26000\eta\), since the operator
derivatives have norm at most one and differ by at most \(200\eta\).
Differentiability follows also by the inverse identity and uniform
contraction.

Finally write \(\Delta W_n=\langle\Delta B_n,u_n\rangle+
\langle B_n^0,\Delta u_n\rangle\). Using (18), the difference from
\(\Delta W\) is bounded in units of \(\eta/n\) by
\(160000+16000\cdot10+170\cdot2500+33\cdot160000<7\cdot10^6\).
The limiting derivative is bounded in units of \(\eta\) by
\(16000\cdot5+33\cdot26000<10^6\). Equation (22) now proves (23).

### Positive path bound in the Hermite comparison

For the reference in (21) the limiting solution is
\(U_{j-1}(y/2)\), where \(U\) is the Chebyshev polynomial of the
second kind. Its absolute value is at most \(j\) by the sine formula.
The reference at finite order satisfies
\[
 u_{n,j}^0=U_{j-1}(y/2)+\sum_{l=2}^{j-1}
        U_{j-1-l}(y/2)\min((l-1)/n,1)\,u_{n,l-1}^0 .              \tag{24}
\]
This follows by substitution in the three-term recurrence. Each
insertion has a nonnegative size bound. Define \(D_0=D_1=0\) and
\[
 D_j=2\binom{j+1}4+
        \sum_{l=2}^{j-1}(j-l)\min(l/100,1)D_{l-1},\quad j\ge2.
\]
Bounding \(\min((l-1)/n,1)\) by \(\min(l/n,1)\), induction in (24) gives
\(|u_{n,j}^0-U_{j-1}(y/2)|\le D_j/n\), since
\(\sum_{l=2}^{j-1}(j-l)l(l-1)=2\binom{j+1}4\).
The elementary bound needed is
\[
                  \sum_{k\ge1}\frac{D_{2k-1}}{2^k k!}<1.5 .
\]
Indeed \(D_3=2,D_5<31,D_7<144,D_9<450\) by the displayed recursion.
Taking second differences gives
\(D_{j+1}=2D_j+j(j-1)-(1-\min(j/100,1))D_{j-1}\).
Thus \(D_j\le550\cdot 2^{j-9}\) for \(j\ge9\), using
\(\sum_{l=9}^\infty l(l-1)2^{8-l}<100\).
The tail from \(k=5\) is bounded by \((550/3840)(3/2)\), by
successive ratios at most \(1/3\), proving the claim.

The exponential in (15) now yields
\[
 \begin{split}
 W_n^0(y)
 &=1-\sum_{k\ge1}\frac{\lambda^{k-1}u_{n,2k-1}^0}{2^k k!}\\
 &\ge\frac{\lambda(4-y^2)}8-\frac{1.5}{n}.
 \end{split}
\]
For the inequality use \(\sum_{k\ge1}(2k-1)/(2^k k!)=1\)
and keep the deficit at \(k=2\), where \(U_2(y/2)=y^2-1\).
Combining this estimate with (20) and (23) gives, at each lower root,
\[
 n v_z\ \ge
 \left(\frac{100}{808}-0.005\right)(4-y^2)-\frac{1.57}{n}>0 .
\]
This proves the theorem. The signed walk expansion alone need not
have positive terms. Equations (20)–(24) control their sum, giving
positive coefficients in the kernel (11).

### A finite path formula without a share restriction

The finite coefficients in (15)–(16) and the matrix recurrence (19)
are algebraic for **all** the profiles in (2) with \(T_i=nb_i\).
In the normalization \(2H=1\), put \(b_{n,j}=[s^j]B_n(s)\).
For a lower root \(z\), let \(K_d(z)\) be the total weight of
decreasing paths from \(n\) to \(d\) on \(\{1,\ldots,n\}\).
The empty path has weight one. Multiply step weights along a path,
using the following weights for steps ending at \(d\).
\[
 d+1\longrightarrow d:\quad \frac{z}{1-d/n},\qquad
 d+1+l\longrightarrow d:\quad \frac{-a_{n,l}}{1-d/n}\quad(l\ge1).
\]
Only available vertices are used. Then
\[
 n v_z=\frac{\sum_{j=1}^n b_{n,j}K_j(z)}{K_1(z)}.             \tag{25}
\]
Indeed \(u_n\ne0\) by monicity and simplicity. Solving row \(d+1\)
of (19) backwards gives the last-step expansion for \(u_d/u_n\).
Thus \(K_d=u_d/u_n\), in particular \(K_1=1/u_n\ne0\).
Applying (15) to \(q\) proves (25) with the full slot correction.
No convergence of an infinite series is needed. Equivalently the
sign to prove is the sign of the sum over pairs of paths
\(K_1\sum_j b_{n,j}K_j\), since the denominator then becomes
\(K_1^2\).

Termwise positivity fails even at \(n=3\) for one block with \(b=1\)
and \(h=1/2\). At the lower root \(z=1\) of \(x^3-x\), the paths
give \(K_3=1,K_2=3,K_1=3\). The two paths to vertex one contribute
\(9/2\) and \(-3/2\). Since \(B_3(s)=s/2-3s^3/8\) through degree
three, (25) gives \(3v_1=1/2-1/8=3/8\). The sign issue is already
present in a strictly interlacing Chebyshev pair. A general proof
along these lines would have to group or bound the signed terms.

## Consequences and the remaining comparison

**Corollary.** The merger limit polynomials \(p_n,p_{n+1}\) strictly
interlace for every \(1\le n\le5\), for arbitrary finitely many blocks
in the parameter domain above.

For \(n\le4\), the available Euclidean steps reach a nonzero constant.
For \(n=5\), four steps bound the gcd degree by one. The two parents
have opposite parity, and the even parent's constant term in (1) is
nonzero. Any common root would therefore be nonzero and come with its
negative, contradicting that gcd bound.

At each fixed degree the existing convolution proof of simple real
roots also holds for real \(b_i\ge1\): the single-block Gegenbauer
shape is \(1+(b_i-1)m>0\). Move the nonnegative weights continuously
to a single active block, then move that block's \(b\) to one, always
retaining a positive weight. No common roots occur along this path at
the stated orders. At the endpoint the polynomials are the scaled
Chebyshev polynomials \(h^{m/2}U_m(u/(2\sqrt h))\), which strictly
interlace by their cosine zeros. Simplicity and the absence of a common
root preserve that order along the path.

For any fixed finite physical block data and any fixed start covered by
either proof, the original correlated factorial moments strictly interlace
for all sufficiently small positive \(\delta\). This follows from the
locally uniform scaling limit and its simple zeros. The permitted
\(\delta\) depends on the block data and the start, even in the
small-share range.

For \(n\ge6\) with several active blocks and \(\eta>10^{-8}\), the
general sign of (13) at lower roots is unresolved. The four pivots give
\(\deg\gcd(p_n,p_{n+1})\le n-4\). A specific test already for two
unit increments is the outer-root inequality following (14). For
larger lists the long steps in (21) are signed and the geometric
majorant in (18) need not converge. No all-profile positive path
expansion follows from this argument. Even full merger-limit
interlacing would require a further argument to reach independence,
ordinary linked factorial arrays or unrestricted Strong Factorial.

## Exact controls for the kernel

Run from the repository root with Python 3.12.3 and SymPy 1.14.0.

```sh
.venv/bin/python research/factorial/image-rigidity/verify_multiblock_merger_kernel.py
```

The [kernel controls](verify_multiblock_merger_kernel.py) compare
(13)–(16) and every row of (19) to the direct falling-factorial
coefficients on four
rational profiles at starts \(1,\ldots,16,99,100,101\), including
two unequal unit blocks, a zero weight, a nonintegral slot rate and
a profile within the small-share range. The internal run passed all
76 coefficient and derivative comparisons, detected the omitted slot change at
every tested \(n\ge2\), checked 64 full positive Euclidean chains
through start 16 and reproduced the short recursion bounds after (24).
These finite tests are separate from the all-degree proof.

## Exact replay of the pivot certificates

Run from the repository root, using Python 3 and SymPy 1.14.0:

```sh
.venv/bin/python research/factorial/image-rigidity/verify_multiblock_merger_euclidean_pivots.py \
  --output /tmp/multiblock-merger-pivots.json
```

The checker reconstructs all sixteen rational coefficient functions
symbolically, checks every coefficient of their shifted numerators and
denominators, and records canonical coefficient-list hashes in the
[receipt](multiblock_merger_euclidean_pivots_verification.json).
The fixed formulas are its deterministic exact inputs. It also checks
the second-pivot bound, compares fixed-slot differentiation and all four
pivot formulas with independent rational polynomial division at 64 pairs,
and rejects a deliberately misordered real-rooted pair. Those 64 controls
test the implementation; they are separate from the unrestricted symbolic
certificates. The current replay is internal. There is no formal
verification, independent replay, or external mathematical review.
