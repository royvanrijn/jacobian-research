# St Petersburg fluctuations of the cyclotomic λ-invariant

For \(E=[1,-1,1,-9,-8]\) of conductor \(431\), take a uniformly
chosen positive odd fundamental discriminant \(D\le X\) prime to 431.
The normal order is
\[
  \boxed{\lambda(E_D)\sim_{\mathbb P}
     \tfrac23\log\log X\,\log_2(\log\log X).}
\]
On the smaller scale \(\log\log X\) there is a circle of distinct
limit laws. They are exactly the laws for sums of independent
St Petersburg payoffs with an effective number of games
\(t=\tfrac23\log\log X\). The entire vector of counts of nonzero
payoffs, hence even the **unscaled** \(\lambda\), is asymptotically
independent in total variation of the rank and the isomorphism class
of \(\Sha(E_D/\mathbb Q)[2^\infty]\) together.

The two arguments are separate. A prime estimate uniform in the
dyadic level gives the limit laws. For independence we multiply by
fixed primes that contribute nothing to \(\lambda\) and apply a
joint Selmer theorem to **two** fixed twists at a time. The passage
to the actual group in corank one uses the low-corank converse specified
[below](#the-group-and-the-rank).

[Hatley and Ray, v2, Theorem 4.1](https://arxiv.org/pdf/2412.07308#page=16)
give lower bounds for prescribed values. The [fixed-value law at 431](HECKE_FIXED_LAMBDA_SHA.md#the-law-at-fixed-lambda)
shows strong dependence in every fixed fibre. Those fibres have
vanishing mass. The independence here controls an average over fibres,
without giving relative errors on arbitrarily rare ones.
The [local limit theorem](HECKE_ST_PETERSBURG_LOCAL.md) gives
relative asymptotics and conditional independence at each central
value and at its translates by large powers of two.

## The family and the payoffs

The proof works more generally. Let \(E/\mathbb Q\) have odd squarefree
conductor \(N>1\), good ordinary reduction at two, negative minimal
discriminant of odd valuation at every bad prime and full \(S_3\) image
on \(E[2]\). Suppose the classical \(2^\infty\)-Selmer dual over the real
cyclotomic \(\mathbb Z_2\)-extension is torsion with \(\mu=0\).
Write \(d=\lambda(E)\) for its Iwasawa degree. Use
\[
 \mathcal D(X)=\{1\le D\le X:D\text{ squarefree},
                       D\equiv1\bmod4,\ (D,N)=1\}.
\]
All six [quartic layer examples](HECKE_RADO_FAMILY.md#six-tests-including-a-failure-of-base-vanishing)
qualify, with \(d=3,2,2,2,2,3\) at \(307,431,433,503,537,741\)
respectively. The [one-layer theorem](HECKE_RADO_FAMILY.md#an-algebraic-test-for-greenbergs-conjecture)
applies by taking \(2^n>d\). With \(E_D=E^{(D)}\), it gives
\[
 \lambda(E_D)-d=\sum_{j\ge1}2^j C_j(D),\qquad
 C_j(D)=\#\{p\mid D:p\in\mathcal P_j\},                              \tag{1}
\]
where \(\mathcal P_j\) consists of \(p\nmid 2N\) with even \(a_p(E)\)
and \(1+v_2((p^2-1)/8)=j\). Denote the vector by \(C(D)\).

The field \(K=\mathbb Q(E[2])\) has unique quadratic subfield
\(\mathbb Q(\sqrt{-N})\) by the discriminant of the division cubic.
It is ramified at an odd prime, so \(K\) is disjoint from every
dyadic cyclotomic field. In \(S_3\) only the three-cycles have odd
binary trace. For \(j\ge1\) the exact valuation condition is
\[
                p\equiv 2^{j+1}\pm1\pmod{2^{j+2}}.
\]
Thus \(\mathcal P_j\) has density \((2/3)2^{-j}\). For example \(13\)
at 431 has trace \(-2\) and contributes \(2\), whereas \(7\) has
trace \(2\) and contributes \(4\). The conditional prime law given
a nonzero contribution is the fair St Petersburg game.

## The limit laws

**Theorem (St Petersburg law).**
Write \(L=\log\log X\) using natural logarithms, \(t=2L/3\),
\(m=\lfloor\log_2 t\rfloor\), \(\theta_X=t/2^m\).
For \(1\le\theta\le2\) take independent
\(P_r\sim{\rm Poisson}(\theta 2^{-r})\), \(r\in\mathbb Z\), and set
\[
 Z_\theta=-\log_2\theta+
 \sum_{r\le0}\left(\frac{2^r}{\theta}P_r-1\right)
       +\sum_{r>0}\frac{2^r}{\theta}P_r.                            \tag{2}
\]
The first series converges in mean square by summable variances.
Only finitely many positive-index terms are nonzero almost surely.
Whenever \(\theta_X\to\theta\),
\[
 Y_X=\frac{\lambda(E_D)-d}{t}-\log_2 t
          \ \Longrightarrow\ Z_\theta.                            \tag{3}
\]
In fact \(\sup_x|\mathbb P(Y_X\le x)-\mathbb P(Z_{\theta_X}\le x)|\to0\).
The laws are non-Gaussian and distinct except for the identification
\(Z_2\overset{\rm law}=Z_1\). All phases occur. In particular
\(\lambda(E_D)=d+t\log_2 t+O_{\mathbb P}(t)\).

For comparison, [Martin-Löf's theorem](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/abs/limit-theorem-which-clarifies-the-petersburg-paradox/38C6FA462D5E0F9CBBACC25F8C0A8ED4)
concerns independent games at dyadic sample sizes. See also the
[merging formula (3)–(4) of Berkes, Györfi and Kevei](https://arxiv.org/pdf/1507.02846)
with phase defined using the ceiling. We verify the match directly.

### Reciprocal prime sums with a moving modulus

Uniformly for \(j\ge1,\ x\ge3\),
\[
 \sum_{\substack{p\le x\\p\in\mathcal P_j}}\frac1p
        =\frac{(2/3)\log\log x+O_E(j+1)}{2^j}.                    \tag{4}
\]
The same estimate holds for \(1/(p+1)\), since \(p\gg2^j\) and
\(\sum_{n\gg2^j}n^{-2}\ll2^{-j}\).

To prove (4), put \(q=2^{j+2}\). For each relevant conjugacy class
represented by \((g,a)\) in \(S_3\times(\mathbb Z/q)^\times\),
apply [Thorner–Zaman, (1-11) and Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)
to \(K(\zeta_q)/\mathbb Q\) with the abelian subgroup
\(\langle g\rangle\times(\mathbb Z/q)^\times\).
Its fixed field \(F=K^{\langle g\rangle}\) is fixed for each \(g\).
Every character is the product of a fixed-field character of \(K/F\)
and a Dirichlet character pulled back by the norm from \(F\).
The latter has finite conductor dividing \(q\mathcal O_F\), since
principal generators congruent to one modulo \(q\) have norm
congruent to one there, with positivity imposed at infinity.
Hence the maximum conductor norm is \(O_E(q^{[F:\mathbb Q]})\).
Any real character on the cyclotomic factor factors modulo eight
because the square subgroup consists of the units \(1\bmod8\).
The possible exceptional terms therefore use a **fixed finite**
list of Hecke functions. Their real zeros near one stay a fixed
distance from one, by nonvanishing there for nontrivial characters
and the pole for the trivial character (also by factoring the zeta
function of \(K(\zeta_8)\) over \(F\)).

Thus for \(x\ge q^A\) with \(A\) sufficiently large depending on \(E\),
the count is \((2/3)2^{-j}{\rm Li}(x)\) with relative error
\[
 O_E\big(\exp(-c\log x/\log q)+\exp(-c\sqrt{\log x})\big)
\]
after summing the classes. Both errors integrate against
\(dx/(x\log x)\) from \(q^A\) to infinity with bounded integral,
by substituting \(\log x/\log q\) and \(\sqrt{\log x}\), respectively.
Partial summation costs \(O_E(2^{-j})\) above the cutoff.
Below it, summing over **integers** in the two classes, starting
at \(q/2\pm1\), costs \(O_A((\log q)/q)\). This also covers the
omitted main term and proves (4) even for \(x<q^A\).

### Divisibility and the critical range

For squarefree \(a\le X\) prime to \(2N\) with at most \(k\)
prime factors,
\[
 \mathbb P(a\mid D)=\prod_{p\mid a}\frac1{p+1}+O_{k,N}(X^{-1/2}),
 \qquad \mathbb P(a\mid D)\ll_N1/a.                                \tag{5}
\]
Indeed write \(D=an\). For \(n\le Y=X/a\) in the required odd class
modulo four, coprime to \(aN\), expand squarefreeness as
\(\sum_{h^2\mid n}\mu_{\rm Mob}(h)\).
Only \(h\) prime to \(2aN\) occur. Inclusion-exclusion for \(aN\)
counts the remaining integers with main term
\(Y\prod_{p\mid aN}(1-1/p)/(4h^2)\) and error \(O_{k,N}(1)\).
Summing and completing the series gives error \(O_{k,N}(\sqrt Y)\)
and the additional factor \(\prod_{p\nmid 2aN}(1-p^{-2})\).
Divide by the count at \(a=1\), asymptotic to \(c_N X\) with
\(c_N>0\). The second bound follows by counting multiples.

Let \(z=X^{1/L}\), and put \(C_j^z=\#\{p\mid D:p\le z,p\in\mathcal P_j\}\). For each fixed finite set of integers \(r\),
\[
                (C_{m+r}^z)_r\Longrightarrow(P_r)_r             \tag{6}
\]
along the stated subsequence. In a joint factorial moment of fixed
order \(k\), sum (5) over distinct primes. The total error is
\(O_{k,N}(z^k/\sqrt X)=o(1)\). Each single sum of \(1/(p+1)\)
tends by (4) to \(\theta2^{-r}\), since \(\log\log z=L-\log L\).
Repeated primes in the product of these sums cost \(o(1)\) since
the largest individual weight is \(O_r(2^{-m})\). These factorial
moments give (6), as the independent Poisson vector has finite
exponential moments in a neighbourhood of zero.

For a fixed integer \(B\ge1\) set \(J=m-B,\ H=m+B\). Three estimates
justify passage from (6) to (3).

* The probability that any \(j>H\) occurs is
  \(\ll_E (L+H+1)2^{-H}\) by (4)–(5) and a geometric sum.
* For \(j\le H\), the expected total payoff from \(p>z\) is
  \(\ll_E\sum_{j\le H}(\log L+j+1)=o(t)\) by subtracting (4)
  at the two endpoints.
* For \(U=\sum_{1\le j\le J}2^j C_j^z\), one has
  \[
      \mathbb E U=tJ+O_E(J\log L+J^2)+o(1),\qquad
      {\rm Var}(U)\ll_E L2^J+o(1).
  \]
  Indeed (5) with \(k=1,2\) bounds the sum of off-diagonal
  covariances by \(O_E(2^{2J}z^2/\sqrt X)=o(1)\) in absolute
  value. The diagonal is bounded by
  \(O_E(\sum_{j\le J}2^j(L+j+1))\) by (4)–(5).
  The mean follows from (4) and the first estimate in (5).

Now \(U/t-J\) has vanishing bias and variance with limsup
\(O_E(2^{-B})\). The remaining indices \(-B<r\le B\) give the
corresponding finite sum in (2), since
\(\log_2 t=m+\log_2\theta_X\). Let \(X\) tend to infinity and
then \(B\) grow. Chebyshev's inequality and the same two tail
bounds for the series in (2) give (3).

One can see the scale directly in the largest contribution \(M\)
(take \(M=0\) when there are none). For fixed integer \(a\),
\[
 \mathbb P(M\le 2^{m+a})\longrightarrow
       \exp\!\left(-\sum_{r>a}\theta 2^{-r}\right)
       =e^{-\theta 2^{-a}}.
\]
Indeed use (6) for \(a<r\le B\), where the probability of missing
a divisor above \(z\) tends to zero by the second estimate, and
then let \(B\) grow by the first estimate. Thus even the probability
that no single contribution exceeds \(2^m\) ranges from \(e^{-2}\)
to \(e^{-1}\) in subsequential limits.

### Why the phase survives

For \(n\) independent games paying \(2^j\) with probability
\(2^{-j}\), replace \(t\) by \(n\) in the phase and normalization.
The corresponding factorial moments are the products of category
probabilities to the specified powers times \(n(n-1)\cdots(n-k+1)\).
The low sum has mean \(nJ\) and variance at most \(n\sum_{j\le J}2^j\),
and the upper tail probability is at most \(n2^{-H}\). Thus the
same proof gives exactly (2) for the classical game.

The Lévy measure of (2) is
\[
           \nu_\theta=\sum_{r\in\mathbb Z}\theta 2^{-r}
                                      \delta_{2^r/\theta}.
\]
Indeed the log characteristic function is obtained by integrating
\(e^{iux}-1\) with the linear term \(iux\) subtracted on the atoms
indexed by \(r\le0\), and adding \(-iu\log_2\theta\).
The atoms preclude a Gaussian law and distinguish the phases
by uniqueness of the Lévy measure. Reindexing at \(\theta=2\)
moves one atom across the compensation boundary, exactly cancelling
the shift \(-1\). Every phase can be approached since \(t\) increases
continuously without bound.

The modulus of the characteristic function is at most
\(\exp(-c|u|)\) for \(u\ne0\), by taking one atom with
\(1\le |u|2^r/\theta<2\) in its real exponent. Hence each law
has a continuous density. The tail bounds for (2) are uniform on
\([1,2]\), so the laws vary weakly continuously. On every subsequence
one can extract a convergent phase, on which both distribution
functions converge uniformly to the same continuous limit. This
proves the asserted uniform approximation and tightness. Finally
\(t\log_2 t=(2/3)L\log_2 L+O(L)\), proving the normal order.
The shift \(t\log_2(2/3)\) matters at fluctuation scale.

## Independence before rescaling

Write \(S_D=\operatorname{Sel}_{2^\infty}(E_D/\mathbb Q)\),
\(n_i(D)=\dim_{\mathbb F_2}2^{i-1}S_D[2^i]\) and
\(\mathbf n(D)=(n_i(D))_{i\ge1}\). Take the bit \(b(D)\) given by
\((-1)^{b(D)}=w(E_D)\). The following probability law \(\Pi\)
includes the choice of parity.

1. Choose \(b=0,1\) equally. For \(n\equiv b\bmod2\), \(n\ge0\),
   the conditional probability of \(n_1=n\) is
   \[
     p_b(n)=\frac{2^{-n(n-1)/2}\prod_{\ell\ge1}(1-2^{1-2\ell})}
                        {\prod_{\ell=1}^n(1-2^{-\ell})}.
   \]
2. Given \(n_i\), take \(n_{i+1}\) to be the nullity of a fresh
   uniform alternating binary matrix of size \(n_i\).
   Denote the transition by \(T(n_i,n_{i+1})\).

The chain has constant parity and reaches \(b\) almost surely.
At every larger state a strict drop has positive probability.

**Theorem (Independence of the payoff counts and Selmer dimensions).**
For the uniform measure on \(\mathcal D(X)\),
\[
 d_{\rm TV}\!\left(\mathcal L_X(C,\mathbf n),
                       \mathcal L_X(C)\otimes\Pi\right)\to0 .       \tag{7}
\]
Here \(d_{\rm TV}\) denotes half the sum of absolute differences
of the masses. In particular (7) allows any test of \(C\) varying
with \(X\). The proof does not need (3).

### Selmer inputs

Use [P11.1 and its proof](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
with [Smith II, Case 2.13 and Theorem 2.14](https://arxiv.org/pdf/2207.05143v2#page=9).
The elliptic curve gives an ordinary weight-two system of odd
squarefree level with trivial character and coefficient completion
\(\mathbb Q_2\). The residual module is simple with endomorphisms
\(\mathbb F_2\). It has no invariants and \(H^1(S_3,E[2])=0\)
by the normal subgroup of order three. These are precisely the
full-image hypotheses checked in P11.1. The lattice agrees with
the elliptic one up to homothety by residual irreducibility.
On any fixed nonempty local twist family at \(2N\infty\), enlarged
at any fixed finite list of places, the law is the chain above
with the prescribed parity. The height is proportional to \(|D|\).
In our family
\[
 (-1)^{n_1(D)}=w(E_D)=w(E)(D/N),                                  \tag{8}
\]
using the Jacobi symbol. In particular parity is constant on each
such local family.

For the pair input use [independence for distinct reductions modulo four](HECKE_SELMER_INVERSE.md#the-other-side-of-the-threshold)
([Volume III, theorem on depth one](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/inverse-selmer.tex)).
Let \(\mathcal U_1\) be the good three-cycle primes \(p\equiv1\bmod8\).
They have density \(1/12\) by disjointness. They satisfy
\((p/N)=1\) by reciprocity and the sign field. For distinct
\(p,q\in\mathcal U_1\), the two systems \(E_p,E_q\) differ
by the character of \(pq\). It is nontrivial on \(G_K\) since
\(K\) is unramified at \(p\). In fact inertia at \(p\) acts through
\(-I\) on one Tate module and \(I\) on the other for some inertia
element, so their mutual depth is exactly one. Both are allowed
fixed twists. Conditional on the fixed local characters of the
variable twist \(n\) (include \(p,q\) and enlarge as in that theorem),
the two finite histories for \(pn,qn\), with \((n,pq)=1\), are
therefore asymptotically independent with the same parity \(b(n)\).
This pair input is stronger than the marginal theorem of Smith.

### Removing the dependence within each parity

For a fixed finite prefix event \(A\) of the dimension sequence,
let \(a_b=\Pi(A\mid b)\), and let
\(f(D)=1_A(\mathbf n(D))-a_{b(D)}\). For any \(|h_X|\le1\) on
the count vectors we show
\[
                  \mathbb E_X[h_X(C(D))f(D)]=o(1)                 \tag{9}
\]
uniformly. We give the prime averaging argument, related to the
[bilinear criterion of Bourgain, Sarnak and Ziegler, Theorem 2](https://arxiv.org/pdf/1110.0992).
Here \(h_X\) need not be multiplicative.

Take a fixed finite \(P\subset\mathcal U_1\),
\(W=\sum_{p\in P}1/(p+1)\), and \(\omega_P(D)=\sum_{p\in P}1_{p\mid D}\).
By (5), \(\mathbb E_X(\omega_P-W)^2\le W+o(1)\).
In \(W\) times the expectation in (9), replace \(W\) by
\(\omega_P\) at cost at most \(\sqrt W+o(1)\).
For \(D=pn\), \(C(pn)=C(n)\) and \(n\in\mathcal D(X/p)\).
The modified expectation is
\[
 \frac1{|\mathcal D(X)|}\sum_{n\in\mathcal D(X)}h_X(C(n))
         \sum_{\substack{p\in P,\ p\nmid n\\pn\le X}}f(pn).
\]
Cauchy–Schwarz bounds its squared modulus by the mean square of
the inner sum. The diagonal is at most \(W+o(1)\). Each off-diagonal
sum is \(o(X)\), since it runs through \(n\in\mathcal D(X/\max(p,q))\)
prime to \(pq\), and the preceding pair law gives mean zero for the
product on each of finitely many local families. Thus the limsup
in absolute value in (9) is at most \(2/\sqrt W\). The reciprocal
sum on \(\mathcal U_1\) diverges, so we may send \(W\) to infinity
after taking the height limit.

### Parity itself

It remains to show \(\mathbb E_X[h_X(C(D))w(E_D)]=o(1)\) uniformly.
The dependence of the sign on the transpositions makes this a
separate step. Use primes \(p\equiv5\bmod8\) in \(\mathcal P_1\).
Give a split prime weight \(u_p=3\) and a transposition weight
\(u_p=1\). Their densities are \(1/24\) and \(1/8\), respectively.
Both add the same unit vector \(e_1\) to \(C\), but by reciprocity
their symbols \(\epsilon_p=(p/N)\) are \(+1,-1\), respectively.

For these primes up to \(R\), put \(W_R=\sum u_p/(p+1)\),
\(B(y)=\sum_{p\le y}u_p\), \(A(y)=\sum_{p\le y}u_p\epsilon_p\),
where the last two sums use the full indicated sets up to \(y\).
Then \(W_R\to\infty\) and \(A(y)=o(B(y))\) by fixed-field Chebotarev.
Replace \(W_R\) by \(\sum_{p\le R,\ p\mid D}u_p\) as before,
with cost at most \(\sqrt{3W_R}+o(1)\) for fixed \(R\).
Opening the prime sum gives factors \(h_X(C(n)+e_1)w(E_n)\)
by (8). Restoring the excluded terms \(p\mid n\) in this expression
costs \(O_E(\sum_p u_p/p^2)=O_E(1)\) after normalization.
The absolute value of the resulting average is bounded by
\[
   \frac1{|\mathcal D(X)|}\sum_{n\in\mathcal D(X)}
                   |A(\min(R,X/n))|.
\]
For every \(\eta>0\), \(|A(y)|\le\eta B(y)+O_\eta(1)\).
The corresponding average of \(B\) is \(O_E(\sum_{p\le R}u_p/p)
=O_E(W_R)\) by counting multiples. Divide by \(W_R\), let \(X\)
and then \(R\) grow, and finally let \(\eta\) decrease to zero.
This proves the parity assertion.

Together with (9) this gives
\(\sup_{|h_X|\le1}|\mathbb E_X h_X(C)(1_A-\Pi(A))|\to0\).
Every path of positive \(\Pi\)-mass is specified by a finite prefix
ending at zero or one, because actual dimensions also decrease
weakly with constant parity by the alternating pairing. For each
such path choose the signs of the mass differences as \(h_X\).
This gives convergence of the sum of absolute differences over
**all** count vectors for that path. Finitely many paths cover
arbitrarily close to unit mass for \(\Pi\), and hence also for the
empirical law. This proves (7).

## The group and the rank

**Corollary (Joint law with the two-primary group).**
In (7) one may replace \(\mathbf n\) by
\((\operatorname{rank} E_D(\mathbb Q),\Sha(E_D/\mathbb Q)[2^\infty])\)
and \(\Pi\) by the law assigning to \((b,B\oplus B)\) the mass
\[
  \frac12 p_b(r_1)\prod_{i\ge1}T(r_i,r_{i+1}),\qquad
  r_i=b+2\dim_{\mathbb F_2}(2^{i-1}B/2^iB),                         \tag{10}
\]
for \(b\in\{0,1\}\) and each finite abelian two-group \(B\).
Consequently (3) holds unchanged conditional on any such pair,
and every phase limit is independent of the pair.

Indeed \(S_D\) is a sum of divisible copies of \(\mathbb Q_2/\mathbb Z_2\)
and a finite doubled group by the alternating Cassels–Tate pairing
as in P11.1. The eventual value of \(n_i\) is the corank, and
its excess over that value counts cyclic factors of order at least
\(2^i\). By Kummer the finite quotient is also the quotient of
\(\Sha[2^\infty]\) by its maximal divisible subgroup, since the
Kummer kernel is divisible and splits. Thus (7) gives (10) for
**Selmer corank and this finite quotient** without a finiteness input.

On reaching zero the rank is zero and the quotient already gives
the entire two-primary group. On reaching one use the
[low-corank Selmer converse, Theorem 1.1, p. 3](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at \(p=2\) for the rational elliptic curve \(E_D\) with the full
Kummer local conditions. It gives rank one and finite Sha.
The remaining paths have probability \(o(1)\). Applying a map to
the variables in (7) and changing outcomes on this exceptional
set costs \(o(1)\) in total variation. This proves (10).

For instance put \(c=\prod_{\ell\ge1}(1-2^{1-2\ell})\).
The trivial group has mass \(c/2\) with rank zero and \(c\)
with rank one. Thus the same fluctuations occur on the proportion
\(3c/2\) with trivial two-primary group. In the other direction,
(7) gives vanishing **mean** total variation distance of the
conditional law in (10) given the exact \(\lambda\) from its
limit, averaged with the actual frequencies of \(\lambda\).
This permits exceptional fibres such as \(\lambda=2\) at 431.

## Evidence and scope

The arguments are written proofs. The algebraic inputs for the six
examples can be replayed from the repository root with Python 3.12.3
and PARI/GP 2.15.4 using
[the layer checker](hecke-slice-profiles/replay/check_rado_family.py).

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py --algebraic-only
~~~

The internal replay returned the six degrees listed above.
The independence proof uses the internal joint Selmer theorem.
The low-corank converse is an imported preprint result, used only
to pass from corank one to the actual rank and group. Neither the
probability argument nor those inputs receive independent review
or formal verification from the replay.
