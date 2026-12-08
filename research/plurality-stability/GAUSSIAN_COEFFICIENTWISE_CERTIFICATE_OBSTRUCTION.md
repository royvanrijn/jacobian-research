# Coefficientwise correlation certificates fail for balanced partitions

For a balanced Gaussian partition \(A\) with reference \(T\) put
\(D_A(\rho)=S_\rho(T)-S_\rho(A)=\sum_{k\ge1}d_k(A)\rho^k\), where
\(d_k(A)=W_k(T)-W_k(A)\) and \(W_k\) is the degree-\(k\) Hermite weight.
A certificate valid for all correlations at once would multiply
\(D_A\) by a fixed power series \(g\) with nonnegative coefficients and
show that every coefficient of \(gD_A\) is nonnegative. The
\((1-\rho)^J\) hierarchy is the case \(g=(1-\rho)^{-J}\).

**Theorem (CC1).** Let \(g=\sum_j g_j\rho^j\ne0\) have nonnegative
coefficients and let \(s\) be the least index with \(g_s>0\).

1. *Two cells.* Let \(T\) be a pair of complementary half-spaces in any
   Gaussian space of dimension \(n\ge1\). There is a balanced partition
   \(B\) whose coefficient of \(\rho^{s+3}\) in \(gD_B\) is negative.
2. *Three cells.* Let \(T\) be the three \(2\pi/3\) sectors in the plane,
   or their product with unused coordinates. There is a balanced
   partition \(B\) whose coefficient of \(\rho^{s+2}\) in \(gD_B\) is
   negative.

In both cases \(B\) differs from \(T\) only outside a ball of any
prescribed radius beyond an explicit threshold, so \(B\) can be taken
arbitrarily close to \(T\) in Gaussian measure and in any finite set of
moments.

Since Borell's theorem makes the half-space optimal at every
\(0<\rho<1\), part 1 shows the failure is a defect of the certificate
type rather than evidence against optimality. In particular every level
\(J\ge1\) of the \((1-\rho)^J\) hierarchy fails: at \(m=3\) for two cells
and at \(m=2\) for three cells.

**Corollary (CC2).** For balanced planar three-cell partitions there is
no finite \(C\) with \(W_2(B)-W_2(T)\le C\,(W_1(T)-W_1(B))\) for all
\(B\). This is the planar three-cell analogue of the four-cell
reflected-box obstruction in
[RELATIVE_HERMITE_TAIL_OBSTRUCTION.md](RELATIVE_HERMITE_TAIL_OBSTRUCTION.md).
Here the competitor is a cyclic rotation of far wedges rather than a
reflection.

The exact replay
[check_gaussian_coefficientwise_certificate_obstruction.py](check_gaussian_coefficientwise_certificate_obstruction.py)
evaluates the witnesses below in closed form for \(J=1,\dots,6\). The
proof does not depend on that replay.

## Reduction to a single quadratic form

Divide by \(\rho^s\) and normalize \(g_0=1\). The coefficient of
\(\rho^m\) in \(gD_A\) is

$$
e_m(A)=\sum_{k=1}^{m}g_{m-k}\,d_k(A)=Q_m(T)-Q_m(A),\qquad
Q_m(A)=\sum_i q_m(1_{A_i}),\quad q_m(f)=\sum_{k=1}^{m}g_{m-k}\|P_kf\|^2 .
\tag{1}
$$

\(W_0\) is the same for every balanced partition, so it is omitted. Here
\(q_m\) is a positive semidefinite quadratic form with operator
\(L_m=\sum_{k\le m}g_{m-k}P_k\). For balanced \(B\), expanding about
\(T\) gives

$$
Q_m(B)-Q_m(T)=2\sum_i\langle 1_{B_i}-1_{T_i},\,u_i\rangle
+\sum_i q_m(1_{B_i}-1_{T_i})
\ \ge\ 2\sum_i\langle 1_{B_i}-1_{T_i},\,u_i\rangle,
\qquad u_i=L_m1_{T_i}.
\tag{2}
$$

The pairing is in \(L^2(\gamma)\). So \(e_m(B)<0\) whenever the linear
gain on the right of (2) is positive. The leading weight \(g_0=1\) sits
on the top degree \(k=m\). Far from the origin, the degree-\(m\) part of
\(u_i\) therefore dominates the lower degrees, whose weights are fixed
and finite.

## Two cells

Reduce to one coordinate \(x\); unused coordinates multiply every
quantity by one. Let \(H=\{x>0\}\). With probabilists' Hermite
polynomials,
\(\mathbb E[1_{(a,b)}\mathrm{He}_k]=\phi(a)\mathrm{He}_{k-1}(a)-\phi(b)\mathrm{He}_{k-1}(b)\)
for \(k\ge1\), so

$$
P_11_H=\phi(0)x,\qquad P_21_H=0,\qquad
P_31_H=-\phi(0)\,\frac{x^3-3x}{6}.
$$

At \(m=3\) the weights are \(g_2,g_1,1\), and the degree-two weight
\(g_1\) multiplies zero. Hence

$$
u_H=L_31_H=\frac{\phi(0)\,x}{6}\,\bigl(6g_2+3-x^2\bigr),\qquad
u_{H^c}=-u_H ,
\tag{3}
$$

and \(u_H<0\) for \(x>\sqrt{6g_2+3}\). For \(L\ge\sqrt{6g_2+3}\) let
\(B=(H\setminus\{x>L\})\cup\{x<-L\}\). It is balanced by symmetry. As
\(u_H\) is odd, the linear gain in (2) is
\(4\langle 1_B-1_H,u_H\rangle=-8\int_L^\infty u_H\,d\gamma_1>0\).
Therefore \(e_3(B)<0\). For \(g=(1-\rho)^{-J}\) the coefficient is
\(g_2=J(J+1)/2\), and the threshold is \(\sqrt{3J^2+3J+3}\).

The full value is elementary because \(1_B-\tfrac12\) is odd:
\(W_2(B)=0\) and \(W_k(B)=2\,\mathbb E[1_B\mathrm{He}_k]^2/k!\). The replay
uses \(L=\sqrt{6g_2+3}+1/4\) and finds

| \(J\) | \(L\) | \(e_3(B)\) |
| ---: | ---: | ---: |
| 1 | 3.25 | \(-4.38\cdot10^{-3}\) |
| 2 | 4.833 | \(-7.85\cdot10^{-6}\) |
| 3 | 6.495 | \(-7.61\cdot10^{-10}\) |
| 4 | 8.187 | \(-3.56\cdot10^{-15}\) |

For \(J=1\), the half-line does not maximize the truncated sum
\(W_1+W_2+W_3\). This agrees with the reviewer's report that the
\(J=1\) level already fails for two cells.

## Three cells

Let \(T_i\) be the sector of opening \(2\pi/3\) centered at
\(\theta_i=2\pi i/3\), and use polar coordinates \((r,\theta)\). For the
sector centered at angle \(0\),

$$
\mathbb E[1_{T_0}Z]=c_1e_1,\quad c_1=\frac{\sqrt3}{2\sqrt{2\pi}},\qquad
P_21_{T_0}(x)=\frac{c_2}{2}r^2\cos2\theta,\quad c_2=\frac{\sqrt3}{4\pi}.
$$

The second formula uses
\(P_2f=\tfrac12(x^{\mathsf T}Mx-\operatorname{tr}M)\) with
\(M=\mathbb E[f(ZZ^{\mathsf T}-I)]\). It also uses
\(\operatorname{tr}M=\mathbb E[1_{T_0}(|Z|^2-2)]=0\), which holds for any
cone of measure \(1/3\). It then uses
\(u_\theta^{\mathsf T}Mu_\theta=(2\pi)^{-1}\int_{-\pi/3}^{\pi/3}\cos2(\varphi-\theta)\,d\varphi\).
As checks, \(W_1(T)=3c_1^2=9/(8\pi)\) and \(W_2(T)=3c_2^2=9/(16\pi^2)\).
These are the first two Taylor coefficients of the closed simplex value.

At \(m=2\) the weights are \(g_1,1\), and

$$
u_i=g_1c_1\,r\cos(\theta-\theta_i)+\frac{c_2}{2}r^2\cos2(\theta-\theta_i).
$$

Trigonometric identities give

$$
u_2-u_0=\sqrt3\,r\Bigl[g_1c_1\sin\!\bigl(\theta-\tfrac{2\pi}3\bigr)
+\frac{c_2r}{2}\sin\!\bigl(2\theta-\tfrac\pi3\bigr)\Bigr].
\tag{4}
$$

Take the wedge \(R_0=\{r>L,\ \pi/3-d<\theta<\pi/3\}\subset T_0\), next to
the \(T_0|T_1\) interface, with \(0<d\le\pi/12\). On it,
\(\sin(2\theta-\pi/3)\ge1/2\) and \(|\sin(\theta-2\pi/3)|\le1\). So
\(u_2-u_0>0\) on \(R_0\) whenever \(L\ge 4\sqrt{2\pi}\,g_1\), since
\(c_1/c_2=\sqrt{2\pi}\). Thus the far part of \(T_0\) near its boundary
with \(T_1\) prefers label 2.

Let \(R_1,R_2\) be the rotations of \(R_0\) by \(2\pi/3\) and \(4\pi/3\).
Move \(R_i\) from \(T_i\) to label \(i+2\pmod 3\). Every label loses one
wedge and gains a congruent wedge of equal Gaussian measure, so \(B\) is
balanced. By rotation symmetry the linear gain in (2) is
\(6\int_{R_0}(u_2-u_0)\,d\gamma_2>0\). Hence \(e_2(B)<0\). As
\(d\downarrow0\) the threshold improves to \(L>2\sqrt{2\pi}\,g_1\), and
the violation is then of order \(e^{-L^2/2}=e^{-4\pi g_1^2}\). For
\(g=(1-\rho)^{-J}\), \(g_1=J\).

The replay computes \(Q_2(B)-Q_2(T)\) from the exact wedge moments. It
uses \(\int_L^\infty r^je^{-r^2/2}dr\) in closed form for
\(j=1,2,3\). It accumulates the change as a difference, so the
\(O(1)\) moments do not cancel numerically. With \(d=\pi/12\) and
\(L=4\sqrt{2\pi}J+1/4\):

| \(J\) | \(L\) | \(e_2(B)\) |
| ---: | ---: | ---: |
| 1 | 10.28 | \(-9.53\cdot10^{-24}\) |
| 2 | 20.30 | \(-9.35\cdot10^{-90}\) |
| 3 | 30.33 | \(-1.19\cdot10^{-199}\) |

As an independent control, a two-dimensional quadrature of the linear
gain at \(L=1.1\cdot2\sqrt{2\pi}J\), \(d=0.05\) agrees with the
closed-form linear term to ten digits:
\(3.0670\cdot10^{-9}\) at \(J=1\) and \(1.2970\cdot10^{-28}\) at
\(J=2\).

## Proof of CC2

Take \(g=1+C\rho\). Then \(e_2(B)=C\,d_1(B)+d_2(B)\), and the
three-cell witness with \(g_1=C\) makes it negative:
\(W_2(B)-W_2(T)>C\,(W_1(T)-W_1(B))\). This holds for every finite
\(C\ge0\). The proof does not use the sign of the first-moment
deficit. That deficit is nonnegative by the
[first-moment optimality of the simplex](QUANTITATIVE_SIMPLEX_FIRST_MOMENT_STABILITY.md).

## Consequences for certificates

- A single certificate for all \(\rho\) cannot come from coefficientwise
  positivity after any fixed nonnegative multiplier. This holds for
  every balanced partition class that contains \(T\) and the far swaps
  \(B\) for all large \(L\). Examples are any \(L^1\) neighbourhood of
  \(T\), and any set defined by open conditions on finitely many moments
  that contains the moments of \(T\).
- The failing index is small (\(m=s+2\) or \(s+3\)), not large. The
  large-\(m\) coefficients of \((1-\rho)^{-J}D_A\) follow the near-one
  expansion \(D_A(\rho)\sim c\,(\mathrm{Per}(A)-\mathrm{Per}(T))\sqrt{1-\rho}\)
  for partitions of finite Gaussian perimeter.
  So the obstruction does not leave "finitely many small \(m\) plus a
  near-one argument". The small indices fail outright.
- Classes bounded away from \(T\) are not covered by CC1. The far-field
  gain is at most \(e^{-4\pi g_1^2}\), up to polynomial factors, for three
  cells, and \(e^{-3g_2}\) for two cells. Where the margins of
  \(Q_m(T)-Q_m(A)\) exceed these gains, coefficientwise certificates
  remain logically possible. No such class certificate is constructed
  here. The open D900 roots near the simplex moments fall under the first
  item, so this route cannot close them.

CC1 says nothing about the sign of \(D_B(\rho)\) for the three-cell
swaps. It does not affect certificates that depend on \(\rho\), such as
the interval covers and the first-contact reduction in
[GAUSSIAN_FIRST_CONTACT_SLOPE.md](GAUSSIAN_FIRST_CONTACT_SLOPE.md).
