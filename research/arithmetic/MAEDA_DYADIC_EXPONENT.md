# The normalization exponent at two in power-of-two weights

Let \(k=4K=2^a\), \(a\ge4\), \(d=\lfloor K/3\rfloor\).
Use the full level-one cuspidal Hecke order \(\mathbb T\) of
[M1](MAEDA_PERIOD_ORDERS.md), \(A=\mathbb T\otimes\mathbb Q\),
its normalization \(\mathcal O\) in \(A\), and
\[
 E_k=\exp(\mathcal O/\mathbb T).
\]
Write \(v=v_2\), with \(v(0)=+\infty\), and let \(\sigma\) count binary
ones. The main result below is
\[
              v(E_k)=4d-5+\sigma(d)-v(d)=k/3+O(\log k).
\]
The corresponding index has valuation \(2d^2+O(d\log d)\).
Thus even the exact index at two would give a very poor upper bound
for the exponent. The **odd part** of \(E_k\) still needs a global bound.

We use a finite matrix for the Hecke operator on the classical cusp
space. The indices of its diagonal factors will also label the individual
local projectors. Define, for \(i\ge1\),
\[
 g_i=v((3i)!/i!)-1,\qquad \beta_i=2g_i+3,\qquad
 b_i=i-1+v(i!)=2i-1-\sigma(i).
\]
Both \(g_i\) and \(b_i\) increase strictly from zero. For \(g_i\) use
the consecutive quotient \(3(3i+1)(3i+2)\). Since \(K=3d+\epsilon\)
with \(\epsilon=1,2\), the binary digits of \(d\) alternate, starting
with a one from the left. In particular \(v(d)\le1\) and \(3d=d+2d\)
has no carries. Hence
\[
 g_d=2d-1+\sigma(d)-\sigma(3d)=b_d.                         \tag{26}
\]

## A rectangular factorization

[Buzzard–Calegari](https://arxiv.org/pdf/math/0311364), §2, use a
scaled coordinate and triangular factors in weight zero. Here the
weight enters both the coefficient matrix and its factors. Keeping
columns up to \(2d\) will be essential for the action on the first
\(d\) coefficients.

Write \((x)_r=\prod_{l=0}^{r-1}(x+l)\) and
\([x]_{r,2}=\prod_{l=0}^{r-1}(x+2l)\). Use indices starting at one.
For \(1\le i\le d,\ 1\le j\le 2d\), set \(C_{ij}=0\) for \(j>2i\)
and otherwise put
\[
 C_{ij}=(-1)^j(2K-3j)
            \frac{(K+i-2j-1)!}{(K-i-j)!(2i-j)!}.
\]
All factorial arguments are nonnegative since \(K>3d\).

**Lemma M16 (Finite triangular factors).**
One has \(C=LDR\) with \(L\) unit lower triangular, \(D\) diagonal
and \(R\) of size \(d\times 2d\), supported on \(n\le j\le 2n\)
in row \(n\). The nonzero entries are given by
\[
\begin{aligned}
 L_{n+r,n}&=\frac{(3n-K)_r(n-K-r+1)_{2r}}
 {(2n+1-K)_r\,2^r[2n+1]_{r,2}\,r!},\\
 R_{n,n+r}&=\frac{3n+3r-2K}{3n-2K}
 \frac{(3n-2K)_r(n-r+1)_{2r}}
 {(2n+1-K)_r\,2^r[2n+1-2K]_{r,2}\,r!},\\
 D_n&=2/R_{n,2n}.
\end{aligned}                                                   \tag{27}
\]

*Proof.* The displayed denominators do not vanish. In particular
\(2n+r\le3d<K\) in both formulas. Remove the column factor by setting
\(C'_{ij}=C_{ij}/(2K-3j)\) and
\(R'_{nj}=R_{nj}(2K-3n)/(2K-3j)\). Put
\[
 p_i=i(i-K),\quad z_i=K^2-(i-1)^2,\quad w_j=K^2-(j-1-K)^2,
 \quad a_i=\frac{i-K}{2(2i-1)},\quad c_j=\frac{j}{2(2j-1-2K)}.
\]
Taking consecutive ratios in (27) gives
\[
\begin{aligned}
 (p_i-p_n)L_{in}&=a_i(z_i+4p_n)L_{i-1,n},\\
 (p_j-p_n)R'_{nj}&=c_j(w_j+4p_n)R'_{n,j-1}.
\end{aligned}                                                   \tag{28}
\]
Here and below row or column zero vanishes. For the upper endpoint
use \(w_{2n+1}+4p_n=0\). For example the two quadratic factors on
the right are \((K-2n-i+1)(K-2n+i-1)\) and
\((2n-j+1)(2n+j-1-2K)\). Eliminating \(p_n\) by cross multiplication,
each outer product \(M_{ij}=L_{in}R'_{nj}\) satisfies
\[
\begin{aligned}
 0={}&(p_i-p_j)M_{ij}-a_i(z_i+4p_j)M_{i-1,j}\\
 &+c_j(w_j+4p_i)M_{i,j-1}
      +4a_ic_j(w_j-z_i)M_{i-1,j-1}.                          \tag{29}
\end{aligned}
\]

To check (29) on \(C'\), for \(j\le2i\) set
\(x=K+i-2j,\ y=K-i-j,\ h=2i-j\). The three preceding entries
divided by the current one are
\[
 \frac{h(h-1)}{(x-1)(y+1)},\qquad
 -\frac{x(x+1)}{(y+1)(h+1)},\qquad
 -\frac{xh}{(y+1)(y+2)}.
\]
Use zero for the first when \(h=0,1\). After cancellation of \(x-1\)
in the first term involving a ratio, the identity to check is
\[
\begin{aligned}
0={}&(p_i-p_j)(y+1)
 +a_i(i+2j-K-1)h(h-1)\\
 &-c_j(2i+j-1-2K)x(x+1)+4a_ic_j(K+i-j)xh.
\end{aligned}
\]
It follows by expanding with \(2(2i-1)a_i=i-K\) and
\(2(2j-1-2K)c_j=j\). For \(j=1\) the last two summands cancel,
so omitting the formal column zero is valid. For \(j>2i\) only the
preceding column at \(j=2i+1\) could contribute and its multiplier
vanishes.

Since \(i+j<K\), the coefficient \(p_i-p_j\) is nonzero off the
diagonal. Thus (29) determines every entry from the diagonal by
induction on \(i+j\). A linear combination of the outer products can
match any diagonal, successively, since both triangular factors have
diagonal one. Restoring the column factor gives \(C=LDR\) for some
diagonal \(D\). At \(j=2i\) only \(n=i\) contributes and the entry
is 2, proving (27). \(\square\)

## The scaled lattice

For any indexed matrix let \(\widetilde X_{ij}=(i/j)X_{ij}\).
This operation respects products, including rectangular ones. Put
\[
 L_{0,in}=(i/n)4^{i-n}L_{in},\quad
 R_{0,nj}=(n/j)4^{j-n}R_{nj},\quad
 D^*_n=4^{2n}D_n/2.
\]
Write \(R_{00}\) for the first \(d\) columns of \(R_0\).

**Lemma M17 (Valuations and inverse row).**
Over \(\mathbb Z_2\), \(L_0\equiv I,\ R_0\equiv(I\ 0)\pmod2\).
Moreover
\[
 v(D^*_n)=\beta_n,\qquad
 g_n+v(R_{0,nj})\ge b_j,\qquad
 v((R_{00}^{-1})_{1n})=g_n.                                 \tag{30}
\]

*Proof.* For \(j=n+r,\ 0\le r\le n\), the valuations of the factors
in \(R_{0,nj}\) do not change on replacing \(K\) by zero. The offsets
of \(K\) are positive and at most \(3n<K\), those of \(2K\) are
positive and at most \(6d<2K\), and the step-two products are odd.
The initial ratio cancels \(n/j\) at zero. Thus
\[
 v(R_{0,nj})=r+v((3n)_r)+v\binom nr
                    +v((n+1)_r)-v((2n+1)_r).
\]
The last difference is at least \(-\lfloor r/2\rfloor\) by taking
the even terms of the denominator. This proves divisibility by two
for \(r>0\). For \(L_{0,jn}\) in the same range with \(j\le d\),
the valuation has the additional term \(v(j)-v(n)\), and \(3n\)
in the numerator absorbs the loss for \(r>0\). For \(L\) with \(r>n\),
use divisibility of a product of consecutive integers by the factorial
of its length. This gives
\[
 v(L_{0,n+r,n})\ge r+v((2r)!)-v((2n+1)_r)-v(n)>0.
\]
Indeed \(v((2n+1)_r)=r+\sigma(n)-\sigma(2n+r)\) and
\(v((2r)!)=r+v(r!)\), with
\(v(r!)\ge\lfloor\log_2 r\rfloor\ge\sigma(n)\) for \(n<r\).
The latter digit bound follows because the least integer with \(s\)
ones is \(2^s-1\).

Expanding the factorials in the formula for \(R_0\) and using
\(v((2n)!)=n+v(n!)\) gives
\[
 g_n+v(R_{0,nj})=b_j+v\binom n{j-n}
                           +v\binom{2n+j-1}{n-1}              \tag{31}
\]
on its support. At \(j=2n\), (27) gives
\(v(D_n^*)=4n-v(R_{n,2n})=1+2v((3n)!/n!)\) by the same
factorial identity.

For the inverse, let \(U\) be the transpose of the first \(d\)
columns of \(R'\). By (28),
\(A' U=B' U\operatorname{diag}(p_j)\), where the lower bidiagonal
matrices \(A',B'\) have diagonals \(p_j,1\) and subdiagonals
\(-c_j w_j,4c_j\) respectively in row \(j\).
For \(n>1\) put \(y=e_n^t U^{-1}(B')^{-1}\). Then \(yA'=p_n yB'\),
\(y_n=1\), and
\[
 y_j=\frac{c_{j+1}(w_{j+1}+4p_n)}{p_j-p_n}y_{j+1}
 \quad (j<n),\qquad
 (U^{-1})_{n1}=(yB')_1=y_1\frac{w_2+4p_1}{w_2+4p_n}.
\]
Again all valuations agree with their values at \(K=0\), since
\(w_{j+1}+4p_n=(2n-j)(2n+j-2K)\) and
\(p_j-p_n=(j-n)(j+n-K)\). Up to odd units the product at zero is
\[
 \frac{2^{1-n} n!\prod_{j=2}^{n-1}(2n-j)(2n+j)}
 {\prod_{j=1}^{n-1}(n-j)(n+j)}
 =\frac{2^{1-n}n(3n-1)!}{(2n-1)(2n+1)!}.
\]
Its valuation is \(1-n+v((3n)!)-v((2n)!)\). Restoring the
column and row factors multiplies the first inverse row in column
\(n\) by \(4^{n-1}(2K-3n)/(n(2K-3))\), of valuation \(2n-2\).
This gives \(g_n\), also valid at \(n=1\). \(\square\)

## From the finite factors to the Hecke matrix

**Theorem M18 (All classical slopes in these weights).**
On \(S_k(\mathrm{SL}_2(\mathbb Z))\) the eigenvalues of \(T_2\)
are distinct elements of \(\mathbb Q_2\) with valuations
\(\beta_1,\ldots,\beta_d\). In particular
\(A=\mathbb Q[T_2]\) and \(A\otimes\mathbb Q_2=\mathbb Q_2^d\).

*Proof.* First work with the basis \(64^j h_j\), where
\(h_j=\Delta^j E_4^{K-3j}\). For operators on series use the first
\(d\) positive coefficients of the output to define coordinates.
This recovers the actual matrix for \(T_2\), since the \(h_j\) are
unit triangular. Write \(U_2\) for taking the even coefficients and
halving the indices.

Use [M3, (5) and the two identities following it](MAEDA_PERIOD_ORDERS.md).
With \(F=\Delta(q^2)/\Delta(q)\), \(G=64F\), \(u=16F(q)\),
\(u'=16F(-q)\), \(t=256F(q^2)\) we have
\[
 u+u'=3t+t^2,\quad uu'=-t,\qquad
 64^j h_j=4^j E_4(q^2)^K\frac{u^j(1+16u)^{K-3j}}{(1+u)^K}
          =E_4(q)^K\frac{G^j}{(1+4G)^{3j}}.
\]
The two roots can be parametrized by
\(t=z^2/(1+z),\ u=z(1+z),\ u'=-z/(1+z)^2\).
Then \(1+u=(1+z)(1+t)\) and \(1+u'=(1+t)/(1+z)\). Consequently
\[
 [t^i](1+t)^K\left(\frac{u^j}{(1+u)^K}
                    +\frac{(u')^j}{(1+u')^K}\right)
   =[z^{2i-j}](2+z)(1+z)^{i+j-K-1}=C_{ij}.                  \tag{32}
\]
Indeed the symmetric series on the left is a series in \(t\), and
powers of degree \(j\) in the roots have order at least \(\lceil j/2\rceil\)
after summing. In the formal residue for coefficient extraction,
\(dt/t=(2+z)dz/((1+z)z)\), and substitution multiplies the residue
by two since \(t\) has order two. This follows on monomials by
differentiating all powers except the logarithmic term. The two
summands have equal residues by \(z\mapsto-z/(1+z)\), which preserves
\(t\) and exchanges the roots. Expanding the resulting negative
binomial gives (32), including 2 at \(j=2i\).

Let \(W,Q\) be square of size \(d\), \(V\) of size \(2d\times d\),
and \(C^*\) of size \(d\times 2d\). Define
\[
 W_{ij}=4^{i-j}\binom{-3j}{i-j},\quad
 Q_{ij}=4^{i-j}\binom{-K}{i-j},\quad
 V_{ij}=4^{i-j}\binom{K-3j}{i-j},\quad
 C^*_{ij}=4^{i+j} C_{ij}/2
\]
with zero for negative lower binomial index. The matrix of \(U_2\)
in these coordinates is \(W^{-1}QC^*V\). In fact \(V\) expands
\((1+16u)^{K-3j}\) with the input powers scaled by \(4^j\).
Averaging at \(q,-q\) and replacing \(q^2\) by \(q\) gives the
factor \(1/2\) and changes \(t\) to \(4G\). Equation (32) shows
why columns above \(2d\) can be discarded. The factor \(Q\) removes
\((1+t)^K\) and \(W^{-1}\) takes the output in powers of \(G\),
after division by \(E_4^K\), back to the scaled basis. Both series
coordinate changes are triangular since \(G\) has order one and
\(E_4\) has constant term one.

Now use the basis \(64^j h_j/j\), applying the tilde operation to the
entire matrix. The three tilded binomial matrices are integral at two
and reduce to the identity with zero padding as needed. For \(r=i-j>0\)
use \(v\binom mr\ge v(m)-v(r)\) from \(r\binom mr=m\binom{m-1}{r-1}\).
In each case \(v(m)\ge v(j)\), so the entry has valuation at least
\(2r-v(r)>0\). By (27), \(\widetilde{C^*}=L_0D^*R_0\).
Write \(H\) for the matrix of \(T_2-U_2\), coming from
\(2^{k-1}h(q^2)\) on an input \(h\), in the new basis. Integrality
in the original basis through the first \(d\) coefficients gives
\[
 v(H_{ij})\ge k-1+6j-6i+v(i)-v(j)\ge6d+5.
\]
The actual matrix is therefore
\[
 \mathcal A=\mathcal L D^*\mathcal R,\qquad
 \mathcal L=\widetilde W^{-1}\widetilde Q L_0,\qquad
 \mathcal R=R_0\widetilde V+(D^*)^{-1}\mathcal L^{-1}H.          \tag{33}
\]
Both outside factors are the identity modulo two by M17 and
\(\beta_i\le2b_d+3\le4d-1\). We record two stronger conclusions for
use below,
\[
 g_i+v(\mathcal R_{ij})\ge b_j,\qquad
          v((\mathcal R^{-1})_{1i})=g_i.                       \tag{34}
\]
For the first use (30) and lower triangularity of \(\widetilde V\).
After adding \(g_i\), the correction has valuation at least
\(6d+2-g_i>b_d\). For the second let \(x=e_1^t R_{00}^{-1}\), so
\(v(x_i)=g_i\). Then \(x\mathcal R\equiv e_1^t\pmod{2^{g_d+1}}\).
Indeed the first \(d\) columns of \(R_0\) give the first row of
\(\widetilde V\), and column \(l>d\) gives valuation at least
\(b_l>b_d=g_d\) before multiplication by \(\widetilde V\). The
correction also disappears. Multiply by the integral inverse of
\(\mathcal R\) and use strict increase of \(g_i\).

Conjugate \(\mathcal A\) to \(\mathcal R\mathcal L D^*\).
In the coefficient of degree \(d-m\) of its monic characteristic
polynomial \(f\), the principal minor on \(1,\ldots,m\) has valuation
\(\sum_{i\le m}\beta_i\) since the corresponding minor of
\(\mathcal R\mathcal L\) is odd. Every other principal minor of size
\(m\) has strictly larger valuation. For each \(s\), substitute
\(X=2^{\beta_s}Y\) in \(f\) and divide by the least coefficient
power of two. Only degrees \(d-s,d-s+1\) survive modulo two. Hence
1 is a simple residual root and lifts uniquely in \(\mathbb Z_2\)
by successive binary digits. This supplies all \(d\) distinct roots.
The minimal polynomial has degree \(d=\dim A\) by M1. \(\square\)

This proves the specialization of
[Buzzard–Calegari, Conjecture 1, p. 2](https://arxiv.org/pdf/math/0311364)
to these weights. Their Theorem 1 concerns overconvergent weight zero.
Indeed the predicted \(i\)-th increment here is the valuation of
\[
 2^{2i}\frac{(k-8i)!(k-8i-3)!(k-12i-2)}
                  {(k-12i)!(k-6i-1)!}.
\]
On expanding the factorial ratios, every \(k-h\) has \(0<h<k\),
so its valuation equals \(v(h)\). This yields the valuation of
\(2^{2i}(12i-1)!(6i)!(12i+2)/((8i-1)!(8i+2)!)\), equal to
\(\beta_i\) by repeated use of \(v((2n)!)=n+v(n!)\).
The truncation results of [Chiriac–Jorza, Theorem 2](https://arxiv.org/pdf/1912.02909)
are for initial segments. Here the last slope is needed as well.

## The full normalization at two

**Theorem M19 (Exact exponent and index at two).**
For the power-of-two weights above,
\[
\begin{aligned}
 e_2(k):=v(E_k)&=6(d-1)-g_d-v(d)=4d-5+\sigma(d)-v(d),\\
 I_2(k):=v([\mathcal O:\mathbb T])
       &=3d(d-1)-\sum_{s=1}^d(g_s+v(s)).
\end{aligned}                                                    \tag{35}
\]
The projector onto the line of largest slope attains the exponent
valuation.

*Proof.* In the basis of (33), choose primitive integral eigenvectors
\(w_s\) for the eigenvalues \(\lambda_s\) of valuation \(\beta_s\).
These exist by M18 and rescaling. From
\[
   \mathcal Rw_s=\lambda_s(D^*)^{-1}\mathcal L^{-1}w_s
\]
the entries of \(\mathcal Rw_s\) for \(i<s\) have valuation at least
\(\beta_s-\beta_i\), and the entries of \(\mathcal L^{-1}w_s\)
for \(i>s\) have valuation at least \(\beta_i-\beta_s\).
Thus \(w_s\equiv e_s\bmod2\). Applying the first inverse row in
(34) to \(\mathcal Rw_s\) gives
\[
                       v((w_s)_1)=g_s.
\]
The \(s\)-term has this valuation, later ones have larger \(g_i\),
and earlier ones have \(g_i+\beta_s-\beta_i>g_s\).

The dual rows \(z_s\) of the eigenbasis are integral and reduce to
\(e_s^t\). Since \(z_s\mathcal R^{-1}=\lambda_s^{-1}z_s\mathcal L D^*\),
the \(i\)-th entry of \(z_s\mathcal R^{-1}\) has valuation at least
\(\max(0,\beta_i-\beta_s)\). Multiplying back by \(\mathcal R\) and
using (34) now gives
\[
 v((w_s)_1(z_s)_j)\ge b_j,\qquad
 v((w_d)_1(z_d)_d)=b_d.                                       \tag{36}
\]
Indeed \(g_s+\max(0,\beta_i-\beta_s)\ge g_i\) and (26) gives equality
in the stated corner.

By M18 the completed normalization is \(\mathbb Z_2^d\), with basis
the projectors \(P_s=w_sz_s\). Here we use the usual decomposition
of a number field's integers at two into the product of the integers
of the completions, applied to each field of \(A\). Equivalently,
the lattice of elements of \(A\) integral in all the dyadic coordinates
is \(\mathcal O\otimes\mathbb Z_{(2)}\), since their multiplication
polynomials have coefficients in \(\mathbb Q\cap\mathbb Z_2\) and
one can clear odd denominators. Its closure is the entire product
by density of \(A\) and openness of \(\mathbb Z_2^d\).

By the integral pairing in M1 an operator in \(A\otimes\mathbb Q_2\)
lies in \(\mathbb T\otimes\mathbb Z_2\) exactly when its first Fourier
coefficient on every \(h_j\) lies in \(\mathbb Z_2\). For \(P_s\)
these numbers are
\[
                  a_1(P_s h_j)=j\,64^{1-j}(w_s)_1(z_s)_j.       \tag{37}
\]
Thus (36) bounds the denominator valuation in column \(j\) by
\[
 H(j)=6(j-1)-b_j-v(j)=4j-5+\sigma(j)-v(j).
\]
Its maximum is at \(d\). In fact for \(j=d-t\), \(1\le t<d\), let
\(l\) be the binary length of \(t\). The low \(l\) bits gain at most
\(l\) ones, and the higher block either stays fixed or is decremented
by one. In the latter case the block is positive with at most one
trailing zero by alternation, so its count cannot increase.
Hence \(\sigma(j)-\sigma(d)\le l\le t\), while \(v(d)\le1\).
This gives \(H(d)-H(j)\ge3t-1>0\). Equality in (36) at \(d\)
proves the first formula of (35), even for \(d=1\).

Finally the matrix (37) has determinant valuation
\(\sum_s g_s+\sum_j v(j)-3d(d-1)\) since the dual rows form a
unimodular matrix. The coordinate lattice for \(\mathbb T\) is
\(\mathbb Z_2^d\) in this first-coefficient test, so negating that
valuation gives \(I_2(k)\). \(\square\)

## What is left for a rational splitting

**Proposition M20 (An odd trace bound and the remaining threshold).**
Let \(G_d=(\operatorname{Tr}(T_iT_j))_{1\le i,j\le d}\) be the regular
trace matrix from [M11](MAEDA_PROJECTORS.md). Write \(t_1\mid\cdots\mid t_d\)
for its positive Smith factors, using \(t_0=1\) if \(d=1\).
For \(N>0\) put \(s_{\rm odd}(N)=\prod_{p>2}p^{\lfloor v_p(N)/2\rfloor}\).
Then
\[
 E_k\mid 2^{e_2(k)}\,s_{\rm odd}(t_{d-1}t_d).                   \tag{38}
\]
If a nonzero proper rational component exists and \(k\ge4096\),
put \(B=1+\lfloor\sqrt d\rfloor\) and
\(J=\min(e_2(k),4B-5+\sigma(B))\). Its projector \(P\) must satisfy
\[
 \frac{B^{(k-1)/2}}{2^J}
 \le M(P)_{\rm odd}\le (E_k)_{\rm odd}
                      \le s_{\rm odd}(t_{d-1}t_d).             \tag{39}
\]
For every sequence of these weights tending to infinity,
\[
 \frac{\log E_k}{k\log k}
   =\frac{\log (E_k)_{\rm odd}}{k\log k}+O(1/\log k).
\]
In particular a limsup below \(1/4\) for the odd quotient exponent,
or even for the right side of (39) on this logarithmic scale,
would force one orbit eventually.

*Proof.* The odd-prime argument applies to any order in an étale
number algebra. Fix an odd prime \(p\). Diagonalize the trace pairing
over \(\mathbb Z_p\) with diagonal entries \(p^{a_i}u_i\), \(u_i\)
units and \(a_i=v_p(t_i)\) increasing weakly. Indeed an entry of
minimum valuation gives a primitive vector of that norm valuation,
using a sum of two basis vectors if all diagonals have higher valuation
and using that 2 is a unit. One can split off that vector integrally
and iterate. The resulting exponents are determined by Smith form.

Suppose \(e=v_p(E_k)>0\). Choose \(x\) in the local normalization
with \(y=p^e x\) primitive in the order. The pairings of \(y\) with
the order lie in \(p^e\mathbb Z_p\), and its norm for the trace
pairing lies in \(p^{2e}\mathbb Z_p\), by integrality of the traces
of \(xT\) and \(x^2\). Thus \(v_p(y_i)\ge e-a_i\) in diagonal
coordinates. If \(e>a_{d-1}\), only the last coordinate can be a
unit. The other norm terms have valuation at least
\(2e-a_{d-1}\), so the last must also, forcing
\(a_d\ge2e-a_{d-1}\). When \(e\le a_{d-1}\), the same inequality
already holds. This proves \(2e\le a_{d-1}+a_d\). For \(d=1\)
the order is \(\mathbb Z\). Combine with M19 to obtain (38).

Every rational projector belongs to the normalization. Thus
\(M(P)\mid E_k\), giving (39) with \(e_2(k)\) in place of \(J\)
by [M11–M12](MAEDA_PROJECTORS.md).

To sharpen the lower bound, take the last nonzero Hecke coefficient
\(c_m\) of \(P\), so \(m\ge B\) and \(c_m=a_1(P h_m)\) by M11.
Over \(\mathbb Q_2\) the projector is a sum of distinct \(P_s\).
Equations (36)–(37) give \(v(c_m)\ge-H(m)\), which implies
\[
 1\le M(P)_{\rm odd}\,2^{H(m)} |c_m|
\]
by clearing the denominator of this single nonzero rational number.
Put \(J_0=4B-5+\sigma(B)\). Since incrementing an integer gains at
most one binary one, \(H(m)\le J_0+5(m-B)\). Everywhere on the
standard fundamental domain \(4\pi y\ge2\pi\sqrt3>10\log 2\).
Consequently
\[
 2^{2H(m)} e^{-4\pi m y}\le 2^{2J_0} e^{-4\pi B y}.
\]
In the notation of M11, the Petersson isometry gives
\(4|c_m|^2 I_1(1)\le\|h_m\|^2\). Multiply by \(2^{2H(m)}\)
and use the pointwise estimate
\(|h_m|^2\le e^{140k\exp(-2\pi y)}e^{-4\pi m y}\).
The same split at \(Y=(\log k)/\pi\) in the proof of (18) now
bounds the scaled right hand side by \(2^{2J_0}\,2 I_B(0)\).
Since \(I_1(1)\ge I_1(0)/2\) and \(I_B(0)/I_1(0)=B^{1-k}\),
we get \(2^{H(m)}|c_m|\le 2^{J_0} B^{(1-k)/2}\).
This proves (39). Thus the loss in this odd denominator test is
only \(\exp(O(\sqrt{k}))\), even though the full local exponent
is exponential in \(k\).

The logarithmic statements follow from (35) and \(d\sim k/12\).
For the index estimate at the start, \(g_s=2s+O(\log(s+1))\)
in (35). \(\square\)

For \(d\ge2\) the integer \(t_{d-1}t_d\) is the determinant divided
by the gcd of the minors of size \(d-2\), with the empty minor equal
to one. The bound discards all the smaller Smith factors and all primes
occurring just once in this quotient. It can still overestimate the odd
exponent. At weight 64, for instance, the last two valuations at three
are 8 and 14, giving 11 in the bound against 7 in
[M15](MAEDA_PROJECTORS.md). No uniform estimate below \(1/4\) for the
odd part follows here. Simple splitting over \(\mathbb Q_2\) alone
allows every subset of the local lines. Deciding which unions are
rational remains a global question.

## Replay and limits

Run the following at the repository root with CPython 3.12 and
python-flint 0.9.0.

~~~sh
.venv/bin/python research/arithmetic/check_maeda_dyadic_exponent.py
~~~

The [checker](check_maeda_dyadic_exponent.py) uses the Fourier series
routines in [the M15 checker](check_maeda_projectors.py). It compares
the rectangular product and the scaled matrix with direct coefficients,
then computes the slopes and the first rows of the local projectors from
the characteristic polynomial and adjugate. For a root of slope \(r\)
it divides \(f(2^r Y)\) by \(2^t\) for the minimum coefficient
valuation \(t\), and lifts its unit root to precision \(2^{t+6d+16}\).
The derivative of the original polynomial at the root has valuation
\(t-r\), so this leaves more than \(6d\) bits after division, enough
for the column rescalings. It also checks (38) against M15.

| \(k\) | \(d\) | \(e_2(k)\) | \(I_2(k)\) |
|---:|---:|---:|---:|
| 16 | 1 | 0 | 0 |
| 32 | 2 | 3 | 3 |
| 64 | 5 | 17 | 37 |
| 128 | 10 | 36 | 172 |
| 256 | 21 | 82 | 822 |
| 512 | 42 | 165 | 3405 |

These are internal finite checks. The uniform conclusions use the
written arguments. Neither the finite calculations nor the local
factorization establish rational irreducibility.
