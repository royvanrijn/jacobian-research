# Sharp factorial windows with separated repeated degrees

Let \(a_1,\ldots,a_s\) be distinct ordinary exponent columns in
any number of variables, \(s\ge2\). Put \(d_i=|a_i|\),
\(I_i=\operatorname{supp}a_i,\ r_i=|I_i|\) and
\[
 S_{ij}=\sum_\nu\frac{(a_{\nu j}-a_{\nu i})^2}
                          {\max(a_{\nu j},a_{\nu i})},\qquad
 L=2^{20}s^2\log(100s),\qquad B=(100s)^{8s^2}
\]
with joint zeros omitted. A sharp window at \(n\) means that
for every nonzero \(F=\sum c_i X^{a_i}\) in characteristic zero
with \(l\) nonzero terms, some \(\Lambda(F^m)\ne0\) for
\(n\le m<n+l\), where \(\Lambda(X^a)=\prod_\nu a_\nu!\).

**Theorem 1 (homogeneous).** Suppose all \(d_i\) agree and
\(G=\min_{i\ne j} S_{ij}\ge L\).

1. If all positive exponent lists agree as multisets, the
   sharp window holds at **every positive start**. Even the
   sets \(I_i\) may all be identical.
2. If the \(r_i\) agree, sort the positive entries in each
   column, writing them as \(b_{1i},\ldots,b_{r_i i}\). Put
   \[
        R=\max_{i,j}\sum_h |1/b_{hi}-1/b_{hj}|.
   \]
   The sharp window holds whenever \(n\ge B R\).
   In particular \(R\le1/B\) suffices for **all** starts even
   with unequal lists.
3. Without any condition on the lists or the \(r_i\), the sharp
   window holds for all sufficiently large \(n\), with a cutoff
   depending only on the support.

**Theorem 2 (mixed degrees).** Suppose
\[
         S_{ij}\ge L+2^{12}s\log(1+|d_i-d_j|)                    \tag{1}
\]
for all pairs. Whenever the degree of \(i\) occurs more than
once, require \(I_j\not\subseteq I_i\) for every \(j\) of
different degree. Then the sharp window holds for all
sufficiently large \(n\), uniformly over coefficients for
this support. This includes part 3 of Theorem 1.

The [balanced comparison](SFC_BALANCED_COLUMN_SEPARATION.md)
requires distinct positive sets. The
[square-root separation result](SFC_SEPARATION_WITH_SMALL_ENTRIES.md)
allows shared sets with a threshold depending on dimension.
Here \(L\) depends only on the term count. For example take
the columns with one entry \(H\) and all others one, placing
\(H\) successively in \(s\) different rows. Their distances
are \(2(H-1)^2/H\). Arbitrarily many additional rows are
allowed, even different across the columns if their lists
agree. The first assertion applies already at \(H=L\) rounded
up. All entries of the basic example are positive.
For unequal lists, increase the large entry in column \(i\)
by \(i\) and append the row \(H-i\). Degrees still agree,
\(R\le 2s/(H-s)^2\) by matching the two large entries,
and the distances are at least \(2(H-1)^2/(H+s)\).
All starts are covered for sufficiently large \(H\).

The [dilated mixed-degree theorem](SFC_MIXED_DEGREE_SINGLETON_FOREIGN_BLOCKS.md)
has the coordinate condition of Theorem 2 and gives all starts
after sufficiently large common dilation. Here one may use the
original columns with entries equal to one, with unit degree
gaps and without a lower bound on ratios of positive entries.
For instance append a zero row to the original \(s\) columns,
then add the column with a one on that row and otherwise equal
to the first column with its \(H\) moved to a fresh position
among the original rows. This works with at least \(s+1\)
original rows and sufficiently large \(H\). The new term has
degree one higher and only a single unit outside each original
support.

The proof replaces each near-vertex sum by an exponential
times a holomorphic amplitude. Within a repeated degree the
exponential has a fixed base, even at the scale of differences
of order \(n^{1-l}\). Distinct degrees use a separate
interpolation step. At no point do we homogenize the factorial
weights.

## 1. Keeping the relevant vertices

Embed the generated coefficient field in \(\mathbb C\), delete
zero terms and assume \(2\le l\le s\). Let \(g(x)=x\log x-x\)
with zero value at zero and sum it over coordinates. At order \(t\)
write
\[
 q_i(t)=c_i t^{d_i}e^{g(a_i)},\quad
 H_i(m)=\prod_\nu(ma_{\nu i})!,\quad
 R_i(m)=|c_i|H_i(m)^{1/m},\quad R_*(m)=\max_i R_i(m).
\]
Use \(q_i=q_i(n)\) and \(G=\min_{i\ne j} S_{ij}\).
First take \(n\ge\max(2^{16},4s)\).
Below we use the [amplitude theorem](SFC_HOLOMORPHIC_VERTEX_AMPLITUDES.md)
with the common \(G\). A kept pivot \(i\) has all
\(|q_j(m)/q_i(m)|\le e^{S_{ij}/128}\) on the window. We will
specify which pivots to keep, always with
\(R_i(m)\le e^{-1/20}R_*(m)\) for discarded ones.

At \(m=n,\ldots,n+l-1\) take disjoint vertices of counts with
at most \(h=\lfloor n/128\rfloor\) factors off one pivot.
Off all vertices (11) of the amplitude proof gives an absolute
bound
\[
         R_*^m s^m e^{-mG/4096},
\]
since \(1-\sum x_i^2\ge 1-\max x_i>1/256\).
At a discarded pivot the absolute sum is at most
\[
     R_*^m e^{-(m-h)/20}(1+s e^{-G/16})^m,
\]
by retaining the pivot size in the geometric mean in (11)
and using its proportion at least \(127/128\).
Consequently with \(z_i(t)=(q_j(t)/q_i(t))_{j\ne i}\),
\(\psi_i(t)=\Psi_i(z_i(t))\), the moment equals
\[
       \sum_{i\ {\rm kept}} c_i^m H_i(m)e^{m\psi_i(m)}
                         A_{n,i}(m,z_i(m))+\mathcal E_m .        \tag{2}
\]
Besides the preceding omissions, the error is bounded by
\(s R_*^m e^{m e^{-G/32}-nG/16384}\) by (2) of the amplitude proof.
In particular \(|\mathcal E_m|\le R_*^m e^{-n/40}\) for
sufficiently large \(n\) at fixed support.

## 2. Equal active counts in one degree

Here \(z_i(t)\) is constant. Keep \(i\) precisely if
\(|q_j/q_i|\le e^{S_{ij}/128}\) for every \(j\).
By (10) of the amplitude proof a discarded \(i\) has
\(R_i/R_*\le e^{-G/256}\). Thus in its omission estimate one
can replace \(1/20\) by \(G/256\), giving
\[
                   |\mathcal E_m|\le R_*^m e^{-nG/32768}.        \tag{3}
\]

Put \(C_i=\prod_{\nu\in I_i}\sqrt{a_{\nu i}}\), and
\(F_i(t)=\sum_{\nu\in I_i}\mathcal R(t a_{\nu i})\), where
\(\mathcal R\) is the
[logarithmic Stirling remainder](SFC_HOMOGENEOUS_DISTINCT_VARIABLE_SETS.md#pure-factorial-moments)
constructed there by summing the trapezoidal errors. The
normalizing constant follows from [Stirling’s formula](https://dlmf.nist.gov/5.11.E1)
on the positive ray. At integer \(m\),
\[
 c_i^m H_i(m)= q_i^m(2\pi m)^{r_i/2}(m/n)^{md_i}
                                     C_i e^{F_i(m)} .           \tag{4}
\]
We need the bound
\[
        |F_i(t)-F_1(t)|\le 4R/n
          \qquad (|t-x|\le x/2,\ x\ge n\ge1).
\]
Indeed differentiation of the remainder series gives
\[
 |\mathcal R'(z)|\le\frac16\sum_{k\ge0}(\Re z+k)^{-3}
     \le\frac16((\Re z)^{-3}+\tfrac12(\Re z)^{-2}).
\]
For \(b\ge1\) and \(t\) on this disk it follows that
\(|t\mathcal R'(tb)|\le 4/(xb^2)\).
Integrate between matched entries and sum. The same series
gives \(|\mathcal R(z)|\le1/(4\Re z)\) for \(\Re z\ge1\).

Divide (2) by the common order factor in (4), including
\(e^{F_1(m)}\). The retained sum becomes
\[
        \sum_{i\ {\rm kept}} C_i y_i^m(1+e_i(m)),\qquad
 y_i=q_i e^{\psi_i},\quad
        1+e_i(t)=A_{n,i}(t,z_i)e^{F_i(t)-F_1(t)} .
\]
When \(n\ge BR\), \(|e_i|\le10/B\) on \(|t-n|\le n/4\).
For differences through order \(l-1\), on circles about
the real window we may use radius \(n/8\) if \(n\ge8s\).
Cauchy estimates and integration of the derivatives give
\[
               n^j|\Delta^j e_i(n)|\le(10/B) j!8^j .
\]
Assume \(n\ge\max(2^{16},8s)\) here.

At each row assign the divided error (3) to a pivot maximizing
\(R_i(m)\), which is kept. Its contribution to \(e_i(m)\)
has modulus bounded by \(2e^{-nG/65536}\), by (1) of the
amplitude proof and the remainder comparison. Thus it adds
at most \(2(2n)^j e^{-nG/65536}\) to the scaled differences.
Together these bounds are less than
\[
       \epsilon=\frac{((32s)^{-s}/4)^s}{2^{s+2}s}.              \tag{5}
\]
For example \(\epsilon\ge (100s)^{-2s^2}\),
\(10s!8^s/B\le B^{-1/2}\), and
\(nG/65536\ge16n s^2\log(100s)\).
Apply the [varying-weight power sum estimate](SFC_HOMOGENEOUS_DISTINCT_VARIABLE_SETS.md#an-estimate-for-varying-weights)
after dividing all bases by their maximum modulus, using the
number of kept labels for the length. One kept label is immediate.
This proves the assertion for these large starts.

For \(n<\max(2^{16},8s)\) and \(n\ge BR\), use all pure powers
in (4) with \(y_i=q_i\), omitting the vertex correction.
After the same division the pure errors
\(e^{F_i(t)-F_1(t)}-1\) have modulus at most \(10/B\)
on every disk of radius \(x/2\) centered at real \(x\ge n\).
Thus the same scaled difference bounds hold for them.
Every mixed term has \(m(1-\max x_i)\ge1\), so the mixed sum
costs at most \(R_*^m s^m e^{-G/16}\) by (11) of the amplitude
proof. Assign it at each order to a pivot maximizing \(R_i(m)\)
as above. In scaled differences this costs at most
\(2(2n)^s s^{n+s}e^{-G/16}<\epsilon/2\) by substitution of \(L\).
The same power sum estimate proves part 2, which includes
part 1 by \(R=0\).

## 3. Fixed support and varying degree

Assume (1) and the coordinate condition. Suppose there were
failures along \(n\to\infty\), allowing the coefficients to vary
and passing to a subsequence to fix the active labels.
Normalize \(\max_i|q_i|=1\). Keep \(|q_i|\ge9/10\).
Pass to a further subsequence to fix these labels. Since the
columns are now fixed, the ratios \(q_j(m)/q_i(m)\) for kept
\(i\) are bounded by two on the window, and \(R_i(m)/R_*(m)
=|q_i|(1+o(1))\) by (4). Thus (2) applies, with
\(R_*^m=O(n^{\max r_i/2})\) by (4) and \(|m-n|\le s\).

Use \(D=t\,d/dt\). If the degree of \(i\) occurs more than
once, the support condition makes \(\psi_i(t)\) constant by
the amplitude theorem. This is the only use of that condition.
For every kept \(i\), with \(A_i(t)=A_{n,i}(t,z_i(t))\),
\[
   |D\psi_i(n)|\le 1/100,\qquad
   n^j|(A_i-1)^{(j)}(t)|\le 1/B
        \quad(n\le t\le n+s,\ 0\le j\le s).                    \tag{6}
\]
To see this, insert the coordinates of \(z_i(t)\) one at a time
by increasing \(\Delta_b=|d_b-d_i|\). At the step inserting \(b\)
use \(|t-n|\le n/(8(1+\Delta_b))\). All inserted ratios have
modulus at most two, by the bound on \(|q_j/q_i|\) at \(n\)
and the powers \((t/n)^{d_j-d_i}\). The change in either
function is bounded by \(4e^{-S_{ib}/32}\) by (1) of the
amplitude proof and Schwarz's lemma in the inserted coordinate.
At zero ratios the two functions have values zero and one.
Since the support is fixed, for large \(n\) we can apply Cauchy's
estimate on half this radius about the real window. The sum of
the scaled derivative bounds is at most
\[
  4\sum_{b\ne i} j!\,[16(1+\Delta_b)]^j e^{-S_{ib}/32}
       \le 4s\,s!\,16^s e^{-L/32}<1/B.
\]
This proves (6) and also controls \(\psi_i\) through two derivatives.

Set
\[
 u_i=q_i e^{\psi_i(n)},\quad
 v_i=u_i e^{d_i+D\psi_i(n)},\qquad \lambda_i=r_i/2.
\]
For \(m=n+k\), \(0\le k<l\), the \(i\)-th summand in (2) is
\[
  u_i^n v_i^k\,\sigma_i(k)\,
    C_i m^{\lambda_i} e^{F_i(m)} A_i(m),                         \tag{7}
\]
where
\[
 \log \sigma_i(k)=d_i(m\log(m/n)-k)
       +m(\psi_i(m)-\psi_i(n))-kD\psi_i(n).
\]
By Taylor expansion \(\sigma_i(k)=1+O(1/n)\), with constants
allowed to depend on the columns. Moreover \(\sigma_i\) is
common to each degree group, including singleton groups.
The \(v_i\) lie in compact disjoint annuli for distinct degrees,
since \(0.9\le |q_i|\le1\), \(|\psi_i|\le e^{-G/32}\) and
\(|D\psi_i(n)|\le1/100\). In any repeated group \(v_i=e^{d_i}u_i\).

## 4. A cluster test with small amplitude errors

We give details of the interpolation step, adapting the
[group filter for decaying coefficients](SFC_MIXED_COEFFICIENT_DECAY.md#separating-the-degree-groups).
Here the amplitude error need not tend to zero.
On the kept labels choose \(p\) maximizing
\[
 W_i= |u_i|^n C_i n^{\lambda_i}\prod_{j\ne i} d_{ij}',
                 \qquad d_{ij}'=|v_i-v_j|+1/n .
\]
Pass to subsequences to fix \(p\), to take limits of all \(v_i\)
and to form the cluster \(I\) where \(w_i=\lim n(v_i/v_p-1)\)
is finite, with every other scaled distance tending to infinity
in modulus. The cluster lies in one degree group. In it
\((u_i/u_p)^n\to e^{w_i}\), also when \(I=\{p\}\).
Padded distance products are comparable throughout \(I\).
Thus \(\lambda_i\le\lambda_p\) there. Use the common division
of the rows by \((m/n)^{\lambda_p}\). The amplitudes, with
the constants \(C_i n^{\lambda_i}\) extracted, are now
\[
       B_i(t)=(t/n)^{\lambda_i-\lambda_p}e^{F_i(t)}A_i(t).
\]
For \(0\le a<s\), \(n^a\Delta^a B_i(n)=O(1)\) by (6) and the
Stirling remainder estimate of Section 2, using fixed columns.
If \(\lambda_i=\lambda_p\) we can pass to limits
\[
        n^a\Delta^a B_i(n)\ \longrightarrow\
               {\bf1}_{a=0}+\eta_{ia},\qquad |\eta_{ia}|\le1/B. \tag{8}
\]
Indeed \(F_i=O(1/n)\) on the disk, with scaled derivatives of
the same order on the window. Integrate the derivatives of
\(B_i\) over unit cubes to obtain the difference bounds.

For \(0\le h<|I|\), prescribe one root at each outside kept
\(v_j\) and \(h\) copies of \(v_p\), in the respective degree
groups. With \(d\) prescriptions in total, there are common
coefficients \(p_k\) for which
\[
 P_D(z)=\sum_{k=0}^d p_k\,\sigma_D(k) z^k,\qquad p_d=1
\]
has the prescribed roots in each degree group \(D\), including
multiplicities. Here \(D\) denotes a group index and
\(\sigma_D\) the common factor in (7).
Indeed impose zero remainders modulo the monic products of
prescribed factors in each group. The limiting linear system on
degrees below \(d\) is invertible by coprimality between groups,
since \(\sigma_D(k)\to1\). Thus the coefficients are bounded,
and after division by its prescribed factors each polynomial
converges coefficientwise to the product of the other groups'
limiting factors. This quotient stays bounded away from zero at
nodes of its own group. The empty prescription gives \(P_D=1\).

Combine the divided rows with these coefficients. Newton
expansion gives the contribution from label \(i\) in group \(D\)
as
\[
  u_i^n C_i n^{\lambda_i}
        \sum_{a=0}^d \frac{v_i^a}{a!}P_D^{(a)}(v_i)
                                      \Delta^a B_i(n).          \tag{9}
\]
Let \(T_h\) be the value at \(v_p\) of the polynomial in
its group divided by \((z-v_p)^h\). Normalize by
\(u_p^n n^{\lambda_p} T_h(v_p/n)^h\), of modulus comparable to
\(W_p n^{|I|-1-h}\). Indeed \(|T_h|\) is comparable to the
product of the outside distances at \(p\). This normalization
absorbs the error in (2), since a label of \(|q_i|=1\) gives
\(W_p\ge c e^{-n e^{-G/32}} n^{1-s}\) with \(c>0\).

For outside \(i\), a nonzero product-rule term must differentiate
its own root, costing \(1/n\) by the scaled difference bound.
Each remaining root factor costs at most a constant times its
padded distance, whether differentiated or not. Quotient
derivatives stay bounded and cross-group distances are bounded
above and below. Hence (9) is bounded by
\[
             O\left(W_i n^{-1}(d_{ip}')^h
                              /\prod_{j\in I}d_{ij}'\right).
\]
After normalization this is \(O((n d_{ip}')^{h-|I|})=o(1)\).

In the group of \(p\), substitute \(z=v_p(1+w/n)\) in the
polynomial and divide by \(T_h(v_p/n)^h\). The result tends
coefficientwise to \(w^h\), since all outside factors in the
group vary by \(o(1)\) relative to their value at \(v_p\) for
bounded \(w\), and the quotient has bounded derivatives.
Thus (9) for \(i\in I\) vanishes after normalization if
\(\lambda_i<\lambda_p\). For \(J=\{i\in I:\lambda_i=\lambda_p\}\),
using (8) at the remaining labels gives
\[
 \sum_{i\in J} C_i e^{w_i}
   \left(P(w_i)+\sum_{a\ge0}\frac{\eta_{ia}}{a!}P^{(a)}(w_i)\right)
                   =0\qquad (\deg P<|I|).                       \tag{10}
\]
First take each monomial \(w^h\), then use linearity.
Only derivatives up to the polynomial degree occur.

## 5. Robustness of the limiting test

Choose \(i\in J\) maximizing
\(M_j=C_j e^{\Re w_j}\prod_{b\in J}(1+|w_j-w_b|)\).
Use the gap choice from the varying-weight power sum estimate.
For some \(\delta=(32s)^{-h},\ 1\le h\le s\), no distance from
\(w_i\) in \(J\) lies in \([\delta,32s\delta)\).
Take \(U=\{j\in J:|w_j-w_i|<\delta\}\) and
\(P(w)=\prod_{b\in J\setminus U}(w-w_b)\).
Then \(H=C_i e^{\Re w_i}|P(w_i)|\ge(\delta/2)^s M_i\),
by comparing each factor. For \(j\in U\),
\[
         |e^{w_j-w_i}P(w_j)/P(w_i)-1|
                    \le e^{\delta+s/(32s)}-1<1/4 .
\]
The unperturbed sum in (10) has modulus at least \(3H/4\)
by projection onto the direction of the \(i\)-th term.
The perturbation has modulus at most \(s M_i/B\), since
\(\sum_a |P^{(a)}(w_j)|/a!\le
\prod_{b\in J\setminus U}(1+|w_j-w_b|)\).
This is below \(H/4\) by the definitions of \(B,\delta\).
This contradiction proves Theorem 2.

These arguments do not treat arbitrary close columns. A foreign
term supported inside a repeated-degree pivot can change its
exponential rate with the order and destroy the common factor
in (7). The unrestricted sharp window remains open.
