# One private unit and two opposite shared unit gaps

**Theorem.** For every \(K,J\ge1\) and every \(n\ge1\), the
ordinary factorial moments of
\[
                        x^K y^J(a y+b xu)
\]
at orders \(n,n+1\) have no common projective zero in
\((a,b)\) over any characteristic-zero field. Equal exponent
rows may be appended, and the columns may be reversed.

Thus for one private unit and two shared unit gaps of opposite
signs neither height is restricted. The proof uses the upper
root for \(K=1\). For \(J=1\) we use the lower root and remove
one coordinate of the transfer by a first integral. The key
remaining estimate is on a quotient of polynomials. Its derivative
is small uniformly on a disk, even when the polynomial degrees
are unbounded.

## Reduction and the necessary sign

The [finite velocity comparison](MULTIVARIATE_PRIVATE_ONE_FINITE_VELOCITY.md)
applies when \(1/(K+1)+1/(J+1)\le1/2\).
The [dual comparison](MULTIVARIATE_MIXED_GAMMA_DUAL.md)
proves the case \(K=1\) for all \(J\). This leaves
\[
 J=1,\ K\ge2,\qquad
 (K,J)\in\{(2,2),(2,3),(2,4),(3,2),(4,2)\}.                  \tag{1}
\]
As in the [physical disk reduction](MULTIVARIATE_MIXED_GAMMA_DUAL.md#the-physical-disk)
take \(N=n+1,\ n\ge14,\ e=1/n,\ L=1+e\). At the lower order
we have the polynomial
\[
 P_n(z)=\sum_{k=0}^n\binom nk(1)_k(\beta)_k(c)_{n-k}z^k,
 \qquad \beta=nK+1,\quad c=nJ+1,\quad z=b/a .
\]
At the upper order increase \(\beta,c\) by \(K,J\), respectively.
The removed factors are nonzero and both endpoints are excluded.
At a common zero \(z\), necessarily nonreal, put
\[
 w=1/(nz)=Mv,\quad M=(K+1)/(J+1),\quad |v|\le1,\qquad
 g=(2+\beta+zP_n''/P_n')/n,\quad Y=g/w-1,\quad m=K+1+e.
\]
We have
\[
                    \frac{\Im(Y-m/w)}{\Im v}<0.              \tag{2}
\]
In fact by [mixed Gamma interpolation](MULTIVARIATE_MIXED_GAMMA_INTERPOLATION.md#interpolation),
\(g\) at the root agrees with a rational function of \(w\)
whose polynomial part is constant and whose poles \(p\)
are simple and positive with positive residues \(r_p\).
For this interpolant at zero, the constant terms of the
[interlacing polynomials](MULTIVARIATE_MIXED_GAMMA_INTERPOLATION.md#continuing-the-interlacing)
give
\[
 g(0)=\frac{(\beta)_{n+1}-(1)_{n+1}}
                {n((\beta)_n-(1)_n)}>\frac{\beta+n}{n}=m.
\]
Consequently \((g-m)/w=(g(0)-m)/w+\sum_p r_p/[p(w-p)]\),
which proves (2).

## Two ways of computing the upper value

At the lower root the upper value is, up to scale, \(a_0(v)Y+b_0(v)\).
Here \(a_0,b_0\) are polynomial names unrelated to the original
coefficients. The following instructions produce them by
tracking the linear and constant parts separately.

Write \(A=1+2e,\ B=K+1+2e,\ C=J+e,\ r=(N-z\partial_z)/n\).
For the unchanged upper polynomial use its first three values
\(P_N,rP_N,r^2P_N\) divided by \(zP_n'\).
By [the transfer identities](MULTIVARIATE_MIXED_GAMMA_DUAL.md#transfer-of-a-relation)
they are
\[
                  (p,R,S)=(Y,-L,L(wY+w-A-B-C+e)).
\]
To increase \(\beta\) multiply the column by \(BI-\mathcal S\),
where \(\mathcal S\) is the three by three matrix denoted by \(S\)
in the transfer identities, then add \(e\) to \(B\).
Increase \(c\) with \(CI+\mathcal S\), then add \(e\) to \(C\).
After all \(K+J\) changes use the first entry. This covers the
five isolated pairs in (1).

For \(J=1\) we can work in two coordinates. Here \(C=L\).
Normalize each \(\beta\) increase by dividing the matrix by
the current \(B\). The combination
\[
              S-BR+w(R+Lp)
\]
is initially \(2L(wY-L)\) and is multiplied by \(1-L/B\)
at each step, using the updated \(B\) for the new combination.
This follows by substitution in the matrix with \(A=L+e\).
Equivalently, because the first shape is one,
\((c+N-D)P_N-z(N-D)(\beta+D)P_N\) is constant in \(z\)
by coefficient comparison, with \(D=z\partial_z\).
This gives a first integral of the third-order equation.

Put \(B_i=K+1+(2+i)e,\ u_i=L/B_i,\ \alpha_i=M/B_i\) and
\(\pi_i=\prod_{l<i}(1-u_l)\). Writing \(P_i=p,\ T_i=R/L\)
at stage \(i\) gives the affine recurrence
\[
\begin{split}
 P_0&=Y,\qquad T_0=-1,\\
 P_{i+1}&=P_i-u_i T_i,\\
 T_{i+1}&=\alpha_i v(P_i+T_i-2\pi_i Y)+2u_i\pi_i .
\end{split}                                                    \tag{3}
\]
The final increase of \(c\) uses \(P_K+T_K=a_0Y+b_0\)
up to a nonzero factor.

## Two sufficient inequalities

For the isolated pairs and for \(J=1,\ 2\le K\le6\), the
[checker](verify_multivariate_private_mixed_pair.py) proves
\[
        m|a_0|^2-M |v|^2
                      \frac{\Im(b_0\overline{a_0})}{\Im v}>0.  \tag{4}
\]
Indeed this forces \(a_0\ne0\) and substituting \(Y=-b_0/a_0\)
contradicts (2). Write \(v=\rho\exp(i\theta)\). For \(j>k\)
use \(\sin((j-k)\theta)/\sin\theta=U_{j-k-1}(\cos\theta)\)
and \(2\cos((j-k)\theta)=U_{j-k}-U_{j-k-2}\), with \(U_{-1}=0\).
These give a polynomial in \(\rho,(1+\cos\theta)/2\).
On each of 256 equal parts of \(0\le e\le1/14\) the checker
bounds every tensor Bernstein coefficient strictly above zero
in degrees at least \(40,20\), using the
[unit square conversion](MULTIVARIATE_MIXED_GAMMA_DUAL.md#a-real-polynomial-on-the-square).

For \(J=1,\ K\ge7\), it suffices to show
\[
                 a_0\ne0,\qquad |(b_0/a_0)'|<2
                       \quad (|v|\le1).                       \tag{5}
\]
Integrate along the segment from \(\overline v\) to \(v\).
Then \(|\Im Y/\Im v|<2\), while \(m/(M|v|^2)\ge2\),
contradicting (2). To test (5), write \(a=a_0,\ b=s b_0\)
for a positive scale \(s\), use the coefficient norm
\(\|f\|=\sum |f_j|\), and take a positive lower bound
\(l\le a(0)-\sum_{j>0}|a_j|\). Check
\[
                l\|b'\|+\|b\|\|a'\|<2s l^2 .                 \tag{6}
\]
This follows as a sufficient test by the quotient rule.
For \(7\le K<256\) use (3) directly, \(s=1\) and 32 equal
intervals in \(e\) for \(K<10\), four otherwise.

## Arbitrary heights by enclosing each coefficient in time

For all \(K\ge256\) use \(s=K\). In (3) consider two columns,
the coefficient of \(Y\) and \(K\) times the constant.
In the first keep \(T_i\) unchanged. In the second subtract
the contribution propagated directly from \(T_0\), that is,
write
\[
       T_i=\widehat T_i-K v^i\prod_{l<i}\alpha_l
\]
for the scaled constant column, with \(\widehat T_0=0\).
In both columns \(P_i\) still denotes the full corresponding
entry. The regular part of the second column satisfies
\[
 \widehat T_{i+1}=\alpha_i v(P_i+\widehat T_i)+2K u_i\pi_i.
\]
Its effect on \(P\) is given exactly by
\[
 P_{i,k}=P_{0,k}-\sum_{l<i}u_l\widehat T_{l,k}
       +\mathbf1_{i>k} K u_k\prod_{l<k}\alpha_l,              \tag{7}
\]
where the second index denotes coefficient extraction.
The last term lies in \([0,L/2^k]\). For the first column
take \(\widehat T=T\) and omit the last term.

Here is the enclosure used for indices \(0\le k\le64\).
Subdivide \(e\) into eight equal intervals. Use 128 equal
time cells on \([0,1]\), writing \(i=\lfloor Kx\rfloor\)
at time \(x\) and taking \(i=K\) at the endpoint.
With \(\tau=1/K\in[0,1/256]\) put
\[
    U(r)=\frac{L}{1+\tau+2\tau e+er},\qquad
    F(r)=\frac{1+\tau}{2(1+\tau+2\tau e+er)}.
\]
These equal \(K u_l,\alpha_l\) at \(r=l/K\), respectively.
At the same \(r\),
\[
 \exp[-rU(0)/(1-L/256)]\ \le\ \pi_l\
                         \le\ \exp[-rU(r)].
\]
Indeed \(u_i\) decreases and
\(-u/(1-u)\le\log(1-u)\le-u\) for \(0\le u<1\).

* On a cell use \(r\) from its left endpoint minus \(2/256\)
  (clipped at zero) to its right endpoint. This contains both
  \(i/K\) and \((i-1)/K\) when the latter is needed.
  The checker obtains this enclosure by ball evaluation of
  \(\max(0,x-2\tau)\) with the full interval for \(\tau\).
* Obtain \(\widehat T_{i,k}\) first. At degree zero use zero
  in the first column and \(2K u_{i-1}\pi_{i-1}\) in the second
  for \(i>0\). At higher degrees use the previous degree of
  \(P+\widehat T\) at \(i-1\), subtracting \(2\pi_{i-1}\)
  for degree one in the first column, then multiply by
  \(\alpha_{i-1}\). The time \((i-1)/K\) lies in the same or
  preceding cell since \(2/K\le1/128\). Take the hull of the
  previous-degree sums over those cells. Include zero for
  \(i=0\) in the first cell.
* To get \(P_{i,k}\) at grid times \(i/K\), the sum in (7)
  is the integral up to \(i/K\) of the step function
  \(K u_{\lfloor Kx\rfloor}\widehat T_{\lfloor Kx\rfloor,k}\).
  Multiply its interval on each cell by the cell width
  and accumulate. For intermediate times the hull of the
  starting and updated bounds suffices since the partial
  width lies between zero and the full width. Add the
  separate interval for the last term in (7) where applicable.

At time one add \(P_K\) and \(\widehat T_K\). The removed
monomial has degree \(K>64\), so this gives enclosures of all
retained coefficients. This calculation allows \(K\) to be
unbounded without assuming convergence to a limiting profile.

### Omitted coefficients and replay

Use the coefficient norm with weights \((3/2)^k\) temporarily,
and let \(p_i^*\) bound the running maximum of the norms of \(P\)
through stage \(i\) in both columns. Since
\((3/2)\alpha_i\le3/4\) and \(K u_i\le L\le15/14\), the regular
part of \(T\) through stage \(i\) costs at most
\(3p_i^*+9\) by summing a geometric series in (3).
The last terms in (7) together cost at most \(4L\).
Since \(\sum u_i\le L\), iteration gives
\[
             p_K^*\le(1+4L+9L)\exp(3L)<400.
\]
For example use \(p_i^*\le1+4L+9L+3\sum_{l<i}u_l p_l^*\)
and bound the product of \(1+3u_l\).
The removed term of \(T_K\) costs \(K(3/4)^K<1\).
Thus the weighted norms of \(a,b\) are each below 2000.
The discarded ordinary norms and derivative norms are each
below \(2000\cdot65(2/3)^{65}<10^{-6}\), since
\(k(2/3)^k\) is decreasing there. The checker allows this
error on each quantity in (6) and uses \(s\ge256\) on the
right. This proves (5) and finishes the theorem.

Use python-flint 0.9.0 from this directory.

```sh
python3 verify_multivariate_private_mixed_pair.py --bits 128
```

The tests use real ball arithmetic throughout. No conclusion
about independent dilations of the two moment polynomials or
about additional unequal rows is needed.
